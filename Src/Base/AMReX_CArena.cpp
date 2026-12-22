
#include <AMReX_CArena.H>
#include <AMReX_BackgroundThread.H>
#include <AMReX_BLassert.H>
#include <AMReX_Gpu.H>
#include <AMReX_ParallelReduce.H>
#include <AMReX_ParmParse.H>

#include <atomic>
#include <cstdlib>
#include <utility>
#include <cstring>
#include <iostream>

namespace amrex {

namespace {
    // The usage counters are only updated with carena_mutex held and do not publish
    // other data, so relaxed loads and stores are sufficient.
    std::size_t relaxed_load (std::atomic<std::size_t> const& counter) noexcept
    {
        return counter.load(std::memory_order_relaxed);
    }

    void relaxed_add (std::atomic<std::size_t>& counter, std::size_t n) noexcept
    {
        counter.store(relaxed_load(counter) + n, std::memory_order_relaxed);
    }

    void relaxed_sub (std::atomic<std::size_t>& counter, std::size_t n) noexcept
    {
        counter.store(relaxed_load(counter) - n, std::memory_order_relaxed);
    }

    bool nan_on_free = false;
#ifdef AMREX_USE_GPU
    // The fills run on a stream that is not ordered with any other stream,
    // so that GPU work still using a freed block sees the fill.
    gpuStream_t fill_stream{};
#endif
}

void
CArena::Initialize ()
{
    nan_on_free = false;
    if (char const* p = std::getenv("AMREX_ARENA_NAN_ON_FREE")) {
        nan_on_free = (std::atoi(p) != 0);
    }
    ParmParse pp("amrex");
    pp.queryAdd("arena_nan_on_free", nan_on_free);

#ifdef AMREX_USE_GPU
    if (nan_on_free) {
#if defined(AMREX_USE_SYCL)
        fill_stream.queue = new sycl::queue(Gpu::Device::syclContext(), Gpu::Device::syclDevice(),
                                            sycl::property_list{sycl::property::queue::in_order{}});
#elif defined(AMREX_USE_CUDA)
        AMREX_CUDA_SAFE_CALL(cudaStreamCreateWithFlags(&fill_stream, cudaStreamNonBlocking));
#elif defined(AMREX_USE_HIP)
        // A high-priority stream gets its own hardware queue; a normal one
        // shares a queue with AMReX's streams when HIP runs out of them.
        int least = 0, greatest = 0;
        AMREX_HIP_SAFE_CALL(hipDeviceGetStreamPriorityRange(&least, &greatest));
        AMREX_HIP_SAFE_CALL(hipStreamCreateWithPriority(&fill_stream, hipStreamNonBlocking, greatest));
#endif
    }
#endif
}

void
CArena::Finalize ()
{
#ifdef AMREX_USE_GPU
    if (nan_on_free) {
#if defined(AMREX_USE_SYCL)
        fill_stream.queue->wait_and_throw();
        delete fill_stream.queue;
        fill_stream.queue = nullptr;
#elif defined(AMREX_USE_CUDA)
        AMREX_CUDA_SAFE_CALL(cudaStreamSynchronize(fill_stream));
        AMREX_CUDA_SAFE_CALL(cudaStreamDestroy(fill_stream));
        fill_stream = nullptr;
#elif defined(AMREX_USE_HIP)
        AMREX_HIP_SAFE_CALL(hipStreamSynchronize(fill_stream));
        AMREX_HIP_SAFE_CALL(hipStreamDestroy(fill_stream));
        fill_stream = nullptr;
#endif
    }
#endif
    nan_on_free = false;
}

void
CArena::fill_on_free (void* p, std::size_t nbytes)
{
    if (!nan_on_free) { return; }
    // All-ones bytes read as NaN for float and double, -1 for signed
    // integers, and the largest value for unsigned integers.
    if (isHostAccessible() && !isManaged()) {
        // CPU and pinned memory. Filling on the host needs no wait later.
        std::memset(p, 0xFF, nbytes);
    } else if (!BackgroundThread::isWorkThread()) {
        // Device and managed memory. A BackgroundThread has not set the GPU
        // device, so it does not call the GPU runtime.
        // Wait in wait_for_fill, before the memory is handed out again.
#if defined(AMREX_USE_SYCL)
        fill_stream.queue->memset(p, 0xFF, nbytes);
#elif defined(AMREX_USE_CUDA)
        AMREX_CUDA_SAFE_CALL(cudaMemsetAsync(p, 0xFF, nbytes, fill_stream));
#elif defined(AMREX_USE_HIP)
        AMREX_HIP_SAFE_CALL(hipMemsetAsync(p, 0xFF, nbytes, fill_stream));
#endif
        m_fill_pending = true;
    }
}

void
CArena::wait_for_fill ()
{
#ifdef AMREX_USE_GPU
    // After CArena::Finalize, the fills are done and the stream is gone.
    if (m_fill_pending && nan_on_free) {
#if defined(AMREX_USE_SYCL)
        fill_stream.queue->wait_and_throw();
#elif defined(AMREX_USE_CUDA)
        AMREX_CUDA_SAFE_CALL(cudaStreamSynchronize(fill_stream));
#elif defined(AMREX_USE_HIP)
        AMREX_HIP_SAFE_CALL(hipStreamSynchronize(fill_stream));
#endif
    }
    m_fill_pending = false;
#endif
}

CArena::CArena (std::size_t hunk_size, ArenaInfo info)
    : m_hunk(align(hunk_size == 0 ? DefaultHunkSize : hunk_size))
{
    arena_info = info;
    AMREX_ALWAYS_ASSERT(m_hunk >= hunk_size);
    AMREX_ALWAYS_ASSERT(m_hunk%Arena::align_size == 0);
}

CArena::~CArena ()
{
    wait_for_fill();
    for (auto const& a : m_alloc) {
        deallocate_system(a.first, a.second);
    }
}

void*
CArena::alloc (std::size_t nbytes)
{
    std::scoped_lock lock(carena_mutex);
    nbytes = Arena::align(nbytes == 0 ? 1 : nbytes);
    return alloc_protected(nbytes);
}

void*
CArena::alloc_protected (std::size_t nbytes)
{
    bool freeunused_called = false;
    if (std::cmp_greater_equal(relaxed_load(m_used)+nbytes, arena_info.release_threshold)) {
        freeUnused_protected();
        freeunused_called = true;
    }

    //
    // Find node in freelist at lowest memory address that'll satisfy request.
    //
    auto free_it = m_freelist.getFirstFit(nbytes);

#ifdef AMREX_USE_GPU
    if (free_it == -1) {
        // Clear Gpu::freeAsync buffer and try again.
        // We need to unlock the mutex for this so that free() can be called.
        // This may invalidate free_it.
        carena_mutex.unlock();
        Gpu::clearFreeAsyncBuffer();
        carena_mutex.lock();

        // Always check freelist again as it might have changed when the mutex was unlocked.
        free_it = m_freelist.getFirstFit(nbytes);
    }
#endif

    // Before a free-list block is handed out: other threads may have freed
    // memory while carena_mutex was released above. Later unlocks only lead
    // to new system memory, which has no pending fill.
    wait_for_fill();

    void* vp = nullptr;

    if (free_it == -1)
    {
        // Both freeUnused_protected and allocate_system may invalidate free_it.

        std::size_t N = std::max(m_hunk, nbytes);

        if ((!freeunused_called) && arena_info.defragmentation) {
            auto freeable_nbytes = freeableMemory();
            if (freeable_nbytes >= N) {
                freeUnused_protected();
                N = freeable_nbytes;
            }
        }

        N = Arena::align(N);

        vp = allocate_system(N);

        relaxed_add(m_used, N);
        m_max_used = std::max(relaxed_load(m_used), m_max_used);

        m_alloc.emplace_back(vp,N);

        if (nbytes < N)
        {
            //
            // Add leftover chunk to free list.
            //
            void* block = static_cast<char*>(vp) + nbytes;

            m_freelist.insertNode(Node(block, vp, N-nbytes));
        }

        MemStat* stat = nullptr;
#ifdef AMREX_TINY_PROFILING
        if (m_profiler.m_do_profiling) {
            stat = TinyProfiler::memory_alloc(nbytes, m_profiler.m_profiling_stats);
        }
#endif

        m_busylist.insert(Node(vp, vp, nbytes, stat));
    }
    else
    {
        Node free_node = m_freelist.extractNode(free_it);

        BL_ASSERT(free_node.size() >= nbytes);
        BL_ASSERT(!m_busylist.contains(free_node));

        vp = free_node.block();

        MemStat* stat = nullptr;
#ifdef AMREX_TINY_PROFILING
        if (m_profiler.m_do_profiling) {
            stat = TinyProfiler::memory_alloc(nbytes, m_profiler.m_profiling_stats);
        }
#endif

        m_busylist.insert(Node(vp, free_node.owner(), nbytes, stat));

        if (free_node.size() > nbytes)
        {
            //
            // Insert remainder of free block back into freelist.
            //
            Node freeblock = free_node;

            freeblock.size(freeblock.size() - nbytes);

            freeblock.block(static_cast<char*>(vp) + nbytes);

            m_freelist.insertNode(freeblock);
        }
    }

    relaxed_add(m_actually_used, nbytes);
    m_max_actually_used = std::max(relaxed_load(m_actually_used), m_max_actually_used);

    BL_ASSERT(vp != nullptr);

    return vp;
}

std::pair<void*,std::size_t>
CArena::alloc_in_place (void* pt, std::size_t szmin, std::size_t szmax)
{
    std::scoped_lock lock(carena_mutex);
    wait_for_fill();

    std::size_t nbytes_max = Arena::align(szmax == 0 ? 1 : szmax);

    if (pt != nullptr) { // Try to allocate in-place first
        auto busy_it = m_busylist.find(Node(pt,nullptr,0));
        if (busy_it == m_busylist.end()) {
            amrex::Abort("CArena::alloc_in_place: unknown pointer");
            return std::make_pair(nullptr,0);
        }
        AMREX_ASSERT(m_freelist.find(*busy_it) == -1);

        if (busy_it->size() >= szmax) {
            return std::make_pair(pt, busy_it->size());
        }

        void* next_block = (char*)pt + busy_it->size();
        auto next_it = m_freelist.find(Node(next_block,nullptr,0));
        if (next_it != -1 && busy_it->coalescable(m_freelist.viewNode(next_it))) {
            auto& next_node = m_freelist.viewNode(next_it);
            std::size_t total_size = busy_it->size() + next_node.size();
            if (total_size >= szmax) {
                // Must use nbytes_max instead of szmax for alignment.
                std::size_t new_size = std::min(total_size, nbytes_max);
                std::size_t left_size = total_size - new_size;
                if (left_size <= 64) {
                    m_freelist.extractNode(next_it);
                    new_size = total_size;
                } else {
                    Node free_node = m_freelist.extractNode(next_it);
                    free_node.block((char*)pt + new_size);
                    free_node.size(left_size);
                    m_freelist.insertNode(free_node);
                }
#ifdef AMREX_TINY_PROFILING
                if (m_profiler.m_do_profiling) {
                    TinyProfiler::memory_free(busy_it->size(), busy_it->mem_stat());
                    auto* stat = TinyProfiler::memory_alloc(new_size,
                                                            m_profiler.m_profiling_stats);
                    const_cast<Node&>(*busy_it).mem_stat(stat);
                }
#endif
                relaxed_add(m_actually_used, new_size - busy_it->size());
                m_max_actually_used = std::max(relaxed_load(m_actually_used), m_max_actually_used);
                const_cast<Node&>(*busy_it).size(new_size);
                return std::make_pair(pt, new_size);
            } else if (total_size >= szmin) {
                m_freelist.extractNode(next_it);
#ifdef AMREX_TINY_PROFILING
                if (m_profiler.m_do_profiling) {
                    TinyProfiler::memory_free(busy_it->size(), busy_it->mem_stat());
                    auto* stat = TinyProfiler::memory_alloc(total_size,
                                                            m_profiler.m_profiling_stats);
                    const_cast<Node&>(*busy_it).mem_stat(stat);
                }
#endif
                relaxed_add(m_actually_used, total_size - busy_it->size());
                m_max_actually_used = std::max(relaxed_load(m_actually_used), m_max_actually_used);
                const_cast<Node&>(*busy_it).size(total_size);
                return std::make_pair(pt, total_size);
            }
        }

        if (busy_it->size() >= szmin) {
            return std::make_pair(pt, busy_it->size());
        }
    }

    void* newp = alloc_protected(nbytes_max);
    return std::make_pair(newp, nbytes_max);
}

void*
CArena::shrink_in_place (void* pt, std::size_t new_size)
{
    if ((pt == nullptr) || (new_size == 0)) { return nullptr; }

    new_size = Arena::align(new_size);

    std::scoped_lock lock(carena_mutex);

    auto busy_it = m_busylist.find(Node(pt,nullptr,0));
    if (busy_it == m_busylist.end()) {
        amrex::Abort("CArena::shrink_in_place: unknown pointer");
        return nullptr;
    }
    AMREX_ASSERT(m_freelist.find(*busy_it) == -1);

    auto const old_size = busy_it->size();

    if (new_size > old_size) {
        amrex::Abort("CArena::shrink_in_place: wrong size. Cannot shrink to a larger size.");
        return nullptr;
    } else if (new_size == old_size) {
        return pt;
    } else {
        auto const leftover_size = old_size - new_size;

        void* pt2 = static_cast<char*>(pt) + new_size;
        fill_on_free(pt2, leftover_size);
        Node new_free_node(pt2, busy_it->owner(), leftover_size);

        void* pt_end = static_cast<char*>(pt) + old_size;
        auto free_it = m_freelist.find(Node(pt_end,nullptr,0));
        if ((free_it == -1) || ! new_free_node.coalescable(m_freelist.viewNode(free_it))) {
            m_freelist.insertNode(new_free_node);
        } else {
            Node node = m_freelist.extractNode(free_it);
            node.block(pt2);
            node.size(leftover_size + node.size());
            m_freelist.insertNode(node);
        }

        const_cast<Node&>(*busy_it).size(new_size);

        relaxed_sub(m_actually_used, leftover_size);

#ifdef AMREX_TINY_PROFILING
        if (m_profiler.m_do_profiling) {
            TinyProfiler::memory_free(old_size, busy_it->mem_stat());
            auto* stat = TinyProfiler::memory_alloc(new_size, m_profiler.m_profiling_stats);
            const_cast<Node&>(*busy_it).mem_stat(stat);
        }
#endif

        return pt;
    }
}

void
CArena::free (void* vp)
{
    if (vp == nullptr) {
        //
        // Allow calls with NULL as allowed by C++ delete.
        //
        return;
    }

    std::scoped_lock lock(carena_mutex);

    //
    // `vp' had better be in the busy list.
    //
    auto busy_it = m_busylist.find(Node(vp,nullptr,0));
    if (busy_it == m_busylist.end()) {
        amrex::Abort("CArena::free: unknown pointer");
        return;
    }
    BL_ASSERT(m_freelist.find(*busy_it) == -1);

    relaxed_sub(m_actually_used, busy_it->size());

#ifdef AMREX_TINY_PROFILING
    TinyProfiler::memory_free(busy_it->size(), busy_it->mem_stat());
#endif

    Node freed_node = *busy_it;

    fill_on_free(freed_node.block(), freed_node.size());

    //
    // Coalesce freeblock(s) on lo and hi side of this block.
    //
    auto free_it_prev = m_freelist.findPredecessor(freed_node);

    if (free_it_prev != -1) {
        const Node& prev_node = m_freelist.viewNode(free_it_prev);

        void* addr = static_cast<char*>(prev_node.block()) + prev_node.size();

        if (addr == freed_node.block() && prev_node.coalescable(freed_node)) {
            Node node = m_freelist.extractNode(free_it_prev);
            node.size(node.size() + freed_node.size());
            freed_node = node;
        }
    }

    auto free_it_next = m_freelist.findSuccessor(freed_node);

    if (free_it_next != -1) {
        const Node& next_node = m_freelist.viewNode(free_it_next);

        void* addr = static_cast<char*>(freed_node.block()) + freed_node.size();

        if (addr == next_node.block() && next_node.coalescable(freed_node)) {
            Node node = m_freelist.extractNode(free_it_next);
            freed_node.size(node.size() + freed_node.size());
        }
    }

    //
    // Put free'd block on free list.
    //
    m_freelist.insertNode(freed_node);

    //
    // And remove from busy list.
    //
    m_busylist.erase(busy_it);
}

std::size_t
CArena::freeUnused ()
{
    std::scoped_lock lock(carena_mutex);
    return freeUnused_protected();
}

std::size_t
CArena::freeableMemory () const
{
    std::size_t nbytes = 0;
    for (auto const& [p, sz] : m_alloc) {
        auto it = m_freelist.find(Node(p,nullptr,0));
        if (it != -1) {
            auto& node = m_freelist.viewNode(it);
            if (node.owner() == p && node.size() == sz) {
                nbytes += sz;
            }
        }
    }
    return nbytes;
}

std::size_t
CArena::largestFreeBlock () const
{
    std::scoped_lock lock(carena_mutex);
    return m_freelist.getLargestFreeBlock();
}

std::size_t
CArena::freeUnused_protected ()
{
    std::size_t nbytes = 0;
    std::vector<std::pair<void*, std::size_t>> to_free{};
    std::erase_if(m_alloc, [&nbytes,&to_free,this] (std::pair<void*,std::size_t> a) {
        auto it = m_freelist.find(Node(a.first, nullptr, 0));

        if (it != -1) {
            auto& node = m_freelist.viewNode(it);
            if (node.owner() == a.first && node.size() == a.second) {
                m_freelist.extractNode(it);
                nbytes += a.second;
                to_free.emplace_back(a.first, a.second);
                return true;
            }
        }
        return false;
    });
    relaxed_sub(m_used, nbytes);

    // deallocate_system can call cudaFree, which may implicitly synchronize all
    // streams. Unlock carena_mutex first so that other threads are not blocked
    // for the duration, and so that an application-supplied stream callback
    // calling CArena::free cannot deadlock. Note that other threads may
    // allocate/free memory from the CArena in the meantime.
    if (!to_free.empty()) {
        wait_for_fill();
        carena_mutex.unlock();
        for (auto& a : to_free) {
            deallocate_system(a.first, a.second);
        }
        carena_mutex.lock();
    }

    return nbytes;
}

bool
CArena::hasFreeDeviceMemory (std::size_t sz)
{
#ifdef AMREX_USE_GPU
    if (isDevice() || isManaged()) {
        std::scoped_lock lock(carena_mutex);

        std::size_t nbytes = Arena::align(sz == 0 ? 1 : sz);

        if (static_cast<Long>(relaxed_load(m_used)+nbytes) >= arena_info.release_threshold) {
            freeUnused_protected();
        }

        if (m_freelist.getLargestFreeBlock() < nbytes) {
            const std::size_t N = nbytes < m_hunk ? m_hunk : nbytes;
            return Gpu::Device::freeMemAvailable() > N;
        } else {
            return true;
        }
    } else
#endif
    {
        amrex::ignore_unused(sz);
        return true;
    }
}

std::size_t
CArena::heap_space_used () const noexcept
{
    return relaxed_load(m_used);
}

std::size_t
CArena::heap_space_actually_used () const noexcept
{
    return relaxed_load(m_actually_used);
}

std::size_t
CArena::sizeOf (void* p) const noexcept
{
    if (p == nullptr) {
        return 0;
    } else {
        auto it = m_busylist.find(Node(p,nullptr,0));
        if (it == m_busylist.end()) {
            return 0;
        } else {
            return it->size();
        }
    }
}

void
CArena::PrintUsage (std::string const& name, bool print_max_usage) const
{
    Long min_megabytes = static_cast<Long>(
        (print_max_usage ? m_max_used : heap_space_used()) / (1024*1024));
    Long max_megabytes = min_megabytes;
    Long actual_min_megabytes = static_cast<Long>(
        (print_max_usage ? m_max_actually_used : heap_space_actually_used()) / (1024*1024));
    Long actual_max_megabytes = actual_min_megabytes;
    const int IOProc = ParallelDescriptor::IOProcessorNumber();
    ParallelReduce::Min<Long>({min_megabytes, actual_min_megabytes},
                              IOProc, ParallelDescriptor::Communicator());
    ParallelReduce::Max<Long>({max_megabytes, actual_max_megabytes},
                              IOProc, ParallelDescriptor::Communicator());

    const auto name_space = "[" + name + "] " + (print_max_usage ? "max " : "") + "space ";
#ifdef AMREX_USE_MPI
    amrex::Print() << name_space << "(MB) allocated spread across MPI: ["
                   << min_megabytes << " ... " << max_megabytes << "]\n"
                   << name_space << "(MB) used      spread across MPI: ["
                   << actual_min_megabytes << " ... " << actual_max_megabytes << "]\n";
#else
    amrex::Print() << name_space << "allocated (MB): " << min_megabytes << "\n";
    amrex::Print() << name_space << "used      (MB): " << actual_min_megabytes << "\n";
#endif
}

void
CArena::PrintUsage (std::ostream& os, std::string const& name, std::string const& space) const
{
    auto megabytes = heap_space_used() / (1024*1024);
    auto actual_megabytes = heap_space_actually_used() / (1024*1024);
    os << space << "[" << name << "] space allocated (MB): " << megabytes << "\n";
    os << space << "[" << name << "] space used      (MB): " << actual_megabytes << "\n";
    os << space << "[" << name << "]: " << m_alloc.size() << " allocs, "
       << m_busylist.size() << " busy blocks, " << m_freelist.size() << " free blocks\n";
}

std::ostream& operator<< (std::ostream& os, const CArena& arena)
{
    os << "CArea:\n"
       << "    Hunk size: " << arena.m_hunk << "\n"
       << "    Memory allocated: " << relaxed_load(arena.m_used) << "\n"
       << "    Memory actually used: " << relaxed_load(arena.m_actually_used) << "\n";

    if (arena.m_alloc.empty()) {
        os << "    No memory allocations\n";
    } else {
        os << "    List of memory alloations: (address, size)\n";
        for (auto const& a : arena.m_alloc) {
            os << "        " << a.first << ", " << a.second << "\n";
        }
    }

    if (arena.m_freelist.size() == 0) {
        os << "    No free nodes\n";
    } else {
        os << "    List of free nodes: (address, owner, size)\n";
        arena.m_freelist.iterate(
            [&] (auto const& a) {
                os << "        " << a.block() << ", " << a.owner() << ", "
                   << a.size() << "\n";
            }
        );
    }

    if (arena.m_busylist.empty()) {
        os << "    No busy nodes\n";
    } else {
        os << "    List of busy nodes: (address, owner, size)\n";
        for (auto const& a : arena.m_busylist) {
            os << "        " << a.block() << ", " << a.owner() << ", "
               << a.size() << "\n";
        }
    }

    return os;
}

}
