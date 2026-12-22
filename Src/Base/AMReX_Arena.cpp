
#include <AMReX_Arena.H>
#include <AMReX_BArena.H>
#include <AMReX_CArena.H>
#include <AMReX_SArena.H>

#include <AMReX.H>
#include <AMReX_BackgroundThread.H>
#include <AMReX_BLProfiler.H>
#include <AMReX_IParser.H>
#include <AMReX_Print.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Gpu.H>

#ifdef _WIN32
///#include <memoryapi.h>
//#define AMREX_MLOCK(x,y) VirtualLock(x,y)
//#define AMREX_MUNLOCK(x,y) VirtualUnlock(x,y)
//#define AMREX_MLOCK(x,y) ((void)0)
#define AMREX_MUNLOCK(x,y) ((void)0)
#else
#include <sys/mman.h>
//#define AMREX_MLOCK(x,y) mlock(x,y)
#define AMREX_MUNLOCK(x,y) munlock(x,y)
#endif

namespace amrex {

namespace {
    bool initialized = false;

    Arena* the_arena = nullptr;
    Arena* the_async_arena = nullptr;
    Arena* the_device_arena = nullptr;
    Arena* the_managed_arena = nullptr;
    Arena* the_pinned_arena = nullptr;
    Arena* the_cpu_arena = nullptr;
    Arena* the_comms_arena = nullptr;

    Long the_arena_init_size = 1024*1024*8;
    Long the_device_arena_init_size = 1024*1024*8;
    Long the_managed_arena_init_size = 1024*1024*8;
    Long the_pinned_arena_init_size = 1024*1024*8;
    Long the_comms_arena_init_size = 1024*1024*8;
    Long the_arena_release_threshold = std::numeric_limits<Long>::max();
    Long the_device_arena_release_threshold = std::numeric_limits<Long>::max();
    Long the_managed_arena_release_threshold = std::numeric_limits<Long>::max();
    Long the_pinned_arena_release_threshold = std::numeric_limits<Long>::max();
    Long the_comms_arena_release_threshold = std::numeric_limits<Long>::max();
    bool the_arena_defragmentation = true;
    bool the_device_arena_defragmentation = true;
    bool the_managed_arena_defragmentation = true;
    bool the_pinned_arena_defragmentation = true;
    bool the_comms_arena_defragmentation = true;
    // A growing separate comms arena can overflow Cray MPICH's GPU IPC cache on AMD GPUs.
    bool use_separate_comms_arena = false;
    bool the_arena_is_managed = false;
    bool abort_on_out_of_gpu_memory = false;

#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)
    // Only running out of memory is recoverable; other errors abort.
    void abort_unless_out_of_memory (gpuError_t ret, char const* call)
    {
        if (ret != AMREX_HIP_OR_CUDA(hipErrorOutOfMemory, cudaErrorMemoryAllocation)) {
            amrex::Abort(std::string("Arena: ") + call + " returned " + std::to_string(ret) + ": "
                         + AMREX_HIP_OR_CUDA(hipGetErrorString(ret), cudaGetErrorString(ret)));
        }
    }
#endif
}

const std::size_t Arena::align_size;

bool
Arena::isDeviceAccessible () const
{
#ifdef AMREX_USE_GPU
    return ! arena_info.use_cpu_memory;
#else
    return false;
#endif
}

bool
Arena::isHostAccessible () const
{
#ifdef AMREX_USE_GPU
    return (arena_info.use_cpu_memory ||
            arena_info.device_use_hostalloc ||
            arena_info.device_use_managed_memory);
#else
    return true;
#endif
}

bool
Arena::isManaged () const
{
#ifdef AMREX_USE_GPU
    return (! arena_info.use_cpu_memory)
        && (! arena_info.device_use_hostalloc)
        &&    arena_info.device_use_managed_memory;
#else
    return false;
#endif
}

bool
Arena::isDevice () const
{
#ifdef AMREX_USE_GPU
    return (! arena_info.use_cpu_memory)
        && (! arena_info.device_use_hostalloc)
        && (! arena_info.device_use_managed_memory);
#else
    return false;
#endif
}

bool
Arena::isPinned () const
{
#ifdef AMREX_USE_GPU
    return (! arena_info.use_cpu_memory)
        &&    arena_info.device_use_hostalloc;
#else
    return false;
#endif
}

bool
Arena::hasFreeDeviceMemory (std::size_t)
{
    return true;
}

#ifdef AMREX_USE_GPU
void
Arena::streamOrderedFree (void* pt, gpuStream_t stream)
{
    amrex::ignore_unused(stream);

    if (!isStreamOrderedArena()) {
        // A background thread is not part of the main thread's no-sync
        // region, and must not read that thread's flag.
        if (!BackgroundThread::isWorkThread() && Gpu::inNoSyncRegion()) {
            // Kernels that use the data may still be queued.
            Gpu::freeAsync(this, pt);
        } else {
            free(pt);
        }
    } else {
        amrex::Abort("Arena::streamOrderedFree: arena reports stream-ordered semantics "
                     "but does not override streamOrderedFree.");
    }
}
#endif

void
Arena::registerForProfiling ([[maybe_unused]] const std::string& memory_name)
{
#ifdef AMREX_TINY_PROFILING
    AMREX_ALWAYS_ASSERT(m_profiler.m_do_profiling == false);
    m_profiler.m_do_profiling =
        TinyProfiler::RegisterArena(memory_name, m_profiler.m_profiling_stats);
#endif
}

void
Arena::deregisterFromProfiling ()
{
#ifdef AMREX_TINY_PROFILING
    if (m_profiler.m_do_profiling) {
        TinyProfiler::DeregisterArena(m_profiler.m_profiling_stats);
        m_profiler.m_do_profiling = false;
        m_profiler.m_profiling_stats.clear();
        m_profiler.m_currently_allocated.clear();
    }
#endif
}

std::size_t
Arena::align (std::size_t s)
{
    return amrex::aligned_size(align_size, s);
}

void*
Arena::allocate_system (std::size_t nbytes) // NOLINT(readability-make-member-function-const)
{
    void * p;
#ifdef AMREX_USE_GPU
    if (arena_info.use_cpu_memory)
    {
#endif

#ifndef _WIN32
        p = std::aligned_alloc(align_size, nbytes);
#else
        p = _aligned_malloc(nbytes, align_size);
#endif

        if (!p) {
            freeUnused_protected();
#ifndef _WIN32
            p = std::aligned_alloc(align_size, nbytes);
#else
            p = _aligned_malloc(nbytes, align_size);
#endif
        }
        if (!p) {
            amrex::ErrorStream() <<
                "Out of CPU memory: got nullptr from std::aligned_alloc\n";
            throw_out_of_memory("CPU memory", nbytes, "std::aligned_alloc returned nullptr");
        }

#ifndef _WIN32
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wmaybe-uninitialized"
#endif
        if (p && (nbytes > 0) && arena_info.device_use_hostalloc) { mlock(p, nbytes); }
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC diagnostic pop
#endif
#endif

#ifdef AMREX_USE_GPU
    }
#if defined(AMREX_USE_LOOM)
    // LOOM: HRX buffers through amrex_loom; nullptr means out of memory.
    else if (arena_info.device_use_hostalloc)
    {
        p = amrex_loom::pinned_malloc(nbytes);
        if (!p) {
            freeUnused_protected();
            p = amrex_loom::pinned_malloc(nbytes);
        }
        if (!p) {
            amrex::ErrorStream() <<
                "Out of CPU pinned memory: got nullptr from host malloc\n";
            throw_out_of_memory("CPU pinned memory", nbytes,
                                "amrex_loom::pinned_malloc returned nullptr");
        }
    }
    else
    {
        std::size_t free_mem_avail = Gpu::Device::freeMemAvailable();
        if (nbytes >= free_mem_avail) {
            freeUnused_protected(); // For CArena, mutex has already acquired
        }
        // Documented exclusion: the LOOM backend has no managed memory.
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!arena_info.device_use_managed_memory,
                                         "Managed memory is not supported on this system");
        p = amrex_loom::device_malloc(nbytes);
        if (!p) {
            freeUnused_protected();
            p = amrex_loom::device_malloc(nbytes);
        }
        if (!p) {
            throw_out_of_memory("GPU device memory", nbytes,
                                "amrex_loom::device_malloc returned nullptr");
        }
    }
#else
    else if (arena_info.device_use_hostalloc)
    {
        AMREX_HIP_OR_CUDA_OR_SYCL(
            auto ret = hipHostMalloc(&p, nbytes, hipHostMallocMapped | hipHostMallocNonCoherent);
            if (ret != hipSuccess) { p = nullptr; (void)hipGetLastError(); },
            auto ret = cudaHostAlloc(&p, nbytes, cudaHostAllocMapped);
            if (ret != cudaSuccess) { p = nullptr; (void)cudaGetLastError(); },
            p = sycl::aligned_alloc_host(align_size, nbytes, Gpu::Device::syclContext())
        );

        if (!p) {
            freeUnused_protected();
            AMREX_HIP_OR_CUDA_OR_SYCL(
                ret = hipHostMalloc(&p, nbytes, hipHostMallocMapped | hipHostMallocNonCoherent);
                if (ret != hipSuccess) { p = nullptr; (void)hipGetLastError(); },
                ret = cudaHostAlloc(&p, nbytes, cudaHostAllocMapped);
                if (ret != cudaSuccess) { p = nullptr; (void)cudaGetLastError(); },
                p = sycl::aligned_alloc_host(align_size, nbytes, Gpu::Device::syclContext())
            );
        }

        if (!p) {
#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)
            abort_unless_out_of_memory(ret, AMREX_HIP_OR_CUDA("hipHostMalloc", "cudaHostAlloc"));
#endif
            amrex::ErrorStream() <<
                "Out of CPU pinned memory: got nullptr from host malloc\n";
            std::string msg = "";
            AMREX_HIP_OR_CUDA_OR_SYCL(
                msg = "hipHostMalloc returned " + std::to_string(ret) +
                      ": " + hipGetErrorString(ret),
                msg = "cudaHostAlloc returned " + std::to_string(ret) +
                      ": " + cudaGetErrorString(ret),
                msg = "sycl::aligned_alloc_host returned nullptr"
            );
            throw_out_of_memory("CPU pinned memory", nbytes, msg);
        }
    }
    else
    {
        std::size_t free_mem_avail = Gpu::Device::freeMemAvailable();
        if (nbytes >= free_mem_avail) {
            free_mem_avail += freeUnused_protected(); // For CArena, mutex has already acquired
            if (abort_on_out_of_gpu_memory && nbytes >= free_mem_avail &&
                arena_info.device_use_managed_memory) {
                throw_out_of_memory("GPU memory", nbytes,
                                    "Free memory: " + std::to_string(free_mem_avail));
            }
        }

        if (arena_info.device_use_managed_memory)
        {
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(Gpu::Device::managedMemorySupported(),
                                             "Managed memory is not supported on this system");

            AMREX_HIP_OR_CUDA_OR_SYCL(
                auto ret = hipMallocManaged(&p, nbytes);
                if (ret != hipSuccess) { p = nullptr; (void)hipGetLastError(); },
                auto ret = cudaMallocManaged(&p, nbytes);
                if (ret != cudaSuccess) { p = nullptr; (void)cudaGetLastError(); },
                p = sycl::aligned_alloc_shared(align_size, nbytes, Gpu::Device::syclDevice(),
                                               Gpu::Device::syclContext())
            );

            if (!p) {
                freeUnused_protected();
                AMREX_HIP_OR_CUDA_OR_SYCL(
                    ret = hipMallocManaged(&p, nbytes);
                    if (ret != hipSuccess) { p = nullptr; (void)hipGetLastError(); },
                    ret = cudaMallocManaged(&p, nbytes);
                    if (ret != cudaSuccess) { p = nullptr; (void)cudaGetLastError(); },
                    p = sycl::aligned_alloc_shared(align_size, nbytes, Gpu::Device::syclDevice(),
                                                   Gpu::Device::syclContext())
                );
            }

            if (!p) {
#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)
                abort_unless_out_of_memory(ret, AMREX_HIP_OR_CUDA("hipMallocManaged", "cudaMallocManaged"));
#endif
                std::string msg = "";
                AMREX_HIP_OR_CUDA_OR_SYCL(
                    msg = "hipMallocManaged returned " + std::to_string(ret) +
                          ": " + hipGetErrorString(ret),
                    msg = "cudaMallocManaged returned " + std::to_string(ret) +
                          ": " + cudaGetErrorString(ret),
                    msg = "sycl::aligned_alloc_shared returned nullptr"
                );
                throw_out_of_memory("GPU managed memory", nbytes, msg);
            }

#ifdef AMREX_USE_HIP
            // Otherwise atomiAdd won't work because we instruct the compiler to do unsafe atomics
            AMREX_HIP_SAFE_CALL(hipMemAdvise(p, nbytes, hipMemAdviseSetCoarseGrain,
                                             Gpu::Device::deviceId()));
#endif
            if (arena_info.device_set_readonly)
            {
                Gpu::Device::mem_advise_set_readonly(p, nbytes);
            }
            if (arena_info.device_set_preferred)
            {
                const int device = Gpu::Device::deviceId();
                Gpu::Device::mem_advise_set_preferred(p, nbytes, device);
            }
        }
        else
        {
            AMREX_HIP_OR_CUDA_OR_SYCL(
                auto ret = hipMalloc(&p, nbytes);
                if (ret != hipSuccess) { p = nullptr; (void)hipGetLastError(); },
                auto ret = cudaMalloc(&p, nbytes);
                if (ret != cudaSuccess) { p = nullptr; (void)cudaGetLastError(); },
                p = sycl::aligned_alloc_device(align_size, nbytes, Gpu::Device::syclDevice(),
                                               Gpu::Device::syclContext())
            );

            if (!p) {
                freeUnused_protected();
                AMREX_HIP_OR_CUDA_OR_SYCL(
                    ret = hipMalloc(&p, nbytes);
                    if (ret != hipSuccess) { p = nullptr; (void)hipGetLastError(); },
                    ret = cudaMalloc(&p, nbytes);
                    if (ret != cudaSuccess) { p = nullptr; (void)cudaGetLastError(); },
                    p = sycl::aligned_alloc_device(align_size, nbytes, Gpu::Device::syclDevice(),
                                                   Gpu::Device::syclContext())
                );
            }

            if (!p) {
#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)
                abort_unless_out_of_memory(ret, AMREX_HIP_OR_CUDA("hipMalloc", "cudaMalloc"));
#endif
                std::string msg = "";
                AMREX_HIP_OR_CUDA_OR_SYCL(
                    msg = "hipMalloc returned " + std::to_string(ret) +
                          ": " + hipGetErrorString(ret),
                    msg = "cudaMalloc returned " + std::to_string(ret) +
                          ": " + cudaGetErrorString(ret),
                    msg = "sycl::aligned_alloc_device returned nullptr"
                );
                throw_out_of_memory("GPU device memory", nbytes, msg);
            }
        }
    }
#endif // AMREX_USE_LOOM
#endif
    AMREX_ALWAYS_ASSERT(p != nullptr);
    return p;
}

void
Arena::deallocate_system (void* p, std::size_t nbytes) // NOLINT(readability-make-member-function-const)
{
#ifdef AMREX_USE_GPU
    if (arena_info.use_cpu_memory)
    {
#endif
        if (p && arena_info.device_use_hostalloc) { AMREX_MUNLOCK(p, nbytes); }
#ifndef _WIN32
        std::free(p);
#else
        _aligned_free(p);
#endif

#ifdef AMREX_USE_GPU
    }
    else if (arena_info.device_use_hostalloc)
    {
#if defined(AMREX_USE_LOOM)
        amrex_loom::pinned_free(p);
#else
        AMREX_HIP_OR_CUDA_OR_SYCL
            (AMREX_HIP_SAFE_CALL ( hipHostFree(p));,
             AMREX_CUDA_SAFE_CALL(cudaFreeHost(p));,
             sycl::free(p,Gpu::Device::syclContext()));
#endif
    }
    else
    {
#if defined(AMREX_USE_LOOM)
        amrex_loom::device_free(p);
#else
        AMREX_HIP_OR_CUDA_OR_SYCL
            (AMREX_HIP_SAFE_CALL ( hipFree(p));,
             AMREX_CUDA_SAFE_CALL(cudaFree(p));,
             sycl::free(p,Gpu::Device::syclContext()));
#endif
    }
#endif
}

namespace {

    class NullArena final
        : public Arena
    {
        void* alloc (std::size_t) override { return nullptr; }
        void free (void*) override {}
    };

    Arena* The_BArena ()
    {
        static BArena the_barena;
        return &the_barena;
    }
}

void
Arena::Initialize (bool minimal)
{
    if (initialized) { return; }
    initialized = true;

    // see reason on allowed reuse of the default CPU BArena in Arena::Finalize
    BL_ASSERT(the_arena == nullptr || the_arena == The_BArena());
    BL_ASSERT(the_async_arena == nullptr);
    BL_ASSERT(the_device_arena == nullptr || the_device_arena == The_BArena());
    BL_ASSERT(the_managed_arena == nullptr || the_managed_arena == The_BArena());
    BL_ASSERT(the_pinned_arena == nullptr);
    BL_ASSERT(the_cpu_arena == nullptr || the_cpu_arena == The_BArena());
    BL_ASSERT(the_comms_arena == nullptr || the_comms_arena == The_BArena());

    if (minimal) {
        the_pinned_arena_init_size = 0;
    } else {
#ifdef AMREX_USE_GPU
        Long const mem = Gpu::Device::totalGlobalMem() / Gpu::Device::numDevicePartners();
        // An integrated GPU shares its memory with the host. Leave more for the host.
        the_arena_init_size = Gpu::Device::isIntegrated() ? mem / 8L * 3L : mem / 4L * 3L;
#ifdef AMREX_USE_SYCL
        the_arena_init_size = std::min(the_arena_init_size, Gpu::Device::maxMemAllocSize());
#endif
#endif
    }

#ifdef AMREX_USE_GPU
    the_pinned_arena_release_threshold = Gpu::Device::totalGlobalMem() / Gpu::Device::numDevicePartners() / 2L;
#endif

    // Overwrite the initial size with environment variables
    if (char const* init_size_p = std::getenv("AMREX_THE_ARENA_INIT_SIZE")) {
        IParser iparser(init_size_p);
        auto exe = iparser.compileHost<0>();
        the_arena_init_size = exe();
    }

    CArena::Initialize();

    ParmParse pp("amrex");
    pp.queryAdd(        "the_arena_init_size",         the_arena_init_size);
    pp.queryAdd( "the_device_arena_init_size",  the_device_arena_init_size);
    pp.queryAdd("the_managed_arena_init_size", the_managed_arena_init_size);
    pp.queryAdd( "the_pinned_arena_init_size",  the_pinned_arena_init_size);
    pp.queryAdd(  "the_comms_arena_init_size",   the_comms_arena_init_size);
    pp.queryAdd(        "the_arena_release_threshold",         the_arena_release_threshold);
    pp.queryAdd( "the_device_arena_release_threshold",  the_device_arena_release_threshold);
    pp.queryAdd("the_managed_arena_release_threshold", the_managed_arena_release_threshold);
    pp.queryAdd( "the_pinned_arena_release_threshold",  the_pinned_arena_release_threshold);
    pp.queryAdd(  "the_comms_arena_release_threshold",   the_comms_arena_release_threshold);
    pp.queryAdd(        "the_arena_defragmentation",         the_arena_defragmentation);
    pp.queryAdd( "the_device_arena_defragmentation",  the_device_arena_defragmentation);
    pp.queryAdd("the_managed_arena_defragmentation", the_managed_arena_defragmentation);
    pp.queryAdd( "the_pinned_arena_defragmentation",  the_pinned_arena_defragmentation);
    pp.queryAdd(  "the_comms_arena_defragmentation",   the_comms_arena_defragmentation);
    pp.queryAdd("use_separate_comms_arena", use_separate_comms_arena);
    pp.queryAdd("the_arena_is_managed", the_arena_is_managed);
    pp.queryAdd("abort_on_out_of_gpu_memory", abort_on_out_of_gpu_memory);

    {
#ifdef AMREX_USE_GPU
        ArenaInfo ai{};
        ai.SetReleaseThreshold(the_arena_release_threshold);
        ai.SetDefragmentation(the_arena_defragmentation);
        if (the_arena_is_managed) {
            the_arena = new CArena(0, ai.SetPreferred());
            the_arena->registerForProfiling("Managed Memory");
        } else {
            the_arena = new CArena(0, ai.SetDeviceMemory());
            the_arena->registerForProfiling("Device Memory");
        }
        if (the_arena_init_size > 0) {
            BL_PROFILE("The_Arena::Initialize()");
            void *p = the_arena->alloc(static_cast<std::size_t>(the_arena_init_size));
            the_arena->free(p);
            the_arena->ResetMaxUsageCounter();
        }
#else
        the_arena = The_BArena();
#endif
    }

    the_async_arena = new SArena();
    the_async_arena->registerForProfiling("Async Memory");

#ifdef AMREX_USE_GPU
    if (the_arena->isDevice()) {
        the_device_arena = the_arena;
    } else {
        ArenaInfo ai{};
        ai.SetDeviceMemory();
        ai.SetReleaseThreshold(the_device_arena_release_threshold);
        ai.SetDefragmentation(the_device_arena_defragmentation);
        the_device_arena = new CArena(0, ai);
        the_device_arena->registerForProfiling("Device Memory");
    }
#else
    the_device_arena = The_BArena();
#endif

#ifdef AMREX_USE_GPU
    if (the_arena->isManaged()) {
        the_managed_arena = the_arena;
    } else {
        ArenaInfo ai{};
        ai.SetReleaseThreshold(the_managed_arena_release_threshold);
        ai.SetDefragmentation(the_managed_arena_defragmentation);
        the_managed_arena = new CArena(0, ai);
        the_managed_arena->registerForProfiling("Managed Memory");
    }
#else
    the_managed_arena = The_BArena();
#endif

    // When USE_CUDA=FALSE, we call mlock to pin the cpu memory.
    // When USE_CUDA=TRUE, we call cudaHostAlloc to pin the host memory.
    {
        ArenaInfo ai{};
        ai.SetHostAlloc();
        ai.SetReleaseThreshold(the_pinned_arena_release_threshold);
        ai.SetDefragmentation(the_pinned_arena_defragmentation);
        the_pinned_arena = new CArena(0, ai);
        the_pinned_arena->registerForProfiling("Pinned Memory");
    }

#ifdef AMREX_USE_GPU
    if (ParallelDescriptor::UseGpuAwareMpi()) {
        if (!use_separate_comms_arena) {
            the_comms_arena = the_device_arena;
        } else if (!(the_arena->isDevice()) &&
            the_device_arena_defragmentation == the_comms_arena_defragmentation)
        {
            the_comms_arena = the_device_arena;
        } else {
            ArenaInfo ai{};
            ai.SetDeviceMemory();
            ai.SetReleaseThreshold(the_comms_arena_release_threshold);
            ai.SetDefragmentation(the_comms_arena_defragmentation);
            the_comms_arena = new CArena(0, ai);
            the_comms_arena->registerForProfiling("Comms Memory");
        }
    } else {
        the_comms_arena = the_pinned_arena;
    }
#else
    {
        // A CArena reuses the MPI buffers instead of allocating new ones for
        // every communication.
        ArenaInfo ai{};
        ai.SetReleaseThreshold(the_comms_arena_release_threshold);
        ai.SetDefragmentation(the_comms_arena_defragmentation);
        the_comms_arena = new CArena(0, ai);
        the_comms_arena->registerForProfiling("Comms Memory");
    }
#endif

    if (the_device_arena_init_size > 0 && the_device_arena != the_arena) {
        BL_PROFILE("The_Device_Arena::Initialize()");
        void *p = the_device_arena->alloc(the_device_arena_init_size);
        the_device_arena->free(p);
        the_device_arena->ResetMaxUsageCounter();
    }

    if (the_managed_arena_init_size > 0 && the_managed_arena != the_arena
#ifdef AMREX_USE_GPU
        && Gpu::Device::managedMemorySupported()
#endif
        ) {
        BL_PROFILE("The_Managed_Arena::Initialize()");
        void *p = the_managed_arena->alloc(the_managed_arena_init_size);
        the_managed_arena->free(p);
        the_managed_arena->ResetMaxUsageCounter();
    }

    if (the_pinned_arena_init_size > 0) {
        BL_PROFILE("The_Pinned_Arena::Initialize()");
        void *p = the_pinned_arena->alloc(the_pinned_arena_init_size);
        the_pinned_arena->free(p);
        the_pinned_arena->ResetMaxUsageCounter();
    }

    if (the_comms_arena_init_size > 0 && the_comms_arena != the_arena
        && the_comms_arena != the_device_arena && the_comms_arena != the_pinned_arena) {
        BL_PROFILE("The_Comms_Arena::Initialize()");
        void *p = the_comms_arena->alloc(the_comms_arena_init_size);
        the_comms_arena->free(p);
        the_comms_arena->ResetMaxUsageCounter();
    }

    the_cpu_arena = The_BArena();
    the_cpu_arena->registerForProfiling("Cpu Memory");

    // Initialize the null arena
    auto* null_arena = The_Null_Arena();
    amrex::ignore_unused(null_arena);
}

void
Arena::PrintUsage (bool print_max_usage)
{
#ifdef AMREX_USE_GPU
    const int IOProc = ParallelDescriptor::IOProcessorNumber();
    {
        Long min_megabytes = Gpu::Device::totalGlobalMem() / (1024*1024);
        Long max_megabytes = min_megabytes;
        ParallelDescriptor::ReduceLongMin(min_megabytes, IOProc);
        ParallelDescriptor::ReduceLongMax(max_megabytes, IOProc);
#ifdef AMREX_USE_MPI
        amrex::Print() << "Total GPU global memory (MB) spread across MPI: ["
                       << min_megabytes << " ... " << max_megabytes << "]\n";
#else
        amrex::Print() << "Total GPU global memory (MB): " << min_megabytes << "\n";
#endif
    }
    {
        Long min_megabytes = Gpu::Device::freeMemAvailable() / (1024*1024);
        Long max_megabytes = min_megabytes;
        ParallelDescriptor::ReduceLongMin(min_megabytes, IOProc);
        ParallelDescriptor::ReduceLongMax(max_megabytes, IOProc);
#ifdef AMREX_USE_MPI
        amrex::Print() << "Free  GPU global memory (MB) spread across MPI: ["
                       << min_megabytes << " ... " << max_megabytes << "]\n";
#else
        amrex::Print() << "Free  GPU global memory (MB): " << min_megabytes << "\n";
#endif
    }
#endif
    if (The_Arena()) {
        auto* p = dynamic_cast<CArena*>(The_Arena());
        if (p) {
            p->PrintUsage("The         Arena", print_max_usage);
        }
    }
    if (The_Device_Arena() && The_Device_Arena() != The_Arena()) {
        auto* p = dynamic_cast<CArena*>(The_Device_Arena());
        if (p) {
            p->PrintUsage("The  Device Arena", print_max_usage);
        }
    }
    if (The_Managed_Arena() && The_Managed_Arena() != The_Arena()) {
        auto* p = dynamic_cast<CArena*>(The_Managed_Arena());
        if (p) {
            p->PrintUsage("The Managed Arena", print_max_usage);
        }
    }
    if (The_Pinned_Arena()) {
        auto* p = dynamic_cast<CArena*>(The_Pinned_Arena());
        if (p) {
            p->PrintUsage("The  Pinned Arena", print_max_usage);
        }
    }
    if (The_Comms_Arena() && The_Comms_Arena() != The_Device_Arena()
         && The_Comms_Arena() != The_Pinned_Arena()) {
        auto* p = dynamic_cast<CArena*>(The_Comms_Arena());
        if (p) {
            p->PrintUsage("The   Comms Arena", print_max_usage);
        }
    }
}

void
Arena::PrintUsageToStream (std::ostream& os, std::string const& space)
{
#ifdef AMREX_USE_GPU
    Long megabytes = Gpu::Device::totalGlobalMem() / (1024*1024);
    os << space << "Total GPU global memory (MB): " << megabytes << "\n";

    megabytes = Gpu::Device::freeMemAvailable() / (1024*1024);
    os << space << "Free  GPU global memory (MB): " << megabytes << "\n";
#endif

    if (The_Arena()) {
        auto* p = dynamic_cast<CArena*>(The_Arena());
        if (p) {
            p->PrintUsage(os, "The         Arena", space);
        }
    }
    if (The_Device_Arena() && The_Device_Arena() != The_Arena()) {
        auto* p = dynamic_cast<CArena*>(The_Device_Arena());
        if (p) {
            p->PrintUsage(os, "The  Device Arena", space);
        }
    }
    if (The_Managed_Arena() && The_Managed_Arena() != The_Arena()) {
        auto* p = dynamic_cast<CArena*>(The_Managed_Arena());
        if (p) {
            p->PrintUsage(os, "The Managed Arena", space);
        }
    }
    if (The_Pinned_Arena()) {
        auto* p = dynamic_cast<CArena*>(The_Pinned_Arena());
        if (p) {
            p->PrintUsage(os, "The  Pinned Arena", space);
        }
    }
    if (The_Comms_Arena() && The_Comms_Arena() != The_Device_Arena()
        && The_Comms_Arena() != The_Pinned_Arena()) {
        auto* p = dynamic_cast<CArena*>(The_Comms_Arena());
        if (p) {
            p->PrintUsage(os, "The   Comms Arena", space);
        }
    }
}

void
Arena::PrintUsageToFiles (const std::string& filename, const std::string& message)
{
    std::ofstream ofs(filename+"."+std::to_string(ParallelDescriptor::MyProc()),
                      std::ios_base::app);
    if (!ofs.is_open()) {
        amrex::Error("Could not open file for appending in amrex::Arena::PrintUsageToFiles()");
    }

    ofs << message << "\n";

    PrintUsageToStream(ofs, "    ");

    ofs << "\n";
}

void
Arena::throw_out_of_memory (std::string const& memory_type, std::size_t nbytes,
                            std::string const& error_msg)
{
    std::ostringstream ss;

    ss << "Arena out of memory!!!\n";
    ss << "Bytes to allocate: " << nbytes << " (" << nbytes/(1024*1024) << " MiB)\n";
    ss << "Memory type: " << memory_type << '\n';
    ss << "MPI rank: " << ParallelDescriptor::MyProc() << '\n';
    ss << "Error: " << error_msg << '\n';

#ifdef AMREX_TINY_PROFILING
    ss << "\n\nTinyProfiler call stack:\n\n";
    TinyProfiler::PrintCallStack(ss);

    ss << "\n\nTinyProfiler memory usage so far:\n\n";
    TinyProfiler::PrintMemoryUsage(&ss, true);
#endif

    ss << "\nAMReX Arena usage so far:\n\n";
    PrintUsageToStream(ss, "");

    throw OutOfMemoryError(ss.str());
}

void
Arena::Finalize ()
{
#ifdef AMREX_USE_GPU
    // Release memory still held by Gpu::freeAsync before the arenas are
    // deleted.  Otherwise the deferred frees would be applied to arenas that
    // no longer exist when the streams are synchronized later.
    Gpu::clearFreeAsyncBuffer();

    if (amrex::Verbose() > 0) {
#else
    if (amrex::Verbose() > 1) {
#endif
        PrintUsage(true);
    }

    initialized = false;

    // we reset Arenas unless they are the default "CPU malloc/free" BArena
    // this is because we want to allow users to free their UB objects
    // that they forgot to destruct after amrex::Finalize():
    //   amrex::Initialize(...);
    //   MultiFab mf(...);  // this should be scoped in { ... }
    //   amrex::Finalize();
    // mf cannot be used now, but it can at least be freed without a segfault
    if (!dynamic_cast<BArena*>(the_comms_arena)) {
        if (the_comms_arena != the_device_arena && the_comms_arena != the_pinned_arena) {
            delete the_comms_arena;
        }
        the_comms_arena = nullptr;
    }

    if (!dynamic_cast<BArena*>(the_device_arena)) {
        if (the_device_arena != the_arena) {
            delete the_device_arena;
        }
        the_device_arena = nullptr;
    }

    if (!dynamic_cast<BArena*>(the_managed_arena)) {
        if (the_managed_arena != the_arena) {
            delete the_managed_arena;
        }
        the_managed_arena = nullptr;
    }

    if (!dynamic_cast<BArena*>(the_arena)) {
        delete the_arena;
        the_arena = nullptr;
    }

    delete the_async_arena;
    the_async_arena = nullptr;

    delete the_pinned_arena;
    the_pinned_arena = nullptr;

    if (!dynamic_cast<BArena*>(the_cpu_arena)) {
        delete the_cpu_arena;
        the_cpu_arena = nullptr;
    }

    The_BArena()->deregisterFromProfiling();

    CArena::Finalize();
}

bool
Arena::IsInitialized ()
{
    return initialized;
}

Arena*
The_Arena ()
{
    if        (the_arena) {
        return the_arena;
    } else {
        return The_Null_Arena();
    }
}

Arena*
The_Async_Arena ()
{
    if        (the_async_arena) {
        return the_async_arena;
    } else {
        return The_Null_Arena();
    }
}

Arena*
The_Device_Arena ()
{
    if        (the_device_arena) {
        return the_device_arena;
    } else {
        return The_Null_Arena();
    }
}

Arena*
The_Managed_Arena ()
{
    if        (the_managed_arena) {
        return the_managed_arena;
    } else {
        return The_Null_Arena();
    }
}

Arena*
The_Pinned_Arena ()
{
    if        (the_pinned_arena) {
        return the_pinned_arena;
    } else {
        return The_Null_Arena();
    }
}

Arena*
The_Cpu_Arena ()
{
    if        (the_cpu_arena) {
        return the_cpu_arena;
    } else {
        return The_Null_Arena();
    }
}

Arena*
The_Comms_Arena ()
{
    if        (the_comms_arena) {
        return the_comms_arena;
    } else {
        return The_Null_Arena();
    }
}

Arena*
The_Null_Arena ()
{
    static NullArena the_null_arena;
    return &the_null_arena;
}

/// \cond DOXYGEN_IGNORE
#ifdef AMREX_TINY_PROFILING

Arena::ArenaProfiler::~ArenaProfiler ()
{
    if (m_do_profiling) {
        TinyProfiler::DeregisterArena(m_profiling_stats);
    }
}

#else

Arena::ArenaProfiler::~ArenaProfiler () = default;

#endif

void Arena::ArenaProfiler::profile_alloc ([[maybe_unused]] void* ptr,
                                          [[maybe_unused]] std::size_t nbytes) {
#ifdef AMREX_TINY_PROFILING
    if (m_do_profiling) {
        std::scoped_lock lock(m_arena_profiler_mutex);
        MemStat* stat = TinyProfiler::memory_alloc(nbytes, m_profiling_stats);
        if (stat) {
            m_currently_allocated.insert({ptr, {stat, nbytes}});
        }
    }
#endif
}

void Arena::ArenaProfiler::profile_free ([[maybe_unused]] void* ptr) {
#ifdef AMREX_TINY_PROFILING
    if (m_do_profiling) {
        std::scoped_lock lock(m_arena_profiler_mutex);
        auto it = m_currently_allocated.find(ptr);
        if (it != m_currently_allocated.end()) {
            auto [stat, nbytes] = it->second;
            TinyProfiler::memory_free(nbytes, stat);
            m_currently_allocated.erase(it);
        }
    }
#endif
}
/// \endcond

std::pair<std::size_t,std::size_t> detail::arena_bytes () {
    if (auto* carena = dynamic_cast<CArena*>(The_Arena())) {
        return {carena->heap_space_actually_used(), carena->heap_space_used()};
    }
    return {0, 0};
}

}
