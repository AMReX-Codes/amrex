
#include <AMReX_Arena.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_GpuSequencer.H>
#include <AMReX_GpuLaunch.H>
#include <AMReX_Machine.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>

#ifdef AMREX_USE_HYPRE
#  include <_hypre_utilities.h>
#endif

#include <iostream>
#include <algorithm>
#include <array>
#include <atomic>
#include <cstdlib>
#include <exception>
#include <iterator>
#include <limits>
#include <map>
#include <string>
#include <unordered_set>
#include <vector>

#if defined(AMREX_USE_CUDA)
#include <cuda_profiler_api.h>
#if defined(AMREX_PROFILING) || defined (AMREX_TINY_PROFILING)
#if __has_include(<nvtx3/nvtx3.hpp>)
#  include <nvtx3/nvtx3.hpp>
#elif __has_include(<nvtx3/nvToolsExt.h>)
#  include <nvtx3/nvToolsExt.h>
#else
#  include <nvToolsExt.h>
#endif
#endif
#endif

#if defined(AMREX_USE_HIP)
#include <hip/hip_runtime.h>
#if defined(AMREX_USE_ROCTX)
#include <rocprofiler-sdk-roctx/roctx.h>
#endif
#endif

#ifdef AMREX_USE_ACC
#include <openacc.h>

extern "C" {
    void amrex_initialize_acc (int);
    void amrex_finalize_acc ();
    void amrex_set_acc_stream (int);
}
#endif

#ifdef AMREX_USE_SYCL
namespace {
    auto amrex_sycl_error_handler = [] (sycl::exception_list exceptions) {
        for (std::exception_ptr const& e : exceptions) {
            try {
                std::rethrow_exception(e);
            } catch (sycl::exception const& ex) {
                amrex::Abort(std::string("Async SYCL exception: ")+ex.what()+"!!!!!");
            }
        }
    };
}
#endif

#if defined(AMREX_USE_HIP) && defined(HIP_VERSION_MAJOR) && (HIP_VERSION_MAJOR <= 6)
namespace {
    __host__ __device__ void amrex_check_wavefront_size () {
#ifdef __HIP_DEVICE_COMPILE__
        // * https://github.com/AMReX-Codes/amrex/issues/3792
        //   __AMDGCN_WAVEFRONT_SIZE is valid in device code only.
        //   Thus we have to check it this way.
        // * https://github.com/AMReX-Codes/amrex/issues/4270
        //   __AMDGCN_WAVEFRONT_SIZE will be deprecated.
#ifdef __AMDGCN_WAVEFRONT_SIZE
        static_assert(__AMDGCN_WAVEFRONT_SIZE == AMREX_AMDGCN_WAVEFRONT_SIZE,
                      "Please let the amrex team know if you encounter this");
#endif
#endif
    }
}
#endif

namespace amrex::Gpu {

#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)
namespace {
// One reusable event per waited stream (Device::streamWaitStream): a wait
// captures the event's state when it is enqueued, so recording the event
// again later does not affect it.
std::mutex g_stream_event_mutex;
std::map<gpuStream_t, AMREX_HIP_OR_CUDA(hipEvent_t, cudaEvent_t)> g_stream_events;
}
#endif

#ifdef AMREX_USE_GPU
namespace {
// A stream's wait list longer than this is released (by event or host wait).
constexpr std::size_t max_wait_list_size = 100;
#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)
// More retired wait lists than this on one stream make the host wait for
// the oldest, so that the memory they hold stays bounded.
constexpr std::size_t max_event_frees = 16;
#endif
}
#endif

int Device::device_id = 0;
int Device::num_devices_used = 0;
int Device::num_device_partners = 1;
int Device::verbose = 0;
#ifdef AMREX_USE_GPU
int Device::max_gpu_streams = 4;
#else
int Device::max_gpu_streams = 1;
#endif

#ifdef AMREX_USE_GPU
dim3 Device::numThreadsMin      = dim3(1, 1, 1);
dim3 Device::numThreadsOverride = dim3(0, 0, 0);
dim3 Device::numBlocksOverride  = dim3(0, 0, 0);
unsigned int Device::max_blocks_per_launch = 2560;

Vector<StreamManager>   Device::gpu_stream_pool;
Vector<int>             Device::gpu_stream_index;
gpuDeviceProp_t         Device::device_prop;
int                     Device::memory_pools_supported = 0;
#ifdef AMREX_USE_GPU
Vector<Device::ExternalStream> Device::external_stream_stack;
#endif

constexpr int Device::warp_size;

#ifdef AMREX_USE_SYCL
std::unique_ptr<sycl::context> Device::sycl_context;
std::unique_ptr<sycl::device>  Device::sycl_device;
#endif

namespace {

#if defined(__CUDACC__)
    AMREX_GPU_GLOBAL void emptyKernel() {}
#endif

    void InitializeGraph(int graph_size)
    {
        amrex::ignore_unused(graph_size);

#if defined(__CUDACC__) && defined(AMREX_USE_CUDA)

        BL_PROFILE("InitGraph");

        int streams = Gpu::Device::numGpuStreams();
        cudaGraphExec_t graphExec{};
        for (int n=0; n<(graph_size); ++n)
        {
            Gpu::Device::startGraphRecording((n == 0), NULL, NULL, 0);

            // ..................
            Gpu::Device::setStreamIndex(n%streams);
            emptyKernel<<<1, 1, 0, Gpu::gpuStream()>>>();
            // ..................

            graphExec = Gpu::Device::stopGraphRecording((n == (graph_size-1)));
        }
        AMREX_CUDA_SAFE_CALL(cudaGraphExecDestroy(graphExec));
#endif
    }
}

[[nodiscard]] gpuStream_t&
StreamManager::getStream () {
    return m_stream;
}

gpuStream_t const&
StreamManager::getStream () const {
    return m_stream;
}

void
StreamManager::sync () {
    decltype(m_free_wait_list) new_empty_wait_list{};
#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)
    decltype(m_event_frees) event_frees{};
#endif

    {
        // lock mutex before accessing and modifying member variables
        std::lock_guard<std::mutex> lock(m_mutex);
        m_free_wait_list.swap(new_empty_wait_list);
#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)
        m_event_frees.swap(event_frees);
#endif
    }
    // unlock mutex before stream sync and memory free
    // to avoid deadlocks from the CArena mutex

    // actual stream sync
#ifdef AMREX_USE_SYCL
    try {
        m_stream.queue->wait_and_throw();
    } catch (sycl::exception const& ex) {
        for (auto [arena, mem] : new_empty_wait_list) {
            arena->free(mem);
        }
        new_empty_wait_list.clear();
        amrex::Abort(std::string("streamSynchronize: ")+ex.what()+"!!!!!");
    }
#elif defined(AMREX_USE_LOOM)
    amrex_loom::stream_synchronize(m_stream);
#else
    AMREX_HIP_OR_CUDA( AMREX_HIP_SAFE_CALL(hipStreamSynchronize(m_stream));,
                       AMREX_CUDA_SAFE_CALL(cudaStreamSynchronize(m_stream)); )
#endif

    // synconizing the stream may have taken a long time and
    // there may be new kernels launched already, so we free memory
    // according to the state from before the stream was synced

    for (auto [arena, mem] : new_empty_wait_list) {
        arena->free(mem);
    }
#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)
    // Their events were recorded on this stream, before the sync.
    for (auto& ef : event_frees) {
        AMREX_HIP_OR_CUDA( AMREX_HIP_SAFE_CALL(hipEventDestroy(ef.event));,
                           AMREX_CUDA_SAFE_CALL(cudaEventDestroy(ef.event)); )
        for (auto [arena, mem] : ef.frees) {
            arena->free(mem);
        }
    }
#endif
}

void
StreamManager::limit_wait_list (std::size_t size)
{
    // Limit the number of memory allocations in m_free_wait_list
    // in case the stream is never synchronized
    if (size <= max_wait_list_size) { return; }
#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)
    // Inside a Gpu::StreamOrderedRegion nothing else waits for the stream,
    // so a host wait here would be the only one: release the list once an
    // event recorded after its work has completed instead.
    if (Gpu::inStreamOrderedRegion()) {
        // An event recorded during graph capture cannot be queried.
        AMREX_HIP_OR_CUDA(hipStreamCaptureStatus, cudaStreamCaptureStatus) status{};
        AMREX_HIP_OR_CUDA(
            AMREX_HIP_SAFE_CALL(hipStreamIsCapturing(m_stream, &status));,
            AMREX_CUDA_SAFE_CALL(cudaStreamIsCapturing(m_stream, &status)); )
        if (status == AMREX_HIP_OR_CUDA(hipStreamCaptureStatusNone,
                                        cudaStreamCaptureStatusNone)) {
            retire_wait_list();
            return;
        }
    }
#endif
    sync();
}

#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)
void
StreamManager::retire_wait_list ()
{
    // Only take the lists under the lock. The GPU runtime calls below are
    // made without it, so that they do not hold up free_async on other
    // threads: none of them is guaranteed to return quickly.
    EventFrees ef{};
    std::deque<EventFrees> pending;
    {
        std::lock_guard<std::mutex> lock(m_mutex);
        ef.frees.swap(m_free_wait_list);
        pending.swap(m_event_frees);
    }

    if (!ef.frees.empty()) {
        // Every free in the list was deferred after the work that uses it
        // was queued on this stream, so an event recorded now follows that
        // work.
        AMREX_HIP_OR_CUDA(
            AMREX_HIP_SAFE_CALL(hipEventCreateWithFlags(&ef.event, hipEventDisableTiming));
            AMREX_HIP_SAFE_CALL(hipEventRecord(ef.event, m_stream));,
            AMREX_CUDA_SAFE_CALL(cudaEventCreateWithFlags(&ef.event, cudaEventDisableTiming));
            AMREX_CUDA_SAFE_CALL(cudaEventRecord(ef.event, m_stream)); )
        pending.push_back(std::move(ef));
    }

    // Events on one stream complete in the order they were recorded. (Lists
    // that two threads retire at the same time can be put back out of that
    // order, which only delays their release.)
    std::deque<EventFrees> released;
    while (!pending.empty()) {
        auto err = AMREX_HIP_OR_CUDA(hipEventQuery, cudaEventQuery)(pending.front().event);
        if (err == AMREX_HIP_OR_CUDA(hipErrorNotReady, cudaErrorNotReady)) {
#if defined(AMREX_USE_HIP) && defined(HIP_VERSION_MAJOR) && (HIP_VERSION_MAJOR <= 6)
            // ROCm 6 keeps every return code as the last error. Clear this one, so
            // that a later AMREX_GPU_ERROR_CHECK does not report it.
            (void)hipGetLastError();
#endif
            break;
        }
        AMREX_HIP_OR_CUDA( AMREX_HIP_SAFE_CALL(err);, AMREX_CUDA_SAFE_CALL(err); )
        released.push_back(std::move(pending.front()));
        pending.pop_front();
    }
    if (pending.size() > max_event_frees) {
        AMREX_HIP_OR_CUDA( AMREX_HIP_SAFE_CALL(hipEventSynchronize(pending.front().event));,
                           AMREX_CUDA_SAFE_CALL(cudaEventSynchronize(pending.front().event)); )
        released.push_back(std::move(pending.front()));
        pending.pop_front();
    }

    if (!pending.empty()) {
        // Put back the lists that are still pending, ahead of any that
        // another thread retired in the meantime.
        std::lock_guard<std::mutex> lock(m_mutex);
        for (auto& e : m_event_frees) { pending.push_back(std::move(e)); }
        m_event_frees.swap(pending);
    }

    // Free without the lock, to avoid deadlocks from the CArena mutex.
    for (auto& r : released) {
        AMREX_HIP_OR_CUDA( AMREX_HIP_SAFE_CALL(hipEventDestroy(r.event));,
                           AMREX_CUDA_SAFE_CALL(cudaEventDestroy(r.event)); )
        for (auto [arena, mem] : r.frees) {
            arena->free(mem);
        }
    }
}
#endif

void
StreamManager::free_async (Arena* arena, void* mem) {
    if (arena->isDeviceAccessible()) {
        std::size_t free_wait_list_size = 0;
        {
            // lock mutex before accessing and modifying member variables
            std::lock_guard<std::mutex> lock(m_mutex);
            m_free_wait_list.emplace_back(arena, mem);
            free_wait_list_size = m_free_wait_list.size();
        }
        limit_wait_list(free_wait_list_size);
    } else {
        arena->free(mem);
    }
}

Vector<std::pair<Arena*, void*>>
StreamManager::take_wait_list () {
    decltype(m_free_wait_list) taken{};
#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)
    decltype(m_event_frees) event_frees{};
#endif
    {
        std::lock_guard<std::mutex> lock(m_mutex);
        m_free_wait_list.swap(taken);
#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)
        m_event_frees.swap(event_frees);
#endif
    }
#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)
    // The lists retired behind an event go with the rest: the stream that
    // takes them is ordered after this one.
    for (auto& ef : event_frees) {
        AMREX_HIP_OR_CUDA( AMREX_HIP_SAFE_CALL(hipEventDestroy(ef.event));,
                           AMREX_CUDA_SAFE_CALL(cudaEventDestroy(ef.event)); )
        taken.insert(taken.end(), ef.frees.begin(), ef.frees.end());
    }
#endif
    return taken;
}

void
StreamManager::add_to_wait_list (Vector<std::pair<Arena*, void*>>&& frees) {
    if (frees.empty()) { return; }
    std::size_t free_wait_list_size = 0;
    {
        std::lock_guard<std::mutex> lock(m_mutex);
        m_free_wait_list.insert(m_free_wait_list.end(), frees.begin(), frees.end());
        free_wait_list_size = m_free_wait_list.size();
    }
    limit_wait_list(free_wait_list_size);
}

std::size_t
StreamManager::wait_list_size () {
    // lock mutex before accessing member variables
    std::lock_guard<std::mutex> lock(m_mutex);
    std::size_t n = m_free_wait_list.size();
#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)
    for (auto const& ef : m_event_frees) { n += ef.frees.size(); }
#endif
    return n;
}

#endif

#ifdef AMREX_USE_GPU
namespace {
    // Apply the machine's CPU/GPU affinity to a rank-in-node order.
    int machine_device_id (int id, int ngpus)
    {
        if (Machine::name() == "nersc.perlmutter") {
            // The CPU/GPU mapping on perlmutter has the reverse order.
            return ngpus - id - 1;
        } else if (Machine::name() == "olcf.frontier" && ngpus == 8) {
            // The CPU/GPU mapping on fronter is documented at
            // https://docs.olcf.ornl.gov/systems/frontier_user_guide.html
            constexpr std::array<int,8> gpu_order = {4,5,2,3,6,7,0,1};
            return gpu_order[id];
        } else {
            return id;
        }
    }
}
#endif

#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP) || defined(AMREX_USE_LOOM)
namespace {
    int preinit_device_id = -1;
    int preinit_local_rank = -1;

    // Is the GPU selected before MPI_Init usable on all ranks? The launcher's
    // local ranks must be unique within each node.
    bool use_preinit_device ()
    {
        bool r = preinit_device_id >= 0;
#ifdef AMREX_USE_MPI
        if (ParallelDescriptor::NProcs() > 1) {
#if defined(OPEN_MPI)
            int split_type = OMPI_COMM_TYPE_NODE;
#else
            int split_type = MPI_COMM_TYPE_SHARED;
#endif
            MPI_Comm node_comm;
            MPI_Comm_split_type(ParallelDescriptor::Communicator(), split_type, 0,
                                MPI_INFO_NULL, &node_comm);
            int nlocal = 0;
            MPI_Comm_size(node_comm, &nlocal);
            std::vector<int> local_ranks(nlocal);
            MPI_Allgather(&preinit_local_rank, 1, MPI_INT, local_ranks.data(), 1, MPI_INT,
                          node_comm);
            MPI_Comm_free(&node_comm);
            std::sort(local_ranks.begin(), local_ranks.end());
            r = r && std::adjacent_find(local_ranks.begin(), local_ranks.end())
                == local_ranks.end();
            ParallelDescriptor::ReduceBoolAnd(r);
        }
#endif
        return r;
    }
}
#endif

int SelectDeviceBeforeMPIInit ()
{
#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP) || defined(AMREX_USE_LOOM)
    if (preinit_device_id >= 0) { return preinit_device_id; }

#ifdef AMREX_USE_MPI
    int mpi_initialized = 0;
    MPI_Initialized(&mpi_initialized);
    if (mpi_initialized) { return -1; }
#endif

    // MPI-specific variables first, because mpirun inside a Slurm job
    // may inherit SLURM_LOCALID from the batch script.
    int local_rank = -1;
    for (char const* name : {"OMPI_COMM_WORLD_LOCAL_RANK", "MV2_COMM_WORLD_LOCAL_RANK",
                             "MPI_LOCALRANKID", "PALS_LOCAL_RANKID", "MPT_LRANK",
                             "FLUX_TASK_LOCAL_ID", "JSM_NAMESPACE_LOCAL_RANK",
                             "PMI_LOCAL_RANK", "SLURM_LOCALID"})
    {
        if (char const* value = std::getenv(name)) {
            char* end = nullptr;
            long r = std::strtol(value, &end, 10);
            if (end != value && *end == '\0' && r >= 0 && r <= std::numeric_limits<int>::max()) {
                local_rank = static_cast<int>(r);
            }
            break;
        }
    }
    if (local_rank < 0) { return -1; }

    int ngpus = 0;
#if defined(AMREX_USE_LOOM)
    ngpus = amrex_loom::device_count();
    if (ngpus <= 0) { return -1; }
#else
    if (AMREX_HIP_OR_CUDA(hipGetDeviceCount(&ngpus) != hipSuccess,
                          cudaGetDeviceCount(&ngpus) != cudaSuccess) || ngpus <= 0)
    {
        return -1;
    }
#endif

    Machine::Initialize();
    int id = machine_device_id(local_rank % ngpus, ngpus);
#if defined(AMREX_USE_LOOM)
    // The LOOM runtime opens a single device.
    if (id != 0) { return -1; }
#else
    if (AMREX_HIP_OR_CUDA(hipSetDevice(id) != hipSuccess,
                          cudaSetDevice(id) != cudaSuccess))
    {
        return -1;
    }
#endif

    preinit_device_id = id;
    preinit_local_rank = local_rank;
    return id;
#else
    return -1;
#endif
}

void
Device::Initialize (bool minimal, int a_device_id)
{
    amrex::ignore_unused(minimal, a_device_id);
#ifdef AMREX_USE_GPU

#if defined(AMREX_USE_CUDA) && (defined(AMREX_PROFILING) || defined(AMREX_TINY_PROFILING))
    // Wrap cuda init to identify it appropriately in nvvp.
    // Note: first substantial cuda call may cause a lengthy
    // cuda API and cuda driver API initialization that will
    // be captured by the profiler. It a necessary, system
    // dependent step that is unavoidable.
    nvtxRangePush("initialize_device");
#endif

    ParmParse ppamrex("amrex");
    ppamrex.queryAdd("max_gpu_streams", max_gpu_streams);
    max_gpu_streams = std::min(max_gpu_streams, AMREX_GPU_MAX_STREAMS);
    max_gpu_streams = std::max(max_gpu_streams, 1);

    ParmParse pp("device");
    if (! pp.query("verbose", "v", verbose)) {
        pp.add("verbose", verbose);
    }

    if (amrex::Verbose()) {
#if defined(AMREX_USE_LOOM)
        amrex::Print() << "Initializing LOOM...\n";
#else
        AMREX_HIP_OR_CUDA_OR_SYCL
            ( amrex::Print() << "Initializing HIP...\n";,
              amrex::Print() << "Initializing CUDA...\n";,
              amrex::Print() << "Initializing SYCL...\n"; )
#endif
    }

    // Count the number of GPU devices.
    int gpu_device_count = 0;
#ifdef AMREX_USE_SYCL
    {
        sycl::platform platform(sycl::gpu_selector_v);
        auto const& gpu_devices = platform.get_devices();
        gpu_device_count = gpu_devices.size();
        if (gpu_device_count <= 0) {
            amrex::Abort("No GPU device found");
        }
    }
#elif defined(AMREX_USE_LOOM)
    gpu_device_count = amrex_loom::device_count();
    if (gpu_device_count <= 0) {
        amrex::Abort("No GPU device found");
    }
#else
    AMREX_HIP_OR_CUDA(AMREX_HIP_SAFE_CALL (hipGetDeviceCount(&gpu_device_count));,
                      AMREX_CUDA_SAFE_CALL(cudaGetDeviceCount(&gpu_device_count)); );
    if (gpu_device_count <= 0) {
        amrex::Abort("No GPU device found");
    }
#endif

    // Now, assign ranks to GPUs. If we only have one GPU,
    // or only one MPI rank, this is easy. Otherwise, we
    // need to do a little more work.

    int n_local_procs = 1;
    amrex::ignore_unused(n_local_procs);

    bool use_preinit = false;
#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP) || defined(AMREX_USE_LOOM)
    if (! minimal) {
        use_preinit = use_preinit_device() && a_device_id < 0;
        if (! use_preinit && preinit_device_id >= 0 && a_device_id < 0 &&
            gpu_device_count > 1 && amrex::Verbose() && ParallelDescriptor::IOProcessor())
        {
            amrex::Warning("Ignoring the GPU selected before MPI initialization, because the launcher's local ranks are not unique within a node.");
        }
    }
#endif

    if (minimal) {
        device_id = 0;
#if !defined(AMREX_USE_LOOM)
        AMREX_HIP_OR_CUDA(AMREX_HIP_SAFE_CALL (hipGetDevice(&device_id));,
                          AMREX_CUDA_SAFE_CALL(cudaGetDevice(&device_id)); );
#endif
    } else if (a_device_id >= 0) {
        device_id = a_device_id;
    } else if (use_preinit) {
#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP) || defined(AMREX_USE_LOOM)
        device_id = preinit_device_id;
#endif
    } else if (ParallelDescriptor::NProcs() == 1) {
        device_id = 0;
    }
    else if (gpu_device_count == 1) {
        device_id = 0;
    }
    else {
        if (ParallelDescriptor::NProcsPerNode() == gpu_device_count) {
            device_id = ParallelDescriptor::MyRankInNode();
        } else if (ParallelDescriptor::NProcsPerProcessor() == gpu_device_count) {
            device_id = ParallelDescriptor::MyRankInProcessor();
        } else {
            device_id = ParallelDescriptor::MyProc() % gpu_device_count;
        }
    }

    if (gpu_device_count > 1 && ! minimal && a_device_id < 0 && ! use_preinit) {
        device_id = machine_device_id(device_id, gpu_device_count);
        if (Machine::name() == "nersc.perlmutter") {
            if (amrex::Verbose()) {
                amrex::Print() << "Multiple GPUs are visible to each MPI rank. Fixing GPU assignment for Perlmutter according to heuristics.\n";
            }
        } else if (Machine::name() == "olcf.frontier") {
            if (gpu_device_count == 8 && amrex::Verbose()) {
                amrex::Print() << "Multiple GPUs are visible to each MPI rank. Fixing GPU assignment for Frontier according to heuristics.\n";
            }
        } else {
            if (amrex::Verbose() && ParallelDescriptor::IOProcessor()) {
                amrex::Warning("Multiple GPUs are visible to each MPI rank. This is usually not an issue. But this may lead to incorrect or suboptimal rank-to-GPU mapping.");
            }
        }
#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP) || defined(AMREX_USE_LOOM)
        if (preinit_device_id < 0 && ParallelDescriptor::NProcs() > 1 &&
            amrex::Verbose() && ParallelDescriptor::IOProcessor())
        {
            amrex::Warning("The GPU was selected after MPI initialization, which may slow down GPU-aware MPI. If the application initializes MPI, it should call amrex::Gpu::SelectDeviceBeforeMPIInit() before MPI_Init. Otherwise, make only one GPU visible to each MPI rank.");
        }
#endif
    }

#if defined(AMREX_USE_LOOM)
    // The LOOM runtime opens a single device.
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(device_id == 0, "AMReX LOOM backend: only device 0 is available");
#elif !defined(AMREX_USE_SYCL)
    if ( ! minimal) {
        AMREX_HIP_OR_CUDA(AMREX_HIP_SAFE_CALL (hipSetDevice(device_id));,
                          AMREX_CUDA_SAFE_CALL(cudaSetDevice(device_id)); );
    }
#endif

#ifdef AMREX_USE_ACC
    amrex_initialize_acc(device_id);
#endif

    initialize_gpu(minimal);

    num_devices_used = ParallelDescriptor::NProcs();

#ifdef AMREX_USE_MPI
    if (ParallelDescriptor::NProcs() > 1 && ! minimal) {

#if defined(HIP_VERSION_MAJOR) && defined(HIP_VERSION_MINOR) && ((HIP_VERSION_MAJOR < 5) || ((HIP_VERSION_MAJOR == 5) && (HIP_VERSION_MINOR < 2)))

        // hip < 5.2: uuid not supported
        num_device_partners = 1;

#elif defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP) || defined(AMREX_USE_LOOM)

        constexpr int len = 16;
#if !defined(AMREX_USE_LOOM)
        static_assert(std::is_same<decltype(AMREX_HIP_OR_CUDA(hipUUID,cudaUUID_t)::bytes),
                                   char[len]>());
#endif
        std::vector<char> buf(ParallelDescriptor::NProcs()*len);
        char* pbuf = buf.data();
#if defined(AMREX_USE_LOOM)
        char sbuf[len];
        amrex_loom::device_uuid(sbuf);
#else
#ifdef AMREX_USE_CUDA
        auto const& uuid = device_prop.uuid;
#else
        hipUUID uuid;
        AMREX_HIP_SAFE_CALL(hipDeviceGetUuid(&uuid, device_id));
#endif
        char const* sbuf = uuid.bytes;
#endif
        MPI_Allgather(sbuf, len, MPI_CHAR, pbuf, len, MPI_CHAR,
                      ParallelDescriptor::Communicator());
        std::map<std::string,int> uuid_counts;
        std::string my_uuid;
        for (int i = 0; i < ParallelDescriptor::NProcs(); ++i) {
            std::string iuuid(pbuf+i*len, len);
            if (i == ParallelDescriptor::MyProc()) {
                my_uuid = iuuid;
            }
            ++uuid_counts[iuuid];
        }
        num_devices_used = uuid_counts.size();
        num_device_partners = uuid_counts[my_uuid];

#elif defined(AMREX_USE_SYCL)

        auto const& d = *sycl_device;
        if (d.has(sycl::aspect::ext_intel_device_info_uuid)) {
            auto uuid = d.get_info<sycl::ext::intel::info::device::uuid>();
            using id_t = decltype(uuid); // std::array<unsigned char,16>
            using char_t = id_t::value_type; // unsigned char
            int len = std::tuple_size<id_t>::value;
            std::vector<char_t> buf(ParallelDescriptor::NProcs()*len);
            char_t* pbuf = buf.data();
            MPI_Allgather(uuid.data(), len,
                          ParallelDescriptor::Mpi_typemap<char_t>::type(),
                          pbuf, len,
                          ParallelDescriptor::Mpi_typemap<char_t>::type(),
                          ParallelDescriptor::Communicator());
            using str_t = std::basic_string<char_t>;
            std::map<str_t,int> uuid_counts;
            str_t my_uuid;
            for (int i = 0; i < ParallelDescriptor::NProcs(); ++i) {
                str_t iuuid(pbuf+i*len, len);
                if (i == ParallelDescriptor::MyProc()) {
                    my_uuid = iuuid;
                }
                ++uuid_counts[iuuid];
            }
            num_devices_used = uuid_counts.size();
            num_device_partners = uuid_counts[my_uuid];

#if 0
            for (int i = 0; i < ParallelDescriptor::NProcs(); ++i) {
                if (i == ParallelDescriptor::MyProc()) {
                    std::cout << "Proc. " << i << ": |";
                    for (auto x : uuid) {
                        std::cout << std::hex << static_cast<unsigned int>(x) << "|";
                    }
                    std::cout << '\n';;
                }
                ParallelDescriptor::Barrier();
            }
#endif
        }

#endif

        AMREX_ALWAYS_ASSERT(num_device_partners > 0);
    }
#endif /* AMREX_USE_MPI */

    if (amrex::Verbose() && ! minimal) {
#if defined(AMREX_USE_LOOM)
        amrex::Print() << "LOOM"
#elif defined(AMREX_USE_CUDA)
        amrex::Print() << "CUDA"
#elif defined(AMREX_USE_HIP)
        amrex::Print() << "HIP"
#elif defined(AMREX_USE_SYCL)
        amrex::Print() << "SYCL"
#endif
                       << " initialized with " << num_devices_used
                       << ((num_devices_used == 1) ? " device.\n"
                                                   : " devices.\n");
        if (num_devices_used < ParallelDescriptor::NProcs() && ParallelDescriptor::IOProcessor()) {
            amrex::Warning("There are more MPI processes than the number of unique GPU devices. This is not necessarily a problem.\n"
                           "For example this could happen when a device such as MI300A is partitioned into multiple subdevices.");
        }
    }

#if defined(AMREX_USE_CUDA) && (defined(AMREX_PROFILING) || defined(AMREX_TINY_PROFILING))
    nvtxRangePop();
#endif

#if defined(AMREX_USE_HIP) && defined(HIP_VERSION_MAJOR) && (HIP_VERSION_MAJOR <= 6)
    if (num_devices_used < 0) {
        // This test is always false, but it makes the compiler no longer
        // complain about unused function, amrex_check_wavefront_size.
        amrex::single_task(amrex_check_wavefront_size);
    }
#endif

    Device::profilerStart();

#endif /* AMREX_USE_GPU */
}

void
Device::Finalize ()
{
#ifdef AMREX_USE_GPU
    streamSynchronizeAll();
    Device::profilerStop();

#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)
    {
        std::lock_guard<std::mutex> lock(g_stream_event_mutex);
        for (auto& [stream, event] : g_stream_events) {
            AMREX_HIP_OR_CUDA( AMREX_HIP_SAFE_CALL(hipEventDestroy(event));,
                               AMREX_CUDA_SAFE_CALL(cudaEventDestroy(event)); )
        }
        g_stream_events.clear();
    }
#endif

#ifdef AMREX_USE_SYCL
    for (auto& s : gpu_stream_pool) {
        delete s.getStream().queue;
        s.getStream().queue = nullptr;
    }
    sycl_context.reset();
    sycl_device.reset();
#elif defined(AMREX_USE_LOOM)
    for (int i = 0; i < max_gpu_streams; ++i)
    {
        amrex_loom::stream_destroy(gpu_stream_pool[i].getStream());
    }
#else
    for (int i = 0; i < max_gpu_streams; ++i)
    {
        AMREX_HIP_OR_CUDA( AMREX_HIP_SAFE_CALL( hipStreamDestroy(gpu_stream_pool[i].getStream()));,
                          AMREX_CUDA_SAFE_CALL(cudaStreamDestroy(gpu_stream_pool[i].getStream())); );
    }
#endif

    gpu_stream_index.clear();

#ifdef AMREX_USE_ACC
    amrex_finalize_acc();
#endif

#endif
}

void
Device::initialize_gpu (bool minimal)
{
    amrex::ignore_unused(minimal);

#ifdef AMREX_USE_GPU

    if (gpu_stream_pool.size() != max_gpu_streams) {
        // no copy/move constructor for std::mutex
        gpu_stream_pool = Vector<StreamManager>(max_gpu_streams);
    }

#if defined(AMREX_USE_LOOM)

    amrex_loom::device_properties(&device_prop);

    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(warp_size == device_prop.warpSize, "Incorrect warp size");

    for (int i = 0; i < max_gpu_streams; ++i) {
        gpu_stream_pool[i].getStream() = amrex_loom::stream_create();
    }

    // No stream-ordered memory pools (AMREX_GPU_STREAM_ALLOC_SUPPORT).
    memory_pools_supported = 0;

#elif defined(AMREX_USE_HIP)

    AMREX_HIP_SAFE_CALL(hipGetDeviceProperties(&device_prop, device_id));

    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(warp_size == device_prop.warpSize, "Incorrect warp size");

    // check compute capability

    // AMD devices do not support shared cache banking.

    for (int i = 0; i < max_gpu_streams; ++i) {
        AMREX_HIP_SAFE_CALL(hipStreamCreate(&gpu_stream_pool[i].getStream()));
    }

#ifdef AMREX_GPU_STREAM_ALLOC_SUPPORT
    AMREX_HIP_SAFE_CALL(hipDeviceGetAttribute(&memory_pools_supported, hipDeviceAttributeMemoryPoolsSupported, device_id));
#endif

#elif defined(AMREX_USE_CUDA)
    AMREX_CUDA_SAFE_CALL(cudaGetDeviceProperties(&device_prop, device_id));

    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(device_prop.major >= 4 || (device_prop.major == 3 && device_prop.minor >= 5),
                                     "Compute capability must be >= 3.5");

#ifdef AMREX_GPU_STREAM_ALLOC_SUPPORT
    cudaDeviceGetAttribute(&memory_pools_supported, cudaDevAttrMemoryPoolsSupported, device_id);
#endif

#if defined(CUDART_VERSION) && (CUDART_VERSION < 12040)
    if ( ! minimal ) {
        if (sizeof(Real) == 8) {
            AMREX_CUDA_SAFE_CALL(cudaDeviceSetSharedMemConfig(cudaSharedMemBankSizeEightByte));
        } else if (sizeof(Real) == 4) {
            AMREX_CUDA_SAFE_CALL(cudaDeviceSetSharedMemConfig(cudaSharedMemBankSizeFourByte));
        }
    }
#endif

    for (int i = 0; i < max_gpu_streams; ++i) {
        AMREX_CUDA_SAFE_CALL(cudaStreamCreate(&gpu_stream_pool[i].getStream()));
#ifdef AMREX_USE_ACC
        acc_set_cuda_stream(i, gpu_stream_pool[i].getStream());
#endif
    }

    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(warp_size == device_prop.warpSize, "Incorrect warp size");

#elif defined(AMREX_USE_SYCL)
    { // create device, context and queues
        sycl::platform platform(sycl::gpu_selector_v);
        auto const& gpu_devices = platform.get_devices();
        sycl_device = std::make_unique<sycl::device>(gpu_devices[device_id]);
#if defined(SYCL_KHR_DEFAULT_CONTEXT)
        sycl_context = std::make_unique<sycl::context>(platform.khr_get_default_context());
#else
        sycl_context = std::make_unique<sycl::context>(*sycl_device, amrex_sycl_error_handler);
#endif
        for (int i = 0; i < max_gpu_streams; ++i) {
            gpu_stream_pool[i].getStream().queue = new sycl::queue(*sycl_context, *sycl_device,
                                         amrex_sycl_error_handler,
                                         sycl::property_list{sycl::property::queue::in_order{}});
        }
    }

    { // device property
        auto const& d = *sycl_device;
        device_prop.name = d.get_info<sycl::info::device::name>();
        device_prop.vendor = d.get_info<sycl::info::device::vendor>();
        device_prop.totalGlobalMem = d.get_info<sycl::info::device::global_mem_size>();
        device_prop.sharedMemPerBlock = d.get_info<sycl::info::device::local_mem_size>();
        device_prop.multiProcessorCount = d.get_info<sycl::info::device::max_compute_units>();
        device_prop.maxThreadsPerMultiProcessor = -1; // xxxxx SYCL todo: d.get_info<sycl::info::device::max_work_items_per_compute_unit>(); // unknown
        device_prop.maxThreadsPerBlock = d.get_info<sycl::info::device::max_work_group_size>();
        auto mtd = d.get_info<sycl::info::device::max_work_item_sizes<3>>();
        device_prop.maxThreadsDim[0] = mtd[0];
        device_prop.maxThreadsDim[1] = mtd[1];
        device_prop.maxThreadsDim[2] = mtd[2];
        device_prop.maxGridSize[0] = -1; // xxxxx SYCL todo: unknown
        device_prop.maxGridSize[1] = -1; // unknown
        device_prop.maxGridSize[2] = -1; // unknown
        device_prop.warpSize = warp_size;
        auto sgss = d.get_info<sycl::info::device::sub_group_sizes>();
        device_prop.maxMemAllocSize = d.get_info<sycl::info::device::max_mem_alloc_size>();
        device_prop.managedMemory = d.has(sycl::aspect::usm_host_allocations);
        device_prop.concurrentManagedAccess = d.has(sycl::aspect::usm_shared_allocations);
        device_prop.maxParameterSize = d.get_info<sycl::info::device::max_parameter_size>();
        device_prop.integrated = 0; // xxxxx SYCL todo: unknown
        if (verbose)
        {
            amrex::Print() << "Device Properties:\n"
                           << "  name: " << device_prop.name << "\n"
                           << "  vendor: " << device_prop.vendor << "\n"
                           << "  totalGlobalMem: " << device_prop.totalGlobalMem << "\n"
                           << "  sharedMemPerBlock: " << device_prop.sharedMemPerBlock << "\n"
                           << "  multiProcessorCount: " << device_prop.multiProcessorCount << "\n"
                           << "  maxThreadsPerBlock: " << device_prop.maxThreadsPerBlock << "\n"
                           << "  maxThreadsDim: (" << device_prop.maxThreadsDim[0] << ", " << device_prop.maxThreadsDim[1] << ", " << device_prop.maxThreadsDim[2] << ")\n"
                           << "  warpSize:";
            for (auto s : sgss) {
                amrex::Print() << " " << s;
            }
            amrex::Print() << " (" << warp_size << " is used)\n"
                           << "  maxMemAllocSize: " << device_prop.maxMemAllocSize << "\n"
                           << "  managedMemory: " << (device_prop.managedMemory ? "Yes" : "No") << "\n"
                           << "  concurrentManagedAccess: " << (device_prop.concurrentManagedAccess ? "Yes" : "No") << "\n"
                           << "  maxParameterSize: " << device_prop.maxParameterSize << "\n"
                           << '\n';
#if defined(__INTEL_LLVM_COMPILER)
            if (d.has(sycl::aspect::ext_intel_gpu_eu_simd_width)) {
                auto r = d.get_info<sycl::ext::intel::info::device::gpu_eu_simd_width>();
                amrex::Print() << "  Intel GPU Execution Unit SIMD Width: " << r << "\n";
            }
            if (d.has(sycl::aspect::ext_intel_gpu_eu_count)) {
                auto r = d.get_info<sycl::ext::intel::info::device::gpu_eu_count>();
                amrex::Print() << "  Intel GPU Execution Unit Count: " << r << "\n";
            }
            if (d.has(sycl::aspect::ext_intel_gpu_slices)) {
                auto r = d.get_info<sycl::ext::intel::info::device::gpu_slices>();
                amrex::Print() << "  Intel GPU Number of Slices: " << r << "\n";
            }
            if (d.has(sycl::aspect::ext_intel_gpu_subslices_per_slice)) {
                auto r = d.get_info<sycl::ext::intel::info::device::gpu_subslices_per_slice>();
                amrex::Print() << "  Intel GPU Number of Subslices per Slice: " << r << "\n";
            }
            if (d.has(sycl::aspect::ext_intel_gpu_eu_count_per_subslice)) {
                auto r = d.get_info<sycl::ext::intel::info::device::gpu_eu_count_per_subslice>();
                amrex::Print() << "  Intel GPU Number of EUs per Subslice: " << r << "\n";
            }
            if (d.has(sycl::aspect::ext_intel_gpu_hw_threads_per_eu)) {
                auto r = d.get_info<sycl::ext::intel::info::device::gpu_hw_threads_per_eu>();
                amrex::Print() << "  Intel GPU Number of hardware threads per EU: " << r << "\n";
            }
            if (d.has(sycl::aspect::ext_intel_max_mem_bandwidth)) {
                auto r = d.get_info<sycl::ext::intel::info::device::max_mem_bandwidth>();
                amrex::Print() << "  Intel GPU Maximum Memory Bandwidth (B/s): " << r << "\n";
            }
#endif
        }
        auto found = std::ranges::find(sgss, static_cast<decltype(sgss)::value_type>(warp_size));
        if (found == sgss.end()) { amrex::Abort("Incorrect subgroup size"); }
    }
#endif

    gpu_stream_index.resize(OpenMP::get_max_threads(), 0);

    ParmParse pp("device");

    int nx = 0;
    int ny = 0;
    int nz = 0;

    pp.query("numThreads.x", nx);
    pp.query("numThreads.y", ny);
    pp.query("numThreads.z", nz);

    numThreadsOverride.x = (int) nx;
    numThreadsOverride.y = (int) ny;
    numThreadsOverride.z = (int) nz;

    nx = 0;
    ny = 0;
    nz = 0;

    pp.query("numBlocks.x", nx);
    pp.query("numBlocks.y", ny);
    pp.query("numBlocks.z", nz);

    numBlocksOverride.x = (int) nx;
    numBlocksOverride.y = (int) ny;
    numBlocksOverride.z = (int) nz;

    // Graph initialization
    int graph_init = 0;
    int graph_size = 10000;
    pp.query("graph_init", graph_init);
    pp.query("graph_init_nodes", graph_size);

    if (graph_init)
    {
        GraphSafeGuard gsg(true);
        InitializeGraph(graph_size);
    }

#ifdef AMREX_USE_SYCL
    // max_blocks_per_launch = 100000; // xxxxx SYCL todo
#else
    max_blocks_per_launch = 4 * numMultiProcessors() * maxThreadsPerMultiProcessor() / AMREX_GPU_MAX_THREADS;
#endif

#endif
}

int
Device::deviceId () noexcept
{
    return device_id;
}

int
Device::numDevicesUsed () noexcept
{
    return num_devices_used;
}

int Device::numDevicePartners () noexcept
{
    return num_device_partners;
}

#ifdef AMREX_USE_GPU
int
Device::streamIndex (gpuStream_t s) noexcept
{
    for (auto const& ext : external_stream_stack) {
        AMREX_ASSERT(ext.manager != nullptr);
        if (ext.manager->getStream() == s) {
            return 0;
        }
    }
    const int N = gpu_stream_pool.size();
    for (int i = 0; i < N ; ++i) {
        if (gpu_stream_pool[i].getStream() == s) {
            return i;
        }
    }
    return N;
}
#endif

void
Device::setStreamIndex (int idx) noexcept
{
    amrex::ignore_unused(idx);
#ifdef AMREX_USE_GPU
    gpu_stream_index[OpenMP::get_thread_num()] = idx % max_gpu_streams;
#ifdef AMREX_USE_ACC
    amrex_set_acc_stream(idx % max_gpu_streams);
#endif
#endif
}

#ifdef AMREX_USE_GPU
gpuStream_t
Device::resetStream () noexcept
{
    gpuStream_t r = gpuStream();
    gpu_stream_index[OpenMP::get_thread_num()] = 0;
    return r;
}

gpuStream_t
Device::setStream (gpuStream_t s) noexcept
{
    int const tid = OpenMP::get_thread_num();
    gpuStream_t r = gpuStream();
    for (auto it = external_stream_stack.rbegin(); it != external_stream_stack.rend(); ++it) {
        AMREX_ASSERT(it->manager != nullptr);
        if (it->manager->getStream() == s) {
            setStreamIndex(it->saved_stream_index);
            return r;
        }
    }
    int const idx = streamIndex(s);
    if (idx == std::ssize(gpu_stream_pool)) {
        amrex::Abort("Gpu::Device::setStream: stream is not managed by AMReX.");
    }
    gpu_stream_index[tid] = idx;
    return r;
}

void
Device::setExternalStream (gpuStream_t s)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!OpenMP::in_parallel(),
        "Gpu::setExternalGpuStream is not supported inside OpenMP parallel regions.");
#if defined(AMREX_USE_CUDA)
#  if defined(CUDART_VERSION) && (CUDART_VERSION >= 12080)
    int stream_device = -1;
    AMREX_CUDA_SAFE_CALL(cudaStreamGetDevice(s, &stream_device));
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(stream_device == Device::deviceId(),
        "Gpu::setExternalGpuStream: external CUDA stream must belong to the active device.");
#  else
    amrex::ignore_unused(s); // cudaStreamGetDevice arrived in CUDA 12.8.
#  endif
#elif defined(AMREX_USE_LOOM)
    amrex::ignore_unused(s); // The LOOM runtime opens a single device.
#elif defined(AMREX_USE_HIP)
#  if defined(HIP_VERSION_MAJOR) && defined(HIP_VERSION_MINOR) && \
      ((HIP_VERSION_MAJOR > 5) || (HIP_VERSION_MAJOR == 5 && HIP_VERSION_MINOR >= 6))
    hipDevice_t stream_device = -1;
    AMREX_HIP_SAFE_CALL(hipStreamGetDevice(s, &stream_device));
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(stream_device == Device::deviceId(),
        "Gpu::setExternalGpuStream: external HIP stream must belong to the active device.");
#  else
    amrex::ignore_unused(s); // hipStreamGetDevice landed in ROCm 5.6.
#  endif
#endif
#ifdef AMREX_USE_SYCL
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(s.queue != nullptr,
        "Gpu::setExternalGpuStream: null SYCL queue is not supported.");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(s.queue->get_context() == Device::syclContext(),
        "Gpu::setExternalGpuStream: external SYCL queue must use AMReX's SYCL context.");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(s.queue->get_device() == Device::syclDevice(),
        "Gpu::setExternalGpuStream: external SYCL queue must use AMReX's SYCL device.");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(s.queue->has_property<sycl::property::queue::in_order>(),
        "Gpu::setExternalGpuStream: external SYCL queue must be in-order.");
#endif
    // External stream overrides intentionally do not try to synchronize
    // OpenACC stream state. AMReX does not support mixing OpenACC work into
    // these regions.
    external_stream_stack.emplace_back(
        ExternalStream{std::make_unique<StreamManager>(),
                       gpu_stream_index[OpenMP::get_thread_num()]});
    external_stream_stack.back().manager->getStream() = s;
}

void
Device::resetExternalStream (ExternalStreamSync sync_stream) noexcept
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!OpenMP::in_parallel(),
        "Gpu::resetExternalGpuStream is not supported inside OpenMP parallel regions.");

    if (external_stream_stack.empty()) { return; }

    auto& external_stream = external_stream_stack.back();
    if (external_stream.manager) {
        // ExternalStreamSync::No hands synchronization responsibility back to
        // the caller. Once the stream is popped, AMReX no longer tracks it in
        // global stream synchronization helpers, and it is the caller's
        // responsibility to synchronize the external stream when needed.
        if (sync_stream == ExternalStreamSync::Yes || external_stream.manager->wait_list_size() > 0) {
            external_stream.manager->sync();
        }
    }
    int const saved_stream_index = external_stream.saved_stream_index;
    external_stream_stack.pop_back();
    setStreamIndex(saved_stream_index);
}

bool
Device::usingExternalStream () noexcept
{
    return !external_stream_stack.empty();
}
#endif

void
Device::synchronize ()
{
#ifdef AMREX_USE_GPU
#if defined(AMREX_USE_LOOM)
    amrex_loom::device_synchronize();
#else
    AMREX_HIP_OR_CUDA( AMREX_HIP_SAFE_CALL(hipDeviceSynchronize());,
                       AMREX_CUDA_SAFE_CALL(cudaDeviceSynchronize()); )
#endif
    // After the device-wide sync completes, synchronizing all AMReX-managed
    // streams is cheap and drains deferred frees queued on their managers.
    streamSynchronizeAll();
#endif
}

void
Device::streamSynchronize () noexcept
{
#ifdef AMREX_USE_GPU
    if (!external_stream_stack.empty()) {
        AMREX_ASSERT(external_stream_stack.back().manager != nullptr);
        external_stream_stack.back().manager->sync();
    } else {
        int tid = OpenMP::get_thread_num();
        gpu_stream_pool[gpu_stream_index[tid]].sync();
    }
#endif
}

#ifdef AMREX_USE_GPU
void
Device::streamSynchronize (gpuStream_t s) noexcept
{
    bool found_external = false;
    for (auto& ext : external_stream_stack) {
        AMREX_ASSERT(ext.manager != nullptr);
        if (ext.manager->getStream() == s) {
            ext.manager->sync();
            found_external = true;
        }
    }
    if (found_external) {
        return;
    }
    for (auto& mgr : gpu_stream_pool) {
        if (mgr.getStream() == s) {
            mgr.sync();
            return;
        }
    }
#if defined(AMREX_USE_SYCL)
    if (s.queue != nullptr) {
        try {
            s.queue->wait_and_throw();
        } catch (sycl::exception const& ex) {
            amrex::Abort(std::string("streamSynchronize(stream): ")+ex.what()+"!!!!!");
        }
    } else {
        amrex::Abort("streamSynchronize(stream): unknown SYCL stream.");
    }
#elif defined(AMREX_USE_LOOM)
    amrex_loom::stream_synchronize(s);
#else
    AMREX_HIP_OR_CUDA(
        AMREX_HIP_SAFE_CALL(hipStreamSynchronize(s));,
        AMREX_CUDA_SAFE_CALL(cudaStreamSynchronize(s)); )
#endif
}
#endif

void
Device::streamSynchronizeActive () noexcept
{
#ifdef AMREX_USE_GPU
    if (Gpu::inSingleStreamRegion()) {
        Gpu::streamSynchronize();
    } else {
        Gpu::streamSynchronizeAll();
    }
#endif
}

void
Device::streamSynchronizeAll () noexcept
{
#ifdef AMREX_USE_GPU
    for (auto& ext : external_stream_stack) {
        if (ext.manager) {
            ext.manager->sync();
        }
    }
    for (auto& s : gpu_stream_pool) {
        s.sync();
    }
#endif
}

void
Device::freeAsync (Arena* arena, void* mem) noexcept
{
#ifdef AMREX_USE_GPU
    if (gpu_stream_index.empty()) {
        // The device has not been initialized or has already been
        // finalized (e.g., objects destroyed after amrex::Finalize()).
        // There are no streams to defer the free to.
        arena->free(mem);
    } else if (!external_stream_stack.empty()) {
        AMREX_ASSERT(external_stream_stack.back().manager != nullptr);
        external_stream_stack.back().manager->free_async(arena, mem);
    } else {
        int tid = OpenMP::get_thread_num();
        gpu_stream_pool[gpu_stream_index[tid]].free_async(arena, mem);
    }
#else
    arena->free(mem);
#endif
}

#ifdef AMREX_USE_GPU
void
Device::streamOrderedFreeAsync (Arena* arena, void* mem, gpuStream_t stream) noexcept
{
    for (auto it = external_stream_stack.rbegin(); it != external_stream_stack.rend(); ++it) {
        AMREX_ASSERT(it->manager != nullptr);
        if (it->manager->getStream() == stream) {
            it->manager->free_async(arena, mem);
            return;
        }
    }

    for (auto& mgr : gpu_stream_pool) {
        if (mgr.getStream() == stream) {
            mgr.free_async(arena, mem);
            return;
        }
    }

    amrex::Abort("Gpu::Device::streamOrderedFreeAsync: stream is not managed by AMReX. "
                 "If this is an external stream, it must still be active when stream-ordered "
                 "memory is freed.");
}
#endif

#ifdef AMREX_USE_GPU
bool
Device::isPoolStream (gpuStream_t s) noexcept
{
    for (auto& mgr : gpu_stream_pool) {
        if (mgr.getStream() == s) { return true; }
    }
    return false;
}

namespace {
// Makes work queued on each of the \p nwaiters streams \p waiters after this
// call wait for the work queued on \p waited before it, with one event
// record for all of them. The host does not wait (except on SYCL). The event
// is cached only if \p waited is one of AMReX's pool streams (\p cache), so
// that streams created and destroyed by the application do not accumulate
// events. It is also not cached while \p waited is being captured into a
// graph: an event recorded during capture must not be waited on later from a
// stream that is not capturing.
void streams_wait_stream (gpuStream_t const* waiters, int nwaiters, gpuStream_t waited,
                          bool cache) noexcept
{
#if defined(AMREX_USE_LOOM)
    // A queue barrier on each waiter's stream timeline; no event to cache.
    amrex::ignore_unused(cache);
    for (int i = 0; i < nwaiters; ++i) {
        amrex_loom::stream_wait_stream(waiters[i], waited);
    }
#elif defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)
    bool recorded = false;
    bool temporary = false;
    AMREX_HIP_OR_CUDA(hipEvent_t, cudaEvent_t) event{};
    std::lock_guard<std::mutex> lock(g_stream_event_mutex);
    for (int i = 0; i < nwaiters; ++i) {
        if (waiters[i] == waited) { continue; }
        if (!recorded) {
            if (cache) {
                AMREX_HIP_OR_CUDA(hipStreamCaptureStatus, cudaStreamCaptureStatus) status{};
                AMREX_HIP_OR_CUDA(
                    AMREX_HIP_SAFE_CALL(hipStreamIsCapturing(waited, &status));,
                    AMREX_CUDA_SAFE_CALL(cudaStreamIsCapturing(waited, &status)); )
                if (status != AMREX_HIP_OR_CUDA(hipStreamCaptureStatusNone,
                                                cudaStreamCaptureStatusNone)) {
                    cache = false;
                }
            }
            auto it = cache ? g_stream_events.find(waited) : g_stream_events.end();
            if (it == g_stream_events.end()) {
                AMREX_HIP_OR_CUDA(
                    AMREX_HIP_SAFE_CALL(hipEventCreateWithFlags(&event, hipEventDisableTiming));,
                    AMREX_CUDA_SAFE_CALL(cudaEventCreateWithFlags(&event, cudaEventDisableTiming)); )
                if (cache) {
                    g_stream_events.emplace(waited, event);
                } else {
                    temporary = true;
                }
            } else {
                event = it->second;
            }
            AMREX_HIP_OR_CUDA( AMREX_HIP_SAFE_CALL(hipEventRecord(event, waited));,
                               AMREX_CUDA_SAFE_CALL(cudaEventRecord(event, waited)); )
            recorded = true;
        }
        AMREX_HIP_OR_CUDA( AMREX_HIP_SAFE_CALL(hipStreamWaitEvent(waiters[i], event, 0));,
                           AMREX_CUDA_SAFE_CALL(cudaStreamWaitEvent(waiters[i], event, 0)); )
    }
    if (temporary) {
        // The waits already queued still hold; the event's resources are
        // released once it completes.
        AMREX_HIP_OR_CUDA( AMREX_HIP_SAFE_CALL(hipEventDestroy(event));,
                           AMREX_CUDA_SAFE_CALL(cudaEventDestroy(event)); )
    }
#else
    // SYCL: order on the host.
    amrex::ignore_unused(cache);
    for (int i = 0; i < nwaiters; ++i) {
        if (!(waiters[i] == waited)) {
            Device::streamSynchronize(waited);
            return;
        }
    }
#endif
}
}

void
Device::streamWaitStream (gpuStream_t waiter, gpuStream_t waited) noexcept
{
    streams_wait_stream(&waiter, 1, waited, isPoolStream(waited));
}
#endif

#ifdef AMREX_USE_GPU
//! Gpu::detail::StreamSequencer on AMReX's streams: 0 .. max_gpu_streams-1
//! are the pool streams, max_gpu_streams+k is entry k of the external stream
//! stack.
class DeviceStreamSequencerBackend final
    : public detail::StreamSequencerBackend
{
public:
    [[nodiscard]] int numPoolStreams () const override { return Device::max_gpu_streams; }

    [[nodiscard]] int current () const override {
        if (!Device::external_stream_stack.empty()) {
            return Device::max_gpu_streams + static_cast<int>(Device::external_stream_stack.size()) - 1;
        } else {
            return Device::gpu_stream_index[OpenMP::get_thread_num()];
        }
    }

    void setCurrent (int stream) override {
        // An external stream stays current until it is popped.
        if (stream < Device::max_gpu_streams) { Device::setStreamIndex(stream); }
    }

    void order (int const* waiters, int n, int waited) override {
        std::array<gpuStream_t, detail::StreamSequencer::max_lanes> w{};
        AMREX_ASSERT(n <= detail::StreamSequencer::max_lanes);
        for (int i = 0; i < n; ++i) { w[i] = manager(waiters[i]).getStream(); }
        // Cache the event only for a pool stream, not an external one.
        streams_wait_stream(w.data(), n, manager(waited).getStream(),
                            waited < Device::max_gpu_streams);
    }

    void wait (int stream) override { manager(stream).sync(); }

    void waitAll () override { Device::synchronize(); }

    [[nodiscard]] FreeList takeFrees (int stream) override {
        return manager(stream).take_wait_list();
    }

    void giveFrees (int stream, FreeList&& frees) override {
        manager(stream).add_to_wait_list(std::move(frees));
    }

private:
    [[nodiscard]] static StreamManager& manager (int stream) {
        if (stream < Device::max_gpu_streams) {
            return Device::gpu_stream_pool[stream];
        } else {
            return *Device::external_stream_stack[stream-Device::max_gpu_streams].manager;
        }
    }
};

detail::StreamSequencer&
detail::theStreamSequencer () noexcept
{
    static DeviceStreamSequencerBackend backend;
    static StreamSequencer sequencer(backend);
    return sequencer;
}
#endif

bool
Device::clearFreeAsyncBuffer () noexcept
{
#ifdef AMREX_USE_GPU
    bool freed_memory = false;
    for (auto& s : gpu_stream_pool) {
        if (s.wait_list_size() > 0) {
            s.sync();
            freed_memory = true;
        }
    }
    for (auto& ext : external_stream_stack) {
        AMREX_ASSERT(ext.manager != nullptr);
        if (ext.manager->wait_list_size() > 0) {
            ext.manager->sync();
            freed_memory = true;
        }
    }
    return freed_memory;
#else
    return false;
#endif
}

#if defined(__CUDACC__) && defined(AMREX_USE_CUDA)

void
Device::startGraphRecording(bool first_iter, void* h_ptr, void* d_ptr, size_t sz)
{
    if ((first_iter) && inLaunchRegion() && inGraphRegion())
    {
        // Uses passed information to do initial async memcpy in graph and
        //    links dependency to all streams using cudaEvents.

        setStreamIndex(0);
        cudaStream_t graph_stream = gpuStream();
        cudaEvent_t memcpy_event = {0};
        AMREX_CUDA_SAFE_CALL( cudaEventCreate(&memcpy_event, cudaEventDisableTiming) );

        AMREX_CUDA_SAFE_CALL(cudaStreamBeginCapture(graph_stream, cudaStreamCaptureModeGlobal));

        AMREX_CUDA_SAFE_CALL(cudaMemcpyAsync(d_ptr, h_ptr, sz, cudaMemcpyHostToDevice, graph_stream));
        AMREX_CUDA_SAFE_CALL(cudaEventRecord(memcpy_event, graph_stream));

        // Note: Main graph stream fixed at 0, so i starts at 1.
        //       Will need more complex logic if this changes.
        for (int i=1; i<numGpuStreams(); ++i)
        {
            setStreamIndex(i);
            AMREX_CUDA_SAFE_CALL(cudaStreamWaitEvent(gpuStream(), memcpy_event, 0));
        }
        setStreamIndex(0);

        AMREX_CUDA_SAFE_CALL( cudaEventDestroy(memcpy_event) );
    }
}

cudaGraphExec_t
Device::stopGraphRecording(bool last_iter)
{
    cudaGraphExec_t graphExec{};

    if (last_iter && inLaunchRegion() && inGraphRegion())
    {
        // Uses cudaEvents to rejoin the streams, making a single graph.
        setStreamIndex(0);
        cudaStream_t graph_stream = gpuStream();
        cudaEvent_t rejoin_event = {0};
        AMREX_CUDA_SAFE_CALL( cudaEventCreate(&rejoin_event, cudaEventDisableTiming) );

        // Note: Main graph stream fixed at 0, so i starts at 1.
        //       Will need more complex logic if this changes.
        for (int i=1; i<Gpu::Device::numGpuStreams(); ++i)
        {
            Gpu::Device::setStreamIndex(i);
            cudaEventRecord(rejoin_event, gpuStream());
            cudaStreamWaitEvent(graph_stream, rejoin_event, 0);
        }
        Gpu::Device::setStreamIndex(0);

        cudaGraph_t graph;
        AMREX_CUDA_SAFE_CALL(cudaStreamEndCapture(graph_stream, &graph));
        graphExec = instantiateGraph(graph);

        AMREX_CUDA_SAFE_CALL( cudaGraphDestroy(graph); );
        AMREX_CUDA_SAFE_CALL( cudaEventDestroy(rejoin_event) );
    }

    return graphExec;
}

cudaGraphExec_t
Device::instantiateGraph(cudaGraph_t graph)
{
    cudaGraphExec_t graphExec;

#ifdef AMREX_DEBUG
//  Implements cudaGraphInstantiate error logging feature.
//  Upon error, delays abort until message is output.
    constexpr int log_size = 1028;
    char graph_log[log_size];
    graph_log[0]='\0';

    cudaGraphInstantiate(&graphExec, graph, NULL, &(graph_log[0]), log_size);

    if (graph_log[0] != '\0')
    {
        amrex::Print() << graph_log << '\n';
        AMREX_GPU_ERROR_CHECK();
    }
#else

    AMREX_CUDA_SAFE_CALL(cudaGraphInstantiate(&graphExec, graph, NULL, NULL, 0));

#endif

    return graphExec;

}

void
Device::executeGraph(const cudaGraphExec_t &graphExec, bool synch)
{
    if (inLaunchRegion() && inGraphRegion())
    {
        setStreamIndex(0);
        AMREX_CUDA_SAFE_CALL(cudaGraphLaunch(graphExec, cudaStream()));
        if (synch) {
            synchronize();
        }
        resetStreamIndex();
    }
}

#endif

void
Device::mem_advise_set_preferred (void* p, std::size_t sz, int device)
{
    amrex::ignore_unused(p,sz,device);
#if defined(AMREX_USE_LOOM)
    // No managed memory under LOOM: nothing to advise.
#elif defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)
    if (device_prop.managedMemory == 1 && device_prop.concurrentManagedAccess == 1)
    {
#if defined(AMREX_USE_CUDA)
#if defined(CUDART_VERSION) && (CUDART_VERSION >= 13000)
        cudaMemLocation location = {};
        location.type = cudaMemLocationTypeDevice;
        location.id = device;
#else
        auto location = device;
#endif
#endif
        AMREX_HIP_OR_CUDA
            (AMREX_HIP_SAFE_CALL(
                 hipMemAdvise(p, sz, hipMemAdviseSetPreferredLocation, device)),
             AMREX_CUDA_SAFE_CALL(
                 cudaMemAdvise(p, sz, cudaMemAdviseSetPreferredLocation, location)));
    }
#elif defined(AMREX_USE_SYCL)
    // xxxxx SYCL todo: mem_advise
    // if (device_prop.managedMemory == 1 && device_prop.concurrentManagedAccess == 1)
    // {
    //     auto& q = Gpu::Device::streamQueue();
    //     q.mem_advise(p, sz, PI_MEM_ADVICE_SET_PREFERRED_LOCATION);
    // }
#endif
}

void
Device::mem_advise_set_readonly (void* p, std::size_t sz)
{
    amrex::ignore_unused(p,sz);
#if defined(AMREX_USE_LOOM)
    // No managed memory under LOOM: nothing to advise.
#elif defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)
    if (device_prop.managedMemory == 1 && device_prop.concurrentManagedAccess == 1)
    {
#if defined(AMREX_USE_CUDA)
#if defined(CUDART_VERSION) && (CUDART_VERSION >= 13000)
        cudaMemLocation location = {};
        location.type = cudaMemLocationTypeHost;
#else
        auto location = cudaCpuDeviceId;
#endif
#endif
        AMREX_HIP_OR_CUDA
            (AMREX_HIP_SAFE_CALL(
                 hipMemAdvise(p, sz, hipMemAdviseSetReadMostly, hipCpuDeviceId)),
             AMREX_CUDA_SAFE_CALL(
                 cudaMemAdvise(p, sz, cudaMemAdviseSetReadMostly, location)));
    }
#elif defined(AMREX_USE_SYCL)
    // xxxxx SYCL todo: mem_advise
    // if (device_prop.managedMemory == 1 && device_prop.concurrentManagedAccess == 1)
    // {
    //     auto& q = Gpu::Device::streamQueue();
    //     q.mem_advise(p, sz, PI_MEM_ADVICE_SET_READ_MOSTLY);
    // }
#endif
}

#ifdef AMREX_USE_GPU

void
Device::setNumThreadsMin (int nx, int ny, int nz) noexcept
{
    numThreadsMin.x = nx;
    numThreadsMin.y = ny;
    numThreadsMin.z = nz;
}

void
Device::n_threads_and_blocks (const Long N, dim3& numBlocks, dim3& numThreads) noexcept
{
    numThreads = AMREX_GPU_MAX_THREADS;
    numBlocks = std::max((N + AMREX_GPU_MAX_THREADS - 1) / AMREX_GPU_MAX_THREADS, static_cast<Long>(1)); // in case N = 0
}

void
Device::c_comps_threads_and_blocks (const int* lo, const int* hi, const int comps,
                                    dim3& numBlocks, dim3& numThreads) noexcept
{
    c_threads_and_blocks(lo, hi, numBlocks, numThreads);
    numBlocks.x *= static_cast<unsigned>(comps);
}

void
Device::c_threads_and_blocks (const int* lo, const int* hi, dim3& numBlocks, dim3& numThreads) noexcept
{
    // Our threading strategy will be to allocate thread blocks
    //preferring the x direction first to guarantee coalesced accesses.
    int tile_size[] = {AMREX_D_DECL(hi[0]-lo[0]+1,hi[1]-lo[1]+1,hi[2]-lo[2]+1)};

#if (AMREX_SPACEDIM == 1)

    numThreads.x = std::min(tile_size[0], AMREX_GPU_MAX_THREADS);
    numThreads.x = std::max(numThreads.x, numThreadsMin.x);
    numThreads.y = 1;
    numThreads.z = 1;

    numBlocks.x = (tile_size[0] + numThreads.x - 1) / numThreads.x;
    numBlocks.y = 1;
    numBlocks.z = 1;

#elif (AMREX_SPACEDIM == 2)

    numThreads.x = std::min(static_cast<unsigned>(tile_size[0]), AMREX_GPU_MAX_THREADS / numThreadsMin.y);
    numThreads.y = std::min(static_cast<unsigned>(tile_size[1]), AMREX_GPU_MAX_THREADS / numThreads.x   );
    numThreads.x = std::max(numThreadsMin.x, numThreads.x);
    numThreads.y = std::max(numThreadsMin.y, numThreads.y);
    numThreads.z = 1;

    numBlocks.x = (tile_size[0] + numThreads.x - 1) / numThreads.x;
    numBlocks.y = (tile_size[1] + numThreads.y - 1) / numThreads.y;
    numBlocks.z = 1;

#else

    numThreads.x = std::min(static_cast<unsigned>(device_prop.maxThreadsDim[0]), AMREX_GPU_MAX_THREADS / (numThreadsMin.y * numThreadsMin.z));
    numThreads.y = std::min(static_cast<unsigned>(device_prop.maxThreadsDim[1]), AMREX_GPU_MAX_THREADS / (numThreads.x    * numThreadsMin.z));
    numThreads.z = std::min(static_cast<unsigned>(device_prop.maxThreadsDim[2]), AMREX_GPU_MAX_THREADS / (numThreads.x    * numThreads.y   ));

    numThreads.x = std::max(numThreadsMin.x, std::min(static_cast<unsigned>(tile_size[0]), numThreads.x));
    numThreads.y = std::max(numThreadsMin.y, std::min(static_cast<unsigned>(tile_size[1]), numThreads.y));
    numThreads.z = std::max(numThreadsMin.z, std::min(static_cast<unsigned>(tile_size[2]), numThreads.z));

    numBlocks.x = (tile_size[0] + numThreads.x - 1) / numThreads.x;
    numBlocks.y = (tile_size[1] + numThreads.y - 1) / numThreads.y;
    numBlocks.z = (tile_size[2] + numThreads.z - 1) / numThreads.z;

#endif

    AMREX_ASSERT(numThreads.x <= static_cast<unsigned>(device_prop.maxThreadsDim[0]));
    AMREX_ASSERT(numThreads.y <= static_cast<unsigned>(device_prop.maxThreadsDim[1]));
    AMREX_ASSERT(numThreads.z <= static_cast<unsigned>(device_prop.maxThreadsDim[2]));
    AMREX_ASSERT(numThreads.x*numThreads.y*numThreads.z <= static_cast<unsigned>(device_prop.maxThreadsPerBlock));
    AMREX_ASSERT(numThreads.x > 0);
    AMREX_ASSERT(numThreads.y > 0);
    AMREX_ASSERT(numThreads.z > 0);
    AMREX_ASSERT(numBlocks.x > 0);
    AMREX_ASSERT(numBlocks.y > 0);
    AMREX_ASSERT(numBlocks.z > 0);
}

void
Device::grid_stride_threads_and_blocks (dim3& numBlocks, dim3& numThreads) noexcept
{
    int num_SMs = device_prop.multiProcessorCount;

    int SM_mult_factor = 32;

    if (num_SMs > 0) {

        // Default to only an x loop in most cases.
        if (numThreadsMin.y == 1 && numThreadsMin.z == 1) {

            numBlocks.x = SM_mult_factor * num_SMs;
            numBlocks.y = 1;
            numBlocks.z = 1;

        } else {

            numBlocks.x = 1;
            numBlocks.y = SM_mult_factor;
            numBlocks.z = num_SMs;

        }

    } else {

        // Arbitrarily set this to a somewhat large number.

        numBlocks.x = 1000;
        numBlocks.y = 1;
        numBlocks.z = 1;

    }

#if (AMREX_SPACEDIM == 1)

    numThreads.x = std::min(device_prop.maxThreadsDim[0], AMREX_GPU_MAX_THREADS);
    numThreads.x = std::max(numThreads.x, numThreadsMin.x);
    numThreads.y = 1;
    numThreads.z = 1;

#elif (AMREX_SPACEDIM == 2)

    numThreads.x = std::min(static_cast<unsigned>(device_prop.maxThreadsDim[0]), AMREX_GPU_MAX_THREADS / numThreadsMin.y);
    numThreads.y = std::min(static_cast<unsigned>(device_prop.maxThreadsDim[1]), AMREX_GPU_MAX_THREADS / numThreads.x);
    numThreads.x = std::max(numThreadsMin.x, numThreads.x);
    numThreads.y = std::max(numThreadsMin.y, numThreads.y);
    numThreads.z = 1;

#else

    numThreads.x = std::min(static_cast<unsigned>(device_prop.maxThreadsDim[0]), AMREX_GPU_MAX_THREADS / (numThreadsMin.y * numThreadsMin.z));
    numThreads.y = std::min(static_cast<unsigned>(device_prop.maxThreadsDim[1]), AMREX_GPU_MAX_THREADS / (numThreads.x    * numThreadsMin.z));
    numThreads.z = std::min(static_cast<unsigned>(device_prop.maxThreadsDim[2]), AMREX_GPU_MAX_THREADS / (numThreads.x    * numThreads.y   ));

    numThreads.x = std::max(numThreadsMin.x, numThreads.x);
    numThreads.y = std::max(numThreadsMin.y, numThreads.y);
    numThreads.z = std::max(numThreadsMin.z, numThreads.z);

#endif

    // Allow the user to override these at runtime.

    if (numBlocksOverride.x > 0)
        numBlocks.x = numBlocksOverride.x;
    if (numBlocksOverride.y > 0)
        numBlocks.y = numBlocksOverride.y;
    if (numBlocksOverride.z > 0)
        numBlocks.z = numBlocksOverride.z;

    if (numThreadsOverride.x > 0)
        numThreads.x = numThreadsOverride.x;
    if (numThreadsOverride.y > 0)
        numThreads.y = numThreadsOverride.y;
    if (numThreadsOverride.z > 0)
        numThreads.z = numThreadsOverride.z;

}

#endif

std::size_t
Device::freeMemAvailable ()
{
#ifdef AMREX_USE_GPU
    std::size_t f;
#ifndef AMREX_USE_SYCL
    std::size_t t;
#endif
#if defined(AMREX_USE_LOOM)
    amrex_loom::memory_info(&f, &t);
#else
    AMREX_HIP_OR_CUDA_OR_SYCL( AMREX_HIP_SAFE_CALL(hipMemGetInfo(&f,&t));,
                             AMREX_CUDA_SAFE_CALL(cudaMemGetInfo(&f,&t));,
                               f = device_prop.totalGlobalMem; );
#endif
#if defined (AMREX_USE_SYCL) && defined(__INTEL_LLVM_COMPILER)
    if (sycl_device->has(sycl::aspect::ext_intel_free_memory)) {
        f = sycl_device->get_info<sycl::ext::intel::info::device::free_memory>();
    }
#endif
    return f;
#else
    return 0;
#endif
}

void
Device::profilerStart ()
{
#ifdef AMREX_USE_CUDA
    AMREX_GPU_SAFE_CALL(cudaProfilerStart());
#elif (defined(AMREX_USE_HIP) && defined(AMREX_USE_ROCTX))
    roctxProfilerResume(0);
#endif

}

void
Device::profilerStop ()
{
#ifdef AMREX_USE_CUDA
    AMREX_GPU_SAFE_CALL(cudaProfilerStop());
#elif (defined(AMREX_USE_HIP) && defined(AMREX_USE_ROCTX))
    roctxProfilerPause(0);
#endif
}

#ifdef AMREX_USE_HYPRE
void hypreSynchronize ()
{
#ifdef AMREX_USE_GPU
#if (HYPRE_RELEASE_NUMBER > 23200) || (HYPRE_RELEASE_NUMBER == 23200 && HYPRE_DEVELOP_NUMBER >= 4)
    // hypre_SyncComputeStream does nothing unless hypre's compute-stream
    // sync flag is set (by default only with unified memory)
    hypre_ForceSyncComputeStream();
#else
    hypre_SyncCudaDevice(hypre_handle()); // works for non-cuda device too
#endif
#endif
}
#endif

#ifdef AMREX_USE_GPU
bool isStreamActive (gpuStream_t s)
{
#if defined(AMREX_USE_CUDA)
    return cudaStreamQuery(s) != cudaSuccess;
#elif defined(AMREX_USE_LOOM)
    return ! amrex_loom::stream_query(s);
#elif defined(AMREX_USE_HIP)
    return hipStreamQuery(s) != hipSuccess;
#elif defined(AMREX_USE_SYCL)
    return ! s.queue->ext_oneapi_empty();
#endif
}
#endif

}
