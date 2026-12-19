#include <AMReX.H>
#include <AMReX_Arena.H>
#include <AMReX_AsyncOut.H>
#include <AMReX_FileSystem.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_GpuControl.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_GpuUtility.H>
#include <AMReX_MFIter.H>
#include <AMReX_MultiFab.H>
#include <AMReX_OpenMP.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>
#include <AMReX_Utility.H>
#include <AMReX_VisMF.H>

#include <atomic>
#include <chrono>
#include <map>
#include <mutex>
#include <optional>
#include <vector>

using namespace amrex;

/**
 * Tests of the stream ordering of multi-stream loops in a
 * Gpu::StreamOrderedRegion.
 *
 * 1. A StreamIter loop started while a stream other than stream 0 is current
 *    (here, in an MFIter iteration on stream 1) must see the work queued on
 *    that stream before it, and the work queued on that stream after it must
 *    see the loop's work. Also for a loop on a single stream (a StreamIter in
 *    a Gpu::SingleStreamRegion).
 *
 * 2. FabArray::arrays() built for the first time in a StreamIter iteration
 *    must be usable from the loop's other streams.
 *
 * 3. VisMF::AsyncWrite (amrex.async_out=1) in the region writes the data
 *    that the GPU work queued before it produces (smoke test).
 *
 * 4. (With OpenMP.) Memory released with Gpu::freeAsync on a stream while
 *    another thread joins that stream (Gpu::detail::StreamSequencer::join)
 *    must not be freed before the kernels queued ahead of it on that stream
 *    finish. This is a stress test: the window it probes is narrow, and on
 *    CUDA it is usually shorter than a kernel launch, so it mainly catches
 *    regressions on HIP.
 *
 * 5. With CUDA, a loop over fewer boxes than there are GPU streams that
 *    builds FabArray::arrays() while the current stream is captured into a
 *    CUDA graph must not pull the streams it does not use into the capture,
 *    and the graph must read the arrays correctly. Also after a loop that
 *    synchronizes (MFItInfo::SetDeviceSync(true)) in the same region.
 *
 * 6. In a Gpu::StreamOrderedRegion, a stream's long wait list of
 *    Gpu::freeAsync frees is released by event, not by a host wait. With
 *    OpenMP, two threads queue kernels and free their memory on the same
 *    stream, so that they release its wait list concurrently. Memory must
 *    not be freed before its kernel finishes, and none may be lost.
 *
 * 7. An MFIter loop run outside the launch region in a
 *    Gpu::StreamOrderedRegion must see the GPU work queued before it.
 *
 * 8. (With OpenMP.) An MFIter loop shared by an OpenMP team must see the GPU
 *    work queued before the team, and a loop after the team must see the
 *    team's work, inside and outside a Gpu::StreamOrderedRegion. Also when
 *    the worker threads' current stream is not the master's.
 */

namespace {

// Dependent integer arithmetic that keeps one GPU thread busy for a while.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
unsigned spin (Long n) noexcept
{
    unsigned x = 1u;
    for (Long i = 0; i < n; ++i) { x = x * 1664525u + 1013904223u; }
    return x;
}

// Number of spin iterations that take about one millisecond on the GPU.
Long spin_iters_per_ms ()
{
    Gpu::DeviceVector<unsigned> sink(1);
    auto* p = sink.data();
    Long n = 1 << 16;
    while (true) {
        Gpu::synchronize();
        const double t0 = amrex::second();
        amrex::single_task([=] AMREX_GPU_DEVICE () { p[0] = spin(n); });
        Gpu::synchronize();
        const double dt = amrex::second() - t0;
        if (dt > 0.02 || n > (Long(1) << 40)) {
            return std::max(Long(1), static_cast<Long>(static_cast<double>(n) * 1.e-3 / dt));
        }
        n *= 4;
    }
}

enum struct LoopKind { StreamIterInfo, StreamIterPlain, StreamIterSingleStreamRegion };
constexpr LoopKind all_loop_kinds[] = {
    LoopKind::StreamIterInfo, LoopKind::StreamIterPlain, LoopKind::StreamIterSingleStreamRegion
};

const char* loop_name (LoopKind kind)
{
    switch (kind) {
    case LoopKind::StreamIterInfo: return "StreamIter(n, StreamItInfo)";
    case LoopKind::StreamIterPlain: return "StreamIter(n)";
    case LoopKind::StreamIterSingleStreamRegion: return "StreamIter in SingleStreamRegion";
    }
    return "";
}

// Runs a StreamIter loop with one item per box of mf from inside an MFIter
// iteration on stream 1, checks that the loop sees the work queued on stream 1
// before it, and that work queued after it sees the loop's.
int test_nested_loop (MultiFab const& mf, Long iters_per_ms, LoopKind kind,
                      bool warmup = false)
{
    const char* name = loop_name(kind);
    const int nboxes = mf.local_size();

    Gpu::DeviceVector<int> written(1, 0);  // set on stream 1 before the loop
    Gpu::DeviceVector<int> seen(nboxes, -1);  // what each loop item read
    Gpu::DeviceVector<unsigned> sink(nboxes, 0);
    Gpu::DeviceVector<int> joined(1, -1);  // read on stream 1 after the loop
    auto* pw = written.data();
    auto* ps = seen.data();
    auto* pk = sink.data();
    auto* pj = joined.data();
    const Long long_wait = warmup ? 0 : 50 * iters_per_ms;
    const Long short_wait = warmup ? 0 : iters_per_ms / 4;
    int origin = -1;
    int after = -1;
    Gpu::synchronize();

    {
        Gpu::StreamOrderedRegion stream_ordered;
        for (MFIter omfi(mf); omfi.isValid(); ++omfi) {
            if (omfi.LocalIndex() != 1) { continue; }
            origin = Gpu::Device::streamIndex();

            // Slow producer on the current stream.
            amrex::single_task([=] AMREX_GPU_DEVICE () {
                pk[0] = spin(long_wait);
                pw[0] = 1;
            });

            auto body = [&] (int b) {
                amrex::single_task([=] AMREX_GPU_DEVICE () {
                    const int v = pw[0];
                    pk[b] = spin(short_wait);
                    ps[b] = v;
                });
            };
            if (kind == LoopKind::StreamIterInfo) {
                for (Gpu::StreamIter sit(nboxes, Gpu::StreamItInfo{}); sit.isValid(); ++sit) {
                    body(sit());
                }
            } else if (kind == LoopKind::StreamIterSingleStreamRegion) {
                Gpu::SingleStreamRegion single_stream;
                for (Gpu::StreamIter sit(nboxes); sit.isValid(); ++sit) {
                    body(sit());
                }
            } else {
                for (Gpu::StreamIter sit(nboxes); sit.isValid(); ++sit) {
                    body(sit());
                }
            }

            after = Gpu::Device::streamIndex();
            // Consumer of every loop item's result.
            amrex::single_task([=] AMREX_GPU_DEVICE () {
                int s = 0;
                for (int b = 0; b < nboxes; ++b) { s += ps[b]; }
                pj[0] = s;
            });
        }
    }
    Gpu::synchronize();
    if (warmup) { return 0; }

    Vector<int> h_seen(nboxes);
    Gpu::copy(Gpu::deviceToHost, seen.begin(), seen.end(), h_seen.begin());
    int h_joined = 0;
    Gpu::copy(Gpu::deviceToHost, joined.begin(), joined.end(), &h_joined);

    int nfail = 0;
    int nstale = 0;
    for (int v : h_seen) { if (v != 1) { ++nstale; } }
    if (nstale > 0) {
        amrex::Print() << "FAIL nested " << name << ": " << nstale << " of " << nboxes
                       << " loop items ran before the work queued on stream " << origin
                       << " ahead of the loop\n";
        ++nfail;
    }
    if (after != origin) {
        amrex::Print() << "FAIL nested " << name << ": current stream after the loop is "
                       << after << ", expected " << origin << "\n";
        ++nfail;
    }
    if (h_joined != nboxes) {
        amrex::Print() << "FAIL nested " << name << ": work queued after the loop saw "
                       << h_joined << " of " << nboxes << " loop results\n";
        ++nfail;
    }
    if (nfail == 0) {
        amrex::Print() << "PASS nested " << name << " (origin stream " << origin << ")\n";
    }
    return nfail;
}

// Builds the arrays of a new MultiFab in iteration 1 of a StreamIter loop,
// behind a slow kernel on stream 1, and reads them in iteration 2.
int test_loop_arrays (BoxArray const& ba, Long iters_per_ms, bool warmup = false)
{
    MultiFab mf(ba, DistributionMapping(ba), 1, 0);
    const int n = mf.local_size();
    Gpu::DeviceVector<int> lo(n, -1);
    Gpu::DeviceVector<unsigned> sink(1, 0);
    auto* plo = lo.data();
    auto* pk = sink.data();
    const Long long_wait = warmup ? 0 : 50 * iters_per_ms;
    Gpu::synchronize();

    auto body = [&] (int i) {
        if (i == 1) {
            amrex::single_task([=] AMREX_GPU_DEVICE () { pk[0] = spin(long_wait); });
            amrex::ignore_unused(mf.const_arrays());  // first use: copied to the device
        } else if (i == 2) {
            auto const& ma = mf.const_arrays();
            amrex::single_task([=] AMREX_GPU_DEVICE () {
                for (int b = 0; b < n; ++b) { plo[b] = ma[b].begin[0]; }
            });
        }
    };
    {
        Gpu::StreamOrderedRegion stream_ordered;
        for (Gpu::StreamIter sit(n); sit.isValid(); ++sit) { body(sit()); }
    }
    Gpu::synchronize();
    if (warmup) { return 0; }
    const char* name = "StreamIter arrays";

    Vector<int> h_lo(n);
    Gpu::copy(Gpu::deviceToHost, lo.begin(), lo.end(), h_lo.begin());
    int nwrong = 0;
    for (int b = 0; b < n; ++b) {
        if (h_lo[b] != mf.fabbox(mf.IndexArray()[b]).smallEnd(0)) { ++nwrong; }
    }
    if (nwrong > 0) {
        amrex::Print() << "FAIL " << name << ": " << nwrong << " of " << n
                       << " Array4s read before their copy to the device\n";
        return 1;
    }
    amrex::Print() << "PASS " << name << "\n";
    return 0;
}

// Writes a MultiFab with VisMF::AsyncWrite (amrex.async_out=1) in a
// StreamOrderedRegion right after filling it, then reads the file back. A
// smoke test: AsyncWrite's own min/max reduction waits for the device before
// its device-to-host copies, and those copies usually finish before the
// writer thread reads them, so a missing wait in AsyncOut::Submit is not
// reliably caught here.
int test_async_write (BoxArray const& ba)
{
    if (!AsyncOut::UseAsyncOut()) {
        amrex::Print() << "SKIP async write: amrex.async_out is off\n";
        return 0;
    }
    const std::string dir = "StreamOrderedRegion_async";
    const std::string name = dir + "/mf";
    amrex::UtilCreateCleanDirectory(dir, true);
    constexpr Real value = 42.0;
    MultiFab mf(ba, DistributionMapping(ba), 1, 0);
    mf.setVal(0.0);
    Gpu::synchronize();

    {
        Gpu::StreamOrderedRegion stream_ordered;
        mf.setVal(value);
        VisMF::AsyncWrite(mf, name);
    }
    AsyncOut::Finish();
    ParallelDescriptor::Barrier();  // the last rank writes the header

    MultiFab in;
    VisMF::Read(in, name);
    const Real lo = in.min(0);
    const Real hi = in.max(0);
    ParallelDescriptor::Barrier();
    if (ParallelDescriptor::IOProcessor()) { FileSystem::RemoveAll(dir); }
    if (lo != value || hi != value) {
        amrex::Print() << "FAIL async write: file holds values in [" << lo << ", " << hi
                       << "], expected " << value << "\n";
        return 1;
    }
    amrex::Print() << "PASS async write\n";
    return 0;
}

#ifdef AMREX_USE_CUDA
// Captures, into a CUDA graph, an MFIter over 2 boxes whose iterations build
// and read FabArray::arrays() for the first time. Only the loop's streams may
// join the capture: a stream the loop does not use would stay in it until the
// capture ends, so that work queued on it meanwhile, e.g., by another thread,
// would be captured too or fail. (CUDA does not report such a stream as
// unjoined when no work was queued on it.)
//
// With synced_mf, a loop over its boxes that synchronizes the host
// (MFItInfo::SetDeviceSync(true)) runs first in the same region: it must not
// leave its streams counted as in use after it ends. With all_boxes, the
// captured loop is an MFIter(AllBoxes), which uses its streams like any loop.
int test_graph_capture_arrays (MultiFab const* synced_mf = nullptr, bool all_boxes = false,
                               bool warmup = false)
{
    BoxArray ba(Box(IntVect(1000), IntVect(AMREX_D_DECL(1007,1003,1003))));
    ba.maxSize(4);  // 2 boxes
    MultiFab mf(ba, DistributionMapping(ba), 1, 0);
    const int n = mf.local_size();
    if (n >= Gpu::Device::streamPoolSize()) {
        amrex::Print() << "SKIP graph capture: needs more GPU streams than local boxes\n";
        return 0;
    }
    Gpu::DeviceVector<int> lo(n, -1);
    auto* plo = lo.data();
    Gpu::synchronize();

    cudaGraph_t graph = nullptr;
    cudaError_t end_status = cudaSuccess;
    int ncaptured = 0;  // streams the loop does not use found in the capture
    {
        Gpu::StreamOrderedRegion stream_ordered;
        if (synced_mf) {
            for (MFIter mfi(*synced_mf, MFItInfo().SetDeviceSync(true)); mfi.isValid(); ++mfi) {}
        }
        const cudaStream_t s = Gpu::gpuStream();
        if (!warmup) {
            AMREX_CUDA_SAFE_CALL(cudaStreamBeginCapture(s, cudaStreamCaptureModeRelaxed));
        }
        const int nused = n;  // streams the loop uses
        auto body = [&] (int b) {
            auto const& ma = mf.const_arrays();
            amrex::single_task([=] AMREX_GPU_DEVICE () { plo[b] = ma[b].begin[0]; });
            if (!warmup) {
                const int idx = Gpu::Device::streamIndex();
                for (int i = nused; i < Gpu::Device::streamPoolSize(); ++i) {
                    Gpu::Device::setStreamIndex(i);
                    cudaStreamCaptureStatus status{};
                    AMREX_CUDA_SAFE_CALL(cudaStreamIsCapturing(Gpu::gpuStream(), &status));
                    if (status != cudaStreamCaptureStatusNone) { ++ncaptured; }
                }
                Gpu::Device::setStreamIndex(idx);
            }
        };
        if (all_boxes) {
            // One rank: the global index is the local one.
            const unsigned char flags = MFIter::AllBoxes;
            for (MFIter mfi(mf, flags); mfi.isValid(); ++mfi) { body(mfi.index()); }
        } else {
            for (MFIter mfi(mf); mfi.isValid(); ++mfi) { body(mfi.LocalIndex()); }
        }
        if (!warmup) {
            end_status = cudaStreamEndCapture(s, &graph);
            (void)cudaGetLastError();
        }
    }
    if (warmup) {
        Gpu::synchronize();
        return 0;
    }
    if (end_status != cudaSuccess) {
        amrex::Print() << "FAIL graph capture: ending the capture failed with "
                       << cudaGetErrorName(end_status) << "\n";
        if (graph) { cudaGraphDestroy(graph); }
        return 1;
    }
    if (ncaptured > 0) {
        amrex::Print() << "FAIL graph capture: streams the loop does not use joined the "
                       << "capture (" << ncaptured << " times)\n";
        if (graph) { cudaGraphDestroy(graph); }
        return 1;
    }

    cudaGraphExec_t exec = nullptr;
    AMREX_CUDA_SAFE_CALL(cudaGraphInstantiate(&exec, graph, 0));
    AMREX_CUDA_SAFE_CALL(cudaGraphLaunch(exec, Gpu::gpuStream()));
    Gpu::synchronize();
    AMREX_CUDA_SAFE_CALL(cudaGraphExecDestroy(exec));
    AMREX_CUDA_SAFE_CALL(cudaGraphDestroy(graph));

    Vector<int> h_lo(n);
    Gpu::copy(Gpu::deviceToHost, lo.begin(), lo.end(), h_lo.begin());
    int nwrong = 0;
    for (int b = 0; b < n; ++b) {
        if (h_lo[b] != mf.fabbox(mf.IndexArray()[b]).smallEnd(0)) { ++nwrong; }
    }
    if (nwrong > 0) {
        amrex::Print() << "FAIL graph capture: " << nwrong << " of " << n
                       << " Array4s read wrong in the graph\n";
        return 1;
    }
    amrex::Print() << "PASS graph capture of arrays in a 2-box "
                   << (all_boxes ? "MFIter(AllBoxes) loop" : "loop")
                   << (synced_mf ? " after a synchronizing loop" : "") << "\n";
    return 0;
}
#endif

// In a Gpu::StreamOrderedRegion with Gpu::setNoSyncRegion(false), a plain
// StreamIter must synchronize at its end like outside the region: the host
// reads the results of device-to-host copies queued in the loop right after
// it, without waiting.
int test_streamiter_sync_turned_on (Long iters_per_ms, bool warmup = false)
{
    constexpr int n = 4;
    Gpu::DeviceVector<int> d(n, 0);
    Gpu::DeviceVector<unsigned> sink(n, 0);
    auto* pd = d.data();
    auto* pk = sink.data();
    auto* h = static_cast<int*>(The_Pinned_Arena()->alloc(n * sizeof(int)));
    for (int i = 0; i < n; ++i) { h[i] = 0; }
    const Long long_wait = warmup ? 0 : 50 * iters_per_ms;
    Gpu::synchronize();

    Vector<int> seen(n, -1);
    {
        Gpu::StreamOrderedRegion stream_ordered;
        const bool prev = Gpu::setNoSyncRegion(false);
        for (Gpu::StreamIter sit(n); sit.isValid(); ++sit) {
            const int i = sit();
            amrex::single_task([=] AMREX_GPU_DEVICE () {
                pk[i] = spin(long_wait);
                pd[i] = i + 1;
            });
            Gpu::dtoh_memcpy_async(h + i, pd + i, sizeof(int));
        }
        for (int i = 0; i < n; ++i) { seen[i] = h[i]; }  // no explicit wait
        Gpu::setNoSyncRegion(prev);
    }
    Gpu::synchronize();
    The_Pinned_Arena()->free(h);
    if (warmup) { return 0; }

    int nstale = 0;
    for (int i = 0; i < n; ++i) { if (seen[i] != i + 1) { ++nstale; } }
    if (nstale > 0) {
        amrex::Print() << "FAIL StreamIter with no-sync turned off: " << nstale << " of " << n
                       << " results read before the loop's copies finished\n";
        return 1;
    }
    amrex::Print() << "PASS StreamIter with no-sync turned off\n";
    return 0;
}

// A Gpu::DeferredSyncRegion outside a no-sync region synchronizes at its
// end: the host reads the results of device-to-host copies queued in an
// MFIter loop right after it, without waiting. Both region modes are on
// inside it and restored at its end, also when it is nested.
int test_deferred_sync_region (MultiFab const& mf, Long iters_per_ms, bool warmup = false)
{
    const int n = std::min(4, mf.local_size());
    Gpu::DeviceVector<int> d(n, 0);
    Gpu::DeviceVector<unsigned> sink(n, 0);
    auto* pd = d.data();
    auto* pk = sink.data();
    auto* h = static_cast<int*>(The_Pinned_Arena()->alloc(n * sizeof(int)));
    for (int i = 0; i < n; ++i) { h[i] = 0; }
    const Long long_wait = warmup ? 0 : 50 * iters_per_ms;
    Gpu::synchronize();

    bool flags_ok = !Gpu::inNoSyncRegion() && !Gpu::inStreamOrderedRegion();
    {
        Gpu::DeferredSyncRegion region;
        flags_ok = flags_ok && Gpu::inNoSyncRegion() && Gpu::inStreamOrderedRegion();
        for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
            const int i = mfi.LocalIndex();
            if (i >= n) { continue; }
            amrex::single_task([=] AMREX_GPU_DEVICE () {
                pk[i] = spin(long_wait);
                pd[i] = i + 1;
            });
            Gpu::dtoh_memcpy_async(h + i, pd + i, sizeof(int));
        }
    }
    Vector<int> seen(n, -1);
    for (int i = 0; i < n; ++i) { seen[i] = h[i]; }  // no explicit wait
    flags_ok = flags_ok && !Gpu::inNoSyncRegion() && !Gpu::inStreamOrderedRegion();
    {
        Gpu::NoSyncRegion outer;
        {
            Gpu::DeferredSyncRegion inner;
            flags_ok = flags_ok && Gpu::inNoSyncRegion() && Gpu::inStreamOrderedRegion();
        }
        flags_ok = flags_ok && Gpu::inNoSyncRegion() && !Gpu::inStreamOrderedRegion();
    }
    Gpu::synchronize();
    The_Pinned_Arena()->free(h);
    if (warmup) { return 0; }

    int nstale = 0;
    for (int i = 0; i < n; ++i) { if (seen[i] != i + 1) { ++nstale; } }
    if (nstale > 0 || !flags_ok) {
        amrex::Print() << "FAIL DeferredSyncRegion: " << nstale << " of " << n
                       << " results read before the region's work finished"
                       << (flags_ok ? "" : "; wrong region flags") << "\n";
        return 1;
    }
    amrex::Print() << "PASS DeferredSyncRegion\n";
    return 0;
}

// Forwards to The_Arena and counts frees of watched memory whose kernel has
// not finished yet.
class WatchingArena final : public Arena
{
public:
    void* alloc (std::size_t sz) override { return The_Arena()->alloc(sz); }

    void free (void* p) override {
        {
            std::lock_guard<std::mutex> lock(m_mutex);
            auto it = m_done.find(p);
            if (it != m_done.end()) {
                if (*(it->second) == 0) { ++m_early; }
                m_done.erase(it);
                ++m_freed;
            }
        }
        The_Arena()->free(p);
    }

    void watch (void* p, volatile int* done) {
        std::lock_guard<std::mutex> lock(m_mutex);
        m_done[p] = done;
    }

    int early () {
        std::lock_guard<std::mutex> lock(m_mutex);
        return m_early;
    }

    int freed () {
        std::lock_guard<std::mutex> lock(m_mutex);
        return m_freed;
    }

private:
    std::mutex m_mutex;
    std::map<void*, volatile int*> m_done;
    int m_early = 0;
    int m_freed = 0;
};

// One thread queues kernels on stream 1 and releases their memory with
// Gpu::freeAsync while the main thread joins stream 1 into stream 0.
// Synchronizing stream 0 afterwards must only free memory whose kernel is done.
#ifdef AMREX_USE_OMP
int test_join_concurrent_free (Long iters_per_ms, int ntrials)
{
    constexpr int nbufs = 32;
    WatchingArena arena;
    auto* done = static_cast<int*>(The_Pinned_Arena()->alloc(nbufs * sizeof(int)));
    const Long wait = iters_per_ms;
    int nmid = 0;  // trials in which the join split the worker's frees

    for (int trial = 0; trial < ntrials; ++trial) {
        std::vector<void*> bufs(nbufs);
        for (int k = 0; k < nbufs; ++k) {
            done[k] = 0;
            bufs[k] = arena.alloc(sizeof(unsigned));
            arena.watch(bufs[k], done + k);
        }
        Gpu::synchronize();

        // OpenMP threads, not a std::thread: AMReX keeps the current stream
        // per OpenMP thread, so a std::thread would share the main thread's.
        std::atomic<bool> ready{false};
        std::atomic<bool> go{false};
#pragma omp parallel num_threads(2)
        if (omp_get_thread_num() == 1) {
            ready = true;
            while (!go) {}
            Gpu::Device::setStreamIndex(1);
            for (int k = 0; k < nbufs; ++k) {
                auto* p = static_cast<unsigned*>(bufs[k]);
                volatile int* d = done + k;
                amrex::single_task([=] AMREX_GPU_DEVICE () {
                    *p = spin(wait);
                    *d = 1;
                });
                Gpu::freeAsync(&arena, bufs[k]);
            }
            Gpu::Device::setStreamIndex(0);
        } else {
            while (!ready) {}
            go = true;
            // Join at a different point of the worker's queueing in each trial.
            const auto t0 = std::chrono::steady_clock::now();
            const auto delay = std::chrono::microseconds(5 * (trial % 40));
            while (std::chrono::steady_clock::now() - t0 < delay) {}
            Gpu::detail::LoopStreams streams;
            Gpu::detail::theStreamSequencer().fork(streams, {.nitems = 2, .max_width = 2,
                                                   .fork = Gpu::detail::StreamEdge::Gpu,
                                                   .join = Gpu::detail::StreamEdge::Gpu});
            Gpu::detail::theStreamSequencer().join(streams);
        }

        Gpu::Device::setStreamIndex(0);
        const int freed0 = arena.freed();
        Gpu::streamSynchronize();  // frees what the join handed to stream 0
        const int moved = arena.freed() - freed0;
        if (moved > 0 && moved < nbufs) { ++nmid; }
        Gpu::synchronize();
    }

    The_Pinned_Arena()->free(done);

    const int early = arena.early();
    if (early > 0) {
        amrex::Print() << "FAIL join with concurrent freeAsync: " << early
                       << " buffers freed while their kernel was still running ("
                       << ntrials << " trials, " << nmid << " joined mid-burst)\n";
        return 1;
    }
    amrex::Print() << "PASS join with concurrent freeAsync (" << ntrials << " trials, "
                   << nmid << " joined mid-burst)\n";
    return 0;
}
#endif

// Queues many short kernels on stream 0 from nthreads threads, each followed
// by a Gpu::freeAsync of the memory it writes, so that the stream's wait list
// is released by event many times over (and with more than one thread,
// concurrently), also while the oldest events are still pending.
int test_retire_wait_list (Long iters_per_ms, int nthreads)
{
    constexpr int nper = 1500;    // frees per thread: many wait lists of 100
    const int nbufs = nper * nthreads;
    WatchingArena arena;
    auto* done = static_cast<int*>(The_Pinned_Arena()->alloc(nbufs * sizeof(int)));
    std::vector<void*> bufs(nbufs);
    for (int k = 0; k < nbufs; ++k) {
        done[k] = 0;
        bufs[k] = arena.alloc(sizeof(unsigned));
        arena.watch(bufs[k], done + k);
    }
    Gpu::synchronize();

    const Long wait = std::max(Long(1), iters_per_ms / 50);  // ~20 us each
    {
        Gpu::StreamOrderedRegion stream_ordered;
#ifdef AMREX_USE_OMP
#pragma omp parallel num_threads(nthreads)
#endif
        {
            Gpu::Device::setStreamIndex(0);
            const int t = OpenMP::get_thread_num();
            for (int i = 0; i < nper; ++i) {
                const int k = t * nper + i;
                auto* p = static_cast<unsigned*>(bufs[k]);
                volatile int* d = done + k;
                amrex::single_task([=] AMREX_GPU_DEVICE () {
                    *p = spin(wait);
                    *d = 1;
                });
                Gpu::freeAsync(&arena, bufs[k]);
            }
        }
        Gpu::Device::setStreamIndex(0);
        Gpu::streamSynchronize();  // releases what is still pending
    }
    Gpu::synchronize();
    The_Pinned_Arena()->free(done);

    const int early = arena.early();
    const int freed = arena.freed();
    if (early > 0 || freed != nbufs) {
        amrex::Print() << "FAIL retire wait list (" << nthreads << " threads): " << early
                       << " buffers freed while their kernel was still running, "
                       << freed << " of " << nbufs << " freed\n";
        return 1;
    }
    amrex::Print() << "PASS retire wait list (" << nthreads << " threads, "
                   << nbufs << " frees)\n";
    return 0;
}

}

// Queues a slow kernel that writes mf (in pinned memory), then reads mf on
// the host in an MFIter loop outside the launch region, with no explicit wait.
int test_host_loop (Long iters_per_ms, bool warmup = false)
{
    BoxArray ba(Box(IntVect(0), IntVect(7)));
    ba.maxSize(4);
    MultiFab mf(ba, DistributionMapping(ba), 1, 0, MFInfo().SetArena(The_Pinned_Arena()));
    mf.setVal(0.0);
    Gpu::DeviceVector<unsigned> sink(1, 0);
    auto* pk = sink.data();
    const Long long_wait = warmup ? 0 : 50 * iters_per_ms;
    Gpu::synchronize();

    Long nstale = 0;
    {
        Gpu::StreamOrderedRegion stream_ordered;
        amrex::single_task([=] AMREX_GPU_DEVICE () { pk[0] = spin(long_wait); });
        auto const& ma = mf.arrays();
        ParallelFor(mf, [=] AMREX_GPU_DEVICE (int b, int i, int j, int k)
        {
            ma[b](i,j,k) = 1.0;
        });
        Gpu::LaunchSafeGuard lsg(false);
        for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
            auto const& a = mf.const_array(mfi);
            amrex::LoopOnCpu(mfi.validbox(), [&] (int i, int j, int k)
            {
                if (a(i,j,k) != 1.0) { ++nstale; }
            });
        }
    }
    Gpu::synchronize();
    if (warmup) { return 0; }

    ParallelDescriptor::ReduceLongSum(nstale);
    if (nstale > 0) {
        amrex::Print() << "FAIL MFIter loop outside the launch region: " << nstale
                       << " values read before the kernel finished\n";
        return 1;
    }
    amrex::Print() << "PASS MFIter loop outside the launch region\n";
    return 0;
}

#ifdef AMREX_USE_OMP
// Queues a slow kernel and then a write of a on the current stream, then in an
// OpenMP team computes b = a + 1 in an MFIter loop, then c = 2 b after the
// team. Checks c, and so the order of the three, on the host.
int test_team_loop (BoxArray const& ba, Long iters_per_ms, bool ordered, bool stale_workers,
                    bool warmup = false)
{
    DistributionMapping dm(ba);
    MultiFab a(ba, dm, 1, 0), b(ba, dm, 1, 0), c(ba, dm, 1, 0);
    a.setVal(0.0);
    b.setVal(0.0);
    c.setVal(0.0);
    auto const& ma = a.arrays();  // built here: building them may wait for the device
    Gpu::DeviceVector<unsigned> sink(1, 0);
    auto* pk = sink.data();
    const Long long_wait = warmup ? 0 : 50 * iters_per_ms;
    const int nthreads = std::min(4, OpenMP::get_max_threads());
    if (stale_workers) {
#pragma omp parallel num_threads(nthreads)
        if (OpenMP::get_thread_num() > 0) { Gpu::Device::setStreamIndex(1); }
    }
    Gpu::synchronize();

    {
        std::optional<Gpu::StreamOrderedRegion> stream_ordered;
        if (ordered) { stream_ordered.emplace(); }
        amrex::single_task([=] AMREX_GPU_DEVICE () { pk[0] = spin(long_wait); });
        ParallelFor(a, [=] AMREX_GPU_DEVICE (int bno, int i, int j, int k)
        {
            ma[bno](i,j,k) = 1.0;
        });
#pragma omp parallel num_threads(nthreads)
        for (MFIter mfi(b); mfi.isValid(); ++mfi) {
            auto const& aa = a.const_array(mfi);
            auto const& bb = b.array(mfi);
            ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k)
            {
                bb(i,j,k) = aa(i,j,k) + 1.0;
            });
        }
        for (MFIter mfi(c); mfi.isValid(); ++mfi) {
            auto const& bb = b.const_array(mfi);
            auto const& cc = c.array(mfi);
            ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k)
            {
                cc(i,j,k) = 2.0 * bb(i,j,k);
            });
        }
    }
    Gpu::synchronize();
#pragma omp parallel num_threads(nthreads)
    Gpu::Device::setStreamIndex(0);
    if (warmup) { return 0; }

    const Real cmin = c.min(0);
    const Real cmax = c.max(0);
    std::string name = std::string("MFIter loop in an OpenMP team (") + std::to_string(nthreads)
        + " threads" + (ordered ? ", in a StreamOrderedRegion" : "")
        + (stale_workers ? ", workers on another stream" : "") + ")";
    if (cmin != 4.0 || cmax != 4.0) {
        amrex::Print() << "FAIL " << name << ": c in [" << cmin << ", " << cmax
                       << "], expected 4\n";
        return 1;
    }
    amrex::Print() << "PASS " << name << "\n";
    return 0;
}
#endif

int main (int argc, char* argv[])
{
    int nfail = 0;
    amrex::Initialize(argc, argv, true, MPI_COMM_WORLD, [] () {
        ParmParse pp("amrex");
        int async_out = 1;  // for test_async_write
        pp.queryAdd("async_out", async_out);
    });
    {
        const Long iters_per_ms = spin_iters_per_ms();

        // These also run with one GPU stream.
        test_host_loop(iters_per_ms, true);
        nfail += test_host_loop(iters_per_ms);
        nfail += test_retire_wait_list(iters_per_ms, 1);
#ifdef AMREX_USE_OMP
        if (OpenMP::get_max_threads() < 2) {
            amrex::Print() << "SKIP retire wait list with 2 threads: needs 2 OpenMP threads\n";
        } else {
            nfail += test_retire_wait_list(iters_per_ms, 2);
        }
#endif

        if (Gpu::Device::numGpuStreams() < 2) {
            amrex::Print() << "SKIP the other tests: they need at least 2 GPU streams\n";
        } else {
            int ntrials = 100;
            ParmParse pp;
            pp.query("ntrials", ntrials);

            BoxArray ba(Box(IntVect(0), IntVect(15)));
            ba.maxSize(4);  // at least four boxes in any dimension
            MultiFab mf(ba, DistributionMapping(ba), 1, 0);

            if (mf.local_size() < 2) {
                amrex::Print() << "SKIP nested loops: needs at least 2 local boxes\n";
            } else {
                // Launch every kernel once first: loading a kernel's module on its
                // first launch (e.g., CUDA lazy loading) can wait for the device.
                for (auto kind : all_loop_kinds) {
                    test_nested_loop(mf, iters_per_ms, kind, true);
                }
                for (auto kind : all_loop_kinds) {
                    nfail += test_nested_loop(mf, iters_per_ms, kind);
                }
            }

            if (mf.local_size() < 3) {
                amrex::Print() << "SKIP loop arrays: needs at least 3 local boxes\n";
            } else {
                // The boxes differ from the warm-up's, so that a device table
                // left over from it cannot pass for the new one.
                test_loop_arrays(ba, iters_per_ms, true);
                BoxArray ba2 = ba;
                ba2.shift(IntVect(1000));
                nfail += test_loop_arrays(ba2, iters_per_ms);
            }
            nfail += test_async_write(ba);
#ifdef AMREX_USE_OMP
            if (OpenMP::get_max_threads() < 2) {
                amrex::Print() << "SKIP join with concurrent freeAsync: needs 2 OpenMP threads\n";
            } else {
                nfail += test_join_concurrent_free(iters_per_ms, ntrials);
            }
#else
            amrex::Print() << "SKIP join with concurrent freeAsync: needs OpenMP\n";
#endif
#ifdef AMREX_USE_OMP
            if (OpenMP::get_max_threads() < 2) {
                amrex::Print() << "SKIP MFIter loop in an OpenMP team: needs 2 OpenMP threads\n";
            } else {
                test_team_loop(ba, iters_per_ms, true, false, true);
                for (bool ordered : {false, true}) {
                    for (bool stale : {false, true}) {
                        nfail += test_team_loop(ba, iters_per_ms, ordered, stale);
                    }
                }
            }
#endif
            test_streamiter_sync_turned_on(iters_per_ms, true);
            nfail += test_streamiter_sync_turned_on(iters_per_ms);
            test_deferred_sync_region(mf, iters_per_ms, true);
            nfail += test_deferred_sync_region(mf, iters_per_ms);
#ifdef AMREX_USE_CUDA
            test_graph_capture_arrays(nullptr, false, true);
            nfail += test_graph_capture_arrays();
            nfail += test_graph_capture_arrays(&mf);
            if (ParallelDescriptor::NProcs() == 1) {
                nfail += test_graph_capture_arrays(nullptr, true);
            }
#endif
        }
    }
    amrex::Finalize();
    return nfail == 0 ? 0 : 1;
}
