#include <AMReX_FFT.H>
#include <AMReX_FFT_Helper.H>
#include <AMReX_OpenMP.H>

#include <limits>
#include <map>

/// \cond DOXYGEN_IGNORE
#if !defined(AMREX_USE_GPU) && defined(AMREX_USE_MULTI_THREADED_FFTW)
namespace {
    // Fallbacks for FFTW older than 3.3.9, which does not have these
    // functions. FFTW's own are preferred by overload resolution.
    template <typename... A> [[maybe_unused]]
    int fftw_planner_nthreads (A...) { return amrex::OpenMP::get_max_threads(); }
    template <typename... A> [[maybe_unused]]
    int fftwf_planner_nthreads (A...) { return amrex::OpenMP::get_max_threads(); }
}
#endif

namespace amrex::FFT::detail
{

namespace
{
    long long s_initialized = 0;
    std::map<Key, PlanD> s_plans_d;
    std::map<Key, PlanF> s_plans_f;
}

void Initialize ()
{
    if (s_initialized == 0)
    {
#if defined(AMREX_USE_HIP) && defined(AMREX_USE_FFT)
        AMREX_ROCFFT_SAFE_CALL(rocfft_setup());
#elif !defined(AMREX_USE_GPU) && defined(AMREX_USE_MULTI_THREADED_FFTW)
        fftw_init_threads();
        fftwf_init_threads();
        fftw_plan_with_nthreads(amrex::OpenMP::get_max_threads());
        fftwf_plan_with_nthreads(amrex::OpenMP::get_max_threads());
#endif
    }

    ++s_initialized;

    amrex::ExecOnFinalize(amrex::FFT::detail::Finalize);
}

void Finalize ()
{
    if (s_initialized == 1)
    {
        Clear();

#if defined(AMREX_USE_HIP) && defined(AMREX_USE_FFT)
        AMREX_ROCFFT_SAFE_CALL(rocfft_cleanup());
#endif
        // We are not calling fftw[f]_cleanup_threads and fftw_cleanup here
        // to deallocate a small amount of persist data used by FFTW. This
        // can be regarded as a benign memory "leak". Trying to clean up
        // fftw data here sometimes causes memory issues when application
        // codes still have ffftw plans to be destroyed.
    }

    if (s_initialized > 0) { --s_initialized; }
}

#if !defined(AMREX_USE_GPU)
std::pair<int,int> set_fftw_planner_nthreads (std::pair<int,int> const& n)
{
#if defined(AMREX_USE_MULTI_THREADED_FFTW)
    std::pair<int,int> r{fftw_planner_nthreads(), fftwf_planner_nthreads()};
    fftw_plan_with_nthreads(n.first);
    fftwf_plan_with_nthreads(n.second);
    return r;
#else
    return n;
#endif
}
#endif

void Clear ()
{
    for (auto& [k, p] : s_plans_d) {
        Plan<double>::destroy_vendor_plan(p);
    }

    for (auto& [k, p] : s_plans_f) {
        Plan<float>::destroy_vendor_plan(p);
    }

    s_plans_d.clear();
    s_plans_f.clear();
}

PlanD* get_vendor_plan_d (Key const& key)
{
    if (auto found = s_plans_d.find(key); found != s_plans_d.end()) {
        return &(found->second);
    } else {
        return nullptr;
    }
}

PlanF* get_vendor_plan_f (Key const& key)
{
    if (auto found = s_plans_f.find(key); found != s_plans_f.end()) {
        return &(found->second);
    } else {
        return nullptr;
    }
}

void add_vendor_plan_d (Key const& key, PlanD plan)
{
    s_plans_d[key] = plan;
}

void add_vendor_plan_f (Key const& key, PlanF plan)
{
    s_plans_f[key] = plan;
}

CommStrategy resolve_comm_strategy (CommStrategy s, Long max_fab_bytes,
                                    std::size_t max_block_bytes, bool dense)
{
#ifdef AMREX_USE_MPI
    // The collectives use int byte counts and displacements. The buffer of
    // a process holds at most one FAB plus a little alignment padding.
    Long const max_bytes = Long(std::numeric_limits<int>::max())
        - 16 * Long(ParallelContext::NProcsSub());
    if (ParallelContext::NProcsSub() == 1 || max_fab_bytes > max_bytes
        || max_block_bytes == 0) // no messages at all (e.g. 1D or oned_mode)
    {
        s = CommStrategy::pointtopoint;
    } else if (s == CommStrategy::automatic) {
        if (!dense) {
            // Most process pairs exchange nothing (e.g. 3D pencils).
            s = CommStrategy::pointtopoint;
        } else if (max_block_bytes <= 64) {
            // Tiny messages are latency bound. MPI libraries have
            // logarithmic algorithms for MPI_Alltoall but not Alltoallv.
            s = CommStrategy::alltoall;
        } else {
            s = CommStrategy::alltoallv;
        }
    }
#else
    amrex::ignore_unused(max_fab_bytes, max_block_bytes, dense);
    s = CommStrategy::pointtopoint;
#endif
    return s;
}

int count_active_procs (std::initializer_list<FabArrayBase const*> fas)
{
    int n_active = 0;
    for (auto const* fa : fas) {
        if (!fa->empty()) { n_active = std::max(n_active, fa->size()); }
    }
    return std::min(n_active, ParallelContext::NProcsSub());
}

MPI_Comm make_active_comm (int n_active, bool& owned)
{
    MPI_Comm comm = ParallelContext::CommunicatorSub();
    owned = false;
#ifdef AMREX_USE_MPI
    int const nprocs = ParallelContext::NProcsSub();
    if (n_active < nprocs) {
        int const myproc = ParallelContext::MyProcSub();
        int const color = (myproc < n_active) ? 0 : MPI_UNDEFINED;
        BL_MPI_REQUIRE( MPI_Comm_split(ParallelContext::CommunicatorSub(), color, myproc, &comm) );
        owned = true;
    }
#else
    amrex::ignore_unused(n_active);
#endif
    return comm;
}

void free_active_comm (MPI_Comm comm, bool owned)
{
#ifdef AMREX_USE_MPI
    if (owned && comm != MPI_COMM_NULL) {
        MPI_Comm_free(&comm);
    }
#else
    amrex::ignore_unused(comm, owned);
#endif
}

DistributionMapping make_iota_distromap (Long n)
{
    AMREX_ASSERT(n <= ParallelContext::NProcsSub());
    Vector<int> pm(n);
    for (int i = 0; i < n; ++i) {
        pm[i] = ParallelContext::local_to_global_rank(i);
    }
    return DistributionMapping(std::move(pm));
}

#if defined(AMREX_USE_HIP) && defined(AMREX_USE_FFT)
void hip_execute (rocfft_plan plan, void **in, void **out)
{
    rocfft_execution_info execinfo = nullptr;
    AMREX_ROCFFT_SAFE_CALL(rocfft_execution_info_create(&execinfo));

    std::size_t buffersize = 0;
    AMREX_ROCFFT_SAFE_CALL(rocfft_plan_get_work_buffer_size(plan, &buffersize));

    auto* buffer = (void*)amrex::The_Arena()->alloc(buffersize);
    AMREX_ROCFFT_SAFE_CALL(rocfft_execution_info_set_work_buffer(execinfo, buffer, buffersize));

    AMREX_ROCFFT_SAFE_CALL(rocfft_execution_info_set_stream(execinfo, amrex::Gpu::gpuStream()));

    AMREX_ROCFFT_SAFE_CALL(rocfft_execute(plan, in, out, execinfo));

    // execinfo may be destroyed with the transform still queued.
    if (amrex::Gpu::inNoSyncRegion()) {
        amrex::Gpu::freeAsync(amrex::The_Arena(), buffer);
    } else {
        amrex::Gpu::streamSynchronize();
        amrex::The_Arena()->free(buffer);
    }

    AMREX_ROCFFT_SAFE_CALL(rocfft_execution_info_destroy(execinfo));
}
#endif

SubHelper::SubHelper (Box const& domain)
{
#if (AMREX_SPACEDIM == 1)
    amrex::ignore_unused(domain);
#elif (AMREX_SPACEDIM == 2)
    if (domain.length(0) == 1) {
        m_case = case_1n;
    }
#else
    if (domain.length(0) == 1 && domain.length(1) == 1) {
        m_case = case_11n;
    } else if (domain.length(0) == 1 && domain.length(2) == 1) {
        m_case = case_1n1;
    } else if (domain.length(0) == 1) {
        m_case = case_1nn;
    } else if (domain.length(1) == 1) {
        m_case = case_n1n;
    }
#endif
}

Box SubHelper::make_box (Box const& box) const
{
    return Box(make_iv(box.smallEnd()), make_iv(box.bigEnd()), box.ixType());
}

Periodicity SubHelper::make_periodicity (Periodicity const& period) const
{
    return Periodicity(make_iv(period.intVect()));
}

bool SubHelper::ghost_safe (IntVect const& ng) const
{
#if (AMREX_SPACEDIM == 1)
    amrex::ignore_unused(ng,this);
    return true;
#elif (AMREX_SPACEDIM == 2)
    if (m_case == case_1n) {
        return (ng[0] == 0);
    } else {
        return true;
    }
#else
    if (m_case == case_11n) {
        return (ng[0] == 0) && (ng[1] == 0);
    } else if (m_case == case_1n1) {
        return (ng[0] == 0);
    } else if (m_case == case_1nn) {
        return (ng[0] == 0);
    } else if (m_case == case_n1n) {
        return (ng[1] == 0);
    } else {
        return true;
    }
#endif
}

IntVect SubHelper::make_iv (IntVect const& iv) const
{
    return this->make_array(iv);
}

IntVect SubHelper::make_safe_ghost (IntVect const& ng) const
{
#if (AMREX_SPACEDIM == 1)
    amrex::ignore_unused(this);
    return ng;
#elif (AMREX_SPACEDIM == 2)
    if (m_case == case_1n) {
        return IntVect{0,ng[1]};
    } else {
        return ng;
    }
#else
    if (m_case == case_11n) {
        return IntVect{0,0,ng[2]};
    } else if (m_case == case_1n1) {
        return IntVect{0,ng[1],ng[2]};
    } else if (m_case == case_1nn) {
        return IntVect{0,ng[1],ng[2]};
    } else if (m_case == case_n1n) {
        return IntVect{ng[0],0,ng[2]};
    } else {
        return ng;
    }
#endif
}

BoxArray SubHelper::inverse_boxarray (BoxArray const& ba) const
{ // sub domain order -> original domain order
#if (AMREX_SPACEDIM == 1)
    amrex::ignore_unused(this);
    return ba;
#elif (AMREX_SPACEDIM == 2)
    AMREX_ALWAYS_ASSERT(m_case == case_1n);
    BoxList bl = ba.boxList();
    // sub domain order: y, x
    for (auto& b : bl) {
        auto const& lo = b.smallEnd();
        auto const& hi = b.bigEnd();
        b.setSmall(IntVect(lo[1],lo[0]));
        b.setBig  (IntVect(hi[1],hi[0]));
    }
    return BoxArray(std::move(bl));
#else
    BoxList bl = ba.boxList();
    if (m_case == case_11n) {
        // sub domain order: z, x, y
        for (auto& b : bl) {
            auto const& lo = b.smallEnd();
            auto const& hi = b.bigEnd();
            b.setSmall(IntVect(lo[1],lo[2],lo[0]));
            b.setBig  (IntVect(hi[1],hi[2],hi[0]));
        }
    } else if (m_case == case_1n1) {
        // sub domain order: y, x, z
        for (auto& b : bl) {
            auto const& lo = b.smallEnd();
            auto const& hi = b.bigEnd();
            b.setSmall(IntVect(lo[1],lo[0],lo[2]));
            b.setBig  (IntVect(hi[1],hi[0],hi[2]));
        }
    } else if (m_case == case_1nn) {
        // sub domain order: y, z, x
        for (auto& b : bl) {
            auto const& lo = b.smallEnd();
            auto const& hi = b.bigEnd();
            b.setSmall(IntVect(lo[2],lo[0],lo[1]));
            b.setBig  (IntVect(hi[2],hi[0],hi[1]));
        }
    } else if (m_case == case_n1n) {
        // sub domain order: x, z, y
        for (auto& b : bl) {
            auto const& lo = b.smallEnd();
            auto const& hi = b.bigEnd();
            b.setSmall(IntVect(lo[0],lo[2],lo[1]));
            b.setBig  (IntVect(hi[0],hi[2],hi[1]));
        }
    } else {
        amrex::Abort("SubHelper::inverse_boxarray: how did this happen?");
    }
    return BoxArray(std::move(bl));
#endif
}

IntVect SubHelper::inverse_order (IntVect const& order) const
{
#if (AMREX_SPACEDIM == 1)
    amrex::ignore_unused(this);
    return order;
#elif (AMREX_SPACEDIM == 2)
    amrex::ignore_unused(this);
    return IntVect(order[1],order[0]);
#else
    auto translate = [&] (int index) -> int
    {
        int r = index;
        if (m_case == case_11n) {
            // sub domain order: z, x, y
            if (index == 0) {
                r = 2;
            } else if (index == 1) {
                r = 0;
            } else {
                r = 1;
            }
        } else if (m_case == case_1n1) {
            // sub domain order: y, x, z
            if (index == 0) {
                r = 1;
            } else if (index == 1) {
                r = 0;
            } else {
                r = 2;
            }
        } else if (m_case == case_1nn) {
            // sub domain order: y, z, x
            if (index == 0) {
                r = 1;
            } else if (index == 1) {
                r = 2;
            } else {
                r = 0;
            }
        } else if (m_case == case_n1n) {
            // sub domain order: x, z, y
            if (index == 0) {
                r = 0;
            } else if (index == 1) {
                r = 2;
            } else {
                r = 1;
            }
        }
        return r;
    };

    IntVect iv;
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
        iv[idim] = translate(order[idim]);
    }
    return iv;
#endif
}

GpuArray<int,3> SubHelper::xyz_order () const
{
#if (AMREX_SPACEDIM == 1)
    amrex::ignore_unused(this);
    return GpuArray<int,3>{0,1,2};
#elif (AMREX_SPACEDIM == 2)
    if (m_case == case_1n) {
        return GpuArray<int,3>{1,0,2};
    } else {
        return GpuArray<int,3>{0,1,2};
    }
#else
    if (m_case == case_11n) {
        return GpuArray<int,3>{1,2,0};
    } else if (m_case == case_1n1) {
        return GpuArray<int,3>{1,0,2};
    } else if (m_case == case_1nn) {
        return GpuArray<int,3>{2,0,1};
    } else if (m_case == case_n1n) {
        return GpuArray<int,3>{0,2,1};
    } else {
        return GpuArray<int,3>{0,1,2};
    }
#endif
}

}
/// \endcond
