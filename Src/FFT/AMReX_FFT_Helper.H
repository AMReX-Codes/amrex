#ifndef AMREX_FFT_HELPER_H_
#define AMREX_FFT_HELPER_H_
#include <AMReX_Config.H>

#include <AMReX.H>
#include <AMReX_BLProfiler.H>
#include <AMReX_DataAllocator.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Enum.H>
#include <AMReX_FabArray.H>
#include <AMReX_Gpu.H>
#include <AMReX_GpuComplex.H>
#include <AMReX_Geometry.H>
#include <AMReX_Math.H>
#include <AMReX_NonLocalBC.H>
#include <AMReX_OpenMP.H>
#include <AMReX_Periodicity.H>

/**
 * \file AMReX_FFT_Helper.H
 *
 * Internal helper types and vendor-plan abstractions shared by all FFT backends.
 */

#if defined(AMREX_USE_CUDA)
#  include <cufft.h>
#  include <cuComplex.h>
#elif defined(AMREX_USE_HIP)
#  if __has_include(<rocfft/rocfft.h>)  // ROCm 5.3+
#    include <rocfft/rocfft.h>
#  else
#    include <rocfft.h>
#  endif
#  include <hip/hip_complex.h>
#elif defined(AMREX_USE_SYCL)
#  if __has_include(<oneapi/mkl/dft.hpp>) // oneAPI 2025.0
#    include <oneapi/mkl/dft.hpp>
#else
#    define AMREX_USE_MKL_DFTI_2024 1
#    include <oneapi/mkl/dfti.hpp>
#  endif
#else
#  include <fftw3.h>
#endif

#include <algorithm>
#include <complex>
#include <initializer_list>
#include <limits>
#include <memory>
#include <tuple>
#include <utility>
#include <variant>

namespace amrex::FFT
{

enum struct Direction { forward, backward, both, none };

enum struct DomainStrategy { automatic, slab, pencil };

//! How the distributed transposes exchange data between processes.
AMREX_ENUM( CommStrategy, automatic, pointtopoint, alltoallv, alltoall );

/**
 * \brief Boundary types for FFT::R2X and the FFT Poisson solvers.
 *
 * - periodic: must be paired with periodic.
 * - even, odd: even or odd about the point half a grid spacing outside
 *   the first or last data point.
 * - even_node: even about the first or last data point.
 * - odd_node: odd about the point one grid spacing outside the first or
 *   last data point, where the data are zero and not stored.
 *
 * even and odd can be paired with each other, and so can even_node and
 * odd_node. For n points, (even_node,even_node) is the DCT-I, which
 * requires n > 1, and (odd_node,odd_node) is the DST-I. FFT::Poisson and
 * FFT::PoissonHybrid do not support even_node and odd_node.
 */
AMREX_ENUM( Boundary, periodic, even, odd, even_node, odd_node );

enum struct Kind { none, r2c_f, r2c_b, c2c_f, c2c_b, r2r_ee_f, r2r_ee_b,
                   r2r_oo_f, r2r_oo_b, r2r_eo, r2r_oe, r2r_ee_node, r2r_oo_node };

/**
 * \brief Return the default factor count used for selecting fast FFT lengths.
 *
 * The default is platform dependent. CUDA currently uses 5; other backends
 * currently use 6. This tuning default may change in the future.
 *
 * \return Default number of prime factors used by FFT::nextFastLen.
 */
[[nodiscard]] constexpr int
FastNumPrimeFactors () noexcept
{
#if defined(AMREX_USE_CUDA)
    return 5;
#else
    return 6;
#endif
}

struct Info
{
    //! Domain composition strategy.
    DomainStrategy domain_strategy = DomainStrategy::automatic;

    //! For automatic strategy, this is the size per process below which we
    //! switch from slab to pencil.
    int pencil_threshold = 4;

    //! Supported only in 3D. When twod_mode is true, FFT is performed on
    //! the first two dimensions only and the third dimension size is the
    //! batch size.
    bool twod_mode = false;

    //! - 2D builds: oned_mode=true means we FFT in x only and treat y as the
    //!   batch size.
    //! - 3D builds with twod_mode=false: same behavior as the 2D case, but the
    //!   z-dimension also participates in the batch.
    //! - 3D builds with twod_mode=true: setting oned_mode=true further signals
    //!   that exactly one of {nx, ny} is 1, so only the non-degenerate
    //!   direction needs FFT work while the other stays batched.
    bool oned_mode = false;

    //! Batched FFT size. Only support in R2C, not R2X.
    int batch_size = 1;

    //! Max number of processes to use
    int nprocs = std::numeric_limits<int>::max();

    //! Communication strategy for the distributed transposes.
    CommStrategy comm_strategy = CommStrategy::automatic;

    //! Whether OpenBCSolver pads internal FFT lengths for better performance.
    bool openbc_padding = true;

    //! Number of prime factors used by FFT::nextFastLen for OpenBCSolver padding.
    //! Defaults to FFT::FastNumPrimeFactors().
    int openbc_padding_nfactors = FastNumPrimeFactors();

    /**
     * \brief Select how the domain is decomposed across MPI ranks.
     *
     * \param s Strategy (automatic|slab|pencil).
     * \return Reference to this Info.
     */
    Info& setDomainStrategy (DomainStrategy s) { domain_strategy = s; return *this; }
    /**
     * \brief Override the slab→pencil break-even threshold for the automatic strategy.
     *
     * \param t Minimum cells per rank before switching to pencil decomposition.
     * \return Reference to this Info.
     */
    Info& setPencilThreshold (int t) { pencil_threshold = t; return *this; }
    /**
     * \brief Restrict transforms to the first two dimensions (3-D problems only).
     *
     * \param x True to operate on x/y planes while batching along z.
     * \return Reference to this Info.
     */
    Info& setTwoDMode (bool x) { twod_mode = x; return *this; }
    /**
     * \brief Flag the degenerate 2-D mode (`nx==1` or `ny==1`) that still batches along z.
     *
     * This keeps the solver in “two-dimensional” mode but makes it clear that
     * only one transverse direction has more than one cell; the z-direction
     * remains the batch axis.
     *
     * \param x True when running on effectively 1-D x/y planes while batching along z.
     * \return Reference to this Info.
     */
    Info& setOneDMode (bool x) { oned_mode = x; return *this; }
    /**
     * \brief Specify the batch size for FFT.
     *
     * \param bsize Number of independent transforms executed together.
     * \return Reference to this Info.
     */
    Info& setBatchSize (int bsize) { batch_size = bsize; return *this; }
    /**
     * \brief Cap the number of MPI ranks used by FFT.
     *
     * \param n Maximum participating ranks.
     * \return Reference to this Info.
     */
    Info& setNumProcs (int n) { nprocs = n; return *this; }
    /**
     * \brief Select how the distributed transposes communicate.
     *
     * AMReX may use another strategy when the requested one does not apply.
     *
     * \param s Strategy (automatic|pointtopoint|alltoallv|alltoall).
     * \return Reference to this Info.
     */
    Info& setCommStrategy (CommStrategy s) { comm_strategy = s; return *this; }
    /**
     * \brief Enable or disable OpenBCSolver internal FFT padding.
     *
     * \param x True to pad OpenBCSolver FFT lengths to fast sizes.
     * \return Reference to this Info.
     */
    Info& setOpenBCPadding (bool x) { openbc_padding = x; return *this; }
    /**
     * \brief Set the factor count used for OpenBCSolver FFT padding.
     *
     * \param n Number of prime factors passed to FFT::nextFastLen. It must be between 3 and 6.
     * \return Reference to this Info.
     */
    Info& setOpenBCPaddingNumPrimeFactors (int n)
    {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            3 <= n && 6 >= n,
            "amrex::FFT::Info::setOpenBCPaddingNumPrimeFactors: nfactors must be between 3 and 6");
        openbc_padding_nfactors = n;
        return *this;
    }
};

/// \cond DOXYGEN_IGNORE
namespace detail
{
#if !defined(AMREX_USE_GPU)
// Set the number of threads of the FFTW planners (double, float) and
// return the old numbers. No-op if AMReX does not use FFTW's threads.
std::pair<int,int> set_fftw_planner_nthreads (std::pair<int,int> const& n);
#endif

inline Geometry shift_geom (Geometry const& geom)
{
    auto const& dom = geom.Domain();
    auto const& dlo = dom.smallEnd();
    if (dlo == 0) {
        return geom;
    } else {
        return Geometry(amrex::shift(dom,-dlo), geom.ProbDomain(), geom.CoordInt(),
                        geom.isPeriodic());
    }
}

template <typename MF>
void shift_mf (IntVect const& domain_lo, MF const& mf, MF& new_mf)
{
    BoxArray ba = mf.boxArray();
    ba.shift(-domain_lo);
    new_mf.define(ba, mf.DistributionMap(), mf.nComp(), mf.nGrowVect(),
                  MFInfo().SetAlloc(false));
    for (MFIter mfi(mf, MFItInfo().DisableDeviceSync()); mfi.isValid(); ++mfi) {
        typename MF::fab_type fab(mf[mfi], amrex::make_alias, 0, mf.nComp());
        fab.shift(-domain_lo);
        new_mf.setFab(mfi, std::move(fab));
    }
}

template <typename MF>
void shift_mfs (IntVect const& domain_lo, MF const& mf1, MF const& mf2,
                MF& new_mf1, MF& new_mf2)
{
    AMREX_ALWAYS_ASSERT(mf1.boxArray() == mf2.boxArray() &&
                        mf1.DistributionMap() == mf2.DistributionMap());
    detail::shift_mf(domain_lo, mf1, new_mf1);
    detail::shift_mf(domain_lo, mf2, new_mf2);
}

inline void next_fast_len_doit (Long target, Long n, int const* factors,
                                int nfactors, int ifactor, Long& best)
{
    if (n >= target) {
        best = std::min(best, n);
        return;
    }

    if (ifactor == nfactors) {
        // Factors 2 and 3 are handled here: try each n * 3^b, multiply it
        // by the smallest power of 2 that reaches target, and keep the best.
        Long const max_m3 = std::numeric_limits<int>::max() / 3;
        Long const max_m2 = std::numeric_limits<int>::max() / 2;
        for (Long m3 = n; m3 < best; ) {
            Long k = m3;
            bool overflow = false;
            while (k < target) {
                if (k > max_m2) {
                    overflow = true;
                    break;
                }
                k *= 2;
            }
            if (!overflow && k < best) {
                best = k;
            }
            if (m3 > max_m3) {
                break;
            }
            m3 *= 3;
        }
        return;
    }

    int const factor = factors[ifactor];
    Long const max_len = std::numeric_limits<int>::max();
    Long const max_m = max_len / factor;
    for (Long m = n; m < best; ) {
        next_fast_len_doit(target, m, factors, nfactors, ifactor+1, best);
        if (m > max_m) {
            break;
        }
        m *= factor;
    }
}
}
/// \endcond

/**
 * \brief Return the smallest fast FFT length greater than or equal to \p target.
 *
 * The allowed factors are the first \p nfactors values from {2, 3, 5, 7, 11, 13}.
 * When \p nfactors is omitted, FFT::FastNumPrimeFactors() provides a
 * platform-dependent default.
 *
 * \param target Minimum requested FFT length. It must be positive.
 * \param nfactors Number of supported prime factors. It must be between 3 and 6.
 * \return A fast FFT length no smaller than \p target.
 */
[[nodiscard]] inline int
nextFastLen (int target, int nfactors = FastNumPrimeFactors())
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(target > 0,
                                     "amrex::FFT::nextFastLen: target must be positive");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(3 <= nfactors && 6 >= nfactors,
                                     "amrex::FFT::nextFastLen: nfactors must be between 3 and 6");

    int constexpr factors[] = {5, 7, 11, 13, 17}; // The extra '17' is to make the buggy GCC -Warray-bounds quiet.

    Long const max_len = std::numeric_limits<int>::max();
    Long best = max_len + Long(1);

    // Factors 2 and 3 are handled directly in the base case.
    detail::next_fast_len_doit(target, Long(1), factors, nfactors-2, 0, best);

    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(best <= max_len,
                                     "amrex::FFT::nextFastLen: result exceeds int range");
    return static_cast<int>(best);
}

#ifdef AMREX_USE_HIP
/// \cond DOXYGEN_IGNORE
namespace detail { void hip_execute (rocfft_plan plan, void **in, void **out); }
/// \endcond
#endif

#ifdef AMREX_USE_SYCL
/// \cond DOXYGEN_IGNORE
namespace detail
{
inline void assert_no_external_stream ()
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        !amrex::Gpu::Device::usingExternalStream(),
        "SYCL FFT does not support external GPU streams.");
}

template <typename T, Direction direction, typename P, typename TI, typename TO>
void sycl_execute (P* plan, TI* in, TO* out)
{
    assert_no_external_stream();
#ifndef AMREX_USE_MKL_DFTI_2024
    std::int64_t workspaceSize = 0;
#else
    std::size_t workspaceSize = 0;
#endif
    plan->get_value(oneapi::mkl::dft::config_param::WORKSPACE_BYTES,
                    &workspaceSize);
    auto* buffer = (T*)amrex::The_Arena()->alloc(workspaceSize);
    plan->set_workspace(buffer);
    sycl::event r;
    if (std::is_same_v<TI,TO>) {
        amrex::ignore_unused(in);
        if constexpr (direction == Direction::forward) {
            r = oneapi::mkl::dft::compute_forward(*plan, out);
        } else {
            r = oneapi::mkl::dft::compute_backward(*plan, out);
        }
    } else {
        if constexpr (direction == Direction::forward) {
            r = oneapi::mkl::dft::compute_forward(*plan, in, out);
        } else {
            r = oneapi::mkl::dft::compute_backward(*plan, in, out);
        }
    }
    if (amrex::Gpu::inNoSyncRegion()) {
        amrex::Gpu::freeAsync(amrex::The_Arena(), buffer);
    } else {
        r.wait();
        amrex::The_Arena()->free(buffer);
    }
}
}
/// \endcond
#endif

template <typename T>
struct Plan
{
#if defined(AMREX_USE_CUDA)
    using VendorPlan = cufftHandle;
    using VendorComplex = std::conditional_t<std::is_same_v<float,T>,
                                             cuComplex, cuDoubleComplex>;
#elif defined(AMREX_USE_HIP)
    using VendorPlan = rocfft_plan;
    using VendorComplex = std::conditional_t<std::is_same_v<float,T>,
                                             float2, double2>;
#elif defined(AMREX_USE_SYCL)
    using mkl_desc_r = oneapi::mkl::dft::descriptor<std::is_same_v<float,T>
                                     ? oneapi::mkl::dft::precision::SINGLE
                                     : oneapi::mkl::dft::precision::DOUBLE,
                                     oneapi::mkl::dft::domain::REAL>;
    using mkl_desc_c = oneapi::mkl::dft::descriptor<std::is_same_v<float,T>
                                     ? oneapi::mkl::dft::precision::SINGLE
                                     : oneapi::mkl::dft::precision::DOUBLE,
                                     oneapi::mkl::dft::domain::COMPLEX>;
    using VendorPlan = std::variant<mkl_desc_r*,mkl_desc_c*>;
    using VendorComplex = std::complex<T>;
#else
    using VendorPlan = std::conditional_t<std::is_same_v<float,T>,
                                          fftwf_plan, fftw_plan>;
    using VendorComplex = std::conditional_t<std::is_same_v<float,T>,
                                             fftwf_complex, fftw_complex>;
#endif

    int n = 0;
    int howmany = 0;
    Kind kind = Kind::none;
    bool r2r_data_is_complex = false;
    bool defined = false;
    bool defined2 = false;
    VendorPlan plan{};
    VendorPlan plan2{};
#if !defined(AMREX_USE_GPU)
    // FFTW with OpenMP threads: a sequence of passes, each with
    // single-threaded plans for blocks of the data. Empty if not used.
    Vector<Vector<VendorPlan>> omp_plans;
#endif
    void* pf = nullptr;
    void* pb = nullptr;

#ifdef AMREX_USE_GPU
    GpuComplex<T>* r2r_twiddle = nullptr; //!< (cos,sin) table of an R2R plan

    /**
     * \brief Register device pointers used by the forward/backward executions.
     *
     * \param p0 Forward buffer pointer.
     * \param p1 Backward buffer pointer.
     */
    void set_ptrs (void* p0, void* p1) {
        pf = p0;
        pb = p1;
    }
#endif

    /**
     * \brief Release any vendor FFT plan objects owned by this Plan.
     */
    void destroy ()
    {
#if !defined(AMREX_USE_GPU)
        if (!omp_plans.empty()) {
            for (auto& pass : omp_plans) {
                for (auto& p : pass) { destroy_vendor_plan(p); }
            }
            omp_plans.clear();
            defined = false;
            defined2 = false;
            return;
        }
#endif
        if (defined) {
            destroy_vendor_plan(plan);
            defined = false;
        }
#if defined(AMREX_USE_GPU)
        if (r2r_twiddle) {
            // Queued kernels may still use the table.
            Gpu::freeAsync(The_Arena(), r2r_twiddle);
            r2r_twiddle = nullptr;
        }
#else
        if (defined2) {
            destroy_vendor_plan(plan2);
            defined2 = false;
        }
#endif
    }

    /**
     * \brief Initialize a 1-D or 2-D real-to-complex plan over the supplied Box.
     *
     * \param box              Real-space domain
     * \param pr               Pointer to the real data buffer.
     * \param pc               Pointer to the complex data buffer.
     * \param is_2d_transform  True for 2d tranfrom.
     * \param ncomp            Number of real components packed into the buffer.
     */
    template <Direction D>
    void init_r2c (Box const& box, T* pr, VendorComplex* pc, bool is_2d_transform = false, int ncomp = 1)
    {
        static_assert(D == Direction::forward || D == Direction::backward);

        int rank = is_2d_transform ? 2 : 1;

        kind = (D == Direction::forward) ? Kind::r2c_f : Kind::r2c_b;
        defined = true;
        pf = (void*)pr;
        pb = (void*)pc;

        int len[2] = {};
        if (rank == 1) {
            len[0] = box.length(0);
            len[1] = box.length(0); // Not used except for HIP. Yes it's `(0)`.
        } else {
            len[0] = box.length(1); // Most FFT libraries assume row-major ordering
            len[1] = box.length(0); // except for rocfft
        }
        int nr = (rank == 1) ? len[0] : len[0]*len[1];
        n = nr;
        int nc = (rank == 1) ? (len[0]/2+1) : (len[1]/2+1)*len[0];
#if (AMREX_SPACEDIM == 1)
        howmany = 1;
#else
        howmany = (rank == 1) ? AMREX_D_TERM(1, *box.length(1), *box.length(2))
                              : AMREX_D_TERM(1, *1            , *box.length(2));
#endif
        howmany *= ncomp;

        amrex::ignore_unused(nc);

#if defined(AMREX_USE_CUDA)

        AMREX_CUFFT_SAFE_CALL(cufftCreate(&plan));
        AMREX_CUFFT_SAFE_CALL(cufftSetAutoAllocation(plan, 0));
        std::size_t work_size;
        if constexpr (D == Direction::forward) {
            cufftType fwd_type = std::is_same_v<float,T> ? CUFFT_R2C : CUFFT_D2Z;
            AMREX_CUFFT_SAFE_CALL
                (cufftMakePlanMany(plan, rank, len, nullptr, 1, nr, nullptr, 1, nc, fwd_type, howmany, &work_size));
        } else {
            cufftType bwd_type = std::is_same_v<float,T> ? CUFFT_C2R : CUFFT_Z2D;
            AMREX_CUFFT_SAFE_CALL
                (cufftMakePlanMany(plan, rank, len, nullptr, 1, nc, nullptr, 1, nr, bwd_type, howmany, &work_size));
        }

#elif defined(AMREX_USE_HIP)

        auto prec = std::is_same_v<float,T> ? rocfft_precision_single : rocfft_precision_double;
        // switch to column-major ordering
        std::size_t length[2] = {std::size_t(len[1]), std::size_t(len[0])};
        if constexpr (D == Direction::forward) {
            AMREX_ROCFFT_SAFE_CALL
                (rocfft_plan_create(&plan, rocfft_placement_notinplace,
                                    rocfft_transform_type_real_forward, prec, rank,
                                    length, howmany, nullptr));
        } else {
            AMREX_ROCFFT_SAFE_CALL
                (rocfft_plan_create(&plan, rocfft_placement_notinplace,
                                    rocfft_transform_type_real_inverse, prec, rank,
                                    length, howmany, nullptr));
        }

#elif defined(AMREX_USE_SYCL)

        mkl_desc_r* pp;
        if (rank == 1) {
            pp = new mkl_desc_r(len[0]);
        } else {
            pp = new mkl_desc_r({std::int64_t(len[0]), std::int64_t(len[1])});
        }
#ifndef AMREX_USE_MKL_DFTI_2024
        pp->set_value(oneapi::mkl::dft::config_param::PLACEMENT,
                      oneapi::mkl::dft::config_value::NOT_INPLACE);
#else
        pp->set_value(oneapi::mkl::dft::config_param::PLACEMENT, DFTI_NOT_INPLACE);
#endif
        pp->set_value(oneapi::mkl::dft::config_param::NUMBER_OF_TRANSFORMS, howmany);
        pp->set_value(oneapi::mkl::dft::config_param::FWD_DISTANCE, nr);
        pp->set_value(oneapi::mkl::dft::config_param::BWD_DISTANCE, nc);
        std::vector<std::int64_t> strides;
        strides.push_back(0);
        if (rank == 2) { strides.push_back(len[1]); }
        strides.push_back(1);
#ifndef AMREX_USE_MKL_DFTI_2024
        pp->set_value(oneapi::mkl::dft::config_param::FWD_STRIDES, strides);
        // Do not set BWD_STRIDES
#else
        pp->set_value(oneapi::mkl::dft::config_param::FWD_STRIDES, strides.data());
        // Do not set BWD_STRIDES
#endif
        pp->set_value(oneapi::mkl::dft::config_param::WORKSPACE,
                      oneapi::mkl::dft::config_value::WORKSPACE_EXTERNAL);
        detail::assert_no_external_stream();
        pp->commit(amrex::Gpu::Device::streamQueue());
        plan = pp;

#else /* FFTW */

        if (use_fftw_omp(rank, len, howmany) &&
            init_fftw_omp<D>(rank, len, howmany, pr, pc, FFTW_ESTIMATE | FFTW_DESTROY_INPUT)) {
            return;
        }

        if constexpr (std::is_same_v<float,T>) {
            if constexpr (D == Direction::forward) {
                plan = fftwf_plan_many_dft_r2c
                    (rank, len, howmany, pr, nullptr, 1, nr, pc, nullptr, 1, nc,
                     FFTW_ESTIMATE | FFTW_DESTROY_INPUT);
            } else {
                plan = fftwf_plan_many_dft_c2r
                    (rank, len, howmany, pc, nullptr, 1, nc, pr, nullptr, 1, nr,
                     FFTW_ESTIMATE | FFTW_DESTROY_INPUT);
            }
        } else {
            if constexpr (D == Direction::forward) {
                plan = fftw_plan_many_dft_r2c
                    (rank, len, howmany, pr, nullptr, 1, nr, pc, nullptr, 1, nc,
                     FFTW_ESTIMATE | FFTW_DESTROY_INPUT);
            } else {
                plan = fftw_plan_many_dft_c2r
                    (rank, len, howmany, pc, nullptr, 1, nc, pr, nullptr, 1, nr,
                     FFTW_ESTIMATE | FFTW_DESTROY_INPUT);
            }
        }
#endif
    }

    /**
     * \brief Initialize an M-dimensional batched real-to-complex plan.
     *
     * \param fft_size Logical FFT extent per dimension.
     * \param pbf      Forward (real) buffer pointer.
     * \param pbb      Backward (complex) buffer pointer.
     * \param cache    Whether to cache vendor plans (GPU backends only).
     * \param ncomp    Number of transforms sharing the same plan.
     */
    template <Direction D, int M>
    void init_r2c (IntVectND<M> const& fft_size, void* pbf, void* pbb, bool cache, int ncomp = 1);

    /**
     * \brief Initialize a complex-to-complex plan across 1/2/3 dimensions.
     *
     * The batch size equals the number of components \p ncomp multiplied by
     * the cell counts along directions that are not transformed. For example,
     * in a 3-D build with \p ndims = 1 we perform an x-line transform batched
     * over every y–z cell, so the batch count becomes
     * `ncomp * box.length(1) * box.length(2)`. Likewise, a 2-D transform in a
     * 3-D build batches along the remaining z slices.
     *
     * \param box   Box describing the logical FFT extents.
     * \param p     Pointer to the in-place complex buffer.
     * \param ncomp Number of independent components per cell.
     * \param ndims Dimensionality of the transform (1, 2, or 3).
     */
    template <Direction D>
    void init_c2c (Box const& box, VendorComplex* p, int ncomp = 1, int ndims = 1)
    {
        static_assert(D == Direction::forward || D == Direction::backward);

        kind = (D == Direction::forward) ? Kind::c2c_f : Kind::c2c_b;
        defined = true;
        pf = (void*)p;
        pb = (void*)p;

        int len[3] = {};

        if (ndims == 1) {
            n = box.length(0);
            howmany = AMREX_D_TERM(1, *box.length(1), *box.length(2));
            howmany *= ncomp;
            len[0] = box.length(0);
        }
#if (AMREX_SPACEDIM >= 2)
        else if (ndims == 2) {
            n = box.length(0) * box.length(1);
#if (AMREX_SPACEDIM == 2)
            howmany = ncomp;
#else
            howmany = box.length(2) * ncomp;
#endif
            len[0] = box.length(1);
            len[1] = box.length(0);
        }
#if (AMREX_SPACEDIM == 3)
        else if (ndims == 3) {
            n = box.length(0) * box.length(1) * box.length(2);
            howmany = ncomp;
            len[0] = box.length(2);
            len[1] = box.length(1);
            len[2] = box.length(0);
        }
#endif
#endif

#if defined(AMREX_USE_CUDA)
        AMREX_CUFFT_SAFE_CALL(cufftCreate(&plan));
        AMREX_CUFFT_SAFE_CALL(cufftSetAutoAllocation(plan, 0));

        cufftType t = std::is_same_v<float,T> ? CUFFT_C2C : CUFFT_Z2Z;
        std::size_t work_size;
        AMREX_CUFFT_SAFE_CALL
            (cufftMakePlanMany(plan, ndims, len, nullptr, 1, n, nullptr, 1, n, t, howmany, &work_size));

#elif defined(AMREX_USE_HIP)

        auto prec = std::is_same_v<float,T> ? rocfft_precision_single
                                            : rocfft_precision_double;
        auto dir= (D == Direction::forward) ? rocfft_transform_type_complex_forward
                                            : rocfft_transform_type_complex_inverse;
        std::size_t length[3];
        if (ndims == 1) {
            length[0] = len[0];
        } else if (ndims == 2) {
            length[0] = len[1];
            length[1] = len[0];
        } else {
            length[0] = len[2];
            length[1] = len[1];
            length[2] = len[0];
        }
        AMREX_ROCFFT_SAFE_CALL
            (rocfft_plan_create(&plan, rocfft_placement_inplace, dir, prec, ndims,
                                length, howmany, nullptr));

#elif defined(AMREX_USE_SYCL)

        mkl_desc_c* pp;
        if (ndims == 1) {
            pp = new mkl_desc_c(n);
        } else if (ndims == 2) {
            pp = new mkl_desc_c({std::int64_t(len[0]), std::int64_t(len[1])});
        } else {
            pp = new mkl_desc_c({std::int64_t(len[0]), std::int64_t(len[1]), std::int64_t(len[2])});
        }
#ifndef AMREX_USE_MKL_DFTI_2024
        pp->set_value(oneapi::mkl::dft::config_param::PLACEMENT,
                      oneapi::mkl::dft::config_value::INPLACE);
#else
        pp->set_value(oneapi::mkl::dft::config_param::PLACEMENT, DFTI_INPLACE);
#endif
        pp->set_value(oneapi::mkl::dft::config_param::NUMBER_OF_TRANSFORMS, howmany);
        pp->set_value(oneapi::mkl::dft::config_param::FWD_DISTANCE, n);
        pp->set_value(oneapi::mkl::dft::config_param::BWD_DISTANCE, n);
        std::vector<std::int64_t> strides(ndims+1);
        strides[0] = 0;
        strides[ndims] = 1;
        for (int i = ndims-1; i >= 1; --i) {
            strides[i] = strides[i+1] * len[i];
        }
#ifndef AMREX_USE_MKL_DFTI_2024
        pp->set_value(oneapi::mkl::dft::config_param::FWD_STRIDES, strides);
        pp->set_value(oneapi::mkl::dft::config_param::BWD_STRIDES, strides);
#else
        pp->set_value(oneapi::mkl::dft::config_param::FWD_STRIDES, strides.data());
        pp->set_value(oneapi::mkl::dft::config_param::BWD_STRIDES, strides.data());
#endif
        pp->set_value(oneapi::mkl::dft::config_param::WORKSPACE,
                      oneapi::mkl::dft::config_value::WORKSPACE_EXTERNAL);
        detail::assert_no_external_stream();
        pp->commit(amrex::Gpu::Device::streamQueue());
        plan = pp;

#else /* FFTW */

        if (use_fftw_omp(ndims, len, howmany) &&
            init_fftw_omp<D>(ndims, len, howmany, nullptr, p, FFTW_ESTIMATE)) {
            return;
        }

        if constexpr (std::is_same_v<float,T>) {
            if constexpr (D == Direction::forward) {
                plan = fftwf_plan_many_dft
                    (ndims, len, howmany, p, nullptr, 1, n, p, nullptr, 1, n, -1,
                     FFTW_ESTIMATE);
            } else {
                plan = fftwf_plan_many_dft
                    (ndims, len, howmany, p, nullptr, 1, n, p, nullptr, 1, n, +1,
                     FFTW_ESTIMATE);
            }
        } else {
            if constexpr (D == Direction::forward) {
                plan = fftw_plan_many_dft
                    (ndims, len, howmany, p, nullptr, 1, n, p, nullptr, 1, n, -1,
                     FFTW_ESTIMATE);
            } else {
                plan = fftw_plan_many_dft
                    (ndims, len, howmany, p, nullptr, 1, n, p, nullptr, 1, n, +1,
                     FFTW_ESTIMATE);
            }
        }
#endif
    }

#ifndef AMREX_USE_GPU
    template <Direction D>
    fftw_r2r_kind get_fftw_kind (std::pair<Boundary,Boundary> const& bc)
    {
        if (bc.first == Boundary::even && bc.second == Boundary::even)
        {
            return (D == Direction::forward) ? FFTW_REDFT10 : FFTW_REDFT01;
        }
        else if (bc.first == Boundary::even && bc.second == Boundary::odd)
        {
            return FFTW_REDFT11;
        }
        else if (bc.first == Boundary::odd && bc.second == Boundary::even)
        {
            return FFTW_RODFT11;
        }
        else if (bc.first == Boundary::odd && bc.second == Boundary::odd)
        {
            return (D == Direction::forward) ? FFTW_RODFT10 : FFTW_RODFT01;
        }
        else if (bc.first == Boundary::even_node && bc.second == Boundary::even_node)
        {
            return FFTW_REDFT00;
        }
        else if (bc.first == Boundary::even_node && bc.second == Boundary::odd_node)
        {
            return (D == Direction::forward) ? FFTW_REDFT01 : FFTW_REDFT10;
        }
        else if (bc.first == Boundary::odd_node && bc.second == Boundary::even_node)
        {
            return (D == Direction::forward) ? FFTW_RODFT01 : FFTW_RODFT10;
        }
        else if (bc.first == Boundary::odd_node && bc.second == Boundary::odd_node)
        {
            return FFTW_RODFT00;
        }
        else {
            amrex::Abort("FFT: unsupported BC");
            return fftw_r2r_kind{};
        }

    }
#endif

    /**
     * \brief Map boundary conditions to the Plan Kind for real-to-real transforms.
     *
     * \param bc Pair denoting (low, high) boundary type.
     * \return Corresponding Kind enum (sine/cosine variants).
     */
    template <Direction D>
    Kind get_r2r_kind (std::pair<Boundary,Boundary> const& bc)
    {
        if (bc.first == Boundary::even && bc.second == Boundary::even)
        {
            return (D == Direction::forward) ? Kind::r2r_ee_f : Kind::r2r_ee_b;
        }
        else if (bc.first == Boundary::even && bc.second == Boundary::odd)
        {
            return Kind::r2r_eo;
        }
        else if (bc.first == Boundary::odd && bc.second == Boundary::even)
        {
            return Kind::r2r_oe;
        }
        else if (bc.first == Boundary::odd && bc.second == Boundary::odd)
        {
            return (D == Direction::forward) ? Kind::r2r_oo_f : Kind::r2r_oo_b;
        }
        else if (bc.first == Boundary::even_node && bc.second == Boundary::even_node)
        {
            return Kind::r2r_ee_node;
        }
        // The DCT-III and DST-III are the forward transforms of these.
        else if (bc.first == Boundary::even_node && bc.second == Boundary::odd_node)
        {
            return (D == Direction::forward) ? Kind::r2r_ee_b : Kind::r2r_ee_f;
        }
        else if (bc.first == Boundary::odd_node && bc.second == Boundary::even_node)
        {
            return (D == Direction::forward) ? Kind::r2r_oo_b : Kind::r2r_oo_f;
        }
        else if (bc.first == Boundary::odd_node && bc.second == Boundary::odd_node)
        {
            return Kind::r2r_oo_node;
        }
        else {
            amrex::Abort("FFT: unsupported BC");
            return Kind::none;
        }

    }

    /**
     * \brief Initialize a real-to-real (cosine/sine) plan that operates on real buffers.
     *
     * \param box              Box describing the transform size.
     * \param p                Pointer to the real input/output buffer.
     * \param bc               Boundary-condition pair.
     * \param howmany_initval  Number of transforms batched together.
     */
    template <Direction D>
    void init_r2r (Box const& box, T* p, std::pair<Boundary,Boundary> const& bc,
                   int howmany_initval = 1)
    {
        static_assert(D == Direction::forward || D == Direction::backward);

        kind = get_r2r_kind<D>(bc);
        defined = true;
        pf = (void*)p;
        pb = (void*)p;

        n = box.length(0);
        howmany = AMREX_D_TERM(howmany_initval, *box.length(1), *box.length(2));

        if (kind == Kind::r2r_ee_node) {
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
                n >= 2, "FFT: Boundary::even_node requires at least 2 points");
        }

#if defined(AMREX_USE_GPU)
        // Type I, with N = n-1 for DCT and n+1 for DST:
        //   even N = 2*M: 1-level split-radix into 3 C2Cs of size M per pair
        //                 of lines (2 for even modes, 1 for type III odd modes).
        //   odd  N:       1 C2C of size N per line.
        // Type IV with even n: C2C of size n/2 for every line.
        // Otherwise: C2C of size n, with two lines as its real and imaginary parts.
        bool is_type1 = (kind == Kind::r2r_ee_node) || (kind == Kind::r2r_oo_node);
        bool is_type1_evenN = is_type1 && (n%2 == 1);
        int N = type1_N();
        bool is_type4 = (kind == Kind::r2r_eo) || (kind == Kind::r2r_oe);
        bool is_half = is_type4 && (n%2 == 0);
        // Odd-n type IV index arithmetic in pack/unpack reaches 8n in int.
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE
            ((!is_type4) || is_half || (n <= std::numeric_limits<int>::max()/8),
             "FFT: GPU DCT-IV/DST-IV of odd length requires length <= 268435455");
        int npairs = (howmany+1)/2;
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE
            ((!is_type1_evenN) || (npairs <= std::numeric_limits<int>::max()/3),
             "FFT: GPU DCT-I/DST-I batch count exceeds int range");
        bool is_bwd = (kind == Kind::r2r_ee_b) || (kind == Kind::r2r_oo_b);
        int nex  = is_type1 ? (is_type1_evenN ? N/2 : N)
                 : is_half  ? n/2 : n;
        int nfft = is_type1 ? (is_type1_evenN ? 3*npairs : howmany)
                 : is_half  ? howmany : npairs;

#if defined (AMREX_USE_CUDA)

        amrex::ignore_unused(is_bwd);
        AMREX_CUFFT_SAFE_CALL(cufftCreate(&plan));
        AMREX_CUFFT_SAFE_CALL(cufftSetAutoAllocation(plan, 0));
        std::size_t work_size;
        cufftType t = std::is_same_v<float,T> ? CUFFT_C2C : CUFFT_Z2Z;
        AMREX_CUFFT_SAFE_CALL
            (cufftMakePlanMany(plan, 1, &nex, nullptr, 1, nex, nullptr, 1, nex, t, nfft, &work_size));

#elif defined(AMREX_USE_HIP)

        auto prec = std::is_same_v<float,T> ? rocfft_precision_single : rocfft_precision_double;
        auto ttype = is_bwd ? rocfft_transform_type_complex_inverse
                            : rocfft_transform_type_complex_forward;
        const std::size_t length = nex;
        AMREX_ROCFFT_SAFE_CALL
            (rocfft_plan_create(&plan, rocfft_placement_inplace, ttype, prec, 1,
                                &length, nfft, nullptr));

#elif defined(AMREX_USE_SYCL)

        amrex::ignore_unused(is_bwd);
        auto* pp = new mkl_desc_c(nex);
#ifndef AMREX_USE_MKL_DFTI_2024
        pp->set_value(oneapi::mkl::dft::config_param::PLACEMENT,
                      oneapi::mkl::dft::config_value::INPLACE);
#else
        pp->set_value(oneapi::mkl::dft::config_param::PLACEMENT, DFTI_INPLACE);
#endif
        pp->set_value(oneapi::mkl::dft::config_param::NUMBER_OF_TRANSFORMS, nfft);
        pp->set_value(oneapi::mkl::dft::config_param::FWD_DISTANCE, nex);
        pp->set_value(oneapi::mkl::dft::config_param::BWD_DISTANCE, nex);
        std::vector<std::int64_t> strides = {0,1};
#ifndef AMREX_USE_MKL_DFTI_2024
        pp->set_value(oneapi::mkl::dft::config_param::FWD_STRIDES, strides);
        pp->set_value(oneapi::mkl::dft::config_param::BWD_STRIDES, strides);
#else
        pp->set_value(oneapi::mkl::dft::config_param::FWD_STRIDES, strides.data());
        pp->set_value(oneapi::mkl::dft::config_param::BWD_STRIDES, strides.data());
#endif
        pp->set_value(oneapi::mkl::dft::config_param::WORKSPACE,
                      oneapi::mkl::dft::config_value::WORKSPACE_EXTERNAL);
        detail::assert_no_external_stream();
        pp->commit(amrex::Gpu::Device::streamQueue());
        plan = pp;

#endif

        // Table of (cos,sin). Types II and III: angles pi*k/(2n). Type IV
        // with even n: pi*i/n followed by pi*(k+1/4)/n. Type I with even
        // N: pi*k/N for k = 0..N/2-1 (angles pi*k/(2M) with M = N/2).
        // None for odd-n type IV or odd-N type I.
        bool need_twiddle = is_type1 ? is_type1_evenN : (!is_type4 || is_half);
        if (need_twiddle) {
            int ntw = is_type1_evenN ? N/2 : (is_half ? n : n/2+1);
            int norig = n;
            r2r_twiddle = (GpuComplex<T>*) The_Arena()->alloc(sizeof(GpuComplex<T>)*ntw);
            auto* ptw = r2r_twiddle;
            ParallelFor(ntw, [=] AMREX_GPU_DEVICE (int i)
            {
                T x;
                if (is_type1_evenN) {
                    x = T(i)/T(N);
                } else if (!is_half) {
                    x = T(i)/T(2*norig);
                } else if (i < norig/2) {
                    x = T(i)/T(norig);
                } else {
                    x = (T(i-norig/2)+T(0.25))/T(norig);
                }
                auto [sn, cs] = Math::sincospi(x);
                ptw[i] = GpuComplex<T>(cs, sn);
            });
        }

#else /* FFTW */
        auto fftw_kind = get_fftw_kind<D>(bc);
        if (use_fftw_omp(1, &n, howmany) && init_r2r_fftw_omp(fftw_kind, p, 1)) {
            return;
        }
        if constexpr (std::is_same_v<float,T>) {
            plan = fftwf_plan_many_r2r
                (1, &n, howmany, p, nullptr, 1, n, p, nullptr, 1, n, &fftw_kind,
                 FFTW_ESTIMATE);
        } else {
            plan = fftw_plan_many_r2r
                (1, &n, howmany, p, nullptr, 1, n, p, nullptr, 1, n, &fftw_kind,
                 FFTW_ESTIMATE);
        }
#endif
    }

    /**
     * \brief Initialize a real-to-real plan that reads/writes complex storage.
     *
     * \param box  1-D Box describing the transform size.
     * \param pc   Pointer to the complex buffer (two real components interleaved).
     * \param bc   Boundary-condition pair.
     */
    template <Direction D>
    void init_r2r (Box const& box, VendorComplex* pc,
                   std::pair<Boundary,Boundary> const& bc)
    {
        static_assert(D == Direction::forward || D == Direction::backward);

        auto* p = (T*)pc;

#if defined(AMREX_USE_GPU)

        init_r2r<D>(box, p, bc, 2);
        r2r_data_is_complex = true;

#else

        kind = get_r2r_kind<D>(bc);
        defined = true;
        pf = (void*)p;
        pb = (void*)p;

        n = box.length(0);
        howmany = AMREX_D_TERM(1, *box.length(1), *box.length(2));

        if (kind == Kind::r2r_ee_node) {
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
                n >= 2, "FFT: Boundary::even_node requires at least 2 points");
        }

        defined2 = true;
        auto fftw_kind = get_fftw_kind<D>(bc);
        if (use_fftw_omp(1, &n, howmany) && init_r2r_fftw_omp(fftw_kind, p, 2)) {
            return;
        }
        if constexpr (std::is_same_v<float,T>) {
            plan = fftwf_plan_many_r2r
                (1, &n, howmany, p, nullptr, 2, n*2, p, nullptr, 2, n*2, &fftw_kind,
                 FFTW_ESTIMATE);
            plan2 = fftwf_plan_many_r2r
                (1, &n, howmany, p+1, nullptr, 2, n*2, p+1, nullptr, 2, n*2, &fftw_kind,
                 FFTW_ESTIMATE);
        } else {
            plan = fftw_plan_many_r2r
                (1, &n, howmany, p, nullptr, 2, n*2, p, nullptr, 2, n*2, &fftw_kind,
                 FFTW_ESTIMATE);
            plan2 = fftw_plan_many_r2r
                (1, &n, howmany, p+1, nullptr, 2, n*2, p+1, nullptr, 2, n*2, &fftw_kind,
                 FFTW_ESTIMATE);
        }
#endif
    }

    /**
     * \brief Execute the previously initialized real-to-complex plan.
     *
     * The direction is determined by the template parameter.
     */
    template <Direction D>
    void compute_r2c ()
    {
        static_assert(D == Direction::forward || D == Direction::backward);
        if (!defined) { return; }

        using TI = std::conditional_t<(D == Direction::forward), T, VendorComplex>;
        using TO = std::conditional_t<(D == Direction::backward), T, VendorComplex>;
        auto* pi = (TI*)((D == Direction::forward) ? pf : pb);
        auto* po = (TO*)((D == Direction::forward) ? pb : pf);

#if defined(AMREX_USE_CUDA)
        AMREX_CUFFT_SAFE_CALL(cufftSetStream(plan, Gpu::gpuStream()));

        std::size_t work_size = 0;
        AMREX_CUFFT_SAFE_CALL(cufftGetSize(plan, &work_size));

        auto* work_area = The_Arena()->alloc(work_size);
        AMREX_CUFFT_SAFE_CALL(cufftSetWorkArea(plan, work_area));

        if constexpr (D == Direction::forward) {
            if constexpr (std::is_same_v<float,T>) {
                AMREX_CUFFT_SAFE_CALL(cufftExecR2C(plan, pi, po));
            } else {
                AMREX_CUFFT_SAFE_CALL(cufftExecD2Z(plan, pi, po));
            }
        } else {
            if constexpr (std::is_same_v<float,T>) {
                AMREX_CUFFT_SAFE_CALL(cufftExecC2R(plan, pi, po));
            } else {
                AMREX_CUFFT_SAFE_CALL(cufftExecZ2D(plan, pi, po));
            }
        }
        if (Gpu::inNoSyncRegion()) {
            // Held until the caller synchronizes the stream.
            Gpu::freeAsync(The_Arena(), work_area);
        } else {
            Gpu::streamSynchronize();
            The_Arena()->free(work_area);
        }
#elif defined(AMREX_USE_HIP)
        detail::hip_execute(plan, (void**)&pi, (void**)&po);
#elif defined(AMREX_USE_SYCL)
        detail::sycl_execute<T,D>(std::get<0>(plan), pi, po);
#else
        amrex::ignore_unused(pi,po);
        execute_fftw();
#endif
    }

    /**
     * \brief Execute the complex-to-complex plan in place.
     */
    template <Direction D>
    void compute_c2c ()
    {
        static_assert(D == Direction::forward || D == Direction::backward);
        if (!defined) { return; }

        auto* p = (VendorComplex*)pf;

#if defined(AMREX_USE_CUDA)
        AMREX_CUFFT_SAFE_CALL(cufftSetStream(plan, Gpu::gpuStream()));

        std::size_t work_size = 0;
        AMREX_CUFFT_SAFE_CALL(cufftGetSize(plan, &work_size));

        auto* work_area = The_Arena()->alloc(work_size);
        AMREX_CUFFT_SAFE_CALL(cufftSetWorkArea(plan, work_area));

        auto dir = (D == Direction::forward) ? CUFFT_FORWARD : CUFFT_INVERSE;
        if constexpr (std::is_same_v<float,T>) {
            AMREX_CUFFT_SAFE_CALL(cufftExecC2C(plan, p, p, dir));
        } else {
            AMREX_CUFFT_SAFE_CALL(cufftExecZ2Z(plan, p, p, dir));
        }
        if (Gpu::inNoSyncRegion()) {
            // Held until the caller synchronizes the stream.
            Gpu::freeAsync(The_Arena(), work_area);
        } else {
            Gpu::streamSynchronize();
            The_Arena()->free(work_area);
        }
#elif defined(AMREX_USE_HIP)
        detail::hip_execute(plan, (void**)&p, (void**)&p);
#elif defined(AMREX_USE_SYCL)
        detail::sycl_execute<T,D>(std::get<1>(plan), p, p);
#else
        amrex::ignore_unused(p);
        execute_fftw();
#endif
    }

#ifdef AMREX_USE_GPU
    //! Half the period of the symmetric extension: n-1 for DCT-I, n+1 for DST-I.
    [[nodiscard]] int type1_N () const { return (kind == Kind::r2r_oo_node) ? n+1 : n-1; }

    /**
     * \brief Allocate GPU scratch space for the FFT behind an R2R transform.
     *
     * \return Device pointer owned by The_Arena().
     */
    [[nodiscard]] void* alloc_scratch_space () const
    {
        // See init_r2r:
        // - type I: 3*(N/2) per pair for even N, N per line for odd N
        // - type IV with even n: n/2 per line
        // - otherwise: n per pair of lines
        AMREX_ALWAYS_ASSERT(kind == Kind::r2r_oo_f || kind == Kind::r2r_ee_f ||
                            kind == Kind::r2r_oo_b || kind == Kind::r2r_ee_b ||
                            kind == Kind::r2r_oe   || kind == Kind::r2r_eo   ||
                            kind == Kind::r2r_ee_node || kind == Kind::r2r_oo_node);
        Long nelems;
        if (kind == Kind::r2r_ee_node || kind == Kind::r2r_oo_node) {
            int N = type1_N();
            nelems = (N%2 == 0) ? Long(3)*(N/2)*((howmany+1)/2) : Long(N)*howmany;
        } else if ((kind == Kind::r2r_oe || kind == Kind::r2r_eo) && (n%2 == 0)) {
            nelems = Long(n/2)*howmany;
        } else {
            nelems = Long(n)*((howmany+1)/2);
        }
        return The_Arena()->alloc(sizeof(GpuComplex<T>)*nelems);
    }

    /**
     * \brief Fill the scratch buffer with the FFT input of an R2R transform.
     *
     * \param pbuf Destination buffer (scratch).
     * \param psrc Source real data.
     */
    void pack_r2r_buffer (void* pbuf, T const* psrc) const
    {
        auto* pc = (GpuComplex<T>*) pbuf;
        // Line L of the data starts at psrc + (L>>cs)*(n<<cs) + (L&cs) and
        // has stride 1<<cs. With complex data, the real and imaginary parts
        // are separate lines. Except for type IV with even n, lines 2q and
        // 2q+1 are the real and imaginary parts of FFT q; a missing last
        // line is zero.
        int cs = r2r_data_is_complex ? 1 : 0;
        int norig = n;
        int nlines = howmany;
        Long npairs = (howmany+1)/2;
        Long l1 = r2r_data_is_complex ? 1 : n; // from line 2q to line 2q+1
        auto const* ptw = r2r_twiddle; // (cos,sin), see init_r2r
        if (kind == Kind::r2r_oo_f || kind == Kind::r2r_ee_f) {
            // v_i = x_{2i}, v_{n-1-i} = s * x_{2i+1}, with s = -1 for DST
            T sign = (kind == Kind::r2r_oo_f) ? T(-1) : T(1);
            ParallelForOMP(npairs*norig, [=] AMREX_GPU_DEVICE (Long ielem)
            {
                auto q = ielem / Long(norig);
                auto i = int(ielem - q*norig);
                auto const* p0 = psrc + ((2*q)>>cs)*(Long(norig)<<cs);
                int m = 2*i;
                T sg = T(1);
                if (m >= norig) {
                    m = 2*(norig-i)-1;
                    sg = sign;
                }
                T v0 = sg * p0[m<<cs];
                T v1 = (2*q+1 < nlines) ? sg * p0[l1+(m<<cs)] : T(0);
                pc[ielem] = GpuComplex<T>(v0, v1);
            });
        } else if (kind == Kind::r2r_oo_b || kind == Kind::r2r_ee_b) {
            // V_k = exp(i*pi*k/(2n)) * (a - i*b), with (a,b) = (x_k, x_{n-k})
            // for DCT and (x_{n-1-k}, x_{k-1}) for DST. b = 0 for k = 0.
            // V_{n-k} = conj(V_k). The FFT input is V(line 2q) + i*V(line 2q+1).
            bool is_dst = (kind == Kind::r2r_oo_b);
            int nc = n/2+1;
            ParallelForOMP(npairs*nc, [=] AMREX_GPU_DEVICE (Long ielem)
            {
                auto q = ielem / Long(nc);
                auto k = int(ielem - q*nc);
                auto const* p0 = psrc + ((2*q)>>cs)*(Long(norig)<<cs);
                bool has1 = (2*q+1 < nlines);
                T c = ptw[k].real();
                T s = ptw[k].imag();
                int ia = is_dst ? norig-1-k : k;
                int ib = is_dst ? k-1 : norig-k;
                T a0 = p0[ia<<cs];
                T a1 = has1 ? p0[l1+(ia<<cs)] : T(0);
                T b0 = T(0);
                T b1 = T(0);
                if (k > 0) {
                    b0 = p0[ib<<cs];
                    if (has1) {
                        b1 = p0[l1+(ib<<cs)];
                    }
                }
                T v0r = c*a0 + s*b0;
                T v0i = s*a0 - c*b0;
                T v1r = c*a1 + s*b1;
                T v1i = s*a1 - c*b1;
                pc[q*norig+k] = GpuComplex<T>(v0r - v1i, v0i + v1r);
                if ((k > 0) && (2*k < norig)) {
                    pc[q*norig+norig-k] = GpuComplex<T>(v0r + v1i, v1r - v0i);
                }
            });
        } else if ((kind == Kind::r2r_eo || kind == Kind::r2r_oe) && (n%2 == 0)) {
            // t_i = (a + i*b) * exp(-i*pi*i/n), with (a,b) = (x_{2i}, x_{n-1-2i})
            // for DCT and (x_{n-1-2i}, x_{2i}) for DST.
            bool is_dst = (kind == Kind::r2r_oe);
            int nh = n/2;
            ParallelForOMP(Long(nh)*howmany, [=] AMREX_GPU_DEVICE (Long ielem)
            {
                auto batch = ielem / Long(nh);
                auto i = int(ielem - batch*nh);
                auto const* pi = psrc + (batch>>cs)*(Long(norig)<<cs) + (batch&cs);
                T c = ptw[i].real();
                T s = ptw[i].imag();
                T a = pi[(2*i)<<cs];
                T b = pi[(norig-1-2*i)<<cs];
                if (is_dst) {
                    amrex::Swap(a,b);
                }
                pc[batch*nh+i] = GpuComplex<T>(a*c + b*s, b*c - a*s);
            });
        } else if (kind == Kind::r2r_eo || kind == Kind::r2r_oe) {
            // Odd n: a signed permutation turns the transform into a real
            // FFT of size n (done in pairs). Slot j takes x_m, where 2m+1 is a or 8n-a
            // (sign +) or 4n-a or a-4n (sign -), with a = 1 (mod 8) and
            // a = 8j (mod n). DST reads the input in reverse.
            bool is_dst = (kind == Kind::r2r_oe);
            ParallelForOMP(npairs*norig, [=] AMREX_GPU_DEVICE (Long ielem)
            {
                auto q = ielem / Long(norig);
                auto j = int(ielem - q*norig);
                auto const* p0 = psrc + ((2*q)>>cs)*(Long(norig)<<cs);
                int r = int((Long(8)*j) % norig);
                int a = r + norig * ((((1+7*r)%8) * (norig%8)) % 8);
                if (a > 4*norig) {
                    a = 8*norig - a;
                }
                T sign = T(1);
                if (a > 2*norig) {
                    a = 4*norig - a;
                    sign = T(-1);
                }
                int m = (a-1)/2;
                if (is_dst) {
                    m = norig-1-m;
                }
                T v0 = sign * p0[m<<cs];
                T v1 = (2*q+1 < nlines) ? sign * p0[l1+(m<<cs)] : T(0);
                pc[ielem] = GpuComplex<T>(v0, v1);
            });
        } else if ((kind == Kind::r2r_ee_node || kind == Kind::r2r_oo_node) && (n%2 == 1)) {
            // Even N = 2*M (see type1_N): 1-level split-radix into 3 forward
            // C2Cs of length M per pair of lines. For DST, x_j is the data at
            // j-1, with x_0 = x_N = 0. With s = 1 for DCT and -1 for DST:
            //   slot 0: e_j = x_{2j}   + s * x_{N-2j}   (even indices of even modes)
            //   slot 1: o_j = x_{2j+1} + s * x_{N-1-2j} (odd  indices of even modes)
            //   slot 2: forward-DFT DCT-III input d_j (odd modes)
            //     DCT: d_j = x_j - x_{N-j}
            //     DST: d_j = x_{M-j} + x_{M+j} (DST-III as a reversed DCT-III)
            bool is_dst = (kind == Kind::r2r_oo_node);
            int N = type1_N();
            int M = N/2;
            ParallelForOMP(npairs*M, [=] AMREX_GPU_DEVICE (Long ielem)
            {
                auto q = ielem / Long(M);
                auto j = int(ielem - q*M);
                auto const* p0 = psrc + ((2*q)>>cs)*(Long(norig)<<cs);
                bool has1 = (2*q+1 < nlines);
                Long base = 3*q*M;
                T sg = is_dst ? T(-1) : T(1);
                auto x = [=] (T const* p, int m) -> T
                {
                    if (is_dst) {
                        return (m == 0 || m == N) ? T(0) : p[Long(m-1)<<cs];
                    } else {
                        return p[Long(m)<<cs];
                    }
                };

                T e0 = x(p0,2*j) + sg*x(p0,N-2*j);
                T e1 = has1 ? (x(p0+l1,2*j) + sg*x(p0+l1,N-2*j)) : T(0);
                pc[base + j] = GpuComplex<T>(e0, e1);

                T o0 = x(p0,2*j+1) + sg*x(p0,N-1-2*j);
                T o1 = has1 ? (x(p0+l1,2*j+1) + sg*x(p0+l1,N-1-2*j)) : T(0);
                pc[base + M + j] = GpuComplex<T>(o0, o1);

                if (j <= M/2) {
                    T c = ptw[j].real();
                    T s = ptw[j].imag();
                    // a_j = d_j, b_j = d_{M-j}, b_0 = 0
                    int ja = is_dst ? M-j : j;
                    int jb = M-ja;
                    T a0 = x(p0,ja) - sg*x(p0,N-ja);
                    T a1 = has1 ? (x(p0+l1,ja) - sg*x(p0+l1,N-ja)) : T(0);
                    T b0 = T(0);
                    T b1 = T(0);
                    if (j > 0) {
                        b0 = x(p0,jb) - sg*x(p0,N-jb);
                        if (has1) {
                            b1 = x(p0+l1,jb) - sg*x(p0+l1,N-jb);
                        }
                    }
                    // W_j = exp(-i*pi*j/(2M)) * (a_j + i*b_j), W_{M-j} = conj(W_j)
                    T w0r = c*a0 + s*b0;
                    T w0i = c*b0 - s*a0;
                    T w1r = c*a1 + s*b1;
                    T w1i = c*b1 - s*a1;
                    pc[base + 2*M + j] = GpuComplex<T>(w0r - w1i, w0i + w1r);
                    if ((j > 0) && (2*j < M)) {
                        pc[base + 2*M + (M - j)] = GpuComplex<T>(w0r + w1i, w1r - w0i);
                    }
                }
            });
        } else if ((kind == Kind::r2r_ee_node || kind == Kind::r2r_oo_node)) {
            // Odd N: 1 C2C of length N per line. With x_j as above,
            // DCT: a_j = x_j + x_{N-j} and d_j = (-1)^j * (x_j - x_{N-j}) are
            //   real and even of period N, so DFT_N(a + i*d)_m = Y_{2m} + i*Y_{N-2m}.
            // DST: a_j = x_j - x_{N-j} and d_j = (-1)^j * (x_j + x_{N-j}) are
            //   real and odd of period N, so DFT_N(a + i*d)_m = -Y_{N-2m} - i*Y_{2m}.
            bool is_dst = (kind == Kind::r2r_oo_node);
            int N = type1_N();
            ParallelForOMP(Long(N)*howmany, [=] AMREX_GPU_DEVICE (Long ielem)
            {
                auto batch = ielem / Long(N);
                auto j = int(ielem - batch*N);
                auto const* pi = psrc + (batch>>cs)*(Long(norig)<<cs) + (batch&cs);
                T xj, xr;
                if (is_dst) {
                    xj = (j == 0) ? T(0) :  pi[Long(j-1)<<cs];
                    xr = (j == 0) ? T(0) : -pi[Long(N-j-1)<<cs];
                } else {
                    xj = pi[Long(j)<<cs];
                    xr = pi[Long(N-j)<<cs];
                }
                T sg = ((j & 1) == 0) ? T(1) : T(-1);
                pc[ielem] = GpuComplex<T>(xj + xr, sg * (xj - xr));
            });
        } else {
            amrex::Abort("FFT: pack_r2r_buffer: unsupported kind");
        }
    }

    /**
     * \brief Compute the R2R result from the FFT output in the scratch buffer.
     *
     * \param pdst Destination real buffer.
     * \param pbuf Scratch buffer holding the FFT output.
     */
    void unpack_r2r_buffer (T* pdst, void const* pbuf) const
    {
        auto const* psrc = (GpuComplex<T> const*) pbuf;
        int norig = n;
        // See pack_r2r_buffer for the layout of the data and the pairs.
        int cs = r2r_data_is_complex ? 1 : 0;
        int nlines = howmany;
        Long npairs = (howmany+1)/2;
        Long l1 = r2r_data_is_complex ? 1 : n;
        auto const* ptw = r2r_twiddle; // (cos,sin), see init_r2r

        if (kind == Kind::r2r_oo_f || kind == Kind::r2r_ee_f) {
            // With w = exp(-i*pi*k/(2n)), P = w*Z_k and Q = w*conj(Z_{n-k}):
            // C_k = Re(P+Q) and C_{n-k} = -Im(P+Q) for line 2q, C_k = Im(P-Q)
            // and C_{n-k} = Re(P-Q) for line 2q+1.
            // DCT: y_k = C_k. DST: y_k = C_{n-1-k}.
            bool is_dst = (kind == Kind::r2r_oo_f);
            int nc = n/2+1;
            ParallelForOMP(npairs*nc, [=] AMREX_GPU_DEVICE (Long ielem)
            {
                auto q = ielem / Long(nc);
                auto k = int(ielem - q*nc);
                auto* p0 = pdst + ((2*q)>>cs)*(Long(norig)<<cs);
                bool has1 = (2*q+1 < nlines);
                T c = ptw[k].real();
                T s = ptw[k].imag();
                auto const& zk = psrc[q*norig+k];
                auto const& zm = psrc[q*norig + ((k > 0) ? norig-k : 0)];
                T pr = c*zk.real() + s*zk.imag();
                T pi = c*zk.imag() - s*zk.real();
                T qr = c*zm.real() - s*zm.imag();
                T qi = -c*zm.imag() - s*zm.real();
                int ik = is_dst ? norig-1-k : k;
                p0[ik<<cs] = pr + qr;
                if (has1) {
                    p0[l1+(ik<<cs)] = pi - qi;
                }
                if ((k > 0) && (2*k < norig)) {
                    int im = is_dst ? k-1 : norig-k;
                    p0[im<<cs] = -(pi + qi);
                    if (has1) {
                        p0[l1+(im<<cs)] = pr - qr;
                    }
                }
            });
        } else if (kind == Kind::r2r_oo_b || kind == Kind::r2r_ee_b) {
            // y_{2i} = v_i, y_{2i+1} = s * v_{n-1-i}, with s = -1 for DST
            T sign = (kind == Kind::r2r_oo_b) ? T(-1) : T(1);
            ParallelForOMP(npairs*norig, [=] AMREX_GPU_DEVICE (Long ielem)
            {
                auto q = ielem / Long(norig);
                auto k = int(ielem - q*norig);
                auto* p0 = pdst + ((2*q)>>cs)*(Long(norig)<<cs);
                auto const& z = psrc[q*norig + ((k%2 == 0) ? k/2 : norig-1-k/2)];
                T sg = (k%2 == 0) ? T(1) : sign;
                p0[k<<cs] = sg * z.real();
                if (2*q+1 < nlines) {
                    p0[l1+(k<<cs)] = sg * z.imag();
                }
            });
        } else if ((kind == Kind::r2r_eo || kind == Kind::r2r_oe) && (n%2 == 0)) {
            // z = exp(-i*pi*(4k+1)/(4n)) * T_k gives y_{2k} = 2*Re(z) and
            // y_{n-1-2k} = s*2*Im(z), with s = -1 for DCT and 1 for DST.
            T sign = (kind == Kind::r2r_oe) ? T(1) : T(-1);
            int nh = n/2;
            ParallelForOMP(Long(nh)*howmany, [=] AMREX_GPU_DEVICE (Long ielem)
            {
                auto batch = ielem / Long(nh);
                auto k = int(ielem - batch*nh);
                auto* po = pdst + (batch>>cs)*(Long(norig)<<cs) + (batch&cs);
                T c = ptw[nh+k].real();
                T s = ptw[nh+k].imag();
                auto const& yk = psrc[batch*nh+k];
                po[(2*k)<<cs] = T(2) * (c * yk.real() + s * yk.imag());
                po[(norig-1-2*k)<<cs] = sign * T(2) * (c * yk.imag() - s * yk.real());
            });
        } else if (kind == Kind::r2r_eo || kind == Kind::r2r_oe) {
            // Odd n: y_k = +-sqrt(2) * (+-Re(V_s) +- Im(V_s)), where s is
            // b (mod n) and b = 1 (mod 8) is 2k+1 or 8n-(2k+1) (sign +) or
            // 4n+(2k+1) or 4n-(2k+1) (sign -). DST: times (-1)^k.
            // V = (Z_s + conj(Z_{n-s}))/2 for line 2q and
            // (Z_s - conj(Z_{n-s}))/(2i) for line 2q+1.
            bool is_dst = (kind == Kind::r2r_oe);
            // exp(i*pi*u/4) = (cr + i*ci)/sqrt(2) with u = n (mod 8)
            int u = n%8;
            T cr = (u == 1 || u == 7) ? T(1) : T(-1);
            T ci = (u == 1 || u == 3) ? T(1) : T(-1);
            T fac = std::sqrt(T(0.5));
            ParallelForOMP(npairs*norig, [=] AMREX_GPU_DEVICE (Long ielem)
            {
                auto q = ielem / Long(norig);
                auto k = int(ielem - q*norig);
                auto* p0 = pdst + ((2*q)>>cs)*(Long(norig)<<cs);
                int c = 2*k+1;
                int b = c;
                T sign = T(1);
                if (c%8 == 7) {
                    b = 8*norig - c;
                } else if (c%8 == 5) {
                    b = 4*norig + c;
                    sign = T(-1);
                } else if (c%8 == 3) {
                    b = 4*norig - c;
                    sign = T(-1);
                }
                if (is_dst && (k%2 == 1)) {
                    sign = -sign;
                }
                int s = b % norig;
                auto const& zs = psrc[q*norig+s];
                auto const& zm = psrc[q*norig + ((s > 0) ? norig-s : 0)];
                p0[k<<cs] = sign * fac * (cr*(zs.real()+zm.real()) + ci*(zs.imag()-zm.imag()));
                if (2*q+1 < nlines) {
                    p0[l1+(k<<cs)] = sign * fac * (cr*(zs.imag()+zm.imag()) + ci*(zm.real()-zs.real()));
                }
            });
        } else if (kind == Kind::r2r_oo_node && (n%2 == 1)) {
            // See the DCT below. For DST, y_{k-1} = Y_k, E and O are the FFTs
            // of odd sequences, and Y_{2r}, Y_{2(M-r)} = i*(+-E_r + w^r*O_r).
            int M = (n+1)/2;
            ParallelForOMP(npairs*M, [=] AMREX_GPU_DEVICE (Long ielem)
            {
                auto q = ielem / Long(M);
                auto r = int(ielem - q*M);
                auto* p0 = pdst + ((2*q)>>cs)*(Long(norig)<<cs);
                bool has1 = (2*q+1 < nlines);
                Long base = 3*q*M;

                // Odd output mode Y_{2r+1} from Slot 2 (DST-III)
                int idx = (r%2 == 0) ? r/2 : M - 1 - r/2;
                T sg = (r%2 == 0) ? T(1) : T(-1);
                auto const& z2 = psrc[base + 2*M + idx];
                Long io = Long(2*r) << cs;
                p0[io] = sg * z2.real();
                if (has1) {
                    p0[l1+io] = sg * z2.imag();
                }

                // Even output modes Y_{2r} and Y_{2(M-r)} from Slots 0 and 1
                if ((r > 0) && (r <= M/2)) {
                    auto const& zo = psrc[base + M + r];
                    Long ie1 = Long(2*r-1) << cs;
                    if (2*r < M) {
                        T c = ptw[2*r].real();
                        T s = ptw[2*r].imag();
                        auto const& ze = psrc[base + r];
                        T rr0 = s*zo.real() - c*zo.imag();
                        T rr1 = c*zo.real() + s*zo.imag();
                        Long ie2 = Long(2*(M-r)-1) << cs;
                        p0[ie1] = rr0 - ze.imag();
                        p0[ie2] = rr0 + ze.imag();
                        if (has1) {
                            p0[l1+ie1] = rr1 + ze.real();
                            p0[l1+ie2] = rr1 - ze.real();
                        }
                    } else {
                        // 2*r == M (even M): E_{M/2} = 0 identically
                        p0[ie1] = zo.real();
                        if (has1) {
                            p0[l1+ie1] = zo.imag();
                        }
                    }
                }
            });
        } else if (kind == Kind::r2r_ee_node && (n%2 == 1)) {
            int M = (n-1)/2;
            ParallelForOMP(npairs*M, [=] AMREX_GPU_DEVICE (Long ielem)
            {
                auto q = ielem / Long(M);
                auto r = int(ielem - q*M);
                auto* p0 = pdst + ((2*q)>>cs)*(Long(norig)<<cs);
                bool has1 = (2*q+1 < nlines);
                Long base = 3*q*M;

                // Odd output mode Y_{2r+1} from Slot 2 (DCT-III)
                int idx = (r%2 == 0) ? r/2 : M - 1 - r/2;
                auto const& z2 = psrc[base + 2*M + idx];
                Long io = Long(2*r+1) << cs;
                p0[io] = z2.real();
                if (has1) {
                    p0[l1+io] = z2.imag();
                }

                // Even output modes Y_{2r} and Y_{2(M-r)} from Slots 0 and 1
                if (r <= M/2) {
                    auto const& ze = psrc[base + r];
                    Long ie1 = Long(2*r) << cs;
                    if (2*r < M) {
                        T c = ptw[2*r].real();
                        T s = ptw[2*r].imag();
                        auto const& zo = psrc[base + M + r];
                        T rr0 = c*zo.real() + s*zo.imag();
                        T rr1 = c*zo.imag() - s*zo.real();
                        Long ie2 = Long(2*(M-r)) << cs;
                        p0[ie1] = ze.real() + rr0;
                        p0[ie2] = ze.real() - rr0;
                        if (has1) {
                            p0[l1+ie1] = ze.imag() + rr1;
                            p0[l1+ie2] = ze.imag() - rr1;
                        }
                    } else {
                        // 2*r == M (even M): O_{M/2} = 0 identically
                        p0[ie1] = ze.real();
                        if (has1) {
                            p0[l1+ie1] = ze.imag();
                        }
                    }
                }
            });
        } else if (kind == Kind::r2r_ee_node) {
            int N = n-1;
            int nh = n/2; // = (N+1)/2
            ParallelForOMP(Long(nh)*howmany, [=] AMREX_GPU_DEVICE (Long ielem)
            {
                auto batch = ielem / Long(nh);
                auto m = int(ielem - batch*nh);
                auto* po = pdst + (batch>>cs)*(Long(norig)<<cs) + (batch&cs);
                auto const& zm = psrc[batch*Long(N) + m];
                po[Long(2*m)<<cs] = zm.real();
                po[Long(N - 2*m)<<cs] = zm.imag();
            });
        } else if (kind == Kind::r2r_oo_node) {
            int N = n+1;
            int nh = n/2; // = (N-1)/2
            ParallelForOMP(Long(nh)*howmany, [=] AMREX_GPU_DEVICE (Long ielem)
            {
                auto batch = ielem / Long(nh);
                auto m = int(ielem - batch*nh) + 1;
                auto* po = pdst + (batch>>cs)*(Long(norig)<<cs) + (batch&cs);
                auto const& zm = psrc[batch*Long(N) + m];
                po[Long(2*m-1)<<cs] = -zm.imag();
                po[Long(N - 2*m - 1)<<cs] = -zm.real();
            });
        } else {
            amrex::Abort("FFT: unpack_r2r_buffer: unsupported kind");
        }
    }
#endif

    /**
     * \brief Execute the real-to-real plan, including GPU packing/unpacking.
     */
    template <Direction D>
    void compute_r2r ()
    {
        static_assert(D == Direction::forward || D == Direction::backward);
        if (!defined) { return; }

#if defined(AMREX_USE_GPU)

        auto* pscratch = alloc_scratch_space();

        pack_r2r_buffer(pscratch, (T*)((D == Direction::forward) ? pf : pb));

        // See init_r2r for the FFT behind each kind.
        bool is_bwd = (kind == Kind::r2r_ee_b) || (kind == Kind::r2r_oo_b);

#if defined(AMREX_USE_CUDA)

        AMREX_CUFFT_SAFE_CALL(cufftSetStream(plan, Gpu::gpuStream()));

        std::size_t work_size = 0;
        AMREX_CUFFT_SAFE_CALL(cufftGetSize(plan, &work_size));

        auto* work_area = The_Arena()->alloc(work_size);
        AMREX_CUFFT_SAFE_CALL(cufftSetWorkArea(plan, work_area));

        auto* pc = (VendorComplex*)pscratch;
        int dir = is_bwd ? CUFFT_INVERSE : CUFFT_FORWARD;
        if constexpr (std::is_same_v<float,T>) {
            AMREX_CUFFT_SAFE_CALL(cufftExecC2C(plan, pc, pc, dir));
        } else {
            AMREX_CUFFT_SAFE_CALL(cufftExecZ2Z(plan, pc, pc, dir));
        }

#elif defined(AMREX_USE_HIP)
        amrex::ignore_unused(is_bwd);
        detail::hip_execute(plan, (void**)&pscratch, (void**)&pscratch);
#elif defined(AMREX_USE_SYCL)
        if (is_bwd) {
            detail::sycl_execute<T,Direction::backward>(std::get<1>(plan), (VendorComplex*)pscratch, (VendorComplex*)pscratch);
        } else {
            detail::sycl_execute<T,Direction::forward>(std::get<1>(plan), (VendorComplex*)pscratch, (VendorComplex*)pscratch);
        }
#endif

        unpack_r2r_buffer((T*)((D == Direction::forward) ? pb : pf), pscratch);

        if (Gpu::inNoSyncRegion()) {
            // Held until the caller synchronizes the stream.
            Gpu::freeAsync(The_Arena(), pscratch);
#if defined(AMREX_USE_CUDA)
            Gpu::freeAsync(The_Arena(), work_area);
#endif
        } else {
            Gpu::streamSynchronize();
            The_Arena()->free(pscratch);
#if defined(AMREX_USE_CUDA)
            The_Arena()->free(work_area);
#endif
        }

#else /* FFTW */

        execute_fftw();

#endif
    }

#if !defined(AMREX_USE_GPU)
    // With OpenMP threads, AMReX splits the work itself and does not use
    // FFTW's threads. A single 1D line is left to FFTW's threads.
    static bool use_fftw_omp (int rank, int const* len, int nbatch)
    {
        int nd = 0; // number of dimensions longer than 1
        for (int i = 0; i < rank; ++i) {
            if (len[i] > 1) { ++nd; }
        }
        return OpenMP::get_max_threads() > 1 && (nd > 1 || nbatch > 1);
    }

    static void execute_fftw_plan (VendorPlan const& p)
    {
        if constexpr (std::is_same_v<float,T>) {
            fftwf_execute(p);
        } else {
            fftw_execute(p);
        }
    }

    void execute_fftw () const
    {
        if (omp_plans.empty()) {
            execute_fftw_plan(plan);
            if (defined2) { execute_fftw_plan(plan2); }
        } else {
            int const np = defined2 ? 2 : 1; // plans per block
            for (auto const& pass : omp_plans) {
                int const nblocks = int(pass.size()) / np;
#ifdef AMREX_USE_OMP
#pragma omp parallel for if (nblocks > 1)
#endif
                for (int ib = 0; ib < nblocks; ++ib) {
                    for (int ip = 0; ip < np; ++ip) {
                        execute_fftw_plan(pass[ib*np+ip]);
                    }
                }
            }
        }
    }

    // If a plan in omp_plans could not be made (e.g., by a library with
    // only part of FFTW's interface), destroy them all and return false.
    [[nodiscard]] bool check_fftw_omp_plans ()
    {
        bool ok = true;
        for (auto const& pass : omp_plans) {
            for (auto const& p : pass) { ok = ok && (p != nullptr); }
        }
        if (!ok) {
            for (auto const& pass : omp_plans) {
                for (auto const& p : pass) {
                    if (p) { destroy_vendor_plan(p); }
                }
            }
            omp_plans.clear();
        }
        return ok;
    }

    // FFTW with OpenMP threads: r2c/c2r, or c2c if pr is null. FFTW's own
    // threads are not used. The first dimensions are done by FFTW plans,
    // one for each block of the other dimensions and the batch. The other
    // dimensions are done by lines. `len` is row-major. Returns false,
    // with no plan made, if this cannot be used.
    template <Direction D>
    [[nodiscard]] bool init_fftw_omp (int rank, int const* len, int nbatch, T* pr,
                                      VendorComplex* pc, unsigned int flags)
    {
        // In-place r2c/c2r has padded real data, which the blocks do not handle.
        if (static_cast<void*>(pr) == static_cast<void*>(pc)) { return false; }

        int const nthreads = OpenMP::get_max_threads();
        auto const nthreads_save = detail::set_fftw_planner_nthreads({1,1});

        int r = rank; // rank of the FFTW plans
        int nb = nbatch;
        while (r > 1 && nb < nthreads) {
            nb *= len[rank-r];
            --r;
        }

        int nr = 1; // size of a real array of rank r
        for (int i = rank-r; i < rank; ++i) { nr *= len[i]; }
        int const nx = len[rank-1];
        int const nc = pr ? (nr/nx)*(nx/2+1) : nr; // size of a complex array
        int const sign = (D == Direction::forward) ? FFTW_FORWARD : FFTW_BACKWARD;

        omp_plans.clear();
        {
            auto& pass = omp_plans.emplace_back();
            int const* lr = len + (rank-r);
            int const nblocks = std::min(nb, nthreads);
            for (int ib = 0; ib < nblocks; ++ib) {
                int const lo = int(Long(nb)* ib   /nblocks);
                int const hi = int(Long(nb)*(ib+1)/nblocks);
                auto* qc = pc + Long(lo)*nc;
                auto* qr = pr ? pr + Long(lo)*nr : nullptr;
                if constexpr (std::is_same_v<float,T>) {
                    if (pr == nullptr) {
                        pass.push_back(fftwf_plan_many_dft
                            (r, lr, hi-lo, qc, nullptr, 1, nc, qc, nullptr, 1, nc, sign, flags));
                    } else if constexpr (D == Direction::forward) {
                        pass.push_back(fftwf_plan_many_dft_r2c
                            (r, lr, hi-lo, qr, nullptr, 1, nr, qc, nullptr, 1, nc, flags));
                    } else {
                        pass.push_back(fftwf_plan_many_dft_c2r
                            (r, lr, hi-lo, qc, nullptr, 1, nc, qr, nullptr, 1, nr, flags));
                    }
                } else {
                    if (pr == nullptr) {
                        pass.push_back(fftw_plan_many_dft
                            (r, lr, hi-lo, qc, nullptr, 1, nc, qc, nullptr, 1, nc, sign, flags));
                    } else if constexpr (D == Direction::forward) {
                        pass.push_back(fftw_plan_many_dft_r2c
                            (r, lr, hi-lo, qr, nullptr, 1, nr, qc, nullptr, 1, nc, flags));
                    } else {
                        pass.push_back(fftw_plan_many_dft_c2r
                            (r, lr, hi-lo, qc, nullptr, 1, nc, qr, nullptr, 1, nr, flags));
                    }
                }
            }
        }

        // c2c lines of length nl. There are `nouter` sets of `stride`
        // adjacent lines. The larger of the two is split into blocks.
        int stride = nc;
        for (int d = r; d < rank; ++d) {
            int const nl = len[rank-1-d];
            int nouter = nbatch;
            for (int i = 0; i < rank-1-d; ++i) { nouter *= len[i]; }
            bool const split_outer = (nouter >= stride);
            int const nsplit = split_outer ? nouter : stride;
            int const nblocks = std::min(nsplit, nthreads);
            auto& pass = omp_plans.emplace_back();
            for (int ib = 0; ib < nblocks; ++ib) {
                int const lo = int(Long(nsplit)* ib   /nblocks);
                int const hi = int(Long(nsplit)*(ib+1)/nblocks);
                fftw_iodim const dim{.n = nl, .is = stride, .os = stride};
                fftw_iodim hdims[2];
                Long offset;
                if (split_outer) {
                    hdims[0] = {.n = stride, .is = 1, .os = 1};
                    hdims[1] = {.n = hi-lo, .is = stride*nl, .os = stride*nl};
                    offset = Long(lo)*stride*nl;
                } else {
                    hdims[0] = {.n = hi-lo, .is = 1, .os = 1};
                    hdims[1] = {.n = nouter, .is = stride*nl, .os = stride*nl};
                    offset = lo;
                }
                auto* q = pc + offset;
                if constexpr (std::is_same_v<float,T>) {
                    pass.push_back(fftwf_plan_guru_dft(1, &dim, 2, hdims, q, q, sign, FFTW_ESTIMATE));
                } else {
                    pass.push_back(fftw_plan_guru_dft(1, &dim, 2, hdims, q, q, sign, FFTW_ESTIMATE));
                }
            }
            stride *= nl;
        }

        detail::set_fftw_planner_nthreads(nthreads_save);

        if (!check_fftw_omp_plans()) { return false; }

        if (D == Direction::backward) {
            std::reverse(omp_plans.begin(), omp_plans.end());
        }
        plan = omp_plans[0][0];
        return true;
    }

    // FFTW with OpenMP threads: r2r lines. `nreal` is 2 for the real and
    // imaginary parts of complex data, and 1 for real data. Returns false,
    // with no plan made, if this cannot be used.
    [[nodiscard]] bool init_r2r_fftw_omp (fftw_r2r_kind fftw_kind, T* p, int nreal)
    {
        auto const nthreads_save = detail::set_fftw_planner_nthreads({1,1});

        omp_plans.clear();
        auto& pass = omp_plans.emplace_back();
        int const nblocks = std::min(howmany, OpenMP::get_max_threads());
        for (int ib = 0; ib < nblocks; ++ib) {
            int const lo = int(Long(howmany)* ib   /nblocks);
            int const hi = int(Long(howmany)*(ib+1)/nblocks);
            for (int ir = 0; ir < nreal; ++ir) {
                auto* q = p + Long(lo)*n*nreal + ir;
                if constexpr (std::is_same_v<float,T>) {
                    pass.push_back(fftwf_plan_many_r2r
                        (1, &n, hi-lo, q, nullptr, nreal, n*nreal, q, nullptr, nreal, n*nreal,
                         &fftw_kind, FFTW_ESTIMATE));
                } else {
                    pass.push_back(fftw_plan_many_r2r
                        (1, &n, hi-lo, q, nullptr, nreal, n*nreal, q, nullptr, nreal, n*nreal,
                         &fftw_kind, FFTW_ESTIMATE));
                }
            }
        }
        detail::set_fftw_planner_nthreads(nthreads_save);

        if (!check_fftw_omp_plans()) { return false; }

        plan = omp_plans[0][0];
        if (nreal == 2) { plan2 = omp_plans[0][1]; }
        return true;
    }
#endif

    /**
     * \brief Helper that destroys a vendor plan of the appropriate backend type.
     */
    static void destroy_vendor_plan (VendorPlan plan)
    {
#if defined(AMREX_USE_CUDA)
        AMREX_CUFFT_SAFE_CALL(cufftDestroy(plan));
#elif defined(AMREX_USE_HIP)
        AMREX_ROCFFT_SAFE_CALL(rocfft_plan_destroy(plan));
#elif defined(AMREX_USE_SYCL)
        std::visit([](auto&& p) { delete p; }, plan);
#else
        if constexpr (std::is_same_v<float,T>) {
            fftwf_destroy_plan(plan);
        } else {
            fftw_destroy_plan(plan);
        }
#endif
    }
};

/// \cond DOXYGEN_IGNORE

using Key = std::tuple<IntVectND<3>,int,Direction,Kind>;
using PlanD = typename Plan<double>::VendorPlan;
using PlanF = typename Plan<float>::VendorPlan;

namespace detail {
    PlanD* get_vendor_plan_d (Key const& key);
    PlanF* get_vendor_plan_f (Key const& key);

    void add_vendor_plan_d (Key const& key, PlanD plan);
    void add_vendor_plan_f (Key const& key, PlanF plan);
}
/// \endcond

template <typename T>
template <Direction D, int M>
void Plan<T>::init_r2c (IntVectND<M> const& fft_size, void* pbf, void* pbb, bool cache, int ncomp)
{
    static_assert(D == Direction::forward || D == Direction::backward);

    kind = (D == Direction::forward) ? Kind::r2c_f : Kind::r2c_b;
    defined = true;
    pf = pbf;
    pb = pbb;

    n = 1;
    for (auto s : fft_size) { n *= s; }
    howmany = ncomp;

#if defined(AMREX_USE_GPU)
    Key key = {fft_size.template expand<3>(), ncomp, D, kind};
    if (cache) {
        VendorPlan* cached_plan = nullptr;
        if constexpr (std::is_same_v<float,T>) {
            cached_plan = detail::get_vendor_plan_f(key);
        } else {
            cached_plan = detail::get_vendor_plan_d(key);
        }
        if (cached_plan) {
            plan = *cached_plan;
            return;
        }
    }
#else
    amrex::ignore_unused(cache);
#endif

    int len[M];
    for (int i = 0; i < M; ++i) {
        len[i] = fft_size[M-1-i];
    }

    int nc = fft_size[0]/2+1;
    for (int i = 1; i < M; ++i) {
        nc *= fft_size[i];
    }

#if defined(AMREX_USE_CUDA)

    AMREX_CUFFT_SAFE_CALL(cufftCreate(&plan));
    AMREX_CUFFT_SAFE_CALL(cufftSetAutoAllocation(plan, 0));
    cufftType type;
    int n_in, n_out;
    if constexpr (D == Direction::forward) {
        type = std::is_same_v<float,T> ? CUFFT_R2C : CUFFT_D2Z;
        n_in = n;
        n_out = nc;
    } else {
        type = std::is_same_v<float,T> ? CUFFT_C2R : CUFFT_Z2D;
        n_in = nc;
        n_out = n;
    }
    std::size_t work_size;
    AMREX_CUFFT_SAFE_CALL
        (cufftMakePlanMany(plan, M, len, nullptr, 1, n_in, nullptr, 1, n_out, type, howmany, &work_size));

#elif defined(AMREX_USE_HIP)

    auto prec = std::is_same_v<float,T> ? rocfft_precision_single : rocfft_precision_double;
    std::size_t length[M];
    for (int idim = 0; idim < M; ++idim) { length[idim] = fft_size[idim]; }
    if constexpr (D == Direction::forward) {
        AMREX_ROCFFT_SAFE_CALL
            (rocfft_plan_create(&plan, rocfft_placement_notinplace,
                                rocfft_transform_type_real_forward, prec, M,
                                length, howmany, nullptr));
    } else {
        AMREX_ROCFFT_SAFE_CALL
            (rocfft_plan_create(&plan, rocfft_placement_notinplace,
                                rocfft_transform_type_real_inverse, prec, M,
                                length, howmany, nullptr));
    }

#elif defined(AMREX_USE_SYCL)

    mkl_desc_r* pp;
    if (M == 1) {
        pp = new mkl_desc_r(fft_size[0]);
    } else {
        std::vector<std::int64_t> len64(M);
        for (int idim = 0; idim < M; ++idim) {
            len64[idim] = len[idim];
        }
        pp = new mkl_desc_r(len64);
    }
#ifndef AMREX_USE_MKL_DFTI_2024
    pp->set_value(oneapi::mkl::dft::config_param::PLACEMENT,
                  oneapi::mkl::dft::config_value::NOT_INPLACE);
#else
    pp->set_value(oneapi::mkl::dft::config_param::PLACEMENT, DFTI_NOT_INPLACE);
#endif
    pp->set_value(oneapi::mkl::dft::config_param::NUMBER_OF_TRANSFORMS, howmany);
    pp->set_value(oneapi::mkl::dft::config_param::FWD_DISTANCE, n);
    pp->set_value(oneapi::mkl::dft::config_param::BWD_DISTANCE, nc);
    std::vector<std::int64_t> strides(M+1);
    strides[0] = 0;
    strides[M] = 1;
    for (int i = M-1; i >= 1; --i) {
        strides[i] = strides[i+1] * fft_size[M-1-i];
    }

#ifndef AMREX_USE_MKL_DFTI_2024
    pp->set_value(oneapi::mkl::dft::config_param::FWD_STRIDES, strides);
    // Do not set BWD_STRIDES
#else
    pp->set_value(oneapi::mkl::dft::config_param::FWD_STRIDES, strides.data());
    // Do not set BWD_STRIDES
#endif
    pp->set_value(oneapi::mkl::dft::config_param::WORKSPACE,
                  oneapi::mkl::dft::config_value::WORKSPACE_EXTERNAL);
    detail::assert_no_external_stream();
    pp->commit(amrex::Gpu::Device::streamQueue());
    plan = pp;

#else /* FFTW */

    if (pf == nullptr || pb == nullptr) {
        defined = false;
        return;
    }

    if (use_fftw_omp(M, len, howmany) &&
        init_fftw_omp<D>(M, len, howmany, (T*)pf, (VendorComplex*)pb, FFTW_ESTIMATE)) {
        return;
    }

    if constexpr (std::is_same_v<float,T>) {
        if constexpr (D == Direction::forward) {
            plan = fftwf_plan_many_dft_r2c
                (M, len, howmany, (float*)pf, nullptr, 1, n, (fftwf_complex*)pb, nullptr, 1, nc,
                 FFTW_ESTIMATE);
        } else {
            plan = fftwf_plan_many_dft_c2r
                (M, len, howmany, (fftwf_complex*)pb, nullptr, 1, nc, (float*)pf, nullptr, 1, n,
                 FFTW_ESTIMATE);
        }
    } else {
        if constexpr (D == Direction::forward) {
            plan = fftw_plan_many_dft_r2c
                (M, len, howmany, (double*)pf, nullptr, 1, n, (fftw_complex*)pb, nullptr, 1, nc,
                 FFTW_ESTIMATE);
        } else {
            plan = fftw_plan_many_dft_c2r
                (M, len, howmany, (fftw_complex*)pb, nullptr, 1, nc, (double*)pf, nullptr, 1, n,
                 FFTW_ESTIMATE);
        }
    }
#endif

#if defined(AMREX_USE_GPU)
    if (cache) {
        if constexpr (std::is_same_v<float,T>) {
            detail::add_vendor_plan_f(key, plan);
        } else {
            detail::add_vendor_plan_d(key, plan);
        }
    }
#endif
}

/// \cond DOXYGEN_IGNORE
namespace detail
{
    DistributionMapping make_iota_distromap (Long n);

    //! Strategy used for the transposes. Any strategy becomes pointtopoint
    //! on one process, without messages, or if byte counts could overflow
    //! int; automatic is resolved by density and message size.
    //! max_fab_bytes is the largest FAB in any FabArray taking part in the
    //! transposes, max_block_bytes an upper bound on any message between
    //! two processes, and dense whether at least half of the process pairs
    //! exchange data in every transpose. All must be the same on all
    //! processes.
    CommStrategy resolve_comm_strategy (CommStrategy s, Long max_fab_bytes,
                                        std::size_t max_block_bytes, bool dense);

    struct TransposeMetaData;

    //! Upper bound on the messages of the given transposes (null pointers
    //! are skipped).
    inline std::size_t max_block_bytes
        (std::initializer_list<std::unique_ptr<TransposeMetaData> const*> mds);

    //! Whether all the given transposes have a dense exchange pattern.
    inline bool transposes_dense
        (std::initializer_list<std::unique_ptr<TransposeMetaData> const*> mds);

    template <typename FA>
    Long max_fab_bytes (FA const& fa)
    {
        using T = typename FA::FABType::value_type::value_type;
        Long n = 0;
        if (!fa.empty()) {
            auto const& ba = fa.boxArray();
            for (int i = 0, nb = int(ba.size()); i < nb; ++i) {
                n = std::max(n, ba[i].numPts());
            }
        }
        return n * fa.nComp() * Long(sizeof(T));
    }

    //! Message pattern of a transpose: upper bound on any message between
    //! two processes and whether at least half of the process pairs
    //! exchange data.
    struct TransposePattern
    {
        std::size_t block_bytes = 0;
        bool dense = true;
    };

    //! Communication meta-data for a transpose. The collective strategies
    //! also cache the buffer layout in handler; the buffers themselves are
    //! released after each transpose.
    struct TransposeMetaData
    {
        template <typename... Args>
        explicit TransposeMetaData (TransposePattern pattern_, Args&&... args)
            : cmd(std::forward<Args>(args)...), pattern(pattern_) {}

        MultiBlockCommMetaData cmd;
        NonLocalBC::CommHandler handler;
        TransposePattern pattern;
    };

    //! Number of processes that own data in any of the given FabArrays.
    //! Layouts use make_iota_distromap, so these are the first n local ranks.
    int count_active_procs (std::initializer_list<FabArrayBase const*> fas);

    //! Communicator of the first n_active processes. Returns the current
    //! communicator if all processes are active. Processes that are not
    //! active get MPI_COMM_NULL. owned is set to true if a new communicator
    //! was created, which the caller must free.
    MPI_Comm make_active_comm (int n_active, bool& owned);

    //! Free a communicator made by make_active_comm if it is owned.
    void free_active_comm (MPI_Comm comm, bool owned);

    //! Sorted distinct intervals [lo,hi] of the boxes in direction dir.
    inline Vector<std::pair<int,int>> box_intervals (Vector<Box> const& boxes, int dir)
    {
        Vector<std::pair<int,int>> iv;
        iv.reserve(boxes.size());
        for (auto const& b : boxes) {
            iv.emplace_back(b.smallEnd(dir), b.bigEnd(dir));
        }
        std::sort(iv.begin(), iv.end());
        iv.erase(std::unique(iv.begin(), iv.end()), iv.end());
        return iv;
    }

    //! Message pattern of the given transpose. n_active is the size of
    //! the communicator the collectives would use.
    //!
    //! Both layouts are slabs or pencils from amrex::decompose. Mapped into
    //! the source index space by dtos, two boxes overlap iff their intervals
    //! overlap in every direction. Slab to slab (2D) and slab to/from pencil
    //! (3D) split different directions, so every pair overlaps. Pencil to
    //! pencil shares one split direction.
    template <typename FA, typename DTOS>
    TransposePattern transpose_pattern (FA const& dst, Box const& dstbox, FA const& src,
                                        DTOS const& dtos, int n_active)
    {
        using T = typename FA::FABType::value_type::value_type;
        auto const& dstba = dst.boxArray();
        auto const& srcba = src.boxArray();

        // Destination boxes clipped and mapped into the source index space,
        // and their indices.
        Vector<Box> dboxes;
        Vector<int> dindex;
        for (int i = 0, n = int(dstba.size()); i < n; ++i) {
            Box const b = dstba[i] & dstbox;
            if (b.ok()) {
                dboxes.push_back(NonLocalBC::Image(dtos, b).setType(srcba.ixType()));
                dindex.push_back(i);
            }
        }
        Vector<Box> sboxes;
        for (int k = 0, n = int(srcba.size()); k < n; ++k) {
            sboxes.push_back(srcba[k]);
        }

        // Per direction, count the overlapping (dst,src) interval pairs and
        // find the longest overlap. Their products are the number of
        // overlapping box pairs and the largest overlap.
        Long npairs = 1;
        Long maxpts = 1;
        for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
            auto const div = box_intervals(dboxes, idim);
            auto const siv = box_intervals(sboxes, idim);
            Long nover = 0;
            int maxlen = 0;
            Long j0 = 0;
            for (auto const& a : div) {
                while (j0 < siv.size() && siv[j0].second < a.first) { ++j0; }
                for (auto j = j0; j < siv.size() && siv[j].first <= a.second; ++j) {
                    ++nover;
                    maxlen = std::max(maxlen, std::min(a.second, siv[j].second)
                                            - std::max(a.first, siv[j].first) + 1);
                }
            }
            npairs *= nover;
            maxpts *= maxlen;
        }

        // Both layouts put box j on local rank j, so pairs (j,j) are local
        // copies, not messages.
        for (Long i = 0; i < dboxes.size(); ++i) {
            int const j = dindex[i];
            if (j < sboxes.size() && dboxes[i].intersects(sboxes[j])) { --npairs; }
        }
        if (npairs <= 0) { npairs = 0; maxpts = 0; }

        TransposePattern p;
        p.block_bytes = amrex::aligned_size(alignof(T), std::size_t(maxpts) * dst.nComp() * sizeof(T));
        // Dense if at least half of all pairs in the communicator exchange
        // data. Alltoall pads every pair to the largest message.
        p.dense = (2*npairs >= Long(n_active) * Long(n_active));
        return p;
    }

    inline std::size_t max_block_bytes
        (std::initializer_list<std::unique_ptr<TransposeMetaData> const*> mds)
    {
        std::size_t n = 0;
        for (auto const* md : mds) {
            if (*md) { n = std::max(n, (*md)->pattern.block_bytes); }
        }
        return n;
    }

    inline bool transposes_dense
        (std::initializer_list<std::unique_ptr<TransposeMetaData> const*> mds)
    {
        bool dense = true;
        for (auto const* md : mds) {
            if (*md) { dense = dense && (*md)->pattern.dense; }
        }
        return dense;
    }

    template <typename FA, typename DTOS>
    std::unique_ptr<TransposeMetaData>
    make_transpose (int n_active, FA& dst, Box const& dstbox, FA const& src,
                    IntVect const& ngrow, DTOS const& dtos)
    {
        return std::make_unique<TransposeMetaData>
            (transpose_pattern(dst, dstbox, src, dtos, n_active), dst, dstbox, src, ngrow, dtos);
    }

    //! comm is the communicator of the active processes (see
    //! make_active_comm). It is not used by the point-to-point strategy.
    template <typename FA, typename DTOS>
    void transpose (FA& dst, FA const& src, TransposeMetaData& md, int ncomp,
                    DTOS const& dtos, CommStrategy strategy, MPI_Comm comm)
    {
        BL_PROFILE("FFT::transpose");
        if (strategy == CommStrategy::pointtopoint) {
            NonLocalBC::ParallelCopy(dst, src, md.cmd, 0, 0, ncomp, dtos);
        } else if (comm == MPI_COMM_NULL) {
            return; // this process owns no data
        } else if (strategy == CommStrategy::alltoall && md.pattern.dense) {
            // With a sparse pattern the padded buffer would be much larger
            // than the data, so alltoallv is used instead.
            NonLocalBC::ParallelCopy_alltoall(dst, src, md.cmd, 0, 0, ncomp, dtos,
                                              NonLocalBC::Identity{}, md.pattern.block_bytes,
                                              &md.handler, comm);
        } else {
            NonLocalBC::ParallelCopy_alltoallv(dst, src, md.cmd, 0, 0, ncomp, dtos,
                                               NonLocalBC::Identity{}, &md.handler, comm);
        }
    }

    template <typename FA>
    auto get_fab (FA& fa) -> decltype(fa.fabPtr(0))
    {
        auto myproc = ParallelContext::MyProcSub();
        if (myproc < fa.size()) {
            return fa.fabPtr(myproc);
        } else {
            return nullptr;
        }
    }

    template <typename FA1, typename FA2>
    std::unique_ptr<char,DataDeleter> make_mfs_share (FA1& fa1, FA2& fa2)
    {
        bool not_same_fa = true;
        if constexpr (std::is_same_v<FA1,FA2>) {
            not_same_fa = (&fa1 != &fa2);
        }
        using FAB1 = typename FA1::FABType::value_type;
        using FAB2 = typename FA2::FABType::value_type;
        using T1 = typename FAB1::value_type;
        using T2 = typename FAB2::value_type;
        auto myproc = ParallelContext::MyProcSub();
        bool alloc_1 = (myproc < fa1.size());
        bool alloc_2 = (myproc < fa2.size()) && not_same_fa;
        void* p = nullptr;
        if (alloc_1 && alloc_2) {
            Box const& box1 = fa1.fabbox(myproc);
            Box const& box2 = fa2.fabbox(myproc);
            int ncomp1 = fa1.nComp();
            int ncomp2 = fa2.nComp();
            p = The_Arena()->alloc(std::max(sizeof(T1)*box1.numPts()*ncomp1,
                                            sizeof(T2)*box2.numPts()*ncomp2));
            fa1.setFab(myproc, FAB1(box1, ncomp1, (T1*)p));
            fa2.setFab(myproc, FAB2(box2, ncomp2, (T2*)p));
        } else if (alloc_1) {
            Box const& box1 = fa1.fabbox(myproc);
            int ncomp1 = fa1.nComp();
            p = The_Arena()->alloc(sizeof(T1)*box1.numPts()*ncomp1);
            fa1.setFab(myproc, FAB1(box1, ncomp1, (T1*)p));
        } else if (alloc_2) {
            Box const& box2 = fa2.fabbox(myproc);
            int ncomp2 = fa2.nComp();
            p = The_Arena()->alloc(sizeof(T2)*box2.numPts()*ncomp2);
            fa2.setFab(myproc, FAB2(box2, ncomp2, (T2*)p));
        } else {
            return nullptr;
        }
        return std::unique_ptr<char,DataDeleter>((char*)p, DataDeleter{The_Arena()});
    }
}
/// \endcond

/// \cond DOXYGEN_IGNORE

struct Swap01
{
    [[nodiscard]] constexpr Dim3 operator() (Dim3 i) const noexcept
    {
        return Dim3{.x = i.y, .y = i.x, .z = i.z};
    }

    static constexpr Dim3 Inverse (Dim3 i)
    {
        return Dim3{.x = i.y, .y = i.x, .z = i.z};
    }

    [[nodiscard]] constexpr IndexType operator() (IndexType it) const noexcept
    {
        return it;
    }

    static constexpr IndexType Inverse (IndexType it)
    {
        return it;
    }

    // Tile size for cache blocking of the CPU copy loops, tuned for
    // this mapping.
    [[nodiscard]] static constexpr Dim3 CopyTileSize () noexcept
    {
        return Dim3{.x = 32, .y = 32, .z = 8};
    }

    // The GPU copy kernels transpose through shared memory.
    [[nodiscard]] static constexpr bool GpuCopyTranspose () noexcept { return true; }
};

struct Swap02
{
    [[nodiscard]] constexpr Dim3 operator() (Dim3 i) const noexcept
    {
        return Dim3{.x = i.z, .y = i.y, .z = i.x};
    }

    static constexpr Dim3 Inverse (Dim3 i)
    {
        return Dim3{.x = i.z, .y = i.y, .z = i.x};
    }

    [[nodiscard]] constexpr IndexType operator() (IndexType it) const noexcept
    {
        return it;
    }

    static constexpr IndexType Inverse (IndexType it)
    {
        return it;
    }

    [[nodiscard]] static constexpr Dim3 CopyTileSize () noexcept
    {
        return Dim3{.x = 16, .y = 8, .z = 64};
    }

    [[nodiscard]] static constexpr bool GpuCopyTranspose () noexcept { return true; }
};

struct RotateFwd
{
    // dest -> src: (x,y,z) -> (y,z,x)
    [[nodiscard]] constexpr Dim3 operator() (Dim3 i) const noexcept
    {
        return Dim3{.x = i.y, .y = i.z, .z = i.x};
    }

    // src -> dest: (x,y,z) -> (z,x,y)
    static constexpr Dim3 Inverse (Dim3 i)
    {
        return Dim3{.x = i.z, .y = i.x, .z = i.y};
    }

    [[nodiscard]] constexpr IndexType operator() (IndexType it) const noexcept
    {
        return it;
    }

    static constexpr IndexType Inverse (IndexType it)
    {
        return it;
    }

    [[nodiscard]] static constexpr Dim3 CopyTileSize () noexcept
    {
        return Dim3{.x = 32, .y = 32, .z = 8};
    }

    [[nodiscard]] static constexpr bool GpuCopyTranspose () noexcept { return true; }
};

struct RotateBwd
{
    // dest -> src: (x,y,z) -> (z,x,y)
    [[nodiscard]] constexpr Dim3 operator() (Dim3 i) const noexcept
    {
        return Dim3{.x = i.z, .y = i.x, .z = i.y};
    }

    // src -> dest: (x,y,z) -> (y,z,x)
    static constexpr Dim3 Inverse (Dim3 i)
    {
        return Dim3{.x = i.y, .y = i.z, .z = i.x};
    }

    [[nodiscard]] constexpr IndexType operator() (IndexType it) const noexcept
    {
        return it;
    }

    static constexpr IndexType Inverse (IndexType it)
    {
        return it;
    }

    [[nodiscard]] static constexpr Dim3 CopyTileSize () noexcept
    {
        return Dim3{.x = 16, .y = 8, .z = 64};
    }

    [[nodiscard]] static constexpr bool GpuCopyTranspose () noexcept { return true; }
};

/// \endcond

/// \cond DOXYGEN_IGNORE
namespace detail
{
    struct SubHelper
    {
        explicit SubHelper (Box const& domain);

        [[nodiscard]] Box make_box (Box const& box) const;

        [[nodiscard]] Periodicity make_periodicity (Periodicity const& period) const;

        [[nodiscard]] bool ghost_safe (IntVect const& ng) const;

        // This rearranges the order.
        [[nodiscard]] IntVect make_iv (IntVect const& iv) const;

        // This keeps the order, but zero out the values in the hidden dimension.
        [[nodiscard]] IntVect make_safe_ghost (IntVect const& ng) const;

        [[nodiscard]] BoxArray inverse_boxarray (BoxArray const& ba) const;

        [[nodiscard]] IntVect inverse_order (IntVect const& order) const;

        template <typename T>
        [[nodiscard]] T make_array (T const& a) const
        {
#if (AMREX_SPACEDIM == 1)
            amrex::ignore_unused(this);
            return a;
#elif (AMREX_SPACEDIM == 2)
            if (m_case == case_1n) {
                return T{a[1],a[0]};
            } else {
                return a;
            }
#else
            if (m_case == case_11n) {
                return T{a[2],a[0],a[1]};
            } else if (m_case == case_1n1) {
                return T{a[1],a[0],a[2]};
            } else if (m_case == case_1nn) {
                return T{a[1],a[2],a[0]};
            } else if (m_case == case_n1n) {
                return T{a[0],a[2],a[1]};
            } else {
                return a;
            }
#endif
        }

        [[nodiscard]] GpuArray<int,3> xyz_order () const;

        template <typename FA>
        FA make_alias_mf (FA const& mf)
        {
            BoxList bl = mf.boxArray().boxList();
            for (auto& b : bl) {
                b = make_box(b);
            }
            auto const& ng = make_iv(mf.nGrowVect());
            FA submf(BoxArray(std::move(bl)), mf.DistributionMap(), mf.nComp(), ng, MFInfo{}.SetAlloc(false));
            using FAB = typename FA::fab_type;
            for (MFIter mfi(submf, MFItInfo().DisableDeviceSync()); mfi.isValid(); ++mfi) {
                submf.setFab(mfi, FAB(mfi.fabbox(), mf.nComp(), mf[mfi].dataPtr()));
            }
            return submf;
        }

#if (AMREX_SPACEDIM == 2)
        enum Case { case_1n, case_other };
        int m_case = case_other;
#elif (AMREX_SPACEDIM == 3)
        enum Case { case_11n, case_1n1, case_1nn, case_n1n, case_other };
        int m_case = case_other;
#endif
    };
}
/// \endcond

}

/// \cond DOXYGEN_IGNORE
namespace amrex::NonLocalBC {
    template <> struct IsMonotoneIndexMapping<FFT::Swap01> : std::true_type {};
    template <> struct IsMonotoneIndexMapping<FFT::Swap02> : std::true_type {};
    template <> struct IsMonotoneIndexMapping<FFT::RotateFwd> : std::true_type {};
    template <> struct IsMonotoneIndexMapping<FFT::RotateBwd> : std::true_type {};
}
/// \endcond

#endif
