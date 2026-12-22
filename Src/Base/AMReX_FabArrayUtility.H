#ifndef AMREX_FABARRAY_UTILITY_H_
#define AMREX_FABARRAY_UTILITY_H_
#include <AMReX_Config.H>

#include <AMReX_Concepts.H>
#include <AMReX_FabArray.H>
#include <AMReX_LayoutData.H>
#include <AMReX_Print.H>
#include <AMReX_ParReduce.H>
#include <limits>

/**
 * \file AMReX_FabArrayUtility.H
 * \brief Reduction helpers and utility algorithms for FabArray objects.
 */

namespace amrex {

/**
 * \brief Sum a user-defined quantity over locally owned data, including \p nghost cells.
 *
 * Only data owned by the calling rank is reduced; no MPI reduction across ranks
 * is performed. On the host, \p f receives a tile box, while in a GPU launch
 * region it receives a one-cell box.
 *
 * \param fa     FabArray supplying data to the reduction.
 * \param nghost Number of ghost cells to include uniformly in every direction.
 * \param f      Callable invoked as `f(Box const&, Array4<T const> const&)` whose
 *               return value contributes to the rank-local sum.
 */
template <BaseFabType FAB, class F>
typename FAB::value_type
ReduceSum (FabArray<FAB> const& fa, int nghost, F&& f)
{
    return ReduceSum(fa, IntVect(nghost), std::forward<F>(f));
}

/// \cond DOXYGEN_IGNORE
namespace fudetail {
template <BaseFabType FAB, class F>
typename FAB::value_type
ReduceSum_host (FabArray<FAB> const& fa, IntVect const& nghost, F const& f)
{
    using value_type = typename FAB::value_type;
    value_type sm = 0;

#ifdef AMREX_USE_OMP
#pragma omp parallel if (!system::regtest_reduction) reduction(+:sm)
#endif
    for (MFIter mfi(fa,true); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.growntilebox(nghost);
        auto const& arr = fa.const_array(mfi);
        sm += f(bx, arr);
    }

    return sm;
}
}
/// \endcond

#ifdef AMREX_USE_GPU
/// \cond DOXYGEN_IGNORE
namespace fudetail {
template <class OP, BaseFabType FAB, class F>
std::conditional_t<std::is_same_v<OP,ReduceOpLogicalAnd> ||
                   std::is_same_v<OP,ReduceOpLogicalOr>,
                   int, typename FAB::value_type>
ReduceMF (FabArray<FAB> const& fa, IntVect const& nghost, F const& f)
{
    using T = std::conditional_t<std::is_same_v<OP,ReduceOpLogicalAnd> ||
                                 std::is_same_v<OP,ReduceOpLogicalOr>,
                                 int, typename FAB::value_type>;
    auto typ = fa.ixType();
    auto const& ma = fa.const_arrays();
    return ParReduce(TypeList<OP>{}, TypeList<T>{}, fa, nghost,
           [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept -> GpuTuple<T>
           {
               return { static_cast<T>(f(amrex::makeSingleCellBox(i,j,k,typ), ma[box_no])) };
           });
}

template <class OP, BaseFabType FAB1, BaseFabType FAB2, class F>
std::conditional_t<std::is_same_v<OP,ReduceOpLogicalAnd> ||
                   std::is_same_v<OP,ReduceOpLogicalOr>,
                   int, typename FAB1::value_type>
ReduceMF (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2, IntVect const& nghost, F const& f)
{
    using T = std::conditional_t<std::is_same_v<OP,ReduceOpLogicalAnd> ||
                                 std::is_same_v<OP,ReduceOpLogicalOr>,
                                 int, typename FAB1::value_type>;
    auto typ = fa1.ixType();
    auto const& ma1 = fa1.const_arrays();
    auto const& ma2 = fa2.const_arrays();
    return ParReduce(TypeList<OP>{}, TypeList<T>{}, fa1, nghost,
           [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept -> GpuTuple<T>
           {
               return { static_cast<T>(f(amrex::makeSingleCellBox(i,j,k,typ),
                                         ma1[box_no], ma2[box_no])) };
           });
}

template <class OP, BaseFabType FAB1, BaseFabType FAB2, BaseFabType FAB3, class F>
std::conditional_t<std::is_same_v<OP,ReduceOpLogicalAnd> ||
                   std::is_same_v<OP,ReduceOpLogicalOr>,
                   int, typename FAB1::value_type>
ReduceMF (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
          FabArray<FAB3> const& fa3, IntVect const& nghost, F const& f)
{
    using T = std::conditional_t<std::is_same_v<OP,ReduceOpLogicalAnd> ||
                                 std::is_same_v<OP,ReduceOpLogicalOr>,
                                 int, typename FAB1::value_type>;
    auto typ = fa1.ixType();
    auto const& ma1 = fa1.const_arrays();
    auto const& ma2 = fa2.const_arrays();
    auto const& ma3 = fa3.const_arrays();
    return ParReduce(TypeList<OP>{}, TypeList<T>{}, fa1, nghost,
           [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept -> GpuTuple<T>
           {
               return { static_cast<T>(f(amrex::makeSingleCellBox(i,j,k,typ),
                                         ma1[box_no], ma2[box_no], ma3[box_no])) };
           });
}

template <BaseFabType FAB, class F>
requires (!amrex::DefinitelyNotHostRunnable<F>::value)
typename FAB::value_type ReduceSum_host_wrapper (FabArray<FAB> const& fa, IntVect const& nghost, F&& f)
{
    return ReduceSum_host(fa,nghost,std::forward<F>(f));
}

template <BaseFabType FAB, class F>
requires (amrex::DefinitelyNotHostRunnable<F>::value)
typename FAB::value_type ReduceSum_host_wrapper (FabArray<FAB> const& fa, IntVect const& nghost, F&& f)
{
    amrex::ignore_unused(fa,nghost,f);
    amrex::Abort("ReduceSum: Launch Region is off. Device lambda cannot be called by host.");
    return 0;
}
}
/// \endcond

/**
 * \brief Sum a user-defined quantity over locally owned data, including \p nghost.
 *
 * \param fa     FabArray supplying data to the reduction.
 * \param nghost Per-direction ghost cells to include before invoking the functor.
 * \param f      Callable invoked as `f(Box const&, Array4<T const> const&)` whose
 *               return contributes to the reduction.
 */
template <BaseFabType FAB, class F>
typename FAB::value_type
ReduceSum (FabArray<FAB> const& fa, IntVect const& nghost, F&& f)
{
    if (Gpu::inLaunchRegion()) {
        return fudetail::ReduceMF<ReduceOpSum>(fa, nghost, std::forward<F>(f));
    } else {
        return fudetail::ReduceSum_host_wrapper(fa, nghost, std::forward<F>(f));
    }
}
#else
/**
 * \brief Sum a user-defined quantity over locally owned data, including \p nghost.
 *
 * \param fa     FabArray supplying data to the reduction.
 * \param nghost Per-direction ghost cells to include before invoking the functor.
 * \param f      Callable invoked as `f(Box const&, Array4<T const> const&)` whose
 *               return contributes to the reduction.
 */
template <BaseFabType FAB, class F>
typename FAB::value_type
ReduceSum (FabArray<FAB> const& fa, IntVect const& nghost, F&& f)
{
    return fudetail::ReduceSum_host(fa, nghost, std::forward<F>(f));
}
#endif

/**
 * \brief Sum a functor over two FabArrays with the same BoxArray and DistributionMapping.
 *
 * \param fa1    First FabArray supplying data.
 * \param fa2    Second FabArray supplying data (can have different value_type).
 * \param nghost Number of ghost cells to include uniformly.
 * \param f      Callable invoked as `f(Box const&, Array4<T1 const> const&, Array4<T2 const> const&)`.
 */
template <BaseFabType FAB1, BaseFabType FAB2, class F>
typename FAB1::value_type
ReduceSum (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
           int nghost, F&& f)
{
    return ReduceSum(fa1, fa2, IntVect(nghost), std::forward<F>(f));
}

/// \cond DOXYGEN_IGNORE
namespace fudetail {
template <BaseFabType FAB1, BaseFabType FAB2, class F>
typename FAB1::value_type
ReduceSum_host (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
                IntVect const& nghost, F const& f)
{
    using value_type = typename FAB1::value_type;
    value_type sm = 0;

#ifdef AMREX_USE_OMP
#pragma omp parallel if (!system::regtest_reduction) reduction(+:sm)
#endif
    for (MFIter mfi(fa1,true); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.growntilebox(nghost);
        const auto& arr1 = fa1.const_array(mfi);
        const auto& arr2 = fa2.const_array(mfi);
        sm += f(bx, arr1, arr2);
    }

    return sm;
}
}
/// \endcond

#ifdef AMREX_USE_GPU
/// \cond DOXYGEN_IGNORE
namespace fudetail {
template <BaseFabType FAB1, BaseFabType FAB2, class F>
requires (!amrex::DefinitelyNotHostRunnable<F>::value)
typename FAB1::value_type ReduceSum_host_wrapper (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
                        IntVect const& nghost, F&& f)
{
    return ReduceSum_host(fa1,fa2,nghost,std::forward<F>(f));
}

template <BaseFabType FAB1, BaseFabType FAB2, class F>
requires (amrex::DefinitelyNotHostRunnable<F>::value)
typename FAB1::value_type ReduceSum_host_wrapper (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
                        IntVect const& nghost, F&& f)
{
    amrex::ignore_unused(fa1,fa2,nghost,f);
    amrex::Abort("ReduceSum: Launch Region is off. Device lambda cannot be called by host.");
    return 0;
}
}
/// \endcond

/**
 * \brief Sum a functor over two FabArrays with per-direction ghost-cell widths.
 *
 * \param fa1    First FabArray supplying data.
 * \param fa2    Second FabArray supplying data.
 * \param nghost Per-direction ghost cells to include before invoking the functor.
 * \param f      Callable invoked as `f(Box const&, Array4<T1 const> const&, Array4<T2 const> const&)`.
 */
template <BaseFabType FAB1, BaseFabType FAB2, class F>
typename FAB1::value_type
ReduceSum (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
           IntVect const& nghost, F&& f)
{
    if (Gpu::inLaunchRegion()) {
        return fudetail::ReduceMF<ReduceOpSum>(fa1,fa2,nghost,std::forward<F>(f));
    } else {
        return fudetail::ReduceSum_host_wrapper(fa1,fa2,nghost, std::forward<F>(f));
    }
}
#else
/**
 * \brief Sum a functor over two FabArrays with per-direction ghost-cell widths.
 *
 * \param fa1    First FabArray supplying data.
 * \param fa2    Second FabArray supplying data.
 * \param nghost Per-direction ghost cells to include before invoking the functor.
 * \param f      Callable invoked as `f(Box const&, Array4<T1 const> const&, Array4<T2 const> const&)`.
 */
template <BaseFabType FAB1, BaseFabType FAB2, class F>
typename FAB1::value_type
ReduceSum (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
           IntVect const& nghost, F&& f)
{
    return fudetail::ReduceSum_host(fa1,fa2,nghost,std::forward<F>(f));
}
#endif

/**
 * \brief Sum a functor over three FabArrays with the same layout.
 *
 * \param fa1    First FabArray supplying data.
 * \param fa2    Second FabArray supplying data.
 * \param fa3    Third FabArray supplying data.
 * \param nghost Uniform ghost-cell count to include.
 * \param f      Callable invoked as `f(Box const&, Array4<T1 const> const&, Array4<T2 const> const&, Array4<T3 const> const&)`.
 */
template <BaseFabType FAB1, BaseFabType FAB2, BaseFabType FAB3, class F>
typename FAB1::value_type
ReduceSum (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2, FabArray<FAB3> const& fa3,
           int nghost, F&& f)
{
  return ReduceSum(fa1, fa2, fa3, IntVect(nghost), std::forward<F>(f));
}

/// \cond DOXYGEN_IGNORE
namespace fudetail {
template <BaseFabType FAB1, BaseFabType FAB2, BaseFabType FAB3, class F>
typename FAB1::value_type
ReduceSum_host (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
                FabArray<FAB3> const& fa3, IntVect const& nghost, F const& f)
{
    using value_type = typename FAB1::value_type;
    value_type sm = 0;

#ifdef AMREX_USE_OMP
#pragma omp parallel if (!system::regtest_reduction) reduction(+:sm)
#endif
    for (MFIter mfi(fa1,true); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.growntilebox(nghost);
        const auto& arr1 = fa1.const_array(mfi);
        const auto& arr2 = fa2.const_array(mfi);
        const auto& arr3 = fa3.const_array(mfi);
        sm += f(bx, arr1, arr2, arr3);
    }

    return sm;
}
}
/// \endcond

#ifdef AMREX_USE_GPU
/// \cond DOXYGEN_IGNORE
namespace fudetail {
template <BaseFabType FAB1, BaseFabType FAB2, BaseFabType FAB3, class F>
requires (!amrex::DefinitelyNotHostRunnable<F>::value)
typename FAB1::value_type ReduceSum_host_wrapper (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
                        FabArray<FAB3> const& fa3, IntVect const& nghost, F&& f)
{
    return fudetail::ReduceSum_host(fa1,fa2,fa3,nghost,std::forward<F>(f));
}

template <BaseFabType FAB1, BaseFabType FAB2, BaseFabType FAB3, class F>
requires (amrex::DefinitelyNotHostRunnable<F>::value)
typename FAB1::value_type ReduceSum_host_wrapper (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
                        FabArray<FAB3> const& fa3, IntVect const& nghost, F&& f)
{
    amrex::ignore_unused(fa1,fa2,fa3,nghost,f);
    amrex::Abort("ReduceSum: Launch Region is off. Device lambda cannot be called by host.");
    return 0;
}
}
/// \endcond

/**
 * \brief Sum a functor over three FabArrays with per-direction ghost-cell widths.
 *
 * \param fa1    First FabArray supplying data.
 * \param fa2    Second FabArray supplying data.
 * \param fa3    Third FabArray supplying data.
 * \param nghost Per-direction ghost cells to include before invoking the functor.
 * \param f      Callable invoked as `f(Box const&, Array4<T1 const> const&, Array4<T2 const> const&, Array4<T3 const> const&)`.
 */
template <BaseFabType FAB1, BaseFabType FAB2, BaseFabType FAB3, class F>
typename FAB1::value_type
ReduceSum (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
           FabArray<FAB3> const& fa3, IntVect const& nghost, F&& f)
{
    if (Gpu::inLaunchRegion()) {
        return fudetail::ReduceMF<ReduceOpSum>(fa1,fa2,fa3,nghost,std::forward<F>(f));
    } else {
        return fudetail::ReduceSum_host_wrapper(fa1,fa2,fa3,nghost,std::forward<F>(f));
    }
}
#else
/**
 * \brief Sum a functor over three FabArrays with per-direction ghost-cell widths.
 *
 * \param fa1    First FabArray supplying data.
 * \param fa2    Second FabArray supplying data.
 * \param fa3    Third FabArray supplying data.
 * \param nghost Per-direction ghost cells to include before invoking the functor.
 * \param f      Callable invoked as `f(Box const&, Array4<T1 const> const&, Array4<T2 const> const&, Array4<T3 const> const&)`.
 */
template <BaseFabType FAB1, BaseFabType FAB2, BaseFabType FAB3, class F>
typename FAB1::value_type
ReduceSum (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
           FabArray<FAB3> const& fa3, IntVect const& nghost, F&& f)
{
    return fudetail::ReduceSum_host(fa1,fa2,fa3,nghost,std::forward<F>(f));
}
#endif

/**
 * \brief Compute the rank-local minimum of a functor, including \p nghost cells.
 *
 * Only data owned by the calling rank is reduced; no MPI reduction across ranks
 * is performed. On the host, \p f receives a tile box, while in a GPU launch
 * region it receives a one-cell box.
 *
 * \param fa     FabArray supplying data.
 * \param nghost Number of ghost cells to include uniformly.
 * \param f      Callable invoked as `f(Box const&, Array4<T const> const&)` whose return participates in a min-reduction.
 */
template <BaseFabType FAB, class F>
typename FAB::value_type
ReduceMin (FabArray<FAB> const& fa, int nghost, F&& f)
{
    return ReduceMin(fa, IntVect(nghost), std::forward<F>(f));
}

/// \cond DOXYGEN_IGNORE
namespace fudetail {
template <BaseFabType FAB, class F>
typename FAB::value_type
ReduceMin_host (FabArray<FAB> const& fa, IntVect const& nghost, F const& f)
{
    using value_type = typename FAB::value_type;
    value_type r = std::numeric_limits<value_type>::max();

#ifdef AMREX_USE_OMP
#pragma omp parallel reduction(min:r)
#endif
    for (MFIter mfi(fa,true); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.growntilebox(nghost);
        const auto& arr = fa.const_array(mfi);
        r = std::min(r, f(bx, arr));
    }
    return r;
}
}
/// \endcond

#ifdef AMREX_USE_GPU
/// \cond DOXYGEN_IGNORE
namespace fudetail {
template <BaseFabType FAB, class F>
requires (!amrex::DefinitelyNotHostRunnable<F>::value)
typename FAB::value_type ReduceMin_host_wrapper (FabArray<FAB> const& fa, IntVect const& nghost, F&& f)
{
    return ReduceMin_host(fa,nghost,std::forward<F>(f));
}

template <BaseFabType FAB, class F>
requires (amrex::DefinitelyNotHostRunnable<F>::value)
typename FAB::value_type ReduceMin_host_wrapper (FabArray<FAB> const& fa, IntVect const& nghost, F&& f)
{
    amrex::ignore_unused(fa,nghost,f);
    amrex::Abort("ReduceMin: Launch Region is off. Device lambda cannot be called by host.");
    return 0;
}
}
/// \endcond

/**
 * \brief Compute the rank-local minimum of a functor with per-direction ghost widths.
 *
 * \param fa     FabArray supplying data.
 * \param nghost Per-direction ghost cells to include.
 * \param f      Callable invoked as `f(Box const&, Array4<T const> const&)`.
 */
template <BaseFabType FAB, class F>
typename FAB::value_type
ReduceMin (FabArray<FAB> const& fa, IntVect const& nghost, F&& f)
{
    if (Gpu::inLaunchRegion()) {
        return fudetail::ReduceMF<ReduceOpMin>(fa, nghost, std::forward<F>(f));
    } else {
        return fudetail::ReduceMin_host_wrapper(fa, nghost, std::forward<F>(f));
    }
}
#else
/**
 * \brief Compute the rank-local minimum of a functor with per-direction ghost widths.
 *
 * \param fa     FabArray supplying data.
 * \param nghost Per-direction ghost cells to include.
 * \param f      Callable invoked as `f(Box const&, Array4<T const> const&)`.
 */
template <BaseFabType FAB, class F>
typename FAB::value_type
ReduceMin (FabArray<FAB> const& fa, IntVect const& nghost, F&& f)
{
    return fudetail::ReduceMin_host(fa, nghost, std::forward<F>(f));
}
#endif

/**
 * \brief Compute the minimum of a functor that touches two FabArrays grown by \p nghost.
 *
 * \param fa1    First FabArray supplying data.
 * \param fa2    Second FabArray supplying data.
 * \param nghost Uniform ghost width to include for both.
 * \param f      Callable invoked as `f(Box const&, Array4<T1 const> const&, Array4<T2 const> const&)`.
 */
template <BaseFabType FAB1, BaseFabType FAB2, class F>
typename FAB1::value_type
ReduceMin (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2, int nghost, F&& f)
{
    return ReduceMin(fa1, fa2, IntVect(nghost), std::forward<F>(f));
}

/// \cond DOXYGEN_IGNORE
namespace fudetail {
template <BaseFabType FAB1, BaseFabType FAB2, class F>
typename FAB1::value_type
ReduceMin_host (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
                IntVect const& nghost, F const& f)
{
    using value_type = typename FAB1::value_type;
    value_type r = std::numeric_limits<value_type>::max();

#ifdef AMREX_USE_OMP
#pragma omp parallel reduction(min:r)
#endif
    for (MFIter mfi(fa1,true); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.growntilebox(nghost);
        const auto& arr1 = fa1.const_array(mfi);
        const auto& arr2 = fa2.const_array(mfi);
        r = std::min(r, f(bx, arr1, arr2));
    }

    return r;
}
}
/// \endcond

#ifdef AMREX_USE_GPU
/// \cond DOXYGEN_IGNORE
namespace fudetail {
template <BaseFabType FAB1, BaseFabType FAB2, class F>
requires (!amrex::DefinitelyNotHostRunnable<F>::value)
typename FAB1::value_type ReduceMin_host_wrapper (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
                        IntVect const& nghost, F&& f)
{
    return fudetail::ReduceMin_host(fa1,fa2,nghost,std::forward<F>(f));
}

template <BaseFabType FAB1, BaseFabType FAB2, class F>
requires (amrex::DefinitelyNotHostRunnable<F>::value)
typename FAB1::value_type ReduceMin_host_wrapper (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
                        IntVect const& nghost, F&& f)
{
    amrex::ignore_unused(fa1,fa2,nghost,f);
    amrex::Abort("ReduceMin: Launch Region is off. Device lambda cannot be called by host.");
    return 0;
}
}
/// \endcond

/**
 * \brief Compute the minimum of a functor that touches two FabArrays grown by \p nghost.
 *
 * \param fa1    First FabArray supplying data.
 * \param fa2    Second FabArray supplying data.
 * \param nghost Per-direction ghost cells to include.
 * \param f      Callable invoked as `f(Box const&, Array4<T1 const> const&, Array4<T2 const> const&)`.
 */
template <BaseFabType FAB1, BaseFabType FAB2, class F>
typename FAB1::value_type
ReduceMin (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
           IntVect const& nghost, F&& f)
{
    if (Gpu::inLaunchRegion()) {
        return fudetail::ReduceMF<ReduceOpMin>(fa1,fa2,nghost,std::forward<F>(f));
    } else {
        return fudetail::ReduceMin_host_wrapper(fa1,fa2,nghost,std::forward<F>(f));
    }
}
#else
/**
 * \brief Compute the minimum of a functor that touches two FabArrays grown by \p nghost.
 */
template <BaseFabType FAB1, BaseFabType FAB2, class F>
typename FAB1::value_type
ReduceMin (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
           IntVect const& nghost, F&& f)
{
    return fudetail::ReduceMin_host(fa1,fa2,nghost,std::forward<F>(f));
}
#endif

/**
 * \brief Convenience overload of ReduceMin for three FabArrays with a uniform ghost width.
 */
template <BaseFabType FAB1, BaseFabType FAB2, BaseFabType FAB3, class F>
typename FAB1::value_type
ReduceMin (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2, FabArray<FAB3> const& fa3,
           int nghost, F&& f)
{
    return ReduceMin(fa1, fa2, fa3, IntVect(nghost), std::forward<F>(f));
}

/// \cond DOXYGEN_IGNORE
namespace fudetail {
template <BaseFabType FAB1, BaseFabType FAB2, BaseFabType FAB3, class F>
typename FAB1::value_type
ReduceMin_host (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
                FabArray<FAB3> const& fa3, IntVect const& nghost, F const& f)
{
    using value_type = typename FAB1::value_type;
    value_type r = std::numeric_limits<value_type>::max();

#ifdef AMREX_USE_OMP
#pragma omp parallel reduction(min:r)
#endif
    for (MFIter mfi(fa1,true); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.growntilebox(nghost);
        const auto& arr1 = fa1.const_array(mfi);
        const auto& arr2 = fa2.const_array(mfi);
        const auto& arr3 = fa3.const_array(mfi);
        r = std::min(r, f(bx, arr1, arr2, arr3));
    }

    return r;
}
}
/// \endcond

#ifdef AMREX_USE_GPU
/// \cond DOXYGEN_IGNORE
namespace fudetail {
template <BaseFabType FAB1, BaseFabType FAB2, BaseFabType FAB3, class F>
requires (!amrex::DefinitelyNotHostRunnable<F>::value)
typename FAB1::value_type ReduceMin_host_wrapper (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
                        FabArray<FAB3> const& fa3, IntVect const& nghost, F&& f)
{
    return fudetail::ReduceMin_host(fa1,fa2,fa3,nghost,std::forward<F>(f));
}

template <BaseFabType FAB1, BaseFabType FAB2, BaseFabType FAB3, class F>
requires (amrex::DefinitelyNotHostRunnable<F>::value)
typename FAB1::value_type ReduceMin_host_wrapper (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
                        FabArray<FAB3> const& fa3, IntVect const& nghost, F&& f)
{
    amrex::ignore_unused(fa1,fa2,fa3,nghost,f);
    amrex::Abort("ReduceMin: Launch Region is off. Device lambda cannot be called by host.");
    return 0;
}
}
/// \endcond

/**
 * \brief Compute the minimum of a functor that touches three FabArrays with per-direction ghost cells.
 */
template <BaseFabType FAB1, BaseFabType FAB2, BaseFabType FAB3, class F>
typename FAB1::value_type
ReduceMin (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
           FabArray<FAB3> const& fa3, IntVect const& nghost, F&& f)
{
    if (Gpu::inLaunchRegion()) {
        return fudetail::ReduceMF<ReduceOpMin>(fa1,fa2,fa3,nghost,std::forward<F>(f));
    } else {
        return fudetail::ReduceMin_host_wrapper(fa1,fa2,fa3,nghost,std::forward<F>(f));
    }
}
#else
/**
 * \brief Compute the minimum of a functor that touches three FabArrays with per-direction ghost cells.
 */
template <BaseFabType FAB1, BaseFabType FAB2, BaseFabType FAB3, class F>
typename FAB1::value_type
ReduceMin (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
           FabArray<FAB3> const& fa3, IntVect const& nghost, F&& f)
{
    return fudetail::ReduceMin_host(fa1,fa2,fa3,nghost,std::forward<F>(f));
}
#endif

/**
 * \brief Compute the rank-local maximum of a functor, including \p nghost cells.
 *
 * Only data owned by the calling rank is reduced; no MPI reduction across ranks
 * is performed. On the host, \p f receives a tile box, while in a GPU launch
 * region it receives a one-cell box.
 */
template <BaseFabType FAB, class F>
typename FAB::value_type
ReduceMax (FabArray<FAB> const& fa, int nghost, F&& f)
{
    return ReduceMax(fa, IntVect(nghost), std::forward<F>(f));
}

/// \cond DOXYGEN_IGNORE
namespace fudetail {
template <BaseFabType FAB, class F>
typename FAB::value_type
ReduceMax_host (FabArray<FAB> const& fa, IntVect const& nghost, F const& f)
{
    using value_type = typename FAB::value_type;
    value_type r = std::numeric_limits<value_type>::lowest();

#ifdef AMREX_USE_OMP
#pragma omp parallel reduction(max:r)
#endif
    for (MFIter mfi(fa,true); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.growntilebox(nghost);
        const auto& arr = fa.const_array(mfi);
        r = std::max(r, f(bx, arr));
    }

    return r;
}
}
/// \endcond

#ifdef AMREX_USE_GPU
/// \cond DOXYGEN_IGNORE
namespace fudetail {
template <BaseFabType FAB, class F>
requires (!amrex::DefinitelyNotHostRunnable<F>::value)
typename FAB::value_type ReduceMax_host_wrapper (FabArray<FAB> const& fa, IntVect const& nghost, F&& f)
{
    return ReduceMax_host(fa,nghost,std::forward<F>(f));
}

template <BaseFabType FAB, class F>
requires (amrex::DefinitelyNotHostRunnable<F>::value)
typename FAB::value_type ReduceMax_host_wrapper (FabArray<FAB> const& fa, IntVect const& nghost, F&& f)
{
    amrex::ignore_unused(fa,nghost,f);
    amrex::Abort("ReduceMax: Launch Region is off. Device lambda cannot be called by host.");
    return 0;
}
}
/// \endcond

/**
 * \brief Compute the rank-local maximum of a functor with per-direction ghost widths.
 */
template <BaseFabType FAB, class F>
typename FAB::value_type
ReduceMax (FabArray<FAB> const& fa, IntVect const& nghost, F&& f)
{
    if (Gpu::inLaunchRegion()) {
        return fudetail::ReduceMF<ReduceOpMax>(fa,nghost,std::forward<F>(f));
    } else {
        return fudetail::ReduceMax_host_wrapper(fa,nghost,std::forward<F>(f));
    }
}
#else
/**
 * \brief Compute the rank-local maximum of a functor with per-direction ghost widths.
 */
template <BaseFabType FAB, class F>
typename FAB::value_type
ReduceMax (FabArray<FAB> const& fa, IntVect const& nghost, F&& f)
{
    return fudetail::ReduceMax_host(fa,nghost,std::forward<F>(f));
}
#endif

/**
 * \brief Convenience overload of ReduceMax for two FabArrays with uniform ghost cells.
 */
template <BaseFabType FAB1, BaseFabType FAB2, class F>
typename FAB1::value_type
ReduceMax (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2, int nghost, F&& f)
{
    return ReduceMax(fa1, fa2, IntVect(nghost), std::forward<F>(f));
}

/// \cond DOXYGEN_IGNORE
namespace fudetail {
template <BaseFabType FAB1, BaseFabType FAB2, class F>
typename FAB1::value_type
ReduceMax_host (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
                IntVect const& nghost, F const& f)
{
    using value_type = typename FAB1::value_type;
    value_type r = std::numeric_limits<value_type>::lowest();

#ifdef AMREX_USE_OMP
#pragma omp parallel reduction(max:r)
#endif
    for (MFIter mfi(fa1,true); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.growntilebox(nghost);
        const auto& arr1 = fa1.const_array(mfi);
        const auto& arr2 = fa2.const_array(mfi);
        r = std::max(r, f(bx, arr1, arr2));
    }

    return r;
}
}
/// \endcond

#ifdef AMREX_USE_GPU
/// \cond DOXYGEN_IGNORE
namespace fudetail {
template <BaseFabType FAB1, BaseFabType FAB2, class F>
requires (!amrex::DefinitelyNotHostRunnable<F>::value)
typename FAB1::value_type ReduceMax_host_wrapper (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
                        IntVect const& nghost, F&& f)
{
    return ReduceMax_host(fa1,fa2,nghost,std::forward<F>(f));
}

template <BaseFabType FAB1, BaseFabType FAB2, class F>
requires (amrex::DefinitelyNotHostRunnable<F>::value)
typename FAB1::value_type ReduceMax_host_wrapper (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
                        IntVect const& nghost, F&& f)
{
    amrex::ignore_unused(fa1,fa2,nghost,f);
    amrex::Abort("ReduceMax: Launch Region is off. Device lambda cannot be called by host.");
    return 0;
}
}
/// \endcond

/**
 * \brief Compute the maximum of a functor that touches two FabArrays grown by \p nghost.
 */
template <BaseFabType FAB1, BaseFabType FAB2, class F>
typename FAB1::value_type
ReduceMax (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
           IntVect const& nghost, F&& f)
{
    if (Gpu::inLaunchRegion()) {
        return fudetail::ReduceMF<ReduceOpMax>(fa1,fa2,nghost,std::forward<F>(f));
    } else {
        return fudetail::ReduceMax_host_wrapper(fa1,fa2,nghost,std::forward<F>(f));
    }
}
#else
/**
 * \brief Compute the maximum of a functor that touches two FabArrays grown by \p nghost.
 */
template <BaseFabType FAB1, BaseFabType FAB2, class F>
typename FAB1::value_type
ReduceMax (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
           IntVect const& nghost, F&& f)
{
    return fudetail::ReduceMax_host(fa1,fa2,nghost,std::forward<F>(f));
}
#endif

/**
 * \brief Convenience overload of ReduceMax for three FabArrays with a uniform ghost width.
 */
template <BaseFabType FAB1, BaseFabType FAB2, BaseFabType FAB3, class F>
typename FAB1::value_type
ReduceMax (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2, FabArray<FAB3> const& fa3,
           int nghost, F&& f)
{
    return ReduceMax(fa1, fa2, fa3, IntVect(nghost), std::forward<F>(f));
}

/// \cond DOXYGEN_IGNORE
namespace fudetail {
template <BaseFabType FAB1, BaseFabType FAB2, BaseFabType FAB3, class F>
typename FAB1::value_type
ReduceMax_host (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
                FabArray<FAB3> const& fa3, IntVect const& nghost, F const& f)
{
    using value_type = typename FAB1::value_type;
    value_type r = std::numeric_limits<value_type>::lowest();

#ifdef AMREX_USE_OMP
#pragma omp parallel reduction(max:r)
#endif
    for (MFIter mfi(fa1,true); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.growntilebox(nghost);
        const auto& arr1 = fa1.const_array(mfi);
        const auto& arr2 = fa2.const_array(mfi);
        const auto& arr3 = fa3.const_array(mfi);
        r = std::max(r, f(bx, arr1, arr2, arr3));
    }

    return r;
}
}
/// \endcond

#ifdef AMREX_USE_GPU
/// \cond DOXYGEN_IGNORE
namespace fudetail {
template <BaseFabType FAB1, BaseFabType FAB2, BaseFabType FAB3, class F>
requires (!amrex::DefinitelyNotHostRunnable<F>::value)
typename FAB1::value_type ReduceMax_host_wrapper (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
                        FabArray<FAB3> const& fa3, IntVect const& nghost, F&& f)
{
    return fudetail::ReduceMax_host(fa1,fa2,fa3,nghost,std::forward<F>(f));
}

template <BaseFabType FAB1, BaseFabType FAB2, BaseFabType FAB3, class F>
requires (amrex::DefinitelyNotHostRunnable<F>::value)
typename FAB1::value_type ReduceMax_host_wrapper (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
                        FabArray<FAB3> const& fa3, IntVect const& nghost, F&& f)
{
    amrex::ignore_unused(fa1,fa2,fa3,nghost,f);
    amrex::Abort("ReduceMax: Launch Region is off. Device lambda cannot be called by host.");
    return 0;
}
}
/// \endcond

/**
 * \brief Compute the maximum of a functor that touches three FabArrays with per-direction ghost cells.
 */
template <BaseFabType FAB1, BaseFabType FAB2, BaseFabType FAB3, class F>
typename FAB1::value_type
ReduceMax (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
           FabArray<FAB3> const& fa3, IntVect const& nghost, F&& f)
{
    if (Gpu::inLaunchRegion()) {
        return fudetail::ReduceMF<ReduceOpMax>(fa1,fa2,fa3,nghost,std::forward<F>(f));
    } else {
        return fudetail::ReduceMax_host_wrapper(fa1,fa2,fa3,nghost,std::forward<F>(f));
    }
}
#else
/**
 * \brief Compute the maximum of a functor that touches three FabArrays with per-direction ghost cells.
 */
template <BaseFabType FAB1, BaseFabType FAB2, BaseFabType FAB3, class F>
typename FAB1::value_type
ReduceMax (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
           FabArray<FAB3> const& fa3, IntVect const& nghost, F&& f)
{
    return fudetail::ReduceMax_host(fa1,fa2,fa3,nghost,std::forward<F>(f));
}
#endif

/**
 * \brief Return the logical AND of predicate results over locally owned data.
 *
 * Only data owned by the calling rank is reduced; no MPI reduction across ranks
 * is performed. On the host, \p f receives a tile box, while in a GPU launch
 * region it receives a one-cell box.
 */
template <BaseFabType FAB, class F>
bool
ReduceLogicalAnd (FabArray<FAB> const& fa, int nghost, F&& f)
{
    return ReduceLogicalAnd(fa, IntVect(nghost), std::forward<F>(f));
}

/// \cond DOXYGEN_IGNORE
namespace fudetail {
template <BaseFabType FAB, class F>
bool
ReduceLogicalAnd_host (FabArray<FAB> const& fa, IntVect const& nghost, F const& f)
{
    int r = true;

#ifdef AMREX_USE_OMP
#pragma omp parallel reduction(&&:r)
#endif
    for (MFIter mfi(fa,true); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.growntilebox(nghost);
        const auto& arr = fa.const_array(mfi);
        r = r && f(bx, arr);
    }

    return r;
}
}
/// \endcond

#ifdef AMREX_USE_GPU
/// \cond DOXYGEN_IGNORE
namespace fudetail {
template <BaseFabType FAB, class F>
requires (!amrex::DefinitelyNotHostRunnable<F>::value)
bool ReduceLogicalAnd_host_wrapper (FabArray<FAB> const& fa, IntVect const& nghost, F&& f)
{
    return ReduceLogicalAnd_host(fa,nghost,std::forward<F>(f));
}

template <BaseFabType FAB, class F>
requires (amrex::DefinitelyNotHostRunnable<F>::value)
bool ReduceLogicalAnd_host_wrapper (FabArray<FAB> const& fa, IntVect const& nghost, F&& f)
{
    amrex::ignore_unused(fa,nghost,f);
    amrex::Abort("ReduceLogicalAnd: Launch Region is off. Device lambda cannot be called by host.");
    return false;
}
}
/// \endcond

/**
 * \brief Return the logical AND of predicate results over locally owned data.
 */
template <BaseFabType FAB, class F>
bool
ReduceLogicalAnd (FabArray<FAB> const& fa, IntVect const& nghost, F&& f)
{
    if (Gpu::inLaunchRegion()) {
        return fudetail::ReduceMF<ReduceOpLogicalAnd>(fa,nghost,std::forward<F>(f));
    } else {
        return fudetail::ReduceLogicalAnd_host_wrapper(fa,nghost,std::forward<F>(f));
    }
}
#else
/**
 * \brief Return the logical AND of predicate results over locally owned data.
 */
template <BaseFabType FAB, class F>
bool
ReduceLogicalAnd (FabArray<FAB> const& fa, IntVect const& nghost, F&& f)
{
    return fudetail::ReduceLogicalAnd_host(fa,nghost,std::forward<F>(f));
}
#endif

/**
 * \brief Convenience overload of ReduceLogicalAnd for two FabArrays with uniform ghost cells.
 */
template <BaseFabType FAB1, BaseFabType FAB2, class F>
bool
ReduceLogicalAnd (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
                  int nghost, F&& f)
{
    return ReduceLogicalAnd(fa1, fa2, IntVect(nghost), std::forward<F>(f));
}

/// \cond DOXYGEN_IGNORE
namespace fudetail {
template <BaseFabType FAB1, BaseFabType FAB2, class F>
bool
ReduceLogicalAnd_host (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
                       IntVect const& nghost, F const& f)
{
    int r = true;

#ifdef AMREX_USE_OMP
#pragma omp parallel reduction(&&:r)
#endif
    for (MFIter mfi(fa1,true); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.growntilebox(nghost);
        const auto& arr1 = fa1.const_array(mfi);
        const auto& arr2 = fa2.const_array(mfi);
        r = r && f(bx, arr1, arr2);
    }

    return r;
}
}
/// \endcond

#ifdef AMREX_USE_GPU
/// \cond DOXYGEN_IGNORE
namespace fudetail {
template <BaseFabType FAB1, BaseFabType FAB2, class F>
requires (!amrex::DefinitelyNotHostRunnable<F>::value)
bool ReduceLogicalAnd_host_wrapper (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
                  IntVect const& nghost, F&& f)
{
    return ReduceLogicalAnd_host(fa1,fa2,nghost,std::forward<F>(f));
}

template <BaseFabType FAB1, BaseFabType FAB2, class F>
requires (amrex::DefinitelyNotHostRunnable<F>::value)
bool ReduceLogicalAnd_host_wrapper (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
                               IntVect const& nghost, F&& f)
{
    amrex::ignore_unused(fa1,fa2,nghost,f);
    amrex::Abort("ReduceLogicalAnd: Luanch Region is off. Device lambda cannot be called by host.");
    return false;
}
}
/// \endcond

/**
 * \brief Two-Fab logical AND reduction with per-direction ghost cells.
 */
template <BaseFabType FAB1, BaseFabType FAB2, class F>
bool
ReduceLogicalAnd (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
                  IntVect const& nghost, F&& f)
{
    if (Gpu::inLaunchRegion()) {
        return fudetail::ReduceMF<ReduceOpLogicalAnd>(fa1,fa2,nghost,std::forward<F>(f));
    } else {
        return fudetail::ReduceLogicalAnd_host_wrapper(fa1,fa2,nghost,std::forward<F>(f));
    }
}
#else
/**
 * \brief Two-Fab logical AND reduction with per-direction ghost cells.
 */
template <BaseFabType FAB1, BaseFabType FAB2, class F>
bool
ReduceLogicalAnd (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
                  IntVect const& nghost, F&& f)
{
    return fudetail::ReduceLogicalAnd_host(fa1,fa2,nghost,std::forward<F>(f));
}
#endif

/**
 * \brief Return the logical OR of predicate results over locally owned data.
 *
 * Only data owned by the calling rank is reduced; no MPI reduction across ranks
 * is performed. On the host, \p f receives a tile box, while in a GPU launch
 * region it receives a one-cell box.
 */
template <BaseFabType FAB, class F>
bool
ReduceLogicalOr (FabArray<FAB> const& fa, int nghost, F&& f)
{
    return ReduceLogicalOr(fa, IntVect(nghost), std::forward<F>(f));
}

/// \cond DOXYGEN_IGNORE
namespace fudetail {
template <BaseFabType FAB, class F>
bool
ReduceLogicalOr_host (FabArray<FAB> const& fa, IntVect const& nghost, F const& f)
{
    int r = false;

#ifdef AMREX_USE_OMP
#pragma omp parallel reduction(||:r)
#endif
    for (MFIter mfi(fa,true); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.growntilebox(nghost);
        const auto& arr = fa.const_array(mfi);
        r = r || f(bx, arr);
    }

    return r;
}
}
/// \endcond

#ifdef AMREX_USE_GPU
/// \cond DOXYGEN_IGNORE
namespace fudetail {
template <BaseFabType FAB, class F>
requires (!amrex::DefinitelyNotHostRunnable<F>::value)
bool ReduceLogicalOr_host_wrapper (FabArray<FAB> const& fa, IntVect const& nghost, F&& f)
{
    return ReduceLogicalOr_host(fa,nghost,std::forward<F>(f));
}

template <BaseFabType FAB, class F>
requires (amrex::DefinitelyNotHostRunnable<F>::value)
bool ReduceLogicalOr_host_wrapper (FabArray<FAB> const& fa, IntVect const& nghost, F&& f)
{
    amrex::ignore_unused(fa,nghost,f);
    amrex::Abort("ReduceLogicalOr: Launch Region is off. Device lambda cannot be called by host.");
    return false;
}
}
/// \endcond

/**
 * \brief Return the logical OR of predicate results over locally owned data.
 */
template <BaseFabType FAB, class F>
bool
ReduceLogicalOr (FabArray<FAB> const& fa, IntVect const& nghost, F&& f)
{
    if (Gpu::inLaunchRegion()) {
        return fudetail::ReduceMF<ReduceOpLogicalOr>(fa,nghost,std::forward<F>(f));
    } else {
        return fudetail::ReduceLogicalOr_host_wrapper(fa,nghost,std::forward<F>(f));
    }
}
#else
/**
 * \brief Return the logical OR of predicate results over locally owned data.
 */
template <BaseFabType FAB, class F>
bool
ReduceLogicalOr (FabArray<FAB> const& fa, IntVect const& nghost, F&& f)
{
    return fudetail::ReduceLogicalOr_host(fa,nghost,std::forward<F>(f));
}
#endif

/**
 * \brief Convenience overload of ReduceLogicalOr for two FabArrays with uniform ghost cells.
 */
template <BaseFabType FAB1, BaseFabType FAB2, class F>
bool
ReduceLogicalOr (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
                 int nghost, F&& f)
{
    return ReduceLogicalOr(fa1, fa2, IntVect(nghost), std::forward<F>(f));
}

/// \cond DOXYGEN_IGNORE
namespace fudetail {
template <BaseFabType FAB1, BaseFabType FAB2, class F>
bool
ReduceLogicalOr_host (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
                      IntVect const& nghost, F const& f)
{
    int r = false;

#ifdef AMREX_USE_OMP
#pragma omp parallel reduction(||:r)
#endif
    for (MFIter mfi(fa1,true); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.growntilebox(nghost);
        const auto& arr1 = fa1.const_array(mfi);
        const auto& arr2 = fa2.const_array(mfi);
        r = r || f(bx, arr1, arr2);
    }

    return r;
}
}
/// \endcond

#ifdef AMREX_USE_GPU
/// \cond DOXYGEN_IGNORE
namespace fudetail {
template <BaseFabType FAB1, BaseFabType FAB2, class F>
requires (!amrex::DefinitelyNotHostRunnable<F>::value)
bool ReduceLogicalOr_host_wrapper (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
                 IntVect const& nghost, F&& f)
{
    return fudetail::ReduceLogicalOr_host(fa1,fa2,nghost,std::forward<F>(f));
}

template <BaseFabType FAB1, BaseFabType FAB2, class F>
requires (amrex::DefinitelyNotHostRunnable<F>::value)
bool ReduceLogicalOr_host_wrapper (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
                              IntVect const& nghost, F&& f)
{
    amrex::ignore_unused(fa1,fa2,nghost,f);
    amrex::Abort("ReeuceLogicalOr: Launch Region is off. Device lambda cannot be called by host.");
    return false;
}
}
/// \endcond

/**
 * \brief Two-Fab logical OR reduction with per-direction ghost cells.
 */
template <BaseFabType FAB1, BaseFabType FAB2, class F>
bool
ReduceLogicalOr (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
                 IntVect const& nghost, F&& f)
{
    if (Gpu::inLaunchRegion()) {
        return fudetail::ReduceMF<ReduceOpLogicalOr>(fa1,fa2,nghost,std::forward<F>(f));
    } else {
        return fudetail::ReduceLogicalOr_host_wrapper(fa1,fa2,nghost,std::forward<F>(f));
    }
}
#else
/**
 * \brief Two-Fab logical OR reduction with per-direction ghost cells.
 */
template <BaseFabType FAB1, BaseFabType FAB2, class F>
bool
ReduceLogicalOr (FabArray<FAB1> const& fa1, FabArray<FAB2> const& fa2,
                 IntVect const& nghost, F&& f)
{
    return fudetail::ReduceLogicalOr_host(fa1,fa2,nghost,std::forward<F>(f));
}
#endif

/**
 * \brief Print the value(s) stored at a specific cell of a FabArray.
 *
 * \param mf    FabArray inspected.
 * \param cell  Cell index to read.
 * \param comp  Component to print, or -1 to dump every component.
 * \param ng    Extra grow cells to include when finding FABs that contain \p cell.
 */
template <BaseFabType FAB>
void
printCell (FabArray<FAB> const& mf, const IntVect& cell, int comp = -1,
           const IntVect& ng = IntVect::TheZeroVector())
{
    for (MFIter mfi(mf); mfi.isValid(); ++mfi)
    {
        const Box& bx = amrex::grow(mfi.validbox(), ng);
        if (bx.contains(cell)) {
            int n = (comp >= 0) ? 1 : mf.nComp();
            auto const& fab = mf.const_array(mfi);
            Gpu::PinnedVector<typename FAB::value_type> pv(n);
            auto* dp = pv.data();
            auto f = [=] AMREX_GPU_HOST_DEVICE ()
                {
                    if (comp >= 0) {
                        *dp = fab(cell, comp);
                    } else {
                        for (int i = 0; i < n; ++i) {
                            dp[i] = fab(cell,i);
                        }
                    }
                };

#ifdef AMREX_USE_GPU
            if (mf.arena()->isManaged() || mf.arena()->isDevice()) {
                amrex::single_task(f);
                Gpu::streamSynchronize();
            } else
#endif
            {
                f();
            }

            if (comp >= 0) {
                amrex::AllPrint().SetPrecision(17) << " At cell " << cell << " in Box " << bx
                                                   << ": " << *dp << '\n';
            } else {
                std::ostringstream ss;
                ss.precision(17);
                for (int i = 0; i < n-1; ++i)
                {
                    ss << dp[i] << ", ";
                }
                ss << dp[n-1];
                amrex::AllPrint() << " At cell " << cell << " in Box " << bx
                                  << ": " << ss.view() << '\n';
            }
        }
    }
}

/**
 * \brief Swap a component subset (with uniform ghost cells) between two FabArrays.
 *
 * \param dst      Destination FabArray whose components will be exchanged.
 * \param src      Source FabArray providing the other half of the exchange.
 * \param srccomp  Starting component in \p src.
 * \param dstcomp  Starting component in \p dst.
 * \param numcomp  Number of components to swap.
 * \param nghost   Uniform ghost width involved in the exchange.
 */
template <BaseFabType FAB>
void
Swap (FabArray<FAB>& dst, FabArray<FAB>& src, int srccomp, int dstcomp, int numcomp, int nghost)
{
    Swap(dst,src,srccomp,dstcomp,numcomp,IntVect(nghost));
}

/**
 * \brief Swap a component subset (with per-direction ghost cells) between two FabArrays.
 *
 * \param dst      Destination FabArray whose components will be exchanged.
 * \param src      Source FabArray providing the other half of the exchange.
 * \param srccomp  Starting component in \p src.
 * \param dstcomp  Starting component in \p dst.
 * \param numcomp  Number of components to swap.
 * \param nghost   Per-direction ghost width involved in the exchange.
 */
template <BaseFabType FAB>
void
Swap (FabArray<FAB>& dst, FabArray<FAB>& src, int srccomp, int dstcomp, int numcomp, const IntVect& nghost)
{
    // We can take a shortcut and do a std::swap if we're swapping all of the data
    // and they are allocated in the same Arena.

    bool explicit_swap = true;

    if (srccomp == dstcomp && dstcomp == 0 && numcomp == src.nComp() &&
        src.nComp() == dst.nComp() &&
        src.nGrowVect() == nghost && src.nGrowVect() == dst.nGrowVect() &&
        src.arena() == dst.arena() && src.hasEBFabFactory() == dst.hasEBFabFactory()) {
        explicit_swap = false;
        // A fab that does not own its data is an alias. Swapping the objects
        // would not swap the data it refers to.
        for (int K : dst.IndexArray()) {
            if ((dst.defined(K) && dst[K].nBytesOwned() == 0) ||
                (src.defined(K) && src[K].nBytesOwned() == 0)) {
                explicit_swap = true;
            }
        }
    }

    if (!explicit_swap) {

        std::swap(dst, src);

    } else {
#ifdef AMREX_USE_GPU
        if (Gpu::inLaunchRegion() && dst.isFusingCandidate()) {
            auto const& dstma = dst.arrays();
            auto const& srcma = src.arrays();
            ParallelFor(dst, nghost, numcomp,
            [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
            {
                const auto tmp                 = dstma[box_no](i,j,k,n+dstcomp);
                dstma[box_no](i,j,k,n+dstcomp) = srcma[box_no](i,j,k,n+srccomp);
                srcma[box_no](i,j,k,n+srccomp) = tmp;
            });
            Gpu::streamSyncUnlessNoSync();
        } else
#endif
        {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
            for (MFIter mfi(dst,TilingIfNotGPU()); mfi.isValid(); ++mfi)
            {
                const Box& bx = mfi.growntilebox(nghost);
                if (bx.ok()) {
                    auto sfab = src.array(mfi);
                    auto dfab = dst.array(mfi);
                    AMREX_HOST_DEVICE_PARALLEL_FOR_4D( bx, numcomp, i, j, k, n,
                    {
                        const auto tmp        = dfab(i,j,k,n+dstcomp);
                        dfab(i,j,k,n+dstcomp) = sfab(i,j,k,n+srccomp);
                        sfab(i,j,k,n+srccomp) = tmp;
                    });
                }
            }
        }
    }
}

//! Apply `dst(dstcomp+n) -= src(srccomp+n)` using a uniform ghost width.
template <BaseFabType FAB>
void
Subtract (FabArray<FAB>& dst, FabArray<FAB> const& src, int srccomp, int dstcomp, int numcomp, int nghost)
{
    Subtract(dst,src,srccomp,dstcomp,numcomp,IntVect(nghost));
}

//! Apply `dst(dstcomp+n) -= src(srccomp+n)` using per-direction ghost widths.
template <BaseFabType FAB>
void
Subtract (FabArray<FAB>& dst, FabArray<FAB> const& src, int srccomp, int dstcomp, int numcomp, const IntVect& nghost)
{
#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && dst.isFusingCandidate()) {
        auto const& dstfa = dst.arrays();
        auto const& srcfa = src.const_arrays();
        ParallelFor(dst, nghost, numcomp,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
        {
            dstfa[box_no](i,j,k,n+dstcomp) -= srcfa[box_no](i,j,k,n+srccomp);
        });
        Gpu::streamSyncUnlessNoSync();
    } else
#endif
    {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(dst,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.growntilebox(nghost);
            if (bx.ok())
            {
                auto const srcFab = src.array(mfi);
                auto       dstFab = dst.array(mfi);
                AMREX_HOST_DEVICE_PARALLEL_FOR_4D( bx, numcomp, i, j, k, n,
                {
                    dstFab(i,j,k,n+dstcomp) -= srcFab(i,j,k,n+srccomp);
                });
            }
        }
    }
}


//! Apply `dst(dstcomp+n) *= src(srccomp+n)` using a uniform ghost width.
template <BaseFabType FAB>
void
Multiply (FabArray<FAB>& dst, FabArray<FAB> const& src, int srccomp, int dstcomp, int numcomp, int nghost)
{
    Multiply(dst,src,srccomp,dstcomp,numcomp,IntVect(nghost));
}

//! Apply `dst(dstcomp+n) *= src(srccomp+n)` using per-direction ghost widths.
template <BaseFabType FAB>
void
Multiply (FabArray<FAB>& dst, FabArray<FAB> const& src, int srccomp, int dstcomp, int numcomp, const IntVect& nghost)
{
#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && dst.isFusingCandidate()) {
        auto const& dstfa = dst.arrays();
        auto const& srcfa = src.const_arrays();
        ParallelFor(dst, nghost, numcomp,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
        {
            dstfa[box_no](i,j,k,n+dstcomp) *= srcfa[box_no](i,j,k,n+srccomp);
        });
        Gpu::streamSyncUnlessNoSync();
    } else
#endif
    {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(dst,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.growntilebox(nghost);
            if (bx.ok())
            {
                auto const srcFab = src.array(mfi);
                auto       dstFab = dst.array(mfi);
                AMREX_HOST_DEVICE_PARALLEL_FOR_4D( bx, numcomp, i, j, k, n,
                {
                    dstFab(i,j,k,n+dstcomp) *= srcFab(i,j,k,n+srccomp);
                });
            }
        }
    }
}


//! Apply `dst(dstcomp+n) /= src(srccomp+n)` using a uniform ghost width.
template <BaseFabType FAB>
void
Divide (FabArray<FAB>& dst, FabArray<FAB> const& src, int srccomp, int dstcomp, int numcomp, int nghost)
{
    Divide(dst,src,srccomp,dstcomp,numcomp,IntVect(nghost));
}

//! Apply `dst(dstcomp+n) /= src(srccomp+n)` using per-direction ghost widths.
template <BaseFabType FAB>
void
Divide (FabArray<FAB>& dst, FabArray<FAB> const& src, int srccomp, int dstcomp, int numcomp, const IntVect& nghost)
{
#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && dst.isFusingCandidate()) {
        auto const& dstfa = dst.arrays();
        auto const& srcfa = src.const_arrays();
        ParallelFor(dst, nghost, numcomp,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
        {
            dstfa[box_no](i,j,k,n+dstcomp) /= srcfa[box_no](i,j,k,n+srccomp);
        });
        Gpu::streamSyncUnlessNoSync();
    } else
#endif
    {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(dst,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.growntilebox(nghost);
            if (bx.ok())
            {
                auto const srcFab = src.array(mfi);
                auto       dstFab = dst.array(mfi);
                AMREX_HOST_DEVICE_PARALLEL_FOR_4D( bx, numcomp, i, j, k, n,
                {
                    dstFab(i,j,k,n+dstcomp) /= srcFab(i,j,k,n+srccomp);
                });
            }
        }
    }
}

//! Replace selected components by their absolute values using a uniform ghost width.
template <BaseFabType FAB>
void
Abs (FabArray<FAB>& fa, int icomp, int numcomp, int nghost)
{
    Abs(fa,icomp,numcomp,IntVect(nghost));
}

//! Replace selected components by their absolute values using per-direction ghost widths.
template <BaseFabType FAB>
void
Abs (FabArray<FAB>& fa, int icomp, int numcomp, const IntVect& nghost)
{
#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && fa.isFusingCandidate()) {
        auto const& fabarr = fa.arrays();
        ParallelFor(fa, nghost, numcomp,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
        {
            fabarr[box_no](i,j,k,n+icomp) = std::abs(fabarr[box_no](i,j,k,n+icomp));
        });
        Gpu::streamSyncUnlessNoSync();
    } else
#endif
    {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(fa,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.growntilebox(nghost);
            if (bx.ok())
            {
                auto const& fab = fa.array(mfi);
                AMREX_HOST_DEVICE_PARALLEL_FOR_4D( bx, numcomp, i, j, k, n,
                {
                    fab(i,j,k,n+icomp) = std::abs(fab(i,j,k,n+icomp));
                });
            }
        }
    }
}

/**
 * \brief Request that managed-memory FAB data be prefetched to the host, where
 *        supported.
 *
 * \param fa          FabArray whose local FABs are prefetched.
 * \param synchronous Whether MFIter synchronizes before returning.
 */
template <BaseFabType FAB>
void
prefetchToHost (FabArray<FAB> const& fa, const bool synchronous = true)
{
#ifdef AMREX_USE_GPU
    if (fa.arena()->isManaged()) {
        for (MFIter mfi(fa, MFItInfo().SetDeviceSync(synchronous)); mfi.isValid(); ++mfi) {
            fa.prefetchToHost(mfi);
        }
    }
#else
    amrex::ignore_unused(fa,synchronous);
#endif
}

/**
 * \brief Request that managed-memory FAB data be prefetched to the device,
 *        where supported.
 *
 * \param fa          FabArray whose local FABs are prefetched.
 * \param synchronous Whether MFIter synchronizes before returning.
 */
template <BaseFabType FAB>
void
prefetchToDevice (FabArray<FAB> const& fa, const bool synchronous = true)
{
#ifdef AMREX_USE_GPU
    if (fa.arena()->isManaged()) {
        for (MFIter mfi(fa, MFItInfo().SetDeviceSync(synchronous)); mfi.isValid(); ++mfi) {
            fa.prefetchToDevice(mfi);
        }
    }
#else
    amrex::ignore_unused(fa,synchronous);
#endif
}


/**
 * \brief Synchronize shared nodal values using an owner mask.
 *
 * Masked-out values are cleared before values selected by \p msk are copied
 * to overlapping points. Cell-centered data are unchanged.
 */
template <BaseFabType FAB, BaseFabType IFAB>
void
OverrideSync (FabArray<FAB> & fa, FabArray<IFAB> const& msk, const Periodicity& period)
{
    BL_PROFILE("OverrideSync()");

    if (fa.ixType().cellCentered()) { return; }

    [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};
    OverrideSync_nowait(fa, msk, period);
    OverrideSync_finish(fa);
}


//! Start the masked OverrideSync operation; call OverrideSync_finish() to complete it.
template <BaseFabType FAB, BaseFabType IFAB>
void
OverrideSync_nowait (FabArray<FAB> & fa, FabArray<IFAB> const& msk, const Periodicity& period)
{
    BL_PROFILE("OverrideSync_nowait()");
    AMREX_ASSERT_WITH_MESSAGE(!fa.os_temp, "OverrideSync_nowait() called when already in progress.");

    if (fa.ixType().cellCentered()) { return; }

    // By default this waits at the end, so that the caller may free the mask.
    [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};

    const int ncomp = fa.nComp();

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && fa.isFusingCandidate()) {
        auto const&  fabarr = fa.arrays();
        auto const& ifabarr = msk.const_arrays();
        ParallelFor(fa, IntVect(0), ncomp,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
        {
            if (!ifabarr[box_no](i,j,k)) { fabarr[box_no](i,j,k,n) = 0; }
        });
    } else
#endif
    {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(fa,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.tilebox();
            auto fab = fa.array(mfi);
            auto const ifab = msk.array(mfi);
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D( bx, ncomp, i, j, k, n,
            {
                if (!ifab(i,j,k)) { fab(i,j,k,n) = 0; }
            });
        }
    }

    fa.os_temp = std::make_unique< FabArray<FAB> > ( fa.boxArray(), fa.DistributionMap(),
                                                     ncomp, 0,
                                                     MFInfo().SetArena(The_Async_Arena()),
                                                     fa.Factory() );
    fa.os_temp->setVal(0);
    fa.os_temp->ParallelCopy_nowait(fa, period, FabArrayBase::ADD);
}

//! Finish the current masked OverrideSync_nowait() operation.
template <BaseFabType FAB>
void
OverrideSync_finish (FabArray<FAB> & fa)
{
    BL_PROFILE("OverrideSync_finish()");

    if (fa.ixType().cellCentered()) { return; }

    [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};
    fa.os_temp->ParallelCopy_finish();
    amrex::Copy(fa, *(fa.os_temp), 0, 0, fa.nComp(), 0);

    fa.os_temp.reset();
}

//! Copy selected components of each local FAB, ghost cells included, device-to-host
template <BaseFabType FAB>
void
dtoh_memcpy (FabArray<FAB>& dst, FabArray<FAB> const& src,
             int scomp, int dcomp, int ncomp)
{
    AMREX_ASSERT(isMFIterSafe(dst, src));
    AMREX_ASSERT(dst.nGrowVect() == src.nGrowVect());
#ifdef AMREX_USE_GPU
    for (MFIter mfi(dst); mfi.isValid(); ++mfi) {
        void* pdst = dst[mfi].dataPtr(dcomp);
        void const* psrc = src[mfi].dataPtr(scomp);
        Gpu::dtoh_memcpy_async(pdst, psrc, dst[mfi].nBytes(mfi.fabbox(), ncomp));
    }
#else
    Copy(dst, src, scomp, dcomp, ncomp, dst.nGrowVect());
#endif
}

//! Copy all components of each local FAB, ghost cells included, device-to-host
template <BaseFabType FAB>
void
dtoh_memcpy (FabArray<FAB>& dst, FabArray<FAB> const& src)
{
    dtoh_memcpy(dst, src, 0, 0, dst.nComp());
}

//! Copy selected components of each local FAB, ghost cells included, host-to-device
template <BaseFabType FAB>
void
htod_memcpy (FabArray<FAB>& dst, FabArray<FAB> const& src,
             int scomp, int dcomp, int ncomp)
{
    AMREX_ASSERT(isMFIterSafe(dst, src));
    AMREX_ASSERT(dst.nGrowVect() == src.nGrowVect());
#ifdef AMREX_USE_GPU
    for (MFIter mfi(dst); mfi.isValid(); ++mfi) {
        void* pdst = dst[mfi].dataPtr(dcomp);
        void const* psrc = src[mfi].dataPtr(scomp);
        Gpu::htod_memcpy_async(pdst, psrc, dst[mfi].nBytes(mfi.fabbox(), ncomp));
    }
#else
    Copy(dst, src, scomp, dcomp, ncomp, dst.nGrowVect());
#endif
}

//! Copy all components of each local FAB, ghost cells included, host-to-device
template <BaseFabType FAB>
void
htod_memcpy (FabArray<FAB>& dst, FabArray<FAB> const& src)
{
    htod_memcpy(dst, src, 0, 0, dst.nComp());
}

/**
 * \brief Return the index of an arbitrary cell at which component \p comp equals \p value.
 *
 * Only data owned by the calling rank is searched, including \p nghost ghost
 * cells; no MPI communication is performed. If no match is found, the returned
 * IntVect is IntVect::TheMinVector().
 */
template <BaseFabType FAB>
IntVect
indexFromValue (FabArray<FAB> const& mf, int comp, IntVect const& nghost,
                typename FAB::value_type value)
{
    IntVect loc = IntVect::TheMinVector();

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion())
    {
        constexpr int nofind = std::numeric_limits<int>::lowest();
        amrex::Gpu::Buffer<int> aa({0,AMREX_D_DECL(nofind,nofind,nofind)});
        int* p = aa.data();
        // This is a device ptr to 1+AMREX_SPACEDIM ints.  The first is zero
        // and used as an atomic bool.  The others hold the intvect and start
        // at the lowest int so that they stay TheMinVector if there is no
        // match.
        if (mf.isFusingCandidate()) {
            auto const& ma = mf.const_arrays();
            ParallelFor(mf, nghost, [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
            {
                int* flag = p;
                if (*flag == 0) {
                    if (ma[box_no](i,j,k,comp) == value) {
                        if (Gpu::Atomic::Exch(flag,1) == 0) {
                            AMREX_D_TERM(p[1] = i;,
                                         p[2] = j;,
                                         p[3] = k;);
                        }
                    }
                }
            });
        } else {
            // The result is read on the host below, so the streams used by
            // MFIter must be synchronized even inside a NoSyncRegion.
            for (MFIter mfi(mf,MFItInfo().SetDeviceSync(true)); mfi.isValid(); ++mfi) {
                const Box& bx = amrex::grow(mfi.validbox(), nghost);
                auto const& arr = mf.const_array(mfi);
                amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    int* flag = p;
                    if (*flag == 0) {
                        if (arr(i,j,k,comp) == value) {
                            if (Gpu::Atomic::Exch(flag,1) == 0) {
                                AMREX_D_TERM(p[1] = i;,
                                             p[2] = j;,
                                             p[3] = k;);
                            }
                        }
                    }
                });
            }
        }
        int const* tmp = aa.copyToHost();
        AMREX_D_TERM(loc[0] = tmp[1];,
                     loc[1] = tmp[2];,
                     loc[2] = tmp[3];);
    }
    else
#endif
    {
        bool f = false;
#ifdef AMREX_USE_OMP
#pragma omp parallel
#endif
        {
            IntVect priv_loc = IntVect::TheMinVector();
            for (MFIter mfi(mf,true); mfi.isValid(); ++mfi)
            {
                const Box& bx = mfi.growntilebox(nghost);
                auto const& fab = mf.const_array(mfi);
                AMREX_LOOP_3D(bx, i, j, k,
                {
                    if (fab(i,j,k,comp) == value) {
                        priv_loc = IntVect(AMREX_D_DECL(i,j,k));
                    }
                });
            }

            if (priv_loc.allGT(IntVect::TheMinVector())) {
                bool old;
// we should be able to test on _OPENMP < 201107 for capture (version 3.1)
// but we must work around a bug in gcc < 4.9
// And, with NVHPC 21.9 to <23.1, we saw an ICE with the atomic capture (NV bug: #3390723)
#if defined(AMREX_USE_OMP) && defined(_OPENMP) && (_OPENMP < 201307 || (defined(__NVCOMPILER) && __NVCOMPILER_MAJOR__ < 23)) // OpenMP 4.0
#pragma omp critical (amrex_indexfromvalue)
#elif defined(AMREX_USE_OMP)
#pragma omp atomic capture
#endif
                {
                    old = f;
                    f = true;
                }

                if (old == false) { loc = priv_loc; }
            }
        }
    }

    return loc;
}

/**
 * \brief Compute dot products of two FabArrays
 *
 * \param x      first FabArray
 * \param xcomp  starting component of x
 * \param y      second FabArray
 * \param ycomp  starting component of y
 * \param ncomp  number of components
 * \param nghost number of ghost cells
 * \param local  If true, MPI communication is skipped.
 */
template <BaseFabType FAB>
typename FAB::value_type
Dot (FabArray<FAB> const& x, int xcomp, FabArray<FAB> const& y, int ycomp, int ncomp,
     IntVect const& nghost, bool local = false)
{
    BL_ASSERT(x.boxArray() == y.boxArray());
    BL_ASSERT(x.DistributionMap() == y.DistributionMap());
    BL_ASSERT(x.nGrowVect().allGE(nghost) && y.nGrowVect().allGE(nghost));

    BL_PROFILE("amrex::Dot()");

    using T = typename FAB::value_type;
    auto sm = T(0.0);
#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion())
#endif
    {
        auto const& xma = x.const_arrays();
        auto const& yma = y.const_arrays();
        sm = ParReduce(TypeList<ReduceOpSum>{}, TypeList<T>{}, x, nghost, ncomp,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept -> GpuTuple<T>
        {
            return xma[box_no](i,j,k,xcomp+n) * yma[box_no](i,j,k,ycomp+n);
        });
    }
#ifdef AMREX_USE_GPU
    else {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (!system::regtest_reduction) reduction(+:sm)
#endif
        for (MFIter mfi(x,true); mfi.isValid(); ++mfi)
        {
            Box const& bx = mfi.growntilebox(nghost);
            auto const& xfab = x.const_array(mfi);
            auto const& yfab = y.const_array(mfi);
            AMREX_LOOP_4D(bx, ncomp, i, j, k, n,
            {
                sm += xfab(i,j,k,xcomp+n) * yfab(i,j,k,ycomp+n);
            });
        }
    }
#endif

    if (!local) {
        ParallelAllReduce::Sum(sm, ParallelContext::CommunicatorSub());
    }

    return sm;
}

/**
 * \brief Compute dot product of FabArray with itself
 *
 * \param x      FabArray
 * \param xcomp  starting component of x
 * \param ncomp  number of components
 * \param nghost number of ghost cells
 * \param local  If true, MPI communication is skipped.
 */
template <BaseFabType FAB>
typename FAB::value_type
Dot (FabArray<FAB> const& x, int xcomp, int ncomp, IntVect const& nghost, bool local = false)
{
    BL_ASSERT(x.nGrowVect().allGE(nghost));

    BL_PROFILE("amrex::Dot()");

    using T = typename FAB::value_type;
    auto sm = T(0.0);
#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion())
#endif
    {
        auto const& xma = x.const_arrays();
        sm = ParReduce(TypeList<ReduceOpSum>{}, TypeList<T>{}, x, nghost, ncomp,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept -> GpuTuple<T>
        {
            auto v = xma[box_no](i,j,k,xcomp+n);
            return v*v;
        });
    }
#ifdef AMREX_USE_GPU
    else {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (!system::regtest_reduction) reduction(+:sm)
#endif
        for (MFIter mfi(x,true); mfi.isValid(); ++mfi)
        {
            Box const& bx = mfi.growntilebox(nghost);
            auto const& xfab = x.const_array(mfi);
            AMREX_LOOP_4D(bx, ncomp, i, j, k, n,
            {
                auto v = xfab(i,j,k,xcomp+n);
                sm += v*v;
            });
        }
    }
#endif

    if (!local) {
        ParallelAllReduce::Sum(sm, ParallelContext::CommunicatorSub());
    }

    return sm;
}

/**
 * \brief Compute weighted dot product of two FabArrays
 *
 * The mask is a weight, not a boolean.  The result is the sum of
 * `mask * x * y` over the region, so weights other than 0 and 1 are
 * meaningful; the nodal solvers, for example, use a mask of 1/2 on Neumann
 * domain boundaries.  A cell whose weight is zero contributes nothing.  The
 * mask may be an integer or a floating-point FabArray; its values are
 * converted to the value type of \p x.
 *
 * \param mask   weight of each cell
 * \param x      first FabArray
 * \param xcomp  starting component of x
 * \param y      second FabArray
 * \param ycomp  starting component of y
 * \param ncomp  number of components
 * \param nghost number of ghost cells
 * \param local  If true, MPI communication is skipped.
 */
template <BaseFabType MFAB, BaseFabType FAB>
typename FAB::value_type
Dot (FabArray<MFAB> const& mask, FabArray<FAB> const& x, int xcomp,
     FabArray<FAB> const& y, int ycomp, int ncomp, IntVect const& nghost,
     bool local = false)
{
    BL_ASSERT(x.boxArray() == y.boxArray() && x.boxArray() == mask.boxArray());
    BL_ASSERT(x.DistributionMap() == y.DistributionMap() && x.DistributionMap() == mask.DistributionMap());
    BL_ASSERT(x.nGrowVect().allGE(nghost) && y.nGrowVect().allGE(nghost) &&
              mask.nGrowVect().allGE(nghost));

    BL_PROFILE("amrex::Dot()");

    using T = typename FAB::value_type;
    auto sm = T(0.0);
#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion())
#endif
    {
        auto const& mma = mask.const_arrays();
        auto const& xma = x.const_arrays();
        auto const& yma = y.const_arrays();
        sm = ParReduce(TypeList<ReduceOpSum>{}, TypeList<T>{}, x, nghost, ncomp,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept -> GpuTuple<T>
        {
            auto m = T(mma[box_no](i,j,k));
#ifdef AMREX_USE_GPU
            return (m != 0) ? m * xma[box_no](i,j,k,xcomp+n) * yma[box_no](i,j,k,ycomp+n) : T(0.0);
#else // unconditional loads so that the loop vectorizes; zero masked
      // values before any arithmetic, which could trap on garbage
            auto xv = xma[box_no](i,j,k,xcomp+n);
            auto yv = yma[box_no](i,j,k,ycomp+n);
            xv = (m != 0) ? xv : T(0.0);
            yv = (m != 0) ? yv : T(0.0);
            return m*xv*yv;
#endif
        });
    }
#ifdef AMREX_USE_GPU
    else {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (!system::regtest_reduction) reduction(+:sm)
#endif
        for (MFIter mfi(x,true); mfi.isValid(); ++mfi)
        {
            Box const& bx = mfi.growntilebox(nghost);
            auto const& mfab = mask.const_array(mfi);
            auto const& xfab = x.const_array(mfi);
            auto const& yfab = y.const_array(mfi);
            AMREX_LOOP_4D(bx, ncomp, i, j, k, n,
            {
                auto m = T(mfab(i,j,k));
                sm += m * xfab(i,j,k,xcomp+n) * yfab(i,j,k,ycomp+n);
            });
        }
    }
#endif

    if (!local) {
        ParallelAllReduce::Sum(sm, ParallelContext::CommunicatorSub());
    }

    return sm;
}

/**
 * \brief Compute weighted dot product of a FabArray with itself
 *
 * The mask is a weight, not a boolean.  The result is the sum of
 * `mask * x * x` over the region.  See the two-FabArray overload above for
 * details.
 *
 * \param mask   weight of each cell
 * \param x      FabArray
 * \param xcomp  starting component of x
 * \param ncomp  number of components
 * \param nghost number of ghost cells
 * \param local  If true, MPI communication is skipped.
 */
template <BaseFabType MFAB, BaseFabType FAB>
typename FAB::value_type
Dot (FabArray<MFAB> const& mask, FabArray<FAB> const& x, int xcomp, int ncomp,
     IntVect const& nghost, bool local = false)
{
    BL_ASSERT(x.boxArray() == mask.boxArray());
    BL_ASSERT(x.DistributionMap() == mask.DistributionMap());
    BL_ASSERT(x.nGrowVect().allGE(nghost) && mask.nGrowVect().allGE(nghost));

    BL_PROFILE("amrex::Dot()");

    using T = typename FAB::value_type;
    auto sm = T(0.0);
#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion())
#endif
    {
        auto const& mma = mask.const_arrays();
        auto const& xma = x.const_arrays();
        sm = ParReduce(TypeList<ReduceOpSum>{}, TypeList<T>{}, x, nghost, ncomp,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept -> GpuTuple<T>
        {
            auto m = T(mma[box_no](i,j,k));
#ifdef AMREX_USE_GPU
            if (m != 0) {
                auto v = xma[box_no](i,j,k,xcomp+n);
                return m*v*v;
            } else {
                return T(0.0);
            }
#else // see Dot(mask, x, y) above
            auto v = xma[box_no](i,j,k,xcomp+n);
            v = (m != 0) ? v : T(0.0);
            return m*v*v;
#endif
        });
    }
#ifdef AMREX_USE_GPU
    else {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (!system::regtest_reduction) reduction(+:sm)
#endif
        for (MFIter mfi(x,true); mfi.isValid(); ++mfi)
        {
            Box const& bx = mfi.growntilebox(nghost);
            auto const& mfab = mask.const_array(mfi);
            auto const& xfab = x.const_array(mfi);
            AMREX_LOOP_4D(bx, ncomp, i, j, k, n,
            {
                auto m = T(mfab(i,j,k));
                auto v = xfab(i,j,k,xcomp+n);
                sm += m*v*v;
            });
        }
    }
#endif

    if (!local) {
        ParallelAllReduce::Sum(sm, ParallelContext::CommunicatorSub());
    }

    return sm;
}

//! dst = val
template <MultiFabLike MF>
void setVal (MF& dst, typename MF::value_type val)
{
    dst.setVal(val);
}

//! dst = val in ghost cells.
template <MultiFabLike MF>
void setBndry (MF& dst, typename MF::value_type val, int scomp, int ncomp)
{
    dst.setBndry(val, scomp, ncomp);
}

//! dst *= val
template <MultiFabLike MF>
void Scale (MF& dst, typename MF::value_type val, int scomp, int ncomp, int nghost)
{
    dst.mult(val, scomp, ncomp, nghost);
}

//! dst = src
template <MultiFabLike DMF, MultiFabLike SMF>
void LocalCopy (DMF& dst, SMF const& src, int scomp, int dcomp,
                int ncomp, IntVect const& nghost)
{
    amrex::Copy(dst, src, scomp, dcomp, ncomp, nghost);
}

//! dst += src
template <MultiFabLike MF>
void LocalAdd (MF& dst, MF const& src, int scomp, int dcomp,
               int ncomp, IntVect const& nghost)
{
    amrex::Add(dst, src, scomp, dcomp, ncomp, nghost);
}

//! dst += a * src
template <MultiFabLike MF>
void Saxpy (MF& dst, typename MF::value_type a, MF const& src, int scomp, int dcomp,
            int ncomp, IntVect const& nghost)
{
    MF::Saxpy(dst, a, src, scomp, dcomp, ncomp, nghost);
}

//! dst = src + a * dst
template <MultiFabLike MF>
void Xpay (MF& dst, typename MF::value_type a, MF const& src, int scomp, int dcomp,
           int ncomp, IntVect const& nghost)
{
    MF::Xpay(dst, a, src, scomp, dcomp, ncomp, nghost);
}

//! dst += a_saxpy * src_saxpy followed by dst = src_xpay + a_xpay * dst
template <MultiFabLike MF>
void Saxpy_Xpay (MF& dst, typename MF::value_type a_saxpy, MF const& src_saxpy,
                 typename MF::value_type a_xpay, MF const& src_xpay, int scomp, int dcomp,
                 int ncomp, IntVect const& nghost)
{
    MF::Saxpy_Xpay(dst, a_saxpy, src_saxpy, a_xpay, src_xpay, scomp, dcomp, ncomp, nghost);
}

//! dst1 += a1 * src1 followed by dst2 += a2 * src2
template <MultiFabLike MF>
void Saxpy_Saxpy (MF& dst1, typename MF::value_type a1, MF const& src1,
                  MF& dst2, typename MF::value_type a2, MF const& src2, int scomp, int dcomp,
                  int ncomp, IntVect const& nghost)
{
    MF::Saxpy_Saxpy(dst1, a1, src1, dst2, a2, src2, scomp, dcomp, ncomp, nghost);
}

//! dst1 += a1 * dst2 followed by dst2 += a2 * src
template <MultiFabLike MF>
void Saypy_Saxpy (MF& dst1, typename MF::value_type a1,
                  MF& dst2, typename MF::value_type a2, MF const& src, int scomp, int dcomp,
                  int ncomp, IntVect const& nghost)
{
    MF::Saypy_Saxpy(dst1, a1, dst2, a2, src, scomp, dcomp, ncomp, nghost);
}

//! dst = a*src_a + b*src_b
template <MultiFabLike MF>
void LinComb (MF& dst,
              typename MF::value_type a, MF const& src_a, int acomp,
              typename MF::value_type b, MF const& src_b, int bcomp,
              int dcomp, int ncomp, IntVect const& nghost)
{
    MF::LinComb(dst, a, src_a, acomp, b, src_b, bcomp, dcomp, ncomp, nghost);
}

//! dst = src w/ MPI communication
template <MultiFabLike MF>
void ParallelCopy (MF& dst, MF const& src, int scomp, int dcomp, int ncomp,
                   IntVect const& ng_src = IntVect(0),
                   IntVect const& ng_dst = IntVect(0),
                   Periodicity const& period = Periodicity::NonPeriodic())
{
    dst.ParallelCopy(src, scomp, dcomp, ncomp, ng_src, ng_dst, period);
}

//! Return the infinity norm, with an MPI maximum unless \p local is true.
template <MultiFabLike MF>
[[nodiscard]] typename MF::value_type
norminf (MF const& mf, int scomp, int ncomp, IntVect const& nghost,
         bool local = false)
{
    return mf.norminf(scomp, ncomp, nghost, local);
}

//! dst = val
template <MultiFabLike MF, std::size_t N>
void setVal (Array<MF,N>& dst, typename MF::value_type val)
{
    [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};
    for (auto& mf: dst) {
        mf.setVal(val);
    }
}

//! dst = val in ghost cells.
template <MultiFabLike MF, std::size_t N>
void setBndry (Array<MF,N>& dst, typename MF::value_type val, int scomp, int ncomp)
{
    [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};
    for (auto& mf : dst) {
        mf.setBndry(val, scomp, ncomp);
    }
}

//! dst *= val
template <MultiFabLike MF, std::size_t N>
void Scale (Array<MF,N>& dst, typename MF::value_type val, int scomp, int ncomp,
            int nghost)
{
    [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};
    for (auto& mf : dst) {
        mf.mult(val, scomp, ncomp, nghost);
    }
}

//! dst = src
template <MultiFabLike DMF, MultiFabLike SMF, std::size_t N>
void LocalCopy (Array<DMF,N>& dst, Array<SMF,N> const& src, int scomp, int dcomp,
                int ncomp, IntVect const& nghost)
{
    [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};
    for (std::size_t i = 0; i < N; ++i) {
        amrex::Copy(dst[i], src[i], scomp, dcomp, ncomp, nghost);
    }
}

//! dst += src
template <MultiFabLike MF, std::size_t N>
void LocalAdd (Array<MF,N>& dst, Array<MF,N> const& src, int scomp, int dcomp,
               int ncomp, IntVect const& nghost)
{
    [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};
    for (std::size_t i = 0; i < N; ++i) {
        amrex::Add(dst[i], src[i], scomp, dcomp, ncomp, nghost);
    }
}

//! dst += a * src
template <MultiFabLike MF, std::size_t N>
void Saxpy (Array<MF,N>& dst, typename MF::value_type a,
            Array<MF,N> const& src, int scomp, int dcomp, int ncomp,
            IntVect const& nghost)
{
    [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};
    for (std::size_t i = 0; i < N; ++i) {
        MF::Saxpy(dst[i], a, src[i], scomp, dcomp, ncomp, nghost);
    }
}

//! dst = src + a * dst
template <MultiFabLike MF, std::size_t N>
void Xpay (Array<MF,N>& dst, typename MF::value_type a,
           Array<MF,N> const& src, int scomp, int dcomp, int ncomp,
           IntVect const& nghost)
{
    [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};
    for (std::size_t i = 0; i < N; ++i) {
        MF::Xpay(dst[i], a, src[i], scomp, dcomp, ncomp, nghost);
    }
}

//! dst = a*src_a + b*src_b
template <MultiFabLike MF, std::size_t N>
void LinComb (Array<MF,N>& dst,
              typename MF::value_type a, Array<MF,N> const& src_a, int acomp,
              typename MF::value_type b, Array<MF,N> const& src_b, int bcomp,
              int dcomp, int ncomp, IntVect const& nghost)
{
    [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};
    for (std::size_t i = 0; i < N; ++i) {
        MF::LinComb(dst[i], a, src_a[i], acomp, b, src_b[i], bcomp, dcomp, ncomp, nghost);
    }
}

//! dst = src w/ MPI communication
template <MultiFabLike MF, std::size_t N>
void ParallelCopy (Array<MF,N>& dst, Array<MF,N> const& src,
                   int scomp, int dcomp, int ncomp,
                   IntVect const& ng_src = IntVect(0),
                   IntVect const& ng_dst = IntVect(0),
                   Periodicity const& period = Periodicity::NonPeriodic())
{
    [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};
    for (std::size_t i = 0; i < N; ++i) {
        dst[i].ParallelCopy(src[i], scomp, dcomp, ncomp, ng_src, ng_dst, period);
    }
}

//! Return the maximum infinity norm across the array and, unless \p local is true, across MPI ranks.
template <MultiFabLike MF, std::size_t N>
[[nodiscard]] typename MF::value_type
norminf (Array<MF,N> const& mf, int scomp, int ncomp, IntVect const& nghost,
         bool local = false)
{
    auto r = typename MF::value_type(0);
    for (std::size_t i = 0; i < N; ++i) {
        auto tmp = mf[i].norminf(scomp, ncomp, nghost, true);
        r = std::max(r,tmp);
    }
    if (!local) {
        ParallelAllReduce::Max(r, ParallelContext::CommunicatorSub());
    }
    return r;
}

//! Return the component count of the first FabArray in \p mf.
template <MultiFabLike MF, std::size_t N>
requires (N > 0)
[[nodiscard]] int nComp (Array<MF,N> const& mf)
{
    return mf[0].nComp();
}

//! Return the grow vector of the first FabArray in \p mf.
template <MultiFabLike MF, std::size_t N>
requires (N > 0)
[[nodiscard]] IntVect nGrowVect (Array<MF,N> const& mf)
{
    return mf[0].nGrowVect();
}

//! Return the BoxArray of the first FabArray in \p mf.
template <MultiFabLike MF, std::size_t N>
requires (N > 0)
[[nodiscard]] BoxArray const&
boxArray (Array<MF,N> const& mf)
{
    return mf[0].boxArray();
}

//! Return the DistributionMapping of the first FabArray in \p mf.
template <MultiFabLike MF, std::size_t N>
requires (N > 0)
[[nodiscard]] DistributionMapping const&
DistributionMap (Array<MF,N> const& mf)
{
    return mf[0].DistributionMap();
}

/**
 * \brief Return the number of overlapping grown FAB regions at each point.
 *
 * \param fa     Input FabArray defining the layout.
 * \param nghost Ghost cells included in each FAB region.
 * \param period Periodicity used when counting overlaps.
 */
template <class FAB>
FabArray<BaseFab<int>>
OverlapMask (FabArray<FAB> const& fa, IntVect const& nghost, Periodicity const& period)
{
    BL_PROFILE("OverlapMask()");

    [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};

    const BoxArray& ba = fa.boxArray();
    const DistributionMapping& dm = fa.DistributionMap();

    FabArray<BaseFab<int>> mask(ba, dm, 1, nghost);
    mask.setVal(1);

    const std::vector<IntVect>& pshifts = period.shiftIntVect();

    Vector<Array4BoxTag<int> > tags;

    bool run_on_gpu = Gpu::inLaunchRegion();
    amrex::ignore_unused(run_on_gpu, tags);
#ifdef AMREX_USE_OMP
#pragma omp parallel if (!run_on_gpu)
#endif
    {
        std::vector< std::pair<int,Box> > isects;

        for (MFIter mfi(mask); mfi.isValid(); ++mfi)
        {
            const Box& bx = mask[mfi].box();
            auto const& arr = mask.array(mfi);

            for (const auto& iv : pshifts)
            {
                ba.intersections(bx+iv, isects, false, nghost);
                for (const auto& is : isects)
                {
                    Box const& b = is.second-iv;
                    if (iv == 0 && b == bx) { continue; }
#ifdef AMREX_USE_GPU
                    if (run_on_gpu) {
                        tags.push_back(Array4BoxTag<int>{.dfab = arr, .dbox = b});
                    } else
#endif
                    {
                        amrex::LoopConcurrentOnCpu(b, [=] (int i, int j, int k) noexcept
                        {
                            arr(i,j,k) += 1;
                        });
                    }
                }
            }
        }
    }

#ifdef AMREX_USE_GPU
    amrex::ParallelFor(tags, 1,
    [=] AMREX_GPU_DEVICE (int i, int j, int k, int n, Array4BoxTag<int> const& tag) noexcept
    {
        Gpu::Atomic::AddNoRet(tag.dfab.ptr(i,j,k,n), 1);
    });
#endif

    return mask;
}

}

#endif
