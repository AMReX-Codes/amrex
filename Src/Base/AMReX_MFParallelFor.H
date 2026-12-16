#ifndef AMREX_MF_PARALLEL_FOR_H_
#define AMREX_MF_PARALLEL_FOR_H_
#include <AMReX_Config.H>

#include <AMReX_Concepts.H>
#include <AMReX_FabArrayBase.H>
#include <AMReX_TypeTraits.H>

#ifdef AMREX_USE_GPU
#include <AMReX_MFParallelForG.H>
#else
#include <AMReX_MFParallelForC.H>
#endif

namespace amrex {

struct TileSize {
    IntVect tile_size;
    explicit TileSize (IntVect const& ts) noexcept : tile_size(ts) {}
};

struct DynamicTiling {
    bool dynamic;
    explicit DynamicTiling (bool f) noexcept : dynamic(f) {}
};

/**
 * \brief ParallelFor for MultiFab/FabArray.
 *
 * This version launches a kernel to work on the valid region.  If built for
 * CPU, tiling will be enabled.  For GPU builds, this function is
 * NON-BLOCKING on the host. Conceptually, this is a 4D loop.
 *
 * \tparam MF the MultiFab/FabArray type
 * \tparam F a callable type like lambda
 *
 * \param mf the MultiFab/FabArray object used to specify the iteration space
 * \param f a callable object void(int,int,int,int), where the first argument
 *           is the local box index, and the following three are spatial indices
 *           for x, y, and z-directions.
 */
template <FabArrayType MF, typename F>
void
ParallelFor (MF const& mf, F&& f)
{
    detail::ParallelFor_doit(mf, IntVect(0), FabArrayBase::mfiter_tile_size, false, std::forward<F>(f));
}

/**
 * \brief ParallelFor for MultiFab/FabArray.
 *
 * This version launches a kernel to work on the valid region.  If built for
 * CPU, tiling will be enabled.  For GPU builds, this function is
 * NON-BLOCKING on the host. Conceptually, this is a 4D loop.
 *
 * \tparam MT max threads in GPU blocks (Only relevant for GPU builds)
 * \tparam MF the MultiFab/FabArray type
 * \tparam F a callable type like lambda
 *
 * \param mf the MultiFab/FabArray object used to specify the iteration space
 * \param f a callable object void(int,int,int,int), where the first argument
 *           is the local box index, and the following three are spatial indices
 *           for x, y, and z-directions.
 */
template <int MT, FabArrayType MF, typename F>
void
ParallelFor (MF const& mf, F&& f)
{
#ifdef AMREX_USE_GPU
    detail::ParallelFor_doit<MT>(mf, IntVect(0), 1, FabArrayBase::mfiter_tile_size, false, std::forward<F>(f));
#else
    detail::ParallelFor_doit(mf, IntVect(0), FabArrayBase::mfiter_tile_size, false, std::forward<F>(f));
#endif
}

/**
 * \brief ParallelFor for MultiFab/FabArray.
 *
 * This version launches a kernel to work on the valid and ghost regions.  If
 * built for CPU, tiling will be enabled.  For GPU builds, this function is
 * NON-BLOCKING on the host. Conceptually, this is a 4D loop.
 *
 * \tparam MF the MultiFab/FabArray type
 * \tparam F a callable type like lambda
 *
 * \param mf the MultiFab/FabArray object used to specify the iteration space
 * \param ng the number of ghost cells around the valid region
 * \param f a callable object void(int,int,int,int), where the first argument
 *           is the local box index, and the following three are spatial indices
 *           for x, y, and z-directions.
 */
template <FabArrayType MF, typename F>
void
ParallelFor (MF const& mf, IntVect const& ng, F&& f)
{
    detail::ParallelFor_doit(mf, ng, FabArrayBase::mfiter_tile_size, false, std::forward<F>(f));
}

/**
 * \brief ParallelFor for MultiFab/FabArray.
 *
 * This version launches a kernel to work on the valid and ghost regions.  If
 * built for CPU, tiling will be enabled.  For GPU builds, this function is
 * NON-BLOCKING on the host. Conceptually, this is a 4D loop.
 *
 * \tparam MT max threads in GPU blocks (Only relevant for GPU builds)
 * \tparam MF the MultiFab/FabArray type
 * \tparam F a callable type like lambda
 *
 * \param mf the MultiFab/FabArray object used to specify the iteration space
 * \param ng the number of ghost cells around the valid region
 * \param f a callable object void(int,int,int,int), where the first argument
 *           is the local box index, and the following three are spatial indices
 *           for x, y, and z-directions.
 */
template <int MT, FabArrayType MF, typename F>
void
ParallelFor (MF const& mf, IntVect const& ng, F&& f)
{
#ifdef AMREX_USE_GPU
    detail::ParallelFor_doit<MT>(mf, ng, 1, FabArrayBase::mfiter_tile_size, false, std::forward<F>(f));
#else
    detail::ParallelFor_doit(mf, ng, FabArrayBase::mfiter_tile_size, false, std::forward<F>(f));
#endif
}

/**
 * \brief ParallelFor for MultiFab/FabArray.
 *
 * This version launches a kernel to work on the valid and ghost regions.  If
 * built for CPU, tiling will be enabled.  For GPU builds, this function is
 * NON-BLOCKING on the host. Conceptually, this is a 5D loop.
 *
 * \tparam MF the MultiFab/FabArray type
 * \tparam F a callable type like lambda
 *
 * \param mf the MultiFab/FabArray object used to specify the iteration space
 * \param ng the number of ghost cells around the valid region
 * \param ncomp the number of component
 * \param f a callable object void(int,int,int,int,int), where the first argument
 *           is the local box index, the following three are spatial indices
 *           for x, y, and z-directions, and the last is for component.
 */
template <FabArrayType MF, typename F>
void
ParallelFor (MF const& mf, IntVect const& ng, int ncomp, F&& f)
{
    detail::ParallelFor_doit(mf, ng, ncomp, FabArrayBase::mfiter_tile_size, false, std::forward<F>(f));
}

/**
 * \brief ParallelFor for MultiFab/FabArray.
 *
 * This version launches a kernel to work on the valid and ghost regions.  If
 * built for CPU, tiling will be enabled.  For gpu builds, this function is
 * NON-BLOCKING on the host. Conceptually, this is a 5D loop.
 *
 * \tparam MT max threads in GPU blocks (Only relevant for GPU builds)
 * \tparam MF the MultiFab/FabArray type
 * \tparam F a callable type like lambda
 *
 * \param mf the MultiFab/FabArray object used to specify the iteration space
 * \param ng the number of ghost cells around the valid region
 * \param ncomp the number of component
 * \param f a callable object void(int,int,int,int,int), where the first argument
 *           is the local box index, the following three are spatial indices
 *           for x, y, and z-directions, and the last is for component.
 */
template <int MT, FabArrayType MF, typename F>
void
ParallelFor (MF const& mf, IntVect const& ng, int ncomp, F&& f)
{
#ifdef AMREX_USE_GPU
    detail::ParallelFor_doit<MT>(mf, ng, ncomp, FabArrayBase::mfiter_tile_size, false, std::forward<F>(f));
#else
    detail::ParallelFor_doit(mf, ng, ncomp, FabArrayBase::mfiter_tile_size, false, std::forward<F>(f));
#endif
}

/**
 * \brief ParallelFor for MultiFab/FabArray.
 *
 * This version launches a kernel to work on the valid region.  If built for
 * CPU, tiling will be enabled.  However, one could specify a huge tile size
 * to effectively disable tiling.  For gpu builds, this function is
 * NON-BLOCKING on the host. Conceptually, this is a 4D loop.
 *
 * \tparam MF the MultiFab/FabArray type
 * \tparam F a callable type like lambda
 *
 * \param mf the MultiFab/FabArray object used to specify the iteration space
 * \param ts tile size, ignored by GPU build
 * \param f a callable object void(int,int,int,int), where the first argument
 *           is the local box index, and the following three are spatial indices
 *           for x, y, and z-directions.
 */
template <FabArrayType MF, typename F>
void
ParallelFor (MF const& mf, TileSize const& ts, F&& f)
{
    detail::ParallelFor_doit(mf, IntVect(0), ts.tile_size, false, std::forward<F>(f));
}

/**
 * \brief ParallelFor for MultiFab/FabArray.
 *
 * This version launches a kernel to work on the valid region.  If built for
 * CPU, tiling will be enabled.  However, one could specify a huge tile size
 * to effectively disable tiling.  For gpu builds, this function is
 * NON-BLOCKING on the host. Conceptually, this is a 4D loop.
 *
 * \tparam MT max threads in GPU blocks (Only relevant for GPU builds)
 * \tparam MF the MultiFab/FabArray type
 * \tparam F a callable type like lambda
 *
 * \param mf the MultiFab/FabArray object used to specify the iteration space
 * \param ts tile size, ignored by GPU build
 * \param f a callable object void(int,int,int,int), where the first argument
 *           is the local box index, and the following three are spatial indices
 *           for x, y, and z-directions.
 */
template <int MT, FabArrayType MF, typename F>
void
ParallelFor (MF const& mf, TileSize const& ts, F&& f)
{
#ifdef AMREX_USE_GPU
    detail::ParallelFor_doit<MT>(mf, IntVect(0), 1, ts.tile_size, false, std::forward<F>(f));
#else
    detail::ParallelFor_doit(mf, IntVect(0), ts.tile_size, false, std::forward<F>(f));
#endif
}

/**
 * \brief ParallelFor for MultiFab/FabArray.
 *
 * This version launches a kernel to work on the valid and ghost regions.  If
 * built for CPU, tiling will be enabled.  However, one could specify a huge
 * tile size to effectively disable tiling.  For gpu builds, this function is
 * NON-BLOCKING on the host. Conceptually, this is a 4D loop.
 *
 * \tparam MF the MultiFab/FabArray type
 * \tparam F a callable type like lambda
 *
 * \param mf the MultiFab/FabArray object used to specify the iteration space
 * \param ng the number of ghost cells around the valid region
 * \param ts tile size, ignored by GPU build
 * \param f a callable object void(int,int,int,int), where the first argument
 *           is the local box index, and the following three are spatial indices
 *           for x, y, and z-directions.
 */
template <FabArrayType MF, typename F>
void
ParallelFor (MF const& mf, IntVect const& ng, TileSize const& ts, F&& f)
{
    detail::ParallelFor_doit(mf, ng, ts.tile_size, false, std::forward<F>(f));
}

/**
 * \brief ParallelFor for MultiFab/FabArray.
 *
 * This version launches a kernel to work on the valid and ghost regions.  If
 * built for CPU, tiling will be enabled.  However, one could specify a huge
 * tile size to effectively disable tiling.  For gpu builds, this function is
 * NON-BLOCKING on the host. Conceptually, this is a 4D loop.
 *
 * \tparam MT max threads in GPU blocks (Only relevant for GPU builds)
 * \tparam MF the MultiFab/FabArray type
 * \tparam F a callable type like lambda
 *
 * \param mf the MultiFab/FabArray object used to specify the iteration space
 * \param ng the number of ghost cells around the valid region
 * \param ts tile size, ignored by GPU build
 * \param f a callable object void(int,int,int,int), where the first argument
 *           is the local box index, and the following three are spatial indices
 *           for x, y, and z-directions.
 */
template <int MT, FabArrayType MF, typename F>
void
ParallelFor (MF const& mf, IntVect const& ng, TileSize const& ts, F&& f)
{
#ifdef AMREX_USE_GPU
    detail::ParallelFor_doit<MT>(mf, ng, 1, ts.tile_size, false, std::forward<F>(f));
#else
    detail::ParallelFor_doit(mf, ng, ts.tile_size, false, std::forward<F>(f));
#endif
}

/**
 * \brief ParallelFor for MultiFab/FabArray.
 *
 * This version launches a kernel to work on the valid and ghost regions.  If
 * built for CPU, tiling will be enabled.  However, one could specify a huge
 * tile size to effectively disable tiling.  For gpu builds, this function is
 * NON-BLOCKING on the host. Conceptually, this is a 5D loop.
 *
 * \tparam MF the MultiFab/FabArray type
 * \tparam F a callable type like lambda
 *
 * \param mf the MultiFab/FabArray object used to specify the iteration space
 * \param ng the number of ghost cells around the valid region
 * \param ncomp the number of component
 * \param ts tile size, ignored by GPU build
 * \param f a callable object void(int,int,int,int,int), where the first argument
 *           is the local box index, the following three are spatial indices
 *           for x, y, and z-directions, and the last is for component.
 */
template <FabArrayType MF, typename F>
void
ParallelFor (MF const& mf, IntVect const& ng, int ncomp, TileSize const& ts, F&& f)
{
    detail::ParallelFor_doit(mf, ng, ncomp, ts.tile_size, false, std::forward<F>(f));
}

/**
 * \brief ParallelFor for MultiFab/FabArray.
 *
 * This version launches a kernel to work on the valid and ghost regions.  If
 * built for CPU, tiling will be enabled.  However, one could specify a huge
 * tile size to effectively disable tiling.  For gpu builds, this function is
 * NON-BLOCKING on the host. Conceptually, this is a 5D loop.
 *
 * \tparam MT max threads in GPU blocks (Only relevant for GPU builds)
 * \tparam MF the MultiFab/FabArray type
 * \tparam F a callable type like lambda
 *
 * \param mf the MultiFab/FabArray object used to specify the iteration space
 * \param ng the number of ghost cells around the valid region
 * \param ncomp the number of component
 * \param ts tile size, ignored by GPU build
 * \param f a callable object void(int,int,int,int,int), where the first argument
 *           is the local box index, the following three are spatial indices
 *           for x, y, and z-directions, and the last is for component.
 */
template <int MT, FabArrayType MF, typename F>
void
ParallelFor (MF const& mf, IntVect const& ng, int ncomp, TileSize const& ts, F&& f)
{
#ifdef AMREX_USE_GPU
    detail::ParallelFor_doit<MT>(mf, ng, ncomp, ts.tile_size, false, std::forward<F>(f));
#else
    detail::ParallelFor_doit(mf, ng, ncomp, ts.tile_size, false, std::forward<F>(f));
#endif
}

/**
 * \brief ParallelFor for MultiFab/FabArray.
 *
 * This version launches a kernel to work on the valid and ghost regions.  If
 * built for CPU, tiling will be enabled.  However, one could specify a huge
 * tile size to effectively disable tiling.  For GPU builds, this function is
 * NON-BLOCKING on the host. Conceptually, this is a 4D loop.
 *
 * \tparam MF the MultiFab/FabArray type
 * \tparam F a callable type like lambda
 *
 * \param mf the MultiFab/FabArray object used to specify the iteration space
 * \param ng the number of ghost cells around the valid region
 * \param ts tile size, ignored by GPU build
 * \param dt controls dynamic tiling for the cpu build
 * \param f a callable object void(int,int,int,int), where the first argument
 *           is the local box index, and the following three are spatial indices
 *           for x, y, and z-directions.
 */
template <FabArrayType MF, typename F>
void
ParallelFor (MF const& mf, IntVect const& ng, TileSize const& ts, DynamicTiling dt, F&& f)
{
    detail::ParallelFor_doit(mf, ng, ts.tile_size, dt.dynamic, std::forward<F>(f));
}

/**
 * \brief ParallelFor for MultiFab/FabArray.
 *
 * This version launches a kernel to work on the valid and ghost regions.  If
 * built for CPU, tiling will be enabled.  However, one could specify a huge
 * tile size to effectively disable tiling.  For gpu builds, this function is
 * NON-BLOCKING on the host. Conceptually, this is a 5D loop.
 *
 * \tparam MF the MultiFab/FabArray type
 * \tparam F a callable type like lambda
 *
 * \param mf the MultiFab/FabArray object used to specify the iteration space
 * \param ng the number of ghost cells around the valid region
 * \param ncomp the number of component
 * \param ts tile size, ignored by GPU build
 * \param dt controls dynamic tiling for the cpu build
 * \param f a callable object void(int,int,int,int,int), where the first argument
 *           is the local box index, the following three are spatial indices
 *           for x, y, and z-directions, and the last is for component.
 */
template <FabArrayType MF, typename F>
void
ParallelFor (MF const& mf, IntVect const& ng, int ncomp, TileSize const& ts,
             DynamicTiling dt, F&& f)
{
    detail::ParallelFor_doit(mf, ng, ncomp, ts.tile_size, dt.dynamic, std::forward<F>(f));
}

/**
 * \brief ParallelFor for MultiFab/FabArray.
 *
 * This version launches a kernel to work on the valid and ghost regions.  If
 * built for CPU, tiling will be enabled.  However, one could specify a huge
 * tile size to effectively disable tiling.  For GPU builds, this function is
 * NON-BLOCKING on the host. Conceptually, this is a 4D loop.
 *
 * \tparam MT max threads in GPU blocks (Only relevant for GPU builds)
 * \tparam MF the MultiFab/FabArray type
 * \tparam F a callable type like lambda
 *
 * \param mf the MultiFab/FabArray object used to specify the iteration space
 * \param ng the number of ghost cells around the valid region
 * \param ts tile size, ignored by GPU build
 * \param dt controls dynamic tiling for the cpu build
 * \param f a callable object void(int,int,int,int), where the first argument
 *           is the local box index, and the following three are spatial indices
 *           for x, y, and z-directions.
 */
template <int MT, FabArrayType MF, typename F>
void
ParallelFor (MF const& mf, IntVect const& ng, TileSize const& ts,
             DynamicTiling dt, F&& f)
{
#ifdef AMREX_USE_GPU
    detail::ParallelFor_doit<MT>(mf, ng, 1, ts.tile_size, dt.dynamic, std::forward<F>(f));
#else
    detail::ParallelFor_doit(mf, ng, ts.tile_size, dt.dynamic, std::forward<F>(f));
#endif
}

/**
 * \brief ParallelFor for MultiFab/FabArray.
 *
 * This version launches a kernel to work on the valid and ghost regions.  If
 * built for CPU, tiling will be enabled.  However, one could specify a huge
 * tile size to effectively disable tiling.  For gpu builds, this function is
 * NON-BLOCKING on the host. Conceptually, this is a 5D loop.
 *
 * \tparam MT max threads in GPU blocks (Only relevant for GPU builds)
 * \tparam MF the MultiFab/FabArray type
 * \tparam F a callable type like lambda
 *
 * \param mf the MultiFab/FabArray object used to specify the iteration space
 * \param ng the number of ghost cells around the valid region
 * \param ncomp the number of component
 * \param ts tile size, ignored by GPU build
 * \param dt controls dynamic tiling for the cpu build
 * \param f a callable object void(int,int,int,int,int), where the first argument
 *           is the local box index, the following three are spatial indices
 *           for x, y, and z-directions, and the last is for component.
 */
template <int MT, FabArrayType MF, typename F>
void
ParallelFor (MF const& mf, IntVect const& ng, int ncomp, TileSize const& ts,
             DynamicTiling dt, F&& f)
{
#ifdef AMREX_USE_GPU
    detail::ParallelFor_doit<MT>(mf, ng, ncomp, ts.tile_size, dt.dynamic, std::forward<F>(f));
#else
    detail::ParallelFor_doit(mf, ng, ncomp, ts.tile_size, dt.dynamic, std::forward<F>(f));
#endif
}

/**
 * \brief Index offset of one color of a multi-color sweep.
 *
 * Bit d of \p color is the index parity in direction d, so the 2^DIM colors
 * partition the points. Use with ParallelForStrided and a stride of 2.
 */
[[nodiscard]] constexpr IntVect multicolor_offset (int color) noexcept
{
    return IntVect(AMREX_D_DECL(color&1, (color>>1)&1, (color>>2)&1));
}

/**
 * \brief ParallelFor over a strided subset of the valid region of a MultiFab/FabArray.
 *
 * Only points whose index in direction d equals offset[d] modulo stride[d]
 * are visited, e.g., one color of a multi-color Gauss-Seidel sweep.  For
 * GPU builds, all boxes are covered by a single kernel launch, and this
 * function is NON-BLOCKING on the host.  For CPU builds, tiles run in
 * parallel with OpenMP, so a Gauss-Seidel sweep is safe only if the points
 * visited together are not coupled by the stencil.
 *
 * \tparam MF the MultiFab/FabArray type
 * \tparam F a callable type like lambda
 *
 * \param mf the MultiFab/FabArray object used to specify the iteration space
 * \param stride positive stride in each direction
 * \param offset index offset in each direction
 * \param f a callable object void(int,int,int,int), where the first argument
 *           is the local box index, and the following three are spatial indices
 *           for x, y, and z-directions.
 */
template <FabArrayType MF, typename F>
void
ParallelForStrided (MF const& mf, IntVect const& stride, IntVect const& offset, F&& f)
{
    AMREX_ASSERT(stride.allGT(0));
    // Equivalent offsets share one cached ParForInfo.
    IntVect o;
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        o[d] = ((offset[d] % stride[d]) + stride[d]) % stride[d];
    }
    detail::ParallelForStrided_doit(mf, stride, o, std::forward<F>(f));
}

/**
 * \brief ParallelFor for MultiFab/FabArray with a given index type.
 *
 * This version launches a kernel to work on the valid region converted to
 * the index type \p typ, as if \p mf had that index type.  For example, with
 * the nodal type and a cell-centered MultiFab, the nodes of every box are
 * visited, and a node shared by several boxes is visited once for each of
 * them.  If built for CPU, tiling will be enabled.  For GPU builds, all
 * boxes are covered by a single kernel launch, and this function is
 * NON-BLOCKING on the host.
 *
 * \tparam MF the MultiFab/FabArray type
 * \tparam F a callable type like lambda
 *
 * \param mf the MultiFab/FabArray object used to specify the iteration space
 * \param typ the index type of the iteration space
 * \param f a callable object void(int,int,int,int), where the first argument
 *           is the local box index, and the following three are spatial indices
 *           for x, y, and z-directions.
 */
template <FabArrayType MF, typename F>
void
ParallelFor (MF const& mf, IndexType typ, F&& f)
{
    detail::ParallelForIndexType_doit(mf, typ, IntVect(0), std::forward<F>(f));
}

/**
 * \brief ParallelFor for MultiFab/FabArray with a given index type.
 *
 * Same as above, but the converted valid region is grown by \p ng.
 *
 * \param mf the MultiFab/FabArray object used to specify the iteration space
 * \param typ the index type of the iteration space
 * \param ng the number of ghost cells around the converted valid region
 * \param f a callable object void(int,int,int,int), where the first argument
 *           is the local box index, and the following three are spatial indices
 *           for x, y, and z-directions.
 */
template <FabArrayType MF, typename F>
void
ParallelFor (MF const& mf, IndexType typ, IntVect const& ng, F&& f)
{
    detail::ParallelForIndexType_doit(mf, typ, ng, std::forward<F>(f));
}

/**
 * \brief ParallelFor for MultiFab/FabArray with a given index type.
 *
 * Same as above, but f is called for each of the \p ncomp components.
 *
 * \param mf the MultiFab/FabArray object used to specify the iteration space
 * \param typ the index type of the iteration space
 * \param ng the number of ghost cells around the converted valid region
 * \param ncomp the number of components
 * \param f a callable object void(int,int,int,int,int), where the first argument
 *           is the local box index, the following three are spatial indices
 *           for x, y, and z-directions, and the last is for component.
 */
template <FabArrayType MF, typename F>
void
ParallelFor (MF const& mf, IndexType typ, IntVect const& ng, int ncomp, F&& f)
{
    detail::ParallelForIndexType_doit(mf, typ, ng, ncomp, std::forward<F>(f));
}

/**
 * \brief ParallelFor over the red or black points of the valid region of a MultiFab/FabArray.
 *
 * Only points (i,j,k) with i+j+k+redblack even are visited, e.g., one half
 * of a red-black Gauss-Seidel sweep.  For GPU builds, all boxes are covered
 * by a single kernel launch, and this function is NON-BLOCKING on the host.
 * For CPU builds, tiles run in parallel with OpenMP, so a Gauss-Seidel
 * sweep is safe only if points of the same color are not coupled by the
 * stencil.
 *
 * \tparam MF the MultiFab/FabArray type
 * \tparam F a callable type like lambda
 *
 * \param mf the MultiFab/FabArray object used to specify the iteration space
 * \param redblack 0 or 1, selecting the red or black points
 * \param f a callable object void(int,int,int,int), where the first argument
 *           is the local box index, and the following three are spatial indices
 *           for x, y, and z-directions.
 */
template <FabArrayType MF, typename F>
void
ParallelForRedBlack (MF const& mf, int redblack, F&& f)
{
    detail::ParallelForRedBlack_doit(mf, redblack, std::forward<F>(f));
}

/**
 * \brief ParallelFor over the red or black points of the valid region of a MultiFab/FabArray.
 *
 * Same as above, but f is called for each of the \p ncomp components.
 *
 * \param mf the MultiFab/FabArray object used to specify the iteration space
 * \param ncomp the number of components
 * \param redblack 0 or 1, selecting the red or black points
 * \param f a callable object void(int,int,int,int,int), where the first argument
 *           is the local box index, the following three are spatial indices
 *           for x, y, and z-directions, and the last is for component.
 */
template <FabArrayType MF, typename F>
void
ParallelForRedBlack (MF const& mf, int ncomp, int redblack, F const& f)
{
    if (ncomp == 1) {
        detail::ParallelForRedBlack_doit(mf, redblack,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
        {
            f(box_no, i, j, k, 0);
        });
    } else {
        detail::ParallelForRedBlack_doit(mf, redblack,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
        {
            for (int n = 0; n < ncomp; ++n) {
                f(box_no, i, j, k, n);
            }
        });
    }
}

}

#endif
