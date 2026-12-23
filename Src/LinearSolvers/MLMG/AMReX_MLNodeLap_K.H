#ifndef AMREX_MLNODELAP_K_H_
#define AMREX_MLNODELAP_K_H_
#include <AMReX_Config.H>

#include <AMReX_FArrayBox.H>
#include <AMReX_LO_BCTYPES.H>
#ifdef AMREX_USE_EB
#include <AMReX_EBCellFlag.H>
#endif
#include <AMReX_MLNodeLinOp_K.H>

#include <limits>
#include <type_traits>

namespace amrex {

/// \cond DOXYGEN_IGNORE
namespace nodelap_detail {

    template <typename T>
    inline constexpr T eps_v = T(1.e-100L);
    template <>
    inline constexpr float eps_v<float> = float(1.e-30L);

    template <typename T>
    inline constexpr T almostone_v = T(1.) - T(100.)*std::numeric_limits<T>::epsilon();
    template <typename T>
    inline constexpr T almostzero_v = T(1.) - almostone_v<T>;

    constexpr Real eps = eps_v<Real>;
    constexpr Real almostone  = almostone_v<Real>;
    constexpr Real almostzero = almostzero_v<Real>;

    // Components of the RAP stencil. Component 0 is the diagonal.
    //
    // The compact layout is used on the finest MG level. It stores the
    // coupling with node (i+di,j+dj,k+dk), for di, dj and dk zero or one,
    // in component di+2*dj+4*dk. That value also serves the other diagonal
    // of the face, or the other three diagonals of the cell.
    //
    // The full layout is used on the coarser levels. It stores the coupling
    // with node (i+di,j+dj,k+dk) in component di+3*dj+9*dk, for the half of
    // the neighbors for which that is positive.
    constexpr int ist_000 = 0;
    constexpr int ist_p00 = 1;
    constexpr int ist_0p0 = 2;
    constexpr int ist_pp0 = 3;
    constexpr int ist_00p = 4;
    constexpr int ist_p0p = 5;
    constexpr int ist_0pp = 6;
    constexpr int ist_ppp = 7;
    constexpr int n_sten      = AMREX_D_PICK(2,4,8);
    constexpr int n_sten_full = AMREX_D_PICK(2,5,14);

    // Number of fine nodes a coarse node interpolates to.
    constexpr int n_interp = AMREX_D_PICK(3,9,27);
}
/// \endcond

// Coupling between nodes (i,j,k) and (i+di,j+dj,k+dk) in the RAP stencil, in
// either layout. di, dj and dk are -1, 0 or 1.
template <typename T>
[[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
T mlndlap_sten (Array4<T const> const& sten, int i, int j, int k,
                int di, int dj, int dk) noexcept
{
    if (dk < 0 || (dk == 0 && (dj < 0 || (dj == 0 && di < 0)))) {
        i += di; j += dj; k += dk;
        di = -di; dj = -dj; dk = -dk;
    }
    if (sten.nComp() == nodelap_detail::n_sten_full) {
        return sten(i,j,k,di+3*dj+9*dk);
    } else {
        if (di < 0) { --i; di = 1; }
        if (dj < 0) { --j; dj = 1; }
        return sten(i,j,k,di+2*dj+4*dk);
    }
}

// A domain face that mlndlap_divu and mlndlap_scale_neumann_bc treat as a wall: Neumann or inflow.
// The control volumes of its nodes are cut in half.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool mlndlap_wall_bc (LinOpBCType t) noexcept
{
    return t == LinOpBCType::Neumann || t == LinOpBCType::inflow;
}

template <typename T>
inline void
mlndlap_scale_neumann_bc (std::type_identity_t<T> s, Box const& bx, Array4<T> const& rhs, Box const& nddom,
                          GpuArray<LinOpBCType,AMREX_SPACEDIM> const& lobc,
                          GpuArray<LinOpBCType,AMREX_SPACEDIM> const& hibc) noexcept
{
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
        if (mlndlap_wall_bc(lobc[idim])) {
            Box const& blo = amrex::bdryLo(bx, idim);
            if (blo.smallEnd(idim) == nddom.smallEnd(idim)) {
                AMREX_HOST_DEVICE_PARALLEL_FOR_3D (blo, i, j, k,
                {
                    rhs(i,j,k) *= s;
                });
            }
        }
        if (mlndlap_wall_bc(hibc[idim])) {
            Box const& bhi = amrex::bdryHi(bx, idim);
            if (bhi.bigEnd(idim) == nddom.bigEnd(idim)) {
                AMREX_HOST_DEVICE_PARALLEL_FOR_3D (bhi, i, j, k,
                {
                    rhs(i,j,k) *= s;
                });
            }
        }
    }
}

template <typename T>
inline void
mlndlap_impose_neumann_bc (Box const& bx, Array4<T> const& rhs, Box const& nddom,
                           GpuArray<LinOpBCType,AMREX_SPACEDIM> const& lobc,
                           GpuArray<LinOpBCType,AMREX_SPACEDIM> const& hibc) noexcept
{
    mlndlap_scale_neumann_bc(2.0, bx, rhs, nddom, lobc, hibc);
}

template <typename T>
inline void
mlndlap_unimpose_neumann_bc (Box const& bx, Array4<T> const& rhs, Box const& nddom,
                           GpuArray<LinOpBCType,AMREX_SPACEDIM> const& lobc,
                           GpuArray<LinOpBCType,AMREX_SPACEDIM> const& hibc) noexcept
{
    mlndlap_scale_neumann_bc(0.5, bx, rhs, nddom, lobc, hibc);
}

namespace nodelap_detail {

// The wall domain faces a node lies on, walls (Neumann) and inflow faces, which mlndlap_divu
// treats alike (mlndlap_wall_bc): wall[d] = 0 (lo), 1 (hi) or -1 (none).  Returns the number of
// walls.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
int mlndlap_walls (IntVect const& iv, Box const& nddom,
                   GpuArray<LinOpBCType,AMREX_SPACEDIM> const& lobc,
                   GpuArray<LinOpBCType,AMREX_SPACEDIM> const& hibc,
                   GpuArray<int,AMREX_SPACEDIM>& wall) noexcept
{
    int nwall = 0;
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        wall[d] = -1;
        if (mlndlap_wall_bc(lobc[d]) && iv[d] == nddom.smallEnd(d)) { wall[d] = 0; ++nwall; }
        if (mlndlap_wall_bc(hibc[d]) && iv[d] == nddom.bigEnd(d))   { wall[d] = 1; ++nwall; }
    }
    return nwall;
}

// Cell index along direction d for the node iv: row m (0, 1) from the wall if d is a wall
// direction, else the cell on side s (0: low, 1: high) of the node.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
int mlndlap_cell_index (int ivd, int walld, int m, int s) noexcept
{
    if (walld == 0) { return ivd + m; }
    if (walld == 1) { return ivd - 1 - m; }
    return ivd - 1 + s;
}

// The stencil's contribution of velocity component d at a wall node (after the Neumann
// scaling), with wall direction t taken at row mt and every other wall direction at row 0:
// for d normal to a wall, 2/h times u_d in the first cell minus u_d in the ghost cell, which
// holds the normal velocity on the face (zero at a wall, the inflow velocity at an inflow face);
// otherwise the derivative (u_d(hi) - u_d(lo))/h across the node; both averaged over the cells
// in the non-wall directions.
template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
T mlndlap_wall_term (IntVect const& iv, int d, int t, int mt,
                        GpuArray<int,AMREX_SPACEDIM> const& wall,
                        Array4<T const> const& vel,
                        GpuArray<std::type_identity_t<T>,AMREX_SPACEDIM> const& dxinv) noexcept
{
    T sum = T(0.0);
    int cnt = 0;
    // Enumerate the cells: for non-wall directions other than d, both sides.
    int ns[AMREX_SPACEDIM];
    for (int o = 0; o < AMREX_SPACEDIM; ++o) {
        ns[o] = (wall[o] < 0 && o != d) ? 2 : 1;
    }
    int const ncomb = AMREX_D_TERM(ns[0], *ns[1], *ns[2]);
    for (int c = 0; c < ncomb; ++c) {
        int rem = c;
        IntVect cell;
        for (int o = 0; o < AMREX_SPACEDIM; ++o) {
            int const sidx = rem % ns[o];
            rem /= ns[o];
            int const m = (o == t) ? mt : 0;
            cell[o] = mlndlap_cell_index(iv[o], wall[o], m, sidx);
        }
        if (wall[d] >= 0) {
            // Flux out of the control volume through its face h/2 from the wall: + at a
            // lo wall, - at a hi wall, as in mlndlap_divu.
            T const sgn = (wall[d] == 0) ? T(1.0) : T(-1.0);
            IntVect ghost(cell);
            ghost[d] += (wall[d] == 0) ? -1 : 1;
            sum += sgn * T(2.0) * dxinv[d] * (vel(cell, d) - vel(ghost, d));
        } else {
            IntVect clo(cell), chi(cell);
            clo[d] = iv[d] - 1;
            chi[d] = iv[d];
            sum += (vel(chi, d) - vel(clo, d)) * dxinv[d];
        }
        ++cnt;
    }
    return sum / T(cnt);
}

// The stencil's source term at a wall node (after the Neumann scaling): the mean of rhcc
// over the cells touching the node, with wall direction t at row mt and the other wall
// directions at row 0.
template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
T mlndlap_wall_src (IntVect const& iv, int t, int mt,
                       GpuArray<int,AMREX_SPACEDIM> const& wall,
                       Array4<T const> const& rhcc) noexcept
{
    T sum = T(0.0);
    int cnt = 0;
    int ns[AMREX_SPACEDIM];
    for (int o = 0; o < AMREX_SPACEDIM; ++o) {
        ns[o] = (wall[o] < 0) ? 2 : 1;
    }
    int const ncomb = AMREX_D_TERM(ns[0], *ns[1], *ns[2]);
    for (int c = 0; c < ncomb; ++c) {
        int rem = c;
        IntVect cell;
        for (int o = 0; o < AMREX_SPACEDIM; ++o) {
            int const sidx = rem % ns[o];
            rem /= ns[o];
            int const m = (o == t) ? mt : 0;
            cell[o] = mlndlap_cell_index(iv[o], wall[o], m, sidx);
        }
        sum += rhcc(cell);
        ++cnt;
    }
    return sum / T(cnt);
}

}

// Second-order nodal divergence at walls and inflow faces (both called walls here, see
// mlndlap_walls; MLNodeLaplacian::setBoundaryDivuCorrection).  The control volume of a wall node is
// half a cell in each wall direction (a quarter cell at a 2D corner).  mlndlap_divu evaluates
// the fluxes through its faces, and the tangential derivatives, at the first cell centres,
// h/2 from each wall; their mean over the control volume is their value at h/4 to second
// order, which differs by (h/4) d/dn.  This adds, after the Neumann scaling, the linear
// extrapolation from the first two rows of cells in every wall direction t that is not the
// component's own direction: 1/4 [T(row 0 in t) - T(row 1 in t)].  At domain edges and
// corners (nodes on two or three walls) this is done in each wall direction.
template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlndlap_divu_wall_corr (int i, int j, int k, Array4<T> const& rhs,
                             Array4<std::type_identity_t<T> const> const& vel, Array4<int const> const& msk,
                             GpuArray<std::type_identity_t<T>,AMREX_SPACEDIM> const& dxinv, Box const& nddom,
                             GpuArray<LinOpBCType,AMREX_SPACEDIM> const& lobc,
                             GpuArray<LinOpBCType,AMREX_SPACEDIM> const& hibc) noexcept
{
    if (msk(i,j,k)) { return; }
    IntVect const iv(AMREX_D_DECL(i,j,k));
    GpuArray<int,AMREX_SPACEDIM> wall;
    int const nwall = nodelap_detail::mlndlap_walls(iv, nddom, lobc, hibc, wall);
    if (nwall == 0) { return; }
    T corr = T(0.0);
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        for (int t = 0; t < AMREX_SPACEDIM; ++t) {
            if (t == d || wall[t] < 0) { continue; }
            corr += T(0.25) * (nodelap_detail::mlndlap_wall_term(iv, d, t, 0, wall, vel, dxinv)
                                - nodelap_detail::mlndlap_wall_term(iv, d, t, 1, wall, vel, dxinv));
        }
    }
    rhs(i,j,k) += corr;
}

// The same for a cell-centred source: its control-volume mean is its value at h/4 from
// each wall, while mlndlap_rhcc (after the Neumann scaling) uses the first-row mean.
template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlndlap_rhcc_wall_corr (int i, int j, int k, Array4<T> const& rhs,
                             Array4<std::type_identity_t<T> const> const& rhcc, Array4<int const> const& msk,
                             Box const& nddom,
                             GpuArray<LinOpBCType,AMREX_SPACEDIM> const& lobc,
                             GpuArray<LinOpBCType,AMREX_SPACEDIM> const& hibc) noexcept
{
    if (msk(i,j,k)) { return; }
    IntVect const iv(AMREX_D_DECL(i,j,k));
    GpuArray<int,AMREX_SPACEDIM> wall;
    int const nwall = nodelap_detail::mlndlap_walls(iv, nddom, lobc, hibc, wall);
    if (nwall == 0) { return; }
    T corr = T(0.0);
    for (int t = 0; t < AMREX_SPACEDIM; ++t) {
        if (wall[t] < 0) { continue; }
        corr += T(0.25) * (nodelap_detail::mlndlap_wall_src(iv, t, 0, wall, rhcc)
                            - nodelap_detail::mlndlap_wall_src(iv, t, 1, wall, rhcc));
    }
    rhs(i,j,k) += corr;
}

#ifdef AMREX_USE_EB
// With EB, whether the wall corrections apply at the wall node (i,j,k): every cell that its
// stencils and corrections use is regular, the two layers of cells from each wall and the ghost
// layer outside it, and the cells on both sides of the node in the other directions.  There
// mlndlap_divu_eb and mlndlap_rhcc_eb reduce to mlndlap_divu and mlndlap_rhcc, which the
// corrections assume.  The decision depends on the cells around the node only, so every box
// that holds the node makes the same one.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool mlndlap_wall_corr_regular (int i, int j, int k, Array4<EBCellFlag const> const& flag,
                                Box const& nddom,
                                GpuArray<LinOpBCType,AMREX_SPACEDIM> const& lobc,
                                GpuArray<LinOpBCType,AMREX_SPACEDIM> const& hibc) noexcept
{
    amrex::ignore_unused(i,j,k);
    IntVect const iv(AMREX_D_DECL(i,j,k));
    GpuArray<int,AMREX_SPACEDIM> wall;
    nodelap_detail::mlndlap_walls(iv, nddom, lobc, hibc, wall);
    IntVect lo, hi;
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        if (wall[d] == 0) {
            lo[d] = iv[d] - 1;
            hi[d] = iv[d] + 1;
        } else if (wall[d] == 1) {
            lo[d] = iv[d] - 2;
            hi[d] = iv[d];
        } else {
            lo[d] = iv[d] - 1;
            hi[d] = iv[d];
        }
    }
    Box const cells(lo, hi);
    Long const npts = cells.numPts();
    for (Long n = 0; n < npts; ++n) {
        if (!flag(cells.atOffset(n)).isRegular()) { return false; }
    }
    return true;
}
#endif

// Calls f(i,j,k) once at each node of the nodal box bx on a domain face that is a wall
// (mlndlap_wall_bc), i.e. on the faces that mlndlap_scale_neumann_bc scales, for the corrections
// of mlndlap_divu_wall_corr and mlndlap_rhcc_wall_corr.  Only those faces are visited.  A node
// on several (a domain edge or corner) is visited from its lowest wall direction only.
template <typename F>
void mlndlap_for_each_wall_node (Box const& bx, Box const& nddom,
                                 GpuArray<LinOpBCType,AMREX_SPACEDIM> const& lobc,
                                 GpuArray<LinOpBCType,AMREX_SPACEDIM> const& hibc, F const& f)
{
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
        for (int side = 0; side < 2; ++side) {
            bool const lo = (side == 0);
            if (!mlndlap_wall_bc(lo ? lobc[idim] : hibc[idim])) { continue; }
            Box const b = lo ? amrex::bdryLo(bx, idim) : amrex::bdryHi(bx, idim);
            if (lo ? (b.smallEnd(idim) != nddom.smallEnd(idim))
                   : (b.bigEnd(idim) != nddom.bigEnd(idim))) { continue; }
            amrex::ParallelFor(b, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                IntVect const iv(AMREX_D_DECL(i,j,k));
                bool first = true;
                for (int d = 0; d < idim; ++d) {
                    if ((iv[d] == nddom.smallEnd(d) && mlndlap_wall_bc(lobc[d])) ||
                        (iv[d] == nddom.bigEnd(d) && mlndlap_wall_bc(hibc[d]))) {
                        first = false;
                    }
                }
                if (first) { f(i,j,k); }
            });
        }
    }
}

}

#if (AMREX_SPACEDIM == 1)
#include <AMReX_MLNodeLap_1D_K.H>
#elif (AMREX_SPACEDIM == 2)
#include <AMReX_MLNodeLap_2D_K.H>
#else
#include <AMReX_MLNodeLap_3D_K.H>
#endif

namespace amrex {

#if (AMREX_SPACEDIM > 1)

/// \cond DOXYGEN_IGNORE
namespace nodelap_detail {
    constexpr int rap_kd = (AMREX_SPACEDIM == 3) ? 1 : 0;

    // Component of the interpolation weight to the fine node at offset
    // (dx,dy,dz) from the coarse node.
    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    constexpr int interp_comp (int dx, int dy, int dz) noexcept
    {
        return (dx+1) + 3*(dy+1) + 9*(dz+rap_kd);
    }
}
/// \endcond

// Apply the RAP stencil in the full layout.
template <typename T>
[[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
T mlndlap_adotx_sten_full (int i, int j, int k, Array4<T const> const& x,
                           Array4<std::type_identity_t<T> const> const& sten) noexcept
{
    return x(i,j,k)*sten(i,j,k,0)
#if (AMREX_SPACEDIM == 2)
        + x(i+1,j  ,k  )*sten(i  ,j  ,k  , 1) + x(i-1,j  ,k  )*sten(i-1,j  ,k  , 1)
        + x(i-1,j+1,k  )*sten(i  ,j  ,k  , 2) + x(i+1,j-1,k  )*sten(i+1,j-1,k  , 2)
        + x(i  ,j+1,k  )*sten(i  ,j  ,k  , 3) + x(i  ,j-1,k  )*sten(i  ,j-1,k  , 3)
        + x(i+1,j+1,k  )*sten(i  ,j  ,k  , 4) + x(i-1,j-1,k  )*sten(i-1,j-1,k  , 4)
#else
        + x(i+1,j  ,k  )*sten(i  ,j  ,k  , 1) + x(i-1,j  ,k  )*sten(i-1,j  ,k  , 1)
        + x(i-1,j+1,k  )*sten(i  ,j  ,k  , 2) + x(i+1,j-1,k  )*sten(i+1,j-1,k  , 2)
        + x(i  ,j+1,k  )*sten(i  ,j  ,k  , 3) + x(i  ,j-1,k  )*sten(i  ,j-1,k  , 3)
        + x(i+1,j+1,k  )*sten(i  ,j  ,k  , 4) + x(i-1,j-1,k  )*sten(i-1,j-1,k  , 4)
        + x(i-1,j-1,k+1)*sten(i  ,j  ,k  , 5) + x(i+1,j+1,k-1)*sten(i+1,j+1,k-1, 5)
        + x(i  ,j-1,k+1)*sten(i  ,j  ,k  , 6) + x(i  ,j+1,k-1)*sten(i  ,j+1,k-1, 6)
        + x(i+1,j-1,k+1)*sten(i  ,j  ,k  , 7) + x(i-1,j+1,k-1)*sten(i-1,j+1,k-1, 7)
        + x(i-1,j  ,k+1)*sten(i  ,j  ,k  , 8) + x(i+1,j  ,k-1)*sten(i+1,j  ,k-1, 8)
        + x(i  ,j  ,k+1)*sten(i  ,j  ,k  , 9) + x(i  ,j  ,k-1)*sten(i  ,j  ,k-1, 9)
        + x(i+1,j  ,k+1)*sten(i  ,j  ,k  ,10) + x(i-1,j  ,k-1)*sten(i-1,j  ,k-1,10)
        + x(i-1,j+1,k+1)*sten(i  ,j  ,k  ,11) + x(i+1,j-1,k-1)*sten(i+1,j-1,k-1,11)
        + x(i  ,j+1,k+1)*sten(i  ,j  ,k  ,12) + x(i  ,j-1,k-1)*sten(i  ,j-1,k-1,12)
        + x(i+1,j+1,k+1)*sten(i  ,j  ,k  ,13) + x(i-1,j-1,k-1)*sten(i-1,j-1,k-1,13)
#endif
        ;
}

template <typename T>
[[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
T mlndlap_adotx_sten_doit (int i, int j, int k, Array4<T const> const& x,
                           Array4<std::type_identity_t<T> const> const& sten) noexcept
{
    if (sten.nComp() == nodelap_detail::n_sten_full) {
        return mlndlap_adotx_sten_full(i,j,k,x,sten);
    } else {
        return mlndlap_adotx_sten_compact(i,j,k,x,sten);
    }
}

template <typename T>
[[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
T mlndlap_adotx_sten (int i, int j, int k, Array4<T const> const& x,
                      Array4<std::type_identity_t<T> const> const& sten,
                      Array4<int const> const& msk) noexcept
{
    if (msk(i,j,k)) {
        return T(0.0);
    } else {
        return mlndlap_adotx_sten_doit(i,j,k,x,sten);
    }
}

template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlndlap_gauss_seidel_sten (int i, int j, int k, Array4<T> const& sol,
                                Array4<std::type_identity_t<T> const> const& rhs,
                                Array4<std::type_identity_t<T> const> const& sten,
                                Array4<int const> const& msk) noexcept
{
    if (msk(i,j,k)) {
        sol(i,j,k) = T(0.0);
    } else if (sten(i,j,k,0) != T(0.0)) {
        T Ax = mlndlap_adotx_sten_doit<T>(i,j,k,sol,sten);
        sol(i,j,k) += (rhs(i,j,k) - Ax) / sten(i,j,k,0);
    }
}

template <typename T>
inline
void mlndlap_gauss_seidel_sten (Box const& bx, Array4<T> const& sol,
                                Array4<std::type_identity_t<T> const> const& rhs,
                                Array4<std::type_identity_t<T> const> const& sten,
                                Array4<int const> const& msk) noexcept
{
    AMREX_LOOP_3D(bx, i, j, k,
    {
        mlndlap_gauss_seidel_sten(i,j,k,sol,rhs,sten,msk);
    });
}

// Interpolation weights, stored in p at the coarse node, of the fine nodes
// 2*(i,j,k)+o that have nnz odd indices, o being zero or one in each
// direction. A fine node's weights come from solving the fine equation at
// that node for its value, with the stencil summed over the directions in
// which the node lies on a coarse plane and with couplings of the wrong
// sign dropped. They use the weights of the fine nodes with fewer odd
// indices, so this must be called for nnz = 1, 2, ... in turn. The weights
// of a fine node add up to one over its coarse neighbors, which the
// restriction needs to conserve the residual.
template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlndlap_set_interp_rap (int i, int j, int k, int nnz, Array4<T> const& p,
                             Array4<std::type_identity_t<T> const> const& fsten,
                             Dim3 const& r) noexcept
{
    using namespace nodelap_detail;

    const auto plo = amrex::lbound(p);

    for (int oz = 0; oz < r.z; ++oz) {
    for (int oy = 0; oy < r.y; ++oy) {
    for (int ox = 0; ox < r.x; ++ox) {
        if (ox+oy+oz != nnz) { continue; }

        // Skip a fine node below the box that has no coarse neighbor in it.
        if (!p.contains(ox ? std::max(i,plo.x) : i,
                        oy ? std::max(j,plo.y) : j,
                        oz ? std::max(k,plo.z) : k)) { continue; }

        // Couplings summed over the directions with an even index
        T cs[n_interp];
        for (T& x : cs) { x = T(0.0); }
        for (int ez = -rap_kd; ez <= rap_kd; ++ez) {
        for (int ey = -1; ey <= 1; ++ey) {
        for (int ex = -1; ex <= 1; ++ex) {
            if (ex == 0 && ey == 0 && ez == 0) { continue; }
            cs[interp_comp(ox*ex,oy*ey,oz*ez)]
                += mlndlap_sten(fsten,r.x*i+ox,r.y*j+oy,r.z*k+oz,ex,ey,ez);
        }}}

        // The couplings in the coarse planes are summed onto the node itself.
        cs[interp_comp(0,0,0)] = T(0.0);

        T den(0.0);
        for (T const& c : cs) {
            if (c > T(0.0)) { den += c; }
        }

        // The coarse neighbors of the fine node
        for (int sz = 0; sz <= oz; ++sz) {
        for (int sy = 0; sy <= oy; ++sy) {
        for (int sx = 0; sx <= ox; ++sx) {
            const int ic = i+sx;
            const int jc = j+sy;
            const int kc = k+sz;
            if (!p.contains(ic,jc,kc)) { continue; }
            // Offset of the fine node from this coarse node
            const int dx = ox-2*sx;
            const int dy = oy-2*sy;
            const int dz = oz-2*sz;
            T num(0.0);
            for (int qz = -rap_kd; qz <= rap_kd; ++qz) {
            for (int qy = -1; qy <= 1; ++qy) {
            for (int qx = -1; qx <= 1; ++qx) {
                const T c = cs[interp_comp(qx,qy,qz)];
                // Only neighbors toward the coarse node count.
                if (c > T(0.0) && qx*dx <= 0 && qy*dy <= 0 && qz*dz <= 0) {
                    num += (dx+qx == 0 && dy+qy == 0 && dz+qz == 0) ? c
                        : c * p(ic,jc,kc,interp_comp(dx+qx,dy+qy,dz+qz));
                }
            }}}
            // Without a coupling toward the coarse neighbors, weight them equally.
            p(ic,jc,kc,interp_comp(dx,dy,dz)) = (den > T(0.0)) ? num/den
                                                               : T(1.0)/T(1 << nnz);
        }}}
    }}}
}

// Finish the weights of coarse node (i,j,k) after mlndlap_set_interp_rap.
// A fine node with a zero stencil is covered or outside the domain, where
// the data to restrict may not be set, so it gets no weight.
template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlndlap_finish_interp_rap (int i, int j, int k, Array4<T> const& p,
                                Array4<std::type_identity_t<T> const> const& fsten,
                                Dim3 const& r) noexcept
{
    using namespace nodelap_detail;

    for (int dz = -rap_kd; dz <= rap_kd; ++dz) {
    for (int dy = -1; dy <= 1; ++dy) {
    for (int dx = -1; dx <= 1; ++dx) {
        if (dx == 0 && dy == 0 && dz == 0) {
            p(i,j,k,interp_comp(0,0,0)) = T(1.0);
        } else if ((r.x == 1 && dx != 0) || (r.y == 1 && dy != 0) || (r.z == 1 && dz != 0) ||
                   fsten(r.x*i+dx,r.y*j+dy,r.z*k+dz,ist_000) == T(0.0)) {
            // No interpolation in a direction that is not coarsened
            p(i,j,k,interp_comp(dx,dy,dz)) = T(0.0);
        }
    }}}
}

// Coarse stencil at coarse node (i,j,k): R A P with the interpolation P in p
// and the restriction R, which is the transpose of P divided by 2^d. The
// diagonal is set to minus the sum of the rest of the row.
template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlndlap_stencil_rap (int i, int j, int k, Array4<T> const& csten,
                          Array4<std::type_identity_t<T> const> const& fsten,
                          Array4<std::type_identity_t<T> const> const& p,
                          Dim3 const& r) noexcept
{
    using namespace nodelap_detail;

    const int ii = r.x*i;
    const int jj = r.y*j;
    const int kk = r.z*k;

    // v is A P applied to the unit vector of this coarse node. It is
    // nonzero at the fine nodes within two of the coarse node.
    constexpr int nv = 25*(1+4*rap_kd);
    T v[nv];
    for (T& x : v) { x = T(0.0); }
    auto iv = [] (int ox, int oy, int oz) noexcept -> int
    {
        return (ox+2) + 5*(oy+2) + 25*(oz+2*rap_kd);
    };

    for (int dz = -rap_kd; dz <= rap_kd; ++dz) {
    for (int dy = -1; dy <= 1; ++dy) {
    for (int dx = -1; dx <= 1; ++dx) {
        const T pd = p(i,j,k,interp_comp(dx,dy,dz));
        if (pd != T(0.0)) {
            for (int ez = -rap_kd; ez <= rap_kd; ++ez) {
            for (int ey = -1; ey <= 1; ++ey) {
            for (int ex = -1; ex <= 1; ++ex) {
                v[iv(dx+ex,dy+ey,dz+ez)] += pd * mlndlap_sten(fsten,ii+dx,jj+dy,kk+dz,ex,ey,ez);
            }}}
        }
    }}}

    const T fac = T(1.0) / T(r.x*r.y*r.z);
    T s0(0.0);
    for (int cz = -rap_kd; cz <= rap_kd; ++cz) {
    for (int cy = -1; cy <= 1; ++cy) {
    for (int cx = -1; cx <= 1; ++cx) {
        if (cx == 0 && cy == 0 && cz == 0) { continue; }
        T s(0.0);
        for (int ez = -rap_kd; ez <= rap_kd; ++ez) {
        for (int ey = -1; ey <= 1; ++ey) {
        for (int ex = -1; ex <= 1; ++ex) {
            const int ox = r.x*cx + ex;
            const int oy = r.y*cy + ey;
            const int oz = r.z*cz + ez;
            if (std::abs(ox) <= 2 && std::abs(oy) <= 2 && std::abs(oz) <= 2) {
                s += v[iv(ox,oy,oz)] * p(i+cx,j+cy,k+cz,interp_comp(ex,ey,ez));
            }
        }}}
        s *= fac;
        s0 -= s;
        const int n = cx + 3*cy + 9*cz;
        if (n > 0) { csten(i,j,k,n) = s; }
    }}}
    csten(i,j,k,0) = s0;
}

template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlndlap_interpadd_rap (int i, int j, int k, Array4<T> const& fine,
                            Array4<std::type_identity_t<T> const> const& crse,
                            Array4<std::type_identity_t<T> const> const& p,
                            Array4<int const> const& msk, Dim3 const& r) noexcept
{
    using namespace nodelap_detail;

    if (!msk(i,j,k)) {
        const int ic = amrex::coarsen(i,r.x);
        const int jc = amrex::coarsen(j,r.y);
        const int kc = amrex::coarsen(k,r.z);
        const int ox = i - r.x*ic;
        const int oy = j - r.y*jc;
        const int oz = k - r.z*kc;
        T fv(0.0);
        for (int dk = 0; dk <= oz; ++dk) {
        for (int dj = 0; dj <= oy; ++dj) {
        for (int di = 0; di <= ox; ++di) {
            fv += p(ic+di,jc+dj,kc+dk,interp_comp(ox-2*di,oy-2*dj,oz-2*dk))
                * crse(ic+di,jc+dj,kc+dk);
        }}}
        fine(i,j,k) += fv;
    }
}

// The fine data are zero at Dirichlet nodes.
template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlndlap_restriction_rap (int i, int j, int k, Array4<T> const& crse,
                              Array4<std::type_identity_t<T> const> const& fine,
                              Array4<std::type_identity_t<T> const> const& p,
                              Dim3 const& r) noexcept
{
    using namespace nodelap_detail;

    const int ii = r.x*i;
    const int jj = r.y*j;
    const int kk = r.z*k;
    T cv(0.0);
    for (int dz = -rap_kd; dz <= rap_kd; ++dz) {
    for (int dy = -1; dy <= 1; ++dy) {
    for (int dx = -1; dx <= 1; ++dx) {
        const T w = p(i,j,k,interp_comp(dx,dy,dz));
        // The data may not be set at a node with no weight, outside the domain.
        if (w != T(0.0)) { cv += w * fine(ii+dx,jj+dy,kk+dz); }
    }}}
    crse(i,j,k) = cv / T(r.x*r.y*r.z);
}

#endif

template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlndlap_normalize_sten (int i, int j, int k, Array4<T> const& x,
                             Array4<std::type_identity_t<T> const> const& sten,
                             Array4<int const> const& msk, std::type_identity_t<T> s0_norm0) noexcept
{
    if (!msk(i,j,k) && std::abs(sten(i,j,k,0)) > s0_norm0) {
        x(i,j,k) /= sten(i,j,k,0);
    }
}

template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlndlap_jacobi_sten (int i, int j, int k, Array4<T> const& sol,
                          std::type_identity_t<T> Ax, Array4<std::type_identity_t<T> const> const& rhs,
                          Array4<std::type_identity_t<T> const> const& sten,
                          Array4<int const> const& msk) noexcept
{
    if (msk(i,j,k)) {
        sol(i,j,k) = T(0.0);
    } else if (sten(i,j,k,0) != T(0.0)) {
        sol(i,j,k) += T(2./3.) * (rhs(i,j,k) - Ax) / sten(i,j,k,0);
    }
}

template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlndlap_jacobi_sten (Box const& bx, Array4<T> const& sol,
                          Array4<std::type_identity_t<T> const> const& Ax,
                          Array4<std::type_identity_t<T> const> const& rhs,
                          Array4<std::type_identity_t<T> const> const& sten,
                          Array4<int const> const& msk) noexcept
{
    amrex::LoopConcurrent(bx, [=] (int i, int j, int k) noexcept
    {
        if (msk(i,j,k)) {
            sol(i,j,k) = T(0.0);
        } else if (sten(i,j,k,0) != T(0.0)) {
            sol(i,j,k) += T(2./3.) * (rhs(i,j,k) - Ax(i,j,k)) / sten(i,j,k,0);
        }
    });
}

AMREX_FORCE_INLINE
bool mlndlap_any_fine_sync_cells (Box const& bx, Array4<int const> const& msk, int fine_flag) noexcept
{
    const auto lo = amrex::lbound(bx);
    const auto hi = amrex::ubound(bx);
    for (int k = lo.z; k <= hi.z; ++k) {
    for (int j = lo.y; j <= hi.y; ++j) {
    for (int i = lo.x; i <= hi.x; ++i) {
        if (msk(i,j,k) == fine_flag) { return true; }
    }}}
    return false;
}

}

#endif
