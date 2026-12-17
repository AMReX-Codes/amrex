#ifndef AMREX_MLABECLAP_DRIFT_K_H_
#define AMREX_MLABECLAP_DRIFT_K_H_
#include <AMReX_Config.H>

#include <AMReX_Array.H>
#include <AMReX_Array4.H>
#include <AMReX_Box.H>
#include <AMReX_FabArray.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_IntVect.H>

/**
 * \file AMReX_MLABecLap_Drift_K.H
 *
 * Kernels of MLABecLaplacian with the upwind drift term of setDriftCoeffs,
 *
 *   ascalar a phi - bscalar div(b grad phi) - cscalar div(c phi),
 *
 * (A alpha phi - B div(beta grad phi) - C div(c phi) in the documentation of
 * MLABecLapDrift), where c are face velocities and the flux through a face is
 * c times the cell value upwind of it. For one direction, the row of cell i is
 *
 *   diag phi_i - wm phi_{i-1} - wp phi_{i+1},
 *
 * with the diffusive and drift parts of the face weights wm and wp.
 *
 * Through a face of the valid box whose ghost cell is set by the boundary
 * conditions (Dirichlet, or the coarse/fine boundary), the drift brings in
 * the boundary value itself (zero in homogeneous mode), not the ghost cell:
 * the ghost cell is a polynomial through the boundary value and the cells
 * inside, which gives the cells inside weights of either sign, so its value
 * would not be upwind.
 *
 * The kernels take a template parameter Bndry, a bit mask of the directions
 * (bit d for direction d) in which the cell may have a face on a face of the
 * valid box where the boundary conditions set ghost cells. The other
 * directions skip the boundary checks, which would find nothing, and give
 * the same result. mlabeclap_drift_all checks every direction.
 */

namespace amrex {

//! The Bndry mask of the kernels that checks every direction
inline constexpr int mlabeclap_drift_all = (1 << AMREX_SPACEDIM) - 1;

//! The coefficients of the operator with drift on one box
template <typename T>
struct MLABecLapDriftCoeffs
{
    Array4<T const> a;
    GpuArray<Array4<T const>,AMREX_SPACEDIM> b, c;
    GpuArray<T,AMREX_SPACEDIM> dxinv;
    T ascalar, bscalar, cscalar;
};

//! The coefficients of the operator with drift on all the boxes of a level
template <typename T>
struct MLABecLapDriftCoeffsMA
{
    MultiArray4<T const> a;
    GpuArray<MultiArray4<T const>,AMREX_SPACEDIM> b, c;
    GpuArray<T,AMREX_SPACEDIM> dxinv;
    T ascalar, bscalar, cscalar;

    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    MLABecLapDriftCoeffs<T> operator[] (int box_no) const noexcept
    {
        MLABecLapDriftCoeffs<T> r{a[box_no], {}, {}, dxinv, ascalar, bscalar, cscalar};
        for (int d = 0; d < AMREX_SPACEDIM; ++d) {
            r.b[d] = b[d][box_no];
            r.c[d] = c[d][box_no];
        }
        return r;
    }
};

/**
 * \brief The boundary of the valid box \p vbox, per face (Orientation index):
 * the mask \p m of the ghost cells (> 0 where the boundary conditions set
 * them), the boundary values \p bv (none in homogeneous mode), and for the
 * relaxation, the coefficient \p f of the first cell inside in the ghost cell.
 * Without \p m, there is no boundary face.
 */
template <typename T>
struct MLABecLapDriftBndry
{
    GpuArray<Array4<int const>,2*AMREX_SPACEDIM> m;
    GpuArray<Array4<T const>,2*AMREX_SPACEDIM> bv, f;
    Box vbox;
    //! Whether any ghost cell across each face of vbox is set by the
    //! boundary conditions (faces between boxes of the level are not); for
    //! mlabeclap_drift_host_loop
    GpuArray<bool,2*AMREX_SPACEDIM> has_bndry{};

    //! Whether the ghost cell across face \p cdir of cell \p iv is set by the
    //! boundary conditions
    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    bool isBndry (int cdir, IntVect const& iv) const noexcept
    {
        int const d = cdir % AMREX_SPACEDIM;
        IntVect const e = IntVect::TheDimensionVector(d);
        if (cdir < AMREX_SPACEDIM) {
            return iv[d] == vbox.smallEnd(d) && m[cdir] && m[cdir](iv-e) > 0;
        } else {
            return iv[d] == vbox.bigEnd(d) && m[cdir] && m[cdir](iv+e) > 0;
        }
    }

    //! The boundary value in ghost cell \p gv across face \p cdir
    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    T value (int cdir, IntVect const& gv, int n) const noexcept
    {
        return bv[cdir] ? bv[cdir](gv,n) : T(0.0);
    }
};

//! MLABecLapDriftBndry on all the boxes of a level
template <typename T>
struct MLABecLapDriftBndryMA
{
    GpuArray<MultiArray4<int const>,2*AMREX_SPACEDIM> m;
    GpuArray<MultiArray4<T const>,2*AMREX_SPACEDIM> bv, f;

    //! The boundary of box \p box_no, whose valid box is \p vbox
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    MLABecLapDriftBndry<T> operator() (int box_no, Box const& vbox) const noexcept
    {
        MLABecLapDriftBndry<T> r;
        for (int cdir = 0; cdir < 2*AMREX_SPACEDIM; ++cdir) {
            r.m[cdir] = m[cdir][box_no];
            if (bv[cdir]) { r.bv[cdir] = bv[cdir][box_no]; }
            if (f[cdir]) { r.f[cdir] = f[cdir][box_no]; }
        }
        r.vbox = vbox;
        return r;
    }
};

//! Direction \p d of mlabeclap_drift_row: adds to \p diag, \p off and
//! \p delta
// A compile-time direction and plain indices, so that the interior loops
// vectorize
template <int d, int Bndry, bool WithX, typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlabeclap_drift_dir (int i, int j, int k, int n, MLABecLapDriftCoeffs<T> const& op,
                          MLABecLapDriftBndry<T> const& bd, Array4<T const> const& x,
                          T& diag, T& off, T& delta) noexcept
{
    constexpr int ex = (d == 0) ? 1 : 0;
    constexpr int ey = (d == 1) ? 1 : 0;
    constexpr int ez = (d == 2) ? 1 : 0;
    T const dhb = op.bscalar*op.dxinv[d]*op.dxinv[d];
    T const dhc = op.cscalar*op.dxinv[d];
    T const wmb = dhb*op.b[d](i,j,k,n);
    T const wpb = dhb*op.b[d](i+ex,j+ey,k+ez,n);
    T const um = op.c[d](i,j,k,n);
    T const up = op.c[d](i+ex,j+ey,k+ez,n);
    diag += wmb + wpb;
    // The drift parts of the neighbor weights. The low face adds
    // +dhc*um*phi_upwind, the high face -dhc*up*phi_upwind. On the host
    // without branches, so that the loops over the cells vectorize; on the
    // device with them, which is faster there.
    T wmc = T(0.0);
    T wpc = T(0.0);
    AMREX_IF_ON_DEVICE((
        if (um > T(0.0)) { wmc = -dhc*um; } else { diag += dhc*um; }
        if (up > T(0.0)) { diag -= dhc*up; } else { wpc = dhc*up; }
    ))
    AMREX_IF_ON_HOST((
        wmc = -dhc*amrex::max(um, T(0.0));
        wpc = dhc*amrex::min(up, T(0.0));
        diag += dhc*amrex::min(um, T(0.0));
        diag -= dhc*amrex::max(up, T(0.0));
    ))
    if constexpr (((Bndry >> d) & 1) != 0) {
        IntVect const iv(AMREX_D_DECL(i,j,k));
        IntVect const e = IntVect::TheDimensionVector(d);
        bool const lo_bndry = bd.isBndry(d, iv);
        bool const hi_bndry = bd.isBndry(d+AMREX_SPACEDIM, iv);
        if (x) {
            off += wmb*x(iv-e,n) + wpb*x(iv+e,n)
                + wmc*(lo_bndry ? bd.value(d, iv-e, n) : x(iv-e,n))
                + wpc*(hi_bndry ? bd.value(d+AMREX_SPACEDIM, iv+e, n) : x(iv+e,n));
        }
        if (lo_bndry && bd.f[d]) {
            delta += wmb*bd.f[d](iv,n);
        }
        if (hi_bndry && bd.f[d+AMREX_SPACEDIM]) {
            delta += wpb*bd.f[d+AMREX_SPACEDIM](iv,n);
        }
    } else {
        amrex::ignore_unused(bd, x);
        if constexpr (WithX) {
            T const xm = x(i-ex,j-ey,k-ez,n);
            T const xp = x(i+ex,j+ey,k+ez,n);
            off += wmb*xm + wpb*xp + wmc*xm + wpc*xp;
        }
    }
}

/**
 * \brief The row of cell (i,j,k,n): returns the diagonal, and sets \p off to
 * the sum of the neighbor weights times \p x (when \p x is given) and
 * \p delta to the boundary folding of mlabeclap_relax_drift (when \p bd has
 * \p f). \p Bndry: the directions in which to check for faces with boundary
 * conditions (bit d for direction d; all of them by default). In a direction
 * whose bit is clear the cell must have no such face, \p bd is not used, and
 * \p x is read if and only if \p WithX.
 *
 * It includes the A and B terms of MLABecLaplacian's stencil. Normalize, the
 * relaxation and the device apply use this row; the host apply computes the
 * same operator as fluxes (mlabeclap_adotx_drift_interior), equal up to
 * round-off. The drift through a
 * boundary face of the valid box brings in the boundary value of \p bd (see
 * the file documentation), which does not depend on the cells inside, so it
 * adds nothing to \p delta.
 */
template <int Bndry = mlabeclap_drift_all, bool WithX = true, typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
T mlabeclap_drift_row (int i, int j, int k, int n, MLABecLapDriftCoeffs<T> const& op,
                       MLABecLapDriftBndry<T> const& bd, Array4<T const> const& x,
                       T& off, T& delta) noexcept
{
    T diag = op.ascalar*op.a(i,j,k);
    off = T(0.0);
    delta = T(0.0);
    mlabeclap_drift_dir<0,Bndry,WithX>(i, j, k, n, op, bd, x, diag, off, delta);
#if (AMREX_SPACEDIM > 1)
    mlabeclap_drift_dir<1,Bndry,WithX>(i, j, k, n, op, bd, x, diag, off, delta);
#endif
#if (AMREX_SPACEDIM > 2)
    mlabeclap_drift_dir<2,Bndry,WithX>(i, j, k, n, op, bd, x, diag, off, delta);
#endif
    return diag;
}

//! Direction \p d of y = A x in a cell with no face on the boundary of the
//! valid box: adds to \p r
template <int d, typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlabeclap_adotx_drift_dir (int i, int j, int k, int n, Array4<T const> const& x,
                                MLABecLapDriftCoeffs<T> const& op, T x0, T& r) noexcept
{
    constexpr int ex = (d == 0) ? 1 : 0;
    constexpr int ey = (d == 1) ? 1 : 0;
    constexpr int ez = (d == 2) ? 1 : 0;
    T const xm = x(i-ex,j-ey,k-ez,n);
    T const xp = x(i+ex,j+ey,k+ez,n);
    T const um = op.c[d](i,j,k,n);
    T const up = op.c[d](i+ex,j+ey,k+ez,n);
    r += op.bscalar*op.dxinv[d]*op.dxinv[d]
        * (op.b[d](i,j,k,n)*(x0-xm) + op.b[d](i+ex,j+ey,k+ez,n)*(x0-xp))
        + op.cscalar*op.dxinv[d]*(um*((um > T(0.0)) ? xm : x0)
                                  - up*((up > T(0.0)) ? x0 : xp));
}

//! y = A x at (i,j,k,n)
template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlabeclap_adotx_drift (int i, [[maybe_unused]] int j, [[maybe_unused]] int k, int n,
                            Array4<T> const& y, Array4<T const> const& x,
                            MLABecLapDriftCoeffs<T> const& op,
                            MLABecLapDriftBndry<T> const& bd) noexcept
{
    T off, delta;
    T const diag = mlabeclap_drift_row<mlabeclap_drift_all>(i, j, k, n, op, bd, x, off, delta);
    y(i,j,k,n) = diag*x(i,j,k,n) - off;
}

/**
 * \brief y = A x at (i,j,k,n) as if every face had a cell of the level
 * across it: the drift through a face with boundary conditions takes the
 * ghost cell (see mlabeclap_adotx_drift_bndry)
 */
// The row summed as fluxes: fewer live values, so that the loop stays in
// registers. The drift is C/h (u_lo phi_upwind,lo - u_hi phi_upwind,hi).
template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlabeclap_adotx_drift_interior (int i, [[maybe_unused]] int j, [[maybe_unused]] int k, int n,
                                     Array4<T> const& y, Array4<T const> const& x,
                                     MLABecLapDriftCoeffs<T> const& op) noexcept
{
    T const x0 = x(i,j,k,n);
    T r = op.ascalar*op.a(i,j,k)*x0;
    mlabeclap_adotx_drift_dir<0>(i, j, k, n, x, op, x0, r);
#if (AMREX_SPACEDIM > 1)
    mlabeclap_adotx_drift_dir<1>(i, j, k, n, x, op, x0, r);
#endif
#if (AMREX_SPACEDIM > 2)
    mlabeclap_adotx_drift_dir<2>(i, j, k, n, x, op, x0, r);
#endif
    y(i,j,k,n) = r;
}

/**
 * \brief After mlabeclap_adotx_drift_interior on a cell (i,j,k,n) of face
 * \p cdir of the valid box, which takes the ghost cell for the drift through
 * that face: the drift that enters through it brings in the boundary value
 * instead, where the boundary conditions set the ghost cell.
 */
template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlabeclap_adotx_drift_bndry (int cdir, int i, [[maybe_unused]] int j, [[maybe_unused]] int k,
                                  int n, Array4<T> const& y,
                                  Array4<T const> const& x, MLABecLapDriftCoeffs<T> const& op,
                                  MLABecLapDriftBndry<T> const& bd) noexcept
{
    int const d = cdir % AMREX_SPACEDIM;
    IntVect const iv(AMREX_D_DECL(i,j,k));
    IntVect const e = IntVect::TheDimensionVector(d);
    if (cdir < AMREX_SPACEDIM) {
        T const u = op.c[d](iv,n);
        if (u > T(0.0) && bd.m[cdir](iv-e) > 0) {
            y(iv,n) += op.cscalar*op.dxinv[d]*u*(bd.value(cdir, iv-e, n) - x(iv-e,n));
        }
    } else {
        T const u = op.c[d](iv+e,n);
        if (u <= T(0.0) && bd.m[cdir](iv+e) > 0) {
            y(iv,n) -= op.cscalar*op.dxinv[d]*u*(bd.value(cdir, iv+e, n) - x(iv+e,n));
        }
    }
}

//! x /= the diagonal of A at (i,j,k,n), where it is not zero
template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlabeclap_normalize_drift (int i, [[maybe_unused]] int j, [[maybe_unused]] int k, int n,
                                Array4<T> const& x, MLABecLapDriftCoeffs<T> const& op) noexcept
{
    IntVect const iv(AMREX_D_DECL(i,j,k));
    T off, delta;
    T const diag = mlabeclap_drift_row(i, j, k, n, op, MLABecLapDriftBndry<T>{},
                                       Array4<T const>{}, off, delta);
    if (diag != T(0.0)) { x(iv,n) /= diag; }
}

/**
 * \brief Relaxation of cell (i,j,k,n): phi += omega * (rhs - A phi) / D.
 *
 * D is the diagonal of A with the boundary conditions: where the ghost cell
 * across a face of the valid box is set from the cells inside, its diffusive
 * weight times the coefficient \p bd.f of this cell in it is taken off the
 * diagonal. With \p Ax, a Jacobi update with A phi given; without, a
 * Gauss-Seidel update (the caller visits the cells of one color only).
 * \p HasAx: \p Ax is given, known at compile time, so that no neighbor of
 * \p phi is read. Jacobi in a loop that updates \p phi in parallel needs it
 * unless Bndry is mlabeclap_drift_all.
 */
template <int Bndry = mlabeclap_drift_all, bool HasAx = false, typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlabeclap_relax_drift (int i, [[maybe_unused]] int j, [[maybe_unused]] int k, int n,
                            Array4<T> const& phi, Array4<T const> const& rhs,
                            Array4<T const> const& Ax, MLABecLapDriftCoeffs<T> const& op,
                            MLABecLapDriftBndry<T> const& bd, T omega,
                            [[maybe_unused]] bool strict) noexcept
{
    IntVect const iv(AMREX_D_DECL(i,j,k));
    T off, delta;
    // With Ax, off is not needed: no x, so that no neighbor of phi is read
    // (Jacobi updates phi in place, in parallel)
    T const diag = mlabeclap_drift_row<Bndry,!HasAx>(i, j, k, n, op, bd,
                                                     (HasAx || (Bndry == mlabeclap_drift_all && Ax))
                                                     ? Array4<T const>{} : Array4<T const>(phi),
                                                     off, delta);
    T const res = Ax ? rhs(iv,n) - Ax(iv,n) : rhs(iv,n) - (diag*phi(iv,n) - off);
    T const d = diag - delta;
    // The sign of a stable diagonal. Inflow through a Neumann face breaks it,
    // and so does a cell with a = 0 and b = 0 on all its faces whose drift
    // only flows in, where the diagonal is zero. The relaxation leaves such a
    // cell alone instead of dividing by zero. With \p strict (the finest MG
    // level, the user's coefficients), a zero diagonal is an error too.
    [[maybe_unused]] T const ds = d * ((op.bscalar != T(0.0)) ? op.bscalar : -op.cscalar);
    AMREX_ASSERT(strict ? ds > T(0.0) : ds >= T(0.0));
    // Selects rather than a branch, so that the loops can vectorize
    T const upd = omega * res / ((d != T(0.0)) ? d : T(1.0));
    phi(iv,n) += (d != T(0.0)) ? upd : T(0.0);
}

//! A row of mlabeclap_drift_host_loop from cell \p i, with the Bndry mask
//! \p YZ of the row's other directions; \p xlo and \p xhi: whether its first
//! and last cells have checks in x
// Flattened so that the kernels inline into the vectorized loops, but not
// with bounds checks or assertions: there it would inline their error
// reporting into every row, which takes twice the memory and three times the
// time to compile, and more again at a link-time optimized link.
template <int YZ, typename F>
#if !defined(AMREX_BOUND_CHECK) && !defined(AMREX_USE_ASSERTION) && !defined(AMREX_DEBUG)
AMREX_FLATTEN
#endif
void mlabeclap_drift_host_row (int i, int j, int k, int n, int s, int hix, bool xlo, bool xhi,
                               F const& f)
{
    if (xlo) { f.template operator()<YZ|1>(i,j,k,n); i += s; }
    int const iend = xhi ? hix-1 : hix;
    if (s == 1) {
        AMREX_PRAGMA_SIMD
        for (int ii = i; ii <= iend; ++ii) { f.template operator()<YZ>(ii,j,k,n); }
        i = amrex::max(i, iend+1);
    } else {
        for (; i <= iend; i += 2) { f.template operator()<YZ>(i,j,k,n); }
    }
    if (i <= hix) { f.template operator()<YZ|1>(i,j,k,n); }
}

/**
 * \brief Host loop over the cells of tile \p bx of the valid box of \p bd,
 * all of them or those of color \p redblack (0 or 1; -1 for all), calling
 * f.template operator()<Bndry>(i,j,k,n) with the Bndry mask of the kernels:
 * bit d set only where the cell has a face, in direction d, on a face of the
 * valid box with boundary conditions (MLABecLapDriftBndry::has_bndry).
 * With \p redblack = -1 the runs along x are vectorized as independent, so
 * f must not read a cell that another cell's call writes.
 */
// The runs of cells along x with the same mask can vectorize
template <typename T, typename F>
void mlabeclap_drift_host_loop (Box const& bx, MLABecLapDriftBndry<T> const& bd, int ncomp,
                                int redblack, F const& f)
{
    auto const& fb = bd.has_bndry;
    const auto lo = amrex::lbound(bx);
    const auto hi = amrex::ubound(bx);
    const auto vlo = amrex::lbound(bd.vbox);
    const auto vhi = amrex::ubound(bd.vbox);
    int const s = (redblack < 0) ? 1 : 2;
    bool const xhi = fb[AMREX_SPACEDIM] && hi.x == vhi.x;
    for (int n = 0; n < ncomp; ++n) {
    for (int k = lo.z; k <= hi.z; ++k) {
    for (int j = lo.y; j <= hi.y; ++j) {
        int const i = (redblack < 0) ? lo.x : lo.x + ((lo.x+j+k+redblack) & 1);
        bool const xlo = fb[0] && i == vlo.x;
        int yz = 0;
#if (AMREX_SPACEDIM > 1)
        if ((fb[1] && j == vlo.y) || (fb[1+AMREX_SPACEDIM] && j == vhi.y)) { yz |= 2; }
#endif
#if (AMREX_SPACEDIM > 2)
        if ((fb[2] && k == vlo.z) || (fb[2+AMREX_SPACEDIM] && k == vhi.z)) { yz |= 4; }
#endif
        switch (yz) {
        case 0: mlabeclap_drift_host_row<0>(i, j, k, n, s, hi.x, xlo, xhi, f); break;
#if (AMREX_SPACEDIM > 1)
        case 2: mlabeclap_drift_host_row<2>(i, j, k, n, s, hi.x, xlo, xhi, f); break;
#endif
#if (AMREX_SPACEDIM > 2)
        case 4: mlabeclap_drift_host_row<4>(i, j, k, n, s, hi.x, xlo, xhi, f); break;
        case 6: mlabeclap_drift_host_row<6>(i, j, k, n, s, hi.x, xlo, xhi, f); break;
#endif
        default: break;
        }
    }}}
}

/**
 * \brief Add the drift flux -cscalar * c * phi_upwind to \p flux on face
 * \p iv of direction \p d. Outside a boundary face of the valid box, the
 * upwind value is the boundary value of \p bd.
 */
template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlabeclap_flux_drift (IntVect const& iv, int d, int n, Array4<T> const& flux,
                           Array4<T const> const& sol, Array4<T const> const& c,
                           MLABecLapDriftBndry<T> const& bd, T cscalar) noexcept
{
    IntVect const e = IntVect::TheDimensionVector(d);
    T const u = c(iv,n);
    T s;
    if (u > T(0.0)) {
        // From the low side: the face is the low face of cell iv
        s = bd.isBndry(d, iv) ? bd.value(d, iv-e, n) : sol(iv-e,n);
    } else {
        // From the high side: the face is the high face of cell iv-e
        s = bd.isBndry(d+AMREX_SPACEDIM, iv-e) ? bd.value(d+AMREX_SPACEDIM, iv, n) : sol(iv,n);
    }
    flux(iv,n) -= cscalar*u*s;
}

}

#endif
