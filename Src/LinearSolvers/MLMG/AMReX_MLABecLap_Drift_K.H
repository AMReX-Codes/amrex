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
 */

namespace amrex {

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

/**
 * \brief The row of cell (iv,n): returns the diagonal, and sets \p off to the
 * sum of the neighbor weights times \p x (when \p x is given) and \p delta to
 * the boundary folding of mlabeclap_relax_drift (when \p bd has \p f).
 *
 * It includes the A and B terms of MLABecLaplacian's stencil, so that apply,
 * normalize and the relaxation use exactly the same row. The drift through a
 * boundary face of the valid box brings in the boundary value of \p bd (see
 * the file documentation), which does not depend on the cells inside, so it
 * adds nothing to \p delta.
 */
template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
T mlabeclap_drift_row (IntVect const& iv, int n, MLABecLapDriftCoeffs<T> const& op,
                       MLABecLapDriftBndry<T> const& bd, Array4<T const> const& x,
                       T& off, T& delta) noexcept
{
    T diag = op.ascalar*op.a(iv);
    off = T(0.0);
    delta = T(0.0);
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        IntVect const e = IntVect::TheDimensionVector(d);
        T const dhb = op.bscalar*op.dxinv[d]*op.dxinv[d];
        T const dhc = op.cscalar*op.dxinv[d];
        T const wmb = dhb*op.b[d](iv,n);
        T const wpb = dhb*op.b[d](iv+e,n);
        T const um = op.c[d](iv,n);
        T const up = op.c[d](iv+e,n);
        diag += wmb + wpb;
        // The drift parts of the neighbor weights. The low face adds
        // +dhc*um*phi_upwind, the high face -dhc*up*phi_upwind.
        T wmc = T(0.0);
        T wpc = T(0.0);
        if (um > T(0.0)) { wmc = -dhc*um; } else { diag += dhc*um; }
        if (up > T(0.0)) { diag -= dhc*up; } else { wpc = dhc*up; }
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
    }
    return diag;
}

//! y = A x at (i,j,k,n)
template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlabeclap_adotx_drift (int i, [[maybe_unused]] int j, [[maybe_unused]] int k, int n,
                            Array4<T> const& y, Array4<T const> const& x,
                            MLABecLapDriftCoeffs<T> const& op,
                            MLABecLapDriftBndry<T> const& bd) noexcept
{
    IntVect const iv(AMREX_D_DECL(i,j,k));
    T off, delta;
    T const diag = mlabeclap_drift_row(iv, n, op, bd, x, off, delta);
    y(iv,n) = diag*x(iv,n) - off;
}

//! x /= the diagonal of A at (i,j,k,n), where it is not zero
template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlabeclap_normalize_drift (int i, [[maybe_unused]] int j, [[maybe_unused]] int k, int n,
                                Array4<T> const& x, MLABecLapDriftCoeffs<T> const& op) noexcept
{
    IntVect const iv(AMREX_D_DECL(i,j,k));
    T off, delta;
    T const diag = mlabeclap_drift_row(iv, n, op, MLABecLapDriftBndry<T>{},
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
 */
template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlabeclap_relax_drift (int i, [[maybe_unused]] int j, [[maybe_unused]] int k, int n,
                            Array4<T> const& phi, Array4<T const> const& rhs,
                            Array4<T const> const& Ax, MLABecLapDriftCoeffs<T> const& op,
                            MLABecLapDriftBndry<T> const& bd, T omega,
                            [[maybe_unused]] bool strict) noexcept
{
    IntVect const iv(AMREX_D_DECL(i,j,k));
    T off, delta;
    T const diag = mlabeclap_drift_row(iv, n, op, bd,
                                       Ax ? Array4<T const>{} : Array4<T const>(phi),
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
    if (d != T(0.0)) {
        phi(iv,n) += omega * res / d;
    }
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
