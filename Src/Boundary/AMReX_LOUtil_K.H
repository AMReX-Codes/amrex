#ifndef AMREX_LO_UTIL_K_H_
#define AMREX_LO_UTIL_K_H_
#include <AMReX_Config.H>

#include <AMReX_GpuQualifiers.H>
#include <AMReX_REAL.H>

namespace amrex {

//  polyInterpCoeff:
//
//  This routine returns the Lagrange interpolating coefficients for a
//  polynomial through N points, evaluated at xInt (see Numerical Recipes,
//  v2, p102, e.g.):
//
//          (x-x2)(x-x3)...(x-xN)              (x-x1)(x-x2)...(x-x(N-1))
//  P(x) = ----------------------- y1  + ... + ------------------------  yN
//         (x1-x2)(x1-x3)...(x1-xN)            (x1-x2)(x1-x3)...(x1-xN)
//
//  P(xInt) = sum_(i=1)^(N) y[i]*c[i]

template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void poly_interp_coeff (T xInt, T const* AMREX_RESTRICT x, int N, T* AMREX_RESTRICT c) noexcept
{
    for (int j = 0; j < N; ++j) {
        T num = T(1.0), den = T(1.0);
        for (int i = 0; i < N; ++i) {
            if (i != j) {
                num *= xInt-x[i];
                den *= x[j]-x[i];
            }
        }
        c[j] = num / den;
    }
}

template <int N, typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void poly_interp_coeff (T xInt, T const* AMREX_RESTRICT x, T* AMREX_RESTRICT c) noexcept
{
    for (int j = 0; j < N; ++j) {
        T num = T(1.0), den = T(1.0);
        for (int i = 0; i < N; ++i) {
            if (i != j) {
                num *= xInt-x[i];
                den *= x[j]-x[i];
            }
        }
        c[j] = num / den;
    }
}

//! Maximum order of the Dirichlet boundary extrapolation: \p maxorder, but at
//! most 3 when the boundary value is more than 1.5 cells from the face (\p bcl
//! times \p dxinv, e.g. 2 at ratio-4 coarse/fine faces). Order 4 there makes
//! multigrid diverge.
template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
int lo_bc_maxorder (int maxorder, T bcl, T dxinv) noexcept
{
    return ((maxorder > 3) && (bcl*dxinv > T(1.51))) ? 3 : maxorder;
}

}

#endif
