#ifndef AMREX_MLNODETENSORLAP_1D_K_H_
#define AMREX_MLNODETENSORLAP_1D_K_H_
#include <AMReX_Config.H>

namespace amrex {

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlndtslap_interpadd (int i, int, int, Array4<Real> const& fine,
                          Array4<Real const> const& crse, Array4<int const> const& msk) noexcept
{
    if (!msk(i,0,0)) {
        int ic = amrex::coarsen(i,2);
        if (ic*2 != i) {
            fine(i,0,0) += (crse(ic,0,0)+crse(ic+1,0,0))*Real(0.5);
        } else {
            fine(i,0,0) += crse(ic,0,0);
        }
    }
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlndtslap_semi_interpadd (int, int, int, Array4<Real> const&,
                               Array4<Real const> const&, Array4<int const> const&,
                               int) noexcept
{
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlndtslap_adotx (int i, int, int, Array4<Real> const& y, Array4<Real const> const& x,
                      Array4<int const> const& msk,
                      GpuArray<Real,MLNodeTensorLaplacian::nelems> const& s) noexcept
{
    if (msk(i,0,0)) {
        y(i,0,0) = Real(0.0);
    } else {
        y(i,0,0) = s[0] * (x(i-1,0,0) + x(i+1,0,0)) - Real(2.)*s[0] * x(i,0,0);
    }
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlndtslap_gauss_seidel (int i, int, int, Array4<Real> const& sol,
                             Array4<Real const> const& rhs, Array4<int const> const& msk,
                             GpuArray<Real,MLNodeTensorLaplacian::nelems> const& s) noexcept
{
    if (msk(i,0,0)) {
        sol(i,0,0) = Real(0.0);
    } else {
        // No over-relaxation: red-black Gauss-Seidel makes the 1D V-cycle exact.
        sol(i,0,0) = (rhs(i,0,0) - s[0] * (sol(i-1,0,0) + sol(i+1,0,0))) / (Real(-2.)*s[0]);
    }
}

}

#endif
