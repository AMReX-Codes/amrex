#ifndef AMREX_MLMG_1D_K_H_
#define AMREX_MLMG_1D_K_H_
#include <AMReX_Config.H>

namespace amrex {

/**
 * \brief Linear interpolation of cell-centered data by a factor of 2.
 *
 * The coarse neighbors of cell ic that it reads are clamped to the
 * index range [clo, chi]: across a face where the range ends, the coarse
 * value next to the face stands in for the one outside it (an even
 * reflection, as for a Neumann boundary).
 */
template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlmg_lin_cc_interp_r2 (int i, int, int, int n, Array4<T> const& ff,
                            Array4<T const> const& cc,
                            Dim3 const& clo, Dim3 const& chi) noexcept
{
    const int ic = i/2;
    const int in = amrex::Clamp(ic+2*(i-ic*2)-1, clo.x, chi.x);
    ff(i,0,0,n) = T(0.75)*cc(ic,0,0,n) + T(0.25)*cc(in,0,0,n);
}

template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlmg_lin_cc_interp_r2 (int i, int j, int k, int n, Array4<T> const& ff,
                            Array4<T const> const& cc) noexcept
{
    constexpr int lmin = std::numeric_limits<int>::lowest();
    constexpr int lmax = std::numeric_limits<int>::max();
    mlmg_lin_cc_interp_r2(i, j, k, n, ff, cc,
                          Dim3{.x=lmin, .y=lmin, .z=lmin},
                          Dim3{.x=lmax, .y=lmax, .z=lmax});
}

template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlmg_lin_cc_interp_r4 (int i, int, int, int n, Array4<T> const& ff,
                            Array4<T const> const& cc) noexcept
{
    ff(i,0,0,n) = cc(i/4,0,0,n);
}

template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlmg_lin_cc_interp_r2 (Box const& bx, Array4<T> const& ff,
                            Array4<T const> const& cc, int nc,
                            Dim3 const& clo, Dim3 const& chi) noexcept
{
    const auto lo = amrex::lbound(bx);
    const auto hi = amrex::ubound(bx);

    for (int n = 0; n < nc; ++n) {
        AMREX_PRAGMA_SIMD
        for (int i = lo.x; i <= hi.x; ++i) {
            const int ic = i/2;
            const int in = amrex::Clamp(ic+2*(i-ic*2)-1, clo.x, chi.x);
            ff(i,0,0,n) = T(0.75)*cc(ic,0,0,n) + T(0.25)*cc(in,0,0,n);
        }
    }
}

template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlmg_lin_cc_interp_r2 (Box const& bx, Array4<T> const& ff,
                            Array4<T const> const& cc, int nc) noexcept
{
    constexpr int lmin = std::numeric_limits<int>::lowest();
    constexpr int lmax = std::numeric_limits<int>::max();
    mlmg_lin_cc_interp_r2(bx, ff, cc, nc,
                          Dim3{.x=lmin, .y=lmin, .z=lmin},
                          Dim3{.x=lmax, .y=lmax, .z=lmax});
}

template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlmg_lin_cc_interp_r4 (Box const& bx, Array4<T> const& ff,
                            Array4<T const> const& cc, int nc) noexcept
{
    const auto lo = amrex::lbound(bx);
    const auto hi = amrex::ubound(bx);

    for (int n = 0; n < nc; ++n) {
        AMREX_PRAGMA_SIMD
        for (int i = lo.x; i <= hi.x; ++i) {
            const int ic = i/4;
            ff(i,0,0,n) = cc(ic,0,0,n);
        }
    }
}

template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlmg_lin_nd_interp_r2 (int i, int, int, int n, Array4<T> const& fine,
                            Array4<T const> const& crse) noexcept
{
    int ic = amrex::coarsen(i,2);
    bool i_is_odd = (ic*2 != i);
    if (i_is_odd) {
        // Fine node along a horizontal cell edge
        fine(i,0,0,n) = T(0.5)*(crse(ic,0,0,n) + crse(ic+1,0,0,n));
    } else {
        // Fine node coincident with coarse node
        fine(i,0,0,n) = crse(ic,0,0,n);
    }
}

template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlmg_lin_nd_interp_r4 (int i, int, int, int n, Array4<T> const& fine,
                            Array4<T const> const& crse) noexcept
{
    int ic = amrex::coarsen(i,4);
    bool i_injection = (ic*4 == i);
    if (i_injection) {
        fine(i,0,0,n) = crse(ic,0,0,n);
    } else {
        fine(i,0,0,n) = T(0.25)*(crse(ic  ,0,0,n)*T(4*(ic+1)-i)
                               + crse(ic+1,0,0,n)*T(i-4*ic));
    }
}

}

#endif
