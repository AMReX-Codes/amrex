#ifndef AMREX_YAFLUXREGISTER_3D_K_H_
#define AMREX_YAFLUXREGISTER_3D_K_H_
#include <AMReX_Config.H>

#include <AMReX_BaseFab.H>

namespace amrex {

template <typename T, typename F>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void yafluxreg_crseadd (int i, int j, int k, Array4<T> const& d, Array4<int const> const& flag,
                        F const& fx,
                        F const& fy,
                        F const& fz,
                        T dtdx, T dtdy, T dtdz, int nc) noexcept
{
    if (flag(i,j,k) == amrex_yafluxreg_crse_fine_boundary_cell)
    {
        if (flag(i-1,j,k) == amrex_yafluxreg_fine_cell) {
            for (int n = 0; n < nc; ++n) {
                d(i,j,k,n) -= dtdx*fx(i,j,k,n);
            }
        }
        if (flag(i+1,j,k) == amrex_yafluxreg_fine_cell) {
            for (int n = 0; n < nc; ++n) {
                d(i,j,k,n) += dtdx*fx(i+1,j,k,n);
            }
        }

        if (flag(i,j-1,k) == amrex_yafluxreg_fine_cell) {
            for (int n = 0; n < nc; ++n) {
                d(i,j,k,n) -= dtdy*fy(i,j,k,n);
            }
        }
        if (flag(i,j+1,k) == amrex_yafluxreg_fine_cell) {
            for (int n = 0; n < nc; ++n) {
                d(i,j,k,n) += dtdy*fy(i,j+1,k,n);
            }
        }

        if (flag(i,j,k-1) == amrex_yafluxreg_fine_cell) {
            for (int n = 0; n < nc; ++n) {
                d(i,j,k,n) -= dtdz*fz(i,j,k,n);
            }
        }
        if (flag(i,j,k+1) == amrex_yafluxreg_fine_cell) {
            for (int n = 0; n < nc; ++n) {
                d(i,j,k,n) += dtdz*fz(i,j,k+1,n);
            }
        }
    }
}

template <typename T, typename F>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void yafluxreg_crseadd (Box const& bx, Array4<T> const& d, Array4<int const> const& flag,
                        F const& fx,
                        F const& fy,
                        F const& fz,
                        T dtdx, T dtdy, T dtdz, int nc) noexcept
{
    auto const lo = amrex::lbound(bx);
    auto const hi = amrex::ubound(bx);

    for (int k = lo.z; k <= hi.z; ++k) {
    for (int j = lo.y; j <= hi.y; ++j) {
    for (int i = lo.x; i <= hi.x; ++i) {
        yafluxreg_crseadd(i, j, k, d, flag, fx, fy, fz, dtdx, dtdy, dtdz, nc);
    }}}
}

template <typename T, typename F>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void yafluxreg_fineadd (int i, int j, int k, Array4<T> const& d, F const& f,
                        T dtdx, int nc, int dirside, Dim3 const& rr) noexcept
{
    switch (dirside) {
    case 0 :
    {
        const int ii = (i+1)*rr.x;
        for (int n = 0; n < nc; ++n) {
            T* AMREX_RESTRICT dp = &(d(i,j,k,n));
            for (int koff = 0; koff < rr.z; ++koff) {
                const int kk = k*rr.z + koff;
                for (int joff = 0; joff < rr.y; ++joff) {
                    const int jj = j*rr.y + joff;
                    T tmp = -dtdx*f(ii,jj,kk,n);
                    HostDevice::Atomic::Add(dp, tmp);
                }
            }
        }
        break;
    }
    case 1 :
    {
        const int ii = i*rr.x;
        for (int n = 0; n < nc; ++n) {
            T* AMREX_RESTRICT dp = &(d(i,j,k,n));
            for (int koff = 0; koff < rr.z; ++koff) {
                const int kk = k*rr.z + koff;
                for (int joff = 0; joff < rr.y; ++joff) {
                    const int jj = j*rr.y + joff;
                    T tmp = dtdx*f(ii,jj,kk,n);
                    HostDevice::Atomic::Add(dp, tmp);
                }
            }
        }
        break;
    }
    case 2 :
    {
        const int jj = (j+1)*rr.y;
        for (int n = 0; n < nc; ++n) {
            T* AMREX_RESTRICT dp = &(d(i,j,k,n));
            for (int koff = 0; koff < rr.z; ++koff) {
                const int kk = k*rr.z + koff;
                for (int ioff = 0; ioff < rr.x; ++ioff) {
                    const int ii = i*rr.x + ioff;
                    T tmp = -dtdx*f(ii,jj,kk,n);
                    HostDevice::Atomic::Add(dp, tmp);
                }
            }
        }
        break;
    }
    case 3 :
    {
        const int jj = j*rr.y;
        for (int n = 0; n < nc; ++n) {
            T* AMREX_RESTRICT dp = &(d(i,j,k,n));
            for (int koff = 0; koff < rr.z; ++koff) {
                const int kk = k*rr.z + koff;
                for (int ioff = 0; ioff < rr.x; ++ioff) {
                    const int ii = i*rr.x + ioff;
                    T tmp = dtdx*f(ii,jj,kk,n);
                    HostDevice::Atomic::Add(dp, tmp);
                }
            }
        }
        break;
    }
    case 4 :
    {
        const int kk = (k+1)*rr.z;
        for (int n = 0; n < nc; ++n) {
            T* AMREX_RESTRICT dp = &(d(i,j,k,n));
            for (int joff = 0; joff < rr.y; ++joff) {
                const int jj = j*rr.y + joff;
                for (int ioff = 0; ioff < rr.x; ++ioff) {
                    const int ii = i*rr.x + ioff;
                    T tmp = -dtdx*f(ii,jj,kk,n);
                    HostDevice::Atomic::Add(dp, tmp);
                }
            }
        }
        break;
    }
    default:
    {
        const int kk = k*rr.z;
        for (int n = 0; n < nc; ++n) {
            T* AMREX_RESTRICT dp = &(d(i,j,k,n));
            for (int joff = 0; joff < rr.y; ++joff) {
                const int jj = j*rr.y + joff;
                for (int ioff = 0; ioff < rr.x; ++ioff) {
                    const int ii = i*rr.x + ioff;
                    T tmp = dtdx*f(ii,jj,kk,n);
                    HostDevice::Atomic::Add(dp, tmp);
                }
            }
        }
    }
    }
}

//! Uses only the low layer of bx in direction dirside/2.
template <typename T, typename F>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void yafluxreg_fineadd (Box const& bx, Array4<T> const& d, F const& f,
                        T dtdx, int nc, int dirside, Dim3 const& rr) noexcept
{
    const auto lo = amrex::lbound(bx);
    auto hi = amrex::ubound(bx);
    const int dir = dirside/2;
    if (dir == 0) {
        hi.x = lo.x;
    } else if (dir == 1) {
        hi.y = lo.y;
    } else {
        hi.z = lo.z;
    }

    for (int k = lo.z; k <= hi.z; ++k) {
    for (int j = lo.y; j <= hi.y; ++j) {
    for (int i = lo.x; i <= hi.x; ++i) {
        yafluxreg_fineadd(i, j, k, d, f, dtdx, nc, dirside, rr);
    }}}
}

}
#endif
