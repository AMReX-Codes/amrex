#ifndef AMREX_MLABECLAP_3D_K_H_
#define AMREX_MLABECLAP_3D_K_H_
#include <AMReX_Config.H>
#include <AMReX_Vector.H>

namespace amrex {

template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlabeclap_adotx (int i, int j, int k, int n, Array4<T> const& y,
                      Array4<T const> const& x,
                      Array4<T const> const& a,
                      Array4<T const> const& bX,
                      Array4<T const> const& bY,
                      Array4<T const> const& bZ,
                      GpuArray<T,AMREX_SPACEDIM> const& dxinv,
                      T alpha, T beta) noexcept
{
    const T dhx = beta*dxinv[0]*dxinv[0];
    const T dhy = beta*dxinv[1]*dxinv[1];
    const T dhz = beta*dxinv[2]*dxinv[2];
    y(i,j,k,n) = alpha*a(i,j,k)*x(i,j,k,n)
        - dhx * (bX(i+1,j,k,n)*(x(i+1,j,k,n) - x(i  ,j,k,n))
               - bX(i  ,j,k,n)*(x(i  ,j,k,n) - x(i-1,j,k,n)))
        - dhy * (bY(i,j+1,k,n)*(x(i,j+1,k,n) - x(i,j  ,k,n))
               - bY(i,j  ,k,n)*(x(i,j  ,k,n) - x(i,j-1,k,n)))
        - dhz * (bZ(i,j,k+1,n)*(x(i,j,k+1,n) - x(i,j,k  ,n))
               - bZ(i,j,k  ,n)*(x(i,j,k  ,n) - x(i,j,k-1,n)));
}

template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlabeclap_adotx_os (int i, int j, int k, int n, Array4<T> const& y,
                         Array4<T const> const& x,
                         Array4<T const> const& a,
                         Array4<T const> const& bX,
                         Array4<T const> const& bY,
                         Array4<T const> const& bZ,
                         Array4<int const> const& osm,
                         GpuArray<T,AMREX_SPACEDIM> const& dxinv,
                         T alpha, T beta) noexcept
{
    const T dhx = beta*dxinv[0]*dxinv[0];
    const T dhy = beta*dxinv[1]*dxinv[1];
    const T dhz = beta*dxinv[2]*dxinv[2];
    if (osm(i,j,k) == 0) {
        y(i,j,k,n) = T(0.0);
    } else {
        y(i,j,k,n) = alpha*a(i,j,k)*x(i,j,k,n)
            - dhx * (bX(i+1,j,k,n)*(x(i+1,j,k,n) - x(i  ,j,k,n))
                   - bX(i  ,j,k,n)*(x(i  ,j,k,n) - x(i-1,j,k,n)))
            - dhy * (bY(i,j+1,k,n)*(x(i,j+1,k,n) - x(i,j  ,k,n))
                   - bY(i,j  ,k,n)*(x(i,j  ,k,n) - x(i,j-1,k,n)))
            - dhz * (bZ(i,j,k+1,n)*(x(i,j,k+1,n) - x(i,j,k  ,n))
                   - bZ(i,j,k  ,n)*(x(i,j,k  ,n) - x(i,j,k-1,n)));
    }
}

template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlabeclap_normalize (int i, int j, int k, int n, Array4<T> const& x,
                          Array4<T const> const& a,
                          Array4<T const> const& bX,
                          Array4<T const> const& bY,
                          Array4<T const> const& bZ,
                          GpuArray<T,AMREX_SPACEDIM> const& dxinv,
                          T alpha, T beta) noexcept
{
    const T dhx = beta*dxinv[0]*dxinv[0];
    const T dhy = beta*dxinv[1]*dxinv[1];
    const T dhz = beta*dxinv[2]*dxinv[2];
    x(i,j,k,n) /= alpha*a(i,j,k)
        + dhx*(bX(i,j,k,n)+bX(i+1,j,k,n))
        + dhy*(bY(i,j,k,n)+bY(i,j+1,k,n))
        + dhz*(bZ(i,j,k,n)+bZ(i,j,k+1,n));
}

template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlabeclap_flux_x (Box const& box, Array4<T> const& fx, Array4<T const> const& sol,
                       Array4<T const> const& bx, T fac, int ncomp) noexcept
{
    const auto lo = amrex::lbound(box);
    const auto hi = amrex::ubound(box);

    for (int n = 0; n < ncomp; ++n) {
    for         (int k = lo.z; k <= hi.z; ++k) {
        for     (int j = lo.y; j <= hi.y; ++j) {
            AMREX_PRAGMA_SIMD
            for (int i = lo.x; i <= hi.x; ++i) {
                fx(i,j,k,n) = -fac*bx(i,j,k,n)*(sol(i,j,k,n)-sol(i-1,j,k,n));
            }
        }
    }
    }
}

template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlabeclap_flux_xface (Box const& box, Array4<T> const& fx, Array4<T const> const& sol,
                           Array4<T const> const& bx, T fac, int xlen, int ncomp) noexcept
{
    const auto lo = amrex::lbound(box);
    const auto hi = amrex::ubound(box);

    for (int n = 0; n < ncomp; ++n) {
    for         (int k = lo.z; k <= hi.z; ++k) {
        for     (int j = lo.y; j <= hi.y; ++j) {
            int i = lo.x;
            fx(i,j,k,n) = -fac*bx(i,j,k,n)*(sol(i,j,k,n)-sol(i-1,j,k,n));
            i += xlen;
            fx(i,j,k,n) = -fac*bx(i,j,k,n)*(sol(i,j,k,n)-sol(i-1,j,k,n));
        }
    }
    }
}

template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlabeclap_flux_y (Box const& box, Array4<T> const& fy, Array4<T const> const& sol,
                       Array4<T const> const& by, T fac, int ncomp) noexcept
{
    const auto lo = amrex::lbound(box);
    const auto hi = amrex::ubound(box);

    for (int n = 0; n < ncomp; ++n) {
    for         (int k = lo.z; k <= hi.z; ++k) {
        for     (int j = lo.y; j <= hi.y; ++j) {
            AMREX_PRAGMA_SIMD
            for (int i = lo.x; i <= hi.x; ++i) {
                fy(i,j,k,n) = -fac*by(i,j,k,n)*(sol(i,j,k,n)-sol(i,j-1,k,n));
            }
        }
    }
    }
}

template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlabeclap_flux_yface (Box const& box, Array4<T> const& fy, Array4<T const> const& sol,
                           Array4<T const> const& by, T fac, int ylen, int ncomp) noexcept
{
    const auto lo = amrex::lbound(box);
    const auto hi = amrex::ubound(box);

    for (int n = 0; n < ncomp; ++n) {
    for     (int k = lo.z; k <= hi.z; ++k) {
        int j = lo.y;
        AMREX_PRAGMA_SIMD
        for (int i = lo.x; i <= hi.x; ++i) {
            fy(i,j,k,n) = -fac*by(i,j,k,n)*(sol(i,j,k,n)-sol(i,j-1,k,n));
        }
        j += ylen;
        AMREX_PRAGMA_SIMD
        for (int i = lo.x; i <= hi.x; ++i) {
            fy(i,j,k,n) = -fac*by(i,j,k,n)*(sol(i,j,k,n)-sol(i,j-1,k,n));
        }
    }
    }
}

template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlabeclap_flux_z (Box const& box, Array4<T> const& fz, Array4<T const> const& sol,
                       Array4<T const> const& bz, T fac, int ncomp) noexcept
{
    const auto lo = amrex::lbound(box);
    const auto hi = amrex::ubound(box);

    for (int n = 0; n < ncomp; ++n) {
    for         (int k = lo.z; k <= hi.z; ++k) {
        for     (int j = lo.y; j <= hi.y; ++j) {
            AMREX_PRAGMA_SIMD
            for (int i = lo.x; i <= hi.x; ++i) {
                fz(i,j,k,n) = -fac*bz(i,j,k,n)*(sol(i,j,k,n)-sol(i,j,k-1,n));
            }
        }
    }
    }
}

template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void mlabeclap_flux_zface (Box const& box, Array4<T> const& fz, Array4<T const> const& sol,
                           Array4<T const> const& bz, T fac, int zlen, int ncomp) noexcept
{
    const auto lo = amrex::lbound(box);
    const auto hi = amrex::ubound(box);

    for (int n = 0; n < ncomp; ++n) {
    int k = lo.z;
    for     (int j = lo.y; j <= hi.y; ++j) {
        AMREX_PRAGMA_SIMD
        for (int i = lo.x; i <= hi.x; ++i) {
            fz(i,j,k,n) = -fac*bz(i,j,k,n)*(sol(i,j,k,n)-sol(i,j,k-1,n));
        }
    }

    k += zlen;
    for     (int j = lo.y; j <= hi.y; ++j) {
        AMREX_PRAGMA_SIMD
        for (int i = lo.x; i <= hi.x; ++i) {
            fz(i,j,k,n) = -fac*bz(i,j,k,n)*(sol(i,j,k,n)-sol(i,j,k-1,n));
        }
    }
    }
}

template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void abec_gsrb (int i, int j, int k, int n, Array4<T> const& phi, Array4<T const> const& rhs,
                T alpha, Array4<T const> const& a,
                T dhx, T dhy, T dhz,
                Array4<T const> const& bX, Array4<T const> const& bY,
                Array4<T const> const& bZ,
                Array4<int const> const& m0, Array4<int const> const& m2,
                Array4<int const> const& m4,
                Array4<int const> const& m1, Array4<int const> const& m3,
                Array4<int const> const& m5,
                Array4<T const> const& f0, Array4<T const> const& f2,
                Array4<T const> const& f4,
                Array4<T const> const& f1, Array4<T const> const& f3,
                Array4<T const> const& f5,
                Box const& vbox, int redblack) noexcept
{
    constexpr T omega = T(1.15);

    if ((i+j+k+redblack)%2 == 0) {
        const auto vlo = amrex::lbound(vbox);
        const auto vhi = amrex::ubound(vbox);

        T cf0 = (i == vlo.x && m0(vlo.x-1,j,k) > 0)
            ? f0(vlo.x,j,k,n) : T(0.0);
        T cf1 = (j == vlo.y && m1(i,vlo.y-1,k) > 0)
            ? f1(i,vlo.y,k,n) : T(0.0);
        T cf2 = (k == vlo.z && m2(i,j,vlo.z-1) > 0)
            ? f2(i,j,vlo.z,n) : T(0.0);
        T cf3 = (i == vhi.x && m3(vhi.x+1,j,k) > 0)
            ? f3(vhi.x,j,k,n) : T(0.0);
        T cf4 = (j == vhi.y && m4(i,vhi.y+1,k) > 0)
            ? f4(i,vhi.y,k,n) : T(0.0);
        T cf5 = (k == vhi.z && m5(i,j,vhi.z+1) > 0)
            ? f5(i,j,vhi.z,n) : T(0.0);

        T gamma = alpha*a(i,j,k)
            +   dhx*(bX(i,j,k,n)+bX(i+1,j,k,n))
            +   dhy*(bY(i,j,k,n)+bY(i,j+1,k,n))
            +   dhz*(bZ(i,j,k,n)+bZ(i,j,k+1,n));

        T g_m_d = gamma
            - (dhx*(bX(i,j,k,n)*cf0 + bX(i+1,j,k,n)*cf3)
            +  dhy*(bY(i,j,k,n)*cf1 + bY(i,j+1,k,n)*cf4)
            +  dhz*(bZ(i,j,k,n)*cf2 + bZ(i,j,k+1,n)*cf5));

        T rho =  dhx*( bX(i  ,j,k,n)*phi(i-1,j,k,n)
               +       bX(i+1,j,k,n)*phi(i+1,j,k,n) )
               + dhy*( bY(i,j  ,k,n)*phi(i,j-1,k,n)
               +       bY(i,j+1,k,n)*phi(i,j+1,k,n) )
               + dhz*( bZ(i,j,k  ,n)*phi(i,j,k-1,n)
               +       bZ(i,j,k+1,n)*phi(i,j,k+1,n) );

        T res =  rhs(i,j,k,n) - (gamma*phi(i,j,k,n) - rho);
        phi(i,j,k,n) = phi(i,j,k,n) + omega/g_m_d * res;
    }
}

template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void abec_gsrb_os (int i, int j, int k, int n,
                   Array4<T> const& phi, Array4<T const> const& rhs,
                   T alpha, Array4<T const> const& a,
                   T dhx, T dhy, T dhz,
                   Array4<T const> const& bX, Array4<T const> const& bY,
                   Array4<T const> const& bZ,
                   Array4<int const> const& m0, Array4<int const> const& m2,
                   Array4<int const> const& m4,
                   Array4<int const> const& m1, Array4<int const> const& m3,
                   Array4<int const> const& m5,
                   Array4<T const> const& f0, Array4<T const> const& f2,
                   Array4<T const> const& f4,
                   Array4<T const> const& f1, Array4<T const> const& f3,
                   Array4<T const> const& f5,
                   Array4<int const> const& osm,
                   Box const& vbox, int redblack) noexcept
{
    constexpr T omega = T(1.15);

    if ((i+j+k+redblack)%2 == 0) {
        if (osm(i,j,k) == 0) {
            phi(i,j,k,n) = T(0.0);
        } else {
            const auto vlo = amrex::lbound(vbox);
            const auto vhi = amrex::ubound(vbox);

            T cf0 = (i == vlo.x && m0(vlo.x-1,j,k) > 0)
                ? f0(vlo.x,j,k,n) : T(0.0);
            T cf1 = (j == vlo.y && m1(i,vlo.y-1,k) > 0)
                ? f1(i,vlo.y,k,n) : T(0.0);
            T cf2 = (k == vlo.z && m2(i,j,vlo.z-1) > 0)
                ? f2(i,j,vlo.z,n) : T(0.0);
            T cf3 = (i == vhi.x && m3(vhi.x+1,j,k) > 0)
                ? f3(vhi.x,j,k,n) : T(0.0);
            T cf4 = (j == vhi.y && m4(i,vhi.y+1,k) > 0)
                ? f4(i,vhi.y,k,n) : T(0.0);
            T cf5 = (k == vhi.z && m5(i,j,vhi.z+1) > 0)
                ? f5(i,j,vhi.z,n) : T(0.0);

            T gamma = alpha*a(i,j,k)
                +   dhx*(bX(i,j,k,n)+bX(i+1,j,k,n))
                +   dhy*(bY(i,j,k,n)+bY(i,j+1,k,n))
                +   dhz*(bZ(i,j,k,n)+bZ(i,j,k+1,n));

            T g_m_d = gamma
                - (dhx*(bX(i,j,k,n)*cf0 + bX(i+1,j,k,n)*cf3)
                +  dhy*(bY(i,j,k,n)*cf1 + bY(i,j+1,k,n)*cf4)
                +  dhz*(bZ(i,j,k,n)*cf2 + bZ(i,j,k+1,n)*cf5));

            T rho =  dhx*( bX(i  ,j,k,n)*phi(i-1,j,k,n)
                   +       bX(i+1,j,k,n)*phi(i+1,j,k,n) )
                   + dhy*( bY(i,j  ,k,n)*phi(i,j-1,k,n)
                   +       bY(i,j+1,k,n)*phi(i,j+1,k,n) )
                   + dhz*( bZ(i,j,k  ,n)*phi(i,j,k-1,n)
                   +       bZ(i,j,k+1,n)*phi(i,j,k+1,n) );

            T res =  rhs(i,j,k,n) - (gamma*phi(i,j,k,n) - rho);
            phi(i,j,k,n) = phi(i,j,k,n) + omega/g_m_d * res;
        }
    }
}

template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void abec_jacobi (int i, int j, int k, int n, Array4<T> const& phi,
                  Array4<T const> const& rhs, Array4<T const> const& Ax,
                  T alpha, Array4<T const> const& a,
                  T dhx, T dhy, T dhz,
                  Array4<T const> const& bX, Array4<T const> const& bY,
                  Array4<T const> const& bZ,
                  Array4<int const> const& m0, Array4<int const> const& m2,
                  Array4<int const> const& m4,
                  Array4<int const> const& m1, Array4<int const> const& m3,
                  Array4<int const> const& m5,
                  Array4<T const> const& f0, Array4<T const> const& f2,
                  Array4<T const> const& f4,
                  Array4<T const> const& f1, Array4<T const> const& f3,
                  Array4<T const> const& f5,
                  Box const& vbox) noexcept
{
    const auto vlo = amrex::lbound(vbox);
    const auto vhi = amrex::ubound(vbox);

    T cf0 = (i == vlo.x && m0(vlo.x-1,j,k) > 0)
        ? f0(vlo.x,j,k,n) : T(0.0);
    T cf1 = (j == vlo.y && m1(i,vlo.y-1,k) > 0)
        ? f1(i,vlo.y,k,n) : T(0.0);
    T cf2 = (k == vlo.z && m2(i,j,vlo.z-1) > 0)
        ? f2(i,j,vlo.z,n) : T(0.0);
    T cf3 = (i == vhi.x && m3(vhi.x+1,j,k) > 0)
        ? f3(vhi.x,j,k,n) : T(0.0);
    T cf4 = (j == vhi.y && m4(i,vhi.y+1,k) > 0)
        ? f4(i,vhi.y,k,n) : T(0.0);
    T cf5 = (k == vhi.z && m5(i,j,vhi.z+1) > 0)
        ? f5(i,j,vhi.z,n) : T(0.0);

    T gamma = alpha*a(i,j,k)
        +   dhx*(bX(i,j,k,n)+bX(i+1,j,k,n))
        +   dhy*(bY(i,j,k,n)+bY(i,j+1,k,n))
        +   dhz*(bZ(i,j,k,n)+bZ(i,j,k+1,n));

    T g_m_d = gamma
        - (dhx*(bX(i,j,k,n)*cf0 + bX(i+1,j,k,n)*cf3)
        +  dhy*(bY(i,j,k,n)*cf1 + bY(i,j+1,k,n)*cf4)
        +  dhz*(bZ(i,j,k,n)*cf2 + bZ(i,j,k+1,n)*cf5));

    phi(i,j,k,n) += T(2.0/3.0) * (rhs(i,j,k,n) - Ax(i,j,k,n)) / g_m_d;
}

template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void abec_jacobi_os (int i, int j, int k, int n,
                     Array4<T> const& phi, Array4<T const> const& rhs,
                     Array4<T const> const& Ax,
                     T alpha, Array4<T const> const& a,
                     T dhx, T dhy, T dhz,
                     Array4<T const> const& bX, Array4<T const> const& bY,
                     Array4<T const> const& bZ,
                     Array4<int const> const& m0, Array4<int const> const& m2,
                     Array4<int const> const& m4,
                     Array4<int const> const& m1, Array4<int const> const& m3,
                     Array4<int const> const& m5,
                     Array4<T const> const& f0, Array4<T const> const& f2,
                     Array4<T const> const& f4,
                     Array4<T const> const& f1, Array4<T const> const& f3,
                     Array4<T const> const& f5,
                     Array4<int const> const& osm,
                     Box const& vbox) noexcept
{
    if (osm(i,j,k) == 0) {
        phi(i,j,k,n) = T(0.0);
    } else {
        const auto vlo = amrex::lbound(vbox);
        const auto vhi = amrex::ubound(vbox);

        T cf0 = (i == vlo.x && m0(vlo.x-1,j,k) > 0)
            ? f0(vlo.x,j,k,n) : T(0.0);
        T cf1 = (j == vlo.y && m1(i,vlo.y-1,k) > 0)
            ? f1(i,vlo.y,k,n) : T(0.0);
        T cf2 = (k == vlo.z && m2(i,j,vlo.z-1) > 0)
            ? f2(i,j,vlo.z,n) : T(0.0);
        T cf3 = (i == vhi.x && m3(vhi.x+1,j,k) > 0)
            ? f3(vhi.x,j,k,n) : T(0.0);
        T cf4 = (j == vhi.y && m4(i,vhi.y+1,k) > 0)
            ? f4(i,vhi.y,k,n) : T(0.0);
        T cf5 = (k == vhi.z && m5(i,j,vhi.z+1) > 0)
            ? f5(i,j,vhi.z,n) : T(0.0);

        T gamma = alpha*a(i,j,k)
            +   dhx*(bX(i,j,k,n)+bX(i+1,j,k,n))
            +   dhy*(bY(i,j,k,n)+bY(i,j+1,k,n))
            +   dhz*(bZ(i,j,k,n)+bZ(i,j,k+1,n));

        T g_m_d = gamma
            - (dhx*(bX(i,j,k,n)*cf0 + bX(i+1,j,k,n)*cf3)
            +  dhy*(bY(i,j,k,n)*cf1 + bY(i,j+1,k,n)*cf4)
            +  dhz*(bZ(i,j,k,n)*cf2 + bZ(i,j,k+1,n)*cf5));

        phi(i,j,k,n) += T(2.0/3.0) * (rhs(i,j,k,n) - Ax(i,j,k,n)) / g_m_d;
    }
}

template <typename T>
AMREX_FORCE_INLINE
void tridiagonal_solve (T* a_ls, T* b_ls, T* c_ls, T* r_ls, T* u_ls, T* gam, int ilen)
{
    T bet = b_ls[0];
    u_ls[0] = r_ls[0] / bet;

    for (int i = 1; i <= ilen - 1; i++) {
        gam[i] = c_ls[i-1] / bet;
        bet = b_ls[i] - a_ls[i]*gam[i];
        if (bet == 0) { amrex::Abort(">>>TRIDIAG FAILED"); }
        u_ls[i] = (r_ls[i]-a_ls[i]*u_ls[i-1]) / bet;
    }
    for (int i = ilen-2; i >= 0; i--) {
        u_ls[i] = u_ls[i] - gam[i+1]*u_ls[i+1];
    }
}

template <typename T>
AMREX_FORCE_INLINE
void abec_gsrb_with_line_solve (
                Box const& box, Array4<T> const& phi, Array4<T const> const& rhs,
                T alpha, Array4<T const> const& a,
                T dhx, T dhy, T dhz,
                Array4<T const> const& bX, Array4<T const> const& bY,
                Array4<T const> const& bZ,
                Array4<int const> const& m0, Array4<int const> const& m2,
                Array4<int const> const& m4,
                Array4<int const> const& m1, Array4<int const> const& m3,
                Array4<int const> const& m5,
                Array4<T const> const& f0, Array4<T const> const& f2,
                Array4<T const> const& f4,
                Array4<T const> const& f1, Array4<T const> const& f3,
                Array4<T const> const& f5,
                Box const& vbox, int redblack, int nc)
{
    // Each tridiagonal line must span the whole valid box, because the
    // boundary masks below are tested at the valid box faces.
    AMREX_ASSERT(box == vbox);

    const auto lo = amrex::lbound(box);
    const auto hi = amrex::ubound(box);
    const auto vlo = amrex::lbound(vbox);
    const auto vhi = amrex::ubound(vbox);

    // idir is the direction in which we will do the tridiagonal solve --
    //    it should be the direction in which the mesh spacing is much larger
    //    than in the other directions
    int idir = 2;
    int ilen = hi.z - lo.z + 1;

    if ( (dhx <= dhy) && (dhz <= dhy) ) {
        idir = 1;
        ilen = hi.y - lo.y + 1;
    }
    if ( (dhy <= dhx) && (dhz <= dhx) ) {
        idir = 0;
        ilen = hi.x - lo.x + 1;
    }

    Vector<T> ls_scratch(6*static_cast<std::size_t>(ilen));
    T* a_ls = ls_scratch.data();
    T* b_ls = a_ls + ilen;
    T* c_ls = b_ls + ilen;
    T* r_ls = c_ls + ilen;
    T* u_ls = r_ls + ilen;
    T* gam  = u_ls + ilen;

    // No SIMD pragma on the transverse loops: the scratch arrays above are
    // reused by every line.
    if (idir == 2) {
        for (int n = 0; n < nc; ++n) {
            for (int j = lo.y; j <= hi.y; ++j) {
                for (int i = lo.x; i <= hi.x; ++i) {
                    if ((i+j+redblack)%2 == 0) {

                        for (int k = lo.z; k <= hi.z; ++k)
                        {
                            T gamma = alpha*a(i,j,k)
                                +   dhx*(bX(i,j,k,n)+bX(i+1,j,k,n))
                                +   dhy*(bY(i,j,k,n)+bY(i,j+1,k,n))
                                +   dhz*(bZ(i,j,k,n)+bZ(i,j,k+1,n));

                            T cf0 = (i == vlo.x && m0(vlo.x-1,j,k) > 0)
                                ? f0(vlo.x,j,k,n) : T(0.0);
                            T cf1 = (j == vlo.y && m1(i,vlo.y-1,k) > 0)
                                ? f1(i,vlo.y,k,n) : T(0.0);
                            T cf2 = (k == vlo.z && m2(i,j,vlo.z-1) > 0)
                                ? f2(i,j,vlo.z,n) : T(0.0);
                            T cf3 = (i == vhi.x && m3(vhi.x+1,j,k) > 0)
                                ? f3(vhi.x,j,k,n) : T(0.0);
                            T cf4 = (j == vhi.y && m4(i,vhi.y+1,k) > 0)
                                ? f4(i,vhi.y,k,n) : T(0.0);
                            T cf5 = (k == vhi.z && m5(i,j,vhi.z+1) > 0)
                                ? f5(i,j,vhi.z,n) : T(0.0);

                            T g_m_d = gamma
                                - (dhx*(bX(i,j,k,n)*cf0 + bX(i+1,j,k,n)*cf3)
                                +  dhy*(bY(i,j,k,n)*cf1 + bY(i,j+1,k,n)*cf4)
                                +  dhz*(bZ(i,j,k,n)*cf2 + bZ(i,j,k+1,n)*cf5));

                            T rho =  dhx*( bX(i  ,j,k,n)*phi(i-1,j,k,n)
                                   +       bX(i+1,j,k,n)*phi(i+1,j,k,n) )
                                   + dhy*( bY(i,j  ,k,n)*phi(i,j-1,k,n)
                                   +       bY(i,j+1,k,n)*phi(i,j+1,k,n) );

                            // We have already accounted for this external boundary in the coefficient of phi(i,j,k,n)
                            if (i == vlo.x && m0(vlo.x-1,j,k) > 0) {
                                rho -= dhx*bX(i  ,j,k,n)*phi(i-1,j,k,n);
                            }
                            if (i == vhi.x && m3(vhi.x+1,j,k) > 0) {
                                rho -= dhx*bX(i+1,j,k,n)*phi(i+1,j,k,n);
                            }
                            if (j == vlo.y && m1(i,vlo.y-1,k) > 0) {
                                rho -= dhy*bY(i,j  ,k,n)*phi(i,j-1,k,n);
                            }
                            if (j == vhi.y && m4(i,vhi.y+1,k) > 0) {
                                rho -= dhy*bY(i,j+1,k,n)*phi(i,j+1,k,n);
                            }

                            a_ls[k-lo.z] = -dhz*bZ(i,j,k,n);
                            b_ls[k-lo.z] =  g_m_d;
                            c_ls[k-lo.z] = -dhz*bZ(i,j,k+1,n);
                            u_ls[k-lo.z] = T(0.);
                            r_ls[k-lo.z] = rhs(i,j,k,n) + rho;
                            // r_ls[k-lo.z] = g_m_d*phi(i,j,k,n) -gamma*phi(i,j,k,n) + rhs(i,j,k,n) + rho;

                            if (k == lo.z)
                            {
                                a_ls[k-lo.z] = T(0.);
                                if (!(m2(i,j,vlo.z-1) > 0)) { r_ls[k-lo.z] += dhz*bZ(i,j,k,n)*phi(i,j,k-1,n); }
                            }
                            if (k == hi.z)
                            {
                                c_ls[k-lo.z] = T(0.);
                                if (!(m5(i,j,vhi.z+1) > 0)) { r_ls[k-lo.z] += dhz*bZ(i,j,k+1,n)*phi(i,j,k+1,n); }
                            }
                        }

                        tridiagonal_solve(a_ls, b_ls, c_ls, r_ls, u_ls, gam, ilen);

                        for (int k = lo.z; k <= hi.z; ++k)
                        {
                            phi(i,j,k,n) = u_ls[k-lo.z];
                        }
                    }
                }
            }
        }
    } else if (idir == 1) {
        for (int n = 0; n < nc; ++n) {
            for (int i = lo.x; i <= hi.x; ++i) {
                for (int k = lo.z; k <= hi.z; ++k) {
                    if ((i+k+redblack)%2 == 0) {

                        for (int j = lo.y; j <= hi.y; ++j)
                        {
                            T gamma = alpha*a(i,j,k)
                                +   dhx*(bX(i,j,k,n)+bX(i+1,j,k,n))
                                +   dhy*(bY(i,j,k,n)+bY(i,j+1,k,n))
                                +   dhz*(bZ(i,j,k,n)+bZ(i,j,k+1,n));

                            T cf0 = (i == vlo.x && m0(vlo.x-1,j,k) > 0)
                                ? f0(vlo.x,j,k,n) : T(0.0);
                            T cf1 = (j == vlo.y && m1(i,vlo.y-1,k) > 0)
                                ? f1(i,vlo.y,k,n) : T(0.0);
                            T cf2 = (k == vlo.z && m2(i,j,vlo.z-1) > 0)
                                ? f2(i,j,vlo.z,n) : T(0.0);
                            T cf3 = (i == vhi.x && m3(vhi.x+1,j,k) > 0)
                                ? f3(vhi.x,j,k,n) : T(0.0);
                            T cf4 = (j == vhi.y && m4(i,vhi.y+1,k) > 0)
                                ? f4(i,vhi.y,k,n) : T(0.0);
                            T cf5 = (k == vhi.z && m5(i,j,vhi.z+1) > 0)
                                ? f5(i,j,vhi.z,n) : T(0.0);

                            T g_m_d = gamma
                                - (dhx*(bX(i,j,k,n)*cf0 + bX(i+1,j,k,n)*cf3)
                                +  dhy*(bY(i,j,k,n)*cf1 + bY(i,j+1,k,n)*cf4)
                                +  dhz*(bZ(i,j,k,n)*cf2 + bZ(i,j,k+1,n)*cf5));

                            T rho =  dhx*( bX(i  ,j,k,n)*phi(i-1,j,k,n)
                                   +       bX(i+1,j,k,n)*phi(i+1,j,k,n) )
                                   + dhz*( bZ(i,j  ,k,n)*phi(i,j,k-1,n)
                                   +       bZ(i,j,k+1,n)*phi(i,j,k+1,n) );

                            // We have already accounted for this external boundary in the coefficient of phi(i,j,k,n)
                            if (i == vlo.x && m0(vlo.x-1,j,k) > 0) {
                                rho -= dhx*bX(i  ,j,k,n)*phi(i-1,j,k,n);
                            }
                            if (i == vhi.x && m3(vhi.x+1,j,k) > 0) {
                                rho -= dhx*bX(i+1,j,k,n)*phi(i+1,j,k,n);
                            }
                            if (k == vlo.z && m2(i,j,vlo.z-1) > 0) {
                                rho -= dhz*bZ(i,j  ,k,n)*phi(i,j,k-1,n);
                            }
                            if (k == vhi.z && m5(i,j,vhi.z+1) > 0) {
                                rho -= dhz*bZ(i,j,k+1,n)*phi(i,j,k+1,n);
                            }

                            a_ls[j-lo.y] = -dhy*bY(i,j,k,n);
                            b_ls[j-lo.y] =  g_m_d;
                            c_ls[j-lo.y] = -dhy*bY(i,j+1,k,n);
                            u_ls[j-lo.y] = T(0.);
                            r_ls[j-lo.y] = rhs(i,j,k,n) + rho;

                            if (j == lo.y)
                            {
                                a_ls[j-lo.y] = T(0.);
                                if (!(m1(i,vlo.y-1,k) > 0)) { r_ls[j-lo.y] += dhy*bY(i,j,k,n)*phi(i,j-1,k,n); }
                            }
                            if (j == hi.y)
                            {
                                c_ls[j-lo.y] = T(0.);
                                if (!(m4(i,vhi.y+1,k) > 0)) { r_ls[j-lo.y] += dhy*bY(i,j+1,k,n)*phi(i,j+1,k,n); }
                            }
                        }

                        tridiagonal_solve(a_ls, b_ls, c_ls, r_ls, u_ls, gam, ilen);

                        for (int j = lo.y; j <= hi.y; ++j)
                        {
                            phi(i,j,k,n) = u_ls[j-lo.y];
                        }
                    }
                }
            }
        }
    } else if (idir == 0) {
        for (int n = 0; n < nc; ++n) {
            for (int j = lo.y; j <= hi.y; ++j) {
                for (int k = lo.z; k <= hi.z; ++k) {
                    if ((j+k+redblack)%2 == 0) {

                        for (int i = lo.x; i <= hi.x; ++i)
                        {
                            T gamma = alpha*a(i,j,k)
                                +   dhx*(bX(i,j,k,n)+bX(i+1,j,k,n))
                                +   dhy*(bY(i,j,k,n)+bY(i,j+1,k,n))
                                +   dhz*(bZ(i,j,k,n)+bZ(i,j,k+1,n));

                            T cf0 = (i == vlo.x && m0(vlo.x-1,j,k) > 0)
                                ? f0(vlo.x,j,k,n) : T(0.0);
                            T cf1 = (j == vlo.y && m1(i,vlo.y-1,k) > 0)
                                ? f1(i,vlo.y,k,n) : T(0.0);
                            T cf2 = (k == vlo.z && m2(i,j,vlo.z-1) > 0)
                                ? f2(i,j,vlo.z,n) : T(0.0);
                            T cf3 = (i == vhi.x && m3(vhi.x+1,j,k) > 0)
                                ? f3(vhi.x,j,k,n) : T(0.0);
                            T cf4 = (j == vhi.y && m4(i,vhi.y+1,k) > 0)
                                ? f4(i,vhi.y,k,n) : T(0.0);
                            T cf5 = (k == vhi.z && m5(i,j,vhi.z+1) > 0)
                                ? f5(i,j,vhi.z,n) : T(0.0);

                            T g_m_d = gamma
                                - (dhx*(bX(i,j,k,n)*cf0 + bX(i+1,j,k,n)*cf3)
                                +  dhy*(bY(i,j,k,n)*cf1 + bY(i,j+1,k,n)*cf4)
                                +  dhz*(bZ(i,j,k,n)*cf2 + bZ(i,j,k+1,n)*cf5));

                            T rho =  dhy*( bY(i,j  ,k,n)*phi(i,j-1,k,n)
                                   +       bY(i,j+1,k,n)*phi(i,j+1,k,n) )
                                   + dhz*( bZ(i,j  ,k,n)*phi(i,j,k-1,n)
                                   +       bZ(i,j,k+1,n)*phi(i,j,k+1,n) );

                            // We have already accounted for this external boundary in the coefficient of phi(i,j,k,n)
                            if (j == vlo.y && m1(i,vlo.y-1,k) > 0) {
                                rho -= dhy*bY(i,j  ,k,n)*phi(i,j-1,k,n);
                            }
                            if (j == vhi.y && m4(i,vhi.y+1,k) > 0) {
                                rho -= dhy*bY(i,j+1,k,n)*phi(i,j+1,k,n);
                            }
                            if (k == vlo.z && m2(i,j,vlo.z-1) > 0) {
                                rho -= dhz*bZ(i,j  ,k,n)*phi(i,j,k-1,n);
                            }
                            if (k == vhi.z && m5(i,j,vhi.z+1) > 0) {
                                rho -= dhz*bZ(i,j,k+1,n)*phi(i,j,k+1,n);
                            }

                            a_ls[i-lo.x] = -dhx*bX(i,j,k,n);
                            b_ls[i-lo.x] =  g_m_d;
                            c_ls[i-lo.x] = -dhx*bX(i+1,j,k,n);
                            u_ls[i-lo.x] = T(0.);
                            r_ls[i-lo.x] = rhs(i,j,k,n) + rho;

                            if (i == lo.x)
                            {
                                a_ls[i-lo.x] = T(0.);
                                if (!(m0(vlo.x-1,j,k) > 0)) { r_ls[i-lo.x] += dhx*bX(i,j,k,n)*phi(i-1,j,k,n); }
                            }
                            if (i == hi.x)
                            {
                                c_ls[i-lo.x] = T(0.);
                                if (!(m3(vhi.x+1,j,k) > 0)) { r_ls[i-lo.x] += dhx*bX(i+1,j,k,n)*phi(i+1,j,k,n); }
                            }
                        }

                        tridiagonal_solve(a_ls, b_ls, c_ls, r_ls, u_ls, gam, ilen);

                        for (int i = lo.x; i <= hi.x; ++i)
                        {
                            phi(i,j,k,n) = u_ls[i-lo.x];
                        }
                    }
                }
            }
        }
    }
}

template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void overset_rescale_bcoef_x (Box const& box, Array4<T> const& bX, Array4<int const> const& osm,
                              int ncomp, T osfac) noexcept
{
    const auto lo = amrex::lbound(box);
    const auto hi = amrex::ubound(box);
    for (int n = 0; n < ncomp; ++n) {
        for (int k = lo.z; k <= hi.z; ++k) {
        for (int j = lo.y; j <= hi.y; ++j) {
        for (int i = lo.x; i <= hi.x; ++i) {
            if ((osm(i-1,j,k)+osm(i,j,k)) == 1) {
                bX(i,j,k,n) *= osfac;
            }
        }}}
    }
}

template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void overset_rescale_bcoef_y (Box const& box, Array4<T> const& bY, Array4<int const> const& osm,
                              int ncomp, T osfac) noexcept
{
    const auto lo = amrex::lbound(box);
    const auto hi = amrex::ubound(box);
    for (int n = 0; n < ncomp; ++n) {
        for (int k = lo.z; k <= hi.z; ++k) {
        for (int j = lo.y; j <= hi.y; ++j) {
        for (int i = lo.x; i <= hi.x; ++i) {
            if ((osm(i,j-1,k)+osm(i,j,k)) == 1) {
                bY(i,j,k,n) *= osfac;
            }
        }}}
    }
}

template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void overset_rescale_bcoef_z (Box const& box, Array4<T> const& bZ, Array4<int const> const& osm,
                              int ncomp, T osfac) noexcept
{
    const auto lo = amrex::lbound(box);
    const auto hi = amrex::ubound(box);
    for (int n = 0; n < ncomp; ++n) {
        for (int k = lo.z; k <= hi.z; ++k) {
        for (int j = lo.y; j <= hi.y; ++j) {
        for (int i = lo.x; i <= hi.x; ++i) {
            if ((osm(i,j,k-1)+osm(i,j,k)) == 1) {
                bZ(i,j,k,n) *= osfac;
            }
        }}}
    }
}


template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void abec_gsrb_noalpha (int i, int j, int k, int n, Array4<T> const& phi,
                        Array4<T const> const& rhs,
                        T dhx, T dhy, T dhz,
                        Array4<T const> const& bX, Array4<T const> const& bY,
                        Array4<T const> const& bZ,
                        Array4<int const> const& m0, Array4<int const> const& m2,
                        Array4<int const> const& m4,
                        Array4<int const> const& m1, Array4<int const> const& m3,
                        Array4<int const> const& m5,
                        Array4<T const> const& f0, Array4<T const> const& f2,
                        Array4<T const> const& f4,
                        Array4<T const> const& f1, Array4<T const> const& f3,
                        Array4<T const> const& f5,
                        Box const& vbox, int redblack) noexcept
{
    constexpr T omega = T(1.15);

    if ((i+j+k+redblack)%2 == 0) {
        const auto vlo = amrex::lbound(vbox);
        const auto vhi = amrex::ubound(vbox);

        T cf0 = (i == vlo.x && m0(vlo.x-1,j,k) > 0)
            ? f0(vlo.x,j,k,n) : T(0.0);
        T cf1 = (j == vlo.y && m1(i,vlo.y-1,k) > 0)
            ? f1(i,vlo.y,k,n) : T(0.0);
        T cf2 = (k == vlo.z && m2(i,j,vlo.z-1) > 0)
            ? f2(i,j,vlo.z,n) : T(0.0);
        T cf3 = (i == vhi.x && m3(vhi.x+1,j,k) > 0)
            ? f3(vhi.x,j,k,n) : T(0.0);
        T cf4 = (j == vhi.y && m4(i,vhi.y+1,k) > 0)
            ? f4(i,vhi.y,k,n) : T(0.0);
        T cf5 = (k == vhi.z && m5(i,j,vhi.z+1) > 0)
            ? f5(i,j,vhi.z,n) : T(0.0);

        T gamma = dhx*(bX(i,j,k,n)+bX(i+1,j,k,n))
            +     dhy*(bY(i,j,k,n)+bY(i,j+1,k,n))
            +     dhz*(bZ(i,j,k,n)+bZ(i,j,k+1,n));

        T g_m_d = gamma
            - (dhx*(bX(i,j,k,n)*cf0 + bX(i+1,j,k,n)*cf3)
            +  dhy*(bY(i,j,k,n)*cf1 + bY(i,j+1,k,n)*cf4)
            +  dhz*(bZ(i,j,k,n)*cf2 + bZ(i,j,k+1,n)*cf5));

        T rho =  dhx*( bX(i  ,j,k,n)*phi(i-1,j,k,n)
               +       bX(i+1,j,k,n)*phi(i+1,j,k,n) )
               + dhy*( bY(i,j  ,k,n)*phi(i,j-1,k,n)
               +       bY(i,j+1,k,n)*phi(i,j+1,k,n) )
               + dhz*( bZ(i,j,k  ,n)*phi(i,j,k-1,n)
               +       bZ(i,j,k+1,n)*phi(i,j,k+1,n) );

        T res =  rhs(i,j,k,n) - (gamma*phi(i,j,k,n) - rho);
        phi(i,j,k,n) = phi(i,j,k,n) + omega/g_m_d * res;
    }
}

#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)
namespace detail {

template <typename T, int BX, int BY, int KZ, bool IsResidual, bool HasAlpha>
__global__ void __launch_bounds__(BX * BY)
mlabeclap_adotx_zpencil_kernel (
    int nboxes, int nty, int ncomp,
    MultiArray4<T> yma,
    MultiArray4<T const> xma,
    MultiArray4<T const> rhsma,
    MultiArray4<T const> ama,
    MultiArray4<T const> bxma,
    MultiArray4<T const> byma,
    MultiArray4<T const> bzma,
    T alpha, T dhx, T dhy, T dhz)
{
    int const bn = static_cast<int>(blockIdx.z);
    int const box_no = (ncomp == 1) ? bn : (bn / ncomp);
    int const n      = (ncomp == 1) ? 0  : (bn % ncomp);
    if (box_no >= nboxes) { return; }

    auto const a = ama[box_no];
    int const lo_x = a.begin[0], lo_y = a.begin[1], lo_z = a.begin[2];
    int const hi_x = a.end[0] - 1, hi_y = a.end[1] - 1, hi_z = a.end[2] - 1;

    int const tile_y = static_cast<int>(blockIdx.y) % nty;
    int const tile_z = static_cast<int>(blockIdx.y) / nty;
    int const i  = lo_x + static_cast<int>(blockIdx.x) * BX + static_cast<int>(threadIdx.x);
    int const j  = lo_y + tile_y * BY + static_cast<int>(threadIdx.y);
    int const k0 = lo_z + tile_z * KZ;
    if (i > hi_x || j > hi_y || k0 > hi_z) { return; }
    int const k1 = (k0 + KZ - 1 < hi_z) ? (k0 + KZ - 1) : hi_z;

    auto const y  = yma[box_no];
    auto const x  = xma[box_no];
    auto const bX = bxma[box_no];
    auto const bY = byma[box_no];
    auto const bZ = bzma[box_no];

    T x_km1 = x(i, j, k0 - 1, n);
    T x_k   = x(i, j, k0,     n);
    T bz_k  = bZ(i, j, k0,    n);
    for (int k = k0; k <= k1; ++k) {
        T const x_kp1  = x(i, j, k + 1, n);
        T const bz_kp1 = bZ(i, j, k + 1, n);
        T const bx_l   = bX(i, j, k, n);
        T const bx_r   = bX(i + 1, j, k, n);
        T const by_l   = bY(i, j, k, n);
        T const by_r   = bY(i, j + 1, k, n);

        T val = (HasAlpha ? (alpha * a(i, j, k) * x_k) : T(0.0))
            - dhx * (bx_r * (x(i + 1, j, k, n) - x_k) - bx_l * (x_k - x(i - 1, j, k, n)))
            - dhy * (by_r * (x(i, j + 1, k, n) - x_k) - by_l * (x_k - x(i, j - 1, k, n)))
            - dhz * (bz_kp1 * (x_kp1 - x_k) - bz_k * (x_k - x_km1));

        if constexpr (IsResidual) {
            y(i, j, k, n) = rhsma[box_no](i, j, k, n) - val;
        } else {
            y(i, j, k, n) = val;
        }

        x_km1 = x_k;
        x_k   = x_kp1;
        bz_k  = bz_kp1;
    }
}

template <typename T, int BX, int BY, int KZ, bool HasAlpha>
__global__ void __launch_bounds__(BX * BY)
mlabeclap_normalize_zpencil_kernel (
    int nboxes, int nty, int ncomp,
    MultiArray4<T> xma,
    MultiArray4<T const> ama,
    MultiArray4<T const> bxma,
    MultiArray4<T const> byma,
    MultiArray4<T const> bzma,
    T alpha, T dhx, T dhy, T dhz)
{
    int const bn = static_cast<int>(blockIdx.z);
    int const box_no = (ncomp == 1) ? bn : (bn / ncomp);
    int const n      = (ncomp == 1) ? 0  : (bn % ncomp);
    if (box_no >= nboxes) { return; }

    auto const a = ama[box_no];
    int const lo_x = a.begin[0], lo_y = a.begin[1], lo_z = a.begin[2];
    int const hi_x = a.end[0] - 1, hi_y = a.end[1] - 1, hi_z = a.end[2] - 1;

    int const tile_y = static_cast<int>(blockIdx.y) % nty;
    int const tile_z = static_cast<int>(blockIdx.y) / nty;
    int const i  = lo_x + static_cast<int>(blockIdx.x) * BX + static_cast<int>(threadIdx.x);
    int const j  = lo_y + tile_y * BY + static_cast<int>(threadIdx.y);
    int const k0 = lo_z + tile_z * KZ;
    if (i > hi_x || j > hi_y || k0 > hi_z) { return; }
    int const k1 = (k0 + KZ - 1 < hi_z) ? (k0 + KZ - 1) : hi_z;

    auto const x  = xma[box_no];
    auto const bX = bxma[box_no];
    auto const bY = byma[box_no];
    auto const bZ = bzma[box_no];

    T bz_k = bZ(i, j, k0, n);
    for (int k = k0; k <= k1; ++k) {
        T const bz_kp1 = bZ(i, j, k + 1, n);
        T const diag = (HasAlpha ? (alpha * a(i, j, k)) : T(0.0))
            + dhx * (bX(i, j, k, n) + bX(i + 1, j, k, n))
            + dhy * (bY(i, j, k, n) + bY(i, j + 1, k, n))
            + dhz * (bz_k + bz_kp1);
        x(i, j, k, n) /= diag;
        bz_k = bz_kp1;
    }
}

template <typename T, int BX, int BY, bool HasAlpha>
__global__ void __launch_bounds__(BX * BY)
mlabeclap_gsrb_interior_kernel (
    int nboxes, int nty, int ncomp, int redblack,
    int dom_lo_x, int dom_lo_y, int dom_lo_z,
    int dom_hi_x, int dom_hi_y, int dom_hi_z,
    int per_x, int per_y, int per_z,
    MultiArray4<T> phima,
    MultiArray4<T const> rhsma,
    MultiArray4<T const> ama,
    MultiArray4<T const> bxma,
    MultiArray4<T const> byma,
    MultiArray4<T const> bzma,
    T alpha, T dhx, T dhy, T dhz)
{
    constexpr T omega = T(1.15);
    int const bn = static_cast<int>(blockIdx.z);
    int const box_no = (ncomp == 1) ? bn : (bn / ncomp);
    int const n      = (ncomp == 1) ? 0  : (bn % ncomp);
    if (box_no >= nboxes) { return; }

    auto const a = ama[box_no];
    int const vlo_x = a.begin[0], vlo_y = a.begin[1], vlo_z = a.begin[2];
    int const vhi_x = a.end[0] - 1, vhi_y = a.end[1] - 1, vhi_z = a.end[2] - 1;

    int const ilo_x = (vlo_x == dom_lo_x && !per_x) ? (vlo_x + 1) : vlo_x;
    int const ihi_x = (vhi_x == dom_hi_x && !per_x) ? (vhi_x - 1) : vhi_x;
    int const ilo_y = (vlo_y == dom_lo_y && !per_y) ? (vlo_y + 1) : vlo_y;
    int const ihi_y = (vhi_y == dom_hi_y && !per_y) ? (vhi_y - 1) : vhi_y;
    int const ilo_z = (vlo_z == dom_lo_z && !per_z) ? (vlo_z + 1) : vlo_z;
    int const ihi_z = (vhi_z == dom_hi_z && !per_z) ? (vhi_z - 1) : vhi_z;
    if (ilo_x > ihi_x || ilo_y > ihi_y || ilo_z > ihi_z) { return; }

    int const tile_y = static_cast<int>(blockIdx.y) % nty;
    int const k = ilo_z + static_cast<int>(blockIdx.y) / nty;
    int const j = ilo_y + tile_y * BY + static_cast<int>(threadIdx.y);
    if (j > ihi_y || k > ihi_z) { return; }

    int const ic = amrex::coarsen(ilo_x, 2)
                 + static_cast<int>(blockIdx.x) * BX
                 + static_cast<int>(threadIdx.x);
    int const i = 2 * ic + ((j + k + redblack) & 1);
    if (i < ilo_x || i > ihi_x) { return; }

    T const a_val = HasAlpha ? (alpha * a(i, j, k)) : T(0.0);
    auto const phi = phima[box_no];
    auto const rhs = rhsma[box_no];
    auto const bX  = bxma[box_no];
    auto const bY  = byma[box_no];
    auto const bZ  = bzma[box_no];

    T const phi_c = phi(i, j, k, n);
    T const bx_l = bX(i, j, k, n), bx_r = bX(i + 1, j, k, n);
    T const by_l = bY(i, j, k, n), by_r = bY(i, j + 1, k, n);
    T const bz_l = bZ(i, j, k, n), bz_r = bZ(i, j, k + 1, n);
    T const gamma = a_val
        + dhx * (bx_l + bx_r)
        + dhy * (by_l + by_r)
        + dhz * (bz_l + bz_r);
    T const rho = dhx * (bx_l * phi(i - 1, j, k, n) + bx_r * phi(i + 1, j, k, n))
                + dhy * (by_l * phi(i, j - 1, k, n) + by_r * phi(i, j + 1, k, n))
                + dhz * (bz_l * phi(i, j, k - 1, n) + bz_r * phi(i, j, k + 1, n));
    T const res = rhs(i, j, k, n) - (gamma * phi_c - rho);
    phi(i, j, k, n) = phi_c + (omega / gamma) * res;
}

template <typename T, bool HasAlpha>
__global__ void __launch_bounds__(128)
mlabeclap_gsrb_boundary_kernel (
    int nboxes, int ncomp, int redblack,
    int dom_lo_x, int dom_lo_y, int dom_lo_z,
    int dom_hi_x, int dom_hi_y, int dom_hi_z,
    int per_x, int per_y, int per_z,
    MultiArray4<T> phima,
    MultiArray4<T const> rhsma,
    MultiArray4<T const> ama,
    MultiArray4<T const> bxma,
    MultiArray4<T const> byma,
    MultiArray4<T const> bzma,
    MultiArray4<int const> m0ma, MultiArray4<int const> m2ma, MultiArray4<int const> m4ma,
    MultiArray4<int const> m1ma, MultiArray4<int const> m3ma, MultiArray4<int const> m5ma,
    MultiArray4<T const> f0ma, MultiArray4<T const> f2ma, MultiArray4<T const> f4ma,
    MultiArray4<T const> f1ma, MultiArray4<T const> f3ma, MultiArray4<T const> f5ma,
    T alpha, T dhx, T dhy, T dhz)
{
    constexpr T omega = T(1.15);
    int const box_no = static_cast<int>(blockIdx.z);
    if (box_no >= nboxes) { return; }

    auto const a = ama[box_no];
    int const vlo_x = a.begin[0], vlo_y = a.begin[1], vlo_z = a.begin[2];
    int const vhi_x = a.end[0] - 1, vhi_y = a.end[1] - 1, vhi_z = a.end[2] - 1;

    bool const has_xlo = (vlo_x == dom_lo_x && !per_x);
    bool const has_xhi = (vhi_x == dom_hi_x && !per_x);
    bool const has_ylo = (vlo_y == dom_lo_y && !per_y);
    bool const has_yhi = (vhi_y == dom_hi_y && !per_y);
    bool const has_zlo = (vlo_z == dom_lo_z && !per_z);
    bool const has_zhi = (vhi_z == dom_hi_z && !per_z);

    int const ilo_y = has_ylo ? (vlo_y + 1) : vlo_y;
    int const ihi_y = has_yhi ? (vhi_y - 1) : vhi_y;
    int const ilo_z = has_zlo ? (vlo_z + 1) : vlo_z;
    int const ihi_z = has_zhi ? (vhi_z - 1) : vhi_z;

    int const face = static_cast<int>(blockIdx.y);
    int const tid = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);

    int i = 0, j = 0, k = 0;
    if (face == 0 || face == 1) {
        if (face == 0 && !has_zlo) { return; }
        if (face == 1 && (!has_zhi || (has_zlo && vhi_z == vlo_z))) { return; }
        int const ic_lo = amrex::coarsen(vlo_x, 2);
        int const ic_hi = amrex::coarsen(vhi_x, 2);
        int const nic = ic_hi - ic_lo + 1;
        int const ny = vhi_y - vlo_y + 1;
        if (tid >= nic * ny) { return; }
        k = (face == 0) ? vlo_z : vhi_z;
        j = vlo_y + tid / nic;
        int const ic = ic_lo + (tid % nic);
        i = 2 * ic + ((j + k + redblack) & 1);
        if (i < vlo_x || i > vhi_x) { return; }
    } else if (face == 2 || face == 3) {
        if (face == 2 && !has_ylo) { return; }
        if (face == 3 && (!has_yhi || (has_ylo && vhi_y == vlo_y))) { return; }
        int const inz = ihi_z - ilo_z + 1;
        if (inz <= 0) { return; }
        int const ic_lo = amrex::coarsen(vlo_x, 2);
        int const ic_hi = amrex::coarsen(vhi_x, 2);
        int const nic = ic_hi - ic_lo + 1;
        if (tid >= nic * inz) { return; }
        j = (face == 2) ? vlo_y : vhi_y;
        k = ilo_z + tid / nic;
        int const ic = ic_lo + (tid % nic);
        i = 2 * ic + ((j + k + redblack) & 1);
        if (i < vlo_x || i > vhi_x) { return; }
    } else {
        if (face == 4 && !has_xlo) { return; }
        if (face == 5 && (!has_xhi || (has_xlo && vhi_x == vlo_x))) { return; }
        int const iny = ihi_y - ilo_y + 1;
        int const inz = ihi_z - ilo_z + 1;
        if (iny <= 0 || inz <= 0) { return; }
        int const jc_lo = amrex::coarsen(ilo_y, 2);
        int const jc_hi = amrex::coarsen(ihi_y, 2);
        int const njc = jc_hi - jc_lo + 1;
        if (tid >= njc * inz) { return; }
        i = (face == 4) ? vlo_x : vhi_x;
        k = ilo_z + tid / njc;
        int const jc = jc_lo + (tid % njc);
        j = 2 * jc + ((i + k + redblack) & 1);
        if (j < ilo_y || j > ihi_y) { return; }
    }

    auto const phi = phima[box_no];
    auto const rhs = rhsma[box_no];
    auto const bX  = bxma[box_no];
    auto const bY  = byma[box_no];
    auto const bZ  = bzma[box_no];

    auto const m0 = m0ma[box_no]; auto const m1 = m1ma[box_no];
    auto const m2 = m2ma[box_no]; auto const m3 = m3ma[box_no];
    auto const m4 = m4ma[box_no]; auto const m5 = m5ma[box_no];
    auto const f0 = f0ma[box_no]; auto const f1 = f1ma[box_no];
    auto const f2 = f2ma[box_no]; auto const f3 = f3ma[box_no];
    auto const f4 = f4ma[box_no]; auto const f5 = f5ma[box_no];

    bool const b0 = (i == vlo_x && m0(vlo_x - 1, j, k) > 0);
    bool const b1 = (j == vlo_y && m1(i, vlo_y - 1, k) > 0);
    bool const b2 = (k == vlo_z && m2(i, j, vlo_z - 1) > 0);
    bool const b3 = (i == vhi_x && m3(vhi_x + 1, j, k) > 0);
    bool const b4 = (j == vhi_y && m4(i, vhi_y + 1, k) > 0);
    bool const b5 = (k == vhi_z && m5(i, j, vhi_z + 1) > 0);

    T const a_val = HasAlpha ? (alpha * a(i, j, k)) : T(0.0);
    for (int n = 0; n < ncomp; ++n) {
        T const phi_c = phi(i, j, k, n);
        T const bx_l = bX(i, j, k, n), bx_r = bX(i + 1, j, k, n);
        T const by_l = bY(i, j, k, n), by_r = bY(i, j + 1, k, n);
        T const bz_l = bZ(i, j, k, n), bz_r = bZ(i, j, k + 1, n);

        T const gamma = a_val
            + dhx * (bx_l + bx_r)
            + dhy * (by_l + by_r)
            + dhz * (bz_l + bz_r);

        T g_m_d = gamma;
        if (b0) { g_m_d -= dhx * bx_l * f0(vlo_x, j, k, n); }
        if (b1) { g_m_d -= dhy * by_l * f1(i, vlo_y, k, n); }
        if (b2) { g_m_d -= dhz * bz_l * f2(i, j, vlo_z, n); }
        if (b3) { g_m_d -= dhx * bx_r * f3(vhi_x, j, k, n); }
        if (b4) { g_m_d -= dhy * by_r * f4(i, vhi_y, k, n); }
        if (b5) { g_m_d -= dhz * bz_r * f5(i, j, vhi_z, n); }

        T const rho = dhx * (bx_l * phi(i - 1, j, k, n) + bx_r * phi(i + 1, j, k, n))
                    + dhy * (by_l * phi(i, j - 1, k, n) + by_r * phi(i, j + 1, k, n))
                    + dhz * (bz_l * phi(i, j, k - 1, n) + bz_r * phi(i, j, k + 1, n));

        T const res = rhs(i, j, k, n) - (gamma * phi_c - rho);
        phi(i, j, k, n) = phi_c + (omega / g_m_d) * res;
    }
}

} // namespace detail
#endif

}
#endif
