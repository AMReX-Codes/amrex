#ifndef AMREX_FFT_STOKES_H_
#define AMREX_FFT_STOKES_H_

#include <AMReX_FFT.H>
#include <AMReX_Geometry.H>

namespace amrex::FFT
{

/**
 * \ingroup amrex_fft
 * \brief Stokes solver for periodic domains using FFT.
 */
template <typename MF = MultiFab>
class Stokes
{
public:

    static_assert(AMREX_SPACEDIM >= 2, "FFT::Stokes requires 2D or 3D");

    using cMF = FabArray<BaseFab<GpuComplex<typename MF::value_type>>>;

    Stokes () = default;

    /**
     * \brief Construct a Stokes solver with explicit boundary types.
     *
     * Only periodic BCs are supported.
     *
     * \param geom Geometry describing the domain and metric information.
     * \param bc   Pair of boundary descriptors (low/high) per coordinate direction.
     */
    Stokes (Geometry const& geom,
             Array<std::pair<Boundary,Boundary>,AMREX_SPACEDIM> const& bc)
        requires (IsFabArray_v<MF>)
    {
        define(geom, bc);
    }

    /**
     * \brief Construct a purely periodic Stokes solver.
     *
     * \param geom Periodic geometry (all directions must be periodic).
     */
    explicit Stokes (Geometry const& geom)
        requires (IsFabArray_v<MF>)
    {
        define(geom);
    }

    /**
     * \brief Define a Stokes solver with explicit boundary types.
     *
     * Only periodic BCs are supported.
     *
     * \param geom Geometry describing the domain and metric information.
     * \param bc   Pair of boundary descriptors (low/high) per coordinate direction.
     */
    void define (Geometry const& geom,
                 Array<std::pair<Boundary,Boundary>,AMREX_SPACEDIM> const& bc)
        requires (IsFabArray_v<MF>)
    {
        m_domain_lo = geom.Domain().smallEnd();
        m_geom = detail::shift_geom(geom);
        m_bc = bc;

        bool all_periodic = true;
        for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
            all_periodic = all_periodic
                && (bc[idim].first == Boundary::periodic)
                && (bc[idim].second == Boundary::periodic);
        }
        if (!all_periodic || !m_geom.isAllPeriodic()) {
            amrex::Abort("FFT::Stokes: only supports periodic BC");
        }

        m_r2c = std::make_unique<R2C<typename MF::value_type>>(m_geom.Domain());

        // Tables of cos(theta)-1 and sin(theta) of the wave numbers per
        // direction, built on the device of the kernel. cos(theta)-1 is
        // computed as -2*sin^2(theta/2), which is accurate for small theta.
        using T = typename MF::value_type;
        auto const len = m_geom.Domain().length();
        GpuArray<T,AMREX_SPACEDIM> kwave;
        for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
            kwave[idim] = T(2)*Math::pi<T>()/T(len[idim]);
            m_cosm1[idim].resize(len[idim]);
            m_sin[idim].resize(len[idim]);
        }
#ifdef AMREX_USE_GPU
        // One launch for all directions.
        GpuArray<T*,AMREX_SPACEDIM> pc{AMREX_D_DECL(m_cosm1[0].data(), m_cosm1[1].data(),
                                                    m_cosm1[2].data())};
        GpuArray<T*,AMREX_SPACEDIM> ps{AMREX_D_DECL(m_sin[0].data(), m_sin[1].data(),
                                                    m_sin[2].data())};
        ParallelFor(len.max(), [=] AMREX_GPU_DEVICE (int i)
        {
            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                int const n = len[idim];
                if (i < n) {
                    int ik = (i <= n/2) ? i : i - n;
                    T sh = std::sin(T(0.5)*T(ik)*kwave[idim]);
                    pc[idim][i] = T(-2)*sh*sh;
                    ps[idim][i] = std::sin(T(ik)*kwave[idim]);
                }
            }
        });
        // The tables may be freed before any solve.
        Gpu::streamSynchronize();
#else
        for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
            int const n = len[idim];
            T const kw = kwave[idim];
            auto* pc = m_cosm1[idim].data();
            auto* ps = m_sin[idim].data();
            ParallelFor(n, [=] (int i)
            {
                int ik = (i <= n/2) ? i : i - n;
                T sh = std::sin(T(0.5)*T(ik)*kw);
                pc[i] = T(-2)*sh*sh;
                ps[i] = std::sin(T(ik)*kw);
            });
        }
#endif
    }

    /**
     * \brief Define a purely periodic Stokes solver.
     *
     * \param geom Periodic geometry (all directions must be periodic).
     */
    void define (Geometry const& geom)
        requires (IsFabArray_v<MF>)
    {
        define(geom, {AMREX_D_DECL(std::make_pair(Boundary::periodic,Boundary::periodic),
                                    std::make_pair(Boundary::periodic,Boundary::periodic),
                                    std::make_pair(Boundary::periodic,Boundary::periodic))});
    }

    /**
     * \brief Solve the generalized Stokes problem in spectral space.
     *
     * Solves `(alpha - eta * nabla^2) u + nabla p = f`
     * with the divergence-free constraint enforced in Fourier space.
     * This solver is for 2D and 3D only.
     *
     * This solver uses a MAC staggered grid. \p U and \p rhsx must be
     * at x-face centers, \p V and \p rhsy at y-face centers,
     * \p W and \p rhsz at z-face centers, and \p p cell-centered.
     *
     * \param U     x-component of velocity (output, at x-face centers).
     * \param V     y-component of velocity (output, at y-face centers).
     * \param W     z-component of velocity (output, at z-face centers, 3D only).
     * \param p     Pressure (output, cell-centered).
     * \param rhsx  x-component of the right-hand side (at x-face centers).
     * \param rhsy  y-component of the right-hand side (at y-face centers).
     * \param rhsz  z-component of the right-hand side (at z-face centers, 3D only).
     * \param alpha Coefficient multiplying the velocity.
     * \param eta   Coefficient multiplying the velocity Laplacian.
     */
    void solve (AMREX_D_DECL(MF& U, MF& V, MF& W), MF& p,
                AMREX_D_DECL(MF const& rhsx, MF const& rhsy, MF const& rhsz),
                typename MF::value_type alpha, typename MF::value_type eta);

private:
    IntVect m_domain_lo;
    Geometry m_geom;
    Array<std::pair<Boundary,Boundary>,AMREX_SPACEDIM> m_bc;
    std::unique_ptr<R2C<typename MF::value_type>> m_r2c;
    Array<Gpu::DeviceVector<typename MF::value_type>,AMREX_SPACEDIM> m_cosm1;
    Array<Gpu::DeviceVector<typename MF::value_type>,AMREX_SPACEDIM> m_sin;
};


template <typename MF>
void Stokes<MF>::solve (MF& U,
                        MF& V,
#if (BL_SPACEDIM == 3)
                        MF& W,
#endif
                        MF& p,
                        MF const& rhsx,
                        MF const& rhsy,
#if (BL_SPACEDIM == 3)
                        MF const& rhsz,
#endif
                        typename MF::value_type alpha,
                        typename MF::value_type eta)
{
    BL_PROFILE("FFT::Stokes::solve");
    [[maybe_unused]] Gpu::SingleStreamRegion single_stream{};
    [[maybe_unused]] Gpu::SyncAtExitOnly no_sync{};

    using T = typename MF::value_type;

    if (!m_r2c) {
        amrex::Abort("FFT::Stokes::solve called before define()");
    }

    AMREX_ASSERT(p.ixType() == IndexType::TheCellType() &&
                 AMREX_D_TERM(U.ixType() == IndexType(IntVect::TheDimensionVector(0)) &&
                              rhsx.ixType() == U.ixType(),
                           && V.ixType() == IndexType(IntVect::TheDimensionVector(1)) &&
                              rhsy.ixType() == V.ixType(),
                           && W.ixType() == IndexType(IntVect::TheDimensionVector(2)) &&
                              rhsz.ixType() == W.ixType()));

    MF* Umf = &U;
    MF* Vmf = &V;
#if (BL_SPACEDIM == 3)
    MF* Wmf = &W;
#endif
    MF* pmf = &p;
    MF const* rhsxmf = &rhsx;
    MF const* rhsymf = &rhsy;
#if (BL_SPACEDIM == 3)
    MF const* rhszmf = &rhsz;
#endif
    MF Utmp, rhsxtmp;
    MF Vtmp, rhsytmp;
#if (BL_SPACEDIM == 3)
    MF Wtmp, rhsztmp;
#endif
    MF ptmp;
    if (m_domain_lo != 0) {
        detail::shift_mfs(m_domain_lo, U, rhsx, Utmp, rhsxtmp);
        detail::shift_mfs(m_domain_lo, V, rhsy, Vtmp, rhsytmp);
#if (BL_SPACEDIM == 3)
        detail::shift_mfs(m_domain_lo, W, rhsz, Wtmp, rhsztmp);
#endif
        detail::shift_mf(m_domain_lo, p, ptmp);
        Umf = &Utmp;
        Vmf = &Vtmp;
#if (BL_SPACEDIM == 3)
        Wmf = &Wtmp;
#endif
        pmf = &ptmp;
        rhsxmf = &rhsxtmp;
        rhsymf = &rhsytmp;
#if (BL_SPACEDIM == 3)
        rhszmf = &rhsztmp;
#endif
    }

    auto& r2c = *m_r2c;
    auto const& dxinv = m_geom.InvCellSizeArray();
    auto const scaling = r2c.scalingFactor();
    auto const& [cba, cdm] = r2c.getSpectralDataLayout();

    MFInfo const info = MFInfo().SetArena(The_Async_Arena());
    cMF phat(cba, cdm, 1, 0, info);

    cMF rxhat(cba,cdm,1,0,info);
    r2c.forward(*rhsxmf, rxhat);

    cMF ryhat(cba,cdm,1,0,info);
    r2c.forward(*rhsymf, ryhat);

#if (BL_SPACEDIM == 3)
    cMF rzhat(cba,cdm,1,0,info);
    r2c.forward(*rhszmf, rzhat);
#endif

    using Complex = GpuComplex<T>;
    GpuArray<T const*,AMREX_SPACEDIM> cm1k{AMREX_D_DECL(m_cosm1[0].data(),
                                                        m_cosm1[1].data(),
                                                        m_cosm1[2].data())};
    GpuArray<T const*,AMREX_SPACEDIM> sink{AMREX_D_DECL(m_sin[0].data(),
                                                        m_sin[1].data(),
                                                        m_sin[2].data())};
    for (MFIter mfi(phat); mfi.isValid(); ++mfi) {
        auto const& pb = phat[mfi].box();
        auto const& parr = phat[mfi].array();
        auto const& rx = rxhat[mfi].array();
        auto const& ry = ryhat[mfi].array();
#if (BL_SPACEDIM == 3)
        auto const& rz = rzhat[mfi].array();
#endif
        ParallelFor(pb, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            GpuArray<T,AMREX_SPACEDIM> cm1{AMREX_D_DECL(cm1k[0][i],cm1k[1][j],cm1k[2][k])};
            GpuArray<T,AMREX_SPACEDIM> sk {AMREX_D_DECL(sink[0][i],sink[1][j],sink[2][k])};

            T delsqk = AMREX_D_TERM(T(2)*cm1[0]*(dxinv[0]*dxinv[0]),
                                  + T(2)*cm1[1]*(dxinv[1]*dxinv[1]),
                                  + T(2)*cm1[2]*(dxinv[2]*dxinv[2]));

            GpuArray<Complex, AMREX_SPACEDIM> delkp
                {AMREX_D_DECL(Complex(cm1[0]*dxinv[0],
                                       sk[0]*dxinv[0]),
                              Complex(cm1[1]*dxinv[1],
                                       sk[1]*dxinv[1]),
                              Complex(cm1[2]*dxinv[2],
                                       sk[2]*dxinv[2]))};

            GpuArray<Complex, AMREX_SPACEDIM> delkm
                {AMREX_D_DECL(Complex(-cm1[0]*dxinv[0],
                                        sk[0]*dxinv[0]),
                              Complex(-cm1[1]*dxinv[1],
                                        sk[1]*dxinv[1]),
                              Complex(-cm1[2]*dxinv[2],
                                        sk[2]*dxinv[2]))};

            AMREX_D_TERM(Complex const rxk = rx(i,j,k);,
                         Complex const ryk = ry(i,j,k);,
                         Complex const rzk = rz(i,j,k);)

            Complex rhsdotdp = scaling * (AMREX_D_TERM(rxk*delkp[0],
                                                      +ryk*delkp[1],
                                                      +rzk*delkp[2]));

            // Only the zero mode has delsqk == 0, and rhsdotdp is zero there.
            T const delsqkd = (delsqk != T(0)) ? delsqk : T(1);
            parr(i,j,k) = rhsdotdp / delsqkd;

            // The velocity is set to zero if diffop == 0. As above, the
            // division is not guarded.
            T const diffop = alpha - eta*delsqk;
            T const diffopd = (diffop != T(0)) ? diffop : T(1);
            T const keep = (diffop != T(0)) ? T(1) : T(0);
            rx(i,j,k) = keep*(scaling*rxk - parr(i,j,k)*delkm[0])/diffopd;
            ry(i,j,k) = keep*(scaling*ryk - parr(i,j,k)*delkm[1])/diffopd;
#if (BL_SPACEDIM == 3)
            rz(i,j,k) = keep*(scaling*rzk - parr(i,j,k)*delkm[2])/diffopd;
#endif

        });
    }

    r2c.backward(phat, *pmf);
    r2c.backward(rxhat, *Umf);
    r2c.backward(ryhat, *Vmf);
#if (BL_SPACEDIM == 3)
    r2c.backward(rzhat, *Wmf);
#endif
}

} // namespace amrex::FFT

#endif
