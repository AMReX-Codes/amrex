#ifndef AMREX_FFT_POISSON_H_
#define AMREX_FFT_POISSON_H_

#include <AMReX_FFT.H>
#include <AMReX_Geometry.H>

namespace amrex::FFT
{

/**
 * \file AMReX_FFT_Poisson.H
 *
 * FFT-based Poisson solvers (periodic, mixed BC, hybrid, and open BC variants).
 */

/// \cond DOXYGEN_IGNORE
namespace detail {
template <typename MF>
void fill_physbc (MF& mf, Geometry const& geom,
                  Array<std::pair<Boundary,Boundary>,AMREX_SPACEDIM> const& bc);

}
/// \endcond

/**
 * \ingroup amrex_fft
 * \brief Poisson solver for periodic, Dirichlet & Neumann boundaries using
 * FFT.
 */
template <typename MF = MultiFab>
class Poisson
{
public:

    /**
     * \brief Construct a Poisson solver with explicit boundary types.
     *
     * \param geom Geometry describing the domain and metric information.
     * \param bc   Pair of boundary descriptors (low/high) per coordinate direction.
     * \param info Only the communication strategy is used.
     */
    Poisson (Geometry const& geom,
             Array<std::pair<Boundary,Boundary>,AMREX_SPACEDIM> const& bc,
             Info const& info = Info{})
        requires (IsFabArray_v<MF>)
        : m_domain_lo(geom.Domain().smallEnd()),
          m_geom(detail::shift_geom(geom)),
          m_bc(bc)
    {
        bool all_periodic = true;
        for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
            all_periodic = all_periodic
                && (bc[idim].first == Boundary::periodic)
                && (bc[idim].second == Boundary::periodic);
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
                (bc[idim].first == Boundary::periodic || bc[idim].first == Boundary::even ||
                 bc[idim].first == Boundary::odd) &&
                (bc[idim].second == Boundary::periodic || bc[idim].second == Boundary::even ||
                 bc[idim].second == Boundary::odd),
                "FFT::Poisson: only periodic, even and odd boundaries are supported");
        }
        if (all_periodic) {
            m_r2c = std::make_unique<R2C<typename MF::value_type>>
                (m_geom.Domain(), make_solver_info(info));
        } else {
            m_r2x = std::make_unique<R2X<typename MF::value_type>>
                (m_geom.Domain(), m_bc, make_solver_info(info));
        }
    }

    /**
     * \brief Construct a purely periodic Poisson solver.
     *
     * \param geom Periodic geometry (all directions must be periodic).
     * \param info Only the communication strategy is used.
     */
    explicit Poisson (Geometry const& geom, Info const& info = Info{})
        requires (IsFabArray_v<MF>)
        : m_domain_lo(geom.Domain().smallEnd()),
          m_geom(detail::shift_geom(geom)),
          m_bc{AMREX_D_DECL(std::make_pair(Boundary::periodic,Boundary::periodic),
                            std::make_pair(Boundary::periodic,Boundary::periodic),
                            std::make_pair(Boundary::periodic,Boundary::periodic))}
    {
        if (m_geom.isAllPeriodic()) {
            m_r2c = std::make_unique<R2C<typename MF::value_type>>
                (m_geom.Domain(), make_solver_info(info));
        } else {
            amrex::Abort("FFT::Poisson: wrong BC");
        }
    }

    /**
     * \brief Solve del dot grad soln = rhs.
     *
     * If \p soln has ghost cells, one layer of ghost cells will be filled
     * except for the corners of the physical domain where they are not used
     * in the cross stencil of the operator. The two MFs could be the same MF.
     *
     * \param a_soln Solution MultiFab (updated in place).
     * \param a_rhs  Right-hand side MultiFab.
     */
    void solve (MF& a_soln, MF const& a_rhs);

private:
    static Info make_solver_info (Info const& info) {
        return Info{}.setCommStrategy(info.comm_strategy);
    }

    IntVect m_domain_lo;
    Geometry m_geom;
    Array<std::pair<Boundary,Boundary>,AMREX_SPACEDIM> m_bc;
    Array<Gpu::DeviceVector<typename MF::value_type>,AMREX_SPACEDIM> m_cosm1;
    // Declared last so they are destroyed first: their destructors wait for queued work.
    std::unique_ptr<R2X<typename MF::value_type>> m_r2x;
    std::unique_ptr<R2C<typename MF::value_type>> m_r2c;
};

#if (AMREX_SPACEDIM == 3)
/**
 * \ingroup amrex_fft
 * \brief Poisson solve for Open BC using FFT.
 */
template <typename MF = MultiFab>
class PoissonOpenBC
{
public:

    /**
     * \brief Build an open-boundary FFT solver over the grown domain.
     *
     * \param geom    Geometry describing the problem domain.
     * \param ixtype  Index type (cell vs. node) for the working arrays.
     * \param ngrow   Number of grow cells applied prior to solving.
     * \param info    OpenBC solver options.
     */
    template <typename FA=MF>
    requires (IsFabArray_v<FA>)
    explicit PoissonOpenBC (Geometry const& geom,
                            IndexType ixtype = IndexType::TheCellType(),
                            IntVect const& ngrow = IntVect(0),
                            Info const& info = Info{});

    /**
     * \brief Solve the open-boundary Poisson problem.
     *
     * \param soln Solution MultiFab (cell-centered or nodal to match constructor).
     * \param rhs  Right-hand-side MultiFab.
     */
    void solve (MF& soln, MF const& rhs);

    /**
     * \brief Initialize the discretized Green's function cache (public for CUDA kernels).
     */
    void define_doit (); // has to be public for cuda

    /**
     * \brief Access the one-sided padded length used by the internal OpenBC solver.
     *
     * \return Padded length before the open-boundary convolution domain is doubled.
     */
    [[nodiscard]] IntVect const& PaddedLength () const { return m_solver.PaddedLength(); }

private:
    static Info make_solver_info (Info const& info);

    Geometry m_geom;
    Box m_grown_domain;
    IntVect m_ngrow;
    OpenBCSolver<typename MF::value_type> m_solver;
};
#endif

/**
 * \ingroup amrex_fft
 * \brief 3D Poisson solver for periodic, Dirichlet & Neumann boundaries in
 * the first two dimensions, and Dirichlet & Neumann in the last
 * dimension. The last dimension could have non-uniform mesh.
 */
template <typename MF = MultiFab>
class PoissonHybrid
{
public:
    using T = typename MF::value_type;

    /**
     * \brief Construct the hybrid Poisson solver (mixed BCs in z with optional nonuniform spacing).
     *
     * \param geom Geometry describing domain and spacing.
     * \param bc   Boundary descriptors for each direction.
     * \param a_info Only the communication strategy is used.
     */
    PoissonHybrid (Geometry const& geom,
                   Array<std::pair<Boundary,Boundary>,AMREX_SPACEDIM> const& bc,
                   Info const& a_info = Info{})
        requires (IsFabArray_v<MF>)
        : m_domain_lo(geom.Domain().smallEnd()),
          m_geom(detail::shift_geom(geom)),
          m_bc(bc)
    {
#if (AMREX_SPACEDIM < 3)
        amrex::Abort("FFT::PoissonHybrid: 1D & 2D todo");
        return;
#endif
        for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
                (bc[idim].first == Boundary::periodic || bc[idim].first == Boundary::even ||
                 bc[idim].first == Boundary::odd) &&
                (bc[idim].second == Boundary::periodic || bc[idim].second == Boundary::even ||
                 bc[idim].second == Boundary::odd),
                "FFT::PoissonHybrid: only periodic, even and odd boundaries are supported");
        }
        bool periodic_xy = true;
        for (int idim = 0; idim < 2; ++idim) {
            if (m_geom.Domain().length(idim) > 1) {
                periodic_xy = periodic_xy && (bc[idim].first == Boundary::periodic);
                AMREX_ALWAYS_ASSERT((bc[idim].first == Boundary::periodic &&
                                     bc[idim].second == Boundary::periodic) ||
                                    (bc[idim].first != Boundary::periodic &&
                                     bc[idim].second != Boundary::periodic));
            }
        }
        AMREX_ALWAYS_ASSERT(bc[2].first != Boundary::periodic &&
                            bc[2].second != Boundary::periodic);
        Info info{};
        info.setTwoDMode(true);
        info.setCommStrategy(a_info.comm_strategy);
        if (m_geom.Domain().length(0) == 1 || m_geom.Domain().length(1) == 1) {
            info.setOneDMode(true);
        }
        if (periodic_xy) {
            m_r2c = std::make_unique<R2C<typename MF::value_type>>(m_geom.Domain(),
                                                                   info);
        } else {
            m_r2x = std::make_unique<R2X<typename MF::value_type>> (m_geom.Domain(),
                                                                    m_bc, info);
        }
        build_spmf();
    }

    /**
     * \brief Solve del dot grad soln = rhs for uniform spacing in all directions.
     *
     * If \p soln has ghost cells, one layer of ghost cells will be filled
     * except for the domain-corner ghost zones the stencil does not use.
     *
     * \param soln Solution MultiFab.
     * \param rhs  Right-hand side MultiFab.
     */
    void solve (MF& soln, MF const& rhs);
    /**
     * \brief Solve with user-specified layer spacing in the heterogeneous dimension.
     *
     * \param soln Solution MultiFab.
     * \param rhs  Right-hand side MultiFab.
     * \param dz   Vector of cell spacings along the hybrid dimension.
     */
    void solve (MF& soln, MF const& rhs, Vector<T> const& dz);
    /**
     * \brief GPU-resident overload that accepts device storage for dz.
     *
     * \param soln Solution MultiFab.
     * \param rhs  Right-hand side MultiFab.
     * \param dz   Device vector of cell spacings along the hybrid dimension.
     */
    void solve (MF& soln, MF const& rhs, Gpu::DeviceVector<T> const& dz);

    /**
     * \brief Solve an independent 2-D Poisson problem on every z-plane.
     *
     * \param a_soln Solution MultiFab (updated plane-by-plane).
     * \param a_rhs  Right-hand side MultiFab.
     */
    void solve_2d (MF& a_soln, MF const& a_rhs);

    /**
     * \brief Solve using arbitrary tridiagonal coefficients along the hybrid dimension.
     *
     * \param a_soln Solution MultiFab.
     * \param a_rhs  Right-hand side MultiFab.
     * \param tria   Functor providing sub-diagonal coefficients.
     * \param tric   Functor providing super-diagonal coefficients.
     */
    template <typename TRIA, typename TRIC>
    void solve (MF& a_soln, MF const& a_rhs, TRIA const& tria, TRIC const& tric);

    // This is public for cuda
    /**
     * \brief CUDA helper that applies the supplied tridiagonal operator along z.
     *
     * \param spmf Spectral MultiFab (either real or complex flavor).
     * \param tria Sub-diagonal functor.
     * \param tric Super-diagonal functor.
     */
    template <typename FA, typename TRIA, typename TRIC>
    void solve_z (FA& spmf, TRIA const& tria, TRIC const& tric);

    /**
     * \brief Layout information for spectral storage used by the hybrid solver.
     *
     * \return BoxArray/DistributionMapping pair describing the complex space decomposition.
     */
    [[nodiscard]] std::pair<BoxArray,DistributionMapping> getSpectralDataLayout () const;

private:

    void build_spmf ();

    IntVect m_domain_lo;
    Geometry m_geom;
    Array<std::pair<Boundary,Boundary>,AMREX_SPACEDIM> m_bc;
    MF m_spmf_r;
    using cMF = FabArray<BaseFab<GpuComplex<T>>>;
    cMF m_spmf_c;
    Array<Gpu::DeviceVector<T>,2> m_cosm1;
    // Declared last so they are destroyed first: their destructors wait for queued work.
    std::unique_ptr<R2X<typename MF::value_type>> m_r2x;
    std::unique_ptr<R2C<typename MF::value_type>> m_r2c;
};

template <typename MF>
void Poisson<MF>::solve (MF& a_soln, MF const& a_rhs)
{
    BL_PROFILE("FFT::Poisson::solve");
    [[maybe_unused]] Gpu::SingleStreamRegion single_stream{};
    [[maybe_unused]] Gpu::SyncAtExitOnly no_sync{};

    MF* soln = &a_soln;
    MF const* rhs = &a_rhs;
    MF solntmp, rhstmp;
    if (m_domain_lo != 0) {
        detail::shift_mfs(m_domain_lo, a_soln, a_rhs, solntmp, rhstmp);
        soln = &solntmp;
        rhs = &rhstmp;
    }

    AMREX_ASSERT(soln->is_cell_centered() && rhs->is_cell_centered());

    using T = typename MF::value_type;

    // Mode i has the half angle hfac*(i+offset). Periodic modes i and
    // nwrap-i are the same.
    GpuArray<int,AMREX_SPACEDIM> nwrap
        {AMREX_D_DECL(2*m_geom.Domain().length(0),
                      2*m_geom.Domain().length(1),
                      2*m_geom.Domain().length(2))};
    GpuArray<T,AMREX_SPACEDIM> hfac;
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
        if (m_bc[idim].first == Boundary::periodic) {
            nwrap[idim] /= 2;
        }
        hfac[idim] = Math::pi<T>()/T(nwrap[idim]);
    }
    GpuArray<T,AMREX_SPACEDIM> dxfac
        {AMREX_D_DECL(T(2)/T(m_geom.CellSize(0)*m_geom.CellSize(0)),
                      T(2)/T(m_geom.CellSize(1)*m_geom.CellSize(1)),
                      T(2)/T(m_geom.CellSize(2)*m_geom.CellSize(2)))};
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
        if (m_geom.Domain().length(idim) == 1) {
            dxfac[idim] = 0;
        }
    }
    auto scale = (m_r2x) ? m_r2x->scalingFactor() : m_r2c->scalingFactor();

    GpuArray<T,AMREX_SPACEDIM> offset{AMREX_D_DECL(T(0),T(0),T(0))};
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
        if (m_bc[idim].first == Boundary::odd &&
            m_bc[idim].second == Boundary::odd)
        {
            offset[idim] = T(1);
        }
        else if ((m_bc[idim].first == Boundary::odd &&
                  m_bc[idim].second == Boundary::even) ||
                 (m_bc[idim].first == Boundary::even &&
                  m_bc[idim].second == Boundary::odd))
        {
            offset[idim] = T(0.5);
        }
    }

    // Tables of cos(theta)-1 per direction, built once on the device of the
    // kernel. They are computed as -2*sin^2(theta/2), which is accurate for
    // small theta.
    if (m_cosm1[0].empty()) {
        auto const n = m_geom.Domain().length();
        for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
            m_cosm1[idim].resize(n[idim]);
        }
#ifdef AMREX_USE_GPU
        // One launch for all directions.
        GpuArray<T*,AMREX_SPACEDIM> p{AMREX_D_DECL(m_cosm1[0].data(), m_cosm1[1].data(),
                                                   m_cosm1[2].data())};
        ParallelFor(n.max(), [=] AMREX_GPU_DEVICE (int i)
        {
            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                if (i < n[idim]) {
                    int ii = (2*i > nwrap[idim]) ? nwrap[idim]-i : i;
                    T s = std::sin(hfac[idim]*(T(ii)+offset[idim]));
                    p[idim][i] = T(-2)*s*s;
                }
            }
        });
#else
        for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
            auto* p = m_cosm1[idim].data();
            int const nw = nwrap[idim];
            T const hf = hfac[idim];
            T const off = offset[idim];
            ParallelFor(n[idim], [=] (int i)
            {
                int ii = (2*i > nw) ? nw-i : i;
                T s = std::sin(hf*(T(ii)+off));
                p[i] = T(-2)*s*s;
            });
        }
#endif
    }
    GpuArray<T const*,AMREX_SPACEDIM> cm1{AMREX_D_DECL(m_cosm1[0].data(), m_cosm1[1].data(),
                                                       m_cosm1[2].data())};

    auto f = [=] AMREX_GPU_DEVICE (int i, int j, int k, auto& spectral_data)
    {
        amrex::ignore_unused(j,k);
        T k2 = AMREX_D_TERM(dxfac[0]*cm1[0][i],
                           +dxfac[1]*cm1[1][j],
                           +dxfac[2]*cm1[2][k]);
        // Select the denominator instead of guarding the division. An
        // optimizing compiler may speculate a guarded division, and 0/0
        // for the zero mode then trips amrex.fpe_trap_invalid.
        T const k2d = (k2 != T(0)) ? k2 : T(1);
        spectral_data /= k2d;
        spectral_data *= scale;
    };

    IntVect const& ng = amrex::elemwiseMin(soln->nGrowVect(), IntVect(1));

    if (m_r2x) {
        m_r2x->forwardThenBackward_doit_0(*rhs, *soln, f, ng, m_geom.periodicity());
        detail::fill_physbc(*soln, m_geom, m_bc);
    } else {
        m_r2c->forward(*rhs);
        m_r2c->post_forward_doit_0(f);
        m_r2c->backward_doit(*soln, ng, m_geom.periodicity());
    }
}

#if (AMREX_SPACEDIM == 3)

template <typename MF>
template <typename FA>
requires (IsFabArray_v<FA>)
PoissonOpenBC<MF>::PoissonOpenBC (Geometry const& geom, IndexType ixtype,
                                  IntVect const& ngrow, Info const& info)
    : m_geom(geom),
      m_grown_domain(amrex::grow(amrex::convert(geom.Domain(),ixtype),ngrow)),
      m_ngrow(ngrow),
      m_solver(m_grown_domain, make_solver_info(info))
{
    define_doit();
}

template <typename MF>
Info PoissonOpenBC<MF>::make_solver_info (Info const& info)
{
    Info solver_info;
    solver_info.openbc_padding = info.openbc_padding;
    solver_info.openbc_padding_nfactors = info.openbc_padding_nfactors;
    solver_info.comm_strategy = info.comm_strategy;
    return solver_info;
}

template <typename MF>
void PoissonOpenBC<MF>::define_doit ()
{
    using T = typename MF::value_type;
    auto const& lo = m_grown_domain.smallEnd();
    auto const dx = T(m_geom.CellSize(0));
    auto const dy = T(m_geom.CellSize(1));
    auto const dz = T(m_geom.CellSize(2));
    auto const gfac = T(1)/T(std::sqrt(T(12)));
    // 0.125 comes from that there are 8 Gauss quadrature points
    auto const fac = T(-0.125) * (dx*dy*dz) / (T(4)*Math::pi<T>());
    m_solver.setGreensFunction([=] AMREX_GPU_DEVICE (int i, int j, int k) -> T
    {
        auto x = (T(i-lo[0]) - gfac) * dx; // first Gauss quadrature point
        auto y = (T(j-lo[1]) - gfac) * dy;
        auto z = (T(k-lo[2]) - gfac) * dz;
        T r = 0;
        for (int gx = 0; gx < 2; ++gx) {
        for (int gy = 0; gy < 2; ++gy) {
        for (int gz = 0; gz < 2; ++gz) {
            auto xg = x + T(2*gx)*gfac*dx;
            auto yg = y + T(2*gy)*gfac*dy;
            auto zg = z + T(2*gz)*gfac*dz;
            r += T(1)/std::sqrt(xg*xg+yg*yg+zg*zg);
        }}}
        return fac * r;
    });
}

template <typename MF>
void PoissonOpenBC<MF>::solve (MF& soln, MF const& rhs)
{
    AMREX_ASSERT(m_grown_domain.ixType() == soln.ixType() && m_grown_domain.ixType() == rhs.ixType());
    m_solver.solve(soln, rhs);
}

#endif /* AMREX_SPACEDIM == 3 */

/// \cond DOXYGEN_IGNORE
namespace fft_poisson_detail {
    template <typename T>
    struct Tri_Zero {
        [[nodiscard]] constexpr T operator() (int, int, int) const
        {
            return 0;
        }
    };

    template <typename T>
    struct Tri_Uniform {
        [[nodiscard]] AMREX_GPU_DEVICE AMREX_FORCE_INLINE
        T operator() (int, int, int) const
        {
            return m_dz2inv;
        }
        T m_dz2inv;
    };

    template <typename T>
    struct TriA {
        [[nodiscard]] AMREX_GPU_DEVICE AMREX_FORCE_INLINE
        T operator() (int, int, int k) const
        {
            return (k > 0) ? T(2.0) / (m_dz[k]*(m_dz[k]+m_dz[k-1]))
                           : T(1.0) / (m_dz[k]* m_dz[k]);
        }
        T const* m_dz;
    };

    template <typename T>
    struct TriC {
        [[nodiscard]] AMREX_GPU_DEVICE AMREX_FORCE_INLINE
        T operator() (int, int, int k) const
        {
            return (k < m_size-1) ? T(2.0) / (m_dz[k]*(m_dz[k]+m_dz[k+1]))
                                  : T(1.0) / (m_dz[k]* m_dz[k]);
        }
        T const* m_dz;
        int m_size;
    };
}
/// \endcond

template <typename MF>
std::pair<BoxArray,DistributionMapping>
PoissonHybrid<MF>::getSpectralDataLayout () const
{
    if (!m_spmf_r.empty()) {
        return std::make_pair(m_spmf_r.boxArray(), m_spmf_r.DistributionMap());
    } else {
        return std::make_pair(m_spmf_c.boxArray(), m_spmf_c.DistributionMap());
    }
}

template <typename MF>
void PoissonHybrid<MF>::build_spmf ()
{
#if (AMREX_SPACEDIM == 3)
    AMREX_ALWAYS_ASSERT(m_geom.Domain().length(2) > 1 &&
                        (m_geom.Domain().length(0) > 1 ||
                         m_geom.Domain().length(1) > 1));

    if (m_r2c) {
        Box cdomain = m_geom.Domain();
        if (cdomain.length(0) > 1) {
            cdomain.setBig(0,cdomain.length(0)/2);
        } else {
            cdomain.setBig(1,cdomain.length(1)/2);
        }
        auto cba = amrex::decompose(cdomain, ParallelContext::NProcsSub(),
                                    {AMREX_D_DECL(true,true,false)});
        DistributionMapping dm = detail::make_iota_distromap(cba.size());
        m_spmf_c.define(cba, dm, 1, 0);
    } else if (m_geom.Domain().length(0) > 1 &&
               m_geom.Domain().length(1) > 1) {
        if (m_r2x->m_cy.empty()) { // spectral data is real
            auto sba = amrex::decompose(m_geom.Domain(),ParallelContext::NProcsSub(),
                                        {AMREX_D_DECL(true,true,false)});
            DistributionMapping dm = detail::make_iota_distromap(sba.size());
            m_spmf_r.define(sba, dm, 1, 0);
        } else { // spectral data is complex. one of the first two dimensions is periodic.
            Box cdomain = m_geom.Domain();
            if (m_bc[0].first == Boundary::periodic) {
                cdomain.setBig(0,cdomain.length(0)/2);
            } else {
                cdomain.setBig(1,cdomain.length(1)/2);
            }
            auto cba = amrex::decompose(cdomain, ParallelContext::NProcsSub(),
                                        {AMREX_D_DECL(true,true,false)});
            DistributionMapping dm = detail::make_iota_distromap(cba.size());
            m_spmf_c.define(cba, dm, 1, 0);
        }
    } else {
        // spectral data is real
        auto sba = amrex::decompose(m_geom.Domain(),ParallelContext::NProcsSub(),
                                    {AMREX_D_DECL(true,true,false)});
        DistributionMapping dm = detail::make_iota_distromap(sba.size());
        m_spmf_r.define(sba, dm, 1, 0);
    }
#else
    amrex::ignore_unused(this);
#endif
}

template <typename MF>
void PoissonHybrid<MF>::solve (MF& soln, MF const& rhs)
{
    auto delz = T(m_geom.CellSize(AMREX_SPACEDIM-1));
    solve(soln, rhs,
          fft_poisson_detail::Tri_Uniform<T>{T(1)/(delz*delz)},
          fft_poisson_detail::Tri_Uniform<T>{T(1)/(delz*delz)});
}

template <typename MF>
void PoissonHybrid<MF>::solve (MF& soln, MF const& rhs, Gpu::DeviceVector<T> const& dz)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        int(dz.size()) == m_geom.Domain().length(2),
        "FFT::PoissonHybrid: dz.size() must equal domain length in z");

    auto const* pdz = dz.dataPtr();
    solve(soln, rhs,
          fft_poisson_detail::TriA<T>{pdz},
          fft_poisson_detail::TriC<T>{pdz,int(dz.size())});
}

template <typename MF>
void PoissonHybrid<MF>::solve (MF& soln, MF const& rhs, Vector<T> const& dz)
{
    AMREX_ASSERT(soln.is_cell_centered() && rhs.is_cell_centered());
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
        int(dz.size()) == m_geom.Domain().length(2),
        "FFT::PoissonHybrid: dz.size() must equal domain length in z");

#ifdef AMREX_USE_GPU
    Gpu::AsyncVector<T> d_dz(dz.size());
    Gpu::htod_memcpy_async(d_dz.data(), dz.data(), dz.size()*sizeof(T));
    auto const* pdz = d_dz.data();
#else
    auto const* pdz = dz.data();
#endif
    solve(soln, rhs,
          fft_poisson_detail::TriA<T>{pdz},
          fft_poisson_detail::TriC<T>{pdz,int(dz.size())});
}

template <typename MF>
void PoissonHybrid<MF>::solve_2d (MF& soln, MF const& rhs)
{
    solve(soln, rhs, fft_poisson_detail::Tri_Zero<T>{}, fft_poisson_detail::Tri_Zero<T>{});
}

template <typename MF>
template <typename TRIA, typename TRIC>
void PoissonHybrid<MF>::solve (MF& a_soln, MF const& a_rhs, TRIA const& tria,
                               TRIC const& tric)
{
    BL_PROFILE("FFT::PoissonHybrid::solve");
    [[maybe_unused]] Gpu::SingleStreamRegion single_stream{};
    [[maybe_unused]] Gpu::SyncAtExitOnly no_sync{};

    AMREX_ASSERT(a_soln.is_cell_centered() && a_rhs.is_cell_centered());

#if (AMREX_SPACEDIM < 3)
    amrex::ignore_unused(a_soln, a_rhs, tria, tric);
#else

    MF* soln = &a_soln;
    MF const* rhs = &a_rhs;
    MF solntmp, rhstmp;
    if (m_domain_lo != 0) {
        detail::shift_mfs(m_domain_lo, a_soln, a_rhs, solntmp, rhstmp);
        soln = &solntmp;
        rhs = &rhstmp;
    }

    IntVect const& ng = amrex::elemwiseMin(soln->nGrowVect(), IntVect(1));

    if (m_r2c)
    {
        m_r2c->forward(*rhs, m_spmf_c);
        solve_z(m_spmf_c, tria, tric);
        m_r2c->backward_doit(m_spmf_c, *soln, ng, m_geom.periodicity());
    }
    else
    {
        if (m_r2x->m_cy.empty()) { // spectral data is real
            m_r2x->forward(*rhs, m_spmf_r);
            solve_z(m_spmf_r, tria, tric);
            m_r2x->backward(m_spmf_r, *soln, ng, m_geom.periodicity());
        } else { // spectral data is complex.
            m_r2x->forward(*rhs, m_spmf_c);
            solve_z(m_spmf_c, tria, tric);
            m_r2x->backward(m_spmf_c, *soln, ng, m_geom.periodicity());
        }
    }

    detail::fill_physbc(*soln, m_geom, m_bc);
#endif
}

template <typename MF>
template <typename FA, typename TRIA, typename TRIC>
void PoissonHybrid<MF>::solve_z (FA& spmf, TRIA const& tria, TRIC const& tric)
{
    BL_PROFILE("PoissonHybrid::solve_z");

#if (AMREX_SPACEDIM < 3)
    amrex::ignore_unused(spmf, tria, tric);
#else
    // Mode i has the half angle hfac*(i+offset). Periodic modes i and
    // nwrap-i are the same.
    int nwrapx = 2*m_geom.Domain().length(0);
    int nwrapy = 2*m_geom.Domain().length(1);
    if (m_bc[0].first == Boundary::periodic) { nwrapx /= 2; }
    if (m_bc[1].first == Boundary::periodic) { nwrapy /= 2; }
    auto hfacx = Math::pi<T>()/T(nwrapx);
    auto hfacy = Math::pi<T>()/T(nwrapy);
    auto dxfac = T(2)/T(m_geom.CellSize(0)*m_geom.CellSize(0));
    auto dyfac = T(2)/T(m_geom.CellSize(1)*m_geom.CellSize(1));
    auto scale = (m_r2x) ? m_r2x->scalingFactor() : m_r2c->scalingFactor();

    if (m_geom.Domain().length(0) == 1) { dxfac = 0; }
    if (m_geom.Domain().length(1) == 1) { dyfac = 0; }

    GpuArray<T,AMREX_SPACEDIM-1> offset{T(0),T(0)};
    for (int idim = 0; idim < AMREX_SPACEDIM-1; ++idim) {
        if (m_geom.Domain().length(idim) > 1) {
            if (m_bc[idim].first == Boundary::odd &&
                m_bc[idim].second == Boundary::odd)
            {
                offset[idim] = T(1);
            }
            else if ((m_bc[idim].first == Boundary::odd &&
                      m_bc[idim].second == Boundary::even) ||
                     (m_bc[idim].first == Boundary::even &&
                      m_bc[idim].second == Boundary::odd))
            {
                offset[idim] = T(0.5);
            }
        }
    }

    if
#ifndef _WIN32
    constexpr
#endif
        (std::is_same_v<TRIA,fft_poisson_detail::Tri_Zero<T>> &&
         std::is_same_v<TRIC,fft_poisson_detail::Tri_Zero<T>>) {
        amrex::ignore_unused(tria,tric);
        // Tables of cos(theta)-1 in x and y, built once on the device of the
        // kernel. They are computed as -2*sin^2(theta/2), which is accurate
        // for small theta.
        if (m_cosm1[0].empty()) {
            int const nx = m_geom.Domain().length(0);
            int const ny = m_geom.Domain().length(1);
            m_cosm1[0].resize(nx);
            m_cosm1[1].resize(ny);
#ifdef AMREX_USE_GPU
            // One launch for both directions.
            T* px = m_cosm1[0].data();
            T* py = m_cosm1[1].data();
            ParallelFor(std::max(nx,ny), [=] AMREX_GPU_DEVICE (int i)
            {
                if (i < nx) {
                    int ii = (2*i > nwrapx) ? nwrapx-i : i;
                    T s = std::sin(hfacx*(T(ii)+offset[0]));
                    px[i] = T(-2)*s*s;
                }
                if (i < ny) {
                    int ii = (2*i > nwrapy) ? nwrapy-i : i;
                    T s = std::sin(hfacy*(T(ii)+offset[1]));
                    py[i] = T(-2)*s*s;
                }
            });
#else
            for (int idim = 0; idim < 2; ++idim) {
                auto* p = m_cosm1[idim].data();
                int const nw = (idim == 0) ? nwrapx : nwrapy;
                T const hf = (idim == 0) ? hfacx : hfacy;
                T const off = offset[idim];
                ParallelFor((idim == 0) ? nx : ny, [=] (int i)
                {
                    int ii = (2*i > nw) ? nw-i : i;
                    T s = std::sin(hf*(T(ii)+off));
                    p[i] = T(-2)*s*s;
                });
            }
#endif
        }
        T const* cm1x = m_cosm1[0].data();
        T const* cm1y = m_cosm1[1].data();
#if defined(AMREX_USE_OMP) && !defined(AMREX_USE_GPU)
#pragma omp parallel
#endif
        for (MFIter mfi(spmf,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            auto const& spectral = spmf.array(mfi);
            auto const& box = mfi.tilebox();
            amrex::ParallelFor(box, [=] AMREX_GPU_DEVICE (int i, int j, int k)
            {
                T k2 = dxfac * cm1x[i]
                    +  dyfac * cm1y[j];
                // Select the denominator instead of guarding the division
                // (see Poisson::solve): avoids a speculated 0/0.
                T const k2d = (k2 != T(0)) ? k2 : T(1);
                spectral(i,j,k) /= k2d;
                spectral(i,j,k) *= scale;
            });
        }
    } else {
        bool zlo_neumann = m_bc[2].first == Boundary::even;
        bool zhi_neumann = m_bc[2].second == Boundary::even;
        bool is_singular = (offset[0] == T(0)) && (offset[1] == T(0))
            && zlo_neumann && zhi_neumann;

        auto nz = m_geom.Domain().length(2);

#ifdef AMREX_USE_GPU
        for (MFIter mfi(spmf); mfi.isValid(); ++mfi)
        {
            auto const& spectral = spmf.array(mfi);
            auto const& box = mfi.validbox();
            auto const& xybox = amrex::makeSlab(box, 2, 0);

            // Thomas algorithm down each z-column. The matrix coefficients
            // are recomputed; only the modified upper diagonal is stored.
            BaseFab<T> scratch_fab(box, 1, The_Async_Arena());
            auto const& scratch = scratch_fab.array();

            amrex::ParallelFor(xybox, [=] AMREX_GPU_DEVICE (int i, int j, int)
            {
                // cos(theta)-1 = -2*sin^2(theta/2)
                int ii = (2*i > nwrapx) ? nwrapx-i : i;
                int jj = (2*j > nwrapy) ? nwrapy-j : j;
                T sa = std::sin(hfacx*(T(ii)+offset[0]));
                T sb = std::sin(hfacy*(T(jj)+offset[1]));
                T k2 = T(-2) * (dxfac*sa*sa + dyfac*sb*sb);

                T cud = tric(i,j,0);
                T bd = k2 - cud;
                if (!zlo_neumann) {
                    bd -= T(2.0)*tria(i,j,0);
                }
                scratch(i,j,0) = cud/bd;
                spectral(i,j,0) = spectral(i,j,0)/bd;

                for (int k = 1; k < nz; k++) {
                    T ald = tria(i,j,k);
                    if (k < nz-1) {
                        cud = tric(i,j,k);
                        bd = k2 - ald - cud;
                    } else {
                        bd = k2 - ald;
                        if (!zhi_neumann) {
                            bd -= T(2.0)*tric(i,j,k);
                        } else if (i == 0 && j == 0 && is_singular) {
                            bd *= T(2.0);
                        }
                    }
                    T den = bd - ald * scratch(i,j,k-1);
                    if (k < nz-1) {
                        scratch(i,j,k) = cud / den;
                    }
                    spectral(i,j,k) = (spectral(i,j,k) - ald * spectral(i,j,k-1)) / den;
                }

                for (int k = nz - 2; k >= 0; k--) {
                    spectral(i,j,k) -= scratch(i,j,k) * spectral(i,j,k + 1);
                    spectral(i,j,k+1) *= scale;
                }
                spectral(i,j,0) *= scale;
            });
        }
#else
        // Tiles are single x-rows spanning all of z. The Thomas algorithm
        // runs down all columns of a row at once, i innermost.
#if defined(AMREX_USE_OMP)
#pragma omp parallel
#endif
        {
            Vector<T> k2v, scratch;
            for (MFIter mfi(spmf, MFItInfo().EnableTiling(IntVect(1024000,1,nz)));
                 mfi.isValid(); ++mfi)
            {
                auto const& spectral = spmf.array(mfi);
                auto const& box = mfi.tilebox();
                int const ilo = box.smallEnd(0);
                int const ihi = box.bigEnd(0);
                int const j = box.smallEnd(1);
                int const nx = box.length(0);
                k2v.resize(nx);
                scratch.resize(std::size_t(nx)*nz);
                T* AMREX_RESTRICT pk2 = k2v.data();
                T* AMREX_RESTRICT ps = scratch.data();

                // cos(theta)-1 = -2*sin^2(theta/2)
                int const jj = (2*j > nwrapy) ? nwrapy-j : j;
                T const sb = std::sin(hfacy*(T(jj)+offset[1]));
                AMREX_PRAGMA_SIMD
                for (int i = ilo; i <= ihi; ++i) {
                    int ii = (2*i > nwrapx) ? nwrapx-i : i;
                    T sa = std::sin(hfacx*(T(ii)+offset[0]));
                    pk2[i-ilo] = T(-2) * (dxfac*sa*sa + dyfac*sb*sb);
                }

                AMREX_PRAGMA_SIMD
                for (int i = ilo; i <= ihi; ++i) {
                    T cud = tric(i,j,0);
                    T bd = pk2[i-ilo] - cud;
                    if (!zlo_neumann) {
                        bd -= T(2.0)*tria(i,j,0);
                    }
                    ps[i-ilo] = cud/bd;
                    spectral(i,j,0) = spectral(i,j,0)/bd;
                }

                for (int k = 1; k < nz-1; k++) {
                    T* AMREX_RESTRICT psk = ps + std::size_t(k)*nx;
                    AMREX_PRAGMA_SIMD
                    for (int i = ilo; i <= ihi; ++i) {
                        T ald = tria(i,j,k);
                        T cud = tric(i,j,k);
                        T bd = pk2[i-ilo] - ald - cud;
                        T den = bd - ald * psk[i-ilo-nx];
                        psk[i-ilo] = cud / den;
                        spectral(i,j,k) = (spectral(i,j,k) - ald * spectral(i,j,k-1)) / den;
                    }
                }

                {
                    int const k = nz-1;
                    T* AMREX_RESTRICT psk = ps + std::size_t(k)*nx;
                    AMREX_PRAGMA_SIMD
                    for (int i = ilo; i <= ihi; ++i) {
                        T ald = tria(i,j,k);
                        T bd = pk2[i-ilo] - ald;
                        if (!zhi_neumann) {
                            bd -= T(2.0)*tric(i,j,k);
                        } else if (i == 0 && j == 0 && is_singular) {
                            bd *= T(2.0);
                        }
                        T den = bd - ald * psk[i-ilo-nx];
                        spectral(i,j,k) = (spectral(i,j,k) - ald * spectral(i,j,k-1)) / den;
                    }
                }

                for (int k = nz - 2; k >= 0; k--) {
                    T* AMREX_RESTRICT psk = ps + std::size_t(k)*nx;
                    AMREX_PRAGMA_SIMD
                    for (int i = ilo; i <= ihi; ++i) {
                        spectral(i,j,k) -= psk[i-ilo] * spectral(i,j,k+1);
                        spectral(i,j,k+1) *= scale;
                    }
                }
                AMREX_PRAGMA_SIMD
                for (int i = ilo; i <= ihi; ++i) {
                    spectral(i,j,0) *= scale;
                }
            }
        }
#endif
    }
#endif
}

/// \cond DOXYGEN_IGNORE
namespace detail {

template <class T>
struct FFTPhysBCTag {
    Array4<T>   dfab;
    Box         dbox;
    Boundary    bc;
    Orientation face;

    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    Box const& box () const noexcept { return dbox; }
};

template <typename MF>
void fill_physbc (MF& mf, Geometry const& geom,
                  Array<std::pair<Boundary,Boundary>,AMREX_SPACEDIM> const& bc)
{
    using T = typename MF::value_type;
    using Tag = FFTPhysBCTag<T>;
    Vector<Tag> tags;

    for (MFIter mfi(mf, MFItInfo{}.DisableDeviceSync()); mfi.isValid(); ++mfi)
    {
        auto const& box = mfi.fabbox();
        auto const& arr = mf.array(mfi);
        for (OrientationIter oit; oit; ++oit) {
            Orientation face = oit();
            int idim = face.coordDir();
            Box b = geom.Domain();
            Boundary fbc;
            if (face.isLow()) {
                b.setRange(idim,geom.Domain().smallEnd(idim)-1);
                fbc = bc[idim].first;
            } else {
                b.setRange(idim,geom.Domain().bigEnd(idim)+1);
                fbc = bc[idim].second;
            }
            b &= box;
            if (b.ok() && fbc != Boundary::periodic) {
                tags.push_back(Tag{.dfab = arr, .dbox = b, .bc = fbc, .face = face});
            }
        }
    }

#if defined(AMREX_USE_GPU)
    amrex::ParallelFor(tags, [=] AMREX_GPU_DEVICE (int i, int j, int k,
                                                   Tag const& tag) noexcept
#else
    auto ntags = int(tags.size());
#ifdef AMREX_USE_OMP
#pragma omp parallel for
#endif
    for (int itag = 0; itag < ntags; ++itag) {
        Tag const& tag = tags[itag];
        amrex::LoopOnCpu(tag.dbox, [&] (int i, int j, int k)
#endif
        {
            int sgn = tag.face.isLow() ? 1 : -1;
            IntVect siv = IntVect(AMREX_D_DECL(i,j,k))
                +  sgn * IntVect::TheDimensionVector(tag.face.coordDir());
            if (tag.bc == Boundary::odd) {
                tag.dfab(i,j,k) = -tag.dfab(siv);
            } else { // even
                tag.dfab(i,j,k) = tag.dfab(siv);
            }
        });
#if !defined(AMREX_USE_GPU)
    }
#endif
}
}
/// \endcond

}

#endif
