#ifndef AMREX_MLALAPLACIAN_H_
#define AMREX_MLALAPLACIAN_H_
#include <AMReX_Config.H>

#include <AMReX_MLCellABecLap.H>
#include <AMReX_MLALap_K.H>
#include <AMReX_MultiFabUtil.H>

namespace amrex {

/**
 * \file AMReX_MLALaplacian.H
 *
 * Multi-component cell-centered operator ``a \phi - b \nabla^2 \phi``
 * on an AMR hierarchy.
 */

template <typename MF>
/// \brief Multi-component ALaplacian (`a` scalar plus optional spatial `a` coeffs).
class MLALaplacianT
    : public MLCellABecLapT<MF>
{
public:

    using FAB = typename MF::fab_type;
    using RT  = typename MF::value_type;

    using BCType = LinOpBCType;
    using BCMode    = typename MLLinOpT<MF>::BCMode;
    using StateMode = typename MLLinOpT<MF>::StateMode;
    using Location  = typename MLLinOpT<MF>::Location;

    //! Construct an empty operator; call define() before use.
    MLALaplacianT () = default;
    /**
     * \brief Convenience constructor that forwards to define().
     *
     * \param a_geom    Per-level geometries.
     * \param a_grids   Per-level grids.
     * \param a_dmap    Distribution mappings.
     * \param a_info    Optional LPInfo overrides.
     * \param a_factory Optional FAB factories per level.
     * \param a_ncomp   Number of components handled by the operator.
     */
    MLALaplacianT (const Vector<Geometry>& a_geom,
                   const Vector<BoxArray>& a_grids,
                   const Vector<DistributionMapping>& a_dmap,
                   const LPInfo& a_info = LPInfo(),
                   const Vector<FabFactory<FAB> const*>& a_factory = {},
                   int a_ncomp = 1);
    ~MLALaplacianT () override;

    MLALaplacianT (const MLALaplacianT<MF>&) = delete;
    MLALaplacianT (MLALaplacianT<MF>&&) = delete;
    MLALaplacianT<MF>& operator= (const MLALaplacianT<MF>&) = delete;
    MLALaplacianT<MF>& operator= (MLALaplacianT<MF>&&) = delete;

    /**
     * \brief Bind the operator to an AMR hierarchy (no overset support).
     *
     * \param a_geom    Per-level geometries.
     * \param a_grids   Per-level grids.
     * \param a_dmap    Distribution mappings.
     * \param a_info    Optional LPInfo overrides.
     * \param a_factory Optional FAB factories per level.
     */
    void define (const Vector<Geometry>& a_geom,
                 const Vector<BoxArray>& a_grids,
                 const Vector<DistributionMapping>& a_dmap,
                 const LPInfo& a_info = LPInfo(),
                 const Vector<FabFactory<FAB> const*>& a_factory = {});

    /**
     * \brief Set constant scalars `a` and `b` in ``a \phi - b \nabla^2 \phi``.
     *
     * \param a Coefficient scaling the zero-th order term.
     * \param b Coefficient scaling the Laplacian term.
     */
    void setScalars (RT a, RT b) noexcept;
    //! Provide per-cell `a` coefficients on AMR level \p amrlev (stored directly in \p alpha).
    void setACoeffs (int amrlev, const MF& alpha);
    //! Same as above, with \p alpha of a different precision.
    template <typename AMF>
    requires (!std::same_as<MF,AMF>)
    void setACoeffs (int amrlev, const AMF& alpha);

    [[nodiscard]] int getNComp () const override { return m_ncomp; }

    [[nodiscard]] bool needsUpdate () const override {
        return (m_needs_update || MLCellABecLapT<MF>::needsUpdate());
    }
    void update () override;

    //! Complete per-level setup (averaging, singularity flags) before solving.
    void prepareForSolve () final;

    [[nodiscard]] bool supportsMixedPrecision () const override {
        return typeid(*this) == typeid(MLALaplacianT<MF>);
    }
    [[nodiscard]] bool supportsNoGpuSync () const override {
        return typeid(*this) == typeid(MLALaplacianT<MF>);
    }
    //! True if level \p amrlev is singular.
    [[nodiscard]] bool isSingular (int amrlev) const final { return m_is_singular[amrlev]; }
    //! Shortcut for the coarsest level singular flag.
    [[nodiscard]] bool isBottomSingular () const final { return m_is_singular[0]; }
    //! Apply the ALaplacian to \p in (writing \p out) on (\p amrlev,\p mglev).
    void Fapply (int amrlev, int mglev, MF& out, const MF& in) const final;
    //! Compute `resid = b - A(in)` in one pass.
    void applyResidual (int amrlev, int mglev, MF& resid, MF& in, const MF& b,
                        BCMode bc_mode, StateMode s_mode,
                        const MLMGBndryT<MF>* bndry=nullptr) const final;
    //! Run a smoothing sweep on (\p amrlev,\p mglev).  \p redblack selects the red (0) or black (1) half of the grid.
    void Fsmooth (int amrlev, int mglev, MF& sol, const MF& rhs, int redblack) const final;
    /**
     * \brief Produce face fluxes on AMR level \p amrlev for the tilebox
     * described by \p mfi using \p sol, writing to \p flux and honoring
     * \p face_only.
     */
    void FFlux (int amrlev, const MFIter& mfi,
                const Array<FAB*,AMREX_SPACEDIM>& flux,
                const FAB& sol, Location /* loc */,
                int face_only=0) const final;

    //! Add the coarse/fine boundary fluxes to the flux register in one pass per level.
    void FFluxReg (int crse_amrlev, const MF& crse_sol, const MF& fine_sol) const final;

    //! Divide \p mf by the diagonal of the operator (used by CG-family bottom solvers).
    void normalize (int amrlev, int mglev, MF& mf) const final;

    //! Scalar alpha applied to the `a` term.
    [[nodiscard]] RT getAScalar () const final { return m_a_scalar; }
    //! Scalar beta applied to the Laplacian term.
    [[nodiscard]] RT getBScalar () const final { return m_b_scalar; }
    //! Access the stored `a` coefficient MultiFab for (\p amrlev,\p mglev).
    [[nodiscard]] MF const* getACoeffs (int amrlev, int mglev) const final
        { return &(m_a_coeffs[amrlev][mglev]); }
    //! ALaplacian has no `b` coefficients; this returns null pointers.
    [[nodiscard]] Array<MF const*,AMREX_SPACEDIM> getBCoeffs (int /*amrlev*/, int /*mglev*/) const final
        { return {{ AMREX_D_DECL(nullptr,nullptr,nullptr)}}; }

    [[nodiscard]] std::unique_ptr<MLLinOpT<MF>> makeNLinOp (int /*grid_size*/) const final {
        amrex::Abort("MLALaplacian::makeNLinOp: Not implemented");
        return std::unique_ptr<MLLinOpT<MF>>{};
    }

    /**
     * \brief Average `a` coefficients down within a single AMR level (fine-to-coarse MG).
     *
     * \param amrlev AMR level.
     * \param a      Vector of per-MG-level coefficient MultiFabs modified in place.
     */
    void averageDownCoeffsSameAmrLevel (int amrlev, Vector<MF>& a);
    //! Average `a` coefficients down across all AMR and MG levels.
    void averageDownCoeffs ();
    /**
     * \brief Average `a` coefficients from fine AMR level \p flev to \p flev-1.
     *
     * \param flev Fine AMR level index (greater than zero).
     */
    void averageDownCoeffsToCoarseAmrLevel (int flev);

private:

    bool m_needs_update = true;

    RT m_a_scalar = std::numeric_limits<RT>::quiet_NaN();
    RT m_b_scalar = std::numeric_limits<RT>::quiet_NaN();
    Vector<Vector<MF> > m_a_coeffs;

    Vector<int> m_is_singular;

    int m_ncomp = 1;

    void updateSingularFlag ();

    //! Mixed precision: give the single precision copy scalars scaled so
    //! that its diagonal is O(1).
    void setSPScale ();

public: // for cuda

    //! Fapply, followed by `out = b - out` in the same pass if \p b is not null.
    void Fapply_doit (int amrlev, int mglev, MF& out, const MF& in, const MF* b) const;
};

template <typename MF>
MLALaplacianT<MF>::MLALaplacianT (const Vector<Geometry>& a_geom,
                                  const Vector<BoxArray>& a_grids,
                                  const Vector<DistributionMapping>& a_dmap,
                                  const LPInfo& a_info,
                                  const Vector<FabFactory<FAB> const*>& a_factory,
                                  int a_ncomp)
    : m_ncomp(a_ncomp)
{
    define(a_geom, a_grids, a_dmap, a_info, a_factory);
}

template <typename MF>
void
MLALaplacianT<MF>::define (const Vector<Geometry>& a_geom,
                           const Vector<BoxArray>& a_grids,
                           const Vector<DistributionMapping>& a_dmap,
                           const LPInfo& a_info,
                           const Vector<FabFactory<FAB> const*>& a_factory)
{
    BL_PROFILE("MLALaplacian::define()");

    MLCellABecLapT<MF>::define(a_geom, a_grids, a_dmap, this->dpInfo(a_info), a_factory);
    this->makeSPLinOp(a_info, [&] (auto const& sp_info) {
        return std::make_unique<MLALaplacianT<fMultiFab>>
            (this->spGeom(a_geom), a_grids, a_dmap, sp_info,
             Vector<FabFactory<BaseFab<float>> const*>{}, m_ncomp);
    });

    const int ncomp = this->getNComp();

    m_a_coeffs.resize(this->m_num_amr_levels);
    for (int amrlev = 0; amrlev < this->m_num_amr_levels; ++amrlev)
    {
        m_a_coeffs[amrlev].resize(this->m_num_mg_levels[amrlev]);
        for (int mglev = 0; mglev < this->m_num_mg_levels[amrlev]; ++mglev)
        {
            m_a_coeffs[amrlev][mglev].define(this->m_grids[amrlev][mglev],
                                             this->m_dmap[amrlev][mglev], ncomp, 0);
        }
    }
}

template <typename MF>
MLALaplacianT<MF>::~MLALaplacianT () = default;

template <typename MF>
void
MLALaplacianT<MF>::setScalars (RT a, RT b) noexcept
{
    m_a_scalar = a;
    m_b_scalar = b;
    if (a == RT(0.0))
    {
        for (int amrlev = 0; amrlev < this->m_num_amr_levels; ++amrlev)
        {
            m_a_coeffs[amrlev][0].setVal(RT(0.0));
        }
    }
    m_needs_update = true;
    // The single precision copy gets the scalars, scaled, in setSPScale.
}

template <typename MF>
void
MLALaplacianT<MF>::setACoeffs (int amrlev, const MF& alpha)
{
    [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};
    const int ncomp = this->getNComp();
    m_a_coeffs[amrlev][0].LocalCopy(alpha, 0, 0, ncomp, IntVect(0));
    m_needs_update = true;
    this->template spForward<MLALaplacianT>([&] (auto* sp) { sp->setACoeffs(amrlev, alpha); });
}

template <typename MF>
template <typename AMF>
requires (!std::same_as<MF,AMF>)
void
MLALaplacianT<MF>::setACoeffs (int amrlev, const AMF& alpha)
{
    [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};
    const int ncomp = this->getNComp();
    m_a_coeffs[amrlev][0].LocalCopy(alpha, 0, 0, ncomp, IntVect(0));
    m_needs_update = true;
    this->template spForward<MLALaplacianT>([&] (auto* sp) { sp->setACoeffs(amrlev, alpha); });
}

template <typename MF>
void
MLALaplacianT<MF>::averageDownCoeffs ()
{
    BL_PROFILE("MLALaplacian::averageDownCoeffs()");

    for (int amrlev = this->m_num_amr_levels-1; amrlev > 0; --amrlev)
    {
        auto& fine_a_coeffs = m_a_coeffs[amrlev];

        averageDownCoeffsSameAmrLevel(amrlev, fine_a_coeffs);
        averageDownCoeffsToCoarseAmrLevel(amrlev);
    }

    averageDownCoeffsSameAmrLevel(0, m_a_coeffs[0]);
}

template <typename MF>
void
MLALaplacianT<MF>::averageDownCoeffsSameAmrLevel (int amrlev, Vector<MF>& a)
{
    const int ncomp = this->getNComp();
    const int nmglevs = a.size();
    for (int mglev = 1; mglev < nmglevs; ++mglev)
    {
        if (m_a_scalar == RT(0.0))
        {
            a[mglev].setVal(RT(0.0));
        }
        else
        {
            IntVect ratio = (amrlev > 0) ? IntVect(this->mg_coarsen_ratio) : this->mg_coarsen_ratio_vec[mglev-1];
            if (this->hasHiddenDimension()) { ratio[this->hiddenDirection()] = 1; }
            amrex::average_down(a[mglev-1], a[mglev], 0, ncomp, ratio);
        }
    }
}

template <typename MF>
void
MLALaplacianT<MF>::averageDownCoeffsToCoarseAmrLevel (int flev)
{
    const int ncomp = this->getNComp();
    auto& fine_a_coeffs = m_a_coeffs[flev  ].back();
    auto& crse_a_coeffs = m_a_coeffs[flev-1].front();

    if (m_a_scalar != RT(0.0)) {
        // We coarsen from the back of flev to the front of flev-1.
        // So we use this->mg_coarsen_ratio (1 in the hidden direction).
        IntVect ratio(this->mg_coarsen_ratio);
        if (this->hasHiddenDimension()) { ratio[this->hiddenDirection()] = 1; }
        amrex::average_down(fine_a_coeffs, crse_a_coeffs, 0, ncomp, ratio);
    }
}

template <typename MF>
void
MLALaplacianT<MF>::updateSingularFlag ()
{
    m_is_singular.clear();
    m_is_singular.resize(this->m_num_amr_levels, false);
    auto itlo = std::ranges::find(this->m_lobc[0], BCType::Dirichlet);
    auto ithi = std::ranges::find(this->m_hibc[0], BCType::Dirichlet);
    if (itlo == this->m_lobc[0].end() && ithi == this->m_hibc[0].end())
    {  // No Dirichlet
        for (int alev = 0; alev < this->m_num_amr_levels; ++alev)
        {
            if (this->m_domain_covered[alev])
            {
                if (m_a_scalar == RT(0.0))
                {
                    m_is_singular[alev] = true;
                }
                else
                {
                    // We are only testing component 0 here, assuming the others
                    // are similar.
                    RT asum = m_a_coeffs[alev].back().sum(0,IntVect(0));
                    RT amax = m_a_coeffs[alev].back().norminf(0,1,IntVect(0));
                    m_is_singular[alev] = (std::abs(asum) <= amax * RT(1.e-12));
                }
            }
        }
    }

    if (!m_is_singular[0] && this->m_needs_coarse_data_for_bc &&
        this->m_coarse_fine_bc_type == BCType::Neumann)
    {
        bool lev0_a_is_zero = false;
        if (m_a_scalar == RT(0.0)) {
            lev0_a_is_zero = true;
        } else {
            RT asum = m_a_coeffs[0].back().sum(0,IntVect(0));
            RT amax = m_a_coeffs[0].back().norminf(0,1,IntVect(0));
            lev0_a_is_zero = std::abs(asum) <= amax * RT(1.e-12);
        }

        if (lev0_a_is_zero) {
            auto bbox = this->m_grids[0][0].minimalBox();
            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                if (this->m_lobc[0][idim] == BCType::Dirichlet) {
                    bbox.growLo(idim,1);
                }
                if (this->m_hibc[0][idim] == BCType::Dirichlet) {
                    bbox.growHi(idim,1);
                }
            }
            if (this->m_geom[0][0].Domain().contains(bbox)) {
                m_is_singular[0] = true;
            }
        }
    }
}

template <typename MF>
void
MLALaplacianT<MF>::prepareForSolve ()
{
    BL_PROFILE("MLALaplacian::prepareForSolve()");
    MLCellABecLapT<MF>::prepareForSolve();
    averageDownCoeffs();
    updateSingularFlag();
    setSPScale();
    m_needs_update = false;
}

template <typename MF>
void
MLALaplacianT<MF>::update ()
{
    if (MLCellABecLapT<MF>::needsUpdate()) { MLCellABecLapT<MF>::update(); }
    averageDownCoeffs();
    updateSingularFlag();
    setSPScale();
    m_needs_update = false;
}

template <typename MF>
void
MLALaplacianT<MF>::setSPScale ()
{
    this->template spForward<MLALaplacianT>([&] (auto* sp) {
        // Estimate of the max diagonal of each component on the AMR levels,
        // one reduction
        Vector<RT> diag(m_ncomp, RT(0.0));
        for (int alev = 0; alev < this->m_num_amr_levels; ++alev) {
            for (int n = 0; n < m_ncomp; ++n) {
                RT d = std::abs(m_a_scalar) * m_a_coeffs[alev][0].norminf(n, 1, IntVect(0), true);
                for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                    if (idim == this->info.hidden_direction) { continue; }
                    RT const dxinv = RT(1.0) / this->m_geom[alev][0].CellSize(idim);
                    d += std::abs(m_b_scalar) * RT(2.0)*dxinv*dxinv;
                }
                diag[n] = std::max(diag[n], d);
            }
        }
        ParallelAllReduce::Max(diag.data(), m_ncomp, ParallelContext::CommunicatorSub());
        // The copy's lengths are lambda times ours, which scales its b
        // term by lambda^-2 and its metric term by lambda^p.
        RT const sigma = this->spScaleFor(this->spDiagForScale(diag));
        auto const lambda = static_cast<RT>(this->m_sp_length_scale);
        this->m_sp_scale = sigma * static_cast<RT>(std::pow(lambda, this->spMetricExponent()));
        sp->setScalars(static_cast<float>(sigma * m_a_scalar),
                       static_cast<float>(sigma * lambda*lambda * m_b_scalar));
    });
}

template <typename MF>
void
MLALaplacianT<MF>::Fapply (int amrlev, int mglev, MF& out, const MF& in) const
{
    BL_PROFILE("MLALaplacian::Fapply()");
    Fapply_doit(amrlev, mglev, out, in, nullptr);
}

template <typename MF>
void
MLALaplacianT<MF>::applyResidual (int amrlev, int mglev, MF& resid, MF& in, const MF& b,
                                  BCMode bc_mode, StateMode s_mode,
                                  const MLMGBndryT<MF>* bndry) const
{
    // A derived operator may have its own apply.
    if (typeid(*this) != typeid(MLALaplacianT<MF>)) {
        MLCellLinOpT<MF>::applyResidual(amrlev, mglev, resid, in, b, bc_mode, s_mode, bndry);
        return;
    }

    BL_PROFILE("MLALaplacian::applyResidual()");

    this->applyBC(amrlev, mglev, in, bc_mode, s_mode, bndry);
    Fapply_doit(amrlev, mglev, resid, in, &b);
}

template <typename MF>
void
MLALaplacianT<MF>::Fapply_doit (int amrlev, int mglev, MF& out, const MF& in, const MF* b) const
{
    const int ncomp = this->getNComp();

    const MF& acoef = m_a_coeffs[amrlev][mglev];

    const GpuArray<RT,AMREX_SPACEDIM> dxinv
        {AMREX_D_DECL(RT(this->m_geom[amrlev][mglev].InvCellSize(0)),
                      RT(this->m_geom[amrlev][mglev].InvCellSize(1)),
                      RT(this->m_geom[amrlev][mglev].InvCellSize(2)))};
#if (AMREX_SPACEDIM < 3)
    const RT dx = RT(this->m_geom[amrlev][mglev].CellSize(0));
    const RT probxlo = RT(this->m_geom[amrlev][mglev].ProbLo(0));
#endif

#if (AMREX_SPACEDIM == 3)
    GpuArray<RT,2> dhinv {this->get_d0(dxinv[0], dxinv[1], dxinv[2]),
                          this->get_d1(dxinv[0], dxinv[1], dxinv[2])};
#endif

    const RT ascalar = m_a_scalar;
    const RT bscalar = m_b_scalar;

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && !this->hasHiddenDimension())
    {
        const auto& xma = in.const_arrays();
        const auto& yma = out.arrays();
        const auto& ama = acoef.const_arrays();
        // Null without b.
        const auto& bma = b ? b->const_arrays() : MultiArray4<RT const>{};
#if (AMREX_SPACEDIM != 3)
        const bool has_metric_term = this->m_has_metric_term;
#endif
        ParallelFor(out, IntVect(0), ncomp,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
        {
            auto const& y = yma[box_no];
#if (AMREX_SPACEDIM != 3)
            if (has_metric_term) {
                mlalap_adotx_m(i, j, k, n, y, xma[box_no], ama[box_no], dxinv, ascalar, bscalar,
                               dx, probxlo);
            } else
#endif
            {
                mlalap_adotx(i, j, k, n, y, xma[box_no], ama[box_no], dxinv, ascalar, bscalar);
            }
            if (bma) { y(i,j,k,n) = bma[box_no](i,j,k,n) - y(i,j,k,n); }
        });
        if (!Gpu::inNoSyncRegion()) {
            Gpu::streamSynchronize();
        }
        return;
    }
#endif

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(out, TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        const auto& xfab = in.array(mfi);
        const auto& yfab = out.array(mfi);
        const auto& afab = acoef.array(mfi);
        // Null without b.
        const auto& bfab = b ? b->const_array(mfi) : Array4<RT const>{};

#if (AMREX_SPACEDIM != 3)
        if (this->m_has_metric_term) {
            AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( bx, tbx,
            {
                mlalap_adotx_m(tbx, yfab, xfab, afab, dxinv, ascalar, bscalar, dx, probxlo, ncomp);
                if (bfab) { mllinop_resid(tbx, yfab, bfab, ncomp); }
            });
        } else {
            AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( bx, tbx,
            {
                mlalap_adotx(tbx, yfab, xfab, afab, dxinv, ascalar, bscalar, ncomp);
                if (bfab) { mllinop_resid(tbx, yfab, bfab, ncomp); }
            });
        }
#else
        if (this->hasHiddenDimension()) {
            Box const& bx2d = this->compactify(bx);
            const auto& xfab2d = this->compactify(xfab);
            const auto& yfab2d = this->compactify(yfab);
            const auto& afab2d = this->compactify(afab);
            const auto& bfab2d = b ? this->compactify(bfab) : Array4<RT const>{};
            AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( bx2d, tbx2d,
            {
                TwoD::mlalap_adotx(tbx2d, yfab2d, xfab2d, afab2d, dhinv, ascalar, bscalar, ncomp);
                if (bfab2d) { mllinop_resid(tbx2d, yfab2d, bfab2d, ncomp); }
            });
        } else {
            AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( bx, tbx,
            {
                mlalap_adotx(tbx, yfab, xfab, afab, dxinv, ascalar, bscalar, ncomp);
                if (bfab) { mllinop_resid(tbx, yfab, bfab, ncomp); }
            });
        }
#endif
    }
}

template <typename MF>
void
MLALaplacianT<MF>::normalize (int amrlev, int mglev, MF& mf) const
{
    BL_PROFILE("MLALaplacian::normalize()");

    const int ncomp = this->getNComp();

    const MF& acoef = m_a_coeffs[amrlev][mglev];

    const GpuArray<RT,AMREX_SPACEDIM> dxinv
        {AMREX_D_DECL(RT(this->m_geom[amrlev][mglev].InvCellSize(0)),
                      RT(this->m_geom[amrlev][mglev].InvCellSize(1)),
                      RT(this->m_geom[amrlev][mglev].InvCellSize(2)))};
#if (AMREX_SPACEDIM < 3)
    const RT dx = RT(this->m_geom[amrlev][mglev].CellSize(0));
    const RT probxlo = RT(this->m_geom[amrlev][mglev].ProbLo(0));
#endif

#if (AMREX_SPACEDIM == 3)
    GpuArray<RT,2> dhinv {this->get_d0(dxinv[0], dxinv[1], dxinv[2]),
                          this->get_d1(dxinv[0], dxinv[1], dxinv[2])};
#endif

    const RT ascalar = m_a_scalar;
    const RT bscalar = m_b_scalar;

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(mf, TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        const auto& fab = mf.array(mfi);
        const auto& afab = acoef.array(mfi);

#if (AMREX_SPACEDIM != 3)
        if (this->m_has_metric_term) {
            AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( bx, tbx,
            {
                mlalap_normalize_m(tbx, fab, afab, dxinv, ascalar, bscalar, dx, probxlo, ncomp);
            });
        } else {
            AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( bx, tbx,
            {
                mlalap_normalize(tbx, fab, afab, dxinv, ascalar, bscalar, ncomp);
            });
        }
#else
        if (this->hasHiddenDimension()) {
            Box const& bx2d = this->compactify(bx);
            const auto&  fab2d = this->compactify(fab);
            const auto& afab2d = this->compactify(afab);
            AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( bx2d, tbx2d,
            {
                TwoD::mlalap_normalize(tbx2d, fab2d, afab2d, dhinv, ascalar, bscalar, ncomp);
            });
        } else {
            AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( bx, tbx,
            {
                mlalap_normalize(tbx, fab, afab, dxinv, ascalar, bscalar, ncomp);
            });
        }
#endif
    }
}

template <typename MF>
void
MLALaplacianT<MF>::Fsmooth (int amrlev, int mglev, MF& sol, const MF& rhs, int redblack) const
{
    BL_PROFILE("MLALaplacian::Fsmooth()");

    const int ncomp = this->getNComp();

    const MF& acoef = m_a_coeffs[amrlev][mglev];
    const auto& undrrelxr = this->m_undrrelxr[amrlev][mglev];
    const auto& maskvals  = this->m_maskvals [amrlev][mglev];

    OrientationIter oitr;

    const auto& f0 = undrrelxr[oitr()]; ++oitr;
    const auto& f1 = undrrelxr[oitr()]; ++oitr;
#if (AMREX_SPACEDIM > 1)
    const auto& f2 = undrrelxr[oitr()]; ++oitr;
    const auto& f3 = undrrelxr[oitr()]; ++oitr;
#if (AMREX_SPACEDIM > 2)
    const auto& f4 = undrrelxr[oitr()]; ++oitr;
    const auto& f5 = undrrelxr[oitr()]; ++oitr;
#endif
#endif

    const MultiMask& mm0 = maskvals[0];
    const MultiMask& mm1 = maskvals[1];
#if (AMREX_SPACEDIM > 1)
    const MultiMask& mm2 = maskvals[2];
    const MultiMask& mm3 = maskvals[3];
#if (AMREX_SPACEDIM > 2)
    const MultiMask& mm4 = maskvals[4];
    const MultiMask& mm5 = maskvals[5];
#endif
#endif

    const Real* dxinv = this->m_geom[amrlev][mglev].InvCellSize();
    AMREX_D_TERM(const RT dhx = m_b_scalar*RT(dxinv[0]*dxinv[0]);,
                 const RT dhy = m_b_scalar*RT(dxinv[1]*dxinv[1]);,
                 const RT dhz = m_b_scalar*RT(dxinv[2]*dxinv[2]););

#if (AMREX_SPACEDIM == 3)
    RT dh0 = this->get_d0(dhx, dhy, dhz);
    RT dh1 = this->get_d1(dhx, dhy, dhz);
#endif

#if (AMREX_SPACEDIM < 3)
    const RT dx = RT(this->m_geom[amrlev][mglev].CellSize(0));
    const RT probxlo = RT(this->m_geom[amrlev][mglev].ProbLo(0));
#endif

    const RT alpha = m_a_scalar;

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && !this->hasHiddenDimension())
    {
        const auto& m0ma = mm0.const_arrays();
        const auto& m1ma = mm1.const_arrays();
        const auto& f0ma = f0.const_arrays();
        const auto& f1ma = f1.const_arrays();
#if (AMREX_SPACEDIM > 1)
        const auto& m2ma = mm2.const_arrays();
        const auto& m3ma = mm3.const_arrays();
        const auto& f2ma = f2.const_arrays();
        const auto& f3ma = f3.const_arrays();
#if (AMREX_SPACEDIM > 2)
        const auto& m4ma = mm4.const_arrays();
        const auto& m5ma = mm5.const_arrays();
        const auto& f4ma = f4.const_arrays();
        const auto& f5ma = f5.const_arrays();
#endif
#endif
        const auto& solnma = sol.arrays();
        const auto& rhsma = rhs.const_arrays();
        const auto& ama = acoef.const_arrays();

#if (AMREX_SPACEDIM < 3)
        if (this->m_has_metric_term) {
            ParallelForRedBlack(sol, ncomp, redblack,
            [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
            {
                Box vbx(ama[box_no]);
                mlalap_gsrb_m(i,j,k,n, solnma[box_no], rhsma[box_no], alpha,
                              AMREX_D_DECL(dhx, dhy, dhz), ama[box_no],
                              f0ma[box_no], m0ma[box_no],
                              f1ma[box_no], m1ma[box_no],
#if (AMREX_SPACEDIM > 1)
                              f2ma[box_no], m2ma[box_no],
                              f3ma[box_no], m3ma[box_no],
#endif
                              vbx, redblack, dx, probxlo);
            });
        } else
#endif
        {
            ParallelForRedBlack(sol, ncomp, redblack,
            [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
            {
                Box vbx(ama[box_no]);
                mlalap_gsrb(i,j,k,n, solnma[box_no], rhsma[box_no], alpha,
                            AMREX_D_DECL(dhx, dhy, dhz), ama[box_no],
                            f0ma[box_no], m0ma[box_no],
                            f1ma[box_no], m1ma[box_no],
#if (AMREX_SPACEDIM > 1)
                            f2ma[box_no], m2ma[box_no],
                            f3ma[box_no], m3ma[box_no],
#if (AMREX_SPACEDIM > 2)
                            f4ma[box_no], m4ma[box_no],
                            f5ma[box_no], m5ma[box_no],
#endif
#endif
                            vbx, redblack);
            });
        }
        Gpu::streamSyncUnlessNoSync();
        return;
    }
#endif

    MFItInfo mfi_info;
    if (Gpu::notInLaunchRegion()) { mfi_info.EnableTiling().SetDynamic(true); }

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(sol,mfi_info); mfi.isValid(); ++mfi)
    {
        const auto& m0 = mm0.array(mfi);
        const auto& m1 = mm1.array(mfi);
#if (AMREX_SPACEDIM > 1)
        const auto& m2 = mm2.array(mfi);
        const auto& m3 = mm3.array(mfi);
#if (AMREX_SPACEDIM > 2)
        const auto& m4 = mm4.array(mfi);
        const auto& m5 = mm5.array(mfi);
#endif
#endif

        const Box& tbx = mfi.tilebox();
        const Box& vbx = mfi.validbox();
        const auto& solnfab = sol.array(mfi);
        const auto& rhsfab  = rhs.array(mfi);
        const auto& afab    = acoef.array(mfi);

        const auto& f0fab = f0.array(mfi);
        const auto& f1fab = f1.array(mfi);
#if (AMREX_SPACEDIM > 1)
        const auto& f2fab = f2.array(mfi);
        const auto& f3fab = f3.array(mfi);
#if (AMREX_SPACEDIM > 2)
        const auto& f4fab = f4.array(mfi);
        const auto& f5fab = f5.array(mfi);
#endif
#endif

#if (AMREX_SPACEDIM == 1)
        if (this->m_has_metric_term) {
            AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( tbx, thread_box,
            {
                mlalap_gsrb_m(thread_box, solnfab, rhsfab, alpha, dhx,
                              afab,
                              f0fab, m0,
                              f1fab, m1,
                              vbx, redblack,
                              dx, probxlo, ncomp);
            });
        } else {
            AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( tbx, thread_box,
            {
                mlalap_gsrb(thread_box, solnfab, rhsfab, alpha, dhx,
                            afab,
                            f0fab, m0,
                            f1fab, m1,
                            vbx, redblack, ncomp);
            });
        }

#endif

#if (AMREX_SPACEDIM == 2)
        if (this->m_has_metric_term) {
            AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( tbx, thread_box,
            {
                mlalap_gsrb_m(thread_box, solnfab, rhsfab, alpha, dhx, dhy,
                              afab,
                              f0fab, m0,
                              f1fab, m1,
                              f2fab, m2,
                              f3fab, m3,
                              vbx, redblack,
                              dx, probxlo, ncomp);
            });
        } else {
            AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( tbx, thread_box,
            {
                mlalap_gsrb(thread_box, solnfab, rhsfab, alpha, dhx, dhy,
                            afab,
                            f0fab, m0,
                            f1fab, m1,
                            f2fab, m2,
                            f3fab, m3,
                            vbx, redblack, ncomp);
            });
        }
#endif

#if (AMREX_SPACEDIM == 3)
        if (this->hasHiddenDimension()) {
            Box const& tbx_2d = this->compactify(tbx);
            Box const& vbx_2d = this->compactify(vbx);
            const auto& solnfab_2d = this->compactify(solnfab);
            const auto& rhsfab_2d = this->compactify(rhsfab);
            const auto& afab_2d = this->compactify(afab);
            const auto& f0fab_2d = this->compactify(this->get_d0(f0fab,f1fab,f2fab));
            const auto& f1fab_2d = this->compactify(this->get_d1(f0fab,f1fab,f2fab));
            const auto& f2fab_2d = this->compactify(this->get_d0(f3fab,f4fab,f5fab));
            const auto& f3fab_2d = this->compactify(this->get_d1(f3fab,f4fab,f5fab));
            const auto& m0_2d = this->compactify(this->get_d0(m0,m1,m2));
            const auto& m1_2d = this->compactify(this->get_d1(m0,m1,m2));
            const auto& m2_2d = this->compactify(this->get_d0(m3,m4,m5));
            const auto& m3_2d = this->compactify(this->get_d1(m3,m4,m5));
            AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( tbx_2d, thread_box,
            {
                TwoD::mlalap_gsrb(thread_box, solnfab_2d, rhsfab_2d, alpha, dh0, dh1,
                                  afab_2d,
                                  f0fab_2d, m0_2d,
                                  f1fab_2d, m1_2d,
                                  f2fab_2d, m2_2d,
                                  f3fab_2d, m3_2d,
                                  vbx_2d, redblack, ncomp);
            });
        } else {
            AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( tbx, thread_box,
            {
                mlalap_gsrb(thread_box, solnfab, rhsfab, alpha, dhx, dhy, dhz,
                            afab,
                            f0fab, m0,
                            f1fab, m1,
                            f2fab, m2,
                            f3fab, m3,
                            f4fab, m4,
                            f5fab, m5,
                            vbx, redblack, ncomp);
            });
        }
#endif
    }
}

template <typename MF>
void
MLALaplacianT<MF>::FFlux (int amrlev, const MFIter& mfi,
                          const Array<FAB*,AMREX_SPACEDIM>& flux,
                          const FAB& sol, Location, int face_only) const
{
    BL_PROFILE("MLALaplacian::FFlux()");

    const int ncomp = this->getNComp();
    const int mglev = 0;
    const Box& box = mfi.tilebox();
    const Real* dxinv = this->m_geom[amrlev][mglev].InvCellSize();

    AMREX_D_TERM(const auto& fxarr = flux[0]->array();,
                 const auto& fyarr = flux[1]->array();,
                 const auto& fzarr = flux[2]->array(););
    const auto& solarr = sol.array();

#if (AMREX_SPACEDIM != 3)
    const RT dx = RT(this->m_geom[amrlev][mglev].CellSize(0));
    const RT probxlo = RT(this->m_geom[amrlev][mglev].ProbLo(0));
#endif

#if (AMREX_SPACEDIM == 3)
    if (face_only) {
        if (this->hiddenDirection() != 0) {
            RT fac = m_b_scalar * RT(dxinv[0]);
            Box blo = amrex::bdryLo(box, 0);
            int blen = box.length(0);
            AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( blo, tbox,
            {
                mlalap_flux_xface(tbox, fxarr, solarr, fac, blen, ncomp);
            });
        } else {
            flux[0]->template setVal<RunOn::Device>(RT(0.0));
        }
        if (this->hiddenDirection() != 1) {
            RT fac = m_b_scalar * RT(dxinv[1]);
            Box blo = amrex::bdryLo(box, 1);
            int blen = box.length(1);
            AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( blo, tbox,
            {
                mlalap_flux_yface(tbox, fyarr, solarr, fac, blen, ncomp);
            });
        } else {
            flux[1]->template setVal<RunOn::Device>(RT(0.0));
        }
        if (this->hiddenDirection() != 2) {
            RT fac = m_b_scalar * RT(dxinv[2]);
            Box blo = amrex::bdryLo(box, 2);
            int blen = box.length(2);
            AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( blo, tbox,
            {
                mlalap_flux_zface(tbox, fzarr, solarr, fac, blen, ncomp);
            });
        } else {
            flux[2]->template setVal<RunOn::Device>(RT(0.0));
        }
    } else {
        if (this->hiddenDirection() != 0) {
            RT fac = m_b_scalar * RT(dxinv[0]);
            Box bflux = amrex::surroundingNodes(box, 0);
            AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( bflux, tbox,
            {
                mlalap_flux_x(tbox, fxarr, solarr, fac, ncomp);
            });
        } else {
            flux[0]->template setVal<RunOn::Device>(RT(0.0));
        }
        if (this->hiddenDirection() != 1) {
            RT fac = m_b_scalar * RT(dxinv[1]);
            Box bflux = amrex::surroundingNodes(box, 1);
            AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( bflux, tbox,
            {
                mlalap_flux_y(tbox, fyarr, solarr, fac, ncomp);
            });
        } else {
            flux[1]->template setVal<RunOn::Device>(RT(0.0));
        }
        if (this->hiddenDirection() != 2) {
            RT fac = m_b_scalar * RT(dxinv[2]);
            Box bflux = amrex::surroundingNodes(box, 2);
            AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( bflux, tbox,
            {
                mlalap_flux_z(tbox, fzarr, solarr, fac, ncomp);
            });
        } else {
            flux[2]->template setVal<RunOn::Device>(RT(0.0));
        }
    }
#elif (AMREX_SPACEDIM == 2)
    if (face_only) {
        if (this->hiddenDirection() != 0) {
            RT fac = m_b_scalar * RT(dxinv[0]);
            Box blo = amrex::bdryLo(box, 0);
            int blen = box.length(0);
            if (this->m_has_metric_term) {
                AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( blo, tbox,
                {
                    mlalap_flux_xface_m(tbox, fxarr, solarr, fac, blen, dx, probxlo, ncomp);
                });
            } else {
                AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( blo, tbox,
                {
                    mlalap_flux_xface(tbox, fxarr, solarr, fac, blen, ncomp);
                });
            }
        } else {
            flux[0]->template setVal<RunOn::Device>(RT(0.0));
        }
        if (this->hiddenDirection() != 1) {
            RT fac = m_b_scalar * RT(dxinv[1]);
            Box blo = amrex::bdryLo(box, 1);
            int blen = box.length(1);
            if (this->m_has_metric_term) {
                AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( blo, tbox,
                {
                    mlalap_flux_yface_m(tbox, fyarr, solarr, fac, blen, dx, probxlo, ncomp);
                });
            } else {
                AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( blo, tbox,
                {
                    mlalap_flux_yface(tbox, fyarr, solarr, fac, blen, ncomp);
                });
            }
        } else {
            flux[1]->template setVal<RunOn::Device>(RT(0.0));
        }
    } else {
        if (this->hiddenDirection() != 0) {
            RT fac = m_b_scalar * RT(dxinv[0]);
            Box bflux = amrex::surroundingNodes(box, 0);
            if (this->m_has_metric_term) {
                AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( bflux, tbox,
                {
                    mlalap_flux_x_m(tbox, fxarr, solarr, fac, dx, probxlo, ncomp);
                });
            } else {
                AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( bflux, tbox,
                {
                    mlalap_flux_x(tbox, fxarr, solarr, fac, ncomp);
                });
            }
        } else {
            flux[0]->template setVal<RunOn::Device>(RT(0.0));
        }
        if (this->hiddenDirection() != 1) {
            RT fac = m_b_scalar * RT(dxinv[1]);
            Box bflux = amrex::surroundingNodes(box, 1);
            if (this->m_has_metric_term) {
                AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( bflux, tbox,
                {
                    mlalap_flux_y_m(tbox, fyarr, solarr, fac, dx, probxlo, ncomp);
                });
            } else {
                AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( bflux, tbox,
                {
                    mlalap_flux_y(tbox, fyarr, solarr, fac, ncomp);
                });
            }
        } else {
            flux[1]->template setVal<RunOn::Device>(RT(0.0));
        }
    }
#else
    if (face_only) {
        RT fac = m_b_scalar * RT(dxinv[0]);
        Box blo = amrex::bdryLo(box, 0);
        int blen = box.length(0);
        if (this->m_has_metric_term) {
            AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( blo, tbox,
            {
                mlalap_flux_xface_m(tbox, fxarr, solarr, fac, blen, dx, probxlo, ncomp);
            });
        } else {
            AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( blo, tbox,
            {
                mlalap_flux_xface(tbox, fxarr, solarr, fac, blen, ncomp);
            });
        }
    } else {
        RT fac = m_b_scalar * RT(dxinv[0]);
        Box bflux = amrex::surroundingNodes(box, 0);
        if (this->m_has_metric_term) {
            AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( bflux, tbox,
            {
                mlalap_flux_x_m(tbox, fxarr, solarr, fac, dx, probxlo, ncomp);
            });
        } else {
            AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( bflux, tbox,
            {
                mlalap_flux_x(tbox, fxarr, solarr, fac, ncomp);
            });
        }
    }
#endif
}

template <typename MF>
void
MLALaplacianT<MF>::FFluxReg (int crse_amrlev, const MF& crse_sol, const MF& fine_sol) const
{
#ifdef AMREX_USE_GPU
    if (Gpu::notInLaunchRegion()) {
        MLCellLinOpT<MF>::FFluxReg(crse_amrlev, crse_sol, fine_sol);
        return;
    }
#endif

    BL_PROFILE("MLALaplacian::FFluxReg()");

    auto& fluxreg = this->m_fluxreg[crse_amrlev];
    const int ncomp = this->getNComp();
    const int hidden_dir = this->hiddenDirection();
#if (AMREX_SPACEDIM != 3)
    const bool has_metric_term = this->m_has_metric_term;
#endif

    for (int ilev = 0; ilev < 2; ++ilev) {
        const int amrlev = crse_amrlev + ilev;
        const Real* dxinv = this->m_geom[amrlev][0].InvCellSize();
        GpuArray<RT,AMREX_SPACEDIM> fac{AMREX_D_DECL(m_b_scalar*RT(dxinv[0]),
                                                     m_b_scalar*RT(dxinv[1]),
                                                     m_b_scalar*RT(dxinv[2]))};
#if (AMREX_SPACEDIM != 3)
        const RT dx = RT(this->m_geom[amrlev][0].CellSize(0));
        const RT probxlo = RT(this->m_geom[amrlev][0].ProbLo(0));
#endif
        auto const& sol = (ilev == 0) ? crse_sol.const_arrays() : fine_sol.const_arrays();
        // Same kernels as FFlux, called on one face of component n. The flux is zero in the
        // hidden direction.
        auto f = [=] AMREX_GPU_DEVICE (int b, int dir, int i, int j, int k, int n)
        {
            RT r = 0;
            Array4<RT> fa(&r, Dim3{.x=i, .y=j, .z=k},
                          Dim3{.x=i+1, .y=j+1, .z=k+1}, 1);
            const IntVect iv(AMREX_D_DECL(i,j,k));
            const Box bx(iv, iv);
            Array4<RT const> s(sol[b], n, 1);
            if (dir == hidden_dir) { return r; }
#if (AMREX_SPACEDIM == 3)
            if (dir == 0) {
                mlalap_flux_x(bx, fa, s, fac[0], 1);
            } else if (dir == 1) {
                mlalap_flux_y(bx, fa, s, fac[1], 1);
            } else {
                mlalap_flux_z(bx, fa, s, fac[2], 1);
            }
#else
            if (has_metric_term) {
                AMREX_D_TERM(if (dir == 0) { mlalap_flux_x_m(bx, fa, s, fac[0], dx, probxlo, 1); },
                             else { mlalap_flux_y_m(bx, fa, s, fac[1], dx, probxlo, 1); },)
            } else {
                AMREX_D_TERM(if (dir == 0) { mlalap_flux_x(bx, fa, s, fac[0], 1); },
                             else { mlalap_flux_y(bx, fa, s, fac[1], 1); },)
            }
#endif
            return r;
        };
        const Real* dx_lev = this->m_geom[amrlev][0].CellSize();
        if (ilev == 0) {
            fluxreg.CrseAdd(f, dx_lev, Real(1.0), 0, ncomp);
        } else {
            fluxreg.FineAdd(f, dx_lev, Real(1.0), 0, ncomp);
        }
    }
}

extern template class MLALaplacianT<MultiFab>;
#ifdef AMREX_MLMG_HAS_FLOAT
extern template class MLALaplacianT<fMultiFab>;
#endif

using MLALaplacian = MLALaplacianT<MultiFab>;

}

#endif
