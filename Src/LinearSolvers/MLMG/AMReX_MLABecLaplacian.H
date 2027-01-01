#ifndef AMREX_ML_ABECLAPLACIAN_H_
#define AMREX_ML_ABECLAPLACIAN_H_
#include <AMReX_Config.H>

#include <AMReX_MLCellABecLap.H>
#include <AMReX_MLABecLap_K.H>

#include <algorithm>
#include <limits>

namespace amrex {

/**
 * \file AMReX_MLABecLaplacian.H
 *
 * Cell-centered multi-level operator for ``alpha a - beta div(b grad phi)``,
 * templated on the MultiFab-like container in use.
 */

/// \ingroup amrex_solver_mlmg
/// (alpha * a - beta * (del dot b grad)) phi
template <typename MF>
class MLABecLaplacianT
    : public MLCellABecLapT<MF>
{
public:

    using FAB = typename MF::fab_type;
    using RT  = typename MF::value_type;

    using BCType = LinOpBCType;
    using BCMode    = typename MLLinOpT<MF>::BCMode;
    using StateMode = typename MLLinOpT<MF>::StateMode;
    using Location  = typename MLLinOpT<MF>::Location;

    //! Construct an empty operator; call define() before solving.
    MLABecLaplacianT () = default;
    //! Convenience constructor for cell-based solves without overset regions.
    MLABecLaplacianT (const Vector<Geometry>& a_geom,
                      const Vector<BoxArray>& a_grids,
                      const Vector<DistributionMapping>& a_dmap,
                      const LPInfo& a_info = LPInfo(),
                      const Vector<FabFactory<FAB> const*>& a_factory = {},
                      int a_ncomp = 1);

    //! Convenience constructor that includes overset-mask handling (1 = unknown, 0 = known).
    MLABecLaplacianT (const Vector<Geometry>& a_geom,
                      const Vector<BoxArray>& a_grids,
                      const Vector<DistributionMapping>& a_dmap,
                      const Vector<iMultiFab const*>& a_overset_mask, // 1: unknown, 0: known
                      const LPInfo& a_info = LPInfo(),
                      const Vector<FabFactory<FAB> const*>& a_factory = {},
                      int a_ncomp = 1);

    ~MLABecLaplacianT () override;

    MLABecLaplacianT (const MLABecLaplacianT<MF>&) = delete;
    MLABecLaplacianT (MLABecLaplacianT<MF>&&) = delete;
    MLABecLaplacianT<MF>& operator= (const MLABecLaplacianT<MF>&) = delete;
    MLABecLaplacianT<MF>& operator= (MLABecLaplacianT<MF>&&) = delete;

    /**
     * \brief Define coefficients/layouts for a standard cell-centered solve.
     *
     * \param a_geom    Per-level geometries.
     * \param a_grids   Per-level grids.
     * \param a_dmap    Distribution mappings.
     * \param a_info    Optional LPInfo overrides.
     * \param a_factory Optional FAB factories.
     * \param a_ncomp   Number of components handled by the operator.
     */
    void define (const Vector<Geometry>& a_geom,
                 const Vector<BoxArray>& a_grids,
                 const Vector<DistributionMapping>& a_dmap,
                 const LPInfo& a_info = LPInfo(),
                 const Vector<FabFactory<FAB> const*>& a_factory = {},
                 int a_ncomp = 1);

    /**
     * \brief Define coefficients/layouts plus overset-mask information.
     *
     * \param a_geom        Per-level geometries.
     * \param a_grids       Per-level grids.
     * \param a_dmap        Distribution mappings.
     * \param a_overset_mask Overset masks (1 unknown, 0 known).
     * \param a_info        Optional LPInfo overrides.
     * \param a_factory     Optional FAB factories.
     * \param a_ncomp       Number of components handled.
     */
    void define (const Vector<Geometry>& a_geom,
                 const Vector<BoxArray>& a_grids,
                 const Vector<DistributionMapping>& a_dmap,
                 const Vector<iMultiFab const*>& a_overset_mask,
                 const LPInfo& a_info = LPInfo(),
                 const Vector<FabFactory<FAB> const*>& a_factory = {},
                 int a_ncomp = 1);

    /**
     * Set scalar constants A and B in the equation:
     * `(A \alpha - B \nabla \cdot \beta \nabla ) \phi = f`
     * for the Multi-Level AB Laplacian Solver.
     */
    template <typename T1, typename T2>
    requires (std::is_convertible_v<T1, typename MF::value_type> && std::is_convertible_v<T2, typename MF::value_type>)
    void setScalars (T1 a, T2 b) noexcept;

    /**
     * Sets alpha as a scalar field to values from a single component
     * multifab.
     *
     * \param [in] amrlev The level of the multifab for the solver, with
     *                    \p amrlev = 0 always being the lowest level in the
     *                    AMR hierarchy represented in the solve.
     * \param [in] alpha  Multifab of alpha values.
     */
    template <FabArrayType AMF>
    requires (std::is_convertible_v<typename AMF::value_type, typename MF::value_type>)
    void setACoeffs (int amrlev, const AMF& alpha);

    /**
     * Sets alpha as a single scalar constant value across
     * the multifab.
     *
     * \param [in] amrlev The level of the multifab for the solver, with
     *                    \p amrlev = 0 always being the lowest level in the
     *                    AMR hierarchy represented in the solve.
     * \param [in] alpha  Single scalar value to populate across multifab.
     */
    template <typename T>
    requires (std::is_convertible_v<T, typename MF::value_type>)
    void setACoeffs (int amrlev, T alpha);

    /**
     * Sets beta as a scalar field to be the values defined
     * in the supplied multifabs (one for each space dimension).
     *
     * \param [in] amrlev The level of the multifab for the solver, with
     *                    \p amrlev = 0 always being the lowest level in the
     *                    AMR hierarchy represented in the solve.
     * \param [in] beta   Array of Multifabs of beta values.
     */
    template <FabArrayType AMF>
    requires (std::is_convertible_v<typename AMF::value_type, typename MF::value_type>)
    void setBCoeffs (int amrlev, const Array<AMF const*,AMREX_SPACEDIM>& beta);

    /**
     * Sets beta as a single scalar constant value across
     * the multifabs (one for each dimension).
     *
     * \param [in] amrlev The level of the multifab for the solver, with
     *                    \p amrlev = 0 always being the lowest level in the
     *                    AMR hierarchy represented in the solve.
     * \param [in] beta   Single scalar value to populate across multifabs.
     */
    template <typename T>
    requires (std::is_convertible_v<T, typename MF::value_type>)
    void setBCoeffs (int amrlev, T beta);

    /**
     * Set each beta component to a single scalar constant value corresponding to the
     * respective component of the supplied vector.
     *
     * \param [in] amrlev The level of the multifab for the solver, with
     *                    \p amrlev = 0 always being the lowest level in the
     *                    AMR hierarchy represented in the solve.
     * \param [in] beta   Vector of scalar constant values.
     */
    template <typename T>
    requires (std::is_convertible_v<T, typename MF::value_type>)
    void setBCoeffs (int amrlev, Vector<T> const& beta);

    [[nodiscard]] int getNComp () const override { return m_ncomp; }

    //! True if coefficients need to be averaged down before the next apply().
    [[nodiscard]] bool needsUpdate () const override {
        return (m_needs_update || MLCellABecLapT<MF>::needsUpdate());
    }
    //! Average coefficients and enforce boundary-provided adjustments when needed.
    void update () override;

    //! Finalize singular flags and metric/Robin adjustments prior to calling MLMG.
    void prepareForSolve () override;

    [[nodiscard]] bool supportsMixedPrecision () const override {
        return typeid(*this) == typeid(MLABecLaplacianT<MF>);
    }
    [[nodiscard]] bool supportsNoGpuSync () const override {
        return typeid(*this) == typeid(MLABecLaplacianT<MF>);
    }
    //! Query whether AMR level \p amrlev is singular (null space present).
    [[nodiscard]] bool isSingular (int amrlev) const override { return m_is_singular[amrlev]; }
    //! Convenience helper for the coarsest level singularity flag.
    [[nodiscard]] bool isBottomSingular () const override { return m_is_singular[0]; }
    /**
     * \brief Apply the operator on (\p amrlev,\p mglev),
     * storing L(\p in) in \p out.
     */
    void Fapply (int amrlev, int mglev, MF& out, const MF& in) const override;
    //! Compute `resid = b - A(in)` in one pass.
    void applyResidual (int amrlev, int mglev, MF& resid, MF& in, const MF& b,
                        BCMode bc_mode, StateMode s_mode,
                        const MLMGBndryT<MF>* bndry=nullptr) const override;
    /**
     * \brief Perform one smoothing pass on (\p amrlev,\p mglev) updating
     * \p sol against \p rhs.  \p redblack selects the red (0) or black (1)
     * half of the grid.
     */
    void Fsmooth (int amrlev, int mglev, MF& sol, const MF& rhs, int redblack) const override;
    /**
     * \brief Compute fluxes on AMR level \p amrlev for the tilebox
     * described by \p mfi using \p sol, writing to \p flux and honoring
     * \p face_only.
     */
    void FFlux (int amrlev, const MFIter& mfi,
                const Array<FAB*,AMREX_SPACEDIM>& flux,
                const FAB& sol, Location /* loc */,
                int face_only=0) const override;

    //! Add the coarse/fine boundary fluxes to the flux register in one pass per level.
    void FFluxReg (int crse_amrlev, const MF& crse_sol, const MF& fine_sol) const override;

    //! Divide \p mf by the diagonal of the operator (used by CG-family bottom solvers).
    void normalize (int amrlev, int mglev, MF& mf) const override;

    //! Scalar alpha applied to the a-coefficient term.
    [[nodiscard]] RT getAScalar () const final { return m_a_scalar; }
    //! Scalar beta applied to the b-coefficient term.
    [[nodiscard]] RT getBScalar () const final { return m_b_scalar; }
    //! Access the stored `a` coefficient on AMR level \p amrlev and MG level \p mglev.
    [[nodiscard]] MF const* getACoeffs (int amrlev, int mglev) const final
        { return &(m_a_coeffs[amrlev][mglev]); }
    //! Access the stored `b` coefficients on AMR level \p amrlev and MG level \p mglev.
    [[nodiscard]] Array<MF const*,AMREX_SPACEDIM> getBCoeffs (int amrlev, int mglev) const final
        { return amrex::GetArrOfConstPtrs(m_b_coeffs[amrlev][mglev]); }

    //! Build the NSolve counterpart of this operator.
    [[nodiscard]] std::unique_ptr<MLLinOpT<MF>> makeNLinOp (int /*grid_size*/) const final;

    //! Whether this operator supports NSolve.
    [[nodiscard]] bool supportNSolve () const override;

    //! Copy an NSolve solution from \p src to \p dst.
    void copyNSolveSolution (MF& dst, MF const& src) const final;

    //! Average coefficients down within AMR level \p amrlev (fine-to-coarse multigrid) updating \p a and \p b.
    void averageDownCoeffsSameAmrLevel (int amrlev, Vector<MF>& a,
                                        Vector<Array<MF,AMREX_SPACEDIM> >& b);
    //! Average `a` and `b` coefficients down across all AMR and MG levels.
    void averageDownCoeffs ();
    //! Average coefficients from fine AMR level \p flev to coarse AMR level \p flev-1.
    void averageDownCoeffsToCoarseAmrLevel (int flev);

    //! Apply metric factors to the stored coefficients when solving in mapped space.
    void applyMetricTermsCoeffs ();

    //! Modify coefficients to honor Robin BC terms introduced at level boundaries.
    void applyRobinBCTermsCoeffs ();

    /**
     * \brief Helper that computes face fluxes for a single tilebox.
     *
     * \param box       Tilebox region whose faces receive fluxes.
     * \param dxinv     Metric factors (1/dx per dimension).
     * \param bscalar   Scalar multiplier applied to each `b` coefficient.
     * \param bcoef     Face-centered `b` coefficients per direction.
     * \param flux      Output flux arrays per direction.
     * \param sol       Cell-centered solution supplying gradients.
     * \param face_only Non-zero to fill faces only (skip centroids).
     * \param ncomp     Number of components to process.
     * \param hidden_direction Hidden direction (LPInfo::setHiddenDirection), whose
     *                  flux is set to zero, or -1.
     */
    static void FFlux (Box const& box, Real const* dxinv, RT bscalar,
                       Array<FAB const*, AMREX_SPACEDIM> const& bcoef,
                       Array<FAB*,AMREX_SPACEDIM> const& flux,
                       FAB const& sol, int face_only, int ncomp,
                       int hidden_direction = -1);

    RT m_a_scalar = std::numeric_limits<RT>::quiet_NaN();
    RT m_b_scalar = std::numeric_limits<RT>::quiet_NaN();
    Vector<Vector<MF> > m_a_coeffs;
    Vector<Vector<Array<MF,AMREX_SPACEDIM> > > m_b_coeffs;

    bool m_scalars_set = false;
    bool m_acoef_set = false;

protected:

    Vector<int> m_is_singular;

    // Robin BC modifies alpha, which has only one component.
    [[nodiscard]] bool supportRobinBC () const noexcept override { return getNComp() == 1; }

private:

    bool m_needs_update = true;

    int m_ncomp = 1;

    Vector<int> m_a_metric_applied;
    Vector<int> m_b_metric_applied;

    void define_ab_coeffs ();

    void update_singular_flags ();

    //! Mixed precision: give the single precision copy scalars scaled so
    //! that its diagonal is O(1).  \p a_scalar is the user's, before the
    //! Robin BC terms reset it.
    void setSPScale (RT a_scalar);
};

template <typename MF>
MLABecLaplacianT<MF>::MLABecLaplacianT (const Vector<Geometry>& a_geom,
                                        const Vector<BoxArray>& a_grids,
                                        const Vector<DistributionMapping>& a_dmap,
                                        const LPInfo& a_info,
                                        const Vector<FabFactory<FAB> const*>& a_factory,
                                        int a_ncomp)
{
    define(a_geom, a_grids, a_dmap, a_info, a_factory, a_ncomp);
}

template <typename MF>
MLABecLaplacianT<MF>::MLABecLaplacianT (const Vector<Geometry>& a_geom,
                                        const Vector<BoxArray>& a_grids,
                                        const Vector<DistributionMapping>& a_dmap,
                                        const Vector<iMultiFab const*>& a_overset_mask,
                                        const LPInfo& a_info,
                                        const Vector<FabFactory<FAB> const*>& a_factory,
                                        int a_ncomp)
{
    define(a_geom, a_grids, a_dmap, a_overset_mask, a_info, a_factory, a_ncomp);
}

template <typename MF> MLABecLaplacianT<MF>::~MLABecLaplacianT () = default;

template <typename MF>
void
MLABecLaplacianT<MF>::define (const Vector<Geometry>& a_geom,
                              const Vector<BoxArray>& a_grids,
                              const Vector<DistributionMapping>& a_dmap,
                              const LPInfo& a_info,
                              const Vector<FabFactory<FAB> const*>& a_factory,
                              int a_ncomp)
{
    BL_PROFILE("MLABecLaplacian::define()");
    this->m_ncomp = a_ncomp;
    MLCellABecLapT<MF>::define(a_geom, a_grids, a_dmap, this->dpInfo(a_info), a_factory);
    define_ab_coeffs();
    if (typeid(*this) == typeid(MLABecLaplacianT<MF>)) { // a derived operator builds its own copy
        this->makeSPLinOp(a_info, [&] (auto const& sp_info) {
            return std::make_unique<MLABecLaplacianT<fMultiFab>>
                (this->spGeom(a_geom), a_grids, a_dmap, sp_info, Vector<FabFactory<BaseFab<float>> const*>{}, a_ncomp);
        });
    }
}

template <typename MF>
void
MLABecLaplacianT<MF>::define (const Vector<Geometry>& a_geom,
                              const Vector<BoxArray>& a_grids,
                              const Vector<DistributionMapping>& a_dmap,
                              const Vector<iMultiFab const*>& a_overset_mask,
                              const LPInfo& a_info,
                              const Vector<FabFactory<FAB> const*>& a_factory,
                              int a_ncomp)
{
    BL_PROFILE("MLABecLaplacian::define(overset)");
    this->m_ncomp = a_ncomp;
    MLCellABecLapT<MF>::define(a_geom, a_grids, a_dmap, a_overset_mask, this->dpInfo(a_info), a_factory);
    define_ab_coeffs();
    if (typeid(*this) == typeid(MLABecLaplacianT<MF>)) { // a derived operator builds its own copy
        this->makeSPLinOp(a_info, [&] (auto const& sp_info) {
            return std::make_unique<MLABecLaplacianT<fMultiFab>>
                (this->spGeom(a_geom), a_grids, a_dmap, this->topOversetMasks(), sp_info,
                 Vector<FabFactory<BaseFab<float>> const*>{}, a_ncomp);
        });
    }
}

template <typename MF>
void
MLABecLaplacianT<MF>::define_ab_coeffs ()
{
    m_a_coeffs.resize(this->m_num_amr_levels);
    m_b_coeffs.resize(this->m_num_amr_levels);
    m_a_metric_applied.assign(this->m_num_amr_levels, 0);
    m_b_metric_applied.assign(this->m_num_amr_levels, 0);
    for (int amrlev = 0; amrlev < this->m_num_amr_levels; ++amrlev)
    {
        m_a_coeffs[amrlev].resize(this->m_num_mg_levels[amrlev]);
        m_b_coeffs[amrlev].resize(this->m_num_mg_levels[amrlev]);
        for (int mglev = 0; mglev < this->m_num_mg_levels[amrlev]; ++mglev)
        {
            m_a_coeffs[amrlev][mglev].define
                (this->m_grids[amrlev][mglev], this->m_dmap[amrlev][mglev],
                 1, 0, MFInfo(), *(this->m_factory[amrlev][mglev]));
            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim)
            {
                const BoxArray& ba = amrex::convert(this->m_grids[amrlev][mglev],
                                                    IntVect::TheDimensionVector(idim));
                m_b_coeffs[amrlev][mglev][idim].define
                    (ba, this->m_dmap[amrlev][mglev], m_ncomp, 0, MFInfo(),
                     *(this->m_factory[amrlev][mglev]));
            }
        }
    }
}

template <typename MF>
template <typename T1, typename T2>
requires (std::is_convertible_v<T1, typename MF::value_type> && std::is_convertible_v<T2, typename MF::value_type>)
void
MLABecLaplacianT<MF>::setScalars (T1 a, T2 b) noexcept
{
    m_a_scalar = RT(a);
    m_b_scalar = RT(b);
    if (m_a_scalar == RT(0.0)) {
        for (int amrlev = 0; amrlev < this->m_num_amr_levels; ++amrlev) {
            m_a_coeffs[amrlev][0].setVal(RT(0.0));
        }
        m_acoef_set = true;
    }
    m_needs_update = true;
    m_scalars_set = true;
    // The single precision copy gets the scalars, scaled, in setSPScale.
}

template <typename MF>
template <FabArrayType AMF>
requires (std::is_convertible_v<typename AMF::value_type, typename MF::value_type>)
void
MLABecLaplacianT<MF>::setACoeffs (int amrlev, const AMF& alpha)
{
    [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};
    AMREX_ASSERT_WITH_MESSAGE(alpha.nComp() == 1,
                              "MLABecLaplacian::setACoeffs: alpha is supposed to be single component.");
    m_a_coeffs[amrlev][0].LocalCopy(alpha, 0, 0, 1, IntVect(0));
    m_a_metric_applied[amrlev] = 0;
    m_needs_update = true;
    m_acoef_set = true;
    this->template spForward<MLABecLaplacianT>([&] (auto* sp) { sp->setACoeffs(amrlev, alpha); });
}

template <typename MF>
template <typename T>
requires (std::is_convertible_v<T, typename MF::value_type>)
void
MLABecLaplacianT<MF>::setACoeffs (int amrlev, T alpha)
{
    [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};
    m_a_coeffs[amrlev][0].setVal(RT(alpha));
    m_a_metric_applied[amrlev] = 0;
    m_needs_update = true;
    m_acoef_set = true;
    this->template spForward<MLABecLaplacianT>([&] (auto* sp) { sp->setACoeffs(amrlev, alpha); });
}


template <typename MF>
template <FabArrayType AMF>
requires (std::is_convertible_v<typename AMF::value_type, typename MF::value_type>)
void
MLABecLaplacianT<MF>::setBCoeffs (int amrlev,
                                  const Array<AMF const*,AMREX_SPACEDIM>& beta)
{
    [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};
    const int ncomp = this->getNComp();
    AMREX_ASSERT(beta[0]->nComp() == 1 || beta[0]->nComp() == ncomp);
    if (beta[0]->nComp() == ncomp) {
        for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
            for (int icomp = 0; icomp < ncomp; ++icomp) {
                m_b_coeffs[amrlev][0][idim].LocalCopy(*beta[idim], icomp, icomp, 1, IntVect(0));
            }
        }
    } else {
        for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
            for (int icomp = 0; icomp < ncomp; ++icomp) {
                m_b_coeffs[amrlev][0][idim].LocalCopy(*beta[idim], 0, icomp, 1, IntVect(0));
            }
        }
    }
    m_b_metric_applied[amrlev] = 0;
    m_needs_update = true;
    this->template spForward<MLABecLaplacianT>([&] (auto* sp) { sp->setBCoeffs(amrlev, beta); });
}

template <typename MF>
template <typename T>
requires (std::is_convertible_v<T, typename MF::value_type>)
void
MLABecLaplacianT<MF>::setBCoeffs (int amrlev, T beta)
{
    [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
        m_b_coeffs[amrlev][0][idim].setVal(RT(beta));
    }
    m_b_metric_applied[amrlev] = 0;
    m_needs_update = true;
    this->template spForward<MLABecLaplacianT>([&] (auto* sp) { sp->setBCoeffs(amrlev, beta); });
}

template <typename MF>
template <typename T>
requires (std::is_convertible_v<T, typename MF::value_type>)
void
MLABecLaplacianT<MF>::setBCoeffs (int amrlev, Vector<T> const& beta)
{
    [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};
    const int ncomp = this->getNComp();
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
        for (int icomp = 0; icomp < ncomp; ++icomp) {
            m_b_coeffs[amrlev][0][idim].setVal(RT(beta[icomp]), icomp, 1, 0);
        }
    }
    m_b_metric_applied[amrlev] = 0;
    m_needs_update = true;
    this->template spForward<MLABecLaplacianT>([&] (auto* sp) { sp->setBCoeffs(amrlev, beta); });
}

template <typename MF>
void
MLABecLaplacianT<MF>::update ()
{
    if (MLCellABecLapT<MF>::needsUpdate()) {
        MLCellABecLapT<MF>::update();
    }

    RT const a_scalar = m_a_scalar;

#if (AMREX_SPACEDIM != 3)
    applyMetricTermsCoeffs();
#endif

    applyRobinBCTermsCoeffs();

    averageDownCoeffs();

    update_singular_flags();

    setSPScale(a_scalar);

    m_needs_update = false;
}

template <typename MF>
void
MLABecLaplacianT<MF>::prepareForSolve ()
{
    BL_PROFILE("MLABecLaplacian::prepareForSolve()");

    MLCellABecLapT<MF>::prepareForSolve();

    RT const a_scalar = m_a_scalar;

#if (AMREX_SPACEDIM != 3)
    applyMetricTermsCoeffs();
#endif

    applyRobinBCTermsCoeffs();

    averageDownCoeffs();

    update_singular_flags();

    setSPScale(a_scalar);

    m_needs_update = false;
}

template <typename MF>
void
MLABecLaplacianT<MF>::setSPScale (RT a_scalar)
{
    this->template spForward<MLABecLaplacianT>([&] (auto* sp) {
        // Estimate of the max diagonal of each component on the AMR levels,
        // one reduction
        Vector<RT> diag(m_ncomp, RT(0.0));
        for (int alev = 0; alev < this->m_num_amr_levels; ++alev) {
            RT const da = std::abs(m_a_scalar) * m_a_coeffs[alev][0].norminf(0, 1, IntVect(0), true);
            for (int n = 0; n < m_ncomp; ++n) {
                RT d = da;
                for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                    if (idim == this->info.hidden_direction) { continue; }
                    RT const dxinv = RT(1.0) / this->m_geom[alev][0].CellSize(idim);
                    d += std::abs(m_b_scalar) * m_b_coeffs[alev][0][idim].norminf(n, 1, IntVect(0), true)
                        * RT(2.0)*dxinv*dxinv;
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
        sp->setScalars(sigma * a_scalar, sigma * lambda*lambda * m_b_scalar);
    });
}

template <typename MF>
void
MLABecLaplacianT<MF>::applyMetricTermsCoeffs ()
{
#if (AMREX_SPACEDIM != 3)
    for (int alev = 0; alev < this->m_num_amr_levels; ++alev)
    {
        const int mglev = 0;
        if (!m_a_metric_applied[alev]) {
            this->applyMetricTerm(alev, mglev, m_a_coeffs[alev][mglev]);
            m_a_metric_applied[alev] = 1;
        }
        if (!m_b_metric_applied[alev]) {
            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim)
            {
                this->applyMetricTerm(alev, mglev, m_b_coeffs[alev][mglev][idim]);
            }
            m_b_metric_applied[alev] = 1;
        }
    }
#endif
}

//
// Suppose we are solving `alpha u - del (beta grad u) = rhs` (Scalar
// coefficients can be easily added back in the end) and there is Robin BC
// `a u + b du/dn = f` at the upper end of the x-direction.  The 1D
// discretization at the last cell i is
//
//    alpha u_i + (beta_{i-1/2} (du/dx)_{i-1/2} - beta_{i+1/2} (du/dx)_{i+1/2}) / h = rhs_i
//
// where h is the cell size.  At `i+1/2` (i.e., the boundary), we have
//
//    a (u_i + u_{i+1})/2 + b (u_{i+1}-u_i)/h = f,
//
// according to the Robin BC.  This gives
//
//    u_{i+1} = A + B u_i,
//
// where `A = f/(b/h + a/2)` and `B = (b/h - a/2) / (b/h + a/2).  We then
// use `u_i` and `u_{i+1}` to compute `(du/dx)_{i+1/2}`.  The discretization
// at cell i then becomes
//
//    \tilde{alpha}_i u_i + (beta_{i-1/2} (du/dx)_{i-1/2} - 0) / h = \tilde{rhs}_i
//
// This is equivalent to having homogeneous Neumann BC with modified alpha and rhs.
//
//    \tilde{alpha}_i = alpha_i + (1-B) beta_{i+1/2} / h^2
//    \tilde{rhs}_i = rhs_i + A beta_{i+1/2} / h^2
//
/// \cond DOXYGEN_IGNORE
namespace detail {
template <typename LP>
void applyRobinBCTermsCoeffs (LP& linop)
{
    using RT = typename LP::RT;

    const int ncomp = linop.getNComp();
    bool reset_alpha = false;
    if (linop.m_a_scalar == RT(0.0)) {
        linop.m_a_scalar = RT(1.0);
        reset_alpha = true;
    }
    const RT bovera = linop.m_b_scalar/linop.m_a_scalar;

    if (!reset_alpha) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(linop.m_scalars_set && linop.m_acoef_set,
                                         "To reuse solver With Robin BC, one must re-call setScalars (and setACoeffs if the scalar is not zero)");
    }

    linop.m_scalars_set = false;
    linop.m_acoef_set = false;

    for (int amrlev = 0; amrlev < linop.NAMRLevels(); ++amrlev) {
        const int mglev = 0;
        const Box& domain = linop.Geom(amrlev,mglev).Domain();
        const RT dxi = static_cast<RT>(linop.Geom(amrlev,mglev).InvCellSize(0));
        const RT dyi = static_cast<RT>((AMREX_SPACEDIM >= 2) ? linop.Geom(amrlev,mglev).InvCellSize(1) : Real(1.0));
        const RT dzi = static_cast<RT>((AMREX_SPACEDIM == 3) ? linop.Geom(amrlev,mglev).InvCellSize(2) : Real(1.0));

        if (reset_alpha) {
            linop.m_a_coeffs[amrlev][mglev].setVal(RT(0.0));
        }

        MFItInfo mfi_info;
        if (Gpu::notInLaunchRegion()) { mfi_info.SetDynamic(true); }

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(linop.m_a_coeffs[amrlev][mglev], mfi_info); mfi.isValid(); ++mfi)
        {
            const Box& vbx = mfi.validbox();
            auto const& afab = linop.m_a_coeffs[amrlev][mglev].array(mfi);
            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                auto const& bfab = linop.m_b_coeffs[amrlev][mglev][idim].const_array(mfi);
                const Box& blo = amrex::adjCellLo(vbx,idim);
                const Box& bhi = amrex::adjCellHi(vbx,idim);
                bool outside_domain_lo = !(domain.contains(blo));
                bool outside_domain_hi = !(domain.contains(bhi));
                if ((!outside_domain_lo) && (!outside_domain_hi)) { continue; }
                for (int icomp = 0; icomp < ncomp; ++icomp) {
                    auto const& rbc = (*(linop.m_robin_bcval[amrlev]))[mfi].const_array(icomp*3);
                    if (linop.m_lobc_orig[icomp][idim] == LinOpBCType::Robin && outside_domain_lo)
                    {
                        if (idim == 0) {
                            RT fac = bovera*dxi*dxi;
                            AMREX_HOST_DEVICE_FOR_3D(blo, i, j, k,
                            {
                                RT B = (rbc(i,j,k,1)*dxi - rbc(i,j,k,0)*RT(0.5))
                                  /    (rbc(i,j,k,1)*dxi + rbc(i,j,k,0)*RT(0.5));
                                afab(i+1,j,k,icomp) += fac*bfab(i+1,j,k,icomp)*(RT(1.0)-B);
                            });
                        } else if (idim == 1) {
                            RT fac = bovera*dyi*dyi;
                            AMREX_HOST_DEVICE_FOR_3D(blo, i, j, k,
                            {
                                RT B = (rbc(i,j,k,1)*dyi - rbc(i,j,k,0)*RT(0.5))
                                  /    (rbc(i,j,k,1)*dyi + rbc(i,j,k,0)*RT(0.5));
                                afab(i,j+1,k,icomp) += fac*bfab(i,j+1,k,icomp)*(RT(1.0)-B);
                            });
                        } else {
                            RT fac = bovera*dzi*dzi;
                            AMREX_HOST_DEVICE_FOR_3D(blo, i, j, k,
                            {
                                RT B = (rbc(i,j,k,1)*dzi - rbc(i,j,k,0)*RT(0.5))
                                  /    (rbc(i,j,k,1)*dzi + rbc(i,j,k,0)*RT(0.5));
                                afab(i,j,k+1,icomp) += fac*bfab(i,j,k+1,icomp)*(RT(1.0)-B);
                            });
                        }
                    }
                    if (linop.m_hibc_orig[icomp][idim] == LinOpBCType::Robin && outside_domain_hi)
                    {
                        if (idim == 0) {
                            RT fac = bovera*dxi*dxi;
                            AMREX_HOST_DEVICE_FOR_3D(bhi, i, j, k,
                            {
                                RT B = (rbc(i,j,k,1)*dxi - rbc(i,j,k,0)*RT(0.5))
                                  /    (rbc(i,j,k,1)*dxi + rbc(i,j,k,0)*RT(0.5));
                                afab(i-1,j,k,icomp) += fac*bfab(i,j,k,icomp)*(RT(1.0)-B);
                            });
                        } else if (idim == 1) {
                            RT fac = bovera*dyi*dyi;
                            AMREX_HOST_DEVICE_FOR_3D(bhi, i, j, k,
                            {
                                RT B = (rbc(i,j,k,1)*dyi - rbc(i,j,k,0)*RT(0.5))
                                  /    (rbc(i,j,k,1)*dyi + rbc(i,j,k,0)*RT(0.5));
                                afab(i,j-1,k,icomp) += fac*bfab(i,j,k,icomp)*(RT(1.0)-B);
                            });
                        } else {
                            RT fac = bovera*dzi*dzi;
                            AMREX_HOST_DEVICE_FOR_3D(bhi, i, j, k,
                            {
                                RT B = (rbc(i,j,k,1)*dzi - rbc(i,j,k,0)*RT(0.5))
                                  /    (rbc(i,j,k,1)*dzi + rbc(i,j,k,0)*RT(0.5));
                                afab(i,j,k-1,icomp) += fac*bfab(i,j,k,icomp)*(RT(1.0)-B);
                            });
                        }
                    }
                }
            }
        }
    }
}
} // namespace detail
/// \endcond

template <typename MF>
void
MLABecLaplacianT<MF>::applyRobinBCTermsCoeffs ()
{
    if (this->hasRobinBC()) {
        detail::applyRobinBCTermsCoeffs(*this);
    }
}

template <typename MF>
void
MLABecLaplacianT<MF>::averageDownCoeffs ()
{
    BL_PROFILE("MLABecLaplacian::averageDownCoeffs()");

    for (int amrlev = this->m_num_amr_levels-1; amrlev > 0; --amrlev)
    {
        auto& fine_a_coeffs = m_a_coeffs[amrlev];
        auto& fine_b_coeffs = m_b_coeffs[amrlev];

        averageDownCoeffsSameAmrLevel(amrlev, fine_a_coeffs, fine_b_coeffs);
        averageDownCoeffsToCoarseAmrLevel(amrlev);
    }

    averageDownCoeffsSameAmrLevel(0, m_a_coeffs[0], m_b_coeffs[0]);
}

template <typename MF>
void
MLABecLaplacianT<MF>::averageDownCoeffsSameAmrLevel (int amrlev, Vector<MF>& a,
                                                     Vector<Array<MF,AMREX_SPACEDIM> >& b)
{
    int nmglevs = a.size();
    for (int mglev = 1; mglev < nmglevs; ++mglev)
    {
        IntVect ratio = (amrlev > 0) ? IntVect(this->mg_coarsen_ratio) : this->mg_coarsen_ratio_vec[mglev-1];
        if (this->hasHiddenDimension()) { ratio[this->hiddenDirection()] = 1; }

        if (m_a_scalar == 0.0)
        {
            a[mglev].setVal(RT(0.0));
        }
        else
        {
            amrex::average_down(a[mglev-1], a[mglev], 0, 1, ratio);
        }

        Vector<const MF*> fine {AMREX_D_DECL(&(b[mglev-1][0]),
                                             &(b[mglev-1][1]),
                                             &(b[mglev-1][2]))};
        Vector<MF*> crse {AMREX_D_DECL(&(b[mglev][0]),
                                       &(b[mglev][1]),
                                       &(b[mglev][2]))};

        amrex::average_down_faces(fine, crse, ratio, 0);
    }

    for (int mglev = 1; mglev < nmglevs; ++mglev)
    {
        if (this->m_overset_mask[amrlev][mglev]) {
            const RT fac = static_cast<RT>(1 << mglev); // 2**mglev
            const RT osfac = RT(2.0)*fac/(fac+RT(1.0));
            const int ncomp = this->getNComp();
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
            for (MFIter mfi(a[mglev],TilingIfNotGPU()); mfi.isValid(); ++mfi)
            {
                AMREX_D_TERM(Box const& xbx = mfi.nodaltilebox(0);,
                             Box const& ybx = mfi.nodaltilebox(1);,
                             Box const& zbx = mfi.nodaltilebox(2));
                AMREX_D_TERM(auto const& bx = b[mglev][0].array(mfi);,
                             auto const& by = b[mglev][1].array(mfi);,
                             auto const& bz = b[mglev][2].array(mfi));
                auto const& osm = this->m_overset_mask[amrlev][mglev]->const_array(mfi);
#if defined(AMREX_USE_CUDA) && defined(_WIN32)
                AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE
                    (xbx, t_xbx,
                     {
                         overset_rescale_bcoef_x(t_xbx, bx, osm, ncomp, osfac);
                     });
#if (AMREX_SPACEDIM >= 2)
                AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE
                    (ybx, t_ybx,
                     {
                         overset_rescale_bcoef_y(t_ybx, by, osm, ncomp, osfac);
                     });
#endif
#if (AMREX_SPACEDIM == 3)
                AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE
                    (zbx, t_zbx,
                     {
                         overset_rescale_bcoef_z(t_zbx, bz, osm, ncomp, osfac);
                     });
#endif
#else
                AMREX_LAUNCH_HOST_DEVICE_LAMBDA_DIM
                    (xbx, t_xbx,
                     {
                         overset_rescale_bcoef_x(t_xbx, bx, osm, ncomp, osfac);
                     },
                     ybx, t_ybx,
                     {
                         overset_rescale_bcoef_y(t_ybx, by, osm, ncomp, osfac);
                     },
                     zbx, t_zbx,
                     {
                         overset_rescale_bcoef_z(t_zbx, bz, osm, ncomp, osfac);
                     });
#endif
            }
        }
    }
}

template <typename MF>
void
MLABecLaplacianT<MF>::averageDownCoeffsToCoarseAmrLevel (int flev)
{
    auto& fine_a_coeffs = m_a_coeffs[flev  ].back();
    auto& fine_b_coeffs = m_b_coeffs[flev  ].back();
    auto& crse_a_coeffs = m_a_coeffs[flev-1].front();
    auto& crse_b_coeffs = m_b_coeffs[flev-1].front();

    // We coarsen from the back of flev to the front of flev-1.
    // So we use mg_coarsen_ratio (1 in the hidden direction).
    IntVect ratio(this->mg_coarsen_ratio);
    if (this->hasHiddenDimension()) { ratio[this->hiddenDirection()] = 1; }

    if (m_a_scalar != 0.0) {
        amrex::average_down(fine_a_coeffs, crse_a_coeffs, 0, 1, ratio);
    }

    amrex::average_down_faces(amrex::GetArrOfConstPtrs(fine_b_coeffs),
                              amrex::GetArrOfPtrs(crse_b_coeffs),
                              ratio, this->m_geom[flev-1][0]);
}

template <typename MF>
void
MLABecLaplacianT<MF>::update_singular_flags ()
{
    m_is_singular.clear();
    m_is_singular.resize(this->m_num_amr_levels, false);
    auto itlo = std::ranges::find(this->m_lobc[0], BCType::Dirichlet);
    auto ithi = std::ranges::find(this->m_hibc[0], BCType::Dirichlet);
    if (itlo == this->m_lobc[0].end() && ithi == this->m_hibc[0].end())
    {  // No Dirichlet
        for (int alev = 0; alev < this->m_num_amr_levels; ++alev)
        {
            // For now this assumes that overset regions are treated as Dirichlet bc's
            if (this->m_domain_covered[alev] && !this->m_overset_mask[alev][0])
            {
                if (m_a_scalar == Real(0.0))
                {
                    m_is_singular[alev] = true;
                }
                else
                {
                    RT asum = m_a_coeffs[alev].back().sum(0,IntVect(0));
                    RT amax = m_a_coeffs[alev].back().norminf(0,1,IntVect(0));
                    m_is_singular[alev] = (std::abs(asum) <= amax * RT(1.e-12));
                }
            }
        }
    }

    if (!m_is_singular[0] && this->m_needs_coarse_data_for_bc &&
        this->m_coarse_fine_bc_type == LinOpBCType::Neumann)
    {
        AMREX_ASSERT(this->m_overset_mask[0][0] == nullptr);

        bool lev0_a_is_zero = false;
        if (m_a_scalar == Real(0.0)) {
            lev0_a_is_zero = true;
        } else {
            RT asum = m_a_coeffs[0].back().sum(0,IntVect(0));
            RT amax = m_a_coeffs[0].back().norminf(0,1,IntVect(0));
            bool a_is_almost_zero = std::abs(asum) <= amax * RT(1.e-12);
            if (a_is_almost_zero) { lev0_a_is_zero = true; }
        }

        if (lev0_a_is_zero) {
            auto bbox = this->m_grids[0][0].minimalBox();
            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                if (this->m_lobc[0][idim] == LinOpBCType::Dirichlet) {
                    bbox.growLo(idim,1);
                }
                if (this->m_hibc[0][idim] == LinOpBCType::Dirichlet) {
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
MLABecLaplacianT<MF>::Fapply (int amrlev, int mglev, MF& out, const MF& in) const
{
    BL_PROFILE("MLABecLaplacian::Fapply()");

    const MF& acoef = m_a_coeffs[amrlev][mglev];
    AMREX_D_TERM(const MF& bxcoef = m_b_coeffs[amrlev][mglev][0];,
                 const MF& bycoef = m_b_coeffs[amrlev][mglev][1];,
                 const MF& bzcoef = m_b_coeffs[amrlev][mglev][2];);

    const GpuArray<RT,AMREX_SPACEDIM> dxinv
        {AMREX_D_DECL(static_cast<RT>(this->m_geom[amrlev][mglev].InvCellSize(0)),
                      static_cast<RT>(this->m_geom[amrlev][mglev].InvCellSize(1)),
                      static_cast<RT>(this->m_geom[amrlev][mglev].InvCellSize(2)))};

    const RT ascalar = m_a_scalar;
    const RT bscalar = m_b_scalar;

    const int ncomp = this->getNComp();

#if (AMREX_SPACEDIM == 3)
    // With a hidden direction the operator is two-dimensional: phi has no
    // ghost cells in the hidden direction, so the 3D stencil cannot be used.
    AMREX_ASSERT(!this->hasHiddenDimension() || !this->m_overset_mask[amrlev][mglev]);
    const GpuArray<RT,2> dhinv {this->get_d0(dxinv[0], dxinv[1], dxinv[2]),
                                this->get_d1(dxinv[0], dxinv[1], dxinv[2])};
#endif

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && !this->hasHiddenDimension()) {
        const auto& xma = in.const_arrays();
        const auto& yma = out.arrays();
        const auto& ama = acoef.arrays();
        AMREX_D_TERM(const auto& bxma = bxcoef.const_arrays();,
                     const auto& byma = bycoef.const_arrays();,
                     const auto& bzma = bzcoef.const_arrays(););
        if (this->m_overset_mask[amrlev][mglev]) {
            const auto& osmma = this->m_overset_mask[amrlev][mglev]->const_arrays();
            ParallelFor(out, IntVect(0), ncomp,
            [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
            {
                mlabeclap_adotx_os(i,j,k,n, yma[box_no], xma[box_no], ama[box_no],
                                   AMREX_D_DECL(bxma[box_no],byma[box_no],bzma[box_no]),
                                   osmma[box_no], dxinv, ascalar, bscalar);
            });
        } else {
#if (AMREX_SPACEDIM == 3) && (defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP))
            constexpr int BX = 32;
            constexpr int BY = 4;
            constexpr int KZ = 16;
            const int nboxes = out.local_size();
            int min_nx = std::numeric_limits<int>::max(), max_nx = 0;
            int min_ny = std::numeric_limits<int>::max(), max_ny = 0;
            int min_nz = std::numeric_limits<int>::max(), max_nz = 0;
            if (nboxes > 0 && static_cast<Long>(nboxes) * ncomp <= 65535) {
                for (int b = 0; b < nboxes; ++b) {
                    Box const& bx = out.box(out.IndexArray()[b]);
                    min_nx = std::min(min_nx, bx.length(0)); max_nx = std::max(max_nx, bx.length(0));
                    min_ny = std::min(min_ny, bx.length(1)); max_ny = std::max(max_ny, bx.length(1));
                    min_nz = std::min(min_nz, bx.length(2)); max_nz = std::max(max_nz, bx.length(2));
                }
            }
            const int ntx = (max_nx + BX - 1) / BX;
            const int nty = (max_ny + BY - 1) / BY;
            const int ntz = (max_nz + KZ - 1) / KZ;
            if (nboxes > 0 && static_cast<Long>(nboxes) * ncomp <= 65535
                && static_cast<Long>(nty) * ntz <= 65535
                && min_nx >= 32 && min_ny >= 8 && min_nz >= 16
                && max_nx <= 2 * min_nx && max_ny <= 2 * min_ny && max_nz <= 2 * min_nz)
            {
                const dim3 block(BX, BY, 1);
                const dim3 grid(ntx, nty * ntz, nboxes * ncomp);
                const RT dhx = bscalar * dxinv[0] * dxinv[0];
                const RT dhy = bscalar * dxinv[1] * dxinv[1];
                const RT dhz = bscalar * dxinv[2] * dxinv[2];
                const auto& acma = acoef.const_arrays();
                MultiArray4<RT const> dummy_rhs;
                if (ascalar != RT(0.0)) {
                    detail::mlabeclap_adotx_zpencil_kernel<RT, BX, BY, KZ, false, true>
                        <<<grid, block, 0, Gpu::gpuStream()>>>(
                            nboxes, nty, ncomp, yma, xma, dummy_rhs, acma,
                            bxma, byma, bzma, ascalar, dhx, dhy, dhz);
                } else {
                    detail::mlabeclap_adotx_zpencil_kernel<RT, BX, BY, KZ, false, false>
                        <<<grid, block, 0, Gpu::gpuStream()>>>(
                            nboxes, nty, ncomp, yma, xma, dummy_rhs, acma,
                            bxma, byma, bzma, ascalar, dhx, dhy, dhz);
                }
                AMREX_GPU_ERROR_CHECK();
            } else
#endif
            {
                ParallelFor(out, IntVect(0), ncomp,
                [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
                {
                    mlabeclap_adotx(i,j,k,n, yma[box_no], xma[box_no], ama[box_no],
                                    AMREX_D_DECL(bxma[box_no],byma[box_no],bzma[box_no]),
                                    dxinv, ascalar, bscalar);
                });
            }
        }
        Gpu::streamSyncUnlessNoSync();
    } else
#endif
    {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(out, TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.tilebox();
            const auto& xfab = in.array(mfi);
            const auto& yfab = out.array(mfi);
            const auto& afab = acoef.array(mfi);
            AMREX_D_TERM(const auto& bxfab = bxcoef.array(mfi);,
                         const auto& byfab = bycoef.array(mfi);,
                         const auto& bzfab = bzcoef.array(mfi););
#if (AMREX_SPACEDIM == 3)
            if (this->hasHiddenDimension()) {
                Box const& bx2d = this->compactify(bx);
                const auto& xfab2d = this->compactify(xfab);
                const auto& yfab2d = this->compactify(yfab);
                const auto& afab2d = this->compactify(afab);
                const auto& b0fab2d = this->compactify(this->get_d0(bxfab,byfab,bzfab));
                const auto& b1fab2d = this->compactify(this->get_d1(bxfab,byfab,bzfab));
                AMREX_HOST_DEVICE_PARALLEL_FOR_4D(bx2d, ncomp, i, j, k, n,
                {
                    TwoD::mlabeclap_adotx(i,j,k,n, yfab2d, xfab2d, afab2d, b0fab2d, b1fab2d,
                                          dhinv, ascalar, bscalar);
                });
            } else
#endif
            if (this->m_overset_mask[amrlev][mglev]) {
                const auto& osm = this->m_overset_mask[amrlev][mglev]->const_array(mfi);
                AMREX_HOST_DEVICE_PARALLEL_FOR_4D(bx, ncomp, i, j, k, n,
                {
                    mlabeclap_adotx_os(i,j,k,n, yfab, xfab, afab, AMREX_D_DECL(bxfab,byfab,bzfab),
                                       osm, dxinv, ascalar, bscalar);
                });
            } else {
                AMREX_HOST_DEVICE_PARALLEL_FOR_4D(bx, ncomp, i, j, k, n,
                {
                    mlabeclap_adotx(i,j,k,n, yfab, xfab, afab, AMREX_D_DECL(bxfab,byfab,bzfab),
                                    dxinv, ascalar, bscalar);
                });
            }
        }
    }
}

template <typename MF>
void
MLABecLaplacianT<MF>::applyResidual (int amrlev, int mglev, MF& resid, MF& in, const MF& b,
                                     BCMode bc_mode, StateMode s_mode,
                                     const MLMGBndryT<MF>* bndry) const
{
    // A derived operator may have its own apply.
    if (typeid(*this) != typeid(MLABecLaplacianT<MF>) || this->m_overset_mask[amrlev][mglev] ||
        this->hasHiddenDimension())
    {
        MLCellLinOpT<MF>::applyResidual(amrlev, mglev, resid, in, b, bc_mode, s_mode, bndry);
        return;
    }

    BL_PROFILE("MLABecLaplacian::applyResidual()");

    this->applyBC(amrlev, mglev, in, bc_mode, s_mode, bndry);

    const MF& acoef = m_a_coeffs[amrlev][mglev];
    AMREX_D_TERM(const MF& bxcoef = m_b_coeffs[amrlev][mglev][0];,
                 const MF& bycoef = m_b_coeffs[amrlev][mglev][1];,
                 const MF& bzcoef = m_b_coeffs[amrlev][mglev][2];);

    const GpuArray<RT,AMREX_SPACEDIM> dxinv
        {AMREX_D_DECL(static_cast<RT>(this->m_geom[amrlev][mglev].InvCellSize(0)),
                      static_cast<RT>(this->m_geom[amrlev][mglev].InvCellSize(1)),
                      static_cast<RT>(this->m_geom[amrlev][mglev].InvCellSize(2)))};

    const RT ascalar = m_a_scalar;
    const RT bscalar = m_b_scalar;

    const int ncomp = this->getNComp();

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion()) {
        const auto& xma = in.const_arrays();
        const auto& rma = resid.arrays();
        const auto& bma = b.const_arrays();
        const auto& ama = acoef.const_arrays();
        AMREX_D_TERM(const auto& bxma = bxcoef.const_arrays();,
                     const auto& byma = bycoef.const_arrays();,
                     const auto& bzma = bzcoef.const_arrays(););
#if (AMREX_SPACEDIM == 3) && (defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP))
        constexpr int BX = 32;
        constexpr int BY = 4;
        constexpr int KZ = 16;
        const int nboxes = resid.local_size();
        int min_nx = std::numeric_limits<int>::max(), max_nx = 0;
        int min_ny = std::numeric_limits<int>::max(), max_ny = 0;
        int min_nz = std::numeric_limits<int>::max(), max_nz = 0;
        if (nboxes > 0 && static_cast<Long>(nboxes) * ncomp <= 65535) {
            for (int b = 0; b < nboxes; ++b) {
                Box const& bx = resid.box(resid.IndexArray()[b]);
                min_nx = std::min(min_nx, bx.length(0)); max_nx = std::max(max_nx, bx.length(0));
                min_ny = std::min(min_ny, bx.length(1)); max_ny = std::max(max_ny, bx.length(1));
                min_nz = std::min(min_nz, bx.length(2)); max_nz = std::max(max_nz, bx.length(2));
            }
        }
        const int ntx = (max_nx + BX - 1) / BX;
        const int nty = (max_ny + BY - 1) / BY;
        const int ntz = (max_nz + KZ - 1) / KZ;
        if (nboxes > 0 && static_cast<Long>(nboxes) * ncomp <= 65535
            && static_cast<Long>(nty) * ntz <= 65535
            && min_nx >= 32 && min_ny >= 8 && min_nz >= 16
            && max_nx <= 2 * min_nx && max_ny <= 2 * min_ny && max_nz <= 2 * min_nz)
        {
            const dim3 block(BX, BY, 1);
            const dim3 grid(ntx, nty * ntz, nboxes * ncomp);
            const RT dhx = bscalar * dxinv[0] * dxinv[0];
            const RT dhy = bscalar * dxinv[1] * dxinv[1];
            const RT dhz = bscalar * dxinv[2] * dxinv[2];
            if (ascalar != RT(0.0)) {
                detail::mlabeclap_adotx_zpencil_kernel<RT, BX, BY, KZ, true, true>
                    <<<grid, block, 0, Gpu::gpuStream()>>>(
                        nboxes, nty, ncomp, rma, xma, bma, ama,
                        bxma, byma, bzma, ascalar, dhx, dhy, dhz);
            } else {
                detail::mlabeclap_adotx_zpencil_kernel<RT, BX, BY, KZ, true, false>
                    <<<grid, block, 0, Gpu::gpuStream()>>>(
                        nboxes, nty, ncomp, rma, xma, bma, ama,
                        bxma, byma, bzma, ascalar, dhx, dhy, dhz);
            }
            AMREX_GPU_ERROR_CHECK();
        } else
#endif
        {
            ParallelFor(resid, IntVect(0), ncomp,
            [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
            {
                mlabeclap_adotx(i,j,k,n, rma[box_no], xma[box_no], ama[box_no],
                                AMREX_D_DECL(bxma[box_no],byma[box_no],bzma[box_no]),
                                dxinv, ascalar, bscalar);
                rma[box_no](i,j,k,n) = bma[box_no](i,j,k,n) - rma[box_no](i,j,k,n);
            });
        }
        if (!Gpu::inNoSyncRegion()) {
            Gpu::streamSynchronize();
        }
    } else
#endif
    {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(resid, TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.tilebox();
            const auto& xfab = in.const_array(mfi);
            const auto& rfab = resid.array(mfi);
            const auto& bfab = b.const_array(mfi);
            const auto& afab = acoef.const_array(mfi);
            AMREX_D_TERM(const auto& bxfab = bxcoef.const_array(mfi);,
                         const auto& byfab = bycoef.const_array(mfi);,
                         const auto& bzfab = bzcoef.const_array(mfi););
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D(bx, ncomp, i, j, k, n,
            {
                mlabeclap_adotx(i,j,k,n, rfab, xfab, afab, AMREX_D_DECL(bxfab,byfab,bzfab),
                                dxinv, ascalar, bscalar);
                rfab(i,j,k,n) = bfab(i,j,k,n) - rfab(i,j,k,n);
            });
        }
    }
}

template <typename MF>
void
MLABecLaplacianT<MF>::Fsmooth (int amrlev, int mglev, MF& sol, const MF& rhs, int redblack) const
{
    BL_PROFILE("MLABecLaplacian::Fsmooth()");

    bool regular_coarsening = true;
    if (amrlev == 0 && mglev > 0) {
        IntVect ratio = this->mg_coarsen_ratio_vec[mglev-1];
        // A hidden direction is never coarsened; it does not make the
        // coarsening irregular.
        if (this->hasHiddenDimension()) {
            ratio[this->hiddenDirection()] = this->mg_coarsen_ratio;
        }
        regular_coarsening = ratio == this->mg_coarsen_ratio;
    }

    MF Ax;
    if (! this->m_use_gauss_seidel && regular_coarsening) { // jacobi
        Ax.define(sol.boxArray(), sol.DistributionMap(), sol.nComp(), 0,
                  MFInfo().SetArena(The_Async_Arena()));
        Fapply(amrlev, mglev, Ax, sol);
    }

    const MF& acoef = m_a_coeffs[amrlev][mglev];
    AMREX_ALWAYS_ASSERT(acoef.nGrowVect() == 0);
    AMREX_D_TERM(const MF& bxcoef = m_b_coeffs[amrlev][mglev][0];,
                 const MF& bycoef = m_b_coeffs[amrlev][mglev][1];,
                 const MF& bzcoef = m_b_coeffs[amrlev][mglev][2];);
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

    const int nc = this->getNComp();
    const Real* h = this->m_geom[amrlev][mglev].CellSize();
    AMREX_D_TERM(const RT dhx = m_b_scalar/static_cast<RT>(h[0]*h[0]);,
                 const RT dhy = m_b_scalar/static_cast<RT>(h[1]*h[1]);,
                 const RT dhz = m_b_scalar/static_cast<RT>(h[2]*h[2]));
    const RT alpha = m_a_scalar;

#if (AMREX_SPACEDIM == 3)
    // With a hidden direction the smoother is two-dimensional (see Fapply)
    AMREX_ASSERT(!this->hasHiddenDimension() || !this->m_overset_mask[amrlev][mglev]);
    const RT dh0 = this->get_d0(dhx, dhy, dhz);
    const RT dh1 = this->get_d1(dhx, dhy, dhz);
#endif

#ifdef AMREX_USE_GPU
    // The line solve taken for semi-coarsened levels is host only.
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(regular_coarsening
                                     || this->m_overset_mask[amrlev][mglev]
                                     || Gpu::notInLaunchRegion(),
                                     "MLABecLaplacian::Fsmooth: line solve is not supported on GPU");
    if (Gpu::inLaunchRegion() && !this->hasHiddenDimension()
        && (this->m_overset_mask[amrlev][mglev] || regular_coarsening))
    {
        const auto& m0ma = mm0.const_arrays();
        const auto& m1ma = mm1.const_arrays();
#if (AMREX_SPACEDIM > 1)
        const auto& m2ma = mm2.const_arrays();
        const auto& m3ma = mm3.const_arrays();
#if (AMREX_SPACEDIM > 2)
        const auto& m4ma = mm4.const_arrays();
        const auto& m5ma = mm5.const_arrays();
#endif
#endif

        const auto& solnma = sol.arrays();
        const auto& rhsma = rhs.const_arrays();
        const auto& ama = acoef.const_arrays();

        AMREX_D_TERM(const auto& bxma = bxcoef.const_arrays();,
                     const auto& byma = bycoef.const_arrays();,
                     const auto& bzma = bzcoef.const_arrays(););

        const auto& f0ma = f0.const_arrays();
        const auto& f1ma = f1.const_arrays();
#if (AMREX_SPACEDIM > 1)
        const auto& f2ma = f2.const_arrays();
        const auto& f3ma = f3.const_arrays();
#if (AMREX_SPACEDIM > 2)
        const auto& f4ma = f4.const_arrays();
        const auto& f5ma = f5.const_arrays();
#endif
#endif

        if (this->m_overset_mask[amrlev][mglev]) {
            const auto& osmma = this->m_overset_mask[amrlev][mglev]->const_arrays();
            if (this->m_use_gauss_seidel) {
                ParallelForRedBlack(sol, nc, redblack,
                [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
                {
                    Box vbx(ama[box_no]);
                    abec_gsrb_os(i,j,k,n, solnma[box_no], rhsma[box_no], alpha, ama[box_no],
                                 AMREX_D_DECL(dhx, dhy, dhz),
                                 AMREX_D_DECL(bxma[box_no],byma[box_no],bzma[box_no]),
                                 AMREX_D_DECL(m0ma[box_no],m2ma[box_no],m4ma[box_no]),
                                 AMREX_D_DECL(m1ma[box_no],m3ma[box_no],m5ma[box_no]),
                                 AMREX_D_DECL(f0ma[box_no],f2ma[box_no],f4ma[box_no]),
                                 AMREX_D_DECL(f1ma[box_no],f3ma[box_no],f5ma[box_no]),
                                 osmma[box_no], vbx, redblack);
                });
            } else {
                const auto& axma = Ax.const_arrays();
                ParallelFor(sol, IntVect(0), nc,
                [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
                {
                    Box vbx(ama[box_no]);
                    abec_jacobi_os(i,j,k,n, solnma[box_no], rhsma[box_no], axma[box_no],
                                   alpha, ama[box_no],
                                   AMREX_D_DECL(dhx, dhy, dhz),
                                   AMREX_D_DECL(bxma[box_no],byma[box_no],bzma[box_no]),
                                   AMREX_D_DECL(m0ma[box_no],m2ma[box_no],m4ma[box_no]),
                                   AMREX_D_DECL(m1ma[box_no],m3ma[box_no],m5ma[box_no]),
                                   AMREX_D_DECL(f0ma[box_no],f2ma[box_no],f4ma[box_no]),
                                   AMREX_D_DECL(f1ma[box_no],f3ma[box_no],f5ma[box_no]),
                                   osmma[box_no], vbx);
                });
            }
        } else if (regular_coarsening) {
            if (this->m_use_gauss_seidel) {
#if (AMREX_SPACEDIM == 3) && (defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP))
                constexpr int BX = 32;
                constexpr int BY = 4;
                Geometry const& geom = this->m_geom[amrlev][mglev];
                const int nboxes = sol.local_size();
                int min_nx = std::numeric_limits<int>::max(), max_nx = 0;
                int min_ny = std::numeric_limits<int>::max(), max_ny = 0;
                int min_nz = std::numeric_limits<int>::max(), max_nz = 0;
                if (this->m_domain_covered[amrlev] && nboxes > 0 && static_cast<Long>(nboxes) * nc <= 65535) {
                    for (int b = 0; b < nboxes; ++b) {
                        Box const& bx = sol.box(sol.IndexArray()[b]);
                        min_nx = std::min(min_nx, bx.length(0)); max_nx = std::max(max_nx, bx.length(0));
                        min_ny = std::min(min_ny, bx.length(1)); max_ny = std::max(max_ny, bx.length(1));
                        min_nz = std::min(min_nz, bx.length(2)); max_nz = std::max(max_nz, bx.length(2));
                    }
                }
                const int nty = (max_ny + BY - 1) / BY;
                const bool use_split_gsrb = this->m_domain_covered[amrlev]
                    && nboxes > 0 && static_cast<Long>(nboxes) * nc <= 65535
                    && static_cast<Long>(nty) * max_nz <= 65535
                    && min_nx >= 32 && min_ny >= 32 && min_nz >= 32
                    && max_nx <= 2 * min_nx && max_ny <= 2 * min_ny && max_nz <= 2 * min_nz
                    && (geom.isAllPeriodic() || (min_nx >= 64 && min_ny >= 64 && min_nz >= 64 && nboxes >= 16));
                if (use_split_gsrb)
                {
                    Box const& domain = geom.Domain();
                    int const dom_lo_x = domain.smallEnd(0);
                    int const dom_lo_y = domain.smallEnd(1);
                    int const dom_lo_z = domain.smallEnd(2);
                    int const dom_hi_x = domain.bigEnd(0);
                    int const dom_hi_y = domain.bigEnd(1);
                    int const dom_hi_z = domain.bigEnd(2);
                    int const per_x = geom.isPeriodic(0) ? 1 : 0;
                    int const per_y = geom.isPeriodic(1) ? 1 : 0;
                    int const per_z = geom.isPeriodic(2) ? 1 : 0;

                    int const max_nic = (max_nx / 2) + 2;
                    int const ntx = (max_nic + BX - 1) / BX;
                    dim3 const block_int(BX, BY, 1);
                    dim3 const grid_int(ntx, nty * max_nz, nboxes * nc);

                    if (alpha != RT(0.0)) {
                        detail::mlabeclap_gsrb_interior_kernel<RT, BX, BY, true>
                            <<<grid_int, block_int, 0, Gpu::gpuStream()>>>(
                                nboxes, nty, nc, redblack,
                                dom_lo_x, dom_lo_y, dom_lo_z,
                                dom_hi_x, dom_hi_y, dom_hi_z,
                                per_x, per_y, per_z,
                                solnma, rhsma, ama, bxma, byma, bzma,
                                alpha, dhx, dhy, dhz);
                    } else {
                        detail::mlabeclap_gsrb_interior_kernel<RT, BX, BY, false>
                            <<<grid_int, block_int, 0, Gpu::gpuStream()>>>(
                                nboxes, nty, nc, redblack,
                                dom_lo_x, dom_lo_y, dom_lo_z,
                                dom_hi_x, dom_hi_y, dom_hi_z,
                                per_x, per_y, per_z,
                                solnma, rhsma, ama, bxma, byma, bzma,
                                alpha, dhx, dhy, dhz);
                    }

                    if (!geom.isAllPeriodic()) {
                        int const max_face = std::max({
                            ((max_nx / 2) + 2) * max_ny,
                            ((max_nx / 2) + 2) * max_nz,
                            ((max_ny / 2) + 2) * max_nz
                        });
                        dim3 const block_bdry(128, 1, 1);
                        dim3 const grid_bdry((max_face + 127) / 128, 6, nboxes);
                        if (alpha != RT(0.0)) {
                            detail::mlabeclap_gsrb_boundary_kernel<RT, true>
                                <<<grid_bdry, block_bdry, 0, Gpu::gpuStream()>>>(
                                    nboxes, nc, redblack,
                                    dom_lo_x, dom_lo_y, dom_lo_z,
                                    dom_hi_x, dom_hi_y, dom_hi_z,
                                    per_x, per_y, per_z,
                                    solnma, rhsma, ama, bxma, byma, bzma,
                                    m0ma, m2ma, m4ma, m1ma, m3ma, m5ma,
                                    f0ma, f2ma, f4ma, f1ma, f3ma, f5ma,
                                    alpha, dhx, dhy, dhz);
                        } else {
                            detail::mlabeclap_gsrb_boundary_kernel<RT, false>
                                <<<grid_bdry, block_bdry, 0, Gpu::gpuStream()>>>(
                                    nboxes, nc, redblack,
                                    dom_lo_x, dom_lo_y, dom_lo_z,
                                    dom_hi_x, dom_hi_y, dom_hi_z,
                                    per_x, per_y, per_z,
                                    solnma, rhsma, ama, bxma, byma, bzma,
                                    m0ma, m2ma, m4ma, m1ma, m3ma, m5ma,
                                    f0ma, f2ma, f4ma, f1ma, f3ma, f5ma,
                                    alpha, dhx, dhy, dhz);
                        }
                    }
                    AMREX_GPU_ERROR_CHECK();
                } else
#endif
                {
#if (AMREX_SPACEDIM == 3)
                    if (alpha == RT(0.0)) {
                        ParallelForRedBlack(sol, nc, redblack,
                        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
                        {
                            Box vbx(ama[box_no]);
                            abec_gsrb_noalpha(i,j,k,n, solnma[box_no], rhsma[box_no],
                                              AMREX_D_DECL(dhx, dhy, dhz),
                                              AMREX_D_DECL(bxma[box_no],byma[box_no],bzma[box_no]),
                                              AMREX_D_DECL(m0ma[box_no],m2ma[box_no],m4ma[box_no]),
                                              AMREX_D_DECL(m1ma[box_no],m3ma[box_no],m5ma[box_no]),
                                              AMREX_D_DECL(f0ma[box_no],f2ma[box_no],f4ma[box_no]),
                                              AMREX_D_DECL(f1ma[box_no],f3ma[box_no],f5ma[box_no]),
                                              vbx, redblack);
                        });
                    } else
#endif
                    {
                        ParallelForRedBlack(sol, nc, redblack,
                        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
                        {
                            Box vbx(ama[box_no]);
                            abec_gsrb(i,j,k,n, solnma[box_no], rhsma[box_no], alpha, ama[box_no],
                                      AMREX_D_DECL(dhx, dhy, dhz),
                                      AMREX_D_DECL(bxma[box_no],byma[box_no],bzma[box_no]),
                                      AMREX_D_DECL(m0ma[box_no],m2ma[box_no],m4ma[box_no]),
                                      AMREX_D_DECL(m1ma[box_no],m3ma[box_no],m5ma[box_no]),
                                      AMREX_D_DECL(f0ma[box_no],f2ma[box_no],f4ma[box_no]),
                                      AMREX_D_DECL(f1ma[box_no],f3ma[box_no],f5ma[box_no]),
                                      vbx, redblack);
                        });
                    }
                }
            } else {
                const auto& axma = Ax.const_arrays();
                ParallelFor(sol, IntVect(0), nc,
                [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
                {
                    Box vbx(ama[box_no]);
                    abec_jacobi(i,j,k,n, solnma[box_no], rhsma[box_no], axma[box_no],
                                alpha, ama[box_no],
                                AMREX_D_DECL(dhx, dhy, dhz),
                                AMREX_D_DECL(bxma[box_no],byma[box_no],bzma[box_no]),
                                AMREX_D_DECL(m0ma[box_no],m2ma[box_no],m4ma[box_no]),
                                AMREX_D_DECL(m1ma[box_no],m3ma[box_no],m5ma[box_no]),
                                AMREX_D_DECL(f0ma[box_no],f2ma[box_no],f4ma[box_no]),
                                AMREX_D_DECL(f1ma[box_no],f3ma[box_no],f5ma[box_no]),
                                vbx);
                });
            }
        }
        Gpu::streamSyncUnlessNoSync();
    } else
#endif
    {
        MFItInfo mfi_info;
        mfi_info.SetDynamic(true);
        // The line solve below needs whole valid boxes, not tiles: a tile
        // would truncate the tridiagonal lines and make neighboring threads
        // race on the cells at the tile edges.
        if (regular_coarsening || this->m_overset_mask[amrlev][mglev]) {
            mfi_info.EnableTiling();
        }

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
            const auto& rhsfab  = rhs.const_array(mfi);
            const auto& afab    = acoef.const_array(mfi);

            AMREX_D_TERM(const auto& bxfab = bxcoef.const_array(mfi);,
                         const auto& byfab = bycoef.const_array(mfi);,
                         const auto& bzfab = bzcoef.const_array(mfi););

            const auto& f0fab = f0.const_array(mfi);
            const auto& f1fab = f1.const_array(mfi);
#if (AMREX_SPACEDIM > 1)
            const auto& f2fab = f2.const_array(mfi);
            const auto& f3fab = f3.const_array(mfi);
#if (AMREX_SPACEDIM > 2)
            const auto& f4fab = f4.const_array(mfi);
            const auto& f5fab = f5.const_array(mfi);
#endif
#endif

#if (AMREX_SPACEDIM == 3)
            if (this->hasHiddenDimension()) {
                Box const& tbx2d = this->compactify(tbx);
                Box const& vbx2d = this->compactify(vbx);
                const auto& solnfab2d = this->compactify(solnfab);
                const auto& rhsfab2d  = this->compactify(rhsfab);
                const auto& afab2d    = this->compactify(afab);
                const auto& b0fab2d = this->compactify(this->get_d0(bxfab,byfab,bzfab));
                const auto& b1fab2d = this->compactify(this->get_d1(bxfab,byfab,bzfab));
                // Low faces are 0, 1, 2 and high faces 3, 4, 5 (OrientationIter)
                const auto& m0_2d = this->compactify(this->get_d0(m0,m1,m2));
                const auto& m1_2d = this->compactify(this->get_d1(m0,m1,m2));
                const auto& m2_2d = this->compactify(this->get_d0(m3,m4,m5));
                const auto& m3_2d = this->compactify(this->get_d1(m3,m4,m5));
                const auto& f0fab2d = this->compactify(this->get_d0(f0fab,f1fab,f2fab));
                const auto& f1fab2d = this->compactify(this->get_d1(f0fab,f1fab,f2fab));
                const auto& f2fab2d = this->compactify(this->get_d0(f3fab,f4fab,f5fab));
                const auto& f3fab2d = this->compactify(this->get_d1(f3fab,f4fab,f5fab));
                if (! regular_coarsening) {
                    // Line solve for semi-coarsening. Host only, and tbx == vbx
                    // because tiling is disabled above for this branch.
                    TwoD::abec_gsrb_with_line_solve(tbx2d, solnfab2d, rhsfab2d, alpha, afab2d,
                                                    dh0, dh1, b0fab2d, b1fab2d,
                                                    m0_2d, m2_2d, m1_2d, m3_2d,
                                                    f0fab2d, f2fab2d, f1fab2d, f3fab2d,
                                                    vbx2d, redblack, nc);
                } else if (this->m_use_gauss_seidel) {
                    AMREX_HOST_DEVICE_PARALLEL_FOR_4D(tbx2d, nc, i, j, k, n,
                    {
                        TwoD::abec_gsrb(i,j,k,n, solnfab2d, rhsfab2d, alpha, afab2d,
                                        dh0, dh1, b0fab2d, b1fab2d,
                                        m0_2d, m2_2d, m1_2d, m3_2d,
                                        f0fab2d, f2fab2d, f1fab2d, f3fab2d,
                                        vbx2d, redblack);
                    });
                } else {
                    const auto& axfab2d = this->compactify(Ax.const_array(mfi));
                    AMREX_HOST_DEVICE_PARALLEL_FOR_4D(tbx2d, nc, i, j, k, n,
                    {
                        TwoD::abec_jacobi(i,j,k,n, solnfab2d, rhsfab2d, axfab2d,
                                          alpha, afab2d,
                                          dh0, dh1, b0fab2d, b1fab2d,
                                          m0_2d, m2_2d, m1_2d, m3_2d,
                                          f0fab2d, f2fab2d, f1fab2d, f3fab2d,
                                          vbx2d);
                    });
                }
            } else
#endif
            if (this->m_overset_mask[amrlev][mglev]) {
                const auto& osm = this->m_overset_mask[amrlev][mglev]->const_array(mfi);
                if (this->m_use_gauss_seidel) {
                    AMREX_LOOP_4D(tbx, nc, i, j, k, n,
                    {
                        abec_gsrb_os(i,j,k,n, solnfab, rhsfab, alpha, afab,
                                     AMREX_D_DECL(dhx, dhy, dhz),
                                     AMREX_D_DECL(bxfab, byfab, bzfab),
                                     AMREX_D_DECL(m0,m2,m4),
                                     AMREX_D_DECL(m1,m3,m5),
                                     AMREX_D_DECL(f0fab,f2fab,f4fab),
                                     AMREX_D_DECL(f1fab,f3fab,f5fab),
                                     osm, vbx, redblack);
                    });
                } else {
                    const auto& axfab = Ax.const_array(mfi);
                    AMREX_LOOP_4D(tbx, nc, i, j, k, n,
                    {
                        abec_jacobi_os(i,j,k,n, solnfab, rhsfab, axfab,
                                       alpha, afab,
                                       AMREX_D_DECL(dhx, dhy, dhz),
                                       AMREX_D_DECL(bxfab, byfab, bzfab),
                                       AMREX_D_DECL(m0,m2,m4),
                                       AMREX_D_DECL(m1,m3,m5),
                                       AMREX_D_DECL(f0fab,f2fab,f4fab),
                                       AMREX_D_DECL(f1fab,f3fab,f5fab),
                                       osm, vbx);
                    });
                }
            } else if (regular_coarsening) {
                if (this->m_use_gauss_seidel) {
                    AMREX_LOOP_4D(tbx, nc, i, j, k, n,
                    {
                        abec_gsrb(i,j,k,n, solnfab, rhsfab, alpha, afab,
                                  AMREX_D_DECL(dhx, dhy, dhz),
                                  AMREX_D_DECL(bxfab, byfab, bzfab),
                                  AMREX_D_DECL(m0,m2,m4),
                                  AMREX_D_DECL(m1,m3,m5),
                                  AMREX_D_DECL(f0fab,f2fab,f4fab),
                                  AMREX_D_DECL(f1fab,f3fab,f5fab),
                                  vbx, redblack);
                    });
                } else {
                    const auto& axfab = Ax.const_array(mfi);
                    AMREX_LOOP_4D(tbx, nc, i, j, k, n,
                    {
                        abec_jacobi(i,j,k,n, solnfab, rhsfab, axfab,
                                    alpha, afab,
                                    AMREX_D_DECL(dhx, dhy, dhz),
                                    AMREX_D_DECL(bxfab, byfab, bzfab),
                                    AMREX_D_DECL(m0,m2,m4),
                                    AMREX_D_DECL(m1,m3,m5),
                                    AMREX_D_DECL(f0fab,f2fab,f4fab),
                                    AMREX_D_DECL(f1fab,f3fab,f5fab),
                                    vbx);
                    });
                }
            } else {
                // Line solve for semi-coarsening. Host only, and tbx == vbx
                // because tiling is disabled above for this branch.
                abec_gsrb_with_line_solve(tbx, solnfab, rhsfab, alpha, afab,
                                          AMREX_D_DECL(dhx, dhy, dhz),
                                          AMREX_D_DECL(bxfab, byfab, bzfab),
                                          AMREX_D_DECL(m0,m2,m4),
                                          AMREX_D_DECL(m1,m3,m5),
                                          AMREX_D_DECL(f0fab,f2fab,f4fab),
                                          AMREX_D_DECL(f1fab,f3fab,f5fab),
                                          vbx, redblack, nc);
            }
        }
    }
}

template <typename MF>
void
MLABecLaplacianT<MF>::FFlux (int amrlev, const MFIter& mfi,
                             const Array<FAB*,AMREX_SPACEDIM>& flux,
                             const FAB& sol, Location, int face_only) const
{
    BL_PROFILE("MLABecLaplacian::FFlux()");

    const int mglev = 0;
    const Box& box = mfi.tilebox();
    const Real* dxinv = this->m_geom[amrlev][mglev].InvCellSize();
    const int ncomp = this->getNComp();
    FFlux(box, dxinv, m_b_scalar,
          Array<FAB const*,AMREX_SPACEDIM>{{AMREX_D_DECL(&(m_b_coeffs[amrlev][mglev][0][mfi]),
                                                         &(m_b_coeffs[amrlev][mglev][1][mfi]),
                                                         &(m_b_coeffs[amrlev][mglev][2][mfi]))}},
          flux, sol, face_only, ncomp, this->hiddenDirection());
}

template <typename MF>
void
MLABecLaplacianT<MF>::FFlux (Box const& box, Real const* dxinv, RT bscalar,
                             Array<FAB const*, AMREX_SPACEDIM> const& bcoef,
                             Array<FAB*,AMREX_SPACEDIM> const& flux,
                             FAB const& sol, int face_only, int ncomp,
                             int hidden_direction)
{
    AMREX_D_TERM(const auto bx = bcoef[0]->const_array();,
                 const auto by = bcoef[1]->const_array();,
                 const auto bz = bcoef[2]->const_array(););
    AMREX_D_TERM(const auto& fxarr = flux[0]->array();,
                 const auto& fyarr = flux[1]->array();,
                 const auto& fzarr = flux[2]->array(););
    const auto& solarr = sol.array();

    // No flux crosses the faces of a hidden direction, and sol has no ghost
    // cells in that direction to take a gradient with: the flux is zero.
    if (face_only)
    {
        RT fac = bscalar*static_cast<RT>(dxinv[0]);
        Box blo = amrex::bdryLo(box, 0);
        int blen = box.length(0);
        if (hidden_direction == 0) {
            flux[0]->template setVal<RunOn::Device>(RT(0.0), blo, 0, ncomp);
            flux[0]->template setVal<RunOn::Device>(RT(0.0), amrex::bdryHi(box, 0), 0, ncomp);
        } else {
            AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( blo, tbox,
            {
                mlabeclap_flux_xface(tbox, fxarr, solarr, bx, fac, blen, ncomp);
            });
        }
#if (AMREX_SPACEDIM >= 2)
        fac = bscalar*static_cast<RT>(dxinv[1]);
        blo = amrex::bdryLo(box, 1);
        blen = box.length(1);
        if (hidden_direction == 1) {
            flux[1]->template setVal<RunOn::Device>(RT(0.0), blo, 0, ncomp);
            flux[1]->template setVal<RunOn::Device>(RT(0.0), amrex::bdryHi(box, 1), 0, ncomp);
        } else {
            AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( blo, tbox,
            {
                mlabeclap_flux_yface(tbox, fyarr, solarr, by, fac, blen, ncomp);
            });
        }
#endif
#if (AMREX_SPACEDIM == 3)
        fac = bscalar*static_cast<RT>(dxinv[2]);
        blo = amrex::bdryLo(box, 2);
        blen = box.length(2);
        if (hidden_direction == 2) {
            flux[2]->template setVal<RunOn::Device>(RT(0.0), blo, 0, ncomp);
            flux[2]->template setVal<RunOn::Device>(RT(0.0), amrex::bdryHi(box, 2), 0, ncomp);
        } else {
            AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( blo, tbox,
            {
                mlabeclap_flux_zface(tbox, fzarr, solarr, bz, fac, blen, ncomp);
            });
        }
#endif
    }
    else
    {
        RT fac = bscalar*static_cast<RT>(dxinv[0]);
        Box bflux = amrex::surroundingNodes(box, 0);
        if (hidden_direction == 0) {
            flux[0]->template setVal<RunOn::Device>(RT(0.0), bflux, 0, ncomp);
        } else {
            AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( bflux, tbox,
            {
                mlabeclap_flux_x(tbox, fxarr, solarr, bx, fac, ncomp);
            });
        }
#if (AMREX_SPACEDIM >= 2)
        fac = bscalar*static_cast<RT>(dxinv[1]);
        bflux = amrex::surroundingNodes(box, 1);
        if (hidden_direction == 1) {
            flux[1]->template setVal<RunOn::Device>(RT(0.0), bflux, 0, ncomp);
        } else {
            AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( bflux, tbox,
            {
                mlabeclap_flux_y(tbox, fyarr, solarr, by, fac, ncomp);
            });
        }
#endif
#if (AMREX_SPACEDIM == 3)
        fac = bscalar*static_cast<RT>(dxinv[2]);
        bflux = amrex::surroundingNodes(box, 2);
        if (hidden_direction == 2) {
            flux[2]->template setVal<RunOn::Device>(RT(0.0), bflux, 0, ncomp);
        } else {
            AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE ( bflux, tbox,
            {
                mlabeclap_flux_z(tbox, fzarr, solarr, bz, fac, ncomp);
            });
        }
#endif
    }
}

template <typename MF>
void
MLABecLaplacianT<MF>::FFluxReg (int crse_amrlev, const MF& crse_sol, const MF& fine_sol) const
{
    // Derived operators may override FFlux.
    bool box_loops = typeid(*this) != typeid(MLABecLaplacianT<MF>);
#ifdef AMREX_USE_GPU
    box_loops = box_loops || Gpu::notInLaunchRegion();
#endif
    if (box_loops) {
        MLCellLinOpT<MF>::FFluxReg(crse_amrlev, crse_sol, fine_sol);
        return;
    }

    BL_PROFILE("MLABecLaplacian::FFluxReg()");

    auto& fluxreg = this->m_fluxreg[crse_amrlev];
    const int ncomp = this->getNComp();
    const int hidden_dir = this->hiddenDirection();

    for (int ilev = 0; ilev < 2; ++ilev) {
        const int amrlev = crse_amrlev + ilev;
        const Real* dxinv = this->m_geom[amrlev][0].InvCellSize();
        GpuArray<RT,AMREX_SPACEDIM> fac{AMREX_D_DECL(m_b_scalar*static_cast<RT>(dxinv[0]),
                                                     m_b_scalar*static_cast<RT>(dxinv[1]),
                                                     m_b_scalar*static_cast<RT>(dxinv[2]))};
        auto const& sol = (ilev == 0) ? crse_sol.const_arrays() : fine_sol.const_arrays();
        AMREX_D_TERM(auto const& bx = m_b_coeffs[amrlev][0][0].const_arrays();,
                     auto const& by = m_b_coeffs[amrlev][0][1].const_arrays();,
                     auto const& bz = m_b_coeffs[amrlev][0][2].const_arrays(););
        // Same kernels as FFlux, called on one face of component n. The flux
        // is zero in the hidden direction.
        auto f = [=] AMREX_GPU_DEVICE (int b, int dir, int i, int j, int k, int n)
        {
            RT r = 0;
            if (dir == hidden_dir) { return r; }
            Array4<RT> fa(&r, Dim3{.x=i, .y=j, .z=k},
                          Dim3{.x=i+1, .y=j+1, .z=k+1}, 1);
            const IntVect iv(AMREX_D_DECL(i,j,k));
            Array4<RT const> s(sol[b], n, 1);
            AMREX_D_TERM(if (dir == 0) {
                             mlabeclap_flux_x(Box(iv,iv), fa, s, Array4<RT const>(bx[b],n,1), fac[0], 1);
                         },
                         else if (dir == 1) {
                             mlabeclap_flux_y(Box(iv,iv), fa, s, Array4<RT const>(by[b],n,1), fac[1], 1);
                         },
                         else {
                             mlabeclap_flux_z(Box(iv,iv), fa, s, Array4<RT const>(bz[b],n,1), fac[2], 1);
                         })
            return r;
        };
        const Real* dx = this->m_geom[amrlev][0].CellSize();
        if (ilev == 0) {
            fluxreg.CrseAdd(f, dx, Real(1.0), 0, ncomp);
        } else {
            fluxreg.FineAdd(f, dx, Real(1.0), 0, ncomp);
        }
    }
}

template <typename MF>
void
MLABecLaplacianT<MF>::normalize (int amrlev, int mglev, MF& mf) const
{
    BL_PROFILE("MLABecLaplacian::normalize()");

    const auto& acoef = m_a_coeffs[amrlev][mglev];
    AMREX_D_TERM(const auto& bxcoef = m_b_coeffs[amrlev][mglev][0];,
                 const auto& bycoef = m_b_coeffs[amrlev][mglev][1];,
                 const auto& bzcoef = m_b_coeffs[amrlev][mglev][2];);

    const GpuArray<RT,AMREX_SPACEDIM> dxinv
        {AMREX_D_DECL(static_cast<RT>(this->m_geom[amrlev][mglev].InvCellSize(0)),
                      static_cast<RT>(this->m_geom[amrlev][mglev].InvCellSize(1)),
                      static_cast<RT>(this->m_geom[amrlev][mglev].InvCellSize(2)))};

    const RT ascalar = m_a_scalar;
    const RT bscalar = m_b_scalar;

    const int ncomp = getNComp();

#if (AMREX_SPACEDIM == 3)
    // The diagonal of the two-dimensional operator of a hidden direction (see Fapply)
    const GpuArray<RT,2> dhinv {this->get_d0(dxinv[0], dxinv[1], dxinv[2]),
                                this->get_d1(dxinv[0], dxinv[1], dxinv[2])};
#endif

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && !this->hasHiddenDimension()) {
        const auto& ma = mf.arrays();
        const auto& ama = acoef.const_arrays();
        AMREX_D_TERM(const auto& bxma = bxcoef.const_arrays();,
                     const auto& byma = bycoef.const_arrays();,
                     const auto& bzma = bzcoef.const_arrays(););
#if (AMREX_SPACEDIM == 3) && (defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP))
        constexpr int BX = 32;
        constexpr int BY = 4;
        constexpr int KZ = 16;
        const int nboxes = mf.local_size();
        int min_nx = std::numeric_limits<int>::max(), max_nx = 0;
        int min_ny = std::numeric_limits<int>::max(), max_ny = 0;
        int min_nz = std::numeric_limits<int>::max(), max_nz = 0;
        if (nboxes > 0 && static_cast<Long>(nboxes) * ncomp <= 65535) {
            for (int b = 0; b < nboxes; ++b) {
                Box const& bx = mf.box(mf.IndexArray()[b]);
                min_nx = std::min(min_nx, bx.length(0)); max_nx = std::max(max_nx, bx.length(0));
                min_ny = std::min(min_ny, bx.length(1)); max_ny = std::max(max_ny, bx.length(1));
                min_nz = std::min(min_nz, bx.length(2)); max_nz = std::max(max_nz, bx.length(2));
            }
        }
        const int ntx = (max_nx + BX - 1) / BX;
        const int nty = (max_ny + BY - 1) / BY;
        const int ntz = (max_nz + KZ - 1) / KZ;
        if (nboxes > 0 && static_cast<Long>(nboxes) * ncomp <= 65535
            && static_cast<Long>(nty) * ntz <= 65535
            && min_nx >= 32 && min_ny >= 8 && min_nz >= 16
            && max_nx <= 2 * min_nx && max_ny <= 2 * min_ny && max_nz <= 2 * min_nz)
        {
            const dim3 block(BX, BY, 1);
            const dim3 grid(ntx, nty * ntz, nboxes * ncomp);
            const RT dhx = bscalar * dxinv[0] * dxinv[0];
            const RT dhy = bscalar * dxinv[1] * dxinv[1];
            const RT dhz = bscalar * dxinv[2] * dxinv[2];
            if (ascalar != RT(0.0)) {
                detail::mlabeclap_normalize_zpencil_kernel<RT, BX, BY, KZ, true>
                    <<<grid, block, 0, Gpu::gpuStream()>>>(
                        nboxes, nty, ncomp, ma, ama, bxma, byma, bzma,
                        ascalar, dhx, dhy, dhz);
            } else {
                detail::mlabeclap_normalize_zpencil_kernel<RT, BX, BY, KZ, false>
                    <<<grid, block, 0, Gpu::gpuStream()>>>(
                        nboxes, nty, ncomp, ma, ama, bxma, byma, bzma,
                        ascalar, dhx, dhy, dhz);
            }
            AMREX_GPU_ERROR_CHECK();
        } else
#endif
        {
            ParallelFor(mf, IntVect(0), ncomp,
            [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
            {
                mlabeclap_normalize(i,j,k,n, ma[box_no], ama[box_no],
                                    AMREX_D_DECL(bxma[box_no],byma[box_no],bzma[box_no]),
                                    dxinv, ascalar, bscalar);
            });
        }
        Gpu::streamSyncUnlessNoSync();
    } else
#endif
    {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(mf, TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.tilebox();
            const auto& fab = mf.array(mfi);
            const auto& afab = acoef.array(mfi);
            AMREX_D_TERM(const auto& bxfab = bxcoef.array(mfi);,
                         const auto& byfab = bycoef.array(mfi);,
                         const auto& bzfab = bzcoef.array(mfi););

#if (AMREX_SPACEDIM == 3)
            if (this->hasHiddenDimension()) {
                Box const& bx2d = this->compactify(bx);
                const auto& fab2d = this->compactify(fab);
                const auto& afab2d = this->compactify(afab);
                const auto& b0fab2d = this->compactify(this->get_d0(bxfab,byfab,bzfab));
                const auto& b1fab2d = this->compactify(this->get_d1(bxfab,byfab,bzfab));
                AMREX_HOST_DEVICE_PARALLEL_FOR_4D(bx2d, ncomp, i, j, k, n,
                {
                    TwoD::mlabeclap_normalize(i,j,k,n, fab2d, afab2d, b0fab2d, b1fab2d,
                                              dhinv, ascalar, bscalar);
                });
            } else
#endif
            {
                AMREX_HOST_DEVICE_PARALLEL_FOR_4D(bx, ncomp, i, j, k, n,
                {
                    mlabeclap_normalize(i,j,k,n, fab, afab, AMREX_D_DECL(bxfab,byfab,bzfab),
                                        dxinv, ascalar, bscalar);
                });
            }
        }
    }
}

template <typename MF>
bool
MLABecLaplacianT<MF>::supportNSolve () const
{
    bool support = false;
    if (this->m_overset_mask[0][0]) {
        if (this->m_geom[0].back().Domain().coarsenable(MLLinOp::mg_coarsen_ratio,
                                                        this->mg_domain_min_width)
            && this->m_grids[0].back().coarsenable(MLLinOp::mg_coarsen_ratio, this->mg_box_min_width))
        {
            support = true;
        }
    }
    return support;
}

template <typename MF>
std::unique_ptr<MLLinOpT<MF>>
MLABecLaplacianT<MF>::makeNLinOp (int /*grid_size*/) const
{
    if (this->m_overset_mask[0][0] == nullptr) { return nullptr; }

    const Geometry& geom = this->m_geom[0].back();
    const BoxArray& ba = this->m_grids[0].back();
    const DistributionMapping& dm = this->m_dmap[0].back();

    std::unique_ptr<MLLinOpT<MF>> r
        {new MLABecLaplacianT<MF>({geom}, {ba}, {dm}, this->m_lpinfo_arg, {}, m_ncomp)};

    auto nop = dynamic_cast<MLABecLaplacianT<MF>*>(r.get());
    if (!nop) {
        return nullptr;
    }

    nop->m_parent = this;

    nop->setMaxOrder(this->maxorder);
    nop->setVerbose(this->verbose);

    nop->setDomainBC(this->m_lobc, this->m_hibc);

    if (this->needsCoarseDataForBC())
    {
        const Real* dx0 = this->m_geom[0][0].CellSize();
        RealVect fac(this->m_coarse_data_crse_ratio);
        fac *= Real(0.5);
        RealVect cbloc {AMREX_D_DECL(dx0[0]*fac[0], dx0[1]*fac[1], dx0[2]*fac[2])};
        nop->setCoarseFineBCLocation(cbloc);
    }

    // Pinning the masked cells with a huge alpha below requires a nonzero
    // a-scalar.  The parent's alpha does not contribute if its a-scalar is zero.
    const RT ascalar = (m_a_scalar == RT(0.0)) ? RT(1.0) : m_a_scalar;
    const RT afac = m_a_scalar / ascalar; // 1 unless m_a_scalar is zero
    nop->setScalars(ascalar, m_b_scalar);

    MF const& alpha_bottom = m_a_coeffs[0].back();
    iMultiFab const& osm_bottom = *(this->m_overset_mask[0].back());
    const int ncomp = alpha_bottom.nComp();
    MF alpha(ba, dm, ncomp, 0, MFInfo().SetArena(The_Async_Arena()));

    RT a_max = alpha_bottom.norminf(0, ncomp, IntVect(0), true, true);
    const int ncomp_b = m_b_coeffs[0].back()[0].nComp();
    AMREX_D_TERM(RT bx_max = m_b_coeffs[0].back()[0].norminf(0,ncomp_b,IntVect(0),true,true);,
                 RT by_max = m_b_coeffs[0].back()[1].norminf(0,ncomp_b,IntVect(0),true,true);,
                 RT bz_max = m_b_coeffs[0].back()[2].norminf(0,ncomp_b,IntVect(0),true,true));
    const GpuArray<RT,AMREX_SPACEDIM> dxinv
        {AMREX_D_DECL(static_cast<RT>(geom.InvCellSize(0)),
                      static_cast<RT>(geom.InvCellSize(1)),
                      static_cast<RT>(geom.InvCellSize(2)))};
    RT huge_alpha = RT(1.e30) *
        amrex::max(a_max*std::abs(m_a_scalar),
                   AMREX_D_DECL(std::abs(m_b_scalar)*bx_max*dxinv[0]*dxinv[0],
                                std::abs(m_b_scalar)*by_max*dxinv[1]*dxinv[1],
                                std::abs(m_b_scalar)*bz_max*dxinv[2]*dxinv[2]));
    ParallelAllReduce::Max(huge_alpha, ParallelContext::CommunicatorSub());

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && alpha.isFusingCandidate()) {
        auto const& ama = alpha.arrays();
        auto const& abotma = alpha_bottom.const_arrays();
        auto const& mma = osm_bottom.const_arrays();
        ParallelFor(alpha, IntVect(0), ncomp,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
        {
            if (mma[box_no](i,j,k)) {
                ama[box_no](i,j,k,n) = afac*abotma[box_no](i,j,k,n);
            } else {
                ama[box_no](i,j,k,n) = huge_alpha;
            }
        });
        Gpu::streamSyncUnlessNoSync();
    } else
#endif
    {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(alpha,TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            Box const& bx = mfi.tilebox();
            auto const& a = alpha.array(mfi);
            auto const& abot = alpha_bottom.const_array(mfi);
            auto const& m = osm_bottom.const_array(mfi);
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D(bx, ncomp, i, j, k, n,
            {
                if (m(i,j,k)) {
                    a(i,j,k,n) = afac*abot(i,j,k,n);
                } else {
                    a(i,j,k,n) = huge_alpha;
                }
            });
        }
    }

    nop->setACoeffs(0, alpha);
    nop->setBCoeffs(0, GetArrOfConstPtrs(m_b_coeffs[0].back()));

    return r;
}

template <typename MF>
void
MLABecLaplacianT<MF>::copyNSolveSolution (MF& dst, MF const& src) const
{
    if (this->m_overset_mask[0].back() == nullptr) { return; }

    const int ncomp = dst.nComp();

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && dst.isFusingCandidate()) {
        auto const& dstma = dst.arrays();
        auto const& srcma = src.const_arrays();
        auto const& mma = this->m_overset_mask[0].back()->const_arrays();
        ParallelFor(dst, IntVect(0), ncomp,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
        {
            if (mma[box_no](i,j,k)) {
                dstma[box_no](i,j,k,n) = srcma[box_no](i,j,k,n);
            } else {
                dstma[box_no](i,j,k,n) = RT(0.0);
            }
        });
        Gpu::streamSyncUnlessNoSync();
    } else
#endif
    {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(dst,TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            Box const& bx = mfi.tilebox();
            auto const& dfab = dst.array(mfi);
            auto const& sfab = src.const_array(mfi);
            auto const& m = this->m_overset_mask[0].back()->const_array(mfi);
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D(bx, ncomp, i, j, k, n,
            {
                if (m(i,j,k)) {
                    dfab(i,j,k,n) = sfab(i,j,k,n);
                } else {
                    dfab(i,j,k,n) = RT(0.0);
                }
            });
        }
    }
}

extern template class MLABecLaplacianT<MultiFab>;
#ifdef AMREX_MLMG_HAS_FLOAT
extern template class MLABecLaplacianT<fMultiFab>;
#endif

/// \ingroup amrex_solver_mlmg
using MLABecLaplacian = MLABecLaplacianT<MultiFab>;

}

#endif
