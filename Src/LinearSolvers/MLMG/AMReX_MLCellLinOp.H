#ifndef AMREX_ML_CELL_LINOP_H_
#define AMREX_ML_CELL_LINOP_H_
#include <AMReX_Config.H>

#include <AMReX_MLLinOp.H>
#include <AMReX_iMultiFab.H>
#include <AMReX_MultiFabUtil.H>
#include <AMReX_YAFluxRegister.H>
#include <AMReX_MLLinOp_K.H>
#include <AMReX_MLMG_K.H>

#ifndef BL_NO_FORT
#include <AMReX_MLLinOp_F.H>
#endif

namespace amrex {

/**
 * \file AMReX_MLCellLinOp.H
 *
 * Cell-centered base class that implements shared boundary-condition handling,
 * flux registers, and Gauss–Seidel flags for MLMG-compatible operators.
 */

template <typename T>
struct MLMGABCTag;

template <typename MF>
class MLCellLinOpT  // NOLINT(cppcoreguidelines-virtual-class-destructor)
    : public MLLinOpT<MF>
{
public:

    using FAB = typename FabDataType<MF>::fab_type;
    using RT  = typename FabDataType<MF>::value_type;

    using BCType = LinOpBCType;
    using BCMode    = typename MLLinOpT<MF>::BCMode;
    using StateMode = typename MLLinOpT<MF>::StateMode;
    using Location  = typename MLLinOpT<MF>::Location;

    MLCellLinOpT ();
    ~MLCellLinOpT () override = default;

    MLCellLinOpT (const MLCellLinOpT<MF>&) = delete;
    MLCellLinOpT (MLCellLinOpT<MF>&&) = delete;
    MLCellLinOpT<MF>& operator= (const MLCellLinOpT<MF>&) = delete;
    MLCellLinOpT<MF>& operator= (MLCellLinOpT<MF>&&) = delete;

    /**
     * \brief Bind the operator to an AMR hierarchy.
     *
     * \param a_geom    Geometries per level (fine to coarse).
     * \param a_grids   Grid arrays.
     * \param a_dmap    Distribution mappings.
     * \param a_info    Optional operator configuration overrides.
     * \param a_factory Optional FAB factories (defaults to FArrayBox).
     */
    void define (const Vector<Geometry>& a_geom,
                 const Vector<BoxArray>& a_grids,
                 const Vector<DistributionMapping>& a_dmap,
                 const LPInfo& a_info = LPInfo(),
                 const Vector<FabFactory<FAB> const*>& a_factory = {});

    /**
     * \brief Provide per-level inhomogeneous boundary data.
     *
     * Robin coefficients are required (non-null) when the operator has
     * active Robin BCs; otherwise they are optional and passing nullptr
     * keeps any previously stored values.
     *
     * \param amrlev      Target AMR level.
     * \param levelbcdata Inhomogeneous BC data (nullptr uses homogeneous BCs).
     * \param robinbc_a   Robin `a` coefficient MultiFab.
     * \param robinbc_b   Robin `b` coefficient MultiFab.
     * \param robinbc_f   Robin `f` coefficient MultiFab.
     */
    void setLevelBC (int amrlev, const MF* levelbcdata,
                             const MF* robinbc_a = nullptr,
                             const MF* robinbc_b = nullptr,
                             const MF* robinbc_f = nullptr) final;

    template <MultiFabLike AMF>
    requires (!std::same_as<MF,AMF>)
    void setLevelBC (int amrlev, const AMF* levelbcdata,
                     const AMF* robinbc_a = nullptr,
                     const AMF* robinbc_b = nullptr,
                     const AMF* robinbc_f = nullptr)
    {
        this->MLLinOpT<MF>::template setLevelBC<AMF>(amrlev, levelbcdata, robinbc_a, robinbc_b, robinbc_f);
    }

    bool needsUpdate () const override {
        return MLLinOpT<MF>::needsUpdate();
    }
    void update () override;

    /**
     * \brief Toggle Gauss–Seidel smoothing in place of Jacobi relaxation.
     *
     * \param flag True selects Gauss–Seidel; false selects Jacobi.
     *             (Gauss–Seidel is the default.)
     */
    void setGaussSeidel (bool flag) noexcept {
        m_use_gauss_seidel = flag;
        if constexpr (MLLinOpT<MF>::mixed_precision_capable) {
            if (this->m_sp_linop) {
                static_cast<MLCellLinOpT<fMultiFab>*>(this->m_sp_linop.get())->setGaussSeidel(flag);
            }
        }
    }

    //! Whether the stencil is the cross shape.
    virtual bool isCrossStencil () const { return true; }
    //! Whether this operator is a tensor solve.
    virtual bool isTensorOp () const { return false; }

    /**
     * \brief Refresh stored solution BC data from coarse inputs.
     *
     * \param amrlev      AMR level index being refreshed.
     * \param crse_bcdata Coarse BC MultiFab copied into the cache.
     */
    void updateSolBC (int amrlev, const MF& crse_bcdata) const;

    /**
     * \brief Enable the bound-preserving coarse/fine limiter (opt-in).
     *
     * At a coarse/fine Dirichlet face the fine-level ghost value is
     * extrapolated from the coarse value and up to maxorder-1 fine cells.
     * With maxorder > 2 the extrapolation can overshoot: next to a steep
     * fine profile the ghost value lies outside [c, f0] (c the coarse value,
     * f0 the first fine cell), and the face flux can drain a coarse cell
     * that holds nothing, so a non-negative field turns negative.
     *
     * With the limiter, each ghost value (per cell and component) is
     * theta*g_high + (1-theta)*g_linear, with a weight theta in [0,1] held
     * by the operator.  The weights are 1 (operator unchanged) until
     * computeCFLimiter or tightenCFLimiter sets them from a solution, and
     * nothing else changes them: solves, apply, residuals and fluxes all use
     * the weights the operator holds, so the operator stays linear.
     *
     * The iteration that makes the bound hold for the solution of a solve
     * belongs to the application, e.g.,
     *
     * \code
     *   op.setCFLimiter(true);
     *   mlmg.solve(sol, rhs, tol_rel, tol_abs);
     *   for (int it = 0; it < max_outer; ++it) {
     *       if (op.tightenCFLimiter(GetVecOfConstPtrs(sol)) == 0) { break; }
     *       mlmg.solve(sol, rhs, tol_rel, tol_abs);
     *   }
     * \endcode
     *
     * Intended for bounded fields (mass fractions, concentrations) in scalar
     * cell-centered operators (MLABecLaplacian, MLPoisson).  Not supported
     * with EB, for tensor operators or with mixed precision
     * (LPInfo::setMixedPrecision).  Applied on AMR levels > 0, normal
     * direction only (the tangential interpolation of the coarse values is
     * not limited).
     *
     * \param flag Enable (true) or disable (false) the limiter.  Disabling
     *             discards the weights.
     */
    void setCFLimiter (bool flag);
    [[nodiscard]] bool hasCFLimiter () const noexcept { return m_cf_limit; }

    /**
     * \brief Set the coarse/fine limiter weights from a solution: each weight
     * is the largest theta in [0,1] that keeps the ghost value of \p a_sol in
     * [min(c,f0), max(c,f0)].
     *
     * setLevelBC must have been called on every level.  The coarse/fine
     * boundary values the operator holds become those of \p a_sol.
     *
     * \param a_sol Per-level solution (valid cells are used).
     * \return Number of ghost values (summed over ranks) with a weight below 1.
     */
    Long computeCFLimiter (const Vector<MF const*>& a_sol);

    /**
     * \brief Tighten the coarse/fine limiter weights so that they also bound
     * the ghost values of \p a_sol: each weight becomes the smaller of its
     * current value and the one computeCFLimiter would give.  Decreases of at
     * most 1e-6 are not made, so a return value of 0 means the operator is
     * unchanged.
     *
     * setLevelBC must have been called on every level.  The coarse/fine
     * boundary values the operator holds become those of \p a_sol.
     *
     * \param a_sol Per-level solution (valid cells are used).
     * \return Number of ghost values (summed over ranks) whose weight decreased.
     */
    Long tightenCFLimiter (const Vector<MF const*>& a_sol);

    //! Set the coarse/fine limiter weights back to 1 (operator unchanged).
    void resetCFLimiter ();

    //! How setCFLimiterWeights sets the limiter weights.
    enum struct CFLimiterMode {
        fresh,   //!< from the solution
        tighten, //!< min of the current weights and those from the solution
        keep,    //!< keep the weights, refresh the smoother weights
        reset    //!< all 1
    };

    /**
     * \brief Set the coarse/fine limiter weights and the matching smoother
     * weights (public because it contains a device lambda; use
     * computeCFLimiter, tightenCFLimiter or resetCFLimiter).
     *
     * \param a_sol Per-level solution (modes fresh and tighten only).
     * \param mode  How the weights are set.
     * \return Number of ghost values (summed over ranks) with a weight
     *         below 1, and the number whose weight decreased.
     */
    std::pair<Long,Long> setCFLimiterWeights (const Vector<MF const*>& a_sol,
                                              CFLimiterMode mode);

    /**
     * \brief Overwrite the coarse/fine ghost values of \p in with the limited
     * ones (public because it contains a device lambda).
     *
     * \param amrlev  AMR level (> 0), multigrid level 0.
     * \param in      Data whose ghost cells are filled.
     * \param bc_mode Homogeneous or inhomogeneous boundary values.
     * \param bndry   Boundary values for the inhomogeneous case.
     */
    void applyCFLimiter (int amrlev, MF& in, BCMode bc_mode,
                         const MLMGBndryT<MF>* bndry) const;
    /**
     * \brief Refresh stored correction BC data from coarse inputs.
     *
     * \param amrlev      AMR level index being refreshed.
     * \param crse_bcdata Coarse BC MultiFab copied into the correction cache.
     */
    void updateCorBC (int amrlev, const MF& crse_bcdata) const;

    /**
     * \brief Apply physical BCs (optionally skipping FillBoundary).
     *
     * \param amrlev AMR level index.
     * \param mglev  Multigrid level index.
     * \param in     MultiFab whose boundary values are updated.
     * \param bc_mode Boundary-condition interpretation (solution vs correction).
     * \param s_mode State interpretation (solution or correction).
     * \param bndry  Optional cached boundary data.
     * \param skip_fillboundary True to assume ghost cells already filled.
     */
    virtual void applyBC (int amrlev, int mglev, MF& in, BCMode bc_mode, StateMode s_mode,
                          const MLMGBndryT<MF>* bndry=nullptr, bool skip_fillboundary=false) const;

    //! Helper that builds a BoxArray for NSolve with boxes no larger than the requested \p grid_size.
    BoxArray makeNGrids (int grid_size) const;

    /**
     * \brief Restrict a fine-grid field onto its coarse counterpart.
     *
     * \param amrlev AMR level whose data are being restricted.
     * \param cmglev Multigrid level index on that AMR level.
     * \param crse   Destination MultiFab on the coarse level.
     * \param fine   Source MultiFab on the fine level.
     */
    void restriction (int amrlev, int cmglev, MF& crse, MF& fine) const override;

    /**
     * \brief Add the prolongation of coarse data onto the fine grid
     * (\p fine += prolong(\p crse)).
     *
     * \param amrlev AMR level index.
     * \param fmglev Multigrid level index within that AMR level.
     * \param fine   Destination fine-grid data (updated in place).
     * \param crse   Source coarse-grid data.
     */
    void interpolation (int amrlev, int fmglev, MF& fine, const MF& crse) const override;

    /**
     * \brief Overwrite fine data with the prolongation of coarse data
     * (\p fine = prolong(\p crse)).
     *
     * \param amrlev AMR level index.
     * \param fmglev Multigrid level index within that AMR level.
     * \param fine   Destination fine-grid data (overwritten in place).
     * \param crse   Source coarse-grid data (its ghost cells may be modified).
     */
    void interpAssign (int amrlev, int fmglev, MF& fine, MF& crse) const override;

    /**
     * \brief Prolong AMR-level data during FMG initialization.
     *
     * \param famrlev Fine AMR level receiving the data.
     * \param fine    Destination fine data.
     * \param crse    Source coarse data.
     * \param nghost  Requested grow cells (currently unused in this base
     *                implementation; overrides may use it).
     */
    void interpolationAmr (int famrlev, MF& fine, const MF& crse,
                                   IntVect const& nghost) const override;

    //! Components [scomp, scomp+ncomp) whose linear interpolation reads the
    //! coarse cells in the index range [lo, hi].
    struct InterpRange {
        int scomp;
        int ncomp;
        Dim3 lo;
        Dim3 hi;
    };

    /**
     * \brief The coarse cells that linear interpolation from the coarse
     * domain \p cdomain may read, grouped by component.
     *
     * The range ends at each Neumann or inhomogeneous Neumann domain face,
     * so the interpolation reflects the coarse data evenly across it (a
     * correction has zero normal derivative there). Across other faces it
     * reads the coarse ghost cells. Consecutive components with the same
     * range share a group; ranges are compactified if \p do_compactify is
     * true and there is a hidden direction.
     */
    [[nodiscard]] Vector<InterpRange> interpCoarseRanges (Box const& cdomain,
                                                          bool do_compactify = true) const;

    /**
     * \brief Average fine solution/RHS onto the next coarser AMR level.
     *
     * \param camrlev   Coarse AMR level to update.
     * \param crse_sol  Destination coarse solution.
     * \param crse_rhs  Destination coarse RHS.
     * \param fine_sol  Source fine solution.
     * \param fine_rhs  Source fine RHS.
     */
    void averageDownSolutionRHS (int camrlev, MF& crse_sol, MF& crse_rhs,
                                         const MF& fine_sol, const MF& fine_rhs) override;

    /**
     * \brief Apply the linear operator with boundary conditions.
     *
     * \param amrlev AMR level index.
     * \param mglev  Multigrid level index.
     * \param out    Destination array for A(in).
     * \param in     Input state.
     * \param bc_mode Boundary-condition mode (solution vs correction).
     * \param s_mode State interpretation (solution or correction).
     * \param bndry  Optional cached BC data (nullptr rebuilds on the fly).
     */
    void apply (int amrlev, int mglev, MF& out, MF& in, BCMode bc_mode,
                        StateMode s_mode, const MLMGBndryT<MF>* bndry=nullptr) const override;

    /**
     * \brief Compute `resid = b - A(in)` on the valid region, with boundary
     * conditions applied to `in` as in apply().
     *
     * The default calls apply() and subtracts.  An operator may override it
     * to compute the residual in a single pass.
     */
    virtual void applyResidual (int amrlev, int mglev, MF& resid, MF& in, const MF& b,
                                BCMode bc_mode, StateMode s_mode,
                                const MLMGBndryT<MF>* bndry=nullptr) const;
    /**
     * \brief Perform `niter` smoothing iterations on the supplied residual equation.
     *
     * \param amrlev AMR level index.
     * \param mglev  Multigrid level index.
     * \param sol    Correction updated in place.
     * \param rhs    Right-hand side for the current level.
     * \param skip_fillboundary True to assume ghost cells are already filled.
     * \param niter  Number of smoothing passes to execute.
     */
    void smooth (int amrlev, int mglev, MF& sol, const MF& rhs,
                 bool skip_fillboundary, int niter) const override;

    /**
     * \brief Compute the residual `resid = b - A(x)` using solution boundary data.
     *
     * \param amrlev      AMR level index.
     * \param resid       Residual MultiFab (output).
     * \param x           Solution MultiFab.
     * \param b           Right-hand side MultiFab.
     * \param crse_bcdata Optional coarse data used to populate coarse/fine BCs.
     */
    void solutionResidual (int amrlev, MF& resid, MF& x, const MF& b,
                                   const MF* crse_bcdata=nullptr) override;

    /**
     * \brief Ensure BC caches are ready for flux computations (e.g., getFluxes).
     *
     * \param amrlev      AMR level index.
     * \param crse_bcdata Optional coarse BC data applied during setup.
     */
    void prepareForFluxes (int amrlev, const MF* crse_bcdata = nullptr) override;

    /**
     * \brief Compute the correction residual with optional coarse data.
     *
     * \param amrlev      AMR level index.
     * \param mglev       Multigrid level index.
     * \param resid       Output residual.
     * \param x           Current correction.
     * \param b           Right-hand side.
     * \param bc_mode     Boundary-condition mode (usually homogeneous).
     * \param crse_bcdata Optional coarse data for physical BCs.
     */
    void correctionResidual (int amrlev, int mglev, MF& resid, MF& x, const MF& b,
                                     BCMode bc_mode, const MF* crse_bcdata=nullptr) final;

    /**
     * \brief Reflux fine-level fluxes into the coarse residual.
     *
     * The unnamed arguments are the coarse RHS, fine residual, and fine RHS
     * required by the MLLinOp interface; they are unused for cell-centered
     * ABec ops.  Assumes coarse solutions already have valid ghost cells
     * while fine solutions do not.
     *
     * \param crse_amrlev Coarse AMR level receiving refluxed updates.
     * \param res         Residual updated in place on the coarse level.
     * \param crse_sol    Coarse solution whose fluxes enter the reflux.
     * \param fine_sol    Fine solution that supplies the opposing fluxes.
     */
    void reflux (int crse_amrlev,
                         MF& res, const MF& crse_sol, const MF&,
                         MF&, MF& fine_sol, const MF&) const final;
    /**
     * \brief Compute face-centered fluxes from the supplied solution.
     *
     * \param amrlev AMR level index.
     * \param fluxes Destination arrays for each spatial direction.
     * \param sol    Solution whose gradient forms the flux.
     * \param loc    Geometric location (face centers or centroids).
     */
    void compFlux (int amrlev, const Array<MF*,AMREX_SPACEDIM>& fluxes,
                           MF& sol, Location loc) const override;
    /**
     * \brief Compute directional gradients of the solution.
     *
     * \param amrlev AMR level index.
     * \param grad   Destination gradient arrays per direction.
     * \param sol    Source solution.
     * \param loc    Location where gradients are evaluated.
     */
    void compGrad (int amrlev, const Array<MF*,AMREX_SPACEDIM>& grad,
                           MF& sol, Location loc) const override;

    /**
     * \brief Multiply the RHS by metric terms appropriate for curvilinear coordinates.
     *
     * \param amrlev AMR level index.
     * \param mglev  Multigrid level index.
     * \param rhs    Right-hand side updated in place.
     */
    void applyMetricTerm (int amrlev, int mglev, MF& rhs) const final;
    /**
     * \brief Remove metric scaling previously applied to the RHS.
     *
     * \param amrlev AMR level index.
     * \param mglev  Multigrid level index.
     * \param rhs    Right-hand side updated in place.
     */
    void unapplyMetricTerm (int amrlev, int mglev, MF& rhs) const final;
    /**
     * \brief Compute the average offset needed to enforce solvability constraints.
     *
     * \param amrlev AMR level index.
     * \param mglev  Multigrid level index.
     * \param rhs    Right-hand side used to evaluate the offset.
     * \return Per-component offsets.
     */
    Vector<RT> getSolvabilityOffset (int amrlev, int mglev,
                                             MF const& rhs) const override;
    /**
     * \brief Apply solvability offsets to the RHS (subtracting the average).
     *
     * \param amrlev AMR level index.
     * \param mglev  Multigrid level index.
     * \param rhs    Right-hand side updated in place.
     * \param offset Offsets returned by getSolvabilityOffset().
     */
    void fixSolvabilityByOffset (int amrlev, int mglev, MF& rhs,
                                         Vector<RT> const& offset) const override;

    //! Prepare multilevel metadata before MLMG iterates (coefficients, BC caches, etc.).
    void prepareForSolve () override;

    /**
     * \brief Dot product helper.
     *
     * \param amrlev AMR level index.
     * \param mglev  Multigrid level index.
     * \param x      First field.
     * \param y      Second field.
     * \param local  True to skip the MPI reduction.
     * \return Dot product.
     */
    RT xdoty (int amrlev, int mglev, const MF& x, const MF& y, bool local) const final;

    /**
     * \brief Dot product over the composite AMR hierarchy, excluding cells
     * covered by finer levels (used when the operator is a preconditioner).
     *
     * \param x Vector of MultiFabs (one per AMR level).
     * \param y Vector of MultiFabs (one per AMR level).
     * \param local True to skip the MPI reduction.
     * \return Dot product sum.
     */
    RT dotProductPrecond (Vector<MF const*> const& x, Vector<MF const*> const& y,
                          bool local = false) const final;

    /**
     * \brief L2 norm over the composite AMR hierarchy, excluding cells
     * covered by finer levels (used when the operator is a preconditioner).
     *
     * \param x Vector of MultiFabs (one per AMR level).
     * \return Resulting norm.
     */
    RT norm2Precond (Vector<MF const*> const& x) const final;

    virtual void Fapply (int amrlev, int mglev, MF& out, const MF& in) const = 0;
    virtual void Fsmooth (int amrlev, int mglev, MF& sol, const MF& rhs, int redblack) const = 0;
    virtual void FFlux (int amrlev, const MFIter& mfi,
                        const Array<FAB*,AMREX_SPACEDIM>& flux,
                        const FAB& sol, Location loc, int face_only=0) const = 0;

    /**
     * \brief Add the coarse/fine boundary fluxes of \p crse_sol on AMR level
     * \p crse_amrlev and of \p fine_sol on level \p crse_amrlev+1 to the
     * flux register used by reflux. The default calls FFlux box by box.
     */
    virtual void FFluxReg (int crse_amrlev, const MF& crse_sol, const MF& fine_sol) const;

    /**
     * \brief Optional hook for adding inhomogeneous Neumann contributions.
     *
     * Default implementation is a no-op; derived classes override if needed.  The
     * interface receives the AMR level, the face-centered gradient arrays, the
     * solution MultiFab, and a flag indicating whether beta coefficients
     * have already been applied to those gradients.
     */
    virtual void addInhomogNeumannFlux (int /*amrlev*/,
                                        const Array<MF*,AMREX_SPACEDIM>& /*grad*/,
                                        MF const& /*sol*/,
                                        bool /*mult_bcoef*/) const {}

    /**
     * \brief Infinity norm helper used by solvers and diagnostics.
     *
     * \param amrlev AMR level index.
     * \param mf     MultiFab to measure.
     * \param local  True to skip parallel reduction.
     */
    RT normInf (int amrlev, MF const& mf, bool local) const override;

    /**
     * \brief Average the solution hierarchy down (fine-to-coarse) and sync.
     *
     * \param sol Vector of MultiFabs spanning all AMR levels.
     */
    void averageDownAndSync (Vector<MF>& sol) const override;

    /**
     * \brief Average a residual from a fine AMR level to its coarse parent.
     *
     * \param clev Coarse level index to update.
     * \param cres Destination coarse residual.
     * \param fres Source fine residual.
     */
    void avgDownResAmr (int clev, MF& cres, MF const& fres) const override;

    //! Called when the operator starts being used as a preconditioner.
    void beginPrecondBC () override;
    //! Called when the operator stops being used as a preconditioner.
    void endPrecondBC () override;

    /// \cond DOXYGEN_IGNORE
    struct BCTL {
        BoundCond type;
        RT location;
    };
    /// \endcond

    Vector<std::unique_ptr<MF> > m_robin_bcval;

    /**
     * \brief Control how many cells the interpolation boundary stencil spans.
     *
     * \param w Half-width (in cells) for the interpolation boundary stencil.
     */
    void setInterpBndryHalfWidth (int w) {
        m_interpbndry_halfwidth = w;
        if constexpr (MLLinOpT<MF>::mixed_precision_capable) {
            if (this->m_sp_linop) {
                static_cast<MLCellLinOpT<fMultiFab>*>(this->m_sp_linop.get())->setInterpBndryHalfWidth(w);
            }
        }
    }

protected:
    void spCopySettings () override
    {
        MLLinOpT<MF>::spCopySettings();
        setGaussSeidel(m_use_gauss_seidel);
        setInterpBndryHalfWidth(m_interpbndry_halfwidth);
    }

    bool m_has_metric_term = false;

    Vector<std::unique_ptr<MLMGBndryT<MF>> >   m_bndry_sol;
    Vector<std::unique_ptr<BndryRegisterT<MF>> > m_crse_sol_br;

    Vector<std::unique_ptr<MLMGBndryT<MF>> > m_bndry_cor;
    Vector<std::unique_ptr<BndryRegisterT<MF>> > m_crse_cor_br;

    Vector<std::unique_ptr<MLMGBndryT<MF>> > m_bndry_sol_zero;

    // In case of agglomeration, coarse MG grids on amr level 0 are
    // not simply coarsened from fine MG grids.  So we need to build
    // bcond and bcloc for each MG level.
    using RealTuple = Array<RT,2*BL_SPACEDIM>;
    using BCTuple   = Array<BoundCond,2*BL_SPACEDIM>;
    /// \cond DOXYGEN_IGNORE
    class BndryCondLoc
    {
    public:
        BndryCondLoc (const BoxArray& ba, const DistributionMapping& dm, int ncomp);
        ~BndryCondLoc () {
            // Queued BC kernels may still read bctl_dv.
            if (Gpu::inNoSyncRegion()) { bctl_dv.free_async(); }
        }
        BndryCondLoc (BndryCondLoc const&) = delete;
        BndryCondLoc (BndryCondLoc &&) = delete;
        BndryCondLoc& operator= (BndryCondLoc const&) = delete;
        BndryCondLoc& operator= (BndryCondLoc &&) = delete;

        void setLOBndryConds (const Geometry& geom, const Real* dx,
                              const Vector<Array<BCType,AMREX_SPACEDIM> >& lobc,
                              const Vector<Array<BCType,AMREX_SPACEDIM> >& hibc,
                              IntVect const& ratio, const RealVect& interior_bloc,
                              const Array<Real,AMREX_SPACEDIM>& domain_bloc_lo,
                              const Array<Real,AMREX_SPACEDIM>& domain_bloc_hi,
                              LinOpBCType crse_fine_bc_type);

        const Vector<BCTuple>& bndryConds (const MFIter& mfi) const noexcept {
            return bcond[mfi];
        }
        const Vector<RealTuple>& bndryLocs (const MFIter& mfi) const noexcept {
            return bcloc[mfi];
        }
        const BCTuple& bndryConds (const MFIter& mfi, int icomp) const noexcept {
            return bcond[mfi][icomp];
        }
        const RealTuple& bndryLocs (const MFIter& mfi, int icomp) const noexcept {
            return bcloc[mfi][icomp];
        }
        GpuArray<BCTL,2*AMREX_SPACEDIM> const* getBCTLPtr (const MFIter& mfi) const noexcept {
            return bctl[mfi];
        }
        //! Device array of all local boxes, indexed by local box index * ncomp + component.
        GpuArray<BCTL,2*AMREX_SPACEDIM> const* getBCTLDevicePtr () const noexcept {
            return bctl_dv.data();
        }
    private:
        LayoutData<Vector<BCTuple> >   bcond;
        LayoutData<Vector<RealTuple> > bcloc;
        LayoutData<GpuArray<BCTL,2*AMREX_SPACEDIM>*> bctl;
        Gpu::DeviceVector<GpuArray<BCTL,2*AMREX_SPACEDIM> > bctl_dv;
        int m_ncomp;
    };
    /// \endcond
    Vector<Vector<std::unique_ptr<BndryCondLoc> > > m_bcondloc;

    // used to save interpolation coefficients of the first interior cells
    mutable Vector<Vector<BndryRegisterT<MF>> > m_undrrelxr;

    // coarse/fine limiter: weights theta of the high-order ghost values
    bool m_cf_limit = false;
    Vector<std::unique_ptr<BndryRegisterT<MF>>> m_cf_theta;

    // boundary cell flags for covered, not_covered, outside_domain
    Vector<Vector<Array<MultiMask,2*AMREX_SPACEDIM> > > m_maskvals;

    Vector<std::unique_ptr<iMultiFab> > m_norm_fine_mask;

    mutable Vector<YAFluxRegisterT<MF>> m_fluxreg;

    bool m_use_gauss_seidel = true; // use red-black Gauss-Seidel by default

private:

    void defineAuxData ();
    void defineBC ();

    void computeVolInv () const;
    mutable Vector<Vector<RT> > m_volinv; // used by solvability fix

    int m_interpbndry_halfwidth = 2;

    mutable Vector<Vector<TagVector<MLMGABCTag<RT>>>> m_bc_tags;
};

/// \cond DOXYGEN_IGNORE

template <typename T>
struct MLMGABCTag {
    Array4<int const> mask;
    T bcloc;
    Box bx;
    BoundCond bctype;
    int blen;
    int comp;
    Orientation face;
    int local_index;

    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    Box const& box() const noexcept { return bx; }
};

template <typename T>
struct MLMGPSTag {
    Array4<T> flo;
    Array4<T> fhi;
    Array4<int const> mlo;
    Array4<int const> mhi;
    T bcllo;
    T bclhi;
    Box bx;
    BoundCond bctlo;
    BoundCond bcthi;
    int blen;
    int comp;
    int dir;

    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    Box const& box() const noexcept { return bx; }
};

#ifdef AMREX_USE_EB
template <typename T>
struct MLMGPSEBTag {
    Array4<T> flo;
    Array4<T> fhi;
    Array4<T const> ap;
    Array4<int const> mlo;
    Array4<int const> mhi;
    T bcllo;
    T bclhi;
    Box bx;
    BoundCond bctlo;
    BoundCond bcthi;
    int blen;
    int comp;
    int dir;

    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    Box const& box() const noexcept { return bx; }
};
#endif

template <typename MF>
MLCellLinOpT<MF>::BndryCondLoc::BndryCondLoc (const BoxArray& ba,
                                              const DistributionMapping& dm,
                                              int ncomp)
    : bcond(ba, dm),
      bcloc(ba, dm),
      bctl(ba, dm),
      bctl_dv(bctl.local_size()*ncomp),
      m_ncomp(ncomp)
{
    auto* dp = bctl_dv.data();
    for (MFIter mfi(bcloc); mfi.isValid(); ++mfi) {
        bcond[mfi].resize(ncomp);
        bcloc[mfi].resize(ncomp);
        bctl[mfi] = dp;
        dp += ncomp;
    }
}

template <typename MF>
void
MLCellLinOpT<MF>::BndryCondLoc::
setLOBndryConds (const Geometry& geom, const Real* dx,
                 const Vector<Array<BCType,AMREX_SPACEDIM> >& lobc,
                 const Vector<Array<BCType,AMREX_SPACEDIM> >& hibc,
                 IntVect const& ratio, const RealVect& interior_bloc,
                 const Array<Real,AMREX_SPACEDIM>& domain_bloc_lo,
                 const Array<Real,AMREX_SPACEDIM>& domain_bloc_hi,
                 LinOpBCType crse_fine_bc_type)
{
    [[maybe_unused]] Gpu::SyncAtExitOnly sync_at_exit{};

    const Box& domain = geom.Domain();

#ifdef AMREX_USE_OMP
#pragma omp parallel
#endif
    for (MFIter mfi(bcloc); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.validbox();
        for (int icomp = 0; icomp < m_ncomp; ++icomp) {
            RealTuple & bloc  = bcloc[mfi][icomp];
            BCTuple   & bctag = bcond[mfi][icomp];
            MLMGBndryT<MF>::setBoxBC(bloc, bctag, bx, domain,
                                     lobc[icomp], hibc[icomp],
                                     dx, ratio, interior_bloc,
                                     domain_bloc_lo, domain_bloc_hi,
                                     geom.isPeriodicArray(),
                                     crse_fine_bc_type);
        }
    }

    Gpu::PinnedVector<GpuArray<BCTL,2*AMREX_SPACEDIM> > hv;
    hv.reserve(bctl_dv.size());
    for (MFIter mfi(bctl); mfi.isValid(); ++mfi)
    {
        for (int icomp = 0; icomp < m_ncomp; ++icomp) {
            GpuArray<BCTL,2*AMREX_SPACEDIM> tmp;
            for (int m = 0; m < 2*AMREX_SPACEDIM; ++m) {
                tmp[m].type = bcond[mfi][icomp][m];
                tmp[m].location = bcloc[mfi][icomp][m];
            }
            hv.push_back(std::move(tmp));
        }
    }
    Gpu::copyAsync(Gpu::hostToDevice, hv.begin(), hv.end(), bctl_dv.begin());
    hv.free_async(); // the copy may still read it
}

/// \endcond

template <typename MF>
MLCellLinOpT<MF>::MLCellLinOpT ()
{
    this->m_ixtype = IntVect::TheCellVector();
}

template <typename MF>
void
MLCellLinOpT<MF>::define (const Vector<Geometry>& a_geom,
                          const Vector<BoxArray>& a_grids,
                          const Vector<DistributionMapping>& a_dmap,
                          const LPInfo& a_info,
                          const Vector<FabFactory<FAB> const*>& a_factory)
{
    // defineAuxData needs all MG levels, which a deferred hierarchy lacks.
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!this->supportsAnisotropicCoarsening(),
        "MLCellLinOp: anisotropic coarsening is not supported");
    MLLinOpT<MF>::define(a_geom, a_grids, a_dmap, a_info, a_factory);
    defineAuxData();
    defineBC();
}

template <typename MF>
void
MLCellLinOpT<MF>::defineAuxData ()
{
    BL_PROFILE("MLCellLinOp::defineAuxData()");

    // A re-define starts from empty registers and masks.
    m_undrrelxr.clear();
    m_maskvals.clear();
    m_volinv.clear();

    m_undrrelxr.resize(this->m_num_amr_levels);
    m_maskvals.resize(this->m_num_amr_levels);
    m_fluxreg.resize(this->m_num_amr_levels-1);
    m_norm_fine_mask.resize(this->m_num_amr_levels-1);
    m_bc_tags.resize(this->m_num_amr_levels);

    const int ncomp = this->getNComp();

    for (int amrlev = 0; amrlev < this->m_num_amr_levels; ++amrlev)
    {
        m_undrrelxr[amrlev].resize(this->m_num_mg_levels[amrlev]);
        m_bc_tags[amrlev].resize(this->m_num_mg_levels[amrlev]);
        for (int mglev = 0; mglev < this->m_num_mg_levels[amrlev]; ++mglev)
        {
            m_undrrelxr[amrlev][mglev].define(this->m_grids[amrlev][mglev],
                                              this->m_dmap[amrlev][mglev],
                                              1, 0, 0, ncomp);
        }
    }

    for (int amrlev = 0; amrlev < this->m_num_amr_levels; ++amrlev)
    {
        m_maskvals[amrlev].resize(this->m_num_mg_levels[amrlev]);
        for (int mglev = 0; mglev < this->m_num_mg_levels[amrlev]; ++mglev)
        {
            for (OrientationIter oitr; oitr; ++oitr)
            {
                const Orientation face = oitr();
                const int ngrow = 1;
                const int extent = this->isCrossStencil() ? 0 : 1; // extend to corners
                m_maskvals[amrlev][mglev][face].define(this->m_grids[amrlev][mglev],
                                                       this->m_dmap[amrlev][mglev],
                                                       this->m_geom[amrlev][mglev],
                                                       face, 0, ngrow, extent, 1, true);
            }
        }
    }

    for (int amrlev = 0; amrlev < this->m_num_amr_levels-1; ++amrlev)
    {
        const IntVect ratio{this->AMRRefRatioVect(amrlev)};
        m_fluxreg[amrlev].define(this->m_grids[amrlev+1][0],
                                 this->m_grids[amrlev][0],
                                 this->m_dmap[amrlev+1][0],
                                 this->m_dmap[amrlev][0],
                                 this->m_geom[amrlev+1][0],
                                 this->m_geom[amrlev][0],
                                 ratio, amrlev+1, ncomp);
        m_fluxreg[amrlev].setDeterministic(this->info.deterministic);
        m_norm_fine_mask[amrlev] = std::make_unique<iMultiFab>
            (makeFineMask(this->m_grids[amrlev][0], this->m_dmap[amrlev][0],
                          this->m_grids[amrlev+1][0],
                          ratio, 1, 0));
    }

#if (AMREX_SPACEDIM != 3)
    m_has_metric_term = !this->m_geom[0][0].IsCartesian() && this->info.has_metric_term;
#endif
}

template <typename MF>
void
MLCellLinOpT<MF>::defineBC ()
{
    BL_PROFILE("MLCellLinOp::defineBC()");

    const int ncomp = this->getNComp();

    // Built on demand; a re-define starts without them.
    m_bndry_sol_zero.clear();
    m_crse_sol_br.clear();

    m_bndry_sol.resize(this->m_num_amr_levels);
    m_crse_sol_br.resize(this->m_num_amr_levels);

    m_bndry_cor.resize(this->m_num_amr_levels);
    m_crse_cor_br.resize(this->m_num_amr_levels);

    m_robin_bcval.resize(this->m_num_amr_levels);

    for (int amrlev = 0; amrlev < this->m_num_amr_levels; ++amrlev)
    {
        m_bndry_sol[amrlev] = std::make_unique<MLMGBndryT<MF>>(this->m_grids[amrlev][0],
                                                               this->m_dmap[amrlev][0],
                                                               ncomp,
                                                               this->m_geom[amrlev][0]);
    }

    for (int amrlev = 1; amrlev < this->m_num_amr_levels; ++amrlev)
    {
        const int in_rad = 0;
        const int out_rad = 1;
        const int extent_rad = 2;
        const IntVect crse_ratio = this->AMRRefRatioVect(amrlev-1);
        BoxArray cba = this->m_grids[amrlev][0];
        cba.coarsen(crse_ratio);
        m_crse_sol_br[amrlev] = std::make_unique<BndryRegisterT<MF>>
            (cba, this->m_dmap[amrlev][0], in_rad, out_rad, extent_rad, ncomp);
    }

    for (int amrlev = 1; amrlev < this->m_num_amr_levels; ++amrlev)
    {
        const int in_rad = 0;
        const int out_rad = 1;
        const int extent_rad = 2;
        const IntVect crse_ratio = this->AMRRefRatioVect(amrlev-1);
        BoxArray cba = this->m_grids[amrlev][0];
        cba.coarsen(crse_ratio);
        m_crse_cor_br[amrlev] = std::make_unique<BndryRegisterT<MF>>
            (cba, this->m_dmap[amrlev][0], in_rad, out_rad, extent_rad, ncomp);
        m_crse_cor_br[amrlev]->setVal(RT(0.0));
    }

    // This has be to done after m_crse_cor_br is defined.
    for (int amrlev = 1; amrlev < this->m_num_amr_levels; ++amrlev)
    {
        m_bndry_cor[amrlev] = std::make_unique<MLMGBndryT<MF>>
            (this->m_grids[amrlev][0], this->m_dmap[amrlev][0], ncomp, this->m_geom[amrlev][0]);
        MF bc_data(this->m_grids[amrlev][0], this->m_dmap[amrlev][0], ncomp, 1);
        bc_data.setVal(0.0);

        m_bndry_cor[amrlev]->setBndryValues(*m_crse_cor_br[amrlev], 0, bc_data, 0, 0, ncomp,
                                            this->AMRRefRatioVect(amrlev-1),
                                            InterpBndryDataT<MF>::IBD_max_order_DEF,
                                            m_interpbndry_halfwidth);

        Vector<Array<LinOpBCType,AMREX_SPACEDIM> > bclohi
            (ncomp,Array<LinOpBCType,AMREX_SPACEDIM>{{AMREX_D_DECL(BCType::Dirichlet,
                                                                   BCType::Dirichlet,
                                                                   BCType::Dirichlet)}});
        m_bndry_cor[amrlev]->setLOBndryConds(bclohi, bclohi, this->AMRRefRatioVect(amrlev-1), RealVect{});
    }

    m_bcondloc.resize(this->m_num_amr_levels);
    for (int amrlev = 0; amrlev < this->m_num_amr_levels; ++amrlev)
    {
        m_bcondloc[amrlev].resize(this->m_num_mg_levels[amrlev]);
        for (int mglev = 0; mglev < this->m_num_mg_levels[amrlev]; ++mglev)
        {
            m_bcondloc[amrlev][mglev] = std::make_unique<BndryCondLoc>(this->m_grids[amrlev][mglev],
                                                                       this->m_dmap[amrlev][mglev],
                                                                       ncomp);
        }
    }
}

template <typename MF>
void
MLCellLinOpT<MF>::setLevelBC (int amrlev, const MF* a_levelbcdata, const MF* robinbc_a,
                              const MF* robinbc_b, const MF* robinbc_f)
{
    [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};
    BL_PROFILE("MLCellLinOp::setLevelBC()");

    AMREX_ALWAYS_ASSERT(amrlev >= 0 && amrlev < this->m_num_amr_levels);

    const int ncomp = this->getNComp();

    // The single precision copy solves the correction equation: homogeneous
    // BC, Robin a and b with f = 0.
    if (this->m_sp_linop && !this->m_precond_mode) {
        if (this->hasRobinBC()) {
            AMREX_ASSERT(robinbc_a != nullptr && robinbc_b != nullptr);
            fMultiFab ra(robinbc_a->boxArray(), robinbc_a->DistributionMap(),
                         robinbc_a->nComp(), robinbc_a->nGrowVect());
            fMultiFab rb(robinbc_b->boxArray(), robinbc_b->DistributionMap(),
                         robinbc_b->nComp(), robinbc_b->nGrowVect());
            fMultiFab rf(robinbc_b->boxArray(), robinbc_b->DistributionMap(),
                         robinbc_b->nComp(), robinbc_b->nGrowVect());
            ra.LocalCopy(*robinbc_a, 0, 0, ra.nComp(), ra.nGrowVect());
            rb.LocalCopy(*robinbc_b, 0, 0, rb.nComp(), rb.nGrowVect());
            if (this->m_sp_length_scale != Real(1.0)) { // b multiplies a derivative
                auto const lambda = static_cast<float>(this->m_sp_length_scale);
                for (MFIter mfi(rb); mfi.isValid(); ++mfi) { // the data are in the ghost cells
                    rb[mfi].template mult<RunOn::Device>(lambda, rb[mfi].box(), 0, rb.nComp());
                }
            }
            rf.setVal(0.0F);
            this->m_sp_linop->setLevelBC(amrlev, nullptr, &ra, &rb, &rf);
        } else {
            this->m_sp_linop->setLevelBC(amrlev, nullptr);
        }
    }

    MF zero;
    IntVect ng(1);
    if (this->hasHiddenDimension()) { ng[this->hiddenDirection()] = 0; }
    if (a_levelbcdata == nullptr) {
        zero.define(this->m_grids[amrlev][0], this->m_dmap[amrlev][0], ncomp, ng);
        zero.setVal(RT(0.0));
    } else {
        AMREX_ALWAYS_ASSERT(a_levelbcdata->nGrowVect().allGE(ng));
    }
    const MF& bcdata = (a_levelbcdata == nullptr) ? zero : *a_levelbcdata;

    IntVect br_ref_ratio(-1);

    if (amrlev == 0)
    {
        if (this->needsCoarseDataForBC())
        {
            // AMREX_ALWAYS_ASSERT(!this->hasHiddenDimension());
            if (this->hasHiddenDimension()) {
                int hidden_dir = this->hiddenDirection();
                AMREX_ALWAYS_ASSERT(this->m_coarse_data_crse_ratio[hidden_dir] == 1);
            }
            br_ref_ratio = this->m_coarse_data_crse_ratio.allGT(0) ? this->m_coarse_data_crse_ratio : IntVect(2);
            if (this->m_crse_sol_br[amrlev] == nullptr && br_ref_ratio.allGT(0))
            {
                const int in_rad = 0;
                const int out_rad = 1;
                const int extent_rad = 2;
                const IntVect crse_ratio = br_ref_ratio;
                BoxArray cba = this->m_grids[amrlev][0];
                cba.coarsen(crse_ratio);
                this->m_crse_sol_br[amrlev] = std::make_unique<BndryRegisterT<MF>>
                    (cba, this->m_dmap[amrlev][0], in_rad, out_rad, extent_rad, ncomp);
            }
            if (this->m_coarse_data_for_bc != nullptr) {
                AMREX_ALWAYS_ASSERT(this->m_coarse_data_crse_ratio.allGT(0));
                const Box& cbx = amrex::coarsen(this->m_geom[0][0].Domain(), this->m_coarse_data_crse_ratio);
                this->m_crse_sol_br[amrlev]->copyFrom(*(this->m_coarse_data_for_bc), 0, 0, 0, ncomp,
                                                this->m_geom[0][0].periodicity(cbx));
            } else {
                this->m_crse_sol_br[amrlev]->setVal(RT(0.0));
            }
            this->m_bndry_sol[amrlev]->setBndryValues(*(this->m_crse_sol_br[amrlev]), 0,
                                                bcdata, 0, 0, ncomp, br_ref_ratio,
                                                InterpBndryDataT<MF>::IBD_max_order_DEF,
                                                this->m_interpbndry_halfwidth);
            br_ref_ratio = this->m_coarse_data_crse_ratio;
        }
        else
        {
            this->m_bndry_sol[amrlev]->setPhysBndryValues(bcdata,0,0,ncomp);
            br_ref_ratio = IntVect(1);
        }
    }
    else
    {
        this->m_bndry_sol[amrlev]->setPhysBndryValues(bcdata,0,0,ncomp);
        br_ref_ratio = this->AMRRefRatioVect(amrlev-1);
    }

    auto crse_fine_bc_type = (amrlev == 0) ? this->m_coarse_fine_bc_type : LinOpBCType::Dirichlet;
    this->m_bndry_sol[amrlev]->setLOBndryConds(this->m_lobc, this->m_hibc, br_ref_ratio,
                                         this->m_coarse_bc_loc, crse_fine_bc_type);

    const Real* dx = this->m_geom[amrlev][0].CellSize();
    for (int mglev = 0; mglev < this->m_num_mg_levels[amrlev]; ++mglev)
    {
        this->m_bcondloc[amrlev][mglev]->setLOBndryConds(this->m_geom[amrlev][mglev], dx,
                                                   this->m_lobc, this->m_hibc,
                                                   br_ref_ratio, this->m_coarse_bc_loc,
                                                   this->m_domain_bloc_lo, this->m_domain_bloc_hi,
                                                   crse_fine_bc_type);
        m_bc_tags[amrlev][mglev].undefine();
    }

    // In precond mode beginPrecondBC calls this with null Robin data; keep
    // the user's a, b and f rather than dereferencing the null pointers.
    if (this->hasRobinBC() && !this->m_precond_mode) {
        AMREX_ASSERT(robinbc_a != nullptr && robinbc_b != nullptr && robinbc_f != nullptr);
        this->m_robin_bcval[amrlev] = std::make_unique<MF>(this->m_grids[amrlev][0],
                                                     this->m_dmap[amrlev][0],
                                                     ncomp*3, 1);
        const Box& domain = this->m_geom[amrlev][0].Domain();
        MFItInfo mfi_info;
        if (Gpu::notInLaunchRegion()) { mfi_info.SetDynamic(true); }
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(*(this->m_robin_bcval[amrlev]), mfi_info); mfi.isValid(); ++mfi) {
            Box const& vbx = mfi.validbox();
            Array4<RT const> const& ra = robinbc_a->const_array(mfi);
            Array4<RT const> const& rb = robinbc_b->const_array(mfi);
            Array4<RT const> const& rf = robinbc_f->const_array(mfi);
            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                const Box& blo = amrex::adjCellLo(vbx, idim);
                const Box& bhi = amrex::adjCellHi(vbx, idim);
                bool outside_domain_lo = !(domain.contains(blo));
                bool outside_domain_hi = !(domain.contains(bhi));
                if ((!outside_domain_lo) && (!outside_domain_hi)) { continue; }
                for (int icomp = 0; icomp < ncomp; ++icomp) {
                    Array4<RT> const& rbc = (*(this->m_robin_bcval[amrlev]))[mfi].array(icomp*3);
                    if (this->m_lobc_orig[icomp][idim] == LinOpBCType::Robin && outside_domain_lo)
                    {
                        AMREX_HOST_DEVICE_PARALLEL_FOR_3D(blo, i, j, k,
                        {
                            rbc(i,j,k,0) = ra(i,j,k,icomp);
                            rbc(i,j,k,1) = rb(i,j,k,icomp);
                            rbc(i,j,k,2) = rf(i,j,k,icomp);
                        });
                    }
                    if (this->m_hibc_orig[icomp][idim] == LinOpBCType::Robin && outside_domain_hi)
                    {
                        AMREX_HOST_DEVICE_PARALLEL_FOR_3D(bhi, i, j, k,
                        {
                            rbc(i,j,k,0) = ra(i,j,k,icomp);
                            rbc(i,j,k,1) = rb(i,j,k,icomp);
                            rbc(i,j,k,2) = rf(i,j,k,icomp);
                        });
                    }
                }
            }
        }
    }
}

template <typename MF>
void
MLCellLinOpT<MF>::update ()
{
    if (MLLinOpT<MF>::needsUpdate()) { MLLinOpT<MF>::update(); }
}

template <typename MF>
void
MLCellLinOpT<MF>::updateSolBC (int amrlev, const MF& crse_bcdata) const
{
    BL_PROFILE("MLCellLinOp::updateSolBC()");

    AMREX_ALWAYS_ASSERT(amrlev > 0);
    const int ncomp = this->getNComp();
    m_crse_sol_br[amrlev]->copyFrom(crse_bcdata, 0, 0, 0, ncomp,
                                    this->m_geom[amrlev-1][0].periodicity());
    m_bndry_sol[amrlev]->updateBndryValues(*m_crse_sol_br[amrlev], 0, 0, ncomp,
                                           this->AMRRefRatioVect(amrlev-1),
                                           InterpBndryDataT<MF>::IBD_max_order_DEF,
                                           m_interpbndry_halfwidth);
}

template <typename MF>
void
MLCellLinOpT<MF>::updateCorBC (int amrlev, const MF& crse_bcdata) const
{
    BL_PROFILE("MLCellLinOp::updateCorBC()");
    AMREX_ALWAYS_ASSERT(amrlev > 0);
    const int ncomp = this->getNComp();
    m_crse_cor_br[amrlev]->copyFrom(crse_bcdata, 0, 0, 0, ncomp,
                                    this->m_geom[amrlev-1][0].periodicity());
    m_bndry_cor[amrlev]->updateBndryValues(*m_crse_cor_br[amrlev], 0, 0, ncomp,
                                           this->AMRRefRatioVect(amrlev-1),
                                           InterpBndryDataT<MF>::IBD_max_order_DEF,
                                           m_interpbndry_halfwidth);
}

template <typename MF>
void
MLCellLinOpT<MF>::applyBC (int amrlev, int mglev, MF& in, BCMode bc_mode, StateMode,
                           const MLMGBndryT<MF>* bndry, bool skip_fillboundary) const
{
    BL_PROFILE("MLCellLinOp::applyBC()");
    // No coarsened boundary values, cannot apply inhomog at mglev>0.
    BL_ASSERT(mglev == 0 || bc_mode == BCMode::Homogeneous);
    BL_ASSERT(bndry != nullptr || bc_mode == BCMode::Homogeneous);

    const int ncomp = this->getNComp();
    const int cross = isCrossStencil();
    const int tensorop = isTensorOp();
    if (!skip_fillboundary) {
        in.FillBoundary(0, ncomp, this->m_geom[amrlev][mglev].periodicity(), cross);
    }

    int flagbc = bc_mode == BCMode::Inhomogeneous;
    const int imaxorder = this->maxorder;

    const Real* dxinv = this->m_geom[amrlev][mglev].InvCellSize();
    const RT dxi = static_cast<RT>(dxinv[0]);
    const RT dyi = (AMREX_SPACEDIM >= 2) ? static_cast<RT>(dxinv[1]) : RT(1.0);
    const RT dzi = (AMREX_SPACEDIM == 3) ? static_cast<RT>(dxinv[2]) : RT(1.0);

    const auto& maskvals = m_maskvals[amrlev][mglev];
    const auto& bcondloc = *m_bcondloc[amrlev][mglev];

    FAB foofab(Box::TheUnitBox(),ncomp);
    const auto& foo = foofab.const_array();

    MFItInfo mfi_info;
    if (Gpu::notInLaunchRegion()) { mfi_info.SetDynamic(true); }

    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(cross || tensorop || Gpu::notInLaunchRegion(),
                                     "non-cross stencil not support for gpu");

    const int hidden_direction = this->hiddenDirection();

#ifdef AMREX_USE_GPU
    if ((cross || tensorop) && Gpu::inLaunchRegion())
    {
        if (! m_bc_tags[amrlev][mglev].is_defined()) {
            Vector<MLMGABCTag<RT>> tags;
            tags.reserve(in.local_size()*2*AMREX_SPACEDIM*ncomp);
            for (MFIter mfi(in, MFItInfo().DisableDeviceSync()); mfi.isValid(); ++mfi) {
                const Box& vbx = mfi.validbox();
                const auto & bdlv = bcondloc.bndryLocs(mfi);
                const auto & bdcv = bcondloc.bndryConds(mfi);

                const int local_index = mfi.LocalIndex();

                for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                    if (idim != hidden_direction) {
                        const Orientation olo(idim,Orientation::low);
                        const Orientation ohi(idim,Orientation::high);
                        for (int icomp = 0; icomp < ncomp; ++icomp) {
                            tags.emplace_back(MLMGABCTag<RT>{
                                maskvals[olo].const_array(mfi),
                                bdlv[icomp][olo],
                                amrex::adjCell(vbx,olo),
                                bdcv[icomp][olo], vbx.length(idim),
                                icomp, olo, local_index
                            });
                            tags.emplace_back(MLMGABCTag<RT>{
                                maskvals[ohi].const_array(mfi),
                                bdlv[icomp][ohi],
                                amrex::adjCell(vbx,ohi),
                                bdcv[icomp][ohi], vbx.length(idim),
                                icomp, ohi, local_index
                            });
                        }
                    }
                }
            }
            m_bc_tags[amrlev][mglev].define(tags);
        }

        MultiArray4<RT const> foo_ma;
        Array<MultiArray4<RT const>, 2*AMREX_SPACEDIM> bndry_arrays;
        for (OrientationIter oit; oit; ++oit) {
            const Orientation ori = oit();
            bndry_arrays[ori] = (bndry != nullptr) ?
                bndry->bndryValues(ori).arrays() : foo_ma;
        }

        auto inma = in.arrays();
        ParallelFor(m_bc_tags[amrlev][mglev],
        [=] AMREX_GPU_DEVICE (int i, int j, int k, MLMGABCTag<RT> const& tag) noexcept
        {
            const auto& bcval = bndry_arrays[tag.face][tag.local_index];
            const int side = tag.face.faceDir();
            if (tag.face.coordDir() == 0) {
                mllinop_apply_bc_x(side, i, j, k, tag.blen, inma[tag.local_index],
                                   tag.mask, tag.bctype, tag.bcloc, bcval,
                                   imaxorder, dxi, flagbc, tag.comp);
            }
#if (AMREX_SPACEDIM > 1)
            else
#if (AMREX_SPACEDIM > 2)
            if (tag.face.coordDir() == 1)
#endif
            {
                mllinop_apply_bc_y(side, i, j, k, tag.blen, inma[tag.local_index],
                                   tag.mask, tag.bctype, tag.bcloc, bcval,
                                   imaxorder, dyi, flagbc, tag.comp);
            }
#if (AMREX_SPACEDIM > 2)
            else {
                mllinop_apply_bc_z(side, i, j, k, tag.blen, inma[tag.local_index],
                                   tag.mask, tag.bctype, tag.bcloc, bcval,
                                   imaxorder, dzi, flagbc, tag.comp);
            }
#endif
#endif
        });
    } else
#endif
    if (cross || tensorop)
    {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(in, mfi_info); mfi.isValid(); ++mfi)
        {
            const Box& vbx   = mfi.validbox();
            const auto& iofab = in.array(mfi);

            const auto & bdlv = bcondloc.bndryLocs(mfi);
            const auto & bdcv = bcondloc.bndryConds(mfi);

            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim)
            {
                if (hidden_direction == idim) { continue; }
                const Orientation olo(idim,Orientation::low);
                const Orientation ohi(idim,Orientation::high);
                const Box blo = amrex::adjCellLo(vbx, idim);
                const Box bhi = amrex::adjCellHi(vbx, idim);
                const int blen = vbx.length(idim);
                const auto& mlo = maskvals[olo].array(mfi);
                const auto& mhi = maskvals[ohi].array(mfi);
                const auto& bvlo = (bndry != nullptr) ? bndry->bndryValues(olo).const_array(mfi) : foo;
                const auto& bvhi = (bndry != nullptr) ? bndry->bndryValues(ohi).const_array(mfi) : foo;
                for (int icomp = 0; icomp < ncomp; ++icomp) {
                    const BoundCond bctlo = bdcv[icomp][olo];
                    const BoundCond bcthi = bdcv[icomp][ohi];
                    const RT bcllo = bdlv[icomp][olo];
                    const RT bclhi = bdlv[icomp][ohi];
                    if (idim == 0) {
                        mllinop_apply_bc_x(0, blo, blen, iofab, mlo,
                                           bctlo, bcllo, bvlo,
                                           imaxorder, dxi, flagbc, icomp);
                        mllinop_apply_bc_x(1, bhi, blen, iofab, mhi,
                                           bcthi, bclhi, bvhi,
                                           imaxorder, dxi, flagbc, icomp);
                    } else if (idim == 1) {
                        mllinop_apply_bc_y(0, blo, blen, iofab, mlo,
                                           bctlo, bcllo, bvlo,
                                           imaxorder, dyi, flagbc, icomp);
                        mllinop_apply_bc_y(1, bhi, blen, iofab, mhi,
                                           bcthi, bclhi, bvhi,
                                           imaxorder, dyi, flagbc, icomp);
                    } else {
                        mllinop_apply_bc_z(0, blo, blen, iofab, mlo,
                                           bctlo, bcllo, bvlo,
                                           imaxorder, dzi, flagbc, icomp);
                        mllinop_apply_bc_z(1, bhi, blen, iofab, mhi,
                                           bcthi, bclhi, bvhi,
                                           imaxorder, dzi, flagbc, icomp);
                    }
                }
            }
        }
    }
    else
    {
#ifdef BL_NO_FORT
        amrex::Abort("amrex_mllinop_apply_bc not available when BL_NO_FORT=TRUE");
#else
        if constexpr (std::is_same_v<Real,RT>) {
#ifdef AMREX_USE_OMP
#pragma omp parallel
#endif
            for (MFIter mfi(in, mfi_info); mfi.isValid(); ++mfi)
            {
                const Box& vbx   = mfi.validbox();

                const auto & bdlv = bcondloc.bndryLocs(mfi);
                const auto & bdcv = bcondloc.bndryConds(mfi);

                const RealTuple & bdl = bdlv[0];
                const BCTuple   & bdc = bdcv[0];

                for (OrientationIter oitr; oitr; ++oitr)
                {
                    const Orientation ori = oitr();

                    int cdr = ori;
                    RT  bcl = bdl[ori];
                    int bct = bdc[ori];

                    const auto& fsfab = (bndry != nullptr) ? bndry->bndryValues(ori)[mfi] : foofab;

                    const Mask& m = maskvals[ori][mfi];

                    amrex_mllinop_apply_bc(BL_TO_FORTRAN_BOX(vbx),
                                           BL_TO_FORTRAN_ANYD(in[mfi]),
                                           BL_TO_FORTRAN_ANYD(m),
                                           cdr, bct, bcl,
                                           BL_TO_FORTRAN_ANYD(fsfab),
                                           imaxorder, dxinv, flagbc, ncomp, cross);
                }
            }
        } else {
            amrex::Abort("Not supported");
        }
#endif
    }

    if (m_cf_limit && amrlev > 0 && mglev == 0) {
        applyCFLimiter(amrlev, in, bc_mode, bndry);
    }
}

namespace detail {
// Ghost-cell weights at -1/2 for the points {-bcl_dxi, 1/2, 3/2, 5/2}, nx points
template <typename RT>
void mlcell_cf_ghost_coef (RT bcl_dxi, int nx, GpuArray<RT,4>& coef)
{
    GpuArray<RT,4> x{{-bcl_dxi, RT(0.5), RT(1.5), RT(2.5)}};
    for (auto& c : coef) { c = RT(0.0); }
    poly_interp_coeff(-RT(0.5), x.data(), nx, coef.data());
}
// Is this face of the valid box a coarse/fine (not a physical) boundary?
inline bool mlcell_cf_face (Box const& vbx, Orientation ori, Box const& domain,
                            GpuArray<int,AMREX_SPACEDIM> const& is_periodic)
{
    const int idim = ori.coordDir();
    const bool at_domain = ori.isLow() ? vbx.smallEnd(idim) == domain.smallEnd(idim)
                                       : vbx.bigEnd(idim)   == domain.bigEnd(idim);
    return !(at_domain && !is_periodic[idim]);
}
}

template <typename MF>
void
MLCellLinOpT<MF>::setCFLimiter (bool flag)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!flag || !this->info.mixed_precision,
        "MLCellLinOp: the coarse/fine limiter is not supported with mixed precision");
    if (!flag) { resetCFLimiter(); }
    m_cf_limit = flag;
}

template <typename MF>
Long
MLCellLinOpT<MF>::computeCFLimiter (const Vector<MF const*>& a_sol)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_cf_limit,
        "MLCellLinOp::computeCFLimiter: call setCFLimiter(true) first");
    return setCFLimiterWeights(a_sol, CFLimiterMode::fresh).first;
}

template <typename MF>
Long
MLCellLinOpT<MF>::tightenCFLimiter (const Vector<MF const*>& a_sol)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_cf_limit,
        "MLCellLinOp::tightenCFLimiter: call setCFLimiter(true) first");
    return setCFLimiterWeights(a_sol, CFLimiterMode::tighten).second;
}

template <typename MF>
void
MLCellLinOpT<MF>::resetCFLimiter ()
{
    if (m_cf_theta.empty()) { return; }
    // Also restores the smoother weights
    setCFLimiterWeights({}, CFLimiterMode::reset);
    m_cf_theta.clear();
}

template <typename MF>
std::pair<Long,Long>
MLCellLinOpT<MF>::setCFLimiterWeights (const Vector<MF const*>& a_sol, CFLimiterMode mode)
{
    BL_PROFILE("MLCellLinOp::setCFLimiterWeights()");
    if (mode != CFLimiterMode::reset) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!this->isTensorOp(),
            "MLCellLinOp: the coarse/fine limiter is not supported for tensor operators");
        // Also checked here for an operator defined after setCFLimiter(true)
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!this->info.mixed_precision,
            "MLCellLinOp: the coarse/fine limiter is not supported with mixed precision");
#ifdef AMREX_USE_EB
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            dynamic_cast<EBFArrayBoxFactory const*>(this->Factory(0,0)) == nullptr,
            "MLCellLinOp: the coarse/fine limiter is not supported with EB");
#endif
    }
    const int ncomp = this->getNComp();
    const int imaxorder = this->maxorder;
    const int mglev = 0;
    const bool tighten = (mode == CFLimiterMode::tighten);
    const bool keep = (mode == CFLimiterMode::keep);
    const bool reset = (mode == CFLimiterMode::reset);
    // Bound tolerance relative to max(|c|,|f0|): roundoff must not trip it
    const RT rtol = amrex::max(RT(1.e-12), RT(64)*std::numeric_limits<RT>::epsilon());
    m_cf_theta.resize(this->m_num_amr_levels);

    ReduceOps<ReduceOpSum, ReduceOpSum> reduce_op;
    ReduceData<Long, Long> reduce_data(reduce_op);
    using ReduceTuple = typename decltype(reduce_data)::Type;

    for (int amrlev = 1; amrlev < this->m_num_amr_levels; ++amrlev)
    {
        auto& theta_reg = m_cf_theta[amrlev];
        if (!theta_reg || theta_reg->boxes() != this->m_grids[amrlev][mglev]
            || theta_reg->DistributionMap() != this->m_dmap[amrlev][mglev]
            || (*theta_reg)[Orientation(0,Orientation::low)].nComp() != ncomp)
        {
            theta_reg = std::make_unique<BndryRegisterT<MF>>
                (this->m_grids[amrlev][mglev], this->m_dmap[amrlev][mglev], 0, 1, 0, ncomp);
            for (OrientationIter oit; oit; ++oit) { (*theta_reg)[oit()].setVal(RT(1.0)); }
        }

        // Coarse values from the current coarse solution
        if (!reset && !keep) { updateSolBC(amrlev, *a_sol[amrlev-1]); }

        const auto& maskvals = m_maskvals[amrlev][mglev];
        const auto& bcondloc = *m_bcondloc[amrlev][mglev];
        auto& undrrelxr = m_undrrelxr[amrlev][mglev];
        const Box& domain = this->m_geom[amrlev][mglev].Domain();
        const auto is_periodic = this->m_geom[amrlev][mglev].isPeriodicArray();
        const Real* dxinv = this->m_geom[amrlev][mglev].InvCellSize();
        const int hidden = this->hiddenDirection();

        for (MFIter mfi(this->m_grids[amrlev][mglev], this->m_dmap[amrlev][mglev]);
             mfi.isValid(); ++mfi)
        {
            const Box& vbx = mfi.validbox();
            Array4<RT const> phi;
            if (!reset && !keep) { phi = a_sol[amrlev]->const_array(mfi); }
            const auto& bdlv = bcondloc.bndryLocs(mfi);
            const auto& bdcv = bcondloc.bndryConds(mfi);
            for (OrientationIter oit; oit; ++oit)
            {
                const Orientation ori = oit();
                const int idim = ori.coordDir();
                const auto& th = (*theta_reg)[ori].array(mfi);
                const Box bbx = amrex::adjCell(vbx, ori);
                if (!tighten && !keep) {
                    AMREX_HOST_DEVICE_PARALLEL_FOR_4D(bbx, ncomp, i, j, k, n,
                    {
                        th(i,j,k,n) = RT(1.0);
                    });
                }
                if (idim == hidden) { continue; }
                if (!detail::mlcell_cf_face(vbx, ori, domain, is_periodic)) { continue; }
                if (bdcv[0][ori] != AMREX_LO_DIRICHLET) { continue; }

                const int s = ori.isLow() ? 1 : -1;
                const int blen = vbx.length(idim);
                const RT bcl = static_cast<RT>(bdlv[0][ori]);
                const RT dxi = static_cast<RT>(dxinv[idim]);
                // Same number of points as the standard ghost-cell fill
                const int nh = amrex::min(blen+1, lo_bc_maxorder(imaxorder, bcl, dxi));
                GpuArray<RT,4> ch, cl;
                detail::mlcell_cf_ghost_coef(bcl*dxi, nh, ch);
                detail::mlcell_cf_ghost_coef(bcl*dxi, amrex::min(blen+1, 2), cl);

                const auto& mask = maskvals[ori].const_array(mfi);
                const auto& f = undrrelxr[ori].array(mfi);
                Array4<RT const> bv;
                if (!reset && !keep) { bv = m_bndry_sol[amrlev]->bndryValues(ori).const_array(mfi); }

                reduce_op.eval(bbx, reduce_data,
                [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> ReduceTuple
                {
                    Long nlim = 0, ndec = 0;
                    if (mask(i,j,k) <= 0) { return {nlim, ndec}; }
                    const IntVect ivb(AMREX_D_DECL(i,j,k));
                    IntVect iv1 = ivb; iv1[idim] += s;
                    for (int n = 0; n < ncomp; ++n) {
                        RT theta = keep ? th(ivb,n) : RT(1.0);
                        if (!reset && !keep) {
                            const RT c  = bv(ivb,n);
                            const RT f0 = phi(iv1,n);
                            RT gh = ch[0]*c;
                            for (int m = 1; m < nh; ++m) {
                                IntVect ivm = ivb; ivm[idim] += m*s;
                                gh += ch[m]*phi(ivm,n);
                            }
                            const RT gl = cl[0]*c + cl[1]*f0; // in [c, f0]
                            const RT lo = amrex::min(c, f0);
                            const RT hi = amrex::max(c, f0);
                            const RT tol = rtol * amrex::max(amrex::max(amrex::Math::abs(c),
                                                                        amrex::Math::abs(f0)),
                                                             std::numeric_limits<RT>::min());
                            if (gh > hi + tol) {
                                theta = (hi-gl)/(gh-gl);
                            } else if (gh < lo - tol) {
                                theta = (lo-gl)/(gh-gl);
                            }
                            theta = amrex::max(RT(0.0), amrex::min(RT(1.0), theta));
                            if (tighten) {
                                // Commit (and count) only decreases above a
                                // threshold, so that no count means the
                                // operator is unchanged
                                const RT old = th(ivb,n);
                                if (theta < old - RT(1.e-6)) {
                                    ++ndec;
                                } else {
                                    theta = old;
                                }
                            }
                        }
                        if (!reset && theta < RT(1.0)) { ++nlim; }
                        th(ivb,n) = theta;
                        // Smoother: weight of the first interior cell in the ghost value
                        f(iv1,n) = theta*ch[1] + (RT(1.0)-theta)*cl[1];
                    }
                    return {nlim, ndec};
                });
            }
        }
    }

    auto hv = reduce_data.value(reduce_op);
    Long nlim = amrex::get<0>(hv);
    Long ndec = amrex::get<1>(hv);
    ParallelAllReduce::Sum<Long>({nlim, ndec}, ParallelContext::CommunicatorSub());
    if (this->verbose >= 2 && !reset && !keep) {
        amrex::Print() << "MLCellLinOp: coarse/fine limiter active at " << nlim
                       << " ghost values\n";
    }
    return {nlim, ndec};
}

template <typename MF>
void
MLCellLinOpT<MF>::applyCFLimiter (int amrlev, MF& in, BCMode bc_mode,
                                  const MLMGBndryT<MF>* bndry) const
{
    if (amrlev >= static_cast<int>(m_cf_theta.size()) || !m_cf_theta[amrlev]) { return; }
    const int mglev = 0;
    const int ncomp = this->getNComp();
    const int imaxorder = this->maxorder;
    const bool inhomog = (bc_mode == BCMode::Inhomogeneous) && (bndry != nullptr);
    const auto& maskvals = m_maskvals[amrlev][mglev];
    const auto& bcondloc = *m_bcondloc[amrlev][mglev];
    const Box& domain = this->m_geom[amrlev][mglev].Domain();
    const auto is_periodic = this->m_geom[amrlev][mglev].isPeriodicArray();
    const Real* dxinv = this->m_geom[amrlev][mglev].InvCellSize();
    const int hidden = this->hiddenDirection();

    for (MFIter mfi(in); mfi.isValid(); ++mfi)
    {
        const Box& vbx = mfi.validbox();
        const auto& phi = in.array(mfi);
        const auto& bdlv = bcondloc.bndryLocs(mfi);
        const auto& bdcv = bcondloc.bndryConds(mfi);
        for (OrientationIter oit; oit; ++oit)
        {
            const Orientation ori = oit();
            const int idim = ori.coordDir();
            if (idim == hidden) { continue; }
            if (!detail::mlcell_cf_face(vbx, ori, domain, is_periodic)) { continue; }
            if (bdcv[0][ori] != AMREX_LO_DIRICHLET) { continue; }
            const int s = ori.isLow() ? 1 : -1;
            const int blen = vbx.length(idim);
            const RT bcl = static_cast<RT>(bdlv[0][ori]);
            const RT dxi = static_cast<RT>(dxinv[idim]);
            const int nh = amrex::min(blen+1, lo_bc_maxorder(imaxorder, bcl, dxi));
            GpuArray<RT,4> ch, cl;
            detail::mlcell_cf_ghost_coef(bcl*dxi, nh, ch);
            detail::mlcell_cf_ghost_coef(bcl*dxi, amrex::min(blen+1, 2), cl);
            const auto& mask = maskvals[ori].const_array(mfi);
            const auto& th = (*m_cf_theta[amrlev])[ori].const_array(mfi);
            const Box bbx = amrex::adjCell(vbx, ori);
            Array4<RT const> bv;
            if (inhomog) { bv = bndry->bndryValues(ori).const_array(mfi); }
            AMREX_HOST_DEVICE_PARALLEL_FOR_3D(bbx, i, j, k,
            {
                if (mask(i,j,k) > 0) {
                    const IntVect ivb(AMREX_D_DECL(i,j,k));
                    for (int n = 0; n < ncomp; ++n) {
                        const RT theta = th(ivb,n);
                        if (theta >= RT(1.0)) { continue; }
                        RT g = RT(0.0);
                        for (int m = 1; m < nh; ++m) {
                            IntVect ivm = ivb; ivm[idim] += m*s;
                            const RT w = theta*ch[m] + ((m < 2) ? (RT(1.0)-theta)*cl[m] : RT(0.0));
                            g += w*phi(ivm,n);
                        }
                        if (inhomog) {
                            g += (theta*ch[0] + (RT(1.0)-theta)*cl[0]) * bv(ivb,n);
                        }
                        phi(ivb,n) = g;
                    }
                }
            });
        }
    }
}

template <typename MF>
BoxArray
MLCellLinOpT<MF>::makeNGrids (int grid_size) const
{
    const Box& dombx = this->m_geom[0].back().Domain();

    const BoxArray& old_ba = this->m_grids[0].back();
    const int N = old_ba.size();
    Vector<Box> bv;
    bv.reserve(N);
    for (int i = 0; i < N; ++i)
    {
        Box b = old_ba[i];
        b.coarsen(grid_size);
        b.refine(grid_size);
        IntVect sz = b.size();
        const IntVect nblks {AMREX_D_DECL(sz[0]/grid_size, sz[1]/grid_size, sz[2]/grid_size)};

        IntVect big = b.smallEnd() + grid_size - 1;
        b.setBig(big);

#if (AMREX_SPACEDIM == 3)
        for (int kk = 0; kk < nblks[2]; ++kk) {
#endif
#if (AMREX_SPACEDIM >= 2)
            for (int jj = 0; jj < nblks[1]; ++jj) {
#endif
                for (int ii = 0; ii < nblks[0]; ++ii)
                {
                    IntVect shft{AMREX_D_DECL(ii*grid_size,jj*grid_size,kk*grid_size)};
                    Box bb = amrex::shift(b,shft);
                    bb &= dombx;
                    bv.push_back(bb);
                }
#if (AMREX_SPACEDIM >= 2)
            }
#endif
#if (AMREX_SPACEDIM == 3)
        }
#endif
    }

    std::sort(bv.begin(), bv.end());
    bv.erase(std::unique(bv.begin(), bv.end()), bv.end());

    BoxList bl(std::move(bv));

    return BoxArray{std::move(bl)};
}

template <typename MF>
void
MLCellLinOpT<MF>::restriction (int amrlev, int cmglev, MF& crse, MF& fine) const
{
    const int ncomp = this->getNComp();
    IntVect ratio = (amrlev > 0) ? IntVect(2) : this->mg_coarsen_ratio_vec[cmglev-1];
    // MG levels inside a fine AMR level are not coarsened in the hidden
    // direction either.
    if (this->hasHiddenDimension()) { ratio[this->hiddenDirection()] = 1; }
    amrex::average_down(fine, crse, 0, ncomp, ratio);
}

template <typename MF>
void
MLCellLinOpT<MF>::interpolation (int amrlev, int fmglev, MF& fine, const MF& crse) const
{
    const int ncomp = this->getNComp();

    Dim3 ratio3 = {.x = 2, .y = 2, .z = 2};
    IntVect ratio = (amrlev > 0) ? IntVect(2) : this->mg_coarsen_ratio_vec[fmglev];
    if (this->hasHiddenDimension()) { ratio[this->hiddenDirection()] = 1; }
    AMREX_D_TERM(ratio3.x = ratio[0];,
                 ratio3.y = ratio[1];,
                 ratio3.z = ratio[2];);

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && fine.isFusingCandidate()) {
        auto const& finema = fine.arrays();
        auto const& crsema = crse.const_arrays();
        ParallelFor(fine, IntVect(0), ncomp,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
        {
            int ic = amrex::coarsen(i,ratio3.x);
            int jc = amrex::coarsen(j,ratio3.y);
            int kc = amrex::coarsen(k,ratio3.z);
            finema[box_no](i,j,k,n) += crsema[box_no](ic,jc,kc,n);
        });
        Gpu::streamSyncUnlessNoSync();
    } else
#endif
    {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(fine,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx    = mfi.tilebox();
            Array4<RT const> const& cfab = crse.const_array(mfi);
            Array4<RT> const& ffab = fine.array(mfi);
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( bx, ncomp, i, j, k, n,
            {
                int ic = amrex::coarsen(i,ratio3.x);
                int jc = amrex::coarsen(j,ratio3.y);
                int kc = amrex::coarsen(k,ratio3.z);
                ffab(i,j,k,n) += cfab(ic,jc,kc,n);
            });
        }
    }
}

template <typename MF>
auto
MLCellLinOpT<MF>::interpCoarseRanges (Box const& cdomain,
                                      bool do_compactify) const -> Vector<InterpRange>
{
    constexpr int lmin = std::numeric_limits<int>::lowest();
    constexpr int lmax = std::numeric_limits<int>::max();
    auto even = [] (BCType t) {
        return t == BCType::Neumann || t == BCType::inhomogNeumann;
    };
    Vector<InterpRange> r;
    const int ncomp = this->getNComp();
    for (int n = 0; n < ncomp; ++n) {
        IntVect lo(lmin);
        IntVect hi(lmax);
        for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
            if (even(this->m_lobc_orig[n][idim])) { lo[idim] = cdomain.smallEnd(idim); }
            if (even(this->m_hibc_orig[n][idim])) { hi[idim] = cdomain.bigEnd(idim); }
        }
        Box const range = do_compactify ? this->compactify(Box(lo, hi)) : Box(lo, hi);
        Dim3 const blo = amrex::lbound(range);
        Dim3 const bhi = amrex::ubound(range);
        auto same = [] (Dim3 const& u, Dim3 const& v) {
            return u.x == v.x && u.y == v.y && u.z == v.z;
        };
        if (!r.empty() && same(r.back().lo, blo) && same(r.back().hi, bhi)) {
            ++r.back().ncomp;
        } else {
            r.push_back(InterpRange{.scomp=n, .ncomp=1, .lo=blo, .hi=bhi});
        }
    }
    return r;
}

template <typename MF>
void
MLCellLinOpT<MF>::interpAssign (int amrlev, int fmglev, MF& fine, MF& crse) const
{
    const int ncomp = this->getNComp();

    const Geometry& crse_geom = this->Geom(amrlev,fmglev+1);
    IntVect refratio = (amrlev > 0) ? IntVect(2) : this->mg_coarsen_ratio_vec[fmglev];
    if (this->hasHiddenDimension()) { refratio[this->hiddenDirection()] = 1; }
    const IntVect ng = crse.nGrowVect();

    MF cfine;
    const MF* cmf;

    // Ghost cells not filled from valid cells are zero in both cases.
    if (amrex::isMFIterSafe(crse, fine))
    {
        crse.setBndry(RT(0.0));
        crse.FillBoundary(crse_geom.periodicity());
        cmf = &crse;
    }
    else
    {
        BoxArray cba = fine.boxArray();
        cba.coarsen(refratio);
        cfine.define(cba, fine.DistributionMap(), ncomp, ng, MFInfo().SetArena(The_Async_Arena()));
        cfine.setBndry(RT(0.0));
        cfine.ParallelCopy(crse, 0, 0, ncomp, IntVect(0), ng, crse_geom.periodicity());
        cmf = & cfine;
    }

    IntVect r2(2);
    if (this->hasHiddenDimension()) { r2[this->hiddenDirection()] = 1; }
    if (refratio != r2) {
        // Linear interpolation for any ratio (semicoarsening, MLTerrainPoisson).
        // Not reached with EB, which supports ratio 2 only.
        auto const ranges = interpCoarseRanges(crse_geom.Domain(), false);
        auto const& fma = fine.arrays();
        auto const& cma = cmf->const_arrays();
        for (auto const& rng : ranges) {
            int const scomp = rng.scomp;
            IntVect const clo(AMREX_D_DECL(rng.lo.x, rng.lo.y, rng.lo.z));
            IntVect const chi(AMREX_D_DECL(rng.hi.x, rng.hi.y, rng.hi.z));
            ParallelFor(fine, IntVect(0), rng.ncomp,
            [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
            {
                int const nc = scomp + n;
                IntVect const iv(AMREX_D_DECL(i,j,k));
                IntVect const ic = amrex::coarsen(iv, refratio);
                IntVect in;
                GpuArray<RT,AMREX_SPACEDIM> w;
                for (int d = 0; d < AMREX_SPACEDIM; ++d) {
                    // fine cell center relative to coarse cell center, in units of 1/(2r)
                    int const s = 2*(iv[d]-ic[d]*refratio[d]) + 1 - refratio[d];
                    int const off = (s > 0) ? 1 : ((s < 0) ? -1 : 0);
                    in[d] = amrex::Clamp(ic[d] + off, clo[d], chi[d]);
                    w[d] = RT(off*s) / RT(2*refratio[d]);
                }
                RT r = 0;
                for (int c = 0; c < (1 << AMREX_SPACEDIM); ++c) {
                    RT wc = 1;
                    IntVect jv = ic;
                    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
                        if ((c >> d) & 1) {
                            wc *= w[d];
                            jv[d] = in[d];
                        } else {
                            wc *= RT(1) - w[d];
                        }
                    }
                    r += wc * cma[box_no](jv,nc);
                }
                fma[box_no](i,j,k,nc) = r;
            });
        }
        if (!Gpu::inNoSyncRegion()) {
            Gpu::streamSynchronize();
        }
        return;
    }

    bool isEB = fine.hasEBFabFactory();
    ignore_unused(isEB);

    auto const ranges = interpCoarseRanges(crse_geom.Domain());

#ifdef AMREX_USE_EB
    const auto *factory = dynamic_cast<EBFArrayBoxFactory const*>(&(fine.Factory()));
    const FabArray<EBCellFlagFab>* flags = (factory) ? &(factory->getMultiEBCellFlagFab()) : nullptr;
#endif

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && fine.isFusingCandidate() && !this->hasHiddenDimension())
    {
        // One launch for all boxes; each box uses the kernel the MFIter loop below would.
        auto const& ffma = fine.arrays();
        auto const& ccma = cmf->const_arrays();
#ifdef AMREX_USE_EB
        if (isEB)
        {
            Vector<int> h_is_eb(fine.local_size());
            for (MFIter mfi(fine, MFItInfo().DisableDeviceSync()); mfi.isValid(); ++mfi) {
                h_is_eb[mfi.LocalIndex()] =
                    (*flags)[mfi].getType(amrex::grow(mfi.validbox(),1)) != FabType::regular;
            }
            Gpu::AsyncArray<int> d_is_eb(h_is_eb.data(), h_is_eb.size());
            auto const* is_eb = d_is_eb.data();
            auto const& flgma = flags->const_arrays();
            for (auto const& r : ranges) {
                int const scomp = r.scomp;
                Dim3 const clo = r.lo;
                Dim3 const chi = r.hi;
                ParallelFor(fine, IntVect(0), r.ncomp,
                [=] AMREX_GPU_DEVICE (int b, int i, int j, int k, int n) noexcept
                {
                    int const nc = scomp + n;
                    if (is_eb[b]) {
                        mlmg_eb_cc_interp_r<2>(i, j, k, nc, ffma[b], ccma[b], flgma[b]);
                    } else {
                        mlmg_lin_cc_interp_r2(i, j, k, nc, ffma[b], ccma[b], clo, chi);
                    }
                });
            }
        } else
#endif
        {
            for (auto const& r : ranges) {
                int const scomp = r.scomp;
                Dim3 const clo = r.lo;
                Dim3 const chi = r.hi;
                ParallelFor(fine, IntVect(0), r.ncomp,
                [=] AMREX_GPU_DEVICE (int b, int i, int j, int k, int n) noexcept
                {
                    mlmg_lin_cc_interp_r2(i, j, k, scomp + n, ffma[b], ccma[b], clo, chi);
                });
            }
        }
        if (!Gpu::inNoSyncRegion()) {
            Gpu::streamSynchronize();
        }
        return;
    }
#endif

    MFItInfo mfi_info;
    if (Gpu::notInLaunchRegion()) { mfi_info.EnableTiling().SetDynamic(true); }
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(fine, mfi_info); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        const auto& ff = fine.array(mfi);
        const auto& cc = cmf->array(mfi);
#ifdef AMREX_USE_EB
        bool call_lincc;
        if (isEB)
        {
            const auto& flag = (*flags)[mfi];
            if (flag.getType(amrex::grow(bx,1)) == FabType::regular) {
                call_lincc = true;
            } else {
                Array4<EBCellFlag const> const& flg = flag.const_array();
                AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE (bx, tbx,
                {
                    mlmg_eb_cc_interp_r<2>(tbx, ff, cc, flg, ncomp);
                });

                call_lincc = false;
            }
        }
        else
        {
            call_lincc = true;
        }
#else
        const bool call_lincc = true;
#endif
        if (call_lincc)
        {
#if (AMREX_SPACEDIM == 3)
            if (this->hasHiddenDimension()) {
                Box const& bx_2d = this->compactify(bx);
                auto const& ff_2d = this->compactify(ff);
                auto const& cc_2d = this->compactify(cc);
                for (auto const& r : ranges) {
                    Array4<RT> const ffr(ff_2d, r.scomp, r.ncomp);
                    Array4<RT const> const ccr(cc_2d, r.scomp, r.ncomp);
                    int const nc = r.ncomp;
                    Dim3 const clo = r.lo;
                    Dim3 const chi = r.hi;
                    AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE (bx_2d, tbx,
                    {
                        TwoD::mlmg_lin_cc_interp_r2(tbx, ffr, ccr, nc, clo, chi);
                    });
                }
            } else
#endif
            {
                for (auto const& r : ranges) {
                    Array4<RT> const ffr(ff, r.scomp, r.ncomp);
                    Array4<RT const> const ccr(cc, r.scomp, r.ncomp);
                    int const nc = r.ncomp;
                    Dim3 const clo = r.lo;
                    Dim3 const chi = r.hi;
                    AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE (bx, tbx,
                    {
                        mlmg_lin_cc_interp_r2(tbx, ffr, ccr, nc, clo, chi);
                    });
                }
            }
        }
    }
}

template <typename MF>
void
MLCellLinOpT<MF>::interpolationAmr (int famrlev, MF& fine, const MF& crse,
                                    IntVect const& /*nghost*/) const
{
    const int ncomp = this->getNComp();
    const IntVect refratioV = this->AMRRefRatioVect(famrlev-1);
    // AMRRefRatioVect sets hidden direction to 1 and active directions to the
    // scalar ratio; max() cleanly recovers the active ratio in all cases.
    const int refratio = refratioV.max();

    auto const ranges = interpCoarseRanges(this->Geom(famrlev-1,0).Domain());

#ifdef AMREX_USE_EB
    const auto *factory = dynamic_cast<EBFArrayBoxFactory const*>(this->Factory(famrlev));
    const FabArray<EBCellFlagFab>* flags = (factory) ? &(factory->getMultiEBCellFlagFab()) : nullptr;
#endif

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && fine.isFusingCandidate() && !this->hasHiddenDimension()
        && (refratio == 2 || refratio == 4))
    {
        // One launch for all boxes; each box uses the kernel the MFIter loop below would.
        auto const& ffma = fine.arrays();
        auto const& ccma = crse.const_arrays();
#ifdef AMREX_USE_EB
        if (factory)
        {
            Vector<int> h_is_eb(fine.local_size());
            for (MFIter mfi(fine, MFItInfo().DisableDeviceSync()); mfi.isValid(); ++mfi) {
                h_is_eb[mfi.LocalIndex()] =
                    (*flags)[mfi].getType(amrex::grow(mfi.validbox(),1)) != FabType::regular;
            }
            Gpu::AsyncArray<int> d_is_eb(h_is_eb.data(), h_is_eb.size());
            auto const* is_eb = d_is_eb.data();
            auto const& flgma = flags->const_arrays();
            if (refratio == 2) {
                for (auto const& r : ranges) {
                    int const scomp = r.scomp;
                    Dim3 const clo = r.lo;
                    Dim3 const chi = r.hi;
                    ParallelFor(fine, IntVect(0), r.ncomp,
                    [=] AMREX_GPU_DEVICE (int b, int i, int j, int k, int n) noexcept
                    {
                        int const nc = scomp + n;
                        if (is_eb[b]) {
                            mlmg_eb_cc_interp_r<2>(i, j, k, nc, ffma[b], ccma[b], flgma[b]);
                        } else {
                            mlmg_lin_cc_interp_r2(i, j, k, nc, ffma[b], ccma[b], clo, chi);
                        }
                    });
                }
            } else {
                ParallelFor(fine, IntVect(0), ncomp,
                [=] AMREX_GPU_DEVICE (int b, int i, int j, int k, int n) noexcept
                {
                    if (is_eb[b]) {
                        mlmg_eb_cc_interp_r<4>(i, j, k, n, ffma[b], ccma[b], flgma[b]);
                    } else {
                        mlmg_lin_cc_interp_r4(i, j, k, n, ffma[b], ccma[b]);
                    }
                });
            }
        } else
#endif
        {
            if (refratio == 2) {
                for (auto const& r : ranges) {
                    int const scomp = r.scomp;
                    Dim3 const clo = r.lo;
                    Dim3 const chi = r.hi;
                    ParallelFor(fine, IntVect(0), r.ncomp,
                    [=] AMREX_GPU_DEVICE (int b, int i, int j, int k, int n) noexcept
                    {
                        mlmg_lin_cc_interp_r2(i, j, k, scomp + n, ffma[b], ccma[b], clo, chi);
                    });
                }
            } else {
                ParallelFor(fine, IntVect(0), ncomp,
                [=] AMREX_GPU_DEVICE (int b, int i, int j, int k, int n) noexcept
                {
                    mlmg_lin_cc_interp_r4(i, j, k, n, ffma[b], ccma[b]);
                });
            }
        }
        if (!Gpu::inNoSyncRegion()) {
            Gpu::streamSynchronize();
        }
        return;
    }
#endif

    MFItInfo mfi_info;
    if (Gpu::notInLaunchRegion()) { mfi_info.EnableTiling().SetDynamic(true); }
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(fine, mfi_info); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        auto const& ff = fine.array(mfi);
        auto const& cc = crse.const_array(mfi);
#ifdef AMREX_USE_EB
        bool call_lincc;
        if (factory)
        {
            const auto& flag = (*flags)[mfi];
            if (flag.getType(amrex::grow(bx,1)) == FabType::regular) {
                call_lincc = true;
            } else {
                Array4<EBCellFlag const> const& flg = flag.const_array();
                switch(refratio) {
                case 2:
                {
                    AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE (bx, tbx,
                    {
                        mlmg_eb_cc_interp_r<2>(tbx, ff, cc, flg, ncomp);
                    });
                    break;
                }
                case 4:
                {
                    AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE (bx, tbx,
                    {
                        mlmg_eb_cc_interp_r<4>(tbx, ff, cc, flg, ncomp);
                    });
                    break;
                }
                default:
                    amrex::Abort("mlmg_eb_cc_interp: only refratio 2 and 4 are supported");
                }

                call_lincc = false;
            }
        }
        else
        {
            call_lincc = true;
        }
#else
        const bool call_lincc = true;
#endif
        if (call_lincc)
        {
#if (AMREX_SPACEDIM == 3)
            if (this->hasHiddenDimension()) {
                Box const& bx_2d = this->compactify(bx);
                auto const& ff_2d = this->compactify(ff);
                auto const& cc_2d = this->compactify(cc);
                switch(refratio) {
                case 2:
                {
                    for (auto const& r : ranges) {
                        Array4<RT> const ffr(ff_2d, r.scomp, r.ncomp);
                        Array4<RT const> const ccr(cc_2d, r.scomp, r.ncomp);
                        int const nc = r.ncomp;
                        Dim3 const clo = r.lo;
                        Dim3 const chi = r.hi;
                        AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE (bx_2d, tbx,
                        {
                            TwoD::mlmg_lin_cc_interp_r2(tbx, ffr, ccr, nc, clo, chi);
                        });
                    }
                    break;
                }
                case 4:
                {
                    AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE (bx_2d, tbx,
                    {
                        TwoD::mlmg_lin_cc_interp_r4(tbx, ff_2d, cc_2d, ncomp);
                    });
                    break;
                }
                default:
                    amrex::Abort("mlmg_lin_cc_interp: only refratio 2 and 4 are supported");
                }
            } else
#endif
            {
                switch(refratio) {
                case 2:
                {
                    for (auto const& r : ranges) {
                        Array4<RT> const ffr(ff, r.scomp, r.ncomp);
                        Array4<RT const> const ccr(cc, r.scomp, r.ncomp);
                        int const nc = r.ncomp;
                        Dim3 const clo = r.lo;
                        Dim3 const chi = r.hi;
                        AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE (bx, tbx,
                        {
                            mlmg_lin_cc_interp_r2(tbx, ffr, ccr, nc, clo, chi);
                        });
                    }
                    break;
                }
                case 4:
                {
                    AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE (bx, tbx,
                    {
                        mlmg_lin_cc_interp_r4(tbx, ff, cc, ncomp);
                    });
                    break;
                }
                default:
                    amrex::Abort("mlmg_lin_cc_interp: only refratio 2 and 4 are supported");
                }
            }
        }
    }
}

template <typename MF>
void
MLCellLinOpT<MF>::averageDownSolutionRHS (int camrlev, MF& crse_sol, MF& crse_rhs,
                                          const MF& fine_sol, const MF& fine_rhs)
{
    const auto amrrr = this->AMRRefRatioVect(camrlev);
    const int ncomp = this->getNComp();
    amrex::average_down(fine_sol, crse_sol, 0, ncomp, amrrr);
    amrex::average_down(fine_rhs, crse_rhs, 0, ncomp, amrrr);
}

template <typename MF>
void
MLCellLinOpT<MF>::apply (int amrlev, int mglev, MF& out, MF& in, BCMode bc_mode,
                    StateMode s_mode, const MLMGBndryT<MF>* bndry) const
{
    BL_PROFILE("MLCellLinOp::apply()");
    applyBC(amrlev, mglev, in, bc_mode, s_mode, bndry);
    Fapply(amrlev, mglev, out, in);
}

template <typename MF>
void
MLCellLinOpT<MF>::applyResidual (int amrlev, int mglev, MF& resid, MF& in, const MF& b,
                                 BCMode bc_mode, StateMode s_mode,
                                 const MLMGBndryT<MF>* bndry) const
{
    apply(amrlev, mglev, resid, in, bc_mode, s_mode, bndry);
    MF::Xpay(resid, RT(-1.0), b, 0, 0, this->getNComp(), IntVect(0));
}

template <typename MF>
void
MLCellLinOpT<MF>::smooth (int amrlev, int mglev, MF& sol, const MF& rhs,
                          bool skip_fillboundary, int niter) const
{
    BL_PROFILE("MLCellLinOp::smooth()");
    for (int i = 0; i < niter; ++i) {
        for (int redblack = 0; redblack < 2; ++redblack)
        {
            applyBC(amrlev, mglev, sol, BCMode::Homogeneous, StateMode::Solution,
                    nullptr, skip_fillboundary);
            Fsmooth(amrlev, mglev, sol, rhs, redblack);
            skip_fillboundary = false;
        }
    }
}

template <typename MF>
void
MLCellLinOpT<MF>::solutionResidual (int amrlev, MF& resid, MF& x, const MF& b,
                                    const MF* crse_bcdata)
{
    BL_PROFILE("MLCellLinOp::solutionResidual()");
    if (crse_bcdata != nullptr) {
        updateSolBC(amrlev, *crse_bcdata);
    }
    const int mglev = 0;
    AMREX_ASSERT(resid.nComp() == b.nComp());
    applyResidual(amrlev, mglev, resid, x, b, BCMode::Inhomogeneous, StateMode::Solution,
                  m_bndry_sol[amrlev].get());
}

template <typename MF>
void
MLCellLinOpT<MF>::prepareForFluxes (int amrlev, const MF* crse_bcdata)
{
    if (crse_bcdata != nullptr) {
        updateSolBC(amrlev, *crse_bcdata);
    }
}

template <typename MF>
void
MLCellLinOpT<MF>::correctionResidual (int amrlev, int mglev, MF& resid, MF& x, const MF& b,
                                      BCMode bc_mode, const MF* crse_bcdata)
{
    BL_PROFILE("MLCellLinOp::correctionResidual()");
    if (bc_mode == BCMode::Inhomogeneous)
    {
        if (crse_bcdata)
        {
            AMREX_ASSERT(mglev == 0 && amrlev > 0);
            updateCorBC(amrlev, *crse_bcdata);
        }
        applyResidual(amrlev, mglev, resid, x, b, BCMode::Inhomogeneous, StateMode::Correction,
                      m_bndry_cor[amrlev].get());
    }
    else
    {
        AMREX_ASSERT(crse_bcdata == nullptr);
        applyResidual(amrlev, mglev, resid, x, b, BCMode::Homogeneous, StateMode::Correction, nullptr);
    }
}

template <typename MF>
void
MLCellLinOpT<MF>::reflux (int crse_amrlev, MF& res, const MF& crse_sol, const MF&,
                          MF&, MF& fine_sol, const MF&) const
{
    BL_PROFILE("MLCellLinOp::reflux()");

    auto& fluxreg = m_fluxreg[crse_amrlev];
    fluxreg.reset();

    const int fine_amrlev = crse_amrlev+1;

    const int mglev = 0;
    applyBC(fine_amrlev, mglev, fine_sol, BCMode::Inhomogeneous, StateMode::Solution,
            m_bndry_sol[fine_amrlev].get());

    FFluxReg(crse_amrlev, crse_sol, fine_sol);

    fluxreg.Reflux(res);
    this->applyOverset(crse_amrlev, res);
}

template <typename MF>
void
MLCellLinOpT<MF>::FFluxReg (int crse_amrlev, const MF& crse_sol, const MF& fine_sol) const
{
    auto& fluxreg = m_fluxreg[crse_amrlev];

    const int ncomp = this->getNComp();

    const int fine_amrlev = crse_amrlev+1;

    Real dt = Real(1.0);
    const Real* crse_dx = this->m_geom[crse_amrlev][0].CellSize();
    const Real* fine_dx = this->m_geom[fine_amrlev][0].CellSize();

    MFItInfo mfi_info;
    if (Gpu::notInLaunchRegion()) { mfi_info.EnableTiling().SetDynamic(true); }

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    {
        Array<FAB,AMREX_SPACEDIM> flux;
        Array<FAB*,AMREX_SPACEDIM> pflux {{ AMREX_D_DECL(flux.data(), flux.data()+1, flux.data()+2) }};
        Array<FAB const*,AMREX_SPACEDIM> cpflux {{ AMREX_D_DECL(flux.data(), flux.data()+1, flux.data()+2) }};

        for (MFIter mfi(crse_sol, mfi_info);  mfi.isValid(); ++mfi)
        {
            if (fluxreg.CrseHasWork(mfi))
            {
                const Box& tbx = mfi.tilebox();
                AMREX_D_TERM(flux[0].resize(amrex::surroundingNodes(tbx,0),ncomp,The_Async_Arena());,
                             flux[1].resize(amrex::surroundingNodes(tbx,1),ncomp,The_Async_Arena());,
                             flux[2].resize(amrex::surroundingNodes(tbx,2),ncomp,The_Async_Arena()););
                FFlux(crse_amrlev, mfi, pflux, crse_sol[mfi], Location::FaceCentroid);
                fluxreg.CrseAdd(mfi, cpflux, crse_dx, dt, RunOn::Gpu);
            }
        }

#ifdef AMREX_USE_OMP
#pragma omp barrier
#endif

        for (MFIter mfi(fine_sol, mfi_info);  mfi.isValid(); ++mfi)
        {
            if (fluxreg.FineHasWork(mfi))
            {
                const Box& tbx = mfi.tilebox();
                const int face_only = true;
                AMREX_D_TERM(flux[0].resize(amrex::surroundingNodes(tbx,0),ncomp,The_Async_Arena());,
                             flux[1].resize(amrex::surroundingNodes(tbx,1),ncomp,The_Async_Arena());,
                             flux[2].resize(amrex::surroundingNodes(tbx,2),ncomp,The_Async_Arena()););
                FFlux(fine_amrlev, mfi, pflux, fine_sol[mfi], Location::FaceCentroid, face_only);
                fluxreg.FineAdd(mfi, cpflux, fine_dx, dt, RunOn::Gpu);
            }
        }
    }
}

template <typename MF>
void
MLCellLinOpT<MF>::compFlux (int amrlev, const Array<MF*,AMREX_SPACEDIM>& fluxes,
                            MF& sol, Location loc) const
{
    BL_PROFILE("MLCellLinOp::compFlux()");

    const int mglev = 0;
    const int ncomp = this->getNComp();
    applyBC(amrlev, mglev, sol, BCMode::Inhomogeneous, StateMode::Solution,
            m_bndry_sol[amrlev].get());

    MFItInfo mfi_info;
    if (Gpu::notInLaunchRegion()) { mfi_info.EnableTiling().SetDynamic(true); }

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    {
        Array<FAB,AMREX_SPACEDIM> flux;
        Array<FAB*,AMREX_SPACEDIM> pflux {{ AMREX_D_DECL(flux.data(), flux.data()+1, flux.data()+2) }};
        for (MFIter mfi(sol, mfi_info);  mfi.isValid(); ++mfi)
        {
            const Box& tbx = mfi.tilebox();
            AMREX_D_TERM(flux[0].resize(amrex::surroundingNodes(tbx,0),ncomp,The_Async_Arena());,
                         flux[1].resize(amrex::surroundingNodes(tbx,1),ncomp,The_Async_Arena());,
                         flux[2].resize(amrex::surroundingNodes(tbx,2),ncomp,The_Async_Arena()););
            FFlux(amrlev, mfi, pflux, sol[mfi], loc);
            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                const Box& nbx = mfi.nodaltilebox(idim);
                auto const& dst = fluxes[idim]->array(mfi);
                auto const& src =  pflux[idim]->const_array();
                AMREX_HOST_DEVICE_PARALLEL_FOR_4D (nbx, ncomp, i, j, k, n,
                {
                    dst(i,j,k,n) = src(i,j,k,n);
                });
            }
        }
    }
}

template <typename MF>
void
MLCellLinOpT<MF>::compGrad (int amrlev, const Array<MF*,AMREX_SPACEDIM>& grad,
                            MF& sol, Location /*loc*/) const
{
    BL_PROFILE("MLCellLinOp::compGrad()");

    if (sol.nComp() > 1) {
        amrex::Abort("MLCellLinOp::compGrad called, but only works for single-component solves");
    }

    const int mglev = 0;
    applyBC(amrlev, mglev, sol, BCMode::Inhomogeneous, StateMode::Solution,
            m_bndry_sol[amrlev].get());

    const int ncomp = this->getNComp();

    AMREX_D_TERM(const RT dxi = static_cast<RT>(this->m_geom[amrlev][mglev].InvCellSize(0));,
                 const RT dyi = static_cast<RT>(this->m_geom[amrlev][mglev].InvCellSize(1));,
                 const RT dzi = static_cast<RT>(this->m_geom[amrlev][mglev].InvCellSize(2)););

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion()) {
        // One launch over the nodes of all boxes for all faces.
        auto const& sma = sol.const_arrays();
        AMREX_D_TERM(auto const& gxma = grad[0]->arrays();,
                     auto const& gyma = grad[1]->arrays();,
                     auto const& gzma = grad[2]->arrays(););
        IntVect const ng = sol.nGrowVect();
        ParallelFor(sol, IndexType::TheNodeType(), IntVect(0), ncomp,
        [=] AMREX_GPU_DEVICE (int b, int i, int j, int k, int n) noexcept
        {
            auto const& s = sma[b];
            // A face belongs to the box if its transverse indices are those of valid cells.
            AMREX_D_TERM(bool const xcell = i < s.end.vect[0] - ng[0];,
                         bool const ycell = j < s.end.vect[1] - ng[1];,
                         bool const zcell = k < s.end.vect[2] - ng[2];);
#if (AMREX_SPACEDIM == 1)
            amrex::ignore_unused(xcell);
            gxma[b](i,j,k,n) = dxi*(s(i,j,k,n) - s(i-1,j,k,n));
#elif (AMREX_SPACEDIM == 2)
            if (ycell) { gxma[b](i,j,k,n) = dxi*(s(i,j,k,n) - s(i-1,j,k,n)); }
            if (xcell) { gyma[b](i,j,k,n) = dyi*(s(i,j,k,n) - s(i,j-1,k,n)); }
#else
            if (ycell && zcell) { gxma[b](i,j,k,n) = dxi*(s(i,j,k,n) - s(i-1,j,k,n)); }
            if (xcell && zcell) { gyma[b](i,j,k,n) = dyi*(s(i,j,k,n) - s(i,j-1,k,n)); }
            if (xcell && ycell) { gzma[b](i,j,k,n) = dzi*(s(i,j,k,n) - s(i,j,k-1,n)); }
#endif
        });
        Gpu::streamSyncUnlessNoSync();
    } else
#endif
    {
#ifdef AMREX_USE_OMP
#pragma omp parallel
#endif
        for (MFIter mfi(sol,true); mfi.isValid(); ++mfi)
        {
            AMREX_D_TERM(const Box& xbx = mfi.nodaltilebox(0);,
                         const Box& ybx = mfi.nodaltilebox(1);,
                         const Box& zbx = mfi.nodaltilebox(2););
            const auto& s = sol.const_array(mfi);
            AMREX_D_TERM(const auto& gx = grad[0]->array(mfi);,
                         const auto& gy = grad[1]->array(mfi);,
                         const auto& gz = grad[2]->array(mfi););

            AMREX_LOOP_4D(xbx, ncomp, i, j, k, n,
            {
                gx(i,j,k,n) = dxi*(s(i,j,k,n) - s(i-1,j,k,n));
            });
#if (AMREX_SPACEDIM >= 2)
            AMREX_LOOP_4D(ybx, ncomp, i, j, k, n,
            {
                gy(i,j,k,n) = dyi*(s(i,j,k,n) - s(i,j-1,k,n));
            });
#endif
#if (AMREX_SPACEDIM == 3)
            AMREX_LOOP_4D(zbx, ncomp, i, j, k, n,
            {
                gz(i,j,k,n) = dzi*(s(i,j,k,n) - s(i,j,k-1,n));
            });
#endif
        }
    }

    addInhomogNeumannFlux(amrlev, grad, sol, false);
}

template <typename MF>
void
MLCellLinOpT<MF>::applyMetricTerm (int amrlev, int mglev, MF& rhs) const
{
    amrex::ignore_unused(amrlev,mglev,rhs);
#if (AMREX_SPACEDIM != 3)
    if (!m_has_metric_term) { return; }

    const int ncomp = rhs.nComp();

    bool cc = rhs.ixType().cellCentered(0);

    const Geometry& geom = this->m_geom[amrlev][mglev];
    const RT dx = static_cast<RT>(geom.CellSize(0));
    const RT probxlo = static_cast<RT>(geom.ProbLo(0));

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(rhs,TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& tbx = mfi.tilebox();
        auto const& rhsarr = rhs.array(mfi);
#if (AMREX_SPACEDIM == 1)
        if (cc) {
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( tbx, ncomp, i, j, k, n,
            {
                RT rc = probxlo + (RT(i)+RT(0.5))*dx;
                rhsarr(i,j,k,n) *= rc*rc;
            });
        } else {
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( tbx, ncomp, i, j, k, n,
            {
                RT re = probxlo + RT(i)*dx;
                rhsarr(i,j,k,n) *= re*re;
            });
        }
#elif (AMREX_SPACEDIM == 2)
        if (cc) {
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( tbx, ncomp, i, j, k, n,
            {
                RT rc = probxlo + (RT(i)+RT(0.5))*dx;
                rhsarr(i,j,k,n) *= rc;
            });
        } else {
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( tbx, ncomp, i, j, k, n,
            {
                RT re = probxlo + RT(i)*dx;
                rhsarr(i,j,k,n) *= re;
            });
        }
#endif
    }
#endif
}

template <typename MF>
void
MLCellLinOpT<MF>::unapplyMetricTerm (int amrlev, int mglev, MF& rhs) const
{
    amrex::ignore_unused(amrlev,mglev,rhs);
#if (AMREX_SPACEDIM != 3)
    if (!m_has_metric_term) { return; }

    const int ncomp = rhs.nComp();

    bool cc = rhs.ixType().cellCentered(0);

    const Geometry& geom = this->m_geom[amrlev][mglev];
    const RT dx = static_cast<RT>(geom.CellSize(0));
    const RT probxlo = static_cast<RT>(geom.ProbLo(0));

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(rhs,TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& tbx = mfi.tilebox();
        auto const& rhsarr = rhs.array(mfi);
#if (AMREX_SPACEDIM == 1)
        if (cc) {
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( tbx, ncomp, i, j, k, n,
            {
                RT rcinv = RT(1.0)/(probxlo + (RT(i)+RT(0.5))*dx);
                rhsarr(i,j,k,n) *= rcinv*rcinv;
            });
        } else {
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( tbx, ncomp, i, j, k, n,
            {
                RT re = probxlo + RT(i)*dx;
                RT reinv = (re==RT(0.0)) ? RT(0.0) : RT(1.)/re;
                rhsarr(i,j,k,n) *= reinv*reinv;
            });
        }
#elif (AMREX_SPACEDIM == 2)
        if (cc) {
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( tbx, ncomp, i, j, k, n,
            {
                RT rcinv = RT(1.0)/(probxlo + (RT(i)+RT(0.5))*dx);
                rhsarr(i,j,k,n) *= rcinv;
            });
        } else {
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( tbx, ncomp, i, j, k, n,
            {
                RT re = probxlo + RT(i)*dx;
                RT reinv = (re==RT(0.0)) ? RT(0.0) : RT(1.)/re;
                rhsarr(i,j,k,n) *= reinv;
            });
        }
#endif
    }
#endif
}

template <typename MF>
auto
MLCellLinOpT<MF>::getSolvabilityOffset (int amrlev, int mglev, MF const& rhs) const
    -> Vector<RT>
{
    computeVolInv();

    const int ncomp = this->getNComp();
    Vector<RT> offset(ncomp);

#ifdef AMREX_USE_EB
    const auto *factory = dynamic_cast<EBFArrayBoxFactory const*>(this->Factory(amrlev,mglev));
    if (factory && !factory->isAllRegular())
    {
        if constexpr (std::is_same<MF,MultiFab>()) {
            const MultiFab& vfrac = factory->getVolFrac();
            for (int c = 0; c < ncomp; ++c) {
                offset[c] = amrex::Dot(rhs, c, vfrac, 0, 1, IntVect(0), true)
                    * m_volinv[amrlev][mglev];
            }
        } else {
            amrex::Abort("TODO: MLMG with EB only works with MultiFab");
        }
    }
    else
#endif
    {
        for (int c = 0; c < ncomp; ++c) {
            offset[c] = rhs.sum(c,IntVect(0),true) * m_volinv[amrlev][mglev];
        }
    }

    ParallelAllReduce::Sum(offset.data(), ncomp, ParallelContext::CommunicatorSub());

    return offset;
}

template <typename MF>
void
MLCellLinOpT<MF>::fixSolvabilityByOffset (int /*amrlev*/, int /*mglev*/, MF& rhs,
                                          Vector<RT> const& offset) const
{
    const int ncomp = this->getNComp();
    for (int c = 0; c < ncomp; ++c) {
        rhs.plus(-offset[c], c, 1);
    }
#ifdef AMREX_USE_EB
    if (!rhs.isAllRegular()) {
        if constexpr (std::is_same<MF,MultiFab>()) {
            amrex::EB_set_covered(rhs, 0, ncomp, 0, 0.0_rt);
        } else {
            amrex::Abort("amrex::EB_set_covered only works with MultiFab");
        }
    }
#endif
}

template <typename MF>
void
MLCellLinOpT<MF>::prepareForSolve ()
{
    BL_PROFILE("MLCellLinOp::prepareForSolve()");

    const int imaxorder = this->maxorder;
    const int ncomp = this->getNComp();
    const int hidden_direction = this->hiddenDirection();
    for (int amrlev = 0;  amrlev < this->m_num_amr_levels; ++amrlev)
    {
        for (int mglev = 0; mglev < this->m_num_mg_levels[amrlev]; ++mglev)
        {
            const auto& bcondloc = *m_bcondloc[amrlev][mglev];
            const auto& maskvals = m_maskvals[amrlev][mglev];

            const RT dxi = static_cast<RT>(this->m_geom[amrlev][mglev].InvCellSize(0));
            const RT dyi = static_cast<RT>((AMREX_SPACEDIM >= 2) ? this->m_geom[amrlev][mglev].InvCellSize(1) : Real(1.0));
            const RT dzi = static_cast<RT>((AMREX_SPACEDIM == 3) ? this->m_geom[amrlev][mglev].InvCellSize(2) : Real(1.0));

            auto& undrrelxr = this->m_undrrelxr[amrlev][mglev];
            MF foo(this->m_grids[amrlev][mglev], this->m_dmap[amrlev][mglev], ncomp, 0, MFInfo().SetAlloc(false));

#ifdef AMREX_USE_EB
            const auto *factory = dynamic_cast<EBFArrayBoxFactory const*>(this->m_factory[amrlev][mglev].get());
            const FabArray<EBCellFlagFab>* flags =
                (factory) ? &(factory->getMultiEBCellFlagFab()) : nullptr;
            auto area = (factory) ? factory->getAreaFrac()
                : Array<const MultiCutFab*,AMREX_SPACEDIM>{AMREX_D_DECL(nullptr,nullptr,nullptr)};
            amrex::ignore_unused(area);
#endif

#ifdef AMREX_USE_GPU
            if (Gpu::inLaunchRegion()) {
#ifdef AMREX_USE_EB
                if (factory && !factory->isAllRegular()) {
#if defined(AMREX_USE_CUDA) && defined(_WIN32)
                    if           (!std::is_same<MF,MultiFab>()) {
#else
                    if constexpr (!std::is_same<MF,MultiFab>()) {
#endif
                        amrex::Abort("MLCellLinOp with EB only works with MultiFab");
                    } else {
                        Vector<MLMGPSEBTag<RT>> tags;
                        tags.reserve(foo.local_size()*AMREX_SPACEDIM*ncomp);

                        for (MFIter mfi(foo, MFItInfo().DisableDeviceSync()); mfi.isValid(); ++mfi)
                        {
                            const Box& vbx = mfi.validbox();

                            const auto & bdlv = bcondloc.bndryLocs(mfi);
                            const auto & bdcv = bcondloc.bndryConds(mfi);

                            auto fabtyp = (flags) ? (*flags)[mfi].getType(vbx) : FabType::regular;

                            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim)
                            {
                                if (idim != hidden_direction && fabtyp != FabType::covered) {
                                    const Orientation olo(idim,Orientation::low);
                                    const Orientation ohi(idim,Orientation::high);
                                    auto const& ap = (fabtyp == FabType::singlevalued)
                                        ? area[idim]->const_array(mfi) : Array4<Real const>{};
                                    for (int icomp = 0; icomp < ncomp; ++icomp) {
                                        tags.emplace_back(MLMGPSEBTag<RT>{undrrelxr[olo].array(mfi),
                                                                          undrrelxr[ohi].array(mfi),
                                                                          ap,
                                                                          maskvals[olo].const_array(mfi),
                                                                          maskvals[ohi].const_array(mfi),
                                                                          bdlv[icomp][olo], bdlv[icomp][ohi],
                                                                          amrex::adjCell(vbx,olo),
                                                                          bdcv[icomp][olo], bdcv[icomp][ohi],
                                                                          vbx.length(idim), icomp, idim});
                                    }
                                }
                            }
                        }

                        ParallelFor(tags,
                        [=] AMREX_GPU_DEVICE (int i, int j, int k, MLMGPSEBTag<RT> const& tag) noexcept
                        {
                            if (tag.ap) {
                                if (tag.dir == 0)
                                {
                                    mllinop_comp_interp_coef0_x_eb
                                        (0, i           , j, k, tag.blen, tag.flo, tag.mlo, tag.ap,
                                         tag.bctlo, tag.bcllo, imaxorder, dxi, tag.comp);
                                    mllinop_comp_interp_coef0_x_eb
                                        (1, i+tag.blen+1, j, k, tag.blen, tag.fhi, tag.mhi, tag.ap,
                                         tag.bcthi, tag.bclhi, imaxorder, dxi, tag.comp);
                                }
#if (AMREX_SPACEDIM > 1)
                                else
#if (AMREX_SPACEDIM > 2)
                                if (tag.dir == 1)
#endif
                                {
                                    mllinop_comp_interp_coef0_y_eb
                                        (0, i, j           , k, tag.blen, tag.flo, tag.mlo, tag.ap,
                                         tag.bctlo, tag.bcllo, imaxorder, dyi, tag.comp);
                                    mllinop_comp_interp_coef0_y_eb
                                        (1, i, j+tag.blen+1, k, tag.blen, tag.fhi, tag.mhi, tag.ap,
                                         tag.bcthi, tag.bclhi, imaxorder, dyi, tag.comp);
                                }
#if (AMREX_SPACEDIM > 2)
                                else {
                                    mllinop_comp_interp_coef0_z_eb
                                        (0, i, j, k           , tag.blen, tag.flo, tag.mlo, tag.ap,
                                         tag.bctlo, tag.bcllo, imaxorder, dzi, tag.comp);
                                    mllinop_comp_interp_coef0_z_eb
                                        (1, i, j, k+tag.blen+1, tag.blen, tag.fhi, tag.mhi, tag.ap,
                                         tag.bcthi, tag.bclhi, imaxorder, dzi, tag.comp);
                                }
#endif
#endif
                            } else {
                                if (tag.dir == 0)
                                {
                                    mllinop_comp_interp_coef0_x
                                        (0, i           , j, k, tag.blen, tag.flo, tag.mlo,
                                         tag.bctlo, tag.bcllo, imaxorder, dxi, tag.comp);
                                    mllinop_comp_interp_coef0_x
                                        (1, i+tag.blen+1, j, k, tag.blen, tag.fhi, tag.mhi,
                                         tag.bcthi, tag.bclhi, imaxorder, dxi, tag.comp);
                                }
#if (AMREX_SPACEDIM > 1)
                                else
#if (AMREX_SPACEDIM > 2)
                                if (tag.dir == 1)
#endif
                                {
                                    mllinop_comp_interp_coef0_y
                                        (0, i, j           , k, tag.blen, tag.flo, tag.mlo,
                                         tag.bctlo, tag.bcllo, imaxorder, dyi, tag.comp);
                                    mllinop_comp_interp_coef0_y
                                        (1, i, j+tag.blen+1, k, tag.blen, tag.fhi, tag.mhi,
                                         tag.bcthi, tag.bclhi, imaxorder, dyi, tag.comp);
                                }
#if (AMREX_SPACEDIM > 2)
                                else {
                                    mllinop_comp_interp_coef0_z
                                        (0, i, j, k           , tag.blen, tag.flo, tag.mlo,
                                         tag.bctlo, tag.bcllo, imaxorder, dzi, tag.comp);
                                    mllinop_comp_interp_coef0_z
                                        (1, i, j, k+tag.blen+1, tag.blen, tag.fhi, tag.mhi,
                                         tag.bcthi, tag.bclhi, imaxorder, dzi, tag.comp);
                                }
#endif
#endif
                            }
                        });
                    }
                } else
#endif
                {
                    Vector<MLMGPSTag<RT>> tags;
                    tags.reserve(foo.local_size()*AMREX_SPACEDIM*ncomp);

                    for (MFIter mfi(foo, MFItInfo().DisableDeviceSync()); mfi.isValid(); ++mfi)
                    {
                        const Box& vbx = mfi.validbox();

                        const auto & bdlv = bcondloc.bndryLocs(mfi);
                        const auto & bdcv = bcondloc.bndryConds(mfi);

                        for (int idim = 0; idim < AMREX_SPACEDIM; ++idim)
                        {
                            if (idim != hidden_direction) {
                                const Orientation olo(idim,Orientation::low);
                                const Orientation ohi(idim,Orientation::high);
                                for (int icomp = 0; icomp < ncomp; ++icomp) {
                                    tags.emplace_back(MLMGPSTag<RT>{undrrelxr[olo].array(mfi),
                                                            undrrelxr[ohi].array(mfi),
                                                            maskvals[olo].const_array(mfi),
                                                            maskvals[ohi].const_array(mfi),
                                                            bdlv[icomp][olo], bdlv[icomp][ohi],
                                                            amrex::adjCell(vbx,olo),
                                                            bdcv[icomp][olo], bdcv[icomp][ohi],
                                                            vbx.length(idim), icomp, idim});
                                }
                            }
                        }
                    }

                    ParallelFor(tags,
                    [=] AMREX_GPU_DEVICE (int i, int j, int k, MLMGPSTag<RT> const& tag) noexcept
                    {
                        if (tag.dir == 0)
                        {
                            mllinop_comp_interp_coef0_x
                                (0, i           , j, k, tag.blen, tag.flo, tag.mlo,
                                 tag.bctlo, tag.bcllo, imaxorder, dxi, tag.comp);
                            mllinop_comp_interp_coef0_x
                                (1, i+tag.blen+1, j, k, tag.blen, tag.fhi, tag.mhi,
                                 tag.bcthi, tag.bclhi, imaxorder, dxi, tag.comp);
                        }
#if (AMREX_SPACEDIM > 1)
                        else
#if (AMREX_SPACEDIM > 2)
                        if (tag.dir == 1)
#endif
                        {
                            mllinop_comp_interp_coef0_y
                                (0, i, j           , k, tag.blen, tag.flo, tag.mlo,
                                 tag.bctlo, tag.bcllo, imaxorder, dyi, tag.comp);
                            mllinop_comp_interp_coef0_y
                                (1, i, j+tag.blen+1, k, tag.blen, tag.fhi, tag.mhi,
                                 tag.bcthi, tag.bclhi, imaxorder, dyi, tag.comp);
                        }
#if (AMREX_SPACEDIM > 2)
                        else {
                            mllinop_comp_interp_coef0_z
                                (0, i, j, k           , tag.blen, tag.flo, tag.mlo,
                                 tag.bctlo, tag.bcllo, imaxorder, dzi, tag.comp);
                            mllinop_comp_interp_coef0_z
                                (1, i, j, k+tag.blen+1, tag.blen, tag.fhi, tag.mhi,
                                 tag.bcthi, tag.bclhi, imaxorder, dzi, tag.comp);
                        }
#endif
#endif
                    });
                }
            } else
#endif
            {
#ifdef AMREX_USE_OMP
#pragma omp parallel
#endif
                for (MFIter mfi(foo, MFItInfo{}.SetDynamic(true)); mfi.isValid(); ++mfi)
                {
                    const Box& vbx = mfi.validbox();

                    const auto & bdlv = bcondloc.bndryLocs(mfi);
                    const auto & bdcv = bcondloc.bndryConds(mfi);

#ifdef AMREX_USE_EB
                    auto fabtyp = (flags) ? (*flags)[mfi].getType(vbx) : FabType::regular;
#endif
                    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim)
                    {
                        if (idim == hidden_direction) { continue; }
                        const Orientation olo(idim,Orientation::low);
                        const Orientation ohi(idim,Orientation::high);
                        const Box blo = amrex::adjCellLo(vbx, idim);
                        const Box bhi = amrex::adjCellHi(vbx, idim);
                        const int blen = vbx.length(idim);
                        const auto& mlo = maskvals[olo].array(mfi);
                        const auto& mhi = maskvals[ohi].array(mfi);
                        const auto& flo = undrrelxr[olo].array(mfi);
                        const auto& fhi = undrrelxr[ohi].array(mfi);
                        for (int icomp = 0; icomp < ncomp; ++icomp) {
                            const BoundCond bctlo = bdcv[icomp][olo];
                            const BoundCond bcthi = bdcv[icomp][ohi];
                            const auto bcllo = bdlv[icomp][olo];
                            const auto bclhi = bdlv[icomp][ohi];
#ifdef AMREX_USE_EB
                            if (fabtyp == FabType::singlevalued) {
                                if constexpr (!std::is_same<MF,MultiFab>()) {
                                    amrex::Abort("MLCellLinOp with EB only works with MultiFab");
                                } else {
                                    auto const& ap = area[idim]->const_array(mfi);
                                    if (idim == 0) {
                                        mllinop_comp_interp_coef0_x_eb
                                            (0, blo, blen, flo, mlo, ap, bctlo, bcllo,
                                             imaxorder, dxi, icomp);
                                        mllinop_comp_interp_coef0_x_eb
                                            (1, bhi, blen, fhi, mhi, ap, bcthi, bclhi,
                                             imaxorder, dxi, icomp);
                                    } else if (idim == 1) {
                                        mllinop_comp_interp_coef0_y_eb
                                            (0, blo, blen, flo, mlo, ap, bctlo, bcllo,
                                             imaxorder, dyi, icomp);
                                        mllinop_comp_interp_coef0_y_eb
                                            (1, bhi, blen, fhi, mhi, ap, bcthi, bclhi,
                                             imaxorder, dyi, icomp);
                                    } else {
                                        mllinop_comp_interp_coef0_z_eb
                                            (0, blo, blen, flo, mlo, ap, bctlo, bcllo,
                                             imaxorder, dzi, icomp);
                                        mllinop_comp_interp_coef0_z_eb
                                            (1, bhi, blen, fhi, mhi, ap, bcthi, bclhi,
                                             imaxorder, dzi, icomp);
                                    }
                                }
                            } else if (fabtyp == FabType::regular)
#endif
                            {
                                if (idim == 0) {
                                    mllinop_comp_interp_coef0_x
                                        (0, blo, blen, flo, mlo, bctlo, bcllo,
                                         imaxorder, dxi, icomp);
                                    mllinop_comp_interp_coef0_x
                                        (1, bhi, blen, fhi, mhi, bcthi, bclhi,
                                         imaxorder, dxi, icomp);
                                } else if (idim == 1) {
                                    mllinop_comp_interp_coef0_y
                                        (0, blo, blen, flo, mlo, bctlo, bcllo,
                                         imaxorder, dyi, icomp);
                                    mllinop_comp_interp_coef0_y
                                        (1, bhi, blen, fhi, mhi, bcthi, bclhi,
                                         imaxorder, dyi, icomp);
                                } else {
                                    mllinop_comp_interp_coef0_z
                                        (0, blo, blen, flo, mlo, bctlo, bcllo,
                                         imaxorder, dzi, icomp);
                                    mllinop_comp_interp_coef0_z
                                        (1, bhi, blen, fhi, mhi, bcthi, bclhi,
                                         imaxorder, dzi, icomp);
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    // The coarse/fine limiter weights the operator holds also set the
    // smoother weights computed above.
    if (m_cf_limit && !m_cf_theta.empty()) {
        setCFLimiterWeights({}, CFLimiterMode::keep);
    }

#ifdef AMREX_USE_GPU
    Gpu::streamSyncUnlessNoSync();
#endif
}

template <typename MF>
auto
MLCellLinOpT<MF>::xdoty (int /*amrlev*/, int /*mglev*/, const MF& x, const MF& y, bool local) const
    -> RT
{
    const int ncomp = this->getNComp();
    const IntVect nghost(0);
    RT result = amrex::Dot(x,0,y,0,ncomp,nghost,true);
    if (!local) {
        ParallelAllReduce::Sum(result, ParallelContext::CommunicatorSub());
    }
    return result;
}

template <typename MF>
auto
MLCellLinOpT<MF>::dotProductPrecond (Vector<MF const*> const& x, Vector<MF const*> const& y,
                                     bool local) const -> RT
{
    const int ncomp = this->getNComp();
    const IntVect nghost(0);
    RT result = 0;
    for (int ilev = 0; ilev < this->NAMRLevels()-1; ++ilev) {
        result += amrex::Dot(*m_norm_fine_mask[ilev], *x[ilev], 0, *y[ilev], 0, ncomp, nghost, true);
    }
    result += amrex::Dot(*x[this->NAMRLevels()-1], 0,
                         *y[this->NAMRLevels()-1], 0, ncomp, nghost, true);
    if (!local) {
        ParallelAllReduce::Sum(result, ParallelContext::CommunicatorSub());
    }
    return result;
}

template <typename MF>
auto
MLCellLinOpT<MF>::norm2Precond (Vector<MF const*> const& x) const -> RT
{
    const int ncomp = this->getNComp();
    const IntVect nghost(0);
    RT result = 0;
    for (int ilev = 0; ilev < this->NAMRLevels()-1; ++ilev) {
        result += amrex::Dot(*m_norm_fine_mask[ilev], *x[ilev], 0, ncomp, nghost, true);
    }
    result += amrex::Dot(*x[this->NAMRLevels()-1], 0, ncomp, nghost, true);
    ParallelAllReduce::Sum(result, ParallelContext::CommunicatorSub());
    return std::sqrt(result);
}

template <typename MF>
void
MLCellLinOpT<MF>::computeVolInv () const
{
    if (!m_volinv.empty()) { return; }

    m_volinv.resize(this->m_num_amr_levels);
    for (int amrlev = 0; amrlev < this->m_num_amr_levels; ++amrlev) {
        m_volinv[amrlev].resize(this->NMGLevels(amrlev));
    }

    // We don't need to compute for every level

    auto f = [&] (int amrlev, int mglev) {
#ifdef AMREX_USE_EB
        const auto *factory = dynamic_cast<EBFArrayBoxFactory const*>(this->Factory(amrlev,mglev));
        if (factory && !factory->isAllRegular())
        {
            if constexpr (std::is_same<MF,MultiFab>()) {
                const auto& vfrac = factory->getVolFrac();
                m_volinv[amrlev][mglev] = vfrac.sum(0,true);
            } else {
                amrex::Abort("MLCellLinOp with EB only works with MultiFab");
            }
        }
        else
#endif
        {
            auto const npts = (this->m_coarse_fine_bc_type == LinOpBCType::Dirichlet)
                ? this->compactify(this->Geom(amrlev,mglev).Domain()).d_numPts()
                : this->m_grids[amrlev][mglev].d_numPts();
            AMREX_ASSERT(npts > 0.);
            m_volinv[amrlev][mglev] = RT(1.0 / npts);
        }
    };

    // amrlev = 0, mglev = 0
    f(0,0);

    int mgbottom = this->NMGLevels(0)-1;
    f(0,mgbottom);

#ifdef AMREX_USE_EB
    RT temp1, temp2;
    const auto *factory = dynamic_cast<EBFArrayBoxFactory const*>(this->Factory(0,0));
    if (factory && !factory->isAllRegular())
    {
        ParallelAllReduce::Sum<RT>({m_volinv[0][0], m_volinv[0][mgbottom]},
                                   ParallelContext::CommunicatorSub());
        temp1 = RT(1.0)/m_volinv[0][0];
        temp2 = RT(1.0)/m_volinv[0][mgbottom];
    }
    else
    {
        temp1 = m_volinv[0][0];
        temp2 = m_volinv[0][mgbottom];
    }
    m_volinv[0][0] = temp1;
    m_volinv[0][mgbottom] = temp2;
#endif
}

template <typename MF>
auto
MLCellLinOpT<MF>::normInf (int amrlev, MF const& mf, bool local) const -> RT
{
    const int ncomp = this->getNComp();
    const int finest_level = this->NAMRLevels() - 1;
    RT norm = RT(0.0);
#ifdef AMREX_USE_EB
    const auto *factory = dynamic_cast<EBFArrayBoxFactory const*>(this->Factory(amrlev));
    if (factory && !factory->isAllRegular()) {
#if defined(AMREX_USE_CUDA) && defined(_WIN32)
        if           (!std::is_same<MF,MultiFab>()) {
#else
        if constexpr (!std::is_same<MF,MultiFab>()) {
#endif
            amrex::Abort("MLCellLinOpT with EB only works with MultiFab");
        } else {
            const MultiFab& vfrac = factory->getVolFrac();
            // |r*vfrac| with NaN as +inf; covered cells do not count.
            Math::detail::AbsNanToInf<Real> const absinf{};
            if (amrlev == finest_level) {
#ifdef AMREX_USE_GPU
                if (Gpu::inLaunchRegion()) {
                    auto const& ma = mf.const_arrays();
                    auto const& vfrac_ma = vfrac.const_arrays();
                    norm = ParReduce(TypeList<ReduceOpMax>{}, TypeList<Real>{},
                                     mf, IntVect(0), ncomp,
                                     [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n)
                                         -> GpuTuple<Real>
                                     {
                                         Real const vf = vfrac_ma[box_no](i,j,k);
                                         return (vf > Real(0)) ? absinf(ma[box_no](i,j,k,n))*vf : Real(0);
                                     });
                } else
#endif
                {
#ifdef AMREX_USE_OMP
#pragma omp parallel reduction(max:norm)
#endif
                    for (MFIter mfi(mf,true); mfi.isValid(); ++mfi) {
                        Box const& bx = mfi.tilebox();
                        auto const& fab = mf.const_array(mfi);
                        auto const& v = vfrac.const_array(mfi);
                        AMREX_LOOP_4D(bx, ncomp, i, j, k, n,
                        {
                            if (v(i,j,k) > Real(0)) {
                                norm = std::max(norm, absinf(fab(i,j,k,n))*v(i,j,k));
                            }
                        });
                    }
                }
            } else {
#ifdef AMREX_USE_GPU
                if (Gpu::inLaunchRegion()) {
                    auto const& ma = mf.const_arrays();
                    auto const& mask_ma = m_norm_fine_mask[amrlev]->const_arrays();
                    auto const& vfrac_ma = vfrac.const_arrays();
                    norm = ParReduce(TypeList<ReduceOpMax>{}, TypeList<Real>{},
                                     mf, IntVect(0), ncomp,
                                     [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n)
                                         -> GpuTuple<Real>
                                     {
                                         if (mask_ma[box_no](i,j,k)) {
                                             Real const vf = vfrac_ma[box_no](i,j,k);
                                             return (vf > Real(0)) ? absinf(ma[box_no](i,j,k,n))*vf : Real(0);
                                         } else {
                                             return Real(0.0);
                                         }
                                     });
                } else
#endif
                {
#ifdef AMREX_USE_OMP
#pragma omp parallel reduction(max:norm)
#endif
                    for (MFIter mfi(mf,true); mfi.isValid(); ++mfi) {
                        Box const& bx = mfi.tilebox();
                        auto const& fab = mf.const_array(mfi);
                        auto const& mask = m_norm_fine_mask[amrlev]->const_array(mfi);
                        auto const& v = vfrac.const_array(mfi);
                        AMREX_LOOP_4D(bx, ncomp, i, j, k, n,
                        {
                            if (mask(i,j,k) && v(i,j,k) > Real(0)) {
                                norm = std::max(norm, absinf(fab(i,j,k,n))*v(i,j,k));
                            }
                        });
                    }
                }
            }
        }
    } else
#endif
    {
        if (amrlev == finest_level) {
            norm = mf.norminf(0, ncomp, IntVect(0), true);
        } else {
            norm = mf.norminf(*m_norm_fine_mask[amrlev], 0, ncomp, IntVect(0), true);
        }
    }

    if (!local) { ParallelAllReduce::Max(norm, ParallelContext::CommunicatorSub()); }
    return norm;
}

template <typename MF>
void
MLCellLinOpT<MF>::averageDownAndSync (Vector<MF>& sol) const
{
    int ncomp = this->getNComp();
    for (int falev = this->NAMRLevels()-1; falev > 0; --falev)
    {
#ifdef AMREX_USE_EB
        if (!sol[falev].isAllRegular()) {
            if constexpr (std::is_same<MF,MultiFab>()) {
                amrex::EB_average_down(sol[falev], sol[falev-1], 0, ncomp, this->AMRRefRatioVect(falev-1));
            } else {
                amrex::Abort("EB_average_down only works with MultiFab");
            }
        } else
#endif
        {
            amrex::average_down(sol[falev], sol[falev-1], 0, ncomp, this->AMRRefRatioVect(falev-1));
        }
    }
}

template <typename MF>
void
MLCellLinOpT<MF>::avgDownResAmr (int clev, MF& cres, MF const& fres) const
{
#ifdef AMREX_USE_EB
    if (!fres.isAllRegular()) {
        if constexpr (std::is_same<MF,MultiFab>()) {
            amrex::EB_average_down(fres, cres, 0, this->getNComp(),
                                   this->AMRRefRatioVect(clev));
        } else {
            amrex::Abort("EB_average_down only works with MultiFab");
        }
    } else
#endif
    {
        amrex::average_down(fres, cres, 0, this->getNComp(),
                            this->AMRRefRatioVect(clev));
    }
}

template <typename MF>
void
MLCellLinOpT<MF>::beginPrecondBC ()
{
    this->m_precond_mode = true;

    if (m_bndry_sol_zero.empty()) {
        m_bndry_sol_zero.resize(m_bndry_sol.size());
        const int ncomp = this->getNComp();
        for (int amrlev = 0; amrlev < this->m_num_amr_levels; ++amrlev) {
            m_bndry_sol_zero[amrlev] = std::make_unique<MLMGBndryT<MF>>
                (this->m_grids[amrlev][0],
                 this->m_dmap[amrlev][0],
                 ncomp,
                 this->m_geom[amrlev][0]);
        }
        std::swap(m_bndry_sol, m_bndry_sol_zero);
        MF const* coarse_data_for_bc_save = this->m_coarse_data_for_bc;
        this->m_coarse_data_for_bc = nullptr;
        for (int amrlev = 0; amrlev < this->m_num_amr_levels; ++amrlev) {
            this->setLevelBC(amrlev, nullptr);
        }
        this->m_coarse_data_for_bc = coarse_data_for_bc_save;
    } else {
        std::swap(m_bndry_sol, m_bndry_sol_zero);
    }
}

template <typename MF>
void
MLCellLinOpT<MF>::endPrecondBC ()
{
    this->m_precond_mode = false;
    std::swap(m_bndry_sol, m_bndry_sol_zero);
}

extern template class MLCellLinOpT<MultiFab>;
#ifdef AMREX_MLMG_HAS_FLOAT
extern template class MLCellLinOpT<fMultiFab>;
#endif

using MLCellLinOp = MLCellLinOpT<MultiFab>;

}

#endif
