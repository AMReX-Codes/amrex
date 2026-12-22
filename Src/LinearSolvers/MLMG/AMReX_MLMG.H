#ifndef AMREX_ML_MG_H_
#define AMREX_ML_MG_H_
#include <AMReX_Config.H>
#include <AMReX_Enum.H>

#include <AMReX_MLLinOp.H>
#ifdef AMREX_USE_LOOM
#include <AMReX_AlgMG.H>
#endif
#include <AMReX_MLCGSolver.H>

#include <functional>
#include <limits>
#include <optional>

namespace amrex {

/**
 * \file AMReX_MLMG.H
 *
 * High-level geometric multigrid driver (MLMG) that orchestrates smoothing,
 * restriction/prolongation, and coarse solves for `MLLinOpT` instances.
 */

// Norm used to evaluate the target convergence criteria
AMREX_ENUM(MLMGNormType, greater, bnorm, resnorm);

/**
 * \brief How MLMG solves the coarsest AMR level.
 *
 * geometric: V-cycles on the MG levels (the default). algebraic: AlgMG
 * solves the finest MG level of AMR level 0 in every iteration. hybrid:
 * geometric until the iteration stalls or diverges, then algebraic,
 * restarting from the best iterate so far. Finer AMR levels always use
 * geometric mini cycles.
 */
AMREX_ENUM(MultigridType, geometric, algebraic, hybrid);

/// \ingroup amrex_solver_mlmg
template <typename MF>
class MLMGT
{
public:

    class error
        : public std::runtime_error
    {
    public :
        using std::runtime_error::runtime_error;
    };

    template <typename T> friend class MLCGSolverT;
    template <typename M> friend class GMRESMLMGT;
    template <typename T> friend class MLMGT;

    using MFType = MF;
    using FAB = typename MLLinOpT<MF>::FAB;
    using RT  = typename MLLinOpT<MF>::RT;

    using BCMode   = typename MLLinOpT<MF>::BCMode;
    using Location = typename MLLinOpT<MF>::Location;

    using BottomSolver = amrex::BottomSolver;
    using MultigridType = amrex::MultigridType;
    enum class CFStrategy : int {none,ghostnodes};

    MLMGT (MLLinOpT<MF>& a_lp);
    ~MLMGT ();

    MLMGT (MLMGT<MF> const&) = delete;
    MLMGT (MLMGT<MF> &&) = delete;
    MLMGT<MF>& operator= (MLMGT<MF> const&) = delete;
    MLMGT<MF>& operator= (MLMGT<MF> &&) = delete;

    /**
     * \brief Solve the multilevel system; optional \p checkpoint_file is for debugging only.
     *
     * \param a_sol          Per-level solution \p MF s (overwritten with the answer).
     * \param a_rhs          Per-level right-hand sides.
     * \param a_tol_rel      Relative residual tolerance.
     * \param a_tol_abs      Absolute residual tolerance.
     * \param checkpoint_file Optional checkpoint basename for dumping MLMG state (debug).
     * \return Composite infinity norm of the residual at the end of solve.
     */
    template <typename AMF>
    RT solve (const Vector<AMF*>& a_sol, const Vector<AMF const*>& a_rhs,
              RT a_tol_rel, RT a_tol_abs, const char* checkpoint_file = nullptr);

    /**
     * \brief Convenience initializer-list overload that forwards to the Vector-based solve.
     *
     * \param a_sol          Initializer list converted to a temporary Vector.
     * \param a_rhs          Initializer list converted to a temporary Vector.
     * \param a_tol_rel      Relative residual tolerance.
     * \param a_tol_abs      Absolute residual tolerance.
     * \param checkpoint_file Optional checkpoint basename for dumping MLMG state (debug).
     * \return Composite infinity norm of the residual at the end of solve.
     */
    template <typename AMF>
    RT solve (std::initializer_list<AMF*> a_sol,
              std::initializer_list<AMF const*> a_rhs,
              RT a_tol_rel, RT a_tol_abs, const char* checkpoint_file = nullptr);

    /**
     * \brief Apply MLMG as a right-preconditioner with relaxed tolerances.
     *
     * \param a_sol     Destination (acts like the correction); set to zero first.
     * \param a_rhs     Source residual that should be smoothed.
     * \param a_tol_rel Relative tolerance passed to the inner solve.
     * \param a_tol_abs Absolute tolerance passed to the inner solve.
     * \return Residual norm if converged before the last cycle, otherwise zero
     * (the residual after the last cycle is not computed).
     */
    RT precond (Vector<MF*> const& a_sol, Vector<MF const*> const& a_rhs,
                RT a_tol_rel, RT a_tol_abs);

    /**
     * \brief Populate gradient components of the converged solution.
     *
     * \param a_grad_sol Output gradient arrays (per level and direction) updated in place.
     * \param a_loc      Location to sample the gradient (face center by default).
     */
    template <typename AMF>
    void getGradSolution (const Vector<Array<AMF*,AMREX_SPACEDIM> >& a_grad_sol,
                          Location a_loc = Location::FaceCenter);

    /**
     * \brief Initializer-list convenience overload for getGradSolution.
     *
     * \param a_grad_sol Initializer list converted to a temporary Vector.
     * \param a_loc      Location to sample the gradient (face center by default).
     */
    template <typename AMF>
    void getGradSolution (std::initializer_list<Array<AMF*,AMREX_SPACEDIM>> a_grad_sol,
                          Location a_loc = Location::FaceCenter);

    /**
     * \brief Face-centered flux helper (``-b grad(phi)`` for ``alpha a - beta div(b grad)``).
     *
     * \param a_flux Destination arrays for per-face fluxes (per level).
     * \param a_loc  Location at which fluxes are evaluated.
     */
    template <typename AMF>
    void getFluxes (const Vector<Array<AMF*,AMREX_SPACEDIM> >& a_flux,
                    Location a_loc = Location::FaceCenter);

    /**
     * \brief Initializer-list convenience overload for getFluxes (face-centered).
     *
     * \param a_flux Initializer list converted to a temporary Vector.
     * \param a_loc  Location at which fluxes are evaluated.
     */
    template <typename AMF>
    void getFluxes (std::initializer_list<Array<AMF*,AMREX_SPACEDIM>> a_flux,
                    Location a_loc = Location::FaceCenter);

    /**
     * \brief Face-centered flux helper that accepts an explicit solution vector.
     *
     * \param a_flux Destination arrays for per-face fluxes (per level).
     * \param a_sol  Explicit solution vectors per level.
     * \param a_loc  Location at which fluxes are evaluated.
     */
    template <typename AMF>
    void getFluxes (const Vector<Array<AMF*,AMREX_SPACEDIM> >& a_flux,
                    const Vector<AMF*> & a_sol,
                    Location a_loc = Location::FaceCenter);

    /**
     * \brief Initializer-list convenience overload for the face-centered flux helper above.
     *
     * \param a_flux Initializer list converted to a temporary Vector.
     * \param a_sol  Initializer list of solution pointers converted to a Vector.
     * \param a_loc  Location at which fluxes are evaluated.
     */
    template <typename AMF>
    void getFluxes (std::initializer_list<Array<AMF*,AMREX_SPACEDIM>> a_flux,
                    std::initializer_list<AMF*>  a_sol,
                    Location a_loc = Location::FaceCenter);

    /**
     * \brief Cell-centered flux helper.
     *
     * \param a_flux Destination \p MF s (one per level).
     * \param a_loc  Location at which fluxes are evaluated (cell centers by default).
     */
    template <typename AMF>
    void getFluxes (const Vector<AMF*> & a_flux,
                    Location a_loc = Location::CellCenter);

    /**
     * \brief Initializer-list convenience overload for cell-centered fluxes.
     *
     * \param a_flux Initializer list of destination \p MF s.
     * \param a_loc  Location at which fluxes are evaluated.
     */
    template <typename AMF>
    void getFluxes (std::initializer_list<AMF*> a_flux,
                    Location a_loc = Location::CellCenter);

    /**
     * \brief Cell-centered flux helper that accepts an explicit solution vector.
     *
     * \param a_flux Destination \p MF s (one per level).
     * \param a_sol  Explicit solution \p MF s.
     * \param a_loc  Location at which fluxes are evaluated.
     */
    template <typename AMF>
    void getFluxes (const Vector<AMF*> & a_flux,
                    const Vector<AMF*> & a_sol,
                    Location a_loc = Location::CellCenter);

    /**
     * \brief Initializer-list convenience overload for the cell-centered flux helper above.
     *
     * \param a_flux Initializer list of destination \p MF s.
     * \param a_sol  Initializer list of solution \p MF s.
     * \param a_loc  Location at which fluxes are evaluated.
     */
    template <typename AMF>
    void getFluxes (std::initializer_list<AMF*> a_flux,
                    std::initializer_list<AMF*> a_sol,
                    Location a_loc = Location::CellCenter);

    /**
     * \brief Compute multilevel residuals `a_rhs - L(a_sol)` on each AMR level.
     *
     * \param a_res Residual \p MF s per level (output).
     * \param a_sol Solution \p MF s per level.
     * \param a_rhs Right-hand sides per level.
     */
    void compResidual (const Vector<MF*>& a_res, const Vector<MF*>& a_sol,
                       const Vector<MF const*>& a_rhs);

#ifdef AMREX_USE_EB
    /**
     * \brief Flux into the EB wall using the internally stored solution.
     *
     * \param a_eb_flux Per-level \p MF s that receive wall fluxes.
     */
    void getEBFluxes (const Vector<MF*>& a_eb_flux);
    /**
     * \brief Flux into the EB wall using an explicit solution vector.
     *
     * \param a_eb_flux Per-level \p MF s that receive wall fluxes.
     * \param a_sol     Explicit solution \p MF s per level.
     */
    void getEBFluxes (const Vector<MF*>& a_eb_flux, const Vector<MF*> & a_sol);
#endif

    /**
    * \brief ``out = L(in)``. Note that, if no actual solve is needed, one could
    * turn off multigrid coarsening by constructing a MLLinOp object
    * with an appropriate LPInfo object (e.g., with LPInfo().setMaxCoarseningLevel(0)).
    */
    void apply (const Vector<MF*>& out, const Vector<MF*>& in);

    /**
     * \brief Apply the linear operator as a preconditioner (`out = L(in)`).
     *
     * \param out Destination vectors (per level).
     * \param in  Source vectors (per level).
     */
    void applyPrecond (const Vector<MF*>& out, const Vector<MF*>& in);

    [[nodiscard]] int getVerbose () const { return verbose; }
    [[nodiscard]] int getBottomVerbose () const { return bottom_verbose; }

    //! Increase the indentation used when printing solver logs.
    void incPrintIdentation ();
    //! Decrease the indentation used when printing solver logs.
    void decPrintIdentation ();

    /**
     * \brief Control behavior when the solve fails to converge or blows up.
     *
     * \param t True to throw \p MLMGT::error on failure; false to call
     *          \c Abort.  \p solve() always returns the composite residual
     *          norm regardless of this setting.
     */
    void setThrowException (bool t) noexcept { throw_exception = t; }
    /**
     * \brief Set the main solver verbosity (0 silent).
     *
     * \param v Verbosity level forwarded to MLMG.
     */
    void setVerbose (int v) noexcept { verbose = v; }
    /**
     * \brief Cap the number of MLMG iterations executed.
     *
     * \param n Maximum iterations per solve (may include FMG cycles).
     */
    void setMaxIter (int n) noexcept { max_iters = n; }
    /**
     * \brief Cap the number of FMG cycles executed.
     *
     * \param n Maximum FMG cycles per solve.
     */
    void setMaxFmgIter (int n) noexcept { max_fmg_iters = n; }
    /**
     * \brief Set the number of fixed MLMG iterations (convergence
     * may still exit early if the residual is already small).
     *
     * \param nit Target number of iterations.
     */
    void setFixedIter (int nit) noexcept { do_fixed_number_of_iters = nit; }
    /**
     * \brief Set how many MLMG iterations the preconditioner executes
     * per Krylov call (still subject to early-convergence checks).
     *
     * \param nit Target number of inner iterations.
     */
    void setPrecondIter (int nit) noexcept { max_precond_iters = nit; }

    /**
     * \brief Number of pre-smoothing passes per V-cycle.
     *
     * \param n Pre-smoothing iterations.
     */
    void setPreSmooth (int n) noexcept { nu1 = n; }
    /**
     * \brief Number of post-smoothing passes per V-cycle.
     *
     * \param n Post-smoothing iterations.
     */
    void setPostSmooth (int n) noexcept { nu2 = n; }
    /**
     * \brief Number of smoothing passes when MLMG is used standalone (final smooth).
     *
     * \param n Final smoothing iterations.
     */
    void setFinalSmooth (int n) noexcept { nuf = n; }
    /**
     * \brief Additional smoothing passes executed after the bottom solver.
     *
     * \param n Bottom smoother iterations.
     */
    void setBottomSmooth (int n) noexcept { nub = n; }

    /**
     * \brief Select the bottom solver type (e.g., CG, BiCGStab, Hypre, PETSc).
     *
     * \param s Bottom solver enum.
     */
    void setBottomSolver (BottomSolver s) noexcept { bottom_solver = s; }
    [[nodiscard]] BottomSolver getBottomSolver () const noexcept { return bottom_solver; }

    //! Select how AMR level 0 is solved. See MultigridType.
    void setMultigridType (MultigridType t) noexcept { multigrid_type = t; }
    [[nodiscard]] MultigridType getMultigridType () const noexcept { return multigrid_type; }
    //! Whether the last solve used AlgMG on AMR level 0 (always in the
    //! algebraic type, after the switch in the hybrid type).
    [[nodiscard]] bool usedAlgMG () const noexcept { return m_algmg_active; }

    /**
     * \brief Adjust the AlgMG solvers MLMG builds (level 0 and bottom).
     *
     * The callback runs once, when a solver is built for an assembled
     * matrix, so it can set the multigrid parameters (Krylov acceleration,
     * smoother, interpolation, strength, coarsening) without repeating the
     * setup. MLMG applies its own bottom tolerances, iteration limit,
     * verbosity, exception and singularity settings on every solve; those
     * cannot be changed here.
     */
    void setAlgMGOptions (std::function<void(AlgMG<RT>&)> f) {
        m_algmg_options = std::move(f);
        m_algmg_bottom.reset();
        m_algmg_level0.reset();
    }

    /**
     * \brief Hybrid mode: switch to AlgMG when the residual has not dropped
     * by \p rate per iteration on average over the last \p window
     * iterations (defaults 0.8 and 4).
     */
    void setHybridStallCriterion (int window, RT rate) noexcept {
        hybrid_stall_window = window; hybrid_stall_rate = rate;
    }
    //! Hybrid mode: switch to AlgMG when the residual exceeds \p f times the
    //! best residual so far (default 10).
    void setHybridDivergenceFactor (RT f) noexcept { hybrid_divergence_factor = f; }
    /**
     * \brief Select the coarse-fine synchronization strategy.
     *
     * \param a_cf_strategy Strategy enum governing CF handling.
     */
    void setCFStrategy (CFStrategy a_cf_strategy) noexcept {cf_strategy = a_cf_strategy;}
    /**
     * \brief Verbosity for the bottom solver (0 silent).
     *
     * \param v Bottom-solver verbosity level.
     */
    void setBottomVerbose (int v) noexcept { bottom_verbose = v; }
    /**
     * \brief Cap the number of iterations inside the bottom solver.
     *
     * \param n Maximum iterations for the bottom solve.
     */
    void setBottomMaxIter (int n) noexcept { bottom_maxiter = n; }
    /**
     * \brief Relative tolerance for the bottom solver.
     *
     * \param t Relative tolerance.
     */
    void setBottomTolerance (RT t) noexcept { bottom_reltol = t; bottom_reltol_set = true; }
    /**
     * \brief Absolute tolerance for the bottom solver (not used by AlgMG and PETSc).
     *
     * \param t Absolute tolerance.
     */
    void setBottomToleranceAbs (RT t) noexcept { bottom_abstol = t;}
    [[nodiscard]] RT getBottomToleranceAbs () const noexcept{ return bottom_abstol; }

    [[deprecated("Use MLMG::setConvergenceNormType() instead.")]]
    /**
     * \brief Deprecated flag for forcing B-norm convergence checks.
     *
     * \param flag Nonzero to always use the B-norm.
     */
    void setAlwaysUseBNorm (int flag) noexcept;

    /**
     * \brief Choose the norm used for convergence tests.
     *
     * \param norm Norm type (residual, RHS, etc.).
     */
    void setConvergenceNormType (MLMGNormType norm) noexcept { norm_type = norm; }

    /**
     * \brief Force a FillBoundary at the end of the solve (nonzero enables).
     *
     * \param flag Nonzero to fill BCs after convergence.
     */
    void setFinalFillBC (int flag) noexcept { final_fill_bc = flag; }

    [[nodiscard]] int numAMRLevels () const noexcept { return namrlevs; }

    /**
     * \brief Enable (`flag!=0`) or disable the N-solve path.
     *
     * \param flag Nonzero enables N-solve support.
     */
    void setNSolve (int flag) noexcept { do_nsolve = flag; }
    /**
     * \brief Set the tile size used for N-solve builds.
     *
     * \param s Grid size hint for N-solve.
     */
    void setNSolveGridSize (int s) noexcept { nsolve_grid_size = s; }

    /**
     * \brief Control implicit GPU synchronization inside solve() and the
     * other functions that run the operator (apply(), applyPrecond(),
     * compResidual(), getFluxes(), getGradSolution(), getEBFluxes()).
     *
     * When enabled and the operator supports it
     * (MLLinOp::supportsNoGpuSync(), true for AMReX's operators), these
     * functions run in a Gpu::StreamOrderedRegion: MFIter loops still use
     * multiple GPU streams, but the host does not wait for the GPU at the end
     * of each loop.  The GPU streams are synchronized once when the function
     * returns, unless the caller is already in a Gpu::NoSyncRegion.  If the operator
     * does not support it, an explicit setNoGpuSync(true) has no effect and
     * the first solve() says so when verbose >= 1.
     *
     * \param do_not_sync True skips the implicit syncs.  Default is true.
     */
    void setNoGpuSync (bool do_not_sync) noexcept { do_no_sync_gpu = do_not_sync; }

#if defined(AMREX_USE_HYPRE) && (AMREX_SPACEDIM > 1)
    /**
     * \brief Select which Hypre interface to use (IJ, Struct, etc.).
     *
     * \param f Hypre interface enum.
     */
    void setHypreInterface (Hypre::Interface f) noexcept {
        // must use ij interface for EB
#ifndef AMREX_USE_EB
        hypre_interface = f;
#else
        amrex::ignore_unused(f);
#endif
    }

    /**
     * \brief Set the namespace in the input file for parsing HYPRE-specific options.
     *
     * \param prefix ParmParse prefix used to read Hypre options.
     */
    void setHypreOptionsNamespace(const std::string& prefix) noexcept
    {
        hypre_options_namespace = prefix;
    }

    //! Use legacy Hypre defaults when \p l is true.
    void setHypreOldDefault (bool l) noexcept {hypre_old_default = l;}
    //! Set Hypre relax type \p n (see Hypre docs).
    void setHypreRelaxType (int n) noexcept {hypre_relax_type = n;}
    //! Set Hypre relax order \p n.
    void setHypreRelaxOrder (int n) noexcept {hypre_relax_order = n;}
    //! Set the number of Hypre relaxation sweeps \p n.
    void setHypreNumSweeps (int n) noexcept {hypre_num_sweeps = n;}
    //! Set the Hypre strength-of-connection threshold \p t.
    void setHypreStrongThreshold (Real t) noexcept {hypre_strong_threshold = t;}
#endif

    /**
     * \brief Build boundary caches needed by getFluxes()/compFluxes.
     *
     * \param a_sol Solution \p MF s per level (const pointers).
     */
    void prepareForFluxes (Vector<MF const*> const& a_sol);

    /**
     * \brief Prepare linear operators, coefficients, and RHS data prior to solving.
     *
     * \param a_sol Initial guesses per level (updated in place as needed).
     * \param a_rhs Right-hand sides per level.
     */
    template <typename AMF>
    void prepareForSolve (Vector<AMF*> const& a_sol, Vector<AMF const*> const& a_rhs);

    //! Set up sol and rhs from the user's data.
    template <typename AMF>
    void prepareSolRHS (Vector<AMF*> const& a_sol, Vector<AMF const*> const& a_rhs);

    //! Allocate (first solve) and zero the work arrays.
    void prepareWorkArrays ();

    //! Prepare the NSolve path.
    void prepareForNSolve ();

    //! Finalize operator-dependent metadata before iterating.
    void prepareLinOp ();

    //! Prepare preconditioner-specific caches (e.g., boundary data).
    void preparePrecond ();

    /**
     * \brief Execute a single multigrid iteration (FMG or V-cycle).
     *
     * \param iter Iteration index (starting at zero).
     */
    void oneIter (int iter);

    //! Mixed precision: one multigrid iteration on the single precision copy.
    void spIter (int iter);
    //! Mixed precision: set up the single precision multigrid solver.
    void prepareForSPSolve ();

    /**
     * \brief Execute a per-level mini cycle.
     *
     * \param amrlev AMR level that triggers the synchronization.
     */
    void miniCycle (int amrlev);

    /**
     * \brief Run a multigrid V-cycle on (\p amrlev,\p mglev).
     *
     * \param amrlev AMR level index whose V-cycle is executed.
     * \param mglev  Multigrid level index that seeds the descent.
     */
    void mgVcycle (int amrlev, int mglev);
    //! Run an FMG cycle starting from the coarsest grid.
    void mgFcycle ();

    //! Execute the configured bottom solver (Hypre, PETSc, CG, etc.).
    void bottomSolve ();
    /**
     * \brief Perform an NSolve using an MLMGT wrapper.
     *
     * \param a_solver Helper solver object.
     * \param a_sol    Nodal solution updated in place.
     * \param a_rhs    Nodal RHS.
     */
    void NSolve (MLMGT<MF>& a_solver, MF& a_sol, MF& a_rhs);
    //! Execute the actual bottom solve after pre-smoothing and restriction.
    void actualBottomSolve ();

    /**
     * \brief Post CG smoothing.
     *
     * \param ret Return code of the previous CG solver.
     * \param niters Number of iterations of the previous CG solver to record
     *               for getNumCGIters().  Pass a negative number if it has
     *               already been recorded (e.g., by bottomSolveWithCG).
     */
    void postCG (int ret, int niters = -1);

    /**
     * \brief Compute the composite residual norm up to AMR level \p amrlevmax.
     *
     * \param amrlevmax Finest AMR level included in the composite norm.
     */
    void computeMLResidual (int amrlevmax);
    /**
     * \brief Compute the residual on AMR level \p alev.
     *
     * \param alev AMR level whose residual is refreshed.
     */
    void computeResidual (int alev);
    /**
     * \brief Residual update using coarse solution / fine correction.
     *
     * \param calev Coarse AMR level index.
     * \param falev Fine AMR level index.
     */
    void computeResWithCrseSolFineCor (int calev, int falev);
    /**
     * \brief Residual update using coarse correction / fine correction.
     *
     * \param falev Fine AMR level index supplying the correction.
     */
    void computeResWithCrseCorFineCor (int falev);
    /**
     * \brief Interpolate corrections onto AMR level \p alev.
     *
     * \param alev AMR level receiving the correction.
     */
    void interpCorrection (int alev);
    /**
     * \brief Interpolate corrections on (\p alev,\p mglev).
     *
     * \param alev AMR level index.
     * \param mglev Multigrid level index.
     */
    void interpCorrection (int alev, int mglev);
    /**
     * \brief Add interpolated corrections to (\p alev,\p mglev) data.
     *
     * \param alev AMR level index.
     * \param mglev Multigrid level index.
     */
    void addInterpCorrection (int alev, int mglev);

    /**
     * \brief Compute the residual of the correction equation on (\p amrlev,\p mglev).
     *
     * \param amrlev AMR level index.
     * \param mglev  Multigrid level index.
     */
    void computeResOfCorrection (int amrlev, int mglev);

    /**
     * \brief Infinity norm of the residual on level \p alev.
     *
     * \param alev  AMR level index.
     * \param local True to skip MPI reductions.
     */
    RT ResNormInf (int alev, bool local = false);
    /**
     * \brief Composite infinity norm of the residual up to level \p alevmax.
     *
     * \param alevmax Finest AMR level included.
     * \param local   True to skip MPI reductions.
     */
    RT MLResNormInf (int alevmax, bool local = false);
    /**
     * \brief Composite infinity norm of the RHS.
     *
     * \param local True to skip MPI reductions.
     */
    RT MLRhsNormInf (bool local = false);

    //! Adjust RHS/solution to satisfy null-space constraints.
    void makeSolvable ();
    /**
     * \brief Adjust a field on (\p amrlev,\p mglev) to satisfy null-space constraints.
     *
     * \param amrlev AMR level index.
     * \param mglev  Multigrid level index.
     * \param mf     \p MF updated in place.
     */
    void makeSolvable (int amrlev, int mglev, MF& mf);

#if defined(AMREX_USE_HYPRE) && (AMREX_SPACEDIM > 1)
    /**
     * \brief Hypre-based bottom solver (enabled for MultiFab,
     * single-component solves only).
     *
     * \param x Solution vector updated in place.
     * \param b Right-hand side.
     */
    template <class TMF=MF>
    requires (std::same_as<TMF,MultiFab>)
    void bottomSolveWithHypre (MF& x, const MF& b);
#endif

#if defined(AMREX_USE_PETSC) && (AMREX_SPACEDIM > 1)
    /**
     * \brief PETSc-based bottom solver (MultiFab only,
     * single-component solves only).
     *
     * \param x Solution vector updated in place.
     * \param b Right-hand side.
     */
    template <class TMF=MF>
    requires (std::same_as<TMF,MultiFab>)
    void bottomSolveWithPETSc (MF& x, const MF& b);
#endif

    /**
     * \brief Bottom solve using CG/BiCGStab implemented in MLCGSolverT.
     *
     * \param x    Solution vector updated in place.
     * \param b    Right-hand side.
     * \param type Krylov flavor (CG or BiCGStab).
     * \return Status code from the Krylov solver.
     */
    int bottomSolveWithCG (MF& x, const MF& b, typename MLCGSolverT<MF>::Type type);

    //! AlgMG on the bottom MG level (MultiFab, single component only).
    template <class TMF=MF>
    requires (std::same_as<TMF,MultiFab>)
    void bottomSolveWithAlgMG (MF& x, const MF& b);

    //! AlgMG on the finest MG level of AMR level 0: res[0][0] -> cor[0][0]
    //! (one V-cycle in preconditioner mode).
    template <class TMF=MF>
    requires (std::same_as<TMF,MultiFab>)
    void algmgLevel0Solve ();

    template <class TMF=MF>
    requires (std::same_as<TMF,MultiFab>)
    //! MLMG's own settings every solve; the user's options only when `with_options`.
    void configureAlgMG (MLAlgMG& s, bool singular, bool with_options);

    template <class TMF=MF>
    requires (std::same_as<TMF,MultiFab>)
    //! Solve with the cached AlgMG solver: one V-cycle as a preconditioner.
    void algmgSolve (MLAlgMG& s, MF& x, MF const& b);

    //! Hybrid mode: is it time to give up on the geometric phase? `norms`
    //! holds the residual norms of the geometric iterations so far.
    [[nodiscard]] bool hybridShouldSwitch (Vector<RT> const& norms, RT max_norm,
                                           RT best_norm, std::string& reason) const;

    [[nodiscard]] RT getInitRHS () const noexcept { return m_rhsnorm0; }
    // Initial composite residual
    [[nodiscard]] RT getInitResidual () const noexcept { return m_init_resnorm0; }
    // Final composite residual
    [[nodiscard]] RT getFinalResidual () const noexcept { return m_final_resnorm0; }
    // Residuals on the *finest* AMR level after each iteration
    [[nodiscard]] Vector<RT> const& getResidualHistory () const noexcept { return m_iter_fine_resnorm0; }
    [[nodiscard]] int getNumIters () const noexcept { return m_iter_fine_resnorm0.size(); }
    [[nodiscard]] Vector<int> const& getNumCGIters () const noexcept { return m_niters_cg; }

    MLLinOpT<MF>& getLinOp () { return linop; }

private:

    bool precond_mode = false;
    bool throw_exception = false;
    int verbose = 1;

    int max_iters = 200;
    int do_fixed_number_of_iters = 0;
    int max_precond_iters = 1;

    int nu1 = 2;       //!< pre
    int nu2 = 2;       //!< post
    int nuf = 8;       //!< when smoother is used as bottom solver
    int nub = 0;       //!< additional smoothing after bottom cg solver

    int max_fmg_iters = 0;

    BottomSolver bottom_solver = BottomSolver::Default;
    CFStrategy cf_strategy     = CFStrategy::none;
    int  bottom_verbose        = 0;
    int  bottom_maxiter        = 200;
    RT bottom_reltol = std::is_same<RT,double>() ? RT(1.e-4) : RT(1.e-3);
    bool bottom_reltol_set = false; // by the user, not the default
    RT bottom_abstol = RT(-1.0);

    MLMGNormType norm_type = MLMGNormType::greater;

    MultigridType multigrid_type = MultigridType::geometric;
    bool m_algmg_active = false;         //!< AlgMG solves AMR level 0 in this solve
    int hybrid_stall_window = 4;
    RT hybrid_stall_rate = RT(0.8);
    RT hybrid_divergence_factor = RT(10.0);
    RT m_algmg_reltol = RT(0);           //!< AlgMG tolerance of the current iteration
    std::function<void(AlgMG<RT>&)> m_algmg_options;
    std::unique_ptr<MLAlgMG> m_algmg_bottom;
    std::unique_ptr<MLAlgMG> m_algmg_level0;

    int final_fill_bc = 0;

    MLLinOpT<MF>& linop;
    int ncomp;
    int namrlevs;
    int finest_amr_lev;

    bool linop_prepared = false;
    Long solve_called = 0;

    //! N Solve
    int do_nsolve = false;
    int nsolve_grid_size = 16;
    std::unique_ptr<MLLinOpT<MF>> ns_linop;
    std::unique_ptr<MLMGT<MF>> ns_mlmg;
    std::unique_ptr<MF> ns_sol;
    std::unique_ptr<MF> ns_rhs;

    //! Mixed precision: multigrid on the operator's single precision copy
    std::unique_ptr<MLMGT<fMultiFab>> m_sp_mlmg;
    int m_sp_linop_count = 0; //!< the copy m_sp_mlmg was built on

    [[nodiscard]] IntVect ngSol () const {
        IntVect ng(1);
        if (linop.hasHiddenDimension()) { ng[linop.hiddenDirection()] = 0; }
        return ng;
    }

    std::string print_ident;

    std::optional<bool> do_no_sync_gpu; // unset: true
    bool no_sync_gpu_msg_printed = false;

    //! HYPRE
#if defined(AMREX_USE_HYPRE) && (AMREX_SPACEDIM > 1)
    // Hypre::Interface hypre_interface = Hypre::Interface::structed;
    // Hypre::Interface hypre_interface = Hypre::Interface::semi_structed;
    Hypre::Interface hypre_interface = Hypre::Interface::ij;

    std::unique_ptr<Hypre> hypre_solver;
    std::unique_ptr<MLMGBndryT<MF>> hypre_bndry;
    std::unique_ptr<HypreNodeLap> hypre_node_solver;

    std::string hypre_options_namespace = "hypre";
    bool hypre_old_default = HypreDefaults::old_default;
    int hypre_relax_type = HypreDefaults::relax_type;
    int hypre_relax_order = HypreDefaults::relax_order;
    int hypre_num_sweeps = 2;  // Sweeps on each level
    Real hypre_strong_threshold = 0.25; // HYPRE default is 0.25
#endif

    //! PETSc
#if defined(AMREX_USE_PETSC) && (AMREX_SPACEDIM > 1)
    std::unique_ptr<PETScABecLap> petsc_solver;
    std::unique_ptr<MLMGBndryT<MF>> petsc_bndry;
#endif

    /**
    * \brief To avoid confusion, terms like sol, cor, rhs, res, ... etc. are
    * in the frame of the original equation, not the correction form
    */
    Vector<MF> sol;      //!< Might be alias to argument a_sol
    Vector<MF> rhs;      //!< Copy of original rhs
                         //! L(sol) = rhs

    Vector<int> sol_is_alias;

    /**
    * \brief First Vector: Amr levels.  0 is the coarest level
    * Second Vector: MG levels.  0 is the finest level
    */
    Vector<Vector<MF> > res;     //! = rhs - L(sol)
    Vector<Vector<MF> > cor;     //!< L(cor) = res
    Vector<Vector<MF> > cor_hold;
    Vector<Vector<MF> > rescor;  //!< = res - L(cor)
                                 //!  Residual of the correction form

    enum timer_types { solve_time=0, iter_time, bottom_time, ntimers };
    Vector<double> timer;

    RT m_rhsnorm0 = RT(-1.0);
    RT m_init_resnorm0 = RT(-1.0);
    RT m_final_resnorm0 = RT(-1.0);
    Vector<int> m_niters_cg;
    Vector<RT> m_iter_fine_resnorm0; // Residual for each iteration at the finest level

    /**
     * \brief Write a checkpoint of the current MLMG state (sol, rhs, tolerances).
     *
     * \param a_sol      Solution \p MF s (one per level).
     * \param a_rhs      Right-hand sides (one per level).
     * \param a_tol_rel  Relative tolerance used for the solve.
     * \param a_tol_abs  Absolute tolerance used for the solve.
     * \param a_file_name Output basename for the checkpoint files.
     */
    void checkPoint (const Vector<MultiFab*>& a_sol,
                     const Vector<MultiFab const*>& a_rhs,
                     RT a_tol_rel, RT a_tol_abs, const char* a_file_name) const;

};

template <typename MF>
MLMGT<MF>::MLMGT (MLLinOpT<MF>& a_lp)
    : linop(a_lp), ncomp(a_lp.getNComp()), namrlevs(a_lp.NAMRLevels()),
      finest_amr_lev(a_lp.NAMRLevels()-1)
{}

template <typename MF> MLMGT<MF>::~MLMGT () = default;

template <typename MF>
void
MLMGT<MF>::setAlwaysUseBNorm (int flag) noexcept
{
    if (flag) {
        norm_type = MLMGNormType::bnorm;
    } else {
        norm_type = MLMGNormType::greater;
    }
}

template <typename MF>
template <typename AMF>
auto
MLMGT<MF>::solve (std::initializer_list<AMF*> a_sol,
                  std::initializer_list<AMF const*> a_rhs,
                  RT a_tol_rel, RT a_tol_abs, const char* checkpoint_file) -> RT
{
    return solve(Vector<AMF*>(std::move(a_sol)),
                 Vector<AMF const*>(std::move(a_rhs)),
                 a_tol_rel, a_tol_abs, checkpoint_file);
}

template <typename MF>
template <typename AMF>
auto
MLMGT<MF>::solve (const Vector<AMF*>& a_sol, const Vector<AMF const*>& a_rhs,
                  RT a_tol_rel, RT a_tol_abs, const char* checkpoint_file) -> RT
{
    BL_PROFILE("MLMG::solve()");

    // With setNoGpuSync(true) (the default) and an operator that supports
    // it, run the whole solve in a stream-ordered region.  The RAII object
    // restores the previous state (also when an exception is thrown), and
    // synchronizes the GPU streams on exit unless the caller was already in
    // a NoSync region.
    std::optional<Gpu::DeferredSyncRegion> deferred_sync_region;
    if (do_no_sync_gpu.value_or(true) && linop.supportsNoGpuSync()) {
        deferred_sync_region.emplace();
    }
#ifdef AMREX_USE_GPU
    else if (do_no_sync_gpu.value_or(false) && (verbose >= 1) && !no_sync_gpu_msg_printed) {
        no_sync_gpu_msg_printed = true;
        amrex::Print() << print_ident << "MLMG: setNoGpuSync(true) ignored, "
                       << "the operator does not support it (see MLLinOp::supportsNoGpuSync)\n";
    }
#endif

    if constexpr (std::is_same<AMF,MultiFab>()) {
        if (checkpoint_file != nullptr) {
            checkPoint(a_sol, a_rhs, a_tol_rel, a_tol_abs, checkpoint_file);
        }
    }

    if ((bottom_solver == BottomSolver::custom) && !linop.supportCustomBottomSolver()) {
        bottom_solver = BottomSolver::Default;
    }

    if (bottom_solver == BottomSolver::Default) {
        bottom_solver = linop.getDefaultBottomSolver();
    }

    // The assembled EB stencils support at most third order.
    bool eb_linop = false;
#ifdef AMREX_USE_EB
    if constexpr (IsFabArray_v<AMF>) {
        eb_linop = dynamic_cast<EBFArrayBoxFactory const*>(linop.Factory(0)) != nullptr;
    }
#endif
    amrex::ignore_unused(eb_linop);

#if (defined(AMREX_USE_HYPRE) || defined(AMREX_USE_PETSC)) && (AMREX_SPACEDIM > 1)
    if constexpr (IsFabArray_v<AMF>) {
        if (bottom_solver == BottomSolver::hypre || bottom_solver == BottomSolver::petsc) {
            if (eb_linop) {
                linop.setMaxOrder(std::min(3, linop.getMaxOrder()));
            }
#ifdef AMREX_USE_HYPRE
            else if (bottom_solver == BottomSolver::hypre && hypre_interface != Hypre::Interface::ij) {
                linop.setMaxOrder(std::min(3, linop.getMaxOrder())); // 4 needs the IJ interface
            }
#endif
        }
    }
#endif
    if (bottom_solver == BottomSolver::algmg || multigrid_type != MultigridType::geometric) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(linop.supportsAlgMG() && ncomp == 1,
            "MLMG: AlgMG is not available for this operator (single-component cell and nodal operators only)");
        // The algebraic correction has zero ghost cells.
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(cf_strategy != CFStrategy::ghostnodes || linop.getNGrow() == 0,
            "MLMG: AlgMG does not support the ghostnodes strategy with ghost cells");
        // The matrix must match the operator.
        if (eb_linop) {
            linop.setMaxOrder(std::min(3, linop.getMaxOrder()));
        }
    }

    bool is_nsolve = linop.m_parent;

    m_algmg_active = (multigrid_type == MultigridType::algebraic);
    const bool hybrid = (multigrid_type == MultigridType::hybrid) && !is_nsolve;
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!(do_nsolve && multigrid_type != MultigridType::geometric),
                                     "MLMG: NSolve requires the geometric multigrid type");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!(hybrid && do_fixed_number_of_iters != 0),
        "MLMG: the hybrid multigrid type needs a convergence test; as a preconditioner or with a fixed number of iterations use geometric or algebraic");

    // Mixed precision: the residual and the solution update are in double,
    // the multigrid cycles run on the operator's single precision copy.
    const bool mixed = (linop.m_sp_linop != nullptr);
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!linop.info.mixed_precision || (mixed && linop.supportsMixedPrecision()),
                                     "MLMG: this operator does not support mixed precision");
    if (mixed) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(multigrid_type == MultigridType::geometric
                                         && cf_strategy != CFStrategy::ghostnodes,
            "MLMG: mixed precision needs geometric multigrid without ghost nodes");
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(bottom_solver != BottomSolver::hypre
                                         && bottom_solver != BottomSolver::petsc
                                         && bottom_solver != BottomSolver::algmg
                                         && bottom_solver != BottomSolver::custom,
            "MLMG: mixed precision supports the smoother, CG and BiCGStab bottom solvers only");
    }

    auto solve_start_time = amrex::second();

    RT& composite_norminf = m_final_resnorm0;

    m_niters_cg.clear();
    m_iter_fine_resnorm0.clear();

    prepareForSolve(a_sol, a_rhs);

    // A one-cycle preconditioner on one cell-centered AMR level starts from
    // zero, so res = rhs, and it needs no norms.
    const bool precond_one_cycle = precond_mode && namrlevs == 1 && !mixed
        && do_fixed_number_of_iters == 1 && linop.isCellCentered();

    if (precond_one_cycle) {
        LocalCopy(res[0][0], rhs[0], 0, 0, ncomp, IntVect(0));
    } else {
        computeMLResidual(finest_amr_lev);
    }

    bool local = true;
    RT resnorm0 = precond_one_cycle ? RT(0.0) : MLResNormInf(finest_amr_lev, local);
    RT rhsnorm0 = precond_one_cycle ? RT(0.0) : MLRhsNormInf(local);
    if (!is_nsolve && !precond_one_cycle) {
        ParallelAllReduce::Max<RT>({resnorm0, rhsnorm0}, ParallelContext::CommunicatorSub());

        if (verbose >= 1)
        {
            amrex::Print() << print_ident << "MLMG: Initial rhs               = " << rhsnorm0 << "\n"
                           << print_ident << "MLMG: Initial residual (resid0) = " << resnorm0 << "\n";
        }
    }

    m_init_resnorm0 = resnorm0;
    m_rhsnorm0 = rhsnorm0;

    if (!is_nsolve && !amrex::isfinite(std::max(resnorm0, rhsnorm0))) {
        if ( throw_exception ) {
            throw error("MLMG: rhs or initial residual is not finite.");
        } else {
            amrex::Abort("MLMG: rhs or initial residual is not finite");
        }
    }

    RT max_norm = resnorm0;
    std::string norm_name = "resid0";
    switch (norm_type) {
        case MLMGNormType::greater:
            if (rhsnorm0 >= resnorm0) {
                norm_name = "bnorm";
                max_norm = rhsnorm0;
            } else {
                norm_name = "resid0";
                max_norm = resnorm0;
            }
            break;
        case MLMGNormType::bnorm:
            norm_name = "bnorm";
            max_norm = rhsnorm0;
            break;
        case MLMGNormType::resnorm:
            norm_name = "resid0";
            max_norm = resnorm0;
            break;
    }

    const RT res_target = std::max(a_tol_abs, std::max(a_tol_rel,std::numeric_limits<RT>::epsilon())*max_norm);

    if (!is_nsolve && !precond_one_cycle && resnorm0 <= res_target) {
        composite_norminf = resnorm0;
        if (verbose >= 1) {
            amrex::Print() << print_ident << "MLMG: No iterations needed\n";
        }
    } else {
        auto iter_start_time = amrex::second();
        bool converged = false;

        // Hybrid: keep the best iterate so far, starting with the initial guess.
        // The switch tests use the residual MLMG reports: the finest level
        // until it converges, then the composite one.
        Vector<MF> best_sol;
        Vector<RT> hybrid_norms;
        bool hybrid_composite = false; // the reported residual became the composite one
        RT best_norm = resnorm0;
        if (hybrid) {
            if (namrlevs > 1) { best_norm = ResNormInf(finest_amr_lev); }
            best_sol.resize(namrlevs);
            for (int alev = 0; alev < namrlevs; ++alev) {
                const IntVect ng = nGrowVect(sol[alev]);
                best_sol[alev] = linop.make(alev, 0, ng);
                LocalCopy(best_sol[alev], sol[alev], 0, 0, ncomp, ng);
            }
        }

        int niters = do_fixed_number_of_iters ? do_fixed_number_of_iters : max_iters;
        for (int iter = 0; iter < niters; ++iter)
        {
            // AlgMG solving all of AMR level 0 gets the reduction still needed
            // (one AMR level; 2-norm for max-norm, MLMG checks its own residual)
            // or 1e-2 (several; the finer levels' V-cycles rarely do better),
            // if looser than bottom_reltol.
            m_algmg_reltol = bottom_reltol;
            if (!is_nsolve && !do_fixed_number_of_iters && (m_algmg_active || linop.NMGLevels(0) == 1)) {
                RT const resnorm = (iter == 0) ? resnorm0 : composite_norminf;
                m_algmg_reltol = std::max(bottom_reltol, (namrlevs == 1) ? res_target/resnorm : RT(1.e-2));
            }

            if (mixed) {
                spIter(iter);
            } else {
                oneIter(iter);
            }

            // A preconditioner does not need the residual after its last cycle.
            if (precond_mode && iter+1 == do_fixed_number_of_iters) {
                composite_norminf = RT(0.0);
                break;
            }

            converged = false;

            // Test convergence on the fine amr level
            if (mixed) {
                computeMLResidual(finest_amr_lev); // the next spIter needs every level
            } else {
                computeResidual(finest_amr_lev);
            }

            if (is_nsolve) { continue; }

            RT fine_norminf = ResNormInf(finest_amr_lev);
            m_iter_fine_resnorm0.push_back(fine_norminf);
            composite_norminf = fine_norminf;
            if (verbose >= 2) {
                amrex::Print() << print_ident << "MLMG: Iteration " << std::setw(3) << iter+1 << " Fine resid/"
                               << norm_name << " = " << fine_norminf/max_norm << "\n";
            }
            bool fine_converged = (fine_norminf <= res_target);

            if (namrlevs == 1 && fine_converged) {
                converged = true;
            } else if (fine_converged) {
                // finest level is converged, but we still need to test the coarse levels
                if (!mixed) { computeMLResidual(finest_amr_lev-1); }
                RT crse_norminf = MLResNormInf(finest_amr_lev-1);
                if (verbose >= 2) {
                    amrex::Print() << print_ident << "MLMG: Iteration " << std::setw(3) << iter+1
                                   << " Crse resid/" << norm_name << " = "
                                   << crse_norminf/max_norm << "\n";
                }
                converged = (crse_norminf <= res_target);
                composite_norminf = std::max(fine_norminf, crse_norminf);
            } else {
                converged = false;
            }

            if (converged) {
                if (verbose >= 1) {
                    amrex::Print() << print_ident << "MLMG: Final Iter. " << iter+1
                                   << " resid, resid/" << norm_name << " = "
                                   << composite_norminf << ", "
                                   << composite_norminf/max_norm << "\n";
                }
                break;
            } else {
                if (hybrid && !m_algmg_active) {
                    if (fine_converged && !hybrid_composite) {
                        // The reported residual now includes the coarse levels:
                        // restart the comparisons from this iterate.
                        hybrid_composite = true;
                        hybrid_norms.clear();
                        best_norm = composite_norminf;
                        for (int alev = 0; alev < namrlevs; ++alev) {
                            LocalCopy(best_sol[alev], sol[alev], 0, 0, ncomp, nGrowVect(sol[alev]));
                        }
                    }
                    hybrid_norms.push_back(composite_norminf);
                    std::string reason;
                    bool do_switch = hybridShouldSwitch(hybrid_norms, max_norm,
                                                        best_norm, reason);
                    if (!do_switch && iter+1 == niters) {
                        do_switch = true;
                        reason = "not converged";
                    }
                    if (do_switch) {
                        if (verbose >= 1) {
                            amrex::Print() << print_ident << "MLMG: " << reason << " after "
                                           << iter+1 << " iterations, switching to AlgMG on AMR level 0\n";
                        }
                        if (!amrex::isfinite(composite_norminf) || composite_norminf > best_norm) {
                            for (int alev = 0; alev < namrlevs; ++alev) {
                                LocalCopy(sol[alev], best_sol[alev], 0, 0, ncomp, nGrowVect(sol[alev]));
                            }
                            computeResidual(finest_amr_lev);
                            composite_norminf = best_norm;
                            if (verbose >= 2) {
                                amrex::Print() << print_ident << "MLMG: restarting from the best iterate, resid/"
                                               << norm_name << " = " << best_norm/max_norm << "\n";
                            }
                        }
                        m_algmg_active = true;
                        niters = iter + 1 + max_iters;
                        continue;
                    }
                    if (composite_norminf < best_norm) {
                        best_norm = composite_norminf;
                        for (int alev = 0; alev < namrlevs; ++alev) {
                            LocalCopy(best_sol[alev], sol[alev], 0, 0, ncomp, nGrowVect(sol[alev]));
                        }
                    }
                }
                if (composite_norminf > RT(1.e20)*max_norm || !amrex::isfinite(composite_norminf))
                {
                    if (verbose > 0) {
                        amrex::Print() << print_ident << "MLMG: Failing to converge after " << iter+1 << " iterations."
                                       << " resid, resid/" << norm_name << " = "
                                       << composite_norminf << ", "
                                       << composite_norminf/max_norm << "\n";
                    }

                    if ( throw_exception ) {
                        throw error("MLMG blew up.");
                    } else {
                        amrex::Abort("MLMG failing so lets stop here");
                    }
                }
            }
        }

        if (!converged && do_fixed_number_of_iters == 0) {
            if (verbose > 0) {
                amrex::Print() << print_ident << "MLMG: Failed to converge after " << niters << " iterations."
                               << " resid, resid/" << norm_name << " = "
                               << composite_norminf << ", "
                               << composite_norminf/max_norm << "\n";
            }

            if ( throw_exception ) {
                throw error("MLMG failed to converge.");
            } else {
                amrex::Abort("MLMG failed.");
            }
        }
        timer[iter_time] = amrex::second() - iter_start_time;
    }

    if (mixed) {
        timer[bottom_time] = m_sp_mlmg->timer[bottom_time];
        m_niters_cg = m_sp_mlmg->m_niters_cg;
    }

    linop.postSolve(GetVecOfPtrs(sol));

    IntVect ng_back = final_fill_bc ? IntVect(1) : IntVect(0);
    if (linop.hasHiddenDimension()) {
        ng_back[linop.hiddenDirection()] = 0;
    }
    for (int alev = 0; alev < namrlevs; ++alev)
    {
        if (!sol_is_alias[alev]) {
            LocalCopy(*a_sol[alev], sol[alev], 0, 0, ncomp, ng_back);
        }
    }

    timer[solve_time] = amrex::second() - solve_start_time;
    if (verbose >= 1) {
        ParallelReduce::Max<double>(timer.data(), timer.size(), 0,
                                    ParallelContext::CommunicatorSub());
        if (ParallelContext::MyProcSub() == 0)
        {
            amrex::AllPrint() << print_ident << "MLMG: Timers: Solve = " << timer[solve_time]
                              << " Iter = " << timer[iter_time]
                              << " Bottom = " << timer[bottom_time] << "\n";
        }
    }

    ++solve_called;

    return composite_norminf;
}

template <typename MF>
auto
MLMGT<MF>::precond (const Vector<MF*>& a_sol, const Vector<MF const*>& a_rhs,
                    RT a_tol_rel, RT a_tol_abs) -> RT
{
    precond_mode = true;
    std::swap(max_precond_iters, do_fixed_number_of_iters);
    linop.beginPrecondBC();

    for (auto* mf : a_sol) { setVal(*mf, RT(0.0)); }
    auto r = solve(a_sol, a_rhs, a_tol_rel, a_tol_abs);

    linop.endPrecondBC();
    std::swap(max_precond_iters, do_fixed_number_of_iters);
    precond_mode = false;

    return r;
}

template <typename MF>
void
MLMGT<MF>::prepareForFluxes (Vector<MF const*> const& a_sol)
{
    for (int alev = finest_amr_lev; alev >= 0; --alev) {
        const MF* crse_bcdata = (alev > 0) ? a_sol[alev-1] : nullptr;
        linop.prepareForFluxes(alev, crse_bcdata);
    }
}

template <typename MF>
template <typename AMF>
void
MLMGT<MF>::getGradSolution (const Vector<Array<AMF*,AMREX_SPACEDIM> >& a_grad_sol, Location a_loc)
{
    BL_PROFILE("MLMG::getGradSolution()");
    std::optional<Gpu::DeferredSyncRegion> deferred_sync;
    if (do_no_sync_gpu.value_or(true) && linop.supportsNoGpuSync()) { deferred_sync.emplace(); }
    for (int alev = 0; alev <= finest_amr_lev; ++alev) {
        if constexpr (std::is_same<AMF,MF>()) {
            linop.compGrad(alev, a_grad_sol[alev], sol[alev], a_loc);
        } else {
            Array<MF,AMREX_SPACEDIM> grad_sol;
            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                auto const& amf = *(a_grad_sol[alev][idim]);
                grad_sol[idim].define(boxArray(amf), DistributionMap(amf), ncomp, 0);
            }
            linop.compGrad(alev, GetArrOfPtrs(grad_sol), sol[alev], a_loc);
            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                LocalCopy(*a_grad_sol[alev][idim], grad_sol[idim], 0, 0, ncomp, IntVect(0));
            }
        }
    }
}

template <typename MF>
template <typename AMF>
void
MLMGT<MF>::getGradSolution (std::initializer_list<Array<AMF*,AMREX_SPACEDIM>> a_grad_sol, Location a_loc)
{
    getGradSolution(Vector<Array<AMF*,AMREX_SPACEDIM>>(std::move(a_grad_sol)), a_loc);
}

template <typename MF>
template <typename AMF>
void
MLMGT<MF>::getFluxes (const Vector<Array<AMF*,AMREX_SPACEDIM> >& a_flux,
                      Location a_loc)
{
    if (!linop.isCellCentered()) {
        amrex::Abort("Calling wrong getFluxes for nodal solver");
    }
    std::optional<Gpu::DeferredSyncRegion> deferred_sync;
    if (do_no_sync_gpu.value_or(true) && linop.supportsNoGpuSync()) { deferred_sync.emplace(); }

    AMREX_ASSERT(sol.size() == a_flux.size());

    if constexpr (std::is_same<AMF,MF>()) {
        getFluxes(a_flux, GetVecOfPtrs(sol), a_loc);
    } else {
        Vector<Array<MF,AMREX_SPACEDIM>> fluxes(namrlevs);
        for (int ilev = 0; ilev < namrlevs; ++ilev) {
            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                auto const& amf = *(a_flux[ilev][idim]);
                fluxes[ilev][idim].define(boxArray(amf), DistributionMap(amf), ncomp, 0);
            }
        }
        getFluxes(GetVecOfArrOfPtrs(fluxes), GetVecOfPtrs(sol), a_loc);
        for (int ilev = 0; ilev < namrlevs; ++ilev) {
            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                LocalCopy(*a_flux[ilev][idim], fluxes[ilev][idim], 0, 0, ncomp, IntVect(0));
            }
        }
    }
}

template <typename MF>
template <typename AMF>
void
MLMGT<MF>::getFluxes (std::initializer_list<Array<AMF*,AMREX_SPACEDIM>> a_flux,
                      Location a_loc)
{
    getFluxes(Vector<Array<AMF*,AMREX_SPACEDIM>>(std::move(a_flux)), a_loc);
}

template <typename MF>
template <typename AMF>
void
MLMGT<MF>::getFluxes (const Vector<Array<AMF*,AMREX_SPACEDIM> >& a_flux,
                      const Vector<AMF*>& a_sol, Location a_loc)
{
    BL_PROFILE("MLMG::getFluxes()");
    std::optional<Gpu::DeferredSyncRegion> deferred_sync;
    if (do_no_sync_gpu.value_or(true) && linop.supportsNoGpuSync()) { deferred_sync.emplace(); }

    if (!linop.isCellCentered()) {
       amrex::Abort("Calling wrong getFluxes for nodal solver");
    }

    if constexpr (std::is_same<AMF,MF>()) {
        linop.getFluxes(a_flux, a_sol, a_loc);
    } else {
        Vector<Array<MF,AMREX_SPACEDIM>> fluxes(namrlevs);
        for (int ilev = 0; ilev < namrlevs; ++ilev) {
            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                auto const& amf = *(a_flux[ilev][idim]);
                fluxes[ilev][idim].define(boxArray(amf), DistributionMap(amf), ncomp, 0);
            }
            LocalCopy(sol[ilev], *a_sol[ilev], 0, 0, ncomp, nGrowVect(sol[ilev]));
        }
        linop.getFluxes(GetVecOfArrOfPtrs(fluxes), GetVecOfPtrs(sol), a_loc);
        for (int ilev = 0; ilev < namrlevs; ++ilev) {
            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                LocalCopy(*a_flux[ilev][idim], fluxes[ilev][idim], 0, 0, ncomp, IntVect(0));
            }
        }
    }
}

template <typename MF>
template <typename AMF>
void
MLMGT<MF>::getFluxes (std::initializer_list<Array<AMF*,AMREX_SPACEDIM>> a_flux,
                      std::initializer_list<AMF*> a_sol, Location a_loc)
{
    getFluxes(Vector<Array<AMF*,AMREX_SPACEDIM>>(std::move(a_flux)),
              Vector<AMF*>(std::move(a_sol)), a_loc);
}

template <typename MF>
template <typename AMF>
void
MLMGT<MF>::getFluxes (const Vector<AMF*> & a_flux, Location a_loc)
{
    std::optional<Gpu::DeferredSyncRegion> deferred_sync;
    if (do_no_sync_gpu.value_or(true) && linop.supportsNoGpuSync()) { deferred_sync.emplace(); }
    AMREX_ASSERT(sol.size() == a_flux.size());
    if constexpr (std::is_same<AMF,MF>()) {
        getFluxes(a_flux, GetVecOfPtrs(sol), a_loc);
    } else {
        Vector<MF> fluxes(namrlevs);
        for (int ilev = 0; ilev < namrlevs; ++ilev) {
            auto const& amf = *a_flux[ilev];
            fluxes[ilev].define(boxArray(amf), DistributionMap(amf), AMREX_SPACEDIM, 0);
        }
        getFluxes(GetVecOfPtrs(fluxes), GetVecOfPtrs(sol), a_loc);
        for (int ilev = 0; ilev < namrlevs; ++ilev) {
            LocalCopy(*a_flux[ilev], fluxes[ilev], 0, 0, AMREX_SPACEDIM, IntVect(0));
        }
    }
}

template <typename MF>
template <typename AMF>
void
MLMGT<MF>::getFluxes (std::initializer_list<AMF*> a_flux, Location a_loc)
{
    getFluxes(Vector<AMF*>(std::move(a_flux)), a_loc);
}

template <typename MF>
template <typename AMF>
void
MLMGT<MF>::getFluxes (const Vector<AMF*> & a_flux,
                      const Vector<AMF*>& a_sol, Location /*a_loc*/)
{
    std::optional<Gpu::DeferredSyncRegion> deferred_sync;
    if (do_no_sync_gpu.value_or(true) && linop.supportsNoGpuSync()) { deferred_sync.emplace(); }
    AMREX_ASSERT(nComp(*a_flux[0]) >= AMREX_SPACEDIM);

    if constexpr (! std::is_same<AMF,MF>()) {
        for (int alev = 0; alev < namrlevs; ++alev) {
            LocalCopy(sol[alev], *a_sol[alev], 0, 0, ncomp, nGrowVect(sol[alev]));
        }
    }

    if (linop.isCellCentered())
    {
        Vector<Array<MF,AMREX_SPACEDIM> > ffluxes(namrlevs);
        for (int alev = 0; alev < namrlevs; ++alev) {
            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                const int mglev = 0;
                int nghost = 0;
                if (cf_strategy == CFStrategy::ghostnodes) { nghost = linop.getNGrow(alev); }
                ffluxes[alev][idim].define(amrex::convert(linop.m_grids[alev][mglev],
                                                          IntVect::TheDimensionVector(idim)),
                                           linop.m_dmap[alev][mglev], ncomp, nghost, MFInfo(),
                                           *linop.m_factory[alev][mglev]);
            }
        }
        if constexpr (std::is_same<AMF,MF>()) {
            getFluxes(amrex::GetVecOfArrOfPtrs(ffluxes), a_sol, Location::FaceCenter);
        } else {
            getFluxes(amrex::GetVecOfArrOfPtrs(ffluxes), GetVecOfPtrs(sol), Location::FaceCenter);
        }
        for (int alev = 0; alev < namrlevs; ++alev) {
#ifdef AMREX_USE_EB
            EB_average_face_to_cellcenter(*a_flux[alev], 0, amrex::GetArrOfConstPtrs(ffluxes[alev]));
#else
            average_face_to_cellcenter(*a_flux[alev], 0, amrex::GetArrOfConstPtrs(ffluxes[alev]));
#endif
        }

    } else {
        if constexpr (std::is_same<AMF,MF>()) {
            linop.getFluxes(a_flux, a_sol);
        } else {
            Vector<MF> fluxes(namrlevs);
            for (int ilev = 0; ilev < namrlevs; ++ilev) {
                auto const& amf = *a_flux[ilev];
                fluxes[ilev].define(boxArray(amf), DistributionMap(amf), AMREX_SPACEDIM, 0);
            }
            linop.getFluxes(GetVecOfPtrs(fluxes), GetVecOfPtrs(sol));
            for (int ilev = 0; ilev < namrlevs; ++ilev) {
                LocalCopy(*a_flux[ilev], fluxes[ilev], 0, 0, AMREX_SPACEDIM, IntVect(0));
            }
        }
    }
}

template <typename MF>
template <typename AMF>
void
MLMGT<MF>::getFluxes (std::initializer_list<AMF*> a_flux,
                      std::initializer_list<AMF*> a_sol, Location a_loc)
{
    getFluxes(Vector<AMF*>(std::move(a_flux)),
              Vector<AMF*>(std::move(a_sol)), a_loc);
}

#ifdef AMREX_USE_EB
template <typename MF>
void
MLMGT<MF>::getEBFluxes (const Vector<MF*>& a_eb_flux)
{
    if (!linop.isCellCentered()) {
       amrex::Abort("getEBFluxes is for cell-centered only");
    }

    AMREX_ASSERT(sol.size() == a_eb_flux.size());
    getEBFluxes(a_eb_flux, GetVecOfPtrs(sol));
}

template <typename MF>
void
MLMGT<MF>::getEBFluxes (const Vector<MF*>& a_eb_flux, const Vector<MF*>& a_sol)
{
    BL_PROFILE("MLMG::getEBFluxes()");
    std::optional<Gpu::DeferredSyncRegion> deferred_sync;
    if (do_no_sync_gpu.value_or(true) && linop.supportsNoGpuSync()) { deferred_sync.emplace(); }

    if (!linop.isCellCentered()) {
       amrex::Abort("getEBFluxes is for cell-centered only");
    }

    linop.getEBFluxes(a_eb_flux, a_sol);
}
#endif

template <typename MF>
void
MLMGT<MF>::compResidual (const Vector<MF*>& a_res, const Vector<MF*>& a_sol,
                         const Vector<MF const*>& a_rhs)
{
    BL_PROFILE("MLMG::compResidual()");
    std::optional<Gpu::DeferredSyncRegion> deferred_sync;
    if (do_no_sync_gpu.value_or(true) && linop.supportsNoGpuSync()) { deferred_sync.emplace(); }

    IntVect ng_sol(1);
    if (linop.hasHiddenDimension()) { ng_sol[linop.hiddenDirection()] = 0; }

    sol.resize(namrlevs);
    sol_is_alias.resize(namrlevs,true);
    for (int alev = 0; alev < namrlevs; ++alev)
    {
        if (cf_strategy == CFStrategy::ghostnodes || nGrowVect(*a_sol[alev]) == ng_sol)
        {
            sol[alev] = linop.makeAlias(*a_sol[alev]);
            sol_is_alias[alev] = true;
        }
        else
        {
            if (sol_is_alias[alev])
            {
                sol[alev] = linop.make(alev, 0, ng_sol);
                sol_is_alias[alev] = false;
            }
            LocalCopy(sol[alev], *a_sol[alev], 0, 0, ncomp, IntVect(0));
        }
    }

    prepareLinOp();


    // The rhs with the boundary terms the solve adds; kept for every level
    // because reflux uses the finer level's
    Vector<MF> rhstmp(namrlevs);
    for (int alev = finest_amr_lev; alev >= 0; --alev) {
        const MF* crse_bcdata = (alev > 0) ? &(sol[alev-1]) : nullptr;
        int nghost = (cf_strategy == CFStrategy::ghostnodes) ? linop.getNGrow(alev) : 0;
        rhstmp[alev] = MF(boxArray(*a_rhs[alev]), DistributionMap(*a_rhs[alev]), ncomp, nghost,
                          MFInfo().SetArena(The_Async_Arena()), *linop.Factory(alev));
        LocalCopy(rhstmp[alev], *a_rhs[alev], 0, 0, ncomp, IntVect(nghost));
        linop.applyMetricTerm(alev, 0, rhstmp[alev]);
        linop.unimposeNeumannBC(alev, rhstmp[alev]);
        linop.applyInhomogNeumannTerm(alev, rhstmp[alev]);
        linop.solutionResidual(alev, *a_res[alev], sol[alev], rhstmp[alev], crse_bcdata);
        if (alev < finest_amr_lev) {
            linop.reflux(alev, *a_res[alev], sol[alev], rhstmp[alev],
                         *a_res[alev+1], sol[alev+1], rhstmp[alev+1]);
            if (linop.isCellCentered()) {
#ifdef AMREX_USE_EB
                // EB operators are double only.
                if constexpr (std::is_same_v<MF,MultiFab>) {
                    EB_average_down(*a_res[alev+1], *a_res[alev], 0, ncomp, linop.AMRRefRatioVect(alev));
                } else
#endif
                {
                    average_down(*a_res[alev+1], *a_res[alev], 0, ncomp, linop.AMRRefRatioVect(alev));
                }
            }
        }
    }


#if (AMREX_SPACEDIM != 3)
    for (int alev = 0; alev <= finest_amr_lev; ++alev) {
        linop.unapplyMetricTerm(alev, 0, *a_res[alev]);
    }
#endif
}

template <typename MF>
void
MLMGT<MF>::apply (const Vector<MF*>& out, const Vector<MF*>& a_in)
{
    BL_PROFILE("MLMG::apply()");
    std::optional<Gpu::DeferredSyncRegion> deferred_sync;
    if (do_no_sync_gpu.value_or(true) && linop.supportsNoGpuSync()) { deferred_sync.emplace(); }

    Vector<MF*> in(namrlevs);
    Vector<MF> in_raii(namrlevs);
    Vector<MF> rh(namrlevs);
    int nghost = 0;
    IntVect ng_sol(1);
    if (linop.hasHiddenDimension()) { ng_sol[linop.hiddenDirection()] = 0; }

    for (int alev = 0; alev < namrlevs; ++alev)
    {
        if (cf_strategy == CFStrategy::ghostnodes)
        {
            nghost = linop.getNGrow(alev);
            in[alev] = a_in[alev];
        }
        else if (nGrowVect(*a_in[alev]) == ng_sol)
        {
            in[alev] = a_in[alev];
        }
        else
        {
            IntVect ng = ng_sol;
            if (cf_strategy == CFStrategy::ghostnodes) { ng = IntVect(nghost); }
            in_raii[alev] = linop.make(alev, 0, ng,
                                       MFInfo().SetArena(The_Async_Arena()));
            LocalCopy(in_raii[alev], *a_in[alev], 0, 0, ncomp, IntVect(nghost));
            in[alev] = &(in_raii[alev]);
        }
        rh[alev] = linop.make(alev, 0, IntVect(nghost),
                              MFInfo().SetArena(The_Async_Arena()));
        setVal(rh[alev], RT(0.0));
    }

    prepareLinOp();

    for (int alev = 0; alev < namrlevs; ++alev) {
        linop.applyInhomogNeumannTerm(alev, rh[alev]);
    }


    for (int alev = finest_amr_lev; alev >= 0; --alev) {
        const MF* crse_bcdata = (alev > 0) ? in[alev-1] : nullptr;
        linop.solutionResidual(alev, *out[alev], *in[alev], rh[alev], crse_bcdata);
        if (alev < finest_amr_lev) {
            linop.reflux(alev, *out[alev], *in[alev], rh[alev],
                         *out[alev+1], *in[alev+1], rh[alev+1]);
            if (linop.isCellCentered()) {
                if constexpr (IsMultiFabLike_v<MF>) {
#ifdef AMREX_USE_EB
                    // EB operators are double only.
                    if constexpr (std::is_same_v<MF,MultiFab>) {
                        EB_average_down(*out[alev+1], *out[alev], 0, nComp(*out[alev]), linop.AMRRefRatioVect(alev));
                    } else
#endif
                    {
                        average_down(*out[alev+1], *out[alev], 0, nComp(*out[alev]), linop.AMRRefRatioVect(alev));
                    }
                } else {
                    amrex::Abort("MLMG: TODO average_down for non-MultiFab");
                }
            }
        }
    }

#if (AMREX_SPACEDIM != 3)
    for (int alev = 0; alev <= finest_amr_lev; ++alev) {
        linop.unapplyMetricTerm(alev, 0, *out[alev]);
    }
#endif

    for (int alev = 0; alev <= finest_amr_lev; ++alev) {
        if (cf_strategy == CFStrategy::ghostnodes) { nghost = linop.getNGrow(alev); }
        Scale(*out[alev], RT(-1), 0, nComp(*out[alev]), nghost);
    }
}

template <typename MF>
void
MLMGT<MF>::applyPrecond (const Vector<MF*>& out, const Vector<MF*>& in)
{
    std::optional<Gpu::DeferredSyncRegion> deferred_sync;
    if (do_no_sync_gpu.value_or(true) && linop.supportsNoGpuSync()) { deferred_sync.emplace(); }
    precond_mode = true;
    linop.beginPrecondBC();
    if (namrlevs == 1 && linop.isCellCentered() && nGrowVect(*in[0]) == ngSol()) {
        // The boundary data are zero, so out = L(in) with homogeneous BCs.
        prepareLinOp();
        linop.apply(0, 0, *out[0], *in[0], BCMode::Homogeneous,
                    LinOpEnumType::StateMode::Correction);
#if (AMREX_SPACEDIM != 3)
        linop.unapplyMetricTerm(0, 0, *out[0]);
#endif
    } else {
        apply(out, in);
    }
    linop.endPrecondBC();
    precond_mode = false;
}

template <typename MF>
template <typename AMF>
void
MLMGT<MF>::prepareForSolve (Vector<AMF*> const& a_sol, Vector<AMF const*> const& a_rhs)
{
    BL_PROFILE("MLMG::prepareForSolve()");

    AMREX_ASSERT(namrlevs <= a_sol.size());
    AMREX_ASSERT(namrlevs <= a_rhs.size());

    timer.assign(ntimers, 0.0);

    prepareLinOp();
    prepareSolRHS(a_sol, a_rhs);
    prepareWorkArrays();
}

template <typename MF>
template <typename AMF>
void
MLMGT<MF>::prepareSolRHS (Vector<AMF*> const& a_sol, Vector<AMF const*> const& a_rhs)
{
    IntVect ng_rhs(0);
    IntVect const ng_sol = ngSol();

    sol.resize(namrlevs);
    sol_is_alias.resize(namrlevs,false);
    for (int alev = 0; alev < namrlevs; ++alev)
    {
        if (cf_strategy == CFStrategy::ghostnodes)
        {
            if constexpr (std::is_same<AMF,MF>()) {
                sol[alev] = linop.makeAlias(*a_sol[alev]);
                sol_is_alias[alev] = true;
            } else {
                amrex::Abort("Type conversion not supported for CFStrategy::ghostnodes");
            }
        }
        else
        {
            bool alias_made = false;
            if (nGrowVect(*a_sol[alev]) == ng_sol) {
                if constexpr (std::is_same<AMF,MF>()) {
                    sol[alev] = linop.makeAlias(*a_sol[alev]);
                    sol_is_alias[alev] = true;
                    alias_made = true;
                }
            }
            if (!alias_made) {
                if (sol_is_alias[alev] || !solve_called) {
                    sol[alev] = linop.make(alev, 0, ng_sol);
                    sol_is_alias[alev] = false;
                }
                LocalCopy(sol[alev], *a_sol[alev], 0, 0, ncomp, IntVect(0));
                setBndry(sol[alev], RT(0.0), 0, ncomp);
            }
        }
    }

    rhs.resize(namrlevs);
    for (int alev = 0; alev < namrlevs; ++alev)
    {
        if (cf_strategy == CFStrategy::ghostnodes) { ng_rhs = IntVect(linop.getNGrow(alev)); }
        if (!solve_called) {
            rhs[alev] = linop.make(alev, 0, ng_rhs);
        }
        LocalCopy(rhs[alev], *a_rhs[alev], 0, 0, ncomp, ng_rhs);
        linop.applyMetricTerm(alev, 0, rhs[alev]);
        linop.unimposeNeumannBC(alev, rhs[alev]);
        linop.applyInhomogNeumannTerm(alev, rhs[alev]);
        linop.applyOverset(alev, rhs[alev]);
        if ( ! precond_mode) {
            bool r = linop.scaleRHS(alev, &(rhs[alev]));
            amrex::ignore_unused(r);
        }

#ifdef AMREX_USE_EB
        const auto *factory = dynamic_cast<EBFArrayBoxFactory const*>(linop.Factory(alev));
        if (factory && !factory->isAllRegular()) {
            if constexpr (std::is_same<MF,MultiFab>()) {
                EB_set_covered(rhs[alev], 0, ncomp, 0, RT(0.0));
                EB_set_covered(sol[alev], 0, ncomp, 0, RT(0.0));
            } else {
                amrex::Abort("TODO: MLMG with EB only works with MultiFab");
            }
        }
#endif
    }

    for (int falev = finest_amr_lev; falev > 0; --falev)
    {
        linop.averageDownSolutionRHS(falev-1, sol[falev-1], rhs[falev-1], sol[falev], rhs[falev]);
    }

    // Nodal solvers: the fine coarse/fine nodes from the coarse solution
    if (cf_strategy != CFStrategy::ghostnodes) {
        for (int falev = 1; falev <= finest_amr_lev; ++falev) {
            linop.interpCoarseFineSolution(falev, sol[falev], sol[falev-1]);
        }
    }

    // enforce solvability if appropriate
    if (linop.isSingular(0) && linop.getEnforceSingularSolvable())
    {
        makeSolvable();
    }
}

template <typename MF>
void
MLMGT<MF>::prepareWorkArrays ()
{
    // Mixed precision: this solver needs only res; the single precision
    // multigrid has its own work arrays.
    const bool mixed = (linop.m_sp_linop != nullptr);

    IntVect ng = linop.getNGrowVectRestriction();
    if (cf_strategy == CFStrategy::ghostnodes) { ng = IntVect(linop.getNGrow(finest_amr_lev)); }
    if (!solve_called) {
        linop.make(res, ng);
        if (!mixed) { linop.make(rescor, ng); }
    }
    // As a preconditioner on one cell-centered AMR level, res and rescor (no
    // ghost cells) are written before they are read.
    const bool zero_res = !solve_called || !precond_mode || namrlevs > 1 || !linop.isCellCentered();
    for (int alev = 0; alev <= finest_amr_lev && zero_res; ++alev)
    {
        const int nmglevs = linop.NMGLevels(alev);
        for (int mglev = 0; mglev < nmglevs; ++mglev)
        {
            setVal(res[alev][mglev], RT(0.0));
            if (!mixed) { setVal(rescor[alev][mglev], RT(0.0)); }
        }
    }

    if (mixed) {
        prepareForSPSolve();
    }

    if (cf_strategy != CFStrategy::ghostnodes) { ng = ngSol(); }
    cor.resize(namrlevs);
    for (int alev = 0; alev <= finest_amr_lev; ++alev)
    {
        const int nmglevs = mixed ? 0 : linop.NMGLevels(alev);
        cor[alev].resize(nmglevs);
        for (int mglev = 0; mglev < nmglevs; ++mglev)
        {
            if (!solve_called) {
                IntVect _ng = ng;
                if (cf_strategy == CFStrategy::ghostnodes) { _ng=IntVect(linop.getNGrow(alev,mglev)); }
                cor[alev][mglev] = linop.make(alev, mglev, _ng);
            }
            setVal(cor[alev][mglev], RT(0.0));
        }
    }

    cor_hold.resize(std::max(namrlevs-1,1));
    {
        const int alev = 0;
        const int nmglevs = mixed ? 0 : linop.NMGLevels(alev);
        cor_hold[alev].resize(nmglevs);
        for (int mglev = 0; mglev < nmglevs-1; ++mglev)
        {
            if (!solve_called) {
                IntVect _ng = ng;
                if (cf_strategy == CFStrategy::ghostnodes) { _ng=IntVect(linop.getNGrow(alev,mglev)); }
                cor_hold[alev][mglev] = linop.make(alev, mglev, _ng);
            }
            setVal(cor_hold[alev][mglev], RT(0.0));
        }
    }
    for (int alev = 1; alev < finest_amr_lev && !mixed; ++alev)
    {
        cor_hold[alev].resize(1);
        if (!solve_called) {
            IntVect _ng = ng;
            if (cf_strategy == CFStrategy::ghostnodes) { _ng=IntVect(linop.getNGrow(alev)); }
            cor_hold[alev][0] = linop.make(alev, 0, _ng);
        }
        setVal(cor_hold[alev][0], RT(0.0));
    }

    if (linop.m_parent // no embedded N-Solve
        || !linop.supportNSolve())
    {
        do_nsolve = false;
    }

    // Mixed precision: the single precision multigrid does the N-Solve.
    if (do_nsolve && ns_linop == nullptr && !mixed)
    {
        prepareForNSolve();
    }

    if (verbose >= 2) {
        amrex::Print() << print_ident << "MLMG: # of AMR levels: " << namrlevs << "\n"
                       << print_ident << "      # of MG levels on the coarsest AMR level: "
                       << (mixed ? linop.m_sp_linop->NMGLevels(0) : linop.NMGLevels(0))
                       << (mixed ? " (single precision)\n" : "\n");
        if (ns_linop) {
            amrex::Print() << print_ident << "      # of MG levels in N-Solve: " << ns_linop->NMGLevels(0) << "\n"
                           << print_ident << "      # of grids in N-Solve: " << ns_linop->m_grids[0][0].size() << "\n";
        }
    }
}

template <typename MF>
void
MLMGT<MF>::prepareLinOp ()
{
    linop.setPrintIndentation(print_ident);
    if (!linop_prepared) {
        linop.prepareForSolve();
        AMREX_ASSERT(!linop.m_mg_deferred || linop.m_mg_built);
        linop_prepared = true;
    } else if (linop.needsUpdate()) {
        linop.update();

        m_algmg_bottom.reset();
        m_algmg_level0.reset();

#if defined(AMREX_USE_HYPRE) && (AMREX_SPACEDIM > 1)
        hypre_solver.reset();
        hypre_bndry.reset();
        hypre_node_solver.reset();
#endif

#if defined(AMREX_USE_PETSC) && (AMREX_SPACEDIM > 1)
        petsc_solver.reset();
        petsc_bndry.reset();
#endif
    }
}

template <typename MF>
void
MLMGT<MF>::preparePrecond ()
{
    std::optional<Gpu::DeferredSyncRegion> deferred_sync;
    if (do_no_sync_gpu.value_or(true) && linop.supportsNoGpuSync()) { deferred_sync.emplace(); }
    prepareLinOp();
    linop.preparePrecond();
}

template <typename MF>
void
MLMGT<MF>::prepareForNSolve ()
{
    if constexpr (IsMultiFabLike_v<MF>) {
        ns_linop = linop.makeNLinOp(nsolve_grid_size);

        int nghost = 0;
        if (cf_strategy == CFStrategy::ghostnodes) { nghost = linop.getNGrow(); }

        const BoxArray& ba = (*ns_linop).m_grids[0][0];
        const DistributionMapping& dm =(*ns_linop).m_dmap[0][0];

        int ng = 1;
        if (cf_strategy == CFStrategy::ghostnodes) { ng = nghost; }
        ns_sol = std::make_unique<MF>(ba, dm, ncomp, ng, MFInfo(), *(ns_linop->Factory(0,0)));
        ng = 0;
        if (cf_strategy == CFStrategy::ghostnodes) { ng = nghost; }
        ns_rhs = std::make_unique<MF>(ba, dm, ncomp, ng, MFInfo(), *(ns_linop->Factory(0,0)));
        setVal(*ns_sol, RT(0.0));
        setVal(*ns_rhs, RT(0.0));

        ns_linop->setLevelBC(0, ns_sol.get());

        ns_mlmg = std::make_unique<MLMGT<MF>>(*ns_linop);
        ns_mlmg->setVerbose(0);
        ns_mlmg->setFixedIter(1);
        ns_mlmg->setMaxFmgIter(20);
        ns_mlmg->setBottomSolver(BottomSolver::smoother);
    }
}

// in  : Residual (res) on the finest AMR level
// out : sol on all AMR levels
template <typename MF>
void MLMGT<MF>::oneIter (int iter)
{
    BL_PROFILE("MLMG::oneIter()");

    for (int alev = finest_amr_lev; alev > 0; --alev)
    {
        miniCycle(alev);

        IntVect nghost(0);
        if (cf_strategy == CFStrategy::ghostnodes) { nghost = IntVect(linop.getNGrow(alev)); }
        LocalAdd(sol[alev], cor[alev][0], 0, 0, ncomp, nghost);

        // compute residual for the coarse AMR level
        computeResWithCrseSolFineCor(alev-1,alev);

        if (alev != finest_amr_lev) {
            std::swap(cor_hold[alev][0], cor[alev][0]); // save it for the up cycle
        }
    }

    // coarsest amr level
    {
        // enforce solvability if appropriate
        if (linop.isSingular(0) && linop.getEnforceSingularSolvable())
        {
            makeSolvable(0,0,res[0][0]);
        }

        if (m_algmg_active) {
            if constexpr (std::is_same<MF,MultiFab>()) {
                algmgLevel0Solve();
            } else {
                amrex::Abort("MLMG: AlgMG is only supported for MultiFab");
            }
        } else if (iter < max_fmg_iters) {
            mgFcycle();
        } else {
            mgVcycle(0, 0);
        }

        IntVect nghost(0);
        if (cf_strategy == CFStrategy::ghostnodes) { nghost = IntVect(linop.getNGrow(0)); }
        LocalAdd(sol[0], cor[0][0], 0, 0, ncomp, nghost);
    }

    for (int alev = 1; alev <= finest_amr_lev; ++alev)
    {
        // (Fine AMR correction) = I(Coarse AMR correction)
        interpCorrection(alev);
        // Known overset cells must not receive the interpolated correction.
        linop.applyOverset(alev, cor[alev][0]);

        IntVect nghost(0);
        if (cf_strategy == CFStrategy::ghostnodes) { nghost = IntVect(linop.getNGrow(alev)); }
        LocalAdd(sol[alev], cor[alev][0], 0, 0, ncomp, nghost);

        if (alev != finest_amr_lev) {
            LocalAdd(cor_hold[alev][0], cor[alev][0], 0, 0, ncomp, nghost);
        }

        // Update fine AMR level correction
        computeResWithCrseCorFineCor(alev);

        miniCycle(alev);

        LocalAdd(sol[alev], cor[alev][0], 0, 0, ncomp, nghost);

        if (alev != finest_amr_lev) {
            LocalAdd(cor[alev][0], cor_hold[alev][0], 0, 0, ncomp, nghost);
        }
    }

    linop.averageDownAndSync(sol);
}

// Mixed precision: set up the multigrid solver on the single precision copy
// of the operator.  Its work arrays are kept across solves.
template <typename MF>
void
MLMGT<MF>::prepareForSPSolve ()
{
    if constexpr (MLLinOpT<MF>::mixed_precision_capable) {
        const bool first = !m_sp_mlmg;
        if (first) {
            m_sp_mlmg = std::make_unique<MLMGT<fMultiFab>>(*linop.m_sp_linop);
            m_sp_linop_count = linop.m_sp_linop_count;
        } else if (m_sp_linop_count != linop.m_sp_linop_count) {
            amrex::Abort("MLMG: the operator was re-defined after this mixed precision MLMG "
                         "was used; build a new MLMG for it");
        }
        auto& sp = *m_sp_mlmg;
        sp.setNSolve(do_nsolve);
        sp.setNSolveGridSize(nsolve_grid_size);
        sp.setVerbose(std::max(0, verbose-2));
        sp.setBottomVerbose(bottom_verbose);
        sp.setBottomSolver(bottom_solver);
        sp.setBottomMaxIter(bottom_maxiter);
        // The float default is looser than the double one; a tolerance set
        // by the user is forwarded.
        if (bottom_reltol_set) { sp.setBottomTolerance(static_cast<float>(bottom_reltol)); }
        sp.setPreSmooth(nu1);
        sp.setPostSmooth(nu2);
        sp.setFinalSmooth(nuf);
        sp.setBottomSmooth(nub);
        sp.setMaxFmgIter(max_fmg_iters);
        sp.setCFStrategy(static_cast<typename MLMGT<fMultiFab>::CFStrategy>(cf_strategy));
        sp.setThrowException(throw_exception);
        sp.print_ident = print_ident + "  ";
        // sp.solve is never called
        sp.m_niters_cg.clear();
        sp.timer.assign(ntimers, 0.0);
        sp.prepareLinOp();
        if (first) {
            // spIter overwrites sol and rhs.  The coarse/fine BC data of
            // the copy come from its solution, which is zero whenever
            // spIter needs them.
            sp.sol.resize(namrlevs);
            sp.sol_is_alias.resize(namrlevs, false);
            sp.rhs.resize(namrlevs);
            for (int alev = 0; alev < namrlevs; ++alev) {
                sp.sol[alev] = sp.linop.make(alev, 0, ngSol());
                sp.sol[alev].setVal(0.0F);
                sp.rhs[alev] = sp.linop.make(alev, 0, IntVect(0));
                sp.rhs[alev].setVal(0.0F);
            }
        }
        sp.prepareWorkArrays();
        if (first) {
            sp.solve_called = 1; // keep the work arrays
            sp.computeMLResidual(finest_amr_lev); // fills the copy's coarse/fine BC data (zeros)
        }
    } else {
        amrex::Abort("MLMG::prepareForSPSolve: MultiFab only");
    }
}

// Mixed precision: the composite residual (res) in single precision is the
// rhs of the correction equation, which the single precision multigrid
// solves with one cycle.  The residual is scaled to O(1) before the
// conversion, and the correction, scaled back and by the copy's operator
// scale, is added to sol in double precision.
template <typename MF>
void
MLMGT<MF>::spIter (int iter)
{
    BL_PROFILE("MLMG::spIter()");

    if constexpr (MLLinOpT<MF>::mixed_precision_capable) {
        auto& sp = *m_sp_mlmg;

        RT s = (iter == 0) ? m_init_resnorm0 : m_final_resnorm0;
        if (!(s > RT(0.0))) { s = RT(1.0); }
        RT const invs = RT(1.0)/s;
        RT const ss = s * linop.m_sp_scale; // the copy solves (m_sp_scale L) c = r/s
        sp.setBottomToleranceAbs(static_cast<float>(bottom_abstol * invs)); // in the units of r/s

        for (int alev = 0; alev < namrlevs; ++alev) {
            setVal(sp.sol[alev], 0.0F);
            auto& dmf = sp.rhs[alev];
            auto const& smf = res[alev][0];
#ifdef AMREX_USE_GPU
            if (Gpu::inLaunchRegion() && dmf.isFusingCandidate()) {
                auto const& dma = dmf.arrays();
                auto const& sma = smf.const_arrays();
                ParallelFor(dmf, IntVect(0), ncomp,
                [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
                {
                    dma[box_no](i,j,k,n) = static_cast<float>(sma[box_no](i,j,k,n) * invs);
                });
                Gpu::streamSyncUnlessNoSync();
            } else
#endif
            {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
                for (MFIter mfi(dmf,TilingIfNotGPU()); mfi.isValid(); ++mfi)
                {
                    const Box& bx = mfi.tilebox();
                    auto const& dfab = dmf.array(mfi);
                    auto const& sfab = smf.const_array(mfi);
                    AMREX_HOST_DEVICE_PARALLEL_FOR_4D(bx, ncomp, i, j, k, n,
                    {
                        dfab(i,j,k,n) = static_cast<float>(sfab(i,j,k,n) * invs);
                    });
                }
            }
        }
        // oneIter recomputes the coarse AMR level residuals from sol and rhs.
        LocalCopy(sp.res[finest_amr_lev][0], sp.rhs[finest_amr_lev], 0, 0, ncomp, IntVect(0));

        sp.oneIter(iter);

        for (int alev = 0; alev < namrlevs; ++alev) {
            auto& dmf = sol[alev];
            auto const& smf = sp.sol[alev];
#ifdef AMREX_USE_GPU
            if (Gpu::inLaunchRegion() && dmf.isFusingCandidate()) {
                auto const& dma = dmf.arrays();
                auto const& sma = smf.const_arrays();
                ParallelFor(dmf, IntVect(0), ncomp,
                [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
                {
                    dma[box_no](i,j,k,n) += ss * static_cast<RT>(sma[box_no](i,j,k,n));
                });
                Gpu::streamSyncUnlessNoSync();
            } else
#endif
            {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
                for (MFIter mfi(dmf,TilingIfNotGPU()); mfi.isValid(); ++mfi)
                {
                    const Box& bx = mfi.tilebox();
                    auto const& dfab = dmf.array(mfi);
                    auto const& sfab = smf.const_array(mfi);
                    AMREX_HOST_DEVICE_PARALLEL_FOR_4D(bx, ncomp, i, j, k, n,
                    {
                        dfab(i,j,k,n) += ss * static_cast<RT>(sfab(i,j,k,n));
                    });
                }
            }
        }

        linop.averageDownAndSync(sol);
        // Nodal: the fine coarse/fine nodes are not seen by the residual, so
        // take them from the double precision coarse solution.
        for (int falev = 1; falev <= finest_amr_lev; ++falev) {
            linop.interpCoarseFineSolution(falev, sol[falev], sol[falev-1]);
        }
    } else {
        amrex::ignore_unused(iter);
        amrex::Abort("MLMG::spIter: MultiFab only");
    }
}

template <typename MF>
void
MLMGT<MF>::miniCycle (int amrlev)
{
    BL_PROFILE("MLMG::miniCycle()");
    const int mglev = 0;
    mgVcycle(amrlev, mglev);
}

// in   : Residual (res)
// out  : Correction (cor) from bottom to this function's local top
template <typename MF>
void
MLMGT<MF>::mgVcycle (int amrlev, int mglev_top)
{
    BL_PROFILE("MLMG::mgVcycle()");

    const int mglev_bottom = linop.NMGLevels(amrlev) - 1;

    for (int mglev = mglev_top; mglev < mglev_bottom; ++mglev)
    {
        BL_PROFILE_VAR("MLMG::mgVcycle_down::"+std::to_string(mglev), blp_mgv_down_lev);

        if (verbose >= 4)
        {
            RT norm = norminf(res[amrlev][mglev],0,ncomp,IntVect(0));
            amrex::Print() << print_ident << "AT LEVEL "  << amrlev << " " << mglev
                           << "   DN: Norm before smooth " << norm << "\n";
        }

        setVal(cor[amrlev][mglev], RT(0.0));
        bool skip_fillboundary = true;
        linop.smooth(amrlev, mglev, cor[amrlev][mglev], res[amrlev][mglev], skip_fillboundary, nu1);

        // rescor = res - L(cor)
        computeResOfCorrection(amrlev, mglev);

        if (verbose >= 4)
        {
            RT norm = norminf(rescor[amrlev][mglev],0,ncomp,IntVect(0));
            amrex::Print() << print_ident << "AT LEVEL "  << amrlev << " " << mglev
                           << "   DN: Norm after  smooth " << norm << "\n";
        }

        // res_crse = R(rescor_fine); this provides res/b to the level below
        linop.restriction(amrlev, mglev+1, res[amrlev][mglev+1], rescor[amrlev][mglev]);
    }

    BL_PROFILE_VAR("MLMG::mgVcycle_bottom", blp_bottom);
    if (amrlev == 0)
    {
        if (verbose >= 4)
        {
            RT norm = norminf(res[amrlev][mglev_bottom],0,ncomp,IntVect(0));
            amrex::Print() << print_ident << "AT LEVEL "  << amrlev << " " << mglev_bottom
                           << "   DN: Norm before bottom " << norm << "\n";
        }
        bottomSolve();
        if (verbose >= 4)
        {
            computeResOfCorrection(amrlev, mglev_bottom);
            RT norm = norminf(rescor[amrlev][mglev_bottom],0,ncomp,IntVect(0));
            amrex::Print() << print_ident << "AT LEVEL "  << amrlev << " " << mglev_bottom
                           << "   UP: Norm after  bottom " << norm << "\n";
        }
    }
    else
    {
        if (verbose >= 4)
        {
            RT norm = norminf(res[amrlev][mglev_bottom],0,ncomp,IntVect(0));
            amrex::Print() << print_ident << "AT LEVEL "  << amrlev << " " << mglev_bottom
                           << "       Norm before smooth " << norm << "\n";
        }
        setVal(cor[amrlev][mglev_bottom], RT(0.0));
        bool skip_fillboundary = true;
        linop.smooth(amrlev, mglev_bottom, cor[amrlev][mglev_bottom],
            res[amrlev][mglev_bottom], skip_fillboundary, nu1);
        if (verbose >= 4)
        {
            computeResOfCorrection(amrlev, mglev_bottom);
            RT norm = norminf(rescor[amrlev][mglev_bottom],0,ncomp,IntVect(0));
            amrex::Print() << print_ident << "AT LEVEL "  << amrlev  << " " << mglev_bottom
                           << "       Norm after  smooth " << norm << "\n";
        }
    }
    BL_PROFILE_VAR_STOP(blp_bottom);

    for (int mglev = mglev_bottom-1; mglev >= mglev_top; --mglev)
    {
        BL_PROFILE_VAR("MLMG::mgVcycle_up::"+std::to_string(mglev), blp_mgv_up_lev);
        // cor_fine += I(cor_crse)
        addInterpCorrection(amrlev, mglev);
        if (verbose >= 4)
        {
            computeResOfCorrection(amrlev, mglev);
            RT norm = norminf(rescor[amrlev][mglev],0,ncomp,IntVect(0));
            amrex::Print() << print_ident << "AT LEVEL "  << amrlev << " " << mglev
                           << "   UP: Norm before smooth " << norm << "\n";
        }
        linop.smooth(amrlev, mglev, cor[amrlev][mglev], res[amrlev][mglev], false, nu2);

        if (cf_strategy == CFStrategy::ghostnodes) { computeResOfCorrection(amrlev, mglev); }

        if (verbose >= 4)
        {
            computeResOfCorrection(amrlev, mglev);
            RT norm = norminf(rescor[amrlev][mglev],0,ncomp,IntVect(0));
            amrex::Print() << print_ident << "AT LEVEL "  << amrlev << " " << mglev
                           << "   UP: Norm after  smooth " << norm << "\n";
        }
    }
}

// FMG cycle on the coarsest AMR level.
// in:  Residual on the top MG level (i.e., 0)
// out: Correction (cor) on all MG levels
template <typename MF>
void
MLMGT<MF>::mgFcycle ()
{
    BL_PROFILE("MLMG::mgFcycle()");

    const int amrlev = 0;
    const int mg_bottom_lev = linop.NMGLevels(amrlev) - 1;
    IntVect nghost(0);
    if (cf_strategy == CFStrategy::ghostnodes) { nghost = IntVect(linop.getNGrow(amrlev)); }

    for (int mglev = 1; mglev <= mg_bottom_lev; ++mglev)
    {
        linop.avgDownResMG(mglev, res[amrlev][mglev], res[amrlev][mglev-1]);
    }

    bottomSolve();

    for (int mglev = mg_bottom_lev-1; mglev >= 0; --mglev)
    {
        // cor_fine = I(cor_crse)
        interpCorrection(amrlev, mglev);

        // rescor = res - L(cor)
        computeResOfCorrection(amrlev, mglev);
        // res = rescor; this provides b to the vcycle below
        std::swap(res[amrlev][mglev], rescor[amrlev][mglev]);

        // save cor; do v-cycle; add the saved to cor
        std::swap(cor[amrlev][mglev], cor_hold[amrlev][mglev]);
        mgVcycle(amrlev, mglev);
        LocalAdd(cor[amrlev][mglev], cor_hold[amrlev][mglev], 0, 0, ncomp, nghost);
    }
}

// At the true bottom of the coarsest AMR level.
// in  : Residual (res) as b
// out : Correction (cor) as x
template <typename MF>
void
MLMGT<MF>::bottomSolve ()
{
    if (do_nsolve)
    {
        NSolve(*ns_mlmg, *ns_sol, *ns_rhs);
    }
    else
    {
        actualBottomSolve();
    }
}

template <typename MF>
void
MLMGT<MF>::NSolve (MLMGT<MF>& a_solver, MF& a_sol, MF& a_rhs)
{
    BL_PROFILE("MLMG::NSolve()");

    setVal(a_sol, RT(0.0));

    MF const& res_bottom = res[0].back();
    if (BoxArray::SameRefs(boxArray(a_rhs),boxArray(res_bottom)) &&
        DistributionMapping::SameRefs(DistributionMap(a_rhs),DistributionMap(res_bottom)))
    {
        LocalCopy(a_rhs, res_bottom, 0, 0, ncomp, IntVect(0));
    } else {
        setVal(a_rhs, RT(0.0));
        ParallelCopy(a_rhs, res_bottom, 0, 0, ncomp);
    }

    a_solver.solve(Vector<MF*>{&a_sol}, Vector<MF const*>{&a_rhs},
                   RT(-1.0), RT(-1.0));

    linop.copyNSolveSolution(cor[0].back(), a_sol);
}

template <typename MF>
void
MLMGT<MF>::postCG (int ret, int niters)
{
    if (niters >= 0) {
        m_niters_cg.push_back(niters);
    }

    const int amrlev = 0;
    const int mglev = linop.NMGLevels(amrlev) - 1;
    auto& x = cor[amrlev][mglev];
    auto& b = res[amrlev][mglev];
    const int n = (ret==0) ? nub : nuf;
    linop.smooth(amrlev, mglev, x, b, false, n);
}

template <typename MF>
void
MLMGT<MF>::actualBottomSolve ()
{
    BL_PROFILE("MLMG::actualBottomSolve()");

    if (!linop.isBottomActive()) { return; }

    auto bottom_start_time = amrex::second();

    ParallelContext::push(linop.BottomCommunicator());
    struct PopGuard { ~PopGuard () { ParallelContext::pop(); } } pop_guard; // NOLINT(cppcoreguidelines-special-member-functions)

    const int amrlev = 0;
    const int mglev = linop.NMGLevels(amrlev) - 1;
    auto& x = cor[amrlev][mglev];
    auto& b = res[amrlev][mglev];

    setVal(x, RT(0.0));

    if (bottom_solver == BottomSolver::smoother)
    {
        bool skip_fillboundary = true;
        linop.smooth(amrlev, mglev, x, b, skip_fillboundary, nuf);
    }
    else
    {
        MF* bottom_b = &b;
        MF raii_b;
        if (linop.isBottomSingular() && linop.getEnforceSingularSolvable())
        {
            const IntVect ng = nGrowVect(b);
            raii_b = linop.make(amrlev, mglev, ng,
                                MFInfo().SetArena(The_Async_Arena()));
            LocalCopy(raii_b, b, 0, 0, ncomp, ng);
            bottom_b = &raii_b;

            makeSolvable(amrlev,mglev,*bottom_b);
        }

        if (bottom_solver == BottomSolver::hypre)
        {
#if defined(AMREX_USE_HYPRE) && (AMREX_SPACEDIM > 1)
            if constexpr (std::is_same<MF,MultiFab>()) {
                bottomSolveWithHypre(x, *bottom_b);
            } else
#endif
            {
                amrex::Abort("Using Hypre as bottom solver not supported in this case");
            }
        }
        else if (bottom_solver == BottomSolver::petsc)
        {
#if defined(AMREX_USE_PETSC) && (AMREX_SPACEDIM > 1)
            if constexpr (std::is_same<MF,MultiFab>()) {
                bottomSolveWithPETSc(x, *bottom_b);
            } else
#endif
            {
                amrex::Abort("Using PETSc as bottom solver not supported in this case");
            }
        }
        else if (bottom_solver == BottomSolver::algmg)
        {
            if constexpr (std::is_same<MF,MultiFab>()) {
                bottomSolveWithAlgMG(x, *bottom_b);
            } else {
                amrex::Abort("MLMG: AlgMG is only supported for MultiFab");
            }
        }
        else if (bottom_solver == BottomSolver::custom && linop.supportCustomBottomSolver())
        {
            linop.customBottomSolve(this, x, *bottom_b, bottom_reltol, bottom_abstol,
                                    bottom_maxiter);
        }
        else
        {
            typename MLCGSolverT<MF>::Type cg_type;
            if (bottom_solver == BottomSolver::cg ||
                bottom_solver == BottomSolver::cgbicg) {
                cg_type = MLCGSolverT<MF>::Type::CG;
            } else {
                cg_type = MLCGSolverT<MF>::Type::BiCGStab;
            }

            int ret = bottomSolveWithCG(x, *bottom_b, cg_type);

            if (ret != 0 && (bottom_solver == BottomSolver::cgbicg ||
                             bottom_solver == BottomSolver::bicgcg))
            {
                if (bottom_solver == BottomSolver::cgbicg) {
                    cg_type = MLCGSolverT<MF>::Type::BiCGStab; // switch to bicg
                } else {
                    cg_type = MLCGSolverT<MF>::Type::CG; // switch to cg
                }
                if (ret == 9) {
                    // if ret != 9 && ret != 0, x has been set to zero in bottomSolveWithCG
                    setVal(x, RT(0));
                }
                ret = bottomSolveWithCG(x, *bottom_b, cg_type);
                if (ret == 0) { // switch permanently
                    if (cg_type == MLCGSolverT<MF>::Type::CG) {
                        bottom_solver = BottomSolver::cg;
                    } else {
                        bottom_solver = BottomSolver::bicgstab;
                    }
                }
            }

            postCG(ret);
        }
    }

    if (! timer.empty()) {
        timer[bottom_time] += amrex::second() - bottom_start_time;
    }
}

template <typename MF>
int
MLMGT<MF>::bottomSolveWithCG (MF& x, const MF& b, typename MLCGSolverT<MF>::Type type)
{
    MLCGSolverT<MF> cg_solver(linop);
    cg_solver.setSolver(type);
    cg_solver.setVerbose(bottom_verbose);
    cg_solver.setPrintIndentation(print_ident);
    cg_solver.setMaxIter(bottom_maxiter);
    cg_solver.setInitSolnZeroed(true);
    if (cf_strategy == CFStrategy::ghostnodes) { cg_solver.setNGhost(linop.getNGrow()); }

    int ret = cg_solver.solve(x, b, bottom_reltol, bottom_abstol);
    if (ret != 0 && verbose > 1) {
        amrex::Print() << print_ident << "MLMG: Bottom solve failed.\n";
    }
    m_niters_cg.push_back(cg_solver.getNumIters());

    if (ret != 0 && ret != 9) {
        setVal(x, RT(0));
    }

    return ret;
}

// Compute multi-level Residual (res) up to amrlevmax.
template <typename MF>
void
MLMGT<MF>::computeMLResidual (int amrlevmax)
{
    BL_PROFILE("MLMG::computeMLResidual()");

    const int mglev = 0;
    for (int alev = amrlevmax; alev >= 0; --alev) {
        const MF* crse_bcdata = (alev > 0) ? &(sol[alev-1]) : nullptr;
        linop.solutionResidual(alev, res[alev][mglev], sol[alev], rhs[alev], crse_bcdata);
        if (alev < finest_amr_lev) {
            linop.reflux(alev, res[alev][mglev], sol[alev], rhs[alev],
                         res[alev+1][mglev], sol[alev+1], rhs[alev+1]);
        }
    }
}

// Compute single AMR level residual without masking.
template <typename MF>
void
MLMGT<MF>::computeResidual (int alev)
{
    BL_PROFILE("MLMG::computeResidual()");
    const MF* crse_bcdata = (alev > 0) ? &(sol[alev-1]) : nullptr;
    linop.solutionResidual(alev, res[alev][0], sol[alev], rhs[alev], crse_bcdata);
}

// Compute coarse AMR level composite residual with coarse solution and fine correction
template <typename MF>
void
MLMGT<MF>::computeResWithCrseSolFineCor (int calev, int falev)
{
    BL_PROFILE("MLMG::computeResWithCrseSolFineCor()");

    MF&       crse_sol = sol[calev];
    const MF& crse_rhs = rhs[calev];
    MF&       crse_res = res[calev][0];

    MF&       fine_sol = sol[falev];
    const MF& fine_rhs = rhs[falev];
    MF&       fine_cor = cor[falev][0];
    MF&       fine_res = res[falev][0];
    MF&    fine_rescor = rescor[falev][0];

    const MF* crse_bcdata = (calev > 0) ? &(sol[calev-1]) : nullptr;
    linop.solutionResidual(calev, crse_res, crse_sol, crse_rhs, crse_bcdata);

    linop.correctionResidual(falev, 0, fine_rescor, fine_cor, fine_res, BCMode::Homogeneous);
    std::swap(fine_res, fine_rescor);

    linop.reflux(calev, crse_res, crse_sol, crse_rhs, fine_res, fine_sol, fine_rhs);

    linop.avgDownResAmr(calev, crse_res, fine_res);
}

// Compute fine AMR level residual fine_res = fine_res - L(fine_cor) with coarse providing BC.
template <typename MF>
void
MLMGT<MF>::computeResWithCrseCorFineCor (int falev)
{
    BL_PROFILE("MLMG::computeResWithCrseCorFineCor()");

    const MF& crse_cor = cor[falev-1][0];

    MF& fine_cor    = cor   [falev][0];
    MF& fine_res    = res   [falev][0];
    MF& fine_rescor = rescor[falev][0];

    // fine_rescor = fine_res - L(fine_cor)
    linop.correctionResidual(falev, 0, fine_rescor, fine_cor, fine_res,
                             BCMode::Inhomogeneous, &crse_cor);
    std::swap(fine_res, fine_rescor);
}

// Interpolate correction from coarse to fine AMR level.
template <typename MF>
void
MLMGT<MF>::interpCorrection (int alev)
{
    BL_PROFILE("MLMG::interpCorrection_1");

    IntVect nghost(0);
    if (cf_strategy == CFStrategy::ghostnodes) {
        nghost = IntVect(linop.getNGrow(alev));
    }

    MF & crse_cor = cor[alev-1][0];
    MF & fine_cor = cor[alev  ][0];

    const Geometry& crse_geom = linop.Geom(alev-1,0);

    int ng_src = 0;
    // No ghost cells in the hidden direction: interpolationAmr views cfine as 2D.
    IntVect ng_dst = linop.isCellCentered() ? ngSol() : IntVect(0);
    if (cf_strategy == CFStrategy::ghostnodes)
    {
        ng_src = linop.getNGrow(alev-1);
        ng_dst = IntVect(linop.getNGrow(alev-1));
        if constexpr (IsMultiFabLike_v<MF>) {
            crse_cor.FillBoundary(0, ncomp, IntVect(ng_src), crse_geom.periodicity());
        } else {
            amrex::Abort("MLMG: CFStrategy::ghostnodes not supported for non-MultiFab like types");
        }
    }

    MF cfine = linop.makeCoarseAmr(alev, ng_dst,
                                   MFInfo().SetArena(The_Async_Arena()));
    setVal(cfine, RT(0.0));
    ParallelCopy(cfine, crse_cor, 0, 0, ncomp, IntVect(ng_src), ng_dst,
                 crse_geom.periodicity());

    linop.interpolationAmr(alev, fine_cor, cfine, nghost); // NOLINT(readability-suspicious-call-argument)
}

// Interpolate correction between MG levels
// inout: Correction (cor) on coarse MG lev.  (out due to FillBoundary)
// out  : Correction (cor) on fine MG lev.
template <typename MF>
void
MLMGT<MF>::interpCorrection (int alev, int mglev)
{
    BL_PROFILE("MLMG::interpCorrection_2");

    MF& crse_cor = cor[alev][mglev+1];
    MF& fine_cor = cor[alev][mglev  ];
    linop.interpAssign(alev, mglev, fine_cor, crse_cor);
}

// (Fine MG level correction) += I(Coarse MG level correction)
template <typename MF>
void
MLMGT<MF>::addInterpCorrection (int alev, int mglev)
{
    BL_PROFILE("MLMG::addInterpCorrection()");

    const MF& crse_cor = cor[alev][mglev+1];
    MF&       fine_cor = cor[alev][mglev  ];

    MF cfine;
    const MF* cmf;

    if (linop.isMFIterSafe(alev, mglev, mglev+1))
    {
        cmf = &crse_cor;
    }
    else
    {
        cfine = linop.makeCoarseMG(alev, mglev, IntVect(0),
                                   MFInfo().SetArena(The_Async_Arena()));
        ParallelCopy(cfine, crse_cor, 0, 0, ncomp);
        cmf = &cfine;
    }

    linop.interpolation(alev, mglev, fine_cor, *cmf);
}

// Compute rescor = res - L(cor)
// in   : res
// inout: cor (out due to FillBoundary in linop.correctionResidual)
// out  : rescor
template <typename MF>
void
MLMGT<MF>::computeResOfCorrection (int amrlev, int mglev)
{
    BL_PROFILE("MLMG:computeResOfCorrection()");
    MF      & x =    cor[amrlev][mglev];
    const MF& b =    res[amrlev][mglev];
    MF      & r = rescor[amrlev][mglev];
    linop.correctionResidual(amrlev, mglev, r, x, b, BCMode::Homogeneous);
}

// Compute single-level masked inf-norm of Residual (res).
template <typename MF>
auto
MLMGT<MF>::ResNormInf (int alev, bool local) -> RT
{
    BL_PROFILE("MLMG::ResNormInf()");
    return linop.normInf(alev, res[alev][0], local);
}

// Computes multi-level masked inf-norm of Residual (res).
template <typename MF>
auto
MLMGT<MF>::MLResNormInf (int alevmax, bool local) -> RT
{
    BL_PROFILE("MLMG::MLResNormInf()");
    RT r = RT(0.0);
    for (int alev = 0; alev <= alevmax; ++alev)
    {
        r = std::max(r, ResNormInf(alev,true));
    }
    if (!local) { ParallelAllReduce::Max(r, ParallelContext::CommunicatorSub()); }
    return r;
}

// Compute multi-level masked inf-norm of RHS (rhs).
template <typename MF>
auto
MLMGT<MF>::MLRhsNormInf (bool local) -> RT
{
    BL_PROFILE("MLMG::MLRhsNormInf()");
    RT r = RT(0.0);
    for (int alev = 0; alev <= finest_amr_lev; ++alev) {
        auto t = linop.normInf(alev, rhs[alev], true);
        r = std::max(r, t);
    }
    if (!local) { ParallelAllReduce::Max(r, ParallelContext::CommunicatorSub()); }
    return r;
}

template <typename MF>
void
MLMGT<MF>::makeSolvable ()
{
    auto const& offset = linop.getSolvabilityOffset(0, 0, rhs[0]);
    if (verbose >= 4) {
        for (int c = 0; c < ncomp; ++c) {
            amrex::Print() << print_ident << "MLMG: Subtracting " << offset[c] << " from rhs component "
                           << c << "\n";
        }
    }
    for (int alev = 0; alev < namrlevs; ++alev) {
        linop.fixSolvabilityByOffset(alev, 0, rhs[alev], offset);
    }
}

template <typename MF>
void
MLMGT<MF>::makeSolvable (int amrlev, int mglev, MF& mf)
{
    auto const& offset = linop.getSolvabilityOffset(amrlev, mglev, mf);
    if (verbose >= 4) {
        for (int c = 0; c < ncomp; ++c) {
            amrex::Print() << print_ident << "MLMG: Subtracting " << offset[c]
                           << " from mf component c = " << c
                           << " on level (" << amrlev << ", " << mglev << ")\n";
        }
    }
    linop.fixSolvabilityByOffset(amrlev, mglev, mf, offset);
}

template <typename MF>
template <class TMF>
requires (std::same_as<TMF,MultiFab>)
void
MLMGT<MF>::configureAlgMG (MLAlgMG& s, bool singular, bool with_options)
{
    // Dependent type: AlgMG stays a forward declaration in this header.
    AlgMG<RT>& a = s.solver();
    a.setVerbose(bottom_verbose);
    a.setPrintIndentation(print_ident + "    ");
    a.setThrowException(throw_exception);
    // Settings that select the setup (singular flag, Krylov type, the user's
    // options) are applied once per assembled matrix. Reapplying them on
    // every solve could toggle a value against the callback and redo the
    // expensive AlgMG setup each time.
    if (with_options) {
        a.setSingular(singular);
        a.setKrylovSolver(AlgMG<RT>::KrylovSolver::bicgstab);
        if (m_algmg_options) { m_algmg_options(a); }
    }
}

template <typename MF>
template <class TMF>
requires (std::same_as<TMF,MultiFab>)
void
MLMGT<MF>::algmgSolve (MLAlgMG& s, MF& x, MF const& b)
{
    // As a preconditioner MLMG must be a fixed linear operation: one V-cycle.
    if (precond_mode) {
        s.applyVcycle(x, b);
    } else {
        try {
            s.solve(x, b, m_algmg_reltol, RT(0), bottom_maxiter);
        } catch (std::runtime_error const& e) {
            throw error(e.what());
        }
    }
}

template <typename MF>
template <class TMF>
requires (std::same_as<TMF,MultiFab>)
void
MLMGT<MF>::bottomSolveWithAlgMG (MF& x, const MF& b)
{
    const int amrlev = 0;
    const int mglev  = linop.NMGLevels(amrlev) - 1;

    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(ncomp == 1, "MLMG: AlgMG needs ncomp == 1");

    bool const fresh = (m_algmg_bottom == nullptr);
    if (fresh) { m_algmg_bottom = linop.makeAlgMG(mglev); }
    configureAlgMG(*m_algmg_bottom, linop.isBottomSingular(), fresh);
    algmgSolve(*m_algmg_bottom, x, b);

    if (linop.isSingular(amrlev) && linop.getEnforceSingularSolvable()) {
        makeSolvable(amrlev, mglev, x);
    }
}

template <typename MF>
template <class TMF>
requires (std::same_as<TMF,MultiFab>)
void
MLMGT<MF>::algmgLevel0Solve ()
{
    BL_PROFILE("MLMG::algmgLevel0Solve()");

    auto t0 = amrex::second();

    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(ncomp == 1, "MLMG: AlgMG needs ncomp == 1");

    bool const fresh = (m_algmg_level0 == nullptr);
    if (fresh) { m_algmg_level0 = linop.makeAlgMG(0); }
    configureAlgMG(*m_algmg_level0, linop.isSingular(0), fresh);
    algmgSolve(*m_algmg_level0, cor[0][0], res[0][0]);

    // Known overset cells must not receive a correction; the matrix rows
    // there are identities with a zero rhs, so this is a safety pass.
    linop.applyOverset(0, cor[0][0]);

    if (linop.isSingular(0) && linop.getEnforceSingularSolvable()) {
        makeSolvable(0, 0, cor[0][0]);
    }

    if (! timer.empty()) {
        timer[bottom_time] += amrex::second() - t0;
    }
}

template <typename MF>
bool
MLMGT<MF>::hybridShouldSwitch (Vector<RT> const& norms, RT max_norm,
                               RT best_norm, std::string& reason) const
{
    RT const rnorm = norms.back();
    if (!amrex::isfinite(rnorm)) {
        reason = "non-finite residual";
        return true;
    }
    if (rnorm > RT(1.e20)*max_norm ||
        rnorm > hybrid_divergence_factor*best_norm) {
        reason = "diverging";
        return true;
    }
    const int w = hybrid_stall_window;
    if (w > 0 && int(norms.size()) > w) {
        const RT r_old = norms[norms.size()-1-w];
        if (rnorm > std::pow(hybrid_stall_rate, RT(w)) * r_old) {
            reason = "stalling";
            return true;
        }
    }
    return false;
}

#if defined(AMREX_USE_HYPRE) && (AMREX_SPACEDIM > 1)
template <typename MF>
template <class TMF>
requires (std::same_as<TMF,MultiFab>)
void
MLMGT<MF>::bottomSolveWithHypre (MF& x, const MF& b)
{
    const int amrlev = 0;
    const int mglev  = linop.NMGLevels(amrlev) - 1;

    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(ncomp == 1, "bottomSolveWithHypre doesn't work with ncomp > 1");

    if (linop.isCellCentered())
    {
        if (hypre_solver == nullptr)  // We should reuse the setup
        {
            hypre_solver = linop.makeHypre(hypre_interface);

            hypre_solver->setVerbose(bottom_verbose);
            if (hypre_interface == amrex::Hypre::Interface::ij) {
                hypre_solver->setHypreOptionsNamespace(hypre_options_namespace);
            } else {
                hypre_solver->setHypreOldDefault(hypre_old_default);
                hypre_solver->setHypreRelaxType(hypre_relax_type);
                hypre_solver->setHypreRelaxOrder(hypre_relax_order);
                hypre_solver->setHypreNumSweeps(hypre_num_sweeps);
                hypre_solver->setHypreStrongThreshold(hypre_strong_threshold);
            }

            const BoxArray& ba = linop.m_grids[amrlev].back();
            const DistributionMapping& dm = linop.m_dmap[amrlev].back();
            const Geometry& geom = linop.m_geom[amrlev].back();

            hypre_bndry = std::make_unique<MLMGBndryT<MF>>(ba, dm, ncomp, geom);
            hypre_bndry->setHomogValues();
            const Real* dx = linop.m_geom[0][0].CellSize();
            IntVect crse_ratio = linop.m_coarse_data_crse_ratio.allGT(0) ? linop.m_coarse_data_crse_ratio : IntVect(1);
            RealVect bclocation(AMREX_D_DECL(0.5*dx[0]*crse_ratio[0],
                                             0.5*dx[1]*crse_ratio[1],
                                             0.5*dx[2]*crse_ratio[2]));
            hypre_bndry->setLOBndryConds(linop.m_lobc, linop.m_hibc, IntVect(-1), bclocation,
                                         linop.m_coarse_fine_bc_type);
        }

        // IJ interface understands absolute tolerance API of HYPRE
        amrex::Real hypre_abstol =
            (hypre_interface == amrex::Hypre::Interface::ij)
            ? bottom_abstol : Real(-1.0);
        hypre_solver->setThrowException(throw_exception);
        try {
            hypre_solver->solve(
                x, b, bottom_reltol, hypre_abstol, bottom_maxiter, *hypre_bndry,
                linop.getMaxOrder());
        } catch (std::runtime_error const& e) {
            throw error(e.what());
        }
    }
    else
    {
        if (hypre_node_solver == nullptr)
        {
            hypre_node_solver =
                linop.makeHypreNodeLap(bottom_verbose, hypre_options_namespace);
        }
        hypre_node_solver->setThrowException(throw_exception);
        try {
            hypre_node_solver->solve(x, b, bottom_reltol, bottom_abstol, bottom_maxiter);
        } catch (std::runtime_error const& e) {
            throw error(e.what());
        }
    }

    // For singular problems there may be a large constant added to all values of the solution
    // For precision reasons we enforce that the average of the correction from HYPRE is 0
    if (linop.isSingular(amrlev) && linop.getEnforceSingularSolvable())
    {
        makeSolvable(amrlev, mglev, x);
    }
}
#endif

#if defined(AMREX_USE_PETSC) && (AMREX_SPACEDIM > 1)
template <typename MF>
template <class TMF>
requires (std::same_as<TMF,MultiFab>)
void
MLMGT<MF>::bottomSolveWithPETSc (MF& x, const MF& b)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(ncomp == 1, "bottomSolveWithPETSc doesn't work with ncomp > 1");

    if(petsc_solver == nullptr)
    {
        petsc_solver = linop.makePETSc();
        petsc_solver->setVerbose(bottom_verbose);

        const BoxArray& ba = linop.m_grids[0].back();
        const DistributionMapping& dm = linop.m_dmap[0].back();
        const Geometry& geom = linop.m_geom[0].back();

        petsc_bndry = std::make_unique<MLMGBndryT<MF>>(ba, dm, ncomp, geom);
        petsc_bndry->setHomogValues();
        const Real* dx = linop.m_geom[0][0].CellSize();
        auto crse_ratio = linop.m_coarse_data_crse_ratio.allGT(0) ? linop.m_coarse_data_crse_ratio : IntVect(1);
        RealVect bclocation(AMREX_D_DECL(0.5*dx[0]*crse_ratio[0],
                                         0.5*dx[1]*crse_ratio[1],
                                         0.5*dx[2]*crse_ratio[2]));
        petsc_bndry->setLOBndryConds(linop.m_lobc, linop.m_hibc, IntVect(-1), bclocation,
                                     linop.m_coarse_fine_bc_type);
    }
    petsc_solver->solve(x, b, bottom_reltol, Real(-1.), bottom_maxiter, *petsc_bndry,
                        linop.getMaxOrder());
}
#endif

template <typename MF>
void
MLMGT<MF>::checkPoint (const Vector<MultiFab*>& a_sol,
                       const Vector<MultiFab const*>& a_rhs,
                       RT a_tol_rel, RT a_tol_abs, const char* a_file_name) const
{
    std::string file_name(a_file_name);
    UtilCreateCleanDirectory(file_name, false);

    if (ParallelContext::IOProcessorSub())
    {
        std::string HeaderFileName(std::string(a_file_name)+"/Header");
        std::ofstream HeaderFile;
        HeaderFile.open(HeaderFileName.c_str(), std::ofstream::out   |
                                                std::ofstream::trunc |
                                                std::ofstream::binary);
        if( ! HeaderFile.good()) {
            FileOpenFailed(HeaderFileName);
        }

        HeaderFile.precision(17);

        std::string norm_name = getEnumNameString(norm_type);

        HeaderFile << linop.name() << "\n"
                   << "a_tol_rel = " << a_tol_rel << "\n"
                   << "a_tol_abs = " << a_tol_abs << "\n"
                   << "verbose = " << verbose << "\n"
                   << "max_iters = " << max_iters << "\n"
                   << "nu1 = " << nu1 << "\n"
                   << "nu2 = " << nu2 << "\n"
                   << "nuf = " << nuf << "\n"
                   << "nub = " << nub << "\n"
                   << "max_fmg_iters = " << max_fmg_iters << "\n"
                   << "bottom_solver = " << static_cast<int>(bottom_solver) << "\n"
                   << "bottom_verbose = " << bottom_verbose << "\n"
                   << "bottom_maxiter = " << bottom_maxiter << "\n"
                   << "bottom_reltol = " << bottom_reltol << "\n"
                   << "convergence_norm = " << norm_name << "\n"
                   << "namrlevs = " << namrlevs << "\n"
                   << "finest_amr_lev = " << finest_amr_lev << "\n"
                   << "linop_prepared = " << linop_prepared << "\n"
                   << "solve_called = " << solve_called << "\n";

        for (int ilev = 0; ilev <= finest_amr_lev; ++ilev) {
            UtilCreateCleanDirectory(file_name+"/Level_"+std::to_string(ilev), false);
        }
    }

    ParallelContext::BarrierSub();

    for (int ilev = 0; ilev <= finest_amr_lev; ++ilev) {
        VisMF::Write(*a_sol[ilev], file_name+"/Level_"+std::to_string(ilev)+"/sol");
        VisMF::Write(*a_rhs[ilev], file_name+"/Level_"+std::to_string(ilev)+"/rhs");
    }

    linop.checkPoint(file_name+"/linop");
}

template <typename MF>
void
MLMGT<MF>::incPrintIdentation ()
{
    print_ident.resize(print_ident.size()+4, ' ');
}

template <typename MF>
void
MLMGT<MF>::decPrintIdentation ()
{
    if (print_ident.size() > 4) {
        print_ident.resize(print_ident.size()-4, ' ');
    } else {
        print_ident.clear();
    }
}

extern template class MLMGT<MultiFab>;
#ifdef AMREX_MLMG_HAS_FLOAT
extern template class MLMGT<fMultiFab>;
#endif

/// \ingroup amrex_solver_mlmg
using MLMG = MLMGT<MultiFab>;

}

#endif
