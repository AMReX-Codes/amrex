#ifndef AMREX_ML_FAC_H_
#define AMREX_ML_FAC_H_
#include <AMReX_Config.H>

#if (AMREX_SPACEDIM == 3)

#include <AMReX_MLABecLaplacian.H>
#include <AMReX_MultiFab.H>
#include <AMReX_Vector.H>

#include <memory>

namespace amrex {

/**
 * \brief Parameters of MLFAC.
 */
struct MLFACInfo
{
    //! Red-black Gauss-Seidel sweeps before the restriction on each level.
    int pre_smooth = 2;
    //! Red-black Gauss-Seidel sweeps after the prolongation on each level.
    int post_smooth = 2;
    //! Red-black Gauss-Seidel sweeps on the coarsest level of the level-0 V-cycle.
    int bottom_smooth = 4;
    /**
     * Gather the level-0 multigrid levels onto one box once their boxes
     * cannot be coarsened further, so that the V-cycle continues to a
     * coarser bottom.
     */
    bool agglomerate = true;
    int verbose = 0;

    MLFACInfo& setPreSmooth (int n) noexcept { pre_smooth = n; return *this; }
    MLFACInfo& setPostSmooth (int n) noexcept { post_smooth = n; return *this; }
    MLFACInfo& setBottomSmooth (int n) noexcept { bottom_smooth = n; return *this; }
    MLFACInfo& setAgglomeration (bool x) noexcept { agglomerate = x; return *this; }
    MLFACInfo& setVerbose (int v) noexcept { verbose = v; return *this; }
};

/**
 * \brief FAC (fast adaptive composite) multigrid preconditioner for a
 * multi-level MLABecLaplacian.
 *
 * One application is one FAC V-cycle that approximates the inverse of the
 * composite operator `alpha a phi - beta div(b grad phi)` that MLMG solves on
 * the AMR hierarchy, including its coarse/fine interpolation and refluxing:
 *
 *  - From the finest AMR level down to level 1, each level is smoothed with
 *    red-black Gauss-Seidel (with a zero coarse correction in its coarse/fine
 *    ghost cells), and its residual is restricted onto the covered cells of
 *    the next coarser level, together with the coarse/fine flux of its
 *    correction onto the uncovered coarse cells next to it.
 *  - Level 0 is solved approximately by one geometric V-cycle.
 *  - Going up, each level adds the interpolated coarse correction and is
 *    smoothed again.
 *
 * An MLMG V-cycle also runs a multigrid cycle on each AMR level's own grids,
 * coarsened by factors of 2 until they reach the resolution of the next
 * coarser AMR level. FAC only smooths each AMR level at its own resolution
 * and does all of its multigrid coarsening on level 0. This needs fewer
 * kernels and less communication per cycle. The cycle is a fixed linear
 * map, so it can precondition GMRES (see GMRESMLMGT::setPreconditioner).
 *
 * Requirements: 3D, a single component, refinement ratio 2 between AMR
 * levels, boxes of the fine AMR levels that are coarsenable by 2, and periodic, Dirichlet, Neumann, inhomogeneous Neumann, Robin or
 * reflect-odd domain boundaries. Embedded boundaries, overset masks and
 * hidden dimensions (LPInfo::setHiddenDirection) are not supported.
 *
 * The object holds a reference to the operator, which must outlive it.
 * Construct it after the operator has been defined (its grids fixed), call
 * update() whenever the operator's coefficients have changed and MLMG has
 * prepared it, and then apply() any number of times.
 */
class MLFAC
{
public:
    explicit MLFAC (MLABecLaplacian const& linop, MLFACInfo const& info = {});
    ~MLFAC ();

    MLFAC (MLFAC const&) = delete;
    MLFAC (MLFAC&&) = delete;
    MLFAC& operator= (MLFAC const&) = delete;
    MLFAC& operator= (MLFAC&&) = delete;

    /**
     * \brief Read the operator's coefficients.
     *
     * The operator must have been prepared by MLMG, e.g., by MLMG::solve,
     * MLMG::apply, or GMRESMLMGT::solve, since its coefficients
     * changed. GMRESMLMGT::solve calls this itself for a preconditioner set
     * with GMRESMLMGT::setPreconditioner.
     */
    void update ();

    /**
     * \brief Apply one FAC cycle: `sol` = approximate inverse of the
     * composite operator applied to `rhs`.
     *
     * Only the valid cells of `rhs` not covered by a finer level are read.
     * The valid cells of `sol` are overwritten; its values on covered cells
     * are not meaningful.
     */
    void apply (Vector<MultiFab*> const& sol, Vector<MultiFab const*> const& rhs);

    /**
     * \brief The composite operator the cycle approximates the inverse of,
     * applied to `in`, with homogeneous boundary conditions.
     *
     * On the valid cells not covered by a finer level, this equals
     * MLMG::applyPrecond, which GMRESMLMGT uses as its operator. Covered
     * cells of `out` are the average of the finer level's. It is meant for
     * testing.
     */
    void applyOperator (Vector<MultiFab*> const& out, Vector<MultiFab const*> const& in);

    //! Number of AMR levels.
    [[nodiscard]] int numAMRLevels () const noexcept;
    //! Number of geometric multigrid levels on AMR level 0.
    [[nodiscard]] int numLevel0MGLevels () const noexcept;

    //! The implementation; public only so that its GPU kernels can be written in member functions.
    struct Impl;

private:
    std::unique_ptr<Impl> m_impl;
};

}

#endif
#endif
