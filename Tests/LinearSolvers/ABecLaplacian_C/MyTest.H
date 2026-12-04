#ifndef MY_TEST_H_
#define MY_TEST_H_

#include <AMReX_MLMG.H>

#ifdef AMREX_USE_HYPRE
#include <AMReX_Hypre.H>
#endif

class MyTest
{
public:

    MyTest ();

    void solve ();
    void writePlotfile () const;
    void initData ();

    [[nodiscard]] amrex::Vector<std::string> const& getMultigridTypes () const {
        return multigrid_types;
    }
    //! Returns false if this problem does not support the type.
    bool setMultigridType (std::string const& name);

// make these public for cuda
    void initProbPoisson ();
    void initProbABecLaplacian ();
    void initProbABecLaplacianInhomNeumann ();
    void initProbABecLaplacianRobin ();
    void initProbNodeABecLaplacian ();

private:

    void readParameters ();
    void solvePoisson ();
    void solveABecLaplacian ();
    void solveABecLaplacianInhomNeumann (); // also Robin (prob_type 5)
    void solveNodeABecLaplacian ();
    void solveABecLaplacianGMRES ();
    void configureMLMG (amrex::MLMG& mlmg) const;

#ifdef AMREX_USE_HYPRE
    void solveMLHypre ();
#endif

    int max_level = 1;
    int ref_ratio = 2;
    amrex::IntVect n_cell{AMREX_D_DECL(128,128,128)};
    int max_grid_size = 64;

    bool composite_solve = true;

    // 1. Poisson,  2. ABecLaplacian, 3. ABecLaplacian w/ inhomNeumann
    // 4. NodeABecLaplacian
    int prob_type = 1;

    bool use_mlhypre = false; // use multi-level hypre solver
    int mlhypre_num_setups = 1; // repeated setups with use_mlhypre (composite)
    int mlhypre_resolve = 0;    // prob_type 2: solve again after each reused setup
    // Composite mlhypre: the solve must throw with a NaN rhs (1) or, with
    // prob_type = 2, NaN coefficients, i.e. a failing solver (2)
    int mlhypre_test_throw = 0;
    // Composite mlhypre Poisson (prob_type 1, max_level 1): periodic in x,
    // with the fine level at the high-x boundary and unit b coefficients
    bool periodic_x = false;
    // If >= 0: the fine levels extend to the low domain face in this direction
    int fine_lo_face = -1;
    // MLPoisson (prob_type 1): hidden direction with n_cell 1 and ref ratio 1 there
    int hidden_direction = -1;
    amrex::Real max_error = -1.0; // if positive: abort if a level's max-norm error exceeds it
    bool use_hypre_ssamg = false; // this option is for mlhypre only

    // For MLMG solver
    int verbose = 2;
    int bottom_verbose = 0;
    int max_iter = 100;
    int max_fmg_iter = 0;
    int linop_maxorder = 2;
    bool do_plots = true;
    bool agglomeration = true;
    bool consolidation = true;
    bool deterministic = false;
    bool mixed_precision = false;
    bool semicoarsening = false;
    int max_coarsening_level = 30;
    int max_semicoarsening_level = 0;
    int semicoarsening_direction = -1;
    bool use_gauss_seidel = true; // true: red-black, false: jacobi
    bool use_hypre = false;
    bool use_petsc = false;
    amrex::Vector<std::string> multigrid_types{"geometric"};
    amrex::MultigridType multigrid_type = amrex::MultigridType::geometric;
    //! Testing aid: AlgMG as the bottom solver of the geometric cycles of
    //! the hybrid type only, so that the geometric type stays the benchmark.
    bool use_algmg_bottom = false;
    //! Testing aid, not for normal use: a non-negative value overrides the
    //! hybrid stall rate; 0 forces the switch to AlgMG.
    amrex::Real hybrid_stall_rate = -1.0;

    // GMRES
    bool use_gmres = false;

#ifdef AMREX_USE_HYPRE
    int hypre_interface_i = 1;  // 1. structed, 2. semi-structed, 3. ij
    amrex::Hypre::Interface hypre_interface = amrex::Hypre::Interface::structed;
#endif

    amrex::Vector<amrex::Geometry> geom;
    amrex::Vector<amrex::BoxArray> grids;
    amrex::Vector<amrex::DistributionMapping> dmap;

    amrex::Vector<amrex::MultiFab> solution;
    amrex::Vector<amrex::MultiFab> rhs;
    amrex::Vector<amrex::MultiFab> exact_solution;
    amrex::Vector<amrex::MultiFab> robin_a; // prob_type 5
    amrex::Vector<amrex::MultiFab> robin_b;
    amrex::Vector<amrex::MultiFab> robin_f;
    amrex::Vector<amrex::MultiFab> acoef;
    amrex::Vector<amrex::MultiFab> bcoef;

    amrex::Real ascalar = amrex::Real(1.e-3);
    amrex::Real bscalar = 1.0;
};

#endif
