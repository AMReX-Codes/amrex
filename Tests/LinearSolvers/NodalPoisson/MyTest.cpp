#include "MyTest.H"

#include <AMReX_GMRES_MLMG.H>
#include <AMReX_MLNodeLaplacian.H>
#ifdef AMREX_USE_HYPRE
#include <AMReX_HypreMLNodeLap.H>
#endif
#include <AMReX_ParmParse.H>
#include <AMReX_FillPatchUtil.H>
#include <AMReX_PlotFileUtil.H>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <numbers>

using namespace amrex;

MyTest::MyTest ()
{
    readParameters();
    initData();
}

void
MyTest::setMultigridType (std::string const& name)
{
    multigrid_type = amrex::getEnumCaseInsensitive<MultigridType>(name);
    amrex::Print() << "\nMultigrid type: " << name << "\n";
}

void
MyTest::solve ()
{
    BL_PROFILE("NodalPoisson::solve()");

    if (test_sigma_update) {
        testSigmaUpdate();
        return;
    }

    LPInfo info;
    info.setAgglomeration(agglomeration);
    info.setConsolidation(consolidation);
    info.setSemicoarsening(semicoarsening);
    info.setMaxCoarseningLevel(max_coarsening_level);
    info.setMixedPrecision(mixed_precision);
    info.setMaxSemicoarseningLevel(max_semicoarsening_level);
    info.setSemicoarseningDirection(semicoarsening_direction);

    if (composite_solve)
    {
        MLNodeLaplacian linop(geom, grids, dmap, info);
        //linop.setSmoothNumSweeps(smooth_num_sweeps);
        if (sigma_coarsening) {
            linop.setCoarseningStrategy(MLNodeLaplacian::CoarseningStrategy::Sigma);
        }

        // periodic: singular problem (the exact solution is periodic)
        const auto bct = periodic ? LinOpBCType::Periodic : LinOpBCType::Dirichlet;
        linop.setDomainBC({AMREX_D_DECL(bct, bct, bct)}, {AMREX_D_DECL(bct, bct, bct)});

        for (int ilev = 0; ilev <= max_level; ++ilev) {
            linop.setSigma(ilev, sigma[ilev]);
        }

        MLMG mlmg(linop);
        mlmg.setMaxIter(max_iter);
        mlmg.setMaxFmgIter(max_fmg_iter);
        mlmg.setVerbose(verbose);
        mlmg.setBottomVerbose(bottom_verbose);
        mlmg.setMultigridType(multigrid_type);
        if (hybrid_stall_rate >= 0) { mlmg.setHybridStallCriterion(4, hybrid_stall_rate); }
        // solution is passed to MLMG::solve to provide an initial guess.
        // Additionally it also provides boundary conditions for Dirichlet
        // boundaries if there are any.
        if (const_solution) { // u = 1: unit Dirichlet values, zero rhs
            for (int ilev = 0; ilev <= max_level; ++ilev) {
                exact_solution[ilev].setVal(1.0);
                rhs[ilev].setVal(0.0);
            }
        }
        for (int ilev = 0; ilev <= max_level; ++ilev) {
            MultiFab::Copy(solution[ilev], exact_solution[ilev], 0, 0, 1, 0);
            const Box& interior = amrex::surroundingNodes(
                amrex::grow(geom[ilev].Domain(), -1));
            // Usually we want the best initial guess.  For testing here,
            // we set the domain boundaries to exact solution and zero out
            // the interior.
            solution[ilev].setVal(0.0, interior, 0, 1, 0);
        }

        Vector<iMultiFab> omask(max_level+1);
        if (overset) {
            for (int ilev = 0; ilev <= max_level; ++ilev) {
                omask[ilev].define(solution[ilev].boxArray(), dmap[ilev], 1, 0);
                const auto dx = geom[ilev].CellSizeArray();
                const auto probhi = geom[ilev].ProbHiArray();
                auto const& ma = omask[ilev].arrays();
                auto const& sa = solution[ilev].arrays();
                auto const& ea = exact_solution[ilev].const_arrays();
                amrex::ParallelFor(omask[ilev], [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
                {
                    amrex::ignore_unused(j,k);
                    Real r2 = AMREX_D_TERM(  amrex::Math::powi<2>(Real(i)*dx[0] - Real(0.5)*probhi[0]),
                                           + amrex::Math::powi<2>(Real(j)*dx[1] - Real(0.5)*probhi[1]),
                                           + amrex::Math::powi<2>(Real(k)*dx[2] - Real(0.5)*probhi[2]));
                    if (r2 < Real(0.01)) { // known node
                        ma[b](i,j,k) = 0;
                        sa[b](i,j,k) = ea[b](i,j,k);
                    } else {
                        ma[b](i,j,k) = 1;
                    }
                });
                Gpu::streamSynchronize();
                linop.setOversetMask(ilev, omask[ilev]);
            }
        }

        if (use_gmres) {
            GMRESMLMG gmsolver(mlmg);
            gmsolver.setVerbose(verbose);
            gmsolver.solve(GetVecOfPtrs(solution), GetVecOfConstPtrs(rhs), reltol, 0.0);
        } else if (use_mlhypre) {
#ifdef AMREX_USE_HYPRE
            // Composite solve of all AMR levels with HypreMLNodeLap (hypre or
            // AlgMG backend, <mlhypre_prefix>.backend), compared with MLMG
            // from the same initial guess and boundary values.
            Vector<MultiFab> sol_mlmg(max_level+1);
            for (int ilev = 0; ilev <= max_level; ++ilev) {
                sol_mlmg[ilev].define(solution[ilev].boxArray(), solution[ilev].DistributionMap(), 1,
                                      solution[ilev].nGrowVect());
                MultiFab::Copy(sol_mlmg[ilev], solution[ilev], 0, 0, 1, solution[ilev].nGrowVect());
            }
            mlmg.solve(GetVecOfPtrs(sol_mlmg), GetVecOfConstPtrs(rhs), reltol, 0.0);

            HypreMLNodeLap hyp(linop, mlhypre_prefix, verbose);
            if (mlhypre_test_throw > 0) {
                Vector<MultiFab> nan_rhs(max_level+1);
                for (int ilev = 0; ilev <= max_level; ++ilev) {
                    nan_rhs[ilev].define(rhs[ilev].boxArray(), rhs[ilev].DistributionMap(), 1, 0);
                    MultiFab::Copy(nan_rhs[ilev], rhs[ilev], 0, 0, 1, 0);
                    auto& mf = (mlhypre_test_throw == 1) ? nan_rhs[ilev] : solution[ilev];
                    mf.setVal(std::numeric_limits<Real>::quiet_NaN(), 0, 1, 0);
                }
                hyp.setThrowException(true);
                try {
                    hyp.solve(GetVecOfPtrs(solution), GetVecOfConstPtrs(nan_rhs), reltol, 0.0,
                              max_iter);
                } catch (std::runtime_error const& e) {
                    amrex::Print() << "mlhypre_test_throw: caught \"" << e.what() << "\"\n";
                    return;
                }
                amrex::Abort("mlhypre_test_throw: the solve did not throw");
            }
            // The rhs at Dirichlet nodes is not used, and MLMG allows NaNs there
            Vector<MultiFab> hyp_rhs(max_level+1);
            for (int ilev = 0; ilev <= max_level; ++ilev) {
                hyp_rhs[ilev].define(rhs[ilev].boxArray(), rhs[ilev].DistributionMap(), 1, 0);
                MultiFab::Copy(hyp_rhs[ilev], rhs[ilev], 0, 0, 1, 0);
                if (mlhypre_nan_dirichlet_rhs) {
                    Box const ndom = amrex::surroundingNodes(geom[ilev].Domain());
                    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
                        hyp_rhs[ilev].setVal(std::numeric_limits<Real>::quiet_NaN(),
                                             amrex::bdryLo(ndom, d), 0, 1, 0);
                        hyp_rhs[ilev].setVal(std::numeric_limits<Real>::quiet_NaN(),
                                             amrex::bdryHi(ndom, d), 0, 1, 0);
                    }
                }
            }
            auto compare_with_mlmg = [&] ()
            {
                for (int ilev = 0; ilev <= max_level; ++ilev) {
                    MultiFab diff(solution[ilev].boxArray(), solution[ilev].DistributionMap(), 1, 0);
                    MultiFab::Copy(diff, solution[ilev], 0, 0, 1, 0);
                    // const_solution: against the exact (constant) solution
                    MultiFab const& ref = const_solution ? exact_solution[ilev] : sol_mlmg[ilev];
                    MultiFab::Subtract(diff, ref, 0, 0, 1, 0);
                    // Singular (periodic) problems: solutions differ by a constant
                    const Real dmax = periodic ? Real(0.5)*(diff.max(0) - diff.min(0)) : diff.norm0();
                    const Real smax = ref.norm0();
                    std::string const rname = const_solution ? "exact" : "MLMG";
                    amrex::Print() << "Level " << ilev << ": max |HypreMLNodeLap - " << rname << "| = "
                                   << dmax << " (max |" << rname << "| = " << smax << ")\n";
                    if (mlhypre_max_diff > Real(0.0) && !(dmax <= mlhypre_max_diff*smax)) {
                        amrex::Abort("HypreMLNodeLap differs from " + rname + " by more than "
                                     "mlhypre_max_diff on level " + std::to_string(ilev));
                    }
                    if (const_solution) { // MLMG must reproduce u = 1 as well
                        MultiFab::Copy(diff, sol_mlmg[ilev], 0, 0, 1, 0);
                        diff.plus(Real(-1.0), 0, 1, 0);
                        const Real mmax = diff.norm0();
                        amrex::Print() << "Level " << ilev << ": max |MLMG - exact| = " << mmax << "\n";
                        if (mlhypre_max_diff > Real(0.0) && !(mmax <= mlhypre_max_diff)) {
                            amrex::Abort("MLMG differs from exact by more than mlhypre_max_diff on level "
                                         + std::to_string(ilev));
                        }
                    }
                }
            };
            auto check_iters = [&] ()
            {
                if (mlhypre_max_iters >= 0 && hyp.getNumIters() > mlhypre_max_iters) {
                    amrex::Abort("HypreMLNodeLap took " + std::to_string(hyp.getNumIters()) +
                                 " iterations, more than mlhypre_max_iters");
                }
            };
            hyp.solve(GetVecOfPtrs(solution), GetVecOfConstPtrs(hyp_rhs), reltol, 0.0, max_iter);
            compare_with_mlmg();
            check_iters();
            // mlhypre_num_solves > 1: sigma and the right-hand side scaled by
            // 2 (the same solution), the matrix updated in place with the
            // solver setup kept, and solved again from the same initial guess.
            // A copy of sigma is scaled: the next trial solves the original
            // problem again.
            Vector<MultiFab> sigma2(max_level+1);
            for (int ilev = 0; ilev <= max_level; ++ilev) {
                sigma2[ilev].define(sigma[ilev].boxArray(), sigma[ilev].DistributionMap(),
                                    1, sigma[ilev].nGrow());
                MultiFab::Copy(sigma2[ilev], sigma[ilev], 0, 0, 1, sigma[ilev].nGrow());
            }
            for (int isolve = 1; isolve < mlhypre_num_solves; ++isolve) {
                for (int ilev = 0; ilev <= max_level; ++ilev) {
                    if (mlhypre_sigma_nonuniform) {
                        // sigma *= 2 + cos(2 pi x)/2: a change the scaling to
                        // the kept setup's matrix cannot absorb
                        auto const dx = geom[ilev].CellSizeArray();
                        auto const problo = geom[ilev].ProbLoArray();
                        auto const& sa = sigma2[ilev].arrays();
                        amrex::ParallelFor(sigma2[ilev], sigma2[ilev].nGrowVect(),
                        [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
                        {
                            amrex::ignore_unused(j,k);
                            Real const x = problo[0] + (Real(i) + Real(0.5))*dx[0];
                            sa[b](i,j,k) *= Real(2.0) + Real(0.5)*std::cos(Real(2.0)*std::numbers::pi_v<Real>*x);
                        });
                        Gpu::streamSynchronize();
                    } else {
                        sigma2[ilev].mult(Real(2.0), 0, 1, sigma2[ilev].nGrow());
                        hyp_rhs[ilev].mult(Real(2.0), 0, 1, 0);
                    }
                    linop.setSigma(ilev, sigma2[ilev]);
                    MultiFab::Copy(solution[ilev], exact_solution[ilev], 0, 0, 1, 0);
                    const Box& interior = amrex::surroundingNodes(
                        amrex::grow(geom[ilev].Domain(), -1));
                    solution[ilev].setVal(0.0, interior, 0, 1, 0);
                }
                if (mlhypre_sigma_nonuniform) {
                    // A new problem: MLMG solves it too (its operator is
                    // updated at the solve)
                    for (int ilev = 0; ilev <= max_level; ++ilev) {
                        MultiFab::Copy(sol_mlmg[ilev], solution[ilev], 0, 0, 1, 0);
                    }
                    mlmg.solve(GetVecOfPtrs(sol_mlmg), GetVecOfConstPtrs(rhs), reltol, 0.0);
                }
                if (mlhypre_reuse_setup) {
                    hyp.setReuseSolverSetup(mlhypre_reuse_off_solve <= 0 ||
                                            isolve < mlhypre_reuse_off_solve);
                }
                if (isolve == 1 && mlhypre_reuse_max_change > Real(0.0)) {
                    hyp.setReuseSetupMaxChange(mlhypre_reuse_max_change);
                }
                hyp.updateMatrix();
                hyp.solve(GetVecOfPtrs(solution), GetVecOfConstPtrs(hyp_rhs), reltol, 0.0, max_iter);
                compare_with_mlmg();
                check_iters();
            }
#else
            amrex::Abort("use_mlhypre requires USE_HYPRE=TRUE");
#endif
        } else {
            mlmg.solve(GetVecOfPtrs(solution), GetVecOfConstPtrs(rhs), reltol, 0.0);
        }
    }
    else // solve level by level
    {
        for (int ilev = 0; ilev <= max_level; ++ilev)
        {
            MLNodeLaplacian linop({geom[ilev]}, {grids[ilev]}, {dmap[ilev]}, info);

            linop.setDomainBC({AMREX_D_DECL(LinOpBCType::Dirichlet,
                                            LinOpBCType::Dirichlet,
                                            LinOpBCType::Dirichlet)},
                              {AMREX_D_DECL(LinOpBCType::Dirichlet,
                                            LinOpBCType::Dirichlet,
                                            LinOpBCType::Dirichlet)});

            linop.setSigma(0, sigma[ilev]); // set solver's level 0 sigma.

            MLMG mlmg(linop);
            mlmg.setMaxIter(max_iter);
            mlmg.setMaxFmgIter(max_fmg_iter);
            mlmg.setVerbose(verbose);
            mlmg.setBottomVerbose(bottom_verbose);
            mlmg.setMultigridType(multigrid_type);
            if (hybrid_stall_rate >= 0) { mlmg.setHybridStallCriterion(4, hybrid_stall_rate); }
#ifdef AMREX_USE_HYPRE
            if (use_hypre) {
                mlmg.setBottomSolver(MLMG::BottomSolver::hypre);
                mlmg.setHypreInterface(hypre_interface);
            }
#endif
            // solution is passed to MLMG::solve to provide an initial guess.
            // Additionally it also provides boundary conditions for Dirichlet
            // boundaries if there are any.
            if (ilev == 0) {
                MultiFab::Copy(solution[ilev], exact_solution[ilev], 0, 0, 1, 0);
                const Box& interior = amrex::surroundingNodes(
                    amrex::grow(geom[ilev].Domain(), -1));
                // Usually we want the best initial guess.  For testing here,
                // we set the domain boundaries to exact solution and zero out
                // the interior.
                solution[ilev].setVal(0.0, interior, 0, 1, 0);
            } else {
                // Coarse/fine boundary is Dirichlet.
                // For fine levels, we interpolate from coarse to fine to set up
                // the coarse/fine Dirichlet boundary.
                PhysBCFunctNoOp bcnoop;
                Vector<BCRec> bcrec(1);
                amrex::InterpFromCoarseLevel(solution[ilev], 0.0,
                                             solution[ilev-1], 0, 0, 1,
                                             geom[ilev-1], geom[ilev],
                                             bcnoop, 0, bcnoop, 0,
                                             IntVect{ref_ratio},
                                             &node_bilinear_interp,
                                             bcrec, 0);
            }

            if (use_gmres) {
                GMRESMLMG gmsolver(mlmg);
                gmsolver.setVerbose(verbose);
                gmsolver.solve(solution[ilev], rhs[ilev], reltol, 0.0);
            } else {
                mlmg.solve({&solution[ilev]}, {&rhs[ilev]}, reltol, 0.0);
            }
        }
    }
}

void
MyTest::compute_norms () const
{
    if (test_sigma_update) { return; }

    for (int ilev = 0; ilev <= max_level; ++ilev) {
        amrex::Print() << "Level " << ilev << "\n";
        MultiFab error(solution[ilev].boxArray(), solution[ilev].DistributionMap(), 1, 0);
        MultiFab::Copy(error, solution[ilev], 0, 0, 1, 0);
        MultiFab::Subtract(error, exact_solution[ilev], 0, 0, 1, 0);

        auto mask = error.OwnerMask(geom[ilev].periodicity());

        const Real maxerr = error.norm0(*mask, 0, 0);
        amrex::Print() << "    max-norm: " << maxerr << "\n";
        if (max_error > Real(0.0) && !(maxerr <= max_error)) {
            amrex::Abort("Level " + std::to_string(ilev) + " max-norm error exceeds max_error");
        }
        const Real* dx = geom[ilev].CellSize();
        Real dvol = AMREX_D_TERM(dx[0], *dx[1], *dx[2]);
        amrex::Print() << "    1-norm  : " << error.norm1(0, geom[ilev].periodicity())*dvol << "\n";
    }
}

void
MyTest::readParameters ()
{
    ParmParse pp;
    pp.query("max_level", max_level);
    pp.query("ref_ratio", ref_ratio);
    {   // n_cell: one value (cubic domain) or one per direction
        std::vector<int> nc;
        pp.queryarr("n_cell", nc);
        if (nc.size() == 1) {
            n_cell = IntVect(nc[0]);
        } else if (nc.size() == AMREX_SPACEDIM) {
            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) { n_cell[idim] = nc[idim]; }
        } else if (!nc.empty()) {
            amrex::Abort("n_cell needs 1 or AMREX_SPACEDIM values");
        }
    }
    pp.query("max_grid_size", max_grid_size);
    pp.query("domain_ratio", domain_ratio);

    pp.query("composite_solve", composite_solve);
    pp.query("use_gmres", use_gmres);

    pp.query("verbose", verbose);
    pp.query("bottom_verbose", bottom_verbose);
    pp.query("max_iter", max_iter);
    pp.query("max_fmg_iter", max_fmg_iter);
    pp.query("reltol", reltol);
#ifdef AMREX_USE_FLOAT
        reltol = std::max(reltol, 1.e-5F);
#endif

    pp.query("gpu_regtest", gpu_regtest);

    pp.query("agglomeration", agglomeration);
    pp.query("consolidation", consolidation);
    pp.query("semicoarsening", semicoarsening);
    pp.query("mixed_precision", mixed_precision);
    pp.query("overset", overset);
    pp.query("max_error", max_error);
    pp.query("max_coarsening_level", max_coarsening_level);
    pp.query("max_semicoarsening_level", max_semicoarsening_level);
    pp.query("semicoarsening_direction", semicoarsening_direction);
    pp.query("sigma_coarsening", sigma_coarsening);
    //pp.query("smooth_num_sweeps", smooth_num_sweeps);

    pp.query("do_plots", do_plots);
    pp.query("num_trials", num_trials);
    pp.queryarr("multigrid_types", multigrid_types);
    pp.query("hybrid_stall_rate", hybrid_stall_rate);
    pp.query("test_sigma_update", test_sigma_update);
    if (test_sigma_update) { do_plots = false; }

#ifdef AMREX_USE_HYPRE
    pp.query("use_hypre", use_hypre);
    pp.query("use_mlhypre", use_mlhypre);
    pp.query("periodic", periodic);
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!periodic || (composite_solve && domain_ratio == 1.0 &&
                                                   n_cell == IntVect(n_cell.max())),
                                     "periodic requires composite_solve = 1, domain_ratio = 1"
                                     " and a cubic domain");
    pp.query("mlhypre_prefix", mlhypre_prefix);
    pp.query("mlhypre_max_diff", mlhypre_max_diff);
    pp.query("mlhypre_test_throw", mlhypre_test_throw);
    pp.query("fine_at_boundary", fine_at_boundary);
    pp.query("const_solution", const_solution);
    pp.query("mlhypre_nan_dirichlet_rhs", mlhypre_nan_dirichlet_rhs);
    pp.query("mlhypre_num_solves", mlhypre_num_solves);
    pp.query("mlhypre_sigma_nonuniform", mlhypre_sigma_nonuniform);
    pp.query("mlhypre_reuse_max_change", mlhypre_reuse_max_change);
    pp.query("mlhypre_reuse_setup", mlhypre_reuse_setup);
    pp.query("mlhypre_reuse_off_solve", mlhypre_reuse_off_solve);
    pp.query("mlhypre_max_iters", mlhypre_max_iters);
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!(use_mlhypre && overset),
                                     "HypreMLNodeLap does not support overset masks");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!mlhypre_nan_dirichlet_rhs || (use_mlhypre && !periodic),
                                     "mlhypre_nan_dirichlet_rhs requires use_mlhypre = 1 and periodic = 0");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!const_solution || (use_mlhypre && !periodic),
                                     "const_solution requires use_mlhypre = 1 and periodic = 0");
    pp.query("hypre_interface", hypre_interface_i);
    if (hypre_interface_i == 1) {
        hypre_interface = Hypre::Interface::structed;
    } else if (hypre_interface_i == 2) {
        hypre_interface = Hypre::Interface::semi_structed;
    } else {
        hypre_interface = Hypre::Interface::ij;
    }
#endif
}

void
MyTest::initData ()
{
    int nlevels = max_level + 1;
    geom.resize(nlevels);
    grids.resize(nlevels);
    dmap.resize(nlevels);

    solution.resize(nlevels);
    rhs.resize(nlevels);
    exact_solution.resize(nlevels);
    sigma.resize(nlevels);

    // Cubic cells and longest side 1, before domain_ratio stretches y.
    const auto lmax = Real(n_cell.max());
    RealBox rb({AMREX_D_DECL(0.,0.,0.)},
               {AMREX_D_DECL(n_cell[0]/lmax,domain_ratio*n_cell[1]/lmax,n_cell[2]/lmax)});
    Array<int,AMREX_SPACEDIM> is_periodic{AMREX_D_DECL(periodic,periodic,periodic)};
    Geometry::Setup(&rb, 0, is_periodic.data());
    Box domain0(IntVect(0), n_cell-1);
    Box domain = domain0;
    for (int ilev = 0; ilev < nlevels; ++ilev)
    {
        geom[ilev].define(domain);
        domain.refine(ref_ratio);
    }

    domain = domain0;
    for (int ilev = 0; ilev < nlevels; ++ilev)
    {
        grids[ilev].define(domain);
        grids[ilev].maxSize(max_grid_size);
        domain.grow(-n_cell/4);   // fine level cover the middle of the coarse domain
        if (fine_at_boundary) { domain.shift(0, -domain.smallEnd(0)); } // or touch low x
        domain.refine(ref_ratio);
    }

    for (int ilev = 0; ilev < nlevels; ++ilev)
    {
        dmap[ilev].define(grids[ilev]);
        const BoxArray& nba = amrex::convert(grids[ilev],IntVect::TheNodeVector());
        // These are nodal
        solution      [ilev].define(nba        , dmap[ilev], 1, 0);
        rhs           [ilev].define(nba        , dmap[ilev], 1, 0);
        exact_solution[ilev].define(nba        , dmap[ilev], 1, 0);
        // sigma is cell-centered.
        sigma         [ilev].define(grids[ilev], dmap[ilev], 1, 0);

        const auto dx = geom[ilev].CellSizeArray();

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(rhs[ilev],TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.tilebox();
            Array4<Real> const phi = exact_solution[ilev].array(mfi);
            Array4<Real> const rh  = rhs[ilev].array(mfi);
            amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                constexpr Real pi = std::numbers::pi_v<Real>;
                constexpr Real tpi = 2.*pi;
                constexpr Real fpi = 4.*pi;
                constexpr Real fac = tpi*tpi*AMREX_SPACEDIM;

                Real x = Real(i)*dx[0];
#if (AMREX_SPACEDIM > 1)
                Real y = Real(j)*dx[1];
#else
                Real y = Real(0.0);
#endif
#if (AMREX_SPACEDIM > 2)
                Real z = Real(k)*dx[2];
#else
                Real z = Real(0.0);
#endif

                phi(i,j,k) = (std::cos(tpi*x) * std::cos(tpi*y) * std::cos(tpi*z))
                    + Real(0.25) * (std::cos(fpi*x) * std::cos(fpi*y) * std::cos(fpi*z));

                rh(i,j,k) = -fac * (std::cos(tpi*x) * std::cos(tpi*y) * std::cos(tpi*z))
                    -        fac * (std::cos(fpi*x) * std::cos(fpi*y) * std::cos(fpi*z));
            });
        }

        sigma[ilev].setVal(1.0);
    }
}

void
MyTest::testSigmaUpdate ()
{
#if (AMREX_SPACEDIM == 1)
    amrex::Abort("NodalPoisson::testSigmaUpdate: RAP coarsening is not supported in 1D");
#else
    LPInfo info;
    info.setAgglomeration(agglomeration);
    info.setConsolidation(consolidation);
    info.setSemicoarsening(semicoarsening);
    info.setMaxCoarseningLevel(max_coarsening_level);
    info.setMixedPrecision(mixed_precision);
    info.setMaxSemicoarseningLevel(max_semicoarsening_level);

    MLNodeLaplacian linop({geom[0]}, {grids[0]}, {dmap[0]}, info);
    linop.setDomainBC({AMREX_D_DECL(LinOpBCType::Dirichlet,
                                    LinOpBCType::Dirichlet,
                                    LinOpBCType::Dirichlet)},
                      {AMREX_D_DECL(LinOpBCType::Dirichlet,
                                    LinOpBCType::Dirichlet,
                                    LinOpBCType::Dirichlet)});
    if (!mixed_precision) { // which needs sigma coarsening
        linop.setCoarseningStrategy(MLNodeLaplacian::CoarseningStrategy::RAP);
    }

    sigma[0].setVal(Real(1.0));
    linop.setSigma(0, sigma[0]);

    MLMG mlmg(linop);
    mlmg.setVerbose(verbose);
    mlmg.setBottomVerbose(bottom_verbose);

    MultiFab lhs1(exact_solution[0].boxArray(), exact_solution[0].DistributionMap(), 1, 0);
    MultiFab lhs2(exact_solution[0].boxArray(), exact_solution[0].DistributionMap(), 1, 0);
    mlmg.apply({&lhs1}, {exact_solution.data()});

    sigma[0].setVal(Real(2.0));
    linop.setSigma(0, sigma[0]);
    mlmg.apply({&lhs2}, {exact_solution.data()});

    MultiFab diff(exact_solution[0].boxArray(), exact_solution[0].DistributionMap(), 1, 0);
    MultiFab::LinComb(diff, Real(1.0), lhs2, 0, Real(-2.0), lhs1, 0, 0, 1, 0);

    auto mask = diff.OwnerMask(geom[0].periodicity());
    const Real err = diff.norm0(*mask, 0, 0);
    const Real scale = std::max(Real(1.0), lhs2.norm0(*mask, 0, 0));
#ifdef AMREX_USE_FLOAT
    constexpr Real reltol_update = Real(1.e-4);
#else
    constexpr Real reltol_update = Real(1.e-12);
#endif
    const Real tol = reltol_update * scale;

    amrex::Print() << "NodalPoisson sigma update check: max error = "
                   << err << ", tolerance = " << tol << "\n";

    if (err > tol || amrex::isnan(err)) {
        amrex::Abort("NodalPoisson sigma update check failed");
    }

    if (mixed_precision) { // the single precision copy must have the new sigma too
        MultiFab::Copy(solution[0], exact_solution[0], 0, 0, 1, 0);
        solution[0].setVal(0.0, amrex::surroundingNodes(amrex::grow(geom[0].Domain(), -1)), 0, 1, 0);
        mlmg.solve({solution.data()}, {&lhs2}, reltol, 0.0);
        MultiFab::Subtract(solution[0], exact_solution[0], 0, 0, 1, 0);
        const Real solve_err = solution[0].norm0(*mask, 0, 0);
        const Real solve_tol = std::sqrt(reltol_update);
        amrex::Print() << "NodalPoisson sigma update solve: max error = "
                       << solve_err << ", tolerance = " << solve_tol << "\n";
        if (!(solve_err <= solve_tol)) {
            amrex::Abort("NodalPoisson sigma update solve failed");
        }
    }
#endif
}
