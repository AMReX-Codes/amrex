// Benchmark for MLFAC, the FAC preconditioner for a multi-level
// MLABecLaplacian. It is built but not run by ctest.
//
// It solves one of three problems, chosen with prob:
//
//  - fac (the default): the hierarchy, coefficients and right-hand side of
//    Tests/LinearSolvers/FAC;
//  - abeclap_c: the composite problem of Tests/LinearSolvers/ABecLaplacian_C
//    with prob_type = 2 (inputs-rt-abeclap-com, three levels), i.e.
//    1e-3 phi - div(b grad phi) = f with b a smooth step from 1 to 10 across
//    a sphere, f made from a known solution, Dirichlet (that solution) on the
//    low x and high y faces and Neumann elsewhere, and each fine level
//    covering the middle half of the next coarser one. The error against the
//    known solution is printed too;
//  - fac_abeccoef: prob = fac (hierarchy, homogeneous boundaries and f)
//    with the a and b of abeclap_c, so that the two problems differ only in
//    the hierarchy, the boundaries and f.
//
// to the relative tolerance tol_rel from a zero initial guess with
//
//  1. MLMG alone (V-cycles, after max_fmg_iter F-cycles),
//  2. GMRESMLMG preconditioned by MLMG (one V-cycle per application),
//  3. GMRESMLMG preconditioned by MLFAC (one FAC cycle per application),
//
// and prints, for each, the iteration count, the true relative residual
// max |rhs - L sol| / max |rhs| on the uncovered cells, and the min, median
// and mean wall time of nrep solves after a warm-up solve. It also times
// napply single applications of each preconditioner, MLFAC::update and the
// MLFAC constructor. The timers synchronize the GPU stream and all ranks.
//
// Parameters (with defaults): prob (fac), n_cell (32, a multiple of 32;
// level 0 has n_cell^3 cells), max_grid_size (16), max_order (3), tol_rel
// (1e-10), max_fmg_iter (0), nrep (5), napply (20), verbose (1), and for
// prob = fac only: alpha, beta (1), contrast (2: b varies as
// exp(contrast * a smooth field in [-1, 1])), lo_bc / hi_bc (dirichlet
// periodic neumann / dirichlet periodic dirichlet; also for fac_abeccoef).
// For example, on 8 GPUs:
//
//   mpiexec -n 8 ./Test_LinearSolvers_FAC_Bench_3d n_cell=256 max_grid_size=64
//
// For prob = fac, level 1 is an L-shaped union of two boxes touching the low
// z domain face; level 2 lies inside level 1 and touches the same face, so
// the low z face must not be periodic.

#include <AMReX.H>
#include <AMReX_GpuDevice.H>
#include <AMReX_GMRES_MLMG.H>
#include <AMReX_MLABecLaplacian.H>
#include <AMReX_MLFAC.H>
#include <AMReX_MLMG.H>
#include <AMReX_MultiFab.H>
#include <AMReX_MultiFabUtil.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>

#include <algorithm>
#include <limits>
#include <numbers>
#include <sstream>
#include <string>
#include <vector>

using namespace amrex;

namespace {

LinOpBCType parse_bc (std::string const& s)
{
    if (s == "periodic") { return LinOpBCType::Periodic; }
    if (s == "dirichlet") { return LinOpBCType::Dirichlet; }
    if (s == "neumann") { return LinOpBCType::Neumann; }
    if (s == "robin") { return LinOpBCType::Robin; }
    if (s == "reflect_odd") { return LinOpBCType::reflect_odd; }
    amrex::Abort("unknown boundary type " + s);
    return LinOpBCType::bogus;
}

// max over the uncovered valid cells of |a| and |a - b| (infinite where either is not finite)
std::pair<Real,Real> uncovered_max (Vector<MultiFab> const& a, Vector<MultiFab> const& b, Vector<BoxArray> const& grids)
{
    Real amax = 0;
    Real dmax = 0;
    int const nlevs = static_cast<int>(a.size());
    for (int lev = 0; lev < nlevs; ++lev) {
        iMultiFab mask;
        if (lev + 1 < nlevs) {
            mask = makeFineMask(a[lev].boxArray(), a[lev].DistributionMap(), grids[lev+1], IntVect(2), 1, 0);
        } else {
            mask.define(a[lev].boxArray(), a[lev].DistributionMap(), 1, 0);
            mask.setVal(1);
        }
        auto const& aa = a[lev].const_arrays();
        auto const& ba = b[lev].const_arrays();
        auto const& ma = mask.const_arrays();
        auto const r = ParReduce(TypeList<ReduceOpMax,ReduceOpMax>{}, TypeList<Real,Real>{}, a[lev], IntVect(0),
            [=] AMREX_GPU_DEVICE (int bx, int i, int j, int k) noexcept -> GpuTuple<Real,Real>
            {
                if (ma[bx](i,j,k) == 0) { return {Real(0), Real(0)}; }
                if (!amrex::isfinite(aa[bx](i,j,k)) || !amrex::isfinite(ba[bx](i,j,k))) {
                    return {std::numeric_limits<Real>::infinity(), std::numeric_limits<Real>::infinity()};
                }
                return {std::abs(aa[bx](i,j,k)), std::abs(aa[bx](i,j,k) - ba[bx](i,j,k))};
            });
        amax = std::max(amax, amrex::get<0>(r));
        dmax = std::max(dmax, amrex::get<1>(r));
    }
    ParallelDescriptor::ReduceRealMax(amax);
    ParallelDescriptor::ReduceRealMax(dmax);
    return {amax, dmax};
}

}

int main (int argc, char* argv[])
{
    amrex::Initialize(argc, argv);
    {
        std::string prob = "fac";
        int n_cell = 32;
        int max_grid_size = 16;
        Real alpha = 1.0;
        Real beta = 1.0;
        Real contrast = 2.0; // b varies as exp(contrast * smooth field in [-1, 1])
        int max_order = 3;
        Real tol_rel = 1.e-10;
        // The fine levels touch the low z face, so z must not be periodic
        // (they would need finer levels across the periodic boundary).
        std::vector<std::string> lo_bc_s{"dirichlet", "periodic", "neumann"};
        std::vector<std::string> hi_bc_s{"dirichlet", "periodic", "dirichlet"};
        int verbose = 1;
        int nrep = 5;
        int napply = 20;
        int max_fmg_iter = 0;
        {
            ParmParse pp;
            pp.query("prob", prob);
            pp.query("nrep", nrep);
            pp.query("napply", napply);
            pp.query("n_cell", n_cell);
            pp.query("max_grid_size", max_grid_size);
            pp.query("max_order", max_order);
            pp.query("tol_rel", tol_rel);
            pp.query("verbose", verbose);
            pp.query("max_fmg_iter", max_fmg_iter);
            if (prob == "fac") {
                pp.query("alpha", alpha);
                pp.query("beta", beta);
                pp.query("contrast", contrast);
                pp.queryarr("lo_bc", lo_bc_s);
                pp.queryarr("hi_bc", hi_bc_s);
            } else if (prob == "abeclap_c") {
                // Tests/LinearSolvers/ABecLaplacian_C, prob_type = 2
                alpha = 1.e-3;
                beta = 1.0;
                lo_bc_s = {"dirichlet", "neumann", "neumann"};
                hi_bc_s = {"neumann", "dirichlet", "neumann"};
            } else if (prob == "fac_abeccoef") {
                // prob = fac with the coefficients of abeclap_c
                alpha = 1.e-3;
                beta = 1.0;
                pp.queryarr("lo_bc", lo_bc_s);
                pp.queryarr("hi_bc", hi_bc_s);
            } else {
                amrex::Abort("unknown prob " + prob);
            }
        }
        AMREX_ALWAYS_ASSERT(n_cell % 32 == 0);
        bool const abeclap_c = prob == "abeclap_c";
        bool const step_coef = abeclap_c || prob == "fac_abeccoef"; // abeclap_c's a and b

        Array<LinOpBCType,AMREX_SPACEDIM> lo_bc{};
        Array<LinOpBCType,AMREX_SPACEDIM> hi_bc{};
        Array<int,AMREX_SPACEDIM> is_periodic{};
        bool has_robin = false;
        for (int d = 0; d < AMREX_SPACEDIM; ++d) {
            lo_bc[d] = parse_bc(lo_bc_s[d]);
            hi_bc[d] = parse_bc(hi_bc_s[d]);
            AMREX_ALWAYS_ASSERT((lo_bc[d] == LinOpBCType::Periodic) == (hi_bc[d] == LinOpBCType::Periodic));
            is_periodic[d] = lo_bc[d] == LinOpBCType::Periodic ? 1 : 0;
            has_robin = has_robin || lo_bc[d] == LinOpBCType::Robin || hi_bc[d] == LinOpBCType::Robin;
        }

        int const nlevs = 3;
        int const n = n_cell;
        Vector<Geometry> geom(nlevs);
        Vector<BoxArray> grids(nlevs);
        Vector<DistributionMapping> dmap(nlevs);
        RealBox const rb({0.,0.,0.}, {1.,1.,1.});
        {
            Box domain(IntVect(0), IntVect(n-1));
            for (int lev = 0; lev < nlevs; ++lev) {
                geom[lev].define(domain, rb, CoordSys::cartesian, is_periodic);
                domain.refine(2);
            }
        }
        if (abeclap_c) {
            // each fine level covers the middle half of the next coarser one
            Box domain(IntVect(0), IntVect(n-1));
            for (int lev = 0; lev < nlevs; ++lev) {
                grids[lev] = BoxArray(domain);
                grids[lev].maxSize(max_grid_size);
                domain.grow(-n/4);
                domain.refine(2);
            }
        } else {
            grids[0] = BoxArray(geom[0].Domain());
            grids[0].maxSize(max_grid_size);
            BoxList bl;
            bl.push_back(amrex::refine(Box(IntVect(n/4, n/4, 0), IntVect(3*n/4-1, n/2+3, n/2-1)), 2));
            bl.push_back(amrex::refine(Box(IntVect(n/4, n/2+4, n/4), IntVect(n/2-1, 3*n/4-1, 3*n/4-1)), 2));
            grids[1] = BoxArray(std::move(bl));
            grids[1].maxSize(max_grid_size);
            grids[2] = BoxArray(amrex::refine(Box(IntVect(n/2+4, n/2+4, 0), IntVect(n-1, n+3, n/2-1)), 2));
            grids[2].maxSize(max_grid_size);
        }
        for (int lev = 0; lev < nlevs; ++lev) {
            dmap[lev].define(grids[lev]);
        }

        LPInfo info;
        info.setMaxCoarseningLevel(30);
        MLABecLaplacian linop(geom, grids, dmap, info);
        linop.setMaxOrder(max_order);
        linop.setDomainBC(lo_bc, hi_bc);
        linop.setScalars(alpha, beta);

        Vector<MultiFab> sol(nlevs);
        Vector<MultiFab> rhs(nlevs);
        Vector<MultiFab> exact(step_coef ? nlevs : 0);
        for (int lev = 0; lev < nlevs; ++lev) {
            sol[lev].define(grids[lev], dmap[lev], 1, 1);
            rhs[lev].define(grids[lev], dmap[lev], 1, 0);
            sol[lev].setVal(0.0);

            auto const dx = geom[lev].CellSizeArray();
            MultiFab acoef(grids[lev], dmap[lev], 1, 0);
            Array<MultiFab,AMREX_SPACEDIM> bcoef;
            for (int d = 0; d < AMREX_SPACEDIM; ++d) {
                bcoef[d].define(amrex::convert(grids[lev], IntVect::TheDimensionVector(d)), dmap[lev], 1, 0);
            }
            // the Dirichlet values, in the ghost cells (zero but for abeclap_c)
            MultiFab bcval(grids[lev], dmap[lev], 1, 1);
            bcval.setVal(0.0);
            if (step_coef) {
                // As ABecLaplacian_C's actual_init_abeclap (initProb_K.H): a = 1;
                // b is a smooth step from 1 to sigma = 10 across the sphere
                // r = 0.25 (width w = 0.05), set at cell centres with one ghost
                // cell and averaged to the faces. For abeclap_c, also f, made
                // from the exact solution, and the Dirichlet values.
                exact[lev].define(grids[lev], dmap[lev], 1, 0);
                MultiFab bcell(grids[lev], dmap[lev], 1, 1);
                auto const& aa = acoef.arrays();
                auto const& ra = rhs[lev].arrays();
                auto const& ea = exact[lev].arrays();
                auto const& bca = bcell.arrays();
                auto const& bva = bcval.arrays();
                Real const bs = beta;
                Real const as = alpha;
                bool const with_exact = abeclap_c;
                ParallelFor(bcell, IntVect(1), [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
                {
                    constexpr Real w = 0.05;
                    constexpr Real sigma = 10.;
                    Real const theta = Real(0.5) * std::log(Real(3.)) / w;
                    constexpr Real pi = std::numbers::pi_v<Real>;
                    constexpr Real tpi = 2. * pi;
                    constexpr Real fpi = 4. * pi;
                    constexpr Real fac = 12. * pi * pi;
                    Real const x = (i + 0.5) * dx[0];
                    Real const y = (j + 0.5) * dx[1];
                    Real const z = (k + 0.5) * dx[2];
                    Real const xc = 0.5;
                    Real const yc = 0.5;
                    Real const zc = 0.5;
                    Real const r = std::sqrt((x-xc)*(x-xc) + (y-yc)*(y-yc) + (z-zc)*(z-zc));
                    Real const bc = (sigma - 1.) / 2. * std::tanh(theta * (r - 0.25)) + (sigma + 1.) / 2.;
                    bca[b](i,j,k) = bc;
                    Box const vbx(aa[b]);
                    if (vbx.contains(i,j,k)) {
                        Real const tmp = std::cosh(theta * (r - 0.25));
                        Real const dbdrfac = bs * (sigma - 1.) / 2. / (tmp * tmp) * theta / r;
                        Real const ex = std::cos(tpi*x) * std::cos(tpi*y) * std::cos(tpi*z)
                            + 0.25 * std::cos(fpi*x) * std::cos(fpi*y) * std::cos(fpi*z);
                        aa[b](i,j,k) = 1.;
                        if (!with_exact) { return; }
                        ea[b](i,j,k) = ex;
                        ra[b](i,j,k) = bc * bs * fac * (std::cos(tpi*x) * std::cos(tpi*y) * std::cos(tpi*z)
                                                       + std::cos(fpi*x) * std::cos(fpi*y) * std::cos(fpi*z))
                            + dbdrfac * ((x-xc) * (tpi * std::sin(tpi*x) * std::cos(tpi*y) * std::cos(tpi*z)
                                                   + pi * std::sin(fpi*x) * std::cos(fpi*y) * std::cos(fpi*z))
                                         + (y-yc) * (tpi * std::cos(tpi*x) * std::sin(tpi*y) * std::cos(tpi*z)
                                                     + pi * std::cos(fpi*x) * std::sin(fpi*y) * std::cos(fpi*z))
                                         + (z-zc) * (tpi * std::cos(tpi*x) * std::cos(tpi*y) * std::sin(tpi*z)
                                                     + pi * std::cos(fpi*x) * std::cos(fpi*y) * std::sin(fpi*z)))
                            + as * ex;
                    } else if (with_exact) {
                        // the Dirichlet value: the exact solution on the domain face
                        Real const xb = amrex::Clamp(x, Real(0.), Real(1.));
                        Real const yb = amrex::Clamp(y, Real(0.), Real(1.));
                        Real const zb = amrex::Clamp(z, Real(0.), Real(1.));
                        bva[b](i,j,k) = std::cos(tpi*xb) * std::cos(tpi*yb) * std::cos(tpi*zb)
                            + 0.25 * std::cos(fpi*xb) * std::cos(fpi*yb) * std::cos(fpi*zb);
                    }
                });
                amrex::average_cellcenter_to_face(GetArrOfPtrs(bcoef), bcell, geom[lev]);
            }
            if (!abeclap_c) {
                // prob = fac's f, and its a unless step_coef
                auto const& aa = acoef.arrays();
                auto const& ra = rhs[lev].arrays();
                bool const fac_a = !step_coef;
                ParallelFor(acoef, [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
                {
                    Real const x = (i+0.5)*dx[0];
                    Real const y = (j+0.5)*dx[1];
                    Real const z = (k+0.5)*dx[2];
                    if (fac_a) {
                        aa[b](i,j,k) = 1.0 + 0.5*std::sin(6.0*x + 2.0*y) * std::cos(4.0*z);
                    }
                    ra[b](i,j,k) = std::exp(-40.0*((x-0.6)*(x-0.6) + (y-0.55)*(y-0.55) + (z-0.2)*(z-0.2)))
                        - 0.5*std::exp(-60.0*((x-0.3)*(x-0.3) + (y-0.4)*(y-0.4) + (z-0.7)*(z-0.7)));
                });
            }
            if (!step_coef) {
                for (int d = 0; d < AMREX_SPACEDIM; ++d) {
                    auto const& ba = bcoef[d].arrays();
                    IntVect const nodal = IntVect::TheDimensionVector(d);
                    ParallelFor(bcoef[d], [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
                    {
                        Real const x = (i + 0.5*(1-nodal[0]))*dx[0];
                        Real const y = (j + 0.5*(1-nodal[1]))*dx[1];
                        Real const z = (k + 0.5*(1-nodal[2]))*dx[2];
                        ba[b](i,j,k) = std::exp(contrast * std::sin(5.0*x) * std::cos(3.0*y + 1.0) * std::sin(4.0*z + 0.5));
                    });
                }
            }
            linop.setACoeffs(lev, acoef);
            linop.setBCoeffs(lev, amrex::GetArrOfConstPtrs(bcoef));
            if (has_robin) {
                // a phi + b dphi/dn = f with f = 0
                MultiFab robin_a(grids[lev], dmap[lev], 1, 1);
                MultiFab robin_b(grids[lev], dmap[lev], 1, 1);
                MultiFab robin_f(grids[lev], dmap[lev], 1, 1);
                robin_a.setVal(1.0);
                robin_b.setVal(0.1);
                robin_f.setVal(0.0);
                linop.setLevelBC(lev, &bcval, &robin_a, &robin_b, &robin_f);
            } else {
                linop.setLevelBC(lev, &bcval); // copies the boundary values
            }
        }
        if (!abeclap_c) {
            for (int lev = nlevs-1; lev > 0; --lev) {
                amrex::average_down(rhs[lev], rhs[lev-1], 0, 1, IntVect(2));
            }
        }

        auto timer_sync = [] () { Gpu::streamSynchronize(); ParallelDescriptor::Barrier(); return amrex::second(); };
        auto zero_sol = [&] () { for (auto& s : sol) { s.setVal(0.0); } };
        Vector<MultiFab> lsol(nlevs);
        for (int lev = 0; lev < nlevs; ++lev) { lsol[lev].define(grids[lev], dmap[lev], 1, 0); }

        Long ncells = 0;
        for (int lev = 0; lev < nlevs; ++lev) { ncells += grids[lev].numPts(); }
        amrex::Print() << "BENCH problem " << prob << ", hierarchy: n_cell " << n_cell << ", max_grid_size " << max_grid_size
                       << ", cells per level";
        for (int lev = 0; lev < nlevs; ++lev) { amrex::Print() << " " << grids[lev].numPts() << " (" << grids[lev].size() << " boxes)"; }
        amrex::Print() << ", total " << ncells << ", ranks " << ParallelDescriptor::NProcs() << ", tol_rel " << tol_rel << "\n";

        MLMG mlmg(linop);
        mlmg.setVerbose(0);
        mlmg.setMaxIter(200);
        mlmg.setMaxFmgIter(max_fmg_iter);
        GMRESMLMG gmres(mlmg);
        gmres.setVerbose(0);
        gmres.setMaxIters(200);

        // max |rhs - L sol| / max |rhs| over the uncovered cells
        auto true_res = [&] () {
            mlmg.apply(GetVecOfPtrs(lsol), GetVecOfPtrs(sol));
            auto const [rmax, dmax] = uncovered_max(rhs, lsol, grids);
            return dmax / rmax;
        };

        auto stats = [] (std::vector<double>& t) {
            std::sort(t.begin(), t.end());
            double mean = 0;
            for (auto x : t) { mean += x; }
            mean /= static_cast<double>(t.size());
            std::ostringstream os;
            os << "time min " << t.front() << " s, median " << t[t.size()/2] << " s, mean " << mean << " s";
            return os.str();
        };
        // max |sol - exact| over the uncovered cells (prob = abeclap_c)
        auto error = [&] () {
            if (!abeclap_c) { return std::string(); }
            auto const [emax, dmax] = uncovered_max(exact, sol, grids);
            amrex::ignore_unused(emax);
            std::ostringstream os;
            os << ", max error " << dmax;
            return os.str();
        };
        auto report = [&] (std::string const& name, std::vector<double>& t, int iters, Real res) {
            amrex::Print() << "BENCH " << name << ": iters " << iters << ", true res " << res << error() << ", " << stats(t) << "\n";
        };
        auto report_time = [&] (std::string const& name, std::vector<double>& t) {
            amrex::Print() << "BENCH " << name << ": " << stats(t) << "\n";
        };

        // 1. MLMG alone (V-cycles, after max_fmg_iter F-cycles)
        {
            zero_sol();
            mlmg.solve(GetVecOfPtrs(sol), GetVecOfConstPtrs(rhs), tol_rel, 0.0); // warm-up
            std::vector<double> t;
            for (int r = 0; r < nrep; ++r) {
                zero_sol();
                double const t0 = timer_sync();
                mlmg.solve(GetVecOfPtrs(sol), GetVecOfConstPtrs(rhs), tol_rel, 0.0);
                t.push_back(timer_sync() - t0);
            }
            report("MLMG solve", t, mlmg.getNumIters(), true_res());
        }

        // 2. GMRES + MLMG preconditioner
        {
            gmres.resetPreconditioner();
            zero_sol();
            gmres.solve(GetVecOfPtrs(sol), GetVecOfConstPtrs(rhs), tol_rel, 0.0); // warm-up
            std::vector<double> t;
            for (int r = 0; r < nrep; ++r) {
                zero_sol();
                double const t0 = timer_sync();
                gmres.solve(GetVecOfPtrs(sol), GetVecOfConstPtrs(rhs), tol_rel, 0.0);
                t.push_back(timer_sync() - t0);
            }
            report("GMRES+MLMG solve", t, gmres.getNumIters(), true_res());

            // one preconditioner application (the operator is prepared by the solves)
            auto x = gmres.makeVecLHS();
            auto b = gmres.makeVecRHS();
            for (int lev = 0; lev < nlevs; ++lev) { MultiFab::Copy(b[lev], rhs[lev], 0, 0, 1, 0); }
            gmres.precond(x, b);
            std::vector<double> ta;
            for (int r = 0; r < napply; ++r) {
                double const t0 = timer_sync();
                gmres.precond(x, b);
                ta.push_back(timer_sync() - t0);
            }
            report_time("MLMG precond apply", ta);
        }

        // 3. GMRES + MLFAC preconditioner
        {
            double const tc0 = timer_sync();
            MLFAC fac(linop, MLFACInfo{}.setVerbose(verbose));
            double const tc = timer_sync() - tc0;
            gmres.setPreconditioner(fac);
            zero_sol();
            gmres.solve(GetVecOfPtrs(sol), GetVecOfConstPtrs(rhs), tol_rel, 0.0); // warm-up
            std::vector<double> t;
            for (int r = 0; r < nrep; ++r) {
                zero_sol();
                double const t0 = timer_sync();
                gmres.solve(GetVecOfPtrs(sol), GetVecOfConstPtrs(rhs), tol_rel, 0.0);
                t.push_back(timer_sync() - t0);
            }
            report("GMRES+MLFAC solve", t, gmres.getNumIters(), true_res());

            std::vector<double> tu;
            for (int r = 0; r < napply; ++r) {
                double const t0 = timer_sync();
                fac.update();
                tu.push_back(timer_sync() - t0);
            }
            report_time("MLFAC update", tu);

            Vector<MultiFab> x(nlevs);
            for (int lev = 0; lev < nlevs; ++lev) { x[lev].define(grids[lev], dmap[lev], 1, 1); }
            fac.apply(GetVecOfPtrs(x), GetVecOfConstPtrs(rhs));
            std::vector<double> ta;
            for (int r = 0; r < napply; ++r) {
                double const t0 = timer_sync();
                fac.apply(GetVecOfPtrs(x), GetVecOfConstPtrs(rhs));
                ta.push_back(timer_sync() - t0);
            }
            report_time("MLFAC precond apply", ta);
            amrex::Print() << "BENCH MLFAC construction: " << tc << " s\n";
        }
    }
    amrex::Finalize();
}
