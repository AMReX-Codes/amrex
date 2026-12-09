// Coarse/fine limiter of MLCellLinOp (setCFLimiter): one implicit diffusion
// step on two AMR levels,
//
//   (I - dt div grad) phi = phi0,
//
// with the fine level a box in the middle of the domain and Neumann domain
// boundaries.  phi0 is non-negative, so the exact solution is too.
//
// - steep = 1: phi0 is 1 in a ball and falls off by a factor of about 20 per
//   fine cell outside it, the edge 2.5 fine cells inside the coarse/fine face.
//   With maxorder 4 (ratio 2), the coarse/fine ghost value extrapolated
//   through that profile lies far below the coarse value, the face flux
//   drains the nearly empty coarse cells and the solution goes negative.
//   With the limiter the ghost value stays between the coarse value and the
//   first fine value, and the solution stays non-negative.
// - steep = 0: phi0 is a wide Gaussian, the limiter is inactive and the
//   solution is the same as without it.
//
// The operator only holds the limiter weights; each solve is linear.  The
// iteration that makes the bound hold for the solution is done here, as an
// application would do it: solve, tighten the weights from the solution
// (tightenCFLimiter, they only decrease), and solve again from the current
// solution until no weight decreases, at most max_outer_iters times.
//
// Both solves (without and with the limiter) are done; the test fails if the
// limited solution is negative (steep = 1) or differs from the unlimited one
// (steep = 0), or if the weights still decrease after max_outer_iters passes.
// The residual of the limited solution with the final weights (MLMG::apply)
// is printed as well.  use_gmres = 1 does the same with GMRESMLMG as the
// linear solver.  new_mlmg = 1 uses a new MLMG object for each solve, as many
// applications do; the operator keeps its weights.

#include <AMReX.H>
#include <AMReX_MLABecLaplacian.H>
#include <AMReX_MLMG.H>
#include <AMReX_GMRES_MLMG.H>
#include <AMReX_MultiFab.H>
#include <AMReX_MultiFabUtil.H>
#include <AMReX_ParmParse.H>

#include <cmath>

using namespace amrex;

namespace {

struct Params {
    int n_cell = 32;
    int max_grid_size = 16;
    int ref_ratio = 2;
    int maxorder = 4;
    int steep = 1;
    int max_outer_iters = 10;
    int verbose = 1;
    int use_gmres = 0;
    int new_mlmg = 0;
    Real dt_factor = Real(1.0);  // dt = dt_factor * dx_fine^2
};

Vector<MultiFab>
solve (Params const& p, Vector<Geometry> const& geom, Vector<BoxArray> const& grids,
       Vector<DistributionMapping> const& dmap, Vector<MultiFab> const& phi0,
       bool limit, Real& resnorm, bool& converged)
{
    const int nlevs = static_cast<int>(geom.size());
    const Real dxf = geom[nlevs-1].CellSize(0);
    const Real dt = p.dt_factor * dxf * dxf;

    LPInfo info;
    MLABecLaplacian op(geom, grids, dmap, info);
    op.setMaxOrder(p.maxorder);
    op.setDomainBC({AMREX_D_DECL(LinOpBCType::Neumann, LinOpBCType::Neumann, LinOpBCType::Neumann)},
                   {AMREX_D_DECL(LinOpBCType::Neumann, LinOpBCType::Neumann, LinOpBCType::Neumann)});
    op.setScalars(Real(1.0), dt);
    op.setCFLimiter(limit);

    Vector<MultiFab> phi(nlevs), rhs(nlevs);
    for (int lev = 0; lev < nlevs; ++lev) {
        phi[lev].define(grids[lev], dmap[lev], 1, 1);
        rhs[lev].define(grids[lev], dmap[lev], 1, 0);
        MultiFab::Copy(rhs[lev], phi0[lev], 0, 0, 1, 0);
        phi[lev].setVal(Real(0.0));
        op.setLevelBC(lev, &phi[lev]);
        MultiFab acoef(grids[lev], dmap[lev], 1, 0);
        acoef.setVal(Real(1.0));
        op.setACoeffs(lev, acoef);
        Array<MultiFab,AMREX_SPACEDIM> bcoef;
        for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
            bcoef[idim].define(amrex::convert(grids[lev], IntVect::TheDimensionVector(idim)),
                               dmap[lev], 1, 0);
            bcoef[idim].setVal(Real(1.0));
        }
        op.setBCoeffs(lev, GetArrOfConstPtrs(bcoef));
    }

    MLMG mlmg(op);
    mlmg.setVerbose(p.verbose);
    const Real tol_rel = std::is_same_v<Real,double> ? Real(1.e-11) : Real(1.e-5);
    GMRESMLMG gmsolver(mlmg);
    gmsolver.setVerbose(p.verbose);
    auto linear_solve = [&] () {
        if (p.use_gmres != 0) {
            gmsolver.solve(GetVecOfPtrs(phi), GetVecOfConstPtrs(rhs), tol_rel, Real(0.0));
        } else if (p.new_mlmg != 0) {
            MLMG mg(op);
            mg.setVerbose(p.verbose);
            mg.solve(GetVecOfPtrs(phi), GetVecOfConstPtrs(rhs), tol_rel, Real(0.0));
        } else {
            mlmg.solve(GetVecOfPtrs(phi), GetVecOfConstPtrs(rhs), tol_rel, Real(0.0));
        }
    };

    // The weights are 1 here: the first solve is the unlimited one.
    linear_solve();

    converged = true;
    if (limit) {
        // Outer passes: tighten the weights from the solution and solve
        // again, until the weights bound the ghost values of the solution.
        converged = false;
        for (int it = 1; it <= p.max_outer_iters + 1; ++it) {
            const Long ndec = op.tightenCFLimiter(GetVecOfConstPtrs(phi));
            amrex::Print() << "CFLimiter pass " << it << ": weights decreased at "
                           << ndec << " ghost values\n";
            if (ndec == 0) { converged = true; break; }
            if (it > p.max_outer_iters) { break; }
            linear_solve();
        }
    }

    // Residual with the weights the operator holds
    Vector<MultiFab> lap(nlevs);
    for (int lev = 0; lev < nlevs; ++lev) {
        lap[lev].define(grids[lev], dmap[lev], 1, 0);
    }
    mlmg.apply(GetVecOfPtrs(lap), GetVecOfPtrs(phi));
    resnorm = Real(0.0);
    for (int lev = 0; lev < nlevs; ++lev) {
        MultiFab::Subtract(lap[lev], rhs[lev], 0, 0, 1, 0);
        resnorm = std::max(resnorm, lap[lev].norminf());
    }
    return phi;
}

}

int main (int argc, char* argv[])
{
    amrex::Initialize(argc, argv);
    int status = 0;
    {
        Params p;
        {
            ParmParse pp;
            pp.query("n_cell", p.n_cell);
            pp.query("max_grid_size", p.max_grid_size);
            pp.query("ref_ratio", p.ref_ratio);
            pp.query("maxorder", p.maxorder);
            pp.query("steep", p.steep);
            pp.query("max_outer_iters", p.max_outer_iters);
            pp.query("verbose", p.verbose);
            pp.query("dt_factor", p.dt_factor);
            pp.query("use_gmres", p.use_gmres);
            pp.query("new_mlmg", p.new_mlmg);
        }

        const int nlevs = 2;
        Vector<Geometry> geom(nlevs);
        Vector<BoxArray> grids(nlevs);
        Vector<DistributionMapping> dmap(nlevs);
        RealBox rb({AMREX_D_DECL(Real(0.),Real(0.),Real(0.))},
                   {AMREX_D_DECL(Real(1.),Real(1.),Real(1.))});
        Box domain(IntVect(0), IntVect(p.n_cell-1));
        geom[0].define(domain, rb, CoordSys::cartesian, {AMREX_D_DECL(0,0,0)});
        geom[1].define(amrex::refine(domain, p.ref_ratio), rb, CoordSys::cartesian,
                       {AMREX_D_DECL(0,0,0)});
        grids[0] = BoxArray(domain);
        grids[0].maxSize(p.max_grid_size);
        // Fine level: the middle half of the domain
        Box fbox(IntVect(p.n_cell/4), IntVect(3*p.n_cell/4-1));
        grids[1] = BoxArray(amrex::refine(fbox, p.ref_ratio));
        grids[1].maxSize(p.max_grid_size);
        for (int lev = 0; lev < nlevs; ++lev) { dmap[lev].define(grids[lev]); }

        // Initial data
        const Real dxf = geom[1].CellSize(0);
        const Real R = Real(0.25) - Real(2.5)*dxf; // kernel edge 2.5 fine cells inside
        const Real w = dxf / Real(3.0);           // factor e^3 per fine cell
        const bool steep = (p.steep != 0);
        Vector<MultiFab> phi0(nlevs);
        for (int lev = 0; lev < nlevs; ++lev) {
            phi0[lev].define(grids[lev], dmap[lev], 1, 0);
            const auto dx = geom[lev].CellSizeArray();
            for (MFIter mfi(phi0[lev]); mfi.isValid(); ++mfi) {
                auto const& a = phi0[lev].array(mfi);
                ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k)
                {
                    IntVect iv(AMREX_D_DECL(i,j,k));
                    Real r2 = Real(0.0);
                    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
                        const Real x = (static_cast<Real>(iv[d]) + Real(0.5))*dx[d] - Real(0.5);
                        r2 += x*x;
                    }
                    const Real r = std::sqrt(r2);
                    a(i,j,k) = steep ? ((r <= R) ? Real(1.0) : std::exp(-(r-R)/w))
                                     : std::exp(-r2/Real(0.02));
                });
            }
        }
        // Coarse data under the fine level: the average of the fine data
        amrex::average_down(phi0[1], phi0[0], 0, 1, p.ref_ratio);

        Real res_off = 0, res_on = 0;
        bool conv_off = true, conv_on = true;
        auto phi_off = solve(p, geom, grids, dmap, phi0, false, res_off, conv_off);
        auto phi_on  = solve(p, geom, grids, dmap, phi0, true,  res_on,  conv_on);

        Real min_off = std::numeric_limits<Real>::max();
        Real min_on  = std::numeric_limits<Real>::max();
        Real maxdiff = Real(0.0);
        for (int lev = 0; lev < nlevs; ++lev) {
            min_off = std::min(min_off, phi_off[lev].min(0));
            min_on  = std::min(min_on,  phi_on [lev].min(0));
            MultiFab diff(grids[lev], dmap[lev], 1, 0);
            MultiFab::Copy(diff, phi_on[lev], 0, 0, 1, 0);
            MultiFab::Subtract(diff, phi_off[lev], 0, 0, 1, 0);
            maxdiff = std::max(maxdiff, diff.norminf());
        }

        amrex::Print() << "\nCFLimiter test: " << (steep ? "steep" : "smooth")
                       << " phi0, ref_ratio " << p.ref_ratio << ", maxorder " << p.maxorder << "\n"
                       << "  min(phi) without limiter: " << min_off << "\n"
                       << "  min(phi) with limiter:    " << min_on << "\n"
                       << "  max |phi_limited - phi_unlimited|: " << maxdiff << "\n"
                       << "  residual of the limited solution, final weights: "
                       << res_on << "\n";

        const Real tol = std::is_same_v<Real,double> ? Real(1.e-12) : Real(1.e-6);
        if (!conv_on) {
            amrex::Print() << "FAILED: the limiter weights still decrease after "
                           << p.max_outer_iters << " passes\n";
            status = 1;
        }
        if (steep && min_on < -tol) {
            amrex::Print() << "FAILED: the limited solution is negative\n";
            status = 1;
        }
        if (!steep && maxdiff > tol) {
            amrex::Print() << "FAILED: the limiter changed the smooth solution\n";
            status = 1;
        }
        if (status == 0) { amrex::Print() << "PASSED\n"; }
    }
    amrex::Finalize();
    return status;
}
