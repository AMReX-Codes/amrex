// Tests MLFAC, the FAC preconditioner for a multi-level MLABecLaplacian, on a
// three-level hierarchy with variable coefficients:
//
//  1. MLFAC::applyOperator equals MLMG::apply (the composite operator that
//     GMRESMLMG solves) on the uncovered cells of random fields;
//  2. GMRESMLMG preconditioned by MLFAC converges, and its solution has a
//     small true residual. The iteration count is compared with GMRESMLMG
//     preconditioned by MLMG.
//
// Level 1 is an L-shaped union of two boxes touching the low z domain face;
// level 2 lies inside level 1 and touches the same face, so the low z face
// must not be periodic.

#include <AMReX.H>
#include <AMReX_GMRES_MLMG.H>
#include <AMReX_MLABecLaplacian.H>
#include <AMReX_MLFAC.H>
#include <AMReX_MLMG.H>
#include <AMReX_MultiFab.H>
#include <AMReX_MultiFabUtil.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>

#include <limits>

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
    int status = 0;
    {
        int n_cell = 32;
        int max_grid_size = 16;
        Real alpha = 1.0;
        Real beta = 1.0;
        Real contrast = 2.0; // b varies as exp(contrast * smooth field in [-1, 1])
        int max_order = 3;
        Real tol_rel = 1.e-10;
        int max_iters = 60; // GMRES iterations allowed with MLFAC
        Real tol_operator = 1.e-10;
        // The fine levels touch the low z face, so z must not be periodic
        // (they would need finer levels across the periodic boundary).
        std::vector<std::string> lo_bc_s{"dirichlet", "periodic", "neumann"};
        std::vector<std::string> hi_bc_s{"dirichlet", "periodic", "dirichlet"};
        int verbose = 1;
        {
            ParmParse pp;
            pp.query("n_cell", n_cell);
            pp.query("max_grid_size", max_grid_size);
            pp.query("alpha", alpha);
            pp.query("beta", beta);
            pp.query("contrast", contrast);
            pp.query("max_order", max_order);
            pp.query("tol_rel", tol_rel);
            pp.query("max_iters", max_iters);
            pp.query("tol_operator", tol_operator);
            pp.queryarr("lo_bc", lo_bc_s);
            pp.queryarr("hi_bc", hi_bc_s);
            pp.query("verbose", verbose);
        }
        AMREX_ALWAYS_ASSERT(n_cell % 32 == 0);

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
        Box domain(IntVect(0), IntVect(n-1));
        for (int lev = 0; lev < nlevs; ++lev) {
            geom[lev].define(domain, rb, CoordSys::cartesian, is_periodic);
            domain.refine(2);
        }
        grids[0] = BoxArray(geom[0].Domain());
        grids[0].maxSize(max_grid_size);
        {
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
            auto const& aa = acoef.arrays();
            auto const& ra = rhs[lev].arrays();
            ParallelFor(acoef, [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
            {
                Real const x = (i+0.5)*dx[0];
                Real const y = (j+0.5)*dx[1];
                Real const z = (k+0.5)*dx[2];
                aa[b](i,j,k) = 1.0 + 0.5*std::sin(6.0*x + 2.0*y) * std::cos(4.0*z);
                ra[b](i,j,k) = std::exp(-40.0*((x-0.6)*(x-0.6) + (y-0.55)*(y-0.55) + (z-0.2)*(z-0.2)))
                    - 0.5*std::exp(-60.0*((x-0.3)*(x-0.3) + (y-0.4)*(y-0.4) + (z-0.7)*(z-0.7)));
            });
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
                linop.setLevelBC(lev, &sol[lev], &robin_a, &robin_b, &robin_f);
            } else {
                linop.setLevelBC(lev, &sol[lev]);
            }
        }
        for (int lev = nlevs-1; lev > 0; --lev) {
            amrex::average_down(rhs[lev], rhs[lev-1], 0, 1, IntVect(2));
        }

        MLMG mlmg(linop);
        mlmg.setVerbose(0);
        GMRESMLMG gmres(mlmg);
        gmres.setVerbose(verbose > 1 ? verbose : 0);
        gmres.setMaxIters(200);

        // 1. the operator
        Vector<MultiFab> x(nlevs);
        Vector<MultiFab> y_mlmg(nlevs);
        Vector<MultiFab> y_fac(nlevs);
        for (int lev = 0; lev < nlevs; ++lev) {
            x[lev].define(grids[lev], dmap[lev], 1, 1);
            x[lev].setVal(0.0);
            FillRandom(x[lev], 0, 1);
            y_mlmg[lev].define(grids[lev], dmap[lev], 1, 0);
            y_fac[lev].define(grids[lev], dmap[lev], 1, 0);
        }
        mlmg.apply(GetVecOfPtrs(y_mlmg), GetVecOfPtrs(x)); // prepares the operator

        MLFAC fac(linop, MLFACInfo{}.setVerbose(verbose));
        fac.update();
        fac.applyOperator(GetVecOfPtrs(y_fac), GetVecOfConstPtrs(x));
        auto const [ymax, dmax] = uncovered_max(y_mlmg, y_fac, grids);
        Real const op_err = dmax / ymax;
        amrex::Print() << "MLFAC operator: max |MLMG apply| = " << ymax << ", max |MLMG apply - MLFAC operator| = " << dmax
                       << " (relative " << op_err << ")\n";
        if (!(op_err < tol_operator)) {
            amrex::Print() << "FAILED: the MLFAC operator differs from MLMG's\n";
            status = 1;
        }

        // 2. GMRES preconditioned by MLFAC, then by MLMG
        gmres.setPreconditioner(fac);
        gmres.solve(GetVecOfPtrs(sol), GetVecOfConstPtrs(rhs), tol_rel, 0.0);
        int const iters_fac = gmres.getNumIters();

        Vector<MultiFab> lsol(nlevs);
        for (int lev = 0; lev < nlevs; ++lev) {
            lsol[lev].define(grids[lev], dmap[lev], 1, 0);
        }
        mlmg.apply(GetVecOfPtrs(lsol), GetVecOfPtrs(sol));
        auto const [rmax, resmax] = uncovered_max(rhs, lsol, grids);
        Real const res_err = resmax / rmax;
        amrex::Print() << "GMRES + MLFAC: " << iters_fac << " iterations, max |rhs - L sol| / max |rhs| = " << res_err << "\n";
        if (iters_fac > max_iters || !(res_err < 1.e3 * tol_rel)) {
            amrex::Print() << "FAILED: GMRES + MLFAC did not converge as expected\n";
            status = 1;
        }

        gmres.resetPreconditioner();
        for (int lev = 0; lev < nlevs; ++lev) {
            sol[lev].setVal(0.0);
        }
        gmres.solve(GetVecOfPtrs(sol), GetVecOfConstPtrs(rhs), tol_rel, 0.0);
        amrex::Print() << "GMRES + MLMG:  " << gmres.getNumIters() << " iterations\n";
    }
    amrex::Finalize();
    return status;
}
