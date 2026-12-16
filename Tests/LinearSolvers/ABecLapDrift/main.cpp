// MLABecLapDrift, MLABecLaplacian with the upwind drift term of setDriftCoeffs:
//
//   a_scalar a phi - b_scalar div(b grad phi) - c_scalar div(c phi) = rhs
//
// with Dirichlet and Neumann domain boundaries and face velocities that
// change sign and leave through the Neumann face. c is upwinded, which is
// stable for c_scalar of the sign opposite to b_scalar's (transport by c),
// with the boundary value outside Dirichlet faces and the coarse value
// outside coarse/fine faces.
//
// - One level (max_level = 0): MLMG::apply of a known phi and MLMG::getFluxes
//   are compared with the operator and the fluxes written out here, and the
//   solve with the right-hand side of MLMG::apply must give phi back.
// - Two levels (max_level = 1): the composite solve with the right-hand side
//   of MLMG::apply must give phi back (consistency of the smoother with the
//   operator). This cannot see an error in the coarse/fine fluxes, which
//   MLMG::apply and the solve share; conservation = 1 checks those.
// - Then a in A is doubled, which updates the operator but not the drift, and
//   the solve with the new right-hand side of MLMG::apply must give phi back.
// - conservation = 1 (with max_level = 1): A = 0, Neumann walls and no drift
//   through them, so no flux leaves the domain and the composite MLMG::apply
//   (with the reflux at the coarse/fine boundary) must sum to zero.
// - walls = 1: Neumann walls but the low x face, and no drift through them.
// - ref_ratio, maxorder and bc_loc (Dirichlet faces moved out by bc_loc
//   cells) with a large -c_scalar check that strong drift into the fine level
//   or through a Dirichlet face stays stable; use_gmres = 1 solves with
//   GMRESMLMG. The written-out checks need max_level = 0, maxorder = 3 and
//   bc_loc = 0.
// - redefine = 1 first defines and uses the operator with x periodic, then
//   defines it again through MLABecLaplacian::define, which keeps the drift
//   coefficients, with the real boundaries (skipped with assertions on, where
//   a second define of MLCellLinOp aborts).

#include <AMReX.H>
#include <AMReX_MLABecLapDrift.H>
#include <AMReX_MLMG.H>
#include <AMReX_GMRES_MLMG.H>

#include <limits>
#include <type_traits>
#include <AMReX_MultiFab.H>
#include <AMReX_MultiFabUtil.H>
#include <AMReX_ParmParse.H>

#include <cmath>

using namespace amrex;

static_assert(AMREX_SPACEDIM > 1, "ABecLapDrift is a 2D and 3D test");

namespace {

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Real exact_phi (RealVect const& x)
{
    return std::sin(Real(2.0)*x[0] + Real(0.5)) * std::cos(Real(1.5)*x[1])
#if (AMREX_SPACEDIM == 3)
        * (Real(1.0) + Real(0.3)*x[2]*x[2])
#endif
        + Real(0.2);
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Real velocity (int idim, RealVect const& x, bool walls)
{
    constexpr Real pi = Math::pi<Real>();
    if (walls) {
        // No normal velocity on the domain boundary
        if (idim == 0) { return std::sin(pi*x[0]) * (std::cos(Real(2.0)*pi*x[1]) + Real(0.3)); }
        if (idim == 1) { return std::sin(pi*x[1]) * (std::sin(Real(2.0)*pi*x[0]) - Real(0.5)); }
        return std::sin(pi*x[2]) * (Real(0.5) - x[0]);
    }
    if (idim == 0) { return std::cos(Real(2.0)*pi*x[1]) + Real(0.3); }
    // Out through the low y (Neumann) face, where it must not enter
    if (idim == 1) { return std::sin(Real(2.0)*pi*x[0]) - Real(1.2)*(Real(1.0) - x[1]); }
    return Real(0.5) - x[0];
}

// Ghost cell across a Dirichlet face (quadratic through the face value and
// the two cells inside; MLMG's max_order 3)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Real dirichlet_ghost (Real bc, Real v0, Real v1)
{
    return Real(8.0/3.0)*bc - Real(2.0)*v0 + Real(1.0/3.0)*v1;
}

}

int main (int argc, char* argv[])
{
    amrex::Initialize(argc, argv);
    {
        int n_cell = 32;
        int max_grid_size = 16;
        int max_level = 0;
        int conservation = 0;
        int walls = 0;
        int ref_ratio = 2;
        int use_gmres = 0;
        Real bc_loc = 0.0; // Dirichlet faces moved out by bc_loc cells
        int maxorder = 3;
        int redefine = 0;
        Real const bscalar = 1.0;
        Real cscalar = -20.0;
        int use_gauss_seidel = 1;
        // Apply differs from the operator written out by round-off only (of
        // terms O(1/dx^2) larger than the result); the solve by its tolerance
        Real const apply_tol = Real(1000.)*std::numeric_limits<Real>::epsilon();
        Real tol = std::is_same_v<Real,double> ? Real(1.e-11) : Real(1.e-5);
        Real max_error = std::is_same_v<Real,double> ? Real(1.e-8) : Real(5.e-3);
        int verbose = 1;
        {
            ParmParse pp;
            pp.query("n_cell", n_cell);
            pp.query("max_grid_size", max_grid_size);
            pp.query("max_level", max_level);
            pp.query("cscalar", cscalar);
            pp.query("use_gauss_seidel", use_gauss_seidel);
            pp.query("tol", tol);
            pp.query("max_error", max_error);
            pp.query("verbose", verbose);
            pp.query("conservation", conservation);
            pp.query("walls", walls);
            pp.query("ref_ratio", ref_ratio);
            pp.query("use_gmres", use_gmres);
            pp.query("bc_loc", bc_loc);
            pp.query("maxorder", maxorder);
            pp.query("redefine", redefine);
        }
        AMREX_ALWAYS_ASSERT(max_level == 0 || max_level == 1);
        AMREX_ALWAYS_ASSERT(!conservation || max_level == 1);
        Real const ascalar = conservation ? 0.0 : 1.0;
        int const nlevels = max_level + 1;

        // Neumann at the low y face, Dirichlet elsewhere
        Array<LinOpBCType,AMREX_SPACEDIM> lobc{AMREX_D_DECL(LinOpBCType::Dirichlet,
                                                            LinOpBCType::Neumann,
                                                            LinOpBCType::Dirichlet)};
        Array<LinOpBCType,AMREX_SPACEDIM> hibc{AMREX_D_DECL(LinOpBCType::Dirichlet,
                                                            LinOpBCType::Dirichlet,
                                                            LinOpBCType::Dirichlet)};
        bool const wall_drift = conservation || walls;
        if (wall_drift) {
            lobc.fill(LinOpBCType::Neumann);
            hibc.fill(LinOpBCType::Neumann);
            if (!conservation) { lobc[0] = LinOpBCType::Dirichlet; }
        }

        RealBox const rb(AMREX_D_DECL(0.,0.,0.), AMREX_D_DECL(1.,1.,1.));
        Vector<Geometry> geom(nlevels);
        Vector<BoxArray> grids(nlevels);
        Vector<DistributionMapping> dmap(nlevels);
        Box domain(IntVect(0), IntVect(n_cell-1));
        for (int lev = 0; lev < nlevels; ++lev) {
            geom[lev].define(domain, rb, CoordSys::cartesian, {AMREX_D_DECL(0,0,0)});
            // On level 1, a fine patch touching the low x (Dirichlet) and low y
            // (Neumann) boundaries, with coarse/fine faces inside
            grids[lev].define(Box(IntVect(0), IntVect(n_cell-1)));
            grids[lev].maxSize(max_grid_size);
            dmap[lev].define(grids[lev]);
            domain.refine(ref_ratio);
        }

        // phi_exact also gives the boundary values, in its ghost cells
        Vector<MultiFab> acoef(nlevels), phi_exact(nlevels), rhs(nlevels), sol(nlevels);
        Vector<Array<MultiFab,AMREX_SPACEDIM>> bcoef(nlevels), ccoef(nlevels);
        for (int lev = 0; lev < nlevels; ++lev) {
            auto const& ba = grids[lev];
            auto const& dm = dmap[lev];
            acoef[lev].define(ba, dm, 1, 0);
            phi_exact[lev].define(ba, dm, 1, 1);
            rhs[lev].define(ba, dm, 1, 0);
            sol[lev].define(ba, dm, 1, 1);
            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                BoxArray const fba = amrex::convert(ba, IntVect::TheDimensionVector(idim));
                bcoef[lev][idim].define(fba, dm, 1, 0);
                ccoef[lev][idim].define(fba, dm, 1, 0);
            }
            auto const problo = geom[lev].ProbLoArray();
            auto const probhi = geom[lev].ProbHiArray();
            auto const dx = geom[lev].CellSizeArray();
            for (MFIter mfi(phi_exact[lev]); mfi.isValid(); ++mfi) {
                auto const& pe = phi_exact[lev].array(mfi);
                auto const& a = acoef[lev].array(mfi);
                ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k)
                {
                    IntVect const iv(AMREX_D_DECL(i,j,k));
                    RealVect x;
                    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
                        // the ghost cells outside the domain get the face values
                        x[d] = amrex::Clamp(problo[d] + (Real(iv[d])+Real(0.5))*dx[d],
                                            problo[d], probhi[d]);
                    }
                    pe(i,j,k) = exact_phi(x);
                    if (a.contains(i,j,k)) { a(i,j,k) = Real(1.0) + x[0]; }
                });
                for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                    auto const& b = bcoef[lev][idim].array(mfi);
                    auto const& c = ccoef[lev][idim].array(mfi);
                    ParallelFor(amrex::surroundingNodes(mfi.validbox(), idim),
                    [=] AMREX_GPU_DEVICE (int i, int j, int k)
                    {
                        IntVect const iv(AMREX_D_DECL(i,j,k));
                        RealVect x;
                        for (int d = 0; d < AMREX_SPACEDIM; ++d) {
                            x[d] = problo[d] + (Real(iv[d]) + (d == idim ? Real(0.) : Real(0.5)))*dx[d];
                        }
                        b(i,j,k) = Real(1.0) + Real(0.5)*x[idim]*x[idim];
                        c(i,j,k) = velocity(idim, x, wall_drift);
                    });
                }
            }
        }

        LPInfo info;
        MLABecLapDrift mlabec;
#if defined(AMREX_DEBUG) || defined(AMREX_USE_ASSERTION)
        if (redefine != 0) {
            amrex::Print() << "ABecLapDrift: redefine skipped with assertions on\n";
            redefine = 0;
        }
#endif
        if (redefine != 0) {
            // Periodic in x, with the same grids, set up and used
            Vector<Geometry> pgeom(nlevels);
            for (int lev = 0; lev < nlevels; ++lev) {
                pgeom[lev].define(geom[lev].Domain(), rb, CoordSys::cartesian,
                                  {AMREX_D_DECL(1,0,0)});
            }
            auto plobc = lobc;
            auto phibc = hibc;
            plobc[0] = phibc[0] = LinOpBCType::Periodic;
            mlabec.define(pgeom, grids, dmap, info);
            mlabec.setDomainBC(plobc, phibc);
            mlabec.setScalars(ascalar, bscalar, cscalar);
            for (int lev = 0; lev < nlevels; ++lev) {
                mlabec.setLevelBC(lev, &phi_exact[lev]);
                mlabec.setACoeffs(lev, acoef[lev]);
                mlabec.setBCoeffs(lev, GetArrOfConstPtrs(bcoef[lev]));
                mlabec.setDriftCoeffs(lev, GetArrOfConstPtrs(ccoef[lev]));
            }
            for (int lev = 0; lev < nlevels; ++lev) {
                MultiFab::Copy(sol[lev], phi_exact[lev], 0, 0, 1, 1);
            }
            MLMG pmlmg(mlabec);
            pmlmg.apply(GetVecOfPtrs(rhs), GetVecOfPtrs(sol));
            // Then defined again through MLABecLaplacian's define, which
            // MLABecLapDrift supports
            static_cast<MLABecLaplacian&>(mlabec).define(geom, grids, dmap, info);
        } else {
            mlabec.define(geom, grids, dmap, info);
        }
        mlabec.setMaxOrder(maxorder);
        mlabec.setDomainBC(lobc, hibc);
        if (bc_loc != Real(0.0)) {
            Array<Real,AMREX_SPACEDIM> loc;
            loc.fill(bc_loc / Real(n_cell));
            mlabec.setDomainBCLoc(loc, loc);
        }
        mlabec.setScalars(ascalar, bscalar, cscalar);
        for (int lev = 0; lev < nlevels; ++lev) {
            mlabec.setLevelBC(lev, &phi_exact[lev]);
            mlabec.setACoeffs(lev, acoef[lev]);
            mlabec.setBCoeffs(lev, GetArrOfConstPtrs(bcoef[lev]));
            mlabec.setDriftCoeffs(lev, GetArrOfConstPtrs(ccoef[lev]));
        }

        MLMG mlmg(mlabec);
        mlmg.setVerbose(verbose);
        if (!use_gauss_seidel) { mlabec.setGaussSeidel(false); }

        // rhs = A phi_exact, with the covered coarse cells the average of the
        // fine ones as in the composite solution
        if (nlevels > 1) {
            amrex::average_down(phi_exact[1], phi_exact[0], 0, 1, ref_ratio);
        }
        for (int lev = 0; lev < nlevels; ++lev) {
            MultiFab::Copy(sol[lev], phi_exact[lev], 0, 0, 1, 1);
        }
        mlmg.apply(GetVecOfPtrs(rhs), GetVecOfPtrs(sol));

        if (conservation) {
            // The covered coarse cells hold the average of the fine ones, so
            // the sum over level 0 is the composite volume-weighted sum
            Real const csum = rhs[0].sum(0) / rhs[0].norm1(0);
            amrex::Print() << "MLABecLapDrift: relative composite sum of apply "
                           << csum << "\n";
            if (!(std::abs(csum) <= apply_tol)) {
                amrex::Abort("ABecLapDrift: the composite apply is not conservative");
            }
        }

        if (nlevels == 1 && bc_loc == Real(0.0) && maxorder == 3) {
            // The operator written out, with the ghost cells of the boundary
            // conditions
            auto const& g = geom[0];
            Box const& dom = g.Domain();
            auto const dxinv = g.InvCellSizeArray();
            MultiFab phi(grids[0], dmap[0], 1, 1);
            MultiFab::Copy(phi, phi_exact[0], 0, 0, 1, 0);
            phi.FillBoundary(g.periodicity());
            // The upwind values of the drift: phi, with the boundary value
            // outside a Dirichlet face (the drift does not use the ghost cell)
            MultiFab phid(grids[0], dmap[0], 1, 1);
            MultiFab::Copy(phid, phi, 0, 0, 1, 1);
            MultiFab ref(grids[0], dmap[0], 1, 0);
            for (MFIter mfi(phi); mfi.isValid(); ++mfi) {
                Box const& vbx = mfi.validbox();
                auto const& p = phi.array(mfi);
                auto const& q = phid.array(mfi);
                auto const& bd = phi_exact[0].const_array(mfi);
                for (OrientationIter oit; oit; ++oit) {
                    Orientation const ori = oit();
                    int const idim = ori.coordDir();
                    if (ori.isLow() && vbx.smallEnd(idim) != dom.smallEnd(idim)) { continue; }
                    if (ori.isHigh() && vbx.bigEnd(idim) != dom.bigEnd(idim)) { continue; }
                    bool const wide = vbx.length(idim) >= 2;
                    bool const dirichlet = (ori.isLow() ? lobc[idim] : hibc[idim])
                        == LinOpBCType::Dirichlet;
                    IntVect const in = ori.isLow() ? IntVect::TheDimensionVector(idim)
                                                   : -IntVect::TheDimensionVector(idim);
                    ParallelFor(amrex::adjCell(vbx, ori), [=] AMREX_GPU_DEVICE (int i, int j, int k)
                    {
                        amrex::ignore_unused(k);
                        IntVect const gv(AMREX_D_DECL(i,j,k));
                        // In a box one cell wide, MLMG lowers the order to linear
                        p(gv) = !dirichlet ? p(gv+in)
                            : wide ? dirichlet_ghost(bd(gv), p(gv+in), p(gv+2*in))
                                   : Real(2.0)*bd(gv) - p(gv+in);
                        q(gv) = dirichlet ? bd(gv) : p(gv+in);
                    });
                }
                auto const& r = ref.array(mfi);
                auto const& a = acoef[0].const_array(mfi);
                GpuArray<Array4<Real const>,AMREX_SPACEDIM> b, c;
                for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                    b[idim] = bcoef[0][idim].const_array(mfi);
                    c[idim] = ccoef[0][idim].const_array(mfi);
                }
                ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k)
                {
                    amrex::ignore_unused(k);
                    IntVect const iv(AMREX_D_DECL(i,j,k));
                    Real v = ascalar * a(iv) * p(iv);
                    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                        IntVect const e = IntVect::TheDimensionVector(idim);
                        Real const fm = b[idim](iv)   * (p(iv)   - p(iv-e)) * dxinv[idim];
                        Real const fp = b[idim](iv+e) * (p(iv+e) - p(iv))   * dxinv[idim];
                        Real const um = c[idim](iv);
                        Real const up = c[idim](iv+e);
                        Real const dm = um * (um > Real(0.) ? q(iv-e) : q(iv));
                        Real const dp = up * (up > Real(0.) ? q(iv) : q(iv+e));
                        v -= bscalar * (fp - fm) * dxinv[idim] + cscalar * (dp - dm) * dxinv[idim];
                    }
                    r(iv) = v;
                });
            }
            MultiFab::Subtract(ref, rhs[0], 0, 0, 1, 0);
            Real const aerr = ref.norminf(0, 0) / rhs[0].norminf(0, 0);
            amrex::Print() << "MLABecLapDrift: relative max-norm difference of apply "
                           << aerr << "\n";
            if (!(aerr <= apply_tol)) {
                amrex::Abort("ABecLapDrift: apply differs from the operator written out");
            }

            // getFluxes against the fluxes written out, divided by B:
            // -b grad phi - (C/B) c phi_upwind
            Array<MultiFab,AMREX_SPACEDIM> flux, fref;
            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                BoxArray const fba = amrex::convert(grids[0], IntVect::TheDimensionVector(idim));
                flux[idim].define(fba, dmap[0], 1, 0);
                fref[idim].define(fba, dmap[0], 1, 0);
            }
            MultiFab phi_in(grids[0], dmap[0], 1, 1);
            MultiFab::Copy(phi_in, phi_exact[0], 0, 0, 1, 1);
            mlmg.getFluxes(Vector<Array<MultiFab*,AMREX_SPACEDIM>>{GetArrOfPtrs(flux)},
                           Vector<MultiFab*>{&phi_in}, MLMG::Location::FaceCenter);
            Real const coverb = cscalar / bscalar;
            Real ferr = 0.0;
            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                for (MFIter mfi(fref[idim]); mfi.isValid(); ++mfi) {
                    auto const& p = phi.const_array(mfi);
                    auto const& q = phid.const_array(mfi);
                    auto const& b = bcoef[0][idim].const_array(mfi);
                    auto const& c = ccoef[0][idim].const_array(mfi);
                    auto const& f = fref[idim].array(mfi);
                    IntVect const e = IntVect::TheDimensionVector(idim);
                    Real const dxi = dxinv[idim];
                    ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k)
                    {
                        amrex::ignore_unused(k);
                        IntVect const iv(AMREX_D_DECL(i,j,k));
                        Real const u = c(iv);
                        f(iv) = -b(iv) * (p(iv) - p(iv-e)) * dxi
                            - coverb * u * (u > Real(0.) ? q(iv-e) : q(iv));
                    });
                }
                MultiFab::Subtract(fref[idim], flux[idim], 0, 0, 1, 0);
                ferr = std::max(ferr, fref[idim].norminf(0, 0) / flux[idim].norminf(0, 0));
            }
            amrex::Print() << "MLABecLapDrift: relative max-norm difference of getFluxes "
                           << ferr << "\n";
            if (!(ferr <= apply_tol)) {
                amrex::Abort("ABecLapDrift: getFluxes differs from the fluxes written out");
            }
        }

        // The conservation case is singular, with phi known up to a constant
        if (!conservation) {
            auto check_solve = [&] (char const* what)
            {
                for (int lev = 0; lev < nlevels; ++lev) { sol[lev].setVal(Real(0.0)); }
                int niters = 0;
                if (use_gmres) {
                    GMRESMLMG gmres(mlmg);
                    gmres.solve(GetVecOfPtrs(sol), GetVecOfConstPtrs(rhs), tol, Real(0.0));
                    niters = gmres.getNumIters();
                } else {
                    mlmg.solve(GetVecOfPtrs(sol), GetVecOfConstPtrs(rhs), tol, Real(0.0));
                    niters = mlmg.getNumIters();
                }

                Real err = 0.0;
                for (int lev = 0; lev < nlevels; ++lev) {
                    MultiFab::Subtract(sol[lev], phi_exact[lev], 0, 0, 1, 0);
                    err = std::max(err, sol[lev].norminf(0, 0) / phi_exact[lev].norminf(0, 0));
                }
                amrex::Print() << "MLABecLapDrift: relative max-norm difference of " << what
                               << " " << err << " after " << niters << " iterations\n";
                if (!(err <= max_error)) {
                    amrex::Abort("ABecLapDrift: the solve does not give phi back");
                }
            };
            check_solve("solve");

            // Update the operator through a new a; the drift is set up already
            for (int lev = 0; lev < nlevels; ++lev) {
                acoef[lev].mult(Real(2.0));
                mlabec.setACoeffs(lev, acoef[lev]);
                MultiFab::Copy(sol[lev], phi_exact[lev], 0, 0, 1, 1);
            }
            mlmg.apply(GetVecOfPtrs(rhs), GetVecOfPtrs(sol));
            check_solve("solve after an update");
        }
    }
    amrex::Finalize();
}
