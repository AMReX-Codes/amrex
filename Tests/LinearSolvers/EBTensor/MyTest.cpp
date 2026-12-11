#include "MyTest.H"
#if (AMREX_SPACEDIM == 2)
#include "MyTest_2D_K.H"
#elif (AMREX_SPACEDIM == 3)
#include "MyTest_3D_K.H"
#endif

#include <AMReX_EB2.H>
#include <AMReX_EB2_IF.H>
#include <AMReX_GMRES_MLMG.H>
#include <AMReX_MLEBTensorOp.H>
#include <AMReX_MLMG.H>
#include <AMReX_ParmParse.H>
#include <AMReX_MultiFabUtil.H>
#include <AMReX_EBMultiFabUtil.H>
#include <AMReX_VisMF.H>

#include <type_traits>

using namespace amrex;

MyTest::MyTest ()
{
    readParameters();

    RealBox rb({AMREX_D_DECL(-1.0,-1.0,-1.0)}, {AMREX_D_DECL(1.0,1.0,1.0)});
    Array<int,AMREX_SPACEDIM> is_periodic{AMREX_D_DECL(0,0,0)};
    Geometry::Setup(&rb, 0, is_periodic.data());
    Box domain(IntVect(0), n_cells-1);
    geom.define(domain);

    {
        bool static first = true;
        if (first) {
            first = false;
            EB2::Build(geom, 0, 100);
        }
    }

    initData();
}

void
MyTest::solve ()
{
    LPInfo info;
    info.setAgglomeration(agglomeration);
    info.setConsolidation(consolidation);
    info.setMaxCoarseningLevel(max_coarsening_level);

    // Single precision cannot reach 1e-11.
    const Real tol_rel = std::is_same_v<Real,float> ? 1.e-5_rt : 1.e-11_rt;
    const Real tol_abs = 0.0;

    MLEBTensorOp ebtensorop({geom}, {grids}, {dmap}, info, {factory.get()});

    ebtensorop.setMaxOrder(linop_maxorder);

    Array<LinOpBCType,AMREX_SPACEDIM> v_lo_bc{AMREX_D_DECL(LinOpBCType::Neumann,
                                                           LinOpBCType::Neumann,
                                                           LinOpBCType::Neumann)};
    Array<LinOpBCType,AMREX_SPACEDIM> v_hi_bc{AMREX_D_DECL(LinOpBCType::Neumann,
                                                           LinOpBCType::Neumann,
                                                           LinOpBCType::Neumann)};

    std::string geom_type;
#if (AMREX_SPACEDIM == 2)
    {
        ParmParse pp("eb2");
        pp.get("geom_type", geom_type);
    }
#elif (AMREX_SPACEDIM == 3)
    int cylinder_direction;
    {
        ParmParse pp("eb2");
        pp.get("geom_type", geom_type);
        pp.get("cylinder_direction", cylinder_direction);
    }
#endif

    if (geom_type == "all_regular") {
        for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
            v_lo_bc[idim] = LinOpBCType::Dirichlet;
            v_hi_bc[idim] = LinOpBCType::Dirichlet;
        }
#if (AMREX_SPACEDIM == 3)
    } else {
        v_lo_bc[cylinder_direction] = LinOpBCType::Dirichlet;
        v_hi_bc[cylinder_direction] = LinOpBCType::Dirichlet;
#endif
    }

    ebtensorop.setDomainBC({AMREX_D_DECL(v_lo_bc,v_lo_bc,v_lo_bc)},
                           {AMREX_D_DECL(v_hi_bc,v_hi_bc,v_hi_bc)});

    ebtensorop.setLevelBC(0, &solution);

    const Real a = 0.0; // 1.0e6;
    {
        MultiFab tmp(grids, dmap, 1, 0, MFInfo(), *factory);
        tmp.setVal(a);

        ebtensorop.setACoeffs(0, tmp);

        Array<MultiFab,AMREX_SPACEDIM> face_bcoef;
        for (int idim = 0; idim < AMREX_SPACEDIM; ++idim)
        {
            const BoxArray& ba = amrex::convert(grids, IntVect::TheDimensionVector(idim));
            face_bcoef[idim].define(ba, dmap, 1, 0, MFInfo(), *factory);
        }
        amrex::average_cellcenter_to_face(amrex::GetArrOfPtrs(face_bcoef), eta, geom);
        ebtensorop.setShearViscosity(0, amrex::GetArrOfConstPtrs(face_bcoef), MLMG::Location::FaceCenter);
        ebtensorop.setEBShearViscosity(0, eta);
    }

    MLMG mlmg(ebtensorop);
    mlmg.setMaxIter(max_iter);
    mlmg.setMaxFmgIter(max_fmg_iter);
    mlmg.setVerbose(verbose);
    mlmg.setBottomVerbose(bottom_verbose);

    mlmg.setBottomTolerance(1.e-4_rt);

    MultiFab::Saxpy(rhs, a, exact, 0, 0, AMREX_SPACEDIM, 0);

//    solution.setVal(0.0);
    if (covered_rhs != 0.0_rt) {
        amrex::EB_set_covered(rhs, covered_rhs);
    }
    if (use_gmres) {
        GMRESMLMG gmsolver(mlmg);
        gmsolver.setVerbose(verbose);
        gmsolver.setMaxIters(max_iter);
        gmsolver.solve(solution, rhs, tol_rel, tol_abs);
        if (gmsolver.getGMRES().getStatus() != 0) {
            amrex::Abort("MyTest::solve: GMRES did not converge");
        }
    } else {
        mlmg.solve({&solution}, {&rhs}, tol_rel, tol_abs);
    }

    MultiFab error(grids, dmap, 1, 0, MFInfo(), *factory);
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
        amrex::Print() << "\n";
        MultiFab::Copy(error, solution, idim, 0, 1, 0);
        MultiFab::Subtract(error, exact, idim, 0, 1, 0);
        const Real errmax = error.norm0();
        amrex::Print() << "  max-norm error = " << errmax << '\n';
        if (max_error > 0 && errmax > max_error) {
            amrex::Abort("MyTest::solve: max-norm error exceeds max_error");
        }
        const MultiFab& vfrc = factory->getVolFrac();
        MultiFab::Multiply(error, vfrc, 0, 0, 1, 0);
        const auto dx = geom.CellSize();
        error.mult(AMREX_D_TERM(dx[0],*dx[1],*dx[2]));
        amrex::Print() << "    1-norm error = " << error.norm1() << '\n';
    }
}

void
MyTest::readParameters ()
{
    ParmParse pp;

    pp.query("n_cell", n_cell);
    n_cells = IntVect(n_cell);
    pp.queryarr("n_cells", n_cells);
    pp.query("max_grid_size", max_grid_size);

    pp.query("verbose", verbose);
    pp.query("bottom_verbose", bottom_verbose);
    pp.query("max_iter", max_iter);
    pp.query("max_fmg_iter", max_fmg_iter);
    pp.query("linop_maxorder", linop_maxorder);
    pp.query("agglomeration", agglomeration);
    pp.query("consolidation", consolidation);
    pp.query("max_coarsening_level", max_coarsening_level);
    pp.query("max_error", max_error);
    pp.query("use_gmres", use_gmres);
    pp.query("covered_rhs", covered_rhs);
}

void
MyTest::initData ()
{
    grids.define(geom.Domain());
    grids.maxSize(max_grid_size);
    dmap.define(grids);

    factory = makeEBFabFactory(geom, grids, dmap, {2,2,2}, EBSupport::full);

    solution.define(grids, dmap, AMREX_SPACEDIM, 1, MFInfo(), *factory);
    exact.define(grids, dmap, AMREX_SPACEDIM, 1, MFInfo(), *factory);
    rhs.define(grids, dmap, AMREX_SPACEDIM, 1, MFInfo(), *factory);
    eta.define(grids, dmap, 1, 1, MFInfo(), *factory);

    const auto& dx = geom.CellSizeArray();
    const auto& problo = geom.ProbLoArray();

    amrex::Real R;

#if (AMREX_SPACEDIM == 2)
    ParmParse pp("eb2");
    pp.get("sphere_radius", R);
#elif (AMREX_SPACEDIM == 3)
    int cylinder_direction;
    ParmParse pp("eb2");
    pp.get("cylinder_direction", cylinder_direction);
    pp.get("cylinder_radius", R);
#endif
    amrex::Real R2 = R*R;

    for (MFIter mfi(exact); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.fabbox();
        const Array4<Real> velfab = exact.array(mfi);
        const Array4<Real> rhsfab = rhs.array(mfi);
        const Array4<Real> etafab = eta.array(mfi);
        amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k)
             {
                    AMREX_D_TERM(Real x = (i+0.5_rt)*dx[0] + problo[0];,
                                 Real y = (j+0.5_rt)*dx[1] + problo[1];,
                                 Real z = (k+0.5_rt)*dx[2] + problo[2];)

                    Real u,v,urhs,vrhs,seta;
#if (AMREX_SPACEDIM == 2)
                    init(x,y,R2,u,v,urhs,vrhs,seta);
#elif (AMREX_SPACEDIM == 3)
                    Real w,wrhs;
                    if (cylinder_direction == 2) {
                        init(x,y,z,R2,u,v,w,urhs,vrhs,wrhs,seta);
                    } else if (cylinder_direction == 0) {
                        init(y,z,x,R2,v,w,u,vrhs,wrhs,urhs,seta); // NOLINT(readability-suspicious-call-argument)
                    } else {
                        init(z,x,y,R2,w,u,v,wrhs,urhs,vrhs,seta); // NOLINT(readability-suspicious-call-argument)
                    }
#endif
                    AMREX_D_TERM(velfab(i,j,k,0) = u;,
                                 velfab(i,j,k,1) = v;,
                                 velfab(i,j,k,2) = w;);
                    AMREX_D_TERM(rhsfab(i,j,k,0) = urhs;,
                                 rhsfab(i,j,k,1) = vrhs;,
                                 rhsfab(i,j,k,2) = wrhs;);
                    etafab(i,j,k) = seta;

#if (AMREX_SPACEDIM == 2)
                    if (x < -1.0 || x > 1.0 ||
                        y < -1.0 || y > 1.0)
#elif (AMREX_SPACEDIM == 3)
                    if (x < -1.0 || x > 1.0 ||
                        y < -1.0 || y > 1.0 ||
                        z < -1.0 || z > 1.0)
#endif
                    {
                        AMREX_D_TERM(x = amrex::max(-1.0_rt,amrex::min(1.0_rt,x));,
                                     y = amrex::max(-1.0_rt,amrex::min(1.0_rt,y));,
                                     z = amrex::max(-1.0_rt,amrex::min(1.0_rt,z));)
#if (AMREX_SPACEDIM == 2)
                            init(x,y,R2,u,v,urhs,vrhs,seta);
#elif (AMREX_SPACEDIM == 3)
                        if (cylinder_direction == 2) {
                            init(x,y,z,R2,u,v,w,urhs,vrhs,wrhs,seta);
                        } else if (cylinder_direction == 0) {
                            init(y,z,x,R2,v,w,u,vrhs,wrhs,urhs,seta); // NOLINT(readability-suspicious-call-argument)
                        } else {
                            init(z,x,y,R2,w,u,v,wrhs,urhs,vrhs,seta); // NOLINT(readability-suspicious-call-argument)
                        }
#endif
                        AMREX_D_TERM(velfab(i,j,k,0) = u;,
                                     velfab(i,j,k,1) = v;,
                                     velfab(i,j,k,2) = w;);
                    }
             });
    }

    amrex::EB_set_covered(exact, 0.0);
    amrex::EB_set_covered(rhs, 0.0);
    amrex::EB_set_covered(eta, 0.0);

    solution.setVal(0.0);
    MultiFab::Copy(solution, exact, 0, 0, AMREX_SPACEDIM, 1);
}
