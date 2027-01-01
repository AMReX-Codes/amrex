#include <iostream>

#include <AMReX.H>
#include <AMReX_MultiFab.H>
#include <AMReX_MultiFabUtil.H>
#include <AMReX_AmrParticles.H>
#include <AMReX_PlotFileUtil.H>

using namespace amrex;

struct TestParams {
  int nx;
  int ny;
  int nz;
  int max_grid_size;
  int nppc;
  int nlevs;
  bool verbose;
};

void test_assign_density(TestParams& parms)
{

    int nlevs = parms.nlevs;

    RealBox real_box;
    for (int n = 0; n < BL_SPACEDIM; n++) {
        real_box.setLo(n, 0.0);
        real_box.setHi(n, 1.0);
    }

    RealBox fine_box;
    for (int n = 0; n < BL_SPACEDIM; n++)
    {
       fine_box.setLo(n,0.25);
       fine_box.setHi(n,0.75);
    }

    IntVect domain_lo(AMREX_D_DECL(0 , 0, 0));
    IntVect domain_hi(AMREX_D_DECL(parms.nx - 1, parms.ny - 1, parms.nz-1));
    const Box domain(domain_lo, domain_hi);

    // Define the refinement ratio
    Vector<int> rr(nlevs-1);
    for (int lev = 1; lev < nlevs; lev++) {
        rr[lev-1] = 2;
    }

    // This sets the boundary conditions to be doubly or triply periodic
    int is_per[] = {AMREX_D_DECL(1,1,1)};

    // This defines a Geometry object which is useful for writing the plotfiles
    Vector<Geometry> geom(nlevs);
    geom[0].define(domain, &real_box, CoordSys::cartesian, is_per);
    for (int lev = 1; lev < nlevs; lev++) {
        geom[lev].define(amrex::refine(geom[lev-1].Domain(), rr[lev-1]),
                         &real_box, CoordSys::cartesian, is_per);
    }

    Vector<BoxArray> ba(nlevs);
    ba[0].define(domain);

    if (nlevs > 1) {
        int n_fine = parms.nx*rr[0];
        IntVect refined_lo(AMREX_D_DECL(n_fine/4,n_fine/4,n_fine/4));
        IntVect refined_hi(AMREX_D_DECL(3*n_fine/4-1,3*n_fine/4-1,3*n_fine/4-1));

        // Build a box for the level 1 domain
        Box refined_patch(refined_lo, refined_hi);
        ba[1].define(refined_patch);
    }

    // break the BoxArrays at both levels into max_grid_size^3 boxes
    for (int lev = 0; lev < nlevs; lev++) {
        ba[lev].maxSize(parms.max_grid_size);
    }

    Vector<DistributionMapping> dmap(nlevs);

    Vector<std::unique_ptr<MultiFab> > partMF(nlevs);
    Vector<std::unique_ptr<MultiFab> > density(nlevs);
    Vector<std::unique_ptr<MultiFab> > acceleration(nlevs);
    for (int lev = 0; lev < nlevs; lev++) {
        dmap[lev] = DistributionMapping{ba[lev]};
        density[lev] = std::make_unique<MultiFab>(ba[lev], dmap[lev], 1, 0);
        density[lev]->setVal(0.0);
        acceleration[lev] = std::make_unique<MultiFab>(ba[lev], dmap[lev], 3, 1);
        acceleration[lev]->setVal(5.0, 1);
    }

    using MyParticleContainer = AmrParticleContainer<1>;
    MyParticleContainer myPC(geom, dmap, ba, rr);
    myPC.SetVerbose(false);

    int num_particles = parms.nppc * AMREX_D_TERM(parms.nx, * parms.ny, * parms.nz);
    bool serialize = true;
    int iseed = 451;
    double mass = 10.0;
    MyParticleContainer::ParticleInitData pdata = {{mass},{},{},{}};

    myPC.InitRandom(num_particles, iseed, pdata, serialize);

    myPC.AssignDensity(0, partMF, 0, 1, nlevs-1);

    // Deposit the velocity too. All particles have velocity 1, so the result
    // must be 1 in every cell with mass, including next to the coarse/fine boundary.
    using VelParticleContainer = AmrParticleContainer<1+AMREX_SPACEDIM>;
    VelParticleContainer velPC(geom, dmap, ba, rr);
    velPC.SetVerbose(false);

    VelParticleContainer::ParticleInitData vdata = {{mass, AMREX_D_DECL(1.0, 1.0, 1.0)},{},{},{}};
    velPC.InitRandom(num_particles/parms.nppc, iseed, vdata, serialize);

    Vector<std::unique_ptr<MultiFab> > velMF;
    velPC.AssignDensity(0, velMF, 0, 1+AMREX_SPACEDIM, nlevs-1);

    for (int lev = 0; lev < nlevs; ++lev) {
        auto const& ma = velMF[lev]->const_arrays();
        Real max_error = ParReduce(TypeList<ReduceOpMax>{}, TypeList<Real>{}, *velMF[lev],
        [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept -> GpuTuple<Real>
        {
            Real error = 0.0;
            if (ma[b](i,j,k,0) > 0.0) {
                for (int n = 1; n <= AMREX_SPACEDIM; ++n) {
                    error = amrex::max(error, std::abs(ma[b](i,j,k,n) - Real(1.0)));
                }
            }
            return {error};
        });
        ParallelDescriptor::ReduceRealMax(max_error);
        amrex::Print() << "Level " << lev << " max velocity error: " << max_error << '\n';
        AMREX_ALWAYS_ASSERT(max_error < Real(1.e-4));
    }

    for (int lev = 0; lev < nlevs; ++lev) {
        MultiFab::Copy(*density[lev], *partMF[lev], 0, 0, 1, 0);
    }

    Vector<std::string> varnames;
    varnames.push_back("density");

    Vector<std::string> particle_varnames;
    particle_varnames.push_back("mass");

    Vector<int> level_steps;
    level_steps.push_back(0);
    level_steps.push_back(0);

    int output_levs = nlevs;

    Vector<const MultiFab*> outputMF(output_levs);
    Vector<IntVect> outputRR(output_levs);
    for (int lev = 0; lev < output_levs; ++lev) {
        outputMF[lev] = density[lev].get();
        outputRR[lev] = IntVect(AMREX_D_DECL(2, 2, 2));
    }

    WriteMultiLevelPlotfile("plt00000", output_levs, outputMF,
                            varnames, geom, 0.0, level_steps, outputRR);
    myPC.WritePlotFile("plt00000", "particle0", particle_varnames);
}

int main(int argc, char* argv[])
{
  amrex::Initialize(argc,argv);

  ParmParse pp;

  TestParams parms;

  pp.get("nx", parms.nx);
  pp.get("ny", parms.ny);
  pp.get("nz", parms.nz);
  pp.get("max_grid_size", parms.max_grid_size);
  pp.get("nlevs", parms.nlevs);
  pp.get("nppc", parms.nppc);
  if (parms.nppc < 1 && ParallelDescriptor::IOProcessor()) {
    amrex::Abort("Must specify at least one particle per cell");
  }

  parms.verbose = false;
  pp.query("verbose", parms.verbose);

  if (parms.verbose && ParallelDescriptor::IOProcessor()) {
    std::cout << '\n';
    std::cout << "Number of particles per cell : ";
    std::cout << parms.nppc  << '\n';
    std::cout << "Size of domain               : ";
    std::cout << "Num levels: ";
    std::cout << parms.nlevs << '\n';
    std::cout << parms.nx << " " << parms.ny << " " << parms.nz << '\n';
  }

  test_assign_density(parms);

  amrex::Finalize();
}
