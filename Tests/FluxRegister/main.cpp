#include <AMReX.H>
#include <AMReX_MultiFab.H>
#include <AMReX_YAFluxRegister.H>
#if defined(AMREX_USE_EB) && (AMREX_SPACEDIM > 1)
#include <AMReX_EB2.H>
#include <AMReX_EB2_IF.H>
#include <AMReX_EBFabFactory.H>
#include <AMReX_EBFluxRegister.H>
#endif

#include <cmath>

using namespace amrex;

// FineAdd on tiles that cannot be coarsened by the refinement ratio, with the
// whole flux FAB of the box passed in. The result must match passing
// tile-sized flux FABs.

namespace {

void fill_flux (MultiFab& mf, int d)
{
    for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
        auto const& a = mf.array(mfi);
        LoopOnCpu(mfi.fabbox(), [&] (int i, int j, int k) {
            a(i,j,k) = static_cast<Real>(std::sin(0.37*i + 0.71*j + 1.13*k + 0.5*d));
        });
    }
}

struct Setup
{
    Geometry cgeom, fgeom;
    BoxArray cba, fba;
    DistributionMapping cdm, fdm;
    Array<MultiFab,AMREX_SPACEDIM> fc, ff;

    explicit Setup (int rr)
    {
        Box cdomain(IntVect(0), IntVect(15));
        RealBox rb(AMREX_D_DECL(0.,0.,0.), AMREX_D_DECL(1.,1.,1.));
        Array<int,AMREX_SPACEDIM> per{AMREX_D_DECL(0,0,0)};
        cgeom.define(cdomain, rb, CoordSys::cartesian, per);
        fgeom.define(amrex::refine(cdomain, rr), rb, CoordSys::cartesian, per);
        cba = BoxArray(cdomain);
        cba.maxSize(8);
        fba = BoxArray(amrex::refine(Box(IntVect(4), IntVect(10)), rr));
        cdm.define(cba);
        fdm.define(fba);
        for (int d = 0; d < AMREX_SPACEDIM; ++d) {
            fc[d].define(amrex::convert(cba, IntVect::TheDimensionVector(d)), cdm, 1, 0);
            ff[d].define(amrex::convert(fba, IntVect::TheDimensionVector(d)), fdm, 1, 1);
            fill_flux(fc[d], d);
            fill_flux(ff[d], d+AMREX_SPACEDIM);
        }
    }

    // Tiles of 3 fine cells give tiles that cannot be coarsened by 2 or 4.
    [[nodiscard]] static MFItInfo tiling () { return MFItInfo().EnableTiling(IntVect(3)); }

    template <typename F>
    void fine_loop (bool whole_fab, F const& f) const
    {
        for (MFIter mfi(fba, fdm, tiling()); mfi.isValid(); ++mfi) {
            Array<FArrayBox,AMREX_SPACEDIM> tmp;
            std::array<FArrayBox const*,AMREX_SPACEDIM> flux;
            for (int d = 0; d < AMREX_SPACEDIM; ++d) {
                if (whole_fab) {
                    flux[d] = &ff[d][mfi];
                } else {
                    tmp[d].resize(amrex::surroundingNodes(mfi.tilebox(),d), 1);
                    tmp[d].copy<RunOn::Host>(ff[d][mfi], tmp[d].box());
                    flux[d] = &tmp[d];
                }
            }
            f(mfi, flux);
        }
    }
};

int check (MultiFab const& a, MultiFab const& b, char const* name)
{
    const Real anorm = b.norminf(0, 0);
    MultiFab diff(a.boxArray(), a.DistributionMap(), 1, 0);
    MultiFab::Copy(diff, a, 0, 0, 1, 0);
    MultiFab::Subtract(diff, b, 0, 0, 1, 0);
    const Real dnorm = diff.norminf(0, 0);
    amrex::Print() << name << ": |whole - tile| = " << dnorm << ", |tile| = " << anorm << "\n";
    return ((dnorm != Real(0.0)) || (anorm == Real(0.0))) ? 1 : 0;
}

int test_ya (int rr)
{
    Setup s(rr);
    const Real dt = 0.5;
    Array<MultiFab,2> uc;
    for (int whole_fab = 0; whole_fab < 2; ++whole_fab) {
        YAFluxRegister fr(s.fba, s.cba, s.fdm, s.cdm, s.fgeom, s.cgeom, IntVect(rr), 1, 1);
        fr.reset();
        for (MFIter mfi(s.cba, s.cdm); mfi.isValid(); ++mfi) {
            fr.CrseAdd(mfi, {AMREX_D_DECL(&s.fc[0][mfi],&s.fc[1][mfi],&s.fc[2][mfi])},
                       s.cgeom.CellSize(), dt, RunOn::Cpu);
        }
        s.fine_loop(whole_fab, [&] (MFIter const& mfi, std::array<FArrayBox const*,AMREX_SPACEDIM> const& flux)
        {
            fr.FineAdd(mfi, flux, s.fgeom.CellSize(), dt, RunOn::Cpu);
        });
        uc[whole_fab].define(s.cba, s.cdm, 1, 0);
        uc[whole_fab].setVal(0.0);
        fr.Reflux(uc[whole_fab]);
    }
    return check(uc[1], uc[0], rr == 2 ? "YAFluxRegister ratio 2" : "YAFluxRegister ratio 4");
}

#if defined(AMREX_USE_EB) && (AMREX_SPACEDIM > 1)
int test_eb (int rr)
{
    Setup s(rr);
    EB2::SphereIF sphere(Real(0.2), {AMREX_D_DECL(Real(0.4),Real(0.42),Real(0.41))}, false);
    auto gshop = EB2::makeShop(sphere);
    const int nlev = (rr == 4) ? 2 : 1;
    EB2::Build(gshop, s.fgeom, nlev, nlev);
    auto cfact = makeEBFabFactory(s.cgeom, s.cba, s.cdm, {4,4,4}, EBSupport::full);
    auto ffact = makeEBFabFactory(s.fgeom, s.fba, s.fdm, {4,4,4}, EBSupport::full);
    Array<MultiFab,AMREX_SPACEDIM> capf, fapf;
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        capf[d] = cfact->getAreaFrac()[d]->ToMultiFab(1.0, 0.0);
        fapf[d] = ffact->getAreaFrac()[d]->ToMultiFab(1.0, 0.0);
    }
    MultiFab const& cvf = cfact->getVolFrac();
    MultiFab const& fvf = ffact->getVolFrac();
    const Real dt = 0.5;
    Array<MultiFab,2> uc;
    for (int whole_fab = 0; whole_fab < 2; ++whole_fab) {
        EBFluxRegister fr(s.fba, s.cba, s.fdm, s.cdm, s.fgeom, s.cgeom, IntVect(rr), 1, 1);
        fr.reset();
        for (MFIter mfi(s.cba, s.cdm); mfi.isValid(); ++mfi) {
            fr.CrseAdd(mfi, {AMREX_D_DECL(&s.fc[0][mfi],&s.fc[1][mfi],&s.fc[2][mfi])},
                       s.cgeom.CellSize(), dt, cvf[mfi],
                       {AMREX_D_DECL(&capf[0][mfi],&capf[1][mfi],&capf[2][mfi])}, RunOn::Cpu);
        }
        s.fine_loop(whole_fab, [&] (MFIter const& mfi, std::array<FArrayBox const*,AMREX_SPACEDIM> const& flux)
        {
            fr.FineAdd(mfi, flux, s.fgeom.CellSize(), dt, fvf[mfi],
                       {AMREX_D_DECL(&fapf[0][mfi],&fapf[1][mfi],&fapf[2][mfi])}, 0, 0, 1, RunOn::Cpu);
        });
        uc[whole_fab].define(s.cba, s.cdm, 1, 0, MFInfo(), *cfact);
        uc[whole_fab].setVal(0.0);
        fr.Reflux(uc[whole_fab], cvf, 0, 0, 1);
    }
    EB2::IndexSpace::pop();
    return check(uc[1], uc[0], rr == 2 ? "EBFluxRegister ratio 2" : "EBFluxRegister ratio 4");
}
#endif

}

int main (int argc, char* argv[])
{
    amrex::Initialize(argc, argv);
    int nfail = 0;
    for (int rr : {2, 4}) {
        nfail += test_ya(rr);
#if defined(AMREX_USE_EB) && (AMREX_SPACEDIM > 1)
        nfail += test_eb(rr);
#endif
    }
    if (nfail > 0) {
        amrex::Abort("FluxRegister test failed");
    }
    amrex::Print() << "FluxRegister test passed\n";
    amrex::Finalize();
}
