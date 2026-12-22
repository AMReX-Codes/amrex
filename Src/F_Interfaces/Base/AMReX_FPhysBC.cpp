#include <AMReX_FPhysBC.H>

using namespace amrex;

void
amrex::FPhysBC::operator() (MultiFab& mf, int scomp, int ncomp, IntVect const& /* */,
                            Real time, int /*bccomp*/)
{
    if (fill_physbc != nullptr) {
#ifdef AMREX_USE_GPU
        // The Fortran function may read mf on the host.
        if (Gpu::inNoSyncRegion()) { Gpu::streamSynchronizeAll(); }
#endif
        fill_physbc(&mf, scomp+1, ncomp, time, geom);
    } else {
        amrex::Abort("FPhysBC::fill_physbc is null");
    }
}
