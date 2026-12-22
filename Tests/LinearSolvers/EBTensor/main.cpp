
#include <AMReX.H>
#include "MyTest.H"

int main (int argc, char* argv[])
{
    amrex::Initialize(argc, argv);

    {
        BL_PROFILE("main");
        MyTest mytest;
        {
            // The solver is built, used and destroyed inside one region.
            [[maybe_unused]] amrex::Gpu::DeferredSyncRegion region{};
            mytest.solve();
        }
        mytest.writePlotfile();
    }

    amrex::Finalize();
}
