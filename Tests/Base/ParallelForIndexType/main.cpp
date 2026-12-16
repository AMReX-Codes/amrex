#include <AMReX.H>
#include <AMReX_iMultiFab.H>
#include <AMReX_Print.H>

using namespace amrex;

namespace {

// Return the number of points visited a wrong number of times by
// ParallelFor(mf, typ, ...), where mf is defined on ba.
int check (BoxArray const& ba, IndexType typ, IntVect const& ng, int ncomp)
{
    DistributionMapping dm(ba);
    iMultiFab mf(ba, dm, 1, 0);
    // Same local box numbers as mf, with the index type of the iteration space.
    iMultiFab cnt(amrex::convert(ba,typ), dm, std::max(ncomp,1), ng+1);
    cnt.setVal(0);
    auto const& ma = cnt.arrays();

    if (ncomp > 0) {
        ParallelFor(mf, typ, ng, ncomp,
        [=] AMREX_GPU_DEVICE (int b, int i, int j, int k, int n) noexcept
        {
            Gpu::Atomic::AddNoRet(&ma[b](i,j,k,n), 1);
        });
    } else if (ng == 0) {
        ParallelFor(mf, typ, [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
        {
            Gpu::Atomic::AddNoRet(&ma[b](i,j,k), 1);
        });
    } else {
        ParallelFor(mf, typ, ng, [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
        {
            Gpu::Atomic::AddNoRet(&ma[b](i,j,k), 1);
        });
    }

    Vector<Box> hvb;
    for (MFIter mfi(cnt); mfi.isValid(); ++mfi) { hvb.push_back(amrex::grow(mfi.validbox(),ng)); }
    Gpu::DeviceVector<Box> dvb(hvb.size());
    Gpu::copyAsync(Gpu::hostToDevice, hvb.begin(), hvb.end(), dvb.begin());
    Box const* pvb = dvb.data();

    int nbad = ParReduce(TypeList<ReduceOpSum>{}, TypeList<int>{}, cnt, ng+1, cnt.nComp(),
    [=] AMREX_GPU_DEVICE (int b, int i, int j, int k, int n) noexcept -> GpuTuple<int>
    {
        bool match = pvb[b].contains(IntVect(AMREX_D_DECL(i,j,k)));
        return { int(ma[b](i,j,k,n) != (match ? 1 : 0)) };
    });
    ParallelDescriptor::ReduceIntSum(nbad);
    return nbad;
}

}

int main (int argc, char* argv[])
{
    amrex::Initialize(argc, argv);
    {
        int nfail = 0, ntest = 0;
        constexpr int ntypes = 1 << AMREX_SPACEDIM;
        for (int batype = 0; batype < ntypes; ++batype) {
        for (int lo : {-7, 3}) {
        for (int n : {1, 6, 19}) {
        for (int mgs : {4, 7}) {
            BoxArray ba(Box(IntVect(lo), IntVect(lo+n-1)));
            ba.maxSize(mgs);
            ba.convert(IndexType(IntVect(AMREX_D_DECL(batype&1, (batype>>1)&1, (batype>>2)&1))));
            for (int itype = 0; itype < ntypes; ++itype) {
                IndexType typ(IntVect(AMREX_D_DECL(itype&1, (itype>>1)&1, (itype>>2)&1)));
                for (IntVect const& ng : {IntVect(0), IntVect(1), IntVect(AMREX_D_DECL(2,0,1))}) {
                for (int ncomp : {0, 2}) {
                    ++ntest;
                    if (int nbad = check(ba, typ, ng, ncomp); nbad > 0) {
                        ++nfail;
                        amrex::Print() << "FAIL: domain " << ba.minimalBox() << " nboxes "
                                       << ba.size() << " type " << typ << " ng " << ng
                                       << " ncomp " << ncomp << " nbad " << nbad << "\n";
                    }
                }}
            }
        }}}}
        amrex::Print() << ntest << " cases, " << nfail << " failures\n";
        AMREX_ALWAYS_ASSERT(nfail == 0);
    }
    amrex::Finalize();
}
