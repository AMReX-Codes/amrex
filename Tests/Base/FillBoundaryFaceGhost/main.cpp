#include <AMReX.H>
#include <AMReX_MultiFab.H>
#include <AMReX_Print.H>

using namespace amrex;

// Test of FabArrayBase::setFaceGhostSource. The expected result of FillBoundary
// is worked out cell by cell from the rules, without using any of the
// FillBoundary machinery.

namespace {

struct TestCase
{
    Array<bool,AMREX_SPACEDIM> periodic;
    Array<bool,AMREX_SPACEDIM> src;
    IntVect nghost; // number of ghost cells passed to FillBoundary
};

constexpr Real not_set = Real(-1.);

// method 0: FillBoundary, 1: FillBoundaryAndSync, 2: FillBoundary of an alias
int run_case (MultiFab& mf, Box const& domain, TestCase const& tc, int method)
{
    const BoxArray& ba = mf.boxArray();
    const IntVect ng = mf.nGrowVect();
    const IntVect len = domain.length();

    Vector<Box> boxes;
    for (int k = 0; k < static_cast<int>(ba.size()); ++k) { boxes.push_back(ba[k]); }

    IntVect per(0);
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        if (tc.periodic[d]) { per[d] = len[d]; }
    }
    const Periodicity period(per);
    const std::vector<IntVect> shifts = period.shiftIntVect(2*ng);

    // A unique value for each cell. Periodic images have the same value.
    const Box ebx = amrex::grow(amrex::convert(domain, ba.ixType()), ng);
    auto value = [&] (IntVect iv)
    {
        for (int d = 0; d < AMREX_SPACEDIM; ++d) {
            if (tc.periodic[d]) { iv[d] = ((iv[d] % len[d]) + len[d]) % len[d]; }
        }
        return static_cast<Real>(ebx.index(iv) + 1);
    };

    // Number of directions in which the cell is outside the box. is_src tells
    // whether FillBoundary can use the cell of this box as a source.
    auto rank = [&] (Box const& b, IntVect const& iv, bool& is_src)
    {
        int n = 0;
        is_src = true;
        for (int d = 0; d < AMREX_SPACEDIM; ++d) {
            const int dist = std::max(b.smallEnd(d)-iv[d], iv[d]-b.bigEnd(d));
            if (dist > 0) {
                ++n;
                if (!tc.src[d] || dist > tc.nghost[d]) { is_src = false; }
            }
        }
        return n;
    };

    // The lowest rank of the cell in the boxes that have it as a source.
    auto src_rank = [&] (IntVect const& iv)
    {
        int r = AMREX_SPACEDIM;
        for (auto const& s : shifts) {
            for (auto const& b : boxes) {
                bool is_src;
                const int n = rank(b, iv+s, is_src);
                if (is_src) { r = std::min(r, n); }
            }
        }
        return r;
    };

    // Data before FillBoundary: only the cells that are never filled from
    // another box are set.
    auto initial = [&] (Box const& vbx, IntVect const& iv)
    {
        bool is_src;
        const int n = rank(vbx, iv, is_src);
        return (is_src && n == src_rank(iv)) ? value(iv) : not_set;
    };

    // Data after FillBoundary: a ghost cell is filled if another box has it
    // as a source of lower rank.
    auto expected = [&] (Box const& vbx, IntVect const& iv)
    {
        bool is_src;
        const int n = rank(vbx, iv, is_src);
        if (n > src_rank(iv) && amrex::grow(vbx, tc.nghost).contains(iv)) {
            return value(iv);
        }
        return initial(vbx, iv);
    };

    for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
        const Box& vbx = mfi.validbox();
        FArrayBox hfab(mfi.fabbox(), 1, The_Pinned_Arena());
        auto const& ha = hfab.array();
        amrex::LoopOnCpu(hfab.box(), [&] (int i, int j, int k)
        {
            ha(i,j,k) = initial(vbx, IntVect(AMREX_D_DECL(i,j,k)));
        });
        Gpu::htod_memcpy(mf[mfi].dataPtr(), hfab.dataPtr(), hfab.nBytes());
    }

    mf.setFaceGhostSource(tc.src);
    if (method == 0) {
        mf.FillBoundary(tc.nghost, period);
    } else if (method == 1) {
        mf.FillBoundaryAndSync(0, 1, tc.nghost, period);
    } else {
        MultiFab alias(mf, amrex::make_alias, 0, 1);
        alias.setFaceGhostSource(tc.src); // an alias does not inherit the setting
        alias.FillBoundary(tc.nghost, period);
    }

    int nfail = 0;
    for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
        const Box& vbx = mfi.validbox();
        FArrayBox hfab(mfi.fabbox(), 1, The_Pinned_Arena());
        Gpu::dtoh_memcpy(hfab.dataPtr(), mf[mfi].dataPtr(), hfab.nBytes());
        auto const& ha = hfab.const_array();
        amrex::LoopOnCpu(hfab.box(), [&] (int i, int j, int k)
        {
            if (ha(i,j,k) != expected(vbx, IntVect(AMREX_D_DECL(i,j,k)))) { ++nfail; }
        });
    }
    ParallelDescriptor::ReduceIntSum(nfail);
    return nfail;
}

}

int main (int argc, char* argv[])
{
    amrex::Initialize(argc,argv);
    {
        const int max_grid_size = 8;
        const IntVect ng(3);

        Array<bool,AMREX_SPACEDIM> none{};
        Array<bool,AMREX_SPACEDIM> all{}, first{}, last{}, not_first{};
        for (int d = 0; d < AMREX_SPACEDIM; ++d) {
            all[d] = true;
            first[d] = (d == 0);
            last[d] = (d == AMREX_SPACEDIM-1);
            not_first[d] = (d != 0);
        }

        const Vector<TestCase> cases
            {{none     , none     , ng},
             {none     , all      , ng},
             {none     , not_first, ng},
             {not_first, first    , ng},  // sources outside a non-periodic boundary only
             {first    , all      , IntVect(2)},
             {none     , last     , IntVect(AMREX_D_DECL(3,1,2))},
             {none     , none     , ng}}; // the default again

        // The last direction is periodic and shorter than the number of ghost cells.
        const Vector<TestCase> thin_cases
            {{last, all  , ng},
             {last, first, ng}};

        int nfail = 0;
        for (int thin = 0; thin < 2; ++thin) {
            IntVect n_cell((AMREX_SPACEDIM == 3) ? 16 : 32);
            if (thin) { n_cell[AMREX_SPACEDIM-1] = 2; }
            const Box domain(IntVect(0), n_cell-1);
            auto const& tcs = thin ? thin_cases : cases;
            for (int nodal = 0; nodal < 2; ++nodal) {
                BoxArray ba(domain);
                ba.maxSize(max_grid_size);
                ba.convert(IntVect(nodal));
                const DistributionMapping dm(ba);
                MultiFab mf(ba, dm, 1, ng);
                for (int ic = 0; ic < static_cast<int>(tcs.size()); ++ic) {
                    amrex::Print() << "  " << (thin ? "thin " : "") << (nodal ? "nodal" : "cell ")
                                   << " case " << ic << ":";
                    for (int method = 0; method < 3; ++method) {
                        const int n = run_case(mf, domain, tcs[ic], method);
                        amrex::Print() << " " << n;
                        nfail += n;
                    }
                    amrex::Print() << " wrong values\n";
                }
            }
        }

        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(nfail == 0, "FillBoundaryFaceGhost test failed");
        amrex::Print() << "PASS\n";
    }
    amrex::Finalize();
}
