#include <AMReX.H>
#include <AMReX_DenseBins.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Reduce.H>
#include <AMReX_Vector.H>

using namespace amrex;

void checkAnswer (const amrex::DenseBins<int>& bins)
{
    BL_PROFILE("checkAnswer");
    const auto* const perm = bins.permutationPtr();
    const auto* const bins_ptr = bins.binsPtr();
    const auto* const offsets = bins.offsetsPtr();

    auto nfail = Reduce::Sum<Long>(std::max(bins.numItems()-1, Long(0)),
        [=] AMREX_GPU_DEVICE (Long i) -> Long
    {
        return (bins_ptr[perm[i]] <= bins_ptr[perm[i+1]]) ? 0 : 1;
    });
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(nfail == 0, "DenseBins: items not sorted by bin");

    nfail = Reduce::Sum<Long>(bins.numBins(),
        [=] AMREX_GPU_DEVICE (Long i) -> Long
    {
        Long r = 0;
        auto start = offsets[i  ];
        auto stop  = offsets[i+1];
        for (auto j = start+1; j < stop; ++j) {
            if (bins_ptr[perm[start]] != bins_ptr[perm[j]]) { ++r; }
        }
        return r;
    });
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(nfail == 0, "DenseBins: wrong item in bin");
}

void testGPU (int nbins, const amrex::Vector<int>& items)
{
    // copy to device
    Gpu::DeviceVector<int> items_d(items.size());
    Gpu::copyAsync(Gpu::hostToDevice, items.begin(), items.end(), items_d.begin());
    Gpu::Device::streamSynchronize();

    amrex::DenseBins<int> bins;
    bins.build(BinPolicy::GPU, items_d.size(), items_d.data(), nbins, [=] AMREX_GPU_DEVICE (int j) noexcept -> unsigned int { return j ; });

    checkAnswer(bins);
}

void testOpenMP (int nbins, const amrex::Vector<int>& items)
{
    amrex::DenseBins<int> bins;
    bins.build(BinPolicy::OpenMP, items.size(), items.data(), nbins, [=] (int j) noexcept -> unsigned int { return j ; });

    checkAnswer(bins);
}

void testSerial (int nbins, const amrex::Vector<int>& items)
{
    amrex::DenseBins<int> bins;
    bins.build(BinPolicy::Serial, items.size(), items.data(), nbins, [=] (int j) noexcept -> unsigned int { return j ; });

    checkAnswer(bins);
}

void initData (int nbins, amrex::Vector<int>& items)
{
    BL_PROFILE("init");

    const auto nitems = int(items.size());

#ifdef AMREX_USE_OMP
#pragma omp parallel for
#endif
    for (int i = 0; i < nitems; ++i) { items[i] = int(amrex::Random_int(nbins)); }
}

void testDenseBins ()
{
    int nitems;
    int nbins;

    ParmParse pp;
    pp.get("nitems", nitems);
    pp.get("nbins" , nbins);

    amrex::Vector<int> items(nitems);
    initData(nbins, items);

    testSerial(nbins, items);
#ifdef AMREX_USE_OMP
    testOpenMP(nbins, items);
#endif
#ifdef AMREX_USE_GPU
    testGPU(nbins, items);
#endif
}

int main (int argc, char* argv[])
{
    amrex::Initialize(argc,argv);

    testDenseBins();

    amrex::Finalize();
}
