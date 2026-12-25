// Benchmark for ParticleContainer::Redistribute().
//
// Particles start uniformly in a periodic domain and move by a random distance of up to
// move_cells cells per direction before each Redistribute(), so that many of them change
// their tile, box or process. Prints the time per Redistribute() (maximum over processes).
//
// Run with the default inputs, or override on the command line, e.g.
//   ./main3d.gnu.MPI.OMP.ex inputs npart=4000000 max_grid_size=32 move_cells=1

#include <AMReX.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Particles.H>
#include <AMReX_Print.H>
#include <AMReX_Random.H>

#include <algorithm>
#include <cstring>
#include <vector>

using namespace amrex;

namespace
{

// ImpactX-like particles: positions and 5 more real components, all in SoA
using PC = ParticleContainerPureSoA<8, 0>;

void move (PC& pc, Real move_cells)
{
    auto const dx = pc.Geom(0).CellSizeArray();
    for (int lev = 0; lev <= pc.finestLevel(); ++lev) {
        for (auto& kv : pc.GetParticles(lev)) {
            auto& ptile = kv.second;
            auto ptd = ptile.getParticleTileData();
            ParallelForRNG(ptile.numParticles(),
            [=] AMREX_GPU_DEVICE (int i, RandomEngine const& engine)
            {
                for (int d = 0; d < AMREX_SPACEDIM; ++d) {
                    Real const r = Real(2.0) * Random(engine) - Real(1.0);
                    ptd.pos(d, i) += ParticleReal(r * move_cells * dx[d]);
                }
            });
        }
    }
    Gpu::streamSynchronize();
}

} // namespace

int main (int argc, char* argv[])
{
    amrex::Initialize(argc, argv);
    {
        ParmParse pp;
        int ncell = 64;
        int max_grid_size = 64;
        Long npart = 1000000;
        Real move_cells = 4.0;
        int nwarmup = 2;
        int nrepeat = 10;
        pp.query("ncell", ncell);
        pp.query("max_grid_size", max_grid_size);
        pp.query("npart", npart);
        pp.query("move_cells", move_cells);
        pp.query("nwarmup", nwarmup);
        pp.query("nrepeat", nrepeat);

        Box const domain(IntVect(0), IntVect(ncell - 1));
        RealBox const real_box({AMREX_D_DECL(Real(-1.0), Real(-1.0), Real(-1.0))},
                               {AMREX_D_DECL(Real( 1.0), Real( 1.0), Real( 1.0))});
        Array<int, AMREX_SPACEDIM> const is_per{AMREX_D_DECL(1, 1, 1)};
        Geometry const geom(domain, real_box, CoordSys::cartesian, is_per);
        BoxArray ba(domain);
        ba.maxSize(max_grid_size);
        DistributionMapping const dm(ba);

        PC pc(geom, dm, ba);
        PC::ParticleInitData const pdata = {};
        pc.InitRandom(npart, 451, pdata, false, real_box);

        Long const np_total = pc.TotalNumberOfParticles();
        int num_tiles = 0;
        for (MFIter mfi = pc.MakeMFIter(0); mfi.isValid(); ++mfi) { ++num_tiles; }
        ParallelDescriptor::ReduceIntSum(num_tiles);

        amrex::Print() << "Redistribute benchmark: " << np_total << " particles, "
                       << ba.size() << " boxes, " << num_tiles << " tiles, "
                       << ParallelDescriptor::NProcs() << " processes, "
                       << OpenMP::get_max_threads() << " threads, move_cells="
                       << move_cells << "\n";

        std::vector<double> times;
        for (int it = 0; it < nwarmup + nrepeat; ++it) {
            move(pc, move_cells);
            ParallelDescriptor::Barrier();
            double const t0 = amrex::second();
            pc.Redistribute();
            Gpu::streamSynchronize();
            double dt = amrex::second() - t0;
            ParallelDescriptor::ReduceRealMax(dt);
            if (it >= nwarmup) { times.push_back(dt); }
        }

        AMREX_ALWAYS_ASSERT(pc.TotalNumberOfParticles() == np_total);
        AMREX_ALWAYS_ASSERT(pc.OK());

        // order-dependent checksum of the particles in each tile, to compare versions
        unsigned long long checksum = 0;
        for (auto const& kv : pc.GetParticles(0)) {
            // the particle data may be in device memory
            auto const& soa = kv.second.GetStructOfArrays();
            auto const np = kv.second.numParticles();
            Vector<uint64_t> idcpu(np);
            Gpu::copy(Gpu::deviceToHost, soa.GetIdCPUData().begin(),
                      soa.GetIdCPUData().begin() + np, idcpu.begin());
            Vector<Vector<ParticleReal>> pos(AMREX_SPACEDIM, Vector<ParticleReal>(np));
            for (int d = 0; d < AMREX_SPACEDIM; ++d) {
                Gpu::copy(Gpu::deviceToHost, soa.GetRealData(d).begin(),
                          soa.GetRealData(d).begin() + np, pos[d].begin());
            }
            for (int i = 0; i < np; ++i) {
                unsigned long long h = idcpu[i];
                for (int d = 0; d < AMREX_SPACEDIM; ++d) {
                    double const x = pos[d][i];
                    unsigned long long xb = 0;
                    std::memcpy(&xb, &x, sizeof(double));
                    h = h * 1099511628211ULL ^ xb;
                }
                checksum = checksum * 31 + h + 97 * static_cast<unsigned long long>(kv.first.first)
                         + 7919 * static_cast<unsigned long long>(kv.first.second) + i;
            }
        }
        amrex::AllPrint() << "checksum on process " << ParallelDescriptor::MyProc() << ": "
                          << checksum << "\n";

        std::sort(times.begin(), times.end());
        if (!times.empty()) {
            amrex::Print() << "Redistribute: min " << times.front() * 1.e3 << " ms, median "
                           << times[times.size() / 2] * 1.e3 << " ms\n";
        }
    }
    amrex::Finalize();
}
