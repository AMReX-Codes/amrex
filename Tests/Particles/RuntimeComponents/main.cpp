// Kernels that reach a particle tile's runtime components: copyParticles,
// swapParticle, packParticleData and unpackParticleData. They load each
// component's pointer from a table in device memory.

#include <AMReX.H>
#include <AMReX_Gpu.H>
#include <AMReX_ParticleTile.H>
#include <AMReX_ParticleTransformation.H>
#include <AMReX_Print.H>
#include <AMReX_Vector.H>

#include <algorithm>

using namespace amrex;

namespace {

constexpr int nreal = 3;  // runtime components
constexpr int nint = 2;
constexpr int np = 1000;

using PType = Particle<1,1>;
using Tile = ParticleTile<PType, 2, 1>;

ParticleReal real_value (int comp, int i) { return ParticleReal(1000*comp) + ParticleReal(0.5)*ParticleReal(i); }
int int_value (int comp, int i) { return 100000*(comp+1) + i; }

template <typename V, typename F>
void fill (V& v, F const& f)
{
    Vector<typename V::value_type> h(v.size());
    for (int i = 0; i < int(h.size()); ++i) { h[i] = f(i); }
    Gpu::copy(Gpu::hostToDevice, h.begin(), h.end(), v.begin());
}

// Number of elements of v that differ from f.
template <typename V, typename F>
int mismatches (V const& v, F const& f)
{
    Vector<typename V::value_type> h(v.size());
    Gpu::copy(Gpu::deviceToHost, v.begin(), v.end(), h.begin());
    int bad = 0;
    for (int i = 0; i < int(h.size()); ++i) { if (h[i] != f(i)) { ++bad; } }
    return bad;
}

PType particle (int i)
{
    PType p;
    p.id() = i + 1;
    p.cpu() = 0;
    for (int d = 0; d < AMREX_SPACEDIM; ++d) { p.pos(d) = ParticleReal(i + d); }
    p.rdata(0) = ParticleReal(2*i);
    p.idata(0) = 3*i;
    return p;
}

void define (Tile& tile, int n)
{
    tile.define(nreal, nint, nullptr, nullptr, The_Arena());
    tile.resize(n);
}

// Set particle i of the tile to particle map(i) of the reference data, or to
// zeros if map(i) is negative.
template <typename M>
void init (Tile& tile, M const& map)
{
    fill(tile.GetArrayOfStructs()(), [&] (int i) { return particle(std::max(map(i),-1)); });
    auto& soa = tile.GetStructOfArrays();
    for (int c = 0; c < 2 + nreal; ++c) {
        fill(soa.GetRealData(c), [&] (int i) { return map(i) < 0 ? ParticleReal(0) : real_value(c, map(i)); });
    }
    for (int c = 0; c < 1 + nint; ++c) {
        fill(soa.GetIntData(c), [&] (int i) { return map(i) < 0 ? 0 : int_value(c, map(i)); });
    }
}

template <typename M>
void check (Tile const& tile, M const& map, char const* what)
{
    int bad = 0;
    auto const& soa = tile.GetStructOfArrays();
    for (int c = 0; c < 2 + nreal; ++c) {
        bad += mismatches(soa.GetRealData(c), [&] (int i) { return map(i) < 0 ? ParticleReal(0) : real_value(c, map(i)); });
    }
    for (int c = 0; c < 1 + nint; ++c) {
        bad += mismatches(soa.GetIntData(c), [&] (int i) { return map(i) < 0 ? 0 : int_value(c, map(i)); });
    }
    Vector<PType> h(tile.size());
    auto const& aos = tile.GetArrayOfStructs()();
    Gpu::copy(Gpu::deviceToHost, aos.begin(), aos.end(), h.begin());
    for (int i = 0; i < int(h.size()); ++i) {
        PType const p = particle(std::max(map(i),-1));
        bool same = h[i].id() == p.id() && h[i].cpu() == p.cpu() && h[i].rdata(0) == p.rdata(0) && h[i].idata(0) == p.idata(0);
        for (int d = 0; d < AMREX_SPACEDIM; ++d) { same = same && h[i].pos(d) == p.pos(d); }
        if (!same) { ++bad; }
    }
    amrex::Print() << what << ": " << bad << " mismatches\n";
    AMREX_ALWAYS_ASSERT(bad == 0);
}

void test ()
{
    auto const same = [] (int i) { return i; };
    auto const none = [] (int) { return -1; };

    Tile a;
    define(a, np);
    init(a, same);

    {   // Copy the middle of a into b, away from both ends.
        Tile b;
        define(b, np);
        init(b, none);
        copyParticles(b, a, 100, 7, 500);
        check(b, [] (int i) { return (i >= 7 && i < 507) ? i - 7 + 100 : -1; }, "copyParticles");
    }
    {   // Reverse the particles in place.
        Tile b;
        define(b, np);
        init(b, same);
        auto const ptd = b.getParticleTileData();
        ParallelFor(np/2, [=] AMREX_GPU_DEVICE (int i) { swapParticle(ptd, ptd, i, np-1-i); });
        Gpu::streamSynchronize();
        check(b, [] (int i) { return np-1-i; }, "swapParticle");
    }
    {   // Change a local copy of each particle through its accessors.
        Tile b;
        define(b, np);
        init(b, same);
        auto const ptd = b.getParticleTileData();
        ParallelFor(np, [=] AMREX_GPU_DEVICE (int i) {
            PType p = ptd.m_aos[np-1-i];
            if (p.id().is_valid()) {
                for (int d = 0; d < AMREX_SPACEDIM; ++d) { p.pos(d) += ParticleReal(2*i - (np-1)); }
                for (int c = 0; c < 1; ++c) {
                    p.rdata(c) += ParticleReal(2*(2*i - (np-1)));
                    p.idata(c) += 3*(2*i - (np-1));
                }
                p.id() = i + 1;
            }
            ptd.m_aos[np-1-i] = p;
        });
        Gpu::streamSynchronize();
        // Particle np-1-i now holds particle i's data: reverse the components to match.
        ParallelFor(np/2, [=] AMREX_GPU_DEVICE (int i) {
            int const j = np-1-i;
            for (int c = 0; c < 2; ++c) { amrex::Swap(ptd.m_rdata[c][i], ptd.m_rdata[c][j]); }
            for (int c = 0; c < nreal; ++c) { amrex::Swap(ptd.m_runtime_rdata[c][i], ptd.m_runtime_rdata[c][j]); }
            for (int c = 0; c < 1; ++c) { amrex::Swap(ptd.m_idata[c][i], ptd.m_idata[c][j]); }
            for (int c = 0; c < nint; ++c) { amrex::Swap(ptd.m_runtime_idata[c][i], ptd.m_runtime_idata[c][j]); }
        });
        Gpu::streamSynchronize();
        check(b, [] (int i) { return np-1-i; }, "local particle copies");
    }
    for (int skew : {0, 1}) {   // Pack every component, then unpack in reverse order.
        Gpu::DeviceVector<int> comm_real(AMREX_SPACEDIM + 1 + 2 + nreal, 1);
        Gpu::DeviceVector<int> comm_int(2 + 1 + 1 + nint, 1);
        int const* cr = comm_real.data();
        int const* ci = comm_int.data();
        Long const stride = Long(sizeof(PType) + (2+nreal)*sizeof(ParticleReal) + (1+nint)*sizeof(int)) + skew;
        Gpu::DeviceVector<char> buffer(np*stride);
        char* buf = buffer.data();
        auto const src = a.getConstParticleTileData();
        ParallelFor(np, [=] AMREX_GPU_DEVICE (int i) { src.packParticleData(buf, i, i*stride, cr, ci); });
        Tile b;
        define(b, np);
        init(b, none);
        auto const dst = b.getParticleTileData();
        ParallelFor(np, [=] AMREX_GPU_DEVICE (int i) { dst.unpackParticleData(buf, i*stride, np-1-i, cr, ci); });
        Gpu::streamSynchronize();
        check(b, [] (int i) { return np-1-i; }, skew ? "pack/unpack, unaligned" : "pack/unpack");
    }
}

}

int main (int argc, char* argv[])
{
    amrex::Initialize(argc, argv);
    test();
    amrex::Finalize();
}
