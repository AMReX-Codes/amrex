#include <AMReX_Sort.H>

#include <AMReX.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_Print.H>
#include <AMReX_REAL.H>

#include <algorithm>
#include <cstdint>
#include <functional>
#include <numeric>
#include <random>
#include <vector>

using namespace amrex;

namespace {

struct Pt
{
    int a;
    double b;

    AMREX_GPU_HOST_DEVICE
    friend constexpr bool operator< (Pt const& x, Pt const& y) noexcept {
        return (x.b < y.b) || ((x.b == y.b) && (x.a < y.a));
    }
    friend bool operator== (Pt const& x, Pt const& y) noexcept {
        return x.a == y.a && x.b == y.b;
    }
};

std::mt19937_64 rng(42);

template <typename T>
std::vector<T> make_keys (Long n)
{
    std::vector<T> h(n);
    if constexpr (std::is_same_v<T,Pt>) {
        std::uniform_int_distribution<int> di(0, 9);
        std::uniform_real_distribution<double> dr(-1.0, 1.0);
        for (auto& x : h) { x = Pt{.a = di(rng), .b = double(di(rng)) + dr(rng)*0.5}; }
    } else if constexpr (std::is_floating_point_v<T>) {
        std::uniform_real_distribution<T> d(T(-100), T(100));
        for (auto& x : h) { x = d(rng); }
    } else {
        // Few distinct values, so there are many equal keys.
        std::uniform_int_distribution<long long> d(0, 50);
        for (auto& x : h) { x = static_cast<T>(d(rng) * (std::is_signed_v<T> ? -3 : 3)); }
        if (n > 2) { h[0] = std::numeric_limits<T>::max(); h[1] = std::numeric_limits<T>::lowest() + T(1); }
    }
    return h;
}

template <typename T>
Gpu::DeviceVector<T> to_device (std::vector<T> const& h)
{
    Gpu::DeviceVector<T> d(h.size());
    Gpu::copy(Gpu::hostToDevice, h.begin(), h.end(), d.begin());
    return d;
}

template <typename T>
std::vector<T> to_host (Gpu::DeviceVector<T> const& d)
{
    std::vector<T> h(d.size());
    Gpu::copy(Gpu::deviceToHost, d.begin(), d.end(), h.begin());
    return h;
}

// [b,e) of r is ordered by comp and holds the same elements as [b,e) of orig.
template <typename T, typename Comp>
void check_range (std::vector<T> const& r, std::vector<T> const& orig, Long b, Long e,
                  Comp const& comp)
{
    for (Long i = b+1; i < e; ++i) {
        AMREX_ALWAYS_ASSERT(!comp(r[i], r[i-1]));
    }
    std::vector<T> x(r.begin()+b, r.begin()+e);
    std::vector<T> y(orig.begin()+b, orig.begin()+e);
    std::sort(x.begin(), x.end());
    std::sort(y.begin(), y.end());
    AMREX_ALWAYS_ASSERT(x == y);
}

// values were the original positions: each one must point back at its key,
// stay inside [b,e), and be used once. Equal keys keep their order.
template <typename T, typename Comp>
void check_perm (std::vector<T> const& r, std::vector<T> const& orig,
                 std::vector<int> const& v, Long b, Long e, std::vector<char>& used,
                 Comp const& comp)
{
    for (Long i = b; i < e; ++i) {
        int const j = v[i];
        AMREX_ALWAYS_ASSERT(j >= b && j < e && !used[j]);
        used[j] = 1;
        AMREX_ALWAYS_ASSERT(orig[j] == r[i]);
        if (i > b && !comp(r[i-1], r[i])) {
            AMREX_ALWAYS_ASSERT(v[i-1] < j);
        }
    }
}

template <typename T, typename Comp>
void test_sort (Long n, Comp comp)
{
    auto const orig = make_keys<T>(n);
    std::vector<int> iota(n);
    std::iota(iota.begin(), iota.end(), 0);

    auto dk = to_device(orig);
    Gpu::sort(dk, comp);
    check_range(to_host(dk), orig, 0, n, comp);

    dk = to_device(orig);
    auto dv = to_device(iota);
    Gpu::sort_by_key(dk, dv, comp);
    auto const rk = to_host(dk);
    check_range(rk, orig, 0, n, comp);
    std::vector<char> used(n, 0);
    check_perm(rk, orig, to_host(dv), 0, n, used, comp);
}

template <typename O>
std::vector<O> make_offsets (Long n)
{
    // Mostly short segments, some empty, a few long ones.
    std::vector<O> off{0};
    std::uniform_int_distribution<int> d(0, 99);
    Long b = 0;
    while (b < n) {
        int const r = d(rng);
        Long len = (r < 10) ? 0 : ((r < 95) ? r % 9 : 500 + 37*r);
        len = std::min(len, n-b);
        b += len;
        off.push_back(O(b));
    }
    return off;
}

template <typename T, typename O, typename Comp>
void test_segmented (Long n, Comp comp)
{
    auto const orig = make_keys<T>(n);
    auto const off = make_offsets<O>(n);
    std::vector<int> iota(n);
    std::iota(iota.begin(), iota.end(), 0);
    auto const doff = to_device(off);
    auto const nsegs = int(off.size()) - 1;

    auto dk = to_device(orig);
    Gpu::segmented_sort(dk, doff, comp);
    auto rk = to_host(dk);
    for (int s = 0; s < nsegs; ++s) {
        check_range(rk, orig, Long(off[s]), Long(off[s+1]), comp);
    }

    dk = to_device(orig);
    auto dv = to_device(iota);
    Gpu::segmented_sort_by_key(dk, dv, doff, comp);
    rk = to_host(dk);
    auto const rv = to_host(dv);
    std::vector<char> used(n, 0);
    for (int s = 0; s < nsegs; ++s) {
        check_range(rk, orig, Long(off[s]), Long(off[s+1]), comp);
        check_perm(rk, orig, rv, Long(off[s]), Long(off[s+1]), used, comp);
    }
}

// As in WarpX's binary collisions: particle indices grouped by cell
// (DenseBins offsets) are ordered by decreasing weight within each cell.
void test_warpx_like (Long np, bool uniform)
{
    using index_type = unsigned int;
    auto const off = make_offsets<index_type>(np);
    auto const n_cells = int(off.size()) - 1;
    std::vector<index_type> idx(np);
    std::iota(idx.begin(), idx.end(), index_type(0));
    std::shuffle(idx.begin(), idx.end(), rng);
    std::vector<ParticleReal> w(np, ParticleReal(1.5));
    if (!uniform) {
        std::uniform_int_distribution<int> d(1, 4);
        for (auto& x : w) { x = ParticleReal(d(rng)); }
    }
    auto const doff = to_device(off);
    auto const dw = to_device(w);
    auto didx = to_device(idx);

    index_type* indices = didx.data();
    ParticleReal const* pw = dw.data();
    Gpu::DeviceVector<ParticleReal> keys(np);
    ParticleReal* pk = keys.data();
    ParallelFor(index_type(np), [=] AMREX_GPU_DEVICE (index_type j) noexcept
    {
        pk[j] = pw[indices[j]];
    });
    Gpu::segmented_sort_by_key(pk, pk+np, indices, doff.data(), n_cells,
                               std::greater<ParticleReal>{});

    auto const r = to_host(didx);
    for (int c = 0; c < n_cells; ++c) {
        std::vector<index_type> expected(idx.begin()+off[c], idx.begin()+off[c+1]);
        std::stable_sort(expected.begin(), expected.end(),
                         [&] (index_type a, index_type b) { return w[a] > w[b]; });
        AMREX_ALWAYS_ASSERT(std::equal(expected.begin(), expected.end(), r.begin()+off[c]));
    }
}

// As in ERF's ground landings: one segment of n_rays words per face.
void test_erf_like (int nfaces, int n_rays)
{
    Long const n = Long(nfaces) * n_rays;
    std::vector<unsigned int> word(n);
    std::uniform_int_distribution<unsigned int> d(0, 40);
    for (auto& x : word) { x = d(rng); }
    std::vector<int> off(nfaces+1);
    for (int m = 0; m <= nfaces; ++m) { off[m] = m * n_rays; }

    auto dword = to_device(word);
    Gpu::segmented_sort(dword, to_device(off));

    auto const r = to_host(dword);
    for (int m = 0; m < nfaces; ++m) {
        std::sort(word.begin()+off[m], word.begin()+off[m+1]);
    }
    AMREX_ALWAYS_ASSERT(r == word);
}

template <typename T>
void test_type (std::vector<Long> const& sizes)
{
    auto by_abs = [] AMREX_GPU_HOST_DEVICE (T const& x, T const& y) noexcept {
        if constexpr (std::is_unsigned_v<T>) {
            return x < y;
        } else {
            return (x < T(0) ? -x : x) < (y < T(0) ? -y : y);
        }
    };
    for (auto n : sizes) {
        test_sort<T>(n, std::less<T>{});
        test_sort<T>(n, std::greater<>{});
        test_sort<T>(n, by_abs);
        test_segmented<T,int>(n, std::less<T>{});
        test_segmented<T,int>(n, std::greater<T>{});
        test_segmented<T,int>(n, by_abs);
        test_segmented<T,unsigned int>(n, std::less<>{});
        test_segmented<T,Long>(n, std::greater<>{});
    }
}

}

int main (int argc, char* argv[])
{
    amrex::Initialize(argc, argv);
    {
        std::vector<Long> const sizes{0, 1, 2, 3, 1000, (Long(1)<<20) + 7};

        test_type<int>(sizes);
        test_type<unsigned long long>(sizes);
        test_type<float>(sizes);
        test_type<double>(sizes);

        auto by_a = [] AMREX_GPU_HOST_DEVICE (Pt const& x, Pt const& y) noexcept {
            return x.a < y.a;
        };
        for (auto n : sizes) {
            test_sort<Pt>(n, std::less<Pt>{});
            test_sort<Pt>(n, by_a);
            test_segmented<Pt,int>(n, std::less<>{});
            test_segmented<Pt,int>(n, by_a);
        }

        for (auto n : sizes) {
            test_warpx_like(n, true);
            test_warpx_like(n, false);
        }
        test_erf_like(0, 324);
        test_erf_like(1, 1);
        test_erf_like(1000, 324);
        test_erf_like(12945, 324);

        // Raw pointer interface, one segment.
        auto const orig = make_keys<double>(5000);
        auto dk = to_device(orig);
        auto const doff = to_device(std::vector<int>{0, 5000});
        Gpu::segmented_sort(dk.data(), dk.data()+dk.size(), doff.data(), 1);
        check_range(to_host(dk), orig, 0, 5000, std::less<double>{});

        amrex::Print() << "Sort test passed\n";
    }
    amrex::Finalize();
}
