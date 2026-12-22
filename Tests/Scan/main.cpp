#include <AMReX_Scan.H>

#include <AMReX.H>
#include <AMReX_GpuContainers.H>

#include <cstdint>
#include <limits>
#include <type_traits>

using namespace amrex;

namespace {

template <typename T, typename N, typename Type>
void test_scan (N n, Type type)
{
    Gpu::DeviceVector<T> result(n, T(-1));
    auto* p = result.data();
    T total = Scan::PrefixSum<T>(n,
        [=] AMREX_GPU_DEVICE (N i) -> T {
            AMREX_ALWAYS_ASSERT(Long(i) >= 0 && Long(i) < Long(n));
            return T(i % 3 + 1);
        },
        [=] AMREX_GPU_DEVICE (N i, T value) {
            AMREX_ALWAYS_ASSERT(Long(i) >= 0 && Long(i) < Long(n));
            p[i] = value;
        }, type);

    Vector<T> host(n);
    Gpu::copy(Gpu::deviceToHost, result.begin(), result.end(), host.begin());
    T expected = 0;
    for (int i = 0; i < int(n); ++i) {
        if constexpr (std::is_same_v<Type, Scan::Type::Inclusive>) {
            expected += T(i % 3 + 1);
        }
        AMREX_ALWAYS_ASSERT(host[i] == expected);
        if constexpr (std::is_same_v<Type, Scan::Type::Exclusive>) {
            expected += T(i % 3 + 1);
        }
    }
    AMREX_ALWAYS_ASSERT(total == expected);
}

template <typename N>
void test_index_type ()
{
    // Narrow indices reach the overflow boundary with small allocations.
    for (N n : {N(0), N(1), N(255), N(3072),
                N(std::numeric_limits<N>::max()-100), std::numeric_limits<N>::max()}) {
        test_scan<int>(n, Scan::Type::inclusive);
        test_scan<int>(n, Scan::Type::exclusive);
    }
}

template <typename T>
void test_value_type ()
{
    // Large enough for hundreds of GPU blocks. Long and double take the
    // two-word block status in the SYCL single-pass scan.
    for (int n : {3073, 1000000}) {
        test_scan<T>(n, Scan::Type::inclusive);
        test_scan<T>(n, Scan::Type::exclusive);
    }
}

}

int main (int argc, char* argv[])
{
    amrex::Initialize(argc, argv);
    test_index_type<std::int16_t>();
    test_index_type<std::uint16_t>();
    test_value_type<int>();
    test_value_type<Long>();
    test_value_type<double>();
    amrex::Finalize();
}
