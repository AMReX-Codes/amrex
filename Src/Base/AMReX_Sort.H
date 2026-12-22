#ifndef AMREX_SORT_H_
#define AMREX_SORT_H_
#include <AMReX_Config.H>

#include <AMReX_Algorithm.H>
#include <AMReX_Arena.H>
#include <AMReX_Gpu.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_INT.H>

#if defined(AMREX_USE_CUDA)
#  include <cub/cub.cuh>
#elif defined(AMREX_USE_HIP)
#  include <rocprim/rocprim.hpp>
#elif defined(AMREX_USE_SYCL)
// oneDPL ships with oneAPI, so it is used here even without AMREX_USE_ONEDPL.
#  include <oneapi/dpl/execution>
#  include <oneapi/dpl/algorithm>
#endif

#include <algorithm>
#include <climits>
#include <concepts>
#include <cstddef>
#include <functional>
#include <limits>
#include <numeric>
#include <type_traits>
#include <vector>

namespace amrex::Gpu {

/// \cond DOXYGEN_IGNORE
namespace detail {

// 1: radix sort ascending, -1: radix sort descending, 0: comparison sort.
template <typename K, typename Comp>
constexpr int sort_radix_order () noexcept
{
    if constexpr (!std::is_arithmetic_v<K> || std::is_same_v<K,bool>) {
        return 0;
    } else if constexpr (std::is_same_v<Comp,std::less<K>> || std::is_same_v<Comp,std::less<>>) {
        return 1;
    } else if constexpr (std::is_same_v<Comp,std::greater<K>> || std::is_same_v<Comp,std::greater<>>) {
        return -1;
    } else {
        return 0;
    }
}

#ifdef AMREX_USE_GPU

inline void sort_check_size (Long n)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(n <= Long(std::numeric_limits<int>::max()),
                                     "Gpu sort: more than INT_MAX items");
}

#endif

#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)

#if defined(AMREX_USE_CUDA)
template <typename T> using SortDoubleBuffer = cub::DoubleBuffer<T>;
template <typename T> T* current (SortDoubleBuffer<T>& b) { return b.Current(); }
#else
template <typename T> using SortDoubleBuffer = rocprim::double_buffer<T>;
template <typename T> T* current (SortDoubleBuffer<T>& b) { return b.current(); }
#endif

// f(temp, bytes) is called once to query the temporary storage size and
// once to run. Returns after the work on the stream is done.
template <typename F>
void sort_with_temp (F const& f)
{
    std::size_t bytes = 0;
    AMREX_GPU_SAFE_CALL(f(nullptr, bytes));
    void* temp = The_Arena()->alloc(std::max(bytes, std::size_t(1)));
    AMREX_GPU_SAFE_CALL(f(temp, bytes));
    Gpu::streamSynchronize();
    The_Arena()->free(temp);
}

// Copies the result back if it ended up in the alternate buffer.
template <typename T>
void sort_copy_back (T* dst, SortDoubleBuffer<T>& b, Long n)
{
    if (current(b) != dst) {
        Gpu::dtod_memcpy_async(dst, current(b), n*sizeof(T));
    }
}

template <int ORDER, typename K, typename V, typename O>
void radix_sort (K* keys, V* values, Long n, O const* offsets, int nsegs)
{
    constexpr bool with_values = !std::is_void_v<V>;
    using VV = std::conditional_t<with_values, V, char>;
    constexpr int nbits = int(sizeof(K)*CHAR_BIT);
    auto const stream = Gpu::gpuStream();
    auto const nitems = int(n);

    auto* kalt = static_cast<K*>(The_Arena()->alloc(n*sizeof(K)));
    VV* valt = nullptr;
    if constexpr (with_values) {
        valt = static_cast<VV*>(The_Arena()->alloc(n*sizeof(VV)));
    }
    SortDoubleBuffer<K> dk(keys, kalt);
    SortDoubleBuffer<VV> dv(static_cast<VV*>(static_cast<void*>(values)), valt);

    sort_with_temp([&] (void* t, std::size_t& b)
    {
#if defined(AMREX_USE_CUDA)
        if (offsets == nullptr) {
            if constexpr (with_values) {
                if constexpr (ORDER > 0) {
                    return cub::DeviceRadixSort::SortPairs(t, b, dk, dv, nitems, 0, nbits, stream);
                } else {
                    return cub::DeviceRadixSort::SortPairsDescending(t, b, dk, dv, nitems, 0, nbits, stream);
                }
            } else {
                if constexpr (ORDER > 0) {
                    return cub::DeviceRadixSort::SortKeys(t, b, dk, nitems, 0, nbits, stream);
                } else {
                    return cub::DeviceRadixSort::SortKeysDescending(t, b, dk, nitems, 0, nbits, stream);
                }
            }
        } else {
            if constexpr (with_values) {
                if constexpr (ORDER > 0) {
                    return cub::DeviceSegmentedSort::StableSortPairs(t, b, dk, dv, nitems, nsegs,
                                                               offsets, offsets+1, stream);
                } else {
                    return cub::DeviceSegmentedSort::StableSortPairsDescending(t, b, dk, dv, nitems, nsegs,
                                                                         offsets, offsets+1, stream);
                }
            } else {
                if constexpr (ORDER > 0) {
                    return cub::DeviceSegmentedSort::StableSortKeys(t, b, dk, nitems, nsegs,
                                                              offsets, offsets+1, stream);
                } else {
                    return cub::DeviceSegmentedSort::StableSortKeysDescending(t, b, dk, nitems, nsegs,
                                                                        offsets, offsets+1, stream);
                }
            }
        }
#else
        auto const un = static_cast<unsigned int>(nitems);
        auto const us = static_cast<unsigned int>(nsegs);
        auto const ub = static_cast<unsigned int>(nbits);
        if (offsets == nullptr) {
            if constexpr (with_values) {
                if constexpr (ORDER > 0) {
                    return rocprim::radix_sort_pairs(t, b, dk, dv, un, 0u, ub, stream);
                } else {
                    return rocprim::radix_sort_pairs_desc(t, b, dk, dv, un, 0u, ub, stream);
                }
            } else {
                if constexpr (ORDER > 0) {
                    return rocprim::radix_sort_keys(t, b, dk, un, 0u, ub, stream);
                } else {
                    return rocprim::radix_sort_keys_desc(t, b, dk, un, 0u, ub, stream);
                }
            }
        } else {
            if constexpr (with_values) {
                if constexpr (ORDER > 0) {
                    return rocprim::segmented_radix_sort_pairs(t, b, dk, dv, un, us,
                                                               offsets, offsets+1, 0u, ub, stream);
                } else {
                    return rocprim::segmented_radix_sort_pairs_desc(t, b, dk, dv, un, us,
                                                                    offsets, offsets+1, 0u, ub, stream);
                }
            } else {
                if constexpr (ORDER > 0) {
                    return rocprim::segmented_radix_sort_keys(t, b, dk, un, us,
                                                              offsets, offsets+1, 0u, ub, stream);
                } else {
                    return rocprim::segmented_radix_sort_keys_desc(t, b, dk, un, us,
                                                                   offsets, offsets+1, 0u, ub, stream);
                }
            }
        }
#endif
    });

    sort_copy_back(keys, dk, n);
    if constexpr (with_values) {
        sort_copy_back(static_cast<VV*>(static_cast<void*>(values)), dv, n);
    }
    Gpu::streamSynchronize();
    The_Arena()->free(kalt);
    if constexpr (with_values) {
        The_Arena()->free(valt);
    }
    AMREX_GPU_ERROR_CHECK();
}

#endif

#ifdef AMREX_USE_GPU

// Stable comparison sort of the whole range. values may be nullptr if V is void.
template <typename K, typename V, typename Comp>
void comparison_sort (K* keys, V* values, Long n, Comp const& comp)
{
    constexpr bool with_values = !std::is_void_v<V>;
#if defined(AMREX_USE_CUDA)
    sort_with_temp([&] (void* t, std::size_t& b)
    {
        if constexpr (with_values) {
            return cub::DeviceMergeSort::StableSortPairs(t, b, keys, values, n, comp, Gpu::gpuStream());
        } else {
            return cub::DeviceMergeSort::StableSortKeys(t, b, keys, n, comp, Gpu::gpuStream());
        }
    });
#elif defined(AMREX_USE_HIP)
    sort_with_temp([&] (void* t, std::size_t& b)
    {
        if constexpr (with_values) {
            return rocprim::merge_sort(t, b, keys, keys, values, values, std::size_t(n),
                                       comp, Gpu::gpuStream());
        } else {
            return rocprim::merge_sort(t, b, keys, keys, std::size_t(n), comp, Gpu::gpuStream());
        }
    });
#elif defined(AMREX_USE_SYCL)
    auto policy = oneapi::dpl::execution::make_device_policy(Gpu::Device::streamQueue());
    if constexpr (with_values) {
        oneapi::dpl::stable_sort_by_key(policy, keys, keys+n, values, comp);
    } else {
        oneapi::dpl::stable_sort(policy, keys, keys+n, comp);
    }
    Gpu::streamSynchronize();
#elif defined(AMREX_USE_LOOM)
    amrex::ignore_unused(keys, values, n, comp, with_values);
    static_assert(sizeof(K) == 0, "Gpu::sort's comparison sort is not implemented for LOOM");
#endif
    AMREX_GPU_ERROR_CHECK();
}

#if defined(AMREX_USE_HIP) && (HIP_VERSION_MAJOR == 7) && \
    (HIP_VERSION_MINOR >= 2) && (HIP_VERSION_MINOR < 14)

// ROCm 7.2 to 7.13 miscompile rocprim::merge_sort with the (segment, key)
// comparator at -O2 and above. Instead, sort all the keys, then stably by
// segment, then gather.
template <typename K, typename V, typename O, typename Comp>
void segmented_comparison_sort (K* keys, V* values, Long n, O const* offsets, int nsegs,
                                Comp const& comp)
{
    auto const nitems = int(n);
    Gpu::DeviceVector<K> ktmp(nitems);
    Gpu::DeviceVector<int> perm(nitems);
    K* pk = ktmp.data();
    int* pperm = perm.data();
    ParallelFor(nitems, [=] AMREX_GPU_DEVICE (int i) noexcept
    {
        pk[i] = keys[i];
        pperm[i] = i;
    });
    // pk is sorted, and pperm[j] is the original position of pk[j].
    comparison_sort<K,int>(pk, pperm, n, comp);

    Gpu::DeviceVector<int> seg(nitems);
    Gpu::DeviceVector<int> rank(nitems);
    int* pseg = seg.data();
    int* prank = rank.data();
    ParallelFor(nitems, [=] AMREX_GPU_DEVICE (int j) noexcept
    {
        pseg[j] = int(amrex::upper_bound(offsets, offsets+nsegs+1, O(pperm[j])) - offsets) - 1;
        prank[j] = j;
    });
    // Stable, so the order within each segment is kept.
    radix_sort<1>(pseg, prank, n, static_cast<int const*>(nullptr), 0);

    ParallelFor(nitems, [=] AMREX_GPU_DEVICE (int i) noexcept
    {
        keys[i] = pk[prank[i]];
    });
    if constexpr (!std::is_void_v<V>) {
        Gpu::DeviceVector<V> vtmp(nitems);
        V* pv = vtmp.data();
        Gpu::dtod_memcpy_async(pv, values, n*sizeof(V));
        ParallelFor(nitems, [=] AMREX_GPU_DEVICE (int i) noexcept
        {
            values[i] = pv[pperm[prank[i]]];
        });
        Gpu::streamSynchronize();
    } else {
        Gpu::streamSynchronize();
    }
    AMREX_GPU_ERROR_CHECK();
}

#else

// Segmented sort with any comparator: a stable comparison sort of an
// index permutation ordered by (segment, key), followed by a gather.
template <typename K, typename V, typename O, typename Comp>
void segmented_comparison_sort (K* keys, V* values, Long n, O const* offsets, int nsegs,
                                Comp const& comp)
{
    auto const nitems = int(n);
    Gpu::DeviceVector<int> seg(nitems);
    Gpu::DeviceVector<int> perm(nitems);
    int* pseg = seg.data();
    int* pperm = perm.data();
    ParallelFor(nitems, [=] AMREX_GPU_DEVICE (int i) noexcept
    {
        pseg[i] = int(amrex::upper_bound(offsets, offsets+nsegs+1, O(i)) - offsets) - 1;
        pperm[i] = i;
    });

    K const* ckeys = keys;
    comparison_sort<int,void>(pperm, nullptr, n,
        [=] AMREX_GPU_DEVICE (int a, int b) noexcept
        {
            return (pseg[a] < pseg[b]) || ((pseg[a] == pseg[b]) && comp(ckeys[a], ckeys[b]));
        });

    Gpu::DeviceVector<K> ktmp(nitems);
    K* pk = ktmp.data();
    Gpu::dtod_memcpy_async(pk, keys, n*sizeof(K));
    ParallelFor(nitems, [=] AMREX_GPU_DEVICE (int i) noexcept
    {
        keys[i] = pk[pperm[i]];
    });
    if constexpr (!std::is_void_v<V>) {
        Gpu::DeviceVector<V> vtmp(nitems);
        V* pv = vtmp.data();
        Gpu::dtod_memcpy_async(pv, values, n*sizeof(V));
        ParallelFor(nitems, [=] AMREX_GPU_DEVICE (int i) noexcept
        {
            values[i] = pv[pperm[i]];
        });
        Gpu::streamSynchronize();
    } else {
        Gpu::streamSynchronize();
    }
    AMREX_GPU_ERROR_CHECK();
}

#endif

template <typename K, typename V, typename O, typename Comp>
void sort_impl (K* keys, V* values, Long n, O const* offsets, int nsegs, Comp const& comp)
{
    sort_check_size(n);
#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)
    constexpr int order = sort_radix_order<K,Comp>();
#else
    constexpr int order = 0; // oneDPL picks radix sort itself
#endif
    if constexpr (order != 0) {
#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)
        radix_sort<order>(keys, values, n, offsets, nsegs);
#endif
    } else if (offsets) {
        segmented_comparison_sort(keys, values, n, offsets, nsegs, comp);
    } else {
        comparison_sort(keys, values, n, comp);
    }
}

#else

// Sorts keys[0:n) and applies the same permutation to values. The vectors
// are scratch space that can be reused across calls.
template <typename K, typename V, typename Comp>
void host_sort_by_key (K* keys, V* values, Long n, Comp const& comp,
                       std::vector<Long>& perm, std::vector<K>& kt, std::vector<V>& vt)
{
    perm.resize(n);
    std::iota(perm.begin(), perm.end(), Long(0));
    std::stable_sort(perm.begin(), perm.end(),
              [&] (Long a, Long b) { return comp(keys[a], keys[b]); });
    kt.assign(keys, keys+n);
    vt.assign(values, values+n);
    for (Long i = 0; i < n; ++i) {
        keys[i] = kt[perm[i]];
        values[i] = vt[perm[i]];
    }
}

template <typename K, typename V, typename O, typename Comp>
void sort_impl (K* keys, V* values, Long n, O const* offsets, int nsegs, Comp const& comp)
{
    constexpr bool with_values = !std::is_void_v<V>;
    using VV = std::conditional_t<with_values, V, char>;
    if (offsets == nullptr) {
        if constexpr (with_values) {
            std::vector<Long> perm;
            std::vector<K> kt;
            std::vector<VV> vt;
            host_sort_by_key(keys, values, n, comp, perm, kt, vt);
        } else {
            std::stable_sort(keys, keys+n, comp);
        }
        return;
    }
#ifdef AMREX_USE_OMP
#pragma omp parallel if ((nsegs > 1) && !omp_in_parallel())
#endif
    {
        std::vector<Long> perm;
        std::vector<K> kt;
        std::vector<VV> vt;
#ifdef AMREX_USE_OMP
#pragma omp for schedule(dynamic,16)
#endif
        for (int s = 0; s < nsegs; ++s) {
            Long const b = offsets[s];
            Long const len = Long(offsets[s+1]) - b;
            if (len <= 1) { continue; }
            if constexpr (with_values) {
                host_sort_by_key(keys+b, values+b, len, comp, perm, kt, vt);
            } else {
                std::stable_sort(keys+b, keys+b+len, comp);
            }
        }
    }
}

#endif

}
/// \endcond

/**
 * \brief Sort [first, last) in place.
 *
 * With GPU support, the data must be in device-accessible memory, and at
 * most INT_MAX items are supported. The function returns after the sort is
 * done. The sort is stable: equal elements keep their relative order.
 *
 * \param first pointer to the first element
 * \param last  pointer past the last element
 * \param comp  strict weak ordering, callable on the device (e.g.,
 *              std::less<T> (default), std::greater<T>, or a lambda marked
 *              AMREX_GPU_HOST_DEVICE)
 */
template <typename T, typename Comp = std::less<T>>
void sort (T* first, T* last, Comp comp = Comp())
{
    auto const n = Long(last - first);
    if (n <= 1) { return; }
    detail::sort_impl<T,void,int>(first, nullptr, n, nullptr, 0, comp);
}

/**
 * \brief Sort the keys [keys_first, keys_last) in place, and reorder the
 * values starting at values_first in the same way.
 *
 * See Gpu::sort for the requirements.
 *
 * \param keys_first   pointer to the first key
 * \param keys_last    pointer past the last key
 * \param values_first pointer to the first value; there must be as many
 *                     values as keys
 * \param comp         strict weak ordering of the keys (see Gpu::sort)
 */
template <typename K, typename V, typename Comp = std::less<K>>
void sort_by_key (K* keys_first, K* keys_last, V* values_first, Comp comp = Comp())
{
    auto const n = Long(keys_last - keys_first);
    if (n <= 1) { return; }
    detail::sort_impl<K,V,int>(keys_first, values_first, n, nullptr, 0, comp);
}

/**
 * \brief Sort each segment of [first, last) in place.
 *
 * Segment s is [first+offsets[s], first+offsets[s+1]). offsets has nsegs+1
 * nondecreasing entries with offsets[0] = 0 and offsets[nsegs] =
 * last-first. With GPU support, offsets must be in device-accessible
 * memory. See Gpu::sort for the other requirements.
 *
 * \param first   pointer to the first element
 * \param last    pointer past the last element
 * \param offsets segment offsets, nsegs+1 entries
 * \param nsegs   number of segments
 * \param comp    strict weak ordering (see Gpu::sort)
 */
template <typename T, typename O, typename Comp = std::less<T>>
requires std::integral<O>
void segmented_sort (T* first, T* last, O const* offsets, int nsegs, Comp comp = Comp())
{
    auto const n = Long(last - first);
    if (n <= 1 || nsegs <= 0) { return; }
    detail::sort_impl<T,void,O>(first, nullptr, n, offsets, nsegs, comp);
}

/**
 * \brief Sort the keys of each segment in place, and reorder the values
 * starting at values_first in the same way.
 *
 * See Gpu::segmented_sort for the segments and Gpu::sort for the other
 * requirements.
 *
 * \param keys_first   pointer to the first key
 * \param keys_last    pointer past the last key
 * \param values_first pointer to the first value; there must be as many
 *                     values as keys
 * \param offsets      segment offsets, nsegs+1 entries
 * \param nsegs        number of segments
 * \param comp         strict weak ordering of the keys (see Gpu::sort)
 */
template <typename K, typename V, typename O, typename Comp = std::less<K>>
requires std::integral<O>
void segmented_sort_by_key (K* keys_first, K* keys_last, V* values_first,
                            O const* offsets, int nsegs, Comp comp = Comp())
{
    auto const n = Long(keys_last - keys_first);
    if (n <= 1 || nsegs <= 0) { return; }
    detail::sort_impl<K,V,O>(keys_first, values_first, n, offsets, nsegs, comp);
}

/**
 * \brief Sort a PODVector (e.g., Gpu::DeviceVector) in place.
 *
 * \param v    vector to sort
 * \param comp strict weak ordering (see Gpu::sort)
 */
template <typename T, typename A, typename Comp = std::less<T>>
void sort (PODVector<T,A>& v, Comp comp = Comp())
{
    Gpu::sort(v.data(), v.data()+v.size(), comp);
}

/**
 * \brief Sort keys in place and reorder values in the same way.
 *
 * \param keys   keys to sort
 * \param values values to reorder, at least as many as keys
 * \param comp   strict weak ordering of the keys (see Gpu::sort)
 */
template <typename K, typename AK, typename V, typename AV, typename Comp = std::less<K>>
void sort_by_key (PODVector<K,AK>& keys, PODVector<V,AV>& values, Comp comp = Comp())
{
    AMREX_ALWAYS_ASSERT(values.size() >= keys.size());
    Gpu::sort_by_key(keys.data(), keys.data()+keys.size(), values.data(), comp);
}

/**
 * \brief Sort each segment of keys in place.
 *
 * \param keys    keys to sort
 * \param offsets segment offsets, one more entry than the number of
 *                segments (see Gpu::segmented_sort)
 * \param comp    strict weak ordering (see Gpu::sort)
 */
template <typename T, typename A, typename O, typename AO, typename Comp = std::less<T>>
void segmented_sort (PODVector<T,A>& keys, PODVector<O,AO> const& offsets, Comp comp = Comp())
{
    if (offsets.size() < 2) { return; }
    Gpu::segmented_sort(keys.data(), keys.data()+keys.size(), offsets.data(),
                        int(offsets.size()-1), comp);
}

/**
 * \brief Sort the keys of each segment in place and reorder values in the
 * same way.
 *
 * \param keys    keys to sort
 * \param values  values to reorder, at least as many as keys
 * \param offsets segment offsets, one more entry than the number of
 *                segments (see Gpu::segmented_sort)
 * \param comp    strict weak ordering of the keys (see Gpu::sort)
 */
template <typename K, typename AK, typename V, typename AV, typename O, typename AO,
          typename Comp = std::less<K>>
void segmented_sort_by_key (PODVector<K,AK>& keys, PODVector<V,AV>& values,
                            PODVector<O,AO> const& offsets, Comp comp = Comp())
{
    AMREX_ALWAYS_ASSERT(values.size() >= keys.size());
    if (offsets.size() < 2) { return; }
    Gpu::segmented_sort_by_key(keys.data(), keys.data()+keys.size(), values.data(),
                               offsets.data(), int(offsets.size()-1), comp);
}

}

#endif
