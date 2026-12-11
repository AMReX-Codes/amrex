#ifndef AMREX_CSR_H_
#define AMREX_CSR_H_
#include <AMReX_Config.H>

#include <AMReX_Gpu.H>
#include <AMReX_INT.H>
#include <AMReX_OpenMP.H>

#if defined(AMREX_USE_CUDA)
#include <cub/cub.cuh> // for Clang
#endif

#ifdef AMREX_USE_SYCL
#  include <AMReX_Reduce.H>
#  include <mkl_version.h>
#  include <oneapi/mkl/spblas.hpp>
#endif

#include <algorithm>
#include <concepts>
#include <climits>
#include <type_traits>

namespace amrex {

/**
 * \file AMReX_CSR.H
 *
 * CSR containers and helper utilities shared by sparse solvers that rely on
 * compressed-sparse-row storage.
 */

/**
 * \brief Lightweight non-owning CSR view that can point to host or device buffers.
 *
 * The template parameter \p T controls constness of the value array; the
 * column/row arrays follow suit. \p Index is the type of both the column
 * indices and the row offsets.
 */
template <typename T, typename Index = Long>
struct CsrView {
    using index_type = Index;
    using CI = std::conditional_t<std::is_const_v<T>, Index const, Index>;
    T* AMREX_RESTRICT mat = nullptr;
    CI* AMREX_RESTRICT col_index = nullptr;
    CI* AMREX_RESTRICT row_offset = nullptr;
    Long nnz = 0;
    Long nrows = 0;
};

/**
 * \brief Owning CSR container backed by AMReX resizable vectors.
 *
 * @tparam T Value type stored in the matrix.
 * @tparam V Vector-like container template (e.g., PODVector, Gpu::DeviceVector).
 * @tparam Index Index type of both the column indices and the row offsets.
 */
template <typename T, template <typename> class V, typename Index = Long>
struct CSR {
    using index_type = Index;
    V<T> mat;
    V<Index> col_index;
    V<Index> row_offset;
    Long nnz = 0;

    //! Number of logical rows represented by the CSR offset array.
    [[nodiscard]] Long nrows () const {
        return row_offset.empty() ? Long(0) : Long(row_offset.size())-1;
    }

    /**
     * \brief Resize the storage to accommodate \p num_rows and \p num_non_zeros entries.
     *
     * Value/column arrays are resized to the specified nonzero count and row
     * offsets to `num_rows+1`. Like `std::vector::resize`, existing entries
     * up to the new size are kept; new entries are uninitialized.
     *
     * \param num_rows       Row count.
     * \param num_non_zeros  Number of nonzeros.
     */
    void resize (Long num_rows, Long num_non_zeros) {
        mat.resize(num_non_zeros);
        col_index.resize(num_non_zeros);
        row_offset.resize(num_rows+1);
        nnz = num_non_zeros;
    }

    //! Mutable view of the underlying buffers.
    CsrView<T,Index> view () {
        return CsrView<T,Index>{mat.data(), col_index.data(), row_offset.data(),
                                nnz, Long(row_offset.size())-1};
    }

    //! Const view of the underlying buffers.
    [[nodiscard]] CsrView<T const,Index> view () const {
        return CsrView<T const,Index>{.mat = mat.data(),
                                      .col_index = col_index.data(),
                                      .row_offset = row_offset.data(),
                                      .nnz = nnz,
                                      .nrows = Long(row_offset.size())-1};
    }

    //! Convenience alias for view() const.
    [[nodiscard]] CsrView<T const,Index> const_view () const {
        return CsrView<T const,Index>{mat.data(), col_index.data(), row_offset.data(),
                                      nnz, Long(row_offset.size())-1};
    }

    /**
     * \brief Sort each row by column index. Uses GPU acceleration when possible.
     */
    void sort ();

    /**
     * \brief Host-only fallback that sorts column indices row by row.
     */
    void sort_on_host ();
};

template <typename C, typename T, template<typename> class AD, template<typename> class AS,
          typename Index>
requires (std::same_as<C,Gpu::HostToDevice> ||
          std::same_as<C,Gpu::DeviceToHost> ||
          std::same_as<C,Gpu::DeviceToDevice>)
/**
 * \brief Copy CSR buffers between memory spaces asynchronously.
 *
 * \param c   Copy policy describing the direction (HostToDevice, etc.).
 * \param dst Destination CSR that will be resized and filled.
 * \param src Source CSR whose buffers are copied verbatim.
 */
void duplicateCSR (C c, CSR<T,AD,Index>& dst, CSR<T,AS,Index> const& src)
{
    dst.mat.resize(src.mat.size());
    dst.col_index.resize(src.col_index.size());
    dst.row_offset.resize(src.row_offset.size());
    Gpu::copyAsync(c,
                   src.mat.begin(),
                   src.mat.end(),
                   dst.mat.begin());
    Gpu::copyAsync(c,
                   src.col_index.begin(),
                   src.col_index.end(),
                   dst.col_index.begin());
    Gpu::copyAsync(c,
                   src.row_offset.begin(),
                   src.row_offset.end(),
                   dst.row_offset.begin());
    dst.nnz = src.nnz;
}

template <typename T, template <typename> class V, typename Index>
void CSR<T,V,Index>::sort ()
{
    if (nnz <= 0) { return; }

#ifdef AMREX_USE_GPU

    // The function is synchronous. If that is no longer the case, we might
    // need to update SpMatrix::define.

#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)

    constexpr int nthreads = 256;
    constexpr int nwarps_per_block = nthreads / Gpu::Device::warp_size;

    AMREX_ALWAYS_ASSERT((nrows()+nwarps_per_block-1) < Long(std::numeric_limits<int>::max()));

    auto nr = int(nrows());
    int nblocks = (nr + nwarps_per_block-1) / nwarps_per_block;
    auto const& stream = Gpu::gpuStream();

#else

    AMREX_ALWAYS_ASSERT(nrows() < Long(std::numeric_limits<int>::max()));

    auto nr = int(nrows());

#endif

    auto* pmat = mat.data();
    auto* pcol = col_index.data();
    auto* prow = row_offset.data();

    // Short rows (the common case on fine AMG levels): one thread per row,
    // insertion sort in registers. Longer rows are left to the backend-specific
    // code below. All kernels skip rows that are already sorted.
    // The cap keeps the per-thread arrays at ~256 bytes for wide value types.
    constexpr int SHORT_ROW = std::clamp(int(256/(sizeof(Index)+sizeof(T))), 4, 16);
    ParallelFor(nr, [=] AMREX_GPU_DEVICE (int r) noexcept
    {
        Long const b = prow[r];
        int const len = int(prow[r+1] - b);
        if (len <= 1 || len > SHORT_ROW) { return; }
        Index keys[SHORT_ROW];
        bool sorted = true;
        for (int i = 0; i < len; ++i) {
            keys[i] = pcol[b+i];
            if (i > 0) { sorted = sorted && (keys[i-1] <= keys[i]); }
        }
        if (sorted) { return; }
        T vals[SHORT_ROW];
        for (int i = 0; i < len; ++i) {
            vals[i] = pmat[b+i];
        }
        for (int i = 1; i < len; ++i) {
            Index const k = keys[i];
            T const v = vals[i];
            int j = i - 1;
            while (j >= 0 && keys[j] > k) {
                keys[j+1] = keys[j];
                vals[j+1] = vals[j];
                --j;
            }
            keys[j+1] = k;
            vals[j+1] = v;
        }
        for (int i = 0; i < len; ++i) {
            pcol[b+i] = keys[i];
            pmat[b+i] = vals[i];
        }
    });

#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)

    Gpu::Buffer<int> needs_fallback({0});
    auto* d_needs_fallback = needs_fallback.data();

    amrex::launch_global<nthreads><<<nblocks, nthreads, 0, stream>>>
        ([=] AMREX_GPU_DEVICE () noexcept
    {
        int wid = int(threadIdx.x)/Gpu::Device::warp_size;
        int r = int(blockIdx.x)*nwarps_per_block + wid;
        if (r >= nr) return;

        Long const b = prow[r];
        Long const e = prow[r+1];
        auto const len = int(e - b);

        if (len <= 1) return;

        int lane = int(threadIdx.x) - wid * Gpu::Device::warp_size;

        bool sorted = true;
        for (Long i = lane + 1; i < len; i += Gpu::Device::warp_size) {
            sorted = sorted && (pcol[b+i-1] <= pcol[b+i]);
        }
#if defined(AMREX_USE_CUDA)
        if (__all_sync(0xffffffff, sorted)) { return; }
#else
        if (__all(sorted)) { return; }
#endif

        constexpr int ITEMS_PER_THREAD = AMREX_HIP_OR_CUDA(2,4);
        constexpr int ITEMS_PER_WARP = Gpu::Device::warp_size * ITEMS_PER_THREAD;

        if (len <= ITEMS_PER_WARP)
        {
#if defined(AMREX_USE_CUDA)
            using WarpSort = cub::WarpMergeSort<Index, ITEMS_PER_THREAD, Gpu::Device::warp_size, T>;
            __shared__ typename WarpSort::TempStorage temp_storage[nwarps_per_block];
#elif defined(AMREX_USE_HIP)
            using WarpSort = rocprim::warp_sort<Index, Gpu::Device::warp_size, T>;
            __shared__ typename WarpSort::storage_type temp_storage[nwarps_per_block];
#endif

            Index keys[ITEMS_PER_THREAD];
            T values[ITEMS_PER_THREAD];

            #pragma unroll
            for (int i = 0; i < ITEMS_PER_THREAD; ++i) {
                int idx = lane * ITEMS_PER_THREAD + i;
                if (idx < len) {
                    keys[i] = pcol[b + idx];
                    values[i] = pmat[b + idx];
                } else {
                    keys[i] = std::numeric_limits<Index>::max();
                    values[i] = T{};
                }
            }

            AMREX_HIP_OR_CUDA(
                WarpSort{}.sort(keys, values, temp_storage[wid]),
                WarpSort(temp_storage[wid]).Sort(
                    keys, values, [](Index x, Index y) {return x < y;}));

            #pragma unroll
            for (int i = 0; i < ITEMS_PER_THREAD; ++i) {
                int idx = lane * ITEMS_PER_THREAD + i;
                if (idx < len) {
                    pcol[b + idx] = keys[i];
                    pmat[b + idx] = values[i];
                }
            }
        } else {
            if (lane == 0) {
                Gpu::Atomic::AddNoRet(d_needs_fallback, 1);
            }
        }
    });

    auto* h_needs_fallback = needs_fallback.copyToHost();

    if (*h_needs_fallback)
    {
        // The item count of the segmented sort below is 32-bit.
        AMREX_ALWAYS_ASSERT(nnz < Long(std::numeric_limits<int>::max()));

        V<Index> col_index_out(col_index.size());
        V<T> mat_out(mat.size());
        auto* d_col_out = col_index_out.data();
        auto* d_val_out = mat_out.data();

        std::size_t temp_bytes = 0;

        AMREX_GPU_SAFE_CALL(AMREX_HIP_OR_CUDA(
                                rocprim::segmented_radix_sort_pairs,
                                cub::DeviceSegmentedRadixSort::SortPairs)
                            (nullptr, temp_bytes, pcol, d_col_out, pmat, d_val_out,
                             nnz, nr, prow, prow+1, 0, int(sizeof(Index)*CHAR_BIT),
                             stream));

        auto* d_temp = (void*) The_Arena()->alloc(temp_bytes);

        AMREX_GPU_SAFE_CALL(AMREX_HIP_OR_CUDA(
                                rocprim::segmented_radix_sort_pairs,
                                cub::DeviceSegmentedRadixSort::SortPairs)
                            (d_temp, temp_bytes, pcol, d_col_out, pmat, d_val_out,
                             nnz, nr, prow, prow+1, 0, int(sizeof(Index)*CHAR_BIT),
                             stream));

        std::swap(col_index, col_index_out);
        std::swap(mat, mat_out);

        Gpu::streamSynchronize();
        The_Arena()->free(d_temp);
    }

    // let's test both by print matrix out to see if it's sorted.

    AMREX_GPU_ERROR_CHECK();

#elif defined(AMREX_USE_SYCL)

    Gpu::Buffer<int> needs_fallback({0});
    auto* d_needs_fallback = needs_fallback.data();

    ParallelFor(nr, [=] AMREX_GPU_DEVICE (int r) noexcept
    {
        Long const b = prow[r];
        Long const e = prow[r+1];
        if (e - b <= SHORT_ROW) { return; }
        for (Long i = b+1; i < e; ++i) {
            if (pcol[i-1] > pcol[i]) {
                Gpu::Atomic::AddNoRet(d_needs_fallback, 1);
                return;
            }
        }
    });

    auto* h_needs_fallback = needs_fallback.copyToHost();

    if (*h_needs_fallback)
    {
        // Longer unsorted rows: let oneMKL sort the whole matrix on the device.
        Long const ncols = 1 + Long(Reduce::Max<Index>(nnz, pcol));
        auto& q = Gpu::Device::streamQueue();
        oneapi::mkl::sparse::matrix_handle_t handle{};
        oneapi::mkl::sparse::init_matrix_handle(&handle);
#if defined(INTEL_MKL_VERSION) && (INTEL_MKL_VERSION < 20250300)
        oneapi::mkl::sparse::set_csr_data(q, handle, Index(nr), Index(ncols),
                                          oneapi::mkl::index_base::zero, prow, pcol, pmat);
#else
        oneapi::mkl::sparse::set_csr_data(q, handle, Index(nr), Index(ncols), Index(nnz),
                                          oneapi::mkl::index_base::zero, prow, pcol, pmat);
#endif
        oneapi::mkl::sparse::sort_matrix(q, handle, {}).wait();
        oneapi::mkl::sparse::release_matrix_handle(q, &handle).wait();
    }

    Gpu::streamSynchronize();

#endif

#else

    sort_on_host();

#endif
}

template <typename T, template <typename> class V, typename Index>
void CSR<T,V,Index>::sort_on_host ()
{
    if (nnz <= 0) { return; }

    constexpr int SMALL = 128;

    Long nr = nrows();

#ifdef AMREX_USE_OMP
#pragma omp parallel
#endif
    {
        V<Index> lcols;
        V<T> lvals;
        V<int> perm;

        Index scols[SMALL];
        T svals[SMALL];

#ifdef AMREX_USE_OMP
#pragma omp for
#endif
        for (Long r = 0; r < nr; ++r) {
            Long const b = row_offset[r  ];
            Long const e = row_offset[r+1];
            auto const len = int(e - b);

            if (len <= 1) { continue; }

            bool sorted = true;
            for (int i = 1; i < len; ++i) {
                if (col_index[b+i-1] > col_index[b+i]) {
                    sorted = false;
                    break;
                }
            }
            if (sorted) { continue; }

            if (len <= SMALL) {
                // Insertion sort using arrays on stack
                for (int i = 0; i < len; ++i) {
                    scols[i] = col_index[b+i];
                    svals[i] = mat      [b+i];
                }
                for (int i = 1; i < len; ++i) {
                    auto c = scols[i];
                    auto v = svals[i];
                    auto j = i;
                    while (j > 0 && scols[j-1] > c) {
                        scols[j] = scols[j-1];
                        svals[j] = svals[j-1];
                        --j;
                    }
                    scols[j] = c;
                    svals[j] = v;
                }
                for (int i = 0; i < len; ++i) {
                    col_index[b+i] = scols[i];
                    mat      [b+i] = svals[i];
                }
            } else {
                lcols.resize(len);
                lvals.resize(len);
                perm.resize(len);

                for (int i = 0; i < len; ++i) {
                    lcols[i] = col_index[b+i];
                    lvals[i] = mat      [b+i];
                    perm [i] = i;
                }

                std::ranges::sort(perm,
                                  [&] (int i0, int i1) {
                                      return lcols[i0] < lcols[i1];
                                  });

                for (int out = 0; out < len; ++out) {
                    auto const in = perm[out];
                    col_index[b+out] = lcols[in];
                    mat      [b+out] = lvals[in];
                }
            }
        }
    }
}

// CsrIndex is a helper class for cuSPARSE, because many cuSparse functions
// such as cusparseSpGEMM do not support 64-bit integers.
template <typename Index, template <typename> class V>
struct CsrIndex
{
    V<Index> col_index;
    V<Index> row_offset;

    template <typename T, typename J>
    void copyFrom (CsrView<T,J> const& csr)
    {
        AMREX_ALWAYS_ASSERT(csr.nnz < Long(std::numeric_limits<Index>::max()) &&
                            csr.nrows < Long(std::numeric_limits<Index>::max()));

        col_index.resize(csr.nnz);
        row_offset.resize(csr.nrows+1);

        auto N = static_cast<Index>(std::max(col_index.size(), row_offset.size()));
        auto lnnz = static_cast<Index>(col_index.size());
        auto lnro = static_cast<Index>(row_offset.size());
        auto* col_dst = col_index.data();
        auto* row_dst = row_offset.data();
        auto const* col_src = csr.col_index;
        auto const* row_src = csr.row_offset;
        ParallelFor(N, [=] AMREX_GPU_DEVICE (Index i)
        {
            if (i < lnnz) { col_dst[i] = static_cast<Index>(col_src[i]); }
            if (i < lnro) { row_dst[i] = static_cast<Index>(row_src[i]); }
        });
    }

    template <typename T, typename J>
    void copyTo (CsrView<T,J> const& csr) const
    {
        static_assert(!std::is_const_v<T>);
        auto N = static_cast<Index>(std::max(col_index.size(), row_offset.size()));
        auto lnnz = static_cast<Index>(col_index.size());
        auto lnro = static_cast<Index>(row_offset.size());
        auto const* col_src = col_index.data();
        auto const* row_src = row_offset.data();
        auto* col_dst = csr.col_index;
        auto* row_dst = csr.row_offset;
        ParallelFor(N, [=] AMREX_GPU_DEVICE (Index i)
        {
            if (i < lnnz) { col_dst[i] = static_cast<J>(col_src[i]); }
            if (i < lnro) { row_dst[i] = static_cast<J>(row_src[i]); }
        });
    }

    template <typename T, template <typename> class U, typename J>
    void copyTo (CSR<T,U,J>& csr) const
    {
        copyTo(csr.view());
    }
};

}

#endif
