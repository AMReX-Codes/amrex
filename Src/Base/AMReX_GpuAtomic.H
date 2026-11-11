#ifndef AMREX_GPU_ATOMIC_H_
#define AMREX_GPU_ATOMIC_H_
#include <AMReX_Config.H>

#include <AMReX_GpuQualifiers.H>
#include <AMReX_Functional.H>
#include <AMReX_INT.H>

#include <bit>
#include <type_traits>
#include <utility>

#ifdef AMREX_USE_CUDA
#include <cuda/atomic>
#endif

#if defined(AMREX_USE_CUDA) && defined(__CUDA_ARCH__) && (__CUDA_ARCH__ < 600)
#error "AMReX requires CUDA compute capability 6.0 or newer"
#endif

namespace amrex {

namespace Gpu::Atomic {

#if defined(AMREX_USE_LOOM)
// Relaxed device-scope atomics on Loom (AMReX_LoomDevice.H), under the CUDA
// names that the CUDA/HIP code paths below share with LOOM.
using LoomDevice::atomicAdd;
using LoomDevice::atomicMin;
using LoomDevice::atomicMax;
using LoomDevice::atomicExch;
using LoomDevice::atomicCAS;
using LoomDevice::atomicAnd;
using LoomDevice::atomicOr;
#endif

// For Add, Min and Max, we support int, unsigned int, long, unsigned long long, float and double.
// The result of Min and Max is unspecified if any input is NaN, and so is
// the sign of a zero result.
// For Multiply and Divide, we support generic types provided they are the same size as int or unsigned long long
// and have *= and /= operators.
// For LogicalOr and LogicalAnd, the data type is int.
// For Exch and CAS, the data type is generic.
// All these functions are non-atomic in host code!!!
// If one needs them to be atomic in host code, use HostDevice::Atomic::*.
// If we add more types for atomicAdd, we also need to update HasAtomicAdd in AMReX_TypeTraits.H.

/// \cond DOXYGEN_IGNORE
namespace detail {

    // Relaxed atomic load with device scope, for memory that other threads
    // may change in the same kernel. A plain load there may return a stale
    // cached value.
    template <typename T>
    AMREX_GPU_DEVICE AMREX_FORCE_INLINE
    T load_relaxed (T const* const p) noexcept
    {
#if defined(__SYCL_DEVICE_ONLY__)
        sycl::atomic_ref<T, sycl::memory_order::relaxed, sycl::memory_scope::device,
                         sycl::access::address_space::global_space> a{*const_cast<T*>(p)};
        return a.load();
#elif defined(AMREX_USE_LOOM)
        return LoomDevice::loadRelaxed(p);
#elif defined(AMREX_USE_HIP)
        return __hip_atomic_load(p, __ATOMIC_RELAXED, __HIP_MEMORY_SCOPE_AGENT);
#elif defined(AMREX_USE_CUDA)
        cuda::atomic_ref<T, cuda::thread_scope_device> a{*const_cast<T*>(p)};
        return a.load(cuda::memory_order_relaxed);
#else
        return *p;
#endif
    }

#ifdef AMREX_USE_SYCL

    // Min (IS_MIN) or Max of float or double with a compare-and-swap loop.
    // The swap is skipped if it would not change the stored value.
    template <bool IS_MIN, typename T>
    AMREX_GPU_DEVICE AMREX_FORCE_INLINE
    T atomic_fp_min_max (T* const m, T const value) noexcept
    {
#if defined(__SYCL_DEVICE_ONLY__)
        using I = std::conditional_t<sizeof(T) == 4, int, unsigned long long>;
        constexpr auto mo = sycl::memory_order::relaxed;
        constexpr auto ms = sycl::memory_scope::device;
        constexpr auto as = sycl::access::address_space::global_space;
        sycl::atomic_ref<I,mo,ms,as> a{*reinterpret_cast<I*>(m)};
        I old_I = a.load();
        I const new_I = sycl::bit_cast<I>(value);
        T old;
        do {
            old = sycl::bit_cast<T>(old_I);
            if (IS_MIN ? !(value < old) : !(value > old)) { break; }
        } while (! a.compare_exchange_strong(old_I, new_I));
        return old;
#else
        T const old = *m;
        if (IS_MIN ? (value < old) : (value > old)) { *m = value; }
        return old;
#endif
    }

    template <typename R, typename Int, typename F>
    AMREX_GPU_DEVICE AMREX_FORCE_INLINE
    R atomic_op (R* const address, R const val, F const f) noexcept
    {
#if defined(__SYCL_DEVICE_ONLY__)
        constexpr auto mo = sycl::memory_order::relaxed;
        constexpr auto ms = sycl::memory_scope::device;
        constexpr auto as = sycl::access::address_space::global_space;
        static_assert(sizeof(R) == sizeof(Int), "sizeof R != sizeof Int");
        Int* const add_as_I = reinterpret_cast<Int*>(address);
        sycl::atomic_ref<Int,mo,ms,as> a{*add_as_I};
        Int old_I = a.load(), new_I;
        do {
            R const new_R = f(*(reinterpret_cast<R const*>(&old_I)), val);
            new_I = *(reinterpret_cast<Int const*>(&new_R));
        } while (! a.compare_exchange_strong(old_I, new_I));
        return *(reinterpret_cast<R const*>(&old_I));
#else
        R old = *address;
        *address = f(*address, val);
        return old;
#endif
    }

    template <typename R, typename Int, typename Op, typename Cond>
    AMREX_GPU_DEVICE AMREX_FORCE_INLINE
    bool atomic_op_if (R* const address, R const val, Op&& op, Cond&& cond) noexcept
    {
#if defined(__SYCL_DEVICE_ONLY__)
        constexpr auto mo = sycl::memory_order::relaxed;
        constexpr auto ms = sycl::memory_scope::device;
        constexpr auto as = sycl::access::address_space::global_space;
        static_assert(sizeof(R) == sizeof(Int), "sizeof R != sizeof Int");
        Int* const add_as_I = reinterpret_cast<Int*>(address);
        sycl::atomic_ref<Int,mo,ms,as> a{*add_as_I};
        Int old_I = a.load(), new_I;
        bool test_success;
        do {
            R const tmp = op(*(reinterpret_cast<R const*>(&old_I)), val);
            new_I = *(reinterpret_cast<Int const*>(&tmp));
            test_success = cond(tmp);
        } while (test_success && ! a.compare_exchange_strong(old_I, new_I));
        return test_success;
#else
        R old = *address;
        R const tmp = op(*(reinterpret_cast<R const*>(&old)), val);
        if (cond(tmp)) {
            *address = tmp;
            return true;
        } else {
            return false;
        }
#endif
    }

#elif defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP) || defined(AMREX_USE_LOOM)

    // Min (IS_MIN) or Max of float or double with one integer atomic.
    // Sign bit clear: the values order like signed ints. Sign bit set: the
    // reverse order of unsigned ints. NaNs are ordered by their bit pattern.
    // The atomic is skipped if it would not change the stored value.
    template <bool IS_MIN, typename T>
    AMREX_GPU_DEVICE AMREX_FORCE_INLINE
    T atomic_fp_min_max (T* const m, T const value) noexcept
    {
        using I = std::conditional_t<sizeof(T) == 4, int, long long>;
        using U = std::make_unsigned_t<I>;
        I iv;
#if defined(AMREX_USE_LOOM)
        iv = std::bit_cast<I>(value);
#else
        if constexpr (sizeof(T) == 4) {
            iv = __float_as_int(value);
        } else {
            iv = __double_as_longlong(value);
        }
#endif
        I old = load_relaxed(reinterpret_cast<I const*>(m));
        if (iv >= 0) {
            auto* im = reinterpret_cast<I*>(m);
            if constexpr (IS_MIN) {
                if (iv < old) { old = atomicMin(im, iv); }
            } else {
                if (iv > old) { old = atomicMax(im, iv); }
            }
        } else {
            auto* um = reinterpret_cast<U*>(m);
            auto const uv = static_cast<U>(iv);
            auto const uold = static_cast<U>(old);
            if constexpr (IS_MIN) {
                if (uv > uold) { old = static_cast<I>(atomicMax(um, uv)); }
            } else {
                if (uv < uold) { old = static_cast<I>(atomicMin(um, uv)); }
            }
        }
#if defined(AMREX_USE_LOOM)
        return std::bit_cast<T>(old);
#else
        if constexpr (sizeof(T) == 4) {
            return __int_as_float(old);
        } else {
            return __longlong_as_double(old);
        }
#endif
    }

    template <typename R, typename Int, typename F>
    AMREX_GPU_DEVICE AMREX_FORCE_INLINE
    R atomic_op (R* const address, R const val, F const f) noexcept
    {
        static_assert(sizeof(R) == sizeof(Int), "sizeof R != sizeof Int");
        Int* const add_as_I = reinterpret_cast<Int*>(address);
        Int old_I = load_relaxed(add_as_I), assumed_I;
        do {
            assumed_I = old_I;
            R const new_R = f(*(reinterpret_cast<R const*>(&assumed_I)), val);
            old_I = atomicCAS(add_as_I, assumed_I, *(reinterpret_cast<Int const*>(&new_R)));
        } while (assumed_I != old_I);
        return *(reinterpret_cast<R const*>(&old_I));
    }

    template <typename R, typename Int, typename Op, typename Cond>
    AMREX_GPU_DEVICE AMREX_FORCE_INLINE
    bool atomic_op_if (R* const address, R const val, Op&& op, Cond&& cond) noexcept
    {
        static_assert(sizeof(R) == sizeof(Int), "sizeof R != sizeof Int");
        Int* const add_as_I = reinterpret_cast<Int*>(address);
        Int old_I = load_relaxed(add_as_I), assumed_I;
        bool test_success;
        do {
            assumed_I = old_I;
            R const new_R = op(*(reinterpret_cast<R const*>(&assumed_I)), val);
            test_success = cond(new_R);
            if (test_success) {
                old_I = atomicCAS(add_as_I, assumed_I, *(reinterpret_cast<Int const*>(&new_R)));
            }
        } while (test_success && assumed_I != old_I);
        return test_success;
    }

#endif

}
/// \endcond

////////////////////////////////////////////////////////////////////////
//  Add
////////////////////////////////////////////////////////////////////////

#ifdef AMREX_USE_GPU

#ifdef AMREX_USE_SYCL
    template<class T, sycl::access::address_space AS = sycl::access::address_space::global_space>
#else
    template<class T>
#endif
    AMREX_GPU_DEVICE AMREX_FORCE_INLINE
    T Add_device (T* const sum, T const value) noexcept
    {
#if defined(__SYCL_DEVICE_ONLY__)
        constexpr auto mo = sycl::memory_order::relaxed;
        constexpr auto ms = sycl::memory_scope::device;
        sycl::atomic_ref<T,mo,ms,AS> a{*sum};
        return a.fetch_add(value);
#else
        AMREX_IF_ON_DEVICE(( return atomicAdd(sum, value); ))
        AMREX_IF_ON_HOST((
            amrex::ignore_unused(sum, value);
            return T(); // should never get here, but have to return something
        ))
#endif
    }

#if defined(AMREX_USE_HIP) && defined(__gfx90a__)
    // https://github.com/ROCm-Developer-Tools/hipamd/blob/rocm-4.5.x/include/hip/amd_detail/amd_hip_unsafe_atomics.h
    AMREX_GPU_DEVICE AMREX_FORCE_INLINE
    float Add_device (float* const sum, float const value) noexcept
    {
        return unsafeAtomicAdd(sum, value);
    }

    AMREX_GPU_DEVICE AMREX_FORCE_INLINE
    double Add_device (double* const sum, double const value) noexcept
    {
        return unsafeAtomicAdd(sum, value);
    }
#endif

#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)

    AMREX_GPU_DEVICE AMREX_FORCE_INLINE
    Long Add_device (Long* const sum, Long const value) noexcept
    {
#ifdef AMREX_USE_HIP
        return __hip_atomic_fetch_add(sum, value, __ATOMIC_RELAXED, __HIP_MEMORY_SCOPE_AGENT);
#else
        // No 64-bit signed overload. Two's complement makes the unsigned add
        // bitwise identical.
        static_assert(sizeof(Long) == sizeof(unsigned long long));
        return static_cast<Long>(atomicAdd(reinterpret_cast<unsigned long long*>(sum),
                                           static_cast<unsigned long long>(value)));
#endif
    }

#endif

#endif

#ifdef AMREX_USE_SYCL
    template<class T, sycl::access::address_space AS = sycl::access::address_space::global_space>
#else
    template<class T>
#endif
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    T Add (T* sum, T value) noexcept
    {
#ifdef AMREX_USE_SYCL
        AMREX_IF_ON_DEVICE((return Add_device<T,AS>(sum, value);))
#else
        AMREX_IF_ON_DEVICE((return Add_device(sum, value);))
#endif
        AMREX_IF_ON_HOST((
            auto old = *sum;
            *sum += value;
            return old;
        ))
    }

////////////////////////////////////////////////////////////////////////
//  If
////////////////////////////////////////////////////////////////////////

#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP) || defined(AMREX_USE_SYCL) || defined(AMREX_USE_LOOM)
    template <typename T, typename Op, typename Cond>
    requires (sizeof(T) == sizeof(unsigned int))
    AMREX_GPU_DEVICE AMREX_FORCE_INLINE
    bool If_device (T* const sum, T const value, Op&& op, Cond&& cond) noexcept
    {
        return detail::atomic_op_if<T, unsigned int>(sum, value,
                   std::forward<Op>(op), std::forward<Cond>(cond));
    }

    template <typename T, typename Op, typename Cond>
    requires (sizeof(T) == sizeof(unsigned long long))
    AMREX_GPU_DEVICE AMREX_FORCE_INLINE
    bool If_device (T* const sum, T const value, Op&& op, Cond&& cond) noexcept
    {
        return detail::atomic_op_if<T, unsigned long long>(sum, value,
                   std::forward<Op>(op), std::forward<Cond>(cond));
    }
#endif

/**
*  \brief Conditionally perform an atomic operation.
*
*  Atomically updates the result at "add" with "value" using "op",
*  but only if "cond" is true.
*
* \tparam T the type pointed to by add
* \tparam Op callable that takes two T argument and combines them
* \tparam Cond callable that takes a "T" a returns whether to do the update
*
* \param add address to atomically update
* \param value value to combine
* \param op callable specifying the operation to use to combine *add and value
* \param cond callable specifying the condition to test on first.
*        The value passed in to the cond function is the would-be combined value
**/
    template<class T, class Op, class Cond>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    bool If (T* const add, T const value, Op&& op, Cond&& cond) noexcept
    {
        AMREX_IF_ON_DEVICE((
            return If_device(add, value, std::forward<Op>(op), std::forward<Cond>(cond));
        ))
        AMREX_IF_ON_HOST((
            T old = *add;
            T const tmp = std::forward<Op>(op)(old, value);
            if (std::forward<Cond>(cond)(tmp)) {
                *add = tmp;
                return true;
            } else {
                return false;
            }
        ))
    }

////////////////////////////////////////////////////////////////////////
//  AddNoRet
////////////////////////////////////////////////////////////////////////

#ifdef AMREX_USE_SYCL
    template<class T, sycl::access::address_space AS = sycl::access::address_space::global_space>
#else
    template<class T>
#endif
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void AddNoRet (T* sum, T value) noexcept
    {
#if defined(__SYCL_DEVICE_ONLY__)
        Add_device<T,AS>(sum, value);
#else
        AMREX_IF_ON_DEVICE((Add_device(sum, value);))
        AMREX_IF_ON_HOST((*sum += value;))
#endif
    }

////////////////////////////////////////////////////////////////////////
//  Min
////////////////////////////////////////////////////////////////////////

#ifdef AMREX_USE_GPU

    template<class T>
    AMREX_GPU_DEVICE AMREX_FORCE_INLINE
    T Min_device (T* const m, T const value) noexcept
    {
#if defined(__SYCL_DEVICE_ONLY__)
        constexpr auto mo = sycl::memory_order::relaxed;
        constexpr auto ms = sycl::memory_scope::device;
        constexpr auto as = sycl::access::address_space::global_space;
        sycl::atomic_ref<T,mo,ms,as> a{*m};
        T const old = a.load();
        return (value < old) ? a.fetch_min(value) : old;
#else
        AMREX_IF_ON_DEVICE((
            T const old = detail::load_relaxed(m);
            return (value < old) ? atomicMin(m, value) : old;
        ))
        AMREX_IF_ON_HOST((
            amrex::ignore_unused(m,value);
            return T(); // should never get here, but have to return something
        ))
#endif
    }

    AMREX_GPU_DEVICE AMREX_FORCE_INLINE
    float Min_device (float* const m, float const value) noexcept
    {
        return detail::atomic_fp_min_max<true>(m, value);
    }

    AMREX_GPU_DEVICE AMREX_FORCE_INLINE
    double Min_device (double* const m, double const value) noexcept
    {
        return detail::atomic_fp_min_max<true>(m, value);
    }

#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)

    AMREX_GPU_DEVICE AMREX_FORCE_INLINE
    Long Min_device (Long* const m, Long const value) noexcept
    {
        Long const old = detail::load_relaxed(m);
        if (!(value < old)) { return old; }
#ifdef AMREX_USE_HIP
        return __hip_atomic_fetch_min(m, value, __ATOMIC_RELAXED, __HIP_MEMORY_SCOPE_AGENT);
#else
        static_assert(sizeof(Long) == sizeof(long long));
        return static_cast<Long>(atomicMin(reinterpret_cast<long long*>(m),
                                           static_cast<long long>(value)));
#endif
    }

#endif

#endif

    template<class T>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    T Min (T* const m, T const value) noexcept
    {
        AMREX_IF_ON_DEVICE((
            return Min_device(m, value);
        ))
        AMREX_IF_ON_HOST((
            auto const old = *m;
            *m = (*m) < value ? (*m) : value;
            return old;
        ))
    }

////////////////////////////////////////////////////////////////////////
//  Max
////////////////////////////////////////////////////////////////////////

#ifdef AMREX_USE_GPU

    template<class T>
    AMREX_GPU_DEVICE AMREX_FORCE_INLINE
    T Max_device (T* const m, T const value) noexcept
    {
#if defined(__SYCL_DEVICE_ONLY__)
        constexpr auto mo = sycl::memory_order::relaxed;
        constexpr auto ms = sycl::memory_scope::device;
        constexpr auto as = sycl::access::address_space::global_space;
        sycl::atomic_ref<T,mo,ms,as> a{*m};
        T const old = a.load();
        return (value > old) ? a.fetch_max(value) : old;
#else
        AMREX_IF_ON_DEVICE((
            T const old = detail::load_relaxed(m);
            return (value > old) ? atomicMax(m, value) : old;
        ))
        AMREX_IF_ON_HOST((
            amrex::ignore_unused(m,value);
            return T(); // should never get here, but have to return something
        ))
#endif
    }

    AMREX_GPU_DEVICE AMREX_FORCE_INLINE
    float Max_device (float* const m, float const value) noexcept
    {
        return detail::atomic_fp_min_max<false>(m, value);
    }

    AMREX_GPU_DEVICE AMREX_FORCE_INLINE
    double Max_device (double* const m, double const value) noexcept
    {
        return detail::atomic_fp_min_max<false>(m, value);
    }

#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)

    AMREX_GPU_DEVICE AMREX_FORCE_INLINE
    Long Max_device (Long* const m, Long const value) noexcept
    {
        Long const old = detail::load_relaxed(m);
        if (!(value > old)) { return old; }
#ifdef AMREX_USE_HIP
        return __hip_atomic_fetch_max(m, value, __ATOMIC_RELAXED, __HIP_MEMORY_SCOPE_AGENT);
#else
        static_assert(sizeof(Long) == sizeof(long long));
        return static_cast<Long>(atomicMax(reinterpret_cast<long long*>(m),
                                           static_cast<long long>(value)));
#endif
    }

#endif

#endif

    template<class T>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    T Max (T* const m, T const value) noexcept
    {
        AMREX_IF_ON_DEVICE((
            return Max_device(m, value);
        ))
        AMREX_IF_ON_HOST((
            auto const old = *m;
            *m = (*m) > value ? (*m) : value;
            return old;
        ))
    }

////////////////////////////////////////////////////////////////////////
//  LogicalOr
////////////////////////////////////////////////////////////////////////

    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    int LogicalOr (int* const m, int const value) noexcept
    {
#if defined(__SYCL_DEVICE_ONLY__)
        constexpr auto mo = sycl::memory_order::relaxed;
        constexpr auto ms = sycl::memory_scope::device;
        constexpr auto as = sycl::access::address_space::global_space;
        sycl::atomic_ref<int,mo,ms,as> a{*m};
        return a.fetch_or(value);
#else
        AMREX_IF_ON_DEVICE((
            return atomicOr(m, value);
        ))
        AMREX_IF_ON_HOST((
            int const old = *m;
            *m = (*m) || value;
            return old;
        ))
#endif
    }

////////////////////////////////////////////////////////////////////////
//  LogicalAnd
////////////////////////////////////////////////////////////////////////

    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    int LogicalAnd (int* const m, int const value) noexcept
    {
#if defined(__SYCL_DEVICE_ONLY__)
        constexpr auto mo = sycl::memory_order::relaxed;
        constexpr auto ms = sycl::memory_scope::device;
        constexpr auto as = sycl::access::address_space::global_space;
        sycl::atomic_ref<int,mo,ms,as> a{*m};
        return a.fetch_and(value ? ~0x0 : 0);
#else
        AMREX_IF_ON_DEVICE((
            return atomicAnd(m, value ? ~0x0 : 0);
        ))
        AMREX_IF_ON_HOST((
            int const old = *m;
            *m = (*m) && value;
            return old;
        ))
#endif
    }

////////////////////////////////////////////////////////////////////////
//  Exch
////////////////////////////////////////////////////////////////////////

    template <typename T>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    T Exch (T* address, T val) noexcept
    {
#if defined(__SYCL_DEVICE_ONLY__)
        constexpr auto mo = sycl::memory_order::relaxed;
        constexpr auto ms = sycl::memory_scope::device;
        constexpr auto as = sycl::access::address_space::global_space;
        sycl::atomic_ref<T,mo,ms,as> a{*address};
        return a.exchange(val);
#else
        AMREX_IF_ON_DEVICE((
            return atomicExch(address, val);
        ))
        AMREX_IF_ON_HOST((
            auto const old = *address;
            *address = val;
            return old;
        ))
#endif
    }

////////////////////////////////////////////////////////////////////////
//  CAS
////////////////////////////////////////////////////////////////////////

    template <typename T>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    T CAS (T* const address, T compare, T const val) noexcept
    {           // cannot be T const compare because of compare_exchange_strong
#if defined(__SYCL_DEVICE_ONLY__)
        constexpr auto mo = sycl::memory_order::relaxed;
        constexpr auto ms = sycl::memory_scope::device;
        constexpr auto as = sycl::access::address_space::global_space;
        sycl::atomic_ref<T,mo,ms,as> a{*address};
        a.compare_exchange_strong(compare, val);
        return compare;
#else
        AMREX_IF_ON_DEVICE((
            return atomicCAS(address, compare, val);
        ))
        AMREX_IF_ON_HOST((
            auto const old = *address;
            *address = (old == compare ? val : old);
            return old;
        ))
#endif
    }

////////////////////////////////////////////////////////////////////////
//  Multiply
////////////////////////////////////////////////////////////////////////

#ifdef AMREX_USE_GPU

    template <typename T>
    requires (sizeof(T) == sizeof(int))
    AMREX_GPU_DEVICE AMREX_FORCE_INLINE
    T Multiply_device (T* const prod, T const value) noexcept
    {
        return detail::atomic_op<T, int>(prod,value,amrex::Multiplies<T>());
    }

    template <typename T>
    requires (sizeof(T) == sizeof(unsigned long long))
    AMREX_GPU_DEVICE AMREX_FORCE_INLINE
    T Multiply_device (T* const prod, T const value) noexcept
    {
        return detail::atomic_op<T, unsigned long long>(prod,value,amrex::Multiplies<T>());
    }

#endif

    template<class T>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    T Multiply (T* const prod, T const value) noexcept
    {
        AMREX_IF_ON_DEVICE((
            return Multiply_device(prod, value);
        ))
        AMREX_IF_ON_HOST((
            auto const old = *prod;
            *prod *= value;
            return old;
        ))
    }

////////////////////////////////////////////////////////////////////////
//  Divide
////////////////////////////////////////////////////////////////////////

#ifdef AMREX_USE_GPU

    template <typename T>
    requires (sizeof(T) == sizeof(int))
    AMREX_GPU_DEVICE AMREX_FORCE_INLINE
    T Divide_device (T* const quot, T const value) noexcept
    {
        return detail::atomic_op<T, int>(quot,value,amrex::Divides<T>());
    }

    template <typename T>
    requires (sizeof(T) == sizeof(unsigned long long))
    AMREX_GPU_DEVICE AMREX_FORCE_INLINE
    T Divide_device (T* const quot, T const value) noexcept
    {
        return detail::atomic_op<T, unsigned long long>(quot,value,amrex::Divides<T>());
    }

#endif

    template<class T>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    T Divide (T* const quot, T const value) noexcept
    {
        AMREX_IF_ON_DEVICE((
            return Divide_device(quot, value);
        ))
        AMREX_IF_ON_HOST((
            auto const old = *quot;
            *quot /= value;
            return old;
        ))
    }
}

namespace HostDevice::Atomic {

    template <class T>
    AMREX_FORCE_INLINE
    void Add_Host (T* const sum, T const value) noexcept
    {
#ifdef AMREX_USE_OMP
#pragma omp atomic update
#endif
        *sum += value;
    }

    template <class T>
    AMREX_FORCE_INLINE
    T FetchAdd_Host (T* const sum, T const value) noexcept
    {
        T old;
#ifdef AMREX_USE_OMP
#pragma omp atomic capture
#endif
        {
            old = *sum;
            *sum += value;
        }
        return old;
    }

    template <class T>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void Add (T* const sum, T const value) noexcept
    {
        AMREX_IF_ON_DEVICE((Gpu::Atomic::AddNoRet(sum,value);))
        AMREX_IF_ON_HOST((Add_Host(sum,value);))
    }

    template <class T>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    T FetchAdd (T* const sum, T const value) noexcept
    {
        AMREX_IF_ON_DEVICE((return Gpu::Atomic::Add(sum,value);))
        AMREX_IF_ON_HOST((return FetchAdd_Host(sum,value);))
    }

}

#ifdef AMREX_USE_GPU
// functors
namespace Gpu {
    template <typename T>
    struct AtomicAdd
    {
        AMREX_GPU_DEVICE void operator() (T* const dest, T const source) noexcept {
            Gpu::Atomic::AddNoRet(dest, source);
        }
    };

    template <typename T>
    struct AtomicMin
    {
        AMREX_GPU_DEVICE void operator() (T* const dest, T const source) noexcept {
            Gpu::Atomic::Min(dest, source);
        }
    };

    template <typename T>
    struct AtomicMax
    {
        AMREX_GPU_DEVICE void operator() (T* const dest, T const source) noexcept {
            Gpu::Atomic::Max(dest, source);
        }
    };

    template <typename T>
    struct AtomicLogicalAnd
    {
        AMREX_GPU_DEVICE void operator() (T* const dest, T const source) noexcept {
            Gpu::Atomic::LogicalAnd(dest, source);
        }
    };

    template <typename T>
    struct AtomicLogicalOr
    {
        AMREX_GPU_DEVICE void operator() (T* const dest, T const source) noexcept {
            Gpu::Atomic::LogicalOr(dest, source);
        }
    };
}
#endif

}
#endif
