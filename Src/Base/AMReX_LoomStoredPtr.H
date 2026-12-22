#ifndef AMREX_LOOM_STORED_PTR_H_
#define AMREX_LOOM_STORED_PTR_H_
#include <AMReX_Config.H>

// Pointers that kernels load from memory, for AMReX_GPU_BACKEND=LOOM.

#ifdef AMREX_USE_LOOM

#include <AMReX_GpuQualifiers.H>
#include <AMReX_INT.H>

#include <cstdint>
#include <type_traits>

namespace amrex {

namespace LoomDevice {

// Turn an address into a pointer to |bytes| accessible bytes. Device only.
// AMReX_LoomLibrary.loom defines them, and every compile links it into the
// device code. The suffix is the alignment that the caller guarantees.
[[loom::symbol("amrex.resolve_address.align1")]]
unsigned char* resolve_address_align1 (unsigned long long address, long bytes);
[[loom::symbol("amrex.resolve_address.align4")]]
unsigned char* resolve_address_align4 (unsigned long long address, long bytes);
[[loom::symbol("amrex.resolve_address.align8")]]
unsigned char* resolve_address_align8 (unsigned long long address, long bytes);

}

namespace Gpu {

/**
 * \brief A pointer to global memory that is itself kept in memory.
 *
 * Loom compiles kernels that receive pointers as arguments, but not kernels
 * that load a T* from memory. A table of pointers that kernels read holds
 * StoredPtr<T> instead. It has the size and the bits of a T*, and host code
 * may use it like one. Device code reaches one element at a time: p[i] is a
 * T&, and &p[i] is valid for that element only.
 */
template <typename T>
struct StoredPtr
{
    unsigned long long m_address;

    StoredPtr () = default;

    //! Host only: kernels cannot turn a pointer into an address.
    StoredPtr (T* p) noexcept  // NOLINT(google-explicit-constructor)
        : m_address(reinterpret_cast<std::uintptr_t>(p)) {}

    [[nodiscard]] AMREX_LOOM_DEVICE_INLINE T& operator[] (Long i) const noexcept
    {
        AMREX_IF_ON_DEVICE((
            const unsigned long long address = m_address
                + static_cast<unsigned long long>(i * static_cast<Long>(sizeof(T)));
            if constexpr (alignof(T) >= 8) {
                return *reinterpret_cast<T*>(
                    LoomDevice::resolve_address_align8(address, sizeof(T)));
            } else if constexpr (alignof(T) >= 4) {
                return *reinterpret_cast<T*>(
                    LoomDevice::resolve_address_align4(address, sizeof(T)));
            } else {
                return *reinterpret_cast<T*>(
                    LoomDevice::resolve_address_align1(address, sizeof(T)));
            }
        ))
        AMREX_IF_ON_HOST((
            return reinterpret_cast<T*>(static_cast<std::uintptr_t>(m_address))[i];
        ))
    }

    [[nodiscard]] AMREX_LOOM_DEVICE_INLINE explicit operator bool () const noexcept
    {
        return m_address != 0;
    }

    [[nodiscard]] AMREX_LOOM_DEVICE_INLINE friend bool
    operator== (StoredPtr const& a, StoredPtr const& b) noexcept
    {
        return a.m_address == b.m_address;
    }

    [[nodiscard]] AMREX_LOOM_DEVICE_INLINE friend bool
    operator!= (StoredPtr const& a, StoredPtr const& b) noexcept
    {
        return a.m_address != b.m_address;
    }
};

static_assert(sizeof(StoredPtr<double>) == sizeof(double*) &&
              std::is_trivially_copyable_v<StoredPtr<double>>);

}

}

#endif

#endif
