
#ifndef BL_FABARRAY_H
#define BL_FABARRAY_H
#include <AMReX_Config.H>

#include <AMReX_BLassert.H>
#include <AMReX_Array.H>
#include <AMReX_Vector.H>
#include <AMReX_Box.H>
#include <AMReX.H>
#include <AMReX_BoxArray.H>
#include <AMReX_BoxDomain.H>
#include <AMReX_FabFactory.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_GpuComplex.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Utility.H>
#include <AMReX_ccse-mpi.H>
#include <AMReX_BLProfiler.H>
#include <AMReX_Periodicity.H>
#include <AMReX_Print.H>
#include <AMReX_FabArrayBase.H>
#include <AMReX_MFIter.H>
#include <AMReX_MakeType.H>
#include <AMReX_TypeTraits.H>
#include <AMReX_Concepts.H>
#include <AMReX_LayoutData.H>
#include <AMReX_BaseFab.H>
#include <AMReX_BaseFabUtility.H>
#include <AMReX_MFParallelFor.H>
#include <AMReX_TagParallelFor.H>
#include <AMReX_ParReduce.H>

#include <AMReX_Gpu.H>

/**
 * \file AMReX_FabArray.H
 * \brief Distributed container of FAB objects plus copy and fill utilities.
 */

#ifdef AMREX_USE_EB
#include <AMReX_EBFabFactory.H>
#endif

#ifdef AMREX_USE_OMP
#include <omp.h>
#endif

#include <algorithm>
#include <cstring>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <utility>
#include <set>
#include <string>
#include <vector>

namespace amrex {

template <typename T>
requires (!BaseFabType<T>)
Long nBytesOwned (T const&) noexcept { return 0; }

template <typename T>
Long nBytesOwned (BaseFab<T> const& fab) noexcept { return fab.nBytesOwned(); }

/**
 * \brief FabArray memory allocation information
 */
struct MFInfo {
    // alloc: allocate memory or not
    bool    alloc = true;
    bool    alloc_single_chunk = FabArrayBase::getAllocSingleChunk();
    Arena*  arena = nullptr;
    Vector<std::string> tags;

    //! Control whether FAB storage is allocated when the FabArray is defined.
    MFInfo& SetAlloc (bool a) noexcept { alloc = a; return *this; }

    //! Control whether eligible FABs use one contiguous allocation.
    MFInfo& SetAllocSingleChunk (bool a) noexcept { alloc_single_chunk = a; return *this; }

    //! Select the Arena used for FAB storage.
    MFInfo& SetArena (Arena* ar) noexcept { arena = ar; return *this; }

    //! Terminate a variadic SetTag() call.
    MFInfo& SetTag () noexcept { return *this; }

    //! Append memory-usage tag \p t.
    MFInfo& SetTag (const char* t) noexcept {
        tags.emplace_back(t);
        return *this;
    }

    //! Append memory-usage tag \p t.
    MFInfo& SetTag (const std::string& t) noexcept {
        tags.emplace_back(t);
        return *this;
    }

    //! Append one or more memory-usage tags.
    template <typename T, typename... Ts>
    MFInfo& SetTag (T&& t, Ts&&... ts) noexcept {
        tags.emplace_back(std::forward<T>(t));
        return SetTag(std::forward<Ts>(ts)...);
    }
};

struct TheFaArenaDeleter {
    using pointer = char*;
    void operator()(pointer p) const noexcept {
        The_Comms_Arena()->free(p);
    }
};
using TheFaArenaPointer = std::unique_ptr<char, TheFaArenaDeleter>;

#if defined(AMREX_USE_MPI) && defined(AMREX_USE_GPU)
#define AMREX_FB_UNPACK_ON_ARRIVAL 1

//! Cached message layout and kernel tags of the unpack-on-arrival
//! FillBoundary path for one (FB, BUF, ncomp). See AMReX_FBUnpackOnArrival.H.
template <class FAB>
struct FBOnArrivalMeta {
    using value_type = typename FAB::value_type;

    //! One message per neighbor rank, all in one device buffer.
    struct Layout {
        Vector<int>         rank; // global rank
        Vector<std::size_t> size;
        Vector<std::size_t> offset;
        std::size_t nbytes = 0;
    };
    Layout snd, rcv;

    TagVector<CommSendBufTag<value_type>> send_tv;
    TagVector<CommRecvBufTag<value_type>> recv_tv;
    Vector<int> rcv_warp_begin; // first warp of each message in recv_tv, plus the total
};
#endif

// Data used in non-blocking fill boundary.
template <class FAB>
struct FBData {

    const FabArrayBase::FB*  fb = nullptr;
    int                 scomp;
    int                 ncomp;

    //
    char*               the_recv_data = nullptr;
    char*               the_send_data = nullptr;
    Vector<int>         recv_from;
    Vector<char*>       recv_data;
    Vector<std::size_t> recv_size;
    Vector<MPI_Request> recv_reqs;
    Vector<MPI_Status>  recv_stat;
    //
    Vector<char*>       send_data;
    Vector<MPI_Request> send_reqs;
    int                 tag;
    //
    bool                deterministic = false;
#ifdef AMREX_FB_UNPACK_ON_ARRIVAL
    FBOnArrivalMeta<FAB>* oa_meta = nullptr;
#endif
};

// Data used in non-blocking parallel copy.
template <class FAB>
struct PCData {

    const FabArrayBase::CPC*  cpc = nullptr;
    const FabArray<FAB>*      src = nullptr;
    FabArrayBase::CpOp  op;
    int                 tag = -1;
    int                 actual_n_rcvs = -1;
    int                 SC = -1, NC = -1, DC = -1;

    char*               the_recv_data = nullptr;
    char*               the_send_data = nullptr;
    Vector<int>         recv_from;
    Vector<char*>       recv_data;
    Vector<std::size_t> recv_size;
    Vector<MPI_Request> recv_reqs;
    Vector<MPI_Request> send_reqs;
    bool                deterministic = false;

};

template <typename T>
struct MultiArray4
{
#ifdef AMREX_USE_LOOM
    // LOOM device code cannot load pointers from memory. The device table
    // holds each accessor's layout and its element offset from `base`.
    struct LoomEntry {
        Long offset;
        detail::StrideType<4,true>::type stride;
        IntVectND<4> begin;
        IntVectND<4> end;
    };

    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    Array4<T> operator[] (int li) const noexcept {
        AMREX_IF_ON_DEVICE((
            LoomEntry const& e = dt[li];
            return Array4<T>(base + e.offset, e.stride, e.begin, e.end);
        ))
        AMREX_IF_ON_HOST((return hp[li];))
    }

    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    explicit operator bool() const noexcept { return valid; }

    T* base = nullptr;
    LoomEntry const* dt = nullptr;
    bool valid = false;
#else
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    Array4<T> const& operator[] (int li) const noexcept {
        AMREX_IF_ON_DEVICE((return dp[li];))
        AMREX_IF_ON_HOST((return hp[li];))
    }

    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    explicit operator bool() const noexcept {
        AMREX_IF_ON_DEVICE((return dp != nullptr;))
        AMREX_IF_ON_HOST((return hp != nullptr;))
    }
#endif

#ifdef AMREX_USE_GPU
    Array4<T> const* AMREX_RESTRICT dp = nullptr;
#endif
    Array4<T> const* AMREX_RESTRICT hp = nullptr;
};

template <class FAB> class FabArray;

template <BaseFabType DFAB, BaseFabType SFAB>
requires (std::is_convertible_v<typename SFAB::value_type, typename DFAB::value_type>)
void
Copy (FabArray<DFAB>& dst, FabArray<SFAB> const& src, int srccomp, int dstcomp, int numcomp, int nghost)
{
    Copy(dst,src,srccomp,dstcomp,numcomp,IntVect(nghost));
}

template <BaseFabType DFAB, BaseFabType SFAB>
requires (std::is_convertible_v<typename SFAB::value_type, typename DFAB::value_type>)
void
Copy (FabArray<DFAB>& dst, FabArray<SFAB> const& src, int srccomp, int dstcomp, int numcomp, const IntVect& nghost)
{
    BL_PROFILE("amrex::Copy()");

    using DT = typename DFAB::value_type;

    if (dst.local_size() == 0) { return; }

    // avoid self copy
    if constexpr (std::is_same_v<typename SFAB::value_type, typename DFAB::value_type>) {
        if (dst.atLocalIdx(0).dataPtr(dstcomp) == src.atLocalIdx(0).dataPtr(srccomp)) {
            return;
        }
    }

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && dst.isFusingCandidate()) {
        auto const& srcarr = src.const_arrays();
        auto const& dstarr = dst.arrays();
        ParallelFor(dst, nghost, numcomp,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
        {
            dstarr[box_no](i,j,k,dstcomp+n) = DT(srcarr[box_no](i,j,k,srccomp+n));
        });
        if (!Gpu::inNoSyncRegion()) {
            Gpu::streamSynchronize();
        }
    } else
#endif
    {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(dst,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.growntilebox(nghost);
            if (bx.ok())
            {
                auto const& srcFab = src.const_array(mfi);
                auto const& dstFab = dst.array(mfi);
                AMREX_HOST_DEVICE_PARALLEL_FOR_4D( bx, numcomp, i, j, k, n,
                {
                    dstFab(i,j,k,dstcomp+n) = DT(srcFab(i,j,k,srccomp+n));
                });
            }
        }
    }
}

template <BaseFabType FAB>
void
Add (FabArray<FAB>& dst, FabArray<FAB> const& src, int srccomp, int dstcomp, int numcomp, int nghost)
{
    Add(dst,src,srccomp,dstcomp,numcomp,IntVect(nghost));
}

template <BaseFabType FAB>
void
Add (FabArray<FAB>& dst, FabArray<FAB> const& src, int srccomp, int dstcomp, int numcomp, const IntVect& nghost)
{
    BL_PROFILE("amrex::Add()");

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && dst.isFusingCandidate()) {
        auto const& dstfa = dst.arrays();
        auto const& srcfa = src.const_arrays();
        ParallelFor(dst, nghost, numcomp,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
        {
            dstfa[box_no](i,j,k,n+dstcomp) += srcfa[box_no](i,j,k,n+srccomp);
        });
        if (!Gpu::inNoSyncRegion()) {
            Gpu::streamSynchronize();
        }
    } else
#endif
    {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(dst,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.growntilebox(nghost);
            if (bx.ok())
            {
                auto const srcFab = src.array(mfi);
                auto       dstFab = dst.array(mfi);
                AMREX_HOST_DEVICE_PARALLEL_FOR_4D( bx, numcomp, i, j, k, n,
                {
                    dstFab(i,j,k,n+dstcomp) += srcFab(i,j,k,n+srccomp);
                });
            }
        }
    }
}

/**
 * \class amrex::FabArray
 * \ingroup amrex_multifab_containers
 * \brief An Array of FortranArrayBox(FAB)-like Objects
 *
 * The FabArray<FAB> class implements a collection (stored as an array) of
 * Fortran array box-like ( \p FAB ) objects.  The parameterized type \p FAB is intended to be
 * any class derived from BaseFab<T>.  For example, \p FAB may be a BaseFab of
 * integers, so we could write:
 *
 *   FabArray<BaseFab<int> > int_fabs;
 *
 * Then int_fabs is a FabArray that can hold a collection of BaseFab<int>
 * objects.
 *
 * FabArray is not just a general container class for Fortran arrays.  It is
 * intended to hold "grid" data for use in finite difference calculations in
 * which the data is defined on a union of (usually disjoint) rectangular
 * regions embedded in a uniform index space.  This region, called the valid
 * region, is represented by a BoxArray.  For the purposes of this discussion,
 * the Kth Box in the BoxArray represents the interior region of the Kth grid.
 *
 * Since the intent is to be used with finite difference calculations a
 * FabArray also includes the notion of a boundary region for each grid.  The
 * boundary region is specified by the ngrow parameter which tells the FabArray
 * to allocate each \p FAB to be ngrow cells larger in all directions than the
 * underlying Box.  The larger region covered by the union of all the \p FABs is
 * called the region of definition.  The underlying notion is that the valid
 * region contains the grid interior data and the region of definition includes
 * the interior region plus the boundary areas.
 *
 * Operations are available to copy data from the valid regions into these
 * boundary areas where the two overlap.  The number of components, that is,
 * the number of values that can be stored in each cell of a \p FAB, is either
 * given as an argument to the constructor or is inherent in the definition of
 * the underlying \p FAB.  Each \p FAB in the FabArray will have the same number of
 * components.
 *
 * In summary, a FabArray is an array of \p FABs.  The Kth element contains a \p FAB
 * that holds the data for the Kth grid, a Box that defines the valid region
 * of the Kth grid.
 *
 * A typical use for a FabArray would be to hold the solution vector or
 * right-hand-side when solving a linear system of equations on a union of
 * rectangular grids.  The copy operations would be used to copy data from the
 * valid regions of neighboring grids into the boundary regions after each
 * relaxation step of the iterative method.  If a multigrid method is used, a
 * FabArray could be used to hold the data at each level in the multigrid
 * hierarchy.
 *
 * This class is a concrete class not a polymorphic one.
 *
 * This class does NOT provide a copy constructor or assignment operator.
 *
 * \tparam FAB FortranArrayBox-like object. Typically a derived class of BaseFab. Not to be confused with FabArrayBase.
 */
template <class FAB>
class FabArray
    :
    public FabArrayBase
{
public:

    struct FABType {
        using value_type = FAB;
    };

    /*
    * if FAB is a BaseFab or its child, value_type = FAB::value_type
    * else                              value_type = FAB;
    */
    using value_type = typename std::conditional_t<IsBaseFab<FAB>::value, FAB, FABType>::value_type;

    using fab_type = FAB;

    //
    //! Constructs an empty FabArray<FAB>.
    FabArray () noexcept;

    /**
     * \brief Construct an empty FabArray<FAB> that has a default Arena.
     *
     * If `define` is called later with a nullptr as MFInfo's arena, the
     * arena of the previous `define` will be used, or the default Arena
     * `a` for the first `define` and after `clear`.  If the arena in MFInfo
     * is not a nullptr, the MFInfo's arena will be used.
     */
    explicit FabArray (Arena* a) noexcept;

    /**
    * \brief Construct a FabArray<FAB> with a valid region defined by bxs
    * and a region of definition defined by the grow factor ngrow
    * and the number of components nvar.
    */
    FabArray (const BoxArray&            bxs,
              const DistributionMapping& dm,
              int                        nvar,
              int                        ngrow,
#ifdef AMREX_STRICT_MODE
              const MFInfo&              info,
              const FabFactory<FAB>&     factory);
#else
              const MFInfo&              info = MFInfo(),
              const FabFactory<FAB>&     factory = DefaultFabFactory<FAB>());
#endif

    //! Construct a FabArray with a per-direction grow vector.
    FabArray (const BoxArray&            bxs,
              const DistributionMapping& dm,
              int                        nvar,
              const IntVect&             ngrow,
#ifdef AMREX_STRICT_MODE
              const MFInfo&              info,
              const FabFactory<FAB>&     factory);
#else
              const MFInfo&              info = MFInfo(),
              const FabFactory<FAB>&     factory = DefaultFabFactory<FAB>());
#endif

    /**
     * \brief Construct a component alias of \p rhs.
     *
     * \p maketype must be `amrex::make_alias`; component \p scomp of \p rhs
     * corresponds to component 0 of the newly constructed FabArray. Thus, its
     * components [0, \p ncomp) share storage with components
     * [\p scomp, \p scomp + \p ncomp) of \p rhs.
     */
    FabArray (const FabArray<FAB>& rhs, MakeType maketype, int scomp, int ncomp);

    //! The destructor -- deletes all FABs in the array.
    ~FabArray ();

    FabArray (FabArray<FAB>&& rhs) noexcept;
    FabArray<FAB>& operator= (FabArray<FAB>&& rhs) noexcept;

    FabArray (const FabArray<FAB>& rhs) = delete;
    FabArray<FAB>& operator= (const FabArray<FAB>& rhs) = delete;

    /**
    * \brief Define this FabArray identically to that performed by
    * the constructor having an analogous function signature.
    * This is only valid if this FabArray was defined using
    * the default constructor.
    */
    void define (const BoxArray& bxs,
                 const DistributionMapping& dm,
                 int                        nvar,
                 int                        ngrow,
#ifdef AMREX_STRICT_MODE
                 const MFInfo&              info,
                 const FabFactory<FAB>&     factory);
#else
                 const MFInfo&              info = MFInfo(),
                 const FabFactory<FAB>&     factory = DefaultFabFactory<FAB>());
#endif

    //! Define this FabArray with a per-direction grow vector.
    void define (const BoxArray& bxs,
                 const DistributionMapping& dm,
                 int                        nvar,
                 const IntVect&             ngrow,
#ifdef AMREX_STRICT_MODE
                 const MFInfo&              info,
                 const FabFactory<FAB>&     factory);
#else
                 const MFInfo&              info = MFInfo(),
                 const FabFactory<FAB>&     factory = DefaultFabFactory<FAB>());
#endif

    /**
     * \brief Factory used to create FAB instances for this FabArray.
     *
     * \return Reference to this FabArray's own copy of the factory it was
     *         defined with, or of the default factory if none was supplied.
     * \pre This FabArray has been defined.
     */
    const FabFactory<FAB>& Factory () const noexcept { return *m_factory; }

    /**
     * \brief Arena configured for allocations by this FabArray.
     *
     * \return The Arena supplied through MFInfo, the Arena supplied to the
     *         FabArray(Arena*) constructor, or The_Arena() if neither was
     *         specified.
     */
    Arena* arena () const noexcept { return m_dallocator.arena(); }

    /**
     * \brief Memory-usage tags recorded for this FabArray's allocations.
     *
     * Allocated FabArrays include the `All` tag, active region tags, and tags
     * supplied through `MFInfo::SetTag()`.
     */
    const Vector<std::string>& tags () const noexcept { return m_tags; }

    /**
     * \brief Return whether this FabArray uses an EBFArrayBoxFactory.
     */
    bool hasEBFabFactory () const noexcept {
#ifdef AMREX_USE_EB
        const auto *const f = dynamic_cast<EBFArrayBoxFactory const*>(m_factory.get());
        return (f != nullptr);
#else
        return false;
#endif
    }

    //! Return the data pointer to the single chunk memory if this object
    //! uses a single contiguous chunk of memory, nullptr otherwise.
    [[nodiscard]] value_type* singleChunkPtr () noexcept {
        return m_single_chunk_arena ? (value_type*)m_single_chunk_arena->data() : nullptr;
    }

    //! Return the data pointer to the single chunk memory if this object
    //! uses a single contiguous chunk of memory, nullptr otherwise.
    [[nodiscard]] value_type const* singleChunkPtr () const noexcept {
        return m_single_chunk_arena ? (value_type const*)m_single_chunk_arena->data() : nullptr;
    }

    //! Return the size of the single chunk memory if this object uses a
    //! single contiguous chunk of memory, 0 otherwise.
    [[nodiscard]] std::size_t singleChunkSize () const noexcept { return m_single_chunk_size; }

    /**
     * \brief Return the EB factory's all-regular status, or true for other factories.
     */
    bool isAllRegular () const noexcept {
#ifdef AMREX_USE_EB
        const auto *const f = dynamic_cast<EBFArrayBoxFactory const*>(m_factory.get());
        if (f) {
            return f->isAllRegular();
        } else {
            return true;
        }
#else
        return true;
#endif
    }

    /**
    * \brief Return true if the FabArray is well-defined.  That is,
    * the FabArray has a BoxArray and DistributionMapping, the
    * FABs are allocated for each Box in the BoxArray and the
    * sizes of the FABs and the number of components are consistent
    * with the definition of the FabArray.
    * \warning This routine performs an MPI collective, so every rank in the
    * current active MPI communicator must participate.
    */
    bool ok () const;

    /** Has define() been called on this rank?
     *
     * \return true if `define` has been called on this `FabArray`.  Note that all constructors except `FabArray ()`
     * and `FabArray(Arena*a)` call `define`, even if the `MFInfo` argument has `alloc=false`.  One could
     * also use `FabArrayBase::empty()` to find whether `define` is called or not, although they are not exactly
     * the same.
     */
    bool isDefined () const;

    //! Return a constant reference to the FAB associated with mfi.
    const FAB& operator[] (const MFIter& mfi) const noexcept { return *(this->fabPtr(mfi)); }

    //! Return a constant reference to the FAB associated with mfi.
    const FAB& get (const MFIter& mfi) const noexcept { return *(this->fabPtr(mfi)); }

    //! Returns a reference to the FAB associated mfi.
    FAB& operator[] (const MFIter& mfi) noexcept { return *(this->fabPtr(mfi)); }

    //! Returns a reference to the FAB associated mfi.
    FAB& get (const MFIter& mfi) noexcept { return *(this->fabPtr(mfi)); }

    //! Return a constant reference to the FAB associated with the Kth element.
    const FAB& operator[] (int K) const noexcept { return *(this->fabPtr(K)); }

    //! Return a constant reference to the FAB associated with the Kth element.
    const FAB& get (int K) const noexcept { return *(this->fabPtr(K)); }

    //! Return a reference to the FAB associated with the Kth element.
    FAB& operator[] (int K) noexcept { return *(this->fabPtr(K)); }

    //! Return a reference to the FAB associated with the Kth element.
    FAB& get (int K) noexcept { return *(this->fabPtr(K)); }

    //! Return a reference to the FAB associated with local index L
    FAB& atLocalIdx (int L) noexcept { return *m_fabs_v[L]; }
    const FAB& atLocalIdx (int L) const noexcept { return *m_fabs_v[L]; }

    //! Return pointer to FAB
    FAB      * fabPtr (const MFIter& mfi) noexcept;
    FAB const* fabPtr (const MFIter& mfi) const noexcept;
    FAB      * fabPtr (int K) noexcept;  // Here K is global index
    FAB const* fabPtr (int K) const noexcept;

    /**
     * \brief Request that the FAB selected by iterator \p mfi be prefetched to
     *        host memory, where supported.
     */
    void prefetchToHost (const MFIter& mfi) const noexcept
    requires (BaseFabType<FAB>)
    {
        // BaseFab::prefetchToHost() does the managed-memory check and the
        // per-backend dispatch, so guard only against non-GPU builds here.
#ifdef AMREX_USE_GPU
        this->fabPtr(mfi)->prefetchToHost();
#else
        amrex::ignore_unused(mfi);
#endif
    }

    /**
     * \brief Request that the FAB selected by iterator \p mfi be prefetched to
     *        device memory, where supported.
     */
    void prefetchToDevice (const MFIter& mfi) const noexcept
    requires (BaseFabType<FAB>)
    {
        // BaseFab::prefetchToDevice() does the managed-memory check and the
        // per-backend dispatch, so guard only against non-GPU builds here.
#ifdef AMREX_USE_GPU
        this->fabPtr(mfi)->prefetchToDevice();
#else
        amrex::ignore_unused(mfi);
#endif
    }

    //! Read-only Array4 view for the FAB referenced by iterator \p mfi.
    Array4<typename FabArray<FAB>::value_type const> array (const MFIter& mfi) const noexcept
    requires (BaseFabType<FAB>)
    {
        return fabPtr(mfi)->const_array();
    }

    //! Mutable Array4 view for the FAB referenced by iterator \p mfi.
    Array4<typename FabArray<FAB>::value_type> array (const MFIter& mfi) noexcept
    requires (BaseFabType<FAB>)
    {
        return fabPtr(mfi)->array();
    }

    //! Read-only Array4 view for the FAB identified by global index \p K.
    Array4<typename FabArray<FAB>::value_type const> array (int K) const noexcept
    requires (BaseFabType<FAB>)
    {
        return fabPtr(K)->const_array();
    }

    //! Mutable Array4 view for the FAB identified by global index \p K.
    Array4<typename FabArray<FAB>::value_type> array (int K) noexcept
    requires (BaseFabType<FAB>)
    {
        return fabPtr(K)->array();
    }

    //! Synonym for array(const MFIter&) that highlights read-only semantics.
    Array4<typename FabArray<FAB>::value_type const> const_array (const MFIter& mfi) const noexcept
    requires (BaseFabType<FAB>)
    {
        return fabPtr(mfi)->const_array();
    }

    //! Read-only Array4 view for the FAB identified by global index \p K.
    Array4<typename FabArray<FAB>::value_type const> const_array (int K) const noexcept
    requires (BaseFabType<FAB>)
    {
        return fabPtr(K)->const_array();
    }

    //! Read-only sub-component view beginning at \p start_comp for iterator \p mfi.
    //! Component \p start_comp of the FAB corresponds to component 0 of the returned Array4.
    Array4<typename FabArray<FAB>::value_type const> array (const MFIter& mfi, int start_comp) const noexcept
    requires (BaseFabType<FAB>)
    {
        return fabPtr(mfi)->const_array(start_comp);
    }

    //! Mutable sub-component view beginning at \p start_comp for iterator \p mfi.
    //! Component \p start_comp of the FAB corresponds to component 0 of the returned Array4.
    Array4<typename FabArray<FAB>::value_type> array (const MFIter& mfi, int start_comp) noexcept
    requires (BaseFabType<FAB>)
    {
        return fabPtr(mfi)->array(start_comp);
    }

    //! Read-only sub-component view beginning at \p start_comp for FAB \p K.
    //! Component \p start_comp of the FAB corresponds to component 0 of the returned Array4.
    Array4<typename FabArray<FAB>::value_type const> array (int K, int start_comp) const noexcept
    requires (BaseFabType<FAB>)
    {
        return fabPtr(K)->const_array(start_comp);
    }

    //! Mutable sub-component view beginning at \p start_comp for FAB \p K.
    //! Component \p start_comp of the FAB corresponds to component 0 of the returned Array4.
    Array4<typename FabArray<FAB>::value_type> array (int K, int start_comp) noexcept
    requires (BaseFabType<FAB>)
    {
        return fabPtr(K)->array(start_comp);
    }

    //! Read-only synonym for array(mfi,start_comp). Component \p start_comp of the FAB
    //! corresponds to component 0 of the returned Array4.
    Array4<typename FabArray<FAB>::value_type const> const_array (const MFIter& mfi, int start_comp) const noexcept
    requires (BaseFabType<FAB>)
    {
        return fabPtr(mfi)->const_array(start_comp);
    }

    //! Read-only synonym for array(K,start_comp). Component \p start_comp of the FAB
    //! corresponds to component 0 of the returned Array4.
    Array4<typename FabArray<FAB>::value_type const> const_array (int K, int start_comp) const noexcept
    requires (BaseFabType<FAB>)
    {
        return fabPtr(K)->const_array(start_comp);
    }

    /**
     * \brief Build, if needed, and return mutable Array4 views for local FABs.
     */
    MultiArray4<typename FabArray<FAB>::value_type> arrays () noexcept
    requires (BaseFabType<FAB>)
    {
        build_arrays();
        return m_arrays;
    }

    /**
     * \brief Build, if needed, and return read-only Array4 views for local FABs.
     */
    MultiArray4<typename FabArray<FAB>::value_type const> arrays () const noexcept
    requires (BaseFabType<FAB>)
    {
        build_arrays();
        return m_const_arrays;
    }

    //! Read-only convenience wrapper equivalent to arrays() const.
    MultiArray4<typename FabArray<FAB>::value_type const> const_arrays () const noexcept
    requires (BaseFabType<FAB>)
    {
        build_arrays();
        return m_const_arrays;
    }

    //! Explicitly set the Kth FAB in the FabArray to point to elem.
    void setFab (int boxno, std::unique_ptr<FAB> elem);

    //! Explicitly set the Kth FAB in the FabArray to point to elem.
    template <class F=FAB>
    requires (std::is_move_constructible_v<F>)
    void setFab (int boxno, FAB&& elem);

    //! Explicitly set the FAB associated with mfi in the FabArray to point to elem.
    void setFab (const MFIter&mfi, std::unique_ptr<FAB> elem);

    //! Explicitly set the FAB associated with mfi in the FabArray to point to elem.
    template <class F=FAB>
    requires (std::is_move_constructible_v<F>)
    void setFab (const MFIter&mfi, FAB&& elem);

    //! Release ownership of the FAB. This function is not thread safe.
    [[nodiscard]]
    FAB* release (int K);

    //! Release ownership of the FAB. This function is not thread safe.
    [[nodiscard]]
    FAB* release (const MFIter& mfi);

    //! Releases FAB memory in the FabArray.
    void clear ();

    /**
     * \brief Perform local copy of FabArray data.
     *
     * The two FabArrays must have the same BoxArray and
     * DistributionMapping, although they could have different data types.
     * For example, this could be used to copy from FabArray<BaseFab<float>>
     * to FabArray<BaseFab<double>>.
     *
     * \param src    source FabArray
     * \param scomp  starting component of source
     * \param dcomp  starting component of this FabArray
     * \param ncomp  number of components
     * \param nghost number of ghost cells
     */
    template <BaseFabType SFAB, BaseFabType DFAB = FAB>
    requires (std::is_convertible_v<typename SFAB::value_type,
                                  typename DFAB::value_type>)
    void LocalCopy (FabArray<SFAB> const& src, int scomp, int dcomp, int ncomp,
                    IntVect const& nghost);

    /**
     * \brief Perform local addition of FabArray data.
     *
     * The two FabArrays must have the same BoxArray and
     * DistributionMapping.
     *
     * \param src    source FabArray
     * \param scomp  starting component of source
     * \param dcomp  starting component of this FabArray
     * \param ncomp  number of components
     * \param nghost number of ghost cells
     */
    template <class F=FAB>
    requires (BaseFabType<F>)
    void LocalAdd (FabArray<FAB> const& src, int scomp, int dcomp, int ncomp,
                   IntVect const& nghost);

    //! Set all components in the entire region of each FAB to val.
    template <class F=FAB>
    requires (BaseFabType<F>)
    void setVal (value_type val);

    //! Set all components in the entire region of each FAB to val.
    template <class F=FAB>
    requires (BaseFabType<F>)
    FabArray<FAB>& operator= (value_type val);

    /**
    * \brief Set the value of num_comp components in the valid region of
    * each FAB in the FabArray, starting at component comp to val.
    * Also set the value of nghost boundary cells.
    */
    template <class F=FAB>
    requires (BaseFabType<F>)
    void setVal (value_type val,
                 int        comp,
                 int        ncomp,
                 int        nghost = 0);

    template <class F=FAB>
    requires (BaseFabType<F>)
    void setVal (value_type val,
                 int        comp,
                 int        ncomp,
                 const IntVect& nghost);

    /**
    * \brief Set the value of num_comp components in the valid region of
    * each FAB in the FabArray, starting at component comp, as well
    * as nghost boundary cells, to val, provided they also intersect
    * with the Box region.
    */
    template <class F=FAB>
    requires (BaseFabType<F>)
    void setVal (value_type val,
                 const Box& region,
                 int        comp,
                 int        ncomp,
                 int        nghost = 0);

    template <class F=FAB>
    requires (BaseFabType<F>)
    void setVal (value_type val,
                 const Box& region,
                 int        comp,
                 int        ncomp,
                 const IntVect& nghost);
    /**
    * \brief Set all components in the valid region of each FAB in the
    * FabArray to val, including nghost boundary cells.
    */
    template <class F=FAB>
    requires (BaseFabType<F>)
    void setVal (value_type val, int nghost);

    template <class F=FAB>
    requires (BaseFabType<F>)
    void setVal (value_type val, const IntVect& nghost);

    /**
    * \brief Set all components in the valid region of each FAB in the
    * FabArray to val, including nghost boundary cells, that also
    * intersect the Box region.
    */
    template <class F=FAB>
    requires (BaseFabType<F>)
    void setVal (value_type val, const Box& region, int nghost);

    template <class F=FAB>
    requires (BaseFabType<F>)
    void setVal (value_type val, const Box& region, const IntVect& nghost);

    template <class F=FAB>
    requires (BaseFabType<F>)
    void abs (int comp, int ncomp, int nghost = 0);

    template <class F=FAB>
    requires (BaseFabType<F>)
    void abs (int comp, int ncomp, const IntVect& nghost);

    template <class F=FAB>
    requires (BaseFabType<F>)
    void plus (value_type val, int comp, int num_comp, int nghost = 0);

    template <class F=FAB>
    requires (BaseFabType<F>)
    void plus (value_type val, const Box& region, int comp, int num_comp, int nghost = 0);

    template <class F=FAB>
    requires (BaseFabType<F>)
    void mult (value_type val, int comp, int num_comp, int nghost = 0);

    template <class F=FAB>
    requires (BaseFabType<F>)
    void mult (value_type val, const Box& region, int comp, int num_comp, int nghost = 0);

    template <class F=FAB>
    requires (BaseFabType<F>)
    void invert (value_type numerator, int comp, int num_comp, int nghost = 0);

    template <class F=FAB>
    requires (BaseFabType<F>)
    void invert (value_type numerator, const Box& region, int comp, int num_comp, int nghost = 0);

    //! Set all values in the boundary region to val.
    template <class F=FAB>
    requires (BaseFabType<F>)
    void setBndry (value_type val);

    //! Set ncomp values in the boundary region, starting at \p strt_comp, to val.
    template <class F=FAB>
    requires (BaseFabType<F>)
    void setBndry (value_type val, int strt_comp, int ncomp);

    /**
     * \brief Set all values outside the Geometry domain described by \p geom to val.
     * \note In periodic directions the domain is treated as extended by one
     *       period on each side, so ghost cells there are left untouched.
     */
    template <class F=FAB>
    requires (BaseFabType<F>)
    void setDomainBndry (value_type val, const Geometry& geom);

    /**
     * \brief Set ncomp values outside the Geometry domain described by \p geom to
     *        val, starting at \p strt_comp.
     * \note In periodic directions the domain is treated as extended by one
     *       period on each side, so ghost cells there are left untouched.
     */
    template <class F=FAB>
    requires (BaseFabType<F>)
    void setDomainBndry (value_type val, int strt_comp, int ncomp, const Geometry& geom);

    /**
     * \brief Accumulate the per-FAB allocation sizes.
     *
     * \param mem LayoutData whose local entries are incremented by the number
     *            of bytes owned by the corresponding FAB.
     */
    template <std::integral Int>
    requires (BaseFabType<FAB> && (sizeof(Int) >= sizeof(Long)))
    void capacityOfFabs (LayoutData<Int>& mem) const;

    /**
    * \brief Returns the sum of component "comp"
    *
    * \param comp   component
    * \param nghost number of ghost cells
    * \param local  If true, MPI communication is skipped.
    * \warning Unless \p local is true, this routine performs an MPI collective
    * and every rank in the current active MPI communicator must participate.
    */
    template <typename F=FAB>
    requires (BaseFabType<F>)
    typename F::value_type
    sum (int comp, IntVect const& nghost, bool local = false) const;

    /**
    * \brief This function copies data from src to this FabArray.  Each FAB
    * in fa is intersected with all FABs in this FabArray and a copy
    * is performed on the region of intersection.  The intersection
    * is restricted to the valid regions.
    */
    void ParallelAdd (const FabArray<FAB>& src,
                      const Periodicity&   period = Periodicity::NonPeriodic())
       { ParallelCopy(src,period,FabArray::ADD); }
    void ParallelCopy (const FabArray<FAB>& src,
                       const Periodicity&   period = Periodicity::NonPeriodic(),
                       CpOp                 op = FabArrayBase::COPY)
       { ParallelCopy(src,0,0,nComp(),0,0,period,op); }

    [[deprecated("Use FabArray::ParallelCopy() instead.")]]
    void copy (const FabArray<FAB>& src,
               const Periodicity&   period = Periodicity::NonPeriodic(),
               CpOp                 op = FabArrayBase::COPY)
        { ParallelCopy(src,period,op); }

    /**
     * \brief Start an asynchronous ParallelAdd over all components.
     *
     * \param src    Source FabArray to add from.
     * \param period Periodicity description applied during the communication pattern.
     *
     * \note The operation must be completed by a call to ParallelCopy_finish().
     */
    void ParallelAdd_nowait (const FabArray<FAB>& src,
                             const Periodicity& period = Periodicity::NonPeriodic())
        { ParallelCopy_nowait(src,period,FabArray::ADD); }

    /**
     * \brief Start an asynchronous ParallelCopy that copies every component.
     *
     * \param src    Source FabArray to copy from.
     * \param period Periodicity description applied during the communication pattern.
     * \param op     Copy operator, either COPY or ADD.
     *
     * \note The operation must be completed by a call to ParallelCopy_finish().
     */
    void ParallelCopy_nowait (const FabArray<FAB>& src,
                              const Periodicity&   period = Periodicity::NonPeriodic(),
                              CpOp                 op = FabArrayBase::COPY)
       { ParallelCopy_nowait(src,0,0,nComp(),0,0,period,op); }

    /**
    * \brief This function copies data from src to this FabArray.  Each FAB
    * in src is intersected with all FABs in this FabArray and a copy
    * is performed on the region of intersection.  The intersection
    * is restricted to the num_comp components starting at src_comp
    * in the FabArray src, with the destination components in this
    * FabArray starting at dest_comp.
    */
    void ParallelAdd (const FabArray<FAB>& src,
                      int                  src_comp,
                      int                  dest_comp,
                      int                  num_comp,
                      const Periodicity&   period = Periodicity::NonPeriodic())
       { ParallelCopy(src,src_comp,dest_comp,num_comp, period, FabArrayBase::ADD); }
    void ParallelCopy (const FabArray<FAB>& src,
                       int                  src_comp,
                       int                  dest_comp,
                       int                  num_comp,
                       const Periodicity&   period = Periodicity::NonPeriodic(),
                       CpOp                 op = FabArrayBase::COPY)
       { ParallelCopy(src,src_comp,dest_comp,num_comp,0,0,period,op); }

    [[deprecated("Use FabArray::ParallelCopy() instead.")]]
    void copy (const FabArray<FAB>& src,
               int                  src_comp,
               int                  dest_comp,
               int                  num_comp,
               const Periodicity&   period = Periodicity::NonPeriodic(),
               CpOp                 op = FabArrayBase::COPY)
        { ParallelCopy(src,src_comp,dest_comp,num_comp, period, op); }

    /**
     * \brief Start an asynchronous ParallelAdd for a component subset.
     *
     * \param src       Source FabArray to add from.
     * \param src_comp  First component in \p src to include.
     * \param dest_comp First component in this FabArray receiving the data.
     * \param num_comp  Number of components to transfer.
     * \param period    Periodicity description applied during the communication pattern.
     *
     * \note The operation must be completed by a call to ParallelCopy_finish().
     */
    void ParallelAdd_nowait (const FabArray<FAB>& src,
                             int                  src_comp,
                             int                  dest_comp,
                             int                  num_comp,
                             const Periodicity&   period = Periodicity::NonPeriodic())
       { ParallelCopy_nowait(src,src_comp,dest_comp,num_comp, period, FabArrayBase::ADD); }

    /**
     * \brief Start an asynchronous ParallelCopy for a component subset.
     *
     * \param src       Source FabArray to copy from.
     * \param src_comp  First component in \p src to include.
     * \param dest_comp First component in this FabArray receiving the data.
     * \param num_comp  Number of components to transfer.
     * \param period    Periodicity description applied during the communication pattern.
     * \param op        Copy operator, either COPY or ADD.
     *
     * \note The operation must be completed by a call to ParallelCopy_finish().
     */
    void ParallelCopy_nowait (const FabArray<FAB>& src,
                              int                  src_comp,
                              int                  dest_comp,
                              int                  num_comp,
                              const Periodicity&   period = Periodicity::NonPeriodic(),
                              CpOp                 op = FabArrayBase::COPY)
       { ParallelCopy_nowait(src,src_comp,dest_comp,num_comp,0,0,period,op); }

    //! Similar to the above function, except that source and destination are grown by src_nghost and dst_nghost, respectively
    void ParallelAdd (const FabArray<FAB>& src,
                      int                  src_comp,
                      int                  dest_comp,
                      int                  num_comp,
                      int                  src_nghost,
                      int                  dst_nghost,
                      const Periodicity&   period = Periodicity::NonPeriodic())
       { ParallelCopy(src,src_comp,dest_comp,num_comp,IntVect(src_nghost),IntVect(dst_nghost),period,
                      FabArrayBase::ADD); }
    void ParallelAdd (const FabArray<FAB>& src,
                      int                  src_comp,
                      int                  dest_comp,
                      int                  num_comp,
                      const IntVect&       src_nghost,
                      const IntVect&       dst_nghost,
                      const Periodicity&   period = Periodicity::NonPeriodic())
       { ParallelCopy(src,src_comp,dest_comp,num_comp,src_nghost,dst_nghost,period,FabArrayBase::ADD); }
    void ParallelCopy (const FabArray<FAB>& src,
                       int                  src_comp,
                       int                  dest_comp,
                       int                  num_comp,
                       int                  src_nghost,
                       int                  dst_nghost,
                       const Periodicity&   period = Periodicity::NonPeriodic(),
                       CpOp                 op = FabArrayBase::COPY)
       { ParallelCopy(src,src_comp,dest_comp,num_comp,IntVect(src_nghost),IntVect(dst_nghost),period,op); }
    void ParallelCopy (const FabArray<FAB>& src,
                       int                  scomp,
                       int                  dcomp,
                       int                  ncomp,
                       const IntVect&       snghost,
                       const IntVect&       dnghost,
                       const Periodicity&   period = Periodicity::NonPeriodic(),
                       CpOp                 op = FabArrayBase::COPY,
                       const FabArrayBase::CPC* a_cpc = nullptr,
                       bool                 deterministic = false);

    /**
     * \brief Asynchronous ParallelAdd with scalar ghost-cell growth.
     *
     * \param src        Source FabArray to add from.
     * \param src_comp   First component in \p src to include.
     * \param dest_comp  First component in this FabArray receiving the data.
     * \param num_comp   Number of components to transfer.
     * \param src_nghost Number of source ghost cells to include.
     * \param dst_nghost Number of destination ghost cells to include.
     * \param period     Periodicity description applied during the communication pattern.
     *
     * \note The operation must be completed by a call to ParallelCopy_finish().
     */
    void ParallelAdd_nowait (const FabArray<FAB>& src,
                             int                  src_comp,
                             int                  dest_comp,
                             int                  num_comp,
                             int                  src_nghost,
                             int                  dst_nghost,
                             const Periodicity&   period = Periodicity::NonPeriodic())
       { ParallelCopy_nowait(src,src_comp,dest_comp,num_comp,IntVect(src_nghost),
                               IntVect(dst_nghost),period,FabArrayBase::ADD); }

    /**
     * \brief Asynchronous ParallelAdd with per-direction ghost-cell growth.
     *
     * \param src        Source FabArray to add from.
     * \param src_comp   First component in \p src to include.
     * \param dest_comp  First component in this FabArray receiving the data.
     * \param num_comp   Number of components to transfer.
     * \param src_nghost Per-direction source ghost cells to include.
     * \param dst_nghost Per-direction destination ghost cells to include.
     * \param period     Periodicity description applied during the communication pattern.
     *
     * \note The operation must be completed by a call to ParallelCopy_finish().
     */
    void ParallelAdd_nowait (const FabArray<FAB>& src,
                             int                  src_comp,
                             int                  dest_comp,
                             int                  num_comp,
                             const IntVect&       src_nghost,
                             const IntVect&       dst_nghost,
                             const Periodicity&   period = Periodicity::NonPeriodic())
       { ParallelCopy_nowait(src,src_comp,dest_comp,num_comp,src_nghost,
                             dst_nghost,period,FabArrayBase::ADD); }

    /**
     * \brief Asynchronous ParallelCopy with scalar ghost-cell growth.
     *
     * \param src        Source FabArray to copy from.
     * \param src_comp   First component in \p src to include.
     * \param dest_comp  First component in this FabArray receiving the data.
     * \param num_comp   Number of components to transfer.
     * \param src_nghost Number of source ghost cells to include.
     * \param dst_nghost Number of destination ghost cells to include.
     * \param period     Periodicity description applied during the communication pattern.
     * \param op         Copy operator, either COPY or ADD.
     *
     * \note The operation must be completed by a call to ParallelCopy_finish().
     */
    void ParallelCopy_nowait (const FabArray<FAB>& src,
                              int                  src_comp,
                              int                  dest_comp,
                              int                  num_comp,
                              int                  src_nghost,
                              int                  dst_nghost,
                              const Periodicity&   period = Periodicity::NonPeriodic(),
                              CpOp                 op = FabArrayBase::COPY)
       { ParallelCopy_nowait(src,src_comp,dest_comp,num_comp,IntVect(src_nghost),
                             IntVect(dst_nghost),period,op); }

    /**
     * \brief Asynchronous ParallelCopy with per-direction ghost-cell growth.
     *
     * \param src                 Source FabArray to copy from.
     * \param scomp               First source component.
     * \param dcomp               First destination component.
     * \param ncomp               Number of components to transfer.
     * \param snghost             Per-direction source ghost cells to include.
     * \param dnghost             Per-direction destination ghost cells to include.
     * \param period              Periodicity description applied during the communication pattern.
     * \param op                  Copy operator, either COPY or ADD.
     * \param a_cpc               Optional copy descriptor; nullptr selects one from the cache.
     * \param to_ghost_cells_only Restrict copy to the destination ghost region when true.
     * \param deterministic       For GPU ADD operations, use deterministic accumulation.
     *
     * \note The operation must be completed by a call to ParallelCopy_finish().
     */
    void ParallelCopy_nowait (const FabArray<FAB>& src,
                              int                  scomp,
                              int                  dcomp,
                              int                  ncomp,
                              const IntVect&       snghost,
                              const IntVect&       dnghost,
                              const Periodicity&   period = Periodicity::NonPeriodic(),
                              CpOp                 op = FabArrayBase::COPY,
                              const FabArrayBase::CPC* a_cpc = nullptr,
                              bool                 to_ghost_cells_only = false,
                              bool                 deterministic = false);

    /**
     * \brief Asynchronous ParallelCopy with per-direction ghost-cell growth and a spatial offset.
     *
     * \param src                 Source FabArray to copy from.
     * \param scomp               First source component.
     * \param dcomp               First destination component.
     * \param ncomp               Number of components to transfer.
     * \param snghost             Per-direction source ghost cells to include.
     * \param dnghost             Per-direction destination ghost cells to include.
     * \param offset              Index offset satisfying
     *                            `dest(iv,dcomp+n) = src(iv-offset,scomp+n)`,
     *                            with periodic images included as specified by \p period.
     * \param period              Periodicity description applied during the communication pattern.
     * \param op                  Copy operator, either COPY or ADD.
     * \param a_cpc               Optional copy descriptor; nullptr selects one from the cache.
     * \param to_ghost_cells_only Restrict copy to the destination ghost region when true.
     * \param deterministic       For GPU ADD operations, use deterministic accumulation.
     *
     * \note The operation must be completed by a call to ParallelCopy_finish().
     */
    void ParallelCopy_nowait (const FabArray<FAB>& src,
                              int                  scomp,
                              int                  dcomp,
                              int                  ncomp,
                              const IntVect&       snghost,
                              const IntVect&       dnghost,
                              const IntVect&       offset,
                              const Periodicity&   period = Periodicity::NonPeriodic(),
                              CpOp                 op = FabArrayBase::COPY,
                              const FabArrayBase::CPC* a_cpc = nullptr,
                              bool                 to_ghost_cells_only = false,
                              bool                 deterministic = false);

    /**
     * \brief Finish the current nowait ParallelCopy or ParallelAdd operation.
     */
    void ParallelCopy_finish ();

    /**
     * \brief Copy source data to destination ghost cells only.
     *
     * \param src       Source FabArray to copy from.
     * \param scomp     First source component.
     * \param dcomp     First destination component.
     * \param ncomp     Number of components to transfer.
     * \param snghost   Per-direction source ghost cells to include.
     * \param dnghost   Per-direction destination ghost cells to include.
     * \param period    Periodicity description applied during the communication pattern.
     */
    void ParallelCopyToGhost (const FabArray<FAB>& src,
                              int                  scomp,
                              int                  dcomp,
                              int                  ncomp,
                              const IntVect&       snghost,
                              const IntVect&       dnghost,
                              const Periodicity&   period = Periodicity::NonPeriodic());

    /**
     * \brief Start an asynchronous version of ParallelCopyToGhost().
     *
     * \param src       Source FabArray to copy from.
     * \param scomp     First source component.
     * \param dcomp     First destination component.
     * \param ncomp     Number of components to transfer.
     * \param snghost   Per-direction source ghost cells to include.
     * \param dnghost   Per-direction destination ghost cells to include.
     * \param period    Periodicity description applied during the communication pattern.
     *
     * \note The operation must be completed by a call to ParallelCopyToGhost_finish().
     */
    void ParallelCopyToGhost_nowait (const FabArray<FAB>& src,
                                     int                  scomp,
                                     int                  dcomp,
                                     int                  ncomp,
                                     const IntVect&       snghost,
                                     const IntVect&       dnghost,
                                     const Periodicity&   period = Periodicity::NonPeriodic());

    //! Finish the current ParallelCopyToGhost_nowait() operation.
    void ParallelCopyToGhost_finish();

    /**
     * \brief This function copies data from src to this FabArray.
     *
     * \param src       source FabArray
     * \param src_comp  starting component of source involved in this function
     * \param dest_comp starting component of this FabArray involved in this function
     * \param num_comp  number of components involved in this function
     * \param snghost   number of source ghost cells involved in this function
     * \param dnghost   number of destination ghost cells involved in this function
     * \param offset    index shift. dest(iv,dest_comp+n) = src(iv-offset,src_comp+n)
     * \param period    periodicity of the data
     */
    void ParallelCopy (const FabArray<FAB>& src, int src_comp, int dest_comp, int num_comp,
                       const IntVect& snghost, const IntVect& dnghost,
                       const IntVect& offset, const Periodicity& period);

    /**
     * \brief This function adds data from src to this FabArray.
     *
     * \param src       source FabArray
     * \param src_comp  starting component of source involved in this function
     * \param dest_comp starting component of this FabArray involved in this function
     * \param num_comp  number of components involved in this function
     * \param snghost   number of source ghost cells involved in this function
     * \param dnghost   number of destination ghost cells involved in this function
     * \param offset    index shift. dest(iv,dest_comp+n) = src(iv-offset,src_comp+n)
     * \param period    periodicity of the data
     */
    void ParallelAdd (const FabArray<FAB>& src, int src_comp, int dest_comp, int num_comp,
                      const IntVect& snghost, const IntVect& dnghost,
                      const IntVect& offset, const Periodicity& period);

    [[deprecated("Use FabArray::ParallelCopy() instead.")]]
    void copy (const FabArray<FAB>& src,
               int                  src_comp,
               int                  dest_comp,
               int                  num_comp,
               int                  src_nghost,
               int                  dst_nghost,
               const Periodicity&   period = Periodicity::NonPeriodic(),
               CpOp                 op = FabArrayBase::COPY)
       { ParallelCopy(src,src_comp,dest_comp,num_comp,IntVect(src_nghost),IntVect(dst_nghost),period,op); }

    [[deprecated("Use FabArray::ParallelCopy() instead.")]]
    void copy (const FabArray<FAB>& src,
               int                  src_comp,
               int                  dest_comp,
               int                  num_comp,
               const IntVect&       src_nghost,
               const IntVect&       dst_nghost,
               const Periodicity&   period = Periodicity::NonPeriodic(),
               CpOp                 op = FabArrayBase::COPY)
        { ParallelCopy(src,src_comp,dest_comp,num_comp,src_nghost,dst_nghost,period,op); }

    //! Copy from src to this.  this and src have the same BoxArray, but different DistributionMapping
    void Redistribute (const FabArray<FAB>& src,
                       int                  scomp,
                       int                  dcomp,
                       int                  ncomp,
                       const IntVect&       nghost);

    /**
    * \brief Copy the values contained in the intersection of the
    * valid + nghost region of this FabArray with the FAB dest into dest.
    * Note that FAB dest is assumed to be identical on each process.
    */
    void copyTo (FAB& dest, int  nghost = 0) const;

    /**
    * \brief Copy the values contained in the intersection of the
    * num_comp component valid + nghost region of this FabArray, starting at
    * component src_comp, with the FAB dest into dest, starting at
    * component dest_comp in dest.
    * Note that FAB dest is assumed to be identical on each process.
    */
    void copyTo (FAB& dest, int  scomp, int  dcomp, int  ncomp, int  nghost = 0) const;

    //! Shift the boxarray by vector v
    void shift (const IntVect& v);

    bool defined (int K) const noexcept;
    bool defined (const MFIter& mfi) const noexcept;

    /**
    * \ingroup amrex_fabarray_communication
    * \brief Copy on intersection within a FabArray.
    *
    * Data is copied from valid regions to intersecting regions of
    * definition.  The purpose is to fill in the boundary regions of each
    * FAB in the FabArray.  If cross=true, corner cells are not filled.  If
    * the length of periodic is provided, periodic boundaries are also
    * filled.  Note that FabArray itself does not contains any periodicity
    * information.  FillBoundary expects that its cell-centered version of
    * its BoxArray is non-overlapping.  See setFaceGhostSource() for using
    * face ghost cells as sources too.
    */
    template <typename BUF=value_type>
    void FillBoundary (bool cross = false);

    /// \ingroup amrex_fabarray_communication
    template <typename BUF=value_type>
    void FillBoundary (const Periodicity& period, bool cross = false);

    template <typename BUF=value_type>
    void FillBoundary (const IntVect& nghost, const Periodicity& period, bool cross = false);

    /// \ingroup amrex_fabarray_communication
    //! Same as FillBoundary(), but only copies ncomp components starting at scomp.
    template <typename BUF=value_type>
    void FillBoundary (int scomp, int ncomp, bool cross = false);

    /// \ingroup amrex_fabarray_communication
    template <typename BUF=value_type>
    void FillBoundary (int scomp, int ncomp, const Periodicity& period, bool cross = false);

    /// \ingroup amrex_fabarray_communication
    template <typename BUF=value_type>
    void FillBoundary (int scomp, int ncomp, const IntVect& nghost, const Periodicity& period, bool cross = false);

    template <typename BUF=value_type>
    void FillBoundary_nowait (bool cross = false);

    template <typename BUF=value_type>
    void FillBoundary_nowait (const Periodicity& period, bool cross = false);

    template <typename BUF=value_type>
    void FillBoundary_nowait (const IntVect& nghost, const Periodicity& period, bool cross = false);

    template <typename BUF=value_type>
    void FillBoundary_nowait (int scomp, int ncomp, bool cross = false);

    template <typename BUF=value_type>
    void FillBoundary_nowait (int scomp, int ncomp, const Periodicity& period, bool cross = false);

    template <typename BUF=value_type>
    void FillBoundary_nowait (int scomp, int ncomp, const IntVect& nghost, const Periodicity& period, bool cross = false);

    template <typename BUF=value_type, class F=FAB>
    requires (BaseFabType<F>)
    void FillBoundary_finish ();

    void FillBoundary_test ();

    /**
     * \ingroup amrex_fabarray_communication
     * \brief Fill ghost cells and synchronize nodal data.
     *
     * Ghost regions are filled with data from the intersecting valid
     * regions. The synchronization will override valid regions by the
     * intersecting valid regions with a higher precedence.  The smaller the
     * global box index is, the higher precedence the box has.  With
     * periodic boundaries, for cells in the same box, those near the lower
     * corner have higher precedence than those near the upper corner.
     *
     * \param period periodic length if it's non-zero
     */
    void FillBoundaryAndSync (const Periodicity& period = Periodicity::NonPeriodic());
    /**
     * \ingroup amrex_fabarray_communication
     * \brief Fill ghost cells and synchronize nodal data.
     *
     * Ghost regions are filled with data from the intersecting valid
     * regions. The synchronization will override valid regions by the
     * intersecting valid regions with a higher precedence.  The smaller the
     * global box index is, the higher precedence the box has.  With
     * periodic boundaries, for cells in the same box, those near the lower
     * corner have higher precedence than those near the upper corner.
     *
     * \param scomp starting component
     * \param ncomp number of components
     * \param nghost number of ghost cells to fill
     * \param period periodic length if it's non-zero
     */
    void FillBoundaryAndSync (int scomp, int ncomp, const IntVect& nghost,
                              const Periodicity& period);
    void FillBoundaryAndSync_nowait (const Periodicity& period = Periodicity::NonPeriodic());
    void FillBoundaryAndSync_nowait (int scomp, int ncomp, const IntVect& nghost,
                                     const Periodicity& period);
    void FillBoundaryAndSync_finish ();

    /**
     * \ingroup amrex_fabarray_communication
     * \brief Synchronize nodal data.
     *
     * The synchronization will override valid regions by the intersecting
     * valid regions with a higher precedence.  The smaller the global box
     * index is, the higher precedence the box has.  With periodic
     * boundaries, for cells in the same box, those near the lower corner
     * have higher precedence than those near the upper corner.
     *
     * Example: Suppose there is a valid point that is shared by 4 boxes.
     * Some operation assigns values a, b, c, and d to the 4 points in the 4 boxes.
     * We then call SumBoundary to add the 4 values and store the result in the 4 boxes.
     * The value in box 0 might be the result of a+b+c+d, the value in box 1 might be
     * the result of b+c+d+a, etc. The resulting data could be out of sync across
     * boxes due to roundoff errors.
     * OverrideSync synchronizes the data by overriding all values with one value
     * (e.g., the value from box 0).
     *
     * \param period periodic length if it's non-zero
     */
    void OverrideSync (const Periodicity& period = Periodicity::NonPeriodic());
    /**
     * \ingroup amrex_fabarray_communication
     * \brief Synchronize nodal data.
     *
     * The synchronization will override valid regions by the intersecting
     * valid regions with a higher precedence.  The smaller the global box
     * index is, the higher precedence the box has.  With periodic
     * boundaries, for cells in the same box, those near the lower corner
     * have higher precedence than those near the upper corner.
     *
     * \param scomp starting component
     * \param ncomp number of components
     * \param period periodic length if it's non-zero
     */
    void OverrideSync (int scomp, int ncomp, const Periodicity& period);
    /**
     * \brief Split-phase version of OverrideSync.
     *
     * OverrideSync_nowait starts the synchronization and OverrideSync_finish
     * completes it.  On GPUs, the two calls must be made within the same
     * external-stream region (if any), because the temporary storage created
     * by OverrideSync_nowait is released in a stream-ordered fashion.
     */
    void OverrideSync_nowait (const Periodicity& period = Periodicity::NonPeriodic());
    void OverrideSync_nowait (int scomp, int ncomp, const Periodicity& period);
    void OverrideSync_finish ();

    /**
    * \ingroup amrex_fabarray_communication
    * \brief Sum values in overlapped cells.
    *
    * The destination is limited to valid cells. Note that being
    * deterministic is not the same as data consistency on shared nodes. If
    * you want data consistency on shared nodes, you can call OverrideSync
    * after this. Sometimes, you can also wait till you need to do ghost
    * cell exchanges, and you can then call FillBoundaryAndSync to do both.
    */
    void SumBoundary (const Periodicity& period = Periodicity::NonPeriodic(),
                      bool deterministic = false);
    /// \ingroup amrex_fabarray_communication
    void SumBoundary (int scomp, int ncomp, const Periodicity& period = Periodicity::NonPeriodic(),
                      bool deterministic = false);
    void SumBoundary_nowait (const Periodicity& period = Periodicity::NonPeriodic(),
                             bool deterministic = false);
    void SumBoundary_nowait (int scomp, int ncomp, const Periodicity& period = Periodicity::NonPeriodic(),
                             bool deterministic = false);

    /**
    * \ingroup amrex_fabarray_communication
    * \brief Sum values in overlapped cells.
    *
    * The destination is limited to valid + ngrow cells. Note that being
    * deterministic is not the same as data consistency on shared nodes. If
    * you want data consistency on shared nodes, you can call OverrideSync
    * after this. Sometimes, you can also wait till you need to do ghost
    * cell exchanges, and you can then call FillBoundaryAndSync to do both.
    */
    void SumBoundary (int scomp, int ncomp, IntVect const& nghost,
                      const Periodicity& period = Periodicity::NonPeriodic(),
                      bool deterministic = false);
    void SumBoundary_nowait (int scomp, int ncomp, IntVect const& nghost,
                             const Periodicity& period = Periodicity::NonPeriodic(),
                             bool deterministic = false);

    /**
    * \ingroup amrex_fabarray_communication
    * \brief Sum values in overlapped cells.
    *
    * For computing the overlap, the dst is grown by dst_ngrow, while the
    * src uses src_ngrow. Note that being deterministic is not the same as
    * data consistency on shared nodes. If you want data consistency on
    * shared nodes, you can call OverrideSync after this. Sometimes, you can
    * also wait till you need to do ghost cell exchanges, and you can then
    * call FillBoundaryAndSync to do both.
    */
    void SumBoundary (int scomp, int ncomp, IntVect const& src_nghost, IntVect const& dst_nghost,
                      const Periodicity& period = Periodicity::NonPeriodic(),
                      bool deterministic = false);
    void SumBoundary_nowait (int scomp, int ncomp, IntVect const& src_nghost, IntVect const& dst_nghost,
                             const Periodicity& period = Periodicity::NonPeriodic(),
                             bool deterministic = false);
    void SumBoundary_finish ();

    /**
     * \ingroup amrex_fabarray_communication
     * \brief Fill ghost cells with values from their corresponding cells
     * across periodic boundaries, regardless of whether the corresponding
     * cells are valid.
     *
     * This differs from FillBoundary, which only fills from valid cells
     * unless setFaceGhostSource() is used.  The BoxArray is allowed to be
     * overlapping.
    */
    void EnforcePeriodicity (const Periodicity& period);
    /// \ingroup amrex_fabarray_communication
    void EnforcePeriodicity (int scomp, int ncomp, const Periodicity& period);
    /// \ingroup amrex_fabarray_communication
    void EnforcePeriodicity (int scomp, int ncomp, const IntVect& nghost,
                             const Periodicity& period);

    // covered   : ghost cells covered by valid cells of this FabArray
    //             (including periodically shifted valid cells)
    // notcovered: ghost cells not covered by valid cells
    //             (including ghost cells outside periodic boundaries)
    // physbnd   : boundary cells outside the domain (excluding periodic boundaries)
    // interior  : interior cells (i.e., valid cells)
    template <class F=FAB>
    requires (BaseFabType<F>)
    void BuildMask (const Box& phys_domain, const Periodicity& period,
                    value_type covered, value_type notcovered,
                    value_type physbnd, value_type interior);

    // The following are private functions.  But we have to make them public for cuda.

    template <typename BUF=value_type, class F=FAB>
    requires (BaseFabType<F>)
    void FBEP_nowait (int scomp, int ncomp, const IntVect& nghost,
                      const Periodicity& period, bool cross,
                      bool enforce_periodicity_only = false,
                      bool override_sync = false,
                      IntVect const& sumboundary_src_nghost = IntVect(-1),
                      bool deterministic = false);

    void FB_local_copy_cpu (const FB& TheFB, int scomp, int ncomp);
    void FB_local_add_cpu (const FB& TheFB, int scomp, int ncomp);
    void PC_local_cpu (const CPC& thecpc, FabArray<FAB> const& src,
                       int scomp, int dcomp, int ncomp, CpOp op);

    template <class F=FAB>
    requires (BaseFabType<F>)
    void setVal (value_type val, const CommMetaData& thecmd, int scomp, int ncomp);

    template <class F=FAB>
    requires (BaseFabType<F>)
    LayoutData<int> RecvLayoutMask (const CommMetaData& thecmd);

#ifdef AMREX_USE_GPU

    TagVector<Array4CopyTag<value_type>> const*
    FB_get_local_copy_tag_vector (const FB& TheFB);

    void FB_local_copy_gpu (const FB& TheFB, int scomp, int ncomp);
    void FB_local_add_gpu (const FB& TheFB, int scomp, int ncomp, bool deterministic);
    void PC_local_gpu (const CPC& thecpc, FabArray<FAB> const& src,
                       int scomp, int dcomp, int ncomp, CpOp op, bool deterministic);

    void CMD_local_setVal_gpu (value_type x, const CommMetaData& thecmd, int scomp, int ncomp);
    void CMD_remote_setVal_gpu (value_type x, const CommMetaData& thecmd, int scomp, int ncomp);

#if defined(__CUDACC__)

    void FB_local_copy_cuda_graph_1 (const FB& TheFB, int scomp, int ncomp);
    void FB_local_copy_cuda_graph_n (const FB& TheFB, int scomp, int ncomp);

#endif
#endif

#ifdef AMREX_USE_MPI

#ifdef AMREX_USE_GPU
#if defined(__CUDACC__)

    void FB_pack_send_buffer_cuda_graph (const FB& TheFB, int scomp, int ncomp,
                                         Vector<char*>& send_data,
                                         Vector<std::size_t> const& send_size,
                                         Vector<const CopyComTagsContainer*> const& send_cctc);

    void FB_unpack_recv_buffer_cuda_graph (const FB& TheFB, int dcomp, int ncomp,
                                           Vector<char*> const& recv_data,
                                           Vector<std::size_t> const& recv_size,
                                           Vector<const CopyComTagsContainer*> const& recv_cctc,
                                           bool is_thread_safe);

#endif

    template <typename BUF = value_type>
    static void pack_send_buffer_gpu (FabArray<FAB> const& src, int scomp, int ncomp,
                                      Vector<char*> const& send_data,
                                      Vector<std::size_t> const& send_size,
                                      Vector<const CopyComTagsContainer*> const& send_cctc,
                                      std::uint64_t id);

    /**
     * \brief Unpack received messages into dst on the GPU.
     *
     * The stream is synchronized before returning, except on the
     * thread-safe or atomic path inside a Gpu::NoSyncRegion. There the
     * caller must release recv_data in stream order (e.g. Gpu::freeAsync)
     * or synchronize before freeing it.
     */
    template <typename BUF = value_type>
    static void unpack_recv_buffer_gpu (FabArray<FAB>& dst, int dcomp, int ncomp,
                                        Vector<char*> const& recv_data,
                                        Vector<std::size_t> const& recv_size,
                                        Vector<const CopyComTagsContainer*> const& recv_cctc,
                                        CpOp op, bool is_thread_safe,
                                        std::uint64_t id, bool deterministic);

    template <typename BUF>
    TagVector<CommRecvBufTag<value_type>> const*
    get_recv_copy_tag_vector (Vector<char*> const& recv_data,
                              Vector<std::size_t> const& recv_size,
                              Vector<CopyComTagsContainer const*> const& recv_cctc,
                              int ncomp, std::uint64_t id);

    template <typename BUF>
    TagVector<CommSendBufTag<value_type>> const*
    get_send_copy_tag_vector (Vector<char*> const& send_data,
                              Vector<std::size_t> const& send_size,
                              Vector<CopyComTagsContainer const*> const& send_cctc,
                              int ncomp, std::uint64_t id) const;

#ifdef AMREX_FB_UNPACK_ON_ARRIVAL
    template <typename BUF>
    FBOnArrivalMeta<FAB>* FB_on_arrival_meta (const FB& TheFB, int ncomp);

    template <typename BUF>
    void FB_on_arrival_nowait (const FB& TheFB, int scomp, int ncomp, int SeqNum,
                               bool sumboundary);

    template <typename BUF>
    void FB_on_arrival_finish ();
#endif

#endif

    template <typename BUF = value_type>
    static void pack_send_buffer_cpu (FabArray<FAB> const& src, int scomp, int ncomp,
                                      Vector<char*> const& send_data,
                                      Vector<std::size_t> const& send_size,
                                      Vector<const CopyComTagsContainer*> const& send_cctc);

    template <typename BUF = value_type>
    static void unpack_recv_buffer_cpu (FabArray<FAB>& dst, int dcomp, int ncomp,
                                        Vector<char*> const& recv_data,
                                        Vector<std::size_t> const& recv_size,
                                        Vector<const CopyComTagsContainer*> const& recv_cctc,
                                        CpOp op, bool is_thread_safe);

#endif

    /**
     * \ingroup amrex_fabarray_communication
     * \brief Return infinity norm.  A NaN counts as infinity.
     *
     * \param comp           starting component
     * \param ncomp          number of components
     * \param nghost         number of ghost cells
     * \param local          If true, MPI communication is skipped.
     * \param ignore_covered ignore covered cells. Only relevant for cell-centered EB data.
     * \warning Unless \p local is true, this routine performs an MPI collective
     * and every rank in the current active MPI communicator must participate.
     */
    template <typename F=FAB>
    requires (BaseFabType<F>)
    typename F::value_type
    norminf (int comp, int ncomp, IntVect const& nghost, bool local = false,
             [[maybe_unused]] bool ignore_covered = false) const;

    /**
     * \ingroup amrex_fabarray_communication
     * \brief Return infinity norm in masked region.  A NaN counts as infinity.
     *
     * \param mask   only mask=true region is included
     * \param comp   starting component
     * \param ncomp  number of components
     * \param nghost number of ghost cells
     * \param local  If true, MPI communication is skipped.
     * \warning Unless \p local is true, this routine performs an MPI collective
     * and every rank in the current active MPI communicator must participate.
     */
    template <typename IFAB, typename F=FAB>
    requires (BaseFabType<F>)
    typename F::value_type
    norminf (FabArray<IFAB> const& mask, int comp, int ncomp, IntVect const& nghost,
             bool local = false) const;

protected:

    std::unique_ptr<FabFactory<FAB> > m_factory;
    DataAllocator m_dallocator;
    //! Arena from FabArray(Arena*), used by define when MFInfo has none.
    Arena* m_default_arena = nullptr;
    std::unique_ptr<detail::SingleChunkArena> m_single_chunk_arena;
    Long m_single_chunk_size = 0;

    //! Free the cached Array4s so that they are rebuilt by the next arrays() call.
    void clear_arrays ();

    //! has define() been called?
    bool define_function_called = false;

    //
    //! The data.
    std::vector<FAB*> m_fabs_v;

#ifdef AMREX_USE_GPU
    mutable void* m_dp_arrays = nullptr;
#ifdef AMREX_USE_LOOM
    mutable void* m_dp_loom_entries = nullptr;
#endif
#endif
    mutable void* m_hp_arrays = nullptr;
    mutable MultiArray4<value_type> m_arrays;
    mutable MultiArray4<value_type const> m_const_arrays;

    Vector<std::string> m_tags;

    //! for shared memory
    struct ShMem {

        ShMem () noexcept = default;

        ~ShMem () { // NOLINT
#if defined(BL_USE_MPI3)
            if (win != MPI_WIN_NULL) { MPI_Win_free(&win); }
#endif
#ifdef BL_USE_TEAM
            if (alloc) {
                amrex::update_fab_stats(-n_points, -n_values, sizeof(value_type));
            }
#endif
        }
        ShMem (ShMem&& rhs) noexcept
                 : alloc(rhs.alloc), n_values(rhs.n_values), n_points(rhs.n_points)
#if defined(BL_USE_MPI3)
                 , win(rhs.win)
#endif
        {
            rhs.alloc = false;
#if defined(BL_USE_MPI3)
            rhs.win = MPI_WIN_NULL;
#endif
        }
        ShMem& operator= (ShMem&& rhs) noexcept {
            if (&rhs != this) {
                alloc = rhs.alloc;
                n_values = rhs.n_values;
                n_points = rhs.n_points;
                rhs.alloc = false;
#if defined(BL_USE_MPI3)
                win = rhs.win;
                rhs.win = MPI_WIN_NULL;
#endif
            }
            return *this;
        }
        ShMem (const ShMem&) = delete;
        ShMem& operator= (const ShMem&) = delete;
        bool  alloc{false};
        Long  n_values{0};
        Long  n_points{0};
#if defined(BL_USE_MPI3)
        MPI_Win win = MPI_WIN_NULL;
#endif
    };
    ShMem shmem;

    bool SharedMemory () const noexcept { return shmem.alloc; }

private:
    using Iterator = typename std::vector<FAB*>::iterator;

    void AllocFabs (const FabFactory<FAB>& factory, Arena* ar,
                    const Vector<std::string>& tags,
                    bool alloc_single_chunk);

    void setFab_assert (int K, FAB const& fab) const;

    template <class F=FAB>
    requires (BaseFabType<F>)
    void build_arrays () const;

    void clear_fab_caches ();

#ifdef AMREX_USE_GPU
    std::map<std::uint64_t,
             std::unique_ptr<TagVector<Array4CopyTag<value_type>>>>
        m_fb_local_copy_handler;

    using RecvSendCopyHandlerKey = std::tuple<std::uint64_t,std::size_t,int>;
    std::map<RecvSendCopyHandlerKey,
             std::unique_ptr<TagVector<CommRecvBufTag<value_type>>>>
        m_recv_copy_handler;
    mutable std::map<RecvSendCopyHandlerKey,
                     std::unique_ptr<TagVector<CommSendBufTag<value_type>>>>
        m_send_copy_handler;
#endif
#ifdef AMREX_FB_UNPACK_ON_ARRIVAL
    std::map<RecvSendCopyHandlerKey, std::unique_ptr<FBOnArrivalMeta<FAB>>> m_fb_on_arrival_meta;
#endif

public:

#ifdef BL_USE_MPI

    //! Prepost nonblocking receives
    template <typename BUF=value_type>
    static void PostRcvs (const MapOfCopyComTagContainers&       RcvTags,
                   char*&                                 the_recv_data,
                   Vector<char*>&                         recv_data,
                   Vector<std::size_t>&                   recv_size,
                   Vector<int>&                           recv_from,
                   Vector<MPI_Request>&                   recv_reqs,
                   int                                    ncomp,
                   int                                    SeqNum);

    template <typename BUF=value_type>
    [[nodiscard]]
    static TheFaArenaPointer PostRcvs (const MapOfCopyComTagContainers&       RcvTags,
                   Vector<char*>&                         recv_data,
                   Vector<std::size_t>&                   recv_size,
                   Vector<int>&                           recv_from,
                   Vector<MPI_Request>&                   recv_reqs,
                   int                                    ncomp,
                   int                                    SeqNum);

    template <typename BUF=value_type>
    static void PrepareSendBuffers (const MapOfCopyComTagContainers&     SndTags,
                             char*&                               the_send_data,
                             Vector<char*>&                       send_data,
                             Vector<std::size_t>&                 send_size,
                             Vector<int>&                         send_rank,
                             Vector<MPI_Request>&                 send_reqs,
                             Vector<const CopyComTagsContainer*>& send_cctc,
                             int                                  ncomp);

    template <typename BUF=value_type>
    [[nodiscard]]
    static TheFaArenaPointer PrepareSendBuffers (const MapOfCopyComTagContainers&     SndTags,
                             Vector<char*>&                       send_data,
                             Vector<std::size_t>&                 send_size,
                             Vector<int>&                         send_rank,
                             Vector<MPI_Request>&                 send_reqs,
                             Vector<const CopyComTagsContainer*>& send_cctc,
                             int                                  ncomp);

    static void PostSnds (Vector<char*> const&       send_data,
                          Vector<std::size_t> const& send_size,
                          Vector<int> const&         send_rank,
                          Vector<MPI_Request>&       send_reqs,
                          int                        SeqNum);
#endif

    std::unique_ptr<FBData<FAB>> fbd;
    std::unique_ptr<PCData<FAB>> pcd;

    // Pointer to temporary fab used in non-blocking amrex::OverrideSync
    std::unique_ptr< FabArray<FAB> > os_temp;

    /**
     * \brief y += a*x
     *
     * \param y      FabArray y
     * \param a      scalar a
     * \param x      FabArray x
     * \param xcomp  starting component of x
     * \param ycomp  starting component of y
     * \param ncomp  number of components
     * \param nghost number of ghost cells
     */
    template <class F=FAB>
    requires (BaseFabType<F>)
    static void Saxpy (FabArray<FAB>& y, value_type a, FabArray<FAB> const& x,
                       int xcomp, int ycomp, int ncomp, IntVect const& nghost);

    /**
     * \brief y = x + a*y
     *
     * \param y      FabArray y
     * \param a      scalar a
     * \param x      FabArray x
     * \param xcomp  starting component of x
     * \param ycomp  starting component of y
     * \param ncomp  number of components
     * \param nghost number of ghost cells
     */
    template <class F=FAB>
    requires (BaseFabType<F>)
    static void Xpay (FabArray<FAB>& y, value_type a, FabArray<FAB> const& x,
                      int xcomp, int ycomp, int ncomp, IntVect const& nghost);

    /**
     * \brief dst = a*x + b*y
     *
     * \param dst     destination FabArray
     * \param a       scalar a
     * \param x       FabArray x
     * \param xcomp   starting component of x
     * \param b       scalar b
     * \param y       FabArray y
     * \param ycomp   starting component of y
     * \param dstcomp starting component of destination
     * \param numcomp number of components
     * \param nghost  number of ghost cells
     */
    template <class F=FAB>
    requires (BaseFabType<F>)
    static void LinComb (FabArray<FAB>& dst,
                         value_type a, const FabArray<FAB>& x, int xcomp,
                         value_type b, const FabArray<FAB>& y, int ycomp,
                         int dstcomp, int numcomp, const IntVect& nghost);

    /**
     * \brief y = x2+a2*(y+a1*x1)
     *
     * \param y      FabArray y
     * \param a1     scalar a1
     * \param x1     FabArray x1
     * \param a2     scalar a2
     * \param x2     FabArray x2
     * \param xcomp  starting component of x
     * \param ycomp  starting component of y
     * \param ncomp  number of components
     * \param nghost number of ghost cells
     */
    template <class F=FAB>
    requires (BaseFabType<F>)
    static void Saxpy_Xpay (FabArray<FAB>& y, value_type a1, FabArray<FAB> const& x1,
                            value_type a2, FabArray<FAB> const& x2,
                            int xcomp, int ycomp, int ncomp, IntVect const& nghost);

    /**
     * \brief y1 += a1*x1; y2 += a2*x2;
     *
     * \param y1     FabArray y1
     * \param a1     scalar a1
     * \param x1     FabArray x1
     * \param y2     FabArray y2
     * \param a2     scalar a2
     * \param x2     FabArray x2
     * \param xcomp  starting component of x1, x2
     * \param ycomp  starting component of y1, y2
     * \param ncomp  number of components
     * \param nghost number of ghost cells
     */
    template <class F=FAB>
    requires (BaseFabType<F>)
    static void Saxpy_Saxpy (FabArray<FAB>& y1, value_type a1, FabArray<FAB> const& x1,
                             FabArray<FAB>& y2, value_type a2, FabArray<FAB> const& x2,
                             int xcomp, int ycomp, int ncomp, IntVect const& nghost);

    /**
     * \brief y1 += a1*y2; y2 += a2*x;
     *
     * \param y1     FabArray y1
     * \param a1     scalar a1
     * \param y2     FabArray y2
     * \param a2     scalar a2
     * \param x      FabArray x
     * \param xcomp  starting component of x
     * \param ycomp  starting component of y1, y2
     * \param ncomp  number of components
     * \param nghost number of ghost cells
     */
    template <class F=FAB>
    requires (BaseFabType<F>)
    static void Saypy_Saxpy (FabArray<FAB>& y1, value_type a1,
                             FabArray<FAB>& y2, value_type a2, FabArray<FAB> const& x,
                             int xcomp, int ycomp, int ncomp, IntVect const& nghost);
};

}

#include <AMReX_FabArrayCommI.H>

namespace amrex {

template <class FAB>
bool
FabArray<FAB>::defined (int K) const noexcept
{
    int li = localindex(K);
    if (li >= 0 && li < std::ssize(m_fabs_v) && m_fabs_v[li] != nullptr) {
        return true;
    }
    else {
        return false;
    }
}

template <class FAB>
bool
FabArray<FAB>::defined (const MFIter& mfi) const noexcept
{
    int li = mfi.LocalIndex();
    if (li < std::ssize(m_fabs_v) && m_fabs_v[li] != nullptr) {
        return true;
    }
    else {
        return false;
    }
}

template <class FAB>
FAB*
FabArray<FAB>::fabPtr (const MFIter& mfi) noexcept
{
    AMREX_ASSERT(mfi.LocalIndex() < indexArray.size());
    AMREX_ASSERT(DistributionMap() == mfi.DistributionMap());
    int li = mfi.LocalIndex();
    return m_fabs_v[li];
}

template <class FAB>
FAB const*
FabArray<FAB>::fabPtr (const MFIter& mfi) const noexcept
{
    AMREX_ASSERT(mfi.LocalIndex() < indexArray.size());
    AMREX_ASSERT(DistributionMap() == mfi.DistributionMap());
    int li = mfi.LocalIndex();
    return m_fabs_v[li];
}

template <class FAB>
FAB*
FabArray<FAB>::fabPtr (int K) noexcept
{
    int li = localindex(K);
    AMREX_ASSERT(li >=0 && li < indexArray.size());
    return m_fabs_v[li];
}

template <class FAB>
FAB const*
FabArray<FAB>::fabPtr (int K) const noexcept
{
    int li = localindex(K);
    AMREX_ASSERT(li >=0 && li < indexArray.size());
    return m_fabs_v[li];
}

template <class FAB>
template <class F>
requires (BaseFabType<F>)
void
FabArray<FAB>::build_arrays () const
{
    using A = Array4<value_type>;
    using AC = Array4<value_type const>;
    static_assert(sizeof(A) == sizeof(AC), "sizeof(Array4<T>) != sizeof(Array4<T const>)");
    if (!m_hp_arrays && local_size() > 0) {
        const int n = local_size();
#ifdef AMREX_USE_GPU
        m_hp_arrays = (void*)The_Pinned_Arena()->alloc(n*2*sizeof(A));
        m_dp_arrays = (void*)The_Arena()->alloc(n*2*sizeof(A));
#else
        m_hp_arrays = std::malloc(n*2*sizeof(A));
#endif
        for (int li = 0; li < n; ++li) {
            if (m_fabs_v[li]) {
                new ((A*)m_hp_arrays+li) A(m_fabs_v[li]->array());
                new ((AC*)m_hp_arrays+li+n) AC(m_fabs_v[li]->const_array());
            } else {
                new ((A*)m_hp_arrays+li) A{};
                new ((AC*)m_hp_arrays+li+n) AC{};
            }
        }
        m_arrays.hp = (A*)m_hp_arrays;
        m_const_arrays.hp = (AC*)m_hp_arrays + n;
#ifdef AMREX_USE_GPU
        m_arrays.dp = (A*)m_dp_arrays;
        m_const_arrays.dp = (AC*)m_dp_arrays + n;
        Gpu::htod_memcpy_async(m_dp_arrays, m_hp_arrays, n*2*sizeof(A));
#ifdef AMREX_USE_LOOM
        {
            using E = typename MultiArray4<value_type>::LoomEntry;
            using EC = typename MultiArray4<value_type const>::LoomEntry;
            static_assert(sizeof(E) == sizeof(EC));
            value_type* base = nullptr;
            for (int li = 0; li < n; ++li) {
                auto* p = ((A*)m_hp_arrays)[li].p;
                if (p && (!base || p < base)) { base = p; }
            }
            std::vector<E> entries(2*n);
            for (int li = 0; li < n; ++li) {
                A const& a = ((A*)m_hp_arrays)[li];
                E e{0, a.stride, a.begin, a.end};
                if (a.p) { e.offset = static_cast<Long>(a.p - base); }
                entries[li] = e;
                entries[li+n] = e;
            }
            m_dp_loom_entries = The_Arena()->alloc(2*n*sizeof(E));
            // Asynchronous: the LOOM runtime stages pageable host-to-device
            // sources at the call, so |entries| may go out of scope, and
            // kernels on this stream are ordered after the copy.
            Gpu::htod_memcpy_async(m_dp_loom_entries, entries.data(), 2*n*sizeof(E));
            m_arrays.base = base;
            m_arrays.dt = (E const*)m_dp_loom_entries;
            m_arrays.valid = true;
            m_const_arrays.base = base;
            m_const_arrays.dt = (EC const*)((E const*)m_dp_loom_entries + n);
            m_const_arrays.valid = true;
        }
#endif
        // The pinned buffer is not modified after this point and is freed
        // in stream order by clear_arrays(), so kernels launched on the
        // current stream are correctly ordered after the copy without a
        // host sync. MFIter and StreamIter synchronize the current stream
        // before switching to other streams, so we only need to sync here
        // if we are already inside a multi-stream MFIter loop, where later
        // iterations may use the arrays on a different stream.
        if (!Gpu::inNoSyncRegion() && Gpu::numGpuStreams() > 1 &&
            MFIter::currentDepth() > 0)
        {
            Gpu::streamSynchronize();
        } else if (Gpu::inStreamOrderedRegion() && Gpu::numGpuStreams() > 1 &&
                   MFIter::currentDepth() > 0)
        {
            // Ordered on the GPU instead: the loop's other streams wait for the copy.
            Gpu::Device::streamsWaitCurrent();
        }
#endif
    }
}

template <class FAB>
void
FabArray<FAB>::clear_arrays ()
{
#ifdef AMREX_USE_GPU
    // The host-to-device copy of the Array4s issued in build_arrays() is
    // asynchronous and is not synchronized when we are in a NoSync region.
    // Use stream-ordered frees so that the pinned and device buffers are not
    // reused before the copy and any kernels using them have completed.
    if (m_hp_arrays) {
        Gpu::freeAsync(The_Pinned_Arena(), m_hp_arrays);
        Gpu::freeAsync(The_Arena(), m_dp_arrays);
    }
    m_dp_arrays = nullptr;
#ifdef AMREX_USE_LOOM
    if (m_dp_loom_entries) {
        Gpu::freeAsync(The_Arena(), m_dp_loom_entries);
        m_dp_loom_entries = nullptr;
    }
    m_arrays = MultiArray4<value_type>{};
    m_const_arrays = MultiArray4<value_type const>{};
#endif
#else
    std::free(m_hp_arrays);
#endif
    m_hp_arrays = nullptr;
    m_arrays.hp = nullptr;
    m_const_arrays.hp = nullptr;
}

template <class FAB>
void
FabArray<FAB>::clear_fab_caches ()
{
    clear_arrays();
#ifdef AMREX_USE_GPU
    m_fb_local_copy_handler.clear();
    m_recv_copy_handler.clear();
    m_send_copy_handler.clear();
#endif
#ifdef AMREX_FB_UNPACK_ON_ARRIVAL
    m_fb_on_arrival_meta.clear();
#endif
}

template <class FAB>
[[nodiscard]]
FAB*
FabArray<FAB>::release (int K)
{
    const int li = localindex(K);
    if (li >= 0 && li < std::ssize(m_fabs_v) && m_fabs_v[li] != nullptr) {
        AMREX_ASSERT(m_single_chunk_arena == nullptr);
        Long nbytes = amrex::nBytesOwned(*m_fabs_v[li]);
        if (nbytes > 0) {
            for (auto const& t : m_tags) {
                updateMemUsage(t, -nbytes, nullptr);
            }
        }
        clear_fab_caches();
        return std::exchange(m_fabs_v[li], nullptr);
    } else {
        return nullptr;
    }
}

template <class FAB>
[[nodiscard]]
FAB*
FabArray<FAB>::release (const MFIter& mfi)
{
    const int li = mfi.LocalIndex();
    if (li >= 0 && li < std::ssize(m_fabs_v) && m_fabs_v[li] != nullptr) {
        AMREX_ASSERT(m_single_chunk_arena == nullptr);
        Long nbytes = amrex::nBytesOwned(*m_fabs_v[li]);
        if (nbytes > 0) {
            for (auto const& t : m_tags) {
                updateMemUsage(t, -nbytes, nullptr);
            }
        }
        clear_fab_caches();
        return std::exchange(m_fabs_v[li], nullptr);
    } else {
        return nullptr;
    }
}

template <class FAB>
void
FabArray<FAB>::clear ()
{
    if (define_function_called)
    {
        define_function_called = false;
        clearThisBD();  //!< addThisBD is called in define
    }

    Long nbytes = 0L;
    for (auto *x : m_fabs_v) {
        if (x) {
            nbytes += amrex::nBytesOwned(*x);
            m_factory->destroy(x);
        }
    }
    m_fabs_v.clear();
    clear_arrays();
    m_factory.reset();
    m_dallocator.m_arena = m_default_arena;
    // no need to clear the non-blocking fillboundary stuff

    if (nbytes > 0) {
        for (auto const& t : m_tags) {
            updateMemUsage(t, -nbytes, nullptr);
        }
    }

    if (m_single_chunk_arena) {
        m_single_chunk_arena.reset();
    }
    m_single_chunk_size = 0;

    m_tags.clear();

#ifdef AMREX_USE_GPU
    m_fb_local_copy_handler.clear();
    m_recv_copy_handler.clear();
    m_send_copy_handler.clear();
#endif
#ifdef AMREX_FB_UNPACK_ON_ARRIVAL
    m_fb_on_arrival_meta.clear();
#endif

    FabArrayBase::clear();
}

template <class FAB>
template <BaseFabType SFAB, BaseFabType DFAB>
requires (std::is_convertible_v<typename SFAB::value_type, typename DFAB::value_type>)
void
FabArray<FAB>::LocalCopy (FabArray<SFAB> const& src, int scomp, int dcomp, int ncomp,
                          IntVect const& nghost)
{
    amrex::Copy(*this, src, scomp, dcomp, ncomp, nghost);
}

template <class FAB>
template <class F>
requires (BaseFabType<F>)
void
FabArray<FAB>::LocalAdd (FabArray<FAB> const& src, int scomp, int dcomp, int ncomp,
                         IntVect const& nghost)
{
    amrex::Add(*this, src, scomp, dcomp, ncomp, nghost);
}

template <class FAB>
template <class F>
requires (BaseFabType<F>)
void
FabArray<FAB>::setVal (value_type val, int nghost)
{
    setVal(val,0,n_comp,IntVect(nghost));
}

template <class FAB>
template <class F>
requires (BaseFabType<F>)
void
FabArray<FAB>::setVal (value_type val, const IntVect& nghost)
{
    setVal(val,0,n_comp,nghost);
}

template <class FAB>
template <class F>
requires (BaseFabType<F>)
void
FabArray<FAB>::setVal (value_type val, const Box& region, int nghost)
{
    setVal(val,region,0,n_comp,IntVect(nghost));
}

template <class FAB>
template <class F>
requires (BaseFabType<F>)
void
FabArray<FAB>::setVal (value_type val, const Box& region, const IntVect& nghost)
{
    setVal(val,region,0,n_comp,nghost);
}

template <class FAB>
FabArray<FAB>::FabArray () noexcept
    : shmem()
{
    m_FA_stats.recordBuild();
}

template <class FAB>
FabArray<FAB>::FabArray (Arena* a) noexcept
    : m_dallocator(a),
      m_default_arena(a),
      shmem()
{
    m_FA_stats.recordBuild();
}

template <class FAB>
FabArray<FAB>::FabArray (const BoxArray&            bxs,
                         const DistributionMapping& dm,
                         int                        nvar,
                         int                        ngrow,
                         const MFInfo&              info,
                         const FabFactory<FAB>&     factory)
    : FabArray<FAB>(bxs,dm,nvar,IntVect(ngrow),info,factory)
{}

template <class FAB>
FabArray<FAB>::FabArray (const BoxArray&            bxs,
                         const DistributionMapping& dm,
                         int                        nvar,
                         const IntVect&             ngrow,
                         const MFInfo&              info,
                         const FabFactory<FAB>&     factory)
    : m_factory(factory.clone()),
      shmem()
{
    m_FA_stats.recordBuild();
    define(bxs,dm,nvar,ngrow,info,*m_factory);
}

template <class FAB>
FabArray<FAB>::FabArray (const FabArray<FAB>& rhs, MakeType maketype, int scomp, int ncomp)
    : m_factory(rhs.Factory().clone()),
      shmem()
{
    m_FA_stats.recordBuild();
    define(rhs.boxArray(), rhs.DistributionMap(), ncomp, rhs.nGrowVect(),
           MFInfo().SetAlloc(false), *m_factory);

    if (maketype == amrex::make_alias)
    {
        for (int i = 0, n = indexArray.size(); i < n; ++i) {
            auto const& rhsfab = *(rhs.m_fabs_v[i]);
            m_fabs_v.push_back(m_factory->create_alias(rhsfab, scomp, ncomp));
        }
    }
    else
    {
        amrex::Abort("FabArray: unknown MakeType");
    }
}

template <class FAB>
FabArray<FAB>::FabArray (FabArray<FAB>&& rhs) noexcept
    : FabArrayBase (static_cast<FabArrayBase&&>(rhs))
    , m_factory    (std::move(rhs.m_factory))
    , m_dallocator (rhs.m_dallocator)
    , m_default_arena(rhs.m_default_arena)
    , m_single_chunk_arena(std::move(rhs.m_single_chunk_arena))
    , m_single_chunk_size(std::exchange(rhs.m_single_chunk_size,0))
    , define_function_called(rhs.define_function_called)
    , m_fabs_v     (std::move(rhs.m_fabs_v))
#ifdef AMREX_USE_GPU
    , m_dp_arrays  (std::exchange(rhs.m_dp_arrays, nullptr))
#ifdef AMREX_USE_LOOM
    , m_dp_loom_entries (std::exchange(rhs.m_dp_loom_entries, nullptr))
#endif
#endif
    , m_hp_arrays  (std::exchange(rhs.m_hp_arrays, nullptr))
    , m_arrays     (rhs.m_arrays)
    , m_const_arrays(rhs.m_const_arrays)
    , m_tags       (std::move(rhs.m_tags))
    , shmem        (std::move(rhs.shmem))
#ifdef AMREX_USE_GPU
    , m_fb_local_copy_handler(std::move(rhs.m_fb_local_copy_handler))
    , m_recv_copy_handler(std::move(rhs.m_recv_copy_handler))
    , m_send_copy_handler(std::move(rhs.m_send_copy_handler))
#endif
#ifdef AMREX_FB_UNPACK_ON_ARRIVAL
    , m_fb_on_arrival_meta(std::move(rhs.m_fb_on_arrival_meta))
#endif
    // no need to worry about the data used in non-blocking FillBoundary.
{
    m_FA_stats.recordBuild();
    rhs.define_function_called = false; // the responsibility of clear BD has been transferred.
    rhs.m_fabs_v.clear(); // clear the data pointers so that rhs.clear does not delete them.
    rhs.clear();
}

template <class FAB>
FabArray<FAB>&
FabArray<FAB>::operator= (FabArray<FAB>&& rhs) noexcept
{
    if (&rhs != this)
    {
        clear();

        FabArrayBase::operator=(static_cast<FabArrayBase&&>(rhs));
        m_factory = std::move(rhs.m_factory);
        m_dallocator = rhs.m_dallocator;
        m_default_arena = rhs.m_default_arena;
        m_single_chunk_arena = std::move(rhs.m_single_chunk_arena);
        std::swap(m_single_chunk_size, rhs.m_single_chunk_size);
        define_function_called = rhs.define_function_called;
        std::swap(m_fabs_v, rhs.m_fabs_v);
#ifdef AMREX_USE_GPU
        std::swap(m_dp_arrays, rhs.m_dp_arrays);
#ifdef AMREX_USE_LOOM
        std::swap(m_dp_loom_entries, rhs.m_dp_loom_entries);
#endif
#endif
        std::swap(m_hp_arrays, rhs.m_hp_arrays);
        m_arrays = rhs.m_arrays;
        m_const_arrays = rhs.m_const_arrays;
        std::swap(m_tags, rhs.m_tags);
        shmem = std::move(rhs.shmem);
#ifdef AMREX_USE_GPU
        std::swap(m_fb_local_copy_handler, rhs.m_fb_local_copy_handler);
        std::swap(m_recv_copy_handler, rhs.m_recv_copy_handler);
        std::swap(m_send_copy_handler, rhs.m_send_copy_handler);
#endif
#ifdef AMREX_FB_UNPACK_ON_ARRIVAL
        std::swap(m_fb_on_arrival_meta, rhs.m_fb_on_arrival_meta);
#endif

        rhs.define_function_called = false;
        rhs.m_fabs_v.clear();
        rhs.m_tags.clear();
        rhs.clear();
    }
    return *this;
}

template <class FAB>
FabArray<FAB>::~FabArray ()
{
    m_FA_stats.recordDelete();
    clear();
}

template <class FAB>
bool
FabArray<FAB>::ok () const
{
    if (!define_function_called) { return false; }

    int isok = 1;

    for (MFIter fai(*this); fai.isValid() && isok; ++fai)
    {
        if (defined(fai))
        {
            if (get(fai).box() != fabbox(fai.index()))
            {
                isok = 0;
            }
        }
        else
        {
            isok = 0;
        }
    }

    ParallelAllReduce::Min(isok, ParallelContext::CommunicatorSub());

    return isok == 1;
}

template <class FAB>
bool
FabArray<FAB>::isDefined () const
{
    return define_function_called;
}

template <class FAB>
void
FabArray<FAB>::define (const BoxArray&            bxs,
                       const DistributionMapping& dm,
                       int                        nvar,
                       int                        ngrow,
                       const MFInfo&              info,
                       const FabFactory<FAB>&     a_factory)
{
    define(bxs,dm,nvar,IntVect(ngrow),info,a_factory);
}

template <class FAB>
void
FabArray<FAB>::define (const BoxArray&            bxs,
                       const DistributionMapping& dm,
                       int                        nvar,
                       const IntVect&             ngrow,
                       const MFInfo&              info,
                       const FabFactory<FAB>&     a_factory)
{
    std::unique_ptr<FabFactory<FAB> > factory(a_factory.clone());

    auto *default_arena = m_dallocator.m_arena;
    clear();

    m_factory = std::move(factory);
    m_dallocator.m_arena = info.arena ? info.arena : default_arena;

    define_function_called = true;

    AMREX_ASSERT(ngrow.allGE(0));
    AMREX_ASSERT(boxarray.empty());
    FabArrayBase::define(bxs, dm, nvar, ngrow);

    addThisBD();

    if(info.alloc) {
        AllocFabs(*m_factory, m_dallocator.m_arena, info.tags, info.alloc_single_chunk);
#ifdef BL_USE_TEAM
        ParallelDescriptor::MyTeam().MemoryBarrier();
#endif
    }
}

template <class FAB>
void
FabArray<FAB>::AllocFabs (const FabFactory<FAB>& factory, Arena* ar,
                          const Vector<std::string>& tags, bool alloc_single_chunk)
{
    if (shmem.alloc) { alloc_single_chunk = false; }
    if constexpr (!IsBaseFab_v<FAB>) { alloc_single_chunk = false; }

    const int n = indexArray.size();
    const int nworkers = ParallelDescriptor::TeamSize();
    shmem.alloc = (nworkers > 1);

    bool alloc = !shmem.alloc;

    FabInfo fab_info;
    fab_info.SetAlloc(alloc).SetShared(shmem.alloc).SetArena(ar);

    if (alloc_single_chunk) {
        m_single_chunk_size = 0L;
        for (int i = 0; i < n; ++i) {
            int K = indexArray[i];
            const Box& tmpbox = fabbox(K);
            m_single_chunk_size += factory.nBytes(tmpbox, n_comp, K);
        }
        AMREX_ASSERT(m_single_chunk_size >= 0); // 0 is okay.
        m_single_chunk_arena = std::make_unique<detail::SingleChunkArena>(ar, m_single_chunk_size);
        fab_info.SetArena(m_single_chunk_arena.get());
    }

    m_fabs_v.reserve(n);

    Long nbytes = 0L;
    for (int i = 0; i < n; ++i)
    {
        int K = indexArray[i];
        const Box& tmpbox = fabbox(K);
        m_fabs_v.push_back(factory.create(tmpbox, n_comp, fab_info, K));
        nbytes += amrex::nBytesOwned(*m_fabs_v.back());
    }

    m_tags.clear();
    m_tags.emplace_back("All");
    for (auto const& t : m_region_tag) {
        m_tags.push_back(t);
    }
    for (auto const& t : tags) {
        m_tags.push_back(t);
    }
    for (auto const& t: m_tags) {
        updateMemUsage(t, nbytes, ar);
    }

#ifdef BL_USE_TEAM
    if (shmem.alloc)
    {
        const int teamlead = ParallelDescriptor::MyTeamLead();

        shmem.n_values = 0;
        shmem.n_points = 0;
        Vector<Long> offset(n,0);
        Vector<Long> nextoffset(nworkers,-1);
        for (int i = 0; i < n; ++i) {
            int K = indexArray[i];
            int owner = distributionMap[K] - teamlead;
            Long s = m_fabs_v[i]->size();
            if (ownership[i]) {
                shmem.n_values += s;
                shmem.n_points += m_fabs_v[i]->numPts();
            }
            if (nextoffset[owner] < 0) {
                offset[i] = 0;
                nextoffset[owner] = s;
            } else {
                offset[i] = nextoffset[owner];
                nextoffset[owner] += s;
            }
        }

        size_t bytes = shmem.n_values*sizeof(value_type);

        value_type *mfp;
        Vector<value_type*> dps;

#if defined (BL_USE_MPI3)

        static MPI_Info info = MPI_INFO_NULL;
        if (info == MPI_INFO_NULL) {
            MPI_Info_create(&info);
            MPI_Info_set(info, "alloc_shared_noncontig", "true");
        }

        const MPI_Comm& team_comm = ParallelDescriptor::MyTeam().get();

        BL_MPI_REQUIRE( MPI_Win_allocate_shared(bytes, sizeof(value_type),
                                                info, team_comm, &mfp, &shmem.win) );

        for (int w = 0; w < nworkers; ++w) {
            MPI_Aint sz;
            int disp;
            value_type *dptr = 0;
            BL_MPI_REQUIRE( MPI_Win_shared_query(shmem.win, w, &sz, &disp, &dptr) );
            // AMREX_ASSERT(disp == sizeof(value_type));
            dps.push_back(dptr);
        }

#else

        amrex::Abort("BaseFab::define: to allocate shared memory, USE_MPI3 must be true");

#endif

        for (int i = 0; i < n; ++i) {
            int K = indexArray[i];
            int owner = distributionMap[K] - teamlead;
            value_type *p = dps[owner] + offset[i];
            m_fabs_v[i]->setPtr(p, m_fabs_v[i]->size());
        }

        for (Long i = 0; i < shmem.n_values; i++, mfp++) {
            new (mfp) value_type;
        }

        amrex::update_fab_stats(shmem.n_points, shmem.n_values, sizeof(value_type));
    }
#endif
}

template <class FAB>
void
FabArray<FAB>::setFab_assert (int K, FAB const& fab) const
{
    amrex::ignore_unused(K,fab);
    AMREX_ASSERT(n_comp == fab.nComp());
    AMREX_ASSERT(!boxarray.empty());
    AMREX_ASSERT(fab.box() == fabbox(K));
    AMREX_ASSERT(distributionMap[K] == ParallelDescriptor::MyProc());
    AMREX_ASSERT(m_single_chunk_arena == nullptr);
}

template <class FAB>
void
FabArray<FAB>::setFab (int boxno, std::unique_ptr<FAB> elem)
{
    if (n_comp == 0) {
        n_comp = elem->nComp();
    }

    setFab_assert(boxno, *elem);

    if (m_fabs_v.empty()) {
        m_fabs_v.resize(indexArray.size(),nullptr);
    }

    const int li = localindex(boxno);
    if (m_fabs_v[li]) {
        m_factory->destroy(m_fabs_v[li]);
    }
    m_fabs_v[li] = elem.release();
    clear_fab_caches();
}

template <class FAB>
template <class F>
requires (std::is_move_constructible_v<F>)
void
FabArray<FAB>::setFab (int boxno, FAB&& elem)
{
    if (n_comp == 0) {
        n_comp = elem.nComp();
    }

    setFab_assert(boxno, elem);

    if (m_fabs_v.empty()) {
        m_fabs_v.resize(indexArray.size(),nullptr);
    }

    const int li = localindex(boxno);
    if (m_fabs_v[li]) {
        m_factory->destroy(m_fabs_v[li]);
    }
    m_fabs_v[li] = new FAB(std::move(elem));
    clear_fab_caches();
}

template <class FAB>
void
FabArray<FAB>::setFab (const MFIter& mfi, std::unique_ptr<FAB> elem)
{
    if (n_comp == 0) {
        n_comp = elem->nComp();
    }

    setFab_assert(mfi.index(), *elem);

    if (m_fabs_v.empty()) {
        m_fabs_v.resize(indexArray.size(),nullptr);
    }

    const int li = mfi.LocalIndex();
    if (m_fabs_v[li]) {
        m_factory->destroy(m_fabs_v[li]);
    }
    m_fabs_v[li] = elem.release();
    clear_fab_caches();
}

template <class FAB>
template <class F>
requires (std::is_move_constructible_v<F>)
void
FabArray<FAB>::setFab (const MFIter& mfi, FAB&& elem)
{
    if (n_comp == 0) {
        n_comp = elem.nComp();
    }

    setFab_assert(mfi.index(), elem);

    if (m_fabs_v.empty()) {
        m_fabs_v.resize(indexArray.size(),nullptr);
    }

    const int li = mfi.LocalIndex();
    if (m_fabs_v[li]) {
        m_factory->destroy(m_fabs_v[li]);
    }
    m_fabs_v[li] = new FAB(std::move(elem));
    clear_fab_caches();
}

template <class FAB>
template <class F>
requires (BaseFabType<F>)
void
FabArray<FAB>::setBndry (value_type val)
{
    setBndry(val, 0, n_comp);
}

template <class FAB>
template <class F>
requires (BaseFabType<F>)
void
FabArray<FAB>::setBndry (value_type val,
                         int        strt_comp,
                         int        ncomp)
{
    if (n_grow.max() > 0)
    {
#ifdef AMREX_USE_GPU
        if (Gpu::inLaunchRegion()) {
            bool use_mfparfor = true;
            const int nboxes = local_size();
            if (nboxes == 1) {
                if (boxarray[indexArray[0]].numPts() > Long(65*65*65)) {
                    use_mfparfor = false;
                }
            } else {
                for (int i = 0; i < nboxes; ++i) {
                    const Long npts = boxarray[indexArray[i]].numPts();
                    if (npts >= Long(64*64*64)) {
                        use_mfparfor = false;
                        break;
                    } else if (npts <= Long(17*17*17)) {
                        break;
                    }
                }
            }
            const IntVect nghost = n_grow;
            if (use_mfparfor) {
                auto const& ma = this->arrays();
                ParallelFor(*this, nghost,
                [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
                {
                    auto const& a = ma[box_no];
                    Box vbx(a);
                    vbx.grow(-nghost);
                    if (!vbx.contains(i,j,k)) {
                        for (int n = 0; n < ncomp; ++n) {
                            a(i,j,k,strt_comp+n) = val;
                        }
                    }
                });
                if (!Gpu::inNoSyncRegion()) {
                    Gpu::streamSynchronize();
                }
            } else {
                using Tag = Array4BoxTag<value_type>;
                Vector<Tag> tags;
                for (MFIter mfi(*this); mfi.isValid(); ++mfi) {
                    Box const& vbx = mfi.validbox();
                    auto const& a = this->array(mfi);

                    Box b;
#if (AMREX_SPACEDIM == 3)
                    if (nghost[2] > 0) {
                        b = vbx;
                        b.setRange(2, vbx.smallEnd(2)-nghost[2], nghost[2]);
                        b.grow(IntVect(nghost[0],nghost[1],0));
                        tags.emplace_back(Tag{.dfab = a, .dbox = b});
                        b.shift(2, vbx.length(2)+nghost[2]);
                        tags.emplace_back(Tag{.dfab = a, .dbox = b});
                    }
#endif
#if (AMREX_SPACEDIM >= 2)
                    if (nghost[1] > 0) {
                        b = vbx;
                        b.setRange(1, vbx.smallEnd(1)-nghost[1], nghost[1]);
                        b.grow(0, nghost[0]);
                        tags.emplace_back(Tag{.dfab = a, .dbox = b});
                        b.shift(1, vbx.length(1)+nghost[1]);
                        tags.emplace_back(Tag{.dfab = a, .dbox = b});
                    }
#endif
                    if (nghost[0] > 0) {
                        b = vbx;
                        b.setRange(0, vbx.smallEnd(0)-nghost[0], nghost[0]);
                        tags.emplace_back(Tag{.dfab = a, .dbox = b});
                        b.shift(0, vbx.length(0)+nghost[0]);
                        tags.emplace_back(Tag{.dfab = a, .dbox = b});
                    }
                }

                ParallelFor(tags, ncomp,
                [=] AMREX_GPU_DEVICE (int i, int j, int k, int n, Tag const& tag) noexcept
                {
                    tag.dfab(i,j,k,strt_comp+n) = val;
                });
                if (!Gpu::inNoSyncRegion()) {
                    Gpu::streamSynchronize();
                }
            }
        } else
#endif
        {
#ifdef AMREX_USE_OMP
#pragma omp parallel
#endif
            for (MFIter fai(*this); fai.isValid(); ++fai)
            {
                get(fai).template setComplement<RunOn::Host>(val, fai.validbox(), strt_comp, ncomp);
            }
        }
    }
}

template <class FAB>
template <class F>
requires (BaseFabType<F>)
void
FabArray<FAB>::setDomainBndry (value_type val, const Geometry& geom)
{
    setDomainBndry(val, 0, n_comp, geom);
}

template <class FAB>
template <class F>
requires (BaseFabType<F>)
void
FabArray<FAB>::setDomainBndry (value_type val,
                               int        strt_comp,
                               int        ncomp,
                               const Geometry& geom)
{
    BL_PROFILE("FabArray::setDomainBndry()");

    Box domain_box = amrex::convert(geom.Domain(), boxArray().ixType());
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
        if (geom.isPeriodic(idim)) {
            int n = domain_box.length(idim);
            domain_box.grow(idim, n);
        }
    }

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter fai(*this); fai.isValid(); ++fai)
    {
        const Box& gbx = fai.fabbox();
        if (! domain_box.contains(gbx))
        {
            get(fai).template setComplement<RunOn::Device>(val, domain_box, strt_comp, ncomp);
        }
    }
}

template <class FAB>
template <std::integral Int>
requires (BaseFabType<FAB> && (sizeof(Int) >= sizeof(Long)))
void
FabArray<FAB>::capacityOfFabs (LayoutData<Int>& mem) const
{
    AMREX_ASSERT(amrex::isMFIterSafe(*this, mem));
    for (MFIter mfi(*this, MFItInfo{}.DisableDeviceSync()); mfi.isValid(); ++mfi) {
        mem[mfi] += static_cast<Int>((*this)[mfi].nBytesOwned());
    }
}

template <class FAB>
template <class F>
requires (BaseFabType<F>)
typename F::value_type
FabArray<FAB>::sum (int comp, IntVect const& nghost, bool local) const
{
    BL_PROFILE("FabArray::sum()");

    using T = typename FAB::value_type;
    auto sm = T(0.0);
#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion())
#endif
    {
        auto const& ma = this->const_arrays();
        sm = ParReduce(TypeList<ReduceOpSum>{}, TypeList<T>{}, *this, nghost,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
                       -> GpuTuple<T>
        {
            return ma[box_no](i,j,k,comp);
        });
    }
#ifdef AMREX_USE_GPU
    else {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (!system::regtest_reduction) reduction(+:sm)
#endif
        for (MFIter mfi(*this,true); mfi.isValid(); ++mfi)
        {
            Box const& bx = mfi.growntilebox(nghost);
            auto const& a = this->const_array(mfi);
            auto tmp = T(0.0);
            AMREX_LOOP_3D(bx, i, j, k,
            {
                tmp += a(i,j,k,comp);
            });
            sm += tmp; // Do it this way so that it does not break regression tests.
        }
    }
#endif

    if (!local) {
        ParallelAllReduce::Sum(sm, ParallelContext::CommunicatorSub());
    }

    return sm;
}

template <class FAB>
void
FabArray<FAB>::copyTo (FAB& dest, int  nghost) const
{
    copyTo(dest, 0, 0, dest.nComp(), nghost);
}

template <class FAB>
template <class F>
requires (BaseFabType<F>)
void
FabArray<FAB>::setVal (value_type val)
{
    setVal(val,0,n_comp,n_grow);
}

template <class FAB>
template <class F>
requires (BaseFabType<F>)
FabArray<FAB>&
FabArray<FAB>::operator= (value_type val)
{
    setVal(val);
    return *this;
}

template <class FAB>
template <class F>
requires (BaseFabType<F>)
void
FabArray<FAB>::setVal (value_type val,
                       int        comp,
                       int        ncomp,
                       int        nghost)
{
    setVal(val,comp,ncomp,IntVect(nghost));
}

template <class FAB>
template <class F>
requires (BaseFabType<F>)
void
FabArray<FAB>::setVal (value_type val,
                       int        comp,
                       int        ncomp,
                       const IntVect& nghost)
{
    AMREX_ASSERT(nghost.allGE(0) && nghost.allLE(n_grow));
    AMREX_ALWAYS_ASSERT(comp+ncomp <= n_comp);

    BL_PROFILE("FabArray::setVal()");

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && this->isFusingCandidate()) {
        auto const& fa = this->arrays();
        ParallelFor(*this, nghost, ncomp,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
        {
            fa[box_no](i,j,k,n+comp) = val;
        });
        if (!Gpu::inNoSyncRegion()) {
            Gpu::streamSynchronize();
        }
    } else
#endif
    {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter fai(*this,TilingIfNotGPU()); fai.isValid(); ++fai)
        {
            const Box& bx = fai.growntilebox(nghost);
            auto fab = this->array(fai);
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D( bx, ncomp, i, j, k, n,
            {
                fab(i,j,k,n+comp) = val;
            });
        }
    }
}

template <class FAB>
template <class F>
requires (BaseFabType<F>)
void
FabArray<FAB>::setVal (value_type val,
                       const Box& region,
                       int        comp,
                       int        ncomp,
                       int        nghost)
{
    setVal(val,region,comp,ncomp,IntVect(nghost));
}

template <class FAB>
template <class F>
requires (BaseFabType<F>)
void
FabArray<FAB>::setVal (value_type val,
                       const Box& region,
                       int        comp,
                       int        ncomp,
                       const IntVect& nghost)
{
    AMREX_ASSERT(nghost.allGE(0) && nghost.allLE(n_grow));
    AMREX_ALWAYS_ASSERT(comp+ncomp <= n_comp);

    BL_PROFILE("FabArray::setVal(val,region,comp,ncomp,nghost)");

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && this->isFusingCandidate()) {
        auto const& fa = this->arrays();
        ParallelFor(*this, nghost, ncomp,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
        {
            if (region.contains(i,j,k)) {
                fa[box_no](i,j,k,n+comp) = val;
            }
        });
        if (!Gpu::inNoSyncRegion()) {
            Gpu::streamSynchronize();
        }
    } else
#endif
    {
#ifdef AMREX_USE_OMP
        AMREX_ALWAYS_ASSERT(!omp_in_parallel());
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter fai(*this,TilingIfNotGPU()); fai.isValid(); ++fai)
        {
            Box b = fai.growntilebox(nghost) & region;

            if (b.ok()) {
                auto fab = this->array(fai);
                AMREX_HOST_DEVICE_PARALLEL_FOR_4D( b, ncomp, i, j, k, n,
                {
                    fab(i,j,k,n+comp) = val;
                });
            }
        }
    }
}

template <class FAB>
template <class F>
requires (BaseFabType<F>)
void
FabArray<FAB>::abs (int comp, int ncomp, int nghost)
{
    abs(comp, ncomp, IntVect(nghost));
}

template <class FAB>
template <class F>
requires (BaseFabType<F>)
void
FabArray<FAB>::abs (int comp, int ncomp, const IntVect& nghost)
{
    AMREX_ASSERT(nghost.allGE(0) && nghost.allLE(n_grow));
    AMREX_ALWAYS_ASSERT(comp+ncomp <= n_comp);
    BL_PROFILE("FabArray::abs()");

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && this->isFusingCandidate()) {
        auto const& fa = this->arrays();
        ParallelFor(*this, nghost, ncomp,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
        {
            fa[box_no](i,j,k,n+comp) = std::abs(fa[box_no](i,j,k,n+comp));
        });
        if (!Gpu::inNoSyncRegion()) {
            Gpu::streamSynchronize();
        }
    } else
#endif
    {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(*this,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.growntilebox(nghost);
            auto fab = this->array(mfi);
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D( bx, ncomp, i, j, k, n,
            {
                fab(i,j,k,n+comp) = std::abs(fab(i,j,k,n+comp));
            });
        }
    }
}

template <class FAB>
template <class F>
requires (BaseFabType<F>)
void
FabArray<FAB>::plus (value_type val, int comp, int num_comp, int nghost)
{
    BL_PROFILE("FabArray::plus()");

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && this->isFusingCandidate()) {
        auto const& fa = this->arrays();
        ParallelFor(*this, IntVect(nghost), num_comp,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
        {
            fa[box_no](i,j,k,n+comp) += val;
        });
        if (!Gpu::inNoSyncRegion()) {
            Gpu::streamSynchronize();
        }
    } else
#endif
    {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(*this,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.growntilebox(nghost);
            auto fab = this->array(mfi);
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D( bx, num_comp, i, j, k, n,
            {
                fab(i,j,k,n+comp) += val;
            });
        }
    }
}

template <class FAB>
template <class F>
requires (BaseFabType<F>)
void
FabArray<FAB>::plus (value_type val, const Box& region, int comp, int num_comp, int nghost)
{
    BL_PROFILE("FabArray::plus(val, region, comp, num_comp, nghost)");

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && this->isFusingCandidate()) {
        auto const& fa = this->arrays();
        ParallelFor(*this, IntVect(nghost), num_comp,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
        {
            if (region.contains(i,j,k)) {
                fa[box_no](i,j,k,n+comp) += val;
            }
        });
        if (!Gpu::inNoSyncRegion()) {
            Gpu::streamSynchronize();
        }
    } else
#endif
    {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(*this,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.growntilebox(nghost) & region;
            if (bx.ok()) {
                auto fab = this->array(mfi);
                AMREX_HOST_DEVICE_PARALLEL_FOR_4D( bx, num_comp, i, j, k, n,
                {
                    fab(i,j,k,n+comp) += val;
                });
            }
        }
    }
}

template <class FAB>
template <class F>
requires (BaseFabType<F>)
void
FabArray<FAB>::mult (value_type val, int comp, int num_comp, int nghost)
{
    BL_PROFILE("FabArray::mult()");

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && this->isFusingCandidate()) {
        auto const& fa = this->arrays();
        ParallelFor(*this, IntVect(nghost), num_comp,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
        {
            fa[box_no](i,j,k,n+comp) *= val;
        });
        if (!Gpu::inNoSyncRegion()) {
            Gpu::streamSynchronize();
        }
    } else
#endif
    {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(*this,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.growntilebox(nghost);
            auto fab = this->array(mfi);
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D( bx, num_comp, i, j, k, n,
            {
                fab(i,j,k,n+comp) *= val;
            });
        }
    }
}

template <class FAB>
template <class F>
requires (BaseFabType<F>)
void
FabArray<FAB>::mult (value_type val, const Box& region, int comp, int num_comp, int nghost)
{
    BL_PROFILE("FabArray::mult(val, region, comp, num_comp, nghost)");

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && this->isFusingCandidate()) {
        auto const& fa = this->arrays();
        ParallelFor(*this, IntVect(nghost), num_comp,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
        {
            if (region.contains(i,j,k)) {
                fa[box_no](i,j,k,n+comp) *= val;
            }
        });
        if (!Gpu::inNoSyncRegion()) {
            Gpu::streamSynchronize();
        }
    } else
#endif
    {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(*this,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.growntilebox(nghost) & region;
            if (bx.ok()) {
                auto fab = this->array(mfi);
                AMREX_HOST_DEVICE_PARALLEL_FOR_4D( bx, num_comp, i, j, k, n,
                {
                    fab(i,j,k,n+comp) *= val;
                });
            }
        }
    }
}

template <class FAB>
template <class F>
requires (BaseFabType<F>)
void
FabArray<FAB>::invert (value_type numerator, int comp, int num_comp, int nghost)
{
    BL_PROFILE("FabArray::invert()");

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && this->isFusingCandidate()) {
        auto const& fa = this->arrays();
        ParallelFor(*this, IntVect(nghost), num_comp,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
        {
            fa[box_no](i,j,k,n+comp) = numerator / fa[box_no](i,j,k,n+comp);
        });
        if (!Gpu::inNoSyncRegion()) {
            Gpu::streamSynchronize();
        }
    } else
#endif
    {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(*this,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.growntilebox(nghost);
            auto fab = this->array(mfi);
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D( bx, num_comp, i, j, k, n,
            {
                fab(i,j,k,n+comp) = numerator / fab(i,j,k,n+comp);
            });
        }
    }
}

template <class FAB>
template <class F>
requires (BaseFabType<F>)
void
FabArray<FAB>::invert (value_type numerator, const Box& region, int comp, int num_comp, int nghost)
{
    BL_PROFILE("FabArray::invert(numerator, region, comp, num_comp, nghost)");

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && this->isFusingCandidate()) {
        auto const& fa = this->arrays();
        ParallelFor(*this, IntVect(nghost), num_comp,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
        {
            if (region.contains(i,j,k)) {
                fa[box_no](i,j,k,n+comp) = numerator / fa[box_no](i,j,k,n+comp);
            }
        });
        if (!Gpu::inNoSyncRegion()) {
            Gpu::streamSynchronize();
        }
    } else
#endif
    {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(*this,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.growntilebox(nghost) & region;
            if (bx.ok()) {
                auto fab = this->array(mfi);
                AMREX_HOST_DEVICE_PARALLEL_FOR_4D( bx, num_comp, i, j, k, n,
                {
                    fab(i,j,k,n+comp) = numerator / fab(i,j,k,n+comp);
                });
            }
        }
    }
}

template <class FAB>
void
FabArray<FAB>::shift (const IntVect& v)
{
    clearThisBD();  // The new boxarray will have a different ID.
    boxarray.shift(v);
    addThisBD();
#ifdef AMREX_USE_OMP
#pragma omp parallel
#endif
    for (MFIter fai(*this); fai.isValid(); ++fai)
    {
        get(fai).shift(v);
    }
    clear_arrays();
}

template <class FAB>
template <class F>
requires (BaseFabType<F>)
void FabArray<FAB>::Saxpy (FabArray<FAB>& y, value_type a, FabArray<FAB> const& x,
                           int xcomp, int ycomp, int ncomp, IntVect const& nghost)
{
    AMREX_ASSERT(y.boxArray() == x.boxArray());
    AMREX_ASSERT(y.distributionMap == x.distributionMap);
    AMREX_ASSERT(y.nGrowVect().allGE(nghost) && x.nGrowVect().allGE(nghost));

    BL_PROFILE("FabArray::Saxpy()");

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && y.isFusingCandidate()) {
        auto const& yma = y.arrays();
        auto const& xma = x.const_arrays();
        ParallelFor(y, nghost, ncomp,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
        {
            yma[box_no](i,j,k,ycomp+n) += a * xma[box_no](i,j,k,xcomp+n);
        });
        if (!Gpu::inNoSyncRegion()) {
            Gpu::streamSynchronize();
        }
    } else
#endif
    {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(y,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.growntilebox(nghost);

            if (bx.ok()) {
                auto const& xfab = x.const_array(mfi);
                auto const& yfab = y.array(mfi);
                AMREX_HOST_DEVICE_PARALLEL_FOR_4D( bx, ncomp, i, j, k, n,
                {
                    yfab(i,j,k,ycomp+n) += a * xfab(i,j,k,xcomp+n);
                });
            }
        }
    }
}

template <class FAB>
template <class F>
requires (BaseFabType<F>)
void
FabArray<FAB>::Xpay (FabArray<FAB>& y, value_type a, FabArray<FAB> const& x,
                     int xcomp, int ycomp, int ncomp, IntVect const& nghost)
{
    AMREX_ASSERT(y.boxArray() == x.boxArray());
    AMREX_ASSERT(y.distributionMap == x.distributionMap);
    AMREX_ASSERT(y.nGrowVect().allGE(nghost) && x.nGrowVect().allGE(nghost));

    BL_PROFILE("FabArray::Xpay()");

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && y.isFusingCandidate()) {
        auto const& yfa = y.arrays();
        auto const& xfa = x.const_arrays();
        ParallelFor(y, nghost, ncomp,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
        {
            yfa[box_no](i,j,k,n+ycomp) = xfa[box_no](i,j,k,n+xcomp)
                +                    a * yfa[box_no](i,j,k,n+ycomp);
        });
        if (!Gpu::inNoSyncRegion()) {
            Gpu::streamSynchronize();
        }
    } else
#endif
    {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(y,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.growntilebox(nghost);
            auto const& xFab = x.const_array(mfi);
            auto const& yFab = y.array(mfi);
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D( bx, ncomp, i, j, k, n,
            {
                yFab(i,j,k,n+ycomp) = xFab(i,j,k,n+xcomp)
                    +             a * yFab(i,j,k,n+ycomp);
            });
        }
    }
}

template <class FAB>
template <class F>
requires (BaseFabType<F>)
void FabArray<FAB>::Saxpy_Xpay (FabArray<FAB>& y, value_type a1, FabArray<FAB> const& x1,
                                value_type a2, FabArray<FAB> const& x2,
                                int xcomp, int ycomp, int ncomp, IntVect const& nghost)
{
    AMREX_ASSERT(y.boxArray() == x1.boxArray() &&
                 y.boxArray() == x2.boxArray() &&
                 y.distributionMap == x1.distributionMap &&
                 y.distributionMap == x2.distributionMap &&
                 y.nGrowVect().allGE(nghost) &&
                 x1.nGrowVect().allGE(nghost) &&
                 x2.nGrowVect().allGE(nghost));

    BL_PROFILE("FabArray::Saxpy_Xpay()");

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && y.isFusingCandidate()) {
        auto const& yma = y.arrays();
        auto const& xma1 = x1.const_arrays();
        auto const& xma2 = x2.const_arrays();
        ParallelFor(y, nghost, ncomp,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
        {
            yma[box_no](i,j,k,ycomp+n) = xma2[box_no](i,j,k,xcomp+n)
                                 + a2 * (yma [box_no](i,j,k,ycomp+n)
                                  + a1 * xma1[box_no](i,j,k,xcomp+n));
        });
        if (!Gpu::inNoSyncRegion()) {
            Gpu::streamSynchronize();
        }
    } else
#endif
    {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(y,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.growntilebox(nghost);

            if (bx.ok()) {
                auto const& xfab1 = x1.const_array(mfi);
                auto const& xfab2 = x2.const_array(mfi);
                auto const& yfab = y.array(mfi);
                AMREX_HOST_DEVICE_PARALLEL_FOR_4D( bx, ncomp, i, j, k, n,
                {
                    yfab(i,j,k,ycomp+n) = xfab2(i,j,k,xcomp+n)
                                  + a2 * (yfab (i,j,k,ycomp+n)
                                   + a1 * xfab1(i,j,k,xcomp+n));
                });
            }
        }
    }
}

template <class FAB>
template <class F>
requires (BaseFabType<F>)
void FabArray<FAB>::Saxpy_Saxpy (FabArray<FAB>& y1, value_type a1, FabArray<FAB> const& x1,
                                 FabArray<FAB>& y2, value_type a2, FabArray<FAB> const& x2,
                                 int xcomp, int ycomp, int ncomp, IntVect const& nghost)
{
    AMREX_ASSERT(y1.boxArray() == y2.boxArray() &&
                 y1.boxArray() == x1.boxArray() &&
                 y1.boxArray() == x2.boxArray() &&
                 y1.distributionMap == y2.distributionMap &&
                 y1.distributionMap == x1.distributionMap &&
                 y1.distributionMap == x2.distributionMap &&
                 y1.nGrowVect().allGE(nghost) &&
                 y2.nGrowVect().allGE(nghost) &&
                 x1.nGrowVect().allGE(nghost) &&
                 x2.nGrowVect().allGE(nghost));

    BL_PROFILE("FabArray::Saxpy_Saxpy()");

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && y1.isFusingCandidate()) {
        auto const& y1ma = y1.arrays();
        auto const& x1ma = x1.const_arrays();
        auto const& y2ma = y2.arrays();
        auto const& x2ma = x2.const_arrays();
        ParallelFor(y1, nghost, ncomp,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
        {
            y1ma[box_no](i,j,k,ycomp+n) += a1 * x1ma[box_no](i,j,k,xcomp+n);
            y2ma[box_no](i,j,k,ycomp+n) += a2 * x2ma[box_no](i,j,k,xcomp+n);
        });
        if (!Gpu::inNoSyncRegion()) {
            Gpu::streamSynchronize();
        }
    } else
#endif
    {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(y1,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.growntilebox(nghost);

            if (bx.ok()) {
                auto const& x1fab = x1.const_array(mfi);
                auto const& y1fab = y1.array(mfi);
                auto const& x2fab = x2.const_array(mfi);
                auto const& y2fab = y2.array(mfi);
                AMREX_HOST_DEVICE_PARALLEL_FOR_4D( bx, ncomp, i, j, k, n,
                {
                    y1fab(i,j,k,ycomp+n) += a1 * x1fab(i,j,k,xcomp+n);
                    y2fab(i,j,k,ycomp+n) += a2 * x2fab(i,j,k,xcomp+n);
                });
            }
        }
    }
}

template <class FAB>
template <class F>
requires (BaseFabType<F>)
void FabArray<FAB>::Saypy_Saxpy (FabArray<FAB>& y1, value_type a1,
                                 FabArray<FAB>& y2, value_type a2, FabArray<FAB> const& x,
                                 int xcomp, int ycomp, int ncomp, IntVect const& nghost)
{
    AMREX_ASSERT(y1.boxArray() == y2.boxArray() &&
                 y1.boxArray() ==  x.boxArray() &&
                 y1.distributionMap == y2.distributionMap &&
                 y1.distributionMap ==  x.distributionMap &&
                 y1.nGrowVect().allGE(nghost) &&
                 y2.nGrowVect().allGE(nghost) &&
                  x.nGrowVect().allGE(nghost));

    BL_PROFILE("FabArray::Saypy_Saxpy()");

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && y1.isFusingCandidate()) {
        auto const& y1ma = y1.arrays();
        auto const& y2ma = y2.arrays();
        auto const&  xma = x.const_arrays();
        ParallelFor(y1, nghost, ncomp,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
        {
            y1ma[box_no](i,j,k,ycomp+n) += a1 * y2ma[box_no](i,j,k,ycomp+n);
            y2ma[box_no](i,j,k,ycomp+n) += a2 *  xma[box_no](i,j,k,xcomp+n);
        });
        if (!Gpu::inNoSyncRegion()) {
            Gpu::streamSynchronize();
        }
    } else
#endif
    {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(y1,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.growntilebox(nghost);

            if (bx.ok()) {
                auto const&  xfab = x.const_array(mfi);
                auto const& y1fab = y1.array(mfi);
                auto const& y2fab = y2.array(mfi);
                AMREX_HOST_DEVICE_PARALLEL_FOR_4D( bx, ncomp, i, j, k, n,
                {
                    y1fab(i,j,k,ycomp+n) += a1 * y2fab(i,j,k,ycomp+n);
                    y2fab(i,j,k,ycomp+n) += a2 *  xfab(i,j,k,xcomp+n);
                });
            }
        }
    }
}

template <class FAB>
template <class F>
requires (BaseFabType<F>)
void
FabArray<FAB>::LinComb (FabArray<FAB>& dst,
                        value_type a, const FabArray<FAB>& x, int xcomp,
                        value_type b, const FabArray<FAB>& y, int ycomp,
                        int dstcomp, int numcomp, const IntVect& nghost)
{
    AMREX_ASSERT(dst.boxArray() == x.boxArray());
    AMREX_ASSERT(dst.distributionMap == x.distributionMap);
    AMREX_ASSERT(dst.boxArray() == y.boxArray());
    AMREX_ASSERT(dst.distributionMap == y.distributionMap);
    AMREX_ASSERT(dst.nGrowVect().allGE(nghost) && x.nGrowVect().allGE(nghost) && y.nGrowVect().allGE(nghost));

    BL_PROFILE("FabArray::LinComb()");

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && dst.isFusingCandidate()) {
        auto const& dstma = dst.arrays();
        auto const& xma = x.const_arrays();
        auto const& yma = y.const_arrays();
        ParallelFor(dst, nghost, numcomp,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
        {
            dstma[box_no](i,j,k,dstcomp+n) = a*xma[box_no](i,j,k,xcomp+n)
                +                            b*yma[box_no](i,j,k,ycomp+n);
        });
        if (!Gpu::inNoSyncRegion()) {
            Gpu::streamSynchronize();
        }
    } else
#endif
    {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(dst,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.growntilebox(nghost);
            auto const& xfab = x.const_array(mfi);
            auto const& yfab = y.const_array(mfi);
            auto const& dfab = dst.array(mfi);
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D( bx, numcomp, i, j, k, n,
            {
                dfab(i,j,k,dstcomp+n) = a*xfab(i,j,k,xcomp+n) + b*yfab(i,j,k,ycomp+n);
            });
        }
    }
}

template <class FAB>
template <typename BUF>
void
FabArray<FAB>::FillBoundary (bool cross)
{
    BL_PROFILE("FabArray::FillBoundary()");
    if ( n_grow.max() > 0 ) {
        FillBoundary_nowait<BUF>(0, nComp(), n_grow, Periodicity::NonPeriodic(), cross);
        FillBoundary_finish<BUF>();
    }
}

template <class FAB>
template <typename BUF>
void
FabArray<FAB>::FillBoundary (const Periodicity& period, bool cross)
{
    BL_PROFILE("FabArray::FillBoundary()");
    if ( n_grow.max() > 0 ) {
        FillBoundary_nowait<BUF>(0, nComp(), n_grow, period, cross);
        FillBoundary_finish<BUF>();
    }
}

template <class FAB>
template <typename BUF>
void
FabArray<FAB>::FillBoundary (const IntVect& nghost, const Periodicity& period, bool cross)
{
    BL_PROFILE("FabArray::FillBoundary()");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(nghost.allLE(nGrowVect()),
                                     "FillBoundary: asked to fill more ghost cells than we have");
    if ( nghost.max() > 0 ) {
        FillBoundary_nowait<BUF>(0, nComp(), nghost, period, cross);
        FillBoundary_finish<BUF>();
    }
}

template <class FAB>
template <typename BUF>
void
FabArray<FAB>::FillBoundary (int scomp, int ncomp, bool cross)
{
    BL_PROFILE("FabArray::FillBoundary()");
    if ( n_grow.max() > 0 ) {
        FillBoundary_nowait<BUF>(scomp, ncomp, n_grow, Periodicity::NonPeriodic(), cross);
        FillBoundary_finish<BUF>();
    }
}

template <class FAB>
template <typename BUF>
void
FabArray<FAB>::FillBoundary (int scomp, int ncomp, const Periodicity& period, bool cross)
{
    BL_PROFILE("FabArray::FillBoundary()");
    if ( n_grow.max() > 0 ) {
        FillBoundary_nowait<BUF>(scomp, ncomp, n_grow, period, cross);
        FillBoundary_finish<BUF>();
    }
}

template <class FAB>
template <typename BUF>
void
FabArray<FAB>::FillBoundary (int scomp, int ncomp, const IntVect& nghost,
                             const Periodicity& period, bool cross)
{
    BL_PROFILE("FabArray::FillBoundary()");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(nghost.allLE(nGrowVect()),
                                     "FillBoundary: asked to fill more ghost cells than we have");
    if ( nghost.max() > 0 ) {
        FillBoundary_nowait<BUF>(scomp, ncomp, nghost, period, cross);
        FillBoundary_finish<BUF>();
    }
}

template <class FAB>
template <typename BUF>
void
FabArray<FAB>::FillBoundary_nowait (bool cross)
{
    FillBoundary_nowait<BUF>(0, nComp(), nGrowVect(), Periodicity::NonPeriodic(), cross);
}

template <class FAB>
template <typename BUF>
void
FabArray<FAB>::FillBoundary_nowait (const Periodicity& period, bool cross)
{
    FillBoundary_nowait<BUF>(0, nComp(), nGrowVect(), period, cross);
}

template <class FAB>
template <typename BUF>
void
FabArray<FAB>::FillBoundary_nowait (const IntVect& nghost, const Periodicity& period, bool cross)
{
    FillBoundary_nowait<BUF>(0, nComp(), nghost, period, cross);
}

template <class FAB>
template <typename BUF>
void
FabArray<FAB>::FillBoundary_nowait (int scomp, int ncomp, bool cross)
{
    FillBoundary_nowait<BUF>(scomp, ncomp, nGrowVect(), Periodicity::NonPeriodic(), cross);
}

template <class FAB>
void
FabArray<FAB>::FillBoundaryAndSync (const Periodicity& period)
{
    BL_PROFILE("FabArray::FillBoundaryAndSync()");
    if (n_grow.max() > 0 || !is_cell_centered()) {
        FillBoundaryAndSync_nowait(0, nComp(), n_grow, period);
        FillBoundaryAndSync_finish();
    }
}

template <class FAB>
void
FabArray<FAB>::FillBoundaryAndSync (int scomp, int ncomp, const IntVect& nghost,
                                    const Periodicity& period)
{
    BL_PROFILE("FabArray::FillBoundaryAndSync()");
    if (nghost.max() > 0 || !is_cell_centered()) {
        FillBoundaryAndSync_nowait(scomp, ncomp, nghost, period);
        FillBoundaryAndSync_finish();
    }
}

template <class FAB>
void
FabArray<FAB>::FillBoundaryAndSync_nowait (const Periodicity& period)
{
    FillBoundaryAndSync_nowait(0, nComp(), nGrowVect(), period);
}

template <class FAB>
void
FabArray<FAB>::FillBoundaryAndSync_nowait (int scomp, int ncomp, const IntVect& nghost,
                                           const Periodicity& period)
{
    BL_PROFILE("FillBoundaryAndSync_nowait()");
    FBEP_nowait(scomp, ncomp, nghost, period, false, false, true);
}

template <class FAB>
void
FabArray<FAB>::FillBoundaryAndSync_finish ()
{
    BL_PROFILE("FillBoundaryAndSync_finish()");
    FillBoundary_finish();
}

template <class FAB>
void
FabArray<FAB>::OverrideSync (const Periodicity& period)
{
    BL_PROFILE("FAbArray::OverrideSync()");
    if (!is_cell_centered()) {
        OverrideSync_nowait(0, nComp(), period);
        OverrideSync_finish();
    }
}

template <class FAB>
void
FabArray<FAB>::OverrideSync (int scomp, int ncomp, const Periodicity& period)
{
    BL_PROFILE("FAbArray::OverrideSync()");
    if (!is_cell_centered()) {
        OverrideSync_nowait(scomp, ncomp, period);
        OverrideSync_finish();
    }
}

template <class FAB>
void
FabArray<FAB>::OverrideSync_nowait (const Periodicity& period)
{
    OverrideSync_nowait(0, nComp(), period);
}

template <class FAB>
void
FabArray<FAB>::OverrideSync_nowait (int scomp, int ncomp, const Periodicity& period)
{
    BL_PROFILE("OverrideSync_nowait()");
    FBEP_nowait(scomp, ncomp, IntVect(0), period, false, false, true);
}

template <class FAB>
void
FabArray<FAB>::OverrideSync_finish ()
{
    BL_PROFILE("OverrideSync_finish()");
    FillBoundary_finish();
}

template <class FAB>
void
FabArray<FAB>::SumBoundary (const Periodicity& period, bool deterministic)
{
    SumBoundary(0, n_comp, IntVect(0), period, deterministic);
}

template <class FAB>
void
FabArray<FAB>::SumBoundary (int scomp, int ncomp, const Periodicity& period, bool deterministic)
{
    SumBoundary(scomp, ncomp, IntVect(0), period, deterministic);
}

template <class FAB>
void
FabArray<FAB>::SumBoundary (int scomp, int ncomp, IntVect const& nghost, const Periodicity& period, bool deterministic)
{
    SumBoundary(scomp, ncomp, this->nGrowVect(), nghost, period, deterministic);
}

template <class FAB>
void
FabArray<FAB>::SumBoundary (int scomp, int ncomp, IntVect const& src_nghost, IntVect const& dst_nghost, const Periodicity& period, bool deterministic)
{
    BL_PROFILE("FabArray<FAB>::SumBoundary()");

    SumBoundary_nowait(scomp, ncomp, src_nghost, dst_nghost, period, deterministic);
    SumBoundary_finish();
}

template <class FAB>
void
FabArray<FAB>::SumBoundary_nowait (const Periodicity& period, bool deterministic)
{
    SumBoundary_nowait(0, n_comp, IntVect(0), period, deterministic);
}

template <class FAB>
void
FabArray<FAB>::SumBoundary_nowait (int scomp, int ncomp, const Periodicity& period, bool deterministic)
{
    SumBoundary_nowait(scomp, ncomp, IntVect(0), period, deterministic);
}

template <class FAB>
void
FabArray<FAB>::SumBoundary_nowait (int scomp, int ncomp, IntVect const& nghost, const Periodicity& period, bool deterministic)
{
    SumBoundary_nowait(scomp, ncomp, this->nGrowVect(), nghost, period, deterministic);
}

template <class FAB>
void
FabArray<FAB>::SumBoundary_nowait (int scomp, int ncomp, IntVect const& src_nghost, IntVect const& dst_nghost, const Periodicity& period, bool deterministic)
{
    BL_PROFILE("FabArray<FAB>::SumBoundary_nowait()");

    if ( n_grow == IntVect::TheZeroVector() && boxArray().ixType().cellCentered()) { return; }

    AMREX_ALWAYS_ASSERT(src_nghost.allLE(n_grow) && dst_nghost.allLE(n_grow));

    FBEP_nowait(scomp, ncomp, dst_nghost, period, false, false, false, src_nghost, deterministic);
}

template <class FAB>
void
FabArray<FAB>::SumBoundary_finish ()
{
    BL_PROFILE("FabArray<FAB>::SumBoundary_finish()");
    FillBoundary_finish();
}

template <class FAB>
void
FabArray<FAB>::EnforcePeriodicity (const Periodicity& period)
{
    BL_PROFILE("FabArray::EnforcePeriodicity");
    if (period.isAnyPeriodic()) {
        FBEP_nowait(0, nComp(), nGrowVect(), period, false, true);
        FillBoundary_finish(); // unsafe unless isAnyPeriodic()
    }
}

template <class FAB>
void
FabArray<FAB>::EnforcePeriodicity (int scomp, int ncomp, const Periodicity& period)
{
    BL_PROFILE("FabArray::EnforcePeriodicity");
    if (period.isAnyPeriodic()) {
        FBEP_nowait(scomp, ncomp, nGrowVect(), period, false, true);
        FillBoundary_finish(); // unsafe unless isAnyPeriodic()
    }
}

template <class FAB>
void
FabArray<FAB>::EnforcePeriodicity (int scomp, int ncomp, const IntVect& nghost,
                                   const Periodicity& period)
{
    BL_PROFILE("FabArray::EnforcePeriodicity");
    if (period.isAnyPeriodic()) {
        FBEP_nowait(scomp, ncomp, nghost, period, false, true);
        FillBoundary_finish(); // unsafe unless isAnyPeriodic()
    }
}

template <class FAB>
template <typename BUF>
void
FabArray<FAB>::FillBoundary_nowait (int scomp, int ncomp, const Periodicity& period, bool cross)
{
    FBEP_nowait<BUF>(scomp, ncomp, nGrowVect(), period, cross);
}

template <class FAB>
template <typename BUF>
void
FabArray<FAB>::FillBoundary_nowait (int scomp, int ncomp, const IntVect& nghost,
                                    const Periodicity& period, bool cross)
{
    FBEP_nowait<BUF>(scomp, ncomp, nghost, period, cross);
}

template <class FAB>
template <class F>
requires (BaseFabType<F>)
void
FabArray<FAB>::BuildMask (const Box& phys_domain, const Periodicity& period,
                          value_type covered, value_type notcovered,
                          value_type physbnd, value_type interior)
{
    BL_PROFILE("FabArray::BuildMask()");

    int ncomp = this->nComp();
    const IntVect& ngrow = this->nGrowVect();

    Box domain = amrex::convert(phys_domain, boxArray().ixType());
    for (int i = 0; i < AMREX_SPACEDIM; ++i) {
        if (period.isPeriodic(i)) {
            domain.grow(i, ngrow[i]);
        }
    }

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && this->isFusingCandidate()) {
        auto const& fa = this->arrays();
        ParallelFor(*this, ngrow, ncomp,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
        {
            auto const& fab = fa[box_no];
            Box vbx(fab);
            vbx.grow(-ngrow);
            if (vbx.contains(i,j,k)) {
                fab(i,j,k,n) = interior;
            } else if (domain.contains(i,j,k)) {
                fab(i,j,k,n) = notcovered;
            } else {
                fab(i,j,k,n) = physbnd;
            }
        });
        if (!Gpu::inNoSyncRegion()) {
            Gpu::streamSynchronize();
        }
    } else
#endif
    {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(*this,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            auto const& fab = this->array(mfi);
            Box const& fbx = mfi.growntilebox();
            Box const& gbx = fbx & domain;
            Box const& vbx = mfi.validbox();
            AMREX_HOST_DEVICE_FOR_4D(fbx, ncomp, i, j, k, n,
            {
                if (vbx.contains(i,j,k)) {
                    fab(i,j,k,n) = interior;
                } else if (gbx.contains(i,j,k)) {
                    fab(i,j,k,n) = notcovered;
                } else {
                    fab(i,j,k,n) = physbnd;
                }
            });
        }
    }

    // The mask does not use ghost cell sources, see setFaceGhostSource().
    const auto face_ghost_src = m_face_ghost_src;
    m_face_ghost_src = {};
    const FabArrayBase::FB& TheFB = this->getFB(ngrow,period);
    m_face_ghost_src = face_ghost_src;
    setVal(covered, TheFB, 0, ncomp);
}

template <class FAB>
template <class F>
requires (BaseFabType<F>)
void
FabArray<FAB>::setVal (value_type val, const CommMetaData& thecmd, int scomp, int ncomp)
{
    BL_PROFILE("FabArray::setVal(val, thecmd, scomp, ncomp)");

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion())
    {
        CMD_local_setVal_gpu(val, thecmd, scomp, ncomp);
        CMD_remote_setVal_gpu(val, thecmd, scomp, ncomp);
        if (!Gpu::inNoSyncRegion()) {
            Gpu::streamSynchronize();
        }
    }
    else
#endif
    {
        AMREX_ASSERT(thecmd.m_LocTags && thecmd.m_RcvTags);
        const CopyComTagsContainer&      LocTags = *(thecmd.m_LocTags);
        const MapOfCopyComTagContainers& RcvTags = *(thecmd.m_RcvTags);
        auto N_locs = static_cast<int>(LocTags.size());
#ifdef AMREX_USE_OMP
#pragma omp parallel for if (thecmd.m_threadsafe_loc)
#endif
        for (int i = 0; i < N_locs; ++i) {
            const CopyComTag& tag = LocTags[i];
            (*this)[tag.dstIndex].template setVal<RunOn::Host>(val, tag.dbox, scomp, ncomp);
        }

        for (const auto & RcvTag : RcvTags) {
            auto N = static_cast<int>(RcvTag.second.size());
#ifdef AMREX_USE_OMP
#pragma omp parallel for if (thecmd.m_threadsafe_rcv)
#endif
            for (int i = 0; i < N; ++i) {
                const CopyComTag& tag = RcvTag.second[i];
                (*this)[tag.dstIndex].template setVal<RunOn::Host>(val, tag.dbox, scomp, ncomp);
            }
        }
    }
}

template <class FAB>
template <class F>
requires (BaseFabType<F>)
LayoutData<int>
FabArray<FAB>::RecvLayoutMask (const CommMetaData& thecmd)
{
    BL_PROFILE("FabArray::RecvLayoutMask()");

    LayoutData<int> r(this->boxArray(), this->DistributionMap());
#ifdef AMREX_USE_OMP
#pragma omp parallel if (thecmd.m_threadsafe_rcv)
#endif
    for (MFIter mfi(r); mfi.isValid(); ++mfi) {
        r[mfi] = 0;
    }

    const CopyComTagsContainer&      LocTags = *(thecmd.m_LocTags);
    const MapOfCopyComTagContainers& RcvTags = *(thecmd.m_RcvTags);

    auto N_locs = static_cast<int>(LocTags.size());
    for (int i = 0; i < N_locs; ++i) {
        const CopyComTag& tag = LocTags[i];
        r[tag.dstIndex] = 1;
    }

    for (const auto & RcvTag : RcvTags) {
        auto N = static_cast<int>(RcvTag.second.size());
        for (int i = 0; i < N; ++i) {
            const CopyComTag& tag = RcvTag.second[i];
            r[tag.dstIndex] = 1;
        }
    }
    return r;
}

template <class FAB>
template <typename F>
requires (BaseFabType<F>)
typename F::value_type
FabArray<FAB>::norminf (int comp, int ncomp, IntVect const& nghost, bool local,
                        [[maybe_unused]] bool ignore_covered) const
{
    BL_PROFILE("FabArray::norminf()");

    using RT = typename F::value_type;

    auto nm0 = RT(0.0);
    Math::detail::AbsNanToInf<RT> const absinf{};

#ifdef AMREX_USE_EB
    if ( this->is_cell_centered() && this->hasEBFabFactory() && ignore_covered )
    {
        const auto& ebfactory = dynamic_cast<EBFArrayBoxFactory const&>(this->Factory());
        auto const& flags = ebfactory.getMultiEBCellFlagFab();
#ifdef AMREX_USE_GPU
        if (Gpu::inLaunchRegion())
#endif
        {
            auto const& flagsma = flags.const_arrays();
            auto const& ma = this->const_arrays();
            nm0 = ParReduce(TypeList<ReduceOpMax>{}, TypeList<RT>{}, *this, nghost, ncomp,
            [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept -> GpuTuple<RT>
            {
#ifdef AMREX_USE_GPU
                return flagsma[box_no](i,j,k).isCovered() ? RT(0.0) : absinf(ma[box_no](i,j,k,comp+n));
#else // unconditional load so that the loop vectorizes; zero covered
      // values before any arithmetic
                RT v = ma[box_no](i,j,k,comp+n);
                v = flagsma[box_no](i,j,k).isCovered() ? RT(0.0) : v;
                return absinf(v);
#endif
            });
        }
#ifdef AMREX_USE_GPU
        else {
#ifdef AMREX_USE_OMP
#pragma omp parallel reduction(max:nm0)
#endif
            for (MFIter mfi(*this,true); mfi.isValid(); ++mfi) {
                Box const& bx = mfi.growntilebox(nghost);
                if (flags[mfi].getType(bx) != FabType::covered) {
                    auto const& flag = flags.const_array(mfi);
                    auto const& a = this->const_array(mfi);
                    AMREX_LOOP_4D(bx, ncomp, i, j, k, n,
                    {
                        if (!flag(i,j,k).isCovered()) {
                            nm0 = std::max(nm0, absinf(a(i,j,k,comp+n)));
                        }
                    });
                }
            }
        }
#endif
    }
    else
#endif
    {
#ifdef AMREX_USE_GPU
        if (Gpu::inLaunchRegion())
#endif
        {
            auto const& ma = this->const_arrays();
            nm0 = ParReduce(TypeList<ReduceOpMax>{}, TypeList<RT>{}, *this, nghost, ncomp,
            [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept -> GpuTuple<RT>
            {
                return absinf(ma[box_no](i,j,k,comp+n));
            });
        }
#ifdef AMREX_USE_GPU
        else {
#ifdef AMREX_USE_OMP
#pragma omp parallel reduction(max:nm0)
#endif
            for (MFIter mfi(*this,true); mfi.isValid(); ++mfi) {
                Box const& bx = mfi.growntilebox(nghost);
                auto const& a = this->const_array(mfi);
                AMREX_LOOP_4D(bx, ncomp, i, j, k, n,
                {
                    nm0 = std::max(nm0, absinf(a(i,j,k,comp+n)));
                });
            }
        }
#endif
    }

    nm0 = std::max(nm0, RT(0.0)); // ParReduce returns lowest() if this rank has no boxes

    if (!local) {
        ParallelAllReduce::Max(nm0, ParallelContext::CommunicatorSub());
    }

    return nm0;
}

template <class FAB>
template <typename IFAB, typename F>
requires (BaseFabType<F>)
typename F::value_type
FabArray<FAB>::norminf (FabArray<IFAB> const& mask, int comp, int ncomp,
                        IntVect const& nghost, bool local) const
{
    BL_PROFILE("FabArray::norminf(mask)");

    using RT = typename F::value_type;

    auto nm0 = RT(0.0);
    Math::detail::AbsNanToInf<RT> const absinf{};

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion())
#endif
    {
        auto const& ma = this->const_arrays();
        auto const& maskma = mask.const_arrays();
        nm0 = ParReduce(TypeList<ReduceOpMax>{}, TypeList<RT>{}, *this, IntVect(nghost), ncomp,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept -> GpuTuple<RT>
        {
#ifdef AMREX_USE_GPU
            return maskma[box_no](i,j,k) ? absinf(ma[box_no](i,j,k,comp+n)) : RT(0.0);
#else // unconditional load so that the loop vectorizes; zero masked
      // values before any arithmetic, which could trap on garbage
            RT v = ma[box_no](i,j,k,comp+n);
            v = maskma[box_no](i,j,k) ? v : RT(0.0);
            return absinf(v);
#endif
        });
    }
#ifdef AMREX_USE_GPU
    else {
#ifdef AMREX_USE_OMP
#pragma omp parallel reduction(max:nm0)
#endif
        for (MFIter mfi(*this,true); mfi.isValid(); ++mfi) {
            Box const& bx = mfi.growntilebox(nghost);
            auto const& a = this->const_array(mfi);
            auto const& mskfab = mask.const_array(mfi);
            AMREX_LOOP_4D(bx, ncomp, i, j, k, n,
            {
                if (mskfab(i,j,k)) {
                    nm0 = std::max(nm0, absinf(a(i,j,k,comp+n)));
                }
            });
        }
    }
#endif

    nm0 = std::max(nm0, RT(0.0)); // ParReduce returns lowest() if this rank has no boxes

    if (!local) {
        ParallelAllReduce::Max(nm0, ParallelContext::CommunicatorSub());
    }

    return nm0;
}

using cMultiFab = FabArray<BaseFab<GpuComplex<Real> > >;

}

#endif /*BL_FABARRAY_H*/
