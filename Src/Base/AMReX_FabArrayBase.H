#ifndef BL_FABARRAYBASE_H_
#define BL_FABARRAYBASE_H_
#include <AMReX_Config.H>

#include <AMReX_Array.H>
#include <AMReX_BoxArray.H>
#include <AMReX_DataAllocator.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParallelReduce.H>
#include <AMReX_Periodicity.H>
#include <AMReX_Print.H>
#include <AMReX_Arena.H>
#include <AMReX_Gpu.H>

/**
 * \file AMReX_FabArrayBase.H
 * \brief Common infrastructure shared by FabArray specializations.
 */

#ifdef AMREX_USE_OMP
#include <omp.h>
#endif

#include <cstdint>
#include <ostream>
#include <string>
#include <utility>


namespace amrex {

class MFIter;
class Geometry;
class FArrayBox;
template <typename FAB> class FabFactory;
template <typename FAB> class FabArray;

namespace EB2 { class IndexSpace; }

/**
 * \brief Base class for FabArray.
 *
 * Not to be confused with FArrayBox or `FAB` shorthands.
 * Can be read as FArrayBox-like Array Base.
 */
class FabArrayBase
{
    friend class MFIter;

    template <class FAB> friend void FillBoundary (Vector<FabArray<FAB>*> const& mf, const Periodicity& period);

public:

    FabArrayBase () = default;
    ~FabArrayBase () = default;

    FabArrayBase (const BoxArray&            bxs,
                  const DistributionMapping& dm,
                  int                        nvar,
                  int                        ngrow);

    FabArrayBase (const BoxArray&            bxs,
                  const DistributionMapping& dm,
                  int                        nvar,
                  const IntVect&             ngrow);

    FabArrayBase (FabArrayBase&& rhs) noexcept = default;
    FabArrayBase (const FabArrayBase& rhs) = default;
    FabArrayBase& operator= (const FabArrayBase& rhs) = default;
    FabArrayBase& operator= (FabArrayBase&& rhs) = default;

    void define (const BoxArray&            bxs,
                 const DistributionMapping& dm,
                 int                        nvar,
                 int                        ngrow);

    void define (const BoxArray&            bxs,
                 const DistributionMapping& dm,
                 int                        nvar,
                 const IntVect&             ngrow);

    //! Return the grow factor that defines the region of definition.
    [[nodiscard]] int nGrow (int direction = 0) const noexcept { return n_grow[direction]; }

    [[nodiscard]] IntVect nGrowVect () const noexcept { return n_grow; }

    //! Return number of variables (aka components) associated with each point.
    [[nodiscard]] int nComp () const noexcept { return n_comp; }

    //! Return index type.
    [[nodiscard]] IndexType ixType () const noexcept { return boxarray.ixType(); }

    //Return whether this FabArray is empty
    [[nodiscard]] bool empty () const noexcept { return boxarray.empty(); }

    /**
    * \brief Return a constant reference to the BoxArray that defines the
    * valid region associated with this FabArray.
    */
    [[nodiscard]] const BoxArray& boxArray () const noexcept { return boxarray; }

    /**
    * \brief Return the Kth Box in the BoxArray.
    * That is, the valid region of the Kth grid.
    */
    [[nodiscard]] Box box (int K) const noexcept { return boxarray[K]; }

    /**
    * \brief Return the Kth FABs Box in the FabArray.
    * That is, the region the Kth fab is actually defined on.
    */
    [[nodiscard]] Box fabbox (int K) const noexcept;

    //! Return the number of FABs in the FabArray.
    [[nodiscard]] int size () const noexcept { return static_cast<int>(boxarray.size()); }

    //! Return the number of local FABs in the FabArray.
    [[nodiscard]] int local_size () const noexcept { return static_cast<int>(indexArray.size()); }

    //! Return constant reference to indices in the FabArray that we have access.
    [[nodiscard]] const Vector<int> &IndexArray () const noexcept { return indexArray; }

    //! Return local index in the vector of FABs.
    [[nodiscard]] int localindex (int K) const noexcept {
        auto low = std::ranges::lower_bound(indexArray, K);
        if (low != indexArray.end() && *low == K) {
            return static_cast<int>(low - indexArray.begin());
        }
        else {
            return -1;
        }
    }

    //! Return constant reference to associated DistributionMapping.
    [[nodiscard]] const DistributionMapping& DistributionMap () const noexcept { return distributionMap; }

    /**
    * \brief This tests on whether the FabArray is fully nodal.
    */
    [[nodiscard]] bool is_nodal () const noexcept;
    /**
    * \brief This tests on whether the FabArray is nodal in direction dir.
    */
    [[nodiscard]] bool is_nodal (int dir) const noexcept;
    /**
    * \brief This tests on whether the FabArray is cell-centered.
    */
    [[nodiscard]] bool is_cell_centered () const noexcept;

    /**
     * \brief Record whether this FabArrayBase participates in multi-ghost exchanges.
     *
     * For grow widths greater than one, multi-ghost mode includes overlapping
     * ghost-node regions in FillBoundary metadata. It cannot be used together
     * with setFaceGhostSource().
     */
    void setMultiGhost(bool a_multi_ghost) {
        const Array<bool,AMREX_SPACEDIM> none{};
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!a_multi_ghost || m_face_ghost_src == none,
            "FabArrayBase: setMultiGhost and setFaceGhostSource cannot be used together");
        m_multi_ghost = a_multi_ghost;
    }

    /**
     * \brief Let FillBoundary use face ghost cells as sources.
     *
     * A face ghost cell is outside its valid box in one direction only. If
     * a_face_ghost_src[d] is true, FillBoundary and FillBoundaryAndSync copy
     * the face ghost cells in direction d to the ghost cells of other boxes
     * that are outside their valid box in more than one direction and do not
     * overlap any valid cell. In 3D, edge ghost cells in two such directions
     * fill the corner ghost cells of other boxes that overlap no face ghost
     * cell in such a direction. If several boxes can be the source of a cell,
     * which one is used is unspecified. Ghost cells of the same kind in
     * different boxes are not made consistent, for example the face ghost
     * nodes that two nodal boxes share. It cannot be used together with
     * setMultiGhost(), and NonLocalBC::FillBoundary does not use it. The
     * setting belongs to this FabArray. An alias does not inherit it, and it
     * can change when the FabArray is assigned to or swapped, so set it
     * again in these cases.
     */
    void setFaceGhostSource (Array<bool,AMREX_SPACEDIM> const& a_face_ghost_src) {
        const Array<bool,AMREX_SPACEDIM> none{};
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!m_multi_ghost || a_face_ghost_src == none,
            "FabArrayBase: setMultiGhost and setFaceGhostSource cannot be used together");
        m_face_ghost_src = a_face_ghost_src;
    }

    //! Directions whose face ghost cells are sources for FillBoundary.
    [[nodiscard]] Array<bool,AMREX_SPACEDIM> const& faceGhostSource () const noexcept {
        return m_face_ghost_src;
    }

    // These are provided for convenience to keep track of how many
    // ghost cells are up to date.  The number of filled ghost cells
    // is updated by FillBoundary and ParallelCopy.
    //! Return the halo width currently recorded as up to date.
    [[nodiscard]] IntVect nGrowFilled () const noexcept { return n_filled; }
    /**
     * \brief Update the bookkeeping on how many ghost cells are known to be valid.
     *
     * \param ng Grow-vector describing the currently up-to-date halo width.
     */
    void setNGrowFilled (IntVect const& ng) noexcept { n_filled = ng; }

    //! Is this a good candidate for kernel fusing?
    [[nodiscard]] bool isFusingCandidate () const noexcept;

    /// \cond DOXYGEN_IGNORE
    struct CacheStats
    {
        int         size{0};     //!< current size: nbuild - nerase
        int         maxsize{0};  //!< highest water mark of size
        Long        maxuse{0};   //!< max # of uses of a cached item
        Long        nuse{0};     //!< # of uses of the whole cache
        Long        nbuild{0};   //!< # of build operations
        Long        nerase{0};   //!< # of erase operations
        Long        bytes{0};
        Long        bytes_hwm{0};
        std::string name;     //!< name of the cache
        explicit CacheStats (std::string  name_)
            : name(std::move(name_)) {}
        void recordBuild () noexcept {
            ++size;
            ++nbuild;
            maxsize = std::max(maxsize, size);
        }
        void recordErase (Long n) noexcept {
            // n: how many times the item to be deleted has been used.
            --size;
            ++nerase;
            maxuse = std::max(maxuse, n);
        }
        void recordUse () noexcept { ++nuse; }
        void print () const {
            amrex::Print(Print::AllProcs) << "### " << name << " ###\n"
                                          << "    tot # of builds  : " << nbuild  << "\n"
                                          << "    tot # of erasures: " << nerase  << "\n"
                                          << "    tot # of uses    : " << nuse    << "\n"
                                          << "    max cache size   : " << maxsize << "\n"
                                          << "    max # of uses    : " << maxuse  << "\n";
        }
    };
    /// \endcond
    //! Used by a bunch of routines when communicating via MPI.
    struct CopyComTag
    {
        Box dbox;
        Box sbox;
        int dstIndex;
        int srcIndex;
        CopyComTag () noexcept = default;
        CopyComTag (const Box& db, const Box& sb, int didx, int sidx) noexcept
            : dbox(db), sbox(sb), dstIndex(didx), srcIndex(sidx) {}
        bool operator< (const CopyComTag& rhs) const noexcept {
            return (srcIndex < rhs.srcIndex) || ((srcIndex == rhs.srcIndex) && (
                   (sbox.smallEnd() < rhs.sbox.smallEnd()
                               || ((sbox.smallEnd() == rhs.sbox.smallEnd()) && (
                   (dstIndex < rhs.dstIndex) || ((dstIndex == rhs.dstIndex) && (
                   (dbox.smallEnd() < rhs.dbox.smallEnd()))))))));
        }
        //
        // Some typedefs & helper functions used throughout the code.
        //
        using CopyComTagsContainer = std::vector<CopyComTag>;

        using MapOfCopyComTagContainers = std::map<int,CopyComTagsContainer>;
    };
    //
    // Some useful typedefs.
    //
    using CopyComTagsContainer = CopyComTag::CopyComTagsContainer;
    using MapOfCopyComTagContainers = CopyComTag::MapOfCopyComTagContainers;
    //
    static Long bytesOfMapOfCopyComTagContainers (const MapOfCopyComTagContainers&);

    /**
    * Key for unique combination of BoxArray and DistributionMapping
    * Note both BoxArray and DistributionMapping are reference counted.
    * Objects with the same references have the same key.
    */
    struct BDKey {
        BDKey () noexcept = default;
        BDKey (const BoxArray::RefID& baid, const DistributionMapping::RefID& dmid) noexcept
            : m_ba_id(baid), m_dm_id(dmid) {}
        bool operator< (const BDKey& rhs) const noexcept {
            return (m_ba_id < rhs.m_ba_id) ||
                ((m_ba_id == rhs.m_ba_id) && (m_dm_id < rhs.m_dm_id));
        }
        bool operator== (const BDKey& rhs) const noexcept {
            return m_ba_id == rhs.m_ba_id && m_dm_id == rhs.m_dm_id;
        }
        bool operator!= (const BDKey& rhs) const noexcept {
            return m_ba_id != rhs.m_ba_id || m_dm_id != rhs.m_dm_id;
        }
        friend std::ostream& operator<< (std::ostream& os, const BDKey& id);
    private:
        BoxArray::RefID            m_ba_id;
        DistributionMapping::RefID m_dm_id;
    };

    [[nodiscard]] BDKey getBDKey () const noexcept {
        return {boxarray.getRefID(), distributionMap.getRefID()};
    }

    //! Refresh the cached BDKey after rebinding BoxArray or DistributionMapping data.
    void updateBDKey ();

    //
    //! Tiling
    struct TileArray
    {
        Long nuse{-1};
        Vector<int> numLocalTiles;
        Vector<int> indexMap;
        Vector<int> localIndexMap;
        Vector<int> localTileIndexMap;
        Vector<Box> tileArray;
        [[nodiscard]] Long bytes () const;
    };

    //
    //! Used for collecting information used in communicating FABs.
    struct FabComTag
    {
        int fromProc{0};
        int toProc{0};
        int fabIndex{0};
        int fineIndex{0};
        int srcComp{0};
        int destComp{0};
        int nComp{0};
        int face{0};
        int fabArrayId{0};
        int fillBoxId{0};
        int procThatNeedsData{0};
        int procThatHasData{0};
        Box box;
    };

    //! Default tilesize in MFIter
    static AMREX_EXPORT IntVect mfiter_tile_size;

    //! The maximum number of components to copy() at a time.
    static AMREX_EXPORT int MaxComp;

    //! Initialize from ParmParse with "fabarray" prefix.
    static void Initialize ();
    static void Finalize ();
    /**
    * To maximize thread efficiency we now can decompose things like
    * intersections among boxes into smaller tiles. This sets
    * their maximum size.
    */
    static AMREX_EXPORT IntVect comm_tile_size;  //!< communication tile size

    struct FPinfo
    {
        FPinfo (const FabArrayBase& srcfa,
                const FabArrayBase& dstfa,
                const Box&          dstdomain,
                const IntVect&      dstng,
                const BoxConverter& coarsener,
                const Box&          fdomain,
                const Box&          cdomain,
                const EB2::IndexSpace* index_space);
        ~FPinfo ();
        FPinfo (FPinfo const&) = delete;
        FPinfo (FPinfo&&) = delete;
        FPinfo& operator= (FPinfo const&) = delete;
        FPinfo& operator= (FPinfo&&) = delete;

        [[nodiscard]] Long bytes () const;

        //! refine(coarsen(ba_fine_patch, ratio), ratio), for the
        //! face-centered FillPatch. Built on first use and kept registered.
        [[nodiscard]] const BoxArray& refinedPatch (const IntVect& ratio) const;

        BoxArray            ba_crse_patch;
        BoxArray            ba_fine_patch;
        DistributionMapping dm_patch;
        std::unique_ptr<FabFactory<FArrayBox> > fact_crse_patch;
        std::unique_ptr<FabFactory<FArrayBox> > fact_fine_patch;
        //! Keep the patch layouts registered so caches built for the
        //! temporary patch FabArrays survive between FillPatch calls.
        std::unique_ptr<FabArrayBase> keep_crse_patch;
        std::unique_ptr<FabArrayBase> keep_fine_patch;
        // For refinedPatch()
        mutable BoxArray    ba_refined_patch;
        mutable IntVect     m_refined_ratio{0};
        mutable std::unique_ptr<FabArrayBase> keep_refined_patch;
        //
        BDKey               m_srcbdk;
        BDKey               m_dstbdk;
        Box                 m_dstdomain;
        IntVect             m_dstng;
        std::unique_ptr<BoxConverter> m_coarsener;
        const EB2::IndexSpace* m_index_space = nullptr;
        //
        Long                m_nuse{0};
    };

    using FPinfoCache = std::multimap<BDKey,FabArrayBase::FPinfo*>;
    using FPinfoCacheIter = FPinfoCache::iterator;

    static FPinfoCache m_TheFillPatchCache;

    static CacheStats m_FPinfo_stats;

    static const FPinfo& TheFPinfo (const FabArrayBase& srcfa,
                                    const FabArrayBase& dstfa,
                                    const IntVect&      dstng,
                                    const BoxConverter& coarsener,
                                    const Geometry&     fgeom,
                                    const Geometry&     cgeom,
                                    const EB2::IndexSpace*);

    void flushFPinfo (bool no_assertion=false) const;

    //! Erase all FillPatch cache entries built with the given EB index space.
    static void flushFPinfo (const EB2::IndexSpace* ispace);

    //
    //! coarse/fine boundary
    struct CFinfo
    {
        CFinfo (const FabArrayBase& finefa,
                const Geometry&     finegm,
                const IntVect&      ng,
                bool                include_periodic,
                bool                include_physbndry);

        [[nodiscard]] Long bytes () const;

        static Box Domain (const Geometry& geom, const IntVect& ng,
                           bool include_periodic, bool include_physbndry);

        BoxArray            ba_cfb;
        DistributionMapping dm_cfb;
        Vector<int>          fine_grid_idx; //!< local array
        //
        BDKey               m_fine_bdk;
        Box                 m_fine_domain;
        IntVect             m_ng;
        bool                m_include_periodic;
        bool                m_include_physbndry;
        //
        Long                m_nuse{0};
    };

    using CFinfoCache = std::multimap<BDKey,FabArrayBase::CFinfo*>;
    using CFinfoCacheIter = CFinfoCache::iterator;

    static CFinfoCache m_TheCrseFineCache;

    static CacheStats m_CFinfo_stats;

    static const CFinfo& TheCFinfo (const FabArrayBase& finefa,
                                    const Geometry&     finegm,
                                    const IntVect&      ng,
                                    bool                include_periodic,
                                    bool                include_physbndry);

    void flushCFinfo (bool no_assertion=false) const;

    //
    //! parallel copy or add
    enum CpOp { COPY = 0, ADD = 1 };

    /**
    * \brief Return the cached tile decomposition used by MFIter.
    *
    * The cache is keyed by this FabArrayBase BDKey plus the pair of
    * requested tile size and BoxArray coarsening ratio. If no entry exists,
    * this builds it on first use with buildTileArray() and records the use
    * before returning.
    *
    * It is not guaranteed that the all the tiles in the decomposition will be
    * have exactly the input tile_size. Some of the tiles may be slightly larger.
    * It is guaranteed, however, that the tiles associated with a given box
    * will be non-overlapping.
    *
    * `IntVect::TheZeroVector()` means untiled iteration: the TileArray has
    * one tile per owned local FAB. Otherwise each owned local valid box is
    * split by the requested tile size. The parallel vectors in TileArray
    * provide the global FAB index, local FAB index, local tile index, number
    * of tiles in that FAB, and the cell-centered tile boxes consumed by
    * MFIter.
    *
    * TileArray::tileArray always stores cell-centered boxes; MFIter converts
    * them to the requested IndexType for tilebox(), growntilebox(), and
    * related accessors. The returned pointer is owned by the static tile-array
    * cache; treat it as immutable and do not keep it after the cache entry can
    * be flushed.
    */
    const TileArray* getTileArray (const IntVect& tilesize) const;

    // Memory Usage Tags
    struct meminfo {
        Long nbytes = 0L;
        Long nbytes_hwm = 0L;
    };
    static std::map<std::string, meminfo> m_mem_usage;

    /**
     * \brief Accumulate memory usage statistics for diagnostics.
     *
     * \param tag    Subsystem identifier (e.g., "MultiFab scratch").
     * \param nbytes Signed byte change being accounted for.
     * \param ar     Reserved for arena-specific accounting; currently unused.
     */
    static void updateMemUsage (std::string const& tag, Long nbytes, Arena const* ar);

    //! Print the tracked memory usage table on the current subcommunicator's I/O process.
    static void printMemUsage ();

    //! Query the currently-live bytes tracked under \p tag (defaults to the \c All tag).
    static Long queryMemUsage (const std::string& tag = std::string("All"));

    //! Query the recorded high-water mark tracked under \p tag (defaults to the \c All tag).
    static Long queryMemUsageHWM (const std::string& tag = std::string("All"));

    /**
     * \brief Push a memory-region tag used to classify subsequent FabArray allocations.
     *
     * Tags form a process-wide stack, allowing nested regions.
     */
    static void pushRegionTag (const char* t);
    //! Overload accepting std::string.
    static void pushRegionTag (std::string t);
    //! Pop the most recent region tag. The tag stack must be nonempty.
    static void popRegionTag ();

    static AMREX_EXPORT std::vector<std::string> m_region_tag;
    struct RegionTag {
        RegionTag (const char* t) : tagged(true) { pushRegionTag(t); }
        RegionTag (const std::string& t) : tagged(true) { pushRegionTag(t); }
        RegionTag (RegionTag const&) = delete;
        RegionTag (RegionTag && rhs) noexcept : tagged(rhs.tagged) { rhs.tagged = false; }
        RegionTag& operator= (RegionTag const&) = delete;
        RegionTag& operator= (RegionTag &&) = delete;
        ~RegionTag () { if (tagged) { popRegionTag(); } }
    private:
        bool tagged = false;
    };

//#ifndef AMREX_USE_GPU
//protected:
//#endif

    /**
     * \brief Clear this object's BoxArray, DistributionMapping, local index/ownership
     *        data, and BDKey so the container can be redefined.
     *
     * The communication-metadata caches (FillBoundary/ParallelCopy/etc.) are global
     * and are not flushed here.
     */
    void clear ();

    /**
    * \brief Return owenership of fabs. The concept of ownership only applies when UPC++
    * team is used. In that case, each fab is shared by team workers, with one
    * taking the ownership.
    */
    const std::vector<bool>& OwnerShip () const noexcept { return ownership; }
    bool isOwner (int li) const noexcept { return ownership[li]; }

    //
    // The data ...
    //
    mutable BoxArray    boxarray;
    DistributionMapping distributionMap;
    Vector<int>         indexArray;
    std::vector<bool>   ownership;
    IntVect             n_grow;
    int                 n_comp;
    mutable BDKey       m_bdkey;
    IntVect             n_filled;  // Note that IntVect is zero by default.
    bool                m_multi_ghost = false;
    Array<bool,AMREX_SPACEDIM> m_face_ghost_src{};

    //
    // Tiling
    //
    // We use tile size as the key for the inner map.

    using TAMap   = std::map<std::pair<IntVect,IntVect>, TileArray>;
    using TACache = std::map<BDKey, TAMap>;
    //
    static TACache     m_TheTileArrayCache;
    static CacheStats  m_TAC_stats;
    //
    void buildTileArray (const IntVect& tilesize, TileArray& ta) const;
    //
    void flushTileArray (const IntVect& tilesize = IntVect::TheZeroVector(),
                         bool no_assertion=false) const;
    static void flushTileArrayCache (); //!< This flushes the entire cache.

    struct CommMetaData
    {
        // The cache of local and send/recv per FillBoundary() or ParallelCopy().
        bool m_threadsafe_loc = false;
        bool m_threadsafe_rcv = false;
        std::unique_ptr<CopyComTagsContainer>      m_LocTags;
        std::unique_ptr<MapOfCopyComTagContainers> m_SndTags;
        std::unique_ptr<MapOfCopyComTagContainers> m_RcvTags;
    };

    /**
     * \brief Populate communication metadata for FillBoundary-style operations.
     *
     * \param cmd         Reference to the metadata record that will own the tag arrays.
     * \param nghost      Grow vector describing the ghost region of interest.
     * \param cross       Whether to skip corner ghost cells.
     * \param period      Periodicity object defining wrapped intersections.
     * \param multi_ghost Include overlapping ghost-node regions for grow widths greater than one.
     */
    void define_fb_metadata (CommMetaData& cmd, const IntVect& nghost, bool cross,
                             const Periodicity& period, bool multi_ghost) const;

    //
    //! FillBoundary
    struct FB
        : CommMetaData
    {
        FB (const FabArrayBase& fa, const IntVect& nghost,
            bool cross, const Periodicity& period,
            bool enforce_periodicity_only, bool override_sync,
            bool multi_ghost, IntVect const& sumboundary_src_nghost,
            Array<bool,AMREX_SPACEDIM> const& face_ghost_src = {});

        std::uint64_t m_id = std::numeric_limits<std::uint64_t>::max();
        IndexType    m_typ;
        IntVect      m_crse_ratio; //!< BoxArray in FabArrayBase may have crse_ratio.
        IntVect      m_ngrow;
        IntVect      m_sb_snghost;
        bool         m_cross;
        bool         m_epo;
        bool         m_override_sync;
        Periodicity  m_period;
        //
        Long         m_nuse{0};
        bool         m_multi_ghost = false;
        Array<bool,AMREX_SPACEDIM> m_face_ghost_src{};
        //
#if defined(__CUDACC__) && defined (AMREX_USE_CUDA)
        CudaGraph<CopyMemory> m_localCopy;
        CudaGraph<CopyMemory> m_copyToBuffer;
        CudaGraph<CopyMemory> m_copyFromBuffer;
#endif
        //
        [[nodiscard]] Long bytes () const;
    private:
        void define_fb (const FabArrayBase& fa);
        void define_epo (const FabArrayBase& fa);
        void define_os (const FabArrayBase& fa);
        void define_sb (const FabArrayBase& fa);
        void tag_one_box (int krcv, BoxArray const& ba, DistributionMapping const& dm,
                          bool build_recv_tag);
    };
    //
    using FBCache = std::multimap<BDKey,FabArrayBase::FB*>;
    using FBCacheIter = FBCache::iterator;
    //
    static FBCache    m_TheFBCache;
    static CacheStats m_FBC_stats;
    //
    /**
     * \brief Retrieve (and cache) the FillBoundary metadata for the requested halo.
     *
     * \param nghost                      Number of grow cells required.
     * \param period                      Periodicity description honoring domain wrapping.
     * \param cross                       Skip corner fills when true.
     * \param enforce_periodicity_only    Generate tags strictly for periodic exchanges.
     * \param override_sync               Use the override-sync tag pattern instead of the normal
     *                                    ghost-cell FillBoundary pattern.
     * \param sumboundary_src_nghost      Source grow vector; if every component is nonnegative,
     *                                    and neither \p enforce_periodicity_only nor
     *                                    \p override_sync is set, SumBoundary metadata is built.
     */
    const FB& getFB (const IntVect& nghost, const Periodicity& period,
                     bool cross=false, bool enforce_periodicity_only = false,
                     bool override_sync = false,
                     IntVect const& sumboundary_src_nghost = IntVect(-1)) const;

    //
    //! parallel copy or add
    struct CPC
        : CommMetaData
    {
        CPC (const FabArrayBase& dstfa, const IntVect& dstng,
             const FabArrayBase& srcfa, const IntVect& srcng,
             const Periodicity& period, bool to_ghost_cells_only = false,
             const IntVect& offset = IntVect(0));
        CPC (const BoxArray& dstba, const DistributionMapping& dstdm,
             const Vector<int>& dstidx, const IntVect& dstng,
             const BoxArray& srcba, const DistributionMapping& srcdm,
             const Vector<int>& srcidx, const IntVect& srcng,
             const Periodicity& period, int myproc);
        CPC (const BoxArray& ba, const IntVect& ng,
             const DistributionMapping& dstdm, const DistributionMapping& srcdm);

        [[nodiscard]] Long bytes () const;

        std::uint64_t m_id = std::numeric_limits<std::uint64_t>::max();
        BDKey       m_srcbdk;
        BDKey       m_dstbdk;
        IntVect     m_srcng;
        IntVect     m_dstng;
        IntVect     m_offset;
        Periodicity m_period;
        bool        m_tgco;
        BoxArray    m_srcba;
        BoxArray    m_dstba;
        //
        Long        m_nuse{0};

    private:
        void define (const BoxArray& ba_dst, const DistributionMapping& dm_dst,
                     const Vector<int>& imap_dst,
                     const BoxArray& ba_src, const DistributionMapping& dm_src,
                     const Vector<int>& imap_src,
                     int MyProc = ParallelDescriptor::MyProc());
    };

    //
    using CPCache = std::multimap<BDKey,FabArrayBase::CPC*>;
    using CPCacheIter = CPCache::iterator;
    //
    static CPCache    m_TheCPCache;
    static CacheStats m_CPC_stats;
    //
    /**
     * \brief Retrieve (and cache) the ParallelCopy metadata between two FabArrays.
     *
     * \param dstng                Destination ghost cells included in the transfer.
     * \param src                  Source FabArrayBase driving the exchange.
     * \param srcng                Source ghost cells included in the transfer.
     * \param period               Periodicity description honoring domain wrapping.
     * \param to_ghost_cells_only  Restrict transfers to destination ghost cells.
     * \param offset               Index offset pairing destination index `iv` with source index
     *                             `iv-offset`, with periodic images included as specified by
     *                             \p period.
     */
    const CPC& getCPC (const IntVect& dstng, const FabArrayBase& src, const IntVect& srcng,
                       const Periodicity& period, bool to_ghost_cells_only = false,
                       const IntVect& offset = IntVect(0)) const;

    //
    //! Rotate Boundary by 90
    struct RB90
        : CommMetaData
    {
        RB90 (const FabArrayBase& fa, const IntVect& nghost, Box const& domain);
        IntVect m_ngrow;
        Box     m_domain;
    private:
        void define (const FabArrayBase& fa);
    };
    //
    using RB90Cache = std::multimap<BDKey,FabArrayBase::RB90*>;
    using RB90CacheIter = RB90Cache::iterator;
    //
    static RB90Cache m_TheRB90Cache;
    //
    //! Retrieve the rotation-by-90 metadata used by NonLocalBC::Rotate90()
    //! for a given halo width and domain.
    const RB90& getRB90 (const IntVect& nghost, const Box& domain) const;
    //
    void flushRB90 (bool no_assertion=false) const; //!< This flushes its own RB90.
    static void flushRB90Cache (); //!< This flushes the entire cache.

    //
    //! Rotate Boundary by 180
    struct RB180
        : CommMetaData
    {
        RB180 (const FabArrayBase& fa, const IntVect& nghost, Box const& domain);
        IntVect m_ngrow;
        Box     m_domain;
    private:
        void define (const FabArrayBase& fa);
    };
    //
    using RB180Cache = std::multimap<BDKey,FabArrayBase::RB180*>;
    using RB180CacheIter = RB180Cache::iterator;
    //
    static RB180Cache m_TheRB180Cache;
    //
    //! Retrieve the rotation-by-180 metadata used by NonLocalBC::Rotate180()
    //! for a given halo width and domain.
    const RB180& getRB180 (const IntVect& nghost, const Box& domain) const;
    //
    void flushRB180 (bool no_assertion=false) const; //!< This flushes its own RB180.
    static void flushRB180Cache (); //!< This flushes the entire cache.

    //
    //! Fill polar boundary in spherical coordinates.
    struct PolarB
        : CommMetaData
    {
        PolarB (const FabArrayBase& fa, const IntVect& nghost, Box const& domain);
        IntVect m_ngrow;
        Box     m_domain;
    private:
        void define (const FabArrayBase& fa);
    };
    //
    using PolarBCache = std::multimap<BDKey,FabArrayBase::PolarB*>;
    using PolarBCacheIter = PolarBCache::iterator;
    //
    static PolarBCache m_ThePolarBCache;
    //
    //! Retrieve the spherical polar-boundary metadata used by
    //! NonLocalBC::FillPolar() for a given halo width and domain.
    const PolarB& getPolarB (const IntVect& nghost, const Box& domain) const;
    //
    void flushPolarB (bool no_assertion=false) const; //!< This flushes its own PolarB.
    static void flushPolarBCache (); //!< This flushes the entire cache.

#ifdef AMREX_USE_GPU
    //
    //! For ParallelFor(FabArray)
    struct ParForInfo
    {
        enum class Kind { full, strided, redblack, typed };
        struct RedBlack {};

        //! One BoxIndexer per box, grown by nghost.
        ParForInfo (const FabArrayBase& fa, const IntVect& nghost);
        //! One BoxIndexer per box over the points equal to offset modulo stride.
        ParForInfo (const FabArrayBase& fa, const IntVect& stride, const IntVect& offset);
        //! One BoxIndexer per box over the box coarsened by 2 in x, plus the box's x bounds.
        ParForInfo (const FabArrayBase& fa, RedBlack);
        //! One BoxIndexer per box, converted to typ and grown by nghost.
        ParForInfo (const FabArrayBase& fa, IndexType typ, const IntVect& nghost);
        ~ParForInfo ();

        int getNBlocksPerBox (int nthreads) const {
            return int((m_ncellsmax+nthreads-1)/nthreads);
        }
        BoxIndexer const* getBoxes () const { return m_boxes; }
        //! Red-black only: the lower and upper x bounds of each box.
        int const* getXBounds () const { return m_xbounds; }

        ParForInfo () = delete;
        ParForInfo (ParForInfo const&) = delete;
        ParForInfo (ParForInfo &&) = delete;
        void operator= (ParForInfo const&) = delete;
        void operator= (ParForInfo &&) = delete;

        BATransformer m_bat;
        Kind m_kind = Kind::full;
        IntVect m_ng;
        IntVect m_stride{1};
        IntVect m_offset{0};
        IndexType m_typ;
        Long m_ncellsmax = 0;
        BoxIndexer* m_boxes = nullptr;
        int const* m_xbounds = nullptr;
        char* m_hp = nullptr;
    };

    /**
     * \brief Obtain metadata describing how to launch device ParallelFor over this FabArray.
     *
     * \param nghost Grow vector describing which halo width will participate in the loop.
     */
    ParForInfo const& getParForInfo (const IntVect& nghost) const;

    /**
     * \brief Obtain metadata for launching device ParallelFor over the valid
     * points whose index equals \p offset modulo \p stride.
     *
     * Each box gets one BoxIndexer. Its lower corner is the first such point
     * and its lengths are the numbers of such points.
     */
    ParForInfo const& getParForInfo (const IntVect& stride, const IntVect& offset) const;

    /**
     * \brief Obtain metadata for a red-black ParallelFor over the valid region.
     *
     * Each box gets a BoxIndexer over the box coarsened by 2 in x, whose
     * points ic stand for the pairs i = 2*ic and 2*ic+1, and its x bounds.
     */
    ParForInfo const& getParForInfoRedBlack () const;

    /**
     * \brief Obtain metadata for launching device ParallelFor over the boxes
     * converted to index type \p typ and grown by \p nghost.
     */
    ParForInfo const& getParForInfo (IndexType typ, const IntVect& nghost) const;

    static std::multimap<BDKey,ParForInfo*> m_TheParForCache;

    void flushParForInfo (bool no_assertion=false) const; // flushes its own cache
    static void flushParForCache (); // flushes the entire cache

#endif

    //
    //! Keep track of how many FabArrays are built with the same BDKey.
    static std::map<BDKey, int> m_BD_count;
    //
    //! clear BD count and caches associated with this BD, if no other is using this BD.
    void clearThisBD (bool no_assertion=false) const;
    //
    //! add the current BD into BD count database
    void addThisBD ();
    //
    struct FabArrayStats
    {
        int  num_fabarrays{0};
        int  max_num_fabarrays{0};
        int  max_num_boxarrays{0};
        int  max_num_ba_use{1};
        Long num_build{0};

        void recordBuild () noexcept {
            ++num_fabarrays;
            ++num_build;
            max_num_fabarrays = std::max(max_num_fabarrays, num_fabarrays);
        }
        void recordDelete () noexcept {
            --num_fabarrays;
        }
        void recordMaxNumBoxArrays (int n) noexcept {
            max_num_boxarrays = std::max(max_num_boxarrays, n);
        }
        void recordMaxNumBAUse (int n) noexcept {
            max_num_ba_use = std::max(max_num_ba_use, n);
        }
        void print () const {
            amrex::Print(Print::AllProcs) << "### FabArray ###\n"
                                          << "    tot # of builds       : " << num_build         << "\n"
                                          << "    max # of FabArrays    : " << max_num_fabarrays << "\n"
                                          << "    max # of BoxArrays    : " << max_num_boxarrays << "\n"
                                          << "    max # of BoxArray uses: " << max_num_ba_use    << "\n";
        }
    };
    static AMREX_EXPORT FabArrayStats m_FA_stats;

    static AMREX_EXPORT bool m_alloc_single_chunk;

    //! With GPU-aware MPI, FillBoundary and SumBoundary unpack messages as
    //! they arrive when a rank receives at least this many bytes in one
    //! call (`amrex.fb.on_arrival_min_bytes`). Below it, the messages are
    //! unpacked together after all have arrived.
    static AMREX_EXPORT Long m_fb_on_arrival_min_bytes;

    //! Query whether single-chunk allocation is enabled for new FabArrays.
    [[nodiscard]] static bool getAllocSingleChunk () { return m_alloc_single_chunk; }

    //! Generate a monotonically increasing identifier for communication metadata objects.
    [[nodiscard]] static std::uint64_t getNextCommMetaDataId ();

private:

    void flushFB (bool no_assertion=false) const; //!< This flushes its own FB.
    static void flushFBCache (); //!< This flushes the entire cache.

    void flushCPC (bool no_assertion=false) const; //!< This flushes its own CPC.
    static void flushCPCache (); //!< This flusheds the entire cache.
};

/// \cond DOXYGEN_IGNORE
namespace detail {
    class SingleChunkArena final
        : public Arena
    {
    public:
        SingleChunkArena (Arena* a_arena, std::size_t a_size);
        ~SingleChunkArena () override;

        SingleChunkArena () = delete;
        SingleChunkArena (const SingleChunkArena& rhs) = delete;
        SingleChunkArena (SingleChunkArena&& rhs) = delete;
        SingleChunkArena& operator= (const SingleChunkArena& rhs) = delete;
        SingleChunkArena& operator= (SingleChunkArena&& rhs) = delete;

        [[nodiscard]] void* alloc (std::size_t sz) override;
        void free (void* pt) override;
#ifdef AMREX_USE_GPU
        void streamOrderedFree (void* pt, gpuStream_t stream) override;
#endif

        // isDeviceAccessible and isHostAccessible can both be true.
        [[nodiscard]] bool isDeviceAccessible () const override;
        [[nodiscard]] bool isHostAccessible () const override;

        [[nodiscard]] bool isManaged () const override;
        [[nodiscard]] bool isDevice () const override;
        [[nodiscard]] bool isPinned () const override;

        [[nodiscard]] void* data () const noexcept { return (void*) m_root; }

    private:
        DataAllocator m_dallocator;
        char* m_root = nullptr;
        char* m_free = nullptr;
        std::size_t m_size = 0;
    };
}
/// \endcond

//! Convenience wrapper that forwards to `fa.nComp()`.
[[nodiscard]] int nComp (FabArrayBase const& fa);
//! Convenience wrapper that forwards to `fa.nGrowVect()`.
[[nodiscard]] IntVect nGrowVect (FabArrayBase const& fa);
//! Convenience wrapper that forwards to `fa.boxArray()`.
[[nodiscard]] BoxArray const& boxArray (FabArrayBase const& fa);
//! Convenience wrapper that forwards to `fa.DistributionMap()`.
[[nodiscard]] DistributionMapping const& DistributionMap (FabArrayBase const& fa);

#ifdef BL_USE_MPI
//! Check received message sizes; \p tag is the expected tag reported on an error.
bool CheckRcvStats (Vector<MPI_Status>& recv_stats, const Vector<std::size_t>& recv_size, int tag);
#endif

std::ostream& operator<< (std::ostream& os, const FabArrayBase::BDKey& id);

}

#endif
