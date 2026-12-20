
#include <AMReX_FabArrayBase.H>
#include <AMReX_BackgroundThread.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Utility.H>
#include <AMReX_Geometry.H>
#include <AMReX_FArrayBox.H>
#include <AMReX_NonLocalBC.H>

#ifdef AMREX_USE_GPU
#include <AMReX_MFParallelForG.H>
#endif

#ifdef AMREX_MEM_PROFILING
#include <AMReX_MemProfiler.H>
#endif

#ifdef AMREX_USE_EB
#include <AMReX_EB2.H>
#include <AMReX_EBFabFactory.H>
#endif

#include <algorithm>
#include <set>
#include <utility>

namespace amrex {

int FabArrayBase::MaxComp = 25;

#if defined(AMREX_USE_GPU)

#if AMREX_SPACEDIM == 1
IntVect FabArrayBase::mfiter_tile_size(1024000);
#elif AMREX_SPACEDIM == 2
IntVect FabArrayBase::mfiter_tile_size(1024000,1024000);
#else
IntVect FabArrayBase::mfiter_tile_size(1024000,1024000,1024000);
#endif

#else

#if AMREX_SPACEDIM == 1
IntVect FabArrayBase::mfiter_tile_size(1024000);
#elif AMREX_SPACEDIM == 2
IntVect FabArrayBase::mfiter_tile_size(1024000,1024000);
#else
IntVect FabArrayBase::mfiter_tile_size(1024000,8,8);
#endif

#endif

#if defined(AMREX_USE_GPU) || !defined(AMREX_USE_OMP)
IntVect FabArrayBase::comm_tile_size(AMREX_D_DECL(1024000, 1024000, 1024000));
#else
IntVect FabArrayBase::comm_tile_size(AMREX_D_DECL(1024000, 8, 8));
#endif

FabArrayBase::TACache              FabArrayBase::m_TheTileArrayCache;
FabArrayBase::FBCache              FabArrayBase::m_TheFBCache;
FabArrayBase::CPCache              FabArrayBase::m_TheCPCache;
FabArrayBase::RB90Cache            FabArrayBase::m_TheRB90Cache;
FabArrayBase::RB180Cache           FabArrayBase::m_TheRB180Cache;
FabArrayBase::PolarBCache          FabArrayBase::m_ThePolarBCache;
FabArrayBase::FPinfoCache          FabArrayBase::m_TheFillPatchCache;
FabArrayBase::CFinfoCache          FabArrayBase::m_TheCrseFineCache;

#ifdef AMREX_USE_GPU
std::multimap<FabArrayBase::BDKey,FabArrayBase::ParForInfo*> FabArrayBase::m_TheParForCache;
#endif

FabArrayBase::CacheStats           FabArrayBase::m_TAC_stats("TileArrayCache");
FabArrayBase::CacheStats           FabArrayBase::m_FBC_stats("FBCache");
FabArrayBase::CacheStats           FabArrayBase::m_CPC_stats("CopyCache");
FabArrayBase::CacheStats           FabArrayBase::m_FPinfo_stats("FillPatchCache");
FabArrayBase::CacheStats           FabArrayBase::m_CFinfo_stats("CrseFineCache");

std::map<FabArrayBase::BDKey, int> FabArrayBase::m_BD_count;

FabArrayBase::FabArrayStats        FabArrayBase::m_FA_stats;

std::map<std::string,FabArrayBase::meminfo> FabArrayBase::m_mem_usage;
std::vector<std::string>                    FabArrayBase::m_region_tag;

bool                               FabArrayBase::m_alloc_single_chunk = false;
Long                               FabArrayBase::m_fb_on_arrival_min_bytes = 65536;

namespace
{
    bool initialized = false;
    std::uint64_t comm_meta_data_id = 0;
}

void
FabArrayBase::Initialize ()
{
    if (initialized) { return; }
    initialized = true;

    ParmParse pp("fabarray");

    Vector<int> tilesize(AMREX_SPACEDIM);

    if (pp.queryarr("mfiter_tile_size", tilesize, 0, AMREX_SPACEDIM))
    {
        for (int i=0; i<AMREX_SPACEDIM; i++) { FabArrayBase::mfiter_tile_size[i] = tilesize[i]; }
    }
    else
    {
        pp.addarr("mfiter_tile_size", std::vector<int>{AMREX_D_DECL(FabArrayBase::mfiter_tile_size[0],
                                                                    FabArrayBase::mfiter_tile_size[1],
                                                                    FabArrayBase::mfiter_tile_size[2])});
    }

    if (pp.queryarr("comm_tile_size", tilesize, 0, AMREX_SPACEDIM))
    {
        for (int i=0; i<AMREX_SPACEDIM; i++) { FabArrayBase::comm_tile_size[i] = tilesize[i]; }
    }
    else
    {
        pp.addarr("comm_tile_size", std::vector<int>{AMREX_D_DECL(FabArrayBase::comm_tile_size[0],
                                                                  FabArrayBase::comm_tile_size[1],
                                                                  FabArrayBase::comm_tile_size[2])});
    }

    pp.query("maxcomp", FabArrayBase::MaxComp);
    MaxComp = std::max(MaxComp, 1);

    ParmParse ppmf("amrex.mf");
    ppmf.queryAdd("alloc_single_chunk", FabArrayBase::m_alloc_single_chunk);

    ParmParse ppfb("amrex.fb");
    ppfb.queryAdd("on_arrival_min_bytes", FabArrayBase::m_fb_on_arrival_min_bytes);

    amrex::ExecOnFinalize(FabArrayBase::Finalize);

#ifdef AMREX_MEM_PROFILING
    MemProfiler::add(m_TAC_stats.name, std::function<MemProfiler::MemInfo()>
                     ([] () -> MemProfiler::MemInfo {
                         return {m_TAC_stats.bytes, m_TAC_stats.bytes_hwm};
                     }));
    MemProfiler::add(m_FBC_stats.name, std::function<MemProfiler::MemInfo()>
                     ([] () -> MemProfiler::MemInfo {
                         return {m_FBC_stats.bytes, m_FBC_stats.bytes_hwm};
                     }));
    MemProfiler::add(m_CPC_stats.name, std::function<MemProfiler::MemInfo()>
                     ([] () -> MemProfiler::MemInfo {
                         return {m_CPC_stats.bytes, m_CPC_stats.bytes_hwm};
                     }));
    MemProfiler::add(m_FPinfo_stats.name, std::function<MemProfiler::MemInfo()>
                     ([] () -> MemProfiler::MemInfo {
                         return {m_FPinfo_stats.bytes, m_FPinfo_stats.bytes_hwm};
                     }));
    MemProfiler::add(m_CFinfo_stats.name, std::function<MemProfiler::MemInfo()>
                     ([] () -> MemProfiler::MemInfo {
                         return {m_CFinfo_stats.bytes, m_CFinfo_stats.bytes_hwm};
                     }));
#endif
}

FabArrayBase::FabArrayBase (const BoxArray&            bxs,
                            const DistributionMapping& dm,
                            int                        nvar,
                            int                        ngrow)
    : FabArrayBase(bxs,dm,nvar,IntVect(ngrow))
{}

FabArrayBase::FabArrayBase (const BoxArray&            bxs,
                            const DistributionMapping& dm,
                            int                        nvar,
                            const IntVect&             ngrow)
{
    define(bxs,dm,nvar,ngrow);
    m_bdkey = getBDKey();
}

void
FabArrayBase::define (const BoxArray&            bxs,
                      const DistributionMapping& dm,
                      int                        nvar,
                      int                        ngrow)
{
    define(bxs, dm, nvar, IntVect(ngrow));
}

void
FabArrayBase::define (const BoxArray&            bxs,
                      const DistributionMapping& dm,
                      int                        nvar,
                      const IntVect&             ngrow)
{
    BL_ASSERT(ngrow.allGE(0));
    BL_ASSERT(boxarray.empty());
    indexArray.clear();
    ownership.clear();
    n_grow = ngrow;
    n_comp = nvar;
    n_filled = IntVect(0);

    boxarray = bxs;

    BL_ASSERT(dm.ProcessorMap().size() == bxs.size());
    distributionMap = dm;

    indexArray = distributionMap.getIndexArray();
    ownership = distributionMap.getOwnerShip();
}

void
FabArrayBase::clear ()
{
    boxarray.clear();
    distributionMap = DistributionMapping();
    indexArray.clear();
    ownership.clear();
    m_bdkey = BDKey();
}

Box
FabArrayBase::fabbox (int K) const noexcept
{
    return amrex::grow(boxarray[K], n_grow);
}

Long
FabArrayBase::bytesOfMapOfCopyComTagContainers (const FabArrayBase::MapOfCopyComTagContainers& m)
{
    Long r = static_cast<Long>(sizeof(MapOfCopyComTagContainers));
    for (auto const& it : m) {
        r += static_cast<Long>(sizeof(it.first)) + amrex::bytesOf(it.second)
            + amrex::gcc_map_node_extra_bytes;
    }
    return r;
}

Long
FabArrayBase::CPC::bytes () const
{
    Long cnt = sizeof(FabArrayBase::CPC);

    if (m_LocTags) {
        cnt += amrex::bytesOf(*m_LocTags);
    }

    if (m_SndTags) {
        cnt += FabArrayBase::bytesOfMapOfCopyComTagContainers(*m_SndTags);
    }

    if (m_RcvTags) {
        cnt += FabArrayBase::bytesOfMapOfCopyComTagContainers(*m_RcvTags);
    }

    return cnt;
}

Long
FabArrayBase::FB::bytes () const
{
    Long cnt = static_cast<Long>(sizeof(FabArrayBase::FB));

    if (m_LocTags) {
        cnt += amrex::bytesOf(*m_LocTags);
    }

    if (m_SndTags) {
        cnt += FabArrayBase::bytesOfMapOfCopyComTagContainers(*m_SndTags);
    }

    if (m_RcvTags) {
        cnt += FabArrayBase::bytesOfMapOfCopyComTagContainers(*m_RcvTags);
    }

    return cnt;
}

Long
FabArrayBase::TileArray::bytes () const
{
    // NOLINTNEXTLINE
    return sizeof(*this)
        + (amrex::bytesOf(this->numLocalTiles)     - sizeof(this->numLocalTiles))
        + (amrex::bytesOf(this->indexMap)          - sizeof(this->indexMap))
        + (amrex::bytesOf(this->localIndexMap)     - sizeof(this->localIndexMap))
        + (amrex::bytesOf(this->localTileIndexMap) - sizeof(this->localTileIndexMap))
        + (amrex::bytesOf(this->tileArray)         - sizeof(this->tileArray));
}

//
// Stuff used for copy() caching.
//

FabArrayBase::CPC::CPC (const FabArrayBase& dstfa, const IntVect& dstng,
                        const FabArrayBase& srcfa, const IntVect& srcng,
                        const Periodicity& period, bool to_ghost_cells_only,
                        const IntVect& offset)
    : m_id(comm_meta_data_id++),
      m_srcbdk(srcfa.getBDKey()),
      m_dstbdk(dstfa.getBDKey()),
      m_srcng(srcng),
      m_dstng(dstng),
      m_offset(offset),
      m_period(period),
      m_tgco(to_ghost_cells_only),
      m_srcba(srcfa.boxArray()),
      m_dstba(dstfa.boxArray())
{
    this->define(m_dstba, dstfa.DistributionMap(), dstfa.IndexArray(),
                 m_srcba, srcfa.DistributionMap(), srcfa.IndexArray());
}

FabArrayBase::CPC::CPC (const BoxArray& dstba, const DistributionMapping& dstdm,
                        const Vector<int>& dstidx, const IntVect& dstng,
                        const BoxArray& srcba, const DistributionMapping& srcdm,
                        const Vector<int>& srcidx, const IntVect& srcng,
                        const Periodicity& period, int myproc)
    : m_id(comm_meta_data_id++),
      m_srcng(srcng),
      m_dstng(dstng),
      m_period(period),
      m_tgco(false),
      m_srcba(srcba),
      m_dstba(dstba)
{
    this->define(dstba, dstdm, dstidx, srcba, srcdm, srcidx, myproc);
}

void
FabArrayBase::CPC::define (const BoxArray& ba_dst, const DistributionMapping& dm_dst,
                           const Vector<int>& imap_dst,
                           const BoxArray& ba_src, const DistributionMapping& dm_src,
                           const Vector<int>& imap_src,
                           int MyProc)
{
    BL_PROFILE("FabArrayBase::CPC::define()");

    BL_ASSERT(!ba_dst.empty() && !ba_src.empty());
    BL_ASSERT(ba_dst.ixType() == ba_src.ixType());

    m_LocTags = std::make_unique<CopyComTag::CopyComTagsContainer>();
    m_SndTags = std::make_unique<CopyComTag::MapOfCopyComTagContainers>();
    m_RcvTags = std::make_unique<CopyComTag::MapOfCopyComTagContainers>();

    if (!(imap_dst.empty() && imap_src.empty()))
    {
        const int nlocal_src = static_cast<int>(imap_src.size());
        const IntVect& ng_src = m_srcng;
        const int nlocal_dst = static_cast<int>(imap_dst.size());
        const IntVect& ng_dst = m_dstng;

        std::vector< std::pair<int,Box> > isects;

        // Reach of the intersections below: src grow + dst grow + |offset|,
        // plus one in each nodal direction, because a nodal box is one
        // longer than the periodic length.
        IntVect const reach = ng_src + ng_dst + ba_dst.ixType().toIntVect()
            + amrex::max(m_offset, -m_offset);
        std::vector<IntVect> pshifts = m_period.shiftIntVect(reach);
        for (auto& pit : pshifts) { pit += m_offset; }

        auto& send_tags = *m_SndTags;

        for (int i = 0; i < nlocal_src; ++i)
        {
            const int   k_src = imap_src[i];
            const Box& bx_src = amrex::grow(ba_src[k_src], ng_src);

            for (auto const& pit : pshifts)
            {
                ba_dst.intersections(bx_src+pit, isects, false, ng_dst);

                for (auto const& is : isects)
                {
                    const int k_dst     = is.first;
                    const Box& bx       = is.second;
                    const int dst_owner = dm_dst[k_dst];

                    if (ParallelDescriptor::sameTeam(dst_owner)) {
                        continue; // local copy will be dealt with later
                    } else if (MyProc == dm_src[k_src]) {
                        BoxList const bl_dst = m_tgco ? boxDiff(bx, ba_dst[k_dst]) : BoxList(bx);
                        for (auto const& b : bl_dst) {
                            send_tags[dst_owner].emplace_back(b, b-pit, k_dst, k_src);
                        }
                    }
                }
            }
        }

        auto& recv_tags = *m_RcvTags;

        bool check_local = false, check_remote = false;
#if defined(AMREX_USE_GPU)
        check_local = true;
        check_remote = true;
#elif defined(AMREX_USE_OMP)
        if (omp_get_max_threads() > 1) {
            check_local = true;
            check_remote = true;
        }
#endif

        if (ParallelDescriptor::TeamSize() > 1) {
            check_local = true;
        }

        m_threadsafe_loc = true;
        m_threadsafe_rcv = true;
        for (int i = 0; i < nlocal_dst; ++i)
        {
            BoxList bl_local(ba_dst.ixType());
            BoxList bl_remote(ba_dst.ixType());

            const int   k_dst = imap_dst[i];
            const Box& bx_dst_valid = ba_dst[k_dst];
            const Box& bx_dst = amrex::grow(bx_dst_valid, ng_dst);

            for (auto const& pit : pshifts)
            {
                ba_src.intersections(bx_dst-pit, isects, false, ng_src);

                for (auto const& is : isects)
                {
                    const int k_src     = is.first;
                    const Box& bx       = is.second + pit;
                    const int src_owner = dm_src[k_src];

                    BoxList const bl_dst = m_tgco ? boxDiff(bx,bx_dst_valid) : BoxList(bx);
                    for (auto const& b : bl_dst) {
                        if (ParallelDescriptor::sameTeam(src_owner, MyProc)) { // local copy
                            const BoxList tilelist(b, FabArrayBase::comm_tile_size);
                            for (auto const& btile : tilelist) {
                                m_LocTags->emplace_back(btile, btile-pit, k_dst, k_src);
                            }
                            if (check_local) {
                                bl_local.push_back(b);
                            }
                        } else if (MyProc == dm_dst[k_dst]) {
                            recv_tags[src_owner].emplace_back(b, b-pit, k_dst, k_src);
                            if (check_remote) {
                                bl_remote.push_back(b);
                            }
                        }
                    }
                }
            }

            if (m_threadsafe_loc) {
                if ((bl_local.size() > 1) &&
                    ! BoxArray(std::move(bl_local)).isDisjoint())
                {
                    m_threadsafe_loc = false;
                    check_local = false; // No need to check anymore
                }
            }

            if (m_threadsafe_rcv) {
                if ((bl_remote.size() > 1) &&
                    ! BoxArray(std::move(bl_remote)).isDisjoint())
                {
                    m_threadsafe_rcv = false;
                    check_remote = false; // No need to check anymore
                }
            }
        }

        for (int ipass = 0; ipass < 2; ++ipass) // pass 0: send; pass 1: recv
        {
            CopyComTag::MapOfCopyComTagContainers & Tags = (ipass == 0) ? *m_SndTags : *m_RcvTags;
            for (auto& kv : Tags)
            {
                std::vector<CopyComTag>& cctv = kv.second;
                // We need to fix the order so that the send and recv processes match.
                std::sort(cctv.begin(), cctv.end());
            }
        }
    }
}

FabArrayBase::CPC::CPC (const BoxArray& ba, const IntVect& ng,
                        const DistributionMapping& dstdm, const DistributionMapping& srcdm)
    : m_id(comm_meta_data_id++),
      m_srcng(ng),
      m_dstng(ng),
      m_tgco(false),
      m_srcba(ba),
      m_dstba(ba)
{
    BL_ASSERT(!ba.empty());

    m_LocTags = std::make_unique<CopyComTag::CopyComTagsContainer>();
    m_SndTags = std::make_unique<CopyComTag::MapOfCopyComTagContainers>();
    m_RcvTags = std::make_unique<CopyComTag::MapOfCopyComTagContainers>();

    const int myproc = ParallelDescriptor::MyProc();

    for (int i = 0, N = static_cast<int>(ba.size()); i < N; ++i)
    {
        const int src_owner = srcdm[i];
        const int dst_owner = dstdm[i];
        if (src_owner == myproc || dst_owner == myproc)
        {
            const Box& bx = amrex::grow(ba[i], ng);
            const BoxList tilelist(bx, FabArrayBase::comm_tile_size);
            if (src_owner == myproc && dst_owner == myproc)
            {
                for (const Box& tbx : tilelist)
                {
                    m_LocTags->emplace_back(tbx, tbx, i, i);
                }
            }
            else
            {
                auto& Tags = (src_owner == myproc) ? (*m_SndTags)[dst_owner] : (*m_RcvTags)[src_owner];
                Tags.emplace_back(bx, bx, i, i);
            }
        }
    }
}

void
FabArrayBase::flushCPC (bool no_assertion) const
{
    amrex::ignore_unused(no_assertion);
    BL_ASSERT(no_assertion || getBDKey() == m_bdkey);

    std::vector<CPCacheIter> others;

    std::pair<CPCacheIter,CPCacheIter> er_it = m_TheCPCache.equal_range(m_bdkey);

    for (auto it = er_it.first; it != er_it.second; ++it)
    {
        const BDKey& srckey = it->second->m_srcbdk;
        const BDKey& dstkey = it->second->m_dstbdk;

        BL_ASSERT((srckey==dstkey && srckey==m_bdkey) ||
                  (m_bdkey==srckey) || (m_bdkey==dstkey));

        if (srckey != dstkey) {
            const BDKey& otherkey = (m_bdkey == srckey) ? dstkey : srckey;
            std::pair<CPCacheIter,CPCacheIter> o_er_it = m_TheCPCache.equal_range(otherkey);
            for (auto oit = o_er_it.first; oit != o_er_it.second; ++oit)
            {
                if (it->second == oit->second) {
                    others.push_back(oit);
                }
            }
        }

#ifdef AMREX_MEM_PROFILING
        m_CPC_stats.bytes -= it->second->bytes();
#endif
        m_CPC_stats.recordErase(it->second->m_nuse);
        delete it->second;
    }

    m_TheCPCache.erase(er_it.first, er_it.second);

    for (auto const& it : others) {
        m_TheCPCache.erase(it);
    }
}

void
FabArrayBase::flushCPCache ()
{
    std::vector<CPC*> cpcs;
    for (auto const& it : m_TheCPCache)
    {
        if (it.first == it.second->m_srcbdk) {
            m_CPC_stats.recordErase(it.second->m_nuse);
            cpcs.push_back(it.second);
        }
    }
    for (auto& c : cpcs) {
        delete c;
    }
    m_TheCPCache.clear();
#ifdef AMREX_MEM_PROFILING
    m_CPC_stats.bytes = 0L;
#endif
}

const FabArrayBase::CPC&
FabArrayBase::getCPC (const IntVect& dstng, const FabArrayBase& src, const IntVect& srcng,
                      const Periodicity& period, bool to_ghost_cells_only,
                      const IntVect& offset) const
{
    BL_PROFILE("FabArrayBase::getCPC()");

    BL_ASSERT(getBDKey() == m_bdkey);
    BL_ASSERT(src.getBDKey() == src.m_bdkey);
    BL_ASSERT(boxArray().ixType() == src.boxArray().ixType());

    const BDKey& srckey = src.getBDKey();
    const BDKey& dstkey =     getBDKey();

    std::pair<CPCacheIter,CPCacheIter> er_it = m_TheCPCache.equal_range(dstkey);

    for (auto it = er_it.first; it != er_it.second; ++it)
    {
        if (it->second->m_srcng  == srcng &&
            it->second->m_dstng  == dstng &&
            it->second->m_offset == offset &&
            it->second->m_srcbdk == srckey &&
            it->second->m_dstbdk == dstkey &&
            it->second->m_period == period &&
            it->second->m_tgco   == to_ghost_cells_only &&
            it->second->m_srcba  == src.boxArray() &&
            it->second->m_dstba  == boxArray())
        {
            ++(it->second->m_nuse);
            m_CPC_stats.recordUse();
            return *(it->second);
        }
    }

    // Have to build a new one
    CPC* new_cpc = new CPC(*this, dstng, src, srcng, period, to_ghost_cells_only, offset);

#ifdef AMREX_MEM_PROFILING
    m_CPC_stats.bytes += new_cpc->bytes();
    m_CPC_stats.bytes_hwm = std::max(m_CPC_stats.bytes_hwm, m_CPC_stats.bytes);
#endif

    new_cpc->m_nuse = 1;
    m_CPC_stats.recordBuild();
    m_CPC_stats.recordUse();

    m_TheCPCache.insert(er_it.second, CPCache::value_type(dstkey,new_cpc));
    if (srckey != dstkey) {
        m_TheCPCache.insert(          CPCache::value_type(srckey,new_cpc));
    }

    return *new_cpc;
}

//
// Some stuff for fill boundary
//

namespace {

// A copy to the ghost cells dbx of a box from the ghost cells of a neighbor,
// which is given by its index in GhostSrcFinder::m_nbrs.
struct GhostSrcTag
{
    int inb;
    Box dbx;
};

// Split box b into parts that are each on one side of box ref in every
// direction, and call f(part, rank, sector). The rank is the number of
// directions in which the part is outside ref, and the sector tells on which
// side of ref it is in each direction.
template <typename F>
void for_each_rank_part (Box const& b, Box const& ref, F const& f)
{
    // In each direction, the non-empty ones of below, inside and above ref.
    int lo[AMREX_SPACEDIM][3];
    int hi[AMREX_SPACEDIM][3];
    int side[AMREX_SPACEDIM][3];
    int n[AMREX_SPACEDIM];
    for (int d = 0, stride = 1; d < AMREX_SPACEDIM; ++d, stride *= 3) {
        const int blo = b.smallEnd(d), bhi = b.bigEnd(d);
        const int rlo = ref.smallEnd(d), rhi = ref.bigEnd(d);
        int m = 0;
        if (blo < rlo) {
            lo[d][m] = blo; hi[d][m] = std::min(bhi,rlo-1); side[d][m] = 0; ++m;
        }
        if (std::max(blo,rlo) <= std::min(bhi,rhi)) {
            lo[d][m] = std::max(blo,rlo); hi[d][m] = std::min(bhi,rhi); side[d][m] = stride; ++m;
        }
        if (bhi > rhi) {
            lo[d][m] = std::max(blo,rhi+1); hi[d][m] = bhi; side[d][m] = 2*stride; ++m;
        }
        if (m == 0) { return; }
        n[d] = m;
    }
    int idx[AMREX_SPACEDIM] = {};
    Box part = b;
    while (true) {
        int rank = 0;
        int sector = 0;
        for (int d = 0, stride = 1; d < AMREX_SPACEDIM; ++d, stride *= 3) {
            part.setSmall(d, lo[d][idx[d]]);
            part.setBig  (d, hi[d][idx[d]]);
            if (side[d][idx[d]] != stride) { ++rank; }
            sector += side[d][idx[d]];
        }
        f(part, rank, sector);
        int d = 0;
        for (; d < AMREX_SPACEDIM; ++d) {
            if (++idx[d] < n[d]) { break; }
            idx[d] = 0;
        }
        if (d == AMREX_SPACEDIM) { break; }
    }
}

// Finds the ghost cells of a box that are filled from the ghost cells of
// other boxes, see FabArrayBase::setFaceGhostSource(). ng_src is nghost in the
// source directions and zero in the others. The rank of a cell in a box is
// the number of directions in which it is outside the valid box. A cell is
// filled from one box where it is a source of lower rank, the lowest there
// is. The sender and the receiver must both use this class, so that their
// tags match.
class GhostSrcFinder
{
public:
    // A box with valid or source cells in the grown receiving box. bx is its
    // valid box shifted to where the receiving box sees it, so a source cell
    // is the destination cell plus shift.
    struct Neighbor { int k; IntVect shift; Box bx; };

    GhostSrcFinder (BoxArray const& ba, IntVect const& nghost, IntVect const& ng_src,
                    std::vector<IntVect> const& pshifts)
        : m_ba(&ba), m_nghost(nghost), m_ng_src(ng_src), m_pshifts(&pshifts),
          m_bl(ba.ixType()), m_bl_tmp(ba.ixType()), m_bl_diff(ba.ixType()),
          m_bl_done(ba.ixType())
    {}

    // Find the neighbors and the tags of box krcv.
    void define (int krcv);

    std::vector<Neighbor> m_nbrs;
    std::vector<GhostSrcTag> m_tags; // no cell is in more than one

private:
    struct Part { Box bx; int rank; int sector; };
    struct Source { Box bx; int rank; int inb; };

    static constexpr int nsectors = AMREX_D_TERM(3,*3,*3);

    void remove (Box const& b) // remove b from m_bl
    {
        m_bl_tmp.clear();
        for (auto const& c : m_bl) {
            if (c.intersects(b)) {
                amrex::boxDiff(m_bl_diff, c, b);
                m_bl_tmp.join(m_bl_diff);
            } else {
                m_bl_tmp.push_back(c);
            }
        }
        std::swap(m_bl, m_bl_tmp);
    }

    BoxArray const* m_ba;
    IntVect m_nghost;
    IntVect m_ng_src;
    std::vector<IntVect> const* m_pshifts;

    // work space
    std::vector< std::pair<int,Box> > m_isects;
    std::vector<Part> m_valid_parts;
    std::vector<Part> m_dsts;
    std::vector<Source> m_srcs;
    std::vector<Box> m_sbx;
    BoxList m_bl, m_bl_tmp, m_bl_diff, m_bl_done;
};

void GhostSrcFinder::define (int krcv)
{
    m_tags.clear();
    m_nbrs.clear();

    const BoxArray& ba = *m_ba;
    const Box& vbx = ba[krcv];
    const Box& gbx = amrex::grow(vbx, m_nghost);

    // Only the ghost cells outside in more than one direction can be
    // destinations. Find the parts of them that are valid in some box, and
    // the sectors that a single box covers, which is the common case.
    m_valid_parts.clear();
    bool covered[nsectors] = {};
    for (auto const& pit : *m_pshifts)
    {
        ba.intersections(gbx+pit, m_isects, false, m_ng_src);
        for (auto const& is : m_isects)
        {
            const Box& bx = ba[is.first] - pit;
            m_nbrs.push_back({is.first, pit, bx});
            const Box& b = bx & gbx;
            if (!b.ok()) { continue; }
            for_each_rank_part(b, vbx, [&] (Box const& part, int rank, int sector)
            {
                if (rank < 2 || covered[sector]) { return; }
                bool full = true;
                for (int d = 0, m = sector; d < AMREX_SPACEDIM; ++d, m /= 3) {
                    const int len = (m%3 == 1) ? vbx.length(d) : m_nghost[d];
                    full = full && (part.length(d) == len);
                }
                if (full) {
                    covered[sector] = true;
                } else {
                    m_valid_parts.push_back({part, rank, sector});
                }
            });
        }
    }

    m_dsts.clear();
    for_each_rank_part(gbx, vbx, [&] (Box const& part, int rank, int sector)
    {
        if (rank < 2 || covered[sector]) { return; }
        m_bl.clear();
        m_bl.push_back(part);
        for (auto const& vp : m_valid_parts) {
            if (vp.sector == sector) { remove(vp.bx); }
        }
        for (auto const& b : m_bl) { m_dsts.push_back({b, rank, sector}); }
    });
    if (m_dsts.empty()) { return; }

    // The part of gbx with the valid and source cells of each neighbor.
    m_sbx.clear();
    for (auto const& nb : m_nbrs) {
        m_sbx.push_back(amrex::grow(nb.bx,m_ng_src) & gbx);
    }
    const int nnbrs = static_cast<int>(m_nbrs.size());

    for (auto const& dst : m_dsts)
    {
        // The sources of lower rank than dst that overlap it.
        m_srcs.clear();
        for (int inb = 0; inb < nnbrs; ++inb)
        {
            const Box& sbx = m_sbx[inb] & dst.bx;
            if (!sbx.ok()) { continue; }
            for_each_rank_part(sbx, m_nbrs[inb].bx, [&] (Box const& src, int rank, int)
            {
                if (rank > 0 && rank < dst.rank) { m_srcs.push_back({src, rank, inb}); }
            });
        }

        m_bl_done.clear();
        for (auto const& src : m_srcs)
        {
            m_bl.clear();
            m_bl.push_back(src.bx);
            // Remove the cells that are sources of lower rank in some box,
            // and those that have a source already.
            for (auto const& low : m_srcs) {
                if (low.rank < src.rank && low.bx.intersects(src.bx)) { remove(low.bx); }
            }
            for (auto const& done : m_bl_done) {
                if (done.intersects(src.bx)) { remove(done); }
            }
            m_bl_done.join(m_bl);
            for (auto const& b : m_bl) {
                m_tags.push_back({src.inb, b});
            }
        }
    }
}

// Build the FillBoundary or FillBoundaryAndSync metadata with ghost cell
// sources, see FabArrayBase::setFaceGhostSource().
void define_fb_ghost_src (FabArrayBase::FB& fb, FabArrayBase const& fa)
{
    const int                  MyProc = ParallelDescriptor::MyProc();
    const BoxArray&            ba     = fa.boxArray();
    const DistributionMapping& dm     = fa.DistributionMap();
    const Vector<int>&         imap   = fa.IndexArray();
    const int nlocal = static_cast<int>(imap.size());

    const IntVect& nghost = fb.m_ngrow;
    // Width of the ghost cells that are sources
    IntVect const ng_src{AMREX_D_DECL(fb.m_face_ghost_src[0] ? nghost[0] : 0,
                                      fb.m_face_ghost_src[1] ? nghost[1] : 0,
                                      fb.m_face_ghost_src[2] ? nghost[2] : 0)};
    const bool override_sync = fb.m_override_sync;

    // A ghost cell source can be nghost away from the box it belongs to.
    const std::vector<IntVect>& pshifts = fb.m_period.shiftIntVect
        (nghost+ng_src+ba.ixType().toIntVect());

    GhostSrcFinder finder(ba, nghost, ng_src, pshifts);

    // With override_sync, no cell is in more than one tag.
    bool check_local = false, check_remote = false;
    if (!override_sync) {
#if defined(AMREX_USE_GPU)
        check_local = true;
        check_remote = true;
#elif defined(AMREX_USE_OMP)
        if (omp_get_max_threads() > 1) {
            check_local = true;
            check_remote = true;
        }
#endif
        if (ParallelDescriptor::TeamSize() > 1) {
            check_local = true;
        }
    }

    fb.m_threadsafe_loc = true;
    fb.m_threadsafe_rcv = true;

    BoxList bl(ba.ixType());
    BoxList bl_tmp(ba.ixType());
    BoxList bl_local(ba.ixType());
    BoxList bl_remote(ba.ixType());

    // Make the tags of box krcv, which is a box of this process if is_local
    // is true, and a box that this process sends to otherwise.
    auto tag_box = [&] (int krcv, bool is_local)
    {
        const Box& vbx = ba[krcv];
        const Box& gbx = amrex::grow(vbx, nghost);
        const int dst_owner = dm[krcv];

        finder.define(krcv);
        auto const& nbrs = finder.m_nbrs;
        const int nnbrs = static_cast<int>(nbrs.size());

        bl_local.clear();
        bl_remote.clear();

        for (int inb = 0; inb < nnbrs; ++inb)
        {
            const int ksnd = nbrs[inb].k;
            const IntVect& shift = nbrs[inb].shift;
            const int src_owner = dm[ksnd];

            const bool is_local_copy = is_local && ParallelDescriptor::sameTeam(src_owner);
            const bool is_recv = is_local && !is_local_copy && (MyProc == dst_owner);
            const bool is_send = !is_local && (MyProc == src_owner);
            if (!is_local_copy && !is_recv && !is_send) { continue; }

            // The ghost cells that are valid in the neighbor.
            bl.clear();
            const Box& dst_bx = nbrs[inb].bx & gbx;
            if (dst_bx.ok() && (ksnd != krcv || shift != 0)) {
                if (!override_sync) {
                    bl = amrex::boxDiff(dst_bx, vbx);
                } else {
                    // The same rule as in FB::tag_one_box.
                    if (ksnd < krcv || (ksnd == krcv && shift < IntVect::TheZeroVector())) {
                        bl.push_back(dst_bx); // valid cells are allowed to override valid cells
                    } else {
                        bl = amrex::boxDiff(dst_bx, vbx); // exclude valid cells
                    }
                    for (auto const& o_nb : nbrs) {
                        const Box& o_dst_bx = o_nb.bx & gbx;
                        if ((o_nb.k < ksnd || (o_nb.k == ksnd && o_nb.shift < shift))
                            && (o_nb.k != krcv || o_nb.shift != 0)
                            && o_dst_bx.intersects(dst_bx))
                        {
                            bl_tmp.clear();
                            for (auto const& b : bl) {
                                bl_tmp.join(amrex::boxDiff(b, o_dst_bx));
                            }
                            std::swap(bl, bl_tmp);
                        }
                    }
                }
            }

            // The ghost cells that are sources in the neighbor.
            bool has_ghost_src = false;
            for (auto const& tag : finder.m_tags) {
                if (tag.inb == inb) {
                    bl.push_back(tag.dbx);
                    has_ghost_src = true;
                }
            }
            if (has_ghost_src) { bl.simplify(); }

            for (auto const& b : bl)
            {
                if (is_local_copy) {
                    const BoxList tilelist(b, FabArrayBase::comm_tile_size);
                    for (auto const& tbx : tilelist) {
                        fb.m_LocTags->emplace_back(tbx, tbx+shift, krcv, ksnd);
                    }
                    if (check_local) { bl_local.push_back(b); }
                } else if (is_recv) {
                    (*fb.m_RcvTags)[src_owner].emplace_back(b, b+shift, krcv, ksnd);
                    if (check_remote) { bl_remote.push_back(b); }
                } else {
                    (*fb.m_SndTags)[dst_owner].emplace_back(b, b+shift, krcv, ksnd);
                }
            }
        }

        if (check_local && (bl_local.size() > 1)
            && ! BoxArray(bl_local).isDisjoint())
        {
            fb.m_threadsafe_loc = false;
            check_local = false; // No need to check anymore
        }

        if (check_remote && (bl_remote.size() > 1)
            && ! BoxArray(bl_remote).isDisjoint())
        {
            fb.m_threadsafe_rcv = false;
            check_remote = false; // No need to check anymore
        }
    };

    for (int i = 0; i < nlocal; ++i) {
        tag_box(imap[i], true);
    }

    if (ParallelDescriptor::NProcs() > 1)
    {
        // The boxes of other processes that the boxes here may send to. A
        // box can send without its valid box reaching their ghost cells.
        std::set<int> receivers;
        std::vector< std::pair<int,Box> > isects;
        for (int i = 0; i < nlocal; ++i) {
            const Box& bxsnd = amrex::grow(ba[imap[i]], ng_src);
            for (auto const& pit : pshifts) {
                ba.intersections(bxsnd+pit, isects, false, nghost);
                for (auto const& is : isects) {
                    if (!ParallelDescriptor::sameTeam(dm[is.first])) {
                        receivers.insert(is.first);
                    }
                }
            }
        }
        for (int krcv : receivers) {
            tag_box(krcv, false);
        }

        // We need to fix the order so that the send and recv processes match.
        for (auto* tags : {fb.m_SndTags.get(), fb.m_RcvTags.get()}) {
            for (auto& kv : *tags) {
                std::sort(kv.second.begin(), kv.second.end());
            }
        }
    }
}

}

FabArrayBase::FB::FB (const FabArrayBase& fa, const IntVect& nghost,
                      bool cross, const Periodicity& period,
                      bool enforce_periodicity_only, bool override_sync,
                      bool multi_ghost, IntVect const& sumboundary_src_nghost,
                      Array<bool,AMREX_SPACEDIM> const& face_ghost_src)
    : m_id(comm_meta_data_id++),
      m_typ(fa.boxArray().ixType()), m_crse_ratio(fa.boxArray().crseRatio()),
      m_ngrow(nghost), m_sb_snghost(sumboundary_src_nghost),
      m_cross(cross), m_epo(enforce_periodicity_only),
      m_override_sync(override_sync),  m_period(period),
      m_multi_ghost(multi_ghost), m_face_ghost_src(face_ghost_src)
{
    BL_PROFILE("FabArrayBase::FB::FB()");

    m_LocTags = std::make_unique<CopyComTag::CopyComTagsContainer>();
    m_SndTags = std::make_unique<CopyComTag::MapOfCopyComTagContainers>();
    m_RcvTags = std::make_unique<CopyComTag::MapOfCopyComTagContainers>();

    if (!fa.IndexArray().empty()) {
        const Array<bool,AMREX_SPACEDIM> no_face_ghost_src{};
        if (m_face_ghost_src != no_face_ghost_src) {
            BL_ASSERT(!m_cross && !m_epo && !m_multi_ghost && !m_sb_snghost.allGE(0));
            define_fb_ghost_src(*this, fa);
        } else if (enforce_periodicity_only) {
            BL_ASSERT(m_cross==false);
            define_epo(fa);
        } else if (override_sync) {
            BL_ASSERT(m_cross==false);
            define_os(fa);
        } else if (sumboundary_src_nghost.allGE(0)) {
            define_sb(fa);
        } else {
            define_fb(fa);
        }
    }
}

void
FabArrayBase::define_fb_metadata (CommMetaData& cmd, const IntVect& nghost,
                                  bool cross, const Periodicity& period,
                                  bool multi_ghost) const
{
    const int                  MyProc   = ParallelDescriptor::MyProc();
    const BoxArray&            ba       = this->boxArray();
    const DistributionMapping& dm       = this->DistributionMap();
    const Vector<int>&         imap     = this->IndexArray();

    // For local copy, all workers in the same team will have the identical copy of tags
    // so that they can share work.  But for remote communication, they are all different.

    const int nlocal = static_cast<int>(imap.size());
    std::vector< std::pair<int,Box> > isects;

    const std::vector<IntVect>& pshifts = period.shiftIntVect(nghost);

    // A cross stencil needs only the parts of bx in the face ghost regions
    // of the valid box vbx.
    auto for_each_face_part = [&nghost] (Box const& bx, Box const& vbx, auto const& f)
    {
        for (int dir = 0; dir < AMREX_SPACEDIM; dir++)
        {
            Box lo = vbx;
            lo.setSmall(dir, vbx.smallEnd(dir) - nghost[dir]);
            lo.setBig  (dir, vbx.smallEnd(dir) - 1);
            lo &= bx;
            if (lo.ok()) { f(lo); }

            Box hi = vbx;
            hi.setSmall(dir, vbx.bigEnd(dir) + 1);
            hi.setBig  (dir, vbx.bigEnd(dir) + nghost[dir]);
            hi &= bx;
            if (hi.ok()) { f(hi); }
        }
    };

    auto& send_tags = *cmd.m_SndTags;

    for (int i = 0; i < nlocal; ++i)
    {
        const int ksnd = imap[i];
        const Box& vbx = ba[ksnd];
        const Box& vbx_ng1  = amrex::grow(vbx,1);

        for (auto const& pit : pshifts)
        {
            ba.intersections(vbx+pit, isects, false, nghost);

            for (auto const& is : isects)
            {
                const int krcv      = is.first;
                const Box& bx       = is.second;
                const int dst_owner = dm[krcv];

                if (ParallelDescriptor::sameTeam(dst_owner)) {
                    continue;  // local copy will be dealt with later
                } else if (MyProc == dm[ksnd]) {
                    BoxList bl = amrex::boxDiff(bx, ba[krcv]);
                    if (multi_ghost)
                    {
                        // In the case where ngrow>1, augment the send/rcv box list
                        // with boxes for overlapping ghost nodes.
                        const Box& ba_krcv   = amrex::grow(ba[krcv],1);
                        const Box& dst_bx_ng = amrex::grow(ba[krcv],nghost) & (vbx_ng1 + pit);
                        const BoxList &bltmp = ba.complementIn(dst_bx_ng,period);
                        for (auto const& btmp : bltmp)
                        {
                            bl.join(amrex::boxDiff(btmp,ba_krcv));
                        }
                        bl.simplify();
                    }
                    for (auto const& lit : bl) {
                        send_tags[dst_owner].emplace_back(lit, lit-pit, krcv, ksnd);
                    }
                }
            }
        }
    }

    auto& recv_tags = *cmd.m_RcvTags;

    bool check_local = false, check_remote = false;
#if defined(AMREX_USE_GPU)
    check_local = true;
    check_remote = true;
#elif defined(AMREX_USE_OMP)
    if (omp_get_max_threads() > 1) {
        check_local = true;
        check_remote = true;
    }
#endif

    if (ParallelDescriptor::TeamSize() > 1) {
        check_local = true;
    }

    cmd.m_threadsafe_loc = true;
    cmd.m_threadsafe_rcv = true;
    for (int i = 0; i < nlocal; ++i)
    {
        BoxList bl_local(ba.ixType());
        BoxList bl_remote(ba.ixType());

        const int   krcv = imap[i];
        const Box& vbx   = ba[krcv];
        const Box& vbx_ng1  = amrex::grow(vbx,1);
        const Box& bxrcv = amrex::grow(vbx, nghost);

        for (auto const& pit : pshifts)
        {
            ba.intersections(bxrcv+pit, isects);

            for (auto const& is : isects)
            {
                const int ksnd      = is.first;
                const Box& dst_bx   = is.second - pit;
                const int src_owner = dm[ksnd];

                BoxList bl = amrex::boxDiff(dst_bx, vbx);

                if (multi_ghost)
                {
                    // In the case where ngrow>1, augment the send/rcv box list
                    // with boxes for overlapping ghost nodes.
                    Box ba_ksnd = ba[ksnd];
                    ba_ksnd.grow(1);
                    const Box dst_bx_ng = (ba_ksnd & (bxrcv + pit)) - pit;
                    const BoxList &bltmp = ba.complementIn(dst_bx_ng,period);
                    for (auto const& btmp : bltmp)
                    {
                        bl.join(amrex::boxDiff(btmp,vbx_ng1));
                    }
                    bl.simplify();
                }
                for (auto const& blbx : bl)
                {
                    if (ParallelDescriptor::sameTeam(src_owner)) { // local copy
                        auto add_local = [&] (Box const& b)
                        {
                            const BoxList tilelist(b, FabArrayBase::comm_tile_size);
                            for (auto const& it_tile : tilelist)
                            {
                                cmd.m_LocTags->emplace_back(it_tile, it_tile+pit, krcv, ksnd);
                            }
                            if (check_local) {
                                bl_local.push_back(b);
                            }
                        };
                        if (cross) {
                            for_each_face_part(blbx, vbx, add_local);
                        } else {
                            add_local(blbx);
                        }
                    } else if (MyProc == dm[krcv]) {
                        recv_tags[src_owner].emplace_back(blbx, blbx+pit, krcv, ksnd);
                        if (check_remote) {
                            bl_remote.push_back(blbx);
                        }
                    }
                }
            }
        }

        if (cmd.m_threadsafe_loc) {
            if ((bl_local.size() > 1)
                && ! BoxArray(std::move(bl_local)).isDisjoint())
            {
                cmd.m_threadsafe_loc = false;
                check_local = false; // No need to check anymore
            }
        }

        if (cmd.m_threadsafe_rcv) {
            if ((bl_remote.size() > 1)
                && ! BoxArray(std::move(bl_remote)).isDisjoint())
            {
                cmd.m_threadsafe_rcv = false;
                check_remote = false; // No need to check anymore
            }
        }
    }

    for (int ipass = 0; ipass < 2; ++ipass) // pass 0: send; pass 1: recv
    {
        CopyComTag::MapOfCopyComTagContainers & Tags = (ipass == 0) ? *cmd.m_SndTags : *cmd.m_RcvTags;

        for (auto& kv : Tags)
        {
            std::vector<CopyComTag>& cctv = kv.second;

            // We need to fix the order so that the send and recv processes match.
            std::sort(cctv.begin(), cctv.end());

            if (cross)
            {
                std::vector<CopyComTag> cctv_tags_cross;
                cctv_tags_cross.reserve(cctv.size());

                for (auto const& tag : cctv)
                {
                    const IntVect& d2s = tag.sbox.smallEnd() - tag.dbox.smallEnd();
                    for_each_face_part(tag.dbox, ba[tag.dstIndex], [&] (Box const& b)
                    {
                        cctv_tags_cross.emplace_back(b, b+d2s, tag.dstIndex, tag.srcIndex);
                    });
                }

                cctv.swap(cctv_tags_cross);
            }
        }

        if (cross) {
            // Ranks sharing only edges or corners have nothing left to exchange.
            std::erase_if(Tags, [] (auto const& kv) { return kv.second.empty(); });
        }
    }
}

void
FabArrayBase::FB::define_fb (const FabArrayBase& fa)
{
    AMREX_ASSERT(m_multi_ghost ? fa.nGrowVect().allGE(2) : true); // must have >= 2 ghost nodes
    fa.define_fb_metadata(*this, m_ngrow, m_cross, m_period, m_multi_ghost);
}

void
FabArrayBase::FB::define_epo (const FabArrayBase& fa)
{
    const int                  MyProc   = ParallelDescriptor::MyProc();
    const BoxArray&            ba       = fa.boxArray();
    const DistributionMapping& dm       = fa.DistributionMap();
    const Vector<int>&         imap     = fa.IndexArray();

    // For local copy, all workers in the same team will have the identical copy of tags
    // so that they can share work.  But for remote communication, they are all different.

    const int nlocal = static_cast<int>(imap.size());
    const IntVect& ng = m_ngrow;
    const IndexType& typ = ba.ixType();
    std::vector< std::pair<int,Box> > isects;

    const std::vector<IntVect>& pshifts = m_period.shiftIntVect(ng);

    auto& send_tags = *m_SndTags;

    Box pdomain = m_period.Domain();
    pdomain.convert(typ);

    for (int i = 0; i < nlocal; ++i)
    {
        const int ksnd = imap[i];
        Box bxsnd = amrex::grow(ba[ksnd],ng);
        bxsnd &= pdomain; // source must be inside the periodic domain.

        if (!bxsnd.ok()) { continue; }

        for (auto const& pit : pshifts)
        {
            if (pit != IntVect::TheZeroVector())
            {
                ba.intersections(bxsnd+pit, isects, false, ng);

                for (auto const& is : isects)
                {
                    const int krcv      = is.first;
                    const Box& bx       = is.second;
                    const int dst_owner = dm[krcv];

                    if (ParallelDescriptor::sameTeam(dst_owner)) {
                        continue;  // local copy will be dealt with later
                    } else if (MyProc == dm[ksnd]) {
                        const BoxList& bl = amrex::boxDiff(bx, pdomain);
                        for (auto const& lit : bl) {
                            send_tags[dst_owner].emplace_back(lit, lit-pit, krcv, ksnd);
                        }
                    }
                }
            }
        }
    }

    auto& recv_tags = *m_RcvTags;

    bool check_local = false, check_remote = false;
#if defined(AMREX_USE_GPU)
    check_local = true;
    check_remote = true;
#elif defined(AMREX_USE_OMP)
    if (omp_get_max_threads() > 1) {
        check_local = true;
        check_remote = true;
    }
#endif

    if (ParallelDescriptor::TeamSize() > 1) {
        check_local = true;
    }

    m_threadsafe_loc = true;
    m_threadsafe_rcv = true;
    for (int i = 0; i < nlocal; ++i)
    {
        BoxList bl_local(typ);
        BoxList bl_remote(typ);

        const int   krcv = imap[i];
        const Box& vbx   = ba[krcv];
        const Box& bxrcv = amrex::grow(vbx, ng);

        if (pdomain.contains(bxrcv)) { continue; }

        for (auto const& pit : pshifts)
        {
            if (pit != IntVect::TheZeroVector())
            {
                ba.intersections(bxrcv+pit, isects, false, ng);

                for (auto const& is : isects)
                {
                    const int ksnd      = is.first;
                    const Box& dst_bx   = is.second - pit;
                    const int src_owner = dm[ksnd];

                    const BoxList& bl = amrex::boxDiff(dst_bx, pdomain);

                    for (auto const& lit : bl)
                    {
                        Box sbx = lit + pit;
                        sbx &= pdomain; // source must be inside the periodic domain.

                        if (sbx.ok()) {
                            Box dbx = sbx - pit;
                            if (ParallelDescriptor::sameTeam(src_owner)) { // local copy
                                const BoxList tilelist(dbx, FabArrayBase::comm_tile_size);
                                for (auto const& it_tile : tilelist)
                                {
                                    m_LocTags->emplace_back(it_tile, it_tile+pit, krcv, ksnd);
                                }
                                if (check_local) {
                                    bl_local.push_back(dbx);
                                }
                            } else if (MyProc == dm[krcv]) {
                                recv_tags[src_owner].emplace_back(dbx, sbx, krcv, ksnd);
                                if (check_remote) {
                                    bl_remote.push_back(dbx);
                                }
                            }
                        }
                    }
                }
            }
        }

        if (m_threadsafe_loc) {
            if ((bl_local.size() > 1) &&
                ! BoxArray(std::move(bl_local)).isDisjoint())
            {
                m_threadsafe_loc = false;
                check_local = false; // No need to check anymore
            }
        }

        if (m_threadsafe_rcv) {
            if ((bl_remote.size() > 1) &&
                ! BoxArray(std::move(bl_remote)).isDisjoint())
            {
                m_threadsafe_rcv = false;
                check_remote = false; // No need to check anymore
            }
        }
    }

    for (int ipass = 0; ipass < 2; ++ipass) // pass 0: send; pass 1: recv
    {
        CopyComTag::MapOfCopyComTagContainers & Tags = (ipass == 0) ? *m_SndTags : *m_RcvTags;
        for (auto& kv : Tags)
        {
            std::vector<CopyComTag>& cctv = kv.second;
            // We need to fix the order so that the send and recv processes match.
            std::sort(cctv.begin(), cctv.end());
        }
    }
}

void FabArrayBase::FB::tag_one_box (int krcv, BoxArray const& ba, DistributionMapping const& dm,
                                    bool build_recv_tag)
{
    Box const& vbx = ba[krcv];
    Box const& gbx = amrex::grow(vbx, m_ngrow);
    IndexType const ixtype = vbx.ixType();

    std::vector<std::pair<int,Box> > isects2;
    std::vector<std::tuple<int,Box,IntVect> > isects3;
    auto const& pshifts = m_period.shiftIntVect(m_ngrow);
    for (auto const& shft: pshifts) {
        ba.intersections(gbx+shft, isects2);
        for (auto const& is2 : isects2) {
            if (is2.first != krcv || shft != 0) {
                isects3.emplace_back(is2.first, is2.second-shft, shft);
            }
        }
    }

    int const dst_owner = dm[krcv];
    bool const is_receiver = dst_owner == ParallelDescriptor::MyProc();

    BoxList bl(ixtype);
    BoxList tmpbl(ixtype);
    for (auto const& is3 : isects3) {
        auto const  ksnd   = std::get<int>(is3);
        auto const& dst_bx = std::get<Box>(is3);
        auto const& shft   = std::get<IntVect>(is3); // src = dst + shft
        int const src_owner = dm[ksnd];
        bool is_sender = src_owner == ParallelDescriptor::MyProc();

        if ((build_recv_tag && (ParallelDescriptor::sameTeam(src_owner) || is_receiver))
            || (is_sender && !ParallelDescriptor::sameTeam(dst_owner)))
        {
            bl.clear();
            tmpbl.clear();

            if (ksnd < krcv || (ksnd == krcv && shft < IntVect::TheZeroVector())) {
                bl.push_back(dst_bx); // valid cells are allowed to override valid cells
            } else {
                bl = boxDiff(dst_bx, vbx); // exclude valid cells
            }

            for (auto const& o_is3 : isects3) {
                auto const  o_ksnd   = std::get<int>(o_is3);
                auto const& o_shft   = std::get<IntVect>(o_is3);
                auto const& o_dst_bx = std::get<Box>(o_is3);
                if ((o_ksnd < ksnd || (o_ksnd == ksnd && o_shft < shft))
                    && o_dst_bx.intersects(dst_bx))
                {
                    for (auto const& b : bl) {
                        tmpbl.join(boxDiff(b, o_dst_bx));
                    }
                    std::swap(bl, tmpbl);
                    tmpbl.clear();
                }
            }

            if (build_recv_tag) {
                if (ParallelDescriptor::sameTeam(src_owner)) { // local copy
                    for (auto const& b : bl) {
                        const BoxList tilelist(b, FabArrayBase::comm_tile_size);
                        for (auto const& tbx : tilelist) {
                            m_LocTags->emplace_back(tbx, tbx+shft, krcv, ksnd);
                        }
                    }
                } else if (is_receiver) {
                    for (auto const& b : bl) {
                        (*m_RcvTags)[src_owner].emplace_back(b, b+shft, krcv, ksnd);
                    }
                }
            } else if (is_sender && !ParallelDescriptor::sameTeam(dst_owner))  {
                for (auto const& b : bl) {
                    (*m_SndTags)[dst_owner].emplace_back(b, b+shft, krcv, ksnd);
                }
            }
        }
    }


}

void
FabArrayBase::FB::define_os (const FabArrayBase& fa)
{
    m_threadsafe_loc = true;
    m_threadsafe_rcv = true;

    const BoxArray&            ba       = fa.boxArray();
    const DistributionMapping& dm       = fa.DistributionMap();
    const Vector<int>&         imap     = fa.IndexArray();
    const int nlocal = static_cast<int>(imap.size());

    for (int i = 0; i < nlocal; ++i)
    {
        tag_one_box(imap[i], ba, dm, true);
    }

#ifdef AMREX_USE_MPI
    if (ParallelDescriptor::NProcs() > 1) {
        const std::vector<IntVect>& pshifts = m_period.shiftIntVect(m_ngrow);
        std::vector< std::pair<int,Box> > isects;

        std::set<int> my_receiver;
        for (int i = 0; i < nlocal; ++i) {
            int const ksnd = imap[i];
            Box const& vbx = ba[ksnd];
            for (auto const& shft : pshifts) {
                ba.intersections(vbx+shft, isects, false, m_ngrow);
                for (auto const& is : isects) {
                    if (is.first != ksnd || shft != 0) {
                        my_receiver.insert(is.first);
                    }
                }
            }
        }

        // Unlike normal FillBoundary, we have to build the send tags
        // differently.  This is because (b1 \ b2) \ b3 might produce
        // different BoxList than (b1 \ b3) \ b2, not just in the order of
        // Boxes in BoxList that can be fixed by sorting.  To make sure the
        // send tags on the sender process matches the recv tags on the
        // receiver process, we make the sender to use the same procedure to
        // build tags as the receiver.

        for (auto const& krcv : my_receiver) {
            tag_one_box(krcv, ba, dm, false);
        }
    }
#endif

    // No need to sort send and recv tags because they are already sorted
    // due to the way they are built.
}

void
FabArrayBase::FB::define_sb (const FabArrayBase& fa)
{
    const int                  MyProc   = ParallelDescriptor::MyProc();
    const BoxArray&            ba       = fa.boxArray();
    const DistributionMapping& dm       = fa.DistributionMap();
    const Vector<int>&         imap     = fa.IndexArray();

    const int nlocal = static_cast<int>(imap.size());
    const IntVect& ngdst = m_ngrow;
    const IntVect& ngsrc = m_sb_snghost;

    std::vector<std::pair<int,Box>> isects;
    // Reach of the intersections below: src grow + dst grow, plus one in each
    // nodal direction, because a nodal box is one longer than the periodic length.
    const std::vector<IntVect>& pshifts
        = m_period.shiftIntVect(ngdst + ngsrc + ba.ixType().toIntVect());

    // In almost all cases of SumBoundary, the operation is not thread
    // safe. So we will assume it's always thread unsafe, which is the
    // default of CommMetaData. Thus, we will not modify the thread safety
    // flags in this function.
    //
    // Also it's not safe to use MPI shared memory (i.e., team).

    auto& send_tags = *m_SndTags;

    for (int i = 0; i < nlocal; ++i) {
        int const ksnd = imap[i];
        if (MyProc != dm[ksnd]) { continue; }
        Box const& bxsnd = amrex::grow(ba[ksnd], ngsrc);
        for (auto const& pit : pshifts) {
            ba.intersections(bxsnd+pit, isects, false, ngdst);
            for (auto const& is : isects) {
                int const krcv = is.first;
                if (ksnd != krcv || pit != 0) {
                    Box const& bxrcv    = is.second;
                    int const dst_owner = dm[krcv];
                    if (MyProc == dst_owner) {
                        continue;  // local copy will be dealt with later
                    } else {
                        send_tags[dst_owner].emplace_back(bxrcv, bxrcv-pit, krcv, ksnd);
                    }
                }
            }
        }
    }

    auto& recv_tags = *m_RcvTags;
    auto& loca_tags = *m_LocTags;

    for (int i = 0; i < nlocal; ++i) {
        int const krcv = imap[i];
        if (MyProc != dm[krcv]) { continue; }
        Box const& bxrcv = amrex::grow(ba[krcv], ngdst);
        for (auto const& pit : pshifts) {
            ba.intersections(bxrcv+pit, isects, false, ngsrc);
            for (auto const& is : isects) {
                int const ksnd = is.first;
                if (ksnd != krcv || pit != 0) {
                    Box const& src_bx = is.second;
                    Box const& dst_bx = is.second - pit;
                    int const src_owner = dm[ksnd];
                    if (MyProc == src_owner) {
                        loca_tags.emplace_back(dst_bx, src_bx, krcv, ksnd);
                    } else {
                        recv_tags[src_owner].emplace_back(dst_bx, src_bx, krcv, ksnd);
                    }
                }
            }
        }
    }

    for (int ipass = 0; ipass < 2; ++ipass) { // pass 0: send; pass 1: recv
        auto& Tags = (ipass == 0) ? *m_SndTags : *m_RcvTags;
        for (auto& [key, cctv] : Tags) {
            amrex::ignore_unused(key);
            // We need to fix the order so that the send and recv processes match.
            std::sort(cctv.begin(), cctv.end());
        }
    }
}

void
FabArrayBase::flushFB (bool no_assertion) const
{
    amrex::ignore_unused(no_assertion);
    BL_ASSERT(no_assertion || getBDKey() == m_bdkey);
    std::pair<FBCacheIter,FBCacheIter> er_it = m_TheFBCache.equal_range(m_bdkey);
    for (auto it = er_it.first; it != er_it.second; ++it)
    {
#ifdef AMREX_MEM_PROFILING
        m_FBC_stats.bytes -= it->second->bytes();
#endif
        m_FBC_stats.recordErase(it->second->m_nuse);
        delete it->second;
    }
    m_TheFBCache.erase(er_it.first, er_it.second);
}

void
FabArrayBase::flushFBCache ()
{
    for (auto const& it : m_TheFBCache)
    {
        m_FBC_stats.recordErase(it.second->m_nuse);
        delete it.second;
    }
    m_TheFBCache.clear();
#ifdef AMREX_MEM_PROFILING
    m_FBC_stats.bytes = 0L;
#endif
}

const FabArrayBase::FB&
FabArrayBase::getFB (const IntVect& nghost, const Periodicity& period,
                     bool cross, bool enforce_periodicity_only,
                     bool override_sync, IntVect const& sumboundary_src_nghost) const
{
    BL_PROFILE("FabArrayBase::getFB()");

    BL_ASSERT(getBDKey() == m_bdkey);

    // Only FillBoundary without cross and FillBoundaryAndSync use the ghost
    // cell sources, and only in more than one dimension.
    Array<bool,AMREX_SPACEDIM> face_ghost_src{};
    if (AMREX_SPACEDIM > 1 && !cross && !enforce_periodicity_only &&
        !sumboundary_src_nghost.allGE(0))
    {
        for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
            face_ghost_src[dir] = m_face_ghost_src[dir] && (nghost[dir] > 0);
        }
    }

    std::pair<FBCacheIter,FBCacheIter> er_it = m_TheFBCache.equal_range(m_bdkey);
    for (auto it = er_it.first; it != er_it.second; ++it)
    {
        if (it->second->m_typ        == boxArray().ixType()      &&
            it->second->m_crse_ratio == boxArray().crseRatio()   &&
            it->second->m_ngrow      == nghost                   &&
            it->second->m_sb_snghost == sumboundary_src_nghost   &&
            it->second->m_cross      == cross                    &&
            it->second->m_multi_ghost== m_multi_ghost            &&
            it->second->m_face_ghost_src == face_ghost_src       &&
            it->second->m_epo        == enforce_periodicity_only &&
            it->second->m_override_sync == override_sync         &&
            it->second->m_period     == period              )
        {
            ++(it->second->m_nuse);
            m_FBC_stats.recordUse();
            return *(it->second);
        }
    }

    // Have to build a new one
    FB* new_fb = new FB(*this, nghost, cross, period, enforce_periodicity_only,
                        override_sync, m_multi_ghost, sumboundary_src_nghost,
                        face_ghost_src);

#ifdef AMREX_MEM_PROFILING
    m_FBC_stats.bytes += new_fb->bytes();
    m_FBC_stats.bytes_hwm = std::max(m_FBC_stats.bytes_hwm, m_FBC_stats.bytes);
#endif

    new_fb->m_nuse = 1;
    m_FBC_stats.recordBuild();
    m_FBC_stats.recordUse();

    m_TheFBCache.insert(er_it.second, FBCache::value_type(m_bdkey,new_fb));

    return *new_fb;
}

FabArrayBase::RB90::RB90 (const FabArrayBase& fa, const IntVect& nghost, Box const& domain)
    : m_ngrow(nghost), m_domain(domain)
{
    BL_PROFILE("FabArrayBase::RB90::RB90()");

    m_LocTags = std::make_unique<CopyComTag::CopyComTagsContainer>();
    m_SndTags = std::make_unique<CopyComTag::MapOfCopyComTagContainers>();
    m_RcvTags = std::make_unique<CopyComTag::MapOfCopyComTagContainers>();

    if (!fa.IndexArray().empty()) {
        define(fa);
    }
}

void
FabArrayBase::RB90::define (const FabArrayBase& fa)
{
#if (AMREX_SPACEDIM == 1)
    amrex::ignore_unused(fa, this);
    amrex::Abort("RB90 does not work in 1D");
#else
    const int myproc = ParallelDescriptor::MyProc();
    const BoxArray& ba = fa.boxArray();
    const DistributionMapping& dm = fa.DistributionMap();
    const Vector<int>& imap = fa.IndexArray();

    const int nlocal = static_cast<int>(imap.size());
    std::vector<std::pair<int,Box> > isects;

    Box loxbox = amrex::adjCellLo(m_domain, 0, m_ngrow[0]).growHi(1, m_ngrow[1]);
    Box loybox = amrex::adjCellLo(m_domain, 1, m_ngrow[1]).growHi(0, m_ngrow[0]);
#if (AMREX_SPACEDIM == 3)
    loxbox.grow(2, m_ngrow[2]);
    loybox.grow(2, m_ngrow[2]);
#endif
    Box loxy_corner(-m_ngrow, IntVect{AMREX_D_DECL(-1,-1,m_domain.bigEnd(2)+m_ngrow[2])});

    // The lo-x/lo-y corner is filled by a 180 degree rotation.
    Array<Box,3> const domain_dst{loxbox, loybox, loxy_corner};
    auto const src_to_dst = amrex::makeTuple(NonLocalBC::Rotate90CounterClockWise{},
                                             NonLocalBC::Rotate90ClockWise{},
                                             NonLocalBC::Rotate180Fn{0});
    auto const dst_to_src = amrex::makeTuple(NonLocalBC::Rotate90ClockWise{},
                                             NonLocalBC::Rotate90CounterClockWise{},
                                             NonLocalBC::Rotate180Fn{0});
    Array<Box,3> const domain_src{amrex::get<0>(dst_to_src)(domain_dst[0]),
                                  amrex::get<1>(dst_to_src)(domain_dst[1]),
                                  amrex::get<2>(dst_to_src)(domain_dst[2])};

    auto& send_tags = *m_SndTags;

    for (int i = 0; i < nlocal; ++i)
    {
        const int ksnd = imap[i];
        Box gbx = ba[ksnd];
        if (gbx.bigEnd(0) == m_domain.bigEnd(0)) {
            gbx.growHi(0, m_ngrow[0]);
        }
        if (gbx.bigEnd(1) == m_domain.bigEnd(1)) {
            gbx.growHi(1, m_ngrow[1]);
        }
#if (AMREX_SPACEDIM == 3)
        if (gbx.smallEnd(2) == m_domain.smallEnd(2)) {
            gbx.growLo(2, m_ngrow[2]);
        }
        if (gbx.bigEnd(2) == m_domain.bigEnd(2)) {
            gbx.growHi(2, m_ngrow[2]);
        }
#endif

        Array<Box,3> const src_boxes{gbx & domain_src[0], gbx & domain_src[1],
                                     gbx & domain_src[2]};
        Array<Box,3> const dst_boxes{amrex::get<0>(src_to_dst)(src_boxes[0]),
                                     amrex::get<1>(src_to_dst)(src_boxes[1]),
                                     amrex::get<2>(src_to_dst)(src_boxes[2])};

        for (int n = 0; n < 3; ++n) {
            if (src_boxes[n].ok()) {
                ba.intersections(dst_boxes[n], isects, false, m_ngrow);
                for (auto const& is : isects) {
                    const int  krcv  = is.first;
                    const Box& bxrcv = is.second;
                    const int dst_owner = dm[krcv];
                    if (dst_owner != myproc) // local copy will be dealt with later
                    {
                        Box bxsnd = (n==0) ? amrex::get<0>(dst_to_src)(bxrcv)
                                  : (n==1) ? amrex::get<1>(dst_to_src)(bxrcv)
                                           : amrex::get<2>(dst_to_src)(bxrcv);
                        send_tags[dst_owner].emplace_back(bxrcv, bxsnd, krcv, ksnd);
                    }
                }
            }
        }
    }

    auto& recv_tags = *m_RcvTags;

    for (int i = 0; i < nlocal; ++i)
    {
        const int krcv = imap[i];
        Box const& gbx = amrex::grow(ba[krcv],m_ngrow);

        Array<Box,3> const dst_boxes{gbx & domain_dst[0], gbx & domain_dst[1],
                                     gbx & domain_dst[2]};
        Array<Box,3> const src_boxes{amrex::get<0>(dst_to_src)(dst_boxes[0]),
                                     amrex::get<1>(dst_to_src)(dst_boxes[1]),
                                     amrex::get<2>(dst_to_src)(dst_boxes[2])};

        for (int n = 0; n < 3; ++n) {
            if (dst_boxes[n].ok()) {
                ba.intersections(src_boxes[n], isects);
                for (auto const& is : isects) {
                    const int ksnd = is.first;
                    Box      bxsnd = is.second;
                    // the ghost cells at lo-z and hi-z boundaries are also the
                    // source, and at hi-x (hi-y) for the lo-x (lo-y) region
                    if (n < 2 && bxsnd.bigEnd(n) == m_domain.bigEnd(n)) {
                        bxsnd.growHi(n,m_ngrow[n]);
                    }
#if (AMREX_SPACEDIM == 3)
                    if (bxsnd.smallEnd(2) == m_domain.smallEnd(2)) {
                        bxsnd.growLo(2,m_ngrow[2]);
                    }
                    if (bxsnd.bigEnd(2) == m_domain.bigEnd(2)) {
                        bxsnd.growHi(2,m_ngrow[2]);
                    }
#endif
                    bxsnd &= src_boxes[n];
                    Box bxrcv = (n==0) ? amrex::get<0>(src_to_dst)(bxsnd)
                              : (n==1) ? amrex::get<1>(src_to_dst)(bxsnd)
                                       : amrex::get<2>(src_to_dst)(bxsnd);
                    const int src_owner = dm[ksnd];
                    FabArrayBase::CopyComTag cct(bxrcv, bxsnd, krcv, ksnd);
                    if (src_owner == myproc) {
                        m_LocTags->push_back(cct);
                    } else {
                        recv_tags[src_owner].push_back(cct);
                    }
                }
            }
        }
    }

    for (int ipass = 0; ipass < 2; ++ipass) // pass 0: send; pass 1: recv
    {
        auto& Tags = (ipass == 0) ? *m_SndTags : *m_RcvTags;
        for (auto& kv : Tags)
        {
            auto& cctv = kv.second;
            // We need to fix the order so that the send and recv processes match.
            std::sort(cctv.begin(), cctv.end());
        }
    }
#endif
}

void
FabArrayBase::flushRB90 (bool no_assertion) const
{
    amrex::ignore_unused(no_assertion);
    AMREX_ASSERT(no_assertion || getBDKey() == m_bdkey);
    auto er_it = m_TheRB90Cache.equal_range(m_bdkey);
    for (auto it = er_it.first; it != er_it.second; ++it) {
        delete it->second;
    }
    m_TheRB90Cache.erase(er_it.first, er_it.second);
}

void
FabArrayBase::flushRB90Cache ()
{
    for (auto const& it : m_TheRB90Cache) {
        delete it.second;
    }
    m_TheRB90Cache.clear();
}

const FabArrayBase::RB90&
FabArrayBase::getRB90 (const IntVect& nghost, const Box& domain) const
{
    BL_PROFILE("FabArrayBase::getRB90()");

    AMREX_ASSERT(getBDKey() == m_bdkey);
    auto er_it = m_TheRB90Cache.equal_range(m_bdkey);
    for (auto it = er_it.first; it != er_it.second; ++it)
    {
        if (it->second->m_ngrow  == nghost &&
            it->second->m_domain == domain)
        {
            return *(it->second);
        }
    }

    RB90* new_rb90 = new RB90(*this, nghost, domain);
    m_TheRB90Cache.insert(er_it.second, RB90Cache::value_type(m_bdkey,new_rb90));

    return *new_rb90;
}

FabArrayBase::RB180::RB180 (const FabArrayBase& fa, const IntVect& nghost, Box const& domain)
    : m_ngrow(nghost), m_domain(domain)
{
    BL_PROFILE("FabArrayBase::RB180::RB180()");

    m_LocTags = std::make_unique<CopyComTag::CopyComTagsContainer>();
    m_SndTags = std::make_unique<CopyComTag::MapOfCopyComTagContainers>();
    m_RcvTags = std::make_unique<CopyComTag::MapOfCopyComTagContainers>();

    if (!fa.IndexArray().empty()) {
        define(fa);
    }
}

void
FabArrayBase::RB180::define (const FabArrayBase& fa)
{
#if (AMREX_SPACEDIM == 1)
    amrex::ignore_unused(fa, this);
    amrex::Abort("RB180 does not work in 1D");
#else
    const int myproc = ParallelDescriptor::MyProc();
    const BoxArray& ba = fa.boxArray();
    const DistributionMapping& dm = fa.DistributionMap();
    const Vector<int>& imap = fa.IndexArray();

    const int nlocal = static_cast<int>(imap.size());
    std::vector<std::pair<int,Box> > isects;

    Box domain_dst = amrex::adjCellLo(m_domain, 0, m_ngrow[0]).grow(1, m_ngrow[1]);
#if (AMREX_SPACEDIM == 3)
    domain_dst.grow(2, m_ngrow[2]);
#endif

    auto const convert = NonLocalBC::Rotate180Fn{m_domain.length(1)};

    Box const& domain_src = convert(domain_dst);

    auto& send_tags = *m_SndTags;

    for (int i = 0; i < nlocal; ++i)
    {
        const int ksnd = imap[i];
        Box gbx = ba[ksnd];
        for (int idim = 1; idim < AMREX_SPACEDIM; ++idim) {
            if (gbx.smallEnd(idim) == m_domain.smallEnd(idim)) {
                gbx.growLo(idim, m_ngrow[idim]);
            }
            if (gbx.bigEnd(idim) == m_domain.bigEnd(idim)) {
                gbx.growHi(idim, m_ngrow[idim]);
            }
        }

        Box const& src_box = gbx & domain_src;
        Box const& dst_box = convert(src_box);

        if (src_box.ok()) {
            ba.intersections(dst_box, isects, false, m_ngrow);
            for (auto const& is : isects) {
                const int   krcv = is.first;
                const Box& bxrcv = is.second;
                const int dst_owner = dm[krcv];
                if (dst_owner != myproc) // local copy will be dealt with later
                {
                    Box const& bxsnd = convert(bxrcv);
                    send_tags[dst_owner].emplace_back(bxrcv, bxsnd, krcv, ksnd);
                }
            }
        }
    }

    auto& recv_tags = *m_RcvTags;

    for (int i = 0; i < nlocal; ++i)
    {
        const int krcv = imap[i];
        Box const& gbx = amrex::grow(ba[krcv],m_ngrow);

        Box const& dst_box = gbx & domain_dst;
        Box const& src_box = convert(dst_box);

        if (dst_box.ok()) {
            ba.intersections(src_box, isects);
            for (auto const& is : isects) {
                const int ksnd = is.first;
                Box      bxsnd = is.second;
                // the ghost cells at lo-y, hi-y, lo-z, and hi-z
                // boundaries are also the source
                for (int idim = 1; idim < AMREX_SPACEDIM; ++idim) {
                    if (bxsnd.smallEnd(idim) == m_domain.smallEnd(idim)) {
                        bxsnd.growLo(idim, m_ngrow[idim]);
                    }
                    if (bxsnd.bigEnd(idim) == m_domain.bigEnd(idim)) {
                        bxsnd.growHi(idim, m_ngrow[idim]);
                    }
                }
                bxsnd &= src_box;
                Box const& bxrcv = convert(bxsnd);
                const int src_owner = dm[ksnd];
                FabArrayBase::CopyComTag cct(bxrcv, bxsnd, krcv, ksnd);
                if (src_owner == myproc) {
                    m_LocTags->push_back(cct);
                } else {
                    recv_tags[src_owner].push_back(cct);
                }
            }
        }
    }

    for (int ipass = 0; ipass < 2; ++ipass) // pass 0: send; pass 1: recv
    {
        auto& Tags = (ipass == 0) ? *m_SndTags : *m_RcvTags;
        for (auto& kv : Tags)
        {
            auto& cctv = kv.second;
            // We need to fix the order so that the send and recv processes match.
            std::sort(cctv.begin(), cctv.end());
        }
    }
#endif
}

void
FabArrayBase::flushRB180 (bool no_assertion) const
{
    amrex::ignore_unused(no_assertion);
    AMREX_ASSERT(no_assertion || getBDKey() == m_bdkey);
    auto er_it = m_TheRB180Cache.equal_range(m_bdkey);
    for (auto it = er_it.first; it != er_it.second; ++it) {
        delete it->second;
    }
    m_TheRB180Cache.erase(er_it.first, er_it.second);
}

void
FabArrayBase::flushRB180Cache ()
{
    for (auto const& it : m_TheRB180Cache) {
        delete it.second;
    }
    m_TheRB180Cache.clear();
}

const FabArrayBase::RB180&
FabArrayBase::getRB180 (const IntVect& nghost, const Box& domain) const
{
    BL_PROFILE("FabArrayBase::getRB180()");

    AMREX_ASSERT(getBDKey() == m_bdkey);
    auto er_it = m_TheRB180Cache.equal_range(m_bdkey);
    for (auto it = er_it.first; it != er_it.second; ++it)
    {
        if (it->second->m_ngrow  == nghost &&
            it->second->m_domain == domain)
        {
            return *(it->second);
        }
    }

    auto *new_rb180 = new RB180(*this, nghost, domain);
    m_TheRB180Cache.insert(er_it.second, RB180Cache::value_type(m_bdkey,new_rb180));

    return *new_rb180;
}

FabArrayBase::PolarB::PolarB (const FabArrayBase& fa, const IntVect& nghost, Box const& domain)
    : m_ngrow(nghost), m_domain(domain)
{
    BL_PROFILE("FabArrayBase::PolarB::PolarB()");

    m_LocTags = std::make_unique<CopyComTag::CopyComTagsContainer>();
    m_SndTags = std::make_unique<CopyComTag::MapOfCopyComTagContainers>();
    m_RcvTags = std::make_unique<CopyComTag::MapOfCopyComTagContainers>();

    if (!fa.IndexArray().empty()) {
        define(fa);
    }
}

void
FabArrayBase::PolarB::define (const FabArrayBase& fa)
{
#if (AMREX_SPACEDIM == 1)
    amrex::ignore_unused(fa, this);
    amrex::Abort("PolarB does not work in 1D");
#else
    const int myproc = ParallelDescriptor::MyProc();
    const BoxArray& ba = fa.boxArray();
    const DistributionMapping& dm = fa.DistributionMap();
    const Vector<int>& imap = fa.IndexArray();

    const int nlocal = static_cast<int>(imap.size());
    std::vector<std::pair<int,Box> > isects;

    const int ymid = m_domain.length(1) / 2;
    Box lox_box = amrex::adjCellLo(m_domain, 0, m_ngrow[0]);
    Box hix_box = amrex::adjCellHi(m_domain, 0, m_ngrow[0]);
#if (AMREX_SPACEDIM == 3)
    lox_box.grow(2, m_ngrow[2]);
    hix_box.grow(2, m_ngrow[2]);
#endif
    Box loxy_corner(IntVect{AMREX_D_DECL(-m_ngrow[0],-m_ngrow[1],-m_ngrow[2])},
                    IntVect{AMREX_D_DECL(-1,-1,m_domain.bigEnd(2)+m_ngrow[2])});
    Array<Box,8> const domain_dst{Box(lox_box).setBig  (1,ymid-1),
                                  Box(lox_box).setSmall(1,ymid  ),
                                  Box(hix_box).setBig  (1,ymid-1),
                                  Box(hix_box).setSmall(1,ymid  ),
                                  loxy_corner,
                                  amrex::shift(loxy_corner,1,m_domain.length(1)+m_ngrow[1]),
                                  amrex::shift(loxy_corner,0,m_domain.length(0)+m_ngrow[0]),
                                  amrex::shift(loxy_corner,
                                               IntVect{AMREX_D_DECL(m_domain.length(0)+m_ngrow[0],
                                                                    m_domain.length(1)+m_ngrow[1],
                                                                    0)})};

    auto const convert = NonLocalBC::PolarFn{.Lx = m_domain.length(0), .Ly = m_domain.length(1)};
    auto const convert_corner = NonLocalBC::PolarFn2{.Lx = m_domain.length(0),
                                                     .Ly = m_domain.length(1)};

    Array<Box,8> const domain_src{convert(domain_dst[0]), convert(domain_dst[1]),
                                  convert(domain_dst[2]), convert(domain_dst[3]),
                                  convert_corner(domain_dst[4]), convert_corner(domain_dst[5]),
                                  convert_corner(domain_dst[6]), convert_corner(domain_dst[7])};

    auto& send_tags = *m_SndTags;

    for (int i = 0; i < nlocal; ++i)
    {
        const int ksnd = imap[i];
        Box gbx = ba[ksnd];
#if (AMREX_SPACEDIM == 3)
        if (gbx.smallEnd(2) == m_domain.smallEnd(2)) {
            gbx.growLo(2, m_ngrow[2]);
        }
        if (gbx.bigEnd(2) == m_domain.bigEnd(2)) {
            gbx.growHi(2, m_ngrow[2]);
        }
#endif

        for (int n = 0; n < 8; ++n) {
            Box const src_box = gbx & domain_src[n];
            if (src_box.ok()) {
                Box const dst_box = (n<4) ? convert(src_box) : convert_corner(src_box);
                ba.intersections(dst_box, isects, false, m_ngrow);
                for (auto const& is : isects) {
                    const int   krcv = is.first;
                    const Box& bxrcv = is.second;
                    const int dst_owner = dm[krcv];
                    if (dst_owner != myproc) // local copy will be dealt with later
                    {
                        Box const bxsnd = (n<4) ? convert(bxrcv) : convert_corner(bxrcv);
                        send_tags[dst_owner].emplace_back(bxrcv, bxsnd, krcv, ksnd);
                    }
                }
            }
        }
    }

    auto& recv_tags = *m_RcvTags;

    for (int i = 0; i < nlocal; ++i)
    {
        const int krcv = imap[i];
        Box const& gbx = amrex::grow(ba[krcv],m_ngrow);

        for (int n = 0; n < 8; ++n) {
            Box const dst_box = gbx & domain_dst[n];
            if (dst_box.ok()) {
                Box const src_box = (n<4) ? convert(dst_box) : convert_corner(dst_box);
                ba.intersections(src_box, isects);
                for (auto const& is : isects) {
                    const int ksnd = is.first;
                    Box      bxsnd = is.second;
                    // the ghosts at lo-x and hi-z boundary are the source too
#if (AMREX_SPACEDIM == 3)
                    if (bxsnd.smallEnd(2) == m_domain.smallEnd(2)) {
                        bxsnd.growLo(2, m_ngrow[2]);
                    }
                    if (bxsnd.bigEnd(2) == m_domain.bigEnd(2)) {
                        bxsnd.growHi(2, m_ngrow[2]);
                    }
#endif
                    bxsnd &= src_box;
                    const Box bxrcv = (n<4) ? convert(bxsnd) : convert_corner(bxsnd);
                    const int src_owner = dm[ksnd];
                    FabArrayBase::CopyComTag cct(bxrcv, bxsnd, krcv, ksnd);
                    if (src_owner == myproc) {
                        m_LocTags->push_back(cct);
                    } else {
                        recv_tags[src_owner].push_back(cct);
                    }
                }
            }
        }
    }

    for (int ipass = 0; ipass < 2; ++ipass) // pass 0: send; pass 1: recv
    {
        auto& Tags = (ipass == 0) ? *m_SndTags : *m_RcvTags;
        for (auto& kv : Tags)
        {
            auto& cctv = kv.second;
            // We need to fix the order so that the send and recv processes match.
            std::sort(cctv.begin(), cctv.end());
        }
    }
#endif
}

void
FabArrayBase::flushPolarB (bool no_assertion) const
{
    amrex::ignore_unused(no_assertion);
    AMREX_ASSERT(no_assertion || getBDKey() == m_bdkey);
    auto er_it = m_ThePolarBCache.equal_range(m_bdkey);
    for (auto it = er_it.first; it != er_it.second; ++it) {
        delete it->second;
    }
    m_ThePolarBCache.erase(er_it.first, er_it.second);
}

void
FabArrayBase::flushPolarBCache ()
{
    for (auto const& it : m_ThePolarBCache) {
        delete it.second;
    }
    m_ThePolarBCache.clear();
}

const FabArrayBase::PolarB&
FabArrayBase::getPolarB (const IntVect& nghost, const Box& domain) const
{
    BL_PROFILE("FabArrayBase::getPolarB()");

    AMREX_ASSERT(getBDKey() == m_bdkey);
    auto er_it = m_ThePolarBCache.equal_range(m_bdkey);
    for (auto it = er_it.first; it != er_it.second; ++it)
    {
        if (it->second->m_ngrow  == nghost &&
            it->second->m_domain == domain)
        {
            return *(it->second);
        }
    }

    auto *new_polarb = new PolarB(*this, nghost, domain);
    m_ThePolarBCache.insert(er_it.second, PolarBCache::value_type(m_bdkey,new_polarb));

    return *new_polarb;
}

FabArrayBase::FPinfo::FPinfo (const FabArrayBase& srcfa,
                              const FabArrayBase& dstfa,
                              const Box&          dstdomain,
                              const IntVect&      dstng,
                              const BoxConverter& coarsener,
                              const Box&          fdomain,
                              const Box&          cdomain,
                              const EB2::IndexSpace* index_space)
    : m_srcbdk   (srcfa.getBDKey()),
      m_dstbdk   (dstfa.getBDKey()),
      m_dstdomain(dstdomain),
      m_dstng    (dstng),
      m_coarsener(coarsener.clone()),
      m_index_space(index_space)
{
    amrex::ignore_unused(fdomain,cdomain);
    BL_PROFILE("FPinfo::FPinfo()");

    const BoxArray& srcba = srcfa.boxArray();
    const BoxArray& dstba = dstfa.boxArray();
    BL_ASSERT(srcba.ixType() == dstba.ixType());

    BoxArray srcba_simplified = srcba.simplified();
    BoxArray dstba_simplified = dstba.simplified();

    const IndexType& boxtype = dstba.ixType();
    BL_ASSERT(boxtype == dstdomain.ixType());

    BL_ASSERT(dstng.allLE(dstfa.nGrowVect()));

    BoxList bl(boxtype);
    const int Ndst = static_cast<int>(dstba_simplified.size());
    const int nprocs = ParallelContext::NProcsSub();
    int iboxlo, iboxhi;
    bool parallel_ci;
    if (Ndst > 8) {
        parallel_ci = true;
        const int navg = Ndst / nprocs;
        const int nextra = Ndst - navg*nprocs;
        const int myproc = ParallelContext::MyProcSub();
        iboxlo = (myproc < nextra) ? myproc*(navg+1) : myproc*navg+nextra;
        iboxhi = (myproc < nextra) ? iboxlo+navg+1-1 : iboxlo+navg-1;
    } else {
        parallel_ci = false;
        iboxlo = 0;
        iboxhi = Ndst-1;
    }
    for (int i = iboxlo; i <= iboxhi; ++i) {
        Box bx = dstba_simplified[i];
        bx.grow(m_dstng);
        bx &= m_dstdomain;
        BoxList const& leftover = srcba_simplified.complementIn(bx);
        if (leftover.isNotEmpty()) {
            bl.join(leftover);
        }
    }

    if (parallel_ci) {
        amrex::AllGatherBoxes(bl.data());
    }

    if (bl.isEmpty()) { return; }

    Long ncells_total = 0L;
    Long ncells_max = 0L;
    for (auto const& b : bl) {
        auto n = b.numPts();
        ncells_total += n;
        ncells_max = std::max(ncells_max, n);
    }

    Long ncells_avg = ncells_total / ParallelContext::NProcsSub();
    Long ncells_target = std::max(2*ncells_avg, Long(8*8*8));
    if (ncells_max > ncells_target) {
        BoxList bltmp(boxtype);
        Vector<Box>& bltmpvec = bltmp.data();
        for (Box const& b : bl) {
            Long const npts = b.numPts();
            if (npts <= ncells_target) {
                bltmp.push_back(b);
            } else {
                IntVect const len = b.length();
                IntVect numblk{1};
                while (npts > (AMREX_D_TERM(numblk[0],*numblk[1],*numblk[2])) * ncells_target) {
#if (AMREX_SPACEDIM == 3)
                    int longdir = (len[2] >= len[0] && len[2] >= len[1]) ? 2 :
                        (len[1] >= len[0]) ? 1 : 0;
#elif (AMREX_SPACEDIM == 2)
                    int longdir = (len[1] >= len[0]) ? 1 : 0;
#elif (AMREX_SPACEDIM == 1)
                    int longdir = 0;
#else
                    static_assert(false, "FabArrayBase::FPinfo() unsupported AMREX_SPACEDIM");
#endif
                    numblk[longdir] *= 2;
                }
                for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                    // make sure not to use too many blocks that could
                    // result in very small boxes
                    numblk[idim] = std::min(numblk[idim], (len[idim]+15)/16);
                }
                IntVect sz, extra;
                for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                    sz[idim] = len[idim] / numblk[idim];
                    extra[idim] =  len[idim] - sz[idim] * numblk[idim];
                }
                if (numblk == 1) {
                    bltmp.push_back(b);
                } else {
                    IntVect const& boxlo = b.smallEnd();
#if (AMREX_SPACEDIM == 3)
                    for (int k = 0; k < numblk[2]; ++k) {
                        int klo = (k < extra[2]) ? k*(sz[2]+1) : (k*sz[2]+extra[2]);
                        int khi = (k < extra[2]) ? klo+(sz[2]+1)-1 : klo+sz[2]-1;
                        klo += boxlo[2];
                        khi += boxlo[2];
#endif
#if (AMREX_SPACEDIM >= 2)
                        for (int j = 0; j < numblk[1]; ++j) {
                            int jlo = (j < extra[1]) ? j*(sz[1]+1) : (j*sz[1]+extra[1]);
                            int jhi = (j < extra[1]) ? jlo+(sz[1]+1)-1 : jlo+sz[1]-1;
                            jlo += boxlo[1];
                            jhi += boxlo[1];
#endif
                            for (int i = 0; i < numblk[0]; ++i) {
                                int ilo = (i < extra[0]) ? i*(sz[0]+1) : (i*sz[0]+extra[0]);
                                int ihi = (i < extra[0]) ? ilo+(sz[0]+1)-1 : ilo+sz[0]-1;
                                ilo += boxlo[0];
                                ihi += boxlo[0];
                                bltmpvec.emplace_back(IntVect(AMREX_D_DECL(ilo,jlo,klo)),
                                                      IntVect(AMREX_D_DECL(ihi,jhi,khi)),
                                                      boxtype);
                    AMREX_D_TERM(},},})
                }
            }
        }
        std::swap(bl,bltmp);
    }

    BoxList blcrse(boxtype);
    blcrse.reserve(bl.size());
    for (auto const& b : bl) {
        blcrse.push_back(coarsener.doit(b));
    }

    ba_crse_patch.define(std::move(blcrse));
    ba_fine_patch.define(std::move(bl));
    dm_patch.KnapSackProcessorMap(ba_fine_patch, ParallelContext::NProcsSub());

#ifdef AMREX_USE_EB
    if (index_space)
    {
        fact_crse_patch = makeEBFabFactory(index_space,
                                           index_space->getGeometry(cdomain),
                                           ba_crse_patch,
                                           dm_patch,
                                           {0,0,0}, EBSupport::basic);
        int ng = 1; // to avoid dengerate box
        BoxArray eb_ba_fine_patch = ba_fine_patch;
        IntVect ratio = fdomain.length() / cdomain.length();
        if ( ! ratio.allLE(2)) {
            // This is needed for make_mf_refined_patch in FillPatch
            eb_ba_fine_patch.coarsen(ratio).refine(ratio);
        }
        fact_fine_patch = makeEBFabFactory(index_space,
                                           index_space->getGeometry(fdomain),
                                           eb_ba_fine_patch,
                                           dm_patch,
                                           {ng,ng,ng}, EBSupport::basic);
    }
    else
#endif
    {
        fact_crse_patch = std::make_unique<FArrayBoxFactory>();
        fact_fine_patch = std::make_unique<FArrayBoxFactory>();
    }

    keep_crse_patch = std::make_unique<FabArrayBase>(ba_crse_patch, dm_patch, 1, 0);
    keep_crse_patch->addThisBD();
    keep_fine_patch = std::make_unique<FabArrayBase>(ba_fine_patch, dm_patch, 1, 0);
    keep_fine_patch->addThisBD();
}

FabArrayBase::FPinfo::~FPinfo ()
{
    if (keep_crse_patch) { keep_crse_patch->clearThisBD(true); }
    if (keep_fine_patch) { keep_fine_patch->clearThisBD(true); }
    if (keep_refined_patch) { keep_refined_patch->clearThisBD(true); }
}

const BoxArray&
FabArrayBase::FPinfo::refinedPatch (const IntVect& ratio) const
{
    if (m_refined_ratio != ratio) {
        if (keep_refined_patch) { keep_refined_patch->clearThisBD(true); }
        ba_refined_patch = amrex::refine(amrex::coarsen(ba_fine_patch, ratio), ratio);
        keep_refined_patch = std::make_unique<FabArrayBase>(ba_refined_patch, dm_patch, 1, 0);
        keep_refined_patch->addThisBD();
        m_refined_ratio = ratio;
    }
    return ba_refined_patch;
}

Long
FabArrayBase::FPinfo::bytes () const
{
    auto cnt = sizeof(FabArrayBase::FPinfo);
    cnt += sizeof(Box) * (ba_crse_patch.capacity() + ba_fine_patch.capacity());
    cnt += sizeof(int) * dm_patch.capacity();
    return static_cast<Long>(cnt);
}

const FabArrayBase::FPinfo&
FabArrayBase::TheFPinfo (const FabArrayBase& srcfa,
                         const FabArrayBase& dstfa,
                         const IntVect&      dstng,
                         const BoxConverter& coarsener,
                         const Geometry&     fgeom,
                         const Geometry&     cgeom,
                         const EB2::IndexSpace* index_space)
{
    BL_PROFILE("FabArrayBase::TheFPinfo()");

    Box dstdomain = fgeom.Domain();
    dstdomain.convert(dstfa.boxArray().ixType());
    for (int i = 0; i < AMREX_SPACEDIM; ++i) {
        if (fgeom.isPeriodic(i)) {
            dstdomain.grow(i,dstng[i]);
        }
    }

    const BDKey& srckey = srcfa.getBDKey();
    const BDKey& dstkey = dstfa.getBDKey();

    auto er_it = m_TheFillPatchCache.equal_range(dstkey);

    for (auto it = er_it.first; it != er_it.second; ++it)
    {
        if (it->second->m_srcbdk    == srckey    &&
            it->second->m_dstbdk    == dstkey    &&
            it->second->m_dstdomain == dstdomain &&
            it->second->m_dstng     == dstng     &&
            it->second->m_index_space == index_space &&
            it->second->m_coarsener->equals(coarsener))
        {
#ifdef AMREX_DEBUG
            // Catch an interpolater whose CoarseBox depends on instance state.
            auto const& fpc = *(it->second);
            for (int i = 0, N = static_cast<int>(fpc.ba_fine_patch.size()); i < N; ++i) {
                if (coarsener.doit(fpc.ba_fine_patch[i]) != fpc.ba_crse_patch[i]) {
                    amrex::Abort("FabArrayBase::TheFPinfo: CoarseBox must depend only on the interpolater class and ratio");
                }
            }
#endif
            ++(it->second->m_nuse);
            m_FPinfo_stats.recordUse();
            return *(it->second);
        }
    }

    // Have to build a new one
    auto *new_fpc = new FPinfo(srcfa, dstfa, dstdomain, dstng, coarsener,
                              fgeom.Domain(), cgeom.Domain(), index_space);

#ifdef AMREX_MEM_PROFILING
    m_FPinfo_stats.bytes += new_fpc->bytes();
    m_FPinfo_stats.bytes_hwm = std::max(m_FPinfo_stats.bytes_hwm, m_FPinfo_stats.bytes);
#endif

    new_fpc->m_nuse = 1;
    m_FPinfo_stats.recordBuild();
    m_FPinfo_stats.recordUse();

    m_TheFillPatchCache.insert(er_it.second, FPinfoCache::value_type(dstkey,new_fpc));
    if (srckey != dstkey) {
        m_TheFillPatchCache.insert(          FPinfoCache::value_type(srckey,new_fpc));
    }

    return *new_fpc;
}

void
FabArrayBase::flushFPinfo (bool no_assertion) const
{
    amrex::ignore_unused(no_assertion);
    BL_ASSERT(no_assertion || getBDKey() == m_bdkey);

    std::vector<FPinfoCacheIter> others;
    std::vector<FPinfo*> dead;

    auto er_it = m_TheFillPatchCache.equal_range(m_bdkey);

    for (auto it = er_it.first; it != er_it.second; ++it)
    {
        const BDKey& srckey = it->second->m_srcbdk;
        const BDKey& dstkey = it->second->m_dstbdk;

        BL_ASSERT((srckey==dstkey && srckey==m_bdkey) ||
                  (m_bdkey==srckey) || (m_bdkey==dstkey));

        if (srckey != dstkey) {
            const BDKey& otherkey = (m_bdkey == srckey) ? dstkey : srckey;
            std::pair<FPinfoCacheIter,FPinfoCacheIter> o_er_it = m_TheFillPatchCache.equal_range(otherkey);

            for (auto oit = o_er_it.first; oit != o_er_it.second; ++oit)
            {
                if (it->second == oit->second) {
                    others.push_back(oit);
                }
            }
        }

#ifdef AMREX_MEM_PROFILING
        m_FPinfo_stats.bytes -= it->second->bytes();
#endif
        m_FPinfo_stats.recordErase(it->second->m_nuse);
        dead.push_back(it->second);
    }

    m_TheFillPatchCache.erase(er_it.first, er_it.second);

    for (auto const& it : others) {
        m_TheFillPatchCache.erase(it);
    }

    // ~FPinfo flushes the patch layouts' caches; erase first so the map is
    // not modified while the iterators above are in use.
    for (auto* p : dead) {
        delete p;
    }
}

void
FabArrayBase::flushFPinfo (const EB2::IndexSpace* ispace)
{
    // Trivially destructible flag: safe during static destruction after Finalize.
    if (!initialized) { return; }

    std::set<FPinfo*> dead;
    for (auto it = m_TheFillPatchCache.begin(); it != m_TheFillPatchCache.end(); ) {
        if (it->second->m_index_space == ispace) {
            dead.insert(it->second);
            it = m_TheFillPatchCache.erase(it);
        } else {
            ++it;
        }
    }
    for (auto* p : dead) {
#ifdef AMREX_MEM_PROFILING
        m_FPinfo_stats.bytes -= p->bytes();
#endif
        m_FPinfo_stats.recordErase(p->m_nuse);
        delete p;
    }
}

FabArrayBase::CFinfo::CFinfo (const FabArrayBase& finefa,
                              const Geometry&     finegm,
                              const IntVect&      ng,
                              bool                include_periodic,
                              bool                include_physbndry)
    : m_fine_bdk (finefa.getBDKey()),
      m_ng       (ng),
      m_include_periodic(include_periodic),
      m_include_physbndry(include_physbndry)
{
    BL_PROFILE("CFinfo::CFinfo()");

    m_fine_domain = Domain(finegm, ng, include_periodic, include_physbndry);

    const BoxArray& fba = amrex::convert(finefa.boxArray(), IndexType::TheCellType());
    const DistributionMapping& fdm = finefa.DistributionMap();

    BoxList bl(fba.ixType());
    Vector<int> iprocs;
    const int myproc = ParallelDescriptor::MyProc();

    for (int i = 0, N = static_cast<int>(fba.size()); i < N; ++i)
    {
        Box bx = fba[i];
        bx.grow(m_ng);
        bx &= m_fine_domain;

        const BoxList& noncovered = fba.complementIn(bx);
        for (const Box& b : noncovered) {
            bl.push_back(b);
            iprocs.push_back(fdm[i]);
            if (fdm[i] == myproc) {
                fine_grid_idx.push_back(i);
            }
        }
    }

    if (!iprocs.empty())
    {
        ba_cfb.define(bl);
        dm_cfb.define(std::move(iprocs));
    }
}

Box
FabArrayBase::CFinfo::Domain (const Geometry& geom, const IntVect& ng,
                              bool include_periodic, bool include_physbndry)
{
    Box bx = geom.Domain();
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
        if (geom.isPeriodic(idim)) {
            if (include_periodic) {
                bx.grow(idim, ng[idim]);
            }
        } else {
            if (include_physbndry) {
                bx.grow(idim, ng[idim]);
            }
        }
    }
    return bx;
}

Long
FabArrayBase::CFinfo::bytes () const
{
    auto cnt = sizeof(FabArrayBase::CFinfo);
    cnt += sizeof(Box) * ba_cfb.capacity();
    cnt += sizeof(int) * (dm_cfb.capacity() + fine_grid_idx.capacity());
    return static_cast<Long>(cnt);
}

const FabArrayBase::CFinfo&
FabArrayBase::TheCFinfo (const FabArrayBase& finefa,
                         const Geometry&     finegm,
                         const IntVect&      ng,
                         bool                include_periodic,
                         bool                include_physbndry)
{
    BL_PROFILE("FabArrayBase::TheCFinfo()");

    const BDKey& key = finefa.getBDKey();
    auto er_it = m_TheCrseFineCache.equal_range(key);
    for (auto it = er_it.first; it != er_it.second; ++it)
    {
        if (it->second->m_fine_bdk    == key                        &&
            it->second->m_fine_domain == CFinfo::Domain(finegm, ng,
                                                        include_periodic,
                                                        include_physbndry) &&
            it->second->m_ng          == ng)
        {
            ++(it->second->m_nuse);
            m_CFinfo_stats.recordUse();
            return *(it->second);
        }
    }

    // Have to build a new one
    auto *new_cfinfo = new CFinfo(finefa, finegm, ng, include_periodic, include_physbndry);

#ifdef AMREX_MEM_PROFILING
    m_CFinfo_stats.bytes += new_cfinfo->bytes();
    m_CFinfo_stats.bytes_hwm = std::max(m_CFinfo_stats.bytes_hwm, m_CFinfo_stats.bytes);
#endif

    new_cfinfo->m_nuse = 1;
    m_CFinfo_stats.recordBuild();
    m_CFinfo_stats.recordUse();

    m_TheCrseFineCache.insert(er_it.second, CFinfoCache::value_type(key,new_cfinfo));

    return *new_cfinfo;
}

void
FabArrayBase::flushCFinfo (bool no_assertion) const
{
    amrex::ignore_unused(no_assertion);
    BL_ASSERT(no_assertion || getBDKey() == m_bdkey);
    auto er_it = m_TheCrseFineCache.equal_range(m_bdkey);
    for (auto it = er_it.first; it != er_it.second; ++it)
    {
#ifdef AMREX_MEM_PROFILING
        m_CFinfo_stats.bytes -= it->second->bytes();
#endif
        m_CFinfo_stats.recordErase(it->second->m_nuse);
        delete it->second;
    }
    m_TheCrseFineCache.erase(er_it.first, er_it.second);
}

void
FabArrayBase::Finalize ()
{
    FabArrayBase::flushFBCache();
    FabArrayBase::flushCPCache();
    FabArrayBase::flushRB90Cache();
    FabArrayBase::flushRB180Cache();
    FabArrayBase::flushPolarBCache();
    FabArrayBase::flushTileArrayCache();

#ifdef AMREX_USE_GPU
    FabArrayBase::flushParForCache();
#endif

    if (ParallelDescriptor::IOProcessor() && amrex::system::verbose > 1) {
        m_FA_stats.print();
        m_TAC_stats.print();
        m_FBC_stats.print();
        m_CPC_stats.print();
        m_FPinfo_stats.print();
        m_CFinfo_stats.print();
    }

    if (amrex::system::verbose > 1) {
        printMemUsage();
    }
    m_region_tag.clear();

    m_TAC_stats = CacheStats("TileArrayCache");
    m_FBC_stats = CacheStats("FBCache");
    m_CPC_stats = CacheStats("CopyCache");
    m_FPinfo_stats = CacheStats("FillPatchCache");
    m_CFinfo_stats = CacheStats("CrseFineCache");

    m_BD_count.clear();

    m_FA_stats = FabArrayStats();

    initialized = false;
}

const FabArrayBase::TileArray*
FabArrayBase::getTileArray (const IntVect& tilesize) const
{
    TileArray* p;

#ifdef AMREX_USE_OMP
#pragma omp critical(gettilearray)
#endif
    {
        BL_ASSERT(getBDKey() == m_bdkey);

        const IntVect& crse_ratio = boxArray().crseRatio();
        p = &FabArrayBase::m_TheTileArrayCache[m_bdkey][std::pair<IntVect,IntVect>(tilesize,crse_ratio)];
        if (p->nuse == -1) {
            buildTileArray(tilesize, *p);
            p->nuse = 0;
            m_TAC_stats.recordBuild();
#ifdef AMREX_MEM_PROFILING
            m_TAC_stats.bytes += p->bytes();
            m_TAC_stats.bytes_hwm = std::max(m_TAC_stats.bytes_hwm,
                                             m_TAC_stats.bytes);
#endif
        }
#ifdef AMREX_USE_OMP
#pragma omp master
#endif
        {
            ++(p->nuse);
            m_TAC_stats.recordUse();
        }
    }

    return p;
}

void
FabArrayBase::buildTileArray (const IntVect& tileSize, TileArray& ta) const
{
    // Note that we store Tiles always as cell-centered boxes, even if the boxarray is nodal.
    const int N = static_cast<int>(indexArray.size());

    if (tileSize == IntVect::TheZeroVector())
    {
        for (int i = 0; i < N; ++i)
        {
            if (isOwner(i))
            {
                const int K = indexArray[i];
                const Box& bx = boxarray.getCellCenteredBox(K);
                ta.indexMap.push_back(K);
                ta.localIndexMap.push_back(i);
                ta.localTileIndexMap.push_back(0);
                ta.numLocalTiles.push_back(1);
                ta.tileArray.push_back(bx);
            }
        }
    }
    else
    {
        std::vector<int> local_idxs(N);
        std::iota(std::begin(local_idxs), std::end(local_idxs), 0);

#if defined(BL_USE_TEAM)
        const int nworkers = ParallelDescriptor::TeamSize();
        if (nworkers > 1) {
            // reorder it so that each worker will be more likely to work on their own fabs
            std::ranges::stable_sort(local_idxs, [this](int i, int j)
                                     { return  this->distributionMap[this->indexArray[i]]
                                             < this->distributionMap[this->indexArray[j]]; });
        }
#endif

        for (int const i : local_idxs)
        {
            const int K = indexArray[i]; // global index
            const Box& bx = boxarray.getCellCenteredBox(K);

            //
            //  This must be consistent with ParticleContainer::getTileIndex function!!!
            //

            IntVect nt_in_fab, tsize, nleft;
            int ntiles = 1;
            for (int d=0; d<AMREX_SPACEDIM; d++) {
                int ncells = bx.length(d);
                nt_in_fab[d] = std::max(ncells/tileSize[d], 1);
                tsize    [d] = ncells/nt_in_fab[d];
                nleft    [d] = ncells - nt_in_fab[d]*tsize[d];
                ntiles *= nt_in_fab[d];
            }

            IntVect sml, big, ijk;  // note that the initial values are all zero.
            ijk[0] = -1;
            for (int t = 0; t < ntiles; ++t) {
                ta.indexMap.push_back(K);
                ta.localIndexMap.push_back(i);
                ta.localTileIndexMap.push_back(t);
                ta.numLocalTiles.push_back(ntiles);

                for (int d=0; d<AMREX_SPACEDIM; d++) {
                    if (ijk[d]<nt_in_fab[d]-1) {
                        ijk[d]++;
                        break;
                    } else {
                        ijk[d] = 0;
                    }
                }

                for (int d=0; d<AMREX_SPACEDIM; d++) {
                    if (ijk[d] < nleft[d]) {
                        sml[d] = ijk[d]*(tsize[d]+1);
                        big[d] = sml[d] + tsize[d];
                    } else {
                        sml[d] = ijk[d]*tsize[d] + nleft[d];
                        big[d] = sml[d] + tsize[d] - 1;
                    }
                }

                Box tbx(sml, big, IndexType::TheCellType());
                tbx.shift(bx.smallEnd());

                ta.tileArray.push_back(tbx);
            }
        }
    }
}

void
FabArrayBase::flushTileArray (const IntVect& tileSize, bool no_assertion) const
{
    amrex::ignore_unused(no_assertion);
    BL_ASSERT(no_assertion || getBDKey() == m_bdkey);

    TACache& tao = m_TheTileArrayCache;
    auto tao_it = tao.find(m_bdkey);
    if(tao_it != tao.end())
    {
        if (tileSize == IntVect::TheZeroVector())
        {
            for (auto const& tai_it : tao_it->second)
            {
#ifdef AMREX_MEM_PROFILING
                m_TAC_stats.bytes -= tai_it.second.bytes();
#endif
                m_TAC_stats.recordErase(tai_it.second.nuse);
            }
            tao.erase(tao_it);
        }
        else
        {
            TAMap& tai = tao_it->second;
            const IntVect& crse_ratio = boxArray().crseRatio();
            auto tai_it = tai.find(std::pair<IntVect,IntVect>(tileSize,crse_ratio));
            if (tai_it != tai.end()) {
#ifdef AMREX_MEM_PROFILING
                m_TAC_stats.bytes -= tai_it->second.bytes();
#endif
                m_TAC_stats.recordErase(tai_it->second.nuse);
                tai.erase(tai_it);
            }
        }
    }
}

void
FabArrayBase::flushTileArrayCache ()
{
    for (auto const& tao_it : m_TheTileArrayCache) {
        for (auto const& tai_it : tao_it.second) {
            m_TAC_stats.recordErase(tai_it.second.nuse);
        }
    }
    m_TheTileArrayCache.clear();
#ifdef AMREX_MEM_PROFILING
    m_TAC_stats.bytes = 0L;
#endif
}

void
FabArrayBase::clearThisBD (bool no_assertion) const
{
    BL_ASSERT(boxarray.empty() || no_assertion || getBDKey() == m_bdkey);

    auto cnt_it = m_BD_count.find(m_bdkey);
    if (cnt_it != m_BD_count.end())
    {
        --(cnt_it->second);
        if (cnt_it->second == 0)
        {
            m_BD_count.erase(cnt_it);

            // Since this is the last one built with these BoxArray
            // and DistributionMapping, erase it from caches.
            flushTileArray(IntVect::TheZeroVector(), no_assertion);
            flushFPinfo(no_assertion);
            flushCFinfo(no_assertion);
            flushFB(no_assertion);
            flushCPC(no_assertion);
            flushRB90(no_assertion);
            flushRB180(no_assertion);
            flushPolarB(no_assertion);
#ifdef AMREX_USE_GPU
            flushParForInfo(no_assertion);
#endif
        }
    }
}

void
FabArrayBase::addThisBD ()
{
    m_bdkey = getBDKey();
    int cnt = ++(m_BD_count[m_bdkey]);
    if (cnt == 1) { // new one
        m_FA_stats.recordMaxNumBoxArrays(static_cast<int>(m_BD_count.size()));
    } else {
        m_FA_stats.recordMaxNumBAUse(cnt);
    }
}

void
FabArrayBase::updateBDKey ()
{
    if (getBDKey() != m_bdkey) {
        clearThisBD(true);
        addThisBD();
    }
}

#ifdef BL_USE_MPI

bool
CheckRcvStats (Vector<MPI_Status>& recv_stats, const Vector<std::size_t>& recv_size, int tag)
{
    for (int i = 0, n = static_cast<int>(recv_size.size()); i < n; ++i) {
        if (recv_size[i] > 0) {
            std::size_t count = 0;
            int tmp_count = 0;

            const int comm_data_type = ParallelDescriptor::select_comm_data_type(recv_size[i]);
            if (comm_data_type == 1) {
                MPI_Get_count(&recv_stats[i],
                              ParallelDescriptor::Mpi_typemap<char>::type(),
                              &tmp_count);
                count = tmp_count;
            } else if (comm_data_type == 2) {
                MPI_Get_count(&recv_stats[i],
                              ParallelDescriptor::Mpi_typemap<unsigned long long>::type(),
                              &tmp_count);
                count = sizeof(unsigned long long) * tmp_count;
            } else if (comm_data_type == 3) {
                MPI_Get_count(&recv_stats[i],
                              ParallelDescriptor::Mpi_typemap<ParallelDescriptor::lull_t>::type(),
                              &tmp_count);
                count = sizeof(ParallelDescriptor::lull_t) * tmp_count;
            } else {
                amrex::Abort("TODO: message size is too big");
            }

            if (count != recv_size[i]) {
                if (amrex::Verbose()) {
                    amrex::AllPrint() << "ERROR: Proc. " << ParallelContext::MyProcSub()
                                      << " received " << count << " bytes of data from Proc. "
                                      << recv_stats[i].MPI_SOURCE
                                      << " with tag " << recv_stats[i].MPI_TAG
                                      << " error " << recv_stats[i].MPI_ERROR
                                      << ", but the expected size is " << recv_size[i]
                                      << " with tag " << tag << "\n";
                }
                return false;
            }
        }
    }
    return true;
}

#endif

std::ostream&
operator<< (std::ostream& os, const FabArrayBase::BDKey& id)
{
    os << "(" << id.m_ba_id << ", " << id.m_dm_id << ")";
    return os;
}

void
FabArrayBase::updateMemUsage (std::string const& tag, Long nbytes, Arena const* /*ar*/)
{
    auto& mi = m_mem_usage[tag];
    mi.nbytes += nbytes;
    mi.nbytes_hwm = std::max(mi.nbytes, mi.nbytes_hwm);
}

void
FabArrayBase::printMemUsage ()
{
    if (ParallelContext::IOProcessorSub())
    {
        std::cout << "MultiFab Tag, current usage and hwm in bytes\n";
        for (auto const& kv : m_mem_usage) {
            std::cout << kv.first << ": " << kv.second.nbytes << ", " << kv.second.nbytes_hwm << "\n";
        }
    }
}

Long
FabArrayBase::queryMemUsage (const std::string& t)
{
    auto r = m_mem_usage.find(t);
    if (r != m_mem_usage.end()) {
        return r->second.nbytes;
    } else {
        return 0;
    }
}

Long
FabArrayBase::queryMemUsageHWM (const std::string& t)
{
    auto r = m_mem_usage.find(t);
    if (r != m_mem_usage.end()) {
        return r->second.nbytes_hwm;
    } else {
        return 0;
    }
}

void
FabArrayBase::pushRegionTag (const char* t)
{
    m_region_tag.emplace_back(t);
}

void
FabArrayBase::pushRegionTag (std::string t)
{
    m_region_tag.emplace_back(std::move(t));
}

void
FabArrayBase::popRegionTag ()
{
    m_region_tag.pop_back();
}

bool
FabArrayBase::is_nodal () const noexcept
{
    return boxArray().ixType().nodeCentered();
}

bool
FabArrayBase::is_nodal (int dir) const noexcept
{
    return boxArray().ixType().nodeCentered(dir);
}

bool
FabArrayBase::is_cell_centered () const noexcept
{
    return boxArray().ixType().cellCentered();
}

bool
FabArrayBase::isFusingCandidate () const noexcept // NOLINT(readability-convert-member-functions-to-static)
{
#ifdef AMREX_USE_GPU
    // This is fine tuned on MI100.
    // For V100 and A100, it is not very sensitive to the choice here.
    const int n = local_size();
    if (n <= 1) {
        return false;
    } else if (n > 8) {
        return true;
    } else {
        for (int i = 0; i < n; ++i) {
            if (boxarray[indexArray[i]].numPts() <= Long(65*65*65)) {
                return true;
            }
        }
        return false;
    }
#else
    return false;
#endif
}

#ifdef AMREX_USE_GPU

FabArrayBase::ParForInfo::ParForInfo (const FabArrayBase& fa, const IntVect& nghost)
    : m_bat(fa.boxArray().transformer()),
      m_ng(nghost)
{
    Vector<Box> boxes;
    m_ncellsmax = 0;
    for (int K : fa.indexArray) {
        Long N = 0;
        Box b = fa.box(K);
        if (b.ok()) {
            b.grow(nghost);
            N = b.numPts();
        }
        boxes.push_back(b);
        m_ncellsmax = std::max(m_ncellsmax, N);
    }
    detail::build_par_for_boxes(m_hp, m_boxes, boxes);
}

FabArrayBase::ParForInfo::ParForInfo (const FabArrayBase& fa, const IntVect& stride,
                                      const IntVect& offset)
    : m_bat(fa.boxArray().transformer()),
      m_kind(Kind::strided),
      m_ng(0),
      m_stride(stride),
      m_offset(offset)
{
    Vector<Box> boxes;
    m_ncellsmax = 0;
    for (int K : fa.indexArray) {
        Box const& b = fa.box(K);
        boxes.push_back(b.ok() ? detail::strided_box(b, stride, offset) : Box());
        m_ncellsmax = std::max(m_ncellsmax, boxes.back().numPts());
    }
    detail::build_par_for_boxes(m_hp, m_boxes, boxes);
}

FabArrayBase::ParForInfo::ParForInfo (const FabArrayBase& fa, RedBlack)
    : m_bat(fa.boxArray().transformer()),
      m_kind(Kind::redblack),
      m_ng(0)
{
    Vector<Box> boxes;
    Vector<int> xbounds;
    m_ncellsmax = 0;
    for (int K : fa.indexArray) {
        Box const& b = fa.box(K);
        Box half;
        if (b.ok()) {
            half = b;
            half.setSmall(0, amrex::coarsen(b.smallEnd(0),2));
            half.setBig  (0, amrex::coarsen(b.bigEnd(0),2));
        }
        boxes.push_back(half);
        xbounds.push_back(b.smallEnd(0));
        xbounds.push_back(b.bigEnd(0));
        m_ncellsmax = std::max(m_ncellsmax, half.numPts());
    }
    detail::build_par_for_boxes(m_hp, m_boxes, boxes, xbounds);
    if (m_boxes) {
        m_xbounds = reinterpret_cast<int const*>(m_boxes + boxes.size());
    }
}

FabArrayBase::ParForInfo::ParForInfo (const FabArrayBase& fa, IndexType typ,
                                      const IntVect& nghost)
    : m_bat(fa.boxArray().transformer()),
      m_kind(Kind::typed),
      m_ng(nghost),
      m_typ(typ)
{
    Vector<Box> boxes;
    m_ncellsmax = 0;
    for (int K : fa.indexArray) {
        Long N = 0;
        Box b = fa.box(K);
        if (b.ok()) {
            b.convert(typ).grow(nghost);
            N = b.numPts();
        }
        boxes.push_back(b);
        m_ncellsmax = std::max(m_ncellsmax, N);
    }
    detail::build_par_for_boxes(m_hp, m_boxes, boxes);
}

FabArrayBase::ParForInfo::~ParForInfo ()
{
    detail::destroy_par_for_boxes(m_hp, (char*)m_boxes);
}

FabArrayBase::ParForInfo const&
FabArrayBase::getParForInfo (const IntVect& nghost) const
{
    AMREX_ASSERT(getBDKey() == m_bdkey);
    auto er_it = m_TheParForCache.equal_range(m_bdkey);
    for (auto it = er_it.first; it != er_it.second; ++it) {
        if (it->second->m_bat        == boxArray().transformer() &&
            it->second->m_kind       == ParForInfo::Kind::full &&
            it->second->m_ng         == nghost)
        {
            return *(it->second);
        }
    }

    ParForInfo* new_pfi = new ParForInfo(*this, nghost);
    m_TheParForCache.insert(er_it.second,
                            std::multimap<BDKey,ParForInfo*>::value_type(m_bdkey,new_pfi));
    return *new_pfi;
}

FabArrayBase::ParForInfo const&
FabArrayBase::getParForInfo (const IntVect& stride, const IntVect& offset) const
{
    AMREX_ASSERT(getBDKey() == m_bdkey);
    auto er_it = m_TheParForCache.equal_range(m_bdkey);
    for (auto it = er_it.first; it != er_it.second; ++it) {
        if (it->second->m_bat        == boxArray().transformer() &&
            it->second->m_kind       == ParForInfo::Kind::strided &&
            it->second->m_stride     == stride &&
            it->second->m_offset     == offset)
        {
            return *(it->second);
        }
    }

    ParForInfo* new_pfi = new ParForInfo(*this, stride, offset);
    m_TheParForCache.insert(er_it.second,
                            std::multimap<BDKey,ParForInfo*>::value_type(m_bdkey,new_pfi));
    return *new_pfi;
}

FabArrayBase::ParForInfo const&
FabArrayBase::getParForInfoRedBlack () const
{
    AMREX_ASSERT(getBDKey() == m_bdkey);
    auto er_it = m_TheParForCache.equal_range(m_bdkey);
    for (auto it = er_it.first; it != er_it.second; ++it) {
        if (it->second->m_bat        == boxArray().transformer() &&
            it->second->m_kind       == ParForInfo::Kind::redblack)
        {
            return *(it->second);
        }
    }

    ParForInfo* new_pfi = new ParForInfo(*this, ParForInfo::RedBlack{});
    m_TheParForCache.insert(er_it.second,
                            std::multimap<BDKey,ParForInfo*>::value_type(m_bdkey,new_pfi));
    return *new_pfi;
}

FabArrayBase::ParForInfo const&
FabArrayBase::getParForInfo (IndexType typ, const IntVect& nghost) const
{
    // Same boxes as the untyped kind; share its cache entry.
    if (typ == boxArray().ixType()) { return getParForInfo(nghost); }

    AMREX_ASSERT(getBDKey() == m_bdkey);
    auto er_it = m_TheParForCache.equal_range(m_bdkey);
    for (auto it = er_it.first; it != er_it.second; ++it) {
        if (it->second->m_bat        == boxArray().transformer() &&
            it->second->m_kind       == ParForInfo::Kind::typed &&
            it->second->m_typ        == typ &&
            it->second->m_ng         == nghost)
        {
            return *(it->second);
        }
    }

    ParForInfo* new_pfi = new ParForInfo(*this, typ, nghost);
    m_TheParForCache.insert(er_it.second,
                            std::multimap<BDKey,ParForInfo*>::value_type(m_bdkey,new_pfi));
    return *new_pfi;
}

void
FabArrayBase::flushParForInfo (bool no_assertion) const
{
    amrex::ignore_unused(no_assertion);
    AMREX_ASSERT(no_assertion || getBDKey() == m_bdkey);
    auto er_it = m_TheParForCache.equal_range(m_bdkey);
    for (auto it = er_it.first; it != er_it.second; ++it) {
        delete it->second;
    }
    m_TheParForCache.erase(er_it.first, er_it.second);
}

void
FabArrayBase::flushParForCache ()
{
    for (auto it = m_TheParForCache.begin(); it != m_TheParForCache.end(); ++it) {
        delete it->second;
    }
    m_TheParForCache.clear();
}

#endif

std::uint64_t
FabArrayBase::getNextCommMetaDataId ()
{
    return comm_meta_data_id++;
}

/// \cond DOXYGEN_IGNORE
namespace detail {

    SingleChunkArena::SingleChunkArena (Arena* a_arena, std::size_t a_size)
        : m_dallocator(a_arena),
          m_root((char*)m_dallocator.alloc(a_size)),
          m_free(m_root),
          m_size(a_size)
    {}

    SingleChunkArena::~SingleChunkArena ()
    {
        if (m_root) {
#ifdef AMREX_USE_GPU
            if (!BackgroundThread::isWorkThread() && Gpu::inNoSyncRegion() &&
                !m_dallocator.arena()->isStreamOrderedArena()) {
                // Kernels that use the chunk may still be queued.
                Gpu::freeAsync(m_dallocator.arena(), m_root);
            } else
#endif
            {
                m_dallocator.free(m_root);
            }
        }
    }

    void* SingleChunkArena::alloc (std::size_t sz)
    {
        amrex::ignore_unused(m_size);
        auto* p = (void*)m_free;
        AMREX_ASSERT(sz <= m_size && ((m_free-m_root)+sz <= m_size));
        m_free += sz;
        return p;
    }

    void SingleChunkArena::free (void* /*pt*/) {}

#ifdef AMREX_USE_GPU
    // The chunk is released by the destructor.
    void SingleChunkArena::streamOrderedFree (void* /*pt*/, gpuStream_t /*stream*/) {}
#endif

    bool SingleChunkArena::isDeviceAccessible () const {
        return m_dallocator.arena()->isDeviceAccessible();
    }

    bool SingleChunkArena::isHostAccessible () const {
        return m_dallocator.arena()->isHostAccessible();
    }

    bool SingleChunkArena::isManaged () const {
        return m_dallocator.arena()->isManaged();
    }

    bool SingleChunkArena::isDevice () const {
        return m_dallocator.arena()->isDevice();
    }

    bool SingleChunkArena::isPinned () const {
        return m_dallocator.arena()->isPinned();
    }
}
/// \endcond

int nComp (FabArrayBase const& fa)
{
    return fa.nComp();
}

IntVect nGrowVect (FabArrayBase const& fa)
{
    return fa.nGrowVect();
}

BoxArray const& boxArray (FabArrayBase const& fa)
{
    return fa.boxArray();
}

DistributionMapping const& DistributionMap (FabArrayBase const& fa)
{
    return fa.DistributionMap();
}

}
