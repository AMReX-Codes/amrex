#ifndef AMREX_NONLOCAL_BC_H_
#include "AMReX_NonLocalBC.H"
#endif

#ifndef AMREX_NONLOCAL_BC_IMPL_H_
#define AMREX_NONLOCAL_BC_IMPL_H_
#include <AMReX_Config.H>
#include <AMReX_TypeTraits.H>

#include <algorithm>

namespace amrex::NonLocalBC {
struct Rotate90ClockWise {
    AMREX_GPU_HOST_DEVICE
    IntVect operator() (IntVect const& iv) const noexcept {
        return IntVect{AMREX_D_DECL(iv[1], -1-iv[0], iv[2])};
    }

    AMREX_GPU_HOST_DEVICE
    Dim3 operator() (Dim3 const& a) const noexcept {
        return Dim3{.x = a.y, .y = -1-a.x, .z = a.z};
    }

    Box operator() (Box const& box) const noexcept {
        return Box(operator()(IntVect{AMREX_D_DECL(box.bigEnd  (0),
                                                   box.smallEnd(1),
                                                   box.smallEnd(2))}),
                   operator()(IntVect{AMREX_D_DECL(box.smallEnd(0),
                                                   box.bigEnd  (1),
                                                   box.bigEnd  (2))}));
    }
};

struct Rotate90CounterClockWise {
    AMREX_GPU_HOST_DEVICE
    IntVect operator() (IntVect const& iv) const noexcept {
        return IntVect{AMREX_D_DECL(-1-iv[1], iv[0], iv[2])};
    }

    AMREX_GPU_HOST_DEVICE
    Dim3 operator() (Dim3 const& a) const noexcept {
        return Dim3{.x = -1-a.y, .y = a.x, .z = a.z};
    }

    Box operator() (Box const& box) const noexcept {
        return Box(operator()(IntVect{AMREX_D_DECL(box.smallEnd(0),
                                                   box.bigEnd  (1),
                                                   box.smallEnd(2))}),
                   operator()(IntVect{AMREX_D_DECL(box.bigEnd  (0),
                                                   box.smallEnd(1),
                                                   box.bigEnd  (2))}));
    }
};

struct Rotate90DstToSrc
{
    AMREX_GPU_HOST_DEVICE
    Dim3 operator() (Dim3 const& a) const noexcept {
        if (a.x < 0 && a.y < 0) { // lo-x/lo-y corner: 180 degree rotation
            return Dim3{.x = -1-a.x, .y = -1-a.y, .z = a.z};
        } else if (a.x < 0) {
            return Rotate90ClockWise()(a);
        } else {
            return Rotate90CounterClockWise()(a);
        }
    }
};

struct Rotate180Fn {
    int Ly;

    AMREX_GPU_HOST_DEVICE
    IntVect operator() (IntVect const& iv) const noexcept {
        return IntVect{AMREX_D_DECL(-1-iv[0], Ly-1-iv[1], iv[2])};
    }

    AMREX_GPU_HOST_DEVICE
    Dim3 operator() (Dim3 const& a) const noexcept {
        return Dim3{.x = -1-a.x, .y = Ly-1-a.y, .z = a.z};
    }

    Box operator() (Box const& box) const noexcept {
        return Box(operator()(IntVect{AMREX_D_DECL(box.bigEnd  (0),
                                                   box.bigEnd  (1),
                                                   box.smallEnd(2))}),
                   operator()(IntVect{AMREX_D_DECL(box.smallEnd(0),
                                                   box.smallEnd(1),
                                                   box.bigEnd  (2))}));
    }
};

struct PolarFn {
    int Lx, Ly;

    [[nodiscard]] AMREX_GPU_HOST_DEVICE
    int i_index (int i) const noexcept {
        return (i < Lx/2) ? -1-i : 2*Lx-1-i;
    }

    [[nodiscard]] AMREX_GPU_HOST_DEVICE
    int j_index (int j) const noexcept {
        return (j < Ly/2) ? j+Ly/2 : j-Ly/2;
    }

    [[nodiscard]] AMREX_GPU_HOST_DEVICE
    IntVect operator() (IntVect const& iv) const noexcept {
        return IntVect{AMREX_D_DECL(i_index(iv[0]), j_index(iv[1]), iv[2])};
    }

    [[nodiscard]] AMREX_GPU_HOST_DEVICE
    Dim3 operator() (Dim3 const& a) const noexcept {
        return Dim3{.x = i_index(a.x), .y = j_index(a.y), .z = a.z};
    }

    [[nodiscard]] Box operator() (Box const& box) const noexcept {
        return Box(operator()(IntVect{AMREX_D_DECL(box.bigEnd  (0),
                                                   box.smallEnd(1),
                                                   box.smallEnd(2))}),
                   operator()(IntVect{AMREX_D_DECL(box.smallEnd(0),
                                                   box.bigEnd  (1),
                                                   box.bigEnd  (2))}));
    }
};

struct PolarFn2 { // for the x-y corners
    int Lx, Ly;

    [[nodiscard]] AMREX_GPU_HOST_DEVICE
    int i_index (int i) const noexcept {
        return (i < Lx/2) ? -1-i : 2*Lx-1-i;
    }

    [[nodiscard]] AMREX_GPU_HOST_DEVICE
    int j_index (int j) const noexcept {
        if (j < 0) { // NOLINT
            return j+Ly/2;
        } else if (j >= Ly) { // NOLINT
            return j-Ly/2;
        } else if (j < Ly/2) {
            return j-Ly/2;
        } else {
            return j+Ly/2;
        }
    }

    [[nodiscard]] AMREX_GPU_HOST_DEVICE
    IntVect operator() (IntVect const& iv) const noexcept {
        return IntVect{AMREX_D_DECL(i_index(iv[0]), j_index(iv[1]), iv[2])};
    }

    [[nodiscard]] AMREX_GPU_HOST_DEVICE
    Dim3 operator() (Dim3 const& a) const noexcept {
        return Dim3{.x = i_index(a.x), .y = j_index(a.y), .z = a.z};
    }

    [[nodiscard]] Box operator() (Box const& box) const noexcept {
        return Box(operator()(IntVect{AMREX_D_DECL(box.bigEnd  (0),
                                                   box.smallEnd(1),
                                                   box.smallEnd(2))}),
                   operator()(IntVect{AMREX_D_DECL(box.smallEnd(0),
                                                   box.bigEnd  (1),
                                                   box.bigEnd  (2))}));
    }
};

//! \brief Perform the local copies from src to dest without doing any MPI communication.
//!
//! This function assumes that all destination and source boxes stored in the local copy comm tags
//! are related by the DTOS. If this is not the case the behaviour will at best be caught as an
//! assertion.
//!
//! \param[out] dest  The destination FabArray that will be filled with data.
//!
//! \param[in]  src   The source FabArray where data will be taken from.
//!
//! \param[in]  dcomp The first component at the destination.
//!
//! \param[in]  scomp The first component at the source.
//!
//! \param[in]  ncomp The number of components that will be copied.
//!
//! \param[in]  local_tags The vector of copy com tags that describes each local copy
//!                        transaction.
//!
//! \param[in]  dtos  The dest to source index mapping that will be used in the copy function.
//!
//! \param[in]  proj  A FAB projection that might transform the data.
//!
template <BaseFabType FAB, class DTOS, class Proj>
requires (IsCallableR<Dim3, DTOS, Dim3>::value && IsFabProjection<Proj, FAB>::value)
void
local_copy_cpu (FabArray<FAB>& dest, const FabArray<FAB>& src, int dcomp, int scomp, int ncomp,
                FabArrayBase::CopyComTagsContainer const& local_tags, DTOS const& dtos, Proj const& proj) noexcept
{
    const auto N_locs = static_cast<int>(local_tags.size());
    if (N_locs == 0) { return; }
#ifdef AMREX_USE_OMP
#pragma omp parallel for
#endif
    for (int itag = 0; itag < N_locs; ++itag) {
        const auto& tag = local_tags[itag];
        auto const& sfab =  src.const_array(tag.srcIndex);
        auto const& dfab = dest.array      (tag.dstIndex);
        auto const f = [=] (int i, int j, int k, int n) noexcept
        {
            Dim3 const di{.x = i, .y = j, .z = k};
            auto const si = dtos(di);
            dfab(i,j,k,dcomp+n) = detail::call_projection(proj, sfab, si, scomp+n, di);
        };
#ifdef AMREX_USE_OMP
        // The local tags are small tiles already.
        amrex::LoopConcurrentOnCpu(tag.dbox, ncomp, f);
#else
        auto const lo = amrex::lbound(tag.dbox);
        auto const hi = amrex::ubound(tag.dbox);
        // One tile, unless the DTOS asks for cache blocking.
        Dim3 ts = amrex::length(tag.dbox);
        if constexpr (requires { DTOS::CopyTileSize(); }) { ts = DTOS::CopyTileSize(); }
        for (int k0 = lo.z; k0 <= hi.z; k0 += ts.z) {
        for (int j0 = lo.y; j0 <= hi.y; j0 += ts.y) {
        for (int i0 = lo.x; i0 <= hi.x; i0 += ts.x) {
            Dim3 const tlo{.x = i0, .y = j0, .z = k0};
            Dim3 const thi{.x = std::min(i0+ts.x-1,hi.x),
                           .y = std::min(j0+ts.y-1,hi.y),
                           .z = std::min(k0+ts.z-1,hi.z)};
            amrex::LoopConcurrentOnCpu(tlo, thi, ncomp, f);
        }}}
#endif
    }
}

//! \brief Unpack the received data into the local FABs.
//!
//! This function assumes that all destination and source boxes stored in the local copy comm tags
//! are related by the DTOS. If this is not the case the behaviour will at best be caught as an
//! assertion.
template <BaseFabType FAB, class DTOS, class Proj>
requires (IsCallableR<Dim3, DTOS, Dim3>::value && IsFabProjection<Proj, FAB>::value)
void
unpack_recv_buffer_cpu (FabArray<FAB>& mf, int dcomp, int ncomp, Vector<char*> const& recv_data,
                        Vector<std::size_t> const& recv_size,
                        Vector<FabArrayBase::CopyComTagsContainer const*> const& recv_cctc,
                        DTOS const& dtos, Proj const& proj) noexcept
{
    amrex::ignore_unused(recv_size);

    const auto N_rcvs = static_cast<int>(recv_cctc.size());
    if (N_rcvs == 0) { return; }

    using T = typename FAB::value_type;
#ifdef AMREX_USE_OMP
    if (omp_get_max_threads() > 1) {
        // Threads share tags, not neighbor ranks, which are often fewer than threads.
        Vector<std::pair<const char*,FabArrayBase::CopyComTag const*>> tags;
        for (int ircv = 0; ircv < N_rcvs; ++ircv) {
            const char* dptr = recv_data[ircv];
            for (auto const& tag : *recv_cctc[ircv]) {
                tags.emplace_back(dptr, &tag);
                dptr += tag.sbox.numPts() * ncomp * sizeof(T);
                AMREX_ASSERT(dptr <= recv_data[ircv] + recv_size[ircv]);
            }
        }

        const auto N_tags = static_cast<int>(tags.size());
        // Small chunks keep threads on nearby boxes, which share cache lines.
        int const chunk = std::clamp(N_tags/omp_get_max_threads(), 1, 64);
#pragma omp parallel for schedule(static,chunk)
        for (int itag = 0; itag < N_tags; ++itag) {
            auto const& tag = *tags[itag].second;
            auto const& dfab = mf.array(tag.dstIndex);
            auto const& sfab = amrex::makeArray4((T const*)(tags[itag].first), tag.sbox, ncomp);
            auto const lo = amrex::lbound(tag.dbox);
            auto const hi = amrex::ubound(tag.dbox);
            // One tile, unless the DTOS asks for cache blocking.
            Dim3 ts = amrex::length(tag.dbox);
            if constexpr (requires { DTOS::CopyTileSize(); }) { ts = DTOS::CopyTileSize(); }
            for (int k0 = lo.z; k0 <= hi.z; k0 += ts.z) {
            for (int j0 = lo.y; j0 <= hi.y; j0 += ts.y) {
            for (int i0 = lo.x; i0 <= hi.x; i0 += ts.x) {
                Dim3 const tlo{.x = i0, .y = j0, .z = k0};
                Dim3 const thi{.x = std::min(i0+ts.x-1,hi.x),
                               .y = std::min(j0+ts.y-1,hi.y),
                               .z = std::min(k0+ts.z-1,hi.z)};
                amrex::LoopConcurrentOnCpu(tlo, thi, ncomp, [=](int i, int j, int k, int n) noexcept {
                    Dim3 const di{.x = i, .y = j, .z = k};
                    auto const si = dtos(di);
                    dfab(i, j, k, dcomp + n) = detail::call_projection(proj, sfab, si, n, di);
                });
            }}}
        }
        return;
    }
#endif

    for (int ircv = 0; ircv < N_rcvs; ++ircv) {
        const char* dptr = recv_data[ircv];
        auto const& cctc = *recv_cctc[ircv];
        for (auto const& tag : cctc) {
            auto const& dfab = mf.array(tag.dstIndex);
            auto const& sfab = amrex::makeArray4((T const*)(dptr), tag.sbox, ncomp);
            auto const lo = amrex::lbound(tag.dbox);
            auto const hi = amrex::ubound(tag.dbox);
            // One tile, unless the DTOS asks for cache blocking.
            Dim3 ts = amrex::length(tag.dbox);
            if constexpr (requires { DTOS::CopyTileSize(); }) { ts = DTOS::CopyTileSize(); }
            for (int k0 = lo.z; k0 <= hi.z; k0 += ts.z) {
            for (int j0 = lo.y; j0 <= hi.y; j0 += ts.y) {
            for (int i0 = lo.x; i0 <= hi.x; i0 += ts.x) {
                Dim3 const tlo{.x = i0, .y = j0, .z = k0};
                Dim3 const thi{.x = std::min(i0+ts.x-1,hi.x),
                               .y = std::min(j0+ts.y-1,hi.y),
                               .z = std::min(k0+ts.z-1,hi.z)};
                amrex::LoopConcurrentOnCpu(tlo, thi, ncomp, [=](int i, int j, int k, int n) noexcept {
                    Dim3 const di{.x = i, .y = j, .z = k};
                    auto const si = dtos(di);
                    dfab(i, j, k, dcomp + n) = detail::call_projection(proj, sfab, si, n, di);
                });
            }}}
            dptr += tag.sbox.numPts() * ncomp * sizeof(T);
            AMREX_ASSERT(dptr <= recv_data[ircv] + recv_size[ircv]);
        }
    }
}

#ifdef AMREX_USE_GPU
template <class T>
struct Array4Array4Box {
    Array4<T      > dfab;
    Array4<T const> sfab;
    Box dbox;

    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    Box const& box () const noexcept { return dbox; }
};

#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)
namespace detail {
// Copy for an index mapping whose source unit-stride direction is the
// destination direction w (y or z), not x. Each block moves a 32x32 tile of
// the destination (x,w) plane through shared memory, so both the reads and
// the writes are coalesced.
template <class T, class DTOS, class Proj>
void gpu_transpose_copy (Vector<Array4Array4Box<T> > const& tags, int dcomp, int scomp,
                         int ncomp, DTOS const& dtos, Proj const& proj)
{
    constexpr Dim3 e = DTOS::Inverse(Dim3{.x=1,.y=0,.z=0});
    static_assert(e.x == 0 && (e.y == 1 || e.z == 1), "src x must be dest y or z");
    constexpr bool wz = (e.z == 1);

    constexpr int tile = 32;
    constexpr int nty = 8;
    constexpr int nthreads = tile*nty;
    using TagType = Array4Array4Box<T>;

    int const ntags = tags.size();
    Vector<int> boff(ntags+1);
    Long nblocks = 0;
    for (int i = 0; i < ntags; ++i) {
        boff[i] = static_cast<int>(nblocks);
        auto const len = amrex::length(tags[i].dbox);
        int const lw = wz ? len.z : len.y;
        int const lo3 = wz ? len.y : len.z;
        nblocks += Long((len.x+tile-1)/tile) * lo3 * ((lw+tile-1)/tile);
    }
    boff[ntags] = static_cast<int>(nblocks);
    AMREX_ALWAYS_ASSERT(nblocks < Long(std::numeric_limits<int>::max()));
    if (nblocks == 0) { return; }

    std::size_t const sz_tags = ntags*sizeof(TagType);
    std::size_t const off_boff = Arena::align(sz_tags);
    std::size_t const sz_tot = off_boff + (ntags+1)*sizeof(int);
    auto* h_buf = (char*)The_Pinned_Arena()->alloc(sz_tot);
    auto* d_buf = (char*)The_Arena()->alloc(sz_tot);
    std::memcpy(h_buf, tags.data(), sz_tags);
    std::memcpy(h_buf+off_boff, boff.data(), (ntags+1)*sizeof(int));
    Gpu::htod_memcpy_async(d_buf, h_buf, sz_tot);
    auto const* d_tags = reinterpret_cast<TagType const*>(d_buf);
    auto const* d_boff = reinterpret_cast<int const*>(d_buf+off_boff);

    amrex::launch<nthreads>(static_cast<int>(nblocks), Gpu::gpuStream(),
    [=] AMREX_GPU_DEVICE () noexcept
    {
        alignas(T) __shared__ char sm_buf[sizeof(T)*tile*(tile+1)];
        T* sm = reinterpret_cast<T*>(sm_buf);

        int const ib = blockIdx.x;
        int const itag = amrex::bisect(d_boff, 0, ntags, ib);
        auto const& tag = d_tags[itag];
        auto const lo = amrex::lbound(tag.dbox);
        auto const len = amrex::length(tag.dbox);
        int const low = wz ? lo.z : lo.y;
        int const lw = wz ? len.z : len.y;
        int const lo3 = wz ? lo.y : lo.z;
        int const nbx = (len.x+tile-1)/tile;
        int const nbw = (lw+tile-1)/tile;
        int r = ib - d_boff[itag];
        int const x0 = lo.x + (r % nbx)*tile;
        r /= nbx;
        int const w0 = low + (r % nbw)*tile;
        int const o = lo3 + r / nbw;
        int const nx = amrex::min(tile, lo.x+len.x-x0);
        int const nw = amrex::min(tile, low+lw-w0);
        int const tx = threadIdx.x % tile;
        int const ty = threadIdx.x / tile;
        auto dindex = [=] (int x, int w) {
            return wz ? Dim3{.x = x, .y = o, .z = w} : Dim3{.x = x, .y = w, .z = o};
        };

        for (int n = 0; n < ncomp; ++n) {
            if (n > 0) { __syncthreads(); }
            if (tx < nw) { // neighboring threads read along src x
                for (int ix = ty; ix < nx; ix += nty) {
                    Dim3 const di = dindex(x0+ix, w0+tx);
                    sm[ix*(tile+1)+tx] = call_projection(proj, tag.sfab, dtos(di), scomp+n, di);
                }
            }
            __syncthreads();
            if (tx < nx) { // neighboring threads write along dest x
                for (int iw = ty; iw < nw; iw += nty) {
                    Dim3 const di = dindex(x0+tx, w0+iw);
                    tag.dfab(di.x, di.y, di.z, dcomp+n) = sm[tx*(tile+1)+iw];
                }
            }
        }
    });

    Gpu::freeAsync(The_Pinned_Arena(), h_buf);
    Gpu::freeAsync(The_Arena(), d_buf);
}
}
#endif

template <BaseFabType FAB, class DTOS, class Proj>
requires (IsCallableR<Dim3, DTOS, Dim3>::value && IsFabProjection<Proj, FAB>::value)
void
local_copy_gpu (FabArray<FAB>& dest, const FabArray<FAB>& src, int dcomp, int scomp, int ncomp,
                FabArrayBase::CopyComTagsContainer const& local_tags, DTOS const& dtos, Proj const& proj) noexcept
{
    int N_locs = local_tags.size();
    if (N_locs == 0) { return; }

    using T = typename FAB::value_type;
    Vector<Array4Array4Box<T> > loc_copy_tags;
    loc_copy_tags.reserve(N_locs);
    for (auto const& tag : local_tags) {
        loc_copy_tags.push_back(Array4Array4Box<T>{.dfab = dest.array(tag.dstIndex),
                                                   .sfab = src.const_array(tag.srcIndex),
                                                   .dbox = tag.dbox});
    }

#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)
    if constexpr (requires { DTOS::GpuCopyTranspose(); }) {
        detail::gpu_transpose_copy(loc_copy_tags, dcomp, scomp, ncomp, dtos, proj);
    } else
#endif
    {
        ParallelFor(loc_copy_tags, ncomp, [=] AMREX_GPU_DEVICE (int i, int j, int k, int n,
                                                                Array4Array4Box<T> const& tag) noexcept
        {
            Dim3 const di{.x = i, .y = j, .z = k};
            auto const si = dtos(di);
            tag.dfab(i,j,k,dcomp+n) = detail::call_projection(proj, tag.sfab, si, scomp+n, di);
        });
    }
    Gpu::streamSyncUnlessNoSync();
}

template <BaseFabType FAB, class DTOS, class Proj>
requires (IsCallableR<Dim3, DTOS, Dim3>::value && IsFabProjection<Proj, FAB>::value)
void
unpack_recv_buffer_gpu (FabArray<FAB>& mf, int scomp, int ncomp,
                        Vector<char*> const& recv_data,
                        Vector<std::size_t> const& recv_size,
                        Vector<FabArrayBase::CopyComTagsContainer const*> const& recv_cctc,
                        DTOS const& dtos, Proj const& proj)
{
    amrex::ignore_unused(recv_size);

    const int N_rcvs = recv_cctc.size();
    if (N_rcvs == 0) { return; }

    char* pbuffer = recv_data[0];
#if 0
    std::size_t szbuffer = 0;
    // For linear solver test on summit, this is slower than writing to
    // pinned memory directly on device.
    if (not ParallelDescriptor::UseGpuAwareMpi()) {
        // Memory in recv_data is pinned.
        szbuffer = (recv_data[N_rcvs-1]-recv_data[0]) + recv_size[N_rcvs-1];
        pbuffer = (char*)The_Arena()->alloc(szbuffer);
        Gpu::copyAsync(Gpu::hostToDevice,recv_data[0],recv_data[0]+szbuffer,pbuffer);
        Gpu::streamSynchronize();
    }
#endif

    using T = typename FAB::value_type;
    using TagType = Array4Array4Box<T>;
    Vector<TagType> tags;
    tags.reserve(N_rcvs);

    for (int k = 0; k < N_rcvs; ++k)
    {
        std::ptrdiff_t offset = recv_data[k]-recv_data[0];
        const char* dptr = pbuffer + offset;
        auto const& cctc = *recv_cctc[k];
        for (auto const& tag : cctc)
        {
            tags.emplace_back(TagType{mf.array(tag.dstIndex),
                                      amrex::makeArray4((T const*)dptr, tag.sbox, ncomp),
                                      tag.dbox});
            dptr += tag.dbox.numPts() * ncomp * sizeof(T);
            BL_ASSERT(dptr <= pbuffer + offset + recv_size[k]);
        }
    }

#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)
    if constexpr (requires { DTOS::GpuCopyTranspose(); }) {
        detail::gpu_transpose_copy(tags, scomp, 0, ncomp, dtos, proj);
    } else
#endif
    {
        ParallelFor(tags, ncomp, [=] AMREX_GPU_DEVICE (int i, int j, int k, int n,
                                                       Array4Array4Box<T> const& tag) noexcept
        {
            Dim3 const di{.x = i, .y = j, .z = k};
            auto const si = dtos(di);
            tag.dfab(i,j,k,scomp+n) = detail::call_projection(proj, tag.sfab, si, n, di);
        });
    }

    // In a no-sync region the caller frees the recv buffer in stream order.
    Gpu::streamSyncUnlessNoSync();

    if (pbuffer != recv_data[0]) {
        The_Arena()->free(pbuffer);
    }
}
#endif

template <typename DTOS>
requires (IsIndexMapping<DTOS>::value)
MultiBlockCommMetaData::MultiBlockCommMetaData (const FabArrayBase& dst, const Box& dstbox, const FabArrayBase& src,
                                                const IntVect& ngrow, DTOS const& dtos)
    : MultiBlockCommMetaData(dst.boxArray(), dst.DistributionMap(), dstbox, src.boxArray(),
                                src.DistributionMap(), ngrow, dtos) {}

template <typename DTOS>
requires (IsIndexMapping<DTOS>::value)
MultiBlockCommMetaData::MultiBlockCommMetaData (const BoxArray& dstba, const DistributionMapping& dstdm,
                                                const Box& dstbox, const BoxArray& srcba,
                                                const DistributionMapping& srcdm, const IntVect& ngrow, DTOS const& dtos)
{
    define(dstba, dstdm, dstbox, srcba, srcdm, ngrow, dtos);
}

/// \cond DOXYGEN_IGNORE
namespace detail {
    // Sort the tags of each process by source and destination box.
    void sort_tags (FabArrayBase::MapOfCopyComTagContainers& tags);

    // Send tags of MultiBlockCommMetaData for a monotone index mapping, from
    // the source boxes this process owns. The destination boxes are found
    // with the inverse image of the source box. Not part of define, which
    // must stay small to be optimized well.
    template <typename DTOS>
    void multiblock_send_tags (FabArrayBase::MapOfCopyComTagContainers& snd_tags,
                               const BoxArray& dstba, const DistributionMapping& dstdm, const Box& dstbox,
                               const BoxArray& srcba, const DistributionMapping& srcdm, const IntVect& ngrow,
                               DTOS const& dtos)
    {
        const int myproc = ParallelDescriptor::MyProc();
        auto const& dst_owners = dstdm.ProcessorMap();
        if (std::all_of(dst_owners.begin(), dst_owners.end(), [=] (int p) { return p == myproc; })) {
            return; // nothing to send
        }
        std::vector<std::pair<int, Box>> isects;
        for (int k = 0, N = static_cast<int>(srcba.size()); k < N; ++k) {
            if (srcdm[k] != myproc) {
                continue;
            }
            const Box src_gbox = grow(srcba[k], ngrow);
            const Box src_gbox_mapped_in_dst = InverseImage(dtos, src_gbox).setType(dstba.ixType()) & dstbox;
            if (src_gbox_mapped_in_dst.isEmpty()) {
                continue;
            }
            dstba.intersections(src_gbox_mapped_in_dst, isects, false, ngrow);
            for (auto const& isect : isects) {
                const int i = isect.first;
                const int dest_owner = dstdm[i];
                if (dest_owner == myproc) {
                    continue;
                }
                const Box partial_dstbox = grow(dstba[i], ngrow) & dstbox;
                const Box src_box = Image(dtos, partial_dstbox).setType(srcba.ixType()) & src_gbox;
                if (src_box.ok()) {
                    const Box inverse_image = InverseImage(dtos, src_box).setType(dstba.ixType());
                    if ((inverse_image & partial_dstbox).ok()) {
                        snd_tags[dest_owner].emplace_back(inverse_image, src_box, i, k);
                    }
                }
            }
        }
    }
}
/// \endcond

template <typename DTOS>
requires (IsIndexMapping<DTOS>::value)
void
MultiBlockCommMetaData::define (const BoxArray& dstba, const DistributionMapping& dstdm, const Box& dstbox,
                                const BoxArray& srcba, const DistributionMapping& srcdm, const IntVect& ngrow,
                                DTOS const& dtos)
{
    m_LocTags = std::make_unique<FabArrayBase::CopyComTagsContainer>();
    m_SndTags = std::make_unique<FabArrayBase::MapOfCopyComTagContainers>();
    m_RcvTags = std::make_unique<FabArrayBase::MapOfCopyComTagContainers>();
    const int myproc = ParallelDescriptor::MyProc();
    // For a monotone index mapping, a process loops over its own destination
    // boxes only, and finds its send tags from its own source boxes below.
    constexpr bool own_boxes_only = IsMonotoneIndexMapping<DTOS>::value;
    for (int i = 0, N = static_cast<int>(dstba.size()); i < N; ++i) {
        const int dest_owner = dstdm[i];
        if (own_boxes_only && dest_owner != myproc) {
            continue;
        }
        const Box partial_dstbox = grow(dstba[i], ngrow) & dstbox;
        if (partial_dstbox.isEmpty()) {
            continue;
        }
        const Box partial_dstbox_mapped_in_src = Image(dtos, partial_dstbox).setType(srcba.ixType());
        enum { not_first_only = 0, first_only = 1 };
        std::vector<std::pair<int, Box>> boxes_from_src =
            srcba.intersections(partial_dstbox_mapped_in_src, not_first_only, ngrow);
        for (std::pair<int, Box> counted_box : boxes_from_src) {
            const int k = counted_box.first;
            const Box src_box = counted_box.second;
            AMREX_ASSERT(k < srcba.size());
            const int src_owner = srcdm[k];
            if (dest_owner == myproc || src_owner == myproc) {
                if (src_owner == dest_owner) {
                    const BoxList tilelist(src_box, FabArrayBase::comm_tile_size);
                    for (const Box& tilebox : tilelist) {
                        const Box inverse_image = InverseImage(dtos, tilebox).setType(dstba.ixType());
                        if ((inverse_image & partial_dstbox).ok()) {
                            m_LocTags->emplace_back(inverse_image, tilebox, i, k);
                        }
                    }
                } else {
                    const Box inverse_image = InverseImage(dtos, src_box).setType(dstba.ixType());
                    if ((inverse_image & partial_dstbox).ok()) {
                        FabArrayBase::CopyComTagsContainer& copy_tags =
                            (src_owner == myproc) ? (*m_SndTags)[dest_owner]
                                                    : (*m_RcvTags)[src_owner];
                        copy_tags.emplace_back(inverse_image, src_box, i, k);
                    }
                }
            }
        }
    }

    if constexpr (IsMonotoneIndexMapping<DTOS>::value) {
        detail::multiblock_send_tags(*m_SndTags, dstba, dstdm, dstbox, srcba, srcdm, ngrow, dtos);
        // Send and receive tags are found in different orders.
        detail::sort_tags(*m_SndTags);
        detail::sort_tags(*m_RcvTags);
    }
}

template <BaseFabType FAB, class DTOS, class Proj>
#ifdef AMREX_USE_MPI
[[nodiscard]]
#endif
CommHandler
Comm_nowait (FabArray<FAB>& mf, int scomp, int ncomp, FabArrayBase::CommMetaData const& cmd,
             DTOS const& dtos, Proj const& proj)
{
    // Received data is indexed from 0, but local data from scomp.
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE((std::is_same_v<Proj,Identity>) ||
                                     (std::is_same_v<Proj,MapComponents<Identity>>) || scomp == 0,
                                     "NonLocalBC: scomp must be 0 unless the projection is Identity");

#ifdef AMREX_USE_GPU
    // In a no-sync region, the host copies below wait for GPU work still
    // using the data.
    if (Gpu::notInLaunchRegion() && Gpu::inNoSyncRegion()) { Gpu::streamSynchronizeAll(); }
#endif

    // No host wait for the local work. That is left to Comm_finish.
    [[maybe_unused]] Gpu::StreamOrderedRegion ordered{};

#ifdef AMREX_USE_MPI
    if (ParallelContext::NProcsSub() == 1)
#endif
    {
        if (cmd.m_LocTags->empty()) { return CommHandler{}; }
#ifdef AMREX_USE_GPU
        if (Gpu::inLaunchRegion()) {
            local_copy_gpu(mf, mf, scomp, scomp, ncomp, *cmd.m_LocTags, dtos, proj);
        } else
#endif
        {
            local_copy_cpu(mf, mf, scomp, scomp, ncomp, *cmd.m_LocTags, dtos, proj);
        }
        return CommHandler{};
    }

#ifdef AMREX_USE_MPI
    //
    // Do this before prematurely exiting if running in parallel.
    // Otherwise sequence numbers will not match across MPI processes.
    //
    int SeqNum = ParallelDescriptor::SeqNum();

    const auto N_locs = cmd.m_LocTags->size();
    const auto N_rcvs = cmd.m_RcvTags->size();
    const auto N_snds = cmd.m_SndTags->size();

    if (N_locs == 0 && N_rcvs == 0 && N_snds == 0) {
        // No work to do.
        return CommHandler{};
    }

    CommHandler handler{};
    handler.mpi_tag = SeqNum;

    if (N_rcvs > 0) {
        handler.recv.the_data = FabArray<FAB>::PostRcvs(*cmd.m_RcvTags, handler.recv.data, handler.recv.size,
                                            handler.recv.rank, handler.recv.request, ncomp, SeqNum);
    }

    if (N_snds > 0) {
        handler.send.the_data =
            FabArray<FAB>::PrepareSendBuffers(*cmd.m_SndTags, handler.send.data, handler.send.size,
                                  handler.send.rank, handler.send.request, handler.send.cctc, ncomp);
        handler.send.id = FabArrayBase::getNextCommMetaDataId();

#ifdef AMREX_USE_GPU
        if (Gpu::inLaunchRegion()) {
            FabArray<FAB>::pack_send_buffer_gpu(mf, scomp, ncomp, handler.send.data,
                                                handler.send.size, handler.send.cctc, handler.send.id);
        } else
#endif
        {
            FabArray<FAB>::pack_send_buffer_cpu(mf, scomp, ncomp, handler.send.data,
                                                handler.send.size, handler.send.cctc);
        }

        FabArray<FAB>::PostSnds(handler.send.data, handler.send.size, handler.send.rank, handler.send.request, SeqNum);
    }

    if (N_locs > 0)
    {
#ifdef AMREX_USE_GPU
        if (Gpu::inLaunchRegion()) {
            local_copy_gpu(mf, mf, scomp, scomp, ncomp, *cmd.m_LocTags, dtos, proj);
        } else
#endif
        {
            local_copy_cpu(mf, mf, scomp, scomp, ncomp, *cmd.m_LocTags, dtos, proj);
        }
    }

    return handler;
#endif
}

template <BaseFabType FAB, class DTOS, class Proj>
void
Comm_finish (FabArray<FAB>& mf, int scomp, int ncomp, FabArrayBase::CommMetaData const& cmd,
             CommHandler handler, DTOS const& dtos, Proj const& proj)
{
    // Return without waiting if there is nothing to do.
    if ((!cmd.m_LocTags || cmd.m_LocTags->empty()) &&
        (!cmd.m_RcvTags || cmd.m_RcvTags->empty()) &&
        (!cmd.m_SndTags || cmd.m_SndTags->empty())) { return; }

    // This also waits for the local work of Comm_nowait.
    [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};

#ifdef AMREX_USE_MPI
    if (ParallelContext::NProcsSub() == 1) { return; }

    const auto N_rcvs = static_cast<int>(cmd.m_RcvTags->size());
    if (N_rcvs > 0)
    {
        handler.recv.cctc.resize(N_rcvs, nullptr);
        for (int k = 0; k < N_rcvs; ++k) {
            auto const& cctc = cmd.m_RcvTags->at(handler.recv.rank[k]);
            handler.recv.cctc[k] = &cctc;
        }
        handler.recv.stats.resize(handler.recv.request.size());
        ParallelDescriptor::Waitall(handler.recv.request, handler.recv.stats);
#ifdef AMREX_DEBUG
        if (!CheckRcvStats(handler.recv.stats, handler.recv.size, handler.mpi_tag)) {
            amrex::Abort("NonLocalBC::Comm_finish failed with wrong message size");
        }
#endif

#ifdef AMREX_USE_GPU
        if (Gpu::inLaunchRegion())
        {
            unpack_recv_buffer_gpu(mf, scomp, ncomp, handler.recv.data,
                                   handler.recv.size, handler.recv.cctc, dtos, proj);
        } else
#endif
        {
            unpack_recv_buffer_cpu(mf, scomp, ncomp, handler.recv.data,
                                   handler.recv.size, handler.recv.cctc, dtos, proj);
        }
        // The unpack kernel may still read the buffer.
        Gpu::freeAsync(The_Comms_Arena(), handler.recv.the_data.release());
    }

    if ( ! cmd.m_SndTags->empty() ) {
        handler.send.stats.resize(handler.send.request.size());
        ParallelDescriptor::Waitall(handler.send.request, handler.send.stats);
    }
#else
    amrex::ignore_unused(mf, scomp, ncomp, cmd, handler, dtos, proj);
#endif
}

template <BaseFabType FAB>
void
Rotate90 (FabArray<FAB>& mf, int scomp, int ncomp, IntVect const& nghost, Box const& domain)
{
    BL_PROFILE("Rotate90");

    AMREX_ASSERT(domain.cellCentered());
    AMREX_ASSERT(domain.smallEnd() == 0);
    AMREX_ASSERT(domain.length(0) == domain.length(1));
    AMREX_ASSERT(mf.is_cell_centered());
    AMREX_ASSERT(scomp < mf.nComp() && scomp+ncomp <= mf.nComp());
    AMREX_ASSERT(nghost.allLE(mf.nGrowVect()) && nghost[0] == nghost[1]);

    if (nghost[0] <= 0) { return; }

    const FabArrayBase::RB90& TheRB90 = mf.getRB90(nghost, domain);

    auto handler = Comm_nowait(mf, scomp, ncomp, TheRB90,Rotate90DstToSrc{},
                               Identity{});

    Comm_finish(mf, scomp, ncomp, TheRB90, std::move(handler), Rotate90DstToSrc{},
                Identity{});
}

template <BaseFabType FAB>
void
Rotate90 (FabArray<FAB>& mf, Box const& domain)
{
    Rotate90(mf, 0, mf.nComp(), mf.nGrowVect(), domain);
}

template <BaseFabType FAB>
void
Rotate180 (FabArray<FAB>& mf, int scomp, int ncomp, IntVect const& nghost, Box const& domain)
{
    BL_PROFILE("Rotate180");

    AMREX_ASSERT(domain.cellCentered());
    AMREX_ASSERT(domain.smallEnd() == 0);
    AMREX_ASSERT(domain.length(1) % 2 == 0);
    AMREX_ASSERT(mf.is_cell_centered());
    AMREX_ASSERT(scomp < mf.nComp() && scomp+ncomp <= mf.nComp());
    AMREX_ASSERT(nghost.allLE(mf.nGrowVect()));

    if (nghost[0] <= 0) { return; }

    const FabArrayBase::RB180& TheRB180 = mf.getRB180(nghost, domain);

    auto handler = Comm_nowait(mf, scomp, ncomp, TheRB180,
                               Rotate180Fn{domain.length(1)}, Identity{});

    Comm_finish(mf, scomp, ncomp, TheRB180, std::move(handler),
                Rotate180Fn{domain.length(1)}, Identity{});
}

template <BaseFabType FAB>
void
Rotate180 (FabArray<FAB>& mf, Box const& domain)
{
    Rotate180(mf, 0, mf.nComp(), mf.nGrowVect(), domain);
}

template <BaseFabType FAB>
void
FillPolar (FabArray<FAB>& mf, int scomp, int ncomp, IntVect const& nghost, Box const& domain)
{
    BL_PROFILE("FillPolar");

    AMREX_ASSERT(domain.cellCentered());
    AMREX_ASSERT(domain.smallEnd() == 0);
    AMREX_ASSERT(domain.length(1) % 2 == 0);
    AMREX_ASSERT(mf.is_cell_centered());
    AMREX_ASSERT(scomp < mf.nComp() && scomp+ncomp <= mf.nComp());
    AMREX_ASSERT(nghost.allLE(mf.nGrowVect()));

    if (nghost[0] <= 0) { return; }

    const FabArrayBase::PolarB& ThePolarB = mf.getPolarB(nghost, domain);

    auto handler = Comm_nowait(mf, scomp, ncomp, ThePolarB,
                               PolarFn{.Lx = domain.length(0), .Ly = domain.length(1)},
                               Identity{});

    Comm_finish(mf, scomp, ncomp, ThePolarB, std::move(handler),
                PolarFn{.Lx = domain.length(0), .Ly = domain.length(1)}, Identity{});
}

template <BaseFabType FAB>
void
FillPolar (FabArray<FAB>& mf, Box const& domain)
{
    FillPolar(mf, 0, mf.nComp(), mf.nGrowVect(), domain);
}

template <BaseFabType FAB, typename DTOS, typename Proj>
requires (IsCallableR<Dim3,DTOS,Dim3>::value && IsFabProjection<Proj,FAB>::value)
CommHandler
FillBoundary_nowait (FabArray<FAB>& mf, const FabArrayBase::CommMetaData& cmd,
                     int scomp, int ncomp, DTOS const& dtos, Proj const& proj)
{
    BL_PROFILE("FillBoundary_nowait(cmd)");
    AMREX_ASSERT(scomp < mf.nComp() && scomp+ncomp <= mf.nComp());
    return Comm_nowait(mf, scomp, ncomp, cmd, dtos, proj);
}

template <BaseFabType FAB, typename DTOS, typename Proj>
requires (IsCallableR<Dim3,DTOS,Dim3>::value && IsFabProjection<Proj,FAB>::value)
void
FillBoundary_finish (CommHandler handler,
                     FabArray<FAB>& mf, const FabArrayBase::CommMetaData& cmd,
                     int scomp, int ncomp, DTOS const& dtos, Proj const& proj)
{
    BL_PROFILE("FillBoundary_finish(cmd)");
    Comm_finish(mf, scomp, ncomp, cmd, std::move(handler), dtos, proj);
}

template <typename DTOS>
Vector<std::pair<Box,Box>>
get_src_dst_boxes (DTOS const& dtos, Box const& dstbox, Box const& domain)
{
    Vector<std::pair<Box,Box>> r;
    IntVect mapped_smallend(dtos(amrex::lbound(dstbox)));
    IntVect mapped_bigend  (dtos(amrex::ubound(dstbox)));
    if (!domain.contains(mapped_smallend) || !domain.contains(mapped_bigend)) {
        return r;
    }

    auto sign = dtos.sign(amrex::lbound(dstbox));
    auto perm = dtos.permutation(amrex::lbound(dstbox));
    auto dtype = dstbox.type();
    IntVect stype{AMREX_D_DECL(dtype[perm[0]],
                               dtype[perm[1]],
                               dtype[perm[2]])};
    Array<Array<std::pair<int,int>,2>,AMREX_SPACEDIM> ends;
    Array<Array<std::pair<int,int>,2>,AMREX_SPACEDIM> dst_ends;
    Array<int,AMREX_SPACEDIM> nboxes;
    for (int ddim = 0; ddim < AMREX_SPACEDIM; ++ddim) {
        int sdim = perm[ddim];
        auto mm = std::minmax(mapped_smallend[sdim],mapped_bigend[sdim]);
        if (((sign[ddim] > 0) && (mapped_smallend[sdim] <= mapped_bigend[sdim])) ||
            ((sign[ddim] < 0) && (mapped_bigend[sdim] <= mapped_smallend[sdim])))
        {
            nboxes[sdim] = 1;
            ends[sdim][0] = mm;
            dst_ends[ddim][0] = std::make_pair(dstbox.smallEnd(ddim),
                                               dstbox.bigEnd(ddim));
        } else {
            nboxes[sdim] = 2;
            ends[sdim][0].first  = domain.smallEnd(sdim);
            ends[sdim][0].second = mm.first;
            ends[sdim][1].first  = mm.second;
            ends[sdim][1].second = domain.bigEnd(sdim);
            int n0 = ends[sdim][0].second - ends[sdim][0].first;
            int n1 = ends[sdim][1].second - ends[sdim][1].first;
            if (mm.first == mapped_smallend[sdim]) {
                dst_ends[ddim][0] = std::make_pair(dstbox.smallEnd(ddim),
                                                   dstbox.smallEnd(ddim)+n0);
                dst_ends[ddim][1] = std::make_pair(dstbox.bigEnd(ddim)-n1,
                                                   dstbox.bigEnd(ddim));
            } else {
                dst_ends[ddim][0] = std::make_pair(dstbox.bigEnd(ddim)-n0,
                                                   dstbox.bigEnd(ddim));
                dst_ends[ddim][1] = std::make_pair(dstbox.smallEnd(ddim),
                                                   dstbox.smallEnd(ddim)+n1);
            }
        }
    }

    r.reserve(AMREX_D_TERM(nboxes[0],*nboxes[1],*nboxes[2]));

#if (AMREX_SPACEDIM == 3)
    for (int kbox = 0; kbox < nboxes[2]; ++kbox) {
#endif
#if (AMREX_SPACEDIM >=2 )
    for (int jbox = 0; jbox < nboxes[1]; ++jbox) {
#endif
    for (int ibox = 0; ibox < nboxes[0]; ++ibox)
    {
        IntVect siv(AMREX_D_DECL(ibox,jbox,kbox));
        IntVect div(AMREX_D_DECL(siv[perm[0]],siv[perm[1]],siv[perm[2]]));
        r.emplace_back(Box(IntVect(AMREX_D_DECL(ends[0][ibox].first,
                                                ends[1][jbox].first,
                                                ends[2][kbox].first)),
                           IntVect(AMREX_D_DECL(ends[0][ibox].second,
                                                ends[1][jbox].second,
                                                ends[2][kbox].second)),
                           stype),
                       Box(IntVect(AMREX_D_DECL(dst_ends[0][div[0]].first,
                                                dst_ends[1][div[1]].first,
                                                dst_ends[2][div[2]].first)),
                           IntVect(AMREX_D_DECL(dst_ends[0][div[0]].second,
                                                dst_ends[1][div[1]].second,
                                                dst_ends[2][div[2]].second)),
                           dtype));
    AMREX_D_TERM(},},})

    return r;
}

template <typename DTOS>
Box get_dst_subbox (DTOS const& dtos, std::pair<Box,Box> const& sdboxes,
                    Box const& srcsubbox)
{
    Box const& srcbox = sdboxes.first;
    Box const& dstbox = sdboxes.second;
    if (srcbox == srcsubbox) {
        return dstbox;
    } else {
        auto sign = dtos.sign(amrex::lbound(dstbox));
        auto perm = dtos.permutation(amrex::lbound(dstbox));
        Box dstsubbox = dstbox;
        for (int ddim = 0; ddim < AMREX_SPACEDIM; ++ddim) {
            int sdim = perm[ddim];
            if (sign[ddim] > 0) {
                dstsubbox.growLo(ddim, srcbox.smallEnd(sdim)-srcsubbox.smallEnd(sdim));
                dstsubbox.growHi(ddim, srcsubbox.bigEnd(sdim)-srcbox.bigEnd(sdim));
            } else {
                dstsubbox.growLo(ddim, srcsubbox.bigEnd(sdim)-srcbox.bigEnd(sdim));
                dstsubbox.growHi(ddim, srcbox.smallEnd(sdim)-srcsubbox.smallEnd(sdim));
            }
        }
        return dstsubbox;
    }
}

/// \cond DOXYGEN_IGNORE
namespace detail {
    void split_boxes (BoxList& bl, Box const& domain);
}
/// \endcond

template <BaseFabType FAB, typename DTOS>
requires (IsCallableR<Dim3,DTOS,Dim3>::value)
FabArrayBase::CommMetaData
makeFillBoundaryMetaData (FabArray<FAB>& mf, IntVect const& nghost,
                          Geometry const& geom, DTOS const& dtos)
{
    FabArrayBase::CommMetaData cmd;
    cmd.m_LocTags = std::make_unique<FabArrayBase::CopyComTagsContainer>();
    cmd.m_SndTags = std::make_unique<FabArrayBase::MapOfCopyComTagContainers>();
    cmd.m_RcvTags = std::make_unique<FabArrayBase::MapOfCopyComTagContainers>();

    // Normal FillBoundary part
    mf.define_fb_metadata(cmd, nghost, false, geom.periodicity(), false);

    BoxArray const& ba = mf.boxArray();
    DistributionMapping const& dm = mf.DistributionMap();
    Box dombox = amrex::convert(geom.Domain(), ba.ixType());
    Box pdombox = amrex::convert(geom.growPeriodicDomain(nghost), ba.ixType());

    const int myproc = ParallelDescriptor::MyProc();
    const auto nboxes = static_cast<int>(ba.size());
    std::vector<std::pair<int,Box> > isects;

    for (int i = 0; i < nboxes; ++i) {
        Box const& gbx = amrex::grow(ba[i], nghost);
        BoxList bl = amrex::boxDiff(gbx, pdombox);
        if (bl.isEmpty()) { continue; }

        detail::split_boxes(bl, dombox);

        const int dst_owner = dm[i];
        for (auto const& dst_box : bl) {
            auto const& src_dst_boxes = get_src_dst_boxes(dtos, dst_box, dombox);
            for (auto const& sd_box_pair : src_dst_boxes) {
                ba.intersections(sd_box_pair.first, isects);
                for (auto const& is : isects) {
                    int const     k = is.first;
                    Box const src_b = is.second;
                    int const src_owner = dm[k];
                    if (dst_owner == myproc || src_owner == myproc) {
                        Box const& dst_b = get_dst_subbox(dtos, sd_box_pair, src_b);
                        if (src_owner == dst_owner) {
                            cmd.m_LocTags->emplace_back(dst_b, src_b, i, k);
                        } else {
                            auto& tags = (dst_owner == myproc) ?
                                (*cmd.m_RcvTags)[src_owner] :
                                (*cmd.m_SndTags)[dst_owner];
                            tags.emplace_back(dst_b, src_b, i, k);
                        }
                    }
                }
            }
        }
    }

    return cmd;
}

struct SphThetaPhiRIndexMapping
{
    SphThetaPhiRIndexMapping (Box const& a_domain)
        : nx(a_domain.length(0)),
          ny(a_domain.length(1)),
          nz(a_domain.length(2))
    {
        AMREX_ASSERT(a_domain.smallEnd() == 0);
    }

    [[nodiscard]] AMREX_GPU_HOST_DEVICE
    Dim3 operator() (Dim3 const& ijk) const noexcept
    {
        const int i = ijk.x;
        const int j = ijk.y;
        const int k = ijk.z;
        bool ilo = i < 0;
        bool ihi = i >= nx;
        bool imd = i >= 0 && i < nx;
        bool jlo = j < 0;
        bool jhi = j >= ny;
        bool jmd = j >= 0 && j < ny;
        bool klo = k < 0;
        bool kmd = k >= 0 && k < nz;
        // We do not need to do anything at the theta-lo/r-lo edge,
        // theta-hi/r-lo edge, and r > r-hi.
        if (ilo && jmd && kmd)
        {
            return Dim3{.x = -1-i, .y = (j+ny/2)%ny, .z = k};
        }
        else if (ihi && jmd && kmd)
        {
            return Dim3{.x = 2*nx-1-i, .y = (j+ny/2)%ny, .z = k};
        }
        else if (imd && jlo && kmd)
        {
            return Dim3{.x = i, .y = j+ny, .z = k};
        }
        else if (imd && jhi && kmd)
        {
            return Dim3{.x = i, .y = j-ny, .z = k};
        }
        else if (imd && jmd && klo)
        {
            return Dim3{.x = nx-1-i, .y = (j+ny/2)%ny, .z = -1-k};
        }
        else if (ilo && jlo && kmd)
        {
            return Dim3{.x = -1-i, .y = (j+ny/2)%ny, .z = k};
        }
        else if (ihi && jlo && kmd)
        {
            return Dim3{.x = 2*nx-1-i, .y = (j+ny/2)%ny, .z = k};
        }
        else if (ilo && jhi && kmd)
        {
            return Dim3{.x = -1-i, .y = (j+ny/2)%ny, .z = k};
        }
        else if (ihi && jhi && kmd)
        {
            return Dim3{.x = 2*nx-1-i, .y = (j+ny/2)%ny, .z = k};
        }
        else if (imd && jlo && klo)
        {
            return Dim3{.x = nx-1-i, .y = (j+ny/2)%ny, .z = -1-k};
        }
        else if (imd && jhi && klo)
        {
            return Dim3{.x = nx-1-i, .y = (j+ny/2)%ny, .z = -1-k};
        }
        else
        {
            return ijk;
        }
    }

    [[nodiscard]] IntVect sign (Dim3 const& ijk) const noexcept
    {
        if (ijk.z < 0) {
            return IntVect{AMREX_D_DECL(-1, 1,-1)};
        } else if (ijk.z >=0 && ijk.z < nz &&
                   (ijk.x < 0 || ijk.x >= nx)) {
            return IntVect{AMREX_D_DECL(-1, 1, 1)};
        } else {
            return IntVect{AMREX_D_DECL( 1, 1, 1)};
        }
    }

    [[nodiscard]] IntVect permutation (Dim3 const& /*ijk*/) const noexcept // NOLINT(readability-convert-member-functions-to-static)
    {
        return IntVect(AMREX_D_DECL(0,1,2));
    }

private:
    int nx, ny, nz;
};

/**
 * \brief Component mapping for a vector field in spherical (theta, phi, r) coordinates, to be
 * used with SphThetaPhiRIndexMapping.
 *
 * The vector is stored in components a_start_index, a_start_index+1 and a_start_index+2
 * (theta, phi, r) in the coordinate basis (d/dtheta, d/dphi, d/dr). In ghost cells beyond
 * a pole, the theta component changes sign. In ghost cells through the origin (r < 0), the
 * theta and r components change sign. All other values are copied.
 */
struct SphThetaPhiRComponentMapping
{
    SphThetaPhiRComponentMapping (Box const& a_domain, int a_start_index)
        : nx(a_domain.length(0)),
          scomp(a_start_index)
    {
        AMREX_ASSERT(a_domain.smallEnd() == 0);
    }

    template <typename T>
    [[nodiscard]] AMREX_GPU_HOST_DEVICE
    T operator() (Array4<const T> const& a, Dim3 const& src, int n, Dim3 const& dst) const noexcept
    {
        T const r = a(src.x, src.y, src.z, n);
        bool const origin = (dst.z < 0);
        bool const pole = (dst.x < 0) || (dst.x >= nx);
        if ((n == scomp) && (origin || pole)) {
            return -r;
        } else if ((n == scomp+2) && origin) {
            return -r;
        } else {
            return r;
        }
    }
private:
    int nx;
    int scomp;
};

extern template MultiBlockCommMetaData ParallelCopy(FabArray<FArrayBox>& dest, const Box& destbox,
                                                    const FabArray<FArrayBox>& src, int destcomp,
                                                    int srccomp, int numcomp, const IntVect& ngrow,
                                                    MultiBlockIndexMapping const&, Identity const&);
}

#endif
