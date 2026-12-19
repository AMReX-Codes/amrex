
#include <AMReX_FBI.H>
#include <AMReX_PCI.H>
#include <AMReX_FBUnpackOnArrival.H>

/**
 * \file AMReX_FabArrayCommI.H
 * \brief Inline FabArray communication routines: FillBoundary, ParallelCopy,
 *        ParallelCopyToGhost, Redistribute, and their asynchronous variants.
 */

namespace amrex {

template <class FAB>
template <typename BUF, class F>
requires (BaseFabType<F>)
void
FabArray<FAB>::FBEP_nowait (int scomp, int ncomp, const IntVect& nghost,
                            const Periodicity& period, bool cross,
                            bool enforce_periodicity_only,
                            bool override_sync,
                            IntVect const& sumboundary_src_nghost,
                            bool deterministic) // so far the deterministic is for sumboundary only
{
    BL_PROFILE_SYNC_START_TIMED("SyncBeforeComms: FB");
    BL_PROFILE("FillBoundary_nowait()");

    AMREX_ASSERT_WITH_MESSAGE(!fbd, "FillBoundary_nowait() called when comm operation already in progress.");
    AMREX_ASSERT(!enforce_periodicity_only || !override_sync);

    bool sumboundary = sumboundary_src_nghost.allGE(0);

    bool work_to_do;
    if (enforce_periodicity_only) {
        work_to_do = period.isAnyPeriodic();
    } else if (override_sync) {
        work_to_do = (nghost.max() > 0) || !is_cell_centered();
    } else if (sumboundary) {
        work_to_do = true;
    } else {
        work_to_do = nghost.max() > 0;
    }

    // Only a plain FillBoundary brings the halo up to date.  The other
    // operations here either touch valid data or only part of the halo, so
    // they make no claim about it.
    if (enforce_periodicity_only || override_sync || sumboundary) {
        n_filled = IntVect::TheZeroVector();
    } else {
        n_filled = nghost;
    }

    if (!work_to_do) { return; }

#ifdef AMREX_USE_GPU
    // In a no-sync region, the host copies below wait for GPU work still
    // using the data.
    if (Gpu::notInLaunchRegion() && Gpu::inNoSyncRegion()) { Gpu::streamSynchronizeAll(); }
#endif

    const FB& TheFB = getFB(nghost, period, cross, enforce_periodicity_only, override_sync, sumboundary_src_nghost);

    if (ParallelContext::NProcsSub() == 1)
    {
        //
        // There can only be local work to do.
        //
        int N_locs = (*TheFB.m_LocTags).size();
        if (N_locs == 0) { return; }
#ifdef AMREX_USE_GPU
        if (Gpu::inLaunchRegion())
        {
#if defined(__CUDACC__) && defined(AMREX_USE_CUDA)
            if (Gpu::inGraphRegion() && !sumboundary)
            {
                FB_local_copy_cuda_graph_1(TheFB, scomp, ncomp);
            }
            else
#endif
            {
                if (sumboundary) {
                    if constexpr (amrex::IsAddAssignable<value_type>::value) {
                        FB_local_add_gpu(TheFB, scomp, ncomp, deterministic);
                    } else {
                        amrex::Abort("SumBoundary requires operator+=");
                    }
                } else {
                    FB_local_copy_gpu(TheFB, scomp, ncomp);
                }
                Gpu::streamSyncUnlessNoSync();
            }
        }
        else
#endif
        {
            if (sumboundary) {
                if constexpr (amrex::IsAddAssignable<value_type>::value) {
                    FB_local_add_cpu(TheFB, scomp, ncomp);
                } else {
                    amrex::Abort("SumBoundary requires operator+=");
                }
            } else {
                FB_local_copy_cpu(TheFB, scomp, ncomp);
            }
        }

        return;
    }

#ifdef BL_USE_MPI

    //
    // Do this before prematurely exiting if running in parallel.
    // Otherwise sequence numbers will not match across MPI processes.
    //
    int SeqNum = ParallelDescriptor::SeqNum();

    const int N_locs = TheFB.m_LocTags->size();
    const int N_rcvs = TheFB.m_RcvTags->size();
    const int N_snds = TheFB.m_SndTags->size();

    if (N_locs == 0 && N_rcvs == 0 && N_snds == 0) {
        // No work to do.
        return;
    }

#ifdef AMREX_FB_UNPACK_ON_ARRIVAL
    // Unpack on arrival: GPU-aware MPI, no CUDA graph, not deterministic.
    // COPY needs thread-safe tags or atomic stores; ADD needs thread-safe
    // tags or atomic add. Other cases take the path below.
    if (!deterministic && ParallelDescriptor::UseGpuAwareMpi() &&
        Gpu::inLaunchRegion() && !Gpu::inGraphRegion() &&
        (sumboundary ? (amrex::IsAddAssignable<value_type>::value &&
                        (TheFB.m_threadsafe_rcv || amrex::HasAtomicAdd<value_type>::value))
                     : (TheFB.m_threadsafe_rcv || amrex::IsStoreAtomic<value_type>::value)))
    {
        FB_on_arrival_nowait<BUF>(TheFB, scomp, ncomp, SeqNum, sumboundary);
        return;
    }
#endif

    fbd = std::make_unique<FBData<FAB>>();
    fbd->fb    = &TheFB;
    fbd->scomp = scomp;
    fbd->ncomp = ncomp;
    fbd->tag   = SeqNum;
    fbd->deterministic = deterministic;

    //
    // Post rcvs. Allocate one chunk of space to hold'm all.
    //

    if (N_rcvs > 0) {
        PostRcvs<BUF>(*TheFB.m_RcvTags, fbd->the_recv_data,
                      fbd->recv_data, fbd->recv_size, fbd->recv_from, fbd->recv_reqs,
                      ncomp, SeqNum);
        fbd->recv_stat.resize(N_rcvs);
    }

    //
    // Post send's
    //
    char*&                          the_send_data = fbd->the_send_data;
    Vector<char*> &                     send_data = fbd->send_data;
    Vector<std::size_t>                 send_size;
    Vector<int>                         send_rank;
    Vector<MPI_Request>&                send_reqs = fbd->send_reqs;
    Vector<const CopyComTagsContainer*> send_cctc;

    if (N_snds > 0)
    {
        PrepareSendBuffers<BUF>(*TheFB.m_SndTags, the_send_data, send_data, send_size, send_rank,
                           send_reqs, send_cctc, ncomp);

#ifdef AMREX_USE_GPU
        if (Gpu::inLaunchRegion())
        {
#if defined(__CUDACC__) && defined(AMREX_USE_CUDA)
            if (std::is_same_v<BUF,value_type> && Gpu::inGraphRegion()) {
                FB_pack_send_buffer_cuda_graph(TheFB, scomp, ncomp, send_data, send_size, send_cctc);
            }
            else
#endif
            {
                pack_send_buffer_gpu<BUF>(*this, scomp, ncomp, send_data, send_size, send_cctc, TheFB.m_id);
            }
        }
        else
#endif
        {
            pack_send_buffer_cpu<BUF>(*this, scomp, ncomp, send_data, send_size, send_cctc);
        }

        AMREX_ASSERT(send_reqs.size() == N_snds);
        PostSnds(send_data, send_size, send_rank, send_reqs, SeqNum);
    }

    FillBoundary_test();

    //
    // Do the local work.  Hope for a bit of communication/computation overlap.
    //
    if (N_locs > 0)
    {
#ifdef AMREX_USE_GPU
        if (Gpu::inLaunchRegion())
        {
#if defined(__CUDACC__) && defined(AMREX_USE_CUDA)
            if (Gpu::inGraphRegion() && !sumboundary) {
                FB_local_copy_cuda_graph_n(TheFB, scomp, ncomp);
            }
            else
#endif
            {
                if (sumboundary) {
                    if constexpr (amrex::IsAddAssignable<value_type>::value) {
                        FB_local_add_gpu(TheFB, scomp, ncomp, deterministic);
                    } else {
                        amrex::Abort("SumBoundary requires operator+=");
                    }
                } else {
                    FB_local_copy_gpu(TheFB, scomp, ncomp);
                }
                if (!Gpu::inNoSyncRegion() && N_rcvs == 0) {
                    Gpu::streamSynchronize();
                }
            }
        }
        else
#endif
        {
            if (sumboundary) {
                if constexpr (amrex::IsAddAssignable<value_type>::value) {
                    FB_local_add_cpu(TheFB, scomp, ncomp);
                } else {
                    amrex::Abort("SumBoundary requires operator+=");
                }
            } else {
                FB_local_copy_cpu(TheFB, scomp, ncomp);
            }
        }

        FillBoundary_test();
    }

#endif /*BL_USE_MPI*/

#ifndef AMREX_USE_GPU
    amrex::ignore_unused(deterministic);
#endif
}

template <class FAB>
template <typename BUF, class F>
requires (BaseFabType<F>)
void
FabArray<FAB>::FillBoundary_finish ()
{
#ifdef AMREX_USE_MPI

    BL_PROFILE("FillBoundary_finish()");
    BL_PROFILE_SYNC_STOP();

    if (!fbd) { return; }

#ifdef AMREX_FB_UNPACK_ON_ARRIVAL
    if (fbd->oa_meta) {
        FB_on_arrival_finish<BUF>();
        return;
    }
#endif

    const FB* TheFB = fbd->fb;
    bool sumboundary = TheFB->m_sb_snghost.allGE(0);
    const auto N_rcvs = static_cast<int>(TheFB->m_RcvTags->size());
    if (N_rcvs > 0)
    {
        Vector<const CopyComTagsContainer*> recv_cctc(N_rcvs,nullptr);
        for (int k = 0; k < N_rcvs; k++)
        {
            if (fbd->recv_size[k] > 0)
            {
                auto const& cctc = TheFB->m_RcvTags->at(fbd->recv_from[k]);
                recv_cctc[k] = &cctc;
            }
        }

        int actual_n_rcvs = N_rcvs - std::ranges::count(fbd->recv_data, nullptr);

        if (actual_n_rcvs > 0) {
            ParallelDescriptor::Waitall(fbd->recv_reqs, fbd->recv_stat);
#ifdef AMREX_DEBUG
            if (!CheckRcvStats(fbd->recv_stat, fbd->recv_size, fbd->tag))
            {
                amrex::Abort("FillBoundary_finish failed with wrong message size");
            }
#endif
        }

        bool is_thread_safe = TheFB->m_threadsafe_rcv;
        auto op = sumboundary ? FabArrayBase::ADD : FabArrayBase::COPY;

#ifdef AMREX_USE_GPU
        if (Gpu::inLaunchRegion())
        {
#if defined(__CUDACC__) && defined(AMREX_USE_CUDA)
            if (std::is_same_v<BUF,value_type> && Gpu::inGraphRegion() && !sumboundary)
            {
                FB_unpack_recv_buffer_cuda_graph(*TheFB, fbd->scomp, fbd->ncomp,
                                                 fbd->recv_data, fbd->recv_size,
                                                 recv_cctc, is_thread_safe);
            }
            else
#endif
            {
                bool deterministic = fbd->deterministic;
                unpack_recv_buffer_gpu<BUF>(*this, fbd->scomp, fbd->ncomp, fbd->recv_data, fbd->recv_size,
                                            recv_cctc, op, is_thread_safe, TheFB->m_id, deterministic);
            }
        }
        else
#endif
        {
            unpack_recv_buffer_cpu<BUF>(*this, fbd->scomp, fbd->ncomp, fbd->recv_data, fbd->recv_size,
                                        recv_cctc, op, is_thread_safe);
        }

        if (fbd->the_recv_data)
        {
            if (Gpu::inNoSyncRegion()) {
                Gpu::freeAsync(amrex::The_Comms_Arena(), fbd->the_recv_data);
            } else {
                amrex::The_Comms_Arena()->free(fbd->the_recv_data);
            }
            fbd->the_recv_data = nullptr;
        }
    }

    const auto N_snds = static_cast<int>(TheFB->m_SndTags->size());
    if (N_snds > 0) {
        Vector<MPI_Status> stats(fbd->send_reqs.size());
        ParallelDescriptor::Waitall(fbd->send_reqs, stats);
        amrex::The_Comms_Arena()->free(fbd->the_send_data);
        fbd->the_send_data = nullptr;
    }

    fbd.reset();

#endif
}

template <class FAB>
void
FabArray<FAB>::ParallelCopy (const FabArray<FAB>& src,
                             int                  scomp,
                             int                  dcomp,
                             int                  ncomp,
                             const IntVect&       snghost,
                             const IntVect&       dnghost,
                             const Periodicity&   period,
                             CpOp                 op,
                             const FabArrayBase::CPC * a_cpc,
                             bool                 deterministic)
{
    BL_PROFILE("FabArray::ParallelCopy()");

    ParallelCopy_nowait(src, scomp, dcomp, ncomp, snghost, dnghost, period, op, a_cpc,
                        false, deterministic);
    ParallelCopy_finish();
}

template <class FAB>
void
FabArray<FAB>::ParallelCopy (const FabArray<FAB>& src, int src_comp, int dest_comp,
                             int num_comp, const IntVect& snghost, const IntVect& dnghost,
                             const IntVect& offset, const Periodicity& period)
{
    BL_PROFILE("FabArray::ParallelCopy()");

    ParallelCopy_nowait(src,src_comp,dest_comp,num_comp,snghost,dnghost,offset,period);
    ParallelCopy_finish();
}

template <class FAB>
void
FabArray<FAB>::ParallelAdd (const FabArray<FAB>& src, int src_comp, int dest_comp,
                             int num_comp, const IntVect& snghost, const IntVect& dnghost,
                             const IntVect& offset, const Periodicity& period)
{
    BL_PROFILE("FabArray::ParallelAdd()");

    ParallelCopy_nowait(src,src_comp,dest_comp,num_comp,snghost,dnghost,offset,period,
                        FabArray::ADD);
    ParallelCopy_finish();
}

template <class FAB>
void
FabArray<FAB>::ParallelCopyToGhost (const FabArray<FAB>& src,
                                    int                  scomp,
                                    int                  dcomp,
                                    int                  ncomp,
                                    const IntVect&       snghost,
                                    const IntVect&       dnghost,
                                    const Periodicity&   period)
{
    BL_PROFILE("FabArray::ParallelCopyToGhost()");

    ParallelCopy_nowait(src, scomp, dcomp, ncomp, snghost, dnghost, period,
                        FabArrayBase::COPY, nullptr, true);
    ParallelCopy_finish();
}

template <class FAB>
void
FabArray<FAB>::ParallelCopyToGhost_nowait (const FabArray<FAB>& src,
                                           int                  scomp,
                                           int                  dcomp,
                                           int                  ncomp,
                                           const IntVect&       snghost,
                                           const IntVect&       dnghost,
                                           const Periodicity&   period)
{
    ParallelCopy_nowait(src, scomp, dcomp, ncomp, snghost, dnghost, period,
                        FabArrayBase::COPY, nullptr, true);
}

template <class FAB>
void
FabArray<FAB>::ParallelCopyToGhost_finish ()
{
    ParallelCopy_finish();
}


template <class FAB>
void
FabArray<FAB>::ParallelCopy_nowait (const FabArray<FAB>& src,
                                    int                  scomp,
                                    int                  dcomp,
                                    int                  ncomp,
                                    const IntVect&       snghost,
                                    const IntVect&       dnghost,
                                    const Periodicity&   period,
                                    CpOp                 op,
                                    const FabArrayBase::CPC * a_cpc,
                                    bool                 to_ghost_cells_only,
                                    bool                 deterministic)
{
    ParallelCopy_nowait(src,scomp,dcomp,ncomp,snghost,dnghost,IntVect(0),period,op,a_cpc,
                        to_ghost_cells_only, deterministic);
}

template <class FAB>
void
FabArray<FAB>::ParallelCopy_nowait (const FabArray<FAB>& src,
                                    int                  scomp,
                                    int                  dcomp,
                                    int                  ncomp,
                                    const IntVect&       snghost,
                                    const IntVect&       dnghost,
                                    const IntVect&       offset,
                                    const Periodicity&   period,
                                    CpOp                 op,
                                    const FabArrayBase::CPC * a_cpc,
                                    bool                 to_ghost_cells_only,
                                    bool                 deterministic)
{
    BL_PROFILE_SYNC_START_TIMED("SyncBeforeComms: PC");
    BL_PROFILE("FabArray::ParallelCopy_nowait()");

    AMREX_ASSERT_WITH_MESSAGE(!pcd, "ParallelCopy_nowait() called when comm operation already in progress.");

    if (empty() || src.empty()) {
        return;
    }

    BL_ASSERT(op == FabArrayBase::COPY || op == FabArrayBase::ADD);
    BL_ASSERT(boxArray().ixType() == src.boxArray().ixType());
    BL_ASSERT(src.nGrowVect().allGE(snghost));
    BL_ASSERT(    nGrowVect().allGE(dnghost));

    n_filled = dnghost;

#ifdef AMREX_USE_GPU
    // In a no-sync region, the host copies below wait for GPU work still
    // using the data.
    if (Gpu::notInLaunchRegion() && Gpu::inNoSyncRegion()) { Gpu::streamSynchronizeAll(); }
#endif

    if ((ParallelDescriptor::NProcs() == 1) &&
        (this->size() == 1) &&  (src.size() == 1) &&
        !period.isAnyPeriodic() && !to_ghost_cells_only && (offset == 0))
    {
        if (this != &src) { // avoid self copy or plus
            auto const& da = this->array(0, dcomp);
            auto const& sa = src.const_array(0, scomp);
            Box box = amrex::grow(src.box(0),snghost)
                &     amrex::grow(this->box(0),dnghost);
            if (op == FabArrayBase::COPY) {
#ifdef AMREX_USE_GPU
                if (Gpu::inLaunchRegion()) {
                    ParallelFor(box, ncomp,
                            [=] AMREX_GPU_DEVICE (int i, int j, int k, int n) {
                                da(i,j,k,n) = sa(i,j,k,n);
                            });
                    Gpu::streamSyncUnlessNoSync();
                } else
#endif
                {
                    auto const& lo = amrex::lbound(box);
                    auto const& hi = amrex::ubound(box);
#ifdef AMREX_USE_OMP
#pragma omp parallel for collapse(3)
#endif
                    for (int n = 0; n < ncomp; ++n) {
                    for (int k = lo.z; k <= hi.z; ++k) {
                    for (int j = lo.y; j <= hi.y; ++j) {
                    AMREX_PRAGMA_SIMD
                    for (int i = lo.x; i <= hi.x; ++i) {
                        da(i,j,k,n) = sa(i,j,k,n);
                    }}}}
                }
            } else {
#ifdef AMREX_USE_GPU
                if (Gpu::inLaunchRegion()) {
                    ParallelFor(box, ncomp,
                            [=] AMREX_GPU_DEVICE (int i, int j, int k, int n) {
                                da(i,j,k,n) += sa(i,j,k,n);
                            });
                    Gpu::streamSyncUnlessNoSync();
                } else
#endif
                {
                    auto const& lo = amrex::lbound(box);
                    auto const& hi = amrex::ubound(box);
#ifdef AMREX_USE_OMP
#pragma omp parallel for collapse(3)
#endif
                    for (int n = 0; n < ncomp; ++n) {
                    for (int k = lo.z; k <= hi.z; ++k) {
                    for (int j = lo.y; j <= hi.y; ++j) {
                    AMREX_PRAGMA_SIMD
                    for (int i = lo.x; i <= hi.x; ++i) {
                        da(i,j,k,n) += sa(i,j,k,n);
                    }}}}
                }
            }
        }
        return;
    }

    if ((src.boxArray().ixType().cellCentered() || op == FabArrayBase::COPY) &&
        (boxarray == src.boxarray && distributionMap == src.distributionMap) &&
        snghost == IntVect::TheZeroVector() &&
        dnghost == IntVect::TheZeroVector() &&
        !period.isAnyPeriodic() && !to_ghost_cells_only && (offset == 0))
    {
        //
        // Short-circuit full intersection code if we're doing copy()s or if
        // we're doing plus()s on cell-centered data.  Don't do plus()s on
        // non-cell-centered data this simplistic way.
        //
        if (this != &src) { // avoid self copy or plus
            if (op == FabArrayBase::COPY) {
                Copy(*this, src, scomp, dcomp, ncomp, IntVect(0));
            } else {
                Add(*this, src, scomp, dcomp, ncomp, IntVect(0));
            }
        }
        return;
    }

    const CPC& thecpc = (a_cpc) ? *a_cpc : getCPC(dnghost, src, snghost, period,
                                                  to_ghost_cells_only,offset);

    if (ParallelContext::NProcsSub() == 1)
    {
        //
        // There can only be local work to do.
        //

        int N_locs = (*thecpc.m_LocTags).size();
        if (N_locs == 0) { return; }
#ifdef AMREX_USE_GPU
        if (Gpu::inLaunchRegion())
        {
            PC_local_gpu(thecpc, src, scomp, dcomp, ncomp, op,
                         deterministic && (op == FabArrayBase::ADD));
            Gpu::streamSyncUnlessNoSync();
        }
        else
#endif
        {
            PC_local_cpu(thecpc, src, scomp, dcomp, ncomp, op);
        }

        return;
    }

#ifdef BL_USE_MPI

    //
    // Do this before prematurely exiting if running in parallel.
    // Otherwise sequence numbers will not match across MPI processes.
    //
    int tag = ParallelDescriptor::SeqNum();

    const int N_snds = thecpc.m_SndTags->size();
    const int N_rcvs = thecpc.m_RcvTags->size();
    const int N_locs = thecpc.m_LocTags->size();

    if (N_locs == 0 && N_rcvs == 0 && N_snds == 0) {
        //
        // No work to do.
        //

        return;
    }

    //
    // Send/Recv at most MaxComp components at a time to cut down memory usage.
    //
    int NCompLeft = ncomp;
    int SC = scomp, DC = dcomp, NC;

    for (int ipass = 0; ipass < ncomp; )
    {
        pcd = std::make_unique<PCData<FAB>>();
        pcd->cpc = &thecpc;
        pcd->src = &src;
        pcd->op = op;
        pcd->tag = tag;
        // Deterministic GPU unpacking is currently implemented only for ADD.
        pcd->deterministic = deterministic && (op == FabArrayBase::ADD);

        NC = std::min(NCompLeft,FabArrayBase::MaxComp);
        const bool last_iter = (NCompLeft == NC);

        pcd->SC = SC;
        pcd->DC = DC;
        pcd->NC = NC;

        //
        // Post rcvs. Allocate one chunk of space to hold'm all.
        //
        pcd->the_recv_data = nullptr;

        pcd->actual_n_rcvs = 0;
        if (N_rcvs > 0) {
            PostRcvs(*thecpc.m_RcvTags, pcd->the_recv_data,
                     pcd->recv_data, pcd->recv_size, pcd->recv_from, pcd->recv_reqs, NC, pcd->tag);
            pcd->actual_n_rcvs = N_rcvs - std::ranges::count(pcd->recv_size, 0);
        }

        //
        // Post send's
        //
        Vector<char*>                       send_data;
        Vector<std::size_t>                 send_size;
        Vector<int>                         send_rank;
        Vector<const CopyComTagsContainer*> send_cctc;

        if (N_snds > 0)
        {
            src.PrepareSendBuffers(*thecpc.m_SndTags, pcd->the_send_data, send_data, send_size,
                                   send_rank, pcd->send_reqs, send_cctc, NC);

#ifdef AMREX_USE_GPU
            if (Gpu::inLaunchRegion())
            {
                pack_send_buffer_gpu(src, SC, NC, send_data, send_size, send_cctc, thecpc.m_id);
            }
            else
#endif
            {
                pack_send_buffer_cpu(src, SC, NC, send_data, send_size, send_cctc);
            }

            AMREX_ASSERT(pcd->send_reqs.size() == N_snds);
            FabArray<FAB>::PostSnds(send_data, send_size, send_rank, pcd->send_reqs, pcd->tag);
        }

        //
        // Do the local work.  Hope for a bit of communication/computation overlap.
        //
        if (N_locs > 0)
        {
#ifdef AMREX_USE_GPU
            if (Gpu::inLaunchRegion())
            {
                PC_local_gpu(thecpc, src, SC, DC, NC, op,
                             deterministic && (op == FabArrayBase::ADD));
                if (!Gpu::inNoSyncRegion() && N_rcvs == 0) {
                    Gpu::streamSynchronize();
                }
            }
            else
#endif
            {
                PC_local_cpu(thecpc, src, SC, DC, NC, op);
            }
        }

        if (!last_iter)
        {
            ParallelCopy_finish();
            BL_PROFILE_SYNC_START_TIMED("SyncBeforeComms: PC");

            SC += NC;
            DC += NC;
        }

        ipass     += NC;
        NCompLeft -= NC;
    }

#endif /*BL_USE_MPI*/

#ifndef AMREX_USE_GPU
    amrex::ignore_unused(deterministic);
#endif
}

template <class FAB>
void
FabArray<FAB>::ParallelCopy_finish ()
{

#ifdef BL_USE_MPI

    BL_PROFILE("FabArray::ParallelCopy_finish()");
    BL_PROFILE_SYNC_STOP();

    if (!pcd) { return; }

    const CPC* thecpc = pcd->cpc;

    const auto N_snds = static_cast<int>(thecpc->m_SndTags->size());
    const auto N_rcvs = static_cast<int>(thecpc->m_RcvTags->size());

    if (N_rcvs > 0)
    {
        Vector<const CopyComTagsContainer*> recv_cctc(N_rcvs,nullptr);
        for (int k = 0; k < N_rcvs; ++k)
        {
            if (pcd->recv_size[k] > 0)
            {
                auto const& cctc = thecpc->m_RcvTags->at(pcd->recv_from[k]);
                recv_cctc[k] = &cctc;
            }
        }

        if (pcd->actual_n_rcvs > 0) {
            Vector<MPI_Status> stats(N_rcvs);
            ParallelDescriptor::Waitall(pcd->recv_reqs, stats);
#ifdef AMREX_DEBUG
            if (!CheckRcvStats(stats, pcd->recv_size, pcd->tag))
            {
                amrex::Abort("ParallelCopy failed with wrong message size");
            }
#endif
        }

        bool is_thread_safe = thecpc->m_threadsafe_rcv;

#ifdef AMREX_USE_GPU
        if (Gpu::inLaunchRegion())
        {
            unpack_recv_buffer_gpu(*this, pcd->DC, pcd->NC, pcd->recv_data, pcd->recv_size,
                                   recv_cctc, pcd->op, is_thread_safe, thecpc->m_id,
                                   pcd->deterministic);
        }
        else
#endif
        {
            unpack_recv_buffer_cpu(*this, pcd->DC, pcd->NC, pcd->recv_data, pcd->recv_size,
                                   recv_cctc, pcd->op, is_thread_safe);
        }

        if (pcd->the_recv_data)
        {
            if (Gpu::inNoSyncRegion()) {
                Gpu::freeAsync(amrex::The_Comms_Arena(), pcd->the_recv_data);
            } else {
                amrex::The_Comms_Arena()->free(pcd->the_recv_data);
            }
            pcd->the_recv_data = nullptr;
        }
    }

    if (N_snds > 0) {
        if (! thecpc->m_SndTags->empty()) {
            Vector<MPI_Status> stats(pcd->send_reqs.size());
            ParallelDescriptor::Waitall(pcd->send_reqs, stats);
        }
        amrex::The_Comms_Arena()->free(pcd->the_send_data);
        pcd->the_send_data = nullptr;
    }

    pcd.reset();

#endif /*BL_USE_MPI*/
}

template <class FAB>
void
FabArray<FAB>::copyTo (FAB& dest, int scomp, int dcomp, int ncomp, int nghost) const
{
    BL_PROFILE("FabArray::copy(fab)");

    BL_ASSERT(dcomp + ncomp <= dest.nComp());
    BL_ASSERT(IntVect(nghost).allLE(nGrowVect()));

    int root_proc = this->DistributionMap()[0];

    BoxArray ba(dest.box());
    DistributionMapping dm(Vector<int>{root_proc});
    FabArray<FAB> destmf(ba, dm, ncomp, 0, MFInfo().SetAlloc(false));
    if (ParallelDescriptor::MyProc() == root_proc) {
        destmf.setFab(0, FAB(dest, amrex::make_alias, dcomp, ncomp));
    }

    destmf.ParallelCopy(*this, scomp, 0, ncomp, nghost, 0);

#ifdef BL_USE_MPI
    using T = typename FAB::value_type;
    if (ParallelContext::NProcsSub() > 1) {
        Long count = dest.numPts()*ncomp;
        T* const p0 = dest.dataPtr(dcomp);
        T* pb = p0;
#ifdef AMREX_USE_GPU
        if (dest.arena()->isDevice() && !ParallelDescriptor::UseGpuAwareMpi()) {
            pb = (T*)The_Pinned_Arena()->alloc(sizeof(T)*count);
            Gpu::dtoh_memcpy_async(pb, p0, sizeof(T)*count);
        }
        Gpu::streamSynchronize(); // MPI reads the data next
#endif
        ParallelDescriptor::Bcast(pb, count, ParallelContext::global_to_local_rank(root_proc),
                                  ParallelContext::CommunicatorSub());
#ifdef AMREX_USE_GPU
        if (pb != p0) {
            Gpu::htod_memcpy_async(p0, pb, sizeof(T)*count);
            if (Gpu::inNoSyncRegion()) {
                Gpu::freeAsync(The_Pinned_Arena(), pb);
            } else {
                Gpu::streamSynchronize();
                The_Pinned_Arena()->free(pb);
            }
        }
#endif
    }
#endif
}

#ifdef BL_USE_MPI
template <class FAB>
template <typename BUF>
[[nodiscard]] TheFaArenaPointer
FabArray<FAB>::PrepareSendBuffers (const MapOfCopyComTagContainers&     SndTags,
                                   Vector<char*>&                       send_data,
                                   Vector<std::size_t>&                 send_size,
                                   Vector<int>&                         send_rank,
                                   Vector<MPI_Request>&                 send_reqs,
                                   Vector<const CopyComTagsContainer*>& send_cctc,
                                   int                                  ncomp)
{
    char* pointer = nullptr;
    PrepareSendBuffers<BUF>(SndTags, pointer, send_data, send_size, send_rank, send_reqs, send_cctc, ncomp);
    return TheFaArenaPointer(pointer);
}

template <class FAB>
template <typename BUF>
void
FabArray<FAB>::PrepareSendBuffers (const MapOfCopyComTagContainers&     SndTags,
                                   char*&                               the_send_data,
                                   Vector<char*>&                       send_data,
                                   Vector<std::size_t>&                 send_size,
                                   Vector<int>&                         send_rank,
                                   Vector<MPI_Request>&                 send_reqs,
                                   Vector<const CopyComTagsContainer*>& send_cctc,
                                   int                                  ncomp)
{
    send_data.clear();
    send_size.clear();
    send_rank.clear();
    send_reqs.clear();
    send_cctc.clear();
    const auto N_snds = SndTags.size();
    if (N_snds == 0) { return; }
    send_data.reserve(N_snds);
    send_size.reserve(N_snds);
    send_rank.reserve(N_snds);
    send_reqs.reserve(N_snds);
    send_cctc.reserve(N_snds);

    Vector<std::size_t> offset; offset.reserve(N_snds);
    std::size_t total_volume = 0;
    for (auto const& kv : SndTags)
    {
        auto const& cctc = kv.second;

        std::size_t nbytes = 0;
        for (auto const& cct : kv.second)
        {
            nbytes += cct.sbox.numPts() * ncomp * sizeof(BUF);
        }

        std::size_t acd = ParallelDescriptor::sizeof_selected_comm_data_type(nbytes);
        nbytes = amrex::aligned_size(acd, nbytes); // so that bytes are aligned

        // Also need to align the offset properly
        total_volume = amrex::aligned_size(std::max(alignof(BUF), acd),
                                           total_volume);

        offset.push_back(total_volume);
        total_volume += nbytes;

        send_data.push_back(nullptr);
        send_size.push_back(nbytes);
        send_rank.push_back(kv.first);
        send_reqs.push_back(MPI_REQUEST_NULL);
        send_cctc.push_back(&cctc);
    }

    if (total_volume > 0)
    {
        the_send_data = static_cast<char*>(amrex::The_Comms_Arena()->alloc(total_volume));
        for (int i = 0, N = static_cast<int>(send_size.size()); i < N; ++i) {
            send_data[i] = the_send_data + offset[i];
        }
    } else {
        the_send_data = nullptr;
    }
}

template <class FAB>
void
FabArray<FAB>::PostSnds (Vector<char*> const&       send_data,
                         Vector<std::size_t> const& send_size,
                         Vector<int> const&         send_rank,
                         Vector<MPI_Request>&       send_reqs,
                         int                        SeqNum)
{
    MPI_Comm comm = ParallelContext::CommunicatorSub();

    const auto N_snds = static_cast<int>(send_reqs.size());
    for (int j = 0; j < N_snds; ++j)
    {
        if (send_size[j] > 0) {
            const int rank = ParallelContext::global_to_local_rank(send_rank[j]);
            send_reqs[j] = ParallelDescriptor::Asend
                (send_data[j], send_size[j], rank, SeqNum, comm).req();
        }
    }
}

template <class FAB>
template <typename BUF>
TheFaArenaPointer FabArray<FAB>::PostRcvs (const MapOfCopyComTagContainers&       RcvTags,
                   Vector<char*>&                         recv_data,
                   Vector<std::size_t>&                   recv_size,
                   Vector<int>&                           recv_from,
                   Vector<MPI_Request>&                   recv_reqs,
                   int                                    ncomp,
                   int                                    SeqNum)
{
    char* pointer = nullptr;
    PostRcvs(RcvTags, pointer, recv_data, recv_size, recv_from, recv_reqs, ncomp, SeqNum);
    return TheFaArenaPointer(pointer);
}

template <class FAB>
template <typename BUF>
void
FabArray<FAB>::PostRcvs (const MapOfCopyComTagContainers&  RcvTags,
                         char*&                            the_recv_data,
                         Vector<char*>&                    recv_data,
                         Vector<std::size_t>&              recv_size,
                         Vector<int>&                      recv_from,
                         Vector<MPI_Request>&              recv_reqs,
                         int                               ncomp,
                         int                               SeqNum)
{
    recv_data.clear();
    recv_size.clear();
    recv_from.clear();
    recv_reqs.clear();

    Vector<std::size_t> offset;
    std::size_t TotalRcvsVolume = 0;
    for (const auto& kv : RcvTags) // loop over senders
    {
        std::size_t nbytes = 0;
        for (auto const& cct : kv.second)
        {
            nbytes += cct.dbox.numPts() * ncomp * sizeof(BUF);
        }

        std::size_t acd = ParallelDescriptor::sizeof_selected_comm_data_type(nbytes);
        nbytes = amrex::aligned_size(acd, nbytes);  // so that nbytes are aligned

        // Also need to align the offset properly
        TotalRcvsVolume = amrex::aligned_size(std::max(alignof(BUF),acd),
                                              TotalRcvsVolume);

        offset.push_back(TotalRcvsVolume);
        TotalRcvsVolume += nbytes;

        recv_data.push_back(nullptr);
        recv_size.push_back(nbytes);
        recv_from.push_back(kv.first);
        recv_reqs.push_back(MPI_REQUEST_NULL);
    }

    const auto nrecv = static_cast<int>(recv_from.size());

    MPI_Comm comm = ParallelContext::CommunicatorSub();

    if (TotalRcvsVolume == 0)
    {
        the_recv_data = nullptr;
    }
    else
    {
        the_recv_data = static_cast<char*>(amrex::The_Comms_Arena()->alloc(TotalRcvsVolume));

        for (int i = 0; i < nrecv; ++i)
        {
            recv_data[i] = the_recv_data + offset[i];
            if (recv_size[i] > 0)
            {
                const int rank = ParallelContext::global_to_local_rank(recv_from[i]);
                recv_reqs[i] = ParallelDescriptor::Arecv
                    (recv_data[i], recv_size[i], rank, SeqNum, comm).req();
            }
        }
    }
}
#endif

template <class FAB>
void
FabArray<FAB>::Redistribute (const FabArray<FAB>& src,
                             int                  scomp,
                             int                  dcomp,
                             int                  ncomp,
                             const IntVect&       nghost)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(boxArray() == src.boxArray(),
                                     "FabArray::Redistribute: must have the same BoxArray");

    if (ParallelContext::NProcsSub() == 1)
    {
        Copy(*this, src, scomp, dcomp, ncomp, nghost);
        return;
    }

#ifdef BL_USE_MPI

    FabArrayBase::CPC cpc(boxArray(), nghost, DistributionMap(), src.DistributionMap());

    ParallelCopy(src, scomp, dcomp, ncomp, nghost, nghost, Periodicity::NonPeriodic(),
                 FabArrayBase::COPY, &cpc);

#endif
}

template <class FAB>
void
FabArray<FAB>::FillBoundary_test ()
{
#if defined(AMREX_USE_MPI) && !defined(AMREX_DEBUG)
    // We only test if no DEBUG because in DEBUG we check the status later.
    // If Test is done here, the status check will fail.
    int flag;
    ParallelDescriptor::Test(fbd->recv_reqs, flag, fbd->recv_stat);
#endif
}

/// \cond DOXYGEN_IGNORE
namespace detail {
template <class TagT>
void fbv_copy (Vector<TagT> const& tags)
{
    const int N = tags.size();
    if (N == 0) { return; }
#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion()) {
        ParallelFor(tags, 1,
        [=] AMREX_GPU_DEVICE (int i, int j, int k, int, TagT const& tag) noexcept
        {
            const int ncomp = tag.dfab.nComp();
            for (int n = 0; n < ncomp; ++n) {
                tag.dfab(i,j,k,n) = tag.sfab(i+tag.offset.x,j+tag.offset.y,k+tag.offset.z,n);
            }
        });
    } else
#endif
    {
#ifdef AMREX_USE_OMP
#pragma omp parallel for
#endif
        for (int itag = 0; itag < N; ++itag) {
            auto const& tag = tags[itag];
            const int ncomp = tag.dfab.nComp();
            AMREX_LOOP_4D(tag.dbox, ncomp, i, j, k, n,
            {
                tag.dfab(i,j,k,n) = tag.sfab(i+tag.offset.x,j+tag.offset.y,k+tag.offset.z,n);
            });
        }
    }
}
}
/// \endcond

/** \brief Launch FillBoundary_nowait across a vector of FabArrays.
 *
 *  Invoke FillBoundary_finish on the same vector before reusing the data to
 *  ensure the exchanges have completed.
 *
 *  \param mf     FabArray pointers that should be updated.
 *  \param scomp  Starting component for each FabArray.
 *  \param ncomp  Number of components to fill per FabArray.
 *  \param nghost Number of ghost cells to populate per FabArray.
 *  \param period Periodicity description per FabArray.
 *  \param cross  Optional cross-stencil flags; non-zero entries skip
 *                corner ghost cells for the corresponding FabArray.
 */
template <FabArrayType MF>
void
FillBoundary_nowait (Vector<MF*> const& mf, Vector<int> const& scomp,
                     Vector<int> const& ncomp, Vector<IntVect> const& nghost,
                     Vector<Periodicity> const& period,
                     Vector<int> const& cross = {})
{
    BL_PROFILE("FillBoundary_nowait(Vector)");
    const int N = mf.size();
    for (int i = 0; i < N; ++i) {
        mf[i]->FillBoundary_nowait(scomp[i], ncomp[i], nghost[i], period[i],
                                   cross.empty() ? 0 : cross[i]);
    }
}

/** \brief Launch FillBoundary_nowait across a vector of FabArrays.
 *
 *  Invoke FillBoundary_finish on the same vector before reusing the data to
 *  ensure the exchanges have completed.
 *
 *  \param mf       FabArray pointers that should be updated.
 *  \param a_period Periodicity applied to every FabArray.
 */
template <FabArrayType MF>
void
FillBoundary_nowait (Vector<MF*> const& mf,
                     const Periodicity& a_period = Periodicity::NonPeriodic())
{
    Vector<int> scomp(mf.size(), 0);
    Vector<int> ncomp;
    Vector<IntVect> nghost;
    Vector<Periodicity> period(mf.size(), a_period);
    ncomp.reserve(mf.size());
    nghost.reserve(mf.size());
    for (auto const& x : mf) {
        ncomp.push_back(x->nComp());
        nghost.push_back(x->nGrowVect());
    }
    FillBoundary_nowait(mf, scomp, ncomp, nghost, period);
}

/** \brief Wait for outstanding FillBoundary_nowait operations launched with
 *         the vector helper to complete.
 *
 *  \param mf FabArray pointers whose FillBoundary_nowait calls should finish.
 */
template <FabArrayType MF>
void
FillBoundary_finish (Vector<MF*> const& mf)
{
    BL_PROFILE("FillBoundary_finish(Vector)");
    const int N = mf.size();
    for (int i = 0; i < N; ++i) {
        mf[i]->FillBoundary_finish();
    }
}

/** \brief Launch FillBoundaryAndSync_nowait across a vector of FabArrays.
 *
 *  Similar to FillBoundary_nowait, this helper batches the asynchronous
 *  FillBoundaryAndSync invocation while leaving completion to
 *  FillBoundaryAndSync_finish.
 *
 *  \param mf     FabArray pointers that should be updated.
 *  \param scomp  Starting component for each FabArray.
 *  \param ncomp  Number of components to fill/sync per FabArray.
 *  \param nghost Number of ghost cells to populate per FabArray.
 *  \param period Periodicity description per FabArray.
 */
template <FabArrayType MF>
void
FillBoundaryAndSync_nowait (Vector<MF*> const& mf, Vector<int> const& scomp,
                            Vector<int> const& ncomp, Vector<IntVect> const& nghost,
                            Vector<Periodicity> const& period)
{
    BL_PROFILE("FillBoundaryAndSync_nowait(Vector)");
    const int N = mf.size();
    for (int i = 0; i < N; ++i) {
        mf[i]->FillBoundaryAndSync_nowait(scomp[i], ncomp[i], nghost[i], period[i]);
    }
}

/** \brief Convenience overload that launches FillBoundaryAndSync_nowait for
 *         every component/ghost cell on each FabArray in the vector.
 *
 *  \param mf       FabArray pointers that should be updated.
 *  \param a_period Periodicity applied to every FabArray.
 */
template <FabArrayType MF>
void
FillBoundaryAndSync_nowait (Vector<MF*> const& mf,
                            const Periodicity& a_period = Periodicity::NonPeriodic())
{
    Vector<int> scomp(mf.size(), 0);
    Vector<int> ncomp;
    Vector<IntVect> nghost;
    Vector<Periodicity> period(mf.size(), a_period);
    ncomp.reserve(mf.size());
    nghost.reserve(mf.size());
    for (auto const& x : mf) {
        ncomp.push_back(x->nComp());
        nghost.push_back(x->nGrowVect());
    }
    FillBoundaryAndSync_nowait(mf, scomp, ncomp, nghost, period);
}

/** \brief Wait for outstanding FillBoundaryAndSync_nowait operations launched
 *         with the vector helper to complete.
 *
 *  \param mf FabArray pointers whose FillBoundaryAndSync_nowait calls should finish.
 */
template <FabArrayType MF>
void
FillBoundaryAndSync_finish (Vector<MF*> const& mf)
{
    BL_PROFILE("FillBoundaryAndSync_finish(Vector)");
    const int N = mf.size();
    for (int i = 0; i < N; ++i) {
        mf[i]->FillBoundaryAndSync_finish();
    }
}

/** \brief Perform FillBoundary on a batch of FabArrays (e.g., MultiFabs).
 *
 *  Prefer this helper over invoking FillBoundary on each FabArray
 *  individually; batching the work lets AMReX apply latency-reducing
 *  optimizations by coordinating the ghost exchanges across the entire
 *  vector.
 *
 *  \param mf     FabArray pointers that should be updated.
 *  \param scomp  Component indices to start filling on each FabArray.
 *  \param ncomp  Number of components to update on each FabArray.
 *  \param nghost Number of ghost cells to fill for each FabArray.
 *  \param period Periodicity to use for each FabArray.
 *  \param cross  Optional flags; non-zero entries skip corner ghost cells
 *                (cross stencil) for the corresponding FabArray.
 */
template <FabArrayType MF>
void
FillBoundary (Vector<MF*> const& mf, Vector<int> const& scomp,
              Vector<int> const& ncomp, Vector<IntVect> const& nghost,
              Vector<Periodicity> const& period, Vector<int> const& cross = {})
{
    BL_PROFILE("FillBoundary(Vector)");
#if 1
    const int N = mf.size();
    for (int i = 0; i < N; ++i) {
        mf[i]->FillBoundary_nowait(scomp[i], ncomp[i], nghost[i], period[i],
                                   cross.empty() ? 0 : cross[i]);
    }
    for (int i = 0; i < N; ++i) {
        mf[i]->FillBoundary_finish();
    }

#else
    using FAB = typename MF::FABType::value_type;
    using T   = typename FAB::value_type;

    const int nmfs = mf.size();
    Vector<FabArrayBase::CommMetaData const*> cmds;
    int N_locs = 0;
    int N_rcvs = 0;
    int N_snds = 0;
    for (int imf = 0; imf < nmfs; ++imf) {
        if (nghost[imf].max() > 0) {
            auto const& TheFB = mf[imf]->getFB(nghost[imf], period[imf],
                                               cross.empty() ? 0 : cross[imf]);
            // The FB is cached.  Therefore it's safe take its address for later use.
            cmds.push_back(static_cast<FabArrayBase::CommMetaData const*>(&TheFB));
            N_locs += TheFB.m_LocTags->size();
            N_rcvs += TheFB.m_RcvTags->size();
            N_snds += TheFB.m_SndTags->size();
        } else {
            cmds.push_back(nullptr);
        }
    }

    using TagT = Array4CopyTag<T>;
    Vector<TagT> local_tags;
    local_tags.reserve(N_locs);
    static_assert(amrex::IsStoreAtomic<T>::value, "FillBoundary(Vector): storing T is not atomic");
    for (int imf = 0; imf < nmfs; ++imf) {
        if (cmds[imf]) {
            auto const& tags = *(cmds[imf]->m_LocTags);
            for (auto const& tag : tags) {
                local_tags.push_back(TagT{.dfab = (*mf[imf])[tag.dstIndex].array(scomp[imf],ncomp[imf]),
                                          .dindex = tag.dstIndex,
                                          .sfab = (*mf[imf])[tag.srcIndex].const_array(scomp[imf],ncomp[imf]),
                                          .dbox = tag.dbox,
                                          .offset = (tag.sbox.smallEnd()-tag.dbox.smallEnd()).dim3()});
            }
        }
    }

    if (ParallelContext::NProcsSub() == 1) {
        detail::fbv_copy(local_tags);
        Gpu::streamSyncUnlessNoSync();
        return;
    }

#ifdef AMREX_USE_MPI
    //
    // Do this before prematurely exiting if running in parallel.
    // Otherwise sequence numbers will not match across MPI processes.
    //
    int SeqNum = ParallelDescriptor::SeqNum();
    MPI_Comm comm = ParallelContext::CommunicatorSub();

    if (N_locs == 0 && N_rcvs == 0 && N_snds == 0) { return; } // No work to do

    char* the_recv_data = nullptr;
    Vector<int> recv_from;
    Vector<std::size_t> recv_size;
    Vector<MPI_Request> recv_reqs;
    Vector<MPI_Status> recv_stat;
    Vector<TagT> recv_tags;

    if (N_rcvs > 0) {

        for (int imf = 0; imf < nmfs; ++imf) {
            if (cmds[imf]) {
                auto const& tags = *(cmds[imf]->m_RcvTags);
                for (const auto& kv : tags) {
                    recv_from.push_back(kv.first);
                }
            }
        }
        amrex::RemoveDuplicates(recv_from);
        const int nrecv = recv_from.size();

        recv_reqs.resize(nrecv, MPI_REQUEST_NULL);
        recv_stat.resize(nrecv);

        recv_tags.reserve(N_rcvs);

        Vector<Vector<std::size_t> > recv_offset(nrecv);
        Vector<std::size_t> offset;
        recv_size.reserve(nrecv);
        offset.reserve(nrecv);
        std::size_t TotalRcvsVolume = 0;
        for (int i = 0; i < nrecv; ++i) {
            std::size_t nbytes = 0;
            for (int imf = 0; imf < nmfs; ++imf) {
                if (cmds[imf]) {
                    auto const& tags = *(cmds[imf]->m_RcvTags);
                    auto it = tags.find(recv_from[i]);
                    if (it != tags.end()) {
                        for (auto const& cct : it->second) {
                            auto& dfab = (*mf[imf])[cct.dstIndex];
                            recv_offset[i].push_back(nbytes);
                            recv_tags.push_back(TagT{
                                .dfab = dfab.array(scomp[imf],ncomp[imf]),
                                .dindex = cct.dstIndex,
                                .sfab = makeArray4<T const>(nullptr,cct.dbox,ncomp[imf]),
                                .dbox = cct.dbox,
                                .offset = Dim3{.x = 0, .y = 0, .z = 0}
                            });
                            nbytes += dfab.nBytes(cct.dbox,ncomp[imf]);
                        }
                    }
                }
            }

            std::size_t acd = ParallelDescriptor::sizeof_selected_comm_data_type(nbytes);
            nbytes = amrex::aligned_size(acd, nbytes); // so that nbytes are aligned

            // Also need to align the offset properly
            TotalRcvsVolume = amrex::aligned_size(std::max(alignof(T),acd), TotalRcvsVolume);

            offset.push_back(TotalRcvsVolume);
            TotalRcvsVolume += nbytes;

            recv_size.push_back(nbytes);
        }

        the_recv_data = static_cast<char*>(amrex::The_Comms_Arena()->alloc(TotalRcvsVolume));

        int k = 0;
        for (int i = 0; i < nrecv; ++i) {
            char* p = the_recv_data + offset[i];
            const int rank = ParallelContext::global_to_local_rank(recv_from[i]);
            recv_reqs[i] = ParallelDescriptor::Arecv
                (p, recv_size[i], rank, SeqNum, comm).req();
            for (int j = 0, nj = recv_offset[i].size(); j < nj; ++j) {
                recv_tags[k++].sfab.p = (T const*)(p + recv_offset[i][j]);
            }
        }
    }

    char* the_send_data = nullptr;
    Vector<int> send_rank;
    Vector<char*> send_data;
    Vector<std::size_t> send_size;
    Vector<MPI_Request> send_reqs;
    if (N_snds > 0) {
        for (int imf = 0; imf < nmfs; ++imf) {
            if (cmds[imf]) {
                auto const& tags = *(cmds[imf]->m_SndTags);
                for (auto const& kv : tags) {
                    send_rank.push_back(kv.first);
                }
            }
        }
        amrex::RemoveDuplicates(send_rank);
        const int nsend = send_rank.size();

        send_data.resize(nsend, nullptr);
        send_reqs.resize(nsend, MPI_REQUEST_NULL);

        Vector<TagT> send_tags;
        send_tags.reserve(N_snds);

        Vector<Vector<std::size_t> > send_offset(nsend);
        Vector<std::size_t> offset;
        send_size.reserve(nsend);
        offset.reserve(nsend);
        std::size_t TotalSndsVolume = 0;
        for (int i = 0; i < nsend; ++i) {
            std::size_t nbytes = 0;
            for (int imf = 0; imf < nmfs; ++imf) {
                if (cmds[imf]) {
                    auto const& tags = *(cmds[imf]->m_SndTags);
                    auto it = tags.find(send_rank[i]);
                    if (it != tags.end()) {
                        for (auto const& cct : it->second) {
                            auto const& sfab = (*mf[imf])[cct.srcIndex];
                            send_offset[i].push_back(nbytes);
                            send_tags.push_back(TagT{
                                .dfab = amrex::makeArray4<T>(nullptr,cct.sbox,ncomp[imf]),
                                .dindex = cct.dstIndex,
                                .sfab = sfab.const_array(scomp[imf],ncomp[imf]),
                                .dbox = cct.sbox,
                                .offset = Dim3{.x = 0, .y = 0, .z = 0}
                            });
                            nbytes += sfab.nBytes(cct.sbox,ncomp[imf]);
                        }
                    }
                }
            }

            std::size_t acd = ParallelDescriptor::sizeof_selected_comm_data_type(nbytes);
            nbytes = amrex::aligned_size(acd, nbytes); // so that bytes are aligned

            // Also need to align the offset properly
            TotalSndsVolume = amrex::aligned_size(std::max(alignof(T),acd), TotalSndsVolume);

            offset.push_back(TotalSndsVolume);
            TotalSndsVolume += nbytes;

            send_size.push_back(nbytes);
        }

        the_send_data = static_cast<char*>(amrex::The_Comms_Arena()->alloc(TotalSndsVolume));
        int k = 0;
        for (int i = 0; i < nsend; ++i) {
            send_data[i] = the_send_data + offset[i];
            for (int j = 0, nj = send_offset[i].size(); j < nj; ++j) {
                send_tags[k++].dfab.p = (T*)(send_data[i] + send_offset[i][j]);
            }
        }

        detail::fbv_copy(send_tags);
        Gpu::streamSynchronize();

        FabArray<FAB>::PostSnds(send_data, send_size, send_rank, send_reqs, SeqNum);
    }

#if !defined(AMREX_DEBUG)
    int recv_flag;
    ParallelDescriptor::Test(recv_reqs, recv_flag, recv_stat);
#endif

    if (N_locs > 0) {
        detail::fbv_copy(local_tags);
        if (!Gpu::inNoSyncRegion() && N_rcvs == 0) {
            Gpu::streamSynchronize();
        }
#if !defined(AMREX_DEBUG)
        ParallelDescriptor::Test(recv_reqs, recv_flag, recv_stat);
#endif
    }

    if (N_rcvs > 0) {
        ParallelDescriptor::Waitall(recv_reqs, recv_stat);
#ifdef AMREX_DEBUG
        if (!FabArrayBase::CheckRcvStats(recv_stat, recv_size, SeqNum)) {
            amrex::Abort("FillBoundary(vector) failed with wrong message size");
        }
#endif

        detail::fbv_copy(recv_tags);
        if (Gpu::inNoSyncRegion()) {
            Gpu::freeAsync(amrex::The_Comms_Arena(), the_recv_data);
        } else {
            Gpu::streamSynchronize();
            amrex::The_Comms_Arena()->free(the_recv_data);
        }
    }

    if (N_snds > 0) {
        Vector<MPI_Status> stats(send_reqs.size());
        ParallelDescriptor::Waitall(send_reqs, stats);
        amrex::The_Comms_Arena()->free(the_send_data);
    }

#endif  // #ifdef AMREX_USE_MPI
#endif  // #if 1 #else
}

/** \brief Perform FillBoundaryAndSync on a batch of FabArrays (e.g., MultiFabs).
 *
 *  Prefer this helper over invoking FillBoundaryAndSync on each FabArray
 *  individually; batching the work enables latency-hiding optimizations that
 *  overlap the combined ghost exchanges and syncs across the whole vector.
 *
 *  \param mf     FabArray pointers that should be synchronized.
 *  \param scomp  Component indices to start syncing on each FabArray.
 *  \param ncomp  Number of components to synchronize on each FabArray.
 *  \param nghost Number of ghost cells to fill for each FabArray.
 *  \param period Periodicity to use for each FabArray.
 */
template <FabArrayType MF>
void
FillBoundaryAndSync (Vector<MF*> const& mf, Vector<int> const& scomp,
                     Vector<int> const& ncomp, Vector<IntVect> const& nghost,
                     Vector<Periodicity> const& period)
{
    BL_PROFILE("FillBoundaryAndSync(Vector)");
    const int N = mf.size();
    for (int i = 0; i < N; ++i) {
        mf[i]->FillBoundaryAndSync_nowait(scomp[i], ncomp[i], nghost[i], period[i]);
    }
    for (int i = 0; i < N; ++i) {
        mf[i]->FillBoundaryAndSync_finish();
    }
}

/** \brief Convenience overload that fills every component/ghost cell on each FabArray. */
template <FabArrayType MF>
void
FillBoundary (Vector<MF*> const& mf, const Periodicity& a_period = Periodicity::NonPeriodic())
{
    FillBoundary_nowait(mf, a_period);
    FillBoundary_finish(mf);
}

/** \brief Convenience overload that fills/syncs every component/ghost cell on each FabArray. */
template <FabArrayType MF>
void
FillBoundaryAndSync (Vector<MF*> const& mf, const Periodicity& a_period = Periodicity::NonPeriodic())
{
    FillBoundaryAndSync_nowait(mf, a_period);
    FillBoundaryAndSync_finish(mf);
}

}
