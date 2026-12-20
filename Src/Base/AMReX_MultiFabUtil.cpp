
#include <AMReX_MultiFabUtil.H>
#include <AMReX_Random.H>
#include <numbers>
#include <sstream>
#include <iostream>

namespace {

    using namespace amrex;

    Box
    getIndexBox (const RealBox& real_box, const Geometry& geom) {
        IntVect slice_lo, slice_hi;

        AMREX_D_TERM(slice_lo[0]=static_cast<int>(std::floor((real_box.lo(0) - geom.ProbLo(0))/geom.CellSize(0)));,
                     slice_lo[1]=static_cast<int>(std::floor((real_box.lo(1) - geom.ProbLo(1))/geom.CellSize(1)));,
                     slice_lo[2]=static_cast<int>(std::floor((real_box.lo(2) - geom.ProbLo(2))/geom.CellSize(2))););

        AMREX_D_TERM(slice_hi[0]=static_cast<int>(std::floor((real_box.hi(0) - geom.ProbLo(0))/geom.CellSize(0)));,
                     slice_hi[1]=static_cast<int>(std::floor((real_box.hi(1) - geom.ProbLo(1))/geom.CellSize(1)));,
                     slice_hi[2]=static_cast<int>(std::floor((real_box.hi(2) - geom.ProbLo(2))/geom.CellSize(2))););

        return Box(slice_lo, slice_hi) & geom.Domain();
    }


    std::unique_ptr<MultiFab> allocateSlice (int dir, const MultiFab& cell_centered_data,
                                             int ncomp, const Geometry& geom, Real dir_coord,
                                             Vector<int>& slice_to_full_ba_map, RealBox real_slice) {

        // Get our slice and convert to index space
        real_slice.setLo(dir, dir_coord);
        real_slice.setHi(dir, dir_coord);
        Box slice_box = getIndexBox(real_slice, geom);

        // define the multifab that stores slice
        BoxArray const& ba = cell_centered_data.boxArray();
        const DistributionMapping& dm = cell_centered_data.DistributionMap();
        std::vector< std::pair<int, Box> > isects;
        ba.intersections(slice_box, isects, false, 0);
        Vector<Box> boxes;
        Vector<int> procs;
        for (auto const& is : isects) {
            procs.push_back(dm[is.first]);
            boxes.push_back(is.second);
            slice_to_full_ba_map.push_back(is.first);
        }
        if (!boxes.empty()) {
            BoxArray slice_ba(boxes.data(), static_cast<int>(boxes.size()));
            DistributionMapping slice_dmap(std::move(procs));

            return std::make_unique<MultiFab>(slice_ba, slice_dmap, ncomp, 0,
                                              MFInfo(), FArrayBoxFactory());
        } else {
            return nullptr;
        }
    }
}

namespace amrex
{
    void average_node_to_cellcenter (MultiFab& cc, int dcomp,
         const MultiFab& nd, int scomp, int ncomp, int ngrow)
    {
        IntVect ng_vect(ngrow);
        average_node_to_cellcenter (cc, dcomp, nd, scomp, ncomp, ng_vect);
    }

    void average_node_to_cellcenter (MultiFab& cc, int dcomp,
         const MultiFab& nd, int scomp, int ncomp, IntVect const& ng_vect)
    {
#ifdef AMREX_USE_GPU
        if (Gpu::inLaunchRegion() && cc.isFusingCandidate()) {
            auto const& ccma = cc.arrays();
            auto const& ndma = nd.const_arrays();
            ParallelFor(cc, ng_vect, ncomp,
            [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
            {
                amrex_avg_nd_to_cc(i, j, k, n, ccma[box_no], ndma[box_no], dcomp, scomp);
            });
            Gpu::streamSyncUnlessNoSync();
        } else
#endif
        {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
            for (MFIter mfi(cc,TilingIfNotGPU()); mfi.isValid(); ++mfi)
            {
                const Box bx = mfi.growntilebox(ng_vect);
                Array4<Real> const& ccarr = cc.array(mfi);
                Array4<Real const> const& ndarr = nd.const_array(mfi);

                AMREX_HOST_DEVICE_PARALLEL_FOR_4D( bx, ncomp, i, j, k, n,
                {
                    amrex_avg_nd_to_cc(i, j, k, n, ccarr, ndarr, dcomp, scomp); // NOLINT(readability-suspicious-call-argument)
                });
            }
        }
    }

    void average_edge_to_cellcenter (MultiFab& cc, int dcomp,
        const Vector<const MultiFab*>& edge, int ngrow)
    {
        IntVect ng_vect(ngrow);
        average_edge_to_cellcenter (cc, dcomp, edge, ng_vect);
    }

    void average_edge_to_cellcenter (MultiFab& cc, int dcomp,
        const Vector<const MultiFab*>& edge, IntVect const& ng_vect)
    {
        AMREX_ASSERT(cc.nComp() >= dcomp + AMREX_SPACEDIM);
        AMREX_ASSERT(edge.size() == AMREX_SPACEDIM);
        AMREX_ASSERT(edge[0]->nComp() == 1);
#ifdef AMREX_USE_GPU
        if (Gpu::inLaunchRegion() && cc.isFusingCandidate()) {
            auto const& ccma = cc.arrays();
            AMREX_D_TERM(auto const& exma = edge[0]->const_arrays();,
                         auto const& eyma = edge[1]->const_arrays();,
                         auto const& ezma = edge[2]->const_arrays(););
            ParallelFor(cc, ng_vect,
            [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
            {
                amrex_avg_eg_to_cc(i, j, k, ccma[box_no],
                                   AMREX_D_DECL(exma[box_no], eyma[box_no], ezma[box_no]),
                                   dcomp);
            });
            Gpu::streamSyncUnlessNoSync();
        } else
#endif
        {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
            for (MFIter mfi(cc,TilingIfNotGPU()); mfi.isValid(); ++mfi)
            {
                const Box bx = mfi.growntilebox(ng_vect);
                Array4<Real> const& ccarr = cc.array(mfi);
                AMREX_D_TERM(Array4<Real const> const& exarr = edge[0]->const_array(mfi);,
                             Array4<Real const> const& eyarr = edge[1]->const_array(mfi);,
                             Array4<Real const> const& ezarr = edge[2]->const_array(mfi););

                AMREX_HOST_DEVICE_PARALLEL_FOR_3D( bx, i, j, k,
                {
                    amrex_avg_eg_to_cc(i, j, k, ccarr, AMREX_D_DECL(exarr,eyarr,ezarr), dcomp);
                });
            }
        }
    }

    void average_face_to_cellcenter (MultiFab& cc, int dcomp,
        const Vector<const MultiFab*>& fc, IntVect const& ng_vect)
    {
        average_face_to_cellcenter(cc, dcomp,
            Array<MultiFab const*,AMREX_SPACEDIM>{{AMREX_D_DECL(fc[0],fc[1],fc[2])}},
            ng_vect);
    }

    void average_face_to_cellcenter (MultiFab& cc, int dcomp,
        const Vector<const MultiFab*>& fc, int ngrow)
    {
        average_face_to_cellcenter(cc, dcomp,
            Array<MultiFab const*,AMREX_SPACEDIM>{{AMREX_D_DECL(fc[0],fc[1],fc[2])}},
            ngrow);
    }

    void average_face_to_cellcenter (MultiFab& cc, const Vector<const MultiFab*>& fc,
                                     const Geometry& geom)
    {
        average_face_to_cellcenter(cc,
                                   Array<MultiFab const*,AMREX_SPACEDIM>
                                   {{AMREX_D_DECL(fc[0],fc[1],fc[2])}},
                                   geom);
    }

    void average_face_to_cellcenter (MultiFab& cc,
                                     const Array<const MultiFab*,AMREX_SPACEDIM>& fc,
                                     const Geometry& geom)
    {
        AMREX_ASSERT(cc.nComp() >= AMREX_SPACEDIM);
        AMREX_ASSERT(fc[0]->nComp() == 1); // We only expect fc to have the gradient perpendicular to the face

        const GeometryData gd = geom.data();
        amrex::ignore_unused(gd);

#ifdef AMREX_USE_GPU
        if (Gpu::inLaunchRegion() && cc.isFusingCandidate()) {
            auto const& ccma = cc.arrays();
            AMREX_D_TERM(auto const& fxma = fc[0]->const_arrays();,
                         auto const& fyma = fc[1]->const_arrays();,
                         auto const& fzma = fc[2]->const_arrays(););
            ParallelFor(cc,
            [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
            {
                amrex_avg_fc_to_cc(i,j,k, ccma[box_no], AMREX_D_DECL(fxma[box_no],
                                                                     fyma[box_no],
                                                                     fzma[box_no]),
                                   0
#if (AMREX_SPACEDIM == 1)
                                   , gd
#endif
                                   );
            });
            Gpu::streamSyncUnlessNoSync();
        } else
#endif
        {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
            for (MFIter mfi(cc,TilingIfNotGPU()); mfi.isValid(); ++mfi)
            {
                const Box bx = mfi.tilebox();
                Array4<Real> const& ccarr = cc.array(mfi);
                AMREX_D_TERM(Array4<Real const> const& fxarr = fc[0]->const_array(mfi);,
                             Array4<Real const> const& fyarr = fc[1]->const_array(mfi);,
                             Array4<Real const> const& fzarr = fc[2]->const_array(mfi););

#if (AMREX_SPACEDIM == 1)
                AMREX_HOST_DEVICE_PARALLEL_FOR_3D( bx, i, j, k,
                {
                    amrex_avg_fc_to_cc(i,j,k, ccarr, fxarr, 0, gd);
                });
#else
                AMREX_HOST_DEVICE_PARALLEL_FOR_3D( bx, i, j, k,
                {
                    amrex_avg_fc_to_cc(i,j,k, ccarr, AMREX_D_DECL(fxarr,fyarr,fzarr), 0);
                });
#endif
            }
        }
    }

    void average_cellcenter_to_face (const Vector<MultiFab*>& fc, const MultiFab& cc,
                                     const Geometry& geom, int ncomp, bool use_harmonic_averaging, int ngrow)
    {
        average_cellcenter_to_face(Array<MultiFab*,AMREX_SPACEDIM>{{AMREX_D_DECL(fc[0],fc[1],fc[2])}},
                                   cc, geom, ncomp, use_harmonic_averaging, ngrow);
    }


    void average_cellcenter_to_face (const Array<MultiFab*,AMREX_SPACEDIM>& fc, const MultiFab& cc,
                                    const Geometry& geom, int ncomp, bool use_harmonic_averaging, int ngrow)
    {
        IntVect ng_vect(ngrow);
        average_cellcenter_to_face(fc, cc, geom, ncomp, use_harmonic_averaging,
                                   Array<IntVect,AMREX_SPACEDIM>{{AMREX_D_DECL(ng_vect,ng_vect,ng_vect)}});
    }

    void average_cellcenter_to_face (const Array<MultiFab*,AMREX_SPACEDIM>& fc,
                                     const MultiFab& cc,
                                     const Geometry& geom,
                                     int ncomp,
                                     bool use_harmonic_averaging,
                                     const Array<IntVect, AMREX_SPACEDIM>& ng_vects)
    {
        AMREX_ASSERT(cc.nComp() == ncomp);
        AMREX_ASSERT(cc.nGrowVect().allGE(ng_vects[0]+IntVect(AMREX_D_DECL(1,0,0))));
        AMREX_ASSERT(fc[0]->nComp() == ncomp); // We only expect fc to have the gradient perpendicular to the face
        AMREX_ASSERT(fc[0]->nGrowVect().allGE(ng_vects[0]));
#if (AMREX_SPACEDIM >= 2)
        AMREX_ASSERT(cc.nGrowVect().allGE(ng_vects[1]+IntVect(AMREX_D_DECL(0,1,0))));
        AMREX_ASSERT(fc[1]->nComp() == ncomp); // We only expect fc to have the gradient perpendicular to the face
        AMREX_ASSERT(fc[1]->nGrowVect().allGE(ng_vects[1]));
#endif
#if (AMREX_SPACEDIM == 3)
        AMREX_ASSERT(cc.nGrowVect().allGE(ng_vects[2]+IntVect(AMREX_D_DECL(0,0,1))));
        AMREX_ASSERT(fc[2]->nComp() == ncomp); // We only expect fc to have the gradient perpendicular to the face
        AMREX_ASSERT(fc[2]->nGrowVect().allGE(ng_vects[2]));
#endif


#if (AMREX_SPACEDIM == 1)
        const GeometryData& gd = geom.data();
        if (use_harmonic_averaging) {
            AMREX_ASSERT(gd.Coord() == 0);
        }
#else
        amrex::ignore_unused(geom);
#endif

#ifdef AMREX_USE_GPU
        if (Gpu::inLaunchRegion() && cc.isFusingCandidate()) {
            auto const& ccma = cc.const_arrays();
            AMREX_D_TERM(auto const& fxma = fc[0]->arrays();,
                         auto const& fyma = fc[1]->arrays();,
                         auto const& fzma = fc[2]->arrays(););
            IntVect ng_foo(0);
            for (auto const& iv : ng_vects) {
                ng_foo.max(iv);
            }
            MultiFab foo(amrex::convert(cc.boxArray(),IntVect(1)), cc.DistributionMap(), 1, ng_foo,
                         MFInfo().SetAlloc(false));
            IntVect ng = -cc.nGrowVect();
            GpuArray<IntVect,AMREX_SPACEDIM> ngv{AMREX_D_DECL(ng_vects[0], ng_vects[1], ng_vects[2])};
            ParallelFor(foo, ng_foo, ncomp,
            [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
            {
                Box ccbx(ccma[box_no]);
                ccbx.grow(ng);
                AMREX_D_TERM(Box const& xbx = grow(amrex::surroundingNodes(ccbx,0), ngv[0]);,
                             Box const& ybx = grow(amrex::surroundingNodes(ccbx,1), ngv[1]);,
                             Box const& zbx = grow(amrex::surroundingNodes(ccbx,2), ngv[2]););
#if (AMREX_SPACEDIM == 1)
                amrex_avg_cc_to_fc(i,j,k,n, xbx, fxma[box_no], ccma[box_no], gd, use_harmonic_averaging);
#else
                amrex_avg_cc_to_fc(i,j,k,n, AMREX_D_DECL(xbx,ybx,zbx),
                                   AMREX_D_DECL(fxma[box_no],fyma[box_no],fzma[box_no]),
                                   ccma[box_no], use_harmonic_averaging);
#endif
            });
            Gpu::streamSyncUnlessNoSync();
        } else
#endif
        {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
            for (MFIter mfi(cc,TilingIfNotGPU()); mfi.isValid(); ++mfi)
            {
                AMREX_D_TERM(const Box& xbx = mfi.grownnodaltilebox(0, ng_vects[0]);,
                             const Box& ybx = mfi.grownnodaltilebox(1, ng_vects[1]);,
                             const Box& zbx = mfi.grownnodaltilebox(2, ng_vects[2]););
                const auto& index_bounds = amrex::getIndexBounds(AMREX_D_DECL(xbx,ybx,zbx));

                AMREX_D_TERM(Array4<Real> const& fxarr = fc[0]->array(mfi);,
                             Array4<Real> const& fyarr = fc[1]->array(mfi);,
                             Array4<Real> const& fzarr = fc[2]->array(mfi););
                Array4<Real const> const& ccarr = cc.const_array(mfi);

#if (AMREX_SPACEDIM == 1)
                AMREX_HOST_DEVICE_PARALLEL_FOR_4D(index_bounds, ncomp, i, j, k, n,
                {
                    amrex_avg_cc_to_fc(i,j,k,n, xbx, fxarr, ccarr, gd, use_harmonic_averaging);
                });
#else
                AMREX_HOST_DEVICE_PARALLEL_FOR_4D(index_bounds, ncomp, i, j, k, n,
                {
                    amrex_avg_cc_to_fc(i,j,k,n, AMREX_D_DECL(xbx,ybx,zbx),
                                       AMREX_D_DECL(fxarr,fyarr,fzarr), ccarr,
                                       use_harmonic_averaging);
                });
#endif
            }
        }
    }

// *************************************************************************************************************

    void average_down (const MultiFab& S_fine, MultiFab& S_crse,
                       const Geometry& fgeom, const Geometry& cgeom,
                       int scomp, int ncomp, int rr)
    {
         average_down(S_fine,S_crse,fgeom,cgeom,scomp,ncomp,rr*IntVect::TheUnitVector());
    }

    void average_down (const MultiFab& S_fine, MultiFab& S_crse,
                       const Geometry& fgeom, const Geometry& cgeom,
                       int scomp, int ncomp, const IntVect& ratio)
    {
        amrex::ignore_unused(fgeom,cgeom);

        BL_PROFILE("amrex::average_down_w_geom");

        if (S_fine.is_nodal() || S_crse.is_nodal())
        {
            amrex::Error("Can't use amrex::average_down for nodal MultiFab!");
        }

#if (AMREX_SPACEDIM == 3)
        amrex::average_down(S_fine, S_crse, scomp, ncomp, ratio);
#else

        AMREX_ASSERT(S_crse.nComp() == S_fine.nComp() &&
                     S_fine.is_cell_centered() && S_crse.is_cell_centered());

        [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};

        //
        // Coarsen() the fine stuff on processors owning the fine data.
        //
        const BoxArray& fine_BA = S_fine.boxArray();
        const DistributionMapping& fine_dm = S_fine.DistributionMap();
        BoxArray crse_S_fine_BA = fine_BA;
        crse_S_fine_BA.coarsen(ratio);

        MultiFab crse_S_fine(crse_S_fine_BA,fine_dm,ncomp,0,
                             MFInfo().SetArena(The_Async_Arena()),FArrayBoxFactory());

        MultiFab fvolume;
        fgeom.GetVolume(fvolume, fine_BA, fine_dm, 0);

#ifdef AMREX_USE_GPU
        if (Gpu::inLaunchRegion() && crse_S_fine.isFusingCandidate()) {
            auto const& crsema = crse_S_fine.arrays();
            auto const& finema = S_fine.const_arrays();
            auto const& finevolma = fvolume.const_arrays();
            ParallelFor(crse_S_fine, IntVect(0), ncomp,
            [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
            {
                amrex_avgdown_with_vol(i,j,k,n,crsema[box_no],finema[box_no],finevolma[box_no],
                                       0,scomp,ratio);
            });
        } else
#endif
        {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
            for (MFIter mfi(crse_S_fine,TilingIfNotGPU()); mfi.isValid(); ++mfi)
            {
                //  NOTE: The tilebox is defined at the coarse level.
                const Box& bx = mfi.tilebox();
                Array4<Real> const& crsearr = crse_S_fine.array(mfi);
                Array4<Real const> const& finearr = S_fine.const_array(mfi);
                Array4<Real const> const& finevolarr = fvolume.const_array(mfi);

                AMREX_HOST_DEVICE_PARALLEL_FOR_4D(bx, ncomp, i, j, k, n,
                {
                    amrex_avgdown_with_vol(i,j,k,n,crsearr,finearr,finevolarr,0,scomp,ratio);
                });
            }
        }

        S_crse.ParallelCopy(crse_S_fine,0,scomp,ncomp);
#endif
   }

    void sum_fine_to_coarse (const MultiFab& S_fine, MultiFab& S_crse,
                             int scomp, int ncomp, const IntVect& ratio,
                             const Geometry& cgeom, const Geometry& /*fgeom*/)
    {
        AMREX_ASSERT(S_crse.nComp() == S_fine.nComp());

        const IntVect nGrow = S_fine.nGrowVect() / ratio;
        AMREX_ASSERT((nGrow*ratio) == S_fine.nGrowVect());

        [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};

        //
        // Coarsen() the fine stuff on processors owning the fine data.
        //
        BoxArray crse_S_fine_BA = S_fine.boxArray(); crse_S_fine_BA.coarsen(ratio);

        MultiFab crse_S_fine(crse_S_fine_BA, S_fine.DistributionMap(), ncomp, nGrow,
                             MFInfo().SetArena(The_Async_Arena()), FArrayBoxFactory());

#ifdef AMREX_USE_GPU
        if (Gpu::inLaunchRegion() && crse_S_fine.isFusingCandidate()) {
            auto const& crsema = crse_S_fine.arrays();
            auto const& finema = S_fine.const_arrays();
            ParallelFor(crse_S_fine, nGrow, ncomp,
            [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
            {
                amrex_avgdown(i,j,k,n,crsema[box_no],finema[box_no],0,scomp,ratio);
            });
        } else
#endif
        {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
            for (MFIter mfi(crse_S_fine, TilingIfNotGPU()); mfi.isValid(); ++mfi)
            {
                //  NOTE: The tilebox is defined at the coarse level.
                const Box& bx = mfi.growntilebox(nGrow);
                Array4<Real> const& crsearr = crse_S_fine.array(mfi);
                Array4<Real const> const& finearr = S_fine.const_array(mfi);

                AMREX_HOST_DEVICE_PARALLEL_FOR_4D(bx, ncomp, i, j, k, n,
                {
                    amrex_avgdown(i,j,k,n,crsearr,finearr,0,scomp,ratio);
                });
            }
        }

        S_crse.ParallelCopy(crse_S_fine, 0, scomp, ncomp, nGrow, IntVect(0),
                            cgeom.periodicity(), FabArrayBase::ADD);
    }

    //! Average fine edge-based MultiFab onto crse edge-based MultiFab.
    //! This routine does NOT assume that the crse BoxArray is a coarsened version of the fine BoxArray.
    void average_down_edges (const Vector<const MultiFab*>& fine, const Vector<MultiFab*>& crse,
                             const IntVect& ratio, int ngcrse)
    {
        [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};
        for (int idim = 0; idim < AMREX_SPACEDIM; ++idim)
        {
            average_down_edges(*fine[idim], *crse[idim], ratio, ngcrse);
        }
    }

    void average_down_edges (const Array<const MultiFab*,AMREX_SPACEDIM>& fine,
                             const Array<MultiFab*,AMREX_SPACEDIM>& crse,
                             const IntVect& ratio, int ngcrse)
    {
        [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};
        for (int idim = 0; idim < AMREX_SPACEDIM; ++idim)
        {
            average_down_edges(*fine[idim], *crse[idim], ratio, ngcrse);
        }
    }

    void average_down_edges (const MultiFab& fine, MultiFab& crse,
                             const IntVect& ratio, int ngcrse)
    {
        AMREX_ASSERT(crse.nComp() == fine.nComp());
        AMREX_ASSERT(fine.ixType() == crse.ixType());
        const auto type = fine.ixType();
        int dir;
        for (dir = 0; dir < AMREX_SPACEDIM; ++dir) {
            if (type.cellCentered(dir)) { break; }
        }
        auto tmptype = type;
        tmptype.set(dir);
        if (dir >= AMREX_SPACEDIM || !tmptype.nodeCentered()) {
            amrex::Abort("average_down_edges: not edge index type");
        }
        const int ncomp = crse.nComp();
        if (isMFIterSafe(fine, crse))
        {
#ifdef AMREX_USE_GPU
            if (Gpu::inLaunchRegion() && crse.isFusingCandidate()) {
                auto const& crsema = crse.arrays();
                auto const& finema = fine.const_arrays();
                ParallelFor(crse, IntVect(ngcrse), ncomp,
                [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
                {
                    amrex_avgdown_edges(i,j,k,n, crsema[box_no], finema[box_no], 0, 0, ratio, dir);
                });
                Gpu::streamSyncUnlessNoSync();
            } else
#endif
            {
#ifdef AMREX_USE_OMP
#pragma omp parallel if(Gpu::notInLaunchRegion())
#endif
                for (MFIter mfi(crse,TilingIfNotGPU()); mfi.isValid(); ++mfi)
                {
                    const Box& bx = mfi.growntilebox(ngcrse);
                    Array4<Real> const& crsearr = crse.array(mfi);
                    Array4<Real const> const& finearr = fine.const_array(mfi);

                    AMREX_HOST_DEVICE_PARALLEL_FOR_4D(bx, ncomp, i, j, k, n,
                    {
                        amrex_avgdown_edges(i,j,k,n, crsearr, finearr, 0, 0, ratio, dir);
                    });
                }
            }
        }
        else
        {
            [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};
            MultiFab ctmp(amrex::coarsen(fine.boxArray(),ratio), fine.DistributionMap(),
                          ncomp, ngcrse, MFInfo().SetArena(The_Async_Arena()), FArrayBoxFactory());
            average_down_edges(fine, ctmp, ratio, ngcrse);
            crse.ParallelCopy(ctmp,0,0,ncomp,ngcrse,ngcrse);
        }
    }

    void print_state(const MultiFab& mf, const IntVect& cell, const int n, const IntVect& ng)
    {
        printCell(mf, cell, n, ng);
    }

    void writeFabs (const MultiFab& mf, const std::string& name)
    {
        writeFabs (mf, 0, mf.nComp(), name);
    }

    void writeFabs (const MultiFab& mf, int comp, int ncomp, const std::string& name)
    {
        for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
            std::ofstream ofs(name+"-fab-"+std::to_string(mfi.index()));
            mf[mfi].writeOn(ofs, comp, ncomp);
        }
    }

    MultiFab ToMultiFab (const iMultiFab& imf)
    {
        return amrex::cast<MultiFab>(imf);
    }

    FabArray<BaseFab<Long> > ToLongMultiFab (const iMultiFab& imf)
    {
        return amrex::cast<FabArray<BaseFab<Long> > > (imf);
    }

    std::unique_ptr<MultiFab> get_slice_data(int dir, Real coord, const MultiFab& cc, const Geometry& geom, int start_comp, int ncomp, bool interpolate, RealBox const& bnd_rbx) {

        BL_PROFILE("amrex::get_slice_data");

        if (interpolate) {
            AMREX_ASSERT(cc.nGrowVect().allGE(1));
        }

        const auto geomdata = geom.data();
        RealBox real_slice;
        if (bnd_rbx.ok()) {
            real_slice = bnd_rbx;
        } else {
            real_slice = geom.ProbDomain();
        }

        Vector<int> slice_to_full_ba_map;
        std::unique_ptr<MultiFab> slice = allocateSlice(dir, cc, ncomp, geom, coord, slice_to_full_ba_map, real_slice);

        if (!slice) {
            return nullptr;
        }

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(*slice, TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            int slice_gid = mfi.index();
            int full_gid = slice_to_full_ba_map[slice_gid];
            auto& slice_fab = (*slice)[mfi];
            auto const& full_fab = cc[full_gid];
            Array4<Real> const& slice_arr = slice_fab.array();
            Array4<Real const> const& full_arr = full_fab.const_array();

            const Box& tile_box  = mfi.tilebox();

            if (interpolate)
            {
                AMREX_LAUNCH_HOST_DEVICE_LAMBDA( tile_box, thread_box,
                {
                    amrex_fill_slice_interp(thread_box, slice_arr, full_arr,
                                            0, start_comp, ncomp,
                                            dir, coord, geomdata);
                });
            }
            else
            {
                slice_fab.copy<RunOn::Device>(full_fab, tile_box, start_comp, tile_box, 0, ncomp);
            }
        }

        return slice;
    }

    iMultiFab makeFineMask (const BoxArray& cba, const DistributionMapping& cdm,
                            const BoxArray& fba, const IntVect& ratio,
                            int crse_value, int fine_value, MFInfo const& info)
    {
        return makeFineMask(cba, cdm, IntVect{0}, fba, ratio, Periodicity::NonPeriodic(),
                            crse_value, fine_value, info);
    }

    namespace {
    template <typename FAB>
    void makeFineMask_doit (FabArray<FAB>& mask, const BoxArray& fba,
                            const IntVect& ratio, Periodicity const& period,
                            typename FAB::value_type crse_value,
                            typename FAB::value_type fine_value)
    {
        [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};
        using value_type = typename FAB::value_type;

        Vector<Array4BoxTag<value_type> > tags;

        bool run_on_gpu = Gpu::inLaunchRegion();
        amrex::ignore_unused(run_on_gpu, tags);

        const BoxArray& cfba = amrex::coarsen(fba,ratio);
        const std::vector<IntVect>& pshifts = period.shiftIntVect();
#ifdef AMREX_USE_OMP
#pragma omp parallel if (!run_on_gpu)
#endif
        {
            std::vector <std::pair<int,Box> > isects;
            for (MFIter mfi(mask); mfi.isValid(); ++mfi)
            {
                const Box& bx = mfi.fabbox();
                Array4<value_type> const& arr = mask.array(mfi);
                auto& fab = mask[mfi];

                AMREX_HOST_DEVICE_PARALLEL_FOR_3D(bx, i, j, k,
                {
                    arr(i,j,k) = crse_value;
                });

                for (const auto& iv : pshifts) {
                    cfba.intersections(bx+iv, isects);
                    for (const auto& is : isects) {
                        Box const& b = is.second-iv;
#ifdef AMREX_USE_GPU
                        if (run_on_gpu) {
                            tags.push_back(Array4BoxTag<value_type>{.dfab = arr, .dbox = b});
                        } else
#endif
                        {
                            fab.template setVal<RunOn::Host>(fine_value, b);
                        }
                    }
                }
            }
        }

#ifdef AMREX_USE_GPU
        amrex::ParallelFor(tags, 1,
        [=] AMREX_GPU_DEVICE (int i, int j, int k, int n,
                              Array4BoxTag<value_type> const& tag) noexcept
        {
            tag.dfab(i,j,k,n) = fine_value;
        });
#endif
    }
    }

    iMultiFab makeFineMask (const BoxArray& cba, const DistributionMapping& cdm,
                            const IntVect& cnghost, const BoxArray& fba, const IntVect& ratio,
                            Periodicity const& period, int crse_value, int fine_value,
                            MFInfo const& info)
    {
        iMultiFab mask(cba, cdm, 1, cnghost, info);
        makeFineMask_doit(mask, fba, ratio, period, crse_value, fine_value);
        return mask;
    }

    MultiFab makeFineMask (const BoxArray& cba, const DistributionMapping& cdm,
                           const BoxArray& fba, const IntVect& ratio,
                           Real crse_value, Real fine_value,
                           MFInfo const& info)
    {
        MultiFab mask(cba, cdm, 1, 0, info);
        makeFineMask_doit(mask, fba, ratio, Periodicity::NonPeriodic(), crse_value, fine_value);
        return mask;
    }

    void computeDivergence (MultiFab& divu, const Array<MultiFab const*,AMREX_SPACEDIM>& umac,
                            const Geometry& geom)
    {
        AMREX_D_TERM(AMREX_ASSERT(divu.nComp()==umac[0]->nComp());,
                     AMREX_ASSERT(divu.nComp()==umac[1]->nComp());,
                     AMREX_ASSERT(divu.nComp()==umac[2]->nComp()));

#if (AMREX_SPACEDIM < 3)
        [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};
        const auto& ba = divu.boxArray();
        const auto& dm = divu.DistributionMap();
        MultiFab volume, areax;
#if (AMREX_SPACEDIM == 2)
        MultiFab areay;
#endif
        if (!geom.IsCartesian()) {
            geom.GetVolume(volume, ba, dm, 0);
            geom.GetFaceArea(areax, ba, dm, 0, 0);
#if (AMREX_SPACEDIM == 2)
            geom.GetFaceArea(areay, ba, dm, 1, 0);
#endif
        }
#endif

        const GpuArray<Real,AMREX_SPACEDIM> dxinv = geom.InvCellSizeArray();

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(divu,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.tilebox();
            Array4<Real> const& divuarr = divu.array(mfi);
            AMREX_D_TERM(Array4<Real const> const& uarr = umac[0]->const_array(mfi);,
                         Array4<Real const> const& varr = umac[1]->const_array(mfi);,
                         Array4<Real const> const& warr = umac[2]->const_array(mfi););

#if (AMREX_SPACEDIM < 3)
            if (!geom.IsCartesian()) {
                Array4<Real const> const&  ax =  areax.array(mfi);
#if (AMREX_SPACEDIM == 2)
                Array4<Real const> const&  ay =  areay.array(mfi);
#endif
                Array4<Real const> const& vol = volume.array(mfi);

                AMREX_LAUNCH_HOST_DEVICE_LAMBDA (bx, tbx,
                {
                    amrex_compute_divergence_rz(tbx,divuarr,AMREX_D_DECL(uarr,varr,warr),
                                                AMREX_D_DECL(ax,ay,az),vol);
                });
            } else
#endif
            {
                AMREX_LAUNCH_HOST_DEVICE_LAMBDA (bx, tbx,
                {
                    amrex_compute_divergence(tbx,divuarr,AMREX_D_DECL(uarr,varr,warr),dxinv);
                });
            }
        }
    }

    void computeGradient (MultiFab& grad,  const Array<MultiFab const*,AMREX_SPACEDIM>& umac,
                          const Geometry& geom)
    {
        AMREX_ASSERT(grad.nComp() >= AMREX_SPACEDIM);

        const GpuArray<Real,AMREX_SPACEDIM> dxinv = geom.InvCellSizeArray();

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(grad,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.tilebox();
            const auto& gradfab = grad.array(mfi);
            AMREX_D_TERM(const auto& ufab = umac[0]->const_array(mfi);,
                         const auto& vfab = umac[1]->const_array(mfi);,
                         const auto& wfab = umac[2]->const_array(mfi););
            AMREX_LAUNCH_HOST_DEVICE_LAMBDA (bx, tbx,
            {
                amrex_compute_gradient(tbx,gradfab,AMREX_D_DECL(ufab,vfab,wfab),dxinv);
            });
        }
    }

    MultiFab periodicShift (MultiFab const& mf, IntVect const& offset,
                            Periodicity const& period)
    {
        MultiFab r(mf.boxArray(), mf.DistributionMap(), mf.nComp(), 0);

        BoxList bl = mf.boxArray().boxList();
        for (auto& b : bl) {
            b.shift(offset);
        }
        BoxArray nba(std::move(bl));
        MultiFab nmf(nba, mf.DistributionMap(), mf.nComp(), 0, MFInfo().SetAlloc(false));

        for (MFIter mfi(r, MFItInfo().DisableDeviceSync()); mfi.isValid(); ++mfi) {
            auto const& rfab = r[mfi];
            nmf.setFab(mfi, FArrayBox(amrex::shift(rfab.box(),offset), rfab.nComp(),
                                      rfab.dataPtr()));
        }

        nmf.ParallelCopy(mf, period);

        return r;
    }


    Gpu::HostVector<Real> sumToLine (MultiFab const& mf, int icomp, int ncomp,
                                     Box const& domain, int direction, bool local)
    {
        Box const dom = amrex::convert(domain, mf.ixType());
        int const dlo = dom.smallEnd(direction);
        int n1d = dom.length(direction) * ncomp;
        Gpu::HostVector<Real> hv(n1d);

#ifdef AMREX_USE_GPU
        if (Gpu::inLaunchRegion())
        {
            Gpu::DeviceVector<Real> dv(hv.size(), Real(0.0));
            Real* p = dv.data();

            for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
                Box const b = mfi.validbox() & dom;
                if (!b.ok()) { continue; }
                const auto lo = amrex::lbound(b);
                const auto len = amrex::length(b);
                auto const& fab = mf.const_array(mfi);

                int n2d, n2dx;
                if (direction == 0) {
                    n2d = len.y * len.z;
                    n2dx = len.y;
                } else if (direction == 1) {
                    n2d = len.x * len.z;
                    n2dx = len.x;
                } else {
                    n2d = len.x * len.y;
                    n2dx = len.x;
                }
                int n2dblocks = (n2d+AMREX_GPU_MAX_THREADS-1)/AMREX_GPU_MAX_THREADS;
                int nblocks = n2dblocks * b.length(direction);
                const Math::FastDivmodU32 fdm_n2dblocks(n2dblocks);
                const Math::FastDivmodU32 fdm_n2dx(n2dx);
#ifdef AMREX_USE_SYCL
                std::size_t shared_mem_byte = sizeof(Real)
                    * std::max(Gpu::Device::warp_size, AMREX_GPU_MAX_THREADS/Gpu::Device::warp_size);
                amrex::launch<AMREX_GPU_MAX_THREADS>(nblocks, shared_mem_byte, Gpu::gpuStream(),
                              [=] AMREX_GPU_DEVICE (Gpu::Handler const& h) noexcept
#else
                amrex::launch<AMREX_GPU_MAX_THREADS>(nblocks, Gpu::gpuStream(),
                              [=] AMREX_GPU_DEVICE () noexcept
#endif
                {
#ifdef AMREX_USE_SYCL
                    auto const blockIdxx = std::uint32_t(h.blockIdx());
                    auto const threadIdxx = int(h.threadIdx());
#else
                    auto const blockIdxx = std::uint32_t(blockIdx.x);
                    auto const threadIdxx = int(threadIdx.x);
#endif
                    std::uint32_t quot, rem;
                    fdm_n2dblocks(quot, rem, blockIdxx);
                    const int i1d = int(quot);
                    const int i2d = threadIdxx + AMREX_GPU_MAX_THREADS*int(rem);
                    fdm_n2dx(quot, rem, std::uint32_t(i2d));
                    const int i2dy = int(quot);
                    const int i2dx = int(rem);
                    int i, j, k, idir;
                    if (direction == 0) {
                        i = i1d  + lo.x;
                        j = i2dx + lo.y;
                        k = i2dy + lo.z;
                        idir = i;
                    } else if (direction == 1) {
                        i = i2dx + lo.x;
                        j = i1d  + lo.y;
                        k = i2dy + lo.z;
                        idir = j;
                    } else {
                        i = i2dx + lo.x;
                        j = i2dy + lo.y;
                        k = i1d  + lo.z;
                        idir = k;
                    }
                    for (int n = 0; n < ncomp; ++n) {
                        Real r = (i2d < n2d) ? fab(i,j,k,n+icomp) : Real(0.0);
#ifdef AMREX_USE_SYCL
                        Gpu::deviceReduceSum_full(p+n+ncomp*(idir-dlo), r, h);
#else
                        Gpu::deviceReduceSum_full(p+n+ncomp*(idir-dlo), r);
#endif
                    }
                });
            }

            Gpu::copyAsync(Gpu::deviceToHost, dv.begin(), dv.end(), hv.begin());
            Gpu::streamSynchronize();
        }
        else
#endif
        {
            for (auto& x : hv) {
                x = Real(0.0);
            }

            Vector<Gpu::HostVector<Real> > other_hv(OpenMP::get_max_threads()-1);

            Vector<Real*> pp(OpenMP::get_max_threads());
            if (!pp.empty()) {
                pp[0] = hv.data();
            }
            for (int i = 1; i < OpenMP::get_max_threads(); ++i) {
                other_hv[i-1].resize(n1d, Real(0.0));
                pp[i] = other_hv[i-1].data();
            }

#ifdef AMREX_USE_OMP
#pragma omp parallel
#endif
            for (MFIter mfi(mf,true); mfi.isValid(); ++mfi) {
                Box const b = mfi.tilebox() & dom;
                if (!b.ok()) { continue; }
                auto const& fab = mf.const_array(mfi);
                Real * AMREX_RESTRICT p = pp[OpenMP::get_thread_num()];
                if (direction == 0) {
                    amrex::LoopOnCpu(b, ncomp, [&] (int i, int j, int k, int n) noexcept
                    {
                        p[n+ncomp*(i-dlo)] += fab(i,j,k,n+icomp);
                    });
                } else if (direction == 1) {
                    amrex::LoopOnCpu(b, ncomp, [&] (int i, int j, int k, int n) noexcept
                    {
                        p[n+ncomp*(j-dlo)] += fab(i,j,k,n+icomp);
                    });
                } else {
                    amrex::LoopOnCpu(b, ncomp, [&] (int i, int j, int k, int n) noexcept
                    {
                        p[n+ncomp*(k-dlo)] += fab(i,j,k,n+icomp);
                    });
                }
            }

            if (! other_hv.empty()) {
#ifdef AMREX_USE_OMP
#pragma omp parallel for
#endif
                for (int i = 0; i < n1d; ++i) {
                    for (auto const& v : other_hv) {
                        hv[i] += v[i];
                    }
                }
            }
        }

        if (!local) {
            ParallelAllReduce::Sum(hv.data(), static_cast<int>(hv.size()),
                                   ParallelContext::CommunicatorSub());
        }
        return hv;
    }

    Real volumeWeightedSum (Vector<MultiFab const*> const& mf, int icomp,
                            Vector<Geometry> const& geom,
                            Vector<IntVect> const& ratio,
                            bool local)
    {
        // No sync at the end: reduce_data.value() below waits for the GPU.
        [[maybe_unused]] Gpu::StreamOrderedRegion stream_ordered{};
        ReduceOps<ReduceOpSum> reduce_op;
        ReduceData<Real> reduce_data(reduce_op);

#ifdef AMREX_USE_EB
        bool has_eb = !(mf[0]->isAllRegular());
#endif

        int nlevels = static_cast<int>(mf.size());
        for (int ilev = 0; ilev < nlevels-1; ++ilev) {
            iMultiFab mask = makeFineMask(*mf[ilev], *mf[ilev+1], IntVect(0),
                                          ratio[ilev],Periodicity::NonPeriodic(),
                                          0, 1,
                                          MFInfo().SetArena(The_Async_Arena()));
            auto const& m = mask.const_arrays();
            auto const& a = mf[ilev]->const_arrays();
            auto const dx = geom[ilev].CellSizeArray();
            Real dv = AMREX_D_TERM(dx[0],*dx[1],*dx[2]);
#ifdef AMREX_USE_EB
            if (has_eb) {
                AMREX_ASSERT(mf[ilev]->hasEBFabFactory());
                auto const& f = dynamic_cast<EBFArrayBoxFactory const&>
                    (mf[ilev]->Factory());
                auto const& vfrac = f.getVolFrac();
                auto const& va = vfrac.const_arrays();
                reduce_op.eval(*mf[ilev], IntVect(0), reduce_data,
                [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
                               -> Real
                {
                    return m[box_no](i,j,k) ? Real(0.)
                        : dv*a[box_no](i,j,k,icomp)*va[box_no](i,j,k);
                });
            } else
#endif
            {
#if (AMREX_SPACEDIM == 1)
                if (geom[ilev].IsSPHERICAL()) {
                    const auto rlo = geom[ilev].ProbLo(0);
                    reduce_op.eval(*mf[ilev], IntVect(0), reduce_data,
                    [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k)
                                   noexcept -> Real
                    {
                        if (m[box_no](i,j,k)) {
                            return Real(0.);
                        } else {
                            constexpr Real pi = std::numbers::pi_v<Real>;
                            Real ri = rlo + dx[0]*Real(i);
                            Real ro = ri + dx[0];
                            return Real(4./3.)*pi*(ro-ri)*(ro*ro+ro*ri+ri*ri)
                                * a[box_no](i,j,k,icomp);
                        }
                    });
                } else if (geom[ilev].IsRZ()) {
                    const auto rlo = geom[ilev].ProbLo(0);
                    reduce_op.eval(*mf[ilev], IntVect(0), reduce_data,
                    [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k)
                                   noexcept -> Real
                    {
                        if (m[box_no](i,j,k)) {
                            return Real(0.);
                        } else {
                            constexpr Real pi = std::numbers::pi_v<Real>;
                            Real ri = rlo + dx[0]*Real(i);
                            Real ro = ri + dx[0];
                            return pi*dx[0]*(ro+ri) * a[box_no](i,j,k,icomp);
                        }
                    });
                } else
#elif (AMREX_SPACEDIM == 2)
                if (geom[ilev].IsRZ()) {
                    const auto rlo = geom[ilev].ProbLo(0);
                    reduce_op.eval(*mf[ilev], IntVect(0), reduce_data,
                    [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k)
                                   noexcept -> Real
                    {
                        if (m[box_no](i,j,k)) {
                            return Real(0.);
                        } else {
                            Real ri = rlo + dx[0]*Real(i);
                            Real ro = ri + dx[0];
                            constexpr Real pi = std::numbers::pi_v<Real>;
                            return pi*dx[1]*dx[0]*(ro+ri)
                                * a[box_no](i,j,k,icomp);
                        }
                    });
                } else if (geom[ilev].IsSPHERICAL()) {
                    const auto rlo = geom[ilev].ProbLo(0);
                    const auto tlo = geom[ilev].ProbLo(1);
                    reduce_op.eval(*mf[ilev], IntVect(0), reduce_data,
                    [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k)
                                   noexcept -> Real
                    {
                        if (m[box_no](i,j,k)) {
                            return Real(0.);
                        } else {
                            constexpr Real pi = std::numbers::pi_v<Real>;
                            Real ri = rlo + dx[0]*Real(i);
                            Real ro = ri + dx[0];
                            Real ti = tlo + dx[1]*Real(j);
                            Real to = ti + dx[1];
                            return Real(2./3.)*pi*(ro-ri)*(ro*ro+ro*ri+ri*ri)
                                * (std::cos(ti)-std::cos(to))
                                * a[box_no](i,j,k,icomp);
                        }
                    });
                } else
#endif
                {
                    reduce_op.eval(*mf[ilev], IntVect(0), reduce_data,
                    [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k)
                                   noexcept -> Real
                    {
                        return m[box_no](i,j,k) ? Real(0.)
                            : dv*a[box_no](i,j,k,icomp);
                    });
                }
            }
        }

        auto const& a = mf.back()->const_arrays();
        auto const dx = geom[nlevels-1].CellSizeArray();
        Real dv = AMREX_D_TERM(dx[0],*dx[1],*dx[2]);
#ifdef AMREX_USE_EB
        if (has_eb) {
            AMREX_ASSERT(mf.back()->hasEBFabFactory());
            auto const& f = dynamic_cast<EBFArrayBoxFactory const&>
                (mf.back()->Factory());
            auto const& vfrac = f.getVolFrac();
            auto const& va = vfrac.const_arrays();
            reduce_op.eval(*mf.back(), IntVect(0), reduce_data,
            [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
                           -> Real
            {
                return dv*a[box_no](i,j,k,icomp)*va[box_no](i,j,k);
            });
        } else
#endif
        {
#if (AMREX_SPACEDIM == 1)
            if (geom[nlevels-1].IsSPHERICAL()) {
                const auto rlo = geom[nlevels-1].ProbLo(0);
                reduce_op.eval(*mf.back(), IntVect(0), reduce_data,
                [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k)
                               noexcept -> Real
                {
                    constexpr Real pi = std::numbers::pi_v<Real>;
                    Real ri = rlo + dx[0]*Real(i);
                    Real ro = ri + dx[0];
                    return Real(4./3.)*pi*(ro-ri)*(ro*ro+ro*ri+ri*ri)
                        * a[box_no](i,j,k,icomp);
                });
            } else if (geom[nlevels-1].IsRZ()) {
                const auto rlo = geom[nlevels-1].ProbLo(0);
                reduce_op.eval(*mf.back(), IntVect(0), reduce_data,
                [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k)
                               noexcept -> Real
                {
                    constexpr Real pi = std::numbers::pi_v<Real>;
                    Real ri = rlo + dx[0]*Real(i);
                    Real ro = ri + dx[0];
                    return pi*dx[0]*(ro+ri) * a[box_no](i,j,k,icomp);
                });
            } else
#elif (AMREX_SPACEDIM == 2)
            if (geom[nlevels-1].IsRZ()) {
                const auto rlo = geom[nlevels-1].ProbLo(0);
                reduce_op.eval(*mf.back(), IntVect(0), reduce_data,
                [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k)
                               noexcept -> Real
                {
                    Real ri = rlo + dx[0]*Real(i);
                    Real ro = ri + dx[0];
                    constexpr Real pi = std::numbers::pi_v<Real>;
                    return pi*dx[1]*dx[0]*(ro+ri)
                        * a[box_no](i,j,k,icomp);
                });
            } else if (geom[nlevels-1].IsSPHERICAL()) {
                const auto rlo = geom[nlevels-1].ProbLo(0);
                const auto tlo = geom[nlevels-1].ProbLo(1);
                reduce_op.eval(*mf.back(), IntVect(0), reduce_data,
                [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k)
                               noexcept -> Real
                {
                    constexpr Real pi = std::numbers::pi_v<Real>;
                    Real ri = rlo + dx[0]*Real(i);
                    Real ro = ri + dx[0];
                    Real ti = tlo + dx[1]*Real(j);
                    Real to = ti + dx[1];
                    return Real(2./3.)*pi*(ro-ri)*(ro*ro+ro*ri+ri*ri)
                        * (std::cos(ti)-std::cos(to))
                        * a[box_no](i,j,k,icomp);
                });
            } else
#endif
            {
                reduce_op.eval(*mf.back(), IntVect(0), reduce_data,
                [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
                {
                    return dv*a[box_no](i,j,k,icomp);
                });
            }
        }

        auto const& hv = reduce_data.value(reduce_op);
        Real r = amrex::get<0>(hv);

        if (!local) {
            ParallelAllReduce::Sum(r, ParallelContext::CommunicatorSub());
        }
        return r;
    }

    void FourthOrderInterpFromFineToCoarse (MultiFab& cmf, int scomp, int ncomp,
                                            MultiFab const& fmf,
                                            IntVect const& ratio)
    {
        AMREX_ASSERT(AMREX_D_TERM(   (ratio[0] == 2 || ratio[0] == 4),
                                  && (ratio[1] == 2 || ratio[1] == 4),
                                  && (ratio[2] == 2 || ratio[2] == 4)));

        AMREX_D_TERM(int const xoff = ratio[0]/2 - 1;,
                     int const yoff = ratio[1]/2 - 1;,
                     int const zoff = ratio[2]/2 - 1;)

        [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};

        MultiFab tmp(amrex::coarsen(fmf.boxArray(), ratio), fmf.DistributionMap(),
                     ncomp, 0, MFInfo().SetArena(The_Async_Arena()));

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        {
#if (AMREX_SPACEDIM > 1)
            FArrayBox xtmp;
#if (AMREX_SPACEDIM > 2)
            FArrayBox ytmp;
#endif
#endif
            for (MFIter mfi(tmp,TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                Box const& bx = mfi.tilebox();
                auto const& fa = fmf.const_array(mfi,scomp);

                Box xbx = bx;
#if (AMREX_SPACEDIM == 1)
                auto const& xa = tmp.array(mfi);
#else
                xbx.refine(IntVect(AMREX_D_DECL(1,ratio[1],ratio[2])));
                if (ratio[1] == 2) { xbx.grow(1,1); }
#if (AMREX_SPACEDIM == 3)
                if (ratio[2] == 2) { xbx.grow(2,1); }
#endif
                xtmp.resize(xbx,ncomp);
                Elixir eli = xtmp.elixir();
                auto const& xa = xtmp.array();
#endif
                AMREX_HOST_DEVICE_PARALLEL_FOR_4D(xbx, ncomp, i, j, k, n,
                {
                    int ii = ratio[0]*i + xoff;
                    xa(i,j,k,n) = Real(1./16)*(Real(9.)*(fa(ii  ,j,k,n) +
                                                         fa(ii+1,j,k,n))
                                               -         fa(ii-1,j,k,n)
                                               -         fa(ii+2,j,k,n));
                });

#if (AMREX_SPACEDIM > 1)
                Box ybx = bx;
                auto const& xca = xtmp.const_array();
#if (AMREX_SPACEDIM == 2)
                auto const& ya = tmp.array(mfi);
#else
                ybx.refine(IntVect(AMREX_D_DECL(1,1,ratio[2])));
                if (ratio[2] == 2) { ybx.grow(2,1); }
                ytmp.resize(ybx,ncomp);
                eli.append(ytmp.elixir());
                auto const& ya = ytmp.array();
#endif
                AMREX_HOST_DEVICE_PARALLEL_FOR_4D(ybx, ncomp, i, j, k, n,
                {
                    int jj = ratio[1]*j + yoff;
                    ya(i,j,k,n) = Real(1./16)*(Real(9.)*(xca(i,jj  ,k,n) +
                                                         xca(i,jj+1,k,n))
                                               -         xca(i,jj-1,k,n)
                                               -         xca(i,jj+2,k,n));
                });

#if (AMREX_SPACEDIM == 3)
                auto const& yca = ytmp.const_array();
                auto const& ca = tmp.array(mfi);
                AMREX_HOST_DEVICE_PARALLEL_FOR_4D(bx, ncomp, i, j, k, n,
                {
                    int kk = ratio[2]*k + zoff;
                    ca(i,j,k,n) = Real(1./16)*(Real(9.)*(yca(i,j,kk  ,n) +
                                                         yca(i,j,kk+1,n))
                                               -         yca(i,j,kk-1,n)
                                               -         yca(i,j,kk+2,n));
                });
#endif
#endif
            }
        }

        cmf.ParallelCopy(tmp, 0, scomp, ncomp);
    }

    void FillRandom (MultiFab& mf, int scomp, int ncomp)
    {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(mf); mfi.isValid(); ++mfi)
        {
            auto* p = mf[mfi].dataPtr(scomp);
            Long npts = mf[mfi].box().numPts() * ncomp;
            FillRandom(p, npts);
        }
    }

    void FillRandomNormal (MultiFab& mf, int scomp, int ncomp, Real mean, Real stddev)
    {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(mf); mfi.isValid(); ++mfi)
        {
            auto* p = mf[mfi].dataPtr(scomp);
            Long npts = mf[mfi].box().numPts() * ncomp;
            FillRandomNormal(p, npts, mean, stddev);
        }
    }

    Vector<MultiFab> convexify (Vector<MultiFab const*> const& mf,
                                Vector<IntVect> const& refinement_ratio)
    {
        if (mf.empty()) { return Vector<MultiFab>{}; }

        const auto nlevels = int(mf.size());
        Vector <MultiFab> rmf(nlevels);

        const int ncomp = mf[nlevels-1]->nComp();
        rmf[nlevels-1].define(mf[nlevels-1]->boxArray(),
                              mf[nlevels-1]->DistributionMap(), ncomp, 0);
        MultiFab::Copy(rmf[nlevels-1], *mf[nlevels-1], 0, 0, ncomp, 0);

        for (int ilev = nlevels-2; ilev >= 0; --ilev) {
            BoxArray fba = mf[ilev+1]->boxArray();
            BoxArray cba = mf[ilev  ]->boxArray();
            AMREX_ASSERT(fba.ixType() == cba.ixType());
            AMREX_ASSERT(mf[ilev]->nComp() == ncomp);

            fba.convert(IntVect(0)).coarsen(refinement_ratio[ilev]);
            cba.convert(IntVect(0));
            auto const& cdm = mf[ilev]->DistributionMap();

            BoxList blnew, bltmp;
            Vector<int> procmap;
            Vector<int> localmap;
            for (int ibox = 0; ibox < int(cba.size()); ++ibox) {
                fba.complementIn(bltmp, cba[ibox]);
                blnew.join(bltmp);
                procmap.resize(procmap.size()+bltmp.size(), cdm[ibox]);
                if (ParallelDescriptor::MyProc() == cdm[ibox]) {
                    localmap.resize(localmap.size()+bltmp.size(), ibox);
                }
            }

            if (blnew.isNotEmpty()) {
                BoxArray banew(std::move(blnew));
                banew.convert(mf[ilev]->ixType());
                DistributionMapping dmnew(std::move(procmap));
                rmf[ilev].define(banew, dmnew, ncomp, 0);
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
                for (MFIter mfi(rmf[ilev], TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                   rmf[ilev][mfi].template copy<RunOn::Device>
                       ((*mf[ilev])[localmap[mfi.LocalIndex()]], mfi.tilebox());
                }
            }
        }

        return rmf;
    }
}
