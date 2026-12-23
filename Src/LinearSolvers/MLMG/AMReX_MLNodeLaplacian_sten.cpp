#include <AMReX_MLNodeLaplacian.H>
#include <AMReX_MLNodeLap_K.H>
#include <AMReX_Arena.H>
#include <AMReX_MultiFabUtil.H>

#ifdef AMREX_USE_EB
#include <AMReX_EBMultiFabUtil.H>
#include <AMReX_algoim.H>
#endif

#ifdef AMREX_USE_OMP
#include <omp.h>
#endif

namespace amrex {

template <typename MF>
void
MLNodeLaplacianT<MF>::buildStencil ()
{
    m_stencil.resize(this->m_num_amr_levels);
    m_interp.resize(this->m_num_amr_levels);
    m_nosigma_interp.resize(this->m_num_amr_levels);
    m_s0_norm0.resize(this->m_num_amr_levels);
    for (int amrlev = 0; amrlev < this->m_num_amr_levels; ++amrlev)
    {
        m_stencil[amrlev].resize(this->m_num_mg_levels[amrlev]);
        m_interp[amrlev].resize(this->m_num_mg_levels[amrlev]);
        m_s0_norm0[amrlev].resize(this->m_num_mg_levels[amrlev],0.0);
    }

    if (this->m_coarsening_strategy != CoarseningStrategy::RAP) { return; }

    const int ncomp_s = nodelap_detail::n_sten;

    // Interpolation weights from the nodes of the coarsened boxes of fine
    auto const build_interp = [] (MF& interp, MF const& fine, IntVect const& ratio)
    {
        Dim3 const r = ratio.dim3(1);
        // Fine nodes on coarse edges first, then on faces, then at centers.
        for (int nnz = 1; nnz <= AMREX_SPACEDIM; ++nnz) {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
            for (MFIter mfi(interp, TilingIfNotGPU()); mfi.isValid(); ++mfi)
            {
                // A fine node below the box also has a coarse neighbor in it.
                const Box& pbx = interp[mfi].box();
                Box bx = mfi.growntilebox();
                for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                    if (bx.smallEnd(idim) == pbx.smallEnd(idim)) { bx.growLo(idim,1); }
                }
                Array4<RT> const& parr = interp.array(mfi);
                Array4<RT const> const& fsten = fine.const_array(mfi);
                AMREX_HOST_DEVICE_FOR_3D(bx, i, j, k,
                {
                    mlndlap_set_interp_rap(i,j,k,nnz,parr,fsten,r);
                });
            }
        }

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(interp, TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.growntilebox();
            Array4<RT> const& parr = interp.array(mfi);
            Array4<RT const> const& fsten = fine.const_array(mfi);
            AMREX_HOST_DEVICE_FOR_3D(bx, i, j, k,
            {
                mlndlap_finish_interp_rap(i,j,k,parr,fsten,r);
            });
        }
    };
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(AMREX_SPACEDIM != 1,
                                     "MLNodeLaplacian::buildStencil: 1d not supported");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!this->m_geom[0][0].IsRZ(),
                                     "MLNodeLaplacian::buildStencil: cylindrical not supported for RAP");
    for (int amrlev = 0; amrlev < this->m_num_amr_levels; ++amrlev)
    {
        AMREX_ALWAYS_ASSERT(amrlev == this->m_num_amr_levels-1 || this->AMRRefRatio(amrlev) == 2);
        for (int mglev = 0; mglev < this->m_num_mg_levels[amrlev]; ++mglev)
        {
            const int nghost = (0 == amrlev && mglev+1 == this->m_num_mg_levels[amrlev]) ? 1 : 4;
            m_stencil[amrlev][mglev] = std::make_unique<MF>
                (amrex::convert(this->m_grids[amrlev][mglev], IntVect::TheNodeVector()),
                 this->m_dmap[amrlev][mglev],
                 (mglev == 0) ? ncomp_s : nodelap_detail::n_sten_full, nghost);
            m_stencil[amrlev][mglev]->setVal(0.0);
        }

        // The stencil with sigma = 1 gives the weights for the restriction
        // to the coarser AMR level.
        std::unique_ptr<MF> nosigma_stencil;
        if (amrlev > 0) {
            nosigma_stencil = std::make_unique<MF>
                (amrex::convert(this->m_grids[amrlev][0], IntVect::TheNodeVector()),
                 this->m_dmap[amrlev][0], ncomp_s, 4);
            nosigma_stencil->setVal(0.0);
        }

        {
            const Geometry& geom = this->m_geom[amrlev][0];
            const auto dxinvarr = this->toRT(geom.InvCellSizeArray());

#ifdef AMREX_USE_EB
            const auto *factory = ebFactory(amrlev);
            const FabArray<EBCellFlagFab>* flags = (factory) ? &(factory->getMultiEBCellFlagFab()) : nullptr;
            const MF* intg = m_integral[amrlev].get();
            const MF* vfrac = ebVolFrac(factory);
#endif

            MFItInfo mfi_info;
            if (Gpu::notInLaunchRegion()) { mfi_info.EnableTiling().SetDynamic(true); }
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
            {
                FAB sgfab;
                FAB cnfab;

                for (MFIter mfi(*m_stencil[amrlev][0],mfi_info); mfi.isValid(); ++mfi)
                {
                    Box vbx = mfi.validbox();
                    AMREX_D_TERM(vbx.growLo(0,1);, vbx.growLo(1,1);, vbx.growLo(2,1));
                    Box bx = mfi.growntilebox(1);
                    bx &= vbx;
                    const Box& ccbx = amrex::enclosedCells(bx);
                    const Box& ccbxg1 = amrex::grow(ccbx,1);
                    const FAB& sgfab_orig = (*m_sigma[amrlev][0][0])[mfi];
                    Array4<RT const> const& sgarr_orig = sgfab_orig.const_array();

                    Array4<RT> const& starr = m_stencil[amrlev][0]->array(mfi);
                    Array4<RT> const ns_starr = nosigma_stencil ?
                        nosigma_stencil->array(mfi) : Array4<RT>{};
#ifdef AMREX_USE_EB
                    const int ncomp_c = (AMREX_SPACEDIM == 2) ? 6 : 27;
                    bool regular = !factory;
                    if (factory)
                    {
                        Array4<RT const> const& intgarr = intg->const_array(mfi);
                        Array4<EBCellFlag const> const& flagarr = flags->const_array(mfi);
                        Array4<RT const> const& vfracarr = vfrac->const_array(mfi);
                        const auto& flag = (*flags)[mfi];
                        const auto& typ = flag.getType(ccbxg1);
                        if (typ == FabType::covered)
                        {
                            AMREX_HOST_DEVICE_PARALLEL_FOR_4D(bx,ncomp_s,i,j,k,n,
                            {
                                starr(i,j,k,n) = 0.0;
                            });

                            if (ns_starr) {
                                AMREX_HOST_DEVICE_PARALLEL_FOR_4D(bx,ncomp_s,i,j,k,n,
                                {
                                    ns_starr(i,j,k,n) = 0.0;
                                });
                            }
                        }
                        else if (typ == FabType::singlevalued)
                        {
                            const Box& btmp = ccbxg1 & sgfab_orig.box();

                            cnfab.resize(ccbxg1, ncomp_c, The_Async_Arena());
                            Array4<RT> const& cnarr = cnfab.array();

                            sgfab.resize(ccbxg1, 1, The_Async_Arena());
                            Array4<RT> const& sgarr = sgfab.array();

                            AMREX_HOST_DEVICE_FOR_3D(ccbxg1, i, j, k,
                            {
                                if (btmp.contains(IntVect(AMREX_D_DECL(i,j,k)))) {
                                    mlndlap_set_connection(i,j,k,cnarr,intgarr,vfracarr,flagarr);
                                    sgarr(i,j,k) = sgarr_orig(i,j,k);
                                } else {
                                    for (int n = 0; n < ncomp_c; ++n) {
                                        cnarr(i,j,k,n) = 0.0;
                                    }
                                    sgarr(i,j,k) = 0.0;
                                }
                            });

                            AMREX_HOST_DEVICE_FOR_3D(bx, i, j, k,
                            {
                                mlndlap_set_stencil_eb(i, j, k, starr, sgarr, cnarr, dxinvarr);
                            });

                            if (ns_starr) {
                                AMREX_HOST_DEVICE_FOR_3D(btmp, i, j, k,
                                {
                                    sgarr(i,j,k) = RT(1.0);
                                });
                                AMREX_HOST_DEVICE_FOR_3D(bx, i, j, k,
                                {
                                    mlndlap_set_stencil_eb(i,j,k, ns_starr, sgarr, cnarr, dxinvarr);
                                });
                            }
                        }
                        else
                        {
                            regular = true;
                        }
                    }
                    if (regular)
#endif
                    {
                        const Box& btmp = ccbxg1 & sgfab_orig.box();

                        sgfab.resize(ccbxg1, 1, The_Async_Arena());
                        Array4<RT> const& sgarr = sgfab.array();

                        AMREX_HOST_DEVICE_FOR_3D(ccbxg1, i, j, k,
                        {
                            if (btmp.contains(IntVect(AMREX_D_DECL(i,j,k)))) {
                                sgarr(i,j,k) = sgarr_orig(i,j,k);
                            } else {
                                sgarr(i,j,k) = 0.0;
                            }
                        });

                        AMREX_LAUNCH_HOST_DEVICE_LAMBDA ( bx, tbx,
                        {
                            mlndlap_set_stencil(tbx,starr,sgarr,dxinvarr);
                        });

                        if (ns_starr) {
                            AMREX_HOST_DEVICE_FOR_3D(btmp, i, j, k,
                            {
                                sgarr(i,j,k) = RT(1.0);
                            });

                            AMREX_LAUNCH_HOST_DEVICE_LAMBDA ( bx, tbx,
                            {
                                mlndlap_set_stencil(tbx, ns_starr, sgarr, dxinvarr);
                            });
                        }
                    }
                }
            }

            // set_stencil_s0 has to be in a separate MFIter from set_stencil
            // because it uses other cells' data.
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
            for (MFIter mfi(*m_stencil[amrlev][0],TilingIfNotGPU()); mfi.isValid(); ++mfi)
            {
                const Box& bx = mfi.tilebox();
                Array4<RT> const& starr = m_stencil[amrlev][0]->array(mfi);
                AMREX_HOST_DEVICE_PARALLEL_FOR_3D(bx, i, j, k,
                {
                    mlndlap_set_stencil_s0(i,j,k,starr);
                });

                if (nosigma_stencil) {
                    Array4<RT> const& ns_starr = nosigma_stencil->array(mfi);
                    AMREX_HOST_DEVICE_PARALLEL_FOR_3D(bx, i, j, k,
                    {
                        mlndlap_set_stencil_s0(i,j,k,ns_starr);
                    });
                }
            }

            // Boxes compute the stencil at the nodes they share
            // independently, so make the copies identical.
            m_stencil[amrlev][0]->FillBoundaryAndSync(geom.periodicity());

            if (nosigma_stencil) {
                nosigma_stencil->FillBoundaryAndSync(geom.periodicity());
                m_nosigma_interp[amrlev] = std::make_unique<MF>
                    (amrex::coarsen(nosigma_stencil->boxArray(), 2),
                     nosigma_stencil->DistributionMap(), nodelap_detail::n_interp, 0);
                build_interp(*m_nosigma_interp[amrlev], *nosigma_stencil, IntVect(2));
            }
        }

        for (int mglev = 1; mglev < this->m_num_mg_levels[amrlev]; ++mglev)
        {
            const MF& fine = *m_stencil[amrlev][mglev-1];
            MF& crse = *m_stencil[amrlev][mglev];
            IntVect const ratio = (amrlev > 0) ? IntVect(2) : this->mg_coarsen_ratio_vec[mglev-1];
            Dim3 const r = ratio.dim3(1);
            const BoxArray& cba = amrex::coarsen(fine.boxArray(), ratio);

            // One ghost node, because the coarse stencil needs the weights
            // of the neighbors of a coarse node.
            m_interp[amrlev][mglev-1] = std::make_unique<MF>
                (cba, fine.DistributionMap(), nodelap_detail::n_interp, 1);
            const MF& interp = *m_interp[amrlev][mglev-1];
            build_interp(*m_interp[amrlev][mglev-1], fine, ratio);

            bool need_parallel_copy = !amrex::isMFIterSafe(crse, fine);
            MF cfine;
            if (need_parallel_copy) {
                cfine.define(cba, fine.DistributionMap(), crse.nComp(), 0,
                             MFInfo().SetArena(The_Async_Arena()));
            }

            MF* pcrse = (need_parallel_copy) ? &cfine : &crse;

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
            for (MFIter mfi(*pcrse, TilingIfNotGPU()); mfi.isValid(); ++mfi)
            {
                const Box& bx = mfi.tilebox();
                Array4<RT> const& csten = pcrse->array(mfi);
                Array4<RT const> const& fsten = fine.const_array(mfi);
                Array4<RT const> const& parr = interp.const_array(mfi);

                AMREX_HOST_DEVICE_FOR_3D(bx, i, j, k,
                {
                    mlndlap_stencil_rap(i,j,k,csten,fsten,parr,r);
                });
            }

            if (need_parallel_copy) {
                crse.ParallelCopy(cfine);
            }

            crse.FillBoundaryAndSync(this->m_geom[amrlev][mglev].periodicity());
        }
    }

#ifdef AMREX_USE_EB
    for (int amrlev = 0; amrlev < this->m_num_amr_levels; ++amrlev) {
        for (int mglev = 0; mglev < this->m_num_mg_levels[amrlev]; ++mglev) {
#ifdef AMREX_USE_GPU
            if (Gpu::inLaunchRegion() && m_stencil[amrlev][mglev]->isFusingCandidate()) {
                auto const& stma = m_stencil[amrlev][mglev]->const_arrays();
                auto const& dmskma = this->m_dirichlet_mask[amrlev][mglev]->arrays();
                ParallelFor(*m_stencil[amrlev][mglev],
                [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
                {
                    if (stma[box_no](i,j,k,0) == RT(0.0)) {
                        dmskma[box_no](i,j,k) = 1;
                    }
                });
                // We only need to sync once at the end of this function.
            } else
#endif
            {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
                for (MFIter mfi(*m_stencil[amrlev][mglev],TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                    Box const& bx = mfi.tilebox();
                    Array4<RT const> const& starr = m_stencil[amrlev][mglev]->const_array(mfi);
                    Array4<int> const& dmskarr = this->m_dirichlet_mask[amrlev][mglev]->array(mfi);
                    AMREX_HOST_DEVICE_PARALLEL_FOR_3D(bx, i, j, k,
                    {
                        if (starr(i,j,k,0) == RT(0.0)) {
                            dmskarr(i,j,k) = 1;
                        }
                    });
                }
            }
        }
    }
#endif

#ifdef AMREX_USE_EB
    int max_eb_level = 0;
    for (int mglev = this->m_num_mg_levels[0]-1; mglev > 0; --mglev) {
        int mlo = this->m_dirichlet_mask[0][mglev]->min(0);
        if (!mlo) {
            // This level is good because not every nodes are Dirichlet.
            max_eb_level = mglev;
            break;
        }
    }
    if (max_eb_level+1 < this->m_num_mg_levels[0]) {
        resizeMultiGrid(max_eb_level+1);
    }
#endif

    {
        int amrlev = 0;
        int mglev = this->m_num_mg_levels[amrlev]-1;
        auto const& dotmasks = this->m_bottom_dot_mask.arrays();
        auto const& dirmasks = this->m_dirichlet_mask[amrlev][mglev]->const_arrays();
        amrex::ParallelFor(this->m_bottom_dot_mask,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
        {
            if (dirmasks[box_no](i,j,k)) {
                dotmasks[box_no](i,j,k) = RT(0.);
            }
        });
    }

    if (this->isBottomSingular())
    {
        int amrlev = 0;
        int mglev = 0;
        auto const& dotmasks = this->m_coarse_dot_mask.arrays();
        auto const& dirmasks = this->m_dirichlet_mask[amrlev][mglev]->const_arrays();
        amrex::ParallelFor(this->m_coarse_dot_mask,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
        {
            if (dirmasks[box_no](i,j,k)) {
                dotmasks[box_no](i,j,k) = RT(0.);
            }
        });
    }

    Gpu::streamSyncUnlessNoSync();

    // This is only needed at the bottom.
    m_s0_norm0[0].back() = m_stencil[0].back()->norminf(0,1,IntVect(0)) * m_normalization_threshold;
}

template void MLNodeLaplacianT<MultiFab>::buildStencil ();
#ifdef AMREX_MLMG_HAS_FLOAT
template void MLNodeLaplacianT<fMultiFab>::buildStencil ();
#endif

}

namespace amrex::detail { void mlndlap_anchor_sten () {} } // see mlndlap_link_parts
