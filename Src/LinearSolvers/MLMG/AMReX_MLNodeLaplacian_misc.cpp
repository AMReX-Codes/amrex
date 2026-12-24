#include <AMReX_MLNodeLaplacian.H>
#include <AMReX_MLNodeLap_K.H>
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
MLNodeLaplacianT<MF>::averageDownCoeffs ()
{
    BL_PROFILE("MLNodeLaplacian::averageDownCoeffs()");

    if (m_sigma[0][0][0] == nullptr) { return; }

    if (this->m_coarsening_strategy == CoarseningStrategy::Sigma)
    {
        for (int amrlev = 0; amrlev < this->m_num_amr_levels; ++amrlev)
        {
            for (int mglev = 0; mglev < this->m_num_mg_levels[amrlev]; ++mglev)
            {
#if (AMREX_SPACEDIM == 1)
                int ndims = 1;
#else
                int ndims = (m_use_harmonic_average || m_use_mapped) ? AMREX_SPACEDIM : 1;
#endif
                for (int idim = 0; idim < ndims; ++idim)
                {
                    if (m_sigma[amrlev][mglev][idim] == nullptr) {
                        if (m_use_harmonic_average && mglev == 0) {
                            m_sigma[amrlev][mglev][idim] = std::make_unique<MF>
                                (*m_sigma[amrlev][mglev][0], amrex::make_alias, 0, 1);
                        } else {
                            m_sigma[amrlev][mglev][idim] = std::make_unique<MF>
                                (this->m_grids[amrlev][mglev], this->m_dmap[amrlev][mglev], 1, 1);
                            m_sigma[amrlev][mglev][idim]->setVal(0.0);
                        }
                    }
                }
            }
        }
    }

    for (int amrlev = this->m_num_amr_levels-1; amrlev > 0; --amrlev)
    {
        averageDownCoeffsSameAmrLevel(amrlev);
        averageDownCoeffsToCoarseAmrLevel(amrlev);
    }

    averageDownCoeffsSameAmrLevel(0);

    for (int amrlev = 0; amrlev < this->m_num_amr_levels; ++amrlev)
    {
        if (m_use_harmonic_average || m_use_mapped) {
            int mglev = 0;
            FillBoundaryCoeff(*m_sigma[amrlev][mglev][0], this->m_geom[amrlev][mglev]);
            // Harmonic averaging without mapped mode: mglev 0 sigma_y/z alias sigma_x.
            int starting_mglev = (m_use_harmonic_average && !m_use_mapped) ? 1 : 0;
            for (mglev = starting_mglev; mglev < this->m_num_mg_levels[amrlev]; ++mglev)
            {
                for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                    if (m_sigma[amrlev][mglev][idim]) {
                        FillBoundaryCoeff(*m_sigma[amrlev][mglev][idim], this->m_geom[amrlev][mglev]);
                    }
                }
            }
        } else {
            int idim = 0;
            for (int mglev = 0; mglev < this->m_num_mg_levels[amrlev]; ++mglev)
            {
                if (m_sigma[amrlev][mglev][idim]) {
                    FillBoundaryCoeff(*m_sigma[amrlev][mglev][idim], this->m_geom[amrlev][mglev]);
                }
            }
        }
    }
}

template <typename MF>
void
MLNodeLaplacianT<MF>::averageDownCoeffsToCoarseAmrLevel (int flev)
{
    if (m_sigma[0][0][0] == nullptr) { return; }

    const int mglev = 0;
    // When m_use_mapped the per-direction sigma MultiFabs at mglev=0
    // are independent allocations (see setSigma); restrict each.  In
    // the non-mapped / harmonic-average path idim>0 sigmas alias
    // idim=0 (or don't exist), so only idim=0 needs restriction.
    // In 1D this is always 1 (AMREX_SPACEDIM == 1).
#if (AMREX_SPACEDIM == 1)
    const int nsigma = 1;
#else
    const int nsigma = m_use_mapped ? AMREX_SPACEDIM : 1;
#endif
    for (int idim = 0; idim < nsigma; ++idim) {
        if (m_sigma[flev][mglev][idim] && m_sigma[flev-1][mglev][idim]) {
#ifdef AMREX_USE_EB
            if constexpr (std::is_same_v<MF,MultiFab>) {
                amrex::EB_average_down(*m_sigma[flev][mglev][idim], *m_sigma[flev-1][mglev][idim], 0, 1,
                                       this->m_amr_ref_ratio[flev-1]);
            } else {
                amrex::average_down(*m_sigma[flev][mglev][idim], *m_sigma[flev-1][mglev][idim], 0, 1,
                                    this->m_amr_ref_ratio[flev-1]);
            }
#else
            amrex::average_down(*m_sigma[flev][mglev][idim], *m_sigma[flev-1][mglev][idim], 0, 1,
                                this->m_amr_ref_ratio[flev-1]);
#endif
        }
    }
}

template <typename MF>
void
MLNodeLaplacianT<MF>::averageDownCoeffsSameAmrLevel (int amrlev)
{
    if (m_sigma[0][0][0] == nullptr) { return; }

    if (this->m_coarsening_strategy != CoarseningStrategy::Sigma) { return; }

#if (AMREX_SPACEDIM == 1)
    const int nsigma = 1;
#else
    const int nsigma = (m_use_harmonic_average || m_use_mapped) ? AMREX_SPACEDIM : 1;
#endif

    for (int mglev = 1; mglev < this->m_num_mg_levels[amrlev]; ++mglev)
    {
        IntVect ratio = (amrlev > 0) ? IntVect(2) : this->mg_coarsen_ratio_vec[mglev-1];
        bool regular_coarsening = true;
#if (AMREX_SPACEDIM == 1)
        int idir = 0;
#else
        int idir = 2;
        if (amrlev == 0) {
            regular_coarsening = this->mg_coarsen_ratio_vec[mglev-1] == this->mg_coarsen_ratio;
            if (ratio[1] == 1) {
                idir = 1;
            } else if (ratio[0] == 1) {
                idir = 0;
            }
        }
#endif
        for (int idim = 0; idim < nsigma; ++idim)
        {
            const MF& fine = *m_sigma[amrlev][mglev-1][idim];
            MF& crse = *m_sigma[amrlev][mglev][idim];
            bool need_parallel_copy = !amrex::isMFIterSafe(crse, fine);
            MF cfine;
            if (need_parallel_copy) {
                const BoxArray& ba = amrex::coarsen(fine.boxArray(), ratio);
                cfine.define(ba, fine.DistributionMap(), 1, 0, MFInfo().SetArena(The_Async_Arena()));
            }

            MF* pcrse = (need_parallel_copy) ? &cfine : &crse;

            if (regular_coarsening) {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
                for (MFIter mfi(*pcrse, TilingIfNotGPU()); mfi.isValid(); ++mfi)
                {
                    const Box& bx = mfi.tilebox();
                    Array4<RT> const& cfab = pcrse->array(mfi);
                    Array4<RT const> const& ffab = fine.const_array(mfi);
                    if (idim == 0) {
                        AMREX_HOST_DEVICE_PARALLEL_FOR_3D ( bx, i, j, k,
                        {
                            mlndlap_avgdown_coeff_x(i,j,k,cfab,ffab);
                        });
                    }
#if (AMREX_SPACEDIM >= 2)
                    else if (idim == 1) {
                        AMREX_HOST_DEVICE_PARALLEL_FOR_3D ( bx, i, j, k,
                        {
                            mlndlap_avgdown_coeff_y(i,j,k,cfab,ffab);
                        });
                    }
#if (AMREX_SPACEDIM == 3)
                    else {
                        AMREX_HOST_DEVICE_PARALLEL_FOR_3D ( bx, i, j, k,
                        {
                            mlndlap_avgdown_coeff_z(i,j,k,cfab,ffab);
                        });
                    }
#endif
#endif
                }
            } else {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
                for (MFIter mfi(*pcrse, TilingIfNotGPU()); mfi.isValid(); ++mfi)
                {
                    const Box& bx = mfi.tilebox();
                    Array4<RT> const& cfab = pcrse->array(mfi);
                    Array4<RT const> const& ffab = fine.const_array(mfi);
                    AMREX_HOST_DEVICE_PARALLEL_FOR_3D ( bx, i, j, k,
                    {
                        mlndlap_semi_avgdown_coeff(i,j,k,cfab,ffab,idir);
                    });
                }
            }
            if (need_parallel_copy) {
                crse.ParallelCopy(cfine);
            }
        }
    }
}

template <typename MF>
void
MLNodeLaplacianT<MF>::Fapply (int amrlev, int mglev, MF& out, const MF& in) const
{
    BL_PROFILE("MLNodeLaplacian::Fapply()");

    const auto& sigma = m_sigma[amrlev][mglev];
    const auto& stencil = m_stencil[amrlev][mglev];
    const auto dxinvarr = this->toRT(this->m_geom[amrlev][mglev].InvCellSizeArray());
#if (AMREX_SPACEDIM == 2)
    bool is_rz = m_is_rz;
#endif

    const iMultiFab& dmsk = *this->m_dirichlet_mask[amrlev][mglev];


#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion()) {
        auto xarr_ma = in.const_arrays();
        auto yarr_ma = out.arrays();
        auto dmskarr_ma = dmsk.const_arrays();

        if (this->m_coarsening_strategy == CoarseningStrategy::RAP)
        {
            auto stenarr_ma = stencil->const_arrays();
            ParallelFor(out, [=] AMREX_GPU_DEVICE(int box_no, int i, int j, int k) noexcept
            {
                yarr_ma[box_no](i,j,k) = mlndlap_adotx_sten(i,j,k,xarr_ma[box_no],stenarr_ma[box_no],dmskarr_ma[box_no]);
            });
        }
        else if (sigma[0] == nullptr)
        {
            RT const_sigma = m_const_sigma;
            ParallelFor(out, [=] AMREX_GPU_DEVICE(int box_no, int i, int j, int k) noexcept
            {
#if (AMREX_SPACEDIM == 2)
                yarr_ma[box_no](i,j,k) = mlndlap_adotx_c(i,j,k,xarr_ma[box_no],const_sigma,dmskarr_ma[box_no], is_rz, dxinvarr);
#else
                yarr_ma[box_no](i,j,k) = mlndlap_adotx_c(i,j,k,xarr_ma[box_no],const_sigma,dmskarr_ma[box_no], dxinvarr);
#endif
            });
        }
        else if ( (m_use_harmonic_average && mglev > 0) ||
                   m_use_mapped )
        {
            AMREX_D_TERM(MultiArray4<RT const> const& sxarr_ma = sigma[0]->const_arrays();,
                         MultiArray4<RT const> const& syarr_ma = sigma[1]->const_arrays();,
                         MultiArray4<RT const> const& szarr_ma = sigma[2]->const_arrays(););
            ParallelFor(out, [=] AMREX_GPU_DEVICE(int box_no, int i, int j, int k) noexcept
            {
#if (AMREX_SPACEDIM == 2)
                yarr_ma[box_no](i,j,k) = mlndlap_adotx_ha(i,j,k,xarr_ma[box_no],AMREX_D_DECL(sxarr_ma[box_no],syarr_ma[box_no],szarr_ma[box_no]), dmskarr_ma[box_no],
                                               is_rz, dxinvarr);
#else
                yarr_ma[box_no](i,j,k) = mlndlap_adotx_ha(i,j,k,xarr_ma[box_no],AMREX_D_DECL(sxarr_ma[box_no],syarr_ma[box_no],szarr_ma[box_no]), dmskarr_ma[box_no],
                                               dxinvarr);
#endif
            });
        }
        else
        {
            auto sarr_ma = sigma[0]->const_arrays();
            ParallelFor(out, [=] AMREX_GPU_DEVICE(int box_no, int i, int j, int k) noexcept
            {
#if (AMREX_SPACEDIM == 2)
                yarr_ma[box_no](i,j,k) = mlndlap_adotx_aa(i,j,k,xarr_ma[box_no],sarr_ma[box_no],dmskarr_ma[box_no], is_rz, dxinvarr);
#else
                yarr_ma[box_no](i,j,k) = mlndlap_adotx_aa(i,j,k,xarr_ma[box_no],sarr_ma[box_no],dmskarr_ma[box_no], dxinvarr);
#endif
            });
        }
        Gpu::streamSyncUnlessNoSync();
    } else
#endif
    {
#ifdef AMREX_USE_OMP
#pragma omp parallel
#endif
        for (MFIter mfi(out,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.tilebox();
            Array4<RT const> const& xarr = in.const_array(mfi);
            Array4<RT> const& yarr = out.array(mfi);
            Array4<int const> const& dmskarr = dmsk.const_array(mfi);

            if (this->m_coarsening_strategy == CoarseningStrategy::RAP)
            {
                Array4<RT const> const& stenarr = stencil->const_array(mfi);
                amrex::LoopConcurrentOnCpu(bx, [&] (int i, int j, int k) noexcept
                {
                    yarr(i,j,k) = mlndlap_adotx_sten(i,j,k,xarr,stenarr,dmskarr);
                });
            }
            else if (sigma[0] == nullptr)
            {
                RT const_sigma = m_const_sigma;
#if (AMREX_SPACEDIM == 2)
                amrex::LoopConcurrentOnCpu(bx, [&] (int i, int j, int k) noexcept
                {
                    yarr(i,j,k) = mlndlap_adotx_c(i,j,k,xarr,const_sigma,dmskarr, is_rz, dxinvarr);
                });
#else
                amrex::LoopConcurrentOnCpu(bx, [&] (int i, int j, int k) noexcept
                {
                    yarr(i,j,k) = mlndlap_adotx_c(i,j,k,xarr,const_sigma,dmskarr, dxinvarr);
                });
#endif
            }
            else if ( (m_use_harmonic_average && mglev > 0) ||
                       m_use_mapped )
            {
                AMREX_D_TERM(Array4<RT const> const& sxarr = sigma[0]->const_array(mfi);,
                             Array4<RT const> const& syarr = sigma[1]->const_array(mfi);,
                             Array4<RT const> const& szarr = sigma[2]->const_array(mfi););
#if (AMREX_SPACEDIM == 2)
                amrex::LoopConcurrentOnCpu(bx, [&] (int i, int j, int k) noexcept
                {
                    yarr(i,j,k) = mlndlap_adotx_ha(i,j,k,xarr,AMREX_D_DECL(sxarr,syarr,szarr), dmskarr,
                                                   is_rz, dxinvarr);
                });
#else
                amrex::LoopConcurrentOnCpu(bx, [&] (int i, int j, int k) noexcept
                {
                    yarr(i,j,k) = mlndlap_adotx_ha(i,j,k,xarr,AMREX_D_DECL(sxarr,syarr,szarr), dmskarr,
                                                   dxinvarr);
                });
#endif
            }
            else
            {
                Array4<RT const> const& sarr = sigma[0]->const_array(mfi);
#if (AMREX_SPACEDIM == 2)
                amrex::LoopConcurrentOnCpu(bx, [&] (int i, int j, int k) noexcept
                {
                    yarr(i,j,k) = mlndlap_adotx_aa(i,j,k,xarr,sarr,dmskarr, is_rz, dxinvarr);
                });
#else
                amrex::LoopConcurrentOnCpu(bx, [&] (int i, int j, int k) noexcept
                {
                    yarr(i,j,k) = mlndlap_adotx_aa(i,j,k,xarr,sarr,dmskarr, dxinvarr);
                });
#endif
           }
        }
    }
}

template <typename MF>
void
MLNodeLaplacianT<MF>::Fsmooth (int amrlev, int mglev, MF& sol, const MF& rhs) const
{
    BL_PROFILE("MLNodeLaplacian::Fsmooth()");

    const auto& sigma = m_sigma[amrlev][mglev];
    const auto& stencil = m_stencil[amrlev][mglev];
    const auto dxinvarr = this->toRT(this->m_geom[amrlev][mglev].InvCellSizeArray());
#if (AMREX_SPACEDIM == 2)
    bool is_rz = m_is_rz;
#endif

    const iMultiFab& dmsk = *this->m_dirichlet_mask[amrlev][mglev];

    bool regular_coarsening = true;
    if (amrlev == 0 && mglev > 0)
    {
        regular_coarsening = this->mg_coarsen_ratio_vec[mglev-1] == this->mg_coarsen_ratio;
    }

#ifdef AMREX_USE_GPU
    auto const& solarr_ma = sol.arrays();
    auto const& rhsarr_ma = rhs.const_arrays();
    auto const& dmskarr_ma = dmsk.const_arrays();
#else
    if (sigma[0] == nullptr) {
        AMREX_ALWAYS_ASSERT(regular_coarsening);
    }
#endif

    if (m_use_gauss_seidel)
    {
        if (this->m_coarsening_strategy == CoarseningStrategy::RAP)
        {
#ifdef AMREX_USE_GPU
            if (Gpu::inLaunchRegion())
            {
                auto const& starr_ma = stencil->const_arrays();
                for (int color = 0; color < AMREX_D_TERM(2,*2,*2); ++color)
                {
                    ParallelForStrided(sol, IntVect(2), multicolor_offset(color),
                    [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
                    {
                        mlndlap_gauss_seidel_sten(i,j,k,solarr_ma[box_no],rhsarr_ma[box_no],
                                                  starr_ma[box_no],dmskarr_ma[box_no]);
                    });
                }
            } else
#endif
            {
#ifdef AMREX_USE_OMP
#pragma omp parallel
#endif
                for (MFIter mfi(sol); mfi.isValid(); ++mfi)
                {
                    const Box& bx = mfi.validbox();
                    Array4<RT> const& solarr = sol.array(mfi);
                    Array4<RT const> const& rhsarr = rhs.const_array(mfi);
                    Array4<RT const> const& starr = stencil->const_array(mfi);
                    Array4<int const> const& dmskarr = dmsk.const_array(mfi);

                    for (int ns = 0; ns < this->m_smooth_num_sweeps; ++ns) {
                        mlndlap_gauss_seidel_sten(bx,solarr,rhsarr,starr,dmskarr);
                    }
                }
            }
        }
        else if (sigma[0] == nullptr)
        {
            RT const_sigma = m_const_sigma;
#ifdef AMREX_USE_GPU
            if (Gpu::inLaunchRegion()) {
                for (int color = 0; color < AMREX_D_TERM(2,*2,*2); ++color)
                {
                    ParallelForStrided(sol, IntVect(2), multicolor_offset(color),
                    [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
                    {
                        mlndlap_gscolor_c(i,j,k, solarr_ma[box_no], rhsarr_ma[box_no],
                                          const_sigma, dmskarr_ma[box_no], dxinvarr
#if (AMREX_SPACEDIM == 2)
                                          ,is_rz
#endif
                            );
                    });
                }
            } else
#endif
            {
#ifdef AMREX_USE_OMP
#pragma omp parallel
#endif
                for (MFIter mfi(sol); mfi.isValid(); ++mfi)
                {
                    const Box& bx = mfi.validbox();
                    Array4<RT> const& solarr = sol.array(mfi);
                    Array4<RT const> const& rhsarr = rhs.const_array(mfi);
                    Array4<int const> const& dmskarr = dmsk.const_array(mfi);

                    for (int ns = 0; ns < this->m_smooth_num_sweeps; ++ns) {
                        mlndlap_gauss_seidel_c(bx, solarr, rhsarr,
                                               const_sigma, dmskarr, dxinvarr
#if (AMREX_SPACEDIM == 2)
                                               ,is_rz
#endif
                            );
                    }
                }
            }
        }
        else if ( (m_use_harmonic_average && mglev > 0) || m_use_mapped )
        {
#ifdef AMREX_USE_GPU
            if (Gpu::inLaunchRegion())
            {
                AMREX_D_TERM(MultiArray4<RT const> const& sxarr_ma = sigma[0]->const_arrays();,
                             MultiArray4<RT const> const& syarr_ma = sigma[1]->const_arrays();,
                             MultiArray4<RT const> const& szarr_ma = sigma[2]->const_arrays(););
                for (int color = 0; color < AMREX_D_TERM(2,*2,*2); ++color)
                {
                    ParallelForStrided(sol, IntVect(2), multicolor_offset(color),
                    [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
                    {
                        mlndlap_gscolor_ha(i,j,k, solarr_ma[box_no], rhsarr_ma[box_no],
                                           AMREX_D_DECL(sxarr_ma[box_no],syarr_ma[box_no],szarr_ma[box_no]),
                                           dmskarr_ma[box_no], dxinvarr
#if (AMREX_SPACEDIM == 2)
                                           ,is_rz
#endif
                            );
                    });
                }
            } else
#endif
            {

#ifdef AMREX_USE_OMP
#pragma omp parallel
#endif
                for (MFIter mfi(sol); mfi.isValid(); ++mfi)
                {
                    const Box& bx = mfi.validbox();
                    AMREX_D_TERM(Array4<RT const> const& sxarr = sigma[0]->const_array(mfi);,
                                 Array4<RT const> const& syarr = sigma[1]->const_array(mfi);,
                                 Array4<RT const> const& szarr = sigma[2]->const_array(mfi););
                    Array4<RT> const& solarr = sol.array(mfi);
                    Array4<RT const> const& rhsarr = rhs.const_array(mfi);
                    Array4<int const> const& dmskarr = dmsk.const_array(mfi);

                    for (int ns = 0; ns < this->m_smooth_num_sweeps; ++ns) {
                        mlndlap_gauss_seidel_ha(bx, solarr, rhsarr,
                                                AMREX_D_DECL(sxarr,syarr,szarr),
                                                dmskarr, dxinvarr
#if (AMREX_SPACEDIM == 2)
                                                ,is_rz
#endif
                            );
                    }
                }
            }
        }
        else
        {
#ifdef AMREX_USE_GPU
            if (Gpu::inLaunchRegion())
            {
#if (AMREX_SPACEDIM == 1)
                bool const line_solve = false;
#elif (AMREX_SPACEDIM == 2)
                bool const line_solve = !regular_coarsening && !is_rz;
#else
                bool const line_solve = !regular_coarsening;
#endif
                if (line_solve)
                {
#if (AMREX_SPACEDIM > 1)
                    // Line Gauss-Seidel along the direction of the smallest
                    // cell size, as on the CPU, but with the lines colored so
                    // that lines of one color are not coupled.
                    int idir = -1;
#if (AMREX_SPACEDIM == 2)
                    if (dxinvarr[0] <= dxinvarr[1]) { idir = 1; }
                    if (dxinvarr[1] <= dxinvarr[0]) { idir = 0; }
#else
                    if ((dxinvarr[0] <= dxinvarr[2]) && (dxinvarr[1] <= dxinvarr[2])) { idir = 2; }
                    if ((dxinvarr[0] <= dxinvarr[1]) && (dxinvarr[2] <= dxinvarr[1])) { idir = 1; }
                    if ((dxinvarr[1] <= dxinvarr[0]) && (dxinvarr[2] <= dxinvarr[0])) { idir = 0; }
#endif
                    MF tmp(sol.boxArray(), sol.DistributionMap(), 2, 0,
                           MFInfo().SetArena(The_Async_Arena()));
                    for (MFIter mfi(sol); mfi.isValid(); ++mfi)
                    {
                        Box const& vbx = mfi.validbox();
                        Array4<RT const> const& sarr = sigma[0]->const_array(mfi);
                        Array4<RT> const& solarr = sol.array(mfi);
                        Array4<RT const> const& rhsarr = rhs.const_array(mfi);
                        Array4<int const> const& dmskarr = dmsk.const_array(mfi);
                        Array4<RT> const& tmparr = tmp.array(mfi);
                        int const ilo = vbx.smallEnd(idir);
                        int const ihi = vbx.bigEnd(idir);
                        IntVect const vlo = vbx.smallEnd();
                        for (int color = 0; color < AMREX_D_TERM(1,*2,*2); ++color)
                        {
                            // Line starts of this color: every other node in
                            // each direction across the lines.
                            IntVect off(0);
                            IntVect nlines(1);
                            for (int d = 0, bit = 0; d < AMREX_SPACEDIM; ++d) {
                                if (d != idir) {
                                    off[d] = (color >> bit) & 1;
                                    nlines[d] = (vbx.length(d) - off[d] + 1) / 2;
                                    ++bit;
                                }
                            }
                            if (nlines.min() <= 0) { continue; }
                            ParallelFor(Box(IntVect(0), nlines - 1),
                            [=] AMREX_GPU_DEVICE (int p, int q, int s) noexcept
                            {
                                amrex::ignore_unused(p,q,s);
                                IntVect iv(AMREX_D_DECL(p,q,s));
                                iv = vlo + off + iv*2;
                                iv[idir] = ilo;
#if (AMREX_SPACEDIM == 2)
                                mlndlap_gs_line_aa(iv[0], iv[1], idir, ilo, ihi, solarr, rhsarr,
                                                   sarr, dmskarr, tmparr, dxinvarr);
#else
                                mlndlap_gs_line_aa(iv[0], iv[1], iv[2], idir, ilo, ihi, solarr, rhsarr,
                                                   sarr, dmskarr, tmparr, dxinvarr);
#endif
                            });
                        }
                    }
#endif
                }
                else
                {
                    auto const& sarr_ma = sigma[0]->const_arrays();
                    for (int color = 0; color < AMREX_D_TERM(2,*2,*2); ++color)
                    {
                        ParallelForStrided(sol, IntVect(2), multicolor_offset(color),
                        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
                        {
                            mlndlap_gscolor_aa(i,j,k, solarr_ma[box_no], rhsarr_ma[box_no],
                                               sarr_ma[box_no], dmskarr_ma[box_no], dxinvarr
#if (AMREX_SPACEDIM == 2)
                                               ,is_rz
#endif
                                );
                        });
                    }
                }
            } else
#endif
            {
#ifdef AMREX_USE_OMP
#pragma omp parallel
#endif
                for (MFIter mfi(sol); mfi.isValid(); ++mfi)
                {
                    const Box& bx = mfi.validbox();
                    Array4<RT const> const& sarr = sigma[0]->const_array(mfi);
                    Array4<RT> const& solarr = sol.array(mfi);
                    Array4<RT const> const& rhsarr = rhs.const_array(mfi);
                    Array4<int const> const& dmskarr = dmsk.const_array(mfi);

#if defined(AMREX_USE_GPU) && (AMREX_SPACEDIM == 2)
                    // RZ: point smoother, as in the GPU launch path
                    if ( regular_coarsening || is_rz )
#else
                    if ( regular_coarsening )
#endif
                    {
                        for (int ns = 0; ns < this->m_smooth_num_sweeps; ++ns) {
                            mlndlap_gauss_seidel_aa(bx, solarr, rhsarr,
                                                    sarr, dmskarr, dxinvarr
#if (AMREX_SPACEDIM == 2)
                                                    ,is_rz
#endif
                                );
                        }
                    }
                    else {
                        for (int ns = 0; ns < this->m_smooth_num_sweeps; ++ns) {
                            mlndlap_gauss_seidel_with_line_solve_aa(bx, solarr, rhsarr,
                                                                    sarr, dmskarr, dxinvarr
#if (AMREX_SPACEDIM == 2)
                                                                    ,is_rz
#endif
                                );
                        }
                    }
                }
            }
        }

        Gpu::streamSyncUnlessNoSync();
    }
    else
    {
        MF Ax(sol.boxArray(), sol.DistributionMap(), 1, 0, MFInfo().SetArena(The_Async_Arena()));
        Fapply(amrlev, mglev, Ax, sol);

#ifdef AMREX_USE_GPU
        auto const& Axarr_ma = Ax.const_arrays();
#endif

        if (this->m_coarsening_strategy == CoarseningStrategy::RAP)
        {
#ifdef AMREX_USE_GPU
            if (Gpu::inLaunchRegion())
            {
                auto const& starr_ma = stencil->const_arrays();
                ParallelFor(sol, [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
                {
                    mlndlap_jacobi_sten(i,j,k,solarr_ma[box_no],Axarr_ma[box_no](i,j,k),
                                        rhsarr_ma[box_no],starr_ma[box_no],
                                        dmskarr_ma[box_no]);
                });
            } else
#endif
            {
#ifdef AMREX_USE_OMP
#pragma omp parallel
#endif
                for (MFIter mfi(sol,true); mfi.isValid(); ++mfi)
                {
                    const Box& bx = mfi.tilebox();
                    Array4<RT> const& solarr = sol.array(mfi);
                    Array4<RT const> const& Axarr = Ax.const_array(mfi);
                    Array4<RT const> const& rhsarr = rhs.const_array(mfi);
                    Array4<RT const> const& stenarr = stencil->const_array(mfi);
                    Array4<int const> const& dmskarr = dmsk.const_array(mfi);

                    mlndlap_jacobi_sten(bx,solarr,Axarr,rhsarr,stenarr,dmskarr);
                }
            }
        }
        else if (sigma[0] == nullptr)
        {
            RT const_sigma = m_const_sigma;
#ifdef AMREX_USE_GPU
            if (Gpu::inLaunchRegion())
            {
                ParallelFor(sol, [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
                {
                    mlndlap_jacobi_c(i,j,k,solarr_ma[box_no],Axarr_ma[box_no](i,j,k),
                                     rhsarr_ma[box_no],const_sigma,
                                     dmskarr_ma[box_no], dxinvarr);
                });
            } else
#endif
            {
#ifdef AMREX_USE_OMP
#pragma omp parallel
#endif
                for (MFIter mfi(sol,true); mfi.isValid(); ++mfi)
                {
                    const Box& bx = mfi.tilebox();
                    Array4<RT> const& solarr = sol.array(mfi);
                    Array4<RT const> const& Axarr = Ax.const_array(mfi);
                    Array4<RT const> const& rhsarr = rhs.const_array(mfi);
                    Array4<int const> const& dmskarr = dmsk.const_array(mfi);

                    mlndlap_jacobi_c (bx, solarr, Axarr, rhsarr, const_sigma,
                                      dmskarr, dxinvarr);
                }
            }
        }
        else if ( (m_use_harmonic_average && mglev > 0) || m_use_mapped )
        {
#ifdef AMREX_USE_GPU
            if (Gpu::inLaunchRegion())
            {
                AMREX_D_TERM(MultiArray4<RT const> const& sxarr_ma = sigma[0]->const_arrays();,
                             MultiArray4<RT const> const& syarr_ma = sigma[1]->const_arrays();,
                             MultiArray4<RT const> const& szarr_ma = sigma[2]->const_arrays(););
                ParallelFor(sol, [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
                {
                    mlndlap_jacobi_ha(i,j,k,solarr_ma[box_no],Axarr_ma[box_no](i,j,k),rhsarr_ma[box_no],
                                      AMREX_D_DECL(sxarr_ma[box_no],syarr_ma[box_no],szarr_ma[box_no]),
                                      dmskarr_ma[box_no], dxinvarr);
                });
            } else
#endif
            {
#ifdef AMREX_USE_OMP
#pragma omp parallel
#endif
                for (MFIter mfi(sol,true); mfi.isValid(); ++mfi)
                {
                    const Box& bx = mfi.tilebox();
                    AMREX_D_TERM(Array4<RT const> const& sxarr = sigma[0]->const_array(mfi);,
                                 Array4<RT const> const& syarr = sigma[1]->const_array(mfi);,
                                 Array4<RT const> const& szarr = sigma[2]->const_array(mfi););
                    Array4<RT> const& solarr = sol.array(mfi);
                    Array4<RT const> const& Axarr = Ax.const_array(mfi);
                    Array4<RT const> const& rhsarr = rhs.const_array(mfi);
                    Array4<int const> const& dmskarr = dmsk.const_array(mfi);

                    mlndlap_jacobi_ha (bx, solarr, Axarr, rhsarr, AMREX_D_DECL(sxarr,syarr,szarr),
                                       dmskarr, dxinvarr);
                }
            }
        }
        else
        {
#ifdef AMREX_USE_GPU
            if (Gpu::inLaunchRegion())
            {
                auto const& sarr_ma = sigma[0]->const_arrays();
                ParallelFor(sol, [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
                {
                    mlndlap_jacobi_aa(i,j,k,solarr_ma[box_no],Axarr_ma[box_no](i,j,k),
                                      rhsarr_ma[box_no],sarr_ma[box_no],
                                      dmskarr_ma[box_no], dxinvarr);
                });
            } else
#endif
            {
#ifdef AMREX_USE_OMP
#pragma omp parallel
#endif
                for (MFIter mfi(sol,true); mfi.isValid(); ++mfi)
                {
                    const Box& bx = mfi.tilebox();
                    Array4<RT const> const& sarr = sigma[0]->const_array(mfi);
                    Array4<RT> const& solarr = sol.array(mfi);
                    Array4<RT const> const& Axarr = Ax.const_array(mfi);
                    Array4<RT const> const& rhsarr = rhs.const_array(mfi);
                    Array4<int const> const& dmskarr = dmsk.const_array(mfi);

                    mlndlap_jacobi_aa (bx, solarr, Axarr, rhsarr, sarr,
                                       dmskarr, dxinvarr);
                }
            }
        }

        Gpu::streamSyncUnlessNoSync();
    }
}

template <typename MF>
void
MLNodeLaplacianT<MF>::updateVelocity (const Vector<MF*>& vel, const Vector<MF const*>& sol) const
{
    [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};
#if (AMREX_SPACEDIM == 2)
    bool is_rz = m_is_rz;
#endif
    // When sigma was set up with AMREX_SPACEDIM components (mesh mapping
    // or harmonic averaging), each velocity component needs its own
    // sigma direction.  Otherwise fall through to the scalar-sigma path.
    // The RAP stencil is built from sigma component 0 alone, so the
    // correction must use that component too.
#if (AMREX_SPACEDIM >= 2)
    const bool aniso_sigma = m_use_mapped &&
        (this->m_coarsening_strategy != CoarseningStrategy::RAP);
#endif

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (int amrlev = 0; amrlev < this->m_num_amr_levels; ++amrlev)
    {
        const auto& sigma = m_sigma[amrlev][0][0];
#if (AMREX_SPACEDIM >= 2)
        const auto& sigma_y = m_sigma[amrlev][0][1];
#endif
#if (AMREX_SPACEDIM == 3)
        const auto& sigma_z = m_sigma[amrlev][0][2];
#endif
        const auto dxinv = this->toRT(this->m_geom[amrlev][0].InvCellSizeArray());
#ifdef AMREX_USE_EB
        const auto *factory = ebFactory(amrlev);
        const FabArray<EBCellFlagFab>* flags = (factory) ? &(factory->getMultiEBCellFlagFab()) : nullptr;
        const MF* vfrac = ebVolFrac(factory);
        const MF* intg = m_integral[amrlev].get();
#endif
        for (MFIter mfi(*vel[amrlev], TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.tilebox();
            Array4<RT> const& varr = vel[amrlev]->array(mfi);
            Array4<RT const> const& solarr = sol[amrlev]->const_array(mfi);
#ifdef AMREX_USE_EB
            bool regular = !factory;
            if (factory)
            {
                Array4<RT const> const& sigmaarr = sigma->const_array(mfi);
                auto type = (*flags)[mfi].getType(bx);
                Array4<RT const> const& vfracarr = vfrac->const_array(mfi);
                Array4<RT const> const& intgarr = intg->const_array(mfi);
                if (type == FabType::covered)
                {
                    AMREX_HOST_DEVICE_PARALLEL_FOR_4D(bx, AMREX_SPACEDIM, i, j, k, n,
                    {
                        varr(i,j,k,n) = 0.0;
                    });
                }
                else if (type == FabType::singlevalued)
                {
                    // NOTE: mlndlap_mknewu_eb still uses only sigma_x.  Anisotropic
                    // sigma with EB is not supported in this patch; add
                    // mlndlap_mknewu_eb_ha if that combination is needed.
                    AMREX_HOST_DEVICE_FOR_3D(bx, i, j, k,
                    {
                        mlndlap_mknewu_eb(i,j,k, varr, solarr, sigmaarr, vfracarr, intgarr, dxinv);
                    });
                }
                else
                {
                    regular = true;
                }
            }
            if (regular)
#endif
            {
                if (sigma) {
                    Array4<RT const> const& sigmaarr = sigma->const_array(mfi);
#if (AMREX_SPACEDIM >= 2)
                    if (aniso_sigma) {
                        Array4<RT const> const& syarr = sigma_y->const_array(mfi);
#if (AMREX_SPACEDIM == 2)
                        AMREX_HOST_DEVICE_PARALLEL_FOR_3D (bx, i, j, k,
                        {
                            mlndlap_mknewu_ha(i,j,k,varr,solarr,sigmaarr,syarr,dxinv,is_rz);
                        });
#else
                        Array4<RT const> const& szarr = sigma_z->const_array(mfi);
                        AMREX_HOST_DEVICE_PARALLEL_FOR_3D (bx, i, j, k,
                        {
                            mlndlap_mknewu_ha(i,j,k,varr,solarr,sigmaarr,syarr,szarr,dxinv);
                        });
#endif
                    } else {
#if (AMREX_SPACEDIM == 2)
                        AMREX_HOST_DEVICE_PARALLEL_FOR_3D (bx, i, j, k,
                        {
                            mlndlap_mknewu(i,j,k,varr,solarr,sigmaarr,dxinv,is_rz);
                        });
#else
                        AMREX_HOST_DEVICE_PARALLEL_FOR_3D (bx, i, j, k,
                        {
                            mlndlap_mknewu(i,j,k,varr,solarr,sigmaarr,dxinv);
                        });
#endif
                    }
#else
                    AMREX_HOST_DEVICE_PARALLEL_FOR_3D (bx, i, j, k,
                    {
                        mlndlap_mknewu(i,j,k,varr,solarr,sigmaarr,dxinv);
                    });
#endif
                } else {
                    RT const_sigma = m_const_sigma;
#if (AMREX_SPACEDIM == 2)
                    AMREX_HOST_DEVICE_PARALLEL_FOR_3D (bx, i, j, k,
                    {
                        mlndlap_mknewu_c(i,j,k,varr,solarr,const_sigma,dxinv,is_rz);
                    });
#else
                    AMREX_HOST_DEVICE_PARALLEL_FOR_3D (bx, i, j, k,
                    {
                        mlndlap_mknewu_c(i,j,k,varr,solarr,const_sigma,dxinv);
                    });
#endif
                }
            }
        }
    }
}

template <typename MF>
void
MLNodeLaplacianT<MF>::compGrad (int amrlev, MF& grad, MF& sol) const
{
#if (AMREX_SPACEDIM == 2)
    bool is_rz = m_is_rz;
#endif

    RT sigma = RT(-1.0);

    AMREX_ASSERT(grad.nComp() >= AMREX_SPACEDIM);

    const auto dxinv = this->toRT(this->m_geom[amrlev][0].InvCellSizeArray());
#ifdef AMREX_USE_EB
    const auto *factory = ebFactory(amrlev);
    const FabArray<EBCellFlagFab>* flags = (factory) ? &(factory->getMultiEBCellFlagFab()) : nullptr;
    const MF* vfrac = ebVolFrac(factory);
    const MF* intg = m_integral[amrlev].get();
#endif

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(grad, TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        Array4<RT> const& garr = grad.array(mfi);
        Array4<RT const> const& solarr = sol.const_array(mfi);

        AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( bx, AMREX_SPACEDIM, i, j, k, n,
        {
            garr(i,j,k,n) = 0.0;
        });

#ifdef AMREX_USE_EB
        bool regular = !factory;
        if (factory)
        {
            auto type = (*flags)[mfi].getType(bx);
            Array4<RT const> const& vfracarr = vfrac->const_array(mfi);
            Array4<RT const> const& intgarr = intg->const_array(mfi);
            if (type == FabType::covered)
            { }
            else if (type == FabType::singlevalued)
            {
              AMREX_HOST_DEVICE_FOR_3D(bx, i, j, k,
              {
                  mlndlap_mknewu_eb_c(i,j,k, garr, solarr, sigma, vfracarr, intgarr, dxinv);
              });
            }
            else
            {
                regular = true;
            }
        }
        if (regular)
#endif
        {

#if (AMREX_SPACEDIM == 2)
            AMREX_HOST_DEVICE_PARALLEL_FOR_3D (bx, i, j, k,
            {
                mlndlap_mknewu_c(i,j,k,garr,solarr,sigma,dxinv,is_rz);
            });
#else
            AMREX_HOST_DEVICE_PARALLEL_FOR_3D (bx, i, j, k,
            {
                mlndlap_mknewu_c(i,j,k,garr,solarr,sigma,dxinv);
            });
#endif
        }
    }
}

template <typename MF>
void
MLNodeLaplacianT<MF>::getFluxes (const Vector<MF*> & a_flux, const Vector<MF*>& a_sol) const
{
#if (AMREX_SPACEDIM == 2)
    bool is_rz = m_is_rz;
#endif
    // When sigma was set up with AMREX_SPACEDIM components (mesh mapping),
    // each flux component needs its own sigma direction.  Otherwise fall
    // through to the scalar-sigma path.  The RAP stencil is built from
    // sigma component 0 alone, so the fluxes must use that component too.
#if (AMREX_SPACEDIM >= 2)
    const bool aniso_sigma = m_use_mapped &&
        (this->m_coarsening_strategy != CoarseningStrategy::RAP);
#endif

    AMREX_ASSERT(a_flux[0]->nComp() >= AMREX_SPACEDIM);

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (int amrlev = 0; amrlev < this->m_num_amr_levels; ++amrlev)
    {
        const auto& sigma = m_sigma[amrlev][0][0];
#if (AMREX_SPACEDIM >= 2)
        const auto& sigma_y = m_sigma[amrlev][0][1];
#endif
#if (AMREX_SPACEDIM == 3)
        const auto& sigma_z = m_sigma[amrlev][0][2];
#endif
        const auto dxinv = this->toRT(this->m_geom[amrlev][0].InvCellSizeArray());
#ifdef AMREX_USE_EB
        const auto *factory = ebFactory(amrlev);
        const FabArray<EBCellFlagFab>* flags = (factory) ? &(factory->getMultiEBCellFlagFab()) : nullptr;
        const MF* vfrac = ebVolFrac(factory);
        const MF* intg = m_integral[amrlev].get();
#endif

        // Initialize to zero because we only want -(sigma * grad(phi))

        for (MFIter mfi(*a_flux[amrlev], TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.tilebox();
            Array4<RT> const& farr = a_flux[amrlev]->array(mfi);
            Array4<RT const> const& solarr = a_sol[amrlev]->const_array(mfi);

            AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( bx, AMREX_SPACEDIM, i, j, k, n,
            {
                farr(i,j,k,n) = 0.0;
            });

#ifdef AMREX_USE_EB
            bool regular = !factory;
            if (factory)
            {
                Array4<RT const> const& sigmaarr = sigma->array(mfi);
                auto type = (*flags)[mfi].getType(bx);
                Array4<RT const> const& vfracarr = vfrac->const_array(mfi);
                Array4<RT const> const& intgarr = intg->const_array(mfi);
                if (type == FabType::covered)
                { }
                else if (type == FabType::singlevalued)
                {
                    // NOTE: mlndlap_mknewu_eb still uses only sigma_x.  Anisotropic
                    // sigma with EB is not supported in this patch; add
                    // mlndlap_mknewu_eb_ha if that combination is needed.
                    AMREX_HOST_DEVICE_FOR_3D(bx, i, j, k,
                    {
                        mlndlap_mknewu_eb(i,j,k, farr, solarr, sigmaarr, vfracarr, intgarr, dxinv);
                    });
                }
                else
                {
                    regular = true;
                }
            }
            if (regular)
#endif
            {
                if (sigma) {
                    Array4<RT const> const& sigmaarr = sigma->array(mfi);
#if (AMREX_SPACEDIM >= 2)
                    if (aniso_sigma) {
                        Array4<RT const> const& syarr = sigma_y->const_array(mfi);
#if (AMREX_SPACEDIM == 2)
                        AMREX_HOST_DEVICE_PARALLEL_FOR_3D (bx, i, j, k,
                        {
                            mlndlap_mknewu_ha(i,j,k,farr,solarr,sigmaarr,syarr,dxinv,is_rz);
                        });
#else
                        Array4<RT const> const& szarr = sigma_z->const_array(mfi);
                        AMREX_HOST_DEVICE_PARALLEL_FOR_3D (bx, i, j, k,
                        {
                            mlndlap_mknewu_ha(i,j,k,farr,solarr,sigmaarr,syarr,szarr,dxinv);
                        });
#endif
                    } else {
#if (AMREX_SPACEDIM == 2)
                        AMREX_HOST_DEVICE_PARALLEL_FOR_3D (bx, i, j, k,
                        {
                            mlndlap_mknewu(i,j,k,farr,solarr,sigmaarr,dxinv,is_rz);
                        });
#else
                        AMREX_HOST_DEVICE_PARALLEL_FOR_3D (bx, i, j, k,
                        {
                            mlndlap_mknewu(i,j,k,farr,solarr,sigmaarr,dxinv);
                        });
#endif
                    }
#else
                    AMREX_HOST_DEVICE_PARALLEL_FOR_3D (bx, i, j, k,
                    {
                        mlndlap_mknewu(i,j,k,farr,solarr,sigmaarr,dxinv);
                    });
#endif
                } else {
                    RT const_sigma = m_const_sigma;
#if (AMREX_SPACEDIM == 2)
                    AMREX_HOST_DEVICE_PARALLEL_FOR_3D (bx, i, j, k,
                    {
                        mlndlap_mknewu_c(i,j,k,farr,solarr,const_sigma,dxinv,is_rz);
                    });
#else
                    AMREX_HOST_DEVICE_PARALLEL_FOR_3D (bx, i, j, k,
                    {
                        mlndlap_mknewu_c(i,j,k,farr,solarr,const_sigma,dxinv);
                    });
#endif
                }
            }
        }
    }
}

template <typename MF>
void
MLNodeLaplacianT<MF>::compDivergence (const Vector<MF*>& rhs, const Vector<MF*>& vel)
{
    compRHS(rhs, vel, Vector<const MF*>(), Vector<MF*>());
}

template <typename MF>
void
MLNodeLaplacianT<MF>::compRHS (const Vector<MF*>& rhs, const Vector<MF*>& vel,  // NOLINT(readability-convert-member-functions-to-static)
                               const Vector<const MF*>& rhnd,
                               const Vector<MF*>& a_rhcc)
{
    [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};
#if (AMREX_SPACEDIM == 1)
    amrex::ignore_unused(rhs,vel,rhnd,a_rhcc);
    amrex::Abort("MLNodeLaplacian::compRHS: 1D not supported");
#else
    //
    // Note that div vel we copmute on a coarse/fine nodes is not a
    // composite divergence.  It has been restricted so that it is suitable
    // as RHS for our geometric multigrid solver with a MG hirerachy
    // including multiple AMR levels.
    //
    // Also note that even for RAP, we do doubling at Nuemann boundary,
    // because unimposeNeumannBC will be called on rhs for RAP.
    //

    BL_PROFILE("MLNodeLaplacian::compRHS()");

    if (!this->m_masks_built) { this->buildMasks(); }

#ifdef AMREX_USE_EB
    if (!m_integral_built) { buildIntegral(); }
    if (m_build_surface_integral && !m_surface_integral_built) { buildSurfaceIntegral(); }
#endif

#if (AMREX_SPACEDIM == 2)
    bool is_rz = m_is_rz;
#endif

    const auto lobc = this->LoBC();
    const auto hibc = this->HiBC();

    bool has_inflow = false;
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
        has_inflow = has_inflow || (lobc[idim] == LinOpBCType::inflow ||
                                    hibc[idim] == LinOpBCType::inflow);
    }

    Vector<std::unique_ptr<MF> > rhcc(this->m_num_amr_levels);
    Vector<std::unique_ptr<MF> > rhs_cc(this->m_num_amr_levels);

    for (int ilev = 0; ilev < this->m_num_amr_levels; ++ilev)
    {
        const Geometry& geom = this->m_geom[ilev][0];
        AMREX_ASSERT(vel[ilev]->nComp() >= AMREX_SPACEDIM);
        AMREX_ASSERT(vel[ilev]->nGrowVect().allGE(1));

        if (has_inflow) { // Zero out transverse velocity so that it's not seen.
            Box domain = geom.Domain();
            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                if (lobc[idim] != LinOpBCType::inflow) {
                    domain.growLo(idim,1);
                }
                if (hibc[idim] != LinOpBCType::inflow) {
                    domain.growHi(idim,1);
                }
            }
            const auto dlo = domain.smallEnd();
            const auto dhi = domain.bigEnd();
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
            for (MFIter mfi(*vel[ilev],TilingIfNotGPU()); mfi.isValid(); ++mfi)
            {
                const Box& bx = mfi.growntilebox(1);
                Array4<RT> const& vfab = vel[ilev]->array(mfi);
                if ( ! domain.contains(bx) ) {
                    AMREX_HOST_DEVICE_PARALLEL_FOR_3D(bx, i, j, k,
                    {
                        IntVect cell(AMREX_D_DECL(i,j,k));
                        for (int in = 0; in < AMREX_SPACEDIM; ++in) {
                            for (int it = 0; it < AMREX_SPACEDIM; ++it) {
                                if (it != in) {
                                    if (cell[in] < dlo[in] || cell[in] > dhi[in]) {
                                        vfab(i,j,k,it) = RT(0.0);
                                    }
                                }
                            }
                        }
                    });
                }
            }
        }

        vel[ilev]->FillBoundary(0, AMREX_SPACEDIM, IntVect(1), geom.periodicity());

        if (ilev < a_rhcc.size() && a_rhcc[ilev])
        {
            rhcc[ilev] = std::make_unique<MF>(a_rhcc[ilev]->boxArray(),
                                              a_rhcc[ilev]->DistributionMap(), 1, 1,
                                              MFInfo().SetArena(The_Async_Arena()));
            rhcc[ilev]->setVal(0.0);
            amrex::Copy(*rhcc[ilev], *a_rhcc[ilev], 0, 0, 1, 0);
            rhcc[ilev]->FillBoundary(geom.periodicity());

            rhs_cc[ilev] = std::make_unique<MF>(rhs[ilev]->boxArray(),
                                                rhs[ilev]->DistributionMap(), 1, 0,
                                                MFInfo().SetArena(The_Async_Arena()));
        }

        const auto dxinvarr = this->toRT(geom.InvCellSizeArray());
        const Box& nddom = amrex::surroundingNodes(geom.Domain());
        // Second-order divergence at wall and inflow nodes (setBoundaryDivuCorrection; see
        // mlndlap_divu_wall_corr and mlndlap_rhcc_wall_corr), added after the Neumann scaling.
        // Not supported with RZ (the RZ stencil weights by r).  With EB, only at wall nodes
        // whose cells are all regular
        // (mlndlap_wall_corr_regular): mlndlap_divu_eb and mlndlap_rhcc_eb have no correction.
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!(m_bndry_divu_corr && m_is_rz),
            "MLNodeLaplacian: setBoundaryDivuCorrection(true) is not supported with setRZCorrection(true)");
        const bool wall_corr = m_bndry_divu_corr;

        const iMultiFab& dmsk = *this->m_dirichlet_mask[ilev][0];

#ifdef AMREX_USE_EB
        const auto *factory = ebFactory(ilev);
        const FabArray<EBCellFlagFab>* flags = (factory) ? &(factory->getMultiEBCellFlagFab()) : nullptr;
        const MF* vfrac = ebVolFrac(factory);
        const MultiCutFab* barea = (factory) ? &(factory->getBndryArea()) : nullptr;
        const MF* intg = m_integral[ilev].get();
        const MF* sintg = m_surface_integral[ilev].get();

        AMREX_ALWAYS_ASSERT(ilev == this->m_num_amr_levels-1 || this->AMRRefRatio(ilev) == 2
                            || factory == nullptr || factory->isAllRegular());

        const bool wall_check_eb = wall_corr && factory && !factory->isAllRegular();
        AMREX_ALWAYS_ASSERT(!wall_check_eb || flags->nGrow() >= 1);
#endif

        MFItInfo mfi_info;
        if (Gpu::notInLaunchRegion()) { mfi_info.EnableTiling().SetDynamic(true); }
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(*rhs[ilev],mfi_info); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.tilebox();
            Array4<RT> const& rhsarr = rhs[ilev]->array(mfi);
            Array4<RT const> const& velarr = vel[ilev]->const_array(mfi);
            Array4<int const> const& dmskarr = dmsk.const_array(mfi);

#ifdef AMREX_USE_EB
            bool regular = !factory;
            FabType typ = FabType::regular;
            if (factory)
            {
                const auto& flag = (*flags)[mfi];
                const auto& ccbx = amrex::grow(amrex::enclosedCells(bx),1);
                typ = flag.getType(ccbx);
                if (typ == FabType::covered)
                {
                    AMREX_HOST_DEVICE_PARALLEL_FOR_3D(bx, i, j, k,
                    {
                        rhsarr(i,j,k) = 0.0;
                    });
                }
                else if (typ == FabType::singlevalued)
                {
                    Array4<RT const> const& vfracarr = vfrac->const_array(mfi);
                    Array4<RT const> const& intgarr = intg->const_array(mfi);
                    AMREX_HOST_DEVICE_FOR_3D(bx, i, j, k,
                    {
                        mlndlap_divu_eb(i,j,k,rhsarr,velarr,vfracarr,intgarr,dmskarr,dxinvarr,nddom,lobc,hibc);
                    });

                    if constexpr (std::is_same_v<MF,MultiFab>) {
                        if (m_eb_vel_dot_n[ilev]) {
                            Array4<RT const> const& eb_vel_dot_n = m_eb_vel_dot_n[ilev]->const_array(mfi);
                            Array4<RT const> const& bareaarr = barea->const_array(mfi);
                            Array4<RT const> const& sintgarr = sintg->const_array(mfi);

                            AMREX_HOST_DEVICE_FOR_3D(bx, i, j, k,
                            {
                                add_eb_flow_contribution(i,j,k,rhsarr,dmskarr,
                                    dxinvarr,bareaarr,sintgarr,eb_vel_dot_n);
                            });
                        }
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
#if (AMREX_SPACEDIM == 2)
                AMREX_HOST_DEVICE_PARALLEL_FOR_3D (bx, i, j, k,
                {
                    mlndlap_divu(i,j,k,rhsarr,velarr,dmskarr,dxinvarr,
                                 nddom,lobc,hibc,is_rz);
                });
#else
                AMREX_HOST_DEVICE_PARALLEL_FOR_3D (bx, i, j, k,
                {
                    mlndlap_divu(i,j,k,rhsarr,velarr,dmskarr,dxinvarr,
                                 nddom,lobc,hibc);
                });
#endif
            }

            mlndlap_impose_neumann_bc(bx, rhsarr, nddom, lobc, hibc);

            // The wall correction, on the wall nodes only.  With EB, only at the wall nodes
            // whose cells are all regular, in any box that is not covered.
            bool wall_box = wall_corr;
#ifdef AMREX_USE_EB
            wall_box = wall_box && (typ != FabType::covered);
            Array4<EBCellFlag const> wall_flag{};
            if (wall_box && wall_check_eb) { wall_flag = flags->const_array(mfi); }
#endif
            if (wall_box) {
                mlndlap_for_each_wall_node(bx, nddom, lobc, hibc,
                [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
#ifdef AMREX_USE_EB
                    if (wall_check_eb &&
                        !mlndlap_wall_corr_regular(i,j,k,wall_flag,nddom,lobc,hibc)) { return; }
#endif
                    mlndlap_divu_wall_corr(i,j,k,rhsarr,velarr,dmskarr,dxinvarr,nddom,lobc,hibc);
                });
            }

            if (rhcc[ilev])
            {
                Array4<RT> const& rhs_cc_a = rhs_cc[ilev]->array(mfi);
                Array4<RT const> const& rhccarr = rhcc[ilev]->const_array(mfi);
#ifdef AMREX_USE_EB
                if (typ == FabType::singlevalued)
                {
                    Array4<RT const> const& vfracarr = vfrac->const_array(mfi);
                    Array4<RT const> const& intgarr = intg->const_array(mfi);
                    AMREX_HOST_DEVICE_FOR_3D(bx, i, j, k,
                    {
                        rhs_cc_a(i,j,k) = mlndlap_rhcc_eb<RT>(i,j,k,rhccarr,vfracarr,intgarr,dmskarr);
                    });
                }
                else if (typ == FabType::covered)
                {
                    AMREX_HOST_DEVICE_PARALLEL_FOR_3D(bx, i, j, k,
                    {
                        rhs_cc_a(i,j,k) = 0.0;
                    });
                }
                else
#endif
                {
                    AMREX_HOST_DEVICE_PARALLEL_FOR_3D(bx, i, j, k,
                    {
                        rhs_cc_a(i,j,k) = mlndlap_rhcc(i, j, k, rhccarr, dmskarr);
                    });
                }

                mlndlap_impose_neumann_bc(bx, rhs_cc_a, nddom, lobc, hibc);

                if (wall_box) {
                    mlndlap_for_each_wall_node(bx, nddom, lobc, hibc,
                    [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                    {
#ifdef AMREX_USE_EB
                        if (wall_check_eb &&
                            !mlndlap_wall_corr_regular(i,j,k,wall_flag,nddom,lobc,hibc)) { return; }
#endif
                        mlndlap_rhcc_wall_corr(i,j,k,rhs_cc_a,rhccarr,dmskarr,nddom,lobc,hibc);
                    });
                }
            }
        }
    }

    Vector<std::unique_ptr<MF> > frhs(this->m_num_amr_levels);

    for (int ilev = 0; ilev < this->m_num_amr_levels-1; ++ilev)
    {
        const int amrrr = this->AMRRefRatio(ilev);
        const Geometry& fgeom = this->m_geom[ilev+1][0];
        AMREX_ALWAYS_ASSERT(amrrr == 2 || amrrr == 4);

        frhs[ilev] = std::make_unique<MF>(amrex::coarsen(rhs[ilev+1]->boxArray(),amrrr),
                                          rhs[ilev+1]->DistributionMap(), 1, 0,
                                          MFInfo().SetArena(The_Async_Arena()));

        const Box& ccfdom = fgeom.Domain();
        const auto fdxinv = this->toRT(fgeom.InvCellSizeArray());
        const iMultiFab& fdmsk = *this->m_dirichlet_mask[ilev+1][0];

        MFItInfo mfi_info;
        if (Gpu::notInLaunchRegion()) { mfi_info.EnableTiling().SetDynamic(true); }
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(*frhs[ilev],mfi_info); mfi.isValid(); ++mfi)
        {
            const Box& cbx = mfi.tilebox();
            const Box& fvbx = amrex::refine(mfi.validbox(),amrrr);
            const Box& cc_fvbx = amrex::enclosedCells(fvbx);

            Box bx_vel = cc_fvbx;
            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim)
            {
                if (this->m_lobc[0][idim] == LinOpBCType::inflow)
                {
                    if (bx_vel.smallEnd(idim) == ccfdom.smallEnd(idim)) {
                        bx_vel.growLo(idim, 1);
                    }
                }
                if (this->m_hibc[0][idim] == LinOpBCType::inflow)
                {
                    if (bx_vel.bigEnd(idim) == ccfdom.bigEnd(idim)) {
                        bx_vel.growHi(idim, 1);
                    }
                }
            }

            Array4<RT> const& rhsarr = frhs[ilev]->array(mfi);
            Array4<RT const> const& velarr = vel[ilev+1]->const_array(mfi);
            Array4<RT const> const& rhsarr_fine = rhs[ilev+1]->const_array(mfi);
            Array4<int const> const& mskarr = fdmsk.const_array(mfi);
#if (AMREX_SPACEDIM == 2)
            if (amrrr == 2) {
                AMREX_HOST_DEVICE_PARALLEL_FOR_3D(cbx, i, j, k,
                {
                    mlndlap_divu_fine_contrib<2>(i,j,k,fvbx,bx_vel,rhsarr,velarr,rhsarr_fine,
                                                 mskarr,fdxinv,is_rz);
                });
            } else {
                AMREX_HOST_DEVICE_PARALLEL_FOR_3D(cbx, i, j, k,
                {
                    mlndlap_divu_fine_contrib<4>(i,j,k,fvbx,bx_vel,rhsarr,velarr,rhsarr_fine,
                                                 mskarr,fdxinv,is_rz);
                });
            }
#elif (AMREX_SPACEDIM == 3)
            if (amrrr == 2) {
                AMREX_HOST_DEVICE_PARALLEL_FOR_3D(cbx, i, j, k,
                {
                    mlndlap_divu_fine_contrib<2>(i,j,k,fvbx,bx_vel,rhsarr,velarr,rhsarr_fine,
                                                 mskarr,fdxinv);
                });
            } else {
                AMREX_HOST_DEVICE_PARALLEL_FOR_3D(cbx, i, j, k,
                {
                    mlndlap_divu_fine_contrib<4>(i,j,k,fvbx,bx_vel,rhsarr,velarr,rhsarr_fine,
                                                 mskarr,fdxinv);
                });
            }
#endif

            if (rhcc[ilev+1])
            {
                // xxxxx TODO: incorrect if cut cells are too close to coarse/fine boundary
                Array4<RT const> const& rhccarr = rhcc[ilev+1]->const_array(mfi);
                if (amrrr == 2) {
                    AMREX_HOST_DEVICE_FOR_3D(cbx, i, j, k,
                    {
                        mlndlap_rhcc_fine_contrib<2>(i,j,k,cc_fvbx,rhsarr,rhccarr,mskarr);
                    });
                } else {
                    AMREX_HOST_DEVICE_FOR_3D(cbx, i, j, k,
                    {
                        mlndlap_rhcc_fine_contrib<4>(i,j,k,cc_fvbx,rhsarr,rhccarr,mskarr);
                    });
                }
            }
        }
    }

    for (int ilev = 0; ilev < this->m_num_amr_levels; ++ilev)
    {
        if (rhs_cc[ilev]) {
            amrex::Add(*rhs[ilev], *rhs_cc[ilev], 0, 0, 1, 0);
        }
    }

    for (int ilev = this->m_num_amr_levels-2; ilev >= 0; --ilev)
    {
        const Geometry& cgeom = this->m_geom[ilev][0];

        MF crhs(rhs[ilev]->boxArray(), rhs[ilev]->DistributionMap(), 1, 0,
                MFInfo().SetArena(The_Async_Arena()));
        crhs.setVal(0.0);
        crhs.ParallelAdd(*frhs[ilev], cgeom.periodicity());

        const Box& cccdom = cgeom.Domain();
        const Box& cccdom_p = cgeom.growPeriodicDomain(1);
        Box cccdom_pi = cccdom_p;
        for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
            if (lobc[idim] == LinOpBCType::inflow) {
                cccdom_pi.growLo(idim,1);
            }
            if (hibc[idim] == LinOpBCType::inflow) {
                cccdom_pi.growHi(idim,1);
            }
        }
        const Box& cnddom = amrex::surroundingNodes(cccdom);
        const auto cdxinv = this->toRT(cgeom.InvCellSizeArray());
        const iMultiFab& cdmsk = *this->m_dirichlet_mask[ilev][0];
        const iMultiFab& c_nd_mask = *this->m_nd_fine_mask[ilev];
        const iMultiFab& c_cc_mask = *this->m_cc_fine_mask[ilev];
        const auto& has_fine_bndry = *this->m_has_fine_bndry[ilev];

        MFItInfo mfi_info;
        if (Gpu::notInLaunchRegion()) { mfi_info.EnableTiling().SetDynamic(true); }
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(*rhs[ilev],mfi_info); mfi.isValid(); ++mfi)
        {
            if (has_fine_bndry[mfi])
            {
                const Box& bx = mfi.tilebox();

                Array4<RT> const& rhsarr = rhs[ilev]->array(mfi);
                Array4<RT const> const& velarr = vel[ilev]->const_array(mfi);
                Array4<RT const> const& crhsarr = crhs.const_array(mfi);
                Array4<int const> const& cdmskarr = cdmsk.const_array(mfi);
                Array4<int const> const& ndmskarr = c_nd_mask.const_array(mfi);
                Array4<int const> const& ccmskarr = c_cc_mask.const_array(mfi);

                Array4<RT const> rhccarr = (rhcc[ilev])
                    ? rhcc[ilev]->const_array(mfi) : Array4<RT const>{};
#if (AMREX_SPACEDIM == 2)
                AMREX_HOST_DEVICE_FOR_3D(bx, i, j, k,
                {
                    mlndlap_divu_cf_contrib(i,j,k,rhsarr,velarr,crhsarr,rhccarr,
                                            cdmskarr,ndmskarr,ccmskarr,
                                            is_rz,
                                            cdxinv,cccdom_p,cccdom_pi,cnddom,lobc,hibc);
                });
#elif (AMREX_SPACEDIM == 3)
                AMREX_HOST_DEVICE_FOR_3D(bx, i, j, k,
                {
                    mlndlap_divu_cf_contrib(i,j,k,rhsarr,velarr,crhsarr,rhccarr,
                                            cdmskarr,ndmskarr,ccmskarr,
                                            cdxinv,cccdom_p,cccdom_pi,cnddom,lobc,hibc);
                });
#endif
            }
        }
    }

    for (int ilev = 0; ilev < this->m_num_amr_levels; ++ilev)
    {
        if (ilev < rhnd.size() && rhnd[ilev]) {
            amrex::Add(*rhs[ilev], *rhnd[ilev], 0, 0, 1, 0);
        }
    }

#ifdef AMREX_USE_EB
    if constexpr (std::is_same_v<MF,MultiFab>) {
        for (int ilev = 0; ilev < this->m_num_amr_levels; ++ilev) {
            amrex::EB_set_covered(*rhs[ilev], 0.0);
        }
    }
#endif
#endif
}

/// \cond DOXYGEN_IGNORE
template void MLNodeLaplacianT<MultiFab>::averageDownCoeffs ();
template void MLNodeLaplacianT<MultiFab>::averageDownCoeffsToCoarseAmrLevel (int);
template void MLNodeLaplacianT<MultiFab>::averageDownCoeffsSameAmrLevel (int);
template void MLNodeLaplacianT<MultiFab>::Fapply (int, int, MultiFab&, const MultiFab&) const;
template void MLNodeLaplacianT<MultiFab>::Fsmooth (int, int, MultiFab&, const MultiFab&) const;
template void MLNodeLaplacianT<MultiFab>::updateVelocity (const Vector<MultiFab*>&,
                                                          const Vector<MultiFab const*>&) const;
template void MLNodeLaplacianT<MultiFab>::compGrad (int, MultiFab&, MultiFab&) const;
template void MLNodeLaplacianT<MultiFab>::getFluxes (const Vector<MultiFab*>&, const Vector<MultiFab*>&) const;
template void MLNodeLaplacianT<MultiFab>::compDivergence (const Vector<MultiFab*>&, const Vector<MultiFab*>&);
template void MLNodeLaplacianT<MultiFab>::compRHS (const Vector<MultiFab*>&, const Vector<MultiFab*>&,
                                                   const Vector<const MultiFab*>&, const Vector<MultiFab*>&);
#ifdef AMREX_MLMG_HAS_FLOAT
template void MLNodeLaplacianT<fMultiFab>::averageDownCoeffs ();
template void MLNodeLaplacianT<fMultiFab>::averageDownCoeffsToCoarseAmrLevel (int);
template void MLNodeLaplacianT<fMultiFab>::averageDownCoeffsSameAmrLevel (int);
template void MLNodeLaplacianT<fMultiFab>::Fapply (int, int, fMultiFab&, const fMultiFab&) const;
template void MLNodeLaplacianT<fMultiFab>::Fsmooth (int, int, fMultiFab&, const fMultiFab&) const;
template void MLNodeLaplacianT<fMultiFab>::updateVelocity (const Vector<fMultiFab*>&,
                                                           const Vector<fMultiFab const*>&) const;
template void MLNodeLaplacianT<fMultiFab>::compGrad (int, fMultiFab&, fMultiFab&) const;
template void MLNodeLaplacianT<fMultiFab>::getFluxes (const Vector<fMultiFab*>&, const Vector<fMultiFab*>&) const;
template void MLNodeLaplacianT<fMultiFab>::compDivergence (const Vector<fMultiFab*>&, const Vector<fMultiFab*>&);
template void MLNodeLaplacianT<fMultiFab>::compRHS (const Vector<fMultiFab*>&, const Vector<fMultiFab*>&,
                                                    const Vector<const fMultiFab*>&, const Vector<fMultiFab*>&);
#endif
/// \endcond

}

namespace amrex::detail { void mlndlap_anchor_misc () {} } // see mlndlap_link_parts
