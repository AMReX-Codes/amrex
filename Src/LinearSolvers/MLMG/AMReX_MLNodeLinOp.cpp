
#include <AMReX_MLNodeLinOp.H>
#include <AMReX_MLAlgMG.H>
#include <AMReX_MLNodeLinOp_K.H>
#include <AMReX_MLMG_K.H>
#include <AMReX_MultiFabUtil.H>

#ifdef AMREX_USE_EB
#include <AMReX_EBMultiFabUtil.H>
#endif

#ifdef AMREX_USE_OMP
#include <omp.h>
#endif

namespace amrex {

template <typename MF>
MLNodeLinOpT<MF>::MLNodeLinOpT ()
{
    this->m_ixtype = IntVect::TheNodeVector();
}

template <typename MF>
void
MLNodeLinOpT<MF>::define (const Vector<Geometry>& a_geom,
                          const Vector<BoxArray>& a_grids,
                          const Vector<DistributionMapping>& a_dmap,
                          const LPInfo& a_info,
                          const Vector<FabFactory<FAB> const*>& a_factory,
                          int a_eb_limit_coarsening)
{
    bool eb_limit_coarsening;
    if (a_eb_limit_coarsening < 0) { // default
#if defined(AMREX_USE_HYPRE) && (AMREX_SPACEDIM > 1)
        eb_limit_coarsening = true;
#else
        eb_limit_coarsening = false;
#endif
    } else {
        eb_limit_coarsening = a_eb_limit_coarsening;
    }

    MLLinOpT<MF>::define(a_geom, a_grids, a_dmap, a_info, a_factory, eb_limit_coarsening);

    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!this->hasHiddenDimension(),
                                     "Nodal solver cannot have any hidden dimensions");

    // A re-define starts over.
    m_masks_built = false;
    m_overset_dirichlet_mask = false;
    m_precond_weight_mask.clear();

    m_dirichlet_mask.resize(this->m_num_amr_levels);
    for (int amrlev = 0; amrlev < this->m_num_amr_levels; ++amrlev) {
        m_dirichlet_mask[amrlev].resize(this->m_num_mg_levels[amrlev]);
        for (int mglev = 0; mglev < this->m_num_mg_levels[amrlev]; ++mglev)
        {
            m_dirichlet_mask[amrlev][mglev] = std::make_unique<iMultiFab>
                (amrex::convert(this->m_grids[amrlev][mglev],IntVect::TheNodeVector()),
                 this->m_dmap[amrlev][mglev], 1, 0);
            m_dirichlet_mask[amrlev][mglev]->setVal(0); // non-Dirichlet by default
        }
    }

    m_owner_mask_top = makeOwnerMask(this->m_grids[0][0],
                                      this->m_dmap[0][0],
                                      this->m_geom[0][0]);
    if (this->m_num_mg_levels[0] == 1) {
        m_owner_mask_bottom = std::make_unique<iMultiFab>(*m_owner_mask_top, amrex::make_alias, 0,
                                                          m_owner_mask_top->nComp());
    } else {
        m_owner_mask_bottom = makeOwnerMask(this->m_grids[0][this->m_num_mg_levels[0]-1],
                                             this->m_dmap[0][this->m_num_mg_levels[0]-1],
                                             this->m_geom[0][this->m_num_mg_levels[0]-1]);
    }

    m_cc_fine_mask.resize(this->m_num_amr_levels);
    m_nd_fine_mask.resize(this->m_num_amr_levels);
    m_has_fine_bndry.resize(this->m_num_amr_levels);
    for (int amrlev = 0; amrlev < this->m_num_amr_levels; ++amrlev)
    {
        if (amrlev < this->m_num_amr_levels-1)
        {
            m_nd_fine_mask[amrlev] = std::make_unique<iMultiFab>
                (amrex::convert(this->m_grids[amrlev][0],IntVect::TheNodeVector()),
                 this->m_dmap[amrlev][0], 1, 0);
            m_cc_fine_mask[amrlev] = std::make_unique<iMultiFab>
                (this->m_grids[amrlev][0], this->m_dmap[amrlev][0], 1, 1);
        } else {
            m_cc_fine_mask[amrlev] = std::make_unique<iMultiFab>
                (this->m_grids[amrlev][0], this->m_dmap[amrlev][0], 1, 1, MFInfo().SetAlloc(false));
        }
        m_has_fine_bndry[amrlev] = std::make_unique<LayoutData<int> >(this->m_grids[amrlev][0],
                                                                      this->m_dmap[amrlev][0]);
    }

    m_norm_fine_mask.resize(this->m_num_amr_levels-1);
    for (int amrlev = 0; amrlev < this->m_num_amr_levels-1; ++amrlev) {
        m_norm_fine_mask[amrlev] = std::make_unique<iMultiFab>
            (makeFineMask(amrex::convert(this->m_grids[amrlev][0], IntVect(1)), this->m_dmap[amrlev][0],
                          amrex::convert(this->m_grids[amrlev+1][0], IntVect(1)),
                          IntVect(this->m_amr_ref_ratio[amrlev]), 1, 0));
    }
}

template <typename MF>
void
MLNodeLinOpT<MF>::prepareForSolve ()
{
    for (int amrlev = 0; amrlev < this->m_num_amr_levels-1; ++amrlev) {
        fixUpResidualMask(amrlev, *m_norm_fine_mask[amrlev]);
    }
}

template <typename MF>
std::unique_ptr<iMultiFab>
MLNodeLinOpT<MF>::makeOwnerMask (const BoxArray& a_ba, const DistributionMapping& dm,
                                 const Geometry& geom)
{
    const BoxArray& ba = amrex::convert(a_ba, IntVect::TheNodeVector());
    MultiFab foo(ba,dm,1,0, MFInfo().SetAlloc(false));
    return foo.OwnerMask(geom.periodicity());
}

template <typename MF>
void
MLNodeLinOpT<MF>::nodalSync (int amrlev, int mglev, MF& mf) const
{
    mf.OverrideSync(this->m_geom[amrlev][mglev].periodicity());
}

template <typename MF>
void
MLNodeLinOpT<MF>::solutionResidual (int amrlev, MF& resid, MF& x, const MF& b,
                                    const MF* /*crse_bcdata*/)
{
    const int mglev = 0;
    const int ncomp = b.nComp();
    apply(amrlev, mglev, resid, x, BCMode::Inhomogeneous, StateMode::Solution);

    const iMultiFab& dmsk = *m_dirichlet_mask[amrlev][0];
#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && resid.isFusingCandidate()) {
        auto const& resma = resid.arrays();
        auto const& bma = b.const_arrays();
        auto const& dma = dmsk.const_arrays();
        ParallelFor(resid, IntVect(0), ncomp,
        [=] AMREX_GPU_DEVICE (int bno, int i, int j, int k, int n) noexcept
        {
            if (dma[bno](i,j,k)) {
                resma[bno](i,j,k,n) = 0.0;
            } else {
                resma[bno](i,j,k,n) = bma[bno](i,j,k,n) - resma[bno](i,j,k,n);
            }
        });
        if (!Gpu::inNoSyncRegion()) {
            Gpu::streamSynchronize();
        }
        return;
    }
#endif
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(resid, TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        Array4<RT> const& res = resid.array(mfi);
        Array4<RT const> const& bb = b.const_array(mfi);
        Array4<int const> const& dd = dmsk.const_array(mfi);
        AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( bx, ncomp, i, j, k, n,
        {
            if (dd(i,j,k)) {
                res(i,j,k,n) = 0.0;
            } else {
                res(i,j,k,n) = bb(i,j,k,n) - res(i,j,k,n);
            }
        });
    }
}

template <typename MF>
void
MLNodeLinOpT<MF>::correctionResidual (int amrlev, int mglev, MF& resid, MF& x, const MF& b,
                                      BCMode /*bc_mode*/, const MF* /*crse_bcdata*/)
{
    apply(amrlev, mglev, resid, x, BCMode::Homogeneous, StateMode::Correction);
    int ncomp = b.nComp();
    MF::Xpay(resid, RT(-1.0), b, 0, 0, ncomp, IntVect(0));
}

template <typename MF>
void
MLNodeLinOpT<MF>::apply (int amrlev, int mglev, MF& out, MF& in, BCMode bc_mode,
                         StateMode s_mode, const MLMGBndryT<MF>*) const
{
    applyBC(amrlev, mglev, in, bc_mode, s_mode);
    Fapply(amrlev, mglev, out, in);
}

template <typename MF>
void
MLNodeLinOpT<MF>::smooth (int amrlev, int mglev, MF& sol, const MF& rhs,
                          bool skip_fillboundary, int niter) const
{
    for (int i = 0; i < niter; ++i) {
        if (!skip_fillboundary) {
            applyBC(amrlev, mglev, sol, BCMode::Homogeneous, StateMode::Correction);
        }
        Fsmooth(amrlev, mglev, sol, rhs);
        skip_fillboundary = false;
    }
    if (niter > 0 && smoothNeedsNodalSync()) {
        nodalSync(amrlev, mglev, sol);
    }
}

template <typename MF>
auto
MLNodeLinOpT<MF>::xdoty (int amrlev, int mglev, const MF& x, const MF& y, bool local) const -> RT
{
    amrex::ignore_unused(amrlev);
    AMREX_ASSERT(amrlev==0);
    AMREX_ASSERT(mglev+1==this->m_num_mg_levels[0] || mglev==0);
    const auto& mask = (mglev+1 == this->m_num_mg_levels[0]) ? m_bottom_dot_mask : m_coarse_dot_mask;
    const int ncomp = y.nComp();
    const IntVect nghost(0);
    RT result = amrex::Dot(mask, x, 0, y, 0, ncomp, nghost, true);
    if (!local) {
        ParallelAllReduce::Sum(result, ParallelContext::CommunicatorSub());
    }
    return result;
}

template <typename MF>
auto
MLNodeLinOpT<MF>::dotProductPrecond (Vector<MF const*> const& x,
                                     Vector<MF const*> const& y,
                                     bool local) const -> RT
{
    RT result = 0;
    const int ncomp = x[0]->nComp();
    for (int ilev = 0; ilev < this->NAMRLevels(); ++ilev) {
        result += amrex::Dot(m_precond_weight_mask[ilev],
                             *x[ilev],0,*y[ilev],0,ncomp,IntVect(0),true);
    }
    if (!local) {
        ParallelAllReduce::Sum(result, ParallelContext::CommunicatorSub());
    }
    return result;
}

template <typename MF>
auto
MLNodeLinOpT<MF>::norm2Precond (Vector<MF const*> const& x) const -> RT
{
    RT result = 0;
    const int ncomp = x[0]->nComp();
    for (int ilev = 0; ilev < this->NAMRLevels(); ++ilev) {
        result += amrex::Dot(m_precond_weight_mask[ilev],
                             *x[ilev],0,ncomp,IntVect(0),true);
    }
    ParallelAllReduce::Sum(result, ParallelContext::CommunicatorSub());
    return std::sqrt(result);
}

template <typename MF>
auto
MLNodeLinOpT<MF>::getSolvabilityOffset (int amrlev, int mglev, MF const& rhs) const -> Vector<RT>
{
    amrex::ignore_unused(amrlev);
    AMREX_ASSERT(amrlev==0 && (mglev+1==this->m_num_mg_levels[0] || mglev==0));
    AMREX_ASSERT(this->getNComp() == 1);

    const auto& mask = (mglev+1 == this->m_num_mg_levels[0]) ? m_bottom_dot_mask : m_coarse_dot_mask;
    const auto& mask_ma = mask.const_arrays();
    const auto& rhs_ma = rhs.const_arrays();
    auto r = ParReduce(TypeList<ReduceOpSum,ReduceOpSum>{}, TypeList<RT,RT>{},
                       rhs, IntVect(0),
                       [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
                           -> GpuTuple<RT,RT>
                       {
                           return { mask_ma[box_no](i,j,k) * rhs_ma[box_no](i,j,k),
                                    mask_ma[box_no](i,j,k) };
                       });

    RT s1 = amrex::get<0>(r);
    RT s2 = amrex::get<1>(r);
    ParallelAllReduce::Sum<RT>(Vector<std::reference_wrapper<RT>>{s1,s2}, ParallelContext::CommunicatorSub());
    return {s1/s2};
}

template <typename MF>
void
MLNodeLinOpT<MF>::fixSolvabilityByOffset (int /*amrlev*/, int /*mglev*/, MF& rhs,
                                          Vector<RT> const& offset) const
{
    rhs.plus(-offset[0], 0, 1);
}

namespace {

template <typename MF>
void MLNodeLinOp_set_dot_mask (MF& dot_mask, iMultiFab const& omask, Geometry const& geom,
                               GpuArray<LinOpBCType,AMREX_SPACEDIM> const& lobc,
                               GpuArray<LinOpBCType,AMREX_SPACEDIM> const& hibc,
                               MLNodeLinOpCoarseningStrategy strategy)
{
    Box nddomain = amrex::surroundingNodes(geom.Domain());

    if (strategy != MLNodeLinOpCoarseningStrategy::Sigma) {
        nddomain.grow(1000); // hack to avoid masks being modified at Neumann boundary
    }

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(dot_mask,TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        auto const& dfab = dot_mask.array(mfi);
        Array4<int const> const& sfab = omask.const_array(mfi);
        AMREX_LAUNCH_HOST_DEVICE_LAMBDA ( bx, tbx,
        {
            mlndlap_set_dot_mask(tbx, dfab, sfab, nddomain, lobc, hibc);
        });
    }
}

}

template <typename MF>
void
MLNodeLinOpT<MF>::buildMasks ()
{
    if (m_masks_built) { return; }

    BL_PROFILE("MLNodeLinOp::buildMasks()");

    m_masks_built = true;

    bool singular_bc = false; // no Dirichlet BC and level 0 covers the domain
    auto itlo = std::ranges::find(this->m_lobc[0], BCType::Dirichlet);
    auto ithi = std::ranges::find(this->m_hibc[0], BCType::Dirichlet);
    if (itlo == this->m_lobc[0].end() && ithi == this->m_hibc[0].end())
    {  // No Dirichlet
        singular_bc = this->m_domain_covered[0];
    }
    m_is_singular = singular_bc && !m_overset_dirichlet_mask;

    const auto lobc = this->LoBC();
    const auto hibc = this->HiBC();

    for (int amrlev = 0; amrlev < this->m_num_amr_levels; ++amrlev)
    {
        for (int mglev = 0; mglev < this->m_num_mg_levels[amrlev]; ++mglev)
        {
            const Geometry& geom = this->m_geom[amrlev][mglev];
            const auto& period = geom.periodicity();
            const Box& ccdomain = geom.Domain();
            const Box& nddomain = amrex::surroundingNodes(ccdomain);

            auto& dmask = *m_dirichlet_mask[amrlev][mglev];

            iMultiFab ccm(this->m_grids[amrlev][mglev],this->m_dmap[amrlev][mglev],1,1,
                          MFInfo().SetArena(The_Async_Arena()));
            ccm.BuildMask(ccdomain,period,0,1,2,0);

            MFItInfo mfi_info;
            if (Gpu::notInLaunchRegion()) { mfi_info.SetDynamic(true); }

            if (m_overset_dirichlet_mask && mglev > 0) {
                const auto& dmask_fine = *m_dirichlet_mask[amrlev][mglev-1];
                IntVect const ratio = (amrlev > 0) ? IntVect(this->mg_coarsen_ratio)
                                                   : this->mg_coarsen_ratio_vec[mglev-1];
                amrex::average_down_nodal(dmask_fine, dmask, ratio);
            }
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
            for (MFIter mfi(dmask, mfi_info); mfi.isValid(); ++mfi)
            {
                const Box& ndbx = mfi.validbox();
                Array4<int> const& mskarr = dmask.array(mfi);
                Array4<int const> const& ccarr = ccm.const_array(mfi);
                AMREX_LAUNCH_HOST_DEVICE_LAMBDA ( ndbx, tbx,
                {
                    mlndlap_set_dirichlet_mask(tbx, mskarr, ccarr, nddomain, lobc, hibc);
                });
            }
        }
    }

    for (int amrlev = 0; amrlev < this->m_num_amr_levels-1; ++amrlev)
    {
        iMultiFab& cc_mask = *m_cc_fine_mask[amrlev];
        iMultiFab& nd_mask = *m_nd_fine_mask[amrlev];
        LayoutData<int>& has_cf = *m_has_fine_bndry[amrlev];
        const Box& ccdom = this->m_geom[amrlev][0].Domain();

        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(this->AMRRefRatio(amrlev) == 2 || this->AMRRefRatio(amrlev) == 4,
                                         "ref_ratio != 2 and 4 not supported");

        cc_mask = amrex::makeFineMask(cc_mask, *m_cc_fine_mask[amrlev+1], cc_mask.nGrowVect(),
                                      IntVect(this->AMRRefRatio(amrlev)), this->m_geom[amrlev][0].periodicity(),
                                      0, 1, has_cf); // coarse: 0, fine: 1

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(cc_mask); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.validbox();
            Array4<int> const& fab = cc_mask.array(mfi);
            mlndlap_fillbc_cc<int>(bx,fab,ccdom,lobc,hibc);
        }

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(nd_mask,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.tilebox();
            Array4<int> const& nmsk = nd_mask.array(mfi);
            Array4<int const> const& cmsk = cc_mask.const_array(mfi);
            AMREX_HOST_DEVICE_PARALLEL_FOR_3D (bx, i, j, k,
            {
                mlndlap_set_nodal_mask(i,j,k,nmsk,cmsk);
            });
        }
    }

    // The coarse MG levels inject the overset mask, which can drop all known
    // nodes from the bottom level.  Covered EB nodes (1) do not count.
    m_is_bottom_singular = m_is_singular ||
        (singular_bc && m_overset_dirichlet_mask &&
         m_dirichlet_mask[0].back()->max(0) < nodelap_detail::overset_node);

    auto& has_cf = *m_has_fine_bndry[this->m_num_amr_levels-1];
#ifdef AMREX_USE_OMP
#pragma omp parallel
#endif
    for (MFIter mfi(has_cf); mfi.isValid(); ++mfi)
    {
        has_cf[mfi] = 0;
    }

    {
        int amrlev = 0;
        int mglev = this->m_num_mg_levels[amrlev]-1;
        const Geometry& geom = this->m_geom[amrlev][mglev];
        const iMultiFab& omask = *m_owner_mask_bottom;
        m_bottom_dot_mask.define(omask.boxArray(), omask.DistributionMap(), 1, 0);
        MLNodeLinOp_set_dot_mask(m_bottom_dot_mask, omask, geom, lobc, hibc, m_coarsening_strategy);
    }

    if (isBottomSingular())
    {
        int amrlev = 0;
        int mglev = 0;
        const Geometry& geom = this->m_geom[amrlev][mglev];
        const iMultiFab& omask = *m_owner_mask_top;
        m_coarse_dot_mask.define(omask.boxArray(), omask.DistributionMap(), 1, 0);
        MLNodeLinOp_set_dot_mask(m_coarse_dot_mask, omask, geom, lobc, hibc, m_coarsening_strategy);
    }
}

template <typename MF>
void
MLNodeLinOpT<MF>::preparePrecond ()
{
    if (m_precond_weight_mask.empty()) {
        m_precond_weight_mask.resize(this->m_num_amr_levels);
        for (int ilev = 0; ilev < this->m_num_amr_levels; ++ilev) {
            m_precond_weight_mask[ilev].define(amrex::convert(this->m_grids[ilev][0],IntVect(1)),
                                               this->m_dmap[ilev][0], 1, 0);
            auto omask = makeOwnerMask(this->m_grids[ilev][0],
                                       this->m_dmap[ilev][0],
                                       this->m_geom[ilev][0]);
            const auto lobc = this->LoBC();
            const auto hibc = this->HiBC();
            Box nddomain = amrex::surroundingNodes(this->m_geom[ilev][0].Domain());
            if (m_coarsening_strategy != CoarseningStrategy::Sigma) {
                nddomain.grow(1000); // hack to avoid masks being modified at Neumann boundary
            }
            if (ilev < this->m_num_amr_levels-1) {
                auto const& fmask = *m_nd_fine_mask[ilev];
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
                for (MFIter mfi(m_precond_weight_mask[ilev],TilingIfNotGPU());
                     mfi.isValid(); ++mfi)
                {
                    const Box& bx = mfi.tilebox();
                    Array4<RT> const& dfab = m_precond_weight_mask[ilev].array(mfi);
                    Array4<int const> const& sfab = omask->const_array(mfi);
                    Array4<int const> const& ffab = fmask.const_array(mfi);
                    AMREX_LAUNCH_HOST_DEVICE_LAMBDA ( bx, tbx,
                    {
                        mlndlap_set_dot_mask(tbx, dfab, sfab, ffab, nddomain, lobc, hibc);
                    });
                }
            } else {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
                for (MFIter mfi(m_precond_weight_mask[ilev],TilingIfNotGPU());
                     mfi.isValid(); ++mfi)
                {
                    const Box& bx = mfi.tilebox();
                    Array4<RT> const& dfab = m_precond_weight_mask[ilev].array(mfi);
                    Array4<int const> const& sfab = omask->const_array(mfi);
                    AMREX_LAUNCH_HOST_DEVICE_LAMBDA ( bx, tbx,
                    {
                        mlndlap_set_dot_mask(tbx, dfab, sfab, nddomain, lobc, hibc);
                    });
                }
            }
        }
    }
}

template <typename MF>
void
MLNodeLinOpT<MF>::setDirichletNodesToZero (int amrlev, int mglev, MF& mf) const
{
    auto const& maskma = m_dirichlet_mask[amrlev][mglev]->const_arrays();
    auto const& ma = mf.arrays();
    const int ncomp = this->getNComp();
    ParallelFor(mf, IntVect(0), ncomp,
    [=] AMREX_GPU_DEVICE (int bno, int i, int j, int k, int n)
    {
        if (maskma[bno](i,j,k)) { ma[bno](i,j,k,n) = RT(0.0); }
    });
    Gpu::streamSyncUnlessNoSync();
#ifdef AMREX_USE_EB
    if constexpr (std::is_same_v<MF,MultiFab>) {
        EB_set_covered(mf, 0, ncomp, 0, RT(0.0));
    }
#endif
}

template <typename MF>
void
MLNodeLinOpT<MF>::setOversetMask (int amrlev, const iMultiFab& a_dmask)
{
    [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(*m_dirichlet_mask[amrlev][0], TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        Array4<int const> const& omsk = a_dmask.const_array(mfi);
        Array4<int> const& dmsk = m_dirichlet_mask[amrlev][0]->array(mfi);
        Box const& bx = mfi.tilebox();
        AMREX_HOST_DEVICE_PARALLEL_FOR_3D(bx, i, j, k,
        {
            dmsk(i,j,k) = (omsk(i,j,k) == 0) ? nodelap_detail::overset_node : 0;
        });
    }
    m_masks_built = false;
    m_overset_dirichlet_mask = true;
    this->template spForward<MLNodeLinOpT>([&] (auto* sp) { sp->setOversetMask(amrlev, a_dmask); });
}

template <typename MF>
void
MLNodeLinOpT<MF>::applyOverset (int amrlev, MF& mf) const
{
    if (!m_overset_dirichlet_mask) { return; }

    auto const& dmsk = m_dirichlet_mask[amrlev][0]->const_arrays();
    auto const& ma = mf.arrays();
    amrex::ParallelFor(mf, IntVect(0), this->getNComp(),
    [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
    {
        if (dmsk[box_no](i,j,k) == nodelap_detail::overset_node) {
            ma[box_no](i,j,k,n) = RT(0.0);
        }
    });
    Gpu::streamSyncUnlessNoSync();
}

template <typename MF>
void
MLNodeLinOpT<MF>::applyBC (int amrlev, int mglev, MF& phi, BCMode/* bc_mode*/,
                           StateMode state_mode, bool skip_fillboundary) const
{
    BL_PROFILE("MLNodeLinOp::applyBC()");

    m_in_solution_mode = state_mode == StateMode::Solution;

    const Geometry& geom = this->m_geom[amrlev][mglev];
    const Box& nd_domain = amrex::surroundingNodes(geom.Domain());

    if (!skip_fillboundary) {
        phi.FillBoundaryAndSync(geom.periodicity());
    }

    if (m_coarsening_strategy == CoarseningStrategy::Sigma)
    {
        const auto lobc = this->LoBC();
        const auto hibc = this->HiBC();
#ifdef AMREX_USE_GPU
        if (Gpu::inLaunchRegion()) {
            // One launch over the slabs outside gdomain of all boxes.
            GpuArray<bool,AMREX_SPACEDIM> bflo, bfhi;
            Box gdomain = nd_domain;
            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                bflo[idim] = lobc[idim] == LinOpBCType::Neumann || lobc[idim] == LinOpBCType::inflow;
                bfhi[idim] = hibc[idim] == LinOpBCType::Neumann || hibc[idim] == LinOpBCType::inflow;
                if (! bflo[idim]) { gdomain.growLo(idim,1); }
                if (! bfhi[idim]) { gdomain.growHi(idim,1); }
            }
            if (int(m_bc_tags.size()) <= amrlev) { m_bc_tags.resize(amrlev+1); }
            if (int(m_bc_tags[amrlev].size()) <= mglev) { m_bc_tags[amrlev].resize(mglev+1); }
            auto& cache = m_bc_tags[amrlev][mglev];
            if (!cache.tags.is_defined() || (cache.gdomain != gdomain) ||
                (cache.ba != phi.boxArray()) || (cache.dm != phi.DistributionMap()))
            {
                Vector<LocalIndexBoxTag> tags;
                for (MFIter mfi(phi); mfi.isValid(); ++mfi) {
                    for (Box const& b : amrex::boxDiff(amrex::grow(mfi.validbox(),1), gdomain)) {
                        tags.push_back({mfi.LocalIndex(), b});
                    }
                }
                cache.ba = phi.boxArray();
                cache.dm = phi.DistributionMap();
                cache.gdomain = gdomain;
                cache.tags.define(tags);
            }
            auto const& ma = phi.arrays();
            ParallelFor(cache.tags, [=] AMREX_GPU_DEVICE (int i, int j, int k,
                                                          LocalIndexBoxTag const& tag) noexcept
            {
                mlndlap_bc_doit(i, j, k, ma[tag.local_index], nd_domain, gdomain, bflo, bfhi);
            });
            if (!Gpu::inNoSyncRegion()) { Gpu::streamSynchronize(); }
            return;
        }
#endif
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(phi); mfi.isValid(); ++mfi)
        {
            Array4<RT> const& fab = phi.array(mfi);
            mlndlap_applybc(mfi.validbox(),fab,nd_domain,lobc,hibc);
        }
    }
}

template <typename MF>
void
MLNodeLinOpT<MF>::resizeMultiGrid (int new_size)
{
    if (new_size <= 0 || new_size >= this->m_num_mg_levels[0]) { return; }

    if (m_dirichlet_mask[0].size() > new_size) {
        m_dirichlet_mask[0].resize(new_size);
    }

    int const amrlev = 0;
    int const mglev = new_size-1;
    if (mglev == 0) {
        m_owner_mask_bottom = std::make_unique<iMultiFab>(*m_owner_mask_top, amrex::make_alias, 0,
                                                          m_owner_mask_top->nComp());
    } else {
        m_owner_mask_bottom = makeOwnerMask(this->m_grids[0][mglev],
                                             this->m_dmap[0][mglev],
                                             this->m_geom[0][mglev]);
    }

    if (m_masks_built)
    {
        if (m_is_bottom_singular && !m_is_singular) { // the new bottom may have overset nodes
            m_is_bottom_singular = (m_dirichlet_mask[0].back()->max(0) < nodelap_detail::overset_node);
        }
        const auto lobc = this->LoBC();
        const auto hibc = this->HiBC();
        const Geometry& geom = this->m_geom[amrlev][mglev];
        const iMultiFab& omask = *m_owner_mask_bottom;
        m_bottom_dot_mask = MF();
        m_bottom_dot_mask.define(omask.boxArray(), omask.DistributionMap(), 1, 0);
        MLNodeLinOp_set_dot_mask(m_bottom_dot_mask, omask, geom, lobc, hibc, m_coarsening_strategy);
    }

    MLLinOpT<MF>::resizeMultiGrid(new_size);
}

template <typename MF>
void
MLNodeLinOpT<MF>::buildMGHierarchy ()
{
    BL_PROFILE("MLNodeLinOp::buildMGHierarchy()");
    MLLinOpT<MF>::buildMGHierarchy();

    // Level 0 is kept, because it may hold an overset mask.
    int const nmglevs = this->m_num_mg_levels[0];
    m_dirichlet_mask[0].resize(nmglevs);
    for (int mglev = 1; mglev < nmglevs; ++mglev) {
        m_dirichlet_mask[0][mglev] = std::make_unique<iMultiFab>
            (amrex::convert(this->m_grids[0][mglev],IntVect::TheNodeVector()),
             this->m_dmap[0][mglev], 1, 0);
        m_dirichlet_mask[0][mglev]->setVal(0);
    }

    if (nmglevs > 1) {
        m_owner_mask_bottom = makeOwnerMask(this->m_grids[0][nmglevs-1],
                                             this->m_dmap[0][nmglevs-1],
                                             this->m_geom[0][nmglevs-1]);
    }

    m_masks_built = false;
}

template <typename MF>
auto
MLNodeLinOpT<MF>::normInf (int amrlev, MF const& mf, bool local) const -> RT
{
    const int ncomp = this->getNComp();
    const bool has_fine = amrlev < this->NAMRLevels() - 1;
    // Dirichlet and overset nodes do not count, since the user's rhs there may be NaN.
    iMultiFab const& dmask = *m_dirichlet_mask[amrlev][0];
    iMultiFab const& fmask = has_fine ? *m_norm_fine_mask[amrlev] : dmask;
    Math::detail::AbsNanToInf<RT> const absinf{};

    RT nm = 0.0;
#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion()) {
        auto const& ma = mf.const_arrays();
        auto const& dma = dmask.const_arrays();
        auto const& fma = fmask.const_arrays();
        nm = ParReduce(TypeList<ReduceOpMax>{}, TypeList<RT>{}, mf, IntVect(0),
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept -> GpuTuple<RT>
        {
            RT r = 0.0;
            if (!dma[box_no](i,j,k) && (!has_fine || fma[box_no](i,j,k))) {
                for (int n = 0; n < ncomp; ++n) {
                    r = amrex::max(r, absinf(ma[box_no](i,j,k,n)));
                }
            }
            return r;
        });
    } else
#endif
    {
#ifdef AMREX_USE_OMP
#pragma omp parallel reduction(max:nm)
#endif
        for (MFIter mfi(mf,true); mfi.isValid(); ++mfi) {
            Box const& bx = mfi.tilebox();
            auto const& a = mf.const_array(mfi);
            auto const& dm = dmask.const_array(mfi);
            auto const& fm = fmask.const_array(mfi);
            AMREX_LOOP_4D(bx, ncomp, i, j, k, n,
            {
                if (!dm(i,j,k) && (!has_fine || fm(i,j,k))) {
                    nm = std::max(nm, absinf(a(i,j,k,n)));
                }
            });
        }
    }

    if (!local) {
        ParallelAllReduce::Max(nm, ParallelContext::CommunicatorSub());
    }

    return nm;
}

template <typename MF>
void
MLNodeLinOpT<MF>::interpolationAmr (int famrlev, MF& fine, const MF& crse,
                                    IntVect const& nghost) const
{
    const int ncomp = this->getNComp();
    const int refratio = this->AMRRefRatio(famrlev-1);

    AMREX_ALWAYS_ASSERT(refratio == 2 || refratio == 4);
#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && fine.isFusingCandidate()) {
        auto const& fma = fine.arrays();
        auto const& cma = crse.const_arrays();
        if (refratio == 2) {
            ParallelFor(fine, nghost, ncomp,
            [=] AMREX_GPU_DEVICE (int bno, int i, int j, int k, int n) noexcept
            {
                mlmg_lin_nd_interp_r2(i,j,k,n,fma[bno],cma[bno]);
            });
        } else {
            ParallelFor(fine, nghost, ncomp,
            [=] AMREX_GPU_DEVICE (int bno, int i, int j, int k, int n) noexcept
            {
                mlmg_lin_nd_interp_r4(i,j,k,n,fma[bno],cma[bno]);
            });
        }
        if (!Gpu::inNoSyncRegion()) {
            Gpu::streamSynchronize();
        }
        return;
    }
#endif
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(fine, TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        Box fbx = mfi.tilebox();
        fbx.grow(nghost);
        Array4<RT> const& ffab = fine.array(mfi);
        Array4<RT const> const& cfab = crse.const_array(mfi);

        if (refratio == 2) {
            AMREX_HOST_DEVICE_FOR_4D ( fbx, ncomp, i, j, k, n,
            {
                mlmg_lin_nd_interp_r2(i,j,k,n,ffab,cfab);
            });
        } else {
            AMREX_HOST_DEVICE_FOR_4D ( fbx, ncomp, i, j, k, n,
            {
                mlmg_lin_nd_interp_r4(i,j,k,n,ffab,cfab);
            });
        }
    }
}

template <typename MF>
void
MLNodeLinOpT<MF>::averageDownAndSync (Vector<MF>& sol) const
{
    const int ncomp = this->getNComp();
    const int finest_amr_lev = this->NAMRLevels() - 1;

    nodalSync(finest_amr_lev, 0, sol[finest_amr_lev]);

    for (int falev = finest_amr_lev; falev > 0; --falev)
    {
        const auto& fmf = sol[falev  ];
        auto&       cmf = sol[falev-1];

        auto rr = this->AMRRefRatio(falev-1);
        MF tmpmf(amrex::coarsen(fmf.boxArray(), rr), fmf.DistributionMap(), ncomp, 0,
                 MFInfo().SetArena(The_Async_Arena()));
        amrex::average_down(fmf, tmpmf, 0, ncomp, rr);
        cmf.ParallelCopy(tmpmf, 0, 0, ncomp);
        nodalSync(falev-1, 0, cmf);
    }
}

template <typename MF>
void
MLNodeLinOpT<MF>::interpAssign (int amrlev, int fmglev, MF& fine, MF& crse) const
{
    const int ncomp = this->getNComp();

    const Geometry& crse_geom = this->Geom(amrlev,fmglev+1);
    const IntVect refratio = (amrlev > 0) ? IntVect(2) : this->mg_coarsen_ratio_vec[fmglev];
    AMREX_ALWAYS_ASSERT(refratio == 2);

    MF cfine;
    const MF* cmf;

    if (amrex::isMFIterSafe(crse, fine))
    {
        crse.FillBoundary(crse_geom.periodicity());
        cmf = &crse;
    }
    else
    {
        BoxArray cba = fine.boxArray();
        cba.coarsen(refratio);
        cfine.define(cba, fine.DistributionMap(), ncomp, 0, MFInfo().SetArena(The_Async_Arena()));
        cfine.ParallelCopy(crse, 0, 0, ncomp, 0, 0, crse_geom.periodicity());
        cmf = & cfine;
    }

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && fine.isFusingCandidate()) {
        auto const& fma = fine.arrays();
        auto const& cma = cmf->const_arrays();
        ParallelFor(fine, IntVect(0), ncomp,
        [=] AMREX_GPU_DEVICE (int bno, int i, int j, int k, int n) noexcept
        {
            mlmg_lin_nd_interp_r2(i,j,k,n,fma[bno],cma[bno]);
        });
        if (!Gpu::inNoSyncRegion()) {
            Gpu::streamSynchronize();
        }
        return;
    }
#endif

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(fine, TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& fbx = mfi.tilebox();
        Array4<RT> const& ffab = fine.array(mfi);
        Array4<RT const> const& cfab = cmf->const_array(mfi);

        AMREX_HOST_DEVICE_FOR_4D ( fbx, ncomp, i, j, k, n,
        {
            mlmg_lin_nd_interp_r2(i,j,k,n,ffab,cfab);
        });
    }
}

#if (AMREX_SPACEDIM > 1)
template <typename MF>
std::unique_ptr<MLAlgMG>
MLNodeLinOpT<MF>::makeAlgMG (int mglev) const
{
    if constexpr (std::is_same_v<MF,MultiFab>) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(mglev == 0 || mglev == this->m_num_mg_levels[0]-1,
                                         "MLNodeLinOp::makeAlgMG: top or bottom MG level only");
        const auto& owner_mask = (mglev == 0) ? *m_owner_mask_top : *m_owner_mask_bottom;
        return std::make_unique<MLAlgMG>(mglev, this->m_grids[0][mglev], this->m_dmap[0][mglev],
                                         this->m_geom[0][mglev], owner_mask,
                                         *m_dirichlet_mask[0][mglev], *this);
    } else {
        amrex::ignore_unused(mglev);
        amrex::Abort("MLNodeLinOp::makeAlgMG: double precision only");
        return {nullptr};
    }
}
#endif

#if defined(AMREX_USE_HYPRE) && (AMREX_SPACEDIM > 1)
template <typename MF>
std::unique_ptr<HypreNodeLap>
MLNodeLinOpT<MF>::makeHypreNodeLap (int bottom_verbose, const std::string& options_namespace) const
{
    if constexpr (std::is_same_v<MF,MultiFab>) {
        const BoxArray& ba = this->m_grids[0].back();
        const DistributionMapping& dm = this->m_dmap[0].back();
        const Geometry& geom = this->m_geom[0].back();
        const auto& factory = *(this->m_factory[0].back());
        const auto& owner_mask = *m_owner_mask_bottom;
        const auto& dirichlet_mask = *(m_dirichlet_mask[0].back());
        MPI_Comm comm = this->BottomCommunicator();

        return std::make_unique<amrex::HypreNodeLap>(ba, dm, geom, factory, owner_mask, dirichlet_mask,
                                                     comm, this, bottom_verbose, options_namespace);
    } else {
        amrex::ignore_unused(bottom_verbose, options_namespace);
        amrex::Abort("MLNodeLinOp::makeHypreNodeLap: double precision only");
        return {nullptr};
    }
}
#endif

template class MLNodeLinOpT<MultiFab>;

#ifdef AMREX_MLMG_HAS_FLOAT
template class MLNodeLinOpT<fMultiFab>;
#endif

}
