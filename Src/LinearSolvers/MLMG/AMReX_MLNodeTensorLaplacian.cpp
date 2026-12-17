#include <AMReX_MLNodeTensorLaplacian.H>
#include <AMReX_MLNodeLinOp_K.H>
#include <AMReX_MLNodeTensorLap_K.H>
#include <AMReX_MultiFabUtil.H>

namespace amrex {

MLNodeTensorLaplacian::MLNodeTensorLaplacian (const Vector<Geometry>& a_geom,
                                              const Vector<BoxArray>& a_grids,
                                              const Vector<DistributionMapping>& a_dmap,
                                              const LPInfo& a_info)
{
    define(a_geom, a_grids, a_dmap, a_info);
}

void
MLNodeTensorLaplacian::setSigma (Array<Real,nelems> const& a_sigma) noexcept
{
    for (int i = 0; i < nelems; ++i) { m_sigma[i] = a_sigma[i]; }
    m_needs_update = true;
}

void
MLNodeTensorLaplacian::setBeta (Array<Real,AMREX_SPACEDIM> const& a_beta) noexcept // NOLINT(readability-convert-member-functions-to-static)
{
#if (AMREX_SPACEDIM == 1)
    m_sigma[0] = Real(1.) - a_beta[0]*a_beta[0];
#elif (AMREX_SPACEDIM == 2)
    m_sigma[0] = Real(1.) - a_beta[0]*a_beta[0];
    m_sigma[1] =          - a_beta[0]*a_beta[1];
    m_sigma[2] = Real(1.) - a_beta[1]*a_beta[1];
#elif (AMREX_SPACEDIM == 3)
    m_sigma[0] = Real(1.) - a_beta[0]*a_beta[0];
    m_sigma[1] =          - a_beta[0]*a_beta[1];
    m_sigma[2] =          - a_beta[0]*a_beta[2];
    m_sigma[3] = Real(1.) - a_beta[1]*a_beta[1];
    m_sigma[4] =          - a_beta[1]*a_beta[2];
    m_sigma[5] = Real(1.) - a_beta[2]*a_beta[2];
#endif
    m_needs_update = true;
}

GpuArray<Real,MLNodeTensorLaplacian::nelems>
MLNodeTensorLaplacian::scaledSigma (int amrlev, int mglev) const noexcept
{
    auto s = m_sigma;
    auto const& dxinv = m_geom[amrlev][mglev].InvCellSizeArray();
#if (AMREX_SPACEDIM == 1)
    s[0] *= dxinv[0]*dxinv[0];
#elif (AMREX_SPACEDIM == 2)
    s[0] *= dxinv[0]*dxinv[0];
    s[1] *= dxinv[0]*dxinv[1];
    s[2] *= dxinv[1]*dxinv[1];
#elif (AMREX_SPACEDIM == 3)
    s[0] *= dxinv[0]*dxinv[0];
    s[1] *= dxinv[0]*dxinv[1];
    s[2] *= dxinv[0]*dxinv[2];
    s[3] *= dxinv[1]*dxinv[1];
    s[4] *= dxinv[1]*dxinv[2];
    s[5] *= dxinv[2]*dxinv[2];
#endif
    return s;
}

void
MLNodeTensorLaplacian::define (const Vector<Geometry>& a_geom,
                               const Vector<BoxArray>& a_grids,
                               const Vector<DistributionMapping>& a_dmap,
                               const LPInfo& a_info)
{
    BL_PROFILE("MLNodeTensorLaplacian::define()");

    // This makes sure grids are cell-centered;
    Vector<BoxArray> cc_grids = a_grids;
    for (auto& ba : cc_grids) {
        ba.enclosedCells();
    }

    m_coarsening_strategy = CoarseningStrategy::Sigma; // This will fill nodes outside Neumann BC
    MLNodeLinOp::define(a_geom, cc_grids, a_dmap, a_info);
}

void
MLNodeTensorLaplacian::restriction (int amrlev, int cmglev, MultiFab& crse, MultiFab& fine) const
{
    BL_PROFILE("MLNodeTensorLaplacian::restriction()");

    applyBC(amrlev, cmglev-1, fine, BCMode::Homogeneous, StateMode::Solution);

    IntVect const ratio = (amrlev > 0) ? IntVect(2) : mg_coarsen_ratio_vec[cmglev-1];
#if (AMREX_SPACEDIM == 1)
    int semicoarsening_dir = 0;
#else
    // Direction NOT coarsened by this MG step. Derived from the level's
    // ratio, because info.semicoarsening_direction is -1 when the direction
    // is chosen automatically.
    int semicoarsening_dir = 2;
    if (ratio[1] == 1) {
        semicoarsening_dir = 1;
    } else if (ratio[0] == 1) {
        semicoarsening_dir = 0;
    }
#endif

    bool need_parallel_copy = !amrex::isMFIterSafe(crse, fine);
    MultiFab cfine;
    if (need_parallel_copy) {
        const BoxArray& ba = amrex::coarsen(fine.boxArray(), ratio);
        cfine.define(ba, fine.DistributionMap(), 1, 0, MFInfo().SetArena(The_Async_Arena()));
    }

    MultiFab* pcrse = (need_parallel_copy) ? &cfine : &crse;
    const iMultiFab& dmsk = *m_dirichlet_mask[amrlev][cmglev-1];

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && pcrse->isFusingCandidate()) {
        auto const& cma = pcrse->arrays();
        auto const& fma = fine.const_arrays();
        auto const& mma = dmsk.const_arrays();
        if (ratio == 2) {
            ParallelFor(*pcrse, [=] AMREX_GPU_DEVICE (int bno, int i, int j, int k) noexcept
            {
                mlndlap_restriction(i,j,k,cma[bno],fma[bno],mma[bno]);
            });
        } else {
            ParallelFor(*pcrse, [=] AMREX_GPU_DEVICE (int bno, int i, int j, int k) noexcept
            {
                mlndlap_semi_restriction(i,j,k,cma[bno],fma[bno],mma[bno],semicoarsening_dir);
            });
        }
        if (!Gpu::inNoSyncRegion()) {
            Gpu::streamSynchronize();
        }
        if (need_parallel_copy) {
            crse.ParallelCopy(cfine);
        }
        return;
    }
#endif

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(*pcrse, TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        Array4<Real> cfab = pcrse->array(mfi);
        Array4<Real const> const& ffab = fine.const_array(mfi);
        Array4<int const> const& mfab = dmsk.const_array(mfi);
        if (ratio == 2) {
            AMREX_HOST_DEVICE_PARALLEL_FOR_3D(bx, i, j, k,
            {
                mlndlap_restriction(i,j,k,cfab,ffab,mfab);
            });
        } else {
            AMREX_HOST_DEVICE_PARALLEL_FOR_3D(bx, i, j, k,
            {
                mlndlap_semi_restriction(i,j,k,cfab,ffab,mfab, semicoarsening_dir);
            });
        }
    }

    if (need_parallel_copy) {
        crse.ParallelCopy(cfine);
    }
}

void
MLNodeTensorLaplacian::interpolation (int amrlev, int fmglev, MultiFab& fine,
                                      const MultiFab& crse) const
{
    BL_PROFILE("MLNodeTensorLaplacian::interpolation()");

    IntVect const ratio = (amrlev > 0) ? IntVect(2) : mg_coarsen_ratio_vec[fmglev];
#if (AMREX_SPACEDIM == 1)
    int semicoarsening_dir = 0;
#else
    // Direction NOT coarsened by this MG step. Derived from the level's
    // ratio, because info.semicoarsening_direction is -1 when the direction
    // is chosen automatically.
    int semicoarsening_dir = 2;
    if (ratio[1] == 1) {
        semicoarsening_dir = 1;
    } else if (ratio[0] == 1) {
        semicoarsening_dir = 0;
    }
#endif

    bool need_parallel_copy = !amrex::isMFIterSafe(crse, fine);
    MultiFab cfine;
    const MultiFab* cmf = &crse;
    if (need_parallel_copy) {
        const BoxArray& ba = amrex::coarsen(fine.boxArray(), ratio);
        cfine.define(ba, fine.DistributionMap(), 1, 0, MFInfo().SetArena(The_Async_Arena()));
        cfine.ParallelCopy(crse);
        cmf = &cfine;
    }

    const iMultiFab& dmsk = *m_dirichlet_mask[amrlev][fmglev];

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && fine.isFusingCandidate()) {
        auto const& fma = fine.arrays();
        auto const& cma = cmf->const_arrays();
        auto const& mma = dmsk.const_arrays();
        if (ratio == 2) {
            ParallelFor(fine, [=] AMREX_GPU_DEVICE (int bno, int i, int j, int k) noexcept
            {
                mlndtslap_interpadd(i,j,k,fma[bno],cma[bno],mma[bno]);
            });
        } else {
            ParallelFor(fine, [=] AMREX_GPU_DEVICE (int bno, int i, int j, int k) noexcept
            {
                mlndtslap_semi_interpadd(i,j,k,fma[bno],cma[bno],mma[bno],semicoarsening_dir);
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
        Box const& bx = mfi.tilebox();
        Array4<Real> const& ffab = fine.array(mfi);
        Array4<Real const> const& cfab = cmf->const_array(mfi);
        Array4<int const> const& mfab = dmsk.const_array(mfi);
        if (ratio == 2) {
            AMREX_HOST_DEVICE_PARALLEL_FOR_3D(bx, i, j, k,
            {
                mlndtslap_interpadd(i,j,k,ffab,cfab,mfab);
            });
        } else {
            AMREX_HOST_DEVICE_PARALLEL_FOR_3D(bx, i, j, k,
            {
                mlndtslap_semi_interpadd(i,j,k,ffab,cfab,mfab,semicoarsening_dir);
            });
        }
    }
}

void
MLNodeTensorLaplacian::averageDownSolutionRHS (int camrlev, MultiFab& crse_sol, MultiFab& /*crse_rhs*/,
                                               const MultiFab& fine_sol, const MultiFab& /*fine_rhs*/)
{
    const auto& amrrr = AMRRefRatio(camrlev);
    amrex::average_down(fine_sol, crse_sol, 0, 1, amrrr);

    if (isSingular(0))
    {
        amrex::Abort("MLNodeTensorLaplacian::averageDownSolutionRHS: TODO");
    }
}

void
MLNodeTensorLaplacian::reflux (int /*crse_amrlev*/,
                               MultiFab& /*res*/, const MultiFab& /*crse_sol*/, const MultiFab& /*crse_rhs*/,
                               MultiFab& /*fine_res*/, MultiFab& /*fine_sol*/, const MultiFab& /*fine_rhs*/) const
{
    amrex::Abort("MLNodeTensorLaplacian::reflux: TODO");
}

void
MLNodeTensorLaplacian::prepareForSolve ()
{
    BL_PROFILE("MLNodeTensorLaplacian::prepareForSolve()");

    MLNodeLinOp::prepareForSolve();

    buildMasks();
    m_needs_update = false;
}

void
MLNodeTensorLaplacian::Fapply (int amrlev, int mglev, MultiFab& out, const MultiFab& in) const
{
    BL_PROFILE("MLNodeTensorLaplacian::Fapply()");

    auto const& s = scaledSigma(amrlev, mglev);

    auto const& in_a = in.const_arrays();
    auto const& out_a = out.arrays();
    auto const& dmsk_a = m_dirichlet_mask[amrlev][mglev]->const_arrays();

    amrex::ParallelFor(out,
    [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
    {
        mlndtslap_adotx(i,j,k, out_a[box_no], in_a[box_no], dmsk_a[box_no], s);
    });
    if (!Gpu::inNoSyncRegion()) {
        Gpu::streamSynchronize();
    }
}

void
MLNodeTensorLaplacian::smooth (int amrlev, int mglev, MultiFab& sol, const MultiFab& rhs,
                               bool skip_fillboundary, int niter) const
{
    BL_PROFILE("MLNodeTensorLaplacian::smooth()");
    for (int i = 0; i < niter; ++i) {
        for (int sweep = 0; sweep < 2; ++sweep) {
            if (!skip_fillboundary) {
                applyBC(amrlev, mglev, sol, BCMode::Homogeneous, StateMode::Correction);
            }
            Fsmooth(amrlev, mglev, sol, rhs);
            skip_fillboundary = false;
        }
        nodalSync(amrlev, mglev, sol);
    }
}

void
MLNodeTensorLaplacian::Fsmooth (int amrlev, int mglev, MultiFab& sol, const MultiFab& rhs) const
{
    BL_PROFILE("MLNodeTensorLaplacian::Fsmooth()");

    auto const& s = scaledSigma(amrlev, mglev);

    auto const& dmsk = *m_dirichlet_mask[amrlev][mglev];

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion()) {
        auto const& sol_a = sol.arrays();
        auto const& rhs_a = rhs.const_arrays();
        auto const& dmsk_a = dmsk.const_arrays();
        // Nodes with the same index parities are not coupled by the stencil.
        for (int color = 0; color < AMREX_D_TERM(2,*2,*2); ++color) {
            ParallelForStrided(sol, IntVect(2), multicolor_offset(color),
            [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
            {
                mlndtslap_gauss_seidel(i, j, k, sol_a[box_no], rhs_a[box_no], dmsk_a[box_no], s);
            });
        }
        if (!Gpu::inNoSyncRegion()) {
            Gpu::streamSynchronize();
        }
    } else
#endif
    {
        // Same colors as on the GPU. Tiles are safe because same-color nodes
        // are not coupled, so threads scale within a box. Written out because
        // ParallelForStrided can launch on the device outside a launch region.
        for (int color = 0; color < AMREX_D_TERM(2,*2,*2); ++color) {
            IntVect const offset = multicolor_offset(color);
#ifdef AMREX_USE_OMP
#pragma omp parallel
#endif
            for (MFIter mfi(sol,true); mfi.isValid(); ++mfi) {
                Box const& bx = mfi.tilebox();
                auto const& sol_a = sol.array(mfi);
                auto const& rhs_a = rhs.const_array(mfi);
                auto const& dmsk_a = dmsk.const_array(mfi);
                // First node of this color in the tile.
                auto lo = amrex::lbound(bx);
                const auto hi = amrex::ubound(bx);
                AMREX_D_TERM(lo.x += (offset[0] - lo.x) & 1;,
                             lo.y += (offset[1] - lo.y) & 1;,
                             lo.z += (offset[2] - lo.z) & 1;)
                for (int k = lo.z; k <= hi.z; k += 2) {
                for (int j = lo.y; j <= hi.y; j += 2) {
                for (int i = lo.x; i <= hi.x; i += 2) {
                    mlndtslap_gauss_seidel(i, j, k, sol_a, rhs_a, dmsk_a, s);
                }}}
            }
        }
    }
}

void
MLNodeTensorLaplacian::normalize (int amrlev, int mglev, MultiFab& mf) const
{
    amrex::ignore_unused(amrlev,mglev,mf);
}

void
MLNodeTensorLaplacian::fixUpResidualMask (int /*amrlev*/, iMultiFab& /*resmsk*/)
{
    amrex::Abort("MLNodeTensorLaplacian::fixUpResidualMask: TODO");
}

#if (AMREX_SPACEDIM > 1)

#if defined(AMREX_USE_HYPRE)
void
MLNodeTensorLaplacian::fillIJMatrix (MFIter const& mfi,
                                     Array4<HypreNodeLap::AtomicInt const> const& gid,
                                     Array4<int const> const& lid,
                                     HypreNodeLap::Int* ncols,
                                     HypreNodeLap::Int* cols,
                                     Real* mat) const
{
    fillMatrix_doit(NMGLevels(0)-1, mfi, gid, lid, ncols, cols, mat);
}
#endif

void
MLNodeTensorLaplacian::fillAlgMatrix (int mglev, MFIter const& mfi,
                                      Array4<Long const> const& gid,
                                      Array4<int const> const& lid,
                                      Long* ncols, Long* cols, Real* mat) const
{
    fillMatrix_doit(mglev, mfi, gid, lid, ncols, cols, mat);
}

template <typename AlgInt, typename AlgGid>
void
MLNodeTensorLaplacian::fillMatrix_doit (int mglev, MFIter const& mfi,
                                        Array4<AlgGid const> const& gid,
                                        Array4<int const> const& lid,
                                        AlgInt* ncols, AlgInt* cols, Real* mat) const
{
    const int amrlev = 0;
    auto const& s = scaledSigma(amrlev, mglev);

    const Box& ndbx = mfi.validbox();

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion()) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE
            (static_cast<Long>(ndbx.numPts())*AMREX_D_TERM(3,*3,*3) <
             static_cast<Long>(std::numeric_limits<int>::max()),
             "The Box is too big.  We could use Long here, but it would much slower.");
        const int nmax = ndbx.numPts() * AMREX_D_TERM(3,*3,*3);
        const auto ndlo = amrex::lbound(ndbx);
        const auto ndlen = amrex::length(ndbx);
        amrex::Scan::PrefixSum<int>
            (nmax,
             [=] AMREX_GPU_DEVICE (int offset) noexcept
             {
                 Dim3 node = nodelap_detail::GetNode()(ndlo, ndlen, offset);
                 Dim3 node2 = nodelap_detail::GetNode2()(offset, node);
                 return (lid(node.x,node.y,node.z) >= 0 &&
                         gid(node2.x,node2.y,node2.z)
                         < std::numeric_limits<AlgGid>::max());
             },
             [=] AMREX_GPU_DEVICE (int offset, int ps) noexcept
             {
                 Dim3 node = nodelap_detail::GetNode()(ndlo, ndlen, offset);
                 mlndtslap_fill_ijmatrix_gpu(ps, node.x, node.y, node.z, offset,
                                             ndbx, gid, lid, ncols, cols, mat, s);
             },
             amrex::Scan::Type::exclusive);
    } else
#endif
    {
        mlndtslap_fill_ijmatrix_cpu(ndbx, gid, lid, ncols, cols, mat, s);
    }
}

void
MLNodeTensorLaplacian::fillRHS (int /*mglev*/, MFIter const& mfi, Array4<int const> const& lid,
                                Real* rhs, Array4<Real const> const& bfab) const
{
    const Box& bx = mfi.validbox();
    AMREX_HOST_DEVICE_PARALLEL_FOR_3D(bx, i, j, k,
    {
        if (lid(i,j,k) >= 0) {
            rhs[lid(i,j,k)] = bfab(i,j,k);
        }
    });
}
#endif

}
