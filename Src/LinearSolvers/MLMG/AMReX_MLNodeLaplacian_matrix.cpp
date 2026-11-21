#include <AMReX_MLNodeLaplacian.H>
#include <AMReX_MLNodeLap_K.H>

#include <limits>

namespace amrex {

#if (AMREX_SPACEDIM > 1)

#if defined(AMREX_USE_HYPRE)
template <typename MF>
void
MLNodeLaplacianT<MF>::fillIJMatrix (MFIter const& mfi,
                                    Array4<HypreNodeLap::AtomicInt const> const& gid,
                                    Array4<int const> const& lid,
                                    HypreNodeLap::Int* ncols,
                                    HypreNodeLap::Int* cols,
                                    Real* mat) const
{
    if constexpr (std::is_same_v<MF,MultiFab>) {
        fillMatrix_doit(this->m_num_mg_levels[0]-1, mfi, gid, lid, ncols, cols, mat);
    } else {
        amrex::ignore_unused(mfi, gid, lid, ncols, cols, mat);
        amrex::Abort("MLNodeLaplacian::fillIJMatrix: double precision only");
    }
}
#endif

template <typename MF>
Long
MLNodeLaplacianT<MF>::fillAlgMatrix (int mglev, MFIter const& mfi,
                                     Array4<Long const> const& gid,
                                     Array4<int const> const& lid,
                                     Long* ncols, Long* cols, Real* mat) const
{
    if constexpr (std::is_same_v<MF,MultiFab>) {
        return fillMatrix_doit(mglev, mfi, gid, lid, ncols, cols, mat);
    } else {
        amrex::ignore_unused(mglev, mfi, gid, lid, ncols, cols, mat);
        amrex::Abort("MLNodeLaplacian::fillAlgMatrix: double precision only");
        return 0;
    }
}

template <typename MF>
template <typename AlgInt, typename AlgGid>
Long
MLNodeLaplacianT<MF>::fillMatrix_doit (int mglev, MFIter const& mfi,
                                       Array4<AlgGid const> const& gid,
                                       Array4<int const> const& lid,
                                       AlgInt* ncols, AlgInt* cols, Real* mat) const
{
#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion()) {
        return fillMatrix_gpu(mglev,mfi,gid,lid,ncols,cols,mat);
    } else
#endif
    {
        return fillMatrix_cpu(mglev,mfi,gid,lid,ncols,cols,mat);
    }
}

#ifdef AMREX_USE_GPU

template <typename MF>
template <typename AlgInt, typename AlgGid>
Long
MLNodeLaplacianT<MF>::fillMatrix_gpu (int mglev, MFIter const& mfi,
                                      Array4<AlgGid const> const& gid,
                                      Array4<int const> const& lid,
                                      AlgInt* ncols, AlgInt* cols, Real* mat) const
{
    const int amrlev = 0;

    const auto& sigma = m_sigma[amrlev][mglev];
    const auto& stencil = m_stencil[amrlev][mglev];
    const auto dxinvarr = this->m_geom[amrlev][mglev].InvCellSizeArray();
#if (AMREX_SPACEDIM == 2)
    bool is_rz = m_is_rz;
#endif

    const Box& ndbx = mfi.validbox();
    const auto ndlo = amrex::lbound(ndbx);
    const auto ndlen = amrex::length(ndbx);
    const Box& domain = this->m_geom[amrlev][mglev].growPeriodicDomain(1);

    AMREX_ALWAYS_ASSERT_WITH_MESSAGE
        (static_cast<Long>(ndbx.numPts())*AMREX_D_TERM(3,*3,*3) <
         static_cast<Long>(std::numeric_limits<int>::max()),
         "The Box is too big.  We could use Long here, but it would much slower.");
    const int nmax = ndbx.numPts() * AMREX_D_TERM(3,*3,*3);

    int nelems;

    if (this->m_coarsening_strategy == CoarseningStrategy::RAP)
    {
        const auto& sten = stencil->const_array(mfi);
        nelems = amrex::Scan::PrefixSum<int>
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
                 mlndlap_fillijmat_sten_gpu(ps, node.x, node.y, node.z, offset, gid, lid,
                                            ncols, cols, mat, sten);
             },
             amrex::Scan::Type::exclusive);
    }
    else if (sigma[0] == nullptr) // const sigma
    {
        Real const_sigma = m_const_sigma;
        nelems = amrex::Scan::PrefixSum<int>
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
                 mlndlap_fillijmat_cs_gpu(ps, node.x, node.y, node.z, offset,
                                          ndbx, gid, lid, ncols, cols, mat,
                                          const_sigma, dxinvarr, domain
#if (AMREX_SPACEDIM == 2)
                                          , is_rz
#endif
                     );
             },
             amrex::Scan::Type::exclusive);
    }
    else if ( (m_use_harmonic_average && mglev > 0) ||
              (m_use_mapped) )
    {
        AMREX_D_TERM(Array4<Real const> const& sxarr = sigma[0]->const_array(mfi);,
                     Array4<Real const> const& syarr = sigma[1]->const_array(mfi);,
                     Array4<Real const> const& szarr = sigma[2]->const_array(mfi));
        nelems = amrex::Scan::PrefixSum<int>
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
                 mlndlap_fillijmat_ha_gpu(ps, node.x, node.y, node.z, offset,
                                          ndbx, gid, lid, ncols, cols, mat,
                                          AMREX_D_DECL(sxarr, syarr, szarr),
                                          dxinvarr, domain
#if (AMREX_SPACEDIM == 2)
                                          , is_rz
#endif
                     );
             },
             amrex::Scan::Type::exclusive);
    }
    else
    {
        Array4<Real const> const& sarr = sigma[0]->const_array(mfi);
        nelems = amrex::Scan::PrefixSum<int>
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
                 mlndlap_fillijmat_aa_gpu(ps, node.x, node.y, node.z, offset,
                                          ndbx, gid, lid, ncols, cols, mat,
                                          sarr, dxinvarr, domain
#if (AMREX_SPACEDIM == 2)
                                          , is_rz
#endif
                     );
             },
             amrex::Scan::Type::exclusive);
    }

    return nelems;
}

#endif

template <typename MF>
template <typename AlgInt, typename AlgGid>
Long
MLNodeLaplacianT<MF>::fillMatrix_cpu (int mglev, MFIter const& mfi,
                                      Array4<AlgGid const> const& gid,
                                      Array4<int const> const& lid,
                                      AlgInt* ncols, AlgInt* cols, Real* mat) const
{
    const int amrlev = 0;

    const auto& sigma = m_sigma[amrlev][mglev];
    const auto& stencil = m_stencil[amrlev][mglev];
    const auto dxinvarr = this->m_geom[amrlev][mglev].InvCellSizeArray();
#if (AMREX_SPACEDIM == 2)
    bool is_rz = m_is_rz;
#endif

    const Box& ndbx = mfi.validbox();
    const Box& domain = this->m_geom[amrlev][mglev].growPeriodicDomain(1);

    if (this->m_coarsening_strategy == CoarseningStrategy::RAP)
    {
        const auto& sten = stencil->const_array(mfi);
        mlndlap_fillijmat_sten_cpu(ndbx, gid, lid, ncols, cols, mat, sten);
    }
    else if (sigma[0] == nullptr) // const sigma
    {
        Real const_sigma = m_const_sigma;
        mlndlap_fillijmat_cs_cpu(ndbx, gid, lid, ncols, cols, mat,
                                 const_sigma, dxinvarr, domain
#if (AMREX_SPACEDIM == 2)
                                 , is_rz
#endif
            );
    }
    else if ( (m_use_harmonic_average && mglev > 0) ||
              (m_use_mapped) )
    {
        AMREX_D_TERM(Array4<Real const> const& sxarr = sigma[0]->const_array(mfi);,
                     Array4<Real const> const& syarr = sigma[1]->const_array(mfi);,
                     Array4<Real const> const& szarr = sigma[2]->const_array(mfi));
        mlndlap_fillijmat_ha_cpu(ndbx, gid, lid, ncols, cols, mat,
                                 AMREX_D_DECL(sxarr,syarr,szarr), dxinvarr, domain
#if (AMREX_SPACEDIM == 2)
                                 , is_rz
#endif
            );
    }
    else
    {
        Array4<Real const> const& sarr = sigma[0]->const_array(mfi);
        mlndlap_fillijmat_aa_cpu(ndbx, gid, lid, ncols, cols, mat,
                                 sarr, dxinvarr, domain
#if (AMREX_SPACEDIM == 2)
                                 , is_rz
#endif
            );
    }

    Long nelems = 0;
    amrex::LoopOnCpu(ndbx, [&] (int i, int j, int k) noexcept
    {
        if (lid(i,j,k) >= 0) { nelems += ncols[lid(i,j,k)]; }
    });
    return nelems;
}

template <typename MF>
void
MLNodeLaplacianT<MF>::fillRHS (int mglev, MFIter const& mfi, Array4<int const> const& lid,
                               Real* rhs, Array4<Real const> const& bfab) const
{
    const int amrlev = 0;
    const Box& nddom = amrex::surroundingNodes(this->Geom(amrlev,mglev).Domain());
    const Box& bx = mfi.validbox();
    const auto lobc = this->LoBC();
    const auto hibc = this->HiBC();
    GpuArray<int,AMREX_SPACEDIM> neumann_lo{AMREX_D_DECL(std::numeric_limits<int>::lowest(),
                                                         std::numeric_limits<int>::lowest(),
                                                         std::numeric_limits<int>::lowest())};
    GpuArray<int,AMREX_SPACEDIM> neumann_hi{AMREX_D_DECL(std::numeric_limits<int>::lowest(),
                                                         std::numeric_limits<int>::lowest(),
                                                         std::numeric_limits<int>::lowest())};
    if (this->m_coarsening_strategy == CoarseningStrategy::Sigma) {
        for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
            if (lobc[idim] == LinOpBCType::Neumann || lobc[idim] == LinOpBCType::inflow) {
                if (bx.smallEnd(idim) == nddom.smallEnd(idim)) {
                    neumann_lo[idim] = bx.smallEnd(idim);
                }
            }
            if (hibc[idim] == LinOpBCType::Neumann || hibc[idim] == LinOpBCType::inflow) {
                if (bx.bigEnd(idim) == nddom.bigEnd(idim)) {
                    neumann_hi[idim] = bx.bigEnd(idim);
                }
            }
        }
    }

    AMREX_HOST_DEVICE_PARALLEL_FOR_3D(bx, i, j, k,
    {
        if (lid(i,j,k) >= 0) {
            Real fac = Real(1.0);
            AMREX_D_TERM(if ((neumann_lo[0] == i) || neumann_hi[0] == i) { fac *= Real(0.5); },
                         if ((neumann_lo[1] == j) || neumann_hi[1] == j) { fac *= Real(0.5); },
                         if ((neumann_lo[2] == k) || neumann_hi[2] == k) { fac *= Real(0.5); })
            rhs[lid(i,j,k)] = fac * bfab(i,j,k);
        }
    });
}

template Long MLNodeLaplacianT<MultiFab>::fillAlgMatrix (int, MFIter const&,
                                                         Array4<Long const> const&,
                                                         Array4<int const> const&,
                                                         Long*, Long*, Real*) const;
template void MLNodeLaplacianT<MultiFab>::fillRHS (int, MFIter const&, Array4<int const> const&,
                                                   Real*, Array4<Real const> const&) const;
#ifdef AMREX_MLMG_HAS_FLOAT
template Long MLNodeLaplacianT<fMultiFab>::fillAlgMatrix (int, MFIter const&,
                                                          Array4<Long const> const&,
                                                          Array4<int const> const&,
                                                          Long*, Long*, Real*) const;
template void MLNodeLaplacianT<fMultiFab>::fillRHS (int, MFIter const&, Array4<int const> const&,
                                                    Real*, Array4<Real const> const&) const;
#endif

#if defined(AMREX_USE_HYPRE)
template void MLNodeLaplacianT<MultiFab>::fillIJMatrix (MFIter const&,
                                                        Array4<HypreNodeLap::AtomicInt const> const&,
                                                        Array4<int const> const&,
                                                        HypreNodeLap::Int*, HypreNodeLap::Int*,
                                                        Real*) const;
#ifdef AMREX_MLMG_HAS_FLOAT
template void MLNodeLaplacianT<fMultiFab>::fillIJMatrix (MFIter const&,
                                                         Array4<HypreNodeLap::AtomicInt const> const&,
                                                         Array4<int const> const&,
                                                         HypreNodeLap::Int*, HypreNodeLap::Int*,
                                                         Real*) const;
#endif
#endif

#endif

}

namespace amrex::detail { void mlndlap_anchor_matrix () {} } // see mlndlap_link_parts
