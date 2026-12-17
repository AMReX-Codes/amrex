#include <AMReX_MLEBTensorOp.H>
#include <AMReX_MLTensor_K.H>
#include <AMReX_MLEBTensor_K.H>

namespace amrex {

void
MLEBTensorOp::applyBCTensor (int amrlev, int mglev, MultiFab& vel,
                             BCMode bc_mode, StateMode, const MLMGBndry* bndry) const
{
    const int inhomog = bc_mode == BCMode::Inhomogeneous;
    const int imaxorder = maxorder;
    const auto& bcondloc = *m_bcondloc[amrlev][mglev];
    const auto& maskvals = m_maskvals[amrlev][mglev];

    Array4<Real const> foo;

    const auto dxinv = m_geom[amrlev][mglev].InvCellSizeArray();
    const Box& domain = m_geom[amrlev][mglev].growPeriodicDomain(1);
    const auto dlo = amrex::lbound(domain);
    const auto dhi = amrex::ubound(domain);

    const auto *factory = dynamic_cast<EBFArrayBoxFactory const*>(m_factory[amrlev][mglev].get());
    const FabArray<EBCellFlagFab>* flags = (factory) ? &(factory->getMultiEBCellFlagFab()) : nullptr;

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion()) {
        // One launch for the edges (3D only) and one for the corners of all
        // boxes that are not covered
        Vector<int> hboxes;
        hboxes.reserve(vel.local_size());
        for (MFIter mfi(vel, MFItInfo().DisableDeviceSync()); mfi.isValid(); ++mfi) {
            if (!flags || (*flags)[mfi].getType(mfi.validbox()) != FabType::covered) {
                hboxes.push_back(mfi.LocalIndex());
            }
        }
        const int nboxes = static_cast<int>(hboxes.size());
        if (nboxes == 0) { return; }
        Gpu::AsyncArray<int> dboxes(hboxes.data(), nboxes);
        auto const* boxes = dboxes.data();
        auto const* bctl = bcondloc.getBCTLDevicePtr();
        const IntVect ng = vel.nGrowVect();
        auto const& velma = vel.arrays();
        Array<MultiArray4<int const>,2*AMREX_SPACEDIM> mma;
        Array<MultiArray4<Real const>,2*AMREX_SPACEDIM> bvma;
        for (OrientationIter face; face; ++face) {
            mma[face()] = maskvals[face()].const_arrays();
            if (bndry != nullptr) { bvma[face()] = (*bndry)[face()].const_arrays(); }
        }
        const bool has_bndry = (bndry != nullptr);
#if (AMREX_SPACEDIM == 2)
        ParallelFor(4*nboxes, [=] AMREX_GPU_DEVICE (int i) noexcept
        {
            const int ib = i/4;
            const int ibox = boxes[ib];
            Array2D<BoundCond,0,2*AMREX_SPACEDIM,0,AMREX_SPACEDIM> bct;
            Array2D<Real,0,2*AMREX_SPACEDIM,0,AMREX_SPACEDIM> bcl;
            Array<Array4<Real const>,2*AMREX_SPACEDIM> bv;
            for (int ori = 0; ori < 2*AMREX_SPACEDIM; ++ori) {
                for (int icomp = 0; icomp < AMREX_SPACEDIM; ++icomp) {
                    bct(ori,icomp) = bctl[ibox*AMREX_SPACEDIM+icomp][ori].type;
                    bcl(ori,icomp) = bctl[ibox*AMREX_SPACEDIM+icomp][ori].location;
                }
                if (has_bndry) { bv[ori] = bvma[ori][ibox]; }
            }
            // ori: xlo 0, ylo 1, xhi 2, yhi 3
            mltensor_fill_corners(i-4*ib, amrex::grow(Box(velma[ibox]),-ng), velma[ibox],
                                  mma[0][ibox], mma[1][ibox], mma[2][ibox], mma[3][ibox],
                                  bv[0], bv[1], bv[2], bv[3],
                                  bct, bcl, inhomog, imaxorder,
                                  dxinv, dlo, dhi);
        });
#else
        // ori: xlo 0, ylo 1, zlo 2, xhi 3, yhi 4, zhi 5
        amrex::launch<64>(12*nboxes, Gpu::gpuStream(),
#ifdef AMREX_USE_SYCL
        [=] AMREX_GPU_DEVICE (sycl::nd_item<1> const& item)
        {
            int ib = item.get_group_linear_id() / 12;
            int bid = item.get_group_linear_id() - 12*ib;
            int tid = item.get_local_linear_id();
            int bdim = item.get_local_range(0);
#else
        [=] AMREX_GPU_DEVICE ()
        {
            int ib = blockIdx.x / 12;
            int bid = blockIdx.x - 12*ib;
            int tid = threadIdx.x;
            int bdim = blockDim.x;
#endif
            const int ibox = boxes[ib];
            Array2D<BoundCond,0,2*AMREX_SPACEDIM,0,AMREX_SPACEDIM> bct;
            Array2D<Real,0,2*AMREX_SPACEDIM,0,AMREX_SPACEDIM> bcl;
            Array<Array4<Real const>,2*AMREX_SPACEDIM> bv;
            for (int ori = 0; ori < 2*AMREX_SPACEDIM; ++ori) {
                for (int icomp = 0; icomp < AMREX_SPACEDIM; ++icomp) {
                    bct(ori,icomp) = bctl[ibox*AMREX_SPACEDIM+icomp][ori].type;
                    bcl(ori,icomp) = bctl[ibox*AMREX_SPACEDIM+icomp][ori].location;
                }
                if (has_bndry) { bv[ori] = bvma[ori][ibox]; }
            }
            mltensor_fill_edges(bid, tid, bdim, amrex::grow(Box(velma[ibox]),-ng), velma[ibox],
                                mma[0][ibox], mma[1][ibox], mma[2][ibox],
                                mma[3][ibox], mma[4][ibox], mma[5][ibox],
                                bv[0], bv[1], bv[2], bv[3], bv[4], bv[5],
                                bct, bcl, inhomog, imaxorder,
                                dxinv, dlo, dhi);
        });
        // The corners are filled from the edges.
        ParallelFor(8*nboxes, [=] AMREX_GPU_DEVICE (int i) noexcept
        {
            const int ib = i/8;
            const int ibox = boxes[ib];
            Array2D<BoundCond,0,2*AMREX_SPACEDIM,0,AMREX_SPACEDIM> bct;
            Array2D<Real,0,2*AMREX_SPACEDIM,0,AMREX_SPACEDIM> bcl;
            Array<Array4<Real const>,2*AMREX_SPACEDIM> bv;
            for (int ori = 0; ori < 2*AMREX_SPACEDIM; ++ori) {
                for (int icomp = 0; icomp < AMREX_SPACEDIM; ++icomp) {
                    bct(ori,icomp) = bctl[ibox*AMREX_SPACEDIM+icomp][ori].type;
                    bcl(ori,icomp) = bctl[ibox*AMREX_SPACEDIM+icomp][ori].location;
                }
                if (has_bndry) { bv[ori] = bvma[ori][ibox]; }
            }
            mltensor_fill_corners(i-8*ib, amrex::grow(Box(velma[ibox]),-ng), velma[ibox],
                                  mma[0][ibox], mma[1][ibox], mma[2][ibox],
                                  mma[3][ibox], mma[4][ibox], mma[5][ibox],
                                  bv[0], bv[1], bv[2], bv[3], bv[4], bv[5],
                                  bct, bcl, inhomog, imaxorder,
                                  dxinv, dlo, dhi);
        });
#endif
        if (!Gpu::inNoSyncRegion()) {
            Gpu::streamSynchronize();
        }
        return;
    }
#endif

    MFItInfo mfi_info;
    if (Gpu::notInLaunchRegion()) { mfi_info.SetDynamic(true); }
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(vel, mfi_info); mfi.isValid(); ++mfi)
    {
        const Box& vbx = mfi.validbox();

        auto fabtyp = (flags) ? (*flags)[mfi].getType(vbx) : FabType::regular;
        if (fabtyp != FabType::covered)
        {
            const auto& velfab = vel.array(mfi);

            const auto & bdlv = bcondloc.bndryLocs(mfi);
            const auto & bdcv = bcondloc.bndryConds(mfi);

            Array2D<BoundCond,0,2*AMREX_SPACEDIM,0,AMREX_SPACEDIM> bct;
            Array2D<Real,0,2*AMREX_SPACEDIM,0,AMREX_SPACEDIM> bcl;
            for (int icomp = 0; icomp < AMREX_SPACEDIM; ++icomp) {
                for (OrientationIter face; face; ++face) {
                    Orientation ori = face();
                    bct(ori,icomp) = bdcv[icomp][ori];
                    bcl(ori,icomp) = bdlv[icomp][ori];
                }
            }

            const auto& mxlo = maskvals[Orientation(0,Orientation::low )].array(mfi);
            const auto& mylo = maskvals[Orientation(1,Orientation::low )].array(mfi);
            const auto& mxhi = maskvals[Orientation(0,Orientation::high)].array(mfi);
            const auto& myhi = maskvals[Orientation(1,Orientation::high)].array(mfi);

            const auto& bvxlo = (bndry != nullptr) ?
                (*bndry)[Orientation(0,Orientation::low )].array(mfi) : foo;
            const auto& bvylo = (bndry != nullptr) ?
                (*bndry)[Orientation(1,Orientation::low )].array(mfi) : foo;
            const auto& bvxhi = (bndry != nullptr) ?
                (*bndry)[Orientation(0,Orientation::high)].array(mfi) : foo;
            const auto& bvyhi = (bndry != nullptr) ?
                (*bndry)[Orientation(1,Orientation::high)].array(mfi) : foo;

#if (AMREX_SPACEDIM == 2)

            AMREX_HOST_DEVICE_FOR_1D ( 4, icorner,
            {
                mltensor_fill_corners(icorner, vbx, velfab,
                                      mxlo, mylo, mxhi, myhi,
                                      bvxlo, bvylo, bvxhi, bvyhi,
                                      bct, bcl, inhomog, imaxorder,
                                      dxinv, dlo, dhi);
            });
#else
            const auto& mzlo = maskvals[Orientation(2,Orientation::low )].array(mfi);
            const auto& mzhi = maskvals[Orientation(2,Orientation::high)].array(mfi);

            const auto& bvzlo = (bndry != nullptr) ?
                (*bndry)[Orientation(2,Orientation::low )].array(mfi) : foo;
            const auto& bvzhi = (bndry != nullptr) ?
                (*bndry)[Orientation(2,Orientation::high)].array(mfi) : foo;

            mltensor_fill_edges(vbx, velfab,
                                mxlo, mylo, mzlo, mxhi, myhi, mzhi,
                                bvxlo, bvylo, bvzlo, bvxhi, bvyhi, bvzhi,
                                bct, bcl, inhomog, imaxorder,
                                dxinv, dlo, dhi);

            AMREX_HOST_DEVICE_FOR_1D ( 8, icorner,
            {
                mltensor_fill_corners(icorner, vbx, velfab,
                                      mxlo, mylo, mzlo, mxhi, myhi, mzhi,
                                      bvxlo, bvylo, bvzlo, bvxhi, bvyhi, bvzhi,
                                      bct, bcl, inhomog, imaxorder,
                                      dxinv, dlo, dhi);
            });

#endif
        }
    }
}

}
