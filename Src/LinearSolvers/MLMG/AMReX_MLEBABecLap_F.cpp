
#include <AMReX_MLEBABecLap.H>
#include <AMReX_MLABecLaplacian.H>
#include <AMReX_EBFArrayBox.H>

#include <AMReX_MLABecLap_K.H>
#include <AMReX_MLEBABecLap_K.H>

namespace amrex {

void
MLEBABecLap::Fapply (int amrlev, int mglev, MultiFab& out, const MultiFab& in) const
{
    BL_PROFILE("MLEBABecLap::Fapply()");

    const MultiFab& acoef = m_a_coeffs[amrlev][mglev];
    AMREX_D_TERM(const MultiFab& bxcoef = m_b_coeffs[amrlev][mglev][0];,
                 const MultiFab& bycoef = m_b_coeffs[amrlev][mglev][1];,
                 const MultiFab& bzcoef = m_b_coeffs[amrlev][mglev][2];);
    const iMultiFab& ccmask = m_cc_mask[amrlev][mglev];

    const auto dxinvarr = m_geom[amrlev][mglev].InvCellSizeArray();

    const auto *factory = dynamic_cast<EBFArrayBoxFactory const*>(m_factory[amrlev][mglev].get());
    const FabArray<EBCellFlagFab>* flags = (factory) ? &(factory->getMultiEBCellFlagFab()) : nullptr;

    const bool is_eb_dirichlet =  isEBDirichlet();
    const bool is_eb_inhomog = m_is_eb_inhomog && (!this->m_precond_mode);

    const int ncomp = getNComp();
    const bool has_overset = (m_overset_mask[amrlev][mglev] != nullptr);

    Array4<Real const> foo;

    const Real ascalar = m_a_scalar;
    const Real bscalar = m_b_scalar;

    const Box& domain_box = m_geom[amrlev][mglev].Domain();

    AMREX_D_TERM(
        const int domlo_x = domain_box.smallEnd(0);
        const int domhi_x = domain_box.bigEnd(0);,
        const int domlo_y = domain_box.smallEnd(1);
        const int domhi_y = domain_box.bigEnd(1);,
        const int domlo_z = domain_box.smallEnd(2);
        const int domhi_z = domain_box.bigEnd(2););

    AMREX_D_TERM(
        const bool extdir_x = !(m_geom[amrlev][mglev].isPeriodic(0));,
        const bool extdir_y = !(m_geom[amrlev][mglev].isPeriodic(1));,
        const bool extdir_z = !(m_geom[amrlev][mglev].isPeriodic(2)););

    const bool treat_phi_as_on_centroid = (m_phi_loc == Location::CellCentroid) && (mglev == 0);

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && out.isFusingCandidate() && factory && !has_overset)
    {
        MultiArray4<Real const> fooma;
        auto const& xma = in.const_arrays();
        auto const& yma = out.arrays();
        auto const& ama = acoef.const_arrays();
        AMREX_D_TERM(auto const& bxma = bxcoef.const_arrays();,
                     auto const& byma = bycoef.const_arrays();,
                     auto const& bzma = bzcoef.const_arrays(););
        auto const& ccmma = ccmask.const_arrays();
        auto const ebdata_ma = factory->getEBDataArrays();
        auto const& bebma = (is_eb_dirichlet)
            ? m_eb_b_coeffs[amrlev][mglev]->const_arrays() : fooma;
        auto const& phiebma = (is_eb_dirichlet && is_eb_inhomog)
            ? m_eb_phi[amrlev]->const_arrays() : fooma;

        const bool beta_on_centroid = (m_beta_loc == Location::FaceCentroid);
        const bool  phi_on_centroid = (m_phi_loc  == Location::CellCentroid);

        if (treat_phi_as_on_centroid) {
#ifdef AMREX_USE_HIP
            // This causes an abort in HIP 4.5 but works in earlier versions
            // A follow-up release should fix this.
            // Error message:
            //   lld: error: ran out of registers during register allocation
            amrex::Abort("MLEBABecLap::Fapply: phi on centroid not supported for HIP");
            amrex::ignore_unused(AMREX_D_DECL(domlo_x, domlo_y, domlo_z),
                                 AMREX_D_DECL(domhi_x, domhi_y, domhi_z),
                                 AMREX_D_DECL(extdir_x, extdir_y, extdir_z));
#else
            amrex::ParallelFor(out, IntVect(0), ncomp,
            [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
            {
                mlebabeclap_adotx_centroid(i, j, k, n, yma[box_no], xma[box_no], ama[box_no],
                                  AMREX_D_DECL(bxma[box_no],byma[box_no],bzma[box_no]),
                                  ebdata_ma.get(box_no), bebma[box_no], phiebma[box_no],
                                  AMREX_D_DECL(domlo_x, domlo_y, domlo_z),
                                  AMREX_D_DECL(domhi_x, domhi_y, domhi_z),
                                  AMREX_D_DECL(extdir_x, extdir_y, extdir_z),
                                  is_eb_dirichlet, is_eb_inhomog, dxinvarr,
                                  ascalar, bscalar);
            });
#endif
        } else {
            amrex::ParallelFor(out, IntVect(0), ncomp,
            [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
            {
                mlebabeclap_adotx(i, j, k, n, yma[box_no], xma[box_no], ama[box_no],
                                  AMREX_D_DECL(bxma[box_no],byma[box_no],bzma[box_no]),
                                  ccmma[box_no], ebdata_ma.get(box_no), bebma[box_no],
                                  is_eb_dirichlet, phiebma[box_no],
                                  is_eb_inhomog, dxinvarr,
                                  ascalar, bscalar, beta_on_centroid, phi_on_centroid);
            });
        }
        if (!Gpu::inNoSyncRegion()) { Gpu::streamSynchronize(); }
    }
    else
#endif
    {
        MFItInfo mfi_info;
        if (Gpu::notInLaunchRegion()) { mfi_info.EnableTiling().SetDynamic(true); }
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(out, mfi_info); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.tilebox();
            Array4<Real const> const& xfab = in.const_array(mfi);
            Array4<Real> const& yfab = out.array(mfi);
            Array4<Real const> const& afab = acoef.const_array(mfi);
            AMREX_D_TERM(Array4<Real const> const& bxfab = bxcoef.const_array(mfi);,
                         Array4<Real const> const& byfab = bycoef.const_array(mfi);,
                         Array4<Real const> const& bzfab = bzcoef.const_array(mfi););

            // With phi on centroids, a regular cell next to a cut cell needs the EB stencil.
            auto fabtyp = FabType::regular;
            if (flags) {
                auto const& flagfab = (*flags)[mfi];
                fabtyp = (treat_phi_as_on_centroid)
                    ? flagfab.getType(amrex::grow(bx,1) & flagfab.box())
                    : flagfab.getType(bx);
            }

            if (fabtyp == FabType::covered) {
                AMREX_HOST_DEVICE_PARALLEL_FOR_4D( bx, ncomp, i, j, k, n,
                {
                    yfab(i,j,k,n) = 0.0;
                });
            } else if (fabtyp == FabType::regular) {
                if (has_overset) {
                    Array4<int const> const& osm = m_overset_mask[amrlev][mglev]->const_array(mfi);
                    AMREX_HOST_DEVICE_PARALLEL_FOR_4D( bx, ncomp, i, j, k, n,
                    {
                        mlabeclap_adotx_os(i,j,k,n, yfab, xfab, afab,
                                           AMREX_D_DECL(bxfab,byfab,bzfab),
                                           osm, dxinvarr, ascalar, bscalar);
                    });
                } else {
                    AMREX_HOST_DEVICE_PARALLEL_FOR_4D( bx, ncomp, i, j, k, n,
                    {
                        mlabeclap_adotx(i,j,k,n, yfab, xfab, afab,
                                        AMREX_D_DECL(bxfab,byfab,bzfab),
                                        dxinvarr, ascalar, bscalar);
                    });
                }
            } else {
                Array4<int const> const& ccmfab = ccmask.const_array(mfi);
                auto const& ebdata = factory->getEBData(mfi);
                Array4<Real const> const& bebfab = (is_eb_dirichlet)
                    ? m_eb_b_coeffs[amrlev][mglev]->const_array(mfi) : foo;
                Array4<Real const> const& phiebfab = (is_eb_dirichlet && is_eb_inhomog)
                    ? m_eb_phi[amrlev]->const_array(mfi) : foo;

                bool beta_on_centroid = (m_beta_loc == Location::FaceCentroid);
                bool  phi_on_centroid = (m_phi_loc  == Location::CellCentroid);

                if (treat_phi_as_on_centroid) {
#ifdef AMREX_USE_HIP
                    // This causes an abort in HIP 4.5 but works in earlier versions
                    // A follow-up release should fix this.
                    // Error message:
                    //   lld: error: ran out of registers during register allocation
                    amrex::Abort("MLEBABecLap::Fapply: phi on centroid not supported for HIP");
                    amrex::ignore_unused(AMREX_D_DECL(domlo_x, domlo_y, domlo_z),
                                         AMREX_D_DECL(domhi_x, domhi_y, domhi_z),
                                         AMREX_D_DECL(extdir_x, extdir_y, extdir_z));
#else
                    AMREX_HOST_DEVICE_PARALLEL_FOR_4D( bx, ncomp, i, j, k, n,
                    {
                        mlebabeclap_adotx_centroid(i, j, k, n, yfab, xfab, afab,
                                          AMREX_D_DECL(bxfab,byfab,bzfab),
                                          ebdata, bebfab, phiebfab,
                                          AMREX_D_DECL(domlo_x, domlo_y, domlo_z),
                                          AMREX_D_DECL(domhi_x, domhi_y, domhi_z),
                                          AMREX_D_DECL(extdir_x, extdir_y, extdir_z),
                                          is_eb_dirichlet, is_eb_inhomog, dxinvarr,
                                          ascalar, bscalar);
                    });
#endif
                } else {
                    AMREX_HOST_DEVICE_PARALLEL_FOR_4D( bx, ncomp, i, j, k, n,
                    {
                        mlebabeclap_adotx(i, j, k, n, yfab, xfab, afab,
                                          AMREX_D_DECL(bxfab,byfab,bzfab),
                                          ccmfab, ebdata, bebfab,
                                          is_eb_dirichlet,
                                          phiebfab,
                                          is_eb_inhomog, dxinvarr,
                                          ascalar, bscalar, beta_on_centroid, phi_on_centroid);
                    });
                }
                if (has_overset) {
                    Array4<int const> const& osm = m_overset_mask[amrlev][mglev]->const_array(mfi);
                    AMREX_HOST_DEVICE_PARALLEL_FOR_4D( bx, ncomp, i, j, k, n,
                    {
                        if (osm(i,j,k) == 0) {
                            yfab(i,j,k,n) = Real(0.0);
                        }
                    });
                }
            }
        }
    }
}

void
MLEBABecLap::applyResidual (int amrlev, int mglev, MultiFab& resid, MultiFab& in, const MultiFab& b,
                            BCMode bc_mode, StateMode s_mode, const MLMGBndry* bndry) const
{
    const auto *factory = dynamic_cast<EBFArrayBoxFactory const*>(m_factory[amrlev][mglev].get());
    const bool treat_phi_as_on_centroid = (m_phi_loc == Location::CellCentroid) && (mglev == 0);

    // A derived operator may have its own apply.
    if (typeid(*this) != typeid(MLEBABecLap) || !factory || treat_phi_as_on_centroid ||
        m_overset_mask[amrlev][mglev])
    {
        MLCellLinOpT<MultiFab>::applyResidual(amrlev, mglev, resid, in, b, bc_mode, s_mode, bndry);
        return;
    }

    BL_PROFILE("MLEBABecLap::applyResidual()");

    applyBC(amrlev, mglev, in, bc_mode, s_mode, bndry);

    const MultiFab& acoef = m_a_coeffs[amrlev][mglev];
    AMREX_D_TERM(const MultiFab& bxcoef = m_b_coeffs[amrlev][mglev][0];,
                 const MultiFab& bycoef = m_b_coeffs[amrlev][mglev][1];,
                 const MultiFab& bzcoef = m_b_coeffs[amrlev][mglev][2];);
    const iMultiFab& ccmask = m_cc_mask[amrlev][mglev];

    const auto dxinvarr = m_geom[amrlev][mglev].InvCellSizeArray();

    const auto& flags = factory->getMultiEBCellFlagFab();

    const bool is_eb_dirichlet =  isEBDirichlet();
    const bool is_eb_inhomog = m_is_eb_inhomog && (!this->m_precond_mode);

    const int ncomp = getNComp();

    const Real ascalar = m_a_scalar;
    const Real bscalar = m_b_scalar;

    const bool beta_on_centroid = (m_beta_loc == Location::FaceCentroid);
    const bool  phi_on_centroid = (m_phi_loc  == Location::CellCentroid);

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && resid.isFusingCandidate())
    {
        MultiArray4<Real const> fooma;
        auto const& xma = in.const_arrays();
        auto const& rma = resid.arrays();
        auto const& bma = b.const_arrays();
        auto const& ama = acoef.const_arrays();
        AMREX_D_TERM(auto const& bxma = bxcoef.const_arrays();,
                     auto const& byma = bycoef.const_arrays();,
                     auto const& bzma = bzcoef.const_arrays(););
        auto const& ccmma = ccmask.const_arrays();
        auto const ebdata_ma = factory->getEBDataArrays();
        auto const& bebma = (is_eb_dirichlet)
            ? m_eb_b_coeffs[amrlev][mglev]->const_arrays() : fooma;
        auto const& phiebma = (is_eb_dirichlet && is_eb_inhomog)
            ? m_eb_phi[amrlev]->const_arrays() : fooma;

        amrex::ParallelFor(resid, IntVect(0), ncomp,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
        {
            mlebabeclap_adotx(i, j, k, n, rma[box_no], xma[box_no], ama[box_no],
                              AMREX_D_DECL(bxma[box_no],byma[box_no],bzma[box_no]),
                              ccmma[box_no], ebdata_ma.get(box_no), bebma[box_no],
                              is_eb_dirichlet, phiebma[box_no],
                              is_eb_inhomog, dxinvarr,
                              ascalar, bscalar, beta_on_centroid, phi_on_centroid);
            rma[box_no](i,j,k,n) = bma[box_no](i,j,k,n) - rma[box_no](i,j,k,n);
        });
        if (!Gpu::inNoSyncRegion()) { Gpu::streamSynchronize(); }
    }
    else
#endif
    {
        Array4<Real const> foo;
        MFItInfo mfi_info;
        if (Gpu::notInLaunchRegion()) { mfi_info.EnableTiling().SetDynamic(true); }
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(resid, mfi_info); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.tilebox();
            Array4<Real const> const& xfab = in.const_array(mfi);
            Array4<Real> const& rfab = resid.array(mfi);
            Array4<Real const> const& bfab = b.const_array(mfi);
            Array4<Real const> const& afab = acoef.const_array(mfi);
            AMREX_D_TERM(Array4<Real const> const& bxfab = bxcoef.const_array(mfi);,
                         Array4<Real const> const& byfab = bycoef.const_array(mfi);,
                         Array4<Real const> const& bzfab = bzcoef.const_array(mfi););

            auto fabtyp = flags[mfi].getType(bx);

            if (fabtyp == FabType::covered) {
                AMREX_HOST_DEVICE_PARALLEL_FOR_4D( bx, ncomp, i, j, k, n,
                {
                    rfab(i,j,k,n) = bfab(i,j,k,n);
                });
            } else if (fabtyp == FabType::regular) {
                AMREX_HOST_DEVICE_PARALLEL_FOR_4D( bx, ncomp, i, j, k, n,
                {
                    mlabeclap_adotx(i,j,k,n, rfab, xfab, afab,
                                    AMREX_D_DECL(bxfab,byfab,bzfab),
                                    dxinvarr, ascalar, bscalar);
                    rfab(i,j,k,n) = bfab(i,j,k,n) - rfab(i,j,k,n);
                });
            } else {
                Array4<int const> const& ccmfab = ccmask.const_array(mfi);
                auto const& ebdata = factory->getEBData(mfi);
                Array4<Real const> const& bebfab = (is_eb_dirichlet)
                    ? m_eb_b_coeffs[amrlev][mglev]->const_array(mfi) : foo;
                Array4<Real const> const& phiebfab = (is_eb_dirichlet && is_eb_inhomog)
                    ? m_eb_phi[amrlev]->const_array(mfi) : foo;
                AMREX_HOST_DEVICE_PARALLEL_FOR_4D( bx, ncomp, i, j, k, n,
                {
                    mlebabeclap_adotx(i, j, k, n, rfab, xfab, afab,
                                      AMREX_D_DECL(bxfab,byfab,bzfab),
                                      ccmfab, ebdata, bebfab,
                                      is_eb_dirichlet,
                                      phiebfab,
                                      is_eb_inhomog, dxinvarr,
                                      ascalar, bscalar, beta_on_centroid, phi_on_centroid);
                    rfab(i,j,k,n) = bfab(i,j,k,n) - rfab(i,j,k,n);
                });
            }
        }
    }
}

// Red-black sweep over one box. On GPU, launch over the half box hbx and map
// ic back to i, so that only the cells of this color get a thread. On the
// host, loop over the full box; the kernels skip the other color. Uses hbx,
// vbx, nc, xlo, xhi and redblack from the enclosing scope.
#ifdef AMREX_USE_GPU
#define EB_GSRB_LAUNCH(...)                                               \
    if (Gpu::inLaunchRegion()) {                                          \
        amrex::ParallelFor(hbx, nc,                                       \
        [=] AMREX_GPU_DEVICE (int ic, int j, int k, int n) noexcept       \
        {                                                                 \
            const int i = 2*ic + ((j+k+redblack)&1);                      \
            if (i >= xlo && i <= xhi) { __VA_ARGS__ }                     \
        });                                                               \
    } else {                                                              \
        AMREX_HOST_DEVICE_PARALLEL_FOR_4D(vbx, nc, i, j, k, n, __VA_ARGS__) \
    }
#else
#define EB_GSRB_LAUNCH(...) AMREX_HOST_DEVICE_PARALLEL_FOR_4D(vbx, nc, i, j, k, n, __VA_ARGS__)
#endif

// At cut cells, mlebabeclap_gsrb also reads same-parity diagonal neighbors such
// as (i-1,j+1,k), so a GPU red (black) launch reads cells that other threads of
// the same launch write. By default this benign race is allowed for performance.
// With LPInfo::setDeterministic(true), each GPU half-sweep is instead done as the
// 2^(AMREX_SPACEDIM-1) colors (multicolor_offset) of that parity, one strided
// launch each. Two distinct cells in a 3x3(x3) neighborhood never share a color.

void
MLEBABecLap::Fsmooth (int amrlev, int mglev, MultiFab& sol, const MultiFab& rhs, int redblack) const
{
    BL_PROFILE("MLEBABecLap::Fsmooth()");

    const MultiFab& acoef = m_a_coeffs[amrlev][mglev];
    AMREX_D_TERM(const MultiFab& bxcoef = m_b_coeffs[amrlev][mglev][0];,
                 const MultiFab& bycoef = m_b_coeffs[amrlev][mglev][1];,
                 const MultiFab& bzcoef = m_b_coeffs[amrlev][mglev][2];);
    const iMultiFab& ccmask = m_cc_mask[amrlev][mglev];
    const auto& undrrelxr = m_undrrelxr[amrlev][mglev];
    const auto& maskvals  = m_maskvals [amrlev][mglev];

    OrientationIter oitr;

    const FabSet& f0 = undrrelxr[oitr()]; ++oitr;
    const FabSet& f1 = undrrelxr[oitr()]; ++oitr;
#if (AMREX_SPACEDIM > 1)
    const FabSet& f2 = undrrelxr[oitr()]; ++oitr;
    const FabSet& f3 = undrrelxr[oitr()]; ++oitr;
#if (AMREX_SPACEDIM > 2)
    const FabSet& f4 = undrrelxr[oitr()]; ++oitr;
    const FabSet& f5 = undrrelxr[oitr()]; ++oitr;
#endif
#endif

    const MultiMask& mm0 = maskvals[0];
    const MultiMask& mm1 = maskvals[1];
#if (AMREX_SPACEDIM > 1)
    const MultiMask& mm2 = maskvals[2];
    const MultiMask& mm3 = maskvals[3];
#if (AMREX_SPACEDIM > 2)
    const MultiMask& mm4 = maskvals[4];
    const MultiMask& mm5 = maskvals[5];
#endif
#endif

    const int nc = getNComp();
    const auto h = m_geom[amrlev][mglev].CellSizeArray();
    AMREX_D_TERM(const Real dhx = m_b_scalar/(h[0]*h[0]);,
                 const Real dhy = m_b_scalar/(h[1]*h[1]);,
                 const Real dhz = m_b_scalar/(h[2]*h[2]));

#if (AMREX_SPACEDIM == 2)
    const Real dh = m_b_scalar/(AMREX_D_TERM(h[0],*h[1],*h[2]));
#endif
    const Real alpha = m_a_scalar;

    const auto *factory = dynamic_cast<EBFArrayBoxFactory const*>(m_factory[amrlev][mglev].get());
    const FabArray<EBCellFlagFab>* flags = (factory) ? &(factory->getMultiEBCellFlagFab()) : nullptr;

    bool is_eb_dirichlet =  isEBDirichlet();
    const bool has_overset = (m_overset_mask[amrlev][mglev] != nullptr);

    Array4<Real const> foo;

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion() && factory &&
        ((sol.isFusingCandidate() && !has_overset) || info.deterministic))
    {

        MultiArray4<Real const> fooma;
        auto const& m0ma = mm0.const_arrays();
        auto const& m1ma = mm1.const_arrays();
#if (AMREX_SPACEDIM > 1)
        auto const& m2ma = mm2.const_arrays();
        auto const& m3ma = mm3.const_arrays();
#if (AMREX_SPACEDIM > 2)
        auto const& m4ma = mm4.const_arrays();
        auto const& m5ma = mm5.const_arrays();
#endif
#endif
        auto const& solma = sol.arrays();
        auto const& rhsma = rhs.const_arrays();
        auto const& ama   = acoef.const_arrays();
        AMREX_D_TERM(auto const& bxma = bxcoef.const_arrays();,
                     auto const& byma = bycoef.const_arrays();,
                     auto const& bzma = bzcoef.const_arrays(););
        auto const& f0ma = f0.const_arrays();
        auto const& f1ma = f1.const_arrays();
#if (AMREX_SPACEDIM > 1)
        auto const& f2ma = f2.const_arrays();
        auto const& f3ma = f3.const_arrays();
#if (AMREX_SPACEDIM > 2)
        auto const& f4ma = f4.const_arrays();
        auto const& f5ma = f5.const_arrays();
#endif
#endif
        auto const& ccmma = ccmask.const_arrays();
        auto const ebdata_ma = factory->getEBDataArrays();
        auto const& bebma = (is_eb_dirichlet)
            ? m_eb_b_coeffs[amrlev][mglev]->const_arrays() : fooma;

        const bool beta_on_centroid = (m_beta_loc == Location::FaceCentroid);
        const bool  phi_on_centroid = (m_phi_loc  == Location::CellCentroid);

        if (phi_on_centroid) { amrex::Abort("phi_on_centroid is still a WIP"); }

        if (!info.deterministic) {
            AMREX_ALWAYS_ASSERT(rhs.nGrowVect() == 0);
            ParallelForRedBlack(sol, nc, redblack,
            [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
            {
                Box vbx(rhsma[box_no]);
                mlebabeclap_gsrb(i, j, k, n, solma[box_no], rhsma[box_no], alpha, ama[box_no],
                                 AMREX_D_DECL(dhx, dhy, dhz),
                                 AMREX_2D_ONLY_ARGS(dh) h,
                                 AMREX_D_DECL(bxma[box_no],byma[box_no],bzma[box_no]),
                                 AMREX_D_DECL(m0ma[box_no],m2ma[box_no],m4ma[box_no]),
                                 AMREX_D_DECL(m1ma[box_no],m3ma[box_no],m5ma[box_no]),
                                 AMREX_D_DECL(f0ma[box_no],f2ma[box_no],f4ma[box_no]),
                                 AMREX_D_DECL(f1ma[box_no],f3ma[box_no],f5ma[box_no]),
                                 ccmma[box_no], bebma[box_no], ebdata_ma.get(box_no),
                                 is_eb_dirichlet, beta_on_centroid, phi_on_centroid,
                                 vbx, redblack);
            });
        } else {
            const IntVect rhs_ng = rhs.nGrowVect();
            MultiArray4<int const> osmma;
            if (has_overset) { osmma = m_overset_mask[amrlev][mglev]->const_arrays(); }
            for (int color = 0; color < (1 << AMREX_SPACEDIM); ++color) {
                if (multicolor_offset(color).sum() % 2 != redblack) { continue; }
                ParallelForStrided(sol, IntVect(2), multicolor_offset(color),
                [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
                {
                    Box vbx = amrex::grow(Box(rhsma[box_no]), -rhs_ng);
                    for (int n = 0; n < nc; ++n) {
                        if (has_overset && osmma[box_no](i,j,k) == 0) {
                            solma[box_no](i,j,k,n) = Real(0.0);
                        } else {
                            mlebabeclap_gsrb(i, j, k, n, solma[box_no], rhsma[box_no], alpha, ama[box_no],
                                             AMREX_D_DECL(dhx, dhy, dhz),
                                             AMREX_2D_ONLY_ARGS(dh) h,
                                             AMREX_D_DECL(bxma[box_no],byma[box_no],bzma[box_no]),
                                             AMREX_D_DECL(m0ma[box_no],m2ma[box_no],m4ma[box_no]),
                                             AMREX_D_DECL(m1ma[box_no],m3ma[box_no],m5ma[box_no]),
                                             AMREX_D_DECL(f0ma[box_no],f2ma[box_no],f4ma[box_no]),
                                             AMREX_D_DECL(f1ma[box_no],f3ma[box_no],f5ma[box_no]),
                                             ccmma[box_no], bebma[box_no], ebdata_ma.get(box_no),
                                             is_eb_dirichlet, beta_on_centroid, phi_on_centroid,
                                             vbx, redblack);
                        }
                    }
                });
            }
        }
        if (!Gpu::inNoSyncRegion()) { Gpu::streamSynchronize(); }
    }
    else
#endif
    {
        MFItInfo mfi_info;
        if (Gpu::notInLaunchRegion()) { mfi_info.SetDynamic(true); }
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(sol, mfi_info);  mfi.isValid(); ++mfi)
        {
            const auto& m0 = mm0.array(mfi);
            const auto& m1 = mm1.array(mfi);
#if (AMREX_SPACEDIM > 1)
            const auto& m2 = mm2.array(mfi);
            const auto& m3 = mm3.array(mfi);
#if (AMREX_SPACEDIM > 2)
            const auto& m4 = mm4.array(mfi);
            const auto& m5 = mm5.array(mfi);
#endif
#endif

            const Box& vbx = mfi.validbox();
            const auto& solnfab = sol.array(mfi);
            const auto& rhsfab  = rhs.const_array(mfi);
            const auto& afab    = acoef.const_array(mfi);

#ifdef AMREX_USE_GPU
            Box hbx = vbx;
            hbx.setSmall(0, amrex::coarsen(vbx.smallEnd(0),2));
            hbx.setBig  (0, amrex::coarsen(vbx.bigEnd  (0),2));
            const int xlo = vbx.smallEnd(0);
            const int xhi = vbx.bigEnd(0);
#endif

            AMREX_D_TERM(const auto& bxfab = bxcoef.const_array(mfi);,
                         const auto& byfab = bycoef.const_array(mfi);,
                         const auto& bzfab = bzcoef.const_array(mfi););

            const auto& f0fab = f0.const_array(mfi);
            const auto& f1fab = f1.const_array(mfi);
#if (AMREX_SPACEDIM > 1)
            const auto& f2fab = f2.const_array(mfi);
            const auto& f3fab = f3.const_array(mfi);
#if (AMREX_SPACEDIM > 2)
            const auto& f4fab = f4.const_array(mfi);
            const auto& f5fab = f5.const_array(mfi);
#endif
#endif

            auto fabtyp = (flags) ? (*flags)[mfi].getType(vbx) : FabType::regular;

            if (fabtyp == FabType::covered)
            {
                AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( vbx, nc, i, j, k, n,
                {
                    solnfab(i,j,k,n) = 0.0;
                });
            }
            else if (fabtyp == FabType::regular)
            {
                if (has_overset) {
                    Array4<int const> const& osm = m_overset_mask[amrlev][mglev]->const_array(mfi);
                    EB_GSRB_LAUNCH(
                    {
                        abec_gsrb_os(i,j,k,n, solnfab, rhsfab, alpha, afab,
                                     AMREX_D_DECL(dhx, dhy, dhz),
                                     AMREX_D_DECL(bxfab, byfab, bzfab),
                                     AMREX_D_DECL(m0,m2,m4),
                                     AMREX_D_DECL(m1,m3,m5),
                                     AMREX_D_DECL(f0fab,f2fab,f4fab),
                                     AMREX_D_DECL(f1fab,f3fab,f5fab),
                                     osm, vbx, redblack);
                    });
                } else {
                    EB_GSRB_LAUNCH(
                    {
                        abec_gsrb(i,j,k,n, solnfab, rhsfab, alpha, afab,
                                  AMREX_D_DECL(dhx, dhy, dhz),
                                  AMREX_D_DECL(bxfab, byfab, bzfab),
                                  AMREX_D_DECL(m0,m2,m4),
                                  AMREX_D_DECL(m1,m3,m5),
                                  AMREX_D_DECL(f0fab,f2fab,f4fab),
                                  AMREX_D_DECL(f1fab,f3fab,f5fab),
                                  vbx, redblack);
                    });
                }
            }
            else
            {
                Array4<int const> const& ccmfab = ccmask.const_array(mfi);
                Array4<Real const> const& bebfab = (is_eb_dirichlet)
                    ? m_eb_b_coeffs[amrlev][mglev]->const_array(mfi) : foo;

                auto const& ebdata = factory->getEBData(mfi);

                bool beta_on_centroid = (m_beta_loc == Location::FaceCentroid);
                bool  phi_on_centroid = (m_phi_loc  == Location::CellCentroid);

                if (phi_on_centroid) { amrex::Abort("phi_on_centroid is still a WIP"); }

                EB_GSRB_LAUNCH(
                {
                    mlebabeclap_gsrb(i, j, k, n, solnfab, rhsfab, alpha, afab,
                                     AMREX_D_DECL(dhx, dhy, dhz),
                                     AMREX_2D_ONLY_ARGS(dh) h,
                                     AMREX_D_DECL(bxfab,byfab,bzfab),
                                     AMREX_D_DECL(m0,m2,m4),
                                     AMREX_D_DECL(m1,m3,m5),
                                     AMREX_D_DECL(f0fab,f2fab,f4fab),
                                     AMREX_D_DECL(f1fab,f3fab,f5fab),
                                     ccmfab, bebfab, ebdata,
                                     is_eb_dirichlet, beta_on_centroid, phi_on_centroid,
                                     vbx, redblack);
                });
                if (has_overset) {
                    Array4<int const> const& osm = m_overset_mask[amrlev][mglev]->const_array(mfi);
                    EB_GSRB_LAUNCH(
                    {
                        if (((i+j+k+redblack)%2 == 0) && (osm(i,j,k) == 0)) {
                            solnfab(i,j,k,n) = Real(0.0);
                        }
                    });
                }
            }
        }
    }
}

#undef EB_GSRB_LAUNCH

void
MLEBABecLap::FFlux (int amrlev, const MFIter& mfi, const Array<FArrayBox*,AMREX_SPACEDIM>& flux,
                    const FArrayBox& sol, Location flux_loc, const int face_only) const
{
    BL_PROFILE("MLEBABecLap::FFlux()");
    const int compute_flux_at_centroid = (Location::FaceCentroid == flux_loc) ? 1 : 0;
    const int mglev = 0;
    const Box& box = mfi.tilebox();
    const int ncomp = getNComp();

    const auto *factory = dynamic_cast<EBFArrayBoxFactory const*>(m_factory[amrlev][mglev].get());
    const FabArray<EBCellFlagFab>* flags = (factory) ? &(factory->getMultiEBCellFlagFab()) : nullptr;

    const Real* dxinv = m_geom[amrlev][mglev].InvCellSize();
    AMREX_D_TERM(const auto& bx = m_b_coeffs[amrlev][mglev][0][mfi];,
                 const auto& by = m_b_coeffs[amrlev][mglev][1][mfi];,
                 const auto& bz = m_b_coeffs[amrlev][mglev][2][mfi];);
    const iMultiFab& ccmask = m_cc_mask[amrlev][mglev];

    AMREX_D_TERM(Box const& xbx = amrex::surroundingNodes(box,0);,
                 Box const& ybx = amrex::surroundingNodes(box,1);,
                 Box const& zbx = amrex::surroundingNodes(box,2););
    AMREX_D_TERM(Array4<Real> const& fx = flux[0]->array();,
                 Array4<Real> const& fy = flux[1]->array();,
                 Array4<Real> const& fz = flux[2]->array(););

    const auto fabtyp = (flags) ? (*flags)[mfi].getType(box) : FabType::regular;
    if (fabtyp == FabType::covered) {
        AMREX_HOST_DEVICE_PARALLEL_FOR_4D(xbx, ncomp, i, j, k, n,
        {
            fx(i,j,k,n) = 0.0;
        });
        AMREX_HOST_DEVICE_PARALLEL_FOR_4D(ybx, ncomp, i, j, k, n,
        {
            fy(i,j,k,n) = 0.0;
        });
#if (AMREX_SPACEDIM == 3)
        AMREX_HOST_DEVICE_PARALLEL_FOR_4D(zbx, ncomp, i, j, k, n,
        {
            fz(i,j,k,n) = 0.0;
        });
#endif
    } else if (fabtyp == FabType::regular) {
        MLABecLaplacian::FFlux(box, dxinv, m_b_scalar,
                               Array<FArrayBox const*,AMREX_SPACEDIM>{AMREX_D_DECL(&bx,&by,&bz)},
                               flux, sol, face_only, ncomp);
    } else if (compute_flux_at_centroid) {
        const auto& area = factory->getAreaFrac();
        const auto& fcent = factory->getFaceCent();
        AMREX_D_TERM(Array4<Real const> const& apx = area[0]->const_array(mfi);,
                     Array4<Real const> const& apy = area[1]->const_array(mfi);,
                     Array4<Real const> const& apz = area[2]->const_array(mfi););
        AMREX_D_TERM(Array4<Real const> const& fcx = fcent[0]->const_array(mfi);,
                     Array4<Real const> const& fcy = fcent[1]->const_array(mfi);,
                     Array4<Real const> const& fcz = fcent[2]->const_array(mfi););
        Array4<Real const> const& phi = sol.const_array();
        AMREX_D_TERM(Array4<Real const> const& bxcoef = bx.const_array();,
                     Array4<Real const> const& bycoef = by.const_array();,
                     Array4<Real const> const& bzcoef = bz.const_array(););
        Array4<int const> const& msk = ccmask.const_array(mfi);
        AMREX_D_TERM(Real dhx = m_b_scalar*dxinv[0];,
                     Real dhy = m_b_scalar*dxinv[1];,
                     Real dhz = m_b_scalar*dxinv[2];);

        bool beta_on_centroid = (m_beta_loc == Location::FaceCentroid);
        bool  phi_on_centroid = (m_phi_loc  == Location::CellCentroid);

        if (phi_on_centroid) { amrex::Abort("phi_on_centroid is still a WIP"); }

        AMREX_LAUNCH_HOST_DEVICE_LAMBDA_DIM (
            xbx, txbx,
            {
                mlebabeclap_flux_x(txbx, fx, apx, fcx, phi, bxcoef, msk, dhx, face_only, ncomp, xbx,
                                   beta_on_centroid, phi_on_centroid);
            }
            , ybx, tybx,
            {
                mlebabeclap_flux_y(tybx, fy, apy, fcy, phi, bycoef, msk, dhy, face_only, ncomp, ybx,
                                   beta_on_centroid, phi_on_centroid);
            }
            , zbx, tzbx,
            {
                mlebabeclap_flux_z(tzbx, fz, apz, fcz, phi, bzcoef, msk, dhz, face_only, ncomp, zbx,
                                   beta_on_centroid, phi_on_centroid);
            }
        );
    } else {
        const auto& area = factory->getAreaFrac();
        AMREX_D_TERM(Array4<Real const> const& apx = area[0]->const_array(mfi);,
                     Array4<Real const> const& apy = area[1]->const_array(mfi);,
                     Array4<Real const> const& apz = area[2]->const_array(mfi););
        Array4<Real const> const& phi = sol.const_array();
        AMREX_D_TERM(Array4<Real const> const& bxcoef = bx.const_array();,
                     Array4<Real const> const& bycoef = by.const_array();,
                     Array4<Real const> const& bzcoef = bz.const_array(););
        AMREX_D_TERM(Real dhx = m_b_scalar*dxinv[0];,
                     Real dhy = m_b_scalar*dxinv[1];,
                     Real dhz = m_b_scalar*dxinv[2];);

        AMREX_LAUNCH_HOST_DEVICE_LAMBDA_DIM (
            xbx, txbx,
            {
                mlebabeclap_flux_x_0(txbx, fx, apx, phi, bxcoef, dhx, face_only, ncomp, xbx);
            }
            , ybx, tybx,
            {
                mlebabeclap_flux_y_0(tybx, fy, apy, phi, bycoef, dhy, face_only, ncomp, ybx);
            }
            , zbx, tzbx,
            {
                mlebabeclap_flux_z_0(tzbx, fz, apz, phi, bzcoef, dhz, face_only, ncomp, zbx);
            }
        );
    }
}

void
MLEBABecLap::FFluxReg (int crse_amrlev, const MultiFab& crse_sol, const MultiFab& fine_sol) const
{
    if (!Gpu::inLaunchRegion() || m_phi_loc == Location::CellCentroid) {
        MLCellLinOp::FFluxReg(crse_amrlev, crse_sol, fine_sol);
        return;
    }

    BL_PROFILE("MLEBABecLap::FFluxReg()");

    auto& fluxreg = m_fluxreg[crse_amrlev];
    const int ncomp = getNComp();
    const bool beta_on_centroid = (m_beta_loc == Location::FaceCentroid);

    for (int ilev = 0; ilev < 2; ++ilev) {
        const int amrlev = crse_amrlev + ilev;
        const MultiFab& sol = (ilev == 0) ? crse_sol : fine_sol;

        const auto *factory = dynamic_cast<EBFArrayBoxFactory const*>(m_factory[amrlev][0].get());
        const FabArray<EBCellFlagFab>* flags = (factory) ? &(factory->getMultiEBCellFlagFab()) : nullptr;

        // Per-box kernel choice as in FFlux
        Vector<int> htype(sol.local_size(), static_cast<int>(FabType::regular));
        if (flags) {
            for (MFIter mfi(sol); mfi.isValid(); ++mfi) {
                if ((ilev == 0) ? fluxreg.CrseHasWork(mfi) : fluxreg.FineHasWork(mfi)) {
                    htype[mfi.LocalIndex()] = static_cast<int>((*flags)[mfi].getType(mfi.validbox()));
                }
            }
        }
        Gpu::AsyncArray<int> dtype(htype.data(), htype.size());
        int const* ptype = dtype.data();

        const Real* dxinv = m_geom[amrlev][0].InvCellSize();
        GpuArray<Real,AMREX_SPACEDIM> dh{AMREX_D_DECL(m_b_scalar*dxinv[0],
                                                     m_b_scalar*dxinv[1],
                                                     m_b_scalar*dxinv[2])};
        auto const& phi = sol.const_arrays();
        AMREX_D_TERM(auto const& bx = m_b_coeffs[amrlev][0][0].const_arrays();,
                     auto const& by = m_b_coeffs[amrlev][0][1].const_arrays();,
                     auto const& bz = m_b_coeffs[amrlev][0][2].const_arrays(););
        GpuArray<MultiArray4<Real const>,AMREX_SPACEDIM> ap{}, fc{};
        if (factory) {
            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                ap[idim] = factory->getAreaFrac()[idim]->const_arrays();
                fc[idim] = factory->getFaceCent()[idim]->const_arrays();
            }
        }
        auto const& msk = m_cc_mask[amrlev][0].const_arrays();

        // Same kernels as FFlux, called on one face of component n.
        auto f = [=] AMREX_GPU_DEVICE (int b, int dir, int i, int j, int k, int n)
        {
            Real r = 0;
            if (ptype[b] == static_cast<int>(FabType::covered)) { return r; }
            Array4<Real> fa(&r, Dim3{.x=i, .y=j, .z=k},
                            Dim3{.x=i+1, .y=j+1, .z=k+1}, 1);
            const IntVect iv(AMREX_D_DECL(i,j,k));
            const Box fbx(iv,iv);
            Array4<Real const> s(phi[b], n, 1);
            if (ptype[b] == static_cast<int>(FabType::regular)) {
                AMREX_D_TERM(if (dir == 0) {
                                 mlabeclap_flux_x(fbx, fa, s, Array4<Real const>(bx[b],n,1), dh[0], 1);
                             },
                             else if (dir == 1) {
                                 mlabeclap_flux_y(fbx, fa, s, Array4<Real const>(by[b],n,1), dh[1], 1);
                             },
                             else {
                                 mlabeclap_flux_z(fbx, fa, s, Array4<Real const>(bz[b],n,1), dh[2], 1);
                             })
            } else {
                AMREX_D_TERM(if (dir == 0) {
                                 mlebabeclap_flux_x(fbx, fa, ap[0][b], fc[0][b], s, Array4<Real const>(bx[b],n,1),
                                                    msk[b], dh[0], 0, 1, fbx, beta_on_centroid, false);
                             },
                             else if (dir == 1) {
                                 mlebabeclap_flux_y(fbx, fa, ap[1][b], fc[1][b], s, Array4<Real const>(by[b],n,1),
                                                    msk[b], dh[1], 0, 1, fbx, beta_on_centroid, false);
                             },
                             else {
                                 mlebabeclap_flux_z(fbx, fa, ap[2][b], fc[2][b], s, Array4<Real const>(bz[b],n,1),
                                                    msk[b], dh[2], 0, 1, fbx, beta_on_centroid, false);
                             })
            }
            return r;
        };
        const Real* dx = m_geom[amrlev][0].CellSize();
        if (ilev == 0) {
            fluxreg.CrseAdd(f, dx, Real(1.0), 0, ncomp);
        } else {
            fluxreg.FineAdd(f, dx, Real(1.0), 0, ncomp);
        }
    }
}

}
