#include <AMReX_MLEBABecLap.H>
#include <AMReX_MLABecLaplacian.H>
#include <AMReX_MultiFabUtil.H>
#include <AMReX_EBMultiFabUtil.H>
#include <AMReX_EBFArrayBox.H>

#include <AMReX_MLABecLap_K.H>
#include <AMReX_MLEBABecLap_K.H>
#include <AMReX_MLLinOp_K.H>

#if defined(AMREX_USE_HYPRE) && (AMREX_SPACEDIM > 1)
#include <AMReX_HypreABecLap3.H>
#endif

#if defined(AMREX_USE_PETSC) && (AMREX_SPACEDIM > 1)
#include <petscksp.h>
#include <AMReX_PETSc.H>
#endif

namespace amrex {

MLEBABecLap::MLEBABecLap (const Vector<Geometry>& a_geom,
                          const Vector<BoxArray>& a_grids,
                          const Vector<DistributionMapping>& a_dmap,
                          const LPInfo& a_info,
                          const Vector<EBFArrayBoxFactory const*>& a_factory,
                          const int a_ncomp)
{
    define(a_geom, a_grids, a_dmap, a_info, a_factory, a_ncomp);
}

MLEBABecLap::MLEBABecLap (const Vector<Geometry>& a_geom,
                          const Vector<BoxArray>& a_grids,
                          const Vector<DistributionMapping>& a_dmap,
                          const Vector<iMultiFab const*>& a_overset_mask,
                          const LPInfo& a_info,
                          const Vector<EBFArrayBoxFactory const*>& a_factory,
                          const int a_ncomp)
{
    define(a_geom, a_grids, a_dmap, a_overset_mask, a_info, a_factory, a_ncomp);
}

std::unique_ptr<FabFactory<FArrayBox> >
MLEBABecLap::makeFactory (int amrlev, int mglev) const
{
    auto const* fact0 = Factory(amrlev,0) ? Factory(amrlev, 0) : Factory(0,0);
    return makeEBFabFactory(static_cast<EBFArrayBoxFactory const*>(fact0)->getEBIndexSpace(),
                            m_geom[amrlev][mglev],
                            m_grids[amrlev][mglev],
                            m_dmap[amrlev][mglev],
                            {1,1,1}, EBSupport::full);
}

void
MLEBABecLap::define (const Vector<Geometry>& a_geom,
                     const Vector<BoxArray>& a_grids,
                     const Vector<DistributionMapping>& a_dmap,
                     const LPInfo& a_info,
                     const Vector<EBFArrayBoxFactory const*>& a_factory,
                     int a_ncomp)
{
    BL_PROFILE("MLEBABecLap::define()");

    this->m_ncomp = a_ncomp;

    Vector<FabFactory<FArrayBox> const*> _factory;
    for (const auto *x : a_factory) {
        _factory.push_back(static_cast<FabFactory<FArrayBox> const*>(x));
    }

    MLCellABecLap::define(a_geom, a_grids, a_dmap, a_info, _factory);
    define_ab_coeffs();
}

void
MLEBABecLap::define (const Vector<Geometry>& a_geom,
                     const Vector<BoxArray>& a_grids,
                     const Vector<DistributionMapping>& a_dmap,
                     const Vector<iMultiFab const*>& a_overset_mask,
                     const LPInfo& a_info,
                     const Vector<EBFArrayBoxFactory const*>& a_factory,
                     int a_ncomp)
{
    BL_PROFILE("MLEBABecLap::define(overset)");

    this->m_ncomp = a_ncomp;

    Vector<FabFactory<FArrayBox> const*> _factory;
    for (const auto *x : a_factory) {
        _factory.push_back(static_cast<FabFactory<FArrayBox> const*>(x));
    }

    MLCellABecLap::define(a_geom, a_grids, a_dmap, a_overset_mask, a_info, _factory);
    define_ab_coeffs();
}

void
MLEBABecLap::define_ab_coeffs ()
{
    m_a_coeffs.resize(m_num_amr_levels);
    m_b_coeffs.resize(m_num_amr_levels);
    m_cc_mask.resize(m_num_amr_levels);
    m_eb_phi.resize(m_num_amr_levels);
    m_eb_b_coeffs.resize(m_num_amr_levels);
    m_eb_neumann_flux.resize(m_num_amr_levels);
    m_eb_bc_tags.resize(m_num_amr_levels);
    for (int amrlev = 0; amrlev < m_num_amr_levels; ++amrlev)
    {
        m_a_coeffs[amrlev].resize(m_num_mg_levels[amrlev]);
        m_b_coeffs[amrlev].resize(m_num_mg_levels[amrlev]);
        m_cc_mask[amrlev].resize(m_num_mg_levels[amrlev]);
        m_eb_b_coeffs[amrlev].resize(m_num_mg_levels[amrlev]);
        m_eb_bc_tags[amrlev].resize(m_num_mg_levels[amrlev]);
        for (int mglev = 0; mglev < m_num_mg_levels[amrlev]; ++mglev)
        {
            m_a_coeffs[amrlev][mglev].define(m_grids[amrlev][mglev],
                                             m_dmap[amrlev][mglev],
                                             1, 0, MFInfo(), *m_factory[amrlev][mglev]);
            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim)
            {
                const BoxArray& ba = amrex::convert(m_grids[amrlev][mglev],
                                                    IntVect::TheDimensionVector(idim));
                const int ng = 1;
                m_b_coeffs[amrlev][mglev][idim].define(ba,
                                                       m_dmap[amrlev][mglev],
                                                       m_ncomp, ng, MFInfo(), *m_factory[amrlev][mglev]);
                m_b_coeffs[amrlev][mglev][idim].setVal(0.0);
            }

            m_cc_mask[amrlev][mglev].define(m_grids[amrlev][mglev], m_dmap[amrlev][mglev], 1, 1);
            m_cc_mask[amrlev][mglev].BuildMask(m_geom[amrlev][mglev].Domain(),
                                               m_geom[amrlev][mglev].periodicity(),
                                               1, 0, 0, 1);
        }
    }

    // Default to cell center; can be re-set to cell centroid via setPhiOnCentroid call
    m_phi_loc = Location::CellCenter;
}

MLEBABecLap::~MLEBABecLap () = default;

void
MLEBABecLap::setPhiOnCentroid ()
{
    m_phi_loc = Location::CellCentroid;
    for (int amrlev = 0; amrlev < m_num_amr_levels; ++amrlev) {
        if (m_eb_phi[amrlev] && m_eb_phi[amrlev]->nGrow() == 0) {
            const int mglev = 0;
            const int ncomp = getNComp();
            auto p = std::make_unique<MultiFab>(m_grids[amrlev][mglev],
                                                m_dmap[amrlev][mglev],
                                                ncomp, 1, MFInfo(),
                                                *m_factory[amrlev][mglev]);
            MultiFab::Copy(*p, *m_eb_phi[amrlev], 0, 0, ncomp, 0);
            p->FillBoundary(m_geom[amrlev][mglev].periodicity());
            m_eb_phi[amrlev] = std::move(p);
        }
    }
}

void
MLEBABecLap::setScalars (Real a, Real b)
{
    m_a_scalar = a;
    m_b_scalar = b;
    if (a == 0.0)
    {
        for (int amrlev = 0; amrlev < m_num_amr_levels; ++amrlev)
        {
            m_a_coeffs[amrlev][0].setVal(0.0);
        }
        m_acoef_set = true;
    }
    m_needs_update = true;
    m_scalars_set = true;
}

void
MLEBABecLap::setACoeffs (int amrlev, const MultiFab& alpha)
{
    MultiFab::Copy(m_a_coeffs[amrlev][0], alpha, 0, 0, 1, 0);
    m_needs_update = true;
    m_acoef_set = true;
}

void
MLEBABecLap::setACoeffs (int amrlev, Real alpha)
{
    m_a_coeffs[amrlev][0].setVal(alpha);
    m_needs_update = true;
    m_acoef_set = true;
}

void
MLEBABecLap::setBCoeffs (int amrlev, const Array<MultiFab const*,AMREX_SPACEDIM>& beta,
                         Location a_beta_loc)
{
    const int ncomp = getNComp();
    const int beta_ncomp = beta[0]->nComp();

    m_beta_loc     = a_beta_loc;

    AMREX_ALWAYS_ASSERT(beta_ncomp == 1 || beta_ncomp == ncomp);
    if (beta[0]->nComp() == ncomp) {
        for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
            for (int icomp = 0; icomp < ncomp; ++icomp) {
                MultiFab::Copy(m_b_coeffs[amrlev][0][idim], *beta[idim], icomp, icomp, 1, 0);
            }
        }
    } else {
        for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
            for (int icomp = 0; icomp < ncomp; ++icomp) {
                MultiFab::Copy(m_b_coeffs[amrlev][0][idim], *beta[idim], 0, icomp, 1, 0);
            }
        }
    }
    m_needs_update = true;
}

void
MLEBABecLap::setBCoeffs (int amrlev, Real beta)
{
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
        m_b_coeffs[amrlev][0][idim].setVal(beta);
    }
    m_needs_update = true;
    m_beta_loc     = Location::FaceCenter;
}

void
MLEBABecLap::setBCoeffs (int amrlev, Vector<Real> const& beta)
{
    const int ncomp = getNComp();
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
        for (int icomp = 0; icomp < ncomp; ++icomp) {
            m_b_coeffs[amrlev][0][idim].setVal(beta[icomp], icomp, 1, 0);
        }
    }
    m_needs_update = true;
    m_beta_loc     = Location::FaceCenter;
}

void
MLEBABecLap::setEBDirichlet (int amrlev, const MultiFab& phi, const MultiFab& beta)
{
    const int ncomp = getNComp();
    const int beta_ncomp = beta.nComp();
    bool phi_on_centroid = (m_phi_loc == Location::CellCentroid);
    AMREX_ALWAYS_ASSERT(beta_ncomp == 1 || beta_ncomp == ncomp);

    if (m_eb_phi[amrlev] == nullptr) {
        const int mglev = 0;
        const int ngrow = phi_on_centroid ? 1 : 0;
        m_eb_phi[amrlev] = std::make_unique<MultiFab>(m_grids[amrlev][mglev],
                                                      m_dmap[amrlev][mglev],
                                                      ncomp, ngrow, MFInfo(),
                                                      *m_factory[amrlev][mglev]);
    }
    if (m_eb_b_coeffs[amrlev][0] == nullptr) {
        for (int mglev = 0; mglev < m_num_mg_levels[amrlev]; ++mglev) {
            m_eb_b_coeffs[amrlev][mglev] = std::make_unique<MultiFab>(m_grids[amrlev][mglev],
                                                                      m_dmap[amrlev][mglev],
                                                                      ncomp, 0, MFInfo(),
                                                                      *m_factory[amrlev][mglev]);
        }
    }

    const auto *factory = dynamic_cast<EBFArrayBoxFactory const*>(m_factory[amrlev][0].get());
    const FabArray<EBCellFlagFab>* flags = (factory) ? &(factory->getMultiEBCellFlagFab()) : nullptr;

    MFItInfo mfi_info;
    if (Gpu::notInLaunchRegion()) { mfi_info.EnableTiling().SetDynamic(true); }
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(phi, mfi_info); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        Array4<Real> const& phiout = m_eb_phi[amrlev]->array(mfi);
        Array4<Real> const& betaout = m_eb_b_coeffs[amrlev][0]->array(mfi);
        FabType t = (flags) ? (*flags)[mfi].getType(bx) : FabType::regular;
        if (FabType::regular == t || FabType::covered == t) {
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( bx, ncomp, i, j, k, n,
            {
                phiout(i,j,k,n) = 0.0;
                betaout(i,j,k,n) = 0.0;
            });
        } else {
            Array4<Real const> const& phiin = phi.const_array(mfi);
            Array4<Real const> const& betain = beta.const_array(mfi);
            const auto& flag = flags->const_array(mfi);
            if (beta_ncomp == ncomp) {
                AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( bx, ncomp, i, j, k, n,
                {
                    if (flag(i,j,k).isSingleValued()) {
                        phiout(i,j,k,n) = phiin(i,j,k,n);
                        betaout(i,j,k,n) = betain(i,j,k,n);
                    } else {
                        phiout(i,j,k,n) = 0.0;
                        betaout(i,j,k,n) = 0.0;
                    }
                });
            } else {
                AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( bx, ncomp, i, j, k, n,
                {
                    if (flag(i,j,k).isSingleValued()) {
                        phiout(i,j,k,n) = phiin(i,j,k,n);
                        betaout(i,j,k,n) = betain(i,j,k,0);
                    } else {
                        phiout(i,j,k,n) = 0.0;
                        betaout(i,j,k,n) = 0.0;
                    }
                });
            }
        }
    }

    if (phi_on_centroid) {
        m_eb_phi[amrlev]->FillBoundary(m_geom[amrlev][0].periodicity());
    }
    m_needs_update = true;
}

void
MLEBABecLap::setEBDirichlet (int amrlev, const MultiFab& phi, Real beta)
{
    const int ncomp = getNComp();
    bool phi_on_centroid = (m_phi_loc == Location::CellCentroid);
    if (m_eb_phi[amrlev] == nullptr) {
        const int mglev = 0;
        const int ngrow = phi_on_centroid ? 1 : 0;
        m_eb_phi[amrlev] = std::make_unique<MultiFab>(m_grids[amrlev][mglev],
                                                      m_dmap[amrlev][mglev],
                                                      ncomp, ngrow, MFInfo(),
                                                      *m_factory[amrlev][mglev]);
    }
    if (m_eb_b_coeffs[amrlev][0] == nullptr) {
        for (int mglev = 0; mglev < m_num_mg_levels[amrlev]; ++mglev) {
            m_eb_b_coeffs[amrlev][mglev] = std::make_unique<MultiFab>(m_grids[amrlev][mglev],
                                                                      m_dmap[amrlev][mglev],
                                                                      ncomp, 0, MFInfo(),
                                                                      *m_factory[amrlev][mglev]);
        }
    }

    const auto *factory = dynamic_cast<EBFArrayBoxFactory const*>(m_factory[amrlev][0].get());
    const FabArray<EBCellFlagFab>* flags = (factory) ? &(factory->getMultiEBCellFlagFab()) : nullptr;

    MFItInfo mfi_info;
    if (Gpu::notInLaunchRegion()) { mfi_info.EnableTiling().SetDynamic(true); }
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(phi, mfi_info); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        Array4<Real> const& phiout = m_eb_phi[amrlev]->array(mfi);
        Array4<Real> const& betaout = m_eb_b_coeffs[amrlev][0]->array(mfi);
        FabType t = (flags) ? (*flags)[mfi].getType(bx) : FabType::regular;
        if (FabType::regular == t || FabType::covered == t) {
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( bx, ncomp, i, j, k, n,
            {
                phiout(i,j,k,n) = 0.0;
                betaout(i,j,k,n) = 0.0;
            });
        } else {
            Array4<Real const> const& phiin = phi.const_array(mfi);
            const auto& flag = flags->const_array(mfi);
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( bx, ncomp, i, j, k, n,
            {
                if (flag(i,j,k).isSingleValued()) {
                    phiout(i,j,k,n) = phiin(i,j,k,n);
                    betaout(i,j,k,n) = beta;
                } else {
                    phiout(i,j,k,n) = 0.0;
                    betaout(i,j,k,n) = 0.0;
                }
            });
        }
    }

    if (phi_on_centroid) {
        m_eb_phi[amrlev]->FillBoundary(m_geom[amrlev][0].periodicity());
    }
    m_needs_update = true;
}

void
MLEBABecLap::setEBDirichlet (int amrlev, const MultiFab& phi, Vector<Real> const& hv_beta)
{
    const int ncomp = getNComp();
    bool phi_on_centroid = (m_phi_loc == Location::CellCentroid);
    if (m_eb_phi[amrlev] == nullptr) {
        const int mglev = 0;
        const int ngrow = phi_on_centroid ? 1 : 0;
        m_eb_phi[amrlev] = std::make_unique<MultiFab>(m_grids[amrlev][mglev],
                                                      m_dmap[amrlev][mglev],
                                                      ncomp, ngrow, MFInfo(),
                                                      *m_factory[amrlev][mglev]);
    }
    if (m_eb_b_coeffs[amrlev][0] == nullptr) {
        for (int mglev = 0; mglev < m_num_mg_levels[amrlev]; ++mglev) {
            m_eb_b_coeffs[amrlev][mglev] = std::make_unique<MultiFab>(m_grids[amrlev][mglev],
                                                                      m_dmap[amrlev][mglev],
                                                                      ncomp, 0, MFInfo(),
                                                                      *m_factory[amrlev][mglev]);
        }
    }

    const auto *factory = dynamic_cast<EBFArrayBoxFactory const*>(m_factory[amrlev][0].get());
    const FabArray<EBCellFlagFab>* flags = (factory) ? &(factory->getMultiEBCellFlagFab()) : nullptr;

    Gpu::DeviceVector<Real> dv_beta(hv_beta.size());
    Gpu::copy(Gpu::hostToDevice, hv_beta.begin(), hv_beta.end(), dv_beta.begin());
    Real const* beta = dv_beta.data();

    MFItInfo mfi_info;
    if (Gpu::notInLaunchRegion()) { mfi_info.EnableTiling().SetDynamic(true); }
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(phi, mfi_info); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        Array4<Real> const& phiout = m_eb_phi[amrlev]->array(mfi);
        Array4<Real> const& betaout = m_eb_b_coeffs[amrlev][0]->array(mfi);
        FabType t = (flags) ? (*flags)[mfi].getType(bx) : FabType::regular;
        if (FabType::regular == t || FabType::covered == t) {
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( bx, ncomp, i, j, k, n,
            {
                phiout(i,j,k,n) = 0.0;
                betaout(i,j,k,n) = 0.0;
            });
        } else {
            Array4<Real const> const& phiin = phi.const_array(mfi);
            const auto& flag = flags->const_array(mfi);
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( bx, ncomp, i, j, k, n,
            {
                if (flag(i,j,k).isSingleValued()) {
                    phiout(i,j,k,n) = phiin(i,j,k,n);
                    betaout(i,j,k,n) = beta[n];
                } else {
                    phiout(i,j,k,n) = 0.0;
                    betaout(i,j,k,n) = 0.0;
                }
            });
        }
    }

    if (phi_on_centroid) {
        m_eb_phi[amrlev]->FillBoundary(m_geom[amrlev][0].periodicity());
    }
    m_needs_update = true;
}

void
MLEBABecLap::setEBHomogDirichlet (int amrlev, const MultiFab& beta)
{
    const int ncomp = getNComp();
    const int beta_ncomp = beta.nComp();
    bool phi_on_centroid = (m_phi_loc == Location::CellCentroid);
    AMREX_ALWAYS_ASSERT(beta_ncomp == 1 || beta_ncomp == ncomp);
    if (m_eb_phi[amrlev] == nullptr) {
        const int mglev = 0;
        const int ngrow = phi_on_centroid ? 1 : 0;
        m_eb_phi[amrlev] = std::make_unique<MultiFab>(m_grids[amrlev][mglev],
                                                      m_dmap[amrlev][mglev],
                                                      ncomp, ngrow, MFInfo(),
                                                      *m_factory[amrlev][mglev]);
    }
    if (m_eb_b_coeffs[amrlev][0] == nullptr) {
        for (int mglev = 0; mglev < m_num_mg_levels[amrlev]; ++mglev) {
            m_eb_b_coeffs[amrlev][mglev] = std::make_unique<MultiFab>(m_grids[amrlev][mglev],
                                                                      m_dmap[amrlev][mglev],
                                                                      ncomp, 0, MFInfo(),
                                                                      *m_factory[amrlev][mglev]);
        }
    }

    const auto *factory = dynamic_cast<EBFArrayBoxFactory const*>(m_factory[amrlev][0].get());
    const FabArray<EBCellFlagFab>* flags = (factory) ? &(factory->getMultiEBCellFlagFab()) : nullptr;

    MFItInfo mfi_info;
    if (Gpu::notInLaunchRegion()) { mfi_info.EnableTiling().SetDynamic(true); }
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(*m_eb_phi[amrlev], mfi_info); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        Array4<Real> const& phifab = m_eb_phi[amrlev]->array(mfi);
        Array4<Real> const& betaout = m_eb_b_coeffs[amrlev][0]->array(mfi);
        FabType t = (flags) ? (*flags)[mfi].getType(bx) : FabType::regular;
        AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( bx, ncomp, i, j, k, n,
        {
            phifab(i,j,k,n) = 0.0;
        });
        if (FabType::regular == t || FabType::covered == t) {
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( bx, ncomp, i, j, k, n,
            {
                betaout(i,j,k,n) = 0.0;
            });
        } else {
            Array4<Real const> const& betain = beta.const_array(mfi);
            const auto& flag = flags->const_array(mfi);
            if (beta_ncomp == ncomp) {
                AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( bx, ncomp, i, j, k, n,
                {
                    if (flag(i,j,k).isSingleValued()) {
                        betaout(i,j,k,n) = betain(i,j,k,n);
                    } else {
                        betaout(i,j,k,n) = 0.0;
                    }
                });
            } else {
                AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( bx, ncomp, i, j, k, n,
                {
                    if (flag(i,j,k).isSingleValued()) {
                        betaout(i,j,k,n) = betain(i,j,k,0);
                    } else {
                        betaout(i,j,k,n) = 0.0;
                    }
                });
            }
        }
    }

    if (phi_on_centroid) {
        m_eb_phi[amrlev]->FillBoundary(m_geom[amrlev][0].periodicity());
    }
    m_needs_update = true;
}

void
MLEBABecLap::setEBHomogDirichlet (int amrlev, Real beta)
{
    const int ncomp = getNComp();
    bool phi_on_centroid = (m_phi_loc == Location::CellCentroid);
    if (m_eb_phi[amrlev] == nullptr) {
        const int mglev = 0;
        const int ngrow = phi_on_centroid ? 1 : 0;
        m_eb_phi[amrlev] = std::make_unique<MultiFab>(m_grids[amrlev][mglev],
                                                      m_dmap[amrlev][mglev],
                                                      ncomp, ngrow, MFInfo(),
                                                      *m_factory[amrlev][mglev]);
    }
    if (m_eb_b_coeffs[amrlev][0] == nullptr) {
        for (int mglev = 0; mglev < m_num_mg_levels[amrlev]; ++mglev) {
            m_eb_b_coeffs[amrlev][mglev] = std::make_unique<MultiFab>(m_grids[amrlev][mglev],
                                                                      m_dmap[amrlev][mglev],
                                                                      ncomp, 0, MFInfo(),
                                                                      *m_factory[amrlev][mglev]);
        }
    }

    const auto *factory = dynamic_cast<EBFArrayBoxFactory const*>(m_factory[amrlev][0].get());
    const FabArray<EBCellFlagFab>* flags = (factory) ? &(factory->getMultiEBCellFlagFab()) : nullptr;

    MFItInfo mfi_info;
    if (Gpu::notInLaunchRegion()) { mfi_info.EnableTiling().SetDynamic(true); }
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(*m_eb_phi[amrlev], mfi_info); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        Array4<Real> const& phifab = m_eb_phi[amrlev]->array(mfi);
        Array4<Real> const& betaout = m_eb_b_coeffs[amrlev][0]->array(mfi);
        FabType t = (flags) ? (*flags)[mfi].getType(bx) : FabType::regular;
        AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( bx, ncomp, i, j, k, n,
        {
            phifab(i,j,k,n) = 0.0;
        });
        if (FabType::regular == t || FabType::covered == t) {
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( bx, ncomp, i, j, k, n,
            {
                betaout(i,j,k,n) = 0.0;
            });
        } else {
            const auto& flag = flags->const_array(mfi);
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( bx, ncomp, i, j, k, n,
            {
                if (flag(i,j,k).isSingleValued()) {
                    betaout(i,j,k,n) = beta;
                } else {
                    betaout(i,j,k,n) = 0.0;
                }
            });
        }
    }

    if (phi_on_centroid) {
        m_eb_phi[amrlev]->FillBoundary(m_geom[amrlev][0].periodicity());
    }
    m_needs_update = true;
}

void
MLEBABecLap::setEBHomogDirichlet (int amrlev, Vector<Real> const& hv_beta)
{
    const int ncomp = getNComp();
    bool phi_on_centroid = (m_phi_loc == Location::CellCentroid);
    if (m_eb_phi[amrlev] == nullptr) {
        const int mglev = 0;
        const int ngrow = phi_on_centroid ? 1 : 0;
        m_eb_phi[amrlev] = std::make_unique<MultiFab>(m_grids[amrlev][mglev],
                                                      m_dmap[amrlev][mglev],
                                                      ncomp, ngrow, MFInfo(),
                                                      *m_factory[amrlev][mglev]);
    }
    if (m_eb_b_coeffs[amrlev][0] == nullptr) {
        for (int mglev = 0; mglev < m_num_mg_levels[amrlev]; ++mglev) {
            m_eb_b_coeffs[amrlev][mglev] = std::make_unique<MultiFab>(m_grids[amrlev][mglev],
                                                                      m_dmap[amrlev][mglev],
                                                                      ncomp, 0, MFInfo(),
                                                                      *m_factory[amrlev][mglev]);
        }
    }

    const auto *factory = dynamic_cast<EBFArrayBoxFactory const*>(m_factory[amrlev][0].get());
    const FabArray<EBCellFlagFab>* flags = (factory) ? &(factory->getMultiEBCellFlagFab()) : nullptr;

    Gpu::DeviceVector<Real> dv_beta(hv_beta.size());
    Gpu::copy(Gpu::hostToDevice, hv_beta.begin(), hv_beta.end(), dv_beta.begin());
    Real const* beta = dv_beta.data();

    MFItInfo mfi_info;
    if (Gpu::notInLaunchRegion()) { mfi_info.EnableTiling().SetDynamic(true); }
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(*m_eb_phi[amrlev], mfi_info); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        Array4<Real> const& phifab = m_eb_phi[amrlev]->array(mfi);
        Array4<Real> const& betaout = m_eb_b_coeffs[amrlev][0]->array(mfi);
        FabType t = (flags) ? (*flags)[mfi].getType(bx) : FabType::regular;
        AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( bx, ncomp, i, j, k, n,
        {
            phifab(i,j,k,n) = 0.0;
        });
        if (FabType::regular == t || FabType::covered == t) {
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( bx, ncomp, i, j, k, n,
            {
                betaout(i,j,k,n) = 0.0;
            });
        } else {
            const auto& flag = flags->const_array(mfi);
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( bx, ncomp, i, j, k, n,
            {
                if (flag(i,j,k).isSingleValued()) {
                    betaout(i,j,k,n) = beta[n];
                } else {
                    betaout(i,j,k,n) = 0.0;
                }
            });
        }
    }

    if (phi_on_centroid) {
        m_eb_phi[amrlev]->FillBoundary(m_geom[amrlev][0].periodicity());
    }
    m_needs_update = true;
}

void
MLEBABecLap::checkEBBC () const
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!(isEBDirichlet() && isEBInhomogNeumann()),
        "MLEBABecLap: setEBNeumann cannot be combined with setEBDirichlet or setEBHomogDirichlet");
    for (int amrlev = 1; amrlev < m_num_amr_levels; ++amrlev) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            (m_eb_neumann_flux[amrlev] != nullptr) == isEBInhomogNeumann(),
            "MLEBABecLap: setEBNeumann must be called on every AMR level");
    }
}

void
MLEBABecLap::setEBNeumann (int amrlev, const MultiFab& dphidn, const MultiFab& beta)
{
    AMREX_ALWAYS_ASSERT(beta.nComp() == 1 || beta.nComp() == getNComp());
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(beta.boxArray() == m_grids[amrlev][0] &&
                                     beta.DistributionMap() == m_dmap[amrlev][0],
        "MLEBABecLap::setEBNeumann: beta must have the level's BoxArray and DistributionMapping");
    setEBNeumannImpl(amrlev, dphidn, &beta, nullptr);
}

void
MLEBABecLap::setEBNeumann (int amrlev, const MultiFab& dphidn, Real beta)
{
    setEBNeumann(amrlev, dphidn, Vector<Real>(getNComp(), beta));
}

void
MLEBABecLap::setEBNeumann (int amrlev, const MultiFab& dphidn, Vector<Real> const& hv_beta)
{
    AMREX_ALWAYS_ASSERT(static_cast<int>(hv_beta.size()) >= getNComp());
    // AsyncArray is freed in stream order, so the host does not wait for the kernel
    Gpu::AsyncArray<Real> beta_vals(hv_beta.data(), hv_beta.size());
    setEBNeumannImpl(amrlev, dphidn, nullptr, beta_vals.data());
}

void
MLEBABecLap::setEBNeumannImpl (int amrlev, const MultiFab& dphidn, const MultiFab* beta,
                               Real const* beta_vals)
{
    const int ncomp = getNComp();
    const int mglev = 0;
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(dphidn.nComp() >= ncomp,
        "MLEBABecLap::setEBNeumann: dphidn has too few components");
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(dphidn.boxArray() == m_grids[amrlev][mglev] &&
                                     dphidn.DistributionMap() == m_dmap[amrlev][mglev],
        "MLEBABecLap::setEBNeumann: dphidn must have the level's BoxArray and DistributionMapping");

    if (m_eb_neumann_flux[amrlev] == nullptr) {
        m_eb_neumann_flux[amrlev] = std::make_unique<MultiFab>(m_grids[amrlev][mglev],
                                                               m_dmap[amrlev][mglev],
                                                               ncomp, 0, MFInfo(),
                                                               *m_factory[amrlev][mglev]);
        // The EB BC type changed, so the next solve re-checks the BCs in update().
        // New values alone only change the RHS and need no update.
        m_needs_update = true;
    }

    const auto *factory = dynamic_cast<EBFArrayBoxFactory const*>(m_factory[amrlev][mglev].get());
    if (factory == nullptr) {
        m_eb_neumann_flux[amrlev]->setVal(0.0);
        return;
    }
    const FabArray<EBCellFlagFab>& flags = factory->getMultiEBCellFlagFab();
    const bool beta_all_comps = beta && beta->nComp() == ncomp;

    MFItInfo mfi_info;
    if (Gpu::notInLaunchRegion()) { mfi_info.EnableTiling().SetDynamic(true); }
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(*m_eb_neumann_flux[amrlev], mfi_info); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        Array4<Real> const& fout = m_eb_neumann_flux[amrlev]->array(mfi);
        // Only cut cells carry an EB flux; the rest of the stored flux is zero
        if (flags[mfi].getType(bx) != FabType::singlevalued) {
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( bx, ncomp, i, j, k, n,
            {
                fout(i,j,k,n) = Real(0.0);
            });
            continue;
        }

        Array4<Real const> const& gin = dphidn.const_array(mfi);
        Array4<Real const> const& betain = beta ? beta->const_array(mfi)
                                                : Array4<Real const>{};
        const auto& flag = flags.const_array(mfi);
        AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( bx, ncomp, i, j, k, n,
        {
            if (flag(i,j,k).isSingleValued()) {
                Real b = betain ? betain(i,j,k,beta_all_comps ? n : 0) : beta_vals[n];
                fout(i,j,k,n) = b * gin(i,j,k,n);
            } else {
                fout(i,j,k,n) = Real(0.0);
            }
        });
    }
}

void
MLEBABecLap::applyInhomogNeumannTerm (int amrlev, MultiFab& rhs) const
{
    MLCellABecLap::applyInhomogNeumannTerm(amrlev, rhs);

    // A preconditioner must be linear, so it gets no inhomogeneous terms.
    if (m_precond_mode || !isEBInhomogNeumann()) { return; }

    const int ncomp = getNComp();
    const int mglev = 0;

    const auto *factory = dynamic_cast<EBFArrayBoxFactory const*>(m_factory[amrlev][mglev].get());
    if (factory == nullptr || factory->isAllRegular()) { return; }
    const FabArray<EBCellFlagFab>& flags = factory->getMultiEBCellFlagFab();
    const MultiFab& vfrac = factory->getVolFrac();
    auto area = factory->getAreaFrac();
    const MultiCutFab& barea = factory->getBndryArea();

    const auto dxinv = m_geom[amrlev][mglev].InvCellSizeArray();
    const Real bscalar = m_b_scalar;
    const MultiFab& ebflux = *m_eb_neumann_flux[amrlev];

    MFItInfo mfi_info;
    if (Gpu::notInLaunchRegion()) { mfi_info.EnableTiling().SetDynamic(true); }
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(rhs, mfi_info); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        // Only single-valued fabs have EB data (MultiCutFab); EB2 makes no multi-valued cells
        if (flags[mfi].getType(bx) != FabType::singlevalued) { continue; }

        Array4<Real> const& rhsfab = rhs.array(mfi);
        Array4<Real const> const& fluxfab = ebflux.const_array(mfi);
        Array4<EBCellFlag const> const& flagfab = flags.const_array(mfi);
        Array4<Real const> const& vfracfab = vfrac.const_array(mfi);
        AMREX_D_TERM(Array4<Real const> const& apxfab = area[0]->const_array(mfi);,
                     Array4<Real const> const& apyfab = area[1]->const_array(mfi);,
                     Array4<Real const> const& apzfab = area[2]->const_array(mfi););
        Array4<Real const> const& bafab = barea.const_array(mfi);

        AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( bx, ncomp, i, j, k, n,
        {
            mlebabeclap_eb_neumann_rhs(i,j,k,n, rhsfab, fluxfab, flagfab, vfracfab,
                                       AMREX_D_DECL(apxfab,apyfab,apzfab),
                                       bafab, dxinv, bscalar);
        });
    }
}

void
MLEBABecLap::averageDownCoeffs ()
{
    for (int amrlev = m_num_amr_levels-1; amrlev > 0; --amrlev)
    {
        auto& fine_a_coeffs = m_a_coeffs[amrlev];
        auto& fine_b_coeffs = m_b_coeffs[amrlev];

        averageDownCoeffsSameAmrLevel(amrlev, fine_a_coeffs, fine_b_coeffs,
                                      amrex::GetVecOfPtrs(m_eb_b_coeffs[amrlev]));
        averageDownCoeffsToCoarseAmrLevel(amrlev);
    }

    averageDownCoeffsSameAmrLevel(0, m_a_coeffs[0], m_b_coeffs[0],
                                  amrex::GetVecOfPtrs(m_eb_b_coeffs[0]));

    for (int amrlev = 0; amrlev < m_num_amr_levels; ++amrlev) {
        for (int mglev = 0; mglev < m_num_mg_levels[amrlev]; ++mglev) {
            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                m_b_coeffs[amrlev][mglev][idim].FillBoundary(m_geom[amrlev][mglev].periodicity());
            }
        }
    }
}

void
MLEBABecLap::averageDownEBPhi ()
{
    if (m_eb_phi[0]) {
        for (int amrlev = m_num_amr_levels-1; amrlev > 0; --amrlev) {
            amrex::EB_average_down_boundaries(*m_eb_phi[amrlev], *m_eb_phi[amrlev-1],
                                              AMRRefRatioVect(amrlev-1), 0);
        }
    }
}

void
MLEBABecLap::averageDownCoeffsSameAmrLevel (int amrlev, Vector<MultiFab>& a,
                                            Vector<Array<MultiFab,AMREX_SPACEDIM> >& b,
                                            const Vector<MultiFab*>& b_eb)
{
    auto nmglevs = static_cast<int>(a.size());
    for (int mglev = 1; mglev < nmglevs; ++mglev)
    {
        IntVect ratio = (amrlev > 0) ? IntVect(mg_coarsen_ratio) : mg_coarsen_ratio_vec[mglev-1];

        if (m_a_scalar == 0.0)
        {
            a[mglev].setVal(0.0);
        }
        else
        {
            amrex::EB_average_down(a[mglev-1], a[mglev], 0, 1, ratio);
        }

        amrex::EB_average_down_faces(amrex::GetArrOfConstPtrs(b[mglev-1]),
                                     amrex::GetArrOfPtrs(b[mglev]),
                                     ratio, 0);

        if (b_eb[mglev])
        {
            amrex::EB_average_down_boundaries(*b_eb[mglev-1], *b_eb[mglev],
                                              ratio, 0);
        }
    }

    for (int mglev = 1; mglev < nmglevs; ++mglev)
    {
        if (m_overset_mask[amrlev][mglev]) {
            const Real fac = static_cast<Real>(1 << mglev); // 2**mglev
            const Real osfac = Real(2.0)*fac/(fac+Real(1.0));
            const int ncomp = getNComp();
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
            for (MFIter mfi(a[mglev],TilingIfNotGPU()); mfi.isValid(); ++mfi)
            {
                AMREX_D_TERM(Box const& xbx = mfi.nodaltilebox(0);,
                             Box const& ybx = mfi.nodaltilebox(1);,
                             Box const& zbx = mfi.nodaltilebox(2););
                AMREX_D_TERM(auto const& bx = b[mglev][0].array(mfi);,
                             auto const& by = b[mglev][1].array(mfi);,
                             auto const& bz = b[mglev][2].array(mfi););
                auto const& osm = m_overset_mask[amrlev][mglev]->const_array(mfi);
#if defined(AMREX_USE_CUDA) && defined(_WIN32)
                AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE
                    (xbx, t_xbx,
                     {
                         overset_rescale_bcoef_x(t_xbx, bx, osm, ncomp, osfac);
                     });
#if (AMREX_SPACEDIM >= 2)
                AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE
                    (ybx, t_ybx,
                     {
                         overset_rescale_bcoef_y(t_ybx, by, osm, ncomp, osfac);
                     });
#endif
#if (AMREX_SPACEDIM == 3)
                AMREX_GPU_LAUNCH_HOST_DEVICE_LAMBDA_RANGE
                    (zbx, t_zbx,
                     {
                         overset_rescale_bcoef_z(t_zbx, bz, osm, ncomp, osfac);
                     });
#endif
#else
                AMREX_LAUNCH_HOST_DEVICE_LAMBDA_DIM
                    (xbx, t_xbx,
                     {
                         overset_rescale_bcoef_x(t_xbx, bx, osm, ncomp, osfac);
                     },
                     ybx, t_ybx,
                     {
                         overset_rescale_bcoef_y(t_ybx, by, osm, ncomp, osfac);
                     },
                     zbx, t_zbx,
                     {
                         overset_rescale_bcoef_z(t_zbx, bz, osm, ncomp, osfac);
                     });
#endif
            }
        }
    }
}

void
MLEBABecLap::averageDownCoeffsToCoarseAmrLevel (int flev)
{
    auto const& fine_a_coeffs = m_a_coeffs[flev  ].back();
    auto const& fine_b_coeffs = m_b_coeffs[flev  ].back();
    auto      & crse_a_coeffs = m_a_coeffs[flev-1].front();
    auto      & crse_b_coeffs = m_b_coeffs[flev-1].front();
    auto const& fine_eb_b_coeffs = m_eb_b_coeffs[flev  ].back();
    auto      & crse_eb_b_coeffs = m_eb_b_coeffs[flev-1].front();

    if (m_a_scalar != 0.0) {
        amrex::EB_average_down(fine_a_coeffs, crse_a_coeffs, 0, 1, mg_coarsen_ratio);
    }

    amrex::EB_average_down_faces(amrex::GetArrOfConstPtrs(fine_b_coeffs),
                                 amrex::GetArrOfPtrs(crse_b_coeffs),
                                 IntVect(mg_coarsen_ratio), m_geom[flev-1][0]);

    if (fine_eb_b_coeffs) {
        amrex::EB_average_down_boundaries(*fine_eb_b_coeffs, *crse_eb_b_coeffs, mg_coarsen_ratio, 0);
    }
}

void
MLEBABecLap::prepareForSolve ()
{
    BL_PROFILE("MLABecLaplacian::prepareForSolve()");

    MLCellABecLap::prepareForSolve();

    for (int amrlev = 0; amrlev < m_num_amr_levels; ++amrlev) {
        for (int mglev = 0; mglev < m_num_mg_levels[amrlev]; ++mglev) {
            m_eb_bc_tags[amrlev][mglev].undefine();
        }
    }

    checkEBBC();

    applyRobinBCTermsCoeffs();

    averageDownCoeffs();
    averageDownEBPhi();

    computeSingular();

    m_needs_update = false;
}

void
MLEBABecLap::computeSingular ()
{
    m_is_singular.clear();
    m_is_singular.resize(m_num_amr_levels, false);
    if (isEBDirichlet()) { return; }
    for (int alev = 0; alev < m_num_amr_levels; ++alev)
    {
        // For now this assumes that overset regions are treated as Dirichlet bc's
        if (m_domain_covered[alev] && !m_overset_mask[alev][0] &&
            !hasActiveDirichletBoundary(alev))
        {
            if (m_a_scalar == 0.0)
            {
                m_is_singular[alev] = true;
            }
            else
            {
                Real asum = m_a_coeffs[alev].back().sum();
                Real amax = m_a_coeffs[alev].back().norm0();
                m_is_singular[alev] = (std::abs(asum) <= amax * 1.e-12);
            }
        }
    }
}

bool
MLEBABecLap::hasActiveDirichletBoundary (int amrlev) const
{
    // The Dirichlet faces of the domain, as (direction, nodal face box)
    const int mglev = 0;
    const Box& domain = m_geom[amrlev][mglev].Domain();
    Vector<std::pair<int,Box>> dirichlet_faces;
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
        if (m_lobc[0][idim] == BCType::Dirichlet) {
            dirichlet_faces.emplace_back(idim, amrex::bdryLo(domain, idim));
        }
        if (m_hibc[0][idim] == BCType::Dirichlet) {
            dirichlet_faces.emplace_back(idim, amrex::bdryHi(domain, idim));
        }
    }
    if (dirichlet_faces.empty()) { return false; }

    // A Dirichlet face only constrains the solution where it is open to the
    // fluid: the EB operator couples to it through the face's area fraction
    const auto *factory = dynamic_cast<EBFArrayBoxFactory const*>(m_factory[amrlev][mglev].get());
    if (factory == nullptr || factory->isAllRegular()) { return true; }
    const FabArray<EBCellFlagFab>& flags = factory->getMultiEBCellFlagFab();
    const auto area = factory->getAreaFrac();

    int active = 0;
    ReduceOps<ReduceOpMax> reduce_op;
    ReduceData<int> reduce_data(reduce_op);
    for (MFIter mfi(flags); mfi.isValid(); ++mfi) {
        const Box& vbx = mfi.validbox();
        const FabType t = flags[mfi].getType(vbx);
        if (t == FabType::covered) { continue; }
        for (auto const& [idim, face] : dirichlet_faces) {
            Box const b = amrex::surroundingNodes(vbx, idim) & face;
            if (!b.ok()) { continue; }
            if (t == FabType::regular) {
                active = 1;
            } else {
                auto const& ap = area[idim]->const_array(mfi);
                reduce_op.eval(b, reduce_data,
                [=] AMREX_GPU_DEVICE (int i, int j, int k) -> GpuTuple<int>
                {
                    return {ap(i,j,k) > Real(0.0) ? 1 : 0};
                });
            }
        }
    }
    active = std::max(active, amrex::get<0>(reduce_data.value(reduce_op)));
    ParallelAllReduce::Max(active, ParallelContext::CommunicatorSub());
    return active != 0;
}

void
MLEBABecLap::compGrad (int amrlev, const Array<MultiFab*,AMREX_SPACEDIM>& grad,
                       MultiFab& sol, Location grad_loc) const
{
    BL_PROFILE("MLEBABecLap::compGrad()");

    const int ncomp = getNComp();
    const int compute_grad_at_centroid = (Location::FaceCentroid == grad_loc) ? 1 : 0;
    const int mglev = 0;
    applyBC(amrlev, mglev, sol, BCMode::Inhomogeneous, StateMode::Solution,
            m_bndry_sol[amrlev].get());

    AMREX_D_TERM(const Real dxi = m_geom[amrlev][mglev].InvCellSize(0);,
                 const Real dyi = m_geom[amrlev][mglev].InvCellSize(1);,
                 const Real dzi = m_geom[amrlev][mglev].InvCellSize(2););
    const iMultiFab& ccmask = m_cc_mask[amrlev][mglev];

    const auto *factory = dynamic_cast<EBFArrayBoxFactory const*>(m_factory[amrlev][mglev].get());
    const FabArray<EBCellFlagFab>* flags = (factory) ? &(factory->getMultiEBCellFlagFab()) : nullptr;
    auto area = (factory) ? factory->getAreaFrac() :
        Array<const MultiCutFab*, AMREX_SPACEDIM>{AMREX_D_DECL(nullptr, nullptr, nullptr)};
    auto fcent = (factory) ? factory->getFaceCent():
        Array<const MultiCutFab*, AMREX_SPACEDIM>{AMREX_D_DECL(nullptr, nullptr, nullptr)};

    MFItInfo mfi_info;
    if (Gpu::notInLaunchRegion()) { mfi_info.EnableTiling().SetDynamic(true); }
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(sol, mfi_info); mfi.isValid(); ++mfi)
    {
        const Box& box = mfi.tilebox();
        auto fabtyp = (flags) ? (*flags)[mfi].getType(box) :FabType::regular;
        AMREX_D_TERM(Box const& fbx = mfi.nodaltilebox(0);,
                     Box const& fby = mfi.nodaltilebox(1);,
                     Box const& fbz = mfi.nodaltilebox(2););
        AMREX_D_TERM(const auto& gx = grad[0]->array(mfi);,
                     const auto& gy = grad[1]->array(mfi);,
                     const auto& gz = grad[2]->array(mfi););
        const auto& s = sol.const_array(mfi);
        if (fabtyp == FabType::covered) {
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D(fbx, ncomp, i, j, k, n,
            {
                gx(i,j,k,n) = 0.0;
            });
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D(fby, ncomp, i, j, k, n,
            {
                gy(i,j,k,n) = 0.0;
            });
#if (AMREX_SPACEDIM == 3)
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D(fbz, ncomp, i, j, k, n,
            {
                gz(i,j,k,n) = 0.0;
            });
#endif
        } else if(fabtyp == FabType::regular) {
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( fbx, ncomp, i, j, k, n,
            {
                gx(i,j,k,n) = dxi*(s(i,j,k,n) - s(i-1,j,k,n));
            });
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( fby, ncomp, i, j, k, n,
            {
                gy(i,j,k,n) = dyi*(s(i,j,k,n) - s(i,j-1,k,n));
            });
#if (AMREX_SPACEDIM == 3)
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( fbz, ncomp, i, j, k, n,
            {
                gz(i,j,k,n) = dzi*(s(i,j,k,n) - s(i,j,k-1,n));
            });
#endif
        } else if (compute_grad_at_centroid) {
            AMREX_D_TERM(Array4<Real const> const& apx = area[0]->const_array(mfi);,
                         Array4<Real const> const& apy = area[1]->const_array(mfi);,
                         Array4<Real const> const& apz = area[2]->const_array(mfi););
            AMREX_D_TERM(Array4<Real const> const& fcx = fcent[0]->const_array(mfi);,
                         Array4<Real const> const& fcy = fcent[1]->const_array(mfi);,
                         Array4<Real const> const& fcz = fcent[2]->const_array(mfi););
            Array4<int const> const& msk = ccmask.const_array(mfi);

            bool phi_on_centroid = (m_phi_loc == Location::CellCentroid);

            if (phi_on_centroid) { amrex::Abort("phi_on_centroid is still a WIP"); }

            AMREX_LAUNCH_HOST_DEVICE_LAMBDA_DIM (
                fbx, txbx,
                {
                    mlebabeclap_grad_x(txbx, gx, s, apx, fcx, msk, dxi, ncomp, phi_on_centroid);
                }
                , fby, tybx,
                {
                    mlebabeclap_grad_y(tybx, gy, s, apy, fcy, msk, dyi, ncomp, phi_on_centroid);
                }
                , fbz, tzbx,
                {
                    mlebabeclap_grad_z(tzbx, gz, s, apz, fcz, msk, dzi, ncomp, phi_on_centroid);
                }
            );
        } else {

            AMREX_D_TERM(Array4<Real const> const& ax = area[0]->const_array(mfi);,
                         Array4<Real const> const& ay = area[1]->const_array(mfi);,
                         Array4<Real const> const& az = area[2]->const_array(mfi););

            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_phi_loc == Location::CellCenter,
             "If computing the gradient at face centers we assume phi at cell centers");

            AMREX_LAUNCH_HOST_DEVICE_LAMBDA_DIM (
                fbx, txbx,
                {
                    mlebabeclap_grad_x_0(txbx, gx, s, ax, dxi, ncomp);
                }
                , fby, tybx,
                {
                    mlebabeclap_grad_y_0(tybx, gy, s, ay, dyi, ncomp);
                }
                , fbz, tzbx,
                {
                    mlebabeclap_grad_z_0(tzbx, gz, s, az, dzi, ncomp);
                }
            );
        }
    }

    addInhomogNeumannFlux(amrlev, grad, sol, false);
}

void
MLEBABecLap::normalize (int amrlev, int mglev, MultiFab& mf) const
{
    const MultiFab& acoef = m_a_coeffs[amrlev][mglev];
    AMREX_D_TERM(const MultiFab& bxcoef = m_b_coeffs[amrlev][mglev][0];,
                 const MultiFab& bycoef = m_b_coeffs[amrlev][mglev][1];,
                 const MultiFab& bzcoef = m_b_coeffs[amrlev][mglev][2];);
    const iMultiFab& ccmask = m_cc_mask[amrlev][mglev];

    const auto dxinvarray = m_geom[amrlev][mglev].InvCellSizeArray();
    AMREX_D_TERM(Real dhx = m_b_scalar*dxinvarray[0]*dxinvarray[0];,
                 Real dhy = m_b_scalar*dxinvarray[1]*dxinvarray[1];,
                 Real dhz = m_b_scalar*dxinvarray[2]*dxinvarray[2];);
    const auto dxarray = m_geom[amrlev][mglev].CellSizeArray();
#if (AMREX_SPACEDIM == 2)
    const Real dh = m_b_scalar*AMREX_D_TERM(dxinvarray[0], *dxinvarray[1], *dxinvarray[2]);
#endif
    const auto *factory = dynamic_cast<EBFArrayBoxFactory const*>(m_factory[amrlev][mglev].get());
    const FabArray<EBCellFlagFab>* flags = (factory) ? &(factory->getMultiEBCellFlagFab()) : nullptr;
    const MultiFab* vfrac = (factory) ? &(factory->getVolFrac()) : nullptr;
    auto area = (factory) ? factory->getAreaFrac()
        : Array<const MultiCutFab*,AMREX_SPACEDIM>{AMREX_D_DECL(nullptr,nullptr,nullptr)};
    auto fcent = (factory) ? factory->getFaceCent()
        : Array<const MultiCutFab*,AMREX_SPACEDIM>{AMREX_D_DECL(nullptr,nullptr,nullptr)};
    const MultiCutFab* barea = (factory) ? &(factory->getBndryArea()) : nullptr;
    const MultiCutFab* bcent = (factory) ? &(factory->getBndryCent()) : nullptr;

    bool is_eb_dirichlet =  isEBDirichlet();

    Array4<Real const> foo;

    const Real ascalar = m_a_scalar;
    const Real bscalar = m_b_scalar;
    const int ncomp = getNComp();

    MFItInfo mfi_info;
    if (Gpu::notInLaunchRegion()) { mfi_info.EnableTiling(); }
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(mf, mfi_info); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        Array4<Real> const& fab = mf.array(mfi);
        Array4<Real const> const& afab = acoef.const_array(mfi);
        AMREX_D_TERM(Array4<Real const> const& bxfab = bxcoef.const_array(mfi);,
                     Array4<Real const> const& byfab = bycoef.const_array(mfi);,
                     Array4<Real const> const& bzfab = bzcoef.const_array(mfi););

        auto fabtyp = (flags) ? (*flags)[mfi].getType(bx) : FabType::regular;

        if (fabtyp == FabType::regular)
        {
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D(bx, ncomp, i, j, k, n,
            {
                mlabeclap_normalize(i,j,k,n, fab, afab, AMREX_D_DECL(bxfab, byfab, bzfab),
                                    dxinvarray, ascalar, bscalar);
            });
        }
        else if (fabtyp == FabType::singlevalued)
        {
            Array4<Real const> const& bebfab
                = (is_eb_dirichlet) ? m_eb_b_coeffs[amrlev][mglev]->const_array(mfi) : foo;
            Array4<int const> const& ccmfab = ccmask.const_array(mfi);
            Array4<EBCellFlag const> const& flagfab = flags->const_array(mfi);
            Array4<Real const> const& vfracfab = vfrac->const_array(mfi);
            AMREX_D_TERM(Array4<Real const> const& apxfab = area[0]->const_array(mfi);,
                         Array4<Real const> const& apyfab = area[1]->const_array(mfi);,
                         Array4<Real const> const& apzfab = area[2]->const_array(mfi););
            AMREX_D_TERM(Array4<Real const> const& fcxfab = fcent[0]->const_array(mfi);,
                         Array4<Real const> const& fcyfab = fcent[1]->const_array(mfi);,
                         Array4<Real const> const& fczfab = fcent[2]->const_array(mfi););
            Array4<Real const> const& bafab = barea->const_array(mfi);
            Array4<Real const> const& bcfab = bcent->const_array(mfi);

            bool beta_on_centroid = (m_beta_loc == Location::FaceCentroid);

            AMREX_LAUNCH_HOST_DEVICE_LAMBDA ( bx, tbx,
            {
                mlebabeclap_normalize(tbx, fab, ascalar, afab,
                                      AMREX_D_DECL(dhx, dhy, dhz),
                                      AMREX_2D_ONLY_ARGS(dh) dxarray,
                                      AMREX_D_DECL(bxfab, byfab, bzfab),
                                      ccmfab, flagfab, vfracfab,
                                      AMREX_D_DECL(apxfab,apyfab,apzfab),
                                      AMREX_D_DECL(fcxfab,fcyfab,fczfab),
                                      bafab, bcfab, bebfab, is_eb_dirichlet,
                                      beta_on_centroid, ncomp);
            });
        }
    }
}

void
MLEBABecLap::restriction (int amrlev, int cmglev, MultiFab& crse, MultiFab& fine) const
{
    IntVect ratio = (amrlev > 0) ? IntVect(mg_coarsen_ratio) : mg_coarsen_ratio_vec[cmglev-1];
    const int ncomp = getNComp();
    amrex::EB_average_down(fine, crse, 0, ncomp, ratio);
}

void
MLEBABecLap::interpolation (int amrlev, int fmglev, MultiFab& fine, const MultiFab& crse) const
{
    BL_PROFILE("MLEBABecLap::interpolation()");

    const auto *factory = dynamic_cast<EBFArrayBoxFactory const*>(m_factory[amrlev][fmglev].get());
    const FabArray<EBCellFlagFab>* flags = (factory) ? &(factory->getMultiEBCellFlagFab()) : nullptr;

    const int ncomp = getNComp();

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(fine,TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        auto fabtyp = (flags) ? (*flags)[mfi].getType(bx) : FabType::regular;

        Array4<Real const> const& cfab = crse.const_array(mfi);
        Array4<Real> const& ffab = fine.array(mfi);

        if (fabtyp == FabType::regular)
        {
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( bx, ncomp, i, j, k, n,
            {
                int ic = amrex::coarsen(i,2);
                int jc = amrex::coarsen(j,2);
                int kc = amrex::coarsen(k,2);
                ffab(i,j,k,n) += cfab(ic,jc,kc,n);
            });
        }
        else if (fabtyp == FabType::singlevalued)
        {
            Array4<EBCellFlag const> const& flg = flags->const_array(mfi);
            AMREX_HOST_DEVICE_PARALLEL_FOR_4D ( bx, ncomp, i, j, k, n,
            {
                if (!flg(i,j,k).isCovered()) {
                    int ic = amrex::coarsen(i,2);
                    int jc = amrex::coarsen(j,2);
                    int kc = amrex::coarsen(k,2);
                    ffab(i,j,k,n) += cfab(ic,jc,kc,n);
                }
            });
        }
    }
}

void
MLEBABecLap::averageDownSolutionRHS (int camrlev, MultiFab& crse_sol, MultiFab& crse_rhs,
                                     const MultiFab& fine_sol, const MultiFab& fine_rhs)
{
    const auto amrrr = AMRRefRatio(camrlev);
    const int ncomp = getNComp();
    amrex::EB_average_down(fine_sol, crse_sol, 0, ncomp, amrrr);
    amrex::EB_average_down(fine_rhs, crse_rhs, 0, ncomp, amrrr);
}

void
MLEBABecLap::applyBC (int amrlev, int mglev, MultiFab& in, BCMode bc_mode, StateMode s_mode,
                      const MLMGBndry* bndry, bool skip_fillboundary) const
{
    BL_PROFILE("MLEBABecLap::applyBC()");

    // No coarsened boundary values, cannot apply inhomog at mglev>0.
    BL_ASSERT(mglev == 0 || bc_mode == BCMode::Homogeneous);
    BL_ASSERT(bndry != nullptr || bc_mode == BCMode::Homogeneous);

    const int ncomp = getNComp();
    if (!skip_fillboundary) {
        const int cross = false;
        in.FillBoundary(0, ncomp, m_geom[amrlev][mglev].periodicity(),cross);
    }

    int m_is_inhomog = bc_mode == BCMode::Inhomogeneous;
    int flagbc = m_is_inhomog;
    m_is_eb_inhomog = s_mode == StateMode::Solution;
    const int imaxorder = maxorder;
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(imaxorder <= 4, "MLEBABecLap::applyBC: maxorder too high");

    const Real dxi = m_geom[amrlev][mglev].InvCellSize(0);
    const Real dyi = (AMREX_SPACEDIM >= 2) ? m_geom[amrlev][mglev].InvCellSize(1) : Real(1.0);
    const Real dzi = (AMREX_SPACEDIM == 3) ? m_geom[amrlev][mglev].InvCellSize(2) : Real(1.0);

    const auto& maskvals = m_maskvals[amrlev][mglev];
    const auto& bcondloc = *m_bcondloc[amrlev][mglev];

    const auto& ccmask = m_cc_mask[amrlev][mglev];

    const auto *factory = dynamic_cast<EBFArrayBoxFactory const*>(m_factory[amrlev][mglev].get());
    const FabArray<EBCellFlagFab>* flags = (factory) ? &(factory->getMultiEBCellFlagFab()) : nullptr;
    auto area = (factory) ? factory->getAreaFrac()
        : Array<const MultiCutFab*,AMREX_SPACEDIM>{AMREX_D_DECL(nullptr,nullptr,nullptr)};

    FArrayBox foofab(Box::TheUnitBox(),ncomp);
    const auto& foo = foofab.array();
#ifdef AMREX_USE_GPU
    bool skip_loop = false;
    Vector<MLMGABCEBTag<RT>> ebtags;
    bool run_on_gpu = Gpu::inLaunchRegion();
    if (run_on_gpu && m_eb_bc_tags[amrlev][mglev].is_defined()) {
        skip_loop = true;
    }
    if (!skip_loop) {
    ebtags.reserve(in.local_size() * 2 * AMREX_SPACEDIM*ncomp);
#endif
    MFItInfo mfi_info;
    if (Gpu::notInLaunchRegion()) { mfi_info.SetDynamic(true); }
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(in, mfi_info); mfi.isValid(); ++mfi)
    {
        const Box& vbx   = mfi.validbox();
        const auto& iofab = in.array(mfi);

        const int local_index = mfi.LocalIndex();
        amrex::ignore_unused(local_index);

        auto fabtyp = (flags) ? (*flags)[mfi].getType(vbx) : FabType::regular;
        if (fabtyp != FabType::covered)
        {
            const auto & bdlv = bcondloc.bndryLocs(mfi);
            const auto & bdcv = bcondloc.bndryConds(mfi);

            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim)
            {
                const Orientation olo(idim,Orientation::low);
                const Orientation ohi(idim,Orientation::high);
                Box blo = amrex::adjCellLo(vbx, idim);
                Box bhi = amrex::adjCellHi(vbx, idim);
                if (fabtyp != FabType::regular) {
                    blo.grow(IntVect(1)-IntVect::TheDimensionVector(idim));
                    bhi.grow(IntVect(1)-IntVect::TheDimensionVector(idim));
                }
                const int blen = vbx.length(idim);
                const auto& mlo = maskvals[olo].array(mfi);
                const auto& mhi = maskvals[ohi].array(mfi);
                const auto& bvlo = (bndry != nullptr) ? bndry->bndryValues(olo).array(mfi) : foo;
                const auto& bvhi = (bndry != nullptr) ? bndry->bndryValues(ohi).array(mfi) : foo;
                for (int icomp = 0; icomp < ncomp; ++icomp) {
                    const BoundCond bctlo = bdcv[icomp][olo];
                    const BoundCond bcthi = bdcv[icomp][ohi];
                    const Real bcllo = bdlv[icomp][olo];
                    const Real bclhi = bdlv[icomp][ohi];
                    if (fabtyp == FabType::regular)
                    {
                        if (idim == 0) {
#ifdef AMREX_USE_GPU
                            if (run_on_gpu) {
                                ebtags.emplace_back(MLMGABCEBTag<RT>{
                                    mlo, foo,
                                    bcllo, blo, bctlo, blen,
                                    icomp, 0, 0, 0, local_index
                                });
                                ebtags.emplace_back(MLMGABCEBTag<RT>{
                                    mhi, foo,
                                    bclhi, bhi, bcthi, blen,
                                    icomp, 0, 0,1, local_index
                                });
                            } else
#endif
                            {
                                mllinop_apply_bc_x(0, blo, blen, iofab, mlo,
                                                   bctlo, bcllo, bvlo,
                                                   imaxorder, dxi, flagbc, icomp);
                                mllinop_apply_bc_x(1, bhi, blen, iofab, mhi,
                                                   bcthi, bclhi, bvhi,
                                                   imaxorder, dxi, flagbc, icomp);
                            }
                       } else if (idim == 1) {
#ifdef AMREX_USE_GPU
                            if (run_on_gpu) {
                                ebtags.emplace_back(MLMGABCEBTag<RT>{
                                    mlo, foo,
                                    bcllo, blo, bctlo, blen,
                                    icomp,1, 0, 0, local_index
                                });
                                ebtags.emplace_back(MLMGABCEBTag<RT>{
                                    mhi, foo,
                                    bclhi, bhi, bcthi, blen,
                                    icomp, 1, 0,1, local_index
                                });
                            } else
#endif
                            {
                                mllinop_apply_bc_y(0, blo, blen, iofab, mlo,
                                                   bctlo, bcllo, bvlo,
                                                   imaxorder, dyi, flagbc, icomp);
                                mllinop_apply_bc_y(1, bhi, blen, iofab, mhi,
                                                   bcthi, bclhi, bvhi,
                                                   imaxorder, dyi, flagbc, icomp);
                            }
                       } else {
#ifdef AMREX_USE_GPU
                            if (run_on_gpu) {
                                ebtags.emplace_back(MLMGABCEBTag<RT>{
                                    mlo, foo,
                                    bcllo, blo, bctlo, blen,
                                    icomp, 2, 0, 0, local_index
                                });
                                ebtags.emplace_back(MLMGABCEBTag<RT>{
                                    mhi, foo,
                                    bclhi, bhi, bcthi, blen,
                                    icomp, 2, 0,1, local_index
                                });
                            } else
#endif
                            {
                                mllinop_apply_bc_z(0, blo, blen, iofab, mlo,
                                                   bctlo, bcllo, bvlo,
                                                   imaxorder, dzi, flagbc, icomp);
                                mllinop_apply_bc_z(1, bhi, blen, iofab, mhi,
                                                   bcthi, bclhi, bvhi,
                                                   imaxorder, dzi, flagbc, icomp);
                            }
                        }
                    }
                    else // irregular
                    {
                        const auto& ap = area[idim]->const_array(mfi);
                        const auto& mask = ccmask.const_array(mfi);
                        if (idim == 0) {
#ifdef AMREX_USE_GPU
                            if (run_on_gpu) {
                                ebtags.emplace_back(MLMGABCEBTag<RT>{
                                    mask, ap,
                                    bcllo, blo, bctlo, blen,
                                    icomp, 0, 1, 0, local_index
                                });
                                ebtags.emplace_back(MLMGABCEBTag<RT>{
                                    mask, ap,
                                    bclhi, bhi, bcthi, blen,
                                    icomp, 0, 1, 1, local_index
                                });
                            } else
#endif
                            {
                                mlebabeclap_apply_bc_x(0, blo, blen, iofab, mask, ap,
                                                       bctlo, bcllo, bvlo,
                                                       imaxorder, dxi, flagbc, icomp);
                                mlebabeclap_apply_bc_x(1, bhi, blen, iofab, mask, ap,
                                                       bcthi, bclhi, bvhi,
                                                       imaxorder, dxi, flagbc, icomp);
                            }
                       } else if (idim == 1) {
#ifdef AMREX_USE_GPU
                            if (run_on_gpu) {
                                ebtags.emplace_back(MLMGABCEBTag<RT>{
                                    mask, ap,
                                    bcllo, blo, bctlo, blen,
                                    icomp, 1, 1, 0, local_index
                                });
                                ebtags.emplace_back(MLMGABCEBTag<RT>{
                                    mask, ap,
                                    bclhi, bhi, bcthi, blen,
                                    icomp, 1, 1, 1, local_index
                                });
                            } else
#endif
                            {
                                mlebabeclap_apply_bc_y(0, blo, blen, iofab, mask, ap,
                                                       bctlo, bcllo, bvlo,
                                                       imaxorder, dyi, flagbc, icomp);
                                mlebabeclap_apply_bc_y(1, bhi, blen, iofab, mask, ap,
                                                       bcthi, bclhi, bvhi,
                                                       imaxorder, dyi, flagbc, icomp);
                            }
                       } else {
#ifdef AMREX_USE_GPU
                            if (run_on_gpu) {
                                ebtags.emplace_back(MLMGABCEBTag<RT>{
                                    mask, ap,
                                    bcllo, blo, bctlo, blen,
                                    icomp, 2, 1, 0, local_index
                                });
                                ebtags.emplace_back(MLMGABCEBTag<RT>{
                                    mask, ap,
                                    bclhi, bhi, bcthi, blen,
                                    icomp, 2, 1, 1, local_index
                                });
                            } else
#endif
                            {
                                mlebabeclap_apply_bc_z(0, blo, blen, iofab, mask, ap,
                                                       bctlo, bcllo, bvlo,
                                                       imaxorder, dzi, flagbc, icomp);
                                mlebabeclap_apply_bc_z(1, bhi, blen, iofab, mask, ap,
                                                       bcthi, bclhi, bvhi,
                                                       imaxorder, dzi, flagbc, icomp);
                            }
                       }
                    }
                }
            }
        }
    }

#ifdef AMREX_USE_GPU
    }  // end of if (!skip_loop)
#endif

#ifdef AMREX_USE_GPU
    if (!run_on_gpu) { return; }
    if (!m_eb_bc_tags[amrlev][mglev].is_defined()) {
        // Cache the ebtags for next time
        m_eb_bc_tags[amrlev][mglev].define(ebtags);
    }
    MultiArray4<Real const> foo_ma;
    Array<MultiArray4<Real const>, 2*AMREX_SPACEDIM> bndry_arrays;
    for (OrientationIter oit; oit; ++oit) {
        const Orientation ori = oit();
        bndry_arrays[ori] = (bndry != nullptr) ?
            bndry->bndryValues(ori).arrays() : foo_ma;
    }
    auto inma = in.arrays();
    amrex::ParallelFor(
        m_eb_bc_tags[amrlev][mglev], [=] AMREX_GPU_DEVICE (int i, int j, int k, MLMGABCEBTag<RT> const& tag) noexcept
        {
            if (tag.is_eb == 0) {
                if (tag.dir == 0) {
                    mllinop_apply_bc_x(tag.side, i, j, k, tag.blen, inma[tag.local_index],
                        tag.mask, tag.bctype, tag.bcloc,
                        bndry_arrays[Orientation(0, static_cast<Orientation::Side>(tag.side))][tag.local_index],
                        imaxorder, dxi, flagbc, tag.comp);
                } else if (tag.dir == 1) {
                    mllinop_apply_bc_y(tag.side, i, j, k, tag.blen, inma[tag.local_index],
                        tag.mask, tag.bctype, tag.bcloc,
                        bndry_arrays[Orientation(1, static_cast<Orientation::Side>(tag.side))][tag.local_index],
                        imaxorder, dyi, flagbc, tag.comp);
                }
#if (AMREX_SPACEDIM == 3)
                else if (tag.dir == 2) {
                    mllinop_apply_bc_z(tag.side, i, j, k, tag.blen, inma[tag.local_index],
                        tag.mask, tag.bctype, tag.bcloc,
                        bndry_arrays[Orientation(2, static_cast<Orientation::Side>(tag.side))][tag.local_index],
                        imaxorder, dzi, flagbc,
                        tag.comp);
                }
#endif
            } else {
                if (tag.dir == 0) {
                    mlebabeclap_apply_bc_x(tag.side, i, j, k, tag.blen, inma[tag.local_index], tag.mask, tag.area,
                        tag.bctype, tag.bcloc,
                        bndry_arrays[Orientation(0, static_cast<Orientation::Side>(tag.side))][tag.local_index],
                        imaxorder, dxi, flagbc, tag.comp);
                } else if (tag.dir == 1) {
                    mlebabeclap_apply_bc_y(tag.side, i, j, k, tag.blen, inma[tag.local_index], tag.mask, tag.area,
                        tag.bctype, tag.bcloc,
                        bndry_arrays[Orientation(1, static_cast<Orientation::Side>(tag.side))][tag.local_index],
                        imaxorder, dyi, flagbc, tag.comp);
                }
#if (AMREX_SPACEDIM == 3)
                else if (tag.dir == 2) {
                    mlebabeclap_apply_bc_z(tag.side, i, j, k, tag.blen, inma[tag.local_index], tag.mask, tag.area,
                        tag.bctype, tag.bcloc,
                        bndry_arrays[Orientation(2, static_cast<Orientation::Side>(tag.side))][tag.local_index],
                        imaxorder, dzi, flagbc, tag.comp);
                }
#endif
            }
        }
    );
#endif
}

void
MLEBABecLap::apply (int amrlev, int mglev, MultiFab& out, MultiFab& in, BCMode bc_mode,
                    StateMode s_mode, const MLMGBndry* bndry) const
{
    BL_PROFILE("MLEBABecLap::apply()");
    applyBC(amrlev, mglev, in, bc_mode, s_mode, bndry);
    Fapply(amrlev, mglev, out, in);
}

void
MLEBABecLap::update ()
{
    if (MLCellABecLap::needsUpdate()) { MLCellABecLap::update(); }

    checkEBBC();

    applyRobinBCTermsCoeffs();

    averageDownCoeffs();
    averageDownEBPhi();

    computeSingular();

    m_needs_update = false;
}

void
MLEBABecLap::getEBFluxes (const Vector<MultiFab*>& a_flux, const Vector<MultiFab*>& a_sol) const
{
    BL_PROFILE("MLEBABecLap::getEBFluxes()");

    const int ncomp = getNComp();
    const int mglev = 0;
    const int namrlevs = NAMRLevels();
    const bool is_eb_dirichlet =  isEBDirichlet();
    const bool is_eb_inhomog_neumann = isEBInhomogNeumann();
    for (int amrlev = 0; amrlev < namrlevs; ++amrlev) {
        if (is_eb_inhomog_neumann) {
            // The flux is -b_EB * dphi/dn, which is given
            a_flux[amrlev]->setVal(0.0);
            MultiFab::Saxpy(*a_flux[amrlev], Real(-1.0), *m_eb_neumann_flux[amrlev],
                            0, 0, ncomp, 0);
        } else if (!is_eb_dirichlet) {
            a_flux[amrlev]->setVal(0.0); // Homogeneous Neumann
        } else {
            applyBC(amrlev, mglev, *a_sol[amrlev], BCMode::Inhomogeneous,
                    StateMode::Solution, m_bndry_sol[amrlev].get());

            const auto dxinvarr = m_geom[amrlev][mglev].InvCellSizeArray();

            const auto *factory = dynamic_cast<EBFArrayBoxFactory const*>(m_factory[amrlev][mglev].get());
            const FabArray<EBCellFlagFab>* flags = (factory) ? &(factory->getMultiEBCellFlagFab()) : nullptr;
            const MultiFab* vfrac = (factory) ? &(factory->getVolFrac()) : nullptr;
            auto area = (factory) ? factory->getAreaFrac()
                : Array<const MultiCutFab*,AMREX_SPACEDIM>{AMREX_D_DECL(nullptr,nullptr,nullptr)};

            const MultiCutFab* bcent = (factory) ? &(factory->getBndryCent()) : nullptr;

            const bool is_eb_inhomog = m_is_eb_inhomog;

            Array4<Real const> foo;

            MFItInfo mfi_info;
            if (Gpu::notInLaunchRegion()) { mfi_info.EnableTiling().SetDynamic(true); }
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
            for (MFIter mfi(*a_flux[amrlev], mfi_info); mfi.isValid(); ++mfi)
            {
                const Box& bx = mfi.tilebox();
                Array4<Real const> const& xfab = a_sol[amrlev]->const_array(mfi);
                Array4<Real> const& febfab = a_flux[amrlev]->array(mfi);

                auto fabtyp = (flags) ? (*flags)[mfi].getType(bx) : FabType::regular;

                if (fabtyp == FabType::covered || fabtyp == FabType::regular) {
                    AMREX_HOST_DEVICE_PARALLEL_FOR_4D( bx, ncomp, i, j, k, n,
                    {
                        febfab(i,j,k,n) = 0.0;
                    });
                } else {
                    Array4<EBCellFlag const> const& flagfab = flags->const_array(mfi);
                    Array4<Real const> const& vfracfab = vfrac->const_array(mfi);
                    AMREX_D_TERM(Array4<Real const> const& apxfab = area[0]->const_array(mfi);,
                                 Array4<Real const> const& apyfab = area[1]->const_array(mfi);,
                                 Array4<Real const> const& apzfab = area[2]->const_array(mfi););
                    Array4<Real const> const& bcfab = bcent->const_array(mfi);
                    // is_eb_dirichlet is true
                    Array4<Real const> const& bebfab = m_eb_b_coeffs[amrlev][mglev]->const_array(mfi);
                    Array4<Real const> const& phiebfab = (m_is_eb_inhomog)
                        ? m_eb_phi[amrlev]->const_array(mfi) : foo;

                    AMREX_HOST_DEVICE_FOR_4D ( bx, ncomp, i, j, k, n,
                    {
                        mlebabeclap_ebflux(i,j,k,n,febfab, xfab, flagfab, vfracfab,
                                           AMREX_D_DECL(apxfab,apyfab,apzfab),
                                           bcfab, bebfab, phiebfab,
                                           is_eb_inhomog, dxinvarr);
                    });
                }
            }
        }
    }
}

void
MLEBABecLap::applyRobinBCTermsCoeffs ()
{
    if (this->hasRobinBC()) {
        detail::applyRobinBCTermsCoeffs(*this);
    }
}

#if defined(AMREX_USE_HYPRE) && (AMREX_SPACEDIM > 1)
std::unique_ptr<Hypre>
MLEBABecLap::makeHypre (Hypre::Interface hypre_interface) const
{
    auto hypre_solver = MLCellABecLap::makeHypre(hypre_interface);
    auto* ijmatrix_solver = dynamic_cast<HypreABecLap3*>(hypre_solver.get());
    ijmatrix_solver->setEBDirichlet(m_eb_b_coeffs[0].back().get());
    return hypre_solver;
}
#endif

#if defined(AMREX_USE_PETSC) && (AMREX_SPACEDIM > 1)
std::unique_ptr<PETScABecLap>
MLEBABecLap::makePETSc () const
{
    auto petsc_solver = MLCellABecLap::makePETSc();
    petsc_solver->setEBDirichlet(m_eb_b_coeffs[0].back().get());
    return petsc_solver;
}
#endif


}
