#ifndef AMREX_ML_TENSOR_OP_H_
#define AMREX_ML_TENSOR_OP_H_
#include <AMReX_Config.H>

#include <AMReX_MLABecLaplacian.H>
#include <AMReX_Array.H>

// Feature macro: when defined, MLTensorOp::setMappingFactors exists and the
// cross-term (transpose and bulk) fluxes honour a diagonal mesh mapping.
#define AMREX_MLTENSOROP_HAS_MAPPING_FACTORS 1

namespace amrex {

/**
 * \file AMReX_MLTensorOp.H
 *
 * Cell-centered tensor operator ``alpha a v - beta div(tau)``.
 */

// Tensor solver for high Reynolds flows with small gradient in viscosity.
// The system it solves is
//
//   alpha a v - beta div dot tau = rhs
//
// where tau = eta [grad v + (grad v)^T] +  (kappa-(2/3)eta) (div v) I.
// Here eta and kappa are shear and bulk viscosity, and I is identity tensor.
//
// The user needs to provide `a` by `setACoeffs`, eta by `setShearViscosity`,
// and kappa by `setBulkViscosity`.  If `setBulkViscosity` is not called,
// kappa is set to zero.
//
// The scalars alpha and beta can be set with `setScalars(Real, Real)`.  If
// they are not set, their default value is 1.

/// \brief Tensor solver with shear/bulk viscosity inputs for high-Reynolds flows.
template <typename MF>
class MLTensorOpT
    : public MLABecLaplacianT<MF>
{
public:

    using FAB = typename MF::fab_type;
    using RT  = typename MF::value_type;
    using Location = typename MLLinOpT<MF>::Location;
    using BCMode = typename MLLinOpT<MF>::BCMode;
    using StateMode = typename MLLinOpT<MF>::StateMode;

    //! Construct an empty tensor operator; call define() before solving.
    MLTensorOpT ();
    /**
     * \brief Convenience constructor without overset masks (for cell-only domains).
     *
     * Internally calls define() with the provided metadata.
     */
    MLTensorOpT (const Vector<Geometry>& a_geom,
                const Vector<BoxArray>& a_grids,
                const Vector<DistributionMapping>& a_dmap,
                const LPInfo& a_info = LPInfo(),
                const Vector<FabFactory<FAB> const*>& a_factory = {});
    /**
     * \brief Convenience constructor that includes overset-mask support (1 = unknown, 0 = known).
     */
    MLTensorOpT (const Vector<Geometry>& a_geom,
                const Vector<BoxArray>& a_grids,
                const Vector<DistributionMapping>& a_dmap,
                const Vector<iMultiFab const*>& a_overset_mask, // 1: unknown, 0: known
                const LPInfo& a_info = LPInfo(),
                const Vector<FabFactory<FAB> const*>& a_factory = {});
    ~MLTensorOpT () override = default;

    MLTensorOpT (const MLTensorOpT&) = delete;
    MLTensorOpT (MLTensorOpT&&) = delete;
    MLTensorOpT& operator= (const MLTensorOpT&) = delete;
    MLTensorOpT& operator= (MLTensorOpT&&) = delete;

    /**
     * \brief Define the hierarchy for standard tensor solves.
     *
     * \param a_geom    Per-level geometries (fine to coarse).
     * \param a_grids   Per-level grids.
     * \param a_dmap    Distribution mappings.
     * \param a_info    Optional LPInfo overrides.
     * \param a_factory Optional FAB factories.
     */
    void define (const Vector<Geometry>& a_geom,
                 const Vector<BoxArray>& a_grids,
                 const Vector<DistributionMapping>& a_dmap,
                 const LPInfo& a_info = LPInfo(),
                 const Vector<FabFactory<FAB> const*>& a_factory = {});

    /**
     * \brief Define the hierarchy with overset masks (1 = unknown, 0 = known).
     *
     * \param a_geom         Per-level geometries.
     * \param a_grids        Per-level grids.
     * \param a_dmap         Distribution mappings.
     * \param a_overset_mask Overset masks per AMR level.
     * \param a_info         Optional LPInfo overrides.
     * \param a_factory      Optional FAB factories.
     */
    void define (const Vector<Geometry>& a_geom,
                 const Vector<BoxArray>& a_grids,
                 const Vector<DistributionMapping>& a_dmap,
                 const Vector<iMultiFab const*>& a_overset_mask,
                 const LPInfo& a_info = LPInfo(),
                 const Vector<FabFactory<FAB> const*>& a_factory = {});

    /**
     * \brief Provide shear viscosity `eta` as face-centered MultiFabs.
     *
     * \param amrlev AMR level receiving the data.
     * \param eta    Array of MultiFabs, one per spatial direction.
     */
    void setShearViscosity (int amrlev, const Array<MF const*,AMREX_SPACEDIM>& eta);
    /**
     * \brief Populate `eta` with a constant scalar.
     *
     * \param amrlev AMR level receiving the value.
     * \param eta    Scalar shear viscosity.
     */
    void setShearViscosity (int amrlev, RT eta);
    /**
     * \brief Provide bulk viscosity `kappa` as face-centered MultiFabs.
     *
     * \param amrlev AMR level receiving the data.
     * \param kappa  Array of MultiFabs, one per spatial direction.
     */
    void setBulkViscosity (int amrlev, const Array<MF const*,AMREX_SPACEDIM>& kappa) {
        setBulkViscosity<MF>(amrlev, kappa);
    }
    //! Same, for MultiFabs of another precision.
    template <FabArrayType AMF>
    requires (std::is_convertible_v<typename AMF::value_type, typename MF::value_type>)
    void setBulkViscosity (int amrlev, const Array<AMF const*,AMREX_SPACEDIM>& kappa);
    /**
     * \brief Populate `kappa` with a constant scalar.
     *
     * \param amrlev AMR level receiving the value.
     * \param kappa  Scalar bulk viscosity.
     */
    void setBulkViscosity (int amrlev, RT kappa);

    [[nodiscard]] int getNComp () const final { return AMREX_SPACEDIM; }

    [[nodiscard]] bool isCrossStencil () const final { return false; }
    [[nodiscard]] bool isTensorOp () const final { return true; }

    /**
     * \brief True if coefficients have changed since the last prepareForSolve().
     *
     * The operator may be reused for any number of solves as long as its
     * coefficients are left untouched.
     */
    [[nodiscard]] bool needsUpdate () const final {
        return (m_needs_update || MLABecLaplacianT<MF>::needsUpdate());
    }
    /**
     * \brief Not implemented for tensor operators.
     *
     * Changing viscosity or `a` coefficients after prepareForSolve() is not
     * supported; build a new operator instead.
     */
    void update () final {
        amrex::Abort("MLTensorOp: update TODO");
    }

    //! Assemble viscosity data/BC caches before solving.
    void prepareForSolve () final;
    [[nodiscard]] bool supportsMixedPrecision () const override {
        return typeid(*this) == typeid(MLTensorOpT<MF>);
    }
    [[nodiscard]] bool supportsNoGpuSync () const override {
        return typeid(*this) == typeid(MLTensorOpT<MF>);
    }

    [[nodiscard]] bool isSingular (int /*armlev*/) const final { return false; }
    [[nodiscard]] bool isBottomSingular () const final { return false; }

    /**
     * \brief Apply the tensor operator on AMR level \p amrlev / MG level \p mglev.
     *
     * \param amrlev AMR level targeted by the smoothing/apply stage.
     * \param mglev  Multigrid level within that AMR level.
     * \param out    Destination MultiFab receiving ``L(in)``.
     * \param in     Source MultiFab holding the field being operated on.
     * \param bc_mode Boundary-condition mode (homogeneous vs inhomogeneous).
     * \param s_mode  State mode (solution vs correction).
     * \param bndry  Optional boundary metadata supplied by MLMG.
     */
    void apply (int amrlev, int mglev, MF& out, MF& in, BCMode bc_mode,
                StateMode s_mode, const MLMGBndryT<MF>* bndry=nullptr) const final;

    //! Compute `resid = b - A(in)` without a separate pass for the subtraction.
    void applyResidual (int amrlev, int mglev, MF& resid, MF& in, const MF& b,
                        BCMode bc_mode, StateMode s_mode,
                        const MLMGBndryT<MF>* bndry=nullptr) const final;

    /**
     * \brief Smooth with the scalar smoother of MLABecLaplacian, which only
     * needs the face ghost cells.
     */
    void smooth (int amrlev, int mglev, MF& sol, const MF& rhs,
                 bool skip_fillboundary, int niter) const final;

    /**
     * \brief Assemble viscous fluxes on AMR level \p amrlev.
     *
     * \param amrlev Level whose fluxes are built.
     * \param fluxes Destination arrays (one per direction).
     * \param sol    Solution values defining the flux.
     * \param loc    Sampling location for the stencil (faces, centroids, etc.).
     */
    void compFlux (int amrlev, const Array<MF*,AMREX_SPACEDIM>& fluxes,
                   MF& sol, Location loc) const override;

    /**
     * \brief Compute velocity gradients (symmetrized) at the requested location.
     *
     * Not available with mapping factors (setMappingFactors): the gradients
     * would be plain Xi-derivatives with no factor applied, so the call
     * asserts.  Divide the Xi-derivatives by the factors in the caller.
     *
     * \param amrlev AMR level index.
     * \param fluxes Destination gradient MultiFabs per direction.
     * \param sol    Solution whose gradients are computed.
     * \param loc    Sampling location (cell/face center, centroid, etc.).
     */
    void compVelGrad (int amrlev, const Array<MF*,AMREX_SPACEDIM>& fluxes,
                      MF& sol, Location loc) const;

    void setBCoeffs (int amrlev, const Array<MF const*,AMREX_SPACEDIM>& beta) = delete;

    /**
     * \brief Declare a diagonal mesh mapping and supply its face factors.
     *
     * For a solver on a uniform computational grid carrying a diagonal,
     * axis-aligned mapping x_d = x_d(xi_d), the tensor operator is applied
     * in xi space.  The caller scales the face viscosity on face d by
     * J/fac_d^2 (and any bulk viscosity likewise), which makes the
     * normal-derivative part of the operator exact; the transpose and
     * bulk terms, which differentiate in the other directions, additionally
     * need the ratio fac_d/fac_j on face d for a derivative in direction j.
     * This call supplies fac_j, j = 0..AMREX_SPACEDIM-1, as the components of
     * face-centred MultiFabs, one per face direction, evaluated at the
     * faces; the cross-term kernels then apply the ratios.  The returned
     * L(u) is J times the physical tensor divergence.  Cross terms are only
     * evaluated on the finest MG level, so factors are needed per AMR level
     * only.
     *
     * \param amrlev AMR level.
     * \param fac    Array of face-centred MultiFabs (one per face direction),
     *               each with AMREX_SPACEDIM components holding the mapping
     *               factors dx_j/dxi_j at that face.
     */
    void setMappingFactors (int amrlev, const Array<MF const*,AMREX_SPACEDIM>& fac) {
        setMappingFactors<MF>(amrlev, fac);
    }
    //! Same, for MultiFabs of another precision.
    template <FabArrayType AMF>
    requires (std::is_convertible_v<typename AMF::value_type, typename MF::value_type>)
    void setMappingFactors (int amrlev, const Array<AMF const*,AMREX_SPACEDIM>& fac);

    //! True if setMappingFactors has been called for any AMR level.
    [[nodiscard]] bool isMapped () const noexcept { return m_use_mapped; }

    //! True if setMappingFactors has been called for AMR level amrlev.  The
    //! factors are per level: a level without them uses the unmapped kernels.
    [[nodiscard]] bool hasMappingFactors (int amrlev) const noexcept {
        return m_use_mapped && amrlev < static_cast<int>(m_mapfac.size())
            && m_mapfac[amrlev][0].isDefined();
    }

protected:

    bool m_has_kappa = false;
    Vector<Vector<Array<MF,AMREX_SPACEDIM> > > m_kappa;

    bool m_use_mapped = false;
    Vector<Array<MF,AMREX_SPACEDIM> > m_mapfac; // per AMR level, MG level 0

private:

    bool m_needs_update = true;

public: // for cuda

    /**
     * \brief Apply tensor-specific boundary conditions on (\p amrlev,\p mglev).
     *
     * \param amrlev AMR level index.
     * \param mglev  Multigrid level index.
     * \param vel    MultiFab updated in place with boundary values.
     * \param bc_mode Boundary-condition mode requested by MLMG.
     * \param s_mode  State mode (solution/correction).
     * \param bndry   Boundary metadata supplied by MLMG (may be null).
     */
    void applyBCTensor (int amrlev, int mglev, MF& vel,
                        BCMode bc_mode, StateMode s_mode, const MLMGBndryT<MF>* bndry
                        ) const;

    //! apply, followed by `out = b - out` in the cross-term pass if \p b is not null.
    void apply_doit (int amrlev, int mglev, MF& out, MF& in, const MF* b, BCMode bc_mode,
                     StateMode s_mode, const MLMGBndryT<MF>* bndry) const;
};

template <typename MF>
template <FabArrayType AMF>
requires (std::is_convertible_v<typename AMF::value_type, typename MF::value_type>)
void
MLTensorOpT<MF>::setBulkViscosity (int amrlev, const Array<AMF const*,AMREX_SPACEDIM>& kappa)
{
    [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
        m_kappa[amrlev][0][idim].LocalCopy(*kappa[idim], 0, 0, 1, IntVect(0));
    }
    m_has_kappa = true;
    m_needs_update = true;
    this->template spForward<MLTensorOpT>([&] (auto* sp) { sp->setBulkViscosity(amrlev, kappa); });
}

template <typename MF>
template <FabArrayType AMF>
requires (std::is_convertible_v<typename AMF::value_type, typename MF::value_type>)
void
MLTensorOpT<MF>::setMappingFactors (int amrlev, const Array<AMF const*,AMREX_SPACEDIM>& fac)
{
    [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};
    if (m_mapfac.empty()) { m_mapfac.resize(this->NAMRLevels()); }
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
        AMREX_ALWAYS_ASSERT(fac[idim]->nComp() >= AMREX_SPACEDIM);
        if (!m_mapfac[amrlev][idim].ok()) {
            m_mapfac[amrlev][idim].define
                (amrex::convert(this->m_grids[amrlev][0], IntVect::TheDimensionVector(idim)),
                 this->m_dmap[amrlev][0], AMREX_SPACEDIM, 0, MFInfo(), *this->m_factory[amrlev][0]);
        }
        m_mapfac[amrlev][idim].LocalCopy(*fac[idim], 0, 0, AMREX_SPACEDIM, IntVect(0));
    }
    m_use_mapped = true;
    m_needs_update = true;
    this->template spForward<MLTensorOpT>([&] (auto* sp) { sp->setMappingFactors(amrlev, fac); });
}

// Member functions are defined in the .cpp file.  Only these instantiations exist.
extern template class MLTensorOpT<MultiFab>;
#ifdef AMREX_MLMG_HAS_FLOAT
extern template class MLTensorOpT<fMultiFab>;
#endif

/// \ingroup amrex_solver_mlmg
using MLTensorOp = MLTensorOpT<MultiFab>;

}

#endif
