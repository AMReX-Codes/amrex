#ifndef AMREX_ML_ABECLAP_DRIFT_H_
#define AMREX_ML_ABECLAP_DRIFT_H_
#include <AMReX_Config.H>

#include <AMReX_MLABecLaplacian.H>
#include <AMReX_MLABecLap_Drift_K.H>

#include <algorithm>
#include <limits>

namespace amrex {

/**
 * \file AMReX_MLABecLapDrift.H
 *
 * Cell-centered multi-level operator for
 * ``A alpha phi - B div(beta grad phi) - C div(c phi)``, MLABecLaplacian with
 * an upwind drift term.
 */

/**
 * \ingroup amrex_solver_mlmg
 * \brief `(A \alpha - B \nabla \cdot \beta \nabla - C \nabla \cdot c) \phi = f`
 *
 * MLABecLaplacian with an upwind drift term: the flux through a face is c
 * times the cell value upwind of it; outside a Dirichlet or coarse/fine face,
 * the boundary or coarse value. Stable when C has the sign opposite to B's;
 * for drift-dominated problems, solve with GMRESMLMG. Not symmetric: bicgstab, the default,
 * is the bottom solver to use. c must not enter through a Neumann face.
 * With C = 0 (the default) it matches MLABecLaplacian; C != 0 needs
 * setDriftCoeffs on every AMR level. Mixed precision, overset masks and NSolve
 * are not supported. See the Linear Solvers chapter of the documentation for
 * the restrictions.
 */
template <typename MF>
class MLABecLapDriftT
    : public MLABecLaplacianT<MF>
{
public:

    using FAB = typename MF::fab_type;
    using RT  = typename MF::value_type;

    using Location  = typename MLLinOpT<MF>::Location;
    using BCMode    = typename MLLinOpT<MF>::BCMode;
    using StateMode = typename MLLinOpT<MF>::StateMode;

    MLABecLapDriftT () = default;
    MLABecLapDriftT (const Vector<Geometry>& a_geom,
                     const Vector<BoxArray>& a_grids,
                     const Vector<DistributionMapping>& a_dmap,
                     const LPInfo& a_info = LPInfo(),
                     const Vector<FabFactory<FAB> const*>& a_factory = {},
                     int a_ncomp = 1);

    ~MLABecLapDriftT () override = default;

    MLABecLapDriftT (const MLABecLapDriftT<MF>&) = delete;
    MLABecLapDriftT (MLABecLapDriftT<MF>&&) = delete;
    MLABecLapDriftT<MF>& operator= (const MLABecLapDriftT<MF>&) = delete;
    MLABecLapDriftT<MF>& operator= (MLABecLapDriftT<MF>&&) = delete;

    //! See MLABecLaplacianT::define. Like the scalars A and B, C is kept; the
    //! face velocities are removed, so call setDriftCoeffs again on every level.
    void define (const Vector<Geometry>& a_geom,
                 const Vector<BoxArray>& a_grids,
                 const Vector<DistributionMapping>& a_dmap,
                 const LPInfo& a_info = LPInfo(),
                 const Vector<FabFactory<FAB> const*>& a_factory = {},
                 int a_ncomp = 1);

    //! setScalars(a, b) of MLABecLaplacian: sets A and B and keeps C
    using MLABecLaplacianT<MF>::setScalars;

    //! Set the scalars A, B and C. C != 0 needs setDriftCoeffs; C = 0 turns
    //! the drift off.
    template <typename T1, typename T2, typename T3>
    requires (std::is_convertible_v<T1, typename MF::value_type> &&
              std::is_convertible_v<T2, typename MF::value_type> &&
              std::is_convertible_v<T3, typename MF::value_type>)
    void setScalars (T1 a, T2 b, T3 c) noexcept;

    /**
     * \brief Set the face velocities c of the drift term on AMR level
     * \p amrlev (call it on every level; see setScalars for C).
     *
     * \param amrlev AMR level.
     * \param c      Face velocities per direction, with one or getNComp()
     *               components.
     */
    template <FabArrayType AMF>
    requires (std::is_convertible_v<typename AMF::value_type, typename MF::value_type>)
    void setDriftCoeffs (int amrlev, const Array<AMF const*,AMREX_SPACEDIM>& c);

    //! Relaxation factor of the smoother of the operator with drift (default
    //! 1). 1.15, as MLABecLaplacian's 3D Gauss-Seidel, saves iterations only
    //! while the cell Peclet number stays small, and diverges beyond it.
    void setDriftRelaxation (RT omega) noexcept { m_drift_omega = omega; }

    //! Whether the operator has the drift term of setDriftCoeffs
    [[nodiscard]] bool hasDrift () const noexcept {
        return m_c_scalar != RT(0.0) && !m_c_coeffs.empty();
    }

    [[nodiscard]] bool needsUpdate () const override {
        return (hasDrift() && m_drift_needs_update) || MLABecLaplacianT<MF>::needsUpdate();
    }
    void update () override;
    void prepareForSolve () override;

    //! Whether the AlgMG solvers can be used: only without drift
    [[nodiscard]] bool supportsAlgMG () const override {
        return !hasDrift() && MLABecLaplacianT<MF>::supportsAlgMG();
    }
    [[nodiscard]] bool supportsNoGpuSync () const override {
        return typeid(*this) == typeid(MLABecLapDriftT<MF>);
    }
#if defined(AMREX_USE_HYPRE) && (AMREX_SPACEDIM > 1)
    [[nodiscard]] std::unique_ptr<Hypre> makeHypre (Hypre::Interface hypre_interface) const override {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!hasDrift(),
            "MLABecLapDrift: no hypre bottom solver with drift");
        return MLABecLaplacianT<MF>::makeHypre(hypre_interface);
    }
#endif
#if defined(AMREX_USE_PETSC) && (AMREX_SPACEDIM > 1)
    [[nodiscard]] std::unique_ptr<PETScABecLap> makePETSc () const override {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!hasDrift(),
            "MLABecLapDrift: no PETSc bottom solver with drift");
        return MLABecLaplacianT<MF>::makePETSc();
    }
#endif

    //! out = A in, with the boundary values of \p bndry for the drift
    //! through the boundary faces in inhomogeneous mode
    void apply (int amrlev, int mglev, MF& out, MF& in, BCMode bc_mode,
                StateMode s_mode, const MLMGBndryT<MF>* bndry=nullptr) const override;

    //! out = A in, homogeneous for the drift through the boundary faces (MLMG
    //! calls it through apply, which passes the boundary values)
    void Fapply (int amrlev, int mglev, MF& out, const MF& in) const override;

    //! out = A in on (\p amrlev, \p mglev) with the drift, with the boundary
    //! values of \p bndry (none for homogeneous). Public for its GPU lambda.
    void applyDrift (int amrlev, int mglev, MF& out, const MF& in,
                     MLMGBndryT<MF> const* bndry) const;
    void Fsmooth (int amrlev, int mglev, MF& sol, const MF& rhs, int redblack) const override;
    void normalize (int amrlev, int mglev, MF& mf) const override;

    using MLABecLaplacianT<MF>::FFlux;
    //! The fluxes of MLABecLaplacian plus the drift flux `-C c \phi_{upwind}`
    void FFlux (int amrlev, const MFIter& mfi,
                const Array<FAB*,AMREX_SPACEDIM>& flux,
                const FAB& sol, Location loc,
                int face_only=0) const override;

    /**
     * \brief The number of components whose drift crosses the boundary of
     * AMR level \p amrlev, that is the domain boundary (periodic faces
     * excluded) and the coarse/fine boundary. Velocities at round-off level
     * do not count. 0 without drift (C = 0). Call it after setDomainBC and
     * setDriftCoeffs.
     *
     * Aborts if the drift enters through a Neumann boundary.
     */
    [[nodiscard]] int boundaryDrift (int amrlev) const;

private:

    RT m_c_scalar = RT(0.0);
    //! Face velocities on every AMR and MG level, empty without setDriftCoeffs
    Vector<Vector<Array<MF,AMREX_SPACEDIM> > > m_c_coeffs;
    //! The AMR levels setDriftCoeffs has set
    Vector<int> m_c_set;
    RT m_drift_omega = RT(1.0);
    //! c changed since its last averaging down
    bool m_drift_needs_update = true;
    // For the host loops, per AMR and MG level and box: whether any ghost
    // cell across each face of the box is set by the boundary conditions,
    // that is, not covered by the boxes of the level. Rebuilt by every
    // updateDrift, since a define through MLABecLaplacian can change the
    // geometry without changing the grids.
    Vector<Vector<LayoutData<GpuArray<bool,2*AMREX_SPACEDIM>>>> m_has_bndry;

    void buildHasBndry ();

    //! Averaging down (when c changed) and singular flags of the drift; after
    //! the update of MLABecLaplacian
    void updateDrift ();

    //! The restrictions of the drift term
    void checkDrift () const;

    //! Whether m_c_coeffs is laid out on the grids of the operator, with its
    //! number of components. It may not be after a define through
    //! MLABecLaplacian, which does not reset it.
    [[nodiscard]] bool driftLayoutMatches () const;

    //! Whether the coarse/fine boundary of AMR level \p amrlev is Neumann:
    //! only on a level 0 that does not cover the domain; on the finer levels
    //! the ghost cells come from the coarse data
    [[nodiscard]] bool cfNeumann (int amrlev) const {
        return amrlev == 0 && this->m_needs_coarse_data_for_bc
            && this->m_coarse_fine_bc_type == LinOpBCType::Neumann;
    }

    //! The coefficients of the operator with drift on (\p amrlev, \p mglev)
    [[nodiscard]] MLABecLapDriftCoeffsMA<RT> driftArrays (int amrlev, int mglev) const;

    //! The boundary of the valid boxes on (\p amrlev, \p mglev), with the
    //! boundary values of \p bndry (none for homogeneous) and the relaxation
    //! coefficients if \p relax
    [[nodiscard]] MLABecLapDriftBndryMA<RT> driftBndry (int amrlev, int mglev,
                                                       MLMGBndryT<MF> const* bndry,
                                                       bool relax) const;

    //! driftBndry for the valid box of \p mfi, with has_bndry
    [[nodiscard]] MLABecLapDriftBndry<RT> driftBndry (int amrlev, int mglev,
                                                     MLMGBndryT<MF> const* bndry,
                                                     bool relax, MFIter const& mfi) const;

};

template <typename MF>
MLABecLapDriftT<MF>::MLABecLapDriftT (const Vector<Geometry>& a_geom,
                                      const Vector<BoxArray>& a_grids,
                                      const Vector<DistributionMapping>& a_dmap,
                                      const LPInfo& a_info,
                                      const Vector<FabFactory<FAB> const*>& a_factory,
                                      int a_ncomp)
{
    define(a_geom, a_grids, a_dmap, a_info, a_factory, a_ncomp);
}

template <typename MF>
void
MLABecLapDriftT<MF>::define (const Vector<Geometry>& a_geom,
                             const Vector<BoxArray>& a_grids,
                             const Vector<DistributionMapping>& a_dmap,
                             const LPInfo& a_info,
                             const Vector<FabFactory<FAB> const*>& a_factory,
                             int a_ncomp)
{
    MLABecLaplacianT<MF>::define(a_geom, a_grids, a_dmap, a_info, a_factory, a_ncomp);
    m_c_coeffs.clear();
    m_c_set.clear();
}

template <typename MF>
template <typename T1, typename T2, typename T3>
requires (std::is_convertible_v<T1, typename MF::value_type> &&
          std::is_convertible_v<T2, typename MF::value_type> &&
          std::is_convertible_v<T3, typename MF::value_type>)
void
MLABecLapDriftT<MF>::setScalars (T1 a, T2 b, T3 c) noexcept
{
    MLABecLaplacianT<MF>::setScalars(a, b);
    m_c_scalar = RT(c);
}

template <typename MF>
template <FabArrayType AMF>
requires (std::is_convertible_v<typename AMF::value_type, typename MF::value_type>)
void
MLABecLapDriftT<MF>::setDriftCoeffs (int amrlev, const Array<AMF const*,AMREX_SPACEDIM>& c)
{
    [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};
    const int ncomp = this->getNComp();
    if (!driftLayoutMatches()) {
        buildHasBndry();
        m_c_coeffs.clear();
        m_c_coeffs.resize(this->m_num_amr_levels);
        m_c_set.assign(this->m_num_amr_levels, 0);
        for (int alev = 0; alev < this->m_num_amr_levels; ++alev) {
            m_c_coeffs[alev].resize(this->m_num_mg_levels[alev]);
            for (int mglev = 0; mglev < this->m_num_mg_levels[alev]; ++mglev) {
                for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                    const BoxArray& ba = amrex::convert(this->m_grids[alev][mglev],
                                                        IntVect::TheDimensionVector(idim));
                    m_c_coeffs[alev][mglev][idim].define
                        (ba, this->m_dmap[alev][mglev], ncomp, 0, MFInfo(),
                         *(this->m_factory[alev][mglev]));
                    m_c_coeffs[alev][mglev][idim].setVal(RT(0.0));
                }
            }
        }
    }
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
        AMREX_ALWAYS_ASSERT(c[idim]->nComp() == 1 || c[idim]->nComp() == ncomp);
        if (c[idim]->nComp() == ncomp) {
            m_c_coeffs[amrlev][0][idim].LocalCopy(*c[idim], 0, 0, ncomp, IntVect(0));
        } else {
            for (int icomp = 0; icomp < ncomp; ++icomp) {
                m_c_coeffs[amrlev][0][idim].LocalCopy(*c[idim], 0, icomp, 1, IntVect(0));
            }
        }
#if (AMREX_SPACEDIM != 3)
        this->applyMetricTerm(amrlev, 0, m_c_coeffs[amrlev][0][idim]);
#endif
    }
    m_c_set[amrlev] = 1;
    m_drift_needs_update = true;
}

template <typename MF>
void
MLABecLapDriftT<MF>::update ()
{
    MLABecLaplacianT<MF>::update();
    updateDrift();
}

template <typename MF>
void
MLABecLapDriftT<MF>::prepareForSolve ()
{
    BL_PROFILE("MLABecLapDrift::prepareForSolve()");
    MLABecLaplacianT<MF>::prepareForSolve();
    updateDrift();
}

template <typename MF>
void
MLABecLapDriftT<MF>::updateDrift ()
{
    if (m_c_scalar == RT(0.0)) { return; }
    checkDrift();
    buildHasBndry();

    if (m_drift_needs_update) {
        // Average down as MLABecLaplacian does b: the MG levels of each AMR
        // level, then from the coarsest MG level of an AMR level to the next
        // AMR level
        for (int alev = this->m_num_amr_levels-1; alev >= 0; --alev) {
            auto& c = m_c_coeffs[alev];
            for (int mglev = 1; mglev < this->m_num_mg_levels[alev]; ++mglev) {
                // No semi-coarsening (checkDrift)
                amrex::average_down_faces(amrex::GetArrOfConstPtrs(c[mglev-1]),
                                          amrex::GetArrOfPtrs(c[mglev]),
                                          IntVect(this->mg_coarsen_ratio), 0);
            }
            if (alev > 0) {
                amrex::average_down_faces(amrex::GetArrOfConstPtrs(c.back()),
                                          amrex::GetArrOfPtrs(m_c_coeffs[alev-1].front()),
                                          IntVect(this->mg_coarsen_ratio),
                                          this->m_geom[alev-1][0]);
            }
        }
        m_drift_needs_update = false;
    }

    // The drift fluxes cancel in the sum over the domain, so the constants
    // stay in the left null space (the one the right-hand side must be
    // orthogonal to), unless the drift crosses the boundary of the level.
    // boundaryDrift also checks the Neumann faces.
    bool const domain_neumann = this->hasBC(LinOpBCType::Neumann);
    for (int alev = 0; alev < this->m_num_amr_levels; ++alev) {
        if (!this->m_is_singular[alev] && !domain_neumann && !cfNeumann(alev)) { continue; }
        int const ncross = boundaryDrift(alev);
        if (this->m_is_singular[alev]) {
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(ncross == 0 || ncross == this->getNComp(),
                "MLABecLapDrift: the drift of some components crosses the boundary and "
                "of others not, so the operator is singular for some components only");
            this->m_is_singular[alev] = (ncross == 0);
        }
    }
}

template <typename MF>
void
MLABecLapDriftT<MF>::checkDrift () const
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(driftLayoutMatches()
        && std::ranges::all_of(m_c_set, [] (int set) { return set != 0; }),
        "MLABecLapDrift: C != 0 needs setDriftCoeffs on every AMR level, after the "
        "last define");
    bool ok = !this->hasRobinBC() && !this->hasInhomogNeumannBC() && !this->hasHiddenDimension();
    for (int alev = 0; alev < this->m_num_amr_levels; ++alev) {
        ok = ok && (this->m_overset_mask[alev][0] == nullptr);
    }
    for (int mglev = 1; mglev < this->m_num_mg_levels[0]; ++mglev) {
        ok = ok && (this->mg_coarsen_ratio_vec[mglev-1] == this->mg_coarsen_ratio);
    }
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(ok,
        "MLABecLapDrift with drift: no semi-coarsening, hidden dimension, overset "
        "mask, Robin or inhomogeneous Neumann boundary conditions");
}

template <typename MF>
void
MLABecLapDriftT<MF>::buildHasBndry ()
{
    m_has_bndry.resize(this->m_num_amr_levels);
    for (int amrlev = 0; amrlev < this->m_num_amr_levels; ++amrlev) {
        m_has_bndry[amrlev].resize(this->m_num_mg_levels[amrlev]);
        for (int mglev = 0; mglev < this->m_num_mg_levels[amrlev]; ++mglev) {
            BoxArray const& ba = this->m_grids[amrlev][mglev];
            Geometry const& geom = this->m_geom[amrlev][mglev];
            Box const& domain = geom.Domain();
            auto& hb = m_has_bndry[amrlev][mglev];
            hb.define(ba, this->m_dmap[amrlev][mglev]);
            for (MFIter mfi(hb, MFItInfo().DisableDeviceSync()); mfi.isValid(); ++mfi) {
                Box const& vbx = mfi.validbox();
                for (OrientationIter oit; oit; ++oit) {
                    Orientation const ori = oit();
                    int const d = ori.coordDir();
                    Box gb = amrex::adjCell(vbx, ori);
                    bool outside = !domain.contains(gb);
                    if (outside && geom.isPeriodic(d)) {
                        gb.shift(d, ori.isLow() ? geom.period(d) : -geom.period(d));
                        outside = false;
                    }
                    hb[mfi][int(ori)] = outside || !ba.contains(gb, true);
                }
            }
        }
    }
}

template <typename MF>
bool
MLABecLapDriftT<MF>::driftLayoutMatches () const
{
    if (std::ssize(m_c_coeffs) != this->m_num_amr_levels) { return false; }
    for (int alev = 0; alev < this->m_num_amr_levels; ++alev) {
        if (std::ssize(m_c_coeffs[alev]) != this->m_num_mg_levels[alev]) { return false; }
        for (int mglev = 0; mglev < this->m_num_mg_levels[alev]; ++mglev) {
            // m_c_coeffs and MLABecLaplacian's coefficients are both made
            // from m_grids, so they share its BoxArray and DistributionMapping
            if (!isMFIterSafe(m_c_coeffs[alev][mglev][0], this->m_a_coeffs[alev][mglev])
                || m_c_coeffs[alev][mglev][0].nComp() != this->getNComp()) {
                return false;
            }
        }
    }
    return true;
}

template <typename MF>
MLABecLapDriftBndryMA<typename MF::value_type>
MLABecLapDriftT<MF>::driftBndry (int amrlev, int mglev, MLMGBndryT<MF> const* bndry,
                                 bool relax) const
{
    MLABecLapDriftBndryMA<RT> r;
    for (OrientationIter oit; oit; ++oit) {
        Orientation const ori = oit();
        int const cdir(ori);
        r.m[cdir] = this->m_maskvals[amrlev][mglev][ori].const_arrays();
        if (bndry) { r.bv[cdir] = bndry->bndryValues(ori).const_arrays(); }
        if (relax) { r.f[cdir] = this->m_undrrelxr[amrlev][mglev][ori].const_arrays(); }
    }
    return r;
}

template <typename MF>
MLABecLapDriftBndry<typename MF::value_type>
MLABecLapDriftT<MF>::driftBndry (int amrlev, int mglev, MLMGBndryT<MF> const* bndry,
                                 bool relax, MFIter const& mfi) const
{
    MLABecLapDriftBndry<RT> r;
    for (OrientationIter oit; oit; ++oit) {
        Orientation const ori = oit();
        int const cdir(ori);
        r.m[cdir] = this->m_maskvals[amrlev][mglev][ori].const_array(mfi);
        if (bndry) { r.bv[cdir] = bndry->bndryValues(ori)[mfi].const_array(); }
        if (relax) { r.f[cdir] = this->m_undrrelxr[amrlev][mglev][ori][mfi].const_array(); }
    }
    r.vbox = mfi.validbox();
    r.has_bndry = m_has_bndry[amrlev][mglev][mfi];
    return r;
}

template <typename MF>
MLABecLapDriftCoeffsMA<typename MF::value_type>
MLABecLapDriftT<MF>::driftArrays (int amrlev, int mglev) const
{
    MLABecLapDriftCoeffsMA<RT> r;
    r.a = this->m_a_coeffs[amrlev][mglev].const_arrays();
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
        r.b[idim] = this->m_b_coeffs[amrlev][mglev][idim].const_arrays();
        r.c[idim] = m_c_coeffs[amrlev][mglev][idim].const_arrays();
        r.dxinv[idim] = static_cast<RT>(this->m_geom[amrlev][mglev].InvCellSize(idim));
    }
    r.ascalar = this->m_a_scalar;
    r.bscalar = this->m_b_scalar;
    r.cscalar = m_c_scalar;
    return r;
}

template <typename MF>
void
MLABecLapDriftT<MF>::FFlux (int amrlev, const MFIter& mfi,
                            const Array<FAB*,AMREX_SPACEDIM>& flux,
                            const FAB& sol, Location loc, int face_only) const
{
    MLABecLaplacianT<MF>::FFlux(amrlev, mfi, flux, sol, loc, face_only);
    if (!hasDrift()) { return; }

    // Add the drift flux -C c phi_upwind on the same faces
    const int mglev = 0;
    const Box& box = mfi.tilebox();
    const int ncomp = this->getNComp();
    const RT cscalar = m_c_scalar;
    const auto& solarr = sol.const_array();
    // The boundary of the valid box, for the drift through its boundary faces.
    // The callers (compFlux, reflux) fill the ghost cells with the
    // inhomogeneous boundary conditions of m_bndry_sol.
    auto const bd = driftBndry(amrlev, mglev, this->m_bndry_sol[amrlev].get(), false, mfi);
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
        const auto& c = m_c_coeffs[amrlev][mglev][idim].const_array(mfi);
        const auto& f = flux[idim]->array();
        // face_only: the low faces, each with the high face blen cells up
        Box const fbx = face_only ? amrex::bdryLo(box, idim)
                                  : amrex::surroundingNodes(box, idim);
        IntVect const hi_shift = IntVect::TheDimensionVector(idim) * box.length(idim);
        ParallelFor(fbx, ncomp, [=] AMREX_GPU_DEVICE (int i, int j, int k, int n) noexcept
        {
            amrex::ignore_unused(j,k);
            IntVect const iv(AMREX_D_DECL(i,j,k));
            mlabeclap_flux_drift(iv, idim, n, f, solarr, c, bd, cscalar);
            if (face_only) {
                mlabeclap_flux_drift(iv+hi_shift, idim, n, f, solarr, c, bd, cscalar);
            }
        });
    }
}

template <typename MF>
void
MLABecLapDriftT<MF>::apply (int amrlev, int mglev, MF& out, MF& in, BCMode bc_mode,
                            StateMode s_mode, const MLMGBndryT<MF>* bndry) const
{
    if (!hasDrift()) {
        MLABecLaplacianT<MF>::apply(amrlev, mglev, out, in, bc_mode, s_mode, bndry);
        return;
    }
    this->applyBC(amrlev, mglev, in, bc_mode, s_mode, bndry);
    applyDrift(amrlev, mglev, out, in, (bc_mode == BCMode::Inhomogeneous) ? bndry : nullptr);
}

template <typename MF>
void
MLABecLapDriftT<MF>::Fapply (int amrlev, int mglev, MF& out, const MF& in) const
{
    if (!hasDrift()) {
        MLABecLaplacianT<MF>::Fapply(amrlev, mglev, out, in);
        return;
    }
    applyDrift(amrlev, mglev, out, in, nullptr);
}

template <typename MF>
void
MLABecLapDriftT<MF>::applyDrift (int amrlev, int mglev, MF& out, const MF& in,
                                 MLMGBndryT<MF> const* bndry) const
{
    BL_PROFILE("MLABecLapDrift::Fapply()");
    const int ncomp = this->getNComp();
#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion()) {
        const auto op = driftArrays(amrlev, mglev);
        const auto bd = driftBndry(amrlev, mglev, bndry, false);
        const auto& yma = out.arrays();
        const auto& xma = in.const_arrays();
        ParallelFor(out, IntVect(0), ncomp,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
        {
            mlabeclap_adotx_drift(i, j, k, n, yma[box_no], xma[box_no], op[box_no],
                                  bd(box_no, Box(op.a[box_no])));
        });
        if (!Gpu::inNoSyncRegion()) { Gpu::streamSynchronize(); }
        return;
    }
#endif
    const auto opma = driftArrays(amrlev, mglev);
#ifdef AMREX_USE_OMP
#pragma omp parallel
#endif
    for (MFIter mfi(out, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto op = opma[mfi.LocalIndex()];
        const auto bd = driftBndry(amrlev, mglev, bndry, false, mfi);
        const auto& y = out.array(mfi);
        const auto& x = in.const_array(mfi);
        // Every cell as if inside, with the ghost cells, then the drift
        // through the faces with boundary conditions
        Box const& tbx = mfi.tilebox();
        LoopConcurrentOnCpu(tbx, ncomp, [&] (int i, int j, int k, int n) noexcept
        {
            mlabeclap_adotx_drift_interior(i, j, k, n, y, x, op);
        });
        for (OrientationIter oit; oit; ++oit) {
            Orientation const ori = oit();
            int const cdir(ori);
            if (!bd.has_bndry[cdir]) { continue; }
            int const d = ori.coordDir();
            Box const fbx = amrex::makeSlab(bd.vbox, d, ori.isLow() ? bd.vbox.smallEnd(d)
                                                                    : bd.vbox.bigEnd(d)) & tbx;
            if (!fbx.ok()) { continue; }
            LoopOnCpu(fbx, ncomp, [&] (int i, int j, int k, int n) noexcept
            {
                mlabeclap_adotx_drift_bndry(cdir, i, j, k, n, y, x, op, bd);
            });
        }
    }
}

template <typename MF>
void
MLABecLapDriftT<MF>::Fsmooth (int amrlev, int mglev, MF& sol, const MF& rhs,
                              int redblack) const
{
    if (!hasDrift()) {
        MLABecLaplacianT<MF>::Fsmooth(amrlev, mglev, sol, rhs, redblack);
        return;
    }
    BL_PROFILE("MLABecLapDrift::Fsmooth()");
    MF Ax; // Jacobi only
    if (!this->m_use_gauss_seidel) {
        Ax.define(sol.boxArray(), sol.DistributionMap(), sol.nComp(), 0,
                  MFInfo().SetArena(The_Async_Arena()));
        Fapply(amrlev, mglev, Ax, sol);
    }

    // MLCellLinOp::smooth fills the ghost cells with homogeneous boundary
    // conditions, so the drift brings in nothing through the boundary faces
    // Jacobi takes 2/3 of the update, as without drift
    const RT omega = this->m_use_gauss_seidel ? m_drift_omega : RT(2.0/3.0)*m_drift_omega;
    // Averaging c down can cancel the outflow of a cell with a = 0 and beta = 0
    // on a coarser MG level, so a zero diagonal is checked on mglev 0 only
    const bool strict = (mglev == 0);
    const int ncomp = this->getNComp();
#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion()) {
        const auto op = driftArrays(amrlev, mglev);
        const auto bd = driftBndry(amrlev, mglev, nullptr, true);
        const auto& solma = sol.arrays();
        const auto& rhsma = rhs.const_arrays();
        MultiArray4<RT const> axma;
        if (!this->m_use_gauss_seidel) { axma = Ax.const_arrays(); }
        auto const relax = [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
        {
            mlabeclap_relax_drift(i, j, k, n, solma[box_no], rhsma[box_no],
                                  axma ? axma[box_no] : Array4<RT const>{}, op[box_no],
                                  bd(box_no, Box(op.a[box_no])), omega, strict);
        };
        if (this->m_use_gauss_seidel) {
            ParallelForRedBlack(sol, ncomp, redblack, relax);
        } else {
            ParallelFor(sol, IntVect(0), ncomp, relax);
        }
        if (!Gpu::inNoSyncRegion()) { Gpu::streamSynchronize(); }
        return;
    }
#endif
    const auto opma = driftArrays(amrlev, mglev);
#ifdef AMREX_USE_OMP
#pragma omp parallel
#endif
    for (MFIter mfi(sol, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto op = opma[mfi.LocalIndex()];
        const auto bd = driftBndry(amrlev, mglev, nullptr, true, mfi);
        const auto& phi = sol.array(mfi);
        const auto& r = rhs.const_array(mfi);
        if (this->m_use_gauss_seidel) {
            mlabeclap_drift_host_loop(mfi.tilebox(), bd, ncomp, redblack,
            [&] <int Bndry> (int i, int j, int k, int n) noexcept
            {
                mlabeclap_relax_drift<Bndry>(i, j, k, n, phi, r, Array4<RT const>{}, op, bd,
                                             omega, strict);
            });
        } else {
            const auto& ax = Ax.const_array(mfi);
            mlabeclap_drift_host_loop(mfi.tilebox(), bd, ncomp, -1,
            [&] <int Bndry> (int i, int j, int k, int n) noexcept
            {
                mlabeclap_relax_drift<Bndry,true>(i, j, k, n, phi, r, ax, op, bd, omega, strict);
            });
        }
    }
}

template <typename MF>
void
MLABecLapDriftT<MF>::normalize (int amrlev, int mglev, MF& mf) const
{
    if (!hasDrift()) {
        MLABecLaplacianT<MF>::normalize(amrlev, mglev, mf);
        return;
    }
    BL_PROFILE("MLABecLapDrift::normalize()");
    const int ncomp = this->getNComp();
#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion()) {
        const auto op = driftArrays(amrlev, mglev);
        const auto& xma = mf.arrays();
        ParallelFor(mf, IntVect(0), ncomp,
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n) noexcept
        {
            mlabeclap_normalize_drift(i, j, k, n, xma[box_no], op[box_no]);
        });
        if (!Gpu::inNoSyncRegion()) { Gpu::streamSynchronize(); }
        return;
    }
#endif
    const auto opma = driftArrays(amrlev, mglev);
#ifdef AMREX_USE_OMP
#pragma omp parallel
#endif
    for (MFIter mfi(mf, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto op = opma[mfi.LocalIndex()];
        const auto& x = mf.array(mfi);
        LoopOnCpu(mfi.tilebox(), ncomp, [&] (int i, int j, int k, int n) noexcept
        {
            mlabeclap_normalize_drift(i, j, k, n, x, op);
        });
    }
}

template <typename MF>
int
MLABecLapDriftT<MF>::boundaryDrift (int amrlev) const
{
    if (!hasDrift()) { return 0; }
    checkDrift();
    const int ncomp = this->getNComp();
    const auto& maskvals = this->m_maskvals[amrlev][0];
    bool const cf_neumann = cfNeumann(amrlev);
    // Per component: the max over the boundary faces of |c| and of the inflow
    // through the Neumann ones, and the max |c| over all the faces
    // The max per component, at offset nv*n
    enum { bnd_c = 0, neumann_in, all_c, nv };
    Vector<RT> bmax(nv*ncomp, RT(0.0));
    for (int n = 0; n < ncomp; ++n) {
        ReduceOps<ReduceOpMax, ReduceOpMax> reduce_op;
        ReduceData<RT, RT> reduce_data(reduce_op);
        using ReduceTuple = typename decltype(reduce_data)::Type;
        for (MFIter mfi(this->m_a_coeffs[amrlev][0]); mfi.isValid(); ++mfi) {
            Box const& vbox = mfi.validbox();
            for (OrientationIter oit; oit; ++oit) {
                Orientation const ori = oit();
                int const idim = ori.coordDir();
                auto const& c = m_c_coeffs[amrlev][0][idim].const_array(mfi);
                auto const& mask = maskvals[ori].const_array(mfi);
                // The outside cell of a face, and the sign of the inflow
                IntVect const out = ori.isLow() ? -IntVect::TheDimensionVector(idim) : IntVect(0);
                RT const sign = ori.isLow() ? RT(1.0) : RT(-1.0);
                bool const domain_neumann = (ori.isLow() ? this->m_lobc : this->m_hibc)[n][idim]
                    == LinOpBCType::Neumann;
                reduce_op.eval(ori.isLow() ? amrex::bdryLo(vbox, idim) : amrex::bdryHi(vbox, idim),
                               reduce_data,
                [=] AMREX_GPU_DEVICE (int i, int j, int k) -> ReduceTuple
                {
                    amrex::ignore_unused(j,k);
                    IntVect const iv(AMREX_D_DECL(i,j,k));
                    int const m = mask(iv+out);
                    if (m == BndryData::covered) { return {RT(0.0), RT(0.0)}; }
                    bool const neumann = (m == BndryData::outside_domain) ? domain_neumann
                                                                         : cf_neumann;
                    return {std::abs(c(iv,n)), neumann ? sign*c(iv,n) : RT(0.0)};
                });
            }
        }
        auto const& v = reduce_data.value(reduce_op);
        bmax[nv*n+bnd_c] = amrex::get<0>(v);
        bmax[nv*n+neumann_in] = amrex::get<1>(v);
        for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
            bmax[nv*n+all_c] = std::max(bmax[nv*n+all_c],
                m_c_coeffs[amrlev][0][idim].norminf(n, 1, IntVect(0), true));
        }
    }
    ParallelAllReduce::Max(bmax.data(), nv*ncomp, ParallelContext::CommunicatorSub());

    // Round-off velocities on the boundary do not count, relative to max |c|.
    // A small but real crossing makes the operator nonsingular, so it counts
    // from 10 machine epsilons; the abort on inflow through a Neumann face
    // leaves more room for round-off, as a tiny inflow does little harm.
    int ncross = 0;
    for (int n = 0; n < ncomp; ++n) {
        RT const eps = bmax[nv*n+all_c] * std::numeric_limits<RT>::epsilon();
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(bmax[nv*n+neumann_in] <= RT(1000.)*eps,
            "MLABecLapDrift: the drift enters through a Neumann face, where the "
            "ghost cell is the cell itself; use a Dirichlet face or c = 0 there");
        if (bmax[nv*n+bnd_c] > RT(10.)*eps) { ++ncross; }
    }
    return ncross;
}

extern template class MLABecLapDriftT<MultiFab>;

using MLABecLapDrift = MLABecLapDriftT<MultiFab>;

}

#endif
