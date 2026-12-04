
#include <AMReX_EBDataCollection.H>
#include <AMReX_MultiFab.H>
#include <AMReX_iMultiFab.H>
#include <AMReX_MultiCutFab.H>
#include <AMReX_EB2_Level.H>
#include <AMReX_Algorithm.H>
#include <AMReX_Loop.H>
#include <sstream>
#include <utility>

namespace amrex {

EBDataCollection::EBDataCollection (const EB2::Level& a_level,
                                    const Geometry& a_geom,
                                    const BoxArray& a_ba_in,
                                    const DistributionMapping& a_dm,
                                    Vector<int> a_ngrow, EBSupport a_support)
    : m_ngrow(std::move(a_ngrow)),
      m_support(a_support),
      m_geom(a_geom)
{
    // The BoxArray argument may not be cell-centered BoxArray.
    const BoxArray& a_ba = amrex::convert(a_ba_in, IntVect::TheZeroVector());

    if (m_support >= EBSupport::basic)
    {
        AMREX_ALWAYS_ASSERT(!m_ngrow.empty());

        m_cellflags = new FabArray<EBCellFlagFab>(a_ba, a_dm, 1, m_ngrow[0], MFInfo(),
                                                  DefaultFabFactory<EBCellFlagFab>());
        a_level.fillEBCellFlag(*m_cellflags, m_geom);
        m_levelset = new MultiFab(amrex::convert(a_ba,IntVect::TheUnitVector()), a_dm,
                                  1, m_ngrow[0], MFInfo(), FArrayBoxFactory());
        a_level.fillLevelSet(*m_levelset, m_geom);
    }

    if (m_support >= EBSupport::volume)
    {
        AMREX_ALWAYS_ASSERT((m_ngrow.size() >= 2) && (m_ngrow[1] <= m_ngrow[0]));

        m_volfrac = new MultiFab(a_ba, a_dm, 1, m_ngrow[1], MFInfo(), FArrayBoxFactory());
        a_level.fillVolFrac(*m_volfrac, m_geom);

        m_centroid = new MultiCutFab(a_ba, a_dm, AMREX_SPACEDIM, m_ngrow[1], *m_cellflags);
        a_level.fillCentroid(*m_centroid, m_geom);
    }

    if (m_support == EBSupport::full)
    {
        AMREX_ALWAYS_ASSERT((m_ngrow.size() >= 3) && (m_ngrow[2] <= m_ngrow[0]));

        const int ng = m_ngrow[2];

        m_bndrycent = new MultiCutFab(a_ba, a_dm, AMREX_SPACEDIM, ng, *m_cellflags);
        a_level.fillBndryCent(*m_bndrycent, m_geom);

        m_bndryarea = new MultiCutFab(a_ba, a_dm, 1, ng, *m_cellflags);
        a_level.fillBndryArea(*m_bndryarea, m_geom);

        m_bndrynorm = new MultiCutFab(a_ba, a_dm, AMREX_SPACEDIM, ng, *m_cellflags);
        a_level.fillBndryNorm(*m_bndrynorm, m_geom);

        for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
            const BoxArray& faceba = amrex::convert(a_ba, IntVect::TheDimensionVector(idim));
            m_areafrac[idim] = new MultiCutFab(faceba, a_dm, 1, ng, *m_cellflags);
            m_facecent[idim] = new MultiCutFab(faceba, a_dm, AMREX_SPACEDIM-1, ng, *m_cellflags);
            IntVect edge_type{1}; edge_type[idim] = 0;
            m_edgecent[idim] = new MultiCutFab(amrex::convert(a_ba, edge_type), a_dm,
                                               1, ng, *m_cellflags);
        }

        a_level.fillAreaFrac(m_areafrac, m_geom);
        a_level.fillFaceCent(m_facecent, m_geom);
        a_level.fillEdgeCent(m_edgecent, m_geom);
    }

    if (! a_level.hasEBInfo()) {
        m_cutcellmask = new iMultiFab(a_ba, a_dm, 1, 0, MFInfo(),
                                      DefaultFabFactory<IArrayBox>());
        a_level.fillCutCellMask(*m_cutcellmask, m_geom);
    }

    if (! a_level.isAllRegular()) {
        extendDataOutsideDomain(a_level.nGrowVect());
    }
}

EBDataCollection::EBDataCollection (const EB2::Level& a_level,
                                    const Geometry& a_geom,
                                    const BoxArray& a_ba_in,
                                    const DistributionMapping& a_dm,
                                    Vector<int> a_ngrow, EBSupport a_support,
                                    int face_dir)
    : m_ngrow(std::move(a_ngrow)),
      m_support(a_support),
      m_geom(a_geom),
      m_face_dir(face_dir)
{
    AMREX_ALWAYS_ASSERT(face_dir >= 0 && face_dir < AMREX_SPACEDIM);
    if (!a_level.hasFCData(face_dir)) {
        std::ostringstream msg;
        msg << "EBDataCollection: no face-centered data for face_dir " << face_dir
            << " on domain " << a_geom.Domain() << ": " << a_level.whyNoFCData(face_dir);
        amrex::Abort(msg.str());
    }

    // For FC mode, we create new MultiFabs and fill from Level's FC data
    const BoxArray& a_ba = amrex::convert(a_ba_in, IntVect::TheZeroVector());
    const BoxArray& fc_grids = amrex::convert(a_ba, IntVect::TheDimensionVector(face_dir));

    if (m_support >= EBSupport::basic)
    {
        AMREX_ALWAYS_ASSERT(!m_ngrow.empty());

        m_cellflags = new FabArray<EBCellFlagFab>(fc_grids, a_dm, 1, m_ngrow[0], MFInfo(),
                                                  DefaultFabFactory<EBCellFlagFab>());
        a_level.fillEBCellFlagFC(*m_cellflags, face_dir, m_geom);
    }

    if (m_support >= EBSupport::volume)
    {
        AMREX_ALWAYS_ASSERT((m_ngrow.size() >= 2) && (m_ngrow[1] <= m_ngrow[0]));

        m_volfrac = new MultiFab(fc_grids, a_dm, 1, m_ngrow[1], MFInfo(), FArrayBoxFactory());
        a_level.fillVolFracFC(*m_volfrac, face_dir, m_geom);

        m_centroid = new MultiCutFab(fc_grids, a_dm, AMREX_SPACEDIM, m_ngrow[1], *m_cellflags);
        a_level.fillCentroidFC(*m_centroid, face_dir, m_geom);
    }

    if (m_support == EBSupport::full)
    {
        AMREX_ALWAYS_ASSERT((m_ngrow.size() >= 3) && (m_ngrow[2] <= m_ngrow[0]));

        const int ng = m_ngrow[2];

        m_bndrycent = new MultiCutFab(fc_grids, a_dm, AMREX_SPACEDIM, ng, *m_cellflags);
        a_level.fillBndryCentFC(*m_bndrycent, face_dir, m_geom);

        m_bndryarea = new MultiCutFab(fc_grids, a_dm, 1, ng, *m_cellflags);
        a_level.fillBndryAreaFC(*m_bndryarea, face_dir, m_geom);

        m_bndrynorm = new MultiCutFab(fc_grids, a_dm, AMREX_SPACEDIM, ng, *m_cellflags);
        a_level.fillBndryNormFC(*m_bndrynorm, face_dir, m_geom);

        // Index types follow the level's face-centered convention: face_dir is nodal, so that a
        // box spans the staggered cells it owns, and the other directions carry the type the
        // cell-centered path would give. See the comment in GShopLevel::buildFCData.
        //
        // The extra ghost layer on the area fractions is for callers that sweep a grown box and
        // ask about the far face of its last cell, which is one index further still.
        for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
            m_areafrac[idim] = new MultiCutFab(fc_grids, a_dm, 1, m_ngrow[1]+1, *m_cellflags);
            m_facecent[idim] = new MultiCutFab(fc_grids, a_dm, AMREX_SPACEDIM-1, ng, *m_cellflags);
            m_edgecent[idim] = new MultiCutFab(
                amrex::convert(a_ba, EB2::Level::fcEdgeType(idim,face_dir)), a_dm,
                1, ng, *m_cellflags);
        }

        a_level.fillAreaFracFC(m_areafrac, face_dir, m_geom);
        a_level.fillFaceCentFC(m_facecent, face_dir, m_geom);
        a_level.fillEdgeCentFC(m_edgecent, face_dir, m_geom);
    }

    if (! a_level.hasEBInfo()) {
        m_cutcellmask = new iMultiFab(fc_grids, a_dm, 1, 0, MFInfo(),
                                      DefaultFabFactory<IArrayBox>());
        a_level.fillCutCellMaskFC(*m_cutcellmask, face_dir, m_geom);
    }

    if (! a_level.isAllRegular()) {
        extendDataOutsideDomain(a_level.nGrowVect());
    }
}

namespace {

//! What the cells around a face or edge are, the first that applies.
enum struct Touch : int { none, cut, regular, covered };

/**
 * \brief The cells in \p cbx that touch the face or edge at \p iv.
 *
 * \p touch is 1 in the directions in which \p iv lies between cells iv-1 and iv,
 * and 0 in the direction an edge runs along. A face or edge of a covered cell is
 * covered, and one of a regular cell is regular, whatever the other cells are.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Touch touching_cells (Array4<EBCellFlag const> const& flag, Box const& cbx,
                      IntVect const& iv, IntVect const& touch)
{
    bool covered = false;
    bool regular = false;
    bool cut = false;
    amrex::Loop(Box(iv - touch, iv) & cbx, [&] (IntVect const& c)
    {
        EBCellFlag const f = flag(c);
        covered = covered || f.isCovered();
        regular = regular || f.isRegular();
        cut = cut || f.isSingleValued();
    });
    if (covered) { return Touch::covered; }
    if (regular) { return Touch::regular; }
    return cut ? Touch::cut : Touch::none;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
IntVect clamp_to_box (IntVect const& iv, Box const& b)
{
    return amrex::elemwiseMin(amrex::elemwiseMax(iv, b.smallEnd()), b.bigEnd());
}

//! Copies every component of \p a at \p from to \p to, if \p a holds both.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void copy_from (Array4<Real> const& a, IntVect const& to, IntVect const& from)
{
    if (a && a.contains(to) && a.contains(from)) {
        for (int n = 0; n < a.nComp(); ++n) {
            a(to,n) = a(from,n);
        }
    }
}

}

void EBDataCollection::extendDataOutsideDomain (IntVect const& level_ng)
{
    if (m_cellflags == nullptr) { return; }

    int const ngrow = m_ngrow[0];
    Box const& data_domain = amrex::grow(m_geom.Domain(), ngrow);

    Box level_domain = m_geom.Domain();
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
        if (m_geom.isPeriodic(idim)) {
            level_domain.grow(idim, ngrow);
        } else {
            level_domain.grow(idim, level_ng[idim]);
        }
    }

    if (level_domain.contains(data_domain)) { return; }

    // Face-centered data are nodal in m_face_dir, and so are all their area fractions.
    bool const is_fc = m_face_dir >= 0;
    if (is_fc) { level_domain.surroundingNodes(m_face_dir); }

    Box const& level_nodal_domain = amrex::surroundingNodes(level_domain);

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(*m_cellflags); mfi.isValid(); ++mfi) {
        auto const current_type = (*m_cellflags)[mfi].getType();
        // Because the default value for EBCellFlagFab is regular cell, we
        // can skip a regular fab.
        if (current_type == FabType::regular) { continue; }

        Box const& bx = mfi.fabbox();
        if (! level_domain.contains(bx)) {
            Box const& nbx = amrex::surroundingNodes(bx);
            // No level set for face-centered data: a cut cell is extended as cut.
            Array4<Real> ls_a;
            if (m_levelset) {
                ls_a = m_levelset->array(mfi);
            }
            auto const& flag_a = m_cellflags->array(mfi);
            Array4<Real> vfrc_a;
            if (m_volfrac) {
                vfrc_a = m_volfrac->array(mfi);
            }
            auto cut_array = [&] (MultiCutFab* p) {
                return (p && p->ok(mfi)) ? p->array(mfi) : Array4<Real>{};
            };
            // A cell extended as cut takes its cut-cell data from the cell it
            // is extended from.
            GpuArray<Array4<Real>,4> const cut_a{cut_array(m_centroid), cut_array(m_bndrycent),
                                                 cut_array(m_bndryarea), cut_array(m_bndrynorm)};
            if (ls_a) {
                amrex::ParallelFor(nbx, [=] AMREX_GPU_DEVICE (int i, int j, int k)
                {
                    IntVect const iv(AMREX_D_DECL(i,j,k));
                    amrex::ignore_unused(k);
                    if (! level_nodal_domain.contains(iv)) {
                        ls_a(iv) = ls_a(clamp_to_box(iv, level_nodal_domain));
                    }
                });
            }
            amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k)
            {
                IntVect const iv(AMREX_D_DECL(i,j,k));
                if (! level_domain.contains(iv)) {
                    EBCellFlag flag;
                    IntVect const ivc = clamp_to_box(iv, level_domain);
                    if (flag_a(ivc).isCovered()) {
                        flag.setCovered();
                    } else if (flag_a(ivc).isRegular()) {
                        flag.setRegular();
                    } else if (!ls_a) {
                        flag.setSingleValued();
                    } else {
                        int ncov = 0;
#if (AMREX_SPACEDIM > 2)
                        for (int ko = k; ko <= k+1; ++ko) {
#else
                        for (int ko = k; ko <= k  ; ++ko) {
#endif
                        for (int jo = j; jo <= j+1; ++jo) {
                        for (int io = i; io <= i+1; ++io) {
                            if (ls_a(io,jo,ko) >= Real(0.0)) { ++ncov; }
                        }}}
                        constexpr int nnodes = (AMREX_SPACEDIM == 2) ? 4 : 8;
                        if (ncov == nnodes) {
                            flag.setCovered();
                        } else if (ncov == 0) {
                            flag.setRegular();
                        } else {
                            flag.setSingleValued();
                        }
                    }
                    if (flag.isCovered()) {
                        flag_a(i,j,k).setCovered();
                        if (vfrc_a && vfrc_a.contains(i,j,k)) {
                            vfrc_a(i,j,k) = Real(0.0);
                        }
                    } else if (flag.isRegular()) {
                        flag_a(i,j,k).setRegular();
                        if (vfrc_a && vfrc_a.contains(i,j,k)) {
                            vfrc_a(i,j,k) = Real(1.0);
                        }
                    } else {
                        flag_a(i,j,k).setSingleValued();
                        if (vfrc_a && vfrc_a.contains(i,j,k)) {
                            vfrc_a(i,j,k) = vfrc_a(ivc);
                        }
                        for (auto const& a : cut_a) {
                            copy_from(a, iv, ivc);
                        }
                    }
                }
            });

            // Extends area fractions, face centroids and edge centroids outside the
            // level's data from the cells in the fab they touch, including the outermost
            // faces and edges. a(i) lies between cells i-1 and i where touch is 1.
            Box const cbx(bx.smallEnd(), bx.bigEnd());
            auto extend = [&] (Array4<Real> const& a, Array4<Real> const& cent,
                               IntVect const& touch, Real covered_value)
            {
                Box const lev_dom = is_fc ? level_domain
                    : Box(level_domain.smallEnd(), level_domain.bigEnd() + touch);
                Box const abx = Box(a) & Box(cbx.smallEnd(), cbx.bigEnd() + touch);
                amrex::ParallelFor(abx, [=] AMREX_GPU_DEVICE (int i, int j, int k)
                {
                    IntVect const iv(AMREX_D_DECL(i,j,k));
                    amrex::ignore_unused(k);
                    if (lev_dom.contains(iv)) { return; }
                    Touch const t = touching_cells(flag_a, cbx, iv, touch);
                    if (t == Touch::covered) {
                        a(iv) = covered_value;
                    } else if (t == Touch::regular) {
                        a(iv) = Real(1.0);
                    } else if (t == Touch::cut) {
                        IntVect const ivc = clamp_to_box(iv, lev_dom);
                        copy_from(a, iv, ivc);
                        copy_from(cent, iv, ivc);
                    }
                });
            };

            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                IntVect const face = IntVect::TheDimensionVector(idim);
                if (auto const ap = cut_array(m_areafrac[idim])) {
                    extend(ap, cut_array(m_facecent[idim]), face, Real(0.0));
                }
                // Edge centroids are 1 on a regular edge and -1 on a covered one.
                if (auto const ec = cut_array(m_edgecent[idim])) {
                    extend(ec, Array4<Real>{}, IntVect(1) - face, Real(-1.0));
                }
            }

            if ((*m_cellflags)[mfi].getType(mfi.validbox()) != FabType::singlevalued) {
                // If it's already a cut fab in the valid region, the change in
                // ghost cells will not change the fab types.
                (*m_cellflags)[mfi].resetType(ngrow);
            }
        }
    }
}

EBDataCollection::~EBDataCollection ()
{
    delete m_cellflags;
    delete m_levelset;
    delete m_volfrac;
    delete m_centroid;
    delete m_bndrycent;
    delete m_bndrynorm;
    delete m_bndryarea;
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
        delete m_areafrac[idim];
        delete m_facecent[idim];
        delete m_edgecent[idim];
    }
    delete m_cutcellmask;
}

const FabArray<EBCellFlagFab>&
EBDataCollection::getMultiEBCellFlagFab () const
{
    AMREX_ASSERT(m_cellflags != nullptr);
    return *m_cellflags;
}

const MultiFab&
EBDataCollection::getLevelSet () const
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_levelset != nullptr,
        "EBDataCollection::getLevelSet: no level set (face-centered or EBSupport::none)");
    return *m_levelset;
}

const MultiFab&
EBDataCollection::getVolFrac () const
{
    AMREX_ASSERT(m_volfrac != nullptr);
    return *m_volfrac;
}

const MultiCutFab&
EBDataCollection::getCentroid () const
{
    AMREX_ASSERT(m_centroid != nullptr);
    return *m_centroid;
}

const MultiCutFab&
EBDataCollection::getBndryCent () const
{
    AMREX_ASSERT(m_bndrycent != nullptr);
    return *m_bndrycent;
}

const MultiCutFab&
EBDataCollection::getBndryArea () const
{
    AMREX_ASSERT(m_bndryarea != nullptr);
    return *m_bndryarea;
}

Array<const MultiCutFab*, AMREX_SPACEDIM>
EBDataCollection::getAreaFrac () const
{
    AMREX_ASSERT(m_areafrac[0] != nullptr);
    return {AMREX_D_DECL(m_areafrac[0], m_areafrac[1], m_areafrac[2])};
}

Array<const MultiCutFab*, AMREX_SPACEDIM>
EBDataCollection::getFaceCent () const
{
    AMREX_ASSERT(m_facecent[0] != nullptr);
    return {AMREX_D_DECL(m_facecent[0], m_facecent[1], m_facecent[2])};
}

Array<const MultiCutFab*, AMREX_SPACEDIM>
EBDataCollection::getEdgeCent () const
{
    AMREX_ASSERT(m_edgecent[0] != nullptr);
    return {AMREX_D_DECL(m_edgecent[0], m_edgecent[1], m_edgecent[2])};
}

const MultiCutFab&
EBDataCollection::getBndryNormal () const
{
    AMREX_ASSERT(m_bndrynorm != nullptr);
    return *m_bndrynorm;
}

const iMultiFab*
EBDataCollection::getCutCellMask () const
{
    return m_cutcellmask;
}

}
