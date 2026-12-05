/**
 * \file main.cpp
 * \brief Test of the EB data a factory extends outside a non-periodic domain
 *
 * An EBFArrayBoxFactory can have more ghost cells than its EB2::Level stores outside the
 * domain, for example on a coarse level built with extend_domain_face=false. The factory
 * then extends the EB data into those cells itself. This test checks that a cell it
 * extends as cut gets the data of a cut cell:
 *
 * (1) an extended cut cell has area fractions that differ across the cell, so its
 *     boundary area and normal are defined, if the cell it is extended from has;
 * (2) along a direction the geometry does not depend on, an extended cell has the same
 *     flag, volume fraction, area fractions, face centroids, edge centroids, centroid,
 *     boundary centroid, boundary area and boundary normal as the cell it is extended
 *     from.
 *
 * The geometry is a plane whose normal has no component in the last direction. The
 * cell-centered factory is checked, and the face-centered factory in every direction.
 */

#include <AMReX.H>
#include <AMReX_EB2.H>
#include <AMReX_EB2_IF_Plane.H>
#include <AMReX_EBFabFactory.H>
#include <AMReX_Loop.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>
#include <AMReX_Reduce.H>

#include <limits>
#include <string>

using namespace amrex;

namespace {

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool same (Real a, Real b)
{
    return amrex::Math::abs(a-b) <= Real(100.0) * std::numeric_limits<Real>::epsilon();
}

//! Whether \p a has the same values at \p iv and \p ivc. True if it holds neither.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool same (Array4<Real const> const& a, IntVect const& iv, IntVect const& ivc)
{
    if (! a.contains(iv) || ! a.contains(ivc)) { return true; }
    for (int n = 0; n < a.nComp(); ++n) {
        if (! same(a(iv,n), a(ivc,n))) { return false; }
    }
    return true;
}

// The geometry does not depend on the last coordinate.
constexpr int d = AMREX_SPACEDIM-1;

/**
 * \brief Checks the data \p factory extends outside the cells \p level_cells the
 * EB2::Level stores, and returns the number of errors.
 *
 * Only extension along d is compared, because it is exact.
 */
int check (EBFArrayBoxFactory const& factory, Box const& level_cells, std::string const& name)
{
    auto const& flags = factory.getMultiEBCellFlagFab();
    auto const& vfrac = factory.getVolFrac();
    auto const& centroid = factory.getCentroid();
    auto const& bndrycent = factory.getBndryCent();
    auto const& bndryarea = factory.getBndryArea();
    auto const& bndrynorm = factory.getBndryNormal();
    auto const area = factory.getAreaFrac();
    auto const fcent = factory.getFaceCent();
    auto const ecent = factory.getEdgeCent();

    ReduceOps<ReduceOpSum, ReduceOpSum, ReduceOpSum> reduce_op;
    ReduceData<int, int, int> reduce_data(reduce_op);
    using ReduceTuple = typename decltype(reduce_data)::Type;

    for (MFIter mfi(flags); mfi.isValid(); ++mfi)
    {
        if (flags[mfi].getType() != FabType::singlevalued) { continue; }

        auto const& fl = flags.const_array(mfi);
        auto const& vf = vfrac.const_array(mfi);
        Array4<Real const> const cut[] = {centroid.const_array(mfi),
                                          bndrycent.const_array(mfi),
                                          bndryarea.const_array(mfi),
                                          bndrynorm.const_array(mfi)};
        GpuArray<Array4<Real const>, AMREX_SPACEDIM> ap, fc, ec;
        for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
            ap[dir] = area[dir]->const_array(mfi);
            fc[dir] = fcent[dir]->const_array(mfi);
            ec[dir] = ecent[dir]->const_array(mfi);
        }

        reduce_op.eval(Box(fl), reduce_data,
        [=] AMREX_GPU_DEVICE (int i, int j, int k) -> ReduceTuple
        {
            IntVect const iv(AMREX_D_DECL(i,j,k));
            amrex::ignore_unused(k);

            for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
                if (dir != d && (iv[dir] < level_cells.smallEnd(dir) ||
                                 iv[dir] > level_cells.bigEnd(dir))) {
                    return {0, 0, 0};
                }
            }

            IntVect ivc = iv;
            ivc[d] = amrex::Clamp(iv[d], level_cells.smallEnd(d), level_cells.bigEnd(d));
            if (ivc == iv) { return {0, 0, 0}; }

            int nbad_apnorm = 0;
            int nbad_extension = 0;
            int ncut_extended = 0;

            // The squared norm of the area fraction differences across a cell.
            auto apnorm2 = [&] (IntVect const& c) {
                Real r = 0.0;
                for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
                    IntVect const cp = c + IntVect::TheDimensionVector(dir);
                    if (ap[dir].contains(c) && ap[dir].contains(cp)) {
                        Real const dap = ap[dir](c) - ap[dir](cp);
                        r += dap*dap;
                    }
                }
                return r;
            };

            EBCellFlag const flag = fl(iv);
            EBCellFlag const flagc = fl(ivc);
            if (flag.isSingleValued() && apnorm2(iv) == Real(0.0) &&
                apnorm2(ivc) != Real(0.0)) {
                ++nbad_apnorm;
            }

            bool ok = flag.isRegular() == flagc.isRegular() &&
                      flag.isCovered() == flagc.isCovered() &&
                      flag.isSingleValued() == flagc.isSingleValued() &&
                      same(vf(iv), vf(ivc));
            if (flag.isSingleValued()) {
                ++ncut_extended;
                for (auto const& a : cut) {
                    ok = ok && same(a, iv, ivc);
                }
                for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
                    IntVect const e = IntVect::TheDimensionVector(dir);
                    ok = ok && same(ap[dir], iv, ivc) && same(ap[dir], iv+e, ivc+e)
                            && same(fc[dir], iv, ivc) && same(fc[dir], iv+e, ivc+e);
                    // The edges along dir of the cell lie at iv plus 0 or 1 in the
                    // other directions.
                    amrex::Loop(Box(iv, iv + IntVect(1) - e), [&] (IntVect const& c)
                    {
                        ok = ok && same(ec[dir], c, c - iv + ivc);
                    });
                }
            }
            if (! ok) { ++nbad_extension; }

            return {nbad_apnorm, nbad_extension, ncut_extended};
        });
    }

    auto rv = reduce_data.value(reduce_op);
    int counts[] = {amrex::get<0>(rv), amrex::get<1>(rv), amrex::get<2>(rv)};
    ParallelDescriptor::ReduceIntSum(counts, 3);
    auto const [nbad_apnorm, nbad_extension, ncut_extended] = counts;

    int nerrors = 0;
    if (ncut_extended == 0) {
        ++nerrors;
        amrex::Print() << "ERROR: " << name << ": no cut cell was extended outside the"
                       << " domain, so the test checks nothing\n";
    }
    if (nbad_apnorm > 0) {
        ++nerrors;
        amrex::Print() << "ERROR: " << name << ": " << nbad_apnorm
                       << " extended cut cells have the same area fractions on all their"
                       << " faces, but the cells they are extended from do not\n";
    }
    if (nbad_extension > 0) {
        ++nerrors;
        amrex::Print() << "ERROR: " << name << ": " << nbad_extension
                       << " extended cells differ from the cell they are extended from\n";
    }
    amrex::Print() << name << ": " << ncut_extended
                   << " cut cells extended outside the domain checked\n";
    return nerrors;
}

}

void main_main ()
{
    int n_cell = 64;
    int max_grid_size = 8;
    int coarsening = 2; // number of factor-2 coarsenings from the finest EB level
    int extra_ghost = 4; // factory ghost cells beyond what the EB2::Level stores
    {
        ParmParse pp;
        pp.query("n_cell", n_cell);
        pp.query("max_grid_size", max_grid_size);
        pp.query("coarsening", coarsening);
        pp.query("extra_ghost", extra_ghost);
    }

    RealBox rb({AMREX_D_DECL(0.0, 0.0, 0.0)}, {AMREX_D_DECL(1.0, 1.0, 1.0)});
    Geometry fine_geom(Box(IntVect(0), IntVect(n_cell-1)), rb, CoordSys::cartesian,
                       {AMREX_D_DECL(0,0,0)});

#if (AMREX_SPACEDIM == 3)
    RealArray const normal{0.7547095802227719_rt, -0.6560590289905074_rt, 0.0_rt};
#else
    RealArray const normal{1.0, 0.0};
#endif
    RealArray const point{AMREX_D_DECL(0.513_rt, 0.5_rt, 0.5_rt)};
    EB2::PlaneIF plane(point, normal);
    auto gshop = EB2::makeShop(plane);

    // With extend_domain_face=false, the coarse levels store fewer cells outside the
    // domain than the finest one.
    EB2::Build(gshop, fine_geom, coarsening, coarsening, 4, true, false);
    EB2::BuildFC();

    Geometry const geom = amrex::coarsen(fine_geom, 1 << coarsening);
    EB2::Level const& eb_level = EB2::IndexSpace::top().getLevel(geom);
    IntVect const level_ng = eb_level.nGrowVect();
    int const ng = level_ng[d] + extra_ghost;
    amrex::Print() << "EB2::Level stores " << level_ng << " cells outside the domain,"
                   << " the factories have " << ng << " ghost cells\n";

    BoxArray ba(geom.Domain());
    ba.maxSize(max_grid_size);
    DistributionMapping dm(ba);
    Vector<int> const ngrow{ng, ng, ng};
    Box const level_cells = amrex::grow(geom.Domain(), level_ng);

    int nerrors = check(EBFArrayBoxFactory(eb_level, geom, ba, dm, ngrow, EBSupport::full),
                        level_cells, "cell-centered");

    for (int face_dir = 0; face_dir < AMREX_SPACEDIM; ++face_dir) {
        std::string const name = "face-centered, face_dir=" + std::to_string(face_dir);
        if (! eb_level.hasFCData(face_dir)) {
            ++nerrors;
            amrex::Print() << "ERROR: " << name << ": the level has no face-centered data\n";
            continue;
        }
        // The face-centered cells are nodal in face_dir, one more than the cells.
        Box fc_cells = level_cells;
        fc_cells.growHi(face_dir, 1);
        nerrors += check(EBFArrayBoxFactory(eb_level, geom, ba, dm, ngrow, EBSupport::full,
                                            face_dir),
                         fc_cells, name);
    }

    if (nerrors > 0) {
        amrex::Print() << "ExtendOutsideDomain test FAILED with " << nerrors << " errors\n";
        amrex::Abort();
    } else {
        amrex::Print() << "ExtendOutsideDomain test PASSED\n";
    }
}

int main (int argc, char* argv[])
{
    amrex::Initialize(argc, argv);
    {
        BL_PROFILE("main");
        main_main();
    }
    amrex::Finalize();
    return 0;
}
