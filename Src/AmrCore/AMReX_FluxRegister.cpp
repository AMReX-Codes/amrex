#include <AMReX_Arena.H>
#include <AMReX_FluxRegister.H>
#include <AMReX_FluxReg_C.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_BLProfiler.H>
#include <AMReX_iMultiFab.H>

namespace amrex {

namespace {
    // One patch of a coarse-level MultiFab next to a register box
    struct FluxRegTag {
        Array4<Real> dfab;
        Array4<Real const> sfab;
        Array4<Real const> afab; // area or volume; empty when constant
        Box dbox;
#ifdef AMREX_USE_LOOM
        // LOOM device code cannot test a pointer for null; the host records
        // whether afab is set.
        int afab_set = 0;
        [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        bool has_area () const noexcept { return afab_set != 0; }
#else
        [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        bool has_area () const noexcept { return static_cast<bool>(afab); }
#endif
        [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        Box const& box () const noexcept { return dbox; }
    };

    struct ConstVolume {
        Real v;
        [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
        Real operator() (int, int, int) const noexcept { return v; }
    };
}

#ifdef AMREX_USE_LOOM
namespace loomtag {
template <>
struct Traits<FluxRegTag> {
    using Tag = FluxRegTag;
    struct Stored { A4 dfab; A4 sfab; A4 afab; Box dbox; int afab_set; };
    static void bases (Tag const& t, char const*& b) { note(t.dfab,b); note(t.sfab,b); note(t.afab,b); }
    static Stored store (Tag const& t, char const* b) {
        return {loomtag::store(t.dfab,b), loomtag::store(t.sfab,b), loomtag::store(t.afab,b),
                t.dbox, t.afab_set};
    }
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    static Tag load (Stored const& s, char* b) {
        Tag t{loomtag::load<Real>(s.dfab,b), loomtag::load<Real const>(s.sfab,b),
              loomtag::load<Real const>(s.afab,b), s.dbox};
        t.afab_set = s.afab_set;
        return t;
    }
};
}
#endif

FluxRegister::FluxRegister ()
{
    fine_level = ncomp = -1;
    ratio = IntVect::TheUnitVector();
    ratio.scale(-1);
}

FluxRegister::FluxRegister (const BoxArray&            fine_boxes,
                            const DistributionMapping& dm,
                            const IntVect&             ref_ratio,
                            int                        fine_lev,
                            int                        nvar)
{
    define(fine_boxes,dm,ref_ratio,fine_lev,nvar);
}

const IntVect&
FluxRegister::refRatio () const noexcept
{
    return ratio;
}

int
FluxRegister::fineLevel () const noexcept
{
    return fine_level;
}

int
FluxRegister::crseLevel () const noexcept
{
    return fine_level-1;
}

int
FluxRegister::nComp () const noexcept
{
    return ncomp;
}

const BoxArray&
FluxRegister::coarsenedBoxes () const noexcept
{
    return grids;
}

void
FluxRegister::define (const BoxArray&            fine_boxes,
                      const DistributionMapping& dm,
                      const IntVect&             ref_ratio,
                      int                        fine_lev,
                      int                        nvar)
{
    BL_ASSERT(fine_boxes.isDisjoint());
    BL_ASSERT(grids.empty());

    ratio      = ref_ratio;
    fine_level = fine_lev;
    ncomp      = nvar;

    grids = fine_boxes;
    grids.coarsen(ratio);

    for (int dir = 0; dir < AMREX_SPACEDIM; dir++)
    {
        const Orientation lo_face(dir,Orientation::low);
        const Orientation hi_face(dir,Orientation::high);

        IndexType typ(IndexType::TheCellType());

        typ.setType(dir,IndexType::NODE);

        BndryRegister::define(lo_face,typ,0,1,0,nvar,dm);
        BndryRegister::define(hi_face,typ,0,1,0,nvar,dm);
    }
}

void
FluxRegister::clear ()
{
    BndryRegister::clear();
}

Real
FluxRegister::SumReg (int comp) const
{
    Real sum = 0.0;

    for (int dir = 0; dir < AMREX_SPACEDIM; dir++)
    {
        const FabSet& lofabs = bndry[Orientation(dir,Orientation::low) ];
        const FabSet& hifabs = bndry[Orientation(dir,Orientation::high)];

#ifdef AMREX_USE_GPU
        if (Gpu::inLaunchRegion())
        {
            sum += amrex::ReduceSum(lofabs.m_mf, 0,
                   [=] AMREX_GPU_HOST_DEVICE (Box const& tbx,
                                              Array4<Real const> const& lofab) -> Real
                   {
                       Real r = 0.0;
                       AMREX_LOOP_3D(tbx, i, j, k,
                       {
                           r += lofab(i,j,k,comp);
                       });
                       return r;
                   });
            sum += amrex::ReduceSum(hifabs.m_mf, 0,
                   [=] AMREX_GPU_HOST_DEVICE (Box const& tbx,
                                              Array4<Real const> const& hifab) -> Real
                   {
                       Real r = 0.0;
                       AMREX_LOOP_3D(tbx, i, j, k,
                       {
                           r -= hifab(i,j,k,comp);
                       });
                       return r;
                   });
        }
        else
#endif
        {
#ifdef AMREX_USE_OMP
#pragma omp parallel reduction(+:sum)
#endif
            for (FabSetIter fsi(lofabs); fsi.isValid(); ++fsi)
            {
                Array4<Real const> const& lofab = lofabs.const_array(fsi);
                Box lobx(lofab);
                AMREX_LOOP_3D(lobx, i, j, k,
                {
                    sum += lofab(i,j,k,comp);
                });
                Array4<Real const> const& hifab = hifabs.const_array(fsi);
                Box hibx(hifab);
                AMREX_LOOP_3D(hibx, i, j, k,
                {
                    sum -= hifab(i,j,k,comp);
                });
            }
        }
    }

    ParallelAllReduce::Sum(sum, ParallelContext::CommunicatorSub());

    return sum;
}

void
FluxRegister::CrseInit (const MultiFab& mflx,
                        const MultiFab& area,
                        int             dir,
                        int             srccomp,
                        int             destcomp,
                        int             numcomp,
                        Real            mult,
                        FrOp            op)
{
    BL_ASSERT(srccomp >= 0 && srccomp+numcomp <= mflx.nComp());
    BL_ASSERT(destcomp >= 0 && destcomp+numcomp <= ncomp);

    [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};

    const Orientation face_lo(dir,Orientation::low);
    const Orientation face_hi(dir,Orientation::high);

    MultiFab mf(mflx.boxArray(),mflx.DistributionMap(),numcomp,0,
                MFInfo().SetArena(The_Async_Arena()), mflx.Factory());

    for (int pass = 0; pass < 2; pass++)
    {
        const Orientation face = ((pass == 0) ? face_lo : face_hi);

        if (mf.empty() || bndry[face].m_mf.empty()) { continue; } // NOLINT(clang-analyzer-security.ArrayBound)

        // Compute mflx*mult*area only on the faces the copy below reads
        // (source boxes of its CPC).  An empty area MultiFab means unit area.
        const auto& cpc = bndry[face].m_mf.getCPC(IntVect(0), mf, IntVect(0), // NOLINT(clang-analyzer-security.ArrayBound)
                                                   Periodicity::NonPeriodic());
        Vector<FluxRegTag> ftags;
        auto add_tag = [&] (FabArrayBase::CopyComTag const& t)
        {
            ftags.push_back({mf.array(t.srcIndex), mflx.const_array(t.srcIndex),
                            area.empty() ? Array4<Real const>{} : area.const_array(t.srcIndex),
                            t.sbox});
#ifdef AMREX_USE_LOOM
            ftags.back().afab_set = area.empty() ? 0 : 1;
#endif
        };
        for (auto const& t : *cpc.m_LocTags) { add_tag(t); }
        for (auto const& kv : *cpc.m_SndTags) {
            for (auto const& t : kv.second) { add_tag(t); }
        }

#ifdef AMREX_USE_GPU
        if (Gpu::inLaunchRegion()) {
            ParallelFor(ftags, numcomp,
            [=] AMREX_GPU_DEVICE (int i, int j, int k, int n, FluxRegTag const& tag) noexcept
            {
                Real a = tag.has_area() ? tag.afab(i,j,k) : Real(1.0);
                tag.dfab(i,j,k,n) = tag.sfab(i,j,k,n+srccomp)*mult*a;
            });
        } else
#endif
        {
            Gpu::streamSynchronize(); // The fluxes are read on the host.
            auto const ntags = static_cast<int>(ftags.size());
#ifdef AMREX_USE_OMP
#pragma omp parallel for
#endif
            for (int it = 0; it < ntags; ++it) {
                auto const& dfab = ftags[it].dfab;
                auto const& sfab = ftags[it].sfab;
                auto const& afab = ftags[it].afab;
                if (afab) {
                    AMREX_LOOP_4D(ftags[it].dbox, numcomp, i, j, k, n,
                    {
                        dfab(i,j,k,n) = sfab(i,j,k,n+srccomp)*mult*afab(i,j,k);
                    });
                } else {
                    AMREX_LOOP_4D(ftags[it].dbox, numcomp, i, j, k, n,
                    {
                        dfab(i,j,k,n) = sfab(i,j,k,n+srccomp)*mult;
                    });
                }
            }
        }

        if (op == FluxRegister::COPY)
        {
            bndry[face].copyFrom(mf,0,0,destcomp,numcomp); // NOLINT(clang-analyzer-security.ArrayBound)
        }
        else
        {
            FabSet fs(bndry[face].boxArray(),bndry[face].DistributionMap(),numcomp);  // NOLINT(clang-analyzer-security.ArrayBound)

            fs.setVal(0);

            fs.copyFrom(mf,0,0,0,numcomp);

#ifdef AMREX_USE_GPU
            using Tag = Array4PairTag<Real>;
            Vector<Tag> tags;
            tags.reserve(mflx.local_size()*AMREX_SPACEDIM*2);
#endif

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
            for (FabSetIter mfi(fs); mfi.isValid(); ++mfi)
            {
                const Box& bx = mfi.validbox();
                auto const sfab = fs.const_array(mfi);
                auto       dfab = bndry[face].array(mfi);
#ifdef AMREX_USE_GPU
                if (Gpu::inLaunchRegion()) {
                    tags.push_back(Tag{.dfab = dfab, .sfab = sfab, .dbox = bx});
                } else
#endif
                {
                    AMREX_LOOP_4D(bx, numcomp, i, j, k, n,
                    {
                        dfab(i,j,k,n+destcomp) += sfab(i,j,k,n);
                    });
                }
            }

#ifdef AMREX_USE_GPU
            ParallelFor(tags, numcomp,
            [=] AMREX_GPU_DEVICE (int i, int j, int k, int n, Tag const& tag) noexcept
            {
                tag.dfab(i,j,k,n+destcomp) += tag.sfab(i,j,k,n);
            });
#endif
        }
    }
}

void
FluxRegister::CrseInit (const MultiFab& mflx,
                        int             dir,
                        int             srccomp,
                        int             destcomp,
                        int             numcomp,
                        Real            mult,
                        FrOp            op)
{
    CrseInit(mflx,MultiFab(),dir,srccomp,destcomp,numcomp,mult,op); // empty area: unit area
}

void
FluxRegister::CrseAdd (const MultiFab& mflx,
                       const MultiFab& area,
                       int             dir,
                       int             srccomp,
                       int             destcomp,
                       int             numcomp,
                       Real            mult,
                       const Geometry& geom)
{
    BL_ASSERT(srccomp >= 0 && srccomp+numcomp <= mflx.nComp());
    BL_ASSERT(destcomp >= 0 && destcomp+numcomp <= ncomp);

    [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};

    const Orientation face_lo(dir,Orientation::low);
    const Orientation face_hi(dir,Orientation::high);

    MultiFab mf(mflx.boxArray(),mflx.DistributionMap(),numcomp,0,
                MFInfo().SetArena(The_Async_Arena()), mflx.Factory());

    for (int pass = 0; pass < 2; pass++)
    {
        const Orientation face = ((pass == 0) ? face_lo : face_hi);

        if (mf.empty() || bndry[face].m_mf.empty()) { continue; } // NOLINT(clang-analyzer-security.ArrayBound)

        // Same restriction to the copy's source boxes as in CrseInit.
        const auto& cpc = bndry[face].m_mf.getCPC(IntVect(0), mf, IntVect(0), // NOLINT(clang-analyzer-security.ArrayBound)
                                                   geom.periodicity());
        Vector<FluxRegTag> ftags;
        auto add_tag = [&] (FabArrayBase::CopyComTag const& t)
        {
            ftags.push_back({mf.array(t.srcIndex), mflx.const_array(t.srcIndex),
                            area.empty() ? Array4<Real const>{} : area.const_array(t.srcIndex),
                            t.sbox});
#ifdef AMREX_USE_LOOM
            ftags.back().afab_set = area.empty() ? 0 : 1;
#endif
        };
        for (auto const& t : *cpc.m_LocTags) { add_tag(t); }
        for (auto const& kv : *cpc.m_SndTags) {
            for (auto const& t : kv.second) { add_tag(t); }
        }

#ifdef AMREX_USE_GPU
        if (Gpu::inLaunchRegion()) {
            ParallelFor(ftags, numcomp,
            [=] AMREX_GPU_DEVICE (int i, int j, int k, int n, FluxRegTag const& tag) noexcept
            {
                Real a = tag.has_area() ? tag.afab(i,j,k) : Real(1.0);
                tag.dfab(i,j,k,n) = tag.sfab(i,j,k,n+srccomp)*mult*a;
            });
        } else
#endif
        {
            Gpu::streamSynchronize(); // The fluxes are read on the host.
            auto const ntags = static_cast<int>(ftags.size());
#ifdef AMREX_USE_OMP
#pragma omp parallel for
#endif
            for (int it = 0; it < ntags; ++it) {
                auto const& dfab = ftags[it].dfab;
                auto const& sfab = ftags[it].sfab;
                auto const& afab = ftags[it].afab;
                if (afab) {
                    AMREX_LOOP_4D(ftags[it].dbox, numcomp, i, j, k, n,
                    {
                        dfab(i,j,k,n) = sfab(i,j,k,n+srccomp)*mult*afab(i,j,k);
                    });
                } else {
                    AMREX_LOOP_4D(ftags[it].dbox, numcomp, i, j, k, n,
                    {
                        dfab(i,j,k,n) = sfab(i,j,k,n+srccomp)*mult;
                    });
                }
            }
        }

        bndry[face].plusFrom(mf,0,0,destcomp,numcomp,geom.periodicity()); // NOLINT(clang-analyzer-security.ArrayBound)
    }
}

void
FluxRegister::CrseAdd (const MultiFab& mflx,
                       int             dir,
                       int             srccomp,
                       int             destcomp,
                       int             numcomp,
                       Real            mult,
                       const Geometry& geom)
{
    CrseAdd(mflx,MultiFab(),dir,srccomp,destcomp,numcomp,mult,geom); // empty area: unit area
}

void
FluxRegister::FineAdd (const MultiFab& mflx,
                       int             dir,
                       int             srccomp,
                       int             destcomp,
                       int             numcomp,
                       Real            mult)
{
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(mflx); mfi.isValid(); ++mfi)
    {
        const int k = mfi.index();
        FineAdd(mflx[mfi],dir,k,srccomp,destcomp,numcomp,mult,RunOn::Gpu);
    }
}

void
FluxRegister::FineAdd (const MultiFab& mflx,
                       const MultiFab& area,
                       int             dir,
                       int             srccomp,
                       int             destcomp,
                       int             numcomp,
                       Real            mult)
{
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(mflx); mfi.isValid(); ++mfi)
    {
        const int k = mfi.index();
        FineAdd(mflx[mfi],area[mfi],dir,k,srccomp,destcomp,numcomp,mult,RunOn::Gpu);
    }
}

void
FluxRegister::FineAdd (const FArrayBox& flux,
                       int              dir,
                       int              boxno,
                       int              srccomp,
                       int              destcomp,
                       int              numcomp,
                       Real             mult,
                       RunOn            runon) noexcept
{
    BL_ASSERT(srccomp >= 0 && srccomp+numcomp <= flux.nComp());
    BL_ASSERT(destcomp >= 0 && destcomp+numcomp <= ncomp);

    FArrayBox& loreg = bndry[Orientation(dir,Orientation::low)][boxno]; // NOLINT(clang-analyzer-security.ArrayBound)
    FArrayBox& hireg = bndry[Orientation(dir,Orientation::high)][boxno]; // NOLINT(clang-analyzer-security.ArrayBound)
    const Box& lobox = loreg.box();
    const Box& hibox = hireg.box();

    Array4<Real> loarr = loreg.array();
    Array4<Real> hiarr = hireg.array();
    Array4<Real const> farr = flux.const_array();
    const Dim3 local_ratio = ratio.dim3();

    if ((runon == RunOn::Gpu) && Gpu::inLaunchRegion())
    {
        AMREX_LAUNCH_DEVICE_LAMBDA
        ( lobox, tlobx,
          {
              fluxreg_fineadd(tlobx, loarr, destcomp, farr, srccomp, // NOLINT(readability-suspicious-call-argument)
                              numcomp, dir, local_ratio, mult);
          },
          hibox, thibx,
          {
              fluxreg_fineadd(thibx, hiarr, destcomp, farr, srccomp, // NOLINT(readability-suspicious-call-argument)
                              numcomp, dir, local_ratio, mult);
          }
        );
    }
    else
    {
        fluxreg_fineadd(lobox, loarr, destcomp, farr, srccomp, // NOLINT(readability-suspicious-call-argument)
                        numcomp, dir, local_ratio, mult);
        fluxreg_fineadd(hibox, hiarr, destcomp, farr, srccomp, // NOLINT(readability-suspicious-call-argument)
                        numcomp, dir, local_ratio, mult);
    }
}

void
FluxRegister::FineAdd (const FArrayBox& flux,
                       const FArrayBox& area,
                       int              dir,
                       int              boxno,
                       int              srccomp,
                       int              destcomp,
                       int              numcomp,
                       Real             mult,
                       RunOn            runon) noexcept
{
    BL_ASSERT(srccomp >= 0 && srccomp+numcomp <= flux.nComp());
    BL_ASSERT(destcomp >= 0 && destcomp+numcomp <= ncomp);

    FArrayBox& loreg = bndry[Orientation(dir,Orientation::low)][boxno]; // NOLINT(clang-analyzer-security.ArrayBound)
    FArrayBox& hireg = bndry[Orientation(dir,Orientation::high)][boxno]; // NOLINT(clang-analyzer-security.ArrayBound)
    const Box& lobox = loreg.box();
    const Box& hibox = hireg.box();

    Array4<Real> loarr = loreg.array();
    Array4<Real> hiarr = hireg.array();
    Array4<Real const> farr = flux.const_array();
    Array4<Real const> aarr = area.const_array();
    const Dim3 local_ratio = ratio.dim3();

    if ((runon == RunOn::Gpu) && Gpu::inLaunchRegion())
    {
        AMREX_LAUNCH_DEVICE_LAMBDA
        ( lobox, tlobx,
          {
              fluxreg_fineareaadd(tlobx, loarr, destcomp, // NOLINT(readability-suspicious-call-argument)
                                  aarr, farr, srccomp,
                                  numcomp, dir, local_ratio, mult);
          },
          hibox, thibx,
          {
              fluxreg_fineareaadd(thibx, hiarr, destcomp, // NOLINT(readability-suspicious-call-argument)
                                  aarr, farr, srccomp,
                                  numcomp, dir, local_ratio, mult);
          }
        );
    }
    else
    {
        fluxreg_fineareaadd(lobox, loarr, destcomp, // NOLINT(readability-suspicious-call-argument)
                            aarr, farr, srccomp,
                            numcomp, dir, local_ratio, mult);
        fluxreg_fineareaadd(hibox, hiarr, destcomp, // NOLINT(readability-suspicious-call-argument)
                            aarr, farr, srccomp,
                            numcomp, dir, local_ratio, mult);
    }
}

void
FluxRegister::FineSetVal (int              dir,
                          int              boxno,
                          int              destcomp,
                          int              numcomp,
                          Real             val,
                          RunOn            runon) noexcept
{
    BL_ASSERT(destcomp >= 0 && destcomp+numcomp <= ncomp);

    FArrayBox& loreg = bndry[Orientation(dir,Orientation::low)][boxno]; // NOLINT(clang-analyzer-security.ArrayBound)
    BL_ASSERT(numcomp <= loreg.nComp());
    if ((runon == RunOn::Gpu) && Gpu::inLaunchRegion()) {
        loreg.setVal<RunOn::Device>(val, loreg.box(), destcomp, numcomp);
    } else {
        loreg.setVal<RunOn::Host>(val, loreg.box(), destcomp, numcomp);
    }

    FArrayBox& hireg = bndry[Orientation(dir,Orientation::high)][boxno]; // NOLINT(clang-analyzer-security.ArrayBound)
    BL_ASSERT(numcomp <= hireg.nComp());
    if ((runon == RunOn::Gpu) && Gpu::inLaunchRegion()) {
        hireg.setVal<RunOn::Device>(val, hireg.box(), destcomp, numcomp);
    } else {
        hireg.setVal<RunOn::Host>(val, hireg.box(), destcomp, numcomp);
    }
}

void
FluxRegister::Reflux (MultiFab&       mf,
                      const MultiFab& volume,
                      Real            scale,
                      int             scomp,
                      int             dcomp,
                      int             nc,
                      const Geometry& geom)
{
    [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};
    for (OrientationIter fi; fi; ++fi)
    {
        const Orientation& face = fi();
        Reflux(mf, volume, face, scale, scomp, dcomp, nc, geom);
    }
}

void
FluxRegister::Reflux (MultiFab&       mf,
                      const MultiFab& volume,
                      int             dir,
                      Real            scale,
                      int             scomp,
                      int             dcomp,
                      int             nc,
                      const Geometry& geom)
{
    [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};
    for (int s = 0; s < 2; ++s)
    {
        Orientation::Side side = (s==0) ? Orientation::low : Orientation::high;
        Orientation face(dir, side);
        Reflux(mf, volume, face, scale, scomp, dcomp, nc, geom);
    }
}

void
FluxRegister::Reflux (MultiFab&       mf,
                      Real            scale,
                      int             scomp,
                      int             dcomp,
                      int             nc,
                      const Geometry& geom)
{
    Reflux(mf,MultiFab(),scale,scomp,dcomp,nc,geom); // empty volume: dx*dy*dz
}

void
FluxRegister::Reflux (MultiFab&       mf,
                      int             dir,
                      Real            scale,
                      int             scomp,
                      int             dcomp,
                      int             nc,
                      const Geometry& geom)
{
    Reflux(mf,MultiFab(),dir,scale,scomp,dcomp,nc,geom); // empty volume: dx*dy*dz
}

void
FluxRegister::Reflux (MultiFab& mf, const MultiFab& volume, Orientation face,
                      Real scale, int scomp, int dcomp, int nc, const Geometry& geom)
{
    BL_PROFILE("FluxRegister::Reflux()");
    [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};

    int idir = face.coordDir();

    MultiFab flux(amrex::convert(mf.boxArray(), IntVect::TheDimensionVector(idir)),
                  mf.DistributionMap(), nc, 0,
                  MFInfo().SetArena(The_Async_Arena()), mf.Factory());

    const MultiFab& regmf = bndry[face].m_mf; // NOLINT(clang-analyzer-security.ArrayBound)
    if (flux.empty() || regmf.empty()) { return; }

    // Only the faces written by the copy (its CPC dboxes) are read, so flux
    // needs no setVal.  An empty volume MultiFab means constant cell volume.
    const auto& cpc = flux.getCPC(IntVect(0), regmf, IntVect(0), geom.periodicity());
    bndry[face].copyTo(flux, 0, scomp, 0, nc, geom.periodicity()); // NOLINT(clang-analyzer-security.ArrayBound)

    const Real* dx = geom.CellSize();
    const Real cvol = AMREX_D_TERM(dx[0],*dx[1],*dx[2]);

    Vector<FluxRegTag> tags;
    auto add_tag = [&] (FabArrayBase::CopyComTag const& t)
    {
        Box bx(t.dbox.smallEnd(), t.dbox.bigEnd()); // cells on the high side of the faces
        if (face.isLow()) { bx.shift(idir, -1); }  // cells on the low side
        bx &= mf.box(t.dstIndex);
        if (bx.ok()) {
            tags.push_back({mf.array(t.dstIndex), flux.const_array(t.dstIndex),
                            volume.empty() ? Array4<Real const>{} : volume.const_array(t.dstIndex),
                            bx});
#ifdef AMREX_USE_LOOM
            tags.back().afab_set = volume.empty() ? 0 : 1;
#endif
        }
    };
    // With MPI teams, local tags include the destinations of teammates.
    for (auto const& t : *cpc.m_LocTags) {
        if (mf.DistributionMap()[t.dstIndex] == ParallelDescriptor::MyProc()) { add_tag(t); }
    }
    for (auto const& kv : *cpc.m_RcvTags) {
        for (auto const& t : kv.second) { add_tag(t); }
    }

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion()) {
        ParallelFor(tags, [=] AMREX_GPU_DEVICE (int i, int j, int k, FluxRegTag const& tag) noexcept
        {
            amrex::ignore_unused(j,k);
            Box const bx{IntVect(AMREX_D_DECL(i,j,k)),IntVect(AMREX_D_DECL(i,j,k))};
            if (tag.has_area()) {
                fluxreg_reflux(bx, tag.dfab, dcomp, tag.sfab, tag.afab, nc, scale, face);
            } else {
                fluxreg_reflux(bx, tag.dfab, dcomp, tag.sfab, ConstVolume{cvol}, nc, scale, face);
            }
        });
    } else
#endif
    {
        auto const ntags = static_cast<int>(tags.size());
#ifdef AMREX_USE_OMP
#pragma omp parallel for if (cpc.m_threadsafe_loc && cpc.m_threadsafe_rcv)
#endif
        for (int it = 0; it < ntags; ++it) {
            auto const& tag = tags[it];
            if (tag.afab) {
                fluxreg_reflux(tag.dbox, tag.dfab, dcomp, tag.sfab, tag.afab, nc, scale, face);
            } else {
                fluxreg_reflux(tag.dbox, tag.dfab, dcomp, tag.sfab, ConstVolume{cvol}, nc, scale, face);
            }
        }
    }
}

void
FluxRegister::ClearInternalBorders (const Geometry& geom)
{
    [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};
    int nc = this->nComp();
    const Box& domain = geom.Domain();

    Vector<Array4BoxTag<Real> > tags;

    for (int dir = 0; dir < AMREX_SPACEDIM; dir++) {
        Orientation lo(dir, Orientation::low);
        Orientation hi(dir, Orientation::high);

        FabSet& frlo = (*this)[lo];
        FabSet& frhi = (*this)[hi];

        const BoxArray& balo = frlo.boxArray();
        const BoxArray& bahi = frhi.boxArray();

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        {
            for (FabSetIter fsi(frlo); fsi.isValid(); ++fsi) {
                const Box& bx = fsi.validbox();
                const std::vector< std::pair<int,Box> >& isects = bahi.intersections(bx);
                auto const& frarr = frlo[fsi].array();
                for (auto const& is : isects) {
                    if (Gpu::inLaunchRegion()) {
                        tags.emplace_back(Array4BoxTag<Real>{.dfab = frarr, .dbox = is.second});
                    } else {
                        frlo[fsi].setVal<RunOn::Host>(0.0, is.second, 0, nc);
                    }
                }
                if (geom.isPeriodic(dir)) {
                    if (bx.smallEnd(dir) == domain.smallEnd(dir)) {
                        const Box& sbx = amrex::shift(bx, dir, domain.length(dir));
                        const std::vector<std::pair<int,Box> >& isects2 = bahi.intersections(sbx);
                        for (auto const& is : isects2) {
                            const Box& bx2 = amrex::shift(is.second, dir, -domain.length(dir));
                            if (Gpu::inLaunchRegion()) {
                                tags.emplace_back(Array4BoxTag<Real>{.dfab = frarr, .dbox = bx2});
                            } else {
                                frlo[fsi].setVal<RunOn::Host>(0.0, bx2, 0, nc);
                            }
                        }
                    }
                }
            }

            for (FabSetIter fsi(frhi); fsi.isValid(); ++fsi) {
                const Box& bx = fsi.validbox();
                const std::vector< std::pair<int,Box> >& isects = balo.intersections(bx);
                auto const& frarr = frhi[fsi].array();
                for (auto const& is : isects) {
                    if (Gpu::inLaunchRegion()) {
                        tags.emplace_back(Array4BoxTag<Real>{.dfab = frarr, .dbox = is.second});
                    } else {
                        frhi[fsi].setVal<RunOn::Host>(0.0, is.second, 0, nc);
                    }
                }
                if (geom.isPeriodic(dir)) {
                    if (bx.bigEnd(dir) == domain.bigEnd(dir)+1) { // nodal in dir
                        const Box& sbx = amrex::shift(bx, dir, -domain.length(dir));
                        const std::vector<std::pair<int,Box> >& isects2 = balo.intersections(sbx);
                        for (auto const& is : isects2) {
                            const Box& bx2 = amrex::shift(is.second, dir, domain.length(dir));
                            if (Gpu::inLaunchRegion()) {
                                tags.emplace_back(Array4BoxTag<Real>{.dfab = frarr, .dbox = bx2});
                            } else {
                                frhi[fsi].setVal<RunOn::Host>(0.0, bx2, 0, nc);
                            }
                        }
                    }
                }
            }
        }
    }

#ifdef AMREX_USE_GPU
    ParallelFor(tags, nc,
    [=] AMREX_GPU_DEVICE (int i, int j, int k, int n, Array4BoxTag<Real> const& tag)
    {
        tag.dfab(i,j,k,n) = 0.0;
    });
#endif
}

void
FluxRegister::OverwriteFlux (Array<MultiFab*,AMREX_SPACEDIM> const& crse_fluxes,
                             Real scale, int srccomp, int destcomp, int numcomp,
                             const Geometry& crse_geom)
{
    BL_PROFILE("FluxRegister::OverwriteFlux()");
    [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};

    const auto& cperiod = crse_geom.periodicity();

    Box cdomain = crse_geom.Domain();
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
        if (crse_geom.isPeriodic(idim)) { cdomain.grow(idim, 1); }
    }

    bool run_on_gpu = Gpu::inLaunchRegion();
    amrex::ignore_unused(run_on_gpu);

    // cell-centered mask:
    constexpr int crse_cell = 0;
    constexpr int fine_cell = 1; // covered by fine
    constexpr int phbc_cell = 2;
    const BoxArray& cba = amrex::convert(crse_fluxes[0]->boxArray(), IntVect::TheCellVector());
    iMultiFab cc_mask(cba, crse_fluxes[0]->DistributionMap(), 1, 1,
                      MFInfo().SetArena(The_Async_Arena()));

    bool inited = false;
#ifdef AMREX_USE_GPU
    if (run_on_gpu && cc_mask.isFusingCandidate()) {
        auto const& ma = cc_mask.arrays();
        ParallelFor(cc_mask, IntVect(1),
        [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
        {
            if (cdomain.contains(i,j,k)) {
                ma[box_no](i,j,k) = crse_cell;
            } else {
                ma[box_no](i,j,k) = phbc_cell;
            }
        });
        // No need to call streamSynchronize here
        inited = true;
    }
#endif

    {
        const std::vector<IntVect>& pshifts = cperiod.shiftIntVect();
        Vector<Array4BoxTag<int> > tags;
        amrex::ignore_unused(tags);

#ifdef AMREX_USE_OMP
#pragma omp parallel if (!run_on_gpu)
#endif
        {
            std::vector< std::pair<int,Box> > isects;

            for (MFIter mfi(cc_mask); mfi.isValid(); ++mfi)
            {
                auto const& fab = cc_mask.array(mfi);
                const Box& bx = mfi.fabbox();

                if (!inited) {
                    AMREX_HOST_DEVICE_PARALLEL_FOR_3D(bx, i, j, k,
                    {
                        if (cdomain.contains(i,j,k)) {
                            fab(i,j,k) = crse_cell;
                        } else {
                            fab(i,j,k) = phbc_cell;
                        }
                    });
                }

                for (const auto& iv : pshifts)
                {
                    grids.intersections(bx+iv, isects);
                    for (const auto& is : isects)
                    {
                        Box const& b = is.second-iv;
#ifdef AMREX_USE_GPU
                        if (run_on_gpu) {
                            tags.push_back(Array4BoxTag<int>{.dfab = fab, .dbox = b});
                        } else
#endif
                        {
                            cc_mask[mfi].setVal<RunOn::Host>(fine_cell, b, 0, 1);
                        }
                    }
                }
            }
        }

#ifdef AMREX_USE_GPU
        amrex::ParallelFor(tags, 1,
        [=] AMREX_GPU_DEVICE (int i, int j, int k, int n,
                              Array4BoxTag<int> const& tag) noexcept
        {
            tag.dfab(i,j,k,n) = fine_cell;
        });
#endif
    }

    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim)
    {
        MultiFab& crse_flux = *crse_fluxes[idim];
        MultiFab fine_flux(crse_flux.boxArray(), crse_flux.DistributionMap(),
                           numcomp, 0, MFInfo().SetArena(The_Async_Arena()));
        fine_flux.setVal(0.0);

        Orientation lo_face(idim, Orientation::low);
        Orientation hi_face(idim, Orientation::high);

        bndry[lo_face].copyTo(fine_flux, 0, srccomp, 0, numcomp, cperiod);
        bndry[hi_face].plusTo(fine_flux, 0, srccomp, 0, numcomp, cperiod);

#ifdef AMREX_USE_OMP
#pragma omp parallel if (!run_on_gpu)
#endif
        for (MFIter mfi(crse_flux,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.tilebox();
            auto const& cflx = crse_flux[mfi].array(destcomp);
            auto const& fflx = fine_flux[mfi].const_array();
            auto const& msk = cc_mask[mfi].const_array();
            if (idim == 0) {
                AMREX_HOST_DEVICE_FOR_4D(bx, numcomp, i, j, k, n,
                {
                    if ( (msk(i-1,j,k) == crse_cell && msk(i,j,k) == fine_cell) ||
                         (msk(i-1,j,k) == fine_cell && msk(i,j,k) == crse_cell) ) {
                        cflx(i,j,k,n) = scale*fflx(i,j,k,n);
                    }
                });
            } else if (idim == 1) {
                AMREX_HOST_DEVICE_FOR_4D(bx, numcomp, i, j, k, n,
                {
                    if ( (msk(i,j-1,k) == crse_cell && msk(i,j,k) == fine_cell) ||
                         (msk(i,j-1,k) == fine_cell && msk(i,j,k) == crse_cell) ) {
                        cflx(i,j,k,n) = scale*fflx(i,j,k,n);
                    }
                });
            } else if(idim == 2) {
                AMREX_HOST_DEVICE_FOR_4D(bx, numcomp, i, j, k, n,
                {
                    if ( (msk(i,j,k-1) == crse_cell && msk(i,j,k) == fine_cell) ||
                         (msk(i,j,k-1) == fine_cell && msk(i,j,k) == crse_cell) ) {
                        cflx(i,j,k,n) = scale*fflx(i,j,k,n);
                    }
                });
            }
        }
    }
}

void
FluxRegister::write (const std::string& name, std::ostream& os) const
{
    if (ParallelDescriptor::IOProcessor())
    {
        os << ratio      << '\n';
        os << fine_level << '\n';
        os << ncomp      << '\n';
    }

    const BndryRegister* br = this;

    br->write(name,os);
}


void
FluxRegister::read (const std::string& name, std::istream& is)
{
    if (ncomp < 0) {
        amrex::Abort("FluxRegister::read: FluxRegister not defined");
    }

    IntVect ratio_in;
    int fine_level_in;
    int ncomp_in;

    is >> ratio_in;
    is >> fine_level_in;
    is >> ncomp_in;

    if (ratio_in != ratio || fine_level_in != fine_level || ncomp_in != ncomp) {
        amrex::Abort("FluxRegister::read: predefined FluxRegister does not match the one in istream");
    }

    BndryRegister* br = this;

    br->read(name,is);
}

}
