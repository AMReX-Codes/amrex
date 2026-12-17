#ifndef AMREX_YAFLUXREGISTER_H_
#define AMREX_YAFLUXREGISTER_H_
#include <AMReX_Config.H>

#include <AMReX_MultiFab.H>
#include <AMReX_iMultiFab.H>
#include <AMReX_Geometry.H>
#include <AMReX_YAFluxRegister_K.H>

/**
 * \file AMReX_YAFluxRegister.H
 * \brief Yet-another flux register for refluxing.
 */

#ifdef AMREX_USE_OMP
#include <omp.h>
#endif

namespace amrex {

/// \cond DOXYGEN_IGNORE
namespace detail {
    //! A coarse box with work, or a crse/fine patch slab next to fine box fli
    struct YAFluxRegWorkTag {
        Box bx;
        int li;      //!< local index in the coarse data or the crse/fine patches
        int fli;     //!< local index of the fine box
        int dirside; //!< 2*direction+side of the slab
        [[nodiscard]] AMREX_GPU_HOST_DEVICE
        Box const& box () const noexcept { return bx; }
    };
}
/// \endcond

/**
  YAFluxRegister is yet another Flux Register for refluxing.

  At the beginning of a coarse step, `reset()` is called.  In MFIter
  for the coarse level advance, `CrseAdd` is called with coarse flux.
  The flux is not scaled.  In MFIter for the fine level advance,
  `FineAdd` is called.  After the fine level finished its time steps,
  `Reflux` is called to update the coarse cells next to the
  coarse/fine boundary.
*/
template <typename MF>
class YAFluxRegisterT
{
public:

    using T = typename MF::value_type;
    using FAB = typename MF::fab_type;

    //! Construct an empty register; call define() before use.
    YAFluxRegisterT () = default;

    /**
     * \brief Fully construct the register for a fine level.
     *
     * \param fba       Fine BoxArray.
     * \param cba       Coarse BoxArray.
     * \param fdm       Distribution mapping for fine grids.
     * \param cdm       Distribution mapping for coarse grids.
     * \param fgeom     Fine Geometry.
     * \param cgeom     Coarse Geometry.
     * \param ref_ratio Refinement ratio between fine and coarse.
     * \param fine_lev  Fine AMR level index.
     * \param nvar      Number of components.
     */
    YAFluxRegisterT (const BoxArray& fba, const BoxArray& cba,
                     const DistributionMapping& fdm, const DistributionMapping& cdm,
                     const Geometry& fgeom, const Geometry& cgeom,
                     const IntVect& ref_ratio, int fine_lev, int nvar);

    //! Define the register using the same arguments as the constructor.
    void define (const BoxArray& fba, const BoxArray& cba,
                 const DistributionMapping& fdm, const DistributionMapping& cdm,
                 const Geometry& fgeom, const Geometry& cgeom,
                 const IntVect& ref_ratio, int fine_lev, int nvar);

    //! Reset stored fluxes and flags before a coarse advance.
    void reset ();

    //! Deallocate all data and reset to default-constructed state.
    void clear ();

    /**
     * \brief Add coarse-level fluxes for the tile indicated by \p mfi.
     *
     * \param mfi   Iterator describing the coarse tile.
     * \param flux  Array of per-direction flux FABs.
     * \param dx    Cell spacing array.
     * \param dt    Coarse timestep (with sign).
     * \param runon Execution context (host/device).
     */
    void CrseAdd (const MFIter& mfi,
                  const std::array<FAB const*, AMREX_SPACEDIM>& flux,
                  const Real* dx, Real dt, RunOn runon) noexcept;

    /**
     * \brief Add coarse-level fluxes with component slicing.
     *
     * \param mfi      Iterator describing the coarse tile.
     * \param flux     Array of per-direction flux FABs.
     * \param dx       Cell spacing array.
     * \param dt       Coarse timestep.
     * \param srccomp  Starting component in the fluxes.
     * \param destcomp Destination component in the register.
     * \param numcomp  Number of components.
     * \param runon    Execution context (host/device).
     */
    void CrseAdd (const MFIter& mfi,
                  const std::array<FAB const*, AMREX_SPACEDIM>& flux,
                  const Real* dx, Real dt, int srccomp, int destcomp,
                  int numcomp, RunOn runon) noexcept;

    /**
     * \brief Add fine-level fluxes for the tile identified by \p mfi.
     *
     * \param mfi   Iterator describing the fine tile.
     * \param flux  Array of per-direction flux FABs.
     * \param dx    Fine cell spacing array.
     * \param dt    Fine timestep (per substep).
     * \param runon Execution context (host/device).
     */
    void FineAdd (const MFIter& mfi,
                  const std::array<FAB const*, AMREX_SPACEDIM>& flux,
                  const Real* dx, Real dt, RunOn runon) noexcept;

    /**
     * \brief Add fine-level fluxes with component slicing.
     *
     * \param mfi      Iterator describing the fine tile.
     * \param a_flux   Array of per-direction flux FABs.
     * \param dx       Fine cell spacing array.
     * \param dt       Fine timestep.
     * \param srccomp  Starting component in the fluxes.
     * \param destcomp Destination component in the register.
     * \param numcomp  Number of components.
     * \param runon    Execution context (host/device).
     */
    void FineAdd (const MFIter& mfi,
                  const std::array<FAB const*, AMREX_SPACEDIM>& a_flux,
                  const Real* dx, Real dt, int srccomp, int destcomp,
                  int numcomp, RunOn runon) noexcept;

    /**
     * \brief Add coarse-level fluxes computed by a function, for all coarse boxes at once.
     *
     * \p f(box_no, dir, i, j, k, n) returns component \p n of the flux in
     * direction \p dir on face (i,j,k) of the coarse box with local index
     * \p box_no (k is 0 in 2D). It is called only for the coarse faces on
     * the coarse/fine boundary. In GPU builds it runs on the device, so \p f
     * must be callable there.
     *
     * \param f        Flux function.
     * \param dx       Cell spacing array.
     * \param dt       Coarse timestep (with sign).
     * \param destcomp Destination component in the register.
     * \param numcomp  Number of components.
     */
    template <typename F>
    void CrseAdd (F const& f, const Real* dx, Real dt, int destcomp, int numcomp);

    /**
     * \brief Add fine-level fluxes computed by a function, for all fine boxes at once.
     *
     * \p f(box_no, dir, i, j, k, n) returns component \p n of the flux in
     * direction \p dir on face (i,j,k) of the fine box with local index
     * \p box_no (k is 0 in 2D). It is called only for the fine faces on the
     * coarse/fine boundary. In GPU builds it runs on the device, so \p f
     * must be callable there.
     *
     * \param f        Flux function.
     * \param dx       Fine cell spacing array.
     * \param dt       Fine timestep (per substep).
     * \param destcomp Destination component in the register.
     * \param numcomp  Number of components.
     */
    template <typename F>
    void FineAdd (F const& f, const Real* dx, Real dt, int destcomp, int numcomp);

    /**
     * \brief Apply the accumulated flux divergence to the coarse MultiFab \p state.
     *
     * \param state Coarse solution MultiFab to update.
     * \param dc    Destination component offset.
     */
    void Reflux (MF& state, int dc = 0);

    //! Component-aware version of Reflux writing components [destcomp,destcomp+numcomp).
    void Reflux (MF& state, int srccomp, int destcomp, int numcomp);

    //! Return true if coarse tile \p mfi abuts a coarse/fine boundary.
    bool CrseHasWork (const MFIter& mfi) const noexcept {
        return m_crse_fab_flag[mfi.LocalIndex()] != crse_cell;
    }

    //! Return true if fine tile \p mfi has flux registers to update.
    bool FineHasWork (const MFIter& mfi) const noexcept {
        return !(m_cfp_fab[mfi.LocalIndex()].empty());
    }

    //! Mutable access to fine-side accumulation data.
    MF& getFineData ();

    //! Mutable access to coarse-side accumulation data.
    MF& getCrseData ();

    enum CellType : int {
        // must be same as in AMReX_YAFluxRegiser_K.H
        crse_cell = 0, crse_fine_boundary_cell, fine_cell
    };

    //! For curvilinear coordinates only, where the supplied flux has already
    //! been multiplied by area. Provide the coarse-volume MultiFab \p cvol and
    //! keep it alive for the register lifetime (YAFluxRegister does not copy it).
    void setCrseVolume (MF const* cvol) { m_cvol = cvol; }

    //! Enable deterministic mode for GPU operations via \p flag (uses deterministic reductions).
    void setDeterministic (bool flag) { m_deterministic = flag; }
    [[nodiscard]] bool getDeterministic () const { return m_deterministic; }

protected:

    MF m_crse_data;
    iMultiFab m_crse_flag;
    Vector<int> m_crse_fab_flag;

    MF m_cfpatch;                   //!< This is built on crse/fine patches
    MF m_cfp_mask;
    Vector<Vector<FAB*> > m_cfp_fab;  //!< The size of this is (# of local fine grids (# of crse/fine patches for that grid))
    Vector<int> m_cfp_localindex;

    Vector<detail::YAFluxRegWorkTag> m_cfp_tags;   //!< crse/fine patch slabs for the MultiFab-level FineAdd
    TagVector<detail::YAFluxRegWorkTag> m_crse_tv; //!< GPU copies, built on first use
    TagVector<detail::YAFluxRegWorkTag> m_cfp_tv;

    Geometry m_fine_geom;
    Geometry m_crse_geom;

    IntVect m_ratio;
    int m_fine_level;
    int m_ncomp;

    MF const* m_cvol = nullptr;
    bool m_deterministic = false;
};

template <typename MF>
YAFluxRegisterT<MF>::YAFluxRegisterT (const BoxArray& fba, const BoxArray& cba,
                                      const DistributionMapping& fdm, const DistributionMapping& cdm,
                                      const Geometry& fgeom, const Geometry& cgeom,
                                      const IntVect& ref_ratio, int fine_lev, int nvar)
{
    define(fba, cba, fdm, cdm, fgeom, cgeom, ref_ratio, fine_lev, nvar);
}

template <typename MF>
void
YAFluxRegisterT<MF>::define (const BoxArray& fba, const BoxArray& cba,
                             const DistributionMapping& fdm, const DistributionMapping& cdm,
                             const Geometry& fgeom, const Geometry& cgeom,
                             const IntVect& ref_ratio, int fine_lev, int nvar)
{
    clear();
    m_fine_geom = fgeom;
    m_crse_geom = cgeom;
    m_ratio = ref_ratio;
    m_fine_level = fine_lev;
    m_ncomp = nvar;

    m_crse_data.define(cba, cdm, nvar, 0);

    m_crse_flag.define(cba, cdm, 1, 1);

    const auto& cperiod = m_crse_geom.periodicity();
    const std::vector<IntVect>& pshifts = cperiod.shiftIntVect();

    BoxArray cfba = fba;
    cfba.coarsen(ref_ratio);

    Box cdomain = m_crse_geom.Domain();
    for (int idim=0; idim < AMREX_SPACEDIM; ++idim) {
        if (m_crse_geom.isPeriodic(idim)) {
            cdomain.grow(idim,1);
        }
    }

    m_crse_fab_flag.resize(m_crse_flag.local_size(), crse_cell);

    m_crse_flag.setVal(crse_cell);
    {
        iMultiFab foo(cfba, fdm, 1, 1, MFInfo().SetAlloc(false));
        const FabArrayBase::CPC& cpc1 = m_crse_flag.getCPC(IntVect(1), foo, IntVect(1), cperiod);
        m_crse_flag.setVal(crse_fine_boundary_cell, cpc1, 0, 1);
        const FabArrayBase::CPC& cpc0 = m_crse_flag.getCPC(IntVect(1), foo, IntVect(0), cperiod);
        m_crse_flag.setVal(fine_cell, cpc0, 0, 1);
        auto recv_layout_mask = m_crse_flag.RecvLayoutMask(cpc0);
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(m_crse_flag); mfi.isValid(); ++mfi) {
            if (recv_layout_mask[mfi]) {
                m_crse_fab_flag[mfi.LocalIndex()] = fine_cell;
            }
        }
    }

    BoxList cfp_bl;
    Vector<int> cfp_procmap;
    int nlocal = 0;
    const int myproc = ParallelDescriptor::MyProc();
    const auto n_cfba = static_cast<int>(cfba.size());
    cfba.uniqify();

#ifdef AMREX_USE_OMP

    const int nthreads = omp_get_max_threads();
    Vector<BoxList> bl_priv(nthreads, BoxList());
    Vector<Vector<int> > procmap_priv(nthreads);
    Vector<Vector<int> > localindex_priv(nthreads);
#pragma omp parallel
    {
        BoxList bl_tmp;
        const int tid = omp_get_thread_num();
        BoxList& bl = bl_priv[tid];
        Vector<int>& pmp = procmap_priv[tid];
        Vector<int>& lid = localindex_priv[tid];
#pragma omp for
        for (int i = 0; i < n_cfba; ++i)
        {
            Box bx = amrex::grow(cfba[i], 1);
            bx &= cdomain;

            cfba.complementIn(bl_tmp, bx);
            const auto ntmp = static_cast<int>(bl_tmp.size());
            bl.join(bl_tmp);

            int proc = fdm[i];
            for (int j = 0; j < ntmp; ++j) {
                pmp.push_back(proc);
            }

            if (proc == myproc) {
                lid.push_back(ntmp);
            }
        }
    }

    for (auto const& bl : bl_priv) {
        cfp_bl.join(bl);
    }

    for (auto const& pmp : procmap_priv) {
        cfp_procmap.insert(std::end(cfp_procmap), std::begin(pmp), std::end(pmp));
    }

    for (auto& lid : localindex_priv) {
        for (int nl : lid) {
            for (int j = 0; j < nl; ++j) {
                m_cfp_localindex.push_back(nlocal);
            }
            ++nlocal;
        }
    }

#else

    BoxList bl_tmp;
    for (int i = 0; i < n_cfba; ++i)
    {
        Box bx = amrex::grow(cfba[i], 1);
        bx &= cdomain;

        cfba.complementIn(bl_tmp, bx);
        const auto ntmp = static_cast<int>(bl_tmp.size());
        cfp_bl.join(bl_tmp);

        int proc = fdm[i];
        for (int j = 0; j < ntmp; ++j) {
            cfp_procmap.push_back(proc);
        }

        if (proc == myproc) {
            for (int j = 0; j < ntmp; ++j) {
                m_cfp_localindex.push_back(nlocal);  // This Array store local index in fine ba/dm.
            }                                        // Its size is local size of cfp.
            ++nlocal;
        }
    }

#endif

    // It's safe even if cfp_bl is empty.

    BoxArray cfp_ba(std::move(cfp_bl));
    DistributionMapping cfp_dm(std::move(cfp_procmap));
    m_cfpatch.define(cfp_ba, cfp_dm, nvar, 0);

    m_cfp_fab.resize(nlocal);
    for (MFIter mfi(m_cfpatch); mfi.isValid(); ++mfi)
    {
        const int li = mfi.LocalIndex();
        const int flgi = m_cfp_localindex[li];
        FAB& fab = m_cfpatch[mfi];
        m_cfp_fab[flgi].push_back(&fab);
    }

    {
        Vector<Box> lcfba; // coarsened local fine boxes in local index order
        for (int i = 0; i < n_cfba; ++i) {
            if (fdm[i] == myproc) { lcfba.push_back(cfba[i]); }
        }
        for (MFIter mfi(m_cfpatch); mfi.isValid(); ++mfi) {
            const int li = mfi.LocalIndex();
            const int fli = m_cfp_localindex[li];
            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                for (int side = 0; side < 2; ++side) {
                    Box b = (side == 0) ? amrex::adjCellLo(lcfba[fli], idim)
                                        : amrex::adjCellHi(lcfba[fli], idim);
                    b &= mfi.validbox();
                    if (b.ok()) {
                        m_cfp_tags.push_back(detail::YAFluxRegWorkTag{.bx=b, .li=li, .fli=fli,
                                                                      .dirside=idim*2+side});
                    }
                }
            }
        }
    }

    bool is_periodic = m_fine_geom.isAnyPeriodic();
    if (is_periodic) {
        m_cfp_mask.define(cfp_ba, cfp_dm, 1, 0);
        m_cfp_mask.setVal(T(1.0));

        Vector<Array4BoxTag<T> > tags;

        bool run_on_gpu = Gpu::inLaunchRegion();
        amrex::ignore_unused(run_on_gpu, tags);

        const Box& domainbox = m_crse_geom.Domain();

#ifdef AMREX_USE_OMP
#pragma omp parallel if (!run_on_gpu)
#endif
        {
            std::vector< std::pair<int,Box> > isects;

            for (MFIter mfi(m_cfp_mask); mfi.isValid(); ++mfi)
            {
                const Box& bx = mfi.fabbox();
                if (!domainbox.contains(bx))  // part of the box is outside periodic boundary
                {
                    FAB& fab = m_cfp_mask[mfi];
#ifdef AMREX_USE_GPU
                    auto const& arr = m_cfp_mask.array(mfi);
#endif
                    for (const auto& iv : pshifts)
                    {
                        if (iv != IntVect::TheZeroVector())
                        {
                            cfba.intersections(bx+iv, isects);
                            for (const auto& is : isects)
                            {
                                const Box& ibx = is.second - iv;
#ifdef AMREX_USE_GPU
                                if (run_on_gpu) {
                                    tags.push_back(Array4BoxTag<T>{.dfab = arr, .dbox = ibx});
                                } else
#endif
                                {
                                    fab.template setVal<RunOn::Host>(T(0.0), ibx);
                                }
                            }
                        }
                    }
                }
            }
        }

#ifdef AMREX_USE_GPU
        amrex::ParallelFor(tags, 1,
        [=] AMREX_GPU_DEVICE (int i, int j, int k, int n, Array4BoxTag<T> const& tag) noexcept
        {
            tag.dfab(i,j,k,n) = T(0);
        });
        if (!Gpu::inNoSyncRegion()) { Gpu::streamSynchronize(); }
#endif
    }
}

template <typename MF>
void
YAFluxRegisterT<MF>::reset ()
{
    m_crse_data.setVal(T(0.0));
    m_cfpatch.setVal(T(0.0));
}

template <typename MF>
void
YAFluxRegisterT<MF>::clear ()
{
    // Keep m_deterministic — it is a behavioral preference (how GPU
    // reductions are done), not tied to the geometry or BoxArrays being
    // defined.  Preserving it avoids surprising the user who set it once.
    //
    // m_deterministic is not reset here.

    m_cvol = nullptr;
    m_ncomp = 0;
    m_fine_level = 0;
    m_ratio = IntVect(1);
    m_crse_geom = Geometry();
    m_fine_geom = Geometry();

    m_cfp_tv.undefine();
    m_crse_tv.undefine();
    m_cfp_tags.clear();
    m_cfp_localindex.clear();
    m_cfp_fab.clear();
    m_cfp_mask.clear();
    m_cfpatch.clear();
    m_crse_fab_flag.clear();
    m_crse_flag.clear();
    m_crse_data.clear();
}

template <typename MF>
void
YAFluxRegisterT<MF>::CrseAdd (const MFIter& mfi,
                              const std::array<FAB const*, AMREX_SPACEDIM>& flux,
                              const Real* dx, Real dt, RunOn runon) noexcept
{
    BL_ASSERT(m_crse_data.nComp() == flux[0]->nComp());
    int srccomp = 0;
    int destcomp = 0;
    int  numcomp = m_crse_data.nComp();
    CrseAdd(mfi, flux, dx, dt, srccomp, destcomp, numcomp, runon);
}

template <typename MF>
void
YAFluxRegisterT<MF>::CrseAdd (const MFIter& mfi,
                              const std::array<FAB const*, AMREX_SPACEDIM>& flux,
                              const Real* dx, Real dt, int srccomp, int destcomp,
                              int numcomp, RunOn runon) noexcept
{
    BL_ASSERT(m_crse_data.nComp() >= destcomp+numcomp &&
              flux[0]->nComp()    >=  srccomp+numcomp);

    //
    // We assume that the fluxes have been passed in starting at component srccomp
    // "destcomp" refers to the indexing in the arrays internal to the EBFluxRegister
    //

    if (m_crse_fab_flag[mfi.LocalIndex()] == crse_cell) {
        return;  // this coarse fab is not close to fine fabs.
    }

    const Box& bx = mfi.tilebox();
    AMREX_D_TERM(auto dtdx = static_cast<T>(dt/dx[0]);,
                 auto dtdy = static_cast<T>(dt/dx[1]);,
                 auto dtdz = static_cast<T>(dt/dx[2]););
    AMREX_D_TERM(FAB const* fx = flux[0];,
                 FAB const* fy = flux[1];,
                 FAB const* fz = flux[2];);

    if (m_cvol) {
        AMREX_D_TERM(dtdx = T(dt);, dtdy = T(dt);, dtdz = T(dt););
    }

    auto dest_arr   = m_crse_data.array(mfi,destcomp);
    auto const flag = m_crse_flag.const_array(mfi);

    AMREX_D_TERM(Array4<T const> fxarr = fx->const_array(srccomp);,
                 Array4<T const> fyarr = fy->const_array(srccomp);,
                 Array4<T const> fzarr = fz->const_array(srccomp););

    AMREX_LAUNCH_HOST_DEVICE_LAMBDA_FLAG ( runon, bx, tbx,
    {
        yafluxreg_crseadd(tbx, dest_arr, flag, AMREX_D_DECL(fxarr,fyarr,fzarr),
                          AMREX_D_DECL(dtdx,dtdy,dtdz),numcomp);
    });
}

template <typename MF>
void
YAFluxRegisterT<MF>::FineAdd (const MFIter& mfi,
                              const std::array<FAB const*, AMREX_SPACEDIM>& flux,
                              const Real* dx, Real dt, RunOn runon) noexcept
{
    BL_ASSERT(m_crse_data.nComp() == flux[0]->nComp());
    int srccomp = 0;
    int destcomp = 0;
    int  numcomp = m_crse_data.nComp();
    FineAdd(mfi, flux, dx, dt, srccomp, destcomp, numcomp, runon);
}

template <typename MF>
void
YAFluxRegisterT<MF>::FineAdd (const MFIter& mfi,
                              const std::array<FAB const*, AMREX_SPACEDIM>& a_flux,
                              const Real* dx, Real dt, int srccomp, int destcomp,
                              int numcomp, RunOn runon) noexcept
{
    BL_ASSERT(m_cfpatch.nComp() >= destcomp+numcomp &&
              a_flux[0]->nComp() >= srccomp+numcomp);

    //
    // We assume that the fluxes have been passed in starting at component srccomp
    // "destcomp" refers to the indexing in the arrays internal to the EBFluxRegister
    //
    const int li = mfi.LocalIndex();
    Vector<FAB*>& cfp_fabs = m_cfp_fab[li];
    if (cfp_fabs.empty()) { return; }

    const Box& tbx = mfi.tilebox();
    const Box& bx = amrex::coarsen(tbx, m_ratio);
    const Box& fbx = amrex::refine(bx, m_ratio);

    const T ratio = static_cast<T>(AMREX_D_TERM(m_ratio[0],*m_ratio[1],*m_ratio[2]));
    std::array<T,AMREX_SPACEDIM> dtdx{{AMREX_D_DECL(static_cast<T>(dt/(dx[0]*ratio)),
                                                    static_cast<T>(dt/(dx[1]*ratio)),
                                                    static_cast<T>(dt/(dx[2]*ratio)))}};
    const Dim3 rr = m_ratio.dim3();

    if (m_cvol) {
        for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
            dtdx[idim] = T(dt);
        }
    }

    int fluxcomp = srccomp;
    std::array<FAB const*,AMREX_SPACEDIM> flux{{AMREX_D_DECL(a_flux[0],a_flux[1],a_flux[2])}};
    bool use_gpu = (runon == RunOn::Gpu) && Gpu::inLaunchRegion();
    amrex::ignore_unused(use_gpu);
    std::array<FAB,AMREX_SPACEDIM> ftmp;
    if (fbx != tbx) {
        AMREX_ASSERT(!use_gpu);
        for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
            const Box& b = amrex::surroundingNodes(fbx,idim);
            ftmp[idim].resize(b,numcomp);
            ftmp[idim].template setVal<RunOn::Host>(T(0.0));
            // Only the tile's faces; a_flux may be larger than the tile.
            ftmp[idim].template copy<RunOn::Host>(*a_flux[idim], amrex::surroundingNodes(tbx,idim),
                                                  SrcComp{srccomp}, DestComp{0}, NumComps{numcomp});
            flux[idim] = &ftmp[idim];
            fluxcomp = 0;
        }
    }

    AMREX_ASSERT(bx.cellCentered());

    for (int idim=0; idim < AMREX_SPACEDIM; ++idim)
    {
        const Box& lobx = amrex::adjCellLo(bx, idim);
        const Box& hibx = amrex::adjCellHi(bx, idim);
        FAB const* f = flux[idim];
        for (FAB* cfp : cfp_fabs)
        {
            {
                const Box& lobx_is = lobx & cfp->box();
                const int side = 0;
                if (lobx_is.ok())
                {
                    auto d = cfp->array(destcomp);
                    auto dtdxs = dtdx[idim];
                    int dirside = idim*2+side;
                    Array4<T const> farr = f->const_array(fluxcomp);
                    AMREX_LAUNCH_HOST_DEVICE_LAMBDA_FLAG(runon, lobx_is, tmpbox,
                    {
                        yafluxreg_fineadd(tmpbox, d, farr, dtdxs, numcomp, dirside, rr);
                    });
                }
            }
            {
                const Box& hibx_is = hibx & cfp->box();
                const int side = 1;
                if (hibx_is.ok())
                {
                    auto d = cfp->array(destcomp);
                    auto dtdxs = dtdx[idim];
                    int dirside = idim*2+side;
                    Array4<T const> farr = f->const_array(fluxcomp);
                    AMREX_LAUNCH_HOST_DEVICE_LAMBDA_FLAG(runon, hibx_is, tmpbox,
                    {
                        yafluxreg_fineadd(tmpbox, d, farr, dtdxs, numcomp, dirside, rr);
                    });
                }
            }
        }
    }
}

template <typename MF>
template <typename F>
void
YAFluxRegisterT<MF>::CrseAdd (F const& f, const Real* dx, Real dt, int destcomp, int numcomp)
{
    BL_ASSERT(m_crse_data.nComp() >= destcomp+numcomp);

    AMREX_D_TERM(auto dtdx = static_cast<T>(dt/dx[0]);,
                 auto dtdy = static_cast<T>(dt/dx[1]);,
                 auto dtdz = static_cast<T>(dt/dx[2]););
    if (m_cvol) {
        AMREX_D_TERM(dtdx = T(dt);, dtdy = T(dt);, dtdz = T(dt););
    }

#ifdef AMREX_USE_GPU
    if (!m_crse_tv.is_defined()) {
        Vector<detail::YAFluxRegWorkTag> tags;
        for (MFIter mfi(m_crse_data); mfi.isValid(); ++mfi) {
            if (m_crse_fab_flag[mfi.LocalIndex()] != crse_cell) {
                tags.push_back(detail::YAFluxRegWorkTag{.bx=mfi.validbox(), .li=mfi.LocalIndex(),
                                                        .fli=-1, .dirside=-1});
            }
        }
        m_crse_tv.define(tags);
    }
    auto const& dst = m_crse_data.arrays();
    auto const& flag = m_crse_flag.const_arrays();
    ParallelFor(m_crse_tv, [=] AMREX_GPU_DEVICE (int i, int j, int k, detail::YAFluxRegWorkTag const& tag) noexcept
    {
        const int li = tag.li;
        auto fdir = [=] (int dir) {
            return [=] (int ii, int jj, int kk, int n) { return f(li, dir, ii, jj, kk, n); };
        };
        amrex::ignore_unused(j,k);
        const IntVect iv(AMREX_D_DECL(i,j,k));
        yafluxreg_crseadd(Box(iv,iv), Array4<T>(dst[li],destcomp), flag[li],
                          AMREX_D_DECL(fdir(0),fdir(1),fdir(2)),
                          AMREX_D_DECL(dtdx,dtdy,dtdz), numcomp);
    });
    if (!Gpu::inNoSyncRegion()) { Gpu::streamSynchronize(); }
#else
#ifdef AMREX_USE_OMP
#pragma omp parallel
#endif
    for (MFIter mfi(m_crse_data, MFItInfo().EnableTiling().SetDynamic(true)); mfi.isValid(); ++mfi)
    {
        const int li = mfi.LocalIndex();
        if (m_crse_fab_flag[li] != crse_cell) {
            auto fdir = [&] (int dir) {
                return [&,dir] (int ii, int jj, int kk, int n) { return f(li, dir, ii, jj, kk, n); };
            };
            yafluxreg_crseadd(mfi.tilebox(), m_crse_data.array(mfi,destcomp),
                              m_crse_flag.const_array(mfi),
                              AMREX_D_DECL(fdir(0),fdir(1),fdir(2)),
                              AMREX_D_DECL(dtdx,dtdy,dtdz), numcomp);
        }
    }
#endif
}

template <typename MF>
template <typename F>
void
YAFluxRegisterT<MF>::FineAdd (F const& f, const Real* dx, Real dt, int destcomp, int numcomp)
{
    BL_ASSERT(m_cfpatch.nComp() >= destcomp+numcomp);

    const T ratio = static_cast<T>(AMREX_D_TERM(m_ratio[0],*m_ratio[1],*m_ratio[2]));
    GpuArray<T,AMREX_SPACEDIM> dtdx{AMREX_D_DECL(static_cast<T>(dt/(dx[0]*ratio)),
                                                 static_cast<T>(dt/(dx[1]*ratio)),
                                                 static_cast<T>(dt/(dx[2]*ratio)))};
    const Dim3 rr = m_ratio.dim3();

    if (m_cvol) {
        for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
            dtdx[idim] = T(dt);
        }
    }

#ifdef AMREX_USE_GPU
    if (!m_cfp_tv.is_defined()) { m_cfp_tv.define(m_cfp_tags); }
    auto const& dst = m_cfpatch.arrays();
    ParallelFor(m_cfp_tv, [=] AMREX_GPU_DEVICE (int i, int j, int k, detail::YAFluxRegWorkTag const& tag) noexcept
    {
        const int fli = tag.fli;
        const int dir = tag.dirside/2;
        amrex::ignore_unused(j,k);
        const IntVect iv(AMREX_D_DECL(i,j,k));
        yafluxreg_fineadd(Box(iv,iv), Array4<T>(dst[tag.li],destcomp),
                          [=] (int ii, int jj, int kk, int n) { return f(fli, dir, ii, jj, kk, n); },
                          dtdx[dir], numcomp, tag.dirside, rr);
    });
    if (!Gpu::inNoSyncRegion()) { Gpu::streamSynchronize(); }
#else
    const auto ntags = static_cast<int>(m_cfp_tags.size());
#ifdef AMREX_USE_OMP
#pragma omp parallel for
#endif
    for (int it = 0; it < ntags; ++it) {
        detail::YAFluxRegWorkTag const& tag = m_cfp_tags[it];
        const int dir = tag.dirside/2;
        yafluxreg_fineadd(tag.bx, m_cfpatch.atLocalIdx(tag.li).array(destcomp),
                          [&] (int ii, int jj, int kk, int n) { return f(tag.fli, dir, ii, jj, kk, n); },
                          dtdx[dir], numcomp, tag.dirside, rr);
    }
#endif
}

template <typename MF>
void
YAFluxRegisterT<MF>::Reflux (MF& state, int dc)
{
    int srccomp  = 0;
    int destcomp = dc;
    int numcomp  = m_ncomp;
    Reflux(state, srccomp, destcomp, numcomp);
}

template <typename MF>
void
YAFluxRegisterT<MF>::Reflux (MF& state, int srccomp, int destcomp, int numcomp)
{
    //
    // Here "srccomp" refers to the indexing in the arrays internal to the EBFluxRegister
    //     "destcomp" refers to the indexing in the external arrays being filled by refluxing
    //
    if (!m_cfp_mask.empty())
    {
        auto const& mask = m_cfp_mask.const_arrays();
        auto const& cfp = m_cfpatch.arrays();
        amrex::ParallelFor(m_cfpatch, IntVect(0), numcomp,
        [=] AMREX_GPU_DEVICE (int bno, int i, int j, int k, int n)
        {
            cfp[bno](i,j,k,srccomp+n) *= mask[bno](i,j,k);
        });
        if (!Gpu::inNoSyncRegion()) { Gpu::streamSynchronize(); }
    }

    m_crse_data.ParallelCopy(m_cfpatch, srccomp, srccomp, numcomp,
                             IntVect(0), IntVect(0), m_crse_geom.periodicity(),
                             FabArrayBase::ADD, nullptr, m_deterministic);

    BL_ASSERT(state.nComp() >= destcomp + numcomp);
    if (m_cvol) {
        auto const& dst = state.arrays();
        auto const& src = m_crse_data.const_arrays();
        auto const& vol = m_cvol->const_arrays();
        amrex::ParallelFor(state, IntVect(0), numcomp,
        [=] AMREX_GPU_DEVICE (int bno, int i, int j, int k, int n)
        {
            dst[bno](i,j,k,destcomp+n) += src[bno](i,j,k,srccomp+n) / vol[bno](i,j,k);
        });
    } else {
        amrex::Add(state, m_crse_data, srccomp, destcomp, numcomp, 0);
    }
}

template <typename MF>
MF&
YAFluxRegisterT<MF>::getFineData ()
{
    return m_cfpatch;
}

template <typename MF>
MF&
YAFluxRegisterT<MF>::getCrseData ()
{
    return m_crse_data;
}

using YAFluxRegister = YAFluxRegisterT<MultiFab>;

}

#endif
