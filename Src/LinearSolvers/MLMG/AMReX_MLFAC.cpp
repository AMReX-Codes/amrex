#include <AMReX_MLFAC.H>

#if (AMREX_SPACEDIM == 3)

#include <AMReX_BLProfiler.H>
#include <AMReX_LOUtil_K.H>
#include <AMReX_MultiFabUtil.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Print.H>
#include <AMReX_iMultiFab.H>

#include <array>
#include <string>
#include <vector>

namespace amrex {

namespace {

// Domain boundary of each face (lo x, hi x, lo y, ...), homogeneous.
enum FACFaceBC : int { FACPeriodic = 0, FACDirichlet = 1, FACNeumann = 2, FACReflectOdd = 3 };

// Kinds of Dirichlet-type ghost cells: at a Dirichlet domain face (boundary
// value at the face) or a coarse/fine face (boundary value at the coarse cell
// centre, one fine cell from the face).
enum FACGhostKind : int { FACDomainGhost = 0, FACCoarseFineGhost = 1 };

// Everything a stencil kernel needs, by value.
struct FACCtx {
    Box domain;
    Box cdomain; // the coarser level's domain (coarse/fine interpolation)
    GpuArray<int, 3> periodic{};
    GpuArray<Real, 3> dx{};
    GpuArray<Real, 3> dxinv2{};
    Real alpha = 0;
    Real beta = 1;
    GpuArray<int, 6> bc{};
    int has_cf = 0; // the level has coarse/fine ghost cells
    int cfmode = 0; // coarse part of the coarse/fine ghost cells: 0 zero, 1 from cfval
    int ng = 1;     // halo width of the solution arrays (valid box = array box shrunk by ng)
    // MLMG's Dirichlet-type ghost values (mllinop_apply_bc_x): the polynomial
    // through the boundary value and the first NX-1 cells inside, evaluated
    // at the ghost cell centre, with NX = min(box length + 1, maxorder[kind]).
    // coef[kind][NX-1][m]: m = 0 the boundary value, m >= 1 the m-th cell in.
    GpuArray<int, 2> maxorder{};
    GpuArray<GpuArray<GpuArray<Real, 4>, 4>, 2> coef{};
};

// One cell's view of a level's arrays: the MultiArray4 handles and the box
// index, looked up on access (a per-thread copy of a dozen Array4 descriptors,
// indexed by direction at run time, would go to scratch memory on GPUs).
struct FACCell {
    MultiArray4<Real const> xm;
    MultiArray4<Real const> am;
    MultiArray4<Real const> B0, B1, B2;
    MultiArray4<int const> cfmm;  // 0 valid / same-level halo, 1 coarse/fine ghost, 2 outside the domain
    MultiArray4<Real const> cfm3; // coarse/fine ghost cells: the coarse boundary value per direction
    int b = 0;

    [[nodiscard]] AMREX_GPU_DEVICE AMREX_FORCE_INLINE Array4<Real const> const& xa () const noexcept { return xm[b]; }
    [[nodiscard]] AMREX_GPU_DEVICE AMREX_FORCE_INLINE Real x (IntVect const& n) const noexcept { return xm[b](n); }
    [[nodiscard]] AMREX_GPU_DEVICE AMREX_FORCE_INLINE Real a (IntVect const& n) const noexcept { return am[b](n); }
    [[nodiscard]] AMREX_GPU_DEVICE AMREX_FORCE_INLINE Real B (int d, IntVect const& n) const noexcept
    {
        return d == 0 ? B0[b](n) : (d == 1 ? B1[b](n) : B2[b](n));
    }
    [[nodiscard]] AMREX_GPU_DEVICE AMREX_FORCE_INLINE int cfm (IntVect const& n) const noexcept { return cfmm[b](n); }
    [[nodiscard]] AMREX_GPU_DEVICE AMREX_FORCE_INLINE Real cf (IntVect const& n, int d) const noexcept { return cfm3[b](n, d); }
};

AMREX_GPU_DEVICE AMREX_FORCE_INLINE bool fac_outside (FACCtx const& c, IntVect const& n) noexcept
{
    for (int d = 0; d < 3; ++d) {
        if (c.periodic[d] == 0 && (n[d] < c.domain.smallEnd(d) || n[d] > c.domain.bigEnd(d))) {
            return true;
        }
    }
    return false;
}

// Linear interpolation of the coarse patch at the centre of fine cell n
// (prolongation); one-sided slopes next to a non-periodic boundary of the
// coarse domain.
AMREX_GPU_DEVICE AMREX_FORCE_INLINE Real fac_interp_coarse (FACCtx const& c, Array4<Real const> const& cp, IntVect const& n) noexcept
{
    IntVect const ic(n[0] >> 1, n[1] >> 1, n[2] >> 1);
    Real const v0 = cp(ic);
    Real v = v0;
    for (int d = 0; d < 3; ++d) {
        IntVect const e = IntVect::TheDimensionVector(d);
        IntVect const lo = ic - e;
        IntVect const hi = ic + e;
        bool const okl = c.periodic[d] != 0 || lo[d] >= c.cdomain.smallEnd(d);
        bool const okh = c.periodic[d] != 0 || hi[d] <= c.cdomain.bigEnd(d);
        Real s = 0;
        if (okl && okh) {
            s = Real(0.5) * (cp(hi) - cp(lo));
        } else if (okh) {
            s = cp(hi) - v0;
        } else if (okl) {
            s = v0 - cp(lo);
        }
        v += ((n[d] & 1) ? Real(0.25) : Real(-0.25)) * s;
    }
    return v;
}

// The coarse boundary value of the coarse/fine ghost cell g in direction d,
// as MLMG's interpbndrydata_*_o3 (refinement ratio 2): the coarse cell
// across the face, interpolated transversely through its uncovered
// neighbours (quadratic where both are available, else linear) plus the
// cross term.
AMREX_GPU_DEVICE AMREX_FORCE_INLINE Real fac_coarse_face_value (Array4<Real const> const& cp, Array4<int const> const& cu, IntVect const& g, int d) noexcept
{
    IntVect const coarse(g[0] >> 1, g[1] >> 1, g[2] >> 1);
    Real v = cp(coarse);
    Real xt[3] = {0, 0, 0};
    for (int t = 1; t < 3; ++t) {
        int const dd = (d + t) % 3;
        Real const x = Real(-0.5) + (static_cast<Real>(g[dd] - (g[dd] >> 1) * 2) + Real(0.5)) * Real(0.5);
        xt[t] = x;
        IntVect const e = IntVect::TheDimensionVector(dd);
        bool const lo = cu(coarse - e) != 0;
        bool const hi = cu(coarse + e) != 0;
        if (lo && hi) {
            v += Real(0.5) * x * (x - Real(1)) * cp(coarse - e) + Real(0.5) * x * (x + Real(1)) * cp(coarse + e) - x * x * cp(coarse);
        } else if (hi) {
            v += x * (cp(coarse + e) - cp(coarse));
        } else if (lo) {
            v += -x * (cp(coarse - e) - cp(coarse));
        }
    }
    IntVect const e1 = IntVect::TheDimensionVector((d + 1) % 3);
    IntVect const e2 = IntVect::TheDimensionVector((d + 2) % 3);
    if (cu(coarse - e1 - e2) != 0 && cu(coarse + e1 - e2) != 0 && cu(coarse - e1 + e2) != 0 && cu(coarse + e1 + e2) != 0) {
        Real const cross = Real(0.25) * xt[1] * xt[2];
        v += cross * (cp(coarse - e1 - e2) + cp(coarse + e1 + e2) - cp(coarse - e1 + e2) - cp(coarse + e1 - e2));
    }
    return v;
}

// 0: interior or same-level halo, 1: coarse/fine ghost, 2: domain boundary
AMREX_GPU_DEVICE AMREX_FORCE_INLINE int fac_nbr_kind (FACCtx const& c, FACCell const& A, IntVect const& n) noexcept
{
    if (fac_outside(c, n)) {
        return 2;
    }
    if (c.has_cf != 0 && A.cfm(n) == 1) {
        return 1;
    }
    return 0;
}

// Number of points of the Dirichlet-type ghost polynomial in direction d for cell iv's box.
AMREX_GPU_DEVICE AMREX_FORCE_INLINE int fac_npoints (FACCtx const& c, FACCell const& A, int kind, int d) noexcept
{
    Array4<Real const> const& xa = A.xa();
    int const blen = (xa.end[d] - xa.begin[d]) - 2 * c.ng;
    return amrex::min(blen + 1, c.maxorder[kind]);
}

// The ghost value across face (d, side) of cell iv (homogeneous, apart from
// the coarse part of a coarse/fine ghost when c.cfmode != 0).
AMREX_GPU_DEVICE AMREX_FORCE_INLINE Real fac_nbr_val (FACCtx const& c, FACCell const& A, IntVect const& iv, int d, int side) noexcept
{
    IntVect n = iv;
    n[d] += side;
    int const k = fac_nbr_kind(c, A, n);
    if (k == 0) {
        return A.x(n);
    }
    int kind = FACCoarseFineGhost;
    if (k == 2) {
        int const type = c.bc[2 * d + (side > 0 ? 1 : 0)];
        if (type == FACNeumann) {
            return A.x(iv);
        }
        if (type == FACReflectOdd) {
            return -A.x(iv);
        }
        kind = FACDomainGhost;
    }
    int const np = fac_npoints(c, A, kind, d);
    auto const& w = c.coef[kind][np - 1];
    Real v = (kind == FACCoarseFineGhost && c.cfmode != 0) ? w[0] * A.cf(n, d) : Real(0);
    IntVect m = iv;
    for (int p = 1; p < np; ++p) {
        v += w[p] * A.x(m);
        m[d] -= side;
    }
    return v;
}

// (L x)(iv)
AMREX_GPU_DEVICE AMREX_FORCE_INLINE Real fac_apply_cell (FACCtx const& c, FACCell const& A, IntVect const& iv) noexcept
{
    Array4<Real const> const& xa = A.xa();
    Real const xi = xa(iv);
    Real ax = c.alpha * A.a(iv) * xi;
    int const g = c.ng;
    if (iv[0] > xa.begin[0] + g && iv[0] < xa.end[0] - 1 - g && iv[1] > xa.begin[1] + g && iv[1] < xa.end[1] - 1 - g &&
        iv[2] > xa.begin[2] + g && iv[2] < xa.end[2] - 1 - g) { // all six neighbours in this box
        int const i = iv[0];
        int const j = iv[1];
        int const k = iv[2];
        Array4<Real const> const& b0 = A.B0[A.b];
        Array4<Real const> const& b1 = A.B1[A.b];
        Array4<Real const> const& b2 = A.B2[A.b];
        ax += c.beta * c.dxinv2[0] * (b0(i, j, k) * (xi - xa(i - 1, j, k)) - b0(i + 1, j, k) * (xa(i + 1, j, k) - xi));
        ax += c.beta * c.dxinv2[1] * (b1(i, j, k) * (xi - xa(i, j - 1, k)) - b1(i, j + 1, k) * (xa(i, j + 1, k) - xi));
        ax += c.beta * c.dxinv2[2] * (b2(i, j, k) * (xi - xa(i, j, k - 1)) - b2(i, j, k + 1) * (xa(i, j, k + 1) - xi));
        return ax;
    }
    for (int d = 0; d < 3; ++d) {
        IntVect const e = IntVect::TheDimensionVector(d);
        Real const xl = fac_nbr_val(c, A, iv, d, -1);
        Real const xh = fac_nbr_val(c, A, iv, d, +1);
        ax += c.beta * (A.B(d, iv) * (xi - xl) - A.B(d, iv + e) * (xh - xi)) * c.dxinv2[d];
    }
    return ax;
}

// The level operator's diagonal (with the ghost cells' dependence on the cell folded in).
AMREX_GPU_DEVICE AMREX_FORCE_INLINE Real fac_diag_cell (FACCtx const& c, FACCell const& A, IntVect const& iv) noexcept
{
    Real diag = c.alpha * A.a(iv);
    for (int d = 0; d < 3; ++d) {
        IntVect const e = IntVect::TheDimensionVector(d);
        for (int side = -1; side <= 1; side += 2) {
            IntVect n = iv;
            n[d] += side;
            Real const w = c.beta * (side < 0 ? A.B(d, iv) : A.B(d, iv + e)) * c.dxinv2[d];
            int const k = fac_nbr_kind(c, A, n);
            Real self = 0; // d ghost / d x(iv)
            if (k == 2) {
                int const type = c.bc[2 * d + (side > 0 ? 1 : 0)];
                if (type == FACNeumann) {
                    self = Real(1);
                } else if (type == FACReflectOdd) {
                    self = Real(-1);
                } else {
                    int const np = fac_npoints(c, A, FACDomainGhost, d);
                    self = np > 1 ? c.coef[FACDomainGhost][np - 1][1] : Real(0);
                }
            } else if (k == 1) {
                int const np = fac_npoints(c, A, FACCoarseFineGhost, d);
                self = np > 1 ? c.coef[FACCoarseFineGhost][np - 1][1] : Real(0);
            }
            diag += w * (Real(1) - self);
        }
    }
    return diag;
}

// The divergence over the uncovered coarse cell C of the fine flux through
// the coarse/fine face (D, side) of the coarsened fine box vb: the mean of its
// four fine face fluxes, as MLMG's refluxing. Fine/fine faces and domain
// faces among them contribute nothing.
template <int D>
AMREX_GPU_DEVICE AMREX_FORCE_INLINE Real fac_cf_ring_divergence (FACCtx const& c, FACCell const& A, Box const& vb, IntVect const& C, int side) noexcept
{
    constexpr int d1 = (D + 1) % 3;
    constexpr int d2 = (D + 2) % 3;
    int const fd = side > 0 ? 2 * vb.bigEnd(D) + 1 : 2 * vb.smallEnd(D);
    Real fsum = 0;
    for (int a2 = 0; a2 < 2; ++a2) {
        for (int a1 = 0; a1 < 2; ++a1) {
            IntVect f;
            f[D] = fd;
            f[d1] = 2 * C[d1] + a1;
            f[d2] = 2 * C[d2] + a2;
            IntVect g = f;
            g[D] += side;
            if (A.cfm(g) != 1) {
                continue;
            }
            Real const xg = fac_nbr_val(c, A, f, D, side);
            Real const xf = A.x(f);
            IntVect const face = side > 0 ? g : f;
            // flux in +D: -beta B (x_right - x_left) / dx_fine
            fsum += -c.beta * A.B(D, face) * (side > 0 ? (xg - xf) : (xf - xg)) / c.dx[D];
        }
    }
    return (side > 0 ? Real(1) : Real(-1)) * Real(0.25) * fsum / (Real(2) * c.dx[D]);
}

// The ring kernel's value at coarse cell C of the coarsened fine box vb (grown
// by one in crs): the divergence of the fine coarse/fine fluxes across the
// face C is next to, or 0 if C is not across exactly one face.
AMREX_GPU_DEVICE AMREX_FORCE_INLINE Real fac_ring_value (FACCtx const& c, FACCell const& A, Box const& vb, IntVect const& C) noexcept
{
    int nout = 0;
    int d = 0;
    int side = 0;
    for (int dd = 0; dd < 3; ++dd) {
        if (C[dd] < vb.smallEnd(dd)) {
            ++nout;
            d = dd;
            side = -1;
        } else if (C[dd] > vb.bigEnd(dd)) {
            ++nout;
            d = dd;
            side = +1;
        }
    }
    if (nout != 1) {
        return Real(0);
    }
    // the face direction as a template argument: no runtime-indexed IntVects (GPU scratch)
    return d == 0 ? fac_cf_ring_divergence<0>(c, A, vb, C, side)
                  : (d == 1 ? fac_cf_ring_divergence<1>(c, A, vb, C, side) : fac_cf_ring_divergence<2>(c, A, vb, C, side));
}

struct FACArrays {
    MultiArray4<Real const> a;
    GpuArray<MultiArray4<Real const>, 3> B;
    MultiArray4<int const> cfm;
    MultiArray4<Real const> cf;
};

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE FACCell fac_cell_arrays (FACArrays const& m, MultiArray4<Real const> const& x, int b)
{
    FACCell A;
    A.xm = x;
    A.am = m.a;
    A.B0 = m.B[0];
    A.B1 = m.B[1];
    A.B2 = m.B[2];
    A.cfmm = m.cfm;
    A.cfm3 = m.cf;
    A.b = b;
    return A;
}

} // namespace


struct MLFAC::Impl
{
    // One AMR level, or one geometric multigrid level on AMR level 0.
    struct Level {
        Geometry geom;
        BoxArray ba;
        DistributionMapping dm;
        MultiFab a; // coefficients: valid cells / faces only (the stencil reads nothing else)
        std::array<MultiFab, 3> B;
        MultiFab dinv;
        bool has_cf = false;
        iMultiFab cfmask; // 1 ghost: 0 valid / same-level halo, 1 coarse/fine ghost, 2 outside the domain
        iMultiFab umask;  // 1 uncovered, 0 covered by the next finer level
        MultiFab cpatch;  // coarse data over each (coarsened, grown) box
        iMultiFab cumask; // on cpatch's boxes: 1 where the coarse cell is an uncovered cell of the coarse level
        MultiFab cfval;   // 3 components, 1 ghost: the coarse boundary value of each coarse/fine ghost cell, per direction
        MultiFab crs;     // the boxes coarsened, 1 ghost: the restriction sent to the coarse level
        Box cdomain;
        MultiFab res;     // level residual
        MultiFab rhs;     // MG levels: restricted residual
        MultiFab corr;    // MG levels: correction
        // Gathered onto one box. aggtmp is the finer level's boxes coarsened
        // (on its ranks) when they coarsen exactly; otherwise (aggfine) the
        // finer level's domain as one box, at its resolution, on rank 0.
        bool agg = false;
        bool aggfine = false;
        MultiFab aggtmp;
    };

    Impl (MLABecLaplacian const& a_linop, MLFACInfo const& a_info)
        : linop(a_linop), info(a_info)
    {
        BL_PROFILE("MLFAC::define()");
        set_boundaries();
        define_levels();
        if (info.verbose > 0) {
            std::string agg;
            for (std::size_t m = 0; m < mg.size(); ++m) {
                if (mg[m].agg) {
                    agg = ", agglomerated from level " + std::to_string(m) + (mg[m].aggfine ? " at the finer resolution" : "");
                    break;
                }
            }
            amrex::Print() << "MLFAC: " << amr.size() << " AMR levels, " << mg.size() << " geometric levels on level 0 (coarsest "
                           << mg.back().geom.Domain().length(0) << "x" << mg.back().geom.Domain().length(1) << "x"
                           << mg.back().geom.Domain().length(2) << agg << "), smoothing "
                           << info.pre_smooth << "/" << info.post_smooth << ", bottom " << info.bottom_smooth << "\n";
        }
    }

    MLABecLaplacian const& linop;
    MLFACInfo info;
    Real alpha = 0;
    Real beta = 1;
    GpuArray<int, 6> bc{};
    GpuArray<int, 2> maxorder{};
    GpuArray<GpuArray<GpuArray<Real, 4>, 4>, 2> coef{};
    bool updated = false;
    std::vector<Level> amr; // AMR levels, 0 = coarsest
    std::vector<Level> mg;  // geometric levels on level 0 (mg[0] has amr[0]'s boxes)
    Vector<MultiFab> eint;     // the cycle's correction (1 ghost) and residual
    Vector<MultiFab> rint;

    // ------------------------------------------------------------------ setup
    void set_boundaries ()
    {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(linop.getNComp() == 1, "MLFAC: single-component operators only");
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!linop.hasHiddenDimension(), "MLFAC: hidden dimensions are not supported");
        for (int l = 0; l < linop.NAMRLevels(); ++l) {
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(linop.getOversetMask(l, 0) == nullptr, "MLFAC: overset masks are not supported");
        }
        for (int d = 0; d < 3; ++d) {
            for (int side = 0; side < 2; ++side) {
                // m_lobc/m_hibc hold Neumann for inhomogeneous Neumann and Robin
                // faces: their terms are in the coefficients and right-hand side.
                LinOpBCType const t = side == 0 ? linop.m_lobc[0][d] : linop.m_hibc[0][d];
                int code = 0;
                if (t == LinOpBCType::Periodic) {
                    code = FACPeriodic;
                } else if (t == LinOpBCType::Dirichlet) {
                    code = FACDirichlet;
                } else if (t == LinOpBCType::Neumann) {
                    code = FACNeumann;
                } else if (t == LinOpBCType::reflect_odd) {
                    code = FACReflectOdd;
                } else {
                    amrex::Abort("MLFAC: unsupported domain boundary type");
                }
                bc[2 * d + side] = code;
            }
        }
        // MLMG's polynomial ghost values: boundary value at -bcl (in cells
        // from the face) and the cells at 0.5, 1.5, 2.5; evaluated at -0.5.
        int const order = linop.getMaxOrder();
        for (int kind = 0; kind < 2; ++kind) {
            Real const bcl = kind == FACDomainGhost ? Real(0) : Real(1);
            maxorder[kind] = amrex::lo_bc_maxorder(order, bcl, Real(1));
            for (int np = 1; np <= 4; ++np) {
                Real const x[4] = {-bcl, Real(0.5), Real(1.5), Real(2.5)};
                Real w[4] = {0, 0, 0, 0};
                amrex::poly_interp_coeff(Real(-0.5), x, np, w);
                for (int m = 0; m < 4; ++m) {
                    coef[kind][np - 1][m] = w[m];
                }
            }
        }
    }

    void define_level (Level& L, Geometry const& geom, BoxArray const& ba, DistributionMapping const& dm) const
    {
        L.geom = geom;
        L.ba = ba;
        L.dm = dm;
        L.a.define(ba, dm, 1, 0);
        L.a.setVal(0);
        L.dinv.define(ba, dm, 1, 0);
        for (int d = 0; d < 3; ++d) {
            L.B[d].define(amrex::convert(ba, IntVect::TheDimensionVector(d)), dm, 1, 0);
            L.B[d].setVal(0);
        }
        L.res.define(ba, dm, 1, 0);
        L.rhs.define(ba, dm, 1, 0);
        L.corr.define(ba, dm, 1, 1);
        L.corr.setVal(0);
    }

    void define_levels ()
    {
        int const L = linop.NAMRLevels();
        for (int l = 0; l + 1 < L; ++l) {
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(linop.Geom(l + 1).Domain() == amrex::refine(linop.Geom(l).Domain(), 2),
                                             "MLFAC: refinement ratio 2 only");
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(linop.getACoeffs(l + 1, 0)->boxArray().coarsenable(2),
                                             "MLFAC: the boxes of the fine AMR levels must be coarsenable by 2");
        }
        amr.clear();
        amr.reserve(L);
        for (int l = 0; l < L; ++l) {
            MultiFab const& acoef = *linop.getACoeffs(l, 0);
            amr.emplace_back();
            define_level(amr.back(), linop.Geom(l), acoef.boxArray(), acoef.DistributionMap());
        }
        for (int l = 0; l < L; ++l) {
            Level& lev = amr[l];
            if (l + 1 < L) {
                lev.umask = makeFineMask(lev.ba, lev.dm, amr[l + 1].ba, IntVect(2), 1, 0);
            } else {
                lev.umask.define(lev.ba, lev.dm, 1, 0);
                lev.umask.setVal(1);
            }
            if (l > 0) {
                lev.has_cf = true;
                lev.cdomain = amr[l - 1].geom.Domain();
                lev.cfmask.define(lev.ba, lev.dm, 1, 1);
                lev.cfmask.setVal(1);
                lev.cfmask.setVal(0, 0, 1, 0);
                lev.cfmask.FillBoundary(lev.geom.periodicity());
                FACCtx const c = ctx(lev, 0);
                auto const& m = lev.cfmask.arrays();
                ParallelFor(lev.cfmask, IntVect(1), [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
                {
                    if (fac_outside(c, IntVect(i, j, k))) {
                        m[b](i, j, k) = 2;
                    }
                });
                BoxList bl;
                for (int ib = 0; ib < lev.ba.size(); ++ib) {
                    bl.push_back(amrex::coarsen(amrex::grow(lev.ba[ib], 1), 2).grow(1));
                }
                lev.cpatch.define(BoxArray(std::move(bl)), lev.dm, 1, 0);
                lev.cpatch.setVal(0);
                lev.cumask.define(lev.cpatch.boxArray(), lev.dm, 1, 0);
                lev.cumask.setVal(0); // stays 0 outside the coarse domain
                lev.cumask.ParallelCopy(amr[l - 1].umask, 0, 0, 1, IntVect(0), IntVect(0), amr[l - 1].geom.periodicity());
                lev.cfval.define(lev.ba, lev.dm, 3, 1);
                lev.cfval.setVal(0);
                lev.crs.define(amrex::coarsen(lev.ba, 2), lev.dm, 1, 1);
                lev.crs.setVal(0);
            }
        }
        // geometric levels on level 0
        mg.clear();
        mg.reserve(32);
        mg.emplace_back();
        define_level(mg[0], amr[0].geom, amr[0].ba, amr[0].dm);
        while (true) {
            Level const& f = mg.back();
            // The restriction and prolongation map coarse cell I to fine cells
            // 2I and 2I+1 of the same box, so the boxes must coarsen exactly
            // (even length and small end), to at least 2 cells.
            Box const cdom = amrex::coarsen(f.geom.Domain(), 2);
            bool gather = false;
            if (!f.ba.coarsenable(2, 2)) {
                if (!info.agglomerate || f.ba.size() == 1 || !f.geom.Domain().coarsenable(2, 2)) {
                    break;
                }
                gather = true;
            }
            BoxArray const fba = f.ba;
            Box const fdom = f.geom.Domain();
            Geometry const cgeom(cdom, f.geom.ProbDomain(), f.geom.Coord(), f.geom.isPeriodic());
            DistributionMapping const fdm = f.dm;
            mg.emplace_back();
            Level& c = mg.back();
            if (gather) {
                c.agg = true;
                DistributionMapping const dm0(Vector<int>{0});
                if (fba.coarsenable(2)) {
                    c.aggtmp.define(amrex::coarsen(fba, 2), fdm, 1, 0);
                } else {
                    // boxes of odd length or small end: gather at the fine resolution
                    c.aggfine = true;
                    c.aggtmp.define(BoxArray(fdom), dm0, 1, 0);
                }
                define_level(c, cgeom, BoxArray(cgeom.Domain()), dm0);
            } else {
                BoxArray cba = fba;
                cba.coarsen(2);
                define_level(c, cgeom, cba, fdm);
            }
        }
        for (auto& lev : mg) {
            lev.umask.define(lev.ba, lev.dm, 1, 0);
            lev.umask.setVal(1);
        }
        eint.resize(L);
        rint.resize(L);
        for (int l = 0; l < L; ++l) {
            eint[l].define(amr[l].ba, amr[l].dm, 1, 1);
            rint[l].define(amr[l].ba, amr[l].dm, 1, 0);
            eint[l].setVal(0);
            rint[l].setVal(0);
        }
    }

    [[nodiscard]] FACCtx ctx (Level const& lev, int cfmode) const
    {
        FACCtx c;
        c.domain = lev.geom.Domain();
        c.cdomain = lev.cdomain;
        for (int d = 0; d < 3; ++d) {
            c.periodic[d] = lev.geom.isPeriodic(d) ? 1 : 0;
            c.dx[d] = lev.geom.CellSize(d);
            c.dxinv2[d] = Real(1) / (c.dx[d] * c.dx[d]);
        }
        c.alpha = alpha;
        c.beta = beta;
        c.bc = bc;
        c.has_cf = lev.has_cf ? 1 : 0;
        c.cfmode = cfmode;
        c.ng = 1;
        c.maxorder = maxorder;
        c.coef = coef;
        return c;
    }

    [[nodiscard]] static FACArrays arrays (Level const& lev)
    {
        FACArrays m;
        m.a = lev.a.const_arrays();
        for (int d = 0; d < 3; ++d) {
            m.B[d] = lev.B[d].const_arrays();
        }
        if (lev.has_cf) {
            m.cfm = lev.cfmask.const_arrays();
            m.cf = lev.cfval.const_arrays();
        }
        return m;
    }

    // Coefficients of the AMR levels from the operator, then averaged onto the geometric levels.
    void update ()
    {
        BL_PROFILE("MLFAC::update()");
        [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!linop.needsUpdate(),
                                         "MLFAC::update: the operator has not been prepared since its coefficients changed (call it after an MLMG solve or apply)");
        alpha = linop.getAScalar();
        beta = linop.getBScalar();
        int const L = static_cast<int>(amr.size());
        for (int l = 0; l < L; ++l) {
            Level& lev = amr[l];
            MultiFab::Copy(lev.a, *linop.getACoeffs(l, 0), 0, 0, 1, 0);
            auto const bcoef = linop.getBCoeffs(l, 0);
            for (int d = 0; d < 3; ++d) {
                MultiFab::Copy(lev.B[d], *bcoef[d], 0, 0, 1, 0);
            }
        }
        // As MLMG: the coarse AMR levels see the fine levels' coefficients
        // averaged down where they are covered (cells and the faces of the
        // coarsened fine boxes), so that their corrections solve the averaged
        // fine operator there. The composite rows read no coefficient of a
        // covered cell or of a coarse/fine face, so the operator is unchanged.
        for (int l = L - 1; l > 0; --l) {
            amrex::average_down(amr[l].a, amr[l - 1].a, 0, 1, IntVect(2));
            amrex::average_down_faces(Array<MultiFab const*, 3>{&amr[l].B[0], &amr[l].B[1], &amr[l].B[2]},
                                      Array<MultiFab*, 3>{&amr[l - 1].B[0], &amr[l - 1].B[1], &amr[l - 1].B[2]}, IntVect(2),
                                      amr[l - 1].geom);
        }
        MultiFab::Copy(mg[0].a, amr[0].a, 0, 0, 1, 0);
        for (int d = 0; d < 3; ++d) {
            MultiFab::Copy(mg[0].B[d], amr[0].B[d], 0, 0, 1, 0);
        }
        for (std::size_t m = 1; m < mg.size(); ++m) {
            average_coefficients(mg[m - 1], mg[m]);
        }
        for (auto& lev : amr) {
            compute_diag(lev);
        }
        for (auto& lev : mg) {
            compute_diag(lev);
        }
        updated = true;
    }

    // Coarse geometric level from the finer one: cell and face averages.
    // Unless c is agglomerated, its boxes are f's coarsened, on f's ranks: the
    // averages go straight into c; otherwise through temporaries on f's
    // layout coarsened, or (aggfine) on f's domain gathered at its resolution.
    static void average_coefficients (Level const& f, Level& c)
    {
        if (!c.agg) {
            amrex::average_down(f.a, c.a, 0, 1, IntVect(2));
            amrex::average_down_faces(Array<MultiFab const*, 3>{&f.B[0], &f.B[1], &f.B[2]},
                                      Array<MultiFab*, 3>{&c.B[0], &c.B[1], &c.B[2]}, IntVect(2));
            return;
        }
        if (c.aggfine) {
            BoxArray const fba = c.aggtmp.boxArray();
            DistributionMapping const& fdm = c.aggtmp.DistributionMap();
            MultiFab ta(fba, fdm, 1, 0);
            std::array<MultiFab, 3> tb;
            ta.ParallelCopy(f.a);
            for (int d = 0; d < 3; ++d) {
                tb[d].define(amrex::convert(fba, IntVect::TheDimensionVector(d)), fdm, 1, 0);
                tb[d].ParallelCopy(f.B[d]); // a face shared by two boxes holds the same value in both
            }
            amrex::average_down(ta, c.a, 0, 1, IntVect(2));
            amrex::average_down_faces(Array<MultiFab const*, 3>{&tb[0], &tb[1], &tb[2]},
                                      Array<MultiFab*, 3>{&c.B[0], &c.B[1], &c.B[2]}, IntVect(2));
            return;
        }
        BoxArray const cba = amrex::coarsen(f.ba, 2);
        MultiFab ta(cba, f.dm, 1, 0);
        std::array<MultiFab, 3> tb;
        for (int d = 0; d < 3; ++d) {
            tb[d].define(amrex::convert(cba, IntVect::TheDimensionVector(d)), f.dm, 1, 0);
        }
        amrex::average_down(f.a, ta, 0, 1, IntVect(2));
        amrex::average_down_faces(Array<MultiFab const*, 3>{&f.B[0], &f.B[1], &f.B[2]},
                                  Array<MultiFab*, 3>{&tb[0], &tb[1], &tb[2]}, IntVect(2));
        c.a.ParallelCopy(ta);
        for (int d = 0; d < 3; ++d) {
            c.B[d].ParallelCopy(tb[d]);
        }
    }

    void compute_diag (Level& lev) const
    {
        FACCtx const c = ctx(lev, 0);
        FACArrays const m = arrays(lev);
        auto const& di = lev.dinv.arrays();
        auto const& x = lev.corr.const_arrays(); // the diagonal does not depend on x
        ParallelFor(lev.dinv, [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
        {
            FACCell const A = fac_cell_arrays(m, x, b);
            di[b](i, j, k) = Real(1) / fac_diag_cell(c, A, IntVect(i, j, k));
        });
    }

    // The coarse boundary values of the coarse/fine ghost cells, from cpatch
    // (constant while the level is smoothed).
    static void fill_cf (Level& lev)
    {
        auto const& cfm = lev.cfmask.const_arrays();
        auto const& cp = lev.cpatch.const_arrays();
        auto const& cu = lev.cumask.const_arrays();
        auto const& cf = lev.cfval.arrays();
        ParallelFor(lev.cfval, IntVect(1), [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
        {
            IntVect const g(i, j, k);
            if (cfm[b](g) != 1) {
                return;
            }
            for (int d = 0; d < 3; ++d) {
                cf[b](g, d) = fac_coarse_face_value(cp[b], cu[b], g, d);
            }
        });
    }

    // ---------------------------------------------------------------- kernels
    static void zero (MultiFab& mf)
    {
        auto const& a = mf.arrays();
        ParallelFor(mf, mf.nGrowVect(), [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept { a[b](i, j, k) = Real(0); });
    }

    // out = b - A x (face halos of x filled first)
    void residual (Level const& lev, MultiFab& x, MultiFab const& b, MultiFab& out) const
    {
        x.FillBoundary(lev.geom.periodicity(), true);
        FACCtx const c = ctx(lev, 0);
        FACArrays const m = arrays(lev);
        auto const& xa = x.const_arrays();
        auto const& ba = b.const_arrays();
        auto const& o = out.arrays();
        ParallelFor(out, [=] AMREX_GPU_DEVICE (int bx, int i, int j, int k) noexcept
        {
            FACCell const A = fac_cell_arrays(m, xa, bx);
            o[bx](i, j, k) = ba[bx](i, j, k) - fac_apply_cell(c, A, IntVect(i, j, k));
        });
    }

    // Red-black Gauss-Seidel: one face-halo exchange and one kernel per colour.
    // With zero_guess, x (halo included) is zero on entry, so the first
    // exchange is skipped.
    void smooth (Level const& lev, MultiFab& x, MultiFab const& b, int n, int cfmode, bool zero_guess = false) const
    {
        FACCtx const c = ctx(lev, cfmode);
        FACArrays const m = arrays(lev);
        auto const& di = lev.dinv.const_arrays();
        auto const& ba = b.const_arrays();
        for (int s = 0; s < n; ++s) {
            for (int color = 0; color < 2; ++color) {
                if (!(zero_guess && s == 0 && color == 0)) {
                    x.FillBoundary(lev.geom.periodicity(), true);
                }
                auto const& xa = x.arrays();
                auto const& xc = x.const_arrays();
                ParallelForRedBlack(x, color, [=] AMREX_GPU_DEVICE (int bx, int i, int j, int k) noexcept
                {
                    FACCell const A = fac_cell_arrays(m, xc, bx);
                    IntVect const iv(i, j, k);
                    xa[bx](iv) += (ba[bx](iv) - fac_apply_cell(c, A, iv)) * di[bx](iv);
                });
            }
        }
    }

    // ------------------------------------------------------- level-0 V-cycle
    void mg_vcycle (int m, MultiFab& e, MultiFab const& r)
    {
        int const M = static_cast<int>(mg.size()) - 1;
        Level& lev = mg[m];
        zero(e);
        if (m == M) {
            smooth(lev, e, r, info.bottom_smooth, 0, true);
            return;
        }
        smooth(lev, e, r, info.pre_smooth, 0, true);
        residual(lev, e, r, lev.res);
        Level& cl = mg[m + 1];
        // The restriction reads fine boxes aligned with its destination: f's
        // own (no communication), or f's residual gathered onto one box.
        if (cl.aggfine) {
            cl.aggtmp.ParallelCopy(lev.res);
        }
        MultiFab& rdst = cl.agg && !cl.aggfine ? cl.aggtmp : cl.rhs;
        {
            auto const& rf = (cl.aggfine ? cl.aggtmp : lev.res).const_arrays();
            auto const& rc = rdst.arrays();
            ParallelFor(rdst, [=] AMREX_GPU_DEVICE (int bx, int i, int j, int k) noexcept
            {
                Real s = 0;
                for (int kk = 0; kk < 2; ++kk) {
                    for (int jj = 0; jj < 2; ++jj) {
                        for (int ii = 0; ii < 2; ++ii) {
                            s += rf[bx](2 * i + ii, 2 * j + jj, 2 * k + kk);
                        }
                    }
                }
                rc[bx](i, j, k) = Real(0.125) * s;
            });
        }
        if (cl.agg && !cl.aggfine) {
            cl.rhs.ParallelCopy(cl.aggtmp);
        }
        mg_vcycle(m + 1, cl.corr, cl.rhs);
        if (cl.aggfine) {
            // the prolongated correction on the gathered fine box, added to f's boxes
            auto const& ec = cl.corr.const_arrays();
            auto const& t = cl.aggtmp.arrays();
            ParallelFor(cl.aggtmp, [=] AMREX_GPU_DEVICE (int bx, int i, int j, int k) noexcept { t[bx](i, j, k) = ec[bx](i >> 1, j >> 1, k >> 1); });
            e.ParallelAdd(cl.aggtmp, 0, 0, 1, IntVect(0), IntVect(0));
        } else if (cl.agg) {
            cl.aggtmp.ParallelCopy(cl.corr);
        }
        if (!cl.aggfine) {
            auto const& ec = (cl.agg ? cl.aggtmp : cl.corr).const_arrays();
            auto const& ef = e.arrays();
            ParallelFor(e, [=] AMREX_GPU_DEVICE (int bx, int i, int j, int k) noexcept { ef[bx](i, j, k) += ec[bx](i >> 1, j >> 1, k >> 1); });
        }
        smooth(lev, e, r, info.post_smooth, 0);
    }

    // ------------------------------------------------------------ FAC cycle
    void apply (Vector<MultiFab*> const& sol, Vector<MultiFab const*> const& rhs)
    {
        BL_PROFILE("MLFAC::apply()");
        [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(updated, "MLFAC::apply: call update() first");
        int const L = static_cast<int>(amr.size());
        AMREX_ALWAYS_ASSERT(static_cast<int>(sol.size()) >= L && static_cast<int>(rhs.size()) >= L);
        // rint = the input on the uncovered cells (covered cells carry no row)
        for (int l = 0; l < L; ++l) {
            AMREX_ASSERT(rhs[l]->boxArray() == amr[l].ba && rhs[l]->DistributionMap() == amr[l].dm);
            auto const& r = rint[l].arrays();
            auto const& in = rhs[l]->const_arrays();
            auto const& um = amr[l].umask.const_arrays();
            ParallelFor(rint[l], [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
            {
                r[b](i, j, k) = um[b](i, j, k) == 0 ? Real(0) : in[b](i, j, k);
            });
        }
        cycle();
        for (int l = 0; l < L; ++l) {
            MultiFab::Copy(*sol[l], eint[l], 0, 0, 1, 0);
        }
    }

    void cycle ()
    {
        int const L = static_cast<int>(amr.size());
        Vector<MultiFab>& e = eint;
        Vector<MultiFab>& r = rint;
        for (int l = L - 1; l > 0; --l) {
            Level& fl = amr[l];
            Level& cl = amr[l - 1];
            zero(e[l]);
            smooth(fl, e[l], r[l], info.pre_smooth, 0, true);
            residual(fl, e[l], r[l], fl.res);
            // One kernel over the coarsened boxes and a ring of one coarse
            // cell: covered coarse cells get the average of the fine residual;
            // ring cells across a coarse/fine face get minus the divergence of
            // the fine correction's flux through it (the coarse correction is
            // zero). Then one ParallelAdd onto the coarse level, whose covered
            // cells are zero.
            {
                FACCtx const c = ctx(fl, 0);
                FACArrays const m = arrays(fl);
                auto const& xa = e[l].const_arrays();
                auto const& rf = fl.res.const_arrays();
                auto const& cr = fl.crs.arrays();
                ParallelFor(fl.crs, IntVect(1), [=] AMREX_GPU_DEVICE (int bx, int I, int J, int K) noexcept
                {
                    Box const vb = Box(cr[bx]).grow(-1);
                    IntVect const C(I, J, K);
                    if (vb.contains(C)) {
                        Real s = 0;
                        for (int kk = 0; kk < 2; ++kk) {
                            for (int jj = 0; jj < 2; ++jj) {
                                for (int ii = 0; ii < 2; ++ii) {
                                    s += rf[bx](2 * I + ii, 2 * J + jj, 2 * K + kk);
                                }
                            }
                        }
                        cr[bx](C) = Real(0.125) * s;
                        return;
                    }
                    cr[bx](C) = fac_ring_value(c, fac_cell_arrays(m, xa, bx), vb, C);
                });
            }
            r[l - 1].ParallelAdd(fl.crs, 0, 0, 1, IntVect(1), IntVect(0), cl.geom.periodicity());
        }
        mg_vcycle(0, e[0], r[0]);
        for (int l = 1; l < L; ++l) {
            Level& fl = amr[l];
            fl.cpatch.ParallelCopy(e[l - 1], 0, 0, 1, IntVect(0), IntVect(0), amr[l - 1].geom.periodicity());
            fill_cf(fl);
            {
                FACCtx const c = ctx(fl, 1);
                auto const& cp = fl.cpatch.const_arrays();
                auto const& ef = e[l].arrays();
                ParallelFor(e[l], [=] AMREX_GPU_DEVICE (int bx, int i, int j, int k) noexcept
                {
                    IntVect const iv(i, j, k);
                    ef[bx](iv) += fac_interp_coarse(c, cp[bx], iv);
                });
            }
            smooth(fl, e[l], r[l], info.post_smooth, 1);
        }
    }

    // --------------------------------------------------- composite operator
    void applyOperator (Vector<MultiFab*> const& out, Vector<MultiFab const*> const& in)
    {
        BL_PROFILE("MLFAC::applyOperator()");
        [[maybe_unused]] Gpu::DeferredSyncRegion deferred_sync{};
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(updated, "MLFAC::applyOperator: call update() first");
        int const L = static_cast<int>(amr.size());
        Vector<MultiFab> x(L);
        for (int l = 0; l < L; ++l) {
            x[l].define(amr[l].ba, amr[l].dm, 1, 1);
            x[l].setVal(0);
            MultiFab::Copy(x[l], *in[l], 0, 0, 1, 0);
            x[l].FillBoundary(amr[l].geom.periodicity(), true);
        }
        for (int l = L - 1; l >= 0; --l) {
            Level& lev = amr[l];
            if (l > 0) {
                lev.cpatch.ParallelCopy(x[l - 1], 0, 0, 1, IntVect(0), IntVect(0), amr[l - 1].geom.periodicity());
                fill_cf(lev);
            }
            // the level stencil, without the fluxes through faces to covered cells
            iMultiFab um(lev.ba, lev.dm, 1, 1);
            um.setVal(1);
            iMultiFab::Copy(um, lev.umask, 0, 0, 1, 0);
            um.FillBoundary(lev.geom.periodicity());
            {
                FACCtx const c = ctx(lev, 1);
                FACArrays const m = arrays(lev);
                auto const& xa = x[l].const_arrays();
                auto const& uma = um.const_arrays();
                auto const& o = out[l]->arrays();
                ParallelFor(*out[l], [=] AMREX_GPU_DEVICE (int bx, int i, int j, int k) noexcept
                {
                    FACCell const A = fac_cell_arrays(m, xa, bx);
                    IntVect const iv(i, j, k);
                    Real v = fac_apply_cell(c, A, iv);
                    for (int d = 0; d < 3; ++d) {
                        IntVect const e = IntVect::TheDimensionVector(d);
                        if (!fac_outside(c, iv - e) && uma[bx](iv - e) == 0) {
                            v -= c.beta * A.B(d, iv) * (A.x(iv) - A.x(iv - e)) * c.dxinv2[d];
                        }
                        if (!fac_outside(c, iv + e) && uma[bx](iv + e) == 0) {
                            v += c.beta * A.B(d, iv + e) * (A.x(iv + e) - A.x(iv)) * c.dxinv2[d];
                        }
                    }
                    o[bx](i, j, k) = v;
                });
            }
            if (l + 1 < L) {
                // plus the fine fluxes through those faces (refluxing)
                Level& fl = amr[l + 1];
                FACCtx const c = ctx(fl, 1);
                FACArrays const m = arrays(fl);
                auto const& xa = x[l + 1].const_arrays();
                auto const& cr = fl.crs.arrays();
                ParallelFor(fl.crs, IntVect(1), [=] AMREX_GPU_DEVICE (int bx, int I, int J, int K) noexcept
                {
                    Box const vb = Box(cr[bx]).grow(-1);
                    IntVect const C(I, J, K);
                    cr[bx](C) = vb.contains(C) ? Real(0) : -fac_ring_value(c, fac_cell_arrays(m, xa, bx), vb, C);
                });
                out[l]->ParallelAdd(fl.crs, 0, 0, 1, IntVect(1), IntVect(0), lev.geom.periodicity());
                amrex::average_down(*out[l + 1], *out[l], 0, 1, IntVect(2));
            }
        }
    }
};

MLFAC::MLFAC (MLABecLaplacian const& linop, MLFACInfo const& info)
    : m_impl(std::make_unique<Impl>(linop, info))
{}

MLFAC::~MLFAC () = default;

void MLFAC::update () { m_impl->update(); }

void MLFAC::apply (Vector<MultiFab*> const& sol, Vector<MultiFab const*> const& rhs) { m_impl->apply(sol, rhs); }

void MLFAC::applyOperator (Vector<MultiFab*> const& out, Vector<MultiFab const*> const& in) { m_impl->applyOperator(out, in); }

int MLFAC::numAMRLevels () const noexcept { return static_cast<int>(m_impl->amr.size()); }

int MLFAC::numLevel0MGLevels () const noexcept { return static_cast<int>(m_impl->mg.size()); }

}

#endif
