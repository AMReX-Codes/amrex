#include <AMReX_FFT.H> // Put this at the top for testing

#include <AMReX.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParmParse.H>
#include <AMReX_PlotFileUtil.H>
#include <complex>
#include <string>

using namespace amrex;

#if (AMREX_SPACEDIM > 1)
namespace {
// Communication strategy for the transposes, from the input comm_strategy.
FFT::Info test_info ()
{
    FFT::Info info{};
    ParmParse pp;
    std::string s;
    if (pp.query("comm_strategy", s)) {
        info.setCommStrategy(amrex::getEnumCaseInsensitive<FFT::CommStrategy>(s));
    }
    return info;
}
}
#endif

int main (int argc, char* argv[])
{
    amrex::Initialize(argc, argv);
    {
        BL_PROFILE("main");

        AMREX_D_TERM(int n_cell_x = 128;,
                     int n_cell_y = 32;,
                     int n_cell_z = 64);

        AMREX_D_TERM(int max_grid_size_x = 32;,
                     int max_grid_size_y = 32;,
                     int max_grid_size_z = 32);

        AMREX_D_TERM(Real prob_lo_x = 0.;,
                     Real prob_lo_y = 0.;,
                     Real prob_lo_z = 0.);
        AMREX_D_TERM(Real prob_hi_x = 1.;,
                     Real prob_hi_y = 1.;,
                     Real prob_hi_z = 1.);

        {
            ParmParse pp;
            AMREX_D_TERM(pp.query("n_cell_x", n_cell_x);,
                         pp.query("n_cell_y", n_cell_y);,
                         pp.query("n_cell_z", n_cell_z));
            AMREX_D_TERM(pp.query("max_grid_size_x", max_grid_size_x);,
                         pp.query("max_grid_size_y", max_grid_size_y);,
                         pp.query("max_grid_size_z", max_grid_size_z));
        }

        Box domain(IntVect(0),IntVect(AMREX_D_DECL(n_cell_x-1,n_cell_y-1,n_cell_z-1)));
        BoxArray ba(domain);
        ba.maxSize(IntVect(AMREX_D_DECL(max_grid_size_x,
                                        max_grid_size_y,
                                        max_grid_size_z)));
        DistributionMapping dm(ba);

        Geometry geom;
        {
            geom.define(domain,
                        RealBox(AMREX_D_DECL(prob_lo_x,prob_lo_y,prob_lo_z),
                                AMREX_D_DECL(prob_hi_x,prob_hi_y,prob_hi_z)),
                        CoordSys::cartesian, {AMREX_D_DECL(1,1,1)});
        }
        auto const& dx = geom.CellSizeArray();

        MultiFab mf(ba,dm,1,0);
        auto const& ma = mf.arrays();
        ParallelFor(mf, [=] AMREX_GPU_DEVICE (int b, int i, int j, int k)
        {
            AMREX_D_TERM(Real x = (Real(i)+0.5_rt) * dx[0] - 0.5_rt;,
                         Real y = (Real(j)+0.5_rt) * dx[1] - 0.5_rt;,
                         Real z = (Real(k)+0.5_rt) * dx[2] - 0.5_rt);
            ma[b](i,j,k) = std::exp(-10._rt*
                (AMREX_D_TERM(x*x*1.05_rt, + y*y*0.90_rt, + z*z)));
        });

        MultiFab mf2(ba,dm,1,0);

        // For each dimension, there are 9 possibilities
        constexpr int ncases = 9;
        Array<std::pair<FFT::Boundary,FFT::Boundary>,ncases>
            bcs{std::pair<FFT::Boundary,FFT::Boundary>{FFT::Boundary::periodic,
                                                       FFT::Boundary::periodic},
                std::pair<FFT::Boundary,FFT::Boundary>{FFT::Boundary::even,
                                                       FFT::Boundary::even},
                std::pair<FFT::Boundary,FFT::Boundary>{FFT::Boundary::even,
                                                       FFT::Boundary::odd },
                std::pair<FFT::Boundary,FFT::Boundary>{FFT::Boundary::odd,
                                                       FFT::Boundary::even},
                std::pair<FFT::Boundary,FFT::Boundary>{FFT::Boundary::odd,
                                                       FFT::Boundary::odd },
                std::pair<FFT::Boundary,FFT::Boundary>{FFT::Boundary::even_node,
                                                       FFT::Boundary::even_node},
                std::pair<FFT::Boundary,FFT::Boundary>{FFT::Boundary::even_node,
                                                       FFT::Boundary::odd_node },
                std::pair<FFT::Boundary,FFT::Boundary>{FFT::Boundary::odd_node,
                                                       FFT::Boundary::even_node},
                std::pair<FFT::Boundary,FFT::Boundary>{FFT::Boundary::odd_node,
                                                       FFT::Boundary::odd_node }};
        int ncasesy = (AMREX_SPACEDIM > 1) ? ncases : 1;
        int ncasesz = (AMREX_SPACEDIM > 2) ? ncases : 1;
        for (int zcase = 0; zcase < ncasesz; ++zcase) {
        for (int ycase = 0; ycase < ncasesy; ++ycase) {
        for (int xcase = 0; xcase < ncases ; ++xcase) {
            Array<std::pair<FFT::Boundary,FFT::Boundary>,AMREX_SPACEDIM>
                fft_bc{AMREX_D_DECL(bcs[xcase],bcs[ycase],bcs[zcase])};
            amrex::Print() << "  Testing (";
            for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                amrex::Print() << "(" << getEnumNameString(fft_bc[idim].first)
                               << "," << getEnumNameString(fft_bc[idim].second)
                               << ")";
                if (idim+1 < AMREX_SPACEDIM) { amrex::Print() << " "; }
            }
            amrex::Print() << ")\n";

            mf2.setVal(std::numeric_limits<Real>::max());

            FFT::R2X fft(geom.Domain(), fft_bc);
            auto scaling_factor = fft.scalingFactor();
            fft.forwardThenBackward(mf, mf2, [=] AMREX_GPU_DEVICE (int, int, int, auto& sp)
            {
                sp *= scaling_factor;
            });

            MultiFab::Subtract(mf2, mf, 0, 0, 1, 0);

            auto error = mf2.norminf();
            amrex::Print() << "    Expected to be close to zero: " << error << "\n";
#ifdef AMREX_USE_FLOAT
            auto eps = 2.e-6F;
#else
            auto eps = 1.e-13;
#endif
            AMREX_ALWAYS_ASSERT(error < eps);
        }}}

        // Small domains with odd and even sizes: round trip, and the forward
        // transform against a direct evaluation of its definition.
        for (auto const& sz : {IntVect(AMREX_D_DECL(31,15,7)),
                               IntVect(AMREX_D_DECL( 2, 3,5)),
                               IntVect(AMREX_D_DECL( 3, 2,4)),
                               IntVect(AMREX_D_DECL( 9, 5,6))})
        {
            Box sdom(IntVect(0), sz-1);
            BoxArray sba(sdom);
            DistributionMapping sdm(sba);
            MultiFab smf(sba,sdm,1,0), smf2(sba,sdm,1,0);
            auto const& sma = smf.arrays();
            ParallelFor(smf, [=] AMREX_GPU_DEVICE (int b, int i, int j, int k)
            {
                sma[b](i,j,k) = Real((7*i+13*j+29*k)%11 - 5);
            });

            Array<int,3> len{AMREX_D_DECL(sz[0],sz[1],sz[2])};
            for (int idim = AMREX_SPACEDIM; idim < 3; ++idim) { len[idim] = 1; }
            Array<int,3> stride{1, len[0], len[0]*len[1]};
            auto npts = sdom.numPts();
            Vector<std::complex<double>> spec(npts), line;
            Gpu::DeviceVector<GpuComplex<Real>> dref(npts);
            Real rt_error = 0, sp_error = 0;

            for (int zcase = 0; zcase < ncasesz; ++zcase) {
            for (int ycase = 0; ycase < ncasesy; ++ycase) {
            for (int xcase = 0; xcase < ncases ; ++xcase) {
                Array<int,3> icase{xcase,ycase,zcase};
                Array<std::pair<FFT::Boundary,FFT::Boundary>,AMREX_SPACEDIM>
                    fft_bc{AMREX_D_DECL(bcs[xcase],bcs[ycase],bcs[zcase])};

                // Reference: one direction at a time.
                for (Long ip = 0; ip < npts; ++ip) {
                    auto i = int(ip % len[0]);
                    auto j = int((ip / len[0]) % len[1]);
                    auto k = int(ip / (Long(len[0])*len[1]));
                    spec[ip] = double((7*i+13*j+29*k)%11 - 5);
                }
                for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                    int n = len[idim];
                    line.resize(n);
                    for (Long ip = 0; ip < npts; ++ip) {
                        if ((ip/stride[idim]) % n != 0) { continue; }
                        for (int m = 0; m < n; ++m) {
                            line[m] = spec[ip+m*stride[idim]];
                        }
                        for (int m = 0; m < n; ++m) {
                            std::complex<double> r = 0;
                            for (int l = 0; l < n; ++l) {
                                const auto pi = Math::pi<double>();
                                if (icase[idim] == 0) { // periodic
                                    r += line[l] * std::polar(1.0, -2.*pi*l*m/n);
                                } else if (icase[idim] == 1) { // (even,even)
                                    r += line[l] * (2.*std::cos(pi*(l+0.5)*m/n));
                                } else if (icase[idim] == 2) { // (even,odd)
                                    r += line[l] * (2.*std::cos(pi*(l+0.5)*(m+0.5)/n));
                                } else if (icase[idim] == 3) { // (odd,even)
                                    r += line[l] * (2.*std::sin(pi*(l+0.5)*(m+0.5)/n));
                                } else if (icase[idim] == 4) { // (odd,odd)
                                    r += line[l] * (2.*std::sin(pi*(l+0.5)*(m+1)/n));
                                } else if (icase[idim] == 5) { // (even_node,even_node)
                                    double w = (l == 0 || l == n-1) ? 1. : 2.;
                                    r += line[l] * (w*std::cos(pi*l*m/(n-1)));
                                } else if (icase[idim] == 6) { // (even_node,odd_node)
                                    double w = (l == 0) ? 1. : 2.;
                                    r += line[l] * (w*std::cos(pi*l*(m+0.5)/n));
                                } else if (icase[idim] == 7) { // (odd_node,even_node)
                                    double w = (l == n-1) ? 1. : 2.;
                                    r += line[l] * (w*std::sin(pi*(l+1)*(m+0.5)/n));
                                } else { // (odd_node,odd_node)
                                    r += line[l] * (2.*std::sin(pi*(l+1)*(m+1)/(n+1)));
                                }
                            }
                            spec[ip+m*stride[idim]] = r;
                        }
                    }
                }
                Gpu::PinnedVector<GpuComplex<Real>> href(npts);
                for (Long ip = 0; ip < npts; ++ip) {
                    href[ip] = GpuComplex<Real>(Real(spec[ip].real()), Real(spec[ip].imag()));
                }
                Gpu::copy(Gpu::hostToDevice, href.begin(), href.end(), dref.begin());

                FFT::R2X fft(sdom, fft_bc);
                auto scaling_factor = fft.scalingFactor();

                smf2.setVal(std::numeric_limits<Real>::max());
                fft.forwardThenBackward(smf, smf2, [=] AMREX_GPU_DEVICE (int, int, int, auto& sp)
                {
                    sp *= scaling_factor;
                });
                MultiFab::Subtract(smf2, smf, 0, 0, 1, 0);
                rt_error = std::max(rt_error, smf2.norminf());

                // Subtracting the reference from the forward result must
                // leave nothing for the backward transform.
                smf2.setVal(std::numeric_limits<Real>::max());
                auto const* pref = dref.data();
                int nx = len[0];
                int ny = len[1];
                fft.forwardThenBackward(smf, smf2, [=] AMREX_GPU_DEVICE (int i, int j, int k, auto& sp)
                {
                    auto r = pref[i+nx*(j+ny*k)];
                    if constexpr (std::is_arithmetic_v<std::decay_t<decltype(sp)>>) {
                        sp -= r.real();
                    } else {
                        sp -= r;
                    }
                    sp *= scaling_factor;
                });
                sp_error = std::max(sp_error, smf2.norminf());
            }}}

            amrex::Print() << "  Small domain " << sdom << ": roundtrip error " << rt_error
                           << ", forward error " << sp_error << "\n";
#ifdef AMREX_USE_FLOAT
            auto seps = 1.e-4F;
#else
            auto seps = 1.e-12;
#endif
            AMREX_ALWAYS_ASSERT((rt_error < seps) && (sp_error < seps));
        }

#if (AMREX_SPACEDIM > 1)
        // Degenerate domains and 2D/1D modes.  scalingFactor must count only
        // the directions actually transformed.
        {
            Vector<Box> domains
#if (AMREX_SPACEDIM == 2)
                {Box(IntVect(0),IntVect(0,31)),
                 Box(IntVect(0),IntVect(31,0)),
                 Box(IntVect(0),IntVect(31,15)),
                 Box(IntVect(0),IntVect(31,15),IntVect(1))}; // nodal
#else
                {Box(IntVect(0),IntVect(0,31,15)),
                 Box(IntVect(0),IntVect(31,0,15)),
                 Box(IntVect(0),IntVect(31,15,0)),
                 Box(IntVect(0),IntVect(31,15,7)),
                 Box(IntVect(0),IntVect(31,15,7),IntVect(1))}; // nodal
#endif
            Vector<std::pair<std::string,FFT::Info>> modes;
            modes.emplace_back("plain", test_info());
#if (AMREX_SPACEDIM == 2)
            modes.emplace_back("oned_mode", test_info().setOneDMode(true));
#else
            modes.emplace_back("twod_mode", test_info().setTwoDMode(true));
            modes.emplace_back("oned+twod_mode",
                               test_info().setOneDMode(true).setTwoDMode(true));
#endif
            Vector<Array<std::pair<FFT::Boundary,FFT::Boundary>,AMREX_SPACEDIM>> dbcs
                {{AMREX_D_DECL(bcs[0],bcs[0],bcs[0])},
                 {AMREX_D_DECL(bcs[1],bcs[4],bcs[2])},
                 {AMREX_D_DECL(bcs[0],bcs[3],bcs[1])},
                 {AMREX_D_DECL(bcs[2],bcs[0],bcs[4])},
                 {AMREX_D_DECL(bcs[3],bcs[1],bcs[0])},
                 {AMREX_D_DECL(bcs[5],bcs[5],bcs[5])},
                 {AMREX_D_DECL(bcs[0],bcs[5],bcs[1])},
                 {AMREX_D_DECL(bcs[5],bcs[0],bcs[5])},
                 {AMREX_D_DECL(bcs[5],bcs[8],bcs[6])},
                 {AMREX_D_DECL(bcs[7],bcs[0],bcs[5])}};

            for (auto const& dom : domains) {
            for (auto const& [tag, info] : modes) {
            for (auto const& dbc : dbcs) {
                BoxArray dba(dom);
                DistributionMapping ddm(dba);
                MultiFab dmf(dba,ddm,1,0), dmf2(dba,ddm,1,0);
                auto const& dma = dmf.arrays();
                ParallelFor(dmf, [=] AMREX_GPU_DEVICE (int b, int i, int j, int k)
                {
                    dma[b](i,j,k) = std::sin(0.3_rt*Real(i) + 0.1_rt)
                        * std::cos(0.7_rt*Real(j) + 0.2_rt)
                        * std::sin(0.5_rt*Real(k) + 0.3_rt);
                });
                dmf2.setVal(std::numeric_limits<Real>::max());

                FFT::R2X fft(dom, dbc, info);
                auto const dscaling = fft.scalingFactor();

                // Expected: the first two non-degenerate directions in
                // twod_mode, only the first one in oned_mode, all otherwise.
                int ntrans = AMREX_SPACEDIM;
                if (info.oned_mode) { ntrans = 1; } else if (info.twod_mode) { ntrans = 2; }
                Long r = 1;
                for (int idim = 0; idim < AMREX_SPACEDIM && ntrans > 0; ++idim) {
                    if (dom.length(idim) > 1) {
                        Long n = dom.length(idim);
                        if (dbc[idim].first == FFT::Boundary::periodic) {
                            r *= n;
                        } else if (dbc[idim] == bcs[5]) { // DCT-I
                            r *= 2*(n-1);
                        } else if (dbc[idim] == bcs[8]) { // DST-I
                            r *= 2*(n+1);
                        } else {
                            r *= 2*n;
                        }
                        --ntrans;
                    }
                }
                auto const expected = Real(1)/Real(r);

                amrex::Print() << "  Degenerate " << dom << " " << tag << " (";
                for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
                    amrex::Print() << getEnumNameString(dbc[idim].first) << ","
                                   << getEnumNameString(dbc[idim].second)
                                   << (idim+1 < AMREX_SPACEDIM ? "; " : "");
                }
                amrex::Print() << "), scaling factor " << dscaling
                               << ", expected " << expected;
                AMREX_ALWAYS_ASSERT(dscaling == expected);

                if (!info.twod_mode) {
                    // Only the default mode has a public transform interface.
                    fft.forwardThenBackward(dmf, dmf2,
                        [=] AMREX_GPU_DEVICE (int, int, int, auto& sp)
                    {
                        sp *= dscaling;
                    });
                    MultiFab::Subtract(dmf2, dmf, 0, 0, 1, 0);
                    auto error = dmf2.norminf();
                    amrex::Print() << ", roundtrip error " << error;
#ifdef AMREX_USE_FLOAT
                    auto deps = 1.e-6F;
#else
                    auto deps = 1.e-13;
#endif
                    AMREX_ALWAYS_ASSERT(error < deps);
                }
                amrex::Print() << "\n";
            }}}
        }
#endif
    }
    amrex::Finalize();
}
