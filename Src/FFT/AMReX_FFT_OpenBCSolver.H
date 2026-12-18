#ifndef AMREX_FFT_OPENBC_SOLVER_H_
#define AMREX_FFT_OPENBC_SOLVER_H_

#include <AMReX_FFT_R2C.H>

namespace amrex::FFT
{

/**
 * \file AMReX_FFT_OpenBCSolver.H
 *
 * FFT-based solver for open-boundary convolution problems via Green's functions.
 */

/**
 * \ingroup amrex_fft
 * \brief Convolution-based solver for open boundary conditions using Green's functions.
 *
 * The class wraps an internal `R2C` plan and multiplies spectral data by a user-provided
 * Green's function to solve Laplace/Poisson problems on a rectangular domain.
 * It currently solves one right-hand-side component per call; the supplied
 * `FFT::Info` must have `batch_size == 1`.
 */
template <typename T = Real>
class OpenBCSolver
{
public:
    using MF = typename R2C<T>::MF;
    using cMF = typename R2C<T>::cMF;

    /**
     * \brief Build a solver over \p domain using the FFT Info settings in \p info.
     *
     * \param domain Physical domain (cell or nodal indexing).
     * \param info   Optional FFT configuration. Batched solves are not supported.
     * \param nghost Ghost cells of the solution outside \p domain that solve()
     *               computes, with the values of a solver built on the domain grown
     *               by \p nghost. Up to one ghost cell, the FFT is not longer than
     *               without. With FFT::Info::twod_mode, the z component is ignored.
     */
    explicit OpenBCSolver (Box const& domain, Info const& info = Info{},
                           IntVect const& nghost = IntVect(0));

    /**
     * \brief Populate the spectral Green's function used by subsequent solves.
     *
     * \tparam F Callable type satisfying `T(int i, int j, int k)`.
     * \param greens_function Functor that evaluates the physical-space Green's function.
     *
     * \note With FFT::Info::twod_mode, the function must not depend on `k`,
     *       which is not a z index of the domain.
     */
    template <class F>
    void setGreensFunction (F const& greens_function);

    /**
     * \brief Index box in which this process evaluates the Green's function.
     *
     * setGreensFunction() calls its functor only at indices in this box. A caller
     * can use it to prepare data the functor needs, such as a table.
     *
     * \note With FFT::Info::twod_mode, the z range of the box is that of the
     *       functor's `k`. It is not a z range of the domain.
     *
     * \return The box, or an empty box if this process makes no calls.
     */
    [[nodiscard]] Box greensFunctionBox () const;

    /**
     * \brief Solve for \p phi given right-hand side \p rho.
     *
     * Cells inside the domain are computed, and so are the ghost cells
     * outside it up to the \p nghost given to the constructor. Values in
     * other ghost cells of \p phi outside the domain are unspecified.
     *
     * \param phi Solution MultiFab (overwritten in place).
     * \param rho Right-hand-side MultiFab.
     */
    void solve (MF& phi, MF const& rho);

    /**
     * \brief Access the physical domain this solver was built for.
     *
     * \return Original (un-extended) problem domain.
     */
    [[nodiscard]] Box const& Domain () const { return m_domain; }

    /**
     * \brief Access the one-sided padded length used to build the internal FFT domain.
     *
     * \return Padded length before the open-boundary convolution domain is doubled.
     */
    [[nodiscard]] IntVect const& PaddedLength () const { return m_padded_length; }

    /**
     * \brief Access the spectral Green's function held by this solver.
     *
     * This lets a caller keep its own set of Green's functions and move them into and
     * out of the solver, for instance with std::swap, instead of recomputing them with
     * setGreensFunction(). Since solve() only reads the spectral Green's function, one
     * moved in this way needs no further preparation.
     *
     * \note In 2D, this is an alias of the Green's function R2C's spectral data.
     *       Callers may write through it, but must not swap or otherwise re-seat it,
     *       because a later setGreensFunction() writes into the aliased array.
     *
     * \return The spectral Green's function.
     */
    [[nodiscard]] cMF& greensFunctionFFT () noexcept { return m_G_fft; }

    /**
     * \brief Access the spectral Green's function held by this solver.
     *
     * \return The spectral Green's function.
     */
    [[nodiscard]] cMF const& greensFunctionFFT () const noexcept { return m_G_fft; }

private:
    static IntVect make_nghost (IntVect nghost, Info const& info);
    static IntVect make_padded_length (Box const& domain, Info const& info,
                                       IntVect const& nghost);
    static Box make_grown_domain (Box const& domain, IntVect const& padded_len,
                                  Info const& info);

    Box m_domain;
    Info m_info;
    IntVect m_nghost;
    IntVect m_padded_length;
    R2C<T> m_r2c;
    cMF m_G_fft;
    std::unique_ptr<R2C<T>> m_r2c_green;
};

template <typename T>
IntVect OpenBCSolver<T>::make_nghost (IntVect nghost, Info const& info)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(nghost.allGE(0),
        "FFT::OpenBCSolver: nghost must not be negative");
#if (AMREX_SPACEDIM == 3)
    if (info.twod_mode) { nghost[2] = 0; }
#else
    amrex::ignore_unused(info);
#endif
    return nghost;
}

template <typename T>
IntVect OpenBCSolver<T>::make_padded_length (Box const& domain, Info const& info,
                                             IntVect const& nghost)
{
    IntVect len = domain.length();
    int ndims = AMREX_SPACEDIM;
#if (AMREX_SPACEDIM == 3)
    if (info.twod_mode) { ndims = 2; }
#endif
    for (int idim = 0; idim < ndims; ++idim) {
        // The doubled FFT length 2*len gives exact results for source-target
        // distances up to len, len included because the Green's function is
        // even. The farthest ghost cell is len-1+nghost away from a source.
        len[idim] += std::max(nghost[idim]-1, 0);
        if (info.openbc_padding) {
            len[idim] = FFT::nextFastLen(len[idim], info.openbc_padding_nfactors);
        }
    }
    return len;
}

template <typename T>
Box OpenBCSolver<T>::make_grown_domain (Box const& domain, IntVect const& padded_len,
                                        Info const& info)
{
    // Checked here because this runs before the R2C member is built.
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!info.oned_mode,
        "FFT::OpenBCSolver does not support FFT::Info::oned_mode");
    IntVect len = padded_len;
    int ndims = AMREX_SPACEDIM;
#if (AMREX_SPACEDIM == 3)
    if (info.twod_mode) { ndims = 2; }
#else
    amrex::ignore_unused(info);
#endif
    for (int idim = 0; idim < ndims; ++idim) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            len[idim] <= std::numeric_limits<int>::max()/2,
            "FFT::OpenBCSolver: padded domain length exceeds int range");
        len[idim] *= 2;
    }
    return Box(domain.smallEnd(), domain.smallEnd()+len-IntVect(1), domain.ixType());
}

template <typename T>
OpenBCSolver<T>::OpenBCSolver (Box const& domain, Info const& info, IntVect const& nghost)
    : m_domain(domain),
      m_info(info),
      m_nghost(OpenBCSolver<T>::make_nghost(nghost, info)),
      m_padded_length(OpenBCSolver<T>::make_padded_length(domain, info, m_nghost)),
      // In 3D, the R2C keeps the lower half in z only, plus 2*nghost planes
      // for the ghost cells, see solve().
      m_r2c(OpenBCSolver<T>::make_grown_domain(domain, m_padded_length, info),
            m_info.setDomainStrategy(FFT::DomainStrategy::slab),
            (AMREX_SPACEDIM == 3) && !info.twod_mode
                && 2*m_nghost[AMREX_SPACEDIM-1] < m_padded_length[AMREX_SPACEDIM-1],
            (AMREX_SPACEDIM == 3) && !info.twod_mode ? 2*m_nghost[AMREX_SPACEDIM-1] : 0)
{
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_info.batch_size == 1,
        "FFT::OpenBCSolver does not support FFT::Info::batch_size > 1");

#if (AMREX_SPACEDIM == 3)
    if (m_info.twod_mode) {
        auto gdom = make_grown_domain(domain, m_padded_length, m_info);
        gdom.enclosedCells(2);
        gdom.setSmall(2, 0);
        // One plane of G on each rank that has spectral data. This is not
        // the number of z points: a nodal z is decomposed by cells.
        int nprocs = m_r2c.getSpectralData().first->size();
        gdom.setBig(2, nprocs-1);
        m_r2c_green = std::make_unique<R2C<T>>(gdom,m_info);
        auto [sd, ord] = m_r2c_green->getSpectralData();
        m_G_fft = cMF(*sd, amrex::make_alias, 0, 1);
    } else
#endif
    {
        amrex::ignore_unused(m_r2c_green);
        auto [sd, ord] = m_r2c.getSpectralData();
        amrex::ignore_unused(ord);
        m_G_fft.define(sd->boxArray(), sd->DistributionMap(), 1, 0);
    }
}

template <typename T>
template <class F>
void OpenBCSolver<T>::setGreensFunction (F const& greens_function)
{
    BL_PROFILE("OpenBCSolver::setGreensFunction");

    [[maybe_unused]] Gpu::SingleStreamRegion single_stream{};
    [[maybe_unused]] Gpu::SyncAtExitOnly no_sync{};

    auto* infab = m_info.twod_mode ? detail::get_fab(m_r2c_green->m_rx)
        :                             detail::get_fab(m_r2c.m_rx);
    auto lo = m_domain.smallEnd();
#if (AMREX_SPACEDIM == 3)
    // m_r2c_green's domain starts at z = 0.
    if (m_info.twod_mode) { lo[2] = 0; }
#endif
    auto const& lo3 = lo.dim3();
    // Hidden dimensions must have length 1, not 0, so that the mirror plane
    // checks below cannot fire on them.
    auto const len3d = m_padded_length.dim3(1);
    GpuArray<int,3> len{len3d.x, len3d.y, len3d.z};
    // The Green's function on the mirror plane at len only reaches ghost
    // cells of the solution. Without them, it is set to zero.
    auto const ng3d = m_nghost.dim3(0);
    GpuArray<bool,3> zero_mirror{ng3d.x == 0, ng3d.y == 0, ng3d.z == 0};
    if (infab) {
        auto const& a = infab->array();
        auto box = infab->box();
        GpuArray<int,3> nimages{1,1,1};
        int ndims = m_info.twod_mode ? AMREX_SPACEDIM-1 : AMREX_SPACEDIM;
        for (int idim = 0; idim < ndims; ++idim) {
            if (box.smallEnd(idim) == lo[idim] && box.length(idim) == 2*len[idim]) {
                box.growHi(idim, -len[idim]+1); // +1 to include the middle plane
                nimages[idim] = 2;
            }
        }
        AMREX_ASSERT(nimages[0] == 2);
        box.shift(-lo);
        amrex::ParallelForOMP(box, [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            T G;
            if ((i == len[0] && zero_mirror[0]) ||
                (j == len[1] && zero_mirror[1]) ||
                (k == len[2] && zero_mirror[2])) {
                G = 0;
            } else {
                auto ii = i;
                auto jj = (j > len[1]) ? 2*len[1]-j : j;
                auto kk = (k > len[2]) ? 2*len[2]-k : k;
                G = greens_function(ii+lo3.x,jj+lo3.y,kk+lo3.z);
            }
            for (int koff = 0; koff < nimages[2]; ++koff) {
                int k2 = (koff == 0) ?  k : 2*len[2]-k;
                if ((k2 == 2*len[2]) || (koff == 1 && k == len[2])) {
                    continue;
                }
                for (int joff = 0; joff < nimages[1]; ++joff) {
                    int j2 = (joff == 0) ?  j : 2*len[1]-j;
                    if ((j2 == 2*len[1]) || (joff == 1 && j == len[1])) {
                        continue;
                    }
                    for (int ioff = 0; ioff < nimages[0]; ++ioff) {
                        int i2 = (ioff == 0) ?  i : 2*len[0]-i;
                        if ((i2 == 2*len[0]) || (ioff == 1 && i == len[0])) {
                            continue;
                        }
                        a(i2+lo3.x,j2+lo3.y,k2+lo3.z) = G;
                    }
                }
            }
        });
    }

    if (m_info.twod_mode) {
        m_r2c_green->forward(m_r2c_green->m_rx);
    } else {
        // In 3D, m_rx holds the lower half in z only. The upper half is its
        // mirror image.
        m_r2c.m_openbc_mirror = m_r2c.m_openbc_half;
        m_r2c.forward(m_r2c.m_rx);
        m_r2c.m_openbc_mirror = false;
    }

    if (!m_info.twod_mode) {
        auto [sd, ord] = m_r2c.getSpectralData();
        amrex::ignore_unused(ord);
        auto const* srcfab = detail::get_fab(*sd);
        if (srcfab) {
            auto* dstfab = detail::get_fab(m_G_fft);
            if (dstfab) {
                Gpu::dtod_memcpy_async(dstfab->dataPtr(), srcfab->dataPtr(), dstfab->nBytes());
            } else {
                amrex::Abort("FFT::OpenBCSolver: how did this happen");
            }
        }
    }
}

template <typename T>
Box OpenBCSolver<T>::greensFunctionBox () const
{
    // The box is set up as in setGreensFunction.
    auto const& rx = m_info.twod_mode ? m_r2c_green->m_rx : m_r2c.m_rx;
    auto const* infab = detail::get_fab(rx);
    // An empty result has the index type of a non-empty one.
    Box const empty_box(IntVect(1), IntVect(0), rx.ixType());
    if (!infab) { return empty_box; }

    auto lo = m_domain.smallEnd();
#if (AMREX_SPACEDIM == 3)
    // m_r2c_green's domain starts at z = 0.
    if (m_info.twod_mode) { lo[2] = 0; }
#endif
    auto const& len = m_padded_length;
    auto box = infab->box();
    int ndims = m_info.twod_mode ? AMREX_SPACEDIM-1 : AMREX_SPACEDIM;
    for (int idim = 0; idim < ndims; ++idim) {
        if (box.smallEnd(idim) == lo[idim] && box.length(idim) == 2*len[idim]) {
            box.growHi(idim, -len[idim]+1); // +1 to include the middle plane
        }
    }
    box.shift(-lo);

    // The kernel evaluates i > len at 2*len-i. It skips i == len, unless the
    // solver computes ghost cells in that direction.
    for (int idim = 0; idim < ndims; ++idim) {
        int b = box.smallEnd(idim);
        int e = box.bigEnd(idim);
        bool const skip_mirror = (m_nghost[idim] == 0);
        if (skip_mirror) {
            if (b == len[idim]) { ++b; }
            if (e == len[idim]) { --e; }
        }
        if (b > e) { return empty_box; }
        int const bb = (b > len[idim]) ? 2*len[idim]-b : b;
        int const ee = (e > len[idim]) ? 2*len[idim]-e : e;
        box.setSmall(idim, std::min(bb,ee));
        // A box with indices on both sides of len reaches len-1, or len if
        // the kernel evaluates it.
        int const top = skip_mirror ? len[idim]-1 : len[idim];
        box.setBig(idim, (b < len[idim] && e > len[idim]) ? top : std::max(bb,ee));
    }
    box.shift(lo);
    return box;
}

template <typename T>
void OpenBCSolver<T>::solve (MF& phi, MF const& rho)
{
    BL_PROFILE("OpenBCSolver::solve");

    [[maybe_unused]] Gpu::SingleStreamRegion single_stream{};
    [[maybe_unused]] Gpu::SyncAtExitOnly no_sync{};

    // In 3D, the R2C keeps the lower half in z plus 2*nghost planes. The
    // right-hand side goes in shifted up by nghost, so that the solution
    // from nghost below the domain to nghost above it lies on those planes.
    // Ghost cells below the domain in the other directions are periodic
    // images.
    IntVect shift(0);
#if (AMREX_SPACEDIM == 3)
    if (m_r2c.m_openbc_half) { shift[2] = m_nghost[2]; }
#endif

    auto& inmf = m_r2c.m_rx;
    inmf.setVal(T(0));
    if (shift == IntVect(0)) {
        inmf.ParallelCopy(rho, 0, 0, 1);
    } else {
        m_r2c.make_m_rx_alias(inmf.ixType(), shift).ParallelCopy(rho, 0, 0, 1);
    }

    m_r2c.forward(inmf);

    auto scaling_factor = m_r2c.scalingFactor();

    auto const* gfab = detail::get_fab(m_G_fft);
    if (gfab) {
        auto [sd, ord] = m_r2c.getSpectralData();
        amrex::ignore_unused(ord);
        auto* rhofab = detail::get_fab(*sd);
        if (rhofab) {
            auto* pdst = rhofab->dataPtr();
            auto const* psrc = gfab->dataPtr();
            Box const& rhobox = rhofab->box();
#if (AMREX_SPACEDIM == 3)
            Long leng = gfab->box().numPts();
            AMREX_ASSERT(m_info.twod_mode
                         ? (gfab->box().length(2) == 1 &&
                            leng == (rhobox.length(0) * rhobox.length(1)))
                         : (leng == rhobox.numPts()));
#endif
            amrex::ParallelForOMP(rhobox.numPts(), [=] AMREX_GPU_DEVICE (Long i)
            {
#if (AMREX_SPACEDIM == 3)
                Long isrc = i % leng;
#else
                Long isrc = i;
#endif
                pdst[i] *= psrc[isrc] * scaling_factor;
            });
        } else {
            amrex::Abort("FFT::OpenBCSolver::solve: how did this happen?");
        }
    }

    // Ghost cells of phi beyond m_nghost may be written too, with values
    // that are not exact.
    int ndims = AMREX_SPACEDIM;
#if (AMREX_SPACEDIM == 3)
    if (m_info.twod_mode) { ndims = 2; }
#endif
    IntVect period(0);
    for (int idim = 0; idim < ndims; ++idim) {
        if (m_nghost[idim] > 0 && shift[idim] == 0) {
            period[idim] = 2*m_padded_length[idim];
        }
    }
    m_r2c.backward_doit(phi, phi.nGrowVect(), Periodicity(period), 0, shift);
}

}

#endif
