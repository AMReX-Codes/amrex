#ifndef AMREX_FFT_R2C_H_
#define AMREX_FFT_R2C_H_
#include <AMReX_Config.H>

#include <AMReX_MultiFab.H>
#include <AMReX_FFT_Helper.H>
#include <algorithm>
#include <map>
#include <numeric>
#include <tuple>

namespace amrex::FFT
{

/**
 * \file AMReX_FFT_R2C.H
 *
 * Parallel real-to-complex FFT wrappers that operate on MultiFabs/FabArrays.
 */

template <typename T> class OpenBCSolver;
template <typename T> class Poisson;
template <typename T> class PoissonHybrid;

/**
 * \ingroup amrex_fft
 * \brief Parallel Discrete Fourier Transform
 *
 * This class supports Fourier transforms between real and complex data. The
 * name R2C indicates that the forward transform converts real data to
 * complex data, while the backward transform converts complex data to real
 * data. It should be noted that both directions of transformation are
 * supported, not just from real to complex. The scaling follows the FFTW
 * convention, where applying the forward transform followed by the backward
 * transform scales the original data by the size of the input array.
 *
 * The arrays are assumed to be in column-major, which is different from
 * FFTW's row-major layout. Because the complex domain data have the
 * Hermitian symmetry, only half of the data in the complex domain are
 * stored. If the real domain size is nx * ny * nz, the complex domain's
 * size will be (nx/2+1) * ny * nz.
 *
 * For more details, we refer the users to
 * https://amrex-codes.github.io/amrex/docs_html/FFT_Chapter.html.
 */
template <typename T = Real, FFT::Direction D = FFT::Direction::both, bool C = false>
class R2C
{
public:
    using cMF = FabArray<BaseFab<GpuComplex<T> > >;
    using MF = std::conditional_t
        <C, cMF, std::conditional_t<std::is_same_v<T,Real>,
                                    MultiFab, FabArray<BaseFab<T> > >>;

    template <typename U> friend class OpenBCSolver;
    template <typename U> friend class Poisson;
    template <typename U> friend class PoissonHybrid;
    template <typename U> friend class CrossProj;

    /**
     * \brief Constructor
     *
     * \param domain the forward domain (i.e., the domain of the real data)
     * \param info optional information
     */
    explicit R2C (Box const& domain, Info const& info = Info{});

    /**
     * \brief Constructor
     *
     * If AMREX_SPACEDIM is 3 and you want to do 2D FFT, you just need to
     * set the size of one of the dimensions to 1.
     *
     * \param domain_size size of the forward domain (i.e., the real data domain)
     * \param info optional information
     */
    explicit R2C (std::array<int,AMREX_SPACEDIM> const& domain_size,
                  Info const& info = Info{});

    ~R2C ();

    R2C (R2C const&) = delete;
    R2C (R2C &&) = delete;
    R2C& operator= (R2C const&) = delete;
    R2C& operator= (R2C &&) = delete;

    /**
     * \brief Set local domain
     *
     * This is needed, only if one uses the raw pointer interfaces, not the
     * amrex::MulitFab interfaces. This may contain collective MPI calls. So
     * all processes even if their local size is zero should call. This
     * function informs AMReX the domain decomposition chosen by the user
     * for the forward domain (i.e., real data domain). There is no
     * constraint on the domain decomposition strategy. One can do 1D, 2D or
     * 3D domain decomposition. Alternatively, one could also let AMReX
     * choose for you by calling getLocalDomain. The latter could
     * potentially reduce data communication.
     *
     * Again, this is needed, only if one uses the raw pointer
     * interfaces. Only one of the functions, setLocalDomain and
     * getLocalDomain, should be called.
     *
     * This should only be called once unless the domain decomposition
     * changes.
     *
     * \param local_start Starting indices of the local domain in each direction.
     * \param local_size  Extent of the local domain handled by this rank.
     */
    void setLocalDomain (std::array<int,AMREX_SPACEDIM> const& local_start,
                         std::array<int,AMREX_SPACEDIM> const& local_size);

    /**
     * \brief Get local domain
     *
     * This function returns the domain decomposition chosen by AMReX. The
     * first part of the pair is the local starting indices, and the second
     * part is the local domain size.
     *
     * This is needed, only if one uses the raw pointer interfaces, not the
     * amrex::MulitFab interfaces. Only one of the functions, setLocalDomain
     * and getLocalDomain, should be called.
     *
     * \return Pair of (local start indices, local extents).
     */
    std::pair<std::array<int,AMREX_SPACEDIM>,std::array<int,AMREX_SPACEDIM>>
    getLocalDomain () const;

    /**
     * \brief Set local spectral domain
     *
     * This is needed, only if one uses the raw pointer interfaces, not the
     * amrex::MulitFab interfaces. This may contain collective MPI calls. So
     * all processes even if their local size is zero should call. This
     * function informs AMReX the domain decomposition chosen by the user
     * for the complex data domain. There is no constraint on the domain
     * decomposition strategy. One can do 1D, 2D or 3D domain
     * decomposition. Alternatively, one could also let AMReX choose for you
     * by calling getLocalSpectralDomain. The latter could potentially
     * reduce data communication.
     *
     * Again, this is needed, only if one uses the raw pointer
     * interfaces. Only one of the functions, setLocalSpectralDomain and
     * getLocalSpectralDomain, should be called. Note that one could use
     * this function together with getLocalDomain. That is the user is
     * allowed to choose their own spectral domain decomposition, while let
     * AMReX choose the real data domain decomposition. Also note that the
     * entire spectral domain has the size of (nx+1)/2 * ny * nz, if the real
     * domain is nx * ny * nz.
     *
     * This should only be called once unless the domain decomposition
     * changes.
     *
     * \param local_start Starting indices of the local spectral sub-domain.
     * \param local_size  Extent of the spectral data handled by this rank.
     */
    void setLocalSpectralDomain (std::array<int,AMREX_SPACEDIM> const& local_start,
                                 std::array<int,AMREX_SPACEDIM> const& local_size);

    /**
     * \brief Get local spectral domain
     *
     * This function returns the domain decomposition chosen by AMReX for
     * the complex data spectral domain. The returned pair contains the
     * local starting indices and the local domain size.
     *
     * This is needed, only if one uses the raw pointer interfaces, not the
     * amrex::MulitFab interfaces. Only one of the functions,
     * setLocalSpectralDomain and getLocalSpectralDomain, should be called.
     * Note that one could use this function together with
     * setLocalDomain. That is the user is allowed to choose their own real
     * domain decomposition, while let AMReX choose the spectral data domain
     * decomposition. Also note that the entire spectral domain has the size
     * of (nx+1)/2 * ny * nz, if the real domain is nx * ny * nz.
     *
     * \return Pair of (local start indices, local extents).
     */
    std::pair<std::array<int,AMREX_SPACEDIM>,std::array<int,AMREX_SPACEDIM>>
    getLocalSpectralDomain () const;

    /**
     * \brief Forward and then backward transform
     *
     * This function is available only when this class template is
     * instantiated for transforms in both directions. It's more efficient
     * than calling the forward function that stores the spectral data in a
     * caller provided container followed by the backward function, because
     * this can avoid parallel communication between the internal data and
     * the caller's data container.
     *
     * \param inmf         input data in MultiFab or FabArray<BaseFab<float>>
     * \param outmf        output data in MultiFab or FabArray<BaseFab<float>>
     * \param post_forward a callable object for processing the post-forward
     *                     data before the backward transform. Its interface
     *                     is `void(int,int,int,GpuComplex<T>&)`, where the integers
     *                     are indices in the spectral space, and the reference
     *                     to the complex number allows for the modification of
     *                     the spectral data at that location. For a batched
     *                     transform, this callable is called once for each
     *                     component of the batch at each spectral point. If
     *                     the components are coupled (e.g., projecting a
     *                     vector field in spectral space), one can instead
     *                     use the interface
     *                     `void(int,int,int,CellData<GpuComplex<T>>)`, which
     *                     receives all components of the batch at that
     *                     spectral point at once.
     * \param incomp component index of input data
     * \param outcomp component index of output data
     */
    template <typename F, Direction DIR=D>
    requires (DIR == Direction::both)
    void forwardThenBackward (MF const& inmf, MF& outmf, F const& post_forward,
                              int incomp = 0, int outcomp = 0)
    {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            !m_info.twod_mode,
            "FFT::R2C::forwardThenBackward(post_forward) currently supports only !twod_mode");
        BL_PROFILE("FFT::R2C::forwardbackward");
        [[maybe_unused]] Gpu::SingleStreamRegion single_stream{};
        [[maybe_unused]] Gpu::SyncAtExitOnly no_sync{};
        this->forward(inmf, incomp);
        this->post_forward_doit_0(post_forward);
        this->backward(outmf, outcomp);
    }

    /**
     * \brief Forward transform
     *
     * The output is stored in this object's internal data. This function is
     * not available when this class template is instantiated for
     * backward-only transform.
     *
     * \param inmf input data in MultiFab or FabArray<BaseFab<float>>
     * \param incomp component index of input data
     */
    template <Direction DIR=D>
    requires ((DIR == Direction::forward) || (DIR == Direction::both))
    void forward (MF const& inmf, int incomp = 0);

    /**
     * \brief Forward transform
     *
     * This function is not available when this class template is
     * instantiated for backward-only transform.
     *
     * \param inmf input data in MultiFab or FabArray<BaseFab<float>>
     * \param outmf output data in FabArray<BaseFab<GpuComplex<T>>>
     * \param incomp component index of input data
     * \param outcomp component index of output data
     */
    template <Direction DIR=D>
    requires ((DIR == Direction::forward) || (DIR == Direction::both))
    void forward (MF const& inmf, cMF& outmf, int incomp = 0, int outcomp = 0);

    /**
     * \brief Forward transform
     *
     * This raw pointer version of forward requires
     * setLocalDomain/getLocalDomain and
     * setLocalSpectralDomain/getLocalSpectralDomain have been called
     * already. Note that one is allowed to call this function multiple
     * times after the set/get domain functions are called only once, unless
     * the domain decomposition changes. In fact, that is the preferred way
     * because it has better performance. All processes need to call this
     * function even if their local size is zero. If the local size is zero,
     * one can pass nullptrs.
     *
     * \param in  Real-domain input data laid out as specified by setLocalDomain.
     * \param out Complex-domain buffer that receives the Hermitian half-spectrum.
     */
    template <typename RT, typename CT, Direction DIR=D, bool CP=C>
    requires ((DIR == Direction::forward) || (DIR == Direction::both))
          && (((sizeof(RT)*2 == sizeof(CT)) && (!CP))
              || ((sizeof(RT) == sizeof(CT)) && CP))
    void forward (RT const* in, CT* out);

    /**
     * \brief Backward transform
     *
     * This function is available only when this class template is
     * instantiated for transforms in both directions.
     *
     * \param outmf output data in MultiFab or FabArray<BaseFab<float>>
     * \param outcomp component index of output data
     */
    template <Direction DIR=D>
    requires (DIR == Direction::both)
    void backward (MF& outmf, int outcomp = 0);

    /**
     * \brief Backward transform
     *
     * This function is not available when this class template is
     * instantiated for forward-only transform.
     *
     * \param inmf input data in FabArray<BaseFab<GpuComplex<T>>>
     * \param outmf output data in MultiFab or FabArray<BaseFab<float>>
     * \param incomp component index of input data
     * \param outcomp component index of output data
     */
    template <Direction DIR=D>
    requires ((DIR == Direction::backward) || (DIR == Direction::both))
    void backward (cMF const& inmf, MF& outmf, int incomp = 0, int outcomp = 0);

    /**
     * \brief Backward transform
     *
     * This raw pointer version of backward requires
     * setLocalDomain/getLocalDomain and
     * setLocalSpectralDomain/getLocalSpectralDomain have been called
     * already. Note that one is allowed to call this function multiple
     * times after the set/get domain functions are called only once unless
     * the domain decomposition changes. In fact, that is the preferred way
     * because it has better performance. All processes need to call this
     * function even if their local size is zero. If the local size is zero,
     * one can pass nullptrs.
     *
     * \param in  Complex-domain data.
     * \param out Real-domain buffer that receives the transformed data.
     */
    template <typename CT, typename RT, Direction DIR=D, bool CP=C>
    requires ((DIR == Direction::backward) || (DIR == Direction::both))
          && (((sizeof(RT)*2 == sizeof(CT)) && (!CP))
              || ((sizeof(RT) == sizeof(CT)) && CP))
    void backward (CT const* in, RT* out);

    /**
     * \brief Scaling factor. If the data goes through forward and then backward,
     * the result multiplied by the scaling factor is equal to the original
     * data.
     *
     * \return Normalization factor (1 divided by the logical domain size).
     */
    [[nodiscard]] T scalingFactor () const;

    /**
     * \brief Get the internal spectral data
     *
     * This function is not available when this class template is
     * instantiated for backward-only transform. For performance reasons,
     * the returned data array does not have the usual ordering of
     * `(x,y,z)`. The order is specified in the second part of the return
     * value.
     *
     * \return Pair of (spectral MultiFab pointer, permutation describing storage order).
     */
    template <Direction DIR=D>
    requires ((DIR == Direction::forward) || (DIR == Direction::both))
    std::pair<cMF*,IntVect> getSpectralData () const;


    /**
     * \brief Get BoxArray and DistributionMapping for spectral data
     *
     * The returned BoxArray and DistributionMapping can be used to build
     * FabArray<BaseFab<GpuComplex<T>>> for spectral data. The returned
     * BoxArray has the usual order of `(x,y,z)`.
     *
     * \return Layout describing the complex-space tiling and distribution.
     */
    [[nodiscard]] std::pair<BoxArray,DistributionMapping> getSpectralDataLayout () const;

    /**
     * \brief CUDA-visible hook that walks internal spectral data and applies \p post_forward.
     *
     * \param post_forward Functor invoked on each spectral coefficient (`void(int,int,int,GpuComplex<T>&)`).
     */
    template <typename F>
    void post_forward_doit_0 (F const& post_forward);

    template <typename F>
    /**
     * \brief CUDA-visible helper that redistributes and applies \p post_forward for the batched layout.
     *
     * \param post_forward Functor invoked on each spectral coefficient (`void(int,int,int,GpuComplex<T>&)`).
     */
    void post_forward_doit_1 (F const& post_forward);

private:

    // For OpenBCSolver. If openbc_half is true, the real data live on the
    // lower half of the domain in z only, plus openbc_extra planes above it.
    R2C (Box const& domain, Info const& info, bool openbc_half, int openbc_extra = 0);

    // rx_shift: m_rx holds the result shifted by +rx_shift from outmf's indices.
    void backward_doit (MF& outmf, IntVect const& ngout = IntVect(0),
                        Periodicity const& period = Periodicity::NonPeriodic(),
                        int outcomp = 0, IntVect const& rx_shift = IntVect(0));

    void backward_doit (cMF const& inmf, MF& outmf,
                        IntVect const& ngout = IntVect(0),
                        Periodicity const& period = Periodicity::NonPeriodic(),
                        int incomp = 0, int outcomp = 0);

    std::pair<Plan<T>,Plan<T>> make_c2c_plans (cMF& inout, int ndims) const;

    // Alias of m_rx with index type ix_type, its boxes shifted by -shift.
    [[nodiscard]] MF& make_m_rx_alias (IndexType const& ix_type,
                                       IntVect const& shift = IntVect(0));

    void copy_from_m_rx (MF& outmf, IntVect const& ngout, Periodicity const& period,
                         int outcomp, IntVect const& rx_shift);

    [[nodiscard]] Periodicity make_m_rx_alias_periodicity (IndexType const& ix_type,
                                                           Periodicity const& period) const;

    static Box make_domain_x (Box const& domain)
    {
        if constexpr (C) {
            return Box(IntVect(0), IntVect(AMREX_D_DECL(domain.length(0)-1,
                                                        domain.length(1)-1,
                                                        domain.length(2)-1)),
                       domain.ixType());
        } else {
            return Box(IntVect(0), IntVect(AMREX_D_DECL(domain.length(0)/2,
                                                        domain.length(1)-1,
                                                        domain.length(2)-1)),
                       domain.ixType());
        }
    }

    static Box make_domain_y (Box const& domain)
    {
        if constexpr (C) {
            return Box(IntVect(0), IntVect(AMREX_D_DECL(domain.length(1)-1,
                                                        domain.length(0)-1,
                                                        domain.length(2)-1)),
                       domain.ixType());
        } else {
            return Box(IntVect(0), IntVect(AMREX_D_DECL(domain.length(1)-1,
                                                        domain.length(0)/2,
                                                        domain.length(2)-1)),
                       domain.ixType());
        }
    }

    static Box make_domain_z (Box const& domain)
    {
        if constexpr (C) {
            return Box(IntVect(0), IntVect(AMREX_D_DECL(domain.length(2)-1,
                                                        domain.length(0)-1,
                                                        domain.length(1)-1)),
                       domain.ixType());
        } else {
            return Box(IntVect(0), IntVect(AMREX_D_DECL(domain.length(2)-1,
                                                        domain.length(0)/2,
                                                        domain.length(1)-1)),
                       domain.ixType());
        }
    }

    static std::pair<BoxArray,DistributionMapping>
    make_layout_from_local_domain (std::array<int,AMREX_SPACEDIM> const& local_start,
                                   std::array<int,AMREX_SPACEDIM> const& local_size);

    template <typename FA, typename RT>
    std::pair<std::unique_ptr<char,DataDeleter>,std::size_t>
    install_raw_ptr (FA& fa, RT const* p);

    Plan<T> m_fft_fwd_x{};
    Plan<T> m_fft_bwd_x{};
    Plan<T> m_fft_fwd_y{};
    Plan<T> m_fft_bwd_y{};
    Plan<T> m_fft_fwd_z{};
    Plan<T> m_fft_bwd_z{};

    // Comm meta-data. In the forward phase, we start with (x,y,z),
    // transpose to (y,x,z) and then (z,x,y). In the backward phase, we
    // perform inverse transpose.
    std::unique_ptr<detail::TransposeMetaData> m_cmd_x2y; // (x,y,z) -> (y,x,z)
    std::unique_ptr<detail::TransposeMetaData> m_cmd_y2x; // (y,x,z) -> (x,y,z)
    std::unique_ptr<detail::TransposeMetaData> m_cmd_y2z; // (y,x,z) -> (z,x,y)
    std::unique_ptr<detail::TransposeMetaData> m_cmd_z2y; // (z,x,y) -> (y,x,z)
    std::unique_ptr<detail::TransposeMetaData> m_cmd_x2z; // (x,y,z) -> (z,x,y)
    std::unique_ptr<detail::TransposeMetaData> m_cmd_z2x; // (z,x,y) -> (x,y,z)
    Swap01 m_dtos_x2y{};
    Swap01 m_dtos_y2x{};
    Swap02 m_dtos_y2z{};
    Swap02 m_dtos_z2y{};
    RotateFwd m_dtos_x2z{};
    RotateBwd m_dtos_z2x{};

    MF  m_rx;
    cMF m_cx;
    cMF m_cy;
    cMF m_cz;

    mutable MF m_raw_mf;
    mutable cMF m_raw_cmf;

    std::map<std::pair<IntVect,IntVect>,MF> m_rx_aliases; // key: index type, shift

    std::unique_ptr<char,DataDeleter> m_data_1;
    std::unique_ptr<char,DataDeleter> m_data_2;

    Box m_real_domain;
    Box m_spectral_domain_x;
    Box m_spectral_domain_y;
    Box m_spectral_domain_z;

    std::unique_ptr<R2C<T,D,C>> m_r2c_sub;
    detail::SubHelper m_sub_helper;

    //! Processes that own data, used by the collective strategies only.
    //! MPI_COMM_NULL on processes that own none.
    int m_nprocs_active = 0;
    MPI_Comm m_comm_active = MPI_COMM_NULL;
    bool m_owns_comm_active = false; // true if it must be freed

    Info m_info;

    bool m_do_alld_fft = false;
    bool m_slab_decomp = false;
    bool m_openbc_half = false;   // real data on the lower half in z only
    int m_openbc_extra = 0;       // and on this many planes above it
    bool m_openbc_mirror = false; // upper half is the mirror image, not zero
};

template <typename T, Direction D, bool C>
R2C<T,D,C>::R2C (Box const& domain, Info const& info)
    : R2C<T,D,C>(domain, info, false)
{}

template <typename T, Direction D, bool C>
R2C<T,D,C>::R2C (Box const& domain, Info const& info, bool openbc_half, int openbc_extra)
    : m_real_domain(domain),
      m_spectral_domain_x(make_domain_x(domain)),
#if (AMREX_SPACEDIM >= 2)
      m_spectral_domain_y(make_domain_y(domain)),
#if (AMREX_SPACEDIM == 3)
      m_spectral_domain_z(make_domain_z(domain)),
#endif
#endif
      m_sub_helper(domain),
      m_info(info),
      m_openbc_half(openbc_half),
      m_openbc_extra(openbc_half ? openbc_extra : 0)
{
    BL_PROFILE("FFT::R2C");

    static_assert(std::is_same_v<float,T> || std::is_same_v<double,T>);

    AMREX_ALWAYS_ASSERT(m_real_domain.numPts() > 1);
#if (AMREX_SPACEDIM == 2)
    AMREX_ALWAYS_ASSERT(!m_info.twod_mode);
#else
    if (m_info.twod_mode) {
        AMREX_ALWAYS_ASSERT((int(domain.length(0) > 1) +
                             int(domain.length(1) > 1) +
                             int(domain.length(2) > 1)) >= 2);
    }
#endif

    {
        Box subbox = m_sub_helper.make_box(m_real_domain);
        if (subbox.size() != m_real_domain.size()) {
            AMREX_ALWAYS_ASSERT(!m_openbc_half);
            m_r2c_sub = std::make_unique<R2C<T,D,C>>(subbox, m_info);
            return;
        }
    }

    int myproc = ParallelContext::MyProcSub();
    int nprocs = std::min(ParallelContext::NProcsSub(), m_info.nprocs);

#if (AMREX_SPACEDIM == 3)
    if (m_info.domain_strategy == DomainStrategy::automatic) {
        if (m_info.twod_mode) {
            m_info.domain_strategy = DomainStrategy::slab;
        } else {
            int shortside = m_real_domain.shortside();
            if (shortside < m_info.pencil_threshold*nprocs) {
                m_info.domain_strategy = DomainStrategy::pencil;
            } else {
                m_info.domain_strategy = DomainStrategy::slab;
            }
        }
    }

    if (!m_info.oned_mode) {
        if (m_info.twod_mode) {
            m_slab_decomp = true;
        } else if (m_info.domain_strategy == DomainStrategy::slab && (m_real_domain.length(1) > 1)) {
            m_slab_decomp = true;
        }
    }
#endif

    auto const ncomp = m_info.batch_size;

    Box rdomain = m_real_domain;
#if (AMREX_SPACEDIM == 3)
    if (m_openbc_half) {
        AMREX_ALWAYS_ASSERT(!C && m_slab_decomp && !m_info.twod_mode);
        AMREX_ALWAYS_ASSERT(m_openbc_extra >= 0 &&
                            m_openbc_extra < m_real_domain.length(2)/2);
        rdomain.growHi(2, -m_real_domain.length(2)/2 + m_openbc_extra);
    }
#else
    AMREX_ALWAYS_ASSERT(!m_openbc_half);
#endif

    auto bax = amrex::decompose(rdomain, nprocs,
                                {AMREX_D_DECL(false,!m_slab_decomp,rdomain.length(2)>1)}, true);

    DistributionMapping dmx = detail::make_iota_distromap(bax.size());
    m_rx.define(bax, dmx, ncomp, 0, MFInfo().SetAlloc(false));

    {
        BoxList bl = bax.boxList();
        for (auto & b : bl) {
            b.shift(-m_real_domain.smallEnd());
            b.setBig(0, m_spectral_domain_x.bigEnd(0));
        }
        BoxArray cbax(std::move(bl));
        m_cx.define(cbax, dmx, ncomp, 0, MFInfo().SetAlloc(false));
    }

    m_do_alld_fft = (ParallelDescriptor::NProcs() == 1) &&
                    (! m_info.twod_mode) && (! m_info.oned_mode) &&
                    (! m_openbc_half);

    if (!m_do_alld_fft) // do a series of 1d or 2d ffts
    {
        //
        // make data containers
        //

#if (AMREX_SPACEDIM >= 2)
        DistributionMapping cdmy;
        if ((m_real_domain.length(1) > 1) && !m_slab_decomp && !m_info.oned_mode)
        {
            auto cbay = amrex::decompose(m_spectral_domain_y, nprocs,
                                         {AMREX_D_DECL(false,true,true)}, true);
            if (cbay.size() == dmx.size()) {
                cdmy = dmx;
            } else {
                cdmy = detail::make_iota_distromap(cbay.size());
            }
            m_cy.define(cbay, cdmy, ncomp, 0, MFInfo().SetAlloc(false));
        }
#endif

#if (AMREX_SPACEDIM == 3)
        if (!m_info.oned_mode && !m_info.twod_mode &&
            m_real_domain.length(1) > 1 &&
            m_real_domain.length(2) > 1)
        {
            auto cbaz = amrex::decompose(m_spectral_domain_z, nprocs,
                                         {false,true,true}, true);
            DistributionMapping cdmz;
            if (cbaz.size() == dmx.size()) {
                cdmz = dmx;
            } else if (cbaz.size() == cdmy.size()) {
                cdmz = cdmy;
            } else {
                cdmz = detail::make_iota_distromap(cbaz.size());
            }
            m_cz.define(cbaz, cdmz, ncomp, 0, MFInfo().SetAlloc(false));
        }
#endif

        if constexpr (C) {
            if (m_slab_decomp) {
                m_data_1 = detail::make_mfs_share(m_rx, m_cx);
                m_data_2 = detail::make_mfs_share(m_cz, m_cz);
            } else {
                m_data_1 = detail::make_mfs_share(m_rx, m_cz);
                m_data_2 = detail::make_mfs_share(m_cy, m_cy);
                // make m_cx an alias to m_rx
                if (myproc < m_cx.size()) {
                    Box const& box = m_cx.fabbox(myproc);
                    using FAB = typename cMF::FABType::value_type;
                    m_cx.setFab(myproc, FAB(box, ncomp, m_rx[myproc].dataPtr()));
                }
            }
        } else {
            if (m_slab_decomp) {
                m_data_1 = detail::make_mfs_share(m_rx, m_cz);
                m_data_2 = detail::make_mfs_share(m_cx, m_cx);
            } else {
                m_data_1 = detail::make_mfs_share(m_rx, m_cy);
                m_data_2 = detail::make_mfs_share(m_cx, m_cz);
            }
        }

        //
        // make copiers
        //

        m_nprocs_active = detail::count_active_procs({&m_rx, &m_cx, &m_cy, &m_cz});

#if (AMREX_SPACEDIM >= 2)
        if (! m_cy.empty()) {
            // comm meta-data between x and y phases
            m_cmd_x2y = detail::make_transpose
                (m_nprocs_active, m_cy, m_spectral_domain_y, m_cx, IntVect(0), m_dtos_x2y);
            m_cmd_y2x = detail::make_transpose
                (m_nprocs_active, m_cx, m_spectral_domain_x, m_cy, IntVect(0), m_dtos_y2x);
        }
#endif
#if (AMREX_SPACEDIM == 3)
        if (! m_cz.empty() ) {
            if (m_slab_decomp) {
                // comm meta-data between xy and z phases
                Box zbox = m_spectral_domain_z;
                Box xbox = m_spectral_domain_x;
                if (m_openbc_half) {
                    // z is the unit-stride direction of zbox.
                    zbox.growHi(0, -m_spectral_domain_z.length(0)/2 + m_openbc_extra);
                    xbox.growHi(2, -m_spectral_domain_x.length(2)/2 + m_openbc_extra);
                }
                m_cmd_x2z = detail::make_transpose
                    (m_nprocs_active, m_cz, zbox, m_cx, IntVect(0), m_dtos_x2z);
                m_cmd_z2x = detail::make_transpose
                    (m_nprocs_active, m_cx, xbox, m_cz, IntVect(0), m_dtos_z2x);
            } else {
                // comm meta-data between y and z phases
                m_cmd_y2z = detail::make_transpose
                    (m_nprocs_active, m_cz, m_spectral_domain_z, m_cy, IntVect(0), m_dtos_y2z);
                m_cmd_z2y = detail::make_transpose
                    (m_nprocs_active, m_cy, m_spectral_domain_y, m_cz, IntVect(0), m_dtos_z2y);
            }
        }
#endif

        m_info.comm_strategy = detail::resolve_comm_strategy
            (m_info.comm_strategy, std::max({detail::max_fab_bytes(m_cx),
                                             detail::max_fab_bytes(m_cy),
                                             detail::max_fab_bytes(m_cz)}),
             detail::max_block_bytes({&m_cmd_x2y, &m_cmd_y2x, &m_cmd_y2z,
                                      &m_cmd_z2y, &m_cmd_x2z, &m_cmd_z2x}),
             detail::transposes_dense({&m_cmd_x2y, &m_cmd_y2x, &m_cmd_y2z,
                                       &m_cmd_z2y, &m_cmd_x2z, &m_cmd_z2x}));
        if (m_info.comm_strategy != CommStrategy::pointtopoint) {
            m_comm_active = detail::make_active_comm(m_nprocs_active, m_owns_comm_active);
        }

        //
        // make plans
        //

        if (myproc < m_rx.size())
        {
            if constexpr (C) {
                int ndims = m_slab_decomp ? 2 : 1;
                std::tie(m_fft_fwd_x, m_fft_bwd_x) = make_c2c_plans(m_cx, ndims);
            } else {
                Box const& box = m_rx.box(myproc);
                auto* pr = m_rx[myproc].dataPtr();
                auto* pc = (typename Plan<T>::VendorComplex *)m_cx[myproc].dataPtr();
#ifdef AMREX_USE_SYCL
                m_fft_fwd_x.template init_r2c<Direction::forward>(box, pr, pc, m_slab_decomp, ncomp);
                m_fft_bwd_x = m_fft_fwd_x;
#else
                if constexpr (D == Direction::both || D == Direction::forward) {
                    m_fft_fwd_x.template init_r2c<Direction::forward>(box, pr, pc, m_slab_decomp, ncomp);
                }
                if constexpr (D == Direction::both || D == Direction::backward) {
                    m_fft_bwd_x.template init_r2c<Direction::backward>(box, pr, pc, m_slab_decomp, ncomp);
                }
#endif
            }
        }

#if (AMREX_SPACEDIM >= 2)
        if (! m_cy.empty()) {
            std::tie(m_fft_fwd_y, m_fft_bwd_y) = make_c2c_plans(m_cy,1);
        }
#endif
#if (AMREX_SPACEDIM == 3)
        if (! m_cz.empty()) {
            std::tie(m_fft_fwd_z, m_fft_bwd_z) = make_c2c_plans(m_cz,1);
        }
#endif
    }
    else // do fft in all dimensions at the same time
    {
        if constexpr (C) {
            m_data_1 = detail::make_mfs_share(m_rx, m_cx);
            std::tie(m_fft_fwd_x, m_fft_bwd_x) = make_c2c_plans(m_cx,AMREX_SPACEDIM);
        } else {
            m_data_1 = detail::make_mfs_share(m_rx, m_rx);
            m_data_2 = detail::make_mfs_share(m_cx, m_cx);

            auto const& len = m_real_domain.length();
            auto* pr = (void*)m_rx[0].dataPtr();
            auto* pc = (void*)m_cx[0].dataPtr();
#ifdef AMREX_USE_SYCL
            m_fft_fwd_x.template init_r2c<Direction::forward>(len, pr, pc, false, ncomp);
            m_fft_bwd_x = m_fft_fwd_x;
#else
            if constexpr (D == Direction::both || D == Direction::forward) {
                m_fft_fwd_x.template init_r2c<Direction::forward>(len, pr, pc, false, ncomp);
            }
            if constexpr (D == Direction::both || D == Direction::backward) {
                m_fft_bwd_x.template init_r2c<Direction::backward>(len, pr, pc, false, ncomp);
            }
#endif
        }
    }
}

template <typename T, Direction D, bool C>
R2C<T,D,C>::R2C (std::array<int,AMREX_SPACEDIM> const& domain_size, Info const& info)
    : R2C<T,D,C>(Box(IntVect(0),IntVect(domain_size)-1), info)
{}

template <typename T, Direction D, bool C>
R2C<T,D,C>::~R2C ()
{
    if (m_fft_bwd_x.plan != m_fft_fwd_x.plan) {
        m_fft_bwd_x.destroy();
    }
    if (m_fft_bwd_y.plan != m_fft_fwd_y.plan) {
        m_fft_bwd_y.destroy();
    }
    if (m_fft_bwd_z.plan != m_fft_fwd_z.plan) {
        m_fft_bwd_z.destroy();
    }
    m_fft_fwd_x.destroy();
    m_fft_fwd_y.destroy();
    m_fft_fwd_z.destroy();
    detail::free_active_comm(m_comm_active, m_owns_comm_active);
}

template <typename T, Direction D, bool C>
std::pair<BoxArray,DistributionMapping>
R2C<T,D,C>::make_layout_from_local_domain (std::array<int,AMREX_SPACEDIM> const& local_start,
                                           std::array<int,AMREX_SPACEDIM> const& local_size)
{
    IntVect lo(local_start);
    IntVect len(local_size);
    Box bx(lo, lo+len-1);
#ifdef AMREX_USE_MPI
    Vector<Box> allboxes(ParallelContext::NProcsSub());
    MPI_Allgather(&bx, 1, ParallelDescriptor::Mpi_typemap<Box>::type(),
                  allboxes.data(), 1, ParallelDescriptor::Mpi_typemap<Box>::type(),
                  ParallelContext::CommunicatorSub());
    Vector<int> pmap;
    pmap.reserve(allboxes.size());
    for (int i = 0; i < allboxes.size(); ++i) {
        if (allboxes[i].ok()) {
            pmap.push_back(ParallelContext::local_to_global_rank(i));
        }
    }
    std::erase_if(allboxes, [=] (Box const& b) { return b.isEmpty(); });
    BoxList bl(std::move(allboxes));
    return std::make_pair(BoxArray(std::move(bl)), DistributionMapping(std::move(pmap)));
#else
    return std::make_pair(BoxArray(bx), DistributionMapping(Vector<int>({0})));
#endif
}

template <typename T, Direction D, bool C>
void R2C<T,D,C>::setLocalDomain (std::array<int,AMREX_SPACEDIM> const& local_start,
                                 std::array<int,AMREX_SPACEDIM> const& local_size)
{
    auto const& [ba, dm] = make_layout_from_local_domain(local_start, local_size);
    m_raw_mf = MF(ba, dm, m_info.batch_size, 0, MFInfo().SetAlloc(false));
}

template <typename T, Direction D, bool C>
std::pair<std::array<int,AMREX_SPACEDIM>,std::array<int,AMREX_SPACEDIM>>
R2C<T,D,C>::getLocalDomain () const
{
    auto const ncomp = m_info.batch_size;

#if (AMREX_SPACEDIM > 1)
    if (m_r2c_sub) {
        m_raw_mf = MF(m_sub_helper.inverse_boxarray(m_r2c_sub->m_rx.boxArray()),
                      m_r2c_sub->m_rx.DistributionMap(), ncomp, 0,
                      MFInfo{}.SetAlloc(false));
    } else
#endif
    {
        m_raw_mf = MF(m_rx.boxArray(), m_rx.DistributionMap(), ncomp, 0,
                      MFInfo{}.SetAlloc(false));
    }

    auto const myproc = ParallelContext::MyProcSub();
    if (myproc < m_raw_mf.size()) {
        Box const& box = m_raw_mf.box(myproc);
        return std::make_pair(box.smallEnd().toArray(),
                              box.length().toArray());
    } else {
        return std::make_pair(std::array<int,AMREX_SPACEDIM>{AMREX_D_DECL(0,0,0)},
                              std::array<int,AMREX_SPACEDIM>{AMREX_D_DECL(0,0,0)});
    }
}

template <typename T, Direction D, bool C>
void R2C<T,D,C>::setLocalSpectralDomain (std::array<int,AMREX_SPACEDIM> const& local_start,
                                         std::array<int,AMREX_SPACEDIM> const& local_size)
{
    auto const& [ba, dm] = make_layout_from_local_domain(local_start, local_size);
    m_raw_cmf = cMF(ba, dm, m_info.batch_size, 0, MFInfo().SetAlloc(false));
}

template <typename T, Direction D, bool C>
std::pair<std::array<int,AMREX_SPACEDIM>,std::array<int,AMREX_SPACEDIM>>
R2C<T,D,C>::getLocalSpectralDomain () const
{
    auto const ncomp = m_info.batch_size;
    auto const& [ba, dm] = getSpectralDataLayout();

    m_raw_cmf = cMF(ba, dm, ncomp, 0, MFInfo{}.SetAlloc(false));

    auto const myproc = ParallelContext::MyProcSub();
    if (myproc < m_raw_cmf.size()) {
        Box const& box = m_raw_cmf.box(myproc);
        return std::make_pair(box.smallEnd().toArray(), box.length().toArray());
    } else {
        return std::make_pair(std::array<int,AMREX_SPACEDIM>{AMREX_D_DECL(0,0,0)},
                              std::array<int,AMREX_SPACEDIM>{AMREX_D_DECL(0,0,0)});
    }
}

template <typename T, Direction D, bool C>
typename R2C<T,D,C>::MF&
R2C<T,D,C>::make_m_rx_alias (IndexType const& ix_type, IntVect const& shift)
{
    auto const key = std::make_pair(ix_type.ixType(), shift);
    auto it = m_rx_aliases.find(key);
    if (it != m_rx_aliases.end()) {
        return it->second;
    }

    BoxList bl(ix_type);
    for (auto b : m_rx.boxArray().boxList()) {
        b.setType(ix_type);
        b.shift(-shift);
        bl.push_back(b);
    }

    MF alias(BoxArray(std::move(bl)), m_rx.DistributionMap(), m_rx.nComp(),
             m_rx.nGrowVect(), MFInfo{}.SetAlloc(false));

    using FAB = typename MF::fab_type;
    for (MFIter mfi(alias, MFItInfo().DisableDeviceSync()); mfi.isValid(); ++mfi) {
        alias.setFab(mfi, FAB(mfi.fabbox(), m_rx.nComp(), m_rx[mfi.index()].dataPtr()));
    }

    auto [alias_it, inserted] = m_rx_aliases.emplace(key, std::move(alias));
    amrex::ignore_unused(inserted);
    return alias_it->second;
}

template <typename T, Direction D, bool C>
Periodicity
R2C<T,D,C>::make_m_rx_alias_periodicity (IndexType const& ix_type,
                                         Periodicity const& period) const
{
    IntVect per = period.intVect();
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
        if (ix_type.nodeCentered(idim) && per[idim] == 0) {
            per[idim] = m_real_domain.length(idim);
        }
    }
    return Periodicity(per);
}

template <typename T, Direction D, bool C>
template <Direction DIR>
requires ((DIR == Direction::forward) || (DIR == Direction::both))
void R2C<T,D,C>::forward (MF const& inmf, int incomp)
{
    BL_PROFILE("FFT::R2C::forward(in)");
    [[maybe_unused]] Gpu::SingleStreamRegion single_stream{};
    [[maybe_unused]] Gpu::SyncAtExitOnly no_sync{};

    auto const ncomp = m_info.batch_size;

    if (m_r2c_sub) {
        if (m_sub_helper.ghost_safe(inmf.nGrowVect())) {
            m_r2c_sub->forward(m_sub_helper.make_alias_mf(inmf), incomp);
        } else {
            MF tmp(inmf.boxArray(), inmf.DistributionMap(), ncomp, 0,
                   MFInfo().SetArena(The_Async_Arena()));
            tmp.LocalCopy(inmf, incomp, 0, ncomp, IntVect(0));
            m_r2c_sub->forward(m_sub_helper.make_alias_mf(tmp),0);
        }
        return;
    }

    if (&m_rx != &inmf) {
        if (m_rx.boxArray().ixType() == inmf.boxArray().ixType()) {
            m_rx.ParallelCopy(inmf, incomp, 0, ncomp);
        } else {
            MF& rx_alias = make_m_rx_alias(inmf.boxArray().ixType());
            rx_alias.ParallelCopy(inmf, incomp, 0, ncomp);
        }
    }

    if (m_do_alld_fft) {
        if constexpr (C) {
            m_fft_fwd_x.template compute_c2c<Direction::forward>();
        } else {
            m_fft_fwd_x.template compute_r2c<Direction::forward>();
        }
        return;
    }

    if constexpr (C) {
        m_fft_fwd_x.template compute_c2c<Direction::forward>();
    } else {
        m_fft_fwd_x.template compute_r2c<Direction::forward>();
    }

    if (                          m_cmd_x2y) {
        detail::transpose(m_cy, m_cx, *m_cmd_x2y, ncomp, m_dtos_x2y, m_info.comm_strategy, m_comm_active);
    }
    m_fft_fwd_y.template compute_c2c<Direction::forward>();

    if (                          m_cmd_y2z) {
        detail::transpose(m_cz, m_cy, *m_cmd_y2z, ncomp, m_dtos_y2z, m_info.comm_strategy, m_comm_active);
    }
#if (AMREX_SPACEDIM == 3)
    else if (                     m_cmd_x2z) {
        detail::transpose(m_cz, m_cx, *m_cmd_x2z, ncomp, m_dtos_x2z, m_info.comm_strategy, m_comm_active);
        if (m_openbc_half) {
            // Only the lower half and the extra planes are received. Note
            // that z-direction's index is 0 because z is the unit-stride
            // direction here.
            int const nz = m_spectral_domain_z.length(0);
            int const nh = nz/2;
            int const nkeep = nh + m_openbc_extra;
            if (m_openbc_mirror) {
                // The planes above are the mirror image of those below the
                // middle plane. Without extra planes, the middle plane is zero.
                auto* fab = detail::get_fab(m_cz);
                if (fab) {
                    Box upper_half = fab->box();
                    upper_half.setSmall(0, nkeep);
                    auto const& a = fab->array();
                    amrex::ParallelForOMP(upper_half, ncomp,
                    [=] AMREX_GPU_DEVICE (int i, int j, int k, int n)
                    {
                        if (i == nh) {
                            a(i,j,k,n) = T(0);
                        } else {
                            a(i,j,k,n) = a(nz-i,j,k,n);
                        }
                    });
                }
            } else {
                Box upper_half = m_spectral_domain_z;
                upper_half.growLo(0, -nkeep);
                m_cz.setVal(0, upper_half, 0, ncomp);
            }
        }
    }
#endif
    m_fft_fwd_z.template compute_c2c<Direction::forward>();
}

template <typename T, Direction D, bool C>
template <typename FA, typename RT>
std::pair<std::unique_ptr<char,DataDeleter>,std::size_t>
R2C<T,D,C>::install_raw_ptr (FA& fa, RT const* p)
{
    AMREX_ALWAYS_ASSERT(!fa.empty());

    using FAB = typename FA::FABType::value_type;
    using T_FAB = typename FAB::value_type;
    static_assert(sizeof(T_FAB) == sizeof(RT));

    auto const ncomp = m_info.batch_size;
    auto const& ia = fa.IndexArray();

    T_FAB* pp = nullptr;
    std::size_t sz = 0;

    if ( ! ia.empty() ) {
        int K = ia[0];
        Box const& box = fa.fabbox(K);
        if ((alignof(T_FAB) == alignof(RT)) || amrex::is_aligned(p,alignof(T_FAB))) {
            pp = (T_FAB*)p;
        } else {
            sz = sizeof(T_FAB) * box.numPts() * ncomp;
            pp = (T_FAB*) The_Async_Arena()->alloc(sz);
        }
        fa.setFab(K, FAB(box,ncomp,pp));
    }

    if (sz == 0) {
        return std::make_pair(std::unique_ptr<char,DataDeleter>{},std::size_t(0));
    } else {
        return std::make_pair(std::unique_ptr<char,DataDeleter>
                              {(char*)pp,DataDeleter{The_Async_Arena()}}, sz);
    }
}


template <typename T, Direction D, bool C>
template <typename RT, typename CT, Direction DIR, bool CP>
requires ((DIR == Direction::forward) || (DIR == Direction::both))
      && (((sizeof(RT)*2 == sizeof(CT)) && (!CP))
          || ((sizeof(RT) == sizeof(CT)) && CP))
void R2C<T,D,C>::forward (RT const* in, CT* out)
{
    [[maybe_unused]] Gpu::SingleStreamRegion single_stream{};
    [[maybe_unused]] Gpu::SyncAtExitOnly no_sync{};

    auto [rdata, rsz] = install_raw_ptr(m_raw_mf, in);
    auto [cdata, csz] = install_raw_ptr(m_raw_cmf, out);

    if (rsz > 0) {
        Gpu::dtod_memcpy_async(rdata.get(),in,rsz);
        Gpu::streamSynchronize();
    }

    forward(m_raw_mf, m_raw_cmf);

    if (csz) {
        Gpu::dtod_memcpy_async(out,cdata.get(),csz);
        Gpu::streamSynchronize();
    }
}

template <typename T, Direction D, bool C>
template <Direction DIR>
requires (DIR == Direction::both)
void R2C<T,D,C>::backward (MF& outmf, int outcomp)
{
    backward_doit(outmf, IntVect(0), Periodicity::NonPeriodic(), outcomp);
}

template <typename T, Direction D, bool C>
void R2C<T,D,C>::copy_from_m_rx (MF& outmf, IntVect const& ngout, Periodicity const& period,
                                 int outcomp, IntVect const& rx_shift)
{
    auto const ncomp = m_info.batch_size;
    auto const dst_nghost = amrex::elemwiseMin(ngout,outmf.nGrowVect());
    bool const same_type = (m_rx.boxArray().ixType() == outmf.boxArray().ixType());
    if (same_type && rx_shift == IntVect(0)) {
        outmf.ParallelCopy(m_rx, 0, outcomp, ncomp, IntVect(0),
                           dst_nghost, period);
    } else {
        MF& rx_alias = make_m_rx_alias(outmf.boxArray().ixType(), rx_shift);
        auto const copy_period = same_type ? period
            : make_m_rx_alias_periodicity(outmf.boxArray().ixType(), period);
        outmf.ParallelCopy(rx_alias, 0, outcomp, ncomp, IntVect(0),
                           dst_nghost, copy_period);
    }
}

template <typename T, Direction D, bool C>
void R2C<T,D,C>::backward_doit (MF& outmf, IntVect const& ngout,
                              Periodicity const& period, int outcomp,
                              IntVect const& rx_shift)
{
    BL_PROFILE("FFT::R2C::backward(out)");
    [[maybe_unused]] Gpu::SingleStreamRegion single_stream{};
    [[maybe_unused]] Gpu::SyncAtExitOnly no_sync{};

    auto const ncomp = m_info.batch_size;

    if (m_r2c_sub) {
        AMREX_ALWAYS_ASSERT(rx_shift == IntVect(0));
        if (m_sub_helper.ghost_safe(outmf.nGrowVect())) {
            MF submf = m_sub_helper.make_alias_mf(outmf);
            IntVect const& subngout = m_sub_helper.make_iv(ngout);
            Periodicity const& subperiod = m_sub_helper.make_periodicity(period);
            m_r2c_sub->backward_doit(submf, subngout, subperiod, outcomp);
        } else {
            MF tmp(outmf.boxArray(), outmf.DistributionMap(), ncomp,
                   m_sub_helper.make_safe_ghost(outmf.nGrowVect()),
                   MFInfo().SetArena(The_Async_Arena()));
            this->backward_doit(tmp, ngout, period, 0);
            outmf.LocalCopy(tmp, 0, outcomp, ncomp, tmp.nGrowVect());
        }
        return;
    }

    if (m_do_alld_fft) {
        if constexpr (C) {
            m_fft_bwd_x.template compute_c2c<Direction::backward>();
        } else {
            m_fft_bwd_x.template compute_r2c<Direction::backward>();
        }
        copy_from_m_rx(outmf, ngout, period, outcomp, rx_shift);
        return;
    }

    m_fft_bwd_z.template compute_c2c<Direction::backward>();
    if (                          m_cmd_z2y) {
        detail::transpose(m_cy, m_cz, *m_cmd_z2y, ncomp, m_dtos_z2y, m_info.comm_strategy, m_comm_active);
    }
#if (AMREX_SPACEDIM == 3)
    else if (                     m_cmd_z2x) {
        detail::transpose(m_cx, m_cz, *m_cmd_z2x, ncomp, m_dtos_z2x, m_info.comm_strategy, m_comm_active);
    }
#endif

    m_fft_bwd_y.template compute_c2c<Direction::backward>();
    if (                          m_cmd_y2x) {
        detail::transpose(m_cx, m_cy, *m_cmd_y2x, ncomp, m_dtos_y2x, m_info.comm_strategy, m_comm_active);
    }

    if constexpr (C) {
        m_fft_bwd_x.template compute_c2c<Direction::backward>();
    } else {
        m_fft_bwd_x.template compute_r2c<Direction::backward>();
    }
    copy_from_m_rx(outmf, ngout, period, outcomp, rx_shift);
}

template <typename T, Direction D, bool C>
template <typename CT, typename RT, Direction DIR, bool CP>
requires ((DIR == Direction::backward) || (DIR == Direction::both))
      && (((sizeof(RT)*2 == sizeof(CT)) && (!CP))
          || ((sizeof(RT) == sizeof(CT)) && CP))
void R2C<T,D,C>::backward (CT const* in, RT* out)
{
    [[maybe_unused]] Gpu::SingleStreamRegion single_stream{};
    [[maybe_unused]] Gpu::SyncAtExitOnly no_sync{};

    auto [rdata, rsz] = install_raw_ptr(m_raw_mf, out);
    auto [cdata, csz] = install_raw_ptr(m_raw_cmf, in);

    if (csz) {
        Gpu::dtod_memcpy_async(cdata.get(),in,csz);
        Gpu::streamSynchronize();
    }

    backward(m_raw_cmf, m_raw_mf);

    if (rsz > 0) {
        Gpu::dtod_memcpy_async(out,rdata.get(),rsz);
        Gpu::streamSynchronize();
    }
}

template <typename T, Direction D, bool C>
std::pair<Plan<T>, Plan<T>>
R2C<T,D,C>::make_c2c_plans (cMF& inout, int ndims) const
{
    Plan<T> fwd;
    Plan<T> bwd;

    auto* fab = detail::get_fab(inout);
    if (!fab) { return {fwd, bwd};}

    Box const& box = fab->box();
    auto* pio = (typename Plan<T>::VendorComplex *)fab->dataPtr();

    auto const ncomp = m_info.batch_size;

#ifdef AMREX_USE_SYCL
    fwd.template init_c2c<Direction::forward>(box, pio, ncomp, ndims);
    bwd = fwd;
#else
    if constexpr (D == Direction::both || D == Direction::forward) {
        fwd.template init_c2c<Direction::forward>(box, pio, ncomp, ndims);
    }
    if constexpr (D == Direction::both || D == Direction::backward) {
        bwd.template init_c2c<Direction::backward>(box, pio, ncomp, ndims);
    }
#endif

    return {fwd, bwd};
}

namespace fft_detail {
    // The trailing int/long parameter orders these two overloads. A call
    // passing a literal 0 prefers the GpuComplex<T>& version, which is
    // called once per component of the batch, and falls back to the CellData
    // version only when the former is not viable. Without it, a functor
    // taking a generic parameter by value or by const reference would make
    // the two overloads ambiguous.
    template <typename F, typename T>
    AMREX_GPU_DEVICE AMREX_FORCE_INLINE
    auto call_post_forward (F const& f, int i, int j, int k, Array4<T> const& a,
                            int ii, int jj, int kk, int)
        noexcept -> decltype(void(f(0,0,0,a(0,0,0))))
    {
        for (int n = 0; n < a.nComp(); ++n) {
            f(i,j,k,a(ii,jj,kk,n));
        }
    }

    template <typename F, typename T>
    AMREX_GPU_DEVICE AMREX_FORCE_INLINE
    auto call_post_forward (F const& f, int i, int j, int k, Array4<T> const& a,
                            int ii, int jj, int kk, long)
        noexcept -> decltype(void(f(0,0,0,a.cellData(0,0,0))))
    {
        f(i,j,k,a.cellData(ii,jj,kk));
    }
}

template <typename T, Direction D, bool C>
template <typename F>
void R2C<T,D,C>::post_forward_doit_0 (F const& post_forward)
{
    if (m_info.twod_mode) {
        amrex::Abort("xxxxx todo: post_forward");
#if (AMREX_SPACEDIM > 1)
    } else if (m_r2c_sub) {
        // We need to pass the originally ordered indices to post_forward.
#if (AMREX_SPACEDIM == 2)
        // The original domain is (1,ny). The sub domain is (ny,1).
        m_r2c_sub->post_forward_doit_1
            ([=] AMREX_GPU_DEVICE (int i, int, int, auto&& sp)
                  -> decltype(void(post_forward(0,0,0,static_cast<decltype(sp)>(sp))))
             {
                 post_forward(0, i, 0, static_cast<decltype(sp)>(sp));
             });
#else
        if (m_real_domain.length(0) == 1 && m_real_domain.length(1) == 1) {
            // Original domain: (1, 1, nz). Sub domain: (nz, 1, 1)
            m_r2c_sub->post_forward_doit_1
                ([=] AMREX_GPU_DEVICE (int i, int, int, auto&& sp)
                      -> decltype(void(post_forward(0,0,0,static_cast<decltype(sp)>(sp))))
                 {
                     post_forward(0, 0, i, static_cast<decltype(sp)>(sp));
                 });
        } else if (m_real_domain.length(0) == 1 && m_real_domain.length(2) == 1) {
            // Original domain: (1, ny, 1). Sub domain: (ny, 1, 1)
            m_r2c_sub->post_forward_doit_1
                ([=] AMREX_GPU_DEVICE (int i, int, int, auto&& sp)
                          -> decltype(void(post_forward(0,0,0,static_cast<decltype(sp)>(sp))))
                     {
                         post_forward(0, i, 0, static_cast<decltype(sp)>(sp));
                     });
        } else if (m_real_domain.length(0) == 1) {
            // Original domain: (1, ny, nz). Sub domain: (ny, nz, 1)
            m_r2c_sub->post_forward_doit_1
                ([=] AMREX_GPU_DEVICE (int i, int j, int, auto&& sp)
                          -> decltype(void(post_forward(0,0,0,static_cast<decltype(sp)>(sp))))
                     {
                         post_forward(0, i, j, static_cast<decltype(sp)>(sp));
                     });
        } else if (m_real_domain.length(1) == 1) {
            // Original domain: (nx, 1, nz). Sub domain: (nx, nz, 1)
            m_r2c_sub->post_forward_doit_1
                ([=] AMREX_GPU_DEVICE (int i, int j, int, auto&& sp)
                          -> decltype(void(post_forward(0,0,0,static_cast<decltype(sp)>(sp))))
                     {
                         post_forward(i, 0, j, static_cast<decltype(sp)>(sp));
                     });
        } else {
            amrex::Abort("R2c::post_forward_doit_0: how did this happen?");
        }
#endif
#endif
    } else {
        this->post_forward_doit_1(post_forward);
    }
}

template <typename T, Direction D, bool C>
template <typename F>
void R2C<T,D,C>::post_forward_doit_1 (F const& post_forward)
{
    if (m_info.twod_mode) {
        amrex::Abort("xxxxx todo: post_forward");
    } else if (m_r2c_sub) {
        amrex::Abort("R2C::post_forward_doit_1: How did this happen?");
    } else {
        if (                           ! m_cz.empty()) {
            auto* spectral_fab = detail::get_fab(m_cz);
            if (spectral_fab) {
                auto const& a = spectral_fab->array(); // m_cz's ordering is z,x,y
                ParallelForOMP(spectral_fab->box(),
                [=] AMREX_GPU_DEVICE (int iz, int jx, int ky)
                {
                    fft_detail::call_post_forward(post_forward,
                                                  jx,ky,iz,a,iz,jx,ky,0);
                });
            }
        } else if (                    ! m_cy.empty()) {
            auto* spectral_fab = detail::get_fab(m_cy);
            if (spectral_fab) {
                auto const& a = spectral_fab->array(); // m_cy's ordering is y,x,z
                ParallelForOMP(spectral_fab->box(),
                [=] AMREX_GPU_DEVICE (int iy, int jx, int k)
                {
                    fft_detail::call_post_forward(post_forward,
                                                  jx,iy,k,a,iy,jx,k,0);
                });
            }
        } else {
            auto* spectral_fab = detail::get_fab(m_cx);
            if (spectral_fab) {
                auto const& a = spectral_fab->array();
                ParallelForOMP(spectral_fab->box(),
                [=] AMREX_GPU_DEVICE (int i, int j, int k)
                {
                    fft_detail::call_post_forward(post_forward,
                                                  i,j,k,a,i,j,k,0);
                });
            }
        }
    }
}

template <typename T, Direction D, bool C>
T R2C<T,D,C>::scalingFactor () const
{
#if (AMREX_SPACEDIM > 1)
    // The sub-object knows which axes are actually transformed.
    if (m_r2c_sub) { return m_r2c_sub->scalingFactor(); }
#endif

#if (AMREX_SPACEDIM == 3)
    // oned_mode wins over twod_mode, like it does when the plans are made.
    if (m_info.oned_mode) {
        return T(1)/T(Long(m_real_domain.length(0)));
    } else if (m_info.twod_mode) {
        return T(1)/T(Long(m_real_domain.length(0)) *
                      Long(m_real_domain.length(1)));
    } else
#elif (AMREX_SPACEDIM == 2)
    if (m_info.oned_mode) {
        return T(1)/T(Long(m_real_domain.length(0)));
    } else
#endif
    {
        return T(1)/T(m_real_domain.numPts());
    }
}

template <typename T, Direction D, bool C>
template <Direction DIR>
requires ((DIR == Direction::forward) || (DIR == Direction::both))
std::pair<typename R2C<T,D,C>::cMF *, IntVect>
R2C<T,D,C>::getSpectralData () const
{
#if (AMREX_SPACEDIM > 1)
    if (m_r2c_sub) {
        auto [cmf, order] = m_r2c_sub->getSpectralData();
        return std::make_pair(cmf, m_sub_helper.inverse_order(order));
   } else
#endif
    if (!m_cz.empty()) {
        return std::make_pair(const_cast<cMF*>(&m_cz), IntVect{AMREX_D_DECL(2,0,1)});
    } else if (!m_cy.empty()) {
        return std::make_pair(const_cast<cMF*>(&m_cy), IntVect{AMREX_D_DECL(1,0,2)});
    } else {
        return std::make_pair(const_cast<cMF*>(&m_cx), IntVect{AMREX_D_DECL(0,1,2)});
    }
}

template <typename T, Direction D, bool C>
template <Direction DIR>
requires ((DIR == Direction::forward) || (DIR == Direction::both))
void R2C<T,D,C>::forward (MF const& inmf, cMF& outmf, int incomp, int outcomp)
{
    BL_PROFILE("FFT::R2C::forward(inout)");
    [[maybe_unused]] Gpu::SingleStreamRegion single_stream{};
    [[maybe_unused]] Gpu::SyncAtExitOnly no_sync{};

    auto const ncomp = m_info.batch_size;

    if (m_r2c_sub)
    {
        bool inmf_safe = m_sub_helper.ghost_safe(inmf.nGrowVect());
        MF inmf_sub, inmf_tmp;
        int incomp_sub;
        if (inmf_safe) {
            inmf_sub = m_sub_helper.make_alias_mf(inmf);
            incomp_sub = incomp;
        } else {
            inmf_tmp.define(inmf.boxArray(), inmf.DistributionMap(), ncomp, 0,
                            MFInfo().SetArena(The_Async_Arena()));
            inmf_tmp.LocalCopy(inmf, incomp, 0, ncomp, IntVect(0));
            inmf_sub = m_sub_helper.make_alias_mf(inmf_tmp);
            incomp_sub = 0;
        }

        bool outmf_safe = m_sub_helper.ghost_safe(outmf.nGrowVect());
        cMF outmf_sub, outmf_tmp;
        int outcomp_sub;
        if (outmf_safe) {
            outmf_sub = m_sub_helper.make_alias_mf(outmf);
            outcomp_sub = outcomp;
        } else {
            outmf_tmp.define(outmf.boxArray(), outmf.DistributionMap(), ncomp, 0,
                             MFInfo().SetArena(The_Async_Arena()));
            outmf_sub = m_sub_helper.make_alias_mf(outmf_tmp);
            outcomp_sub = 0;
        }

        m_r2c_sub->forward(inmf_sub, outmf_sub, incomp_sub, outcomp_sub);

        if (!outmf_safe) {
            outmf.LocalCopy(outmf_tmp, 0, outcomp, ncomp, IntVect(0));
        }
    }
    else
    {
        forward(inmf, incomp);
        if (!m_cz.empty()) { // m_cz's order (z,x,y) -> (x,y,z)
            RotateBwd dtos{};
            MultiBlockCommMetaData cmd
                (outmf, m_spectral_domain_x, m_cz, IntVect(0), dtos);
            ParallelCopy(outmf, m_cz, cmd, 0, outcomp, ncomp, dtos);
        } else if (!m_cy.empty()) { // m_cy's order (y,x,z) -> (x,y,z)
            MultiBlockCommMetaData cmd
                (outmf, m_spectral_domain_x, m_cy, IntVect(0), m_dtos_y2x);
            ParallelCopy(outmf, m_cy, cmd, 0, outcomp, ncomp, m_dtos_y2x);
        } else {
            outmf.ParallelCopy(m_cx, 0, outcomp, ncomp);
        }
    }
}

template <typename T, Direction D, bool C>
template <Direction DIR>
requires ((DIR == Direction::backward) || (DIR == Direction::both))
void R2C<T,D,C>::backward (cMF const& inmf, MF& outmf, int incomp, int outcomp)
{
    backward_doit(inmf, outmf, IntVect(0), Periodicity::NonPeriodic(), incomp, outcomp);
}

template <typename T, Direction D, bool C>
void R2C<T,D,C>::backward_doit (cMF const& inmf, MF& outmf, IntVect const& ngout,
                              Periodicity const& period, int incomp, int outcomp)
{
    BL_PROFILE("FFT::R2C::backward(inout)");
    [[maybe_unused]] Gpu::SingleStreamRegion single_stream{};
    [[maybe_unused]] Gpu::SyncAtExitOnly no_sync{};

    auto const ncomp = m_info.batch_size;

    if (m_r2c_sub)
    {
        bool inmf_safe = m_sub_helper.ghost_safe(inmf.nGrowVect());
        cMF inmf_sub, inmf_tmp;
        int incomp_sub;
        if (inmf_safe) {
            inmf_sub = m_sub_helper.make_alias_mf(inmf);
            incomp_sub = incomp;
        } else {
            inmf_tmp.define(inmf.boxArray(), inmf.DistributionMap(), ncomp, 0,
                            MFInfo().SetArena(The_Async_Arena()));
            inmf_tmp.LocalCopy(inmf, incomp, 0, ncomp, IntVect(0));
            inmf_sub = m_sub_helper.make_alias_mf(inmf_tmp);
            incomp_sub = 0;
        }

        bool outmf_safe = m_sub_helper.ghost_safe(outmf.nGrowVect());
        MF outmf_sub, outmf_tmp;
        int outcomp_sub;
        if (outmf_safe) {
            outmf_sub = m_sub_helper.make_alias_mf(outmf);
            outcomp_sub = outcomp;
        } else {
            IntVect const& ngtmp = m_sub_helper.make_safe_ghost(outmf.nGrowVect());
            outmf_tmp.define(outmf.boxArray(), outmf.DistributionMap(), ncomp, ngtmp,
                             MFInfo().SetArena(The_Async_Arena()));
            outmf_sub = m_sub_helper.make_alias_mf(outmf_tmp);
            outcomp_sub = 0;
        }

        IntVect const& subngout = m_sub_helper.make_iv(ngout);
        Periodicity const& subperiod = m_sub_helper.make_periodicity(period);
        m_r2c_sub->backward_doit(inmf_sub, outmf_sub, subngout, subperiod, incomp_sub, outcomp_sub);

        if (!outmf_safe) {
            outmf.LocalCopy(outmf_tmp, 0, outcomp, ncomp, outmf_tmp.nGrowVect());
        }
    }
    else
    {
        if (!m_cz.empty()) { // (x,y,z) -> m_cz's order (z,x,y)
            RotateFwd dtos{};
            MultiBlockCommMetaData cmd
                (m_cz, m_spectral_domain_z, inmf, IntVect(0), dtos);
            ParallelCopy(m_cz, inmf, cmd, incomp, 0, ncomp, dtos);
        } else if (!m_cy.empty()) { // (x,y,z) -> m_cy's ordering (y,x,z)
            MultiBlockCommMetaData cmd
                (m_cy, m_spectral_domain_y, inmf, IntVect(0), m_dtos_x2y);
            ParallelCopy(m_cy, inmf, cmd, incomp, 0, ncomp, m_dtos_x2y);
        } else {
            m_cx.ParallelCopy(inmf, incomp, 0, ncomp);
        }
        backward_doit(outmf, ngout, period, outcomp);
    }
}

template <typename T, Direction D, bool C>
std::pair<BoxArray,DistributionMapping>
R2C<T,D,C>::getSpectralDataLayout () const
{
#if (AMREX_SPACEDIM > 1)
    if (m_r2c_sub) {
        auto const& [ba, dm] = m_r2c_sub->getSpectralDataLayout();
        return std::make_pair(m_sub_helper.inverse_boxarray(ba), dm);
    }
#endif

#if (AMREX_SPACEDIM == 3)
    if (!m_cz.empty()) {
        BoxList bl = m_cz.boxArray().boxList();
        for (auto& b : bl) {
            auto lo = b.smallEnd();
            auto hi = b.bigEnd();
            std::swap(lo[0], lo[1]);
            std::swap(lo[1], lo[2]);
            std::swap(hi[0], hi[1]);
            std::swap(hi[1], hi[2]);
            b.setSmall(lo);
            b.setBig(hi);
        }
        return std::make_pair(BoxArray(std::move(bl)), m_cz.DistributionMap());
    } else
#endif
#if (AMREX_SPACEDIM >= 2)
    if (!m_cy.empty()) {
        BoxList bl = m_cy.boxArray().boxList();
        for (auto& b : bl) {
            auto lo = b.smallEnd();
            auto hi = b.bigEnd();
            std::swap(lo[0], lo[1]);
            std::swap(hi[0], hi[1]);
            b.setSmall(lo);
            b.setBig(hi);
        }
        return std::make_pair(BoxArray(std::move(bl)), m_cy.DistributionMap());
    } else
#endif
    {
        return std::make_pair(m_cx.boxArray(), m_cx.DistributionMap());
    }
}

//! FFT between complex data.
template <typename T = Real, FFT::Direction D = FFT::Direction::both>
using C2C = R2C<T, D, true>;

}

#endif
