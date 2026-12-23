#ifndef AMREX_GMRES_H_
#define AMREX_GMRES_H_
#include <AMReX_Config.H>

#include <AMReX_BLProfiler.H>
#include <AMReX_Print.H>
#include <AMReX_TableData.H>
#include <AMReX_Vector.H>
#include <cmath>
#include <limits>
#include <memory>
#include <type_traits>

namespace amrex {

/**
 * \file AMReX_GMRES.H
 *
 * Generic GMRES implementation for user-provided vector/operator types.
 */

/**
 * \ingroup amrex_solver_gmres
 * \brief GMRES
 *
 * This class implements the GMRES algorithm. The template parameter V is
 * for a linear algebra vector class. For example, it could be
 * amrex::MultiFab. The other template parameter M is for a linear operator
 * class with a number of required member functions. Note that conceptually
 * M contains a matrix. However, it does not mean it needs to have a member
 * variable storing the matrix, because GMRES only needs the matrix vector
 * product, not the matrix itself.
 *
 * \tparam V linear algebra vector. It must be default constructible, move
 *           constructible, and move assignable.
 * \tparam M linear operator. A list of required member functions for M is
 *           shown below. Here RT (`typename M::RT`) is either double or float.
 *           Examples of implementation for V being a single-component `MultiFab`
 *           are also given below.
 *             - `void apply(V& Ax, V const& x)`\n
 *               Ax = A(x), where A is the linear operator performing matrix
 *               vector product. Here x is made with the makeVecLHS function.
 *               Therefore, it may have ghost cells and it's safe to cast it with
 *               const_cast<V&>(x) and do ghost cell exchange, if necessary.
 *
 *             - `void assign(V& lhs, V const& rhs)`\n
 *               lhs = rhs. For example, `MultiFab::Copy(lhs,rhs,0,0,1,0)`.
 *
 *             - `RT dotProduct(V const& v1, V const& v2)`\n
 *               returns v1 * v2. For example, `MultiFab::Dot(v1,0,v2,0,1,0)`.
 *
 *             - `void dotProducts(V const& v, Vector<V const*> const& basis, Vector<RT>& result)`\n
 *               (optional) result[j] = v * (*basis[j]), computed with one
 *               collective reduction. GMRES uses it for orthogonalization when
 *               available. If M has a member named dotProducts, it must have
 *               this signature.
 *
 *             - `void increment(V& lhs, V const& rhs, RT a)`\n
 *               lhs += a * rhs. For example, `MultiFab::Saxpy(lhs,a,rhs,0,0,1,0)`.
 *
 *             - `void increments(V& lhs, Vector<V const*> const& basis, Vector<RT> const& a)`\n
 *               (optional) lhs += sum_j a[j] * (*basis[j]), where lhs is not in
 *               basis. GMRES uses it for orthogonalization and for building the
 *               solution when available. Handling several vectors per kernel
 *               saves kernel launches and memory traffic. If M has a member
 *               named increments, it must have this signature.
 *
 *             - `void linComb(V& lhs, RT a, V const& rhs_a, RT b, V const& rhs_b)`\n
 *               lhs = a * rhs_a + b * rhs_b. For example,
 *               `MultiFab::LinComb(lhs,a,rhs_a,0,b,rhs_b,0,0,1,0)`.
 *
 *             - `V makeVecRHS()`\n
 *               returns a V object that is suitable as RHS in M x = b. The reason
 *               we distinguish between LHS and RHS is M might need the distinction
 *               for efficiency. For example, if V is MultiFab, we might need the x
 *               in the LHS of M x = b to have ghost cells for efficiency, whereas
 *               no ghost cells are needed for the RHS (i.e., b). An example of the
 *               implementation might be `return MultiFab(grids,dmap,1,0)`.
 *
 *             - `V makeVecLHS()`\n
 *               returns a V object that is suitable as LHS in M x = b. See the
 *               description for makeVecRHS for more details. An example of the
 *               implementation might be `return MultiFab(grids,dmap,1,1)`.
 *
 *             - `RT norm2(V const& v)`\n
 *               returns the 2-norm of v. For example, `return v.norm2()`.
 *
 *             - `void precond(V& lhs, V const& rhs)`\n
 *               applies right-preconditioning, i.e.,
 *               solve P(lhs) = rhs, where P is an approximation to A
 *               If there is no preconditioner, P = I and thus this function should do lhs = rhs.
 *               P may change between calls only if setFlexible(true) is used.
 *
 *             - `void scale(V& v, RT fac)`\n
 *               scales v by fac. For example, `v.mult(fac)`.
 *
 *             - `void setToZero(V& v)`\n
 *               v = 0. For example, `v.setVal(0)`.
 */
template <typename V, typename M>
class GMRES
{
public:

    using RT = typename M::RT; // double or float

    //! Construct a GMRES solver with the default restart length.
    GMRES ();

    /**
     * \brief Bind the solver to a linear operator.
     *
     * It's the caller's responsibility to keep \p linop alive for as long
     * as the solver is in use. Call this before solve().
     *
     * \param linop Linear operator providing the required GMRES hooks.
     */
    void define (M& linop);

    /**
     * \brief Solve the linear system
     *
     * The initial guess is zero unless setInitialGuessNonzero(true) was
     * called, in which case it is the value of \p a_sol on entry.
     *
     * \param a_sol     unknowns, i.e., x in A x = b.
     * \param a_rhs     RHS, i.e., b in A x = b.
     * \param a_tol_rel relative tolerance, relative to the initial residual
     *                  norm, which is ||b|| for a zero initial guess.
     * \param a_tol_abs absolute tolerance.
     * \param a_its     optional argument specifying the maximum number of iterations.
     */
    void solve (V& a_sol, V const& a_rhs, RT a_tol_rel, RT a_tol_abs, int a_its=-1);

    //! Use \p a_sol passed to solve() as the initial guess (default: false,
    //! i.e., start from zero).
    void setInitialGuessNonzero (bool flag) { m_nonzero_guess = flag; }

    //! Set verbosity level \p v (0 = silent).
    void setVerbose (int v) { m_verbose = v; }

    /**
     * \brief Use flexible GMRES (FGMRES) (default: false).
     *
     * FGMRES allows the preconditioner to change between iterations, for
     * example an inner iterative solve stopped by a tolerance. It stores
     * one more vector per iteration.
     */
    void setFlexible (bool flag) { m_flexible = flag; }
    //! Whether flexible GMRES is in use.
    [[nodiscard]] bool getFlexible () const { return m_flexible; }

    /**
     * \brief Set the Krylov restart length.
     *
     * \param rl Number of Krylov vectors retained between restarts.
     */
    void setRestartLength (int rl);

    /**
     * \brief Cap the number of iterations performed by solve().
     *
     * \param niters Maximum number of iterations (default 2000), used when
     *               solve() is not given \p a_its. With a value <= 0,
     *               solve() does no iteration.
     */
    void setMaxIters (int niters) { m_maxiter = niters; }

    //! Number of iterations executed by the last solve().
    [[nodiscard]] int getNumIters () const { return m_its; }

    //! Status flag from the last solve() (0 success, >0 failure).
    [[nodiscard]] int getStatus () const { return m_status; }

    //! Final residual 2-norm from the last solve().
    [[nodiscard]] RT getResidualNorm () const { return m_res; }

    //! Initial residual 2-norm from the last solve().
    [[nodiscard]] RT getInitialResidualNorm () const { return m_rnorm0; }

private:
    void clear ();
    void allocate_scratch ();
    void cycle (V& a_xx, int& a_status, int& a_itcount, RT& a_rnorm0, int a_maxiter);
    void build_solution (V& a_xx, int it);
    void compute_residual (V& a_rr, V const& a_xx, V const& a_bb);

    [[nodiscard]] bool converged (RT r0, RT r) const;

    void gram_schmidt_orthogonalization (int it);
    //! lhs += sum_j a[j] * basis[j] for j in [0,a.size())
    void increment_all (V& lhs, Vector<V> const& basis, Vector<RT> const& a);
    void update_hessenberg (int it, bool happyend, RT& res);

    int m_verbose = 0;
    int m_maxiter = 2000;
    int m_its = 0;
    int m_status = -1;
    int m_restrtlen = 30;
    bool m_nonzero_guess = false;
    bool m_flexible = false;
    RT m_res = std::numeric_limits<RT>::max();
    RT m_rnorm0 = std::numeric_limits<RT>::max();
    RT m_rtol = RT(0);
    RT m_atol = RT(0);
    Vector<RT> m_hh_1d;
    Vector<RT> m_hes_1d;
    Table2D<RT> m_hh;
    Table2D<RT> m_hes;
    Vector<RT> m_grs;
    Vector<RT> m_cc;
    Vector<RT> m_ss;
    std::unique_ptr<V> m_v_tmp_rhs;
    std::unique_ptr<V> m_v_tmp_lhs;
    Vector<V> m_vv;
    Vector<V> m_zz; // preconditioned vectors, FGMRES only
    M* m_linop = nullptr;
};

template <typename V, typename M>
GMRES<V,M>::GMRES ()
{
    allocate_scratch();
}

template <typename V, typename M>
void GMRES<V,M>::allocate_scratch ()
{
    int rs = m_restrtlen;

    m_hh_1d.resize(std::size_t(rs + 2) * (rs + 1));
    m_hh = Table2D<RT>(m_hh_1d.data(), {0,0}, {rs+1,rs}); // (0:rs+1,0:rs)

    m_hes_1d.resize(std::size_t(rs + 2) * (rs + 1));
    m_hes = Table2D<RT>(m_hes_1d.data(), {0,0}, {rs+1,rs}); // (0:rs+1,0:rs)

    m_grs.resize(rs + 2);
    m_cc.resize(rs + 1);
    m_ss.resize(rs + 1);
}

template <typename V, typename M>
void GMRES<V,M>::setRestartLength (int rl)
{
    if (m_restrtlen != rl) {
        m_restrtlen = rl;
        allocate_scratch();
        m_vv.clear();
        m_zz.clear();
    }
}

template <typename V, typename M>
void GMRES<V,M>::define (M& linop)
{
    clear();
    m_linop = &linop;
}

template <typename V, typename M>
void GMRES<V,M>::clear ()
{
    m_its = 0;
    m_status = -1;
    m_res = std::numeric_limits<RT>::max();
    m_v_tmp_rhs.reset();
    m_v_tmp_lhs.reset();
    m_vv.clear();
    m_zz.clear();
    m_linop = nullptr;
}

template <typename V, typename M>
bool GMRES<V,M>::converged (RT r0, RT r) const
{
    return (r < r0*m_rtol) || (r < m_atol);
}

template <typename V, typename M>
void GMRES<V,M>::solve (V& a_sol, V const& a_rhs, RT a_tol_rel, RT a_tol_abs, int a_its)
{
    BL_PROFILE("GMRES::solve()");

    AMREX_ALWAYS_ASSERT(m_linop != nullptr);

    auto t0 = amrex::second();

    if (m_v_tmp_rhs == nullptr) {
        m_v_tmp_rhs = std::make_unique<V>(m_linop->makeVecRHS());
    }
    if (m_v_tmp_lhs == nullptr) {
        m_v_tmp_lhs = std::make_unique<V>(m_linop->makeVecLHS());
    }
    if (m_vv.empty()) {
        m_vv.reserve(m_restrtlen+1);
        for (int i = 0; i < 2; ++i) { // to save space, start with just 2
            m_vv.emplace_back(m_linop->makeVecRHS());
        }
    }

    m_rtol = a_tol_rel;
    m_atol = a_tol_abs;

    if (a_its < 0) { a_its = m_maxiter; }

    auto rnorm0 = RT(0);

    if (m_nonzero_guess) {
        compute_residual(m_vv[0], a_sol, a_rhs);
    } else {
        m_linop->assign(m_vv[0], a_rhs);
        m_linop->setToZero(a_sol);
    }

    m_its = 0;
    m_status = -1;
    cycle(a_sol, m_status, m_its, rnorm0, a_its);

    while (m_status == -1 && m_its < a_its) {
        compute_residual(m_vv[0], a_sol, a_rhs);
        cycle(a_sol, m_status, m_its, rnorm0, a_its);
    }

    if (m_status == -1 && m_its >= a_its) { m_status = 1; }
    m_rnorm0 = rnorm0;

    // Queued kernels may still use the vectors freed below.
    Gpu::streamSynchronize();
    m_v_tmp_rhs.reset();
    m_v_tmp_lhs.reset();
    m_vv.clear();
    m_zz.clear();

    auto t1 = amrex::second();
    if (m_verbose > 0) {
        amrex::Print() << "GMRES: Solve Time = " << t1-t0 << '\n';
    }
}

template <typename V, typename M>
void GMRES<V,M>::cycle (V& a_xx, int& a_status, int& a_itcount, RT& a_rnorm0, int a_maxiter)
{
    BL_PROFILE("GMRES::cycle()");

    m_res = m_linop->norm2(m_vv[0]);
    m_grs[0] = m_res;

    if (m_res == RT(0.0)) {
        a_status = 0;
        return;
    }

    m_linop->scale(m_vv[0], RT(1.0)/m_res);

    if (a_itcount == 0) { a_rnorm0 = m_res; }

    a_status = converged(a_rnorm0,m_res) ? 0 : -1;

    int it = 0;
    while (it < m_restrtlen && a_itcount < a_maxiter)
    {
        if (m_verbose > 1) {
            amrex::Print() << "GMRES: iter = " << a_itcount
                           << ", residual = " << m_res << ", " << m_res/a_rnorm0
                           << " (rel.)\n";
        }

        if (a_status == 0) { break; }

        while (m_vv.size() < it+2) {
            m_vv.emplace_back(m_linop->makeVecRHS());
        }

        if (m_flexible) {
            if (m_zz.empty()) { m_zz.reserve(m_restrtlen); }
            while (m_zz.size() < it+1) {
                m_zz.emplace_back(m_linop->makeVecLHS());
            }
        }

        auto const& vv_it  = m_vv[it  ];
        auto      & vv_it1 = m_vv[it+1];
        auto      & zz_it  = m_flexible ? m_zz[it] : *m_v_tmp_lhs;

        m_linop->precond(zz_it, vv_it);
        m_linop->apply(vv_it1, zz_it);

        gram_schmidt_orthogonalization(it);

        auto tt = m_linop->norm2(vv_it1);

        auto const sml = RT((sizeof(RT) == 8) ? 1.e-99 : 1.e-30);
        bool happyend = (tt < sml);
        if (!happyend) {
            m_linop->scale(vv_it1, RT(1.0)/tt);
        }

        m_hh (it+1,it) = tt;
        m_hes(it+1,it) = tt;

        update_hessenberg(it, happyend, m_res);

        ++it;
        ++a_itcount;
        a_status = converged(a_rnorm0, m_res) ? 0 : -1;
        if (happyend) { break; }
    }

    if ((m_verbose > 1) && (a_status != 0 || a_itcount >= a_maxiter)) {
        amrex::Print() << "GMRES: iter = " << a_itcount
                       << ", residual = " << m_res << ", " << m_res/a_rnorm0
                       << " (rel.)\n";
    }

    build_solution(a_xx, it-1);
}

template <typename V, typename M>
void GMRES<V,M>::gram_schmidt_orthogonalization (int const it)
{
    // Two unmodified Gram-Schmidt Orthogonalization

    BL_PROFILE("GMRES::GramSchmidt");

    auto& vv_1 = m_vv[it+1];

    Vector<RT> lhh(it+1);
    constexpr bool batched_dots = requires (
        M& op, V const& v, Vector<V const*> const& b, Vector<RT>& dots) {
        op.dotProducts(v, b, dots);
    };
    if constexpr (!batched_dots) {
        // Reject any member named dotProducts, including overloaded,
        // template, private and inherited ones. &D::dotProducts is
        // ambiguous iff M has one. D needs M to be derivable with a
        // public destructor.
        if constexpr (std::is_final_v<M> || !std::is_destructible_v<M>) {
            static_assert(!requires { &M::dotProducts; },
                          "GMRES: M::dotProducts must accept "
                          "(V const&, Vector<V const*> const&, Vector<RT>&)");
        } else {
            struct Probe { int dotProducts; };
            struct D : M, Probe {};
            static_assert(requires { &D::dotProducts; },
                          "GMRES: M::dotProducts must accept "
                          "(V const&, Vector<V const*> const&, Vector<RT>&)");
        }
    }
    Vector<V const*> basis;
    if constexpr (batched_dots) {
        basis.resize(it+1);
        for (int j = 0; j <= it; ++j) {
            basis[j] = &m_vv[j];
        }
    }

    for (int j = 0; j <= it; ++j) {
        m_hh (j,it) = RT(0.0);
        m_hes(j,it) = RT(0.0);
    }

    for (int ncnt = 0; ncnt < 2 ; ++ncnt)
    {
        if constexpr (batched_dots) {
            BL_PROFILE("GMRES::GramSchmidt::batched_dots");
            m_linop->dotProducts(vv_1, basis, lhh);
        } else {
            for (int j = 0; j <= it; ++j) {
                lhh[j] = m_linop->dotProduct(vv_1, m_vv[j]);
            }
        }

        for (int j = 0; j <= it; ++j) {
            m_hh (j,it) += lhh[j];
            m_hes(j,it) -= lhh[j];
            lhh[j] = -lhh[j];
        }
        increment_all(vv_1, m_vv, lhh);
    }
}

template <typename V, typename M>
void GMRES<V,M>::increment_all (V& lhs, Vector<V> const& basis, Vector<RT> const& a)
{
    constexpr bool batched_increments = requires (
        M& op, V& v, Vector<V const*> const& b, Vector<RT> const& c) {
        op.increments(v, b, c);
    };
    auto const n = int(a.size());
    if constexpr (batched_increments) {
        BL_PROFILE("GMRES::batched_increments");
        Vector<V const*> pbasis(n);
        for (int j = 0; j < n; ++j) {
            pbasis[j] = &basis[j];
        }
        m_linop->increments(lhs, pbasis, a);
    } else {
        // Reject any other member named increments. See the comments on
        // dotProducts in gram_schmidt_orthogonalization.
        if constexpr (std::is_final_v<M> || !std::is_destructible_v<M>) {
            static_assert(!requires { &M::increments; },
                          "GMRES: M::increments must accept "
                          "(V&, Vector<V const*> const&, Vector<RT> const&)");
        } else {
            struct Probe { int increments; };
            struct D : M, Probe {};
            static_assert(requires { &D::increments; },
                          "GMRES: M::increments must accept "
                          "(V&, Vector<V const*> const&, Vector<RT> const&)");
        }
        for (int j = 0; j < n; ++j) {
            m_linop->increment(lhs, basis[j], a[j]);
        }
    }
}

template <typename V, typename M>
void GMRES<V,M>::update_hessenberg (int it, bool happyend, RT& res)
{
    BL_PROFILE("GMRES::update_hessenberg()");

    for (int j = 1; j <= it; ++j) {
        auto tt = m_hh(j-1,it);
        m_hh(j-1,it) = m_cc[j-1] * tt         + m_ss[j-1] * m_hh(j,it);
        m_hh(j  ,it) = m_cc[j-1] * m_hh(j,it) - m_ss[j-1] * tt;
    }

    if (!happyend)
    {
        auto tt = std::sqrt(m_hh(it,it)*m_hh(it,it) + m_hh(it+1,it)*m_hh(it+1,it));
        m_cc[it] = m_hh(it  ,it) / tt;
        m_ss[it] = m_hh(it+1,it) / tt;
        m_grs[it+1] = - (m_ss[it] * m_grs[it]);
        m_grs[it  ] =    m_cc[it] * m_grs[it];
        m_hh(it,it) = m_cc[it] * m_hh(it,it) + m_ss[it] * m_hh(it+1,it);
        res = std::abs(m_grs[it+1]);
    }
    else
    {
        res = RT(0.0);
    }
}

template <typename V, typename M>
void GMRES<V,M>::build_solution (V& a_xx, int const it)
{
    BL_PROFILE("GMRES:build_solution()");

    if (it < 0) { return; }

    if (m_hh(it,it) != RT(0.0)) {
        m_grs[it] /= m_hh(it,it);
    } else {
        m_grs[it] = RT(0.0);
    }

    for (int ii = 1; ii <= it; ++ii) {
        int k = it - ii;
        auto tt = m_grs[k];
        for (int j = k+1; j <= it; ++j) {
            tt -= m_hh(k,j) * m_grs[j];
        }
        m_grs[k] = tt / m_hh(k,k);
    }

    Vector<RT> const yy(m_grs.begin(), m_grs.begin()+(it+1));

    if (m_flexible) {
        // x += Z y, with Z the stored preconditioned vectors
        increment_all(a_xx, m_zz, yy);
    } else {
        // x += P^{-1} V y, valid only if P^{-1} is the same in all iterations
        m_linop->setToZero(*m_v_tmp_rhs);
        increment_all(*m_v_tmp_rhs, m_vv, yy);

        m_linop->precond(*m_v_tmp_lhs, *m_v_tmp_rhs);
        m_linop->increment(a_xx, *m_v_tmp_lhs, RT(1.0));
    }
}

template <typename V, typename M>
void GMRES<V,M>::compute_residual (V& a_rr, V const& a_xx, V const& a_bb)
{
    BL_PROFILE("GMRES::compute_residual()");
    m_linop->assign(*m_v_tmp_lhs, a_xx);
    m_linop->apply(*m_v_tmp_rhs, *m_v_tmp_lhs);
    m_linop->linComb(a_rr, RT(1.0), a_bb, RT(-1.0), *m_v_tmp_rhs);
}

}
#endif
