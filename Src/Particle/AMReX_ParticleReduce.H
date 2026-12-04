#ifndef AMREX_PARTICLEREDUCE_H_
#define AMREX_PARTICLEREDUCE_H_
#include <AMReX_Config.H>

#include <AMReX_Algorithm.H>
#include <AMReX_IntVect.H>
#include <AMReX_Box.H>
#include <AMReX_Gpu.H>
#include <AMReX_Print.H>
#include <AMReX_GpuUtility.H>
#include <AMReX_Reduce.H>
#include <AMReX_TypeTraits.H>
#include <AMReX_ParticleUtil.H>
#include <AMReX_Vector.H>

#include <iterator>
#include <limits>
#include <type_traits>

namespace amrex {

/// \cond DOXYGEN_IGNORE
namespace particle_detail {

template <typename F, typename T_ParticleType, int NAR, int NAI, class RType>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
auto call_f (F const& f,
             const ConstParticleTileData<T_ParticleType, NAR, NAI, RType>& p,
             const int i) noexcept
{
    if constexpr ( ! T_ParticleType::is_soa_particle &&
                   IsCallable<F, T_ParticleType const&>::value) {
        return f(p.m_aos[i]);
    } else if constexpr (IsCallable<F, decltype(p.getSuperParticle(i))>::value) {
        return f(p.getSuperParticle(i));
    } else {
        return f(p, i);
    }
}

template <typename F, template<class, class> class PTDType, class RType, class IType>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
auto call_f (F const& f,
             const PTDType<RType, IType>& p,
             const int i) noexcept
{
    return f(p, i);
}

// CPU reduction of value(i) over the np particles of a tile with the partial
// accumulators of Reduce::detail::reduce_row, so that the loop vectorizes.
template <typename Op, typename T, typename F>
AMREX_ATTRIBUTE_FLATTEN_FOR
T reduce_cpu (int np, T const& init, F const& value) noexcept
{
    using Tup = GpuTuple<T>;
    Tup rem{init};
    Reduce::detail::Lanes<Tup> acc;
    Reduce::detail::lanes_set<0>(acc, rem);
    Reduce::detail::reduce_row<Op>(0, np-1, acc, rem,
        [&] (int i) { return Tup{value(i)}; });
    Reduce::detail::lanes_fold<0,Tup,Op>(acc, rem);
    return amrex::get<0>(rem);
}
}
/// \endcond

/**
 * \brief A general reduction method for the particles in a ParticleContainer that can run on either CPUs or GPUs.
 * This version operates over all particles on all levels.
 *
 * This version uses "Sum" as the reduction operation. The quantity reduced over is an arbitrary function
 * of a "superparticle", which contains all the data in the particle type, whether it is stored in AoS or
 * SoA form.
 *
 * Note that there is no MPI reduction performed at the end of this operation. Users should manually
 * call the MPI reduction operations described in ParallelDescriptor if they want that behavior.
 *
 * \tparam PC the ParticleContainer type
 * \tparam F a function object
 *
 * \param pc the ParticleContainer to operate on
 * \param f a callable that operates on a single particle. Example forms:
 *    \code{.cpp}
 *        using PType = typename PC::ParticleType;
 *        auto sm = amrex::ReduceSum(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const PType& p) -> ParticleReal
 *                  {
 *                      return p.rdata(0);
 *                  });
 *
 *        using SPType  = typename PC::SuperParticleType;
 *        auto sm = amrex::ReduceSum(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const SPType& p) -> int
 *                  {
 *                      return p.idata(0);
 *                  });
 *
 *        using ConstPTDType = typename PC::ConstPTDType;
 *        auto sm = amrex::ReduceSum(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const ConstPTDType& ptd, const int i) -> ParticleReal
 *                  {
 *                      return ptd.rdata(0)[i];
 *                  });
 *    \endcode
 *
 */
template <class PC, class F>
requires (IsParticleContainer<PC>::value)
auto
ReduceSum (PC const& pc, F&& f)
    -> decltype(particle_detail::call_f(f, typename PC::ConstPTDType(), int()))
{
    return ReduceSum(pc, 0, pc.finestLevel(), std::forward<F>(f));
}

/**
 * \brief A general reduction method for the particles in a ParticleContainer that can run on either CPUs or GPUs.
 * This version operates only on the specified level.
 *
 * This version uses "Sum" as the reduction operation. The quantity reduced over is an arbitrary function
 * of a "superparticle", which contains all the data in the particle type, whether it is stored in AoS or
 * SoA form.
 *
 * Note that there is no MPI reduction performed at the end of this operation. Users should manually
 * call the MPI reduction operations described in ParallelDescriptor if they want that behavior.
 *
 * \tparam PC the ParticleContainer type
 * \tparam F a function object
 *
 * \param pc the ParticleContainer to operate on
 * \param lev the level to operate on
 * \param f a callable that operates on a single particle. Example forms:
 *    \code{.cpp}
 *        using PType = typename PC::ParticleType;
 *        auto sm = amrex::ReduceSum(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const PType& p) -> ParticleReal
 *                  {
 *                      return p.rdata(0);
 *                  });
 *
 *        using SPType  = typename PC::SuperParticleType;
 *        auto sm = amrex::ReduceSum(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const SPType& p) -> int
 *                  {
 *                      return p.idata(0);
 *                  });
 *
 *        using ConstPTDType = typename PC::ConstPTDType;
 *        auto sm = amrex::ReduceSum(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const ConstPTDType& ptd, const int i) -> ParticleReal
 *                  {
 *                      return ptd.rdata(0)[i];
 *                  });
 *    \endcode
 */
template <class PC, class F>
requires (IsParticleContainer<PC>::value)
auto
ReduceSum (PC const& pc, int lev, F&& f)
    -> decltype(particle_detail::call_f(f, typename PC::ConstPTDType(), int()))
{
    return ReduceSum(pc, lev, lev, std::forward<F>(f));
}

/**
 * \brief A general reduction method for the particles in a ParticleContainer that can run on either CPUs or GPUs.
 * This version operates from the specified lev_min to lev_max.
 *
 * This version uses "Sum" as the reduction operation. The quantity reduced over is an arbitrary function
 * of a "superparticle", which contains all the data in the particle type, whether it is stored in AoS or
 * SoA form.
 *
 * Note that there is no MPI reduction performed at the end of this operation. Users should manually
 * call the MPI reduction operations described in ParallelDescriptor if they want that behavior.
 *
 * \tparam PC the ParticleContainer type
 * \tparam F a function object
 *
 * \param pc the ParticleContainer to operate on
 * \param lev_min the minimum level to include
 * \param lev_max the maximum level to include
 * \param f a callable that operates on a single particle. Example forms:
 *    \code{.cpp}
 *        using PType = typename PC::ParticleType;
 *        auto sm = amrex::ReduceSum(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const PType& p) -> ParticleReal
 *                  {
 *                      return p.rdata(0);
 *                  });
 *
 *        using SPType  = typename PC::SuperParticleType;
 *        auto sm = amrex::ReduceSum(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const SPType& p) -> int
 *                  {
 *                      return p.idata(0);
 *                  });
 *
 *        using ConstPTDType = typename PC::ConstPTDType;
 *        auto sm = amrex::ReduceSum(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const ConstPTDType& ptd, const int i) -> ParticleReal
 *                  {
 *                      return ptd.rdata(0)[i];
 *                  });
 *    \endcode
 */
template <class PC, class F>
requires (IsParticleContainer<PC>::value)
auto
ReduceSum (PC const& pc, int lev_min, int lev_max, F const& f)
    -> decltype(particle_detail::call_f(f, typename PC::ConstPTDType(), int()))
{
    using value_type = decltype(particle_detail::call_f(f, typename PC::ConstPTDType(), int()));
    value_type sm = 0;

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion())
    {
        ReduceOps<ReduceOpSum> reduce_op;
        ReduceData<value_type> reduce_data(reduce_op);
        using ReduceTuple = typename decltype(reduce_data)::Type;

        for (int lev = lev_min; lev <= lev_max; ++lev)
        {
            const auto& plev = pc.GetParticles(lev);
            for (const auto& kv : plev)
            {
                const auto& tile = plev.at(kv.first);
                const auto np = tile.numParticles();
                const auto& ptd = tile.getConstParticleTileData();
                reduce_op.eval(np, reduce_data,
                               [=] AMREX_GPU_DEVICE (const int i) -> ReduceTuple {
                                   return particle_detail::call_f(f, ptd, i);
                               });
            }
        }

        ReduceTuple hv = reduce_data.value(reduce_op);
        sm = amrex::get<0>(hv);
    }
    else
#endif
    {
        for (int lev = lev_min; lev <= lev_max; ++lev)
        {
            const auto& plev = pc.GetParticles(lev);
            Vector<std::pair<int, int> > grid_tile_ids;
            Vector<const typename PC::ParticleTileType*> ptile_ptrs;
            for (auto& kv : plev)
            {
                grid_tile_ids.push_back(kv.first);
                ptile_ptrs.push_back(&(kv.second));
            }

            // We avoid ParIter here to allow reductions after grids change but prior to calling Redistribute()
#ifdef AMREX_USE_OMP
#pragma omp parallel for if (!system::regtest_reduction) reduction(+:sm)
#endif
            for (int pmap_it = 0; pmap_it < std::ssize(ptile_ptrs); ++pmap_it)
            {
                const auto& tile = plev.at(grid_tile_ids[pmap_it]);
                const auto np = tile.numParticles();
                const auto& ptd = tile.getConstParticleTileData();
                sm += particle_detail::reduce_cpu<ReduceOpSum>(np, value_type(0),
                    [&] (int i) -> value_type { return particle_detail::call_f(f, ptd, i); });
            }
        }
    }

    return sm;
}

/**
 * \brief A general reduction method for the particles in a ParticleContainer that can run on either CPUs or GPUs.
 * This version operates over all particles on all levels.
 *
 * This version uses "Max" as the reduction operation. The quantity reduced over is an arbitrary function
 * of a "superparticle", which contains all the data in the particle type, whether it is stored in AoS or
 * SoA form.
 *
 * Note that there is no MPI reduction performed at the end of this operation. Users should manually
 * call the MPI reduction operations described in ParallelDescriptor if they want that behavior.
 *
 * \tparam PC the ParticleContainer type
 * \tparam F a function object
 *
 * \param pc the ParticleContainer to operate on
 * \param f a callable that operates on a single particle. Example forms:
 *     \code{.cpp}
 *        using PType = typename PC::ParticleType;
 *        auto mx = amrex::ReduceMax(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const PType& p) -> ParticleReal
 *                  {
 *                      return p.rdata(0);
 *                  });
 *
 *        using SPType  = typename PC::SuperParticleType;
 *        auto mx = amrex::ReduceMax(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const SPType& p) -> int
 *                  {
 *                      return p.idata(0);
 *                  });
 *
 *        using ConstPTDType = typename PC::ConstPTDType;
 *        auto mx = amrex::ReduceMax(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const ConstPTDType& ptd, const int i) -> ParticleReal
 *                  {
 *                      return ptd.rdata(0)[i];
 *                  });
 *    \endcode
 */
template <class PC, class F>
requires (IsParticleContainer<PC>::value)
auto
ReduceMax (PC const& pc, F&& f)
    -> decltype(particle_detail::call_f(f, typename PC::ConstPTDType(), int()))
{
    return ReduceMax(pc, 0, pc.finestLevel(), std::forward<F>(f));
}

/**
 * \brief A general reduction method for the particles in a ParticleContainer that can run on either CPUs or GPUs.
 * This version operates only on the specified level.
 *
 * This version uses "Mas" as the reduction operation. The quantity reduced over is an arbitrary function
 * of a "superparticle", which contains all the data in the particle type, whether it is stored in AoS or
 * SoA form.
 *
 * Note that there is no MPI reduction performed at the end of this operation. Users should manually
 * call the MPI reduction operations described in ParallelDescriptor if they want that behavior.
 *
 * \tparam PC the ParticleContainer type
 * \tparam F a function object
 *
 * \param pc the ParticleContainer to operate on
 * \param lev the level to operate on
 * \param f a callable that operates on a single particle. Example forms:
 *     \code{.cpp}
 *        using PType = typename PC::ParticleType;
 *        auto mx = amrex::ReduceMax(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const PType& p) -> ParticleReal
 *                  {
 *                      return p.rdata(0);
 *                  });
 *
 *        using SPType  = typename PC::SuperParticleType;
 *        auto mx = amrex::ReduceMax(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const SPType& p) -> int
 *                  {
 *                      return p.idata(0);
 *                  });
 *
 *        using ConstPTDType = typename PC::ConstPTDType;
 *        auto mx = amrex::ReduceMax(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const ConstPTDType& ptd, const int i) -> ParticleReal
 *                  {
 *                      return ptd.rdata(0)[i];
 *                  });
 *     \endcode
 *
 */
template <class PC, class F>
requires (IsParticleContainer<PC>::value)
auto
ReduceMax (PC const& pc, int lev, F&& f)
    -> decltype(particle_detail::call_f(f, typename PC::ConstPTDType(), int()))
{
    return ReduceMax(pc, lev, lev, std::forward<F>(f));
}

/**
 * \brief A general reduction method for the particles in a ParticleContainer that can run on either CPUs or GPUs.
 * This version operates from the specified lev_min to lev_max.
 *
 * This version uses "Max" as the reduction operation. The quantity reduced over is an arbitrary function
 * of a "superparticle", which contains all the data in the particle type, whether it is stored in AoS or
 * SoA form.
 *
 * Note that there is no MPI reduction performed at the end of this operation. Users should manually
 * call the MPI reduction operations described in ParallelDescriptor if they want that behavior.
 *
 * \tparam PC the ParticleContainer type
 * \tparam F a function object
 *
 * \param pc the ParticleContainer to operate on
 * \param lev_min the minimum level to include
 * \param lev_max the maximum level to include
 * \param f a callable that operates on a single particle. Example forms:
 *     \code{.cpp}
 *        using PType = typename PC::ParticleType;
 *        auto mx = amrex::ReduceMax(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const PType& p) -> ParticleReal
 *                  {
 *                      return p.rdata(0);
 *                  });
 *
 *        using SPType  = typename PC::SuperParticleType;
 *        auto mx = amrex::ReduceMax(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const SPType& p) -> int
 *                  {
 *                      return p.idata(0);
 *                  });
 *
 *        using ConstPTDType = typename PC::ConstPTDType;
 *        auto mx = amrex::ReduceMax(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const ConstPTDType& ptd, const int i) -> ParticleReal
 *                  {
 *                      return ptd.rdata(0)[i];
 *                  });
 *     \endcode
 */
template <class PC, class F>
requires (IsParticleContainer<PC>::value)
auto
ReduceMax (PC const& pc, int lev_min, int lev_max, F const& f)
    -> decltype(particle_detail::call_f(f, typename PC::ConstPTDType(), int()))
{
    using value_type = decltype(particle_detail::call_f(f, typename PC::ConstPTDType(), int()));
    constexpr value_type value_lowest = std::numeric_limits<value_type>::lowest();
    value_type r = value_lowest;

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion())
    {
        ReduceOps<ReduceOpMax> reduce_op;
        ReduceData<value_type> reduce_data(reduce_op);
        using ReduceTuple = typename decltype(reduce_data)::Type;

        for (int lev = lev_min; lev <= lev_max; ++lev)
        {
            const auto& plev = pc.GetParticles(lev);
            for (const auto& kv : plev)
            {
                const auto& tile = plev.at(kv.first);
                const auto np = tile.numParticles();
                const auto& ptd = tile.getConstParticleTileData();
                reduce_op.eval(np, reduce_data,
                               [=] AMREX_GPU_DEVICE (const int i) -> ReduceTuple {
                                   return particle_detail::call_f(f, ptd, i);
                               });
            }
        }

        ReduceTuple hv = reduce_data.value(reduce_op);
        r = amrex::get<0>(hv);
    }
    else
#endif
    {
        for (int lev = lev_min; lev <= lev_max; ++lev)
        {
            const auto& plev = pc.GetParticles(lev);
            Vector<std::pair<int, int> > grid_tile_ids;
            Vector<const typename PC::ParticleTileType*> ptile_ptrs;
            for (auto& kv : plev)
            {
                grid_tile_ids.push_back(kv.first);
                ptile_ptrs.push_back(&(kv.second));
            }

            // We avoid ParIter here to allow reductions after grids change but prior to calling Redistribute()
#ifdef AMREX_USE_OMP
#pragma omp parallel for if (!system::regtest_reduction) reduction(max:r)
#endif
            for (int pmap_it = 0; pmap_it < std::ssize(ptile_ptrs); ++pmap_it)
            {
                const auto& tile = plev.at(grid_tile_ids[pmap_it]);
                const auto np = tile.numParticles();
                const auto& ptd = tile.getConstParticleTileData();
                r = amrex::max(r, particle_detail::reduce_cpu<ReduceOpMax>(np, value_lowest,
                    [&] (int i) -> value_type { return particle_detail::call_f(f, ptd, i); }));
            }
        }
    }

    return r;
}

/**
 * \brief A general reduction method for the particles in a ParticleContainer that can run on either CPUs or GPUs.
 * This version operates over all particles on all levels.
 *
 * This version uses "Min" as the reduction operation. The quantity reduced over is an arbitrary function
 * of a "superparticle", which contains all the data in the particle type, whether it is stored in AoS or
 * SoA form.
 *
 * Note that there is no MPI reduction performed at the end of this operation. Users should manually
 * call the MPI reduction operations described in ParallelDescriptor if they want that behavior.
 *
 * \tparam PC the ParticleContainer type
 * \tparam F a function object
 *
 * \param pc the ParticleContainer to operate on
 * \param f a callable that operates on a single particle. Example forms:
 *     \code{.cpp}
 *        using PType = typename PC::ParticleType;
 *        auto mn = amrex::ReduceMin(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const PType& p) -> ParticleReal
 *                  {
 *                      return p.rdata(0);
 *                  });
 *
 *        using SPType  = typename PC::SuperParticleType;
 *        auto mn = amrex::ReduceMin(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const SPType& p) -> int
 *                  {
 *                      return p.idata(0);
 *                  });
 *
 *        using ConstPTDType = typename PC::ConstPTDType;
 *        auto mn = amrex::ReduceMin(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const ConstPTDType& ptd, const int i) -> ParticleReal
 *                  {
 *                      return ptd.rdata(0)[i];
 *                  });
 *     \endcode
 */
template <class PC, class F>
requires (IsParticleContainer<PC>::value)
auto
ReduceMin (PC const& pc, F&& f)
    -> decltype(particle_detail::call_f(f, typename PC::ConstPTDType(), int()))
{
    return ReduceMin(pc, 0, pc.finestLevel(), std::forward<F>(f));
}

/**
 * \brief A general reduction method for the particles in a ParticleContainer that can run on either CPUs or GPUs.
 * This version operates only on the specified level.
 *
 * This version uses "Min" as the reduction operation. The quantity reduced over is an arbitrary function
 * of a "superparticle", which contains all the data in the particle type, whether it is stored in AoS or
 * SoA form.
 *
 * Note that there is no MPI reduction performed at the end of this operation. Users should manually
 * call the MPI reduction operations described in ParallelDescriptor if they want that behavior.
 *
 * \tparam PC the ParticleContainer type
 * \tparam F a function object
 *
 * \param pc the ParticleContainer to operate on
 * \param lev the level to operate on
 * \param f a callable that operates on a single particle. Example forms:
 *     \code{.cpp}
 *        using PType = typename PC::ParticleType;
 *        auto mn = amrex::ReduceMin(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const PType& p) -> ParticleReal
 *                  {
 *                      return p.rdata(0);
 *                  });
 *
 *        using SPType  = typename PC::SuperParticleType;
 *        auto mn = amrex::ReduceMin(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const SPType& p) -> int
 *                  {
 *                      return p.idata(0);
 *                  });
 *
 *        using ConstPTDType = typename PC::ConstPTDType;
 *        auto mn = amrex::ReduceMin(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const ConstPTDType& ptd, const int i) -> ParticleReal
 *                  {
 *                      return ptd.rdata(0)[i];
 *                  });
 *     \endcode
 */
template <class PC, class F>
requires (IsParticleContainer<PC>::value)
auto
ReduceMin (PC const& pc, int lev, F&& f)
    -> decltype(particle_detail::call_f(f, typename PC::ConstPTDType(), int()))
{
    return ReduceMin(pc, lev, lev, std::forward<F>(f));
}

/**
 * \brief A general reduction method for the particles in a ParticleContainer that can run on either CPUs or GPUs.
 * This version operates from the specified lev_min to lev_max.
 *
 * This version uses "Min" as the reduction operation. The quantity reduced over is an arbitrary function
 * of a "superparticle", which contains all the data in the particle type, whether it is stored in AoS or
 * SoA form.
 *
 * Note that there is no MPI reduction performed at the end of this operation. Users should manually
 * call the MPI reduction operations described in ParallelDescriptor if they want that behavior.
 *
 * \tparam PC the ParticleContainer type
 * \tparam F a function object
 *
 * \param pc the ParticleContainer to operate on
 * \param lev_min the minimum level to include
 * \param lev_max the maximum level to include
 * \param f a callable that operates on a single particle. Example forms:
 *     \code{.cpp}
 *        using PType = typename PC::ParticleType;
 *        auto mn = amrex::ReduceMin(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const PType& p) -> ParticleReal
 *                  {
 *                      return p.rdata(0);
 *                  });
 *
 *        using SPType  = typename PC::SuperParticleType;
 *        auto mn = amrex::ReduceMin(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const SPType& p) -> int
 *                  {
 *                      return p.idata(0);
 *                  });
 *
 *        using ConstPTDType = typename PC::ConstPTDType;
 *        auto mn = amrex::ReduceMin(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const ConstPTDType& ptd, const int i) -> ParticleReal
 *                  {
 *                      return ptd.rdata(0)[i];
 *                  });
 *     \endcode
 */
template <class PC, class F>
requires (IsParticleContainer<PC>::value)
auto
ReduceMin (PC const& pc, int lev_min, int lev_max, F const& f)
    -> decltype(particle_detail::call_f(f, typename PC::ConstPTDType(), int()))
{
    using value_type = decltype(particle_detail::call_f(f, typename PC::ConstPTDType(), int()));
    constexpr value_type value_max = std::numeric_limits<value_type>::max();
    value_type r = value_max;

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion())
    {
        ReduceOps<ReduceOpMin> reduce_op;
        ReduceData<value_type> reduce_data(reduce_op);
        using ReduceTuple = typename decltype(reduce_data)::Type;

        for (int lev = lev_min; lev <= lev_max; ++lev)
        {
            const auto& plev = pc.GetParticles(lev);
            for (const auto& kv : plev)
            {
                const auto& tile = plev.at(kv.first);
                const auto np = tile.numParticles();
                const auto& ptd = tile.getConstParticleTileData();
                reduce_op.eval(np, reduce_data,
                               [=] AMREX_GPU_DEVICE (const int i) -> ReduceTuple {
                                   return particle_detail::call_f(f, ptd, i);
                               });
            }
        }

        ReduceTuple hv = reduce_data.value(reduce_op);
        r = amrex::get<0>(hv);
    }
    else
#endif
    {
        for (int lev = lev_min; lev <= lev_max; ++lev)
        {
            const auto& plev = pc.GetParticles(lev);
            Vector<std::pair<int, int> > grid_tile_ids;
            Vector<const typename PC::ParticleTileType*> ptile_ptrs;
            for (auto& kv : plev)
            {
                grid_tile_ids.push_back(kv.first);
                ptile_ptrs.push_back(&(kv.second));
            }

            // We avoid ParIter here to allow reductions after grids change but prior to calling Redistribute()
#ifdef AMREX_USE_OMP
#pragma omp parallel for if (!system::regtest_reduction) reduction(min:r)
#endif
            for (int pmap_it = 0; pmap_it < std::ssize(ptile_ptrs); ++pmap_it)
            {
                const auto& tile = plev.at(grid_tile_ids[pmap_it]);
                const auto np = tile.numParticles();
                const auto& ptd = tile.getConstParticleTileData();
                r = amrex::min(r, particle_detail::reduce_cpu<ReduceOpMin>(np, value_max,
                    [&] (int i) -> value_type { return particle_detail::call_f(f, ptd, i); }));
            }
        }
    }

    return r;
}

/**
 * \brief A general reduction method for the particles in a ParticleContainer that can run on either CPUs or GPUs.
 * This version operates over all particles on all levels.
 *
 * This version uses "LogicalAnd" as the reduction operation. The quantity reduced over is an arbitrary function
 * of a "superparticle", which contains all the data in the particle type, whether it is stored in AoS or
 * SoA form.
 *
 * Note that there is no MPI reduction performed at the end of this operation. Users should manually
 * call the MPI reduction operations described in ParallelDescriptor if they want that behavior.
 *
 * \tparam PC the ParticleContainer type
 * \tparam F a function object
 *
 * \param pc the ParticleContainer to operate on
 * \param f a callable that operates on a single particle. Example forms:
 *     \code{.cpp}
 *        using PType = typename PC::ParticleType;
 *        auto rv = amrex::ReduceLogicalAnd(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const PType& p) -> bool
 *                  {
 *                      return p.id().is_valid();
 *                  });
 *
 *        using SPType  = typename PC::SuperParticleType;
 *        auto rv = amrex::ReduceLogicalAnd(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const SPType& p) -> bool
 *                  {
 *                      return p.id().is_valid();
 *                  });
 *
 *        using ConstPTDType = typename PC::ConstPTDType;
 *        auto rv = amrex::ReduceLogicalAnd(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const ConstPTDType& ptd, const int i) -> bool
 *                  {
 *                      return ptd.id(i).is_valid();
 *                  });
 *     \endcode
 */
template <class PC, class F>
requires (IsParticleContainer<PC>::value)
bool
ReduceLogicalAnd (PC const& pc, F&& f)
{
    return ReduceLogicalAnd(pc, 0, pc.finestLevel(), std::forward<F>(f));
}

/**
 * \brief A general reduction method for the particles in a ParticleContainer that can run on either CPUs or GPUs.
 * This version operates only on the specified level.
 *
 * This version uses "LogicalAnd" as the reduction operation. The quantity reduced over is an arbitrary function
 * of a "superparticle", which contains all the data in the particle type, whether it is stored in AoS or
 * SoA form.
 *
 * Note that there is no MPI reduction performed at the end of this operation. Users should manually
 * call the MPI reduction operations described in ParallelDescriptor if they want that behavior.
 *
 * \tparam PC the ParticleContainer type
 * \tparam F a function object
 *
 * \param pc the ParticleContainer to operate on
 * \param lev the level to operate on
 * \param f a callable that operates on a single particle. Example forms:
 *     \code{.cpp}
 *        using PType = typename PC::ParticleType;
 *        auto rv = amrex::ReduceLogicalAnd(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const PType& p) -> bool
 *                  {
 *                      return p.id().is_valid();
 *                  });
 *
 *        using SPType  = typename PC::SuperParticleType;
 *        auto rv = amrex::ReduceLogicalAnd(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const SPType& p) -> bool
 *                  {
 *                      return p.id().is_valid();
 *                  });
 *
 *        using ConstPTDType = typename PC::ConstPTDType;
 *        auto rv = amrex::ReduceLogicalAnd(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const ConstPTDType& ptd, const int i) -> bool
 *                  {
 *                      return ptd.id(i).is_valid();
 *                  });
 *     \endcode
 */
template <class PC, class F>
requires (IsParticleContainer<PC>::value)
bool
ReduceLogicalAnd (PC const& pc, int lev, F&& f)
{
    return ReduceLogicalAnd(pc, lev, lev, std::forward<F>(f));
}

/**
 * \brief A general reduction method for the particles in a ParticleContainer that can run on either CPUs or GPUs.
 * This version operates from the specified lev_min to lev_max.
 *
 * This version uses "LogicalAnd" as the reduction operation. The quantity reduced over is an arbitrary function
 * of a "superparticle", which contains all the data in the particle type, whether it is stored in AoS or
 * SoA form.
 *
 * Note that there is no MPI reduction performed at the end of this operation. Users should manually
 * call the MPI reduction operations described in ParallelDescriptor if they want that behavior.
 *
 * \tparam PC the ParticleContainer type
 * \tparam F a function object
 *
 * \param pc the ParticleContainer to operate on
 * \param lev_min the minimum level to include
 * \param lev_max the maximum level to include
 * \param f a callable that operates on a single particle. Example forms:
 *     \code{.cpp}
 *        using PType = typename PC::ParticleType;
 *        auto rv = amrex::ReduceLogicalAnd(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const PType& p) -> bool
 *                  {
 *                      return p.id().is_valid();
 *                  });
 *
 *        using SPType  = typename PC::SuperParticleType;
 *        auto rv = amrex::ReduceLogicalAnd(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const SPType& p) -> bool
 *                  {
 *                      return p.id().is_valid();
 *                  });
 *
 *        using ConstPTDType = typename PC::ConstPTDType;
 *        auto rv = amrex::ReduceLogicalAnd(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const ConstPTDType& ptd, const int i) -> bool
 *                  {
 *                      return ptd.id(i).is_valid();
 *                  });
 *     \endcode
 */
template <class PC, class F>
requires (IsParticleContainer<PC>::value)
bool
ReduceLogicalAnd (PC const& pc, int lev_min, int lev_max, F const& f)
{
    int r = true;

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion())
    {
        ReduceOps<ReduceOpLogicalAnd> reduce_op;
        ReduceData<int> reduce_data(reduce_op);
        using ReduceTuple = typename decltype(reduce_data)::Type;

        for (int lev = lev_min; lev <= lev_max; ++lev)
        {
            const auto& plev = pc.GetParticles(lev);
            for (const auto& kv : plev)
            {
                const auto& tile = plev.at(kv.first);
                const auto np = tile.numParticles();
                const auto& ptd = tile.getConstParticleTileData();
                reduce_op.eval(np, reduce_data,
                               [=] AMREX_GPU_DEVICE (const int i) -> ReduceTuple {
                                   return static_cast<int>(static_cast<bool>(particle_detail::call_f(f, ptd, i)));
                               });
            }
        }

        ReduceTuple hv = reduce_data.value(reduce_op);
        r = amrex::get<0>(hv);
    }
    else
#endif
    {
        for (int lev = lev_min; lev <= lev_max; ++lev)
        {
            const auto& plev = pc.GetParticles(lev);
            Vector<std::pair<int, int> > grid_tile_ids;
            Vector<const typename PC::ParticleTileType*> ptile_ptrs;
            for (auto& kv : plev)
            {
                grid_tile_ids.push_back(kv.first);
                ptile_ptrs.push_back(&(kv.second));
            }

            // We avoid ParIter here to allow reductions after grids change but prior to calling Redistribute()
#ifdef AMREX_USE_OMP
#pragma omp parallel for if (!system::regtest_reduction) reduction(&&:r)
#endif
            for (int pmap_it = 0; pmap_it < std::ssize(ptile_ptrs); ++pmap_it)
            {
                const auto& tile = plev.at(grid_tile_ids[pmap_it]);
                const auto np = tile.numParticles();
                const auto& ptd = tile.getConstParticleTileData();
                // skips the tile once the result is known
                r = r && particle_detail::reduce_cpu<ReduceOpLogicalAnd>(np, 1,
                    [&] (int i) -> int { return static_cast<bool>(particle_detail::call_f(f, ptd, i)); });
            }
        }
    }

    return r;
}

/**
 * \brief A general reduction method for the particles in a ParticleContainer that can run on either CPUs or GPUs.
 * This version operates over all particles on all levels.
 *
 * This version uses "LogicalOr" as the reduction operation. The quantity reduced over is an arbitrary function
 * of a "superparticle", which contains all the data in the particle type, whether it is stored in AoS or
 * SoA form.
 *
 * Note that there is no MPI reduction performed at the end of this operation. Users should manually
 * call the MPI reduction operations described in ParallelDescriptor if they want that behavior.
 *
 * \tparam PC the ParticleContainer type
 * \tparam F a function object
 *
 * \param pc the ParticleContainer to operate on
 * \param f a callable that operates on a single particle. Example forms:
 *     \code{.cpp}
 *        using PType = typename PC::ParticleType;
 *        auto rv = amrex::ReduceLogicalOr(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const PType& p) -> bool
 *                  {
 *                      return !p.id().is_valid();
 *                  });
 *
 *        using SPType  = typename PC::SuperParticleType;
 *        auto rv = amrex::ReduceLogicalOr(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const SPType& p) -> bool
 *                  {
 *                      return !p.id().is_valid();
 *                  });
 *
 *        using ConstPTDType = typename PC::ConstPTDType;
 *        auto rv = amrex::ReduceLogicalOr(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const ConstPTDType& ptd, const int i) -> bool
 *                  {
 *                      return !ptd.id(i).is_valid();
 *                  });
 *     \endcode
 */
template <class PC, class F>
requires (IsParticleContainer<PC>::value)
bool
ReduceLogicalOr (PC const& pc, F&& f)
{
    return ReduceLogicalOr(pc, 0, pc.finestLevel(), std::forward<F>(f));
}

/**
 * \brief A general reduction method for the particles in a ParticleContainer that can run on either CPUs or GPUs.
 * This version operates only on the specified level.
 *
 * This version uses "LogicalOr" as the reduction operation. The quantity reduced over is an arbitrary function
 * of a "superparticle", which contains all the data in the particle type, whether it is stored in AoS or
 * SoA form.
 *
 * Note that there is no MPI reduction performed at the end of this operation. Users should manually
 * call the MPI reduction operations described in ParallelDescriptor if they want that behavior.
 *
 * \tparam PC the ParticleContainer type
 * \tparam F a function object
 *
 * \param pc the ParticleContainer to operate on
 * \param lev the level to operate on
 * \param f a callable that operates on a single particle. Example forms:
 *     \code{.cpp}
 *        using PType = typename PC::ParticleType;
 *        auto rv = amrex::ReduceLogicalOr(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const PType& p) -> bool
 *                  {
 *                      return !p.id().is_valid();
 *                  });
 *
 *        using SPType  = typename PC::SuperParticleType;
 *        auto rv = amrex::ReduceLogicalOr(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const SPType& p) -> bool
 *                  {
 *                      return !p.id().is_valid();
 *                  });
 *
 *        using ConstPTDType = typename PC::ConstPTDType;
 *        auto rv = amrex::ReduceLogicalOr(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const ConstPTDType& ptd, const int i) -> bool
 *                  {
 *                      return !ptd.id(i).is_valid();
 *                  });
 *     \endcode
 */
template <class PC, class F>
requires (IsParticleContainer<PC>::value)
bool
ReduceLogicalOr (PC const& pc, int lev, F&& f)
{
    return ReduceLogicalOr(pc, lev, lev, std::forward<F>(f));
}

/**
 * \brief A general reduction method for the particles in a ParticleContainer that can run on either CPUs or GPUs.
 * This version operates from the specified lev_min to lev_max.
 *
 * This version uses "LogicalOr" as the reduction operation. The quantity reduced over is an arbitrary function
 * of a "superparticle", which contains all the data in the particle type, whether it is stored in AoS or
 * SoA form.
 *
 * Note that there is no MPI reduction performed at the end of this operation. Users should manually
 * call the MPI reduction operations described in ParallelDescriptor if they want that behavior.
 *
 * \tparam PC the ParticleContainer type
 * \tparam F a function object
 *
 * \param pc the ParticleContainer to operate on
 * \param lev_min the minimum level to include
 * \param lev_max the maximum level to include
 * \param f a callable that operates on a single particle. Example forms:
 *     \code{.cpp}
 *        using PType = typename PC::ParticleType;
 *        auto rv = amrex::ReduceLogicalOr(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const PType& p) -> bool
 *                  {
 *                      return !p.id().is_valid();
 *                  });
 *
 *        using SPType  = typename PC::SuperParticleType;
 *        auto rv = amrex::ReduceLogicalOr(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const SPType& p) -> bool
 *                  {
 *                      return !p.id().is_valid();
 *                  });
 *
 *        using ConstPTDType = typename PC::ConstPTDType;
 *        auto rv = amrex::ReduceLogicalOr(pc,
 *                  [=] AMREX_GPU_HOST_DEVICE (const ConstPTDType& ptd, const int i) -> bool
 *                  {
 *                      return !ptd.id(i).is_valid();
 *                  });
 *     \endcode
 */
template <class PC, class F>
requires (IsParticleContainer<PC>::value)
bool
ReduceLogicalOr (PC const& pc, int lev_min, int lev_max, F const& f)
{
    int r = false;

#ifdef AMREX_USE_GPU
    if (Gpu::inLaunchRegion())
    {
        ReduceOps<ReduceOpLogicalOr> reduce_op;
        ReduceData<int> reduce_data(reduce_op);
        using ReduceTuple = typename decltype(reduce_data)::Type;

        for (int lev = lev_min; lev <= lev_max; ++lev)
        {
            const auto& plev = pc.GetParticles(lev);
            for (const auto& kv : plev)
            {
                const auto& tile = plev.at(kv.first);
                const auto np = tile.numParticles();
                const auto& ptd = tile.getConstParticleTileData();
                reduce_op.eval(np, reduce_data,
                               [=] AMREX_GPU_DEVICE (const int i) -> ReduceTuple
                               {
                                   return static_cast<int>(static_cast<bool>(particle_detail::call_f(f, ptd, i)));
                               });
            }
        }

        ReduceTuple hv = reduce_data.value(reduce_op);
        r = amrex::get<0>(hv);
    }
    else
#endif
    {
        for (int lev = lev_min; lev <= lev_max; ++lev)
        {
            const auto& plev = pc.GetParticles(lev);
            Vector<std::pair<int, int> > grid_tile_ids;
            Vector<const typename PC::ParticleTileType*> ptile_ptrs;
            for (auto& kv : plev)
            {
                grid_tile_ids.push_back(kv.first);
                ptile_ptrs.push_back(&(kv.second));
            }

            // We avoid ParIter here to allow reductions after grids change but prior to calling Redistribute()
#ifdef AMREX_USE_OMP
#pragma omp parallel for if (!system::regtest_reduction) reduction(||:r)
#endif
            for (int pmap_it = 0; pmap_it < std::ssize(ptile_ptrs); ++pmap_it)
            {
                const auto& tile = plev.at(grid_tile_ids[pmap_it]);
                const auto np = tile.numParticles();
                const auto& ptd = tile.getConstParticleTileData();
                // skips the tile once the result is known
                r = r || particle_detail::reduce_cpu<ReduceOpLogicalOr>(np, 0,
                    [&] (int i) -> int { return static_cast<bool>(particle_detail::call_f(f, ptd, i)); });
            }
        }
    }

    return r;
}

/**
 * \brief A general reduction method for the particles in a ParticleContainer that can run on either CPUs or GPUs.
 * This version operates over all particles on all levels.
 *
 * This version can operate on a GpuTuple worth of data at once.
 * It also takes an arbitrary tuple of reduction operators.
 *
 * Note that there is no MPI reduction performed at the end of this operation. Users should manually
 * call the MPI reduction operations described in ParallelDescriptor if they want that behavior.
 *
 * Unlike the other reduction functions in this file, this version does not respect the
 * Gpu::launchRegion flag. If AMReX is built with GPU support, this reduction will always be
 * done on the device.
 *
 * \tparam RD an amrex::ReduceData type
 * \tparam PC the ParticleContainer type
 * \tparam F a function object
 * \tparam ReduceOps a ReduceOps type
 *
 * \param pc the ParticleContainer to operate on
 * \param f a callable that operates on a single particle, see below for example forms.
 * \param reduce_ops specifies the reduction operations for each tuple element
 *
 * Example usage:
 * \code{.cpp}
 *    using PType = typename PC::ParticleType;
 *    amrex::ReduceOps<ReduceOpSum, ReduceOpMin, ReduceOpMax> reduce_ops;
 *    auto r = amrex::ParticleReduce<ReduceData<amrex::Real, amrex::Real,int>> (
 *                 pc, [=] AMREX_GPU_DEVICE (const PType& p) noexcept
 *                               -> amrex::GpuTuple<amrex::Real,amrex::Real,int>
 *             {
 *                 const amrex::Real a = p.rdata(1);
 *                 const amrex::Real b = p.rdata(2);
 *                 const int c = p.idata(1);
 *                 return {a, b, c};
 *             }, reduce_ops);
 *
 *    using SPType  = typename PC::SuperParticleType;
 *    amrex::ReduceOps<ReduceOpSum, ReduceOpMin, ReduceOpMax> reduce_ops;
 *    auto r = amrex::ParticleReduce<ReduceData<amrex::Real, amrex::Real,int>> (
 *                 pc, [=] AMREX_GPU_DEVICE (const SPType& p) noexcept
 *                               -> amrex::GpuTuple<amrex::Real,amrex::Real,int>
 *             {
 *                 const amrex::Real a = p.rdata(1);
 *                 const amrex::Real b = p.rdata(2);
 *                 const int c = p.idata(1);
 *                 return {a, b, c};
 *             }, reduce_ops);
 *
 *    using ConstPTDType = typename PC::ConstPTDType;
 *    amrex::ReduceOps<ReduceOpSum, ReduceOpMin, ReduceOpMax> reduce_ops;
 *    auto r = amrex::ParticleReduce<ReduceData<amrex::Real, amrex::Real,int>> (
 *                 pc, [=] AMREX_GPU_DEVICE (const ConstPTDType& ptd, const int i) noexcept
 *                               -> amrex::GpuTuple<amrex::Real,amrex::Real,int>
 *             {
 *                 const amrex::Real a = ptd.rdata(1)[i];
 *                 const amrex::Real b = ptd.rdata(2)[i];
 *                 const int c = ptd.idata(1)[i];
 *                 return {a, b, c};
 *             }, reduce_ops);
 * \endcode
 */
template <class RD, class PC, class F, class ReduceOps>
requires (IsParticleContainer<PC>::value)
typename RD::Type
ParticleReduce (PC const& pc, F&& f, ReduceOps& reduce_ops)
{
    return ParticleReduce<RD>(pc, 0, pc.finestLevel(), std::forward<F>(f), reduce_ops);
}

/**
 * \brief A general reduction method for the particles in a ParticleContainer that can run on either CPUs or GPUs.
 * This version operates only on the specified level.
 *
 * This version can operate on a GpuTuple worth of data at once.
 * It also takes an arbitrary tuple of reduction operators.
 *
 * Note that there is no MPI reduction performed at the end of this operation. Users should manually
 * call the MPI reduction operations described in ParallelDescriptor if they want that behavior.
 *
 * Unlike the other reduction functions in this file, this version does not respect the
 * Gpu::launchRegion flag. If AMReX is built with GPU support, this reduction will always be
 * done on the device.
 *
 * \tparam RD an amrex::ReduceData type
 * \tparam PC the ParticleContainer type
 * \tparam F a function object
 * \tparam ReduceOps a ReduceOps type
 *
 * \param pc the ParticleContainer to operate on
 * \param lev the level to operate on
 * \param f a callable that operates on a single particle, see below for example forms.
 * \param reduce_ops specifies the reduction operations for each tuple element
 *
 * Example usage:
 * \code{.cpp}
 *    using PType = typename PC::ParticleType;
 *    amrex::ReduceOps<ReduceOpSum, ReduceOpMin, ReduceOpMax> reduce_ops;
 *    auto r = amrex::ParticleReduce<ReduceData<amrex::Real, amrex::Real,int>> (
 *                 pc, [=] AMREX_GPU_DEVICE (const PType& p) noexcept
 *                               -> amrex::GpuTuple<amrex::Real,amrex::Real,int>
 *             {
 *                 const amrex::Real a = p.rdata(1);
 *                 const amrex::Real b = p.rdata(2);
 *                 const int c = p.idata(1);
 *                 return {a, b, c};
 *             }, reduce_ops);
 *
 *    using SPType  = typename PC::SuperParticleType;
 *    amrex::ReduceOps<ReduceOpSum, ReduceOpMin, ReduceOpMax> reduce_ops;
 *    auto r = amrex::ParticleReduce<ReduceData<amrex::Real, amrex::Real,int>> (
 *                 pc, [=] AMREX_GPU_DEVICE (const SPType& p) noexcept
 *                               -> amrex::GpuTuple<amrex::Real,amrex::Real,int>
 *             {
 *                 const amrex::Real a = p.rdata(1);
 *                 const amrex::Real b = p.rdata(2);
 *                 const int c = p.idata(1);
 *                 return {a, b, c};
 *             }, reduce_ops);
 *
 *    using ConstPTDType = typename PC::ConstPTDType;
 *    amrex::ReduceOps<ReduceOpSum, ReduceOpMin, ReduceOpMax> reduce_ops;
 *    auto r = amrex::ParticleReduce<ReduceData<amrex::Real, amrex::Real,int>> (
 *                 pc, [=] AMREX_GPU_DEVICE (const ConstPTDType& ptd, const int i) noexcept
 *                               -> amrex::GpuTuple<amrex::Real,amrex::Real,int>
 *             {
 *                 const amrex::Real a = ptd.rdata(1)[i];
 *                 const amrex::Real b = ptd.rdata(2)[i];
 *                 const int c = ptd.idata(1)[i];
 *                 return {a, b, c};
 *             }, reduce_ops);
 * \endcode
 */
template <class RD, class PC, class F, class ReduceOps>
requires (IsParticleContainer<PC>::value)
typename RD::Type
ParticleReduce (PC const& pc, int lev, F&& f, ReduceOps& reduce_ops)
{
    return ParticleReduce<RD>(pc, lev, lev, std::forward<F>(f), reduce_ops);
}

/**
 * \brief A general reduction method for the particles in a ParticleContainer that can run on either CPUs or GPUs.
 * This version operates from the specified lev_min to lev_max.
 *
 * This version can operate on a GpuTuple worth of data at once.
 * It also takes an arbitrary tuple of reduction operators.
 *
 * Note that there is no MPI reduction performed at the end of this operation. Users should manually
 * call the MPI reduction operations described in ParallelDescriptor if they want that behavior.
 *
 * Unlike the other reduction functions in this file, this version does not respect the
 * Gpu::launchRegion flag. If AMReX is built with GPU support, this reduction will always be
 * done on the device.
 *
 * \tparam RD an amrex::ReduceData type
 * \tparam PC the ParticleContainer type
 * \tparam F a function object
 * \tparam ReduceOps a ReduceOps type
 *
 * \param pc the ParticleContainer to operate on
 * \param lev_min the minimum level to include
 * \param lev_max the maximum level to include
 * \param f a callable that operates on a single particle, see below for example forms.
 * \param reduce_ops specifies the reduction operations for each tuple element
 *
 * Example usage:
 * \code{.cpp}
 *    using PType = typename PC::ParticleType;
 *    amrex::ReduceOps<ReduceOpSum, ReduceOpMin, ReduceOpMax> reduce_ops;
 *    auto r = amrex::ParticleReduce<ReduceData<amrex::Real, amrex::Real,int>> (
 *                 pc, [=] AMREX_GPU_DEVICE (const PType& p) noexcept
 *                               -> amrex::GpuTuple<amrex::Real,amrex::Real,int>
 *             {
 *                 const amrex::Real a = p.rdata(1);
 *                 const amrex::Real b = p.rdata(2);
 *                 const int c = p.idata(1);
 *                 return {a, b, c};
 *             }, reduce_ops);
 *
 *    using SPType  = typename PC::SuperParticleType;
 *    amrex::ReduceOps<ReduceOpSum, ReduceOpMin, ReduceOpMax> reduce_ops;
 *    auto r = amrex::ParticleReduce<ReduceData<amrex::Real, amrex::Real,int>> (
 *                 pc, [=] AMREX_GPU_DEVICE (const SPType& p) noexcept
 *                               -> amrex::GpuTuple<amrex::Real,amrex::Real,int>
 *             {
 *                 const amrex::Real a = p.rdata(1);
 *                 const amrex::Real b = p.rdata(2);
 *                 const int c = p.idata(1);
 *                 return {a, b, c};
 *             }, reduce_ops);
 *
 *    using ConstPTDType = typename PC::ConstPTDType;
 *    amrex::ReduceOps<ReduceOpSum, ReduceOpMin, ReduceOpMax> reduce_ops;
 *    auto r = amrex::ParticleReduce<ReduceData<amrex::Real, amrex::Real,int>> (
 *                 pc, [=] AMREX_GPU_DEVICE (const ConstPTDType& ptd, const int i) noexcept
 *                               -> amrex::GpuTuple<amrex::Real,amrex::Real,int>
 *             {
 *                 const amrex::Real a = ptd.rdata(1)[i];
 *                 const amrex::Real b = ptd.rdata(2)[i];
 *                 const int c = ptd.idata(1)[i];
 *                 return {a, b, c};
 *             }, reduce_ops);
 * \endcode
 */
template <class RD, class PC, class F, class ReduceOps>
requires (IsParticleContainer<PC>::value)
typename RD::Type
ParticleReduce (PC const& pc, int lev_min, int lev_max, F const& f, ReduceOps& reduce_ops)
{
    RD reduce_data(reduce_ops);
    for (int lev = lev_min; lev <= lev_max; ++lev) {
        const auto& plev = pc.GetParticles(lev);
        Vector<std::pair<int, int> > grid_tile_ids;
        Vector<const typename PC::ParticleTileType*> ptile_ptrs;
        for (auto& kv : plev)
        {
            grid_tile_ids.push_back(kv.first);
            ptile_ptrs.push_back(&(kv.second));
        }

        // We avoid ParIter here to allow reductions after grids change but prior to calling Redistribute()
#if !defined(AMREX_USE_GPU) && defined(AMREX_USE_OMP)
#pragma omp parallel for
#endif
        for (int pmap_it = 0; pmap_it < std::ssize(ptile_ptrs); ++pmap_it)
        {
            const auto& tile = plev.at(grid_tile_ids[pmap_it]);
            const auto np = tile.numParticles();
            const auto& ptd = tile.getConstParticleTileData();
            reduce_ops.eval(np, reduce_data,
                            [=] AMREX_GPU_DEVICE (const int i) noexcept
                            {
                                return particle_detail::call_f(f, ptd, i);
                            });
        }
    }
    return reduce_data.value(reduce_ops);
}
}
#endif
