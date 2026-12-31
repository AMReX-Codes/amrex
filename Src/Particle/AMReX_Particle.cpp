#include <AMReX_Particle.H>

#include <map>
#include <mutex>
#include <tuple>

namespace amrex::particle_detail {

Long& nextIDCounter (ParticleKind kind, int NReal, int NInt)
{
    // Function-local, because static members of the particle templates call this
    // during static initialization. References to std::map elements stay valid.
    static std::mutex counters_mutex;
    static std::map<std::tuple<ParticleKind,int,int>, Long> counters;

    std::scoped_lock const lock(counters_mutex);
    // particle ids start at 1
    return counters.try_emplace({kind, NReal, NInt}, 1).first->second;
}

}
