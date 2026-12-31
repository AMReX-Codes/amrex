#ifndef OTHER_LIBRARY_H_
#define OTHER_LIBRARY_H_

#include <AMReX_Particle.H>
#include <AMReX_ParticleTile.H>
#include <AMReX_ParticleTileRT.H>

// The library is compiled with hidden symbols. Only export its functions.
#if defined(__GNUC__) && !defined(_WIN32)
#   define OTHER_LIBRARY_EXPORT __attribute__((visibility("default")))
#else
#   define OTHER_LIBRARY_EXPORT
#endif

using AoSParticleType = amrex::Particle<2,1>;
using SoAParticleType = amrex::SoAParticle<4,1>;
using RTSoAParticleType = amrex::RTSoAParticle<amrex::ParticleReal,int>;

//! Calls ParticleType::NextID in a different library than the caller's
namespace other_library
{
    OTHER_LIBRARY_EXPORT amrex::Long nextIDAoS ();
    OTHER_LIBRARY_EXPORT amrex::Long nextIDSoA ();
    OTHER_LIBRARY_EXPORT amrex::Long nextIDRTSoA ();

    OTHER_LIBRARY_EXPORT void nextIDAoS (amrex::Long nextid);
    OTHER_LIBRARY_EXPORT void nextIDSoA (amrex::Long nextid);
    OTHER_LIBRARY_EXPORT void nextIDRTSoA (amrex::Long nextid);
}

#endif
