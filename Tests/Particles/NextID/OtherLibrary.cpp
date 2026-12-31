#include "OtherLibrary.H"

namespace other_library
{
    amrex::Long nextIDAoS () { return AoSParticleType::NextID(); }
    amrex::Long nextIDSoA () { return SoAParticleType::NextID(); }
    amrex::Long nextIDRTSoA () { return RTSoAParticleType::NextID(); }

    void nextIDAoS (amrex::Long nextid) { AoSParticleType::NextID(nextid); }
    void nextIDSoA (amrex::Long nextid) { SoAParticleType::NextID(nextid); }
    void nextIDRTSoA (amrex::Long nextid) { RTSoAParticleType::NextID(nextid); }
}
