#include "OtherLibrary.H"

#include <AMReX.H>
#include <AMReX_Print.H>

using namespace amrex;

namespace {

/** Particles of the same type get unique ids, even if two libraries create them
 *
 * \tparam P particle type
 * \param other_next P::NextID() in the other library
 * \param other_set P::NextID(Long) in the other library
 */
template <typename P>
void testTwoLibraries (Long (*other_next)(), void (*other_set)(Long))
{
    // ids start at 1
    AMREX_ALWAYS_ASSERT(P::NextID() == 1);
    AMREX_ALWAYS_ASSERT(other_next() == 2);
    AMREX_ALWAYS_ASSERT(P::UnprotectedNextID() == 3);
    AMREX_ALWAYS_ASSERT(other_next() == 4);

    // set the counter, as after a restart
    P::NextID(1000);
    AMREX_ALWAYS_ASSERT(other_next() == 1000);
    other_set(2000);
    AMREX_ALWAYS_ASSERT(P::NextID() == 2000);
}

}

int main (int argc, char* argv[])
{
    amrex::Initialize(argc,argv);
    {
        testTwoLibraries<AoSParticleType>(other_library::nextIDAoS, other_library::nextIDAoS);
        testTwoLibraries<SoAParticleType>(other_library::nextIDSoA, other_library::nextIDSoA);
        testTwoLibraries<RTSoAParticleType>(other_library::nextIDRTSoA, other_library::nextIDRTSoA);

        // other particle types count separately
        AMREX_ALWAYS_ASSERT((Particle<1,2>::NextID() == 1));
        AMREX_ALWAYS_ASSERT((Particle<2,0>::NextID() == 1));
        AMREX_ALWAYS_ASSERT((SoAParticle<1,4>::NextID() == 1));
        AMREX_ALWAYS_ASSERT((SoAParticle<2,1>::NextID() == 1));

        amrex::Print() << "NextID test passed\n";
    }
    amrex::Finalize();
}
