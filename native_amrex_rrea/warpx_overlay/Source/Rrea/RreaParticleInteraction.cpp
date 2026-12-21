#include "RreaTransportStep.H"

#include <ablastr/profiler/ProfilerWrapper.H>

namespace rrea::warpx {

void ApplyParticleTransport(
    WarpX& warpx,
    RreaWarpXCoupling& coupling,
    rrea::RreaInteractionTables const& tables,
    RreaParticleInteractionConfig const& config,
    int step,
    amrex::Real dt_s)
{
    RequireHybridManagedMemory();
    TransportStep ctx{warpx, coupling, tables, config, step, dt_s, warpx.Geom(0)};
    // Keep nested MFIter permission active across every transport phase.
    ScopedMultipleMFIters allow_nested_mesh_access;
    { ABLASTR_PROFILE("RreaParticleInteraction::ElectronTransport"); ctx.ApplyElectronTransport(); }
    { ABLASTR_PROFILE("RreaParticleInteraction::PhotonTransport"); ctx.ApplyPhotonTransport(); }
    { ABLASTR_PROFILE("RreaParticleInteraction::PositronTransport"); ctx.ApplyPositronTransport(); }
    ctx.DrainAndCommitSecondaries();
}

}  // namespace rrea::warpx
