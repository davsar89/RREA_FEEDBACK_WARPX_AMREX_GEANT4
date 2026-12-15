#include "RreaTransportStep.H"

#include <ablastr/profiler/ProfilerWrapper.H>

#include <utility>

namespace rrea::warpx {

RreaParticleInteraction::RreaParticleInteraction(
    RreaParticleInteractionConfig config)
    : m_config(std::move(config))
{}

void RreaParticleInteraction::Apply(
    WarpX& warpx,
    RreaWarpXCoupling& coupling,
    rrea::RreaInteractionTables const& tables,
    int step,
    amrex::Real time_s,
    amrex::Real dt_s)
{
    RequireHybridManagedMemory();
    TransportStep ctx{
        warpx, coupling, tables, m_config, step, time_s, dt_s, warpx.Geom(0)};
    // Keep nested MFIter permission active across every transport phase.
    ScopedMultipleMFIters allow_nested_mesh_access;
    { ABLASTR_PROFILE("RreaParticleInteraction::ElectronTransport"); ctx.ApplyElectronTransport(); }
    { ABLASTR_PROFILE("RreaParticleInteraction::PhotonTransport"); ctx.ApplyPhotonTransport(); }
    { ABLASTR_PROFILE("RreaParticleInteraction::PositronTransport"); ctx.ApplyPositronTransport(); }
    ctx.DrainAndCommitSecondaries();
}

}  // namespace rrea::warpx
