#ifndef WARPX_RREA_AIR_INTERACTION_H
#define WARPX_RREA_AIR_INTERACTION_H

#include "RreaParticleInteraction.H"

#include <AMReX_REAL.H>

class WarpX;

namespace rrea::warpx {

class RreaWarpXCoupling;

struct RreaAirInteractionConfig {
    amrex::Real low_energy_cutoff_eV = 1000.0;
    amrex::Real photon_cutoff_eV = 50000.0;
    bool debug_fixed_ionization_source = false;
    amrex::Real fixed_ionization_source_weight = 0.0;
    amrex::Real fixed_ionization_secondary_eV = 0.0;
    amrex::Real fixed_ionization_loss_eV = 34.0;
    RreaParticleInteractionConfig particle_interaction;
};

class RreaAirInteraction {
public:
    explicit RreaAirInteraction(RreaAirInteractionConfig config);

    void Apply(
        WarpX& warpx,
        RreaWarpXCoupling& coupling,
        int step,
        amrex::Real time_s,
        amrex::Real dt_s);

private:
    RreaAirInteractionConfig m_config;
    RreaParticleInteraction m_particle_interaction;
};

}  // namespace rrea::warpx

#endif
