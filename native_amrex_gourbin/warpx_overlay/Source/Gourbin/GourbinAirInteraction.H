#ifndef WARPX_GOURBIN_AIR_INTERACTION_H
#define WARPX_GOURBIN_AIR_INTERACTION_H

#include "GourbinParticleInteraction.H"

#include <AMReX_REAL.H>

class WarpX;

namespace gourbin::warpx {

class GourbinWarpXCoupling;

struct GourbinAirInteractionConfig {
    amrex::Real low_energy_cutoff_eV = 1000.0;
    amrex::Real photon_cutoff_eV = 1000.0;
    bool debug_fixed_ionization_source = false;
    amrex::Real fixed_ionization_source_weight = 0.0;
    amrex::Real fixed_ionization_secondary_eV = 0.0;
    amrex::Real fixed_ionization_loss_eV = 34.0;
    GourbinParticleInteractionConfig particle_interaction;
};

class GourbinAirInteraction {
public:
    explicit GourbinAirInteraction(GourbinAirInteractionConfig config);

    void Apply(
        WarpX& warpx,
        GourbinWarpXCoupling& coupling,
        int step,
        amrex::Real time_s,
        amrex::Real dt_s);

private:
    GourbinAirInteractionConfig m_config;
    GourbinParticleInteraction m_particle_interaction;
};

}  // namespace gourbin::warpx

#endif
