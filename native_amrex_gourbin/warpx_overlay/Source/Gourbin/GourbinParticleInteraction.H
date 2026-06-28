#ifndef WARPX_GOURBIN_PARTICLE_INTERACTION_H
#define WARPX_GOURBIN_PARTICLE_INTERACTION_H

#include <AMReX_REAL.H>

#include <cstdint>
#include <string>

class WarpX;

namespace gourbin {
class GourbinInteractionTables;
}

namespace gourbin::warpx {

class GourbinWarpXCoupling;

struct GourbinParticleInteractionConfig {
    std::string test_mode = "none";
    amrex::Real density_ratio = 1.0;
    amrex::Real event_weight = 1.0e6;
    amrex::Real primary_energy_eV = 1.0e6;
    amrex::Real secondary_energy_eV = 2.0e3;
    amrex::Real photon_energy_eV = 1.0e5;
    amrex::Real max_optical_depth_per_substep = 0.05;
    amrex::Real table_energy_guard_fraction = 0.9;
    std::uint64_t max_subcycles = 256;
    bool strict_transport_guards = true;
    bool require_v4_final_physics = false;
    std::uint64_t rng_seed = 0;
};

class GourbinParticleInteraction {
public:
    explicit GourbinParticleInteraction(GourbinParticleInteractionConfig config);

    void Apply(
        WarpX& warpx,
        GourbinWarpXCoupling& coupling,
        gourbin::GourbinInteractionTables const& tables,
        int step,
        amrex::Real time_s,
        amrex::Real dt_s);

private:
    GourbinParticleInteractionConfig m_config;
};

}  // namespace gourbin::warpx

#endif
