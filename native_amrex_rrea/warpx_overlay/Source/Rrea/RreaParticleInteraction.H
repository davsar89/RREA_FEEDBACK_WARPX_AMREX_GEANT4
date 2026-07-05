#ifndef WARPX_RREA_PARTICLE_INTERACTION_H
#define WARPX_RREA_PARTICLE_INTERACTION_H

#include <AMReX_REAL.H>

#include <cstdint>
#include <string>

class WarpX;

namespace rrea {
class RreaInteractionTables;
}

namespace rrea::warpx {

class RreaWarpXCoupling;

struct RreaParticleInteractionConfig {
    std::string test_mode = "none";
    amrex::Real density_ratio = 1.0;
    amrex::Real event_weight = 1.0e6;
    amrex::Real primary_energy_eV = 1.0e6;
    amrex::Real secondary_energy_eV = 2.0e3;
    amrex::Real photon_energy_eV = 1.0e5;
    amrex::Real max_optical_depth_per_substep = 0.05;
    amrex::Real table_energy_guard_fraction = 0.9;
    amrex::Real debug_photon_feedback_rate_scale = 1.0;
    amrex::Real debug_bremsstrahlung_rate_scale = 1.0;
    amrex::Real debug_compton_channel_scale = 1.0;
    amrex::Real debug_photoelectric_channel_scale = 1.0;
    amrex::Real debug_pair_channel_scale = 1.0;
    amrex::Real debug_positron_bremsstrahlung_rate_scale = 1.0;
    std::uint64_t max_subcycles = 256;
    bool strict_transport_guards = true;
    bool debug_disable_photon_feedback = false;
    std::uint64_t rng_seed = 0;
    // photon_transport_fix_2026_07/photon_beam_validator: test-only monoenergetic
    // photon pencil-beam injector for the FIX-4A absorption-profile validator.
    // Disabled by default (macro count 0 -> no injection -> production decks are
    // byte-identical).  When enabled, photon_beam_macros identical +z photons are
    // injected into the photon-feedback loop at photon_beam_inject_step so the
    // normal transport machinery absorbs them; the spatial deposit profile then
    // reads out as exp(-(z-z0)/lambda).
    std::uint64_t photon_beam_macros = 0;
    amrex::Real photon_beam_energy_eV = 1.0e6;
    amrex::Real photon_beam_z0_m = 0.0;
    amrex::Real photon_beam_radius_m = 0.0;
    amrex::Real photon_beam_weight = 1.0;
    int photon_beam_inject_step = 0;
};

class RreaParticleInteraction {
public:
    explicit RreaParticleInteraction(RreaParticleInteractionConfig config);

    void Apply(
        WarpX& warpx,
        RreaWarpXCoupling& coupling,
        rrea::RreaInteractionTables const& tables,
        int step,
        amrex::Real time_s,
        amrex::Real dt_s);

private:
    // startup_worst_case_tau_guard (photon review 2026-07): the one-time
    // worst-case optical-depth check runs on the first production Apply,
    // where dt and the density profile are first known.
    bool m_startup_tau_check_done = false;
    RreaParticleInteractionConfig m_config;
};

}  // namespace rrea::warpx

#endif
