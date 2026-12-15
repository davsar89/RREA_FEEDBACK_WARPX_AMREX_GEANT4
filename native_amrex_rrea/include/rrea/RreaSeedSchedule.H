#ifndef RREA_SEED_SCHEDULE_H
#define RREA_SEED_SCHEDULE_H

#include <AMReX_REAL.H>

#include "rrea/RreaConstants.H"
#include "rrea/RreaKineticSupport.H"
#include <AMReX_Vector.H>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>

// Seed events from the schedule CSV (time, position, energy, direction,
// weight), and the momentum of every injected or created particle.

namespace rrea {

// u = gamma beta c = c sqrt(gamma^2 - 1), gamma = 1 + T / (m_e c^2).
// Pinned by u(rest/4) == 3c/4 and the inverse algebra.
[[nodiscard]] inline amrex::Real RreaElectronProperVelocityFromKineticEv(
    amrex::Real kinetic_energy_eV) noexcept
{
    constexpr amrex::Real electron_rest_energy_eV = amrex::Real(rrea::me_c2_eV);
    constexpr amrex::Real c_m_per_s = amrex::Real(rrea::c_m_per_s);
    if (kinetic_energy_eV <= amrex::Real(0.0)) {
        return amrex::Real(0.0);
    }
    amrex::Real const gamma =
        amrex::Real(1.0) + kinetic_energy_eV / electron_rest_energy_eV;
    return c_m_per_s
        * std::sqrt(std::max(
            gamma * gamma - amrex::Real(1.0), amrex::Real(0.0)));
}

struct RreaSeedMomentum {
    amrex::Real ux = 0.0;
    amrex::Real uy = 0.0;
    amrex::Real uz = 0.0;
};

// Momentum of a particle of energy energy_eV along (ux, uy, uz), whose
// magnitude is ignored: the proper velocity u(K) of an electron or positron
// of kinetic energy K, or p = E dir in the eV momentum convention of the
// photon species.  A zero direction means +z.
[[nodiscard]] inline RreaSeedMomentum RreaMomentumAlong(
    amrex::Real ux,
    amrex::Real uy,
    amrex::Real uz,
    amrex::Real energy_eV,
    bool photon) noexcept
{
    amrex::Real const norm = std::sqrt(ux * ux + uy * uy + uz * uz);
    amrex::Real const magnitude = photon ? energy_eV
        : RreaElectronProperVelocityFromKineticEv(energy_eV);
    if (!(norm > amrex::Real(0.0))) {
        return {amrex::Real(0.0), amrex::Real(0.0), magnitude};
    }
    if (photon) {
        amrex::Real const scale = magnitude / norm;
        return {ux * scale, uy * scale, uz * scale};
    }
    return {magnitude * ux / norm, magnitude * uy / norm, magnitude * uz / norm};
}

// One schedule event against the step window [begin, end): before begin it is
// stale (missed -- skip and advance the cursor), at or beyond end it belongs to
// a later step, otherwise it injects at begin and flies the whole step: up to
// dt early (c dt = 0.75 m at 2.5 ns), once per seed.  Exact timing would hand
// it to the transient FIFO at birth fraction (t - begin)/dt.
enum class RreaSeedWindowClass { SkipStale, Inject, BeyondWindow };

[[nodiscard]] inline RreaSeedWindowClass RreaSeedEventWindowClass(
    amrex::Real event_time_s,
    amrex::Real window_begin_s,
    amrex::Real window_end_s) noexcept
{
    if (event_time_s < window_begin_s) {
        return RreaSeedWindowClass::SkipStale;
    }
    if (event_time_s >= window_end_s) {
        return RreaSeedWindowClass::BeyondWindow;
    }
    return RreaSeedWindowClass::Inject;
}

// Seed species ids carried by the optional species_id CSV column (absent
// means electron).  Positrons share the electron rest mass, so the proper
// velocity and momentum primitives above apply to both; for a photon
// kinetic_energy_eV is its energy.
constexpr int RreaSeedSpeciesElectron = 1;
constexpr int RreaSeedSpeciesPositron = 2;
constexpr int RreaSeedSpeciesPhoton = 3;

struct RreaSeedEvent {
    int macro_index = -1;
    int species_id = RreaSeedSpeciesElectron;
    amrex::Real time_s = 0.0;
    amrex::Real x_m = 0.0;
    amrex::Real y_m = 0.0;
    amrex::Real z_m = 0.0;
    amrex::Real kinetic_energy_eV = 0.0;
    amrex::Real ux = 0.0;
    amrex::Real uy = 0.0;
    amrex::Real uz = 0.0;
    amrex::Real weight_real_electrons = 0.0;
};

class RreaSeedSchedule {
public:
    void Load(std::string const& path, std::string const& case_id);
    void ValidateProduction(
        amrex::Real electron_min_energy_eV,
        amrex::Real electron_max_energy_eV,
        amrex::Real radial_min_m,
        amrex::Real radial_max_m,
        amrex::Real axial_min_m,
        amrex::Real axial_max_m) const;

    [[nodiscard]] bool MatchesInjection(std::size_t cursor, amrex::Real weight,
                                        amrex::Real time_s) const;
    [[nodiscard]] bool Empty() const noexcept;
    [[nodiscard]] std::size_t Size() const noexcept;
    [[nodiscard]] RreaSeedEvent const& Event(std::size_t index) const;

private:
    amrex::Vector<RreaSeedEvent> m_events;
};

}  // namespace rrea

#endif
