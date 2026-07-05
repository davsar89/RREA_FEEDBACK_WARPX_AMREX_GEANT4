#pragma once

#include <AMReX_REAL.H>

namespace rrea {

struct RreaDebugTransportSensitivityOptions {
    bool enable = false;
    amrex::Real electron_collision_loss = amrex::Real(1.0);
    amrex::Real hard_moller_mfp = amrex::Real(1.0);
    amrex::Real hard_moller_energy_loss = amrex::Real(1.0);
    amrex::Real electron_scattering_theta = amrex::Real(1.0);
    amrex::Real electron_wentzel_mfp = amrex::Real(1.0);
    amrex::Real hard_moller_secondary_excess_energy = amrex::Real(1.0);
    // gs_debug_scale_wiring_fix (EM/fluid review 2026-07): isolation knob for
    // the soft (sub-kappa) radiative drag added by soft_radiative_drag_fix;
    // applies to electrons and positrons alike.
    amrex::Real soft_radiative_drag = amrex::Real(1.0);
};

[[nodiscard]] RreaDebugTransportSensitivityOptions const&
DebugTransportSensitivityOptions();

[[nodiscard]] amrex::Real DebugSensitivityScale(amrex::Real value);

} // namespace rrea
