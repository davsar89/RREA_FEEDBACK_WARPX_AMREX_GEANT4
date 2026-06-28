#pragma once

#include <AMReX_REAL.H>

namespace gourbin {

struct GourbinDebugTransportSensitivityOptions {
    bool enable = false;
    amrex::Real electron_collision_loss = amrex::Real(1.0);
    amrex::Real hard_moller_mfp = amrex::Real(1.0);
    amrex::Real hard_moller_energy_loss = amrex::Real(1.0);
    amrex::Real electron_scattering_theta = amrex::Real(1.0);
    amrex::Real electron_wentzel_mfp = amrex::Real(1.0);
    amrex::Real hard_moller_secondary_excess_energy = amrex::Real(1.0);
};

[[nodiscard]] GourbinDebugTransportSensitivityOptions const&
DebugTransportSensitivityOptions();

[[nodiscard]] amrex::Real DebugSensitivityScale(amrex::Real value);

} // namespace gourbin
