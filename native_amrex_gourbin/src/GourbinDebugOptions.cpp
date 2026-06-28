#include "gourbin/GourbinDebugOptions.H"

#include <AMReX.H>
#include <AMReX_ParmParse.H>

#include <cmath>
#include <sstream>

namespace gourbin {

namespace {

void require_positive_finite(amrex::Real value, char const* name)
{
    if (!std::isfinite(static_cast<double>(value)) || value <= amrex::Real(0.0)) {
        std::ostringstream message;
        message << "gourbin." << name << " must be finite and positive";
        amrex::Abort(message.str());
    }
}

} // namespace

GourbinDebugTransportSensitivityOptions const& DebugTransportSensitivityOptions()
{
    static GourbinDebugTransportSensitivityOptions const options = []() {
        GourbinDebugTransportSensitivityOptions value;
        amrex::ParmParse pp("gourbin");
        pp.query("debug_transport_sensitivity_enable", value.enable);
        pp.query(
            "debug_scale_electron_collision_loss",
            value.electron_collision_loss);
        pp.query("debug_scale_hard_moller_mfp", value.hard_moller_mfp);
        pp.query(
            "debug_scale_hard_moller_energy_loss",
            value.hard_moller_energy_loss);
        pp.query(
            "debug_scale_electron_scattering_theta",
            value.electron_scattering_theta);
        pp.query("debug_scale_electron_wentzel_mfp", value.electron_wentzel_mfp);
        pp.query(
            "debug_scale_hard_moller_secondary_excess_energy",
            value.hard_moller_secondary_excess_energy);
        require_positive_finite(
            value.electron_collision_loss,
            "debug_scale_electron_collision_loss");
        require_positive_finite(
            value.hard_moller_mfp,
            "debug_scale_hard_moller_mfp");
        require_positive_finite(
            value.hard_moller_energy_loss,
            "debug_scale_hard_moller_energy_loss");
        require_positive_finite(
            value.electron_scattering_theta,
            "debug_scale_electron_scattering_theta");
        require_positive_finite(
            value.electron_wentzel_mfp,
            "debug_scale_electron_wentzel_mfp");
        require_positive_finite(
            value.hard_moller_secondary_excess_energy,
            "debug_scale_hard_moller_secondary_excess_energy");
        return value;
    }();
    return options;
}

amrex::Real DebugSensitivityScale(amrex::Real value)
{
    return DebugTransportSensitivityOptions().enable ? value : amrex::Real(1.0);
}

} // namespace gourbin
