#ifndef RREA_FIELD_INITIALIZER_H
#define RREA_FIELD_INITIALIZER_H

#include "rrea/RreaAltitudeProfile.H"
#include "rrea/RreaChargePockets.H"

#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>

namespace rrea {

struct FieldInitializerConfig {
    double ez_acceleration_v_per_m = 0.0;
    double acceleration_z_max_m = 0.0;
    bool use_altitude_profile = false;
    double profile_altitude_msl_at_z0_m = 0.0;
    double profile_phi_integration_step_m = 1.0;
    // Radial taper of the background field: full strength for r <= start,
    // quintic-smoothstep to zero at r >= end.  Applied at the potential
    // level (phi_bg(r,z) = phi_ref + f(r)*(phi_z(z) - phi_ref)) so the
    // background stays curl-free.
    // Taper is active iff 0 <= start < end; the -1 defaults disable it.
    double taper_r_start_m = -1.0;
    double taper_r_end_m = -1.0;
    RreaAltitudeProfile ez_altitude_profile;
    // Non-empty: phi is the Gaussian charge-pocket potential
    // (RreaChargePockets.H, centres in domain z) instead of the profile.
    std::vector<ChargePocket> charge_pockets;

    bool TaperActive() const noexcept
    {
        return taper_r_start_m >= 0.0 && taper_r_end_m > taper_r_start_m;
    }
};

class RreaFieldInitializer {
public:
    static void InitializePhi(
        amrex::MultiFab& phi,
        amrex::Geometry const& geom,
        FieldInitializerConfig const& config);
};

}  // namespace rrea

#endif
