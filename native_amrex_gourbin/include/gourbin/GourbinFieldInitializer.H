#ifndef GOURBIN_FIELD_INITIALIZER_H
#define GOURBIN_FIELD_INITIALIZER_H

#include "gourbin/GourbinAltitudeProfile.H"

#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>

namespace gourbin {

struct FieldInitializerConfig {
    double ez_acceleration_v_per_m = -400000.0;
    double acceleration_z_max_m = 400.0;
    bool use_altitude_profile = false;
    double profile_altitude_msl_at_z0_m = 9000.0;
    double profile_phi_integration_step_m = 5.0;
    GourbinAltitudeProfile ez_altitude_profile;
};

class GourbinFieldInitializer {
public:
    static void InitializeEz(
        amrex::MultiFab& ez,
        amrex::Geometry const& geom,
        FieldInitializerConfig const& config);

    static void InitializePhi(
        amrex::MultiFab& phi,
        amrex::Geometry const& geom,
        FieldInitializerConfig const& config);

    static void ComputeBackgroundChargeDensity(
        amrex::MultiFab& rho_background_c_per_m3,
        amrex::MultiFab const& phi_background,
        amrex::Geometry const& geom);

    static void InitializeZero(amrex::MultiFab& field);
};

}  // namespace gourbin

#endif
