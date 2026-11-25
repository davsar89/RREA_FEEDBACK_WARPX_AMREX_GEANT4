#ifndef RREA_KINETIC_ENVIRONMENT_H
#define RREA_KINETIC_ENVIRONMENT_H
#include "rrea/RreaAltitudeProfile.H"
#include "rrea/RreaKineticFieldView.H"
#include "rrea/RreaElectronCreation.H"
#include <cstdint>
namespace rrea::warpx {
struct RreaFieldSample {
    amrex::Real er_v_per_m = amrex::Real(0.0);
    amrex::Real ez_v_per_m = amrex::Real(0.0);
    amrex::Real btheta_t = amrex::Real(0.0);
};
// Air density along z relative to the transport tables' reference density:
// the altitude profile over that reference where a profile is loaded, the
// deck's scalar ratio (already table-relative) otherwise.
struct TransportDensityView {
    rrea::RreaAltitudeProfileView profile;
    amrex::Real scalar_ratio=1, reference_density=1, altitude_at_z0=0;
    bool profile_enabled=false;
    amrex::Real RatioAtZ(amrex::Real z) const {
        if(!profile_enabled)return scalar_ratio;
        if(!(reference_density>0))rrea::KineticFail("RREA transport reference density invalid");
        return profile.Interpolate(altitude_at_z0+z)/reference_density;
    }
};
struct KineticEnvironment {
    rrea::RreaKineticFieldView field;
    TransportDensityView density;
    rrea::KineticSpan<amrex::Real const> planes;
    std::uint64_t seed=0;
    amrex::Real low_cutoff=0, moller_cutoff=0, photon_cutoff=0;
    bool planes_enabled=false;
    bool electron_creation_enabled=false;
    std::uint64_t RngSeed() const {return seed;}
    amrex::Real LowEnergyCutoffEv() const {return low_cutoff;}
    amrex::Real HardMollerSecondaryThresholdEv() const {return moller_cutoff;}
    amrex::Real PhotonCutoffEv() const {return photon_cutoff;}
    bool CdPlaneDiagnosticsEnabled() const {return planes_enabled;}
    auto const& CdPlaneZ() const {return planes;}
    amrex::Real TransportDensityRatioAtZ(amrex::Real z) const {
        return density.RatioAtZ(z);
    }
    RreaFieldSample GatherFieldRZ(double r,double z) const {
        if(!field.field.er || !field.field.ez || !field.field.btheta)
            rrea::KineticFail("RREA kinetic field gather has no initialized field");
        double er,ez,bt;
        field.Gather(r,z,er,ez,bt);
        return {er,ez,bt};
    }
};
}
#endif
