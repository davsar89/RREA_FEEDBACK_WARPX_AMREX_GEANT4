#ifndef RREA_LOW_ENERGY_FLUID_STATE_H
#define RREA_LOW_ENERGY_FLUID_STATE_H

#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>

#include <memory>
#include <string>

namespace rrea {

struct LowEnergyFluidConfig {
    double electron_mobility_m2_per_vs = 0.1;
    double positive_ion_mobility_m2_per_vs = 2.0e-4;
    double negative_ion_mobility_m2_per_vs = 2.0e-4;
    bool ion_drift_enable = false;
    // conduction_charge_persistence_fix: low-energy electrons must advect so
    // the conduction (screening) charge accumulates in rho_fluid; the implicit
    // beta = eps0 + dt*sigma field solve alone is memoryless.  Enabled by
    // default because without it the self-consistent field never relaxes
    // cumulatively.
    bool electron_drift_enable = true;
    std::string electron_mobility_model = "absolute";
    double electron_reduced_mobility_stp_m2_per_vs = 0.05;
    std::string ion_mobility_model = "absolute";
    double positive_ion_reduced_mobility_stp_m2_per_vs = 1.4e-4;
    double negative_ion_reduced_mobility_stp_m2_per_vs = 1.9e-4;
    double ion_mobility_density_ratio_floor = 0.05;
    double ion_drift_cfl = 0.5;
    double transport_density_ratio = 1.0;
    double attachment_frequency_s = 2.0e6;
    // density_scaled_fluid_coefficients (EM/fluid review 2026-07): with
    // attachment_model = "density_scaled" the per-cell attachment frequency is
    //     nu(rho) = attachment_nu2_stp_s * rho + attachment_nu3_stp_s * rho^2
    // (two-body dissociative + three-body, both quoted at STP), replacing the
    // constant attachment_frequency_s.  "constant" keeps the legacy behavior
    // bit-exactly.
    std::string attachment_model = "constant";
    double attachment_nu2_stp_s = 0.0;
    double attachment_nu3_stp_s = 0.0;
    double recombination_coefficient_m3_per_s = 0.0;
};

struct LowEnergyIonDriftDiagnostics {
    double max_drift_speed_m_per_s = 0.0;
    double cfl_dt_s = 1.0e300;
    int substeps = 0;
    double positive_ion_center_r_m = 0.0;
    double positive_ion_center_z_m = 0.0;
    double positive_ion_initial_center_z_m = 0.0;
    double positive_ion_drift_z_m = 0.0;
    double negative_ion_center_r_m = 0.0;
    double negative_ion_center_z_m = 0.0;
    double density_ratio_at_positive_ion_center = 1.0;
    double mu_pos_at_positive_ion_center_m2_per_vs = 0.0;
};

class LowEnergyFluidState {
public:
    LowEnergyFluidState(
        amrex::BoxArray const& ba,
        amrex::DistributionMapping const& dm,
        int n_grow);

    amrex::MultiFab& LowElectronDensity() noexcept { return *m_ne_low; }
    amrex::MultiFab& PositiveIonDensity() noexcept { return *m_n_pos; }
    amrex::MultiFab& NegativeIonDensity() noexcept { return *m_n_neg; }
    amrex::MultiFab& LowElectronSourceRate() noexcept { return *m_s_low_electron; }
    amrex::MultiFab& PositiveIonSourceRate() noexcept { return *m_s_positive_ion; }
    amrex::MultiFab& DirectNegativeIonSourceRate() noexcept { return *m_s_direct_negative_ion; }
    amrex::MultiFab& IonizationSourceRate() noexcept { return *m_s_low_electron; }
    amrex::MultiFab& Conductivity() noexcept { return *m_sigma; }
    amrex::MultiFab& MaxwellTime() noexcept { return *m_tau_m; }
    amrex::MultiFab& FluidChargeDensity() noexcept { return *m_rho_fluid; }
    amrex::MultiFab const& LowElectronDensity() const noexcept { return *m_ne_low; }
    amrex::MultiFab const& PositiveIonDensity() const noexcept { return *m_n_pos; }
    amrex::MultiFab const& NegativeIonDensity() const noexcept { return *m_n_neg; }
    amrex::MultiFab const& LowElectronSourceRate() const noexcept { return *m_s_low_electron; }
    amrex::MultiFab const& PositiveIonSourceRate() const noexcept { return *m_s_positive_ion; }
    amrex::MultiFab const& DirectNegativeIonSourceRate() const noexcept { return *m_s_direct_negative_ion; }
    amrex::MultiFab const& IonizationSourceRate() const noexcept { return *m_s_low_electron; }
    amrex::MultiFab const& Conductivity() const noexcept { return *m_sigma; }
    amrex::MultiFab const& MaxwellTime() const noexcept { return *m_tau_m; }
    amrex::MultiFab const& FluidChargeDensity() const noexcept { return *m_rho_fluid; }

    void SetVal(double value);
    void UpdateFromIonizationSource(
        double dt,
        LowEnergyFluidConfig const& config,
        amrex::MultiFab const* density_ratio = nullptr);
    void UpdateIonDriftFiniteVolume(
        double dt,
        amrex::Geometry const& geom,
        amrex::MultiFab const& efield_x,
        amrex::MultiFab const& efield_z,
        LowEnergyFluidConfig const& config,
        amrex::MultiFab const* density_ratio = nullptr);
    void ComputeConductivity(
        LowEnergyFluidConfig const& config,
        amrex::MultiFab const* density_ratio = nullptr);
    void ComputeFluidChargeDensity();
    LowEnergyIonDriftDiagnostics const& LastIonDriftDiagnostics() const noexcept
    {
        return m_last_ion_drift;
    }

private:
    std::unique_ptr<amrex::MultiFab> m_ne_low;
    std::unique_ptr<amrex::MultiFab> m_n_pos;
    std::unique_ptr<amrex::MultiFab> m_n_neg;
    std::unique_ptr<amrex::MultiFab> m_s_low_electron;
    std::unique_ptr<amrex::MultiFab> m_s_positive_ion;
    std::unique_ptr<amrex::MultiFab> m_s_direct_negative_ion;
    std::unique_ptr<amrex::MultiFab> m_sigma;
    std::unique_ptr<amrex::MultiFab> m_tau_m;
    std::unique_ptr<amrex::MultiFab> m_rho_fluid;
    LowEnergyIonDriftDiagnostics m_last_ion_drift;
    bool m_positive_ion_initial_center_set = false;
    double m_positive_ion_initial_center_z_m = 0.0;
};

}  // namespace rrea

#endif
