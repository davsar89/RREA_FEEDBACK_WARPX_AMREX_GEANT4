#ifndef GOURBIN_LOW_ENERGY_FLUID_STATE_H
#define GOURBIN_LOW_ENERGY_FLUID_STATE_H

#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>

#include <memory>

namespace gourbin {

struct LowEnergyFluidConfig {
    double electron_mobility_m2_per_vs = 0.1;
    double positive_ion_mobility_m2_per_vs = 2.0e-4;
    double negative_ion_mobility_m2_per_vs = 2.0e-4;
    double attachment_frequency_s = 2.0e6;
    double recombination_coefficient_m3_per_s = 0.0;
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
    void UpdateFromIonizationSource(double dt, LowEnergyFluidConfig const& config);
    void ComputeConductivity(LowEnergyFluidConfig const& config);
    void ComputeFluidChargeDensity();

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
};

}  // namespace gourbin

#endif
