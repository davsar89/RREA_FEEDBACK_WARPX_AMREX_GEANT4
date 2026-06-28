#ifndef GOURBIN_EVENT_ACCUMULATOR_H
#define GOURBIN_EVENT_ACCUMULATOR_H

#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_Vector.H>

#include <memory>

namespace gourbin {

struct GourbinEventAccumulatorLevelBinding {
    amrex::Geometry geom;
    amrex::BoxArray box_array;
    amrex::DistributionMapping distribution_map;
};

class GourbinEventAccumulator {
public:
    GourbinEventAccumulator(
        amrex::Vector<GourbinEventAccumulatorLevelBinding> level_bindings,
        int n_grow);

    int FinestLevel() const noexcept;

    void Reset(int lev);
    void ResetAll();

    void AddLowElectronSource(int lev, double r_m, double z_m, double weight);
    void AddPositiveIonSource(int lev, double r_m, double z_m, double weight);
    void AddDirectNegativeIonSource(int lev, double r_m, double z_m, double weight);
    void AddIonizationDiagnostic(
        int lev,
        double r_m,
        double z_m,
        double weight,
        double energy_loss_eV);

    void NormalizeAndSync(int lev, double dt_s);
    void NormalizeAndSyncAll(double dt_s);

    amrex::MultiFab& LowElectronSourceRate(int lev);
    amrex::MultiFab& PositiveIonSourceRate(int lev);
    amrex::MultiFab& DirectNegativeIonSourceRate(int lev);
    amrex::MultiFab& IonizationEventCount(int lev);
    amrex::MultiFab& EnergyLossDensityEvPerM3(int lev);

    amrex::MultiFab const& LowElectronSourceRate(int lev) const;
    amrex::MultiFab const& PositiveIonSourceRate(int lev) const;
    amrex::MultiFab const& DirectNegativeIonSourceRate(int lev) const;
    amrex::MultiFab const& IonizationEventCount(int lev) const;
    amrex::MultiFab const& EnergyLossDensityEvPerM3(int lev) const;

private:
    void AddToField(int lev, amrex::MultiFab& field, double r_m, double z_m, double value);

    static double CellVolumeRZ(amrex::Geometry const& geom, int i, int j);

    amrex::Vector<GourbinEventAccumulatorLevelBinding> m_levels;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_s_low_electron;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_s_positive_ion;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_s_direct_negative_ion;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_ionization_event_count;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_energy_loss_density_ev_m3;
};

}  // namespace gourbin

#endif
