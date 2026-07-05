#ifndef RREA_EVENT_ACCUMULATOR_H
#define RREA_EVENT_ACCUMULATOR_H

#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>
#include <AMReX_Vector.H>

#include <cstdint>
#include <memory>

namespace rrea {

struct RreaEventAccumulatorLevelBinding {
    amrex::Geometry geom;
    amrex::BoxArray box_array;
    amrex::DistributionMapping distribution_map;
};

class RreaEventAccumulator {
public:
    RreaEventAccumulator(
        amrex::Vector<RreaEventAccumulatorLevelBinding> level_bindings,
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

    // offrank_event_deposit_fix (EM/fluid review 2026-07): rank-LOCAL counters
    // of deposits that missed every local valid box.  ghost = landed in a grow
    // cell and was routed to the owner by the SumBoundary in NormalizeAndSync;
    // clamp = outside even the grown boxes and clamped to the nearest local
    // valid cell (should stay 0 unless a deck exceeds the n_grow margin).
    std::uint64_t OffrankGhostDepositCount() const noexcept
    {
        return m_offrank_ghost_deposit_count;
    }
    std::uint64_t OffrankClampCount() const noexcept
    {
        return m_offrank_clamp_count;
    }

private:
    void AddToField(int lev, amrex::MultiFab& field, double r_m, double z_m, double value);

    static double CellVolumeRZ(amrex::Geometry const& geom, int i, int j);

    amrex::Vector<RreaEventAccumulatorLevelBinding> m_levels;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_s_low_electron;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_s_positive_ion;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_s_direct_negative_ion;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_ionization_event_count;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_energy_loss_density_ev_m3;
    std::uint64_t m_offrank_ghost_deposit_count = 0;
    std::uint64_t m_offrank_clamp_count = 0;
};

}  // namespace rrea

#endif
