#ifndef RREA_EVENT_ACCUMULATOR_H
#define RREA_EVENT_ACCUMULATOR_H

#include <AMReX_Box.H>
#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_MultiFab.H>
#include <AMReX_Vector.H>

#include "rrea/RreaConstants.H"

#include <cstdint>
#include <memory>
#include <vector>

namespace rrea {

// RZ shell volume of radial cell i: the single source of truth for the
// accumulator's normalization and its smoke.
// The r < 0 clamp covers the axis guard cell.
[[nodiscard]] AMREX_GPU_HOST_DEVICE inline double RreaRzShellCellVolume(
    double r_problo, double dr, double dz, int i, int radial_domain_lo) noexcept
{
    double const r_outer =
        r_problo + (static_cast<double>(i - radial_domain_lo) + 1.0) * dr;
    double const r_inner_raw =
        r_problo + static_cast<double>(i - radial_domain_lo) * dr;
    double const r_inner = r_inner_raw < 0.0 ? 0.0 : r_inner_raw;
    return pi * (r_outer * r_outer - r_inner * r_inner) * dz;
}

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

    // The three source-rate fields feed the fluid every step.  The event-count
    // and energy-loss fields are diagnostic-only and can skip their expensive
    // MPI/normalization passes between diagnostic writes.  Ghost filling stays
    // independently controllable; the production caller currently keeps it on
    // for the three physics fields to preserve the accepted halo semantics.
    void NormalizeAndSync(
        int lev,
        double dt_s,
        bool normalize_diagnostic_fields = true,
        bool fill_boundaries = true);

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

    // offrank_event_deposit_fix (EM/fluid review 2026-07, hardened 2026-07-10):
    // rank-LOCAL counters of order-1 recipient-cell contributions that missed
    // every local valid box.
    // ghost = landed in a grow cell and was routed to the owner by the
    // SumBoundary in NormalizeAndSync; clamp-counter = beyond even the grown
    // boxes and DEFERRED for exact collective routing to the true owning cell
    // in FlushDeferredOffboxDeposits (deposits are never clamped into a wrong
    // local cell any more; the counter keeps its checkpoint slot and name).
    std::uint64_t OffrankGhostDepositCount() const noexcept
    {
        return m_offrank_ghost_deposit_count;
    }
    std::uint64_t OffrankClampCount() const noexcept
    {
        return m_offrank_clamp_count;
    }
    void RestoreOffrankDepositCounts(
        std::uint64_t ghost_count,
        std::uint64_t clamp_count) noexcept
    {
        m_offrank_ghost_deposit_count = ghost_count;
        m_offrank_clamp_count = clamp_count;
    }

private:
    struct LocalFabRoute {
        int global_index;
        amrex::Box valid_box;
        amrex::Box grown_box;
    };

    // Deposits landing beyond every local grown box are deferred and routed
    // exactly to the owning cell during NormalizeAndSync; entries are sorted
    // into one deterministic global order first so the per-cell summation
    // order is identical across ranks and layouts.
    struct DeferredOffboxDeposit {
        int field_id;
        int i;
        int j;
        double value;
    };

    void AddToField(
        int lev,
        int field_id,
        amrex::MultiFab& field,
        double r_m,
        double z_m,
        double value);
    void AddToRecipientCell(
        int lev,
        int field_id,
        amrex::MultiFab& field,
        int i,
        int j,
        double value);
    amrex::MultiFab& FieldById(int lev, int field_id);
    void FlushDeferredOffboxDeposits(int lev);

    amrex::Vector<RreaEventAccumulatorLevelBinding> m_levels;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_s_low_electron;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_s_positive_ion;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_s_direct_negative_ion;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_ionization_event_count;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_energy_loss_density_ev_m3;
    // All event fields share one immutable BoxArray and DistributionMap.
    // Preserve MFIter's local routing order without reconstructing it for
    // every shape-function recipient.
    amrex::Vector<std::vector<LocalFabRoute>> m_local_fab_routes;
    amrex::Vector<std::vector<DeferredOffboxDeposit>> m_deferred_offbox;
    std::uint64_t m_offrank_ghost_deposit_count = 0;
    std::uint64_t m_offrank_clamp_count = 0;
};

}  // namespace rrea

#endif
