#ifndef RREA_EVENT_ACCUMULATOR_H
#define RREA_EVENT_ACCUMULATOR_H

#include <AMReX_Array4.H>
#include <AMReX_Box.H>
#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_MultiFab.H>
#include <AMReX_Vector.H>

#include "rrea/RreaConstants.H"

#include <array>
#include <cstdint>
#include <vector>

namespace rrea {

// RZ shell volume of radial cell i, in the accumulator's index convention
// (index radial_domain_lo sits at r_problo).  rz_shell_volume owns the
// formula.
[[nodiscard]] AMREX_GPU_HOST_DEVICE inline double RreaRzShellCellVolume(
    double r_problo, double dr, double dz, int i, int radial_domain_lo) noexcept
{
    double const r_inner =
        r_problo + static_cast<double>(i - radial_domain_lo) * dr;
    return rz_shell_volume(r_inner, r_inner + dr, dz);
}

// Material source rates of one step for the fluid, S = sum_k w_k / (V dt),
// for low-energy electrons and positive ions: each event weight w_k is
// deposited with the WarpX order-1 cell-centred shape (cic_axis) and
// normalised by the RZ shell volume V of its cell.
class RreaEventAccumulator {
public:
    RreaEventAccumulator(
        amrex::Geometry const& geom,
        amrex::BoxArray const& box_array,
        amrex::DistributionMapping const& distribution_map,
        int n_grow);

    void Reset();

    void AddLowElectronSource(double r_m, double z_m, double weight)
    {
        AddToField(0, r_m, z_m, weight);
    }
    void AddPositiveIonSource(double r_m, double z_m, double weight)
    {
        AddToField(1, r_m, z_m, weight);
    }
    void AddIonizationPair(double r_m, double z_m, double weight)
    {
        AddToField(-1, r_m, z_m, weight);
    }

    // Routes off-box deposits to their owners and divides by cell volume * dt.
    void NormalizeAndSync(double dt_s);

    amrex::MultiFab const& LowElectronSourceRate() const { return m_fields[0]; }
    amrex::MultiFab const& PositiveIonSourceRate() const { return m_fields[1]; }

    // Rank-local counters for order-1 contributions missing every valid box,
    // the smoke's witness of which route a deposit took.
    // ghost = landed in a grow cell and was routed to the owner by the
    // SumBoundary in NormalizeAndSync; clamp-counter = beyond even the grown
    // boxes and deferred for collective routing to the true owning cell.
    std::uint64_t OffrankGhostDepositCount() const noexcept
    {
        return m_offrank_ghost_deposit_count;
    }
    std::uint64_t OffrankClampCount() const noexcept
    {
        return m_offrank_clamp_count;
    }

private:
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

    void AddToField(int field_id, double r_m, double z_m, double value);
    void AddToRecipientCell(int field_id, int i, int j, double value);
    void FlushDeferredOffboxDeposits();

    amrex::Geometry m_geom;
    // Indexed by field id: low-energy electron (0), positive ion (1).
    // Both share one immutable BoxArray and DistributionMap.
    std::array<amrex::MultiFab, 2> m_fields;
    // Cached host/managed views per local box for direct O(1) deposits.
    std::vector<std::array<amrex::Array4<amrex::Real>, 2>> m_box_arrays;
    int m_domain_ilo = 0;
    int m_domain_jlo = 0;
    int m_domain_nr = 0;
    // Per-domain-cell route index: >= 0 valid local box, <= -2 ghost box
    // encoded as -(box + 2), -1 deferred off-box.
    std::vector<std::int32_t> m_cell_route;
    std::vector<DeferredOffboxDeposit> m_deferred_offbox;
    std::uint64_t m_offrank_ghost_deposit_count = 0;
    std::uint64_t m_offrank_clamp_count = 0;
};

}  // namespace rrea

#endif
