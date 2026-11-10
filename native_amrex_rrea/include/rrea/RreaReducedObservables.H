#ifndef RREA_REDUCED_OBSERVABLES_H
#define RREA_REDUCED_OBSERVABLES_H

// Field-based reduced-CSV observables: the pure MultiFab -> struct
// reduction behind the fluid_current_* columns, and the RZ cell geometry the
// diagnostics share.  Header-inline so the standalone
// rrea_reduced_observables_smoke can pin it against analytic fields
// without linking the WarpX overlay; the coupling's AppendReducedDiagnostics
// is a consumer, not an owner.  Everything here is collective (batched
// allreduces) and deterministic.

#include "rrea/RreaConstants.H"

#include <AMReX_Array4.H>
#include <AMReX_Geometry.H>
#include <AMReX_MFIter.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_REAL.H>

#include <cmath>

namespace rrea {

// Index-space origin: ProbLo shifted so index i maps to
// plo + (i + 1/2) dx regardless of the domain's smallEnd.
inline auto cell_index_origin(amrex::Geometry const& geom)
{
    auto origin = geom.ProbLoArray();
    auto const dx = geom.CellSizeArray();
    auto const domain_lo = geom.Domain().smallEnd();
    for (int direction = 0; direction < AMREX_SPACEDIM; ++direction) {
        origin[direction] -=
            static_cast<amrex::Real>(domain_lo[direction]) * dx[direction];
    }
    return origin;
}

// Physical RZ cell volume for cell index (i, j); rz_shell_volume owns the
// formula.
inline amrex::Real cell_volume_rz(amrex::Geometry const& geom, int i, int j)
{
    amrex::ignore_unused(j);
    auto const dx = geom.CellSizeArray();
    double const r_inner = cell_index_origin(geom)[0] + static_cast<double>(i) * dx[0];
    return static_cast<amrex::Real>(
        rz_shell_volume(r_inner, r_inner + dx[0], dx[1]));
}

// The one region loop of these reductions: for every valid cell whose centre
// lies in z_min <= z <= z_max, r <= r_max, calls cell(i, j, k, r, z, volume)
// with the physical RZ volume.  box(mfi) runs once per box and returns that
// box's cell callable, so the callers bind their Array4 views once per box.
template <class BoxBody>
void for_each_region_cell_rz(
    amrex::MultiFab const& layout,
    amrex::Geometry const& geom,
    amrex::Real z_min_m,
    amrex::Real z_max_m,
    amrex::Real r_max_m,
    BoxBody&& box)
{
    auto const dx = geom.CellSizeArray();
    auto const plo = cell_index_origin(geom);
    for (amrex::MFIter mfi(layout, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto cell = box(mfi);
        amrex::LoopOnCpu(mfi.tilebox(), [&](int i, int j, int k) noexcept {
            amrex::Real const r =
                plo[0] + (static_cast<amrex::Real>(i) + amrex::Real(0.5)) * dx[0];
            amrex::Real const z =
                plo[1] + (static_cast<amrex::Real>(j) + amrex::Real(0.5)) * dx[1];
            if (z < z_min_m || z > z_max_m || r > r_max_m) {
                return;
            }
            cell(i, j, k, r, z, cell_volume_rz(geom, i, j));
        });
    }
}

// Extent of the conduction current over the region: the sigma|Ez|-weighted
// rms radius and rms axial spread about the centroid, which size the
// conduction-current source independently of the energetic beam.  (The
// moment itself comes from the Maxwell face current, MaxwellJzMomentProfile.)
struct OhmicDischargeMetrics {
    amrex::Real fluid_current_rms_r_m = amrex::Real(0.0);
    amrex::Real fluid_current_rms_z_m = amrex::Real(0.0);
};

inline OhmicDischargeMetrics ohmic_discharge_metrics_rz(
    amrex::MultiFab const& ez,
    amrex::MultiFab const& sigma,
    amrex::Geometry const& geom,
    amrex::Real z_min_m,
    amrex::Real z_max_m,
    amrex::Real r_max_m)
{
    // The sigma|Ez| weight and its r^2, z, z^2 moments.
    amrex::Real sums[4] = {};
    for_each_region_cell_rz(ez, geom, z_min_m, z_max_m, r_max_m,
        [&](amrex::MFIter const& mfi) {
            auto const ez_arr = ez.const_array(mfi);
            auto const sigma_arr = sigma.const_array(mfi);
            return [&, ez_arr, sigma_arr](int i, int j, int k, amrex::Real r,
                                          amrex::Real z, amrex::Real volume) {
                amrex::Real const w = amrex::max(sigma_arr(i, j, k), amrex::Real(0.0))
                    * std::abs(ez_arr(i, j, k)) * volume;
                sums[0] += w;
                sums[1] += w * r * r;
                sums[2] += w * z;
                sums[3] += w * z * z;
            };
        });
    amrex::ParallelDescriptor::ReduceRealSum(sums, 4);
    OhmicDischargeMetrics metrics;
    if (sums[0] > amrex::Real(0.0)) {
        metrics.fluid_current_rms_r_m = std::sqrt(sums[1] / sums[0]);
        amrex::Real const mean_z = sums[2] / sums[0];
        metrics.fluid_current_rms_z_m = std::sqrt(amrex::max(
            sums[3] / sums[0] - mean_z * mean_z, amrex::Real(0.0)));
    }
    return metrics;
}

}  // namespace rrea

#endif
