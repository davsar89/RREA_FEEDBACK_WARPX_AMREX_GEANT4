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

// Physical RZ cell volume of radial cell index i; rz_shell_volume owns the
// formula.
inline amrex::Real cell_volume_rz(amrex::Geometry const& geom, int i)
{
    auto const dx = geom.CellSizeArray();
    double const r_inner = cell_index_origin(geom)[0] + static_cast<double>(i) * dx[0];
    return static_cast<amrex::Real>(
        rz_shell_volume(r_inner, r_inner + dx[0], dx[1]));
}

// Extent of the conduction current over the domain: the sigma|Ez|-weighted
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
    amrex::Geometry const& geom)
{
    // The sigma|Ez| weight and its r^2, z, z^2 moments over the valid cells.
    auto const dx = geom.CellSizeArray();
    auto const plo = cell_index_origin(geom);
    amrex::Real sums[4] = {};
    for (amrex::MFIter mfi(ez, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const ez_arr = ez.const_array(mfi);
        auto const sigma_arr = sigma.const_array(mfi);
        amrex::LoopOnCpu(mfi.tilebox(), [&](int i, int j, int k) noexcept {
            amrex::Real const r = plo[0] + (i + amrex::Real(0.5)) * dx[0];
            amrex::Real const z = plo[1] + (j + amrex::Real(0.5)) * dx[1];
            amrex::Real const w = amrex::max(sigma_arr(i, j, k), amrex::Real(0.0))
                * std::abs(ez_arr(i, j, k)) * cell_volume_rz(geom, i);
            sums[0] += w;
            sums[1] += w * r * r;
            sums[2] += w * z;
            sums[3] += w * z * z;
        });
    }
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
