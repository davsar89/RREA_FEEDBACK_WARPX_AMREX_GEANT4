#ifndef RREA_REDUCED_OBSERVABLES_H
#define RREA_REDUCED_OBSERVABLES_H

// Field-based reduced-CSV observables: the pure MultiFab -> struct
// reductions behind the quoted numbers (field_fraction_*, en_td_accel_*,
// fluid_current_* columns).  Header-inline so the standalone
// rrea_reduced_observables_smoke can pin each against analytic fields
// without linking the WarpX overlay; the coupling's AppendReducedDiagnostics
// is a consumer, not an owner.  Everything here is collective (batched
// allreduces); summation order may differ between CPU and GPU.

#include "rrea/RreaConstants.H"

#include <AMReX_Array4.H>
#include <AMReX_Geometry.H>
#include <AMReX_GpuAtomic.H>
#include <AMReX_Reduce.H>
#include <AMReX_MFParallelFor.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_REAL.H>
#include <AMReX_Vector.H>

#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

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
AMREX_GPU_HOST_DEVICE inline amrex::Real cell_volume_rz(amrex::GeometryData const& geom, int i, int j)
{
    amrex::ignore_unused(j);
    double const dr = geom.CellSize(0);
    double const r_inner = geom.ProbLo(0) + (i - geom.Domain().smallEnd(0)) * dr;
#if (AMREX_SPACEDIM >= 2)
    double const dz = geom.CellSize(1);
#else
    double const dz = 1.0;
#endif
    return static_cast<amrex::Real>(rz_shell_volume(r_inner, r_inner + dr, dz));
}

inline amrex::Real cell_volume_rz(amrex::Geometry const& geom, int i, int j)
{
    return cell_volume_rz(geom.data(), i, j);
}

// Raw density sums retain the valid-box extent; physical integrals exclude
// the inert row on nodal-tagged coupling grids. Units are n, particles and C.
struct FluidCensus {
    std::array<amrex::Real, 4> sums{}, integrals{}; // electrons, positive/negative ions, charge
    amrex::Real max_ne = 0.0, max_sigma = 0.0, min_tau = 0.0;
};

inline FluidCensus fluid_census_rz(
    amrex::MultiFab const& ne, amrex::MultiFab const& np, amrex::MultiFab const& nn,
    amrex::MultiFab const& rho, amrex::MultiFab const& sigma, amrex::MultiFab const& tau,
    amrex::Geometry const& geom)
{
    auto const es = ne.const_arrays(), ps = np.const_arrays(), ns = nn.const_arrays();
    auto const charges = rho.const_arrays(), sigmas = sigma.const_arrays(), taus = tau.const_arrays();
    auto const geometry = geom.data();
    using Real = amrex::Real;
    using Sum = amrex::ReduceOpSum;
    amrex::ReduceOps<Sum, Sum, Sum, Sum, Sum, Sum, Sum, Sum,
        amrex::ReduceOpMax, amrex::ReduceOpMax, amrex::ReduceOpMin> op;
    amrex::ReduceData<Real, Real, Real, Real, Real, Real, Real, Real, Real, Real, Real> data(op);
    using Tuple = decltype(data)::Type;
    op.eval(ne, amrex::IntVect(0), data,
        [=] AMREX_GPU_DEVICE(int box, int i, int j, int k) noexcept -> Tuple {
            Real const volume = geometry.Domain().contains(amrex::IntVect(AMREX_D_DECL(i,j,k)))
                ? cell_volume_rz(geometry, i, j) : 0.0;
            Real const e = es[box](i,j,k), p = ps[box](i,j,k), n = ns[box](i,j,k), q = charges[box](i,j,k);
            return {e, p, n, q, e*volume, p*volume, n*volume, q*volume,
                e, sigmas[box](i,j,k), taus[box](i,j,k)};
        });
    auto values = amrex::tupleToArray(data.value());
    amrex::ParallelDescriptor::ReduceRealSum(values.data(), 8);
    amrex::ParallelDescriptor::ReduceRealMax(values.data()+8, 2);
    amrex::ParallelDescriptor::ReduceRealMin(values[10]);
    return {{values[0], values[1], values[2], values[3]},
        {values[4], values[5], values[6], values[7]}, values[8], values[9], values[10]};
}

// Field-fraction statistics of |Ez_realized| / |Ez_imposed| over the
// imposed-field (acceleration) region: how much of the driving field
// survives screening -- mean/min/p10/max, the volume fraction below one
// half, and the region's mean |E| (reduced-CSV field_fraction_* columns).
// p10 is the volume-weighted 10th percentile from a 512-bin linear
// histogram over the realized span, reported as the geometric bin center.
struct AccelerationFieldMetrics {
    amrex::Real mean_fraction = amrex::Real(0.0);
    amrex::Real min_fraction = std::numeric_limits<amrex::Real>::infinity();
    amrex::Real p10_fraction = amrex::Real(0.0);
    amrex::Real max_fraction = amrex::Real(0.0);
    amrex::Real fraction_below_half = amrex::Real(0.0);
    amrex::Real volume_m3 = amrex::Real(0.0);
    amrex::Real mean_abs_e_v_per_m = amrex::Real(0.0);
};

inline AccelerationFieldMetrics acceleration_field_metrics_rz(
    amrex::MultiFab const& ez, amrex::Geometry const& geom, amrex::Real e0_abs,
    amrex::Real z_min_m, amrex::Real z_max_m, amrex::Real r_max_m)
{
    AccelerationFieldMetrics metrics;
    if (e0_abs <= 0.0) return metrics;
    auto const dx = geom.CellSizeArray();
    auto const plo = cell_index_origin(geom);
    auto const geometry = geom.data();
    auto const fields = ez.const_arrays();
    using Real = amrex::Real;
    using Sum = amrex::ReduceOpSum;
    amrex::ReduceOps<Sum, Sum, Sum, Sum, amrex::ReduceOpMin, amrex::ReduceOpMax> op;
    amrex::ReduceData<Real, Real, Real, Real, Real, Real> data(op);
    using Tuple = decltype(data)::Type;
    op.eval(ez, amrex::IntVect(0), data,
        [=] AMREX_GPU_DEVICE(int box, int i, int j, int k) noexcept -> Tuple {
#if (AMREX_SPACEDIM >= 2)
            Real const z = plo[1] + (j + Real(0.5)) * dx[1];
#else
            Real const z = 0.0;
#endif
            Real const r = plo[0] + (i + Real(0.5)) * dx[0];
            if (z < z_min_m || z > z_max_m || r > r_max_m)
                return {0, 0, 0, 0, std::numeric_limits<Real>::max(), 0};
            Real const volume = cell_volume_rz(geometry, i, j);
            Real const absolute = std::abs(fields[box](i,j,k));
            Real const fraction = absolute / e0_abs;
            return {fraction*volume, volume, absolute*volume,
                fraction < 0.5 ? volume : 0.0, fraction, fraction};
        });
    auto values = amrex::tupleToArray(data.value());
    amrex::ParallelDescriptor::ReduceRealSum(values.data(), 4);
    amrex::ParallelDescriptor::ReduceRealMin(values[4]);
    amrex::ParallelDescriptor::ReduceRealMax(values[5]);
    metrics.volume_m3 = values[1];
    metrics.min_fraction = values[4];
    metrics.max_fraction = std::max(values[5], Real(0.0));
    if (!(metrics.volume_m3 > 0.0)) { metrics.min_fraction = 0.0; return metrics; }
    metrics.mean_fraction = values[0] / values[1];
    metrics.mean_abs_e_v_per_m = values[2] / values[1];
    metrics.fraction_below_half = values[3] / values[1];
    metrics.p10_fraction = metrics.min_fraction;
    if (metrics.max_fraction <= metrics.min_fraction) return metrics;

    // This second pass needs the global range from the first reduction.
    constexpr int bins = 512;
    GpuVector<Real> histogram(bins, 0.0);
    auto* hist = histogram.data();
    Real const minimum = metrics.min_fraction;
    Real const span = metrics.max_fraction - minimum;
    amrex::ParallelFor(ez, amrex::IntVect(0),
        [=] AMREX_GPU_DEVICE(int box, int i, int j, int k) noexcept {
#if (AMREX_SPACEDIM >= 2)
            Real const z = plo[1] + (j + Real(0.5)) * dx[1];
#else
            Real const z = 0.0;
#endif
            Real const r = plo[0] + (i + Real(0.5)) * dx[0];
            if (z < z_min_m || z > z_max_m || r > r_max_m) return;
            Real const fraction = std::abs(fields[box](i,j,k)) / e0_abs;
            int bin = static_cast<int>((fraction-minimum) / span * bins);
            bin = std::max(0, std::min(bins-1, bin));
            amrex::Gpu::Atomic::Add(hist+bin, cell_volume_rz(geometry, i, j));
        });
    GpuSynchronize();
    amrex::ParallelDescriptor::ReduceRealSum(hist, bins);
    Real cumulative = 0.0;
    metrics.p10_fraction = metrics.max_fraction;
    for (int bin = 0; bin < bins; ++bin) {
        cumulative += histogram[bin];
        if (cumulative >= Real(0.10) * metrics.volume_m3) {
            metrics.p10_fraction = minimum + (bin + Real(0.5)) * span / bins;
            break;
        }
    }
    return metrics;
}

// Weighted mean of |Ez|/E0 over the region (weight clamped non-negative);
// fraction is NaN when the weight integral vanishes -- consumers fail
// CLOSED on a missing weighting, never open to an unweighted field.
struct WeightedFieldMetric {
    amrex::Real fraction = std::numeric_limits<amrex::Real>::quiet_NaN();
    amrex::Real weight_integral = amrex::Real(0.0);
};

inline std::array<WeightedFieldMetric, 5> weighted_field_fractions_rz(
    amrex::MultiFab const& ez, amrex::MultiFab const& weight,
    amrex::Geometry const& geom, amrex::Real e0_abs,
    amrex::Real z_min_m, amrex::Real z_max_m, amrex::GpuArray<amrex::Real, 5> radii)
{
    std::array<WeightedFieldMetric, 5> metrics;
    if (e0_abs <= 0.0) return metrics;
    auto const dx = geom.CellSizeArray();
    auto const plo = cell_index_origin(geom);
    auto const geometry = geom.data();
    auto const fields = ez.const_arrays();
    auto const weights = weight.const_arrays();
    using Real = amrex::Real;
    using Sum = amrex::ReduceOpSum;
    amrex::ReduceOps<Sum, Sum, Sum, Sum, Sum, Sum, Sum, Sum, Sum, Sum> op;
    amrex::ReduceData<Real, Real, Real, Real, Real, Real, Real, Real, Real, Real> data(op);
    using Tuple = decltype(data)::Type;
    op.eval(ez, amrex::IntVect(0), data,
        [=] AMREX_GPU_DEVICE(int box, int i, int j, int k) noexcept -> Tuple {
#if (AMREX_SPACEDIM >= 2)
            Real const z = plo[1] + (j + Real(0.5)) * dx[1];
#else
            Real const z = 0.0;
#endif
            Real const r = plo[0] + (i + Real(0.5)) * dx[0];
            Real sums[10] = {};
            if (z >= z_min_m && z <= z_max_m) {
                Real const w = std::max(weights[box](i,j,k), Real(0.0))
                    * cell_volume_rz(geometry, i, j);
                Real const weighted = w * std::abs(fields[box](i,j,k)) / e0_abs;
                for (int n = 0; n < 5; ++n) if (r <= radii[n]) {
                    sums[2*n] = weighted; sums[2*n+1] = w;
                }
            }
            return {sums[0], sums[1], sums[2], sums[3], sums[4],
                    sums[5], sums[6], sums[7], sums[8], sums[9]};
        });
    auto sums = amrex::tupleToArray(data.value());
    amrex::ParallelDescriptor::ReduceRealSum(sums.data(), 10);
    for (int n = 0; n < 5; ++n) {
        metrics[n].weight_integral = sums[2*n+1];
        if (sums[2*n+1] > 0.0) metrics[n].fraction = sums[2*n] / sums[2*n+1];
    }
    return metrics;
}

inline WeightedFieldMetric weighted_field_fraction_rz(
    amrex::MultiFab const& ez, amrex::MultiFab const& weight, amrex::Geometry const& geom,
    amrex::Real e0_abs, amrex::Real z_min_m, amrex::Real z_max_m, amrex::Real r_max_m)
{
    return weighted_field_fractions_rz(ez, weight, geom, e0_abs, z_min_m, z_max_m,
        {r_max_m, r_max_m, r_max_m, r_max_m, r_max_m})[0];
}

// Realized reduced-field E/N = |E|*1e21/(chi*N0) distribution over the
// acceleration region. The complete
// |E| = hypot(Er, Ez) and the Loschmidt-relative mobility density ratio, on
// fixed log-spaced bins (160 over 0.03-300 Td) so the percentiles are
// deterministic and reduce in one batched allreduce; percentiles report the
// geometric bin center clamped into the realized span.  Three weight
// channels answer three different questions -- where the VOLUME sits, where
// the existing LOW-ENERGY ELECTRONS sit, and where the next plasma is being
// CREATED -- which separate widely during a collapsing avalanche; no single
// weighting is "the" operating E/N.  The 3/30 Td markers are the de Urquijo
// dry-air certified range: these columns are what decide (and later audit)
// the en_table closure's range policy on the real production state
// (en_td_accel_* reduced-CSV columns).
struct EnTdRegionMetrics {
    static constexpr int bins = 160;
    static constexpr amrex::Real bin_lo_td = amrex::Real(0.03);
    static constexpr amrex::Real bin_hi_td = amrex::Real(300.0);
    amrex::Real min_en_td = std::numeric_limits<amrex::Real>::quiet_NaN();
    amrex::Real max_en_td = std::numeric_limits<amrex::Real>::quiet_NaN();
    // Channels: 0 = volume, 1 = ne_low-weighted, 2 = ionization-source
    // weighted.  Percentiles are NaN when a channel has zero total weight.
    std::array<std::array<amrex::Real, 3>, 3> p10_p50_p90{};
    std::array<amrex::Real, 3> weighted_mean_en_td{};
    amrex::Real vol_frac_below_3td = std::numeric_limits<amrex::Real>::quiet_NaN();
    amrex::Real vol_frac_above_30td = std::numeric_limits<amrex::Real>::quiet_NaN();
    amrex::Real ne_frac_below_3td = std::numeric_limits<amrex::Real>::quiet_NaN();
};

inline EnTdRegionMetrics en_td_region_metrics_rz(
    amrex::MultiFab const& er,
    amrex::MultiFab const& ez,
    amrex::MultiFab const* density_ratio,
    amrex::Real scalar_density_ratio,
    amrex::MultiFab const& ne_low,
    amrex::MultiFab const& s_low,
    amrex::Geometry const& geom,
    amrex::Real z_min_m,
    amrex::Real z_max_m,
    amrex::Real r_max_m)
{
    EnTdRegionMetrics metrics;
    constexpr int bins = EnTdRegionMetrics::bins;
    constexpr int channels = 3;
    double const log_lo =
        std::log(static_cast<double>(EnTdRegionMetrics::bin_lo_td));
    double const inv_log_width = static_cast<double>(bins)
        / (std::log(static_cast<double>(EnTdRegionMetrics::bin_hi_td))
           - log_lo);
    using Real = amrex::Real;
    using Sum = amrex::ReduceOpSum;
    amrex::ReduceOps<amrex::ReduceOpMax, amrex::ReduceOpMax, Sum, Sum, Sum, Sum, Sum, Sum> op;
    amrex::ReduceData<Real, Real, Real, Real, Real, Real, Real, Real> data(op);
    using Tuple = decltype(data)::Type;
    auto const dx = geom.CellSizeArray();
    auto const plo = cell_index_origin(geom);
    auto const geometry = geom.data();
    auto const ers = er.const_arrays(), ezs = ez.const_arrays();
    auto const electrons = ne_low.const_arrays(), sources = s_low.const_arrays();
    auto const densities = density_ratio ? density_ratio->const_arrays() : decltype(ezs){};
    bool const has_density = density_ratio != nullptr;
    GpuVector<Real> histogram(channels * bins, 0.0);
    auto* hist = histogram.data();
    op.eval(ez, amrex::IntVect(0), data,
        [=] AMREX_GPU_DEVICE(int box, int i, int j, int k) noexcept -> Tuple {
            Tuple const empty{-std::numeric_limits<Real>::max(), 0, 0, 0, 0, 0, 0, 0};
#if (AMREX_SPACEDIM >= 2)
            Real const z = plo[1] + (j + Real(0.5)) * dx[1];
#else
            Real const z = 0.0;
#endif
            Real const r = plo[0] + (i + Real(0.5)) * dx[0];
            if (z < z_min_m || z > z_max_m || r > r_max_m) return empty;
            double const chi = has_density ? densities[box](i,j,k) : scalar_density_ratio;
            if (!(chi > 0.0) || !std::isfinite(chi)) return empty;
            double const e_mag = std::hypot(ers[box](i,j,k), ezs[box](i,j,k));
            double const en_td = e_mag * 1.0e21 / (chi * rrea::n_loschmidt_m3);
            if (!std::isfinite(en_td)) return empty;
            Real const volume = cell_volume_rz(geometry, i, j);
            Real const weight[channels] = {volume,
                std::max(electrons[box](i,j,k), Real(0.0)) * volume,
                std::max(sources[box](i,j,k), Real(0.0)) * volume};
            int bin = en_td > 0.0 ? static_cast<int>((std::log(en_td)-log_lo)*inv_log_width) : 0;
            bin = std::max(0, std::min(bins-1, bin));
            for (int channel = 0; channel < channels; ++channel)
                amrex::Gpu::Atomic::Add(hist + channel*bins + bin, weight[channel]);
            return {-en_td, en_td, en_td < 3.0 ? weight[0] : 0.0,
                en_td > 30.0 ? weight[0] : 0.0, en_td < 3.0 ? weight[1] : 0.0,
                weight[0]*en_td, weight[1]*en_td, weight[2]*en_td};
        });
    auto totals = amrex::tupleToArray(data.value());
    amrex::ParallelDescriptor::ReduceRealMax(totals.data(), 2);
    // The reduction has synchronized the histogram writes; only compact results reach the host.
    constexpr std::size_t extras = channels * bins;
    std::vector<Real> sums(histogram.begin(), histogram.end());
    sums.insert(sums.end(), totals.begin()+2, totals.end());
    amrex::ParallelDescriptor::ReduceRealSum(sums.data(), static_cast<int>(sums.size()));
    sums.push_back(totals[0]); sums.push_back(totals[1]);
    if (static_cast<double>(sums[extras + 7]) <= 0.0
        && -static_cast<double>(sums[extras + 6])
            >= std::numeric_limits<double>::max()) {
        return metrics;  // empty region on every rank
    }
    metrics.min_en_td = -sums[extras + 6];
    metrics.max_en_td = sums[extras + 7];
    for (int channel = 0; channel < channels; ++channel) {
        amrex::Real total = amrex::Real(0.0);
        for (int bin = 0; bin < bins; ++bin) {
            total += sums[static_cast<std::size_t>(channel * bins + bin)];
        }
        if (!(total > amrex::Real(0.0))) {
            metrics.weighted_mean_en_td[static_cast<std::size_t>(channel)] =
                std::numeric_limits<amrex::Real>::quiet_NaN();
            metrics.p10_p50_p90[static_cast<std::size_t>(channel)] = {
                std::numeric_limits<amrex::Real>::quiet_NaN(),
                std::numeric_limits<amrex::Real>::quiet_NaN(),
                std::numeric_limits<amrex::Real>::quiet_NaN()};
            continue;
        }
        metrics.weighted_mean_en_td[static_cast<std::size_t>(channel)] =
            sums[extras + 3 + static_cast<std::size_t>(channel)] / total;
        std::array<amrex::Real, 3> const quantiles = {
            amrex::Real(0.10), amrex::Real(0.50), amrex::Real(0.90)};
        for (std::size_t q = 0; q < quantiles.size(); ++q) {
            amrex::Real const target = quantiles[q] * total;
            amrex::Real cumulative = amrex::Real(0.0);
            amrex::Real value = metrics.max_en_td;
            for (int bin = 0; bin < bins; ++bin) {
                cumulative +=
                    sums[static_cast<std::size_t>(channel * bins + bin)];
                if (cumulative >= target) {
                    value = static_cast<amrex::Real>(std::exp(
                        log_lo
                        + (static_cast<double>(bin) + 0.5) / inv_log_width));
                    break;
                }
            }
            // Clamp the geometric bin center into the exact realized span so
            // the edge bins' catch-all role cannot report an E/N outside it.
            value = std::max(
                metrics.min_en_td, std::min(metrics.max_en_td, value));
            metrics.p10_p50_p90[static_cast<std::size_t>(channel)]
                   [q] = value;
        }
    }
    amrex::Real const vol_total = [&sums]() {
        amrex::Real total = amrex::Real(0.0);
        for (int bin = 0; bin < bins; ++bin) {
            total += sums[static_cast<std::size_t>(bin)];
        }
        return total;
    }();
    amrex::Real const ne_total = [&sums]() {
        amrex::Real total = amrex::Real(0.0);
        for (int bin = 0; bin < bins; ++bin) {
            total += sums[static_cast<std::size_t>(bins + bin)];
        }
        return total;
    }();
    if (vol_total > amrex::Real(0.0)) {
        metrics.vol_frac_below_3td = sums[extras + 0] / vol_total;
        metrics.vol_frac_above_30td = sums[extras + 1] / vol_total;
    }
    if (ne_total > amrex::Real(0.0)) {
        metrics.ne_frac_below_3td = sums[extras + 2] / ne_total;
    }
    return metrics;
}

// sigma|Ez|-weighted conduction-current statistics over the region: mean
// sigma|E| and signed sigma Ez (A/m^2), the axial current proxy
// I = <sigma Ez> V / L_z, the predicted ambient |E| decay rate
// -<sigma|E|>/eps0, and the sigma|Ez|-weighted spatial moments needed to size
// the conduction-current source independently of the energetic beam. Raw sums
// in the loop are finalized to rms after the allreduce.
struct OhmicDischargeMetrics {
    amrex::Real mean_sigma_abs_e_A_per_m2 = amrex::Real(0.0);
    amrex::Real mean_sigma_ez_A_per_m2 = amrex::Real(0.0);
    amrex::Real current_proxy_A = amrex::Real(0.0);
    amrex::Real predicted_abs_e_decay_v_m_s = amrex::Real(0.0);
    amrex::Real volume_m3 = amrex::Real(0.0);
    amrex::Real sigma_e_weight = amrex::Real(0.0);
    amrex::Real sigma_e_r2 = amrex::Real(0.0);
    amrex::Real sigma_e_z = amrex::Real(0.0);
    amrex::Real sigma_e_z2 = amrex::Real(0.0);
    amrex::Real fluid_current_rms_r_m = amrex::Real(0.0);
    amrex::Real fluid_current_rms_z_m = amrex::Real(0.0);
};

inline OhmicDischargeMetrics ohmic_discharge_metrics_rz(
    amrex::MultiFab const& ez, amrex::MultiFab const& sigma, amrex::Geometry const& geom,
    amrex::Real z_min_m, amrex::Real z_max_m, amrex::Real r_max_m)
{
    OhmicDischargeMetrics metrics;
    auto const dx = geom.CellSizeArray();
    auto const plo = cell_index_origin(geom);
    auto const geometry = geom.data();
    auto const fields = ez.const_arrays();
    auto const conductivities = sigma.const_arrays();
    amrex::Real const z_length = std::max(z_max_m-z_min_m, amrex::Real(0.0));
    using Real = amrex::Real;
    using Sum = amrex::ReduceOpSum;
    amrex::ReduceOps<Sum, Sum, Sum, Sum, Sum, Sum> op;
    amrex::ReduceData<Real, Real, Real, Real, Real, Real> data(op);
    using Tuple = decltype(data)::Type;
    op.eval(ez, amrex::IntVect(0), data,
        [=] AMREX_GPU_DEVICE(int box, int i, int j, int k) noexcept -> Tuple {
#if (AMREX_SPACEDIM >= 2)
            Real const z = plo[1] + (j + Real(0.5)) * dx[1];
#else
            Real const z = 0.0;
#endif
            Real const r = plo[0] + (i + Real(0.5)) * dx[0];
            if (z < z_min_m || z > z_max_m || r > r_max_m) return {0, 0, 0, 0, 0, 0};
            Real const volume = cell_volume_rz(geometry, i, j);
            Real const conductivity = std::max(conductivities[box](i,j,k), Real(0.0));
            Real const field = fields[box](i,j,k);
            Real const w = conductivity * std::abs(field) * volume;
            return {w, conductivity*field*volume, volume, w*r*r, w*z, w*z*z};
        });
    auto sums = amrex::tupleToArray(data.value());
    amrex::ParallelDescriptor::ReduceRealSum(sums.data(), 6);
    metrics.mean_sigma_abs_e_A_per_m2 = metrics.sigma_e_weight = sums[0];
    metrics.mean_sigma_ez_A_per_m2 = sums[1]; metrics.volume_m3 = sums[2];
    metrics.sigma_e_r2 = sums[3]; metrics.sigma_e_z = sums[4]; metrics.sigma_e_z2 = sums[5];
    if (metrics.sigma_e_weight > amrex::Real(0.0)) {
        metrics.fluid_current_rms_r_m =
            std::sqrt(metrics.sigma_e_r2 / metrics.sigma_e_weight);
        amrex::Real const mean_z = metrics.sigma_e_z / metrics.sigma_e_weight;
        metrics.fluid_current_rms_z_m = std::sqrt(amrex::max(
            metrics.sigma_e_z2 / metrics.sigma_e_weight - mean_z * mean_z,
            amrex::Real(0.0)));
    }
    if (metrics.volume_m3 > amrex::Real(0.0)) {
        metrics.mean_sigma_abs_e_A_per_m2 /= metrics.volume_m3;
        metrics.mean_sigma_ez_A_per_m2 /= metrics.volume_m3;
        metrics.predicted_abs_e_decay_v_m_s =
            -metrics.mean_sigma_abs_e_A_per_m2 / static_cast<amrex::Real>(rrea::eps0);
        if (z_length > amrex::Real(0.0)) {
            metrics.current_proxy_A =
                metrics.mean_sigma_ez_A_per_m2 * metrics.volume_m3 / z_length;
        }
    }
    return metrics;
}

}  // namespace rrea

#endif
