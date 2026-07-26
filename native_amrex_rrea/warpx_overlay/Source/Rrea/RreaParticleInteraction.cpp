#include "RreaParticleInteraction.H"

#include "RreaChargedInterleave.H"

#include "RreaRng.H"
#include "RreaWarpXCoupling.H"

#include "rrea/RreaDebugOptions.H"
#include "rrea/RreaGaussLegendre8.H"
#include "rrea/RreaSeedSchedule.H"
#include "rrea/RreaInteractionTables.H"

#include "Particles/MultiParticleContainer.H"
#include "Particles/WarpXParticleContainer.H"
#include "WarpX.H"

#include <AMReX.H>
#include <AMReX_MFIter.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iterator>
#include <limits>
#include <sstream>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#ifdef AMREX_USE_OMP
#include <omp.h>
#endif

namespace rrea::warpx {

namespace {

static constexpr amrex::Real kElectronRestEnergyEv = kRreaElectronRestEnergyEv;
static constexpr amrex::Real kSpeedOfLightMPerS = kRreaSpeedOfLightMPerS;
// Charge-to-mass factor for the proper-velocity impulse: c^2 divided by the
// rest energy in eV, so E [V/m] times dt [s] yields a proper-velocity
// increment directly.  Sign is supplied by the caller's charge_sign.
static constexpr amrex::Real kChargeOverMassCPerKg =
    kSpeedOfLightMPerS * kSpeedOfLightMPerS / kElectronRestEnergyEv;

[[nodiscard]] bool transport_phase_trace_enabled() noexcept
{
    static bool const enabled = [] {
        char const* value = std::getenv("RREA_TRANSPORT_PHASE_TRACE");
        return value != nullptr && value[0] == '1' && value[1] == '\0';
    }();
    return enabled;
}

void trace_transport_phase(
    char const* phase,
    int step,
    amrex::Real time_s,
    std::size_t group_count)
{
    if (!transport_phase_trace_enabled()) {
        return;
    }
    amrex::AllPrint()
        << std::setprecision(17)
        << "RREA_TRANSPORT_PHASE"
        << " rank=" << amrex::ParallelDescriptor::MyProc()
        << " step=" << step
        << " time_s=" << time_s
        << " phase=" << phase
        << " groups=" << group_count
        << '\n';
}

struct PreviousRzComponentIndices {
    int r = -1;
    int z = -1;
    int theta = -1;
    int ux = -1;
    int uy = -1;
    int uz = -1;
};

PreviousRzComponentIndices require_previous_rz_components(
    WarpXParticleContainer& particles,
    std::string const& species_name)
{
    for (char const* component : {
             "rrea_prev_r", "rrea_prev_z", "rrea_prev_theta",
             "rrea_prev_ux", "rrea_prev_uy", "rrea_prev_uz"}) {
        if (!particles.HasRealComp(component)) {
            amrex::Abort(
                "RREA pre-boundary transport requires runtime component '"
                + std::string(component) + "' on species '" + species_name
                + "'; CaptureRreaPositionsBeforePush must run before WarpX::OneStep");
        }
    }
    return PreviousRzComponentIndices{
        particles.GetRealCompIndex("rrea_prev_r"),
        particles.GetRealCompIndex("rrea_prev_z"),
        particles.GetRealCompIndex("rrea_prev_theta"),
        particles.GetRealCompIndex("rrea_prev_ux"),
        particles.GetRealCompIndex("rrea_prev_uy"),
        particles.GetRealCompIndex("rrea_prev_uz")};
}

amrex::Real positive_or(amrex::Real value, amrex::Real fallback)
{
    return value > amrex::Real(0.0) ? value : fallback;
}

struct MaterialPathInterval {
    amrex::Real begin_fraction = 0.0;
    amrex::Real end_fraction = 0.0;
    amrex::Real length_m = 0.0;
    amrex::Real density_ratio = 1.0;
};

amrex::Real integrate_density_piece_m(
    RreaWarpXCoupling const& coupling,
    RreaTransportPathSegment const& path,
    RreaTransportPathPiece const& piece,
    amrex::Real begin_full_path_fraction,
    amrex::Real end_full_path_fraction,
    amrex::Real fallback_density_ratio)
{
    // Eight-point Gauss-Legendre integration on one periodic image.  Calling
    // this once per explicit seam piece avoids smearing an atmospheric/profile
    // discontinuity across the axial periodic boundary.
    amrex::Real const begin = amrex::max(
        piece.begin_fraction, begin_full_path_fraction);
    amrex::Real const end = amrex::min(
        piece.end_fraction, end_full_path_fraction);
    if (!(end > begin) || !(path.full_length_m > amrex::Real(0.0))) {
        return amrex::Real(0.0);
    }
    amrex::Real const density_fraction_integral =
        rrea::RreaGaussLegendre8Integrate<amrex::Real>(
            begin,
            end,
            [&](amrex::Real sample_fraction) {
                amrex::Real x = amrex::Real(0.0);
                amrex::Real y = amrex::Real(0.0);
                amrex::Real z = amrex::Real(0.0);
                path.PointAtPieceFraction(piece, sample_fraction, x, y, z);
                amrex::ignore_unused(x, y);
                return positive_or(
                    coupling.TransportDensityRatioAtZ(z), fallback_density_ratio);
            });
    return path.full_length_m * density_fraction_integral;
}

amrex::Real density_integrated_path_m(
    RreaWarpXCoupling const& coupling,
    RreaTransportPathSegment const& path,
    amrex::Real end_full_path_fraction,
    amrex::Real fallback_density_ratio)
{
    amrex::Real const fraction = amrex::max(
        path.in_domain_begin_fraction,
        amrex::min(path.in_domain_end_fraction, end_full_path_fraction));
    if (!(fraction > path.in_domain_begin_fraction)
        || !(path.full_length_m > amrex::Real(0.0))) {
        return amrex::Real(0.0);
    }
    amrex::Real integral_m = amrex::Real(0.0);
    for (auto const& piece : path.in_domain_pieces) {
        if (piece.begin_fraction >= fraction) {
            break;
        }
        integral_m += integrate_density_piece_m(
            coupling,
            path,
            piece,
            path.in_domain_begin_fraction,
            fraction,
            fallback_density_ratio);
    }
    return integral_m;
}

amrex::Real fraction_at_density_integrated_path_m(
    RreaWarpXCoupling const& coupling,
    RreaTransportPathSegment const& path,
    amrex::Real target_density_path_m,
    amrex::Real fallback_density_ratio)
{
    amrex::Real lo = path.in_domain_begin_fraction;
    amrex::Real hi = path.in_domain_end_fraction;
    for (int iteration = 0; iteration < 56; ++iteration) {
        amrex::Real const mid = amrex::Real(0.5) * (lo + hi);
        if (density_integrated_path_m(
                coupling, path, mid, fallback_density_ratio)
            < target_density_path_m) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    return amrex::Real(0.5) * (lo + hi);
}

std::vector<MaterialPathInterval> build_material_path_intervals(
    RreaWarpXCoupling const& coupling,
    RreaTransportPathSegment const& path,
    amrex::Real fallback_density_ratio)
{
    std::vector<MaterialPathInterval> intervals;
    intervals.reserve(path.in_domain_pieces.size());
    for (auto const& piece : path.in_domain_pieces) {
        if (!(piece.length_m > amrex::Real(0.0))) {
            continue;
        }
        amrex::Real const density_length_m = integrate_density_piece_m(
            coupling,
            path,
            piece,
            piece.begin_fraction,
            piece.end_fraction,
            fallback_density_ratio);
        MaterialPathInterval interval;
        interval.begin_fraction = piece.begin_fraction;
        interval.end_fraction = piece.end_fraction;
        interval.length_m = piece.length_m;
        interval.density_ratio = positive_or(
            density_length_m / piece.length_m,
            fallback_density_ratio);
        intervals.push_back(interval);
    }
    return intervals;
}

template <typename RatePerMetre>
amrex::Real integrate_material_rate(
    std::vector<MaterialPathInterval> const& intervals,
    RreaTransportPathSegment const& path,
    amrex::Real begin_fraction,
    amrex::Real end_fraction,
    RatePerMetre&& rate_per_metre)
{
    begin_fraction = amrex::max(path.in_domain_begin_fraction, begin_fraction);
    end_fraction = amrex::min(path.in_domain_end_fraction, end_fraction);
    if (!(end_fraction > begin_fraction)) {
        return amrex::Real(0.0);
    }
    amrex::Real integral = amrex::Real(0.0);
    for (auto const& interval : intervals) {
        amrex::Real const begin = amrex::max(begin_fraction, interval.begin_fraction);
        amrex::Real const end = amrex::min(end_fraction, interval.end_fraction);
        if (end > begin) {
            amrex::Real const length_m = path.full_length_m * (end - begin);
            amrex::Real const rate = rate_per_metre(interval.density_ratio);
            if (!std::isfinite(static_cast<double>(rate))
                || rate < amrex::Real(0.0)) {
                amrex::Abort("RREA material-path rate is negative or non-finite");
            }
            if (rate > amrex::Real(0.0)) {
                integral += length_m * rate;
            }
        }
    }
    return integral;
}

template <typename RatePerMetre>
amrex::Real fraction_at_material_optical_depth(
    std::vector<MaterialPathInterval> const& intervals,
    RreaTransportPathSegment const& path,
    amrex::Real begin_fraction,
    amrex::Real end_fraction,
    amrex::Real target_optical_depth,
    RatePerMetre&& rate_per_metre)
{
    begin_fraction = amrex::max(path.in_domain_begin_fraction, begin_fraction);
    end_fraction = amrex::min(path.in_domain_end_fraction, end_fraction);
    if (!std::isfinite(static_cast<double>(target_optical_depth))
        || target_optical_depth < amrex::Real(0.0)) {
        amrex::Abort("RREA sampled material optical depth is invalid");
    }
    amrex::Real target = target_optical_depth;
    for (auto const& interval : intervals) {
        amrex::Real const begin = amrex::max(begin_fraction, interval.begin_fraction);
        amrex::Real const end = amrex::min(end_fraction, interval.end_fraction);
        if (!(end > begin)) {
            continue;
        }
        amrex::Real const rate = rate_per_metre(interval.density_ratio);
        if (!std::isfinite(static_cast<double>(rate))
            || rate < amrex::Real(0.0)) {
            amrex::Abort("RREA material-path sampling rate is negative or non-finite");
        }
        if (!(rate > amrex::Real(0.0))) {
            continue;
        }
        amrex::Real const contribution = path.full_length_m * (end - begin) * rate;
        if (target <= contribution) {
            return begin + target / (path.full_length_m * rate);
        }
        target -= contribution;
    }
    return end_fraction;
}

amrex::Real probability_from_optical_depth(amrex::Real tau)
{
    if (!(tau > amrex::Real(0.0))) {
        return amrex::Real(0.0);
    }
    return amrex::min(amrex::Real(1.0), -std::expm1(-tau));
}

amrex::Real path_parallel_field_work_ev(
    RreaWarpXCoupling const& coupling,
    RreaTransportPathSegment const& path,
    amrex::Real charge_sign)
{
    if (!(path.full_length_m > amrex::Real(0.0))) {
        return amrex::Real(0.0);
    }
    amrex::Real const path_dir_x =
        (path.end_x_m - path.start_x_m) / path.full_length_m;
    amrex::Real const path_dir_y =
        (path.end_y_m - path.start_y_m) / path.full_length_m;
    amrex::Real const path_dir_z =
        (path.end_z_m - path.start_z_m) / path.full_length_m;
    amrex::Real work_eV = amrex::Real(0.0);
    for (auto const& piece : path.in_domain_pieces) {
        if (!(piece.end_fraction > piece.begin_fraction)) {
            continue;
        }
        // Integrate E dot dl with a fixed eight-point Gauss-Legendre rule on
        // every explicit clipped/periodic path piece.  This resolves
        // nonuniform fields without allowing a gather outside the physical
        // domain or smearing across a periodic seam.
        amrex::Real const piece_work_per_full_length =
            rrea::RreaGaussLegendre8Integrate<amrex::Real>(
                piece.begin_fraction,
                piece.end_fraction,
                [&](amrex::Real sample_fraction) {
                    amrex::Real x = amrex::Real(0.0);
                    amrex::Real y = amrex::Real(0.0);
                    amrex::Real z = amrex::Real(0.0);
                    path.PointAtPieceFraction(
                        piece, sample_fraction, x, y, z);
                    amrex::Real const r = std::hypot(x, y);
                    amrex::Real radial_path_dir = amrex::Real(0.0);
                    if (r > amrex::Real(0.0)) {
                        radial_path_dir = (path_dir_x * x + path_dir_y * y) / r;
                    }
                    RreaFieldSample const field = coupling.GatherFieldRZ(0, r, z);
                    amrex::Real const increment_per_m = RreaFieldWorkIncrementEv(
                        charge_sign,
                        field.er_v_per_m,
                        field.ez_v_per_m,
                        radial_path_dir,
                        path_dir_z,
                        amrex::Real(1.0));
                    if (!std::isfinite(static_cast<double>(increment_per_m))) {
                        amrex::Abort(
                            "RREA clipped charged field-work gather is non-finite");
                    }
                    return increment_per_m;
                });
        work_eV += path.full_length_m * piece_work_per_full_length;
    }
    return work_eV;
}

// dt_fix_2026_07: one Gauss-Legendre pass over a FULL-path fraction sub-range
// yielding both the scalar line-integral work (the sole energy authority of a
// substep field impulse) and the path-length-weighted average Cartesian field
// vector (which only rotates the running proper velocity).  Each GL node
// gathers the field exactly once for all four components.
struct PathFieldSubRange {
    amrex::Real work_eV = 0.0;
    amrex::Real avg_ex_v_per_m = 0.0;
    amrex::Real avg_ey_v_per_m = 0.0;
    amrex::Real avg_ez_v_per_m = 0.0;
    amrex::Real length_m = 0.0;
};

PathFieldSubRange path_field_work_and_average(
    RreaWarpXCoupling const& coupling,
    RreaTransportPathSegment const& path,
    amrex::Real charge_sign,
    amrex::Real begin_fraction,
    amrex::Real end_fraction)
{
    PathFieldSubRange result;
    if (!(path.full_length_m > amrex::Real(0.0))) {
        return result;
    }
    begin_fraction = amrex::max(path.in_domain_begin_fraction, begin_fraction);
    end_fraction = amrex::min(path.in_domain_end_fraction, end_fraction);
    if (!(end_fraction > begin_fraction)) {
        return result;
    }
    amrex::Real const path_dir_x =
        (path.end_x_m - path.start_x_m) / path.full_length_m;
    amrex::Real const path_dir_y =
        (path.end_y_m - path.start_y_m) / path.full_length_m;
    amrex::Real const path_dir_z =
        (path.end_z_m - path.start_z_m) / path.full_length_m;
    for (auto const& piece : path.in_domain_pieces) {
        amrex::Real const piece_begin =
            amrex::max(begin_fraction, piece.begin_fraction);
        amrex::Real const piece_end =
            amrex::min(end_fraction, piece.end_fraction);
        if (!(piece_end > piece_begin)) {
            continue;
        }
        auto const piece_integral =
            rrea::RreaGaussLegendre8IntegrateArray<amrex::Real, 4>(
                piece_begin,
                piece_end,
                [&](amrex::Real sample_fraction) {
                    amrex::Real x = amrex::Real(0.0);
                    amrex::Real y = amrex::Real(0.0);
                    amrex::Real z = amrex::Real(0.0);
                    path.PointAtPieceFraction(piece, sample_fraction, x, y, z);
                    amrex::Real const r = std::hypot(x, y);
                    amrex::Real radial_path_dir = amrex::Real(0.0);
                    amrex::Real radial_cos = amrex::Real(1.0);
                    amrex::Real radial_sin = amrex::Real(0.0);
                    if (r > amrex::Real(0.0)) {
                        radial_path_dir = (path_dir_x * x + path_dir_y * y) / r;
                        radial_cos = x / r;
                        radial_sin = y / r;
                    }
                    RreaFieldSample const field = coupling.GatherFieldRZ(0, r, z);
                    amrex::Real const work_per_m = RreaFieldWorkIncrementEv(
                        charge_sign,
                        field.er_v_per_m,
                        field.ez_v_per_m,
                        radial_path_dir,
                        path_dir_z,
                        amrex::Real(1.0));
                    if (!std::isfinite(static_cast<double>(work_per_m))
                        || !std::isfinite(
                            static_cast<double>(field.er_v_per_m))
                        || !std::isfinite(
                            static_cast<double>(field.ez_v_per_m))) {
                        amrex::Abort(
                            "RREA substep field-impulse gather is non-finite");
                    }
                    return std::array<amrex::Real, 4>{
                        work_per_m,
                        field.er_v_per_m * radial_cos,
                        field.er_v_per_m * radial_sin,
                        field.ez_v_per_m};
                });
        result.work_eV += path.full_length_m * piece_integral[0];
        result.avg_ex_v_per_m += path.full_length_m * piece_integral[1];
        result.avg_ey_v_per_m += path.full_length_m * piece_integral[2];
        result.avg_ez_v_per_m += path.full_length_m * piece_integral[3];
        result.length_m += path.full_length_m * (piece_end - piece_begin);
    }
    if (result.length_m > amrex::Real(0.0)) {
        result.avg_ex_v_per_m /= result.length_m;
        result.avg_ey_v_per_m /= result.length_m;
        result.avg_ez_v_per_m /= result.length_m;
    }
    return result;
}

// Substeps needed to keep `amount` at or below `per_substep` in each one, never
// fewer than one.  Shared by the electron, positron, and newborn charged paths,
// which each carried a byte-identical private copy.
std::uint64_t substep_driver_count(amrex::Real amount, amrex::Real per_substep)
{
    return static_cast<std::uint64_t>(
        amrex::max(amrex::Real(1.0), std::ceil(amount / per_substep)));
}

// Cartesian point plus cylindrical radius at a full-path fraction of one chord.
void point_and_radius_at_fraction(
    RreaTransportPathSegment const& path,
    amrex::Real path_fraction,
    amrex::Real& event_x,
    amrex::Real& event_y,
    amrex::Real& event_z,
    amrex::Real& event_r)
{
    path.PointAtFullPathFraction(path_fraction, event_x, event_y, event_z);
    event_r = std::hypot(event_x, event_y);
}

std::uint64_t selected_subcycles(
    amrex::Real max_tau,
    RreaParticleInteractionConfig const& config,
    bool& cap_violation)
{
    if (!RreaTransportSubcycleControlsValid(
            config, /*require_strict_guards=*/false)) {
        amrex::Abort(
            "RREA transport received invalid optical-depth subcycle controls");
    }
    amrex::Real const target = config.max_optical_depth_per_substep;
    std::uint64_t const requested = static_cast<std::uint64_t>(
        std::max(amrex::Real(1.0), std::ceil(max_tau / target)));
    std::uint64_t const cap = config.max_subcycles;
    cap_violation = requested > cap;
    return std::min(requested, cap);
}

template <typename RatePerMetre>
amrex::Real max_uniform_subcycle_material_tau(
    std::vector<MaterialPathInterval> const& intervals,
    RreaTransportPathSegment const& path,
    std::uint64_t subcycles,
    RatePerMetre const& rate_per_metre)
{
    if (subcycles == 0U) {
        amrex::Abort("RREA material subcycle integration received zero subcycles");
    }
    amrex::Real const span = path.in_domain_end_fraction
        - path.in_domain_begin_fraction;
    amrex::Real const denominator = static_cast<amrex::Real>(subcycles);
    amrex::Real maximum = amrex::Real(0.0);
    for (std::uint64_t index = 0; index < subcycles; ++index) {
        amrex::Real const begin = path.in_domain_begin_fraction
            + static_cast<amrex::Real>(index) / denominator * span;
        amrex::Real const end = path.in_domain_begin_fraction
            + static_cast<amrex::Real>(index + 1U) / denominator * span;
        maximum = amrex::max(
            maximum,
            integrate_material_rate(
                intervals, path, begin, end, rate_per_metre));
    }
    return maximum;
}

template <typename... RatePerMetre>
std::uint64_t selected_material_subcycles(
    amrex::Real max_total_tau,
    std::vector<MaterialPathInterval> const& intervals,
    RreaTransportPathSegment const& path,
    RreaParticleInteractionConfig const& config,
    bool& cap_violation,
    RatePerMetre const&... rate_per_metre)
{
    std::uint64_t subcycles = selected_subcycles(
        max_total_tau, config, cap_violation);
    amrex::Real const target = config.max_optical_depth_per_substep;
    std::uint64_t const cap = config.max_subcycles;
    for (;;) {
        amrex::Real maximum = amrex::Real(0.0);
        auto measure = [&](auto const& rate) {
            maximum = amrex::max(
                maximum,
                max_uniform_subcycle_material_tau(
                    intervals, path, subcycles, rate));
        };
        (measure(rate_per_metre), ...);
        amrex::Real const tolerance = amrex::Real(64.0)
            * std::numeric_limits<amrex::Real>::epsilon()
            * amrex::max(amrex::Real(1.0), target);
        if (maximum <= target + tolerance) {
            return subcycles;
        }
        if (subcycles >= cap) {
            cap_violation = true;
            return subcycles;
        }
        long double const estimate = std::ceil(
            static_cast<long double>(subcycles)
            * static_cast<long double>(maximum / target));
        std::uint64_t next = subcycles + 1U;
        if (estimate >= static_cast<long double>(cap)) {
            next = cap;
        } else if (estimate > static_cast<long double>(next)) {
            next = static_cast<std::uint64_t>(estimate);
        }
        subcycles = std::min(next, cap);
    }
}

amrex::Real v3_table_guard_fraction(
    amrex::Real electron_energy_eV,
    amrex::Real photon_energy_eV,
    amrex::Real positron_energy_eV,
    amrex::Real electron_max_eV,
    amrex::Real photon_max_eV,
    amrex::Real positron_max_eV)
{
    // photon_transport_fix_2026_07/table_range_startup_guard: the guard ceilings
    // are now the loaded tables' actual max energies (passed from Apply), not
    // hard-coded constants, so a regenerated table with a different span keeps the
    // guard band meaningful.  For the current v4/v5 set these equal the former
    // constants (electron 1e10, photon 1e11, positron 1e10) -> bit-identical.
    electron_max_eV = amrex::max(electron_max_eV, amrex::Real(1.0));
    photon_max_eV = amrex::max(photon_max_eV, amrex::Real(1.0));
    positron_max_eV = amrex::max(positron_max_eV, amrex::Real(1.0));
    return amrex::max(
        electron_energy_eV / electron_max_eV,
        amrex::max(photon_energy_eV / photon_max_eV, positron_energy_eV / positron_max_eV));
}

void abort_if_strict_guard_failed(
    RreaParticleInteractionConfig const& config,
    bool optical_depth_violation,
    amrex::Real table_guard_fraction)
{
    if (!config.strict_transport_guards) {
        return;
    }
    if (optical_depth_violation) {
        amrex::Abort("RREA strict transport guard: optical-depth subcycle cap exceeded");
    }
    if (table_guard_fraction > amrex::Real(1.0)) {
        amrex::Abort("RREA strict transport guard: particle energy is outside the certified table range");
    }
}

// Every spawn carries the elapsed outer-step fraction of its creating event
// (default 1.0 = end of step / no residual).  Fixed charged chords convert
// their geometric fraction linearly; photon paths use traveled distance/c.
// The commit pass advances f < 1 newborns through the remaining (1-f)*dt.
struct KineticElectronSpawn {
    amrex::Real x_m = 0.0;
    amrex::Real y_m = 0.0;
    amrex::Real z_m = 0.0;
    amrex::Real dir_x = 0.0;
    amrex::Real dir_y = 0.0;
    amrex::Real dir_z = 1.0;
    amrex::Real weight = 0.0;
    amrex::Real kinetic_energy_eV = 0.0;
    amrex::Real birth_elapsed_step_fraction = 1.0;
};

struct PhotonSpawn {
    amrex::Real x_m = 0.0;
    amrex::Real y_m = 0.0;
    amrex::Real z_m = 0.0;
    amrex::Real dir_x = 0.0;
    amrex::Real dir_y = 0.0;
    amrex::Real dir_z = 1.0;
    amrex::Real weight = 0.0;
    amrex::Real energy_eV = 0.0;
    amrex::Real birth_elapsed_step_fraction = 1.0;
};

struct KineticPositronSpawn {
    amrex::Real x_m = 0.0;
    amrex::Real y_m = 0.0;
    amrex::Real z_m = 0.0;
    amrex::Real dir_x = 0.0;
    amrex::Real dir_y = 0.0;
    amrex::Real dir_z = 1.0;
    amrex::Real weight = 0.0;
    amrex::Real kinetic_energy_eV = 0.0;
    amrex::Real birth_elapsed_step_fraction = 1.0;
};

using DeferredCdElectronPlaneCrossing = rrea::RreaPlaneFluxCrossing;

// thread_transport_2026_07: ordered per-chunk side-effect log for the threaded
// electron/photon loops.  With one effective transport thread, side effects are
// applied directly to preserve the historical serial MPI reduction/deposit
// stream; explicit multi-threaded transport records per-chunk logs and replays
// them in chunk order.
struct TransportSideEffects {
    using OpKind = RreaLedgerOpKind;
    using Op = RreaLedgerEntry;

    std::vector<RreaSecondaryGroup> groups;
    std::uint64_t parent_key = 0;
    RreaSecondarySpecies parent_species = RreaSecondarySpecies::Electron;
    bool parent_is_transient = false;
    std::uint64_t parent_context_epoch = 0;
    std::uint64_t continuous_group_epoch = 0;
    std::size_t continuous_group_index =
        std::numeric_limits<std::size_t>::max();
    RreaSecondaryGroup current_group;
    bool group_open = false;
    bool invalidated = false;
    bool repositioned = false;
    // Observation-only crossings are deferred with the physical side effects.
    // The complete batch is previewed (including cumulative overflow) before
    // any physical commit, then installed by a no-fail swap after replay.
    std::vector<DeferredCdElectronPlaneCrossing> cd_electron_plane_crossings;

    // dt_fix_2026_07: RNG lineage stamped onto every charged/photon spawn so
    // the newborn residual-advance pass can draw from the parent's streams.
    // parent_key doubles as the parent rng_particle_id (they are the same
    // (id,cpu)-folded value at every transport call site).  The lineage is a
    // per-parent per-step counter over every charged and photon product.
    std::uint64_t spawn_transient_lineage = 0;

    void SetParentContext(
        std::uint64_t key,
        RreaSecondarySpecies species,
        bool transient = false)
    {
        if (group_open) {
            amrex::Abort(
                "RREA secondary transaction changed parent inside an open group");
        }
        if (parent_context_epoch == std::numeric_limits<std::uint64_t>::max()) {
            amrex::Abort("RREA secondary parent-context epoch overflow");
        }
        ++parent_context_epoch;
        parent_key = key;
        parent_species = species;
        parent_is_transient = transient;
        continuous_group_index = std::numeric_limits<std::size_t>::max();
        spawn_transient_lineage = 0;
    }

    void BeginGroup(
        RreaSecondaryProcess process,
        bool remove_parent = false,
        bool parent_still_valid_at_preflight = false)
    {
        if (group_open) {
            amrex::Abort("RREA secondary transaction attempted to nest groups");
        }
        continuous_group_index = std::numeric_limits<std::size_t>::max();
        current_group = RreaSecondaryGroup{};
        current_group.parent_key = parent_key;
        current_group.parent_species = parent_species;
        current_group.process = process;
        current_group.remove_parent = remove_parent;
        current_group.parent_is_transient = parent_is_transient;
        current_group.parent_still_valid_at_preflight =
            parent_still_valid_at_preflight;
        group_open = true;
    }

    void EndGroup()
    {
        if (!group_open) {
            amrex::Abort("RREA secondary transaction ended without an open group");
        }
        groups.push_back(std::move(current_group));
        current_group = RreaSecondaryGroup{};
        group_open = false;
    }

    void MarkCurrentGroupRemovesParent(bool parent_still_valid_at_preflight = true)
    {
        if (!group_open) {
            amrex::Abort("RREA secondary transaction marked removal without an open group");
        }
        current_group.remove_parent = true;
        current_group.parent_still_valid_at_preflight =
            parent_still_valid_at_preflight;
    }

    [[nodiscard]] bool CurrentGroupRemovesParent() const
    {
        if (!group_open) {
            amrex::Abort(
                "RREA secondary transaction queried removal without an open group");
        }
        return current_group.remove_parent;
    }

    void SetInteractionConservationClosure(
        amrex::Real parent_weight,
        amrex::Real parent_energy_before_eV,
        amrex::Real parent_energy_after_eV)
    {
        if (!group_open) {
            amrex::Abort(
                "RREA interaction conservation closure requires an open group");
        }
        auto& closure = current_group.conservation;
        if (closure.mode != RreaConservationClosureMode::Missing) {
            amrex::Abort(
                "RREA interaction conservation closure was supplied more than once");
        }
        closure.mode = RreaConservationClosureMode::Detailed;
        closure.parent_weight = parent_weight;
        closure.parent_energy_before_eV = parent_energy_before_eV;
        closure.parent_survives = !current_group.remove_parent;
        closure.parent_energy_after_eV = closure.parent_survives
            ? parent_energy_after_eV
            : amrex::Real(0.0);
    }

    void SetExplicitZeroConservationClosure()
    {
        if (!group_open) {
            amrex::Abort(
                "RREA zero conservation closure requires an open group");
        }
        auto& closure = current_group.conservation;
        if (closure.mode != RreaConservationClosureMode::Missing) {
            amrex::Abort(
                "RREA interaction conservation closure was supplied more than once");
        }
        closure.mode = RreaConservationClosureMode::ExplicitZero;
    }

    void AddLocalConservationEnergy(
        amrex::Real macro_weight,
        amrex::Real energy_per_particle_eV)
    {
        if (!group_open) {
            amrex::Abort(
                "RREA local conservation energy requires an open interaction group");
        }
        current_group.conservation.local_recoil_binding_subcutoff_energy_eV
            += macro_weight * energy_per_particle_eV;
    }

    void AddEscapedConservationEnergy(
        amrex::Real macro_weight,
        amrex::Real energy_per_particle_eV)
    {
        if (!group_open) {
            amrex::Abort(
                "RREA escaped conservation energy requires an open interaction group");
        }
        current_group.conservation.escaped_energy_eV
            += macro_weight * energy_per_particle_eV;
    }

    void AddEscapedConservationCharge(
        amrex::Real macro_weight,
        amrex::Real signed_charge_e_per_particle)
    {
        if (!group_open) {
            amrex::Abort(
                "RREA escaped conservation charge requires an open interaction group");
        }
        current_group.conservation.escaped_charge_e
            += macro_weight * signed_charge_e_per_particle;
    }

    void SetChargedEscapeConservationClosure(
        amrex::Real parent_weight,
        amrex::Real parent_kinetic_energy_eV)
    {
        if (!group_open
            || current_group.process != RreaSecondaryProcess::ParticleEscape
            || current_group.parent_species == RreaSecondarySpecies::Photon) {
            amrex::Abort(
                "RREA charged escape closure requires an open charged ParticleEscape group");
        }
        // The boundary flux carries the complete charged-particle energy.
        // Parent kinetic energy is recorded separately from rest mass in the
        // closure input, so add rest mass exactly once to the escaped output.
        AddEscapedConservationEnergy(
            parent_weight,
            parent_kinetic_energy_eV
                + RreaSpeciesRestEnergyEv(current_group.parent_species));
        AddEscapedConservationCharge(
            parent_weight,
            RreaSpeciesChargeE(current_group.parent_species));
        SetInteractionConservationClosure(
            parent_weight,
            parent_kinetic_energy_eV,
            amrex::Real(0.0));
    }

    void AppendGroupsFrom(TransportSideEffects& other)
    {
        if (other.group_open) {
            amrex::Abort("RREA secondary transaction merge saw an unfinished group");
        }
        continuous_group_index = std::numeric_limits<std::size_t>::max();
        other.continuous_group_index = std::numeric_limits<std::size_t>::max();
        groups.insert(
            groups.end(),
            std::make_move_iterator(other.groups.begin()),
            std::make_move_iterator(other.groups.end()));
        other.groups.clear();
        cd_electron_plane_crossings.insert(
            cd_electron_plane_crossings.end(),
            std::make_move_iterator(other.cd_electron_plane_crossings.begin()),
            std::make_move_iterator(other.cd_electron_plane_crossings.end()));
        other.cd_electron_plane_crossings.clear();
    }

    void DeferCdElectronPlaneCrossing(
        std::size_t plane_index,
        int direction,
        amrex::Real weight,
        amrex::Real radial_position_m,
        bool local_runaway,
        bool at_least_one_mev)
    {
        cd_electron_plane_crossings.push_back(
            DeferredCdElectronPlaneCrossing{
                plane_index,
                direction,
                weight,
                radial_position_m,
                local_runaway,
                at_least_one_mev});
    }

    RreaSecondaryGroup& TargetGroup()
    {
        if (group_open) {
            return current_group;
        }
        // Continuous drag/source bookkeeping emits several ordered operations
        // per transport substep.  Keep adjacent operations for one parent in
        // one transaction group instead of allocating an empty heap-backed
        // group for every operation.  An explicit interaction group, parent
        // change, or transient/native boundary starts a new group, so replay
        // and newborn ordering remain exactly the same.
        if (!groups.empty()
            && continuous_group_index == groups.size() - 1U
            && continuous_group_epoch == parent_context_epoch) {
            auto& group = groups[continuous_group_index];
            if (group.process == RreaSecondaryProcess::ContinuousTransport
                && group.parent_key == parent_key
                && group.parent_species == parent_species
                && group.parent_is_transient == parent_is_transient
                && !group.remove_parent) {
                return group;
            }
        }
        groups.emplace_back();
        auto& group = groups.back();
        group.parent_key = parent_key;
        group.parent_species = parent_species;
        group.process = RreaSecondaryProcess::ContinuousTransport;
        group.parent_is_transient = parent_is_transient;
        continuous_group_index = groups.size() - 1U;
        continuous_group_epoch = parent_context_epoch;
        return group;
    }

    void AppendOp(Op op)
    {
        TargetGroup().ledger_entries.push_back(std::move(op));
    }

    void AppendMaterialSource(RreaMaterialSource source, Op op)
    {
        auto& group = TargetGroup();
        group.material_sources.push_back(std::move(source));
        group.ledger_entries.push_back(std::move(op));
    }

    void AddElectron(KineticElectronSpawn const& spawn)
    {
        TargetGroup().particles.push_back(RreaSecondaryParticle{
            RreaSecondarySpecies::Electron,
            spawn.x_m, spawn.y_m, spawn.z_m,
            spawn.dir_x, spawn.dir_y, spawn.dir_z,
            spawn.weight, spawn.kinetic_energy_eV,
            spawn.birth_elapsed_step_fraction,
            parent_key, spawn_transient_lineage++,
            parent_species});
    }

    void AddPhoton(PhotonSpawn const& spawn)
    {
        TargetGroup().particles.push_back(RreaSecondaryParticle{
            RreaSecondarySpecies::Photon,
            spawn.x_m, spawn.y_m, spawn.z_m,
            spawn.dir_x, spawn.dir_y, spawn.dir_z,
            spawn.weight, spawn.energy_eV,
            spawn.birth_elapsed_step_fraction,
            parent_key, spawn_transient_lineage++,
            parent_species});
    }

    void AddPositron(KineticPositronSpawn const& spawn)
    {
        TargetGroup().particles.push_back(RreaSecondaryParticle{
            RreaSecondarySpecies::Positron,
            spawn.x_m, spawn.y_m, spawn.z_m,
            spawn.dir_x, spawn.dir_y, spawn.dir_z,
            spawn.weight, spawn.kinetic_energy_eV,
            spawn.birth_elapsed_step_fraction,
            parent_key, spawn_transient_lineage++,
            parent_species});
    }

    void AccumulateIonizationEvent(
        int lev, amrex::Real r_m, amrex::Real z_m, amrex::Real event_weight,
        amrex::Real secondary_energy_eV, amrex::Real energy_loss_eV)
    {
        Op op;
        op.kind = OpKind::AccumulateIonizationEvent;
        op.lev = lev;
        op.a = {r_m, z_m, event_weight, secondary_energy_eV, energy_loss_eV,
                amrex::Real(0.0), amrex::Real(0.0)};
        AppendMaterialSource(
            RreaMaterialSource{RreaMaterialSourceKind::IonizationEvent,
                lev, r_m, z_m, event_weight, secondary_energy_eV, energy_loss_eV},
            std::move(op));
    }
    void AccumulateLowEnergyElectron(
        int lev, amrex::Real r_m, amrex::Real z_m, amrex::Real electron_weight,
        amrex::Real energy_loss_eV)
    {
        Op op;
        op.kind = OpKind::AccumulateLowEnergyElectron;
        op.lev = lev;
        op.a = {r_m, z_m, electron_weight, energy_loss_eV,
                amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0)};
        AppendMaterialSource(
            RreaMaterialSource{RreaMaterialSourceKind::LowEnergyElectron,
                lev, r_m, z_m, electron_weight, amrex::Real(0.0), energy_loss_eV},
            std::move(op));
    }
    void AccumulatePositiveIonSourceOnly(
        int lev, amrex::Real r_m, amrex::Real z_m, amrex::Real ion_weight,
        amrex::Real energy_loss_eV)
    {
        Op op;
        op.kind = OpKind::AccumulatePositiveIonSourceOnly;
        op.lev = lev;
        op.a = {r_m, z_m, ion_weight, energy_loss_eV,
                amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0)};
        AppendMaterialSource(
            RreaMaterialSource{RreaMaterialSourceKind::PositiveIon,
                lev, r_m, z_m, ion_weight, amrex::Real(0.0), energy_loss_eV},
            std::move(op));
    }
    void RecordTransportIonization(
        amrex::Real event_weight, amrex::Real energy_loss_eV,
        bool low_energy_secondary, bool kinetic_secondary)
    {
        Op op;
        op.kind = OpKind::RecordTransportIonization;
        op.a[0] = event_weight;
        op.a[1] = energy_loss_eV;
        op.b0 = low_energy_secondary;
        op.b1 = kinetic_secondary;
        AppendOp(std::move(op));
    }
    void RecordContinuousLossPartition(
        amrex::Real event_weight, amrex::Real parent_drag_loss_eV,
        amrex::Real ion_pair_source_loss_eV, amrex::Real explicit_hard_moller_loss_eV)
    {
        Op op;
        op.kind = OpKind::RecordContinuousLossPartition;
        op.a = {event_weight, parent_drag_loss_eV, ion_pair_source_loss_eV,
                explicit_hard_moller_loss_eV, amrex::Real(0.0), amrex::Real(0.0),
                amrex::Real(0.0)};
        AppendOp(std::move(op));
    }
    void RecordContinuousSoftBrems(
        amrex::Real event_weight, amrex::Real energy_eV)
    {
        Op op;
        op.kind = OpKind::RecordContinuousSoftBrems;
        op.a[0] = event_weight;
        op.a[1] = energy_eV;
        AppendOp(std::move(op));
    }
    void RecordHardMollerExpectation(amrex::Real expected_event_weight)
    {
        Op op;
        op.kind = OpKind::RecordHardMollerExpectation;
        op.a[0] = expected_event_weight;
        AppendOp(std::move(op));
    }
    void RecordHardMollerEvent(amrex::Real event_weight, amrex::Real secondary_energy_eV)
    {
        Op op;
        op.kind = OpKind::RecordHardMollerEvent;
        op.a[0] = event_weight;
        op.a[1] = secondary_energy_eV;
        AppendOp(std::move(op));
    }
    void RecordBremsPhoton(amrex::Real event_weight, amrex::Real photon_energy_eV)
    {
        Op op;
        op.kind = OpKind::RecordBremsPhoton;
        op.a[0] = event_weight;
        op.a[1] = photon_energy_eV;
        AppendOp(std::move(op));
    }
    void RecordPhotonEscape(amrex::Real event_weight, amrex::Real photon_energy_eV)
    {
        Op op;
        op.kind = OpKind::RecordPhotonEscape;
        op.a[0] = event_weight;
        op.a[1] = photon_energy_eV;
        AppendOp(std::move(op));
    }
    void RecordTransportGuardMetrics(
        amrex::Real hard_moller_tau, amrex::Real brems_tau,
        amrex::Real electron_total_competing_tau, amrex::Real photon_tau,
        amrex::Real positron_tau, std::uint64_t subcycles,
        amrex::Real electron_energy_eV, amrex::Real photon_energy_eV,
        amrex::Real positron_energy_eV, amrex::Real table_energy_guard_fraction,
        bool optical_depth_violation, bool strict_abort)
    {
        Op op;
        op.kind = OpKind::RecordTransportGuardMetrics;
        op.a = {hard_moller_tau, brems_tau, photon_tau, positron_tau,
                electron_energy_eV, photon_energy_eV, positron_energy_eV};
        op.guard_fraction = table_energy_guard_fraction;
        op.electron_total_competing_tau = electron_total_competing_tau;
        op.u0 = subcycles;
        op.b0 = optical_depth_violation;
        op.b1 = strict_abort;
        AppendOp(std::move(op));
    }
    void RecordPhotonInteraction(amrex::Real event_weight, amrex::Real photon_energy_eV)
    {
        Op op;
        op.kind = OpKind::RecordPhotonInteraction;
        op.a[0] = event_weight;
        op.a[1] = photon_energy_eV;
        AppendOp(std::move(op));
    }
    void RecordComptonInteraction(
        amrex::Real event_weight,
        amrex::Real photon_energy_eV,
        amrex::Real recoil_energy_eV,
        amrex::Real scattered_photon_energy_eV,
        amrex::Real charged_transfer_energy_eV,
        amrex::Real local_deposit_energy_eV)
    {
        Op op;
        op.kind = OpKind::RecordComptonInteraction;
        op.a = {event_weight, photon_energy_eV, recoil_energy_eV,
                scattered_photon_energy_eV, charged_transfer_energy_eV,
                local_deposit_energy_eV, amrex::Real(0.0)};
        AppendOp(std::move(op));
    }
    void RecordPhotoelectricInteraction(
        amrex::Real event_weight,
        amrex::Real photon_energy_eV,
        amrex::Real electron_energy_eV,
        amrex::Real binding_energy_eV,
        amrex::Real charged_transfer_energy_eV,
        amrex::Real local_deposit_energy_eV)
    {
        Op op;
        op.kind = OpKind::RecordPhotoelectricInteraction;
        op.a = {event_weight, photon_energy_eV, electron_energy_eV,
                binding_energy_eV, charged_transfer_energy_eV,
                local_deposit_energy_eV, amrex::Real(0.0)};
        AppendOp(std::move(op));
    }
    void RecordPairProduction(
        amrex::Real event_weight, amrex::Real photon_energy_eV,
        amrex::Real electron_energy_eV, amrex::Real positron_energy_eV,
        amrex::Real recoil_electron_energy_eV,
        amrex::Real charged_transfer_energy_eV,
        amrex::Real local_deposit_energy_eV,
        bool triplet_channel)
    {
        Op op;
        op.kind = OpKind::RecordPairProduction;
        op.a = {event_weight, photon_energy_eV, electron_energy_eV,
                positron_energy_eV, recoil_electron_energy_eV,
                charged_transfer_energy_eV, local_deposit_energy_eV};
        op.b0 = triplet_channel;
        AppendOp(std::move(op));
    }
    void RecordPositronTransport(
        amrex::Real event_weight, amrex::Real energy_loss_eV, bool thermalized)
    {
        Op op;
        op.kind = OpKind::RecordPositronTransport;
        op.a[0] = event_weight;
        op.a[1] = energy_loss_eV;
        op.b0 = thermalized;
        AppendOp(std::move(op));
    }
    void RecordPositronBhabhaEvent(
        amrex::Real event_weight, amrex::Real secondary_electron_energy_eV,
        bool kinetic_secondary)
    {
        Op op;
        op.kind = OpKind::RecordPositronBhabhaEvent;
        op.a[0] = event_weight;
        op.a[1] = secondary_electron_energy_eV;
        op.b0 = kinetic_secondary;
        AppendOp(std::move(op));
    }
    void RecordPositronBremsPhoton(amrex::Real event_weight, amrex::Real photon_energy_eV)
    {
        Op op;
        op.kind = OpKind::RecordPositronBremsPhoton;
        op.a[0] = event_weight;
        op.a[1] = photon_energy_eV;
        AppendOp(std::move(op));
    }
    void RecordPositronAnnihilation(
        amrex::Real event_weight, amrex::Real local_deposit_energy_eV,
        amrex::Real photon1_energy_eV, amrex::Real photon2_energy_eV,
        bool at_rest_or_below_cutoff)
    {
        Op op;
        op.kind = OpKind::RecordPositronAnnihilation;
        op.a = {event_weight, local_deposit_energy_eV, photon1_energy_eV,
                photon2_energy_eV, amrex::Real(0.0), amrex::Real(0.0),
                amrex::Real(0.0)};
        op.b0 = at_rest_or_below_cutoff;
        AppendOp(std::move(op));
    }

    // Replays coupling mutations group-by-group, in the same deterministic
    // parent/process order in which transport assembled them.
    void ReplayInto(RreaWarpXCoupling& coupling) const
    {
        for (auto const& group : groups) {
        for (auto const& op : group.ledger_entries) {
            switch (op.kind) {
            case OpKind::AccumulateIonizationEvent:
                coupling.AccumulateIonizationEvent(
                    op.lev, op.a[0], op.a[1], op.a[2], op.a[3], op.a[4]);
                break;
            case OpKind::AccumulateLowEnergyElectron:
                coupling.AccumulateLowEnergyElectron(
                    op.lev, op.a[0], op.a[1], op.a[2], op.a[3]);
                break;
            case OpKind::AccumulatePositiveIonSourceOnly:
                coupling.AccumulatePositiveIonSourceOnly(
                    op.lev, op.a[0], op.a[1], op.a[2], op.a[3]);
                break;
            case OpKind::RecordTransportIonization:
                coupling.RecordTransportIonization(op.a[0], op.a[1], op.b0, op.b1);
                break;
            case OpKind::RecordContinuousLossPartition:
                coupling.RecordContinuousLossPartition(
                    op.a[0], op.a[1], op.a[2], op.a[3]);
                break;
            case OpKind::RecordContinuousSoftBrems:
                coupling.RecordContinuousSoftBrems(op.a[0], op.a[1]);
                break;
            case OpKind::RecordHardMollerExpectation:
                coupling.RecordHardMollerExpectation(op.a[0]);
                break;
            case OpKind::RecordHardMollerEvent:
                coupling.RecordHardMollerEvent(op.a[0], op.a[1]);
                break;
            case OpKind::RecordBremsPhoton:
                coupling.RecordBremsPhoton(op.a[0], op.a[1]);
                break;
            case OpKind::RecordPhotonEscape:
                coupling.RecordPhotonEscape(op.a[0], op.a[1]);
                break;
            case OpKind::RecordTransportGuardMetrics:
                coupling.RecordTransportGuardMetrics(
                    op.a[0], op.a[1], op.electron_total_competing_tau,
                    op.a[2], op.a[3], op.u0,
                    op.a[4], op.a[5], op.a[6], op.guard_fraction, op.b0, op.b1);
                break;
            case OpKind::RecordPhotonInteraction:
                coupling.RecordPhotonInteraction(op.a[0], op.a[1]);
                break;
            case OpKind::RecordComptonInteraction:
                coupling.RecordComptonInteraction(
                    op.a[0], op.a[1], op.a[2], op.a[3], op.a[4], op.a[5]);
                break;
            case OpKind::RecordPhotoelectricInteraction:
                coupling.RecordPhotoelectricInteraction(
                    op.a[0], op.a[1], op.a[2], op.a[3], op.a[4], op.a[5]);
                break;
            case OpKind::RecordPairProduction:
                coupling.RecordPairProduction(
                    op.a[0], op.a[1], op.a[2], op.a[3], op.a[4], op.a[5],
                    op.a[6], op.b0);
                break;
            case OpKind::RecordPositronTransport:
                coupling.RecordPositronTransport(op.a[0], op.a[1], op.b0);
                break;
            case OpKind::RecordPositronBhabhaEvent:
                coupling.RecordPositronBhabhaEvent(op.a[0], op.a[1], op.b0);
                break;
            case OpKind::RecordPositronBremsPhoton:
                coupling.RecordPositronBremsPhoton(op.a[0], op.a[1]);
                break;
            case OpKind::RecordPositronAnnihilation:
                coupling.RecordPositronAnnihilation(
                    op.a[0], op.a[1], op.a[2], op.a[3], op.b0);
                break;
            }
        }
        }
    }
};

amrex::Real electron_continuous_stopping_ev_per_m(
    rrea::RreaInteractionTables const& tables,
    amrex::Real kinetic_energy_eV,
    amrex::Real density_ratio,
    bool hard_moller_discrete_enabled)
{
    if (!(kinetic_energy_eV > amrex::Real(0.0))
        || !(density_ratio > amrex::Real(0.0))) {
        return amrex::Real(0.0);
    }
    // Total drag, which is what "is this electron gaining energy?" needs.
    // schema-6 ships only the RESTRICTED eIoni column (Tcut = 100 keV), so the
    // energy above the cut has to come back from the discrete channel's mean
    // drag; at the 1.2 MeV minimum that is 180.5 + 18.9 = 199.4 kV/m, and
    // omitting the second term made this criterion fire about 10 percent too
    // easily.
    //
    // The term is added only when discrete Moller is actually enabled: with
    // rrea.debug_disable_hard_moller_secondaries the parent never loses that
    // energy at all, so restricted drag is then genuinely the whole story.
    // (That switch remains forbidden by the C&D contract -- it amplifies the
    // avalanche -- but the criterion is now consistent either way.)
    amrex::Real const discrete_delta_ray_drag_eV_per_m =
        hard_moller_discrete_enabled
        ? tables.ElectronHardMollerEnergyLoss(kinetic_energy_eV, density_ratio)
        : amrex::Real(0.0);
    return tables.ElectronCollisionLoss(kinetic_energy_eV, density_ratio)
        + tables.ElectronSoftRadiativeDrag(kinetic_energy_eV, density_ratio)
        + discrete_delta_ray_drag_eV_per_m;
}

void defer_cd_electron_plane_crossings(
    TransportSideEffects& effects,
    RreaWarpXCoupling const& coupling,
    rrea::RreaInteractionTables const& tables,
    RreaTransportPathSegment const& path,
    std::vector<MaterialPathInterval> const& material_intervals,
    amrex::Real begin_fraction,
    amrex::Real end_fraction,
    amrex::Real particle_weight,
    amrex::Real kinetic_energy_before_segment_eV,
    amrex::Real stopping_energy_eV,
    amrex::Real segment_drag_loss_eV,
    bool hard_moller_discrete_enabled)
{
    if (!coupling.CdPlaneDiagnosticsEnabled() || !(end_fraction > begin_fraction)) {
        return;
    }
    amrex::Real begin_x = amrex::Real(0.0);
    amrex::Real begin_y = amrex::Real(0.0);
    amrex::Real begin_z = amrex::Real(0.0);
    amrex::Real end_x = amrex::Real(0.0);
    amrex::Real end_y = amrex::Real(0.0);
    amrex::Real end_z = amrex::Real(0.0);
    path.PointAtFullPathFraction(
        begin_fraction, begin_x, begin_y, begin_z);
    path.PointAtFullPathFraction(end_fraction, end_x, end_y, end_z);
    amrex::ignore_unused(begin_x, begin_y, end_x, end_y);
    auto fixed_energy_stopping = [&](amrex::Real local_density_ratio) {
        return electron_continuous_stopping_ev_per_m(
            tables,
            stopping_energy_eV,
            local_density_ratio,
            hard_moller_discrete_enabled);
    };

    bool const valid = RreaForEachNonperiodicPlaneCrossing(
        begin_z,
        end_z,
        coupling.CdPlaneZ(),
        [&](std::size_t plane_index,
            amrex::Real,
            amrex::Real segment_fraction,
            int direction) {
            amrex::Real const crossing_fraction = begin_fraction
                + segment_fraction * (end_fraction - begin_fraction);
            amrex::Real x_m = amrex::Real(0.0);
            amrex::Real y_m = amrex::Real(0.0);
            amrex::Real z_m = amrex::Real(0.0);
            path.PointAtFullPathFraction(crossing_fraction, x_m, y_m, z_m);
            amrex::Real const radial_position_m = std::hypot(x_m, y_m);
            amrex::Real const raw_loss_to_crossing_eV = integrate_material_rate(
                material_intervals,
                path,
                begin_fraction,
                crossing_fraction,
                fixed_energy_stopping);
            amrex::Real const kinetic_energy_at_crossing_eV = amrex::max(
                amrex::Real(0.0),
                kinetic_energy_before_segment_eV
                    - amrex::min(segment_drag_loss_eV, raw_loss_to_crossing_eV));

            bool local_runaway = false;
            if (kinetic_energy_at_crossing_eV >= coupling.LowEnergyCutoffEv()) {
                amrex::Real const density_ratio = positive_or(
                    coupling.TransportDensityRatioAtZ(z_m), amrex::Real(1.0));
                RreaFieldSample const field =
                    coupling.GatherFieldRZ(0, radial_position_m, z_m);
                amrex::Real const continuous_drag_eV_per_m =
                    electron_continuous_stopping_ev_per_m(
                        tables,
                        kinetic_energy_at_crossing_eV,
                        density_ratio,
                        hard_moller_discrete_enabled);
                local_runaway = RreaLocalRunawayFieldMagnitudeGate(
                    field.er_v_per_m,
                    field.ez_v_per_m,
                    continuous_drag_eV_per_m);
            }
            effects.DeferCdElectronPlaneCrossing(
                plane_index,
                direction,
                particle_weight,
                radial_position_m,
                local_runaway,
                kinetic_energy_at_crossing_eV >= amrex::Real(1.0e6));
        });
    if (!valid) {
        amrex::Abort("RREA C&D plane crossing enumeration received invalid geometry");
    }
}

class ScopedMultipleMFIters {
public:
    ScopedMultipleMFIters()
        : m_previous(amrex::MFIter::allowMultipleMFIters(1))
    {}

    ~ScopedMultipleMFIters()
    {
        amrex::MFIter::allowMultipleMFIters(m_previous);
    }

    ScopedMultipleMFIters(ScopedMultipleMFIters const&) = delete;
    ScopedMultipleMFIters& operator=(ScopedMultipleMFIters const&) = delete;

private:
    int m_previous = 0;
};

amrex::Real kinetic_energy_ev_from_proper_velocity(
    amrex::Real ux,
    amrex::Real uy,
    amrex::Real uz)
{
    return RreaKineticEnergyEvFromProperVelocity(ux, uy, uz);
}

amrex::Real proper_velocity_from_kinetic_energy_ev(amrex::Real kinetic_energy_eV)
{
    return rrea::RreaElectronProperVelocityFromKineticEv(kinetic_energy_eV);
}

// One half-step field impulse, shared by the electron, positron, and newborn
// charged paths.  Energy comes strictly from the line-integral work: the vector
// impulse only rotates the direction -- physically turning a backward-scattered
// lepton around -- after which the magnitude is renormalized to the running
// kinetic energy, so direction and energy can never disagree.  Returns the
// half-step work in eV for the callers that keep a field-work ledger.
amrex::Real apply_charged_field_half_kick(
    PathFieldSubRange const& field_range,
    amrex::Real half_dt_s,
    amrex::Real charge_sign,
    amrex::Real& kinetic_energy_eV,
    amrex::Real& dir_x,
    amrex::Real& dir_y,
    amrex::Real& dir_z)
{
    amrex::Real const u_mag =
        proper_velocity_from_kinetic_energy_ev(kinetic_energy_eV);
    amrex::Real const impulse_scale =
        charge_sign * kChargeOverMassCPerKg * half_dt_s;
    amrex::Real const ux =
        u_mag * dir_x + impulse_scale * field_range.avg_ex_v_per_m;
    amrex::Real const uy =
        u_mag * dir_y + impulse_scale * field_range.avg_ey_v_per_m;
    amrex::Real const uz =
        u_mag * dir_z + impulse_scale * field_range.avg_ez_v_per_m;
    amrex::Real const norm = std::sqrt(ux * ux + uy * uy + uz * uz);
    if (norm > amrex::Real(0.0) && std::isfinite(static_cast<double>(norm))) {
        dir_x = ux / norm;
        dir_y = uy / norm;
        dir_z = uz / norm;
    }
    amrex::Real const half_work_eV = amrex::Real(0.5) * field_range.work_eV;
    kinetic_energy_eV =
        amrex::max(amrex::Real(0.0), kinetic_energy_eV + half_work_eV);
    return half_work_eV;
}

// RNG channels for one species' Goudsmit-Saunderson elastic draws: electrons
// use channels 89-93, positrons 94-98.  Both pack the interaction index as
// (substep << 8 | k); for electrons substep 0 reproduces the legacy
// end-of-step indices bit-for-bit.
struct GsScatterChannels {
    RreaRngChannel few_count;
    RreaRngChannel few_scatter;
    RreaRngChannel few_azimuth;
    RreaRngChannel angle;
    RreaRngChannel azimuth;
};

// Goudsmit-Saunderson elastic scatter over one sub-interval, shared by the
// electron and positron paths.  Below the few-collision threshold the
// deflections are drawn one collision at a time from a Poisson count; above it
// a single GS angle covers the whole interval.  The selection rate stays frozen
// at the caller's energy.
void apply_gs_elastic_scatter(
    std::vector<MaterialPathInterval> const& material_intervals,
    RreaTransportPathSegment const& path,
    amrex::Real begin_fraction,
    amrex::Real end_fraction,
    rrea::RreaInteractionTables const& tables,
    bool is_positron,
    GsScatterChannels const& channels,
    std::uint64_t rng_seed,
    std::uint64_t rng_particle_id,
    int step,
    std::uint64_t substep_idx,
    amrex::Real kinetic_energy_eV,
    amrex::Real& dir_x,
    amrex::Real& dir_y,
    amrex::Real& dir_z)
{
    amrex::Real const gs_n = integrate_material_rate(
        material_intervals,
        path,
        begin_fraction,
        end_fraction,
        [&](amrex::Real local_density_ratio) {
            amrex::Real const mfp = tables.ElasticMeanFreePath(
                is_positron, kinetic_energy_eV, local_density_ratio);
            return mfp > amrex::Real(0.0) ? amrex::Real(1.0) / mfp
                                          : amrex::Real(0.0);
        });
    if (!(gs_n > amrex::Real(0.0))) {
        return;
    }
    auto gs_key = [&](RreaRngChannel channel, std::uint64_t inner) {
        return RreaRngKey{rng_seed, rng_particle_id,
            static_cast<std::uint64_t>(std::max(step, 0)),
            (substep_idx << 8) | inner,
            static_cast<std::uint64_t>(channel)};
    };
    auto deflect = [&](amrex::Real cos_t, amrex::Real u_phi) {
        amrex::Real nx, ny, nz;
        RreaSampleConeDirection(dir_x, dir_y, dir_z, cos_t, u_phi, nx, ny, nz);
        dir_x = nx; dir_y = ny; dir_z = nz;
    };
    if (gs_n < tables.GsFewCollisionThreshold()) {
        int const poisson_cap = static_cast<int>(std::ceil(
            amrex::Real(3.0) * tables.GsFewCollisionThreshold()));
        if (poisson_cap >= 255) {
            amrex::Abort(
                "RREA GS few-collision cap cannot pack into the "
                "8-bit interaction-index field");
        }
        int const few_count = RreaPoissonSampleCapped(
            gs_n,
            RreaRng::Uniform01(gs_key(channels.few_count, 0)),
            poisson_cap);
        for (int k = 0; k < few_count; ++k) {
            amrex::Real const cos_t = tables.SampleSingleElasticCosTheta(
                is_positron, kinetic_energy_eV,
                RreaRng::Uniform01(gs_key(
                    channels.few_scatter, static_cast<std::uint64_t>(k + 1))));
            deflect(cos_t, RreaRng::Uniform01(gs_key(
                channels.few_azimuth, static_cast<std::uint64_t>(k + 1))));
        }
    } else {
        amrex::Real const cos_t = tables.SampleGsCosTheta(
            is_positron, kinetic_energy_eV, gs_n,
            RreaRng::Uniform01(gs_key(channels.angle, 0)));
        deflect(cos_t, RreaRng::Uniform01(gs_key(channels.azimuth, 0)));
    }
}

struct RreaTransportDebugOptions {
    bool energy_ledger = false;
    int energy_ledger_step_interval = 1;
    int energy_ledger_particle_mod = 1000;
};

RreaTransportDebugOptions const& transport_debug_options()
{
    static RreaTransportDebugOptions const options = []() {
        RreaTransportDebugOptions value;
        amrex::ParmParse pp("rrea");
        pp.query("debug_transport_energy_ledger", value.energy_ledger);
        pp.query("debug_transport_energy_ledger_step_interval", value.energy_ledger_step_interval);
        pp.query("debug_transport_energy_ledger_particle_mod", value.energy_ledger_particle_mod);
        value.energy_ledger_step_interval = std::max(1, value.energy_ledger_step_interval);
        value.energy_ledger_particle_mod = std::max(1, value.energy_ledger_particle_mod);
        return value;
    }();
    return options;
}

void maybe_print_transport_energy_ledger(
    int step,
    std::uint64_t rng_particle_id,
    amrex::Real particle_weight,
    amrex::Real r_particle_m,
    amrex::Real z_particle_m,
    amrex::Real density_ratio,
    amrex::Real kinetic_before_continuous_eV,
    amrex::Real kinetic_after_continuous_eV,
    amrex::Real kinetic_final_eV,
    amrex::Real field_work_eV,
    amrex::Real drag_loss_eV,
    amrex::Real restricted_collision_loss_eV,
    amrex::Real hard_moller_table_loss_eV,
    amrex::Real hard_moller_expected_weight,
    int hard_moller_event_count,
    amrex::Real hard_moller_secondary_energy_eV,
    amrex::Real e_parallel_final_v_per_m,
    amrex::Real threshold_final_v_per_m)
{
    auto const& debug = transport_debug_options();
    if (!debug.energy_ledger) {
        return;
    }
    if (step >= 0 && (step % debug.energy_ledger_step_interval) != 0) {
        return;
    }
    if ((rng_particle_id % static_cast<std::uint64_t>(debug.energy_ledger_particle_mod)) != 0) {
        return;
    }

    // The ledger validator certifies the continuous-loss closure to 64 eps
    // from the PARSED row values, so every real must round-trip exactly:
    // the default stream precision quantizes ~1 MeV energies at the 1e-4 eV
    // level and manufactures false closure errors.
    amrex::Print()
        << std::setprecision(17)
        << "RREA_TRANSPORT_ENERGY_LEDGER,"
        << step << ',' << rng_particle_id << ',' << particle_weight << ','
        << r_particle_m << ',' << z_particle_m << ',' << density_ratio << ','
        << kinetic_before_continuous_eV << ',' << kinetic_after_continuous_eV << ','
        << kinetic_final_eV << ',' << field_work_eV << ',' << drag_loss_eV << ','
        << restricted_collision_loss_eV << ',' << hard_moller_table_loss_eV << ','
        << hard_moller_expected_weight << ',' << hard_moller_event_count << ','
        << hard_moller_secondary_energy_eV << ','
        << e_parallel_final_v_per_m << ',' << threshold_final_v_per_m << '\n';
}

// photon_transport_fix_2026_07/cleanup: TwoGammaAnnihilationFinalState and
// sample_two_gamma_annihilation were dead code (superseded by
// SamplePositronAnnihilationFinalState plus the inline two-gamma fallback in the
// positron loop) and have been removed.

}  // namespace

RreaParticleInteraction::RreaParticleInteraction(
    RreaParticleInteractionConfig config)
    : m_config(std::move(config))
{}

void RreaParticleInteraction::Apply(
    WarpX& warpx,
    RreaWarpXCoupling& coupling,
    rrea::RreaInteractionTables const& tables,
    int step,
    amrex::Real time_s,
    amrex::Real dt_s)
{
    amrex::ignore_unused(time_s);

    if (!tables.Loaded()) {
        amrex::Abort("RREA Milestone C transport requires loaded interaction tables");
    }

    auto const& geom = warpx.Geom(0);
    bool const periodic_z = geom.isPeriodic(1);
#if (AMREX_SPACEDIM >= 2)
    amrex::Real const reference_z =
        amrex::Real(0.5) * (geom.ProbLo(1) + geom.ProbHi(1));
#else
    amrex::Real const reference_z = amrex::Real(0.0);
#endif
    amrex::Real const density_ratio =
        positive_or(coupling.TransportDensityRatioAtZ(reference_z),
            positive_or(m_config.density_ratio, amrex::Real(1.0)));
    {
        if (dt_s <= amrex::Real(0.0)) {
            return;
        }

        // photon_transport_fix_2026_07/table_range_startup_guard: derive the
        // transport energy-guard ceilings from the loaded tables' actual max
        // energies once per Apply, instead of hard-coding 1e10/1e11/1e10.  A
        // table set regenerated with a different span is then tracked
        // automatically.  Fallbacks equal the former constants, and for the
        // current v4/v5 set the queried maxes ARE those constants (electron
        // hard-Moller MFP 1e10, photon MFP 1e11, positron brems MFP 1e10), so
        // the guard fraction is bit-identical.
        amrex::Real electron_guard_max_eV = amrex::Real(1.0e10);
        amrex::Real photon_guard_max_eV = amrex::Real(1.0e11);
        amrex::Real positron_guard_max_eV = amrex::Real(1.0e10);
        {
            auto const electron_range = tables.ElectronCertifiedEnergyRangeEv();
            auto const photon_range = tables.PhotonCertifiedEnergyRangeEv();
            auto const positron_range = tables.PositronCertifiedEnergyRangeEv();
            if (electron_range.max_eV > amrex::Real(0.0)) {
                electron_guard_max_eV = electron_range.max_eV;
            }
            if (photon_range.max_eV > amrex::Real(0.0)) {
                photon_guard_max_eV = photon_range.max_eV;
            }
            if (positron_range.max_eV > amrex::Real(0.0)) {
                positron_guard_max_eV = positron_range.max_eV;
            }
        }

        auto& electrons =
            warpx.GetPartContainer().GetParticleContainerFromName(coupling.ElectronSpeciesName());
#if defined(WARPX_DIM_RZ)
        PreviousRzComponentIndices const electron_previous =
            require_previous_rz_components(electrons, coupling.ElectronSpeciesName());
#endif
        // All material/fluid/ledger mutations remain logged until the global
        // projected post-removal population has passed the collective ceiling
        // preflight.  This makes the batch fail closed without committing the
        // non-particle portion of any correlated interaction group first.
        TransportSideEffects pending_side_effects;
        trace_transport_phase(
            "electron.begin", step, time_s, pending_side_effects.groups.size());

        // thread_transport_2026_07: both helper lambdas write only through the
        // caller-supplied side-effect log so they can run on OpenMP worker
        // threads; the log is replayed in deterministic chunk order afterwards.
        auto deposit_local_energy_as_ion_pairs = [
            &tables](
                TransportSideEffects& fx,
                amrex::Real r_m,
                amrex::Real z_m,
                amrex::Real macro_weight,
                amrex::Real local_energy_eV) {
            if (macro_weight <= amrex::Real(0.0) || local_energy_eV <= amrex::Real(0.0)) {
                return;
            }
            fx.AddLocalConservationEnergy(macro_weight, local_energy_eV);
            amrex::Real const pair_weight = macro_weight * local_energy_eV
                / amrex::max(tables.WAirEvPerIonPair(), amrex::Real(1.0));
            if (pair_weight <= amrex::Real(0.0)) {
                return;
            }
            // Pure local photon/recoil/relaxation energy creates ion-pair
            // weight proportional to deposited
            // energy.  The per-event diagnostic loss is W_air so the mesh energy
            // ledger records macro_weight*local_energy rather than pair_weight*E.
            amrex::Real const diagnostic_loss_eV = tables.WAirEvPerIonPair();
            fx.AccumulateIonizationEvent(
                0,
                r_m,
                z_m,
                pair_weight,
                amrex::Real(0.0),
                diagnostic_loss_eV);
            fx.RecordTransportIonization(
                pair_weight,
                diagnostic_loss_eV,
                true,
                false);
        };

        auto spawn_positron_annihilation = [&](
            TransportSideEffects& fx,
            amrex::Real x_m,
            amrex::Real y_m,
            amrex::Real z_m,
            amrex::Real r_m,
            amrex::Real z_source_m,
            amrex::Real axis_x,
            amrex::Real axis_y,
            amrex::Real axis_z,
            amrex::Real event_weight,
            amrex::Real positron_kinetic_energy_eV,
            bool at_rest_or_below_cutoff,
            std::uint64_t rng_particle_id,
            std::uint64_t interaction_index,
            amrex::Real birth_elapsed_step_fraction = amrex::Real(1.0)) {
            if (event_weight <= amrex::Real(0.0)) {
                return;
            }
            static constexpr amrex::Real electron_rest_energy_eV = kRreaElectronRestEnergyEv;
            RreaNormalizeDirection(axis_x, axis_y, axis_z);

            // Below-cutoff positrons first thermalize residual kinetic energy
            // locally, then
            // annihilate at rest.  In-flight annihilation keeps the positron
            // kinetic energy in the two-photon final state.
            amrex::Real const annihilation_kinetic_eV = at_rest_or_below_cutoff
                ? amrex::Real(0.0)
                : amrex::max(positron_kinetic_energy_eV, amrex::Real(0.0));
            auto annihilation_state = tables.SamplePositronAnnihilationFinalState(
                annihilation_kinetic_eV,
                RreaRng::Uniform01(RreaRngKey{
                    coupling.RngSeed(),
                    rng_particle_id,
                    static_cast<std::uint64_t>(std::max(step, 0)),
                    interaction_index,
                    static_cast<std::uint64_t>(RreaRngChannel::PositronAnnihilationPolar)}),
                RreaRng::Uniform01(RreaRngKey{
                    coupling.RngSeed(),
                    rng_particle_id,
                    static_cast<std::uint64_t>(std::max(step, 0)),
                    interaction_index,
                    static_cast<std::uint64_t>(RreaRngChannel::PositronAnnihilationAccept)}),
                RreaRng::Uniform01(RreaRngKey{
                    coupling.RngSeed(),
                    rng_particle_id,
                    static_cast<std::uint64_t>(std::max(step, 0)),
                    interaction_index,
                    static_cast<std::uint64_t>(RreaRngChannel::PositronAnnihilationAzimuth)}));
            if (!annihilation_state.valid) {
                annihilation_state.photon1_energy_eV = electron_rest_energy_eV;
                annihilation_state.photon2_energy_eV = electron_rest_energy_eV;
                annihilation_state.photon1_cos_theta = amrex::Real(2.0)
                    * RreaRng::Uniform01(RreaRngKey{
                        coupling.RngSeed(),
                        rng_particle_id,
                        static_cast<std::uint64_t>(std::max(step, 0)),
                        interaction_index,
                        static_cast<std::uint64_t>(RreaRngChannel::PositronAnnihilationPolar)})
                    - amrex::Real(1.0);
                annihilation_state.photon1_azimuth_u = RreaRng::Uniform01(RreaRngKey{
                    coupling.RngSeed(),
                    rng_particle_id,
                    static_cast<std::uint64_t>(std::max(step, 0)),
                    interaction_index,
                    static_cast<std::uint64_t>(RreaRngChannel::PositronAnnihilationAzimuth)});
                annihilation_state.valid = true;
                annihilation_state.at_rest = true;
            }

            amrex::Real photon1_dir_x;
            amrex::Real photon1_dir_y;
            amrex::Real photon1_dir_z;
            RreaSampleConeDirection(
                axis_x,
                axis_y,
                axis_z,
                annihilation_state.photon1_cos_theta,
                annihilation_state.photon1_azimuth_u,
                photon1_dir_x,
                photon1_dir_y,
                photon1_dir_z);
            amrex::Real photon1_energy_eV = amrex::max(
                annihilation_state.photon1_energy_eV,
                amrex::Real(0.0));
            amrex::Real photon2_energy_eV = amrex::max(
                annihilation_state.photon2_energy_eV,
                amrex::Real(0.0));
            amrex::Real photon2_dir_x = -photon1_dir_x;
            amrex::Real photon2_dir_y = -photon1_dir_y;
            amrex::Real photon2_dir_z = -photon1_dir_z;
            if (!annihilation_state.at_rest && photon2_energy_eV > amrex::Real(0.0)) {
                amrex::Real const p_eV = std::sqrt(amrex::max(
                    amrex::Real(0.0),
                    annihilation_kinetic_eV
                        * (annihilation_kinetic_eV
                           + amrex::Real(2.0) * electron_rest_energy_eV)));
                photon2_dir_x = (p_eV * axis_x - photon1_energy_eV * photon1_dir_x)
                    / photon2_energy_eV;
                photon2_dir_y = (p_eV * axis_y - photon1_energy_eV * photon1_dir_y)
                    / photon2_energy_eV;
                photon2_dir_z = (p_eV * axis_z - photon1_energy_eV * photon1_dir_z)
                    / photon2_energy_eV;
                RreaNormalizeDirection(photon2_dir_x, photon2_dir_y, photon2_dir_z);
            }

            // Keep annihilation photon local deposition separate from prior
            // sub-cutoff thermalization.  The residual positron kinetic energy is
            // deposited once by the thermalization block below; this accumulator
            // is only for annihilation photon energy that falls below the photon cutoff.
            amrex::Real local_deposit_energy_eV = amrex::Real(0.0);
            if (photon1_energy_eV >= coupling.PhotonCutoffEv()) {
                fx.AddPhoton(PhotonSpawn{
                    x_m, y_m, z_m,
                    photon1_dir_x, photon1_dir_y, photon1_dir_z,
                    event_weight, photon1_energy_eV,
                    birth_elapsed_step_fraction});
            } else {
                local_deposit_energy_eV += photon1_energy_eV;
            }
            if (photon2_energy_eV >= coupling.PhotonCutoffEv()) {
                fx.AddPhoton(PhotonSpawn{
                    x_m, y_m, z_m,
                    photon2_dir_x, photon2_dir_y, photon2_dir_z,
                    event_weight, photon2_energy_eV,
                    birth_elapsed_step_fraction});
            } else {
                local_deposit_energy_eV += photon2_energy_eV;
            }

            // If a positron has already fallen below the kinetic cutoff, thermalize
            // its residual kinetic energy locally before annihilating at rest.  This
            // creates ordinary ion pairs and is recorded separately from the
            // annihilation-photon budget.
            if (at_rest_or_below_cutoff && positron_kinetic_energy_eV > amrex::Real(0.0)) {
                deposit_local_energy_as_ion_pairs(
                    fx,
                    r_m,
                    z_source_m,
                    event_weight,
                    positron_kinetic_energy_eV);
            }
            if (local_deposit_energy_eV > amrex::Real(0.0)) {
                deposit_local_energy_as_ion_pairs(
                    fx,
                    r_m,
                    z_source_m,
                    event_weight,
                    local_deposit_energy_eV);
            }

            // The target electron annihilated by the positron is removed from a
            // neutral air molecule/atom, leaving one local positive ion.  Do
            // not create a low-energy electron source for that annihilated target electron.
            fx.AccumulatePositiveIonSourceOnly(
                0,
                r_m,
                z_source_m,
                event_weight,
                amrex::Real(0.0));
            fx.RecordPositronAnnihilation(
                event_weight,
                local_deposit_energy_eV,
                photon1_energy_eV,
                photon2_energy_eV,
                at_rest_or_below_cutoff);
        };

        bool invalidated_particles = false;
        bool invalidated_photons = false;
        bool repositioned_photons = false;
        bool invalidated_positrons = false;
        // Set once the charged loops own their trajectories and write a position
        // back.  Until then these stay false and the post-loop branch below is a
        // no-op for both charged species.
        bool repositioned_electrons = false;
        bool repositioned_positrons = false;

#if defined(WARPX_DIM_RZ)
        ScopedMultipleMFIters allow_nested_mesh_access;
        for (WarpXParIter pti(electrons, 0); pti.isValid(); ++pti) {
            auto& tile = pti.GetParticleTile();
            auto& attribs = pti.GetAttribs();
            auto* const r_data = attribs[PIdx::r].dataPtr();
            auto* const z_data = attribs[PIdx::z].dataPtr();
            auto* const w_data = attribs[PIdx::w].dataPtr();
            auto* const ux_data = attribs[PIdx::ux].dataPtr();
            auto* const uy_data = attribs[PIdx::uy].dataPtr();
            auto* const uz_data = attribs[PIdx::uz].dataPtr();
            auto* const theta_data = attribs[PIdx::theta].dataPtr();
            auto* const previous_r_data = pti.GetAttribs(electron_previous.r).dataPtr();
            auto* const previous_z_data = pti.GetAttribs(electron_previous.z).dataPtr();
            auto* const previous_theta_data = pti.GetAttribs(electron_previous.theta).dataPtr();
            auto* const previous_ux_data = pti.GetAttribs(electron_previous.ux).dataPtr();
            auto* const previous_uy_data = pti.GetAttribs(electron_previous.uy).dataPtr();
            auto* const previous_uz_data = pti.GetAttribs(electron_previous.uz).dataPtr();
            long const np = pti.numParticles();
            // Every execution mode logs per-chunk side effects.  They are
            // replayed deterministically only after the collective cap check.
            constexpr long transport_chunk_size = 64;
            long const n_chunks =
                (np + transport_chunk_size - 1) / transport_chunk_size;
            std::vector<TransportSideEffects> chunk_fx(
                static_cast<std::size_t>(std::max<long>(n_chunks, 0)));
#ifdef AMREX_USE_OMP
            int const transport_num_threads =
                (coupling.TransportOmpThreads() > 0)
                    ? coupling.TransportOmpThreads()
                    : omp_get_max_threads();
#pragma omp parallel for schedule(static) num_threads(transport_num_threads) if(transport_num_threads > 1)
#endif
            for (long chunk = 0; chunk < n_chunks; ++chunk) {
            TransportSideEffects& fx = chunk_fx[static_cast<std::size_t>(chunk)];
            long const ip_begin = chunk * transport_chunk_size;
            long const ip_end = std::min(np, ip_begin + transport_chunk_size);
            for (long ip = ip_begin; ip < ip_end; ++ip) {
                auto particle_id = tile.id(static_cast<int>(ip));
                if (!particle_id.is_valid()) {
                    continue;
                }
                std::uint64_t transaction_parent_key =
                    static_cast<std::uint64_t>(std::llabs(static_cast<amrex::Long>(particle_id)))
                    ^ (static_cast<std::uint64_t>(tile.cpu(static_cast<int>(ip))) << 40);
                fx.SetParentContext(
                    transaction_parent_key, RreaSecondarySpecies::Electron);
                amrex::Real const particle_weight = w_data[ip];
                if (particle_weight <= amrex::Real(0.0)) {
                    fx.BeginGroup(RreaSecondaryProcess::LowEnergyDemotion, true);
                    fx.SetExplicitZeroConservationClosure();
                    fx.EndGroup();
                    particle_id.make_invalid();
                    fx.invalidated = true;
                    continue;
                }

                if (previous_r_data[ip] > geom.ProbHi(0)
                        + amrex::Real(1.0e-9) * geom.ProbHi(0)) {
                    std::ostringstream survivor;
                    survivor << std::setprecision(17)
                        << "RREA electron survived outside the domain: prev_r="
                        << previous_r_data[ip]
                        << " prev_z=" << previous_z_data[ip]
                        << " r=" << r_data[ip] << " z=" << z_data[ip]
                        << " w=" << w_data[ip]
                        << " ux=" << ux_data[ip] << " uy=" << uy_data[ip]
                        << " uz=" << uz_data[ip]
                        << " id=" << static_cast<amrex::Long>(particle_id)
                        << " cpu=" << tile.cpu(static_cast<int>(ip))
                        << " step=" << step;
                    amrex::Abort(survivor.str());
                }
                // dt_fix_2026_07 (P1a/P1b): transport owns the complete
                // energy/direction sequence from the captured PRE-push state.
                // The WarpX kick is discarded from energetics and re-applied
                // per substep as a Strang-split field impulse (line-integral
                // work as the sole energy authority, the average field vector
                // for direction rotation), so field work cannot be
                // double-counted; the retired step_split_v2 escape
                // reconstruction is subsumed for every chord.
                //
                // running_chord_2026_07: it owns the GEOMETRY too.  Direction and
                // energy are reconstructed first because the driver chord must be
                // the one the electron would actually fly -- speed(K_pre)*dt along
                // its own momentum -- not WarpX's post-kick displacement.
                amrex::Real dir_x = previous_ux_data[ip];
                amrex::Real dir_y = previous_uy_data[ip];
                amrex::Real dir_z = previous_uz_data[ip];
                amrex::Real kinetic_energy_eV =
                    kinetic_energy_ev_from_proper_velocity(dir_x, dir_y, dir_z);
                RreaNormalizeDirection(dir_x, dir_y, dir_z);

                amrex::Real const seed_r_m =
                    static_cast<amrex::Real>(previous_r_data[ip]);
                amrex::Real const seed_theta =
                    static_cast<amrex::Real>(previous_theta_data[ip]);
                amrex::Real run_x = seed_r_m * std::cos(seed_theta);
                amrex::Real run_y = seed_r_m * std::sin(seed_theta);
                amrex::Real run_z =
                    static_cast<amrex::Real>(previous_z_data[ip]);
                // Pre-transport branches book at the pre-push point: they fire
                // before RREA transports anything, and RREA discards WarpX's kick.
                amrex::Real const x_particle = run_x;
                amrex::Real const y_particle = run_y;
                amrex::Real const z_particle = run_z;
                amrex::Real const r_particle = seed_r_m;

                auto const driver_chord = RreaBuildRunningChargedChord(
                    RreaRunningChargedState{
                        run_x, run_y, run_z, dir_x, dir_y, dir_z,
                        kinetic_energy_eV},
                    dt_s,
                    dt_s,
                    geom.ProbLo(0),
                    geom.ProbHi(0),
                    geom.ProbLo(1),
                    geom.ProbHi(1),
                    periodic_z);
                RreaTransportPathSegment const driver_path = driver_chord.path;
                // Re-evaluated on whichever microchord actually leaves.  The
                // clipped policy is mandatory once a clipped in-domain position is
                // written back: WarpX's boundary pass never sees the raw overshoot,
                // so without it an escaper stays alive as a full-energy runaway
                // while its energy is also booked escaped.
                RreaEndpointEscapePolicy charged_parent_escape =
                    RreaClippedTransportEscapePolicyForPath(
                        driver_path,
                        std::hypot(driver_path.end_x_m, driver_path.end_y_m),
                        driver_path.end_z_m);
                amrex::Real const ds_m =
                    driver_chord.valid ? driver_path.in_domain_length_m
                                       : amrex::Real(0.0);
                auto const driver_intervals = build_material_path_intervals(
                    coupling,
                    driver_path,
                    density_ratio);
                amrex::Real density_path_m = amrex::Real(0.0);
                for (auto const& interval : driver_intervals) {
                    density_path_m += interval.length_m * interval.density_ratio;
                }
                // Replaced after the loop by the density actually traversed, so
                // the demotion gate is not decided on air the electron never flew
                // through.  Every demoted electron's thermalized energy and ion
                // pairs are the avalanche's dominant sink; misplacing them
                // coherently displaces the conductivity field.
                amrex::Real particle_density_ratio =
                    ds_m > amrex::Real(0.0)
                    ? density_path_m / ds_m
                    : positive_or(coupling.TransportDensityRatioAtZ(z_particle), density_ratio);
                amrex::Real transported_density_path_m = amrex::Real(0.0);
                amrex::Real transported_length_m = amrex::Real(0.0);
                // Budgets are integrated over the clipped in-domain span while the
                // loop transports the whole dt; rescale or the boundary population
                // overshoots every cap by 1/span.
                amrex::Real const driver_span = amrex::max(
                    driver_path.in_domain_end_fraction, amrex::Real(1.0e-6));
                amrex::Real const field_work_eV = path_parallel_field_work_ev(
                    coupling,
                    driver_path,
                    amrex::Real(-1.0))
                    / driver_span;
                // Rebuilt at the top of every subcycle from the running state.
                // material_intervals MUST be rebuilt with the chord: it is one
                // interval per non-periodic chord, and a stale pairing empties
                // integrate_material_rate's intersection silently.
                RreaTransportPathSegment transport_path = driver_path;
                std::vector<MaterialPathInterval> material_intervals =
                    driver_intervals;
                auto commit_charged_escape = [&]() {
                    // The running (K, dir) IS the final state under the
                    // substep engine; write it back so every escape path
                    // hands WarpX the reconstructed momentum.
                    amrex::Real const escape_u_mag =
                        proper_velocity_from_kinetic_energy_ev(
                            kinetic_energy_eV);
                    ux_data[ip] = static_cast<amrex::ParticleReal>(
                        escape_u_mag * dir_x);
                    uy_data[ip] = static_cast<amrex::ParticleReal>(
                        escape_u_mag * dir_y);
                    uz_data[ip] = static_cast<amrex::ParticleReal>(
                        escape_u_mag * dir_z);
                    fx.BeginGroup(
                        RreaSecondaryProcess::ParticleEscape,
                        /*remove_parent=*/true,
                        charged_parent_escape.ParentStillValidAtPreflight());
                    fx.SetChargedEscapeConservationClosure(
                        particle_weight, kinetic_energy_eV);
                    fx.EndGroup();
                    if (charged_parent_escape.invalidate_parent_in_rrea) {
                        particle_id.make_invalid();
                        fx.invalidated = true;
                    }
                };

                auto const initial_terminal_disposition =
                    RreaResolveChargedTerminalDisposition(
                        /*positron=*/false,
                        charged_parent_escape.escapes,
                        kinetic_energy_eV < coupling.LowEnergyCutoffEv(),
                        /*electron_directional_demotion=*/false);
                if (initial_terminal_disposition
                    == RreaChargedTerminalDisposition::Escape
                    && kinetic_energy_eV < coupling.LowEnergyCutoffEv()) {
                    // The clipped endpoint is on an excluded absorbing face.
                    // Do not create a fluid source there, and do not query a
                    // schema-6 charged table below its certified 1 keV floor.
                    commit_charged_escape();
                    continue;
                }
                if (initial_terminal_disposition
                    == RreaChargedTerminalDisposition::ElectronDemotion) {
                    // demoted_energy_deposit_fix: the demoted electron itself
                    // joins the low-energy mesh (energy 0 here so the mesh
                    // energy diagnostic is not double-counted), and its
                    // residual kinetic energy thermalizes into W_air ion
                    // pairs like every other local deposit.
                    fx.BeginGroup(RreaSecondaryProcess::LowEnergyDemotion, true);
                    fx.AccumulateLowEnergyElectron(
                        0,
                        r_particle,
                        z_particle,
                        particle_weight,
                        amrex::Real(0.0));
                    deposit_local_energy_as_ion_pairs(
                        fx,
                        r_particle,
                        z_particle,
                        particle_weight,
                        kinetic_energy_eV);
                    fx.SetInteractionConservationClosure(
                        particle_weight, kinetic_energy_eV, amrex::Real(0.0));
                    fx.EndGroup();
                    particle_id.make_invalid();
                    fx.invalidated = true;
                    continue;
                }

                if (ds_m <= amrex::Real(0.0)) {
                    if (charged_parent_escape.escapes) {
                        commit_charged_escape();
                    }
                    continue;
                }
                if (driver_intervals.empty()) {
                    amrex::Abort(
                        "RREA charged transport path has positive length but no material segments");
                }
                // The endpoint field gather moved AFTER the substep loop: every
                // consumer of it is the post-loop demotion gate, and gathering it
                // here would decide survival using the field at a point the
                // electron never visited.
                amrex::Real const hard_moller_threshold_eV =
                    coupling.HardMollerSecondaryThresholdEv();
                bool const hard_moller_discrete_enabled =
                    !m_config.debug_disable_hard_moller_secondaries;
                // The table carries an exact zero at 2*Tcut and is authoritative
                // immediately above that endpoint.
                bool const initial_hard_channel_open =
                    hard_moller_discrete_enabled
                    && RreaHardMollerChannelOpen(
                        kinetic_energy_eV, hard_moller_threshold_eV);
                amrex::Real const initial_energy_eV = kinetic_energy_eV;
                auto initial_hard_inverse_length = [&, initial_energy_eV](
                    amrex::Real local_density_ratio) {
                    if (!initial_hard_channel_open) {
                        return amrex::Real(0.0);
                    }
                    amrex::Real const mfp =
                        tables.ElectronHardMollerMeanFreePath(
                            initial_energy_eV,
                            local_density_ratio);
                    return mfp > amrex::Real(0.0)
                        ? amrex::Real(1.0) / mfp
                        : amrex::Real(0.0);
                };
                // Driver estimates: integrated over the driver chord's clipped
                // in-domain span, then divided by that span because the loop
                // transports the whole dt.
                amrex::Real const initial_hard_tau = integrate_material_rate(
                        driver_intervals,
                        driver_path,
                        driver_path.in_domain_begin_fraction,
                        driver_path.in_domain_end_fraction,
                        initial_hard_inverse_length) / driver_span;
                bool const initial_brems_channel_open =
                    RreaElectronHardBremsChannelOpen(
                        kinetic_energy_eV,
                        coupling.PhotonCutoffEv());
                auto initial_brems_inverse_length = [&, initial_energy_eV](
                    amrex::Real local_density_ratio) {
                    if (!initial_brems_channel_open) {
                        return amrex::Real(0.0);
                    }
                    amrex::Real const mfp =
                        tables.ElectronBremsstrahlungMeanFreePath(
                            initial_energy_eV,
                            local_density_ratio);
                    return mfp > amrex::Real(0.0)
                        ? amrex::Real(1.0) / mfp
                        : amrex::Real(0.0);
                };
                amrex::Real const initial_brems_tau = integrate_material_rate(
                        driver_intervals,
                        driver_path,
                        driver_path.in_domain_begin_fraction,
                        driver_path.in_domain_end_fraction,
                        initial_brems_inverse_length) / driver_span;
                auto initial_total_discrete_inverse_length = [
                    &initial_hard_inverse_length,
                    &initial_brems_inverse_length](amrex::Real local_density_ratio) {
                    return initial_hard_inverse_length(local_density_ratio)
                        + initial_brems_inverse_length(local_density_ratio);
                };
                bool optical_depth_cap_violation = false;
                std::uint64_t subcycles = selected_material_subcycles(
                    initial_hard_tau + initial_brems_tau,
                    driver_intervals,
                    driver_path,
                    m_config,
                    optical_depth_cap_violation,
                    initial_total_discrete_inverse_length);
                {
                    // dt_fix_2026_07: two additional deterministic whole-chord
                    // substep drivers beyond the hazard-tau refinement -- GS
                    // collision batching and the field-impulse/drag energy
                    // granularity.  Driver counts clamp silently at the cap:
                    // unlike an optical-depth violation this is benign
                    // refinement, so the strict-guard semantics at :552 are
                    // unchanged.
                    amrex::Real const initial_gs_n_total = integrate_material_rate(
                        driver_intervals,
                        driver_path,
                        driver_path.in_domain_begin_fraction,
                        driver_path.in_domain_end_fraction,
                        [&](amrex::Real local_density_ratio) {
                            amrex::Real const mfp = tables.ElasticMeanFreePath(
                                false, kinetic_energy_eV, local_density_ratio);
                            return mfp > amrex::Real(0.0)
                                ? amrex::Real(1.0) / mfp
                                : amrex::Real(0.0);
                        }) / driver_span;
                    amrex::Real const drag_estimate_eV = integrate_material_rate(
                        driver_intervals,
                        driver_path,
                        driver_path.in_domain_begin_fraction,
                        driver_path.in_domain_end_fraction,
                        [&](amrex::Real local_density_ratio) {
                            return tables.ElectronEffectiveDrag(
                                amrex::max(
                                    kinetic_energy_eV,
                                    coupling.LowEnergyCutoffEv()),
                                local_density_ratio);
                        }) / driver_span;
                    amrex::Real const impulse_scale_eV = amrex::max(
                        m_config.transport_max_field_impulse_fraction
                            * kinetic_energy_eV,
                        amrex::max(
                            m_config.transport_field_impulse_floor_eV,
                            amrex::Real(1.0)));
                    std::uint64_t const gs_driver = substep_driver_count(
                        amrex::min(
                            initial_gs_n_total,
                            m_config.transport_gs_total_collision_cap),
                        amrex::max(
                            m_config.transport_max_gs_collisions_per_substep,
                            amrex::Real(1.0)));
                    std::uint64_t const impulse_driver = substep_driver_count(
                        std::abs(field_work_eV) + drag_estimate_eV,
                        impulse_scale_eV);
                    subcycles = std::min<std::uint64_t>(
                        std::max({subcycles, gs_driver, impulse_driver}),
                        m_config.max_subcycles);
                }
                // Driver estimates as well: uniform slices of a chord the loop no
                // longer transports verbatim.  Reported, not enforced -- and
                // divided by the clipped span like every enforced budget above,
                // so the reported per-substep tau describes the full-dt
                // microchords the loop actually flies rather than the driver's
                // clipped fraction of them.
                amrex::Real const max_hard_tau =
                    max_uniform_subcycle_material_tau(
                        driver_intervals,
                        driver_path,
                        subcycles,
                        initial_hard_inverse_length) / driver_span;
                amrex::Real const max_brems_tau =
                    max_uniform_subcycle_material_tau(
                        driver_intervals,
                        driver_path,
                        subcycles,
                        initial_brems_inverse_length) / driver_span;
                amrex::Real const max_electron_total_competing_tau =
                    max_uniform_subcycle_material_tau(
                        driver_intervals,
                        driver_path,
                        subcycles,
                        initial_total_discrete_inverse_length) / driver_span;
                amrex::Real const table_guard_fraction =
                    v3_table_guard_fraction(
                        kinetic_energy_eV, amrex::Real(0.0), amrex::Real(0.0),
                        electron_guard_max_eV, photon_guard_max_eV, positron_guard_max_eV);
                bool const strict_abort =
                    m_config.strict_transport_guards
                    && (optical_depth_cap_violation
                        || table_guard_fraction > amrex::Real(1.0));
                fx.RecordTransportGuardMetrics(
                    max_hard_tau,
                    max_brems_tau,
                    max_electron_total_competing_tau,
                    amrex::Real(0.0),
                    amrex::Real(0.0),
                    subcycles,
                    kinetic_energy_eV,
                    amrex::Real(0.0),
                    amrex::Real(0.0),
                    table_guard_fraction,
                    optical_depth_cap_violation,
                    strict_abort);
                abort_if_strict_guard_failed(
                    m_config,
                    optical_depth_cap_violation,
                    table_guard_fraction);

                amrex::Real const kinetic_energy_before_continuous_eV = kinetic_energy_eV;
                amrex::Real drag_loss_eV = amrex::Real(0.0);
                amrex::Real collision_loss_eV = amrex::Real(0.0);
                amrex::Real hard_moller_table_loss_eV = amrex::Real(0.0);

                // Apply one continuous stopping segment at a frozen incident
                // energy.  The caller splits the chord exactly at a sampled
                // discrete-event depth, so sources before the event precede its
                // atomic group and sources after it use the surviving parent's
                // post-event energy.  Below the tracked cutoff no certified table
                // may be queried; terminal handoff owns that residual energy.
                auto apply_electron_continuous_segment = [&] (
                    amrex::Real begin_fraction,
                    amrex::Real end_fraction,
                    amrex::Real stopping_energy_eV)
                    -> RreaContinuousSegmentLimit {
                    if (!(end_fraction > begin_fraction)
                        || !(kinetic_energy_eV > amrex::Real(0.0))
                        || stopping_energy_eV < coupling.LowEnergyCutoffEv()) {
                        return RreaContinuousSegmentLimit{
                            begin_fraction, false, true};
                    }
                    amrex::Real const kinetic_energy_before_segment_eV =
                        kinetic_energy_eV;

                    // Restricted eIoni column (Tcut = 100 keV); see
                    // electron_continuous_stopping_ev_per_m for why this is not
                    // conditioned on hard_moller_discrete_enabled.
                    auto restricted_collision_stopping =
                        [&](amrex::Real local_density_ratio) {
                            return tables.ElectronCollisionLoss(
                                    stopping_energy_eV, local_density_ratio);
                        };
                    auto soft_radiative_stopping =
                        [&](amrex::Real local_density_ratio) {
                            return tables.ElectronSoftRadiativeDrag(
                                stopping_energy_eV, local_density_ratio);
                        };
                    auto total_stopping = [&](amrex::Real local_density_ratio) {
                        return restricted_collision_stopping(local_density_ratio)
                            + soft_radiative_stopping(local_density_ratio);
                    };
                    auto const segment_limit =
                        RreaLimitContinuousSegmentAtCutoff(
                            begin_fraction,
                            end_fraction,
                            kinetic_energy_eV,
                            coupling.LowEnergyCutoffEv(),
                            [&](amrex::Real requested_end_fraction) {
                                return integrate_material_rate(
                                    material_intervals,
                                    transport_path,
                                    begin_fraction,
                                    requested_end_fraction,
                                    total_stopping);
                            });
                    if (!segment_limit.valid) {
                        amrex::Abort(
                            "RREA electron continuous stopping could not locate "
                            "a finite monotone cutoff point");
                    }
                    amrex::Real const effective_end_fraction =
                        segment_limit.effective_end_fraction;
                    bool const hard_transfer_open = RreaHardMollerChannelOpen(
                        stopping_energy_eV, hard_moller_threshold_eV);
                    amrex::Real const hard_transfer_integral_eV =
                        hard_transfer_open
                        ? integrate_material_rate(
                            material_intervals,
                            transport_path,
                            begin_fraction,
                            effective_end_fraction,
                            [&](amrex::Real local_density_ratio) {
                                return tables.ElectronHardMollerEnergyLoss(
                                    stopping_energy_eV, local_density_ratio);
                            })
                        : amrex::Real(0.0);
                    amrex::Real const raw_collision_loss_eV =
                        integrate_material_rate(
                            material_intervals,
                            transport_path,
                            begin_fraction,
                            effective_end_fraction,
                            restricted_collision_stopping);
                    amrex::Real const raw_soft_radiative_loss_eV =
                        integrate_material_rate(
                            material_intervals,
                            transport_path,
                            begin_fraction,
                            effective_end_fraction,
                            soft_radiative_stopping);
                    amrex::Real const available_loss_eV =
                        amrex::max(
                            amrex::Real(0.0),
                            kinetic_energy_eV - coupling.LowEnergyCutoffEv());
                    amrex::Real const segment_drag_loss_eV =
                        segment_limit.reaches_cutoff
                        ? available_loss_eV
                        : amrex::min(
                            raw_collision_loss_eV
                                + raw_soft_radiative_loss_eV,
                            available_loss_eV);
                    amrex::Real const segment_collision_loss_eV = amrex::min(
                        raw_collision_loss_eV, available_loss_eV);
                    amrex::Real const segment_soft_radiative_loss_eV = amrex::max(
                        amrex::Real(0.0),
                        segment_drag_loss_eV - segment_collision_loss_eV);
                    amrex::Real const segment_explicit_hard_loss_eV =
                        hard_moller_discrete_enabled
                        ? amrex::min(hard_transfer_integral_eV, available_loss_eV)
                        : amrex::Real(0.0);
                    amrex::Real const segment_hard_table_loss_eV = amrex::min(
                        hard_transfer_integral_eV, available_loss_eV);

                    fx.RecordContinuousSoftBrems(
                        particle_weight, segment_soft_radiative_loss_eV);
                    fx.RecordContinuousLossPartition(
                        particle_weight,
                        segment_drag_loss_eV,
                        segment_collision_loss_eV,
                        segment_explicit_hard_loss_eV);

                    {
                        amrex::Real const diagnostic_loss_eV =
                            tables.WAirEvPerIonPair();
                        RreaPartitionContinuousIonPairs(
                            material_intervals,
                            transport_path.full_length_m,
                            begin_fraction,
                            effective_end_fraction,
                            segment_collision_loss_eV,
                            raw_collision_loss_eV,
                            particle_weight,
                            diagnostic_loss_eV,
                            restricted_collision_stopping,
                            [&](amrex::Real midpoint_fraction,
                                amrex::Real low_pair_weight) {
                                amrex::Real event_x = amrex::Real(0.0);
                                amrex::Real event_y = amrex::Real(0.0);
                                amrex::Real event_z = amrex::Real(0.0);
                                transport_path.PointAtFullPathFraction(
                                    midpoint_fraction,
                                    event_x, event_y, event_z);
                                fx.AccumulateIonizationEvent(
                                    0,
                                    std::hypot(event_x, event_y),
                                    event_z,
                                    low_pair_weight,
                                    amrex::Real(0.5)
                                        * coupling.LowEnergyCutoffEv(),
                                    diagnostic_loss_eV);
                                fx.RecordTransportIonization(
                                    low_pair_weight,
                                    diagnostic_loss_eV,
                                    true,
                                    false);
                            });
                    }

                    defer_cd_electron_plane_crossings(
                        fx,
                        coupling,
                        tables,
                        transport_path,
                        material_intervals,
                        begin_fraction,
                        effective_end_fraction,
                        particle_weight,
                        kinetic_energy_before_segment_eV,
                        stopping_energy_eV,
                        segment_drag_loss_eV,
                        hard_moller_discrete_enabled);

                    kinetic_energy_eV = amrex::max(
                        amrex::Real(0.0),
                        kinetic_energy_eV - segment_drag_loss_eV);
                    if (segment_limit.reaches_cutoff) {
                        kinetic_energy_eV = coupling.LowEnergyCutoffEv();
                    }
                    drag_loss_eV += segment_drag_loss_eV;
                    collision_loss_eV += segment_collision_loss_eV;
                    hard_moller_table_loss_eV += segment_hard_table_loss_eV;
                    return segment_limit;
                };

                // photon_transport_fix_2026_07/rng_rank_disambiguation:
                // AMReX particle ids are unique only per rank ((id, cpu) is the
                // unique pair); fold the particle's birth rank cpu() into the upper
                // bits so distinct particles on different ranks never share an RNG
                // stream.  cpu()==0 leaves the key numerically unchanged, so
                // single-rank runs are bit-identical with pre-fix results.  Use the
                // particle's own stored cpu() (stable under redistribution), NOT
                // ParallelDescriptor::MyProc().
                std::uint64_t const rng_particle_id = transaction_parent_key;
                amrex::Real hard_moller_expected_weight = amrex::Real(0.0);
                int hard_moller_event_count = 0;
                amrex::Real hard_moller_secondary_energy_eV = amrex::Real(0.0);
                // subcycle_fraction_bounds is deliberately gone: it sliced ONE
                // frozen chord into N windows.  Each rebuilt microchord now IS one
                // subcycle.  Keeping the lambda would still compile and would
                // silently transport only the s/N..(s+1)/N sliver of every fresh
                // chord.
                bool exited_domain = false;
                std::uint64_t completed_substeps = 0;
                // Fractions are now LOCAL to one microchord.  Every quantity that
                // is really an elapsed-time fraction of the OUTER step -- above all
                // a secondary's birth fraction -- must come through here, or a
                // secondary born late in the step is stamped early and
                // advance_charged_newborn flies it a large multiple of the residual
                // it is owed.  The validator only range-checks [0,1].
                auto elapsed_fraction_at = [&](amrex::Real path_fraction) {
                    amrex::Real const within = amrex::min(
                        amrex::Real(1.0),
                        amrex::max(amrex::Real(0.0), path_fraction));
                    return amrex::min(
                        amrex::Real(1.0),
                        (static_cast<amrex::Real>(completed_substeps) + within)
                            / static_cast<amrex::Real>(subcycles));
                };
                auto position_at_fraction = [&transport_path](
                        amrex::Real path_fraction,
                        amrex::Real& event_x,
                        amrex::Real& event_y,
                        amrex::Real& event_z,
                        amrex::Real& event_r) {
                    point_and_radius_at_fraction(
                        transport_path, path_fraction,
                        event_x, event_y, event_z, event_r);
                };
                // dt_fix_2026_07: substep-engine state and helpers.  Under
                // substep_interleaved_v3 each uniform sub-interval advances
                // half field impulse -> drag/discrete hazards (existing
                // machinery, unchanged) -> GS elastic -> half field impulse,
                // with a mid-chord termination when the running energy falls
                // below the tracked cutoff strictly inside the chord.
                amrex::Real applied_field_work_eV = amrex::Real(0.0);
                bool terminated_mid_chord = false;
                amrex::Real mid_chord_r_m = r_particle;
                amrex::Real mid_chord_z_m = z_particle;
                auto mark_electron_stopped_at = [&](amrex::Real path_fraction) {
                    if (RreaChargedStopIsEscape(
                            transport_path.exits_domain,
                            path_fraction,
                            transport_path.in_domain_end_fraction)) {
                        exited_domain = true;
                        return;
                    }
                    amrex::Real stop_x = amrex::Real(0.0);
                    amrex::Real stop_y = amrex::Real(0.0);
                    amrex::Real stop_z = amrex::Real(0.0);
                    amrex::Real stop_r = amrex::Real(0.0);
                    position_at_fraction(
                        path_fraction, stop_x, stop_y, stop_z, stop_r);
                    if (!RreaCartesianPositionInHalfOpenRzDomain(
                            stop_x,
                            stop_y,
                            stop_z,
                            geom.ProbLo(0),
                            geom.ProbHi(0),
                            geom.ProbLo(1),
                            geom.ProbHi(1))) {
                        exited_domain = true;
                        return;
                    }
                    mid_chord_z_m = stop_z;
                    mid_chord_r_m = stop_r;
                    terminated_mid_chord = true;
                };
                auto apply_field_half_kick = [&](
                    PathFieldSubRange const& field_range,
                    amrex::Real half_dt_s) {
                    applied_field_work_eV += apply_charged_field_half_kick(
                        field_range, half_dt_s, amrex::Real(-1.0),
                        kinetic_energy_eV, dir_x, dir_y, dir_z);
                };
                auto apply_electron_gs_scatter = [&](
                    amrex::Real begin_fraction,
                    amrex::Real end_fraction,
                    std::uint64_t substep_idx) {
                    static constexpr GsScatterChannels kElectronGsChannels{
                        RreaRngChannel::ElectronGsFewCount,
                        RreaRngChannel::ElectronGsFewScatter,
                        RreaRngChannel::ElectronGsFewAzimuth,
                        RreaRngChannel::ElectronGsAngle,
                        RreaRngChannel::ElectronGsAzimuth};
                    apply_gs_elastic_scatter(
                        material_intervals, transport_path,
                        begin_fraction, end_fraction, tables,
                        /*is_positron=*/false, kElectronGsChannels,
                        coupling.RngSeed(), rng_particle_id, step, substep_idx,
                        kinetic_energy_eV, dir_x, dir_y, dir_z);
                };
                auto finish_interleaved_substep = [&](
                    std::uint64_t substep_idx,
                    amrex::Real begin_fraction,
                    amrex::Real end_fraction,
                    PathFieldSubRange const& substep_field,
                    amrex::Real substep_dt_s) -> bool {
                    if (kinetic_energy_eV >= coupling.LowEnergyCutoffEv()) {
                        apply_electron_gs_scatter(
                            begin_fraction, end_fraction, substep_idx);
                    }
                    apply_field_half_kick(
                        substep_field, amrex::Real(0.5) * substep_dt_s);
                    if (kinetic_energy_eV < coupling.LowEnergyCutoffEv()) {
                        // Stopped on this microchord: demote AT the recorded
                        // position.  The old `substep_idx + 1 < subcycles`
                        // exclusion was a frozen-chord artefact -- every rebuilt
                        // microchord ends where the electron actually is, so
                        // there is no far endpoint to idle towards, and the
                        // exclusion only routed the final substep's stop to the
                        // wrong position.  mark_electron_stopped_at itself turns
                        // a stop at the clip root of an exiting chord into an
                        // escape.
                        mark_electron_stopped_at(end_fraction);
                        return true;
                    }
                    return false;
                };
                amrex::Real const sub_dt_s =
                    dt_s / static_cast<amrex::Real>(subcycles);
                PathFieldSubRange substep_field{};
                amrex::Real substep_dt_s = amrex::Real(0.0);
                RreaRunChargedSubstepInterleave(
                    subcycles,
                    kinetic_energy_eV,
                    coupling.LowEnergyCutoffEv(),
                    completed_substeps,
                    exited_domain,
                    [&](std::uint64_t subcycle,
                        amrex::Real& subcycle_begin,
                        amrex::Real& subcycle_end) {
                        // Rebuild the chord the electron will actually fly over this
                        // subcycle, from the state it is actually in.  This is the
                        // whole point: on a frozen chord an electron back-scattered
                        // through 180 degrees kept being credited forward field work
                        // for the rest of the step, and no number of substeps could
                        // reduce that because every slice reused the stale direction.
                        auto const chord = RreaBuildRunningChargedChord(
                            RreaRunningChargedState{
                                run_x, run_y, run_z, dir_x, dir_y, dir_z,
                                kinetic_energy_eV},
                            sub_dt_s,
                            dt_s,
                            geom.ProbLo(0),
                            geom.ProbHi(0),
                            geom.ProbLo(1),
                            geom.ProbHi(1),
                            periodic_z);
                        if (!chord.valid) {
                            return false;
                        }
                        transport_path = chord.path;
                        if (!(transport_path.full_length_m > amrex::Real(0.0))
                            || !(transport_path.in_domain_length_m
                                 > amrex::Real(0.0))) {
                            exited_domain = transport_path.exits_domain;
                            return false;
                        }
                        // Rebuilt WITH the chord: one interval per non-periodic chord,
                        // and a stale pairing empties integrate_material_rate's
                        // intersection, which silently yields zero drag, zero optical
                        // depth and zero deposit over most of the microchord.
                        material_intervals = build_material_path_intervals(
                            coupling, transport_path, density_ratio);
                        if (material_intervals.empty()) {
                            amrex::Abort(
                                "RREA electron microchord has positive in-domain "
                                "length but no material intervals");
                        }
                        // The density the electron actually flies through, for the
                        // post-loop demotion gate.
                        for (auto const& interval : material_intervals) {
                            transported_density_path_m +=
                                interval.length_m * interval.density_ratio;
                            transported_length_m += interval.length_m;
                        }
                        subcycle_begin = transport_path.in_domain_begin_fraction;
                        subcycle_end = transport_path.in_domain_end_fraction;
                        substep_field = path_field_work_and_average(
                            coupling,
                            transport_path,
                            amrex::Real(-1.0),
                            subcycle_begin,
                            subcycle_end);
                        // Time ACTUALLY spent on this chord.  The work integral is
                        // already restricted to [begin, end], but the half-kick's
                        // ROTATION scales with dt, so handing it the whole subcycle
                        // over-rotates a clipped microchord by 1/(end-begin): energy
                        // exactly right, direction saturated to E, and no conservation
                        // ledger can see it.
                        substep_dt_s = sub_dt_s * (subcycle_end - subcycle_begin);
                        apply_field_half_kick(
                            substep_field, amrex::Real(0.5) * substep_dt_s);
                        if (kinetic_energy_eV < coupling.LowEnergyCutoffEv()) {
                            mark_electron_stopped_at(subcycle_begin);
                            return false;
                        }
                        return true;
                    },
                    [&](std::uint64_t subcycle,
                        amrex::Real subcycle_begin,
                        amrex::Real subcycle_end) {
                    // Event-loop policies: the electron's physics content; the
                    // substep_interleaved_v3 sequencing lives in
                    // RreaRunChargedEventInterleave, where its invariants are testable.
                    amrex::Real event_x = amrex::Real(0.0);
                    amrex::Real event_y = amrex::Real(0.0);
                    amrex::Real event_z = amrex::Real(0.0);
                    amrex::Real event_r = amrex::Real(0.0);
                    std::uint64_t interaction_rng_index = 0;
                    amrex::Real rate_frozen_eV = amrex::Real(0.0);
                    bool rate_hard_open = false;
                    bool rate_brems_open = false;
                    auto hard_inverse_length = [&](amrex::Real local_density_ratio) {
                        if (!rate_hard_open) {
                            return amrex::Real(0.0);
                        }
                        amrex::Real const mfp =
                            tables.ElectronHardMollerMeanFreePath(
                                rate_frozen_eV, local_density_ratio);
                        return mfp > amrex::Real(0.0)
                            ? amrex::Real(1.0) / mfp
                            : amrex::Real(0.0);
                    };
                    auto brems_inverse_length = [&](amrex::Real local_density_ratio) {
                        if (!rate_brems_open) {
                            return amrex::Real(0.0);
                        }
                        amrex::Real const mfp =
                            tables.ElectronBremsstrahlungMeanFreePath(
                                rate_frozen_eV, local_density_ratio);
                        return mfp > amrex::Real(0.0)
                            ? amrex::Real(1.0) / mfp
                            : amrex::Real(0.0);
                    };
                    auto total_inverse_length = [&](amrex::Real local_density_ratio) {
                        return hard_inverse_length(local_density_ratio)
                            + brems_inverse_length(local_density_ratio);
                    };
                    RreaRunChargedEventInterleave(
                        subcycle_begin,
                        subcycle_end,
                        kinetic_energy_eV,
                        coupling.LowEnergyCutoffEv(),
                        2,
                        kRreaTransientEventCapacity,
                        "electron",
                        [&](amrex::Real frozen_energy_eV,
                            amrex::Real tau_begin_fraction,
                            amrex::Real tau_end_fraction) {
                            rate_frozen_eV = frozen_energy_eV;
                            rate_hard_open = hard_moller_discrete_enabled
                                && RreaHardMollerChannelOpen(
                                    frozen_energy_eV, hard_moller_threshold_eV);
                            rate_brems_open = RreaElectronHardBremsChannelOpen(
                                frozen_energy_eV, coupling.PhotonCutoffEv());
                            amrex::Real const hard_tau = integrate_material_rate(
                                material_intervals,
                                transport_path,
                                tau_begin_fraction,
                                tau_end_fraction,
                                hard_inverse_length);
                            amrex::Real const brems_tau = integrate_material_rate(
                                material_intervals,
                                transport_path,
                                tau_begin_fraction,
                                tau_end_fraction,
                                brems_inverse_length);
                            amrex::Real const total_tau = hard_tau + brems_tau;
                            amrex::Real const total_probability =
                                probability_from_optical_depth(total_tau);
                            amrex::Real const hard_probability = total_tau > amrex::Real(0.0)
                                ? total_probability * hard_tau / total_tau
                                : amrex::Real(0.0);
                            fx.RecordHardMollerExpectation(particle_weight * hard_probability);
                            hard_moller_expected_weight += particle_weight * hard_probability;
                            return std::array<amrex::Real, 3>{
                                hard_tau, brems_tau, amrex::Real(0.0)};
                        },
                        [&](std::uint64_t draw_event_ordinal) {
                            auto const live_event_index = RreaTryLiveHazardRngIndex(
                                RreaSecondarySpecies::Electron,
                                subcycle, draw_event_ordinal);
                            if (!live_event_index.valid) {
                                amrex::Abort(
                                    "RREA electron repeated-hazard RNG index overflow; "
                                    "the uncommitted transaction is rejected");
                            }
                            interaction_rng_index = live_event_index.value;
                            RreaRngChannel const optical_depth_channel = draw_event_ordinal == 0U
                                ? RreaRngChannel::ElectronCompetingOpticalDepth
                                : RreaRngChannel::ElectronContinuationOpticalDepth;
                            RreaRngChannel const competing_channel = draw_event_ordinal == 0U
                                ? RreaRngChannel::ElectronCompetingChannel
                                : RreaRngChannel::ElectronContinuationChannel;
                            return std::pair<amrex::Real, amrex::Real>{
                                RreaRng::Uniform01(RreaRngKey{
                                            coupling.RngSeed(),
                                            rng_particle_id,
                                            static_cast<std::uint64_t>(std::max(step, 0)),
                                            interaction_rng_index,
                                            static_cast<std::uint64_t>(optical_depth_channel)}),
                                RreaRng::Uniform01(RreaRngKey{
                                            coupling.RngSeed(),
                                            rng_particle_id,
                                            static_cast<std::uint64_t>(std::max(step, 0)),
                                            interaction_rng_index,
                                            static_cast<std::uint64_t>(competing_channel)})};
                        },
                        [&](amrex::Real sampled_optical_depth,
                            amrex::Real invert_begin_fraction,
                            amrex::Real invert_end_fraction) {
                            return fraction_at_material_optical_depth(
                                material_intervals,
                                transport_path,
                                invert_begin_fraction,
                                invert_end_fraction,
                                sampled_optical_depth,
                                total_inverse_length);
                        },
                        [&](amrex::Real segment_begin_fraction,
                            amrex::Real segment_end_fraction,
                            amrex::Real frozen_energy_eV) {
                            return apply_electron_continuous_segment(
                                segment_begin_fraction,
                                segment_end_fraction,
                                frozen_energy_eV);
                        },
                        [&](amrex::Real path_fraction) {
                            mark_electron_stopped_at(path_fraction);
                        },
                        [&](amrex::Real point_event_fraction) {
                            position_at_fraction(
                                point_event_fraction,
                                event_x,
                                event_y,
                                event_z,
                                event_r);
                        },
                        [&](int channel, amrex::Real channel_energy_eV) {
                            auto const coefficients = tables.ElectronTransportCoefficients(
                                channel_energy_eV, amrex::Real(1.0));
                            if (channel == 0) {
                                return hard_moller_discrete_enabled
                                    && RreaHardMollerChannelOpen(
                                        channel_energy_eV, hard_moller_threshold_eV)
                                    && coefficients.hard_moller_inverse_m > amrex::Real(0.0);
                            }
                            if (channel == 1) {
                                return RreaElectronHardBremsChannelOpen(
                                        channel_energy_eV, coupling.PhotonCutoffEv())
                                    && coefficients.tracked_brems_inverse_m > amrex::Real(0.0);
                            }
                            return false;
                        },
                        [&](int channel, amrex::Real event_fraction) {
                    if (channel == 0) {
                        amrex::Real const primary_before_moller_eV = kinetic_energy_eV;
                        amrex::Real secondary_energy_eV =
                            tables.SampleMollerSecondaryEnergy(
                                primary_before_moller_eV,
                                RreaRng::Uniform01(RreaRngKey{
                                    coupling.RngSeed(),
                                    rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    interaction_rng_index,
                                    static_cast<std::uint64_t>(RreaRngChannel::ElectronHardMollerEnergy)}));
                        auto const& sensitivity = rrea::DebugTransportSensitivityOptions();
                        if (sensitivity.enable) {
                            amrex::Real const excess_eV = amrex::max(
                                amrex::Real(0.0),
                                secondary_energy_eV - hard_moller_threshold_eV);
                            secondary_energy_eV = hard_moller_threshold_eV
                                + sensitivity.hard_moller_secondary_excess_energy
                                    * excess_eV;
                        }
                        secondary_energy_eV = amrex::min(
                            secondary_energy_eV,
                            amrex::Real(0.5) * primary_before_moller_eV);
                        secondary_energy_eV = amrex::max(
                            secondary_energy_eV,
                            hard_moller_threshold_eV);
                        amrex::Real parent_dir_after_x = dir_x;
                        amrex::Real parent_dir_after_y = dir_y;
                        amrex::Real parent_dir_after_z = dir_z;
                        amrex::Real secondary_dir_x = dir_x;
                        amrex::Real secondary_dir_y = dir_y;
                        amrex::Real secondary_dir_z = dir_z;
                        RreaSampleMollerLabDirections(
                            dir_x,
                            dir_y,
                            dir_z,
                            primary_before_moller_eV,
                            secondary_energy_eV,
                            RreaRng::Uniform01(RreaRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                interaction_rng_index,
                                static_cast<std::uint64_t>(RreaRngChannel::ElectronHardMollerAzimuth)}),
                            parent_dir_after_x,
                            parent_dir_after_y,
                            parent_dir_after_z,
                            secondary_dir_x,
                            secondary_dir_y,
                            secondary_dir_z);
                        kinetic_energy_eV = amrex::max(
                            amrex::Real(0.0),
                            primary_before_moller_eV - secondary_energy_eV);
                        dir_x = parent_dir_after_x;
                        dir_y = parent_dir_after_y;
                        dir_z = parent_dir_after_z;
                        fx.BeginGroup(RreaSecondaryProcess::HardMoller);
                        fx.RecordHardMollerEvent(particle_weight, secondary_energy_eV);
                        ++hard_moller_event_count;
                        hard_moller_secondary_energy_eV += secondary_energy_eV;
                        if (secondary_energy_eV >= coupling.LowEnergyCutoffEv()) {
                            fx.AddElectron(KineticElectronSpawn{
                                event_x,
                                event_y,
                                event_z,
                                secondary_dir_x,
                                secondary_dir_y,
                                secondary_dir_z,
                                particle_weight,
                                secondary_energy_eV,
                                elapsed_fraction_at(event_fraction)});
                            fx.AccumulateIonizationEvent(
                                0,
                                event_r,
                                event_z,
                                particle_weight,
                                secondary_energy_eV,
                                secondary_energy_eV);
                            fx.RecordTransportIonization(
                                particle_weight,
                                secondary_energy_eV,
                                false,
                                true);
                        } else {
                            // Dead while hard_moller_secondary_threshold_eV (100 keV)
                            // > low_energy_cutoff_eV (1 keV): sampled secondaries are
                            // >= threshold, so a sub-cutoff secondary cannot occur.
                            // Kept convention-correct (subcutoff_secondary_yield,
                            // e-/e+ transport review 2026-07 B3): primary pair with
                            // diagnostic energy 0, then the E/W_air thermalization
                            // cascade for the secondary's kinetic energy.
                            fx.AccumulateIonizationEvent(
                                0,
                                event_r,
                                event_z,
                                particle_weight,
                                secondary_energy_eV,
                                amrex::Real(0.0));
                            deposit_local_energy_as_ion_pairs(
                                fx,
                                event_r,
                                event_z,
                                particle_weight,
                                secondary_energy_eV);
                            fx.RecordTransportIonization(
                                particle_weight,
                                secondary_energy_eV,
                                true,
                                false);
                        }
                        fx.SetInteractionConservationClosure(
                            particle_weight,
                            primary_before_moller_eV,
                            kinetic_energy_eV);
                        fx.EndGroup();
                    } else if (channel == 1) {
                        amrex::Real const electron_energy_before_brems_eV = kinetic_energy_eV;
                        amrex::Real photon_energy_eV =
                            tables.SampleBremsstrahlungPhotonEnergy(
                                electron_energy_before_brems_eV,
                                RreaRng::Uniform01(RreaRngKey{
                                    coupling.RngSeed(),
                                    rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    interaction_rng_index,
                                    static_cast<std::uint64_t>(RreaRngChannel::BremsPhotonEnergy)}));
                        // photon_transport_fix_2026_07/brems_residual_clamp_only:
                        // clamp the sampled brems photon energy to the electron's
                        // kinetic energy WITHOUT depositing the clamped-off excess.
                        // The old branch deposited that residual locally while the
                        // electron only lost the clamped amount -> net energy from
                        // nothing.  Clamp-without-deposit is the conserving choice.
                        // The CDF interpolates group tips exactly to the primary
                        // energy, so the residual is normally 0/roundoff; a residual
                        // above 1e-6 relative signals a broken table -- warn once so
                        // it is visible instead of silently absorbed.
                        if (photon_energy_eV
                            > electron_energy_before_brems_eV * (amrex::Real(1.0) + amrex::Real(1.0e-6))) {
                            // thread_transport_2026_07: atomic once-flag; this
                            // warning can now fire from an OMP worker thread.
                            static std::atomic<bool> warned_brems_overshoot{false};
                            if (!warned_brems_overshoot.exchange(true)) {
                                amrex::Warning(
                                    "RREA electron brems: sampled photon energy exceeds the "
                                    "electron kinetic energy by > 1e-6 (clamped); "
                                    "check brems_photon_energy_cdf_air");
                            }
                        }
                        auto const brems_disposition =
                            RreaClassifyBremsEnergyDisposition(
                                electron_energy_before_brems_eV,
                                photon_energy_eV,
                                coupling.PhotonCutoffEv());
                        photon_energy_eV =
                            brems_disposition.photon_energy_eV;
                        amrex::Real const cos_theta =
                            tables.SampleBremsstrahlungCosTheta(
                                electron_energy_before_brems_eV,
                                RreaRng::Uniform01(RreaRngKey{
                                    coupling.RngSeed(),
                                    rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    interaction_rng_index,
                                    static_cast<std::uint64_t>(RreaRngChannel::BremsPhotonAngle)}));
                        amrex::Real photon_dir_x;
                        amrex::Real photon_dir_y;
                        amrex::Real photon_dir_z;
                        RreaSampleConeDirection(
                            dir_x,
                            dir_y,
                            dir_z,
                            cos_theta,
                            RreaRng::Uniform01(RreaRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                interaction_rng_index,
                                static_cast<std::uint64_t>(RreaRngChannel::BremsPhotonAzimuth)}),
                            photon_dir_x,
                            photon_dir_y,
                            photon_dir_z);
                        RreaApplyPhotonRecoilToChargedDirection(
                            electron_energy_before_brems_eV,
                            photon_energy_eV,
                            photon_dir_x,
                            photon_dir_y,
                            photon_dir_z,
                            dir_x,
                            dir_y,
                            dir_z);
                        kinetic_energy_eV =
                            brems_disposition.parent_energy_after_eV;
                        fx.BeginGroup(RreaSecondaryProcess::Bremsstrahlung);
                        fx.RecordBremsPhoton(particle_weight, photon_energy_eV);
                        if (brems_disposition.commit_photon) {
                            fx.AddPhoton(PhotonSpawn{
                                event_x,
                                event_y,
                                event_z,
                                photon_dir_x,
                                photon_dir_y,
                                photon_dir_z,
                                particle_weight,
                                photon_energy_eV,
                                elapsed_fraction_at(event_fraction)});
                        } else if (
                            brems_disposition.local_deposit_energy_eV
                            > amrex::Real(0.0)) {
                            deposit_local_energy_as_ion_pairs(
                                fx,
                                event_r,
                                event_z,
                                particle_weight,
                                brems_disposition
                                    .local_deposit_energy_eV);
                        }
                        fx.SetInteractionConservationClosure(
                            particle_weight,
                            electron_energy_before_brems_eV,
                            kinetic_energy_eV);
                        fx.EndGroup();
                    }
                            return true;
                        });
                    },
                    [&] { return terminated_mid_chord; },
                    [&](std::uint64_t subcycle,
                        amrex::Real subcycle_begin,
                        amrex::Real subcycle_end) {
                        return finish_interleaved_substep(
                            subcycle, subcycle_begin, subcycle_end,
                            substep_field, substep_dt_s);
                    },
                    // Commit this microchord: the next one is rebuilt from here, along
                    // whatever direction the scattering above left behind.  A refused
                    // endpoint is one the next chord would have been built from while
                    // lying outside the half-open domain, so it becomes an escape.
                    [&](amrex::Real subcycle_end) {
                        return RreaAdvanceRunningChargedPosition(
                            transport_path,
                            subcycle_end,
                            geom.ProbLo(0),
                            geom.ProbHi(0),
                            geom.ProbLo(1),
                            geom.ProbHi(1),
                            run_x,
                            run_y,
                            run_z);
                    },
                    [&] { return transport_path.exits_domain; });
                if (exited_domain) {
                    charged_parent_escape =
                        RreaClippedTransportEscapePolicyForPath(
                            transport_path,
                            std::hypot(
                                transport_path.end_x_m,
                                transport_path.end_y_m),
                            transport_path.end_z_m);
                }
                // T4.8: the demotion gate gets ONE evaluation, after the loop, on
                // the density actually traversed and (below) the field at the point
                // the electron actually reached.  It is deliberately NOT hoisted
                // into the substep loop: a per-substep gate would be dt-dependent,
                // which is the defect the dt fix closed.
                if (transported_length_m > amrex::Real(0.0)) {
                    particle_density_ratio =
                        transported_density_path_m / transported_length_m;
                }
                // run_* is the last COMMITTED point, which is always in-domain: a
                // refused commit leaves it where it was, so this gather can never
                // leave the field cache's halo.
                amrex::Real const endpoint_r_m = std::hypot(run_x, run_y);
                RreaFieldSample const endpoint_field =
                    coupling.GatherFieldRZ(0, endpoint_r_m, run_z);
                amrex::Real const endpoint_radial_cos =
                    endpoint_r_m > amrex::Real(0.0)
                    ? run_x / endpoint_r_m
                    : amrex::Real(1.0);
                amrex::Real const endpoint_radial_sin =
                    endpoint_r_m > amrex::Real(0.0)
                    ? run_y / endpoint_r_m
                    : amrex::Real(0.0);
                amrex::Real const e_parallel_final_v_per_m =
                    -(endpoint_field.er_v_per_m
                        * (dir_x * endpoint_radial_cos
                           + dir_y * endpoint_radial_sin)
                      + endpoint_field.ez_v_per_m * dir_z);
                amrex::Real const threshold_v_per_m =
                    amrex::max(
                        tables.RunawayThresholdField(particle_density_ratio),
                        tables.ElectronEffectiveDrag(
                            amrex::max(kinetic_energy_eV, coupling.LowEnergyCutoffEv()),
                            particle_density_ratio));
                bool const below_transport_cutoff =
                    kinetic_energy_eV < coupling.LowEnergyCutoffEv();
                // dt_fix_2026_07 (P0): the gate is direction-free and
                // idempotent -- a property of (K, position) only -- so a fine
                // dt evaluates it more often WITHOUT changing per-generation
                // survival.  The test is intentionally independent of the
                // stochastic post-scattering direction.
                bool const low_energy_nonrunaway =
                    RreaLowEnergyNonrunawayFieldMagnitudeGate(
                        kinetic_energy_eV,
                        hard_moller_threshold_eV,
                        std::hypot(
                            endpoint_field.er_v_per_m,
                            endpoint_field.ez_v_per_m),
                        threshold_v_per_m);
                // This diagnostic column historically represented the energy
                // after all continuous loss but before discrete transfers.  The
                // operators are now causally interleaved, so retain the same
                // ledger identity as initial kinetic energy minus the summed
                // continuous loss while kinetic_energy_eV is the true final state.
                amrex::Real const kinetic_energy_after_continuous_eV = amrex::max(
                    amrex::Real(0.0),
                    kinetic_energy_before_continuous_eV - drag_loss_eV);
                maybe_print_transport_energy_ledger(
                    step,
                    rng_particle_id,
                    particle_weight,
                    // The point the electron actually reached; the pre-push
                    // point would pair a stale position with endpoint fields.
                    endpoint_r_m,
                    run_z,
                    particle_density_ratio,
                    kinetic_energy_before_continuous_eV,
                    kinetic_energy_after_continuous_eV,
                    kinetic_energy_eV,
                    // The ledger carries the field work actually APPLIED to
                    // the running state (sum of the Strang halves).
                    applied_field_work_eV,
                    drag_loss_eV,
                    collision_loss_eV,
                    hard_moller_table_loss_eV,
                    hard_moller_expected_weight,
                    hard_moller_event_count,
                    hard_moller_secondary_energy_eV,
                    e_parallel_final_v_per_m,
                    threshold_v_per_m);

                // Escape wins.  A mid-chord termination only overrides the
                // resolver when the electron never actually left: escape is now a
                // FACT (a microchord left the domain) rather than the driver
                // chord's prediction, so the two can be ordered honestly.
                auto const terminal_disposition =
                    RreaResolveChargedTransportTerminal(
                        exited_domain,
                        terminated_mid_chord,
                        RreaChargedTerminalDisposition::ElectronDemotion,
                        /*positron=*/false,
                        below_transport_cutoff,
                        low_energy_nonrunaway);
                if (terminal_disposition
                    == RreaChargedTerminalDisposition::Escape) {
                    // All in-domain stopping and sampled discrete events have
                    // been booked.  WarpX owns geometric overshoots; RREA owns
                    // exact half-open upper-face invalidation.  Neither may be
                    // demoted at the excluded endpoint.
                    amrex::Real const u_mag =
                        proper_velocity_from_kinetic_energy_ev(kinetic_energy_eV);
                    ux_data[ip] = static_cast<amrex::ParticleReal>(u_mag * dir_x);
                    uy_data[ip] = static_cast<amrex::ParticleReal>(u_mag * dir_y);
                    uz_data[ip] = static_cast<amrex::ParticleReal>(u_mag * dir_z);
                    commit_charged_escape();
                    continue;
                }

                // Only below-threshold, locally nonrunaway particles are handed
                // to the mesh; freshly-created above-cutoff knock-on electrons
                // remain in kinetic transport.
                if (terminal_disposition
                    == RreaChargedTerminalDisposition::ElectronDemotion) {
                    // demoted_energy_deposit_fix: a demoted electron can carry
                    // up to the hard-Moller threshold (~100 keV) of kinetic
                    // energy; physically it ionizes ~K/W_air pairs within a
                    // sub-metre range before thermalizing.  Deposit that
                    // energy locally instead of dropping it;
                    // energy 0 in the mesh diagnostic avoids double counting.
                    // dt_fix_2026_07: a mid-chord termination deposits at the
                    // true in-domain stopping position, not the far endpoint.
                    // Not the pre-push point and not WarpX's straight-line
                    // endpoint: where the electron actually ended up.
                    amrex::Real const demotion_r_m =
                        terminated_mid_chord ? mid_chord_r_m : endpoint_r_m;
                    amrex::Real const demotion_z_m =
                        terminated_mid_chord ? mid_chord_z_m : run_z;
                    fx.BeginGroup(RreaSecondaryProcess::LowEnergyDemotion, true);
                    fx.AccumulateLowEnergyElectron(
                        0,
                        demotion_r_m,
                        demotion_z_m,
                        particle_weight,
                        amrex::Real(0.0));
                    deposit_local_energy_as_ion_pairs(
                        fx,
                        demotion_r_m,
                        demotion_z_m,
                        particle_weight,
                        kinetic_energy_eV);
                    fx.SetInteractionConservationClosure(
                        particle_weight, kinetic_energy_eV, amrex::Real(0.0));
                    fx.EndGroup();
                    amrex::Real const u_mag =
                        proper_velocity_from_kinetic_energy_ev(kinetic_energy_eV);
                    ux_data[ip] = static_cast<amrex::ParticleReal>(u_mag * dir_x);
                    uy_data[ip] = static_cast<amrex::ParticleReal>(u_mag * dir_y);
                    uz_data[ip] = static_cast<amrex::ParticleReal>(u_mag * dir_z);
                    particle_id.make_invalid();
                    fx.invalidated = true;
                    continue;
                }

                amrex::Real const u_mag =
                    proper_velocity_from_kinetic_energy_ev(kinetic_energy_eV);
                ux_data[ip] = static_cast<amrex::ParticleReal>(u_mag * dir_x);
                uy_data[ip] = static_cast<amrex::ParticleReal>(u_mag * dir_y);
                uz_data[ip] = static_cast<amrex::ParticleReal>(u_mag * dir_z);
                // RREA owns the trajectory, so hand WarpX the point the electron
                // actually reached.  z is written from run_z, which is exactly the
                // z the plane-crossing scan ended at: the signed-flux half-open
                // rule only composes for segments chained end to end, and step
                // n+1 re-captures prev_z from this stored value, so any gap here
                // double-counts every C&D plane inside it -- and M is read off the
                // cumulative net.  theta must be written with r or the Cartesian
                // identity rotates against (dir_x, dir_y).
                r_data[ip] = static_cast<amrex::ParticleReal>(endpoint_r_m);
                theta_data[ip] = static_cast<amrex::ParticleReal>(
                    std::atan2(run_y, run_x));
                z_data[ip] = static_cast<amrex::ParticleReal>(run_z);
                fx.repositioned = true;
            }
            }  // omp parallel chunk loop

            // thread_transport_2026_07: deterministic merge in chunk order.
            for (auto& fx : chunk_fx) {
                pending_side_effects.AppendGroupsFrom(fx);
                invalidated_particles = invalidated_particles || fx.invalidated;
                repositioned_electrons = repositioned_electrons || fx.repositioned;
            }
        }
#else
        amrex::Abort("RREA MC/PIC v2 production transport currently requires WarpX RZ");
#endif
        trace_transport_phase(
            "electron.done", step, time_s, pending_side_effects.groups.size());
#if defined(WARPX_DIM_RZ)
            auto& photons =
                warpx.GetPartContainer().GetParticleContainerFromName(coupling.PhotonSpeciesName());
            PreviousRzComponentIndices const photon_previous =
                require_previous_rz_components(photons, coupling.PhotonSpeciesName());
            // photon_transport_fix_2026_07/photon_interaction_point (FIX-4A): set when
            // a surviving Compton photon is repositioned to its (mid-flight)
            // interaction point + remaining path; drives a collective Redistribute
            // after the loop since the move can cross a tile/box boundary.
            for (WarpXParIter pti(photons, 0); pti.isValid(); ++pti) {
                auto& tile = pti.GetParticleTile();
                auto& attribs = pti.GetAttribs();
                auto* const r_data = attribs[PIdx::r].dataPtr();
                auto* const z_data = attribs[PIdx::z].dataPtr();
                auto* const w_data = attribs[PIdx::w].dataPtr();
                auto* const ux_data = attribs[PIdx::ux].dataPtr();
                auto* const uy_data = attribs[PIdx::uy].dataPtr();
                auto* const uz_data = attribs[PIdx::uz].dataPtr();
                auto* const theta_data = attribs[PIdx::theta].dataPtr();
                auto* const previous_r_data = pti.GetAttribs(photon_previous.r).dataPtr();
                auto* const previous_z_data = pti.GetAttribs(photon_previous.z).dataPtr();
                auto* const previous_theta_data = pti.GetAttribs(photon_previous.theta).dataPtr();
                long const np = pti.numParticles();
                // Same transactional, per-chunk logging as the electron loop.
                constexpr long transport_chunk_size = 64;
                long const n_chunks =
                    (np + transport_chunk_size - 1) / transport_chunk_size;
                std::vector<TransportSideEffects> chunk_fx(
                    static_cast<std::size_t>(std::max<long>(n_chunks, 0)));
#ifdef AMREX_USE_OMP
            int const transport_num_threads =
                (coupling.TransportOmpThreads() > 0)
                    ? coupling.TransportOmpThreads()
                    : omp_get_max_threads();
#pragma omp parallel for schedule(static) num_threads(transport_num_threads) if(transport_num_threads > 1)
#endif
                for (long chunk = 0; chunk < n_chunks; ++chunk) {
                TransportSideEffects& fx = chunk_fx[static_cast<std::size_t>(chunk)];
                long const ip_begin = chunk * transport_chunk_size;
                long const ip_end = std::min(np, ip_begin + transport_chunk_size);
                for (long ip = ip_begin; ip < ip_end; ++ip) {
                auto particle_id = tile.id(static_cast<int>(ip));
                if (!particle_id.is_valid()) {
                    continue;
                }
                    std::uint64_t transaction_parent_key =
                        static_cast<std::uint64_t>(std::llabs(static_cast<amrex::Long>(particle_id)))
                        ^ (static_cast<std::uint64_t>(tile.cpu(static_cast<int>(ip))) << 40);
                    fx.SetParentContext(
                        transaction_parent_key, RreaSecondarySpecies::Photon);
                    amrex::Real const particle_weight = w_data[ip];
                    amrex::Real photon_energy_eV =
                        std::sqrt(
                            ux_data[ip] * ux_data[ip]
                            + uy_data[ip] * uy_data[ip]
                            + uz_data[ip] * uz_data[ip]);
                    amrex::Real dir_x = ux_data[ip];
                    amrex::Real dir_y = uy_data[ip];
                    amrex::Real dir_z = uz_data[ip];
                    RreaNormalizeDirection(dir_x, dir_y, dir_z);
                    // Transport is called before WarpX deletes particles at an
                    // absorbing boundary.  Clip the captured pre-push/post-push
                    // chord and use only its in-domain part for optical depth and
                    // deposits.  This replaces the former c*dt backtracking, which
                    // silently skipped the final segment of escaping photons.
                    if (previous_r_data[ip] > geom.ProbHi(0)
                            + amrex::Real(1.0e-9) * geom.ProbHi(0)
                        || previous_z_data[ip] < geom.ProbLo(1)
                            - amrex::Real(1.0e-9)
                        || previous_z_data[ip] > geom.ProbHi(1)
                            + amrex::Real(1.0e-9) * geom.ProbHi(1)) {
                        std::ostringstream survivor;
                        survivor << std::setprecision(17)
                            << "RREA photon survived outside the domain: prev_r="
                            << previous_r_data[ip]
                            << " prev_z=" << previous_z_data[ip]
                            << " r=" << r_data[ip] << " z=" << z_data[ip]
                            << " w=" << w_data[ip]
                            << " E_eV=" << photon_energy_eV
                            << " id=" << static_cast<amrex::Long>(
                                tile.id(static_cast<int>(ip)))
                            << " cpu=" << tile.cpu(static_cast<int>(ip))
                            << " step=" << step;
                        amrex::Abort(survivor.str());
                    }
                    RreaTransportPathSegment transport_path = ClipRzTransportPath(
                        previous_r_data[ip],
                        previous_theta_data[ip],
                        previous_z_data[ip],
                        r_data[ip],
                        theta_data[ip],
                        z_data[ip],
                        geom.ProbLo(0),
                        geom.ProbHi(0),
                        geom.ProbLo(1),
                        geom.ProbHi(1),
                        periodic_z);
                    std::uint64_t photon_event_ordinal = 0;
                    amrex::Real elapsed_path_start_fraction = amrex::Real(0.0);
                    static constexpr amrex::Real light_speed_m_per_s =
                        kRreaSpeedOfLightMPerS;
                    while (true) {
                    if (photon_event_ordinal >= kRreaTransientEventCapacity) {
                        amrex::Abort(
                            "RREA photon repeated-hazard event ordinal overflow; "
                            "the uncommitted transaction is rejected");
                    }
                    RreaEndpointEscapePolicy const endpoint_escape =
                        RreaClippedTransportEscapePolicyForPath(
                            transport_path,
                            std::hypot(
                                transport_path.end_x_m,
                                transport_path.end_y_m),
                            transport_path.end_z_m);
                    amrex::Real const ds_m = transport_path.in_domain_length_m;
                    amrex::Real const density_path_m = density_integrated_path_m(
                        coupling,
                        transport_path,
                        transport_path.in_domain_end_fraction,
                        density_ratio);
                    if (particle_weight <= amrex::Real(0.0)
                        || photon_energy_eV < coupling.PhotonCutoffEv()) {
                        fx.BeginGroup(RreaSecondaryProcess::LowEnergyDemotion, true);
                        amrex::Real x_deposit = amrex::Real(0.0);
                        amrex::Real y_deposit = amrex::Real(0.0);
                        amrex::Real z_deposit = amrex::Real(0.0);
                        // A photon already below the production cutoff does not
                        // propagate.  Deposit at its captured path start, never
                        // at a clipped absorbing endpoint that lies on the
                        // excluded upper face.
                        transport_path.PointAtFullPathFraction(
                            transport_path.in_domain_begin_fraction,
                            x_deposit,
                            y_deposit,
                            z_deposit);
                        deposit_local_energy_as_ion_pairs(fx,
                            std::hypot(x_deposit, y_deposit),
                            z_deposit,
                            amrex::max(particle_weight, amrex::Real(0.0)),
                            photon_energy_eV);
                        if (particle_weight > amrex::Real(0.0)) {
                            fx.SetInteractionConservationClosure(
                                particle_weight,
                                photon_energy_eV,
                                amrex::Real(0.0));
                        } else {
                            fx.SetExplicitZeroConservationClosure();
                        }
                        fx.EndGroup();
                        particle_id.make_invalid();
                        fx.invalidated = true;
                        break;
                    }

                    // photon_transport_fix_2026_07/rng_rank_disambiguation:
                    // AMReX particle ids are unique only per rank ((id, cpu) is the
                    // unique pair); fold the particle's birth rank cpu() into the
                    // upper bits so distinct particles on different ranks never share
                    // an RNG stream.  cpu()==0 leaves the key numerically unchanged,
                    // so single-rank runs are bit-identical with pre-fix results.
                    // Use the particle's own stored cpu() (stable under
                    // redistribution), NOT ParallelDescriptor::MyProc().
                    std::uint64_t const rng_particle_id = transaction_parent_key;
                    auto commit_no_event_photon_escape = [&]() {
                        amrex::Real endpoint_x = amrex::Real(0.0);
                        amrex::Real endpoint_y = amrex::Real(0.0);
                        amrex::Real endpoint_z = amrex::Real(0.0);
                        transport_path.PointAtFullPathFraction(
                            transport_path.in_domain_end_fraction,
                            endpoint_x, endpoint_y, endpoint_z);
                        r_data[ip] = static_cast<amrex::ParticleReal>(
                            std::hypot(endpoint_x, endpoint_y));
                        theta_data[ip] = static_cast<amrex::ParticleReal>(
                            std::atan2(endpoint_y, endpoint_x));
                        z_data[ip] = static_cast<amrex::ParticleReal>(
                            transport_path.WrapZ(endpoint_z));
                        if (!endpoint_escape.escapes) {
                            return;
                        }
                        fx.BeginGroup(
                            RreaSecondaryProcess::PhotonEscape,
                            /*remove_parent=*/true,
                            endpoint_escape.ParentStillValidAtPreflight());
                        fx.RecordPhotonEscape(particle_weight, photon_energy_eV);
                        fx.AddEscapedConservationEnergy(
                            particle_weight, photon_energy_eV);
                        fx.SetInteractionConservationClosure(
                            particle_weight,
                            photon_energy_eV,
                            amrex::Real(0.0));
                        fx.EndGroup();
                        if (endpoint_escape.invalidate_parent_in_rrea) {
                            // The raw endpoint was replaced by the clipped
                            // endpoint above, so make every recorded escape
                            // atomic with parent removal before the alive-energy
                            // diagnostic and collective cap preflight.
                            particle_id.make_invalid();
                            fx.invalidated = true;
                        }
                    };
                    if (ds_m <= amrex::Real(0.0)) {
                        commit_no_event_photon_escape();
                        break;
                    }
                    amrex::Real const photon_mfp_stp =
                        tables.PhotonFeedbackMeanFreePath(
                            photon_energy_eV,
                            amrex::Real(1.0));
                    amrex::Real const photon_tau =
                        density_path_m / photon_mfp_stp;
                    // Each pass samples one exact exponential optical depth on
                    // the currently remaining chord.  A surviving Compton
                    // state rebuilds its rates and returns through this loop;
                    // terminal photoelectric/pair states never do.
                    bool const optical_depth_cap_violation = false;
                    std::uint64_t const subcycles = 1;
                    amrex::Real const table_guard_fraction =
                        v3_table_guard_fraction(
                            amrex::Real(0.0), photon_energy_eV, amrex::Real(0.0),
                            electron_guard_max_eV, photon_guard_max_eV, positron_guard_max_eV);
                    bool const strict_abort =
                        m_config.strict_transport_guards
                        && (optical_depth_cap_violation
                        || table_guard_fraction > amrex::Real(1.0));
                    fx.RecordTransportGuardMetrics(
                        amrex::Real(0.0),
                        amrex::Real(0.0),
                        amrex::Real(0.0),
                        photon_tau / static_cast<amrex::Real>(subcycles),
                        amrex::Real(0.0),
                        subcycles,
                        amrex::Real(0.0),
                        photon_energy_eV,
                        amrex::Real(0.0),
                        table_guard_fraction,
                        optical_depth_cap_violation,
                        strict_abort);
                    abort_if_strict_guard_failed(
                        m_config,
                        optical_depth_cap_violation,
                        table_guard_fraction);
                    // Sample one exponential optical depth over the complete
                    // clipped chord.  This is independent of the diagnostic
                    // subcycle partition and is exact for the step's sampled
                    // density/rate, unlike repeated Bernoulli trials followed by
                    // a uniform-within-substep interaction point.
                    auto const live_event_index = RreaTryLiveHazardRngIndex(
                        RreaSecondarySpecies::Photon,
                        0U, photon_event_ordinal);
                    if (!live_event_index.valid) {
                        amrex::Abort(
                            "RREA photon repeated-hazard RNG index overflow; "
                            "the uncommitted transaction is rejected");
                    }
                    std::uint64_t const interaction_rng_index =
                        live_event_index.value;
                    RreaRngChannel const optical_depth_channel =
                        photon_event_ordinal == 0U
                        ? RreaRngChannel::PhotonInteraction
                        : RreaRngChannel::PhotonContinuationOpticalDepth;
                    amrex::Real const interact_draw = RreaRng::Uniform01(RreaRngKey{
                        coupling.RngSeed(),
                        rng_particle_id,
                        static_cast<std::uint64_t>(std::max(step, 0)),
                        interaction_rng_index,
                        static_cast<std::uint64_t>(optical_depth_channel)});
                    RreaRemainingSegmentHazard const hazard =
                        RreaResolveRemainingSegmentHazard(
                            {photon_tau, amrex::Real(0.0), amrex::Real(0.0)},
                            1,
                            transport_path.in_domain_begin_fraction,
                            transport_path.in_domain_end_fraction,
                            interact_draw,
                            amrex::Real(0.0),
                            [&](amrex::Real sampled_optical_depth) {
                                amrex::Real const target_density_path_m =
                                    sampled_optical_depth * photon_mfp_stp;
                                return fraction_at_density_integrated_path_m(
                                    coupling,
                                    transport_path,
                                    target_density_path_m,
                                    density_ratio);
                            });
                    if (!hazard.selection.event) {
                        commit_no_event_photon_escape();
                        break;
                    }
                    amrex::Real const full_path_fraction =
                        hazard.event_fraction;
                    amrex::Real const interaction_distance_m =
                        transport_path.full_length_m
                        * (full_path_fraction
                            - transport_path.in_domain_begin_fraction);
                    amrex::Real x_particle = amrex::Real(0.0);
                    amrex::Real y_particle = amrex::Real(0.0);
                    amrex::Real z_particle = amrex::Real(0.0);
                    transport_path.PointAtFullPathFraction(
                        full_path_fraction, x_particle, y_particle, z_particle);
                    // A scatter changes whether the photon would have reached
                    // the old absorbing-boundary intersection.  Preserve the
                    // unused geometric distance from the complete WarpX push,
                    // then clip the new chord independently below.  Using the
                    // old in-domain remainder would shorten inward-scattered
                    // photons merely because their unscattered trajectory
                    // would have escaped.
                    amrex::Real const remaining_m = amrex::max(
                        amrex::Real(0.0),
                        transport_path.full_length_m - interaction_distance_m);
                    amrex::Real const birth_elapsed_step_fraction = amrex::min(
                        amrex::Real(1.0),
                        elapsed_path_start_fraction
                            + interaction_distance_m
                                / amrex::max(
                                    light_speed_m_per_s * dt_s,
                                    std::numeric_limits<amrex::Real>::min()));
                    bool repeat_compton_hazard = false;
                    RreaTransportPathSegment next_compton_path;
                    amrex::Real next_compton_elapsed_fraction =
                        birth_elapsed_step_fraction;
                    amrex::Real const r_particle = std::hypot(x_particle, y_particle);
                    RreaRngChannel const photon_channel_rng =
                        photon_event_ordinal == 0U
                        ? RreaRngChannel::PhotonChannel
                        : RreaRngChannel::PhotonContinuationChannel;
                    RreaPhotonChannel const channel =
                        tables.SamplePhotonChannel(
                            photon_energy_eV,
                                RreaRng::Uniform01(RreaRngKey{
                                    coupling.RngSeed(),
                                    rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    interaction_rng_index,
                                    static_cast<std::uint64_t>(photon_channel_rng)}));
                    if (channel == RreaPhotonChannel::Compton) {
                        amrex::Real const incident_photon_energy_eV =
                            photon_energy_eV;
                        auto const state = tables.SampleComptonKleinNishinaFinalState(
                            photon_energy_eV,
                            RreaRng::Uniform01(RreaRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                interaction_rng_index,
                                static_cast<std::uint64_t>(RreaRngChannel::ComptonRecoil)}),
                            RreaRng::Uniform01(RreaRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                interaction_rng_index,
                                static_cast<std::uint64_t>(RreaRngChannel::ComptonScatter)}));
                        amrex::Real new_dir_x;
                        amrex::Real new_dir_y;
                        amrex::Real new_dir_z;
                        RreaSampleConeDirection(
                            dir_x,
                            dir_y,
                            dir_z,
                            state.cos_theta,
                            RreaRng::Uniform01(RreaRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                interaction_rng_index,
                                static_cast<std::uint64_t>(RreaRngChannel::ComptonScatterAzimuth)}),
                            new_dir_x,
                            new_dir_y,
                            new_dir_z);
                        amrex::Real recoil_dir_x = photon_energy_eV * dir_x
                            - state.scattered_photon_energy_eV * new_dir_x;
                        amrex::Real recoil_dir_y = photon_energy_eV * dir_y
                            - state.scattered_photon_energy_eV * new_dir_y;
                        amrex::Real recoil_dir_z = photon_energy_eV * dir_z
                            - state.scattered_photon_energy_eV * new_dir_z;
                        RreaNormalizeDirection(recoil_dir_x, recoil_dir_y, recoil_dir_z);
                        bool const compton_recoil_kinetic =
                            state.recoil_electron_energy_eV >= coupling.LowEnergyCutoffEv();
                        fx.BeginGroup(
                            RreaSecondaryProcess::Compton,
                            state.scattered_photon_energy_eV < coupling.PhotonCutoffEv());
                        if (compton_recoil_kinetic) {
                            fx.AddElectron(KineticElectronSpawn{
                                x_particle,
                                y_particle,
                                z_particle,
                                recoil_dir_x,
                                recoil_dir_y,
                                recoil_dir_z,
                                particle_weight,
                                state.recoil_electron_energy_eV,
                                birth_elapsed_step_fraction});
                            fx.AccumulateIonizationEvent(
                                0,
                                r_particle,
                                z_particle,
                                particle_weight,
                                state.recoil_electron_energy_eV,
                                state.recoil_electron_energy_eV);
                        } else {
                            // photon_transport_fix_2026_07/subcutoff_secondary_yield:
                            // the primary ionization that freed this sub-cutoff recoil
                            // is one pair (diagnostic energy 0 to avoid double-counting);
                            // its kinetic energy then thermalizes into E/W_air cascade
                            // pairs.  The low-energy fluid consumes mesh carriers at
                            // face value (no E/W_air multiplication), so without the
                            // cascade deposit the yield was undercounted by up to
                            // ~E_cutoff/W_air (~29x).
                            fx.AccumulateIonizationEvent(
                                0,
                                r_particle,
                                z_particle,
                                particle_weight,
                                state.recoil_electron_energy_eV,
                                amrex::Real(0.0));
                            deposit_local_energy_as_ion_pairs(fx,
                                r_particle,
                                z_particle,
                                particle_weight,
                                state.recoil_electron_energy_eV);
                        }
                        fx.RecordTransportIonization(
                            particle_weight,
                            amrex::Real(0.0),
                            !compton_recoil_kinetic,
                            compton_recoil_kinetic);
                        auto const photon_flow = RreaComptonPhotonEnergyFlow(
                            state.recoil_electron_energy_eV,
                            state.scattered_photon_energy_eV,
                            coupling.LowEnergyCutoffEv(),
                            coupling.PhotonCutoffEv());
                        fx.RecordComptonInteraction(
                            particle_weight,
                            photon_energy_eV,
                            state.recoil_electron_energy_eV,
                            state.scattered_photon_energy_eV,
                            photon_flow.charged_kinetic_rest_mass_eV,
                            photon_flow.local_recoil_binding_subcutoff_eV);
                        photon_energy_eV = state.scattered_photon_energy_eV;
                        if (photon_energy_eV >= coupling.PhotonCutoffEv()) {
                            dir_x = new_dir_x;
                            dir_y = new_dir_y;
                            dir_z = new_dir_z;
                            ux_data[ip] = static_cast<amrex::ParticleReal>(photon_energy_eV * new_dir_x);
                            uy_data[ip] = static_cast<amrex::ParticleReal>(photon_energy_eV * new_dir_y);
                            uz_data[ip] = static_cast<amrex::ParticleReal>(photon_energy_eV * new_dir_z);
                            // photon_transport_fix_2026_07/photon_interaction_point
                            // (FIX-4A): the scattered photon interacted mid-flight, so
                            // it continues from the interaction point along the new
                            // direction for the remaining path.  Write back the RZ
                            // (r, theta, z) position; the move can cross a tile/box
                            // boundary, so flag a collective Redistribute after the loop.
                            {
                                amrex::Real const x_target =
                                    x_particle + new_dir_x * remaining_m;
                                amrex::Real const y_target =
                                    y_particle + new_dir_y * remaining_m;
                                amrex::Real const z_target =
                                    z_particle + new_dir_z * remaining_m;
                                amrex::Real const r_target =
                                    std::hypot(x_target, y_target);
                                RreaTransportPathSegment const continuation_path =
                                    ClipRzTransportPath(
                                        r_particle,
                                        std::atan2(y_particle, x_particle),
                                        z_particle,
                                        r_target,
                                        std::atan2(y_target, x_target),
                                        z_target,
                                        geom.ProbLo(0),
                                        geom.ProbHi(0),
                                        geom.ProbLo(1),
                                        geom.ProbHi(1),
                                        periodic_z);
                                amrex::Real x_new = amrex::Real(0.0);
                                amrex::Real y_new = amrex::Real(0.0);
                                amrex::Real z_new = amrex::Real(0.0);
                                 continuation_path.PointAtFullPathFraction(
                                     continuation_path.in_domain_end_fraction,
                                     x_new,
                                     y_new,
                                     z_new);
                                 amrex::Real const r_new = std::hypot(x_new, y_new);
                                 r_data[ip] = static_cast<amrex::ParticleReal>(r_new);
                                 theta_data[ip] = static_cast<amrex::ParticleReal>(std::atan2(y_new, x_new));
                                 z_data[ip] = static_cast<amrex::ParticleReal>(
                                     continuation_path.WrapZ(z_new));
                                 // The scattered photon remains transiently live
                                 // over the complete unused time.  Do not classify
                                 // an absorbing-boundary endpoint until the
                                 // continuation hazard has been sampled over its
                                 // in-domain prefix.
                                 next_compton_path = continuation_path;
                                 repeat_compton_hazard =
                                     remaining_m > amrex::Real(0.0);
                             }
                            fx.repositioned = true;
                        } else {
                            // The same coupled draw supplies recoil and the
                            // outgoing photon; if the photon falls below
                            // transport cutoff its residual energy is local.
                            deposit_local_energy_as_ion_pairs(fx,
                                r_particle,
                                z_particle,
                                particle_weight,
                                photon_energy_eV);
                            particle_id.make_invalid();
                            fx.invalidated = true;
                        }
                        if (fx.CurrentGroupRemovesParent()
                            && photon_energy_eV >= coupling.PhotonCutoffEv()) {
                            // A Compton survivor may spend its unused chord
                            // crossing an absorbing boundary.  Its energy is an
                            // explicit escape output of this same interaction.
                            fx.AddEscapedConservationEnergy(
                                particle_weight, photon_energy_eV);
                        }
                        fx.SetInteractionConservationClosure(
                            particle_weight,
                            incident_photon_energy_eV,
                            fx.CurrentGroupRemovesParent()
                                ? amrex::Real(0.0)
                                : photon_energy_eV);
                        fx.EndGroup();
                    } else if (channel == RreaPhotonChannel::Photoelectric) {
                        fx.BeginGroup(RreaSecondaryProcess::Photoelectric, true);
                        RreaPhotoelectricFinalState photo_state;
                        photo_state = tables.SamplePhotoelectricFinalState(
                            photon_energy_eV,
                            RreaRng::Uniform01(RreaRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                interaction_rng_index,
                                static_cast<std::uint64_t>(RreaRngChannel::Photoelectric)}));
                        amrex::Real const electron_energy_eV =
                            std::min(photo_state.photoelectron_energy_eV, photon_energy_eV);
                        bool const photoelectron_kinetic =
                            electron_energy_eV >= coupling.LowEnergyCutoffEv();
                        if (photoelectron_kinetic) {
                            amrex::Real electron_dir_x = dir_x;
                            amrex::Real electron_dir_y = dir_y;
                            amrex::Real electron_dir_z = dir_z;
                            // sauter_gavrila_photoelectron_angle_2026_07:
                            // forward-boosted Sauter-Gavrila polar angle about
                            // the incident photon direction, replacing the old
                            // isotropic cos = 2u-1.  The analytic inverse CDF
                            // consumes only the polar draw; the independent
                            // azimuth draw sets the cone azimuth.
                            amrex::Real const pe_polar_draw = RreaRng::Uniform01(RreaRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                interaction_rng_index,
                                static_cast<std::uint64_t>(RreaRngChannel::PhotoelectricAngle)});
                            amrex::Real const pe_azimuth_draw = RreaRng::Uniform01(RreaRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                interaction_rng_index,
                                static_cast<std::uint64_t>(RreaRngChannel::PhotoelectricAzimuth)});
                            RreaSampleConeDirection(
                                dir_x,
                                dir_y,
                                dir_z,
                                tables.SamplePhotoelectronCosTheta(
                                    electron_energy_eV, pe_polar_draw),
                                pe_azimuth_draw,
                                electron_dir_x,
                                electron_dir_y,
                                electron_dir_z);
                            fx.AddElectron(KineticElectronSpawn{
                                x_particle,
                                y_particle,
                                z_particle,
                                electron_dir_x,
                                electron_dir_y,
                                electron_dir_z,
                                particle_weight,
                                electron_energy_eV,
                                birth_elapsed_step_fraction});
                            fx.AccumulateIonizationEvent(
                                0,
                                r_particle,
                                z_particle,
                                particle_weight,
                                electron_energy_eV,
                                electron_energy_eV);
                        } else {
                            // photon_transport_fix_2026_07/subcutoff_secondary_yield:
                            // primary pair (diagnostic energy 0) + E/W_air cascade for the
                            // sub-cutoff photoelectron's kinetic energy.
                            fx.AccumulateIonizationEvent(
                                0,
                                r_particle,
                                z_particle,
                                particle_weight,
                                electron_energy_eV,
                                amrex::Real(0.0));
                            deposit_local_energy_as_ion_pairs(fx,
                                r_particle,
                                z_particle,
                                particle_weight,
                                electron_energy_eV);
                        }
                        fx.RecordTransportIonization(
                            particle_weight,
                            amrex::Real(0.0),
                            !photoelectron_kinetic,
                            photoelectron_kinetic);
                        // photon_transport_fix_2026_07/photoelectric_binding_closure:
                        // deposit the FULL binding energy locally, not just the
                        // tabulated relaxation energy.  If a subshell row had
                        // relaxation < binding the difference would silently vanish
                        // from the ledger; depositing binding closes it.  Relaxation
                        // is kept as a diagnostic on the final state.  Fluorescence
                        // transport is intentionally not modeled (air K-shell edges
                        // are < 1 keV, below the default photon cutoff), so treating
                        // all binding energy as local thermalization is exact here.
                        // For the current v4/v5 table relaxation == binding, so this
                        // is bit-identical -- the change is a robustness fix.
                        if (photo_state.binding_energy_eV > amrex::Real(0.0)) {
                            deposit_local_energy_as_ion_pairs(fx,
                                r_particle,
                                z_particle,
                                particle_weight,
                                photo_state.binding_energy_eV);
                        }
                        auto const photon_flow =
                            RreaPhotoelectricPhotonEnergyFlow(
                                electron_energy_eV,
                                photo_state.binding_energy_eV,
                                coupling.LowEnergyCutoffEv());
                        fx.RecordPhotoelectricInteraction(
                            particle_weight,
                            photon_energy_eV,
                            electron_energy_eV,
                            photo_state.binding_energy_eV,
                            photon_flow.charged_kinetic_rest_mass_eV,
                            photon_flow.local_recoil_binding_subcutoff_eV);
                        particle_id.make_invalid();
                        fx.invalidated = true;
                        fx.SetInteractionConservationClosure(
                            particle_weight,
                            photon_energy_eV,
                            amrex::Real(0.0));
                        fx.EndGroup();
                    } else if (channel == RreaPhotonChannel::PairNuclear
                               || channel == RreaPhotonChannel::PairTriplet) {
                        auto const pair_state = tables.SamplePairFinalState(
                            photon_energy_eV,
                            channel,
                            RreaRng::Uniform01(RreaRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                interaction_rng_index,
                                static_cast<std::uint64_t>(RreaRngChannel::PairInvariant)}),
                            RreaRng::Uniform01(RreaRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                interaction_rng_index,
                                static_cast<std::uint64_t>(RreaRngChannel::PairAngle)}),
                            RreaRng::Uniform01(RreaRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                interaction_rng_index,
                                static_cast<std::uint64_t>(RreaRngChannel::PairAzimuth)}),
                            RreaRng::Uniform01(RreaRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                interaction_rng_index,
                                static_cast<std::uint64_t>(RreaRngChannel::PairLeptonPolar)}),
                            RreaRng::Uniform01(RreaRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                interaction_rng_index,
                                static_cast<std::uint64_t>(RreaRngChannel::PairLeptonAzimuth)}));
                        if (!pair_state.valid) {
                            std::ostringstream message;
                            message << "Schema-6 sampled a pair-production channel without "
                                       "valid final-state phase space at "
                                    << std::setprecision(17) << photon_energy_eV
                                    << " eV (channel=" << static_cast<int>(channel)
                                    << "). The rate/final-state bundle is inconsistent; "
                                       "aborting before any SecondaryGroup commit.";
                            amrex::Abort(message.str());
                        }
                        if (channel == RreaPhotonChannel::PairTriplet
                            && (!pair_state.has_recoil_electron
                                || !pair_state.creates_target_ion)) {
                            amrex::Abort(
                                "RREA triplet final state omitted the recoil electron or "
                                "target-ion source; refusing a non-conserving event");
                        }
                        fx.BeginGroup(
                            pair_state.channel == RreaPhotonChannel::PairTriplet
                                ? RreaSecondaryProcess::PairTriplet
                                : RreaSecondaryProcess::PairNuclear,
                            true);

                        amrex::Real electron_dir_x;
                        amrex::Real electron_dir_y;
                        amrex::Real electron_dir_z;
                        RreaRotateLocalDirectionToAxis(
                            dir_x,
                            dir_y,
                            dir_z,
                            pair_state.electron_dir_x,
                            pair_state.electron_dir_y,
                            pair_state.electron_dir_z,
                            electron_dir_x,
                            electron_dir_y,
                            electron_dir_z);
                        amrex::Real positron_dir_x;
                        amrex::Real positron_dir_y;
                        amrex::Real positron_dir_z;
                        RreaRotateLocalDirectionToAxis(
                            dir_x,
                            dir_y,
                            dir_z,
                            pair_state.positron_dir_x,
                            pair_state.positron_dir_y,
                            pair_state.positron_dir_z,
                            positron_dir_x,
                            positron_dir_y,
                            positron_dir_z);

                        if (pair_state.electron_energy_eV >= coupling.LowEnergyCutoffEv()) {
                            fx.AddElectron(KineticElectronSpawn{
                                x_particle,
                                y_particle,
                                z_particle,
                                electron_dir_x,
                                electron_dir_y,
                                electron_dir_z,
                                particle_weight,
                                pair_state.electron_energy_eV,
                                birth_elapsed_step_fraction});
                        } else {
                            // Nuclear pair creation itself is charge-neutral and does not
                            // create an air positive ion.  Below-cutoff pair electrons go to
                            // the low-energy electron mesh even at exactly zero kinetic
                            // energy.  Dropping the zero-energy endpoint broke samplewise
                            // charge closure near threshold.
                            // subcutoff_secondary_yield convention (e-/e+ transport
                            // review 2026-07, B2): mesh diagnostic energy 0 (like the
                            // demote path) and the kinetic energy thermalizes into
                            // E/W_air cascade pairs -- previously it was recorded as a
                            // diagnostic only and produced no cascade carriers.
                            fx.AccumulateLowEnergyElectron(
                                0,
                                r_particle,
                                z_particle,
                                particle_weight,
                                amrex::Real(0.0));
                            if (pair_state.electron_energy_eV > amrex::Real(0.0)) {
                                deposit_local_energy_as_ion_pairs(fx,
                                    r_particle,
                                    z_particle,
                                    particle_weight,
                                    pair_state.electron_energy_eV);
                            }
                        }

                        if (pair_state.positron_energy_eV >= coupling.LowEnergyCutoffEv()) {
                            fx.AddPositron(KineticPositronSpawn{
                                x_particle,
                                y_particle,
                                z_particle,
                                positron_dir_x,
                                positron_dir_y,
                                positron_dir_z,
                                particle_weight,
                                pair_state.positron_energy_eV,
                                birth_elapsed_step_fraction});
                        } else {
                            // Do not silently drop a sub-cutoff e+.  Thermalize
                            // residual kinetic energy, create the annihilation
                            // positive-ion bookkeeping, and spawn/deposit the
                            // two 511 keV photons through the same policy used
                            // by transported positrons.
                            spawn_positron_annihilation(fx,
                                x_particle,
                                y_particle,
                                z_particle,
                                r_particle,
                                z_particle,
                                positron_dir_x,
                                positron_dir_y,
                                positron_dir_z,
                                particle_weight,
                                pair_state.positron_energy_eV,
                                true,
                                rng_particle_id,
                                interaction_rng_index,
                                birth_elapsed_step_fraction);
                            fx.RecordPositronTransport(
                                particle_weight,
                                pair_state.positron_energy_eV,
                                true);
                        }

                        if (pair_state.has_recoil_electron) {
                            amrex::Real recoil_dir_x;
                            amrex::Real recoil_dir_y;
                            amrex::Real recoil_dir_z;
                            RreaRotateLocalDirectionToAxis(
                                dir_x,
                                dir_y,
                                dir_z,
                                pair_state.recoil_dir_x,
                                pair_state.recoil_dir_y,
                                pair_state.recoil_dir_z,
                                recoil_dir_x,
                                recoil_dir_y,
                                recoil_dir_z);
                            if (pair_state.recoil_electron_energy_eV >= coupling.LowEnergyCutoffEv()) {
                                fx.AddElectron(KineticElectronSpawn{
                                    x_particle,
                                    y_particle,
                                    z_particle,
                                    recoil_dir_x,
                                    recoil_dir_y,
                                    recoil_dir_z,
                                    particle_weight,
                                    pair_state.recoil_electron_energy_eV,
                                    birth_elapsed_step_fraction});
                            }
                            // Triplet/electron-field conversion ionizes the target electron.
                            // This creates one local positive ion.  If the target recoil is
                            // below cutoff, AccumulateIonizationEvent also adds the recoil
                            // electron to the low-energy mesh; otherwise it stays kinetic.
                            // photon_transport_fix_2026_07/subcutoff_secondary_yield:
                            // diagnostic energy 0; a sub-cutoff recoil (no kinetic
                            // macroparticle) also thermalizes into E/W_air cascade pairs.
                            fx.AccumulateIonizationEvent(
                                0,
                                r_particle,
                                z_particle,
                                particle_weight,
                                pair_state.recoil_electron_energy_eV,
                                amrex::Real(0.0));
                            if (pair_state.recoil_electron_energy_eV < coupling.LowEnergyCutoffEv()) {
                                deposit_local_energy_as_ion_pairs(fx,
                                    r_particle,
                                    z_particle,
                                    particle_weight,
                                    pair_state.recoil_electron_energy_eV);
                            }
                        }
                        if (pair_state.local_deposit_energy_eV > amrex::Real(0.0)) {
                            deposit_local_energy_as_ion_pairs(fx,
                                r_particle,
                                z_particle,
                                particle_weight,
                                pair_state.local_deposit_energy_eV);
                        }
                        auto const photon_flow = RreaPairPhotonEnergyFlow(
                            pair_state.electron_energy_eV,
                            pair_state.positron_energy_eV,
                            pair_state.recoil_electron_energy_eV,
                            pair_state.local_deposit_energy_eV,
                            coupling.LowEnergyCutoffEv(),
                            pair_state.has_recoil_electron);
                        fx.RecordPairProduction(
                            particle_weight,
                            photon_energy_eV,
                            pair_state.electron_energy_eV,
                            pair_state.positron_energy_eV,
                            pair_state.recoil_electron_energy_eV,
                            photon_flow.charged_kinetic_rest_mass_eV,
                            photon_flow.local_recoil_binding_subcutoff_eV,
                            pair_state.channel == RreaPhotonChannel::PairTriplet);
                        particle_id.make_invalid();
                        fx.invalidated = true;
                        fx.SetInteractionConservationClosure(
                            particle_weight,
                            photon_energy_eV,
                            amrex::Real(0.0));
                        fx.EndGroup();
                    }
                    if (repeat_compton_hazard) {
                        transport_path = std::move(next_compton_path);
                        elapsed_path_start_fraction =
                            next_compton_elapsed_fraction;
                        ++photon_event_ordinal;
                        continue;
                    }
                    break;
                    }
                    // Photon terminal/no-event disposition is complete, or a
                    // Compton survivor exhausted the residual outer-step time.
                    continue;
                }
                }  // omp parallel chunk loop

                // thread_transport_2026_07: deterministic merge in chunk order.
                for (auto& fx : chunk_fx) {
                    pending_side_effects.AppendGroupsFrom(fx);
                    invalidated_photons = invalidated_photons || fx.invalidated;
                    repositioned_photons = repositioned_photons || fx.repositioned;
                }
            }
#else
            amrex::Abort(
                "RREA MC/PIC photon feedback currently requires WarpX RZ");
#endif
        trace_transport_phase(
            "photon.done", step, time_s, pending_side_effects.groups.size());

#if defined(WARPX_DIM_RZ)
            auto& positrons =
                warpx.GetPartContainer().GetParticleContainerFromName(coupling.PositronSpeciesName());
            PreviousRzComponentIndices const positron_previous =
                require_previous_rz_components(positrons, coupling.PositronSpeciesName());
            // new_baseline_positron_threads_2026_07: use the same deterministic
            // per-chunk replay as the electron/photon paths when scoped
            // transport threading is enabled.  One-thread runs keep direct
            // side effects and the historical operation order.
            for (WarpXParIter pti(positrons, 0); pti.isValid(); ++pti) {
                auto& tile = pti.GetParticleTile();
                auto& attribs = pti.GetAttribs();
                auto* const r_data = attribs[PIdx::r].dataPtr();
                auto* const z_data = attribs[PIdx::z].dataPtr();
                auto* const w_data = attribs[PIdx::w].dataPtr();
                auto* const ux_data = attribs[PIdx::ux].dataPtr();
                auto* const uy_data = attribs[PIdx::uy].dataPtr();
                auto* const uz_data = attribs[PIdx::uz].dataPtr();
                auto* const theta_data = attribs[PIdx::theta].dataPtr();
                auto* const previous_r_data = pti.GetAttribs(positron_previous.r).dataPtr();
                auto* const previous_z_data = pti.GetAttribs(positron_previous.z).dataPtr();
                auto* const previous_theta_data = pti.GetAttribs(positron_previous.theta).dataPtr();
                auto* const previous_ux_data = pti.GetAttribs(positron_previous.ux).dataPtr();
                auto* const previous_uy_data = pti.GetAttribs(positron_previous.uy).dataPtr();
                auto* const previous_uz_data = pti.GetAttribs(positron_previous.uz).dataPtr();
                long const np = pti.numParticles();
                constexpr long transport_chunk_size = 64;
                long const n_chunks =
                    (np + transport_chunk_size - 1) / transport_chunk_size;
                std::vector<TransportSideEffects> chunk_fx(
                    static_cast<std::size_t>(std::max<long>(n_chunks, 0)));
#ifdef AMREX_USE_OMP
                int const transport_num_threads =
                    (coupling.TransportOmpThreads() > 0)
                        ? coupling.TransportOmpThreads()
                        : omp_get_max_threads();
#pragma omp parallel for schedule(static) num_threads(transport_num_threads) if(transport_num_threads > 1)
#endif
                for (long chunk = 0; chunk < n_chunks; ++chunk) {
                TransportSideEffects& fx = chunk_fx[static_cast<std::size_t>(chunk)];
                long const ip_begin = chunk * transport_chunk_size;
                long const ip_end = std::min(np, ip_begin + transport_chunk_size);
                for (long ip = ip_begin; ip < ip_end; ++ip) {
                auto particle_id = tile.id(static_cast<int>(ip));
                if (!particle_id.is_valid()) {
                    continue;
                }
                    std::uint64_t const transaction_parent_key =
                        static_cast<std::uint64_t>(std::llabs(static_cast<amrex::Long>(particle_id)))
                        ^ (static_cast<std::uint64_t>(tile.cpu(static_cast<int>(ip))) << 40);
                    fx.SetParentContext(
                        transaction_parent_key, RreaSecondarySpecies::Positron);
                    amrex::Real const particle_weight = w_data[ip];
                    // running_chord_2026_07: RREA owns the trajectory.  Direction
                    // and energy are reconstructed from the captured PRE-push
                    // state FIRST, because the driver chord has to be the one the
                    // positron would actually fly -- speed(K_pre)*dt along its own
                    // momentum -- not WarpX's post-kick displacement.  Sizing the
                    // loop from the latter lets a low-energy positron whose kick
                    // nulled its momentum take a single substep for a full-length
                    // flight.
                    amrex::Real dir_x = previous_ux_data[ip];
                    amrex::Real dir_y = previous_uy_data[ip];
                    amrex::Real dir_z = previous_uz_data[ip];
                    amrex::Real kinetic_energy_eV =
                        kinetic_energy_ev_from_proper_velocity(dir_x, dir_y, dir_z);
                    RreaNormalizeDirection(dir_x, dir_y, dir_z);

                    amrex::Real const seed_r_m =
                        static_cast<amrex::Real>(previous_r_data[ip]);
                    amrex::Real const seed_theta =
                        static_cast<amrex::Real>(previous_theta_data[ip]);
                    amrex::Real run_x = seed_r_m * std::cos(seed_theta);
                    amrex::Real run_y = seed_r_m * std::sin(seed_theta);
                    amrex::Real run_z =
                        static_cast<amrex::Real>(previous_z_data[ip]);
                    // Every pre-transport branch below books at the pre-push point:
                    // they fire before RREA transports anything, and RREA discards
                    // WarpX's kick, so by RREA's own model the positron is still here.
                    amrex::Real const x_particle = run_x;
                    amrex::Real const y_particle = run_y;
                    amrex::Real const z_particle = run_z;
                    amrex::Real const r_particle = seed_r_m;

                    auto const driver_chord = RreaBuildRunningChargedChord(
                        RreaRunningChargedState{
                            run_x, run_y, run_z, dir_x, dir_y, dir_z,
                            kinetic_energy_eV},
                        dt_s,
                        dt_s,
                        geom.ProbLo(0),
                        geom.ProbHi(0),
                        geom.ProbLo(1),
                        geom.ProbHi(1),
                        periodic_z);
                    RreaTransportPathSegment const driver_path = driver_chord.path;
                    // The escape decision now belongs to RREA's own chord, and is
                    // re-evaluated on whichever microchord actually leaves.  The
                    // clipped policy is mandatory once a clipped in-domain position
                    // is written back: WarpX's boundary pass never sees the raw
                    // overshoot, so without it an escaper stays alive as a
                    // full-energy runaway while its energy is also booked escaped.
                    RreaEndpointEscapePolicy charged_parent_escape =
                        RreaClippedTransportEscapePolicyForPath(
                            driver_path,
                            std::hypot(driver_path.end_x_m, driver_path.end_y_m),
                            driver_path.end_z_m);
                    amrex::Real const ds_m =
                        driver_chord.valid ? driver_path.in_domain_length_m
                                           : amrex::Real(0.0);
                    auto const driver_intervals = build_material_path_intervals(
                        coupling,
                        driver_path,
                        density_ratio);
                    // Budgets below are integrated over the clipped in-domain span
                    // only, while the loop transports the whole dt.  Rescale by the
                    // span or a boundary positron -- exactly the escape-dominating
                    // population -- overshoots every cap by 1/span.
                    amrex::Real const driver_span = amrex::max(
                        driver_path.in_domain_end_fraction, amrex::Real(1.0e-6));
                    // dt_fix_2026_07: mirror of the electron substep engine
                    // (positrons have no directional demotion gate).
                    // Transport owns the complete energy/direction sequence
                    // from the captured PRE-push state; the whole-chord work
                    // integral only sizes the field-impulse substep driver.
                    amrex::Real const clipped_field_work_eV =
                        path_parallel_field_work_ev(
                            coupling,
                            driver_path,
                            amrex::Real(1.0))
                        / driver_span;
                    // Rebuilt at the top of every subcycle from the running state.
                    // material_intervals MUST be rebuilt with the chord: it is one
                    // interval per non-periodic chord, and a stale pairing makes
                    // integrate_material_rate's intersection empty, which silently
                    // yields zero drag, zero optical depth and zero deposit.
                    RreaTransportPathSegment transport_path = driver_path;
                    std::vector<MaterialPathInterval> material_intervals =
                        driver_intervals;
                    auto commit_charged_escape = [&]() {
                        // The running (K, dir) IS the final state under the
                        // substep engine; hand WarpX the reconstructed
                        // momentum on every escape path.
                        amrex::Real const escape_u_mag =
                            proper_velocity_from_kinetic_energy_ev(
                                kinetic_energy_eV);
                        ux_data[ip] = static_cast<amrex::ParticleReal>(
                            escape_u_mag * dir_x);
                        uy_data[ip] = static_cast<amrex::ParticleReal>(
                            escape_u_mag * dir_y);
                        uz_data[ip] = static_cast<amrex::ParticleReal>(
                            escape_u_mag * dir_z);
                        fx.BeginGroup(
                            RreaSecondaryProcess::ParticleEscape,
                            /*remove_parent=*/true,
                            charged_parent_escape.ParentStillValidAtPreflight());
                        fx.SetChargedEscapeConservationClosure(
                            particle_weight, kinetic_energy_eV);
                        fx.EndGroup();
                        if (charged_parent_escape.invalidate_parent_in_rrea) {
                            particle_id.make_invalid();
                            fx.invalidated = true;
                        }
                    };
                    // For an interior step the WarpX pusher remains the sole field
                    // owner.  For an absorbing exit, the reconstruction above
                    // replaces its full-step energy with pre-push energy plus only
                    // the clipped in-domain work; material losses remain below.
                    // photon_transport_fix_2026_07/rng_rank_disambiguation:
                    // AMReX particle ids are unique only per rank ((id, cpu) is the
                    // unique pair); fold the particle's birth rank cpu() into the
                    // upper bits so distinct particles on different ranks never share
                    // an RNG stream.  cpu()==0 leaves the key numerically unchanged,
                    // so single-rank runs are bit-identical with pre-fix results.
                    // Use the particle's own stored cpu() (stable under
                    // redistribution), NOT ParallelDescriptor::MyProc().
                    std::uint64_t const rng_particle_id = transaction_parent_key;
                    if (particle_weight <= amrex::Real(0.0)) {
                        fx.BeginGroup(RreaSecondaryProcess::LowEnergyDemotion, true);
                        fx.SetExplicitZeroConservationClosure();
                        fx.EndGroup();
                        particle_id.make_invalid();
                        fx.invalidated = true;
                        continue;
                    }
                    auto const initial_terminal_disposition =
                        RreaResolveChargedTerminalDisposition(
                            /*positron=*/true,
                            charged_parent_escape.escapes,
                            kinetic_energy_eV < coupling.LowEnergyCutoffEv(),
                            /*electron_directional_demotion=*/false);
                    if (initial_terminal_disposition
                        == RreaChargedTerminalDisposition::Escape
                        && kinetic_energy_eV < coupling.LowEnergyCutoffEv()) {
                        // Boundary ownership precedes endpoint thermal
                        // annihilation.  In particular, never place the two
                        // annihilation photons or residual-energy source on an
                        // excluded upper face.
                        commit_charged_escape();
                        continue;
                    }
                    if (initial_terminal_disposition
                        == RreaChargedTerminalDisposition::PositronAnnihilation) {
                        fx.BeginGroup(RreaSecondaryProcess::PositronAnnihilation, true);
                        spawn_positron_annihilation(
                            fx,
                            x_particle,
                            y_particle,
                            z_particle,
                            r_particle,
                            z_particle,
                            dir_x,
                            dir_y,
                            dir_z,
                            particle_weight,
                            kinetic_energy_eV,
                            true,
                            rng_particle_id,
                            0);
                        fx.RecordPositronTransport(particle_weight, kinetic_energy_eV, true);
                        fx.SetInteractionConservationClosure(
                            particle_weight,
                            kinetic_energy_eV,
                            amrex::Real(0.0));
                        fx.EndGroup();
                        particle_id.make_invalid();
                        fx.invalidated = true;
                        continue;
                    }
                    if (ds_m <= amrex::Real(0.0)) {
                        if (charged_parent_escape.escapes) {
                            commit_charged_escape();
                        }
                        continue;
                    }
                    if (ds_m > amrex::Real(0.0) && driver_intervals.empty()) {
                        amrex::Abort(
                            "RREA positron path has positive length but no material segments");
                    }
                    amrex::Real const initial_positron_energy_eV = kinetic_energy_eV;
                    auto initial_bhabha_inverse_length = [&, initial_positron_energy_eV](
                        amrex::Real local_density_ratio) {
                        amrex::Real const mfp =
                            tables.PositronHardBhabhaMeanFreePath(
                                initial_positron_energy_eV,
                                local_density_ratio);
                        return mfp > amrex::Real(0.0)
                            ? amrex::Real(1.0) / mfp
                            : amrex::Real(0.0);
                    };
                    auto initial_positron_brems_inverse_length =
                        [&, initial_positron_energy_eV](
                            amrex::Real local_density_ratio) {
                            amrex::Real const mfp =
                                tables.PositronBremsstrahlungMeanFreePath(
                                    initial_positron_energy_eV,
                                    local_density_ratio);
                            return mfp > amrex::Real(0.0)
                                ? amrex::Real(1.0) / mfp
                                : amrex::Real(0.0);
                        };
                    auto initial_annihilation_inverse_length =
                        [&, initial_positron_energy_eV](
                            amrex::Real local_density_ratio) {
                            amrex::Real const mfp =
                                tables.PositronAnnihilationMeanFreePath(
                                    initial_positron_energy_eV,
                                    local_density_ratio);
                            return mfp > amrex::Real(0.0)
                                ? amrex::Real(1.0) / mfp
                                : amrex::Real(0.0);
                        };
                    // Every budget below is a DRIVER estimate: integrated over the
                    // driver chord's clipped in-domain span, then divided by that
                    // span because the loop transports the whole dt.
                    amrex::Real const initial_bhabha_tau = integrate_material_rate(
                            driver_intervals,
                            driver_path,
                            driver_path.in_domain_begin_fraction,
                            driver_path.in_domain_end_fraction,
                            initial_bhabha_inverse_length);
                    amrex::Real const initial_positron_brems_tau =
                        integrate_material_rate(
                            driver_intervals,
                            driver_path,
                            driver_path.in_domain_begin_fraction,
                            driver_path.in_domain_end_fraction,
                            initial_positron_brems_inverse_length);
                    amrex::Real const initial_annihilation_tau =
                        integrate_material_rate(
                            driver_intervals,
                            driver_path,
                            driver_path.in_domain_begin_fraction,
                            driver_path.in_domain_end_fraction,
                            initial_annihilation_inverse_length);
                    amrex::Real const positron_tau = (initial_bhabha_tau
                        + initial_positron_brems_tau
                        + initial_annihilation_tau) / driver_span;
                    auto initial_total_positron_inverse_length = [
                        &initial_bhabha_inverse_length,
                        &initial_positron_brems_inverse_length,
                        &initial_annihilation_inverse_length](
                            amrex::Real local_density_ratio) {
                        return initial_bhabha_inverse_length(local_density_ratio)
                            + initial_positron_brems_inverse_length(
                                local_density_ratio)
                            + initial_annihilation_inverse_length(
                                local_density_ratio);
                    };
                    bool optical_depth_cap_violation = false;
                    std::uint64_t subcycles = selected_material_subcycles(
                        positron_tau,
                        driver_intervals,
                        driver_path,
                        m_config,
                        optical_depth_cap_violation,
                        initial_total_positron_inverse_length);
                    {
                        // dt_fix_2026_07: GS-batching and field-impulse/drag
                        // substep drivers (mirror of the electron loop; benign
                        // silent clamp at the cap).
                        amrex::Real const initial_gs_n_total =
                            integrate_material_rate(
                                driver_intervals,
                                driver_path,
                                driver_path.in_domain_begin_fraction,
                                driver_path.in_domain_end_fraction,
                                [&](amrex::Real local_density_ratio) {
                                    amrex::Real const mfp =
                                        tables.ElasticMeanFreePath(
                                            true,
                                            kinetic_energy_eV,
                                            local_density_ratio);
                                    return mfp > amrex::Real(0.0)
                                        ? amrex::Real(1.0) / mfp
                                        : amrex::Real(0.0);
                                }) / driver_span;
                        amrex::Real const drag_estimate_eV =
                            integrate_material_rate(
                                driver_intervals,
                                driver_path,
                                driver_path.in_domain_begin_fraction,
                                driver_path.in_domain_end_fraction,
                                [&](amrex::Real local_density_ratio) {
                                    return tables.PositronEffectiveDrag(
                                        amrex::max(
                                            kinetic_energy_eV,
                                            coupling.LowEnergyCutoffEv()),
                                        local_density_ratio);
                                }) / driver_span;
                        amrex::Real const impulse_scale_eV = amrex::max(
                            m_config.transport_max_field_impulse_fraction
                                * kinetic_energy_eV,
                            amrex::max(
                                m_config.transport_field_impulse_floor_eV,
                                amrex::Real(1.0)));
                        std::uint64_t const gs_driver = substep_driver_count(
                            amrex::min(
                                initial_gs_n_total,
                                m_config.transport_gs_total_collision_cap),
                            amrex::max(
                                m_config.transport_max_gs_collisions_per_substep,
                                amrex::Real(1.0)));
                        std::uint64_t const impulse_driver = substep_driver_count(
                            std::abs(clipped_field_work_eV) + drag_estimate_eV,
                            impulse_scale_eV);
                        subcycles = std::min<std::uint64_t>(
                            std::max({subcycles, gs_driver, impulse_driver}),
                            m_config.max_subcycles);
                    }
                    // A driver estimate too: uniform slices of a chord the loop no
                    // longer transports verbatim.  Reported, not enforced, and
                    // divided by the clipped span like every enforced budget so
                    // it describes the full-dt microchords actually flown.
                    amrex::Real const max_positron_tau =
                        max_uniform_subcycle_material_tau(
                            driver_intervals,
                            driver_path,
                            subcycles,
                            initial_total_positron_inverse_length) / driver_span;
                    amrex::Real const table_guard_fraction =
                        v3_table_guard_fraction(
                            amrex::Real(0.0), amrex::Real(0.0), kinetic_energy_eV,
                            electron_guard_max_eV, photon_guard_max_eV, positron_guard_max_eV);
                    bool const strict_abort =
                        m_config.strict_transport_guards
                        && (optical_depth_cap_violation
                        || table_guard_fraction > amrex::Real(1.0));
                    fx.RecordTransportGuardMetrics(
                        amrex::Real(0.0),
                        amrex::Real(0.0),
                        amrex::Real(0.0),
                        amrex::Real(0.0),
                        max_positron_tau,
                        subcycles,
                        amrex::Real(0.0),
                        amrex::Real(0.0),
                        kinetic_energy_eV,
                        table_guard_fraction,
                        optical_depth_cap_violation,
                        strict_abort);
                    abort_if_strict_guard_failed(
                        m_config,
                        optical_depth_cap_violation,
                        table_guard_fraction);
                    amrex::Real total_loss_eV = amrex::Real(0.0);
                    bool annihilated = false;
                    // subcycle_fraction_bounds is deliberately gone: it sliced ONE
                    // frozen chord into N fraction windows.  Each rebuilt microchord
                    // now IS one subcycle, so the transported window is the whole
                    // in-domain span of the current chord.  Keeping the old lambda
                    // would still compile and would silently transport only the
                    // s/N..(s+1)/N sliver of every fresh chord.
                    auto position_at_fraction = [&transport_path](
                            amrex::Real path_fraction,
                            amrex::Real& event_x,
                            amrex::Real& event_y,
                            amrex::Real& event_z,
                            amrex::Real& event_r) {
                        point_and_radius_at_fraction(
                            transport_path, path_fraction,
                            event_x, event_y, event_z, event_r);
                    };

                    // Apply and book positron collision/soft-radiative stopping
                    // only on the supplied geometric interval.  Selection rates
                    // remain frozen at the enclosing subcycle's start energy;
                    // after a surviving event this helper is called again with
                    // the post-event energy for the unused interval.
                    auto apply_positron_continuous_segment = [&] (
                        amrex::Real begin_fraction,
                        amrex::Real end_fraction,
                        amrex::Real stopping_energy_eV)
                        -> RreaContinuousSegmentLimit {
                        if (!(end_fraction > begin_fraction)
                            || !(kinetic_energy_eV > amrex::Real(0.0))
                            || stopping_energy_eV < coupling.LowEnergyCutoffEv()) {
                            return RreaContinuousSegmentLimit{
                                begin_fraction, false, true};
                        }
                        auto collision_stopping = [&, stopping_energy_eV](
                            amrex::Real local_density_ratio) {
                            return tables.PositronEffectiveDrag(
                                stopping_energy_eV, local_density_ratio);
                        };
                        auto soft_radiative_stopping = [&, stopping_energy_eV](
                            amrex::Real local_density_ratio) {
                            return tables.PositronSoftRadiativeDrag(
                                stopping_energy_eV, local_density_ratio);
                        };
                        auto total_stopping = [&](amrex::Real local_density_ratio) {
                            return collision_stopping(local_density_ratio)
                                + soft_radiative_stopping(local_density_ratio);
                        };
                        auto const segment_limit =
                            RreaLimitContinuousSegmentAtCutoff(
                                begin_fraction,
                                end_fraction,
                                kinetic_energy_eV,
                                coupling.LowEnergyCutoffEv(),
                                [&](amrex::Real requested_end_fraction) {
                                    return integrate_material_rate(
                                        material_intervals,
                                        transport_path,
                                        begin_fraction,
                                        requested_end_fraction,
                                        total_stopping);
                                });
                        if (!segment_limit.valid) {
                            amrex::Abort(
                                "RREA positron continuous stopping could not locate "
                                "a finite monotone cutoff point");
                        }
                        amrex::Real const effective_end_fraction =
                            segment_limit.effective_end_fraction;
                        amrex::Real const raw_collision_loss_eV =
                            integrate_material_rate(
                                material_intervals,
                                transport_path,
                                begin_fraction,
                                effective_end_fraction,
                                collision_stopping);
                        amrex::Real const raw_soft_loss_eV =
                            integrate_material_rate(
                                material_intervals,
                                transport_path,
                                begin_fraction,
                                effective_end_fraction,
                                soft_radiative_stopping);
                        amrex::Real const available_loss_eV = amrex::max(
                            amrex::Real(0.0),
                            kinetic_energy_eV - coupling.LowEnergyCutoffEv());
                        amrex::Real const segment_drag_loss_eV =
                            segment_limit.reaches_cutoff
                            ? available_loss_eV
                            : amrex::min(
                                raw_collision_loss_eV + raw_soft_loss_eV,
                                available_loss_eV);
                        amrex::Real const collision_segment_loss_eV = amrex::min(
                            raw_collision_loss_eV, segment_drag_loss_eV);
                        amrex::Real const soft_segment_loss_eV = amrex::max(
                            amrex::Real(0.0),
                            segment_drag_loss_eV - collision_segment_loss_eV);
                        fx.RecordContinuousSoftBrems(
                            particle_weight, soft_segment_loss_eV);
                        total_loss_eV += segment_drag_loss_eV;
                        kinetic_energy_eV = amrex::max(
                            amrex::Real(0.0),
                            kinetic_energy_eV - segment_drag_loss_eV);
                        if (segment_limit.reaches_cutoff) {
                            kinetic_energy_eV = coupling.LowEnergyCutoffEv();
                        }

                        {
                            amrex::Real const diagnostic_loss_eV =
                                tables.WAirEvPerIonPair();
                            RreaPartitionContinuousIonPairs(
                                material_intervals,
                                transport_path.full_length_m,
                                begin_fraction,
                                effective_end_fraction,
                                collision_segment_loss_eV,
                                raw_collision_loss_eV,
                                particle_weight,
                                diagnostic_loss_eV,
                                collision_stopping,
                                [&](amrex::Real midpoint_fraction,
                                    amrex::Real pair_weight) {
                                    amrex::Real source_x = amrex::Real(0.0);
                                    amrex::Real source_y = amrex::Real(0.0);
                                    amrex::Real source_z = amrex::Real(0.0);
                                    amrex::Real source_r = amrex::Real(0.0);
                                    position_at_fraction(
                                        midpoint_fraction,
                                        source_x, source_y, source_z, source_r);
                                    fx.AccumulateIonizationEvent(
                                        0,
                                        source_r,
                                        source_z,
                                        pair_weight,
                                        amrex::Real(0.0),
                                        diagnostic_loss_eV);
                                    fx.RecordTransportIonization(
                                        pair_weight,
                                        diagnostic_loss_eV,
                                        true,
                                        false);
                                });
                        }
                        return segment_limit;
                    };
                    // dt_fix_2026_07: positron substep-engine helpers (mirror
                    // of the electron loop; a positron that stops strictly
                    // inside the chord annihilates AT REST at the substep
                    // position through the existing certified branch).
                    // Accumulated for symmetry with the electron loop; the
                    // positron path has no energy-ledger print (yet).
                    amrex::Real applied_field_work_eV = amrex::Real(0.0);
                    amrex::ignore_unused(applied_field_work_eV);
                    bool exited_domain = false;
                    std::uint64_t completed_substeps = 0;
                    // Fractions are now LOCAL to one microchord.  Anything that is
                    // really an elapsed-time fraction of the OUTER step -- every
                    // secondary's birth fraction above all -- must come through
                    // here.  A secondary born at local 0.5 of subcycle 7 of 8 is
                    // otherwise stamped birth=0.5 instead of 0.94, and
                    // advance_charged_newborn then flies it (1-birth)*dt: about
                    // eight times the residual it is owed.  The validator only
                    // range-checks [0,1], so nothing would catch it.
                    auto elapsed_fraction_at = [&](amrex::Real path_fraction) {
                        amrex::Real const within = amrex::min(
                            amrex::Real(1.0),
                            amrex::max(amrex::Real(0.0), path_fraction));
                        return amrex::min(
                            amrex::Real(1.0),
                            (static_cast<amrex::Real>(completed_substeps) + within)
                                / static_cast<amrex::Real>(subcycles));
                    };
                    bool stopped_before_trailing_half = false;
                    amrex::Real stopping_x_m = x_particle;
                    amrex::Real stopping_y_m = y_particle;
                    amrex::Real stopping_z_m = z_particle;
                    amrex::Real stopping_r_m = r_particle;
                    // Stop GEOMETRY and stop TIME are different quantities: the
                    // path fraction locates the stop on the current microchord, the
                    // elapsed fraction says when in the outer step it happened, and
                    // it is the latter the annihilation photons' residual advance
                    // needs.  Evaluated at mark time, before completed_substeps
                    // moves past the microchord the stop happened on.
                    amrex::Real stopping_elapsed_fraction = amrex::Real(1.0);
                    auto mark_positron_stopped_at = [&](amrex::Real path_fraction) {
                        if (RreaChargedStopIsEscape(
                                transport_path.exits_domain,
                                path_fraction,
                                transport_path.in_domain_end_fraction)) {
                            exited_domain = true;
                            return;
                        }
                        amrex::Real stop_x = amrex::Real(0.0);
                        amrex::Real stop_y = amrex::Real(0.0);
                        amrex::Real stop_z = amrex::Real(0.0);
                        amrex::Real stop_r = amrex::Real(0.0);
                        position_at_fraction(
                            path_fraction, stop_x, stop_y, stop_z, stop_r);
                        if (!RreaCartesianPositionInHalfOpenRzDomain(
                                stop_x,
                                stop_y,
                                stop_z,
                                geom.ProbLo(0),
                                geom.ProbHi(0),
                                geom.ProbLo(1),
                                geom.ProbHi(1))) {
                            exited_domain = true;
                            return;
                        }
                        stopping_x_m = stop_x;
                        stopping_y_m = stop_y;
                        stopping_z_m = stop_z;
                        stopping_r_m = stop_r;
                        stopping_elapsed_fraction =
                            elapsed_fraction_at(path_fraction);
                        stopped_before_trailing_half = true;
                    };
                    auto apply_field_half_kick = [&](
                        PathFieldSubRange const& field_range,
                        amrex::Real half_dt_s) {
                        applied_field_work_eV += apply_charged_field_half_kick(
                            field_range, half_dt_s, amrex::Real(1.0),
                            kinetic_energy_eV, dir_x, dir_y, dir_z);
                    };
                    auto apply_positron_gs_scatter = [&](
                        amrex::Real begin_fraction,
                        amrex::Real end_fraction,
                        std::uint64_t substep_idx) {
                        static constexpr GsScatterChannels kPositronGsChannels{
                            RreaRngChannel::PositronGsFewCount,
                            RreaRngChannel::PositronGsFewScatter,
                            RreaRngChannel::PositronGsFewAzimuth,
                            RreaRngChannel::PositronGsAngle,
                            RreaRngChannel::PositronGsAzimuth};
                        apply_gs_elastic_scatter(
                            material_intervals, transport_path,
                            begin_fraction, end_fraction, tables,
                            /*is_positron=*/true, kPositronGsChannels,
                            coupling.RngSeed(), rng_particle_id, step,
                            substep_idx,
                            kinetic_energy_eV, dir_x, dir_y, dir_z);
                    };
                    auto finish_interleaved_substep = [&](
                        std::uint64_t substep_idx,
                        amrex::Real begin_fraction,
                        amrex::Real end_fraction,
                        PathFieldSubRange const& substep_field,
                        amrex::Real substep_dt_s) -> bool {
                        if (kinetic_energy_eV >= coupling.LowEnergyCutoffEv()) {
                            apply_positron_gs_scatter(
                                begin_fraction, end_fraction, substep_idx);
                        }
                        apply_field_half_kick(
                            substep_field, amrex::Real(0.5) * substep_dt_s);
                        if (kinetic_energy_eV < coupling.LowEnergyCutoffEv()) {
                            // Stopped on this microchord.  Only RECORD where and
                            // when; the single terminal booking after the loop
                            // owns the annihilation.  Booking it here would open a
                            // second remove_parent group for the same parent (a
                            // collective abort once every rank has finished
                            // transport) and would let a stop override an escape.
                            //
                            // The old `substep_idx + 1 < subcycles` guard is gone
                            // with the frozen chord it belonged to: every rebuilt
                            // microchord ends where the positron actually is, so
                            // there is no far endpoint to idle towards and the
                            // exclusion only mis-routed the final substep.
                            mark_positron_stopped_at(end_fraction);
                            return true;
                        }
                        return false;
                    };
                    amrex::Real const sub_dt_s =
                        dt_s / static_cast<amrex::Real>(subcycles);
                    PathFieldSubRange substep_field{};
                    amrex::Real substep_dt_s = amrex::Real(0.0);
                    RreaRunChargedSubstepInterleave(
                        subcycles,
                        kinetic_energy_eV,
                        coupling.LowEnergyCutoffEv(),
                        completed_substeps,
                        exited_domain,
                        [&](std::uint64_t subcycle,
                            amrex::Real& subcycle_begin,
                            amrex::Real& subcycle_end) {
                            // Rebuild the chord the positron will actually fly over this
                            // subcycle, from the state it is actually in, so elastic
                            // deflection and discrete recoil bend the path it then
                            // follows and the field work projects onto the direction it
                            // is really travelling.
                            auto const chord = RreaBuildRunningChargedChord(
                                RreaRunningChargedState{
                                    run_x, run_y, run_z, dir_x, dir_y, dir_z,
                                    kinetic_energy_eV},
                                sub_dt_s,
                                dt_s,
                                geom.ProbLo(0),
                                geom.ProbHi(0),
                                geom.ProbLo(1),
                                geom.ProbHi(1),
                                periodic_z);
                            if (!chord.valid) {
                                return false;
                            }
                            transport_path = chord.path;
                            if (!(transport_path.full_length_m > amrex::Real(0.0))
                                || !(transport_path.in_domain_length_m
                                     > amrex::Real(0.0))) {
                                exited_domain = transport_path.exits_domain;
                                return false;
                            }
                            // Must be rebuilt WITH the chord: one interval per
                            // non-periodic chord, and a stale pairing silently empties
                            // integrate_material_rate's intersection.
                            material_intervals = build_material_path_intervals(
                                coupling, transport_path, density_ratio);
                            if (material_intervals.empty()) {
                                amrex::Abort(
                                    "RREA positron microchord has positive in-domain "
                                    "length but no material intervals");
                            }
                            subcycle_begin = transport_path.in_domain_begin_fraction;
                            subcycle_end = transport_path.in_domain_end_fraction;
                            substep_field = path_field_work_and_average(
                                coupling,
                                transport_path,
                                amrex::Real(1.0),
                                subcycle_begin,
                                subcycle_end);
                            // Time ACTUALLY spent on this chord.  The work integral is
                            // already restricted to [begin, end], but the half-kick's
                            // ROTATION scales with dt, so handing it the whole subcycle
                            // over-rotates a clipped microchord by 1/(end-begin):
                            // energy exactly right, direction saturated to E, and no
                            // conservation ledger can see it.
                            substep_dt_s = sub_dt_s * (subcycle_end - subcycle_begin);
                            apply_field_half_kick(
                                substep_field, amrex::Real(0.5) * substep_dt_s);
                            if (kinetic_energy_eV < coupling.LowEnergyCutoffEv()) {
                                mark_positron_stopped_at(subcycle_begin);
                                return false;
                            }
                            return true;
                        },
                        [&](std::uint64_t subcycle,
                            amrex::Real subcycle_begin,
                            amrex::Real subcycle_end) {
                        // Event-loop policies: the positron's physics content; the shared
                        // substep_interleaved_v3 sequencing lives in
                        // RreaRunChargedEventInterleave.
                        amrex::Real event_x = amrex::Real(0.0);
                        amrex::Real event_y = amrex::Real(0.0);
                        amrex::Real event_z = amrex::Real(0.0);
                        amrex::Real event_r = amrex::Real(0.0);
                        std::uint64_t interaction_rng_index = 0;
                        amrex::Real const bhabha_secondary_threshold_eV =
                            coupling.HardMollerSecondaryThresholdEv();
                        amrex::Real rate_frozen_eV = amrex::Real(0.0);
                        bool rate_bhabha_open = false;
                        // The hard-Bhabha table represents above-threshold target electron
                        // production and is authoritative immediately above its exact
                        // zero-rate threshold.  The outgoing positron need not remain above
                        // the transport cutoff; its later at-rest annihilation handles that
                        // physical branch.  The Bhabha phase-space gate scopes only that
                        // component of the summed hazard; brems and annihilation remain live
                        // in the low band.
                        auto bhabha_inverse_length = [&](amrex::Real local_density_ratio) {
                            if (!rate_bhabha_open) {
                                return amrex::Real(0.0);
                            }
                            amrex::Real const mfp =
                                tables.PositronHardBhabhaMeanFreePath(
                                    rate_frozen_eV, local_density_ratio);
                            return mfp > amrex::Real(0.0)
                                ? amrex::Real(1.0) / mfp
                                : amrex::Real(0.0);
                        };
                        auto brems_inverse_length = [&](amrex::Real local_density_ratio) {
                            amrex::Real const mfp =
                                tables.PositronBremsstrahlungMeanFreePath(
                                    rate_frozen_eV, local_density_ratio);
                            return mfp > amrex::Real(0.0)
                                ? amrex::Real(1.0) / mfp
                                : amrex::Real(0.0);
                        };
                        auto annihilation_inverse_length = [&](amrex::Real local_density_ratio) {
                            amrex::Real const mfp =
                                tables.PositronAnnihilationMeanFreePath(
                                    rate_frozen_eV, local_density_ratio);
                            return mfp > amrex::Real(0.0)
                                ? amrex::Real(1.0) / mfp
                                : amrex::Real(0.0);
                        };
                        auto total_inverse_length = [&](amrex::Real local_density_ratio) {
                            return bhabha_inverse_length(local_density_ratio)
                                + brems_inverse_length(local_density_ratio)
                                + annihilation_inverse_length(local_density_ratio);
                        };
                        RreaRunChargedEventInterleave(
                            subcycle_begin,
                            subcycle_end,
                            kinetic_energy_eV,
                            coupling.LowEnergyCutoffEv(),
                            3,
                            kRreaTransientEventCapacity,
                            "positron",
                            [&](amrex::Real frozen_energy_eV,
                                amrex::Real tau_begin_fraction,
                                amrex::Real tau_end_fraction) {
                                rate_frozen_eV = frozen_energy_eV;
                                rate_bhabha_open = RreaHardBhabhaChannelOpen(
                                    frozen_energy_eV, bhabha_secondary_threshold_eV);
                                amrex::Real const bhabha_tau = integrate_material_rate(
                                    material_intervals, transport_path,
                                    tau_begin_fraction, tau_end_fraction,
                                    bhabha_inverse_length);
                                amrex::Real const brems_tau = integrate_material_rate(
                                    material_intervals, transport_path,
                                    tau_begin_fraction, tau_end_fraction,
                                    brems_inverse_length);
                                amrex::Real const annihilation_tau = integrate_material_rate(
                                    material_intervals, transport_path,
                                    tau_begin_fraction, tau_end_fraction,
                                    annihilation_inverse_length);
                                return std::array<amrex::Real, 3>{
                                    bhabha_tau, brems_tau, annihilation_tau};
                            },
                            [&](std::uint64_t draw_event_ordinal) {
                                auto const live_event_index = RreaTryLiveHazardRngIndex(
                                    RreaSecondarySpecies::Positron,
                                    subcycle, draw_event_ordinal);
                                if (!live_event_index.valid) {
                                    amrex::Abort(
                                        "RREA positron repeated-hazard RNG index overflow; "
                                        "the uncommitted transaction is rejected");
                                }
                                interaction_rng_index = live_event_index.value;
                                RreaRngChannel const optical_depth_channel =
                                    draw_event_ordinal == 0U
                                    ? RreaRngChannel::PositronCompetingOpticalDepth
                                    : RreaRngChannel::PositronContinuationOpticalDepth;
                                RreaRngChannel const competing_channel =
                                    draw_event_ordinal == 0U
                                    ? RreaRngChannel::PositronCompetingChannel
                                    : RreaRngChannel::PositronContinuationChannel;
                                return std::pair<amrex::Real, amrex::Real>{
                                    RreaRng::Uniform01(RreaRngKey{
                                                coupling.RngSeed(),
                                                rng_particle_id,
                                                static_cast<std::uint64_t>(std::max(step, 0)),
                                                interaction_rng_index,
                                                static_cast<std::uint64_t>(optical_depth_channel)}),
                                    RreaRng::Uniform01(RreaRngKey{
                                                coupling.RngSeed(),
                                                rng_particle_id,
                                                static_cast<std::uint64_t>(std::max(step, 0)),
                                                interaction_rng_index,
                                                static_cast<std::uint64_t>(competing_channel)})};
                            },
                            [&](amrex::Real sampled_optical_depth,
                                amrex::Real invert_begin_fraction,
                                amrex::Real invert_end_fraction) {
                                return fraction_at_material_optical_depth(
                                    material_intervals,
                                    transport_path,
                                    invert_begin_fraction,
                                    invert_end_fraction,
                                    sampled_optical_depth,
                                    total_inverse_length);
                            },
                            [&](amrex::Real segment_begin_fraction,
                                amrex::Real segment_end_fraction,
                                amrex::Real frozen_energy_eV) {
                                return apply_positron_continuous_segment(
                                    segment_begin_fraction,
                                    segment_end_fraction,
                                    frozen_energy_eV);
                            },
                            [&](amrex::Real path_fraction) {
                                mark_positron_stopped_at(path_fraction);
                            },
                            [&](amrex::Real point_event_fraction) {
                                position_at_fraction(
                                    point_event_fraction,
                                    event_x,
                                    event_y,
                                    event_z,
                                    event_r);
                            },
                            [&](int channel, amrex::Real channel_energy_eV) {
                                auto const coefficients = tables.PositronTransportCoefficients(
                                    channel_energy_eV, amrex::Real(1.0));
                                if (channel == 0) {
                                    return RreaHardBhabhaChannelOpen(
                                            channel_energy_eV, bhabha_secondary_threshold_eV)
                                        && coefficients.hard_bhabha_inverse_m > amrex::Real(0.0);
                                }
                                if (channel == 1) {
                                    return coefficients.tracked_brems_inverse_m > amrex::Real(0.0);
                                }
                                if (channel == 2) {
                                    return coefficients.annihilation_inverse_m > amrex::Real(0.0);
                                }
                                return false;
                            },
                            [&](int channel, amrex::Real event_fraction) {
                        if (channel == 0) {
                            // The final-state draws retain their locked channel
                            // ids; only occurrence/location/channel competition
                            // moved to the append-only streams above.
                            amrex::Real const positron_before_bhabha_eV = kinetic_energy_eV;
                            amrex::Real secondary_energy_eV = tables.SamplePositronBhabhaSecondaryEnergy(
                                positron_before_bhabha_eV,
                                RreaRng::Uniform01(RreaRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                interaction_rng_index,
                                static_cast<std::uint64_t>(RreaRngChannel::PositronBhabhaEnergy)}));
                            secondary_energy_eV = amrex::min(
                                secondary_energy_eV,
                                amrex::max(amrex::Real(0.0), positron_before_bhabha_eV));
                            // positron_subcycle_guard_fix (B1): a sampled secondary
                            // below the production threshold discards only this
                            // Bhabha event (the former `continue` also skipped the
                            // brems/annihilation blocks).  The schema-6 CDF samples
                            // above threshold whenever its authoritative rate is
                            // nonzero; the physical upper clamp is the full parent
                            // kinetic energy, so a sub-cutoff outgoing positron is
                            // retained for its subsequent at-rest annihilation.
                            bool const bhabha_secondary_ok =
                                secondary_energy_eV > amrex::Real(0.0)
                                && !(bhabha_secondary_threshold_eV > amrex::Real(0.0)
                                     && secondary_energy_eV < bhabha_secondary_threshold_eV);
                            if (bhabha_secondary_ok) {
                                fx.BeginGroup(RreaSecondaryProcess::HardBhabha);
                                amrex::Real positron_dir_after_x = dir_x;
                                amrex::Real positron_dir_after_y = dir_y;
                                amrex::Real positron_dir_after_z = dir_z;
                                amrex::Real bhabha_secondary_dir_x = dir_x;
                                amrex::Real bhabha_secondary_dir_y = dir_y;
                                amrex::Real bhabha_secondary_dir_z = dir_z;
                                RreaSampleMollerLabDirections(
                                    dir_x,
                                    dir_y,
                                    dir_z,
                                    positron_before_bhabha_eV,
                                    secondary_energy_eV,
                                    RreaRng::Uniform01(RreaRngKey{
                                        coupling.RngSeed(),
                                        rng_particle_id,
                                        static_cast<std::uint64_t>(std::max(step, 0)),
                                        interaction_rng_index,
                                        static_cast<std::uint64_t>(RreaRngChannel::PositronBhabhaAzimuth)}),
                                    positron_dir_after_x,
                                    positron_dir_after_y,
                                    positron_dir_after_z,
                                    bhabha_secondary_dir_x,
                                    bhabha_secondary_dir_y,
                                    bhabha_secondary_dir_z);
                                kinetic_energy_eV = amrex::max(
                                    amrex::Real(0.0),
                                    positron_before_bhabha_eV - secondary_energy_eV);
                                dir_x = positron_dir_after_x;
                                dir_y = positron_dir_after_y;
                                dir_z = positron_dir_after_z;
                                bool const kinetic_secondary =
                                    secondary_energy_eV >= coupling.LowEnergyCutoffEv();
                                if (kinetic_secondary) {
                                    fx.AddElectron(KineticElectronSpawn{
                                        event_x,
                                        event_y,
                                        event_z,
                                        bhabha_secondary_dir_x,
                                        bhabha_secondary_dir_y,
                                        bhabha_secondary_dir_z,
                                        particle_weight,
                                        secondary_energy_eV,
                                        elapsed_fraction_at(event_fraction)});
                                    fx.AccumulatePositiveIonSourceOnly(
                                        0,
                                        event_r,
                                        event_z,
                                        particle_weight,
                                        secondary_energy_eV);
                                    fx.RecordTransportIonization(
                                        particle_weight,
                                        secondary_energy_eV,
                                        false,
                                        true);
                                } else {
                                    // Dead while the Bhabha secondary threshold
                                    // (100 keV) > low_energy_cutoff_eV (1 keV); kept
                                    // convention-correct like the Moller branch
                                    // (subcutoff_secondary_yield, review 2026-07 B3).
                                    fx.AccumulateIonizationEvent(
                                        0,
                                        event_r,
                                        event_z,
                                        particle_weight,
                                        secondary_energy_eV,
                                        amrex::Real(0.0));
                                    deposit_local_energy_as_ion_pairs(
                                        fx,
                                        event_r,
                                        event_z,
                                        particle_weight,
                                        secondary_energy_eV);
                                    fx.RecordTransportIonization(
                                        particle_weight,
                                        secondary_energy_eV,
                                        true,
                                        false);
                                }
                                fx.RecordPositronBhabhaEvent(
                                    particle_weight,
                                    secondary_energy_eV,
                                    kinetic_secondary);
                                fx.SetInteractionConservationClosure(
                                    particle_weight,
                                    positron_before_bhabha_eV,
                                    kinetic_energy_eV);
                                fx.EndGroup();
                            }
                        } else if (channel == 1) {
                                amrex::Real const positron_before_brems_eV = kinetic_energy_eV;
                                // Sample the Geant4-measured positron-specific
                                // photon-energy CDF
                                // (electron SB shape overestimates the e+ hard tip).
                                amrex::Real const positron_brems_u = RreaRng::Uniform01(RreaRngKey{
                                    coupling.RngSeed(),
                                    rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    interaction_rng_index,
                                    static_cast<std::uint64_t>(RreaRngChannel::PositronBremsPhotonEnergy)});
                                amrex::Real photon_energy_eV = tables.SamplePositronBremsstrahlungPhotonEnergy(positron_before_brems_eV, positron_brems_u);
                                // The schema-6 positron CDF remains authoritative
                                // through its hard tip.  Clamp only roundoff above T,
                                // subtract that exact photon energy, and let the
                                // post-loop at-rest branch consume a sub-cutoff
                                // positron; reserving LowEnergyCutoffEv here distorted
                                // the spectrum and discrete radiative stopping.
                                auto const brems_disposition =
                                    RreaClassifyBremsEnergyDisposition(
                                        positron_before_brems_eV,
                                        photon_energy_eV,
                                        coupling.PhotonCutoffEv());
                                photon_energy_eV =
                                    brems_disposition.photon_energy_eV;
                                if (photon_energy_eV > amrex::Real(0.0)) {
                                    amrex::Real photon_dir_x = dir_x;
                                    amrex::Real photon_dir_y = dir_y;
                                    amrex::Real photon_dir_z = dir_z;
                                    RreaSampleConeDirection(
                                        dir_x,
                                        dir_y,
                                        dir_z,
                                        tables.SampleBremsstrahlungCosTheta(
                                            positron_before_brems_eV,
                                            RreaRng::Uniform01(RreaRngKey{
                                                coupling.RngSeed(),
                                                rng_particle_id,
                                                static_cast<std::uint64_t>(std::max(step, 0)),
                                                interaction_rng_index,
                                                static_cast<std::uint64_t>(RreaRngChannel::PositronBremsPhotonAngle)})),
                                        RreaRng::Uniform01(RreaRngKey{
                                            coupling.RngSeed(),
                                            rng_particle_id,
                                            static_cast<std::uint64_t>(std::max(step, 0)),
                                            interaction_rng_index,
                                            static_cast<std::uint64_t>(RreaRngChannel::PositronBremsPhotonAzimuth)}),
                                        photon_dir_x,
                                        photon_dir_y,
                                        photon_dir_z);
                                    RreaApplyPhotonRecoilToChargedDirection(
                                        positron_before_brems_eV,
                                        photon_energy_eV,
                                        photon_dir_x,
                                        photon_dir_y,
                                        photon_dir_z,
                                        dir_x,
                                        dir_y,
                                        dir_z);
                                    kinetic_energy_eV =
                                        brems_disposition
                                            .parent_energy_after_eV;
                                    fx.BeginGroup(RreaSecondaryProcess::Bremsstrahlung);
                                    fx.RecordPositronBremsPhoton(particle_weight, photon_energy_eV);
                                    if (brems_disposition.commit_photon) {
                                        fx.AddPhoton(PhotonSpawn{
                                            event_x,
                                            event_y,
                                            event_z,
                                            photon_dir_x,
                                            photon_dir_y,
                                            photon_dir_z,
                                            particle_weight,
                                            photon_energy_eV,
                                            elapsed_fraction_at(event_fraction)});
                                    } else if (
                                        brems_disposition
                                                .local_deposit_energy_eV
                                            > amrex::Real(0.0)) {
                                        deposit_local_energy_as_ion_pairs(
                                            fx,
                                            event_r,
                                            event_z,
                                            particle_weight,
                                            brems_disposition
                                                .local_deposit_energy_eV);
                                    }
                                    fx.SetInteractionConservationClosure(
                                        particle_weight,
                                        positron_before_brems_eV,
                                        kinetic_energy_eV);
                                    fx.EndGroup();
                                }
                        } else if (channel == 2) {
                                fx.BeginGroup(
                                    RreaSecondaryProcess::PositronAnnihilation, true);
                                spawn_positron_annihilation(
                                    fx,
                                    event_x,
                                    event_y,
                                    event_z,
                                    event_r,
                                    event_z,
                                    dir_x,
                                    dir_y,
                                    dir_z,
                                    particle_weight,
                                    kinetic_energy_eV,
                                    false,
                                    rng_particle_id,
                                    interaction_rng_index,
                                    elapsed_fraction_at(event_fraction));
                                fx.SetInteractionConservationClosure(
                                    particle_weight,
                                    kinetic_energy_eV,
                                    amrex::Real(0.0));
                                fx.EndGroup();
                                annihilated = true;
                                return false;
                        }
                                return true;
                            });
                        },
                        [&] { return stopped_before_trailing_half || annihilated; },
                        [&](std::uint64_t subcycle,
                            amrex::Real subcycle_begin,
                            amrex::Real subcycle_end) {
                            return finish_interleaved_substep(
                                subcycle, subcycle_begin, subcycle_end,
                                substep_field, substep_dt_s);
                        },
                        // Commit this microchord: the next one is rebuilt from here, along
                        // whatever direction the scattering above left behind.  A refused
                        // endpoint is one the next chord would have been built from while
                        // lying outside the half-open domain, so it becomes an escape.
                        [&](amrex::Real subcycle_end) {
                            return RreaAdvanceRunningChargedPosition(
                                transport_path,
                                subcycle_end,
                                geom.ProbLo(0),
                                geom.ProbHi(0),
                                geom.ProbLo(1),
                                geom.ProbHi(1),
                                run_x,
                                run_y,
                                run_z);
                        },
                        [&] { return transport_path.exits_domain; });
                    if (exited_domain) {
                        charged_parent_escape =
                            RreaClippedTransportEscapePolicyForPath(
                                transport_path,
                                std::hypot(
                                    transport_path.end_x_m,
                                    transport_path.end_y_m),
                                transport_path.end_z_m);
                    }
                    fx.RecordPositronTransport(particle_weight, total_loss_eV, false);
                    if (annihilated) {
                        particle_id.make_invalid();
                        fx.invalidated = true;
                        continue;
                    }
                    // Escape wins.  Letting a stop override it emits two 511 keV
                    // photons plus ion pairs IN-DOMAIN while the escape closure
                    // never runs -- energy created out of a particle that left,
                    // compounding through the avalanche.  Escape is now a FACT
                    // (a microchord actually left), not the driver's prediction.
                    auto const terminal_disposition =
                        RreaResolveChargedTransportTerminal(
                            exited_domain,
                            stopped_before_trailing_half,
                            RreaChargedTerminalDisposition::PositronAnnihilation,
                            /*positron=*/true,
                            kinetic_energy_eV < coupling.LowEnergyCutoffEv(),
                            /*electron_directional_demotion=*/false);
                    if (terminal_disposition
                        == RreaChargedTerminalDisposition::Escape) {
                        // A sampled in-flight annihilation above has already
                        // won if it occurred inside the chord.  Otherwise the
                        // residual positron reaches the absorbing face before
                        // any endpoint-only at-rest annihilation can run.  The
                        // exact-face/overshoot ownership split is applied by
                        // commit_charged_escape below.
                        amrex::Real const u_mag =
                            proper_velocity_from_kinetic_energy_ev(kinetic_energy_eV);
                        ux_data[ip] = static_cast<amrex::ParticleReal>(u_mag * dir_x);
                        uy_data[ip] = static_cast<amrex::ParticleReal>(u_mag * dir_y);
                        uz_data[ip] = static_cast<amrex::ParticleReal>(u_mag * dir_z);
                        commit_charged_escape();
                        continue;
                    }
                    if (terminal_disposition
                        == RreaChargedTerminalDisposition::PositronAnnihilation) {
                        // The non-stopped branch annihilates where the positron
                        // actually ended up, which is the running point -- NOT the
                        // pre-push point and not WarpX's straight-line endpoint.
                        amrex::Real const annihilation_x_m =
                            stopped_before_trailing_half
                            ? stopping_x_m : run_x;
                        amrex::Real const annihilation_y_m =
                            stopped_before_trailing_half
                            ? stopping_y_m : run_y;
                        amrex::Real const annihilation_z_m =
                            stopped_before_trailing_half
                            ? stopping_z_m : run_z;
                        amrex::Real const annihilation_r_m =
                            stopped_before_trailing_half
                            ? stopping_r_m : std::hypot(run_x, run_y);
                        fx.BeginGroup(RreaSecondaryProcess::PositronAnnihilation, true);
                        spawn_positron_annihilation(
                            fx,
                            annihilation_x_m,
                            annihilation_y_m,
                            annihilation_z_m,
                            annihilation_r_m,
                            annihilation_z_m,
                            dir_x,
                            dir_y,
                            dir_z,
                            particle_weight,
                            kinetic_energy_eV,
                            true,
                            rng_particle_id,
                            subcycles,
                            stopped_before_trailing_half
                                ? stopping_elapsed_fraction
                                : amrex::Real(1.0));
                        fx.RecordPositronTransport(particle_weight, kinetic_energy_eV, true);
                        fx.SetInteractionConservationClosure(
                            particle_weight,
                            kinetic_energy_eV,
                            amrex::Real(0.0));
                        fx.EndGroup();
                        particle_id.make_invalid();
                        fx.invalidated = true;
                        continue;
                    }
                    amrex::Real const u_mag =
                        proper_velocity_from_kinetic_energy_ev(kinetic_energy_eV);
                    ux_data[ip] = static_cast<amrex::ParticleReal>(u_mag * dir_x);
                    uy_data[ip] = static_cast<amrex::ParticleReal>(u_mag * dir_y);
                    uz_data[ip] = static_cast<amrex::ParticleReal>(u_mag * dir_z);
                    // RREA owns the trajectory, so hand WarpX the point the
                    // positron actually reached rather than its straight push
                    // along the pre-push momentum.  theta must be written with r:
                    // writing r and z alone rotates the Cartesian identity against
                    // (dir_x, dir_y), and the next step's chord then starts with
                    // the wrong radial component.
                    r_data[ip] = static_cast<amrex::ParticleReal>(
                        std::hypot(run_x, run_y));
                    theta_data[ip] = static_cast<amrex::ParticleReal>(
                        std::atan2(run_y, run_x));
                    z_data[ip] = static_cast<amrex::ParticleReal>(run_z);
                    fx.repositioned = true;
                }
                }  // chunk loop

                for (auto& chunk_effects : chunk_fx) {
                    pending_side_effects.AppendGroupsFrom(chunk_effects);
                    invalidated_positrons =
                        invalidated_positrons || chunk_effects.invalidated;
                    repositioned_positrons =
                        repositioned_positrons || chunk_effects.repositioned;
                }
            }
#else
        amrex::Abort("RREA MC/PIC positron transport currently requires WarpX RZ");
#endif
        trace_transport_phase(
            "positron.done", step, time_s, pending_side_effects.groups.size());

        auto const electron_secondary_range =
            tables.ElectronCertifiedEnergyRangeEv();
        auto const positron_secondary_range =
            tables.PositronCertifiedEnergyRangeEv();
        auto const photon_secondary_range =
            tables.PhotonCertifiedEnergyRangeEv();
        auto transient_energy_is_certified = [&](RreaSecondaryParticle const& p) {
            auto in_range = [](amrex::Real energy_eV,
                               rrea::RreaCertifiedEnergyRange const& range) {
                return std::isfinite(static_cast<double>(energy_eV))
                    && std::isfinite(static_cast<double>(range.min_eV))
                    && std::isfinite(static_cast<double>(range.max_eV))
                    && range.min_eV > amrex::Real(0.0)
                    && range.max_eV >= range.min_eV
                    && range.Contains(energy_eV);
            };
            switch (p.species) {
            case RreaSecondarySpecies::Electron:
                return in_range(
                    p.kinetic_or_photon_energy_eV,
                    electron_secondary_range);
            case RreaSecondarySpecies::Positron:
                return in_range(
                    p.kinetic_or_photon_energy_eV,
                    positron_secondary_range);
            case RreaSecondarySpecies::Photon:
                return in_range(
                    p.kinetic_or_photon_energy_eV,
                    photon_secondary_range);
            }
            return false;
        };
        // Validate the complete deferred payload before any population-cap
        // decision or replay.  This is intentionally defined here, but called
        // only after the transient newborn work graph has been expanded.  A
        // bad group on one rank then aborts the whole original-root
        // transaction before any correlated population or ledger mutation.
        auto validate_complete_transaction = [&]() {
          // [0] position, [1] payload/source-ledger, [2] missing/non-finite
          // conservation contract, [3] finite charge/energy residual
          // violation, [4] tracked charged photon product outside its
          // certified range.
          std::array<amrex::Long, 5> global_transaction_validation_errors{
              0, 0, 0, 0, 0};
          auto photon_flow_matches = [](amrex::Real actual, amrex::Real expected,
                                        amrex::Real scale) {
            amrex::Real constexpr eps64 =
                amrex::Real(64.0) * std::numeric_limits<double>::epsilon();
            return std::isfinite(static_cast<double>(actual))
                && actual >= amrex::Real(0.0)
                && std::abs(actual - expected)
                    <= eps64 * std::max(scale, amrex::Real(1.0));
          };
          for (auto const& group : pending_side_effects.groups) {
            std::uint64_t const invalid_photon_charged_secondaries =
                RreaCountInvalidTrackedPhotonChargedSecondaries(
                    group,
                    electron_secondary_range.min_eV,
                    electron_secondary_range.max_eV,
                    positron_secondary_range.min_eV,
                    positron_secondary_range.max_eV);
            if (invalid_photon_charged_secondaries
                > static_cast<std::uint64_t>(
                    std::numeric_limits<amrex::Long>::max())
                    - static_cast<std::uint64_t>(
                        global_transaction_validation_errors[4])) {
                global_transaction_validation_errors[4] =
                    std::numeric_limits<amrex::Long>::max();
            } else {
                global_transaction_validation_errors[4] +=
                    static_cast<amrex::Long>(
                        invalid_photon_charged_secondaries);
            }
            auto const conservation = RreaValidateSecondaryGroupConservation(
                group, coupling.LowEnergyCutoffEv());
            if (conservation.required
                && (!conservation.present || !conservation.finite)) {
                ++global_transaction_validation_errors[2];
            } else if (conservation.required && !conservation.valid) {
                ++global_transaction_validation_errors[3];
            }
            std::size_t material_source_index = 0;
            for (auto const& op : group.ledger_entries) {
                if (op.kind == RreaLedgerOpKind::RecordComptonInteraction
                    || op.kind == RreaLedgerOpKind::RecordPhotoelectricInteraction
                    || op.kind == RreaLedgerOpKind::RecordPairProduction) {
                    bool valid_flow_payload =
                        std::isfinite(static_cast<double>(op.a[0]))
                        && std::isfinite(static_cast<double>(op.a[1]))
                        && std::isfinite(static_cast<double>(op.a[2]))
                        && op.a[0] > amrex::Real(0.0)
                        && op.a[1] > amrex::Real(0.0)
                        && op.a[2] >= amrex::Real(0.0);
                    RreaPhotonEnergyFlowSplit expected_flow;
                    amrex::Real actual_charged = amrex::Real(0.0);
                    amrex::Real actual_local = amrex::Real(0.0);
                    if (op.kind
                        == RreaLedgerOpKind::RecordComptonInteraction) {
                        expected_flow = RreaComptonPhotonEnergyFlow(
                            op.a[2], op.a[3],
                            coupling.LowEnergyCutoffEv(),
                            coupling.PhotonCutoffEv());
                        actual_charged = op.a[4];
                        actual_local = op.a[5];
                        valid_flow_payload = valid_flow_payload
                            && std::isfinite(static_cast<double>(op.a[3]))
                            && op.a[3] >= amrex::Real(0.0)
                            && photon_flow_matches(
                                op.a[2] + op.a[3], op.a[1], op.a[1]);
                    } else if (op.kind
                               == RreaLedgerOpKind::RecordPhotoelectricInteraction) {
                        expected_flow = RreaPhotoelectricPhotonEnergyFlow(
                            op.a[2], op.a[3],
                            coupling.LowEnergyCutoffEv());
                        actual_charged = op.a[4];
                        actual_local = op.a[5];
                        valid_flow_payload = valid_flow_payload
                            && std::isfinite(static_cast<double>(op.a[3]))
                            && op.a[3] >= amrex::Real(0.0)
                            && photon_flow_matches(
                                op.a[2] + op.a[3], op.a[1], op.a[1]);
                    } else {
                        valid_flow_payload = valid_flow_payload
                            && std::isfinite(static_cast<double>(op.a[3]))
                            && std::isfinite(static_cast<double>(op.a[4]))
                            && op.a[3] >= amrex::Real(0.0)
                            && op.a[4] >= amrex::Real(0.0);
                        amrex::Real const final_state_local_eV = amrex::max(
                            op.a[1]
                                - amrex::Real(2.0)
                                    * RreaSpeciesRestEnergyEv(
                                        RreaSecondarySpecies::Electron)
                                - op.a[2] - op.a[3]
                                - (op.b0 ? op.a[4] : amrex::Real(0.0)),
                            amrex::Real(0.0));
                        expected_flow = RreaPairPhotonEnergyFlow(
                            op.a[2], op.a[3], op.a[4], final_state_local_eV,
                            coupling.LowEnergyCutoffEv(), op.b0);
                        actual_charged = op.a[5];
                        actual_local = op.a[6];
                    }
                    valid_flow_payload = valid_flow_payload
                        && expected_flow.Valid()
                        && photon_flow_matches(
                            actual_charged,
                            expected_flow.charged_kinetic_rest_mass_eV,
                            op.a[1])
                        && photon_flow_matches(
                            actual_local,
                            expected_flow.local_recoil_binding_subcutoff_eV,
                            op.a[1]);
                    if (!valid_flow_payload) {
                        ++global_transaction_validation_errors[1];
                    }
                }
                bool const is_material_source_op =
                    op.kind == RreaLedgerOpKind::AccumulateIonizationEvent
                    || op.kind == RreaLedgerOpKind::AccumulateLowEnergyElectron
                    || op.kind == RreaLedgerOpKind::AccumulatePositiveIonSourceOnly;
                if (!is_material_source_op) {
                    continue;
                }
                if (material_source_index >= group.material_sources.size()
                    || !RreaMaterialSourceMatchesLedgerEntry(
                        group.material_sources[material_source_index], op)) {
                    ++global_transaction_validation_errors[1];
                }
                ++material_source_index;
            }
            if (material_source_index != group.material_sources.size()) {
                ++global_transaction_validation_errors[1];
            }
            for (auto const& source : group.material_sources) {
                bool const finite_payload =
                    std::isfinite(static_cast<double>(source.event_weight))
                    && std::isfinite(static_cast<double>(source.secondary_energy_eV))
                    && std::isfinite(static_cast<double>(source.energy_loss_eV));
                if (!finite_payload || !(source.event_weight > amrex::Real(0.0))
                    || source.secondary_energy_eV < amrex::Real(0.0)
                    || source.energy_loss_eV < amrex::Real(0.0)) {
                    ++global_transaction_validation_errors[1];
                }
                if (!coupling.SecondaryGroupPositionInDomain(
                        source.level, source.r_m, source.z_m)) {
                    ++global_transaction_validation_errors[0];
                }
            }
            for (auto const& particle : group.particles) {
                bool const known_species =
                    particle.species == RreaSecondarySpecies::Electron
                    || particle.species == RreaSecondarySpecies::Photon
                    || particle.species == RreaSecondarySpecies::Positron;
                bool const known_root_species =
                    particle.root_species == RreaSecondarySpecies::Electron
                    || particle.root_species == RreaSecondarySpecies::Photon
                    || particle.root_species == RreaSecondarySpecies::Positron;
                bool const finite_payload =
                    std::isfinite(static_cast<double>(particle.x_m))
                    && std::isfinite(static_cast<double>(particle.y_m))
                    && std::isfinite(static_cast<double>(particle.z_m))
                    && std::isfinite(static_cast<double>(particle.dir_x))
                    && std::isfinite(static_cast<double>(particle.dir_y))
                    && std::isfinite(static_cast<double>(particle.dir_z))
                    && std::isfinite(static_cast<double>(particle.weight))
                    && std::isfinite(static_cast<double>(
                        particle.kinetic_or_photon_energy_eV))
                    && std::isfinite(static_cast<double>(
                        particle.birth_elapsed_step_fraction));
                bool const valid_energy =
                    particle.species == RreaSecondarySpecies::Photon
                    ? particle.kinetic_or_photon_energy_eV > amrex::Real(0.0)
                    : particle.kinetic_or_photon_energy_eV >= amrex::Real(0.0);
                bool const valid_birth_metadata = known_root_species
                    && particle.birth_elapsed_step_fraction >= amrex::Real(0.0)
                    && particle.birth_elapsed_step_fraction <= amrex::Real(1.0)
                    && particle.transient_lineage
                        < kRreaTransientLineageCapacity;
                if (!known_species || !finite_payload || !valid_birth_metadata
                    || !(particle.weight > amrex::Real(0.0)) || !valid_energy) {
                    ++global_transaction_validation_errors[1];
                }
                amrex::Real const particle_r_m =
                    std::hypot(particle.x_m, particle.y_m);
                if (!coupling.SecondaryGroupPositionInDomain(
                        0, particle_r_m, particle.z_m)) {
                    ++global_transaction_validation_errors[0];
                }
            }
          }
          amrex::ParallelDescriptor::ReduceLongSum(
            global_transaction_validation_errors.data(),
            global_transaction_validation_errors.size());
          if (global_transaction_validation_errors[0] != 0
            || global_transaction_validation_errors[1] != 0
            || global_transaction_validation_errors[2] != 0
            || global_transaction_validation_errors[3] != 0
            || global_transaction_validation_errors[4] != 0) {
            std::ostringstream message;
            message
                << "RREA secondary transaction failed collective atomic validation: "
                << global_transaction_validation_errors[0]
                << " source/particle positions are outside the half-open physical domain and "
                << global_transaction_validation_errors[1]
                << " payloads are invalid, "
                << global_transaction_validation_errors[2]
                << " interaction closures are missing/non-finite, and "
                << global_transaction_validation_errors[3]
                << " interaction closures exceed the 64-binary64-epsilon "
                   "charge/energy residual gates, and "
                << global_transaction_validation_errors[4]
                << " tracked charged products of certified-range photons are "
                   "outside their charged certified ranges (sub-floor products "
                   "must be fluid-demoted); no group was committed";
              amrex::Abort(message.str());
          }
        };

        std::vector<amrex::Real> spawn_x;
        std::vector<amrex::Real> spawn_y;
        std::vector<amrex::Real> spawn_z;
        std::vector<amrex::Real> spawn_ux;
        std::vector<amrex::Real> spawn_uy;
        std::vector<amrex::Real> spawn_uz;
        std::vector<amrex::Real> spawn_weight;
        std::vector<amrex::Real> spawn_energy;
        std::vector<amrex::Real> photon_x;
        std::vector<amrex::Real> photon_y;
        std::vector<amrex::Real> photon_z;
        std::vector<amrex::Real> photon_ux;
        std::vector<amrex::Real> photon_uy;
        std::vector<amrex::Real> photon_uz;
        std::vector<amrex::Real> photon_weight;
        std::vector<amrex::Real> photon_energy;
        std::vector<amrex::Real> positron_x;
        std::vector<amrex::Real> positron_y;
        std::vector<amrex::Real> positron_z;
        std::vector<amrex::Real> positron_ux;
        std::vector<amrex::Real> positron_uy;
        std::vector<amrex::Real> positron_uz;
        std::vector<amrex::Real> positron_weight;
        std::vector<amrex::Real> positron_energy;
        std::array<amrex::Long, 3> local_removals{0, 0, 0};
        std::array<std::vector<std::uint64_t>, 3> removed_parent_keys;
        auto species_index = [](RreaSecondarySpecies species) -> std::size_t {
            switch (species) {
            case RreaSecondarySpecies::Electron: return 0;
            case RreaSecondarySpecies::Photon: return 1;
            case RreaSecondarySpecies::Positron: return 2;
            }
            amrex::Abort("RREA secondary transaction contains an unknown species");
            return 0;
        };
        // dt_fix_2026_07: newborn residual advance.  A secondary created at
        // parent-chord fraction f historically idled for the remaining
        // (1-f)*dt of its birth step and received a full WarpX kick before its
        // first drag/scatter evaluation -- a per-generation survival bias.
        // Under substep_interleaved_v3 every f < 1 newborn is advanced here
        // through its residual time on a straight mini-chord with the same
        // field/drag/GS ordering and repeated discrete hazards as a tracked
        // parent.  A deterministic FIFO transports descendants recursively;
        // immutable groups retain birth values for conservation, while only
        // final survivors become insertion payloads.
        TransportSideEffects newborn_fx;
        auto newborn_final_point = [&](
            RreaTransportPathSegment const& path,
            amrex::Real fraction,
            amrex::Real& out_x,
            amrex::Real& out_y,
            amrex::Real& out_z) -> bool {
            // Truncate just inside the half-open domain: WarpX's next push
            // re-books any escape through the existing certified path.  Pull
            // the fraction back geometrically until the point qualifies; give
            // up (caller abandons the advance) on pathological chords.
            amrex::Real const span =
                fraction - path.in_domain_begin_fraction;
            amrex::Real pullback = amrex::Real(1.0e-9);
            for (int attempt = 0; attempt < 5; ++attempt) {
                amrex::Real const trial = attempt == 0
                    ? fraction
                    : amrex::max(
                        path.in_domain_begin_fraction,
                        fraction - pullback * amrex::max(span, amrex::Real(1.0e-12)));
                path.PointAtFullPathFraction(trial, out_x, out_y, out_z);
                if (RreaCartesianPositionInHalfOpenRzDomain(
                        out_x, out_y, path.WrapZ(out_z),
                        geom.ProbLo(0), geom.ProbHi(0),
                        geom.ProbLo(1), geom.ProbHi(1))) {
                    out_z = path.WrapZ(out_z);
                    return true;
                }
                if (attempt > 0) {
                    pullback *= amrex::Real(100.0);
                }
            }
            return false;
        };
        auto advance_charged_newborn = [&](RreaSecondaryParticle& p) -> bool {
            bool const is_positron =
                p.species == RreaSecondarySpecies::Positron;
            newborn_fx.SetParentContext(
                p.root_rng_particle_id, p.species,
                /*transient=*/true);
            amrex::Real const charge_sign =
                is_positron ? amrex::Real(1.0) : amrex::Real(-1.0);
            amrex::Real const residual_fraction =
                RreaNewbornResidualFraction(p.birth_elapsed_step_fraction);
            amrex::Real kinetic_energy_eV = p.kinetic_or_photon_energy_eV;
            if (p.transient_lineage >= kRreaTransientLineageCapacity) {
                // 14-bit fields; production decks run
                // rrea.transport_max_subcycles=8192 and the per-parent
                // transient lineage and birth segment are both 14-bit fields;
                // any actual overflow rejects the uncommitted work graph.
                amrex::Abort(
                    "RREA newborn residual-advance RNG packing overflow "
                    "(lineage > 16383)");
            }
            if (!RreaCartesianPositionInHalfOpenRzDomain(
                    p.x_m, p.y_m, p.z_m,
                    geom.ProbLo(0), geom.ProbHi(0),
                    geom.ProbLo(1), geom.ProbHi(1))) {
                amrex::Abort(
                    "RREA charged transient was born outside the half-open "
                    "domain; the uncommitted transaction is rejected");
            }
            amrex::Real dir_x = p.dir_x;
            amrex::Real dir_y = p.dir_y;
            amrex::Real dir_z = p.dir_z;
            RreaNormalizeDirection(dir_x, dir_y, dir_z);
            if (kinetic_energy_eV < coupling.LowEnergyCutoffEv()) {
                amrex::Real const r_birth = std::hypot(p.x_m, p.y_m);
                if (is_positron) {
                    auto const packed = RreaTryPackTransientRngIndex(
                        true, p.root_species, p.transient_lineage,
                        0U, 0U, 0U);
                    if (!packed.valid) {
                        amrex::Abort(
                            "RREA newborn positron birth RNG index overflow");
                    }
                    newborn_fx.BeginGroup(
                        RreaSecondaryProcess::PositronAnnihilation, true);
                    spawn_positron_annihilation(
                        newborn_fx,
                        p.x_m, p.y_m, p.z_m, r_birth, p.z_m,
                        dir_x, dir_y, dir_z,
                        p.weight, kinetic_energy_eV, true,
                        p.root_rng_particle_id, packed.value,
                        p.birth_elapsed_step_fraction);
                    newborn_fx.RecordPositronTransport(
                        p.weight, kinetic_energy_eV, true);
                    newborn_fx.SetInteractionConservationClosure(
                        p.weight, kinetic_energy_eV, amrex::Real(0.0));
                    newborn_fx.EndGroup();
                } else {
                    newborn_fx.BeginGroup(
                        RreaSecondaryProcess::LowEnergyDemotion, true);
                    newborn_fx.AccumulateLowEnergyElectron(
                        0, r_birth, p.z_m, p.weight, amrex::Real(0.0));
                    deposit_local_energy_as_ion_pairs(
                        newborn_fx, r_birth, p.z_m,
                        p.weight, kinetic_energy_eV);
                    newborn_fx.SetInteractionConservationClosure(
                        p.weight, kinetic_energy_eV, amrex::Real(0.0));
                    newborn_fx.EndGroup();
                }
                return false;
            }
            if (!(residual_fraction > amrex::Real(0.0))) {
                return true;
            }
            amrex::Real const birth_u_mag =
                proper_velocity_from_kinetic_energy_ev(kinetic_energy_eV);
            amrex::Real const birth_gamma = std::sqrt(
                amrex::Real(1.0)
                + birth_u_mag * birth_u_mag
                    / (kSpeedOfLightMPerS * kSpeedOfLightMPerS));
            amrex::Real const residual_dt_s = dt_s * residual_fraction;
            amrex::Real const chord_m =
                (birth_u_mag / birth_gamma) * residual_dt_s;
            if (!(chord_m > amrex::Real(0.0))) {
                return kinetic_energy_eV >= coupling.LowEnergyCutoffEv();
            }
            amrex::Real const end_x = p.x_m + chord_m * dir_x;
            amrex::Real const end_y = p.y_m + chord_m * dir_y;
            amrex::Real const end_z = p.z_m + chord_m * dir_z;
            // Provisional whole-residual chord, used ONLY to size the substep
            // count.  The transported chords are rebuilt per substep from the
            // running direction below, so this one is never integrated along.
            RreaTransportPathSegment const driver_path = ClipRzTransportPath(
                std::hypot(p.x_m, p.y_m),
                std::atan2(p.y_m, p.x_m),
                p.z_m,
                std::hypot(end_x, end_y),
                std::atan2(end_y, end_x),
                end_z,
                geom.ProbLo(0),
                geom.ProbHi(0),
                geom.ProbLo(1),
                geom.ProbHi(1),
                periodic_z);
            if (!(driver_path.full_length_m > amrex::Real(0.0))
                || !(driver_path.in_domain_length_m > amrex::Real(0.0))) {
                if (driver_path.exits_domain) {
                    newborn_fx.BeginGroup(
                        RreaSecondaryProcess::ParticleEscape, true);
                    newborn_fx.SetChargedEscapeConservationClosure(
                        p.weight, kinetic_energy_eV);
                    newborn_fx.EndGroup();
                    return false;
                }
                return true;
            }
            auto const driver_intervals = build_material_path_intervals(
                coupling, driver_path, density_ratio);
            if (driver_intervals.empty()) {
                amrex::Abort(
                    "RREA charged transient path has positive in-domain "
                    "length but no material intervals");
            }
            // The chord actually transported along.  Declared here rather than
            // in the substep loop because the drag and scattering lambdas below
            // close over it; the loop reassigns it per microchord, which is what
            // makes deflection bend the subsequent path instead of only the
            // momentum.  Seeded with the driver chord so the post-loop final
            // point is well defined even if the first microchord degenerates.
            RreaTransportPathSegment path = driver_path;
            std::vector<MaterialPathInterval> material_intervals =
                driver_intervals;
            bool const hard_moller_discrete_enabled =
                !m_config.debug_disable_hard_moller_secondaries;
            auto const& newborn_charged_certified_range = is_positron
                ? positron_secondary_range
                : electron_secondary_range;
            auto newborn_charged_energy_is_certified = [&]() {
                return std::isfinite(static_cast<double>(kinetic_energy_eV))
                    && newborn_charged_certified_range.Contains(
                        kinetic_energy_eV);
            };
            // Substep drivers remain GS batching plus impulse/drag
            // granularity.  Repeated discrete hazards are sampled on every
            // remaining substep segment and need no optical-depth cap.
            amrex::Real const gs_n_total = integrate_material_rate(
                driver_intervals,
                driver_path,
                driver_path.in_domain_begin_fraction,
                driver_path.in_domain_end_fraction,
                [&](amrex::Real local_density_ratio) {
                    amrex::Real const mfp = tables.ElasticMeanFreePath(
                        is_positron, kinetic_energy_eV, local_density_ratio);
                    return mfp > amrex::Real(0.0)
                        ? amrex::Real(1.0) / mfp
                        : amrex::Real(0.0);
                });
            amrex::Real const drag_estimate_eV = integrate_material_rate(
                driver_intervals,
                driver_path,
                driver_path.in_domain_begin_fraction,
                driver_path.in_domain_end_fraction,
                [&](amrex::Real local_density_ratio) {
                    return is_positron
                        ? tables.PositronEffectiveDrag(
                            kinetic_energy_eV, local_density_ratio)
                        : tables.ElectronEffectiveDrag(
                            kinetic_energy_eV, local_density_ratio);
                });
            amrex::Real const whole_work_eV = path_parallel_field_work_ev(
                coupling, driver_path, charge_sign);
            amrex::Real const impulse_scale_eV = amrex::max(
                m_config.transport_max_field_impulse_fraction
                    * kinetic_energy_eV,
                amrex::max(
                    m_config.transport_field_impulse_floor_eV,
                    amrex::Real(1.0)));
            // The three budgets above are integrated over the driver chord's
            // IN-DOMAIN span, but the substep loop transports the whole
            // residual regardless of where that chord clipped: each microchord
            // is speed*sub_dt long and sub_dt*substeps == residual_dt always.
            // Without this rescale a driver clipped to a fraction phi
            // under-sizes every budget by phi, and the realised per-substep
            // impulse and GS batch overshoot their configured caps by 1/phi --
            // exactly for the boundary population that dominates escape flux.
            amrex::Real const driver_span = amrex::max(
                driver_path.in_domain_end_fraction, amrex::Real(1.0e-6));
            std::uint64_t const required_substeps = std::max(
                substep_driver_count(
                    amrex::min(
                        gs_n_total / driver_span,
                        m_config.transport_gs_total_collision_cap),
                    amrex::max(
                        m_config.transport_max_gs_collisions_per_substep,
                        amrex::Real(1.0))),
                substep_driver_count(
                    (std::abs(whole_work_eV) + drag_estimate_eV) / driver_span,
                    impulse_scale_eV));
            std::uint64_t const substeps = std::min(
                required_substeps, m_config.max_subcycles);
            if (substeps == 0U || substeps >= kRreaTransientSegmentCapacity) {
                amrex::Abort(
                    "RREA newborn charged substep count is outside its "
                    "14-bit transient RNG budget");
            }
            amrex::Real positron_total_loss_eV = amrex::Real(0.0);
            auto apply_field_half_kick = [&](
                PathFieldSubRange const& field_range,
                amrex::Real half_dt_s) {
                static_cast<void>(apply_charged_field_half_kick(
                    field_range, half_dt_s, charge_sign,
                    kinetic_energy_eV, dir_x, dir_y, dir_z));
            };
            auto apply_newborn_drag = [&](
                amrex::Real begin_fraction,
                amrex::Real end_fraction,
                amrex::Real stopping_energy_eV) -> amrex::Real {
                if (!(end_fraction > begin_fraction)
                    || !(kinetic_energy_eV > amrex::Real(0.0))
                    || stopping_energy_eV < coupling.LowEnergyCutoffEv()) {
                    return begin_fraction;
                }
                amrex::Real const kinetic_energy_before_segment_eV =
                    kinetic_energy_eV;
                auto collision_stopping = [&](amrex::Real local_density_ratio) {
                    if (is_positron) {
                        return tables.PositronEffectiveDrag(
                            stopping_energy_eV, local_density_ratio);
                    }
                    // Restricted eIoni column; see
                    // electron_continuous_stopping_ev_per_m for why this is not
                    // conditioned on hard_moller_discrete_enabled.
                    return tables.ElectronCollisionLoss(
                        stopping_energy_eV, local_density_ratio);
                };
                auto soft_stopping = [&](amrex::Real local_density_ratio) {
                    return is_positron
                        ? tables.PositronSoftRadiativeDrag(
                            stopping_energy_eV, local_density_ratio)
                        : tables.ElectronSoftRadiativeDrag(
                            stopping_energy_eV, local_density_ratio);
                };
                auto total_stopping = [&](amrex::Real local_density_ratio) {
                    return collision_stopping(local_density_ratio)
                        + soft_stopping(local_density_ratio);
                };
                auto hard_transfer_stopping = [&](amrex::Real local_density_ratio) {
                    if (is_positron || !hard_moller_discrete_enabled
                        || !RreaHardMollerChannelOpen(
                            stopping_energy_eV,
                            coupling.HardMollerSecondaryThresholdEv())) {
                        return amrex::Real(0.0);
                    }
                    return tables.ElectronHardMollerEnergyLoss(
                        stopping_energy_eV, local_density_ratio);
                };
                amrex::Real const loss_to_cutoff_eV = amrex::max(
                    amrex::Real(0.0),
                    kinetic_energy_eV - coupling.LowEnergyCutoffEv());
                auto const segment_limit = RreaLimitContinuousSegmentAtCutoff(
                    begin_fraction,
                    end_fraction,
                    kinetic_energy_eV,
                    coupling.LowEnergyCutoffEv(),
                    [&](amrex::Real requested_end_fraction) {
                        return integrate_material_rate(
                            material_intervals,
                            path,
                            begin_fraction,
                            requested_end_fraction,
                            total_stopping);
                    });
                if (!segment_limit.valid) {
                    amrex::Abort(
                        "RREA newborn continuous stopping could not locate a "
                        "finite monotone cutoff point");
                }
                amrex::Real const effective_end_fraction =
                    segment_limit.effective_end_fraction;
                bool const reaches_cutoff = segment_limit.reaches_cutoff;
                amrex::Real const raw_collision_loss_eV =
                    integrate_material_rate(
                        material_intervals, path,
                        begin_fraction, effective_end_fraction,
                        collision_stopping);
                amrex::Real const raw_soft_loss_eV =
                    integrate_material_rate(
                        material_intervals, path,
                        begin_fraction, effective_end_fraction,
                        soft_stopping);
                amrex::Real const raw_hard_transfer_loss_eV =
                    integrate_material_rate(
                        material_intervals, path,
                        begin_fraction, effective_end_fraction,
                        hard_transfer_stopping);
                amrex::Real const available_loss_eV = loss_to_cutoff_eV;
                amrex::Real const segment_drag_loss_eV = amrex::min(
                    raw_collision_loss_eV + raw_soft_loss_eV,
                    available_loss_eV);
                amrex::Real const segment_collision_loss_eV = amrex::min(
                    raw_collision_loss_eV, available_loss_eV);
                amrex::Real const segment_soft_loss_eV = amrex::max(
                    amrex::Real(0.0),
                    segment_drag_loss_eV - segment_collision_loss_eV);
                newborn_fx.RecordContinuousSoftBrems(
                    p.weight, segment_soft_loss_eV);
                if (is_positron) {
                    positron_total_loss_eV += segment_drag_loss_eV;
                } else {
                    newborn_fx.RecordContinuousLossPartition(
                        p.weight,
                        segment_drag_loss_eV,
                        segment_collision_loss_eV,
                        amrex::min(
                            raw_hard_transfer_loss_eV,
                            available_loss_eV));
                }
                {
                    amrex::Real const diagnostic_loss_eV =
                        tables.WAirEvPerIonPair();
                    RreaPartitionContinuousIonPairs(
                        material_intervals,
                        path.full_length_m,
                        begin_fraction,
                        effective_end_fraction,
                        segment_collision_loss_eV,
                        raw_collision_loss_eV,
                        p.weight,
                        diagnostic_loss_eV,
                        collision_stopping,
                        [&](amrex::Real midpoint_fraction,
                            amrex::Real pair_weight) {
                            amrex::Real source_x = amrex::Real(0.0);
                            amrex::Real source_y = amrex::Real(0.0);
                            amrex::Real source_z = amrex::Real(0.0);
                            path.PointAtFullPathFraction(
                                midpoint_fraction,
                                source_x, source_y, source_z);
                            amrex::Real source_r =
                                std::hypot(source_x, source_y);
                            amrex::Real source_wrapped_z = path.WrapZ(source_z);
                            if (!RreaRzPositionInHalfOpenDomain(
                                    source_r, source_wrapped_z,
                                    geom.ProbLo(0), geom.ProbHi(0),
                                    geom.ProbLo(1), geom.ProbHi(1))) {
                                // Roundoff on a clipped face: fall back to the
                                // (validated in-domain) birth position rather
                                // than forming an out-of-domain source; the
                                // complete work graph is collectively validated
                                // before replay.
                                source_r = std::hypot(p.x_m, p.y_m);
                                source_wrapped_z = p.z_m;
                            }
                            newborn_fx.AccumulateIonizationEvent(
                                0,
                                source_r,
                                source_wrapped_z,
                                pair_weight,
                                is_positron
                                    ? amrex::Real(0.0)
                                    : amrex::Real(0.5)
                                        * coupling.LowEnergyCutoffEv(),
                                diagnostic_loss_eV);
                            newborn_fx.RecordTransportIonization(
                                pair_weight,
                                diagnostic_loss_eV,
                                true,
                                false);
                        });
                }
                if (!is_positron) {
                    defer_cd_electron_plane_crossings(
                        newborn_fx,
                        coupling,
                        tables,
                        path,
                        material_intervals,
                        begin_fraction,
                        effective_end_fraction,
                        p.weight,
                        kinetic_energy_before_segment_eV,
                        stopping_energy_eV,
                        segment_drag_loss_eV,
                        hard_moller_discrete_enabled);
                }
                kinetic_energy_eV = amrex::max(
                    amrex::Real(0.0),
                    kinetic_energy_eV - segment_drag_loss_eV);
                if (reaches_cutoff) {
                    kinetic_energy_eV = coupling.LowEnergyCutoffEv();
                }
                return effective_end_fraction;
            };
            auto apply_newborn_gs = [&](
                amrex::Real begin_fraction,
                amrex::Real end_fraction,
                std::uint64_t substep_idx) {
                amrex::Real const gs_n = integrate_material_rate(
                    material_intervals,
                    path,
                    begin_fraction,
                    end_fraction,
                    [&](amrex::Real local_density_ratio) {
                        amrex::Real const mfp = tables.ElasticMeanFreePath(
                            is_positron,
                            kinetic_energy_eV,
                            local_density_ratio);
                        return mfp > amrex::Real(0.0)
                            ? amrex::Real(1.0) / mfp
                            : amrex::Real(0.0);
                    });
                if (!(gs_n > amrex::Real(0.0))) {
                    return;
                }
                auto gs_key = [&](RreaRngChannel ch, std::uint64_t inner) {
                    auto const packed = RreaTryPackTransientRngIndex(
                        true, p.root_species, p.transient_lineage,
                        substep_idx, 0U, inner);
                    if (!packed.valid) {
                        amrex::Abort(
                            "RREA newborn GS RNG index overflow; the "
                            "uncommitted transaction is rejected");
                    }
                    return RreaRngKey{
                        coupling.RngSeed(),
                        p.root_rng_particle_id,
                        static_cast<std::uint64_t>(std::max(step, 0)),
                        packed.value,
                        static_cast<std::uint64_t>(ch)};
                };
                auto deflect = [&](amrex::Real cos_t, amrex::Real u_phi) {
                    amrex::Real nx, ny, nz;
                    RreaSampleConeDirection(
                        dir_x, dir_y, dir_z, cos_t, u_phi, nx, ny, nz);
                    dir_x = nx; dir_y = ny; dir_z = nz;
                };
                RreaRngChannel const angle_ch = is_positron
                    ? RreaRngChannel::NewbornPositronGsAngle
                    : RreaRngChannel::NewbornElectronGsAngle;
                RreaRngChannel const azimuth_ch = is_positron
                    ? RreaRngChannel::NewbornPositronGsAzimuth
                    : RreaRngChannel::NewbornElectronGsAzimuth;
                RreaRngChannel const few_count_ch = is_positron
                    ? RreaRngChannel::NewbornPositronGsFewCount
                    : RreaRngChannel::NewbornElectronGsFewCount;
                RreaRngChannel const few_scatter_ch = is_positron
                    ? RreaRngChannel::NewbornPositronGsFewScatter
                    : RreaRngChannel::NewbornElectronGsFewScatter;
                RreaRngChannel const few_azimuth_ch = is_positron
                    ? RreaRngChannel::NewbornPositronGsFewAzimuth
                    : RreaRngChannel::NewbornElectronGsFewAzimuth;
                if (gs_n < tables.GsFewCollisionThreshold()) {
                    int const poisson_cap = static_cast<int>(std::ceil(
                        amrex::Real(3.0) * tables.GsFewCollisionThreshold()));
                    if (poisson_cap >= 255) {
                        amrex::Abort(
                            "RREA GS few-collision cap cannot pack into the "
                            "8-bit interaction-index field");
                    }
                    int const few_count = RreaPoissonSampleCapped(gs_n,
                        RreaRng::Uniform01(gs_key(few_count_ch, 0)),
                        poisson_cap);
                    for (int k = 0; k < few_count; ++k) {
                        amrex::Real const cos_t =
                            tables.SampleSingleElasticCosTheta(
                                is_positron, kinetic_energy_eV,
                                RreaRng::Uniform01(gs_key(
                                    few_scatter_ch,
                                    static_cast<std::uint64_t>(k + 1))));
                        deflect(cos_t, RreaRng::Uniform01(gs_key(
                            few_azimuth_ch,
                            static_cast<std::uint64_t>(k + 1))));
                    }
                } else {
                    amrex::Real const cos_t = tables.SampleGsCosTheta(
                        is_positron, kinetic_energy_eV, gs_n,
                        RreaRng::Uniform01(gs_key(angle_ch, 0)));
                    deflect(cos_t, RreaRng::Uniform01(gs_key(azimuth_ch, 0)));
                }
            };
            // dt_running_chord_2026_07_25: the substep loop no longer slices one
            // frozen chord.  Each substep builds its own chord from the CURRENT
            // direction, so elastic deflection and discrete recoil actually bend
            // the path the particle then follows, and the field work -- whose
            // projection direction is the chord's own endpoints-difference --
            // follows the direction the particle is really travelling.  Slicing
            // a frozen chord kept crediting forward work to a back-scattered
            // lepton for the rest of the step; substepping could not reduce that
            // because every slice reused the same stale direction.
            amrex::Real run_x = p.x_m;
            amrex::Real run_y = p.y_m;
            amrex::Real run_z = p.z_m;
            amrex::Real const sub_dt_s =
                residual_dt_s / static_cast<amrex::Real>(substeps);
            amrex::Real final_fraction = amrex::Real(0.0);
            bool terminal_interaction = false;
            bool terminal_at_path_point = false;
            bool exited_domain = false;
            std::uint64_t completed_substeps = 0;
            // One primitive, shared with the smoke that pins the time-budget
            // invariants -- do not reimplement the mapping inline.
            auto elapsed_fraction_at = [&](amrex::Real path_fraction) {
                return RreaNewbornElapsedStepFraction(
                    p.birth_elapsed_step_fraction,
                    residual_fraction,
                    completed_substeps,
                    substeps,
                    path_fraction);
            };
            for (std::uint64_t s = 0; s < substeps; ++s) {
                // The chord the particle will actually follow over this
                // substep, from the state it is actually in.  The header
                // primitive owns the speed law, the direction normalisation,
                // and the endpoint clip so the three species cannot drift
                // apart on any of them.
                RreaRunningChargedState const chord_state{
                    run_x,
                    run_y,
                    run_z,
                    dir_x,
                    dir_y,
                    dir_z,
                    kinetic_energy_eV};
                auto const chord = RreaBuildRunningChargedChord(
                    chord_state,
                    sub_dt_s,
                    residual_dt_s,
                    geom.ProbLo(0),
                    geom.ProbHi(0),
                    geom.ProbLo(1),
                    geom.ProbHi(1),
                    periodic_z);
                if (!chord.valid) {
                    break;
                }
                path = chord.path;
                if (!(path.full_length_m > amrex::Real(0.0))
                    || !(path.in_domain_length_m > amrex::Real(0.0))) {
                    exited_domain = path.exits_domain;
                    // The degenerate chord is now in `path`, so the post-loop
                    // final point must resolve against its ORIGIN, not against
                    // a fraction inherited from the previous chord.
                    final_fraction = amrex::Real(0.0);
                    break;
                }
                material_intervals = build_material_path_intervals(
                    coupling, path, density_ratio);
                if (material_intervals.empty()) {
                    amrex::Abort(
                        "RREA charged transient microchord has positive "
                        "in-domain length but no material intervals");
                }
                amrex::Real const f0 = path.in_domain_begin_fraction;
                amrex::Real const f1 = path.in_domain_end_fraction;
                final_fraction = f1;
                auto const field = path_field_work_and_average(
                    coupling, path, charge_sign, f0, f1);
                // Time ACTUALLY spent on this chord.  The field work is already
                // integrated only over [f0, f1], but the half-kick's rotation
                // scales with dt, so handing it the whole substep would
                // over-rotate a clipped microchord by 1/(f1-f0) -- energy right,
                // direction wrong, which no conservation ledger would catch.
                // The pre-migration code got this for free because its sub_dt_s
                // was defined as residual_dt_s * (f1 - f0).
                amrex::Real const traversed_dt_s = sub_dt_s * (f1 - f0);
                apply_field_half_kick(
                    field, amrex::Real(0.5) * traversed_dt_s);
                if (kinetic_energy_eV < coupling.LowEnergyCutoffEv()) {
                    final_fraction = f0;
                    terminal_at_path_point = true;
                    break;
                }
                if (!newborn_charged_energy_is_certified()) {
                    amrex::Abort(
                        "RREA newborn charged field impulse left the "
                        "certified transport-energy range before a table "
                        "query; the uncommitted transaction is rejected");
                }
                amrex::Real remaining_begin = f0;
                std::uint64_t event_ordinal = 0;
                while (remaining_begin < f1
                       && kinetic_energy_eV >= coupling.LowEnergyCutoffEv()) {
                    auto const packed = RreaTryPackTransientRngIndex(
                        true, p.root_species, p.transient_lineage,
                        s, event_ordinal, 0U);
                    if (!packed.valid) {
                        amrex::Abort(
                            "RREA newborn charged repeated-hazard RNG index "
                            "overflow; the uncommitted transaction is rejected");
                    }
                    amrex::Real const frozen_energy_eV = kinetic_energy_eV;
                    std::array<amrex::Real, 3> tau{
                        amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0)};
                    auto electron_hard_rate = [&](amrex::Real n) {
                        if (is_positron || !hard_moller_discrete_enabled
                            || !RreaHardMollerChannelOpen(
                                frozen_energy_eV,
                                coupling.HardMollerSecondaryThresholdEv())) {
                            return amrex::Real(0.0);
                        }
                        amrex::Real const mfp =
                            tables.ElectronHardMollerMeanFreePath(
                                frozen_energy_eV, n);
                        return mfp > amrex::Real(0.0)
                            ? amrex::Real(1.0) / mfp : amrex::Real(0.0);
                    };
                    auto positron_hard_rate = [&](amrex::Real n) {
                        if (!is_positron || !RreaHardBhabhaChannelOpen(
                                frozen_energy_eV,
                                coupling.HardMollerSecondaryThresholdEv())) {
                            return amrex::Real(0.0);
                        }
                        amrex::Real const mfp =
                            tables.PositronHardBhabhaMeanFreePath(
                                frozen_energy_eV, n);
                        return mfp > amrex::Real(0.0)
                            ? amrex::Real(1.0) / mfp : amrex::Real(0.0);
                    };
                    auto brems_rate = [&](amrex::Real n) {
                        bool const channel_open = is_positron
                            ? frozen_energy_eV > coupling.PhotonCutoffEv()
                            : RreaElectronHardBremsChannelOpen(
                                frozen_energy_eV,
                                coupling.PhotonCutoffEv());
                        if (!channel_open) {
                            return amrex::Real(0.0);
                        }
                        amrex::Real const mfp = is_positron
                            ? tables.PositronBremsstrahlungMeanFreePath(
                                frozen_energy_eV, n)
                            : tables.ElectronBremsstrahlungMeanFreePath(
                                frozen_energy_eV, n);
                        return mfp > amrex::Real(0.0)
                            ? amrex::Real(1.0) / mfp : amrex::Real(0.0);
                    };
                    auto annihilation_rate = [&](amrex::Real n) {
                        if (!is_positron) {
                            return amrex::Real(0.0);
                        }
                        amrex::Real const mfp =
                            tables.PositronAnnihilationMeanFreePath(
                                frozen_energy_eV, n);
                        return mfp > amrex::Real(0.0)
                            ? amrex::Real(1.0) / mfp
                            : amrex::Real(0.0);
                    };
                    auto hard_rate = [&](amrex::Real n) {
                        return is_positron
                            ? positron_hard_rate(n)
                            : electron_hard_rate(n);
                    };
                    tau[0] = integrate_material_rate(
                        material_intervals, path, remaining_begin, f1,
                        hard_rate);
                    tau[1] = integrate_material_rate(
                        material_intervals, path, remaining_begin, f1,
                        brems_rate);
                    tau[2] = integrate_material_rate(
                        material_intervals, path, remaining_begin, f1,
                        annihilation_rate);
                    if (!is_positron) {
                        amrex::Real const total_tau = tau[0] + tau[1];
                        amrex::Real const expected_hard_probability =
                            total_tau > amrex::Real(0.0)
                            ? probability_from_optical_depth(total_tau)
                                * tau[0] / total_tau
                            : amrex::Real(0.0);
                        newborn_fx.RecordHardMollerExpectation(
                            p.weight * expected_hard_probability);
                    }
                    auto total_rate = [&](amrex::Real n) {
                        return hard_rate(n)
                            + brems_rate(n) + annihilation_rate(n);
                    };
                    RreaRemainingSegmentHazard const hazard =
                        RreaResolveRemainingSegmentHazard(
                            tau, is_positron ? 3 : 2,
                            remaining_begin, f1,
                            RreaRng::Uniform01(RreaRngKey{
                                coupling.RngSeed(), p.root_rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                packed.value,
                                static_cast<std::uint64_t>(
                                    RreaRngChannel::NewbornCompetingOpticalDepth)}),
                            RreaRng::Uniform01(RreaRngKey{
                                coupling.RngSeed(), p.root_rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                packed.value,
                                static_cast<std::uint64_t>(
                                    RreaRngChannel::NewbornCompetingChannel)}),
                            [&](amrex::Real sampled_optical_depth) {
                                return fraction_at_material_optical_depth(
                                    material_intervals, path,
                                    remaining_begin, f1,
                                    sampled_optical_depth, total_rate);
                            });
                    RreaCompetingHazardSelection const& selection =
                        hazard.selection;
                    if (!selection.valid) {
                        amrex::Abort(
                            "RREA newborn charged competing-hazard selection "
                            "is invalid");
                    }
                    if (!selection.event) {
                        amrex::Real const reached_fraction = apply_newborn_drag(
                            remaining_begin, f1, frozen_energy_eV);
                        if (reached_fraction < f1
                            || kinetic_energy_eV
                                <= coupling.LowEnergyCutoffEv()) {
                            final_fraction = reached_fraction;
                            terminal_at_path_point = true;
                        }
                        remaining_begin = reached_fraction;
                        break;
                    }
                    amrex::Real const event_fraction = hazard.event_fraction;
                    amrex::Real const reached_fraction = apply_newborn_drag(
                        remaining_begin, event_fraction, frozen_energy_eV);
                    if (reached_fraction < event_fraction
                        || kinetic_energy_eV <= coupling.LowEnergyCutoffEv()) {
                        final_fraction = reached_fraction;
                        terminal_at_path_point = true;
                        break;
                    }
                    amrex::Real event_x = amrex::Real(0.0);
                    amrex::Real event_y = amrex::Real(0.0);
                    amrex::Real event_z = amrex::Real(0.0);
                    path.PointAtFullPathFraction(
                        event_fraction, event_x, event_y, event_z);
                    event_z = path.WrapZ(event_z);
                    amrex::Real const event_r = std::hypot(event_x, event_y);
                    amrex::Real const event_elapsed =
                        elapsed_fraction_at(event_fraction);
                    // Same revalidation contract as the live loops
                    // (threshold_null_event_2026_07): rates and the sampled
                    // depth are frozen at the iteration energy, and drag to
                    // the event can close the channel -- an EXPLICIT unbiased
                    // null event.  A channel closed at the frozen energy too
                    // means the selection itself was invalid; fail closed
                    // like the live loops instead of the former silent skip.
                    auto const newborn_channel_open_at =
                        [&](int channel, amrex::Real energy_eV) {
                            if (is_positron) {
                                auto const coefficients =
                                    tables.PositronTransportCoefficients(
                                        energy_eV, amrex::Real(1.0));
                                if (channel == 0) {
                                    return RreaHardBhabhaChannelOpen(
                                            energy_eV,
                                            coupling
                                                .HardMollerSecondaryThresholdEv())
                                        && coefficients.hard_bhabha_inverse_m
                                            > amrex::Real(0.0);
                                }
                                if (channel == 1) {
                                    return coefficients.tracked_brems_inverse_m
                                        > amrex::Real(0.0);
                                }
                                if (channel == 2) {
                                    return coefficients.annihilation_inverse_m
                                        > amrex::Real(0.0);
                                }
                                return false;
                            }
                            auto const coefficients =
                                tables.ElectronTransportCoefficients(
                                    energy_eV, amrex::Real(1.0));
                            if (channel == 0) {
                                return hard_moller_discrete_enabled
                                    && RreaHardMollerChannelOpen(
                                        energy_eV,
                                        coupling.HardMollerSecondaryThresholdEv())
                                    && coefficients.hard_moller_inverse_m
                                        > amrex::Real(0.0);
                            }
                            if (channel == 1) {
                                return RreaElectronHardBremsChannelOpen(
                                        energy_eV, coupling.PhotonCutoffEv())
                                    && coefficients.tracked_brems_inverse_m
                                        > amrex::Real(0.0);
                            }
                            return false;
                        };
                    bool const open_at_event =
                        kinetic_energy_eV >= coupling.LowEnergyCutoffEv()
                        && newborn_channel_open_at(
                            selection.channel, kinetic_energy_eV);
                    if (!open_at_event) {
                        bool const open_at_frozen =
                            frozen_energy_eV >= coupling.LowEnergyCutoffEv()
                            && newborn_channel_open_at(
                                selection.channel, frozen_energy_eV);
                        if (RreaClassifyChargedChannelRevalidation(
                                open_at_event, open_at_frozen)
                            == RreaChargedChannelRevalidation::Invalid) {
                            amrex::Abort(is_positron
                                ? "RREA newborn positron selected channel "
                                  "closed before its sampled event depth"
                                : "RREA newborn electron selected channel "
                                  "closed before its sampled event depth");
                        }
                        remaining_begin = event_fraction;
                        ++event_ordinal;
                        continue;
                    }
                    if (selection.channel == 0 && !is_positron) {
                            amrex::Real const before = kinetic_energy_eV;
                            amrex::Real secondary =
                                tables.SampleMollerSecondaryEnergy(
                                    before,
                                    RreaRng::Uniform01(RreaRngKey{
                                        coupling.RngSeed(),
                                        p.root_rng_particle_id,
                                        static_cast<std::uint64_t>(
                                            std::max(step, 0)),
                                        packed.value,
                                        static_cast<std::uint64_t>(
                                            RreaRngChannel::ElectronHardMollerEnergy)}));
                            auto const& sensitivity =
                                rrea::DebugTransportSensitivityOptions();
                            if (sensitivity.enable) {
                                amrex::Real const threshold =
                                    coupling.HardMollerSecondaryThresholdEv();
                                secondary = threshold
                                    + sensitivity.hard_moller_secondary_excess_energy
                                        * amrex::max(
                                            amrex::Real(0.0), secondary - threshold);
                            }
                            secondary = amrex::min(
                                amrex::Real(0.5) * before,
                                amrex::max(
                                    coupling.HardMollerSecondaryThresholdEv(),
                                    secondary));
                            amrex::Real parent_x = dir_x;
                            amrex::Real parent_y = dir_y;
                            amrex::Real parent_z = dir_z;
                            amrex::Real child_x = dir_x;
                            amrex::Real child_y = dir_y;
                            amrex::Real child_z = dir_z;
                            RreaSampleMollerLabDirections(
                                dir_x, dir_y, dir_z, before, secondary,
                                RreaRng::Uniform01(RreaRngKey{
                                    coupling.RngSeed(),
                                    p.root_rng_particle_id,
                                    static_cast<std::uint64_t>(
                                        std::max(step, 0)),
                                    packed.value,
                                    static_cast<std::uint64_t>(
                                        RreaRngChannel::ElectronHardMollerAzimuth)}),
                                parent_x, parent_y, parent_z,
                                child_x, child_y, child_z);
                            kinetic_energy_eV = amrex::max(
                                amrex::Real(0.0), before - secondary);
                            dir_x = parent_x; dir_y = parent_y; dir_z = parent_z;
                            newborn_fx.BeginGroup(RreaSecondaryProcess::HardMoller);
                            newborn_fx.RecordHardMollerEvent(p.weight, secondary);
                            bool const tracked_secondary = secondary
                                >= coupling.LowEnergyCutoffEv();
                            if (tracked_secondary) {
                                newborn_fx.AddElectron(KineticElectronSpawn{
                                    event_x, event_y, event_z,
                                    child_x, child_y, child_z,
                                    p.weight, secondary, event_elapsed});
                                newborn_fx.AccumulateIonizationEvent(
                                    0, event_r, event_z, p.weight,
                                    secondary, secondary);
                            } else {
                                newborn_fx.AccumulateIonizationEvent(
                                    0, event_r, event_z, p.weight,
                                    secondary, amrex::Real(0.0));
                                deposit_local_energy_as_ion_pairs(
                                    newborn_fx, event_r, event_z,
                                    p.weight, secondary);
                            }
                            newborn_fx.RecordTransportIonization(
                                p.weight, secondary,
                                !tracked_secondary, tracked_secondary);
                            newborn_fx.SetInteractionConservationClosure(
                                p.weight, before, kinetic_energy_eV);
                            newborn_fx.EndGroup();
                    } else if (selection.channel == 0 && is_positron) {
                            amrex::Real const before = kinetic_energy_eV;
                            amrex::Real secondary = amrex::min(
                                before,
                                tables.SamplePositronBhabhaSecondaryEnergy(
                                    before,
                                    RreaRng::Uniform01(RreaRngKey{
                                        coupling.RngSeed(),
                                        p.root_rng_particle_id,
                                        static_cast<std::uint64_t>(
                                            std::max(step, 0)),
                                        packed.value,
                                        static_cast<std::uint64_t>(
                                            RreaRngChannel::PositronBhabhaEnergy)})));
                            bool const secondary_ok =
                                secondary > amrex::Real(0.0)
                                && !(coupling.HardMollerSecondaryThresholdEv()
                                         > amrex::Real(0.0)
                                     && secondary
                                         < coupling.HardMollerSecondaryThresholdEv());
                            if (secondary_ok) {
                                amrex::Real parent_x = dir_x;
                                amrex::Real parent_y = dir_y;
                                amrex::Real parent_z = dir_z;
                                amrex::Real child_x = dir_x;
                                amrex::Real child_y = dir_y;
                                amrex::Real child_z = dir_z;
                                RreaSampleMollerLabDirections(
                                    dir_x, dir_y, dir_z, before, secondary,
                                    RreaRng::Uniform01(RreaRngKey{
                                        coupling.RngSeed(),
                                        p.root_rng_particle_id,
                                        static_cast<std::uint64_t>(
                                            std::max(step, 0)),
                                        packed.value,
                                        static_cast<std::uint64_t>(
                                            RreaRngChannel::PositronBhabhaAzimuth)}),
                                    parent_x, parent_y, parent_z,
                                    child_x, child_y, child_z);
                                kinetic_energy_eV = amrex::max(
                                    amrex::Real(0.0), before - secondary);
                                dir_x = parent_x; dir_y = parent_y; dir_z = parent_z;
                                newborn_fx.BeginGroup(RreaSecondaryProcess::HardBhabha);
                                bool const tracked_secondary = secondary
                                    >= coupling.LowEnergyCutoffEv();
                                if (tracked_secondary) {
                                    newborn_fx.AddElectron(KineticElectronSpawn{
                                        event_x, event_y, event_z,
                                        child_x, child_y, child_z,
                                        p.weight, secondary, event_elapsed});
                                    newborn_fx.AccumulatePositiveIonSourceOnly(
                                        0, event_r, event_z,
                                        p.weight, secondary);
                                } else {
                                    newborn_fx.AccumulateIonizationEvent(
                                        0, event_r, event_z, p.weight,
                                        secondary, amrex::Real(0.0));
                                    deposit_local_energy_as_ion_pairs(
                                        newborn_fx, event_r, event_z,
                                        p.weight, secondary);
                                }
                                newborn_fx.RecordTransportIonization(
                                    p.weight, secondary,
                                    !tracked_secondary, tracked_secondary);
                                newborn_fx.RecordPositronBhabhaEvent(
                                    p.weight, secondary, tracked_secondary);
                                newborn_fx.SetInteractionConservationClosure(
                                    p.weight, before, kinetic_energy_eV);
                                newborn_fx.EndGroup();
                            }
                    } else if (selection.channel == 1) {
                        amrex::Real const before = kinetic_energy_eV;
                        amrex::Real emitted_photon_energy = is_positron
                            ? tables.SamplePositronBremsstrahlungPhotonEnergy(
                                before,
                                RreaRng::Uniform01(RreaRngKey{
                                    coupling.RngSeed(), p.root_rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    packed.value,
                                    static_cast<std::uint64_t>(
                                        RreaRngChannel::PositronBremsPhotonEnergy)}))
                            : tables.SampleBremsstrahlungPhotonEnergy(
                                before,
                                RreaRng::Uniform01(RreaRngKey{
                                    coupling.RngSeed(), p.root_rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    packed.value,
                                    static_cast<std::uint64_t>(
                                        RreaRngChannel::BremsPhotonEnergy)}));
                        auto const brems_disposition =
                            RreaClassifyBremsEnergyDisposition(
                                before,
                                emitted_photon_energy,
                                coupling.PhotonCutoffEv());
                        emitted_photon_energy =
                            brems_disposition.photon_energy_eV;
                        amrex::Real emitted_photon_dir_x = dir_x;
                        amrex::Real emitted_photon_dir_y = dir_y;
                        amrex::Real emitted_photon_dir_z = dir_z;
                        RreaRngChannel const angle_ch = is_positron
                            ? RreaRngChannel::PositronBremsPhotonAngle
                            : RreaRngChannel::BremsPhotonAngle;
                        RreaRngChannel const azimuth_ch = is_positron
                            ? RreaRngChannel::PositronBremsPhotonAzimuth
                            : RreaRngChannel::BremsPhotonAzimuth;
                        RreaSampleConeDirection(
                            dir_x, dir_y, dir_z,
                            tables.SampleBremsstrahlungCosTheta(
                                before,
                                RreaRng::Uniform01(RreaRngKey{
                                    coupling.RngSeed(), p.root_rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    packed.value,
                                    static_cast<std::uint64_t>(angle_ch)})),
                            RreaRng::Uniform01(RreaRngKey{
                                coupling.RngSeed(), p.root_rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                packed.value,
                                static_cast<std::uint64_t>(azimuth_ch)}),
                            emitted_photon_dir_x,
                            emitted_photon_dir_y,
                            emitted_photon_dir_z);
                        RreaApplyPhotonRecoilToChargedDirection(
                            before, emitted_photon_energy,
                            emitted_photon_dir_x,
                            emitted_photon_dir_y,
                            emitted_photon_dir_z,
                            dir_x, dir_y, dir_z);
                        kinetic_energy_eV =
                            brems_disposition.parent_energy_after_eV;
                        newborn_fx.BeginGroup(RreaSecondaryProcess::Bremsstrahlung);
                        if (is_positron) {
                            newborn_fx.RecordPositronBremsPhoton(
                                p.weight, emitted_photon_energy);
                        } else {
                            newborn_fx.RecordBremsPhoton(
                                p.weight, emitted_photon_energy);
                        }
                        if (brems_disposition.commit_photon) {
                            newborn_fx.AddPhoton(PhotonSpawn{
                                event_x, event_y, event_z,
                                emitted_photon_dir_x,
                                emitted_photon_dir_y,
                                emitted_photon_dir_z,
                                p.weight, emitted_photon_energy,
                                event_elapsed});
                        } else if (
                            brems_disposition.local_deposit_energy_eV
                            > amrex::Real(0.0)) {
                            deposit_local_energy_as_ion_pairs(
                                newborn_fx, event_r, event_z,
                                p.weight,
                                brems_disposition
                                    .local_deposit_energy_eV);
                        }
                        newborn_fx.SetInteractionConservationClosure(
                            p.weight, before, kinetic_energy_eV);
                        newborn_fx.EndGroup();
                    } else if (selection.channel == 2 && is_positron) {
                        newborn_fx.BeginGroup(
                            RreaSecondaryProcess::PositronAnnihilation, true);
                        spawn_positron_annihilation(
                            newborn_fx,
                            event_x, event_y, event_z, event_r, event_z,
                            dir_x, dir_y, dir_z,
                            p.weight, kinetic_energy_eV, false,
                            p.root_rng_particle_id, packed.value,
                            event_elapsed);
                        newborn_fx.SetInteractionConservationClosure(
                            p.weight, kinetic_energy_eV, amrex::Real(0.0));
                        newborn_fx.EndGroup();
                        terminal_interaction = true;
                        final_fraction = event_fraction;
                        break;
                    }
                    if (kinetic_energy_eV < coupling.LowEnergyCutoffEv()) {
                        // A surviving hard interaction can consume the
                        // charged parent's remaining kinetic energy.  Finalize
                        // that transient at the sampled interaction point;
                        // applying the trailing field half or deferring it to
                        // the next WarpX step would resurrect a stopped child.
                        final_fraction = event_fraction;
                        terminal_at_path_point = true;
                        break;
                    }
                    remaining_begin = event_fraction;
                    ++event_ordinal;
                }
                if (terminal_interaction || terminal_at_path_point) {
                    break;
                }
                if (kinetic_energy_eV >= coupling.LowEnergyCutoffEv()) {
                    apply_newborn_gs(f0, f1, s);
                }
                apply_field_half_kick(
                    field, amrex::Real(0.5) * traversed_dt_s);
                if (kinetic_energy_eV < coupling.LowEnergyCutoffEv()) {
                    final_fraction = f1;
                    terminal_at_path_point = true;
                    break;
                }
                if (!newborn_charged_energy_is_certified()) {
                    amrex::Abort(
                        "RREA newborn charged trailing field impulse left the "
                        "certified transport-energy range; the uncommitted "
                        "transaction is rejected");
                }
                // Commit this microchord: the next one is rebuilt from here,
                // along whatever direction the scatter above left behind.
                if (!RreaAdvanceRunningChargedPosition(
                        path,
                        path.in_domain_end_fraction,
                        geom.ProbLo(0),
                        geom.ProbHi(0),
                        geom.ProbLo(1),
                        geom.ProbHi(1),
                        run_x,
                        run_y,
                        run_z)) {
                    exited_domain = true;
                    final_fraction = path.in_domain_end_fraction;
                    break;
                }
                if (path.exits_domain) {
                    exited_domain = true;
                    final_fraction = path.in_domain_end_fraction;
                    break;
                }
                // Counted only once this microchord is fully behind us, so that
                // elapsed_fraction_at stays (completed + within)/substeps for
                // every early exit above.  On normal completion the trailing
                // final_fraction pushes the sum past one and the clamp takes it.
                completed_substeps = s + 1U;
            }
            if (is_positron && positron_total_loss_eV > amrex::Real(0.0)) {
                newborn_fx.RecordPositronTransport(
                    p.weight, positron_total_loss_eV, false);
            }
            if (terminal_interaction) {
                return false;
            }
            amrex::Real final_x = amrex::Real(0.0);
            amrex::Real final_y = amrex::Real(0.0);
            amrex::Real final_z = amrex::Real(0.0);
            if (!newborn_final_point(
                    path, final_fraction, final_x, final_y, final_z)) {
                amrex::Abort(
                    "RREA newborn charged transport could not place its final "
                    "point in the half-open domain; the uncommitted "
                    "transaction is rejected");
            }
            amrex::Real const final_r = std::hypot(final_x, final_y);
            amrex::Real const final_elapsed =
                elapsed_fraction_at(final_fraction);
            if (terminal_at_path_point
                || kinetic_energy_eV < coupling.LowEnergyCutoffEv()) {
                if (is_positron) {
                    auto const packed = RreaTryPackTransientRngIndex(
                        true, p.root_species, p.transient_lineage,
                        std::min(
                            substeps, kRreaTransientSegmentCapacity - 1U),
                        0U, 0U);
                    if (!packed.valid) {
                        amrex::Abort(
                            "RREA newborn positron terminal RNG index overflow");
                    }
                    newborn_fx.BeginGroup(
                        RreaSecondaryProcess::PositronAnnihilation, true);
                    spawn_positron_annihilation(
                        newborn_fx,
                        final_x, final_y, final_z, final_r, final_z,
                        dir_x, dir_y, dir_z,
                        p.weight, kinetic_energy_eV, true,
                        p.root_rng_particle_id, packed.value,
                        final_elapsed);
                    newborn_fx.RecordPositronTransport(
                        p.weight, kinetic_energy_eV, true);
                    newborn_fx.SetInteractionConservationClosure(
                        p.weight, kinetic_energy_eV, amrex::Real(0.0));
                    newborn_fx.EndGroup();
                } else {
                    newborn_fx.BeginGroup(
                        RreaSecondaryProcess::LowEnergyDemotion, true);
                    newborn_fx.AccumulateLowEnergyElectron(
                        0, final_r, final_z, p.weight, amrex::Real(0.0));
                    deposit_local_energy_as_ion_pairs(
                        newborn_fx, final_r, final_z,
                        p.weight, kinetic_energy_eV);
                    newborn_fx.SetInteractionConservationClosure(
                        p.weight, kinetic_energy_eV, amrex::Real(0.0));
                    newborn_fx.EndGroup();
                }
                return false;
            }
            // Any microchord that left the domain ends the residual advance;
            // the flag is sticky because only the last chord is still in scope.
            if (exited_domain) {
                newborn_fx.BeginGroup(
                    RreaSecondaryProcess::ParticleEscape, true);
                newborn_fx.SetChargedEscapeConservationClosure(
                    p.weight, kinetic_energy_eV);
                newborn_fx.EndGroup();
                return false;
            }
            p.x_m = final_x;
            p.y_m = final_y;
            p.z_m = final_z;
            p.dir_x = dir_x;
            p.dir_y = dir_y;
            p.dir_z = dir_z;
            p.kinetic_or_photon_energy_eV = kinetic_energy_eV;
            p.birth_elapsed_step_fraction = amrex::Real(1.0);
            return true;
        };
        auto advance_photon_newborn = [&](RreaSecondaryParticle& p) -> bool {
            newborn_fx.SetParentContext(
                p.root_rng_particle_id, RreaSecondarySpecies::Photon,
                /*transient=*/true);
            amrex::Real const residual_fraction =
                RreaNewbornResidualFraction(p.birth_elapsed_step_fraction);
            if (!(residual_fraction > amrex::Real(0.0))) {
                return p.kinetic_or_photon_energy_eV
                    >= coupling.PhotonCutoffEv();
            }
            if (!RreaCartesianPositionInHalfOpenRzDomain(
                    p.x_m, p.y_m, p.z_m,
                    geom.ProbLo(0), geom.ProbHi(0),
                    geom.ProbLo(1), geom.ProbHi(1))) {
                amrex::Abort(
                    "RREA photon transient was born outside the half-open "
                    "domain; the uncommitted transaction is rejected");
            }
            static constexpr amrex::Real c_m_per_s =
                kRreaSpeedOfLightMPerS;
            amrex::Real dir_x = p.dir_x;
            amrex::Real dir_y = p.dir_y;
            amrex::Real dir_z = p.dir_z;
            RreaNormalizeDirection(dir_x, dir_y, dir_z);
            amrex::Real photon_energy_eV =
                p.kinetic_or_photon_energy_eV;
            if (photon_energy_eV < coupling.PhotonCutoffEv()) {
                newborn_fx.BeginGroup(
                    RreaSecondaryProcess::LowEnergyDemotion, true);
                deposit_local_energy_as_ion_pairs(
                    newborn_fx, std::hypot(p.x_m, p.y_m), p.z_m,
                    p.weight, photon_energy_eV);
                newborn_fx.SetInteractionConservationClosure(
                    p.weight, photon_energy_eV, amrex::Real(0.0));
                newborn_fx.EndGroup();
                return false;
            }
            amrex::Real const chord_m = c_m_per_s * dt_s * residual_fraction;
            amrex::Real const end_x = p.x_m + chord_m * dir_x;
            amrex::Real const end_y = p.y_m + chord_m * dir_y;
            amrex::Real const end_z = p.z_m + chord_m * dir_z;
            RreaTransportPathSegment path = ClipRzTransportPath(
                std::hypot(p.x_m, p.y_m),
                std::atan2(p.y_m, p.x_m),
                p.z_m,
                std::hypot(end_x, end_y),
                std::atan2(end_y, end_x),
                end_z,
                geom.ProbLo(0),
                geom.ProbHi(0),
                geom.ProbLo(1),
                geom.ProbHi(1),
                periodic_z);
            if (!(path.full_length_m > amrex::Real(0.0))
                || !(path.in_domain_length_m > amrex::Real(0.0))) {
                if (path.exits_domain) {
                    newborn_fx.BeginGroup(
                        RreaSecondaryProcess::PhotonEscape, true);
                    newborn_fx.RecordPhotonEscape(p.weight, photon_energy_eV);
                    newborn_fx.AddEscapedConservationEnergy(
                        p.weight, photon_energy_eV);
                    newborn_fx.SetInteractionConservationClosure(
                        p.weight, photon_energy_eV, amrex::Real(0.0));
                    newborn_fx.EndGroup();
                    return false;
                }
                return true;
            }
            amrex::Real elapsed_path_start =
                p.birth_elapsed_step_fraction;
            std::uint64_t event_ordinal = 0;
            while (true) {
                auto const packed = RreaTryPackTransientRngIndex(
                    true, p.root_species, p.transient_lineage,
                    0U, event_ordinal, 0U);
                if (!packed.valid) {
                    amrex::Abort(
                        "RREA newborn photon repeated-hazard RNG index "
                        "overflow; the uncommitted transaction is rejected");
                }
                amrex::Real const density_path_m = density_integrated_path_m(
                    coupling, path, path.in_domain_end_fraction,
                    density_ratio);
                amrex::Real const mfp = tables.PhotonFeedbackMeanFreePath(
                    photon_energy_eV, amrex::Real(1.0));
                amrex::Real const tau = density_path_m / mfp;
                amrex::Real const u_tau = RreaRng::Uniform01(RreaRngKey{
                    coupling.RngSeed(), p.root_rng_particle_id,
                    static_cast<std::uint64_t>(std::max(step, 0)),
                    packed.value,
                    static_cast<std::uint64_t>(
                        RreaRngChannel::NewbornCompetingOpticalDepth)});
                RreaRemainingSegmentHazard const hazard =
                    RreaResolveRemainingSegmentHazard(
                        {tau, amrex::Real(0.0), amrex::Real(0.0)},
                        1,
                        path.in_domain_begin_fraction,
                        path.in_domain_end_fraction,
                        u_tau,
                        amrex::Real(0.0),
                        [&](amrex::Real sampled_optical_depth) {
                            amrex::Real const target_density_path_m =
                                sampled_optical_depth * mfp;
                            return fraction_at_density_integrated_path_m(
                                coupling,
                                path,
                                target_density_path_m,
                                density_ratio);
                        });
                if (!hazard.selection.event) {
                    amrex::Real final_x = amrex::Real(0.0);
                    amrex::Real final_y = amrex::Real(0.0);
                    amrex::Real final_z = amrex::Real(0.0);
                    if (!newborn_final_point(
                            path, path.in_domain_end_fraction,
                            final_x, final_y, final_z)) {
                        amrex::Abort(
                            "RREA newborn photon could not place its final "
                            "point; the uncommitted transaction is rejected");
                    }
                    if (path.exits_domain) {
                        newborn_fx.BeginGroup(
                            RreaSecondaryProcess::PhotonEscape, true);
                        newborn_fx.RecordPhotonEscape(
                            p.weight, photon_energy_eV);
                        newborn_fx.AddEscapedConservationEnergy(
                            p.weight, photon_energy_eV);
                        newborn_fx.SetInteractionConservationClosure(
                            p.weight, photon_energy_eV, amrex::Real(0.0));
                        newborn_fx.EndGroup();
                        return false;
                    }
                    p.x_m = final_x; p.y_m = final_y; p.z_m = final_z;
                    p.dir_x = dir_x; p.dir_y = dir_y; p.dir_z = dir_z;
                    p.kinetic_or_photon_energy_eV = photon_energy_eV;
                    p.birth_elapsed_step_fraction = amrex::Real(1.0);
                    return true;
                }
                amrex::Real const event_fraction = hazard.event_fraction;
                amrex::Real const event_distance =
                    path.full_length_m
                    * (event_fraction - path.in_domain_begin_fraction);
                amrex::Real const remaining_m = amrex::max(
                    amrex::Real(0.0), path.full_length_m - event_distance);
                amrex::Real event_x = amrex::Real(0.0);
                amrex::Real event_y = amrex::Real(0.0);
                amrex::Real event_z = amrex::Real(0.0);
                path.PointAtFullPathFraction(
                    event_fraction, event_x, event_y, event_z);
                event_z = path.WrapZ(event_z);
                amrex::Real const event_r = std::hypot(event_x, event_y);
                amrex::Real const event_elapsed = amrex::min(
                    amrex::Real(1.0),
                    elapsed_path_start
                        + event_distance
                            / amrex::max(
                                c_m_per_s * dt_s,
                                std::numeric_limits<amrex::Real>::min()));
                RreaPhotonChannel const channel = tables.SamplePhotonChannel(
                    photon_energy_eV,
                    RreaRng::Uniform01(RreaRngKey{
                        coupling.RngSeed(), p.root_rng_particle_id,
                        static_cast<std::uint64_t>(std::max(step, 0)),
                        packed.value,
                        static_cast<std::uint64_t>(
                            RreaRngChannel::NewbornCompetingChannel)}));
                if (channel == RreaPhotonChannel::Compton) {
                    amrex::Real const incident = photon_energy_eV;
                    auto const state =
                        tables.SampleComptonKleinNishinaFinalState(
                            incident,
                            RreaRng::Uniform01(RreaRngKey{
                                coupling.RngSeed(), p.root_rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                packed.value,
                                static_cast<std::uint64_t>(
                                    RreaRngChannel::ComptonRecoil)}),
                            RreaRng::Uniform01(RreaRngKey{
                                coupling.RngSeed(), p.root_rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                packed.value,
                                static_cast<std::uint64_t>(
                                    RreaRngChannel::ComptonScatter)}));
                    amrex::Real next_x, next_y, next_z;
                    RreaSampleConeDirection(
                        dir_x, dir_y, dir_z, state.cos_theta,
                        RreaRng::Uniform01(RreaRngKey{
                            coupling.RngSeed(), p.root_rng_particle_id,
                            static_cast<std::uint64_t>(std::max(step, 0)),
                            packed.value,
                            static_cast<std::uint64_t>(
                                RreaRngChannel::ComptonScatterAzimuth)}),
                        next_x, next_y, next_z);
                    amrex::Real recoil_x = incident * dir_x
                        - state.scattered_photon_energy_eV * next_x;
                    amrex::Real recoil_y = incident * dir_y
                        - state.scattered_photon_energy_eV * next_y;
                    amrex::Real recoil_z = incident * dir_z
                        - state.scattered_photon_energy_eV * next_z;
                    RreaNormalizeDirection(recoil_x, recoil_y, recoil_z);
                    bool const recoil_tracked =
                        state.recoil_electron_energy_eV
                        >= coupling.LowEnergyCutoffEv();
                    newborn_fx.BeginGroup(
                        RreaSecondaryProcess::Compton,
                        state.scattered_photon_energy_eV
                            < coupling.PhotonCutoffEv());
                    if (recoil_tracked) {
                        newborn_fx.AddElectron(KineticElectronSpawn{
                            event_x, event_y, event_z,
                            recoil_x, recoil_y, recoil_z,
                            p.weight, state.recoil_electron_energy_eV,
                            event_elapsed});
                        newborn_fx.AccumulateIonizationEvent(
                            0, event_r, event_z, p.weight,
                            state.recoil_electron_energy_eV,
                            state.recoil_electron_energy_eV);
                    } else {
                        newborn_fx.AccumulateIonizationEvent(
                            0, event_r, event_z, p.weight,
                            state.recoil_electron_energy_eV,
                            amrex::Real(0.0));
                        deposit_local_energy_as_ion_pairs(
                            newborn_fx, event_r, event_z, p.weight,
                            state.recoil_electron_energy_eV);
                    }
                    newborn_fx.RecordTransportIonization(
                        p.weight, amrex::Real(0.0),
                        !recoil_tracked, recoil_tracked);
                    auto const flow = RreaComptonPhotonEnergyFlow(
                        state.recoil_electron_energy_eV,
                        state.scattered_photon_energy_eV,
                        coupling.LowEnergyCutoffEv(),
                        coupling.PhotonCutoffEv());
                    newborn_fx.RecordComptonInteraction(
                        p.weight, incident,
                        state.recoil_electron_energy_eV,
                        state.scattered_photon_energy_eV,
                        flow.charged_kinetic_rest_mass_eV,
                        flow.local_recoil_binding_subcutoff_eV);
                    photon_energy_eV = state.scattered_photon_energy_eV;
                    if (photon_energy_eV < coupling.PhotonCutoffEv()) {
                        deposit_local_energy_as_ion_pairs(
                            newborn_fx, event_r, event_z,
                            p.weight, photon_energy_eV);
                        newborn_fx.SetInteractionConservationClosure(
                            p.weight, incident, amrex::Real(0.0));
                        newborn_fx.EndGroup();
                        return false;
                    }
                    newborn_fx.SetInteractionConservationClosure(
                        p.weight, incident, photon_energy_eV);
                    newborn_fx.EndGroup();
                    dir_x = next_x; dir_y = next_y; dir_z = next_z;
                    if (!(remaining_m > amrex::Real(0.0))) {
                        p.x_m = event_x; p.y_m = event_y; p.z_m = event_z;
                        p.dir_x = dir_x; p.dir_y = dir_y; p.dir_z = dir_z;
                        p.kinetic_or_photon_energy_eV = photon_energy_eV;
                        p.birth_elapsed_step_fraction = amrex::Real(1.0);
                        return true;
                    }
                    amrex::Real const target_x = event_x + remaining_m * dir_x;
                    amrex::Real const target_y = event_y + remaining_m * dir_y;
                    amrex::Real const target_z = event_z + remaining_m * dir_z;
                    path = ClipRzTransportPath(
                        event_r, std::atan2(event_y, event_x), event_z,
                        std::hypot(target_x, target_y),
                        std::atan2(target_y, target_x), target_z,
                        geom.ProbLo(0), geom.ProbHi(0),
                        geom.ProbLo(1), geom.ProbHi(1), periodic_z);
                    elapsed_path_start = event_elapsed;
                    ++event_ordinal;
                    continue;
                }
                if (channel == RreaPhotonChannel::Photoelectric) {
                    auto const state = tables.SamplePhotoelectricFinalState(
                        photon_energy_eV,
                        RreaRng::Uniform01(RreaRngKey{
                            coupling.RngSeed(), p.root_rng_particle_id,
                            static_cast<std::uint64_t>(std::max(step, 0)),
                            packed.value,
                            static_cast<std::uint64_t>(
                                RreaRngChannel::Photoelectric)}));
                    amrex::Real const electron_energy = std::min(
                        state.photoelectron_energy_eV, photon_energy_eV);
                    bool const tracked = electron_energy
                        >= coupling.LowEnergyCutoffEv();
                    newborn_fx.BeginGroup(
                        RreaSecondaryProcess::Photoelectric, true);
                    if (tracked) {
                        amrex::Real electron_x, electron_y, electron_z;
                        RreaSampleConeDirection(
                            dir_x, dir_y, dir_z,
                            tables.SamplePhotoelectronCosTheta(
                                electron_energy,
                                RreaRng::Uniform01(RreaRngKey{
                                    coupling.RngSeed(), p.root_rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    packed.value,
                                    static_cast<std::uint64_t>(
                                        RreaRngChannel::PhotoelectricAngle)})),
                            RreaRng::Uniform01(RreaRngKey{
                                coupling.RngSeed(), p.root_rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                packed.value,
                                static_cast<std::uint64_t>(
                                    RreaRngChannel::PhotoelectricAzimuth)}),
                            electron_x, electron_y, electron_z);
                        newborn_fx.AddElectron(KineticElectronSpawn{
                            event_x, event_y, event_z,
                            electron_x, electron_y, electron_z,
                            p.weight, electron_energy, event_elapsed});
                        newborn_fx.AccumulateIonizationEvent(
                            0, event_r, event_z, p.weight,
                            electron_energy, electron_energy);
                    } else {
                        newborn_fx.AccumulateIonizationEvent(
                            0, event_r, event_z, p.weight,
                            electron_energy, amrex::Real(0.0));
                        deposit_local_energy_as_ion_pairs(
                            newborn_fx, event_r, event_z,
                            p.weight, electron_energy);
                    }
                    newborn_fx.RecordTransportIonization(
                        p.weight, amrex::Real(0.0), !tracked, tracked);
                    if (state.binding_energy_eV > amrex::Real(0.0)) {
                        deposit_local_energy_as_ion_pairs(
                            newborn_fx, event_r, event_z,
                            p.weight, state.binding_energy_eV);
                    }
                    auto const flow = RreaPhotoelectricPhotonEnergyFlow(
                        electron_energy, state.binding_energy_eV,
                        coupling.LowEnergyCutoffEv());
                    newborn_fx.RecordPhotoelectricInteraction(
                        p.weight, photon_energy_eV, electron_energy,
                        state.binding_energy_eV,
                        flow.charged_kinetic_rest_mass_eV,
                        flow.local_recoil_binding_subcutoff_eV);
                    newborn_fx.SetInteractionConservationClosure(
                        p.weight, photon_energy_eV, amrex::Real(0.0));
                    newborn_fx.EndGroup();
                    return false;
                }
                auto const pair = tables.SamplePairFinalState(
                    photon_energy_eV, channel,
                    RreaRng::Uniform01(RreaRngKey{
                        coupling.RngSeed(), p.root_rng_particle_id,
                        static_cast<std::uint64_t>(std::max(step, 0)),
                        packed.value,
                        static_cast<std::uint64_t>(RreaRngChannel::PairInvariant)}),
                    RreaRng::Uniform01(RreaRngKey{
                        coupling.RngSeed(), p.root_rng_particle_id,
                        static_cast<std::uint64_t>(std::max(step, 0)),
                        packed.value,
                        static_cast<std::uint64_t>(RreaRngChannel::PairAngle)}),
                    RreaRng::Uniform01(RreaRngKey{
                        coupling.RngSeed(), p.root_rng_particle_id,
                        static_cast<std::uint64_t>(std::max(step, 0)),
                        packed.value,
                        static_cast<std::uint64_t>(RreaRngChannel::PairAzimuth)}),
                    RreaRng::Uniform01(RreaRngKey{
                        coupling.RngSeed(), p.root_rng_particle_id,
                        static_cast<std::uint64_t>(std::max(step, 0)),
                        packed.value,
                        static_cast<std::uint64_t>(RreaRngChannel::PairLeptonPolar)}),
                    RreaRng::Uniform01(RreaRngKey{
                        coupling.RngSeed(), p.root_rng_particle_id,
                        static_cast<std::uint64_t>(std::max(step, 0)),
                        packed.value,
                        static_cast<std::uint64_t>(RreaRngChannel::PairLeptonAzimuth)}));
                if (!pair.valid) {
                    amrex::Abort(
                        "RREA newborn photon sampled invalid pair final state");
                }
                if (channel == RreaPhotonChannel::PairTriplet
                    && (!pair.has_recoil_electron
                        || !pair.creates_target_ion)) {
                    amrex::Abort(
                        "RREA newborn triplet final state omitted its recoil "
                        "electron or target-ion source");
                }
                newborn_fx.BeginGroup(
                    pair.channel == RreaPhotonChannel::PairTriplet
                        ? RreaSecondaryProcess::PairTriplet
                        : RreaSecondaryProcess::PairNuclear,
                    true);
                amrex::Real electron_x, electron_y, electron_z;
                amrex::Real pair_positron_dir_x;
                amrex::Real pair_positron_dir_y;
                amrex::Real pair_positron_dir_z;
                RreaRotateLocalDirectionToAxis(
                    dir_x, dir_y, dir_z,
                    pair.electron_dir_x, pair.electron_dir_y,
                    pair.electron_dir_z,
                    electron_x, electron_y, electron_z);
                RreaRotateLocalDirectionToAxis(
                    dir_x, dir_y, dir_z,
                    pair.positron_dir_x, pair.positron_dir_y,
                    pair.positron_dir_z,
                    pair_positron_dir_x,
                    pair_positron_dir_y,
                    pair_positron_dir_z);
                if (pair.electron_energy_eV >= coupling.LowEnergyCutoffEv()) {
                    newborn_fx.AddElectron(KineticElectronSpawn{
                        event_x, event_y, event_z,
                        electron_x, electron_y, electron_z,
                        p.weight, pair.electron_energy_eV, event_elapsed});
                } else {
                    newborn_fx.AccumulateLowEnergyElectron(
                        0, event_r, event_z, p.weight, amrex::Real(0.0));
                    deposit_local_energy_as_ion_pairs(
                        newborn_fx, event_r, event_z,
                        p.weight, pair.electron_energy_eV);
                }
                if (pair.positron_energy_eV >= coupling.LowEnergyCutoffEv()) {
                    newborn_fx.AddPositron(KineticPositronSpawn{
                        event_x, event_y, event_z,
                        pair_positron_dir_x,
                        pair_positron_dir_y,
                        pair_positron_dir_z,
                        p.weight, pair.positron_energy_eV, event_elapsed});
                } else {
                    spawn_positron_annihilation(
                        newborn_fx,
                        event_x, event_y, event_z, event_r, event_z,
                        pair_positron_dir_x,
                        pair_positron_dir_y,
                        pair_positron_dir_z,
                        p.weight, pair.positron_energy_eV, true,
                        p.root_rng_particle_id, packed.value,
                        event_elapsed);
                    newborn_fx.RecordPositronTransport(
                        p.weight, pair.positron_energy_eV, true);
                }
                if (pair.has_recoil_electron) {
                    amrex::Real recoil_x, recoil_y, recoil_z;
                    RreaRotateLocalDirectionToAxis(
                        dir_x, dir_y, dir_z,
                        pair.recoil_dir_x, pair.recoil_dir_y,
                        pair.recoil_dir_z,
                        recoil_x, recoil_y, recoil_z);
                    if (pair.recoil_electron_energy_eV
                        >= coupling.LowEnergyCutoffEv()) {
                        newborn_fx.AddElectron(KineticElectronSpawn{
                            event_x, event_y, event_z,
                            recoil_x, recoil_y, recoil_z,
                            p.weight, pair.recoil_electron_energy_eV,
                            event_elapsed});
                    }
                    newborn_fx.AccumulateIonizationEvent(
                        0, event_r, event_z, p.weight,
                        pair.recoil_electron_energy_eV, amrex::Real(0.0));
                    if (pair.recoil_electron_energy_eV
                        < coupling.LowEnergyCutoffEv()) {
                        deposit_local_energy_as_ion_pairs(
                            newborn_fx, event_r, event_z,
                            p.weight, pair.recoil_electron_energy_eV);
                    }
                }
                if (pair.local_deposit_energy_eV > amrex::Real(0.0)) {
                    deposit_local_energy_as_ion_pairs(
                        newborn_fx, event_r, event_z,
                        p.weight, pair.local_deposit_energy_eV);
                }
                auto const flow = RreaPairPhotonEnergyFlow(
                    pair.electron_energy_eV, pair.positron_energy_eV,
                    pair.recoil_electron_energy_eV,
                    pair.local_deposit_energy_eV,
                    coupling.LowEnergyCutoffEv(),
                    pair.has_recoil_electron);
                newborn_fx.RecordPairProduction(
                    p.weight, photon_energy_eV,
                    pair.electron_energy_eV, pair.positron_energy_eV,
                    pair.recoil_electron_energy_eV,
                    flow.charged_kinetic_rest_mass_eV,
                    flow.local_recoil_binding_subcutoff_eV,
                    pair.channel == RreaPhotonChannel::PairTriplet);
                newborn_fx.SetInteractionConservationClosure(
                    p.weight, photon_energy_eV, amrex::Real(0.0));
                newborn_fx.EndGroup();
                return false;
            }
        };
        auto append_surviving_particle = [&](RreaSecondaryParticle const& particle) {
            bool const finite =
                std::isfinite(static_cast<double>(particle.x_m))
                && std::isfinite(static_cast<double>(particle.y_m))
                && std::isfinite(static_cast<double>(particle.z_m))
                && std::isfinite(static_cast<double>(particle.dir_x))
                && std::isfinite(static_cast<double>(particle.dir_y))
                && std::isfinite(static_cast<double>(particle.dir_z))
                && std::isfinite(static_cast<double>(particle.weight))
                && std::isfinite(static_cast<double>(particle.kinetic_or_photon_energy_eV))
                && std::isfinite(static_cast<double>(
                    particle.birth_elapsed_step_fraction));
            bool const valid_energy =
                particle.species == RreaSecondarySpecies::Photon
                ? particle.kinetic_or_photon_energy_eV > amrex::Real(0.0)
                : particle.kinetic_or_photon_energy_eV >= amrex::Real(0.0);
            bool const valid_fraction =
                particle.birth_elapsed_step_fraction >= amrex::Real(0.0)
                && particle.birth_elapsed_step_fraction <= amrex::Real(1.0);
            if (!finite || particle.weight <= amrex::Real(0.0) || !valid_energy
                || !valid_fraction) {
                amrex::Abort("RREA secondary transaction contains an invalid particle payload");
            }
            switch (particle.species) {
            case RreaSecondarySpecies::Electron:
                spawn_x.push_back(particle.x_m); spawn_y.push_back(particle.y_m);
                spawn_z.push_back(particle.z_m); spawn_ux.push_back(particle.dir_x);
                spawn_uy.push_back(particle.dir_y); spawn_uz.push_back(particle.dir_z);
                spawn_weight.push_back(particle.weight);
                spawn_energy.push_back(particle.kinetic_or_photon_energy_eV);
                break;
            case RreaSecondarySpecies::Photon:
                photon_x.push_back(particle.x_m); photon_y.push_back(particle.y_m);
                photon_z.push_back(particle.z_m); photon_ux.push_back(particle.dir_x);
                photon_uy.push_back(particle.dir_y); photon_uz.push_back(particle.dir_z);
                photon_weight.push_back(particle.weight);
                photon_energy.push_back(particle.kinetic_or_photon_energy_eV);
                break;
            case RreaSecondarySpecies::Positron:
                positron_x.push_back(particle.x_m); positron_y.push_back(particle.y_m);
                positron_z.push_back(particle.z_m); positron_ux.push_back(particle.dir_x);
                positron_uy.push_back(particle.dir_y); positron_uz.push_back(particle.dir_z);
                positron_weight.push_back(particle.weight);
                positron_energy.push_back(particle.kinetic_or_photon_energy_eV);
                break;
            default:
                amrex::Abort(
                    "RREA secondary transaction contains an unknown particle species");
            }
        };
        // Build and exhaust a deterministic per-root FIFO before population
        // preflight.  Interaction groups retain immutable birth products for
        // conservation; only final surviving payloads reach AddNParticles.
        trace_transport_phase(
            "fifo.begin", step, time_s, pending_side_effects.groups.size());
        std::vector<RreaSecondaryParticle> transient_work;
        std::size_t initial_transient_count = 0;
        for (auto const& group : pending_side_effects.groups) {
            for (auto const& particle : group.particles) {
                bool const known_species =
                    particle.species == RreaSecondarySpecies::Electron
                    || particle.species == RreaSecondarySpecies::Photon
                    || particle.species == RreaSecondarySpecies::Positron;
                bool const known_root_species =
                    particle.root_species == RreaSecondarySpecies::Electron
                    || particle.root_species == RreaSecondarySpecies::Photon
                    || particle.root_species == RreaSecondarySpecies::Positron;
                bool const finite_payload =
                    std::isfinite(static_cast<double>(particle.x_m))
                    && std::isfinite(static_cast<double>(particle.y_m))
                    && std::isfinite(static_cast<double>(particle.z_m))
                    && std::isfinite(static_cast<double>(particle.dir_x))
                    && std::isfinite(static_cast<double>(particle.dir_y))
                    && std::isfinite(static_cast<double>(particle.dir_z))
                    && std::isfinite(static_cast<double>(particle.weight))
                    && std::isfinite(static_cast<double>(
                        particle.kinetic_or_photon_energy_eV))
                    && std::isfinite(static_cast<double>(
                        particle.birth_elapsed_step_fraction));
                bool const valid_energy =
                    particle.species == RreaSecondarySpecies::Photon
                    ? particle.kinetic_or_photon_energy_eV > amrex::Real(0.0)
                    : particle.kinetic_or_photon_energy_eV >= amrex::Real(0.0);
                if (!known_species || !known_root_species || !finite_payload
                    || !(particle.weight > amrex::Real(0.0)) || !valid_energy
                    || particle.birth_elapsed_step_fraction < amrex::Real(0.0)
                    || particle.birth_elapsed_step_fraction > amrex::Real(1.0)
                    || particle.transient_lineage
                        >= kRreaTransientLineageCapacity) {
                    amrex::Abort(
                        "RREA transient FIFO received an invalid birth payload; "
                        "the uncommitted transaction is rejected");
                }
            }
            if (group.particles.size()
                > std::numeric_limits<std::size_t>::max()
                    - initial_transient_count) {
                amrex::Abort(
                    "RREA transient FIFO initial-size overflow; the "
                    "uncommitted transaction is rejected");
            }
            initial_transient_count += group.particles.size();
        }
        transient_work.reserve(initial_transient_count);
        for (auto const& group : pending_side_effects.groups) {
            transient_work.insert(
                transient_work.end(),
                group.particles.begin(), group.particles.end());
        }
        std::unordered_map<std::uint64_t, std::array<std::uint64_t, 3>>
            next_lineage_by_root;
        for (auto const& particle : transient_work) {
            if (particle.transient_lineage
                >= kRreaTransientLineageCapacity) {
                amrex::Abort(
                    "RREA initial transient lineage exceeds 14 bits; the "
                    "uncommitted transaction is rejected");
            }
            auto& next = next_lineage_by_root[particle.root_rng_particle_id]
                [species_index(particle.root_species)];
            next = std::max(next, particle.transient_lineage + 1U);
        }
        auto allocate_lineage = [&](std::uint64_t key,
                                    RreaSecondarySpecies species) {
            auto& next = next_lineage_by_root[key][species_index(species)];
            if (next >= kRreaTransientLineageCapacity) {
                amrex::Abort(
                    "RREA transient FIFO lineage overflow; the uncommitted "
                    "transaction is rejected");
            }
            return next++;
        };
        std::vector<RreaSecondaryParticle> final_survivors;
        final_survivors.reserve(initial_transient_count);
        std::size_t scanned_newborn_group_count = 0;
        for (std::size_t cursor = 0; cursor < transient_work.size(); ++cursor) {
            RreaSecondaryParticle particle = transient_work[cursor];
            if (!transient_energy_is_certified(particle)) {
                amrex::Abort(
                    "RREA transient FIFO particle is outside its certified "
                    "transport-energy range; the uncommitted transaction is "
                    "rejected before any table query");
            }
            bool survives = true;
            if (particle.birth_elapsed_step_fraction < amrex::Real(1.0)) {
                survives = particle.species == RreaSecondarySpecies::Photon
                    ? advance_photon_newborn(particle)
                    : advance_charged_newborn(particle);
            }
            while (scanned_newborn_group_count < newborn_fx.groups.size()) {
                auto& created_group =
                    newborn_fx.groups[scanned_newborn_group_count++];
                for (auto& child : created_group.particles) {
                    child.root_rng_particle_id = particle.root_rng_particle_id;
                    child.root_species = particle.root_species;
                    child.transient_lineage = allocate_lineage(
                        child.root_rng_particle_id, child.root_species);
                    if (transient_work.size()
                        >= static_cast<std::size_t>(
                            std::numeric_limits<amrex::Long>::max())) {
                        amrex::Abort(
                            "RREA transient FIFO size overflow; the "
                            "uncommitted transaction is rejected");
                    }
                    transient_work.push_back(child);
                }
            }
            if (survives) {
                particle.birth_elapsed_step_fraction = amrex::Real(1.0);
                final_survivors.push_back(std::move(particle));
            }
        }
        pending_side_effects.AppendGroupsFrom(newborn_fx);
        trace_transport_phase(
            "fifo.done", step, time_s, pending_side_effects.groups.size());
        validate_complete_transaction();
        trace_transport_phase(
            "validation.done", step, time_s, pending_side_effects.groups.size());

        // Immutable group payloads retain birth-state products for the
        // conservation ledgers.  Validate the separate final-insertion list
        // at its transported endpoint before preflight mutates any container.
        amrex::Long final_survivor_errors = 0;
        for (auto const& survivor : final_survivors) {
            bool const known_species =
                survivor.species == RreaSecondarySpecies::Electron
                || survivor.species == RreaSecondarySpecies::Photon
                || survivor.species == RreaSecondarySpecies::Positron;
            bool const finite_payload =
                std::isfinite(static_cast<double>(survivor.x_m))
                && std::isfinite(static_cast<double>(survivor.y_m))
                && std::isfinite(static_cast<double>(survivor.z_m))
                && std::isfinite(static_cast<double>(survivor.dir_x))
                && std::isfinite(static_cast<double>(survivor.dir_y))
                && std::isfinite(static_cast<double>(survivor.dir_z))
                && std::isfinite(static_cast<double>(survivor.weight))
                && std::isfinite(static_cast<double>(
                    survivor.kinetic_or_photon_energy_eV));
            bool const valid_energy =
                survivor.species == RreaSecondarySpecies::Photon
                ? survivor.kinetic_or_photon_energy_eV > amrex::Real(0.0)
                : survivor.kinetic_or_photon_energy_eV
                    >= coupling.LowEnergyCutoffEv();
            if (!known_species || !finite_payload
                || !(survivor.weight > amrex::Real(0.0)) || !valid_energy
                || !transient_energy_is_certified(survivor)
                || !coupling.SecondaryGroupPositionInDomain(
                    0, std::hypot(survivor.x_m, survivor.y_m),
                    survivor.z_m)) {
                ++final_survivor_errors;
            }
        }
        amrex::ParallelDescriptor::ReduceLongSum(final_survivor_errors);
        if (final_survivor_errors != 0) {
            amrex::Abort(
                "RREA transient work graph contains invalid final survivors; "
                "no transient or native group was committed");
        }

        for (auto const& group : pending_side_effects.groups) {
            if (RreaSecondaryGroupRemovesNativeParent(group)) {
                if (group.parent_key == 0) {
                    amrex::Abort("RREA secondary transaction removes a parent without a key");
                }
                auto const index = species_index(group.parent_species);
                auto& keys = removed_parent_keys[index];
                if (std::find(keys.begin(), keys.end(), group.parent_key) != keys.end()) {
                    amrex::Abort("RREA secondary transaction removes one parent more than once");
                }
                keys.push_back(group.parent_key);
                if (group.parent_still_valid_at_preflight) {
                    ++local_removals[index];
                }
            }
        }
        for (auto const& survivor : final_survivors) {
            append_surviving_particle(survivor);
        }
        RreaPlaneFluxAccumulator::PreparedUpdate prepared_plane_crossings;
        bool const has_plane_crossings =
            !pending_side_effects.cd_electron_plane_crossings.empty();
        int plane_crossing_preview_error =
            has_plane_crossings
                && !coupling.PrepareCdElectronPlaneCrossings(
                    pending_side_effects.cd_electron_plane_crossings,
                    prepared_plane_crossings)
            ? 1
            : 0;
        amrex::ParallelDescriptor::ReduceIntMax(plane_crossing_preview_error);
        if (plane_crossing_preview_error != 0) {
            amrex::Abort(
                "RREA C&D plane crossing batch is invalid or would overflow; "
                "the complete interaction transaction is rejected before commit");
        }
        coupling.PreflightSecondaryBatch(
            warpx,
            static_cast<amrex::Long>(spawn_x.size()),
            static_cast<amrex::Long>(photon_x.size()),
            static_cast<amrex::Long>(positron_x.size()),
            local_removals[0],
            local_removals[1],
            local_removals[2],
            "RreaParticleInteraction::Apply",
            step);
        trace_transport_phase(
            "preflight.done", step, time_s, pending_side_effects.groups.size());
        // Parent IDs were only marked invalid while the transaction was being
        // assembled.  Physically remove/redistribute them only after the
        // collective overflow decision, before committing any correlated
        // secondary payloads or material/ledger sources.
        // Whether anything moved is a rank-local fact, but Redistribute is
        // collective: a rank that skips it never meets the ranks that entered it.
        // Reduce all three species in one call, before any of them branches, so a
        // species can never be reduced from inside another species' branch.
        auto& electron_container = warpx.GetPartContainer()
            .GetParticleContainerFromName(coupling.ElectronSpeciesName());
        auto& photon_container = warpx.GetPartContainer()
            .GetParticleContainerFromName(coupling.PhotonSpeciesName());
        auto& positron_container = warpx.GetPartContainer()
            .GetParticleContainerFromName(coupling.PositronSpeciesName());
        int repositioned_any[3] = {
            repositioned_electrons ? 1 : 0,
            repositioned_photons ? 1 : 0,
            repositioned_positrons ? 1 : 0};
        amrex::ParallelDescriptor::ReduceIntMax(repositioned_any, 3);
        // Redistribute also drops invalid particles.
        if (repositioned_any[0] != 0) {
            electron_container.Redistribute();
        } else if (invalidated_particles) {
            electron_container.deleteInvalidParticles();
        }
        if (repositioned_any[1] != 0) {
            photon_container.Redistribute();
        } else if (invalidated_photons) {
            photon_container.deleteInvalidParticles();
        }
        if (repositioned_any[2] != 0) {
            positron_container.Redistribute();
        } else if (invalidated_positrons) {
            positron_container.deleteInvalidParticles();
        }
        coupling.CreateLocalKineticElectrons(
            warpx,
            spawn_x,
            spawn_y,
            spawn_z,
            spawn_ux,
            spawn_uy,
            spawn_uz,
            spawn_weight,
            spawn_energy,
            step,
            /*population_ceiling_preflighted=*/true);
        coupling.CreateLocalPhotons(
            warpx,
            photon_x,
            photon_y,
            photon_z,
            photon_ux,
            photon_uy,
            photon_uz,
            photon_weight,
            photon_energy,
            step,
            /*population_ceiling_preflighted=*/true);
        coupling.CreateLocalKineticPositrons(
            warpx,
            positron_x,
            positron_y,
            positron_z,
            positron_ux,
            positron_uy,
            positron_uz,
            positron_weight,
            positron_energy,
            step,
            /*population_ceiling_preflighted=*/true);
        pending_side_effects.ReplayInto(coupling);
        trace_transport_phase(
            "replay.done", step, time_s, pending_side_effects.groups.size());
        if (has_plane_crossings) {
            coupling.CommitPreparedCdElectronPlaneCrossings(
                std::move(prepared_plane_crossings));
        }
        // collective_batching_2026_07: RefreshNativeParticleCounts was called
        // here every step; the native seed count is diagnostic-only and the
        // coupling now refreshes it on diag/checkpoint writes instead
        // (TotalNumberOfParticles is a collective + full tile traversal).
        return;
    }

}

}  // namespace rrea::warpx
