#include "RreaParticleInteraction.H"

#include "RreaRng.H"
#include "RreaWarpXCoupling.H"

#include "rrea/RreaDebugOptions.H"
#include "rrea/RreaInteractionTables.H"

#include "Particles/MultiParticleContainer.H"
#include "Particles/WarpXParticleContainer.H"
#include "WarpX.H"

#include <AMReX.H>
#include <AMReX_MFIter.H>
#include <AMReX_ParallelDescriptor.H>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace rrea::warpx {

namespace {

static constexpr amrex::Real kElectronRestEnergyEv = 510998.95000;

std::string lower_copy(std::string value)
{
    std::transform(
        value.begin(),
        value.end(),
        value.begin(),
        [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return value;
}

bool is_mode(std::string const& mode, char const* lhs, char const* rhs = nullptr)
{
    return mode == lhs || (rhs != nullptr && mode == rhs);
}

amrex::Real positive_or(amrex::Real value, amrex::Real fallback)
{
    return value > amrex::Real(0.0) ? value : fallback;
}

amrex::Real nonnegative_finite_scale(amrex::Real scale)
{
    if (!std::isfinite(static_cast<double>(scale)) || scale < amrex::Real(0.0)) {
        amrex::Abort("RREA debug photon/channel scales must be finite and nonnegative");
    }
    return scale;
}

amrex::Real bounded_probability_scaled(
    amrex::Real length_m,
    amrex::Real mean_free_path_m,
    amrex::Real rate_scale)
{
    rate_scale = nonnegative_finite_scale(rate_scale);
    if (length_m <= amrex::Real(0.0)
        || mean_free_path_m <= amrex::Real(0.0)
        || rate_scale <= amrex::Real(0.0)) {
        return amrex::Real(0.0);
    }
    amrex::Real const tau = rate_scale * length_m / mean_free_path_m;
    return amrex::min(amrex::Real(1.0), amrex::Real(1.0) - std::exp(-tau));
}

amrex::Real bounded_probability(amrex::Real length_m, amrex::Real mean_free_path_m)
{
    return bounded_probability_scaled(length_m, mean_free_path_m, amrex::Real(1.0));
}

amrex::Real optical_depth_scaled(
    amrex::Real length_m,
    amrex::Real mean_free_path_m,
    amrex::Real rate_scale)
{
    rate_scale = nonnegative_finite_scale(rate_scale);
    if (length_m <= amrex::Real(0.0)
        || mean_free_path_m <= amrex::Real(0.0)
        || rate_scale <= amrex::Real(0.0)) {
        return amrex::Real(0.0);
    }
    return rate_scale * length_m / mean_free_path_m;
}

amrex::Real optical_depth(amrex::Real length_m, amrex::Real mean_free_path_m)
{
    return optical_depth_scaled(length_m, mean_free_path_m, amrex::Real(1.0));
}

amrex::Real photon_channel_debug_scale(
    RreaParticleInteractionConfig const& config,
    RreaPhotonChannel channel)
{
    switch (channel) {
    case RreaPhotonChannel::Compton:
        return config.debug_compton_channel_scale;
    case RreaPhotonChannel::Photoelectric:
        return config.debug_photoelectric_channel_scale;
    case RreaPhotonChannel::PairProduction:
    case RreaPhotonChannel::PairNuclear:
    case RreaPhotonChannel::PairTriplet:
        return config.debug_pair_channel_scale;
    }
    return amrex::Real(1.0);
}

std::uint64_t selected_subcycles(
    amrex::Real max_tau,
    RreaParticleInteractionConfig const& config,
    bool& cap_violation)
{
    amrex::Real const target =
        amrex::max(config.max_optical_depth_per_substep, amrex::Real(1.0e-12));
    std::uint64_t const requested = static_cast<std::uint64_t>(
        std::max(amrex::Real(1.0), std::ceil(max_tau / target)));
    std::uint64_t const cap = std::max<std::uint64_t>(config.max_subcycles, 1);
    cap_violation = requested > cap;
    return std::min(requested, cap);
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
    if (table_guard_fraction >= config.table_energy_guard_fraction) {
        amrex::Abort("RREA strict transport guard: particle energy reached table guard band");
    }
}

struct KineticElectronSpawn {
    amrex::Real x_m = 0.0;
    amrex::Real y_m = 0.0;
    amrex::Real z_m = 0.0;
    amrex::Real dir_x = 0.0;
    amrex::Real dir_y = 0.0;
    amrex::Real dir_z = 1.0;
    amrex::Real weight = 0.0;
    amrex::Real kinetic_energy_eV = 0.0;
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
};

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
    static constexpr amrex::Real electron_rest_energy_eV = 510998.95000;
    static constexpr amrex::Real c_m_per_s = 299792458.0;
    amrex::Real const u2 = ux * ux + uy * uy + uz * uz;
    amrex::Real const gamma = std::sqrt(amrex::Real(1.0) + u2 / (c_m_per_s * c_m_per_s));
    // Use the algebraically equivalent form u^2 / (c^2 * (gamma + 1)) * m_e*c^2
    // to avoid catastrophic cancellation in (gamma - 1) for small velocities.
    return u2 * electron_rest_energy_eV
        / ((c_m_per_s * c_m_per_s) * (gamma + amrex::Real(1.0)));
}

amrex::Real proper_velocity_from_kinetic_energy_ev(amrex::Real kinetic_energy_eV)
{
    static constexpr amrex::Real electron_rest_energy_eV = 510998.95000;
    static constexpr amrex::Real c_m_per_s = 299792458.0;
    amrex::Real const gamma = amrex::Real(1.0)
        + amrex::max(kinetic_energy_eV, amrex::Real(0.0)) / electron_rest_energy_eV;
    return c_m_per_s * std::sqrt(amrex::max(gamma * gamma - amrex::Real(1.0), amrex::Real(0.0)));
}

void normalize_direction(amrex::Real& ux, amrex::Real& uy, amrex::Real& uz)
{
    amrex::Real const norm = std::sqrt(ux * ux + uy * uy + uz * uz);
    if (norm <= amrex::Real(0.0)) {
        ux = amrex::Real(0.0);
        uy = amrex::Real(0.0);
        uz = amrex::Real(1.0);
        return;
    }
    ux /= norm;
    uy /= norm;
    uz /= norm;
}

void transverse_basis(
    amrex::Real dir_x,
    amrex::Real dir_y,
    amrex::Real dir_z,
    amrex::Real& basis1_x,
    amrex::Real& basis1_y,
    amrex::Real& basis1_z,
    amrex::Real& basis2_x,
    amrex::Real& basis2_y,
    amrex::Real& basis2_z)
{
    normalize_direction(dir_x, dir_y, dir_z);
    amrex::Real ref_x = amrex::Real(0.0);
    amrex::Real ref_y = amrex::Real(0.0);
    amrex::Real ref_z = amrex::Real(1.0);
    if (std::abs(dir_z) > amrex::Real(0.9)) {
        ref_x = amrex::Real(1.0);
        ref_z = amrex::Real(0.0);
    }

    basis1_x = ref_y * dir_z - ref_z * dir_y;
    basis1_y = ref_z * dir_x - ref_x * dir_z;
    basis1_z = ref_x * dir_y - ref_y * dir_x;
    normalize_direction(basis1_x, basis1_y, basis1_z);

    basis2_x = dir_y * basis1_z - dir_z * basis1_y;
    basis2_y = dir_z * basis1_x - dir_x * basis1_z;
    basis2_z = dir_x * basis1_y - dir_y * basis1_x;
    normalize_direction(basis2_x, basis2_y, basis2_z);
}

void sample_cone_direction(
    amrex::Real axis_x,
    amrex::Real axis_y,
    amrex::Real axis_z,
    amrex::Real cos_theta,
    amrex::Real azimuth_u,
    amrex::Real& out_x,
    amrex::Real& out_y,
    amrex::Real& out_z)
{
    static constexpr amrex::Real two_pi = 6.283185307179586476925286766559;
    normalize_direction(axis_x, axis_y, axis_z);
    amrex::Real b1x, b1y, b1z, b2x, b2y, b2z;
    transverse_basis(axis_x, axis_y, axis_z, b1x, b1y, b1z, b2x, b2y, b2z);
    cos_theta = amrex::min(amrex::Real(1.0), amrex::max(amrex::Real(-1.0), cos_theta));
    amrex::Real const sin_theta =
        std::sqrt(amrex::max(amrex::Real(0.0), amrex::Real(1.0) - cos_theta * cos_theta));
    amrex::Real const phi = two_pi * azimuth_u;
    amrex::Real const cphi = std::cos(phi);
    amrex::Real const sphi = std::sin(phi);
    out_x = axis_x * cos_theta + sin_theta * (cphi * b1x + sphi * b2x);
    out_y = axis_y * cos_theta + sin_theta * (cphi * b1y + sphi * b2y);
    out_z = axis_z * cos_theta + sin_theta * (cphi * b1z + sphi * b2z);
    normalize_direction(out_x, out_y, out_z);
}

// Inverse-transform Poisson sample from a single uniform, capped at k_max
// (gs_elastic_upgrade_fix few-collision branch; mean < GsFewCollisionThreshold so
// exp(-mean) is safe).  Callers set k_max = ceil(3*threshold) so P(K > k_max) ~
// 1e-6 no matter how the manifest configures the threshold -- no silent
// truncation.  Consumes exactly one uniform regardless of k_max.
int poisson_sample_capped(amrex::Real mean, amrex::Real u, int k_max)
{
    if (mean <= amrex::Real(0.0)) return 0;
    amrex::Real p = std::exp(-mean);
    amrex::Real cum = p;
    int k = 0;
    while (u > cum && k < k_max) {
        ++k;
        p *= mean / static_cast<amrex::Real>(k);
        cum += p;
    }
    return k;
}

amrex::Real unit_cycle(amrex::Real u)
{
    u -= std::floor(u);
    return u < amrex::Real(0.0) ? u + amrex::Real(1.0) : u;
}

struct RreaTransportDebugOptions {
    bool disable_hard_moller_secondaries = false;
    bool energy_ledger = false;
    int energy_ledger_step_interval = 1;
    int energy_ledger_particle_mod = 1000;
};

RreaTransportDebugOptions const& transport_debug_options()
{
    static RreaTransportDebugOptions const options = []() {
        RreaTransportDebugOptions value;
        amrex::ParmParse pp("rrea");
        pp.query("debug_disable_hard_moller_secondaries", value.disable_hard_moller_secondaries);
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
    amrex::Real e_parallel_initial_v_per_m,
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

    amrex::Print()
        << "RREA_TRANSPORT_ENERGY_LEDGER,"
        << step << ',' << rng_particle_id << ',' << particle_weight << ','
        << r_particle_m << ',' << z_particle_m << ',' << density_ratio << ','
        << kinetic_before_continuous_eV << ',' << kinetic_after_continuous_eV << ','
        << kinetic_final_eV << ',' << field_work_eV << ',' << drag_loss_eV << ','
        << restricted_collision_loss_eV << ',' << hard_moller_table_loss_eV << ','
        << hard_moller_expected_weight << ',' << hard_moller_event_count << ','
        << hard_moller_secondary_energy_eV << ',' << e_parallel_initial_v_per_m << ','
        << e_parallel_final_v_per_m << ',' << threshold_final_v_per_m << '\n';
}

amrex::Real moller_secondary_cos_theta_lab(
    amrex::Real primary_kinetic_eV,
    amrex::Real secondary_kinetic_eV)
{
    static constexpr amrex::Real me_c2_eV = 510998.95000;
    primary_kinetic_eV = amrex::max(primary_kinetic_eV, amrex::Real(0.0));
    secondary_kinetic_eV = amrex::max(secondary_kinetic_eV, amrex::Real(0.0));
    if (primary_kinetic_eV <= amrex::Real(0.0) || secondary_kinetic_eV <= amrex::Real(0.0)) {
        return amrex::Real(1.0);
    }
    // Free-electron Moller two-body lab kinematics for an initially resting
    // target electron.  This replaces the former collinear-secondary shortcut,
    // which made every hard secondary immediately field-aligned and strongly
    // over-multiplied near threshold.
    amrex::Real const value = secondary_kinetic_eV
        * (primary_kinetic_eV + amrex::Real(2.0) * me_c2_eV)
        / (primary_kinetic_eV * (secondary_kinetic_eV + amrex::Real(2.0) * me_c2_eV));
    return std::sqrt(amrex::min(amrex::Real(1.0), amrex::max(amrex::Real(0.0), value)));
}

amrex::Real moller_primary_cos_theta_lab(
    amrex::Real primary_kinetic_eV,
    amrex::Real secondary_kinetic_eV)
{
    static constexpr amrex::Real me_c2_eV = 510998.95000;
    amrex::Real const scattered_kinetic_eV =
        amrex::max(amrex::Real(0.0), primary_kinetic_eV - secondary_kinetic_eV);
    if (primary_kinetic_eV <= amrex::Real(0.0) || scattered_kinetic_eV <= amrex::Real(0.0)) {
        return amrex::Real(1.0);
    }
    amrex::Real const value = scattered_kinetic_eV
        * (primary_kinetic_eV + amrex::Real(2.0) * me_c2_eV)
        / (primary_kinetic_eV * (scattered_kinetic_eV + amrex::Real(2.0) * me_c2_eV));
    return std::sqrt(amrex::min(amrex::Real(1.0), amrex::max(amrex::Real(0.0), value)));
}

void sample_moller_lab_directions(
    amrex::Real parent_dir_x,
    amrex::Real parent_dir_y,
    amrex::Real parent_dir_z,
    amrex::Real primary_kinetic_eV,
    amrex::Real secondary_kinetic_eV,
    amrex::Real azimuth_u,
    amrex::Real& scattered_parent_dir_x,
    amrex::Real& scattered_parent_dir_y,
    amrex::Real& scattered_parent_dir_z,
    amrex::Real& secondary_dir_x,
    amrex::Real& secondary_dir_y,
    amrex::Real& secondary_dir_z)
{
    normalize_direction(parent_dir_x, parent_dir_y, parent_dir_z);
    azimuth_u = unit_cycle(azimuth_u);
    sample_cone_direction(
        parent_dir_x,
        parent_dir_y,
        parent_dir_z,
        moller_secondary_cos_theta_lab(primary_kinetic_eV, secondary_kinetic_eV),
        azimuth_u,
        secondary_dir_x,
        secondary_dir_y,
        secondary_dir_z);
    sample_cone_direction(
        parent_dir_x,
        parent_dir_y,
        parent_dir_z,
        moller_primary_cos_theta_lab(primary_kinetic_eV, secondary_kinetic_eV),
        unit_cycle(azimuth_u + amrex::Real(0.5)),
        scattered_parent_dir_x,
        scattered_parent_dir_y,
        scattered_parent_dir_z);
}

void apply_photon_recoil_to_charged_direction(
    amrex::Real initial_kinetic_eV,
    amrex::Real photon_energy_eV,
    amrex::Real photon_dir_x,
    amrex::Real photon_dir_y,
    amrex::Real photon_dir_z,
    amrex::Real& charged_dir_x,
    amrex::Real& charged_dir_y,
    amrex::Real& charged_dir_z)
{
    static constexpr amrex::Real me_c2_eV = 510998.95000;
    photon_energy_eV = amrex::max(photon_energy_eV, amrex::Real(0.0));
    if (initial_kinetic_eV <= amrex::Real(0.0) || photon_energy_eV <= amrex::Real(0.0)) {
        return;
    }
    normalize_direction(charged_dir_x, charged_dir_y, charged_dir_z);
    normalize_direction(photon_dir_x, photon_dir_y, photon_dir_z);
    amrex::Real const p_initial =
        std::sqrt(amrex::max(
            amrex::Real(0.0),
            initial_kinetic_eV * (initial_kinetic_eV + amrex::Real(2.0) * me_c2_eV)));
    amrex::Real const px = p_initial * charged_dir_x - photon_energy_eV * photon_dir_x;
    amrex::Real const py = p_initial * charged_dir_y - photon_energy_eV * photon_dir_y;
    amrex::Real const pz = p_initial * charged_dir_z - photon_energy_eV * photon_dir_z;
    amrex::Real const norm = std::sqrt(px * px + py * py + pz * pz);
    if (norm > amrex::Real(0.0)) {
        charged_dir_x = px / norm;
        charged_dir_y = py / norm;
        charged_dir_z = pz / norm;
        normalize_direction(charged_dir_x, charged_dir_y, charged_dir_z);
    }
}


void rotate_local_direction_to_axis(
    amrex::Real axis_x,
    amrex::Real axis_y,
    amrex::Real axis_z,
    amrex::Real local_x,
    amrex::Real local_y,
    amrex::Real local_z,
    amrex::Real& out_x,
    amrex::Real& out_y,
    amrex::Real& out_z)
{
    normalize_direction(axis_x, axis_y, axis_z);
    normalize_direction(local_x, local_y, local_z);
    amrex::Real b1x, b1y, b1z, b2x, b2y, b2z;
    transverse_basis(axis_x, axis_y, axis_z, b1x, b1y, b1z, b2x, b2y, b2z);
    out_x = local_x * b1x + local_y * b2x + local_z * axis_x;
    out_y = local_x * b1y + local_y * b2y + local_z * axis_y;
    out_z = local_x * b1z + local_y * b2z + local_z * axis_z;
    normalize_direction(out_x, out_y, out_z);
}

// photon_transport_fix_2026_07/cleanup: TwoGammaAnnihilationFinalState and
// sample_two_gamma_annihilation were dead code (superseded by
// SamplePositronAnnihilationFinalState plus the inline two-gamma fallback in the
// positron loop) and have been removed.  See docs/PHOTON_TRANSPORT_FIX_2026_07.md.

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

    std::string const mode = lower_copy(m_config.test_mode);
    if (!tables.Loaded()) {
        amrex::Abort("RREA Milestone C transport requires loaded interaction tables");
    }

    auto const& geom = warpx.Geom(0);
    amrex::Real const r = amrex::Real(0.5) * (geom.ProbLo(0) + geom.ProbHi(0));
#if (AMREX_SPACEDIM >= 2)
    amrex::Real const z = amrex::Real(0.5) * (geom.ProbLo(1) + geom.ProbHi(1));
#else
    amrex::Real const z = amrex::Real(0.0);
#endif
    amrex::Real const x = r;
    amrex::Real const y = amrex::Real(0.0);
    amrex::Real const weight = positive_or(m_config.event_weight, amrex::Real(1.0));
    amrex::Real const primary_energy =
        positive_or(m_config.primary_energy_eV, amrex::Real(1.0e6));
    amrex::Real const density_ratio =
        positive_or(coupling.TransportDensityRatioAtZ(z),
            positive_or(m_config.density_ratio, amrex::Real(1.0)));
    auto const rng_draw = RreaRng::Uniform01(RreaRngKey{
        m_config.rng_seed,
        0,
        static_cast<std::uint64_t>(std::max(step, 0)),
        0,
        11});
    amrex::ignore_unused(rng_draw);

    amrex::Real const stopping_power =
        tables.ElectronStoppingPower(primary_energy, density_ratio);
    amrex::Real const ionization_mfp =
        tables.ElectronIonizationMeanFreePath(primary_energy, density_ratio);
    amrex::Real const energy_loss =
        std::max(amrex::Real(34.0), stopping_power / std::max(ionization_mfp, amrex::Real(1.0)));

    if (mode.empty() || mode == "none" || mode == "production") {
        bool const photon_feedback =
            !m_config.debug_disable_photon_feedback
            && m_config.debug_photon_feedback_rate_scale > amrex::Real(0.0);
        static constexpr amrex::Real c_light_m_s =
            amrex::Real(299792458.0);
        if (dt_s <= amrex::Real(0.0)) {
            return;
        }

        // photon_transport_fix_2026_07/photon_beam_validator: inject a test-only
        // monoenergetic +z photon pencil beam at the configured step, then let the
        // normal photon-transport loop below absorb it and deposit at the FIX-4A
        // interaction points.  Gated on macro count > 0 (default 0 => never runs),
        // so production decks are byte-identical.  max_photon_macros=0 in the
        // validator deck keeps CreateLocalPhotons from thinning the known beam.
        if (photon_feedback
            && m_config.photon_beam_macros > 0
            && step == m_config.photon_beam_inject_step
            && m_config.photon_beam_energy_eV > amrex::Real(0.0)
            && m_config.photon_beam_weight > amrex::Real(0.0)) {
            std::size_t const n_beam =
                static_cast<std::size_t>(m_config.photon_beam_macros);
            std::vector<amrex::Real> beam_x(n_beam, m_config.photon_beam_radius_m);
            std::vector<amrex::Real> beam_y(n_beam, amrex::Real(0.0));
            std::vector<amrex::Real> beam_z(n_beam, m_config.photon_beam_z0_m);
            std::vector<amrex::Real> beam_ux(n_beam, amrex::Real(0.0));
            std::vector<amrex::Real> beam_uy(n_beam, amrex::Real(0.0));
            std::vector<amrex::Real> beam_uz(n_beam, amrex::Real(1.0));
            std::vector<amrex::Real> beam_w(n_beam, m_config.photon_beam_weight);
            std::vector<amrex::Real> beam_e(n_beam, m_config.photon_beam_energy_eV);
            coupling.CreateLocalPhotons(
                warpx,
                beam_x,
                beam_y,
                beam_z,
                beam_ux,
                beam_uy,
                beam_uz,
                beam_w,
                beam_e,
                step);
            coupling.RefreshNativeParticleCounts(warpx);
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
            amrex::Real guard_lo = amrex::Real(0.0);
            amrex::Real guard_hi = amrex::Real(0.0);
            if (tables.TableEnergyRangeEv("electron_hard_moller_mfp_air", guard_lo, guard_hi)) {
                electron_guard_max_eV = guard_hi;
            }
            if (tables.TableEnergyRangeEv("photon_interaction_mfp_air", guard_lo, guard_hi)) {
                photon_guard_max_eV = guard_hi;
            }
            if (tables.TableEnergyRangeEv("positron_bremsstrahlung_mfp_air", guard_lo, guard_hi)) {
                positron_guard_max_eV = guard_hi;
            }
        }

        // startup_worst_case_tau_guard (photon review 2026-07): a photon at the
        // transport cutoff in the densest air of the domain must still fit under
        // the subcycle cap (max_subcycles * max_optical_depth_per_substep), or a
        // strict-guard run dies MID-RUN at the first cold photon (the current
        // production point sits at tau ~ 326 vs a cap of 410 -- thin margin, and
        // lowering photon_cutoff_eV, raising dt, or a denser profile breaks it).
        // Check the worst case once at the first production Apply, where dt and
        // the density profile are first known; no RNG is consumed, so particle
        // streams are unchanged.  Photon channel only: the lepton channels sit
        // far below the cap and are gated by production thresholds that a naive
        // full-range scan would misjudge.
        if (!m_startup_tau_check_done) {
            m_startup_tau_check_done = true;
            if (photon_feedback) {
                amrex::Real ratio_max = positive_or(m_config.density_ratio, amrex::Real(1.0));
#if (AMREX_SPACEDIM >= 2)
                {
                    // Coarse scan; do not assume the profile is monotone in z.
                    amrex::Real const z_scan_lo = geom.ProbLo(1);
                    amrex::Real const z_scan_hi = geom.ProbHi(1);
                    constexpr int n_scan = 64;
                    for (int i = 0; i <= n_scan; ++i) {
                        amrex::Real const z_i = z_scan_lo
                            + (z_scan_hi - z_scan_lo) * static_cast<amrex::Real>(i)
                                / static_cast<amrex::Real>(n_scan);
                        ratio_max = amrex::max(
                            ratio_max,
                            positive_or(
                                coupling.TransportDensityRatioAtZ(z_i), amrex::Real(0.0)));
                    }
                }
#endif
                amrex::Real min_mfp_m_stp = amrex::Real(0.0);
                if (ratio_max > amrex::Real(0.0)
                    && tables.MinTableValueInRange(
                        "photon_interaction_mfp_air",
                        coupling.PhotonCutoffEv(),
                        photon_guard_max_eV,
                        min_mfp_m_stp)
                    && min_mfp_m_stp > amrex::Real(0.0)) {
                    amrex::Real const worst_tau = optical_depth_scaled(
                        c_light_m_s * dt_s,
                        min_mfp_m_stp / ratio_max,
                        m_config.debug_photon_feedback_rate_scale);
                    bool worst_cap_violation = false;
                    (void)selected_subcycles(worst_tau, m_config, worst_cap_violation);
                    if (worst_cap_violation) {
                        std::ostringstream msg;
                        msg << "RREA startup guard: worst-case photon optical depth per step "
                            << worst_tau
                            << " exceeds the subcycle cap "
                            << (static_cast<amrex::Real>(std::max<std::uint64_t>(
                                    m_config.max_subcycles, 1))
                                * amrex::max(
                                    m_config.max_optical_depth_per_substep,
                                    amrex::Real(1.0e-12)))
                            << " (min photon MFP "
                            << min_mfp_m_stp << " m STP at/above rrea.photon_cutoff_eV="
                            << coupling.PhotonCutoffEv()
                            << ", max density ratio " << ratio_max
                            << ", c*dt " << c_light_m_s * dt_s
                            << " m).  Raise rrea.photon_cutoff_eV or "
                               "rrea.transport_max_subcycles, or reduce dt.";
                        if (m_config.strict_transport_guards) {
                            amrex::Abort(msg.str());
                        } else {
                            amrex::Warning(msg.str());
                        }
                    }
                }
            }
        }

        auto& electrons =
            warpx.GetPartContainer().GetParticleContainerFromName(coupling.ElectronSpeciesName());
        std::vector<KineticElectronSpawn> secondary_spawns;
        std::vector<PhotonSpawn> photon_spawns;
        std::vector<KineticPositronSpawn> positron_spawns;

        auto deposit_local_energy_as_ion_pairs = [
            &coupling,
            &tables](
                amrex::Real r_m,
                amrex::Real z_m,
                amrex::Real macro_weight,
                amrex::Real local_energy_eV) {
            if (macro_weight <= amrex::Real(0.0) || local_energy_eV <= amrex::Real(0.0)) {
                return;
            }
            amrex::Real const pair_weight = macro_weight * local_energy_eV
                / amrex::max(tables.WAirEvPerIonPair(), amrex::Real(1.0));
            if (pair_weight <= amrex::Real(0.0)) {
                return;
            }
            // schema4_local_energy_deposit_uses_w_air: pure local photon/recoil/
            // relaxation energy creates ion-pair weight proportional to deposited
            // energy.  The per-event diagnostic loss is W_air so the mesh energy
            // ledger records macro_weight*local_energy rather than pair_weight*E.
            amrex::Real const diagnostic_loss_eV = tables.WAirEvPerIonPair();
            coupling.AccumulateIonizationEvent(
                0,
                r_m,
                z_m,
                pair_weight,
                amrex::Real(0.0),
                diagnostic_loss_eV);
            coupling.RecordTransportIonization(
                pair_weight,
                diagnostic_loss_eV,
                true,
                false);
        };

        auto spawn_positron_annihilation = [&](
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
            std::uint64_t interaction_index) {
            if (event_weight <= amrex::Real(0.0)) {
                return;
            }
            static constexpr amrex::Real electron_rest_energy_eV = 510998.95000;
            normalize_direction(axis_x, axis_y, axis_z);

            // schema4_positron_annihilation_uses_table_sampler: below-cutoff
            // positrons first thermalize residual kinetic energy locally, then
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
            sample_cone_direction(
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
                normalize_direction(photon2_dir_x, photon2_dir_y, photon2_dir_z);
            }

            // Keep annihilation photon local deposition separate from prior
            // sub-cutoff thermalization.  The residual positron kinetic energy is
            // deposited once by the thermalization block below; this accumulator
            // is only for annihilation photon energy that falls below the photon cutoff.
            amrex::Real local_deposit_energy_eV = amrex::Real(0.0);
            if (photon1_energy_eV >= coupling.PhotonCutoffEv()) {
                photon_spawns.push_back(PhotonSpawn{
                    x_m, y_m, z_m, photon1_dir_x, photon1_dir_y, photon1_dir_z,
                    event_weight, photon1_energy_eV});
            } else {
                local_deposit_energy_eV += photon1_energy_eV;
            }
            if (photon2_energy_eV >= coupling.PhotonCutoffEv()) {
                photon_spawns.push_back(PhotonSpawn{
                    x_m, y_m, z_m, photon2_dir_x, photon2_dir_y, photon2_dir_z,
                    event_weight, photon2_energy_eV});
            } else {
                local_deposit_energy_eV += photon2_energy_eV;
            }

            // If a positron has already fallen below the kinetic cutoff, thermalize
            // its residual kinetic energy locally before annihilating at rest.  This
            // creates ordinary ion pairs and is recorded separately from the
            // annihilation-photon budget.
            if (at_rest_or_below_cutoff && positron_kinetic_energy_eV > amrex::Real(0.0)) {
                deposit_local_energy_as_ion_pairs(
                    r_m,
                    z_source_m,
                    event_weight,
                    positron_kinetic_energy_eV);
            }
            if (local_deposit_energy_eV > amrex::Real(0.0)) {
                deposit_local_energy_as_ion_pairs(
                    r_m,
                    z_source_m,
                    event_weight,
                    local_deposit_energy_eV);
            }

            // The target electron annihilated by the positron is removed from a
            // neutral air molecule/atom, leaving one local positive ion.  Do
            // not create a low-energy electron source for that annihilated target electron.
            coupling.AccumulatePositiveIonSourceOnly(
                0,
                r_m,
                z_source_m,
                event_weight,
                amrex::Real(0.0));
            coupling.RecordPositronAnnihilation(
                event_weight,
                local_deposit_energy_eV,
                photon1_energy_eV,
                photon2_energy_eV,
                at_rest_or_below_cutoff);
        };

        bool invalidated_particles = false;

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
            long const np = pti.numParticles();
            for (long ip = 0; ip < np; ++ip) {
                auto particle_id = tile.id(static_cast<int>(ip));
                if (!particle_id.is_valid()) {
                    continue;
                }
                amrex::Real const particle_weight = w_data[ip];
                if (particle_weight <= amrex::Real(0.0)) {
                    particle_id.make_invalid();
                    invalidated_particles = true;
                    continue;
                }

                amrex::Real const r_particle = r_data[ip];
                amrex::Real const z_particle = z_data[ip];
                amrex::Real const particle_density_ratio =
                    positive_or(coupling.TransportDensityRatioAtZ(z_particle), density_ratio);
                amrex::Real const theta_particle = theta_data[ip];
                amrex::Real const x_particle = r_particle * std::cos(theta_particle);
                amrex::Real const y_particle = r_particle * std::sin(theta_particle);

                amrex::Real dir_x = ux_data[ip];
                amrex::Real dir_y = uy_data[ip];
                amrex::Real dir_z = uz_data[ip];
                amrex::Real kinetic_energy_eV =
                    kinetic_energy_ev_from_proper_velocity(dir_x, dir_y, dir_z);
                normalize_direction(dir_x, dir_y, dir_z);

                if (kinetic_energy_eV < coupling.LowEnergyCutoffEv()) {
                    // demoted_energy_deposit_fix: the demoted electron itself
                    // joins the low-energy mesh (energy 0 here so the mesh
                    // energy diagnostic is not double-counted), and its
                    // residual kinetic energy thermalizes into W_air ion
                    // pairs like every other local deposit.
                    coupling.AccumulateLowEnergyElectron(
                        0,
                        r_particle,
                        z_particle,
                        particle_weight,
                        amrex::Real(0.0));
                    deposit_local_energy_as_ion_pairs(
                        r_particle,
                        z_particle,
                        particle_weight,
                        kinetic_energy_eV);
                    particle_id.make_invalid();
                    invalidated_particles = true;
                    continue;
                }

                RreaFieldSample const field =
                    coupling.GatherFieldRZ(0, r_particle, z_particle);
                amrex::Real const radial_dir = dir_x * std::cos(theta_particle)
                    + dir_y * std::sin(theta_particle);
                amrex::Real const e_parallel_v_per_m =
                    -(field.er_v_per_m * radial_dir + field.ez_v_per_m * dir_z);
                amrex::Real const gamma = amrex::Real(1.0)
                    + kinetic_energy_eV / amrex::Real(510998.95000);
                amrex::Real const beta =
                    std::sqrt(amrex::max(
                        amrex::Real(0.0),
                        amrex::Real(1.0) - amrex::Real(1.0) / (gamma * gamma)));
                amrex::Real const ds_m = c_light_m_s * beta * dt_s;
                if (ds_m <= amrex::Real(0.0)) {
                    continue;
                }
                amrex::Real const hard_moller_threshold_eV =
                    coupling.HardMollerSecondaryThresholdEv();
                auto const& transport_debug = transport_debug_options();
                bool const hard_moller_discrete_enabled =
                    !transport_debug.disable_hard_moller_secondaries;
                // Require slightly more than 2*Tcut so sampled hard-Moller
                // events have nonzero phase space above the production cut.
                amrex::Real const initial_hard_tau =
                    hard_moller_discrete_enabled
                    && hard_moller_threshold_eV > amrex::Real(0.0)
                    && kinetic_energy_eV > amrex::Real(2.000001) * hard_moller_threshold_eV
                    ? optical_depth(
                        ds_m,
                        tables.ElectronHardMollerMeanFreePath(
                            kinetic_energy_eV,
                            particle_density_ratio))
                    : amrex::Real(0.0);
                amrex::Real const electron_brems_rate_scale =
                    m_config.debug_photon_feedback_rate_scale
                    * m_config.debug_bremsstrahlung_rate_scale;
                amrex::Real const initial_brems_tau =
                    photon_feedback && kinetic_energy_eV > coupling.PhotonCutoffEv()
                    ? optical_depth_scaled(
                        ds_m,
                        tables.ElectronBremsstrahlungMeanFreePath(
                            kinetic_energy_eV,
                            particle_density_ratio),
                        electron_brems_rate_scale)
                    : amrex::Real(0.0);
                bool optical_depth_cap_violation = false;
                std::uint64_t const subcycles = selected_subcycles(
                    amrex::max(initial_hard_tau, initial_brems_tau),
                    m_config,
                    optical_depth_cap_violation);
                amrex::Real const ds_sub_m =
                    ds_m / static_cast<amrex::Real>(std::max<std::uint64_t>(subcycles, 1));
                amrex::Real const table_guard_fraction =
                    v3_table_guard_fraction(
                        kinetic_energy_eV, amrex::Real(0.0), amrex::Real(0.0),
                        electron_guard_max_eV, photon_guard_max_eV, positron_guard_max_eV);
                bool const strict_abort =
                    m_config.strict_transport_guards
                    && (optical_depth_cap_violation
                        || table_guard_fraction >= m_config.table_energy_guard_fraction);
                coupling.RecordTransportGuardMetrics(
                    initial_hard_tau / static_cast<amrex::Real>(std::max<std::uint64_t>(subcycles, 1)),
                    initial_brems_tau / static_cast<amrex::Real>(std::max<std::uint64_t>(subcycles, 1)),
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
                amrex::Real const collision_loss_eV_per_m =
                    tables.ElectronCollisionLoss(kinetic_energy_eV, particle_density_ratio);
                amrex::Real const hard_moller_transfer_loss_eV_per_m =
                    hard_moller_threshold_eV > amrex::Real(0.0)
                    // Same small margin as the discrete channel: avoid a
                    // zero-phase-space edge at exactly K=2*Tcut.
                    && kinetic_energy_eV > amrex::Real(2.000001) * hard_moller_threshold_eV
                    ? tables.ElectronHardMollerEnergyLoss(
                        kinetic_energy_eV,
                        particle_density_ratio)
                    : amrex::Real(0.0);
                amrex::Real const explicit_hard_moller_loss_subtracted_eV_per_m =
                    hard_moller_discrete_enabled
                    ? hard_moller_transfer_loss_eV_per_m
                    : amrex::Real(0.0);

                // schema4_restricted_loss_ordering_fix:
                // The schema-4 manifest supplies an already hard-Moller-restricted
                // collision-drag table.  The old code scaled the unrestricted
                // collision loss first and then subtracted the unscaled hard-Moller
                // transfer.  At multi-MeV energies this drove the restricted
                // collision source to zero, leaving electrons almost undamped while
                // they still made brems photons.  Apply the calibration/sensitivity
                // scale after selecting the restricted basis.  If hard-Moller
                // secondaries are debug-disabled, restore the full scaled collision
                // loss so the parent still loses the mean hard-transfer energy.
                amrex::Real const schema4_restricted_collision_loss_eV_per_m =
                    tables.ElectronEffectiveDrag(kinetic_energy_eV, particle_density_ratio)
                        * tables.ElectronCollisionLossScale()
                        * DebugSensitivityScale(
                            DebugTransportSensitivityOptions().electron_collision_loss);
                amrex::Real const restricted_collision_loss_eV_per_m =
                    hard_moller_discrete_enabled
                    ? schema4_restricted_collision_loss_eV_per_m
                    : collision_loss_eV_per_m;

                // The hard-Moller channel is explicit below.  Restrict whichever
                // continuous drag table is active before applying it to the parent;
                // otherwise a no-photon-feedback run loses the above-threshold
                // Moller transfer once through effective drag and again when the
                // sampled secondary is removed from the parent.
                // soft_radiative_drag_fix (audit F12): the discrete brems
                // channel only covers photons above the kappa cutoff, and no
                // continuous radiative loss was applied anywhere, dropping
                // ~14 percent of the radiative stopping at 1 MeV (0.1/0.9/4.4
                // percent of TOTAL stopping at 1/10/100 MeV).  The soft
                // remainder is applied here as continuous drag; the energy
                // leaves as untracked soft photons and is NOT booked as ion
                // pairs (ion pairs use collision_loss_eV below).
                amrex::Real const soft_radiative_drag_eV_per_m =
                    tables.ElectronSoftRadiativeDrag(
                        kinetic_energy_eV,
                        particle_density_ratio);
                amrex::Real const effective_drag_eV_per_m =
                    restricted_collision_loss_eV_per_m
                    + soft_radiative_drag_eV_per_m;
                // single_count_field_work_fix: the WarpX pusher (Higuera) is the
                // sole owner of field kinematics.  The gathered momentum above
                // already contains this step's qE*dt kick, so the transport must
                // not add field work again; field_work_eV is kept as an
                // informational ledger column only.
                amrex::Real const field_work_eV = e_parallel_v_per_m * ds_m;
                amrex::Real const available_loss_eV =
                    amrex::max(kinetic_energy_eV, amrex::Real(0.0));
                amrex::Real const drag_loss_eV =
                    amrex::min(effective_drag_eV_per_m * ds_m, available_loss_eV);
                amrex::Real const collision_loss_eV =
                    amrex::min(restricted_collision_loss_eV_per_m * ds_m, available_loss_eV);
                amrex::Real const explicit_hard_moller_loss_eV =
                    amrex::min(explicit_hard_moller_loss_subtracted_eV_per_m * ds_m, available_loss_eV);
                amrex::Real const hard_moller_table_loss_eV =
                    amrex::min(hard_moller_transfer_loss_eV_per_m * ds_m, available_loss_eV);
                coupling.RecordContinuousLossPartition(
                    particle_weight,
                    drag_loss_eV,
                    collision_loss_eV,
                    explicit_hard_moller_loss_eV);
                amrex::Real const low_pair_weight =
                    particle_weight * collision_loss_eV
                    / amrex::max(tables.WAirEvPerIonPair(), amrex::Real(1.0));
                if (low_pair_weight > amrex::Real(0.0)) {
                    amrex::Real const low_pair_diagnostic_loss_eV = tables.WAirEvPerIonPair();
                    coupling.AccumulateIonizationEvent(
                        0,
                        r_particle,
                        z_particle,
                        low_pair_weight,
                        amrex::Real(0.5) * coupling.LowEnergyCutoffEv(),
                        low_pair_diagnostic_loss_eV);
                    coupling.RecordTransportIonization(
                        low_pair_weight,
                        low_pair_diagnostic_loss_eV,
                        true,
                        false);
                }

                kinetic_energy_eV = amrex::max(
                    amrex::Real(0.0),
                    kinetic_energy_eV - drag_loss_eV);
                amrex::Real const kinetic_energy_after_continuous_eV = kinetic_energy_eV;

                amrex::Long const signed_particle_id =
                    static_cast<amrex::Long>(particle_id);
                // photon_transport_fix_2026_07/rng_rank_disambiguation:
                // AMReX particle ids are unique only per rank ((id, cpu) is the
                // unique pair); fold the particle's birth rank cpu() into the upper
                // bits so distinct particles on different ranks never share an RNG
                // stream.  cpu()==0 leaves the key numerically unchanged, so
                // single-rank runs are bit-identical with pre-fix results.  Use the
                // particle's own stored cpu() (stable under redistribution), NOT
                // ParallelDescriptor::MyProc().
                std::uint64_t const rng_particle_id =
                    static_cast<std::uint64_t>(std::llabs(signed_particle_id))
                    ^ (static_cast<std::uint64_t>(tile.cpu(static_cast<int>(ip))) << 40);
                amrex::Real hard_moller_expected_weight = amrex::Real(0.0);
                int hard_moller_event_count = 0;
                amrex::Real hard_moller_secondary_energy_eV = amrex::Real(0.0);
                for (std::uint64_t subcycle = 0; subcycle < subcycles; ++subcycle) {
                    if (!hard_moller_discrete_enabled
                        || hard_moller_threshold_eV <= amrex::Real(0.0)
                        // This mirrors the initial optical-depth guard and
                        // prevents degenerate exactly-threshold secondaries.
                        || kinetic_energy_eV <= amrex::Real(2.000001) * hard_moller_threshold_eV) {
                        break;
                    }
                    amrex::Real const hard_mfp =
                        tables.ElectronHardMollerMeanFreePath(
                            kinetic_energy_eV,
                            particle_density_ratio);
                    amrex::Real const hard_probability = bounded_probability(ds_sub_m, hard_mfp);
                    coupling.RecordHardMollerExpectation(particle_weight * hard_probability);
                    hard_moller_expected_weight += particle_weight * hard_probability;
                    amrex::Real const hard_draw = RreaRng::Uniform01(RreaRngKey{
                        coupling.RngSeed(),
                        rng_particle_id,
                        static_cast<std::uint64_t>(std::max(step, 0)),
                        subcycle,
                        static_cast<std::uint64_t>(RreaRngChannel::ElectronHardMollerEvent)});
                    if (hard_draw < hard_probability) {
                        amrex::Real const primary_before_moller_eV = kinetic_energy_eV;
                        amrex::Real secondary_energy_eV =
                            tables.SampleMollerSecondaryEnergy(
                                primary_before_moller_eV,
                                RreaRng::Uniform01(RreaRngKey{
                                    coupling.RngSeed(),
                                    rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    subcycle,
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
                        sample_moller_lab_directions(
                            dir_x,
                            dir_y,
                            dir_z,
                            primary_before_moller_eV,
                            secondary_energy_eV,
                            RreaRng::Uniform01(RreaRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                subcycle,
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
                        coupling.RecordHardMollerEvent(particle_weight, secondary_energy_eV);
                        ++hard_moller_event_count;
                        hard_moller_secondary_energy_eV += secondary_energy_eV;
                        if (secondary_energy_eV >= coupling.LowEnergyCutoffEv()) {
                            secondary_spawns.push_back(KineticElectronSpawn{
                                x_particle,
                                y_particle,
                                z_particle,
                                secondary_dir_x,
                                secondary_dir_y,
                                secondary_dir_z,
                                particle_weight,
                                secondary_energy_eV});
                            coupling.AccumulateIonizationEvent(
                                0,
                                r_particle,
                                z_particle,
                                particle_weight,
                                secondary_energy_eV,
                                secondary_energy_eV);
                            coupling.RecordTransportIonization(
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
                            coupling.AccumulateIonizationEvent(
                                0,
                                r_particle,
                                z_particle,
                                particle_weight,
                                secondary_energy_eV,
                                amrex::Real(0.0));
                            deposit_local_energy_as_ion_pairs(
                                r_particle,
                                z_particle,
                                particle_weight,
                                secondary_energy_eV);
                            coupling.RecordTransportIonization(
                                particle_weight,
                                secondary_energy_eV,
                                true,
                                false);
                        }
                    }
                }

                for (std::uint64_t subcycle = 0; subcycle < subcycles; ++subcycle) {
                    if (!photon_feedback || kinetic_energy_eV <= coupling.PhotonCutoffEv()) {
                        break;
                    }
                    amrex::Real const brems_mfp =
                        tables.ElectronBremsstrahlungMeanFreePath(
                            kinetic_energy_eV,
                            particle_density_ratio);
                    amrex::Real const brems_probability = bounded_probability_scaled(
                        ds_sub_m,
                        brems_mfp,
                        electron_brems_rate_scale);
                    amrex::Real const brems_draw = RreaRng::Uniform01(RreaRngKey{
                        coupling.RngSeed(),
                        rng_particle_id,
                        static_cast<std::uint64_t>(std::max(step, 0)),
                        subcycle,
                        static_cast<std::uint64_t>(RreaRngChannel::BremsEvent)});
                    if (brems_draw < brems_probability) {
                        amrex::Real const electron_energy_before_brems_eV = kinetic_energy_eV;
                        amrex::Real photon_energy_eV =
                            tables.SampleBremsstrahlungPhotonEnergy(
                                electron_energy_before_brems_eV,
                                RreaRng::Uniform01(RreaRngKey{
                                    coupling.RngSeed(),
                                    rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    subcycle,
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
                            static bool warned_brems_overshoot = false;
                            if (!warned_brems_overshoot) {
                                warned_brems_overshoot = true;
                                amrex::Warning(
                                    "RREA electron brems: sampled photon energy exceeds the "
                                    "electron kinetic energy by > 1e-6 (clamped); "
                                    "check brems_photon_energy_cdf_air");
                            }
                        }
                        photon_energy_eV = amrex::min(
                            photon_energy_eV,
                            electron_energy_before_brems_eV);
                        amrex::Real const cos_theta =
                            tables.SampleBremsstrahlungCosTheta(
                                electron_energy_before_brems_eV,
                                RreaRng::Uniform01(RreaRngKey{
                                    coupling.RngSeed(),
                                    rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    subcycle,
                                    static_cast<std::uint64_t>(RreaRngChannel::BremsPhotonAngle)}));
                        amrex::Real photon_dir_x;
                        amrex::Real photon_dir_y;
                        amrex::Real photon_dir_z;
                        sample_cone_direction(
                            dir_x,
                            dir_y,
                            dir_z,
                            cos_theta,
                            RreaRng::Uniform01(RreaRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                subcycle,
                                static_cast<std::uint64_t>(RreaRngChannel::BremsPhotonAzimuth)}),
                            photon_dir_x,
                            photon_dir_y,
                            photon_dir_z);
                        apply_photon_recoil_to_charged_direction(
                            electron_energy_before_brems_eV,
                            photon_energy_eV,
                            photon_dir_x,
                            photon_dir_y,
                            photon_dir_z,
                            dir_x,
                            dir_y,
                            dir_z);
                        kinetic_energy_eV = amrex::max(
                            amrex::Real(0.0),
                            electron_energy_before_brems_eV - photon_energy_eV);
                        coupling.RecordBremsPhoton(particle_weight, photon_energy_eV);
                        if (photon_energy_eV >= coupling.PhotonCutoffEv()) {
                            photon_spawns.push_back(PhotonSpawn{
                                x_particle,
                                y_particle,
                                z_particle,
                                photon_dir_x,
                                photon_dir_y,
                                photon_dir_z,
                                particle_weight,
                                photon_energy_eV});
                        } else {
                            deposit_local_energy_as_ion_pairs(
                                r_particle,
                                z_particle,
                                particle_weight,
                                photon_energy_eV);
                        }
                    }
                }

                if (kinetic_energy_eV >= coupling.LowEnergyCutoffEv()) {
                    // gs_elastic_upgrade_fix: Goudsmit-Saunderson hybrid replaces
                    // the Highland Gaussian.  n = s/lambda_el(E) collisions this step;
                    // few-collision Poisson single scatters below n_few, GS 2D
                    // inverse-CDF above (isotropic above n_iso inside the sampler).
                    amrex::Real const gs_lambda_el = tables.ElasticMeanFreePath(
                        false, kinetic_energy_eV, particle_density_ratio);
                    amrex::Real const gs_n =
                        (gs_lambda_el > amrex::Real(0.0)) ? (ds_m / gs_lambda_el) : amrex::Real(0.0);
                    auto gs_key = [&](RreaRngChannel ch, std::uint64_t idx) {
                        return RreaRngKey{coupling.RngSeed(), rng_particle_id,
                            static_cast<std::uint64_t>(std::max(step, 0)), idx,
                            static_cast<std::uint64_t>(ch)};
                    };
                    auto deflect = [&](amrex::Real cos_t, amrex::Real u_phi) {
                        amrex::Real nx, ny, nz;
                        sample_cone_direction(dir_x, dir_y, dir_z, cos_t, u_phi, nx, ny, nz);
                        dir_x = nx; dir_y = ny; dir_z = nz;
                    };
                    if (gs_n > amrex::Real(0.0)) {
                        if (gs_n < tables.GsFewCollisionThreshold()) {
                            int const K = poisson_sample_capped(gs_n,
                                RreaRng::Uniform01(gs_key(RreaRngChannel::ElectronGsFewCount, 0)),
                                static_cast<int>(std::ceil(amrex::Real(3.0) * tables.GsFewCollisionThreshold())));
                            for (int k = 0; k < K; ++k) {
                                amrex::Real const cos_t = tables.SampleSingleElasticCosTheta(
                                    false, kinetic_energy_eV,
                                    RreaRng::Uniform01(gs_key(
                                        RreaRngChannel::ElectronGsFewScatter,
                                        static_cast<std::uint64_t>(k + 1))));
                                deflect(cos_t, RreaRng::Uniform01(gs_key(
                                    RreaRngChannel::ElectronGsFewAzimuth,
                                    static_cast<std::uint64_t>(k + 1))));
                            }
                        } else {
                            amrex::Real const cos_t = tables.SampleGsCosTheta(
                                false, kinetic_energy_eV, gs_n,
                                RreaRng::Uniform01(gs_key(RreaRngChannel::ElectronGsAngle, 0)));
                            deflect(cos_t, RreaRng::Uniform01(gs_key(
                                RreaRngChannel::ElectronGsAzimuth, 0)));
                        }
                    }
                }

                amrex::Real const final_radial_dir = dir_x * std::cos(theta_particle)
                    + dir_y * std::sin(theta_particle);
                amrex::Real const e_parallel_final_v_per_m =
                    -(field.er_v_per_m * final_radial_dir + field.ez_v_per_m * dir_z);
                amrex::Real const threshold_v_per_m =
                    amrex::max(
                        tables.RunawayThresholdField(particle_density_ratio),
                        tables.ElectronEffectiveDrag(
                            amrex::max(kinetic_energy_eV, coupling.LowEnergyCutoffEv()),
                            particle_density_ratio));
                bool const below_transport_cutoff =
                    kinetic_energy_eV < coupling.LowEnergyCutoffEv();
                bool const schema4_low_energy_nonrunaway =
                    hard_moller_threshold_eV > amrex::Real(0.0)
                    && kinetic_energy_eV <= hard_moller_threshold_eV
                    && e_parallel_final_v_per_m <= threshold_v_per_m;
                maybe_print_transport_energy_ledger(
                    step,
                    rng_particle_id,
                    particle_weight,
                    r_particle,
                    z_particle,
                    particle_density_ratio,
                    kinetic_energy_before_continuous_eV,
                    kinetic_energy_after_continuous_eV,
                    kinetic_energy_eV,
                    field_work_eV,
                    drag_loss_eV,
                    collision_loss_eV,
                    hard_moller_table_loss_eV,
                    hard_moller_expected_weight,
                    hard_moller_event_count,
                    hard_moller_secondary_energy_eV,
                    e_parallel_v_per_m,
                    e_parallel_final_v_per_m,
                    threshold_v_per_m);

                // explicit_secondary_energy_cutoff_or_subthreshold_demote:
                // Once hard-Moller secondaries are tracked explicitly, the legacy v3
                // instantaneous-runaway classifier is too aggressive: it can convert
                // freshly-created above-cutoff knock-on electrons to the low-energy
                // mesh before they have a time step in which to gain energy from the
                // accelerating field.  Keep the old gate for legacy v3/no-discrete-
                // Moller workflows, but use the schema-4-style low-energy rule for
                // corrected-Moller transport: only below-threshold, locally nonrunaway
                // particles are handed to the mesh.
                if (below_transport_cutoff
                    || schema4_low_energy_nonrunaway) {
                    // demoted_energy_deposit_fix: a demoted electron can carry
                    // up to the hard-Moller threshold (~100 keV) of kinetic
                    // energy; physically it ionizes ~K/W_air pairs within a
                    // sub-metre range before thermalizing.  Deposit that
                    // energy locally instead of dropping it (schema-4 path);
                    // energy 0 in the mesh diagnostic avoids double counting.
                    coupling.AccumulateLowEnergyElectron(
                        0,
                        r_particle,
                        z_particle,
                        particle_weight,
                        amrex::Real(0.0));
                    deposit_local_energy_as_ion_pairs(
                        r_particle,
                        z_particle,
                        particle_weight,
                        kinetic_energy_eV);
                    particle_id.make_invalid();
                    invalidated_particles = true;
                    continue;
                }

                amrex::Real const u_mag =
                    proper_velocity_from_kinetic_energy_ev(kinetic_energy_eV);
                ux_data[ip] = static_cast<amrex::ParticleReal>(u_mag * dir_x);
                uy_data[ip] = static_cast<amrex::ParticleReal>(u_mag * dir_y);
                uz_data[ip] = static_cast<amrex::ParticleReal>(u_mag * dir_z);
            }
        }
#else
        amrex::Abort("RREA MC/PIC v2 production transport currently requires WarpX RZ");
#endif
        if (invalidated_particles) {
            electrons.deleteInvalidParticles();
        }

        if (photon_feedback) {
#if defined(WARPX_DIM_RZ)
            auto& photons =
                warpx.GetPartContainer().GetParticleContainerFromName(coupling.PhotonSpeciesName());
            bool invalidated_photons = false;
            // photon_transport_fix_2026_07/photon_interaction_point (FIX-4A): set when
            // a surviving Compton photon is repositioned to its (mid-flight)
            // interaction point + remaining path; drives a collective Redistribute
            // after the loop since the move can cross a tile/box boundary.
            bool repositioned_photons = false;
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
                long const np = pti.numParticles();
                for (long ip = 0; ip < np; ++ip) {
                    auto particle_id = tile.id(static_cast<int>(ip));
                    if (!particle_id.is_valid()) {
                        continue;
                    }
                    amrex::Real const particle_weight = w_data[ip];
                    amrex::Real photon_energy_eV =
                        std::sqrt(
                            ux_data[ip] * ux_data[ip]
                            + uy_data[ip] * uy_data[ip]
                            + uz_data[ip] * uz_data[ip]);
                    amrex::Real dir_x = ux_data[ip];
                    amrex::Real dir_y = uy_data[ip];
                    amrex::Real dir_z = uz_data[ip];
                    normalize_direction(dir_x, dir_y, dir_z);
                    // photon_transport_fix_2026_07/photon_interaction_point (FIX-4A):
                    // (r_end, z_end, x_end, y_end) is the END-of-step position (the
                    // photon was already pushed the full ds before Apply ran).  The
                    // interaction-point coordinates (r_particle/z_particle/x_particle/
                    // y_particle) are derived below once the interacting sub-step is
                    // known, and it is those that the channel branches use for spawns
                    // and deposits.  The end-of-step position is used only for the
                    // sub-cutoff kill below and for the MFP density lookup.
                    amrex::Real const r_end = r_data[ip];
                    amrex::Real const z_end = z_data[ip];
                    amrex::Real const photon_density_ratio =
                        positive_or(coupling.TransportDensityRatioAtZ(z_end), density_ratio);
                    amrex::Real const theta_particle = theta_data[ip];
                    amrex::Real const x_end = r_end * std::cos(theta_particle);
                    amrex::Real const y_end = r_end * std::sin(theta_particle);

                    if (particle_weight <= amrex::Real(0.0)
                        || photon_energy_eV < coupling.PhotonCutoffEv()) {
                        deposit_local_energy_as_ion_pairs(
                            r_end,
                            z_end,
                            amrex::max(particle_weight, amrex::Real(0.0)),
                            photon_energy_eV);
                        particle_id.make_invalid();
                        invalidated_photons = true;
                        continue;
                    }

                    amrex::Long const signed_particle_id =
                        static_cast<amrex::Long>(particle_id);
                    // photon_transport_fix_2026_07/rng_rank_disambiguation:
                    // AMReX particle ids are unique only per rank ((id, cpu) is the
                    // unique pair); fold the particle's birth rank cpu() into the
                    // upper bits so distinct particles on different ranks never share
                    // an RNG stream.  cpu()==0 leaves the key numerically unchanged,
                    // so single-rank runs are bit-identical with pre-fix results.
                    // Use the particle's own stored cpu() (stable under
                    // redistribution), NOT ParallelDescriptor::MyProc().
                    std::uint64_t const rng_particle_id =
                        static_cast<std::uint64_t>(std::llabs(signed_particle_id))
                        ^ (static_cast<std::uint64_t>(tile.cpu(static_cast<int>(ip))) << 40);
                    amrex::Real const ds_m = c_light_m_s * dt_s;
                    amrex::Real const photon_mfp =
                        tables.PhotonFeedbackMeanFreePath(
                            photon_energy_eV,
                            photon_density_ratio);
                    amrex::Real const photon_tau = optical_depth_scaled(
                        ds_m,
                        photon_mfp,
                        m_config.debug_photon_feedback_rate_scale);
                    bool optical_depth_cap_violation = false;
                    std::uint64_t const subcycles =
                        selected_subcycles(photon_tau, m_config, optical_depth_cap_violation);
                    amrex::Real const ds_sub_m =
                        ds_m / static_cast<amrex::Real>(std::max<std::uint64_t>(subcycles, 1));
                    amrex::Real const table_guard_fraction =
                        v3_table_guard_fraction(
                            amrex::Real(0.0), photon_energy_eV, amrex::Real(0.0),
                            electron_guard_max_eV, photon_guard_max_eV, positron_guard_max_eV);
                    bool const strict_abort =
                        m_config.strict_transport_guards
                        && (optical_depth_cap_violation
                            || table_guard_fraction >= m_config.table_energy_guard_fraction);
                    coupling.RecordTransportGuardMetrics(
                        amrex::Real(0.0),
                        amrex::Real(0.0),
                        photon_tau / static_cast<amrex::Real>(std::max<std::uint64_t>(subcycles, 1)),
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
                    bool photon_interacts = false;
                    std::uint64_t selected_subcycle = 0;
                    for (std::uint64_t subcycle = 0; subcycle < subcycles; ++subcycle) {
                        amrex::Real const photon_probability =
                            bounded_probability_scaled(
                                ds_sub_m,
                                photon_mfp,
                                m_config.debug_photon_feedback_rate_scale);
                        amrex::Real const interact_draw = RreaRng::Uniform01(RreaRngKey{
                            coupling.RngSeed(),
                            rng_particle_id,
                            static_cast<std::uint64_t>(std::max(step, 0)),
                            subcycle,
                            static_cast<std::uint64_t>(RreaRngChannel::PhotonInteraction)});
                        if (interact_draw < photon_probability) {
                            photon_interacts = true;
                            selected_subcycle = subcycle;
                            break;
                        }
                    }
                    if (!photon_interacts) {
                        continue;
                    }
                    // photon_transport_fix_2026_07/photon_interaction_point (FIX-4A):
                    // backtrack from the end-of-step position to the interaction point
                    // in the selected sub-step.  A fresh uniform places the interaction
                    // within the sub-step (uniform is adequate at tau_sub <=
                    // max_optical_depth_per_substep; exponential-within-substep is
                    // overkill).  remaining_m is the path from the interaction point to
                    // end-of-step: interaction point = end - dir * remaining_m.
                    amrex::Real const interaction_u_frac = RreaRng::Uniform01(RreaRngKey{
                        coupling.RngSeed(),
                        rng_particle_id,
                        static_cast<std::uint64_t>(std::max(step, 0)),
                        selected_subcycle,
                        static_cast<std::uint64_t>(RreaRngChannel::PhotonInteractionFraction)});
                    amrex::Real const remaining_m =
                        (static_cast<amrex::Real>(subcycles - selected_subcycle) - interaction_u_frac)
                        * ds_sub_m;
                    amrex::Real const x_particle = x_end - dir_x * remaining_m;
                    amrex::Real const y_particle = y_end - dir_y * remaining_m;
                    amrex::Real const z_particle = z_end - dir_z * remaining_m;
                    amrex::Real const r_particle = std::hypot(x_particle, y_particle);
                    RreaPhotonChannel const channel =
                        tables.SamplePhotonChannel(
                            photon_energy_eV,
                                RreaRng::Uniform01(RreaRngKey{
                                    coupling.RngSeed(),
                                    rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    selected_subcycle,
                                    static_cast<std::uint64_t>(RreaRngChannel::PhotonChannel)}));
                    amrex::Real const channel_debug_scale =
                        nonnegative_finite_scale(photon_channel_debug_scale(m_config, channel));
                    if (channel_debug_scale <= amrex::Real(0.0)) {
                        continue;
                    }
                    // photon_transport_fix_2026_07/thinning_attenuation_note:
                    // this per-channel debug thinning discards the interaction
                    // WITHOUT weight compensation, so a thinned photon continues
                    // undamped -- i.e. it also *reduces the effective photon
                    // attenuation* for that channel, not just the secondary
                    // yield.  This is a debug/sensitivity knob only (scales pinned
                    // to 1.0 in production); see the debug_transport_sensitivity
                    // notes in docs/PHOTON_TRANSPORT_FIX_2026_07.md.
                    if (channel_debug_scale < amrex::Real(1.0)) {
                        amrex::Real const channel_scale_draw = RreaRng::Uniform01(RreaRngKey{
                            coupling.RngSeed(),
                            rng_particle_id,
                            static_cast<std::uint64_t>(std::max(step, 0)),
                            selected_subcycle,
                            static_cast<std::uint64_t>(RreaRngChannel::PhotonChannel)
                                + std::uint64_t{1000}});
                        if (channel_scale_draw >= channel_debug_scale) {
                            continue;
                        }
                    }

                    if (channel == RreaPhotonChannel::Compton) {
                        auto const state = tables.SampleComptonKleinNishinaFinalState(
                            photon_energy_eV,
                            RreaRng::Uniform01(RreaRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                selected_subcycle,
                                static_cast<std::uint64_t>(RreaRngChannel::ComptonRecoil)}),
                            RreaRng::Uniform01(RreaRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                selected_subcycle,
                                static_cast<std::uint64_t>(RreaRngChannel::ComptonScatter)}));
                        amrex::Real new_dir_x;
                        amrex::Real new_dir_y;
                        amrex::Real new_dir_z;
                        sample_cone_direction(
                            dir_x,
                            dir_y,
                            dir_z,
                            state.cos_theta,
                            RreaRng::Uniform01(RreaRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                selected_subcycle,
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
                        normalize_direction(recoil_dir_x, recoil_dir_y, recoil_dir_z);
                        bool const compton_recoil_kinetic =
                            state.recoil_electron_energy_eV >= coupling.LowEnergyCutoffEv();
                        if (compton_recoil_kinetic) {
                            secondary_spawns.push_back(KineticElectronSpawn{
                                x_particle,
                                y_particle,
                                z_particle,
                                recoil_dir_x,
                                recoil_dir_y,
                                recoil_dir_z,
                                particle_weight,
                                state.recoil_electron_energy_eV});
                            coupling.AccumulateIonizationEvent(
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
                            // ~E_cutoff/W_air (~29x).  See docs/PHOTON_TRANSPORT_FIX_2026_07.md.
                            coupling.AccumulateIonizationEvent(
                                0,
                                r_particle,
                                z_particle,
                                particle_weight,
                                state.recoil_electron_energy_eV,
                                amrex::Real(0.0));
                            deposit_local_energy_as_ion_pairs(
                                r_particle,
                                z_particle,
                                particle_weight,
                                state.recoil_electron_energy_eV);
                        }
                        coupling.RecordTransportIonization(
                            particle_weight,
                            amrex::Real(0.0),
                            !compton_recoil_kinetic,
                            compton_recoil_kinetic);
                        coupling.RecordComptonInteraction(
                            particle_weight,
                            photon_energy_eV,
                            state.recoil_electron_energy_eV);
                        photon_energy_eV = state.scattered_photon_energy_eV;
                        if (photon_energy_eV >= coupling.PhotonCutoffEv()) {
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
                                amrex::Real const x_new = x_particle + new_dir_x * remaining_m;
                                amrex::Real const y_new = y_particle + new_dir_y * remaining_m;
                                amrex::Real const z_new = z_particle + new_dir_z * remaining_m;
                                r_data[ip] = static_cast<amrex::ParticleReal>(std::hypot(x_new, y_new));
                                theta_data[ip] = static_cast<amrex::ParticleReal>(std::atan2(y_new, x_new));
                                z_data[ip] = static_cast<amrex::ParticleReal>(z_new);
                            }
                            repositioned_photons = true;
                        } else {
                            // schema4_compton_scattered_photon_below_cutoff:
                            // the same coupled draw supplies recoil and the
                            // outgoing photon; if the photon falls below
                            // transport cutoff its residual energy is local.
                            deposit_local_energy_as_ion_pairs(
                                r_particle,
                                z_particle,
                                particle_weight,
                                photon_energy_eV);
                            particle_id.make_invalid();
                            invalidated_photons = true;
                        }
                    } else if (channel == RreaPhotonChannel::Photoelectric) {
                        RreaPhotoelectricFinalState photo_state;
                        photo_state = tables.SamplePhotoelectricFinalState(
                            photon_energy_eV,
                            RreaRng::Uniform01(RreaRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                selected_subcycle,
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
                            // isotropic cos = 2u-1.  The azimuth draw both
                            // seeds the rejection stream and sets the cone
                            // azimuth (RNG-policy photoelectric exception).
                            amrex::Real const pe_polar_draw = RreaRng::Uniform01(RreaRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                selected_subcycle,
                                static_cast<std::uint64_t>(RreaRngChannel::PhotoelectricAngle)});
                            amrex::Real const pe_azimuth_draw = RreaRng::Uniform01(RreaRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                selected_subcycle,
                                static_cast<std::uint64_t>(RreaRngChannel::PhotoelectricAzimuth)});
                            sample_cone_direction(
                                dir_x,
                                dir_y,
                                dir_z,
                                tables.SamplePhotoelectronCosTheta(
                                    electron_energy_eV, pe_polar_draw, pe_azimuth_draw),
                                pe_azimuth_draw,
                                electron_dir_x,
                                electron_dir_y,
                                electron_dir_z);
                            secondary_spawns.push_back(KineticElectronSpawn{
                                x_particle,
                                y_particle,
                                z_particle,
                                electron_dir_x,
                                electron_dir_y,
                                electron_dir_z,
                                particle_weight,
                                electron_energy_eV});
                            coupling.AccumulateIonizationEvent(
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
                            coupling.AccumulateIonizationEvent(
                                0,
                                r_particle,
                                z_particle,
                                particle_weight,
                                electron_energy_eV,
                                amrex::Real(0.0));
                            deposit_local_energy_as_ion_pairs(
                                r_particle,
                                z_particle,
                                particle_weight,
                                electron_energy_eV);
                        }
                        coupling.RecordTransportIonization(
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
                            deposit_local_energy_as_ion_pairs(
                                r_particle,
                                z_particle,
                                particle_weight,
                                photo_state.binding_energy_eV);
                        }
                        coupling.RecordPhotoelectricInteraction(
                            particle_weight,
                            photon_energy_eV,
                            electron_energy_eV);
                        particle_id.make_invalid();
                        invalidated_photons = true;
                    } else if (channel == RreaPhotonChannel::PairProduction
                               || channel == RreaPhotonChannel::PairNuclear
                               || channel == RreaPhotonChannel::PairTriplet) {
                        auto const pair_state = tables.SamplePairFinalState(
                            photon_energy_eV,
                            channel,
                            RreaRng::Uniform01(RreaRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                selected_subcycle,
                                static_cast<std::uint64_t>(RreaRngChannel::PairInvariant)}),
                            RreaRng::Uniform01(RreaRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                selected_subcycle,
                                static_cast<std::uint64_t>(RreaRngChannel::PairAngle)}),
                            RreaRng::Uniform01(RreaRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                selected_subcycle,
                                static_cast<std::uint64_t>(RreaRngChannel::PairAzimuth)}),
                            RreaRng::Uniform01(RreaRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                selected_subcycle,
                                static_cast<std::uint64_t>(RreaRngChannel::PairLeptonPolar)}),
                            RreaRng::Uniform01(RreaRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                selected_subcycle,
                                static_cast<std::uint64_t>(RreaRngChannel::PairLeptonAzimuth)}));
                        if (!pair_state.valid) {
                            // A threshold/finite-recoil guard rejected the final state.
                            // Leave the photon alive, matching the legacy below-threshold guard.
                            coupling.RecordPhotonInteraction(particle_weight, photon_energy_eV);
                            continue;
                        }

                        amrex::Real electron_dir_x;
                        amrex::Real electron_dir_y;
                        amrex::Real electron_dir_z;
                        rotate_local_direction_to_axis(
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
                        rotate_local_direction_to_axis(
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
                            secondary_spawns.push_back(KineticElectronSpawn{
                                x_particle,
                                y_particle,
                                z_particle,
                                electron_dir_x,
                                electron_dir_y,
                                electron_dir_z,
                                particle_weight,
                                pair_state.electron_energy_eV});
                        } else if (pair_state.electron_energy_eV > amrex::Real(0.0)) {
                            // Nuclear pair creation itself is charge-neutral and does not
                            // create an air positive ion.  Below-cutoff pair electrons go to
                            // the low-energy electron mesh only.
                            // subcutoff_secondary_yield convention (e-/e+ transport
                            // review 2026-07, B2): mesh diagnostic energy 0 (like the
                            // demote path) and the kinetic energy thermalizes into
                            // E/W_air cascade pairs -- previously it was recorded as a
                            // diagnostic only and produced no cascade carriers.
                            coupling.AccumulateLowEnergyElectron(
                                0,
                                r_particle,
                                z_particle,
                                particle_weight,
                                amrex::Real(0.0));
                            deposit_local_energy_as_ion_pairs(
                                r_particle,
                                z_particle,
                                particle_weight,
                                pair_state.electron_energy_eV);
                        }

                        if (pair_state.positron_energy_eV >= coupling.LowEnergyCutoffEv()) {
                            positron_spawns.push_back(KineticPositronSpawn{
                                x_particle,
                                y_particle,
                                z_particle,
                                positron_dir_x,
                                positron_dir_y,
                                positron_dir_z,
                                particle_weight,
                                pair_state.positron_energy_eV});
                        } else {
                            // schema4_pair_below_cutoff_positron_annihilates_at_rest:
                            // do not silently drop a sub-cutoff e+.  Thermalize
                            // residual kinetic energy, create the annihilation
                            // positive-ion bookkeeping, and spawn/deposit the
                            // two 511 keV photons through the same policy used
                            // by transported positrons.
                            spawn_positron_annihilation(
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
                                selected_subcycle + std::uint64_t{0x51f15eU});
                            coupling.RecordPositronTransport(
                                particle_weight,
                                pair_state.positron_energy_eV,
                                true);
                        }

                        if (pair_state.has_recoil_electron) {
                            amrex::Real recoil_dir_x;
                            amrex::Real recoil_dir_y;
                            amrex::Real recoil_dir_z;
                            rotate_local_direction_to_axis(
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
                                secondary_spawns.push_back(KineticElectronSpawn{
                                    x_particle,
                                    y_particle,
                                    z_particle,
                                    recoil_dir_x,
                                    recoil_dir_y,
                                    recoil_dir_z,
                                    particle_weight,
                                    pair_state.recoil_electron_energy_eV});
                            }
                            // Triplet/electron-field conversion ionizes the target electron.
                            // This creates one local positive ion.  If the target recoil is
                            // below cutoff, AccumulateIonizationEvent also adds the recoil
                            // electron to the low-energy mesh; otherwise it stays kinetic.
                            // photon_transport_fix_2026_07/subcutoff_secondary_yield:
                            // diagnostic energy 0; a sub-cutoff recoil (no kinetic
                            // macroparticle) also thermalizes into E/W_air cascade pairs.
                            coupling.AccumulateIonizationEvent(
                                0,
                                r_particle,
                                z_particle,
                                particle_weight,
                                pair_state.recoil_electron_energy_eV,
                                amrex::Real(0.0));
                            if (pair_state.recoil_electron_energy_eV < coupling.LowEnergyCutoffEv()) {
                                deposit_local_energy_as_ion_pairs(
                                    r_particle,
                                    z_particle,
                                    particle_weight,
                                    pair_state.recoil_electron_energy_eV);
                            }
                        }
                        if (pair_state.local_deposit_energy_eV > amrex::Real(0.0)) {
                            deposit_local_energy_as_ion_pairs(
                                r_particle,
                                z_particle,
                                particle_weight,
                                pair_state.local_deposit_energy_eV);
                        }
                        coupling.RecordPairProduction(
                            particle_weight,
                            photon_energy_eV,
                            pair_state.electron_energy_eV,
                            pair_state.positron_energy_eV,
                            pair_state.recoil_electron_energy_eV,
                            pair_state.local_deposit_energy_eV,
                            pair_state.channel == RreaPhotonChannel::PairTriplet);
                        particle_id.make_invalid();
                        invalidated_photons = true;
                    }
                }
            }
            if (invalidated_photons) {
                photons.deleteInvalidParticles();
            }
            // photon_transport_fix_2026_07/photon_interaction_point (FIX-4A): a
            // repositioned photon may have crossed a tile/box boundary, and
            // deleteInvalidParticles does not redistribute.  Redistribute collectively
            // iff any rank repositioned one (reduce-or; the photon WarpXParIter loop
            // above is closed, so no iterator is alive).
            {
                int repositioned_any = repositioned_photons ? 1 : 0;
                amrex::ParallelDescriptor::ReduceIntMax(repositioned_any);
                if (repositioned_any != 0) {
                    photons.Redistribute();
                }
            }

            auto& positrons =
                warpx.GetPartContainer().GetParticleContainerFromName(coupling.PositronSpeciesName());
            bool invalidated_positrons = false;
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
                long const np = pti.numParticles();
                for (long ip = 0; ip < np; ++ip) {
                    auto particle_id = tile.id(static_cast<int>(ip));
                    if (!particle_id.is_valid()) {
                        continue;
                    }
                    amrex::Real const particle_weight = w_data[ip];
                    amrex::Real const r_particle = r_data[ip];
                    amrex::Real const z_particle = z_data[ip];
                    amrex::Real const positron_density_ratio =
                        positive_or(coupling.TransportDensityRatioAtZ(z_particle), density_ratio);
                    amrex::Real const theta_particle = theta_data[ip];
                    amrex::Real dir_x = ux_data[ip];
                    amrex::Real dir_y = uy_data[ip];
                    amrex::Real dir_z = uz_data[ip];
                    amrex::Real kinetic_energy_eV =
                        kinetic_energy_ev_from_proper_velocity(dir_x, dir_y, dir_z);
                    normalize_direction(dir_x, dir_y, dir_z);
                    amrex::Real const x_particle = r_particle * std::cos(theta_particle);
                    amrex::Real const y_particle = r_particle * std::sin(theta_particle);
                    // single_count_field_work_fix: positron field work is owned by
                    // the WarpX pusher (charge +e), exactly like electrons above;
                    // the transport applies losses and discrete channels only.
                    amrex::Long const signed_particle_id =
                        static_cast<amrex::Long>(particle_id);
                    // photon_transport_fix_2026_07/rng_rank_disambiguation:
                    // AMReX particle ids are unique only per rank ((id, cpu) is the
                    // unique pair); fold the particle's birth rank cpu() into the
                    // upper bits so distinct particles on different ranks never share
                    // an RNG stream.  cpu()==0 leaves the key numerically unchanged,
                    // so single-rank runs are bit-identical with pre-fix results.
                    // Use the particle's own stored cpu() (stable under
                    // redistribution), NOT ParallelDescriptor::MyProc().
                    std::uint64_t const rng_particle_id =
                        static_cast<std::uint64_t>(std::llabs(signed_particle_id))
                        ^ (static_cast<std::uint64_t>(tile.cpu(static_cast<int>(ip))) << 40);
                    if (particle_weight <= amrex::Real(0.0)) {
                        particle_id.make_invalid();
                        invalidated_positrons = true;
                        continue;
                    }
                    if (kinetic_energy_eV < coupling.LowEnergyCutoffEv()) {
                        spawn_positron_annihilation(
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
                        coupling.RecordPositronTransport(particle_weight, kinetic_energy_eV, true);
                        particle_id.make_invalid();
                        invalidated_positrons = true;
                        continue;
                    }
                    amrex::Real const gamma = amrex::Real(1.0)
                        + kinetic_energy_eV / amrex::Real(510998.95000);
                    amrex::Real const beta =
                        std::sqrt(amrex::max(
                            amrex::Real(0.0),
                            amrex::Real(1.0) - amrex::Real(1.0) / (gamma * gamma)));
                    amrex::Real const ds_m = c_light_m_s * beta * dt_s;
                    amrex::Real positron_tau = amrex::Real(0.0);
                    positron_tau = amrex::max(
                        optical_depth(
                            ds_m,
                            tables.PositronHardBhabhaMeanFreePath(
                                kinetic_energy_eV,
                                positron_density_ratio)),
                        amrex::max(
                            optical_depth_scaled(
                                ds_m,
                                tables.PositronBremsstrahlungMeanFreePath(
                                    kinetic_energy_eV,
                                    positron_density_ratio),
                                m_config.debug_photon_feedback_rate_scale
                                    * m_config.debug_positron_bremsstrahlung_rate_scale),
                            optical_depth(
                                ds_m,
                                tables.PositronAnnihilationMeanFreePath(
                                    kinetic_energy_eV,
                                    positron_density_ratio))));
                    bool optical_depth_cap_violation = false;
                    std::uint64_t const subcycles =
                        selected_subcycles(positron_tau, m_config, optical_depth_cap_violation);
                    amrex::Real const ds_sub_m =
                        ds_m / static_cast<amrex::Real>(std::max<std::uint64_t>(subcycles, 1));
                    amrex::Real const table_guard_fraction =
                        v3_table_guard_fraction(
                            amrex::Real(0.0), amrex::Real(0.0), kinetic_energy_eV,
                            electron_guard_max_eV, photon_guard_max_eV, positron_guard_max_eV);
                    bool const strict_abort =
                        m_config.strict_transport_guards
                        && (optical_depth_cap_violation
                            || table_guard_fraction >= m_config.table_energy_guard_fraction);
                    coupling.RecordTransportGuardMetrics(
                        amrex::Real(0.0),
                        amrex::Real(0.0),
                        amrex::Real(0.0),
                        positron_tau / static_cast<amrex::Real>(std::max<std::uint64_t>(subcycles, 1)),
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
                    for (std::uint64_t subcycle = 0; subcycle < subcycles; ++subcycle) {
                        if (kinetic_energy_eV <= coupling.LowEnergyCutoffEv()) {
                            break;
                        }
                        amrex::Real const available_positron_loss_eV = amrex::max(
                            kinetic_energy_eV,
                            amrex::Real(0.0));
                        amrex::Real const continuous_loss_eV =
                            amrex::min(
                                tables.PositronEffectiveDrag(
                                    kinetic_energy_eV,
                                    positron_density_ratio) * ds_sub_m,
                                available_positron_loss_eV);
                        // soft_radiative_drag_fix (audit F12): sub-cutoff
                        // radiative drag, separate from the collisional term
                        // because positron ion pairs are booked from
                        // continuous_loss_eV -- the soft radiative energy
                        // leaves as untracked soft photons, never as pairs.
                        amrex::Real const soft_radiative_loss_eV =
                            amrex::min(
                                tables.PositronSoftRadiativeDrag(
                                    kinetic_energy_eV,
                                    positron_density_ratio) * ds_sub_m,
                                amrex::max(
                                    available_positron_loss_eV - continuous_loss_eV,
                                    amrex::Real(0.0)));
                        total_loss_eV += continuous_loss_eV + soft_radiative_loss_eV;
                        kinetic_energy_eV =
                            amrex::max(
                                amrex::Real(0.0),
                                kinetic_energy_eV - continuous_loss_eV
                                    - soft_radiative_loss_eV);
                        if (continuous_loss_eV > amrex::Real(0.0)) {
                            amrex::Real const pair_weight = particle_weight * continuous_loss_eV
                                / amrex::max(tables.WAirEvPerIonPair(), amrex::Real(1.0));
                            amrex::Real const positron_continuous_loss_diagnostic_eV =
                                tables.WAirEvPerIonPair();
                            coupling.AccumulateIonizationEvent(
                                0,
                                r_particle,
                                z_particle,
                                pair_weight,
                                amrex::Real(0.0),
                                positron_continuous_loss_diagnostic_eV);
                            coupling.RecordTransportIonization(
                                pair_weight,
                                positron_continuous_loss_diagnostic_eV,
                                true,
                                false);
                        }
                        if (kinetic_energy_eV <= coupling.LowEnergyCutoffEv()) {
                            continue;
                        }

                        amrex::Real const bhabha_secondary_threshold_eV =
                            coupling.HardMollerSecondaryThresholdEv();
                        // schema4_bhabha_secondary_threshold_guard:
                        // The hard-Bhabha table represents above-threshold target
                        // electron production.  Do not spend a hard event when the
                        // parent cannot leave both the outgoing positron and the
                        // secondary above their transport/production cuts.
                        // positron_subcycle_guard_fix (e-/e+ transport review
                        // 2026-07, B1): this guard previously `continue`d, which
                        // also skipped the brems and in-flight annihilation blocks
                        // below for the rest of the subcycle -- positrons at or
                        // below threshold + cutoff (~101 keV) felt only drag until
                        // they annihilated at rest (the skipped band carries
                        // ~0.27 percent in-flight annihilation probability per
                        // positron).  The guard now scopes the hard-Bhabha channel
                        // only.  RreaRng is stateless counter-based, so the brems/
                        // annihilation draws newly consumed in the low band do not
                        // shift any other channel's stream.
                        bool const bhabha_channel_open =
                            !(bhabha_secondary_threshold_eV > amrex::Real(0.0)
                              && kinetic_energy_eV <= bhabha_secondary_threshold_eV
                                  + coupling.LowEnergyCutoffEv());

                        amrex::Real const bhabha_probability = bhabha_channel_open
                            ? bounded_probability(
                                ds_sub_m,
                                tables.PositronHardBhabhaMeanFreePath(
                                    kinetic_energy_eV,
                                    positron_density_ratio))
                            : amrex::Real(0.0);
                        if (bhabha_channel_open
                            && RreaRng::Uniform01(RreaRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                subcycle,
                                static_cast<std::uint64_t>(RreaRngChannel::PositronBhabhaEvent)})
                            < bhabha_probability) {
                            amrex::Real const positron_before_bhabha_eV = kinetic_energy_eV;
                            amrex::Real secondary_energy_eV = tables.SamplePositronBhabhaSecondaryEnergy(
                                positron_before_bhabha_eV,
                                RreaRng::Uniform01(RreaRngKey{
                                    coupling.RngSeed(),
                                    rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    subcycle,
                                    static_cast<std::uint64_t>(RreaRngChannel::PositronBhabhaEnergy)}));
                            secondary_energy_eV = amrex::min(
                                secondary_energy_eV,
                                amrex::max(amrex::Real(0.0), positron_before_bhabha_eV - coupling.LowEnergyCutoffEv()));
                            // positron_subcycle_guard_fix (B1): a sampled secondary
                            // below the production threshold discards only this
                            // Bhabha event (the former `continue` also skipped the
                            // brems/annihilation blocks).  Dead in practice: with
                            // the channel open the clamp ceiling K - cutoff exceeds
                            // the threshold and the CDF samples above it.
                            bool const bhabha_secondary_ok =
                                secondary_energy_eV > amrex::Real(0.0)
                                && !(bhabha_secondary_threshold_eV > amrex::Real(0.0)
                                     && secondary_energy_eV < bhabha_secondary_threshold_eV);
                            if (bhabha_secondary_ok) {
                                amrex::Real positron_dir_after_x = dir_x;
                                amrex::Real positron_dir_after_y = dir_y;
                                amrex::Real positron_dir_after_z = dir_z;
                                amrex::Real bhabha_secondary_dir_x = dir_x;
                                amrex::Real bhabha_secondary_dir_y = dir_y;
                                amrex::Real bhabha_secondary_dir_z = dir_z;
                                sample_moller_lab_directions(
                                    dir_x,
                                    dir_y,
                                    dir_z,
                                    positron_before_bhabha_eV,
                                    secondary_energy_eV,
                                    RreaRng::Uniform01(RreaRngKey{
                                        coupling.RngSeed(),
                                        rng_particle_id,
                                        static_cast<std::uint64_t>(std::max(step, 0)),
                                        subcycle + std::uint64_t{0x9e3779b9U},
                                        static_cast<std::uint64_t>(RreaRngChannel::PositronBhabhaEnergy)}),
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
                                    secondary_spawns.push_back(KineticElectronSpawn{
                                        x_particle,
                                        y_particle,
                                        z_particle,
                                        bhabha_secondary_dir_x,
                                        bhabha_secondary_dir_y,
                                        bhabha_secondary_dir_z,
                                        particle_weight,
                                        secondary_energy_eV});
                                    coupling.AccumulatePositiveIonSourceOnly(
                                        0,
                                        r_particle,
                                        z_particle,
                                        particle_weight,
                                        secondary_energy_eV);
                                    coupling.RecordTransportIonization(
                                        particle_weight,
                                        secondary_energy_eV,
                                        false,
                                        true);
                                } else {
                                    // Dead while the Bhabha secondary threshold
                                    // (100 keV) > low_energy_cutoff_eV (1 keV); kept
                                    // convention-correct like the Moller branch
                                    // (subcutoff_secondary_yield, review 2026-07 B3).
                                    coupling.AccumulateIonizationEvent(
                                        0,
                                        r_particle,
                                        z_particle,
                                        particle_weight,
                                        secondary_energy_eV,
                                        amrex::Real(0.0));
                                    deposit_local_energy_as_ion_pairs(
                                        r_particle,
                                        z_particle,
                                        particle_weight,
                                        secondary_energy_eV);
                                    coupling.RecordTransportIonization(
                                        particle_weight,
                                        secondary_energy_eV,
                                        true,
                                        false);
                                }
                                coupling.RecordPositronBhabhaEvent(
                                    particle_weight,
                                    secondary_energy_eV,
                                    kinetic_secondary);
                            }
                        }

                        if (kinetic_energy_eV > coupling.LowEnergyCutoffEv()) {
                            amrex::Real const brems_probability = bounded_probability_scaled(
                                ds_sub_m,
                                tables.PositronBremsstrahlungMeanFreePath(
                                    kinetic_energy_eV,
                                    positron_density_ratio),
                                m_config.debug_photon_feedback_rate_scale
                                    * m_config.debug_positron_bremsstrahlung_rate_scale);
                            if (RreaRng::Uniform01(RreaRngKey{
                                    coupling.RngSeed(),
                                    rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    subcycle,
                                    static_cast<std::uint64_t>(RreaRngChannel::PositronBremsEvent)})
                                < brems_probability) {
                                amrex::Real const positron_before_brems_eV = kinetic_energy_eV;
                                // positron_brems_spectrum_fix: schema 5 samples the
                                // Geant4-measured positron-specific photon-energy CDF
                                // (electron SB shape overestimates the e+ hard tip).
                                // Same RNG draw/channel as schema<=4 -> stream unchanged.
                                amrex::Real const positron_brems_u = RreaRng::Uniform01(RreaRngKey{
                                    coupling.RngSeed(),
                                    rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    subcycle,
                                    static_cast<std::uint64_t>(RreaRngChannel::PositronBremsPhotonEnergy)});
                                amrex::Real photon_energy_eV = tables.SamplePositronBremsstrahlungPhotonEnergy(positron_before_brems_eV, positron_brems_u);
                                // photon_transport_fix_2026_07/brems_residual_clamp_only:
                                // positron brems clamps the photon to
                                // (E - LowEnergyCutoffEv), not to the full kinetic
                                // energy as electron brems does above.  This keeps the
                                // surviving positron at or above the transport cutoff
                                // (it is not removed as a sub-cutoff secondary here) and
                                // creates no energy: the positron loses exactly the
                                // clamped photon energy.  No residual is deposited --
                                // same clamp-without-deposit convention, different clamp
                                // ceiling.  Physics unchanged in this pass.
                                photon_energy_eV = amrex::min(
                                    photon_energy_eV,
                                    amrex::max(amrex::Real(0.0), positron_before_brems_eV - coupling.LowEnergyCutoffEv()));
                                if (photon_energy_eV > amrex::Real(0.0)) {
                                    amrex::Real photon_dir_x = dir_x;
                                    amrex::Real photon_dir_y = dir_y;
                                    amrex::Real photon_dir_z = dir_z;
                                    sample_cone_direction(
                                        dir_x,
                                        dir_y,
                                        dir_z,
                                        tables.SampleBremsstrahlungCosTheta(
                                            positron_before_brems_eV,
                                            RreaRng::Uniform01(RreaRngKey{
                                                coupling.RngSeed(),
                                                rng_particle_id,
                                                static_cast<std::uint64_t>(std::max(step, 0)),
                                                subcycle,
                                                static_cast<std::uint64_t>(RreaRngChannel::PositronBremsPhotonAngle)})),
                                        RreaRng::Uniform01(RreaRngKey{
                                            coupling.RngSeed(),
                                            rng_particle_id,
                                            static_cast<std::uint64_t>(std::max(step, 0)),
                                            subcycle,
                                            static_cast<std::uint64_t>(RreaRngChannel::PositronBremsPhotonAzimuth)}),
                                        photon_dir_x,
                                        photon_dir_y,
                                        photon_dir_z);
                                    apply_photon_recoil_to_charged_direction(
                                        positron_before_brems_eV,
                                        photon_energy_eV,
                                        photon_dir_x,
                                        photon_dir_y,
                                        photon_dir_z,
                                        dir_x,
                                        dir_y,
                                        dir_z);
                                    kinetic_energy_eV = amrex::max(
                                        amrex::Real(0.0),
                                        positron_before_brems_eV - photon_energy_eV);
                                    coupling.RecordPositronBremsPhoton(particle_weight, photon_energy_eV);
                                    if (photon_energy_eV >= coupling.PhotonCutoffEv()) {
                                        photon_spawns.push_back(PhotonSpawn{
                                            x_particle,
                                            y_particle,
                                            z_particle,
                                            photon_dir_x,
                                            photon_dir_y,
                                            photon_dir_z,
                                            particle_weight,
                                            photon_energy_eV});
                                    } else {
                                        deposit_local_energy_as_ion_pairs(
                                            r_particle,
                                            z_particle,
                                            particle_weight,
                                            photon_energy_eV);
                                    }
                                }
                            }
                        }

                        if (kinetic_energy_eV > coupling.LowEnergyCutoffEv()) {
                            amrex::Real const annihilation_probability = bounded_probability_scaled(
                                ds_sub_m,
                                tables.PositronAnnihilationMeanFreePath(
                                    kinetic_energy_eV,
                                    positron_density_ratio),
                                m_config.debug_photon_feedback_rate_scale);
                            if (RreaRng::Uniform01(RreaRngKey{
                                    coupling.RngSeed(),
                                    rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    subcycle,
                                    static_cast<std::uint64_t>(RreaRngChannel::PositronAnnihilationEvent)})
                                < annihilation_probability) {
                                spawn_positron_annihilation(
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
                                    false,
                                    rng_particle_id,
                                    subcycle);
                                annihilated = true;
                                break;
                            }
                        }
                    }
                    coupling.RecordPositronTransport(particle_weight, total_loss_eV, false);
                    if (annihilated) {
                        particle_id.make_invalid();
                        invalidated_positrons = true;
                        continue;
                    }
                    if (kinetic_energy_eV < coupling.LowEnergyCutoffEv()) {
                        spawn_positron_annihilation(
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
                            subcycles);
                        coupling.RecordPositronTransport(particle_weight, kinetic_energy_eV, true);
                        particle_id.make_invalid();
                        invalidated_positrons = true;
                        continue;
                    }
                    // gs_elastic_upgrade_fix: Goudsmit-Saunderson hybrid for e+
                    // (charge-symmetric screened Rutherford, positron_gs tables).
                    amrex::Real const gs_lambda_el = tables.ElasticMeanFreePath(
                        true, kinetic_energy_eV, positron_density_ratio);
                    amrex::Real const gs_n =
                        (gs_lambda_el > amrex::Real(0.0)) ? (ds_m / gs_lambda_el) : amrex::Real(0.0);
                    std::uint64_t const sub_idx = (subcycles > 0) ? (subcycles - 1) : std::uint64_t(0);
                    auto gs_key = [&](RreaRngChannel ch, std::uint64_t idx) {
                        return RreaRngKey{coupling.RngSeed(), rng_particle_id,
                            static_cast<std::uint64_t>(std::max(step, 0)), idx,
                            static_cast<std::uint64_t>(ch)};
                    };
                    auto deflect = [&](amrex::Real cos_t, amrex::Real u_phi) {
                        amrex::Real nx, ny, nz;
                        sample_cone_direction(dir_x, dir_y, dir_z, cos_t, u_phi, nx, ny, nz);
                        dir_x = nx; dir_y = ny; dir_z = nz;
                    };
                    if (gs_n > amrex::Real(0.0)) {
                        if (gs_n < tables.GsFewCollisionThreshold()) {
                            int const K = poisson_sample_capped(gs_n,
                                RreaRng::Uniform01(gs_key(RreaRngChannel::PositronGsFewCount, sub_idx)),
                                static_cast<int>(std::ceil(amrex::Real(3.0) * tables.GsFewCollisionThreshold())));
                            for (int k = 0; k < K; ++k) {
                                std::uint64_t const kidx = (sub_idx << 6) + static_cast<std::uint64_t>(k + 1);
                                amrex::Real const cos_t = tables.SampleSingleElasticCosTheta(
                                    true, kinetic_energy_eV,
                                    RreaRng::Uniform01(gs_key(RreaRngChannel::PositronGsFewScatter, kidx)));
                                deflect(cos_t, RreaRng::Uniform01(gs_key(RreaRngChannel::PositronGsFewAzimuth, kidx)));
                            }
                        } else {
                            amrex::Real const cos_t = tables.SampleGsCosTheta(
                                true, kinetic_energy_eV, gs_n,
                                RreaRng::Uniform01(gs_key(RreaRngChannel::PositronGsAngle, sub_idx)));
                            deflect(cos_t, RreaRng::Uniform01(gs_key(RreaRngChannel::PositronGsAzimuth, sub_idx)));
                        }
                    }
                    amrex::Real const u_mag =
                        proper_velocity_from_kinetic_energy_ev(kinetic_energy_eV);
                    ux_data[ip] = static_cast<amrex::ParticleReal>(u_mag * dir_x);
                    uy_data[ip] = static_cast<amrex::ParticleReal>(u_mag * dir_y);
                    uz_data[ip] = static_cast<amrex::ParticleReal>(u_mag * dir_z);
                }
            }
            if (invalidated_positrons) {
                positrons.deleteInvalidParticles();
            }
#else
            amrex::Abort("RREA MC/PIC photon feedback currently requires WarpX RZ");
#endif
        }

        std::vector<amrex::Real> spawn_x;
        std::vector<amrex::Real> spawn_y;
        std::vector<amrex::Real> spawn_z;
        std::vector<amrex::Real> spawn_ux;
        std::vector<amrex::Real> spawn_uy;
        std::vector<amrex::Real> spawn_uz;
        std::vector<amrex::Real> spawn_weight;
        std::vector<amrex::Real> spawn_energy;
        spawn_x.reserve(secondary_spawns.size());
        spawn_y.reserve(secondary_spawns.size());
        spawn_z.reserve(secondary_spawns.size());
        spawn_ux.reserve(secondary_spawns.size());
        spawn_uy.reserve(secondary_spawns.size());
        spawn_uz.reserve(secondary_spawns.size());
        spawn_weight.reserve(secondary_spawns.size());
        spawn_energy.reserve(secondary_spawns.size());
        for (auto const& spawn : secondary_spawns) {
            spawn_x.push_back(spawn.x_m);
            spawn_y.push_back(spawn.y_m);
            spawn_z.push_back(spawn.z_m);
            spawn_ux.push_back(spawn.dir_x);
            spawn_uy.push_back(spawn.dir_y);
            spawn_uz.push_back(spawn.dir_z);
            spawn_weight.push_back(spawn.weight);
            spawn_energy.push_back(spawn.kinetic_energy_eV);
        }
        std::vector<amrex::Real> photon_x;
        std::vector<amrex::Real> photon_y;
        std::vector<amrex::Real> photon_z;
        std::vector<amrex::Real> photon_ux;
        std::vector<amrex::Real> photon_uy;
        std::vector<amrex::Real> photon_uz;
        std::vector<amrex::Real> photon_weight;
        std::vector<amrex::Real> photon_energy;
        photon_x.reserve(photon_spawns.size());
        photon_y.reserve(photon_spawns.size());
        photon_z.reserve(photon_spawns.size());
        photon_ux.reserve(photon_spawns.size());
        photon_uy.reserve(photon_spawns.size());
        photon_uz.reserve(photon_spawns.size());
        photon_weight.reserve(photon_spawns.size());
        photon_energy.reserve(photon_spawns.size());
        for (auto const& spawn : photon_spawns) {
            photon_x.push_back(spawn.x_m);
            photon_y.push_back(spawn.y_m);
            photon_z.push_back(spawn.z_m);
            photon_ux.push_back(spawn.dir_x);
            photon_uy.push_back(spawn.dir_y);
            photon_uz.push_back(spawn.dir_z);
            photon_weight.push_back(spawn.weight);
            photon_energy.push_back(spawn.energy_eV);
        }
        std::vector<amrex::Real> positron_x;
        std::vector<amrex::Real> positron_y;
        std::vector<amrex::Real> positron_z;
        std::vector<amrex::Real> positron_ux;
        std::vector<amrex::Real> positron_uy;
        std::vector<amrex::Real> positron_uz;
        std::vector<amrex::Real> positron_weight;
        std::vector<amrex::Real> positron_energy;
        positron_x.reserve(positron_spawns.size());
        positron_y.reserve(positron_spawns.size());
        positron_z.reserve(positron_spawns.size());
        positron_ux.reserve(positron_spawns.size());
        positron_uy.reserve(positron_spawns.size());
        positron_uz.reserve(positron_spawns.size());
        positron_weight.reserve(positron_spawns.size());
        positron_energy.reserve(positron_spawns.size());
        for (auto const& spawn : positron_spawns) {
            positron_x.push_back(spawn.x_m);
            positron_y.push_back(spawn.y_m);
            positron_z.push_back(spawn.z_m);
            positron_ux.push_back(spawn.dir_x);
            positron_uy.push_back(spawn.dir_y);
            positron_uz.push_back(spawn.dir_z);
            positron_weight.push_back(spawn.weight);
            positron_energy.push_back(spawn.kinetic_energy_eV);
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
            step);
        if (photon_feedback) {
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
                step);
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
                step);
        }
        coupling.RefreshNativeParticleCounts(warpx);
        return;
    }

    if (is_mode(mode, "above_cutoff", "above_cutoff_ionization")) {
        amrex::Real const secondary_energy = std::max(
            positive_or(m_config.secondary_energy_eV, coupling.LowEnergyCutoffEv() * amrex::Real(2.0)),
            coupling.LowEnergyCutoffEv() * amrex::Real(2.0));
        coupling.CreateKineticElectron(
            warpx,
            x,
            y,
            z,
            amrex::Real(0.0),
            amrex::Real(0.0),
            amrex::Real(1.0),
            weight,
            secondary_energy);
        coupling.AccumulateIonizationEvent(0, r, z, weight, secondary_energy, energy_loss);
        coupling.RecordTransportIonization(weight, energy_loss, false, true);
        return;
    }

    if (is_mode(mode, "below_cutoff", "below_cutoff_ionization")) {
        amrex::Real const secondary_energy = std::min(
            positive_or(m_config.secondary_energy_eV, coupling.LowEnergyCutoffEv() * amrex::Real(0.5)),
            coupling.LowEnergyCutoffEv() * amrex::Real(0.5));
        coupling.AccumulateIonizationEvent(0, r, z, weight, secondary_energy, energy_loss);
        coupling.RecordTransportIonization(weight, energy_loss, true, false);
        return;
    }

    if (is_mode(mode, "brems_photon_creation")) {
        amrex::Real const photon_energy =
            std::max(positive_or(m_config.photon_energy_eV, amrex::Real(2.0e5)), coupling.PhotonCutoffEv());
        coupling.CreatePhoton(
            warpx,
            x,
            y,
            z,
            amrex::Real(0.0),
            amrex::Real(0.0),
            amrex::Real(1.0),
            weight,
            photon_energy);
        coupling.RecordBremsPhoton(weight, photon_energy);
        return;
    }

    if (is_mode(mode, "compton_recoil_electron")) {
        amrex::Real const photon_energy =
            positive_or(m_config.photon_energy_eV, amrex::Real(1.0e6));
        amrex::Real const recoil_energy =
            std::max(coupling.LowEnergyCutoffEv() * amrex::Real(2.0), photon_energy * amrex::Real(0.25));
        coupling.CreateKineticElectron(
            warpx,
            x,
            y,
            z,
            amrex::Real(0.0),
            amrex::Real(0.0),
            amrex::Real(1.0),
            weight,
            recoil_energy);
        coupling.AccumulateIonizationEvent(0, r, z, weight, recoil_energy, recoil_energy);
        coupling.RecordComptonInteraction(weight, photon_energy, recoil_energy);
        coupling.RecordTransportIonization(weight, recoil_energy, false, true);
        return;
    }

    if (is_mode(mode, "compton_scattered_photon_survives")) {
        amrex::Real const photon_energy =
            std::max(positive_or(m_config.photon_energy_eV, amrex::Real(1.0e6)), coupling.PhotonCutoffEv());
        amrex::Real const recoil_energy =
            std::min(photon_energy * amrex::Real(0.25), photon_energy - coupling.PhotonCutoffEv());
        coupling.CreatePhoton(
            warpx,
            x,
            y,
            z,
            amrex::Real(0.0),
            amrex::Real(0.0),
            amrex::Real(1.0),
            weight,
            photon_energy - recoil_energy);
        coupling.RecordComptonInteraction(weight, photon_energy, recoil_energy);
        return;
    }

    if (is_mode(mode, "photoelectric_low_energy_deposit")) {
        amrex::Real const photon_energy =
            positive_or(m_config.photon_energy_eV, coupling.LowEnergyCutoffEv() * amrex::Real(0.8));
        amrex::Real const electron_energy =
            std::min(photon_energy, coupling.LowEnergyCutoffEv() * amrex::Real(0.5));
        coupling.AccumulateIonizationEvent(0, r, z, weight, electron_energy, photon_energy);
        coupling.RecordPhotoelectricInteraction(weight, photon_energy, electron_energy);
        coupling.RecordTransportIonization(weight, photon_energy, true, false);
        return;
    }

    if (is_mode(mode, "photoelectric_kinetic_electron")) {
        amrex::Real const photon_energy =
            std::max(positive_or(m_config.photon_energy_eV, amrex::Real(2.0e5)), coupling.LowEnergyCutoffEv() * amrex::Real(20.0));
        amrex::Real electron_energy = amrex::Real(0.0);
        auto const photo_state = tables.SamplePhotoelectricFinalState(photon_energy, amrex::Real(0.5));
        electron_energy = photo_state.photoelectron_energy_eV;
        electron_energy = std::min(photon_energy, std::max(amrex::Real(0.0), electron_energy));
        coupling.CreateKineticElectron(
            warpx,
            x,
            y,
            z,
            amrex::Real(0.0),
            amrex::Real(0.0),
            amrex::Real(1.0),
            weight,
            electron_energy);
        coupling.AccumulateIonizationEvent(0, r, z, weight, electron_energy, electron_energy);
        coupling.RecordPhotoelectricInteraction(weight, photon_energy, electron_energy);
        coupling.RecordTransportIonization(weight, photon_energy, false, true);
        return;
    }

    if (is_mode(mode, "pair_production_electron_positron")) {
        amrex::Real const photon_energy =
            std::max(positive_or(m_config.photon_energy_eV, amrex::Real(3.0e6)), amrex::Real(3.0e6));
        amrex::Real const available = photon_energy - amrex::Real(1.022e6);
        amrex::Real const electron_energy = amrex::Real(0.5) * available;
        amrex::Real const positron_energy = amrex::Real(0.5) * available;
        coupling.CreateKineticElectron(
            warpx,
            x,
            y,
            z,
            amrex::Real(0.0),
            amrex::Real(0.0),
            amrex::Real(1.0),
            weight,
            electron_energy);
        coupling.AccumulateIonizationEvent(0, r, z, weight, electron_energy, electron_energy);
        std::vector<amrex::Real> xs{x};
        std::vector<amrex::Real> ys{y};
        std::vector<amrex::Real> zs{z};
        std::vector<amrex::Real> uxs{amrex::Real(0.0)};
        std::vector<amrex::Real> uys{amrex::Real(0.0)};
        std::vector<amrex::Real> uzs{amrex::Real(1.0)};
        std::vector<amrex::Real> weights{weight};
        std::vector<amrex::Real> energies{positron_energy};
        coupling.CreateLocalKineticPositrons(warpx, xs, ys, zs, uxs, uys, uzs, weights, energies);
        coupling.RecordPairProduction(weight, photon_energy, electron_energy, positron_energy);
        coupling.RecordTransportIonization(weight, electron_energy, false, true);
        return;
    }

    if (is_mode(mode, "photon_below_cutoff_deposit")) {
        amrex::Real const photon_energy =
            std::min(positive_or(m_config.photon_energy_eV, coupling.PhotonCutoffEv() * amrex::Real(0.5)), coupling.PhotonCutoffEv() * amrex::Real(0.5));
        coupling.AccumulateIonizationEvent(
            0,
            r,
            z,
            weight,
            amrex::Real(0.5) * coupling.LowEnergyCutoffEv(),
            photon_energy);
        coupling.RecordPhotonInteraction(weight, photon_energy);
        coupling.RecordTransportIonization(weight, photon_energy, true, false);
        return;
    }

    if (is_mode(mode, "positron_transport_and_thermalization")) {
        std::vector<amrex::Real> xs{x};
        std::vector<amrex::Real> ys{y};
        std::vector<amrex::Real> zs{z};
        std::vector<amrex::Real> uxs{amrex::Real(0.0)};
        std::vector<amrex::Real> uys{amrex::Real(0.0)};
        std::vector<amrex::Real> uzs{amrex::Real(1.0)};
        std::vector<amrex::Real> weights{weight};
        std::vector<amrex::Real> energies{
            std::max(coupling.LowEnergyCutoffEv() * amrex::Real(2.0), primary_energy)};
        coupling.CreateLocalKineticPositrons(warpx, xs, ys, zs, uxs, uys, uzs, weights, energies);
        coupling.RecordPositronTransport(weight, energies.front(), true);
        return;
    }

    if (is_mode(mode, "bremsstrahlung", "photon_production")) {
        amrex::Real const brems_mfp =
            tables.BremsstrahlungMeanFreePath(primary_energy, density_ratio);
        amrex::ignore_unused(brems_mfp);
        amrex::Real const photon_energy =
            positive_or(m_config.photon_energy_eV, amrex::Real(1.0e5));
        coupling.CreatePhoton(
            warpx,
            x,
            y,
            z,
            amrex::Real(0.0),
            amrex::Real(0.0),
            amrex::Real(1.0),
            weight,
            photon_energy);
        coupling.RecordBremsPhoton(weight, photon_energy);
        return;
    }

    if (is_mode(mode, "photon_interaction", "photoelectric")) {
        amrex::Real const photon_energy =
            positive_or(m_config.photon_energy_eV, amrex::Real(1.0e5));
        amrex::Real const photon_mfp =
            tables.PhotonInteractionMeanFreePath(photon_energy, density_ratio);
        amrex::ignore_unused(photon_mfp);
        amrex::Real const secondary_energy =
            std::min(photon_energy, coupling.LowEnergyCutoffEv() * amrex::Real(0.5));
        coupling.AccumulateIonizationEvent(0, r, z, weight, secondary_energy, photon_energy);
        coupling.RecordPhotonInteraction(weight, photon_energy);
        coupling.RecordTransportIonization(weight, photon_energy, true, false);
        return;
    }

    amrex::Abort(
        "Unknown rrea.transport_test_mode. Expected none, above_cutoff, "
        "below_cutoff, bremsstrahlung, or photon_interaction.");
}

}  // namespace rrea::warpx
