#include "GourbinParticleInteraction.H"

#include "GourbinRng.H"
#include "GourbinWarpXCoupling.H"

#include "gourbin/GourbinDebugOptions.H"
#include "gourbin/GourbinInteractionTables.H"

#include "Particles/MultiParticleContainer.H"
#include "Particles/WarpXParticleContainer.H"
#include "WarpX.H"

#include <AMReX.H>
#include <AMReX_MFIter.H>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <string>
#include <utility>
#include <vector>

namespace gourbin::warpx {

namespace {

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

amrex::Real bounded_probability(amrex::Real length_m, amrex::Real mean_free_path_m)
{
    if (length_m <= amrex::Real(0.0) || mean_free_path_m <= amrex::Real(0.0)) {
        return amrex::Real(0.0);
    }
    amrex::Real const tau = length_m / mean_free_path_m;
    return amrex::min(amrex::Real(1.0), amrex::Real(1.0) - std::exp(-tau));
}

amrex::Real optical_depth(amrex::Real length_m, amrex::Real mean_free_path_m)
{
    if (length_m <= amrex::Real(0.0) || mean_free_path_m <= amrex::Real(0.0)) {
        return amrex::Real(0.0);
    }
    return length_m / mean_free_path_m;
}

std::uint64_t selected_subcycles(
    amrex::Real max_tau,
    GourbinParticleInteractionConfig const& config,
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
    amrex::Real positron_energy_eV)
{
    static constexpr amrex::Real electron_max_eV = 1.0e10;
    static constexpr amrex::Real photon_max_eV = 1.0e11;
    static constexpr amrex::Real positron_max_eV = 1.0e10;
    return amrex::max(
        electron_energy_eV / electron_max_eV,
        amrex::max(photon_energy_eV / photon_max_eV, positron_energy_eV / positron_max_eV));
}

void abort_if_strict_guard_failed(
    GourbinParticleInteractionConfig const& config,
    bool optical_depth_violation,
    amrex::Real table_guard_fraction)
{
    if (!config.strict_transport_guards) {
        return;
    }
    if (optical_depth_violation) {
        amrex::Abort("Gourbin strict transport guard: optical-depth subcycle cap exceeded");
    }
    if (table_guard_fraction >= config.table_energy_guard_fraction) {
        amrex::Abort("Gourbin strict transport guard: particle energy reached table guard band");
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
    return (gamma - amrex::Real(1.0)) * electron_rest_energy_eV;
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

void apply_transverse_kick(
    amrex::Real& dir_x,
    amrex::Real& dir_y,
    amrex::Real& dir_z,
    amrex::Real theta_x,
    amrex::Real theta_y)
{
    amrex::Real b1x, b1y, b1z, b2x, b2y, b2z;
    transverse_basis(dir_x, dir_y, dir_z, b1x, b1y, b1z, b2x, b2y, b2z);
    dir_x += theta_x * b1x + theta_y * b2x;
    dir_y += theta_x * b1y + theta_y * b2y;
    dir_z += theta_x * b1z + theta_y * b2z;
    normalize_direction(dir_x, dir_y, dir_z);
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

amrex::Real unit_cycle(amrex::Real u)
{
    u -= std::floor(u);
    return u < amrex::Real(0.0) ? u + amrex::Real(1.0) : u;
}

struct GourbinTransportDebugOptions {
    bool disable_hard_moller_secondaries = false;
    bool energy_ledger = false;
    int energy_ledger_step_interval = 1;
    int energy_ledger_particle_mod = 1000;
};

GourbinTransportDebugOptions const& transport_debug_options()
{
    static GourbinTransportDebugOptions const options = []() {
        GourbinTransportDebugOptions value;
        amrex::ParmParse pp("gourbin");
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
        << "GOURBIN_TRANSPORT_ENERGY_LEDGER,"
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

amrex::Real normal_from_uniforms(amrex::Real u1, amrex::Real u2)
{
    static constexpr amrex::Real two_pi = 6.283185307179586476925286766559;
    u1 = std::max(u1, amrex::Real(1.0e-16));
    return std::sqrt(amrex::Real(-2.0) * std::log(u1)) * std::cos(two_pi * u2);
}

struct TwoGammaAnnihilationFinalState {
    amrex::Real photon1_energy_eV = 510998.95;
    amrex::Real photon2_energy_eV = 510998.95;
    amrex::Real photon1_dir_x = 0.0;
    amrex::Real photon1_dir_y = 0.0;
    amrex::Real photon1_dir_z = 1.0;
    amrex::Real photon2_dir_x = 0.0;
    amrex::Real photon2_dir_y = 0.0;
    amrex::Real photon2_dir_z = -1.0;
};

TwoGammaAnnihilationFinalState sample_two_gamma_annihilation(
    amrex::Real positron_kinetic_energy_eV,
    amrex::Real dir_x,
    amrex::Real dir_y,
    amrex::Real dir_z,
    amrex::Real polar_u,
    amrex::Real azimuth_u)
{
    static constexpr amrex::Real me_c2_eV = 510998.95000;
    TwoGammaAnnihilationFinalState state;
    normalize_direction(dir_x, dir_y, dir_z);
    amrex::Real const gamma_p = amrex::Real(1.0)
        + amrex::max(positron_kinetic_energy_eV, amrex::Real(0.0)) / me_c2_eV;
    if (positron_kinetic_energy_eV <= amrex::Real(1.0e-6)) {
        state.photon1_energy_eV = me_c2_eV;
        state.photon2_energy_eV = me_c2_eV;
        amrex::Real const mu = amrex::Real(2.0) * std::max(amrex::Real(0.0), std::min(amrex::Real(1.0), polar_u))
            - amrex::Real(1.0);
        sample_cone_direction(
            dir_x,
            dir_y,
            dir_z,
            mu,
            azimuth_u,
            state.photon1_dir_x,
            state.photon1_dir_y,
            state.photon1_dir_z);
        state.photon2_dir_x = -state.photon1_dir_x;
        state.photon2_dir_y = -state.photon1_dir_y;
        state.photon2_dir_z = -state.photon1_dir_z;
        return state;
    }

    amrex::Real const beta_cm = std::sqrt(std::max(amrex::Real(0.0), gamma_p * gamma_p - amrex::Real(1.0)))
        / (gamma_p + amrex::Real(1.0));
    amrex::Real const gamma_cm = amrex::Real(1.0)
        / std::sqrt(std::max(amrex::Real(1.0e-30), amrex::Real(1.0) - beta_cm * beta_cm));
    amrex::Real const e_star = me_c2_eV * std::sqrt(amrex::Real(0.5) * (gamma_p + amrex::Real(1.0)));
    amrex::Real const mu_star = amrex::Real(2.0) * std::max(amrex::Real(0.0), std::min(amrex::Real(1.0), polar_u))
        - amrex::Real(1.0);
    amrex::Real const sin_star = std::sqrt(std::max(amrex::Real(0.0), amrex::Real(1.0) - mu_star * mu_star));
    state.photon1_energy_eV = gamma_cm * e_star * (amrex::Real(1.0) + beta_cm * mu_star);
    amrex::Real const total_lab_energy = (gamma_p + amrex::Real(1.0)) * me_c2_eV;
    state.photon2_energy_eV = std::max(amrex::Real(0.0), total_lab_energy - state.photon1_energy_eV);
    amrex::Real const p1_parallel = gamma_cm * e_star * (mu_star + beta_cm);
    amrex::Real const p2_parallel = gamma_cm * e_star * (-mu_star + beta_cm);
    amrex::Real const mu1 = std::max(
        amrex::Real(-1.0),
        std::min(amrex::Real(1.0), p1_parallel / std::max(state.photon1_energy_eV, amrex::Real(1.0e-30))));
    amrex::Real const mu2 = std::max(
        amrex::Real(-1.0),
        std::min(amrex::Real(1.0), p2_parallel / std::max(state.photon2_energy_eV, amrex::Real(1.0e-30))));
    amrex::ignore_unused(sin_star);
    sample_cone_direction(
        dir_x, dir_y, dir_z, mu1, azimuth_u,
        state.photon1_dir_x, state.photon1_dir_y, state.photon1_dir_z);
    sample_cone_direction(
        dir_x, dir_y, dir_z, mu2, azimuth_u + amrex::Real(0.5),
        state.photon2_dir_x, state.photon2_dir_y, state.photon2_dir_z);
    return state;
}

}  // namespace

GourbinParticleInteraction::GourbinParticleInteraction(
    GourbinParticleInteractionConfig config)
    : m_config(std::move(config))
{}

void GourbinParticleInteraction::Apply(
    WarpX& warpx,
    GourbinWarpXCoupling& coupling,
    gourbin::GourbinInteractionTables const& tables,
    int step,
    amrex::Real time_s,
    amrex::Real dt_s)
{
    amrex::ignore_unused(time_s);

    std::string const mode = lower_copy(m_config.test_mode);
    if (!tables.Loaded()) {
        amrex::Abort("Gourbin Milestone C transport requires loaded interaction tables");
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
    auto const rng_draw = GourbinRng::Uniform01(GourbinRngKey{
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
        bool const schema4_transport = tables.IsRreaMcPicV4FullTransport();
        bool const photon_feedback = tables.IsRreaMcPicV3PhotonFeedback() || schema4_transport;
        if (!tables.IsRreaMcPicV2() && !photon_feedback) {
            amrex::Abort(
                "Gourbin production transport requires schema_version=2 no-photon-feedback, "
                "schema_version=3 photon-feedback, or explicit schema_version=4 full-transport tables");
        }
        if (schema4_transport) {
            if (m_config.require_v4_final_physics && !tables.V4FinalProductionReady()) {
                amrex::Abort(
                    "Schema-4 Gourbin final physics requested, but the selected manifest is not final-production-ready");
            }
            if (tables.V4HasIncompleteFinalPhysics()) {
                amrex::Abort(
                    "Schema-4 Gourbin transport is fail-closed: pair/positron/scattering "
                    "runtime contracts are not all final-ready.");
            }
        }
        static constexpr amrex::Real c_light_m_s =
            amrex::Real(299792458.0);
        if (dt_s <= amrex::Real(0.0)) {
            return;
        }

        auto& electrons =
            warpx.GetPartContainer().GetParticleContainerFromName(coupling.ElectronSpeciesName());
        std::vector<KineticElectronSpawn> secondary_spawns;
        std::vector<PhotonSpawn> photon_spawns;
        std::vector<KineticPositronSpawn> positron_spawns;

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

            amrex::Real photon1_dir_x;
            amrex::Real photon1_dir_y;
            amrex::Real photon1_dir_z;
            amrex::Real photon2_dir_x;
            amrex::Real photon2_dir_y;
            amrex::Real photon2_dir_z;
            amrex::Real photon1_energy_eV = electron_rest_energy_eV;
            amrex::Real photon2_energy_eV = electron_rest_energy_eV;

            if (at_rest_or_below_cutoff || positron_kinetic_energy_eV <= amrex::Real(0.0)) {
                amrex::Real const cos_theta = amrex::Real(2.0)
                    * GourbinRng::Uniform01(GourbinRngKey{
                        coupling.RngSeed(),
                        rng_particle_id,
                        static_cast<std::uint64_t>(std::max(step, 0)),
                        interaction_index,
                        static_cast<std::uint64_t>(GourbinRngChannel::PositronAnnihilationPolar)})
                    - amrex::Real(1.0);
                sample_cone_direction(
                    axis_x,
                    axis_y,
                    axis_z,
                    cos_theta,
                    GourbinRng::Uniform01(GourbinRngKey{
                        coupling.RngSeed(),
                        rng_particle_id,
                        static_cast<std::uint64_t>(std::max(step, 0)),
                        interaction_index,
                        static_cast<std::uint64_t>(GourbinRngChannel::PositronAnnihilationAzimuth)}),
                    photon1_dir_x,
                    photon1_dir_y,
                    photon1_dir_z);
                photon2_dir_x = -photon1_dir_x;
                photon2_dir_y = -photon1_dir_y;
                photon2_dir_z = -photon1_dir_z;
            } else {
                // Two-gamma annihilation with a stationary target electron.
                // Given total four-momentum P=(2m+T, p*z_hat), choose one
                // photon direction and solve (P-k1*n1)^2=0 for k1.  This
                // conserves energy and momentum while keeping the RNG contract
                // compact and deterministic.
                amrex::Real const total_energy_eV = amrex::Real(2.0) * electron_rest_energy_eV
                    + positron_kinetic_energy_eV;
                amrex::Real const p_eV = std::sqrt(amrex::max(
                    amrex::Real(0.0),
                    positron_kinetic_energy_eV
                        * (positron_kinetic_energy_eV
                           + amrex::Real(2.0) * electron_rest_energy_eV)));
                amrex::Real const cos_theta = amrex::Real(2.0)
                    * GourbinRng::Uniform01(GourbinRngKey{
                        coupling.RngSeed(),
                        rng_particle_id,
                        static_cast<std::uint64_t>(std::max(step, 0)),
                        interaction_index,
                        static_cast<std::uint64_t>(GourbinRngChannel::PositronAnnihilationPolar)})
                    - amrex::Real(1.0);
                sample_cone_direction(
                    axis_x,
                    axis_y,
                    axis_z,
                    cos_theta,
                    GourbinRng::Uniform01(GourbinRngKey{
                        coupling.RngSeed(),
                        rng_particle_id,
                        static_cast<std::uint64_t>(std::max(step, 0)),
                        interaction_index,
                        static_cast<std::uint64_t>(GourbinRngChannel::PositronAnnihilationAzimuth)}),
                    photon1_dir_x,
                    photon1_dir_y,
                    photon1_dir_z);
                amrex::Real const invariant_e2 = total_energy_eV * total_energy_eV - p_eV * p_eV;
                amrex::Real const denom = amrex::max(
                    amrex::Real(1.0e-12),
                    amrex::Real(2.0) * (total_energy_eV - p_eV * cos_theta));
                photon1_energy_eV = invariant_e2 / denom;
                photon1_energy_eV = amrex::min(
                    amrex::max(photon1_energy_eV, amrex::Real(0.0)),
                    total_energy_eV);
                photon2_energy_eV = amrex::max(amrex::Real(0.0), total_energy_eV - photon1_energy_eV);
                if (photon2_energy_eV > amrex::Real(0.0)) {
                    photon2_dir_x = (p_eV * axis_x - photon1_energy_eV * photon1_dir_x)
                        / photon2_energy_eV;
                    photon2_dir_y = (p_eV * axis_y - photon1_energy_eV * photon1_dir_y)
                        / photon2_energy_eV;
                    photon2_dir_z = (p_eV * axis_z - photon1_energy_eV * photon1_dir_z)
                        / photon2_energy_eV;
                    normalize_direction(photon2_dir_x, photon2_dir_y, photon2_dir_z);
                } else {
                    photon2_dir_x = -photon1_dir_x;
                    photon2_dir_y = -photon1_dir_y;
                    photon2_dir_z = -photon1_dir_z;
                }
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
                amrex::Real const thermal_pair_weight = event_weight * positron_kinetic_energy_eV
                    / amrex::max(tables.WAirEvPerIonPair(), amrex::Real(1.0));
                if (thermal_pair_weight > amrex::Real(0.0)) {
                    coupling.AccumulateIonizationEvent(
                        0,
                        r_m,
                        z_source_m,
                        thermal_pair_weight,
                        amrex::Real(0.0),
                        positron_kinetic_energy_eV);
                    coupling.RecordTransportIonization(
                        thermal_pair_weight,
                        positron_kinetic_energy_eV,
                        true,
                        false);
                }
            }
            if (local_deposit_energy_eV > amrex::Real(0.0)) {
                amrex::Real const annihilation_pair_weight = event_weight * local_deposit_energy_eV
                    / amrex::max(tables.WAirEvPerIonPair(), amrex::Real(1.0));
                if (annihilation_pair_weight > amrex::Real(0.0)) {
                    coupling.AccumulateIonizationEvent(
                        0,
                        r_m,
                        z_source_m,
                        annihilation_pair_weight,
                        amrex::Real(0.0),
                        local_deposit_energy_eV);
                    coupling.RecordTransportIonization(
                        annihilation_pair_weight,
                        local_deposit_energy_eV,
                        true,
                        false);
                }
            }

            // The target electron annihilated by the positron is removed from a
            // neutral air molecule/atom, leaving one local positive ion.  Do
            // not create a low-energy electron source for that annihilated target electron.
            coupling.AccumulatePositiveIonSourceOnly(
                0,
                r_m,
                z_source_m,
                event_weight,
                local_deposit_energy_eV);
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
                    coupling.AccumulateLowEnergyElectron(
                        0,
                        r_particle,
                        z_particle,
                        particle_weight,
                        kinetic_energy_eV);
                    particle_id.make_invalid();
                    invalidated_particles = true;
                    continue;
                }

                GourbinFieldSample const field =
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
                amrex::Real const initial_brems_tau =
                    photon_feedback && kinetic_energy_eV > coupling.PhotonCutoffEv()
                    ? optical_depth(
                        ds_m,
                        tables.ElectronBremsstrahlungMeanFreePath(
                            kinetic_energy_eV,
                            particle_density_ratio))
                    : amrex::Real(0.0);
                bool optical_depth_cap_violation = false;
                std::uint64_t const subcycles = selected_subcycles(
                    amrex::max(initial_hard_tau, initial_brems_tau),
                    m_config,
                    optical_depth_cap_violation);
                amrex::Real const ds_sub_m =
                    ds_m / static_cast<amrex::Real>(std::max<std::uint64_t>(subcycles, 1));
                amrex::Real const table_guard_fraction =
                    v3_table_guard_fraction(kinetic_energy_eV, amrex::Real(0.0), amrex::Real(0.0));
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
                amrex::Real const restricted_collision_loss_eV_per_m =
                    amrex::max(
                        amrex::Real(0.0),
                        collision_loss_eV_per_m - explicit_hard_moller_loss_subtracted_eV_per_m);

                // The hard-Moller channel is explicit below.  Restrict whichever
                // continuous drag table is active before applying it to the parent;
                // otherwise a no-photon-feedback run loses the above-threshold
                // Moller transfer once through effective drag and again when the
                // sampled secondary is removed from the parent.
                amrex::Real const effective_drag_eV_per_m =
                    photon_feedback
                    ? restricted_collision_loss_eV_per_m
                    : amrex::max(
                        amrex::Real(0.0),
                        tables.ElectronEffectiveDrag(kinetic_energy_eV, particle_density_ratio)
                            - explicit_hard_moller_loss_subtracted_eV_per_m);
                amrex::Real const field_work_eV = e_parallel_v_per_m * ds_m;
                amrex::Real const available_loss_eV =
                    amrex::max(kinetic_energy_eV + amrex::max(field_work_eV, amrex::Real(0.0)),
                               amrex::Real(0.0));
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
                    coupling.AccumulateIonizationEvent(
                        0,
                        r_particle,
                        z_particle,
                        low_pair_weight,
                        amrex::Real(0.5) * coupling.LowEnergyCutoffEv(),
                        collision_loss_eV);
                    coupling.RecordTransportIonization(
                        low_pair_weight,
                        collision_loss_eV,
                        true,
                        false);
                }

                kinetic_energy_eV = amrex::max(
                    amrex::Real(0.0),
                    kinetic_energy_eV + field_work_eV - drag_loss_eV);
                amrex::Real const kinetic_energy_after_continuous_eV = kinetic_energy_eV;

                amrex::Long const signed_particle_id =
                    static_cast<amrex::Long>(particle_id);
                std::uint64_t const rng_particle_id =
                    static_cast<std::uint64_t>(std::llabs(signed_particle_id));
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
                    amrex::Real const hard_draw = GourbinRng::Uniform01(GourbinRngKey{
                        coupling.RngSeed(),
                        rng_particle_id,
                        static_cast<std::uint64_t>(std::max(step, 0)),
                        subcycle,
                        static_cast<std::uint64_t>(GourbinRngChannel::ElectronHardMollerEvent)});
                    if (hard_draw < hard_probability) {
                        amrex::Real const primary_before_moller_eV = kinetic_energy_eV;
                        amrex::Real secondary_energy_eV =
                            tables.SampleMollerSecondaryEnergy(
                                primary_before_moller_eV,
                                GourbinRng::Uniform01(GourbinRngKey{
                                    coupling.RngSeed(),
                                    rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    subcycle,
                                    static_cast<std::uint64_t>(GourbinRngChannel::ElectronHardMollerEnergy)}));
                        auto const& sensitivity = gourbin::DebugTransportSensitivityOptions();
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
                            GourbinRng::Uniform01(GourbinRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                subcycle,
                                static_cast<std::uint64_t>(GourbinRngChannel::ElectronHardMollerAzimuth)}),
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
                    amrex::Real const brems_probability = bounded_probability(ds_sub_m, brems_mfp);
                    amrex::Real const brems_draw = GourbinRng::Uniform01(GourbinRngKey{
                        coupling.RngSeed(),
                        rng_particle_id,
                        static_cast<std::uint64_t>(std::max(step, 0)),
                        subcycle,
                        static_cast<std::uint64_t>(GourbinRngChannel::BremsEvent)});
                    if (brems_draw < brems_probability) {
                        amrex::Real const electron_energy_before_brems_eV = kinetic_energy_eV;
                        amrex::Real photon_energy_eV =
                            tables.SampleBremsstrahlungPhotonEnergy(
                                electron_energy_before_brems_eV,
                                GourbinRng::Uniform01(GourbinRngKey{
                                    coupling.RngSeed(),
                                    rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    subcycle,
                                    static_cast<std::uint64_t>(GourbinRngChannel::BremsPhotonEnergy)}));
                        photon_energy_eV = amrex::min(
                            photon_energy_eV,
                            amrex::Real(0.90) * electron_energy_before_brems_eV);
                        amrex::Real const cos_theta =
                            tables.SampleBremsstrahlungCosTheta(
                                electron_energy_before_brems_eV,
                                GourbinRng::Uniform01(GourbinRngKey{
                                    coupling.RngSeed(),
                                    rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    subcycle,
                                    static_cast<std::uint64_t>(GourbinRngChannel::BremsPhotonAngle)}));
                        amrex::Real photon_dir_x;
                        amrex::Real photon_dir_y;
                        amrex::Real photon_dir_z;
                        sample_cone_direction(
                            dir_x,
                            dir_y,
                            dir_z,
                            cos_theta,
                            GourbinRng::Uniform01(GourbinRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                subcycle,
                                static_cast<std::uint64_t>(GourbinRngChannel::BremsPhotonAzimuth)}),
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
                            coupling.AccumulateIonizationEvent(
                                0,
                                r_particle,
                                z_particle,
                                particle_weight,
                                amrex::Real(0.5) * coupling.LowEnergyCutoffEv(),
                                photon_energy_eV);
                            coupling.RecordTransportIonization(
                                particle_weight,
                                photon_energy_eV,
                                true,
                                false);
                        }
                    }
                }

                if (kinetic_energy_eV >= coupling.LowEnergyCutoffEv()) {
                    amrex::Real const theta_rms =
                        tables.ElectronMultipleScatteringThetaRms(
                            kinetic_energy_eV,
                            ds_m,
                            particle_density_ratio);
                    if (schema4_transport) {
                        amrex::Real const tail_probability = bounded_probability(
                            ds_m,
                            tables.ElectronWentzelLargeAngleMeanFreePath(
                                kinetic_energy_eV,
                                particle_density_ratio));
                        amrex::Real const tail_draw = GourbinRng::Uniform01(GourbinRngKey{
                            coupling.RngSeed(),
                            rng_particle_id,
                            static_cast<std::uint64_t>(std::max(step, 0)),
                            0,
                            static_cast<std::uint64_t>(GourbinRngChannel::ElectronWentzelTailEvent)});
                        if (tail_draw < tail_probability) {
                            amrex::Real const cos_tail = tables.SampleWentzelLargeAngleCosTheta(
                                kinetic_energy_eV,
                                GourbinRng::Uniform01(GourbinRngKey{
                                    coupling.RngSeed(),
                                    rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    0,
                                    static_cast<std::uint64_t>(GourbinRngChannel::ElectronWentzelTailAngle)}));
                            sample_cone_direction(
                                dir_x,
                                dir_y,
                                dir_z,
                                cos_tail,
                                GourbinRng::Uniform01(GourbinRngKey{
                                    coupling.RngSeed(),
                                    rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    0,
                                    static_cast<std::uint64_t>(GourbinRngChannel::ElectronWentzelTailAzimuth)}),
                                dir_x,
                                dir_y,
                                dir_z);
                        }
                    }
                    amrex::Real const scatter_angle =
                        theta_rms * normal_from_uniforms(
                            GourbinRng::Uniform01(GourbinRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                0,
                                static_cast<std::uint64_t>(
                                    GourbinRngChannel::ElectronScatterU1)}),
                            GourbinRng::Uniform01(GourbinRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                0,
                                static_cast<std::uint64_t>(
                                    GourbinRngChannel::ElectronScatterU2)}));
                    amrex::Real const scatter_angle_y =
                        theta_rms * normal_from_uniforms(
                            GourbinRng::Uniform01(GourbinRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                0,
                                static_cast<std::uint64_t>(GourbinRngChannel::ElectronScatterU3)}),
                            GourbinRng::Uniform01(GourbinRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                0,
                                static_cast<std::uint64_t>(GourbinRngChannel::ElectronScatterU4)}));
                    apply_transverse_kick(dir_x, dir_y, dir_z, scatter_angle, scatter_angle_y);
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
                bool const v3_like_runaway_gate_failed =
                    !schema4_transport && e_parallel_final_v_per_m <= threshold_v_per_m;
                bool const schema4_low_energy_nonrunaway =
                    schema4_transport
                    && hard_moller_threshold_eV > amrex::Real(0.0)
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
                bool const legacy_v3_runaway_gate_failed =
                    v3_like_runaway_gate_failed
                    && !(hard_moller_discrete_enabled
                         && hard_moller_threshold_eV > amrex::Real(0.0));
                bool const corrected_moller_low_energy_nonrunaway =
                    !schema4_transport
                    && hard_moller_discrete_enabled
                    && hard_moller_threshold_eV > amrex::Real(0.0)
                    && kinetic_energy_eV <= hard_moller_threshold_eV
                    && e_parallel_final_v_per_m <= threshold_v_per_m;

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
                    || legacy_v3_runaway_gate_failed
                    || corrected_moller_low_energy_nonrunaway
                    || schema4_low_energy_nonrunaway) {
                    coupling.AccumulateLowEnergyElectron(
                        0,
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
        amrex::Abort("Gourbin RREA MC/PIC v2 production transport currently requires WarpX RZ");
#endif
        if (invalidated_particles) {
            electrons.deleteInvalidParticles();
        }

        if (photon_feedback) {
#if defined(WARPX_DIM_RZ)
            auto& photons =
                warpx.GetPartContainer().GetParticleContainerFromName(coupling.PhotonSpeciesName());
            bool invalidated_photons = false;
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
                    amrex::Real const r_particle = r_data[ip];
                    amrex::Real const z_particle = z_data[ip];
                    amrex::Real const photon_density_ratio =
                        positive_or(coupling.TransportDensityRatioAtZ(z_particle), density_ratio);
                    amrex::Real const theta_particle = theta_data[ip];
                    amrex::Real const x_particle = r_particle * std::cos(theta_particle);
                    amrex::Real const y_particle = r_particle * std::sin(theta_particle);

                    if (particle_weight <= amrex::Real(0.0)
                        || photon_energy_eV < coupling.PhotonCutoffEv()) {
                        coupling.AccumulateIonizationEvent(
                            0,
                            r_particle,
                            z_particle,
                            amrex::max(particle_weight, amrex::Real(0.0)),
                            amrex::Real(0.5) * coupling.LowEnergyCutoffEv(),
                            photon_energy_eV);
                        particle_id.make_invalid();
                        invalidated_photons = true;
                        continue;
                    }

                    amrex::Long const signed_particle_id =
                        static_cast<amrex::Long>(particle_id);
                    std::uint64_t const rng_particle_id =
                        static_cast<std::uint64_t>(std::llabs(signed_particle_id));
                    amrex::Real const ds_m = c_light_m_s * dt_s;
                    amrex::Real const photon_mfp =
                        tables.PhotonFeedbackMeanFreePath(
                            photon_energy_eV,
                            photon_density_ratio);
                    amrex::Real const photon_tau = optical_depth(ds_m, photon_mfp);
                    bool optical_depth_cap_violation = false;
                    std::uint64_t const subcycles =
                        selected_subcycles(photon_tau, m_config, optical_depth_cap_violation);
                    amrex::Real const ds_sub_m =
                        ds_m / static_cast<amrex::Real>(std::max<std::uint64_t>(subcycles, 1));
                    amrex::Real const table_guard_fraction =
                        v3_table_guard_fraction(amrex::Real(0.0), photon_energy_eV, amrex::Real(0.0));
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
                            bounded_probability(ds_sub_m, photon_mfp);
                        amrex::Real const interact_draw = GourbinRng::Uniform01(GourbinRngKey{
                            coupling.RngSeed(),
                            rng_particle_id,
                            static_cast<std::uint64_t>(std::max(step, 0)),
                            subcycle,
                            static_cast<std::uint64_t>(GourbinRngChannel::PhotonInteraction)});
                        if (interact_draw < photon_probability) {
                            photon_interacts = true;
                            selected_subcycle = subcycle;
                            break;
                        }
                    }
                    if (!photon_interacts) {
                        continue;
                    }
                    GourbinPhotonChannel const channel =
                        tables.SamplePhotonChannel(
                            photon_energy_eV,
                                GourbinRng::Uniform01(GourbinRngKey{
                                    coupling.RngSeed(),
                                    rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    selected_subcycle,
                                    static_cast<std::uint64_t>(GourbinRngChannel::PhotonChannel)}));

                    if (channel == GourbinPhotonChannel::Compton) {
                        if (schema4_transport) {
                            auto const state = tables.SampleComptonKleinNishinaFinalState(
                                photon_energy_eV,
                                GourbinRng::Uniform01(GourbinRngKey{
                                    coupling.RngSeed(),
                                    rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    selected_subcycle,
                                    static_cast<std::uint64_t>(GourbinRngChannel::ComptonRecoil)}),
                                GourbinRng::Uniform01(GourbinRngKey{
                                    coupling.RngSeed(),
                                    rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    selected_subcycle,
                                    static_cast<std::uint64_t>(GourbinRngChannel::ComptonScatter)}));
                            amrex::Real new_dir_x;
                            amrex::Real new_dir_y;
                            amrex::Real new_dir_z;
                            sample_cone_direction(
                                dir_x,
                                dir_y,
                                dir_z,
                                state.cos_theta,
                                GourbinRng::Uniform01(GourbinRngKey{
                                    coupling.RngSeed(),
                                    rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    selected_subcycle,
                                    static_cast<std::uint64_t>(GourbinRngChannel::ComptonScatterAzimuth)}),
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
                            if (state.recoil_electron_energy_eV >= coupling.LowEnergyCutoffEv()) {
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
                                coupling.AccumulateIonizationEvent(
                                    0,
                                    r_particle,
                                    z_particle,
                                    particle_weight,
                                    state.recoil_electron_energy_eV,
                                    state.recoil_electron_energy_eV);
                            }
                            coupling.RecordComptonInteraction(
                                particle_weight,
                                photon_energy_eV,
                                state.recoil_electron_energy_eV);
                            photon_energy_eV = state.scattered_photon_energy_eV;
                            if (photon_energy_eV >= coupling.PhotonCutoffEv()) {
                                ux_data[ip] = static_cast<amrex::ParticleReal>(photon_energy_eV * new_dir_x);
                                uy_data[ip] = static_cast<amrex::ParticleReal>(photon_energy_eV * new_dir_y);
                                uz_data[ip] = static_cast<amrex::ParticleReal>(photon_energy_eV * new_dir_z);
                            } else {
                                particle_id.make_invalid();
                                invalidated_photons = true;
                            }
                        } else {
                            amrex::Real recoil_energy_eV =
                                tables.SampleComptonRecoilEnergy(
                                    photon_energy_eV,
                                    GourbinRng::Uniform01(GourbinRngKey{
                                        coupling.RngSeed(),
                                        rng_particle_id,
                                        static_cast<std::uint64_t>(std::max(step, 0)),
                                        selected_subcycle,
                                        static_cast<std::uint64_t>(GourbinRngChannel::ComptonRecoil)}));
                            recoil_energy_eV =
                                amrex::min(recoil_energy_eV, amrex::Real(0.95) * photon_energy_eV);
                            if (recoil_energy_eV >= coupling.LowEnergyCutoffEv()) {
                                secondary_spawns.push_back(KineticElectronSpawn{
                                    x_particle,
                                    y_particle,
                                    z_particle,
                                    dir_x,
                                    dir_y,
                                    dir_z,
                                    particle_weight,
                                    recoil_energy_eV});
                                coupling.AccumulateIonizationEvent(
                                    0,
                                    r_particle,
                                    z_particle,
                                    particle_weight,
                                    recoil_energy_eV,
                                    recoil_energy_eV);
                            } else {
                                coupling.AccumulateIonizationEvent(
                                    0,
                                    r_particle,
                                    z_particle,
                                    particle_weight,
                                    recoil_energy_eV,
                                    recoil_energy_eV);
                            }
                            coupling.RecordComptonInteraction(
                                particle_weight,
                                photon_energy_eV,
                                recoil_energy_eV);
                            photon_energy_eV = amrex::max(
                                amrex::Real(0.0),
                                photon_energy_eV - recoil_energy_eV);
                            if (photon_energy_eV >= coupling.PhotonCutoffEv()) {
                                amrex::Real const cos_theta =
                                    tables.SampleComptonScatterCosTheta(
                                        photon_energy_eV + recoil_energy_eV,
                                        GourbinRng::Uniform01(GourbinRngKey{
                                            coupling.RngSeed(),
                                            rng_particle_id,
                                            static_cast<std::uint64_t>(std::max(step, 0)),
                                            selected_subcycle,
                                            static_cast<std::uint64_t>(GourbinRngChannel::ComptonScatter)}));
                                amrex::Real new_dir_x;
                                amrex::Real new_dir_y;
                                amrex::Real new_dir_z;
                                sample_cone_direction(
                                    dir_x,
                                    dir_y,
                                    dir_z,
                                    cos_theta,
                                    GourbinRng::Uniform01(GourbinRngKey{
                                        coupling.RngSeed(),
                                        rng_particle_id,
                                        static_cast<std::uint64_t>(std::max(step, 0)),
                                        selected_subcycle,
                                        static_cast<std::uint64_t>(GourbinRngChannel::ComptonScatterAzimuth)}),
                                    new_dir_x,
                                    new_dir_y,
                                    new_dir_z);
                                ux_data[ip] = static_cast<amrex::ParticleReal>(photon_energy_eV * new_dir_x);
                                uy_data[ip] = static_cast<amrex::ParticleReal>(photon_energy_eV * new_dir_y);
                                uz_data[ip] = static_cast<amrex::ParticleReal>(photon_energy_eV * new_dir_z);
                            } else {
                                particle_id.make_invalid();
                                invalidated_photons = true;
                            }
                        }
                    } else if (channel == GourbinPhotonChannel::Photoelectric) {
                        GourbinPhotoelectricFinalState photo_state;
                        if (schema4_transport) {
                            photo_state = tables.SamplePhotoelectricFinalState(
                                photon_energy_eV,
                                GourbinRng::Uniform01(GourbinRngKey{
                                    coupling.RngSeed(),
                                    rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    selected_subcycle,
                                    static_cast<std::uint64_t>(GourbinRngChannel::Photoelectric)}));
                        } else {
                            photo_state.photoelectron_energy_eV =
                                tables.PhotoelectricElectronEnergy(photon_energy_eV);
                            photo_state.binding_energy_eV = std::max(
                                amrex::Real(0.0),
                                photon_energy_eV - photo_state.photoelectron_energy_eV);
                            photo_state.relaxation_energy_eV = photo_state.binding_energy_eV;
                        }
                        amrex::Real const electron_energy_eV =
                            std::min(photo_state.photoelectron_energy_eV, photon_energy_eV);
                        if (electron_energy_eV >= coupling.LowEnergyCutoffEv()) {
                            amrex::Real electron_dir_x = dir_x;
                            amrex::Real electron_dir_y = dir_y;
                            amrex::Real electron_dir_z = dir_z;
                            if (schema4_transport) {
                                sample_cone_direction(
                                    dir_x,
                                    dir_y,
                                    dir_z,
                                    amrex::Real(2.0) * GourbinRng::Uniform01(GourbinRngKey{
                                        coupling.RngSeed(),
                                        rng_particle_id,
                                        static_cast<std::uint64_t>(std::max(step, 0)),
                                        selected_subcycle,
                                        static_cast<std::uint64_t>(GourbinRngChannel::PhotoelectricAngle)})
                                        - amrex::Real(1.0),
                                    GourbinRng::Uniform01(GourbinRngKey{
                                        coupling.RngSeed(),
                                        rng_particle_id,
                                        static_cast<std::uint64_t>(std::max(step, 0)),
                                        selected_subcycle,
                                        static_cast<std::uint64_t>(GourbinRngChannel::PhotoelectricAzimuth)}),
                                    electron_dir_x,
                                    electron_dir_y,
                                    electron_dir_z);
                            }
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
                            coupling.AccumulateIonizationEvent(
                                0,
                                r_particle,
                                z_particle,
                                particle_weight,
                                electron_energy_eV,
                                electron_energy_eV);
                        }
                        if (schema4_transport && photo_state.relaxation_energy_eV > amrex::Real(0.0)) {
                            amrex::Real const relaxation_pair_weight =
                                particle_weight * photo_state.relaxation_energy_eV
                                / amrex::max(tables.WAirEvPerIonPair(), amrex::Real(1.0));
                            if (relaxation_pair_weight > amrex::Real(0.0)) {
                                coupling.AccumulateIonizationEvent(
                                    0,
                                    r_particle,
                                    z_particle,
                                    relaxation_pair_weight,
                                    amrex::Real(0.0),
                                    tables.WAirEvPerIonPair());
                            }
                        }
                        coupling.RecordPhotoelectricInteraction(
                            particle_weight,
                            photon_energy_eV,
                            electron_energy_eV);
                        particle_id.make_invalid();
                        invalidated_photons = true;
                    } else if (channel == GourbinPhotonChannel::PairProduction
                               || channel == GourbinPhotonChannel::PairNuclear
                               || channel == GourbinPhotonChannel::PairTriplet) {
                        if (schema4_transport) {
                            auto const pair_state = tables.SamplePairFinalState(
                                photon_energy_eV,
                                channel,
                                GourbinRng::Uniform01(GourbinRngKey{
                                    coupling.RngSeed(),
                                    rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    selected_subcycle,
                                    static_cast<std::uint64_t>(GourbinRngChannel::PairInvariant)}),
                                GourbinRng::Uniform01(GourbinRngKey{
                                    coupling.RngSeed(),
                                    rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    selected_subcycle,
                                    static_cast<std::uint64_t>(GourbinRngChannel::PairAngle)}),
                                GourbinRng::Uniform01(GourbinRngKey{
                                    coupling.RngSeed(),
                                    rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    selected_subcycle,
                                    static_cast<std::uint64_t>(GourbinRngChannel::PairAzimuth)}),
                                GourbinRng::Uniform01(GourbinRngKey{
                                    coupling.RngSeed(),
                                    rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    selected_subcycle,
                                    static_cast<std::uint64_t>(GourbinRngChannel::PairLeptonPolar)}),
                                GourbinRng::Uniform01(GourbinRngKey{
                                    coupling.RngSeed(),
                                    rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    selected_subcycle,
                                    static_cast<std::uint64_t>(GourbinRngChannel::PairLeptonAzimuth)}));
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
                                coupling.AccumulateLowEnergyElectron(
                                    0,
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
                                coupling.AccumulateIonizationEvent(
                                    0,
                                    r_particle,
                                    z_particle,
                                    particle_weight,
                                    pair_state.recoil_electron_energy_eV,
                                    pair_state.recoil_electron_energy_eV);
                            }
                            if (pair_state.local_deposit_energy_eV > amrex::Real(0.0)) {
                                amrex::Real const pair_local_pair_weight = particle_weight
                                    * pair_state.local_deposit_energy_eV
                                    / amrex::max(tables.WAirEvPerIonPair(), amrex::Real(1.0));
                                if (pair_local_pair_weight > amrex::Real(0.0)) {
                                    coupling.AccumulateIonizationEvent(
                                        0,
                                        r_particle,
                                        z_particle,
                                        pair_local_pair_weight,
                                        amrex::Real(0.0),
                                        tables.WAirEvPerIonPair());
                                }
                            }
                            coupling.RecordPairProduction(
                                particle_weight,
                                photon_energy_eV,
                                pair_state.electron_energy_eV,
                                pair_state.positron_energy_eV,
                                pair_state.recoil_electron_energy_eV,
                                pair_state.local_deposit_energy_eV,
                                pair_state.channel == GourbinPhotonChannel::PairTriplet);
                            particle_id.make_invalid();
                            invalidated_photons = true;
                        } else {
                            if (photon_energy_eV < amrex::Real(1.022e6)) {
                                coupling.RecordPhotonInteraction(particle_weight, photon_energy_eV);
                                continue;
                            }
                            amrex::Real const available_pair_energy =
                                amrex::max(amrex::Real(0.0), photon_energy_eV - amrex::Real(1.022e6));
                            amrex::Real const share =
                                tables.SamplePairElectronShare(
                                    photon_energy_eV,
                                    GourbinRng::Uniform01(GourbinRngKey{
                                        coupling.RngSeed(),
                                        rng_particle_id,
                                        static_cast<std::uint64_t>(std::max(step, 0)),
                                        selected_subcycle,
                                        static_cast<std::uint64_t>(GourbinRngChannel::PairShare)}));
                            amrex::Real const electron_energy_eV = available_pair_energy * share;
                            amrex::Real const positron_energy_eV =
                                amrex::max(amrex::Real(0.0), available_pair_energy - electron_energy_eV);
                            amrex::Real const cos_theta =
                                tables.SamplePairCosTheta(
                                    photon_energy_eV,
                                    GourbinRng::Uniform01(GourbinRngKey{
                                        coupling.RngSeed(),
                                        rng_particle_id,
                                        static_cast<std::uint64_t>(std::max(step, 0)),
                                        selected_subcycle,
                                        static_cast<std::uint64_t>(GourbinRngChannel::PairAngle)}));
                            amrex::Real electron_dir_x;
                            amrex::Real electron_dir_y;
                            amrex::Real electron_dir_z;
                            sample_cone_direction(
                                dir_x,
                                dir_y,
                                dir_z,
                                cos_theta,
                                GourbinRng::Uniform01(GourbinRngKey{
                                    coupling.RngSeed(),
                                    rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    selected_subcycle,
                                    static_cast<std::uint64_t>(GourbinRngChannel::PairAzimuth)}),
                                electron_dir_x,
                                electron_dir_y,
                                electron_dir_z);
                            if (electron_energy_eV >= coupling.LowEnergyCutoffEv()) {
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
                                coupling.AccumulateIonizationEvent(
                                    0,
                                    r_particle,
                                    z_particle,
                                    particle_weight,
                                    electron_energy_eV,
                                    electron_energy_eV);
                            }
                            if (positron_energy_eV >= coupling.LowEnergyCutoffEv()) {
                                positron_spawns.push_back(KineticPositronSpawn{
                                    x_particle,
                                    y_particle,
                                    z_particle,
                                    -electron_dir_x,
                                    -electron_dir_y,
                                    electron_dir_z,
                                    particle_weight,
                                    positron_energy_eV});
                            } else {
                                coupling.RecordPositronTransport(
                                    particle_weight,
                                    positron_energy_eV,
                                    true);
                            }
                            coupling.RecordPairProduction(
                                particle_weight,
                                photon_energy_eV,
                                electron_energy_eV,
                                positron_energy_eV);
                            particle_id.make_invalid();
                            invalidated_photons = true;
                        }
                    }
                }
            }
            if (invalidated_photons) {
                photons.deleteInvalidParticles();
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
                    amrex::Long const signed_particle_id =
                        static_cast<amrex::Long>(particle_id);
                    std::uint64_t const rng_particle_id =
                        static_cast<std::uint64_t>(std::llabs(signed_particle_id));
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
                    if (schema4_transport) {
                        positron_tau = amrex::max(
                            optical_depth(
                                ds_m,
                                tables.PositronHardBhabhaMeanFreePath(
                                    kinetic_energy_eV,
                                    positron_density_ratio)),
                            amrex::max(
                                optical_depth(
                                    ds_m,
                                    tables.PositronBremsstrahlungMeanFreePath(
                                        kinetic_energy_eV,
                                        positron_density_ratio)),
                                optical_depth(
                                    ds_m,
                                    tables.PositronAnnihilationMeanFreePath(
                                        kinetic_energy_eV,
                                        positron_density_ratio))));
                    } else {
                        positron_tau = optical_depth(
                            ds_m,
                            tables.PositronElasticTransportMeanFreePath(
                                kinetic_energy_eV,
                                positron_density_ratio));
                    }
                    bool optical_depth_cap_violation = false;
                    std::uint64_t const subcycles =
                        selected_subcycles(positron_tau, m_config, optical_depth_cap_violation);
                    amrex::Real const ds_sub_m =
                        ds_m / static_cast<amrex::Real>(std::max<std::uint64_t>(subcycles, 1));
                    amrex::Real const table_guard_fraction =
                        v3_table_guard_fraction(amrex::Real(0.0), amrex::Real(0.0), kinetic_energy_eV);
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
                        amrex::Real const continuous_loss_eV =
                            amrex::min(
                                tables.PositronEffectiveDrag(
                                    kinetic_energy_eV,
                                    positron_density_ratio) * ds_sub_m,
                                kinetic_energy_eV);
                        total_loss_eV += continuous_loss_eV;
                        kinetic_energy_eV =
                            amrex::max(amrex::Real(0.0), kinetic_energy_eV - continuous_loss_eV);
                        if (schema4_transport && continuous_loss_eV > amrex::Real(0.0)) {
                            amrex::Real const pair_weight = particle_weight * continuous_loss_eV
                                / amrex::max(tables.WAirEvPerIonPair(), amrex::Real(1.0));
                            coupling.AccumulateIonizationEvent(
                                0,
                                r_particle,
                                z_particle,
                                pair_weight,
                                amrex::Real(0.0),
                                continuous_loss_eV);
                            coupling.RecordTransportIonization(
                                pair_weight,
                                continuous_loss_eV,
                                true,
                                false);
                        }
                        if (!schema4_transport || kinetic_energy_eV <= coupling.LowEnergyCutoffEv()) {
                            continue;
                        }

                        amrex::Real const bhabha_probability = bounded_probability(
                            ds_sub_m,
                            tables.PositronHardBhabhaMeanFreePath(
                                kinetic_energy_eV,
                                positron_density_ratio));
                        if (GourbinRng::Uniform01(GourbinRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                subcycle,
                                static_cast<std::uint64_t>(GourbinRngChannel::PositronBhabhaEvent)})
                            < bhabha_probability) {
                            amrex::Real const positron_before_bhabha_eV = kinetic_energy_eV;
                            amrex::Real secondary_energy_eV = tables.SamplePositronBhabhaSecondaryEnergy(
                                positron_before_bhabha_eV,
                                GourbinRng::Uniform01(GourbinRngKey{
                                    coupling.RngSeed(),
                                    rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    subcycle,
                                    static_cast<std::uint64_t>(GourbinRngChannel::PositronBhabhaEnergy)}));
                            secondary_energy_eV = amrex::min(
                                secondary_energy_eV,
                                amrex::max(amrex::Real(0.0), positron_before_bhabha_eV - coupling.LowEnergyCutoffEv()));
                            if (secondary_energy_eV > amrex::Real(0.0)) {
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
                                    GourbinRng::Uniform01(GourbinRngKey{
                                        coupling.RngSeed(),
                                        rng_particle_id,
                                        static_cast<std::uint64_t>(std::max(step, 0)),
                                        subcycle + std::uint64_t{0x9e3779b9U},
                                        static_cast<std::uint64_t>(GourbinRngChannel::PositronBhabhaEnergy)}),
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
                            amrex::Real const brems_probability = bounded_probability(
                                ds_sub_m,
                                tables.PositronBremsstrahlungMeanFreePath(
                                    kinetic_energy_eV,
                                    positron_density_ratio));
                            if (GourbinRng::Uniform01(GourbinRngKey{
                                    coupling.RngSeed(),
                                    rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    subcycle,
                                    static_cast<std::uint64_t>(GourbinRngChannel::PositronBremsEvent)})
                                < brems_probability) {
                                amrex::Real const positron_before_brems_eV = kinetic_energy_eV;
                                amrex::Real photon_energy_eV = tables.SampleBremsstrahlungPhotonEnergy(
                                    positron_before_brems_eV,
                                    GourbinRng::Uniform01(GourbinRngKey{
                                        coupling.RngSeed(),
                                        rng_particle_id,
                                        static_cast<std::uint64_t>(std::max(step, 0)),
                                        subcycle,
                                        static_cast<std::uint64_t>(GourbinRngChannel::PositronBremsPhotonEnergy)}));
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
                                            GourbinRng::Uniform01(GourbinRngKey{
                                                coupling.RngSeed(),
                                                rng_particle_id,
                                                static_cast<std::uint64_t>(std::max(step, 0)),
                                                subcycle,
                                                static_cast<std::uint64_t>(GourbinRngChannel::PositronBremsPhotonAngle)})),
                                        GourbinRng::Uniform01(GourbinRngKey{
                                            coupling.RngSeed(),
                                            rng_particle_id,
                                            static_cast<std::uint64_t>(std::max(step, 0)),
                                            subcycle,
                                            static_cast<std::uint64_t>(GourbinRngChannel::PositronBremsPhotonAzimuth)}),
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
                                        amrex::Real const pair_weight = particle_weight * photon_energy_eV
                                            / amrex::max(tables.WAirEvPerIonPair(), amrex::Real(1.0));
                                        coupling.AccumulateIonizationEvent(
                                            0,
                                            r_particle,
                                            z_particle,
                                            pair_weight,
                                            amrex::Real(0.0),
                                            photon_energy_eV);
                                        coupling.RecordTransportIonization(
                                            pair_weight,
                                            photon_energy_eV,
                                            true,
                                            false);
                                    }
                                }
                            }
                        }

                        if (kinetic_energy_eV > coupling.LowEnergyCutoffEv()) {
                            amrex::Real const annihilation_probability = bounded_probability(
                                ds_sub_m,
                                tables.PositronAnnihilationMeanFreePath(
                                    kinetic_energy_eV,
                                    positron_density_ratio));
                            if (GourbinRng::Uniform01(GourbinRngKey{
                                    coupling.RngSeed(),
                                    rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    subcycle,
                                    static_cast<std::uint64_t>(GourbinRngChannel::PositronAnnihilationEvent)})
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
                    amrex::Real const theta_rms =
                        tables.PositronMultipleScatteringThetaRms(
                            kinetic_energy_eV,
                            ds_m,
                            positron_density_ratio);
                    if (schema4_transport) {
                        amrex::Real const tail_probability = bounded_probability(
                            ds_m,
                            tables.PositronWentzelLargeAngleMeanFreePath(
                                kinetic_energy_eV,
                                positron_density_ratio));
                        amrex::Real const tail_draw = GourbinRng::Uniform01(GourbinRngKey{
                            coupling.RngSeed(),
                            rng_particle_id,
                            static_cast<std::uint64_t>(std::max(step, 0)),
                            subcycles - 1,
                            static_cast<std::uint64_t>(GourbinRngChannel::PositronWentzelTailEvent)});
                        if (tail_draw < tail_probability) {
                            amrex::Real const cos_tail = tables.SampleWentzelLargeAngleCosTheta(
                                kinetic_energy_eV,
                                GourbinRng::Uniform01(GourbinRngKey{
                                    coupling.RngSeed(),
                                    rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    subcycles - 1,
                                    static_cast<std::uint64_t>(GourbinRngChannel::PositronWentzelTailAngle)}));
                            sample_cone_direction(
                                dir_x,
                                dir_y,
                                dir_z,
                                cos_tail,
                                GourbinRng::Uniform01(GourbinRngKey{
                                    coupling.RngSeed(),
                                    rng_particle_id,
                                    static_cast<std::uint64_t>(std::max(step, 0)),
                                    subcycles - 1,
                                    static_cast<std::uint64_t>(GourbinRngChannel::PositronWentzelTailAzimuth)}),
                                dir_x,
                                dir_y,
                                dir_z);
                        }
                    }
                    amrex::Real const scatter_angle =
                        theta_rms * normal_from_uniforms(
                            GourbinRng::Uniform01(GourbinRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                subcycles - 1,
                                static_cast<std::uint64_t>(GourbinRngChannel::PositronScatterU1)}),
                            GourbinRng::Uniform01(GourbinRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                subcycles - 1,
                                static_cast<std::uint64_t>(GourbinRngChannel::PositronScatterU2)}));
                    amrex::Real const scatter_angle_y =
                        theta_rms * normal_from_uniforms(
                            GourbinRng::Uniform01(GourbinRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                subcycles - 1,
                                static_cast<std::uint64_t>(GourbinRngChannel::PositronScatterU3)}),
                            GourbinRng::Uniform01(GourbinRngKey{
                                coupling.RngSeed(),
                                rng_particle_id,
                                static_cast<std::uint64_t>(std::max(step, 0)),
                                subcycles - 1,
                                static_cast<std::uint64_t>(GourbinRngChannel::PositronScatterU4)}));
                    apply_transverse_kick(dir_x, dir_y, dir_z, scatter_angle, scatter_angle_y);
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
            amrex::Abort("Gourbin RREA MC/PIC photon feedback currently requires WarpX RZ");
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
            spawn_energy);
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
                photon_energy);
            coupling.CreateLocalKineticPositrons(
                warpx,
                positron_x,
                positron_y,
                positron_z,
                positron_ux,
                positron_uy,
                positron_uz,
                positron_weight,
                positron_energy);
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
        if (tables.IsRreaMcPicV4FullTransport()) {
            auto const photo_state = tables.SamplePhotoelectricFinalState(photon_energy, amrex::Real(0.5));
            electron_energy = photo_state.photoelectron_energy_eV;
        } else {
            electron_energy = std::max(
                coupling.LowEnergyCutoffEv() * amrex::Real(2.0),
                photon_energy - amrex::Real(520.0));
        }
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
        "Unknown gourbin.transport_test_mode. Expected none, above_cutoff, "
        "below_cutoff, bremsstrahlung, or photon_interaction.");
}

}  // namespace gourbin::warpx
