#include "rrea/LowEnergyFluidState.H"

#include "rrea/RreaConstants.H"

#include <AMReX_Array4.H>
#include <AMReX_BLassert.H>
#include <AMReX_BLProfiler.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_GpuLaunch.H>
#include <AMReX_Math.H>
#include <AMReX_MFIter.H>
#include <AMReX_ParallelDescriptor.H>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

namespace rrea {

namespace {

std::unique_ptr<amrex::MultiFab> make_scalar_field(
    amrex::BoxArray const& ba,
    amrex::DistributionMapping const& dm,
    int n_grow)
{
    return std::make_unique<amrex::MultiFab>(ba, dm, 1, n_grow);
}

double density_ratio_value(
    amrex::Array4<amrex::Real const> const& density,
    bool has_density,
    int i,
    int j,
    int k,
    double scalar_density)
{
    double const value = has_density ? static_cast<double>(density(i, j, k)) : scalar_density;
    // Invariant (review fix 2026-07-21): the density profile is validated
    // strictly-positive at load (RreaAltitudeProfile require_positive) and the
    // scalar fallback is validated > 0 at parse, so a nonpositive value here is
    // an engine bug, not data to mask. Assert it in debug; keep the positive
    // fallback in release as a backstop so a stray value never enters transport.
    AMREX_ASSERT(std::isfinite(value) && value > 0.0);
    if (!std::isfinite(value) || value <= 0.0) {
        return scalar_density > 0.0 ? scalar_density : 1.0;
    }
    return value;
}

// fluid_hot_loop_opt_2026_07: the mobility model selection used to be a
// std::string comparison evaluated inside the innermost face-flux loops
// (dozens of comparisons per cell per substep; the old scalar ion_mobility
// helper was removed with them).  Pre-branch the model once per call into
// plain doubles; mobility_from evaluates the identical arithmetic
// (reduced / max(dens, floor) or the absolute constant).
struct MobilityParams {
    bool reduced = false;
    double absolute = 0.0;
    double reduced_mobility = 0.0;
    double floor = 1.0;
};

MobilityParams make_mobility_params(
    std::string const& model,
    double absolute_mobility,
    double reduced_mobility,
    double density_floor)
{
    MobilityParams params;
    params.reduced = model == "reduced_stp_density_scaled";
    params.absolute = absolute_mobility;
    params.reduced_mobility = reduced_mobility;
    params.floor = density_floor;
    return params;
}

inline double mobility_from(MobilityParams const& params, double dens) noexcept
{
    return params.reduced
        ? params.reduced_mobility / std::max(dens, params.floor)
        : params.absolute;
}

}  // namespace

LowEnergyFluidState::LowEnergyFluidState(
    amrex::BoxArray const& ba,
    amrex::DistributionMapping const& dm,
    int n_grow)
    : m_ne_low(make_scalar_field(ba, dm, n_grow)),
      m_n_pos(make_scalar_field(ba, dm, n_grow)),
      m_n_neg(make_scalar_field(ba, dm, n_grow)),
      m_s_low_electron(make_scalar_field(ba, dm, n_grow)),
      m_s_positive_ion(make_scalar_field(ba, dm, n_grow)),
      m_s_direct_negative_ion(make_scalar_field(ba, dm, n_grow)),
      m_sigma(make_scalar_field(ba, dm, n_grow)),
      m_tau_m(make_scalar_field(ba, dm, n_grow)),
      m_rho_fluid(make_scalar_field(ba, dm, n_grow)),
      m_charge_residual(make_scalar_field(ba, dm, 0))
{
    SetVal(0.0);
}

void LowEnergyFluidState::SetVal(double value)
{
    m_ne_low->setVal(value);
    m_n_pos->setVal(value);
    m_n_neg->setVal(value);
    m_s_low_electron->setVal(value);
    m_s_positive_ion->setVal(value);
    m_s_direct_negative_ion->setVal(value);
    m_sigma->setVal(value);
    m_tau_m->setVal(value);
    m_rho_fluid->setVal(value);
    m_charge_residual->setVal(0.0);
    m_last_carrier_drift = LowEnergyCarrierDriftDiagnostics{};
    m_last_reaction_charge_residual = 0.0;
    m_positive_ion_initial_center_set = false;
    m_positive_ion_initial_center_z_m = 0.0;
    m_implicit_drift_prepared = false;
}

void LowEnergyFluidState::UpdateFromIonizationSource(
    double dt,
    LowEnergyFluidConfig const& config,
    amrex::MultiFab const* density_ratio,
    amrex::MultiFab const* attachment_frequency_cell)
{
    BL_PROFILE("LowEnergyFluidState::UpdateFromIonizationSource");
    if (!std::isfinite(dt) || dt < 0.0) {
        throw std::runtime_error("LowEnergyFluidState requires non-negative dt");
    }
    if (config.attachment_model != "constant"
        && config.attachment_model != "density_scaled"
        && config.attachment_model != "en_table_attachment_v1") {
        throw std::runtime_error(
            "rrea.fluid_attachment_model must be 'constant', 'density_scaled',"
            " or 'en_table_attachment_v1'");
    }
    bool const density_scaled_attachment = config.attachment_model == "density_scaled";
    bool const table_attachment = config.attachment_model == "en_table_attachment_v1";
    // Validate only the constants the selected model consumes: the fluid
    // coefficients default to NaN so an unset scientific constant fails loud
    // here instead of silently entering the closure.
    if (density_scaled_attachment
        && (!std::isfinite(config.attachment_nu2_stp_s)
            || !std::isfinite(config.attachment_nu3_stp_s)
            || config.attachment_nu2_stp_s < 0.0
            || config.attachment_nu3_stp_s < 0.0)) {
        throw std::runtime_error(
            "rrea.attachment_nu2_stp_s / attachment_nu3_stp_s must be finite "
            "and non-negative for the density_scaled attachment model");
    }
    if (table_attachment != (attachment_frequency_cell != nullptr)) {
        throw std::runtime_error(
            "en_table_attachment_v1 requires exactly its evaluated "
            "attachment-frequency cell field (and no other model may bind one)");
    }
    if (table_attachment
        && (attachment_frequency_cell->contains_nan(0, 1, 0, false)
            || attachment_frequency_cell->min(0, 0, false) < 0.0)) {
        throw std::runtime_error(
            "en_table_attachment_v1 attachment-frequency field must be "
            "finite and non-negative");
    }

    double const attachment_frequency = std::max(config.attachment_frequency_s, 0.0);
    double const attachment_decay = std::exp(-attachment_frequency * dt);
    double const source_attachment_factor = (attachment_frequency > 0.0)
        ? (1.0 - attachment_decay) / attachment_frequency
        : dt;
    double const recombination = std::max(config.recombination_coefficient_m3_per_s, 0.0);

    // fluid_hot_loop_opt_2026_07: the density-scaled attachment factors
    // (exp(-nu*dt) and its source integral) depend only on the per-cell
    // density ratio, dt, and the nu2/nu3 coefficients -- all static within a
    // run (the transport density profile is a fixed z-profile).  Cache them
    // instead of evaluating ~2 exp() per cell every step.  The cached values
    // are the identical expressions, so the update arithmetic is unchanged.
    amrex::Array4<amrex::Real const> attach_factors_default{};
    if (density_scaled_attachment) {
        bool const cache_valid = m_attach_factors
            && m_attach_cache_dt == dt
            && m_attach_cache_density == density_ratio
            && m_attach_cache_nu2 == config.attachment_nu2_stp_s
            && m_attach_cache_nu3 == config.attachment_nu3_stp_s
            && m_attach_cache_scalar_ratio == config.transport_density_ratio;
        if (!cache_valid) {
            if (!m_attach_factors) {
                m_attach_factors = std::make_unique<amrex::MultiFab>(
                    m_ne_low->boxArray(), m_ne_low->DistributionMap(), 3, 0);
            }
            for (amrex::MFIter mfi(*m_attach_factors, amrex::TilingIfNotGPU());
                 mfi.isValid();
                 ++mfi) {
                auto const bx = mfi.tilebox();
                auto const factors = m_attach_factors->array(mfi);
                auto const den = density_ratio
                    ? density_ratio->const_array(mfi)
                    : amrex::Array4<amrex::Real const>{};
                bool const has_density = density_ratio != nullptr;
                amrex::ParallelFor(
                    bx,
                    [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                        double const dens = density_ratio_value(
                            den, has_density, i, j, k, config.transport_density_ratio);
                        double const nu = config.attachment_nu2_stp_s * dens
                            + config.attachment_nu3_stp_s * dens * dens;
                        double const decay = std::exp(-nu * dt);
                        double const source_factor =
                            (nu > 0.0) ? (1.0 - decay) / nu : dt;
                        factors(i, j, k, 0) = nu;
                        factors(i, j, k, 1) = decay;
                        factors(i, j, k, 2) = source_factor;
                    });
            }
            m_attach_cache_dt = dt;
            m_attach_cache_density = density_ratio;
            m_attach_cache_nu2 = config.attachment_nu2_stp_s;
            m_attach_cache_nu3 = config.attachment_nu3_stp_s;
            m_attach_cache_scalar_ratio = config.transport_density_ratio;
        }
    }

    for (amrex::MFIter mfi(*m_ne_low, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const ne = m_ne_low->array(mfi);
        auto const np = m_n_pos->array(mfi);
        auto const nn = m_n_neg->array(mfi);
        auto const src_low_electron = m_s_low_electron->array(mfi);
        auto const src_positive_ion = m_s_positive_ion->array(mfi);
        auto const src_direct_negative_ion = m_s_direct_negative_ion->array(mfi);
        auto const fluid_charge = m_rho_fluid->array(mfi);
        auto const expected_species_charge = m_charge_residual->array(mfi);
        auto const attach = density_scaled_attachment
            ? m_attach_factors->const_array(mfi)
            : attach_factors_default;
        auto const attach_nu_cell = table_attachment
            ? attachment_frequency_cell->const_array(mfi)
            : attach_factors_default;
        amrex::ParallelFor(
            bx,
            [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                // density_scaled_fluid_coefficients: per-cell exact-exponential
                // update with nu(rho) = nu2*rho + nu3*rho^2; the constant model
                // keeps the precomputed scalar factors (bit-exact legacy path).
                // The en_table path reads the caller-evaluated nu(E/N, rho)
                // field directly -- it changes every step with the field, so
                // it must never touch the density-only cache -- and uses
                // expm1 so the source integral stays accurate at small nu*dt.
                double nu = attachment_frequency;
                double decay = attachment_decay;
                double source_factor = source_attachment_factor;
                if (density_scaled_attachment) {
                    nu = attach(i, j, k, 0);
                    decay = attach(i, j, k, 1);
                    source_factor = attach(i, j, k, 2);
                } else if (table_attachment) {
                    nu = static_cast<double>(attach_nu_cell(i, j, k));
                    double const x = nu * dt;
                    decay = std::exp(-x);
                    source_factor = (nu > 0.0) ? -std::expm1(-x) / nu : dt;
                }
                double const low_electron_source_rate =
                    amrex::max(src_low_electron(i, j, k), 0.0);
                double const positive_ion_source_density =
                    amrex::max(src_positive_ion(i, j, k), 0.0) * dt;
                double const direct_negative_ion_source_density =
                    amrex::max(src_direct_negative_ion(i, j, k), 0.0) * dt;
                double const low_electron_source_density = low_electron_source_rate * dt;
                double const old_ne = amrex::max(ne(i, j, k), 0.0);
                double const old_np = amrex::max(np(i, j, k), 0.0);
                double const old_nn = amrex::max(nn(i, j, k), 0.0);

                // Attachment transfers one electron to one negative ion and
                // recombination removes an equal positive/negative pair.
                // Therefore only the explicit source channels change the
                // authoritative conservative fluid charge.  Update it from
                // its prior persisted value rather than reconstructing a
                // cancellation-prone difference of three large densities.
                fluid_charge(i, j, k) += qe * (
                    positive_ion_source_density
                    - direct_negative_ion_source_density
                    - low_electron_source_density);

                // Independently derive the species-space expected value so
                // the charge-conserving reactions can still be audited.
                expected_species_charge(i, j, k) = qe * (
                    old_np + positive_ion_source_density
                    - old_nn - direct_negative_ion_source_density
                    - old_ne - low_electron_source_density);

                // Exact update for dne/dt = S_low - nu_att*ne over this step,
                // assuming the ionization source is constant during dt.
                double const new_ne = (nu > 0.0)
                    ? old_ne * decay
                        + low_electron_source_rate * source_factor
                    : old_ne + low_electron_source_density;
                double const attached = amrex::max(
                    old_ne + low_electron_source_density - new_ne,
                    0.0);

                ne(i, j, k) = amrex::max(new_ne, 0.0);
                np(i, j, k) = old_np + positive_ion_source_density;
                nn(i, j, k) = old_nn
                    + direct_negative_ion_source_density + attached;

                if (recombination > 0.0) {
                    double const raw_loss = recombination * np(i, j, k) * nn(i, j, k) * dt;
                    double const pair_loss = amrex::min(
                        amrex::min(np(i, j, k), nn(i, j, k)),
                        raw_loss);
                    np(i, j, k) = amrex::max(np(i, j, k) - pair_loss, 0.0);
                    nn(i, j, k) = amrex::max(nn(i, j, k) - pair_loss, 0.0);
                }

                src_low_electron(i, j, k) = 0.0;
                src_positive_ion(i, j, k) = 0.0;
                src_direct_negative_ion(i, j, k) = 0.0;
            });
    }

    // Fail closed if any nominally charge-conserving attachment or
    // recombination path changes charge.  Normalize cell-by-cell by the
    // participating charge magnitudes so a neutral, high-density plasma does
    // not use a near-zero net-charge denominator.
    for (amrex::MFIter mfi(*m_ne_low, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const ne = m_ne_low->const_array(mfi);
        auto const np = m_n_pos->const_array(mfi);
        auto const nn = m_n_neg->const_array(mfi);
        auto const residual = m_charge_residual->array(mfi);
        amrex::ParallelFor(
            bx,
            [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                double const expected = residual(i, j, k);
                double const actual = qe * (
                    np(i, j, k) - nn(i, j, k) - ne(i, j, k));
                double const scale = std::max(
                    std::abs(expected)
                        + qe * (std::abs(np(i, j, k))
                            + std::abs(nn(i, j, k))
                            + std::abs(ne(i, j, k))),
                    std::numeric_limits<double>::min());
                residual(i, j, k) = std::abs(actual - expected) / scale;
            });
    }
    bool const reaction_residual_nonfinite =
        m_charge_residual->contains_nan(0, 1, 0, false);
    m_last_reaction_charge_residual = reaction_residual_nonfinite
        ? std::numeric_limits<double>::quiet_NaN()
        : static_cast<double>(m_charge_residual->norm0(0, 0, false));
    double const reaction_tolerance = 512.0
        * static_cast<double>(std::numeric_limits<amrex::Real>::epsilon());
    if (!std::isfinite(m_last_reaction_charge_residual)
        || m_last_reaction_charge_residual > reaction_tolerance) {
        std::ostringstream message;
        message << std::scientific << std::setprecision(17)
                << "low-energy attachment/recombination violated local charge "
                   "conservation: normalized="
                << m_last_reaction_charge_residual;
        throw std::runtime_error(message.str());
    }
    // m_rho_fluid was advanced directly by the explicit source charge above.
    // Do not replace it with the cancellation-prone species reconstruction.
}

void LowEnergyFluidState::ComputeConductivity(
    LowEnergyFluidConfig const& config,
    amrex::MultiFab const* density_ratio,
    amrex::MultiFab const* electron_mobility_cell)
{
    BL_PROFILE("LowEnergyFluidState::ComputeConductivity");
    // Only carriers that are actually advanced contribute to the implicit
    // conduction current.  Counting a disabled species in sigma while its
    // charge remains stationary violates charge continuity and creates a
    // memoryless, unphysical field sink.
    ValidateCarrierTransportConfig(config, false);
    bool const include_ions = config.ion_drift_enable;
    bool const include_electrons = config.electron_drift_enable;
    bool const electron_mobility_from_field = include_electrons
        && config.electron_mobility_model == "en_table_flux_v1";
    if (electron_mobility_from_field != (electron_mobility_cell != nullptr)) {
        throw std::runtime_error(
            "en_table_flux_v1 diagnostic conductivity requires exactly its "
            "evaluated electron-mobility cell field");
    }
    // fluid_hot_loop_opt_2026_07: pre-branch the mobility model outside the
    // per-cell loop (identical arithmetic; see MobilityParams).
    MobilityParams const mob_pos = make_mobility_params(
        config.ion_mobility_model,
        config.positive_ion_mobility_m2_per_vs,
        config.positive_ion_reduced_mobility_stp_m2_per_vs,
        config.ion_mobility_density_ratio_floor);
    MobilityParams const mob_neg = make_mobility_params(
        config.ion_mobility_model,
        config.negative_ion_mobility_m2_per_vs,
        config.negative_ion_reduced_mobility_stp_m2_per_vs,
        config.ion_mobility_density_ratio_floor);
    // The electron mobility entering sigma must match the one used by the
    // drift advection, or the implicit field relaxation and the persisted
    // conduction charge would disagree.
    MobilityParams const mob_ele = make_mobility_params(
        config.electron_mobility_model,
        config.electron_mobility_m2_per_vs,
        config.electron_reduced_mobility_stp_m2_per_vs,
        config.ion_mobility_density_ratio_floor);
    double const scalar_density_ratio = config.transport_density_ratio;
    for (amrex::MFIter mfi(*m_sigma, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const ne = m_ne_low->const_array(mfi);
        auto const np = m_n_pos->const_array(mfi);
        auto const nn = m_n_neg->const_array(mfi);
        auto const den = density_ratio ? density_ratio->const_array(mfi) : amrex::Array4<amrex::Real const>{};
        bool const has_density = density_ratio != nullptr;
        auto const mu_e_cell = electron_mobility_from_field
            ? electron_mobility_cell->const_array(mfi)
            : amrex::Array4<amrex::Real const>{};
        auto const sigma = m_sigma->array(mfi);
        auto const tau = m_tau_m->array(mfi);
        amrex::ParallelFor(
            bx,
            [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                double const dens = density_ratio_value(
                    den,
                    has_density,
                    i,
                    j,
                    k,
                    scalar_density_ratio);
                double value = 0.0;
                if (include_electrons) {
                    double const mu_e_local = electron_mobility_from_field
                        ? static_cast<double>(mu_e_cell(i, j, k))
                        : mobility_from(mob_ele, dens);
                    value += mu_e_local * amrex::max(ne(i, j, k), 0.0);
                }
                if (include_ions) {
                    value += mobility_from(mob_pos, dens)
                            * amrex::max(np(i, j, k), 0.0)
                        + mobility_from(mob_neg, dens)
                            * amrex::max(nn(i, j, k), 0.0);
                }
                value *= qe;
                sigma(i, j, k) = amrex::max(value, 0.0);
                tau(i, j, k) = (sigma(i, j, k) > 0.0) ? eps0 / sigma(i, j, k) : 1.0e300;
            });
    }
}

void LowEnergyFluidState::ComputeFluidChargeDensity()
{
    BL_PROFILE("LowEnergyFluidState::ComputeFluidChargeDensity");
    for (amrex::MFIter mfi(*m_rho_fluid, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const ne = m_ne_low->const_array(mfi);
        auto const np = m_n_pos->const_array(mfi);
        auto const nn = m_n_neg->const_array(mfi);
        auto const rho = m_rho_fluid->array(mfi);
        amrex::ParallelFor(
            bx,
            [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                double const positive = amrex::max(np(i, j, k), 0.0);
                double const negative_ion = amrex::max(nn(i, j, k), 0.0);
                double const electron = amrex::max(ne(i, j, k), 0.0);
                double net = positive - negative_ion - electron;
                // quasi_neutral_noise_clip_2026_07: ionization deposits the
                // electron and positive-ion columns with identical weights,
                // so a quasi-neutral cell's net charge is pure floating-point
                // cancellation noise.  Left in place it forms a Poisson RHS
                // whose relative solve target is unreachable (observed
                // ~1e-17 C/m^3 noise driving MLMG to a divergence abort in
                // the photon-absorption fixture).  A cell whose net charge
                // is below the round-off scale of its own carrier columns is
                // exactly neutral; real net charge always exceeds this bound.
                double const formation_scale =
                    positive + negative_ion + electron;
                if (amrex::Math::abs(net) <= 64.0
                        * std::numeric_limits<double>::epsilon()
                        * formation_scale) {
                    net = 0.0;
                }
                rho(i, j, k) = qe * net;
            });
    }
}

}  // namespace rrea
