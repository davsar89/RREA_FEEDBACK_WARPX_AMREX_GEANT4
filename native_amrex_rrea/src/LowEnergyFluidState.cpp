#include "rrea/LowEnergyFluidState.H"

#include "rrea/RreaConstants.H"

#include <AMReX_Array4.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_GpuLaunch.H>
#include <AMReX_MFIter.H>
#include <AMReX_ParallelDescriptor.H>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>

namespace rrea {

namespace {

constexpr double pi = 3.141592653589793238462643383279502884;

std::unique_ptr<amrex::MultiFab> make_scalar_field(
    amrex::BoxArray const& ba,
    amrex::DistributionMapping const& dm,
    int n_grow)
{
    return std::make_unique<amrex::MultiFab>(ba, dm, 1, n_grow);
}

double cell_volume_rz(amrex::Geometry const& geom, int i, int j)
{
    auto const dx = geom.CellSizeArray();
    auto const plo = geom.ProbLoArray();
    double const r_lo = plo[0] + static_cast<double>(i) * dx[0];
    double const r_hi = r_lo + dx[0];
#if (AMREX_SPACEDIM >= 2)
    amrex::ignore_unused(j);
    double const dz = dx[1];
#else
    amrex::ignore_unused(j);
    double const dz = 1.0;
#endif
    return pi * std::max(r_hi * r_hi - r_lo * r_lo, 0.0) * dz;
}

double z_center(amrex::Geometry const& geom, int j)
{
#if (AMREX_SPACEDIM >= 2)
    auto const dx = geom.CellSizeArray();
    auto const plo = geom.ProbLoArray();
    return plo[1] + (static_cast<double>(j) + 0.5) * dx[1];
#else
    amrex::ignore_unused(geom, j);
    return 0.0;
#endif
}

double r_center(amrex::Geometry const& geom, int i)
{
    auto const dx = geom.CellSizeArray();
    auto const plo = geom.ProbLoArray();
    return plo[0] + (static_cast<double>(i) + 0.5) * dx[0];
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
    if (!std::isfinite(value) || value <= 0.0) {
        return scalar_density > 0.0 ? scalar_density : 1.0;
    }
    return value;
}

double ion_mobility(
    std::string const& model,
    double absolute_mobility,
    double reduced_mobility,
    double density_ratio,
    double density_floor)
{
    if (model == "reduced_stp_density_scaled") {
        return reduced_mobility / std::max(density_ratio, density_floor);
    }
    return absolute_mobility;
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
      m_rho_fluid(make_scalar_field(ba, dm, n_grow))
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
    m_last_ion_drift = LowEnergyIonDriftDiagnostics{};
    m_positive_ion_initial_center_set = false;
    m_positive_ion_initial_center_z_m = 0.0;
}

void LowEnergyFluidState::UpdateFromIonizationSource(
    double dt,
    LowEnergyFluidConfig const& config,
    amrex::MultiFab const* density_ratio)
{
    if (dt < 0.0) {
        throw std::runtime_error("LowEnergyFluidState requires non-negative dt");
    }
    if (config.attachment_model != "constant"
        && config.attachment_model != "density_scaled") {
        throw std::runtime_error(
            "rrea.fluid_attachment_model must be 'constant' or 'density_scaled'");
    }
    if (config.attachment_nu2_stp_s < 0.0 || config.attachment_nu3_stp_s < 0.0) {
        throw std::runtime_error(
            "rrea.attachment_nu2_stp_s / attachment_nu3_stp_s must be non-negative");
    }
    bool const density_scaled_attachment = config.attachment_model == "density_scaled";

    double const attachment_frequency = std::max(config.attachment_frequency_s, 0.0);
    double const attachment_decay = std::exp(-attachment_frequency * dt);
    double const source_attachment_factor = (attachment_frequency > 0.0)
        ? (1.0 - attachment_decay) / attachment_frequency
        : dt;
    double const recombination = std::max(config.recombination_coefficient_m3_per_s, 0.0);

    for (amrex::MFIter mfi(*m_ne_low, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const ne = m_ne_low->array(mfi);
        auto const np = m_n_pos->array(mfi);
        auto const nn = m_n_neg->array(mfi);
        auto const src_low_electron = m_s_low_electron->array(mfi);
        auto const src_positive_ion = m_s_positive_ion->array(mfi);
        auto const src_direct_negative_ion = m_s_direct_negative_ion->array(mfi);
        auto const den = density_ratio
            ? density_ratio->const_array(mfi)
            : amrex::Array4<amrex::Real const>{};
        bool const has_density = density_ratio != nullptr;
        amrex::ParallelFor(
            bx,
            [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                // density_scaled_fluid_coefficients: per-cell exact-exponential
                // update with nu(rho) = nu2*rho + nu3*rho^2; the constant model
                // keeps the precomputed scalar factors (bit-exact legacy path).
                double nu = attachment_frequency;
                double decay = attachment_decay;
                double source_factor = source_attachment_factor;
                if (density_scaled_attachment) {
                    double const dens = density_ratio_value(
                        den, has_density, i, j, k, config.transport_density_ratio);
                    nu = config.attachment_nu2_stp_s * dens
                        + config.attachment_nu3_stp_s * dens * dens;
                    decay = std::exp(-nu * dt);
                    source_factor = (nu > 0.0) ? (1.0 - decay) / nu : dt;
                }
                double const low_electron_source_rate =
                    amrex::max(src_low_electron(i, j, k), 0.0);
                double const positive_ion_source_density =
                    amrex::max(src_positive_ion(i, j, k), 0.0) * dt;
                double const direct_negative_ion_source_density =
                    amrex::max(src_direct_negative_ion(i, j, k), 0.0) * dt;
                double const low_electron_source_density = low_electron_source_rate * dt;
                double const old_ne = amrex::max(ne(i, j, k), 0.0);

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
                np(i, j, k) = amrex::max(np(i, j, k), 0.0) + positive_ion_source_density;
                nn(i, j, k) = amrex::max(nn(i, j, k), 0.0)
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
}

void LowEnergyFluidState::UpdateIonDriftFiniteVolume(
    double dt,
    amrex::Geometry const& geom,
    amrex::MultiFab const& efield_x,
    amrex::MultiFab const& efield_z,
    LowEnergyFluidConfig const& config,
    amrex::MultiFab const* density_ratio)
{
    m_last_ion_drift = LowEnergyIonDriftDiagnostics{};
    bool const drift_ions = config.ion_drift_enable;
    bool const drift_electrons = config.electron_drift_enable;
    if ((!drift_ions && !drift_electrons) || dt <= 0.0) {
        return;
    }
    if (m_n_pos->nGrow() < 1 || m_n_neg->nGrow() < 1 || m_ne_low->nGrow() < 1) {
        throw std::runtime_error("carrier drift requires low-energy fluid fields with one grow cell");
    }
    if (config.ion_drift_cfl <= 0.0 || config.ion_drift_cfl > 1.0) {
        throw std::runtime_error("rrea.ion_drift_cfl must be in (0, 1]");
    }
    if (config.ion_mobility_model != "absolute"
        && config.ion_mobility_model != "reduced_stp_density_scaled") {
        throw std::runtime_error(
            "rrea.ion_mobility_model must be 'absolute' or 'reduced_stp_density_scaled'");
    }
    if (config.electron_mobility_model != "absolute"
        && config.electron_mobility_model != "reduced_stp_density_scaled") {
        throw std::runtime_error(
            "rrea.electron_mobility_model must be 'absolute' or 'reduced_stp_density_scaled'");
    }
    if (config.positive_ion_mobility_m2_per_vs <= 0.0
        || config.negative_ion_mobility_m2_per_vs <= 0.0
        || config.positive_ion_reduced_mobility_stp_m2_per_vs <= 0.0
        || config.negative_ion_reduced_mobility_stp_m2_per_vs <= 0.0
        || config.electron_mobility_m2_per_vs <= 0.0
        || config.electron_reduced_mobility_stp_m2_per_vs <= 0.0
        || config.ion_mobility_density_ratio_floor <= 0.0
        || config.transport_density_ratio <= 0.0) {
        throw std::runtime_error("carrier drift mobilities and density ratios must be positive");
    }

    // Species codes for the shared finite-volume upwind machinery:
    // 0 = positive ions (+mu_pos*E), 1 = negative ions (-mu_neg*E),
    // 2 = low-energy electrons (-mu_e*E).  Electrons carry the conduction
    // (screening) charge; advecting them after the implicit field solve is
    // the state update that makes the backward-Euler relaxation cumulative.
    auto mobility_for = [&config](int species, double dens) {
        if (species == 0) {
            return ion_mobility(
                config.ion_mobility_model,
                config.positive_ion_mobility_m2_per_vs,
                config.positive_ion_reduced_mobility_stp_m2_per_vs,
                dens,
                config.ion_mobility_density_ratio_floor);
        }
        if (species == 1) {
            return ion_mobility(
                config.ion_mobility_model,
                config.negative_ion_mobility_m2_per_vs,
                config.negative_ion_reduced_mobility_stp_m2_per_vs,
                dens,
                config.ion_mobility_density_ratio_floor);
        }
        return ion_mobility(
            config.electron_mobility_model,
            config.electron_mobility_m2_per_vs,
            config.electron_reduced_mobility_stp_m2_per_vs,
            dens,
            config.ion_mobility_density_ratio_floor);
    };
    auto species_sign = [](int species) noexcept {
        return species == 0 ? 1.0 : -1.0;
    };
    int species_begin = drift_ions ? 0 : 2;
    int species_end = drift_electrons ? 3 : 2;

    auto old_pos = std::make_unique<amrex::MultiFab>(
        m_n_pos->boxArray(), m_n_pos->DistributionMap(), 1, 1);
    auto old_neg = std::make_unique<amrex::MultiFab>(
        m_n_neg->boxArray(), m_n_neg->DistributionMap(), 1, 1);
    auto old_ele = std::make_unique<amrex::MultiFab>(
        m_ne_low->boxArray(), m_ne_low->DistributionMap(), 1, 1);
    amrex::MultiFab::Copy(*old_pos, *m_n_pos, 0, 0, 1, 1);
    amrex::MultiFab::Copy(*old_neg, *m_n_neg, 0, 0, 1, 1);
    amrex::MultiFab::Copy(*old_ele, *m_ne_low, 0, 0, 1, 1);
    old_pos->FillBoundary(geom.periodicity());
    old_neg->FillBoundary(geom.periodicity());
    old_ele->FillBoundary(geom.periodicity());

    // ghosted_field_copies_fix: the upwind face fluxes evaluate the field and
    // density ratio at (i +/- 1, j +/- 1) neighbours, which can lie one cell
    // outside the current box at internal box boundaries.  The caller's
    // efield/density MultiFabs are allocated with zero ghost cells, so reading
    // them there was an out-of-bounds access (nondeterministic garbage; this
    // predates the electron-drift generalization).  Work from one-ghost copies
    // with FillBoundary instead; physical-boundary ghosts are never
    // dereferenced by the flux branches.
    amrex::MultiFab er_g(m_n_pos->boxArray(), m_n_pos->DistributionMap(), 1, 1);
    amrex::MultiFab ez_g(m_n_pos->boxArray(), m_n_pos->DistributionMap(), 1, 1);
    amrex::MultiFab den_g(m_n_pos->boxArray(), m_n_pos->DistributionMap(), 1, 1);
    er_g.setVal(0.0);
    ez_g.setVal(0.0);
    den_g.setVal(config.transport_density_ratio);
    amrex::MultiFab::Copy(er_g, efield_x, 0, 0, 1, 0);
    amrex::MultiFab::Copy(ez_g, efield_z, 0, 0, 1, 0);
    if (density_ratio != nullptr) {
        amrex::MultiFab::Copy(den_g, *density_ratio, 0, 0, 1, 0);
    }
    er_g.FillBoundary(geom.periodicity());
    ez_g.FillBoundary(geom.periodicity());
    den_g.FillBoundary(geom.periodicity());

    double local_max_speed = 0.0;
    auto const domain = geom.Domain();
    for (amrex::MFIter mfi(*m_n_pos, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const er = er_g.const_array(mfi);
        auto const ez = ez_g.const_array(mfi);
        auto const den = den_g.const_array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
            double const dens = density_ratio_value(
                den, true, i, j, k, config.transport_density_ratio);
            double mu_max = 0.0;
            for (int species = species_begin; species < species_end; ++species) {
                mu_max = std::max(mu_max, mobility_for(species, dens));
            }
            double const abs_e = std::sqrt(
                static_cast<double>(er(i, j, k)) * static_cast<double>(er(i, j, k))
                + static_cast<double>(ez(i, j, k)) * static_cast<double>(ez(i, j, k)));
            local_max_speed = std::max(local_max_speed, mu_max * abs_e);
        });
    }
    amrex::ParallelDescriptor::ReduceRealMax(local_max_speed);

    auto const dx = geom.CellSizeArray();
#if (AMREX_SPACEDIM >= 2)
    double const min_dx = std::min(static_cast<double>(dx[0]), static_cast<double>(dx[1]));
#else
    double const min_dx = static_cast<double>(dx[0]);
#endif
    double const cfl_dt = (local_max_speed > 0.0)
        ? config.ion_drift_cfl * min_dx / local_max_speed
        : 1.0e300;
    int const substeps = (local_max_speed > 0.0 && cfl_dt > 0.0)
        ? std::max(1, static_cast<int>(std::ceil(dt / cfl_dt)))
        : 1;
    double const sub_dt = dt / static_cast<double>(substeps);
    m_last_ion_drift.max_drift_speed_m_per_s = local_max_speed;
    m_last_ion_drift.cfl_dt_s = cfl_dt;
    m_last_ion_drift.substeps = substeps;

    for (int sub = 0; sub < substeps; ++sub) {
        amrex::MultiFab::Copy(*old_pos, *m_n_pos, 0, 0, 1, 1);
        amrex::MultiFab::Copy(*old_neg, *m_n_neg, 0, 0, 1, 1);
        amrex::MultiFab::Copy(*old_ele, *m_ne_low, 0, 0, 1, 1);
        old_pos->FillBoundary(geom.periodicity());
        old_neg->FillBoundary(geom.periodicity());
        old_ele->FillBoundary(geom.periodicity());

        for (amrex::MFIter mfi(*m_n_pos, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            auto const bx = mfi.tilebox();
            auto const pos_old = old_pos->const_array(mfi);
            auto const neg_old = old_neg->const_array(mfi);
            auto const ele_old = old_ele->const_array(mfi);
            auto const pos_new = m_n_pos->array(mfi);
            auto const neg_new = m_n_neg->array(mfi);
            auto const ele_new = m_ne_low->array(mfi);
            auto const er = er_g.const_array(mfi);
            auto const ez = ez_g.const_array(mfi);
            auto const den = den_g.const_array(mfi);
            amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
                auto density_old = [&](int species, int ii, int jj) {
                    if (species == 0) {
                        return static_cast<double>(pos_old(ii, jj, k));
                    }
                    if (species == 1) {
                        return static_cast<double>(neg_old(ii, jj, k));
                    }
                    return static_cast<double>(ele_old(ii, jj, k));
                };
                auto velocity = [&](int ii, int jj, int species) {
                    double const dens = density_ratio_value(
                        den, true, ii, jj, k, config.transport_density_ratio);
                    double const mu = mobility_for(species, dens);
                    double const sign = species_sign(species);
                    return std::pair<double, double>{
                        sign * mu * static_cast<double>(er(ii, jj, k)),
                        sign * mu * static_cast<double>(ez(ii, jj, k))};
                };
                auto face_flux_r = [&](int species, int face_i) {
                    if (face_i <= domain.smallEnd(0)) {
                        return 0.0;
                    }
                    if (face_i > domain.bigEnd(0)) {
                        auto const v_left = velocity(face_i - 1, j, species);
                        double const dens_left = density_old(species, face_i - 1, j);
                        return v_left.first > 0.0
                            ? v_left.first * std::max(dens_left, 0.0)
                            : 0.0;
                    }
                    auto const v_left = velocity(face_i - 1, j, species);
                    auto const v_right = velocity(face_i, j, species);
                    double const v_face = 0.5 * (v_left.first + v_right.first);
                    double const upwind = v_face >= 0.0
                        ? density_old(species, face_i - 1, j)
                        : density_old(species, face_i, j);
                    return v_face * std::max(upwind, 0.0);
                };
                auto face_flux_z = [&](int species, int face_j) {
#if (AMREX_SPACEDIM < 2)
                    amrex::ignore_unused(species, face_j);
                    return 0.0;
#else
                    if (face_j <= domain.smallEnd(1)) {
                        auto const v_here = velocity(i, domain.smallEnd(1), species);
                        double const dens_here = density_old(species, i, domain.smallEnd(1));
                        return v_here.second < 0.0
                            ? v_here.second * std::max(dens_here, 0.0)
                            : 0.0;
                    }
                    if (face_j > domain.bigEnd(1)) {
                        auto const v_here = velocity(i, domain.bigEnd(1), species);
                        double const dens_here = density_old(species, i, domain.bigEnd(1));
                        return v_here.second > 0.0
                            ? v_here.second * std::max(dens_here, 0.0)
                            : 0.0;
                    }
                    auto const v_lo = velocity(i, face_j - 1, species);
                    auto const v_hi = velocity(i, face_j, species);
                    double const v_face = 0.5 * (v_lo.second + v_hi.second);
                    double const upwind = v_face >= 0.0
                        ? density_old(species, i, face_j - 1)
                        : density_old(species, i, face_j);
                    return v_face * std::max(upwind, 0.0);
#endif
                };

                double const r_lo = geom.ProbLo(0) + static_cast<double>(i) * dx[0];
                double const r_hi = r_lo + dx[0];
#if (AMREX_SPACEDIM >= 2)
                double const dz = dx[1];
#else
                double const dz = 1.0;
#endif
                double const volume = cell_volume_rz(geom, i, j);
                double const shell_area = pi * std::max(r_hi * r_hi - r_lo * r_lo, 0.0);
                double const area_r_lo = 2.0 * pi * r_lo * dz;
                double const area_r_hi = 2.0 * pi * r_hi * dz;

                auto update_density = [&](int species) {
                    double const old_density = density_old(species, i, j);
                    double const r_delta =
                        face_flux_r(species, i + 1) * area_r_hi
                        - face_flux_r(species, i) * area_r_lo;
                    double const z_delta =
                        (face_flux_z(species, j + 1) - face_flux_z(species, j))
                        * shell_area;
                    return std::max(
                        old_density - sub_dt * (r_delta + z_delta)
                            / std::max(volume, 1.0e-300),
                        0.0);
                };
                if (drift_ions) {
                    pos_new(i, j, k) = static_cast<amrex::Real>(update_density(0));
                    neg_new(i, j, k) = static_cast<amrex::Real>(update_density(1));
                }
                if (drift_electrons) {
                    ele_new(i, j, k) = static_cast<amrex::Real>(update_density(2));
                }
            });
        }
    }

    double pos_count = 0.0;
    double neg_count = 0.0;
    double pos_r = 0.0;
    double pos_z = 0.0;
    double neg_r = 0.0;
    double neg_z = 0.0;
    double pos_density_ratio = 0.0;
    double pos_mu = 0.0;
    for (amrex::MFIter mfi(*m_n_pos, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const pos = m_n_pos->const_array(mfi);
        auto const neg = m_n_neg->const_array(mfi);
        auto const den = density_ratio ? density_ratio->const_array(mfi) : amrex::Array4<amrex::Real const>{};
        bool const has_density = density_ratio != nullptr;
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
            double const volume = cell_volume_rz(geom, i, j);
            double const r = r_center(geom, i);
            double const z = z_center(geom, j);
            double const p = std::max(static_cast<double>(pos(i, j, k)), 0.0) * volume;
            double const n = std::max(static_cast<double>(neg(i, j, k)), 0.0) * volume;
            pos_count += p;
            neg_count += n;
            pos_r += p * r;
            pos_z += p * z;
            neg_r += n * r;
            neg_z += n * z;
            double const dens = density_ratio_value(
                den, has_density, i, j, k, config.transport_density_ratio);
            pos_density_ratio += p * dens;
            pos_mu += p * ion_mobility(
                config.ion_mobility_model,
                config.positive_ion_mobility_m2_per_vs,
                config.positive_ion_reduced_mobility_stp_m2_per_vs,
                dens,
                config.ion_mobility_density_ratio_floor);
        });
    }
    amrex::ParallelDescriptor::ReduceRealSum(pos_count);
    amrex::ParallelDescriptor::ReduceRealSum(neg_count);
    amrex::ParallelDescriptor::ReduceRealSum(pos_r);
    amrex::ParallelDescriptor::ReduceRealSum(pos_z);
    amrex::ParallelDescriptor::ReduceRealSum(neg_r);
    amrex::ParallelDescriptor::ReduceRealSum(neg_z);
    amrex::ParallelDescriptor::ReduceRealSum(pos_density_ratio);
    amrex::ParallelDescriptor::ReduceRealSum(pos_mu);
    if (pos_count > 0.0) {
        m_last_ion_drift.positive_ion_center_r_m = pos_r / pos_count;
        m_last_ion_drift.positive_ion_center_z_m = pos_z / pos_count;
        if (!m_positive_ion_initial_center_set) {
            m_positive_ion_initial_center_z_m =
                m_last_ion_drift.positive_ion_center_z_m;
            m_positive_ion_initial_center_set = true;
        }
        m_last_ion_drift.positive_ion_initial_center_z_m =
            m_positive_ion_initial_center_z_m;
        m_last_ion_drift.positive_ion_drift_z_m =
            m_last_ion_drift.positive_ion_center_z_m
            - m_positive_ion_initial_center_z_m;
        m_last_ion_drift.density_ratio_at_positive_ion_center =
            pos_density_ratio / pos_count;
        m_last_ion_drift.mu_pos_at_positive_ion_center_m2_per_vs =
            pos_mu / pos_count;
    }
    if (neg_count > 0.0) {
        m_last_ion_drift.negative_ion_center_r_m = neg_r / neg_count;
        m_last_ion_drift.negative_ion_center_z_m = neg_z / neg_count;
    }
}

void LowEnergyFluidState::ComputeConductivity(
    LowEnergyFluidConfig const& config,
    amrex::MultiFab const* density_ratio)
{
    for (amrex::MFIter mfi(*m_sigma, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const ne = m_ne_low->const_array(mfi);
        auto const np = m_n_pos->const_array(mfi);
        auto const nn = m_n_neg->const_array(mfi);
        auto const den = density_ratio ? density_ratio->const_array(mfi) : amrex::Array4<amrex::Real const>{};
        bool const has_density = density_ratio != nullptr;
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
                    config.transport_density_ratio);
                double const mu_pos = ion_mobility(
                    config.ion_mobility_model,
                    config.positive_ion_mobility_m2_per_vs,
                    config.positive_ion_reduced_mobility_stp_m2_per_vs,
                    dens,
                    config.ion_mobility_density_ratio_floor);
                double const mu_neg = ion_mobility(
                    config.ion_mobility_model,
                    config.negative_ion_mobility_m2_per_vs,
                    config.negative_ion_reduced_mobility_stp_m2_per_vs,
                    dens,
                    config.ion_mobility_density_ratio_floor);
                // The electron mobility entering sigma must match the one used
                // by the drift advection, or the implicit field relaxation and
                // the persisted conduction charge would disagree.
                double const mu_e = ion_mobility(
                    config.electron_mobility_model,
                    config.electron_mobility_m2_per_vs,
                    config.electron_reduced_mobility_stp_m2_per_vs,
                    dens,
                    config.ion_mobility_density_ratio_floor);
                double const value = qe * (
                    mu_e * amrex::max(ne(i, j, k), 0.0)
                    + mu_pos * amrex::max(np(i, j, k), 0.0)
                    + mu_neg * amrex::max(nn(i, j, k), 0.0));
                sigma(i, j, k) = amrex::max(value, 0.0);
                tau(i, j, k) = (sigma(i, j, k) > 0.0) ? eps0 / sigma(i, j, k) : 1.0e300;
            });
    }
    ComputeFluidChargeDensity();
}

void LowEnergyFluidState::ComputeFluidChargeDensity()
{
    for (amrex::MFIter mfi(*m_rho_fluid, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const ne = m_ne_low->const_array(mfi);
        auto const np = m_n_pos->const_array(mfi);
        auto const nn = m_n_neg->const_array(mfi);
        auto const rho = m_rho_fluid->array(mfi);
        amrex::ParallelFor(
            bx,
            [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                rho(i, j, k) = qe * (
                    amrex::max(np(i, j, k), 0.0)
                    - amrex::max(nn(i, j, k), 0.0)
                    - amrex::max(ne(i, j, k), 0.0));
            });
    }
}

}  // namespace rrea
