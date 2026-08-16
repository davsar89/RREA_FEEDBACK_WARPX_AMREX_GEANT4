#include "rrea/LowEnergyFluidState.H"

#include "rrea/RreaConstants.H"
#include "rrea/RreaFieldHandoff.H"
#include "rrea/RreaInteractionTables.H"

#include <AMReX_Array4.H>
#include <AMReX_BLProfiler.H>
#include <AMReX_MFIter.H>
#include <AMReX_ParallelDescriptor.H>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace rrea {

namespace {

struct FaceMobilityParams {
    bool reduced = false;
    double absolute = 0.0;
    double reduced_mobility = 0.0;
    double floor = 1.0;
};

FaceMobilityParams face_mobility_params(
    std::string const& model,
    double absolute,
    double reduced,
    double floor)
{
    return FaceMobilityParams{
        model == "reduced_stp_density_scaled", absolute, reduced, floor};
}

// density_ratio MUST be relative to Loschmidt (dry air, 0 C, 1 atm), because
// that is the density a REDUCED mobility is defined at.  It is deliberately a
// different ratio from the one the Monte Carlo uses, which is relative to the
// density the transport tables were generated at; the two differ by 7 percent.
// RreaWarpXCoupling::MobilityDensityRatioAtZ is the only correct source.
double face_mobility(FaceMobilityParams const& params, double density_ratio)
{
    return params.reduced
        ? params.reduced_mobility / std::max(density_ratio, params.floor)
        : params.absolute;
}

double fluid_cell_volume_rz(amrex::Geometry const& geom, int i)
{
    auto const dx = geom.CellSizeArray();
    int const radial_lo = geom.Domain().smallEnd(0);
    double const r_lo = geom.ProbLo(0)
        + static_cast<double>(i - radial_lo) * dx[0];
    double const r_hi = r_lo + dx[0];
#if (AMREX_SPACEDIM >= 2)
    double const dz = dx[1];
#else
    double const dz = 1.0;
#endif
    return pi * std::max(r_hi * r_hi - r_lo * r_lo, 0.0) * dz;
}

double fluid_r_center(amrex::Geometry const& geom, int i)
{
    int const radial_lo = geom.Domain().smallEnd(0);
    return geom.ProbLo(0)
        + (static_cast<double>(i - radial_lo) + 0.5) * geom.CellSize(0);
}

double fluid_z_center(amrex::Geometry const& geom, int j)
{
#if (AMREX_SPACEDIM >= 2)
    int const axial_lo = geom.Domain().smallEnd(1);
    return geom.ProbLo(1)
        + (static_cast<double>(j - axial_lo) + 0.5) * geom.CellSize(1);
#else
    amrex::ignore_unused(geom, j);
    return 0.0;
#endif
}

double checked_density_ratio(
    amrex::Array4<amrex::Real const> const& density,
    int i,
    int j,
    int k,
    double fallback)
{
    double const value = static_cast<double>(density(i, j, k));
    if (!std::isfinite(value) || value <= 0.0) {
        return fallback > 0.0 ? fallback : 1.0;
    }
    return value;
}

} // namespace

void LowEnergyFluidState::ValidateCarrierTransportConfig(
    LowEnergyFluidConfig const& config,
    bool require_drift_cfl)
{
    auto valid_model = [](std::string const& model, bool allow_table) {
        return model == "absolute" || model == "reduced_stp_density_scaled"
            || (allow_table && model == "en_table_flux_v1");
    };
    auto positive = [](double value) {
        return std::isfinite(value) && value > 0.0;
    };
    auto check = [&](char const* species,
                     std::string const& model,
                     double absolute,
                     double reduced,
                     bool allow_table = false) {
        if (!valid_model(model, allow_table)) {
            throw std::runtime_error(
                std::string("enabled ") + species
                + " carrier has invalid mobility model: " + model);
        }
        if (model == "en_table_flux_v1") {
            // The scalar constants are unused: the caller-evaluated cell
            // mobility field carries the closure and is validated where it
            // is bound.
            return;
        }
        double const selected = model == "absolute" ? absolute : reduced;
        if (!positive(selected)) {
            throw std::runtime_error(
                std::string("enabled ") + species
                + " carrier requires a positive finite mobility");
        }
    };
    bool const drift_ions = config.ion_drift_enable;
    bool const drift_electrons = config.electron_drift_enable;
    if (!drift_ions && !drift_electrons) {
        return;
    }
    if (drift_ions) {
        check(
            "positive-ion",
            config.ion_mobility_model,
            config.positive_ion_mobility_m2_per_vs,
            config.positive_ion_reduced_mobility_stp_m2_per_vs);
        check(
            "negative-ion",
            config.ion_mobility_model,
            config.negative_ion_mobility_m2_per_vs,
            config.negative_ion_reduced_mobility_stp_m2_per_vs);
    }
    if (drift_electrons) {
        check(
            "low-energy-electron",
            config.electron_mobility_model,
            config.electron_mobility_m2_per_vs,
            config.electron_reduced_mobility_stp_m2_per_vs,
            /*allow_table=*/true);
    }
    bool const uses_reduced =
        (drift_ions
         && config.ion_mobility_model == "reduced_stp_density_scaled")
        || (drift_electrons
            && config.electron_mobility_model == "reduced_stp_density_scaled");
    if (uses_reduced
        && (!positive(config.ion_mobility_density_ratio_floor)
            || !positive(config.transport_density_ratio))) {
        throw std::runtime_error(
            "density-scaled carrier mobility requires positive density ratios");
    }
    if (require_drift_cfl
        && (!std::isfinite(config.ion_drift_cfl)
        || config.ion_drift_cfl <= 0.0
        || config.ion_drift_cfl > 1.0)) {
        throw std::runtime_error("rrea.ion_drift_cfl must be finite and in (0, 1]");
    }
}

void LowEnergyFluidState::PrepareImplicitCarrierDrift(
    amrex::Geometry const& geom,
    LowEnergyFluidConfig const& config,
    amrex::MultiFab const* density_ratio)
{
    BL_PROFILE("LowEnergyFluidState::PrepareImplicitCarrierDrift");
    ValidateCarrierTransportConfig(config, true);
    if (m_n_pos->nGrow() < 1 || m_n_neg->nGrow() < 1 || m_ne_low->nGrow() < 1) {
        throw std::runtime_error(
            "implicit carrier drift requires low-energy fluid fields with one grow cell");
    }
    if (!m_drift_old_pos) {
        m_drift_old_pos = std::make_unique<amrex::MultiFab>(
            m_n_pos->boxArray(), m_n_pos->DistributionMap(), 1, 1);
        m_drift_old_neg = std::make_unique<amrex::MultiFab>(
            m_n_neg->boxArray(), m_n_neg->DistributionMap(), 1, 1);
        m_drift_old_ele = std::make_unique<amrex::MultiFab>(
            m_ne_low->boxArray(), m_ne_low->DistributionMap(), 1, 1);
        m_drift_den_g = std::make_unique<amrex::MultiFab>(
            m_n_pos->boxArray(), m_n_pos->DistributionMap(), 1, 1);
    }
    amrex::MultiFab::Copy(*m_drift_old_pos, *m_n_pos, 0, 0, 1, 1);
    amrex::MultiFab::Copy(*m_drift_old_neg, *m_n_neg, 0, 0, 1, 1);
    amrex::MultiFab::Copy(*m_drift_old_ele, *m_ne_low, 0, 0, 1, 1);
    m_drift_old_pos->FillBoundary(geom.periodicity());
    m_drift_old_neg->FillBoundary(geom.periodicity());
    m_drift_old_ele->FillBoundary(geom.periodicity());
    m_drift_den_g->setVal(config.transport_density_ratio);
    if (density_ratio != nullptr) {
        amrex::MultiFab::Copy(*m_drift_den_g, *density_ratio, 0, 0, 1, 0);
    }
    m_drift_den_g->FillBoundary(geom.periodicity());
    m_implicit_drift_prepared = true;
}

void LowEnergyFluidState::BuildImplicitFaceTransport(
    amrex::Geometry const& geom,
    amrex::Array<amrex::MultiFab const*, AMREX_SPACEDIM> const& face_efield,
    LowEnergyFluidConfig const& config,
    amrex::Array<amrex::MultiFab*, AMREX_SPACEDIM> const& face_sigma,
    amrex::Array<amrex::MultiFab*, AMREX_SPACEDIM> const& face_number_flux,
    amrex::Array<amrex::MultiFab*, AMREX_SPACEDIM> const& face_donor,
    amrex::MultiFab const* electron_mobility_cell)
{
    BL_PROFILE("LowEnergyFluidState::BuildImplicitFaceTransport");
    if (!m_implicit_drift_prepared) {
        throw std::runtime_error(
            "BuildImplicitFaceTransport requires PrepareImplicitCarrierDrift");
    }
    ValidateCarrierTransportConfig(config, true);
    bool const electron_mobility_from_field = config.electron_drift_enable
        && config.electron_mobility_model == "en_table_flux_v1";
    if (electron_mobility_from_field != (electron_mobility_cell != nullptr)) {
        throw std::runtime_error(
            "en_table_flux_v1 face transport requires exactly its evaluated "
            "electron-mobility cell field (and no other model may bind one)");
    }
    if (electron_mobility_from_field) {
        // The face average reads the neighbor cell across box seams, so the
        // supplied field must carry filled ghost values; never turn a NaN
        // into zero silently.
        if (electron_mobility_cell->nGrow() < 1) {
            throw std::runtime_error(
                "en_table_flux_v1 electron-mobility field needs >= 1 ghost cell");
        }
        if (electron_mobility_cell->contains_nan(0, 1, 1, false)
            || electron_mobility_cell->min(0, 1, false) < 0.0) {
            throw std::runtime_error(
                "en_table_flux_v1 electron-mobility field must be finite and "
                "non-negative including ghost cells");
        }
    }
    std::array<FaceMobilityParams, 3> const mobility = {
        face_mobility_params(
            config.ion_mobility_model,
            config.positive_ion_mobility_m2_per_vs,
            config.positive_ion_reduced_mobility_stp_m2_per_vs,
            config.ion_mobility_density_ratio_floor),
        face_mobility_params(
            config.ion_mobility_model,
            config.negative_ion_mobility_m2_per_vs,
            config.negative_ion_reduced_mobility_stp_m2_per_vs,
            config.ion_mobility_density_ratio_floor),
        face_mobility_params(
            config.electron_mobility_model,
            config.electron_mobility_m2_per_vs,
            config.electron_reduced_mobility_stp_m2_per_vs,
            config.ion_mobility_density_ratio_floor)};
    bool const enabled[3] = {
        config.ion_drift_enable,
        config.ion_drift_enable,
        config.electron_drift_enable};
    auto const domain = geom.Domain();
#if (AMREX_SPACEDIM >= 2)
    bool const periodic_z = geom.isPeriodic(1);
#endif

    for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
        if (face_sigma[dir] == nullptr || face_number_flux[dir] == nullptr
            || face_donor[dir] == nullptr || face_efield[dir] == nullptr
            || face_sigma[dir]->nComp() != 1
            || face_number_flux[dir]->nComp() != 3
            || face_donor[dir]->nComp() != 3) {
            throw std::runtime_error("invalid implicit face-transport binding");
        }
        face_sigma[dir]->setVal(0.0);
        face_number_flux[dir]->setVal(0.0);
        face_donor[dir]->setVal(0.0);
        for (amrex::MFIter mfi(*face_sigma[dir], amrex::TilingIfNotGPU());
             mfi.isValid(); ++mfi) {
            auto const bx = mfi.tilebox();
            auto const pos = m_drift_old_pos->const_array(mfi);
            auto const neg = m_drift_old_neg->const_array(mfi);
            auto const ele = m_drift_old_ele->const_array(mfi);
            auto const density_ratio = m_drift_den_g->const_array(mfi);
            auto const mu_e_cell = electron_mobility_from_field
                ? electron_mobility_cell->const_array(mfi)
                : amrex::Array4<amrex::Real const>{};
            auto const e = face_efield[dir]->const_array(mfi);
            auto const sigma = face_sigma[dir]->array(mfi);
            auto const flux = face_number_flux[dir]->array(mfi);
            auto const donor = face_donor[dir]->array(mfi);
            amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
                auto carrier_density = [&](int species, int ii, int jj) {
                    if (species == 0) {
                        return std::max(static_cast<double>(pos(ii, jj, k)), 0.0);
                    }
                    if (species == 1) {
                        return std::max(static_cast<double>(neg(ii, jj, k)), 0.0);
                    }
                    return std::max(static_cast<double>(ele(ii, jj, k)), 0.0);
                };
                auto carrier_mobility = [&](int species, int ii, int jj) {
                    // en_table_flux_v1: the caller-evaluated cell mobility is
                    // the single electron source for BOTH the number flux and
                    // the face conductivity below; ions keep their models.
                    if (species == 2 && electron_mobility_from_field) {
                        return std::max(
                            static_cast<double>(mu_e_cell(ii, jj, k)), 0.0);
                    }
                    return face_mobility(
                        mobility[static_cast<std::size_t>(species)],
                        checked_density_ratio(
                            density_ratio,
                            ii,
                            jj,
                            k,
                            config.transport_density_ratio));
                };

                double sigma_value = 0.0;
                for (int species = 0; species < 3; ++species) {
                    if (!enabled[species]) {
                        continue;
                    }
                    bool has_lo = true;
                    bool has_hi = true;
                    double n_lo = 0.0;
                    double n_hi = 0.0;
                    double mu_lo = 0.0;
                    double mu_hi = 0.0;
                    if (dir == 0) {
                        if (i <= domain.smallEnd(0)) {
                            has_lo = false;
                            has_hi = false;
                        } else if (i > domain.bigEnd(0)) {
                            has_hi = false;
                            n_lo = carrier_density(species, i - 1, j);
                            mu_lo = carrier_mobility(species, i - 1, j);
                        } else {
                            n_lo = carrier_density(species, i - 1, j);
                            n_hi = carrier_density(species, i, j);
                            mu_lo = carrier_mobility(species, i - 1, j);
                            mu_hi = carrier_mobility(species, i, j);
                        }
                    }
#if (AMREX_SPACEDIM >= 2)
                    else if (!periodic_z && j <= domain.smallEnd(1)) {
                        has_lo = false;
                        n_hi = carrier_density(species, i, domain.smallEnd(1));
                        mu_hi = carrier_mobility(species, i, domain.smallEnd(1));
                    } else if (!periodic_z && j > domain.bigEnd(1)) {
                        has_hi = false;
                        n_lo = carrier_density(species, i, domain.bigEnd(1));
                        mu_lo = carrier_mobility(species, i, domain.bigEnd(1));
                    } else {
                        n_lo = carrier_density(species, i, j - 1);
                        n_hi = carrier_density(species, i, j);
                        mu_lo = carrier_mobility(species, i, j - 1);
                        mu_hi = carrier_mobility(species, i, j);
                    }
#endif
                    if (!has_lo && !has_hi) {
                        continue;
                    }
                    double const mu_face = has_lo && has_hi
                        ? 0.5 * (mu_lo + mu_hi)
                        : (has_lo ? mu_lo : mu_hi);
                    double const e_face = static_cast<double>(e(i, j, k));
                    double const charge_sign = species == 0 ? 1.0 : -1.0;
                    double const velocity = charge_sign * mu_face * e_face;
                    double donor_density = 0.0;
                    double donor_code = 0.0;
                    if (velocity > 0.0 && has_lo) {
                        donor_density = n_lo;
                        donor_code = -1.0;
                    } else if (velocity < 0.0 && has_hi) {
                        donor_density = n_hi;
                        donor_code = 1.0;
                    } else if (velocity == 0.0 && has_lo && has_hi) {
                        // The zero-field Jacobian has no unique upwind donor;
                        // use the symmetric density until Picard establishes a
                        // sign.  Physical flux is still exactly zero.
                        donor_density = 0.5 * (n_lo + n_hi);
                    } else {
                        // Absorbing physical boundaries supply no inflow.
                        continue;
                    }
                    flux(i, j, k, species) = velocity * donor_density;
                    donor(i, j, k, species) = donor_code;
                    sigma_value += qe * mu_face * donor_density;
                }
                sigma(i, j, k) = sigma_value;
            });
        }
        face_sigma[dir]->OverrideSync(geom.periodicity());
        face_number_flux[dir]->OverrideSync(geom.periodicity());
        face_donor[dir]->OverrideSync(geom.periodicity());
    }
}

void LowEnergyFluidState::ApplyImplicitCarrierDrift(
    double dt,
    amrex::Geometry const& geom,
    amrex::Array<amrex::MultiFab const*, AMREX_SPACEDIM> const& face_number_flux,
    LowEnergyFluidConfig const& config,
    amrex::MultiFab const* density_ratio,
    bool collect_center_diagnostics)
{
    BL_PROFILE("LowEnergyFluidState::ApplyImplicitCarrierDrift");
    if (!m_implicit_drift_prepared) {
        throw std::runtime_error(
            "ApplyImplicitCarrierDrift requires PrepareImplicitCarrierDrift");
    }
    if (!std::isfinite(dt) || dt <= 0.0) {
        throw std::runtime_error(
            "implicit carrier drift requires finite, positive dt");
    }
    ValidateCarrierTransportConfig(config, true);
    bool const enabled[3] = {
        config.ion_drift_enable,
        config.ion_drift_enable,
        config.electron_drift_enable};
    auto const dx = geom.CellSizeArray();
    double local_max_outflow_rate = 0.0;
    double local_max_speed = 0.0;
    for (amrex::MFIter mfi(*m_n_pos, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const pos = m_drift_old_pos->const_array(mfi);
        auto const neg = m_drift_old_neg->const_array(mfi);
        auto const ele = m_drift_old_ele->const_array(mfi);
        auto const flux_r = face_number_flux[0]->const_array(mfi);
#if (AMREX_SPACEDIM >= 2)
        auto const flux_z = face_number_flux[1]->const_array(mfi);
#endif
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
            int const radial_lo = geom.Domain().smallEnd(0);
            double const r_lo = geom.ProbLo(0)
                + static_cast<double>(i - radial_lo) * dx[0];
            double const r_hi = r_lo + dx[0];
#if (AMREX_SPACEDIM >= 2)
            double const dz = dx[1];
#else
            double const dz = 1.0;
#endif
            double const volume = fluid_cell_volume_rz(geom, i);
            double const shell_area = pi * std::max(r_hi * r_hi - r_lo * r_lo, 0.0);
            double const area_r_lo = 2.0 * pi * r_lo * dz;
            double const area_r_hi = 2.0 * pi * r_hi * dz;
            for (int species = 0; species < 3; ++species) {
                if (!enabled[species]) {
                    continue;
                }
                double const density = std::max(
                    static_cast<double>(species == 0 ? pos(i, j, k)
                        : (species == 1 ? neg(i, j, k) : ele(i, j, k))),
                    0.0);
                double outgoing =
                    std::max(static_cast<double>(flux_r(i + 1, j, k, species)), 0.0)
                        * area_r_hi
                    + std::max(-static_cast<double>(flux_r(i, j, k, species)), 0.0)
                        * area_r_lo;
#if (AMREX_SPACEDIM >= 2)
                outgoing += (
                    std::max(static_cast<double>(flux_z(i, j + 1, k, species)), 0.0)
                    + std::max(-static_cast<double>(flux_z(i, j, k, species)), 0.0))
                    * shell_area;
#endif
                if (density > 0.0) {
                    local_max_outflow_rate = std::max(
                        local_max_outflow_rate,
                        outgoing / (density * std::max(volume, 1.0e-300)));
                    // A face flux is velocity times the upwind donor density.
                    // Only outgoing faces use this cell as that donor; dividing
                    // an incoming flux by the recipient density can report an
                    // arbitrarily large non-physical speed at a sharp front.
                    auto note_outgoing_speed = [&](double outward_flux) {
                        local_max_speed = std::max(
                            local_max_speed,
                            std::max(outward_flux, 0.0) / density);
                    };
                    note_outgoing_speed(-static_cast<double>(
                        flux_r(i, j, k, species)));
                    note_outgoing_speed(static_cast<double>(
                        flux_r(i + 1, j, k, species)));
#if (AMREX_SPACEDIM >= 2)
                    note_outgoing_speed(-static_cast<double>(
                        flux_z(i, j, k, species)));
                    note_outgoing_speed(static_cast<double>(
                        flux_z(i, j + 1, k, species)));
#endif
                }
            }
        });
    }
    double maxima[2] = {local_max_outflow_rate, local_max_speed};
    amrex::ParallelDescriptor::ReduceRealMax(maxima, 2);
    double const max_outgoing_cfl = dt * maxima[0];
    double const cfl_roundoff = 64.0
        * static_cast<double>(std::numeric_limits<amrex::Real>::epsilon())
        * std::max(1.0, config.ion_drift_cfl);
    if (max_outgoing_cfl > config.ion_drift_cfl + cfl_roundoff) {
        throw std::runtime_error(
            "implicit full-step carrier drift violates multidimensional outgoing CFL: "
            + std::to_string(max_outgoing_cfl) + " > "
            + std::to_string(config.ion_drift_cfl));
    }
    m_last_carrier_drift.max_drift_speed_m_per_s = maxima[1];
    m_last_carrier_drift.cfl_dt_s = maxima[0] > 0.0
        ? config.ion_drift_cfl / maxima[0]
        : 1.0e300;
    m_last_carrier_drift.substeps = 1;
    m_last_carrier_drift.max_outgoing_cfl = max_outgoing_cfl;

    for (amrex::MFIter mfi(*m_n_pos, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const pos_old = m_drift_old_pos->const_array(mfi);
        auto const neg_old = m_drift_old_neg->const_array(mfi);
        auto const ele_old = m_drift_old_ele->const_array(mfi);
        auto const pos_new = m_n_pos->array(mfi);
        auto const neg_new = m_n_neg->array(mfi);
        auto const ele_new = m_ne_low->array(mfi);
        auto const rho_fluid = m_rho_fluid->array(mfi);
        auto const flux_r = face_number_flux[0]->const_array(mfi);
#if (AMREX_SPACEDIM >= 2)
        auto const flux_z = face_number_flux[1]->const_array(mfi);
#endif
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
            int const radial_lo = geom.Domain().smallEnd(0);
            double const r_lo = geom.ProbLo(0)
                + static_cast<double>(i - radial_lo) * dx[0];
            double const r_hi = r_lo + dx[0];
#if (AMREX_SPACEDIM >= 2)
            double const dz = dx[1];
#else
            double const dz = 1.0;
#endif
            double const volume = fluid_cell_volume_rz(geom, i);
            double const shell_area = pi * std::max(r_hi * r_hi - r_lo * r_lo, 0.0);
            double const area_r_lo = 2.0 * pi * r_lo * dz;
            double const area_r_hi = 2.0 * pi * r_hi * dz;
            auto old_density = [&](int species) {
                return static_cast<double>(species == 0 ? pos_old(i, j, k)
                    : (species == 1 ? neg_old(i, j, k) : ele_old(i, j, k)));
            };
            auto updated_density = [&](int species) {
                double const r_delta =
                    static_cast<double>(flux_r(i + 1, j, k, species)) * area_r_hi
                    - static_cast<double>(flux_r(i, j, k, species)) * area_r_lo;
#if (AMREX_SPACEDIM >= 2)
                double const z_delta = (
                    static_cast<double>(flux_z(i, j + 1, k, species))
                    - static_cast<double>(flux_z(i, j, k, species))) * shell_area;
#else
                double const z_delta = 0.0;
#endif
                return old_density(species)
                    - dt * (r_delta + z_delta) / std::max(volume, 1.0e-300);
            };
            if (enabled[0]) {
                pos_new(i, j, k) = updated_density(0);
                neg_new(i, j, k) = updated_density(1);
            }
            if (enabled[2]) {
                ele_new(i, j, k) = updated_density(2);
            }

            auto charge_current = [&](auto const& flux, int ii, int jj) {
                return qe * (
                    static_cast<double>(flux(ii, jj, k, 0))
                    - static_cast<double>(flux(ii, jj, k, 1))
                    - static_cast<double>(flux(ii, jj, k, 2)));
            };
            double current_delta =
                charge_current(flux_r, i + 1, j) * area_r_hi
                - charge_current(flux_r, i, j) * area_r_lo;
#if (AMREX_SPACEDIM >= 2)
            current_delta += (
                charge_current(flux_z, i, j + 1)
                - charge_current(flux_z, i, j)) * shell_area;
#endif
            rho_fluid(i, j, k) -=
                dt * current_delta / std::max(volume, 1.0e-300);
        });
    }

    double local_continuity_residual = 0.0;
    double local_min_density = 0.0;
    for (amrex::MFIter mfi(*m_n_pos, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const pos_old = m_drift_old_pos->const_array(mfi);
        auto const neg_old = m_drift_old_neg->const_array(mfi);
        auto const ele_old = m_drift_old_ele->const_array(mfi);
        auto const pos_new = m_n_pos->const_array(mfi);
        auto const neg_new = m_n_neg->const_array(mfi);
        auto const ele_new = m_ne_low->const_array(mfi);
        auto const flux_r = face_number_flux[0]->const_array(mfi);
#if (AMREX_SPACEDIM >= 2)
        auto const flux_z = face_number_flux[1]->const_array(mfi);
#endif
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
            int const radial_lo = geom.Domain().smallEnd(0);
            double const r_lo = geom.ProbLo(0)
                + static_cast<double>(i - radial_lo) * dx[0];
            double const r_hi = r_lo + dx[0];
#if (AMREX_SPACEDIM >= 2)
            double const dz = dx[1];
#else
            double const dz = 1.0;
#endif
            double const volume = fluid_cell_volume_rz(geom, i);
            double const shell_area = pi * std::max(r_hi * r_hi - r_lo * r_lo, 0.0);
            double const area_r_lo = 2.0 * pi * r_lo * dz;
            double const area_r_hi = 2.0 * pi * r_hi * dz;
            for (int species = 0; species < 3; ++species) {
                if (!enabled[species]) {
                    continue;
                }
                double const old_value = species == 0 ? pos_old(i, j, k)
                    : (species == 1 ? neg_old(i, j, k) : ele_old(i, j, k));
                double const actual = species == 0 ? pos_new(i, j, k)
                    : (species == 1 ? neg_new(i, j, k) : ele_new(i, j, k));
                local_min_density = std::min(local_min_density, actual);
                double const r_delta =
                    static_cast<double>(flux_r(i + 1, j, k, species)) * area_r_hi
                    - static_cast<double>(flux_r(i, j, k, species)) * area_r_lo;
#if (AMREX_SPACEDIM >= 2)
                double const z_delta = (
                    static_cast<double>(flux_z(i, j + 1, k, species))
                    - static_cast<double>(flux_z(i, j, k, species))) * shell_area;
#else
                double const z_delta = 0.0;
#endif
                double const change = dt * (r_delta + z_delta)
                    / std::max(volume, 1.0e-300);
                double const expected = old_value - change;
                double const scale = std::max(
                    std::abs(old_value) + std::abs(change) + std::abs(actual),
                    std::numeric_limits<double>::min());
                local_continuity_residual = std::max(
                    local_continuity_residual,
                    std::abs(actual - expected) / scale);
            }
        });
    }
    amrex::ParallelDescriptor::ReduceRealMax(local_continuity_residual);
    amrex::ParallelDescriptor::ReduceRealMin(local_min_density);
    m_last_carrier_drift.max_normalized_continuity_residual =
        local_continuity_residual;
    double const continuity_tolerance = 512.0
        * static_cast<double>(std::numeric_limits<amrex::Real>::epsilon());
    if (local_min_density < 0.0) {
        throw std::runtime_error(
            "implicit carrier update produced negative density despite CFL gate");
    }
    if (local_continuity_residual > continuity_tolerance) {
        throw std::runtime_error(
            "implicit carrier finite-volume continuity identity failed: "
            + std::to_string(local_continuity_residual));
    }
    m_implicit_drift_prepared = false;
    CollectCarrierDriftCenterDiagnostics(
        geom, config, density_ratio, collect_center_diagnostics);
}

void LowEnergyFluidState::CollectCarrierDriftCenterDiagnostics(
    amrex::Geometry const& geom,
    LowEnergyFluidConfig const& config,
    amrex::MultiFab const* density_ratio,
    bool collect_center_diagnostics)
{
    if (!collect_center_diagnostics && m_positive_ion_initial_center_set) {
        return;
    }
    BL_PROFILE("LowEnergyFluidState::CollectCarrierDriftCenterDiagnostics");
    FaceMobilityParams const positive_mobility = face_mobility_params(
        config.ion_mobility_model,
        config.positive_ion_mobility_m2_per_vs,
        config.positive_ion_reduced_mobility_stp_m2_per_vs,
        config.ion_mobility_density_ratio_floor);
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
        auto const den = density_ratio
            ? density_ratio->const_array(mfi)
            : amrex::Array4<amrex::Real const>{};
        bool const has_density = density_ratio != nullptr;
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
            double const volume = fluid_cell_volume_rz(geom, i);
            double const p = std::max(static_cast<double>(pos(i, j, k)), 0.0) * volume;
            double const n = std::max(static_cast<double>(neg(i, j, k)), 0.0) * volume;
            pos_count += p;
            neg_count += n;
            pos_r += p * fluid_r_center(geom, i);
            pos_z += p * fluid_z_center(geom, j);
            neg_r += n * fluid_r_center(geom, i);
            neg_z += n * fluid_z_center(geom, j);
            double const dens = has_density
                ? std::max(static_cast<double>(den(i, j, k)), 1.0e-300)
                : config.transport_density_ratio;
            pos_density_ratio += p * dens;
            pos_mu += p * face_mobility(positive_mobility, dens);
        });
    }
    double sums[8] = {
        pos_count, neg_count, pos_r, pos_z,
        neg_r, neg_z, pos_density_ratio, pos_mu};
    amrex::ParallelDescriptor::ReduceRealSum(sums, 8);
    pos_count = sums[0];
    neg_count = sums[1];
    if (pos_count > 0.0) {
        m_last_carrier_drift.positive_ion_center_r_m = sums[2] / pos_count;
        m_last_carrier_drift.positive_ion_center_z_m = sums[3] / pos_count;
        if (!m_positive_ion_initial_center_set) {
            m_positive_ion_initial_center_z_m =
                m_last_carrier_drift.positive_ion_center_z_m;
            m_positive_ion_initial_center_set = true;
        }
        m_last_carrier_drift.positive_ion_initial_center_z_m =
            m_positive_ion_initial_center_z_m;
        m_last_carrier_drift.positive_ion_drift_z_m =
            m_last_carrier_drift.positive_ion_center_z_m
            - m_positive_ion_initial_center_z_m;
        m_last_carrier_drift.density_ratio_at_positive_ion_center =
            sums[6] / pos_count;
        m_last_carrier_drift.mu_pos_at_positive_ion_center_m2_per_vs =
            sums[7] / pos_count;
    }
    if (neg_count > 0.0) {
        m_last_carrier_drift.negative_ion_center_r_m = sums[4] / neg_count;
        m_last_carrier_drift.negative_ion_center_z_m = sums[5] / neg_count;
    }
}

void BuildElectronClosureCellFields(
    amrex::Geometry const& geom,
    amrex::MultiFab const& efield_x_cell,
    amrex::MultiFab const& efield_z_cell,
    amrex::MultiFab const* density_ratio,
    double scalar_density_ratio,
    LowEnergyElectronClosure const& closure,
    amrex::MultiFab* mu_e_cell,
    amrex::MultiFab* nu_att_cell,
    LowEnergyClosureFieldDiagnostics& diagnostics)
{
    BL_PROFILE("rrea::BuildElectronClosureCellFields");
    if (!closure.Loaded()) {
        throw std::runtime_error(
            "BuildElectronClosureCellFields requires a loaded electron closure");
    }
    if (mu_e_cell == nullptr && nu_att_cell == nullptr) {
        throw std::runtime_error(
            "BuildElectronClosureCellFields needs at least one output field");
    }
    for (amrex::MultiFab* field : {mu_e_cell, nu_att_cell}) {
        if (field == nullptr) {
            continue;
        }
        if (field->nGrow() < 1) {
            throw std::runtime_error(
                "closure cell fields need >= 1 ghost cell for the face stencil");
        }
        // Defines the never-read out-of-domain ghosts so downstream
        // finite-value validation sees a fully initialized field.
        field->setVal(0.0);
    }
    for (amrex::MFIter mfi(efield_z_cell, amrex::TilingIfNotGPU());
         mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const er = efield_x_cell.const_array(mfi);
        auto const ez = efield_z_cell.const_array(mfi);
        auto const den = density_ratio
            ? density_ratio->const_array(mfi)
            : amrex::Array4<amrex::Real const>{};
        bool const has_density = density_ratio != nullptr;
        auto const mu = mu_e_cell != nullptr
            ? mu_e_cell->array(mfi)
            : amrex::Array4<amrex::Real>{};
        auto const nu = nu_att_cell != nullptr
            ? nu_att_cell->array(mfi)
            : amrex::Array4<amrex::Real>{};
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
            double const chi = has_density
                ? static_cast<double>(den(i, j, k))
                : scalar_density_ratio;
            double const e_mag = std::hypot(
                static_cast<double>(er(i, j, k)),
                static_cast<double>(ez(i, j, k)));
            if (!std::isfinite(chi) || !(chi > 0.0)
                || !std::isfinite(e_mag)) {
                ++diagnostics.invalid_cells;
                return;
            }
            // The complete local |E| and the actual positive neutral density
            // -- never a face-normal component, never the mobility floor.
            double const en_td =
                e_mag * 1.0e21 / (chi * n_loschmidt_m3);
            RreaClosureRangeStatus status{};
            auto const coefficients = closure.Evaluate(en_td, status);
            switch (status) {
            case RreaClosureRangeStatus::HeldBelow:
                ++diagnostics.held_below_cells;
                break;
            case RreaClosureRangeStatus::AboveRange:
                ++diagnostics.above_range_cells;
                break;
            case RreaClosureRangeStatus::Invalid:
                ++diagnostics.invalid_cells;
                return;
            case RreaClosureRangeStatus::InRange:
                break;
            }
            diagnostics.min_en_td = std::min(diagnostics.min_en_td, en_td);
            diagnostics.max_en_td = std::max(diagnostics.max_en_td, en_td);
            if (mu_e_cell != nullptr) {
                mu(i, j, k) = static_cast<amrex::Real>(
                    static_cast<double>(coefficients.k0_flux_ref_m2_per_vs)
                    / chi);
            }
            if (nu_att_cell != nullptr) {
                nu(i, j, k) = static_cast<amrex::Real>(
                    static_cast<double>(coefficients.nu3_ref_per_s)
                    * chi * chi);
            }
        });
    }
    for (amrex::MultiFab* field : {mu_e_cell, nu_att_cell}) {
        if (field != nullptr) {
            field->FillBoundary(geom.periodicity());
        }
    }
}

} // namespace rrea
