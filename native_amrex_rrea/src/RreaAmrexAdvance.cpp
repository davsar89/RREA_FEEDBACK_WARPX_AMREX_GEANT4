#include "rrea/RreaAmrexAdvance.H"

#include "rrea/RreaConstants.H"
#include "rrea/RreaFieldHandoff.H"
#include "rrea/RreaInteractionTables.H"

#include <AMReX_Array4.H>
#include <AMReX_MFIter.H>
#include <AMReX_ParallelDescriptor.H>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace rrea {

namespace {

double cell_volume_rz(amrex::Geometry const& geom, int i)
{
    auto const dx = geom.CellSizeArray();
    auto const plo = geom.ProbLoArray();
    int const radial_lo = geom.Domain().smallEnd(0);
    double const r_lo = plo[0]
        + static_cast<double>(i - radial_lo) * dx[0];
    double const r_hi = r_lo + dx[0];
#if (AMREX_SPACEDIM >= 2)
    double const dz = dx[1];
#else
    double const dz = 1.0;
#endif
    return pi * std::max(r_hi * r_hi - r_lo * r_lo, 0.0) * dz;
}

double integrate_charge(
    amrex::MultiFab const& rho_c_per_m3,
    amrex::Geometry const& geom)
{
    double charge_c = 0.0;
    for (amrex::MFIter mfi(rho_c_per_m3, amrex::TilingIfNotGPU());
         mfi.isValid(); ++mfi) {
        auto const bx = mfi.tilebox();
        auto const rho = rho_c_per_m3.const_array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
            amrex::ignore_unused(j, k);
            charge_c += static_cast<double>(rho(i, j, k))
                * cell_volume_rz(geom, i);
        });
    }
    return charge_c;
}

using FaceFabArray =
    amrex::Array<std::unique_ptr<amrex::MultiFab>, AMREX_SPACEDIM>;

FaceFabArray make_face_fields(
    amrex::BoxArray const& cell_ba,
    amrex::DistributionMapping const& dm,
    int ncomp)
{
    FaceFabArray fields;
    for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
        amrex::BoxArray face_ba = cell_ba;
        face_ba.surroundingNodes(dir);
        fields[dir] = std::make_unique<amrex::MultiFab>(face_ba, dm, ncomp, 0);
        fields[dir]->setVal(0.0);
    }
    return fields;
}

struct FaceTransportConvergence {
    double normalized_current_change = 0.0;
    amrex::Long donor_changes = 0;
    double global_current_scale = 0.0;
};

FaceTransportConvergence compare_face_transport(
    amrex::Vector<FaceFabArray> const& old_flux,
    amrex::Vector<FaceFabArray> const& new_flux,
    amrex::Vector<FaceFabArray> const& old_donor,
    amrex::Vector<FaceFabArray> const& new_donor)
{
    double local_max_current = 0.0;
    double local_max_current_change = 0.0;
    double local_max_species_current = 0.0;
    for (int lev = 0; lev < static_cast<int>(old_flux.size()); ++lev) {
        for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
            auto const& old_face = *old_flux[lev][dir];
            for (amrex::MFIter mfi(old_face, amrex::TilingIfNotGPU());
                 mfi.isValid(); ++mfi) {
                auto const bx = mfi.tilebox();
                auto const old_values = old_face.const_array(mfi);
                auto const new_values = new_flux[lev][dir]->const_array(mfi);
                amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
                    double old_j = 0.0;
                    double new_j = 0.0;
                    for (int species = 0; species < 3; ++species) {
                        double const charge_sign = species == 0 ? 1.0 : -1.0;
                        double const old_species = qe
                            * static_cast<double>(old_values(i, j, k, species));
                        double const new_species = qe
                            * static_cast<double>(new_values(i, j, k, species));
                        old_j += charge_sign * old_species;
                        new_j += charge_sign * new_species;
                        local_max_species_current = std::max(
                            local_max_species_current,
                            std::max(std::abs(old_species), std::abs(new_species)));
                    }
                    local_max_current = std::max(
                        local_max_current,
                        std::max(std::abs(old_j), std::abs(new_j)));
                    local_max_current_change = std::max(
                        local_max_current_change, std::abs(new_j - old_j));
                });
            }
        }
    }
    double maxima[3] = {
        local_max_current,
        local_max_current_change,
        local_max_species_current};
    amrex::ParallelDescriptor::ReduceRealMax(maxima, 3);
    double const global_current_scale = std::max(maxima[0], maxima[2]);
    double const current_floor = 128.0
        * static_cast<double>(std::numeric_limits<amrex::Real>::epsilon())
        * global_current_scale;
    amrex::Long local_donor_changes = 0;
    for (int lev = 0; lev < static_cast<int>(old_flux.size()); ++lev) {
        for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
            auto const& old_face = *old_flux[lev][dir];
            for (amrex::MFIter mfi(old_face, amrex::TilingIfNotGPU());
                 mfi.isValid(); ++mfi) {
                auto const bx = mfi.tilebox();
                auto const old_values = old_face.const_array(mfi);
                auto const new_values = new_flux[lev][dir]->const_array(mfi);
                auto const old_codes = old_donor[lev][dir]->const_array(mfi);
                auto const new_codes = new_donor[lev][dir]->const_array(mfi);
                amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
                    for (int species = 0; species < 3; ++species) {
                        double const material_current = qe * std::max(
                            std::abs(static_cast<double>(old_values(i, j, k, species))),
                            std::abs(static_cast<double>(new_values(i, j, k, species))));
                        if (material_current > current_floor
                            && old_codes(i, j, k, species)
                                != new_codes(i, j, k, species)) {
                            ++local_donor_changes;
                        }
                    }
                });
            }
        }
    }
    amrex::ParallelDescriptor::ReduceLongSum(local_donor_changes);
    return FaceTransportConvergence{
        maxima[1] / std::max(
            std::max(maxima[0], current_floor),
            std::numeric_limits<double>::min()),
        local_donor_changes,
        global_current_scale};
}

void copy_face_transport(
    amrex::Vector<FaceFabArray> const& source,
    amrex::Vector<FaceFabArray>& destination,
    int ncomp)
{
    for (int lev = 0; lev < static_cast<int>(source.size()); ++lev) {
        for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
            amrex::MultiFab::Copy(
                *destination[lev][dir], *source[lev][dir], 0, 0, ncomp, 0);
        }
    }
}

struct PostDriftIdentityDiagnostics {
    double normalized_face_current_residual = 0.0;
    double face_current_absolute_residual_at_max = 0.0;
    double face_current_scale_at_max = 0.0;
    double transport_current_at_max = 0.0;
    double operator_current_at_max = 0.0;
    double face_current_allowed_absolute_at_max = 0.0;
    double face_current_material_floor = 0.0;
    double normalized_charge_continuity_residual = 0.0;
    double charge_continuity_absolute_residual_at_max = 0.0;
    double charge_continuity_scale_at_max = 0.0;
    double weighted_gauss_residual = 0.0;
    double weighted_gauss_scale = 0.0;
};

PostDriftIdentityDiagnostics verify_post_drift_identities(
    amrex::Vector<RreaAmrexLevelBinding> const& levels,
    amrex::Vector<std::unique_ptr<LowEnergyFluidState>> const& fluids,
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> const& rho_pre,
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> const& rho_external,
    amrex::Vector<FaceFabArray> const& face_sigma,
    amrex::Vector<FaceFabArray> const& face_efield,
    amrex::Vector<FaceFabArray> const& face_number_flux,
    double global_face_current_scale,
    double dt_s)
{
    double local_face_current_residual = 0.0;
    double local_face_current_absolute_residual_at_max = 0.0;
    double local_face_current_scale_at_max = 0.0;
    double local_transport_current_at_max = 0.0;
    double local_operator_current_at_max = 0.0;
    double local_face_current_allowed_absolute_at_max = 0.0;
    double local_continuity_residual = 0.0;
    double local_continuity_absolute_residual_at_max = 0.0;
    double local_continuity_scale_at_max = 0.0;
    double local_weighted_gauss_residual = 0.0;
    double local_weighted_gauss_scale = 0.0;
    int local_nonfinite_face_current = 0;
    int local_nonfinite_continuity = 0;
    int local_nonfinite_gauss = 0;
    double const real_epsilon =
        static_cast<double>(std::numeric_limits<amrex::Real>::epsilon());
    double const identity_tolerance = 1024.0 * real_epsilon;
    double const material_current_floor =
        128.0 * real_epsilon * global_face_current_scale;
    double const minimum_normal =
        static_cast<double>(std::numeric_limits<amrex::Real>::min());
    constexpr double underflow_roundoff_factor = 8.0;
    if (!std::isfinite(global_face_current_scale)
        || global_face_current_scale < 0.0
        || !std::isfinite(material_current_floor)) {
        local_nonfinite_face_current = 1;
    }

    for (int lev = 0; lev < static_cast<int>(levels.size()); ++lev) {
        auto const& level = levels[lev];
        auto const& geom = level.geom;
        auto const dx = geom.CellSizeArray();
        auto const plo = geom.ProbLoArray();
        int const radial_lo = geom.Domain().smallEnd(0);

        // The physical current reconstructed from the species fluxes must be
        // the same current represented by sigma*E in the elliptic operator.
        for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
            auto const& sigma_face = *face_sigma[lev][dir];
            for (amrex::MFIter mfi(sigma_face, amrex::TilingIfNotGPU());
                 mfi.isValid(); ++mfi) {
                auto const bx = mfi.tilebox();
                auto const sigma = sigma_face.const_array(mfi);
                auto const efield = face_efield[lev][dir]->const_array(mfi);
                auto const flux = face_number_flux[lev][dir]->const_array(mfi);
                amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
                    double const species_current[3] = {
                        qe * static_cast<double>(flux(i, j, k, 0)),
                        -qe * static_cast<double>(flux(i, j, k, 1)),
                        -qe * static_cast<double>(flux(i, j, k, 2))};
                    double const transport_current = species_current[0]
                        + species_current[1] + species_current[2];
                    double const operator_current =
                        static_cast<double>(sigma(i, j, k))
                        * static_cast<double>(efield(i, j, k));
                    double const scale = std::max(
                        std::abs(operator_current)
                            + std::abs(species_current[0])
                            + std::abs(species_current[1])
                            + std::abs(species_current[2]),
                        minimum_normal);
                    // sigma and number flux are intentionally stored as
                    // separate floating-point fields.  At vanishing carrier
                    // tails, one multiplication order can underflow before
                    // the other even though both represent zero physical
                    // current.  Retain the strict relative identity for
                    // material currents while adding only the IEEE underflow
                    // allowance and the same epsilon-scaled global floor used
                    // by the Picard donor test.
                    double const underflow_allowance =
                        underflow_roundoff_factor * minimum_normal
                        * std::max(
                            1.0,
                            std::abs(static_cast<double>(
                                efield(i, j, k))));
                    double const allowed_absolute =
                        identity_tolerance
                            * std::max(scale, material_current_floor)
                        + underflow_allowance;
                    double const normalized_denominator = std::max(
                        allowed_absolute / identity_tolerance,
                        minimum_normal);
                    double const normalized_residual =
                        std::abs(transport_current - operator_current)
                        / normalized_denominator;
                    if (!std::isfinite(normalized_residual)
                        || !std::isfinite(scale)
                        || !std::isfinite(allowed_absolute)) {
                        local_nonfinite_face_current = 1;
                    } else if (normalized_residual
                               > local_face_current_residual) {
                        local_face_current_residual = normalized_residual;
                        local_face_current_absolute_residual_at_max =
                            std::abs(transport_current - operator_current);
                        local_face_current_scale_at_max = scale;
                        local_transport_current_at_max = transport_current;
                        local_operator_current_at_max = operator_current;
                        local_face_current_allowed_absolute_at_max =
                            allowed_absolute;
                    }
                });
            }
        }

        auto const& material_pre = *rho_pre[lev];
        auto const& fluid_post = fluids[lev]->FluidChargeDensity();
        for (amrex::MFIter mfi(material_pre, amrex::TilingIfNotGPU());
             mfi.isValid(); ++mfi) {
            auto const bx = mfi.tilebox();
            auto const pre = material_pre.const_array(mfi);
            auto const particle = level.rho_c_per_m3->const_array(mfi);
            auto const fluid = fluid_post.const_array(mfi);
            auto const external = rho_external[lev]->const_array(mfi);
            auto const div_j_pic = level.div_j_pic_c_per_m3_s != nullptr
                ? level.div_j_pic_c_per_m3_s->const_array(mfi)
                : amrex::Array4<amrex::Real const>{};
            bool const has_div_j_pic = level.div_j_pic_c_per_m3_s != nullptr;
            auto const er = face_efield[lev][0]->const_array(mfi);
            auto const flux_r = face_number_flux[lev][0]->const_array(mfi);
#if (AMREX_SPACEDIM >= 2)
            auto const ez = face_efield[lev][1]->const_array(mfi);
            auto const flux_z = face_number_flux[lev][1]->const_array(mfi);
#endif
            amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
                double const r_lo = plo[0]
                    + static_cast<double>(i - radial_lo) * dx[0];
                double const r_hi = r_lo + dx[0];
                double const r_center = 0.5 * (r_lo + r_hi);
#if (AMREX_SPACEDIM >= 2)
                double const dz = dx[1];
#else
                double const dz = 1.0;
#endif
                double const shell_area =
                    pi * std::max(r_hi * r_hi - r_lo * r_lo, 0.0);
                double const volume = shell_area * dz;
                double const area_r_lo = 2.0 * pi * r_lo * dz;
                double const area_r_hi = 2.0 * pi * r_hi * dz;
                auto charge_current = [](auto const& flux, int ii, int jj, int kk) {
                    return qe * (
                        static_cast<double>(flux(ii, jj, kk, 0))
                        - static_cast<double>(flux(ii, jj, kk, 1))
                        - static_cast<double>(flux(ii, jj, kk, 2)));
                };
                double current_delta =
                    charge_current(flux_r, i + 1, j, k) * area_r_hi
                    - charge_current(flux_r, i, j, k) * area_r_lo;
                double weighted_div_displacement = eps0 * (
                    r_hi * static_cast<double>(er(i + 1, j, k))
                    - r_lo * static_cast<double>(er(i, j, k))) / dx[0];
#if (AMREX_SPACEDIM >= 2)
                current_delta += (
                    charge_current(flux_z, i, j + 1, k)
                    - charge_current(flux_z, i, j, k)) * shell_area;
                weighted_div_displacement += eps0 * r_center * (
                    static_cast<double>(ez(i, j + 1, k))
                    - static_cast<double>(ez(i, j, k))) / dx[1];
#endif
                double const charge_change =
                    dt_s * current_delta / std::max(volume, 1.0e-300);
                double const actual_post =
                    static_cast<double>(particle(i, j, k))
                    + static_cast<double>(fluid(i, j, k));
                double const expected_post =
                    static_cast<double>(pre(i, j, k)) - charge_change;
                // This is an arithmetic-error scale, not a physics tolerance:
                // include every independently rounded charge term that enters
                // the two algebraically equivalent material-charge sums.  In
                // particular, particle and fluid charge can nearly cancel.
                double const continuity_scale = std::max(
                    std::abs(actual_post) + std::abs(pre(i, j, k))
                        + std::abs(charge_change)
                        + std::abs(particle(i, j, k))
                        + std::abs(fluid(i, j, k)),
                    std::numeric_limits<double>::min());
                double const continuity_absolute_residual =
                    std::abs(actual_post - expected_post);
                double const normalized_continuity_residual =
                    continuity_absolute_residual / continuity_scale;
                if (!std::isfinite(continuity_absolute_residual)
                    || !std::isfinite(continuity_scale)
                    || !std::isfinite(normalized_continuity_residual)) {
                    local_nonfinite_continuity = 1;
                } else if (normalized_continuity_residual
                           > local_continuity_residual) {
                    local_continuity_residual =
                        normalized_continuity_residual;
                    local_continuity_absolute_residual_at_max =
                        continuity_absolute_residual;
                    local_continuity_scale_at_max = continuity_scale;
                }

                // The implicit equation is
                // div[(eps0 + dt*sigma) E] = rho_pre + rho_ext - dt div(Jpic).
                // Combining it with the exact carrier update above gives the
                // post-drift Gauss identity checked here without a corrective
                // solve that could hide a mismatch.
                double const post_target = actual_post
                    + static_cast<double>(external(i, j, k))
                    - (has_div_j_pic
                        ? dt_s * static_cast<double>(div_j_pic(i, j, k))
                        : 0.0);
                double const weighted_target = r_center * post_target;
                double const weighted_gauss_residual =
                    std::abs(weighted_div_displacement - weighted_target);
                double const weighted_gauss_scale = std::max(
                    std::abs(weighted_div_displacement),
                    std::abs(weighted_target));
                if (!std::isfinite(weighted_gauss_residual)
                    || !std::isfinite(weighted_gauss_scale)) {
                    local_nonfinite_gauss = 1;
                } else {
                    local_weighted_gauss_residual = std::max(
                        local_weighted_gauss_residual,
                        weighted_gauss_residual);
                    local_weighted_gauss_scale = std::max(
                        local_weighted_gauss_scale,
                        weighted_gauss_scale);
                }
            });
        }
    }

    double maxima[4] = {
        local_face_current_residual,
        local_continuity_residual,
        local_weighted_gauss_residual,
        local_weighted_gauss_scale};
    int nonfinite[3] = {
        local_nonfinite_face_current,
        local_nonfinite_continuity,
        local_nonfinite_gauss};
    amrex::ParallelDescriptor::ReduceRealMax(maxima, 4);
    amrex::ParallelDescriptor::ReduceIntMax(nonfinite, 3);
    double const quiet_nan = std::numeric_limits<double>::quiet_NaN();
    if (nonfinite[0] != 0) {
        maxima[0] = quiet_nan;
    }
    if (nonfinite[1] != 0) {
        maxima[1] = quiet_nan;
    }
    if (nonfinite[2] != 0) {
        maxima[2] = quiet_nan;
        maxima[3] = quiet_nan;
    }
    double face_current_pair[5] = {
        quiet_nan, quiet_nan, quiet_nan, quiet_nan, quiet_nan};
    if (nonfinite[0] == 0) {
        int face_current_owner =
            local_face_current_residual == maxima[0]
            ? amrex::ParallelDescriptor::MyProc()
            : amrex::ParallelDescriptor::NProcs();
        amrex::ParallelDescriptor::ReduceIntMin(face_current_owner);
        face_current_pair[0] =
            amrex::ParallelDescriptor::MyProc() == face_current_owner
            ? local_face_current_absolute_residual_at_max
            : 0.0;
        face_current_pair[1] =
            amrex::ParallelDescriptor::MyProc() == face_current_owner
            ? local_face_current_scale_at_max
            : 0.0;
        face_current_pair[2] =
            amrex::ParallelDescriptor::MyProc() == face_current_owner
            ? local_transport_current_at_max
            : 0.0;
        face_current_pair[3] =
            amrex::ParallelDescriptor::MyProc() == face_current_owner
            ? local_operator_current_at_max
            : 0.0;
        face_current_pair[4] =
            amrex::ParallelDescriptor::MyProc() == face_current_owner
            ? local_face_current_allowed_absolute_at_max
            : 0.0;
        amrex::ParallelDescriptor::Bcast(
            face_current_pair, 5, face_current_owner);
    }
    // Preserve the absolute residual and its denominator from the lowest rank
    // that owns the global normalized maximum so an abort reports a
    // dimensionally meaningful, internally paired error.
    double continuity_pair[2] = {quiet_nan, quiet_nan};
    if (nonfinite[1] == 0) {
        int continuity_owner =
            local_continuity_residual == maxima[1]
            ? amrex::ParallelDescriptor::MyProc()
            : amrex::ParallelDescriptor::NProcs();
        amrex::ParallelDescriptor::ReduceIntMin(continuity_owner);
        continuity_pair[0] =
            amrex::ParallelDescriptor::MyProc() == continuity_owner
            ? local_continuity_absolute_residual_at_max
            : 0.0;
        continuity_pair[1] =
            amrex::ParallelDescriptor::MyProc() == continuity_owner
            ? local_continuity_scale_at_max
            : 0.0;
        amrex::ParallelDescriptor::Bcast(
            continuity_pair, 2, continuity_owner);
    }
    return PostDriftIdentityDiagnostics{
        maxima[0],
        face_current_pair[0],
        face_current_pair[1],
        face_current_pair[2],
        face_current_pair[3],
        face_current_pair[4],
        material_current_floor,
        maxima[1],
        continuity_pair[0],
        continuity_pair[1],
        maxima[2],
        maxima[3]};
}

// The two en_table selections, gated exactly as the fluid bindings gate
// them: mobility only participates while electron drift is enabled.
bool table_mobility_selected(LowEnergyFluidConfig const& fluid)
{
    return fluid.electron_drift_enable
        && fluid.electron_mobility_model == "en_table_flux_v1";
}

bool table_attachment_selected(LowEnergyFluidConfig const& fluid)
{
    return fluid.attachment_model == "en_table_attachment_v1";
}

}  // namespace

RreaAmrexAdvance::RreaAmrexAdvance(
    amrex::Vector<RreaAmrexLevelBinding> level_bindings,
    int fluid_n_grow)
    : m_levels(std::move(level_bindings))
{
    ValidateLevelBindings();
    m_fluids.reserve(m_levels.size());
    m_phi_boundary.reserve(m_levels.size());
    m_zero_phi_boundary.reserve(m_levels.size());
    m_rho_external.reserve(m_levels.size());
    m_rho_total.reserve(m_levels.size());
    for (auto const& level : m_levels) {
        m_fluids.push_back(std::make_unique<LowEnergyFluidState>(
            level.box_array,
            level.distribution_map,
            fluid_n_grow));
        m_phi_boundary.push_back(std::make_unique<amrex::MultiFab>(
            level.box_array,
            level.distribution_map,
            1,
            1));
        m_zero_phi_boundary.push_back(std::make_unique<amrex::MultiFab>(
            level.box_array,
            level.distribution_map,
            1,
            1));
        m_rho_external.push_back(std::make_unique<amrex::MultiFab>(
            level.box_array,
            level.distribution_map,
            1,
            0));
        m_rho_total.push_back(std::make_unique<amrex::MultiFab>(
            level.box_array,
            level.distribution_map,
            1,
            0));
        m_phi_boundary.back()->setVal(0.0);
        m_zero_phi_boundary.back()->setVal(0.0);
        m_rho_external.back()->setVal(0.0);
        m_rho_total.back()->setVal(0.0);
        m_face_sigma.push_back(make_face_fields(
            level.box_array, level.distribution_map, 1));
        m_face_sigma_trial.push_back(make_face_fields(
            level.box_array, level.distribution_map, 1));
        m_face_efield.push_back(make_face_fields(
            level.box_array, level.distribution_map, 1));
        m_face_number_flux.push_back(make_face_fields(
            level.box_array, level.distribution_map, 3));
        m_face_number_flux_trial.push_back(make_face_fields(
            level.box_array, level.distribution_map, 3));
        m_face_donor.push_back(make_face_fields(
            level.box_array, level.distribution_map, 3));
        m_face_donor_trial.push_back(make_face_fields(
            level.box_array, level.distribution_map, 3));
    }

    auto const level_count = m_levels.size();
    m_poisson_state.geoms.reserve(level_count);
    m_poisson_state.box_arrays.reserve(level_count);
    m_poisson_state.distribution_maps.reserve(level_count);
    m_poisson_state.phi.reserve(level_count);
    m_poisson_state.rho_c_per_m3.reserve(level_count);
    m_poisson_state.rho_external_c_per_m3.reserve(level_count);
    m_poisson_state.sigma_s_per_m.reserve(level_count);
    m_poisson_state.sigma_face_s_per_m.reserve(level_count);
    m_poisson_state.phi_boundary.reserve(level_count);
    m_poisson_state.efield_x.reserve(level_count);
    m_poisson_state.efield_z.reserve(level_count);
    m_poisson_state.efield_face.reserve(level_count);
    m_static_poisson_state.geoms.reserve(level_count);
    m_static_poisson_state.box_arrays.reserve(level_count);
    m_static_poisson_state.distribution_maps.reserve(level_count);
    m_static_poisson_state.phi.reserve(level_count);
    m_static_poisson_state.rho_c_per_m3.reserve(level_count);
    m_static_poisson_state.sigma_s_per_m.reserve(level_count);
    m_static_poisson_state.phi_boundary.reserve(level_count);
    m_static_poisson_state.efield_x.reserve(level_count);
    m_static_poisson_state.efield_z.reserve(level_count);

    bool const has_div_j = m_levels.front().div_j_pic_c_per_m3_s != nullptr;
    if (has_div_j) {
        m_poisson_state.div_j_pic_c_per_m3_s.reserve(level_count);
    }
    for (std::size_t lev = 0; lev < level_count; ++lev) {
        auto const& level = m_levels[lev];
        if ((level.div_j_pic_c_per_m3_s != nullptr) != has_div_j) {
            throw std::runtime_error(
                "RreaAmrexAdvance requires div(J) on either all levels or none");
        }
        m_poisson_state.geoms.push_back(level.geom);
        m_poisson_state.box_arrays.push_back(level.box_array);
        m_poisson_state.distribution_maps.push_back(level.distribution_map);
        m_poisson_state.phi.push_back(level.phi);
        m_poisson_state.rho_c_per_m3.push_back(m_rho_total[lev].get());
        if (has_div_j) {
            m_poisson_state.div_j_pic_c_per_m3_s.push_back(
                level.div_j_pic_c_per_m3_s);
        }
        m_poisson_state.rho_external_c_per_m3.push_back(m_rho_external[lev].get());
        m_poisson_state.sigma_s_per_m.push_back(&m_fluids[lev]->Conductivity());
        m_poisson_state.sigma_face_s_per_m.push_back(
            amrex::GetArrOfConstPtrs(m_face_sigma[lev]));
        m_poisson_state.phi_boundary.push_back(m_phi_boundary[lev].get());
        m_poisson_state.efield_x.push_back(level.efield_x);
        m_poisson_state.efield_z.push_back(level.efield_z);
        m_poisson_state.efield_face.push_back(
            amrex::GetArrOfPtrs(m_face_efield[lev]));

        m_static_poisson_state.geoms.push_back(level.geom);
        m_static_poisson_state.box_arrays.push_back(level.box_array);
        m_static_poisson_state.distribution_maps.push_back(level.distribution_map);
        m_static_poisson_state.phi.push_back(level.phi);
        m_static_poisson_state.rho_c_per_m3.push_back(m_rho_total[lev].get());
        m_static_poisson_state.sigma_s_per_m.push_back(
            &m_fluids[lev]->Conductivity());
        m_static_poisson_state.phi_boundary.push_back(
            m_zero_phi_boundary[lev].get());
        m_static_poisson_state.efield_x.push_back(level.efield_x);
        m_static_poisson_state.efield_z.push_back(level.efield_z);
    }
}

int RreaAmrexAdvance::FinestLevel() const noexcept
{
    return static_cast<int>(m_levels.size()) - 1;
}

LowEnergyFluidState& RreaAmrexAdvance::Fluid(int lev)
{
    return *m_fluids.at(static_cast<std::size_t>(lev));
}

LowEnergyFluidState const& RreaAmrexAdvance::Fluid(int lev) const
{
    return *m_fluids.at(static_cast<std::size_t>(lev));
}

void RreaAmrexAdvance::InitializeBackgroundState(
    FieldInitializerConfig const& config,
    BackgroundFieldInitializationMode mode)
{
    if (mode != BackgroundFieldInitializationMode::InitializeAnalyticField
        && mode != BackgroundFieldInitializationMode::PreserveBoundField) {
        throw std::runtime_error("unknown RREA background-field initialization mode");
    }
    for (int lev = 0; lev < static_cast<int>(m_levels.size()); ++lev) {
        auto const& level = m_levels[lev];
        if (mode == BackgroundFieldInitializationMode::InitializeAnalyticField) {
            RreaFieldInitializer::InitializeZero(*level.efield_x);
#if (AMREX_SPACEDIM >= 2)
            bool const periodic_z = level.geom.isPeriodic(1);
#else
            bool const periodic_z = false;
#endif
            if (periodic_z || config.TaperActive()) {
                // A periodic electrostatic field must be derived from the
                // same single-valued periodic phi used by the Poisson solve.
                // Directly sampling the requested Ez at the seam can disagree
                // with the centered periodic E-from-phi stencil.  The radial
                // taper takes the same path: its background has both Ez and
                // Er components, and E-from-phi keeps the step-0 field the
                // exact discrete gradient of the tapered phi_bg.
                RreaFieldInitializer::InitializePhi(
                    *level.phi, level.geom, config);
                ConductivityPoissonSolver::ComputeElectricFieldFromPhi(
                    *level.efield_x,
                    *level.efield_z,
                    *level.phi,
                    level.geom);
            } else {
                // Preserve the established nonperiodic initialization path.
                RreaFieldInitializer::InitializeEz(
                    *level.efield_z, level.geom, config);
                RreaFieldInitializer::InitializePhi(
                    *level.phi, level.geom, config);
            }
        }
        RreaFieldInitializer::InitializePhi(*m_phi_boundary[lev], level.geom, config);
        RreaFieldInitializer::ComputeBackgroundChargeDensity(
            *m_rho_external[lev],
            *m_phi_boundary[lev],
            level.geom);
        // The first Picard iteration starts from the bound field (analytic on
        // a fresh run, checkpoint-restored otherwise).  Later steps retain
        // the authoritative face field returned by the previous solve.
        InitializePhysicalFaceElectricField(
            amrex::GetArrOfPtrs(m_face_efield[lev]),
            *level.efield_x,
            *level.efield_z,
            level.geom);
    }
    m_background_field_initialized = true;
}

void RreaAmrexAdvance::SolveInitialElectrostaticState(
    RreaAmrexAdvanceConfig const& config)
{
    ValidateEvolutionConfig(config);
    m_last_diagnostics.has_implicit_solve = false;
    bool const mobility_table = table_mobility_selected(config.fluid);
    if (mobility_table) {
        EvaluateClosureFields(config, true, false, "initial static solve");
    }
    for (int lev = 0; lev < static_cast<int>(m_levels.size()); ++lev) {
        auto& fluid = *m_fluids[lev];
        fluid.ComputeFluidChargeDensity();
        fluid.ComputeConductivity(
            config.fluid,
            m_levels[lev].density_ratio,
            mobility_table ? m_mu_e_cell[lev].get() : nullptr);
    }
    AssembleTotalCharge(config.collect_electrostatic_charge_diagnostics);
    SolveStatic(config);
}

void RreaAmrexAdvance::EvaluateClosureFields(
    RreaAmrexAdvanceConfig const& config,
    bool build_mobility,
    bool build_attachment,
    char const* stage)
{
    if (config.electron_closure == nullptr
        || !config.electron_closure->Loaded()) {
        throw std::runtime_error(
            "en_table fluid models require a loaded electron closure binding");
    }
    auto ensure_fields =
        [this](amrex::Vector<std::unique_ptr<amrex::MultiFab>>& fields) {
            if (!fields.empty()) {
                return;
            }
            fields.reserve(m_levels.size());
            for (auto const& level : m_levels) {
                fields.push_back(std::make_unique<amrex::MultiFab>(
                    level.box_array, level.distribution_map, 1, 1));
                fields.back()->setVal(0.0);
            }
        };
    if (build_mobility) {
        ensure_fields(m_mu_e_cell);
    }
    if (build_attachment) {
        ensure_fields(m_nu_att_cell);
    }
    LowEnergyClosureFieldDiagnostics local;
    for (int lev = 0; lev < static_cast<int>(m_levels.size()); ++lev) {
        auto const& level = m_levels[lev];
        BuildElectronClosureCellFields(
            level.geom,
            *level.efield_x,
            *level.efield_z,
            level.density_ratio,
            config.fluid.transport_density_ratio,
            *config.electron_closure,
            build_mobility ? m_mu_e_cell[lev].get() : nullptr,
            build_attachment ? m_nu_att_cell[lev].get() : nullptr,
            local);
    }
    // Collective gate: every rank reaches this reduction in lockstep (the
    // evaluation points are structural, not data-dependent), so an
    // above-range or invalid state aborts globally before any commit.
    double extrema[2] = {-local.min_en_td, local.max_en_td};
    amrex::ParallelDescriptor::ReduceRealMax(extrema, 2);
    amrex::Long counts[3] = {
        static_cast<amrex::Long>(local.held_below_cells),
        static_cast<amrex::Long>(local.above_range_cells),
        static_cast<amrex::Long>(local.invalid_cells)};
    amrex::ParallelDescriptor::ReduceLongSum(counts, 3);
    double const min_en_td = -extrema[0];
    double const max_en_td = extrema[1];
    if (counts[1] > 0 || counts[2] > 0) {
        std::ostringstream message;
        message << std::scientific << std::setprecision(17)
                << "electron closure range violation at " << stage
                << ": above_range_cells=" << counts[1]
                << ", invalid_cells=" << counts[2]
                << ", realized_min_en_td=" << min_en_td
                << ", realized_max_en_td=" << max_en_td
                << ", certified=[" << config.electron_closure->MinEnTd()
                << ", " << config.electron_closure->MaxEnTd() << "] Td";
        throw std::runtime_error(message.str());
    }
    if (m_last_diagnostics.closure_evaluated) {
        m_last_diagnostics.closure_min_en_td =
            std::min(m_last_diagnostics.closure_min_en_td, min_en_td);
        m_last_diagnostics.closure_max_en_td =
            std::max(m_last_diagnostics.closure_max_en_td, max_en_td);
    } else {
        m_last_diagnostics.closure_min_en_td = min_en_td;
        m_last_diagnostics.closure_max_en_td = max_en_td;
        m_last_diagnostics.closure_evaluated = true;
    }
    m_last_diagnostics.closure_held_below_cells =
        static_cast<long>(counts[0]);
}

void RreaAmrexAdvance::AdvanceOneStep(
    double dt_s,
    RreaAmrexAdvanceConfig const& config)
{
    if (!std::isfinite(dt_s) || dt_s <= 0.0) {
        throw std::runtime_error("RreaAmrexAdvance requires finite, positive dt");
    }
    ValidateEvolutionConfig(config);
    m_last_diagnostics.has_implicit_solve = false;
    m_last_diagnostics.has_static_solve = false;
    m_last_diagnostics.carrier_picard_iterations = 0;
    m_last_diagnostics.carrier_picard_normalized_current_change = 0.0;
    m_last_diagnostics.carrier_picard_donor_changes = 0;
    m_last_diagnostics.carrier_picard_total_donor_changes = 0;
    m_last_diagnostics.max_normalized_reaction_charge_residual = 0.0;
    m_last_diagnostics.max_normalized_face_current_residual = 0.0;
    m_last_diagnostics.max_normalized_charge_continuity_residual = 0.0;
    m_last_diagnostics.charge_continuity_absolute_residual_at_max = 0.0;
    m_last_diagnostics.charge_continuity_scale_at_max = 0.0;
    m_last_diagnostics.max_weighted_post_drift_gauss_residual = 0.0;
    m_last_diagnostics.post_drift_gauss_residual_scale = 0.0;
    m_last_diagnostics.closure_evaluated = false;
    m_last_diagnostics.closure_min_en_td = 0.0;
    m_last_diagnostics.closure_max_en_td = 0.0;
    m_last_diagnostics.closure_held_below_cells = 0;

    bool const mobility_table = table_mobility_selected(config.fluid);
    bool const attachment_table = table_attachment_selected(config.fluid);
    if (mobility_table || attachment_table) {
        // Beginning-of-step coefficient centering (first production
        // implementation): both the attachment frequency consumed by the
        // chemistry below and the first face-transport mobility come from
        // the field carried into the step -- the same field that pushed the
        // kinetic particles which produced the sources.  The time-step
        // ladder owns proving this lag is below the closure-data
        // uncertainty; the Picard loop re-centers mobility on every solve.
        EvaluateClosureFields(
            config, mobility_table, attachment_table, "beginning of step");
    }

    for (int lev = 0; lev < static_cast<int>(m_levels.size()); ++lev) {
        auto& fluid = *m_fluids[lev];
        auto const& level = m_levels[lev];
        // density_scaled_fluid_coefficients: the attachment update needs the
        // per-cell density ratio when attachment_model = density_scaled; the
        // en_table model consumes its evaluated frequency field instead.
        fluid.UpdateFromIonizationSource(
            dt_s,
            config.fluid,
            level.density_ratio,
            attachment_table ? m_nu_att_cell[lev].get() : nullptr);
        m_last_diagnostics.max_normalized_reaction_charge_residual = std::max(
            m_last_diagnostics.max_normalized_reaction_charge_residual,
            fluid.LastReactionChargeConservationResidual());
        // Cell sigma/tau remain useful diagnostics.  The implicit operator
        // below uses the separately constructed physical face sigma.
        fluid.ComputeConductivity(
            config.fluid,
            level.density_ratio,
            mobility_table ? m_mu_e_cell[lev].get() : nullptr);
        fluid.PrepareImplicitCarrierDrift(
            level.geom, config.fluid, level.density_ratio);
        fluid.BuildImplicitFaceTransport(
            level.geom,
            amrex::GetArrOfConstPtrs(m_face_efield[lev]),
            config.fluid,
            amrex::GetArrOfPtrs(m_face_sigma[lev]),
            amrex::GetArrOfPtrs(m_face_number_flux[lev]),
            amrex::GetArrOfPtrs(m_face_donor[lev]),
            mobility_table ? m_mu_e_cell[lev].get() : nullptr);
    }

    // This pre-drift charge is the right-hand state for the full-step
    // semi-implicit solve.  The final persisted charge is assembled after
    // the exact converged face fluxes update the carriers.
    AssembleTotalCharge(false);

    auto poisson_config = config.poisson;
    poisson_config.dt_s = dt_s;
    constexpr int max_picard_iterations = 20;
    constexpr double current_tolerance = 1.0e-10;
    bool converged = false;
    bool confirmation_solve = false;
    double global_face_current_scale = 0.0;
    for (int iteration = 0; iteration < max_picard_iterations; ++iteration) {
        // m_face_sigma is the coefficient used by this exact MLMG solve.
        m_poisson_solver.Solve(m_poisson_state, poisson_config);
        m_last_diagnostics.implicit_solve =
            m_poisson_solver.LastSolveDiagnostics();
        m_last_diagnostics.has_implicit_solve = true;

        if (mobility_table) {
            // The solve refreshed the authoritative face fields AND their
            // cell averages, so the field-dependent mobility is re-evaluated
            // from the complete trial |E| before the trial face transport is
            // rebuilt: the coefficient is inside the same fixed point as the
            // donors and currents, never one field behind.
            EvaluateClosureFields(config, true, false, "Picard trial");
        }
        for (int lev = 0; lev < static_cast<int>(m_levels.size()); ++lev) {
            auto& fluid = *m_fluids[lev];
            auto const& level = m_levels[lev];
            fluid.BuildImplicitFaceTransport(
                level.geom,
                amrex::GetArrOfConstPtrs(m_face_efield[lev]),
                config.fluid,
                amrex::GetArrOfPtrs(m_face_sigma_trial[lev]),
                amrex::GetArrOfPtrs(m_face_number_flux_trial[lev]),
                amrex::GetArrOfPtrs(m_face_donor_trial[lev]),
                mobility_table ? m_mu_e_cell[lev].get() : nullptr);
        }
        FaceTransportConvergence const check = compare_face_transport(
            m_face_number_flux,
            m_face_number_flux_trial,
            m_face_donor,
            m_face_donor_trial);
        m_last_diagnostics.carrier_picard_iterations = iteration + 1;
        m_last_diagnostics.carrier_picard_normalized_current_change =
            check.normalized_current_change;
        m_last_diagnostics.carrier_picard_donor_changes =
            static_cast<long>(check.donor_changes);
        m_last_diagnostics.carrier_picard_total_donor_changes +=
            static_cast<long>(check.donor_changes);
        global_face_current_scale = check.global_current_scale;

        bool const fixed_point = check.donor_changes == 0
            && check.normalized_current_change <= current_tolerance;
        if (fixed_point && confirmation_solve) {
            // This solve used the sigma accepted by the preceding Picard
            // check.  The trial flux was rebuilt from its returned physical
            // face field, and this second check proves the fixed point before
            // any density is committed.
            copy_face_transport(m_face_sigma_trial, m_face_sigma, 1);
            copy_face_transport(
                m_face_number_flux_trial, m_face_number_flux, 3);
            copy_face_transport(m_face_donor_trial, m_face_donor, 3);
            converged = true;
            break;
        }

        // Use the newly selected donors as the coefficient for the next
        // solve.  Even an apparently converged first check requires one more
        // MLMG solve so the committed flux cannot be one coefficient behind.
        copy_face_transport(m_face_sigma_trial, m_face_sigma, 1);
        copy_face_transport(
            m_face_number_flux_trial, m_face_number_flux, 3);
        copy_face_transport(m_face_donor_trial, m_face_donor, 3);
        confirmation_solve = fixed_point;
    }
    if (!converged) {
        throw std::runtime_error(
            "implicit carrier face-current Picard iteration failed to converge");
    }

    auto const& solve = m_last_diagnostics.implicit_solve;
    double const solve_scale = std::max(
        std::max(solve.rhs_norm_inf, solve.initial_residual_norm_inf),
        std::numeric_limits<double>::min());
    double const allowed_residual = poisson_config.absolute_tolerance
        + poisson_config.relative_tolerance * solve_scale;
    if (!std::isfinite(solve.final_residual_norm_inf)
        || solve.final_residual_norm_inf
            > allowed_residual * (1.0 + 256.0 * std::numeric_limits<double>::epsilon())) {
        throw std::runtime_error(
            "implicit carrier solve failed its algebraic Gauss residual contract");
    }

    for (int lev = 0; lev < static_cast<int>(m_levels.size()); ++lev) {
        auto& fluid = *m_fluids[lev];
        auto const& level = m_levels[lev];
        fluid.ApplyImplicitCarrierDrift(
            dt_s,
            level.geom,
            amrex::GetArrOfConstPtrs(m_face_number_flux[lev]),
            config.fluid,
            level.density_ratio,
            config.collect_ion_drift_center_diagnostics);
        // The mobility cell field still holds the converged trial's
        // evaluation, so the diagnostic cell sigma describes the same
        // closure the committed face operator used.
        fluid.ComputeConductivity(
            config.fluid,
            level.density_ratio,
            mobility_table ? m_mu_e_cell[lev].get() : nullptr);
    }

    PostDriftIdentityDiagnostics const identity = verify_post_drift_identities(
        m_levels,
        m_fluids,
        m_rho_total,
        m_rho_external,
        m_face_sigma,
        m_face_efield,
        m_face_number_flux,
        global_face_current_scale,
        dt_s);
    m_last_diagnostics.max_normalized_face_current_residual =
        identity.normalized_face_current_residual;
    m_last_diagnostics.max_normalized_charge_continuity_residual =
        identity.normalized_charge_continuity_residual;
    m_last_diagnostics.charge_continuity_absolute_residual_at_max =
        identity.charge_continuity_absolute_residual_at_max;
    m_last_diagnostics.charge_continuity_scale_at_max =
        identity.charge_continuity_scale_at_max;
    m_last_diagnostics.max_weighted_post_drift_gauss_residual =
        identity.weighted_gauss_residual;
    m_last_diagnostics.post_drift_gauss_residual_scale =
        identity.weighted_gauss_scale;
    double const identity_tolerance = 1024.0
        * static_cast<double>(std::numeric_limits<amrex::Real>::epsilon());
    if (!std::isfinite(identity.normalized_face_current_residual)
        || identity.normalized_face_current_residual > identity_tolerance) {
        std::ostringstream message;
        message << std::scientific << std::setprecision(17)
                << "implicit carrier face current disagrees with the elliptic "
                   "conductivity: normalized="
                << identity.normalized_face_current_residual
                << ", absolute_A_per_m2="
                << identity.face_current_absolute_residual_at_max
                << ", scale_A_per_m2="
                << identity.face_current_scale_at_max
                << ", transport_A_per_m2="
                << identity.transport_current_at_max
                << ", operator_A_per_m2="
                << identity.operator_current_at_max
                << ", allowed_absolute_A_per_m2="
                << identity.face_current_allowed_absolute_at_max
                << ", material_floor_A_per_m2="
                << identity.face_current_material_floor;
        throw std::runtime_error(message.str());
    }
    if (!std::isfinite(identity.normalized_charge_continuity_residual)
        || identity.normalized_charge_continuity_residual > identity_tolerance) {
        std::ostringstream message;
        message << std::scientific << std::setprecision(17)
                << "post-drift material charge violates the exact face-current "
                   "continuity identity: normalized="
                << identity.normalized_charge_continuity_residual
                << ", absolute_C_per_m3="
                << identity.charge_continuity_absolute_residual_at_max
                << ", scale_C_per_m3="
                << identity.charge_continuity_scale_at_max;
        throw std::runtime_error(message.str());
    }
    double const gauss_roundoff = identity_tolerance * std::max(
        identity.weighted_gauss_scale, solve_scale);
    if (!std::isfinite(identity.weighted_gauss_residual)
        || identity.weighted_gauss_residual > allowed_residual + gauss_roundoff) {
        throw std::runtime_error(
            "post-drift charge and physical face field violate Gauss's law at solver tolerance");
    }

    // The shared face current makes the implicit equation algebraically
    // identical to Gauss's law for the persisted post-drift charge.  Assemble
    // diagnostics only; a second static solve would mask any mismatch.
    AssembleTotalCharge(config.collect_electrostatic_charge_diagnostics);
}

void RreaAmrexAdvance::ValidateEvolutionConfig(
    RreaAmrexAdvanceConfig const& config) const
{
    if (!m_background_field_initialized) {
        throw std::runtime_error(
            "RreaAmrexAdvance background state is not initialized; call InitializeBackgroundState explicitly");
    }
}

void RreaAmrexAdvance::AssembleTotalCharge(bool collect_diagnostics)
{
    if (collect_diagnostics) {
        m_last_diagnostics.level_charge.resize(m_levels.size());
    } else {
        m_last_diagnostics.level_charge.clear();
    }
    for (int lev = 0; lev < static_cast<int>(m_levels.size()); ++lev) {
        auto const& level = m_levels[lev];
        auto const& fluid_rho = m_fluids[lev]->FluidChargeDensity();
        amrex::MultiFab::Copy(
            *m_rho_total[lev], *level.rho_c_per_m3, 0, 0, 1, 0);
        amrex::MultiFab::Add(
            *m_rho_total[lev], fluid_rho, 0, 0, 1, 0);

        if (!collect_diagnostics) {
            continue;
        }

        double const particle_charge =
            integrate_charge(*level.rho_c_per_m3, level.geom);
        double const fluid_charge = integrate_charge(fluid_rho, level.geom);
        double const external_charge =
            integrate_charge(*m_rho_external[lev], level.geom);
        double const material_charge =
            integrate_charge(*m_rho_total[lev], level.geom);
        double charges[4] = {
            particle_charge,
            fluid_charge,
            external_charge,
            material_charge + external_charge};
        amrex::ParallelDescriptor::ReduceRealSum(charges, 4);
        auto& diag = m_last_diagnostics.level_charge[lev];
        diag.particle_charge_c = charges[0];
        diag.fluid_charge_c = charges[1];
        diag.external_charge_c = charges[2];
        diag.solved_charge_c = charges[3];
    }
}

void RreaAmrexAdvance::SolveStatic(RreaAmrexAdvanceConfig const& config)
{
    // Solve for the perturbation psi = phi - phi_background with homogeneous
    // boundary data.  Because rho_external was constructed with the exact
    // same discrete operator, L_eps(phi_background) = rho_external and the
    // static equation reduces to L_eps(psi) = rho_particle + rho_fluid.
    // Besides being algebraically identical, this avoids subtracting tiny
    // plasma residuals from a large background potential and is necessary for
    // a meaningful normalized Gauss-law convergence criterion.
    for (int lev = 0; lev < static_cast<int>(m_levels.size()); ++lev) {
        int const n_grow = std::min(
            m_levels[lev].phi->nGrow(), m_phi_boundary[lev]->nGrow());
        amrex::MultiFab::Subtract(
            *m_levels[lev].phi,
            *m_phi_boundary[lev],
            0,
            0,
            1,
            n_grow);
    }

    m_poisson_solver.SolveStatic(m_static_poisson_state, config.poisson);
    m_last_diagnostics.static_solve = m_poisson_solver.LastSolveDiagnostics();
    m_last_diagnostics.has_static_solve = true;

    for (int lev = 0; lev < static_cast<int>(m_levels.size()); ++lev) {
        int const n_grow = std::min(
            m_levels[lev].phi->nGrow(), m_phi_boundary[lev]->nGrow());
        amrex::MultiFab::Add(
            *m_levels[lev].phi,
            *m_phi_boundary[lev],
            0,
            0,
            1,
            n_grow);
        m_levels[lev].phi->FillBoundary(m_levels[lev].geom.periodicity());
        ConductivityPoissonSolver::ComputeElectricFieldFromPhi(
            *m_levels[lev].efield_x,
            *m_levels[lev].efield_z,
            *m_levels[lev].phi,
            m_levels[lev].geom);
        InitializePhysicalFaceElectricField(
            amrex::GetArrOfPtrs(m_face_efield[lev]),
            *m_levels[lev].efield_x,
            *m_levels[lev].efield_z,
            m_levels[lev].geom);
    }
}

void RreaAmrexAdvance::ValidateLevelBindings() const
{
    if (m_levels.empty()) {
        throw std::runtime_error("RreaAmrexAdvance requires at least one AMReX level");
    }
    for (int lev = 0; lev < static_cast<int>(m_levels.size()); ++lev) {
        auto const& level = m_levels[lev];
        if (level.phi == nullptr || level.rho_c_per_m3 == nullptr
            || level.efield_x == nullptr || level.efield_z == nullptr) {
            throw std::runtime_error("RreaAmrexAdvance level has null field binding");
        }
        if (level.box_array.empty()) {
            throw std::runtime_error("RreaAmrexAdvance level has empty BoxArray");
        }
        double const axis_tolerance = 64.0
            * static_cast<double>(std::numeric_limits<amrex::Real>::epsilon())
            * std::max(
                1.0,
                std::abs(static_cast<double>(level.geom.ProbHi(0))));
        if (std::abs(static_cast<double>(level.geom.ProbLo(0)))
            > axis_tolerance) {
            throw std::runtime_error(
                "RreaAmrexAdvance requires the physical r=0 axis; "
                "annular/nonzero ProbLo(r) RZ domains are uncertified");
        }
    }
}

}  // namespace rrea
