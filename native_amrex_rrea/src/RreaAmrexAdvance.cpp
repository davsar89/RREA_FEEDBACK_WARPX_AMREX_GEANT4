#include "rrea/RreaAmrexAdvance.H"

#include "rrea/RreaConstants.H"
#include "rrea/RreaFieldHandoff.H"
#include "rrea/RreaSegmentDepositionRZ.H"
#include "rrea/RreaInteractionTables.H"

#include <AMReX_Array4.H>
#include <AMReX_MFIter.H>
#include <AMReX_ParallelDescriptor.H>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace rrea {

namespace {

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
    m_rho_total.reserve(m_levels.size());
    for (auto const& level : m_levels) {
        m_fluids.push_back(std::make_unique<LowEnergyFluidState>(
            level.box_array, level.distribution_map, fluid_n_grow));
        m_rho_total.push_back(std::make_unique<amrex::MultiFab>(
            level.box_array, level.distribution_map, 1, 0));
        m_rho_total.back()->setVal(0.0);
        m_face_efield.push_back(make_face_fields(
            level.box_array, level.distribution_map, 1));
        m_face_number_flux.push_back(make_face_fields(
            level.box_array, level.distribution_map, 3));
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
        throw std::runtime_error(
            "unknown RREA background-field initialization mode");
    }
    for (int lev = 0; lev < static_cast<int>(m_levels.size()); ++lev) {
        auto const& level = m_levels[lev];
        if (mode == BackgroundFieldInitializationMode::InitializeAnalyticField) {
            RreaFieldInitializer::InitializeZero(*level.efield_x);
            RreaFieldInitializer::InitializeEz(
                *level.efield_z, level.geom, config);
            RreaFieldInitializer::InitializePhi(
                *level.phi, level.geom, config);
        }
        InitializePhysicalFaceElectricField(
            amrex::GetArrOfPtrs(m_face_efield[lev]),
            *level.efield_x, *level.efield_z, level.geom);
    }
    m_background_field_initialized = true;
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
        [this](amrex::Vector<std::unique_ptr<amrex::MultiFab>>& fields,
               int ncomp) {
            if (!fields.empty()) {
                return;
            }
            fields.reserve(m_levels.size());
            for (auto const& level : m_levels) {
                fields.push_back(std::make_unique<amrex::MultiFab>(
                    level.box_array, level.distribution_map, ncomp, 1));
                fields.back()->setVal(0.0);
            }
        };
    if (build_mobility) {
        ensure_fields(m_mu_e_cell, 1);
        ensure_fields(m_diffusion_tensor_e_cell, 3);
    }
    if (build_attachment) {
        ensure_fields(m_nu_att_cell, 1);
    }
    LowEnergyClosureFieldDiagnostics local;
    for (int lev = 0; lev < static_cast<int>(m_levels.size()); ++lev) {
        auto const& level = m_levels[lev];
        auto const& fluid = *m_fluids[lev];
        BuildElectronClosureCellFields(
            level.geom,
            *level.efield_x,
            *level.efield_z,
            level.density_ratio,
            config.fluid.transport_density_ratio,
            *config.electron_closure,
            &fluid.LowElectronDensity(),
            &fluid.LowElectronSourceRate(),
            build_mobility ? m_mu_e_cell[lev].get() : nullptr,
            build_attachment ? m_nu_att_cell[lev].get() : nullptr,
            build_mobility ? m_diffusion_tensor_e_cell[lev].get() : nullptr,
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
    double active_weights[6] = {
        local.electron_count,
        local.held_below_electron_count,
        local.electron_source_rate_per_s,
        local.held_below_electron_source_rate_per_s,
        local.electron_conductivity_proxy_m2_per_v_s,
        local.held_below_electron_conductivity_proxy_m2_per_v_s};
    amrex::ParallelDescriptor::ReduceRealSum(active_weights, 6);
    double active_maxima[6] = {
        local.max_electron_density_m3,
        local.max_held_below_electron_density_m3,
        local.max_electron_source_rate_m3_s,
        local.max_held_below_electron_source_rate_m3_s,
        local.max_electron_conductivity_proxy_per_m_v_s,
        local.max_held_below_electron_conductivity_proxy_per_m_v_s};
    amrex::ParallelDescriptor::ReduceRealMax(active_maxima, 6);
    double const min_en_td = -extrema[0];
    double const max_en_td = extrema[1];
    int above_location[2] = {-1, -1};
    double above_details[4] = {max_en_td, 0.0, 0.0, 0.0};
    if (counts[1] > 0) {
        int owner = local.max_above_range_en_td == max_en_td
            ? amrex::ParallelDescriptor::MyProc()
            : std::numeric_limits<int>::max();
        amrex::ParallelDescriptor::ReduceIntMin(owner);
        if (amrex::ParallelDescriptor::MyProc() == owner) {
            above_location[0] = local.max_above_range_i;
            above_location[1] = local.max_above_range_j;
            above_details[1] = local.max_above_range_electron_density_m3;
            above_details[2] = local.max_above_range_source_rate_m3_s;
            above_details[3] =
                local.max_above_range_conductivity_proxy_per_m_v_s;
        }
        amrex::ParallelDescriptor::Bcast(above_location, 2, owner);
        amrex::ParallelDescriptor::Bcast(above_details, 4, owner);
    }
    if (counts[1] > 0 || counts[2] > 0) {
        std::ostringstream message;
        message << std::scientific << std::setprecision(17)
                << "electron closure range violation at " << stage
                << ": above_range_cells=" << counts[1]
                << ", invalid_cells=" << counts[2]
                << ", realized_min_en_td=" << min_en_td
                << ", realized_max_en_td=" << max_en_td
                << ", valid=[" << config.electron_closure->MinEnTd()
                << ", " << config.electron_closure->MaxEnTd() << "] Td";
        if (counts[1] > 0) {
            message << ", max_above_cell=(" << above_location[0] << ","
                    << above_location[1] << ")"
                    << ", max_above_electron_density_m3=" << above_details[1]
                    << ", max_above_source_rate_m3_s=" << above_details[2]
                    << ", max_above_electron_conductivity_S_per_m="
                    << qe * above_details[3];
        }
        throw std::runtime_error(message.str());
    }
    auto const held_fraction = [](double held, double total) {
        return total > 0.0 ? held / total : 0.0;
    };
    double const electron_integral_fraction =
        held_fraction(active_weights[1], active_weights[0]);
    double const source_integral_fraction =
        held_fraction(active_weights[3], active_weights[2]);
    double const conductivity_integral_fraction =
        held_fraction(active_weights[5], active_weights[4]);
    double const electron_peak_fraction =
        held_fraction(active_maxima[1], active_maxima[0]);
    double const source_peak_fraction =
        held_fraction(active_maxima[3], active_maxima[2]);
    double const conductivity_peak_fraction =
        held_fraction(active_maxima[5], active_maxima[4]);
    double const electron_fraction = std::max(
        electron_integral_fraction, electron_peak_fraction);
    double const source_fraction = std::max(
        source_integral_fraction, source_peak_fraction);
    double const conductivity_fraction = build_mobility
        ? std::max(conductivity_integral_fraction, conductivity_peak_fraction)
        : 0.0;
    if (!std::isfinite(electron_fraction)
        || !std::isfinite(source_fraction)
        || !std::isfinite(conductivity_fraction)) {
        throw std::runtime_error(
            "electron closure active below-range fractions are non-finite");
    }
    // Below the positive proxy node the v3 table holds its physical E/N=0
    // asymptote; retain the fractions as diagnostics, not validity warnings.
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
    m_last_diagnostics.closure_max_held_below_electron_fraction = std::max(
        m_last_diagnostics.closure_max_held_below_electron_fraction,
        electron_fraction);
    m_last_diagnostics.closure_max_held_below_source_fraction = std::max(
        m_last_diagnostics.closure_max_held_below_source_fraction,
        source_fraction);
    m_last_diagnostics.closure_max_held_below_conductivity_fraction = std::max(
        m_last_diagnostics.closure_max_held_below_conductivity_fraction,
        conductivity_fraction);
}

void RreaAmrexAdvance::AdvanceOneStep(
    double dt_s,
    RreaAmrexAdvanceConfig const& config)
{
    if (!std::isfinite(dt_s) || dt_s <= 0.0) {
        throw std::runtime_error(
            "RreaAmrexAdvance requires finite, positive dt");
    }
    AdvanceOneStepMaxwell(dt_s, config);
}

// ---------------------------------------------------------------------------
// Maxwell TM branch (field_model = maxwell_rz_yee_material_coupled).
//
// Governing update per step (SI, axisymmetric m=0, TM triplet Er/Ez/Btheta):
//     d(E_scattered)/dt = c^2 curl B - J_total / eps0
//     d(Btheta)/dt      = -(curl E)_theta
// with the static ambient profile E_amb carried separately (its sources are
// the thundercloud, quasi-static on our record).  Conduction enters through
// J_total = J_fluid + J_kinetic where J_fluid is the fluid's OWN committed
// donor-upwind face current (which responded to E_total), so there is no
// sigma term to double count, and fluid continuity and the field equation
// share one identical current. Each adaptive material substep is certified
// against the configured conductive, diffusive and reaction guards below.
// ---------------------------------------------------------------------------

namespace {

// Build the analytic ambient directly as the compatible Yee-face gradient of
// one scalar potential.  This is stronger than averaging cell-centered
// derivatives: the mixed face differences commute exactly, so the interior
// discrete curl seen by MaxwellAdvanceB is round-off zero.  The physical
// boundary ghosts written by InitializePhi live on the boundary face, hence
// the half-cell denominator at non-periodic high/low faces.
void compatible_gradient_to_faces(
    amrex::MultiFab const& phi,
    amrex::Geometry const& geom,
    amrex::Array<std::unique_ptr<amrex::MultiFab>, AMREX_SPACEDIM>& faces)
{
    auto const dx = geom.CellSizeArray();
    auto const domain = geom.Domain();
    for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
        auto& face = *faces[dir];
        for (amrex::MFIter mfi(face); mfi.isValid(); ++mfi) {
            auto const box = mfi.validbox();
            auto const p = phi.const_array(mfi);
            auto const e = face.array(mfi);
            amrex::LoopOnCpu(box, [&](int i, int j, int k) {
                if (dir == 0) {
                    int const ilo = domain.smallEnd(0);
                    int const ihi = domain.bigEnd(0);
                    if (i <= ilo) {
                        e(i, j, k) = 0.0;  // axis symmetry
                    } else {
                        double const spacing = i > ihi
                            ? 0.5 * dx[0]
                            : dx[0];
                        e(i, j, k) = -(
                            static_cast<double>(p(i, j, k))
                            - static_cast<double>(p(i - 1, j, k)))
                            / spacing;
                    }
                }
#if (AMREX_SPACEDIM >= 2)
                else {
                    int const jlo = domain.smallEnd(1);
                    int const jhi = domain.bigEnd(1);
                    double spacing = dx[1];
                    if (!geom.isPeriodic(1) && (j <= jlo || j > jhi)) {
                        spacing = 0.5 * dx[1];
                    }
                    e(i, j, k) = -(
                        static_cast<double>(p(i, j, k))
                        - static_cast<double>(p(i, j - 1, k)))
                        / spacing;
                }
#endif
            });
        }
        face.OverrideSync(geom.periodicity());
    }
}

// Reduce a face MultiFab component to one replicated full-domain vector.
// Adjacent boxes share interface faces with identical values, so the robust
// reduction is sum(value)/sum(count).
void face_to_full_vector(
    amrex::MultiFab const& faces,
    int component,
    int stride,
    std::vector<double>& value_out,
    std::vector<double>& scratch_count)
{
    std::fill(value_out.begin(), value_out.end(), 0.0);
    scratch_count.assign(value_out.size(), 0.0);
    for (amrex::MFIter mfi(faces); mfi.isValid(); ++mfi) {
        auto const box = mfi.validbox();
        auto const arr = faces.const_array(mfi);
        amrex::LoopOnCpu(box, [&](int i, int j, int k) {
            std::size_t const f = static_cast<std::size_t>(i)
                + static_cast<std::size_t>(stride) * j;
            value_out[f] += static_cast<double>(arr(i, j, k, component));
            scratch_count[f] += 1.0;
        });
    }
    amrex::ParallelDescriptor::ReduceRealSum(
        value_out.data(), static_cast<int>(value_out.size()));
    amrex::ParallelDescriptor::ReduceRealSum(
        scratch_count.data(), static_cast<int>(scratch_count.size()));
    for (std::size_t f = 0; f < value_out.size(); ++f) {
        if (scratch_count[f] > 0.0) { value_out[f] /= scratch_count[f]; }
    }
}

// Write a replicated full-domain face vector back into a face MultiFab.
void full_vector_to_face(
    std::vector<double> const& values,
    int stride,
    amrex::MultiFab& faces)
{
    for (amrex::MFIter mfi(faces); mfi.isValid(); ++mfi) {
        auto const box = mfi.validbox();
        auto const arr = faces.array(mfi);
        amrex::LoopOnCpu(box, [&](int i, int j, int k) {
            std::size_t const f = static_cast<std::size_t>(i)
                + static_cast<std::size_t>(stride) * j;
            arr(i, j, k) = static_cast<amrex::Real>(values[f]);
        });
    }
}

}  // namespace

void RreaAmrexAdvance::BindKineticCurrent(
    std::vector<double> const* jr_index,
    std::vector<double> const* jz_index,
    int pad_cells,
    double charge_per_index_flux_c)
{
    m_kinetic_jr_index = jr_index;
    m_kinetic_jz_index = jz_index;
    m_kinetic_pad_cells = pad_cells;
    m_kinetic_charge_per_index_flux_c = charge_per_index_flux_c;
}

void RreaAmrexAdvance::PrimeMaxwellContinuityReference()
{
    if (m_levels.size() != 1) {
        throw std::runtime_error(
            "the Maxwell continuity reference is single-level");
    }
    if (!m_maxwell_rho_previous) {
        auto const& level = m_levels[0];
        m_maxwell_rho_previous = std::make_unique<amrex::MultiFab>(
            level.box_array, level.distribution_map, 1, 0);
    }
    AssembleTotalCharge(false);
    amrex::MultiFab::Copy(
        *m_maxwell_rho_previous, *m_rho_total[0], 0, 0, 1, 0);
    m_maxwell_continuity_primed = true;
}

void RreaAmrexAdvance::InitializeMaxwellState()
{
    if (m_levels.size() != 1) {
        throw std::runtime_error(
            "the Maxwell TM branch is single-level (pinned mode contract)");
    }
    auto const& geom = m_levels[0].geom;
    auto const& domain = geom.Domain();
    m_maxwell.nr = domain.length(0);
    m_maxwell.nz = domain.length(1);
    m_maxwell.dr = geom.CellSize(0);
    m_maxwell.dz = geom.CellSize(1);
    m_maxwell.z_lo = geom.ProbLo(1);
    m_maxwell.resize();
    m_maxwell_er_ambient.assign(m_maxwell.er.size(), 0.0);
    m_maxwell_ez_ambient.assign(m_maxwell.ez.size(), 0.0);
    m_maxwell_ambient_initialized = false;
    m_maxwell_initialized = true;
}

// The static ambient is reconstructed from its analytic potential rather than
// checkpointed.  Taking its gradient directly on the Maxwell faces makes the
// discrete curl identically zero; in particular the production radial taper
// retains the Er fringe that cancels d(Ez)/dr.
void RreaAmrexAdvance::InitializeMaxwellAmbient(
    RreaAmrexAdvanceConfig const& config)
{
    auto const& level = m_levels[0];
    amrex::MultiFab phi(level.phi->boxArray(),
                        level.phi->DistributionMap(), 1, level.phi->nGrow());
    RreaFieldInitializer::InitializePhi(
        phi, level.geom, config.field_initializer);

    FaceFabArray faces;
    for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
        faces[dir] = std::make_unique<amrex::MultiFab>(
            amrex::convert(level.efield_x->boxArray(),
                           amrex::IntVect::TheDimensionVector(dir)),
            level.efield_x->DistributionMap(), 1, 0);
    }
    compatible_gradient_to_faces(phi, level.geom, faces);
    std::vector<double> count;
    face_to_full_vector(
        *faces[0], 0, m_maxwell.nr + 1, m_maxwell_er_ambient, count);
    face_to_full_vector(
        *faces[1], 0, m_maxwell.nr, m_maxwell_ez_ambient, count);

    // The ambient must be curl-free BY CONSTRUCTION (both face families are
    // differences of the one phi, so the discrete (curl E)_theta telescopes
    // to exact cancellation): verify it at every interior Btheta corner
    // rather than document it.  A violation means the construction changed
    // and the retained radial fringe is no longer the legitimate curl-free
    // complement of the tapered column -- fail closed at initialization.
    {
        double curl_max = 0.0;
        double scale_max = 0.0;
        for (int j = 1; j < m_maxwell.nz; ++j) {
            for (int i = 1; i < m_maxwell.nr; ++i) {
                double const er_hi = m_maxwell_er_ambient[
                    static_cast<std::size_t>(i)
                    + static_cast<std::size_t>(m_maxwell.nr + 1) * j];
                double const er_lo = m_maxwell_er_ambient[
                    static_cast<std::size_t>(i)
                    + static_cast<std::size_t>(m_maxwell.nr + 1) * (j - 1)];
                double const ez_hi = m_maxwell_ez_ambient[
                    static_cast<std::size_t>(i)
                    + static_cast<std::size_t>(m_maxwell.nr) * j];
                double const ez_lo = m_maxwell_ez_ambient[
                    static_cast<std::size_t>(i - 1)
                    + static_cast<std::size_t>(m_maxwell.nr) * j];
                double const curl_theta = (er_hi - er_lo) / m_maxwell.dz
                    - (ez_hi - ez_lo) / m_maxwell.dr;
                double const scale = (std::abs(er_hi) + std::abs(er_lo))
                        / m_maxwell.dz
                    + (std::abs(ez_hi) + std::abs(ez_lo)) / m_maxwell.dr;
                curl_max = std::max(curl_max, std::abs(curl_theta));
                scale_max = std::max(scale_max, scale);
            }
        }
        if (!(curl_max <= 1.0e-12 * std::max(scale_max, 1.0))) {
            throw std::runtime_error(
                "ambient field construction is no longer curl-free: "
                "max |curl_theta| = " + std::to_string(curl_max)
                + " against gradient scale " + std::to_string(scale_max));
        }
    }
    m_maxwell_ambient_initialized = true;
}

// Publish the authoritative total Yee faces to every consumer and rebuild the
// cell averages used by closure evaluation and diagnostics.  This is also the
// restart handoff: the scattered checkpoint plus reconstructed ambient, not a
// face field re-interpolated from checkpointed cell averages, owns the state.
void RreaAmrexAdvance::CommitMaxwellTotalField()
{
    auto const& level = m_levels[0];
    std::vector<double> total_r(m_maxwell.er.size());
    std::vector<double> total_z(m_maxwell.ez.size());
    for (std::size_t f = 0; f < total_r.size(); ++f) {
        total_r[f] = m_maxwell.er[f] + m_maxwell_er_ambient[f];
    }
    for (std::size_t f = 0; f < total_z.size(); ++f) {
        total_z[f] = m_maxwell.ez[f] + m_maxwell_ez_ambient[f];
    }
    full_vector_to_face(total_r, m_maxwell.nr + 1, *m_face_efield[0][0]);
    full_vector_to_face(total_z, m_maxwell.nr, *m_face_efield[0][1]);

    for (amrex::MFIter mfi(*level.efield_x); mfi.isValid(); ++mfi) {
        auto const box = mfi.validbox();
        auto const ex = level.efield_x->array(mfi);
        auto const ez_cell = level.efield_z->array(mfi);
        amrex::LoopOnCpu(box, [&](int i, int j, int k) {
            std::size_t const r_lo_f = static_cast<std::size_t>(i)
                + static_cast<std::size_t>(m_maxwell.nr + 1) * j;
            std::size_t const z_lo_f = static_cast<std::size_t>(i)
                + static_cast<std::size_t>(m_maxwell.nr) * j;
            ex(i, j, k) = static_cast<amrex::Real>(
                0.5 * (total_r[r_lo_f] + total_r[r_lo_f + 1]));
            ez_cell(i, j, k) = static_cast<amrex::Real>(
                0.5 * (total_z[z_lo_f]
                       + total_z[z_lo_f + m_maxwell.nr]));
        });
    }
    level.efield_x->FillBoundary(level.geom.periodicity());
    level.efield_z->FillBoundary(level.geom.periodicity());
}

double RreaAmrexAdvance::MaxwellBthetaAt(double r_m, double z_m) const noexcept
{
    if (!m_maxwell_initialized || m_maxwell.nr <= 0 || m_maxwell.nz <= 0
        || r_m <= 0.0) {
        return 0.0;
    }
    double const fr = std::clamp(r_m / m_maxwell.dr, 0.0,
        static_cast<double>(m_maxwell.nr));
    double const fz = std::clamp((z_m - m_maxwell.z_lo) / m_maxwell.dz, 0.0,
        static_cast<double>(m_maxwell.nz));
    int const i0 = std::min(static_cast<int>(std::floor(fr)), m_maxwell.nr - 1);
    int const j0 = std::min(static_cast<int>(std::floor(fz)), m_maxwell.nz - 1);
    int const i1 = i0 + 1;
    int const j1 = j0 + 1;
    double const tr = fr - i0;
    double const tz = fz - j0;
    return (1.0 - tr) * ((1.0 - tz) * m_maxwell.Bt(i0, j0)
                         + tz * m_maxwell.Bt(i0, j1))
        + tr * ((1.0 - tz) * m_maxwell.Bt(i1, j0)
                + tz * m_maxwell.Bt(i1, j1));
}

void RreaAmrexAdvance::AdvanceOneStepMaxwell(
    double dt_s, RreaAmrexAdvanceConfig const& config)
{
    ValidateEvolutionConfig(config);
    if (!m_maxwell_initialized) {
        InitializeMaxwellState();
    }
    double const maxwell_cfl = m_maxwell.CflNumber(dt_s);
    if (!std::isfinite(maxwell_cfl) || !(maxwell_cfl < 1.0)) {
        throw std::runtime_error(
            "Maxwell TM violates the two-dimensional Yee CFL condition: "
            "c*dt*sqrt(dr^-2+dz^-2)=" + std::to_string(maxwell_cfl)
            + " must be finite and < 1");
    }
    if (!m_maxwell_ambient_initialized) {
        InitializeMaxwellAmbient(config);
        // Fresh runs and restarts both enter here.  Recommit from the exact
        // Yee checkpoint state plus the reconstructed analytic ambient before
        // closure/drift consumes the field.
        CommitMaxwellTotalField();
    }
    if (m_kinetic_jr_index == nullptr || m_kinetic_jz_index == nullptr) {
        throw std::runtime_error(
            "the Maxwell TM step requires the kinetic net-chord current to "
            "be bound before AdvanceOneStep");
    }
    m_last_diagnostics.max_normalized_reaction_charge_residual = 0.0;
    m_last_diagnostics.closure_evaluated = false;
    m_last_diagnostics.closure_min_en_td = 0.0;
    m_last_diagnostics.closure_max_en_td = 0.0;
    m_last_diagnostics.closure_held_below_cells = 0;
    m_last_diagnostics.closure_max_held_below_electron_fraction = 0.0;
    m_last_diagnostics.closure_max_held_below_source_fraction = 0.0;
    m_last_diagnostics.closure_max_held_below_conductivity_fraction = 0.0;
    m_last_diagnostics.maxwell_active = true;
    m_last_diagnostics.maxwell_charge_continuity_max_relative = 0.0;
    m_last_diagnostics.maxwell_charge_continuity_max_abs_e_per_cell = 0.0;
    m_last_diagnostics.maxwell_max_dt_sigma_face_over_eps0 = 0.0;
    m_last_diagnostics.fluid_max_explicit_diffusion_number = 0.0;
    m_last_diagnostics.material_substeps = 0;
    m_last_diagnostics.fluid_max_reaction_number = 0.0;
    m_last_diagnostics.maxwell_joule_work_j = 0.0;
    m_last_diagnostics.maxwell_poynting_out_j = 0.0;
    m_last_diagnostics.maxwell_energy_balance_residual_j = 0.0;
    m_last_diagnostics.maxwell_jz_moment_a_m = 0.0;

    bool const mobility_table = table_mobility_selected(config.fluid);
    bool const attachment_table = table_attachment_selected(config.fluid);
    if (mobility_table || attachment_table) {
        EvaluateClosureFields(
            config, mobility_table, attachment_table,
            "beginning of step (maxwell)");
    }

    // Reactions, carrier transport and Maxwell share equal adaptive material
    // substeps.  The outer-step source rates remain intact until the final
    // half reaction, so their known time integral is distributed uniformly.
    auto& fluid = *m_fluids[0];
    auto const& level = m_levels[0];
    // A tiny non-mutating face build measures the current stiffness.  Choose
    // enough shared fluid/Maxwell steps to meet all configured accuracy
    // targets; the realized transport and reaction builds enforce guards.
    fluid.ComputeConductivity(
        config.fluid, level.density_ratio,
        mobility_table ? m_mu_e_cell[0].get() : nullptr);
    fluid.PrepareExplicitCarrierTransport(
        level.geom, config.fluid, level.density_ratio);
    double constexpr probe_fraction = 1.0e-6;
    auto const probe = fluid.BuildExplicitFaceTransport(
        dt_s * probe_fraction, level.geom,
        amrex::GetArrOfConstPtrs(m_face_efield[0]), config.fluid,
        amrex::GetArrOfPtrs(m_face_number_flux[0]),
        mobility_table ? m_mu_e_cell[0].get() : nullptr,
        mobility_table ? m_diffusion_tensor_e_cell[0].get() : nullptr);
    double const full_conduction = dt_s
        * probe.max_face_conductivity_siemens_per_m / eps0;
    double const full_diffusion =
        probe.max_explicit_diffusion_number / probe_fraction;
    double const full_reaction = dt_s * fluid.MaxReactionFrequency(
        config.fluid, attachment_table ? m_nu_att_cell[0].get() : nullptr);
    if (!std::isfinite(full_conduction) || !std::isfinite(full_diffusion)
        || !std::isfinite(full_reaction)) {
        throw std::runtime_error("fluid/Maxwell coupling stiffness is non-finite");
    }
    double const required_substeps = std::max({
        full_conduction / config.material_conduction_target,
        full_diffusion / config.material_diffusion_target,
        full_reaction / config.material_reaction_target});
    if (required_substeps > config.material_max_substeps) {
        throw std::runtime_error(
            "fluid/Maxwell coupling exceeds configured maximum substeps");
    }
    int const coupling_substeps = std::max(
        config.material_min_substeps,
        static_cast<int>(std::ceil(required_substeps)));
    m_last_diagnostics.material_substeps = coupling_substeps;
    if (coupling_substeps != m_maxwell_coupling_substeps) {
        amrex::Print() << "RREA fluid/Maxwell coupling substeps="
            << coupling_substeps << " (unsplit conduction="
            << full_conduction << ", diffusion=" << full_diffusion
            << ", reaction=" << full_reaction << ")\n";
        m_maxwell_coupling_substeps = coupling_substeps;
    }
    double const coupling_dt_s = dt_s / static_cast<double>(coupling_substeps);
    std::vector<double> jr_total;
    std::vector<double> jz_total;
    std::vector<double> jr_average(m_maxwell.er.size(), 0.0);
    std::vector<double> jz_average(m_maxwell.ez.size(), 0.0);
    double const energy_before = MaxwellFieldEnergyChangeFromAmbient(
        m_maxwell, m_maxwell_er_ambient, m_maxwell_ez_ambient);
    double const b_restagger_dt = 0.5 * (dt_s - coupling_dt_s);
    MaxwellAdvanceB(m_maxwell, b_restagger_dt);
    auto const advance_half_reaction = [&](bool clear_sources) {
        double const reaction_number = coupling_dt_s
            * fluid.MaxReactionFrequency(
                config.fluid,
                attachment_table ? m_nu_att_cell[0].get() : nullptr);
        m_last_diagnostics.fluid_max_reaction_number = std::max(
            m_last_diagnostics.fluid_max_reaction_number, reaction_number);
        if (reaction_number > config.material_reaction_guard) {
            throw std::runtime_error(
                "reaction substep out of configured range: dt_sub*rate = "
                + std::to_string(reaction_number) + " > "
                + std::to_string(config.material_reaction_guard));
        }
        fluid.UpdateFromIonizationSource(
            0.5 * coupling_dt_s, config.fluid, level.density_ratio,
            attachment_table ? m_nu_att_cell[0].get() : nullptr,
            clear_sources);
        m_last_diagnostics.max_normalized_reaction_charge_residual = std::max(
            m_last_diagnostics.max_normalized_reaction_charge_residual,
            fluid.LastReactionChargeConservationResidual());
    };
    for (int substep = 0; substep < coupling_substeps; ++substep) {
        if (substep > 0 && mobility_table) {
            EvaluateClosureFields(
                config, true, false,
                "beginning of fluid/Maxwell substep");
        }
        advance_half_reaction(false);
        fluid.ComputeConductivity(
            config.fluid, level.density_ratio,
            mobility_table ? m_mu_e_cell[0].get() : nullptr);
        fluid.PrepareExplicitCarrierTransport(
            level.geom, config.fluid, level.density_ratio);
        auto const face_transport = fluid.BuildExplicitFaceTransport(
            coupling_dt_s, level.geom,
            amrex::GetArrOfConstPtrs(m_face_efield[0]), config.fluid,
            amrex::GetArrOfPtrs(m_face_number_flux[0]),
            mobility_table ? m_mu_e_cell[0].get() : nullptr,
            mobility_table ? m_diffusion_tensor_e_cell[0].get() : nullptr);
        amrex::Real max_dt_sigma_over_eps0 = static_cast<amrex::Real>(
            coupling_dt_s
            * face_transport.max_face_conductivity_siemens_per_m / eps0);
        amrex::ParallelDescriptor::ReduceRealMax(max_dt_sigma_over_eps0);
        m_last_diagnostics.maxwell_max_dt_sigma_face_over_eps0 = std::max(
            m_last_diagnostics.maxwell_max_dt_sigma_face_over_eps0,
            static_cast<double>(max_dt_sigma_over_eps0));
        if (max_dt_sigma_over_eps0
            > amrex::Real(config.material_conduction_guard)) {
            throw std::runtime_error(
                "explicit conduction substep out of configured range: "
                "max(dt_sub*sigma_face/eps0) = "
                + std::to_string(static_cast<double>(max_dt_sigma_over_eps0))
                + " > " + std::to_string(config.material_conduction_guard));
        }
        m_last_diagnostics.fluid_max_explicit_diffusion_number = std::max(
            m_last_diagnostics.fluid_max_explicit_diffusion_number,
            face_transport.max_explicit_diffusion_number);
        if (face_transport.max_explicit_diffusion_number
            > config.material_diffusion_guard) {
            throw std::runtime_error(
                "explicit diffusion substep out of configured range: number = "
                + std::to_string(face_transport.max_explicit_diffusion_number)
                + " > " + std::to_string(config.material_diffusion_guard));
        }
        fluid.ApplyExplicitCarrierTransport(
            coupling_dt_s, level.geom,
            amrex::GetArrOfPtrs(m_face_number_flux[0]), config.fluid,
            level.density_ratio, config.collect_ion_drift_center_diagnostics);

        AssembleTotalFaceCurrent(jr_total, jz_total);
        for (std::size_t f = 0; f < jr_total.size(); ++f) {
            jr_average[f] += jr_total[f] / coupling_substeps;
        }
        for (std::size_t f = 0; f < jz_total.size(); ++f) {
            jz_average[f] += jz_total[f] / coupling_substeps;
        }
        double const poynting_before = MaxwellBoundaryPoyntingPower();
        double const joule_before = MaxwellJoulePowerAndJzMoment(
            jr_total, jz_total);
        MaxwellStep(
            m_maxwell, coupling_dt_s, nullptr, nullptr,
            &jr_total, &jz_total, nullptr, nullptr);
        m_last_diagnostics.maxwell_joule_work_j += 0.5 * coupling_dt_s
            * (joule_before
               + MaxwellJoulePowerAndJzMoment(jr_total, jz_total, false));
        m_last_diagnostics.maxwell_poynting_out_j += coupling_dt_s * 0.5
            * (poynting_before + MaxwellBoundaryPoyntingPower());
        CommitMaxwellTotalField();
        if (attachment_table) {
            EvaluateClosureFields(
                config, false, true, "end of fluid/Maxwell substep");
        }
        advance_half_reaction(substep + 1 == coupling_substeps);
    }
    // Checkpoints and Huygens frames retain the outer leapfrog convention:
    // E(t), B(t-dt/2).  This also makes changing the next step's adaptive
    // count independent of the previous count.
    MaxwellAdvanceB(m_maxwell, -b_restagger_dt);
    MaxwellSilverMueller(m_maxwell);
    m_last_diagnostics.maxwell_jz_moment_a_m /= coupling_substeps;
    fluid.ComputeConductivity(
        config.fluid, level.density_ratio,
        mobility_table ? m_mu_e_cell[0].get() : nullptr);

    if (!m_maxwell_continuity_primed || !m_maxwell_rho_previous) {
        throw std::runtime_error(
            "Maxwell material continuity reference was not primed before the step");
    }
    AssembleTotalCharge(false);
    VerifyMaterialContinuity(config, dt_s, jr_average, jz_average);
    m_last_diagnostics.maxwell_btheta_max_t = 0.0;
    for (double const value : m_maxwell.btheta) {
        m_last_diagnostics.maxwell_btheta_max_t = std::max(
            m_last_diagnostics.maxwell_btheta_max_t, std::abs(value));
    }
    m_last_diagnostics.maxwell_scattered_energy_j =
        MaxwellFieldEnergy(m_maxwell);
    m_last_diagnostics.maxwell_energy_change_from_ambient_j =
        MaxwellFieldEnergyChangeFromAmbient(
            m_maxwell, m_maxwell_er_ambient, m_maxwell_ez_ambient);
    m_last_diagnostics.maxwell_energy_balance_residual_j =
        m_last_diagnostics.maxwell_energy_change_from_ambient_j - energy_before
        + m_last_diagnostics.maxwell_joule_work_j
        + m_last_diagnostics.maxwell_poynting_out_j;

    RecordGaussMonitor();
    amrex::MultiFab::Copy(
        *m_maxwell_rho_previous, *m_rho_total[0], 0, 0, 1, 0);
    m_kinetic_jr_index = nullptr;
    m_kinetic_jz_index = nullptr;
}

void RreaAmrexAdvance::AssembleTotalFaceCurrent(
    std::vector<double>& jr_total, std::vector<double>& jz_total)
{
    // J_total on the faces: fluid committed currents (qe * [Gamma+ - Gamma-
    // - Gamma_e], species components 0/1/2) plus the kinetic net-chord
    // deposit converted from index-space flux to A/m^2.
    jr_total.assign(m_maxwell.er.size(), 0.0);
    jz_total.assign(m_maxwell.ez.size(), 0.0);
    {
        std::vector<double> species(m_maxwell.er.size(), 0.0);
        std::vector<double> count;
        for (int comp = 0; comp < 3; ++comp) {
            double const sign = comp == 0 ? 1.0 : -1.0;
            face_to_full_vector(
                *m_face_number_flux[0][0], comp, m_maxwell.nr + 1,
                species, count);
            for (std::size_t f = 0; f < jr_total.size(); ++f) {
                jr_total[f] += sign * qe * species[f];
            }
        }
        species.assign(m_maxwell.ez.size(), 0.0);
        for (int comp = 0; comp < 3; ++comp) {
            double const sign = comp == 0 ? 1.0 : -1.0;
            face_to_full_vector(
                *m_face_number_flux[0][1], comp, m_maxwell.nr,
                species, count);
            for (std::size_t f = 0; f < jz_total.size(); ++f) {
                jz_total[f] += sign * qe * species[f];
            }
        }
    }
    {
        // Kinetic: rank-local padded index-space sums -> physical faces.  The
        // conversion is shared with the standalone continuity smoke so the
        // RZ areas and absorbing-boundary loss of transverse pad support are
        // tested, not only documented.  Normal current on the physical
        // boundary face is retained; no guard current is clamped inward.
        std::vector<double> jr_kin;
        std::vector<double> jz_kin;
        ConvertPaddedIndexCurrentToPhysicalRZ(
            m_maxwell.nr, m_maxwell.nz, m_maxwell.dr, m_maxwell.dz,
            m_kinetic_pad_cells, m_kinetic_charge_per_index_flux_c,
            *m_kinetic_jr_index, *m_kinetic_jz_index, jr_kin, jz_kin);
        amrex::ParallelDescriptor::ReduceRealSum(
            jr_kin.data(), static_cast<int>(jr_kin.size()));
        amrex::ParallelDescriptor::ReduceRealSum(
            jz_kin.data(), static_cast<int>(jz_kin.size()));
        for (std::size_t f = 0; f < jr_total.size(); ++f) {
            jr_total[f] += jr_kin[f];
        }
        for (std::size_t f = 0; f < jz_total.size(); ++f) {
            jz_total[f] += jz_kin[f];
        }
    }
}

void RreaAmrexAdvance::VerifyMaterialContinuity(
    RreaAmrexAdvanceConfig const& config,
    double dt_s,
    std::vector<double> const& jr_total,
    std::vector<double> const& jz_total)
{
    // End-to-end MATERIAL continuity before publishing the outer step. rho^n was
    // captured from the actual bound WarpX particle deposit plus persisted
    // fluid charge.  rho^{n+1} is assembled from those same objects by the
    // caller (AssembleTotalCharge). jr_total/jz_total are the time averages
    // of the physical face vectors already used by Ampere's law. This therefore
    // covers survival, birth, kinetic/fluid transfer, annihilation,
    // resampling, and absorbing escape without using the segment
    // depositor's synthetic endpoint-rho scratch.
    auto const& level = m_levels[0];
    auto& fluid = *m_fluids[0];
    double const absolute_allowance_e = kMaterialContinuityAbsoluteMacroFraction
        * config.minimum_represented_charge_e;
    double local_max_relative = 0.0;
    double local_max_abs_e = 0.0;
    int local_max_i = -1;
    int local_max_j = -1;
    double local_max_old = 0.0;
    double local_max_new = 0.0;
    double local_max_divergence = 0.0;
    double local_max_residual = 0.0;
    double local_max_residual_e = 0.0;
    auto const& rho_new = *m_rho_total[0];
    auto const& rho_old = *m_maxwell_rho_previous;
    for (amrex::MFIter mfi(rho_new); mfi.isValid(); ++mfi) {
        auto const box = mfi.validbox();
        auto const new_arr = rho_new.const_array(mfi);
        auto const old_arr = rho_old.const_array(mfi);
        auto const particle_arr = level.rho_c_per_m3->const_array(mfi);
        auto const fluid_arr = fluid.FluidChargeDensity().const_array(mfi);
        amrex::LoopOnCpu(box, [&](int i, int j, int k) {
            double const r_lo_face = i * m_maxwell.dr;
            double const r_hi_face = (i + 1) * m_maxwell.dr;
            double const r_c = (i + 0.5) * m_maxwell.dr;
            std::size_t const jr_lo_f = static_cast<std::size_t>(i)
                + static_cast<std::size_t>(m_maxwell.nr + 1) * j;
            std::size_t const jr_hi_f = jr_lo_f + 1;
            std::size_t const jz_lo_f = static_cast<std::size_t>(i)
                + static_cast<std::size_t>(m_maxwell.nr) * j;
            std::size_t const jz_hi_f = jz_lo_f + m_maxwell.nr;
            double const radial_hi =
                r_hi_face * jr_total[jr_hi_f] / (r_c * m_maxwell.dr);
            double const radial_lo =
                r_lo_face * jr_total[jr_lo_f] / (r_c * m_maxwell.dr);
            double const axial_hi = jz_total[jz_hi_f] / m_maxwell.dz;
            double const axial_lo = jz_total[jz_lo_f] / m_maxwell.dz;
            double const old_value = static_cast<double>(old_arr(i, j, k));
            double const new_value = static_cast<double>(new_arr(i, j, k));
            double const residual = new_value - old_value
                + dt_s * (radial_hi - radial_lo + axial_hi - axial_lo);
            double const particle_value = static_cast<double>(
                particle_arr(i, j, k));
            double const fluid_value = static_cast<double>(
                fluid_arr(i, j, k));
            double const relative_scale = std::abs(particle_value)
                + std::abs(fluid_value) + std::abs(old_value)
                + dt_s * (std::abs(radial_hi) + std::abs(radial_lo)
                          + std::abs(axial_hi) + std::abs(axial_lo));
            double const cell_volume = pi
                * (r_hi_face * r_hi_face - r_lo_face * r_lo_face)
                * m_maxwell.dz;
            double const residual_e = std::abs(residual)
                * cell_volume / qe;
            double const absolute_floor = absolute_allowance_e * qe
                / (cell_volume * kMaterialContinuityRelativeTolerance);
            double relative = std::abs(residual) / std::max(
                {relative_scale, absolute_floor,
                 std::numeric_limits<double>::min()});
            if (!std::isfinite(relative)) {
                relative = std::numeric_limits<double>::infinity();
            }
            local_max_abs_e = std::max(local_max_abs_e, residual_e);
            if (relative > local_max_relative) {
                local_max_relative = relative;
                local_max_i = i;
                local_max_j = j;
                local_max_old = old_value;
                local_max_new = new_value;
                local_max_divergence =
                    radial_hi - radial_lo + axial_hi - axial_lo;
                local_max_residual = residual;
                local_max_residual_e = residual_e;
            }
        });
    }
    double const rank_local_max_relative = local_max_relative;
    double maxima[2] = {local_max_relative, local_max_abs_e};
    amrex::ParallelDescriptor::ReduceRealMax(maxima, 2);
    local_max_relative = maxima[0];
    local_max_abs_e = maxima[1];
    m_last_diagnostics.maxwell_charge_continuity_max_relative =
        local_max_relative;
    m_last_diagnostics.maxwell_charge_continuity_max_abs_e_per_cell =
        local_max_abs_e;
    if (!std::isfinite(local_max_relative)
        || local_max_relative > kMaterialContinuityRelativeTolerance) {
        int owner_rank = rank_local_max_relative == local_max_relative
            ? amrex::ParallelDescriptor::MyProc()
            : std::numeric_limits<int>::max();
        amrex::ParallelDescriptor::ReduceIntMin(owner_rank);
        int location[2] = {local_max_i, local_max_j};
        double details[5] = {
            local_max_old,
            local_max_new,
            local_max_divergence,
            local_max_residual,
            local_max_residual_e};
        amrex::ParallelDescriptor::Bcast(location, 2, owner_rank);
        amrex::ParallelDescriptor::Bcast(details, 5, owner_rank);
        std::ostringstream message;
        message << std::scientific << std::setprecision(17)
                << "actual particle+fluid Maxwell continuity failed before "
                   "outer-step commit: max relative residual="
                << local_max_relative
                << ", tolerance=" << kMaterialContinuityRelativeTolerance
                << ", local_max_cell=(" << location[0] << ","
                << location[1] << ")"
                << ", rho_old=" << details[0]
                << ", rho_new=" << details[1]
                << ", div_j=" << details[2]
                << ", residual=" << details[3]
                << ", residual_e_per_cell=" << details[4]
                << ", absolute_allowance_e=" << absolute_allowance_e
                << ", minimum_represented_charge_e="
                << config.minimum_represented_charge_e;
        throw std::runtime_error(message.str());
    }
}

double RreaAmrexAdvance::MaxwellBoundaryPoyntingPower() const
{
    // Boundary Poynting power of the TOTAL field: (E x B)/mu0 . dA over the
    // outer radial ring and the top/bottom annuli, trapezoid-centred on the
    // staggered samples.
    double power = 0.0;
    double const r_outer = m_maxwell.nr * m_maxwell.dr;
    for (int j = 0; j < m_maxwell.nz; ++j) {
        double const ez_total = 0.5 * (
            m_maxwell.Ez(m_maxwell.nr - 1, j)
            + m_maxwell_ez_ambient[static_cast<std::size_t>(m_maxwell.nr - 1)
                + static_cast<std::size_t>(m_maxwell.nr) * j]
            + m_maxwell.Ez(m_maxwell.nr - 1, j + 1)
            + m_maxwell_ez_ambient[static_cast<std::size_t>(m_maxwell.nr - 1)
                + static_cast<std::size_t>(m_maxwell.nr) * (j + 1)]);
        double const bt = 0.5 * (
            m_maxwell.Bt(m_maxwell.nr, j)
            + m_maxwell.Bt(m_maxwell.nr, j + 1));
        power += (-ez_total * bt / kMaxwellMu0)
            * (2.0 * pi * r_outer * m_maxwell.dz);
    }
    for (int i = 0; i < m_maxwell.nr; ++i) {
        double const r_lo = i * m_maxwell.dr;
        double const r_hi = (i + 1) * m_maxwell.dr;
        double const area = pi * (r_hi * r_hi - r_lo * r_lo);
        auto er_total = [this](int face_i, int j) {
            std::size_t const f = static_cast<std::size_t>(face_i)
                + static_cast<std::size_t>(m_maxwell.nr + 1) * j;
            return m_maxwell.Er(face_i, j) + m_maxwell_er_ambient[f];
        };
        double const er_top = 0.5 * (
            er_total(i, m_maxwell.nz - 1)
            + er_total(i + 1, m_maxwell.nz - 1));
        double const bt_top = 0.5 * (
            m_maxwell.Bt(i, m_maxwell.nz)
            + m_maxwell.Bt(i + 1, m_maxwell.nz));
        double const er_bottom = 0.5 * (er_total(i, 0) + er_total(i + 1, 0));
        double const bt_bottom = 0.5 * (
            m_maxwell.Bt(i, 0) + m_maxwell.Bt(i + 1, 0));
        power += (er_top * bt_top - er_bottom * bt_bottom)
            / kMaxwellMu0 * area;
    }
    return power;
}

double RreaAmrexAdvance::MaxwellJoulePowerAndJzMoment(
    std::vector<double> const& jr_total,
    std::vector<double> const& jz_total,
    bool accumulate_jz_moment)
{
    // Joule power Sum J . E_total dV over both face families (dual volumes;
    // the z-face endpoints carry half cells).  The Jz current-moment
    // diagnostic shares the same sweep.
    double joule_power = 0.0;
    for (int j = 0; j < m_maxwell.nz; ++j) {
        for (int i = 0; i <= m_maxwell.nr; ++i) {
            double const r_lo = std::max(0.0, (i - 0.5) * m_maxwell.dr);
            double const r_hi = std::min(
                m_maxwell.nr * m_maxwell.dr, (i + 0.5) * m_maxwell.dr);
            double const volume = pi * (r_hi * r_hi - r_lo * r_lo)
                * m_maxwell.dz;
            std::size_t const f = static_cast<std::size_t>(i)
                + static_cast<std::size_t>(m_maxwell.nr + 1) * j;
            joule_power += jr_total[f]
                * (m_maxwell.er[f] + m_maxwell_er_ambient[f]) * volume;
        }
    }
    for (int j = 0; j <= m_maxwell.nz; ++j) {
        double const dz_dual = m_maxwell.dz
            * ((j == 0 || j == m_maxwell.nz) ? 0.5 : 1.0);
        for (int i = 0; i < m_maxwell.nr; ++i) {
            double const r_lo = i * m_maxwell.dr;
            double const r_hi = (i + 1) * m_maxwell.dr;
            double const volume = pi * (r_hi * r_hi - r_lo * r_lo) * dz_dual;
            std::size_t const f = static_cast<std::size_t>(i)
                + static_cast<std::size_t>(m_maxwell.nr) * j;
            joule_power += jz_total[f]
                * (m_maxwell.ez[f] + m_maxwell_ez_ambient[f]) * volume;
            if (accumulate_jz_moment) {
                m_last_diagnostics.maxwell_jz_moment_a_m += jz_total[f] * volume;
            }
        }
    }
    return joule_power;
}

void RreaAmrexAdvance::RecordGaussMonitor()
{
    // eps0-Gauss MONITOR (never a gate): the fail-closed material-continuity
    // identity keeps the initial defect invariant.  The accepted
    // current-free seed injection remains in that baseline.  Normalization by
    // max |rho| is diagnostic, not a direct bound on longitudinal E error.
    // m_rho_total already holds rho^{n+1} from the continuity gate.
    double residual_max = 0.0;
    double scale_max = 0.0;
    auto const& rho = *m_rho_total[0];
    for (amrex::MFIter mfi(rho); mfi.isValid(); ++mfi) {
        auto const box = mfi.validbox();
        auto const rho_arr = rho.const_array(mfi);
        amrex::LoopOnCpu(box, [&](int i, int j, int k) {
            double const r_lo_face = i * m_maxwell.dr;
            double const r_hi_face = (i + 1) * m_maxwell.dr;
            double const r_c = (i + 0.5) * m_maxwell.dr;
            double const er_lo = m_maxwell.er[
                static_cast<std::size_t>(i)
                + static_cast<std::size_t>(m_maxwell.nr + 1) * j];
            double const er_hi = m_maxwell.er[
                static_cast<std::size_t>(i + 1)
                + static_cast<std::size_t>(m_maxwell.nr + 1) * j];
            double const ez_lo = m_maxwell.ez[
                static_cast<std::size_t>(i)
                + static_cast<std::size_t>(m_maxwell.nr) * j];
            double const ez_hi = m_maxwell.ez[
                static_cast<std::size_t>(i)
                + static_cast<std::size_t>(m_maxwell.nr) * (j + 1)];
            // Scattered Gauss law: E_s starts at zero and evolves by
            // exactly -div(J)/eps0, so eps0 div(E_s) tracks the FREE
            // charge (the ambient never enters the scattered divergence).
            // All material channels are fail-closed by the continuity gate,
            // so the residual retains only injected seed charge (teleported
            // in with no current -- inherited modeling choice) plus
            // round-off drift.
            double const div_s =
                (r_hi_face * er_hi - r_lo_face * er_lo)
                    / (r_c * m_maxwell.dr)
                + (ez_hi - ez_lo) / m_maxwell.dz;
            double const rho_value =
                static_cast<double>(rho_arr(i, j, k));
            residual_max = std::max(
                residual_max, std::abs(eps0 * div_s - rho_value));
            scale_max = std::max(scale_max, std::abs(rho_value));
        });
    }
    amrex::ParallelDescriptor::ReduceRealMax(residual_max);
    amrex::ParallelDescriptor::ReduceRealMax(scale_max);
    m_last_diagnostics.maxwell_gauss_residual_normalized =
        scale_max > 0.0 ? residual_max / scale_max : 0.0;
}

// EM near-to-far Huygens record: per call, one binary frame of the SCATTERED
// fields on a closed surface (the static ambient does not radiate).
//
// The surface sits kRreaEmSurfaceMarginCells INSIDE the open boundaries, not
// on them.  On the boundary itself Silver-Mueller ALGEBRAICALLY slaves Btheta
// to the tangential E (Bt = -+E/c), so a record taken there carries no
// independent magnetic information and inherits the absorber residual, which
// the near-cancellation between the charge and current terms then
// amplifies.  One cell inward the fields are ordinary solver output, and every
// tangential E is obtained by INTERPOLATION between two Yee samples that
// bracket the surface rather than extrapolation off the end of the mesh.
//
// E is at the integer frame time; Btheta is the leapfrog half-step value at
// frame_time - dt/2 (the analysis carries a separate B time axis).
//
// Frame layout (all doubles, rank 0 only), with (ns_r, ns_z) the SURFACE
// dimensions and indices local to the surface box:
//   time_s,
//   top    z_top: Er_surface(i) i=0..ns_r | Ez(i) i=0..ns_r-1 | Bt(i) i=0..ns_r
//   bottom z_bot: same three, on the lower face
//   side   r_side: Er(j) j=0..ns_z-1 | Ez_surface(j) j=0..ns_z | Bt(j) j=0..ns_z
// Header: 4 int64 (magic 0x52454D42, version, ns_r, ns_z) + 3 doubles
// (dr, dz, z of the surface's lower face).  The analysis therefore needs no
// knowledge of the margin: the header already describes the surface itself.
// Restart appends require an identical header.
void RreaAmrexAdvance::AppendMaxwellBoundaryRecord(double time_s) const
{
    if (m_maxwell_boundary_dir.empty() || !m_maxwell_initialized
        || !amrex::ParallelDescriptor::IOProcessor()) {
        return;
    }
    // Surface indices: radial face i_side, axial faces j_bot/j_top.
    int const margin = std::min(
        kRreaEmSurfaceMarginCells,
        std::min(m_maxwell.nr / 4, m_maxwell.nz / 4));
    int const i_side = m_maxwell.nr - margin;
    int const j_bot = margin;
    int const j_top = m_maxwell.nz - margin;
    int const ns_r = i_side;
    int const ns_z = j_top - j_bot;
    if (ns_r < 2 || ns_z < 2) {
        throw std::runtime_error(
            "EM Huygens surface does not fit inside this mesh");
    }

    std::string const path =
        m_maxwell_boundary_dir + "/rrea_em_boundary.bin";
    bool const fresh = !std::ifstream(path).good();
    std::int64_t constexpr record_version = 3;
    if (!fresh) {
        std::ifstream existing(path, std::ios::binary);
        std::int64_t existing_header[4] = {0, 0, 0, 0};
        existing.read(
            reinterpret_cast<char*>(existing_header), sizeof(existing_header));
        if (!existing || existing_header[0] != 0x52454D42
            || existing_header[1] != record_version
            || existing_header[2] != ns_r
            || existing_header[3] != ns_z) {
            throw std::runtime_error(
                "existing EM boundary record is incompatible with this run: "
                + path);
        }
    }
    std::ofstream out(path, std::ios::binary | std::ios::app);
    if (!out) {
        throw std::runtime_error("cannot append EM boundary record " + path);
    }
    if (fresh) {
        std::int64_t const header[4] = {
            0x52454D42, record_version, ns_r, ns_z};
        double const mesh[3] = {
            m_maxwell.dr, m_maxwell.dz,
            m_maxwell.z_lo + j_bot * m_maxwell.dz};
        out.write(reinterpret_cast<char const*>(header), sizeof(header));
        out.write(reinterpret_cast<char const*>(mesh), sizeof(mesh));
    }

    // Tangential E straddles the surface: Er samples sit at z=(j+1/2)dz, so
    // the z faces average rows j-1 and j; Ez samples sit at r=(i+1/2)dr, so
    // the side face averages columns i-1 and i.  Normal E and Btheta already
    // lie exactly on the surface.
    auto er_on_z_face = [this](int i, int j_face) {
        return 0.5 * (m_maxwell.Er(i, j_face - 1) + m_maxwell.Er(i, j_face));
    };
    auto ez_on_r_face = [this](int i_face, int j) {
        return 0.5 * (m_maxwell.Ez(i_face - 1, j) + m_maxwell.Ez(i_face, j));
    };

    std::vector<double> frame;
    frame.reserve(1 + 4 * (ns_r + 1) + 2 * ns_r + ns_z + 2 * (ns_z + 1));
    frame.push_back(time_s);
    for (int i = 0; i <= ns_r; ++i) { frame.push_back(er_on_z_face(i, j_top)); }
    for (int i = 0; i < ns_r; ++i) { frame.push_back(m_maxwell.Ez(i, j_top)); }
    for (int i = 0; i <= ns_r; ++i) { frame.push_back(m_maxwell.Bt(i, j_top)); }
    for (int i = 0; i <= ns_r; ++i) { frame.push_back(er_on_z_face(i, j_bot)); }
    for (int i = 0; i < ns_r; ++i) { frame.push_back(m_maxwell.Ez(i, j_bot)); }
    for (int i = 0; i <= ns_r; ++i) { frame.push_back(m_maxwell.Bt(i, j_bot)); }
    for (int j = j_bot; j < j_top; ++j) {
        frame.push_back(m_maxwell.Er(i_side, j));
    }
    for (int j = j_bot; j <= j_top; ++j) {
        frame.push_back(ez_on_r_face(i_side, j));
    }
    for (int j = j_bot; j <= j_top; ++j) {
        frame.push_back(m_maxwell.Bt(i_side, j));
    }
    out.write(reinterpret_cast<char const*>(frame.data()),
              static_cast<std::streamsize>(frame.size() * sizeof(double)));
}

void RreaAmrexAdvance::WriteMaxwellState(
    std::string const& checkpoint_dir) const
{
    if (!amrex::ParallelDescriptor::IOProcessor()) {
        return;
    }
    if (!m_maxwell_initialized) {
        // A checkpoint taken before the first Maxwell step: the scattered
        // field is identically zero, so write that rather than nothing --
        // the restart path requires the file to exist.
        MaxwellTMRZ empty;
        auto const& geom = m_levels[0].geom;
        empty.nr = geom.Domain().length(0);
        empty.nz = geom.Domain().length(1);
        empty.resize();
        std::ofstream zero(
            checkpoint_dir + "/maxwell_tm_state.bin", std::ios::binary);
        std::int64_t const header[2] = {empty.nr, empty.nz};
        zero.write(reinterpret_cast<char const*>(header), sizeof(header));
        auto write_zero = [&zero](std::vector<double> const& values) {
            zero.write(reinterpret_cast<char const*>(values.data()),
                       static_cast<std::streamsize>(
                           values.size() * sizeof(double)));
        };
        write_zero(empty.er);
        write_zero(empty.ez);
        write_zero(empty.btheta);
        return;
    }
    std::ofstream out(
        checkpoint_dir + "/maxwell_tm_state.bin", std::ios::binary);
    if (!out) {
        throw std::runtime_error(
            "cannot write Maxwell TM state to " + checkpoint_dir);
    }
    std::int64_t const header[2] = {m_maxwell.nr, m_maxwell.nz};
    out.write(reinterpret_cast<char const*>(header), sizeof(header));
    auto write_vector = [&out](std::vector<double> const& values) {
        out.write(reinterpret_cast<char const*>(values.data()),
                  static_cast<std::streamsize>(
                      values.size() * sizeof(double)));
    };
    write_vector(m_maxwell.er);
    write_vector(m_maxwell.ez);
    write_vector(m_maxwell.btheta);
}

void RreaAmrexAdvance::ReadMaxwellState(std::string const& checkpoint_dir)
{
    InitializeMaxwellState();
    std::ifstream in(
        checkpoint_dir + "/maxwell_tm_state.bin", std::ios::binary);
    if (!in) {
        throw std::runtime_error(
            "Maxwell TM state is missing from checkpoint " + checkpoint_dir);
    }
    std::int64_t header[2] = {0, 0};
    in.read(reinterpret_cast<char*>(header), sizeof(header));
    if (header[0] != m_maxwell.nr || header[1] != m_maxwell.nz) {
        throw std::runtime_error(
            "Maxwell TM state mesh does not match this run's domain");
    }
    auto read_vector = [&in](std::vector<double>& values) {
        in.read(reinterpret_cast<char*>(values.data()),
                static_cast<std::streamsize>(values.size() * sizeof(double)));
    };
    read_vector(m_maxwell.er);
    read_vector(m_maxwell.ez);
    read_vector(m_maxwell.btheta);
    if (!in) {
        throw std::runtime_error(
            "Maxwell TM state in " + checkpoint_dir + " is truncated");
    }
}

void RreaAmrexAdvance::ValidateEvolutionConfig(
    RreaAmrexAdvanceConfig const& config) const
{
    if (!m_background_field_initialized) {
        throw std::runtime_error(
            "RreaAmrexAdvance background state is not initialized; call InitializeBackgroundState explicitly");
    }
    if (!std::isfinite(config.minimum_represented_charge_e)
        || !(config.minimum_represented_charge_e > 0.0)) {
        throw std::runtime_error(
            "RreaAmrexAdvance requires a positive finite minimum represented charge");
    }
    double const controls[] = {
        config.material_conduction_target,
        config.material_conduction_guard,
        config.material_diffusion_target,
        config.material_diffusion_guard,
        config.material_reaction_target,
        config.material_reaction_guard};
    for (double const value : controls) {
        if (!std::isfinite(value) || !(value > 0.0)) {
            throw std::runtime_error(
                "material substep targets and guards must be positive and finite");
        }
    }
    if (config.material_conduction_target > config.material_conduction_guard
        || config.material_diffusion_target > config.material_diffusion_guard
        || config.material_reaction_target > config.material_reaction_guard
        || config.material_conduction_guard > 1.0
        || config.material_diffusion_guard > 1.0
        || config.material_reaction_guard > 1.0
        || config.material_min_substeps < 1
        || config.material_max_substeps < config.material_min_substeps) {
        throw std::runtime_error(
            "material targets must not exceed guards, guards must be <= 1, "
            "and substep bounds must satisfy 1 <= min <= max");
    }
}

void RreaAmrexAdvance::AssembleTotalCharge(bool)
{
    for (int lev = 0; lev < static_cast<int>(m_levels.size()); ++lev) {
        auto const& level = m_levels[lev];
        auto const& fluid_rho = m_fluids[lev]->FluidChargeDensity();
        amrex::MultiFab::Copy(
            *m_rho_total[lev], *level.rho_c_per_m3, 0, 0, 1, 0);
        amrex::MultiFab::Add(
            *m_rho_total[lev], fluid_rho, 0, 0, 1, 0);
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
