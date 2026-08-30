// Checkpoint, rank-state and restart I/O of RreaWarpXCoupling. The checkpoint
// reader owns format, dimensions and state consistency.

#include "RreaWarpXCoupling.H"

#include "RreaCheckpointJson.H"
#include "RreaCheckpointRankState.H"

#include "rrea/RreaDebugOptions.H"

#include "Fields.H"
#include "EmbeddedBoundary/Enabled.H"
#include "Particles/MultiParticleContainer.H"
#include "Fluids/MultiFluidContainer.H"
#include "Particles/WarpXParticleContainer.H"
#include "Utils/WarpXConst.H"
#include "WarpX.H"

#include <ablastr/fields/MultiFabRegister.H>

#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>
#include <AMReX_Utility.H>
#include <AMReX_VisMF.H>

#include <algorithm>
#include <array>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <thread>
#include <utility>
#include <vector>

#include "RreaCouplingDetail.H"

namespace rrea::warpx {

using detail::checkpoint_complete_marker;
using detail::checkpoint_reduced_diagnostic_schema_version;
using detail::collective_create_dir_all;
using detail::dynamic_regrid_requested;
using detail::join_path;
using detail::lower_copy;
using detail::read_binary_file;
using detail::validate_rrea_external_field_contract;

namespace {

std::uint32_t constexpr checkpoint_rank_state_binary_version = 6U;

int constexpr checkpoint_state_version = 3;

int constexpr checkpoint_em_pic_integrator_version = 3;

int constexpr checkpoint_rank_state_version = 8;

char constexpr checkpoint_field_handoff_version[] =
    "synchronized_order1_event_deposition_v2";

template <typename T>
T json_number_value(std::string const& text, std::string const& key, T fallback)
{
    std::string const quoted_key = "\"" + key + "\"";
    std::size_t pos = text.find(quoted_key);
    if (pos == std::string::npos) {
        return fallback;
    }
    pos = text.find(':', pos + quoted_key.size());
    if (pos == std::string::npos) {
        return fallback;
    }
    ++pos;
    while (pos < text.size() && std::isspace(static_cast<unsigned char>(text[pos])) != 0) {
        ++pos;
    }
    std::size_t end = pos;
    while (end < text.size()
           && text[end] != ','
           && text[end] != '}'
           && text[end] != '\n') {
        ++end;
    }
    std::istringstream stream(text.substr(pos, end - pos));
    T value = fallback;
    stream >> value;
    return stream ? value : fallback;
}

void write_binary_file(std::string const& path, std::string const& contents)
{
    std::ofstream output(path, std::ios::binary | std::ios::trunc);
    if (!output) {
        amrex::FileOpenFailed(path);
    }
    output.write(contents.data(), static_cast<std::streamsize>(contents.size()));
    output.flush();
    if (!output) {
        amrex::Abort("RREA checkpoint failed writing required file: " + path);
    }
}

bool is_checkpoint_level_name(std::string const& name)
{
    if (name.size() <= 6U || name.compare(0U, 6U, "Level_") != 0) {
        return false;
    }
    return std::all_of(
        name.begin() + 6, name.end(),
        [](unsigned char c) { return std::isdigit(c) != 0; });
}

std::vector<std::string> checkpoint_mesh_files(std::string const& root)
{
    namespace fs = std::filesystem;
    fs::path const root_path(root);
    if (!fs::is_directory(root_path)) {
        amrex::Abort("RREA checkpoint mesh root is not a directory: " + root);
    }
    auto const enumerate_once = [&root_path]() {
        std::vector<std::string> files;
        for (auto const& level_entry : fs::directory_iterator(root_path)) {
            if (level_entry.is_symlink()) {
                amrex::Abort(
                    "RREA checkpoint mesh state may not contain symbolic links: "
                    + level_entry.path().string());
            }
            if (!level_entry.is_directory()
                || !is_checkpoint_level_name(level_entry.path().filename().string())) {
                continue;
            }
            for (auto const& entry : fs::recursive_directory_iterator(level_entry.path())) {
                if (entry.is_symlink()) {
                    amrex::Abort(
                        "RREA checkpoint mesh state may not contain symbolic links: "
                        + entry.path().string());
                }
                if (entry.is_regular_file()) {
                    files.push_back(
                        fs::relative(entry.path(), root_path).generic_string());
                }
            }
        }
        std::sort(files.begin(), files.end());
        return files;
    };
    // A single read-only walk can observe duplicate
    // directory entries while the kernel's directory cache absorbs a peer
    // rank's just-closed writes (seen on WSL 9p mounts at 2 ranks even though
    // every VisMF::Write completed before the walk).  Accept only a nonempty,
    // duplicate-free enumeration confirmed stable by an immediately
    // repeated walk; an enumeration that stays duplicated, empty, or unstable
    // remains a hard failure.
    std::vector<std::string> files = enumerate_once();
    for (int attempt = 0; attempt < 6; ++attempt) {
        bool const clean = !files.empty()
            && std::adjacent_find(files.begin(), files.end()) == files.end();
        std::vector<std::string> confirm = enumerate_once();
        if (clean && confirm == files) {
            return files;
        }
        files = std::move(confirm);
        std::this_thread::sleep_for(std::chrono::milliseconds(100));
    }
    if (files.empty()) {
        amrex::Abort("RREA checkpoint contains no Level_* mesh-state files");
    }
    amrex::Abort(
        "RREA checkpoint mesh-state file enumeration is not unique or not "
        "stable: " + root);
    return files;
}

}  // namespace

// Each registry visitor is the single definition of
// both the capture order and the fold class of every field, so the two can
// never drift apart.  Classification rule: anything produced by (or after) an
// MPI collective is Replicated -- summing it across a rank-count fold would
// double-count a global; rank-local partial tallies are Sum; rank-local
// running watermarks are Max. WriteRankState verifies that Replicated rows are
// exactly equal across ranks.
template <typename Visit>
void RreaWarpXCoupling::VisitRankIntegerState(Visit&& visit) const
{
    using Fold = RreaRankStateFoldClass;
    // Schedule cursor and seed accounting advance identically on every rank
    // (the seed loop is collective; the particle count is a global reduction).
    visit(static_cast<std::uint64_t>(m_next_seed_event), Fold::Replicated);
    visit(m_injected_macro_count, Fold::Replicated);
    visit(m_native_seed_particle_count, Fold::Replicated);
    visit(m_kinetic_secondary_electron_count, Fold::Sum);
    visit(m_photon_created_count, Fold::Sum);
    visit(m_ledger.photon_interaction_count, Fold::Sum);
    visit(m_ledger.electron_brems_photon_count, Fold::Sum);
    visit(m_ledger.total_brems_photon_count, Fold::Sum);
    visit(m_positron_created_count, Fold::Sum);
    visit(m_ledger.compton_interaction_count, Fold::Sum);
    visit(m_ledger.photoelectric_interaction_count, Fold::Sum);
    visit(m_ledger.pair_production_count, Fold::Sum);
    visit(m_ledger.pair_nuclear_count, Fold::Sum);
    visit(m_ledger.pair_triplet_count, Fold::Sum);
    visit(m_ledger.positron_thermalized_count, Fold::Sum);
    visit(m_ledger.positron_bhabha_event_count, Fold::Sum);
    visit(m_ledger.positron_brems_event_count, Fold::Sum);
    visit(m_positron_annihilation_count, Fold::Sum);
    visit(m_positron_annihilation_at_rest_count, Fold::Sum);
    visit(m_positron_annihilation_in_flight_count, Fold::Sum);
    visit(m_ledger.hard_moller_event_count, Fold::Sum);
    visit(m_ledger.max_transport_subcycles, Fold::Max);
    visit(m_ledger.transport_optical_depth_violation_count, Fold::Sum);
    visit(m_events ? m_events->OffrankGhostDepositCount() : 0, Fold::Sum);
    visit(m_events ? m_events->OffrankClampCount() : 0, Fold::Sum);
    // Hook/output counters bump in collective paths, in lockstep everywhere.
    visit(m_injection_hook_count, Fold::Replicated);
    visit(m_before_field_solve_count, Fold::Replicated);
    visit(m_field_advance_count, Fold::Replicated);
    visit(m_diagnostics_write_count, Fold::Replicated);
    visit(m_video_frame_write_count, Fold::Replicated);
    visit(m_checkpoint_write_count, Fold::Replicated);
    visit(m_checkpoint_read_count, Fold::Replicated);
    visit(static_cast<std::uint64_t>(m_next_video_frame), Fold::Replicated);
    visit(AllRhoPicOldInitialized() ? 1U : 0U, Fold::Replicated);
    // adaptive_resample_v1: appended in order; restarts
    // must continue these cumulative tallies.  Thin rounds loop on a global
    // count, so that one is Replicated.
    visit(m_resample_killed_count, Fold::Sum);
    visit(m_resample_split_count, Fold::Sum);
    visit(m_resample_thin_rounds, Fold::Replicated);
    if (m_advance) {
        for (int lev = 0; lev <= m_advance->FinestLevel(); ++lev) {
            auto const diagnostics = m_advance->Fluid(lev).SnapshotHistoricalState();
            visit(diagnostics.positive_ion_initial_center_set ? 1U : 0U,
                Fold::Replicated);
            visit(static_cast<std::uint64_t>(
                      std::max(diagnostics.last_carrier_drift.substeps, 0)),
                Fold::Replicated);
        }
    }
    if (m_cd_plane_flux.Enabled()) {
        visit(m_cd_plane_flux.WriteCount(), Fold::Replicated);
        int const last_write_step = m_cd_plane_flux.LastWriteStep();
        visit(last_write_step < 0
                ? 0U
                : static_cast<std::uint64_t>(last_write_step) + 1U,
            Fold::Replicated);
    }
    for (auto const value : m_resample_exact_capacity) {
        visit(static_cast<std::uint64_t>(value), Fold::Replicated);
    }
    for (auto const value : m_resample_geometric_floor) {
        visit(static_cast<std::uint64_t>(value), Fold::Replicated);
    }
}

std::vector<std::uint64_t> RreaWarpXCoupling::CaptureRankIntegerState() const
{
    std::vector<std::uint64_t> values;
    VisitRankIntegerState(
        [&values](std::uint64_t value, RreaRankStateFoldClass) {
            values.push_back(value);
        });
    return values;
}

std::vector<RreaRankStateFoldClass>
RreaWarpXCoupling::RankIntegerFoldRules() const
{
    std::vector<RreaRankStateFoldClass> rules;
    VisitRankIntegerState(
        [&rules](std::uint64_t, RreaRankStateFoldClass fold) {
            rules.push_back(fold);
        });
    return rules;
}

template <typename Visit>
void RreaWarpXCoupling::VisitRankRealState(Visit&& visit) const
{
    using Fold = RreaRankStateFoldClass;
    // Accumulated from the global seed schedule on every rank.
    visit(m_injected_physical_weight, Fold::Replicated);
    visit(m_kinetic_secondary_weight, Fold::Sum);
    visit(m_photon_created_weight, Fold::Sum);
    visit(m_ledger.photon_interaction_weight, Fold::Sum);
    visit(m_ledger.electron_brems_photon_weight, Fold::Sum);
    visit(m_ledger.electron_brems_photon_energy_eV, Fold::Sum);
    visit(m_ledger.total_brems_photon_weight, Fold::Sum);
    visit(m_ledger.total_brems_photon_energy_eV, Fold::Sum);
    visit(m_ledger.photon_continuous_soft_brems_energy_eV, Fold::Sum);
    visit(m_positron_created_weight, Fold::Sum);
    visit(m_ledger.compton_interaction_weight, Fold::Sum);
    visit(m_ledger.photoelectric_interaction_weight, Fold::Sum);
    visit(m_ledger.pair_production_weight, Fold::Sum);
    visit(m_ledger.pair_nuclear_weight, Fold::Sum);
    visit(m_ledger.pair_triplet_weight, Fold::Sum);
    visit(m_ledger.pair_recoil_electron_energy_eV, Fold::Sum);
    visit(m_ledger.pair_local_deposit_energy_eV, Fold::Sum);
    visit(m_ledger.photon_seeded_electron_weight, Fold::Sum);
    visit(m_ledger.photon_seeded_positron_weight, Fold::Sum);
    visit(m_ledger.photon_seeded_kinetic_electron_weight, Fold::Sum);
    visit(m_ledger.photon_seeded_low_electron_weight, Fold::Sum);
    visit(m_ledger.photon_seeded_kinetic_positron_weight, Fold::Sum);
    visit(m_ledger.photon_seeded_below_cutoff_positron_weight, Fold::Sum);
    visit(m_ledger.compton_kinetic_electron_weight, Fold::Sum);
    visit(m_ledger.compton_low_electron_weight, Fold::Sum);
    visit(m_ledger.photoelectric_kinetic_electron_weight, Fold::Sum);
    visit(m_ledger.photoelectric_low_electron_weight, Fold::Sum);
    visit(m_ledger.pair_kinetic_electron_weight, Fold::Sum);
    visit(m_ledger.pair_low_electron_weight, Fold::Sum);
    visit(m_ledger.pair_kinetic_positron_weight, Fold::Sum);
    visit(m_ledger.pair_below_cutoff_positron_weight, Fold::Sum);
    visit(m_ledger.pair_triplet_recoil_kinetic_electron_weight, Fold::Sum);
    visit(m_ledger.pair_triplet_recoil_low_electron_weight, Fold::Sum);
    visit(m_ledger.photon_absorbed_energy_eV, Fold::Sum);
    // ReduceRealSum product, identical everywhere; it enters the photon-ledger
    // closure gate raw, so a Sum fold here would silently corrupt the ledger.
    visit(m_initial_photon_alive_energy_eV, Fold::Replicated);
    visit(m_ledger.photon_escaped_energy_eV, Fold::Sum);
    visit(m_ledger.photon_to_charged_energy_eV, Fold::Sum);
    visit(m_ledger.photon_local_deposit_energy_eV, Fold::Sum);
    visit(m_ledger.positron_transport_energy_loss_eV, Fold::Sum);
    visit(m_ledger.positron_bhabha_event_weight, Fold::Sum);
    visit(m_ledger.positron_bhabha_secondary_energy_eV, Fold::Sum);
    visit(m_ledger.positron_bhabha_kinetic_secondary_weight, Fold::Sum);
    visit(m_ledger.positron_brems_event_weight, Fold::Sum);
    visit(m_ledger.positron_brems_photon_energy_eV, Fold::Sum);
    visit(m_positron_annihilation_weight, Fold::Sum);
    visit(m_positron_annihilation_photon_energy_eV, Fold::Sum);
    visit(m_positron_annihilation_local_deposit_eV, Fold::Sum);
    visit(m_ledger.transport_ionization_weight, Fold::Sum);
    visit(m_ion_pair_source_weight, Fold::Sum);
    visit(m_ion_pair_source_z_weighted_m, Fold::Sum);
    visit(m_ledger.transport_low_secondary_weight, Fold::Sum);
    visit(m_ledger.transport_kinetic_secondary_weight, Fold::Sum);
    visit(m_ledger.transport_energy_loss_eV, Fold::Sum);
    visit(m_ledger.hard_moller_event_weight, Fold::Sum);
    visit(m_ledger.direct_hard_moller_electron_weight, Fold::Sum);
    visit(m_ledger.hard_moller_expected_event_weight, Fold::Sum);
    visit(m_ledger.hard_moller_secondary_energy_weighted_sum_eV, Fold::Sum);
    visit(m_ledger.hard_moller_secondary_energy_weight_sum, Fold::Sum);
    visit(m_ledger.hard_moller_secondary_energy_max_eV, Fold::Max);
    visit(m_ledger.parent_drag_loss_eV, Fold::Sum);
    visit(m_ledger.ion_pair_source_loss_eV, Fold::Sum);
    visit(m_ledger.restricted_collision_loss_eV, Fold::Sum);
    visit(m_ledger.explicit_hard_moller_energy_loss_eV, Fold::Sum);
    visit(m_ledger.max_transport_hard_moller_tau, Fold::Max);
    visit(m_ledger.max_transport_brems_tau, Fold::Max);
    visit(m_ledger.max_transport_electron_total_competing_tau, Fold::Max);
    visit(m_ledger.max_transport_photon_tau, Fold::Max);
    visit(m_ledger.max_transport_positron_tau, Fold::Max);
    visit(m_ledger.max_transport_electron_energy_eV, Fold::Max);
    visit(m_ledger.max_transport_photon_energy_seen_eV, Fold::Max);
    visit(m_ledger.max_transport_positron_energy_eV, Fold::Max);
    visit(m_ledger.max_transport_table_energy_guard_fraction, Fold::Max);
    // Set from the collective dt each step; feeds the div-J fallback.
    visit(m_last_dt_s, Fold::Replicated);
    // adaptive_resample_v1 cumulative state, kept in registry order.
    visit(m_resample_killed_weight, Fold::Sum);
    visit(m_resample_boost_weight, Fold::Sum);
    visit(m_resample_orphan_weight, Fold::Sum);
    visit(m_resample_split_weight, Fold::Sum);
    visit(m_resample_killed_energy_eV, Fold::Sum);
    visit(m_resample_boost_energy_eV, Fold::Sum);
    if (m_advance) {
        for (int lev = 0; lev <= m_advance->FinestLevel(); ++lev) {
            auto const diagnostics = m_advance->Fluid(lev).SnapshotHistoricalState();
            auto const& drift = diagnostics.last_carrier_drift;
            visit(static_cast<amrex::Real>(drift.max_drift_speed_m_per_s),
                Fold::Replicated);
            visit(static_cast<amrex::Real>(drift.cfl_dt_s), Fold::Replicated);
            visit(static_cast<amrex::Real>(drift.positive_ion_center_r_m),
                Fold::Replicated);
            visit(static_cast<amrex::Real>(drift.positive_ion_center_z_m),
                Fold::Replicated);
            visit(static_cast<amrex::Real>(drift.positive_ion_initial_center_z_m),
                Fold::Replicated);
            visit(static_cast<amrex::Real>(drift.positive_ion_drift_z_m),
                Fold::Replicated);
            visit(static_cast<amrex::Real>(drift.negative_ion_center_r_m),
                Fold::Replicated);
            visit(static_cast<amrex::Real>(drift.negative_ion_center_z_m),
                Fold::Replicated);
            visit(static_cast<amrex::Real>(
                      drift.density_ratio_at_positive_ion_center),
                Fold::Replicated);
            visit(static_cast<amrex::Real>(
                      drift.mu_pos_at_positive_ion_center_m2_per_vs),
                Fold::Replicated);
            visit(static_cast<amrex::Real>(
                      history.positive_ion_initial_center_z_m),
                Fold::Replicated);
        }
    }
    if (m_cd_plane_flux.Enabled()) {
        visit(m_cd_plane_flux.NextOutputTimeS(), Fold::Replicated);
        visit(m_cd_plane_flux.LastWriteStep() >= 0
                ? m_cd_plane_flux.LastWriteTimeS()
                : amrex::Real(0.0),
            Fold::Replicated);
        // Per-rank partial sums, ReduceRealSum-ed only at CSV-write time.
        for (auto const value : m_cd_plane_flux.Accumulator().Flatten()) {
            visit(value, Fold::Sum);
        }
    }
}

std::vector<amrex::Real> RreaWarpXCoupling::CaptureRankRealState() const
{
    std::vector<amrex::Real> values;
    VisitRankRealState(
        [&values](amrex::Real value, RreaRankStateFoldClass) {
            values.push_back(value);
        });
    return values;
}

std::vector<RreaRankStateFoldClass>
RreaWarpXCoupling::RankRealFoldRules() const
{
    std::vector<RreaRankStateFoldClass> rules;
    VisitRankRealState(
        [&rules](amrex::Real, RreaRankStateFoldClass fold) {
            rules.push_back(fold);
        });
    return rules;
}

void RreaWarpXCoupling::ToleratedRestartEpochDeviationOrAbort(
    std::string const& description) const
{
    if (!m_allow_restart_epoch_change) {
        amrex::Abort(
            description
            + "; an intentional engine, MPI-layout or physics epoch break must "
              "set rrea.allow_restart_epoch_change=1 "
              "with rrea.restart_epoch_change_reason");
    }
    m_restart_epoch_deviations.push_back(description);
    amrex::Print() << "RREA RESTART EPOCH: tolerated deviation -- "
                   << description
                   << " (reason: " << m_restart_epoch_change_reason << ")\n";
}

void RreaWarpXCoupling::RestoreRankState(
    std::vector<std::uint64_t> const& integers,
    std::vector<amrex::Real> const& reals)
{
    std::size_t i = 0;
    auto next_i = [&]() -> std::uint64_t {
        if (i >= integers.size()) {
            amrex::Abort("RREA checkpoint integer registry is truncated");
        }
        return integers[i++];
    };
    m_next_seed_event = static_cast<std::size_t>(next_i());
    m_injected_macro_count = next_i();
    m_native_seed_particle_count = next_i();
    m_kinetic_secondary_electron_count = next_i();
    m_photon_created_count = next_i();
    m_ledger.photon_interaction_count = next_i();
    m_ledger.electron_brems_photon_count = next_i();
    m_ledger.total_brems_photon_count = next_i();
    m_positron_created_count = next_i();
    m_ledger.compton_interaction_count = next_i();
    m_ledger.photoelectric_interaction_count = next_i();
    m_ledger.pair_production_count = next_i();
    m_ledger.pair_nuclear_count = next_i();
    m_ledger.pair_triplet_count = next_i();
    m_ledger.positron_thermalized_count = next_i();
    m_ledger.positron_bhabha_event_count = next_i();
    m_ledger.positron_brems_event_count = next_i();
    m_positron_annihilation_count = next_i();
    m_positron_annihilation_at_rest_count = next_i();
    m_positron_annihilation_in_flight_count = next_i();
    m_ledger.hard_moller_event_count = next_i();
    m_ledger.max_transport_subcycles = next_i();
    m_ledger.transport_optical_depth_violation_count = next_i();
    std::uint64_t const offrank_ghost = next_i();
    std::uint64_t const offrank_clamp = next_i();
    m_injection_hook_count = next_i();
    m_before_field_solve_count = next_i();
    m_field_advance_count = next_i();
    m_diagnostics_write_count = next_i();
    m_video_frame_write_count = next_i();
    m_checkpoint_write_count = next_i();
    m_checkpoint_read_count = next_i();
    m_next_video_frame = static_cast<std::size_t>(next_i());
    bool const rho_initialized = next_i() != 0;
    m_resample_killed_count = next_i();
    m_resample_split_count = next_i();
    m_resample_thin_rounds = next_i();
    std::vector<LowEnergyFluidHistoricalState> fluid_diagnostics;
    if (m_advance) {
        fluid_diagnostics.resize(static_cast<std::size_t>(m_advance->FinestLevel() + 1));
        for (auto& diagnostics : fluid_diagnostics) {
            diagnostics.positive_ion_initial_center_set = next_i() != 0;
            std::uint64_t const substeps = next_i();
            if (substeps > static_cast<std::uint64_t>(std::numeric_limits<int>::max())) {
                amrex::Abort("RREA checkpoint carrier-drift substep count overflows int");
            }
            diagnostics.last_carrier_drift.substeps = static_cast<int>(substeps);
        }
    }
    std::uint64_t cd_plane_write_count = 0;
    int cd_plane_last_write_step = -1;
    if (m_cd_plane_flux.Enabled()) {
        cd_plane_write_count = next_i();
        std::uint64_t const encoded_step = next_i();
        if (encoded_step > 0U
            && encoded_step - 1U
                > static_cast<std::uint64_t>(std::numeric_limits<int>::max())) {
            amrex::Abort("RREA checkpoint C&D plane write step overflows int");
        }
        cd_plane_last_write_step = encoded_step == 0U
            ? -1
            : static_cast<int>(encoded_step - 1U);
    }
    if (integers.size() - i == 4U) {
        for (auto& value : m_resample_exact_capacity) {
            std::uint64_t const saved = next_i();
            if (saved > static_cast<std::uint64_t>(
                    std::numeric_limits<amrex::Long>::max())) {
                amrex::Abort("RREA checkpoint CIC capacity overflows Long");
            }
            value = static_cast<amrex::Long>(saved);
        }
        for (auto& value : m_resample_geometric_floor) {
            std::uint64_t const saved = next_i();
            if (saved > static_cast<std::uint64_t>(
                    std::numeric_limits<amrex::Long>::max())) {
                amrex::Abort("RREA checkpoint CIC geometric floor overflows Long");
            }
            value = static_cast<amrex::Long>(saved);
        }
    } else if (integers.size() != i) {
        amrex::Abort("RREA checkpoint integer registry size mismatch");
    }
    if (i != integers.size()) {
        amrex::Abort("RREA checkpoint integer registry size mismatch");
    }
    if (m_events) {
        m_events->RestoreOffrankDepositCounts(offrank_ghost, offrank_clamp);
    }
    for (auto& value : m_rho_pic_old_initialized) {
        value = rho_initialized ? 1 : 0;
    }

    std::size_t r = 0;
    auto next_r = [&]() -> amrex::Real {
        if (r >= reals.size()) {
            amrex::Abort("RREA checkpoint real registry is truncated");
        }
        return reals[r++];
    };
    m_injected_physical_weight = next_r();
    m_kinetic_secondary_weight = next_r();
    m_photon_created_weight = next_r();
    m_ledger.photon_interaction_weight = next_r();
    m_ledger.electron_brems_photon_weight = next_r();
    m_ledger.electron_brems_photon_energy_eV = next_r();
    m_ledger.total_brems_photon_weight = next_r();
    m_ledger.total_brems_photon_energy_eV = next_r();
    m_ledger.photon_continuous_soft_brems_energy_eV = next_r();
    m_positron_created_weight = next_r();
    m_ledger.compton_interaction_weight = next_r();
    m_ledger.photoelectric_interaction_weight = next_r();
    m_ledger.pair_production_weight = next_r();
    m_ledger.pair_nuclear_weight = next_r();
    m_ledger.pair_triplet_weight = next_r();
    m_ledger.pair_recoil_electron_energy_eV = next_r();
    m_ledger.pair_local_deposit_energy_eV = next_r();
    m_ledger.photon_seeded_electron_weight = next_r();
    m_ledger.photon_seeded_positron_weight = next_r();
    m_ledger.photon_seeded_kinetic_electron_weight = next_r();
    m_ledger.photon_seeded_low_electron_weight = next_r();
    m_ledger.photon_seeded_kinetic_positron_weight = next_r();
    m_ledger.photon_seeded_below_cutoff_positron_weight = next_r();
    m_ledger.compton_kinetic_electron_weight = next_r();
    m_ledger.compton_low_electron_weight = next_r();
    m_ledger.photoelectric_kinetic_electron_weight = next_r();
    m_ledger.photoelectric_low_electron_weight = next_r();
    m_ledger.pair_kinetic_electron_weight = next_r();
    m_ledger.pair_low_electron_weight = next_r();
    m_ledger.pair_kinetic_positron_weight = next_r();
    m_ledger.pair_below_cutoff_positron_weight = next_r();
    m_ledger.pair_triplet_recoil_kinetic_electron_weight = next_r();
    m_ledger.pair_triplet_recoil_low_electron_weight = next_r();
    m_ledger.photon_absorbed_energy_eV = next_r();
    m_initial_photon_alive_energy_eV = next_r();
    m_ledger.photon_escaped_energy_eV = next_r();
    m_ledger.photon_to_charged_energy_eV = next_r();
    m_ledger.photon_local_deposit_energy_eV = next_r();
    m_ledger.positron_transport_energy_loss_eV = next_r();
    m_ledger.positron_bhabha_event_weight = next_r();
    m_ledger.positron_bhabha_secondary_energy_eV = next_r();
    m_ledger.positron_bhabha_kinetic_secondary_weight = next_r();
    m_ledger.positron_brems_event_weight = next_r();
    m_ledger.positron_brems_photon_energy_eV = next_r();
    m_positron_annihilation_weight = next_r();
    m_positron_annihilation_photon_energy_eV = next_r();
    m_positron_annihilation_local_deposit_eV = next_r();
    m_ledger.transport_ionization_weight = next_r();
    m_ion_pair_source_weight = next_r();
    m_ion_pair_source_z_weighted_m = next_r();
    m_ledger.transport_low_secondary_weight = next_r();
    m_ledger.transport_kinetic_secondary_weight = next_r();
    m_ledger.transport_energy_loss_eV = next_r();
    m_ledger.hard_moller_event_weight = next_r();
    m_ledger.direct_hard_moller_electron_weight = next_r();
    m_ledger.hard_moller_expected_event_weight = next_r();
    m_ledger.hard_moller_secondary_energy_weighted_sum_eV = next_r();
    m_ledger.hard_moller_secondary_energy_weight_sum = next_r();
    m_ledger.hard_moller_secondary_energy_max_eV = next_r();
    m_ledger.parent_drag_loss_eV = next_r();
    m_ledger.ion_pair_source_loss_eV = next_r();
    m_ledger.restricted_collision_loss_eV = next_r();
    m_ledger.explicit_hard_moller_energy_loss_eV = next_r();
    m_ledger.max_transport_hard_moller_tau = next_r();
    m_ledger.max_transport_brems_tau = next_r();
    m_ledger.max_transport_electron_total_competing_tau = next_r();
    m_ledger.max_transport_photon_tau = next_r();
    m_ledger.max_transport_positron_tau = next_r();
    m_ledger.max_transport_electron_energy_eV = next_r();
    m_ledger.max_transport_photon_energy_seen_eV = next_r();
    m_ledger.max_transport_positron_energy_eV = next_r();
    m_ledger.max_transport_table_energy_guard_fraction = next_r();
    m_last_dt_s = next_r();
    m_resample_killed_weight = next_r();
    m_resample_boost_weight = next_r();
    m_resample_orphan_weight = next_r();
    m_resample_split_weight = next_r();
    m_resample_killed_energy_eV = next_r();
    m_resample_boost_energy_eV = next_r();
    for (auto& diagnostics : fluid_diagnostics) {
        auto& drift = diagnostics.last_carrier_drift;
        drift.max_drift_speed_m_per_s = static_cast<double>(next_r());
        drift.cfl_dt_s = static_cast<double>(next_r());
        drift.positive_ion_center_r_m = static_cast<double>(next_r());
        drift.positive_ion_center_z_m = static_cast<double>(next_r());
        drift.positive_ion_initial_center_z_m = static_cast<double>(next_r());
        drift.positive_ion_drift_z_m = static_cast<double>(next_r());
        drift.negative_ion_center_r_m = static_cast<double>(next_r());
        drift.negative_ion_center_z_m = static_cast<double>(next_r());
        drift.density_ratio_at_positive_ion_center = static_cast<double>(next_r());
        drift.mu_pos_at_positive_ion_center_m2_per_vs = static_cast<double>(next_r());
        diagnostics.positive_ion_initial_center_z_m = static_cast<double>(next_r());
    }
    if (m_cd_plane_flux.Enabled()) {
        amrex::Real const next_output_time_s = next_r();
        amrex::Real const last_write_time_s = next_r();
        std::vector<amrex::Real> plane_values(
            m_cd_plane_flux.PlaneZ().size() * RreaPlaneFluxValuesPerPlane);
        for (auto& value : plane_values) {
            value = next_r();
        }
        if (!m_cd_plane_flux.Accumulator().RestoreFlat(plane_values)) {
            amrex::Abort("RREA checkpoint C&D plane counters are invalid");
        }
        try {
            m_cd_plane_flux.RestoreSchedule(
                cd_plane_write_count,
                cd_plane_last_write_step,
                last_write_time_s,
                next_output_time_s);
        } catch (std::invalid_argument const& error) {
            amrex::Abort(
                std::string("RREA checkpoint C&D plane schedule is invalid: ")
                + error.what());
        }
        m_cd_plane_last_observed_step = cd_plane_last_write_step;
        m_cd_plane_last_observed_time_s = cd_plane_last_write_step >= 0
            ? last_write_time_s
            : -std::numeric_limits<amrex::Real>::infinity();
        m_cd_plane_stream_initialized = false;
    }
    std::uint64_t const restored_cd_plane_write_count =
        m_cd_plane_flux.Enabled() ? m_cd_plane_flux.WriteCount() : 0U;
    if (!m_pending_video_frame_write_count_set
        || m_video_frame_write_count != m_pending_video_frame_write_count) {
        std::ostringstream message;
        message << "RREA checkpoint video frame write count disagrees between "
                   "metadata.json and rank_state.bin"
                << " (metadata_present="
                << (m_pending_video_frame_write_count_set ? 1 : 0)
                << ", metadata_count=" << m_pending_video_frame_write_count
                << ", rank_state_count=" << m_video_frame_write_count
                << ')';
        amrex::Abort(message.str());
    }
    m_pending_video_frame_write_count_set = false;
    if (!m_pending_cd_plane_write_count_set
        || restored_cd_plane_write_count != m_pending_cd_plane_write_count) {
        std::ostringstream message;
        message << "RREA checkpoint C&D plane write count disagrees between "
                   "metadata.json and rank_state.bin"
                << " (metadata_present="
                << (m_pending_cd_plane_write_count_set ? 1 : 0)
                << ", metadata_count=" << m_pending_cd_plane_write_count
                << ", rank_state_count=" << restored_cd_plane_write_count
                << ')';
        amrex::Abort(message.str());
    }
    m_pending_cd_plane_write_count_set = false;
    if (r != reals.size()) {
        amrex::Abort("RREA checkpoint real registry size mismatch");
    }
    if (m_advance) {
        for (int lev = 0; lev <= m_advance->FinestLevel(); ++lev) {
            m_advance->Fluid(lev).RestoreHistoricalState(
                fluid_diagnostics[static_cast<std::size_t>(lev)]);
        }
    }
}

void RreaWarpXCoupling::WriteRankState(std::string const& dir) const
{
    auto const local_i = CaptureRankIntegerState();
    auto const local_r = CaptureRankRealState();
    int const nprocs = amrex::ParallelDescriptor::NProcs();
    int const root = amrex::ParallelDescriptor::IOProcessorNumber();
    auto const layout = RreaValidateRankStatePayloadLayout(
        static_cast<std::uint64_t>(nprocs),
        static_cast<std::uint64_t>(local_i.size()),
        static_cast<std::uint64_t>(local_r.size()),
        static_cast<std::uint32_t>(sizeof(amrex::Real)));
    if (!layout.valid) {
        amrex::Abort(
            std::string("cannot write RREA rank_state.bin: ") + layout.error);
    }
    std::vector<std::uint64_t> all_i;
    std::vector<amrex::Real> all_r;
    if (amrex::ParallelDescriptor::IOProcessor()) {
        all_i.resize(layout.integer_count);
        all_r.resize(layout.real_count);
    }
    amrex::ParallelDescriptor::Gather(
        local_i.data(), static_cast<int>(local_i.size()),
        all_i.data(), static_cast<int>(local_i.size()), root);
    amrex::ParallelDescriptor::Gather(
        local_r.data(), static_cast<int>(local_r.size()),
        all_r.data(), static_cast<int>(local_r.size()), root);
    if (amrex::ParallelDescriptor::IOProcessor()) {
        // Misclassification tripwire: a field the fold
        // table calls Replicated must be exactly equal across ranks, and the
        // rows are already gathered here, so every ordinary checkpoint write
        // polices the table long before any rank-count fold consumes it.
        auto const int_rules = RankIntegerFoldRules();
        auto const real_rules = RankRealFoldRules();
        if (int_rules.size() != local_i.size()
            || real_rules.size() != local_r.size()) {
            amrex::Abort(
                "RREA rank-state fold table width diverged from the registry");
        }
        auto police = [nprocs](auto const& all, auto const& rules,
                          std::size_t width, char const* registry) {
            for (std::size_t f = 0; f < width; ++f) {
                if (rules[f] != RreaRankStateFoldClass::Replicated) {
                    continue;
                }
                for (int r = 1; r < nprocs; ++r) {
                    if (!RreaFoldBitsEqual(
                            all[static_cast<std::size_t>(r) * width + f],
                            all[f])) {
                        amrex::Abort(
                            std::string("RREA rank-state field classified "
                                        "Replicated differs between ranks (")
                            + registry + " index " + std::to_string(f) + ")");
                    }
                }
            }
        };
        police(all_i, int_rules, local_i.size(), "integer");
        police(all_r, real_rules, local_r.size(), "real");
    }
    if (amrex::ParallelDescriptor::IOProcessor()) {
        std::ofstream output(
            join_path(dir, "rank_state.bin"),
            std::ios::out | std::ios::binary | std::ios::trunc);
        if (!output) {
            amrex::FileOpenFailed(join_path(dir, "rank_state.bin"));
        }
        char const magic[8] = {'R','R','E','A','C','K','2','\0'};
        std::uint32_t const version = checkpoint_rank_state_binary_version;
        std::uint32_t const endian = 0x01020304U;
        std::uint32_t const real_size = sizeof(amrex::Real);
        std::uint32_t const reserved = 0;
        std::uint64_t const np = static_cast<std::uint64_t>(nprocs);
        std::uint64_t const ni = static_cast<std::uint64_t>(local_i.size());
        std::uint64_t const nr = static_cast<std::uint64_t>(local_r.size());
        output.write(magic, sizeof(magic));
        output.write(reinterpret_cast<char const*>(&version), sizeof(version));
        output.write(reinterpret_cast<char const*>(&endian), sizeof(endian));
        output.write(reinterpret_cast<char const*>(&real_size), sizeof(real_size));
        output.write(reinterpret_cast<char const*>(&reserved), sizeof(reserved));
        output.write(reinterpret_cast<char const*>(&np), sizeof(np));
        output.write(reinterpret_cast<char const*>(&ni), sizeof(ni));
        output.write(reinterpret_cast<char const*>(&nr), sizeof(nr));
        output.write(
            reinterpret_cast<char const*>(all_i.data()),
            static_cast<std::streamsize>(layout.integer_bytes));
        output.write(
            reinterpret_cast<char const*>(all_r.data()),
            static_cast<std::streamsize>(layout.real_bytes));
        if (!output) {
            amrex::Abort("failed writing RREA rank_state.bin");
        }
    }
    amrex::ParallelDescriptor::Barrier();
}

void RreaWarpXCoupling::ReadRankState(std::string const& dir)
{
    std::string const path = join_path(dir, "rank_state.bin");
    if (!amrex::FileExists(path)) {
        amrex::Abort("RREA checkpoint v2 is missing rank_state.bin");
    }
    int const nprocs = amrex::ParallelDescriptor::NProcs();
    int const root = amrex::ParallelDescriptor::IOProcessorNumber();
    std::uint64_t saved_nprocs = 0;
    std::uint64_t ni = 0;
    std::uint64_t nr = 0;
    std::vector<std::uint64_t> all_i;
    std::vector<amrex::Real> all_r;
    if (amrex::ParallelDescriptor::IOProcessor()) {
        std::ifstream input(path, std::ios::in | std::ios::binary);
        if (!input) {
            amrex::FileOpenFailed(path);
        }
        char magic[8] = {};
        std::uint32_t version = 0;
        std::uint32_t endian = 0;
        std::uint32_t real_size = 0;
        std::uint32_t reserved = 0;
        input.read(magic, sizeof(magic));
        input.read(reinterpret_cast<char*>(&version), sizeof(version));
        input.read(reinterpret_cast<char*>(&endian), sizeof(endian));
        input.read(reinterpret_cast<char*>(&real_size), sizeof(real_size));
        input.read(reinterpret_cast<char*>(&reserved), sizeof(reserved));
        input.read(reinterpret_cast<char*>(&saved_nprocs), sizeof(saved_nprocs));
        input.read(reinterpret_cast<char*>(&ni), sizeof(ni));
        input.read(reinterpret_cast<char*>(&nr), sizeof(nr));
        if (!input) {
            amrex::Abort("RREA checkpoint rank_state.bin header is truncated");
        }
        char const expected_magic[8] = {'R','R','E','A','C','K','2','\0'};
        if (std::memcmp(magic, expected_magic, sizeof(magic)) != 0
            || (version != 5U
                && version != checkpoint_rank_state_binary_version)
            || endian != 0x01020304U
            || real_size != sizeof(amrex::Real)) {
            amrex::Abort("RREA checkpoint rank_state.bin header is incompatible");
        }
        // A rank-count change is a tolerated epoch
        // deviation, not a format incompatibility -- the rows are rank-local
        // and fold deterministically (see RreaFoldRankStateRow).
        if (saved_nprocs != static_cast<std::uint64_t>(nprocs)) {
            ToleratedRestartEpochDeviationOrAbort(
                "RREA checkpoint rank_state.bin was written at "
                + std::to_string(saved_nprocs)
                + " MPI ranks but this run has "
                + std::to_string(nprocs));
        }
        if (reserved != 0U) {
            amrex::Abort(
                "RREA checkpoint rank_state.bin reserved header field is nonzero");
        }
        auto const layout = RreaValidateRankStatePayloadLayout(
            saved_nprocs, ni, nr, real_size);
        if (!layout.valid) {
            amrex::Abort(
                std::string("RREA checkpoint rank_state.bin has unsafe dimensions: ")
                + layout.error);
        }
        all_i.resize(layout.integer_count);
        all_r.resize(layout.real_count);
        input.read(
            reinterpret_cast<char*>(all_i.data()),
            static_cast<std::streamsize>(layout.integer_bytes));
        input.read(
            reinterpret_cast<char*>(all_r.data()),
            static_cast<std::streamsize>(layout.real_bytes));
        if (!input) {
            amrex::Abort("RREA checkpoint rank_state.bin is truncated");
        }
        char trailing = 0;
        input.read(&trailing, 1);
        if (input.gcount() != 0) {
            amrex::Abort("RREA checkpoint rank_state.bin has trailing bytes");
        }
        if (!input.eof()) {
            amrex::Abort("failed checking the end of RREA rank_state.bin");
        }
    }
    amrex::ParallelDescriptor::Bcast(&saved_nprocs, 1, root);
    amrex::ParallelDescriptor::Bcast(&ni, 1, root);
    amrex::ParallelDescriptor::Bcast(&nr, 1, root);
    // The payload keeps the WRITER's rank count; every rank must size and
    // validate against it, not against the current communicator.
    auto const layout = RreaValidateRankStatePayloadLayout(
        saved_nprocs, ni, nr,
        static_cast<std::uint32_t>(sizeof(amrex::Real)));
    if (!layout.valid) {
        amrex::Abort(
            std::string("RREA checkpoint rank_state.bin has unsafe dimensions: ")
            + layout.error);
    }
    if (!amrex::ParallelDescriptor::IOProcessor()) {
        all_i.resize(layout.integer_count);
        all_r.resize(layout.real_count);
    }
    amrex::ParallelDescriptor::Bcast(
        all_i.data(), static_cast<int>(layout.integer_count), root);
    amrex::ParallelDescriptor::Bcast(
        all_r.data(), static_cast<int>(layout.real_count), root);
    std::size_t const rank = static_cast<std::size_t>(amrex::ParallelDescriptor::MyProc());
    std::vector<std::uint64_t> local_i;
    std::vector<amrex::Real> local_r;
    if (saved_nprocs == static_cast<std::uint64_t>(nprocs)) {
        local_i.assign(
            all_i.begin() + static_cast<std::ptrdiff_t>(rank * ni),
            all_i.begin() + static_cast<std::ptrdiff_t>((rank + 1) * ni));
        local_r.assign(
            all_r.begin() + static_cast<std::ptrdiff_t>(rank * nr),
            all_r.begin() + static_cast<std::ptrdiff_t>((rank + 1) * nr));
    } else {
        auto int_rules = RankIntegerFoldRules();
        auto const real_rules = RankRealFoldRules();
        if (int_rules.size() == static_cast<std::size_t>(ni) + 4U) {
            int_rules.resize(static_cast<std::size_t>(ni));
        }
        local_i.resize(static_cast<std::size_t>(ni));
        local_r.resize(static_cast<std::size_t>(nr));
        auto const int_status = RreaFoldRankStateRow(
            all_i.data(), saved_nprocs, static_cast<std::uint64_t>(nprocs),
            static_cast<std::uint64_t>(rank), static_cast<std::size_t>(ni),
            int_rules.data(), int_rules.size(), local_i.data());
        if (!int_status.ok) {
            amrex::Abort(
                std::string("RREA rank-state fold failed (integer index ")
                + std::to_string(int_status.field) + "): " + int_status.error);
        }
        auto const real_status = RreaFoldRankStateRow(
            all_r.data(), saved_nprocs, static_cast<std::uint64_t>(nprocs),
            static_cast<std::uint64_t>(rank), static_cast<std::size_t>(nr),
            real_rules.data(), real_rules.size(), local_r.data());
        if (!real_status.ok) {
            amrex::Abort(
                std::string("RREA rank-state fold failed (real index ")
                + std::to_string(real_status.field) + "): " + real_status.error);
        }
        amrex::Print() << "RREA RESTART EPOCH: rank_state.bin folded from "
                       << saved_nprocs << " to " << nprocs << " ranks\n";
    }
    RestoreRankState(local_i, local_r);
}

std::string RreaWarpXCoupling::CanonicalPhysicsConfiguration() const
{
    std::ostringstream out;
    out.imbue(std::locale::classic());
    // v2 adds rrea.field_model to the physics identity, so a checkpoint cannot
    // continue under a different field equation. v1 remains a distinct format.
    out << "rrea_physics_configuration_v2\n";
    auto put_bool = [&](char const* key, bool value) {
        out << key << '=' << (value ? 1 : 0) << '\n';
    };
    auto put_int = [&](char const* key, auto value) {
        out << key << '=' << value << '\n';
    };
    auto put_real = [&](char const* key, auto value) {
        out << key << '=' << std::hexfloat << value << std::defaultfloat << '\n';
    };
    auto put_string = [&](char const* key, std::string const& value) {
        out << key << '=' << value.size() << ':' << value << '\n';
    };

    put_bool("rrea.enable", m_enabled);
    put_bool("rrea.particle_external_field_allowed", false);
    put_bool("rrea.use_div_j_fallback", m_use_div_j_fallback);
    put_bool("rrea.force_field_adapters", m_force_field_adapters);
    put_bool("rrea.debug_disable_transport", m_debug_disable_transport);
    put_bool("rrea.debug_disable_field_copyback", m_debug_disable_field_copyback);
    // Record the effective table-defined transport scope.
    put_bool("rrea.photon_feedback",
             m_interaction_tables.PhotonFeedbackEnabled());
    put_bool("rrea.enable_positron_transport",
             m_interaction_tables.PositronTransportEnabled());
    put_bool("rrea.cloud_current_closure", m_cloud_current_closure);
    put_string("rrea.population_ceiling_policy", m_population_ceiling_policy);
    put_int("rrea.max_electron_macros", m_max_electron_macros);
    put_int("rrea.max_photon_macros", m_max_photon_macros);
    put_int("rrea.max_positron_macros", m_max_positron_macros);
    put_int(
        "rrea.population_target_electron_macros",
        m_population_target_electron_macros);
    put_int(
        "rrea.population_target_photon_macros",
        m_population_target_photon_macros);
    put_int(
        "rrea.population_target_positron_macros",
        m_population_target_positron_macros);
    put_int(
        "rrea.population_control_interval", m_population_control_interval);
    put_real(
        "rrea.population_split_min_weight", m_population_split_min_weight);
    put_real("rrea.low_energy_cutoff_eV", m_low_energy_cutoff_eV);
    put_real(
        "rrea.hard_moller_secondary_threshold_eV",
        m_hard_moller_secondary_threshold_eV);
    put_real("rrea.photon_cutoff_eV", m_photon_cutoff_eV);
    put_string("rrea.electron_species", m_seed_species_name);
    put_string("rrea.photon_species", m_photon_species_name);
    put_string("rrea.positron_species", m_positron_species_name);
    put_string("rrea.transport_model", m_transport_model);
    put_string("rrea.interaction_table_class", m_interaction_tables.TableClass());
    put_bool(
        "rrea.photon_feedback_effective",
        m_interaction_tables.PhotonFeedbackEnabled());
    put_string("rrea.rng_scheme", m_rng_scheme);
    put_int("rrea.rng_seed", m_rng_seed);
    put_int(
        "rrea.population_controller_rng_salt",
        m_population_controller_rng_salt);
    put_real("rrea.transport_density_ratio", m_transport_density_ratio);
    put_bool(
        "rrea.transport_density_profile_enabled",
        m_transport_density_profile_enabled);
    put_string(
        "rrea.density_profile_altitude_column",
        m_transport_density_profile.Loaded()
            ? m_transport_density_profile.AltitudeColumn()
            : std::string{});
    put_string(
        "rrea.density_profile_value_column",
        m_transport_density_profile.Loaded()
            ? m_transport_density_profile.ValueColumn()
            : std::string{});
    put_real("rrea.profile_altitude_msl_at_z0_m", m_profile_altitude_msl_at_z0_m);
    put_real("rrea.profile_active_z_min_m", m_profile_active_z_min_m);
    put_real("rrea.profile_active_z_max_m", m_profile_active_z_max_m);
    put_real("rrea.profile_injection_z_min_m", m_profile_injection_z_min_m);
    put_real("rrea.profile_injection_z_max_m", m_profile_injection_z_max_m);
    put_bool("rrea.cd_plane_diagnostics_enabled", m_cd_plane_flux.Enabled());
    put_int("rrea.cd_plane_count", m_cd_plane_flux.PlaneZ().size());
    if (m_cd_plane_flux.Enabled()) {
        put_real(
            "rrea.cd_plane_output_interval_s",
            m_cd_plane_flux.OutputIntervalS());
        put_real("rrea.cd_plane_core_radius_m", m_cd_plane_core_radius_m);
        for (std::size_t index = 0; index < m_cd_plane_flux.PlaneZ().size(); ++index) {
            out << "rrea.cd_plane_z_m[" << index << "]="
                << std::hexfloat << m_cd_plane_flux.PlaneZ()[index]
                << std::defaultfloat << '\n';
        }
    }

    put_bool(
        "rrea.debug_actual_continuity_fixture",
        m_debug_actual_continuity_fixture);
    auto const& particle = m_air_config.particle_interaction;
    put_real(
        "rrea.transport_max_optical_depth_per_substep",
        particle.max_optical_depth_per_substep);
    put_int("rrea.transport_max_subcycles", particle.max_subcycles);
    put_bool("rrea.transport_strict_guards", particle.strict_transport_guards);
    // Substep-driver configuration is part of the physics
    // epoch; a checkpoint written under one setting can never be silently
    // continued under another (direct semantic configuration comparison). The
    // engine/gate/advance themselves are unconditional and carry no keys.
    put_real(
        "rrea.transport_max_gs_collisions_per_substep",
        particle.transport_max_gs_collisions_per_substep);
    put_real(
        "rrea.transport_gs_total_collision_cap",
        particle.transport_gs_total_collision_cap);
    put_real(
        "rrea.transport_max_field_impulse_fraction",
        particle.transport_max_field_impulse_fraction);
    put_real(
        "rrea.transport_field_impulse_floor_eV",
        particle.transport_field_impulse_floor_eV);
    put_bool(
        "rrea.debug_disable_hard_moller_secondaries",
        particle.debug_disable_hard_moller_secondaries);

    auto const& sensitivity = rrea::DebugTransportSensitivityOptions();
    put_bool("rrea.debug_transport_sensitivity_active", sensitivity.enable);
    put_real(
        "rrea.debug_scale_electron_collision_loss",
        sensitivity.electron_collision_loss);
    put_real("rrea.debug_scale_hard_moller_mfp", sensitivity.hard_moller_mfp);
    put_real(
        "rrea.debug_scale_electron_scattering_theta",
        sensitivity.electron_scattering_theta);
    put_real(
        "rrea.debug_scale_electron_wentzel_mfp",
        sensitivity.electron_wentzel_mfp);
    put_real(
        "rrea.debug_scale_hard_moller_secondary_excess_energy",
        sensitivity.hard_moller_secondary_excess_energy);

    auto const& fluid = m_advance_config.fluid;
    put_real("rrea.fluid_attachment_frequency_s", fluid.attachment_frequency_s);
    put_string("rrea.fluid_attachment_model", fluid.attachment_model);
    put_real(
        "rrea.electron_ion_recombination_coefficient_m3_s",
        fluid.electron_ion_recombination_coefficient_m3_per_s);
    put_real(
        "rrea.ion_ion_recombination_coefficient_m3_s",
        fluid.ion_ion_recombination_coefficient_m3_per_s);
    put_real(
        "rrea.fluid_detachment_frequency_s",
        fluid.detachment_frequency_s);
    put_real(
        "rrea.material_conduction_target",
        m_advance_config.material_conduction_target);
    put_real(
        "rrea.material_conduction_guard",
        m_advance_config.material_conduction_guard);
    put_real(
        "rrea.material_diffusion_target",
        m_advance_config.material_diffusion_target);
    put_real(
        "rrea.material_diffusion_guard",
        m_advance_config.material_diffusion_guard);
    put_real(
        "rrea.material_reaction_target",
        m_advance_config.material_reaction_target);
    put_real(
        "rrea.material_reaction_guard",
        m_advance_config.material_reaction_guard);
    put_int(
        "rrea.material_min_substeps",
        m_advance_config.material_min_substeps);
    put_int(
        "rrea.material_max_substeps",
        m_advance_config.material_max_substeps);
    put_bool("rrea.electron_drift_enable", fluid.electron_drift_enable);
    put_bool("rrea.ion_drift_enable", fluid.ion_drift_enable);
    put_string("rrea.electron_mobility_model", fluid.electron_mobility_model);
    put_real("rrea.electron_mobility_m2_per_vs", fluid.electron_mobility_m2_per_vs);
    put_string("rrea.ion_mobility_model", fluid.ion_mobility_model);
    put_real(
        "rrea.positive_ion_mobility_m2_per_vs",
        fluid.positive_ion_mobility_m2_per_vs);
    put_real(
        "rrea.negative_ion_mobility_m2_per_vs",
        fluid.negative_ion_mobility_m2_per_vs);
    put_real(
        "rrea.positive_ion_reduced_mobility_stp_m2_per_vs",
        fluid.positive_ion_reduced_mobility_stp_m2_per_vs);
    put_real(
        "rrea.negative_ion_reduced_mobility_stp_m2_per_vs",
        fluid.negative_ion_reduced_mobility_stp_m2_per_vs);
    put_real(
        "rrea.ion_mobility_density_ratio_floor",
        fluid.ion_mobility_density_ratio_floor);
    put_real("rrea.ion_drift_cfl", fluid.ion_drift_cfl);
    // Record closure model and interpolation for trajectory interpretation.
    if (m_advance_config.electron_closure != nullptr
        && m_advance_config.electron_closure->Loaded()) {
        auto const& closure = *m_advance_config.electron_closure;
        put_string("rrea.electron_closure_model", closure.ModelId());
        put_string(
            "rrea.electron_closure_interpolation",
            closure.InterpolationId());
        put_real(
            "rrea.electron_closure_min_en_td",
            static_cast<amrex::Real>(closure.MinEnTd()));
        put_real(
            "rrea.electron_closure_max_en_td",
            static_cast<amrex::Real>(closure.MaxEnTd()));
    }

    auto const& field = m_advance_config.field_initializer;
    // The field MODEL is physics identity; a run-derived QE-ordering status
    // is analysis provenance and deliberately never enters this string.
    put_string("rrea.field_model", m_field_model);
    put_string("rrea.initial_field_mode", m_initial_field_mode);
    put_real("rrea.acceleration_field_v_per_m", field.ez_acceleration_v_per_m);
    put_real("rrea.acceleration_z_max_m", field.acceleration_z_max_m);
    put_bool("rrea.use_altitude_field_profile", field.use_altitude_profile);
    put_real(
        "rrea.profile_phi_integration_step_m",
        field.profile_phi_integration_step_m);
    put_real("rrea.field_taper_r_start_m", field.taper_r_start_m);
    put_real("rrea.field_taper_r_end_m", field.taper_r_end_m);
    put_string(
        "rrea.field_profile_altitude_column",
        field.ez_altitude_profile.Loaded()
            ? field.ez_altitude_profile.AltitudeColumn()
            : std::string{});
    put_string(
        "rrea.field_profile_value_column",
        field.ez_altitude_profile.Loaded()
            ? field.ez_altitude_profile.ValueColumn()
            : std::string{});


    put_int("warpx.particle_shape", WarpX::nox);
    put_int(
        "warpx.current_deposition_algo",
        static_cast<int>(WarpX::current_deposition_algo));
    put_int(
        "warpx.charge_deposition_algo",
        static_cast<int>(WarpX::charge_deposition_algo));
    put_int(
        "warpx.field_gathering_algo",
        static_cast<int>(WarpX::field_gathering_algo));
    put_int(
        "warpx.particle_pusher_algo",
        static_cast<int>(WarpX::particle_pusher_algo));
    put_int(
        "warpx.electromagnetic_solver_id",
        static_cast<int>(WarpX::electromagnetic_solver_id));
    put_int(
        "warpx.electrostatic_solver_id",
        static_cast<int>(WarpX::electrostatic_solver_id));
    WarpX& warpx = WarpX::GetInstance();
    put_int("warpx.evolve_scheme", static_cast<int>(warpx.evolve_scheme));
    put_int("warpx.n_rz_azimuthal_modes", WarpX::n_rz_azimuthal_modes);
    put_int("warpx.max_level", warpx.maxLevel());
    put_bool("warpx.moving_window_enabled", warpx.getdo_moving_window() != 0);
    put_real("warpx.gamma_boost", WarpX::gamma_boost);
    put_bool(
        "warpx.single_precision_comms", WarpX::do_single_precision_comms);
    put_bool("warpx.dynamic_regrid_configured", dynamic_regrid_requested());
    put_bool("warpx.embedded_boundary_enabled", EB::enabled());
    auto put_managed_species = [
                                   &warpx,
                                   &put_bool,
                                   &put_int,
                                   &put_real,
                                   &put_string](
        char const* role,
        std::string const& configured_name) {
        auto& particles = warpx.GetPartContainer()
            .GetParticleContainerFromName(configured_name);
        std::string const prefix = std::string("warpx.rrea_") + role + "_species_";
        put_string(
            (prefix + "effective_type").c_str(),
            particles.getSpeciesTypeName());
        put_real(
            (prefix + "effective_mass_kg").c_str(),
            static_cast<amrex::Real>(particles.getMass()));
        put_real(
            (prefix + "effective_charge_c").c_str(),
            static_cast<amrex::Real>(particles.getCharge()));
        amrex::ParmParse pp(configured_name);
        std::string injection_style = "none";
        pp.query("injection_style", injection_style);
        put_string(
            (prefix + "injection_style").c_str(),
            lower_copy(injection_style));
        auto put_input_bool = [&pp, &put_bool, &prefix](char const* key) {
            int value = 0;
            pp.query(key, value);
            put_bool((prefix + key).c_str(), value != 0);
        };
        put_bool(
            (prefix + "do_continuous_injection_effective").c_str(),
            particles.doContinuousInjection());
        put_bool(
            (prefix + "do_splitting_effective").c_str(),
            particles.do_splitting);
        put_int(
            (prefix + "do_not_deposit_effective").c_str(),
            particles.do_not_deposit);
        put_int(
            (prefix + "do_field_ionization_effective").c_str(),
            particles.DoFieldIonization());
        put_int(
            (prefix + "do_qed_effective").c_str(),
            particles.DoQED());
        put_input_bool("do_resampling");
        put_input_bool("do_not_push");
        put_input_bool("do_not_gather");
        put_input_bool("do_classical_radiation_reaction");
        put_input_bool("do_qed_quantum_sync");
        put_input_bool("do_qed_breit_wheeler");
        put_input_bool("do_qed_virtual_photons");
        put_input_bool("initialize_self_fields");
    };
    put_managed_species("electron", m_seed_species_name);
    put_managed_species("photon", m_photon_species_name);
    put_managed_species("positron", m_positron_species_name);
    amrex::ParmParse collisions("collisions");
    amrex::Vector<std::string> collision_names;
    collisions.queryarr("collision_names", collision_names);
    put_int("warpx.native_collision_count", collision_names.size());
    for (int lev = 0; lev <= m_advance->FinestLevel(); ++lev) {
        put_real(
            ("warpx.dt_level_" + std::to_string(lev)).c_str(),
            warpx.getdt(lev));
    }
    for (int dim = 0; dim < AMREX_SPACEDIM; ++dim) {
        std::string const suffix = std::to_string(dim);
        put_int(
            ("warpx.field_boundary_lo_" + suffix).c_str(),
            static_cast<int>(WarpX::field_boundary_lo[dim]));
        put_int(
            ("warpx.field_boundary_hi_" + suffix).c_str(),
            static_cast<int>(WarpX::field_boundary_hi[dim]));
        put_int(
            ("warpx.particle_boundary_lo_" + suffix).c_str(),
            static_cast<int>(WarpX::particle_boundary_lo[dim]));
        put_int(
            ("warpx.particle_boundary_hi_" + suffix).c_str(),
            static_cast<int>(WarpX::particle_boundary_hi[dim]));
    }
    return out.str();
}

std::string RreaWarpXCoupling::CanonicalMeshLayout() const
{
    if (!m_initialized || !m_advance || !m_events) {
        amrex::Abort("RREA checkpoint mesh fingerprint requested before initialization");
    }
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << "rrea_mesh_layout_v1\n"
        << "spacedim=" << AMREX_SPACEDIM << '\n'
        << "real_bytes=" << sizeof(amrex::Real) << '\n'
        << "finest_level=" << m_advance->FinestLevel() << '\n'
        << "using_field_adapters=" << (m_using_field_adapters ? 1 : 0) << '\n';
    auto append_box_array = [&](amrex::BoxArray const& ba) {
        out << "boxes=" << ba.size() << '\n';
        for (int ibox = 0; ibox < static_cast<int>(ba.size()); ++ibox) {
            amrex::Box const& box = ba[ibox];
            out << "box=" << ibox;
            for (int dim = 0; dim < AMREX_SPACEDIM; ++dim) {
                out << ',' << box.smallEnd(dim) << ':' << box.bigEnd(dim)
                    << ':' << box.type(dim);
            }
            out << '\n';
        }
    };
    auto append_dmap = [&](amrex::DistributionMapping const& dm) {
        auto const& pmap = dm.ProcessorMap();
        out << "pmap=" << pmap.size();
        for (int rank : pmap) {
            out << ',' << rank;
        }
        out << '\n';
    };
    auto append_mf = [&](char const* name, amrex::MultiFab const& mf) {
        out << "field=" << name << '\n'
            << "ncomp=" << mf.nComp() << '\n';
        out << "ngrow=";
        for (int dim = 0; dim < AMREX_SPACEDIM; ++dim) {
            if (dim != 0) {
                out << ',';
            }
            out << mf.nGrowVect()[dim];
        }
        out << "\nindex_type=";
        for (int dim = 0; dim < AMREX_SPACEDIM; ++dim) {
            if (dim != 0) {
                out << ',';
            }
            out << (mf.ixType().nodeCentered(dim) ? 1 : 0);
        }
        out << '\n';
        append_box_array(mf.boxArray());
        append_dmap(mf.DistributionMap());
    };

    for (int lev = 0; lev <= m_advance->FinestLevel(); ++lev) {
        auto const& binding = m_level_bindings[lev];
        auto const& geom = binding.geom;
        auto const& domain = geom.Domain();
        out << "level=" << lev << '\n'
            << "coord=" << geom.Coord() << '\n';
        for (int dim = 0; dim < AMREX_SPACEDIM; ++dim) {
            out << "geometry_dim=" << dim
                << ',' << domain.smallEnd(dim)
                << ',' << domain.bigEnd(dim)
                << ',' << domain.type(dim)
                << ',' << std::hexfloat << geom.ProbLo(dim)
                << ',' << geom.ProbHi(dim) << std::defaultfloat
                << ',' << (geom.isPeriodic(dim) ? 1 : 0) << '\n';
        }
        auto const& fluid = m_advance->Fluid(lev);
        append_mf("ne_low", fluid.LowElectronDensity());
        append_mf("n_pos", fluid.PositiveIonDensity());
        append_mf("n_neg", fluid.NegativeIonDensity());
        append_mf("rho_fluid", fluid.FluidChargeDensity());
        append_mf("sigma", fluid.Conductivity());
        append_mf("tau_m", fluid.MaxwellTime());
        append_mf("S_low_electron", m_events->LowElectronSourceRate(lev));
        append_mf("S_positive_ion", m_events->PositiveIonSourceRate(lev));
        append_mf(
            "S_direct_negative_ion",
            m_events->DirectNegativeIonSourceRate(lev));
        append_mf("ionization_event_count", m_events->IonizationEventCount(lev));
        append_mf(
            "energy_loss_density_ev_per_m3",
            m_events->EnergyLossDensityEvPerM3(lev));
        append_mf("rho_pic_old", *m_rho_pic_old[lev]);
        append_mf("div_j_pic", *m_div_j_pic[lev]);
        append_mf("phi_adapter", *binding.phi);
        append_mf("rho_adapter", *binding.rho_c_per_m3);
        append_mf("er_adapter", *binding.efield_x);
        append_mf("ez_adapter", *binding.efield_z);
        if (binding.density_ratio != nullptr) {
            append_mf("density_ratio", *binding.density_ratio);
        } else {
            out << "field=density_ratio\nabsent=1\n";
        }
    }
    return out.str();
}

void RreaWarpXCoupling::WriteCheckpointSidecars(std::string const& dir) const
{
    if (amrex::ParallelDescriptor::IOProcessor()) {
        std::string const physics_config = CanonicalPhysicsConfiguration();
        write_binary_file(join_path(dir, "physics_config.txt"), physics_config);
    }
    amrex::ParallelDescriptor::Barrier();
}

void RreaWarpXCoupling::ValidateCheckpointSidecars(
    std::string const& dir,
    std::string const& metadata_text) const
{
    amrex::ignore_unused(metadata_text);
    if (!amrex::ParallelDescriptor::IOProcessor()) {
        return;
    }
    namespace fs = std::filesystem;
    auto require_plain_file = [&](char const* name) {
        fs::path const path = fs::path(dir) / name;
        if (!fs::is_regular_file(path) || fs::is_symlink(path)) {
            amrex::Abort(
                std::string("RREA checkpoint v2 is missing required regular file ")
                + name);
        }
        return path.string();
    };

    std::string const saved_physics =
        read_binary_file(require_plain_file("physics_config.txt"));
    if (saved_physics != CanonicalPhysicsConfiguration()) {
        ToleratedRestartEpochDeviationOrAbort(
            "RREA checkpoint physical configuration changed");
    }
    (void)require_plain_file("rank_state.bin");
    std::vector<std::string> const actual_files = checkpoint_mesh_files(dir);
    if (actual_files.empty()) {
        amrex::Abort("RREA checkpoint has no mesh-state files");
    }

    std::array<char const*, 17> const fields = {{
        "ne_low",
        "n_pos",
        "n_neg",
        "rho_fluid",
        "sigma",
        "tau_m",
        "S_low_electron",
        "S_positive_ion",
        "S_direct_negative_ion",
        "ionization_event_count",
        "energy_loss_density_ev_per_m3",
        "rho_pic_old",
        "div_j_pic",
        "phi_adapter",
        "rho_adapter",
        "er_adapter",
        "ez_adapter"}};
    for (int lev = 0; lev <= m_advance->FinestLevel(); ++lev) {
        fs::path const level_dir = fs::path(dir) / amrex::Concatenate("Level_", lev, 1);
        for (char const* field : fields) {
            fs::path const prefix = level_dir / field;
            fs::path header(prefix.string() + "_H");
            if (!fs::is_regular_file(header)) {
                header = prefix / "Header";
            }
            if (!fs::is_regular_file(header) || fs::is_symlink(header)) {
                amrex::Abort(
                    std::string("RREA checkpoint v2 is missing mesh field ")
                    + field + " at level " + std::to_string(lev));
            }
        }
    }
}

void RreaWarpXCoupling::WriteMeshFields(std::string const& dir) const
{
    if (!m_initialized || !m_advance || !m_events) {
        return;
    }
    collective_create_dir_all(dir);
    for (int lev = 0; lev <= m_advance->FinestLevel(); ++lev) {
        auto const& fluid = m_advance->Fluid(lev);
        std::string const level_dir = join_path(dir, amrex::Concatenate("Level_", lev, 1));
        collective_create_dir_all(level_dir);
        amrex::VisMF::Write(fluid.LowElectronDensity(), join_path(level_dir, "ne_low"));
        amrex::VisMF::Write(fluid.PositiveIonDensity(), join_path(level_dir, "n_pos"));
        amrex::VisMF::Write(fluid.NegativeIonDensity(), join_path(level_dir, "n_neg"));
        amrex::VisMF::Write(fluid.FluidChargeDensity(), join_path(level_dir, "rho_fluid"));
        amrex::VisMF::Write(fluid.Conductivity(), join_path(level_dir, "sigma"));
        amrex::VisMF::Write(fluid.MaxwellTime(), join_path(level_dir, "tau_m"));
        amrex::VisMF::Write(
            m_events->LowElectronSourceRate(lev),
            join_path(level_dir, "S_low_electron"));
        amrex::VisMF::Write(
            m_events->PositiveIonSourceRate(lev),
            join_path(level_dir, "S_positive_ion"));
        amrex::VisMF::Write(
            m_events->DirectNegativeIonSourceRate(lev),
            join_path(level_dir, "S_direct_negative_ion"));
        amrex::VisMF::Write(
            m_events->IonizationEventCount(lev),
            join_path(level_dir, "ionization_event_count"));
        amrex::VisMF::Write(
            m_events->EnergyLossDensityEvPerM3(lev),
            join_path(level_dir, "energy_loss_density_ev_per_m3"));
        amrex::VisMF::Write(*m_rho_pic_old[lev], join_path(level_dir, "rho_pic_old"));
        amrex::VisMF::Write(*m_div_j_pic[lev], join_path(level_dir, "div_j_pic"));
        auto const& binding = m_level_bindings[lev];
        amrex::VisMF::Write(*binding.phi, join_path(level_dir, "phi_adapter"));
        amrex::VisMF::Write(*binding.rho_c_per_m3, join_path(level_dir, "rho_adapter"));
        amrex::VisMF::Write(*binding.efield_x, join_path(level_dir, "er_adapter"));
        amrex::VisMF::Write(*binding.efield_z, join_path(level_dir, "ez_adapter"));
    }
    m_advance->WriteMaxwellState(dir);
}

void RreaWarpXCoupling::ReadMeshFields(std::string const& dir)
{
    if (!m_initialized || !m_advance || !m_events) {
        m_pending_checkpoint_dir = dir;
        return;
    }
    std::string const metadata = join_path(join_path(dir, "rrea_checkpoint"), "metadata.json");
    std::string const root = amrex::FileExists(metadata)
        ? join_path(dir, "rrea_checkpoint")
        : dir;
    if ((!amrex::FileExists(join_path(root, "Level_0/ne_low_H"))
         && !amrex::FileExists(join_path(root, "Level_0/ne_low/Header")))
        || (!amrex::FileExists(join_path(root, "Level_0/phi_adapter_H"))
            && !amrex::FileExists(join_path(root, "Level_0/phi_adapter/Header")))) {
        amrex::Abort("RREA checkpoint v2 is missing required mesh fields");
    }
    // AMReX's own BoxArray check inside VisMF::Read is assert-only (compiled
    // out in Release), so a structural mismatch could become a silent misread.
    // This hard guard is also what keeps the epoch escalation's mesh-layout
    // tolerance honest: the tolerated digest delta must be a rank-to-box
    // mapping delta (which VisMF reads across), never a BoxArray delta.
    auto checked_read = [](amrex::MultiFab& mf, std::string const& name) {
        amrex::VisMF const header_probe(name);
        if (header_probe.boxArray() != mf.boxArray()
            || header_probe.nComp() != mf.nComp()) {
            amrex::Abort(
                "RREA checkpoint mesh field " + name
                + " does not match the run's BoxArray/nComp");
        }
        amrex::VisMF::Read(mf, name);
    };
    for (int lev = 0; lev <= m_advance->FinestLevel(); ++lev) {
        auto& fluid = m_advance->Fluid(lev);
        std::string const level_dir = join_path(root, amrex::Concatenate("Level_", lev, 1));
        checked_read(fluid.LowElectronDensity(), join_path(level_dir, "ne_low"));
        checked_read(fluid.PositiveIonDensity(), join_path(level_dir, "n_pos"));
        checked_read(fluid.NegativeIonDensity(), join_path(level_dir, "n_neg"));
        checked_read(fluid.FluidChargeDensity(), join_path(level_dir, "rho_fluid"));
        checked_read(fluid.Conductivity(), join_path(level_dir, "sigma"));
        checked_read(fluid.MaxwellTime(), join_path(level_dir, "tau_m"));
        checked_read(
            m_events->LowElectronSourceRate(lev),
            join_path(level_dir, "S_low_electron"));
        checked_read(
            m_events->PositiveIonSourceRate(lev),
            join_path(level_dir, "S_positive_ion"));
        checked_read(
            m_events->DirectNegativeIonSourceRate(lev),
            join_path(level_dir, "S_direct_negative_ion"));
        checked_read(
            m_events->IonizationEventCount(lev),
            join_path(level_dir, "ionization_event_count"));
        checked_read(
            m_events->EnergyLossDensityEvPerM3(lev),
            join_path(level_dir, "energy_loss_density_ev_per_m3"));
        checked_read(*m_rho_pic_old[lev], join_path(level_dir, "rho_pic_old"));
        checked_read(*m_div_j_pic[lev], join_path(level_dir, "div_j_pic"));
        auto& binding = m_level_bindings[lev];
        checked_read(*binding.phi, join_path(level_dir, "phi_adapter"));
        checked_read(
            *const_cast<amrex::MultiFab*>(binding.rho_c_per_m3),
            join_path(level_dir, "rho_adapter"));
        checked_read(*binding.efield_x, join_path(level_dir, "er_adapter"));
        checked_read(*binding.efield_z, join_path(level_dir, "ez_adapter"));
        m_rho_pic_old_initialized[lev] = 1;
    }
    // Replicated scattered Er/Ez/Btheta; every rank reads the identical
    // state. Missing/mismatched state aborts inside.
    m_advance->ReadMaxwellState(root);
    m_gather_fab_cache_valid = false;
}

void RreaWarpXCoupling::WriteMetadata(std::string const& dir) const
{
    // metadata.json is the restart identity contract: exactly the keys
    // ReadMetadata requires plus the two capture write counts, plus the
    // OPTIONAL restart-epoch provenance keys (never required on read).
    // Cumulative physics counters live in rank_state.bin (counter_semantics
    // rank_local_v1) and the reduced CSV, never here.
    if (!amrex::ParallelDescriptor::IOProcessor()) {
        return;
    }
    std::ofstream output(join_path(dir, "metadata.json"));
    if (!output) {
        amrex::FileOpenFailed(join_path(dir, "metadata.json"));
    }
    output << std::setprecision(17);
    output << "{\n";
    if (!amrex::FileExists(join_path(dir, "rank_state.bin"))
        || !amrex::FileExists(join_path(dir, "physics_config.txt"))) {
        amrex::Abort("RREA checkpoint sidecars are incomplete");
    }
    output << "  \"schema\": \"rrea_checkpoint_v2\",\n";
    output << "  \"state_version\": " << checkpoint_state_version << ",\n";
    output << "  \"em_pic_integrator_version\": "
           << checkpoint_em_pic_integrator_version << ",\n";
    output << "  \"reduced_diagnostic_schema_version\": "
           << checkpoint_reduced_diagnostic_schema_version << ",\n";
    output << "  \"field_handoff_version\": \""
           << checkpoint_field_handoff_version << "\",\n";
    output << "  \"counter_semantics\": \"rank_local_v1\",\n";
    output << "  \"rank_state_version\": "
           << checkpoint_rank_state_version << ",\n";
    output << "  \"writer_nprocs\": " << amrex::ParallelDescriptor::NProcs() << ",\n";
    output << "  \"using_field_adapters\": " << (m_using_field_adapters ? 1 : 0) << ",\n";
    output << "  \"physics_config_format\": \"rrea_physics_configuration_v2\",\n";
    output << "  \"mesh_layout_format\": \"rrea_mesh_layout_v1\",\n";
    output << "  \"population_ceiling_policy\": \""
           << json_escape(m_population_ceiling_policy) << "\",\n";
    output << "  \"max_electron_macros\": " << m_max_electron_macros << ",\n";
    output << "  \"max_photon_macros\": " << m_max_photon_macros << ",\n";
    output << "  \"max_positron_macros\": " << m_max_positron_macros << ",\n";
    output << "  \"population_target_electron_macros\": "
           << m_population_target_electron_macros << ",\n";
    output << "  \"population_target_photon_macros\": "
           << m_population_target_photon_macros << ",\n";
    output << "  \"population_target_positron_macros\": "
           << m_population_target_positron_macros << ",\n";
    output << "  \"population_control_interval\": "
           << m_population_control_interval << ",\n";
    output << "  \"population_split_min_weight\": "
           << m_population_split_min_weight << ",\n";
    output << "  \"transport_model\": \"" << json_escape(m_transport_model) << "\",\n";
    output << "  \"case_id\": \"" << json_escape(m_case_id) << "\",\n";
    output << "  \"interaction_table_class\": \""
           << json_escape(m_interaction_tables.TableClass()) << "\",\n";
    output << "  \"photon_feedback_enabled\": "
           << (m_interaction_tables.PhotonFeedbackEnabled() ? 1 : 0) << ",\n";
    output << "  \"positron_transport_enabled\": "
           << (m_interaction_tables.PositronTransportEnabled() ? 1 : 0) << ",\n";
    output << "  \"rng_scheme\": \"" << json_escape(m_rng_scheme) << "\",\n";
    output << "  \"rng_seed\": " << m_rng_seed << ",\n";
    output << "  \"population_controller_rng_salt\": "
           << m_population_controller_rng_salt << ",\n";
    output << "  \"low_energy_cutoff_eV\": " << m_low_energy_cutoff_eV << ",\n";
    output << "  \"photon_cutoff_eV\": " << m_photon_cutoff_eV << ",\n";
    output << "  \"hard_moller_secondary_threshold_eV\": "
           << m_hard_moller_secondary_threshold_eV << ",\n";
    output << "  \"video_frame_write_count\": " << m_video_frame_write_count << ",\n";
    output << "  \"cd_plane_write_count\": "
           << (m_cd_plane_flux.Enabled() ? m_cd_plane_flux.WriteCount() : 0U);
    // Optional epoch metadata stays outside the required-key set for format
    // compatibility.
    if (!m_restart_epoch_change_reason.empty()) {
        output << ",\n  \"restart_epoch_change_reason\": \""
               << json_escape(m_restart_epoch_change_reason) << "\"";
    }
    if (!m_restart_epoch_deviations.empty()) {
        std::string joined;
        for (auto const& deviation : m_restart_epoch_deviations) {
            joined += (joined.empty() ? "" : "; ") + deviation;
        }
        output << ",\n  \"restart_epoch_tolerated_deviations\": \""
               << json_escape(joined) << "\"";
    }
    output << "\n";
    output << "}\n";
}

void RreaWarpXCoupling::ReadMetadata(std::string const& dir)
{
    std::string const checkpoint_dir = join_path(dir, "rrea_checkpoint");
    std::string const metadata = amrex::FileExists(join_path(checkpoint_dir, "metadata.json"))
        ? join_path(checkpoint_dir, "metadata.json")
        : join_path(dir, "metadata.json");
    if (!amrex::FileExists(metadata)) {
        amrex::Abort("RREA restart requires checkpoint-v2 metadata.json");
    }
    std::ifstream input(metadata);
    std::string text(
        (std::istreambuf_iterator<char>(input)),
        std::istreambuf_iterator<char>());
    std::vector<char const*> const required_metadata_fields = {
        "schema",
        "state_version",
        "em_pic_integrator_version",
        "reduced_diagnostic_schema_version",
        "field_handoff_version",
        "counter_semantics",
        "rank_state_version",
        "writer_nprocs",
        "using_field_adapters",
        "physics_config_format",
        "mesh_layout_format",
        "population_ceiling_policy",
        "max_electron_macros",
        "max_photon_macros",
        "max_positron_macros",
        "population_target_electron_macros",
        "population_target_photon_macros",
        "population_target_positron_macros",
        "population_control_interval",
        "population_split_min_weight",
        "video_frame_write_count",
        "cd_plane_write_count",
        "case_id",
        "transport_model",
        "interaction_table_class",
        "photon_feedback_enabled",
        "positron_transport_enabled",
        "rng_scheme",
        "rng_seed",
        "low_energy_cutoff_eV",
        "photon_cutoff_eV",
        "hard_moller_secondary_threshold_eV"};
    for (char const* key : required_metadata_fields) {
        if (!json_has_key(text, key)) {
            amrex::Abort(
                std::string("RREA checkpoint v2 metadata is missing required field ")
                + key);
        }
    }
    if (json_string_value(text, "schema") != "rrea_checkpoint_v2") {
        amrex::Abort("RREA restart rejects checkpoint v1 or unknown checkpoint schemas");
    }
    int const writer_nprocs = json_number_value<int>(text, "writer_nprocs", -1);
    if (writer_nprocs != amrex::ParallelDescriptor::NProcs()) {
        amrex::Print() << "RREA restart relayout: writer ranks="
                       << writer_nprocs << ", reader ranks="
                       << amrex::ParallelDescriptor::NProcs() << "\n";
    }
    int const saved_reduced_schema = json_number_value<int>(
        text, "reduced_diagnostic_schema_version", -1);
    if (json_number_value<int>(text, "state_version", -1)
            != checkpoint_state_version
        || json_number_value<int>(text, "em_pic_integrator_version", -1)
            != checkpoint_em_pic_integrator_version
        || (json_number_value<int>(text, "rank_state_version", -1) != 7
            && json_number_value<int>(text, "rank_state_version", -1)
                != checkpoint_rank_state_version)
        || json_string_value(text, "field_handoff_version")
            != checkpoint_field_handoff_version
        || json_string_value(text, "counter_semantics") != "rank_local_v1"
        || json_string_value(text, "physics_config_format")
            != "rrea_physics_configuration_v2"
        || json_string_value(text, "mesh_layout_format") != "rrea_mesh_layout_v1"
        || json_number_value<int>(text, "using_field_adapters", -1)
            != (m_using_field_adapters ? 1 : 0)) {
        amrex::Abort(
            "RREA checkpoint-v2 state/integrator/layout contract is incompatible");
    }
    if (saved_reduced_schema != checkpoint_reduced_diagnostic_schema_version) {
        ToleratedRestartEpochDeviationOrAbort(
            "RREA reduced-diagnostic schema changed from "
            + std::to_string(saved_reduced_schema) + " to "
            + std::to_string(checkpoint_reduced_diagnostic_schema_version));
    }
    std::filesystem::path const checkpoint_root =
        std::filesystem::path(metadata).parent_path();
    ValidateCheckpointSidecars(checkpoint_root.string(), text);
    // No mesh field or rank-local accumulator may be restored until the I/O
    // rank has verified every v2 sidecar and every VisMF state file.
    amrex::ParallelDescriptor::Barrier();
    m_pending_video_frame_write_count = json_number_value<std::uint64_t>(
        text,
        "video_frame_write_count",
        std::numeric_limits<std::uint64_t>::max());
    m_pending_video_frame_write_count_set =
        m_pending_video_frame_write_count
        != std::numeric_limits<std::uint64_t>::max();
    m_pending_cd_plane_write_count = json_number_value<std::uint64_t>(
        text,
        "cd_plane_write_count",
        std::numeric_limits<std::uint64_t>::max());
    m_pending_cd_plane_write_count_set =
        m_pending_cd_plane_write_count
        != std::numeric_limits<std::uint64_t>::max();
    if (!m_pending_video_frame_write_count_set
        || !m_pending_cd_plane_write_count_set) {
        amrex::Abort(
            "RREA checkpoint metadata has an invalid diagnostic write count");
    }
}

void RreaWarpXCoupling::WriteCheckpoint(std::string const& dir)
{
    ReadParameters();
    if (m_debug_disable_checkpoint) {
        return;
    }
    if (!m_initialized) {
        return;
    }
    if (m_cd_plane_flux.Enabled() && m_cd_plane_last_observed_step >= 0) {
        MaybeWriteCdPlaneFlux(
            m_cd_plane_last_observed_step,
            m_cd_plane_last_observed_time_s,
            /*force=*/true);
    }
    // Refresh the native seed count before checkpoint metadata is written.
    RefreshNativeParticleCounts(WarpX::GetInstance());
    std::string const checkpoint_root = join_path(dir, "rrea_checkpoint");
    collective_create_dir_all(checkpoint_root);
    if (amrex::ParallelDescriptor::IOProcessor()) {
        for (char const* stale : {"COMPLETE", "physics_config.txt"}) {
            std::string const path = join_path(checkpoint_root, stale);
            if (amrex::FileExists(path) && std::remove(path.c_str()) != 0) {
                amrex::Abort("RREA checkpoint could not remove stale file: " + path);
            }
        }
    }
    amrex::ParallelDescriptor::Barrier();
    WriteMeshFields(checkpoint_root);
    WriteCheckpointSidecars(checkpoint_root);
    ++m_checkpoint_write_count;
    WriteRankState(checkpoint_root);
    WriteMetadata(checkpoint_root);
    amrex::ParallelDescriptor::Barrier();
    if (amrex::ParallelDescriptor::IOProcessor()) {
        if (checkpoint_mesh_files(checkpoint_root).empty()) {
            amrex::Abort(
                "RREA checkpoint has no mesh state; refusing COMPLETE marker");
        }
        // COMPLETE is the atomic publication record.  Use binary output so
        // Windows cannot translate LF to CRLF; readers require these exact
        // bytes and reject directories, links, suffixes, and partial writes.
        write_binary_file(
            join_path(checkpoint_root, "COMPLETE"),
            checkpoint_complete_marker);
    }
    amrex::ParallelDescriptor::Barrier();
}

void RreaWarpXCoupling::ReadCheckpoint(std::string const& dir)
{
    ReadParameters();
    if (m_debug_disable_checkpoint) {
        return;
    }
    m_pending_checkpoint_dir = dir;
    if (m_initialized) {
        LoadPendingCheckpointIfAny();
    }
}

}  // namespace rrea::warpx
