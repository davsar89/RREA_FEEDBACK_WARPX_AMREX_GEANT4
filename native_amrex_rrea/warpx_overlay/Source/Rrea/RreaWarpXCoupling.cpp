#include "RreaWarpXCoupling.H"

#include "RreaCheckpointJson.H"
#include "RreaCheckpointRankState.H"
#include "RreaParticleInteraction.H"
#include "RreaRng.H"

#include "rrea/RreaConstants.H"
#include "rrea/RreaDebugOptions.H"
#include "rrea/RreaFieldGatherStencil.H"
#include "rrea/RreaFieldHandoff.H"

#include "Fields.H"
#include "EmbeddedBoundary/Enabled.H"
#include "Particles/MultiParticleContainer.H"
#include "Fluids/MultiFluidContainer.H"
#include "Particles/WarpXParticleContainer.H"
#include "Utils/WarpXConst.H"
#include "WarpX.H"

#include <ablastr/fields/MultiFabRegister.H>
#include <ablastr/profiler/ProfilerWrapper.H>
#include <ablastr/utils/Communication.H>

#include <AMReX_Array4.H>
#include <AMReX_BLassert.H>
#include <AMReX_Gpu.H>
#include <AMReX_Loop.H>
#include <AMReX_MFIter.H>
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
#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <system_error>
#include <thread>
#include <type_traits>
#include <utility>
#include <vector>

#if defined(_WIN32)
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#elif defined(__APPLE__)
#include <mach-o/dyld.h>
#elif defined(__linux__)
#include <unistd.h>
#endif

namespace rrea {
// The transport-table library owns the SHA-256 implementation.  Keep the
// checkpoint fingerprints on that same implementation so there is only one
// digest contract in the executable.
std::string rrea_sha256_bytes(std::string data);
}

namespace rrea::warpx {

namespace {

constexpr char kProductionTransportModel[] =
    "rrea_mc_pic_v6_geant4_10_7_4p04";
constexpr char kValidationTransportModel[] =
    "rrea_schema6_validation_debug";

bool is_sha256_hex(std::string const& value);
std::string lowercase_hex(std::string value);

bool query_bool(amrex::ParmParse& pp, char const* name, bool value)
{
    int parsed = value ? 1 : 0;
    pp.query(name, parsed);
    return parsed != 0;
}

std::string lower_copy(std::string value)
{
    std::transform(
        value.begin(),
        value.end(),
        value.begin(),
        [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return value;
}

template <PhysicalSpecies ExpectedSpecies>
void validate_managed_species_identity(
    WarpXParticleContainer& particles,
    std::string const& configured_name,
    char const* role,
    char const* expected_type,
    amrex::Real expected_mass_kg,
    amrex::Real expected_charge_c)
{
    amrex::Real const effective_mass_kg =
        static_cast<amrex::Real>(particles.getMass());
    amrex::Real const effective_charge_c =
        static_cast<amrex::Real>(particles.getCharge());
    std::string const effective_type = particles.getSpeciesTypeName();
    if (!particles.AmIA<ExpectedSpecies>()
        || !RreaManagedSpeciesIdentityMatches(
            effective_type,
            effective_mass_kg,
            effective_charge_c,
            expected_type,
            expected_mass_kg,
            expected_charge_c)) {
        std::ostringstream message;
        message.imbue(std::locale::classic());
        message << std::setprecision(17)
                << "RREA managed " << role << " species '" << configured_name
                << "' has an uncertified physical identity: effective type="
                << effective_type << ", mass_kg=" << effective_mass_kg
                << ", charge_C=" << effective_charge_c
                << "; required type=" << expected_type
                << ", mass_kg=" << expected_mass_kg
                << ", charge_C=" << expected_charge_c;
        amrex::Abort(message.str());
    }
}

void validate_rrea_managed_species(
    WarpX& warpx,
    std::string const& electron_name,
    std::string const& photon_name,
    std::string const& positron_name)
{
    if (!RreaManagedSpeciesNamesAreDistinct(
            electron_name, photon_name, positron_name)) {
        amrex::Abort(
            "RREA electron, photon, and positron species names must be nonempty "
            "and pairwise distinct");
    }

    auto& containers = warpx.GetPartContainer();
    auto& electrons = containers.GetParticleContainerFromName(electron_name);
    auto& photons = containers.GetParticleContainerFromName(photon_name);
    auto& positrons = containers.GetParticleContainerFromName(positron_name);

    // Match the precision of WarpXParticleContainer's stored effective values
    // before promoting them to amrex::Real for the exact comparison.
    amrex::Real const electron_mass_kg = static_cast<amrex::Real>(
        static_cast<amrex::ParticleReal>(PhysConst::m_e));
    amrex::Real const elementary_charge_c = static_cast<amrex::Real>(
        static_cast<amrex::ParticleReal>(PhysConst::q_e));
    validate_managed_species_identity<PhysicalSpecies::electron>(
        electrons,
        electron_name,
        "electron",
        "electron",
        electron_mass_kg,
        -elementary_charge_c);
    validate_managed_species_identity<PhysicalSpecies::photon>(
        photons,
        photon_name,
        "photon",
        "photon",
        amrex::Real(0.0),
        amrex::Real(0.0));
    validate_managed_species_identity<PhysicalSpecies::positron>(
        positrons,
        positron_name,
        "positron",
        "positron",
        electron_mass_kg,
        elementary_charge_c);
}

void validate_managed_species_lifecycle(
    WarpXParticleContainer& particles,
    std::string const& species_name,
    bool charged)
{
    amrex::ParmParse pp(species_name);
    std::string injection_style = "none";
    pp.query("injection_style", injection_style);
    injection_style = lower_copy(injection_style);
    auto queried_bool = [&pp](char const* key, bool default_value = false) {
        int value = default_value ? 1 : 0;
        pp.query(key, value);
        return value != 0;
    };
    bool const do_not_push = queried_bool("do_not_push");
    bool const do_not_gather = queried_bool("do_not_gather");
    bool const do_not_deposit = queried_bool("do_not_deposit");
    bool const native_process =
        particles.DoFieldIonization() != 0
        || particles.DoQED() != 0
        || queried_bool("do_classical_radiation_reaction")
        || queried_bool("do_qed_quantum_sync")
        || queried_bool("do_qed_breit_wheeler")
        || queried_bool("do_qed_virtual_photons")
        || queried_bool("initialize_self_fields");
    if (injection_style != "none"
        || particles.doContinuousInjection()
        || particles.do_splitting
        || queried_bool("do_resampling")
        || do_not_push
        || (charged && (do_not_deposit || do_not_gather
                        || particles.do_not_deposit != 0))
        || native_process) {
        std::ostringstream message;
        message
            << "RREA-managed species '" << species_name
            << "' has an uncertified native WarpX lifecycle/process setting. "
               "Required: injection_style=none, "
               "do_continuous_injection=0, "
               "do_splitting=0, do_resampling=0, do_not_push=0, no native "
               "self-field/field-ionization/QED/radiation-reaction process";
        if (charged) {
            message << ", and do_not_deposit=do_not_gather=0";
        }
        amrex::Abort(message.str());
    }
}

bool dynamic_regrid_requested()
{
    amrex::ParmParse pp("amr");
    amrex::Vector<int> intervals;
    pp.queryarr("regrid_int", intervals);
    return std::any_of(
        intervals.begin(), intervals.end(), [](int value) { return value >= 0; });
}

void validate_rrea_warpx_mode_contract(
    WarpX& warpx,
    std::string const& electron_name,
    std::string const& photon_name,
    std::string const& positron_name)
{
    if (warpx.getdo_moving_window() != 0
        || WarpX::gamma_boost != amrex::Real(1.0)
        || WarpX::do_single_precision_comms
        || WarpX::n_rz_azimuthal_modes != 1
        || warpx.finestLevel() != 0
        || warpx.maxLevel() != 0
        || warpx.get_load_balance_intervals().isActivated()
        || dynamic_regrid_requested()
        || EB::enabled()
        || WarpX::electromagnetic_solver_id
            != ElectromagneticSolverAlgo::None
        || WarpX::electrostatic_solver_id
            != ElectrostaticSolverAlgo::LabFrame
        || WarpX::poisson_solver_id != PoissonSolverAlgo::Multigrid
        || warpx.evolve_scheme != EvolveScheme::Explicit) {
        amrex::Abort(
            "RREA schema-6 requires a fixed single-level RZ mesh with "
            "n_rz_azimuthal_modes=1, no moving window, no boost, no embedded "
            "boundary, no dynamic load balancing/regridding, full-precision "
            "communications, explicit evolution, electromagnetic solver None, "
            "and electrostatic LabFrame multigrid mode");
    }

    auto& containers = warpx.GetPartContainer();
    validate_managed_species_lifecycle(
        containers.GetParticleContainerFromName(electron_name),
        electron_name,
        true);
    validate_managed_species_lifecycle(
        containers.GetParticleContainerFromName(photon_name),
        photon_name,
        false);
    validate_managed_species_lifecycle(
        containers.GetParticleContainerFromName(positron_name),
        positron_name,
        true);

    amrex::ParmParse collisions("collisions");
    amrex::Vector<std::string> collision_names;
    collisions.queryarr("collision_names", collision_names);
    if (!collision_names.empty()) {
        amrex::Abort(
            "RREA schema-6 rejects native WarpX collisions: managed-species "
            "participation cannot be excluded from the certified transport "
            "and conservation ledger");
    }
}

// esirkepov_chord_deposit_guard_2026_07: native Esirkepov current deposition
// reconstructs the old position as x - v*dt and its shifted shape factor
// assumes at most one cell of displacement; a relativistic RREA-managed
// macro with c*dt above one cell writes past the fixed-size stack shape
// arrays (found by ASan in the periodic one-wrap fixture: silent stack/heap
// corruption whose symptoms surfaced later in unrelated allocator calls).
// Whenever c*dt exceeds the smallest cell size, every native diagnostic
// that could trigger a current deposit must be certified inert: checkpoint
// format always deposits current and must be fully neutralized; other Full
// formats must declare an explicit fields_to_plot without current
// components (the WarpX default field set includes j).
bool intervals_string_is_never(std::string const& intervals)
{
    return intervals == "0" || intervals == "0:0";
}

void validate_rrea_native_diag_current_deposit_contract(WarpX& warpx)
{
    amrex::Real const dt_s = warpx.getdt(0);
    if (dt_s <= amrex::Real(0.0)) {
        amrex::Abort(
            "RREA schema-6 requires a positive fixed timestep before the "
            "native-diagnostic current-deposit contract can be certified");
    }
    auto const& geom = warpx.Geom(0);
    amrex::Real min_cell_m = geom.CellSize(0);
    for (int dim = 1; dim < AMREX_SPACEDIM; ++dim) {
        min_cell_m = std::min(min_cell_m, geom.CellSize(dim));
    }
    amrex::Real const light_step_m =
        static_cast<amrex::Real>(PhysConst::c) * dt_s;
    if (light_step_m <= min_cell_m) {
        return;
    }
    amrex::ParmParse pp_diag("diagnostics");
    amrex::Vector<std::string> diag_names;
    pp_diag.queryarr("diags_names", diag_names);
    for (auto const& name : diag_names) {
        amrex::ParmParse pp(name);
        std::string intervals;
        pp.query("intervals", intervals);
        int dump_last_timestep = 1;
        pp.query("dump_last_timestep", dump_last_timestep);
        bool const can_fire =
            !intervals_string_is_never(intervals) || dump_last_timestep != 0;
        if (!can_fire) {
            continue;
        }
        std::string format = "plotfile";
        pp.query("format", format);
        bool violation = false;
        if (lower_copy(format) == "checkpoint") {
            violation = true;
        } else {
            amrex::Vector<std::string> fields;
            bool const fields_set = pp.queryarr("fields_to_plot", fields);
            if (!fields_set) {
                violation = true;
            } else {
                for (auto const& field : fields) {
                    std::string const lowered = lower_copy(field);
                    if (!lowered.empty() && lowered.front() == 'j') {
                        violation = true;
                        break;
                    }
                }
            }
        }
        if (violation) {
            amrex::Abort(
                "RREA schema-6 forbids native diagnostic '" + name
                + "': c*dt exceeds the smallest cell size, so a flush that "
                  "deposits Esirkepov current (checkpoint format, a default "
                  "field set, or any j component in fields_to_plot) would "
                  "index past the one-cell shape-factor support of an "
                  "RREA-transported macro. Neutralize the diagnostic "
                  "(intervals=0 and dump_last_timestep=0), remove current "
                  "components, or reduce warpx.const_dt below "
                  "min_cell/c.");
        }
    }
}

template <typename T>
void query_real(amrex::ParmParse& pp, char const* name, T& value)
{
    amrex::Real parsed = static_cast<amrex::Real>(value);
    pp.query(name, parsed);
    value = static_cast<T>(parsed);
}

bool same_layout(amrex::MultiFab const& lhs, amrex::MultiFab const& rhs)
{
    return lhs.boxArray().ixType() == rhs.boxArray().ixType()
        && lhs.boxArray().size() == rhs.boxArray().size()
        && lhs.boxArray() == rhs.boxArray()
        && lhs.DistributionMap() == rhs.DistributionMap()
        && lhs.nComp() == rhs.nComp();
}

std::string join_path(std::string const& parent, std::string const& child)
{
    if (parent.empty()) {
        return child;
    }
    char const last = parent.back();
    if (last == '/' || last == '\\') {
        return parent + child;
    }
    return parent + "/" + child;
}

void collective_create_dir_all(std::string const& dir)
{
    constexpr int permission_flag_rwxrxrx = 0755;
    if (amrex::ParallelDescriptor::IOProcessor()) {
        if (!amrex::UtilCreateDirectory(dir, permission_flag_rwxrxrx)) {
            amrex::CreateDirectoryFailed(dir);
        }
    }
    amrex::ParallelDescriptor::Barrier();
}

bool is_sha256_hex(std::string const& value)
{
    return value.size() == 64U
        && std::all_of(
            value.begin(),
            value.end(),
            [](unsigned char c) { return std::isxdigit(c) != 0; });
}

std::string lowercase_hex(std::string value)
{
    std::transform(
        value.begin(), value.end(), value.begin(),
        [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return value;
}

char constexpr checkpoint_complete_marker[] = "rrea_checkpoint_v2\n";
std::uint32_t constexpr checkpoint_rank_state_binary_version = 5U;
int constexpr checkpoint_state_version = 3;
int constexpr checkpoint_em_pic_integrator_version = 3;
// v4 (2026-08-16): en_td_accel_* realized reduced-field columns (Phase 1 of
// the en_table closure rollout) and, on table-model runs, the
// closure_realized_*/closure_held_below_cells columns.
int constexpr checkpoint_reduced_diagnostic_schema_version = 4;
int constexpr checkpoint_rank_state_version = 7;
char constexpr checkpoint_field_handoff_version[] =
    "synchronized_order1_event_deposition_v2";
char constexpr empty_seed_schedule_identity[] = "rrea_empty_seed_schedule_v1\n";
char constexpr no_interaction_manifest_identity[] =
    "rrea_no_interaction_table_manifest_debug_v1\n";

std::string canonical_checkpoint_digest(
    std::string const& digest,
    char const* empty_identity,
    char const* label)
{
    if (digest.empty()) {
        return lowercase_hex(rrea::rrea_sha256_bytes(empty_identity));
    }
    if (!is_sha256_hex(digest)) {
        amrex::Abort(
            std::string("RREA checkpoint cannot encode malformed ") + label
            + " SHA256");
    }
    return lowercase_hex(digest);
}

std::string checkpoint_seed_schedule_sha256(std::string const& digest)
{
    return canonical_checkpoint_digest(
        digest, empty_seed_schedule_identity, "seed-schedule");
}

std::string checkpoint_interaction_manifest_sha256(std::string const& digest)
{
    return canonical_checkpoint_digest(
        digest, no_interaction_manifest_identity, "interaction-table manifest");
}

std::string read_binary_file(std::string const& path)
{
    std::ifstream input(path, std::ios::binary);
    if (!input) {
        amrex::Abort("RREA checkpoint could not open required file: " + path);
    }
    return std::string(
        (std::istreambuf_iterator<char>(input)),
        std::istreambuf_iterator<char>());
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

std::string current_executable_path()
{
#if defined(_WIN32)
    std::vector<char> buffer(4096U, '\0');
    while (buffer.size() <= 1024U * 1024U) {
        DWORD const count = GetModuleFileNameA(
            nullptr, buffer.data(), static_cast<DWORD>(buffer.size()));
        if (count == 0U) {
            amrex::Abort("RREA checkpoint could not resolve the current executable path");
        }
        if (count < buffer.size() - 1U) {
            return std::string(buffer.data(), count);
        }
        buffer.resize(buffer.size() * 2U, '\0');
    }
#elif defined(__APPLE__)
    std::uint32_t size = 0U;
    (void)_NSGetExecutablePath(nullptr, &size);
    std::vector<char> buffer(static_cast<std::size_t>(size) + 1U, '\0');
    if (_NSGetExecutablePath(buffer.data(), &size) == 0) {
        return std::filesystem::weakly_canonical(buffer.data()).string();
    }
#elif defined(__linux__)
    std::vector<char> buffer(4096U, '\0');
    while (buffer.size() <= 1024U * 1024U) {
        ssize_t const count = ::readlink(
            "/proc/self/exe", buffer.data(), buffer.size() - 1U);
        if (count < 0) {
            amrex::Abort("RREA checkpoint could not resolve /proc/self/exe");
        }
        if (static_cast<std::size_t>(count) < buffer.size() - 1U) {
            return std::string(buffer.data(), static_cast<std::size_t>(count));
        }
        buffer.resize(buffer.size() * 2U, '\0');
    }
#else
    if (char const* override_path = std::getenv("RREA_EXECUTABLE_PATH")) {
        if (*override_path != '\0') {
            return override_path;
        }
    }
#endif
    amrex::Abort(
        "RREA checkpoint cannot identify the running executable; this platform "
        "must provide RREA_EXECUTABLE_PATH");
    return {};
}

std::string current_executable_sha256()
{
    static std::string const digest = []() {
        std::string const path = current_executable_path();
        if (!std::filesystem::is_regular_file(path)) {
            amrex::Abort(
                "RREA checkpoint executable fingerprint target is not a regular file: "
                + path);
        }
        std::string const value = lowercase_hex(RreaSha256File(path));
        if (!is_sha256_hex(value)) {
            amrex::Abort("RREA checkpoint executable SHA256 computation failed");
        }
        return value;
    }();
    return digest;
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
    // readdir_coherence_2026_07: a single read-only walk can observe duplicate
    // directory entries while the kernel's directory cache absorbs a peer
    // rank's just-closed writes (seen on WSL 9p mounts at 2 ranks even though
    // every VisMF::Write completed before the walk).  Accept only a nonempty,
    // duplicate-free enumeration confirmed byte-identical by an immediately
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

std::string make_mesh_state_manifest(std::string const& root)
{
    std::ostringstream manifest;
    manifest.imbue(std::locale::classic());
    for (std::string const& relative : checkpoint_mesh_files(root)) {
        std::string const digest = lowercase_hex(
            RreaSha256File((std::filesystem::path(root) / relative).string()));
        if (!is_sha256_hex(digest)) {
            amrex::Abort("RREA checkpoint mesh-state SHA256 computation failed");
        }
        manifest << digest << "  " << relative << '\n';
    }
    return manifest.str();
}

std::string optional_file_sha256(std::string const& path)
{
    if (path.empty()) {
        return {};
    }
    if (!std::filesystem::is_regular_file(path)) {
        amrex::Abort("RREA physics input file is missing during fingerprinting: " + path);
    }
    std::string const digest = lowercase_hex(RreaSha256File(path));
    if (!is_sha256_hex(digest)) {
        amrex::Abort("RREA physics input file SHA256 computation failed: " + path);
    }
    return digest;
}

std::string step_dir_name(int step)
{
    std::ostringstream stream;
    stream << "step" << std::setw(6) << std::setfill('0') << step;
    return stream.str();
}

std::vector<std::string> split_csv_line(std::string const& line)
{
    std::vector<std::string> fields;
    std::string current;
    bool in_quotes = false;
    for (char const ch : line) {
        if (ch == '"') {
            in_quotes = !in_quotes;
        } else if (ch == ',' && !in_quotes) {
            fields.push_back(current);
            current.clear();
        } else {
            current.push_back(ch);
        }
    }
    fields.push_back(current);
    return fields;
}

int column_index(
    std::vector<std::string> const& columns,
    std::string const& name,
    int fallback)
{
    for (int i = 0; i < static_cast<int>(columns.size()); ++i) {
        if (columns[i] == name) {
            return i;
        }
    }
    return fallback;
}

amrex::Real sum_field(amrex::MultiFab const& mf)
{
    return mf.sum(0, false);
}

amrex::Real max_field(amrex::MultiFab const& mf)
{
    return mf.max(0, 0, false);
}

amrex::Real min_field(amrex::MultiFab const& mf)
{
    return mf.min(0, 0, false);
}

// batched_reductions_2026_07: the scalar global_real_sum/global_real_max
// helpers were removed; per-append scalar counters now go through the
// global_vector_* array reductions below.
amrex::Real global_real_min(amrex::Real value)
{
    amrex::ParallelDescriptor::ReduceRealMin(value);
    return value;
}

std::uint64_t global_count_sum(std::uint64_t value)
{
    amrex::Long reduced = static_cast<amrex::Long>(value);
    amrex::ParallelDescriptor::ReduceLongSum(reduced);
    return static_cast<std::uint64_t>(reduced);
}

void global_vector_sum(std::vector<amrex::Real>& values)
{
    if (!values.empty()) {
        if (values.size() > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
            amrex::Abort("RREA vector reduction exceeds AMReX int count limit");
        }
        amrex::ParallelDescriptor::ReduceRealSum(
            values.data(),
            static_cast<int>(values.size()));
    }
}

// batched_reductions_2026_07: array-allreduce companions to global_vector_sum
// so per-append diagnostic counters cost one collective per op type instead of
// one collective per scalar.  Elementwise arithmetic is unchanged.
void global_vector_long_sum(std::vector<amrex::Long>& values)
{
    if (!values.empty()) {
        if (values.size() > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
            amrex::Abort("RREA vector reduction exceeds AMReX int count limit");
        }
        amrex::ParallelDescriptor::ReduceLongSum(
            values.data(),
            static_cast<int>(values.size()));
    }
}

void global_vector_max(std::vector<amrex::Real>& values)
{
    if (!values.empty()) {
        if (values.size() > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
            amrex::Abort("RREA vector reduction exceeds AMReX int count limit");
        }
        amrex::ParallelDescriptor::ReduceRealMax(
            values.data(),
            static_cast<int>(values.size()));
    }
}

auto cell_index_origin(amrex::Geometry const& geom)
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

amrex::Real cell_volume_rz(amrex::Geometry const& geom, int i, int j)
{
    amrex::ignore_unused(j);
    static constexpr amrex::Real pi = amrex::Real(rrea::pi);
    auto const dx = geom.CellSizeArray();
    auto const plo = cell_index_origin(geom);
    amrex::Real const r_outer =
        plo[0] + (static_cast<amrex::Real>(i) + amrex::Real(1.0)) * dx[0];
    amrex::Real const r_inner =
        amrex::max(amrex::Real(0.0), plo[0] + static_cast<amrex::Real>(i) * dx[0]);
#if (AMREX_SPACEDIM >= 2)
    amrex::Real const dz = dx[1];
#else
    amrex::Real const dz = amrex::Real(1.0);
#endif
    return pi * (r_outer * r_outer - r_inner * r_inner) * dz;
}

amrex::Real volume_integral_rz(amrex::MultiFab const& mf, amrex::Geometry const& geom)
{
    amrex::Real local = amrex::Real(0.0);
    for (amrex::MFIter mfi(mf, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        // Clip to the physical domain: the nodal-tagged coupled grids carry
        // one extra (inert) row beyond ProbHi that must not count as volume.
        auto const bx = mfi.validbox() & geom.Domain();
        if (!bx.ok()) {
            continue;
        }
        auto const arr = mf.const_array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
            local += arr(i, j, k) * cell_volume_rz(geom, i, j);
        });
    }
    amrex::ParallelDescriptor::ReduceRealSum(local);
    return local;
}

amrex::Real video_bin_volume_rz(
    int ir,
    int nr,
    int nz,
    amrex::Real r_min_m,
    amrex::Real r_max_m,
    amrex::Real z_min_m,
    amrex::Real z_max_m)
{
    static constexpr amrex::Real pi = amrex::Real(rrea::pi);
    amrex::ignore_unused(nz);
    amrex::Real const dr = (r_max_m - r_min_m) / static_cast<amrex::Real>(nr);
    amrex::Real const dz = (z_max_m - z_min_m) / static_cast<amrex::Real>(nz);
    amrex::Real const r_inner = r_min_m + static_cast<amrex::Real>(ir) * dr;
    amrex::Real const r_outer = r_inner + dr;
    return pi * (r_outer * r_outer - r_inner * r_inner) * dz;
}

amrex::Real rz_overlap_volume(
    amrex::Real r0,
    amrex::Real r1,
    amrex::Real z0,
    amrex::Real z1)
{
    static constexpr amrex::Real pi = amrex::Real(rrea::pi);
    amrex::Real const r_inner = amrex::max(amrex::Real(0.0), amrex::min(r0, r1));
    amrex::Real const r_outer = amrex::max(r0, r1);
    amrex::Real const dz = amrex::max(amrex::Real(0.0), z1 - z0);
    if (r_outer <= r_inner || dz <= amrex::Real(0.0)) {
        return amrex::Real(0.0);
    }
    return pi * (r_outer * r_outer - r_inner * r_inner) * dz;
}

struct VideoParticleMoments {
    std::uint64_t macro_count = 0;
    amrex::Real weight = amrex::Real(0.0);
    amrex::Real r_sum = amrex::Real(0.0);
    amrex::Real r2_sum = amrex::Real(0.0);
    amrex::Real z_sum = amrex::Real(0.0);
    amrex::Real z2_sum = amrex::Real(0.0);
    amrex::Real kinetic_sum_eV = amrex::Real(0.0);
    amrex::Real uz_over_u_sum = amrex::Real(0.0);
    amrex::Real radial_over_u_sum = amrex::Real(0.0);
    amrex::Real abs_ur_over_abs_uz_sum = amrex::Real(0.0);
    amrex::Real positive_uz_weight = amrex::Real(0.0);
    amrex::Real negative_uz_weight = amrex::Real(0.0);
    amrex::Real min_r = std::numeric_limits<amrex::Real>::infinity();
    amrex::Real max_r = amrex::Real(0.0);
    amrex::Real min_z = std::numeric_limits<amrex::Real>::infinity();
    amrex::Real max_z = -std::numeric_limits<amrex::Real>::infinity();
};

struct VideoFieldDirectionMoments {
    amrex::Real volume = amrex::Real(0.0);
    amrex::Real abs_er_volume_sum = amrex::Real(0.0);
    amrex::Real abs_ez_volume_sum = amrex::Real(0.0);
    amrex::Real abs_e_volume_sum = amrex::Real(0.0);
    amrex::Real er_over_ez_volume_sum = amrex::Real(0.0);
    amrex::Real max_abs_er = amrex::Real(0.0);
    amrex::Real max_abs_ez = amrex::Real(0.0);
    amrex::Real max_abs_e = amrex::Real(0.0);
    amrex::Real max_er_over_ez = amrex::Real(0.0);
};

amrex::Real species_weight(std::string const& name)
{
    if (name.empty()) {
        return amrex::Real(0.0);
    }
    auto& species = WarpX::GetInstance().GetPartContainer().GetParticleContainerFromName(name);
    return species.sumParticleWeight(false);
}

amrex::Real photon_species_energy(std::string const& name)
{
    if (name.empty()) {
        return amrex::Real(0.0);
    }
    auto& species = WarpX::GetInstance().GetPartContainer().GetParticleContainerFromName(name);
    amrex::Real local = amrex::Real(0.0);
#if defined(WARPX_DIM_RZ)
    for (WarpXParIter pti(species, 0); pti.isValid(); ++pti) {
        auto& tile = pti.GetParticleTile();
        auto& attribs = pti.GetAttribs();
        auto const* const weight = attribs[PIdx::w].dataPtr();
        auto const* const ux = attribs[PIdx::ux].dataPtr();
        auto const* const uy = attribs[PIdx::uy].dataPtr();
        auto const* const uz = attribs[PIdx::uz].dataPtr();
        long const np = pti.numParticles();
        for (long ip = 0; ip < np; ++ip) {
            if (!tile.id(static_cast<int>(ip)).is_valid()) {
                continue;
            }
            local += weight[ip]
                * std::sqrt(ux[ip] * ux[ip] + uy[ip] * uy[ip] + uz[ip] * uz[ip]);
        }
    }
#endif
    amrex::ParallelDescriptor::ReduceRealSum(local);
    return local;
}

amrex::Real electron_species_weight_above_energy(
    std::string const& name,
    amrex::Real threshold_eV)
{
    if (name.empty()) {
        return amrex::Real(0.0);
    }
    static constexpr amrex::Real electron_rest_energy_eV = kRreaElectronRestEnergyEv;
    static constexpr amrex::Real c_m_per_s = kRreaSpeedOfLightMPerS;
    auto& species = WarpX::GetInstance().GetPartContainer().GetParticleContainerFromName(name);
    amrex::Real local = amrex::Real(0.0);
#if defined(WARPX_DIM_RZ)
    for (WarpXParIter pti(species, 0); pti.isValid(); ++pti) {
        auto& tile = pti.GetParticleTile();
        auto& attribs = pti.GetAttribs();
        auto const* const weight = attribs[PIdx::w].dataPtr();
        auto const* const ux = attribs[PIdx::ux].dataPtr();
        auto const* const uy = attribs[PIdx::uy].dataPtr();
        auto const* const uz = attribs[PIdx::uz].dataPtr();
        long const np = pti.numParticles();
        for (long ip = 0; ip < np; ++ip) {
            // Soft-deleted macroparticles keep their attribute slots until the
            // next compaction, so an unguarded sum counts particles the engine
            // has already removed and inflates this Coleman-Dwyer channel.
            if (!tile.id(static_cast<int>(ip)).is_valid()) {
                continue;
            }
            amrex::Real const u2 = ux[ip] * ux[ip] + uy[ip] * uy[ip] + uz[ip] * uz[ip];
            amrex::Real const gamma =
                std::sqrt(amrex::Real(1.0) + u2 / (c_m_per_s * c_m_per_s));
            amrex::Real const kinetic_eV = (gamma - amrex::Real(1.0)) * electron_rest_energy_eV;
            if (kinetic_eV >= threshold_eV) {
                local += weight[ip];
            }
        }
    }
#else
    amrex::ignore_unused(threshold_eV);
#endif
    amrex::ParallelDescriptor::ReduceRealSum(local);
    return local;
}

// radio_current_moment_2026_07: signed vertical current moment of one
// kinetic species, M_z = q * sum_i w_i v_z,i [A*m] with v_z = u_z / gamma
// (u is the stored proper velocity).  threshold_eV > 0 restricts the sum to
// kinetic energies at or above the cutoff.  Recorded for the offline radio
// waveform reconstruction (architecture guide, "Radio-emission waveforms");
// diagnostics only -- never fed back into the physics.
amrex::Real species_current_moment_z_A_m(
    std::string const& name,
    amrex::Real charge_C,
    amrex::Real rest_energy_eV,
    amrex::Real threshold_eV)
{
    if (name.empty()) {
        return amrex::Real(0.0);
    }
    static constexpr amrex::Real c_m_per_s = kRreaSpeedOfLightMPerS;
    auto& species = WarpX::GetInstance().GetPartContainer().GetParticleContainerFromName(name);
    amrex::Real local = amrex::Real(0.0);
#if defined(WARPX_DIM_RZ)
    for (WarpXParIter pti(species, 0); pti.isValid(); ++pti) {
        auto& tile = pti.GetParticleTile();
        auto& attribs = pti.GetAttribs();
        auto const* const weight = attribs[PIdx::w].dataPtr();
        auto const* const ux = attribs[PIdx::ux].dataPtr();
        auto const* const uy = attribs[PIdx::uy].dataPtr();
        auto const* const uz = attribs[PIdx::uz].dataPtr();
        long const np = pti.numParticles();
        for (long ip = 0; ip < np; ++ip) {
            // See electron_species_weight_above_energy: soft-deleted slots
            // survive until compaction and would bias the radio current moment.
            if (!tile.id(static_cast<int>(ip)).is_valid()) {
                continue;
            }
            amrex::Real const u2 = ux[ip] * ux[ip] + uy[ip] * uy[ip] + uz[ip] * uz[ip];
            amrex::Real const gamma =
                std::sqrt(amrex::Real(1.0) + u2 / (c_m_per_s * c_m_per_s));
            if (threshold_eV > amrex::Real(0.0)) {
                amrex::Real const kinetic_eV =
                    (gamma - amrex::Real(1.0)) * rest_energy_eV;
                if (kinetic_eV < threshold_eV) {
                    continue;
                }
            }
            local += weight[ip] * uz[ip] / gamma;
        }
    }
#else
    amrex::ignore_unused(rest_energy_eV, threshold_eV);
#endif
    amrex::ParallelDescriptor::ReduceRealSum(local);
    return charge_C * local;
}

// current_profile_2026_07 (B3): z-binned vertical current moments for the
// finite-source retarded-field treatment of the aircraft radio panels.  At
// ER-2 standoff the point dipole carries (L/R)^2 ~ 0.9; dM/dz(z,t) removes
// that limit in post-processing.  Bin values are exact partial sums of the
// corresponding global moments (no normalization): summing the bins of a row
// reproduces global_jz_* up to roundoff.  Bin count is a fixed constant, not
// a knob (knob-removal beats validation).
constexpr int kRreaCurrentProfileBins = 128;

void species_current_profile_z(
    std::string const& name,
    amrex::Real charge_C,
    amrex::Real z_lo_m,
    amrex::Real inv_dz_bin,
    std::vector<amrex::Real>& bins)
{
    if (name.empty()) {
        return;
    }
    static constexpr amrex::Real c_m_per_s = kRreaSpeedOfLightMPerS;
    auto& species =
        WarpX::GetInstance().GetPartContainer().GetParticleContainerFromName(name);
#if defined(WARPX_DIM_RZ)
    for (WarpXParIter pti(species, 0); pti.isValid(); ++pti) {
        auto& tile = pti.GetParticleTile();
        auto& attribs = pti.GetAttribs();
        auto const* const weight = attribs[PIdx::w].dataPtr();
        auto const* const ux = attribs[PIdx::ux].dataPtr();
        auto const* const uy = attribs[PIdx::uy].dataPtr();
        auto const* const uz = attribs[PIdx::uz].dataPtr();
        auto const* const z_data = attribs[PIdx::z].dataPtr();
        long const np = pti.numParticles();
        for (long ip = 0; ip < np; ++ip) {
            // Soft-deleted slots survive until compaction; see
            // species_current_moment_z_A_m.
            if (!tile.id(static_cast<int>(ip)).is_valid()) {
                continue;
            }
            amrex::Real const u2 =
                ux[ip] * ux[ip] + uy[ip] * uy[ip] + uz[ip] * uz[ip];
            amrex::Real const gamma =
                std::sqrt(amrex::Real(1.0) + u2 / (c_m_per_s * c_m_per_s));
            int bin = static_cast<int>((z_data[ip] - z_lo_m) * inv_dz_bin);
            bin = amrex::min(amrex::max(bin, 0), kRreaCurrentProfileBins - 1);
            bins[static_cast<std::size_t>(bin)] +=
                charge_C * weight[ip] * uz[ip] / gamma;
        }
    }
#else
    amrex::ignore_unused(charge_C, z_lo_m, inv_dz_bin, bins);
#endif
}

std::vector<amrex::Real> fluid_current_profile_z(
    amrex::MultiFab const& ez,
    amrex::MultiFab const& sigma,
    amrex::Geometry const& geom)
{
    std::vector<amrex::Real> bins(kRreaCurrentProfileBins, amrex::Real(0.0));
#if (AMREX_SPACEDIM >= 2)
    auto const dx = geom.CellSizeArray();
    auto const plo = cell_index_origin(geom);
    amrex::Real const z_lo = geom.ProbLo(1);
    amrex::Real const inv_dz_bin =
        static_cast<amrex::Real>(kRreaCurrentProfileBins)
        / (geom.ProbHi(1) - geom.ProbLo(1));
    for (amrex::MFIter mfi(ez, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.validbox();
        auto const ez_arr = ez.const_array(mfi);
        auto const sigma_arr = sigma.const_array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
            amrex::Real const z = plo[1]
                + (static_cast<amrex::Real>(j) + amrex::Real(0.5)) * dx[1];
            amrex::Real const sigma_value =
                amrex::max(sigma_arr(i, j, k), amrex::Real(0.0));
            int bin = static_cast<int>((z - z_lo) * inv_dz_bin);
            bin = amrex::min(amrex::max(bin, 0), kRreaCurrentProfileBins - 1);
            bins[static_cast<std::size_t>(bin)] +=
                sigma_value * ez_arr(i, j, k) * cell_volume_rz(geom, i, j);
        });
    }
#else
    amrex::ignore_unused(ez, sigma, geom);
#endif
    return bins;
}

struct AccelerationFieldMetrics {
    amrex::Real mean_fraction = amrex::Real(0.0);
    amrex::Real min_fraction = std::numeric_limits<amrex::Real>::infinity();
    amrex::Real p10_fraction = amrex::Real(0.0);
    amrex::Real max_fraction = amrex::Real(0.0);
    amrex::Real fraction_below_half = amrex::Real(0.0);
    amrex::Real volume_m3 = amrex::Real(0.0);
    amrex::Real mean_abs_e_v_per_m = amrex::Real(0.0);
};

AccelerationFieldMetrics acceleration_field_metrics_rz(
    amrex::MultiFab const& ez,
    amrex::Geometry const& geom,
    amrex::Real e0_abs,
    amrex::Real z_min_m,
    amrex::Real z_max_m,
    amrex::Real r_max_m)
{
    AccelerationFieldMetrics metrics;
    if (e0_abs <= amrex::Real(0.0)) {
        return metrics;
    }

    amrex::Real weighted_fraction = amrex::Real(0.0);
    amrex::Real below_half_volume = amrex::Real(0.0);
    auto const dx = geom.CellSizeArray();
    auto const plo = cell_index_origin(geom);
    for (amrex::MFIter mfi(ez, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.validbox();
        auto const arr = ez.const_array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
#if (AMREX_SPACEDIM >= 2)
            amrex::Real const z =
                plo[1] + (static_cast<amrex::Real>(j) + amrex::Real(0.5)) * dx[1];
#else
            amrex::Real const z = amrex::Real(0.0);
#endif
            if (z < z_min_m || z > z_max_m) {
                return;
            }
            amrex::Real const r =
                plo[0] + (static_cast<amrex::Real>(i) + amrex::Real(0.5)) * dx[0];
            if (r > r_max_m) {
                return;
            }
            amrex::Real const volume = cell_volume_rz(geom, i, j);
            amrex::Real const fraction = std::abs(arr(i, j, k)) / e0_abs;
            weighted_fraction += fraction * volume;
            metrics.volume_m3 += volume;
            metrics.mean_abs_e_v_per_m += std::abs(arr(i, j, k)) * volume;
            metrics.min_fraction = amrex::min(metrics.min_fraction, fraction);
            metrics.max_fraction = amrex::max(metrics.max_fraction, fraction);
            if (fraction < amrex::Real(0.5)) {
                below_half_volume += volume;
            }
        });
    }
    // batched_reductions_2026_07: one array allreduce for the four sums.
    {
        amrex::Real sums[4] = {
            weighted_fraction,
            metrics.volume_m3,
            metrics.mean_abs_e_v_per_m,
            below_half_volume};
        amrex::ParallelDescriptor::ReduceRealSum(sums, 4);
        weighted_fraction = sums[0];
        metrics.volume_m3 = sums[1];
        metrics.mean_abs_e_v_per_m = sums[2];
        below_half_volume = sums[3];
    }
    amrex::ParallelDescriptor::ReduceRealMin(metrics.min_fraction);
    amrex::ParallelDescriptor::ReduceRealMax(metrics.max_fraction);
    if (metrics.volume_m3 > amrex::Real(0.0)) {
        metrics.mean_fraction = weighted_fraction / metrics.volume_m3;
        metrics.fraction_below_half = below_half_volume / metrics.volume_m3;
        metrics.mean_abs_e_v_per_m /= metrics.volume_m3;
    } else {
        metrics.min_fraction = amrex::Real(0.0);
    }
    if (metrics.volume_m3 > amrex::Real(0.0)) {
        if (metrics.max_fraction <= metrics.min_fraction) {
            metrics.p10_fraction = metrics.min_fraction;
        } else {
            static constexpr int bins = 512;
            amrex::Vector<amrex::Real> histogram(bins, amrex::Real(0.0));
            amrex::Real const span = metrics.max_fraction - metrics.min_fraction;
            for (amrex::MFIter mfi(ez, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                auto const bx = mfi.validbox();
                auto const arr = ez.const_array(mfi);
                amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
#if (AMREX_SPACEDIM >= 2)
                    amrex::Real const z =
                        plo[1] + (static_cast<amrex::Real>(j) + amrex::Real(0.5)) * dx[1];
#else
                    amrex::Real const z = amrex::Real(0.0);
#endif
                    if (z < z_min_m || z > z_max_m) {
                        return;
                    }
                    amrex::Real const r =
                        plo[0] + (static_cast<amrex::Real>(i) + amrex::Real(0.5)) * dx[0];
                    if (r > r_max_m) {
                        return;
                    }
                    amrex::Real const fraction = std::abs(arr(i, j, k)) / e0_abs;
                    int bin = static_cast<int>(
                        (fraction - metrics.min_fraction) / span * static_cast<amrex::Real>(bins));
                    bin = std::max(0, std::min(bins - 1, bin));
                    histogram[bin] += cell_volume_rz(geom, i, j);
                });
            }
            // batched_reductions_2026_07: one array allreduce for the whole
            // histogram instead of 512 sequential scalar allreduces.
            amrex::ParallelDescriptor::ReduceRealSum(
                histogram.data(), static_cast<int>(histogram.size()));
            amrex::Real const target = amrex::Real(0.10) * metrics.volume_m3;
            amrex::Real cumulative = amrex::Real(0.0);
            metrics.p10_fraction = metrics.max_fraction;
            for (int bin = 0; bin < bins; ++bin) {
                cumulative += histogram[bin];
                if (cumulative >= target) {
                    metrics.p10_fraction = metrics.min_fraction
                        + (static_cast<amrex::Real>(bin) + amrex::Real(0.5))
                            * span / static_cast<amrex::Real>(bins);
                    break;
                }
            }
        }
    }
    return metrics;
}

struct WeightedFieldMetric {
    amrex::Real fraction = std::numeric_limits<amrex::Real>::quiet_NaN();
    amrex::Real weight_integral = amrex::Real(0.0);
};

WeightedFieldMetric weighted_field_fraction_rz(
    amrex::MultiFab const& ez,
    amrex::MultiFab const& weight,
    amrex::Geometry const& geom,
    amrex::Real e0_abs,
    amrex::Real z_min_m,
    amrex::Real z_max_m,
    amrex::Real r_max_m)
{
    WeightedFieldMetric metric;
    if (e0_abs <= amrex::Real(0.0)) {
        return metric;
    }
    amrex::Real weighted_fraction = amrex::Real(0.0);
    auto const dx = geom.CellSizeArray();
    auto const plo = cell_index_origin(geom);
    for (amrex::MFIter mfi(ez, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.validbox();
        auto const ez_arr = ez.const_array(mfi);
        auto const w_arr = weight.const_array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
#if (AMREX_SPACEDIM >= 2)
            amrex::Real const z =
                plo[1] + (static_cast<amrex::Real>(j) + amrex::Real(0.5)) * dx[1];
#else
            amrex::Real const z = amrex::Real(0.0);
#endif
            amrex::Real const r =
                plo[0] + (static_cast<amrex::Real>(i) + amrex::Real(0.5)) * dx[0];
            if (z < z_min_m || z > z_max_m || r > r_max_m) {
                return;
            }
            amrex::Real const volume = cell_volume_rz(geom, i, j);
            amrex::Real const w = amrex::max(w_arr(i, j, k), amrex::Real(0.0));
            weighted_fraction += w * volume * std::abs(ez_arr(i, j, k)) / e0_abs;
            metric.weight_integral += w * volume;
        });
    }
    // batched_reductions_2026_07: one array allreduce for both sums.
    {
        amrex::Real sums[2] = {weighted_fraction, metric.weight_integral};
        amrex::ParallelDescriptor::ReduceRealSum(sums, 2);
        weighted_fraction = sums[0];
        metric.weight_integral = sums[1];
    }
    if (metric.weight_integral > amrex::Real(0.0)) {
        metric.fraction = weighted_fraction / metric.weight_integral;
    }
    return metric;
}

// Realized reduced-field E/N = |E|*1e21/(chi*N0) distribution over the
// acceleration region (closure review 2026-08-16, Phase 1).  The complete
// |E| = hypot(Er, Ez) and the Loschmidt-relative mobility density ratio, on
// fixed log-spaced bins so the percentiles are deterministic and reduce in
// one batched allreduce.  Three weight channels answer three different
// questions -- where the VOLUME sits, where the existing LOW-ENERGY
// ELECTRONS sit, and where the next plasma is being CREATED -- which
// separate widely during a collapsing avalanche; no single weighting is
// "the" operating E/N.  The 3/30 Td markers are the de Urquijo dry-air
// certified range: these columns are what decide (and later audit) the
// en_table closure's range policy on the real production state.
struct EnTdRegionMetrics {
    static constexpr int bins = 160;
    static constexpr amrex::Real bin_lo_td = amrex::Real(0.03);
    static constexpr amrex::Real bin_hi_td = amrex::Real(300.0);
    amrex::Real min_en_td = std::numeric_limits<amrex::Real>::quiet_NaN();
    amrex::Real max_en_td = std::numeric_limits<amrex::Real>::quiet_NaN();
    // Channels: 0 = volume, 1 = ne_low-weighted, 2 = ionization-source
    // weighted.  Percentiles are NaN when a channel has zero total weight.
    std::array<std::array<amrex::Real, 3>, 3> p10_p50_p90{};
    amrex::Real vol_frac_below_3td = std::numeric_limits<amrex::Real>::quiet_NaN();
    amrex::Real vol_frac_above_30td = std::numeric_limits<amrex::Real>::quiet_NaN();
    amrex::Real ne_frac_below_3td = std::numeric_limits<amrex::Real>::quiet_NaN();
};

EnTdRegionMetrics en_td_region_metrics_rz(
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
    // Layout: channels*bins histogram weights, then the below-3/above-30
    // volume and below-3 ne split, then -min/max, in ONE allreduce.
    std::vector<amrex::Real> sums(
        static_cast<std::size_t>(channels * bins) + 5,
        amrex::Real(0.0));
    double local_min = std::numeric_limits<double>::max();
    double local_max = 0.0;
    auto const dx = geom.CellSizeArray();
    auto const plo = cell_index_origin(geom);
    for (amrex::MFIter mfi(ez, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.validbox();
        auto const er_arr = er.const_array(mfi);
        auto const ez_arr = ez.const_array(mfi);
        auto const ne_arr = ne_low.const_array(mfi);
        auto const src_arr = s_low.const_array(mfi);
        auto const den_arr = density_ratio
            ? density_ratio->const_array(mfi)
            : amrex::Array4<amrex::Real const>{};
        bool const has_density = density_ratio != nullptr;
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
#if (AMREX_SPACEDIM >= 2)
            amrex::Real const z =
                plo[1] + (static_cast<amrex::Real>(j) + amrex::Real(0.5)) * dx[1];
#else
            amrex::Real const z = amrex::Real(0.0);
#endif
            amrex::Real const r =
                plo[0] + (static_cast<amrex::Real>(i) + amrex::Real(0.5)) * dx[0];
            if (z < z_min_m || z > z_max_m || r > r_max_m) {
                return;
            }
            double const chi = has_density
                ? static_cast<double>(den_arr(i, j, k))
                : static_cast<double>(scalar_density_ratio);
            if (!(chi > 0.0) || !std::isfinite(chi)) {
                return;
            }
            double const e_mag = std::hypot(
                static_cast<double>(er_arr(i, j, k)),
                static_cast<double>(ez_arr(i, j, k)));
            double const en_td = e_mag * 1.0e21 / (chi * rrea::n_loschmidt_m3);
            if (!std::isfinite(en_td)) {
                return;
            }
            local_min = std::min(local_min, en_td);
            local_max = std::max(local_max, en_td);
            double const volume =
                static_cast<double>(cell_volume_rz(geom, i, j));
            double const weight[channels] = {
                volume,
                std::max(static_cast<double>(ne_arr(i, j, k)), 0.0) * volume,
                std::max(static_cast<double>(src_arr(i, j, k)), 0.0) * volume};
            int bin = en_td > 0.0
                ? static_cast<int>((std::log(en_td) - log_lo) * inv_log_width)
                : 0;
            bin = std::max(0, std::min(bins - 1, bin));
            for (int channel = 0; channel < channels; ++channel) {
                sums[static_cast<std::size_t>(channel * bins + bin)] +=
                    static_cast<amrex::Real>(weight[channel]);
            }
            std::size_t const extras = static_cast<std::size_t>(channels * bins);
            if (en_td < 3.0) {
                sums[extras + 0] += static_cast<amrex::Real>(weight[0]);
                sums[extras + 2] += static_cast<amrex::Real>(weight[1]);
            }
            if (en_td > 30.0) {
                sums[extras + 1] += static_cast<amrex::Real>(weight[0]);
            }
        });
    }
    {
        std::size_t const extras = static_cast<std::size_t>(channels * bins);
        sums[extras + 3] = static_cast<amrex::Real>(-local_min);
        sums[extras + 4] = static_cast<amrex::Real>(local_max);
        // batched_reductions_2026_07 pattern: histogram sums and (negated)
        // extrema in one array reduce; max(-min) == -global_min.
        amrex::ParallelDescriptor::ReduceRealMax(
            sums.data() + extras + 3, 2);
        amrex::ParallelDescriptor::ReduceRealSum(
            sums.data(), static_cast<int>(extras + 3));
    }
    std::size_t const extras = static_cast<std::size_t>(channels * bins);
    if (static_cast<double>(sums[extras + 4]) <= 0.0
        && -static_cast<double>(sums[extras + 3])
            >= std::numeric_limits<double>::max()) {
        return metrics;  // empty region on every rank
    }
    metrics.min_en_td = -sums[extras + 3];
    metrics.max_en_td = sums[extras + 4];
    for (int channel = 0; channel < channels; ++channel) {
        amrex::Real total = amrex::Real(0.0);
        for (int bin = 0; bin < bins; ++bin) {
            total += sums[static_cast<std::size_t>(channel * bins + bin)];
        }
        if (!(total > amrex::Real(0.0))) {
            metrics.p10_p50_p90[static_cast<std::size_t>(channel)] = {
                std::numeric_limits<amrex::Real>::quiet_NaN(),
                std::numeric_limits<amrex::Real>::quiet_NaN(),
                std::numeric_limits<amrex::Real>::quiet_NaN()};
            continue;
        }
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

struct OhmicDischargeMetrics {
    amrex::Real mean_sigma_abs_e_A_per_m2 = amrex::Real(0.0);
    amrex::Real mean_sigma_ez_A_per_m2 = amrex::Real(0.0);
    amrex::Real current_proxy_A = amrex::Real(0.0);
    amrex::Real predicted_abs_e_decay_v_m_s = amrex::Real(0.0);
    amrex::Real volume_m3 = amrex::Real(0.0);
    // sigma|Ez|-weighted spatial moments of the conduction current — the
    // guide's named gap: smearing/point-dipole geometry came from the
    // ENERGETIC beam while ~88% of |M| is fluid conduction.  Raw sums in
    // the loop, finalized to rms after the allreduce.
    amrex::Real sigma_e_weight = amrex::Real(0.0);
    amrex::Real sigma_e_r2 = amrex::Real(0.0);
    amrex::Real sigma_e_z = amrex::Real(0.0);
    amrex::Real sigma_e_z2 = amrex::Real(0.0);
    amrex::Real fluid_current_rms_r_m = amrex::Real(0.0);
    amrex::Real fluid_current_rms_z_m = amrex::Real(0.0);
};

OhmicDischargeMetrics ohmic_discharge_metrics_rz(
    amrex::MultiFab const& ez,
    amrex::MultiFab const& sigma,
    amrex::Geometry const& geom,
    amrex::Real z_min_m,
    amrex::Real z_max_m,
    amrex::Real r_max_m)
{
    OhmicDischargeMetrics metrics;
    auto const dx = geom.CellSizeArray();
    auto const plo = cell_index_origin(geom);
    amrex::Real z_length = amrex::max(z_max_m - z_min_m, amrex::Real(0.0));
    for (amrex::MFIter mfi(ez, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.validbox();
        auto const ez_arr = ez.const_array(mfi);
        auto const sigma_arr = sigma.const_array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
#if (AMREX_SPACEDIM >= 2)
            amrex::Real const z =
                plo[1] + (static_cast<amrex::Real>(j) + amrex::Real(0.5)) * dx[1];
#else
            amrex::Real const z = amrex::Real(0.0);
#endif
            amrex::Real const r =
                plo[0] + (static_cast<amrex::Real>(i) + amrex::Real(0.5)) * dx[0];
            if (z < z_min_m || z > z_max_m || r > r_max_m) {
                return;
            }
            amrex::Real const volume = cell_volume_rz(geom, i, j);
            amrex::Real const sigma_value = amrex::max(sigma_arr(i, j, k), amrex::Real(0.0));
            amrex::Real const ez_value = ez_arr(i, j, k);
            metrics.mean_sigma_abs_e_A_per_m2 += sigma_value * std::abs(ez_value) * volume;
            metrics.mean_sigma_ez_A_per_m2 += sigma_value * ez_value * volume;
            metrics.volume_m3 += volume;
            amrex::Real const w = sigma_value * std::abs(ez_value) * volume;
            metrics.sigma_e_weight += w;
            metrics.sigma_e_r2 += w * r * r;
            metrics.sigma_e_z += w * z;
            metrics.sigma_e_z2 += w * z * z;
        });
    }
    // batched_reductions_2026_07: one array allreduce for the seven sums.
    {
        amrex::Real sums[7] = {
            metrics.mean_sigma_abs_e_A_per_m2,
            metrics.mean_sigma_ez_A_per_m2,
            metrics.volume_m3,
            metrics.sigma_e_weight,
            metrics.sigma_e_r2,
            metrics.sigma_e_z,
            metrics.sigma_e_z2};
        amrex::ParallelDescriptor::ReduceRealSum(sums, 7);
        metrics.mean_sigma_abs_e_A_per_m2 = sums[0];
        metrics.mean_sigma_ez_A_per_m2 = sums[1];
        metrics.volume_m3 = sums[2];
        metrics.sigma_e_weight = sums[3];
        metrics.sigma_e_r2 = sums[4];
        metrics.sigma_e_z = sums[5];
        metrics.sigma_e_z2 = sums[6];
    }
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
            -metrics.mean_sigma_abs_e_A_per_m2 / static_cast<amrex::Real>(eps0);
        if (z_length > amrex::Real(0.0)) {
            metrics.current_proxy_A =
                metrics.mean_sigma_ez_A_per_m2 * metrics.volume_m3 / z_length;
        }
    }
    return metrics;
}

// staggering_aware_handoff (EM/fluid review 2026-07): the WarpX RZ fields are
// nodal (rho, phi) or Yee-staggered (Er, Ez) while the RREA solver works on a
// cell-centered interpretation of the same index grid (index (i,j) treated as
// the cell center ((i+0.5)dr, (j+0.5)dz)).  The old index-wise copy_clamped
// therefore displaced the PIC charge by (+dr/2, +dz/2) -- radially
// over-weighting a compact on-axis column by ~(1+dr/R)^2 -- and handed the
// solved fields back shifted by another half cell.  The shared handoff helper
// replaces it with second-order interpolation keyed off each native component's
// ixType(), so no staggering is hardcoded:
//  - cell -> native: for every dim where the native field is NODE-centered,
//    the node value is the average of the two bracketing cells (i-1, i),
//    wrapped at periodic seams and clamped one-sided only at physical edges.
// Cross-box neighbors come from a one-ghost FillBoundary'd copy.  The two
// MultiFabs share the underlying box layout and distribution map
// (BuildBindings creates the adapters on rho's BoxArray), so indexing the
// source with the destination's MFIter is valid -- the same contract the old
// copy_clamped relied on.

std::uint64_t fnv1a_update(std::uint64_t hash, std::uint64_t value)
{
    constexpr std::uint64_t prime = 1099511628211ULL;
    for (int byte = 0; byte < 8; ++byte) {
        hash ^= (value >> (8 * byte)) & 0xffU;
        hash *= prime;
    }
    return hash;
}

std::uint64_t hash_box_array(amrex::BoxArray const& ba)
{
    std::uint64_t hash = 1469598103934665603ULL;
    hash = fnv1a_update(hash, static_cast<std::uint64_t>(ba.size()));
    for (int ibox = 0; ibox < static_cast<int>(ba.size()); ++ibox) {
        amrex::Box const& box = ba[ibox];
        for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
            hash = fnv1a_update(hash, static_cast<std::uint64_t>(box.smallEnd(idim)));
            hash = fnv1a_update(hash, static_cast<std::uint64_t>(box.bigEnd(idim)));
            hash = fnv1a_update(hash, static_cast<std::uint64_t>(box.type(idim)));
        }
    }
    return hash;
}

std::uint64_t hash_distribution_mapping(amrex::DistributionMapping const& dm)
{
    std::uint64_t hash = 1469598103934665603ULL;
    auto const& pmap = dm.ProcessorMap();
    hash = fnv1a_update(hash, static_cast<std::uint64_t>(pmap.size()));
    for (int proc : pmap) {
        hash = fnv1a_update(hash, static_cast<std::uint64_t>(proc));
    }
    return hash;
}

int local_fab_count(amrex::MultiFab const& mf)
{
    int count = 0;
    for (amrex::MFIter mfi(mf); mfi.isValid(); ++mfi) {
        ++count;
    }
    return count;
}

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

int append_rrea_previous_position_attributes(
    WarpXParticleContainer& species,
    amrex::Vector<amrex::ParticleReal> const& x,
    amrex::Vector<amrex::ParticleReal> const& y,
    amrex::Vector<amrex::ParticleReal> const& z,
    amrex::Vector<amrex::ParticleReal> const& ux,
    amrex::Vector<amrex::ParticleReal> const& uy,
    amrex::Vector<amrex::ParticleReal> const& uz,
    amrex::Vector<amrex::Vector<amrex::ParticleReal>>& attr_real)
{
#if !defined(WARPX_DIM_RZ)
    amrex::ignore_unused(species, x, y, z, ux, uy, uz, attr_real);
    amrex::Abort("RREA previous-position spawn initialization requires WarpX RZ");
    return 0;
#else
    if (!species.HasRealComp("rrea_prev_r")
        || !species.HasRealComp("rrea_prev_z")
        || !species.HasRealComp("rrea_prev_theta")
        || !species.HasRealComp("rrea_prev_ux")
        || !species.HasRealComp("rrea_prev_uy")
        || !species.HasRealComp("rrea_prev_uz")) {
        amrex::Abort(
            "RREA particle creation requires previous position/momentum runtime components");
    }
    int const first = PIdx::nattribs;
    if (species.GetRealCompIndex("rrea_prev_r") != first
        || species.GetRealCompIndex("rrea_prev_z") != first + 1
        || species.GetRealCompIndex("rrea_prev_theta") != first + 2
        || species.GetRealCompIndex("rrea_prev_ux") != first + 3
        || species.GetRealCompIndex("rrea_prev_uy") != first + 4
        || species.GetRealCompIndex("rrea_prev_uz") != first + 5) {
        amrex::Abort(
            "RREA previous position/momentum runtime components must be the first six "
            "runtime real attributes so AddNParticles can initialize them atomically");
    }
    if (x.size() != y.size() || x.size() != z.size() || x.size() != ux.size()
        || x.size() != uy.size() || x.size() != uz.size()) {
        amrex::Abort("RREA previous-state spawn arrays have inconsistent sizes");
    }
    amrex::Vector<amrex::ParticleReal> previous_r(x.size());
    amrex::Vector<amrex::ParticleReal> previous_z(z);
    amrex::Vector<amrex::ParticleReal> previous_theta(x.size());
    for (amrex::Long i = 0; i < x.size(); ++i) {
        previous_r[i] = std::hypot(x[i], y[i]);
        previous_theta[i] = std::atan2(y[i], x[i]);
    }
    attr_real.push_back(std::move(previous_r));
    attr_real.push_back(std::move(previous_z));
    attr_real.push_back(std::move(previous_theta));
    attr_real.push_back(ux);
    attr_real.push_back(uy);
    attr_real.push_back(uz);
    // uninitialized_runtime_attr_fix_2026_07: WarpX's
    // DefaultInitializeRuntimeAttributes fills only QED optical depths and
    // ParmParse user attributes; every other runtime component of an
    // AddNParticles pinned-tile batch is raw PODVector memory.  The RREA
    // validation/trace components (validation RNG keys, logical keys,
    // decision fields) therefore carried recycled-heap garbage on spawned
    // secondaries whenever they were not explicitly supplied — observed as
    // heap-history-dependent "invalid deterministic validation RNG key"
    // aborts.  Zero-fill every remaining registered runtime component so a
    // created particle always carries the documented ordinary-production
    // value (zero); callers that need a specific value overwrite their
    // column before AddNParticles.
    int const total_runtime_real = species.NumRealComps() - PIdx::nattribs;
    for (int extra = 6; extra < total_runtime_real; ++extra) {
        attr_real.push_back(amrex::Vector<amrex::ParticleReal>(
            x.size(), amrex::ParticleReal(0.0)));
    }
    // One built-in attribute (weight) plus every runtime attribute.
    return 1 + total_runtime_real;
#endif
}

void validate_rrea_particle_boundary_contract(WarpX const& warpx)
{
#if !defined(WARPX_DIM_RZ)
    amrex::ignore_unused(warpx);
    amrex::Abort("RREA schema-6 transport boundary contract requires WarpX RZ");
#else
    if (warpx.finestLevel() != 0) {
        amrex::Abort("RREA schema-6 pre-boundary transport is not certified for AMR levels > 0");
    }
    auto const& lo = WarpX::particle_boundary_lo;
    auto const& hi = WarpX::particle_boundary_hi;
    bool const axis_none = lo[0] == ParticleBoundaryType::None;
    amrex::Real const axis_tolerance = amrex::Real(64.0)
        * std::numeric_limits<amrex::Real>::epsilon()
        * amrex::max(amrex::Real(1.0), std::abs(warpx.Geom(0).ProbHi(0)));
    if (std::abs(warpx.Geom(0).ProbLo(0)) > axis_tolerance) {
        amrex::Abort(
            "RREA schema-6 RZ coupling requires geometry.prob_lo[0]=0 so "
            "the low-r field boundary is the physical symmetry axis; annular "
            "or other nonzero-ProbLo(r) domains are not certified");
    }
    bool const radial_certified =
        (axis_none || lo[0] == ParticleBoundaryType::Absorbing)
        && hi[0] == ParticleBoundaryType::Absorbing;
    bool const z_absorbing = lo[1] == ParticleBoundaryType::Absorbing
        && hi[1] == ParticleBoundaryType::Absorbing;
    bool const z_periodic = lo[1] == ParticleBoundaryType::Periodic
        && hi[1] == ParticleBoundaryType::Periodic;
    bool const geometry_z_periodic = warpx.Geom(0).isPeriodic(1);
    if (!radial_certified || (!z_absorbing && !z_periodic)
        || z_periodic != geometry_z_periodic) {
        std::ostringstream message;
        message << "RREA schema-6 transport certifies absorbing radial boundaries "
                   "(plus None at the r=0 axis) and either paired absorbing or paired "
                   "periodic axial boundaries; open, reflecting, thermal, mixed, and "
                   "other boundary modes are unsupported. "
                   "Configured boundary enum values: rlo=" << static_cast<int>(lo[0])
                << " rhi=" << static_cast<int>(hi[0])
                << " zlo=" << static_cast<int>(lo[1])
                << " zhi=" << static_cast<int>(hi[1]);
        amrex::Abort(message.str());
    }
#endif
}

void validate_rrea_field_boundary_contract(WarpX const& warpx)
{
#if !defined(WARPX_DIM_RZ)
    amrex::ignore_unused(warpx);
    amrex::Abort("RREA schema-6 field-boundary contract requires WarpX RZ");
#else
    auto const& lo = WarpX::field_boundary_lo;
    auto const& hi = WarpX::field_boundary_hi;
    bool const radial_axis_pec =
        lo[0] == FieldBoundaryType::None
        && hi[0] == FieldBoundaryType::PEC;
    bool const z_pec = lo[1] == FieldBoundaryType::PEC
        && hi[1] == FieldBoundaryType::PEC;
    bool const z_periodic = lo[1] == FieldBoundaryType::Periodic
        && hi[1] == FieldBoundaryType::Periodic;
    bool const geometry_z_periodic = warpx.Geom(0).isPeriodic(1);
    bool const particle_z_periodic =
        WarpX::particle_boundary_lo[1] == ParticleBoundaryType::Periodic
        && WarpX::particle_boundary_hi[1] == ParticleBoundaryType::Periodic;
    if (!radial_axis_pec || (!z_pec && !z_periodic)
        || z_periodic != geometry_z_periodic
        || z_periodic != particle_z_periodic) {
        std::ostringstream message;
        message
            << "RREA schema-6 electrostatics supports exactly field boundaries "
               "[rlo=None(axis), rhi=PEC] with either [zlo=PEC, zhi=PEC] "
               "or paired axial Periodic boundaries. Field, particle, and "
               "Geometry axial periodicity must agree; PMC, open, PML, "
               "PEC-insulator, damped, mixed, and other field boundaries are "
               "unsupported. Configured field enum values: rlo="
            << static_cast<int>(lo[0])
            << " rhi=" << static_cast<int>(hi[0])
            << " zlo=" << static_cast<int>(lo[1])
            << " zhi=" << static_cast<int>(hi[1]);
        amrex::Abort(message.str());
    }
#endif
}

[[noreturn]] void abort_rrea_external_field(std::string const& key)
{
    amrex::Abort(
        "RREA-managed species forbid native WarpX external E/B field '" + key
        + "'. Remove the external-field setting and express electrostatic "
          "backgrounds through rrea.initial_field_mode / the RREA field profile; "
          "external magnetic fields are not certified. Native external fields "
          "are not included in clipped charged field-work integration or the "
          "enabled-carrier conductivity contract.");
    std::abort();
}

void validate_rrea_external_field_contract(
    std::string const& electron_species,
    std::string const& photon_species,
    std::string const& positron_species)
{
    auto reject_key = [](amrex::ParmParse const& pp, std::string const& prefix,
                         char const* key) {
        if (pp.contains(key)) {
            abort_rrea_external_field(prefix + "." + key);
        }
    };
    auto reject_nondefault_style = [](
                                       amrex::ParmParse const& pp,
                                       std::string const& prefix,
                                       char const* key,
                                       std::initializer_list<char const*> allowed) {
        std::string style;
        pp.query(key, style);
        style = lower_copy(style);
        bool accepted = false;
        for (char const* value : allowed) {
            accepted = accepted || style == value;
        }
        if (!accepted) {
            abort_rrea_external_field(prefix + "." + key + "=" + style);
        }
    };

    amrex::ParmParse const warpx_pp("warpx");
    reject_nondefault_style(
        warpx_pp, "warpx", "E_ext_grid_init_style", {"", "default"});
    reject_nondefault_style(
        warpx_pp, "warpx", "B_ext_grid_init_style", {"", "default"});
    reject_key(warpx_pp, "warpx", "E_external_grid");
    reject_key(warpx_pp, "warpx", "B_external_grid");

    amrex::ParmParse const particles_pp("particles");
    reject_nondefault_style(
        particles_pp, "particles", "E_ext_particle_init_style", {"", "none"});
    reject_nondefault_style(
        particles_pp, "particles", "B_ext_particle_init_style", {"", "none"});
    // WarpX currently reads these constant arrays from the global particles
    // namespace, so reject them in addition to the per-species spellings.
    reject_key(particles_pp, "particles", "E_external_particle");
    reject_key(particles_pp, "particles", "B_external_particle");

    for (std::string const& species : {
             electron_species, photon_species, positron_species}) {
        if (species.empty()) {
            amrex::Abort(
                "RREA external-field validation requires all managed species names");
        }
        amrex::ParmParse const species_pp(species);
        reject_key(species_pp, species, "E_external_particle");
        reject_key(species_pp, species, "B_external_particle");
    }
}

}  // namespace

RreaWarpXCoupling& RreaWarpXCoupling::GetInstance()
{
    static RreaWarpXCoupling coupling;
    return coupling;
}

bool RreaWarpXCoupling::Enabled() const noexcept
{
    return m_enabled;
}

bool RreaWarpXCoupling::ReplacesWarpXPoisson() const noexcept
{
    return m_enabled && m_replace_warpx_poisson;
}

amrex::Real RreaWarpXCoupling::ProfileAltitudeMslAtZ(amrex::Real z_m) const noexcept
{
    return m_profile_altitude_msl_at_z0_m + z_m;
}

amrex::Real RreaWarpXCoupling::TransportReferenceDensityKgM3() const
{
    return m_interaction_tables.ReferenceDensityKgM3();
}

amrex::Real RreaWarpXCoupling::TransportDensityRatioAtZ(amrex::Real z_m) const
{
    // The deck's scalar is already expressed against the table density, so it
    // needs no conversion -- and must not require one, because table-free
    // coupling smokes run in exactly this mode.
    if (!m_transport_density_profile_enabled) {
        return m_transport_density_ratio;
    }
    amrex::Real const reference = TransportReferenceDensityKgM3();
    if (!(reference > amrex::Real(0.0))) {
        amrex::Abort(
            "rrea.air_density_model=altitude_profile supplies absolute density "
            "and cannot be scaled without the manifest reference_density_kg_m3");
    }
    return m_transport_density_profile.Interpolate(ProfileAltitudeMslAtZ(z_m))
        / reference;
}

amrex::Real RreaWarpXCoupling::MobilityDensityRatioAtZ(amrex::Real z_m) const
{
    // A reduced mobility is defined at Loschmidt, so re-express the transport
    // ratio against that instead of the table density.  Without tables there is
    // no reference to re-express against and the scalar ratio is the only
    // density statement the deck makes; that is the table-free smoke path.
    amrex::Real const transport_ratio = TransportDensityRatioAtZ(z_m);
    amrex::Real const reference = TransportReferenceDensityKgM3();
    if (!(reference > amrex::Real(0.0))) {
        return transport_ratio;
    }
    return transport_ratio * reference / kReducedMobilityReferenceDensityKgM3;
}

void RreaWarpXCoupling::ReadParameters()
{
    if (m_parameters_read) {
        return;
    }

    amrex::ParmParse pp("rrea");
    m_enabled = query_bool(pp, "enable", false);
    m_replace_warpx_poisson = query_bool(pp, "replace_warpx_poisson", false);
    if (m_enabled && !m_replace_warpx_poisson) {
        amrex::Abort(
            "RREA schema-6 production coupling requires "
            "rrea.replace_warpx_poisson=1. Disabling replacement leaves "
            "post-push RREA fluid/event sources outside the certified "
            "initialization/evolution contract.");
    }
    m_use_div_j_fallback = query_bool(pp, "use_div_j_fallback", true);
    m_force_field_adapters = query_bool(pp, "force_field_adapters", false);
    m_debug_mpi_trace = query_bool(pp, "debug_mpi_trace", false);
    m_debug_disable_transport = query_bool(pp, "debug_disable_transport", false);
    m_debug_disable_diagnostics = query_bool(pp, "debug_disable_diagnostics", false);
    m_debug_skip_poisson_solve = query_bool(pp, "debug_skip_poisson_solve", false);
    m_debug_disable_field_copyback = query_bool(pp, "debug_disable_field_copyback", false);
    m_debug_disable_checkpoint = query_bool(pp, "debug_disable_checkpoint", false);
    // restart_epoch_2026_08: continuation-epoch escalation.  Off by default
    // because an exact continuation is the contract; the pair exists for the
    // two legitimate breaks -- an engine rebuild and an MPI rank-count change
    // -- and each use must state its reason, which is recorded into the next
    // checkpoint metadata alongside every tolerated deviation.
    m_allow_restart_epoch_change =
        query_bool(pp, "allow_restart_epoch_change", false);
    pp.query("restart_epoch_change_reason", m_restart_epoch_change_reason);
    if (m_allow_restart_epoch_change == m_restart_epoch_change_reason.empty()) {
        amrex::Abort(
            "rrea.allow_restart_epoch_change and rrea.restart_epoch_change_reason "
            "are required together: the escalation must state why this "
            "continuation epoch is allowed to break.");
    }
    m_cloud_current_closure = query_bool(pp, "cloud_current_closure", false);
    pp.query("population_ceiling_policy", m_population_ceiling_policy);
    m_population_ceiling_policy = lower_copy(m_population_ceiling_policy);
    query_real(pp, "low_energy_cutoff_eV", m_low_energy_cutoff_eV);
    m_hard_moller_secondary_threshold_input_set =
        pp.query(
            "hard_moller_secondary_threshold_eV",
            m_hard_moller_secondary_threshold_eV) > 0;
    query_real(pp, "photon_cutoff_eV", m_photon_cutoff_eV);
    pp.query("case_id", m_case_id);
    pp.query("seed_schedule_path", m_seed_schedule_path);
    pp.query("seed_species", m_seed_species_name);
    pp.query("electron_species", m_seed_species_name);
    pp.query("photon_species", m_photon_species_name);
    pp.query("positron_species", m_positron_species_name);
    if (m_enabled) {
        validate_rrea_external_field_contract(
            m_seed_species_name,
            m_photon_species_name,
            m_positron_species_name);
    }
    pp.query("interaction_table_manifest", m_interaction_table_manifest_path);
    pp.query(
        "interaction_table_manifest_sha256",
        m_expected_interaction_table_manifest_sha256);
    pp.query("transport_model", m_transport_model);
    pp.query("output_dir", m_output_dir);
    m_video_diag_enable = query_bool(pp, "video_diag_enable", false);
    pp.query("video_diag_output_dir", m_video_diag_output_dir);
    pp.query("video_diag_frame_schedule_file", m_video_diag_frame_schedule_path);
    pp.query("video_diag_nr", m_video_diag_nr);
    pp.query("video_diag_nz", m_video_diag_nz);
    pp.query("video_diag_r_min_m", m_video_diag_r_min_m);
    pp.query("video_diag_r_max_m", m_video_diag_r_max_m);
    pp.query("video_diag_z_min_m", m_video_diag_z_min_m);
    pp.query("video_diag_z_max_m", m_video_diag_z_max_m);
    pp.query("video_diag_energy_threshold_eV", m_video_diag_energy_threshold_eV);
    amrex::Vector<amrex::Real> cd_plane_z_m;
    bool const cd_planes_set = pp.queryarr("cd_plane_z_m", cd_plane_z_m);
    amrex::Real cd_plane_output_interval_s = amrex::Real(1.0e-8);
    bool const cd_interval_set =
        pp.query("cd_plane_output_interval_s", cd_plane_output_interval_s) > 0;
    bool const cd_core_radius_set =
        pp.query("cd_plane_core_radius_m", m_cd_plane_core_radius_m) > 0;
    if (cd_planes_set && !cd_plane_z_m.empty()) {
        std::vector<amrex::Real> planes(
            cd_plane_z_m.begin(), cd_plane_z_m.end());
        if (!RreaPlaneLocationsAreStrictlyIncreasingFinite(planes)
            || !std::isfinite(static_cast<double>(cd_plane_output_interval_s))
            || !(cd_plane_output_interval_s > amrex::Real(0.0))
            || !std::isfinite(static_cast<double>(m_cd_plane_core_radius_m))
            || !(m_cd_plane_core_radius_m > amrex::Real(0.0))) {
            amrex::Abort(
                "rrea.cd_plane_* requires strictly increasing finite plane z, "
                "a positive finite output interval, and a positive finite core radius");
        }
        m_cd_plane_flux.Configure(
            std::move(planes), cd_plane_output_interval_s);
    } else if (cd_planes_set || cd_interval_set || cd_core_radius_set) {
        amrex::Abort(
            "rrea.cd_plane_output_interval_s/core_radius_m requires a non-empty "
            "rrea.cd_plane_z_m list");
    }
    pp.query("ion_mobility_model", m_ion_mobility_model);
    m_ion_mobility_model = lower_copy(m_ion_mobility_model);
    if (m_ion_mobility_model.empty()) {
        m_ion_mobility_model = "absolute";
    }
    if (m_ion_mobility_model != "absolute"
        && m_ion_mobility_model != "reduced_stp_density_scaled") {
        amrex::Abort(
            "rrea.ion_mobility_model must be 'absolute' or "
            "'reduced_stp_density_scaled'");
    }
    pp.query(
        "positive_ion_reduced_mobility_stp_m2_per_vs",
        m_positive_ion_reduced_mobility_stp_m2_per_vs);
    pp.query(
        "negative_ion_reduced_mobility_stp_m2_per_vs",
        m_negative_ion_reduced_mobility_stp_m2_per_vs);
    pp.query("ion_mobility_density_ratio_floor", m_ion_mobility_density_ratio_floor);
    m_advance_config.fluid.ion_mobility_model = m_ion_mobility_model;
    m_advance_config.fluid.positive_ion_reduced_mobility_stp_m2_per_vs =
        m_positive_ion_reduced_mobility_stp_m2_per_vs;
    m_advance_config.fluid.negative_ion_reduced_mobility_stp_m2_per_vs =
        m_negative_ion_reduced_mobility_stp_m2_per_vs;
    m_advance_config.fluid.ion_mobility_density_ratio_floor =
        m_ion_mobility_density_ratio_floor;
    pp.query("debug_mpi_trace_dir", m_debug_mpi_trace_dir);
    pp.query("diag_interval", m_diag_interval);
    pp.query("mesh_diag_interval", m_mesh_diag_interval);
    pp.query("max_electron_macros", m_max_electron_macros);
    pp.query("max_photon_macros", m_max_photon_macros);
    pp.query("max_positron_macros", m_max_positron_macros);
    pp.query("population_target_electron_macros", m_population_target_electron_macros);
    pp.query("population_target_positron_macros", m_population_target_positron_macros);
    pp.query("population_control_interval", m_population_control_interval);
    query_real(pp, "population_split_min_weight", m_population_split_min_weight);
    if (m_population_ceiling_policy != "strict_abort_v1"
        && m_population_ceiling_policy != "adaptive_resample_v1") {
        amrex::Abort(
            "rrea.population_ceiling_policy must be 'strict_abort_v1' or "
            "'adaptive_resample_v1'");
    }
    if (m_population_ceiling_policy == "adaptive_resample_v1") {
        // adaptive_resample_v1 (2026-07-17, HT form 2026-07-18): step-
        // boundary unbiased resampling — plain Horvitz-Thompson roulette
        // halving rounds (kill p=1/2, survivor weight x2) above 1.25x
        // target, exact macro doubling below
        // 0.5x target (never below population_split_min_weight).  The
        // strict macro ceilings remain fail-closed backstops ABOVE the
        // control band.  Unlike the retired 0e423db roulette this pass acts
        // on the whole committed population at a step boundary (channel-
        // uniform), draws from a rank-order-invariant counter RNG, and has
        // no survival-probability floor pinning the count at a ceiling.
        if (m_population_target_electron_macros <= 0
            && m_population_target_positron_macros <= 0) {
            amrex::Abort(
                "rrea.population_ceiling_policy=adaptive_resample_v1 requires "
                "a positive electron or positron population target");
        }
        if (m_population_control_interval <= 0) {
            amrex::Abort("rrea.population_control_interval must be positive");
        }
        if (m_population_split_min_weight < amrex::Real(0.0)) {
            amrex::Abort(
                "rrea.population_split_min_weight must be zero (splitting "
                "disabled) or positive");
        }
        auto require_band_below_ceiling = [](long target, long ceiling,
                                             char const* what) {
            if (target > 0 && ceiling > 0 && 2 * target > ceiling) {
                amrex::Abort(std::string(
                    "adaptive_resample_v1: the strict ceiling for ")
                    + what
                    + " must leave headroom above the control band "
                      "(require max >= 2*target)");
            }
        };
        require_band_below_ceiling(
            m_population_target_electron_macros, m_max_electron_macros,
            "electrons");
        require_band_below_ceiling(
            m_population_target_positron_macros, m_max_positron_macros,
            "positrons");
    } else if (m_population_target_electron_macros > 0
               || m_population_target_positron_macros > 0) {
        amrex::Abort(
            "rrea.population_target_*_macros requires "
            "rrea.population_ceiling_policy=adaptive_resample_v1");
    }
    if (m_max_electron_macros < 0 || m_max_photon_macros < 0
        || m_max_positron_macros < 0) {
        amrex::Abort("RREA macro ceilings must be zero (disabled) or positive");
    }
    if (m_cloud_current_closure) {
        amrex::Abort(
            "rrea.cloud_current_closure was retired because it did not persist "
            "a corresponding charge state; use the self-consistent PIC/fluid "
            "current model");
    }
    if (m_debug_mpi_trace && m_debug_mpi_trace_dir.empty()) {
        m_debug_mpi_trace_dir = join_path(m_output_dir, "mpi_trace");
    }
    if (m_video_diag_enable) {
        if (m_video_diag_output_dir.empty()) {
            m_video_diag_output_dir = join_path(m_output_dir, "rrea_video");
        }
        if (m_video_diag_frame_schedule_path.empty()) {
            amrex::Abort(
                "rrea.video_diag_enable=1 requires rrea.video_diag_frame_schedule_file");
        }
        if (m_video_diag_nr <= 0 || m_video_diag_nz <= 0) {
            amrex::Abort("rrea.video_diag_nr and rrea.video_diag_nz must be positive");
        }
        if (std::isfinite(static_cast<double>(m_video_diag_r_min_m))
            && std::isfinite(static_cast<double>(m_video_diag_r_max_m))
            && m_video_diag_r_max_m <= m_video_diag_r_min_m) {
            amrex::Abort("rrea.video_diag_r_max_m must exceed rrea.video_diag_r_min_m");
        }
        if (std::isfinite(static_cast<double>(m_video_diag_z_min_m))
            && std::isfinite(static_cast<double>(m_video_diag_z_max_m))
            && m_video_diag_z_max_m <= m_video_diag_z_min_m) {
            amrex::Abort("rrea.video_diag_z_max_m must exceed rrea.video_diag_z_min_m");
        }
        if (m_video_diag_energy_threshold_eV <= amrex::Real(0.0)) {
            amrex::Abort("rrea.video_diag_energy_threshold_eV must be positive");
        }
        LoadVideoFrameSchedule();
    }

    if (m_seed_schedule_path.empty()) {
        amrex::ParmParse pp_electrons("rrea_electrons");
        pp_electrons.query("source_schedule_file", m_seed_schedule_path);
        pp_electrons.query("source_schedule_case_id", m_case_id);
    }

    std::string method = "implicit_conductivity_poisson";
    pp.query("field_update_method", method);
    if (m_enabled && method != "implicit_conductivity_poisson") {
        amrex::Abort("rrea.field_update_method must be implicit_conductivity_poisson");
    }

    pp.query("fluid_attachment_frequency_s", m_advance_config.fluid.attachment_frequency_s);
    // density_scaled_fluid_coefficients (EM/fluid review 2026-07):
    // nu(rho) = attachment_nu2_stp_s*rho + attachment_nu3_stp_s*rho^2 when
    // fluid_attachment_model = density_scaled; the default "constant" keeps
    // the legacy attachment_frequency_s bit-exactly.
    pp.query("fluid_attachment_model", m_advance_config.fluid.attachment_model);
    m_advance_config.fluid.attachment_model =
        lower_copy(m_advance_config.fluid.attachment_model);
    if (m_advance_config.fluid.attachment_model.empty()) {
        m_advance_config.fluid.attachment_model = "constant";
    }
    if (m_advance_config.fluid.attachment_model != "constant"
        && m_advance_config.fluid.attachment_model != "density_scaled"
        && m_advance_config.fluid.attachment_model != "en_table_attachment_v1") {
        amrex::Abort(
            "rrea.fluid_attachment_model must be 'constant', 'density_scaled',"
            " or 'en_table_attachment_v1'");
    }
    pp.query("attachment_nu2_stp_s", m_advance_config.fluid.attachment_nu2_stp_s);
    pp.query("attachment_nu3_stp_s", m_advance_config.fluid.attachment_nu3_stp_s);
    // Fail-closed scientific defaults: the scalar pair defaults to NaN and is
    // validated only for the model that consumes it, so a density_scaled deck
    // must state both while the constant and en_table models never silently
    // read a stale historical value.
    if (m_advance_config.fluid.attachment_model == "density_scaled"
        && (!std::isfinite(m_advance_config.fluid.attachment_nu2_stp_s)
            || !std::isfinite(m_advance_config.fluid.attachment_nu3_stp_s)
            || m_advance_config.fluid.attachment_nu2_stp_s < 0.0
            || m_advance_config.fluid.attachment_nu3_stp_s < 0.0)) {
        amrex::Abort(
            "rrea.fluid_attachment_model=density_scaled requires finite "
            "non-negative rrea.attachment_nu2_stp_s / attachment_nu3_stp_s");
    }
    pp.query("fluid_recombination_coefficient_m3_s", m_advance_config.fluid.recombination_coefficient_m3_per_s);
    pp.query("recombination_coefficient_m3_per_s", m_advance_config.fluid.recombination_coefficient_m3_per_s);
    pp.query("electron_mobility_m2_V_s", m_advance_config.fluid.electron_mobility_m2_per_vs);
    pp.query("electron_mobility_m2_per_vs", m_advance_config.fluid.electron_mobility_m2_per_vs);
    pp.query("positive_ion_mobility_m2_V_s", m_advance_config.fluid.positive_ion_mobility_m2_per_vs);
    pp.query("positive_ion_mobility_m2_per_vs", m_advance_config.fluid.positive_ion_mobility_m2_per_vs);
    pp.query("negative_ion_mobility_m2_V_s", m_advance_config.fluid.negative_ion_mobility_m2_per_vs);
    pp.query("negative_ion_mobility_m2_per_vs", m_advance_config.fluid.negative_ion_mobility_m2_per_vs);
    m_advance_config.fluid.ion_drift_enable = query_bool(pp, "ion_drift_enable", false);
    // conduction_charge_persistence_fix: electron drift persists the
    // conduction (screening) charge and defaults ON; disabling it restores
    // the legacy memoryless field response and is for diagnostics only.
    m_advance_config.fluid.electron_drift_enable = query_bool(
        pp,
        "electron_drift_enable",
        m_advance_config.fluid.electron_drift_enable);
    pp.query("electron_mobility_model", m_advance_config.fluid.electron_mobility_model);
    m_advance_config.fluid.electron_mobility_model =
        lower_copy(m_advance_config.fluid.electron_mobility_model);
    if (m_advance_config.fluid.electron_mobility_model != "absolute"
        && m_advance_config.fluid.electron_mobility_model
            != "reduced_stp_density_scaled"
        && m_advance_config.fluid.electron_mobility_model
            != "en_table_flux_v1") {
        amrex::Abort(
            "rrea.electron_mobility_model must be 'absolute', "
            "'reduced_stp_density_scaled', or 'en_table_flux_v1'");
    }
    pp.query(
        "electron_reduced_mobility_stp_m2_per_vs",
        m_advance_config.fluid.electron_reduced_mobility_stp_m2_per_vs);
    // en_table closure bundle binding: required (and digest-verified at load)
    // exactly when an en_table_* fluid model is selected; a supplied bundle
    // without a table model is a configuration error, never a silent no-op.
    pp.query("electron_closure_manifest", m_electron_closure_manifest_path);
    pp.query(
        "electron_closure_manifest_sha256",
        m_expected_electron_closure_manifest_sha256);
    {
        bool const table_fluid_model =
            m_advance_config.fluid.electron_mobility_model
                == "en_table_flux_v1"
            || m_advance_config.fluid.attachment_model
                == "en_table_attachment_v1";
        if (table_fluid_model) {
            if (m_electron_closure_manifest_path.empty()
                || m_expected_electron_closure_manifest_sha256.empty()) {
                amrex::Abort(
                    "en_table_* fluid models require both "
                    "rrea.electron_closure_manifest and "
                    "rrea.electron_closure_manifest_sha256");
            }
            try {
                m_electron_closure = LowEnergyElectronClosure::Load(
                    m_electron_closure_manifest_path,
                    m_expected_electron_closure_manifest_sha256);
            } catch (std::exception const& exc) {
                amrex::Abort(
                    std::string("electron closure bundle rejected: ")
                    + exc.what());
            }
            m_advance_config.electron_closure = &m_electron_closure;
        } else if (!m_electron_closure_manifest_path.empty()
                   || !m_expected_electron_closure_manifest_sha256.empty()) {
            amrex::Abort(
                "rrea.electron_closure_manifest* supplied but no en_table "
                "fluid model is selected");
        }
    }
    auto const finite_nonnegative = [](amrex::Real value) {
        return std::isfinite(static_cast<double>(value))
            && value >= amrex::Real(0.0);
    };
    if (!finite_nonnegative(m_positive_ion_reduced_mobility_stp_m2_per_vs)
        || !finite_nonnegative(m_negative_ion_reduced_mobility_stp_m2_per_vs)
        || !finite_nonnegative(
            m_advance_config.fluid.positive_ion_mobility_m2_per_vs)
        || !finite_nonnegative(
            m_advance_config.fluid.negative_ion_mobility_m2_per_vs)
        || !std::isfinite(
            static_cast<double>(m_ion_mobility_density_ratio_floor))) {
        amrex::Abort(
            "rrea inactive ion mobilities must be finite/non-negative");
    }
    if (m_advance_config.fluid.ion_drift_enable) {
        if (m_ion_mobility_model == "reduced_stp_density_scaled") {
            if (!(m_positive_ion_reduced_mobility_stp_m2_per_vs
                    > amrex::Real(0.0))
                || !(m_negative_ion_reduced_mobility_stp_m2_per_vs
                    > amrex::Real(0.0))
                || !(m_ion_mobility_density_ratio_floor
                    > amrex::Real(0.0))) {
                amrex::Abort(
                    "rrea active density-scaled ion drift requires positive "
                    "reduced mobilities and density-ratio floor");
            }
        } else if (!(m_advance_config.fluid.positive_ion_mobility_m2_per_vs
                         > amrex::Real(0.0))
            || !(m_advance_config.fluid.negative_ion_mobility_m2_per_vs
                         > amrex::Real(0.0))) {
            amrex::Abort(
                "rrea active absolute ion drift requires positive ion mobilities");
        }
    }
    pp.query("ion_drift_cfl", m_advance_config.fluid.ion_drift_cfl);
    if (m_advance_config.fluid.ion_drift_cfl <= amrex::Real(0.0)
        || m_advance_config.fluid.ion_drift_cfl > amrex::Real(1.0)) {
        amrex::Abort("rrea.ion_drift_cfl must be in (0, 1]");
    }
    pp.query("poisson_relative_tolerance", m_advance_config.poisson.relative_tolerance);
    pp.query("poisson_absolute_tolerance", m_advance_config.poisson.absolute_tolerance);
    pp.query(
        "poisson_static_relative_tolerance",
        m_advance_config.poisson.static_relative_tolerance);
    pp.query(
        "poisson_static_absolute_tolerance",
        m_advance_config.poisson.static_absolute_tolerance);
    pp.query("poisson_max_iter", m_advance_config.poisson.max_mg_iterations);
    pp.query("poisson_max_mg_iterations", m_advance_config.poisson.max_mg_iterations);
    // poisson_solver_reuse_2026_07: optional MLMG bottom-solver knobs for
    // sensitivity studies; the defaults leave AMReX behavior untouched.
    pp.query("poisson_verbose", m_advance_config.poisson.verbose);
    pp.query("poisson_bottom_solver", m_advance_config.poisson.bottom_solver);
    pp.query("poisson_max_bottom_iterations", m_advance_config.poisson.max_bottom_iterations);
    pp.query("poisson_bottom_relative_tolerance", m_advance_config.poisson.bottom_relative_tolerance);
    pp.query("poisson_bottom_verbose", m_advance_config.poisson.bottom_verbose);
    // thread_transport_2026_07: OpenMP thread count for the transport particle
    // loops only (0 = follow the global OpenMP setting).  Bitwise-identical
    // results for any value thanks to the per-chunk side-effect replay.
    pp.query("transport_omp_threads", m_transport_omp_threads);
    if (m_transport_omp_threads < 0) {
        amrex::Abort("rrea.transport_omp_threads must be >= 0");
    }
    // thread_transport_2026_07: same idea for the ion-drift finite-volume
    // substep (tile-disjoint stencil writes, no reductions -> bitwise-safe).
    pp.query("fluid_omp_threads", m_advance_config.fluid.omp_threads);
    if (m_advance_config.fluid.omp_threads < 0) {
        amrex::Abort("rrea.fluid_omp_threads must be >= 0");
    }
    pp.query("initial_field_mode", m_initial_field_mode);
    m_initial_field_mode = lower_copy(m_initial_field_mode);
    if (m_initial_field_mode.empty()) {
        m_initial_field_mode = "constant";
    }
    if (m_initial_field_mode != "constant" && m_initial_field_mode != "altitude_profile") {
        amrex::Abort("rrea.initial_field_mode must be 'constant' or 'altitude_profile'");
    }
    // Explicit field-model identity (QE model-scope containment 2026-08).
    // The name is part of the canonical physics configuration, so cross-mode
    // restart fails closed on the strict byte match.  Only the existing
    // conductivity-Poisson model is accepted: 'maxwell_rz_yee_material_coupled'
    // is the reserved name for the finite-speed branch and is rejected until
    // that implementation exists and passes its promotion gates.
    pp.query("field_model", m_field_model);
    m_field_model = lower_copy(m_field_model);
    if (m_field_model.empty()) {
        m_field_model = "quasi_electrostatic_conductivity_poisson";
    }
    if (m_field_model != "quasi_electrostatic_conductivity_poisson") {
        amrex::Abort(
            "rrea.field_model '" + m_field_model
            + "' is not implemented; the only supported value is "
              "'quasi_electrostatic_conductivity_poisson' "
              "('maxwell_rz_yee_material_coupled' is reserved for the "
              "unimplemented finite-speed field branch)");
    }
    pp.query("acceleration_field_V_m", m_advance_config.field_initializer.ez_acceleration_v_per_m);
    pp.query("acceleration_field_v_per_m", m_advance_config.field_initializer.ez_acceleration_v_per_m);
    amrex::Real profile_e0_peak_v_per_m =
        std::abs(m_advance_config.field_initializer.ez_acceleration_v_per_m);
    int profile_e0_key_count = 0;
    profile_e0_key_count += pp.query("profile_e0_peak_V_m", profile_e0_peak_v_per_m);
    profile_e0_key_count += pp.query("profile_e0_peak_v_per_m", profile_e0_peak_v_per_m);
    if (profile_e0_key_count > 0) {
        m_advance_config.field_initializer.ez_acceleration_v_per_m =
            -std::abs(profile_e0_peak_v_per_m);
    }
    pp.query("acceleration_z_max_m", m_advance_config.field_initializer.acceleration_z_max_m);
    pp.query("profile_altitude_msl_at_z0_m", m_profile_altitude_msl_at_z0_m);
    m_advance_config.field_initializer.profile_altitude_msl_at_z0_m =
        m_profile_altitude_msl_at_z0_m;
    pp.query(
        "profile_phi_integration_step_m",
        m_advance_config.field_initializer.profile_phi_integration_step_m);
    pp.query(
        "field_taper_r_start_m",
        m_advance_config.field_initializer.taper_r_start_m);
    pp.query(
        "field_taper_r_end_m",
        m_advance_config.field_initializer.taper_r_end_m);
    {
        auto const& field = m_advance_config.field_initializer;
        bool const taper_configured =
            field.taper_r_start_m >= 0.0 || field.taper_r_end_m >= 0.0;
        if (taper_configured && !field.TaperActive()) {
            amrex::Abort(
                "rrea.field_taper requires 0 <= field_taper_r_start_m < "
                "field_taper_r_end_m (set both, or neither)");
        }
    }
    pp.query("field_profile_path", m_field_profile_path);
    std::string field_profile_altitude_column = "altitude_km_MSL";
    std::string field_profile_value_column = "minus_Ez_kV_per_m";
    pp.query("field_profile_altitude_column", field_profile_altitude_column);
    pp.query("field_profile_value_column", field_profile_value_column);
    bool const field_profile_path_provided = !m_field_profile_path.empty();
    if (field_profile_path_provided && m_initial_field_mode != "altitude_profile") {
        amrex::Abort(
            "rrea.field_profile_path requires rrea.initial_field_mode=altitude_profile");
    }
    if (m_initial_field_mode == "altitude_profile") {
        if (m_field_profile_path.empty()) {
            amrex::Abort("rrea.initial_field_mode=altitude_profile requires rrea.field_profile_path");
        }
        if (std::abs(m_advance_config.field_initializer.ez_acceleration_v_per_m)
            <= amrex::Real(0.0)) {
            amrex::Abort("rrea.profile_e0_peak_v_per_m must be non-zero for altitude_profile");
        }
        m_advance_config.field_initializer.use_altitude_profile = true;
        m_advance_config.field_initializer.ez_altitude_profile.LoadCsv(
            m_field_profile_path,
            field_profile_altitude_column,
            field_profile_value_column,
            amrex::Real(1000.0),
            amrex::Real(1000.0));
    }
    pp.query("profile_active_z_min_m", m_profile_active_z_min_m);
    pp.query("profile_active_z_max_m", m_profile_active_z_max_m);
    pp.query("profile_injection_z_min_m", m_profile_injection_z_min_m);
    pp.query("profile_injection_z_max_m", m_profile_injection_z_max_m);
    auto const validate_optional_z_band =
        [](char const* name, amrex::Real z_min, amrex::Real z_max) {
            bool const min_set = std::isfinite(static_cast<double>(z_min));
            bool const max_set = std::isfinite(static_cast<double>(z_max));
            if (min_set != max_set) {
                amrex::Abort(std::string("rrea.") + name + " requires both z_min_m and z_max_m");
            }
            if (min_set && z_max <= z_min) {
                amrex::Abort(std::string("rrea.") + name + " requires z_max_m > z_min_m");
            }
        };
    validate_optional_z_band(
        "profile_active",
        m_profile_active_z_min_m,
        m_profile_active_z_max_m);
    validate_optional_z_band(
        "profile_injection",
        m_profile_injection_z_min_m,
        m_profile_injection_z_max_m);

    m_air_config.low_energy_cutoff_eV = m_low_energy_cutoff_eV;
    m_air_config.photon_cutoff_eV = m_photon_cutoff_eV;
    m_air_config.debug_fixed_ionization_source =
        query_bool(pp, "debug_fixed_ionization_source", false);
    pp.query("fixed_ionization_source_weight", m_air_config.fixed_ionization_source_weight);
    pp.query("fixed_ionization_secondary_eV", m_air_config.fixed_ionization_secondary_eV);
    pp.query("fixed_ionization_loss_eV", m_air_config.fixed_ionization_loss_eV);

    long long parsed_seed = static_cast<long long>(m_rng_seed);
    pp.query("rng_seed", parsed_seed);
    m_rng_seed = static_cast<std::uint64_t>(std::max(parsed_seed, 0LL));
    m_rng_scheme = RreaRng::Scheme();
    std::string air_density_model = "constant_altitude";
    pp.query("air_density_model", air_density_model);
    air_density_model = lower_copy(air_density_model);
    if (air_density_model.empty()) {
        air_density_model = "constant_altitude";
    }
    if (air_density_model != "constant_altitude" && air_density_model != "altitude_profile") {
        amrex::Abort("rrea.air_density_model must be 'constant_altitude' or 'altitude_profile'");
    }
    pp.query("transport_density_ratio", m_transport_density_ratio);
    if (m_transport_density_ratio <= amrex::Real(0.0)) {
        amrex::Abort("rrea.transport_density_ratio must be positive");
    }
    m_advance_config.fluid.transport_density_ratio = m_transport_density_ratio;
    pp.query("density_profile_path", m_density_profile_path);
    pp.query("transport_density_profile_path", m_density_profile_path);
    if (!m_density_profile_path.empty() && air_density_model != "altitude_profile") {
        amrex::Abort(
            "rrea.density_profile_path requires rrea.air_density_model=altitude_profile");
    }
    std::string density_profile_altitude_column = "altitude_km_MSL";
    // Absolute density, not either of the CSV's pre-divided ratio columns:
    // those are 1.0 at the sounding's own warm surface row, which is not a
    // physical reference for anything.
    std::string density_profile_value_column = "mass_density_g_cm3";
    pp.query("density_profile_altitude_column", density_profile_altitude_column);
    pp.query("density_profile_value_column", density_profile_value_column);
    m_transport_density_profile_enabled = air_density_model == "altitude_profile";
    if (m_transport_density_profile_enabled) {
        if (m_density_profile_path.empty()) {
            amrex::Abort("rrea.air_density_model=altitude_profile requires rrea.density_profile_path");
        }
        m_transport_density_profile.LoadCsv(
            m_density_profile_path,
            density_profile_altitude_column,
            density_profile_value_column,
            amrex::Real(1000.0),
            // g/cm^3 -> kg/m^3.  The manifest reference density is not yet
            // available here (tables load later), which is exactly why the
            // profile stores absolute density and each consumer divides.
            amrex::Real(1000.0),
            /*require_positive=*/true);
    }
    m_air_config.particle_interaction.rng_seed = m_rng_seed;
    m_air_config.particle_interaction.density_ratio = m_transport_density_ratio;
    pp.query(
        "transport_max_optical_depth_per_substep",
        m_air_config.particle_interaction.max_optical_depth_per_substep);
    long long max_subcycles =
        static_cast<long long>(m_air_config.particle_interaction.max_subcycles);
    pp.query("transport_max_subcycles", max_subcycles);
    if (max_subcycles <= 0) {
        amrex::Abort(
            "rrea.transport_max_subcycles must be a positive integer; zero and "
            "negative values are invalid and are not coerced");
    }
    m_air_config.particle_interaction.max_subcycles =
        static_cast<std::uint64_t>(max_subcycles);
    // dt_fix_2026_07: the substep-interleaved engine, the field-magnitude
    // demotion gate, and the newborn residual advance are UNCONDITIONAL.
    // The short-lived legacy/attribution toggles were removed 2026-07-22
    // (user decision: the legacy physics was wrong, no runtime mode for it);
    // fail closed if a deck still carries one.
    for (char const* retired : {
             "transport_charged_sequencing",
             "transport_demotion_gate",
             "transport_newborn_residual_advance"}) {
        if (pp.contains(retired)) {
            amrex::Abort(
                std::string("rrea.") + retired
                + " is retired: the dt_fix_2026_07 substep engine, "
                  "field-magnitude demotion gate, and newborn residual "
                  "advance are unconditional. Remove the input.");
        }
    }
    pp.query(
        "transport_max_gs_collisions_per_substep",
        m_air_config.particle_interaction.transport_max_gs_collisions_per_substep);
    pp.query(
        "transport_gs_total_collision_cap",
        m_air_config.particle_interaction.transport_gs_total_collision_cap);
    pp.query(
        "transport_max_field_impulse_fraction",
        m_air_config.particle_interaction.transport_max_field_impulse_fraction);
    pp.query(
        "transport_field_impulse_floor_eV",
        m_air_config.particle_interaction.transport_field_impulse_floor_eV);
    auto const require_positive_finite = [](amrex::Real value, char const* name) {
        if (!std::isfinite(static_cast<double>(value))
            || value <= amrex::Real(0.0)) {
            amrex::Abort(
                std::string("rrea.") + name + " must be finite and positive");
        }
    };
    require_positive_finite(
        m_air_config.particle_interaction.transport_max_gs_collisions_per_substep,
        "transport_max_gs_collisions_per_substep");
    require_positive_finite(
        m_air_config.particle_interaction.transport_gs_total_collision_cap,
        "transport_gs_total_collision_cap");
    require_positive_finite(
        m_air_config.particle_interaction.transport_max_field_impulse_fraction,
        "transport_max_field_impulse_fraction");
    require_positive_finite(
        m_air_config.particle_interaction.transport_field_impulse_floor_eV,
        "transport_field_impulse_floor_eV");
    if (m_air_config.particle_interaction.transport_gs_total_collision_cap
        > amrex::Real(1.0e6)) {
        amrex::Abort(
            "rrea.transport_gs_total_collision_cap above 1e6 is not "
            "meaningful (the GS sampler is isotropic long before that) and "
            "risks integer overflow in the substep drivers");
    }
    if (m_air_config.particle_interaction.max_subcycles > 16383U) {
        // The repeated-hazard RNG layout gives the transport segment 14 bits.
        // Event ordinals and transient lineages have their own checked fields
        // and reject the still-uncommitted transaction if they overflow.
        // Production decks run 8192; fail closed at input parsing instead of
        // reaching an unrepresentable late segment.
        amrex::Abort(
            "rrea.transport_max_subcycles > 16383 is incompatible with the "
            "newborn residual-advance RNG packing (14-bit fields)");
    }
    if (pp.contains("transport_table_energy_guard_fraction")) {
        amrex::Abort(
            "rrea.transport_table_energy_guard_fraction is retired: it was an "
            "arbitrary dead input. Remove it; schema-6 uses the exact inclusive "
            "certified table ranges.");
    }
    for (char const* retired_name : {
             "photon_feedback",
             "enable_positron_transport",
             "debug_disable_photon_feedback",
             "debug_photon_feedback_rate_scale",
             "debug_bremsstrahlung_rate_scale",
             "debug_compton_channel_scale",
             "debug_photoelectric_channel_scale",
             "debug_pair_channel_scale",
             "debug_positron_bremsstrahlung_rate_scale"}) {
        if (pp.contains(retired_name)) {
            amrex::Abort(
                std::string("rrea.") + retired_name
                + " is retired; photon feedback and positron transport are "
                  "physical and unconditional. They cannot be turned off, and "
                  "a deck that appears to do so is rejected rather than "
                  "silently ignored.");
        }
    }
    m_air_config.particle_interaction.debug_disable_hard_moller_secondaries =
        query_bool(pp, "debug_disable_hard_moller_secondaries", false);
    m_air_config.particle_interaction.strict_transport_guards =
        query_bool(pp, "transport_strict_guards", true);
    if (m_enabled && !RreaTransportSubcycleControlsValid(
            m_air_config.particle_interaction,
            /*require_strict_guards=*/true)) {
        amrex::Abort(
            "Schema-6 production transport requires "
            "rrea.transport_strict_guards=1, a finite positive "
            "rrea.transport_max_optical_depth_per_substep, and a positive "
            "rrea.transport_max_subcycles");
    }

    // A production physics epoch may not use validation shortcuts to bypass
    // the schema-6 manifest/model authority or the coupled EM contract.  The
    // separate validation model is retained for static/fixed-source fixtures
    // that never claim production transport.
    if (m_enabled) {
        bool const production_model =
            m_transport_model == kProductionTransportModel;
        bool const validation_model =
            m_transport_model == kValidationTransportModel;
        if (!production_model && !validation_model) {
            amrex::Abort(
                "Enabled schema-6 RREA requires rrea.transport_model="
                "rrea_mc_pic_v6_geant4_10_7_4p04, or the explicitly "
                "non-production rrea_schema6_validation_debug fixture model.");
        }
        if (production_model) {
            if (m_interaction_table_manifest_path.empty()
                || !is_sha256_hex(
                    m_expected_interaction_table_manifest_sha256)) {
                amrex::Abort(
                    "Schema-6 production requires an interaction-table manifest "
                    "and exact 64-hex manifest SHA before any state mutation.");
            }
            if (m_debug_disable_transport
                || m_debug_skip_poisson_solve
                || m_debug_disable_field_copyback
                || m_air_config.debug_fixed_ionization_source) {
                amrex::Abort(
                    "Schema-6 production transport forbids "
                    "rrea.debug_disable_transport, "
                    "rrea.debug_skip_poisson_solve, "
                    "rrea.debug_disable_field_copyback, and "
                    "rrea.debug_fixed_ionization_source. Use "
                    "rrea_schema6_validation_debug for non-production fixtures.");
            }
            bool const sensitivity_study =
                rrea::DebugTransportSensitivityOptions().enable;
            if (m_air_config.particle_interaction.debug_disable_hard_moller_secondaries
                && !sensitivity_study) {
                amrex::Abort(
                    "Schema-6 production permits "
                    "rrea.debug_disable_hard_moller_secondaries=1 only when "
                    "rrea.debug_transport_sensitivity_enable=1 records an "
                    "explicitly labeled sensitivity study.");
            }
        }
    }

    m_parameters_read = true;
}

void RreaWarpXCoupling::InitFromWarpX(WarpX& warpx)
{
    ReadParameters();
    if (!m_enabled || m_initialized) {
        return;
    }

    if (m_replace_warpx_poisson && warpx.DoFluidSpecies()) {
        amrex::Abort(
            "RREA Poisson replacement does not support native WarpX fluid species");
    }

    // Boundary semantics affect clipping, the cell-centered Poisson operator,
    // and field copyback.  Reject unsupported combinations before loading
    // tables, allocating coupled state, mutating fields, or consuming RNG.
    validate_rrea_particle_boundary_contract(warpx);
    validate_rrea_field_boundary_contract(warpx);

    // Event-source deposition is intentionally the exact cell-centered
    // WarpX order-1 RZ stencil.  A different particle shape would make the
    // kinetic charge and low-energy reaction sources discretely inconsistent,
    // so fail closed even if a non-canonical launcher bypasses Python's
    // protected-override checks.
    if (WarpX::nox != 1 || WarpX::noz != 1) {
        amrex::Abort(
            "RREA coupled transport requires algo.particle_shape=1 so event "
            "sources match WarpX cell-centered charge deposition exactly");
    }

    // Validate the effective WarpX identities before table loading, coupled
    // state allocation, or RNG use.  A species name alone is insufficient:
    // user mass/charge overrides would otherwise silently change the pusher,
    // field work, charge deposition, and conservation bookkeeping.
    validate_rrea_managed_species(
        warpx,
        m_seed_species_name,
        m_photon_species_name,
        m_positron_species_name);
    validate_rrea_warpx_mode_contract(
        warpx,
        m_seed_species_name,
        m_photon_species_name,
        m_positron_species_name);
    validate_rrea_native_diag_current_deposit_contract(warpx);

    // Validate the production model, approved manifest SHA, every deployed
    // table/artifact hash, and certified cutoff contract before allocating or
    // mutating any coupled field/fluid/event state.  This path consumes no RNG.
    LoadInteractionTables();
    LoadSeedSchedule();
    ValidateSeedSchedule(warpx);
    BuildBindings(warpx);

    amrex::Vector<RreaEventAccumulatorLevelBinding> event_bindings;
    event_bindings.reserve(m_level_bindings.size());
    for (auto const& binding : m_level_bindings) {
        event_bindings.push_back(RreaEventAccumulatorLevelBinding{
            binding.geom,
            binding.box_array,
            binding.distribution_map});
    }

    m_advance = std::make_unique<RreaAmrexAdvance>(m_level_bindings, 1);
    // offrank_event_deposit_fix: 4 grow cells cover backtracked photon
    // interaction points up to 4 cells off-box (c*dt = 0.75 m needs 1 cell at
    // the production dz = 5 m, 2 at the smoke dz ~ 0.57 m); deposits land in
    // the grow region and SumBoundary routes them to the owning rank.
    m_events = std::make_unique<RreaEventAccumulator>(event_bindings, 4);
    m_air_interaction = std::make_unique<RreaAirInteraction>(m_air_config);
    m_initialized = true;
    bool const restoring = !m_pending_checkpoint_dir.empty();
    LoadPendingCheckpointIfAny();
    m_restored_from_checkpoint = restoring;
    m_advance->InitializeBackgroundState(
        m_advance_config.field_initializer,
        restoring
            ? BackgroundFieldInitializationMode::PreserveBoundField
            : BackgroundFieldInitializationMode::InitializeAnalyticField);
    EnsurePreviousPositionComponents(warpx);
    if (!restoring) {
        m_initial_photon_alive_energy_eV = photon_species_energy(m_photon_species_name);
    }
    EnforcePopulationCeiling(
        warpx, m_seed_species_name, m_max_electron_macros, 0,
        "initial_population", -1);
    EnforcePopulationCeiling(
        warpx, m_photon_species_name, m_max_photon_macros, 0,
        "initial_population", -1);
    EnforcePopulationCeiling(
        warpx, m_positron_species_name, m_max_positron_macros, 0,
        "initial_population", -1);

    amrex::Print() << "RREA coupling initialized: implicit conductivity Poisson"
                   << ", field_model=" << m_field_model
                   << ", low_energy_cutoff_eV=" << m_low_energy_cutoff_eV
                   << ", replace_warpx_poisson=" << (m_replace_warpx_poisson ? 1 : 0)
                   << ", seed_events=" << m_seed_schedule.Size()
                   << ", seed_sha256=" << m_seed_schedule.Sha256()
                   << ", table_manifest_sha256=" << m_interaction_tables.ManifestSha256()
                   << ", photon_feedback=" << (m_interaction_tables.PhotonFeedbackEnabled() ? 1 : 0)
                   << ", positron_transport=" << (m_interaction_tables.PositronTransportEnabled() ? 1 : 0)
                   << ", initial_field_mode=" << m_initial_field_mode
                   << ", density_profile=" << (m_transport_density_profile_enabled ? 1 : 0)
                   << ", altitude_z0_msl_m=" << m_profile_altitude_msl_at_z0_m
                   << ", rng_scheme=" << m_rng_scheme
                   << "\n";
}

void RreaWarpXCoupling::EnsurePreviousPositionComponents(WarpX& warpx)
{
    if (m_previous_position_components_ready) {
        return;
    }
#if !defined(WARPX_DIM_RZ)
    amrex::Abort("RREA schema-6 position capture currently requires WarpX RZ");
#else
    auto ensure = [](WarpXParticleContainer& species, char const* name) {
        auto const names = species.GetRealSoANames();
        if (std::find(names.begin(), names.end(), name) == names.end()) {
            species.AddRealComp(name, true);
        }
    };
    auto add_for_species = [&](std::string const& species_name) {
        auto& species =
            warpx.GetPartContainer().GetParticleContainerFromName(species_name);
        int do_resampling = 0;
        amrex::ParmParse species_pp(species_name);
        species_pp.query("do_resampling", do_resampling);
        if (do_resampling != 0) {
            amrex::Abort(
                "WarpX resampling is unsupported for RREA-managed species; "
                "use rrea.population_ceiling_policy (strict_abort_v1 or "
                "adaptive_resample_v1)");
        }
        ensure(species, "rrea_prev_r");
        ensure(species, "rrea_prev_z");
        ensure(species, "rrea_prev_theta");
        ensure(species, "rrea_prev_ux");
        ensure(species, "rrea_prev_uy");
        ensure(species, "rrea_prev_uz");
    };
    add_for_species(m_seed_species_name);
    add_for_species(m_photon_species_name);
    add_for_species(m_positron_species_name);
    m_previous_position_components_ready = true;
#endif
}

void RreaWarpXCoupling::CaptureRreaPositionsBeforePush(WarpX& warpx, int step)
{
    ReadParameters();
    if (!m_enabled) {
        return;
    }
    InitFromWarpX(warpx);
    EnsurePreviousPositionComponents(warpx);
#if defined(WARPX_DIM_RZ)
    auto capture = [&](std::string const& species_name) {
        auto& species =
            warpx.GetPartContainer().GetParticleContainerFromName(species_name);
        for (WarpXParIter pti(species, 0); pti.isValid(); ++pti) {
            auto& attribs = pti.GetAttribs();
            auto* const r = attribs[PIdx::r].dataPtr();
            auto* const z = attribs[PIdx::z].dataPtr();
            auto* const theta = attribs[PIdx::theta].dataPtr();
            auto* const ux = attribs[PIdx::ux].dataPtr();
            auto* const uy = attribs[PIdx::uy].dataPtr();
            auto* const uz = attribs[PIdx::uz].dataPtr();
            auto* const prev_r = pti.GetAttribs("rrea_prev_r").dataPtr();
            auto* const prev_z = pti.GetAttribs("rrea_prev_z").dataPtr();
            auto* const prev_theta = pti.GetAttribs("rrea_prev_theta").dataPtr();
            auto* const prev_ux = pti.GetAttribs("rrea_prev_ux").dataPtr();
            auto* const prev_uy = pti.GetAttribs("rrea_prev_uy").dataPtr();
            auto* const prev_uz = pti.GetAttribs("rrea_prev_uz").dataPtr();
            long const np = pti.numParticles();
            amrex::ParallelFor(
                np,
                [=] AMREX_GPU_DEVICE(long i) noexcept {
                    prev_r[i] = r[i];
                    prev_z[i] = z[i];
                    prev_theta[i] = theta[i];
                    prev_ux[i] = ux[i];
                    prev_uy[i] = uy[i];
                    prev_uz[i] = uz[i];
                });
        }
        amrex::Gpu::streamSynchronize();
    };
    capture(m_seed_species_name);
    capture(m_photon_species_name);
    capture(m_positron_species_name);
#endif
    m_positions_captured_for_step = true;
    m_positions_captured_step = step;
    m_transport_completed_for_step = false;
}

void RreaWarpXCoupling::AfterParticlePushBeforeBoundaries(
    WarpX& warpx,
    int step,
    amrex::Real time_s,
    amrex::Real dt_s)
{
    ReadParameters();
    if (!m_enabled) {
        return;
    }
    InitFromWarpX(warpx);
    if (dt_s <= amrex::Real(0.0)) {
        amrex::Abort("RREA post-push transport requires positive dt");
    }
    if (!m_positions_captured_for_step || m_positions_captured_step != step) {
        amrex::Abort(
            "RREA post-push transport did not find a matching pre-push position snapshot");
    }
    RefreshDensityRatioFields();
    BuildGatherFieldCache();
    if (!m_debug_disable_transport && m_air_interaction) {
        ABLASTR_PROFILE("RreaWarpXCoupling::PostPushTransport");
        m_air_interaction->Apply(warpx, *this, step, time_s, dt_s);
        // adaptive_resample_v1 population control runs on the committed
        // post-transport population, before BeforeFieldSolve deposits
        // charge (roulette conserves deposited charge in expectation;
        // residual is zero-mean sampling noise ~1/sqrt(n_cell)).
        ApplyAdaptivePopulationControl(warpx, step);
    }
    m_transport_completed_for_step = true;
    m_transport_completed_step = step;
}

void RreaWarpXCoupling::LoadSeedSchedule()
{
    if (m_schedule_loaded) {
        return;
    }
    // RreaSeedSchedule owns parsing, sorting, and SHA256 provenance.
    if (!m_seed_schedule_path.empty()) {
        m_seed_schedule.Load(m_seed_schedule_path, m_case_id);
    }
    m_schedule_loaded = true;
}

void RreaWarpXCoupling::ValidateSeedSchedule(WarpX const& warpx) const
{
    if (m_seed_schedule.Empty()) {
        return;
    }
    if (!InteractionTablesRequired()) {
        // Table-driven transport is off (rrea.debug_disable_transport or the
        // fixed-ionization debug source without a manifest): the seeds only
        // exercise injection and direct PIC deposition, and the schema-6
        // production gate separately forbids every one of these debug
        // switches, so there are legitimately no certified table ranges to
        // validate against.  The direct_pic_charge and checkpoint_v2 gates
        // and the debug smoke deck all seed particles in exactly this
        // configuration (v12 gates analysis, 2026-07-11).
        return;
    }
    if (m_interaction_tables.SchemaVersion() != 6) {
        amrex::Abort(
            "A nonempty RREA seed schedule requires loaded production schema-6 "
            "interaction tables before seed validation");
    }
#if !defined(WARPX_DIM_RZ)
    amrex::ignore_unused(warpx);
    amrex::Abort("RREA production seed validation requires WarpX RZ geometry");
#else
    auto const electron_range =
        m_interaction_tables.ElectronCertifiedEnergyRangeEv();
    auto const& geometry = warpx.Geom(0);
    try {
        m_seed_schedule.ValidateProduction(
            electron_range.min_eV,
            electron_range.max_eV,
            geometry.ProbLo(0),
            geometry.ProbHi(0),
            geometry.ProbLo(1),
            geometry.ProbHi(1));
    } catch (std::exception const& error) {
        amrex::Abort(
            std::string("RREA seed schedule production validation failed: ")
            + error.what());
    }
#endif
}

bool RreaWarpXCoupling::InteractionTablesRequired() const
{
    // Single authority shared with ValidateSeedSchedule: when this is false
    // the run performs no table-driven transport and loads no tables.
    return !m_debug_disable_transport
        && (!m_air_config.debug_fixed_ionization_source
            || !m_interaction_table_manifest_path.empty());
}

void RreaWarpXCoupling::LoadInteractionTables()
{
    if (m_interaction_tables_loaded) {
        return;
    }
    bool const needs_tables = InteractionTablesRequired();
    if (!needs_tables) {
        m_interaction_tables_loaded = true;
        return;
    }
    if (m_interaction_table_manifest_path.empty()) {
        amrex::Abort(
            "RREA Milestone C transport requires "
            "rrea.interaction_table_manifest unless debug fixed source is enabled");
    }
    if (m_expected_interaction_table_manifest_sha256.size() != 64U
        || !std::all_of(
            m_expected_interaction_table_manifest_sha256.begin(),
            m_expected_interaction_table_manifest_sha256.end(),
            [](unsigned char ch) { return std::isxdigit(ch) != 0; })) {
        amrex::Abort(
            "rrea.interaction_table_manifest_sha256 must be the required 64-hex manifest digest");
    }
    std::string const approved_manifest_sha256 =
        lower_copy(m_expected_interaction_table_manifest_sha256);
    // The independently approved manifest digest is the first production
    // authority check.  Perform it before Load parses table declarations,
    // allocates loader state, or follows any manifest-relative paths.
    std::string const observed_manifest_sha256 =
        rrea::RreaSha256File(m_interaction_table_manifest_path);
    if (observed_manifest_sha256 != approved_manifest_sha256) {
        amrex::Abort("RREA interaction table manifest SHA256 does not match the input");
    }
    m_interaction_tables.Load(m_interaction_table_manifest_path);
    if (m_interaction_tables.ManifestSha256() != observed_manifest_sha256) {
        amrex::Abort(
            "RREA interaction table manifest changed while it was being loaded");
    }
    if (m_transport_model.empty()
        || m_transport_model != m_interaction_tables.TransportModel()) {
        amrex::Abort(
            "rrea.transport_model must exactly match the loaded interaction-table manifest");
    }
    if (!RreaTransportSubcycleControlsValid(
            m_air_config.particle_interaction,
            /*require_strict_guards=*/true)) {
        amrex::Abort(
            "Loaded schema-6 production tables require strict, finite positive "
            "transport subcycle controls");
    }
    // Deck-versus-manifest coherence, not a pinned number: the bundle owns it.
    if (m_photon_cutoff_eV != m_interaction_tables.BremsAbsoluteCutoffEv()) {
        amrex::Abort(
            "rrea.photon_cutoff_eV must equal the loaded manifest's "
            "brems_absolute_cutoff_eV");
    }
    amrex::Real const manifest_hard_moller_threshold =
        m_interaction_tables.HardMollerSecondaryThresholdEv();
    if (manifest_hard_moller_threshold > amrex::Real(0.0)) {
        if (m_hard_moller_secondary_threshold_input_set) {
            amrex::Real const denom =
                amrex::max(std::abs(manifest_hard_moller_threshold), amrex::Real(1.0));
            if (std::abs(m_hard_moller_secondary_threshold_eV - manifest_hard_moller_threshold)
                / denom > amrex::Real(1.0e-9)) {
                amrex::Abort(
                    "rrea.hard_moller_secondary_threshold_eV does not match "
                    "the selected interaction-table manifest");
            }
        } else {
            m_hard_moller_secondary_threshold_eV = manifest_hard_moller_threshold;
        }
    }
    // The deck's scalar rrea.transport_density_ratio is relative to the density
    // the tables were generated at, so the fluid -- whose reduced mobilities are
    // quoted at Loschmidt -- needs it re-expressed against that density instead.
    // Deferred to here because the manifest reference is not parsed until now.
    m_advance_config.fluid.transport_density_ratio =
        m_transport_density_ratio * TransportReferenceDensityKgM3()
        / kReducedMobilityReferenceDensityKgM3;
    // Hard contract, not a hint: low_energy_cutoff_eV < hard_moller_secondary
    // _threshold_eV.  Hard secondaries are sampled only at or above the
    // threshold while restricted dE/dx already carries everything below it as
    // continuous drag, so an inverted configuration counts that energy twice --
    // once as drag, once as a born-then-dropped particle -- and silently loses
    // ion-pair yield.  The threshold is MANIFEST-owned and the production deck
    // does not set it, so a bundle built at a different Tcut can invert this
    // with the deck untouched.  A warning in a 64-rank log is not a guard.
    if (m_hard_moller_secondary_threshold_eV > amrex::Real(0.0)
        && m_low_energy_cutoff_eV >= m_hard_moller_secondary_threshold_eV) {
        std::ostringstream fatal;
        fatal << "RREA config: rrea.low_energy_cutoff_eV (" << m_low_energy_cutoff_eV
              << ") >= hard_moller_secondary_threshold_eV ("
              << m_hard_moller_secondary_threshold_eV
              << "); hard secondaries would spawn at or below the transport "
                 "cutoff and their energy would be double-counted against "
                 "restricted dE/dx -- lower the cutoff or use a bundle whose "
                 "threshold is above it";
        amrex::Abort(fatal.str());
    }

    // Schema 6 has one inclusive certified range per species and every
    // production interpolation is strict: there is no endpoint clamping or
    // extrapolation to warn about.  Validate the configured entry energies
    // against those authorities before transport/state mutation or RNG use.
    auto require_in_certified_range = [](
        char const* setting,
        amrex::Real value_eV,
        char const* species,
        rrea::RreaCertifiedEnergyRange const& range) {
        if (!std::isfinite(static_cast<double>(value_eV))
            || !range.Contains(value_eV)) {
            std::ostringstream message;
            message << setting << "=" << std::setprecision(17) << value_eV
                    << " eV is outside the schema-6 " << species
                    << " certified inclusive range [" << range.min_eV << ", "
                    << range.max_eV << "] eV; clamping and extrapolation are forbidden";
            amrex::Abort(message.str());
        }
    };
    auto const electron_range = m_interaction_tables.ElectronCertifiedEnergyRangeEv();
    auto const positron_range = m_interaction_tables.PositronCertifiedEnergyRangeEv();
    auto const photon_range = m_interaction_tables.PhotonCertifiedEnergyRangeEv();
    require_in_certified_range(
        "rrea.low_energy_cutoff_eV", m_low_energy_cutoff_eV,
        "electron", electron_range);
    require_in_certified_range(
        "rrea.low_energy_cutoff_eV", m_low_energy_cutoff_eV,
        "positron", positron_range);
    require_in_certified_range(
        "rrea.photon_cutoff_eV", m_photon_cutoff_eV,
        "photon", photon_range);
    require_in_certified_range(
        "rrea.hard_moller_secondary_threshold_eV",
        m_hard_moller_secondary_threshold_eV,
        "electron", electron_range);
    require_in_certified_range(
        "rrea.hard_moller_secondary_threshold_eV",
        m_hard_moller_secondary_threshold_eV,
        "positron", positron_range);
    m_interaction_tables_loaded = true;
}

void RreaWarpXCoupling::LoadPendingCheckpointIfAny()
{
    if (!m_pending_checkpoint_dir.empty()) {
        std::string const nested = join_path(m_pending_checkpoint_dir, "rrea_checkpoint");
        std::string const root = amrex::FileExists(join_path(nested, "metadata.json"))
            ? nested
            : m_pending_checkpoint_dir;
        std::filesystem::path const complete_path =
            std::filesystem::path(root) / "COMPLETE";
        if (!std::filesystem::is_regular_file(complete_path)
            || std::filesystem::is_symlink(complete_path)) {
            amrex::Abort("RREA checkpoint v2 is incomplete (missing COMPLETE marker)");
        }
        if (read_binary_file(complete_path.string()) != checkpoint_complete_marker) {
            amrex::Abort(
                "RREA checkpoint v2 has invalid COMPLETE marker bytes; expected "
                "exactly rrea_checkpoint_v2 followed by LF");
        }
        ReadMetadata(root);
        ReadMeshFields(root);
        ReadRankState(root);
        ++m_checkpoint_read_count;
        amrex::Print() << "RREA checkpoint restored from "
                       << m_pending_checkpoint_dir
                       << ", next_seed_event=" << m_next_seed_event
                       << ", injected_macro_count=" << m_injected_macro_count
                       << "\n";
        m_pending_checkpoint_dir.clear();
    }
}

void RreaWarpXCoupling::BuildBindings(WarpX& warpx)
{
    using ablastr::fields::Direction;
    using ::warpx::fields::FieldType;

    if (warpx.finestLevel() > 0) {
        amrex::Abort("RREA coupling currently requires amr.max_level = 0");
    }

    auto& fields = warpx.GetMultiFabRegister();
    int const finest_level = warpx.finestLevel();
    m_level_bindings.clear();
    m_rho_pic_old.clear();
    m_div_j_pic.clear();
    m_rho_pic_old_initialized.clear();
    m_native_phi.clear();
    m_native_rho.clear();
    m_native_er.clear();
    m_native_ez.clear();
    m_phi_adapter.clear();
    m_rho_adapter.clear();
    m_er_adapter.clear();
    m_ez_adapter.clear();
    m_density_ratio_fields.clear();
    m_density_ratio_fields_refreshed = false;
    m_gather_fab_cache.clear();
    m_gather_er.clear();
    m_gather_ez.clear();
    m_gather_fab_cache_valid = false;
    m_using_field_adapters = false;
    m_level_bindings.reserve(finest_level + 1);
    m_rho_pic_old.reserve(finest_level + 1);
    m_div_j_pic.reserve(finest_level + 1);
    m_rho_pic_old_initialized.reserve(finest_level + 1);
    m_native_phi.reserve(finest_level + 1);
    m_native_rho.reserve(finest_level + 1);
    m_native_er.reserve(finest_level + 1);
    m_native_ez.reserve(finest_level + 1);
    m_phi_adapter.reserve(finest_level + 1);
    m_rho_adapter.reserve(finest_level + 1);
    m_er_adapter.reserve(finest_level + 1);
    m_ez_adapter.reserve(finest_level + 1);
    m_density_ratio_fields.reserve(finest_level + 1);

    for (int lev = 0; lev <= finest_level; ++lev) {
        if (!fields.has(FieldType::phi_fp, lev) || !fields.has(FieldType::rho_fp, lev)
            || !fields.has(FieldType::Efield_fp, Direction{0}, lev)
            || !fields.has(FieldType::Efield_fp, Direction{2}, lev)) {
            amrex::Abort("RREA coupling requires phi_fp, rho_fp, Er, and Ez fields");
        }

        auto* phi = fields.get(FieldType::phi_fp, lev);
        auto* rho = fields.get(FieldType::rho_fp, lev);
        auto* er = fields.get(FieldType::Efield_fp, Direction{0}, lev);
        auto* ez = fields.get(FieldType::Efield_fp, Direction{2}, lev);

        m_native_phi.push_back(phi);
        m_native_rho.push_back(rho);
        m_native_er.push_back(er);
        m_native_ez.push_back(ez);

        // staggering_aware_handoff (EM/fluid review 2026-07): the solver-side
        // grids must be genuinely CELL-CENTERED.  The adapters used to reuse
        // rho's nodal-tagged BoxArray, whose boxes OVERLAP at shared node
        // rows: event deposits on a shared row landed in only one of two
        // diverging fluid copies (partially invisible to the solve), volume
        // integrals double-counted those rows, and MLABecLaplacian -- a
        // cell-centered-only operator per the AMReX docs -- was fed
        // nodal-tagged grids.  convert(ba, cell) recovers the underlying
        // non-overlapping cell boxes (same count/order/DistributionMap, so
        // fab-index alignment with the native fields is preserved).
        bool const compatible = !m_force_field_adapters
            && same_layout(*phi, *rho)
            && same_layout(*phi, *er)
            && same_layout(*phi, *ez)
            && phi->boxArray().ixType().cellCentered();
        amrex::MultiFab* bound_phi = phi;
        amrex::MultiFab const* bound_rho = rho;
        amrex::MultiFab* bound_er = er;
        amrex::MultiFab* bound_ez = ez;
        if (!compatible) {
            m_using_field_adapters = true;
            amrex::BoxArray const cell_ba = amrex::convert(
                rho->boxArray(), amrex::IntVect::TheCellVector());
            m_phi_adapter.push_back(std::make_unique<amrex::MultiFab>(
                cell_ba, rho->DistributionMap(), 1, 1));
            m_rho_adapter.push_back(std::make_unique<amrex::MultiFab>(
                cell_ba, rho->DistributionMap(), 1, rho->nGrowVect()));
            m_er_adapter.push_back(std::make_unique<amrex::MultiFab>(
                cell_ba, rho->DistributionMap(), 1, 0));
            m_ez_adapter.push_back(std::make_unique<amrex::MultiFab>(
                cell_ba, rho->DistributionMap(), 1, 0));
            m_phi_adapter.back()->setVal(0.0);
            m_rho_adapter.back()->setVal(0.0);
            m_er_adapter.back()->setVal(0.0);
            m_ez_adapter.back()->setVal(0.0);
            bound_phi = m_phi_adapter.back().get();
            bound_rho = m_rho_adapter.back().get();
            bound_er = m_er_adapter.back().get();
            bound_ez = m_ez_adapter.back().get();
        } else {
            m_phi_adapter.push_back(nullptr);
            m_rho_adapter.push_back(nullptr);
            m_er_adapter.push_back(nullptr);
            m_ez_adapter.push_back(nullptr);
        }

        m_rho_pic_old.push_back(std::make_unique<amrex::MultiFab>(
            bound_rho->boxArray(), bound_rho->DistributionMap(), 1, 0));
        m_div_j_pic.push_back(std::make_unique<amrex::MultiFab>(
            bound_rho->boxArray(), bound_rho->DistributionMap(), 1, 0));
        m_rho_pic_old.back()->setVal(0.0);
        m_div_j_pic.back()->setVal(0.0);
        m_rho_pic_old_initialized.push_back(0);

        m_density_ratio_fields.push_back(std::make_unique<amrex::MultiFab>(
            bound_rho->boxArray(), bound_rho->DistributionMap(), 1, 0));
        auto& density_mf = *m_density_ratio_fields.back();
        auto const& geom = warpx.Geom(lev);
        auto const dx = geom.CellSizeArray();
        auto const plo = geom.ProbLoArray();
        auto const domain_lo = geom.Domain().smallEnd();
        for (amrex::MFIter mfi(density_mf, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            auto const bx = mfi.tilebox();
            auto const arr = density_mf.array(mfi);
            amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
#if (AMREX_SPACEDIM >= 2)
                amrex::Real const z_m =
                    plo[1]
                    + (static_cast<amrex::Real>(j - domain_lo[1])
                       + amrex::Real(0.5)) * dx[1];
#else
                amrex::ignore_unused(j);
                amrex::Real const z_m = amrex::Real(0.0);
#endif
                amrex::ignore_unused(i, k);
                arr(i, j, k) = MobilityDensityRatioAtZ(z_m);
            });
        }

        // div_j_pic_c_per_m3_s is intentionally nullptr: the Poisson RHS already
        // receives new-time total charge (rho_pic_now + rho_fluid_now), so
        // subtracting dt*div(J_pic) would double-count the PIC charge change.
        // BuildPicCurrentDivergenceFallback still updates m_div_j_pic for
        // diagnostics only.
        m_level_bindings.push_back(RreaAmrexLevelBinding{
            warpx.Geom(lev),
            bound_rho->boxArray(),
            bound_rho->DistributionMap(),
            bound_phi,
            bound_rho,
            nullptr,
            bound_er,
            bound_ez,
            m_density_ratio_fields.back().get()});

        AuditLevelLayouts(lev);
    }
    if (m_using_field_adapters) {
        amrex::Print() << "RREA using cell-centered adapter MultiFabs for WarpX RZ field layouts\n";
    }
    if (m_cd_plane_flux.Enabled()) {
#if (AMREX_SPACEDIM < 2)
        amrex::Abort("RREA C&D plane diagnostics require an RZ build");
#else
        auto const& geom = m_level_bindings.front().geom;
        if (geom.isPeriodic(1)) {
            amrex::Abort(
                "RREA C&D plane diagnostics reject periodic z because wrapped "
                "plane crossings have ambiguous signed-flux semantics");
        }
        if (m_cd_plane_core_radius_m > geom.ProbHi(0)
            || m_cd_plane_core_radius_m <= geom.ProbLo(0)) {
            amrex::Abort(
                "rrea.cd_plane_core_radius_m must lie inside the radial domain");
        }
        for (amrex::Real const plane_z_m : m_cd_plane_flux.PlaneZ()) {
            if (!(plane_z_m > geom.ProbLo(1) && plane_z_m < geom.ProbHi(1))) {
                amrex::Abort(
                    "every rrea.cd_plane_z_m location must lie strictly inside "
                    "the non-periodic axial domain");
            }
        }
#endif
    }
}

void RreaWarpXCoupling::RefreshDensityRatioFields()
{
    // fluid_hot_loop_opt_2026_07: the transport density ratio is a static
    // z-profile, so re-evaluating it over the whole mesh every step is pure
    // waste.  Refresh once per (re)binding; m_density_ratio_fields_refreshed
    // is cleared wherever the level bindings are rebuilt.
    if (m_density_ratio_fields_refreshed) {
        return;
    }
    for (int lev = 0; lev < static_cast<int>(m_density_ratio_fields.size()); ++lev) {
        if (!m_density_ratio_fields[lev] || lev >= static_cast<int>(m_level_bindings.size())) {
            continue;
        }
        auto& density_mf = *m_density_ratio_fields[lev];
        auto const& geom = m_level_bindings[lev].geom;
        auto const dx = geom.CellSizeArray();
        auto const plo = geom.ProbLoArray();
        auto const domain_lo = geom.Domain().smallEnd();
        for (amrex::MFIter mfi(density_mf, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            auto const bx = mfi.tilebox();
            auto const arr = density_mf.array(mfi);
            amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
#if (AMREX_SPACEDIM >= 2)
                amrex::Real const z_m =
                    plo[1]
                    + (static_cast<amrex::Real>(j - domain_lo[1])
                       + amrex::Real(0.5)) * dx[1];
#else
                amrex::ignore_unused(j);
                amrex::Real const z_m = amrex::Real(0.0);
#endif
                amrex::ignore_unused(i, k);
                arr(i, j, k) = MobilityDensityRatioAtZ(z_m);
            });
        }
    }
    m_density_ratio_fields_refreshed = true;
}

void RreaWarpXCoupling::AuditLevelLayouts(int lev) const
{
    auto const& binding = m_level_bindings.at(lev);
    AMREX_ALWAYS_ASSERT(binding.phi != nullptr);
    AMREX_ALWAYS_ASSERT(binding.rho_c_per_m3 != nullptr);
    AMREX_ALWAYS_ASSERT(binding.efield_x != nullptr);
    AMREX_ALWAYS_ASSERT(binding.efield_z != nullptr);
    AMREX_ALWAYS_ASSERT(binding.phi->nComp() == 1);
    AMREX_ALWAYS_ASSERT(binding.rho_c_per_m3->nComp() == 1);
    AMREX_ALWAYS_ASSERT(binding.efield_x->nComp() == 1);
    AMREX_ALWAYS_ASSERT(binding.efield_z->nComp() == 1);
}

void RreaWarpXCoupling::DepositParticleChargeToRreaGrid(WarpX& warpx)
{
    if (!m_using_field_adapters) {
        return;
    }
    ablastr::fields::MultiLevelScalarField rho_cell;
    rho_cell.reserve(m_rho_adapter.size());
    for (auto const& rho : m_rho_adapter) {
        if (!rho) {
            amrex::Abort("RREA direct cell deposition is missing a rho adapter");
        }
        rho_cell.push_back(rho.get());
    }
    warpx.GetPartContainer().DepositCharge(rho_cell, amrex::Real(0.0));
    for (int lev = 0; lev < static_cast<int>(rho_cell.size()); ++lev) {
        auto& rho = *rho_cell[lev];
        ablastr::utils::communication::SumBoundary(
            rho,
            0,
            rho.nComp(),
            rho.nGrowVect(),
            rho.nGrowVect(),
            WarpX::do_single_precision_comms,
            m_level_bindings[lev].geom.periodicity());
    }
}

void RreaWarpXCoupling::ApplyAdaptivePopulationControl(WarpX& warpx, int step)
{
    // adaptive_resample_v1 (2026-07-17, estimator fixed 2026-07-18):
    // step-boundary unbiased population control.  Runs on the COMMITTED
    // population after transport + secondary creation and before charge
    // deposition, uniformly over every macro regardless of origin channel.
    // Plain Horvitz-Thompson roulette (survive p=1/2, survivor weight x2)
    // preserves E[w] PER PARTICLE, so every WEIGHT-SUM observable of the
    // resampled population keeps its expectation exactly.  That is the whole
    // guarantee: observables downstream of the nonlinear
    // rho -> sigma -> E -> rate loop are NOT covered, since E[f(rho)] !=
    // f(E[rho]); they inherit a bias second order in the roulette variance,
    // bounded by the macro-resolution ladder in the architecture guide.
    // Deposited charge is conserved in expectation with
    // zero-mean white noise ~1/sqrt(n_cell) per round — the same order as
    // the inherent PIC shot noise of the capped population.  Contrast with
    // the retired 0e423db roulette: that pass acted only on batched
    // secondary spawns (channel-biased), was not rank-order invariant, and
    // its p-floor pinned the population at the hard ceiling.
    if (m_population_ceiling_policy != "adaptive_resample_v1") {
        return;
    }
    if (m_population_control_interval <= 0
        || step % m_population_control_interval != 0) {
        return;
    }
    if (m_population_target_electron_macros > 0) {
        AdaptiveResampleOneSpecies(
            warpx, m_seed_species_name,
            m_population_target_electron_macros, step, true);
    }
    // No photon branch: the photon target is frozen at zero because photon
    // roulette would change the realized alive photon energy, which the
    // strict photon transport ledger does not account for.
    if (m_population_target_positron_macros > 0) {
        // Positron resample energy shares the electron counters; no strict
        // in-run charged-energy ledger gates it (the photon ledger's
        // annihilation flow is tallied at realization time, so killing a
        // positron macro before it annihilates stays consistent).
        // CAVEAT before enabling this (default target 0, never set in
        // production): the roulette key has no species field, so an electron
        // and a positron with equal (AMReX id, birth cpu) draw the SAME
        // uniform at the same control step and live or die together.
        // Marginals stay unbiased; cross-species covariance observables do
        // not.  Adding a species term to the key is an RNG-stream change
        // and needs its own epoch (2026-08-01 audit).
        AdaptiveResampleOneSpecies(
            warpx, m_positron_species_name,
            m_population_target_positron_macros, step, true);
    }
}

void RreaWarpXCoupling::AdaptiveResampleOneSpecies(
    WarpX& warpx,
    std::string const& species_name,
    long target,
    int step,
    bool track_kinetic_energy)
{
#if defined(WARPX_DIM_RZ)
    auto& species =
        warpx.GetPartContainer().GetParticleContainerFromName(species_name);
    amrex::Long count = species.TotalNumberOfParticles(true, false);
    double const split_min_w =
        static_cast<double>(m_population_split_min_weight);

    // ---------------- THIN: halving rounds ----------------
    // Plain Horvitz-Thompson roulette: each macro survives with p = 1/2 and
    // survivors double their weight (w -> w/p).  E[w'] = w PER PARTICLE, so
    // every weight-sum observable keeps its expectation exactly, with no
    // orphan mechanism.  The deposited charge is conserved in expectation
    // with zero-mean white sampling noise ~1/sqrt(n_cell) per round — the
    // same order as the inherent PIC shot noise of the capped population.
    // (A per-cell renormalization variant was removed 2026-07-18: it was a
    // ratio estimator — biased for heterogeneous weights — and silently
    // deleted the weight of cells whose macros all died; it also could not
    // conserve the actual shape-factor-1 deposition anyway.)
    int round = 0;
    while (RreaAdaptiveResampleAction(count, target, split_min_w)
           == RreaResampleAction::Thin) {
        ++round;
        if (round > 64) {
            amrex::Abort("adaptive_resample_v1: runaway thin-round loop");
        }
        std::uint64_t killed_n = 0;
        amrex::Real killed_w = amrex::Real(0.0);
        amrex::Real killed_e = amrex::Real(0.0);
        amrex::Real surv_before_w = amrex::Real(0.0);
        amrex::Real boost_e = amrex::Real(0.0);
        bool any_invalidated = false;
        for (WarpXParIter pti(species, 0); pti.isValid(); ++pti) {
            auto& tile = pti.GetParticleTile();
            auto& attribs = pti.GetAttribs();
            auto* const w_data = attribs[PIdx::w].dataPtr();
            auto* const ux_data = attribs[PIdx::ux].dataPtr();
            auto* const uy_data = attribs[PIdx::uy].dataPtr();
            auto* const uz_data = attribs[PIdx::uz].dataPtr();
            long const np = pti.numParticles();
            for (long ip = 0; ip < np; ++ip) {
                auto particle_id = tile.id(static_cast<int>(ip));
                if (!particle_id.is_valid()) {
                    continue;
                }
                amrex::Real const w = w_data[ip];
                std::uint64_t const rng_particle_id =
                    static_cast<std::uint64_t>(std::llabs(
                        static_cast<amrex::Long>(particle_id)))
                    ^ (static_cast<std::uint64_t>(
                           tile.cpu(static_cast<int>(ip)))
                       << 40);
                // One primitive, shared with the native smoke that pins its
                // unbiasedness -- do not reimplement the rule inline.
                auto const outcome = RreaAdaptiveResampleRouletteOutcome(
                    m_rng_seed,
                    rng_particle_id,
                    static_cast<std::uint64_t>(step),
                    static_cast<std::uint64_t>(round),
                    static_cast<double>(w));
                amrex::Real const energy =
                    track_kinetic_energy
                        ? RreaKineticEnergyEvFromProperVelocity(
                            ux_data[ip], uy_data[ip], uz_data[ip])
                        : amrex::Real(0.0);
                if (outcome.kill) {
                    ++killed_n;
                    killed_w += w;
                    killed_e += w * energy;
                    particle_id.make_invalid();
                    any_invalidated = true;
                } else {
                    surv_before_w += w;
                    w_data[ip] =
                        static_cast<amrex::Real>(outcome.boosted_weight);
                    boost_e += w * energy;  // survivor gain = pre-round w
                }
            }
        }

        // Each survivor's gain is EXACTLY its pre-round weight (the x2 boost
        // is exact FP), so the boost ledger is the survivors' pre-round sum.
        // There is no in-pass statistical check -- any sum-vs-doubled-sum
        // comparison here is a tautology; the statistical contract (50% kill
        // rate, weight-independence, boost identity, round decorrelation) is
        // pinned by RreaRngEndpointSmoke against this same primitive.
        m_resample_killed_count += killed_n;
        m_resample_killed_weight += killed_w;
        m_resample_killed_energy_eV += killed_e;
        // m_resample_orphan_weight is not touched: it has been structurally
        // zero since the 2026-07-18 fix and stays in the ledger and checkpoint
        // layout so a regression that resurrects it is visible in the reduced
        // CSV.  (No validator asserts it is 0 -- the C&D report only folds it
        // into the resampling-activity gate for runs where resampling must be
        // OFF entirely; a 2026-08-01 audit confirmed the absence.)
        m_resample_boost_weight += surv_before_w;
        m_resample_boost_energy_eV += boost_e;
        ++m_resample_thin_rounds;

        if (any_invalidated) {
            species.deleteInvalidParticles();
        }
        count = species.TotalNumberOfParticles(true, false);
    }

    // ---------------- SPLIT: one doubling round ----------------
    if (RreaAdaptiveResampleAction(count, target, split_min_w)
        == RreaResampleAction::Split) {
        amrex::Vector<amrex::ParticleReal> cx;
        amrex::Vector<amrex::ParticleReal> cy;
        amrex::Vector<amrex::ParticleReal> cz;
        amrex::Vector<amrex::ParticleReal> cpx;
        amrex::Vector<amrex::ParticleReal> cpy;
        amrex::Vector<amrex::ParticleReal> cpz;
        amrex::Vector<amrex::ParticleReal> cw;
        {
            for (WarpXParIter pti(species, 0); pti.isValid(); ++pti) {
                auto& tile = pti.GetParticleTile();
                auto& attribs = pti.GetAttribs();
                auto* const r_data = attribs[PIdx::r].dataPtr();
                auto* const z_data = attribs[PIdx::z].dataPtr();
                auto* const theta_data = attribs[PIdx::theta].dataPtr();
                auto* const w_data = attribs[PIdx::w].dataPtr();
                auto* const ux_data = attribs[PIdx::ux].dataPtr();
                auto* const uy_data = attribs[PIdx::uy].dataPtr();
                auto* const uz_data = attribs[PIdx::uz].dataPtr();
                long const np = pti.numParticles();
                for (long ip = 0; ip < np; ++ip) {
                    auto particle_id = tile.id(static_cast<int>(ip));
                    if (!particle_id.is_valid()) {
                        continue;
                    }
                    // One primitive, pinned by the native smoke -- do not
                    // reimplement the rule inline.
                    auto const outcome = RreaAdaptiveResampleSplitOutcome(
                        static_cast<double>(w_data[ip]), split_min_w);
                    if (!outcome.split) {
                        continue;
                    }
                    amrex::Real const child_w =
                        static_cast<amrex::Real>(outcome.child_weight);
                    w_data[ip] = child_w;
                    amrex::Real const r = r_data[ip];
                    amrex::Real const theta = theta_data[ip];
                    cx.push_back(static_cast<amrex::ParticleReal>(
                        r * std::cos(theta)));
                    cy.push_back(static_cast<amrex::ParticleReal>(
                        r * std::sin(theta)));
                    cz.push_back(
                        static_cast<amrex::ParticleReal>(z_data[ip]));
                    cpx.push_back(
                        static_cast<amrex::ParticleReal>(ux_data[ip]));
                    cpy.push_back(
                        static_cast<amrex::ParticleReal>(uy_data[ip]));
                    cpz.push_back(
                        static_cast<amrex::ParticleReal>(uz_data[ip]));
                    cw.push_back(
                        static_cast<amrex::ParticleReal>(child_w));
                }
            }
        }
        amrex::Long global_clone_count =
            static_cast<amrex::Long>(cx.size());
        amrex::ParallelDescriptor::ReduceLongSum(global_clone_count);
        if (global_clone_count > 0) {
            // Exact, unbiased: each split moves half the parent weight to an
            // identical clone; Monte-Carlo transport decorrelates the pair.
            amrex::Real clone_w_total = amrex::Real(0.0);
            for (auto const w : cw) {
                clone_w_total += static_cast<amrex::Real>(w);
            }
            amrex::Vector<amrex::Vector<amrex::ParticleReal>> attr_real;
            attr_real.push_back(cw);
            int const nattr_real = append_rrea_previous_position_attributes(
                species, cx, cy, cz, cpx, cpy, cpz, attr_real);
            amrex::Vector<amrex::Vector<int>> attr_int;
            species.AddNParticles(
                0,
                static_cast<long>(cx.size()),
                cx, cy, cz, cpx, cpy, cpz,
                nattr_real, attr_real, 0, attr_int, 1);
            m_resample_split_count += static_cast<std::uint64_t>(cx.size());
            m_resample_split_weight += clone_w_total;
        }
    }
#else
    amrex::ignore_unused(warpx, species_name, target, step,
                         track_kinetic_energy);
    amrex::Abort("adaptive_resample_v1 requires the WarpX RZ build");
#endif
}

void RreaWarpXCoupling::CopyAdaptersToWarpXFields()
{
    for (int lev = 0; lev < static_cast<int>(m_level_bindings.size()); ++lev) {
        auto const& periodicity = m_level_bindings[lev].geom.periodicity();
        // staggering_aware_handoff: cell-center -> native staggering
        // (averaging along every native NODE dim, one-sided at physical
        // edges), so the field WarpX gathers sits at the location its
        // deposition/gather kernels assume.
        if (m_phi_adapter[lev]) {
            rrea::InterpolateCellCenteredToNative(
                *m_phi_adapter[lev],
                *m_native_phi[lev],
                m_level_bindings[lev].geom);
        } else {
            m_native_phi[lev]->FillBoundaryAndSync(periodicity);
        }
        if (m_er_adapter[lev]) {
            rrea::InterpolateCellCenteredToNative(
                *m_er_adapter[lev],
                *m_native_er[lev],
                m_level_bindings[lev].geom);
        } else {
            m_native_er[lev]->FillBoundaryAndSync(periodicity);
        }
        if (m_ez_adapter[lev]) {
            rrea::InterpolateCellCenteredToNative(
                *m_ez_adapter[lev],
                *m_native_ez[lev],
                m_level_bindings[lev].geom);
        } else {
            m_native_ez[lev]->FillBoundaryAndSync(periodicity);
        }
    }
}

void RreaWarpXCoupling::InjectScheduledSeeds(
    WarpX& warpx,
    int step,
    amrex::Real time_s,
    amrex::Real dt_s)
{
    ReadParameters();
    if (!m_enabled) {
        return;
    }
    InitFromWarpX(warpx);
    ++m_injection_hook_count;

    if (dt_s <= amrex::Real(0.0) || m_seed_schedule.Empty()) {
        amrex::ignore_unused(step);
        return;
    }

    amrex::Vector<amrex::ParticleReal> x;
    amrex::Vector<amrex::ParticleReal> y;
    amrex::Vector<amrex::ParticleReal> z;
    amrex::Vector<amrex::ParticleReal> ux;
    amrex::Vector<amrex::ParticleReal> uy;
    amrex::Vector<amrex::ParticleReal> uz;
    amrex::Vector<amrex::ParticleReal> weights;

    amrex::Real const event_window_end = time_s + dt_s;
    while (m_next_seed_event < m_seed_schedule.Size()) {
        auto const& event = m_seed_schedule.Event(m_next_seed_event);
        // Window and momentum rules are single primitives pinned by the
        // seed-schedule smoke -- do not reimplement them inline.
        auto const window_class = rrea::RreaSeedEventWindowClass(
            event.time_s, time_s, event_window_end);
        if (window_class == rrea::RreaSeedWindowClass::SkipStale) {
            ++m_next_seed_event;
            continue;
        }
        if (window_class == rrea::RreaSeedWindowClass::BeyondWindow) {
            break;
        }
        x.push_back(static_cast<amrex::ParticleReal>(event.x_m));
        y.push_back(static_cast<amrex::ParticleReal>(event.y_m));
        z.push_back(static_cast<amrex::ParticleReal>(event.z_m));
        auto const momentum = rrea::RreaNormalizeSeedMomentum(
            event.ux, event.uy, event.uz, event.kinetic_energy_eV);
        ux.push_back(static_cast<amrex::ParticleReal>(momentum.ux));
        uy.push_back(static_cast<amrex::ParticleReal>(momentum.uy));
        uz.push_back(static_cast<amrex::ParticleReal>(momentum.uz));
        weights.push_back(static_cast<amrex::ParticleReal>(event.weight_real_electrons));
        m_injected_physical_weight += event.weight_real_electrons;
        ++m_next_seed_event;
    }

    long const n = static_cast<long>(x.size());
    if (n == 0) {
        return;
    }

    auto& electrons = warpx.GetPartContainer().GetParticleContainerFromName(m_seed_species_name);
    EnforcePopulationCeiling(
        warpx,
        m_seed_species_name,
        m_max_electron_macros,
        static_cast<amrex::Long>(n),
        "scheduled_seed",
        step);
    amrex::Vector<amrex::Vector<amrex::ParticleReal>> attr_real;
    attr_real.push_back(weights);
    int const nattr_real = append_rrea_previous_position_attributes(
        electrons, x, y, z, ux, uy, uz, attr_real);
    amrex::Vector<amrex::Vector<int>> attr_int;
    electrons.AddNParticles(
        0,
        n,
        x,
        y,
        z,
        ux,
        uy,
        uz,
        nattr_real,
        attr_real,
        0,
        attr_int,
        // uniqueparticles=0 partitions the global seed list across MPI ranks.
        0);

    m_injected_macro_count += static_cast<std::uint64_t>(n);
    auto const native_count = electrons.TotalNumberOfParticles();
    m_native_seed_particle_count = static_cast<std::uint64_t>(native_count);
    amrex::Print() << "RREA injected native seeds: step=" << step
                   << ", time_s=" << time_s
                   << ", macro_added=" << n
                   << ", injected_macro_count=" << m_injected_macro_count
                   << ", injected_physical_weight=" << m_injected_physical_weight
                   << ", native_" << m_seed_species_name << "_count=" << native_count
                   << "\n";
}

void RreaWarpXCoupling::EnforcePopulationCeiling(
    WarpX& warpx,
    std::string const& species_name,
    long ceiling,
    amrex::Long global_candidates,
    char const* origin,
    int step,
    amrex::Long global_removals) const
{
    if (ceiling == 0) {
        return;
    }
    auto& species =
        warpx.GetPartContainer().GetParticleContainerFromName(species_name);
    // Terminal interaction parents are marked invalid during assembly and are
    // therefore already absent here.  global_removals contains only still-valid
    // parents scheduled for absorbing-boundary deletion after this hook.
    amrex::Long const current = species.TotalNumberOfParticles(true, false);
    amrex::Long const cap = static_cast<amrex::Long>(ceiling);
    if (current < 0 || global_candidates < 0 || global_removals < 0
        || global_removals > current) {
        amrex::Abort(
            "RREA secondary transaction reported an invalid parent-removal count for "
            + species_name);
    }
    std::uint64_t projected = 0;
    bool const fits = RreaStrictPopulationProjection(
        static_cast<std::uint64_t>(current),
        static_cast<std::uint64_t>(global_removals),
        static_cast<std::uint64_t>(global_candidates),
        static_cast<std::uint64_t>(cap),
        projected,
        /*reject_equality=*/m_cd_plane_flux.Enabled());
    if (fits) {
        return;
    }

    std::ostringstream message;
    message << "RREA strict population ceiling "
            << (m_cd_plane_flux.Enabled() ? "reached or exceeded" : "exceeded")
            << " for " << species_name
            << " at step " << step << " (origin=" << (origin ? origin : "unknown")
            << ", current=" << current << ", candidates=" << global_candidates
            << ", removals=" << global_removals
            << ", projected=" << projected << ", ceiling=" << cap << ")";
    amrex::Abort(message.str());
}

void RreaWarpXCoupling::PreflightSecondaryBatch(
    WarpX& warpx,
    amrex::Long local_electron_candidates,
    amrex::Long local_photon_candidates,
    amrex::Long local_positron_candidates,
    amrex::Long local_electron_removals,
    amrex::Long local_photon_removals,
    amrex::Long local_positron_removals,
    char const* origin,
    int step) const
{
    std::array<amrex::Long, 6> global = {
        local_electron_candidates,
        local_photon_candidates,
        local_positron_candidates,
        local_electron_removals,
        local_photon_removals,
        local_positron_removals};
    amrex::ParallelDescriptor::ReduceLongSum(global.data(), global.size());
    EnforcePopulationCeiling(
        warpx, m_seed_species_name, m_max_electron_macros, global[0], origin, step, global[3]);
    EnforcePopulationCeiling(
        warpx, m_photon_species_name, m_max_photon_macros, global[1], origin, step, global[4]);
    EnforcePopulationCeiling(
        warpx, m_positron_species_name, m_max_positron_macros, global[2], origin, step, global[5]);
}

void RreaWarpXCoupling::AccumulateIonizationEvent(
    int lev,
    amrex::Real r_m,
    amrex::Real z_m,
    amrex::Real event_weight,
    amrex::Real secondary_energy_eV,
    amrex::Real energy_loss_eV)
{
    if (event_weight <= amrex::Real(0.0)) {
        return;
    }
    if (!m_events) {
        amrex::Abort(
            "RREA ionization source cannot be committed because the event accumulator is unavailable");
    }
    if (!EventSourcePositionInDomain(lev, r_m, z_m)) {
        amrex::Abort(
            "RREA ionization source position is outside the half-open physical domain");
    }

    m_events->AddPositiveIonSource(lev, r_m, z_m, event_weight);
    if (secondary_energy_eV < m_low_energy_cutoff_eV) {
        m_events->AddLowElectronSource(lev, r_m, z_m, event_weight);
    } else {
        // Kinetic secondary creation is the next physics milestone; keeping the
        // event out of ne_low here prevents the old double-counting failure mode.
    }
    m_events->AddIonizationDiagnostic(lev, r_m, z_m, event_weight, energy_loss_eV);
}

bool RreaWarpXCoupling::PrepareCdElectronPlaneCrossings(
    std::vector<RreaPlaneFluxCrossing> const& crossings,
    RreaPlaneFluxAccumulator::PreparedUpdate& prepared) const
{
    if (!m_cd_plane_flux.Enabled()) {
        return crossings.empty();
    }
    return m_cd_plane_flux.Accumulator().PrepareCrossings(crossings, prepared);
}

void RreaWarpXCoupling::CommitPreparedCdElectronPlaneCrossings(
    RreaPlaneFluxAccumulator::PreparedUpdate&& prepared) noexcept
{
    m_cd_plane_flux.Accumulator().CommitPrepared(std::move(prepared));
}

void RreaWarpXCoupling::AccumulatePositiveIonSourceOnly(
    int lev,
    amrex::Real r_m,
    amrex::Real z_m,
    amrex::Real ion_weight,
    amrex::Real energy_loss_eV)
{
    if (ion_weight <= amrex::Real(0.0)) {
        return;
    }
    if (!m_events) {
        amrex::Abort(
            "RREA positive-ion source cannot be committed because the event accumulator is unavailable");
    }
    if (!EventSourcePositionInDomain(lev, r_m, z_m)) {
        amrex::Abort(
            "RREA positive-ion source position is outside the half-open physical domain");
    }
    m_events->AddPositiveIonSource(lev, r_m, z_m, ion_weight);
    m_events->AddIonizationDiagnostic(lev, r_m, z_m, ion_weight, energy_loss_eV);
}

void RreaWarpXCoupling::AccumulateLowEnergyElectron(
    int lev,
    amrex::Real r_m,
    amrex::Real z_m,
    amrex::Real electron_weight,
    amrex::Real energy_loss_eV)
{
    if (electron_weight <= amrex::Real(0.0)) {
        return;
    }
    if (!m_events) {
        amrex::Abort(
            "RREA low-energy-electron source cannot be committed because the event accumulator is unavailable");
    }
    if (!EventSourcePositionInDomain(lev, r_m, z_m)) {
        amrex::Abort(
            "RREA low-energy-electron source position is outside the half-open physical domain");
    }
    m_events->AddLowElectronSource(lev, r_m, z_m, electron_weight);
    m_events->AddIonizationDiagnostic(
        lev,
        r_m,
        z_m,
        electron_weight,
        amrex::max(energy_loss_eV, amrex::Real(0.0)));
}

void RreaWarpXCoupling::CreateLocalKineticElectrons(
    WarpX& warpx,
    std::vector<amrex::Real> const& x_m,
    std::vector<amrex::Real> const& y_m,
    std::vector<amrex::Real> const& z_m,
    std::vector<amrex::Real> const& ux,
    std::vector<amrex::Real> const& uy,
    std::vector<amrex::Real> const& uz,
    std::vector<amrex::Real> const& weight,
    std::vector<amrex::Real> const& kinetic_energy_eV,
    int step,
    bool population_ceiling_preflighted)
{
    std::size_t const count = x_m.size();
    if (y_m.size() != count || z_m.size() != count || ux.size() != count
        || uy.size() != count || uz.size() != count || weight.size() != count
        || kinetic_energy_eV.size() != count) {
        amrex::Abort("RREA local kinetic electron batch has inconsistent vector sizes");
    }

    amrex::Vector<amrex::ParticleReal> x;
    amrex::Vector<amrex::ParticleReal> y;
    amrex::Vector<amrex::ParticleReal> z;
    amrex::Vector<amrex::ParticleReal> px;
    amrex::Vector<amrex::ParticleReal> py;
    amrex::Vector<amrex::ParticleReal> pz;
    amrex::Vector<amrex::ParticleReal> weights;
    x.reserve(count);
    y.reserve(count);
    z.reserve(count);
    px.reserve(count);
    py.reserve(count);
    pz.reserve(count);
    weights.reserve(count);

    for (std::size_t i = 0; i < count; ++i) {
        if (weight[i] <= amrex::Real(0.0)) {
            continue;
        }

        amrex::Real px_value = ux[i];
        amrex::Real py_value = uy[i];
        amrex::Real pz_value = uz[i];
        amrex::Real const direction_norm =
            std::sqrt(px_value * px_value + py_value * py_value + pz_value * pz_value);
        if (kinetic_energy_eV[i] > amrex::Real(0.0)) {
            amrex::Real const u_mag =
                rrea::RreaElectronProperVelocityFromKineticEv(kinetic_energy_eV[i]);
            if (direction_norm > amrex::Real(0.0)) {
                px_value = u_mag * px_value / direction_norm;
                py_value = u_mag * py_value / direction_norm;
                pz_value = u_mag * pz_value / direction_norm;
            } else {
                px_value = amrex::Real(0.0);
                py_value = amrex::Real(0.0);
                pz_value = u_mag;
            }
        }

        x.push_back(static_cast<amrex::ParticleReal>(x_m[i]));
        y.push_back(static_cast<amrex::ParticleReal>(y_m[i]));
        z.push_back(static_cast<amrex::ParticleReal>(z_m[i]));
        px.push_back(static_cast<amrex::ParticleReal>(px_value));
        py.push_back(static_cast<amrex::ParticleReal>(py_value));
        pz.push_back(static_cast<amrex::ParticleReal>(pz_value));
        weights.push_back(static_cast<amrex::ParticleReal>(weight[i]));
    }

    amrex::Long global_spawn_count = static_cast<amrex::Long>(x.size());
    amrex::ParallelDescriptor::ReduceLongSum(global_spawn_count);
    if (global_spawn_count == 0) {
        return;
    }

    auto& electrons = warpx.GetPartContainer().GetParticleContainerFromName(m_seed_species_name);

    if (!population_ceiling_preflighted) {
        EnforcePopulationCeiling(
            warpx,
            m_seed_species_name,
            m_max_electron_macros,
            global_spawn_count,
            "electron_secondary_batch",
            step);
    }

    // Total over the accepted strict-ceiling payload weights.
    amrex::Real total_weight = amrex::Real(0.0);
    for (std::size_t j = 0; j < weights.size(); ++j) {
        total_weight += static_cast<amrex::Real>(weights[j]);
    }

    amrex::Vector<amrex::Vector<amrex::ParticleReal>> attr_real;
    attr_real.push_back(weights);
    int const nattr_real = append_rrea_previous_position_attributes(
        electrons, x, y, z, px, py, pz, attr_real);
    amrex::Vector<amrex::Vector<int>> attr_int;
    electrons.AddNParticles(
        0,
        static_cast<long>(x.size()),
        x,
        y,
        z,
        px,
        py,
        pz,
        nattr_real,
        attr_real,
        0,
        attr_int,
        // Production secondaries are rank-local Monte Carlo events. All ranks
        // still call this collectively so AddNParticles/Redistribute cannot
        // diverge when only one rank samples a hard secondary.
        1);

    m_kinetic_secondary_electron_count += static_cast<std::uint64_t>(x.size());
    m_kinetic_secondary_weight += total_weight;
    // collective_batching_2026_07: native seed count refresh deferred to
    // diag/checkpoint writes (see RefreshNativeParticleCounts call sites).
}

void RreaWarpXCoupling::CreateLocalKineticPositrons(
    WarpX& warpx,
    std::vector<amrex::Real> const& x_m,
    std::vector<amrex::Real> const& y_m,
    std::vector<amrex::Real> const& z_m,
    std::vector<amrex::Real> const& ux,
    std::vector<amrex::Real> const& uy,
    std::vector<amrex::Real> const& uz,
    std::vector<amrex::Real> const& weight,
    std::vector<amrex::Real> const& kinetic_energy_eV,
    int step,
    bool population_ceiling_preflighted)
{
    std::size_t const count = x_m.size();
    if (y_m.size() != count || z_m.size() != count || ux.size() != count
        || uy.size() != count || uz.size() != count || weight.size() != count
        || kinetic_energy_eV.size() != count) {
        amrex::Abort("RREA local kinetic positron batch has inconsistent vector sizes");
    }

    amrex::Vector<amrex::ParticleReal> x;
    amrex::Vector<amrex::ParticleReal> y;
    amrex::Vector<amrex::ParticleReal> z;
    amrex::Vector<amrex::ParticleReal> px;
    amrex::Vector<amrex::ParticleReal> py;
    amrex::Vector<amrex::ParticleReal> pz;
    amrex::Vector<amrex::ParticleReal> weights;
    x.reserve(count);
    y.reserve(count);
    z.reserve(count);
    px.reserve(count);
    py.reserve(count);
    pz.reserve(count);
    weights.reserve(count);

    for (std::size_t i = 0; i < count; ++i) {
        if (weight[i] <= amrex::Real(0.0)) {
            continue;
        }
        amrex::Real px_value = ux[i];
        amrex::Real py_value = uy[i];
        amrex::Real pz_value = uz[i];
        amrex::Real const direction_norm =
            std::sqrt(px_value * px_value + py_value * py_value + pz_value * pz_value);
        if (kinetic_energy_eV[i] > amrex::Real(0.0)) {
            amrex::Real const u_mag =
                rrea::RreaElectronProperVelocityFromKineticEv(kinetic_energy_eV[i]);
            if (direction_norm > amrex::Real(0.0)) {
                px_value = u_mag * px_value / direction_norm;
                py_value = u_mag * py_value / direction_norm;
                pz_value = u_mag * pz_value / direction_norm;
            } else {
                px_value = amrex::Real(0.0);
                py_value = amrex::Real(0.0);
                pz_value = u_mag;
            }
        }
        x.push_back(static_cast<amrex::ParticleReal>(x_m[i]));
        y.push_back(static_cast<amrex::ParticleReal>(y_m[i]));
        z.push_back(static_cast<amrex::ParticleReal>(z_m[i]));
        px.push_back(static_cast<amrex::ParticleReal>(px_value));
        py.push_back(static_cast<amrex::ParticleReal>(py_value));
        pz.push_back(static_cast<amrex::ParticleReal>(pz_value));
        weights.push_back(static_cast<amrex::ParticleReal>(weight[i]));
    }

    amrex::Long global_spawn_count = static_cast<amrex::Long>(x.size());
    amrex::ParallelDescriptor::ReduceLongSum(global_spawn_count);
    if (global_spawn_count == 0) {
        return;
    }

    auto& positrons = warpx.GetPartContainer().GetParticleContainerFromName(m_positron_species_name);

    if (!population_ceiling_preflighted) {
        EnforcePopulationCeiling(
            warpx,
            m_positron_species_name,
            m_max_positron_macros,
            global_spawn_count,
            "positron_secondary_batch",
            step);
    }

    amrex::Real total_weight = amrex::Real(0.0);
    for (std::size_t j = 0; j < weights.size(); ++j) {
        total_weight += static_cast<amrex::Real>(weights[j]);
    }

    amrex::Vector<amrex::Vector<amrex::ParticleReal>> attr_real;
    attr_real.push_back(weights);
    int const nattr_real = append_rrea_previous_position_attributes(
        positrons, x, y, z, px, py, pz, attr_real);
    amrex::Vector<amrex::Vector<int>> attr_int;
    positrons.AddNParticles(
        0,
        static_cast<long>(x.size()),
        x,
        y,
        z,
        px,
        py,
        pz,
        nattr_real,
        attr_real,
        0,
        attr_int,
        1);
    m_positron_created_count += static_cast<std::uint64_t>(x.size());
    m_positron_created_weight += total_weight;
}

void RreaWarpXCoupling::CreateLocalPhotons(
    WarpX& warpx,
    std::vector<amrex::Real> const& x_m,
    std::vector<amrex::Real> const& y_m,
    std::vector<amrex::Real> const& z_m,
    std::vector<amrex::Real> const& ux,
    std::vector<amrex::Real> const& uy,
    std::vector<amrex::Real> const& uz,
    std::vector<amrex::Real> const& weight,
    std::vector<amrex::Real> const& photon_energy_eV,
    int step,
    bool population_ceiling_preflighted)
{
    std::size_t const count = x_m.size();
    if (y_m.size() != count || z_m.size() != count || ux.size() != count
        || uy.size() != count || uz.size() != count || weight.size() != count
        || photon_energy_eV.size() != count) {
        amrex::Abort("RREA local photon batch has inconsistent vector sizes");
    }
    amrex::Vector<amrex::ParticleReal> x;
    amrex::Vector<amrex::ParticleReal> y;
    amrex::Vector<amrex::ParticleReal> z;
    amrex::Vector<amrex::ParticleReal> px;
    amrex::Vector<amrex::ParticleReal> py;
    amrex::Vector<amrex::ParticleReal> pz;
    amrex::Vector<amrex::ParticleReal> weights;
    x.reserve(count);
    y.reserve(count);
    z.reserve(count);
    px.reserve(count);
    py.reserve(count);
    pz.reserve(count);
    weights.reserve(count);

    std::vector<amrex::Real> energies;
    energies.reserve(count);

    for (std::size_t i = 0; i < count; ++i) {
        if (weight[i] <= amrex::Real(0.0) || photon_energy_eV[i] <= amrex::Real(0.0)) {
            continue;
        }
        amrex::Real const direction_norm =
            std::sqrt(ux[i] * ux[i] + uy[i] * uy[i] + uz[i] * uz[i]);
        amrex::Real const scale = direction_norm > amrex::Real(0.0)
            ? photon_energy_eV[i] / direction_norm
            : photon_energy_eV[i];
        x.push_back(static_cast<amrex::ParticleReal>(x_m[i]));
        y.push_back(static_cast<amrex::ParticleReal>(y_m[i]));
        z.push_back(static_cast<amrex::ParticleReal>(z_m[i]));
        px.push_back(static_cast<amrex::ParticleReal>(ux[i] * scale));
        py.push_back(static_cast<amrex::ParticleReal>(uy[i] * scale));
        pz.push_back(static_cast<amrex::ParticleReal>(
            direction_norm > amrex::Real(0.0) ? uz[i] * scale : photon_energy_eV[i]));
        weights.push_back(static_cast<amrex::ParticleReal>(weight[i]));
        energies.push_back(photon_energy_eV[i]);
    }

    amrex::Long global_spawn_count = static_cast<amrex::Long>(x.size());
    amrex::ParallelDescriptor::ReduceLongSum(global_spawn_count);
    if (global_spawn_count == 0) {
        return;
    }

    auto& photons = warpx.GetPartContainer().GetParticleContainerFromName(m_photon_species_name);

    if (!population_ceiling_preflighted) {
        EnforcePopulationCeiling(
            warpx,
            m_photon_species_name,
            m_max_photon_macros,
            global_spawn_count,
            "photon_secondary_batch",
            step);
    }

    // Totals over the accepted strict-ceiling payload arrays.
    amrex::Real total_weight = amrex::Real(0.0);
    amrex::Real total_energy = amrex::Real(0.0);
    for (std::size_t j = 0; j < weights.size(); ++j) {
        total_weight += static_cast<amrex::Real>(weights[j]);
        total_energy += static_cast<amrex::Real>(weights[j]) * energies[j];
    }

    amrex::Vector<amrex::Vector<amrex::ParticleReal>> attr_real;
    attr_real.push_back(weights);
    int const nattr_real = append_rrea_previous_position_attributes(
        photons, x, y, z, px, py, pz, attr_real);
    amrex::Vector<amrex::Vector<int>> attr_int;
    photons.AddNParticles(
        0,
        static_cast<long>(x.size()),
        x,
        y,
        z,
        px,
        py,
        pz,
        nattr_real,
        attr_real,
        0,
        attr_int,
        1);
    m_photon_created_count += static_cast<std::uint64_t>(x.size());
    m_photon_created_weight += total_weight;
}

void RreaWarpXCoupling::RecordTransportIonization(
    amrex::Real event_weight,
    amrex::Real energy_loss_eV,
    bool low_energy_secondary,
    bool kinetic_secondary)
{
    if (event_weight <= amrex::Real(0.0)) {
        return;
    }
    m_transport_ionization_weight += event_weight;
    m_transport_energy_loss_eV += event_weight * amrex::max(energy_loss_eV, amrex::Real(0.0));
    if (low_energy_secondary) {
        m_transport_low_secondary_weight += event_weight;
    }
    if (kinetic_secondary) {
        m_transport_kinetic_secondary_weight += event_weight;
    }
}

void RreaWarpXCoupling::RecordContinuousLossPartition(
    amrex::Real event_weight,
    amrex::Real parent_drag_loss_eV,
    amrex::Real ion_pair_source_loss_eV,
    amrex::Real explicit_hard_moller_loss_eV)
{
    if (event_weight <= amrex::Real(0.0)) {
        return;
    }
    m_parent_drag_loss_eV += event_weight
        * amrex::max(parent_drag_loss_eV, amrex::Real(0.0));
    m_ion_pair_source_loss_eV += event_weight
        * amrex::max(ion_pair_source_loss_eV, amrex::Real(0.0));
    m_restricted_collision_loss_eV += event_weight
        * amrex::max(ion_pair_source_loss_eV, amrex::Real(0.0));
    m_explicit_hard_moller_energy_loss_eV += event_weight
        * amrex::max(explicit_hard_moller_loss_eV, amrex::Real(0.0));
}

void RreaWarpXCoupling::RecordContinuousSoftBrems(
    amrex::Real event_weight,
    amrex::Real energy_eV)
{
    if (event_weight > amrex::Real(0.0) && energy_eV > amrex::Real(0.0)) {
        m_photon_continuous_soft_brems_energy_eV += event_weight * energy_eV;
    }
}

void RreaWarpXCoupling::RecordHardMollerExpectation(amrex::Real expected_event_weight)
{
    if (expected_event_weight > amrex::Real(0.0)) {
        m_hard_moller_expected_event_weight += expected_event_weight;
    }
}

void RreaWarpXCoupling::RecordHardMollerEvent(
    amrex::Real event_weight,
    amrex::Real secondary_energy_eV)
{
    if (event_weight <= amrex::Real(0.0)) {
        return;
    }
    ++m_hard_moller_event_count;
    m_hard_moller_event_weight += event_weight;
    if (secondary_energy_eV >= m_low_energy_cutoff_eV) {
        m_direct_hard_moller_electron_weight += event_weight;
    }
    m_hard_moller_secondary_energy_weighted_sum_eV +=
        event_weight * amrex::max(secondary_energy_eV, amrex::Real(0.0));
    m_hard_moller_secondary_energy_weight_sum += event_weight;
    m_hard_moller_secondary_energy_max_eV =
        amrex::max(m_hard_moller_secondary_energy_max_eV, secondary_energy_eV);
}

void RreaWarpXCoupling::RecordPhotonInteraction(
    amrex::Real event_weight,
    amrex::Real photon_energy_eV)
{
    amrex::ignore_unused(photon_energy_eV);
    if (event_weight <= amrex::Real(0.0)) {
        return;
    }
    ++m_photon_interaction_count;
    m_photon_interaction_weight += event_weight;
}

void RreaWarpXCoupling::RecordPhotonEscape(
    amrex::Real event_weight,
    amrex::Real photon_energy_eV)
{
    if (event_weight > amrex::Real(0.0) && photon_energy_eV > amrex::Real(0.0)) {
        m_photon_escaped_energy_eV += event_weight * photon_energy_eV;
    }
}

void RreaWarpXCoupling::RecordPhotonLocalDeposit(
    amrex::Real event_weight,
    amrex::Real photon_energy_eV)
{
    if (event_weight > amrex::Real(0.0) && photon_energy_eV > amrex::Real(0.0)) {
        m_photon_local_deposit_energy_eV += event_weight * photon_energy_eV;
    }
}

void RreaWarpXCoupling::RecordBremsPhoton(
    amrex::Real event_weight,
    amrex::Real photon_energy_eV)
{
    if (event_weight <= amrex::Real(0.0) || photon_energy_eV <= amrex::Real(0.0)) {
        return;
    }
    ++m_electron_brems_photon_count;
    ++m_total_brems_photon_count;
    m_electron_brems_photon_weight += event_weight;
    m_electron_brems_photon_energy_eV += event_weight * photon_energy_eV;
    m_total_brems_photon_weight += event_weight;
    m_total_brems_photon_energy_eV += event_weight * photon_energy_eV;
}

void RreaWarpXCoupling::RecordComptonInteraction(
    amrex::Real event_weight,
    amrex::Real photon_energy_eV,
    amrex::Real recoil_energy_eV,
    amrex::Real scattered_photon_energy_eV,
    amrex::Real charged_transfer_energy_eV,
    amrex::Real local_deposit_energy_eV)
{
    amrex::ignore_unused(scattered_photon_energy_eV);
    RecordPhotonInteraction(event_weight, photon_energy_eV);
    ++m_compton_interaction_count;
    m_compton_interaction_weight += event_weight;
    if (recoil_energy_eV >= amrex::Real(0.0)) {
        m_photon_seeded_electron_weight += event_weight;
        if (recoil_energy_eV >= m_low_energy_cutoff_eV) {
            m_photon_seeded_kinetic_electron_weight += event_weight;
            m_compton_kinetic_electron_weight += event_weight;
        } else {
            m_photon_seeded_low_electron_weight += event_weight;
            m_compton_low_electron_weight += event_weight;
        }
    }
    m_photon_to_charged_energy_eV += event_weight
        * amrex::max(charged_transfer_energy_eV, amrex::Real(0.0));
    m_photon_local_deposit_energy_eV += event_weight
        * amrex::max(local_deposit_energy_eV, amrex::Real(0.0));
    m_transport_energy_loss_eV += event_weight
        * (amrex::max(charged_transfer_energy_eV, amrex::Real(0.0))
           + amrex::max(local_deposit_energy_eV, amrex::Real(0.0)));
}

void RreaWarpXCoupling::RecordPhotoelectricInteraction(
    amrex::Real event_weight,
    amrex::Real photon_energy_eV,
    amrex::Real electron_energy_eV,
    amrex::Real binding_energy_eV,
    amrex::Real charged_transfer_energy_eV,
    amrex::Real local_deposit_energy_eV)
{
    amrex::ignore_unused(binding_energy_eV);
    RecordPhotonInteraction(event_weight, photon_energy_eV);
    ++m_photoelectric_interaction_count;
    m_photoelectric_interaction_weight += event_weight;
    if (electron_energy_eV >= amrex::Real(0.0)) {
        m_photon_seeded_electron_weight += event_weight;
        if (electron_energy_eV >= m_low_energy_cutoff_eV) {
            m_photon_seeded_kinetic_electron_weight += event_weight;
            m_photoelectric_kinetic_electron_weight += event_weight;
        } else {
            m_photon_seeded_low_electron_weight += event_weight;
            m_photoelectric_low_electron_weight += event_weight;
        }
    }
    m_photon_absorbed_energy_eV += event_weight * amrex::max(photon_energy_eV, amrex::Real(0.0));
    m_photon_to_charged_energy_eV += event_weight
        * amrex::max(charged_transfer_energy_eV, amrex::Real(0.0));
    m_photon_local_deposit_energy_eV += event_weight
        * amrex::max(local_deposit_energy_eV, amrex::Real(0.0));
    // Photoelectric absorption transfers the full photon energy to local
    // charged/relaxation energy. The photoelectron kinetic energy excludes the
    // shell binding energy, so using electron_energy_eV here undercounts the
    // transport energy ledger for shell-resolved events.
    m_transport_energy_loss_eV += event_weight * amrex::max(photon_energy_eV, amrex::Real(0.0));
}

void RreaWarpXCoupling::RecordPairProduction(
    amrex::Real event_weight,
    amrex::Real photon_energy_eV,
    amrex::Real electron_energy_eV,
    amrex::Real positron_energy_eV,
    amrex::Real recoil_electron_energy_eV,
    amrex::Real charged_transfer_energy_eV,
    amrex::Real local_deposit_energy_eV,
    bool triplet_channel)
{
    RecordPhotonInteraction(event_weight, photon_energy_eV);
    ++m_pair_production_count;
    m_pair_production_weight += event_weight;
    if (triplet_channel) {
        ++m_pair_triplet_count;
        m_pair_triplet_weight += event_weight;
    } else {
        ++m_pair_nuclear_count;
        m_pair_nuclear_weight += event_weight;
    }
    if (electron_energy_eV >= amrex::Real(0.0)) {
        m_photon_seeded_electron_weight += event_weight;
        if (electron_energy_eV >= m_low_energy_cutoff_eV) {
            m_photon_seeded_kinetic_electron_weight += event_weight;
            m_pair_kinetic_electron_weight += event_weight;
        } else {
            m_photon_seeded_low_electron_weight += event_weight;
            m_pair_low_electron_weight += event_weight;
        }
    }
    m_photon_seeded_positron_weight += event_weight;
    if (positron_energy_eV >= m_low_energy_cutoff_eV) {
        m_photon_seeded_kinetic_positron_weight += event_weight;
        m_pair_kinetic_positron_weight += event_weight;
    } else {
        m_photon_seeded_below_cutoff_positron_weight += event_weight;
        m_pair_below_cutoff_positron_weight += event_weight;
    }
    if (triplet_channel) {
        m_photon_seeded_electron_weight += event_weight;
        if (recoil_electron_energy_eV >= m_low_energy_cutoff_eV) {
            m_photon_seeded_kinetic_electron_weight += event_weight;
            m_pair_triplet_recoil_kinetic_electron_weight += event_weight;
        } else {
            m_photon_seeded_low_electron_weight += event_weight;
            m_pair_triplet_recoil_low_electron_weight += event_weight;
        }
    }
    m_pair_recoil_electron_energy_eV += event_weight
        * amrex::max(recoil_electron_energy_eV, amrex::Real(0.0));
    m_pair_local_deposit_energy_eV += event_weight
        * amrex::max(local_deposit_energy_eV, amrex::Real(0.0));
    m_photon_absorbed_energy_eV += event_weight * amrex::max(photon_energy_eV, amrex::Real(0.0));
    m_photon_local_deposit_energy_eV += event_weight
        * amrex::max(local_deposit_energy_eV, amrex::Real(0.0));
    m_photon_to_charged_energy_eV += event_weight
        * amrex::max(charged_transfer_energy_eV, amrex::Real(0.0));
    static constexpr amrex::Real electron_rest_energy_eV = kRreaElectronRestEnergyEv;
    m_transport_energy_loss_eV += event_weight
        * amrex::max(
            charged_transfer_energy_eV + local_deposit_energy_eV
                - amrex::Real(2.0) * electron_rest_energy_eV,
            amrex::Real(0.0));
}

void RreaWarpXCoupling::RecordPositronTransport(
    amrex::Real event_weight,
    amrex::Real energy_loss_eV,
    bool thermalized)
{
    if (event_weight <= amrex::Real(0.0)) {
        return;
    }
    m_positron_transport_energy_loss_eV += event_weight
        * amrex::max(energy_loss_eV, amrex::Real(0.0));
    if (thermalized) {
        ++m_positron_thermalized_count;
    }
}

void RreaWarpXCoupling::RecordPositronBhabhaEvent(
    amrex::Real event_weight,
    amrex::Real secondary_electron_energy_eV,
    bool kinetic_secondary)
{
    if (event_weight <= amrex::Real(0.0)) {
        return;
    }
    ++m_positron_bhabha_event_count;
    m_positron_bhabha_event_weight += event_weight;
    m_positron_bhabha_secondary_energy_eV += event_weight
        * amrex::max(secondary_electron_energy_eV, amrex::Real(0.0));
    if (kinetic_secondary) {
        m_positron_bhabha_kinetic_secondary_weight += event_weight;
    }
}

void RreaWarpXCoupling::RecordPositronBremsPhoton(
    amrex::Real event_weight,
    amrex::Real photon_energy_eV)
{
    if (event_weight <= amrex::Real(0.0) || photon_energy_eV <= amrex::Real(0.0)) {
        return;
    }
    ++m_positron_brems_event_count;
    ++m_total_brems_photon_count;
    m_positron_brems_event_weight += event_weight;
    m_positron_brems_photon_energy_eV += event_weight * photon_energy_eV;
    m_total_brems_photon_weight += event_weight;
    m_total_brems_photon_energy_eV += event_weight * photon_energy_eV;
}

void RreaWarpXCoupling::RecordPositronAnnihilation(
    amrex::Real event_weight,
    amrex::Real local_deposit_energy_eV,
    amrex::Real photon1_energy_eV,
    amrex::Real photon2_energy_eV,
    bool at_rest_or_below_cutoff)
{
    if (event_weight <= amrex::Real(0.0)) {
        return;
    }
    ++m_positron_annihilation_count;
    if (at_rest_or_below_cutoff) {
        ++m_positron_annihilation_at_rest_count;
    } else {
        ++m_positron_annihilation_in_flight_count;
    }
    m_positron_annihilation_weight += event_weight;
    m_positron_annihilation_photon_energy_eV += event_weight
        * (amrex::max(photon1_energy_eV, amrex::Real(0.0))
           + amrex::max(photon2_energy_eV, amrex::Real(0.0)));
    m_positron_annihilation_local_deposit_eV += event_weight
        * amrex::max(local_deposit_energy_eV, amrex::Real(0.0));
    // Photons created by annihilation enter the schema-2 source flow in full.
    // If either falls below the transport cutoff, its corresponding local
    // deposit must therefore appear on the sink side exactly once.
    RecordPhotonLocalDeposit(event_weight, local_deposit_energy_eV);
}

void RreaWarpXCoupling::RecordTransportGuardMetrics(
    amrex::Real hard_moller_tau,
    amrex::Real brems_tau,
    amrex::Real electron_total_competing_tau,
    amrex::Real photon_tau,
    amrex::Real positron_tau,
    std::uint64_t subcycles,
    amrex::Real electron_energy_eV,
    amrex::Real photon_energy_eV,
    amrex::Real positron_energy_eV,
    amrex::Real table_energy_guard_fraction,
    bool optical_depth_violation)
{
    m_max_transport_hard_moller_tau =
        amrex::max(m_max_transport_hard_moller_tau, hard_moller_tau);
    m_max_transport_brems_tau = amrex::max(m_max_transport_brems_tau, brems_tau);
    m_max_transport_electron_total_competing_tau = amrex::max(
        m_max_transport_electron_total_competing_tau,
        electron_total_competing_tau);
    m_max_transport_photon_tau = amrex::max(m_max_transport_photon_tau, photon_tau);
    m_max_transport_positron_tau = amrex::max(m_max_transport_positron_tau, positron_tau);
    m_max_transport_subcycles = std::max(m_max_transport_subcycles, subcycles);
    m_max_transport_electron_energy_eV =
        amrex::max(m_max_transport_electron_energy_eV, electron_energy_eV);
    m_max_transport_photon_energy_seen_eV =
        amrex::max(m_max_transport_photon_energy_seen_eV, photon_energy_eV);
    m_max_transport_positron_energy_eV =
        amrex::max(m_max_transport_positron_energy_eV, positron_energy_eV);
    m_max_transport_table_energy_guard_fraction =
        amrex::max(m_max_transport_table_energy_guard_fraction, table_energy_guard_fraction);
    if (optical_depth_violation) {
        ++m_transport_optical_depth_violation_count;
    }
}

amrex::Real RreaWarpXCoupling::LowEnergyCutoffEv() const noexcept
{
    return m_low_energy_cutoff_eV;
}

RreaInteractionTables const& RreaWarpXCoupling::InteractionTables() const noexcept
{
    return m_interaction_tables;
}

void RreaWarpXCoupling::BuildGatherFieldCache()
{
    m_gather_fab_cache.clear();
    m_gather_fab_cache.resize(m_level_bindings.size());
    m_gather_er.resize(m_level_bindings.size());
    m_gather_ez.resize(m_level_bindings.size());
    for (int lev = 0; lev < static_cast<int>(m_level_bindings.size()); ++lev) {
        auto const& binding = m_level_bindings[lev];
        if (binding.efield_x == nullptr || binding.efield_z == nullptr) {
            continue;
        }
        auto ensure_scratch = [](std::unique_ptr<amrex::MultiFab>& scratch,
                                 amrex::MultiFab const& source) {
            if (!scratch || scratch->boxArray() != source.boxArray()
                || scratch->DistributionMap() != source.DistributionMap()) {
                scratch = std::make_unique<amrex::MultiFab>(
                    source.boxArray(), source.DistributionMap(), 1, 1);
            }
            scratch->setVal(amrex::Real(0.0));
            amrex::MultiFab::Copy(*scratch, source, 0, 0, 1, 0);
        };
        ensure_scratch(m_gather_er[lev], *binding.efield_x);
        ensure_scratch(m_gather_ez[lev], *binding.efield_z);
        m_gather_er[lev]->FillBoundary(binding.geom.periodicity());
        m_gather_ez[lev]->FillBoundary(binding.geom.periodicity());

        auto const& domain = binding.geom.Domain();
        auto& entries = m_gather_fab_cache[lev];
        for (amrex::MFIter mfi(*m_gather_ez[lev], false); mfi.isValid(); ++mfi) {
            GatherFabEntry entry;
            entry.valid = mfi.validbox() & domain;
            entry.ez = m_gather_ez[lev]->const_array(mfi);
            entry.er_box = mfi.fabbox();
            entry.er = m_gather_er[lev]->const_array(mfi);
            entry.has_er = true;
            entries.push_back(entry);
        }
    }
    m_gather_fab_cache_valid = true;
}

bool RreaWarpXCoupling::TryGatherFieldRZOnThisRank(
    int lev,
    amrex::Real r_m,
    amrex::Real z_m,
    bool allow_ghost_anchor,
    RreaFieldSample& sample) const
{
    if (lev < 0 || lev >= static_cast<int>(m_level_bindings.size())) {
        amrex::Abort("RREA field gather requested an invalid AMR level");
    }
    auto const& binding = m_level_bindings[lev];
    if (binding.efield_x == nullptr || binding.efield_z == nullptr) {
        amrex::Abort("RREA field gather has no bound Er/Ez fields");
    }

    auto const& geom = binding.geom;
    auto const& domain = geom.Domain();
    auto const prob_lo = geom.ProbLoArray();
    auto const dx = geom.CellSizeArray();
    if (!m_gather_fab_cache_valid) {
        amrex::Abort("RREA field gather cache was not built before transport");
    }
    if (lev >= static_cast<int>(m_gather_fab_cache.size())) {
        amrex::Abort("RREA field gather cache has no entry for the requested AMR level");
    }
    amrex::Real const fx = rrea::RreaCellCenteredGatherIndexCoordinate(
        r_m, prob_lo[0], dx[0], domain.smallEnd(0));
    amrex::Real const fz = rrea::RreaCellCenteredGatherIndexCoordinate(
        z_m, prob_lo[1], dx[1], domain.smallEnd(1));
    // One primitive, pinned by the field-gather stencil smoke (periodic
    // ghost wrap vs one-sided clamp, radial always clamped) -- do not
    // re-derive the index rules inline.
    auto const build = rrea::RreaFieldGatherStencilFor(
        fx, fz,
        domain.smallEnd(0), domain.bigEnd(0),
        domain.smallEnd(1), domain.bigEnd(1),
        geom.isPeriodic(1));
    amrex::Real const tx = build.tx;
    amrex::Real const tz = build.tz;
    int const i0 = build.stencil.i0;
    int const i1 = build.stencil.i1;
    int const j0 = build.stencil.j0;
    int const j1 = build.stencil.j1;
    amrex::IntVect const iv(
        AMREX_D_DECL(build.stencil.anchor_i, build.stencil.anchor_j, 0));

    auto const sample_from = [&](amrex::Array4<amrex::Real const> const& ez_arr,
                                 amrex::Array4<amrex::Real const> const& er_arr,
                                 bool has_er,
                                 amrex::Box const& er_box) {
        auto const bilinear = [&](amrex::Array4<amrex::Real const> const& f) {
            return rrea::RreaBilinearFromCorners(
                f(i0, j0, 0), f(i0, j1, 0), f(i1, j0, 0), f(i1, j1, 0),
                tx, tz);
        };
        sample.ez_v_per_m = bilinear(ez_arr);
        if (has_er && er_box.contains(iv)) {
            sample.er_v_per_m = bilinear(er_arr);
        }
    };

    rrea::RreaFieldGatherStencil2D const& stencil = build.stencil;

    // Prefer the rank-local valid owner.  After WarpX pushes but before it
    // redistributes particles, the valid owner can be remote; in that case a
    // pre-push local FAB may still serve the lookup through its synchronized
    // one-cell halo.  Requiring the complete four-point stencil prevents an
    // out-of-halo Array4 access when a push went farther than that contract.
    auto const try_entries = [&](bool ghost_anchor) {
        for (auto const& entry : m_gather_fab_cache[lev]) {
            if (!rrea::RreaFieldGatherEntryCanServe(
                    entry.valid,
                    entry.er_box,
                    stencil,
                    ghost_anchor)) {
                continue;
            }
            sample_from(entry.ez, entry.er, entry.has_er, entry.er_box);
            return true;
        }
        return false;
    };
    if (try_entries(false)) {
        return true;
    }
    return allow_ghost_anchor && try_entries(true);
}

RreaFieldSample RreaWarpXCoupling::GatherFieldRZ(
    int lev,
    amrex::Real r_m,
    amrex::Real z_m) const
{
    RreaFieldSample sample;
    if (TryGatherFieldRZOnThisRank(
            lev, r_m, z_m, /*allow_ghost_anchor=*/true, sample)) {
        return sample;
    }
    std::ostringstream message;
    message << std::setprecision(17)
            << "RREA post-push field gather has no rank-local valid or one-ghost "
               "FAB containing the complete bilinear stencil: level=" << lev
            << ", r_m=" << r_m
            << ", z_m=" << z_m
            << ", rank=" << amrex::ParallelDescriptor::MyProc()
            << ". The particle has crossed beyond the certified one-ghost "
               "pre-redistribution gather halo; reduce the time step or refine "
               "the mesh.";
    amrex::Abort(message.str());
    return sample;
}

bool RreaWarpXCoupling::EventSourcePositionInDomain(
    int lev,
    amrex::Real r_m,
    amrex::Real z_m) const noexcept
{
    if (lev < 0 || lev >= static_cast<int>(m_level_bindings.size())) {
        return false;
    }
    auto const prob_lo = m_level_bindings[lev].geom.ProbLoArray();
    auto const prob_hi = m_level_bindings[lev].geom.ProbHiArray();
    return RreaRzPositionInHalfOpenDomain(
        r_m, z_m,
        prob_lo[0], prob_hi[0], prob_lo[1], prob_hi[1]);
}

bool RreaWarpXCoupling::SecondaryGroupPositionInDomain(
    int lev,
    amrex::Real r_m,
    amrex::Real z_m) const noexcept
{
    return EventSourcePositionInDomain(lev, r_m, z_m);
}

void RreaWarpXCoupling::RefreshNativeParticleCounts(WarpX& warpx)
{
    if (!m_enabled) {
        return;
    }
    auto& electrons = warpx.GetPartContainer().GetParticleContainerFromName(m_seed_species_name);
    m_native_seed_particle_count =
        static_cast<std::uint64_t>(electrons.TotalNumberOfParticles());
}

void RreaWarpXCoupling::BuildPicCurrentDivergenceFallback(amrex::Real dt_s)
{
    if (!m_use_div_j_fallback) {
        return;
    }
    for (int lev = 0; lev < static_cast<int>(m_level_bindings.size()); ++lev) {
        auto const& rho_now = *m_level_bindings[lev].rho_c_per_m3;
        auto& rho_old = *m_rho_pic_old[lev];
        auto& div_j = *m_div_j_pic[lev];
        if (m_rho_pic_old_initialized[lev] == 0) {
            amrex::MultiFab::Copy(rho_old, rho_now, 0, 0, 1, 0);
            div_j.setVal(0.0);
            m_rho_pic_old_initialized[lev] = 1;
            amrex::Print() << "RREA initialized rho_pic_old history at level "
                           << lev
                           << "; first div_j_pic fallback is zeroed\n";
            continue;
        }
        amrex::MultiFab::Copy(div_j, rho_old, 0, 0, 1, 0);
        amrex::MultiFab::Subtract(div_j, rho_now, 0, 0, 1, 0);
        div_j.mult(amrex::Real(1.0) / dt_s, 0, 1, 0);
        amrex::MultiFab::Copy(rho_old, rho_now, 0, 0, 1, 0);
    }
}

bool RreaWarpXCoupling::AllRhoPicOldInitialized() const
{
    return std::all_of(
        m_rho_pic_old_initialized.begin(),
        m_rho_pic_old_initialized.end(),
        [](int value) { return value != 0; });
}

void RreaWarpXCoupling::TraceMPI(
    char const* stage,
    int lev,
    int step,
    amrex::Real time_s) const
{
    if (!m_debug_mpi_trace) {
        return;
    }
    std::string const trace_dir = m_debug_mpi_trace_dir.empty()
        ? join_path(m_output_dir, "mpi_trace")
        : m_debug_mpi_trace_dir;
    collective_create_dir_all(trace_dir);

    int const rank = amrex::ParallelDescriptor::MyProc();
    int const nprocs = amrex::ParallelDescriptor::NProcs();
    std::string const path = join_path(trace_dir, amrex::Concatenate("rank_", rank, 4) + ".log");
    std::ofstream out(path, std::ios::app);
    out << "rank=" << rank
        << " nprocs=" << nprocs
        << " stage=" << stage
        << " step=" << step
        << " time_s=" << std::setprecision(17) << time_s
        << " level=" << lev
        << " initialized=" << (m_initialized ? 1 : 0)
        << " replace=" << (ReplacesWarpXPoisson() ? 1 : 0)
        << " adapters=" << (m_using_field_adapters ? 1 : 0)
        << " levels=" << m_level_bindings.size()
        << " div_j_fallback=" << (m_use_div_j_fallback ? 1 : 0)
        << " transport_disabled=" << (m_debug_disable_transport ? 1 : 0)
        << " diagnostics_disabled=" << (m_debug_disable_diagnostics ? 1 : 0)
        << " skip_poisson=" << (m_debug_skip_poisson_solve ? 1 : 0)
        << " copyback_disabled=" << (m_debug_disable_field_copyback ? 1 : 0)
        << " checkpoint_disabled=" << (m_debug_disable_checkpoint ? 1 : 0)
        << "\n";

    for (int ilev = 0; ilev < static_cast<int>(m_level_bindings.size()); ++ilev) {
        auto const& binding = m_level_bindings[ilev];
        out << "rank=" << rank
            << " stage=" << stage
            << " level_summary=" << ilev
            << " local_tiles=" << local_fab_count(*binding.rho_c_per_m3)
            << " rho_ba_hash=" << hash_box_array(binding.rho_c_per_m3->boxArray())
            << " rho_dm_hash=" << hash_distribution_mapping(binding.rho_c_per_m3->DistributionMap())
            << " phi_ba_hash=" << hash_box_array(binding.phi->boxArray())
            << " phi_dm_hash=" << hash_distribution_mapping(binding.phi->DistributionMap())
            << " er_ba_hash=" << hash_box_array(binding.efield_x->boxArray())
            << " er_dm_hash=" << hash_distribution_mapping(binding.efield_x->DistributionMap())
            << " ez_ba_hash=" << hash_box_array(binding.efield_z->boxArray())
            << " ez_dm_hash=" << hash_distribution_mapping(binding.efield_z->DistributionMap())
            << "\n";
    }
    out.flush();
}

void RreaWarpXCoupling::DebugBarrierTrace(
    char const* stage,
    int lev,
    int step,
    amrex::Real time_s) const
{
    if (!m_debug_mpi_trace) {
        return;
    }
    amrex::ParallelDescriptor::Barrier();
    TraceMPI(stage, lev, step, time_s);
}

void RreaWarpXCoupling::ValidateMPIConsensusBatch(
    std::initializer_list<std::pair<char const*, int>> values) const
{
    // collective_batching_2026_07: one min + one max allreduce for the whole
    // batch.  Each entry is still independently required to agree across
    // ranks, and any mismatch aborts with the offending name.
    std::vector<int> min_values;
    std::vector<int> max_values;
    min_values.reserve(values.size());
    for (auto const& entry : values) {
        min_values.push_back(entry.second);
    }
    max_values = min_values;
    if (!min_values.empty()) {
        amrex::ParallelDescriptor::ReduceIntMin(
            min_values.data(), static_cast<int>(min_values.size()));
        amrex::ParallelDescriptor::ReduceIntMax(
            max_values.data(), static_cast<int>(max_values.size()));
    }
    std::size_t index = 0;
    for (auto const& entry : values) {
        if (min_values[index] != max_values[index]) {
            std::ostringstream message;
            message << "RREA MPI mismatch: " << entry.first
                    << " local=" << entry.second
                    << " min=" << min_values[index]
                    << " max=" << max_values[index];
            amrex::Abort(message.str());
        }
        ++index;
    }
}

bool RreaWarpXCoupling::BeforeFieldSolve(
    WarpX& warpx,
    amrex::Real dt_s,
    int step,
    amrex::Real time_s,
    SpaceChargeSolvePurpose purpose)
{
    ABLASTR_PROFILE("RreaWarpXCoupling::BeforeFieldSolve");
    ReadParameters();
    DebugBarrierTrace("BeforeFieldSolve.enter", -1, step, time_s);
    DebugBarrierTrace("ReadParameters.done", -1, step, time_s);
    ValidateMPIConsensusBatch({
        {"rrea.enable", m_enabled ? 1 : 0},
        {"rrea.replace_warpx_poisson", m_replace_warpx_poisson ? 1 : 0},
        {"m_initialized_preinit", m_initialized ? 1 : 0},
    });
    if (!ReplacesWarpXPoisson()) {
        return false;
    }
    DebugBarrierTrace("InitFromWarpX.enter", -1, step, time_s);
    InitFromWarpX(warpx);
    DebugBarrierTrace("InitFromWarpX.done", -1, step, time_s);
    RefreshDensityRatioFields();
    bool const initialization = purpose == SpaceChargeSolvePurpose::Initialization;
    if (!initialization
        && (!m_transport_completed_for_step || m_transport_completed_step + 1 != step)) {
        amrex::Abort(
            "RREA evolution field solve did not follow exactly one completed post-push transport epoch");
    }
    ValidateMPIConsensusBatch({
        {"m_initialized", m_initialized ? 1 : 0},
        {"m_using_field_adapters", m_using_field_adapters ? 1 : 0},
        {"m_level_bindings_size", static_cast<int>(m_level_bindings.size())},
        {"m_use_div_j_fallback", m_use_div_j_fallback ? 1 : 0},
        {"m_debug_disable_transport", m_debug_disable_transport ? 1 : 0},
        {"m_debug_disable_diagnostics", m_debug_disable_diagnostics ? 1 : 0},
        {"m_debug_skip_poisson_solve", m_debug_skip_poisson_solve ? 1 : 0},
        {"m_debug_disable_field_copyback", m_debug_disable_field_copyback ? 1 : 0},
        {"m_debug_disable_checkpoint", m_debug_disable_checkpoint ? 1 : 0},
        {"m_events_present", m_events ? 1 : 0},
        {"m_advance_present", m_advance ? 1 : 0},
    });

    if (!initialization) {
        ++m_before_field_solve_count;
        ++m_poisson_replaced_count;
    }

    if (!initialization && dt_s <= amrex::Real(0.0)) {
        amrex::Abort("RREA coupling requires positive dt");
    }
    if (!initialization) {
        m_last_dt_s = dt_s;
    }
    bool const reduced_diag_due =
        !initialization
        && !m_debug_disable_diagnostics
        && m_diag_interval > 0
        && step % m_diag_interval == 0;
    // log_hygiene_2026_07: long production runs used to emit one formatted
    // status line per step (hundreds of thousands of lines).  Keep the first
    // confirmation and the reduced-diagnostic cadence instead.
    if (m_before_field_solve_count == 1 || reduced_diag_due) {
        amrex::Print() << "RREA replacing WarpX electrostatic Poisson: step="
                       << step
                       << ", time_s=" << time_s
                       << ", dt_s=" << dt_s
                       << ", hook_call_count=" << m_before_field_solve_count
                       << ", poisson_replaced_count=" << m_poisson_replaced_count
                       << "\n";
    }

    bool const preserve_restored_state = initialization && m_restored_from_checkpoint;
    if (preserve_restored_state) {
        // Checkpoint v2 restores rho_pic_old, div(J_pic), phi/rho/Er/Ez
        // adapters, while WarpX restores its native rho/phi/E fields.  The
        // initialization callback runs before the first restarted push.  A
        // fresh native or cell-centered particle deposition here would
        // overwrite that exact old-time state and violate the same-rank
        // continuation contract.  Only static density/background caches are
        // rebuilt on this path; the first evolution solve deposits the
        // post-push charge normally.
        if (!AllRhoPicOldInitialized()) {
            amrex::Abort(
                "RREA checkpoint v2 restored initialization is missing exact old PIC charge state");
        }
        DebugBarrierTrace("CheckpointV2RestoredFields.preserved", -1, step, time_s);
    } else {
        // pic_charge_deposit_fix (EM/fluid review 2026-07): in the electrostatic
        // branch of WarpX::OneStep, PushParticlesandDeposit runs with
        // skip_deposition=true -- the stock design deposits rho inside
        // ElectrostaticSolver::ComputeSpaceChargeField, which this hook REPLACES.
        // Mirror the stock native deposition and independently deposit directly
        // on the cell-centered RREA grid.  This is done after post-push transport
        // for evolution and once for a new-run static initialization.
        {
            ABLASTR_PROFILE("RreaWarpXCoupling::PicChargeDeposit");
            using ablastr::fields::Direction;
            using ::warpx::fields::FieldType;
            auto& fields = warpx.GetMultiFabRegister();
            bool const skip_lev0_coarse_patch = true;
            const ablastr::fields::MultiLevelScalarField rho_fp =
                fields.get_mr_levels(FieldType::rho_fp, warpx.finestLevel());
            const ablastr::fields::MultiLevelScalarField rho_cp =
                fields.get_mr_levels(
                    FieldType::rho_cp, warpx.finestLevel(), skip_lev0_coarse_patch);
            warpx.GetPartContainer().DepositCharge(rho_fp, amrex::Real(0.0));
            amrex::Vector<std::unique_ptr<amrex::MultiFab>> rho_buf(
                warpx.finestLevel() + 1);
            warpx.SyncRho(rho_fp, rho_cp, amrex::GetVecOfPtrs(rho_buf));
        }
        DebugBarrierTrace("DepositCharge.done", -1, step, time_s);

        {
            ABLASTR_PROFILE("RreaWarpXCoupling::FieldHandoff");
            DepositParticleChargeToRreaGrid(warpx);
            DebugBarrierTrace("DepositParticleChargeToRreaGrid.done", -1, step, time_s);
            if (!initialization) {
                BuildPicCurrentDivergenceFallback(dt_s);
                DebugBarrierTrace("BuildPicCurrentDivergenceFallback.done", -1, step, time_s);
            }
        }
    }

    if (initialization) {
        if (!m_restored_from_checkpoint) {
            if (!m_debug_skip_poisson_solve) {
                m_advance->SolveInitialElectrostaticState(m_advance_config);
            }
            if (!m_debug_disable_field_copyback && !m_debug_skip_poisson_solve) {
                CopyAdaptersToWarpXFields();
            }
        }
        if (!m_debug_disable_field_copyback && !m_debug_skip_poisson_solve) {
            // This hook replaces WarpX's electrostatic solve and returns before
            // its normal post-solve boundary path.  Refresh physical field
            // guards on both a fresh initialization and a restored native
            // field state; the latter preserves valid data while making the
            // first restarted gather independent of checkpointed ghost bytes.
            for (int lev = 0;
                 lev < static_cast<int>(m_level_bindings.size()); ++lev) {
                warpx.ApplyEfieldBoundary(lev, PatchType::fine, time_s);
            }
            DebugBarrierTrace(
                "ApplyEfieldBoundary.initialization_done", -1, step, time_s);
        }
        m_gather_fab_cache_valid = false;
        DebugBarrierTrace("BeforeFieldSolve.initialization_done", -1, step, time_s);
        return true;
    }

    {
        ABLASTR_PROFILE("RreaWarpXCoupling::EventSync");
        for (int lev = 0; lev <= m_events->FinestLevel(); ++lev) {
            DebugBarrierTrace("EventNormalize.enter", lev, step, time_s);
            m_events->NormalizeAndSync(
                lev,
                dt_s,
                /*normalize_diagnostic_fields=*/reduced_diag_due,
                /*fill_boundaries=*/true);
            DebugBarrierTrace("EventNormalize.done", lev, step, time_s);
            auto& fluid = m_advance->Fluid(lev);
            amrex::MultiFab::Copy(
                fluid.LowElectronSourceRate(),
                m_events->LowElectronSourceRate(lev),
                0,
                0,
                1,
                0);
            amrex::MultiFab::Copy(
                fluid.PositiveIonSourceRate(),
                m_events->PositiveIonSourceRate(lev),
                0,
                0,
                1,
                0);
            amrex::MultiFab::Copy(
                fluid.DirectNegativeIonSourceRate(),
                m_events->DirectNegativeIonSourceRate(lev),
                0,
                0,
                1,
                0);
        }
    }

    if (m_debug_skip_poisson_solve) {
        DebugBarrierTrace("AdvanceOneStep.skipped", -1, step, time_s);
    } else {
        // fluid_hot_loop_opt_2026_07: the ion-drift center-of-mass sweep is
        // consumed only by AppendReducedDiagnostics, so collect it only on
        // reduced-CSV diag steps (the initial-center latch inside the fluid
        // keeps its historical first-step value regardless).
        m_advance_config.collect_ion_drift_center_diagnostics = reduced_diag_due;
        m_advance_config.collect_electrostatic_charge_diagnostics = reduced_diag_due;
        DebugBarrierTrace("AdvanceOneStep.enter", -1, step, time_s);
        {
            ABLASTR_PROFILE("RreaWarpXCoupling::FluidAndPoisson");
            m_advance->AdvanceOneStep(dt_s, m_advance_config);
        }
        DebugBarrierTrace("AdvanceOneStep.done", -1, step, time_s);
    }

    if (m_debug_disable_field_copyback) {
        DebugBarrierTrace("CopyAdaptersToWarpXFields.skipped", -1, step, time_s);
        DebugBarrierTrace("FillBoundary.skipped", -1, step, time_s);
    } else if (m_debug_skip_poisson_solve) {
        DebugBarrierTrace("CopyAdaptersToWarpXFields.skipped_no_solve", -1, step, time_s);
        DebugBarrierTrace("FillBoundary.skipped_no_solve", -1, step, time_s);
    } else if (!m_debug_skip_poisson_solve) {
        ABLASTR_PROFILE("RreaWarpXCoupling::FieldCopyback");
        CopyAdaptersToWarpXFields();
        DebugBarrierTrace("CopyAdaptersToWarpXFields.done", -1, step, time_s);
        DebugBarrierTrace("FillBoundaryAndSync.done", -1, step, time_s);
        for (int lev = 0; lev < static_cast<int>(m_level_bindings.size()); ++lev) {
            // The RREA hook returns before WarpX's electrostatic solver can run
            // its normal boundary path.  Apply the configured physical E-field
            // boundary conditions after the valid nodal/Yee values have been
            // synchronized and the interior/periodic guards filled.
            warpx.ApplyEfieldBoundary(lev, PatchType::fine, time_s);
        }
        DebugBarrierTrace("ApplyEfieldBoundary.done", -1, step, time_s);
    }

    if (!initialization && m_cd_plane_flux.Enabled()) {
        m_cd_plane_last_observed_step = step;
        m_cd_plane_last_observed_time_s = time_s;
        DebugBarrierTrace("CdPlaneDiagnostics.enter", -1, step, time_s);
        MaybeWriteCdPlaneFlux(step, time_s, /*force=*/false);
        DebugBarrierTrace("CdPlaneDiagnostics.done", -1, step, time_s);
    }

    if (m_video_diag_enable) {
        DebugBarrierTrace("VideoDiagnostics.enter", -1, step, time_s);
        ABLASTR_PROFILE("RreaWarpXCoupling::VideoFrame");
        MaybeWriteVideoFrame(warpx, step, time_s);
        DebugBarrierTrace("VideoDiagnostics.done", -1, step, time_s);
    } else {
        DebugBarrierTrace("VideoDiagnostics.skipped", -1, step, time_s);
    }

    if (reduced_diag_due) {
        DebugBarrierTrace("WriteDiagnostics.enter", -1, step, time_s);
        ABLASTR_PROFILE("RreaWarpXCoupling::WriteDiagnostics");
        // collective_batching_2026_07: refresh the diagnostic-only native seed
        // count here (and in WriteCheckpoint) instead of after every spawn.
        // adaptive_resample_v1 may thin or split BETWEEN the spawns and this
        // point, which is exactly why the count is re-read here rather than
        // cached per spawn: the refresh sees the committed post-resample
        // population, and the reduced CSV's macro-count telemetry sawtooths
        // with the roulette by design (weight sums do not).
        RefreshNativeParticleCounts(warpx);
        WriteDiagnostics(m_output_dir, step, time_s);
        DebugBarrierTrace("WriteDiagnostics.done", -1, step, time_s);
    } else {
        DebugBarrierTrace("WriteDiagnostics.skipped", -1, step, time_s);
    }

    for (int lev = 0; lev <= m_events->FinestLevel(); ++lev) {
        m_events->Reset(lev);
    }
    DebugBarrierTrace("BeforeFieldSolve.return_true", -1, step, time_s);
    return true;
}

// restart_epoch_2026_08: each registry visitor is the SINGLE definition of
// both the capture order and the fold class of every field, so the two can
// never drift apart.  Classification rule: anything produced by (or after) an
// MPI collective is Replicated -- summing it across a rank-count fold would
// double-count a global; rank-local partial tallies are Sum; rank-local
// running watermarks are Max.  The write-time police in WriteRankState
// verifies the Replicated rows bit-identical on every ordinary checkpoint.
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
    visit(m_photon_interaction_count, Fold::Sum);
    visit(m_electron_brems_photon_count, Fold::Sum);
    visit(m_total_brems_photon_count, Fold::Sum);
    visit(m_positron_created_count, Fold::Sum);
    visit(m_compton_interaction_count, Fold::Sum);
    visit(m_photoelectric_interaction_count, Fold::Sum);
    visit(m_pair_production_count, Fold::Sum);
    visit(m_pair_nuclear_count, Fold::Sum);
    visit(m_pair_triplet_count, Fold::Sum);
    visit(m_positron_thermalized_count, Fold::Sum);
    visit(m_positron_bhabha_event_count, Fold::Sum);
    visit(m_positron_brems_event_count, Fold::Sum);
    visit(m_positron_annihilation_count, Fold::Sum);
    visit(m_positron_annihilation_at_rest_count, Fold::Sum);
    visit(m_positron_annihilation_in_flight_count, Fold::Sum);
    visit(m_hard_moller_event_count, Fold::Sum);
    visit(m_max_transport_subcycles, Fold::Max);
    visit(m_transport_optical_depth_violation_count, Fold::Sum);
    visit(m_events ? m_events->OffrankGhostDepositCount() : 0, Fold::Sum);
    visit(m_events ? m_events->OffrankClampCount() : 0, Fold::Sum);
    // Hook/output counters bump in collective paths, in lockstep everywhere.
    visit(m_injection_hook_count, Fold::Replicated);
    visit(m_before_field_solve_count, Fold::Replicated);
    visit(m_poisson_replaced_count, Fold::Replicated);
    visit(m_diagnostics_write_count, Fold::Replicated);
    visit(m_video_frame_write_count, Fold::Replicated);
    visit(m_checkpoint_write_count, Fold::Replicated);
    visit(m_checkpoint_read_count, Fold::Replicated);
    visit(static_cast<std::uint64_t>(m_next_video_frame), Fold::Replicated);
    visit(AllRhoPicOldInitialized() ? 1U : 0U, Fold::Replicated);
    // adaptive_resample_v1 (2026-07-17): appended in-order; restart legs
    // must continue these cumulative tallies.  Thin rounds loop on a global
    // count, so that one is Replicated.
    visit(m_resample_killed_count, Fold::Sum);
    visit(m_resample_split_count, Fold::Sum);
    visit(m_resample_thin_rounds, Fold::Replicated);
    if (m_advance) {
        for (int lev = 0; lev <= m_advance->FinestLevel(); ++lev) {
            // Fluid history is globally reduced upstream of the snapshot.
            auto const history = m_advance->Fluid(lev).SnapshotHistoricalState();
            visit(history.positive_ion_initial_center_set ? 1U : 0U,
                Fold::Replicated);
            visit(static_cast<std::uint64_t>(
                      std::max(history.last_carrier_drift.substeps, 0)),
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
    visit(m_photon_interaction_weight, Fold::Sum);
    visit(m_electron_brems_photon_weight, Fold::Sum);
    visit(m_electron_brems_photon_energy_eV, Fold::Sum);
    visit(m_total_brems_photon_weight, Fold::Sum);
    visit(m_total_brems_photon_energy_eV, Fold::Sum);
    visit(m_photon_continuous_soft_brems_energy_eV, Fold::Sum);
    visit(m_positron_created_weight, Fold::Sum);
    visit(m_compton_interaction_weight, Fold::Sum);
    visit(m_photoelectric_interaction_weight, Fold::Sum);
    visit(m_pair_production_weight, Fold::Sum);
    visit(m_pair_nuclear_weight, Fold::Sum);
    visit(m_pair_triplet_weight, Fold::Sum);
    visit(m_pair_recoil_electron_energy_eV, Fold::Sum);
    visit(m_pair_local_deposit_energy_eV, Fold::Sum);
    visit(m_photon_seeded_electron_weight, Fold::Sum);
    visit(m_photon_seeded_positron_weight, Fold::Sum);
    visit(m_photon_seeded_kinetic_electron_weight, Fold::Sum);
    visit(m_photon_seeded_low_electron_weight, Fold::Sum);
    visit(m_photon_seeded_kinetic_positron_weight, Fold::Sum);
    visit(m_photon_seeded_below_cutoff_positron_weight, Fold::Sum);
    visit(m_compton_kinetic_electron_weight, Fold::Sum);
    visit(m_compton_low_electron_weight, Fold::Sum);
    visit(m_photoelectric_kinetic_electron_weight, Fold::Sum);
    visit(m_photoelectric_low_electron_weight, Fold::Sum);
    visit(m_pair_kinetic_electron_weight, Fold::Sum);
    visit(m_pair_low_electron_weight, Fold::Sum);
    visit(m_pair_kinetic_positron_weight, Fold::Sum);
    visit(m_pair_below_cutoff_positron_weight, Fold::Sum);
    visit(m_pair_triplet_recoil_kinetic_electron_weight, Fold::Sum);
    visit(m_pair_triplet_recoil_low_electron_weight, Fold::Sum);
    visit(m_photon_absorbed_energy_eV, Fold::Sum);
    // ReduceRealSum product, identical everywhere; it enters the photon-ledger
    // closure gate raw, so a Sum fold here would silently corrupt the ledger.
    visit(m_initial_photon_alive_energy_eV, Fold::Replicated);
    visit(m_photon_escaped_energy_eV, Fold::Sum);
    visit(m_photon_to_charged_energy_eV, Fold::Sum);
    visit(m_photon_local_deposit_energy_eV, Fold::Sum);
    visit(m_positron_transport_energy_loss_eV, Fold::Sum);
    visit(m_positron_bhabha_event_weight, Fold::Sum);
    visit(m_positron_bhabha_secondary_energy_eV, Fold::Sum);
    visit(m_positron_bhabha_kinetic_secondary_weight, Fold::Sum);
    visit(m_positron_brems_event_weight, Fold::Sum);
    visit(m_positron_brems_photon_energy_eV, Fold::Sum);
    visit(m_positron_annihilation_weight, Fold::Sum);
    visit(m_positron_annihilation_photon_energy_eV, Fold::Sum);
    visit(m_positron_annihilation_local_deposit_eV, Fold::Sum);
    visit(m_transport_ionization_weight, Fold::Sum);
    visit(m_transport_low_secondary_weight, Fold::Sum);
    visit(m_transport_kinetic_secondary_weight, Fold::Sum);
    visit(m_transport_energy_loss_eV, Fold::Sum);
    visit(m_hard_moller_event_weight, Fold::Sum);
    visit(m_direct_hard_moller_electron_weight, Fold::Sum);
    visit(m_hard_moller_expected_event_weight, Fold::Sum);
    visit(m_hard_moller_secondary_energy_weighted_sum_eV, Fold::Sum);
    visit(m_hard_moller_secondary_energy_weight_sum, Fold::Sum);
    visit(m_hard_moller_secondary_energy_max_eV, Fold::Max);
    visit(m_parent_drag_loss_eV, Fold::Sum);
    visit(m_ion_pair_source_loss_eV, Fold::Sum);
    visit(m_restricted_collision_loss_eV, Fold::Sum);
    visit(m_explicit_hard_moller_energy_loss_eV, Fold::Sum);
    visit(m_max_transport_hard_moller_tau, Fold::Max);
    visit(m_max_transport_brems_tau, Fold::Max);
    visit(m_max_transport_electron_total_competing_tau, Fold::Max);
    visit(m_max_transport_photon_tau, Fold::Max);
    visit(m_max_transport_positron_tau, Fold::Max);
    visit(m_max_transport_electron_energy_eV, Fold::Max);
    visit(m_max_transport_photon_energy_seen_eV, Fold::Max);
    visit(m_max_transport_positron_energy_eV, Fold::Max);
    visit(m_max_transport_table_energy_guard_fraction, Fold::Max);
    // Set from the collective dt each step; feeds the div-J fallback.
    visit(m_last_dt_s, Fold::Replicated);
    // adaptive_resample_v1 (2026-07-17): appended in-order.
    visit(m_resample_killed_weight, Fold::Sum);
    visit(m_resample_boost_weight, Fold::Sum);
    visit(m_resample_orphan_weight, Fold::Sum);
    visit(m_resample_split_weight, Fold::Sum);
    visit(m_resample_killed_energy_eV, Fold::Sum);
    visit(m_resample_boost_energy_eV, Fold::Sum);
    if (m_advance) {
        for (int lev = 0; lev <= m_advance->FinestLevel(); ++lev) {
            // Fluid history is globally reduced upstream of the snapshot.
            auto const history = m_advance->Fluid(lev).SnapshotHistoricalState();
            auto const& drift = history.last_carrier_drift;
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
            + "; an intentional continuation-epoch break (engine rebuild or "
              "MPI rank-count change) must set rrea.allow_restart_epoch_change=1 "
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
    m_photon_interaction_count = next_i();
    m_electron_brems_photon_count = next_i();
    m_total_brems_photon_count = next_i();
    m_positron_created_count = next_i();
    m_compton_interaction_count = next_i();
    m_photoelectric_interaction_count = next_i();
    m_pair_production_count = next_i();
    m_pair_nuclear_count = next_i();
    m_pair_triplet_count = next_i();
    m_positron_thermalized_count = next_i();
    m_positron_bhabha_event_count = next_i();
    m_positron_brems_event_count = next_i();
    m_positron_annihilation_count = next_i();
    m_positron_annihilation_at_rest_count = next_i();
    m_positron_annihilation_in_flight_count = next_i();
    m_hard_moller_event_count = next_i();
    m_max_transport_subcycles = next_i();
    m_transport_optical_depth_violation_count = next_i();
    std::uint64_t const offrank_ghost = next_i();
    std::uint64_t const offrank_clamp = next_i();
    m_injection_hook_count = next_i();
    m_before_field_solve_count = next_i();
    m_poisson_replaced_count = next_i();
    m_diagnostics_write_count = next_i();
    m_video_frame_write_count = next_i();
    m_checkpoint_write_count = next_i();
    m_checkpoint_read_count = next_i();
    m_next_video_frame = static_cast<std::size_t>(next_i());
    bool const rho_initialized = next_i() != 0;
    m_resample_killed_count = next_i();
    m_resample_split_count = next_i();
    m_resample_thin_rounds = next_i();
    std::vector<LowEnergyFluidHistoricalState> fluid_history;
    if (m_advance) {
        fluid_history.resize(static_cast<std::size_t>(m_advance->FinestLevel() + 1));
        for (auto& history : fluid_history) {
            history.positive_ion_initial_center_set = next_i() != 0;
            std::uint64_t const substeps = next_i();
            if (substeps > static_cast<std::uint64_t>(std::numeric_limits<int>::max())) {
                amrex::Abort("RREA checkpoint carrier-drift substep count overflows int");
            }
            history.last_carrier_drift.substeps = static_cast<int>(substeps);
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
    m_photon_interaction_weight = next_r();
    m_electron_brems_photon_weight = next_r();
    m_electron_brems_photon_energy_eV = next_r();
    m_total_brems_photon_weight = next_r();
    m_total_brems_photon_energy_eV = next_r();
    m_photon_continuous_soft_brems_energy_eV = next_r();
    m_positron_created_weight = next_r();
    m_compton_interaction_weight = next_r();
    m_photoelectric_interaction_weight = next_r();
    m_pair_production_weight = next_r();
    m_pair_nuclear_weight = next_r();
    m_pair_triplet_weight = next_r();
    m_pair_recoil_electron_energy_eV = next_r();
    m_pair_local_deposit_energy_eV = next_r();
    m_photon_seeded_electron_weight = next_r();
    m_photon_seeded_positron_weight = next_r();
    m_photon_seeded_kinetic_electron_weight = next_r();
    m_photon_seeded_low_electron_weight = next_r();
    m_photon_seeded_kinetic_positron_weight = next_r();
    m_photon_seeded_below_cutoff_positron_weight = next_r();
    m_compton_kinetic_electron_weight = next_r();
    m_compton_low_electron_weight = next_r();
    m_photoelectric_kinetic_electron_weight = next_r();
    m_photoelectric_low_electron_weight = next_r();
    m_pair_kinetic_electron_weight = next_r();
    m_pair_low_electron_weight = next_r();
    m_pair_kinetic_positron_weight = next_r();
    m_pair_below_cutoff_positron_weight = next_r();
    m_pair_triplet_recoil_kinetic_electron_weight = next_r();
    m_pair_triplet_recoil_low_electron_weight = next_r();
    m_photon_absorbed_energy_eV = next_r();
    m_initial_photon_alive_energy_eV = next_r();
    m_photon_escaped_energy_eV = next_r();
    m_photon_to_charged_energy_eV = next_r();
    m_photon_local_deposit_energy_eV = next_r();
    m_positron_transport_energy_loss_eV = next_r();
    m_positron_bhabha_event_weight = next_r();
    m_positron_bhabha_secondary_energy_eV = next_r();
    m_positron_bhabha_kinetic_secondary_weight = next_r();
    m_positron_brems_event_weight = next_r();
    m_positron_brems_photon_energy_eV = next_r();
    m_positron_annihilation_weight = next_r();
    m_positron_annihilation_photon_energy_eV = next_r();
    m_positron_annihilation_local_deposit_eV = next_r();
    m_transport_ionization_weight = next_r();
    m_transport_low_secondary_weight = next_r();
    m_transport_kinetic_secondary_weight = next_r();
    m_transport_energy_loss_eV = next_r();
    m_hard_moller_event_weight = next_r();
    m_direct_hard_moller_electron_weight = next_r();
    m_hard_moller_expected_event_weight = next_r();
    m_hard_moller_secondary_energy_weighted_sum_eV = next_r();
    m_hard_moller_secondary_energy_weight_sum = next_r();
    m_hard_moller_secondary_energy_max_eV = next_r();
    m_parent_drag_loss_eV = next_r();
    m_ion_pair_source_loss_eV = next_r();
    m_restricted_collision_loss_eV = next_r();
    m_explicit_hard_moller_energy_loss_eV = next_r();
    m_max_transport_hard_moller_tau = next_r();
    m_max_transport_brems_tau = next_r();
    m_max_transport_electron_total_competing_tau = next_r();
    m_max_transport_photon_tau = next_r();
    m_max_transport_positron_tau = next_r();
    m_max_transport_electron_energy_eV = next_r();
    m_max_transport_photon_energy_seen_eV = next_r();
    m_max_transport_positron_energy_eV = next_r();
    m_max_transport_table_energy_guard_fraction = next_r();
    m_last_dt_s = next_r();
    m_resample_killed_weight = next_r();
    m_resample_boost_weight = next_r();
    m_resample_orphan_weight = next_r();
    m_resample_split_weight = next_r();
    m_resample_killed_energy_eV = next_r();
    m_resample_boost_energy_eV = next_r();
    for (auto& history : fluid_history) {
        auto& drift = history.last_carrier_drift;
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
        history.positive_ion_initial_center_z_m = static_cast<double>(next_r());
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
                fluid_history[static_cast<std::size_t>(lev)]);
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
        // Misclassification tripwire (restart_epoch_2026_08): a field the fold
        // table calls Replicated must be bit-identical across ranks, and the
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
    if (!m_pending_rank_state_sha256.empty()
        && RreaSha256File(path) != m_pending_rank_state_sha256) {
        amrex::Abort("RREA checkpoint rank_state.bin SHA256 mismatch");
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
            || version != checkpoint_rank_state_binary_version
            || endian != 0x01020304U
            || real_size != sizeof(amrex::Real)) {
            amrex::Abort("RREA checkpoint rank_state.bin header is incompatible");
        }
        // restart_epoch_2026_08: a rank-count change is a tolerated epoch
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
        auto const int_rules = RankIntegerFoldRules();
        auto const real_rules = RankRealFoldRules();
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
    // v2 (2026-08): rrea.field_model joined the canonical identity, so a
    // checkpoint can never be continued under a different field equation.
    // The version bump is deliberate -- the v1 byte contract is not silently
    // extended, and every pre-v2 checkpoint fails the format gate rather
    // than the harder-to-read digest mismatch.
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
    // Frozen provenance token.  validate_rrea_external_field_contract() below
    // rejects every actual external-field spelling unconditionally, so the
    // deck flag carried no behaviour; the byte stays for restart comparison.
    put_bool("rrea.particle_external_field_allowed", false);
    put_bool("rrea.replace_warpx_poisson", m_replace_warpx_poisson);
    put_bool("rrea.use_div_j_fallback", m_use_div_j_fallback);
    put_bool("rrea.force_field_adapters", m_force_field_adapters);
    put_bool("rrea.debug_disable_transport", m_debug_disable_transport);
    put_bool("rrea.debug_skip_poisson_solve", m_debug_skip_poisson_solve);
    put_bool("rrea.debug_disable_field_copyback", m_debug_disable_field_copyback);
    // Frozen provenance tokens.  The validation-only initialization audit was
    // removed; no deck ever enabled it, so these bytes were always 0 and empty.
    // They stay because physics_config.txt is byte-compared on restart.
    // Frozen tokens: the deck keys are retired, but physics_config.txt is
    // byte-compared on restart, so the bytes stay.  Sourced from the tables --
    // 1 on every table-driven run, 0 on a manifest-less validation deck --
    // which is exactly what the deck flags used to carry.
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
    put_string(
        "rrea.expected_interaction_table_manifest_sha256",
        checkpoint_interaction_manifest_sha256(
            m_expected_interaction_table_manifest_sha256));
    put_string(
        "rrea.interaction_table_manifest_sha256",
        checkpoint_interaction_manifest_sha256(
            m_interaction_tables.ManifestSha256()));
    put_string("rrea.interaction_table_class", m_interaction_tables.TableClass());
    put_bool(
        "rrea.photon_feedback_effective",
        m_interaction_tables.PhotonFeedbackEnabled());
    put_string(
        "rrea.seed_schedule_sha256",
        checkpoint_seed_schedule_sha256(m_seed_schedule.Sha256()));
    put_string("rrea.rng_scheme", m_rng_scheme);
    put_int("rrea.rng_seed", m_rng_seed);
    put_real("rrea.transport_density_ratio", m_transport_density_ratio);
    put_bool(
        "rrea.transport_density_profile_enabled",
        m_transport_density_profile_enabled);
    put_string(
        "rrea.density_profile_sha256",
        optional_file_sha256(m_density_profile_path));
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
        "rrea.debug_fixed_ionization_source",
        m_air_config.debug_fixed_ionization_source);
    put_real(
        "rrea.fixed_ionization_source_weight",
        m_air_config.fixed_ionization_source_weight);
    put_real(
        "rrea.fixed_ionization_secondary_eV",
        m_air_config.fixed_ionization_secondary_eV);
    put_real(
        "rrea.fixed_ionization_loss_eV",
        m_air_config.fixed_ionization_loss_eV);
    auto const& particle = m_air_config.particle_interaction;
    put_real(
        "rrea.transport_max_optical_depth_per_substep",
        particle.max_optical_depth_per_substep);
    put_int("rrea.transport_max_subcycles", particle.max_subcycles);
    put_bool("rrea.transport_strict_guards", particle.strict_transport_guards);
    // dt_fix_2026_07: substep-driver configuration is part of the physics
    // epoch; a checkpoint written under one setting can never be silently
    // continued under another (physics_config_sha256 strict match).  The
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
    put_real("rrea.attachment_nu2_stp_s", fluid.attachment_nu2_stp_s);
    put_real("rrea.attachment_nu3_stp_s", fluid.attachment_nu3_stp_s);
    put_real(
        "rrea.fluid_recombination_coefficient_m3_s",
        fluid.recombination_coefficient_m3_per_s);
    put_bool("rrea.electron_drift_enable", fluid.electron_drift_enable);
    put_bool("rrea.ion_drift_enable", fluid.ion_drift_enable);
    put_string("rrea.electron_mobility_model", fluid.electron_mobility_model);
    put_real("rrea.electron_mobility_m2_per_vs", fluid.electron_mobility_m2_per_vs);
    put_real(
        "rrea.electron_reduced_mobility_stp_m2_per_vs",
        fluid.electron_reduced_mobility_stp_m2_per_vs);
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
    // en_table closure identity: emitted only when a table model is selected
    // (like the cd_plane block), so constant-model checkpoints keep their
    // exact bytes while a table-model run's epoch is bound to the closure
    // model, its manifest digest, and its certified range/policy -- a
    // checkpoint can never silently continue under different closure physics.
    if (m_advance_config.electron_closure != nullptr
        && m_advance_config.electron_closure->Loaded()) {
        auto const& closure = *m_advance_config.electron_closure;
        put_string("rrea.electron_closure_model", closure.ModelId());
        put_string(
            "rrea.electron_closure_manifest_sha256",
            closure.ManifestSha256());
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

    // DELIBERATELY NOT in the canonical configuration: the ENTIRE poisson
    // block -- tolerances, iteration budgets, bottom solver, verbosity.
    // User rule 2026-08-15: technical unless it is a physical parameter, and
    // every technical knob must be retunable from a checkpoint.  Budgets are
    // pure effort (MLMG reaches its tolerance or Aborts, never returning an
    // under-converged solve).  Tolerances DO bound the field accuracy, but the
    // stiff-operator failure mode makes gating them worse than the disease: on
    // 2026-08-15 the re-anchored closure stiffened the operator, MLMG
    // exhausted its budget at t=8.5 us, and the run could not be retuned
    // without discarding it.  A tolerance change on restart is therefore a
    // RECORDED-IN-ARGV-ONLY deviation (driver command_attempts provenance),
    // not an epoch break -- the accepted trade, noted in the driver's
    // mutable-keys block.  test_poisson_iteration_budget.py pins this state.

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
        "rrea.field_profile_sha256",
        optional_file_sha256(m_field_profile_path));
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
    put_int(
        "warpx.poisson_solver_id",
        static_cast<int>(WarpX::poisson_solver_id));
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
        write_binary_file(
            join_path(dir, "mesh_state.sha256"),
            make_mesh_state_manifest(dir));
    }
    amrex::ParallelDescriptor::Barrier();
}

void RreaWarpXCoupling::ValidateCheckpointSidecars(
    std::string const& dir,
    std::string const& metadata_text) const
{
    if (!amrex::ParallelDescriptor::IOProcessor()) {
        return;
    }
    namespace fs = std::filesystem;
    auto required_digest = [&](char const* key) {
        std::string const value = lowercase_hex(json_string_value(metadata_text, key));
        if (!is_sha256_hex(value)) {
            amrex::Abort(
                std::string("RREA checkpoint v2 has no valid ") + key);
        }
        return value;
    };
    auto require_plain_file = [&](char const* name) {
        fs::path const path = fs::path(dir) / name;
        if (!fs::is_regular_file(path) || fs::is_symlink(path)) {
            amrex::Abort(
                std::string("RREA checkpoint v2 is missing required regular file ")
                + name);
        }
        return path.string();
    };

    std::string const executable_digest = required_digest("executable_sha256");
    if (current_executable_sha256() != executable_digest) {
        ToleratedRestartEpochDeviationOrAbort(
            "RREA checkpoint executable SHA256 mismatch (writer "
            + executable_digest + ", current " + current_executable_sha256()
            + "); exact continuation requires the writer executable");
    }

    // ONE gate, not three.  This used to hash physics_config.txt, then compare
    // the file's BYTES to the canonical string, then hash the canonical string
    // -- three ways of asking whether this run's configuration is the one the
    // checkpoint was written with, and any single one of them answers it.  The
    // digest comparison below is that one: if it matches, the configuration is
    // identical, and the file is provenance rather than a second opinion.
    // Three near-identical messages also made a failure harder to read, which
    // cost real time on 2026-08-15.
    std::string const physics_digest = required_digest("physics_config_sha256");
    std::string const current_physics = CanonicalPhysicsConfiguration();
    if (lowercase_hex(rrea::rrea_sha256_bytes(current_physics)) != physics_digest) {
        amrex::Abort(
            "RREA checkpoint physics configuration is incompatible: this run's "
            "canonical configuration does not hash to the writer's");
    }

    std::string const layout_digest = required_digest("mesh_layout_sha256");
    if (lowercase_hex(rrea::rrea_sha256_bytes(CanonicalMeshLayout()))
        != layout_digest) {
        // The combined digest cannot distinguish a benign rank-to-box mapping
        // delta from a fatal BoxArray delta; under the epoch escalation the
        // BoxArray identity is still hard-guarded per field at VisMF read time
        // in ReadMeshFields.
        ToleratedRestartEpochDeviationOrAbort(
            "RREA checkpoint mesh layout or rank-to-box mapping digest "
            "mismatch");
    }

    std::string const rank_state_path = require_plain_file("rank_state.bin");
    std::string const rank_state_digest = required_digest("rank_state_sha256");
    if (lowercase_hex(RreaSha256File(rank_state_path)) != rank_state_digest) {
        amrex::Abort("RREA checkpoint rank_state.bin SHA256 mismatch");
    }

    std::string const manifest_path = require_plain_file("mesh_state.sha256");
    std::string const manifest_digest = required_digest("mesh_state_manifest_sha256");
    if (lowercase_hex(RreaSha256File(manifest_path)) != manifest_digest) {
        amrex::Abort("RREA checkpoint mesh_state.sha256 digest mismatch");
    }

    std::set<std::string> declared;
    std::istringstream manifest(read_binary_file(manifest_path));
    std::string line;
    while (std::getline(manifest, line)) {
        if (line.size() < 67U || line[64] != ' ' || line[65] != ' ') {
            amrex::Abort("RREA checkpoint mesh-state manifest is malformed");
        }
        std::string const digest = lowercase_hex(line.substr(0U, 64U));
        std::string const relative = line.substr(66U);
        fs::path const relative_path(relative);
        if (!is_sha256_hex(digest) || relative.empty() || relative_path.is_absolute()
            || relative_path.lexically_normal().generic_string() != relative
            || relative_path.begin() == relative_path.end()
            || !is_checkpoint_level_name(relative_path.begin()->string())) {
            amrex::Abort("RREA checkpoint mesh-state manifest has an unsafe entry");
        }
        for (auto const& component : relative_path) {
            if (component == "." || component == "..") {
                amrex::Abort("RREA checkpoint mesh-state manifest path escapes its root");
            }
        }
        if (!declared.insert(relative).second) {
            amrex::Abort("RREA checkpoint mesh-state manifest contains duplicate paths");
        }
        fs::path const state_path = fs::path(dir) / relative_path;
        if (!fs::is_regular_file(state_path) || fs::is_symlink(state_path)) {
            amrex::Abort(
                "RREA checkpoint mesh-state file is missing or is a symlink: "
                + relative);
        }
        if (lowercase_hex(RreaSha256File(state_path.string())) != digest) {
            amrex::Abort(
                "RREA checkpoint mesh-state SHA256 mismatch: " + relative);
        }
    }
    std::vector<std::string> const actual_files = checkpoint_mesh_files(dir);
    std::set<std::string> const actual(actual_files.begin(), actual_files.end());
    if (declared.empty() || declared != actual) {
        amrex::Abort(
            "RREA checkpoint mesh-state manifest does not exactly cover Level_* files");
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
    std::string const rank_state_path = join_path(dir, "rank_state.bin");
    std::string const rank_state_sha = amrex::FileExists(rank_state_path)
        ? lowercase_hex(RreaSha256File(rank_state_path))
        : std::string{};
    bool const checkpoint_metadata = !rank_state_sha.empty();
    std::string const physics_config = checkpoint_metadata
        ? CanonicalPhysicsConfiguration()
        : std::string{};
    std::string const physics_config_sha = checkpoint_metadata
        ? lowercase_hex(rrea::rrea_sha256_bytes(physics_config))
        : std::string{};
    std::string const mesh_layout_sha = checkpoint_metadata
        ? lowercase_hex(rrea::rrea_sha256_bytes(CanonicalMeshLayout()))
        : std::string{};
    // The writing executable's identity binds both checkpoint and diagnostic
    // mesh trees to the build that produced them; the digest is computed once
    // and cached.
    std::string const executable_sha = current_executable_sha256();
    std::string const mesh_manifest_path = join_path(dir, "mesh_state.sha256");
    std::string const mesh_manifest_sha = amrex::FileExists(mesh_manifest_path)
        ? lowercase_hex(RreaSha256File(mesh_manifest_path))
        : std::string{};
    if (checkpoint_metadata) {
        std::string const physics_path = join_path(dir, "physics_config.txt");
        if (!amrex::FileExists(physics_path)
            || lowercase_hex(RreaSha256File(physics_path)) != physics_config_sha
            || !is_sha256_hex(mesh_manifest_sha)) {
            amrex::Abort(
                "RREA checkpoint sidecars must be complete before metadata is written");
        }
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
    output << "  \"rank_state_sha256\": \"" << rank_state_sha << "\",\n";
    output << "  \"executable_sha256\": \"" << executable_sha << "\",\n";
    output << "  \"physics_config_format\": \"rrea_physics_configuration_v2\",\n";
    output << "  \"physics_config_sha256\": \"" << physics_config_sha << "\",\n";
    output << "  \"mesh_layout_format\": \"rrea_mesh_layout_v1\",\n";
    output << "  \"mesh_layout_sha256\": \"" << mesh_layout_sha << "\",\n";
    output << "  \"mesh_state_manifest_sha256\": \""
           << mesh_manifest_sha << "\",\n";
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
    output << "  \"poisson_relative_tolerance\": "
           << m_advance_config.poisson.relative_tolerance << ",\n";
    output << "  \"poisson_absolute_tolerance\": "
           << m_advance_config.poisson.absolute_tolerance << ",\n";
    output << "  \"poisson_static_relative_tolerance\": "
           << m_advance_config.poisson.static_relative_tolerance << ",\n";
    output << "  \"poisson_static_absolute_tolerance\": "
           << m_advance_config.poisson.static_absolute_tolerance << ",\n";
    output << "  \"poisson_max_mg_iterations\": "
           << m_advance_config.poisson.max_mg_iterations << ",\n";
    output << "  \"poisson_max_bottom_iterations\": "
           << m_advance_config.poisson.max_bottom_iterations << ",\n";
    output << "  \"expected_interaction_table_manifest_sha256\": \""
           << checkpoint_interaction_manifest_sha256(
                  m_expected_interaction_table_manifest_sha256)
           << "\",\n";
    output << "  \"case_id\": \"" << json_escape(m_case_id) << "\",\n";
    output << "  \"seed_schedule_sha256\": \""
           << checkpoint_seed_schedule_sha256(m_seed_schedule.Sha256()) << "\",\n";
    output << "  \"interaction_table_manifest_sha256\": \""
           << checkpoint_interaction_manifest_sha256(
                  m_interaction_tables.ManifestSha256())
           << "\",\n";
    output << "  \"interaction_table_class\": \""
           << json_escape(m_interaction_tables.TableClass()) << "\",\n";
    output << "  \"photon_feedback_enabled\": "
           << (m_interaction_tables.PhotonFeedbackEnabled() ? 1 : 0) << ",\n";
    output << "  \"positron_transport_enabled\": "
           << (m_interaction_tables.PositronTransportEnabled() ? 1 : 0) << ",\n";
    output << "  \"rng_scheme\": \"" << json_escape(m_rng_scheme) << "\",\n";
    output << "  \"rng_seed\": " << m_rng_seed << ",\n";
    output << "  \"low_energy_cutoff_eV\": " << m_low_energy_cutoff_eV << ",\n";
    output << "  \"photon_cutoff_eV\": " << m_photon_cutoff_eV << ",\n";
    output << "  \"hard_moller_secondary_threshold_eV\": "
           << m_hard_moller_secondary_threshold_eV << ",\n";
    output << "  \"video_frame_write_count\": " << m_video_frame_write_count << ",\n";
    output << "  \"cd_plane_write_count\": "
           << (m_cd_plane_flux.Enabled() ? m_cd_plane_flux.WriteCount() : 0U);
    // restart_epoch_2026_08: optional provenance keys, deliberately outside
    // the required-key set -- an old checkpoint without them must restore and
    // an old reader must accept metadata that carries them.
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
        "rank_state_sha256",
        "executable_sha256",
        "physics_config_format",
        "physics_config_sha256",
        "mesh_layout_format",
        "mesh_layout_sha256",
        "mesh_state_manifest_sha256",
        "seed_schedule_sha256",
        "expected_interaction_table_manifest_sha256",
        "interaction_table_manifest_sha256",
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
        "hard_moller_secondary_threshold_eV",
        "poisson_relative_tolerance",
        "poisson_absolute_tolerance",
        "poisson_static_relative_tolerance",
        "poisson_static_absolute_tolerance",
        "poisson_max_mg_iterations",
        "poisson_max_bottom_iterations"};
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
        ToleratedRestartEpochDeviationOrAbort(
            "RREA checkpoint v2 was written at "
            + std::to_string(writer_nprocs) + " MPI ranks but this run has "
            + std::to_string(amrex::ParallelDescriptor::NProcs()));
    }
    if (json_number_value<int>(text, "state_version", -1)
            != checkpoint_state_version
        || json_number_value<int>(text, "em_pic_integrator_version", -1)
            != checkpoint_em_pic_integrator_version
        || json_number_value<int>(
               text, "reduced_diagnostic_schema_version", -1)
            != checkpoint_reduced_diagnostic_schema_version
        || json_number_value<int>(text, "rank_state_version", -1)
            != checkpoint_rank_state_version
        || json_string_value(text, "field_handoff_version")
            != checkpoint_field_handoff_version
        || json_string_value(text, "counter_semantics") != "rank_local_v1"
        || json_string_value(text, "physics_config_format")
            != "rrea_physics_configuration_v2"
        || json_string_value(text, "mesh_layout_format") != "rrea_mesh_layout_v1"
        || json_number_value<int>(text, "using_field_adapters", -1)
            != (m_using_field_adapters ? 1 : 0)) {
        amrex::Abort(
            "RREA checkpoint-v2 schema/integrator/diagnostic/layout contract is incompatible");
    }
    m_pending_rank_state_sha256 = json_string_value(text, "rank_state_sha256");
    if (!is_sha256_hex(m_pending_rank_state_sha256)) {
        amrex::Abort("RREA checkpoint v2 has no valid rank_state SHA256");
    }
    m_pending_rank_state_sha256 = lowercase_hex(m_pending_rank_state_sha256);
    std::string const saved_sha =
        lowercase_hex(json_string_value(text, "seed_schedule_sha256"));
    if (!is_sha256_hex(saved_sha)) {
        amrex::Abort("RREA checkpoint has no valid seed-schedule SHA256");
    }
    if (saved_sha != checkpoint_seed_schedule_sha256(m_seed_schedule.Sha256())) {
        amrex::Abort("RREA seed schedule SHA256 mismatch during restart");
    }
    std::string const saved_expected_manifest_sha = lowercase_hex(
        json_string_value(text, "expected_interaction_table_manifest_sha256"));
    if (!is_sha256_hex(saved_expected_manifest_sha)) {
        amrex::Abort(
            "RREA checkpoint has no valid expected transport-manifest SHA256");
    }
    if (saved_expected_manifest_sha
        != checkpoint_interaction_manifest_sha256(
            m_expected_interaction_table_manifest_sha256)) {
        amrex::Abort(
            "RREA expected interaction table manifest SHA256 mismatch during restart");
    }
    std::string const saved_manifest_sha =
        lowercase_hex(json_string_value(text, "interaction_table_manifest_sha256"));
    if (!is_sha256_hex(saved_manifest_sha)) {
        amrex::Abort("RREA checkpoint has no valid transport-manifest SHA256");
    }
    if (saved_manifest_sha
        != checkpoint_interaction_manifest_sha256(
            m_interaction_tables.ManifestSha256())) {
        amrex::Abort("RREA interaction table manifest SHA256 mismatch during restart");
    }
    // The canonical-configuration digest above is THE physics gate.  A
    // second, hand-written comparison of ~40 individual JSON fields used
    // to sit here: it could only ever agree with that digest, it drifted
    // out of step with it by construction, and it independently re-pinned
    // the poisson tolerances and iteration budgets -- so freeing those
    // from CanonicalPhysicsConfiguration would silently have done nothing.
    // One gate, one message, one place to change.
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

void RreaWarpXCoupling::LoadVideoFrameSchedule()
{
    if (m_video_schedule_loaded) {
        return;
    }
    if (!m_video_diag_enable) {
        m_video_schedule_loaded = true;
        return;
    }
    if (!amrex::FileExists(m_video_diag_frame_schedule_path)) {
        amrex::Abort(
            "RREA video frame schedule file not found: "
            + m_video_diag_frame_schedule_path);
    }

    std::ifstream input(m_video_diag_frame_schedule_path);
    if (!input) {
        amrex::FileOpenFailed(m_video_diag_frame_schedule_path);
    }
    std::string header;
    if (!std::getline(input, header)) {
        amrex::Abort("RREA video frame schedule is empty: " + m_video_diag_frame_schedule_path);
    }
    auto const columns = split_csv_line(header);
    int const capture_index_col = column_index(columns, "capture_index", 0);
    int const step_col = column_index(columns, "step", 1);
    int const time_col = column_index(columns, "target_time_s", 2);
    if (step_col < 0 || step_col >= static_cast<int>(columns.size())) {
        amrex::Abort("RREA video frame schedule requires a step column");
    }

    m_video_frames.clear();
    std::string line;
    int row = 1;
    while (std::getline(input, line)) {
        ++row;
        if (line.empty()) {
            continue;
        }
        auto const fields = split_csv_line(line);
        if (step_col >= static_cast<int>(fields.size())) {
            amrex::Abort(
                "RREA video frame schedule row has too few columns: row "
                + std::to_string(row));
        }
        RreaVideoFrameRequest request;
        request.capture_index =
            capture_index_col < static_cast<int>(fields.size())
            ? std::stoi(fields[capture_index_col])
            : static_cast<int>(m_video_frames.size());
        request.step = std::stoi(fields[step_col]);
        request.target_time_s =
            time_col < static_cast<int>(fields.size())
            ? static_cast<amrex::Real>(std::stod(fields[time_col]))
            : amrex::Real(0.0);
        if (request.step < 0) {
            amrex::Abort("RREA video frame schedule contains a negative step");
        }
        m_video_frames.push_back(request);
    }
    std::sort(
        m_video_frames.begin(),
        m_video_frames.end(),
        [](RreaVideoFrameRequest const& lhs, RreaVideoFrameRequest const& rhs) {
            if (lhs.step != rhs.step) {
                return lhs.step < rhs.step;
            }
            return lhs.capture_index < rhs.capture_index;
        });
    m_next_video_frame = 0;
    m_video_schedule_loaded = true;
    amrex::Print() << "RREA video diagnostic loaded "
                   << m_video_frames.size()
                   << " frame requests from "
                   << m_video_diag_frame_schedule_path
                   << "\n";
}

void RreaWarpXCoupling::MaybeWriteCdPlaneFlux(
    int step,
    amrex::Real time_s,
    bool force)
{
    if (!m_cd_plane_flux.Due(step, time_s, force)) {
        return;
    }
#if (AMREX_SPACEDIM < 2)
    amrex::Abort("RREA C&D plane diagnostics require an RZ build");
#else
    if (m_level_bindings.size() != 1U
        || m_level_bindings.front().efield_z == nullptr) {
        amrex::Abort(
            "RREA C&D plane diagnostics require one initialized cell-centered field level");
    }
    auto const& binding = m_level_bindings.front();
    auto const& geom = binding.geom;
    auto const& ez = *binding.efield_z;
    auto const& planes = m_cd_plane_flux.PlaneZ();
    std::size_t const plane_count = planes.size();
    auto const dx = geom.CellSizeArray();
    auto const plo = geom.ProbLoArray();
    auto const domain = geom.Domain();
    int const radial_lo = domain.smallEnd(0);
    int const radial_hi = domain.bigEnd(0);
    int const axial_lo = domain.smallEnd(1);
    int const axial_hi = domain.bigEnd(1);

    // One primitive per rule, pinned by the field-gather stencil smoke --
    // do not re-derive the cell-center mapping or the edge clamp inline.
    std::vector<rrea::RreaAxialPlaneInterpolation> interpolation(plane_count);
    for (std::size_t p = 0; p < plane_count; ++p) {
        interpolation[p] = rrea::RreaAxialPlaneInterpolationFor(
            rrea::RreaCellCenteredGatherIndexCoordinate(
                planes[p], plo[1], dx[1], axial_lo),
            axial_lo, axial_hi);
    }

    std::vector<amrex::Real> core_total_sum(plane_count, amrex::Real(0.0));
    std::vector<amrex::Real> core_ambient_sum(plane_count, amrex::Real(0.0));
    std::vector<amrex::Real> core_area(plane_count, amrex::Real(0.0));
    for (amrex::MFIter mfi(ez); mfi.isValid(); ++mfi) {
        amrex::Box const& box = mfi.validbox();
        auto const arr = ez.const_array(mfi);
        int const i_begin = std::max(radial_lo, box.smallEnd(0));
        int const i_end = std::min(radial_hi, box.bigEnd(0));
#if (AMREX_SPACEDIM == 3)
        int const k_begin = box.smallEnd(2);
        int const k_end = box.bigEnd(2);
#else
        // Array4 retains a k index in an RZ/2-D build, but IntVect/Box does
        // not have a third spatial component.  The sole logical plane is k=0.
        int constexpr k_begin = 0;
        int constexpr k_end = 0;
#endif
        for (std::size_t p = 0; p < plane_count; ++p) {
            auto const sample_row = [&](int j, amrex::Real coefficient) {
                if (!(coefficient > amrex::Real(0.0))
                    || j < box.smallEnd(1) || j > box.bigEnd(1)) {
                    return;
                }
                for (int i = i_begin; i <= i_end; ++i) {
                    // pi cancels from every area-weighted mean.
                    amrex::Real const annulus_area = rrea::RreaCoreAnnulusArea(
                        i - radial_lo, plo[0], dx[0],
                        m_cd_plane_core_radius_m);
                    if (!(annulus_area > amrex::Real(0.0))) {
                        continue;
                    }
                    amrex::Real const r_center =
                        plo[0]
                        + (static_cast<amrex::Real>(i - radial_lo)
                              + amrex::Real(0.5))
                            * dx[0];
                    amrex::Real const ambient_ez =
                        RreaFieldInitializer::EvaluateBackgroundEz(
                            r_center, planes[p], m_advance_config.field_initializer);
                    for (int k = k_begin; k <= k_end; ++k) {
                        amrex::Real const weight = coefficient * annulus_area;
                        core_total_sum[p] += weight * arr(i, j, k);
                        core_ambient_sum[p] += weight * ambient_ez;
                        core_area[p] += weight;
                    }
                }
            };
            auto const& location = interpolation[p];
            if (location.lower == location.upper) {
                sample_row(location.lower, amrex::Real(1.0));
            } else {
                sample_row(location.lower, amrex::Real(1.0) - location.upper_weight);
                sample_row(location.upper, location.upper_weight);
            }
        }
    }

    auto global_flux = m_cd_plane_flux.Accumulator().Flatten();
    if (global_flux.size() > static_cast<std::size_t>(std::numeric_limits<int>::max())
        || plane_count > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
        amrex::Abort("RREA C&D plane diagnostic reduction size overflows int");
    }
    amrex::ParallelDescriptor::ReduceRealSum(
        global_flux.data(), static_cast<int>(global_flux.size()));
    amrex::ParallelDescriptor::ReduceRealSum(
        core_total_sum.data(), static_cast<int>(plane_count));
    amrex::ParallelDescriptor::ReduceRealSum(
        core_ambient_sum.data(), static_cast<int>(plane_count));
    amrex::ParallelDescriptor::ReduceRealSum(
        core_area.data(), static_cast<int>(plane_count));

    static std::string const header =
        "format_version,write_index,step,time_s,plane_index,altitude_m,"
        "all_tracked_up_weight,all_tracked_down_weight,"
        "local_runaway_up_weight,local_runaway_down_weight,"
        "e_ge_1mev_up_weight,e_ge_1mev_down_weight,"
        "local_runaway_up_r_weighted_m,local_runaway_down_r_weighted_m,"
        "local_runaway_up_r2_weighted_m2,local_runaway_down_r2_weighted_m2,"
        "core_total_ez_v_per_m,core_ambient_ez_v_per_m,"
        "core_field_perturbation_fraction";
    std::string const path = join_path(m_output_dir, "rrea_cd_plane_flux.csv");
    if (!m_cd_plane_stream_initialized) {
        collective_create_dir_all(m_output_dir);
        if (amrex::ParallelDescriptor::IOProcessor()) {
            bool const exists = amrex::FileExists(path);
            if (m_cd_plane_flux.WriteCount() == 0U) {
                if (exists && std::filesystem::file_size(path) != 0U) {
                    amrex::Abort(
                        "fresh RREA C&D plane stream refuses to overwrite a non-empty CSV");
                }
                std::ofstream fresh(path, std::ios::trunc);
                if (!fresh) {
                    amrex::FileOpenFailed(path);
                }
                fresh << header << '\n';
                fresh.flush();
                if (!fresh) {
                    amrex::Abort("RREA failed initializing C&D plane CSV: " + path);
                }
            } else {
                if (!exists) {
                    amrex::Abort(
                        "restart checkpoint records C&D plane rows but the append CSV is missing");
                }
                std::ifstream existing(path);
                if (!existing) {
                    amrex::FileOpenFailed(path);
                }
                std::string first_line;
                std::getline(existing, first_line);
                if (!first_line.empty() && first_line.back() == '\r') {
                    first_line.pop_back();
                }
                if (first_line != header) {
                    amrex::Abort("RREA C&D plane CSV header is not format v1");
                }
                std::uint64_t row_count = 0;
                std::string row;
                while (std::getline(existing, row)) {
                    if (!row.empty() && row.back() == '\r') {
                        row.pop_back();
                    }
                    if (!row.empty()) {
                        ++row_count;
                    }
                }
                std::uint64_t const expected_rows =
                    m_cd_plane_flux.WriteCount()
                    * static_cast<std::uint64_t>(plane_count);
                if (row_count != expected_rows) {
                    amrex::Abort(
                        "RREA C&D plane CSV row count does not match checkpointed write count");
                }
            }
        }
        m_cd_plane_stream_initialized = true;
    }

    if (amrex::ParallelDescriptor::IOProcessor()) {
        std::ofstream output(path, std::ios::app);
        if (!output) {
            amrex::FileOpenFailed(path);
        }
        for (std::size_t p = 0; p < plane_count; ++p) {
            if (!(core_area[p] > amrex::Real(0.0))) {
                amrex::Abort("RREA C&D plane core field average has zero area");
            }
            amrex::Real const total_ez = core_total_sum[p] / core_area[p];
            amrex::Real const ambient_ez = core_ambient_sum[p] / core_area[p];
            amrex::Real const perturbation = std::abs(total_ez - ambient_ez)
                / std::max(std::abs(ambient_ez), amrex::Real(1.0e-30));
            std::size_t const base = p * RreaPlaneFluxValuesPerPlane;
            output << std::setprecision(17)
                   << 1 << ','
                   << m_cd_plane_flux.WriteCount() << ','
                   << step << ',' << time_s << ',' << p << ','
                   << ProfileAltitudeMslAtZ(planes[p]);
            for (std::size_t value = 0; value < RreaPlaneFluxValuesPerPlane; ++value) {
                output << ',' << global_flux[base + value];
            }
            output << ',' << total_ez
                   << ',' << ambient_ez
                   << ',' << perturbation << '\n';
        }
        output.flush();
        if (!output) {
            amrex::Abort("RREA failed appending C&D plane CSV: " + path);
        }
    }
    m_cd_plane_flux.MarkWritten(step, time_s);
#endif
}

void RreaWarpXCoupling::MaybeWriteVideoFrame(
    WarpX& warpx,
    int step,
    amrex::Real time_s)
{
    if (!m_video_diag_enable || !m_initialized || m_level_bindings.empty()) {
        return;
    }
    LoadVideoFrameSchedule();
    while (m_next_video_frame < m_video_frames.size()
           && m_video_frames[m_next_video_frame].step < step) {
        ++m_next_video_frame;
    }
    if (m_next_video_frame >= m_video_frames.size()
        || m_video_frames[m_next_video_frame].step != step) {
        return;
    }

    auto const& binding = m_level_bindings[0];
    auto const prob_lo = binding.geom.ProbLoArray();
    auto const prob_hi = binding.geom.ProbHiArray();
    amrex::Real const domain_r_min_m = prob_lo[0];
    amrex::Real const domain_r_max_m = prob_hi[0];
#if (AMREX_SPACEDIM >= 2)
    amrex::Real const domain_z_min_m = prob_lo[1];
    amrex::Real const domain_z_max_m = prob_hi[1];
#else
    amrex::Real const domain_z_min_m = amrex::Real(0.0);
    amrex::Real const domain_z_max_m = amrex::Real(1.0);
#endif
    amrex::Real const r_min_m =
        std::isfinite(static_cast<double>(m_video_diag_r_min_m))
        ? amrex::max(domain_r_min_m, m_video_diag_r_min_m)
        : domain_r_min_m;
    amrex::Real const r_max_m =
        std::isfinite(static_cast<double>(m_video_diag_r_max_m))
        ? amrex::min(domain_r_max_m, m_video_diag_r_max_m)
        : domain_r_max_m;
    amrex::Real const z_min_m =
        std::isfinite(static_cast<double>(m_video_diag_z_min_m))
        ? amrex::max(domain_z_min_m, m_video_diag_z_min_m)
        : domain_z_min_m;
    amrex::Real const z_max_m =
        std::isfinite(static_cast<double>(m_video_diag_z_max_m))
        ? amrex::min(domain_z_max_m, m_video_diag_z_max_m)
        : domain_z_max_m;
    if (r_max_m <= r_min_m || z_max_m <= z_min_m) {
        amrex::Abort("RREA video diagnostic requires positive RZ extents");
    }

    int const nr = m_video_diag_nr;
    int const nz = m_video_diag_nz;
    std::size_t const cell_count =
        static_cast<std::size_t>(nr) * static_cast<std::size_t>(nz);
    std::vector<amrex::Real> electron_weight(cell_count, amrex::Real(0.0));
    std::vector<amrex::Real> positive_ion_density_volume_sum(cell_count, amrex::Real(0.0));
    std::vector<amrex::Real> positive_ion_volume(cell_count, amrex::Real(0.0));
    std::vector<amrex::Real> field_volume_sum(cell_count, amrex::Real(0.0));
    std::vector<amrex::Real> field_volume(cell_count, amrex::Real(0.0));
    // video_species_grids_2026_07 (user request): photon and positron
    // population grids are captured per frame alongside the electron map so
    // a species video (e-/e+/gamma) can be rendered later.  The same video
    // energy threshold applies to the photon energy and the positron kinetic
    // energy; disabled species leave all-zero arrays so the frame layout is
    // uniform.
    std::vector<amrex::Real> photon_weight_grid(cell_count, amrex::Real(0.0));
    std::vector<amrex::Real> positron_weight_grid(cell_count, amrex::Real(0.0));
    VideoParticleMoments particle_moments;
    VideoFieldDirectionMoments field_moments;
    amrex::Real const video_dr = (r_max_m - r_min_m) / static_cast<amrex::Real>(nr);
    amrex::Real const video_dz = (z_max_m - z_min_m) / static_cast<amrex::Real>(nz);
    amrex::Real const active_z_min =
        std::isfinite(static_cast<double>(m_profile_active_z_min_m))
        ? m_profile_active_z_min_m
        : z_min_m;
    amrex::Real const active_z_max =
        std::isfinite(static_cast<double>(m_profile_active_z_max_m))
        ? m_profile_active_z_max_m
        : z_max_m;

#if defined(WARPX_DIM_RZ)
    auto& electrons = warpx.GetPartContainer().GetParticleContainerFromName(m_seed_species_name);
    static constexpr amrex::Real electron_rest_energy_eV = kRreaElectronRestEnergyEv;
    static constexpr amrex::Real c_m_per_s = kRreaSpeedOfLightMPerS;
    for (WarpXParIter pti(electrons, 0); pti.isValid(); ++pti) {
        auto& tile = pti.GetParticleTile();
        auto& attribs = pti.GetAttribs();
        auto const* const r_data = attribs[PIdx::r].dataPtr();
        auto const* const z_data = attribs[PIdx::z].dataPtr();
        auto const* const w_data = attribs[PIdx::w].dataPtr();
        auto const* const ux_data = attribs[PIdx::ux].dataPtr();
        auto const* const uy_data = attribs[PIdx::uy].dataPtr();
        auto const* const uz_data = attribs[PIdx::uz].dataPtr();
        auto const* const theta_data = attribs[PIdx::theta].dataPtr();
        long const np = pti.numParticles();
        for (long ip = 0; ip < np; ++ip) {
            // Soft-deleted macroparticles keep their attribute slots until the
            // next compaction, so an unguarded sum counts particles the engine
            // has already removed and inflates the frame population.
            if (!tile.id(static_cast<int>(ip)).is_valid()) {
                continue;
            }
            amrex::Real const r = r_data[ip];
            amrex::Real const z = z_data[ip];
            if (r < r_min_m || r >= r_max_m || z < z_min_m || z >= z_max_m) {
                continue;
            }
            amrex::Real const u2 = ux_data[ip] * ux_data[ip]
                + uy_data[ip] * uy_data[ip]
                + uz_data[ip] * uz_data[ip];
            amrex::Real const gamma =
                std::sqrt(amrex::Real(1.0) + u2 / (c_m_per_s * c_m_per_s));
            amrex::Real const kinetic_eV =
                (gamma - amrex::Real(1.0)) * electron_rest_energy_eV;
            if (kinetic_eV < m_video_diag_energy_threshold_eV) {
                continue;
            }
            amrex::Real const particle_weight = w_data[ip];
            amrex::Real const theta = theta_data[ip];
            amrex::Real const u_norm = std::sqrt(u2);
            amrex::Real const dir_z =
                u_norm > amrex::Real(0.0) ? uz_data[ip] / u_norm : amrex::Real(1.0);
            amrex::Real const radial_dir =
                u_norm > amrex::Real(0.0)
                ? (ux_data[ip] * std::cos(theta) + uy_data[ip] * std::sin(theta)) / u_norm
                : amrex::Real(0.0);
            ++particle_moments.macro_count;
            particle_moments.weight += particle_weight;
            particle_moments.r_sum += particle_weight * r;
            particle_moments.r2_sum += particle_weight * r * r;
            particle_moments.z_sum += particle_weight * z;
            particle_moments.z2_sum += particle_weight * z * z;
            particle_moments.kinetic_sum_eV += particle_weight * kinetic_eV;
            particle_moments.uz_over_u_sum += particle_weight * dir_z;
            particle_moments.radial_over_u_sum += particle_weight * radial_dir;
            particle_moments.abs_ur_over_abs_uz_sum +=
                particle_weight * std::abs(radial_dir)
                / amrex::max(std::abs(dir_z), amrex::Real(1.0e-12));
            if (dir_z > amrex::Real(0.0)) {
                particle_moments.positive_uz_weight += particle_weight;
            } else if (dir_z < amrex::Real(0.0)) {
                particle_moments.negative_uz_weight += particle_weight;
            }
            particle_moments.min_r = amrex::min(particle_moments.min_r, r);
            particle_moments.max_r = amrex::max(particle_moments.max_r, r);
            particle_moments.min_z = amrex::min(particle_moments.min_z, z);
            particle_moments.max_z = amrex::max(particle_moments.max_z, z);
            int const ir = std::min(
                nr - 1,
                std::max(
                    0,
                    static_cast<int>(
                        std::floor((r - r_min_m) / (r_max_m - r_min_m)
                                   * static_cast<amrex::Real>(nr)))));
            int const iz = std::min(
                nz - 1,
                std::max(
                    0,
                    static_cast<int>(
                        std::floor((z - z_min_m) / (z_max_m - z_min_m)
                                   * static_cast<amrex::Real>(nz)))));
            electron_weight[static_cast<std::size_t>(iz) * nr + ir] += w_data[ip];
        }
    }

    // video_species_grids_2026_07: photon / positron population grids.  Bin
    // by macro weight exactly like the electron map; photon "energy" is the
    // proper-velocity magnitude (stored in eV), positron kinetic energy uses
    // the same relativistic reconstruction as the electron loop.
    auto bin_species_weight = [&](
        std::string const& species_name,
        bool massless,
        std::vector<amrex::Real>& out_grid) {
        auto& container =
            warpx.GetPartContainer().GetParticleContainerFromName(species_name);
        for (WarpXParIter pti(container, 0); pti.isValid(); ++pti) {
            auto& tile = pti.GetParticleTile();
            auto& attribs = pti.GetAttribs();
            auto const* const r_data = attribs[PIdx::r].dataPtr();
            auto const* const z_data = attribs[PIdx::z].dataPtr();
            auto const* const w_data = attribs[PIdx::w].dataPtr();
            auto const* const ux_data = attribs[PIdx::ux].dataPtr();
            auto const* const uy_data = attribs[PIdx::uy].dataPtr();
            auto const* const uz_data = attribs[PIdx::uz].dataPtr();
            long const np = pti.numParticles();
            for (long ip = 0; ip < np; ++ip) {
                // Same soft-delete guard as the electron frame loop above.
                if (!tile.id(static_cast<int>(ip)).is_valid()) {
                    continue;
                }
                amrex::Real const r = r_data[ip];
                amrex::Real const z = z_data[ip];
                if (r < r_min_m || r >= r_max_m || z < z_min_m || z >= z_max_m) {
                    continue;
                }
                amrex::Real const u2 = ux_data[ip] * ux_data[ip]
                    + uy_data[ip] * uy_data[ip]
                    + uz_data[ip] * uz_data[ip];
                amrex::Real energy_eV;
                if (massless) {
                    energy_eV = std::sqrt(u2);
                } else {
                    amrex::Real const gamma = std::sqrt(
                        amrex::Real(1.0) + u2 / (c_m_per_s * c_m_per_s));
                    energy_eV =
                        (gamma - amrex::Real(1.0)) * electron_rest_energy_eV;
                }
                if (energy_eV < m_video_diag_energy_threshold_eV) {
                    continue;
                }
                int const ir = std::min(
                    nr - 1,
                    std::max(
                        0,
                        static_cast<int>(
                            std::floor((r - r_min_m) / (r_max_m - r_min_m)
                                       * static_cast<amrex::Real>(nr)))));
                int const iz = std::min(
                    nz - 1,
                    std::max(
                        0,
                        static_cast<int>(
                            std::floor((z - z_min_m) / (z_max_m - z_min_m)
                                       * static_cast<amrex::Real>(nz)))));
                out_grid[static_cast<std::size_t>(iz) * nr + ir] += w_data[ip];
            }
        }
    };
    bin_species_weight(m_photon_species_name, /*massless=*/true,
                       photon_weight_grid);
    bin_species_weight(m_positron_species_name, /*massless=*/false,
                       positron_weight_grid);
#else
    amrex::Abort("RREA video diagnostic currently supports WarpX RZ builds only");
#endif

    auto const dx = binding.geom.CellSizeArray();
    auto const plo = cell_index_origin(binding.geom);
    auto const& positive_ion_mf = m_advance->Fluid(0).PositiveIonDensity();
    for (amrex::MFIter mfi(positive_ion_mf, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.validbox();
        auto const npos_arr = positive_ion_mf.const_array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
            amrex::ignore_unused(k);
            amrex::Real const r =
                plo[0] + (static_cast<amrex::Real>(i) + amrex::Real(0.5)) * dx[0];
#if (AMREX_SPACEDIM >= 2)
            amrex::Real const z =
                plo[1] + (static_cast<amrex::Real>(j) + amrex::Real(0.5)) * dx[1];
#else
            amrex::Real const z = amrex::Real(0.0);
#endif
            amrex::Real const cell_r_lo = r - amrex::Real(0.5) * dx[0];
            amrex::Real const cell_r_hi = r + amrex::Real(0.5) * dx[0];
#if (AMREX_SPACEDIM >= 2)
            amrex::Real const cell_z_lo = z - amrex::Real(0.5) * dx[1];
            amrex::Real const cell_z_hi = z + amrex::Real(0.5) * dx[1];
#else
            amrex::Real const cell_z_lo = z_min_m;
            amrex::Real const cell_z_hi = z_max_m;
#endif
            if (cell_r_hi <= r_min_m || cell_r_lo >= r_max_m
                || cell_z_hi <= z_min_m || cell_z_lo >= z_max_m) {
                return;
            }
            int const ir_lo = std::min(
                nr - 1,
                std::max(
                    0,
                    static_cast<int>(
                        std::floor((amrex::max(cell_r_lo, r_min_m) - r_min_m)
                                   / video_dr))));
            int const ir_hi = std::min(
                nr - 1,
                std::max(
                    0,
                    static_cast<int>(
                        std::ceil((amrex::min(cell_r_hi, r_max_m) - r_min_m)
                                  / video_dr) - 1)));
            int const iz_lo = std::min(
                nz - 1,
                std::max(
                    0,
                    static_cast<int>(
                        std::floor((amrex::max(cell_z_lo, z_min_m) - z_min_m)
                                   / video_dz))));
            int const iz_hi = std::min(
                nz - 1,
                std::max(
                    0,
                    static_cast<int>(
                        std::ceil((amrex::min(cell_z_hi, z_max_m) - z_min_m)
                                  / video_dz) - 1)));
            amrex::Real const npos = npos_arr(i, j, k);
            for (int iz = iz_lo; iz <= iz_hi; ++iz) {
                amrex::Real const bin_z_lo =
                    z_min_m + static_cast<amrex::Real>(iz) * video_dz;
                amrex::Real const bin_z_hi = bin_z_lo + video_dz;
                amrex::Real const overlap_z_lo = amrex::max(cell_z_lo, bin_z_lo);
                amrex::Real const overlap_z_hi = amrex::min(cell_z_hi, bin_z_hi);
                for (int ir = ir_lo; ir <= ir_hi; ++ir) {
                    amrex::Real const bin_r_lo =
                        r_min_m + static_cast<amrex::Real>(ir) * video_dr;
                    amrex::Real const bin_r_hi = bin_r_lo + video_dr;
                    amrex::Real const overlap_volume = rz_overlap_volume(
                        amrex::max(cell_r_lo, bin_r_lo),
                        amrex::min(cell_r_hi, bin_r_hi),
                        overlap_z_lo,
                        overlap_z_hi);
                    if (overlap_volume <= amrex::Real(0.0)) {
                        continue;
                    }
                    std::size_t const out_index = static_cast<std::size_t>(iz) * nr + ir;
                    positive_ion_density_volume_sum[out_index] += npos * overlap_volume;
                    positive_ion_volume[out_index] += overlap_volume;
                }
            }
        });
    }

    auto const& er_mf = *binding.efield_x;
    auto const& ez_mf = *binding.efield_z;
    for (amrex::MFIter mfi(ez_mf, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const bx = mfi.validbox();
        auto const ez_arr = ez_mf.const_array(mfi);
        auto const er_arr = er_mf.const_array(mfi);
        amrex::LoopOnCpu(bx, [&](int i, int j, int k) noexcept {
            amrex::Real const r =
                plo[0] + (static_cast<amrex::Real>(i) + amrex::Real(0.5)) * dx[0];
#if (AMREX_SPACEDIM >= 2)
            amrex::Real const z =
                plo[1] + (static_cast<amrex::Real>(j) + amrex::Real(0.5)) * dx[1];
#else
            amrex::Real const z = amrex::Real(0.0);
#endif
            amrex::Real const cell_r_lo = r - amrex::Real(0.5) * dx[0];
            amrex::Real const cell_r_hi = r + amrex::Real(0.5) * dx[0];
#if (AMREX_SPACEDIM >= 2)
            amrex::Real const cell_z_lo = z - amrex::Real(0.5) * dx[1];
            amrex::Real const cell_z_hi = z + amrex::Real(0.5) * dx[1];
#else
            amrex::Real const cell_z_lo = z_min_m;
            amrex::Real const cell_z_hi = z_max_m;
#endif
            if (cell_r_hi <= r_min_m || cell_r_lo >= r_max_m
                || cell_z_hi <= z_min_m || cell_z_lo >= z_max_m) {
                return;
            }
            int const ir_lo = std::min(
                nr - 1,
                std::max(
                    0,
                    static_cast<int>(
                        std::floor((amrex::max(cell_r_lo, r_min_m) - r_min_m)
                                   / video_dr))));
            int const ir_hi = std::min(
                nr - 1,
                std::max(
                    0,
                    static_cast<int>(
                        std::ceil((amrex::min(cell_r_hi, r_max_m) - r_min_m)
                                  / video_dr) - 1)));
            int const iz_lo = std::min(
                nz - 1,
                std::max(
                    0,
                    static_cast<int>(
                        std::floor((amrex::max(cell_z_lo, z_min_m) - z_min_m)
                                   / video_dz))));
            int const iz_hi = std::min(
                nz - 1,
                std::max(
                    0,
                    static_cast<int>(
                        std::ceil((amrex::min(cell_z_hi, z_max_m) - z_min_m)
                                  / video_dz) - 1)));
            amrex::IntVect const iv(AMREX_D_DECL(i, j, k));
            amrex::Real const er = er_mf.boxArray()[mfi.index()].contains(iv)
                ? er_arr(i, j, k)
                : amrex::Real(0.0);
            amrex::Real const ez = ez_arr(i, j, k);
            amrex::Real const abs_e_kvpm =
                std::sqrt(er * er + ez * ez) / amrex::Real(1000.0);
            if (r >= r_min_m && r <= r_max_m && z >= active_z_min && z <= active_z_max) {
                amrex::Real const volume = cell_volume_rz(binding.geom, i, j);
                amrex::Real const abs_er = std::abs(er);
                amrex::Real const abs_ez = std::abs(ez);
                amrex::Real const abs_e = std::sqrt(er * er + ez * ez);
                amrex::Real const er_over_ez =
                    abs_er / amrex::max(abs_ez, amrex::Real(1.0e-30));
                field_moments.volume += volume;
                field_moments.abs_er_volume_sum += volume * abs_er;
                field_moments.abs_ez_volume_sum += volume * abs_ez;
                field_moments.abs_e_volume_sum += volume * abs_e;
                field_moments.er_over_ez_volume_sum += volume * er_over_ez;
                field_moments.max_abs_er = amrex::max(field_moments.max_abs_er, abs_er);
                field_moments.max_abs_ez = amrex::max(field_moments.max_abs_ez, abs_ez);
                field_moments.max_abs_e = amrex::max(field_moments.max_abs_e, abs_e);
                field_moments.max_er_over_ez =
                    amrex::max(field_moments.max_er_over_ez, er_over_ez);
            }
            // Weight by RZ overlap volume, as the positive-ion grid above does
            // and as the field_moments block a few lines up already does.  Cell
            // volume scales as 2*pi*r*dr*dz, so accumulating one count per cell
            // over-weights small-radius cells relative to the volume they
            // actually represent and biases the displayed |E| toward the axis.
            for (int iz = iz_lo; iz <= iz_hi; ++iz) {
                amrex::Real const bin_z_lo =
                    z_min_m + static_cast<amrex::Real>(iz) * video_dz;
                amrex::Real const bin_z_hi = bin_z_lo + video_dz;
                amrex::Real const overlap_z_lo = amrex::max(cell_z_lo, bin_z_lo);
                amrex::Real const overlap_z_hi = amrex::min(cell_z_hi, bin_z_hi);
                for (int ir = ir_lo; ir <= ir_hi; ++ir) {
                    amrex::Real const bin_r_lo =
                        r_min_m + static_cast<amrex::Real>(ir) * video_dr;
                    amrex::Real const bin_r_hi = bin_r_lo + video_dr;
                    amrex::Real const overlap_volume = rz_overlap_volume(
                        amrex::max(cell_r_lo, bin_r_lo),
                        amrex::min(cell_r_hi, bin_r_hi),
                        overlap_z_lo,
                        overlap_z_hi);
                    if (overlap_volume <= amrex::Real(0.0)) {
                        continue;
                    }
                    std::size_t const out_index = static_cast<std::size_t>(iz) * nr + ir;
                    field_volume_sum[out_index] += abs_e_kvpm * overlap_volume;
                    field_volume[out_index] += overlap_volume;
                }
            }
        });
    }

    global_vector_sum(electron_weight);
    global_vector_sum(photon_weight_grid);
    global_vector_sum(positron_weight_grid);
    global_vector_sum(positive_ion_density_volume_sum);
    global_vector_sum(positive_ion_volume);
    global_vector_sum(field_volume_sum);
    global_vector_sum(field_volume);
    // batched_reductions_2026_07: batch the frame moment scalars into one
    // array allreduce per op type instead of ~28 scalar allreduces per frame.
    particle_moments.macro_count = global_count_sum(particle_moments.macro_count);
    {
        std::vector<amrex::Real> moment_sums = {
            particle_moments.weight,
            particle_moments.r_sum,
            particle_moments.r2_sum,
            particle_moments.z_sum,
            particle_moments.z2_sum,
            particle_moments.kinetic_sum_eV,
            particle_moments.uz_over_u_sum,
            particle_moments.radial_over_u_sum,
            particle_moments.abs_ur_over_abs_uz_sum,
            particle_moments.positive_uz_weight,
            particle_moments.negative_uz_weight,
            field_moments.volume,
            field_moments.abs_er_volume_sum,
            field_moments.abs_ez_volume_sum,
            field_moments.abs_e_volume_sum,
            field_moments.er_over_ez_volume_sum};
        global_vector_sum(moment_sums);
        std::size_t moment_index = 0;
        particle_moments.weight = moment_sums[moment_index++];
        particle_moments.r_sum = moment_sums[moment_index++];
        particle_moments.r2_sum = moment_sums[moment_index++];
        particle_moments.z_sum = moment_sums[moment_index++];
        particle_moments.z2_sum = moment_sums[moment_index++];
        particle_moments.kinetic_sum_eV = moment_sums[moment_index++];
        particle_moments.uz_over_u_sum = moment_sums[moment_index++];
        particle_moments.radial_over_u_sum = moment_sums[moment_index++];
        particle_moments.abs_ur_over_abs_uz_sum = moment_sums[moment_index++];
        particle_moments.positive_uz_weight = moment_sums[moment_index++];
        particle_moments.negative_uz_weight = moment_sums[moment_index++];
        field_moments.volume = moment_sums[moment_index++];
        field_moments.abs_er_volume_sum = moment_sums[moment_index++];
        field_moments.abs_ez_volume_sum = moment_sums[moment_index++];
        field_moments.abs_e_volume_sum = moment_sums[moment_index++];
        field_moments.er_over_ez_volume_sum = moment_sums[moment_index++];
        std::vector<amrex::Real> moment_maxes = {
            particle_moments.max_r,
            particle_moments.max_z,
            field_moments.max_abs_er,
            field_moments.max_abs_ez,
            field_moments.max_abs_e,
            field_moments.max_er_over_ez};
        global_vector_max(moment_maxes);
        particle_moments.max_r = moment_maxes[0];
        particle_moments.max_z = moment_maxes[1];
        field_moments.max_abs_er = moment_maxes[2];
        field_moments.max_abs_ez = moment_maxes[3];
        field_moments.max_abs_e = moment_maxes[4];
        field_moments.max_er_over_ez = moment_maxes[5];
    }
    particle_moments.min_r = global_real_min(particle_moments.min_r);
    particle_moments.min_z = global_real_min(particle_moments.min_z);
    if (particle_moments.weight <= amrex::Real(0.0)) {
        particle_moments.min_r = amrex::Real(0.0);
        particle_moments.max_r = amrex::Real(0.0);
        particle_moments.min_z = amrex::Real(0.0);
        particle_moments.max_z = amrex::Real(0.0);
    }

    std::vector<amrex::Real> electron_density(cell_count, amrex::Real(0.0));
    std::vector<amrex::Real> photon_density(cell_count, amrex::Real(0.0));
    std::vector<amrex::Real> positron_density(cell_count, amrex::Real(0.0));
    std::vector<amrex::Real> positive_ion_density(cell_count, amrex::Real(0.0));
    std::vector<amrex::Real> abs_e_kvpm(cell_count, amrex::Real(0.0));
    amrex::Real total_energetic_weight = amrex::Real(0.0);
    amrex::Real total_photon_weight = amrex::Real(0.0);
    amrex::Real total_positron_weight = amrex::Real(0.0);
    amrex::Real max_density = amrex::Real(0.0);
    amrex::Real max_photon_density = amrex::Real(0.0);
    amrex::Real max_positron_density = amrex::Real(0.0);
    amrex::Real max_positive_ion_density = amrex::Real(0.0);
    amrex::Real min_abs_e = std::numeric_limits<amrex::Real>::infinity();
    amrex::Real max_abs_e = amrex::Real(0.0);
    for (int iz = 0; iz < nz; ++iz) {
        for (int ir = 0; ir < nr; ++ir) {
            std::size_t const index = static_cast<std::size_t>(iz) * nr + ir;
            amrex::Real const bin_volume =
                video_bin_volume_rz(ir, nr, nz, r_min_m, r_max_m, z_min_m, z_max_m);
            if (bin_volume > amrex::Real(0.0)) {
                electron_density[index] = electron_weight[index] / bin_volume;
                photon_density[index] = photon_weight_grid[index] / bin_volume;
                positron_density[index] =
                    positron_weight_grid[index] / bin_volume;
            }
            if (positive_ion_volume[index] > amrex::Real(0.0)) {
                positive_ion_density[index] =
                    positive_ion_density_volume_sum[index] / positive_ion_volume[index];
            }
            if (field_volume[index] > amrex::Real(0.0)) {
                abs_e_kvpm[index] = field_volume_sum[index] / field_volume[index];
            }
            total_energetic_weight += electron_weight[index];
            total_photon_weight += photon_weight_grid[index];
            total_positron_weight += positron_weight_grid[index];
            max_density = amrex::max(max_density, electron_density[index]);
            max_photon_density =
                amrex::max(max_photon_density, photon_density[index]);
            max_positron_density =
                amrex::max(max_positron_density, positron_density[index]);
            max_positive_ion_density =
                amrex::max(max_positive_ion_density, positive_ion_density[index]);
            if (abs_e_kvpm[index] > amrex::Real(0.0)) {
                min_abs_e = amrex::min(min_abs_e, abs_e_kvpm[index]);
                max_abs_e = amrex::max(max_abs_e, abs_e_kvpm[index]);
            }
        }
    }
    if (!std::isfinite(static_cast<double>(min_abs_e))) {
        min_abs_e = amrex::Real(0.0);
    }

    while (m_next_video_frame < m_video_frames.size()
           && m_video_frames[m_next_video_frame].step == step) {
        auto const request = m_video_frames[m_next_video_frame];
        if (!m_video_stream_initialized && m_video_frame_write_count > 0) {
            // Restarted run: the checkpoint restored an already-advanced frame
            // counter, so the stream files hold earlier frames.  Re-running
            // the truncating initialization would destroy them; verify the
            // binary stream is present and resume in append mode instead.
            if (amrex::ParallelDescriptor::IOProcessor()) {
                std::ifstream existing(
                    join_path(m_video_diag_output_dir, "video_frames.bin"),
                    std::ios::binary);
                if (!existing) {
                    amrex::Abort(
                        "RREA video restart: video_frames.bin is missing from "
                        + m_video_diag_output_dir
                        + " although the checkpoint records "
                        + std::to_string(m_video_frame_write_count)
                        + " already-written frames");
                }
            }
            m_video_stream_initialized = true;
        }
        if (!m_video_stream_initialized) {
            collective_create_dir_all(m_video_diag_output_dir);
            if (amrex::ParallelDescriptor::IOProcessor()) {
                {
                    std::ofstream frames(
                        join_path(m_video_diag_output_dir, "video_frames.bin"),
                        std::ios::binary | std::ios::trunc);
                    if (!frames) {
                        amrex::FileOpenFailed(
                            join_path(m_video_diag_output_dir, "video_frames.bin"));
                    }
                }
                {
                    std::ofstream metadata(
                        join_path(m_video_diag_output_dir, "video_frame_metadata.csv"),
                        std::ios::trunc);
                    if (!metadata) {
                        amrex::FileOpenFailed(
                            join_path(m_video_diag_output_dir, "video_frame_metadata.csv"));
                    }
                    metadata
                        << "write_index,capture_index,step,time_s,target_time_s,nr,nz,"
                        << "r_min_m,r_max_m,z_min_m,z_max_m,altitude_msl_at_z0_m,"
                        << "energy_threshold_eV,total_energetic_weight,"
                        << "max_energetic_density_m3,max_positive_ion_density_m3,"
                        << "min_abs_E_kVpm,max_abs_E_kVpm,"
                        << "total_photon_ge_threshold_weight,"
                        << "max_photon_ge_threshold_density_m3,"
                        << "total_positron_ge_threshold_weight,"
                        << "max_positron_ge_threshold_density_m3\n";
                }
                {
                    std::ofstream particles(
                        join_path(m_video_diag_output_dir, "particle_moments.csv"),
                        std::ios::trunc);
                    if (!particles) {
                        amrex::FileOpenFailed(
                            join_path(m_video_diag_output_dir, "particle_moments.csv"));
                    }
                    particles
                        << "write_index,capture_index,step,time_s,target_time_s,"
                        << "energetic_macro_count,energetic_weight,"
                        << "mean_r_m,rms_r_m,min_r_m,max_r_m,"
                        << "mean_z_m,rms_z_m,min_z_m,max_z_m,"
                        << "mean_kinetic_energy_eV,mean_uz_over_u,"
                        << "mean_radial_u_over_u,mean_abs_radial_over_abs_z,"
                        << "fraction_uz_positive,fraction_uz_negative\n";
                }
                {
                    std::ofstream fields(
                        join_path(m_video_diag_output_dir, "field_direction_moments.csv"),
                        std::ios::trunc);
                    if (!fields) {
                        amrex::FileOpenFailed(
                            join_path(m_video_diag_output_dir, "field_direction_moments.csv"));
                    }
                    fields
                        << "write_index,capture_index,step,time_s,target_time_s,"
                        << "active_z_min_m,active_z_max_m,volume_m3,"
                        << "mean_abs_Er_kVpm,mean_abs_Ez_kVpm,mean_abs_E_kVpm,"
                        << "mean_abs_Er_over_abs_Ez,max_abs_Er_kVpm,"
                        << "max_abs_Ez_kVpm,max_abs_E_kVpm,max_abs_Er_over_abs_Ez,"
                        << "max_abs_E_over_E0_peak\n";
                }
                {
                    std::ofstream summary(
                        join_path(m_video_diag_output_dir, "video_capture_metadata.json"),
                        std::ios::trunc);
                    if (!summary) {
                        amrex::FileOpenFailed(
                            join_path(m_video_diag_output_dir, "video_capture_metadata.json"));
                    }
                    summary << std::setprecision(17)
                            << "{\n"
                            << "  \"format\": \"rrea_video_frames_binary_v3\",\n"
                            << "  \"array_order\": \"z_major_r_minor\",\n"
                            // video_species_grids_2026_07: photon/positron
                            // population grids appended (append-only order so
                            // name-based readers of the v2 arrays are
                            // unaffected; the renderer derives its frame
                            // stride from this list).
                            << "  \"arrays_per_frame\": [\"n_energetic_e_ge_threshold_m3\", \"n_positive_ion_m3\", \"abs_E_kVpm\", \"n_photon_ge_threshold_m3\", \"n_positron_ge_threshold_m3\"],\n"
                            << "  \"real_size_bytes\": " << sizeof(amrex::Real) << ",\n"
                            << "  \"nr\": " << nr << ",\n"
                            << "  \"nz\": " << nz << ",\n"
                            << "  \"r_min_m\": " << r_min_m << ",\n"
                            << "  \"r_max_m\": " << r_max_m << ",\n"
                            << "  \"z_min_m\": " << z_min_m << ",\n"
                            << "  \"z_max_m\": " << z_max_m << ",\n"
                            << "  \"altitude_msl_at_z0_m\": " << m_profile_altitude_msl_at_z0_m << ",\n"
                            << "  \"field_taper_r_start_m\": "
                            << m_advance_config.field_initializer.taper_r_start_m << ",\n"
                            << "  \"field_taper_r_end_m\": "
                            << m_advance_config.field_initializer.taper_r_end_m << ",\n"
                            << "  \"energy_threshold_eV\": " << m_video_diag_energy_threshold_eV << ",\n"
                            << "  \"density_profile_path\": \""
                            << json_escape(m_density_profile_path) << "\",\n"
                            << "  \"transport_density_profile_enabled\": "
                            << (m_transport_density_profile_enabled ? 1 : 0) << ",\n"
                            << "  \"transport_density_ratio\": "
                            << m_transport_density_ratio << ",\n"
                            << "  \"ion_drift_enable\": "
                            << (m_advance_config.fluid.ion_drift_enable ? 1 : 0) << ",\n"
                            << "  \"ion_mobility_model_input\": \""
                            << json_escape(m_ion_mobility_model) << "\",\n"
                            << "  \"cxx_low_energy_mobility_model_effective\": \""
                            << json_escape(m_advance_config.fluid.ion_mobility_model)
                            << "\",\n"
                            << "  \"positive_ion_mobility_m2_per_vs\": "
                            << m_advance_config.fluid.positive_ion_mobility_m2_per_vs << ",\n"
                            << "  \"negative_ion_mobility_m2_per_vs\": "
                            << m_advance_config.fluid.negative_ion_mobility_m2_per_vs << ",\n"
                            << "  \"positive_ion_reduced_mobility_stp_m2_per_vs\": "
                            << m_positive_ion_reduced_mobility_stp_m2_per_vs << ",\n"
                            << "  \"negative_ion_reduced_mobility_stp_m2_per_vs\": "
                            << m_negative_ion_reduced_mobility_stp_m2_per_vs << ",\n"
                            << "  \"ion_mobility_density_ratio_floor\": "
                            << m_ion_mobility_density_ratio_floor << ",\n"
                            << "  \"ion_drift_cfl\": "
                            << m_advance_config.fluid.ion_drift_cfl << ",\n"
                            << "  \"frame_schedule_file\": \""
                            << json_escape(m_video_diag_frame_schedule_path) << "\",\n"
                             << "  \"cloud_current_closure\": "
                             << (m_cloud_current_closure ? 1 : 0) << ",\n"
                            << "  \"case_id\": \"" << json_escape(m_case_id) << "\"\n"
                            << "}\n";
                }
            }
            m_video_stream_initialized = true;
        }

        if (amrex::ParallelDescriptor::IOProcessor()) {
            {
                std::ofstream frames(
                    join_path(m_video_diag_output_dir, "video_frames.bin"),
                    std::ios::binary | std::ios::app);
                if (!frames) {
                    amrex::FileOpenFailed(join_path(m_video_diag_output_dir, "video_frames.bin"));
                }
                frames.write(
                    reinterpret_cast<char const*>(electron_density.data()),
                    static_cast<std::streamsize>(
                        electron_density.size() * sizeof(amrex::Real)));
                frames.write(
                    reinterpret_cast<char const*>(positive_ion_density.data()),
                    static_cast<std::streamsize>(
                        positive_ion_density.size() * sizeof(amrex::Real)));
                frames.write(
                    reinterpret_cast<char const*>(abs_e_kvpm.data()),
                    static_cast<std::streamsize>(
                        abs_e_kvpm.size() * sizeof(amrex::Real)));
                frames.write(
                    reinterpret_cast<char const*>(photon_density.data()),
                    static_cast<std::streamsize>(
                        photon_density.size() * sizeof(amrex::Real)));
                frames.write(
                    reinterpret_cast<char const*>(positron_density.data()),
                    static_cast<std::streamsize>(
                        positron_density.size() * sizeof(amrex::Real)));
            }
            {
                std::ofstream metadata(
                    join_path(m_video_diag_output_dir, "video_frame_metadata.csv"),
                    std::ios::app);
                if (!metadata) {
                    amrex::FileOpenFailed(
                        join_path(m_video_diag_output_dir, "video_frame_metadata.csv"));
                }
                metadata << std::setprecision(17)
                         << m_video_frame_write_count << ","
                         << request.capture_index << ","
                         << step << ","
                         << time_s << ","
                         << request.target_time_s << ","
                         << nr << ","
                         << nz << ","
                         << r_min_m << ","
                         << r_max_m << ","
                         << z_min_m << ","
                         << z_max_m << ","
                         << m_profile_altitude_msl_at_z0_m << ","
                         << m_video_diag_energy_threshold_eV << ","
                         << total_energetic_weight << ","
                         << max_density << ","
                         << max_positive_ion_density << ","
                         << min_abs_e << ","
                         << max_abs_e << ","
                         << total_photon_weight << ","
                         << max_photon_density << ","
                         << total_positron_weight << ","
                         << max_positron_density << "\n";
            }
            {
                amrex::Real const inv_weight =
                    particle_moments.weight > amrex::Real(0.0)
                    ? amrex::Real(1.0) / particle_moments.weight
                    : amrex::Real(0.0);
                amrex::Real const mean_r = particle_moments.r_sum * inv_weight;
                amrex::Real const mean_z = particle_moments.z_sum * inv_weight;
                amrex::Real const rms_r =
                    particle_moments.weight > amrex::Real(0.0)
                    ? std::sqrt(amrex::max(
                        particle_moments.r2_sum * inv_weight,
                        amrex::Real(0.0)))
                    : amrex::Real(0.0);
                amrex::Real const rms_z =
                    particle_moments.weight > amrex::Real(0.0)
                    ? std::sqrt(amrex::max(
                        particle_moments.z2_sum * inv_weight,
                        amrex::Real(0.0)))
                    : amrex::Real(0.0);
                std::ofstream particles(
                    join_path(m_video_diag_output_dir, "particle_moments.csv"),
                    std::ios::app);
                if (!particles) {
                    amrex::FileOpenFailed(
                        join_path(m_video_diag_output_dir, "particle_moments.csv"));
                }
                particles << std::setprecision(17)
                          << m_video_frame_write_count << ","
                          << request.capture_index << ","
                          << step << ","
                          << time_s << ","
                          << request.target_time_s << ","
                          << particle_moments.macro_count << ","
                          << particle_moments.weight << ","
                          << mean_r << ","
                          << rms_r << ","
                          << particle_moments.min_r << ","
                          << particle_moments.max_r << ","
                          << mean_z << ","
                          << rms_z << ","
                          << particle_moments.min_z << ","
                          << particle_moments.max_z << ","
                          << particle_moments.kinetic_sum_eV * inv_weight << ","
                          << particle_moments.uz_over_u_sum * inv_weight << ","
                          << particle_moments.radial_over_u_sum * inv_weight << ","
                          << particle_moments.abs_ur_over_abs_uz_sum * inv_weight << ","
                          << particle_moments.positive_uz_weight * inv_weight << ","
                          << particle_moments.negative_uz_weight * inv_weight << "\n";
            }
            {
                amrex::Real const inv_volume =
                    field_moments.volume > amrex::Real(0.0)
                    ? amrex::Real(1.0) / field_moments.volume
                    : amrex::Real(0.0);
                amrex::Real const e0_peak =
                    std::abs(m_advance_config.field_initializer.ez_acceleration_v_per_m);
                std::ofstream fields(
                    join_path(m_video_diag_output_dir, "field_direction_moments.csv"),
                    std::ios::app);
                if (!fields) {
                    amrex::FileOpenFailed(
                        join_path(m_video_diag_output_dir, "field_direction_moments.csv"));
                }
                fields << std::setprecision(17)
                       << m_video_frame_write_count << ","
                       << request.capture_index << ","
                       << step << ","
                       << time_s << ","
                       << request.target_time_s << ","
                       << active_z_min << ","
                       << active_z_max << ","
                       << field_moments.volume << ","
                       << field_moments.abs_er_volume_sum * inv_volume / amrex::Real(1000.0) << ","
                       << field_moments.abs_ez_volume_sum * inv_volume / amrex::Real(1000.0) << ","
                       << field_moments.abs_e_volume_sum * inv_volume / amrex::Real(1000.0) << ","
                       << field_moments.er_over_ez_volume_sum * inv_volume << ","
                       << field_moments.max_abs_er / amrex::Real(1000.0) << ","
                       << field_moments.max_abs_ez / amrex::Real(1000.0) << ","
                       << field_moments.max_abs_e / amrex::Real(1000.0) << ","
                       << field_moments.max_er_over_ez << ","
                       << (e0_peak > amrex::Real(0.0)
                           ? field_moments.max_abs_e / e0_peak
                           : amrex::Real(0.0))
                       << "\n";
            }
        }
        ++m_video_frame_write_count;
        ++m_next_video_frame;
    }
}

void RreaWarpXCoupling::AppendReducedDiagnostics(
    std::string const& dir,
    int step,
    amrex::Real time_s) const
{
    if (!m_initialized || !m_advance || !m_events) {
        return;
    }
    auto const& fluid = m_advance->Fluid(0);
    auto const& geom0 = m_level_bindings[0].geom;
    amrex::Real const total_ne_low = sum_field(fluid.LowElectronDensity());
    amrex::Real const total_n_pos = sum_field(fluid.PositiveIonDensity());
    amrex::Real const total_n_neg = sum_field(fluid.NegativeIonDensity());
    amrex::Real const total_rho_fluid = sum_field(fluid.FluidChargeDensity());
    amrex::Real const n_low_e_real =
        volume_integral_rz(fluid.LowElectronDensity(), geom0);
    amrex::Real const n_pos_real =
        volume_integral_rz(fluid.PositiveIonDensity(), geom0);
    amrex::Real const n_neg_real =
        volume_integral_rz(fluid.NegativeIonDensity(), geom0);
    amrex::Real const rho_fluid_c =
        volume_integral_rz(fluid.FluidChargeDensity(), geom0);
    amrex::Real const n_kinetic_e_real = species_weight(m_seed_species_name);
    amrex::Real const n_kinetic_e_ge_1mev_real =
        electron_species_weight_above_energy(m_seed_species_name, amrex::Real(1.0e6));
    // Near-cutoff band census.  Every "low" bucket in this file is defined
    // relative to the CURRENT transport cutoff, so weight sitting just above
    // it is invisible inside the undifferentiated kinetic bucket.  The probe
    // sits at 100 keV -- the runaway threshold at the E125 field peak
    // (eps_th ~ 98 keV) -- so the complement of these columns is the weight
    // that is transported but NOT runaway-capable, which is what a rise in
    // the cutoff removes first.  A probe at or below the cutoff would return
    // the species total and measure nothing; keeping the energy in the column
    // name rather than a deck knob means changing it renames the column, so
    // old data cannot be misread.
    amrex::Real const n_kinetic_e_ge_100kev_real =
        electron_species_weight_above_energy(m_seed_species_name, amrex::Real(1.0e5));
    amrex::Real const n_positron_ge_100kev_real =
        electron_species_weight_above_energy(m_positron_species_name, amrex::Real(1.0e5));
    amrex::Real const n_photon_real = species_weight(m_photon_species_name);
    amrex::Real const n_positron_real = species_weight(m_positron_species_name);
    amrex::Real const n_inst_e_real = n_kinetic_e_real + n_low_e_real;
    // batched_reductions_2026_07: gather all per-append scalar counters into
    // two array allreduces (long-sum, real-sum) instead of sequential scalar
    // allreduces.  Elementwise arithmetic is unchanged; the unpack order below
    // matches the initializer order exactly.
    std::vector<amrex::Long> batched_counts = {
        static_cast<amrex::Long>(m_kinetic_secondary_electron_count),
        static_cast<amrex::Long>(m_photon_created_count),
        static_cast<amrex::Long>(m_photon_interaction_count),
        static_cast<amrex::Long>(m_electron_brems_photon_count),
        static_cast<amrex::Long>(m_positron_created_count),
        static_cast<amrex::Long>(m_compton_interaction_count),
        static_cast<amrex::Long>(m_photoelectric_interaction_count),
        static_cast<amrex::Long>(m_pair_production_count),
        static_cast<amrex::Long>(m_pair_nuclear_count),
        static_cast<amrex::Long>(m_pair_triplet_count),
        static_cast<amrex::Long>(m_positron_thermalized_count),
        static_cast<amrex::Long>(m_positron_bhabha_event_count),
        static_cast<amrex::Long>(m_positron_brems_event_count),
        static_cast<amrex::Long>(m_positron_annihilation_count),
        static_cast<amrex::Long>(m_positron_annihilation_at_rest_count),
        static_cast<amrex::Long>(m_positron_annihilation_in_flight_count),
        static_cast<amrex::Long>(m_hard_moller_event_count)};
    global_vector_long_sum(batched_counts);
    std::size_t batched_count_index = 0;
    auto next_batched_count = [&]() {
        return static_cast<std::uint64_t>(batched_counts[batched_count_index++]);
    };
    std::vector<amrex::Real> batched_sums = {
        m_kinetic_secondary_weight,
        m_photon_created_weight,
        m_photon_interaction_weight,
        m_total_brems_photon_energy_eV,
        m_photon_continuous_soft_brems_energy_eV,
        m_transport_ionization_weight,
        m_transport_low_secondary_weight,
        m_transport_kinetic_secondary_weight,
        m_transport_energy_loss_eV,
        m_positron_created_weight,
        m_compton_interaction_weight,
        m_photoelectric_interaction_weight,
        m_pair_production_weight,
        m_pair_nuclear_weight,
        m_pair_triplet_weight,
        m_pair_recoil_electron_energy_eV,
        m_pair_local_deposit_energy_eV,
        m_photon_seeded_electron_weight,
        m_photon_seeded_positron_weight,
        m_photon_seeded_kinetic_electron_weight,
        m_photon_seeded_low_electron_weight,
        m_photon_seeded_kinetic_positron_weight,
        m_photon_seeded_below_cutoff_positron_weight,
        m_photon_absorbed_energy_eV,
        m_positron_transport_energy_loss_eV,
        m_positron_annihilation_photon_energy_eV};
    global_vector_sum(batched_sums);
    std::size_t batched_sum_index = 0;
    auto next_batched_sum = [&]() {
        return batched_sums[batched_sum_index++];
    };
    std::uint64_t const global_kinetic_secondary_electron_count = next_batched_count();
    std::uint64_t const global_photon_created_count = next_batched_count();
    std::uint64_t const global_photon_interaction_count = next_batched_count();
    std::uint64_t const global_electron_brems_photon_count = next_batched_count();
    std::uint64_t const global_positron_created_count = next_batched_count();
    std::uint64_t const global_compton_interaction_count = next_batched_count();
    std::uint64_t const global_photoelectric_interaction_count = next_batched_count();
    std::uint64_t const global_pair_production_count = next_batched_count();
    std::uint64_t const global_pair_nuclear_count = next_batched_count();
    std::uint64_t const global_pair_triplet_count = next_batched_count();
    std::uint64_t const global_positron_thermalized_count = next_batched_count();
    std::uint64_t const global_positron_bhabha_event_count = next_batched_count();
    std::uint64_t const global_positron_brems_event_count = next_batched_count();
    std::uint64_t const global_positron_annihilation_count = next_batched_count();
    std::uint64_t const global_positron_annihilation_at_rest_count = next_batched_count();
    std::uint64_t const global_positron_annihilation_in_flight_count = next_batched_count();
    std::uint64_t const global_hard_moller_event_count = next_batched_count();
    amrex::Real const global_kinetic_secondary_weight = next_batched_sum();
    amrex::Real const global_photon_created_weight = next_batched_sum();
    amrex::Real const global_photon_interaction_weight = next_batched_sum();
    amrex::Real const global_total_brems_photon_energy_eV = next_batched_sum();
    amrex::Real const global_photon_continuous_soft_brems_energy_eV = next_batched_sum();
    amrex::Real const global_transport_ionization_weight = next_batched_sum();
    amrex::Real const global_transport_low_secondary_weight = next_batched_sum();
    amrex::Real const global_transport_kinetic_secondary_weight = next_batched_sum();
    amrex::Real const global_transport_energy_loss_eV = next_batched_sum();
    amrex::Real const global_positron_created_weight = next_batched_sum();
    amrex::Real const global_compton_interaction_weight = next_batched_sum();
    amrex::Real const global_photoelectric_interaction_weight = next_batched_sum();
    amrex::Real const global_pair_production_weight = next_batched_sum();
    amrex::Real const global_pair_nuclear_weight = next_batched_sum();
    amrex::Real const global_pair_triplet_weight = next_batched_sum();
    amrex::Real const global_pair_recoil_electron_energy_eV = next_batched_sum();
    amrex::Real const global_pair_local_deposit_energy_eV = next_batched_sum();
    amrex::Real const global_photon_seeded_electron_weight = next_batched_sum();
    amrex::Real const global_photon_seeded_positron_weight = next_batched_sum();
    amrex::Real const global_photon_seeded_kinetic_electron_weight = next_batched_sum();
    amrex::Real const global_photon_seeded_low_electron_weight = next_batched_sum();
    amrex::Real const global_photon_seeded_kinetic_positron_weight = next_batched_sum();
    amrex::Real const global_photon_seeded_below_cutoff_positron_weight = next_batched_sum();
    amrex::Real const global_photon_absorbed_energy_eV = next_batched_sum();
    amrex::Real const global_positron_transport_energy_loss_eV = next_batched_sum();
    amrex::Real const global_positron_annihilation_photon_energy_eV = next_batched_sum();
    if (batched_count_index != batched_counts.size()
        || batched_sum_index != batched_sums.size()) {
        amrex::Abort("RREA reduced-diagnostic registry index mismatch");
    }
    amrex::Real const n_cumulative_e_created =
        m_injected_physical_weight
        + global_transport_low_secondary_weight
        + global_transport_kinetic_secondary_weight;
    amrex::Real const max_ne_low = max_field(fluid.LowElectronDensity());
    amrex::Real const max_sigma = max_field(fluid.Conductivity());
    amrex::Real const min_tau_m = min_field(fluid.MaxwellTime());
    auto const& field_init = m_advance_config.field_initializer;
    amrex::Real const e0_abs = std::abs(field_init.ez_acceleration_v_per_m);
    // The field_fraction_*_accel_region columns cover only where the ambient
    // field is imposed: the profile-active band when an altitude profile is
    // loaded (else z <= acceleration_z_max_m), inside the taper core.  The
    // taper fade and the profile's vertical nulls are ~0-ambient geometry from
    // t=0, so including them floors min/p10 and reads as instant screening.
    bool const profile_band_valid =
        std::isfinite(static_cast<double>(m_profile_active_z_min_m))
        && std::isfinite(static_cast<double>(m_profile_active_z_max_m))
        && m_profile_active_z_max_m > m_profile_active_z_min_m;
    auto const field_metrics = acceleration_field_metrics_rz(
        *m_level_bindings[0].efield_z,
        geom0,
        e0_abs,
        profile_band_valid ? m_profile_active_z_min_m : amrex::Real(0.0),
        profile_band_valid ? m_profile_active_z_max_m
                           : amrex::Real(field_init.acceleration_z_max_m),
        field_init.TaperActive()
            ? amrex::Real(field_init.taper_r_start_m)
            : std::numeric_limits<amrex::Real>::infinity());
    // Realized E/N over the same acceleration region as the field-fraction
    // columns (Phase 1 of the en_table closure rollout): always on, so the
    // production band is known BEFORE the table model is enabled dynamically
    // and stays audited afterwards.
    auto const en_metrics = en_td_region_metrics_rz(
        *m_level_bindings[0].efield_x,
        *m_level_bindings[0].efield_z,
        m_level_bindings[0].density_ratio,
        amrex::Real(m_advance_config.fluid.transport_density_ratio),
        fluid.LowElectronDensity(),
        m_events->LowElectronSourceRate(0),
        geom0,
        profile_band_valid ? m_profile_active_z_min_m : amrex::Real(0.0),
        profile_band_valid ? m_profile_active_z_max_m
                           : amrex::Real(field_init.acceleration_z_max_m),
        field_init.TaperActive()
            ? amrex::Real(field_init.taper_r_start_m)
            : std::numeric_limits<amrex::Real>::infinity());
    static constexpr std::array<amrex::Real, 5> channel_radii_m = {
        amrex::Real(42.0),
        amrex::Real(50.0),
        amrex::Real(100.0),
        amrex::Real(200.0),
        amrex::Real(1200.0)};
    static constexpr std::array<char const*, 5> channel_labels = {
        "r42m",
        "r50m",
        "r100m",
        "r200m",
        "r1200m"};
    std::vector<std::pair<std::string, amrex::Real>> extra_metrics;
    extra_metrics.reserve(64);
    // radio_current_moment_2026_07: global vertical current moments [A*m]
    // for offline radio-waveform reconstruction.  The fluid conduction
    // moment is integral sigma*Ez dV over the whole domain (sigma already
    // sums the low-energy electron and both ion drift channels); the kinetic
    // moments are exact per-macro sums q*w*v_z over every energy, so the
    // >=1 MeV column directly validates the offline -e*N*<beta_z>*c
    // approximation.  Diagnostics only; nothing feeds back into the physics.
    std::vector<amrex::Real> current_profile_fluid;
    std::vector<amrex::Real> current_profile_kinetic_e;
    std::vector<amrex::Real> current_profile_positron;
    amrex::Real current_profile_z_lo = amrex::Real(0.0);
    amrex::Real current_profile_z_hi = amrex::Real(0.0);
    {
        static constexpr amrex::Real elementary_charge_C = amrex::Real(rrea::qe);
        static constexpr amrex::Real electron_rest_energy_eV = kRreaElectronRestEnergyEv;
        auto const global_ohmic = ohmic_discharge_metrics_rz(
            *m_level_bindings[0].efield_z,
            fluid.Conductivity(),
            geom0,
            geom0.ProbLo(1),
            geom0.ProbHi(1),
            std::numeric_limits<amrex::Real>::max());
        extra_metrics.emplace_back(
            "global_jz_fluid_A_m",
            global_ohmic.mean_sigma_ez_A_per_m2 * global_ohmic.volume_m3);
        extra_metrics.emplace_back(
            "fluid_current_rms_r_m", global_ohmic.fluid_current_rms_r_m);
        extra_metrics.emplace_back(
            "fluid_current_rms_z_m", global_ohmic.fluid_current_rms_z_m);
        extra_metrics.emplace_back(
            "global_jz_kinetic_e_A_m",
            species_current_moment_z_A_m(
                m_seed_species_name,
                -elementary_charge_C,
                electron_rest_energy_eV,
                amrex::Real(0.0)));
        extra_metrics.emplace_back(
            "global_jz_kinetic_e_ge_1MeV_A_m",
            species_current_moment_z_A_m(
                m_seed_species_name,
                -elementary_charge_C,
                electron_rest_energy_eV,
                amrex::Real(1.0e6)));
        extra_metrics.emplace_back(
            "global_jz_positron_A_m",
            species_current_moment_z_A_m(
                m_positron_species_name,
                elementary_charge_C,
                electron_rest_energy_eV,
                amrex::Real(0.0)));
        // current_profile_2026_07 (B3): z-binned partial sums of the same
        // moments, one batched allreduce for all three components.
        current_profile_z_lo = geom0.ProbLo(1);
        current_profile_z_hi = geom0.ProbHi(1);
        amrex::Real const inv_dz_bin =
            static_cast<amrex::Real>(kRreaCurrentProfileBins)
            / (current_profile_z_hi - current_profile_z_lo);
        current_profile_fluid = fluid_current_profile_z(
            *m_level_bindings[0].efield_z, fluid.Conductivity(), geom0);
        current_profile_kinetic_e.assign(kRreaCurrentProfileBins, amrex::Real(0.0));
        current_profile_positron.assign(kRreaCurrentProfileBins, amrex::Real(0.0));
        species_current_profile_z(
            m_seed_species_name, -elementary_charge_C,
            current_profile_z_lo, inv_dz_bin, current_profile_kinetic_e);
        species_current_profile_z(
            m_positron_species_name, elementary_charge_C,
            current_profile_z_lo, inv_dz_bin, current_profile_positron);
        std::vector<amrex::Real> all_bins;
        all_bins.reserve(3 * kRreaCurrentProfileBins);
        for (auto const* vec : {&current_profile_fluid,
                                &current_profile_kinetic_e,
                                &current_profile_positron}) {
            all_bins.insert(all_bins.end(), vec->begin(), vec->end());
        }
        amrex::ParallelDescriptor::ReduceRealSum(
            all_bins.data(), static_cast<int>(all_bins.size()));
        std::copy(all_bins.begin(),
                  all_bins.begin() + kRreaCurrentProfileBins,
                  current_profile_fluid.begin());
        std::copy(all_bins.begin() + kRreaCurrentProfileBins,
                  all_bins.begin() + 2 * kRreaCurrentProfileBins,
                  current_profile_kinetic_e.begin());
        std::copy(all_bins.begin() + 2 * kRreaCurrentProfileBins,
                  all_bins.end(),
                  current_profile_positron.begin());
    }
    // Seam ownership invariant: every seam/cell sample must have exactly one
    // valid-box owner across ranks; this aborts on the gather ownership bug
    // class even though the sampled values are no longer reported.  It used to
    // be gated on isPeriodic(1), which meant it never ran: both the production
    // and the smoke deck are PEC in z, so the one decomposition it was written
    // to police was the one it skipped.
    if (m_gather_fab_cache_valid) {
        auto const prob_lo = geom0.ProbLoArray();
        auto const prob_hi = geom0.ProbHiArray();
        auto const dx = geom0.CellSizeArray();
        amrex::Real const audit_r_m = prob_lo[0] + amrex::Real(0.5) * dx[0];
        std::array<amrex::Real, 4> const audit_z_m = {
            prob_lo[1],
            prob_hi[1],
            prob_lo[1] + amrex::Real(0.5) * dx[1],
            prob_hi[1] - amrex::Real(0.5) * dx[1]};
        std::vector<amrex::Long> periodic_field_sample_owner_counts(4, 0);
        for (std::size_t index = 0; index < audit_z_m.size(); ++index) {
            RreaFieldSample sample;
            if (TryGatherFieldRZOnThisRank(
                    0,
                    audit_r_m,
                    audit_z_m[index],
                    /*allow_ghost_anchor=*/false,
                    sample)) {
                periodic_field_sample_owner_counts[index] = 1;
            }
        }
        global_vector_long_sum(periodic_field_sample_owner_counts);
        if (std::any_of(
                periodic_field_sample_owner_counts.begin(),
                periodic_field_sample_owner_counts.end(),
                [](amrex::Long count) { return count != 1; })) {
            amrex::Abort(
                "RREA periodic field-gather audit did not find exactly one valid-box "
                "owner for every seam/cell sample");
        }
    }

    amrex::Real const photon_alive_energy_eV = photon_species_energy(m_photon_species_name);
    std::vector<amrex::Real> photon_ledger_flows = {
        // External photon injection has no writer (the recorder was retired);
        // the ledger keeps the flow slot so its closure stays explicit.
        amrex::Real(0.0),
        m_photon_escaped_energy_eV,
        m_photon_to_charged_energy_eV,
        m_photon_local_deposit_energy_eV};
    global_vector_sum(photon_ledger_flows);
    RreaPhotonLedgerFlows const photon_ledger{
        m_initial_photon_alive_energy_eV,
        photon_ledger_flows[0],
        global_total_brems_photon_energy_eV,
        global_positron_annihilation_photon_energy_eV,
        photon_alive_energy_eV,
        photon_ledger_flows[1],
        photon_ledger_flows[2],
        photon_ledger_flows[3]};
    amrex::Real const photon_ledger_left_eV = photon_ledger.SourceEv();
    amrex::Real const photon_ledger_right_eV = photon_ledger.SinkEv();
    amrex::Real const photon_ledger_residual_eV = photon_ledger.ResidualEv();
    amrex::Real const photon_ledger_relative_residual =
        photon_ledger.RelativeResidual();
    constexpr amrex::Real kPhotonLedgerRelativeResidualMax = amrex::Real(1.0e-8);
    if (!std::isfinite(static_cast<double>(photon_ledger_relative_residual))
        || photon_ledger_relative_residual > kPhotonLedgerRelativeResidualMax) {
        std::ostringstream message;
        message << std::setprecision(17)
                << "RREA reduced-diagnostic schema-2 photon transport ledger failed "
                << "the collective relative-residual gate at step=" << step
                << ", time_s=" << time_s
                << ": relative_residual=" << photon_ledger_relative_residual
                << ", limit=" << kPhotonLedgerRelativeResidualMax
                << ", residual_eV=" << photon_ledger_residual_eV
                << ", source_throughput_eV=" << photon_ledger_left_eV
                << ", sink_throughput_eV=" << photon_ledger_right_eV
                << ", initial_alive_eV=" << m_initial_photon_alive_energy_eV
                << ", external_injected_eV=" << photon_ledger_flows[0]
                << ", brems_created_eV=" << global_total_brems_photon_energy_eV
                << ", annihilation_created_eV="
                << global_positron_annihilation_photon_energy_eV
                << ", alive_eV=" << photon_alive_energy_eV
                << ", escaped_eV=" << photon_ledger_flows[1]
                << ", to_charged_eV=" << photon_ledger_flows[2]
                << ", local_deposit_eV=" << photon_ledger_flows[3];
        amrex::Abort(message.str());
    }
    extra_metrics.emplace_back(
        "photon_continuous_soft_brems_energy_eV",
        global_photon_continuous_soft_brems_energy_eV);
    // profile_active ne_low-weighted |E|/E0_peak per channel radius: the
    // optical-emissions pipeline reads the largest recorded radius as its
    // field-screening input.
    if (profile_band_valid) {
        for (std::size_t index = 0; index < channel_radii_m.size(); ++index) {
            extra_metrics.emplace_back(
                std::string("profile_active_abs_e_over_e0_peak_ne_low_weighted_")
                    + channel_labels[index],
                weighted_field_fraction_rz(
                    *m_level_bindings[0].efield_z,
                    fluid.LowElectronDensity(),
                    geom0,
                    e0_abs,
                    m_profile_active_z_min_m,
                    m_profile_active_z_max_m,
                    channel_radii_m[index]).fraction);
        }
    }
    // Realized reduced-field columns (see en_td_region_metrics_rz): three
    // weightings plus the de Urquijo certified-range occupation fractions.
    extra_metrics.emplace_back("en_td_accel_min", en_metrics.min_en_td);
    extra_metrics.emplace_back("en_td_accel_max", en_metrics.max_en_td);
    {
        static constexpr std::array<char const*, 3> channel_names = {
            "vol", "ne_low", "src"};
        static constexpr std::array<char const*, 3> quantile_names = {
            "p10", "p50", "p90"};
        for (std::size_t channel = 0; channel < channel_names.size();
             ++channel) {
            for (std::size_t q = 0; q < quantile_names.size(); ++q) {
                extra_metrics.emplace_back(
                    std::string("en_td_accel_") + channel_names[channel]
                        + "_" + quantile_names[q],
                    en_metrics.p10_p50_p90[channel][q]);
            }
        }
    }
    extra_metrics.emplace_back(
        "en_td_accel_vol_frac_below_3td", en_metrics.vol_frac_below_3td);
    extra_metrics.emplace_back(
        "en_td_accel_vol_frac_above_30td", en_metrics.vol_frac_above_30td);
    extra_metrics.emplace_back(
        "en_td_accel_ne_low_frac_below_3td", en_metrics.ne_frac_below_3td);
    if (m_advance_config.electron_closure != nullptr
        && m_advance_config.electron_closure->Loaded()) {
        // Whole-domain realized range and held-cell count from the en_table
        // evaluations the step actually consumed (see
        // RreaAmrexAdvanceDiagnostics); above-range/invalid states abort, so
        // their absence here is load-bearing, not optimistic.
        auto const& advance_diag = m_advance->LastDiagnostics();
        extra_metrics.emplace_back(
            "closure_realized_min_en_td",
            advance_diag.closure_evaluated
                ? static_cast<amrex::Real>(advance_diag.closure_min_en_td)
                : std::numeric_limits<amrex::Real>::quiet_NaN());
        extra_metrics.emplace_back(
            "closure_realized_max_en_td",
            advance_diag.closure_evaluated
                ? static_cast<amrex::Real>(advance_diag.closure_max_en_td)
                : std::numeric_limits<amrex::Real>::quiet_NaN());
        extra_metrics.emplace_back(
            "closure_held_below_cells",
            static_cast<amrex::Real>(
                advance_diag.closure_held_below_cells));
    }

    amrex::Real const total_s_low_electron = sum_field(m_events->LowElectronSourceRate(0));
    amrex::Real const total_s_positive_ion = sum_field(m_events->PositiveIonSourceRate(0));
    amrex::Real const total_s_direct_negative_ion =
        sum_field(m_events->DirectNegativeIonSourceRate(0));
    amrex::Real const ionization_event_count = sum_field(m_events->IonizationEventCount(0));
    amrex::Real const total_energy_loss_ev_m3 =
        sum_field(m_events->EnergyLossDensityEvPerM3(0));
    amrex::Real const rho_pic_old_sum = sum_field(*m_rho_pic_old[0]);
    amrex::Real const div_j_pic_sum = sum_field(*m_div_j_pic[0]);
    if (m_population_ceiling_policy == "adaptive_resample_v1") {
        // adaptive_resample_v1 population-control ledger (global cumulative).
        // killed ~ boost holds in EXPECTATION only -- each macro lands on
        // exactly one side with p = 1/2 -- and orphan is structurally zero
        // in the Horvitz-Thompson form; nothing asserts a per-round balance.
        std::vector<amrex::Real> resample_reals = {
            m_resample_killed_weight,
            m_resample_boost_weight,
            m_resample_orphan_weight,
            m_resample_split_weight,
            m_resample_killed_energy_eV,
            m_resample_boost_energy_eV,
            static_cast<amrex::Real>(m_resample_killed_count),
            static_cast<amrex::Real>(m_resample_split_count)};
        global_vector_sum(resample_reals);
        extra_metrics.emplace_back("resample_killed_weight", resample_reals[0]);
        extra_metrics.emplace_back("resample_boost_weight", resample_reals[1]);
        extra_metrics.emplace_back("resample_orphan_weight", resample_reals[2]);
        extra_metrics.emplace_back("resample_split_weight", resample_reals[3]);
        extra_metrics.emplace_back(
            "resample_killed_energy_eV", resample_reals[4]);
        extra_metrics.emplace_back(
            "resample_boost_energy_eV", resample_reals[5]);
        extra_metrics.emplace_back("resample_killed_count", resample_reals[6]);
        extra_metrics.emplace_back("resample_split_count", resample_reals[7]);
        extra_metrics.emplace_back(
            "resample_thin_rounds",
            static_cast<amrex::Real>(m_resample_thin_rounds));
    }
    extra_metrics.emplace_back(
        "profile_e0_peak_v_per_m",
        std::abs(m_advance_config.field_initializer.ez_acceleration_v_per_m));
    extra_metrics.emplace_back(
        "positive_ion_center_z_m",
        fluid.LastCarrierDriftDiagnostics().positive_ion_center_z_m);
    extra_metrics.emplace_back(
        "hard_moller_event_count",
        static_cast<amrex::Real>(global_hard_moller_event_count));
    extra_metrics.emplace_back(
        "electron_brems_photon_count",
        static_cast<amrex::Real>(global_electron_brems_photon_count));
    extra_metrics.emplace_back(
        "N_kinetic_e_ge_100keV_real", n_kinetic_e_ge_100kev_real);
    extra_metrics.emplace_back(
        "N_positron_ge_100keV_real", n_positron_ge_100kev_real);
    extra_metrics.emplace_back(
        "photon_seeded_kinetic_electron_weight",
        global_photon_seeded_kinetic_electron_weight);
    extra_metrics.emplace_back(
        "photon_seeded_low_electron_weight",
        global_photon_seeded_low_electron_weight);
    extra_metrics.emplace_back(
        "photon_seeded_kinetic_positron_weight",
        global_photon_seeded_kinetic_positron_weight);
    extra_metrics.emplace_back(
        "photon_seeded_below_cutoff_positron_weight",
        global_photon_seeded_below_cutoff_positron_weight);
    extra_metrics.emplace_back(
        "positron_bhabha_event_count",
        static_cast<amrex::Real>(global_positron_bhabha_event_count));
    extra_metrics.emplace_back(
        "positron_brems_event_count",
        static_cast<amrex::Real>(global_positron_brems_event_count));
    extra_metrics.emplace_back(
        "positron_annihilation_count",
        static_cast<amrex::Real>(global_positron_annihilation_count));
    extra_metrics.emplace_back(
        "positron_annihilation_at_rest_count",
        static_cast<amrex::Real>(global_positron_annihilation_at_rest_count));
    extra_metrics.emplace_back(
        "positron_annihilation_in_flight_count",
        static_cast<amrex::Real>(global_positron_annihilation_in_flight_count));
    int const rho_pic_old_initialized = AllRhoPicOldInitialized() ? 1 : 0;
    std::string table_class = m_interaction_tables.TableClass();
    if (table_class.empty()) {
        table_class =
            (m_interaction_table_manifest_path.find("/production/") != std::string::npos
             || m_interaction_table_manifest_path.find("\\production\\") != std::string::npos)
            ? "production"
            : "smoke_or_unknown";
    }
    int const debug_fixed_source_active = m_air_config.debug_fixed_ionization_source ? 1 : 0;
    int constexpr transport_test_mode_active = 0;

    if (!amrex::ParallelDescriptor::IOProcessor()) {
        return;
    }
    std::string const path = join_path(dir, "rrea_reduced.csv");
    bool const write_header = !amrex::FileExists(path);
    std::string const fixed_header =
        "step,time_s,injected_macro_count,native_seed_particle_count,"
        "injected_physical_weight,"
        "next_seed_event,injection_hook_count,hook_call_count,"
        "poisson_replaced_count,kinetic_secondary_electron_count,"
        "kinetic_secondary_weight,photon_created_count,photon_created_weight,"
        "photon_interaction_count,photon_interaction_weight,"
        "positron_created_count,positron_created_weight,"
        "compton_interaction_count,compton_interaction_weight,"
        "photoelectric_interaction_count,photoelectric_interaction_weight,"
        "pair_production_count,pair_production_weight,"
        "pair_nuclear_count,pair_nuclear_weight,"
        "pair_triplet_count,pair_triplet_weight,"
        "pair_recoil_electron_energy_eV,pair_local_deposit_energy_eV,"
        "photon_seeded_electron_weight,photon_seeded_positron_weight,"
        "photon_absorbed_energy_eV,positron_transport_energy_loss_eV,"
        "positron_thermalized_count,"
        "transport_ionization_weight,transport_low_secondary_weight,"
        "transport_kinetic_secondary_weight,transport_energy_loss_eV,"
        "reduced_schema_version,rng_seed,table_manifest_sha256,manifest_sha256,"
        "transport_table_class,photon_feedback_enabled,positron_transport_enabled,"
        "debug_fixed_source_active,transport_test_mode_active,"
        "total_ne_low,total_n_pos,total_n_neg,"
        "N_low_e_real,N_pos_real,N_neg_real,N_kinetic_e_real,"
        "N_kinetic_e_ge_1MeV_real,N_photon_real,N_positron_real,"
        "N_inst_e_real,N_cumulative_e_created,rho_fluid_C,max_ne_low,"
        "field_fraction_mean_accel_region,"
        "field_fraction_min_accel_region,field_fraction_p10_accel_region,"
        "field_fraction_max_accel_region,"
        "fraction_acceleration_volume_below_half_field,"
        "acceleration_volume_m3,"
        "total_rho_fluid,max_sigma,min_tau_m,total_S_low_electron,"
        "total_S_positive_ion,total_S_direct_negative_ion,"
        "ionization_event_count,total_energy_loss_ev_m3,"
        "rho_pic_old_sum,div_j_pic_sum,rho_pic_old_initialized";
    auto const fixed_columns = split_csv_line(fixed_header);
    std::set<std::string> reduced_column_names(
        fixed_columns.begin(), fixed_columns.end());
    for (auto const& metric : extra_metrics) {
        if (metric.first.empty()
            || !reduced_column_names.insert(metric.first).second) {
            amrex::Abort(
                "RREA reduced-diagnostic header contains an empty or duplicate column: "
                + metric.first);
        }
    }
    std::string full_header = fixed_header;
    for (auto const& metric : extra_metrics) {
        full_header += "," + metric.first;
    }
    if (!write_header) {
        std::ifstream existing(path);
        std::string existing_header;
        bool const header_read = existing && static_cast<bool>(
            std::getline(existing, existing_header));
        // MinGW text streams can leave the CR from a prior text-mode CRLF
        // write in the line returned by getline.  Normalize exactly one line
        // terminator byte; all other differences remain fatal.
        if (header_read && !existing_header.empty()
            && existing_header.back() == '\r') {
            existing_header.pop_back();
        }
        if (!header_read || existing_header != full_header) {
            amrex::Abort(
                "RREA reduced-diagnostic schema-2 header mismatch in existing file "
                + path
                + "; restart output must use the exact current schema-2 header. "
                  "Select a new output directory or migrate the stale diagnostic file.");
        }
    }
    std::ofstream output(path, std::ios::app);
    if (!output) {
        amrex::FileOpenFailed(path);
    }
    if (write_header) {
        output << full_header << "\n";
    }
    output << std::setprecision(17)
           << step << ","
           << time_s << ","
           << m_injected_macro_count << ","
           << m_native_seed_particle_count << ","
           << m_injected_physical_weight << ","
           << m_next_seed_event << ","
           << m_injection_hook_count << ","
           << m_before_field_solve_count << ","
           << m_poisson_replaced_count << ","
           << global_kinetic_secondary_electron_count << ","
           << global_kinetic_secondary_weight << ","
           << global_photon_created_count << ","
           << global_photon_created_weight << ","
           << global_photon_interaction_count << ","
           << global_photon_interaction_weight << ","
           << global_positron_created_count << ","
           << global_positron_created_weight << ","
           << global_compton_interaction_count << ","
           << global_compton_interaction_weight << ","
           << global_photoelectric_interaction_count << ","
           << global_photoelectric_interaction_weight << ","
           << global_pair_production_count << ","
           << global_pair_production_weight << ","
           << global_pair_nuclear_count << ","
           << global_pair_nuclear_weight << ","
           << global_pair_triplet_count << ","
           << global_pair_triplet_weight << ","
           << global_pair_recoil_electron_energy_eV << ","
           << global_pair_local_deposit_energy_eV << ","
           << global_photon_seeded_electron_weight << ","
           << global_photon_seeded_positron_weight << ","
           << global_photon_absorbed_energy_eV << ","
           << global_positron_transport_energy_loss_eV << ","
           << global_positron_thermalized_count << ","
           << global_transport_ionization_weight << ","
           << global_transport_low_secondary_weight << ","
           << global_transport_kinetic_secondary_weight << ","
           << global_transport_energy_loss_eV << ","
           << checkpoint_reduced_diagnostic_schema_version << ","
           << m_rng_seed << ","
           << m_interaction_tables.ManifestSha256() << ","
           << m_interaction_tables.ManifestSha256() << ","
           << table_class << ","
           << (m_interaction_tables.PhotonFeedbackEnabled() ? 1 : 0) << ","
           << (m_interaction_tables.PositronTransportEnabled() ? 1 : 0) << ","
           << debug_fixed_source_active << ","
           << transport_test_mode_active << ","
           << total_ne_low << ","
           << total_n_pos << ","
           << total_n_neg << ","
           << n_low_e_real << ","
           << n_pos_real << ","
           << n_neg_real << ","
           << n_kinetic_e_real << ","
           << n_kinetic_e_ge_1mev_real << ","
           << n_photon_real << ","
           << n_positron_real << ","
           << n_inst_e_real << ","
           << n_cumulative_e_created << ","
           << rho_fluid_c << ","
           << max_ne_low << ","
           << field_metrics.mean_fraction << ","
           << field_metrics.min_fraction << ","
           << field_metrics.p10_fraction << ","
           << field_metrics.max_fraction << ","
           << field_metrics.fraction_below_half << ","
           << field_metrics.volume_m3 << ","
           << total_rho_fluid << ","
           << max_sigma << ","
           << min_tau_m << ","
           << total_s_low_electron << ","
           << total_s_positive_ion << ","
           << total_s_direct_negative_ion << ","
           << ionization_event_count << ","
           << total_energy_loss_ev_m3 << ","
           << rho_pic_old_sum << ","
           << div_j_pic_sum << ","
           << rho_pic_old_initialized;
    for (auto const& metric : extra_metrics) {
        output << "," << metric.second;
    }
    output << "\n";

    // current_profile_2026_07 (B3): dM/dz side-car next to the reduced CSV
    // (NOT reduced-CSV columns: 3x128 bins do not belong in the flat row and
    // its fail-closed header).  Same restart semantics: append + exact
    // header match, re-verified on every append so a file replaced mid-run
    // is caught too.
    if (!current_profile_fluid.empty() && !m_video_diag_output_dir.empty()) {
        std::string const profile_path =
            join_path(m_video_diag_output_dir, "current_profile.csv");
        std::string profile_header = "step,time_s,z_lo_m,z_hi_m,nbins";
        for (char const* prefix :
             {"jz_fluid_A_m_b", "jz_kinetic_e_A_m_b", "jz_positron_A_m_b"}) {
            for (int b = 0; b < kRreaCurrentProfileBins; ++b) {
                profile_header += ",";
                profile_header += prefix;
                profile_header += std::to_string(b);
            }
        }
        bool const exists = amrex::FileExists(profile_path);
        if (exists) {
            std::ifstream existing(profile_path);
            std::string existing_header;
            bool const header_read = existing && static_cast<bool>(
                std::getline(existing, existing_header));
            if (header_read && !existing_header.empty()
                && existing_header.back() == '\r') {
                existing_header.pop_back();
            }
            if (!header_read || existing_header != profile_header) {
                amrex::Abort(
                    "RREA current_profile.csv header mismatch in " + profile_path
                    + "; restart output must use the exact current schema. "
                      "Select a new output directory or migrate the stale file.");
            }
        }
        // IOProcessor-only region (guard above): the collective mkdir would
        // deadlock here.  Rank-local creation is safe and idempotent.
        if (!amrex::UtilCreateDirectory(m_video_diag_output_dir, 0755)) {
            amrex::CreateDirectoryFailed(m_video_diag_output_dir);
        }
        std::ofstream profile(profile_path, std::ios::app);
        if (!profile) {
            amrex::FileOpenFailed(profile_path);
        }
        if (!exists) {
            profile << profile_header << "\n";
        }
        profile << std::setprecision(17)
                << step << "," << time_s << ","
                << current_profile_z_lo << "," << current_profile_z_hi << ","
                << kRreaCurrentProfileBins;
        for (auto const* vec : {&current_profile_fluid,
                                &current_profile_kinetic_e,
                                &current_profile_positron}) {
            for (auto const value : *vec) {
                profile << "," << value;
            }
        }
        profile << "\n";
    }
}

void RreaWarpXCoupling::WriteDiagnostics(
    std::string const& dir,
    int step,
    amrex::Real time_s)
{
    if (!m_initialized) {
        return;
    }
    ++m_diagnostics_write_count;
    // mesh_diag_interval_split (2026-07-05): the mesh trees are the inode-heavy
    // part (one file per box per field); rrea.mesh_diag_interval decouples them
    // from the reduced-CSV cadence.  -1 (default): every diag write, unchanged.
    // 0: never.  N > 0: only when step % N == 0.
    bool const write_mesh_tree =
        m_mesh_diag_interval < 0
        || (m_mesh_diag_interval > 0 && step % m_mesh_diag_interval == 0);
    if (write_mesh_tree) {
        std::string const diag_root = join_path(dir, "rrea_diag");
        collective_create_dir_all(diag_root);
        std::string const step_root = join_path(diag_root, step_dir_name(step));
        WriteMeshFields(step_root);
        WriteMetadata(step_root);
    }
    AppendReducedDiagnostics(dir, step, time_s);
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
    // collective_batching_2026_07: the per-spawn native seed count refresh was
    // removed; make sure the checkpointed metadata still carries the current
    // count.
    RefreshNativeParticleCounts(WarpX::GetInstance());
    std::string const checkpoint_root = join_path(dir, "rrea_checkpoint");
    collective_create_dir_all(checkpoint_root);
    if (amrex::ParallelDescriptor::IOProcessor()) {
        for (char const* stale : {"COMPLETE", "physics_config.txt", "mesh_state.sha256"}) {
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
        // torn_write_guard_2026_08: COMPLETE must be unreachable unless the
        // manifest exactly covers Level_* AT MARKER TIME.  The sidecar walk's
        // stability retry (readdir_coherence_2026_07) is a heuristic --
        // "unchanged across two 100 ms reads" is not "complete" -- and it was
        // beaten empirically on 2026-08-16: a SIGTERM during this write
        // flushed four fab files a beat after the walk stabilized, producing
        // a COMPLETE-stamped checkpoint whose manifest was four entries
        // short (preserved: torn_chk003840_sigterm_midwrite).  The restart
        // gate refused it, as designed, but the marker's promise was broken.
        // Re-walking HERE closes the window: a full rank-state + metadata
        // write cycle and two barriers separate this walk from the sidecar
        // walk, so anything that materialized late is visible now; on
        // mismatch the checkpoint is left unmarked, which every reader
        // (resolve, rotation, the engine gate) already treats correctly.
        std::set<std::string> declared;
        {
            std::istringstream manifest(read_binary_file(
                join_path(checkpoint_root, "mesh_state.sha256")));
            std::string line;
            while (std::getline(manifest, line)) {
                if (line.size() >= 67U) {
                    declared.insert(line.substr(66U));
                }
            }
        }
        std::vector<std::string> const walk =
            checkpoint_mesh_files(checkpoint_root);
        std::set<std::string> const actual(walk.begin(), walk.end());
        if (declared.empty() || declared != actual) {
            amrex::Abort(
                "RREA checkpoint torn write: mesh manifest does not exactly "
                "cover Level_* files at COMPLETE time; refusing to publish "
                "the marker: " + checkpoint_root);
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
