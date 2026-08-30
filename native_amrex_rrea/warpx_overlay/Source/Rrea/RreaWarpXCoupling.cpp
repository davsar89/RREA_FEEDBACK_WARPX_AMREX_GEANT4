#include "RreaWarpXCoupling.H"

#include "RreaCouplingDetail.H"

#include "RreaCheckpointJson.H"
#include "RreaCheckpointRankState.H"
#include "RreaParticleInteraction.H"
#include "RreaRng.H"

#include "rrea/RreaCicConservingResample.H"
#include "rrea/RreaConstants.H"
#include "rrea/RreaDebugOptions.H"
#include "rrea/RreaFieldGatherStencil.H"
#include "rrea/RreaFieldHandoff.H"
#include "rrea/RreaReducedObservables.H"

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
#include <tuple>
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

namespace rrea::warpx {

using detail::checkpoint_complete_marker;
using detail::collective_create_dir_all;
using detail::dynamic_regrid_requested;
using detail::join_path;
using detail::lower_copy;
using detail::photon_species_energy;
using detail::read_binary_file;
using detail::validate_rrea_external_field_contract;

namespace {

constexpr char kProductionTransportModel[] =
    "rrea_mc_pic_v6_geant4_10_7_4p04";
constexpr char kValidationTransportModel[] =
    "rrea_schema6_validation_debug";


bool query_bool(amrex::ParmParse& pp, char const* name, bool value)
{
    int parsed = value ? 1 : 0;
    pp.query(name, parsed);
    return parsed != 0;
}

template <typename T>
std::vector<T> alltoall_trivial_records(
    std::vector<std::vector<T>> const& send)
{
    static_assert(std::is_trivially_copyable_v<T>);
    int const ranks = amrex::ParallelDescriptor::NProcs();
    if (send.size() != static_cast<std::size_t>(ranks)) {
        amrex::Abort("RREA all-to-all record exchange has the wrong rank count");
    }
#ifdef AMREX_USE_MPI
    std::vector<int> send_bytes(ranks, 0), receive_bytes(ranks, 0);
    std::vector<int> send_offsets(ranks, 0), receive_offsets(ranks, 0);
    std::size_t send_total = 0;
    for (int p = 0; p < ranks; ++p) {
        if (send[p].size() > static_cast<std::size_t>(
                std::numeric_limits<int>::max()) / sizeof(T)
            || send_total > static_cast<std::size_t>(
                std::numeric_limits<int>::max())
                - send[p].size() * sizeof(T)) {
            amrex::Abort("RREA all-to-all send payload exceeds MPI int range");
        }
        send_offsets[p] = static_cast<int>(send_total);
        send_bytes[p] = static_cast<int>(send[p].size() * sizeof(T));
        send_total += static_cast<std::size_t>(send_bytes[p]);
    }
    std::vector<T> packed(send_total / sizeof(T));
    std::size_t cursor = 0;
    for (auto const& partition : send) {
        std::copy(partition.begin(), partition.end(), packed.begin() + cursor);
        cursor += partition.size();
    }
    MPI_Comm const comm = amrex::ParallelDescriptor::Communicator();
    MPI_Alltoall(
        send_bytes.data(), 1, MPI_INT,
        receive_bytes.data(), 1, MPI_INT, comm);
    std::size_t receive_total = 0;
    for (int p = 0; p < ranks; ++p) {
        if (receive_bytes[p] < 0
            || receive_total > static_cast<std::size_t>(
                std::numeric_limits<int>::max() - receive_bytes[p])) {
            amrex::Abort("RREA all-to-all receive payload exceeds MPI int range");
        }
        receive_offsets[p] = static_cast<int>(receive_total);
        receive_total += static_cast<std::size_t>(receive_bytes[p]);
    }
    if (receive_total % sizeof(T) != 0) {
        amrex::Abort("RREA all-to-all received a malformed record payload");
    }
    std::vector<T> received(receive_total / sizeof(T));
    MPI_Alltoallv(
        packed.data(), send_bytes.data(), send_offsets.data(), MPI_BYTE,
        received.data(), receive_bytes.data(), receive_offsets.data(), MPI_BYTE,
        comm);
    return received;
#else
    return send.empty() ? std::vector<T>{} : send.front();
#endif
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

// Native Esirkepov current deposition reconstructs the previous position as
// x - v*dt, and its shifted shape factor assumes at most one cell of
// displacement. A relativistic RREA-managed macro can exceed that stencil.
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


// RZ geometry and field-based reduced observables are owned by
// rrea/RreaReducedObservables.H.
using rrea::cell_index_origin;
using rrea::cell_volume_rz;
using rrea::AccelerationFieldMetrics;
using rrea::acceleration_field_metrics_rz;
using rrea::WeightedFieldMetric;
using rrea::weighted_field_fraction_rz;
using rrea::EnTdRegionMetrics;
using rrea::en_td_region_metrics_rz;
using rrea::OhmicDischargeMetrics;
using rrea::ohmic_discharge_metrics_rz;


}  // namespace

namespace detail {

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

}  // namespace detail

namespace {


// z-binned vertical current moments for the
// finite-source retarded-field treatment of the aircraft radio panels.  At
// ER-2 standoff the point dipole carries (L/R)^2 ~ 0.9; dM/dz(z,t) removes
// that limit in post-processing.  Bin values are exact partial sums of the
// corresponding global moments (no normalization): summing the bins of a row
// reproduces global_jz_* up to roundoff.  Bin count is a fixed constant, not
// a knob (knob-removal beats validation).


// The WarpX RZ fields are
// nodal (rho, phi) or Yee-staggered (Er, Ez) while the RREA solver works on a
// cell-centered interpretation of the same index grid (index (i,j) treated as
// the cell center ((i+0.5)dr, (j+0.5)dz)). Index-wise copying would therefore
// displace the PIC charge by (+dr/2, +dz/2) -- radially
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
// source with the destination's MFIter is valid.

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
    // DefaultInitializeRuntimeAttributes fills only QED optical depths and
    // ParmParse attributes. Zero-fill all remaining runtime components;
    // callers overwrite any column that needs a nonzero value.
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

}  // namespace

namespace detail {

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

}  // namespace detail

namespace {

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
            "and cannot be scaled without the transport configuration reference_density_kg_m3");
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
    m_use_div_j_fallback = query_bool(pp, "use_div_j_fallback", true);
    m_force_field_adapters = query_bool(pp, "force_field_adapters", false);
    m_debug_disable_transport = query_bool(pp, "debug_disable_transport", false);
    m_debug_disable_diagnostics = query_bool(pp, "debug_disable_diagnostics", false);
    m_debug_disable_field_copyback = query_bool(pp, "debug_disable_field_copyback", false);
    m_debug_disable_checkpoint = query_bool(pp, "debug_disable_checkpoint", false);
    m_debug_actual_continuity_fixture =
        query_bool(pp, "debug_actual_continuity_fixture", false);
    // Continuation-epoch escalation. Off by default
    // because an exact continuation is the contract; the pair exists for the
    // legitimate engine, MPI-layout or physics-model transition. Each use
    // must state its reason, which is recorded into the next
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
    pp.query("low_energy_cutoff_eV", m_low_energy_cutoff_eV);
    m_hard_moller_secondary_threshold_input_set =
        pp.query(
            "hard_moller_secondary_threshold_eV",
            m_hard_moller_secondary_threshold_eV) > 0;
    pp.query("photon_cutoff_eV", m_photon_cutoff_eV);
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
    pp.query("interaction_table_config", m_interaction_table_config_path);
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
    amrex::Real cd_plane_output_interval_s = amrex::Real(0.0);
    bool const cd_interval_set =
        pp.query("cd_plane_output_interval_s", cd_plane_output_interval_s) > 0;
    bool const cd_core_radius_set =
        pp.query("cd_plane_core_radius_m", m_cd_plane_core_radius_m) > 0;
    if (cd_planes_set && !cd_plane_z_m.empty()) {
        std::vector<amrex::Real> planes(
            cd_plane_z_m.begin(), cd_plane_z_m.end());
        if (!cd_interval_set || !cd_core_radius_set
            || !RreaPlaneLocationsAreStrictlyIncreasingFinite(planes)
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
        m_advance_config.fluid.positive_ion_reduced_mobility_stp_m2_per_vs);
    pp.query(
        "negative_ion_reduced_mobility_stp_m2_per_vs",
        m_advance_config.fluid.negative_ion_reduced_mobility_stp_m2_per_vs);
    pp.query(
        "ion_mobility_density_ratio_floor",
        m_advance_config.fluid.ion_mobility_density_ratio_floor);
    m_advance_config.fluid.ion_mobility_model = m_ion_mobility_model;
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
        // adaptive_resample_v1: global survivor-plus-staged-candidate CIC
        // thinning above 1.25x target, then exact macro doubling below 0.5x
        // target (never below population_split_min_weight). Strict ceilings
        // remain fail-closed resource backstops above the control band.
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

    pp.query("fluid_attachment_frequency_s", m_advance_config.fluid.attachment_frequency_s);
    pp.query("fluid_attachment_model", m_advance_config.fluid.attachment_model);
    m_advance_config.fluid.attachment_model =
        lower_copy(m_advance_config.fluid.attachment_model);
    if (m_advance_config.fluid.attachment_model.empty()) {
        m_advance_config.fluid.attachment_model = "constant";
    }
    if (m_advance_config.fluid.attachment_model != "constant"
        && m_advance_config.fluid.attachment_model != "en_table_attachment_v1") {
        amrex::Abort(
            "rrea.fluid_attachment_model must be 'constant'"
            " or 'en_table_attachment_v1'");
    }
    pp.query(
        "electron_ion_recombination_coefficient_m3_s",
        m_advance_config.fluid.electron_ion_recombination_coefficient_m3_per_s);
    pp.query(
        "ion_ion_recombination_coefficient_m3_s",
        m_advance_config.fluid.ion_ion_recombination_coefficient_m3_per_s);
    pp.query("fluid_detachment_frequency_s", m_advance_config.fluid.detachment_frequency_s);
    pp.query("material_conduction_target", m_advance_config.material_conduction_target);
    pp.query("material_conduction_guard", m_advance_config.material_conduction_guard);
    pp.query("material_diffusion_target", m_advance_config.material_diffusion_target);
    pp.query("material_diffusion_guard", m_advance_config.material_diffusion_guard);
    pp.query("material_reaction_target", m_advance_config.material_reaction_target);
    pp.query("material_reaction_guard", m_advance_config.material_reaction_guard);
    pp.query("material_min_substeps", m_advance_config.material_min_substeps);
    pp.query("material_max_substeps", m_advance_config.material_max_substeps);
    pp.query("electron_mobility_m2_V_s", m_advance_config.fluid.electron_mobility_m2_per_vs);
    pp.query("electron_mobility_m2_per_vs", m_advance_config.fluid.electron_mobility_m2_per_vs);
    pp.query("positive_ion_mobility_m2_V_s", m_advance_config.fluid.positive_ion_mobility_m2_per_vs);
    pp.query("positive_ion_mobility_m2_per_vs", m_advance_config.fluid.positive_ion_mobility_m2_per_vs);
    pp.query("negative_ion_mobility_m2_V_s", m_advance_config.fluid.negative_ion_mobility_m2_per_vs);
    pp.query("negative_ion_mobility_m2_per_vs", m_advance_config.fluid.negative_ion_mobility_m2_per_vs);
    m_advance_config.fluid.ion_drift_enable = query_bool(pp, "ion_drift_enable", false);
    // Electron drift persists conduction charge. Disabling it is diagnostic
    // only because a memoryless screening response is not the production model.
    m_advance_config.fluid.electron_drift_enable = query_bool(
        pp,
        "electron_drift_enable",
        m_advance_config.fluid.electron_drift_enable);
    pp.query("electron_mobility_model", m_advance_config.fluid.electron_mobility_model);
    m_advance_config.fluid.electron_mobility_model =
        lower_copy(m_advance_config.fluid.electron_mobility_model);
    if (m_advance_config.fluid.electron_mobility_model != "absolute"
        && m_advance_config.fluid.electron_mobility_model
            != "en_table_flux_v1") {
        amrex::Abort(
            "rrea.electron_mobility_model must be 'absolute'"
            " or 'en_table_flux_v1'");
    }
    // The en_table models read one unit-bearing CSV and validate its physics
    // directly. A supplied table without a table model is a configuration
    // error, never a silent no-op.
    pp.query("electron_closure_table", m_electron_closure_table_path);
    {
        bool const table_fluid_model =
            m_advance_config.fluid.electron_mobility_model
                == "en_table_flux_v1"
            || m_advance_config.fluid.attachment_model
                == "en_table_attachment_v1";
        if (table_fluid_model) {
            if (m_electron_closure_table_path.empty()) {
                amrex::Abort(
                    "en_table_* fluid models require "
                    "rrea.electron_closure_table");
            }
            try {
                m_electron_closure = LowEnergyElectronClosure::Load(
                    m_electron_closure_table_path);
            } catch (std::exception const& exc) {
                amrex::Abort(
                    std::string("electron closure bundle rejected: ")
                    + exc.what());
            }
            m_advance_config.electron_closure = &m_electron_closure;
        } else if (!m_electron_closure_table_path.empty()) {
            amrex::Abort(
                "rrea.electron_closure_table supplied but no en_table "
                "fluid model is selected");
        }
    }
    auto const finite_nonnegative = [](amrex::Real value) {
        return std::isfinite(static_cast<double>(value))
            && value >= amrex::Real(0.0);
    };
    if (!finite_nonnegative(
            m_advance_config.fluid.positive_ion_reduced_mobility_stp_m2_per_vs)
        || !finite_nonnegative(
            m_advance_config.fluid.negative_ion_reduced_mobility_stp_m2_per_vs)
        || !finite_nonnegative(
            m_advance_config.fluid.positive_ion_mobility_m2_per_vs)
        || !finite_nonnegative(
            m_advance_config.fluid.negative_ion_mobility_m2_per_vs)
        || !std::isfinite(
            m_advance_config.fluid.ion_mobility_density_ratio_floor)) {
        amrex::Abort(
            "rrea inactive ion mobilities must be finite/non-negative");
    }
    if (m_advance_config.fluid.ion_drift_enable) {
        if (m_ion_mobility_model == "reduced_stp_density_scaled") {
            if (!(m_advance_config.fluid.positive_ion_reduced_mobility_stp_m2_per_vs
                    > amrex::Real(0.0))
                || !(m_advance_config.fluid.negative_ion_reduced_mobility_stp_m2_per_vs
                    > amrex::Real(0.0))
                || !(m_advance_config.fluid.ion_mobility_density_ratio_floor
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
    // OpenMP thread count for the transport particle loops only (0 = follow the
    // global OpenMP setting); per-chunk replay fixes the side-effect order.
    pp.query("transport_omp_threads", m_transport_omp_threads);
    if (m_transport_omp_threads < 0) {
        amrex::Abort("rrea.transport_omp_threads must be >= 0");
    }
    // Ion-drift finite-volume substeps use tile-disjoint stencil writes and no
    // reductions.
    pp.query("initial_field_mode", m_initial_field_mode);
    m_initial_field_mode = lower_copy(m_initial_field_mode);
    if (m_initial_field_mode.empty()) {
        m_initial_field_mode = "constant";
    }
    if (m_initial_field_mode != "constant" && m_initial_field_mode != "altitude_profile") {
        amrex::Abort("rrea.initial_field_mode must be 'constant' or 'altitude_profile'");
    }
    // Maxwell TM is the one field equation exposed by the RREA coupling.
    pp.query("field_model", m_field_model);
    m_field_model = lower_copy(m_field_model);
    if (m_field_model.empty()) {
        m_field_model = "maxwell_rz_yee_material_coupled";
    }
    if (m_field_model != "maxwell_rz_yee_material_coupled") {
        amrex::Abort(
            "rrea.field_model '" + m_field_model
            + "' is not supported; RREA uses only "
              "'maxwell_rz_yee_material_coupled'");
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
    bool const profile_altitude_set =
        pp.query("profile_altitude_msl_at_z0_m", m_profile_altitude_msl_at_z0_m) > 0;
    m_advance_config.field_initializer.profile_altitude_msl_at_z0_m =
        m_profile_altitude_msl_at_z0_m;
    bool const profile_phi_step_set = pp.query(
        "profile_phi_integration_step_m",
        m_advance_config.field_initializer.profile_phi_integration_step_m) > 0;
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
        if (!profile_altitude_set
            || !std::isfinite(static_cast<double>(m_profile_altitude_msl_at_z0_m))
            || !profile_phi_step_set
            || !(m_advance_config.field_initializer.profile_phi_integration_step_m
                > 0.0)) {
            amrex::Abort(
                "rrea.initial_field_mode=altitude_profile requires explicit "
                "finite profile_altitude_msl_at_z0_m and positive "
                "profile_phi_integration_step_m");
        }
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
    m_ledger.low_energy_cutoff_eV = m_low_energy_cutoff_eV;
    m_air_config.photon_cutoff_eV = m_photon_cutoff_eV;

    long long parsed_seed = static_cast<long long>(m_rng_seed);
    pp.query("rng_seed", parsed_seed);
    m_rng_seed = static_cast<std::uint64_t>(std::max(parsed_seed, 0LL));
    long long controller_salt =
        static_cast<long long>(m_population_controller_rng_salt);
    pp.query("population_controller_rng_salt", controller_salt);
    if (controller_salt < 0) {
        amrex::Abort("rrea.population_controller_rng_salt must be non-negative");
    }
    m_population_controller_rng_salt =
        static_cast<std::uint64_t>(controller_salt);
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
            // g/cm^3 -> kg/m^3.  The transport configuration reference density is not yet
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
    // The substep-interleaved engine, field-magnitude demotion gate and newborn
    // residual advance are unconditional; reject retired toggles rather than
    // implying that incomplete pathways remain selectable.
    for (char const* retired : {
             "transport_charged_sequencing",
             "transport_demotion_gate",
             "transport_newborn_residual_advance"}) {
        if (pp.contains(retired)) {
            amrex::Abort(
                std::string("rrea.") + retired
                + " is retired: the substep-interleaved engine, "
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
    // the schema-6 table/model semantics or the coupled EM contract. The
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
            if (m_interaction_table_config_path.empty()) {
                amrex::Abort(
                    "Schema-6 production requires "
                    "rrea.interaction_table_config before any state mutation.");
            }
            if (m_debug_disable_transport
                || m_debug_disable_field_copyback
                || m_debug_actual_continuity_fixture) {
                amrex::Abort(
                    "Schema-6 production transport forbids "
                    "rrea.debug_disable_transport, "
                    "rrea.debug_disable_field_copyback, and "
                    "rrea.debug_actual_continuity_fixture. Use "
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
        if (m_debug_actual_continuity_fixture) {
            if (!validation_model) {
                amrex::Abort(
                    "rrea.debug_actual_continuity_fixture is available only "
                    "with rrea.transport_model=rrea_schema6_validation_debug");
            }
            if (m_debug_disable_transport
                || !m_debug_disable_checkpoint
                || m_population_ceiling_policy != "adaptive_resample_v1"
                || m_population_target_electron_macros != 6
                || m_population_target_positron_macros != 0
                || m_population_control_interval != 1
                || m_population_split_min_weight != amrex::Real(1.0)) {
                amrex::Abort(
                    "rrea.debug_actual_continuity_fixture requires the pinned "
                    "Maxwell validation deck (electron target 6, "
                    "positron target 0, interval 1, split floor 1, no fixed "
                    "source or disabled transport, checkpointing disabled)");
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

    if (warpx.DoFluidSpecies()) {
        amrex::Abort(
            "RREA Maxwell evolution does not support native WarpX fluid species");
    }

    // Boundary semantics affect clipping, Maxwell, and field copyback.
    // Reject unsupported combinations before loading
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

    // Validate the production model, every deployed transport table, and the
    // certified cutoff contract semantically before allocating or mutating
    // any coupled field/fluid/event state.  This path consumes no RNG.
    LoadInteractionTables();
    LoadSeedSchedule();
    ValidateSeedSchedule(warpx);
    amrex::Real minimum_represented_charge_e =
        std::numeric_limits<amrex::Real>::infinity();
    for (std::size_t event = 0; event < m_seed_schedule.Size(); ++event) {
        minimum_represented_charge_e = amrex::min(
            minimum_represented_charge_e,
            m_seed_schedule.Event(event).weight_real_electrons);
    }
    if (m_population_ceiling_policy == "adaptive_resample_v1"
        && m_population_split_min_weight > amrex::Real(0.0)) {
        minimum_represented_charge_e = amrex::min(
            minimum_represented_charge_e,
            m_population_split_min_weight);
    }
    if (m_debug_actual_continuity_fixture && !std::isfinite(
            minimum_represented_charge_e)) {
        minimum_represented_charge_e = amrex::Real(1.0);
    }
    if (!std::isfinite(minimum_represented_charge_e)
        || !(minimum_represented_charge_e > amrex::Real(0.0))) {
        amrex::Abort(
            "RREA continuity gate could not derive a positive minimum "
            "represented charge from the seed/population policy");
    }
    m_advance_config.minimum_represented_charge_e = static_cast<double>(
        minimum_represented_charge_e);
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
    // Four grow cells cover backtracked photon interaction points up to four
    // cells off-box (c*dt is below one production cell); deposits land in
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

    amrex::Print() << "RREA coupling initialized: Maxwell RZ-Yee material coupling"
                   << ", field_model=" << m_field_model
                   << ", low_energy_cutoff_eV=" << m_low_energy_cutoff_eV
                   << ", seed_events=" << m_seed_schedule.Size()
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
    if (m_maxwell_continuity_reprime_required) {
        // InjectScheduledSeeds runs immediately before this hook.  Deposit the
        // actual post-injection population on the same cell-centered adapter
        // used at the end of the step, then make it rho^n for the fail-closed
        // Maxwell material-continuity identity.  This extra deposit occurs
        // only on initialization/injection steps.
        DepositParticleChargeToRreaGrid(warpx);
        m_advance->PrimeMaxwellContinuityReference();
        m_maxwell_continuity_reprime_required = false;
    }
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
    ResetNetChordStep(warpx, dt_s);
    if (!m_debug_disable_transport && m_air_interaction) {
        ABLASTR_PROFILE("RreaWarpXCoupling::PostPushTransport");
        if (m_debug_actual_continuity_fixture) {
            RunActualContinuityFixtureStep(warpx, step);
            std::vector<RreaSecondaryParticle> no_candidates;
            std::array<std::vector<std::uint64_t>, 3> no_removed_keys;
            std::array<amrex::Long, 3> no_removals{0, 0, 0};
            PreflightAndApplySecondaryPopulationControl(
                warpx, no_candidates, no_removed_keys, no_removals,
                "actual_continuity_fixture", step);
        } else {
            m_air_interaction->Apply(warpx, *this, step, time_s, dt_s);
        }
        // adaptive_resample_v1 population control runs on the committed
        // post-transport population, before BeforeFieldSolve deposits
        // charge; its null-space moves conserve that deposited charge in
        // every realization.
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
    // RreaSeedSchedule owns parsing, sorting and semantic validation.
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
        // fixed-ionization debug source without a transport configuration): the seeds only
        // exercise injection and direct PIC deposition, and the schema-6
        // production gate separately forbids every one of these debug
        // switches, so there are legitimately no certified table ranges to
        // validate against.  The direct_pic_charge and checkpoint_v2 gates
        // and the debug smoke deck all seed particles in exactly this
        // configuration.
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
        && !m_debug_actual_continuity_fixture;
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
    if (m_interaction_table_config_path.empty()) {
        amrex::Abort(
            "RREA Milestone C transport requires "
            "rrea.interaction_table_config unless debug fixed source is enabled");
    }
    m_interaction_tables.Load(m_interaction_table_config_path);
    if (m_transport_model.empty()
        || m_transport_model != m_interaction_tables.TransportModel()) {
        amrex::Abort(
            "rrea.transport_model must exactly match the loaded table configuration");
    }
    auto const electron_range =
        m_interaction_tables.ElectronCertifiedEnergyRangeEv();
    if (!std::isfinite(static_cast<double>(m_low_energy_cutoff_eV))) {
        m_low_energy_cutoff_eV = electron_range.min_eV;
    }
    amrex::Real const table_photon_cutoff_eV =
        m_interaction_tables.BremsAbsoluteCutoffEv();
    if (std::isfinite(static_cast<double>(m_photon_cutoff_eV))
        && m_photon_cutoff_eV != table_photon_cutoff_eV) {
        amrex::Abort(
            "rrea.photon_cutoff_eV does not match the selected interaction "
            "table configuration's brems_absolute_cutoff_eV");
    }
    m_photon_cutoff_eV = table_photon_cutoff_eV;
    m_air_config.low_energy_cutoff_eV = m_low_energy_cutoff_eV;
    m_ledger.low_energy_cutoff_eV = m_low_energy_cutoff_eV;
    m_air_config.photon_cutoff_eV = m_photon_cutoff_eV;
    if (!RreaTransportSubcycleControlsValid(
            m_air_config.particle_interaction,
            /*require_strict_guards=*/true)) {
        amrex::Abort(
            "Loaded schema-6 production tables require strict, finite positive "
            "transport subcycle controls");
    }
    amrex::Real const configured_hard_moller_threshold =
        m_interaction_tables.HardMollerSecondaryThresholdEv();
    if (configured_hard_moller_threshold > amrex::Real(0.0)) {
        if (m_hard_moller_secondary_threshold_input_set) {
            amrex::Real const denom =
                amrex::max(std::abs(configured_hard_moller_threshold), amrex::Real(1.0));
            if (std::abs(m_hard_moller_secondary_threshold_eV - configured_hard_moller_threshold)
                / denom > amrex::Real(1.0e-9)) {
                amrex::Abort(
                    "rrea.hard_moller_secondary_threshold_eV does not match "
                    "the selected interaction-table transport configuration");
            }
        } else {
            m_hard_moller_secondary_threshold_eV = configured_hard_moller_threshold;
        }
    }
    // The deck's scalar rrea.transport_density_ratio is relative to the density
    // the tables were generated at, so the fluid -- whose reduced mobilities are
    // quoted at Loschmidt -- needs it re-expressed against that density instead.
    // The transport reference density is available only after table parsing.
    m_advance_config.fluid.transport_density_ratio =
        m_transport_density_ratio * TransportReferenceDensityKgM3()
        / kReducedMobilityReferenceDensityKgM3;
    // Hard contract, not a hint: low_energy_cutoff_eV < hard_moller_secondary
    // _threshold_eV.  Hard secondaries are sampled only at or above the
    // threshold while restricted dE/dx already carries everything below it as
    // continuous drag, so an inverted configuration counts that energy twice --
    // once as drag, once as a born-then-dropped particle -- and silently loses
    // ion-pair yield.  The threshold is TABLE-defined and the production deck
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

        // The solver-side grids must be genuinely cell-centered: rho's
        // nodal-tagged BoxArray has boxes that overlap at shared node
        // rows: event deposits on a shared row landed in only one of two
        // diverging fluid copies, volume integrals double-count those rows, and
        // cell-centered-only operators receive a nodal layout.
        // convert(ba, cell) recovers the underlying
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

        // Maxwell consumes the exact face current; the cell div(J) binding is
        // diagnostic only.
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
    // The transport density ratio is a static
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
    // Global thinning was preflighted with staged candidates inside the
    // secondary transaction. This step-boundary tail performs only split
    // refill; reaching an un-preflighted thin action is a broken invariant.
    if (m_population_ceiling_policy != "adaptive_resample_v1") {
        return;
    }
    if (m_population_control_interval <= 0
        || step % m_population_control_interval != 0) {
        return;
    }
    if (m_population_target_electron_macros > 0) {
        if (m_population_control_preapplied_step != step
            || (m_population_control_preapplied_species & 1U) == 0U) {
            AdaptiveResampleOneSpecies(
                warpx, m_seed_species_name,
                m_population_target_electron_macros, step, true);
        }
    }
    // No photon branch: the photon target is frozen at zero because photon
    // roulette would change the realized alive photon energy, which the
    // strict photon transport ledger does not account for.
    if (m_population_target_positron_macros > 0) {
        // Positron resample energy shares the electron counters; no strict
        // in-run charged-energy ledger gates it (the photon ledger's
        // annihilation flow is tallied at realization time, so killing a
        // positron macro before it annihilates stays consistent).
        // Electron and positron reductions own distinct append-only RNG
        // channels, so equal support/step keys do not correlate the species.
        if (m_population_control_preapplied_step != step
            || (m_population_control_preapplied_species & 2U) == 0U) {
            AdaptiveResampleOneSpecies(
                warpx, m_positron_species_name,
                m_population_target_positron_macros, step, true);
        }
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
    amrex::Long const count = species.TotalNumberOfParticles(true, false);
    double const split_min_w =
        static_cast<double>(m_population_split_min_weight);
    if (species_name != m_seed_species_name
        && species_name != m_positron_species_name) {
        amrex::Abort(
            "adaptive_resample_v1 received an unmanaged charged species");
    }
    if (RreaAdaptiveResampleAction(count, target, split_min_w)
        == RreaResampleAction::Thin) {
        amrex::Abort(
            "adaptive_resample_v1 thinning was not preflighted with staged candidates");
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
    if (m_debug_actual_continuity_fixture) {
        InjectActualContinuityFixtureParticles(warpx, step);
    }

    if (dt_s <= amrex::Real(0.0) || m_seed_schedule.Empty()) {
        amrex::ignore_unused(step);
        return;
    }

    // One buffer set per seed species: index 0 electrons, 1 positrons.
    struct SeedBuffers {
        amrex::Vector<amrex::ParticleReal> x, y, z, ux, uy, uz, weights;
    };
    std::array<SeedBuffers, 2> buffers;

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
        auto& buffer =
            buffers[event.species_id == rrea::RreaSeedSpeciesPositron ? 1 : 0];
        buffer.x.push_back(static_cast<amrex::ParticleReal>(event.x_m));
        buffer.y.push_back(static_cast<amrex::ParticleReal>(event.y_m));
        buffer.z.push_back(static_cast<amrex::ParticleReal>(event.z_m));
        // Same e+- rest mass, so one momentum primitive serves both species.
        auto const momentum = rrea::RreaNormalizeSeedMomentum(
            event.ux, event.uy, event.uz, event.kinetic_energy_eV);
        buffer.ux.push_back(static_cast<amrex::ParticleReal>(momentum.ux));
        buffer.uy.push_back(static_cast<amrex::ParticleReal>(momentum.uy));
        buffer.uz.push_back(static_cast<amrex::ParticleReal>(momentum.uz));
        buffer.weights.push_back(
            static_cast<amrex::ParticleReal>(event.weight_real_electrons));
        m_injected_physical_weight += event.weight_real_electrons;
        ++m_next_seed_event;
    }

    long const n_electron = static_cast<long>(buffers[0].x.size());
    long const n_positron = static_cast<long>(buffers[1].x.size());
    if (n_electron + n_positron == 0) {
        return;
    }

    struct SeedTarget {
        std::string const& species_name;
        long max_macros;
        SeedBuffers& buffer;
        long count;
    };
    std::array<SeedTarget, 2> const targets = {
        SeedTarget{m_seed_species_name, m_max_electron_macros, buffers[0],
                   n_electron},
        SeedTarget{m_positron_species_name, m_max_positron_macros, buffers[1],
                   n_positron},
    };
    for (auto const& target : targets) {
        if (target.count == 0) {
            continue;
        }
        auto& container = warpx.GetPartContainer()
            .GetParticleContainerFromName(target.species_name);
        EnforcePopulationCeiling(
            warpx,
            target.species_name,
            target.max_macros,
            static_cast<amrex::Long>(target.count),
            "scheduled_seed",
            step);
        amrex::Vector<amrex::Vector<amrex::ParticleReal>> attr_real;
        attr_real.push_back(target.buffer.weights);
        int const nattr_real = append_rrea_previous_position_attributes(
            container, target.buffer.x, target.buffer.y, target.buffer.z,
            target.buffer.ux, target.buffer.uy, target.buffer.uz, attr_real);
        amrex::Vector<amrex::Vector<int>> attr_int;
        container.AddNParticles(
            0,
            target.count,
            target.buffer.x,
            target.buffer.y,
            target.buffer.z,
            target.buffer.ux,
            target.buffer.uy,
            target.buffer.uz,
            nattr_real,
            attr_real,
            0,
            attr_int,
            // uniqueparticles=0 partitions the global seed list across ranks.
            0);
    }

    m_injected_macro_count +=
        static_cast<std::uint64_t>(n_electron + n_positron);
    m_maxwell_continuity_reprime_required = true;
    auto const native_count = warpx.GetPartContainer()
        .GetParticleContainerFromName(m_seed_species_name)
        .TotalNumberOfParticles();
    m_native_seed_particle_count = static_cast<std::uint64_t>(native_count);
    amrex::Print() << "RREA injected native seeds: step=" << step
                   << ", time_s=" << time_s
                   << ", electron_added=" << n_electron
                   << ", positron_added=" << n_positron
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

void RreaWarpXCoupling::PreflightAndApplySecondaryPopulationControl(
    WarpX& warpx,
    std::vector<RreaSecondaryParticle>& candidates,
    std::array<std::vector<std::uint64_t>, 3> const& removed_parent_keys,
    std::array<amrex::Long, 3> const& local_parent_removals,
    char const* origin,
    int step)
{
#if defined(WARPX_DIM_RZ)
    struct LiveSlot {
        std::uint64_t id = 0;
        std::uint64_t* idcpu = nullptr;
        amrex::ParticleReal* weight = nullptr;
        amrex::Real energy_eV = 0.0;
        amrex::ParticleReal planned_weight = 0.0;
    };
    struct CandidateSlot {
        std::uint64_t high = 0;
        std::uint64_t low = 0;
        std::size_t index = 0;
        amrex::ParticleReal planned_weight = 0.0;
    };
    struct ChargedPlan {
        std::vector<LiveSlot> live;
        std::vector<CandidateSlot> staged;
        rrea::RreaGlobalCicPlan global;
        amrex::Long local_live_removed = 0;
        amrex::Long local_staged_removed = 0;
        amrex::Real killed_weight = 0.0;
        amrex::Real boosted_weight = 0.0;
        amrex::Real killed_energy_eV = 0.0;
        amrex::Real boosted_energy_eV = 0.0;
        bool thinning_due = false;
    };
    struct SupportSummary {
        int support_r = 0;
        int support_z = 0;
        int owner_rank = 0;
        std::uint64_t count = 0;
        std::uint64_t capacity = 0;
        std::uint64_t floor = 0;
        std::uint64_t request = 0;
    };

    auto const& geom = warpx.Geom(0);
    auto const domain = geom.Domain();
    auto const plo = geom.ProbLoArray();
    auto const phi = geom.ProbHiArray();
    auto const dx = geom.CellSizeArray();
    int const rank = amrex::ParallelDescriptor::MyProc();
    int const ranks = amrex::ParallelDescriptor::NProcs();
    auto canonical_position = [&](double value, int dim) {
        if (!geom.isPeriodic(dim)) return value;
        double const length = phi[dim] - plo[dim];
        double shifted = std::fmod(value - plo[dim], length);
        if (shifted < 0.0) shifted += length;
        return plo[dim] + shifted;
    };
    auto phase_bin = [](double ux, double uy, double uz, double theta) {
        double const c = std::cos(theta);
        double const s = std::sin(theta);
        double const ur = ux * c + uy * s;
        double const utheta = -ux * s + uy * c;
        double const magnitude = std::sqrt(ux * ux + uy * uy + uz * uz);
        int exponent = magnitude > 0.0 && std::isfinite(magnitude)
            ? std::ilogb(magnitude) : -1024;
        exponent = std::max(-1024, std::min(1023, exponent));
        return (exponent + 1024) * 8
            + (ur >= 0.0 ? 1 : 0)
            + (utheta >= 0.0 ? 2 : 0)
            + (uz >= 0.0 ? 4 : 0);
    };
    auto record = [&](double r, double z, double ux, double uy, double uz,
                      double theta, double weight, bool candidate,
                      std::uint64_t high, std::uint64_t low) {
        r = canonical_position(r, 0);
        z = canonical_position(z, 1);
        double const r_cell = (r - plo[0]) / dx[0]
            + static_cast<double>(domain.smallEnd(0)) - 0.5;
        double const z_cell = (z - plo[1]) / dx[1]
            + static_cast<double>(domain.smallEnd(1)) - 0.5;
        double const i0 = std::floor(r_cell);
        double const j0 = std::floor(z_cell);
        if (!std::isfinite(r_cell) || !std::isfinite(z_cell)
            || i0 < std::numeric_limits<int>::min()
            || i0 > std::numeric_limits<int>::max()
            || j0 < std::numeric_limits<int>::min()
            || j0 > std::numeric_limits<int>::max()) {
            amrex::Abort("adaptive_resample_v1 found an invalid global CIC support");
        }
        rrea::RreaGlobalCicParticle result;
        result.support_r = static_cast<int>(i0);
        result.support_z = static_cast<int>(j0);
        result.phase = phase_bin(ux, uy, uz, theta);
        result.source_rank = rank;
        result.stable_id = low;
        result.fraction_r = r_cell - i0;
        result.fraction_z = z_cell - j0;
        result.weight = weight;
        result.candidate = candidate;
        result.stable_id_high = high;
        return result;
    };
    auto build_plan = [&](std::string const& species_name,
                          RreaSecondarySpecies secondary_species,
                          long target, std::size_t removal_index,
                          std::size_t diagnostic_index,
                          RreaAdaptiveResampleSpecies rng_species,
                          unsigned preapplied_bit) {
        ChargedPlan result;
        if (target <= 0 || m_population_ceiling_policy != "adaptive_resample_v1"
            || m_population_control_interval <= 0
            || step % m_population_control_interval != 0) {
            return result;
        }
        auto& species = warpx.GetPartContainer()
            .GetParticleContainerFromName(species_name);
        std::vector<rrea::RreaGlobalCicParticle> local;
        auto const& pending_removals = removed_parent_keys[removal_index];
        for (WarpXParIter pti(species, 0); pti.isValid(); ++pti) {
            auto& tile = pti.GetParticleTile();
            auto tile_data = tile.getParticleTileData();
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
                if (!particle_id.is_valid()) continue;
                std::uint64_t const parent_key =
                    static_cast<std::uint64_t>(std::llabs(
                        static_cast<amrex::Long>(particle_id)))
                    ^ (static_cast<std::uint64_t>(
                           tile.cpu(static_cast<int>(ip))) << 40);
                if (std::find(pending_removals.begin(), pending_removals.end(),
                              parent_key) != pending_removals.end()) {
                    continue;
                }
                auto& raw_idcpu = tile_data.idcpu(static_cast<int>(ip));
                local.push_back(record(
                    r_data[ip], z_data[ip], ux_data[ip], uy_data[ip], uz_data[ip],
                    theta_data[ip], w_data[ip], false, 0,
                    static_cast<std::uint64_t>(raw_idcpu)));
                result.live.push_back(LiveSlot{
                    static_cast<std::uint64_t>(raw_idcpu), &raw_idcpu,
                    &w_data[ip],
                    RreaKineticEnergyEvFromProperVelocity(
                        ux_data[ip], uy_data[ip], uz_data[ip]), w_data[ip]});
            }
        }
        for (std::size_t i = 0; i < candidates.size(); ++i) {
            auto const& candidate = candidates[i];
            if (candidate.species != secondary_species) continue;
            std::uint64_t const low =
                (candidate.transient_lineage << 2)
                | static_cast<std::uint64_t>(
                    static_cast<int>(candidate.root_species));
            double const u = rrea::RreaElectronProperVelocityFromKineticEv(
                candidate.kinetic_or_photon_energy_eV);
            double const theta = std::atan2(candidate.y_m, candidate.x_m);
            local.push_back(record(
                std::hypot(candidate.x_m, candidate.y_m), candidate.z_m,
                u * candidate.dir_x, u * candidate.dir_y, u * candidate.dir_z,
                theta, candidate.weight, true,
                candidate.root_rng_particle_id, low));
            result.staged.push_back(CandidateSlot{
                candidate.root_rng_particle_id, low, i,
                static_cast<amrex::ParticleReal>(candidate.weight)});
        }
        std::uint64_t const stream_key =
            rng_species == RreaAdaptiveResampleSpecies::Electron
                ? 0x656c656374726f6eULL : 0x706f736974726f6eULL;
        std::vector<std::vector<rrea::RreaGlobalCicParticle>> to_owner(ranks);
        for (auto const& particle : local) {
            int const owner = rrea::RreaGlobalCicSupportOwner(
                particle.support_r, particle.support_z, ranks, stream_key);
            to_owner[owner].push_back(particle);
        }
        auto owned = alltoall_trivial_records(to_owner);
        if (local.size() > static_cast<std::size_t>(
                std::numeric_limits<amrex::Long>::max() / ranks)) {
            amrex::Abort("adaptive_resample_v1 global particle count can overflow Long");
        }
        amrex::Long global_count = static_cast<amrex::Long>(local.size());
        amrex::ParallelDescriptor::ReduceLongSum(global_count);
        std::size_t const target_count = static_cast<std::size_t>(target);
        if (target_count > std::numeric_limits<std::size_t>::max()
                - target_count / 4U) {
            amrex::Abort("adaptive_resample_v1 target overflows its control band");
        }
        result.thinning_due = static_cast<std::size_t>(global_count)
            > target_count + target_count / 4U;
        std::sort(owned.begin(), owned.end(), [](auto const& lhs, auto const& rhs) {
            if (lhs.support_r != rhs.support_r) return lhs.support_r < rhs.support_r;
            if (lhs.support_z != rhs.support_z) return lhs.support_z < rhs.support_z;
            if (lhs.phase != rhs.phase) return lhs.phase < rhs.phase;
            if (lhs.candidate != rhs.candidate) return lhs.candidate < rhs.candidate;
            if (lhs.stable_id_high != rhs.stable_id_high) {
                return lhs.stable_id_high < rhs.stable_id_high;
            }
            return lhs.stable_id < rhs.stable_id;
        });
        struct OwnerGroup {
            std::size_t begin = 0;
            std::size_t end = 0;
            SupportSummary summary;
        };
        std::vector<OwnerGroup> groups;
        amrex::Long owner_capacity = 0;
        amrex::Long owner_floor = 0;
        for (std::size_t begin = 0; begin < owned.size();) {
            std::size_t end = begin + 1U;
            while (end < owned.size()
                   && owned[end].support_r == owned[begin].support_r
                   && owned[end].support_z == owned[begin].support_z) ++end;
            std::vector<rrea::RreaCicResampleParticle> support;
            support.reserve(end - begin);
            for (std::size_t i = begin; i < end; ++i) {
                support.push_back({owned[i].fraction_r, owned[i].fraction_z,
                                   owned[i].weight});
            }
            std::size_t const capacity =
                rrea::RreaCicResampleRemovalCapacity(support);
            std::size_t const floor = support.size() - capacity;
            if (capacity > static_cast<std::size_t>(
                    std::numeric_limits<amrex::Long>::max() - owner_capacity)
                || floor > static_cast<std::size_t>(
                    std::numeric_limits<amrex::Long>::max() - owner_floor)) {
                amrex::Abort("adaptive_resample_v1 owner capacity overflows Long");
            }
            owner_capacity += static_cast<amrex::Long>(capacity);
            owner_floor += static_cast<amrex::Long>(floor);
            groups.push_back(OwnerGroup{begin, end, SupportSummary{
                owned[begin].support_r, owned[begin].support_z, rank,
                static_cast<std::uint64_t>(support.size()),
                static_cast<std::uint64_t>(capacity),
                static_cast<std::uint64_t>(floor), 0}});
            begin = end;
        }
        amrex::Long global_capacity = owner_capacity;
        amrex::Long global_floor = owner_floor;
        amrex::ParallelDescriptor::ReduceLongSum(global_capacity);
        amrex::ParallelDescriptor::ReduceLongSum(global_floor);
        result.global.capacity = static_cast<std::size_t>(global_capacity);
        result.global.geometric_floor = static_cast<std::size_t>(global_floor);
        m_resample_exact_capacity[diagnostic_index] =
            global_capacity;
        m_resample_geometric_floor[diagnostic_index] =
            global_floor;
        if (result.thinning_due) {
            m_population_control_preapplied_step = step;
            m_population_control_preapplied_species |= preapplied_bit;
        }
        amrex::Long nominal_request = result.thinning_due
            ? std::min(
                global_count - static_cast<amrex::Long>(target),
                global_capacity)
            : 0;
        result.global.requested = static_cast<std::size_t>(nominal_request);

        int const root = amrex::ParallelDescriptor::IOProcessorNumber();
        std::vector<std::vector<SupportSummary>> summaries_to_root(ranks);
        for (auto const& group : groups) {
            summaries_to_root[root].push_back(group.summary);
        }
        auto global_summaries = alltoall_trivial_records(summaries_to_root);
        std::vector<std::vector<SupportSummary>> requests_to_owner(ranks);
        if (rank == root) {
            std::sort(
                global_summaries.begin(), global_summaries.end(),
                [](auto const& lhs, auto const& rhs) {
                    if (lhs.support_r != rhs.support_r) {
                        return lhs.support_r < rhs.support_r;
                    }
                    return lhs.support_z < rhs.support_z;
                });
            amrex::Long remaining = nominal_request;
            std::uint64_t summary_count = 0, summary_capacity = 0,
                          summary_floor = 0;
            for (std::size_t i = 0; i < global_summaries.size(); ++i) {
                auto summary = global_summaries[i];
                if ((i > 0
                     && summary.support_r == global_summaries[i - 1].support_r
                     && summary.support_z == global_summaries[i - 1].support_z)
                    || summary.owner_rank != rrea::RreaGlobalCicSupportOwner(
                        summary.support_r, summary.support_z, ranks, stream_key)) {
                    amrex::Abort("adaptive_resample_v1 support ownership is inconsistent");
                }
                summary_count += summary.count;
                summary_capacity += summary.capacity;
                summary_floor += summary.floor;
                summary.request = static_cast<std::uint64_t>(std::min<amrex::Long>(
                    remaining, static_cast<amrex::Long>(summary.capacity)));
                remaining -= static_cast<amrex::Long>(summary.request);
                requests_to_owner[summary.owner_rank].push_back(summary);
            }
            if (summary_count != static_cast<std::uint64_t>(global_count)
                || summary_capacity != static_cast<std::uint64_t>(global_capacity)
                || summary_floor != static_cast<std::uint64_t>(global_floor)
                || remaining != 0) {
                amrex::Abort("adaptive_resample_v1 support summaries do not close globally");
            }
        }
        auto requests = alltoall_trivial_records(requests_to_owner);
        std::map<std::pair<int, int>, SupportSummary> request_by_support;
        for (auto const& request : requests) {
            if (request.owner_rank != rank
                || !request_by_support.emplace(
                    std::make_pair(request.support_r, request.support_z),
                    request).second) {
                amrex::Abort("adaptive_resample_v1 routed an invalid support request");
            }
        }
        if (request_by_support.size() != groups.size()) {
            amrex::Abort("adaptive_resample_v1 did not return every owner support");
        }

        std::vector<std::vector<rrea::RreaGlobalCicUpdate>> updates_to_source(ranks);
        amrex::Long owner_removed = 0;
        for (auto const& group : groups) {
            auto const found = request_by_support.find(std::make_pair(
                group.summary.support_r, group.summary.support_z));
            auto const request = static_cast<std::size_t>(found->second.request);
            if (request == 0) continue;
            std::vector<rrea::RreaGlobalCicParticle> support(
                owned.begin() + static_cast<std::ptrdiff_t>(group.begin),
                owned.begin() + static_cast<std::ptrdiff_t>(group.end));
            auto plan = rrea::RreaPlanGlobalCicThinning<amrex::ParticleReal>(
                support, support.size() - request, ranks, stream_key,
                [&](std::uint64_t group_id, std::size_t reduction) {
                    return RreaAdaptiveResampleCicUniform(
                        m_rng_seed, group_id ^ m_population_controller_rng_salt,
                        static_cast<std::uint64_t>(step), reduction, rng_species);
                });
            if (!plan.valid() || plan.capacity != group.summary.capacity
                || plan.geometric_floor != group.summary.floor
                || plan.removed == 0
                || plan.removed > static_cast<std::size_t>(
                    std::numeric_limits<amrex::Long>::max() - owner_removed)) {
                amrex::Abort("adaptive_resample_v1 owner rejected a support plan");
            }
            owner_removed += static_cast<amrex::Long>(plan.removed);
            for (auto const& update : plan.updates) {
                updates_to_source[update.source_rank].push_back(update);
            }
        }
        amrex::Long planned_removed = owner_removed;
        amrex::ParallelDescriptor::ReduceLongSum(planned_removed);
        result.global.removed = static_cast<std::size_t>(planned_removed);
        result.global.updates = alltoall_trivial_records(updates_to_source);
        if (nominal_request > 0 && planned_removed < nominal_request) {
            amrex::Abort("adaptive_resample_v1 owner plans made insufficient progress");
        }
        using Identity = std::tuple<bool, std::uint64_t, std::uint64_t>;
        std::map<Identity, amrex::ParticleReal> updates;
        for (auto const& update : result.global.updates) {
            if (update.source_rank != rank) {
                amrex::Abort("adaptive_resample_v1 misrouted a particle update");
            }
            auto const inserted = updates.emplace(
                Identity{update.candidate, update.stable_id_high,
                         update.stable_id},
                static_cast<amrex::ParticleReal>(update.stored_weight));
            if (!inserted.second) {
                amrex::Abort("adaptive_resample_v1 produced a duplicate local update");
            }
        }
        auto account = [&](double old_weight, double new_weight,
                           amrex::Real energy_eV) {
            if (new_weight < old_weight) {
                amrex::Real const delta = old_weight - new_weight;
                result.killed_weight += delta;
                result.killed_energy_eV += delta * energy_eV;
            } else if (new_weight > old_weight) {
                amrex::Real const delta = new_weight - old_weight;
                result.boosted_weight += delta;
                result.boosted_energy_eV += delta * energy_eV;
            }
        };
        for (auto& slot : result.live) {
            auto const found = updates.find(Identity{false, 0, slot.id});
            if (found != updates.end()) {
                slot.planned_weight = found->second;
                updates.erase(found);
            }
            account(*slot.weight, slot.planned_weight, slot.energy_eV);
            result.local_live_removed += slot.planned_weight == 0.0 ? 1 : 0;
        }
        for (auto& slot : result.staged) {
            auto const found = updates.find(Identity{true, slot.high, slot.low});
            if (found != updates.end()) {
                slot.planned_weight = found->second;
                updates.erase(found);
            }
            auto const& candidate = candidates[slot.index];
            account(candidate.weight, slot.planned_weight,
                    candidate.kinetic_or_photon_energy_eV);
            result.local_staged_removed += slot.planned_weight == 0.0 ? 1 : 0;
        }
        if (!updates.empty()) {
            amrex::Abort("adaptive_resample_v1 received an unknown local update");
        }
        amrex::Long routed_removed =
            result.local_live_removed + result.local_staged_removed;
        amrex::ParallelDescriptor::ReduceLongSum(routed_removed);
        if (routed_removed != static_cast<amrex::Long>(result.global.removed)) {
            amrex::Abort("adaptive_resample_v1 global removal routing is inconsistent");
        }
        return result;
    };

    m_population_control_preapplied_step = step;
    m_population_control_preapplied_species = 0;
    ChargedPlan electron = build_plan(
        m_seed_species_name, RreaSecondarySpecies::Electron,
        m_population_target_electron_macros, 0, 0,
        RreaAdaptiveResampleSpecies::Electron, 1U);
    ChargedPlan positron = build_plan(
        m_positron_species_name, RreaSecondarySpecies::Positron,
        m_population_target_positron_macros, 2, 1,
        RreaAdaptiveResampleSpecies::Positron, 2U);

    std::array<amrex::Long, 3> local_candidates{0, 0, 0};
    for (auto const& candidate : candidates) {
        std::size_t const index = candidate.species == RreaSecondarySpecies::Electron
            ? 0U : candidate.species == RreaSecondarySpecies::Photon ? 1U : 2U;
        ++local_candidates[index];
    }
    local_candidates[0] -= static_cast<amrex::Long>(std::count_if(
        electron.staged.begin(), electron.staged.end(),
        [](auto const& slot) { return slot.planned_weight == 0.0; }));
    local_candidates[2] -= static_cast<amrex::Long>(std::count_if(
        positron.staged.begin(), positron.staged.end(),
        [](auto const& slot) { return slot.planned_weight == 0.0; }));
    if (local_parent_removals[0]
            > std::numeric_limits<amrex::Long>::max()
                - electron.local_live_removed
        || local_parent_removals[2]
            > std::numeric_limits<amrex::Long>::max()
                - positron.local_live_removed) {
        amrex::Abort("adaptive_resample_v1 removal count overflow");
    }
    PreflightSecondaryBatch(
        warpx, local_candidates[0], local_candidates[1], local_candidates[2],
        local_parent_removals[0] + electron.local_live_removed,
        local_parent_removals[1],
        local_parent_removals[2] + positron.local_live_removed,
        origin, step);

    auto apply = [&](ChargedPlan& plan,
                     WarpXParticleContainer& species) {
        bool invalidated = false;
        for (auto const& slot : plan.live) {
            *slot.weight = slot.planned_weight;
            if (slot.planned_weight == 0.0) {
                amrex::ParticleIDWrapper<> particle_id(*slot.idcpu);
                particle_id.make_invalid();
                invalidated = true;
            }
        }
        for (auto const& slot : plan.staged) {
            candidates[slot.index].weight = slot.planned_weight;
        }
        if (invalidated) species.deleteInvalidParticles();
        m_resample_killed_count += static_cast<std::uint64_t>(
            plan.local_live_removed + plan.local_staged_removed);
        m_resample_killed_weight += plan.killed_weight;
        m_resample_boost_weight += plan.boosted_weight;
        m_resample_killed_energy_eV += plan.killed_energy_eV;
        m_resample_boost_energy_eV += plan.boosted_energy_eV;
        m_resample_thin_rounds += plan.global.removed > 0 ? 1U : 0U;
    };
    auto& electron_species = warpx.GetPartContainer()
        .GetParticleContainerFromName(m_seed_species_name);
    auto& positron_species = warpx.GetPartContainer()
        .GetParticleContainerFromName(m_positron_species_name);
    apply(electron, electron_species);
    apply(positron, positron_species);
    candidates.erase(
        std::remove_if(candidates.begin(), candidates.end(), [](auto const& p) {
            return p.species != RreaSecondarySpecies::Photon
                && p.weight == amrex::Real(0.0);
        }),
        candidates.end());
#else
    amrex::ignore_unused(
        warpx, candidates, removed_parent_keys, local_parent_removals,
        origin, step);
    amrex::Abort("adaptive_resample_v1 requires the WarpX RZ build");
#endif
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
    m_ion_pair_source_weight += event_weight;
    m_ion_pair_source_z_weighted_m += event_weight * z_m;
    if (secondary_energy_eV < m_low_energy_cutoff_eV) {
        m_events->AddLowElectronSource(lev, r_m, z_m, event_weight);
    } else {
        // This above-cutoff secondary belongs to the kinetic path; adding it to
        // ne_low as well would double-count its charge and energy.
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
    m_ion_pair_source_weight += ion_weight;
    m_ion_pair_source_z_weighted_m += ion_weight * z_m;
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

void RreaWarpXCoupling::ResetNetChordStep(WarpX& warpx, amrex::Real dt_s)
{
    auto const& geom = warpx.Geom(0);
    if (geom.isPeriodic(1)) {
        amrex::Abort(
            "RREA net-chord current deposition does not support periodic z: "
            "a wrapped endpoint pair would deposit a segment nobody flew");
    }
    int constexpr pad = 2;
    auto const& domain = geom.Domain();
    m_netchord_physical_nr = domain.length(0);
    m_netchord_physical_nz = domain.length(1);
    m_netchord_physical_z_begin = pad;
    m_netchord_grid.nr = m_netchord_physical_nr + pad;
    m_netchord_grid.nz = m_netchord_physical_nz + 2 * pad;
    m_netchord_grid.dr = geom.CellSize(0);
    m_netchord_grid.dz = geom.CellSize(1);
    m_netchord_grid.r_lo = geom.ProbLo(0);
    m_netchord_grid.z_lo = geom.ProbLo(1) - pad * geom.CellSize(1);
    m_netchord_grid.resize();
    m_netchord_dt_s = dt_s;
    m_netchord_segment_count = 0;
    m_netchord_abs_charge_e = amrex::Real(0.0);
    m_netchord_z_displacement_e_m = amrex::Real(0.0);
    m_netchord_created_charge_e = amrex::Real(0.0);
    m_netchord_escaped_charge_e = amrex::Real(0.0);
    m_netchord_demoted_charge_e = amrex::Real(0.0);
    m_netchord_annihilated_charge_e = amrex::Real(0.0);
}

void RreaWarpXCoupling::AccumulateChargedSegment(
    int lev,
    amrex::Real r0_m,
    amrex::Real z0_m,
    amrex::Real r1_m,
    amrex::Real z1_m,
    amrex::Real charge_e_weight,
    std::uint64_t channels)
{
    if (lev != 0) {
        amrex::Abort(
            "RREA net-chord deposition is single-level (pinned mode contract)");
    }
    if (channels & kRreaSegmentChannelCreated) {
        m_netchord_created_charge_e += charge_e_weight;
    }
    if (channels & kRreaSegmentChannelEscaped) {
        m_netchord_escaped_charge_e += charge_e_weight;
    }
    if (channels & kRreaSegmentChannelDemoted) {
        m_netchord_demoted_charge_e += charge_e_weight;
    }
    if (channels & kRreaSegmentChannelAnnihilated) {
        m_netchord_annihilated_charge_e += charge_e_weight;
    }
    if (charge_e_weight == amrex::Real(0.0)) {
        return;
    }
    if (!(m_netchord_dt_s > amrex::Real(0.0)) || m_netchord_grid.rho.empty()) {
        amrex::Abort(
            "RREA net-chord segment arrived before the per-step scratch was armed");
    }
    ++m_netchord_segment_count;
    m_netchord_abs_charge_e += std::abs(charge_e_weight);
    m_netchord_z_displacement_e_m += charge_e_weight * (z1_m - z0_m);
    double const q = static_cast<double>(charge_e_weight);
    rrea::DepositChargeCIC(m_netchord_grid, -q, r0_m, z0_m);
    rrea::DepositChargeCIC(m_netchord_grid, q, r1_m, z1_m);
    rrea::DepositSegmentRZ(
        m_netchord_grid, q, static_cast<double>(m_netchord_dt_s),
        r0_m, z0_m, r1_m, z1_m);
}

void RreaWarpXCoupling::AccumulateChargedEscape(
    int lev,
    amrex::Real trajectory_start_r_m,
    amrex::Real trajectory_start_z_m,
    amrex::Real final_microchord_start_r_m,
    amrex::Real final_microchord_start_z_m,
    amrex::Real crossing_r_m,
    amrex::Real crossing_z_m,
    amrex::Real charge_e_weight,
    std::uint64_t channels,
    std::uint32_t faces)
{
    if (lev != 0) {
        amrex::Abort(
            "RREA charged escape deposition is single-level (pinned mode contract)");
    }
    if ((channels & kRreaSegmentChannelEscaped) == 0U) {
        amrex::Abort(
            "RREA charged escape deposition is missing its escaped channel");
    }
    if (channels & kRreaSegmentChannelCreated) {
        m_netchord_created_charge_e += charge_e_weight;
    }
    m_netchord_escaped_charge_e += charge_e_weight;
    if (charge_e_weight == amrex::Real(0.0)) {
        return;
    }
    if (!(m_netchord_dt_s > amrex::Real(0.0))
        || m_netchord_grid.rho.empty()
        || m_netchord_physical_nr <= 0
        || m_netchord_physical_nz <= 0) {
        amrex::Abort(
            "RREA charged escape arrived before the per-step scratch was armed");
    }
    double const q = static_cast<double>(charge_e_weight);
    auto const deposit = rrea::DepositEscapingSegmentRZ(
        m_netchord_grid,
        q,
        static_cast<double>(m_netchord_dt_s),
        trajectory_start_r_m,
        trajectory_start_z_m,
        final_microchord_start_r_m,
        final_microchord_start_z_m,
        crossing_r_m,
        crossing_z_m,
        m_netchord_physical_nr,
        m_netchord_physical_z_begin,
        m_netchord_physical_nz,
        faces);
    if (!deposit.valid) {
        amrex::Abort(
            "RREA charged escape could not close its exact boundary CIC cloud");
    }
    ++m_netchord_segment_count;
    m_netchord_abs_charge_e += std::abs(charge_e_weight);
    m_netchord_z_displacement_e_m += charge_e_weight
        * (crossing_z_m - trajectory_start_z_m)
        + static_cast<amrex::Real>(
            deposit.explicit_z_displacement_charge);
}

// ONE batch-commit primitive for every locally created macroparticle -- the
// electron/positron/photon Create* entry points below are thin species
// policies over it (species container, ceiling, momentum mapping, counters).
// This is also the single home of the AddNParticles wiring (the runtime
// attribute-layout aborts in append_rrea_previous_position_attributes are
// its guard).  Momentum conventions: charged secondaries carry the proper
// velocity u(K) along the given direction (zero direction falls back to
// +z; K <= 0 keeps the raw components); photons carry p = E_gamma * dir in
// the eV momentum convention (zero direction falls back to +z) and a
// non-positive E_gamma is skipped.  All ranks call collectively so
// AddNParticles/Redistribute cannot diverge when only one rank sampled a
// secondary.
void RreaWarpXCoupling::CommitLocalParticleBatch(
    WarpX& warpx,
    std::string const& species_name,
    amrex::Long max_macros,
    char const* ceiling_context,
    bool photon_momentum,
    std::uint64_t& created_count,
    amrex::Real& created_weight,
    std::vector<amrex::Real> const& x_m,
    std::vector<amrex::Real> const& y_m,
    std::vector<amrex::Real> const& z_m,
    std::vector<amrex::Real> const& ux,
    std::vector<amrex::Real> const& uy,
    std::vector<amrex::Real> const& uz,
    std::vector<amrex::Real> const& weight,
    std::vector<amrex::Real> const& energy_eV,
    int step,
    bool population_ceiling_preflighted)
{
    std::size_t const count = x_m.size();
    if (y_m.size() != count || z_m.size() != count || ux.size() != count
        || uy.size() != count || uz.size() != count || weight.size() != count
        || energy_eV.size() != count) {
        amrex::Abort("RREA local particle batch has inconsistent vector sizes");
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
        if (weight[i] <= amrex::Real(0.0)
            || (photon_momentum && energy_eV[i] <= amrex::Real(0.0))) {
            continue;
        }
        amrex::Real px_value = ux[i];
        amrex::Real py_value = uy[i];
        amrex::Real pz_value = uz[i];
        amrex::Real const direction_norm = std::sqrt(
            px_value * px_value + py_value * py_value + pz_value * pz_value);
        if (photon_momentum) {
            amrex::Real const scale = direction_norm > amrex::Real(0.0)
                ? energy_eV[i] / direction_norm
                : energy_eV[i];
            px_value = ux[i] * scale;
            py_value = uy[i] * scale;
            pz_value = direction_norm > amrex::Real(0.0)
                ? uz[i] * scale
                : energy_eV[i];
        } else if (energy_eV[i] > amrex::Real(0.0)) {
            amrex::Real const u_mag =
                rrea::RreaElectronProperVelocityFromKineticEv(energy_eV[i]);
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

    auto& species =
        warpx.GetPartContainer().GetParticleContainerFromName(species_name);

    if (!population_ceiling_preflighted) {
        EnforcePopulationCeiling(
            warpx,
            species_name,
            max_macros,
            global_spawn_count,
            ceiling_context,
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
        species, x, y, z, px, py, pz, attr_real);
    amrex::Vector<amrex::Vector<int>> attr_int;
    species.AddNParticles(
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

    created_count += static_cast<std::uint64_t>(x.size());
    created_weight += total_weight;
    // Native seed count refresh is deferred to
    // diag/checkpoint writes (see RefreshNativeParticleCounts call sites).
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
    CommitLocalParticleBatch(
        warpx, m_seed_species_name, m_max_electron_macros,
        "electron_secondary_batch", /*photon_momentum=*/false,
        m_kinetic_secondary_electron_count, m_kinetic_secondary_weight,
        x_m, y_m, z_m, ux, uy, uz, weight, kinetic_energy_eV,
        step, population_ceiling_preflighted);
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
    CommitLocalParticleBatch(
        warpx, m_positron_species_name, m_max_positron_macros,
        "positron_secondary_batch", /*photon_momentum=*/false,
        m_positron_created_count, m_positron_created_weight,
        x_m, y_m, z_m, ux, uy, uz, weight, kinetic_energy_eV,
        step, population_ceiling_preflighted);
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
    CommitLocalParticleBatch(
        warpx, m_photon_species_name, m_max_photon_macros,
        "photon_secondary_batch", /*photon_momentum=*/true,
        m_photon_created_count, m_photon_created_weight,
        x_m, y_m, z_m, ux, uy, uz, weight, photon_energy_eV,
        step, population_ceiling_preflighted);
}








void RreaWarpXCoupling::RecordPhotonLocalDeposit(
    amrex::Real event_weight,
    amrex::Real photon_energy_eV)
{
    if (event_weight > amrex::Real(0.0) && photon_energy_eV > amrex::Real(0.0)) {
        m_ledger.photon_local_deposit_energy_eV += event_weight * photon_energy_eV;
    }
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
    // Photons created by annihilation enter the transport source flow in full.
    // If either falls below the transport cutoff, its corresponding local
    // deposit must therefore appear on the sink side exactly once.
    RecordPhotonLocalDeposit(event_weight, local_deposit_energy_eV);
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
            // Er is an odd vector component at the RZ axis. The scalar
            // cell-centred clamp above returns the first-cell value inside
            // r=dr/2; continue it linearly to the required Er(0)=0 limit.
            sample.er_v_per_m *= rrea::RreaOddRadialAxisScale(
                r_m, prob_lo[0], dx[0]);
        }
        if (m_advance != nullptr && m_advance->MaxwellActive()) {
            sample.btheta_t = static_cast<amrex::Real>(
                m_advance->MaxwellBthetaAt(r_m, z_m));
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

// Governing identity: div J = -d(rho)/dt -- reconstructs a cell current
// divergence source from the deposited charge change when the exact
// net-chord face current is unavailable (diagnostic fallback only; Maxwell
// consumes the exact face current).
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

void RreaWarpXCoupling::ValidateMPIConsensusBatch(
    std::initializer_list<std::pair<char const*, int>> values) const
{
    // One min plus one max allreduce for the whole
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
    ValidateMPIConsensusBatch({
        {"rrea.enable", m_enabled ? 1 : 0},
        {"m_initialized_preinit", m_initialized ? 1 : 0},
    });
    if (!m_enabled) {
        return false;
    }
    InitFromWarpX(warpx);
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
        {"m_debug_disable_field_copyback", m_debug_disable_field_copyback ? 1 : 0},
        {"m_debug_disable_checkpoint", m_debug_disable_checkpoint ? 1 : 0},
        {"m_events_present", m_events ? 1 : 0},
        {"m_advance_present", m_advance ? 1 : 0},
    });

    if (!initialization) {
        ++m_before_field_solve_count;
        ++m_field_advance_count;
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
    // Log the first confirmation and the reduced-diagnostic cadence.
    if (m_before_field_solve_count == 1 || reduced_diag_due) {
        amrex::Print() << "RREA Maxwell field advance: step="
                       << step
                       << ", time_s=" << time_s
                       << ", dt_s=" << dt_s
                       << ", hook_call_count=" << m_before_field_solve_count
                       << ", field_advance_count=" << m_field_advance_count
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
    } else {
        // In the electrostatic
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

        {
            ABLASTR_PROFILE("RreaWarpXCoupling::FieldHandoff");
            DepositParticleChargeToRreaGrid(warpx);
            if (!initialization) {
                BuildPicCurrentDivergenceFallback(dt_s);
            }
        }
    }

    if (initialization) {
        // Fresh initialization and checkpoint restore both have the actual
        // particle adapter and persisted fluid state bound here. Scheduled
        // injection, if any, re-primes once more in the pre-push hook.
        m_advance->PrimeMaxwellContinuityReference();
        m_maxwell_continuity_reprime_required = false;
        if (!m_restored_from_checkpoint && !m_debug_disable_field_copyback) {
            // The run starts on the analytic ambient (scattered field zero)
            // and seed charge builds its field dynamically at finite speed.
            CopyAdaptersToWarpXFields();
        }
        if (!m_debug_disable_field_copyback) {
            // Refresh physical field guards on both fresh initialization and
            // restored native state so the first gather is independent of
            // checkpointed ghost bytes.
            for (int lev = 0;
                 lev < static_cast<int>(m_level_bindings.size()); ++lev) {
                warpx.ApplyEfieldBoundary(lev, PatchType::fine, time_s);
            }
        }
        m_gather_fab_cache_valid = false;
        return true;
    }

    {
        ABLASTR_PROFILE("RreaWarpXCoupling::EventSync");
        for (int lev = 0; lev <= m_events->FinestLevel(); ++lev) {
            m_events->NormalizeAndSync(
                lev,
                dt_s,
                /*normalize_diagnostic_fields=*/reduced_diag_due,
                /*fill_boundaries=*/true);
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

    m_advance_config.collect_ion_drift_center_diagnostics = reduced_diag_due;
    m_advance->BindKineticCurrent(
        &m_netchord_grid.jr, &m_netchord_grid.jz,
        /*pad_cells=*/2, /*charge_per_index_flux_c=*/rrea::qe);
    m_advance->SetMaxwellBoundaryRecordDir(m_output_dir);
    {
        ABLASTR_PROFILE("RreaWarpXCoupling::FluidAndMaxwell");
        m_advance->AdvanceOneStep(dt_s, m_advance_config);
    }
    if (m_debug_actual_continuity_fixture) {
        VerifyActualContinuityFixtureAfterAdvance(warpx, step);
    }
    m_advance->AppendMaxwellBoundaryRecord(
        static_cast<double>(time_s) + static_cast<double>(dt_s));

    if (m_debug_disable_field_copyback) {
    } else {
        ABLASTR_PROFILE("RreaWarpXCoupling::FieldCopyback");
        CopyAdaptersToWarpXFields();
        for (int lev = 0; lev < static_cast<int>(m_level_bindings.size()); ++lev) {
            // The RREA hook returns before WarpX's electrostatic solver can run
            // its normal boundary path.  Apply the configured physical E-field
            // boundary conditions after the valid nodal/Yee values have been
            // synchronized and the interior/periodic guards filled.
            warpx.ApplyEfieldBoundary(lev, PatchType::fine, time_s);
        }
    }

    if (!initialization && m_cd_plane_flux.Enabled()) {
        m_cd_plane_last_observed_step = step;
        m_cd_plane_last_observed_time_s = time_s;
        MaybeWriteCdPlaneFlux(step, time_s, /*force=*/false);
    }

    if (m_video_diag_enable) {
        ABLASTR_PROFILE("RreaWarpXCoupling::VideoFrame");
        MaybeWriteVideoFrame(warpx, step, time_s);
    } else {
    }

    if (reduced_diag_due) {
        ABLASTR_PROFILE("RreaWarpXCoupling::WriteDiagnostics");
        // Refresh the diagnostic-only native seed
        // count here (and in WriteCheckpoint) instead of after every spawn.
        // adaptive_resample_v1 may thin or split BETWEEN the spawns and this
        // point, which is exactly why the count is re-read here rather than
        // cached per spawn: the refresh sees the committed post-resample
        // population, and the reduced CSV's macro-count telemetry sawtooths
        // with the roulette by design (weight sums do not).
        RefreshNativeParticleCounts(warpx);
        WriteDiagnostics(m_output_dir, step, time_s);
    } else {
    }

    for (int lev = 0; lev <= m_events->FinestLevel(); ++lev) {
        m_events->Reset(lev);
    }
    return true;
}


}  // namespace rrea::warpx
