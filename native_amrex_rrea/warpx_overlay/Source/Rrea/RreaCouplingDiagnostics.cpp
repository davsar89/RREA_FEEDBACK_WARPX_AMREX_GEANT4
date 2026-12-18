// The reduced-diagnostic CSV of RreaWarpXCoupling: the per-append scalar
// census of the fluid, event, ledger and field state.

#include "RreaWarpXCoupling.H"

#include "RreaCouplingDetail.H"
#include "RreaParticleSweep.H"

#include "rrea/RreaCsvTextUtil.H"
#include "rrea/RreaReducedObservables.H"

#include "Particles/MultiParticleContainer.H"
#include "Particles/WarpXParticleContainer.H"
#include "WarpX.H"

#include <AMReX_Array4.H>
#include <AMReX_Loop.H>
#include <AMReX_MFIter.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Print.H>
#include <AMReX_Utility.H>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#include <utility>
#include <vector>

namespace rrea::warpx {

using detail::global_count_sum;
using detail::global_vector_max;
using detail::global_vector_sum;
using detail::join_path;
using detail::photon_species_energy;

namespace {

using rrea::csv_text::split_csv_line;

amrex::Real max_field(amrex::MultiFab const& mf)
{
    return mf.max(0, 0, false);
}

// Long companion to the detail header's batched real reductions.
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

amrex::Real volume_integral_rz(amrex::MultiFab const& mf, amrex::Geometry const& geom)
{
    amrex::Real local = amrex::Real(0.0);
    for (amrex::MFIter mfi(mf, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        auto const arr = mf.const_array(mfi);
        amrex::LoopOnCpu(mfi.tilebox(), [&](int i, int j, int k) noexcept {
            local += arr(i, j, k) * cell_volume_rz(geom, i, j);
        });
    }
    amrex::ParallelDescriptor::ReduceRealSum(local);
    return local;
}

struct SpeciesWeightStatistics {
    amrex::Long macro_count = 0;
    amrex::Real total_weight = amrex::Real(0.0);
    amrex::Real sum_weight_squared = amrex::Real(0.0);
    amrex::Real max_weight = std::numeric_limits<amrex::Real>::quiet_NaN();

    [[nodiscard]] amrex::Real EffectiveSampleSize() const noexcept
    {
        return sum_weight_squared > amrex::Real(0.0)
            ? total_weight * total_weight / sum_weight_squared
            : amrex::Real(0.0);
    }
};

std::array<SpeciesWeightStatistics, 3> species_weight_statistics(
    std::array<std::string, 3> const& names)
{
    std::array<SpeciesWeightStatistics, 3> stats;
    std::vector<amrex::Long> counts(names.size(), 0);
    std::vector<amrex::Real> sums(2 * names.size(), amrex::Real(0.0));
    std::vector<amrex::Real> maxima(
        names.size(), -std::numeric_limits<amrex::Real>::infinity());
    for (std::size_t species_index = 0; species_index < names.size(); ++species_index) {
        if (names[species_index].empty()) {
            continue;
        }
        RreaForEachValidParticle(
            WarpX::GetInstance().GetPartContainer()
                .GetParticleContainerFromName(names[species_index]),
            [&, species_index](RreaLiveParticle const& particle) {
                amrex::Real const w = particle.weight;
                ++counts[species_index];
                sums[2 * species_index] += w;
                sums[2 * species_index + 1] += w * w;
                maxima[species_index] = amrex::max(maxima[species_index], w);
            });
    }
    global_vector_long_sum(counts);
    global_vector_sum(sums);
    global_vector_max(maxima);
    for (std::size_t i = 0; i < names.size(); ++i) {
        stats[i].macro_count = counts[i];
        stats[i].total_weight = sums[2 * i];
        stats[i].sum_weight_squared = sums[2 * i + 1];
        stats[i].max_weight = counts[i] > 0
            ? maxima[i]
            : std::numeric_limits<amrex::Real>::quiet_NaN();
    }
    return stats;
}

}  // namespace

amrex::Real detail::maximum_represented_charge_e(
    std::array<std::string, 3> const& names)
{
    // One electron floors an empty domain: the gate needs a positive quantum
    // before any macro exists, and no smaller one is representable.
    amrex::Real maximum = amrex::Real(1.0);
    for (auto const& name : names) {
        if (name.empty()) { continue; }
        RreaForEachValidParticle(
            WarpX::GetInstance().GetPartContainer().GetParticleContainerFromName(name),
            [&](RreaLiveParticle const& p) { maximum = amrex::max(maximum, p.weight); });
    }
    amrex::ParallelDescriptor::ReduceRealMax(maximum);
    return maximum;
}

namespace {

amrex::Real electron_species_weight_above_energy(
    std::string const& name,
    amrex::Real threshold_eV)
{
    if (name.empty()) {
        return amrex::Real(0.0);
    }
    amrex::Real local = amrex::Real(0.0);
    RreaForEachValidParticle(
        WarpX::GetInstance().GetPartContainer().GetParticleContainerFromName(name),
        [&](RreaLiveParticle const& p) {
            if (p.KineticEnergyEv() >= threshold_eV) {
                local += p.weight;
            }
        });
    amrex::ParallelDescriptor::ReduceRealSum(local);
    return local;
}

// Signed vertical current moment of one kinetic species above an energy,
// M_z = q * sum_i w_i v_z,i [A*m] over K_i >= threshold_eV, with v_z = u_z /
// gamma (u is the stored proper velocity).  Recorded for the offline radio
// waveform reconstruction (architecture guide, "From Simulation to Radio, Longitudinal-Field and
// Optical Observables");
// diagnostics only -- never fed back into the physics.
amrex::Real species_current_moment_z_A_m(
    std::string const& name,
    amrex::Real charge_C,
    amrex::Real threshold_eV)
{
    if (name.empty()) {
        return amrex::Real(0.0);
    }
    amrex::Real local = amrex::Real(0.0);
    RreaForEachValidParticle(
        WarpX::GetInstance().GetPartContainer().GetParticleContainerFromName(name),
        [&](RreaLiveParticle const& p) {
            if (p.KineticEnergyEv() < threshold_eV) {
                return;
            }
            local += p.weight * p.uz / p.Gamma();
        });
    amrex::ParallelDescriptor::ReduceRealSum(local);
    return charge_C * local;
}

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
    RreaForEachValidParticle(
        WarpX::GetInstance().GetPartContainer().GetParticleContainerFromName(name),
        [&](RreaLiveParticle const& p) {
            int bin = static_cast<int>((p.z - z_lo_m) * inv_dz_bin);
            bin = amrex::min(amrex::max(bin, 0), kRreaCurrentProfileBins - 1);
            bins[static_cast<std::size_t>(bin)] +=
                charge_C * p.weight * p.uz / p.Gamma();
        });
}

}  // namespace

// Append-only CSV streams: a header that differs from the current schema
// means the engine changed (an epoch deviation).  The old stream is archived
// as <stem>_pre_<step>.csv and a fresh one started, never migrated by hand.
// Returns true when the caller must write the header (absent or archived).
bool RreaWarpXCoupling::ArchiveCsvIfHeaderChanged(
    std::string const& path, std::string const& header, int step) const
{
    std::string existing_header;
    {
        std::ifstream existing(path);
        if (!existing || !std::getline(existing, existing_header)) {
            return true;
        }
    }
    if (!existing_header.empty() && existing_header.back() == '\r') {
        existing_header.pop_back();
    }
    if (existing_header == header) {
        return false;
    }
    std::string const archived = path.substr(0, path.size() - 4)
        + "_pre_" + std::to_string(step) + ".csv";
    ToleratedRestartEpochDeviationOrAbort(
        "RREA CSV schema changed; archived " + path + " as " + archived);
    if (std::rename(path.c_str(), archived.c_str()) != 0) {
        amrex::Abort("RREA could not archive " + path);
    }
    return true;
}

void RreaWarpXCoupling::AppendReducedDiagnostics(
    std::string const& dir,
    int step,
    amrex::Real time_s) const
{
    if (!m_initialized || !m_advance || !m_events) {
        return;
    }
    auto const& fluid = m_advance->Fluid();
    auto const& geom0 = m_level.geom;
    amrex::Real const n_low_e_real =
        volume_integral_rz(fluid.LowElectronDensity(), geom0);
    amrex::Real const n_pos_real =
        volume_integral_rz(fluid.PositiveIonDensity(), geom0);
    amrex::Real const n_neg_real =
        volume_integral_rz(fluid.NegativeIonDensity(), geom0);
    amrex::Real const rho_fluid_c =
        volume_integral_rz(fluid.FluidChargeDensity(), geom0);
    auto const particle_weight_stats = species_weight_statistics(
        {m_seed_species_name, m_photon_species_name, m_positron_species_name});
    amrex::Real const n_kinetic_e_real = particle_weight_stats[0].total_weight;
    amrex::Real const n_kinetic_e_ge_1mev_real =
        electron_species_weight_above_energy(m_seed_species_name, amrex::Real(1.0e6));
    // Near-cutoff band census.  Every "low" bucket in this file is defined
    // relative to the selected transport cutoff, so weight sitting just above
    // it is invisible inside the undifferentiated kinetic bucket. The 100-keV
    // probe is near the runaway-energy scale for the profiled fields, so its
    // complement is the weight
    // that is transported but NOT runaway-capable, which is what a rise in
    // the cutoff removes first.  A probe at or below the cutoff would return
    // the species total and measure nothing; keeping the energy in the column
    // name rather than a deck knob means changing it creates a distinct column.
    amrex::Real const n_kinetic_e_ge_100kev_real =
        electron_species_weight_above_energy(m_seed_species_name, amrex::Real(1.0e5));
    amrex::Real const n_positron_ge_100kev_real =
        electron_species_weight_above_energy(m_positron_species_name, amrex::Real(1.0e5));
    amrex::Real const n_photon_real = particle_weight_stats[1].total_weight;
    amrex::Real const n_positron_real = particle_weight_stats[2].total_weight;
    amrex::Real const max_ne_low = max_field(fluid.LowElectronDensity());
    amrex::Real const max_sigma = max_field(fluid.Conductivity());
    double fluid_unlimited_outgoing_cfl = 0.0;
    double fluid_min_outflow_scale = 1.0;
    double fluid_limited_outflow_fraction = 0.0;
    double fluid_limited_electron_number_fraction = 0.0;
    if (m_advance) {
        auto const& drift = m_advance->Fluid().LastCarrierDriftDiagnostics();
        fluid_unlimited_outgoing_cfl = drift.unlimited_max_outgoing_cfl;
        fluid_min_outflow_scale =
            std::min(fluid_min_outflow_scale, drift.min_outflow_scale);
        fluid_limited_outflow_fraction = drift.limited_outflow_fraction;
        fluid_limited_electron_number_fraction =
            drift.limited_electron_number_fraction;
    }
    // One ordered column list owns the header and the row.  Rank-local
    // counters are marked and summed by one batched allreduce below.
    struct Column {
        Column(std::string n, amrex::Real v, bool local = false)
            : name(std::move(n)), value(v), rank_local(local) {}
        std::string name;
        amrex::Real value;
        bool rank_local;
    };
    auto const local = [](auto value) { return static_cast<amrex::Real>(value); };
    std::vector<Column> columns = {
        {"step", local(step)},
        {"time_s", time_s},
        {"injected_macro_count", local(m_injected_macro_count)},
        {"native_seed_particle_count", local(m_native_seed_particle_count)},
        {"injected_physical_weight", m_injected_physical_weight},
        {"next_seed_event", local(m_next_seed_event)},
        {"fluid_unlimited_outgoing_cfl", fluid_unlimited_outgoing_cfl},
        {"fluid_min_outflow_scale", fluid_min_outflow_scale},
        {"fluid_limited_outflow_fraction", fluid_limited_outflow_fraction},
        {"fluid_limited_electron_number_fraction",
         fluid_limited_electron_number_fraction},
        {"kinetic_secondary_electron_count",
         local(m_kinetic_secondary_electron_count), true},
        {"kinetic_secondary_weight", m_kinetic_secondary_weight, true},
        {"photon_created_count", local(m_photon_created_count), true},
        {"photon_created_weight", m_photon_created_weight, true},
        {"photon_interaction_count", local(m_ledger.photon_interaction_count), true},
        {"photon_interaction_weight", m_ledger.photon_interaction_weight, true},
        {"positron_created_count", local(m_positron_created_count), true},
        {"positron_created_weight", m_positron_created_weight, true},
        {"compton_interaction_count", local(m_ledger.compton_interaction_count), true},
        {"compton_interaction_weight", m_ledger.compton_interaction_weight, true},
        {"photoelectric_interaction_count",
         local(m_ledger.photoelectric_interaction_count), true},
        {"photoelectric_interaction_weight",
         m_ledger.photoelectric_interaction_weight, true},
        {"pair_production_count", local(m_ledger.pair_production_count), true},
        {"pair_production_weight", m_ledger.pair_production_weight, true},
        {"pair_nuclear_count", local(m_ledger.pair_nuclear_count), true},
        {"pair_nuclear_weight", m_ledger.pair_nuclear_weight, true},
        {"pair_triplet_count", local(m_ledger.pair_triplet_count), true},
        {"pair_triplet_weight", m_ledger.pair_triplet_weight, true},
        {"pair_recoil_electron_energy_eV", m_ledger.pair_recoil_electron_energy_eV, true},
        {"pair_local_deposit_energy_eV", m_ledger.pair_local_deposit_energy_eV, true},
        {"photon_seeded_electron_weight", m_ledger.photon_seeded_electron_weight, true},
        {"photon_seeded_positron_weight", m_ledger.photon_seeded_positron_weight, true},
        {"photon_absorbed_energy_eV", m_ledger.photon_absorbed_energy_eV, true},
        {"positron_transport_energy_loss_eV",
         m_ledger.positron_transport_energy_loss_eV, true},
        {"positron_thermalized_count", local(m_ledger.positron_thermalized_count), true},
        {"transport_ionization_weight", m_ledger.transport_ionization_weight, true},
        {"transport_low_secondary_weight", m_ledger.transport_low_secondary_weight, true},
        {"transport_kinetic_secondary_weight",
         m_ledger.transport_kinetic_secondary_weight, true},
        {"transport_energy_loss_eV", m_ledger.transport_energy_loss_eV, true},
        {"N_low_e_real", n_low_e_real},
        {"N_pos_real", n_pos_real},
        {"N_neg_real", n_neg_real},
        {"N_kinetic_e_real", n_kinetic_e_real},
        {"N_kinetic_e_ge_1MeV_real", n_kinetic_e_ge_1mev_real},
        {"N_photon_real", n_photon_real},
        {"N_positron_real", n_positron_real},
        {"rho_fluid_C", rho_fluid_c},
        {"max_ne_low", max_ne_low},
        {"max_sigma", max_sigma}};
    columns.reserve(columns.size() + 128);
    // Global vertical current moments [A*m] for offline radio-waveform
    // reconstruction.  The fluid moment is the step-averaged fluid face
    // current Maxwell received (drift and diffusion of every carrier), the
    // current that closes charge continuity with the field solve; the
    // sigma|Ez|-weighted rms extents only size its region.  The kinetic
    // moments are exact per-macro sums q*w*v_z over every energy, so the
    // >=1 MeV column directly validates the offline -e*N*<beta_z>*c
    // approximation.  Diagnostics only; nothing feeds back into the physics.
    amrex::Real const current_profile_z_lo = geom0.ProbLo(1);
    amrex::Real const current_profile_z_hi = geom0.ProbHi(1);
    std::vector<amrex::Real> current_profile_fluid =
        m_advance->FluidCurrentMomentProfile(kRreaCurrentProfileBins);
    std::vector<amrex::Real> current_profile_kinetic_e(kRreaCurrentProfileBins, amrex::Real(0.0));
    std::vector<amrex::Real> current_profile_positron(kRreaCurrentProfileBins, amrex::Real(0.0));
    {
        static constexpr amrex::Real elementary_charge_C = amrex::Real(rrea::qe);
        auto const total = [](std::vector<amrex::Real> const& bins) {
            return std::accumulate(bins.begin(), bins.end(), amrex::Real(0.0));
        };
        auto const global_ohmic = ohmic_discharge_metrics_rz(
            *m_level.efield_z,
            fluid.Conductivity(),
            geom0,
            geom0.ProbLo(1),
            geom0.ProbHi(1),
            std::numeric_limits<amrex::Real>::max());
        columns.emplace_back("global_jz_fluid_A_m", total(current_profile_fluid));
        // Pocket captures also record the electrons' share (ions are the rest);
        // older captures keep their schema, so their restarts still append.
        if (!m_advance_config.field_initializer.charge_pockets.empty()) {
            columns.emplace_back("global_jz_fluid_electron_A_m", total(
                m_advance->FluidCurrentMomentProfile(kRreaCurrentProfileBins, true)));
        }
        columns.emplace_back(
            "fluid_current_rms_r_m", global_ohmic.fluid_current_rms_r_m);
        columns.emplace_back(
            "fluid_current_rms_z_m", global_ohmic.fluid_current_rms_z_m);
        // Rank-local z-binned kinetic moments, one batched allreduce; each
        // global kinetic moment is the sum of its bins.
        amrex::Real const inv_dz_bin =
            static_cast<amrex::Real>(kRreaCurrentProfileBins)
            / (current_profile_z_hi - current_profile_z_lo);
        species_current_profile_z(
            m_seed_species_name, -elementary_charge_C,
            current_profile_z_lo, inv_dz_bin, current_profile_kinetic_e);
        species_current_profile_z(
            m_positron_species_name, elementary_charge_C,
            current_profile_z_lo, inv_dz_bin, current_profile_positron);
        std::vector<amrex::Real> kinetic_bins = current_profile_kinetic_e;
        kinetic_bins.insert(kinetic_bins.end(),
                            current_profile_positron.begin(),
                            current_profile_positron.end());
        global_vector_sum(kinetic_bins);
        std::copy(kinetic_bins.begin(),
                  kinetic_bins.begin() + kRreaCurrentProfileBins,
                  current_profile_kinetic_e.begin());
        std::copy(kinetic_bins.begin() + kRreaCurrentProfileBins,
                  kinetic_bins.end(),
                  current_profile_positron.begin());
        columns.emplace_back(
            "global_jz_kinetic_e_A_m", total(current_profile_kinetic_e));
        columns.emplace_back(
            "global_jz_kinetic_e_ge_1MeV_A_m",
            species_current_moment_z_A_m(
                m_seed_species_name, -elementary_charge_C, amrex::Real(1.0e6)));
        columns.emplace_back(
            "global_jz_positron_A_m", total(current_profile_positron));
    }
    amrex::Real const photon_alive_energy_eV = photon_species_energy(m_photon_species_name);
    std::vector<amrex::Real> photon_ledger_flows = {
        m_ledger.photon_escaped_energy_eV,
        m_ledger.photon_to_charged_energy_eV,
        m_ledger.photon_local_deposit_energy_eV,
        m_ledger.total_brems_photon_energy_eV,
        m_positron_annihilation_photon_energy_eV};
    global_vector_sum(photon_ledger_flows);
    amrex::Real const global_total_brems_photon_energy_eV = photon_ledger_flows[3];
    amrex::Real const global_positron_annihilation_photon_energy_eV =
        photon_ledger_flows[4];
    RreaPhotonLedgerFlows const photon_ledger{
        m_initial_photon_alive_energy_eV,
        global_total_brems_photon_energy_eV,
        global_positron_annihilation_photon_energy_eV,
        photon_alive_energy_eV,
        photon_ledger_flows[0],
        photon_ledger_flows[1],
        photon_ledger_flows[2]};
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
                << "RREA photon transport ledger failed "
                << "the collective relative-residual gate at step=" << step
                << ", time_s=" << time_s
                << ": relative_residual=" << photon_ledger_relative_residual
                << ", limit=" << kPhotonLedgerRelativeResidualMax
                << ", residual_eV=" << photon_ledger_residual_eV
                << ", source_throughput_eV=" << photon_ledger_left_eV
                << ", sink_throughput_eV=" << photon_ledger_right_eV
                << ", initial_alive_eV=" << m_initial_photon_alive_energy_eV
                << ", brems_created_eV=" << global_total_brems_photon_energy_eV
                << ", annihilation_created_eV="
                << global_positron_annihilation_photon_energy_eV
                << ", alive_eV=" << photon_alive_energy_eV
                << ", escaped_eV=" << photon_ledger_flows[0]
                << ", to_charged_eV=" << photon_ledger_flows[1]
                << ", local_deposit_eV=" << photon_ledger_flows[2];
        amrex::Abort(message.str());
    }
    columns.emplace_back(
        "photon_continuous_soft_brems_energy_eV",
        m_ledger.photon_continuous_soft_brems_energy_eV, true);
    if (m_advance_config.electron_closure != nullptr
        && m_advance_config.electron_closure->Loaded()) {
        // Whole-domain maximum E/N over the en_table evaluations the step
        // consumed (see RreaAmrexAdvanceDiagnostics); the optical emission
        // chain reads it.  Above-range or invalid states abort.
        auto const& advance_diag = m_advance->LastDiagnostics();
        columns.emplace_back(
            "closure_realized_max_en_td",
            advance_diag.closure_evaluated
                ? static_cast<amrex::Real>(advance_diag.closure_max_en_td)
                : std::numeric_limits<amrex::Real>::quiet_NaN());
    }

    if (m_population_ceiling_policy == "adaptive_resample_v1") {
        // adaptive_resample_v1 population-control ledger (global cumulative).
        // "killed" records every negative weight increment (including partial
        // reductions), while "boost" records every positive increment, over the
        // three species.  The null-space move balances their total to round-off
        // in each realization.
        columns.insert(columns.end(), {
            {"resample_killed_weight", m_resample_killed_weight, true},
            {"resample_boost_weight", m_resample_boost_weight, true},
            {"resample_split_weight", m_resample_split_weight, true},
            {"resample_killed_energy_eV", m_resample_killed_energy_eV, true},
            {"resample_boost_energy_eV", m_resample_boost_energy_eV, true},
            {"resample_killed_count", local(m_resample_killed_count), true},
            {"resample_split_count", local(m_resample_split_count), true}});
        columns.emplace_back(
            "resample_thin_rounds",
            static_cast<amrex::Real>(m_resample_thin_rounds));
        static constexpr std::array<char const*, 3> controlled = {
            "electron", "positron", "photon"};
        for (std::size_t i = 0; i < controlled.size(); ++i) {
            std::string const prefix = std::string("resample_") + controlled[i];
            columns.emplace_back(prefix + "_exact_capacity",
                static_cast<amrex::Real>(m_resample_exact_capacity[i]));
            columns.emplace_back(prefix + "_geometric_floor",
                static_cast<amrex::Real>(m_resample_geometric_floor[i]));
        }
    }
    static constexpr std::array<char const*, 3> particle_labels = {
        "kinetic_e", "photon", "positron"};
    for (std::size_t i = 0; i < particle_weight_stats.size(); ++i) {
        columns.emplace_back(
            std::string(particle_labels[i]) + "_macro_count",
            local(particle_weight_stats[i].macro_count));
        columns.emplace_back(
            std::string(particle_labels[i]) + "_N_eff",
            particle_weight_stats[i].EffectiveSampleSize());
        columns.emplace_back(
            std::string(particle_labels[i]) + "_max_weight",
            particle_weight_stats[i].max_weight);
    }
    columns.insert(columns.end(), {
        {"ion_pair_source_weight_cumulative", m_ion_pair_source_weight, true},
        {"ion_pair_source_z_weighted_m_cumulative", m_ion_pair_source_z_weighted_m, true},
        {"hard_moller_event_count", local(m_ledger.hard_moller_event_count), true},
        {"electron_brems_photon_count", local(m_ledger.electron_brems_photon_count), true},
        {"N_kinetic_e_ge_100keV_real", n_kinetic_e_ge_100kev_real},
        {"N_positron_ge_100keV_real", n_positron_ge_100kev_real},
        {"photon_seeded_kinetic_electron_weight",
         m_ledger.photon_seeded_kinetic_electron_weight, true},
        {"photon_seeded_low_electron_weight",
         m_ledger.photon_seeded_low_electron_weight, true},
        {"photon_seeded_kinetic_positron_weight",
         m_ledger.photon_seeded_kinetic_positron_weight, true},
        {"photon_seeded_below_cutoff_positron_weight",
         m_ledger.photon_seeded_below_cutoff_positron_weight, true},
        {"positron_bhabha_event_count", local(m_ledger.positron_bhabha_event_count), true},
        {"positron_brems_event_count", local(m_ledger.positron_brems_event_count), true},
        {"positron_annihilation_count", local(m_positron_annihilation_count), true},
        {"positron_annihilation_at_rest_count",
         local(m_positron_annihilation_at_rest_count), true},
        {"positron_annihilation_in_flight_count",
         local(m_positron_annihilation_in_flight_count), true}});
    // Net-chord current diagnostic, using values from this step's transport
    // (the scratch is rearmed every step).  The channel sums are the signed
    // charge (units e) that entered or left the kinetic population, made
    // visible rather than silently absorbed.  The segment-vs-endpoint
    // continuity identity is owned by rrea_segment_deposition_smoke and, in
    // the run, by the engine's material-continuity gate.
    {
        std::vector<amrex::Real> netchord_sums = {
            static_cast<amrex::Real>(m_netchord_segment_count),
            m_netchord_z_displacement_e_m,
            m_netchord_created_charge_e,
            m_netchord_escaped_charge_e,
            m_netchord_demoted_charge_e,
            m_netchord_annihilated_charge_e};
        global_vector_sum(netchord_sums);
        static constexpr amrex::Real qe_C = amrex::Real(rrea::qe);
        columns.emplace_back("netchord_segment_count", netchord_sums[0]);
        columns.emplace_back(
            "netchord_jz_moment_A_m",
            m_netchord_dt_s > amrex::Real(0.0)
                ? qe_C * netchord_sums[1] / m_netchord_dt_s
                : amrex::Real(0.0));
        columns.emplace_back(
            "netchord_created_charge_e", netchord_sums[2]);
        columns.emplace_back(
            "netchord_escaped_charge_e", netchord_sums[3]);
        columns.emplace_back(
            "netchord_demoted_charge_e", netchord_sums[4]);
        columns.emplace_back(
            "netchord_annihilated_charge_e", netchord_sums[5]);
    }
    // Maxwell TM columns: the eps0-Gauss monitor (current-free seed-injection
    // baseline), the peak Btheta available to near-to-far analysis, the
    // scattered field energy, and the physical total-field energy change
    // relative to the ambient (which includes the ambient/scattered cross
    // term).
    {
        auto const& advance_diag = m_advance->LastDiagnostics();
        columns.emplace_back(
            "em_gauss_residual_rel",
            static_cast<amrex::Real>(
                advance_diag.maxwell_gauss_residual_normalized));
        columns.emplace_back(
            "em_charge_continuity_max_rel",
            static_cast<amrex::Real>(
                advance_diag.maxwell_charge_continuity_max_relative));
        columns.emplace_back(
            "em_charge_continuity_max_abs_e_per_cell",
            static_cast<amrex::Real>(
                advance_diag.maxwell_charge_continuity_max_abs_e_per_cell));
        columns.emplace_back(
            "em_charge_continuity_signed_accum_e",
            static_cast<amrex::Real>(
                advance_diag.maxwell_charge_continuity_signed_accum_e));
        columns.emplace_back(
            "em_btheta_max_T",
            static_cast<amrex::Real>(advance_diag.maxwell_btheta_max_t));
        columns.emplace_back(
            "em_max_dt_sigma_face_over_eps0",
            static_cast<amrex::Real>(
                advance_diag.maxwell_max_dt_sigma_face_over_eps0));
        columns.emplace_back(
            "fluid_explicit_diffusion_number",
            static_cast<amrex::Real>(
                advance_diag.fluid_max_explicit_diffusion_number));
        columns.emplace_back(
            "material_substeps",
            static_cast<amrex::Real>(advance_diag.material_substeps));
        columns.emplace_back(
            "fluid_max_reaction_number",
            static_cast<amrex::Real>(
                advance_diag.fluid_max_reaction_number));
        columns.emplace_back(
            "em_scattered_energy_J",
            static_cast<amrex::Real>(
                advance_diag.maxwell_scattered_energy_j));
        columns.emplace_back(
            "em_energy_change_from_ambient_J",
            static_cast<amrex::Real>(
                advance_diag.maxwell_energy_change_from_ambient_j));
        columns.emplace_back(
            "em_joule_work_J",
            static_cast<amrex::Real>(advance_diag.maxwell_joule_work_j));
        columns.emplace_back(
            "em_poynting_out_J",
            static_cast<amrex::Real>(advance_diag.maxwell_poynting_out_j));
        columns.emplace_back(
            "em_energy_balance_residual_J",
            static_cast<amrex::Real>(
                advance_diag.maxwell_energy_balance_residual_j));
        columns.emplace_back(
            "maxwell_jz_moment_A_m",
            static_cast<amrex::Real>(advance_diag.maxwell_jz_moment_a_m));
        columns.emplace_back(
            "ambient_charge_scale",
            static_cast<amrex::Real>(m_advance->AmbientScale()));
    }
    {
        std::vector<amrex::Real> sums;
        for (auto const& column : columns) {
            if (column.rank_local) {
                sums.push_back(column.value);
            }
        }
        global_vector_sum(sums);
        std::size_t next = 0;
        for (auto& column : columns) {
            if (column.rank_local) {
                column.value = sums[next++];
            }
        }
    }

    if (!amrex::ParallelDescriptor::IOProcessor()) {
        return;
    }
    std::string const path = join_path(dir, "rrea_reduced.csv");
    std::set<std::string> reduced_column_names;
    std::string full_header;
    for (auto const& metric : columns) {
        if (metric.name.empty()
            || !reduced_column_names.insert(metric.name).second) {
            amrex::Abort(
                "RREA reduced-diagnostic header contains an empty or duplicate column: "
                + metric.name);
        }
        full_header += (full_header.empty() ? "" : ",") + metric.name;
    }
    bool const write_header = ArchiveCsvIfHeaderChanged(path, full_header, step);
    std::ofstream output(path, std::ios::app);
    if (!output) {
        amrex::FileOpenFailed(path);
    }
    if (write_header) {
        output << full_header << "\n";
    }
    output << std::setprecision(17);
    for (std::size_t c = 0; c < columns.size(); ++c) {
        output << (c == 0 ? "" : ",") << columns[c].value;
    }
    output << "\n";

    // dM/dz side-car next to the reduced CSV
    // (NOT reduced-CSV columns: 3x128 bins do not belong in the flat row and
    // its fail-closed header).  Same restart semantics: append + exact
    // header match, re-verified on every append so a file replaced mid-run
    // is caught too.
    if (!current_profile_fluid.empty() && !m_video_diag_output_dir.empty()) {
        std::string const profile_path =
            join_path(m_video_diag_output_dir, "current_profile.csv");
        // fluid_face_overlap = 1: MaxwellJzMomentProfile shares each Ez face
        // between slabs by overlap, so every fluid bin is an exact slab.
        // Streams without the column gave whole faces to bin j*nbins/nz.
        std::string profile_header =
            "step,time_s,z_lo_m,z_hi_m,nbins,fluid_face_overlap";
        for (char const* prefix :
             {"jz_fluid_A_m_b", "jz_kinetic_e_A_m_b", "jz_positron_A_m_b"}) {
            for (int b = 0; b < kRreaCurrentProfileBins; ++b) {
                profile_header += ",";
                profile_header += prefix;
                profile_header += std::to_string(b);
            }
        }
        // IOProcessor-only region (guard above): the collective mkdir would
        // deadlock here.  Rank-local creation is safe and idempotent.
        if (!amrex::UtilCreateDirectory(m_video_diag_output_dir, 0755)) {
            amrex::CreateDirectoryFailed(m_video_diag_output_dir);
        }
        // Archive before opening: a rename under an open stream would send
        // the new header and row into the archived file.
        bool const write_profile_header =
            ArchiveCsvIfHeaderChanged(profile_path, profile_header, step);
        std::ofstream profile(profile_path, std::ios::app);
        if (!profile) {
            amrex::FileOpenFailed(profile_path);
        }
        if (write_profile_header) {
            profile << profile_header << "\n";
        }
        profile << std::setprecision(17)
                << step << "," << time_s << ","
                << current_profile_z_lo << "," << current_profile_z_hi << ","
                << kRreaCurrentProfileBins << ",1";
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
    AppendReducedDiagnostics(dir, step, time_s);
}

}  // namespace rrea::warpx
