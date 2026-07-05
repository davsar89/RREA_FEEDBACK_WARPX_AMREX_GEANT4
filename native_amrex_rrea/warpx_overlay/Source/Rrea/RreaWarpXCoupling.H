#ifndef WARPX_RREA_WARPX_COUPLING_H
#define WARPX_RREA_WARPX_COUPLING_H

#include "RreaAirInteraction.H"

#include "rrea/RreaAmrexAdvance.H"
#include "rrea/RreaAltitudeProfile.H"
#include "rrea/RreaEventAccumulator.H"
#include "rrea/RreaInteractionTables.H"
#include "rrea/RreaSeedSchedule.H"

#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>
#include <AMReX_Vector.H>

#include <cstdint>
#include <cstddef>
#include <array>
#include <limits>
#include <memory>
#include <string>
#include <vector>

class WarpX;

namespace rrea::warpx {

struct RreaFieldSample {
    amrex::Real er_v_per_m = amrex::Real(0.0);
    amrex::Real ez_v_per_m = amrex::Real(0.0);
};

struct RreaVideoFrameRequest {
    int capture_index = 0;
    int step = 0;
    amrex::Real target_time_s = amrex::Real(0.0);
};

class RreaWarpXCoupling {
public:
    static RreaWarpXCoupling& GetInstance();

    bool Enabled() const noexcept;
    bool ReplacesWarpXPoisson() const noexcept;

    void InitFromWarpX(WarpX& warpx);

    void InjectScheduledSeeds(
        WarpX& warpx,
        int step,
        amrex::Real time_s,
        amrex::Real dt_s);

    void ResetEventSources(int lev);

    void AccumulateIonizationEvent(
        int lev,
        amrex::Real r_m,
        amrex::Real z_m,
        amrex::Real event_weight,
        amrex::Real secondary_energy_eV,
        amrex::Real energy_loss_eV);
    void AccumulatePositiveIonSourceOnly(
        int lev,
        amrex::Real r_m,
        amrex::Real z_m,
        amrex::Real ion_weight,
        amrex::Real energy_loss_eV);
    void AccumulateLowEnergyElectron(
        int lev,
        amrex::Real r_m,
        amrex::Real z_m,
        amrex::Real electron_weight,
        amrex::Real energy_loss_eV);

    void CreateKineticElectron(
        WarpX& warpx,
        amrex::Real x_m,
        amrex::Real y_m,
        amrex::Real z_m,
        amrex::Real ux,
        amrex::Real uy,
        amrex::Real uz,
        amrex::Real weight,
        amrex::Real kinetic_energy_eV);

    void CreateLocalKineticElectrons(
        WarpX& warpx,
        std::vector<amrex::Real> const& x_m,
        std::vector<amrex::Real> const& y_m,
        std::vector<amrex::Real> const& z_m,
        std::vector<amrex::Real> const& ux,
        std::vector<amrex::Real> const& uy,
        std::vector<amrex::Real> const& uz,
        std::vector<amrex::Real> const& weight,
        std::vector<amrex::Real> const& kinetic_energy_eV,
        int step = 0);

    void CreateLocalKineticPositrons(
        WarpX& warpx,
        std::vector<amrex::Real> const& x_m,
        std::vector<amrex::Real> const& y_m,
        std::vector<amrex::Real> const& z_m,
        std::vector<amrex::Real> const& ux,
        std::vector<amrex::Real> const& uy,
        std::vector<amrex::Real> const& uz,
        std::vector<amrex::Real> const& weight,
        std::vector<amrex::Real> const& kinetic_energy_eV,
        int step = 0);

    void CreatePhoton(
        WarpX& warpx,
        amrex::Real x_m,
        amrex::Real y_m,
        amrex::Real z_m,
        amrex::Real ux,
        amrex::Real uy,
        amrex::Real uz,
        amrex::Real weight,
        amrex::Real photon_energy_eV);

    void CreateLocalPhotons(
        WarpX& warpx,
        std::vector<amrex::Real> const& x_m,
        std::vector<amrex::Real> const& y_m,
        std::vector<amrex::Real> const& z_m,
        std::vector<amrex::Real> const& ux,
        std::vector<amrex::Real> const& uy,
        std::vector<amrex::Real> const& uz,
        std::vector<amrex::Real> const& weight,
        std::vector<amrex::Real> const& photon_energy_eV,
        int step);

    void RecordTransportIonization(
        amrex::Real event_weight,
        amrex::Real energy_loss_eV,
        bool low_energy_secondary,
        bool kinetic_secondary);
    void RecordContinuousLossPartition(
        amrex::Real event_weight,
        amrex::Real parent_drag_loss_eV,
        amrex::Real ion_pair_source_loss_eV,
        amrex::Real explicit_hard_moller_loss_eV);
    void RecordHardMollerExpectation(amrex::Real expected_event_weight);
    void RecordHardMollerEvent(
        amrex::Real event_weight,
        amrex::Real secondary_energy_eV);
    void RecordPhotonInteraction(amrex::Real event_weight, amrex::Real photon_energy_eV);
    void RecordBremsPhoton(amrex::Real event_weight, amrex::Real photon_energy_eV);
    void RecordComptonInteraction(
        amrex::Real event_weight,
        amrex::Real photon_energy_eV,
        amrex::Real recoil_energy_eV);
    void RecordPhotoelectricInteraction(
        amrex::Real event_weight,
        amrex::Real photon_energy_eV,
        amrex::Real electron_energy_eV);
    void RecordPairProduction(
        amrex::Real event_weight,
        amrex::Real photon_energy_eV,
        amrex::Real electron_energy_eV,
        amrex::Real positron_energy_eV,
        amrex::Real recoil_electron_energy_eV = amrex::Real(0.0),
        amrex::Real local_deposit_energy_eV = amrex::Real(0.0),
        bool triplet_channel = false);
    void RecordPositronTransport(
        amrex::Real event_weight,
        amrex::Real energy_loss_eV,
        bool thermalized);
    void RecordPositronBhabhaEvent(
        amrex::Real event_weight,
        amrex::Real secondary_electron_energy_eV,
        bool kinetic_secondary);
    void RecordPositronBremsPhoton(
        amrex::Real event_weight,
        amrex::Real photon_energy_eV);
    void RecordPositronAnnihilation(
        amrex::Real event_weight,
        amrex::Real local_deposit_energy_eV,
        amrex::Real photon1_energy_eV,
        amrex::Real photon2_energy_eV,
        bool at_rest_or_below_cutoff);
    void RecordTransportGuardMetrics(
        amrex::Real hard_moller_tau,
        amrex::Real brems_tau,
        amrex::Real photon_tau,
        amrex::Real positron_tau,
        std::uint64_t subcycles,
        amrex::Real electron_energy_eV,
        amrex::Real photon_energy_eV,
        amrex::Real positron_energy_eV,
        amrex::Real table_energy_guard_fraction,
        bool optical_depth_violation,
        bool strict_abort);

    amrex::Real LowEnergyCutoffEv() const noexcept;
    amrex::Real HardMollerSecondaryThresholdEv() const noexcept
    {
        return m_hard_moller_secondary_threshold_eV;
    }
    amrex::Real PhotonCutoffEv() const noexcept { return m_photon_cutoff_eV; }
    amrex::Real InjectedPhysicalWeight() const noexcept;
    amrex::Real KineticSecondaryWeight() const noexcept;
    amrex::Real PhotonCreatedWeight() const noexcept;
    RreaInteractionTables const& InteractionTables() const noexcept;
    std::string const& ElectronSpeciesName() const noexcept { return m_seed_species_name; }
    std::string const& PhotonSpeciesName() const noexcept { return m_photon_species_name; }
    std::string const& PositronSpeciesName() const noexcept { return m_positron_species_name; }
    std::uint64_t RngSeed() const noexcept { return m_rng_seed; }
    amrex::Real TransportDensityRatio() const noexcept { return m_transport_density_ratio; }
    amrex::Real TransportDensityRatioAtZ(amrex::Real z_m) const;
    amrex::Real ProfileAltitudeMslAtZ(amrex::Real z_m) const noexcept;
    RreaFieldSample GatherFieldRZ(
        int lev,
        amrex::Real r_m,
        amrex::Real z_m) const;
    void RefreshNativeParticleCounts(WarpX& warpx);

    bool BeforeFieldSolve(
        WarpX& warpx,
        amrex::Real dt_s,
        int step,
        amrex::Real time_s);

    void WriteDiagnostics(
        std::string const& dir,
        int step,
        amrex::Real time_s);
    void WriteCheckpoint(std::string const& dir);
    void ReadCheckpoint(std::string const& dir);

private:
    RreaWarpXCoupling() = default;

    void ReadParameters();
    void BuildBindings(WarpX& warpx);
    void RefreshDensityRatioFields();
    void LoadSeedSchedule();
    void LoadInteractionTables();
    void LoadPendingCheckpointIfAny();
    void CopyWarpXFieldsToAdapters();
    void CopyAdaptersToWarpXFields();
    void BuildPicCurrentDivergenceFallback(amrex::Real dt_s);
    void ApplyDebugUniformLowEnergyDensity();
    void ApplyCloudCurrentClosure(amrex::Real dt_s);
    void ComputeCloudCurrentClosureTarget(amrex::Real dt_s);
    void RecordCloudCurrentClosureDiagnostics();
    void AuditLevelLayouts(int lev) const;
    bool AllRhoPicOldInitialized() const;
    void TraceMPI(
        char const* stage,
        int lev,
        int step,
        amrex::Real time_s) const;
    void DebugBarrierTrace(
        char const* stage,
        int lev,
        int step,
        amrex::Real time_s) const;
    void ValidateMPIConsensus(char const* name, int local_value) const;
    void WriteMeshFields(std::string const& dir) const;
    void ReadMeshFields(std::string const& dir);
    void WriteMetadata(std::string const& dir) const;
    void ReadMetadata(std::string const& dir);
    void AppendReducedDiagnostics(
        std::string const& dir,
        int step,
        amrex::Real time_s) const;
    void LoadVideoFrameSchedule();
    void MaybeWriteVideoFrame(
        WarpX& warpx,
        int step,
        amrex::Real time_s);
    void MaybeWriteFluidContinuationExport(
        int step,
        amrex::Real time_s);

    bool m_parameters_read = false;
    bool m_initialized = false;
    bool m_enabled = false;
    bool m_replace_warpx_poisson = false;
    bool m_use_weight_windows = true;
    bool m_use_div_j_fallback = true;
    bool m_force_field_adapters = false;
    bool m_debug_mpi_trace = false;
    bool m_debug_disable_transport = false;
    bool m_debug_disable_diagnostics = false;
    bool m_debug_skip_poisson_solve = false;
    bool m_debug_disable_field_copyback = false;
    bool m_debug_disable_checkpoint = false;
    bool m_cloud_current_closure = false;
    std::string m_cloud_current_closure_mode = "smooth_weighted";
    amrex::Real m_cloud_current_radius_m = amrex::Real(42.0);
    amrex::Real m_cloud_current_z_min_m = amrex::Real(0.0);
    amrex::Real m_cloud_current_z_max_m = amrex::Real(400.0);
    int m_cloud_current_smooth_passes = 3;
    amrex::Real m_cloud_current_min_carrier_volume_fraction = amrex::Real(1.0e-4);
    amrex::Real m_profile_active_z_min_m = std::numeric_limits<amrex::Real>::quiet_NaN();
    amrex::Real m_profile_active_z_max_m = std::numeric_limits<amrex::Real>::quiet_NaN();
    amrex::Real m_profile_injection_z_min_m = std::numeric_limits<amrex::Real>::quiet_NaN();
    amrex::Real m_profile_injection_z_max_m = std::numeric_limits<amrex::Real>::quiet_NaN();
    amrex::Real m_cloud_charging_current_density_A_m2 = amrex::Real(0.0);
    amrex::Real m_debug_uniform_ne_low_m3 = amrex::Real(0.0);
    amrex::Real m_debug_uniform_ne_radius_m = amrex::Real(42.0);
    amrex::Real m_debug_uniform_ne_z_min_m = amrex::Real(0.0);
    amrex::Real m_debug_uniform_ne_z_max_m = amrex::Real(400.0);
    bool m_debug_uniform_ne_apply_once = false;
    bool m_debug_uniform_ne_applied = false;
    amrex::Real m_low_energy_cutoff_eV = amrex::Real(1000.0);
    amrex::Real m_hard_moller_secondary_threshold_eV = amrex::Real(100000.0);
    bool m_hard_moller_secondary_threshold_input_set = false;
    amrex::Real m_photon_cutoff_eV = amrex::Real(1000.0);
    int m_diag_interval = 0;
    // mesh_diag_interval_split (2026-07-05): the per-step rrea_diag mesh trees
    // write one file per box per field (~450 files/tree at production layout);
    // at diag_interval=50 a 200k-step video run creates ~2M inodes and hit the
    // OLIVIA project file-count quota (job 1483479).  -1 = follow
    // diag_interval (default, unchanged behavior); 0 = never write mesh trees
    // (reduced CSV still appended every diag_interval); N > 0 = write mesh
    // trees every N steps.
    int m_mesh_diag_interval = -1;
    bool m_video_diag_enable = false;
    bool m_fluid_continuation_export_enable = false;
    bool m_fluid_continuation_export_written = false;
    int m_video_diag_nr = 240;
    int m_video_diag_nz = 700;
    amrex::Real m_video_diag_r_min_m = -std::numeric_limits<amrex::Real>::infinity();
    amrex::Real m_video_diag_r_max_m = std::numeric_limits<amrex::Real>::infinity();
    amrex::Real m_video_diag_z_min_m = -std::numeric_limits<amrex::Real>::infinity();
    amrex::Real m_video_diag_z_max_m = std::numeric_limits<amrex::Real>::infinity();
    amrex::Real m_video_diag_energy_threshold_eV = amrex::Real(1.0e6);
    amrex::Real m_fluid_continuation_export_time_s = amrex::Real(0.0);
    std::string m_ion_mobility_model = "absolute";
    amrex::Real m_positive_ion_reduced_mobility_stp_m2_per_vs = amrex::Real(1.4e-4);
    amrex::Real m_negative_ion_reduced_mobility_stp_m2_per_vs = amrex::Real(1.9e-4);
    amrex::Real m_ion_mobility_density_ratio_floor = amrex::Real(0.05);
    std::string m_case_id;
    std::string m_seed_schedule_path;
    std::string m_seed_species_name = "rrea_electrons";
    std::string m_photon_species_name = "rrea_photons";
    std::string m_positron_species_name = "rrea_positrons";
    std::string m_interaction_table_manifest_path;
    std::string m_output_dir = "rrea_output";
    std::string m_video_diag_output_dir;
    std::string m_video_diag_frame_schedule_path;
    std::string m_fluid_continuation_export_dir;
    std::string m_debug_mpi_trace_dir;
    std::string m_pending_checkpoint_dir;
    bool m_schedule_loaded = false;
    bool m_interaction_tables_loaded = false;
    RreaSeedSchedule m_seed_schedule;
    RreaInteractionTables m_interaction_tables;
    std::size_t m_next_seed_event = 0;
    std::uint64_t m_injected_macro_count = 0;
    std::uint64_t m_native_seed_particle_count = 0;
    amrex::Real m_injected_physical_weight = amrex::Real(0.0);
    std::uint64_t m_kinetic_secondary_electron_count = 0;
    std::uint64_t m_photon_created_count = 0;
    std::uint64_t m_photon_interaction_count = 0;
    std::uint64_t m_electron_brems_photon_count = 0;
    std::uint64_t m_total_brems_photon_count = 0;
    amrex::Real m_kinetic_secondary_weight = amrex::Real(0.0);
    amrex::Real m_photon_created_weight = amrex::Real(0.0);
    // photon_transport_fix_2026_07/photon_macro_roulette diagnostics: weight-
    // conserving Russian roulette applied when rrea.max_photon_macros > 0.
    // created_weight already records the boosted survivor weight actually added;
    // these track what the roulette killed and the survivor weight boost so the
    // ledger closes (uncapped_created ~= created + killed - boost in expectation).
    std::uint64_t m_photon_roulette_killed_count = 0;
    amrex::Real m_photon_roulette_killed_weight = amrex::Real(0.0);
    amrex::Real m_photon_roulette_boost_weight = amrex::Real(0.0);
    // electron_positron_macro_cap (EM/fluid review 2026-07): same
    // weight-conserving roulette as photons, applied to the batched kinetic
    // secondary spawns when rrea.max_electron_macros / max_positron_macros > 0.
    std::uint64_t m_electron_roulette_killed_count = 0;
    amrex::Real m_electron_roulette_killed_weight = amrex::Real(0.0);
    amrex::Real m_electron_roulette_boost_weight = amrex::Real(0.0);
    std::uint64_t m_positron_roulette_killed_count = 0;
    amrex::Real m_positron_roulette_killed_weight = amrex::Real(0.0);
    amrex::Real m_positron_roulette_boost_weight = amrex::Real(0.0);
    amrex::Real m_photon_interaction_weight = amrex::Real(0.0);
    amrex::Real m_electron_brems_photon_weight = amrex::Real(0.0);
    amrex::Real m_electron_brems_photon_energy_eV = amrex::Real(0.0);
    amrex::Real m_total_brems_photon_weight = amrex::Real(0.0);
    amrex::Real m_total_brems_photon_energy_eV = amrex::Real(0.0);
    std::uint64_t m_positron_created_count = 0;
    amrex::Real m_positron_created_weight = amrex::Real(0.0);
    std::uint64_t m_compton_interaction_count = 0;
    std::uint64_t m_photoelectric_interaction_count = 0;
    std::uint64_t m_pair_production_count = 0;
    std::uint64_t m_pair_nuclear_count = 0;
    std::uint64_t m_pair_triplet_count = 0;
    amrex::Real m_compton_interaction_weight = amrex::Real(0.0);
    amrex::Real m_photoelectric_interaction_weight = amrex::Real(0.0);
    amrex::Real m_pair_production_weight = amrex::Real(0.0);
    amrex::Real m_pair_nuclear_weight = amrex::Real(0.0);
    amrex::Real m_pair_triplet_weight = amrex::Real(0.0);
    amrex::Real m_pair_recoil_electron_energy_eV = amrex::Real(0.0);
    amrex::Real m_pair_local_deposit_energy_eV = amrex::Real(0.0);
    amrex::Real m_photon_seeded_electron_weight = amrex::Real(0.0);
    amrex::Real m_photon_seeded_positron_weight = amrex::Real(0.0);
    amrex::Real m_photon_seeded_kinetic_electron_weight = amrex::Real(0.0);
    amrex::Real m_photon_seeded_low_electron_weight = amrex::Real(0.0);
    amrex::Real m_photon_seeded_kinetic_positron_weight = amrex::Real(0.0);
    amrex::Real m_photon_seeded_below_cutoff_positron_weight = amrex::Real(0.0);
    amrex::Real m_compton_kinetic_electron_weight = amrex::Real(0.0);
    amrex::Real m_compton_low_electron_weight = amrex::Real(0.0);
    amrex::Real m_photoelectric_kinetic_electron_weight = amrex::Real(0.0);
    amrex::Real m_photoelectric_low_electron_weight = amrex::Real(0.0);
    amrex::Real m_pair_kinetic_electron_weight = amrex::Real(0.0);
    amrex::Real m_pair_low_electron_weight = amrex::Real(0.0);
    amrex::Real m_pair_kinetic_positron_weight = amrex::Real(0.0);
    amrex::Real m_pair_below_cutoff_positron_weight = amrex::Real(0.0);
    amrex::Real m_pair_triplet_recoil_kinetic_electron_weight = amrex::Real(0.0);
    amrex::Real m_pair_triplet_recoil_low_electron_weight = amrex::Real(0.0);
    amrex::Real m_photon_absorbed_energy_eV = amrex::Real(0.0);
    amrex::Real m_positron_transport_energy_loss_eV = amrex::Real(0.0);
    std::uint64_t m_positron_thermalized_count = 0;
    std::uint64_t m_positron_bhabha_event_count = 0;
    amrex::Real m_positron_bhabha_event_weight = amrex::Real(0.0);
    amrex::Real m_positron_bhabha_secondary_energy_eV = amrex::Real(0.0);
    amrex::Real m_positron_bhabha_kinetic_secondary_weight = amrex::Real(0.0);
    std::uint64_t m_positron_brems_event_count = 0;
    amrex::Real m_positron_brems_event_weight = amrex::Real(0.0);
    amrex::Real m_positron_brems_photon_energy_eV = amrex::Real(0.0);
    std::uint64_t m_positron_annihilation_count = 0;
    std::uint64_t m_positron_annihilation_at_rest_count = 0;
    std::uint64_t m_positron_annihilation_in_flight_count = 0;
    amrex::Real m_positron_annihilation_weight = amrex::Real(0.0);
    amrex::Real m_positron_annihilation_photon_energy_eV = amrex::Real(0.0);
    amrex::Real m_positron_annihilation_local_deposit_eV = amrex::Real(0.0);
    std::uint64_t m_thinned_particle_count = 0;
    std::uint64_t m_split_particle_count = 0;
    amrex::Real m_thinning_weight_delta = amrex::Real(0.0);
    amrex::Real m_thinning_energy_delta_eV = amrex::Real(0.0);
    amrex::Real m_transport_ionization_weight = amrex::Real(0.0);
    amrex::Real m_transport_low_secondary_weight = amrex::Real(0.0);
    amrex::Real m_transport_kinetic_secondary_weight = amrex::Real(0.0);
    amrex::Real m_transport_energy_loss_eV = amrex::Real(0.0);
    std::uint64_t m_hard_moller_event_count = 0;
    amrex::Real m_hard_moller_event_weight = amrex::Real(0.0);
    amrex::Real m_direct_hard_moller_electron_weight = amrex::Real(0.0);
    amrex::Real m_hard_moller_expected_event_weight = amrex::Real(0.0);
    amrex::Real m_hard_moller_secondary_energy_weighted_sum_eV = amrex::Real(0.0);
    amrex::Real m_hard_moller_secondary_energy_weight_sum = amrex::Real(0.0);
    amrex::Real m_hard_moller_secondary_energy_max_eV = amrex::Real(0.0);
    amrex::Real m_parent_drag_loss_eV = amrex::Real(0.0);
    amrex::Real m_ion_pair_source_loss_eV = amrex::Real(0.0);
    amrex::Real m_restricted_collision_loss_eV = amrex::Real(0.0);
    amrex::Real m_explicit_hard_moller_energy_loss_eV = amrex::Real(0.0);
    amrex::Real m_transport_photon_energy_eV = amrex::Real(0.0);
    amrex::Real m_max_transport_hard_moller_tau = amrex::Real(0.0);
    amrex::Real m_max_transport_brems_tau = amrex::Real(0.0);
    amrex::Real m_max_transport_photon_tau = amrex::Real(0.0);
    amrex::Real m_max_transport_positron_tau = amrex::Real(0.0);
    std::uint64_t m_max_transport_subcycles = 0;
    std::uint64_t m_transport_optical_depth_violation_count = 0;
    std::uint64_t m_strict_transport_abort_count = 0;
    amrex::Real m_max_transport_electron_energy_eV = amrex::Real(0.0);
    amrex::Real m_max_transport_photon_energy_seen_eV = amrex::Real(0.0);
    amrex::Real m_max_transport_positron_energy_eV = amrex::Real(0.0);
    amrex::Real m_max_transport_table_energy_guard_fraction = amrex::Real(0.0);
    std::uint64_t m_rng_seed = 0;
    std::string m_rng_scheme = "counter_splitmix64_v1";
    amrex::Real m_transport_density_ratio = amrex::Real(1.0);
    bool m_transport_density_profile_enabled = false;
    amrex::Real m_profile_altitude_msl_at_z0_m = amrex::Real(9000.0);
    std::string m_initial_field_mode = "constant";
    std::string m_field_profile_path;
    std::string m_density_profile_path;
    RreaAltitudeProfile m_transport_density_profile;
    bool m_photon_feedback_input_enabled = false;
    bool m_positron_transport_input_enabled = false;
    bool m_enable_particle_thinning = false;
    long m_max_electron_macros = 0;
    long m_max_photon_macros = 0;
    long m_max_positron_macros = 0;
    amrex::Real m_min_secondary_weight = amrex::Real(0.0);
    amrex::Real m_max_secondary_weight = amrex::Real(0.0);
    bool m_preserve_weight_budget = true;
    bool m_preserve_energy_budget = true;
    std::uint64_t m_injection_hook_count = 0;
    std::uint64_t m_before_field_solve_count = 0;
    std::uint64_t m_poisson_replaced_count = 0;
    std::uint64_t m_diagnostics_write_count = 0;
    std::uint64_t m_video_frame_write_count = 0;
    std::uint64_t m_checkpoint_write_count = 0;
    std::uint64_t m_checkpoint_read_count = 0;
    std::uint64_t m_cloud_current_closure_count = 0;
    bool m_cloud_abs_e_initialized = false;
    amrex::Real m_cloud_abs_e_v_per_m = amrex::Real(0.0);
    amrex::Real m_cloud_initial_abs_e_v_per_m = amrex::Real(0.0);
    amrex::Real m_last_dt_s = amrex::Real(0.0);
    amrex::Real m_cloud_initial_active_abs_e_v_per_m = amrex::Real(0.0);
    int m_cloud_current_last_mode_code = 0;     // 0 skipped, 1 smooth_weighted
    int m_cloud_current_last_carrier_code = 0;  // 0 none, 1 sigma, 2 n_pos, 3 gaussian
    bool m_cloud_current_last_fallback_used = false;
    amrex::Real m_cloud_current_last_weight_volume_m3 = amrex::Real(0.0);
    amrex::Real m_cloud_current_last_effective_weighted_volume_m3 = amrex::Real(0.0);
    amrex::Real m_cloud_current_last_weight_min = amrex::Real(0.0);
    amrex::Real m_cloud_current_last_weight_max = amrex::Real(0.0);
    amrex::Real m_cloud_current_last_weight_mean = amrex::Real(0.0);
    amrex::Real m_cloud_current_last_active_volume_m3 = amrex::Real(0.0);
    amrex::Real m_cloud_current_last_mean_sigma_S_m = amrex::Real(0.0);
    amrex::Real m_cloud_current_last_target_mean_fraction = std::numeric_limits<amrex::Real>::quiet_NaN();
    amrex::Real m_cloud_current_last_target_apply_fraction = std::numeric_limits<amrex::Real>::quiet_NaN();
    amrex::Real m_cloud_current_last_achieved_weighted_mean_fraction = std::numeric_limits<amrex::Real>::quiet_NaN();
    amrex::Real m_cloud_current_last_achieved_unweighted_active_fraction = std::numeric_limits<amrex::Real>::quiet_NaN();
    amrex::Real m_cloud_current_last_distribution_alpha = amrex::Real(0.0);
    amrex::Real m_step_low_electron_source_weight = amrex::Real(0.0);
    amrex::Real m_step_positive_ion_source_weight = amrex::Real(0.0);
    amrex::Real m_step_direct_negative_ion_source_weight = amrex::Real(0.0);
    amrex::Real m_step_ionization_event_weight = amrex::Real(0.0);
    mutable bool m_prev_channel_diagnostics_initialized = false;
    mutable amrex::Real m_prev_channel_diagnostics_time_s = amrex::Real(0.0);
    mutable std::array<amrex::Real, 5> m_prev_channel_mean_abs_e_v_per_m = {
        amrex::Real(0.0),
        amrex::Real(0.0),
        amrex::Real(0.0),
        amrex::Real(0.0),
        amrex::Real(0.0)};

    RreaAmrexAdvanceConfig m_advance_config;
    RreaAirInteractionConfig m_air_config;
    std::unique_ptr<RreaAmrexAdvance> m_advance;
    std::unique_ptr<RreaEventAccumulator> m_events;
    std::unique_ptr<RreaAirInteraction> m_air_interaction;
    amrex::Vector<rrea::RreaAmrexLevelBinding> m_level_bindings;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_rho_pic_old;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_div_j_pic;
    amrex::Vector<int> m_rho_pic_old_initialized;
    amrex::Vector<amrex::MultiFab*> m_native_phi;
    amrex::Vector<amrex::MultiFab*> m_native_rho;
    amrex::Vector<amrex::MultiFab*> m_native_er;
    amrex::Vector<amrex::MultiFab*> m_native_ez;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_phi_adapter;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_rho_adapter;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_er_adapter;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_ez_adapter;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_density_ratio_fields;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_cloud_sigma_enhancement;
    amrex::Real m_cloud_current_last_pre_solve_target_scale = amrex::Real(1.0);
    bool m_using_field_adapters = false;
    bool m_video_schedule_loaded = false;
    bool m_video_stream_initialized = false;
    std::size_t m_next_video_frame = 0;
    amrex::Vector<RreaVideoFrameRequest> m_video_frames;
};

}  // namespace rrea::warpx

#endif
