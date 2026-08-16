#ifndef WARPX_RREA_WARPX_COUPLING_H
#define WARPX_RREA_WARPX_COUPLING_H

#include "RreaAirInteraction.H"
#include "RreaCheckpointRankState.H"
#include "RreaSolvePurpose.H"

#include "rrea/RreaAmrexAdvance.H"
#include "rrea/RreaAltitudeProfile.H"
#include "rrea/RreaEventAccumulator.H"
#include "rrea/RreaInteractionTables.H"
#include "rrea/RreaPlaneFlux.H"
#include "rrea/RreaSeedSchedule.H"

#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>
#include <AMReX_Vector.H>

#include <cstdint>
#include <cstddef>
#include <array>
#include <cmath>
#include <initializer_list>
#include <limits>
#include <memory>
#include <string>
#include <utility>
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

// Managed species are not aliases for arbitrary WarpX containers.  The RREA
// transport equations assume these exact physical identities, including the
// effective mass and charge after WarpX has parsed all species overrides.
// Keeping the predicate pure gives startup fail-closed behavior focused native
// coverage without constructing a WarpX singleton in the smoke executable.
[[nodiscard]] inline bool RreaManagedSpeciesIdentityMatches(
    std::string const& effective_type,
    amrex::Real effective_mass_kg,
    amrex::Real effective_charge_c,
    std::string const& expected_type,
    amrex::Real expected_mass_kg,
    amrex::Real expected_charge_c) noexcept
{
    return effective_type == expected_type
        && std::isfinite(static_cast<double>(effective_mass_kg))
        && std::isfinite(static_cast<double>(effective_charge_c))
        && effective_mass_kg == expected_mass_kg
        && effective_charge_c == expected_charge_c;
}

[[nodiscard]] inline bool RreaManagedSpeciesNamesAreDistinct(
    std::string const& electron_name,
    std::string const& photon_name,
    std::string const& positron_name) noexcept
{
    return !electron_name.empty()
        && !photon_name.empty()
        && !positron_name.empty()
        && electron_name != photon_name
        && electron_name != positron_name
        && photon_name != positron_name;
}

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

    void CaptureRreaPositionsBeforePush(WarpX& warpx, int step);

    void AfterParticlePushBeforeBoundaries(
        WarpX& warpx,
        int step,
        amrex::Real time_s,
        amrex::Real dt_s);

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
        int step = 0,
        bool population_ceiling_preflighted = false);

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
        int step = 0,
        bool population_ceiling_preflighted = false);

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
        int step,
        bool population_ceiling_preflighted = false);

    void PreflightSecondaryBatch(
        WarpX& warpx,
        amrex::Long local_electron_candidates,
        amrex::Long local_photon_candidates,
        amrex::Long local_positron_candidates,
        amrex::Long local_electron_removals,
        amrex::Long local_photon_removals,
        amrex::Long local_positron_removals,
        char const* origin,
        int step) const;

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
    void RecordContinuousSoftBrems(
        amrex::Real event_weight,
        amrex::Real energy_eV);
    void RecordHardMollerExpectation(amrex::Real expected_event_weight);
    void RecordHardMollerEvent(
        amrex::Real event_weight,
        amrex::Real secondary_energy_eV);
    void RecordPhotonInteraction(amrex::Real event_weight, amrex::Real photon_energy_eV);
    void RecordPhotonEscape(amrex::Real event_weight, amrex::Real photon_energy_eV);
    void RecordPhotonLocalDeposit(
        amrex::Real event_weight,
        amrex::Real photon_energy_eV);
    void RecordBremsPhoton(amrex::Real event_weight, amrex::Real photon_energy_eV);
    void RecordComptonInteraction(
        amrex::Real event_weight,
        amrex::Real photon_energy_eV,
        amrex::Real recoil_energy_eV,
        amrex::Real scattered_photon_energy_eV,
        amrex::Real charged_transfer_energy_eV,
        amrex::Real local_deposit_energy_eV);
    void RecordPhotoelectricInteraction(
        amrex::Real event_weight,
        amrex::Real photon_energy_eV,
        amrex::Real electron_energy_eV,
        amrex::Real binding_energy_eV,
        amrex::Real charged_transfer_energy_eV,
        amrex::Real local_deposit_energy_eV);
    void RecordPairProduction(
        amrex::Real event_weight,
        amrex::Real photon_energy_eV,
        amrex::Real electron_energy_eV,
        amrex::Real positron_energy_eV,
        amrex::Real recoil_electron_energy_eV,
        amrex::Real charged_transfer_energy_eV,
        amrex::Real local_deposit_energy_eV,
        bool triplet_channel);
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
        amrex::Real electron_total_competing_tau,
        amrex::Real photon_tau,
        amrex::Real positron_tau,
        std::uint64_t subcycles,
        amrex::Real electron_energy_eV,
        amrex::Real photon_energy_eV,
        amrex::Real positron_energy_eV,
        amrex::Real table_energy_guard_fraction,
        bool optical_depth_violation);

    amrex::Real LowEnergyCutoffEv() const noexcept;
    amrex::Real HardMollerSecondaryThresholdEv() const noexcept
    {
        return m_hard_moller_secondary_threshold_eV;
    }
    amrex::Real PhotonCutoffEv() const noexcept { return m_photon_cutoff_eV; }
    RreaInteractionTables const& InteractionTables() const noexcept;
    std::string const& ElectronSpeciesName() const noexcept { return m_seed_species_name; }
    std::string const& PhotonSpeciesName() const noexcept { return m_photon_species_name; }
    std::string const& PositronSpeciesName() const noexcept { return m_positron_species_name; }
    std::uint64_t RngSeed() const noexcept { return m_rng_seed; }
    // thread_transport_2026_07: OpenMP thread count for the transport particle
    // loops only (0 = follow the global OpenMP setting).  Lets transport run
    // multithreaded while OMP_NUM_THREADS=1 keeps every AMReX kernel serial
    // and deterministic; the per-chunk side-effect replay makes the transport
    // result bitwise-identical for any value.
    int TransportOmpThreads() const noexcept { return m_transport_omp_threads; }
    // Density ratios derived from the absolute profile density.  Each ratio
    // names the density it is relative to; they differ by 7 percent and are
    // not interchangeable.
    amrex::Real TransportReferenceDensityKgM3() const;
    amrex::Real TransportDensityRatioAtZ(amrex::Real z_m) const;
    amrex::Real MobilityDensityRatioAtZ(amrex::Real z_m) const;
    amrex::Real ProfileAltitudeMslAtZ(amrex::Real z_m) const noexcept;
    RreaFieldSample GatherFieldRZ(
        int lev,
        amrex::Real r_m,
        amrex::Real z_m) const;
    [[nodiscard]] bool CdPlaneDiagnosticsEnabled() const noexcept
    {
        return m_cd_plane_flux.Enabled();
    }
    [[nodiscard]] std::vector<amrex::Real> const& CdPlaneZ() const noexcept
    {
        return m_cd_plane_flux.PlaneZ();
    }
    [[nodiscard]] bool PrepareCdElectronPlaneCrossings(
        std::vector<RreaPlaneFluxCrossing> const& crossings,
        RreaPlaneFluxAccumulator::PreparedUpdate& prepared) const;
    // Called only with a successfully prepared complete batch. The commit is
    // a no-fail swap and therefore remains safe after physical replay starts.
    void CommitPreparedCdElectronPlaneCrossings(
        RreaPlaneFluxAccumulator::PreparedUpdate&& prepared) noexcept;
    // Read-only geometry predicate used to validate every deferred material
    // source and correlated secondary before the collective population
    // preflight.  The upper physical faces are excluded.
    bool SecondaryGroupPositionInDomain(
        int lev,
        amrex::Real r_m,
        amrex::Real z_m) const noexcept;
    void RefreshNativeParticleCounts(WarpX& warpx);

    bool BeforeFieldSolve(
        WarpX& warpx,
        amrex::Real dt_s,
        int step,
        amrex::Real time_s,
        SpaceChargeSolvePurpose purpose);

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
    void ValidateSeedSchedule(WarpX const& warpx) const;
    bool InteractionTablesRequired() const;
    void LoadInteractionTables();
    void LoadPendingCheckpointIfAny();
    void EnsurePreviousPositionComponents(WarpX& warpx);
    void EnforcePopulationCeiling(
        WarpX& warpx,
        std::string const& species_name,
        long ceiling,
        amrex::Long global_candidates,
        char const* origin,
        int step,
        amrex::Long global_removals = 0) const;
    void ApplyAdaptivePopulationControl(WarpX& warpx, int step);
    void AdaptiveResampleOneSpecies(
        WarpX& warpx,
        std::string const& species_name,
        long target,
        int step,
        bool track_kinetic_energy);
    void DepositParticleChargeToRreaGrid(WarpX& warpx);
    void CopyAdaptersToWarpXFields();
    void BuildPicCurrentDivergenceFallback(amrex::Real dt_s);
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
    // collective_batching_2026_07: checks N consensus values with a single
    // min + max allreduce pair instead of one pair per value.
    void ValidateMPIConsensusBatch(
        std::initializer_list<std::pair<char const*, int>> values) const;
    void WriteMeshFields(std::string const& dir) const;
    void WriteCheckpointSidecars(std::string const& dir) const;
    void ValidateCheckpointSidecars(
        std::string const& dir,
        std::string const& metadata_text) const;
    std::string CanonicalPhysicsConfiguration() const;
    std::string CanonicalMeshLayout() const;
    void WriteRankState(std::string const& dir) const;
    void ReadRankState(std::string const& dir);
    // restart_epoch_2026_08: the registry values and their fold classes are
    // emitted by ONE visitor per registry, so the capture order and the fold
    // table cannot drift apart -- misclassifying a field means mislabelling it
    // at its single definition site, and the write-time Replicated police in
    // WriteRankState catches that on every ordinary checkpoint.
    template <typename Visit>
    void VisitRankIntegerState(Visit&& visit) const;
    template <typename Visit>
    void VisitRankRealState(Visit&& visit) const;
    std::vector<RreaRankStateFoldClass> RankIntegerFoldRules() const;
    std::vector<RreaRankStateFoldClass> RankRealFoldRules() const;
    std::vector<std::uint64_t> CaptureRankIntegerState() const;
    std::vector<amrex::Real> CaptureRankRealState() const;
    // Abort (no opt-in) or record + report a tolerated continuation-epoch
    // deviation.  `description` names the gate and both values.
    void ToleratedRestartEpochDeviationOrAbort(std::string const& description) const;
    void RestoreRankState(
        std::vector<std::uint64_t> const& integers,
        std::vector<amrex::Real> const& reals);
    // gather_cache_2026_07: per-level cell->fab lookup for GatherFieldRZ so
    // the per-particle field gather no longer constructs an MFIter (also a
    // prerequisite for threading the interaction loop: MFIter cannot be used
    // inside an OpenMP parallel region).  Rebuilt in the post-push hook before
    // material transport; entries hold Array4 views into one-ghost Er/Ez
    // copies, which stay alive for the whole transport pass.
    struct GatherFabEntry {
        amrex::Box valid;
        amrex::Box er_box;
        amrex::Array4<amrex::Real const> ez;
        amrex::Array4<amrex::Real const> er;
        bool has_er = false;
    };
    void BuildGatherFieldCache();
    bool TryGatherFieldRZOnThisRank(
        int lev,
        amrex::Real r_m,
        amrex::Real z_m,
        bool allow_ghost_anchor,
        RreaFieldSample& sample) const;
    bool EventSourcePositionInDomain(
        int lev,
        amrex::Real r_m,
        amrex::Real z_m) const noexcept;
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
    void MaybeWriteCdPlaneFlux(
        int step,
        amrex::Real time_s,
        bool force);

    bool m_parameters_read = false;
    bool m_initialized = false;
    bool m_enabled = false;
    bool m_replace_warpx_poisson = false;
    bool m_previous_position_components_ready = false;
    bool m_restored_from_checkpoint = false;
    bool m_positions_captured_for_step = false;
    bool m_transport_completed_for_step = false;
    int m_positions_captured_step = -1;
    int m_transport_completed_step = -1;
    bool m_use_div_j_fallback = true;
    bool m_force_field_adapters = false;
    bool m_debug_mpi_trace = false;
    bool m_debug_disable_transport = false;
    bool m_debug_disable_diagnostics = false;
    bool m_debug_skip_poisson_solve = false;
    bool m_debug_disable_field_copyback = false;
    bool m_debug_disable_checkpoint = false;
    bool m_cloud_current_closure = false;
    amrex::Real m_profile_active_z_min_m = std::numeric_limits<amrex::Real>::quiet_NaN();
    amrex::Real m_profile_active_z_max_m = std::numeric_limits<amrex::Real>::quiet_NaN();
    amrex::Real m_profile_injection_z_min_m = std::numeric_limits<amrex::Real>::quiet_NaN();
    amrex::Real m_profile_injection_z_max_m = std::numeric_limits<amrex::Real>::quiet_NaN();
    amrex::Real m_low_energy_cutoff_eV = amrex::Real(1000.0);
    // 0 == unset: every table-driven run takes this from the loaded manifest.
    amrex::Real m_hard_moller_secondary_threshold_eV = amrex::Real(0.0);
    bool m_hard_moller_secondary_threshold_input_set = false;
    amrex::Real m_photon_cutoff_eV = amrex::Real(50000.0);
    int m_diag_interval = 0;
    // mesh_diag_interval_split (2026-07-05): the per-step rrea_diag mesh trees
    // write one file per box per field (~450 files/tree at production layout);
    // at diag_interval=50 a 200k-step video run creates ~2M inodes and hit the
    // OLIVIA project file-count quota (job 1483479).  -1 = follow
    // diag_interval; 0 = never write mesh trees (reduced CSV still appended
    // every diag_interval); N > 0 = write mesh trees every N steps.
    // Defaults to 0 per AGENTS.md ("keep mesh diagnostics disabled unless
    // explicitly needed").  The sanctioned driver already forces 0, so this
    // only closes the gap for decks run against WarpX directly -- which is how
    // the quota incident above happened.
    int m_mesh_diag_interval = 0;
    bool m_video_diag_enable = false;
    int m_video_diag_nr = 240;
    int m_video_diag_nz = 700;
    amrex::Real m_video_diag_r_min_m = -std::numeric_limits<amrex::Real>::infinity();
    amrex::Real m_video_diag_r_max_m = std::numeric_limits<amrex::Real>::infinity();
    amrex::Real m_video_diag_z_min_m = -std::numeric_limits<amrex::Real>::infinity();
    amrex::Real m_video_diag_z_max_m = std::numeric_limits<amrex::Real>::infinity();
    amrex::Real m_video_diag_energy_threshold_eV = amrex::Real(1.0e6);
    RreaPlaneFluxState m_cd_plane_flux;
    amrex::Real m_cd_plane_core_radius_m = amrex::Real(42.0);
    bool m_cd_plane_stream_initialized = false;
    int m_cd_plane_last_observed_step = -1;
    amrex::Real m_cd_plane_last_observed_time_s =
        -std::numeric_limits<amrex::Real>::infinity();
    std::string m_ion_mobility_model = "absolute";
    // A REDUCED mobility is defined at Loschmidt number density, i.e. dry air
    // at 0 C and 1 atm.  That is not the density the transport tables were
    // generated at (20 C, 1.20479), so the two must never share a ratio.
    static constexpr amrex::Real kReducedMobilityReferenceDensityKgM3 =
        amrex::Real(1.293);
    amrex::Real m_positive_ion_reduced_mobility_stp_m2_per_vs = amrex::Real(1.4e-4);
    amrex::Real m_negative_ion_reduced_mobility_stp_m2_per_vs = amrex::Real(1.9e-4);
    amrex::Real m_ion_mobility_density_ratio_floor = amrex::Real(0.05);
    std::string m_case_id;
    std::string m_seed_schedule_path;
    std::string m_seed_species_name = "rrea_electrons";
    std::string m_photon_species_name = "rrea_photons";
    std::string m_positron_species_name = "rrea_positrons";
    std::string m_interaction_table_manifest_path;
    std::string m_expected_interaction_table_manifest_sha256;
    // en_table fluid closure (external review 2026-08-16): the authenticated
    // E/N-dependent electron mobility/attachment bundle.  Required (and
    // loaded, digest-verified) exactly when an en_table_* fluid model is
    // selected; m_advance_config.electron_closure binds it for the advance.
    std::string m_electron_closure_manifest_path;
    std::string m_expected_electron_closure_manifest_sha256;
    LowEnergyElectronClosure m_electron_closure;
    std::string m_transport_model;
    std::string m_output_dir = "rrea_output";
    std::string m_video_diag_output_dir;
    std::string m_video_diag_frame_schedule_path;
    std::string m_debug_mpi_trace_dir;
    std::string m_pending_checkpoint_dir;
    std::string m_pending_rank_state_sha256;
    // restart_epoch_2026_08: explicit escalation for continuing a run across
    // an executable rebuild and/or an MPI rank-count change.  Both keys are
    // required together; neither enters CanonicalPhysicsConfiguration (the
    // escalation must not gate itself out of the byte-compared config).
    // Deviations are recorded (mutable: the gates live in const validators)
    // and emitted into the next checkpoint metadata as provenance.
    bool m_allow_restart_epoch_change = false;
    std::string m_restart_epoch_change_reason;
    mutable std::vector<std::string> m_restart_epoch_deviations;
    std::uint64_t m_pending_video_frame_write_count = 0;
    bool m_pending_video_frame_write_count_set = false;
    std::uint64_t m_pending_cd_plane_write_count = 0;
    bool m_pending_cd_plane_write_count_set = false;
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
    amrex::Real m_photon_interaction_weight = amrex::Real(0.0);
    amrex::Real m_electron_brems_photon_weight = amrex::Real(0.0);
    amrex::Real m_electron_brems_photon_energy_eV = amrex::Real(0.0);
    amrex::Real m_total_brems_photon_weight = amrex::Real(0.0);
    amrex::Real m_total_brems_photon_energy_eV = amrex::Real(0.0);
    amrex::Real m_photon_continuous_soft_brems_energy_eV = amrex::Real(0.0);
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
    amrex::Real m_initial_photon_alive_energy_eV = amrex::Real(0.0);
    amrex::Real m_photon_escaped_energy_eV = amrex::Real(0.0);
    amrex::Real m_photon_to_charged_energy_eV = amrex::Real(0.0);
    amrex::Real m_photon_local_deposit_energy_eV = amrex::Real(0.0);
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
    amrex::Real m_max_transport_hard_moller_tau = amrex::Real(0.0);
    amrex::Real m_max_transport_brems_tau = amrex::Real(0.0);
    amrex::Real m_max_transport_electron_total_competing_tau = amrex::Real(0.0);
    amrex::Real m_max_transport_photon_tau = amrex::Real(0.0);
    amrex::Real m_max_transport_positron_tau = amrex::Real(0.0);
    std::uint64_t m_max_transport_subcycles = 0;
    std::uint64_t m_transport_optical_depth_violation_count = 0;
    amrex::Real m_max_transport_electron_energy_eV = amrex::Real(0.0);
    amrex::Real m_max_transport_photon_energy_seen_eV = amrex::Real(0.0);
    amrex::Real m_max_transport_positron_energy_eV = amrex::Real(0.0);
    amrex::Real m_max_transport_table_energy_guard_fraction = amrex::Real(0.0);
    std::uint64_t m_rng_seed = 0;
    std::string m_rng_scheme = "counter_splitmix64_v1";
    // thread_transport_2026_07: see TransportOmpThreads().
    int m_transport_omp_threads = 0;
    amrex::Real m_transport_density_ratio = amrex::Real(1.0);
    bool m_transport_density_profile_enabled = false;
    amrex::Real m_profile_altitude_msl_at_z0_m = amrex::Real(9000.0);
    std::string m_initial_field_mode = "constant";
    // Immutable field-model identity (canonical physics configuration, so a
    // checkpoint can never be continued under a different field equation).
    // Only the conductivity-Poisson model exists; the Maxwell RZ-Yee name is
    // reserved and rejected until that branch is implemented and certified.
    std::string m_field_model = "quasi_electrostatic_conductivity_poisson";
    std::string m_field_profile_path;
    std::string m_density_profile_path;
    RreaAltitudeProfile m_transport_density_profile;
    std::string m_population_ceiling_policy = "strict_abort_v1";
    long m_max_electron_macros = 0;
    long m_max_photon_macros = 0;
    long m_max_positron_macros = 0;
    // adaptive_resample_v1 population control (step-boundary unbiased
    // resample; 0 = disabled for that species).  Strict ceilings above stay
    // as fail-closed backstops.
    long m_population_target_electron_macros = 0;
    // Frozen at zero: photon roulette would change the realized alive photon
    // energy, which the strict photon transport ledger cannot account for.
    // Not settable; it stays a member because physics_config.txt and the
    // checkpoint metadata both carry it as provenance.
    long m_population_target_photon_macros = 0;
    long m_population_target_positron_macros = 0;
    // No native policy default: production runners/decks own this value via
    // config/rrea_defaults.json.  Adaptive mode rejects a missing/zero value.
    int m_population_control_interval = 0;
    amrex::Real m_population_split_min_weight = amrex::Real(0.0);
    // Cumulative adaptive-resample bookkeeping (rank-local; checkpointed).
    std::uint64_t m_resample_killed_count = 0;
    std::uint64_t m_resample_split_count = 0;
    std::uint64_t m_resample_thin_rounds = 0;
    amrex::Real m_resample_killed_weight = amrex::Real(0.0);
    amrex::Real m_resample_boost_weight = amrex::Real(0.0);
    amrex::Real m_resample_orphan_weight = amrex::Real(0.0);
    amrex::Real m_resample_split_weight = amrex::Real(0.0);
    amrex::Real m_resample_killed_energy_eV = amrex::Real(0.0);
    amrex::Real m_resample_boost_energy_eV = amrex::Real(0.0);
    std::uint64_t m_injection_hook_count = 0;
    std::uint64_t m_before_field_solve_count = 0;
    std::uint64_t m_poisson_replaced_count = 0;
    std::uint64_t m_diagnostics_write_count = 0;
    std::uint64_t m_video_frame_write_count = 0;
    std::uint64_t m_checkpoint_write_count = 0;
    std::uint64_t m_checkpoint_read_count = 0;
    amrex::Real m_last_dt_s = amrex::Real(0.0);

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
    // fluid_hot_loop_opt_2026_07: the static z-profile density ratio is
    // refreshed once per (re)binding instead of every step.
    bool m_density_ratio_fields_refreshed = false;
    // gather_cache_2026_07: see BuildGatherFieldCache.
    amrex::Vector<std::vector<GatherFabEntry>> m_gather_fab_cache;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_gather_er;
    amrex::Vector<std::unique_ptr<amrex::MultiFab>> m_gather_ez;
    bool m_gather_fab_cache_valid = false;

    bool m_using_field_adapters = false;
    bool m_video_schedule_loaded = false;
    bool m_video_stream_initialized = false;
    std::size_t m_next_video_frame = 0;
    amrex::Vector<RreaVideoFrameRequest> m_video_frames;
};

}  // namespace rrea::warpx

#endif
