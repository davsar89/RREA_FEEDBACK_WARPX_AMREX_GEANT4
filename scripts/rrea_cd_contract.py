#!/usr/bin/env python3
"""C&D production-campaign and signed plane-flux contracts."""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

from rrea_file_integrity import canonical_json_sha256, sha256_file


CD_PLANE_FLUX_V1_HEADER = (
    "format_version",
    "write_index",
    "step",
    "time_s",
    "plane_index",
    "altitude_m",
    "all_tracked_up_weight",
    "all_tracked_down_weight",
    "local_runaway_up_weight",
    "local_runaway_down_weight",
    "e_ge_1mev_up_weight",
    "e_ge_1mev_down_weight",
    "local_runaway_up_r_weighted_m",
    "local_runaway_down_r_weighted_m",
    "local_runaway_up_r2_weighted_m2",
    "local_runaway_down_r2_weighted_m2",
    "core_total_ez_v_per_m",
    "core_ambient_ez_v_per_m",
    "core_field_perturbation_fraction",
)
CD_PLANE_CUMULATIVE_COLUMNS = CD_PLANE_FLUX_V1_HEADER[6:16]
CD_PLANE_NONNEGATIVE_DIAGNOSTIC_COLUMNS = (
    *CD_PLANE_CUMULATIVE_COLUMNS,
    "core_field_perturbation_fraction",
)

CD_INITIAL_SEED_COUNT = 100_000
CD_ESCALATED_SEED_COUNT = 200_000
CD_INITIAL_SEED_DESIGN = "initial_100k_unit_weight"
CD_ESCALATED_SEED_DESIGN = "escalated_200k_unit_weight"
CD_PRIMARY_CI_HALF_WIDTH_FRACTION = 0.03

# Keep the single all-physics early-time field grid and realization cohorts
# here so the planner and report cannot silently drift.
CD_ALL_PHYSICS_10US_SCOPE = "cd-all-physics-10us-v1"
CD_ALL_PHYSICS_10US_LABEL = "EARLY_TIME_ALL_PHYSICS_CD_COMPARISON_10US"
CD_ALL_PHYSICS_10US_REPORT_FORMAT = "rrea_cd_all_physics_10us_report_v1"
CD_ALL_PHYSICS_10US_STOP_TIME_S = 10.0e-6
CD_ALL_PHYSICS_10US_E0_KV_PER_M = (
    82.5,
    85.0,
    87.5,
    90.0,
    95.0,
    100.0,
    105.0,
    107.5,
    110.0,
    112.5,
    115.0,
    117.5,
    119.0,
)
CD_ALL_PHYSICS_10US_DT_ANCHOR_E0_KV_PER_M = (90.0, 105.0, 119.0)
CD_ALL_PHYSICS_10US_GEOMETRY_E0_KV_PER_M = (105.0, 119.0)
CD_ALL_PHYSICS_10US_ENDPOINT_MAX_E0_KV_PER_M = 100.0
# The single field a recorded single-node resource limit may leave uncovered,
# and the single field above which one case may be submitted at a time.
CD_RESOURCE_LIMITED_E0_KV_PER_M = 119.0
CD_HIGH_FIELD_THROTTLE_E0_KV_PER_M = 112.5
CD_COHORT_ENGINEERING = "engineering"
CD_COHORT_CONFIRMATORY_100K = "confirmatory_100k"
CD_COHORT_CONFIRMATORY_200K = "confirmatory_200k"
CD_ALL_PHYSICS_ENGINEERING_IDS = tuple(range(3))
CD_ALL_PHYSICS_CONFIRM_100K_IDS = tuple(range(100, 110))
CD_ALL_PHYSICS_CONFIRM_200K_IDS = tuple(range(200, 210))
CD_NARROW_GEOMETRY = (1200.0, 240, None, None)
CD_WIDE_GEOMETRY = (2400.0, 480, None, None)
CD_PRODUCTION_TAPER_GEOMETRY = (10000.0, 2000, 2000.0, 10000.0)
CD_ENGINEERING_GEOMETRY_VARIANTS = (
    CD_WIDE_GEOMETRY,
    CD_PRODUCTION_TAPER_GEOMETRY,
)
CD_CONFIRMATORY_GEOMETRY_VARIANTS = (
    CD_NARROW_GEOMETRY,
    *CD_ENGINEERING_GEOMETRY_VARIANTS,
)
CD_CAMPAIGN_CASE_RECORD_KEYS = frozenset(
    {
        "case_id",
        "stage",
        "e0_kv_per_m",
        "dt_ns",
        "realization_id",
        "domain_radius_m",
        "n_cell_r",
        "field_taper_r_start_m",
        "field_taper_r_end_m",
        "restart_checkpoint",
        "output_case_id",
        "seed_escalation_reason",
        "authenticated_scratch_out",
        "attempt_history",
        "environment",
        "resolved_controls_contract",
        "sbatch_command",
        "sbatch_command_shell",
    }
)
CD_ALL_PHYSICS_10US_VIDEO_NR = 64
CD_ALL_PHYSICS_10US_VIDEO_NZ = 128
CD_ALL_PHYSICS_10US_EARLY_FRAMES = 2
CD_ALL_PHYSICS_10US_LATE_FRAMES = 2
CD_RETIRED_WARPX_PHYSICS_CONTROLS = (
    # Retired 2026-07-30: photon feedback and positron transport are
    # physical and unconditional.  Rejected by PRESENCE at any value --
    # the engine does the same, so a deck cannot appear to disable them.
    "rrea.photon_feedback",
    "rrea.enable_positron_transport",
    "rrea.debug_disable_photon_feedback",
    "rrea.hard_moller_mfp_scale",
    "rrea.electron_collision_loss_scale",
    "rrea.electron_scattering_theta_scale",
    "rrea.debug_photon_feedback_rate_scale",
    "rrea.debug_bremsstrahlung_rate_scale",
    "rrea.debug_compton_channel_scale",
    "rrea.debug_photoelectric_channel_scale",
    "rrea.debug_pair_channel_scale",
    "rrea.debug_positron_bremsstrahlung_rate_scale",
)
CD_TRANSFER_EXECUTION_IDENTITY_KEYS = (
    "canonical_sbatch_sha256",
    "runner_source_set_sha256",
    "warpx_executable_sha256",
    "base_input_sha256",
    "manifest_sha256",
    "field_profile_sha256",
    "density_profile_sha256",
    "threshold_profile_sha256",
)

CD_CAMPAIGN_RUNTIME_SOURCE_SET_FORMAT = "rrea_cd_runtime_source_set_v1"
CD_CAMPAIGN_RUNTIME_SOURCE_PATHS = (
    "cluster/olivia/slurm_rrea_profiled_video_capture.sbatch",
    "scripts/run_rrea_profiled_video_capture.py",
    "scripts/rrea_run_support.py",
    "scripts/rrea_cd_contract.py",
    "scripts/rrea_profiled_atmosphere.py",
    "scripts/rrea_file_integrity.py",
    "scripts/rrea_video_contract.py",
    "config/rrea_defaults.json",
)


def cd_campaign_runtime_source_set(root: Path) -> dict[str, Any]:
    """Hash the complete Python/sbatch/defaults path used by C&D jobs."""

    resolved_root = root.resolve()
    files: dict[str, str] = {}
    for relative in CD_CAMPAIGN_RUNTIME_SOURCE_PATHS:
        path = resolved_root / Path(relative)
        if not path.is_file():
            raise ValueError(f"campaign runtime source is missing: {path}")
        files[relative] = sha256_file(path)
    body = {
        "format": CD_CAMPAIGN_RUNTIME_SOURCE_SET_FORMAT,
        "files": files,
    }
    return {**body, "source_set_sha256": canonical_json_sha256(body)}


def _bool_value(value: Any) -> bool | None:
    if isinstance(value, bool):
        return value
    if isinstance(value, int) and value in (0, 1):
        return bool(value)
    if isinstance(value, str):
        normalized = value.strip().lower()
        if normalized in {"1", "true", "yes", "on", "enable", "enabled"}:
            return True
        if normalized in {"0", "false", "no", "off", "disable", "disabled"}:
            return False
    return None


def cd_all_physics_cohort_name(realization_id: int, seed_count: int) -> str:
    """Return the fixed cohort name, rejecting unplanned IDs or seed counts."""

    if realization_id in CD_ALL_PHYSICS_ENGINEERING_IDS:
        expected_seed_count = CD_INITIAL_SEED_COUNT
        cohort = CD_COHORT_ENGINEERING
    elif realization_id in CD_ALL_PHYSICS_CONFIRM_100K_IDS:
        expected_seed_count = CD_INITIAL_SEED_COUNT
        cohort = CD_COHORT_CONFIRMATORY_100K
    elif realization_id in CD_ALL_PHYSICS_CONFIRM_200K_IDS:
        expected_seed_count = CD_ESCALATED_SEED_COUNT
        cohort = CD_COHORT_CONFIRMATORY_200K
    else:
        raise ValueError(
            f"realization id {realization_id} is outside the fixed all-physics cohorts"
        )
    if seed_count != expected_seed_count:
        raise ValueError(
            f"{cohort} realization {realization_id} requires "
            f"{expected_seed_count} unit-weight seeds"
        )
    return cohort


def cd_transport_rng_seed(realization_id: int) -> int:
    """The one campaign rule mapping a realization id to its transport seed."""

    return 7_000_001 + int(realization_id)


def cd_all_physics_result_class(e0_kv_per_m: float) -> str:
    """Classify a planned field without promoting a transient endpoint result."""

    if e0_kv_per_m not in CD_ALL_PHYSICS_10US_E0_KV_PER_M:
        raise ValueError(f"E0={e0_kv_per_m!r} is outside {CD_ALL_PHYSICS_10US_SCOPE}")
    if e0_kv_per_m <= CD_ALL_PHYSICS_10US_ENDPOINT_MAX_E0_KV_PER_M:
        return "SOURCE_CONDITIONED_ENDPOINT_10US"
    return "STEADY_STATE_ELIGIBLE_ALL_PHYSICS_10US"


def _parse_extra_warpx_arguments(value: Any) -> dict[str, str]:
    if not isinstance(value, Sequence) or isinstance(value, (str, bytes)):
        raise ValueError("extra_warpx_arg must be a sequence of key=value tokens")
    result: dict[str, str] = {}
    for token in value:
        if not isinstance(token, str) or token.count("=") != 1:
            raise ValueError("extra_warpx_arg must contain only complete key=value tokens")
        key, raw_value = (piece.strip() for piece in token.split("=", 1))
        if not key or not raw_value:
            raise ValueError("extra_warpx_arg must contain only complete key=value tokens")
        normalized_key = key.lower()
        if normalized_key in result:
            raise ValueError(f"duplicate extra WarpX argument {key!r}")
        result[normalized_key] = raw_value
    return result


def validate_cd_all_physics_10us_controls(
    resolved_driver_arguments: Mapping[str, Any],
) -> dict[str, Any]:
    """Fail closed unless one resolved case obeys the all-physics 10 us scope.

    This validates the controls selected by the production capture driver.  It
    complements, rather than replaces, the schema-6 manifest verifier and the
    runtime evidence checks performed by the final report.
    """

    required = {
        "e0_peak_kv_per_m",
        "stop_time_s",
        "video_capture_final_time_s",
        "seed_source_model",
        "seed_realization_id",
        "transport_rng_seed",
        "macro_count",
        "injected_real_electrons",
        "cd_seed_escalation_200k",
        "cd_seed_escalation_reason",
        "cd_allow_population_resampling",
        "cd_diagnostic_seed_count",
        "cd_seed_design",
        "seed_time_window_s",
        "population_target_electron_macros",
        "cd_plane_diagnostics",
        "video_nr",
        "video_nz",
        "early_frames",
        "late_frames",
        "warp_capture_spec",
        "disable_hard_moller_secondaries",
        "native_ion_drift",
        "extra_warpx_arg",
    }
    missing = sorted(required - set(resolved_driver_arguments))
    if missing:
        raise ValueError(f"all-physics campaign controls are missing {missing}")

    try:
        e0_kv_per_m = float(resolved_driver_arguments["e0_peak_kv_per_m"])
        stop_time_s = float(resolved_driver_arguments["stop_time_s"])
        video_final_time_s = float(resolved_driver_arguments["video_capture_final_time_s"])
        realization_id = int(resolved_driver_arguments["seed_realization_id"])
        seed_count = int(resolved_driver_arguments["macro_count"])
        injected_electrons = float(resolved_driver_arguments["injected_real_electrons"])
        transport_rng_seed = int(resolved_driver_arguments["transport_rng_seed"])
    except (TypeError, ValueError) as exc:
        raise ValueError("all-physics campaign numeric controls are invalid") from exc

    if e0_kv_per_m not in CD_ALL_PHYSICS_10US_E0_KV_PER_M:
        raise ValueError(
            f"E0={e0_kv_per_m:g} is outside the exact {CD_ALL_PHYSICS_10US_SCOPE} field grid"
        )
    if (
        stop_time_s != CD_ALL_PHYSICS_10US_STOP_TIME_S
        or video_final_time_s != CD_ALL_PHYSICS_10US_STOP_TIME_S
    ):
        raise ValueError(
            "all-physics C&D cases must stop and write their final compact "
            f"diagnostic at exactly {CD_ALL_PHYSICS_10US_STOP_TIME_S:.17g} s"
        )
    if resolved_driver_arguments["seed_source_model"] != "coleman_dwyer_7p2mev":
        raise ValueError("all-physics C&D cases require the C&D 7.2 MeV source")

    cohort = cd_all_physics_cohort_name(realization_id, seed_count)
    if injected_electrons != float(seed_count):
        raise ValueError("all-physics C&D seeds must have unit physical weight")
    if transport_rng_seed != cd_transport_rng_seed(realization_id):
        raise ValueError("transport RNG seed must equal 7000001 + seed realization id")
    escalated = seed_count == CD_ESCALATED_SEED_COUNT
    if _bool_value(resolved_driver_arguments["cd_seed_escalation_200k"]) is not escalated:
        raise ValueError("the 200k seed escalation flag does not match the cohort")
    escalation_reason = resolved_driver_arguments["cd_seed_escalation_reason"]
    expected_design = cd_seed_design(
        seed_count,
        escalation_reason if isinstance(escalation_reason, str) else None,
    )
    if resolved_driver_arguments["cd_seed_design"] != expected_design:
        raise ValueError("the resolved C&D seed design does not match the cohort")
    if not escalated and escalation_reason not in (None, ""):
        raise ValueError("100k cohorts may not carry a seed-escalation reason")
    if float(resolved_driver_arguments["seed_time_window_s"]) != 0.0:
        raise ValueError("all-physics C&D seeds must be injected simultaneously")
    # The driver permits resampling on an opt-in engine check, but the certified
    # campaign stays a fixed-population counting experiment: Horvitz-Thompson
    # reweighting is unbiased yet adds variance, and these realizations are
    # pooled.  Both the target and the opt-in flag must be off.
    if resolved_driver_arguments["population_target_electron_macros"] != 0:
        raise ValueError("adaptive population resampling is forbidden")
    if _bool_value(resolved_driver_arguments["cd_allow_population_resampling"]) is not False:
        raise ValueError("adaptive population resampling is forbidden")
    # A reduced-statistics run is an engine diagnostic, never a campaign case.
    if resolved_driver_arguments["cd_diagnostic_seed_count"] is not None:
        raise ValueError("reduced-statistics diagnostics are not campaign realizations")
    if _bool_value(resolved_driver_arguments["cd_plane_diagnostics"]) is not True:
        raise ValueError("signed C&D plane diagnostics are required")

    exact_video_controls = {
        "video_nr": CD_ALL_PHYSICS_10US_VIDEO_NR,
        "video_nz": CD_ALL_PHYSICS_10US_VIDEO_NZ,
        "early_frames": CD_ALL_PHYSICS_10US_EARLY_FRAMES,
        "late_frames": CD_ALL_PHYSICS_10US_LATE_FRAMES,
    }
    for name, expected in exact_video_controls.items():
        if resolved_driver_arguments[name] != expected:
            raise ValueError(f"{name} must be exactly {expected}")
    if resolved_driver_arguments["warp_capture_spec"] not in (None, ""):
        raise ValueError("warp-capture frame insertion is forbidden in the minimal campaign")

    if "disable_photon_feedback_sensitivity" in resolved_driver_arguments:
        raise ValueError(
            "retired feedback-off runner control "
            "disable_photon_feedback_sensitivity is forbidden"
        )
    if _bool_value(resolved_driver_arguments["disable_hard_moller_secondaries"]) is not False:
        raise ValueError(
            "disable_hard_moller_secondaries must be false for the all-physics campaign"
        )
    if _bool_value(resolved_driver_arguments["native_ion_drift"]) is not True:
        raise ValueError("native ion drift/fluid coupling must remain enabled")

    extra = _parse_extra_warpx_arguments(resolved_driver_arguments["extra_warpx_arg"])
    for key in extra:
        if key in CD_RETIRED_WARPX_PHYSICS_CONTROLS:
            raise ValueError(f"{key} is retired and forbidden by presence")
        if key.startswith("rrea.debug_transport_sensitivity_"):
            raise ValueError(
                f"{key} is a sensitivity control and is forbidden in {CD_ALL_PHYSICS_10US_SCOPE}"
            )

    required_false_if_present = (
        "rrea.debug_disable_hard_moller_secondaries",
        "rrea.debug_disable_transport",
        "rrea.debug_skip_poisson_solve",
        "rrea.debug_disable_field_copyback",
        "rrea.debug_fixed_ionization_source",
    )
    for key in required_false_if_present:
        if key in extra and _bool_value(extra[key]) is not False:
            raise ValueError(f"{key} may not disable production physics")

    return {
        "format": "rrea_cd_all_physics_10us_controls_v1",
        "campaign_scope": CD_ALL_PHYSICS_10US_SCOPE,
        "measurement_label": CD_ALL_PHYSICS_10US_LABEL,
        "e0_peak_kv_per_m": e0_kv_per_m,
        "stop_time_s": stop_time_s,
        "cohort": cohort,
        "seed_realization_id": realization_id,
        "seed_count": seed_count,
        "all_physics_required": True,
    }


def cd_diagnostic_seed_design(seed_count: int, reason: str | None) -> str:
    """Name a deliberately under-powered engine-diagnostic realization.

    Kept out of ``cd_seed_design`` on purpose: a timestep-convergence study
    needs a RATIO between rungs, which is a paired comparison where seed noise
    largely cancels, so it can run at a fraction of the certified statistics.
    That makes it cheap enough to afford three rungs -- but it is not a
    scientific realization, and the design string says so in its own name so a
    reduced-statistics run can never be pooled with certified ones by accident.
    """
    if not (isinstance(reason, str) and reason.strip()):
        raise ValueError("a diagnostic seed count requires an explicit reason")
    if not isinstance(seed_count, int) or not 0 < seed_count < CD_INITIAL_SEED_COUNT:
        raise ValueError(
            "a diagnostic seed count must be a positive integer below the "
            f"certified {CD_INITIAL_SEED_COUNT}"
        )
    return f"diagnostic_reduced_{seed_count}_unit_weight"


def cd_seed_design(seed_count: int, escalation_reason: str | None) -> str:
    """Validate and name the only two approved C&D seed designs."""
    has_reason = isinstance(escalation_reason, str) and bool(escalation_reason.strip())
    if seed_count == CD_INITIAL_SEED_COUNT:
        if has_reason:
            raise ValueError("a seed escalation reason is valid only for the escalated seed count")
        return CD_INITIAL_SEED_DESIGN
    if seed_count == CD_ESCALATED_SEED_COUNT:
        if not has_reason:
            raise ValueError("the escalated seed count requires an explicit reason")
        return CD_ESCALATED_SEED_DESIGN
    raise ValueError(f"C&D seed count must be {CD_INITIAL_SEED_COUNT} or {CD_ESCALATED_SEED_COUNT}")


def require_exact_cd_population_ceilings(
    requested: Mapping[str, int | None], expected: Mapping[str, int]
) -> dict[str, int]:
    """Reject permissive or restrictive variants of campaign ceilings."""
    if any(value is not None for value in requested.values()) and requested != expected:
        raise SystemExit(
            "Coleman-Dwyer strict ceilings are deterministic and may not be "
            f"overridden: required {dict(expected)}, got {dict(requested)}"
        )
    return dict(expected)


# Exact argparse surface captured by ``resolved_driver_arguments`` for a C&D
# campaign run. The set check is deliberate: adding a new runner control
# cannot silently escape the authenticated planner/report contract.
CD_CAMPAIGN_DRIVER_ARGUMENT_KEYS = (
    "warpx_exe",
    "output_dir",
    "run_root",
    "overwrite_output",
    "base_input",
    "manifest",
    "manifest_sha256",
    "field_profile",
    "density_profile",
    "launcher",
    "ranks",
    "cpus_per_rank",
    "omp_threads",
    "e0_peak_kv_per_m",
    "population_target_electron_macros",
    "population_control_interval",
    "population_split_min_weight",
    "max_electron_macros",
    "max_photon_macros",
    "max_positron_macros",
    "restart_checkpoint",
    "restart_epoch_break",
    "restart_epoch_reason",
    "restart_epoch_acknowledged",
    "macro_count",
    "injected_real_electrons",
    "seed_time_window_s",
    "seed_source_model",
    "seed_realization_id",
    "transport_rng_seed",
    "cd_seed_escalation_200k",
    "cd_seed_escalation_reason",
    "cd_allow_population_resampling",
    "cd_population_resampling_reason",
    "cd_diagnostic_seed_count",
    "cd_diagnostic_reason",
    "cd_seed_design",
    "cd_plane_diagnostics",
    "cd_plane_output_interval_s",
    "cd_plane_z_m",
    "channel_radius_m",
    "channel_length_m",
    "n_cell_r",
    "n_cell_z",
    "domain_radius_m",
    "field_taper_r_start_m",
    "field_taper_r_end_m",
    "allow_taper_fringe",
    "dt_s",
    "stop_time_s",
    "video_capture_final_time_s",
    "max_step",
    "effective_max_step",
    "diag_interval",
    "video_nr",
    "video_nz",
    "video_r_min_m",
    "video_r_max_m",
    "video_z_min_m",
    "video_z_max_m",
    "energy_threshold_eV",
    "early_stop_s",
    "early_frames",
    "late_frames",
    "warp_capture_spec",
    "warp_capture_fps",
    "extra_warpx_arg",
    "max_grid_size",
    "transport_omp_threads",
    "fluid_omp_threads",
    "poisson_max_bottom_iterations",
    "load_balance_intervals",
    "checkpoint_interval",
    "checkpoint_prefix",
    "checkpoint_keep",
    "poisson_max_mg_iterations",
    "poisson_relative_tolerance",
    "poisson_absolute_tolerance",
    "disable_hard_moller_secondaries",
    "low_energy_cutoff_eV",
    "hard_moller_secondary_threshold_eV",
    "native_ion_drift",
    # Immutable field-model identity (QE model-scope containment 2026-08):
    # the campaign binds the field equation like every other physics control,
    # so a Maxwell-branch runner cannot silently reuse a QE contract.
    "field_model",
    "ion_mobility_model",
    "positive_ion_reduced_mobility_stp_m2_per_vs",
    "negative_ion_reduced_mobility_stp_m2_per_vs",
    "ion_mobility_density_ratio_floor",
    "ion_drift_cfl",
    "electron_mobility_model",
    "electron_reduced_mobility_stp_m2_per_vs",
    "fluid_attachment_model",
    "attachment_nu2_stp_s",
    "attachment_nu3_stp_s",
    "electron_closure_manifest",
    "electron_closure_manifest_sha256",
    "effective_omp_threads",
    "resolved_restart_checkpoint",
)
CD_CAMPAIGN_RUNTIME_ONLY_ARGUMENTS = ("resolved_restart_checkpoint",)
CD_CAMPAIGN_ARTIFACT_HASH_KEYS = CD_TRANSFER_EXECUTION_IDENTITY_KEYS


def canonical_cd_campaign_control_contract(
    resolved_driver_arguments: Mapping[str, Any],
    artifact_hashes: Mapping[str, str],
) -> dict[str, Any]:
    """Authenticate every planned runner control and immutable input hash.

    Only the concrete path selected by ``--restart-checkpoint auto`` is
    runtime-only; the request, checkpoint cadence/prefix, run root, source,
    RNG, mesh, MPI/OpenMP, diagnostics, and all other argparse values remain
    bound. Exact key-set checks make future runner options fail closed until
    the planner/report contract is intentionally updated.
    """

    expected_argument_keys = set(CD_CAMPAIGN_DRIVER_ARGUMENT_KEYS)
    observed_argument_keys = set(resolved_driver_arguments)
    if observed_argument_keys != expected_argument_keys:
        missing = sorted(expected_argument_keys - observed_argument_keys)
        extra = sorted(observed_argument_keys - expected_argument_keys)
        raise ValueError(f"campaign runner-control key mismatch (missing={missing}, extra={extra})")
    expected_hash_keys = set(CD_CAMPAIGN_ARTIFACT_HASH_KEYS)
    observed_hash_keys = set(artifact_hashes)
    if observed_hash_keys != expected_hash_keys:
        missing = sorted(expected_hash_keys - observed_hash_keys)
        extra = sorted(observed_hash_keys - expected_hash_keys)
        raise ValueError(f"campaign artifact-hash key mismatch (missing={missing}, extra={extra})")
    normalized_hashes: dict[str, str] = {}
    for name in CD_CAMPAIGN_ARTIFACT_HASH_KEYS:
        digest = artifact_hashes[name]
        if (
            not isinstance(digest, str)
            or len(digest) != 64
            or any(character not in "0123456789abcdef" for character in digest.lower())
        ):
            raise ValueError(f"campaign artifact {name} is not a SHA-256 digest")
        normalized_hashes[name] = digest.lower()

    normalized_arguments = {
        key: resolved_driver_arguments[key]
        for key in CD_CAMPAIGN_DRIVER_ARGUMENT_KEYS
        if key not in CD_CAMPAIGN_RUNTIME_ONLY_ARGUMENTS
    }
    payload = {
        "format": "rrea_cd_campaign_resolved_controls_v1",
        "resolved_driver_arguments": normalized_arguments,
        "runtime_only_exclusions": list(CD_CAMPAIGN_RUNTIME_ONLY_ARGUMENTS),
        "artifact_hashes": normalized_hashes,
    }
    try:
        resolved_controls_sha256 = canonical_json_sha256(payload)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"campaign controls are not canonical JSON: {exc}") from exc
    return {
        **payload,
        "resolved_controls_sha256": resolved_controls_sha256,
    }


def validate_cd_plane_flux_diagnostics(
    row: Mapping[str, str] | Sequence[str],
    *,
    plane_index: int,
    previous_cumulative: dict[tuple[int, str], float] | None = None,
    enforce_monotone: bool = True,
) -> dict[str, float]:
    """Parse and validate the 13 plane-v1 diagnostic values.

    The ten directional weight/moment accumulators and the perturbation
    magnitude are non-negative. Selection weights must remain subsets of the
    corresponding all-tracked direction. The recorded field perturbation must
    equal the value recomputed from the two signed field components. When a
    cumulative-state mapping is supplied, retained writes are also required
    to be monotone for every plane and accumulator. The caller owns structural
    block validation.
    """

    if isinstance(row, Mapping):
        raw = {name: row.get(name) for name in CD_PLANE_FLUX_V1_HEADER[6:]}
    else:
        if len(row) != len(CD_PLANE_FLUX_V1_HEADER):
            raise ValueError(
                f"plane-flux row has {len(row)} columns; expected {len(CD_PLANE_FLUX_V1_HEADER)}"
            )
        raw = dict(zip(CD_PLANE_FLUX_V1_HEADER[6:], row[6:], strict=True))

    parsed: dict[str, float] = {}
    for column, text in raw.items():
        try:
            value = float(text)
        except (TypeError, ValueError) as exc:
            raise ValueError(f"{column} is not numeric") from exc
        if not math.isfinite(value):
            raise ValueError(f"{column} is not finite")
        parsed[column] = value

    for column in CD_PLANE_NONNEGATIVE_DIAGNOSTIC_COLUMNS:
        if parsed[column] < 0.0:
            raise ValueError(f"{column} is negative")

    if previous_cumulative is not None:
        for column in CD_PLANE_CUMULATIVE_COLUMNS:
            value = parsed[column]
            key = (plane_index, column)
            if enforce_monotone and key in previous_cumulative and value < previous_cumulative[key]:
                raise ValueError(f"cumulative {column} decreased")
            previous_cumulative[key] = value

    for direction in ("up", "down"):
        all_tracked = parsed[f"all_tracked_{direction}_weight"]
        scale = max(abs(all_tracked), 1.0)
        subset_tolerance = max(1.0e-12, 64.0 * math.ulp(scale))
        for selection in ("local_runaway", "e_ge_1mev"):
            column = f"{selection}_{direction}_weight"
            if parsed[column] > all_tracked + subset_tolerance:
                raise ValueError(f"{column} exceeds all_tracked_{direction}_weight")

    total_ez = parsed["core_total_ez_v_per_m"]
    ambient_ez = parsed["core_ambient_ez_v_per_m"]
    if abs(ambient_ez) <= 1.0e-30:
        raise ValueError("core_ambient_ez_v_per_m is zero or below the diagnostic floor")
    expected_perturbation = abs(total_ez - ambient_ez) / max(abs(ambient_ez), 1.0e-30)
    recorded_perturbation = parsed["core_field_perturbation_fraction"]
    serialization_tolerance = 64.0 * math.ulp(1.0)
    if not math.isclose(
        recorded_perturbation,
        expected_perturbation,
        rel_tol=serialization_tolerance,
        abs_tol=serialization_tolerance,
    ):
        raise ValueError(
            "core_field_perturbation_fraction differs from the recomputed total/ambient field ratio"
        )
    return parsed


def cd_population_ceilings(seed_count: int, multiplication_276: float) -> dict[str, int]:
    """Return the exact campaign ceilings from the conservative 276 curve."""
    if seed_count <= 0:
        raise ValueError("seed_count must be positive")
    if not math.isfinite(multiplication_276) or multiplication_276 <= 0.0:
        raise ValueError("multiplication_276 must be finite and positive")

    million = 1_000_000

    def round_up_million(value: float) -> int:
        if not math.isfinite(value) or value > (2**63 - 1):
            raise ValueError("population ceiling exceeds the supported integer range")
        return int(math.ceil(value / million) * million)

    electron = round_up_million(5.0 * seed_count * multiplication_276)
    return {
        "electron": electron,
        "photon": round_up_million(2.0 * electron),
        "positron": round_up_million(0.5 * electron),
    }
