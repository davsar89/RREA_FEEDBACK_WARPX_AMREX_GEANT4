#!/usr/bin/env python3
"""Report 10 us all-physics signed-flux multiplication vs Coleman-Dwyer.

Post-processing ONLY (launches nothing): reads capture dirs produced by the
production driver `run_rrea_profiled_video_capture.py`. A quantitative verdict
requires `rrea_cd_plane_flux.csv`: population peaks and trough-to-peak ratios
are transient diagnostics, not C&D multiplication observables.

Physics reminders (interpretation, not gating):
Both the 276 and 284 denominator curves use the SAME physical interval selected
by the 284 kV/m-density-scaled onset. Results never silently select one curve.
Photon and positron physics remain enabled. A high-field excess is therefore
reported as an all-physics deviation, not diagnosed as a transport failure.

Usage (typically on OLIVIA):
  python3 scripts/report_rrea_coleman_dwyer_production.py RUN_DIR [RUN_DIR ...]
      [--tolerance 0.10] [--output-json REPORT.json]
      [--campaign-plan PLAN.json PLAN_FILE_SHA256 ...]
Each RUN_DIR is a capture dir (contains rrea_reduced.csv + command.json) or
its parent. Pure helpers are unit-tested offline in
test_report_coleman_dwyer_production.py.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from rrea_profiled_atmosphere import (  # noqa: E402
    AboveThresholdRegion,
    ALTITUDE_AT_Z0_M,
    build_cd_plane_z_m,
    coleman_dwyer_profile_reference,
    conditioned_exponential_seed_energies,
    deterministic_source_point,
    DOMAIN_HEIGHT_M,
    estimate_integrated_avalanche_lengths,
    load_density_ratio_profile,
    load_field_profile,
    load_threshold_profile,
    profiled_abs_field_v_per_m,
    proper_velocity_from_kinetic_energy,
    SOURCE_RADIUS_M,
    validate_density_scaled_threshold_profile,
)
from rrea_cd_contract import (  # noqa: E402
    CD_ALL_PHYSICS_10US_ENDPOINT_MAX_E0_KV_PER_M,
    CD_ALL_PHYSICS_10US_E0_KV_PER_M,
    CD_ALL_PHYSICS_10US_DT_ANCHOR_E0_KV_PER_M,
    CD_ALL_PHYSICS_10US_GEOMETRY_E0_KV_PER_M,
    CD_ALL_PHYSICS_10US_LABEL,
    CD_ALL_PHYSICS_10US_REPORT_FORMAT,
    CD_ALL_PHYSICS_10US_SCOPE,
    CD_ALL_PHYSICS_10US_STOP_TIME_S,
    CD_PLANE_FLUX_V1_HEADER,
    CD_ESCALATED_SEED_COUNT,
    CD_ALL_PHYSICS_CONFIRM_100K_IDS,
    CD_ALL_PHYSICS_CONFIRM_200K_IDS,
    CD_ALL_PHYSICS_ENGINEERING_IDS,
    CD_CAMPAIGN_CASE_RECORD_KEYS,
    CD_CAMPAIGN_RUNTIME_ONLY_ARGUMENTS,
    CD_COHORT_CONFIRMATORY_100K,
    CD_COHORT_CONFIRMATORY_200K,
    CD_COHORT_ENGINEERING,
    CD_CONFIRMATORY_GEOMETRY_VARIANTS,
    CD_ENGINEERING_GEOMETRY_VARIANTS,
    CD_INITIAL_SEED_COUNT,
    CD_NARROW_GEOMETRY,
    CD_PRIMARY_CI_HALF_WIDTH_FRACTION,
    CD_RETIRED_WARPX_PHYSICS_CONTROLS,
    canonical_cd_campaign_control_contract,
    cd_all_physics_cohort_name,
    cd_all_physics_result_class,
    cd_population_ceilings,
    cd_seed_design,
    validate_cd_all_physics_10us_controls,
    validate_cd_plane_flux_diagnostics,
)
from rrea_file_integrity import (  # noqa: E402
    canonical_json_sha256 as _canonical_sha256,
    sha256_file,
)
from rrea_run_support import (  # noqa: E402
    SCHEMA6_TRANSPORT_MODEL,
    required_time_steps,
)
from rrea_cd_report_analysis import (  # noqa: E402
    _student_t_mean_ci,
    all_physics_threshold_deviation,
    apply_campaign_level_verdict_gates,
    build_geometry_certificate,
    build_timestep_evidence,
    classify_all_physics_realization_cohort,
    combined_all_physics_deviation,
    radial_boundary_summary,
    tapered_domain_summary,
    timestep_summary,
    transport_reference_run_binding,
)

RESAMPLE_ACTIVITY_COLUMNS = (
    "resample_killed_count",
    "resample_split_count",
    "resample_thin_rounds",
    "resample_killed_weight",
    "resample_boost_weight",
    "resample_orphan_weight",
    "resample_split_weight",
    "resample_killed_energy_eV",
    "resample_boost_energy_eV",
)

# A production run reaches the requested stop by repeated floating-point
# additions of dt.  At the 10 us target this can accumulate roughly 1e-18 s of
# roundoff even though the final step is exactly the configured terminal step.
# Keep the allowance orders of magnitude below every practical campaign dt so
# an additional or missing transport step is never accepted as serialization
# noise.
CD_ALL_PHYSICS_10US_OUTPUT_TIME_TOLERANCE_S = (
    1.0e-12 * CD_ALL_PHYSICS_10US_STOP_TIME_S
)

AGGREGATE_PROCESS_CONTEXT_COLUMNS = {
    "photon": (
        "photon_interaction_count",
        "compton_interaction_count",
        "photoelectric_interaction_count",
    ),
    "pair": (
        "pair_production_count",
        "pair_nuclear_count",
        "pair_triplet_count",
    ),
    "positron": (
        "positron_bhabha_event_count",
        "positron_brems_event_count",
        "positron_annihilation_count",
        "positron_annihilation_at_rest_count",
        "positron_annihilation_in_flight_count",
    ),
    "charged_secondary": (
        "hard_moller_event_count",
        "electron_brems_photon_count",
        "photon_seeded_kinetic_electron_weight",
        "photon_seeded_low_electron_weight",
        "photon_seeded_kinetic_positron_weight",
        "photon_seeded_below_cutoff_positron_weight",
    ),
}

LOW_ENERGY_BREMSSTRAHLUNG_WARNING = (
    "The frozen schema-6 transport model represents bremsstrahlung photons below "
    "5% of the parent-lepton energy as continuous drag, substantially undercounting "
    "roughly 20-300 keV photons; metrics at or above 1 MeV are affected much less."
)


def json_safe(value):
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if isinstance(value, dict):
        return {key: json_safe(item) for key, item in value.items()}
    if isinstance(value, list):
        return [json_safe(item) for item in value]
    return value


def load_authenticated_campaign_plan(path: Path, expected_file_sha256: str) -> dict:
    if len(expected_file_sha256) != 64 or any(
        char not in "0123456789abcdef" for char in expected_file_sha256.lower()
    ):
        raise SystemExit("campaign-plan file SHA-256 must be 64 hexadecimal characters")
    try:
        raw = path.read_bytes()
        document = json.loads(raw)
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise SystemExit(f"cannot read campaign plan {path}: {exc}") from exc
    observed = hashlib.sha256(raw).hexdigest()
    if observed != expected_file_sha256.lower():
        raise SystemExit(
            f"campaign plan file SHA mismatch for {path}: expected "
            f"{expected_file_sha256}, got {observed}"
        )
    if document.get("format") != "rrea_cd_all_physics_10us_campaign_plan_v1":
        raise SystemExit(f"{path}: unsupported campaign plan format")
    if not isinstance(document.get("campaign_id"), str) or not document["campaign_id"]:
        raise SystemExit(f"{path}: campaign_id must be a non-empty string")
    if not isinstance(document.get("cases"), list) or not all(
        isinstance(record, dict) and isinstance(record.get("case_id"), str)
        for record in document.get("cases", [])
    ):
        raise SystemExit(f"{path}: cases must be a list of case records")
    if any(set(record) != CD_CAMPAIGN_CASE_RECORD_KEYS for record in document["cases"]):
        raise SystemExit(f"{path}: campaign case record key set is not exact v1")
    contract = document.get("authenticated_plan_contract")
    if not isinstance(contract, dict):
        raise SystemExit(f"{path}: authenticated_plan_contract is missing")
    if (
        contract.get("format") != "rrea_cd_all_physics_10us_campaign_plan_contract_v1"
        or contract.get("campaign_scope") != CD_ALL_PHYSICS_10US_SCOPE
        or document.get("campaign_scope") != CD_ALL_PHYSICS_10US_SCOPE
        or document.get("observation_label") != CD_ALL_PHYSICS_10US_LABEL
        or document.get("observation_stop_time_s") != CD_ALL_PHYSICS_10US_STOP_TIME_S
        or document.get("all_production_physics_enabled") is not True
        or contract.get("cases") != document.get("cases")
    ):
        raise SystemExit(f"{path}: invalid all-physics campaign plan contract")
    if document.get("plan_contract_sha256") != _canonical_sha256(contract):
        raise SystemExit(f"{path}: campaign plan contract authentication failed")
    expected_roles = (
        {"stage"}
        if document.get("stage") == "restart-resume"
        else {"canonical", "submission_shard"}
    )
    if document.get("plan_role") not in expected_roles:
        raise SystemExit(f"{path}: campaign plan role is invalid for its stage")
    mirrored_fields = (
        "campaign_scope",
        "observation_label",
        "campaign_id",
        "stage",
        "plan_role",
        "cohort",
        "dt_rungs_ns",
        "accepted_dt_ns",
        "max_in_flight",
        "memory_review_evidence",
        "resource_limited_e0_peak_kv_per_m",
        "canonical_simulation_path",
        "cases",
    )
    mismatches = [field for field in mirrored_fields if document.get(field) != contract.get(field)]
    authenticated = document.get("authenticated_inputs")
    signed_input_fields = (
        "geometry_certificate_file_sha256",
        "geometry_certificate_sha256",
        "geometry_transfer_contract_sha256",
        "resume_plan_file_sha256",
        "resume_plan_contract_sha256",
        "canonical_stage_plan_file_sha256",
        "canonical_stage_plan_contract_sha256",
        "statistics_source_e0_scan_plan_file_sha256",
        "statistics_source_e0_scan_plan_contract_sha256",
    )
    if not isinstance(authenticated, dict):
        mismatches.append("authenticated_inputs")
    else:
        mismatches.extend(
            f"authenticated_inputs.{field}"
            for field in signed_input_fields
            if authenticated.get(field) != contract.get(field)
        )
    if mismatches:
        raise SystemExit(
            f"{path}: unsigned campaign-plan mirrors differ from the "
            f"authenticated contract: {sorted(mismatches)}"
        )
    # Reconciliation consumes only values authenticated by the plan-contract
    # hash.  Discard unsigned convenience fields rather than carrying them
    # forward as apparent evidence.
    document["authenticated_inputs"] = {field: contract.get(field) for field in signed_input_fields}
    document["plan_file_sha256"] = observed
    document["plan_path"] = str(path.resolve())
    return document


def _actual_case_campaign_controls(case: dict) -> dict | None:
    provenance = case.get("provenance")
    summary = case.get("summary")
    if not isinstance(provenance, dict) or not isinstance(summary, dict):
        return None
    resolved = provenance.get("resolved_driver_arguments")
    if not isinstance(resolved, dict):
        return None
    artifact_hashes = {
        "canonical_sbatch_sha256": summary.get("canonical_sbatch_sha256"),
        "runner_source_set_sha256": summary.get("runner_source_set_sha256"),
        "warpx_executable_sha256": provenance.get("warpx_executable_sha256"),
        "base_input_sha256": provenance.get("base_input_sha256"),
        "manifest_sha256": provenance.get("manifest_sha256"),
        "field_profile_sha256": provenance.get("field_profile_sha256"),
        "density_profile_sha256": provenance.get("density_profile_sha256"),
        "threshold_profile_sha256": provenance.get("threshold_profile_sha256"),
    }
    try:
        return canonical_cd_campaign_control_contract(resolved, artifact_hashes)
    except ValueError:
        return None


def _planned_campaign_controls_are_authentic(contract: object) -> bool:
    if not isinstance(contract, dict):
        return False
    resolved = contract.get("resolved_driver_arguments")
    artifact_hashes = contract.get("artifact_hashes")
    runtime_exclusions = contract.get("runtime_only_exclusions")
    if (
        not isinstance(resolved, dict)
        or not isinstance(artifact_hashes, dict)
        or runtime_exclusions != list(CD_CAMPAIGN_RUNTIME_ONLY_ARGUMENTS)
    ):
        return False
    reinflated = dict(resolved)
    for key in CD_CAMPAIGN_RUNTIME_ONLY_ARGUMENTS:
        reinflated[key] = None
    try:
        expected = canonical_cd_campaign_control_contract(reinflated, artifact_hashes)
    except (TypeError, ValueError):
        return False
    return expected == contract


def _case_matches_planned_campaign_controls(case: dict, planned: dict) -> bool:
    expected = planned.get("resolved_controls_contract")
    actual = _actual_case_campaign_controls(case)
    return (
        _planned_campaign_controls_are_authentic(expected)
        and actual is not None
        and actual == expected
    )


def _capture_dir(path: Path) -> Path:
    return path if (path / "rrea_reduced.csv").exists() else path / "capture"


def _csv_rows(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        rows = list(reader)
    return list(reader.fieldnames or []), rows


def _command_value(command: list[str], key: str) -> str | None:
    prefix = key + "="
    values = [token[len(prefix) :] for token in command if token.startswith(prefix)]
    if len(values) > 1:
        raise SystemExit(f"command contains duplicate {key} overrides")
    return values[0] if values else None


def _nonzero_columns(rows: list[dict[str, str]], columns: tuple[str, ...]) -> dict[str, float]:
    result = {}
    available = set(rows[0]) if rows else set()
    for column in columns:
        if column not in available:
            continue
        maximum = max(abs(float(row[column] or 0.0)) for row in rows)
        if maximum != 0.0:
            result[column] = maximum
    return result


def _all_physics_10us_audit(
    command: list[str],
    summary: dict,
    reduced_rows: list[dict[str, str]],
) -> dict:
    """Fail closed on any feedback-off or nonphysical campaign control."""

    reasons: list[str] = []
    resolved = summary.get("resolved_driver_arguments")
    runtime_flag_contract = {
        "photon_feedback_enabled": {1},
        "positron_transport_enabled": {1},
        "debug_fixed_source_active": {0},
        "transport_test_mode_active": {0},
    }
    for column, expected in runtime_flag_contract.items():
        try:
            observed = {int(float(row[column])) for row in reduced_rows}
        except (KeyError, TypeError, ValueError):
            observed = set()
        if observed != expected:
            reasons.append(f"RUNTIME_{column.upper()}_CONTRACT_VIOLATION")

    command_values = {}
    for token in command:
        if "=" not in token:
            continue
        key, value = token.split("=", 1)
        command_values.setdefault(key, []).append(value)
    duplicate_keys = sorted(key for key, values in command_values.items() if len(values) != 1)
    if duplicate_keys:
        reasons.append("DUPLICATE_WARPX_CONTROL")
    if any(key in command_values for key in CD_RETIRED_WARPX_PHYSICS_CONTROLS):
        reasons.append("RETIRED_PHYSICS_CONTROL_PRESENT")
    if command_values.get("rrea.debug_transport_sensitivity_enable", ["0"])[-1] != "0":
        reasons.append("TRANSPORT_SENSITIVITY_ENABLED")
    if command_values.get("rrea.photon_feedback", ["1"])[-1] in {"0", "false", "False"}:
        reasons.append("PHOTON_FEEDBACK_CONTROL_DISABLED")
    for key in (
        "rrea.disable_positron_transport",
        "rrea.debug_disable_positron_transport",
    ):
        if command_values.get(key, ["0"])[-1] not in {"0", "false", "False"}:
            reasons.append("POSITRON_TRANSPORT_DISABLED")
    if command_values.get("rrea.enable_positron_transport", ["1"])[-1] in {
        "0",
        "false",
        "False",
    }:
        reasons.append("POSITRON_TRANSPORT_DISABLED")

    # Any enabled debug sensitivity is forbidden, including future photon
    # sensitivity controls not known to this reporter.
    for key, values in command_values.items():
        if not key.startswith("rrea.debug_transport_sensitivity_"):
            continue
        if key == "rrea.debug_transport_sensitivity_enable":
            continue
        try:
            numeric = float(values[-1])
        except ValueError:
            reasons.append("PHYSICS_SENSITIVITY_CONTROL_PRESENT")
        else:
            if numeric != 1.0:
                reasons.append("PHYSICS_SENSITIVITY_CONTROL_PRESENT")

    if isinstance(resolved, dict):
        # Kept for direct helper fixtures; production parse uses provenance.
        if "disable_photon_feedback_sensitivity" in resolved:
            reasons.append("RETIRED_FEEDBACK_OFF_RUNNER_CONTROL_PRESENT")
        if resolved.get("disable_hard_moller_secondaries") is not False:
            reasons.append("HARD_MOLLER_SECONDARIES_DISABLED")
        if resolved.get("native_ion_drift") is not True:
            reasons.append("NATIVE_ION_DRIFT_DISABLED")
    else:
        reasons.append("RESOLVED_DRIVER_ARGUMENTS_MISSING")
    if command_values.get("rrea.debug_disable_hard_moller_secondaries", ["0"])[-1] not in {
        "0",
        "false",
        "False",
    }:
        reasons.append("HARD_MOLLER_SECONDARIES_DISABLED")
    try:
        stop_time_s = float(summary.get("stop_time_s"))
    except (TypeError, ValueError):
        stop_time_s = math.nan
    if not math.isclose(
        stop_time_s,
        CD_ALL_PHYSICS_10US_STOP_TIME_S,
        rel_tol=0.0,
        abs_tol=8.0 * math.ulp(CD_ALL_PHYSICS_10US_STOP_TIME_S),
    ):
        reasons.append("STOP_TIME_NOT_EXACTLY_10US")
    return {
        "passed": not reasons,
        "all_schema6_physics_enabled": not any(
            reason != "STOP_TIME_NOT_EXACTLY_10US" for reason in reasons
        ),
        "exact_10us_observation_window": "STOP_TIME_NOT_EXACTLY_10US" not in reasons,
        "reason_codes": sorted(set(reasons)),
    }


def _flux_at_time(
    series: list[tuple[float, float]],
    target_s: float,
) -> float:
    if not series:
        return math.nan
    time_s, flux = min(series, key=lambda item: abs(item[0] - target_s))
    tolerance = max(1.0e-12, 64.0 * math.ulp(target_s))
    return flux if abs(time_s - target_s) <= tolerance else math.nan


def _is_exact_10us_output_time(value: object) -> bool:
    """Allow accumulated floating-point time noise around the 10 us target."""

    try:
        observed = float(value)
    except (TypeError, ValueError):
        return False
    return (
        math.isfinite(observed)
        and abs(observed - CD_ALL_PHYSICS_10US_STOP_TIME_S)
        <= CD_ALL_PHYSICS_10US_OUTPUT_TIME_TOLERANCE_S
    )


def all_physics_8_9_10us_flux_summary(
    series: list[tuple[float, float]],
) -> dict:
    """Return descriptive late-window growth; this is deliberately not a gate."""

    fluxes = {
        label: _flux_at_time(series, time_s)
        for label, time_s in (
            ("8us", 8.0e-6),
            ("9us", 9.0e-6),
            ("10us", 10.0e-6),
        )
    }

    def fractional_change(first: float, second: float) -> float:
        return (
            (second - first) / first
            if math.isfinite(first) and math.isfinite(second) and first != 0.0
            else math.nan
        )

    return {
        "signed_local_runaway_downstream_flux": fluxes,
        "fractional_growth_8us_to_9us": fractional_change(fluxes["8us"], fluxes["9us"]),
        "fractional_growth_9us_to_10us": fractional_change(fluxes["9us"], fluxes["10us"]),
        "downstream_primary_flux_positive_before_10us": any(
            time_s < CD_ALL_PHYSICS_10US_STOP_TIME_S and flux > 0.0 for time_s, flux in series
        ),
        "all_requested_times_present": all(math.isfinite(value) for value in fluxes.values()),
        "interpretation": (
            "descriptive all-physics growth; continued growth can reflect "
            "early photon/positron-mediated feedback and is not a rejection gate"
        ),
    }


def _aggregate_process_context(final_row: dict[str, str]) -> dict:
    context = {}
    for group, columns in AGGREGATE_PROCESS_CONTEXT_COLUMNS.items():
        values = {}
        for column in columns:
            if column not in final_row:
                raise ValueError(f"missing required reduced-CSV column {column!r}")
            try:
                value = float(final_row[column])
            except (TypeError, ValueError) as exc:
                raise ValueError(
                    f"required reduced-CSV column {column!r} is not numeric"
                ) from exc
            if not math.isfinite(value) or value < 0.0:
                raise ValueError(
                    f"required reduced-CSV column {column!r} must be finite and nonnegative"
                )
            values[column] = value
        context[group] = values
    return {
        "groups": context,
        "causal_interpretation_permitted": False,
        "note": "aggregate counters are non-causal context, not a feedback coefficient",
    }


# These fields change where/how a continuation writes, or identify one random
# realization, but do not alter the shared physics/execution contract used to
# decide whether realization-level results may be pooled.  Every exclusion is
# explicit so new argparse fields fail into the comparison contract by default.
DRIVER_CONTRACT_EXCLUSIONS = (
    "output_dir",
    "run_root",
    "overwrite_output",
    "restart_checkpoint",
    "checkpoint_prefix",
    "checkpoint_interval",
    "resolved_restart_checkpoint",
    "seed_realization_id",
    "transport_rng_seed",
    # Comparison axes are retained as first-class CONTRACT_FIELDS in
    # rrea_cd_report_analysis; excluding them here lets that layer omit only
    # the one axis intentionally varied by a timestep or geometry comparison.
    "e0_peak_kv_per_m",
    "dt_s",
    "domain_radius_m",
    "n_cell_r",
    "n_cell_z",
    "field_taper_r_start_m",
    "field_taper_r_end_m",
    "stop_time_s",
    "max_step",
    "effective_max_step",
    "render_output",
    "remote_render",
)

# A dt/geometry certificate is intentionally transferable across E0 and the
# comparison geometry.  These resolved arguments are either comparison axes,
# continuation bookkeeping, or deterministic consequences of E0 (notably the
# strict ceilings and plane locations); everything else remains hash-bound.
TRANSFER_DRIVER_EXCLUSIONS = set(DRIVER_CONTRACT_EXCLUSIONS) | {
    "cd_plane_z_m",
    "max_electron_macros",
    "max_photon_macros",
    "max_positron_macros",
    "cd_seed_escalation_reason",
    "cd_seed_escalation_200k",
    "cd_seed_design",
    "macro_count",
    "injected_real_electrons",
}


def _normalized_run_contract(provenance: dict) -> dict:
    """Hash the authenticated resolved-driver contract used by this run."""

    resolved = provenance.get("resolved_driver_arguments")
    if not isinstance(resolved, dict):
        raise SystemExit("resolved_driver_arguments must be an object")
    normalized_driver = {
        key: value
        for key, value in sorted(resolved.items())
        if key not in DRIVER_CONTRACT_EXCLUSIONS
    }
    payload = {
        "format": "rrea_cd_normalized_run_contract_v1",
        "contract_basis": "authenticated_normalized_resolved_driver_arguments",
        "normalized_driver_contract": normalized_driver,
        "explicit_driver_exclusions": list(DRIVER_CONTRACT_EXCLUSIONS),
    }
    return {**payload, "run_contract_sha256": _canonical_sha256(payload)}


def _transfer_contract(summary: dict, provenance: dict, run_contract: dict) -> dict:
    normalized = run_contract["normalized_driver_contract"]
    transferable_driver = {
        key: value for key, value in normalized.items() if key not in TRANSFER_DRIVER_EXCLUSIONS
    }
    payload = {
        "format": "rrea_cd_transfer_contract_v1",
        "transport_model": summary.get("transport_model"),
        "manifest_sha256": summary.get("interaction_table_manifest_sha256"),
        "base_input_sha256": summary.get("base_input_sha256"),
        "warpx_executable_sha256": provenance.get("warpx_executable_sha256"),
        "runner_source_set_sha256": provenance.get("runner_source_set_sha256"),
        "canonical_sbatch_sha256": provenance.get("canonical_sbatch_sha256"),
        "field_profile_sha256": summary.get("profiles", {}).get("field_profile_sha256"),
        "density_profile_sha256": summary.get("profiles", {}).get("density_profile_sha256"),
        "threshold_profile_sha256": summary.get("profiles", {}).get("threshold_profile_sha256"),
        "domain_height_m": summary.get("domain_height_m"),
        "n_cell_z": summary.get("n_cell_z"),
        "seed_source_model": summary.get("seed_source_model"),
        "source_statistical_design": (
            "unit_weight_conditioned_7p2mev_stratified_quantiles"
            if summary.get("seed_source_model") == "coleman_dwyer_7p2mev"
            else summary.get("seed_source_model")
        ),
        "seed_permutation": summary.get("cd_seed_permutation"),
        "source_radius_m": summary.get("source_radius_m"),
        "ranks": summary.get("ranks"),
        "cpus_per_rank": summary.get("cpus_per_rank"),
        "transferable_driver_contract": transferable_driver,
    }
    return {**payload, "transfer_contract_sha256": _canonical_sha256(payload)}


def _authenticated_transfer_contract(value: object) -> dict:
    if not isinstance(value, dict) or value.get("format") != "rrea_cd_transfer_contract_v1":
        raise SystemExit("C&D case is missing its production transfer contract")
    body = {key: entry for key, entry in value.items() if key != "transfer_contract_sha256"}
    if value.get("transfer_contract_sha256") != _canonical_sha256(body):
        raise SystemExit("C&D transfer contract authentication failed")
    return value


def _latest_attempt_status(cap: Path) -> dict:
    try:
        attempts = sorted(
            (cap / "command_attempts").glob("attempt_*.json"),
            key=lambda path: int(path.stem.split("_")[-1]),
        )
    except ValueError:
        return {
            "clean_exit": False,
            "latest_attempt_authenticated": False,
            "reason": "MALFORMED_ATTEMPT_FILENAME",
        }
    if not attempts:
        return {
            "clean_exit": False,
            "latest_attempt_authenticated": False,
            "reason": "MISSING_ATTEMPT_RECORD",
        }
    history: list[dict] = []
    history_authenticated = True
    for ordinal, attempt_path in enumerate(attempts, start=1):
        exit_path = attempt_path.with_name(f"exit_{ordinal:04d}.json")
        try:
            attempt_payload = json.loads(attempt_path.read_text(encoding="utf-8"))
            historical_exit = json.loads(exit_path.read_text(encoding="utf-8"))
            reference = Path(str(historical_exit.get("attempt_record", "")))
            reference_matches = (
                not reference.is_absolute()
                and reference.as_posix()
                == f"command_attempts/{attempt_path.name}"
                and (cap / reference).resolve() == attempt_path.resolve()
            )
            authenticated = (
                attempt_path.name == f"attempt_{ordinal:04d}.json"
                and attempt_payload.get("attempt") == ordinal
                and reference_matches
                and historical_exit.get("attempt_record_sha256") == sha256_file(attempt_path)
            )
        except (OSError, UnicodeDecodeError, json.JSONDecodeError, TypeError):
            authenticated = False
            historical_exit = {}
        history_authenticated = history_authenticated and authenticated
        history.append(
            {
                "attempt": ordinal,
                "attempt_record": str(attempt_path),
                "attempt_record_sha256": (
                    sha256_file(attempt_path) if attempt_path.is_file() else None
                ),
                "exit_returncode": historical_exit.get("returncode"),
                "authenticated": authenticated,
            }
        )
    latest = attempts[-1]
    try:
        attempt = json.loads(latest.read_text(encoding="utf-8"))
        ordinal = int(latest.stem.split("_")[-1])
        if attempt.get("attempt") != ordinal:
            raise ValueError("attempt ordinal mismatch")
        exit_payload = json.loads((cap / "command_exit.json").read_text(encoding="utf-8"))
        reference_text = str(exit_payload.get("attempt_record", ""))
        referenced = Path(reference_text)
        latest_matches = (
            not referenced.is_absolute()
            and referenced.as_posix() == f"command_attempts/{latest.name}"
            and (cap / referenced).resolve() == latest.resolve()
        )
        attempt_digest_matches = exit_payload.get("attempt_record_sha256") == sha256_file(latest)
        per_attempt_exit = latest.with_name(f"exit_{ordinal:04d}.json")
        per_attempt_payload = json.loads(per_attempt_exit.read_text(encoding="utf-8"))
        exits_match = per_attempt_payload == exit_payload and attempt_digest_matches
    except (OSError, UnicodeDecodeError, json.JSONDecodeError, TypeError, ValueError):
        return {
            "clean_exit": False,
            "latest_attempt_authenticated": False,
            "reason": "MALFORMED_OR_MISSING_LATEST_ATTEMPT_EXIT",
            "latest_attempt_record": str(latest),
        }
    in_progress = (cap / "command_in_progress.json").exists()
    clean = (
        latest_matches and exits_match and not in_progress and exit_payload.get("returncode") == 0
    )
    finalization_path = cap / "run_finalized.json"
    finalization_authenticated = False
    if finalization_path.is_file():
        try:
            finalization = json.loads(finalization_path.read_text(encoding="utf-8"))
            finalization_authenticated = (
                finalization.get("format") == "rrea_run_finalized_v2"
                and Path(str(finalization.get("attempt_record", ""))).name == latest.name
                and finalization.get("attempt_record_sha256") == sha256_file(latest)
            )
        except (OSError, UnicodeDecodeError, json.JSONDecodeError, TypeError):
            finalization_authenticated = False
    return {
        "clean_exit": clean,
        "latest_attempt_authenticated": latest_matches and exits_match and not in_progress,
        "latest_attempt_record": str(latest),
        "latest_attempt_sha256": sha256_file(latest),
        "attempt_count": len(attempts),
        "attempt_history_authenticated": history_authenticated,
        "attempt_history": history,
        "command_in_progress_present": in_progress,
        "finalization_marker_present": finalization_path.is_file(),
        "finalization_authenticated_to_latest_attempt": finalization_authenticated,
        "reason": None if clean else "LATEST_ATTEMPT_NOT_CLEANLY_COMPLETED",
    }


def _require_summary_command_consistency(
    cap: Path,
    summary: dict,
    provenance: dict,
    *,
    e0_v_per_m: float,
    dt_s: float,
) -> None:
    resolved = provenance["resolved_driver_arguments"]
    checks = {
        "e0_peak_kv_per_m": (summary.get("e0_peak_kv_per_m"), e0_v_per_m / 1e3),
        "dt_s": (summary.get("dt_s"), dt_s),
        "ranks": (summary.get("ranks"), resolved.get("ranks")),
        "cpus_per_rank": (
            summary.get("cpus_per_rank"),
            resolved.get("cpus_per_rank"),
        ),
        "seed_realization_id": (
            summary.get("seed_realization_id"),
            resolved.get("seed_realization_id"),
        ),
        "transport_rng_seed": (
            summary.get("transport_rng_seed"),
            resolved.get("transport_rng_seed"),
        ),
    }
    mismatches = {
        name: {"summary": observed, "command": expected}
        for name, (observed, expected) in checks.items()
        if observed != expected
    }
    if mismatches:
        raise SystemExit(f"{cap}: summary/command run-contract mismatch: {mismatches}")


def _final_spatial_moments(cap: Path) -> dict[str, float] | None:
    path = cap / "rrea_video" / "particle_moments.csv"
    if not path.is_file():
        return None
    _, rows = _csv_rows(path)
    required = {"write_index", "time_s", "mean_z_m", "rms_z_m", "rms_r_m"}
    if not rows or not required.issubset(rows[0]):
        return None
    latest = max(rows, key=lambda row: (float(row["time_s"]), int(row["write_index"])))
    latest_time_s = float(latest["time_s"])
    if not _is_exact_10us_output_time(latest_time_s):
        return None
    result = {
        "time_s": latest_time_s,
        "axial_centroid_m": float(latest["mean_z_m"]),
        "axial_rms_m": float(latest["rms_z_m"]),
        "radial_rms_m": float(latest["rms_r_m"]),
    }
    return result if all(math.isfinite(value) for value in result.values()) else None


def _validate_cd_source(cap: Path, summary: dict, provenance: dict) -> dict:
    errors: list[str] = []
    model = summary.get("seed_source_model")
    macro_count = summary.get("macro_count")
    injected = summary.get("injected_real_electrons")
    design = summary.get("cd_seed_design")
    reason = summary.get("cd_seed_escalation_reason")
    if model != "coleman_dwyer_7p2mev":
        errors.append("seed_source_model_not_coleman_dwyer_7p2mev")
    if summary.get("cd_seed_permutation") != "splitmix64_fisher_yates_v1":
        errors.append("seed_permutation_contract_not_splitmix64_fisher_yates_v1")
    try:
        expected_design = cd_seed_design(int(macro_count), reason)
    except (TypeError, ValueError):
        errors.append("seed_macro_count_not_100k_or_labeled_200k")
    else:
        if design != expected_design:
            errors.append("seed_design_does_not_match_approved_seed_contract")
    try:
        if float(injected) != float(macro_count):
            errors.append("macro_count_and_injected_physical_electrons_differ")
    except (TypeError, ValueError):
        errors.append("invalid_injected_physical_electron_count")
    if not math.isclose(
        float(summary.get("source_radius_m", math.nan)),
        SOURCE_RADIUS_M,
        rel_tol=0.0,
        abs_tol=1.0e-12,
    ):
        errors.append("source_radius_not_42m")
    if float(summary.get("seed_time_window_s", math.nan)) != 0.0:
        errors.append("seed_injection_not_simultaneous")
    if summary.get("population_target_electron_macros") != 0:
        errors.append("adaptive_population_resampling_not_disabled")
    if not summary.get("cd_plane_diagnostics"):
        errors.append("cd_plane_diagnostics_not_enabled")
    if not math.isclose(
        float(summary.get("cd_plane_output_interval_s", math.nan)),
        1.0e-8,
        rel_tol=0.01,
        abs_tol=1.0e-18,
    ):
        errors.append("cd_plane_output_interval_not_approximately_10ns_contract")

    schedule_path = cap / "profiled_video_seed_schedule.csv"
    if not schedule_path.is_file():
        errors.append("missing_seed_schedule")
        schedule_rows: list[dict[str, str]] = []
    else:
        _, schedule_rows = _csv_rows(schedule_path)
        expected_schedule_sha = provenance.get("seed_schedule_sha256")
        if expected_schedule_sha is None or sha256_file(schedule_path) != expected_schedule_sha:
            errors.append("seed_schedule_sha256_mismatch_or_missing")
    if isinstance(macro_count, int) and len(schedule_rows) != macro_count:
        errors.append("seed_schedule_row_count_mismatch")
    fixed_source_z_m = None
    if schedule_rows:
        checks = {
            "seed_weights_not_unit": any(
                float(row.get("weight_real_electrons", "nan")) != 1.0
                or float(row.get("represented_real_electrons", "nan")) != 1.0
                for row in schedule_rows
            ),
            "seed_times_not_simultaneous": any(
                float(row.get("time_s", "nan")) != 0.0 for row in schedule_rows
            ),
            "seed_radius_contract_mismatch": any(
                not math.isclose(
                    float(row.get("source_radius_m", "nan")),
                    SOURCE_RADIUS_M,
                    rel_tol=0.0,
                    abs_tol=1.0e-12,
                )
                for row in schedule_rows
            ),
            "seed_energy_outside_schema6_range": any(
                not 1.0e3 <= float(row.get("kinetic_energy_eV", "nan")) <= 1.0e10
                for row in schedule_rows
            ),
            "seed_direction_contract_mismatch": any(
                row.get("source_region") != "coleman_dwyer_fixed_z_disk"
                or row.get("direction_model") != "coleman_dwyer_positive_z"
                or float(row.get("ux", "nan")) != 0.0
                or float(row.get("uy", "nan")) != 0.0
                or float(row.get("uz", "nan")) <= 0.0
                for row in schedule_rows
            ),
            "seed_energy_momentum_contract_mismatch": any(
                not math.isclose(
                    float(row.get("uz", "nan")),
                    proper_velocity_from_kinetic_energy(float(row.get("kinetic_energy_eV", "nan"))),
                    rel_tol=2.0e-15,
                    abs_tol=1.0e-15,
                )
                for row in schedule_rows
            ),
            "seed_species_or_generation_contract_mismatch": any(
                row.get("species_id") != "1" or row.get("generation_id") != "0"
                for row in schedule_rows
            ),
        }
        errors.extend(name for name, failed in checks.items() if failed)
        z_values = {row.get("z_m") for row in schedule_rows}
        if len(z_values) != 1:
            errors.append("seed_altitude_not_fixed")
        else:
            try:
                fixed_source_z_m = float(next(iter(z_values)))
            except (TypeError, ValueError):
                errors.append("seed_altitude_not_finite")
            else:
                if not math.isfinite(fixed_source_z_m):
                    errors.append("seed_altitude_not_finite")
                    fixed_source_z_m = None
        expected_z = summary.get("above_threshold_region", {}).get("injection_z_m")
        if (
            expected_z is None
            or len(z_values) != 1
            or not math.isclose(
                float(next(iter(z_values))),
                float(expected_z),
                rel_tol=0.0,
                abs_tol=1.0e-12,
            )
        ):
            errors.append("seed_altitude_differs_from_reported_injection_altitude")
        if isinstance(macro_count, int) and len(schedule_rows) == macro_count:
            source_geometry_mismatch = False
            for index, row in enumerate(schedule_rows):
                x_m, y_m, r_m, _, phi_rad = deterministic_source_point(
                    index, macro_count, SOURCE_RADIUS_M
                )
                expected_values = (x_m, y_m, r_m, phi_rad)
                stored_values = tuple(
                    float(row.get(column, "nan")) for column in ("x_m", "y_m", "r_m", "phi_rad")
                )
                if int(row.get("macro_index", -1)) != index or any(
                    stored != expected
                    for stored, expected in zip(stored_values, expected_values, strict=True)
                ):
                    source_geometry_mismatch = True
                    break
            if source_geometry_mismatch:
                errors.append("seed_disk_geometry_or_order_mismatch")
        if (
            isinstance(macro_count, int)
            and len(schedule_rows) == macro_count
            and isinstance(summary.get("seed_realization_id"), int)
        ):
            expected_energies = conditioned_exponential_seed_energies(
                macro_count, realization_id=summary["seed_realization_id"]
            )
            if any(
                float(row.get("kinetic_energy_eV", "nan")) != expected
                for row, expected in zip(schedule_rows, expected_energies, strict=True)
            ):
                errors.append("seed_energy_quantiles_or_permutation_mismatch")
    return {
        "passed": not errors,
        "reason_codes": errors,
        "seed_design": design,
        "seed_count": macro_count,
        "schedule_sha256": provenance.get("seed_schedule_sha256"),
        "fixed_source_z_m": fixed_source_z_m,
        "fixed_source_altitude_m": (
            fixed_source_z_m + ALTITUDE_AT_Z0_M if fixed_source_z_m is not None else None
        ),
    }


def profiles_for_case(case: dict) -> dict:
    metadata = case["summary"].get("profiles", {})
    profiles = {}
    for label, loader in (
        ("field", load_field_profile),
        ("density", load_density_ratio_profile),
        ("threshold", load_threshold_profile),
    ):
        path = Path(metadata.get(f"{label}_profile_path", ""))
        profile = loader(path) if path.is_file() else loader()
        expected = metadata.get(f"{label}_profile_sha256")
        if profile.sha256 != expected:
            raise SystemExit(
                f"{case['run_dir']}: {label} profile SHA mismatch: "
                f"metadata {expected}, loaded {profile.sha256}"
            )
        profiles[label] = profile
    try:
        profiles["threshold_validation"] = validate_density_scaled_threshold_profile(
            profiles["density"], profiles["threshold"]
        )
    except ValueError as exc:
        raise SystemExit(f"{case['run_dir']}: invalid 284*n threshold profile: {exc}") from exc
    return profiles


def parse_case(run_dir: Path) -> dict | None:
    """Read immutable prelaunch provenance plus any completed diagnostics."""
    cap = _capture_dir(run_dir)
    if not (cap / "command.json").exists() or not (cap / "rrea_reduced.csv").exists():
        print(f"[skip] incomplete run dir (no command.json/reduced csv): {cap}", file=sys.stderr)
        return None
    attempt_status = _latest_attempt_status(cap)
    latest_attempt = attempt_status.get("latest_attempt_record")
    command_path = (
        Path(latest_attempt)
        if isinstance(latest_attempt, str) and Path(latest_attempt).is_file()
        else cap / "command.json"
    )
    command_payload = json.loads(command_path.read_text())
    command = (
        command_payload.get("command", []) if isinstance(command_payload, dict) else command_payload
    )
    provenance = command_payload.get("metadata", {}) if isinstance(command_payload, dict) else {}
    source_git = command_payload.get("git", {}) if isinstance(command_payload, dict) else {}
    if not isinstance(provenance.get("resolved_driver_arguments"), dict):
        raise SystemExit(f"{cap}/command.json lacks resolved_driver_arguments provenance")
    e0_text = _command_value(command, "rrea.profile_e0_peak_v_per_m")
    dt_text = _command_value(command, "warpx.const_dt")
    e0_v = float(e0_text) if e0_text is not None else None
    dt_s = float(dt_text) if dt_text is not None else None
    if e0_v is None or dt_s is None:
        raise SystemExit(f"{cap}/command.json lacks E0/dt tokens")
    summary_path = cap / "profiled_video_capture_summary.json"
    if not summary_path.exists():
        print(
            f"[skip] incomplete run dir (no {summary_path.name}): {cap}",
            file=sys.stderr,
        )
        return None
    summary = json.loads(summary_path.read_text())
    if summary.get("status") != "completed":
        print(f"[skip] run status is not completed: {cap}", file=sys.stderr)
        return None
    _, reduced_rows = _csv_rows(cap / "rrea_reduced.csv")
    if not reduced_rows:
        raise SystemExit(f"{cap}/rrea_reduced.csv has no rows")
    try:
        final_reduced_row = max(
            reduced_rows,
            key=lambda row: (float(row["time_s"]), int(float(row["step"]))),
        )
        final_reduced_time_s = float(final_reduced_row["time_s"])
        final_reduced_step = int(float(final_reduced_row["step"]))
    except (KeyError, TypeError, ValueError) as exc:
        raise SystemExit(f"{cap}: reduced CSV lacks valid final step/time") from exc
    all_physics_audit = _all_physics_10us_audit(
        command,
        {
            **summary,
            "resolved_driver_arguments": provenance.get("resolved_driver_arguments", {}),
        },
        reduced_rows,
    )
    if not all_physics_audit["passed"]:
        raise SystemExit(
            f"{cap}: inadmissible all-physics 10 us case: {all_physics_audit['reason_codes']}"
        )
    resample_activity = _nonzero_columns(reduced_rows, RESAMPLE_ACTIVITY_COLUMNS)
    clean_exit = bool(attempt_status["clean_exit"])
    expected_seed_count = summary.get("macro_count")
    try:
        final_injected_macro_count = int(float(final_reduced_row["injected_macro_count"]))
        final_injected_physical_weight = float(final_reduced_row["injected_physical_weight"])
        final_next_seed_event = int(float(final_reduced_row["next_seed_event"]))
        final_native_seed_particle_count = int(
            float(final_reduced_row["native_seed_particle_count"])
        )
        actual_source_injection_complete = (
            isinstance(expected_seed_count, int)
            and final_injected_macro_count == expected_seed_count
            and final_next_seed_event == expected_seed_count
            and final_injected_physical_weight == float(expected_seed_count)
            and final_native_seed_particle_count >= 0
        )
    except (KeyError, TypeError, ValueError):
        final_injected_macro_count = None
        final_injected_physical_weight = None
        final_next_seed_event = None
        final_native_seed_particle_count = None
        actual_source_injection_complete = False

    required_hashes = {
        "manifest_sha256": summary.get("interaction_table_manifest_sha256"),
        "base_input_sha256": summary.get("base_input_sha256"),
        "field_profile_sha256": summary.get("profiles", {}).get("field_profile_sha256"),
        "density_profile_sha256": summary.get("profiles", {}).get("density_profile_sha256"),
        "threshold_profile_sha256": summary.get("profiles", {}).get("threshold_profile_sha256"),
        "warpx_executable_sha256": summary.get("warpx_executable_sha256"),
        "runner_source_set_sha256": summary.get("runner_source_set_sha256"),
        "canonical_sbatch_sha256": provenance.get("canonical_sbatch_sha256"),
    }
    bad_hashes = [
        name
        for name, digest in required_hashes.items()
        if not isinstance(digest, str)
        or len(digest) != 64
        or any(char not in "0123456789abcdef" for char in digest.lower())
    ]
    if bad_hashes:
        raise SystemExit(f"{cap}: missing/malformed provenance hashes {bad_hashes}")
    for name in ("seed_schedule_sha256", "frame_schedule_sha256"):
        digest = summary.get(name)
        if (
            not isinstance(digest, str)
            or len(digest) != 64
            or any(char not in "0123456789abcdef" for char in digest.lower())
        ):
            raise SystemExit(f"{cap}: missing/malformed {name}")
    consistency_pairs = (
        ("manifest", required_hashes["manifest_sha256"], provenance.get("manifest_sha256")),
        ("base input", required_hashes["base_input_sha256"], provenance.get("base_input_sha256")),
        (
            "field profile",
            required_hashes["field_profile_sha256"],
            provenance.get("field_profile_sha256"),
        ),
        (
            "density profile",
            required_hashes["density_profile_sha256"],
            provenance.get("density_profile_sha256"),
        ),
        (
            "threshold profile",
            required_hashes["threshold_profile_sha256"],
            provenance.get("threshold_profile_sha256"),
        ),
        (
            "WarpX executable",
            required_hashes["warpx_executable_sha256"],
            provenance.get("warpx_executable_sha256"),
        ),
        (
            "runner source set",
            required_hashes["runner_source_set_sha256"],
            provenance.get("runner_source_set_sha256"),
        ),
        (
            "canonical sbatch",
            required_hashes["canonical_sbatch_sha256"],
            provenance.get("canonical_sbatch_sha256"),
        ),
        (
            "seed schedule",
            summary.get("seed_schedule_sha256"),
            provenance.get("seed_schedule_sha256"),
        ),
        (
            "frame schedule",
            summary.get("frame_schedule_sha256"),
            provenance.get("frame_schedule_sha256"),
        ),
    )
    for label, summary_digest, command_digest in consistency_pairs:
        if summary_digest != command_digest:
            raise SystemExit(f"{cap}: {label} hash differs between command provenance and summary")
    _require_summary_command_consistency(
        cap,
        summary,
        provenance,
        e0_v_per_m=e0_v,
        dt_s=dt_s,
    )
    if summary.get("transport_model") != SCHEMA6_TRANSPORT_MODEL:
        raise SystemExit(f"{cap}: not the frozen schema-6 transport model")
    if not any(
        math.isclose(
            e0_v / 1.0e3,
            field,
            rel_tol=0.0,
            abs_tol=1.0e-12,
        )
        for field in CD_ALL_PHYSICS_10US_E0_KV_PER_M
    ):
        raise SystemExit(f"{cap}: E0={e0_v / 1.0e3:g} kV/m is outside {CD_ALL_PHYSICS_10US_SCOPE}")
    source_model = summary.get("seed_source_model")
    if source_model == "coleman_dwyer_7p2mev":
        case_kind = "coleman_dwyer"
        source_contract = _validate_cd_source(cap, summary, provenance)
        if not source_contract["passed"]:
            raise SystemExit(f"{cap}: inadmissible C&D source: {source_contract['reason_codes']}")
    else:
        raise SystemExit(
            f"{cap}: {CD_ALL_PHYSICS_10US_SCOPE} requires seed_source_model='coleman_dwyer_7p2mev'"
        )

    realization = summary.get("seed_realization_id")
    if not isinstance(realization, int) or realization < 0:
        raise SystemExit(f"{cap}: invalid seed_realization_id {realization!r}")
    rng_seed = _command_value(command, "rrea.rng_seed")
    expected_rng_seed = 7_000_001 + realization
    if rng_seed is None or int(rng_seed) != expected_rng_seed:
        raise SystemExit(
            f"{cap}: transport RNG seed does not match the {case_kind} realization contract"
        )
    cohort_name = cd_all_physics_cohort_name(realization, int(summary.get("macro_count")))
    run_contract = _normalized_run_contract(provenance)
    transfer_contract = _transfer_contract(summary, provenance, run_contract)
    signature = (
        round(e0_v / 1e3, 9),
        dt_s,
        summary.get("domain_radius_m"),
        summary.get("domain_height_m"),
        summary.get("n_cell_r"),
        summary.get("n_cell_z"),
        summary.get("stop_time_s"),
        summary.get("seed_source_model"),
        cohort_name,
        summary.get("macro_count"),
        summary.get("injected_real_electrons"),
        summary.get("source_radius_m"),
        summary.get("cd_seed_design"),
        summary.get("cd_seed_permutation"),
        tuple(summary.get("cd_plane_z_m", [])),
        summary.get("cd_plane_output_interval_s"),
        summary.get("field_taper_r_start_m"),
        summary.get("field_taper_r_end_m"),
        tuple(sorted(required_hashes.items())),
        run_contract["run_contract_sha256"],
    )
    try:
        aggregate_process_context = _aggregate_process_context(final_reduced_row)
    except ValueError as exc:
        raise SystemExit(f"{cap}/rrea_reduced.csv: {exc}") from exc
    return {
        "run_dir": cap,
        "case_kind": case_kind,
        "e0_kv": e0_v / 1e3,
        "dt_s": dt_s,
        "summary": summary,
        "provenance": provenance,
        "source_git": source_git,
        "reduced_rows": reduced_rows,
        "all_physics_audit": all_physics_audit,
        "aggregate_process_context": aggregate_process_context,
        "resample_activity": resample_activity,
        "source_contract": source_contract,
        "population_policy": _command_value(command, "rrea.population_ceiling_policy"),
        "clean_exit": clean_exit,
        "attempt_status": attempt_status,
        "final_reduced_time_s": final_reduced_time_s,
        "final_reduced_step": final_reduced_step,
        "actual_source_injection_complete": actual_source_injection_complete,
        "final_source_injection_counters": {
            "injected_macro_count": final_injected_macro_count,
            "injected_physical_weight": final_injected_physical_weight,
            "next_seed_event": final_next_seed_event,
            "native_seed_particle_count": final_native_seed_particle_count,
        },
        "final_spatial_moments": _final_spatial_moments(cap),
        # Populated only after the exact plane-v1 file is validated and its
        # signed radial moments are reduced in summarize_group.
        "plane_crossing_spatial_moments": None,
        "realization_id": realization,
        "run_contract": run_contract,
        "transfer_contract": transfer_contract,
        "group_signature": signature,
    }


def _validated_plane_blocks(path: Path, expected_altitudes_m: list[float]):
    """Yield validated plane-v1 write blocks without retaining the time series."""

    if not path.exists():
        return
    if not expected_altitudes_m:
        raise SystemExit(f"{path}: run summary has no configured plane sequence")
    plane_count = len(expected_altitudes_m)
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        if list(reader.fieldnames or []) != list(CD_PLANE_FLUX_V1_HEADER):
            raise SystemExit(f"{path}: header is not exact rrea_cd_plane_flux v1")
        previous: tuple[int, float] | None = None
        previous_cumulative: dict[tuple[int, str], float] = {}
        block_index = 0
        while True:
            block = []
            for _ in range(plane_count):
                try:
                    block.append(next(reader))
                except StopIteration:
                    break
            if not block:
                if block_index == 0:
                    raise SystemExit(f"{path}: no plane-flux data blocks")
                break
            if len(block) != plane_count:
                raise SystemExit(f"{path}: incomplete final plane write block")
            signatures = {(row["write_index"], row["step"], row["time_s"]) for row in block}
            if len(signatures) != 1:
                raise SystemExit(
                    f"{path}: block {block_index} does not share write_index/step/time"
                )
            try:
                write_index = int(block[0]["write_index"])
                step = int(block[0]["step"])
                time_s = float(block[0]["time_s"])
            except ValueError as exc:
                raise SystemExit(f"{path}: malformed block index/step/time") from exc
            if write_index != block_index or not math.isfinite(time_s):
                raise SystemExit(f"{path}: non-contiguous write index or non-finite time")
            if previous is not None and (step, time_s) < previous:
                raise SystemExit(f"{path}: plane write blocks are not step/time ordered")
            previous = (step, time_s)
            for plane_index, (row, expected_altitude) in enumerate(
                zip(block, expected_altitudes_m, strict=True)
            ):
                try:
                    row_plane_index = int(row["plane_index"])
                    altitude_m = float(row["altitude_m"])
                except ValueError as exc:
                    raise SystemExit(f"{path}: malformed plane row") from exc
                if row["format_version"] != "1" or row_plane_index != plane_index:
                    raise SystemExit(f"{path}: invalid format or plane-index sequence")
                if not math.isfinite(altitude_m):
                    raise SystemExit(f"{path}: non-finite plane altitude")
                if not math.isclose(
                    altitude_m,
                    expected_altitude,
                    rel_tol=0.0,
                    abs_tol=max(1.0e-9, 16.0 * math.ulp(expected_altitude)),
                ):
                    raise SystemExit(f"{path}: plane altitude sequence differs from run config")
                try:
                    validate_cd_plane_flux_diagnostics(
                        row,
                        plane_index=plane_index,
                        previous_cumulative=previous_cumulative,
                    )
                except ValueError as exc:
                    raise SystemExit(
                        f"{path}: invalid plane diagnostic value at plane "
                        f"{plane_index}, write {write_index}: {exc}"
                    ) from exc
            yield block
            block_index += 1


def _plane_rows(path: Path, expected_altitudes_m: list[float]) -> list[dict[str, str]]:
    """Materialize validated rows for focused tests and small ad-hoc callers."""

    return [row for block in _validated_plane_blocks(path, expected_altitudes_m) for row in block]


def _plane_flux_reduction(path: Path, expected_altitudes_m: list[float]) -> dict[str, object]:
    """Reduce a production plane file to its final block and compact time series."""

    final_rows: list[dict[str, str]] = []
    final_write: tuple[int, int, float] | None = None
    downstream_series: list[tuple[float, float]] = []
    max_field_perturbation = math.nan
    for block in _validated_plane_blocks(path, expected_altitudes_m):
        final_rows = block
        final_write = (
            int(block[0]["write_index"]),
            int(block[0]["step"]),
            float(block[0]["time_s"]),
        )
        downstream = block[-1]
        downstream_series.append(
            (
                float(downstream["time_s"]),
                float(downstream["local_runaway_up_weight"])
                - float(downstream["local_runaway_down_weight"]),
            )
        )
        block_max = max(float(row["core_field_perturbation_fraction"]) for row in block)
        max_field_perturbation = (
            block_max
            if not math.isfinite(max_field_perturbation)
            else max(max_field_perturbation, block_max)
        )
    return {
        "final_rows": final_rows,
        "final_write": final_write,
        "downstream_series": downstream_series,
        "max_abs_core_field_perturbation_fraction": max_field_perturbation,
    }


def signed_plane_multiplier(rows: list[dict[str, str]]) -> tuple[float, list[dict[str, float]]]:
    """Endpoint multiplication from one complete final cumulative write."""
    if not rows:
        return math.nan, []
    final_write = max(int(row["write_index"]) for row in rows)
    latest = {
        int(row["plane_index"]): row for row in rows if int(row["write_index"]) == final_write
    }
    planes = []
    for plane_index, row in latest.items():
        net_by_selection = {
            "all_tracked": float(row.get("all_tracked_up_weight", row["local_runaway_up_weight"]))
            - float(
                row.get(
                    "all_tracked_down_weight",
                    row["local_runaway_down_weight"],
                )
            ),
            "local_runaway": float(row["local_runaway_up_weight"])
            - float(row["local_runaway_down_weight"]),
            "e_ge_1mev": float(row.get("e_ge_1mev_up_weight", row["local_runaway_up_weight"]))
            - float(row.get("e_ge_1mev_down_weight", row["local_runaway_down_weight"])),
        }
        net = net_by_selection["local_runaway"]
        net_r = float(row["local_runaway_up_r_weighted_m"]) - float(
            row["local_runaway_down_r_weighted_m"]
        )
        net_r2 = float(row["local_runaway_up_r2_weighted_m2"]) - float(
            row["local_runaway_down_r2_weighted_m2"]
        )
        plane = {
            "plane_index": plane_index,
            "altitude_m": float(row["altitude_m"]),
            "net": net,
            "net_all_tracked": net_by_selection["all_tracked"],
            "net_local_runaway": net,
            "net_e_ge_1mev": net_by_selection["e_ge_1mev"],
        }
        if net > 0.0 and net_r >= 0.0 and net_r2 >= 0.0:
            plane["mean_r_m"] = net_r / net
            plane["rms_r_m"] = math.sqrt(net_r2 / net)
        planes.append(plane)
    planes.sort(key=lambda item: item["altitude_m"])
    if len(planes) < 2 or planes[0]["net"] <= 0.0 or planes[-1]["net"] <= 0.0:
        return math.nan, planes
    return planes[-1]["net"] / planes[0]["net"], planes


def plane_multiplier_unusable_reason(planes: list[dict[str, float]]) -> str:
    """Explain a non-finite endpoint multiplier.

    ``signed_plane_multiplier`` collapses three different conditions into one
    NaN. Only one of them means the data is bad: a positive bottom plane with an
    empty top plane is an avalanche still in flight, which is a wall-clock
    result, not a corrupt file. Returns "" when a multiplier was formable.
    """
    if len(planes) < 2:
        return "MISSING_OR_INVALID_SIGNED_PLANE_FLUX"
    ordered = sorted(planes, key=lambda item: item["altitude_m"])
    if ordered[0]["net"] <= 0.0:
        return "MISSING_OR_INVALID_SIGNED_PLANE_FLUX"
    if ordered[-1]["net"] <= 0.0:
        return "PRIMARY_TRANSIT_INCOMPLETE"
    return ""


def signed_plane_multipliers_by_selection(
    planes: list[dict[str, float]],
) -> dict[str, float]:
    if len(planes) < 2:
        return {
            "all_tracked": math.nan,
            "local_runaway": math.nan,
            "e_ge_1mev": math.nan,
        }
    result = {}
    for selection, key in (
        ("all_tracked", "net_all_tracked"),
        ("local_runaway", "net_local_runaway"),
        ("e_ge_1mev", "net_e_ge_1mev"),
    ):
        upstream = float(planes[0][key])
        downstream = float(planes[-1][key])
        result[selection] = (
            downstream / upstream if upstream > 0.0 and downstream > 0.0 else math.nan
        )
    return result


def steady_state_slopes(
    planes: list[dict[str, float]], profiles: dict, e0_kv: float, reference: dict
) -> dict[str, float | int]:
    region_data = reference["above_threshold_region"]
    base = AboveThresholdRegion(**region_data)
    candidates = []
    for plane in planes:
        altitude = plane["altitude_m"]
        if not (base.injection_altitude_m <= altitude <= base.top_altitude_m):
            continue
        partial = AboveThresholdRegion(
            bottom_altitude_m=base.bottom_altitude_m,
            top_altitude_m=altitude,
            injection_altitude_m=base.injection_altitude_m,
            injection_z_m=base.injection_z_m,
            width_m=altitude - base.bottom_altitude_m,
            e0_peak_v_per_m=base.e0_peak_v_per_m,
            field_at_injection_v_per_m=base.field_at_injection_v_per_m,
            threshold_at_injection_v_per_m=base.threshold_at_injection_v_per_m,
            density_ratio_at_injection=base.density_ratio_at_injection,
        )
        s_values = {
            threshold: estimate_integrated_avalanche_lengths(
                field=profiles["field"],
                density_ratio=profiles["density"],
                region=partial,
                e0_peak_v_per_m=e0_kv * 1e3,
                runaway_threshold_stp_kv_per_m=float(threshold),
            ).predicted_avalanche_lengths
            for threshold in (276, 284)
        }
        if s_values[284] >= 2.5:
            candidates.append((s_values, float(plane["net"])))
    fit_span_284 = (
        max(point[0][284] for point in candidates)
        - min(point[0][284] for point in candidates)
        if len(candidates) >= 2
        else 0.0
    )
    all_candidate_flux_positive = all(
        math.isfinite(net_flux) and net_flux > 0.0 for _, net_flux in candidates
    )
    fit_eligible = (
        len(candidates) >= 5
        and fit_span_284 >= 1.0
        and all_candidate_flux_positive
    )
    result: dict[str, float | int] = {
        "fit_plane_count": len(candidates),
        "fit_efold_span_284": fit_span_284,
        "all_candidate_fit_plane_flux_positive": all_candidate_flux_positive,
        "actual_fit_interval_eligible": fit_eligible,
    }
    if not fit_eligible:
        return result
    for threshold in (276, 284):
        xs = [point[0][threshold] for point in candidates]
        ys = [math.log(point[1]) for point in candidates]
        x_mean = statistics.fmean(xs)
        y_mean = statistics.fmean(ys)
        denominator = sum((x - x_mean) ** 2 for x in xs)
        if denominator > 0.0:
            result[f"slope_{threshold}"] = (
                sum((x - x_mean) * (y - y_mean) for x, y in zip(xs, ys, strict=False)) / denominator
            )
    return result


def measurement_interval_reference(
    profiles: dict, e0_kv: float, start_altitude_m: float, end_altitude_m: float
) -> dict[str, dict[str, float | None]]:
    density = profiles["density"]
    field = profiles["field"]
    region = AboveThresholdRegion(
        bottom_altitude_m=start_altitude_m,
        top_altitude_m=end_altitude_m,
        injection_altitude_m=start_altitude_m,
        injection_z_m=start_altitude_m - 9000.0,
        width_m=end_altitude_m - start_altitude_m,
        e0_peak_v_per_m=e0_kv * 1e3,
        field_at_injection_v_per_m=profiled_abs_field_v_per_m(field, e0_kv * 1e3, start_altitude_m),
        threshold_at_injection_v_per_m=284000.0 * density.interpolate(start_altitude_m),
        density_ratio_at_injection=density.interpolate(start_altitude_m),
    )
    curves = {}
    for threshold in (276, 284):
        estimate = estimate_integrated_avalanche_lengths(
            field=field,
            density_ratio=density,
            region=region,
            e0_peak_v_per_m=e0_kv * 1e3,
            runaway_threshold_stp_kv_per_m=float(threshold),
        )
        curves[str(threshold)] = {
            "predicted_avalanche_lengths": estimate.predicted_avalanche_lengths,
            "predicted_multiplication": estimate.predicted_multiplication,
        }
    return curves


def summarize_group(cases: list[dict], profiles: dict, tolerance: float) -> dict:
    signatures = {case.get("group_signature") for case in cases}
    if len(signatures) != 1:
        raise SystemExit("refusing to mix C&D runs with incompatible source/run signatures")
    transfer_contracts = [
        _authenticated_transfer_contract(case.get("transfer_contract")) for case in cases
    ]
    if len({contract["transfer_contract_sha256"] for contract in transfer_contracts}) != 1:
        raise SystemExit("refusing to mix C&D runs with different transfer contracts")
    realization_ids = [
        int(case.get("realization_id", case["summary"].get("seed_realization_id")))
        for case in cases
    ]
    if len(set(realization_ids)) != len(realization_ids):
        raise SystemExit("duplicate seed_realization_id in one C&D ensemble")
    try:
        seed_count_for_cohort = int(cases[0]["summary"].get("macro_count"))
    except (TypeError, ValueError) as exc:
        raise SystemExit("invalid C&D ensemble seed count") from exc
    cohort = classify_all_physics_realization_cohort(
        realization_ids,
        seed_count_for_cohort,
    )
    if cohort["name"] == "invalid":
        raise SystemExit(
            "C&D ensemble realizations mix or fall outside the fixed "
            "engineering/confirmatory cohorts"
        )
    e0 = cases[0]["e0_kv"]
    reference = coleman_dwyer_profile_reference(
        field=profiles["field"],
        density_ratio=profiles["density"],
        threshold_profile=profiles["threshold"],
        e0_peak_v_per_m=e0 * 1e3,
    )
    if reference is None:
        thresholds = {
            str(threshold): {
                "reference_multiplier": 1.0,
                "ratio_point_estimate": math.nan,
                "ratio_student_t_95pct_ci": [math.nan, math.nan],
                "percent_deviation": math.nan,
                "percent_deviation_student_t_95pct_ci": [math.nan, math.nan],
                "classification": f"CD_INCONCLUSIVE_{threshold}",
                "verdict": f"CD_INCONCLUSIVE_{threshold}",
                "reason": "NO_ABOVE_THRESHOLD_REGION",
            }
            for threshold in (276, 284)
        }
        return {
            "e0_peak_kv_per_m": e0,
            "status": "NO_ABOVE_THRESHOLD_REGION",
            "thresholds": thresholds,
            "verdict": "INCONCLUSIVE",
        }
    n_cell_z = cases[0]["summary"].get("n_cell_z")
    try:
        domain_height_m = float(cases[0]["summary"].get("domain_height_m"))
    except (TypeError, ValueError):
        domain_height_m = math.nan
    if (
        not isinstance(n_cell_z, int)
        or isinstance(n_cell_z, bool)
        or n_cell_z <= 0
        or not math.isclose(
            domain_height_m,
            DOMAIN_HEIGHT_M,
            rel_tol=0.0,
            abs_tol=1.0e-9,
        )
    ):
        raise SystemExit(f"E0={e0}: invalid vertical mesh for canonical C&D plane reconstruction")
    canonical_plane_z_m = build_cd_plane_z_m(
        reference,
        n_cell_z,
        domain_height_m=domain_height_m,
    )
    canonical_plane_altitudes_m = [z_m + ALTITUDE_AT_Z0_M for z_m in canonical_plane_z_m]
    canonical_source_altitude_m = float(reference["interval_start_altitude_m"])
    canonical_source_z_m = canonical_source_altitude_m - ALTITUDE_AT_Z0_M

    def same_float(value: object, expected: float) -> bool:
        try:
            observed = float(value)
        except (TypeError, ValueError):
            return False
        return math.isfinite(observed) and math.isclose(
            observed,
            expected,
            rel_tol=0.0,
            abs_tol=max(1.0e-9, 16.0 * math.ulp(expected)),
        )

    def same_sequence(value: object, expected: list[float]) -> bool:
        return (
            isinstance(value, list)
            and len(value) == len(expected)
            and all(
                same_float(observed, wanted)
                for observed, wanted in zip(value, expected, strict=True)
            )
        )

    for case in cases:
        summary = case["summary"]
        region = summary.get("above_threshold_region")
        if not isinstance(region, dict):
            raise SystemExit(f"{case['run_dir']}: missing above-threshold region")
        if not (
            same_float(region.get("injection_z_m"), canonical_source_z_m)
            and same_float(
                region.get("injection_altitude_m"),
                canonical_source_altitude_m,
            )
            and same_float(
                case.get("source_contract", {}).get("fixed_source_z_m"),
                canonical_source_z_m,
            )
            and same_float(
                case.get("source_contract", {}).get("fixed_source_altitude_m"),
                canonical_source_altitude_m,
            )
        ):
            raise SystemExit(
                f"{case['run_dir']}: source altitude is not the canonical "
                "authenticated-profile injection altitude"
            )
        if not same_sequence(summary.get("cd_plane_z_m"), canonical_plane_z_m):
            raise SystemExit(
                f"{case['run_dir']}: C&D plane sequence does not match the "
                "canonical authenticated-profile/n_cell_z construction"
            )
    canonical_geometry_contract = {
        "format": "rrea_cd_canonical_geometry_v1",
        "e0_peak_kv_per_m": e0,
        "field_profile_sha256": profiles["field"].sha256,
        "density_profile_sha256": profiles["density"].sha256,
        "threshold_profile_sha256": profiles["threshold"].sha256,
        "domain_height_m": domain_height_m,
        "n_cell_z": n_cell_z,
        "source_altitude_m": canonical_source_altitude_m,
        "source_z_m": canonical_source_z_m,
        "plane_z_m": canonical_plane_z_m,
        "plane_altitudes_m": canonical_plane_altitudes_m,
        "measurement_start_altitude_m": canonical_plane_altitudes_m[0],
        "measurement_end_altitude_m": canonical_plane_altitudes_m[-1],
    }
    canonical_geometry_contract["contract_sha256"] = _canonical_sha256(canonical_geometry_contract)
    measurement_start = canonical_plane_altitudes_m[0]
    measurement_end = canonical_plane_altitudes_m[-1]
    measurement_curves = measurement_interval_reference(
        profiles, e0, measurement_start, measurement_end
    )
    multipliers = []
    by_realization: dict[str, float] = {}
    by_selection: dict[str, dict[str, float]] = {
        "all_tracked": {},
        "local_runaway": {},
        "e_ge_1mev": {},
    }
    missing = []
    transit_incomplete = []
    plane_reductions_by_case: list[dict[str, object]] = []
    final_plane_writes: list[tuple[int, int, float]] = []
    for case in cases:
        plane_path = case["run_dir"] / "rrea_cd_plane_flux.csv"
        plane_reduction = _plane_flux_reduction(plane_path, canonical_plane_altitudes_m)
        plane_reductions_by_case.append(plane_reduction)
        final_write = plane_reduction["final_write"]
        if final_write is not None:
            final_plane_writes.append(final_write)
        multiplier, planes = signed_plane_multiplier(plane_reduction["final_rows"])
        case["plane_flux"] = planes
        case["signed_multiplier"] = multiplier
        selection_multipliers = signed_plane_multipliers_by_selection(planes)
        case["signed_multipliers_by_selection"] = selection_multipliers
        case["plane_crossing_spatial_moments"] = (
            [
                {
                    "plane_index": int(plane["plane_index"]),
                    "altitude_m": plane["altitude_m"],
                    "mean_r_m": plane["mean_r_m"],
                    "rms_r_m": plane["rms_r_m"],
                }
                for plane in planes
            ]
            if planes and all("mean_r_m" in plane and "rms_r_m" in plane for plane in planes)
            else None
        )
        if multiplier > 0.0 and math.isfinite(multiplier):
            multipliers.append(multiplier)
            realization = int(
                case.get("realization_id", case["summary"].get("seed_realization_id"))
            )
            by_realization[str(realization)] = multiplier
            for selection, value in selection_multipliers.items():
                if math.isfinite(value) and value > 0.0:
                    by_selection[selection][str(realization)] = value
        elif plane_multiplier_unusable_reason(planes) == "PRIMARY_TRANSIT_INCOMPLETE":
            transit_incomplete.append(str(plane_path))
        else:
            missing.append(str(plane_path))
    if len(set(final_plane_writes)) > 1:
        raise SystemExit("C&D realizations do not share one common final plane write")
    expected_ceilings = cd_population_ceilings(
        int(cases[0]["summary"]["macro_count"]),
        float(reference["curves"]["276"]["predicted_multiplication"]),
    )
    exact_ceiling_contract = all(
        case["summary"].get("strict_population_ceilings") == expected_ceilings for case in cases
    )
    if not multipliers:
        # An avalanche that has not yet reached the top plane is a short run,
        # not corrupt data. Saying "missing or invalid" sends the reader hunting
        # for a broken file when the answer is "give it more wall clock".
        all_transit_incomplete = bool(transit_incomplete) and not missing
        reason = (
            "PRIMARY_TRANSIT_INCOMPLETE"
            if all_transit_incomplete
            else "MISSING_OR_INVALID_SIGNED_PLANE_FLUX"
        )
        thresholds = {
            str(threshold): {
                "reference_multiplier": float(
                    measurement_curves[str(threshold)]["predicted_multiplication"]
                ),
                "ratio_point_estimate": math.nan,
                "ratio_student_t_95pct_ci": [math.nan, math.nan],
                "percent_deviation": math.nan,
                "percent_deviation_student_t_95pct_ci": [math.nan, math.nan],
                "classification": f"CD_INCONCLUSIVE_{threshold}",
                "verdict": f"CD_INCONCLUSIVE_{threshold}",
                "reason": reason,
            }
            for threshold in (276, 284)
        }
        return {
            "e0_peak_kv_per_m": e0,
            "status": (
                "INCONCLUSIVE_PRIMARY_TRANSIT_INCOMPLETE"
                if all_transit_incomplete
                else "INCONCLUSIVE_MISSING_SIGNED_PLANE_FLUX"
            ),
            "missing_or_invalid_plane_flux": missing,
            "primary_transit_incomplete_plane_flux": transit_incomplete,
            "analytic_reference": reference,
            "measurement_interval_reference": {
                "start_altitude_m": measurement_start,
                "end_altitude_m": measurement_end,
                "curves": measurement_curves,
            },
            "thresholds": thresholds,
            "verdict": "INCONCLUSIVE",
        }
    slope_rows = [
        steady_state_slopes(case["plane_flux"], profiles, e0, reference)
        for case in cases
        if case.get("plane_flux")
    ]
    logs = [math.log(value) for value in multipliers]
    mean_log, log_ci = _student_t_mean_ci(logs)
    estimate = math.exp(mean_log)
    ci = tuple(math.exp(value) if math.isfinite(value) else math.nan for value in log_ci)
    plane_bounds = [
        (case["plane_flux"][0]["altitude_m"], case["plane_flux"][-1]["altitude_m"])
        for case in cases
        if case.get("plane_flux")
    ]
    if any(
        not math.isclose(start, measurement_start, abs_tol=1.0e-8)
        or not math.isclose(end, measurement_end, abs_tol=1.0e-8)
        for start, end in plane_bounds
    ):
        raise SystemExit(
            f"E0={e0}: realization plane endpoints do not match the "
            "canonical authenticated-profile endpoints"
        )
    thresholds = {}
    for threshold in (276, 284):
        expected = float(measurement_curves[str(threshold)]["predicted_multiplication"])
        thresholds[str(threshold)] = all_physics_threshold_deviation(
            multiplier=estimate,
            multiplier_ci=ci,
            reference_multiplier=expected,
            threshold_kv_per_m=threshold,
            tolerance=tolerance,
            realization_count=len(multipliers),
        )
        # Preserve this key for compact consumers while making the new
        # descriptive name authoritative.
        thresholds[str(threshold)]["verdict"] = thresholds[str(threshold)]["classification"]
    combined = combined_all_physics_deviation(
        [entry["classification"] for entry in thresholds.values()]
    )
    result_classification = cd_all_physics_result_class(e0)
    steady_thresholds = {}
    if e0 > CD_ALL_PHYSICS_10US_ENDPOINT_MAX_E0_KV_PER_M:
        for threshold in (276, 284):
            values = [
                float(row[f"slope_{threshold}"])
                for row in slope_rows
                if f"slope_{threshold}" in row
            ]
            mean, slope_ci = _student_t_mean_ci(values)
            deviation = all_physics_threshold_deviation(
                multiplier=mean,
                multiplier_ci=slope_ci,
                reference_multiplier=1.0,
                threshold_kv_per_m=threshold,
                tolerance=tolerance,
                realization_count=len(values),
            )
            steady_thresholds[str(threshold)] = {
                "realization_slopes": values,
                "mean_slope": mean,
                "student_t_95pct_slope_ci": list(slope_ci),
                "classification": deviation["classification"],
                "verdict": deviation["classification"],
                "reason": deviation["reason"],
            }
        steady_verdict = combined_all_physics_deviation(
            [entry["classification"] for entry in steady_thresholds.values()]
        )
    else:
        steady_verdict = "NOT_APPLICABLE_ENDPOINT_ONLY"
    max_field_perturbation = max(
        [
            float(reduction["max_abs_core_field_perturbation_fraction"])
            for reduction in plane_reductions_by_case
            if math.isfinite(float(reduction["max_abs_core_field_perturbation_fraction"]))
        ],
        default=math.nan,
    )
    late_flux_summaries = [
        all_physics_8_9_10us_flux_summary(reduction["downstream_series"])
        for reduction in plane_reductions_by_case
    ]
    ci_half_width_fraction = (
        0.5 * (ci[1] - ci[0]) / estimate
        if estimate > 0.0 and all(math.isfinite(value) for value in ci)
        else math.nan
    )
    no_population_resampling = all(
        case["summary"].get("population_target_electron_macros") == 0
        and case.get("population_policy") == "strict_abort_v1"
        and not case.get("resample_activity", {})
        for case in cases
    )
    no_strict_ceiling_activity = all(
        case.get("clean_exit", False)
        and isinstance(case["summary"].get("strict_population_ceilings"), dict)
        for case in cases
    )
    all_schema6_physics_enabled = all(
        case.get("all_physics_audit", {}).get("all_schema6_physics_enabled", False)
        for case in cases
    )
    exact_10us_observation_window = all(
        case.get("all_physics_audit", {}).get("exact_10us_observation_window", False)
        for case in cases
    )
    positive_downstream_flux = all(
        bool(case.get("plane_flux"))
        and math.isfinite(float(case["plane_flux"][-1]["net"]))
        and float(case["plane_flux"][-1]["net"]) > 0.0
        for case in cases
    )
    positive_fitted_plane_flux = (
        True
        if e0 <= CD_ALL_PHYSICS_10US_ENDPOINT_MAX_E0_KV_PER_M
        else len(slope_rows) == len(cases)
        and all(
            bool(row.get("all_candidate_fit_plane_flux_positive", False))
            for row in slope_rows
        )
    )
    actual_steady_fit_eligible = (
        len(slope_rows) == len(cases)
        and len(slope_rows) >= 3
        and e0 > CD_ALL_PHYSICS_10US_ENDPOINT_MAX_E0_KV_PER_M
        and all(
            bool(row.get("actual_fit_interval_eligible", False))
            and "slope_276" in row
            and "slope_284" in row
            for row in slope_rows
        )
    )
    final_plane_time_s = (
        final_plane_writes[0][2] if len(final_plane_writes) == len(cases) else math.nan
    )
    actual_reduced_complete = all(
        _is_exact_10us_output_time(case.get("final_reduced_time_s")) for case in cases
    )
    actual_plane_complete = _is_exact_10us_output_time(final_plane_time_s)
    actual_video_complete = all(
        isinstance(case.get("final_spatial_moments"), dict)
        and _is_exact_10us_output_time(case["final_spatial_moments"].get("time_s"))
        for case in cases
    )
    final_times_are_10us = actual_reduced_complete and actual_plane_complete
    exact_10us_observation_window = exact_10us_observation_window and final_times_are_10us
    configured_max_step_complete = all(
        isinstance(case["summary"].get("max_step"), int)
        and case["summary"]["max_step"]
        >= required_time_steps(float(case["summary"].get("stop_time_s", 0.0)), case["dt_s"])
        for case in cases
    )
    latest_attempts_clean = all(
        case.get("attempt_status", {}).get("latest_attempt_authenticated", False)
        and case.get("attempt_status", {}).get("attempt_history_authenticated", False)
        and case.get("attempt_status", {}).get(
            "finalization_authenticated_to_latest_attempt", False
        )
        and case.get("clean_exit", False)
        for case in cases
    )
    minimum_three_realizations = len(multipliers) >= 3
    primary_transit_complete = bool(plane_reductions_by_case) and all(
        any(
            time_s
            <= (
                CD_ALL_PHYSICS_10US_STOP_TIME_S
                + CD_ALL_PHYSICS_10US_OUTPUT_TIME_TOLERANCE_S
            )
            and flux > 0.0
            for time_s, flux in reduction["downstream_series"]
        )
        for reduction in plane_reductions_by_case
    )
    eligibility_checks = {
        "source_contract": all(
            case.get("source_contract", {}).get("passed", False) for case in cases
        ),
        "complete_source_injection": all(
            case.get("actual_source_injection_complete", False) for case in cases
        ),
        "realization_cohort_complete": cohort["complete"],
        "deterministic_strict_ceilings_exact": exact_ceiling_contract,
        "latest_attempt_clean_and_authenticated": latest_attempts_clean,
        "no_population_resampling": no_population_resampling,
        "no_strict_ceiling_activity": no_strict_ceiling_activity,
        "all_schema6_physics_enabled": all_schema6_physics_enabled,
        "exact_10us_observation_window": exact_10us_observation_window,
        "core_field_perturbation_below_1pct": (
            math.isfinite(max_field_perturbation) and max_field_perturbation < 0.01
        ),
        "multiplication_ci_half_width_at_most_3pct": (
            minimum_three_realizations
            and math.isfinite(ci_half_width_fraction)
            and ci_half_width_fraction <= CD_PRIMARY_CI_HALF_WIDTH_FRACTION
        ),
        "positive_downstream_signed_flux": positive_downstream_flux,
        "positive_final_net_flux_on_all_fitted_planes": positive_fitted_plane_flux,
        "actual_reduced_time_reaches_configured_stop": actual_reduced_complete,
        "actual_plane_time_reaches_configured_stop": actual_plane_complete,
        "actual_video_time_reaches_configured_stop": actual_video_complete,
        "max_step_can_reach_configured_stop": configured_max_step_complete,
        "primary_transit_complete_by_10us": primary_transit_complete,
    }
    eligibility_reasons = [
        f"FAILED_{name.upper()}" for name, passed in eligibility_checks.items() if not passed
    ]
    realization_count = len(multipliers)
    seed_count = cases[0]["summary"].get("macro_count")
    if not cohort["complete"]:
        statistical_recommendation = {
            "action": "COMPLETE_FIXED_COHORT",
            "target_realization_count": len(cohort.get("expected_realization_ids", [])),
            "reason": cohort["reason"],
        }
    steady_ci_half_widths = []
    for entry in steady_thresholds.values():
        slope_mean = float(entry["mean_slope"])
        slope_ci = entry["student_t_95pct_slope_ci"]
        if (
            len(entry["realization_slopes"]) >= 3
            and slope_mean != 0.0
            and all(math.isfinite(float(value)) for value in slope_ci)
        ):
            steady_ci_half_widths.append(
                0.5 * (float(slope_ci[1]) - float(slope_ci[0])) / abs(slope_mean)
            )
    primary_ci_half_width_fraction = ci_half_width_fraction
    primary_statistics_sufficient = (
        minimum_three_realizations
        and math.isfinite(primary_ci_half_width_fraction)
        and primary_ci_half_width_fraction <= CD_PRIMARY_CI_HALF_WIDTH_FRACTION
    )
    eligibility_checks["all_primary_ci_half_widths_at_most_3pct"] = primary_statistics_sufficient
    eligibility_reasons = [
        f"FAILED_{name.upper()}" for name, passed in eligibility_checks.items() if not passed
    ]
    if not cohort["complete"]:
        pass
    elif cohort["name"] == CD_COHORT_ENGINEERING:
        statistical_recommendation = {
            "action": "ENGINEERING_COHORT_ONLY",
            "target_realization_count": 3,
            "reason": "engineering realizations cannot produce a definitive C&D verdict",
        }
    elif not primary_statistics_sufficient:
        if seed_count == CD_INITIAL_SEED_COUNT:
            target = realization_count
            action = "ESCALATE_TO_200K_UNIT_WEIGHT_SEEDS"
        else:
            target = realization_count
            action = "INCONCLUSIVE_INADEQUATE_STATISTICS"
        statistical_recommendation = {
            "action": action,
            "target_realization_count": target,
            "reason": (
                "the primary realization-level endpoint multiplication CI half-width exceeds 3%"
            ),
        }
    else:
        statistical_recommendation = {
            "action": "STATISTICS_SUFFICIENT",
            "target_realization_count": realization_count,
        }
    definitive_local_reasons = list(eligibility_reasons)
    if not cohort["definitive"]:
        definitive_local_reasons.append("FIXED_CONFIRMATORY_COHORT_REQUIRED_FOR_DEFINITIVE_LABEL")
    if statistical_recommendation["action"] != "STATISTICS_SUFFICIENT":
        definitive_local_reasons.append("REALIZATION_LEVEL_STATISTICS_NOT_DEFINITIVE")
    if definitive_local_reasons:
        for threshold, entry in thresholds.items():
            entry["descriptive_classification"] = entry["classification"]
            entry["descriptive_reason"] = entry["reason"]
            entry["classification"] = f"CD_INCONCLUSIVE_{threshold}"
            entry["verdict"] = entry["classification"]
            entry["reason"] = ";".join(sorted(set(definitive_local_reasons)))
        combined = "INCONCLUSIVE"
    if steady_thresholds and (definitive_local_reasons or not actual_steady_fit_eligible):
        steady_reasons = list(definitive_local_reasons)
        if not actual_steady_fit_eligible:
            steady_reasons.append("STEADY_STATE_FIT_INTERVAL_NOT_ELIGIBLE")
        for threshold, entry in steady_thresholds.items():
            entry["descriptive_classification"] = entry["classification"]
            entry["descriptive_reason"] = entry["reason"]
            entry["classification"] = f"CD_INCONCLUSIVE_{threshold}"
            entry["verdict"] = entry["classification"]
            entry["reason"] = ";".join(sorted(set(steady_reasons)))
        steady_verdict = "INCONCLUSIVE"
    selection_summaries = {}
    for selection, values_by_realization in by_selection.items():
        values = list(values_by_realization.values())
        selection_summaries[selection] = {
            "multipliers_by_realization": values_by_realization,
            "geometric_mean_multiplier": (
                math.exp(statistics.fmean(math.log(value) for value in values))
                if values
                else math.nan
            ),
        }
    source_schedule_sha256_by_realization = {
        str(case["realization_id"]): case["source_contract"]["schedule_sha256"] for case in cases
    }
    run_contract = cases[0]["run_contract"]
    transfer_contract = transfer_contracts[0]
    result_payload = {
        "e0_peak_kv_per_m": e0,
        "dt_s": cases[0]["dt_s"],
        "domain_radius_m": cases[0]["summary"].get("domain_radius_m"),
        "domain_height_m": cases[0]["summary"].get("domain_height_m"),
        "n_cell_r": cases[0]["summary"].get("n_cell_r"),
        "n_cell_z": cases[0]["summary"].get("n_cell_z"),
        "ranks": cases[0]["summary"].get("ranks"),
        "cpus_per_rank": cases[0]["summary"].get("cpus_per_rank"),
        "max_grid_size": cases[0]["provenance"]["resolved_driver_arguments"].get("max_grid_size"),
        "stop_time_s": cases[0]["summary"].get("stop_time_s"),
        "seed_count": cases[0]["summary"].get("macro_count"),
        "seed_design": cases[0]["summary"].get("cd_seed_design"),
        "seed_escalation_reason": cases[0]["summary"].get("cd_seed_escalation_reason"),
        "seed_permutation": cases[0]["summary"].get("cd_seed_permutation"),
        "source_radius_m": cases[0]["summary"].get("source_radius_m"),
        "cd_plane_z_m": canonical_plane_z_m,
        "field_taper_r_start_m": cases[0]["summary"].get("field_taper_r_start_m"),
        "field_taper_r_end_m": cases[0]["summary"].get("field_taper_r_end_m"),
        "manifest_sha256": cases[0]["summary"].get("interaction_table_manifest_sha256"),
        "base_input_sha256": cases[0]["summary"].get("base_input_sha256"),
        "warpx_executable_sha256": cases[0].get("provenance", {}).get("warpx_executable_sha256"),
        "runner_source_set_sha256": cases[0].get("provenance", {}).get("runner_source_set_sha256"),
        "canonical_sbatch_sha256": cases[0].get("provenance", {}).get("canonical_sbatch_sha256"),
        "field_profile_sha256": profiles["field"].sha256,
        "density_profile_sha256": profiles["density"].sha256,
        "threshold_profile_sha256": profiles["threshold"].sha256,
        "campaign_scope": CD_ALL_PHYSICS_10US_SCOPE,
        "observation_label": CD_ALL_PHYSICS_10US_LABEL,
        "result_classification": result_classification,
        "realization_cohort": cohort,
        "population_policy": cases[0].get("population_policy"),
        "strict_population_ceilings": cases[0]["summary"].get("strict_population_ceilings"),
        "run_contract": run_contract,
        "run_contract_sha256": run_contract["run_contract_sha256"],
        "transfer_contract": transfer_contract,
        "transfer_contract_sha256": transfer_contract["transfer_contract_sha256"],
        "source_schedule_sha256_by_realization": (source_schedule_sha256_by_realization),
        "output_case_ids_by_realization": {
            str(case["realization_id"]): case["run_dir"].parent.name for case in cases
        },
        "realization_count": len(multipliers),
        "multipliers": multipliers,
        "multipliers_by_realization": by_realization,
        "multipliers_by_selection_by_realization": by_selection,
        "signed_flux_multipliers_by_selection": selection_summaries,
        "final_spatial_moments_by_realization": {
            str(case.get("realization_id")): case.get("final_spatial_moments")
            for case in cases
            if case.get("final_spatial_moments") is not None
        },
        "plane_crossing_spatial_moments_available": all(
            case.get("plane_crossing_spatial_moments") is not None for case in cases
        ),
        "plane_crossing_spatial_moments_by_realization": {
            str(case.get("realization_id")): case["plane_crossing_spatial_moments"]
            for case in cases
            if case.get("plane_crossing_spatial_moments") is not None
        },
        "geometric_mean_multiplier": estimate,
        "student_t_95pct_multiplier_ci": list(ci),
        "thresholds": thresholds,
        "verdict": combined,
        "statistical_recommendation": statistical_recommendation,
        "analytic_reference": reference,
        "measurement_interval_reference": {
            "start_altitude_m": measurement_start,
            "end_altitude_m": measurement_end,
            "curves": measurement_curves,
        },
        "canonical_source_and_plane_contract": canonical_geometry_contract,
        "eligibility": {
            **eligibility_checks,
            "all_required_local_gates_pass": not eligibility_reasons,
            "reason_codes": eligibility_reasons,
            "resample_activity_by_realization": {
                str(case.get("realization_id")): case.get("resample_activity", {}) for case in cases
            },
            "all_physics_audit_by_realization": {
                str(case.get("realization_id")): case.get("all_physics_audit", {}) for case in cases
            },
            "strict_ceiling_activity_basis": (
                "C&D plane mode aborts at projected population >= ceiling; "
                "a completed zero-exit run proves no hit"
            ),
            "max_abs_core_field_perturbation_fraction": max_field_perturbation,
            "multiplication_ci_half_width_fraction": ci_half_width_fraction,
            "steady_slope_ci_half_width_fractions": steady_ci_half_widths,
            "primary_ci_half_width_fraction": primary_ci_half_width_fraction,
            "actual_final_reduced_time_s_by_realization": {
                str(case["realization_id"]): case.get("final_reduced_time_s", math.nan)
                for case in cases
            },
            "actual_final_plane_time_s": final_plane_time_s,
            "exact_output_time_tolerance_s": (
                CD_ALL_PHYSICS_10US_OUTPUT_TIME_TOLERANCE_S
            ),
            "attempt_status_by_realization": {
                str(case["realization_id"]): case.get("attempt_status", {}) for case in cases
            },
            "source_injection_counters_by_realization": {
                str(case["realization_id"]): case.get("final_source_injection_counters", {})
                for case in cases
            },
            "required_strict_population_ceilings": expected_ceilings,
            "radial_boundary_ab": "PENDING",
            "late_flux_growth_is_not_an_eligibility_gate": True,
        },
        "late_time_flux_growth_by_realization": {
            str(case["realization_id"]): summary
            for case, summary in zip(cases, late_flux_summaries, strict=True)
        },
        "aggregate_process_context_by_realization": {
            str(case["realization_id"]): case.get("aggregate_process_context", {}) for case in cases
        },
        "steady_state_growth_compatibility": {
            "eligible": (
                reference["steady_state_growth_eligible"]
                and actual_steady_fit_eligible
                and e0 > CD_ALL_PHYSICS_10US_ENDPOINT_MAX_E0_KV_PER_M
            ),
            "analytic_interval_eligible": reference["steady_state_growth_eligible"],
            "actual_fit_interval_eligible_in_every_realization": (actual_steady_fit_eligible),
            "per_realization_fit_diagnostics": slope_rows,
            "thresholds": steady_thresholds,
            "verdict": steady_verdict,
            "interpretation": (
                "all-physics 10 us slope; high deviations may contain "
                "photon/positron-mediated feedback"
                if e0 > CD_ALL_PHYSICS_10US_ENDPOINT_MAX_E0_KV_PER_M
                else "not applicable: source-conditioned endpoint-only field"
            ),
        },
    }
    ensemble_identity = {
        "comparison_contract": {
            key: result_payload.get(key)
            for key in (
                "e0_peak_kv_per_m",
                "dt_s",
                "domain_radius_m",
                "domain_height_m",
                "n_cell_r",
                "n_cell_z",
                "ranks",
                "cpus_per_rank",
                "run_contract_sha256",
                "source_schedule_sha256_by_realization",
                "manifest_sha256",
                "base_input_sha256",
                "warpx_executable_sha256",
                "runner_source_set_sha256",
                "canonical_sbatch_sha256",
            )
        },
        "multipliers_by_realization": by_realization,
    }
    result_payload["ensemble_sha256"] = _canonical_sha256(ensemble_identity)
    return result_payload


SCIENTIFIC_CAMPAIGN_STAGES = (
    "dt-matrix",
    "geometry",
    "e0-scan",
    "stats-escalation",
)


def canonical_stage_plan_is_complete(plan: dict) -> bool:
    """Prove the exact fixed case Cartesian product for one canonical plan."""

    stage = plan.get("stage")
    cohort = plan.get("cohort")
    records = plan.get("cases")
    if (
        stage not in SCIENTIFIC_CAMPAIGN_STAGES
        or not isinstance(records, list)
        or not records
        or any(not isinstance(record, dict) for record in records)
    ):
        return False
    resource_limited = plan.get("resource_limited_e0_peak_kv_per_m", [])
    if not isinstance(resource_limited, list):
        return False
    try:
        resource_limited_set = set(resource_limited)
    except TypeError:
        return False
    if resource_limited_set - {119.0} or len(resource_limited_set) != len(resource_limited):
        return False
    expected_seed_count = (
        CD_ESCALATED_SEED_COUNT
        if cohort == CD_COHORT_CONFIRMATORY_200K
        else CD_INITIAL_SEED_COUNT
    )
    expected_realizations = {
        CD_COHORT_ENGINEERING: set(CD_ALL_PHYSICS_ENGINEERING_IDS),
        CD_COHORT_CONFIRMATORY_100K: set(CD_ALL_PHYSICS_CONFIRM_100K_IDS),
        CD_COHORT_CONFIRMATORY_200K: set(CD_ALL_PHYSICS_CONFIRM_200K_IDS),
    }.get(cohort)
    if expected_realizations is None:
        return False
    resolved_records: list[tuple[dict, dict]] = []
    for record in records:
        if (
            set(record) != CD_CAMPAIGN_CASE_RECORD_KEYS
            or record.get("stage") != stage
            or record.get("attempt_history") != []
            or record.get("restart_checkpoint") is not None
        ):
            return False
        contract = record.get("resolved_controls_contract")
        if not _planned_campaign_controls_are_authentic(contract):
            return False
        resolved = contract.get("resolved_driver_arguments")
        if not isinstance(resolved, dict):
            return False
        try:
            controls = validate_cd_all_physics_10us_controls(resolved)
            record_dt_s = float(record["dt_ns"]) * 1.0e-9
        except (KeyError, TypeError, ValueError):
            return False
        if (
            controls["seed_count"] != expected_seed_count
            or controls["seed_realization_id"] != record.get("realization_id")
            or resolved.get("e0_peak_kv_per_m") != record.get("e0_kv_per_m")
            or resolved.get("dt_s") != record_dt_s
            or resolved.get("domain_radius_m") != record.get("domain_radius_m")
            or resolved.get("n_cell_r") != record.get("n_cell_r")
            or resolved.get("field_taper_r_start_m") != record.get("field_taper_r_start_m")
            or resolved.get("field_taper_r_end_m") != record.get("field_taper_r_end_m")
        ):
            return False
        resolved_records.append((record, resolved))
    common_valid = len(resolved_records) == len(records)
    if not common_valid:
        return False

    if stage == "dt-matrix":
        if cohort != CD_COHORT_ENGINEERING:
            return False
        rungs = plan.get("dt_rungs_ns")
        if not isinstance(rungs, list) or len(rungs) < 3 or len(set(rungs)) != len(rungs):
            return False
        try:
            ordered_rungs = sorted((float(value) for value in rungs), reverse=True)
        except (TypeError, ValueError):
            return False
        if any(
            not math.isclose(coarse, 2.0 * fine, rel_tol=0.0, abs_tol=1.0e-12)
            for coarse, fine in zip(
                ordered_rungs,
                ordered_rungs[1:],
                strict=False,
            )
        ):
            return False
        expected = {
            (e0, float(dt_ns), realization)
            for e0 in CD_ALL_PHYSICS_10US_DT_ANCHOR_E0_KV_PER_M
            for dt_ns in rungs
            for realization in expected_realizations
        }
        observed = {
            (
                record.get("e0_kv_per_m"),
                record.get("dt_ns"),
                record.get("realization_id"),
            )
            for record in records
            if record.get("domain_radius_m") == CD_NARROW_GEOMETRY[0]
            and record.get("n_cell_r") == CD_NARROW_GEOMETRY[1]
        }
    elif stage == "geometry":
        if cohort not in {
            CD_COHORT_ENGINEERING,
            CD_COHORT_CONFIRMATORY_100K,
        }:
            return False
        fields = set(CD_ALL_PHYSICS_10US_GEOMETRY_E0_KV_PER_M) - resource_limited_set
        variants = (
            CD_ENGINEERING_GEOMETRY_VARIANTS
            if cohort == CD_COHORT_ENGINEERING
            else CD_CONFIRMATORY_GEOMETRY_VARIANTS
        )
        expected = {
            (e0, *variant, realization)
            for e0 in fields
            for variant in variants
            for realization in expected_realizations
        }
        observed = {
            (
                record.get("e0_kv_per_m"),
                record.get("domain_radius_m"),
                record.get("n_cell_r"),
                record.get("field_taper_r_start_m"),
                record.get("field_taper_r_end_m"),
                record.get("realization_id"),
            )
            for record in records
        }
    elif stage == "e0-scan":
        if cohort != CD_COHORT_CONFIRMATORY_100K:
            return False
        fields = set(CD_ALL_PHYSICS_10US_E0_KV_PER_M) - resource_limited_set
        expected = {(e0, realization) for e0 in fields for realization in expected_realizations}
        observed = {
            (record.get("e0_kv_per_m"), record.get("realization_id"))
            for record in records
            if record.get("domain_radius_m") == CD_NARROW_GEOMETRY[0]
            and record.get("n_cell_r") == CD_NARROW_GEOMETRY[1]
        }
    else:
        if cohort != CD_COHORT_CONFIRMATORY_200K or resource_limited:
            return False
        fields = {record.get("e0_kv_per_m") for record in records}
        if len(fields) != 1 or not fields <= set(CD_ALL_PHYSICS_10US_E0_KV_PER_M):
            return False
        expected = {(next(iter(fields)), realization) for realization in expected_realizations}
        observed = {
            (record.get("e0_kv_per_m"), record.get("realization_id"))
            for record in records
            if record.get("domain_radius_m") == CD_NARROW_GEOMETRY[0]
            and record.get("n_cell_r") == CD_NARROW_GEOMETRY[1]
        }
    return (
        observed == expected
        and len(records) == len(expected)
        and len({record.get("case_id") for record in records}) == len(records)
    )


def validate_stage_submission_plan_unions(
    plans: list[dict],
    *,
    stages: tuple[str, ...] = SCIENTIFIC_CAMPAIGN_STAGES,
    resource_limited_e0: set[float] | None = None,
) -> tuple[dict[str, list[dict]], set[str]]:
    """Bind every non-overlapping submission shard to one complete parent.

    Canonical plans are immutable review artifacts. Actual submissions are
    authenticated shards, even when a low-field stage could technically be
    submitted as one batch. This keeps high-field one-job checkpoints and
    final reconciliation on one uniform contract.
    """

    reasons: set[str] = set()
    if not stages or any(stage not in SCIENTIFIC_CAMPAIGN_STAGES for stage in stages):
        raise ValueError("submission-union stage selection is invalid")
    resource_limited_e0 = set(resource_limited_e0 or ())
    if resource_limited_e0 - {119.0}:
        raise ValueError("only E119 may be omitted from a shard union for resources")
    canonical_by_stage = {
        stage: [
            plan
            for plan in plans
            if plan.get("stage") == stage and plan.get("plan_role") == "canonical"
        ]
        for stage in stages
    }
    shards = [
        plan
        for plan in plans
        if plan.get("stage") in stages and plan.get("plan_role") == "submission_shard"
    ]

    if "dt-matrix" in stages and len(canonical_by_stage["dt-matrix"]) != 1:
        reasons.add("REQUIRED_CANONICAL_DT_MATRIX_PLAN_NOT_UNIQUE")
    if "e0-scan" in stages and len(canonical_by_stage["e0-scan"]) != 1:
        reasons.add("REQUIRED_CANONICAL_E0_SCAN_PLAN_NOT_UNIQUE")
    if "geometry" in stages:
        geometry = canonical_by_stage["geometry"]
        if len(geometry) not in {1, 2}:
            reasons.add("REQUIRED_CANONICAL_GEOMETRY_PLAN_COUNT_INVALID")
        elif len(geometry) == 2 and {plan.get("cohort") for plan in geometry} != {
            CD_COHORT_ENGINEERING,
            CD_COHORT_CONFIRMATORY_100K,
        }:
            reasons.add("GEOMETRY_CANONICAL_COHORTS_INVALID")

    stats_e0: set[float] = set()
    for plan in canonical_by_stage.get("stats-escalation", []):
        planned_e0 = {
            float(record["e0_kv_per_m"])
            for record in plan.get("cases", [])
            if isinstance(record, dict) and "e0_kv_per_m" in record
        }
        if len(planned_e0) != 1:
            reasons.add("STATISTICS_ESCALATION_CANONICAL_PLAN_E0_NOT_UNIQUE")
            continue
        e0 = next(iter(planned_e0))
        if e0 in stats_e0:
            reasons.add(f"E{e0:g}_STATISTICS_ESCALATION_CANONICAL_PLAN_AMBIGUOUS")
        stats_e0.add(e0)

    claimed_shard_ids: set[int] = set()
    for stage in stages:
        for canonical in canonical_by_stage[stage]:
            canonical_cases = canonical.get("cases", [])
            canonical_by_case_id = {
                record.get("case_id"): record
                for record in canonical_cases
                if isinstance(record, dict)
            }
            if (
                not canonical_by_case_id
                or len(canonical_by_case_id) != len(canonical_cases)
                or None in canonical_by_case_id
            ):
                reasons.add(f"{stage.upper()}_CANONICAL_CASE_SET_INVALID")
                continue
            matching_shards = []
            for shard in shards:
                authenticated = shard.get("authenticated_inputs", {})
                if (
                    shard.get("stage") == stage
                    and shard.get("cohort") == canonical.get("cohort")
                    and authenticated.get("canonical_stage_plan_file_sha256")
                    == canonical.get("plan_file_sha256")
                    and authenticated.get("canonical_stage_plan_contract_sha256")
                    == canonical.get("plan_contract_sha256")
                ):
                    matching_shards.append(shard)
                    claimed_shard_ids.add(id(shard))
            label = stage.upper().replace("-", "_")
            if not matching_shards:
                reasons.add(f"{label}_SUBMISSION_SHARDS_MISSING")
                continue
            submitted_by_case_id: dict[str, dict] = {}
            for shard in matching_shards:
                for record in shard.get("cases", []):
                    case_id = record.get("case_id")
                    if case_id in submitted_by_case_id:
                        reasons.add(f"{label}_SUBMISSION_SHARDS_OVERLAP")
                    submitted_by_case_id[case_id] = record
                    if canonical_by_case_id.get(case_id) != record:
                        reasons.add(f"{label}_SHARD_CASE_DIFFERS_FROM_CANONICAL_PLAN")
            required_case_ids = {
                case_id
                for case_id, record in canonical_by_case_id.items()
                if record.get("e0_kv_per_m") not in resource_limited_e0
            }
            submitted_case_ids = set(submitted_by_case_id)
            if not required_case_ids <= submitted_case_ids or not submitted_case_ids <= set(
                canonical_by_case_id
            ):
                reasons.add(f"{label}_SUBMISSION_SHARD_UNION_INCOMPLETE")

    if any(id(shard) not in claimed_shard_ids for shard in shards):
        reasons.add("SUBMISSION_SHARD_CANONICAL_PARENT_MISMATCH")
    return canonical_by_stage, reasons


def reconcile_all_physics_10us_campaign(
    *,
    plans: list[dict],
    cases: list[dict],
    results: list[dict],
    timestep_evidence: dict,
    geometry_certificate: dict,
    transport_reference: dict,
    resource_limited_e0: set[float] | None = None,
) -> dict:
    """Reconcile the exact single all-physics campaign scope."""

    resource_limited_e0 = set(resource_limited_e0 or ())
    if resource_limited_e0 - {119.0}:
        raise ValueError("only E119 may use the approved partial resource-limit campaign path")
    reasons: set[str] = set()
    if not plans:
        reasons.add("AUTHENTICATED_CAMPAIGN_PLANS_MISSING")
    if any(
        plan.get("format") != "rrea_cd_all_physics_10us_campaign_plan_v1"
        or plan.get("campaign_scope") != CD_ALL_PHYSICS_10US_SCOPE
        for plan in plans
    ):
        reasons.add("CAMPAIGN_PLAN_SCOPE_OR_FORMAT_MISMATCH")
    if len({plan.get("campaign_id") for plan in plans}) != 1:
        reasons.add("CAMPAIGN_ID_MISMATCH_ACROSS_PLANS")

    canonical_by_stage, plan_union_reasons = validate_stage_submission_plan_unions(
        plans,
        resource_limited_e0=resource_limited_e0,
    )
    reasons.update(plan_union_reasons)
    for stage, canonical_plans in canonical_by_stage.items():
        if any(not canonical_stage_plan_is_complete(plan) for plan in canonical_plans):
            reasons.add(f"{stage.upper().replace('-', '_')}_CANONICAL_PLAN_INCOMPLETE")
    canonical_scans = canonical_by_stage["e0-scan"]
    canonical_scan = canonical_scans[0] if len(canonical_scans) == 1 else None

    # Submission shards authenticate how each canonical stage was launched;
    # they are not a second set of scientific cases.
    planned_records = [
        record
        for plan in plans
        if plan.get("plan_role") != "submission_shard"
        for record in plan.get("cases", [])
    ]
    planned_chains_by_output_id: dict[str, list[dict]] = {}
    for record in planned_records:
        output_id = str(record.get("output_case_id") or record.get("case_id"))
        planned_chains_by_output_id.setdefault(output_id, []).append(record)
    planned_by_output_id = {}
    for output_id, chain in planned_chains_by_output_id.items():
        ordered = sorted(
            chain,
            key=lambda record: len(record.get("attempt_history", [])),
        )
        histories = [record.get("attempt_history", []) for record in ordered]
        if any(
            not isinstance(history, list)
            or any(not isinstance(item, str) or len(item) != 64 for item in history)
            for history in histories
        ) or any(
            histories[index][:-1] != histories[index - 1] for index in range(1, len(histories))
        ):
            reasons.add("INVALID_RESTART_ATTEMPT_HISTORY_CHAIN")
        planned_by_output_id[output_id] = ordered[-1]
    actual_by_output_id = {case["run_dir"].parent.name: case for case in cases}
    missing_outputs = sorted(set(planned_by_output_id) - set(actual_by_output_id))
    resource_limited_output_ids = {
        output_id
        for output_id, record in planned_by_output_id.items()
        if record.get("e0_kv_per_m") in resource_limited_e0
    }
    nonresource_missing_outputs = sorted(set(missing_outputs) - resource_limited_output_ids)
    unplanned_outputs = sorted(set(actual_by_output_id) - set(planned_by_output_id))
    mismatched_controls = sorted(
        output_id
        for output_id in set(planned_by_output_id) & set(actual_by_output_id)
        if not _case_matches_planned_campaign_controls(
            actual_by_output_id[output_id],
            planned_by_output_id[output_id],
        )
    )
    if nonresource_missing_outputs:
        reasons.add("PLANNED_CASE_OUTPUT_MISSING")
    if missing_outputs and set(missing_outputs) <= resource_limited_output_ids:
        reasons.add("E119_ALL_PHYSICS_RESOURCE_LIMIT")
    if unplanned_outputs:
        reasons.add("UNPLANNED_CASE_OUTPUT_PRESENT")
    if mismatched_controls:
        reasons.add("PLANNED_CASE_RUN_CONTRACT_MISMATCH")
    for output_id, actual in actual_by_output_id.items():
        planned = planned_by_output_id.get(output_id)
        if planned is None:
            continue
        planned_attempt_count = 1 + len(planned.get("attempt_history", []))
        status = actual.get("attempt_status", {})
        if (
            status.get("attempt_count") != planned_attempt_count
            or status.get("attempt_history_authenticated") is not True
        ):
            reasons.add("ACTUAL_RESTART_ATTEMPT_HISTORY_MISMATCH")
    if any(not case.get("all_physics_audit", {}).get("passed", False) for case in cases):
        reasons.add("NOT_ALL_CASES_USE_FULL_SCHEMA6_PHYSICS")
    if any(case.get("case_kind") != "coleman_dwyer" for case in cases):
        reasons.add("NON_CD_SOURCE_CASE_PRESENT")

    if timestep_evidence.get("status") not in {
        "PASS",
        "PASS_PARTIAL_RESOURCE_LIMIT",
    }:
        reasons.add("TIMESTEP_EVIDENCE_NOT_PASSED")
    if geometry_certificate.get("status") not in {
        "PASS",
        "PASS_PARTIAL_RESOURCE_LIMIT",
    }:
        reasons.add("GEOMETRY_CERTIFICATE_NOT_PASSED")
    if not transport_reference.get("passed", False):
        reasons.add("RUN_IDENTITY_BINDING_NOT_PASSED")
    for plan in plans:
        authenticated = plan.get("authenticated_inputs", {})
        if plan.get("stage") in {"e0-scan", "stats-escalation"}:
            if authenticated.get("geometry_certificate_sha256") != (
                geometry_certificate.get("certificate_sha256")
            ):
                reasons.add("PLAN_GEOMETRY_CERTIFICATE_DOES_NOT_MATCH_REPORT")

    accepted_dt = timestep_evidence.get("accepted_dt_s")
    # A 200k cohort is authorized by its own planned configuration: the plan
    # records the escalated seed count with an explicit human reason, and the
    # per-case seed-design audit rejects a 200k run that carries none.
    for plan in canonical_by_stage["stats-escalation"]:
        authenticated = plan.get("authenticated_inputs", {})
        planned_e0 = {
            float(record["e0_kv_per_m"])
            for record in plan.get("cases", [])
            if isinstance(record, dict) and "e0_kv_per_m" in record
        }
        if len(planned_e0) != 1:
            reasons.add("STATISTICS_ESCALATION_PLAN_E0_NOT_UNIQUE")
            continue
        e0 = next(iter(planned_e0))
        if (
            canonical_scan is None
            or authenticated.get("statistics_source_e0_scan_plan_file_sha256")
            != canonical_scan.get("plan_file_sha256")
            or authenticated.get("statistics_source_e0_scan_plan_contract_sha256")
            != canonical_scan.get("plan_contract_sha256")
        ):
            reasons.add(f"E{e0:g}_STATISTICS_ESCALATION_SOURCE_PLAN_MISSING")

    selected_results = {}
    for e0 in CD_ALL_PHYSICS_10US_E0_KV_PER_M:
        if e0 in resource_limited_e0:
            continue
        candidates = [
            result
            for result in results
            if result.get("e0_peak_kv_per_m") == e0
            and result.get("dt_s") == accepted_dt
            and result.get("domain_radius_m") == CD_NARROW_GEOMETRY[0]
            and result.get("realization_cohort", {}).get("definitive") is True
        ]
        if not candidates:
            reasons.add(f"E{e0:g}_DEFINITIVE_ENSEMBLE_MISSING")
            continue
        selected = max(candidates, key=lambda item: int(item.get("seed_count") or 0))
        selected_results[str(e0)] = selected.get("ensemble_sha256")
        if selected.get("statistical_recommendation", {}).get("action") != (
            "STATISTICS_SUFFICIENT"
        ):
            reasons.add(f"E{e0:g}_STATISTICS_INADEQUATE")
        if not selected.get("eligibility", {}).get("primary_transit_complete_by_10us", False):
            reasons.add(f"E{e0:g}_PRIMARY_TRANSIT_INCOMPLETE")
        if not selected.get("eligibility", {}).get("all_required_local_gates_pass", False):
            reasons.add(f"E{e0:g}_LOCAL_ELIGIBILITY_FAILED")

    allowed_partial_reasons = {"E119_ALL_PHYSICS_RESOURCE_LIMIT"}
    nonresource_reasons = reasons - allowed_partial_reasons
    return {
        "passed": not reasons,
        "lower_field_progression_passed": not nonresource_reasons,
        "resource_limited_e0_peak_kv_per_m": sorted(resource_limited_e0),
        "campaign_scope": CD_ALL_PHYSICS_10US_SCOPE,
        "accepted_dt_s": accepted_dt,
        "planned_case_count": len(planned_records),
        "actual_case_count": len(cases),
        "missing_output_case_ids": missing_outputs,
        "nonresource_missing_output_case_ids": nonresource_missing_outputs,
        "unplanned_output_case_ids": unplanned_outputs,
        "run_contract_mismatch_output_case_ids": mismatched_controls,
        "selected_definitive_ensemble_sha256_by_e0": selected_results,
        "reason_codes": sorted(reasons),
    }


def classify_all_physics_campaign_status(
    *,
    reconciliation: dict,
    transport_reference: dict,
    resource_limit_reason: str | None,
    incomplete_input_count: int,
) -> str:
    if not transport_reference.get("passed", False):
        return "INCONCLUSIVE_TRANSPORT_REFERENCE"
    reasons = set(reconciliation.get("reason_codes", []))
    if (
        resource_limit_reason
        and reconciliation.get("lower_field_progression_passed") is True
        and reasons <= {"E119_ALL_PHYSICS_RESOURCE_LIMIT"}
    ):
        return "INCONCLUSIVE_RESOURCE_LIMIT"
    if any("PRIMARY_TRANSIT_INCOMPLETE" in reason for reason in reasons):
        return "INCONCLUSIVE_PRIMARY_TRANSIT_INCOMPLETE"
    if any("STATISTICS_INADEQUATE" in reason for reason in reasons):
        return "INCONCLUSIVE_INADEQUATE_STATISTICS"
    if incomplete_input_count or not reconciliation.get("passed", False):
        return "INCONCLUSIVE_CAMPAIGN_INCOMPLETE"
    return "COMPLETE_ALL_PHYSICS_10US_CD_DEVIATION_CAMPAIGN"


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("run_dirs", nargs="+", type=Path)
    p.add_argument("--tolerance", type=float, default=0.10)
    p.add_argument("--output-json", type=Path)
    p.add_argument("--dt-evidence-output", type=Path)
    p.add_argument("--geometry-certificate-output", type=Path)
    p.add_argument(
        "--campaign-plan",
        action="append",
        nargs=2,
        metavar=("PATH", "FILE_SHA256"),
        default=[],
        help=(
            "Authenticated planner artifact and its exact file SHA-256. Repeat "
            "for dt-matrix, geometry, e0-scan, and any escalation/restart plan."
        ),
    )
    p.add_argument(
        "--resource-limit-reason",
        help="Human reason recorded with --resource-limited-e0; required with it.",
    )
    p.add_argument(
        "--resource-limited-e0",
        action="append",
        type=float,
        choices=(119.0,),
        default=[],
        help=(
            "Explicitly mark E119 as single-node resource-limited. This permits "
            "an E90/E105 timestep ladder and an E105 geometry certificate for "
            "lower-field progression while keeping E119 inconclusive."
        ),
    )
    args = p.parse_args()
    if args.tolerance != 0.10:
        raise SystemExit(
            f"{CD_ALL_PHYSICS_10US_REPORT_FORMAT} fixes the descriptive "
            "consistency band at +/-10%; --tolerance must be 0.10"
        )
    resource_limited_e0 = set(args.resource_limited_e0)
    if bool(resource_limited_e0) != bool(args.resource_limit_reason):
        raise SystemExit(
            "--resource-limited-e0 and --resource-limit-reason are required together"
        )

    parsed_cases = [parse_case(path) for path in args.run_dirs]
    incomplete_input_count = sum(case is None for case in parsed_cases)
    cases = sorted(
        (case for case in parsed_cases if case is not None),
        key=lambda case: (case["e0_kv"], case["dt_s"], case["realization_id"]),
    )
    if not cases:
        raise SystemExit("no cases")
    cd_cases = [case for case in cases if case["case_kind"] == "coleman_dwyer"]
    if not cd_cases:
        raise SystemExit("no Coleman-Dwyer source cases")
    grouped: dict[tuple, list[dict]] = {}
    for case in cd_cases:
        grouped.setdefault(case["group_signature"], []).append(case)
    results = [
        summarize_group(group, profiles_for_case(group[0]), args.tolerance)
        for _, group in sorted(grouped.items())
    ]
    radial_results = radial_boundary_summary(results)
    timestep_results = timestep_summary(results)
    taper_results = tapered_domain_summary(results)
    timestep_evidence = build_timestep_evidence(
        timestep_results,
        results,
        resource_limited_e0=resource_limited_e0,
    )
    geometry_certificate = build_geometry_certificate(
        radial_results,
        taper_results,
        timestep_evidence,
        resource_limited_e0=resource_limited_e0,
    )
    campaign_plans = [
        load_authenticated_campaign_plan(Path(path), digest) for path, digest in args.campaign_plan
    ]
    transport_reference = transport_reference_run_binding(results, cases)
    reconciliation = reconcile_all_physics_10us_campaign(
        plans=campaign_plans,
        cases=cases,
        results=results,
        timestep_evidence=timestep_evidence,
        geometry_certificate=geometry_certificate,
        transport_reference=transport_reference,
        resource_limited_e0=resource_limited_e0,
    )
    results = apply_campaign_level_verdict_gates(
        results,
        transport_reference=transport_reference,
        timestep_evidence=timestep_evidence,
        geometry_certificate=geometry_certificate,
        resource_limited_e0=resource_limited_e0,
        campaign_reconciliation=reconciliation,
    )
    campaign_status = classify_all_physics_campaign_status(
        reconciliation=reconciliation,
        transport_reference=transport_reference,
        resource_limit_reason=args.resource_limit_reason,
        incomplete_input_count=incomplete_input_count,
    )
    payload = {
        "format": CD_ALL_PHYSICS_10US_REPORT_FORMAT,
        "campaign_scope": CD_ALL_PHYSICS_10US_SCOPE,
        "observation_label": CD_ALL_PHYSICS_10US_LABEL,
        "observation_stop_time_s": CD_ALL_PHYSICS_10US_STOP_TIME_S,
        "physics_mode": "all_schema6_production_physics_enabled",
        "observable": "time_integrated_signed_local_runaway_plane_flux",
        "comparison_policy": "BOTH_276_AND_284_ALWAYS_VISIBLE",
        "relative_tolerance": args.tolerance,
        "profile_multiplier_deviation": results,
        "campaign_status": campaign_status,
        "campaign_complete_authenticated_and_reconciled": reconciliation["passed"],
        "campaign_reconciliation": reconciliation,
        "incomplete_input_count": incomplete_input_count,
        "resource_limit_reason": args.resource_limit_reason,
        "resource_limited_e0_peak_kv_per_m": sorted(resource_limited_e0),
        "radial_boundary_compatibility": radial_results,
        "production_taper_geometry_compatibility": taper_results,
        "timestep_convergence": timestep_results,
        "timestep_evidence": timestep_evidence,
        "geometry_certificate": geometry_certificate,
        "transport_reference": transport_reference,
        "warnings": [
            (
                "All schema-6 production physics is enabled. This is not a "
                "pure-RREA or feedback-free measurement."
            ),
            (
                "A high-field positive C&D deviation may be physical early "
                "photon/positron-mediated feedback; it is not automatically a code failure."
            ),
            LOW_ENERGY_BREMSSTRAHLUNG_WARNING,
            (
                "Definitive per-field classifications require exactly ten "
                "realizations from one fixed confirmatory cohort."
            ),
            "The 5100/(E-285n) near-threshold expression is diagnostic only.",
        ],
    }
    encoded = json.dumps(json_safe(payload), indent=2, sort_keys=True, allow_nan=False)
    print(encoded)
    if args.output_json is not None:
        args.output_json.parent.mkdir(parents=True, exist_ok=True)
        args.output_json.write_text(encoded + "\n", encoding="utf-8")
    for path, document in (
        (args.dt_evidence_output, timestep_evidence),
        (args.geometry_certificate_output, geometry_certificate),
    ):
        if path is not None:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(
                json.dumps(document, indent=2, sort_keys=True) + "\n",
                encoding="utf-8",
            )


if __name__ == "__main__":
    main()
