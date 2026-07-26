#!/usr/bin/env python3
"""Offline unit tests for the C&D production-run report's pure helpers (no WarpX).

Run: `pytest scripts/test_report_coleman_dwyer_production.py`.
"""

from __future__ import annotations

import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

from report_rrea_coleman_dwyer_production import (  # noqa: E402
    AGGREGATE_PROCESS_CONTEXT_COLUMNS,
    LOW_ENERGY_BREMSSTRAHLUNG_WARNING,
    _aggregate_process_context,
    _all_physics_10us_audit,
    _is_exact_10us_output_time,
    all_physics_8_9_10us_flux_summary,
    canonical_stage_plan_is_complete,
    load_authenticated_campaign_plan,
    _latest_attempt_status,
    _nonzero_columns,
    _plane_flux_reduction,
    _plane_rows,
    signed_plane_multiplier,
    signed_plane_multipliers_by_selection,
    steady_state_slopes,
    summarize_group,
    timestep_summary,
    validate_stage_submission_plan_unions,
    measurement_interval_reference,
)
from rrea_profiled_atmosphere import (  # noqa: E402
    ALTITUDE_AT_Z0_M,
    build_cd_plane_z_m,
    coleman_dwyer_profile_reference,
    DOMAIN_HEIGHT_M,
    load_density_ratio_profile,
    load_field_profile,
    load_threshold_profile,
)
from rrea_cd_contract import (  # noqa: E402
    CD_CAMPAIGN_ARTIFACT_HASH_KEYS,
    CD_CAMPAIGN_DRIVER_ARGUMENT_KEYS,
    CD_COHORT_CONFIRMATORY_100K,
    CD_COHORT_CONFIRMATORY_200K,
    CD_COHORT_ENGINEERING,
    canonical_cd_campaign_control_contract,
    cd_population_ceilings,
)
from rrea_cd_report_analysis import (  # noqa: E402
    _certificate_source_eligibility_fields,
    _comparison_source_evidence,
    all_physics_threshold_deviation,
    build_geometry_certificate,
    build_timestep_evidence,
    classify_all_physics_realization_cohort,
    combined_all_physics_deviation,
    radial_boundary_summary,
    REQUIRED_LOCAL_ELIGIBILITY_GATES,
    tapered_domain_summary,
)
from rrea_file_integrity import canonical_json_sha256  # noqa: E402


def test_report_cli_help_renders():
    completed = subprocess.run(
        [
            sys.executable,
            str(Path(__file__).with_name("report_rrea_coleman_dwyer_production.py")),
            "--help",
        ],
        check=False,
        capture_output=True,
        text=True,
    )
    assert completed.returncode == 0, completed.stderr
    assert "--campaign-plan" in completed.stdout
    assert "--resource-limited-e0" in completed.stdout


def _local_eligibility(label: str, failed_gate: str | None = None) -> dict:
    if failed_gate is not None and failed_gate not in REQUIRED_LOCAL_ELIGIBILITY_GATES:
        raise ValueError(f"unknown local eligibility gate {failed_gate!r}")
    gates = {gate: gate != failed_gate for gate in REQUIRED_LOCAL_ELIGIBILITY_GATES}
    reasons = [f"FAILED_{failed_gate.upper()}"] if failed_gate is not None else []
    return {
        "ensemble_sha256": hashlib.sha256(label.encode()).hexdigest(),
        "eligibility": {
            **gates,
            "all_required_local_gates_pass": failed_gate is None,
            "reason_codes": reasons,
        },
    }


def test_latest_attempt_requires_exact_immutable_attempt_digest(tmp_path):
    attempts = tmp_path / "command_attempts"
    attempts.mkdir()
    attempt = attempts / "attempt_0001.json"
    attempt.write_text(
        json.dumps({"format": "rrea_prelaunch_command_v2", "attempt": 1}),
        encoding="utf-8",
    )
    exit_payload = {
        "format": "rrea_command_exit_v1",
        "attempt_record": "command_attempts/attempt_0001.json",
        "returncode": 0,
    }
    (attempts / "exit_0001.json").write_text(json.dumps(exit_payload), encoding="utf-8")
    (tmp_path / "command_exit.json").write_text(json.dumps(exit_payload), encoding="utf-8")
    assert not _latest_attempt_status(tmp_path)["latest_attempt_authenticated"]

    exit_payload["attempt_record_sha256"] = hashlib.sha256(attempt.read_bytes()).hexdigest()
    (attempts / "exit_0001.json").write_text(json.dumps(exit_payload), encoding="utf-8")
    (tmp_path / "command_exit.json").write_text(json.dumps(exit_payload), encoding="utf-8")
    assert _latest_attempt_status(tmp_path)["latest_attempt_authenticated"]

    absolute_reference = {**exit_payload, "attempt_record": str(attempt.resolve())}
    (attempts / "exit_0001.json").write_text(
        json.dumps(absolute_reference),
        encoding="utf-8",
    )
    (tmp_path / "command_exit.json").write_text(
        json.dumps(absolute_reference),
        encoding="utf-8",
    )
    assert not _latest_attempt_status(tmp_path)["latest_attempt_authenticated"]


def _timestep_fixture_result(
    e0: float,
    dt_s: float,
    *,
    seed_count: int = 100_000,
    escalation_reason: str | None = None,
    failed_gate: str | None = None,
) -> dict:
    ids = range(3)
    seed_design = (
        "escalated_200k_unit_weight" if seed_count == 200_000 else "initial_100k_unit_weight"
    )
    label = f"E{e0:g}-{dt_s:g}-{seed_count}"
    return {
        **_local_eligibility(label, failed_gate),
        "e0_peak_kv_per_m": e0,
        "dt_s": dt_s,
        "domain_radius_m": 1200.0,
        "domain_height_m": 10_000.0,
        "n_cell_r": 240,
        "n_cell_z": 1000,
        "seed_count": seed_count,
        "seed_design": seed_design,
        "seed_escalation_reason": escalation_reason,
        "seed_permutation": "splitmix64_fisher_yates_v1",
        "cd_plane_z_m": [1000.0],
        "transfer_contract_sha256": "a" * 64,
        "canonical_sbatch_sha256": "1" * 64,
        "runner_source_set_sha256": "2" * 64,
        "warpx_executable_sha256": "3" * 64,
        "base_input_sha256": "4" * 64,
        "manifest_sha256": "5" * 64,
        "field_profile_sha256": "6" * 64,
        "density_profile_sha256": "7" * 64,
        "threshold_profile_sha256": "8" * 64,
        "source_schedule_sha256_by_realization": {
            str(index): hashlib.sha256(f"E{e0:g}-{seed_count}-r{index}".encode()).hexdigest()
            for index in ids
        },
        "output_case_ids_by_realization": {str(index): f"{label}-r{index}" for index in ids},
        "multipliers_by_realization": {str(index): 10.0 for index in ids},
        "final_spatial_moments_by_realization": {
            str(index): {
                "axial_centroid_m": 1000.0,
                "axial_rms_m": 100.0,
                "radial_rms_m": 30.0,
            }
            for index in ids
        },
        "plane_crossing_spatial_moments_available": True,
        "plane_crossing_spatial_moments_by_realization": {
            str(index): [
                {
                    "plane_index": 0,
                    "altitude_m": 10_000.0,
                    "mean_r_m": 28.0,
                    "rms_r_m": 30.0,
                }
            ]
            for index in ids
        },
    }


def _plan_resolved_controls(
    *,
    e0: float,
    dt_ns: float,
    realization: int,
    radius_m: float = 1200.0,
    n_cell_r: int = 240,
    taper: tuple[float | None, float | None] = (None, None),
) -> dict:
    seed_count = 200_000 if 200 <= realization <= 209 else 100_000
    escalated = seed_count == 200_000
    arguments = dict.fromkeys(CD_CAMPAIGN_DRIVER_ARGUMENT_KEYS)
    arguments.update(
        {
            "e0_peak_kv_per_m": e0,
            "dt_s": dt_ns * 1.0e-9,
            "stop_time_s": 10.0e-6,
            "video_capture_final_time_s": 10.0e-6,
            "seed_source_model": "coleman_dwyer_7p2mev",
            "seed_realization_id": realization,
            "transport_rng_seed": 7_000_001 + realization,
            "macro_count": seed_count,
            "injected_real_electrons": float(seed_count),
            "cd_seed_escalation_200k": escalated,
            "cd_seed_escalation_reason": (
                "100k realization-level CI half-width exceeded 3 percent"
                if escalated
                else None
            ),
            "cd_allow_population_resampling": False,
            "cd_diagnostic_seed_count": None,
            "cd_seed_design": (
                "escalated_200k_unit_weight" if escalated else "initial_100k_unit_weight"
            ),
            "seed_time_window_s": 0.0,
            "population_target_electron_macros": 0,
            "cd_plane_diagnostics": True,
            "video_nr": 64,
            "video_nz": 128,
            "early_frames": 2,
            "late_frames": 2,
            "warp_capture_spec": None,
            "disable_hard_moller_secondaries": False,
            "native_ion_drift": True,
            "extra_warpx_arg": [],
            "domain_radius_m": radius_m,
            "n_cell_r": n_cell_r,
            "field_taper_r_start_m": taper[0],
            "field_taper_r_end_m": taper[1],
            "resolved_restart_checkpoint": None,
        }
    )
    artifact_hashes = {key: "a" * 64 for key in CD_CAMPAIGN_ARTIFACT_HASH_KEYS}
    return canonical_cd_campaign_control_contract(arguments, artifact_hashes)


def _plan_case_record(
    *,
    stage: str,
    e0: float,
    dt_ns: float,
    realization: int,
    radius_m: float = 1200.0,
    n_cell_r: int = 240,
    taper: tuple[float | None, float | None] = (None, None),
) -> dict:
    case_id = f"{stage}-e{e0:g}-r{realization}"
    return {
        "case_id": case_id,
        "stage": stage,
        "e0_kv_per_m": e0,
        "dt_ns": dt_ns,
        "realization_id": realization,
        "domain_radius_m": radius_m,
        "n_cell_r": n_cell_r,
        "field_taper_r_start_m": taper[0],
        "field_taper_r_end_m": taper[1],
        "restart_checkpoint": None,
        "output_case_id": case_id,
        "seed_escalation_reason": (
            "100k realization-level CI half-width exceeded 3 percent"
            if realization in range(200, 210)
            else None
        ),
        "authenticated_scratch_out": None,
        "attempt_history": [],
        "environment": {},
        "resolved_controls_contract": _plan_resolved_controls(
            e0=e0,
            dt_ns=dt_ns,
            realization=realization,
            radius_m=radius_m,
            n_cell_r=n_cell_r,
            taper=taper,
        ),
        "sbatch_command": [],
        "sbatch_command_shell": "",
    }


def test_signed_plane_flux_cancels_recrossings():
    rows = [
        {
            "write_index": "0",
            "time_s": "1",
            "plane_index": "0",
            "altitude_m": "10000",
            "local_runaway_up_weight": "120",
            "local_runaway_down_weight": "20",
            "local_runaway_up_r_weighted_m": "3600",
            "local_runaway_down_r_weighted_m": "600",
            "local_runaway_up_r2_weighted_m2": "108000",
            "local_runaway_down_r2_weighted_m2": "18000",
        },
        {
            "write_index": "0",
            "time_s": "1",
            "plane_index": "1",
            "altitude_m": "11000",
            "local_runaway_up_weight": "70",
            "local_runaway_down_weight": "20",
            "local_runaway_up_r_weighted_m": "2100",
            "local_runaway_down_r_weighted_m": "600",
            "local_runaway_up_r2_weighted_m2": "63000",
            "local_runaway_down_r2_weighted_m2": "18000",
        },
        {
            "write_index": "1",
            "time_s": "2",
            "plane_index": "0",
            "altitude_m": "10000",
            "local_runaway_up_weight": "120",
            "local_runaway_down_weight": "20",
            "local_runaway_up_r_weighted_m": "3600",
            "local_runaway_down_r_weighted_m": "600",
            "local_runaway_up_r2_weighted_m2": "108000",
            "local_runaway_down_r2_weighted_m2": "18000",
        },
        {
            "write_index": "1",
            "time_s": "2",
            "plane_index": "1",
            "altitude_m": "11000",
            "local_runaway_up_weight": "330",
            "local_runaway_down_weight": "30",
            "local_runaway_up_r_weighted_m": "9900",
            "local_runaway_down_r_weighted_m": "900",
            "local_runaway_up_r2_weighted_m2": "297000",
            "local_runaway_down_r2_weighted_m2": "27000",
        },
    ]
    multiplier, planes = signed_plane_multiplier(rows)
    assert multiplier == 3.0
    assert [plane["net"] for plane in planes] == [100.0, 300.0]
    assert [plane["mean_r_m"] for plane in planes] == [30.0, 30.0]
    assert [plane["rms_r_m"] for plane in planes] == [30.0, 30.0]
    selections = signed_plane_multipliers_by_selection(planes)
    assert selections["local_runaway"] == 3.0
    assert selections["all_tracked"] == 3.0
    assert selections["e_ge_1mev"] == 3.0


def test_all_physics_deviation_labels_are_descriptive_and_require_ten_runs():
    consistent = all_physics_threshold_deviation(
        multiplier=100.0,
        multiplier_ci=(95.0, 105.0),
        reference_multiplier=100.0,
        threshold_kv_per_m=284,
        tolerance=0.10,
        realization_count=10,
    )
    high = all_physics_threshold_deviation(
        multiplier=130.0,
        multiplier_ci=(120.0, 140.0),
        reference_multiplier=100.0,
        threshold_kv_per_m=276,
        tolerance=0.10,
        realization_count=10,
    )
    assert consistent["classification"] == "CD_CONSISTENT_284"
    assert consistent["percent_deviation"] == 0.0
    assert high["classification"] == "CD_DEVIATES_HIGH_276"
    assert (
        combined_all_physics_deviation([consistent["classification"], high["classification"]])
        == "CONSISTENT_EITHER"
    )
    incomplete = all_physics_threshold_deviation(
        multiplier=100.0,
        multiplier_ci=(99.0, 101.0),
        reference_multiplier=100.0,
        threshold_kv_per_m=284,
        tolerance=0.10,
        realization_count=3,
    )
    assert incomplete["classification"] == "CD_INCONCLUSIVE_284"
    assert incomplete["reason"] == "CONFIRMATORY_REALIZATION_COUNT_NOT_EXACT"


def test_all_physics_fixed_cohort_and_late_flux_growth_contracts():
    confirm = classify_all_physics_realization_cohort(list(range(100, 110)), 100_000)
    assert confirm["complete"] is True
    assert confirm["definitive"] is True
    assert classify_all_physics_realization_cohort([100, 101], 100_000)["complete"] is False
    late = all_physics_8_9_10us_flux_summary([(8.0e-6, 100.0), (9.0e-6, 120.0), (10.0e-6, 150.0)])
    assert late["fractional_growth_8us_to_9us"] == pytest.approx(0.2)
    assert late["fractional_growth_9us_to_10us"] == pytest.approx(0.25)
    assert late["downstream_primary_flux_positive_before_10us"] is True


def test_steady_state_fit_cannot_hide_a_nonpositive_candidate_plane():
    profiles = {
        "field": load_field_profile(),
        "density": load_density_ratio_profile(),
        "threshold": load_threshold_profile(),
    }
    reference = coleman_dwyer_profile_reference(
        field=profiles["field"],
        density_ratio=profiles["density"],
        threshold_profile=profiles["threshold"],
        e0_peak_v_per_m=105_000.0,
    )
    assert reference is not None
    plane_altitudes = [
        value + ALTITUDE_AT_Z0_M for value in build_cd_plane_z_m(reference, 1000)
    ]
    planes = []
    candidate_indices = []
    for plane_index, altitude in enumerate(plane_altitudes):
        partial = measurement_interval_reference(
            profiles,
            105.0,
            plane_altitudes[0],
            altitude,
        )
        exponent = partial["284"]["predicted_avalanche_lengths"]
        planes.append(
            {
                "plane_index": plane_index,
                "altitude_m": altitude,
                "net": math.exp(exponent),
            }
        )
        if exponent >= 2.5:
            candidate_indices.append(plane_index)
    assert len(candidate_indices) >= 5

    accepted = steady_state_slopes(planes, profiles, 105.0, reference)
    assert accepted["actual_fit_interval_eligible"] is True
    assert accepted["all_candidate_fit_plane_flux_positive"] is True

    planes[candidate_indices[1]]["net"] = -1.0
    rejected = steady_state_slopes(planes, profiles, 105.0, reference)
    assert rejected["fit_plane_count"] == accepted["fit_plane_count"]
    assert rejected["all_candidate_fit_plane_flux_positive"] is False
    assert rejected["actual_fit_interval_eligible"] is False
    assert "slope_284" not in rejected


def test_all_physics_audit_uses_live_flags_and_rejects_retired_controls_by_presence():
    summary = {
        "stop_time_s": 10.0e-6,
        "resolved_driver_arguments": {
            "disable_hard_moller_secondaries": False,
            "native_ion_drift": True,
        },
    }
    rows = [
        {
            "photon_feedback_enabled": "1",
            "positron_transport_enabled": "1",
            "debug_fixed_source_active": "0",
            "transport_test_mode_active": "0",
        }
    ]
    assert _all_physics_10us_audit([], summary, rows)["passed"] is True
    stale_runner_control = _all_physics_10us_audit(
        [],
        {
            **summary,
            "resolved_driver_arguments": {
                **summary["resolved_driver_arguments"],
                "disable_photon_feedback_sensitivity": False,
            },
        },
        rows,
    )
    assert stale_runner_control["passed"] is False
    assert (
        "RETIRED_FEEDBACK_OFF_RUNNER_CONTROL_PRESENT"
        in stale_runner_control["reason_codes"]
    )
    rejected = _all_physics_10us_audit(
        [
            "rrea.debug_transport_sensitivity_enable=1",
            "rrea.debug_disable_photon_feedback=0",
            "rrea.debug_pair_channel_scale=1",
        ],
        summary,
        rows,
    )
    assert rejected["passed"] is False
    assert "RETIRED_PHYSICS_CONTROL_PRESENT" in rejected["reason_codes"]
    assert "TRANSPORT_SENSITIVITY_ENABLED" in rejected["reason_codes"]


def test_campaign_plan_requires_file_and_internal_contract_authentication(tmp_path):
    case_records = [
        _plan_case_record(
            stage="dt-matrix",
            e0=90.0,
            dt_ns=2.5,
            realization=0,
        )
    ]
    authenticated = {
        "geometry_certificate_file_sha256": None,
        "geometry_certificate_sha256": None,
        "geometry_transfer_contract_sha256": None,
        "resume_plan_file_sha256": None,
        "resume_plan_contract_sha256": None,
        "canonical_stage_plan_file_sha256": None,
        "canonical_stage_plan_contract_sha256": None,
        "statistics_source_e0_scan_plan_file_sha256": None,
        "statistics_source_e0_scan_plan_contract_sha256": None,
    }
    contract = {
        "format": "rrea_cd_all_physics_10us_campaign_plan_contract_v1",
        "campaign_scope": "cd-all-physics-10us-v1",
        "observation_label": "EARLY_TIME_ALL_PHYSICS_CD_COMPARISON_10US",
        "campaign_id": "audit",
        "stage": "dt-matrix",
        "plan_role": "canonical",
        "cohort": CD_COHORT_ENGINEERING,
        "dt_rungs_ns": [2.5, 1.25, 0.625],
        "accepted_dt_ns": None,
        "max_in_flight": 1,
        "canonical_simulation_path": "canonical.sbatch",
        **authenticated,
        "cases": case_records,
    }
    encoded_contract = json.dumps(
        contract, sort_keys=True, separators=(",", ":"), allow_nan=False
    ).encode()
    document = {
        "format": "rrea_cd_all_physics_10us_campaign_plan_v1",
        "campaign_scope": "cd-all-physics-10us-v1",
        "observation_label": "EARLY_TIME_ALL_PHYSICS_CD_COMPARISON_10US",
        "campaign_id": "audit",
        "stage": "dt-matrix",
        "plan_role": "canonical",
        "cohort": CD_COHORT_ENGINEERING,
        "dt_rungs_ns": [2.5, 1.25, 0.625],
        "accepted_dt_ns": None,
        "max_in_flight": 1,
        "observation_stop_time_s": 10.0e-6,
        "all_production_physics_enabled": True,
        "canonical_simulation_path": "canonical.sbatch",
        "plan_contract_sha256": hashlib.sha256(encoded_contract).hexdigest(),
        "authenticated_plan_contract": contract,
        "authenticated_inputs": authenticated,
        "cases": case_records,
    }
    path = tmp_path / "plan.json"
    path.write_text(json.dumps(document), encoding="utf-8")
    file_sha = hashlib.sha256(path.read_bytes()).hexdigest()
    assert load_authenticated_campaign_plan(path, file_sha)["stage"] == "dt-matrix"

    stale_mode = json.loads(json.dumps(document))
    stale_mode["cases"][0]["feedback_mode"] = "on"
    stale_mode["authenticated_plan_contract"]["cases"][0]["feedback_mode"] = "on"
    stale_mode["plan_contract_sha256"] = canonical_json_sha256(
        stale_mode["authenticated_plan_contract"]
    )
    path.write_text(json.dumps(stale_mode), encoding="utf-8")
    stale_mode_sha = hashlib.sha256(path.read_bytes()).hexdigest()
    with pytest.raises(SystemExit, match="campaign case record key set is not exact"):
        load_authenticated_campaign_plan(path, stale_mode_sha)

    document["stage"] = "e0-scan"
    path.write_text(json.dumps(document), encoding="utf-8")
    tampered_sha = hashlib.sha256(path.read_bytes()).hexdigest()
    with pytest.raises(SystemExit, match="campaign plan role|unsigned campaign-plan mirrors"):
        load_authenticated_campaign_plan(path, tampered_sha)


def test_e0_scan_submission_shards_must_exactly_cover_canonical_plan():
    records = [
        {"case_id": "scan-e90-r100", "resolved_controls_contract": {"x": 1}},
        {"case_id": "scan-e119-r100", "resolved_controls_contract": {"x": 2}},
    ]
    canonical = {
        "stage": "e0-scan",
        "plan_role": "canonical",
        "plan_file_sha256": "a" * 64,
        "plan_contract_sha256": "b" * 64,
        "cases": records,
    }

    def shard(selected):
        return {
            "stage": "e0-scan",
            "plan_role": "submission_shard",
            "authenticated_inputs": {
                "canonical_stage_plan_file_sha256": "a" * 64,
                "canonical_stage_plan_contract_sha256": "b" * 64,
            },
            "cases": selected,
        }

    canonical_by_stage, reasons = validate_stage_submission_plan_unions(
        [canonical, shard([records[0]]), shard([records[1]])],
        stages=("e0-scan",),
    )
    assert canonical_by_stage["e0-scan"] == [canonical]
    assert reasons == set()

    _, reasons = validate_stage_submission_plan_unions(
        [canonical, shard([records[0]]), shard([records[0]])],
        stages=("e0-scan",),
    )
    assert "E0_SCAN_SUBMISSION_SHARDS_OVERLAP" in reasons
    assert "E0_SCAN_SUBMISSION_SHARD_UNION_INCOMPLETE" in reasons

    modified = {**records[1], "resolved_controls_contract": {"x": 999}}
    _, reasons = validate_stage_submission_plan_unions(
        [canonical, shard([records[0]]), shard([modified])],
        stages=("e0-scan",),
    )
    assert "E0_SCAN_SHARD_CASE_DIFFERS_FROM_CANONICAL_PLAN" in reasons


# One row only: the union/overlap logic is stage-agnostic (the label is
# derived by upper-casing the stage), so extra stages drive the identical
# branch.  Geometry is kept because it is the one stage with a 1-or-2
# canonical-plan rule; the dt-matrix and e0-scan directions are covered by
# their own dedicated tests above.
@pytest.mark.parametrize(
    ("stage", "cohort"),
    [
        ("geometry", CD_COHORT_ENGINEERING),
    ],
)
def test_every_scientific_stage_uses_one_exact_nonoverlapping_shard_union(
    stage,
    cohort,
):
    records = [
        {"case_id": f"{stage}-case-1", "e0_kv_per_m": 105.0},
        {
            "case_id": f"{stage}-case-2",
            "e0_kv_per_m": 105.0 if stage == "stats-escalation" else 119.0,
        },
    ]
    canonical = {
        "stage": stage,
        "cohort": cohort,
        "plan_role": "canonical",
        "plan_file_sha256": "a" * 64,
        "plan_contract_sha256": "b" * 64,
        "cases": records,
    }

    def shard(selected):
        return {
            "stage": stage,
            "cohort": cohort,
            "plan_role": "submission_shard",
            "authenticated_inputs": {
                "canonical_stage_plan_file_sha256": "a" * 64,
                "canonical_stage_plan_contract_sha256": "b" * 64,
            },
            "cases": selected,
        }

    canonical_by_stage, reasons = validate_stage_submission_plan_unions(
        [canonical, shard([records[0]]), shard([records[1]])],
        stages=(stage,),
    )
    assert canonical_by_stage[stage] == [canonical]
    assert reasons == set()

    _, incomplete = validate_stage_submission_plan_unions(
        [canonical, shard([records[0]])],
        stages=(stage,),
    )
    assert f"{stage.upper().replace('-', '_')}_SUBMISSION_SHARD_UNION_INCOMPLETE" in (incomplete)


def test_resource_limited_e119_may_be_omitted_only_from_the_shard_union():
    records = [
        {"case_id": "dt-e90", "e0_kv_per_m": 90.0},
        {"case_id": "dt-e119", "e0_kv_per_m": 119.0},
    ]
    canonical = {
        "stage": "dt-matrix",
        "cohort": "engineering",
        "plan_role": "canonical",
        "plan_file_sha256": "a" * 64,
        "plan_contract_sha256": "b" * 64,
        "cases": records,
    }
    shard = {
        "stage": "dt-matrix",
        "cohort": "engineering",
        "plan_role": "submission_shard",
        "authenticated_inputs": {
            "canonical_stage_plan_file_sha256": "a" * 64,
            "canonical_stage_plan_contract_sha256": "b" * 64,
        },
        "cases": [records[0]],
    }
    _, strict_reasons = validate_stage_submission_plan_unions(
        [canonical, shard],
        stages=("dt-matrix",),
    )
    assert "DT_MATRIX_SUBMISSION_SHARD_UNION_INCOMPLETE" in strict_reasons
    _, partial_reasons = validate_stage_submission_plan_unions(
        [canonical, shard],
        stages=("dt-matrix",),
        resource_limited_e0={119.0},
    )
    assert partial_reasons == set()


def test_canonical_confirmatory_scan_is_exactly_130_or_e119_resource_exception():
    def record(e0, realization):
        return _plan_case_record(
            stage="e0-scan",
            e0=e0,
            dt_ns=0.625,
            realization=realization,
        )

    grid = (82.5, 85.0, 87.5, 90.0, 95.0, 100.0, 105.0, 107.5, 110.0, 112.5, 115.0, 117.5, 119.0)
    full = {
        "stage": "e0-scan",
        "cohort": CD_COHORT_CONFIRMATORY_100K,
        "resource_limited_e0_peak_kv_per_m": [],
        "cases": [record(e0, realization) for e0 in grid for realization in range(100, 110)],
    }
    assert len(full["cases"]) == 130
    assert canonical_stage_plan_is_complete(full)
    stale_mode_dimension = {
        **full,
        "cases": [{**item, "feedback_mode": "on"} for item in full["cases"]],
    }
    assert not canonical_stage_plan_is_complete(stale_mode_dimension)
    assert not canonical_stage_plan_is_complete({**full, "cases": full["cases"][:-1]})
    no_e105 = [item for item in full["cases"] if item["e0_kv_per_m"] != 105.0]
    assert not canonical_stage_plan_is_complete({**full, "cases": no_e105})

    partial_cases = [item for item in full["cases"] if item["e0_kv_per_m"] != 119.0]
    assert len(partial_cases) == 120
    assert canonical_stage_plan_is_complete(
        {
            **full,
            "resource_limited_e0_peak_kv_per_m": [119.0],
            "cases": partial_cases,
        }
    )


def test_high_field_200k_canonical_cohort_accepts_ten_one_case_shards():
    records = [
        _plan_case_record(
            stage="stats-escalation",
            e0=115.0,
            dt_ns=0.625,
            realization=realization,
        )
        for realization in range(200, 210)
    ]
    canonical = {
        "stage": "stats-escalation",
        "cohort": CD_COHORT_CONFIRMATORY_200K,
        "plan_role": "canonical",
        "plan_file_sha256": "a" * 64,
        "plan_contract_sha256": "b" * 64,
        "resource_limited_e0_peak_kv_per_m": [],
        "cases": records,
    }
    assert canonical_stage_plan_is_complete(canonical)
    shards = [
        {
            "stage": "stats-escalation",
            "cohort": CD_COHORT_CONFIRMATORY_200K,
            "plan_role": "submission_shard",
            "authenticated_inputs": {
                "canonical_stage_plan_file_sha256": "a" * 64,
                "canonical_stage_plan_contract_sha256": "b" * 64,
            },
            "cases": [record],
        }
        for record in records
    ]
    _, reasons = validate_stage_submission_plan_unions(
        [canonical, *shards],
        stages=("stats-escalation",),
    )
    assert reasons == set()


def test_exact_10us_output_time_rejects_one_timestep_early_or_late():
    assert _is_exact_10us_output_time(10.0e-6)
    # Literal accumulated time emitted by the first 4000-step production gate.
    assert _is_exact_10us_output_time(1.0000000000000955e-05)
    assert not _is_exact_10us_output_time(10.0e-6 - 0.625e-9)
    assert not _is_exact_10us_output_time(10.0e-6 + 0.625e-9)


def test_plane_reader_rejects_an_incomplete_write_block(tmp_path):
    path = tmp_path / "rrea_cd_plane_flux.csv"
    path.write_text(
        "format_version,write_index,step,time_s,plane_index,altitude_m,"
        "all_tracked_up_weight,all_tracked_down_weight,"
        "local_runaway_up_weight,local_runaway_down_weight,"
        "e_ge_1mev_up_weight,e_ge_1mev_down_weight,"
        "local_runaway_up_r_weighted_m,local_runaway_down_r_weighted_m,"
        "local_runaway_up_r2_weighted_m2,local_runaway_down_r2_weighted_m2,"
        "core_total_ez_v_per_m,core_ambient_ez_v_per_m,"
        "core_field_perturbation_fraction\n"
        "1,0,1,1e-8,0,10000,1,0,1,0,1,0,30,0,900,0,-1,-1,0\n",
        encoding="utf-8",
    )
    with pytest.raises(SystemExit, match="incomplete final plane write block"):
        _plane_rows(path, [10_000.0, 10_050.0])


def test_plane_reader_rejects_decreasing_cumulative_counter(tmp_path):
    path = tmp_path / "rrea_cd_plane_flux.csv"
    header = (
        "format_version,write_index,step,time_s,plane_index,altitude_m,"
        "all_tracked_up_weight,all_tracked_down_weight,"
        "local_runaway_up_weight,local_runaway_down_weight,"
        "e_ge_1mev_up_weight,e_ge_1mev_down_weight,"
        "local_runaway_up_r_weighted_m,local_runaway_down_r_weighted_m,"
        "local_runaway_up_r2_weighted_m2,local_runaway_down_r2_weighted_m2,"
        "core_total_ez_v_per_m,core_ambient_ez_v_per_m,"
        "core_field_perturbation_fraction\n"
    )
    path.write_text(
        header
        + "1,0,0,0,0,10000,10,0,10,0,10,0,100,0,1000,0,-1,-1,0\n"
        + "1,1,1,1e-8,0,10000,9,0,11,0,11,0,110,0,1100,0,-1,-1,0\n",
        encoding="utf-8",
    )
    with pytest.raises(SystemExit, match="cumulative all_tracked_up_weight decreased"):
        _plane_rows(path, [10_000.0])


def test_plane_production_reduction_keeps_only_final_block_and_downstream_series(
    tmp_path,
):
    path = tmp_path / "rrea_cd_plane_flux.csv"
    header = (
        "format_version,write_index,step,time_s,plane_index,altitude_m,"
        "all_tracked_up_weight,all_tracked_down_weight,"
        "local_runaway_up_weight,local_runaway_down_weight,"
        "e_ge_1mev_up_weight,e_ge_1mev_down_weight,"
        "local_runaway_up_r_weighted_m,local_runaway_down_r_weighted_m,"
        "local_runaway_up_r2_weighted_m2,local_runaway_down_r2_weighted_m2,"
        "core_total_ez_v_per_m,core_ambient_ez_v_per_m,"
        "core_field_perturbation_fraction\n"
    )
    rows = []
    for write_index in range(25):
        for plane_index, altitude in enumerate((10_000.0, 10_050.0)):
            weight = 100.0 + write_index + plane_index
            rows.append(
                f"1,{write_index},{write_index},{write_index * 1e-8},"
                f"{plane_index},{altitude},{weight},0,{weight},0,{weight},0,"
                f"{30 * weight},0,{900 * weight},0,-99,-100,0.01\n"
            )
    path.write_text(header + "".join(rows), encoding="utf-8")
    reduction = _plane_flux_reduction(path, [10_000.0, 10_050.0])
    assert len(reduction["final_rows"]) == 2
    assert len(reduction["downstream_series"]) == 25
    assert reduction["final_write"] == (24, 24, pytest.approx(2.4e-7))
    assert reduction["max_abs_core_field_perturbation_fraction"] == pytest.approx(0.01)


def test_aggregate_process_counter_helper_detects_activity():
    activity = _nonzero_columns(
        [
            {"photon_interaction_count": "0", "photon_seeded_electron_weight": "0"},
            {"photon_interaction_count": "1", "photon_seeded_electron_weight": "2"},
        ],
        ("photon_interaction_count", "photon_seeded_electron_weight"),
    )
    assert activity == {
        "photon_interaction_count": 1.0,
        "photon_seeded_electron_weight": 2.0,
    }


def test_aggregate_process_context_requires_complete_current_schema():
    # Only the fail-closed direction is asserted: comparing the parsed groups
    # back against the same constant that built the row cannot fail (proven by
    # mutation: deleting a whole group from the constant passed it).
    complete_zero_row = {
        column: "0"
        for columns in AGGREGATE_PROCESS_CONTEXT_COLUMNS.values()
        for column in columns
    }
    missing = dict(complete_zero_row)
    missing.pop("photon_interaction_count")
    with pytest.raises(ValueError, match="photon_interaction_count"):
        _aggregate_process_context(missing)


@pytest.mark.parametrize("invalid", ("", "not-a-number", "nan", "inf", "-1"))
def test_aggregate_process_context_rejects_invalid_values(invalid):
    row = {
        column: "0"
        for columns in AGGREGATE_PROCESS_CONTEXT_COLUMNS.values()
        for column in columns
    }
    row["pair_production_count"] = invalid
    with pytest.raises(ValueError, match="pair_production_count"):
        _aggregate_process_context(row)


def test_low_energy_bremsstrahlung_warning_is_emitted_in_the_payload():
    # Pins the WIRING -- the constant must reach the report's warnings list --
    # not the constant's own prose (asserting fragments of the string against
    # itself could only fail on a documentation edit).
    import report_rrea_coleman_dwyer_production as report_module

    source = Path(report_module.__file__).read_text(encoding="utf-8")
    warnings_block = source.split('"warnings": [', 1)[1].split("]", 1)[0]
    assert "LOW_ENERGY_BREMSSTRAHLUNG_WARNING" in warnings_block
    assert LOW_ENERGY_BREMSSTRAHLUNG_WARNING  # the constant itself must exist


def test_timestep_gate_uses_signed_plane_radial_moments():
    def result(dt_s, scale):
        realizations = {str(index): 10.0 * scale for index in range(3)}
        final = {
            str(index): {
                "axial_centroid_m": 1000.0 * scale,
                "axial_rms_m": 100.0 * scale,
                "radial_rms_m": 30.0 * scale,
            }
            for index in range(3)
        }
        planes = {
            str(index): [
                {
                    "plane_index": 0,
                    "altitude_m": 10000.0,
                    "mean_r_m": 28.0 * scale,
                    "rms_r_m": 30.0 * scale,
                },
                {
                    "plane_index": 1,
                    "altitude_m": 10050.0,
                    "mean_r_m": 29.0 * scale,
                    "rms_r_m": 31.0 * scale,
                },
            ]
            for index in range(3)
        }
        return {
            **_local_eligibility(f"signed-plane-{dt_s}"),
            "e0_peak_kv_per_m": 105.0,
            "dt_s": dt_s,
            "domain_radius_m": 1200.0,
            "domain_height_m": 10000.0,
            "n_cell_r": 240,
            "n_cell_z": 1000,
            "seed_count": 100_000,
            "seed_design": "initial_100k_unit_weight",
            "seed_escalation_reason": None,
            "cd_plane_z_m": [1000.0, 1050.0],
            "multipliers_by_realization": realizations,
            "final_spatial_moments_by_realization": final,
            "plane_crossing_spatial_moments_available": True,
            "plane_crossing_spatial_moments_by_realization": planes,
        }

    summary = timestep_summary([result(1.25e-9, 1.01), result(0.625e-9, 1.0)])
    comparison = summary[0]["comparisons"][0]
    assert comparison["status"] == "PASS_3PCT"
    assert comparison["plane_crossing_spatial_moments_available"] is True
    assert comparison["plane_crossing_spatial_moments"]["0"]["mean_r_m"]["within_3pct"] is True
    assert summary[0]["accepted_production_dt_s"] is None
    assert summary[0]["status"] == "INCONCLUSIVE_NEEDS_THIRD_RUNG"


def test_timestep_acceptance_requires_three_rung_chain_and_exact_three_ids():
    def result(dt_s, ids=(0, 1, 2)):
        multipliers = {str(index): 10.0 for index in ids}
        final = {
            str(index): {
                "axial_centroid_m": 1000.0,
                "axial_rms_m": 100.0,
                "radial_rms_m": 30.0,
            }
            for index in ids
        }
        planes = {
            str(index): [
                {
                    "plane_index": 0,
                    "altitude_m": 10000.0,
                    "mean_r_m": 28.0,
                    "rms_r_m": 30.0,
                }
            ]
            for index in ids
        }
        return {
            **_local_eligibility(f"three-rung-{dt_s}-{'-'.join(str(item) for item in ids)}"),
            "e0_peak_kv_per_m": 105.0,
            "dt_s": dt_s,
            "domain_radius_m": 1200.0,
            "domain_height_m": 10000.0,
            "n_cell_r": 240,
            "n_cell_z": 1000,
            "seed_count": 100_000,
            "seed_design": "initial_100k_unit_weight",
            "seed_escalation_reason": None,
            "cd_plane_z_m": [1000.0],
            "multipliers_by_realization": multipliers,
            "final_spatial_moments_by_realization": final,
            "plane_crossing_spatial_moments_available": True,
            "plane_crossing_spatial_moments_by_realization": planes,
        }

    summary = timestep_summary([result(2.5e-9), result(1.25e-9), result(0.625e-9)])[0]
    assert summary["accepted_production_dt_s"] == 2.5e-9
    assert summary["finest_rung_converged"] is False

    mismatch = timestep_summary([result(2.5e-9), result(1.25e-9, ids=(0, 1, 3)), result(0.625e-9)])[
        0
    ]
    assert mismatch["accepted_production_dt_s"] is None
    assert mismatch["comparisons"][0]["status"] == "INCONCLUSIVE_REALIZATION_ID_MISMATCH"


def test_ineligible_source_cannot_pass_timestep_comparison_or_evidence():
    results = []
    for e0 in (90.0, 105.0, 119.0):
        for dt_s in (2.5e-9, 1.25e-9, 0.625e-9):
            failed_gate = (
                "exact_10us_observation_window" if (e0, dt_s) == (90.0, 0.625e-9) else None
            )
            results.append(
                _timestep_fixture_result(
                    e0,
                    dt_s,
                    failed_gate=failed_gate,
                )
            )
    summaries = timestep_summary(results)
    affected = next(
        item
        for item in summaries
        if item["e0_peak_kv_per_m"] == 90.0
    )
    assert affected["comparisons"][-1]["status"] == ("INCONCLUSIVE_SOURCE_ENSEMBLE_INELIGIBLE")
    assert affected["comparisons"][-1]["all_source_ensembles_locally_eligible"] is False
    assert affected["comparisons"][-1]["source_eligibility_sha256"]
    # Even spoofing the aggregate comparison status cannot bypass the source
    # attestations checked independently by the certificate builder.
    affected["status"] = "PASS_HAS_ACCEPTED_PRODUCTION_DT"
    affected["accepted_production_dt_s"] = 2.5e-9
    certificate = build_timestep_evidence(summaries, results)
    assert certificate["status"] == "INCONCLUSIVE"
    assert certificate["all_source_ensembles_locally_eligible"] is False
    assert any("source_ensemble" in reason.lower() for reason in certificate["reason_codes"])


def test_timestep_spatial_gate_cannot_drop_zero_valued_realizations():
    def four_realization_rungs() -> list[dict]:
        results = [
            _timestep_fixture_result(105.0, dt_s)
            for dt_s in (2.5e-9, 1.25e-9, 0.625e-9)
        ]
        for result in results:
            result["multipliers_by_realization"]["3"] = 10.0
            result["final_spatial_moments_by_realization"]["3"] = {
                "axial_centroid_m": 1000.0,
                "axial_rms_m": 100.0,
                "radial_rms_m": 30.0,
            }
            result["plane_crossing_spatial_moments_by_realization"]["3"] = [
                {
                    "plane_index": 0,
                    "altitude_m": 10_000.0,
                    "mean_r_m": 28.0,
                    "rms_r_m": 30.0,
                }
            ]
            result["output_case_ids_by_realization"]["3"] = f"extra-{result['dt_s']}-r3"
        return results

    invalid_final = four_realization_rungs()
    invalid_final[1]["final_spatial_moments_by_realization"]["3"]["radial_rms_m"] = 0.0
    final_summary = timestep_summary(invalid_final)[0]
    assert final_summary["accepted_production_dt_s"] is None
    assert any(
        comparison["status"] == "INCONCLUSIVE_MISSING_SPATIAL_MOMENTS"
        for comparison in final_summary["comparisons"]
    )
    assert any(
        metric["all_matched_realizations_valid"] is False
        for comparison in final_summary["comparisons"]
        for metric in comparison["final_frame_spatial_moments"].values()
    )

    invalid_plane = four_realization_rungs()
    invalid_plane[1]["plane_crossing_spatial_moments_by_realization"]["3"][0]["mean_r_m"] = 0.0
    plane_summary = timestep_summary(invalid_plane)[0]
    assert plane_summary["accepted_production_dt_s"] is None
    assert any(
        comparison["status"] == "INCONCLUSIVE_MISSING_SPATIAL_MOMENTS"
        for comparison in plane_summary["comparisons"]
    )
    assert any(
        plane["mean_r_m"]["all_matched_realizations_valid"] is False
        for comparison in plane_summary["comparisons"]
        for plane in comparison["plane_crossing_spatial_moments"].values()
    )


def test_ineligible_sources_cannot_pass_geometry_comparisons_or_certificate():
    transfer_sha = "a" * 64
    source_fields = _certificate_source_eligibility_fields(
        [
            _comparison_source_evidence(
                {
                    "coarse": _local_eligibility("geometry-dt-coarse"),
                    "fine": _local_eligibility("geometry-dt-fine"),
                }
            )
        ]
    )
    timestep_evidence = {
        "format": "rrea_cd_timestep_evidence_v1",
        "status": "PASS",
        "accepted_dt_s": 0.625e-9,
        "transfer_contract_sha256": transfer_sha,
        "entries": [
            {
                "e0_peak_kv_per_m": e0,
                "seed_count": 100_000,
                "seed_design": "initial_100k_unit_weight",
                "seed_escalation_reason": None,
            }
            for e0 in (90.0, 105.0, 119.0)
        ],
        **source_fields,
    }

    def geometry_result(
        e0: float,
        radius_m: float,
        n_cell_r: int,
        *,
        taper: tuple[float | None, float | None] = (None, None),
        failed_gate: str | None = None,
    ) -> dict:
        result = _timestep_fixture_result(
            e0,
            0.625e-9,
            failed_gate=failed_gate,
        )
        label = f"geometry-E{e0:g}-{radius_m}-{taper}"
        result.update(
            {
                **_local_eligibility(label, failed_gate),
                "domain_radius_m": radius_m,
                "n_cell_r": n_cell_r,
                "field_taper_r_start_m": taper[0],
                "field_taper_r_end_m": taper[1],
                "output_case_ids_by_realization": {
                    str(index): f"{label}-r{index}" for index in range(3)
                },
            }
        )
        return result

    geometry_results = []
    for e0 in (105.0, 119.0):
        geometry_results.extend(
            [
                geometry_result(e0, 1200.0, 240),
                geometry_result(
                    e0,
                    2400.0,
                    480,
                    failed_gate=(
                        "actual_reduced_time_reaches_configured_stop" if e0 == 105.0 else None
                    ),
                ),
                geometry_result(
                    e0,
                    10_000.0,
                    2000,
                    taper=(2000.0, 10_000.0),
                    failed_gate=(
                        "actual_plane_time_reaches_configured_stop" if e0 == 119.0 else None
                    ),
                ),
            ]
        )
    radial = radial_boundary_summary(geometry_results)
    taper = tapered_domain_summary(geometry_results)
    assert any(item["status"] == "INCONCLUSIVE_SOURCE_ENSEMBLE_INELIGIBLE" for item in radial)
    assert any(item["status"] == "INCONCLUSIVE_SOURCE_ENSEMBLE_INELIGIBLE" for item in taper)
    assert all(item["source_eligibility_sha256"] for item in [*radial, *taper])
    for item in [*radial, *taper]:
        item["status"] = "PASS"
    geometry_certificate = build_geometry_certificate(radial, taper, timestep_evidence)
    assert geometry_certificate["status"] == "INCONCLUSIVE"
    assert geometry_certificate["all_source_ensembles_locally_eligible"] is False


def test_timestep_evidence_uses_only_engineering_100k_without_mixing():
    results = []
    reason = "100k realization-level CI remained above 3%"
    for seed_count, escalation_reason in (
        (100_000, None),
        (200_000, reason),
    ):
        for e0 in (90.0, 105.0, 119.0):
            for dt_s in (2.5e-9, 1.25e-9, 0.625e-9):
                results.append(
                    _timestep_fixture_result(
                        e0,
                        dt_s,
                        seed_count=seed_count,
                        escalation_reason=escalation_reason,
                    )
                )
    certificate = build_timestep_evidence(timestep_summary(results), results)
    assert certificate["status"] == "PASS"
    assert certificate["required_points"] == [
        {"e0_peak_kv_per_m": 90.0},
        {"e0_peak_kv_per_m": 105.0},
        {"e0_peak_kv_per_m": 119.0},
    ]
    assert all("feedback_mode" not in entry for entry in certificate["entries"])
    assert {(entry["seed_count"], entry["seed_design"]) for entry in certificate["entries"]} == {
        (100_000, "initial_100k_unit_weight")
    }
    assert {entry["seed_escalation_reason"] for entry in certificate["entries"]} == {None}
    assert all(
        "100000" in output_id
        for entry in certificate["entries"]
        for output_id in entry["source_output_case_ids"]
    )


def test_e119_resource_limit_yields_partial_lower_field_evidence():
    timestep_results = [
        _timestep_fixture_result(e0, dt_s)
        for e0 in (90.0, 105.0)
        for dt_s in (2.5e-9, 1.25e-9, 0.625e-9)
    ]
    timestep_evidence = build_timestep_evidence(
        timestep_summary(timestep_results),
        timestep_results,
        resource_limited_e0={119.0},
    )
    assert timestep_evidence["status"] == "PASS_PARTIAL_RESOURCE_LIMIT"
    assert timestep_evidence["covered_e0_peak_kv_per_m"] == [90.0, 105.0]
    assert timestep_evidence["resource_limited_e0_peak_kv_per_m"] == [119.0]
    assert timestep_evidence["entries"][-1]["status"] == ("INCONCLUSIVE_RESOURCE_LIMIT")

    geometry_results = []
    for radius_m, n_cell_r, taper in (
        (1200.0, 240, (None, None)),
        (2400.0, 480, (None, None)),
        (10_000.0, 2000, (2000.0, 10_000.0)),
    ):
        result = _timestep_fixture_result(
            105.0, timestep_evidence["accepted_dt_s"]
        )
        result.update(
            {
                "domain_radius_m": radius_m,
                "n_cell_r": n_cell_r,
                "field_taper_r_start_m": taper[0],
                "field_taper_r_end_m": taper[1],
            }
        )
        geometry_results.append(result)
    geometry_certificate = build_geometry_certificate(
        radial_boundary_summary(geometry_results),
        tapered_domain_summary(geometry_results),
        timestep_evidence,
        resource_limited_e0={119.0},
    )
    assert geometry_certificate["status"] == "PASS_PARTIAL_RESOURCE_LIMIT"
    assert geometry_certificate["covered_e0_peak_kv_per_m"] == [105.0]
    assert geometry_certificate["entries"][-1]["status"] == ("INCONCLUSIVE_RESOURCE_LIMIT")


def test_all_physics_confirmatory_group_reports_both_threshold_deviations(tmp_path):
    cases = []
    profiles = {
        "field": load_field_profile(),
        "density": load_density_ratio_profile(),
        "threshold": load_threshold_profile(),
    }
    reference = coleman_dwyer_profile_reference(
        field=profiles["field"],
        density_ratio=profiles["density"],
        threshold_profile=profiles["threshold"],
        e0_peak_v_per_m=90000.0,
    )
    assert reference is not None
    # Frozen 2026-07-25 from the audited STP-anchored profile (same derivation
    # as test_audited_current_profile_reference_values).  The fixture below
    # manufactures its "measured" flux from this same estimator, so WITHOUT
    # these pins a self-consistent estimator bias (the density-anchor bug
    # class) would still classify CD_CONSISTENT: proven by a 20 percent
    # avalanche-length mutation that left the verdicts green.
    assert reference["curves"]["276"]["predicted_multiplication"] == pytest.approx(
        12.14913430926214, rel=1e-6
    )
    assert reference["curves"]["284"]["predicted_multiplication"] == pytest.approx(
        8.229421114141543, rel=1e-6
    )
    strict_ceilings = cd_population_ceilings(
        100_000,
        reference["curves"]["276"]["predicted_multiplication"],
    )
    start = reference["interval_start_altitude_m"]
    plane_z_m = build_cd_plane_z_m(reference, 1000)
    plane_altitudes = [value + ALTITUDE_AT_Z0_M for value in plane_z_m]
    assert len(plane_altitudes) > 2
    header = (
        "format_version,write_index,step,time_s,plane_index,altitude_m,"
        "all_tracked_up_weight,all_tracked_down_weight,"
        "local_runaway_up_weight,local_runaway_down_weight,"
        "e_ge_1mev_up_weight,e_ge_1mev_down_weight,"
        "local_runaway_up_r_weighted_m,local_runaway_down_r_weighted_m,"
        "local_runaway_up_r2_weighted_m2,local_runaway_down_r2_weighted_m2,"
        "core_total_ez_v_per_m,core_ambient_ez_v_per_m,"
        "core_field_perturbation_fraction\n"
    )
    for realization in range(100, 110):
        run_dir = tmp_path / f"r{realization}"
        run_dir.mkdir()
        blocks = []
        for write_index, time_s in enumerate((0.0, 8.0e-6, 9.0e-6, 10.0e-6)):
            for plane_index, altitude in enumerate(plane_altitudes):
                partial = measurement_interval_reference(
                    profiles, 90.0, plane_altitudes[0], altitude
                )
                flux = 100.0 * partial["284"]["predicted_multiplication"]
                # Endpoint-only results require positive source/downstream
                # flux, not a sign constraint on every intermediate plane.
                down_flux = 2.0 * flux if plane_index == 1 else 0.0
                blocks.append(
                    f"1,{write_index},{write_index},{time_s},"
                    f"{plane_index},{altitude},{flux},{down_flux},"
                    f"{flux},{down_flux},{flux},{down_flux},"
                    f"{28 * flux},0,{900 * flux},0,-90000,-90000,0\n"
                )
        (run_dir / "rrea_cd_plane_flux.csv").write_text(
            header + "".join(blocks),
            encoding="utf-8",
        )
        cases.append(
            {
                "run_dir": run_dir,
                "e0_kv": 90.0,
                "dt_s": 1.25e-9,
                "all_physics_audit": {
                    "passed": True,
                    "all_schema6_physics_enabled": True,
                    "exact_10us_observation_window": True,
                    "reason_codes": [],
                },
                "resample_activity": {},
                "population_policy": "strict_abort_v1",
                "clean_exit": True,
                "attempt_status": {
                    "latest_attempt_authenticated": True,
                    "attempt_history_authenticated": True,
                    "finalization_authenticated_to_latest_attempt": True,
                },
                "final_reduced_time_s": 10.0e-6,
                "actual_source_injection_complete": True,
                "final_spatial_moments": {
                    "time_s": 10.0e-6,
                    "axial_centroid_m": 1000.0,
                    "axial_rms_m": 100.0,
                    "radial_rms_m": 30.0,
                },
                "source_contract": {
                    "passed": True,
                    "schedule_sha256": f"{realization:064x}",
                    "fixed_source_z_m": start - ALTITUDE_AT_Z0_M,
                    "fixed_source_altitude_m": start,
                },
                "realization_id": realization,
                "group_signature": "same-contract",
                "provenance": {
                    "warpx_executable_sha256": "a" * 64,
                    "resolved_driver_arguments": {"max_grid_size": 64},
                },
                "run_contract": {"run_contract_sha256": "b" * 64},
                "transfer_contract": {
                    "format": "rrea_cd_transfer_contract_v1",
                    "transfer_contract_sha256": canonical_json_sha256(
                        {"format": "rrea_cd_transfer_contract_v1"}
                    ),
                },
                "summary": {
                    "seed_realization_id": realization,
                    "population_target_electron_macros": 0,
                    "stop_time_s": 10.0e-6,
                    "max_step": 8_000,
                    "strict_population_ceilings": strict_ceilings,
                    "macro_count": 100_000,
                    "cd_seed_design": "initial_100k_unit_weight",
                    "source_radius_m": 42.0,
                    "cd_plane_z_m": plane_z_m,
                    "domain_height_m": DOMAIN_HEIGHT_M,
                    "n_cell_r": 240,
                    "n_cell_z": 1000,
                    "ranks": 1,
                    "cpus_per_rank": 1,
                    "above_threshold_region": {
                        "injection_z_m": start - ALTITUDE_AT_Z0_M,
                        "injection_altitude_m": start,
                    },
                },
            }
        )
    result = summarize_group(
        cases,
        profiles,
        0.10,
    )
    assert "feedback_mode" not in result
    assert result["verdict"] == "CONSISTENT_EITHER"
    assert result["thresholds"]["284"]["verdict"] == "CD_CONSISTENT_284"
    assert result["thresholds"]["276"]["verdict"] == "CD_DEVIATES_LOW_276"
    assert result["result_classification"] == "SOURCE_CONDITIONED_ENDPOINT_10US"
    assert result["steady_state_growth_compatibility"]["eligible"] is False
    assert result["eligibility"]["actual_reduced_time_reaches_configured_stop"] is True
    assert result["eligibility"]["actual_plane_time_reaches_configured_stop"] is True
    assert result["eligibility"]["actual_video_time_reaches_configured_stop"] is True
    assert result["eligibility"]["complete_source_injection"] is True
    assert result["eligibility"]["deterministic_strict_ceilings_exact"] is True
    assert result["eligibility"]["positive_downstream_signed_flux"] is True
    assert (
        result["eligibility"]["positive_final_net_flux_on_all_fitted_planes"]
        is True
    )
    cases[0]["summary"]["cd_plane_z_m"][0] += 1.0
    with pytest.raises(SystemExit, match="canonical authenticated-profile"):
        summarize_group(cases, profiles, 0.10)
    cases[0]["summary"]["cd_plane_z_m"][0] -= 1.0
    cases[0]["source_contract"]["fixed_source_z_m"] += 1.0
    with pytest.raises(SystemExit, match="canonical authenticated-profile"):
        summarize_group(cases, profiles, 0.10)

