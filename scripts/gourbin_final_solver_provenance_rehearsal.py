"""Rehearse final-solver provenance shape without writing final-run evidence.

This generator is intentionally non-promoting.  It proves that the executable
RAM-light pilot and integrated process/binding smoke carry enough metadata to
assemble the required final-solver provenance schema, but it writes the result
under cases/gourbin_2024/final_solver_provenance_rehearsal instead of the
manifest-protected runs_gourbin_2024/<case>/final_solver_provenance.json path.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CONTRACT = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_provenance_contract"
    / "final_solver_provenance_contract.json"
)
DEFAULT_MANIFEST = ROOT / "runs_gourbin_2024" / "run_manifest.json"
DEFAULT_PILOT = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_execution_scaffold"
    / "ram_light_combined_particle_grid_binding_pilot"
    / "final_driver_ram_light_binding_pilot_summary.json"
)
DEFAULT_INTEGRATED = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_native_integrated_process_binding_smoke"
    / "native_integrated_process_binding_smoke_summary.json"
)
DEFAULT_FULL_SCHEDULE_OUTPUT_REHEARSAL = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_execution_scaffold"
    / "ram_light_combined_particle_grid_binding_pilot"
    / "final_driver_full_schedule_output_package_rehearsal"
    / "final_driver_full_schedule_output_package_rehearsal_summary.json"
)
DEFAULT_BINDING_READINESS = ROOT / "runs_gourbin_2024" / "final_binding_readiness.json"
DEFAULT_OUTPUT_DIR = (
    ROOT / "cases" / "gourbin_2024" / "final_solver_provenance_rehearsal"
)

READY_STATUS = "final_solver_provenance_rehearsal_ready_not_final_runs"
FAILED_STATUS = "final_solver_provenance_rehearsal_failed"
SCOPE = "provenance_rehearsal_only_not_final_solver_evidence_not_paper_promotion"
WOULD_FAIL_FINAL_VALIDATOR_REASON = (
    "rehearsal_artifact_not_written_to_manifest_final_solver_provenance_path"
)
PILOT_READY_STATUS = "final_driver_ram_light_binding_pilot_ready_not_final_runs"
INTEGRATED_READY_STATUS = "native_integrated_process_binding_smoke_ready_not_final_runs"
BINDING_READY_STATUS = (
    "final_binding_readiness_native_smokes_ready_final_particle_grid_unbound"
)
ARTIFACT_SCHEMA_ROLES = {
    "time_series.csv": "weighted_time_series_diagnostics",
    "density_profile.csv": "low_energy_density_profile",
    "field_profile.csv": "electric_field_profile",
    "summary.json": "per_case_summary",
    "field_collapse_metrics.json": "field_collapse_metrics",
    "macro_particle_counts.csv": "macro_particle_ram_noise_diagnostic",
    "low_energy_density_lt_1keV.npz": "low_energy_density_grid",
}


def load_json(path: Path) -> dict[str, Any]:
    if not path.exists():
        return {}
    return json.loads(path.read_text(encoding="utf-8"))


def workspace_path(path: Path | str) -> str:
    item = Path(path)
    try:
        return str(item.resolve().relative_to(ROOT))
    except (OSError, ValueError):
        return str(path)


def resolve_workspace_path(path: Path | str) -> Path:
    item = Path(path)
    return item if item.is_absolute() else ROOT / item


def equivalent_workspace_paths(left: Path | str, right: Path | str) -> bool:
    return workspace_path(resolve_workspace_path(left)) == workspace_path(
        resolve_workspace_path(right)
    )


def nearly_equal(left: Any, right: Any) -> bool:
    try:
        left_value = float(left)
        right_value = float(right)
    except (TypeError, ValueError):
        return left == right
    if math.isnan(left_value) or math.isnan(right_value):
        return False
    scale = max(abs(left_value), abs(right_value), 1.0)
    return abs(left_value - right_value) <= 1.0e-10 * scale


def by_case(payload: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {
        str(item.get("case_id")): item
        for item in payload.get("cases", payload.get("runs", []))
        if item.get("case_id")
    }


def int_value(value: Any, default: int = 0) -> int:
    try:
        return int(value)
    except (TypeError, ValueError):
        return default


def contract_ready(contract: dict[str, Any]) -> bool:
    return (
        contract.get("status") == "final_solver_provenance_contract_ready_not_final_runs"
        and contract.get("scope")
        == "provenance_contract_only_not_final_solver_evidence_not_paper_promotion"
        and int_value(contract.get("case_count"), -1) == 9
        and int_value(contract.get("validation_error_count"), -1) == 0
    )


def pilot_ready(pilot: dict[str, Any]) -> bool:
    return (
        pilot.get("status") == PILOT_READY_STATUS
        and pilot.get("scope")
        == "final_driver_ram_light_binding_pilot_only_not_final_solver_runs_not_paper_promotion"
        and int_value(pilot.get("case_count"), -1) == 9
        and int_value(pilot.get("ready_case_count"), -1) == 9
        and int_value(pilot.get("validation_error_count"), -1) == 0
        and pilot.get("driver_execute_path_exercised") is True
        and pilot.get("combined_particle_grid_driver_exercised") is True
        and pilot.get("actual_warpx_particle_container_used") is True
        and pilot.get("metadata_case_macro_pair_readback_ok") is True
        and pilot.get("charge_density_array_read_back") is True
        and pilot.get("current_arrays_read_back") is True
        and pilot.get("paper_grid_field_read_write_ready") is True
        and pilot.get("openpmd_readback", {}).get("openpmd_readable") is True
        and 0 < int_value(pilot.get("macro_particle_records_injected")) <= 100
        and pilot.get("single_real_electron_records_used") is False
        and pilot.get("final_particle_grid_bound") is False
        and pilot.get("final_run_validated") is False
        and pilot.get("launch_allowed") is False
    )


def integrated_ready(integrated: dict[str, Any]) -> bool:
    return (
        integrated.get("status") == INTEGRATED_READY_STATUS
        and integrated.get("scope")
        == "native_integrated_process_binding_smoke_only_not_executable_final_solver_not_paper_promotion"
        and int_value(integrated.get("case_count"), -1) == 9
        and int_value(integrated.get("ready_case_count"), -1) == 9
        and int_value(integrated.get("validation_error_count"), -1) == 0
        and integrated.get("same_native_session_exercised") is True
        and integrated.get("native_callback_registration_ok") is True
        and integrated.get("callbacks_cleared_before_particle_step") is True
        and integrated.get("research_process_path_ready") is True
        and integrated.get("particle_grid_binding_path_ready") is True
        and integrated.get("metadata_case_macro_pair_readback_ok") is True
        and integrated.get("charge_density_array_read_back") is True
        and integrated.get("current_arrays_read_back") is True
        and integrated.get("paper_grid_field_read_write_ready") is True
        and integrated.get("openpmd_readback", {}).get("openpmd_readable") is True
        and 0 < int_value(integrated.get("macro_particle_records_injected")) <= 100
        and integrated.get("single_real_electron_records_used") is False
        and integrated.get("particle_arrays_allocated_for_process_path") is False
        and integrated.get("final_particle_grid_bound") is False
        and integrated.get("final_run_validated") is False
        and integrated.get("launch_allowed") is False
    )


def binding_ready(binding: dict[str, Any]) -> bool:
    all_surfaces = {
        "warpx_particle_array_injection",
        "warpx_particle_push_state_readback",
        "warpx_charge_current_deposition_arrays",
        "warpx_paper_grid_field_read_write",
        "openpmd_final_diagnostic_writer",
    }
    return (
        binding.get("status") == BINDING_READY_STATUS
        and binding.get("scope")
        == "binding_readiness_only_not_final_solver_runs_not_paper_promotion"
        and int_value(binding.get("validation_error_count"), -1) == 0
        and binding.get("combined_particle_grid_binding_smoke_ready") is True
        and binding.get("integrated_process_binding_smoke_ready") is True
        and binding.get("final_particle_grid_bound") is False
        and binding.get("final_run_validated") is False
        and binding.get("launch_allowed") is False
        and set(binding.get("ready_final_solver_surfaces", [])) == set()
        and set(binding.get("native_smoke_ready_final_solver_surfaces", []))
        == all_surfaces
        and set(binding.get("unbound_final_solver_surfaces", [])) == all_surfaces
    )


def full_schedule_output_rehearsal_ready(payload: dict[str, Any]) -> bool:
    return (
        payload.get("status")
        == "final_driver_full_schedule_output_package_rehearsal_ready_not_final_runs"
        and payload.get("scope")
        == "final_driver_full_schedule_output_package_rehearsal_only_not_final_solver_run_not_paper_promotion"
        and int_value(payload.get("case_count"), -1) == 9
        and int_value(payload.get("ready_case_count"), -1) == 9
        and int_value(payload.get("validation_error_count"), -1) == 0
        and int_value(payload.get("expected_schedule_rows_per_case"), -1) == 10000
        and int_value(payload.get("total_seed_schedule_rows"), -1) == 90000
        and payload.get("sampled_schedule_only") is False
        and payload.get("full_schedule_bookkeeping_rehearsal") is True
        and payload.get("simulated_from_sampled_pilot_fields") is True
        and payload.get("physics_values_are_schema_rehearsal") is True
        and payload.get("single_real_electron_records_used") is False
        and payload.get("final_particle_grid_bound") is False
        and payload.get("final_run_validated") is False
        and payload.get("launch_allowed") is False
        and payload.get("would_write_final_solver_provenance") is False
        and payload.get("would_promote_manifest") is False
    )


def build_provenance_template(
    case_id: str,
    run: dict[str, Any],
    contract: dict[str, Any],
    contract_case: dict[str, Any],
    pilot: dict[str, Any],
    integrated: dict[str, Any],
    full_schedule_case: dict[str, Any],
) -> dict[str, Any]:
    cap_policy = run.get("active_macro_particle_cap_policy", {})
    pywarpx_env = pilot.get("pywarpx_environment", {})
    expected_seed_rows = int_value(
        contract_case.get("same_setup_required_values", {})
        .get("fixed_source", {})
        .get("seed_macro_particles"),
        int_value(cap_policy.get("seed_macro_particles"), 0),
    )
    expected_artifacts = contract_case.get("expected_output_artifacts", {})
    return {
        "provenance_kind": "final_solver_execution",
        "case_id": case_id,
        "run_id": f"{case_id}_final_paper_run_provenance_template",
        "solver_class": "WarpX RZ weighted macro-particle final solver",
        "solver_version": {
            "final_run_must_record_exact_warpx_version": True,
            "pilot_pywarpx_path": pywarpx_env.get("pywarpx_path", "missing"),
            "pilot_openpmd_api_path": pywarpx_env.get("openpmd_api_path", "missing"),
        },
        "execution_mode": "final_paper_run",
        "execution_command": (
            "python scripts\\gourbin_pywarpx_final_driver.py "
            f"--case-id {case_id} --execute --execution-mode final_paper_run"
        ),
        "execution_start_utc": "recorded_by_real_final_run",
        "execution_end_utc": "recorded_by_real_final_run",
        "input_deck_path": contract_case.get("warpx_rz_template_path", ""),
        "seed_schedule_path": contract_case.get("seed_schedule_path", ""),
        "output_dir": contract_case.get("expected_output_dir", ""),
        "same_setup": contract_case.get("same_setup_required_values", {}),
        "macro_particle_policy": {
            "uses_weighted_macro_particle_electrons": True,
            "uses_weighted_macro_particle_photons": True,
            "single_real_electron_records_disallowed": True,
            "macro_particle_counts_reported_separately": True,
            "charge_current_and_density_deposition_use_weights": True,
            "low_energy_electrons_are_grid_density_lt_1keV": True,
            "active_macro_particle_caps_declared": True,
            "uses_single_real_electron_records": False,
            "uses_legacy_mcc_tables": False,
            "active_macro_particle_cap_policy": {
                "seed_macro_particles": cap_policy.get("seed_macro_particles"),
                "electron_macro_particles": cap_policy.get("electron_macro_particles"),
                "photon_macro_particles": cap_policy.get("photon_macro_particles"),
            },
            "pilot_macro_particle_records_injected": pilot.get(
                "macro_particle_records_injected"
            ),
            "integrated_smoke_macro_particle_records_injected": integrated.get(
                "macro_particle_records_injected"
            ),
            "full_schedule_rehearsal_seed_macro_particles": full_schedule_case.get(
                "seed_schedule_emitted_macro_particles"
            ),
            "full_schedule_rehearsal_remaining_macro_particles": (
                full_schedule_case.get("seed_schedule_remaining_macro_particles")
            ),
            "metadata_identity_key": "(case_index, macro_index)",
            "template_values_are_requirements_not_final_runtime_claims": True,
        },
        "fixed_seed_schedule_bookkeeping": {
            "full_schedule_bookkeeping_rehearsal": full_schedule_case.get(
                "full_schedule_bookkeeping_rehearsal"
            ),
            "sampled_schedule_only": full_schedule_case.get("sampled_schedule_only"),
            "simulated_from_sampled_pilot_fields": full_schedule_case.get(
                "simulated_from_sampled_pilot_fields"
            ),
            "physics_values_are_schema_rehearsal": full_schedule_case.get(
                "physics_values_are_schema_rehearsal"
            ),
            "expected_seed_macro_particles": expected_seed_rows,
            "seed_schedule_row_count": full_schedule_case.get(
                "seed_schedule_row_count"
            ),
            "seed_schedule_emitted_macro_particles": full_schedule_case.get(
                "seed_schedule_emitted_macro_particles"
            ),
            "seed_schedule_remaining_macro_particles": full_schedule_case.get(
                "seed_schedule_remaining_macro_particles"
            ),
            "injected_physical_electrons": full_schedule_case.get(
                "injected_physical_electrons"
            ),
            "template_values_are_requirements_not_final_runtime_claims": True,
            "does_not_write_manifest_final_solver_provenance": True,
        },
        "physics_modules": {
            "research_electron_collision_transport": True,
            "bremsstrahlung_photon_source": True,
            "xcom_photon_transport_events": True,
            "low_energy_fluid_update": True,
            "conductivity_coupled_field_update": True,
            "weighted_diagnostics": True,
            "final_run_must_record_module_versions_and_inputs": True,
        },
        "diagnostics": {
            "time_series_weighted_counts": True,
            "density_profile_low_energy_grid": True,
            "field_profile_and_collapse_metrics": True,
            "macro_particle_counts_vs_time": True,
            "injected_physical_count_vs_time": True,
            "openpmd_final_diagnostic_writer": True,
            "openpmd_readback_rehearsed_in_pilot": (
                pilot.get("openpmd_readback", {}).get("openpmd_readable") is True
            ),
        },
        "output_artifacts": {
            name: {
                "path": path,
                "bytes": "recorded_by_real_final_run",
                "sha256": "recorded_by_real_final_run",
                "schema_role": ARTIFACT_SCHEMA_ROLES.get(
                    name, "required_final_output_artifact"
                ),
                "template_values_are_requirements_not_final_runtime_claims": True,
            }
            for name, path in expected_artifacts.items()
        },
        "independent_assessment": {
            "setup_frozen_before_author_comparison": True,
            "author_targets_not_used_to_tune_this_run": True,
            "post_run_comparison_only": True,
            "author_targets_used_to_tune_this_run": False,
        },
    }


def add_template_issues(
    template: dict[str, Any],
    run: dict[str, Any],
    contract: dict[str, Any],
    contract_case: dict[str, Any],
    issues: list[str],
) -> None:
    missing = [
        field
        for field in contract.get("required_provenance_fields", [])
        if field not in template
    ]
    if missing:
        issues.append("template_required_fields_missing:" + ",".join(missing))
    if template.get("provenance_kind") != "final_solver_execution":
        issues.append("template_provenance_kind_not_final_solver_execution")
    if template.get("case_id") != contract_case.get("case_id"):
        issues.append("template_case_id_mismatch")
    if not equivalent_workspace_paths(
        template.get("seed_schedule_path", ""),
        contract_case.get("seed_schedule_path", ""),
    ):
        issues.append("template_seed_schedule_path_mismatch")
    if not equivalent_workspace_paths(
        template.get("input_deck_path", ""),
        contract_case.get("warpx_rz_template_path", ""),
    ):
        issues.append("template_input_deck_path_mismatch")
    if not equivalent_workspace_paths(
        template.get("output_dir", ""),
        contract_case.get("expected_output_dir", run.get("run_dir", "")),
    ):
        issues.append("template_output_dir_mismatch")

    same_setup = template.get("same_setup", {})
    mismatches = [
        key
        for key, expected in contract_case.get("same_setup_required_values", {}).items()
        if not nearly_equal(same_setup.get(key), expected)
    ]
    if mismatches:
        issues.append("template_same_setup_mismatch:" + ",".join(mismatches))

    for section, keys in contract.get("required_true_flags", {}).items():
        payload = template.get(section, {})
        for key in keys:
            if payload.get(key) is not True:
                issues.append(f"template_{section}.{key}_not_true")
    for section, keys in contract.get("required_false_flags", {}).items():
        payload = template.get(section, {})
        for key in keys:
            if payload.get(key) is not False:
                issues.append(f"template_{section}.{key}_not_false")

    caps = contract.get("required_macro_particle_caps", {})
    observed_caps = template.get("macro_particle_policy", {}).get(
        "active_macro_particle_cap_policy", {}
    )
    cap_map = {
        "seed_macro_particles_max": "seed_macro_particles",
        "active_electron_macro_particles_max": "electron_macro_particles",
        "active_photon_macro_particles_max": "photon_macro_particles",
    }
    for required_key, observed_key in cap_map.items():
        required_value = int_value(caps.get(required_key), 0)
        observed_value = int_value(observed_caps.get(observed_key), -1)
        if observed_value < 0:
            issues.append(f"template_macro_particle_policy.{observed_key}_missing")
        elif required_value and observed_value > required_value:
            issues.append(
                f"template_macro_particle_policy.{observed_key}_exceeds_contract"
            )

    artifacts = template.get("output_artifacts", {})
    expected_artifacts = contract_case.get("expected_output_artifacts", {})
    required_files = list(contract.get("required_output_artifact_files", []))
    required_fields = set(contract.get("required_output_artifact_fields", []))
    if not isinstance(artifacts, dict):
        issues.append("template_output_artifacts_not_dict")
        return
    missing_artifacts = [name for name in required_files if name not in artifacts]
    if missing_artifacts:
        issues.append("template_output_artifacts_missing:" + ",".join(missing_artifacts))
    for name in required_files:
        if name not in artifacts:
            continue
        artifact = artifacts.get(name)
        if not isinstance(artifact, dict):
            issues.append(f"template_output_artifacts.{name}_not_dict")
            continue
        missing_fields = sorted(required_fields - set(artifact))
        if missing_fields:
            issues.append(
                f"template_output_artifacts.{name}_fields_missing:"
                + ",".join(missing_fields)
            )
        expected_path = expected_artifacts.get(name)
        if expected_path and not equivalent_workspace_paths(
            artifact.get("path", ""), expected_path
        ):
            issues.append(f"template_output_artifacts.{name}_path_mismatch")


def build_case(
    contract: dict[str, Any],
    contract_case: dict[str, Any],
    run: dict[str, Any],
    pilot_case: dict[str, Any],
    integrated_case: dict[str, Any],
    full_schedule_case: dict[str, Any],
    pilot: dict[str, Any],
    integrated: dict[str, Any],
    output_dir: Path,
) -> dict[str, Any]:
    case_id = str(contract_case.get("case_id", run.get("case_id", "")))
    rehearsal_dir = output_dir / case_id
    rehearsal_path = rehearsal_dir / "final_solver_provenance_rehearsal.json"
    template = build_provenance_template(
        case_id, run, contract, contract_case, pilot, integrated, full_schedule_case
    )
    issues: list[str] = []
    expected_seed_rows = int_value(
        contract_case.get("same_setup_required_values", {})
        .get("fixed_source", {})
        .get("seed_macro_particles"),
        int_value(run.get("active_macro_particle_cap_policy", {}).get("seed_macro_particles"), 0),
    )
    if not contract_case:
        issues.append("case_missing_from_provenance_contract")
    if contract_case.get("status") != "provenance_contract_case_ready_not_final_evidence":
        issues.append("contract_case_not_ready")
    if not run:
        issues.append("case_missing_from_run_manifest")
    if not pilot_case:
        issues.append("case_missing_from_guarded_pilot_summary")
    if pilot_case and pilot_case.get("status") != (
        "native_combined_particle_grid_binding_smoke_ready_not_final_run"
    ):
        issues.append("guarded_pilot_case_not_ready")
    if pilot_case.get("metadata_case_macro_pair_readback_ok") is not True:
        issues.append("guarded_pilot_case_macro_pair_readback_not_ok")
    if pilot_case.get("final_run_validated") is not False:
        issues.append("guarded_pilot_case_final_run_validated_not_false")
    if not integrated_case:
        issues.append("case_missing_from_integrated_smoke_summary")
    if integrated_case and integrated_case.get("status") != (
        "native_integrated_process_binding_smoke_ready_not_final_run"
    ):
        issues.append("integrated_smoke_case_not_ready")
    if integrated_case.get("research_process_ready") is not True:
        issues.append("integrated_smoke_case_research_process_not_ready")
    if integrated_case.get("metadata_case_macro_pair_readback_ok") is not True:
        issues.append("integrated_smoke_case_macro_pair_readback_not_ok")
    if integrated_case.get("final_run_validated") is not False:
        issues.append("integrated_smoke_case_final_run_validated_not_false")
    if not full_schedule_case:
        issues.append("case_missing_from_full_schedule_output_rehearsal")
    if full_schedule_case and full_schedule_case.get("status") != (
        "final_driver_full_schedule_output_package_rehearsal_ready_not_final_run"
    ):
        issues.append("full_schedule_output_rehearsal_case_not_ready")
    if full_schedule_case.get("sampled_schedule_only") is not False:
        issues.append("full_schedule_output_rehearsal_sampled_schedule_only_not_false")
    if full_schedule_case.get("full_schedule_bookkeeping_rehearsal") is not True:
        issues.append("full_schedule_bookkeeping_rehearsal_not_true")
    if full_schedule_case.get("physics_values_are_schema_rehearsal") is not True:
        issues.append("full_schedule_physics_values_not_marked_schema_rehearsal")
    if full_schedule_case.get("final_run_validated") is not False:
        issues.append("full_schedule_output_rehearsal_final_run_validated_not_false")
    if full_schedule_case.get("launch_allowed") is not False:
        issues.append("full_schedule_output_rehearsal_launch_allowed_not_false")
    if (
        expected_seed_rows
        and int_value(full_schedule_case.get("seed_schedule_emitted_macro_particles"), -1)
        != expected_seed_rows
    ):
        issues.append("full_schedule_emitted_macro_particles_not_expected_seed_rows")
    if int_value(full_schedule_case.get("seed_schedule_remaining_macro_particles"), -1) != 0:
        issues.append("full_schedule_remaining_macro_particles_not_zero")
    if equivalent_workspace_paths(
        rehearsal_path,
        contract_case.get("expected_provenance_path", ""),
    ):
        issues.append("rehearsal_path_equals_manifest_final_provenance_path")
    add_template_issues(template, run, contract, contract_case, issues)

    ready = not issues
    return {
        "case_id": case_id,
        "injection_rate_per_s": contract_case.get(
            "injection_rate_per_s", run.get("injection_rate_per_s")
        ),
        "status": (
            "final_solver_provenance_rehearsal_case_ready_not_final_run"
            if ready
            else "final_solver_provenance_rehearsal_case_failed"
        ),
        "rehearsal_path": workspace_path(rehearsal_path),
        "expected_final_solver_provenance_path": contract_case.get(
            "expected_provenance_path", ""
        ),
        "schema_required_field_count": len(contract.get("required_provenance_fields", [])),
        "schema_required_fields_present": not any(
            issue.startswith("template_required_fields_missing") for issue in issues
        ),
        "template_provenance_kind": template.get("provenance_kind"),
        "pilot_sampled_schedule_rows": pilot_case.get("sampled_schedule_rows"),
        "integrated_sampled_particle_rows": integrated_case.get(
            "sampled_particle_rows"
        ),
        "full_schedule_bookkeeping_rehearsal": full_schedule_case.get(
            "full_schedule_bookkeeping_rehearsal"
        ),
        "full_schedule_physics_values_are_schema_rehearsal": full_schedule_case.get(
            "physics_values_are_schema_rehearsal"
        ),
        "full_schedule_sampled_schedule_only": full_schedule_case.get(
            "sampled_schedule_only"
        ),
        "full_schedule_seed_macro_particles_expected": expected_seed_rows,
        "full_schedule_seed_macro_particles_emitted": full_schedule_case.get(
            "seed_schedule_emitted_macro_particles"
        ),
        "full_schedule_seed_macro_particles_remaining": full_schedule_case.get(
            "seed_schedule_remaining_macro_particles"
        ),
        "final_solver_provenance_ready": False,
        "writes_manifest_final_solver_provenance": False,
        "final_run_validated": False,
        "launch_allowed": False,
        "would_fail_final_validator_reason": WOULD_FAIL_FINAL_VALIDATOR_REASON,
        "validation_error_count": len(issues),
        "validation_errors": issues,
        "would_be_final_solver_provenance_template": template,
    }


def write_case_files(output_dir: Path, cases: list[dict[str, Any]]) -> None:
    for case in cases:
        path = ROOT / case["rehearsal_path"]
        path.parent.mkdir(parents=True, exist_ok=True)
        payload = {
            "description": "Per-case non-promoting final-solver provenance rehearsal.",
            "generated_by": "scripts/gourbin_final_solver_provenance_rehearsal.py",
            "status": case["status"],
            "scope": SCOPE,
            "case_id": case["case_id"],
            "final_solver_provenance_ready": False,
            "writes_manifest_final_solver_provenance": False,
            "final_run_validated": False,
            "launch_allowed": False,
            "would_fail_final_validator_reason": WOULD_FAIL_FINAL_VALIDATOR_REASON,
            "expected_final_solver_provenance_path": case[
                "expected_final_solver_provenance_path"
            ],
            "full_schedule_bookkeeping_rehearsal": case[
                "full_schedule_bookkeeping_rehearsal"
            ],
            "full_schedule_physics_values_are_schema_rehearsal": case[
                "full_schedule_physics_values_are_schema_rehearsal"
            ],
            "full_schedule_sampled_schedule_only": case[
                "full_schedule_sampled_schedule_only"
            ],
            "full_schedule_seed_macro_particles_expected": case[
                "full_schedule_seed_macro_particles_expected"
            ],
            "full_schedule_seed_macro_particles_emitted": case[
                "full_schedule_seed_macro_particles_emitted"
            ],
            "full_schedule_seed_macro_particles_remaining": case[
                "full_schedule_seed_macro_particles_remaining"
            ],
            "validation_error_count": case["validation_error_count"],
            "validation_errors": case["validation_errors"],
            "would_be_final_solver_provenance_template": case[
                "would_be_final_solver_provenance_template"
            ],
        }
        path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


def write_csv(path: Path, cases: list[dict[str, Any]]) -> None:
    fieldnames = [
        "case_id",
        "status",
        "final_solver_provenance_ready",
        "writes_manifest_final_solver_provenance",
        "final_run_validated",
        "launch_allowed",
        "schema_required_fields_present",
        "pilot_sampled_schedule_rows",
        "integrated_sampled_particle_rows",
        "full_schedule_bookkeeping_rehearsal",
        "full_schedule_physics_values_are_schema_rehearsal",
        "full_schedule_sampled_schedule_only",
        "full_schedule_seed_macro_particles_expected",
        "full_schedule_seed_macro_particles_emitted",
        "full_schedule_seed_macro_particles_remaining",
        "validation_error_count",
        "validation_errors",
        "rehearsal_path",
        "expected_final_solver_provenance_path",
        "would_fail_final_validator_reason",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for case in cases:
            row = {name: case.get(name, "") for name in fieldnames}
            row["validation_errors"] = "; ".join(case.get("validation_errors", []))
            writer.writerow(row)


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Final-Solver Provenance Rehearsal",
        "",
        "Generated by `scripts/gourbin_final_solver_provenance_rehearsal.py`.",
        "",
        "This is a schema rehearsal only. It does not write",
        "`runs_gourbin_2024/<case>/final_solver_provenance.json`, does not launch",
        "final paper runs, and does not promote any candidate output.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Scope: `{payload['scope']}`.",
        f"- Case count: `{payload['case_count']}`.",
        f"- Rehearsal-ready cases: `{payload['ready_case_count']}`.",
        f"- Validation errors: `{payload['validation_error_count']}`.",
        f"- Final provenance-ready cases: `{payload['final_solver_provenance_ready_count']}`.",
        f"- Writes manifest final provenance: `{payload['writes_manifest_final_solver_provenance']}`.",
        f"- Pilot execution ready: `{payload['pilot_execution_ready']}`.",
        f"- Integrated process/binding smoke ready: `{payload['integrated_process_binding_smoke_ready']}`.",
        f"- Full-schedule output rehearsal ready: `{payload['full_schedule_output_rehearsal_ready']}`.",
        f"- Full-schedule rows represented: `{payload['full_schedule_total_seed_schedule_rows']}`.",
        f"- Full-schedule bookkeeping rehearsal: `{payload['full_schedule_bookkeeping_rehearsal']}`.",
        f"- Final particle/grid bound: `{payload['final_particle_grid_bound']}`.",
        "",
        "## Cases",
        "",
        "| Case | Rehearsal Ready | Final Provenance Ready | Rehearsal Path |",
        "| --- | ---: | ---: | --- |",
    ]
    for case in payload["cases"]:
        lines.append(
            f"| `{case['case_id']}` | `{case['validation_error_count'] == 0}` | "
            f"`{case['final_solver_provenance_ready']}` | "
            f"`{case['rehearsal_path']}` |"
        )
    lines.extend(
        [
            "",
            "The nested `would_be_final_solver_provenance_template` objects are",
            "requirements-shaped templates. They are not final runtime claims and",
            "are deliberately kept outside the manifest provenance path.",
        ]
    )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--contract", type=Path, default=DEFAULT_CONTRACT)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--pilot-summary", type=Path, default=DEFAULT_PILOT)
    parser.add_argument(
        "--integrated-smoke-summary", type=Path, default=DEFAULT_INTEGRATED
    )
    parser.add_argument(
        "--full-schedule-output-rehearsal",
        type=Path,
        default=DEFAULT_FULL_SCHEDULE_OUTPUT_REHEARSAL,
    )
    parser.add_argument(
        "--binding-readiness", type=Path, default=DEFAULT_BINDING_READINESS
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    contract = load_json(args.contract)
    manifest = load_json(args.manifest)
    pilot = load_json(args.pilot_summary)
    integrated = load_json(args.integrated_smoke_summary)
    full_schedule_output = load_json(args.full_schedule_output_rehearsal)
    binding = load_json(args.binding_readiness)

    contract_cases = by_case(contract)
    manifest_cases = by_case(manifest)
    pilot_cases = by_case(pilot)
    integrated_cases = by_case(integrated)
    full_schedule_cases = by_case(full_schedule_output)

    cases = [
        build_case(
            contract,
            contract_case,
            manifest_cases.get(case_id, {}),
            pilot_cases.get(case_id, {}),
            integrated_cases.get(case_id, {}),
            full_schedule_cases.get(case_id, {}),
            pilot,
            integrated,
            args.output_dir,
        )
        for case_id, contract_case in contract_cases.items()
    ]
    ready_count = sum(1 for case in cases if case["validation_error_count"] == 0)
    validation_errors: list[str] = []
    if not contract_ready(contract):
        validation_errors.append("provenance_contract_not_ready")
    if not pilot_ready(pilot):
        validation_errors.append("guarded_pilot_execution_not_ready")
    if not integrated_ready(integrated):
        validation_errors.append("integrated_process_binding_smoke_not_ready")
    if not full_schedule_output_rehearsal_ready(full_schedule_output):
        validation_errors.append("full_schedule_output_rehearsal_not_ready")
    if not binding_ready(binding):
        validation_errors.append("final_binding_readiness_not_in_expected_smoke_state")
    if len(cases) != 9:
        validation_errors.append("case_count_not_9")
    if ready_count != len(cases):
        validation_errors.append("case_rehearsal_validation_errors_present")

    validation_error_count = len(validation_errors) + sum(
        case["validation_error_count"] for case in cases
    )
    status = (
        READY_STATUS
        if len(cases) == 9 and ready_count == 9 and validation_error_count == 0
        else FAILED_STATUS
    )
    args.output_dir.mkdir(parents=True, exist_ok=True)
    write_case_files(args.output_dir, cases)

    payload = {
        "description": "Non-promoting final-solver provenance schema rehearsal for Gourbin paper cases.",
        "generated_by": "scripts/gourbin_final_solver_provenance_rehearsal.py",
        "status": status,
        "scope": SCOPE,
        "contract_path": workspace_path(args.contract),
        "manifest_path": workspace_path(args.manifest),
        "pilot_summary_path": workspace_path(args.pilot_summary),
        "integrated_smoke_summary_path": workspace_path(args.integrated_smoke_summary),
        "full_schedule_output_rehearsal_path": workspace_path(
            args.full_schedule_output_rehearsal
        ),
        "binding_readiness_path": workspace_path(args.binding_readiness),
        "case_count": len(cases),
        "ready_case_count": ready_count,
        "validation_error_count": validation_error_count,
        "validation_errors": validation_errors,
        "contract_ready": contract_ready(contract),
        "pilot_execution_ready": pilot_ready(pilot),
        "pilot_execution_status": pilot.get("status", "missing"),
        "pilot_macro_particle_records_injected": pilot.get(
            "macro_particle_records_injected"
        ),
        "integrated_process_binding_smoke_ready": integrated_ready(integrated),
        "integrated_process_binding_smoke_status": integrated.get("status", "missing"),
        "integrated_macro_particle_records_injected": integrated.get(
            "macro_particle_records_injected"
        ),
        "full_schedule_output_rehearsal_ready": (
            full_schedule_output_rehearsal_ready(full_schedule_output)
        ),
        "full_schedule_output_rehearsal_status": full_schedule_output.get(
            "status", "missing"
        ),
        "full_schedule_total_seed_schedule_rows": full_schedule_output.get(
            "total_seed_schedule_rows"
        ),
        "full_schedule_expected_schedule_rows_per_case": full_schedule_output.get(
            "expected_schedule_rows_per_case"
        ),
        "full_schedule_bookkeeping_rehearsal": full_schedule_output.get(
            "full_schedule_bookkeeping_rehearsal"
        ),
        "full_schedule_sampled_schedule_only": full_schedule_output.get(
            "sampled_schedule_only"
        ),
        "full_schedule_physics_values_are_schema_rehearsal": (
            full_schedule_output.get("physics_values_are_schema_rehearsal")
        ),
        "binding_readiness_ready": binding_ready(binding),
        "binding_readiness_status": binding.get("status", "missing"),
        "final_particle_grid_bound": False,
        "final_run_validated": False,
        "launch_allowed": False,
        "writes_manifest_final_solver_provenance": False,
        "manifest_final_solver_provenance_files_written": False,
        "final_solver_provenance_ready_count": 0,
        "would_fail_final_validator_reason": WOULD_FAIL_FINAL_VALIDATOR_REASON,
        "required_provenance_fields": contract.get("required_provenance_fields", []),
        "required_true_flags": contract.get("required_true_flags", {}),
        "required_false_flags": contract.get("required_false_flags", {}),
        "required_macro_particle_caps": contract.get(
            "required_macro_particle_caps", {}
        ),
        "cases": cases,
    }

    summary_json = args.output_dir / "final_solver_provenance_rehearsal_summary.json"
    summary_csv = args.output_dir / "final_solver_provenance_rehearsal_summary.csv"
    summary_md = args.output_dir / "final_solver_provenance_rehearsal_summary.md"
    summary_json.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_csv(summary_csv, cases)
    write_markdown(summary_md, payload)
    print(
        "Wrote final-solver provenance rehearsal; "
        f"status={status} cases={len(cases)} ready={ready_count} "
        "final_provenance_ready=0"
    )
    if status == FAILED_STATUS:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
