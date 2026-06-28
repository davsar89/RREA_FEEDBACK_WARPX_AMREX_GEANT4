"""Generate the RAM-safe final-run execution plan for Gourbin paper cases.

This is a non-executing runbook.  It binds each paper-rate case to the frozen
inputs, required output directory, required provenance file, dry-run command,
and explicit launch blockers.  It deliberately keeps launch disabled until
resource admission and prelaunch clearance exist, while keeping final
particle/grid binding evidence as an after-dispatch validation requirement.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CASE_MATRIX = ROOT / "cases" / "gourbin_2024" / "case_matrix.json"
DEFAULT_RUN_MANIFEST = ROOT / "runs_gourbin_2024" / "run_manifest.json"
DEFAULT_PROVENANCE_CONTRACT = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_provenance_contract"
    / "final_solver_provenance_contract.json"
)
DEFAULT_PROVENANCE_REHEARSAL = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_provenance_rehearsal"
    / "final_solver_provenance_rehearsal_summary.json"
)
DEFAULT_EXECUTION_SCAFFOLD = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_execution_scaffold"
    / "execution_scaffold_summary.json"
)
DEFAULT_RUNTIME_HOOK_READINESS = (
    ROOT / "runs_gourbin_2024" / "final_runtime_hook_readiness.json"
)
DEFAULT_RESOURCE_BUDGET_READINESS = (
    ROOT / "runs_gourbin_2024" / "final_resource_budget_readiness.json"
)
DEFAULT_RESOURCE_APPROVAL_REQUEST = (
    ROOT / "runs_gourbin_2024" / "final_resource_approval_request.json"
)
DEFAULT_RESOURCE_ADMISSION_GUARD = (
    ROOT / "runs_gourbin_2024" / "final_resource_admission_guard.json"
)
DEFAULT_DISPATCH_CONFIRMATION_GUARD = (
    ROOT / "runs_gourbin_2024" / "final_dispatch_confirmation_guard.json"
)
DEFAULT_OUTPUT_DIR = ROOT / "runs_gourbin_2024"

READY_STATUS = "final_run_execution_plan_ready_not_executed"
FAILED_STATUS = "final_run_execution_plan_failed"
SCOPE = "execution_plan_only_not_final_solver_runs_not_paper_promotion"
UNBOUND_SURFACE_BLOCKERS = {
    "warpx_particle_array_injection": "final_particle_array_injection_not_bound",
    "warpx_particle_push_state_readback": "final_particle_push_state_readback_not_bound",
    "warpx_charge_current_deposition_arrays": "final_charge_current_deposition_arrays_not_bound",
    "warpx_paper_grid_field_read_write": "final_paper_grid_field_read_write_not_bound",
    "openpmd_final_diagnostic_writer": "openpmd_final_diagnostic_writer_not_bound",
}
FINAL_PARTICLE_GRID_BLOCKER = "final_particle_grid_not_bound"
RESOURCE_BUDGET_BLOCKER = "requires_explicit_resource_budget_before_large_run"
RESOURCE_BUDGET_MISSING_BLOCKER = "final_resource_budget_readiness_missing"
FINAL_PAPER_GUARD_BLOCKER = "final_paper_run_guard_refuses_until_prerequisites_ready"
DISPATCH_CONFIRMATION_BLOCKER = (
    "requires_explicit_final_dispatch_confirmation_before_real_run"
)
RESOURCE_BUDGET_ESTIMATED_STATUS = (
    "final_resource_budget_estimated_approval_required_not_final_runs"
)
RESOURCE_BUDGET_APPROVED_STATUS = "final_resource_budget_approved_not_executed"
RESOURCE_APPROVAL_REQUEST_READY_STATUS = (
    "final_resource_approval_request_ready_not_approved_not_final_runs"
)
PROVENANCE_REHEARSAL_READY_STATUS = (
    "final_solver_provenance_rehearsal_ready_not_final_runs"
)
POSTRUN_PROMOTION_BLOCKERS = {
    "final_solver_provenance_missing_until_real_run_finishes",
    "manifest_still_points_to_candidate_outputs",
}
FINAL_BINDING_RUNTIME_EVIDENCE_PHASE = "runtime_binding_evidence_after_dispatch"
REQUIRED_AFTER_REAL_RUN_COMMANDS = [
    "python scripts\\validate_gourbin_final_runs.py",
    "python scripts\\generate_gourbin_final_solver_provenance_write_guard.py",
    "python scripts\\validate_gourbin_final_solver_provenance.py",
    "python scripts\\generate_gourbin_final_validator_promotion_guard.py",
    "python scripts\\gourbin_final_promotion_readiness_audit.py",
    "python scripts\\classify_gourbin_candidate_outcome.py",
    "python scripts\\gourbin_reproduction_report.py",
    "python scripts\\generate_gourbin_code_bundle.py",
]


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


def final_driver_invocation(
    python_executable: str,
    case_id: str,
    execution_mode: str | None = None,
) -> str:
    command = (
        f"{python_executable} scripts\\gourbin_pywarpx_final_driver.py "
        f"--case-id {case_id}"
    )
    if execution_mode:
        command += f" --execute --execution-mode {execution_mode}"
    return command


def guarded_pilot_invocation(python_executable: str) -> str:
    return (
        final_driver_invocation(
            python_executable,
            "all",
            "ram_light_combined_particle_grid_binding_pilot",
        )
        + " --pilot-rows-per-case 10"
    )


def final_paper_invocation(
    python_executable: str,
    case_id: str,
    *,
    resource_guard_path: Path,
    dispatch_confirmation_guard_path: Path,
) -> str:
    return (
        final_driver_invocation(
            python_executable,
            case_id,
            "final_paper_run",
        )
        + f" --resource-admission-guard {workspace_path(resource_guard_path)}"
        + f" --dispatch-confirmation-guard {workspace_path(dispatch_confirmation_guard_path)}"
    )


def by_case(payload: dict[str, Any], key: str = "case_id") -> dict[str, dict[str, Any]]:
    return {
        str(item.get(key)): item
        for item in payload.get("cases", payload.get("runs", []))
        if item.get(key)
    }


def int_value(value: Any, default: int = 0) -> int:
    try:
        return int(value)
    except (TypeError, ValueError):
        return default


def float_value(value: Any, default: float = 0.0) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def split_blocker_phases(blockers: list[str]) -> tuple[list[str], list[str]]:
    unique = sorted(set(blockers))
    postrun = [item for item in unique if item in POSTRUN_PROMOTION_BLOCKERS]
    prelaunch = [item for item in unique if item not in POSTRUN_PROMOTION_BLOCKERS]
    return prelaunch, postrun


def resource_budget_summary(payload: dict[str, Any]) -> dict[str, Any]:
    if not payload:
        return {
            "status": "missing",
            "estimate_ready": False,
            "approved": False,
            "approved_budget_sufficient": False,
            "explicit_resource_budget_approved": False,
            "resource_budget_blocker": RESOURCE_BUDGET_MISSING_BLOCKER,
            "serial_conservative_peak_gib": None,
            "approved_concurrency_conservative_peak_gib": None,
            "all_cases_concurrent_conservative_peak_gib": None,
            "all_cases_openpmd_disk_gib": None,
            "case_by_id": {},
        }

    status = str(payload.get("status", "missing"))
    validation_ok = int_value(payload.get("validation_error_count"), -1) == 0
    case_count_ok = int_value(payload.get("case_count")) == 9
    launch_disabled = payload.get("launch_allowed") is False
    caps_ok = payload.get("macro_particle_caps_preserved") is True
    serial_peak = float_value(payload.get("serial_conservative_peak_gib"), -1.0)
    estimate_ready = (
        status in {RESOURCE_BUDGET_ESTIMATED_STATUS, RESOURCE_BUDGET_APPROVED_STATUS}
        and validation_ok
        and case_count_ok
        and launch_disabled
        and caps_ok
        and serial_peak > 0.0
    )
    approved = (
        estimate_ready
        and status == RESOURCE_BUDGET_APPROVED_STATUS
        and payload.get("explicit_resource_budget_approved") is True
        and payload.get("approved_budget_sufficient") is True
    )
    blocker = ""
    if not estimate_ready:
        blocker = RESOURCE_BUDGET_MISSING_BLOCKER
    elif not approved:
        blocker = RESOURCE_BUDGET_BLOCKER
    return {
        "status": status,
        "estimate_ready": estimate_ready,
        "approved": approved,
        "approved_budget_sufficient": payload.get("approved_budget_sufficient") is True,
        "explicit_resource_budget_approved": (
            payload.get("explicit_resource_budget_approved") is True
        ),
        "resource_budget_blocker": blocker,
        "serial_conservative_peak_gib": payload.get("serial_conservative_peak_gib"),
        "approved_concurrency_conservative_peak_gib": payload.get(
            "approved_concurrency_conservative_peak_gib"
        ),
        "all_cases_concurrent_conservative_peak_gib": payload.get(
            "all_cases_concurrent_conservative_peak_gib"
        ),
        "all_cases_openpmd_disk_gib": payload.get("all_cases_openpmd_disk_gib"),
        "case_by_id": by_case(payload),
    }


def resource_approval_request_summary(payload: dict[str, Any]) -> dict[str, Any]:
    if not payload:
        return {
            "status": "missing",
            "ready": False,
            "case_count": 0,
            "requested_serial_ram_gib": None,
            "requested_all_cases_concurrent_ram_gib": None,
            "requested_openpmd_disk_gib": None,
            "approval_granted": False,
        }
    status = str(payload.get("status", "missing"))
    ready = (
        status == RESOURCE_APPROVAL_REQUEST_READY_STATUS
        and payload.get("scope")
        == "resource_approval_request_only_not_resource_approval_not_final_solver_runs"
        and int_value(payload.get("case_count"), -1) == 9
        and int_value(payload.get("validation_error_count"), -1) == 0
        and payload.get("approval_request_is_approval") is False
        and payload.get("resource_approval_granted") is False
        and payload.get("explicit_resource_budget_approved") is False
        and payload.get("launch_allowed") is False
        and payload.get("would_start_warpx") is False
        and payload.get("would_allocate_simulation_arrays") is False
        and payload.get("would_write_final_solver_provenance") is False
    )
    return {
        "status": status,
        "ready": ready,
        "case_count": payload.get("case_count"),
        "requested_serial_ram_gib": payload.get("requested_serial_ram_gib"),
        "requested_all_cases_concurrent_ram_gib": payload.get(
            "requested_all_cases_concurrent_ram_gib"
        ),
        "requested_openpmd_disk_gib": payload.get("requested_openpmd_disk_gib"),
        "approval_granted": payload.get("resource_approval_granted") is True,
    }


def dispatch_confirmation_summary(payload: dict[str, Any]) -> dict[str, Any]:
    if not payload:
        return {
            "status": "missing",
            "ready_refused_no_token": False,
            "confirmed": False,
            "token_present": False,
            "case_count": 0,
        }
    status = str(payload.get("status", "missing"))
    ready_refused = (
        status
        == "final_dispatch_confirmation_guard_ready_refused_no_token_not_final_runs"
        and payload.get("scope")
        == "dispatch_confirmation_guard_only_not_execution_not_final_promotion"
        and int_value(payload.get("case_count"), -1) == 9
        and int_value(payload.get("validation_error_count"), -1) == 0
        and payload.get("dispatch_confirmation_token_present") is False
        and payload.get("dispatch_confirmation_allowed") is False
        and payload.get("real_run_confirmation_required") is True
        and payload.get("real_run_confirmation_present") is False
        and payload.get("launch_allowed") is False
        and payload.get("would_start_warpx") is False
    )
    confirmed = (
        status == "final_dispatch_confirmation_guard_confirmed_not_launched"
        and payload.get("dispatch_confirmation_allowed") is True
        and payload.get("real_run_confirmation_present") is True
        and payload.get("dispatch_confirmation_token_present") is True
        and payload.get("dispatch_confirmation_token_valid") is True
        and payload.get("launch_allowed") is False
        and payload.get("would_start_warpx") is False
    )
    return {
        "status": status,
        "ready_refused_no_token": ready_refused,
        "confirmed": confirmed,
        "token_present": payload.get("dispatch_confirmation_token_present") is True,
        "case_count": payload.get("case_count"),
    }


def provenance_rehearsal_summary(payload: dict[str, Any]) -> dict[str, Any]:
    if not payload:
        return {
            "status": "missing",
            "ready": False,
            "ready_case_count": 0,
            "final_solver_provenance_ready_count": None,
            "full_schedule_output_rehearsal_ready": False,
            "full_schedule_output_rehearsal_status": "missing",
            "full_schedule_total_seed_schedule_rows": None,
            "full_schedule_expected_schedule_rows_per_case": None,
            "full_schedule_bookkeeping_rehearsal": False,
            "full_schedule_sampled_schedule_only": None,
            "full_schedule_physics_values_are_schema_rehearsal": False,
            "case_by_id": {},
        }
    status = str(payload.get("status", "missing"))
    ready = (
        status == PROVENANCE_REHEARSAL_READY_STATUS
        and payload.get("scope")
        == "provenance_rehearsal_only_not_final_solver_evidence_not_paper_promotion"
        and int_value(payload.get("case_count"), -1) == 9
        and int_value(payload.get("ready_case_count"), -1) == 9
        and int_value(payload.get("validation_error_count"), -1) == 0
        and int_value(payload.get("final_solver_provenance_ready_count"), -1) == 0
        and payload.get("full_schedule_output_rehearsal_ready") is True
        and payload.get("full_schedule_output_rehearsal_status")
        == "final_driver_full_schedule_output_package_rehearsal_ready_not_final_runs"
        and int_value(payload.get("full_schedule_total_seed_schedule_rows"), -1)
        == 90000
        and int_value(payload.get("full_schedule_expected_schedule_rows_per_case"), -1)
        == 10000
        and payload.get("full_schedule_bookkeeping_rehearsal") is True
        and payload.get("full_schedule_sampled_schedule_only") is False
        and payload.get("full_schedule_physics_values_are_schema_rehearsal") is True
        and payload.get("writes_manifest_final_solver_provenance") is False
        and payload.get("manifest_final_solver_provenance_files_written") is False
        and payload.get("final_particle_grid_bound") is False
        and payload.get("final_run_validated") is False
        and payload.get("launch_allowed") is False
    )
    return {
        "status": status,
        "ready": ready,
        "ready_case_count": payload.get("ready_case_count"),
        "final_solver_provenance_ready_count": payload.get(
            "final_solver_provenance_ready_count"
        ),
        "full_schedule_output_rehearsal_ready": payload.get(
            "full_schedule_output_rehearsal_ready"
        ),
        "full_schedule_output_rehearsal_status": payload.get(
            "full_schedule_output_rehearsal_status"
        ),
        "full_schedule_total_seed_schedule_rows": payload.get(
            "full_schedule_total_seed_schedule_rows"
        ),
        "full_schedule_expected_schedule_rows_per_case": payload.get(
            "full_schedule_expected_schedule_rows_per_case"
        ),
        "full_schedule_bookkeeping_rehearsal": payload.get(
            "full_schedule_bookkeeping_rehearsal"
        ),
        "full_schedule_sampled_schedule_only": payload.get(
            "full_schedule_sampled_schedule_only"
        ),
        "full_schedule_physics_values_are_schema_rehearsal": payload.get(
            "full_schedule_physics_values_are_schema_rehearsal"
        ),
        "case_by_id": by_case(payload),
    }


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "case_id",
        "status",
        "launch_allowed",
        "launch_allowed_after_prelaunch_clearance",
        "prelaunch_blockers_block_launch",
        "postrun_promotion_blockers_block_launch",
        "injection_rate_per_s",
        "planned_run_dir",
        "input_deck_path",
        "seed_schedule_path",
        "final_solver_provenance_path",
        "final_solver_provenance_rehearsal_path",
        "final_solver_provenance_rehearsal_ready",
        "final_solver_provenance_rehearsal_full_schedule_bookkeeping",
        "final_solver_provenance_rehearsal_full_schedule_seed_macro_particles",
        "final_solver_provenance_rehearsal_full_schedule_remaining_macro_particles",
        "final_solver_provenance_rehearsal_physics_values_are_schema_rehearsal",
        "pywarpx_python_executable",
        "dry_run_command",
        "guarded_pilot_execute_command",
        "guarded_pilot_execute_current_status",
        "guarded_final_paper_execute_command",
        "guarded_final_paper_execute_current_status",
        "dispatch_confirmation_guard_status",
        "dispatch_confirmation_allowed",
        "dispatch_confirmation_token_present",
        "real_run_confirmation_required",
        "real_run_confirmation_present",
        "future_execute_command_after_hooks",
        "future_execute_command_current_status",
        "required_after_real_run_command_count",
        "required_after_real_run_commands",
        "launch_blocker_count",
        "launch_blockers",
        "prelaunch_blocker_count",
        "prelaunch_blockers",
        "postrun_promotion_blocker_count",
        "postrun_promotion_blockers",
        "runtime_binding_evidence_blocker_count",
        "runtime_binding_evidence_blockers",
        "validation_error_count",
        "validation_errors",
        "nominal_grid_cells",
        "nominal_time_steps",
        "max_seed_macro_particles",
        "max_active_electron_macro_particles",
        "max_active_photon_macro_particles",
        "estimated_conservative_peak_gib",
        "estimated_openpmd_disk_gib_per_case",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            flat = {name: row.get(name, "") for name in fieldnames}
            flat["launch_blockers"] = ";".join(row.get("launch_blockers", []))
            flat["prelaunch_blockers"] = ";".join(
                row.get("prelaunch_blockers", [])
            )
            flat["postrun_promotion_blockers"] = ";".join(
                row.get("postrun_promotion_blockers", [])
            )
            flat["runtime_binding_evidence_blockers"] = ";".join(
                row.get("runtime_binding_evidence_blockers", [])
            )
            flat["required_after_real_run_commands"] = ";".join(
                row.get("required_after_real_run_commands", [])
            )
            flat["validation_errors"] = ";".join(row.get("validation_errors", []))
            writer.writerow(flat)


def grid_budget(config: dict[str, Any]) -> dict[str, Any]:
    dr = float(config.get("nominal_dr_m", 5.0) or 5.0)
    dz = float(config.get("nominal_dz_m", 5.0) or 5.0)
    dt = float(config.get("nominal_dt_s", 2.5e-9) or 2.5e-9)
    radius = float(config.get("domain_radius_m", 1200.0) or 1200.0)
    height = float(config.get("domain_height_m", 3000.0) or 3000.0)
    t_end = float(config.get("final_time_s", 1.67e-6) or 1.67e-6)
    r_cells = int(math.ceil(radius / dr))
    z_cells = int(math.ceil(height / dz))
    grid_cells = r_cells * z_cells
    scalar_grid_fields = 7
    return {
        "nominal_dr_m": dr,
        "nominal_dz_m": dz,
        "nominal_dt_s": dt,
        "nominal_r_cells": r_cells,
        "nominal_z_cells": z_cells,
        "nominal_grid_cells": grid_cells,
        "nominal_time_steps": int(math.ceil(t_end / dt)),
        "scalar_grid_field_count_for_budget": scalar_grid_fields,
        "scalar_grid_storage_bytes_no_amrex_overhead": grid_cells * scalar_grid_fields * 8,
        "budget_is_estimate_not_allocation": True,
    }


def build_case_plan(
    case: dict[str, Any],
    manifest_run: dict[str, Any],
    provenance_case: dict[str, Any],
    scaffold_case: dict[str, Any],
    scaffold_reference_hooks: list[str],
    pywarpx_python_executable: str,
    adapter_contract_smoke_ready: bool,
    adapter_contract_smoke_status: str,
    guarded_pilot_ready: bool,
    guarded_pilot_status: str,
    final_paper_guard_ready: bool,
    final_paper_guard_status: str,
    runtime_hook_readiness: dict[str, Any],
    provenance_rehearsal: dict[str, Any],
    resource_budget: dict[str, Any],
    resource_admission_guard_path: Path,
    dispatch_confirmation_guard_path: Path,
    dispatch_confirmation: dict[str, Any],
) -> dict[str, Any]:
    case_id = str(case["case_id"])
    config = case.get("paper_config", {})
    budget = grid_budget(config)
    run_dir = manifest_run.get(
        "run_dir", str(Path("runs_gourbin_2024") / case_id)
    )
    input_deck = provenance_case.get("warpx_rz_template_path", "")
    seed_schedule = provenance_case.get(
        "seed_schedule_path", manifest_run.get("seed_schedule_path", "")
    )
    provenance_path = provenance_case.get(
        "expected_provenance_path",
        str(Path("runs_gourbin_2024") / case_id / "final_solver_provenance.json"),
    )
    validation_errors: list[str] = []
    if not manifest_run:
        validation_errors.append("case_missing_from_run_manifest")
    if not provenance_case:
        validation_errors.append("case_missing_from_provenance_contract")
    if not scaffold_case:
        validation_errors.append("case_missing_from_execution_scaffold")
    if scaffold_case and scaffold_case.get("status") != "dry_run_ready_not_executable_final_run":
        validation_errors.append("dry_run_scaffold_case_not_ready")
    if not adapter_contract_smoke_ready:
        validation_errors.append("final_bound_adapter_contract_smoke_not_ready")
    if not input_deck:
        validation_errors.append("input_deck_path_missing")
    if not seed_schedule:
        validation_errors.append("seed_schedule_path_missing")
    if not final_paper_guard_ready:
        validation_errors.append("final_paper_execute_guard_not_ready")

    rehearsal_case = provenance_rehearsal.get("case_by_id", {}).get(case_id, {})
    if not provenance_rehearsal.get("ready"):
        validation_errors.append("final_solver_provenance_rehearsal_not_ready")
    if not rehearsal_case:
        validation_errors.append("final_solver_provenance_rehearsal_case_missing")
    if rehearsal_case and rehearsal_case.get("validation_error_count") != 0:
        validation_errors.append("final_solver_provenance_rehearsal_case_failed")
    if rehearsal_case and rehearsal_case.get("final_solver_provenance_ready") is not False:
        validation_errors.append("final_solver_provenance_rehearsal_overclaimed_ready")
    if rehearsal_case and rehearsal_case.get("writes_manifest_final_solver_provenance") is not False:
        validation_errors.append("final_solver_provenance_rehearsal_writes_manifest_path")
    if rehearsal_case and rehearsal_case.get("full_schedule_bookkeeping_rehearsal") is not True:
        validation_errors.append("final_solver_provenance_rehearsal_missing_full_schedule_bookkeeping")
    if rehearsal_case and rehearsal_case.get("full_schedule_physics_values_are_schema_rehearsal") is not True:
        validation_errors.append("final_solver_provenance_rehearsal_physics_values_not_schema_rehearsal")
    if rehearsal_case and rehearsal_case.get("full_schedule_sampled_schedule_only") is not False:
        validation_errors.append("final_solver_provenance_rehearsal_sampled_schedule_only")
    if (
        rehearsal_case
        and int_value(rehearsal_case.get("full_schedule_seed_macro_particles_expected"), -1)
        != 10000
    ):
        validation_errors.append("final_solver_provenance_rehearsal_expected_seed_rows_not_10000")
    if (
        rehearsal_case
        and int_value(rehearsal_case.get("full_schedule_seed_macro_particles_emitted"), -1)
        != 10000
    ):
        validation_errors.append("final_solver_provenance_rehearsal_emitted_seed_rows_not_10000")
    if (
        rehearsal_case
        and int_value(rehearsal_case.get("full_schedule_seed_macro_particles_remaining"), -1)
        != 0
    ):
        validation_errors.append("final_solver_provenance_rehearsal_remaining_seed_rows_not_zero")

    resource_case = resource_budget.get("case_by_id", {}).get(case_id, {})
    if not resource_budget.get("estimate_ready"):
        validation_errors.append("resource_budget_readiness_not_estimated")
    if not resource_case:
        validation_errors.append("resource_budget_case_missing")

    hooks_reference_ready = (
        runtime_hook_readiness.get("status")
        == "final_runtime_hooks_reference_aggregate_ready_not_warpx_bound"
        and runtime_hook_readiness.get("final_particle_grid_bound") is False
        and int(runtime_hook_readiness.get("ready_hook_count", 0) or 0) == 7
        and int(runtime_hook_readiness.get("validation_error_count", -1)) == 0
    )
    unbound_surface_blockers = [
        UNBOUND_SURFACE_BLOCKERS.get(surface, f"final_surface_unbound_{surface}")
        for surface in sorted(runtime_hook_readiness.get("unbound_final_solver_surfaces", []))
    ]
    runtime_binding_evidence_blockers = []
    if runtime_hook_readiness.get("final_particle_grid_bound") is not True:
        runtime_binding_evidence_blockers.append(FINAL_PARTICLE_GRID_BLOCKER)
    runtime_binding_evidence_blockers.extend(unbound_surface_blockers)
    runtime_binding_evidence_blockers = sorted(set(runtime_binding_evidence_blockers))
    launch_blockers = [
        "manifest_still_points_to_candidate_outputs",
        "final_solver_provenance_missing_until_real_run_finishes",
    ]
    prelaunch_gate_blockers: list[str] = []
    resource_blocker = str(resource_budget.get("resource_budget_blocker") or "")
    if resource_blocker:
        prelaunch_gate_blockers.append(resource_blocker)
    if not hooks_reference_ready:
        prelaunch_gate_blockers.append("final_runtime_hooks_reference_readiness_missing")
    if validation_errors:
        prelaunch_gate_blockers.append("execution_plan_validation_errors_present")
    if prelaunch_gate_blockers:
        prelaunch_gate_blockers.append(FINAL_PAPER_GUARD_BLOCKER)
    launch_blockers.extend(prelaunch_gate_blockers)
    launch_blockers = sorted(set(launch_blockers))
    prelaunch_blockers, postrun_promotion_blockers = split_blocker_phases(
        launch_blockers
    )

    return {
        "case_id": case_id,
        "status": (
            "final_run_execution_plan_case_ready_not_executed"
            if not validation_errors
            else "final_run_execution_plan_case_failed"
        ),
        "launch_allowed": False,
        "launch_allowed_after_prelaunch_clearance": not prelaunch_blockers,
        "prelaunch_blockers_block_launch": bool(prelaunch_blockers),
        "postrun_promotion_blockers_block_launch": False,
        "injection_rate_per_s": case.get("injection_rate_per_s"),
        "planned_run_dir": run_dir,
        "input_deck_path": input_deck,
        "seed_schedule_path": seed_schedule,
        "final_solver_provenance_path": provenance_path,
        "final_solver_provenance_rehearsal_path": rehearsal_case.get(
            "rehearsal_path", ""
        ),
        "final_solver_provenance_rehearsal_ready": (
            bool(rehearsal_case)
            and rehearsal_case.get("validation_error_count") == 0
            and rehearsal_case.get("final_solver_provenance_ready") is False
            and rehearsal_case.get("writes_manifest_final_solver_provenance") is False
            and rehearsal_case.get("full_schedule_bookkeeping_rehearsal") is True
            and rehearsal_case.get("full_schedule_sampled_schedule_only") is False
            and rehearsal_case.get("full_schedule_seed_macro_particles_emitted")
            == 10000
            and rehearsal_case.get("full_schedule_seed_macro_particles_remaining")
            == 0
        ),
        "final_solver_provenance_rehearsal_full_schedule_bookkeeping": (
            rehearsal_case.get("full_schedule_bookkeeping_rehearsal", "missing")
        ),
        "final_solver_provenance_rehearsal_full_schedule_seed_macro_particles": (
            rehearsal_case.get("full_schedule_seed_macro_particles_emitted", "missing")
        ),
        "final_solver_provenance_rehearsal_full_schedule_remaining_macro_particles": (
            rehearsal_case.get("full_schedule_seed_macro_particles_remaining", "missing")
        ),
        "final_solver_provenance_rehearsal_physics_values_are_schema_rehearsal": (
            rehearsal_case.get(
                "full_schedule_physics_values_are_schema_rehearsal", "missing"
            )
        ),
        "pywarpx_python_executable": pywarpx_python_executable,
        "dry_run_command": final_driver_invocation(pywarpx_python_executable, case_id),
        "guarded_pilot_execute_command": guarded_pilot_invocation(
            pywarpx_python_executable
        ),
        "guarded_pilot_execute_current_status": (
            "ready_non_promoting_ram_light_pilot"
            if guarded_pilot_ready
            else f"not_ready:{guarded_pilot_status}"
        ),
        "guarded_final_paper_execute_command": (
            final_paper_invocation(
                pywarpx_python_executable,
                case_id,
                resource_guard_path=resource_admission_guard_path,
                dispatch_confirmation_guard_path=dispatch_confirmation_guard_path,
            )
        ),
        "guarded_final_paper_execute_current_status": (
            "guard_refuses_prerequisites_missing_expected"
            if final_paper_guard_ready
            else f"guard_not_ready:{final_paper_guard_status}"
        ),
        "dispatch_confirmation_guard_status": dispatch_confirmation.get(
            "status", "missing"
        ),
        "dispatch_confirmation_allowed": dispatch_confirmation.get(
            "confirmed", False
        ),
        "dispatch_confirmation_token_present": dispatch_confirmation.get(
            "token_present", False
        ),
        "real_run_confirmation_required": True,
        "real_run_confirmation_present": dispatch_confirmation.get(
            "confirmed", False
        ),
        "future_execute_command_after_hooks": (
            final_paper_invocation(
                pywarpx_python_executable,
                case_id,
                resource_guard_path=resource_admission_guard_path,
                dispatch_confirmation_guard_path=dispatch_confirmation_guard_path,
            )
        ),
        "future_execute_command_current_status": (
            "final_paper_execution_guarded_prerequisites_missing"
            if final_paper_guard_ready
            else "final_paper_execution_guard_not_ready"
        ),
        "required_after_real_run_command_count": len(REQUIRED_AFTER_REAL_RUN_COMMANDS),
        "required_after_real_run_commands": REQUIRED_AFTER_REAL_RUN_COMMANDS,
        "launch_blocker_count": len(launch_blockers),
        "launch_blockers": launch_blockers,
        "prelaunch_blockers": prelaunch_blockers,
        "postrun_promotion_blockers": postrun_promotion_blockers,
        "runtime_binding_evidence_blockers": runtime_binding_evidence_blockers,
        "prelaunch_blocker_count": len(prelaunch_blockers),
        "postrun_promotion_blocker_count": len(postrun_promotion_blockers),
        "runtime_binding_evidence_blocker_count": len(
            runtime_binding_evidence_blockers
        ),
        "runtime_binding_evidence_blockers_block_launch": False,
        "runtime_binding_evidence_phase": FINAL_BINDING_RUNTIME_EVIDENCE_PHASE,
        "blocker_phase_counts": {
            "prelaunch": len(prelaunch_blockers),
            "postrun_promotion": len(postrun_promotion_blockers),
            FINAL_BINDING_RUNTIME_EVIDENCE_PHASE: len(
                runtime_binding_evidence_blockers
            ),
        },
        "validation_error_count": len(validation_errors),
        "validation_errors": validation_errors,
        "scaffold_reported_runtime_hooks_reference_ready_not_executable": (
            scaffold_reference_hooks
        ),
        "final_bound_adapter_contract_smoke_ready": adapter_contract_smoke_ready,
        "final_bound_adapter_contract_smoke_status": adapter_contract_smoke_status,
        "guarded_pilot_execution_ready": guarded_pilot_ready,
        "guarded_pilot_execution_status": guarded_pilot_status,
        "final_paper_execute_guard_ready": final_paper_guard_ready,
        "final_paper_execute_guard_status": final_paper_guard_status,
        "final_runtime_hook_readiness_status": runtime_hook_readiness.get(
            "status", "missing"
        ),
        "final_binding_readiness_status": runtime_hook_readiness.get(
            "final_binding_readiness_status", "missing"
        ),
        "native_smoke_ready_final_solver_surfaces": runtime_hook_readiness.get(
            "native_smoke_ready_final_solver_surfaces", []
        ),
        "ready_final_solver_surfaces": runtime_hook_readiness.get(
            "ready_final_solver_surfaces", []
        ),
        "final_runtime_hooks_reference_aggregate_ready": hooks_reference_ready,
        "resource_budget_readiness_status": resource_budget.get("status", "missing"),
        "resource_budget_estimate_ready": resource_budget.get("estimate_ready", False),
        "resource_budget_explicitly_approved": resource_budget.get(
            "explicit_resource_budget_approved", False
        ),
        "resource_budget_approved_sufficient": resource_budget.get(
            "approved_budget_sufficient", False
        ),
        "final_particle_grid_bound": runtime_hook_readiness.get(
            "final_particle_grid_bound", "missing"
        ),
        "unbound_final_solver_surfaces": runtime_hook_readiness.get(
            "unbound_final_solver_surfaces", []
        ),
        "nominal_grid_cells": budget["nominal_grid_cells"],
        "nominal_time_steps": budget["nominal_time_steps"],
        "grid_budget": budget,
        "max_seed_macro_particles": int(config.get("max_seed_macro_particles", 10_000) or 10_000),
        "max_active_electron_macro_particles": int(
            config.get("max_active_electron_mps", 10_000) or 10_000
        ),
        "max_active_photon_macro_particles": int(
            config.get("max_active_photon_mps", 10_000) or 10_000
        ),
        "estimated_conservative_peak_gib": resource_case.get(
            "estimated_conservative_peak_gib"
        ),
        "estimated_openpmd_disk_gib_per_case": resource_case.get(
            "estimated_openpmd_disk_gib_per_case"
        ),
        "seed_macro_particle_weight": case.get("seed_macro_particle_weight"),
        "expected_seed_macro_particles_at_final_time": case.get(
            "expected_seed_macro_particles_at_final_time"
        ),
        "injected_physical_electrons_at_final_time": case.get(
            "injected_physical_electrons_at_final_time"
        ),
    }


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Final-Run Execution Plan",
        "",
        "Generated by `scripts/generate_gourbin_final_run_execution_plan.py`.",
        "",
        "This is a RAM-safe, non-executing runbook. It does not launch WarpX,",
        "does not write final-run provenance, and does not promote any candidate",
        "output. It records exactly what must be run after the final runtime hooks",
        "exist.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Scope: `{payload['scope']}`.",
        f"- Case count: `{payload['case_count']}`.",
        f"- Plan-ready cases: `{payload['plan_ready_case_count']}`.",
        f"- Launch allowed: `{payload['launch_allowed']}`.",
        f"- Default action: `{payload['default_action']}`.",
        f"- Guarded pilot execution ready: `{payload['guarded_pilot_execution_ready']}`.",
        f"- Guarded pilot status: `{payload['guarded_pilot_execution_status']}`.",
        f"- Guarded pilot output package rehearsal: `{payload['guarded_pilot_output_package_rehearsal_status']}`.",
        f"- Guarded pilot output package rehearsal ready: `{payload['guarded_pilot_output_package_rehearsal_ready']}`.",
        f"- Guarded pilot full-schedule output package rehearsal: `{payload['guarded_pilot_full_schedule_output_package_rehearsal_status']}`.",
        f"- Guarded pilot full-schedule output package rehearsal ready: `{payload['guarded_pilot_full_schedule_output_package_rehearsal_ready']}`.",
        f"- Single-case final-path pilot ready: `{payload['single_case_final_path_pilot_ready']}`.",
        f"- Single-case final-path pilot status: `{payload['single_case_final_path_pilot_status']}`.",
        f"- Single-case final-path pilot case: `{payload['single_case_final_path_pilot_case_id']}`.",
        f"- Single-case final-path pilot schedule rows: `{payload['single_case_final_path_pilot_schedule_rows_streamed']}`.",
        f"- Single-case final-path pilot RZ cells: `{payload['single_case_final_path_pilot_rz_cells']}`.",
        f"- Final paper execute guard ready: `{payload['final_paper_execute_guard_ready']}`.",
        f"- Final paper execute guard status: `{payload['final_paper_execute_guard_status']}`.",
        f"- Resource admission guard status: `{payload['final_paper_execute_guard_resource_admission_status']}`.",
        f"- Resource admission allowed: `{payload['final_paper_execute_guard_resource_admission_allowed']}`.",
        f"- Approval token present: `{payload['final_paper_execute_guard_approval_token_present']}`.",
        f"- Final solver provenance rehearsal: `{payload['final_solver_provenance_rehearsal_status']}`.",
        f"- Final solver provenance rehearsal ready: `{payload['final_solver_provenance_rehearsal_ready']}`.",
        f"- Provenance rehearsal full-schedule rows: `{payload['final_solver_provenance_rehearsal_full_schedule_total_seed_rows']}`.",
        f"- Provenance rehearsal full-schedule bookkeeping: `{payload['final_solver_provenance_rehearsal_full_schedule_bookkeeping']}`.",
        f"- Runtime hook readiness: `{payload['runtime_hook_readiness_status']}`.",
        f"- Binding readiness: `{payload['final_binding_readiness_status']}`.",
        f"- Resource budget readiness: `{payload['resource_budget_readiness_status']}`.",
        f"- Resource estimate ready: `{payload['resource_budget_estimate_ready']}`.",
        f"- Resource budget explicitly approved: `{payload['resource_budget_explicitly_approved']}`.",
        f"- Serial conservative peak GiB: `{payload['resource_budget_serial_conservative_peak_gib']}`.",
        f"- Resource approval request: `{payload['resource_approval_request_status']}`.",
        f"- Resource approval request ready: `{payload['resource_approval_request_ready']}`.",
        f"- Resource approval granted: `{payload['resource_approval_granted']}`.",
        f"- Dispatch confirmation guard: `{payload['dispatch_confirmation_guard_status']}`.",
        f"- Dispatch confirmation allowed: `{payload['dispatch_confirmation_allowed']}`.",
        f"- Dispatch confirmation token present: `{payload['dispatch_confirmation_token_present']}`.",
        f"- Real-run confirmation present: `{payload['real_run_confirmation_present']}`.",
        f"- Ready final-solver surfaces: `{payload['ready_final_solver_surfaces']}`.",
        f"- Final particle/grid bound: `{payload['final_particle_grid_bound']}`.",
        f"- Prelaunch blockers: `{payload['prelaunch_blocker_count']}`.",
        f"- Post-run promotion blockers: `{payload['postrun_promotion_blocker_count']}`.",
        f"- Runtime binding evidence blockers: `{payload['runtime_binding_evidence_blocker_count']}`.",
        "",
        "## Prelaunch Blockers",
        "",
    ]
    lines.extend(f"- `{item}`" for item in payload["prelaunch_blockers"])
    lines.extend(["", "## Post-Run Promotion Blockers", ""])
    lines.extend(f"- `{item}`" for item in payload["postrun_promotion_blockers"])
    lines.extend(["", "## Runtime Binding Evidence Blockers", ""])
    lines.extend(
        f"- `{item}`" for item in payload["runtime_binding_evidence_blockers"]
    )
    lines.extend(["", "## Current Launch Blockers", ""])
    lines.extend(f"- `{item}`" for item in payload["remaining_launch_blockers"])
    lines.extend(
        [
            "",
            "## Cases",
            "",
            "| Case | Plan Ready | Launch Allowed | Grid Cells | Steps | Provenance Path |",
            "| --- | ---: | ---: | ---: | ---: | --- |",
        ]
    )
    for case in payload["cases"]:
        lines.append(
            f"| `{case['case_id']}` | `{case['validation_error_count'] == 0}` | "
            f"`{case['launch_allowed']}` | `{case['nominal_grid_cells']}` | "
            f"`{case['nominal_time_steps']}` | "
            f"`{case['final_solver_provenance_path']}` |"
        )
    lines.extend(
        [
            "",
            "After a real final solver run exists for a case, the run directory must",
            "contain `final_solver_provenance.json`, the manifest labels must no",
            "longer contain candidate/non-final tokens, and the final validators",
            "must be rerun before any result can be promoted.",
        ]
    )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-matrix", type=Path, default=DEFAULT_CASE_MATRIX)
    parser.add_argument("--run-manifest", type=Path, default=DEFAULT_RUN_MANIFEST)
    parser.add_argument(
        "--provenance-contract", type=Path, default=DEFAULT_PROVENANCE_CONTRACT
    )
    parser.add_argument(
        "--provenance-rehearsal", type=Path, default=DEFAULT_PROVENANCE_REHEARSAL
    )
    parser.add_argument(
        "--execution-scaffold", type=Path, default=DEFAULT_EXECUTION_SCAFFOLD
    )
    parser.add_argument(
        "--runtime-hook-readiness",
        type=Path,
        default=DEFAULT_RUNTIME_HOOK_READINESS,
    )
    parser.add_argument(
        "--resource-budget-readiness",
        type=Path,
        default=DEFAULT_RESOURCE_BUDGET_READINESS,
    )
    parser.add_argument(
        "--resource-approval-request",
        type=Path,
        default=DEFAULT_RESOURCE_APPROVAL_REQUEST,
    )
    parser.add_argument(
        "--resource-admission-guard",
        type=Path,
        default=DEFAULT_RESOURCE_ADMISSION_GUARD,
    )
    parser.add_argument(
        "--dispatch-confirmation-guard",
        type=Path,
        default=DEFAULT_DISPATCH_CONFIRMATION_GUARD,
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    case_matrix = load_json(args.case_matrix)
    run_manifest = load_json(args.run_manifest)
    provenance_contract = load_json(args.provenance_contract)
    provenance_rehearsal_payload = load_json(args.provenance_rehearsal)
    execution_scaffold = load_json(args.execution_scaffold)
    runtime_hook_readiness = load_json(args.runtime_hook_readiness)
    resource_budget_readiness = load_json(args.resource_budget_readiness)
    resource_approval_request_payload = load_json(args.resource_approval_request)
    dispatch_confirmation_payload = load_json(args.dispatch_confirmation_guard)
    resource_budget = resource_budget_summary(resource_budget_readiness)
    resource_approval_request = resource_approval_request_summary(
        resource_approval_request_payload
    )
    dispatch_confirmation = dispatch_confirmation_summary(
        dispatch_confirmation_payload
    )

    manifest_by_case = by_case(run_manifest)
    provenance_by_case = by_case(provenance_contract)
    provenance_rehearsal = provenance_rehearsal_summary(
        provenance_rehearsal_payload
    )
    scaffold_by_case = by_case(execution_scaffold)
    scaffold_reference_hooks = list(
        execution_scaffold.get("final_runtime_hooks_reference_ready_not_executable", [])
    )
    pywarpx_python_executable = str(
        execution_scaffold.get("pywarpx_python_executable")
        or execution_scaffold.get("pywarpx_environment", {}).get("python_executable")
        or "python"
    )
    adapter_contract_smoke_ready = (
        execution_scaffold.get("final_bound_adapter_contract_smoke_ready") is True
        and execution_scaffold.get("final_bound_adapter_contract_smoke_status")
        == "final_driver_adapter_contract_smoke_ready_not_final_bound"
        and int(
            execution_scaffold.get(
                "final_bound_adapter_contract_smoke_function_invoked_count", 0
            )
            or 0
        )
        == 6
        and int(
            execution_scaffold.get("final_bound_adapter_contract_smoke_ready_count", 0)
            or 0
        )
        == 6
        and int(
            execution_scaffold.get(
                "final_bound_adapter_contract_smoke_callable_now_count", -1
            )
        )
        == 0
        and int(
            execution_scaffold.get(
                "final_bound_adapter_contract_smoke_attempts_execution_count", -1
            )
        )
        == 0
        and int(
            execution_scaffold.get(
                "final_bound_adapter_contract_smoke_validation_error_count", -1
            )
        )
        == 0
        and execution_scaffold.get(
            "final_bound_adapter_contract_smoke_final_particle_grid_bound"
        )
        is False
        and execution_scaffold.get("final_bound_adapter_contract_smoke_launch_allowed")
        is False
    )
    adapter_contract_smoke_status = str(
        execution_scaffold.get("final_bound_adapter_contract_smoke_status", "missing")
    )
    guarded_pilot_ready = (
        execution_scaffold.get("guarded_pilot_execution_ready") is True
        and execution_scaffold.get("guarded_pilot_output_package_rehearsal_ready")
        is True
        and execution_scaffold.get("guarded_pilot_output_package_rehearsal_status")
        == "final_driver_output_package_rehearsal_ready_not_final_runs"
        and execution_scaffold.get(
            "guarded_pilot_output_package_rehearsal_sampled_schedule_only"
        )
        is True
        and execution_scaffold.get(
            "guarded_pilot_full_schedule_output_package_rehearsal_ready"
        )
        is True
        and execution_scaffold.get(
            "guarded_pilot_full_schedule_output_package_rehearsal_status"
        )
        == "final_driver_full_schedule_output_package_rehearsal_ready_not_final_runs"
        and execution_scaffold.get(
            "guarded_pilot_full_schedule_output_package_rehearsal_full_schedule_bookkeeping"
        )
        is True
        and execution_scaffold.get(
            "guarded_pilot_full_schedule_output_package_rehearsal_physics_values_are_schema_rehearsal"
        )
        is True
    )
    guarded_pilot_status = str(
        execution_scaffold.get("guarded_pilot_execution_status", "missing")
    )
    single_case_final_path_pilot_ready = (
        execution_scaffold.get("single_case_final_path_pilot_ready") is True
        and execution_scaffold.get(
            "single_case_final_path_pilot_native_binding_ready"
        )
        is True
        and execution_scaffold.get(
            "single_case_final_path_pilot_grid_coupling_ready"
        )
        is True
        and execution_scaffold.get(
            "single_case_final_path_pilot_output_package_ready"
        )
        is True
        and int_value(
            execution_scaffold.get(
                "single_case_final_path_pilot_schedule_rows_streamed"
            ),
            -1,
        )
        == 10_000
        and int_value(
            execution_scaffold.get("single_case_final_path_pilot_rz_cells"), -1
        )
        <= 2000
        and execution_scaffold.get(
            "single_case_final_path_pilot_final_particle_grid_bound"
        )
        is False
        and execution_scaffold.get(
            "single_case_final_path_pilot_final_run_validated"
        )
        is False
        and execution_scaffold.get(
            "single_case_final_path_pilot_launch_allowed"
        )
        is False
    )
    final_paper_guard_ready = (
        execution_scaffold.get("final_paper_execute_guard_ready") is True
    )
    final_paper_guard_status = str(
        execution_scaffold.get("final_paper_execute_guard_status", "missing")
    )
    cases = [
        build_case_plan(
            case,
            manifest_by_case.get(str(case.get("case_id")), {}),
            provenance_by_case.get(str(case.get("case_id")), {}),
            scaffold_by_case.get(str(case.get("case_id")), {}),
            scaffold_reference_hooks,
            pywarpx_python_executable,
            adapter_contract_smoke_ready,
            adapter_contract_smoke_status,
            guarded_pilot_ready,
            guarded_pilot_status,
            final_paper_guard_ready,
            final_paper_guard_status,
            runtime_hook_readiness,
            provenance_rehearsal,
            resource_budget,
            args.resource_admission_guard,
            args.dispatch_confirmation_guard,
            dispatch_confirmation,
        )
        for case in case_matrix.get("cases", [])
    ]
    plan_ready_count = sum(1 for case in cases if case["validation_error_count"] == 0)
    all_blockers = sorted(
        {
            blocker
            for case in cases
            for blocker in case.get("launch_blockers", [])
        }
    )
    all_prelaunch_blockers = sorted(
        {
            blocker
            for case in cases
            for blocker in case.get("prelaunch_blockers", [])
        }
    )
    all_postrun_promotion_blockers = sorted(
        {
            blocker
            for case in cases
            for blocker in case.get("postrun_promotion_blockers", [])
        }
    )
    all_runtime_binding_evidence_blockers = sorted(
        {
            blocker
            for case in cases
            for blocker in case.get("runtime_binding_evidence_blockers", [])
        }
    )
    validation_error_count = sum(case["validation_error_count"] for case in cases)
    status = (
        READY_STATUS
        if len(cases) == 9
        and plan_ready_count == 9
        and validation_error_count == 0
        and bool(scaffold_reference_hooks)
        else FAILED_STATUS
    )
    payload = {
        "description": "RAM-safe non-executing final-run plan for Gourbin 2024 paper cases.",
        "generated_by": "scripts/generate_gourbin_final_run_execution_plan.py",
        "status": status,
        "scope": SCOPE,
        "case_matrix_path": workspace_path(args.case_matrix),
        "run_manifest_path": workspace_path(args.run_manifest),
        "final_solver_provenance_contract_path": workspace_path(
            args.provenance_contract
        ),
        "final_solver_provenance_rehearsal_path": workspace_path(
            args.provenance_rehearsal
        ),
        "final_solver_provenance_rehearsal_status": provenance_rehearsal["status"],
        "final_solver_provenance_rehearsal_ready": provenance_rehearsal["ready"],
        "final_solver_provenance_rehearsal_ready_case_count": provenance_rehearsal[
            "ready_case_count"
        ],
        "final_solver_provenance_rehearsal_ready_final_provenance_count": (
            provenance_rehearsal["final_solver_provenance_ready_count"]
        ),
        "final_solver_provenance_rehearsal_full_schedule_ready": (
            provenance_rehearsal["full_schedule_output_rehearsal_ready"]
        ),
        "final_solver_provenance_rehearsal_full_schedule_status": (
            provenance_rehearsal["full_schedule_output_rehearsal_status"]
        ),
        "final_solver_provenance_rehearsal_full_schedule_total_seed_rows": (
            provenance_rehearsal["full_schedule_total_seed_schedule_rows"]
        ),
        "final_solver_provenance_rehearsal_full_schedule_rows_per_case": (
            provenance_rehearsal["full_schedule_expected_schedule_rows_per_case"]
        ),
        "final_solver_provenance_rehearsal_full_schedule_bookkeeping": (
            provenance_rehearsal["full_schedule_bookkeeping_rehearsal"]
        ),
        "final_solver_provenance_rehearsal_full_schedule_sampled_schedule_only": (
            provenance_rehearsal["full_schedule_sampled_schedule_only"]
        ),
        "final_solver_provenance_rehearsal_physics_values_are_schema_rehearsal": (
            provenance_rehearsal[
                "full_schedule_physics_values_are_schema_rehearsal"
            ]
        ),
        "execution_scaffold_path": workspace_path(args.execution_scaffold),
        "runtime_hook_readiness_path": workspace_path(args.runtime_hook_readiness),
        "resource_budget_readiness_path": workspace_path(args.resource_budget_readiness),
        "resource_approval_request_path": workspace_path(args.resource_approval_request),
        "resource_admission_guard_path": workspace_path(args.resource_admission_guard),
        "dispatch_confirmation_guard_path": workspace_path(
            args.dispatch_confirmation_guard
        ),
        "resource_budget_readiness_status": resource_budget["status"],
        "resource_budget_estimate_ready": resource_budget["estimate_ready"],
        "resource_budget_explicitly_approved": resource_budget[
            "explicit_resource_budget_approved"
        ],
        "resource_budget_approved_sufficient": resource_budget[
            "approved_budget_sufficient"
        ],
        "resource_budget_serial_conservative_peak_gib": resource_budget[
            "serial_conservative_peak_gib"
        ],
        "resource_budget_approved_concurrency_peak_gib": resource_budget[
            "approved_concurrency_conservative_peak_gib"
        ],
        "resource_budget_all_cases_concurrent_peak_gib": resource_budget[
            "all_cases_concurrent_conservative_peak_gib"
        ],
        "resource_budget_all_cases_openpmd_disk_gib": resource_budget[
            "all_cases_openpmd_disk_gib"
        ],
        "resource_approval_request_status": resource_approval_request["status"],
        "resource_approval_request_ready": resource_approval_request["ready"],
        "resource_approval_request_case_count": resource_approval_request[
            "case_count"
        ],
        "resource_approval_request_requested_serial_ram_gib": (
            resource_approval_request["requested_serial_ram_gib"]
        ),
        "resource_approval_request_requested_all_cases_concurrent_ram_gib": (
            resource_approval_request["requested_all_cases_concurrent_ram_gib"]
        ),
        "resource_approval_request_requested_openpmd_disk_gib": (
            resource_approval_request["requested_openpmd_disk_gib"]
        ),
        "resource_approval_granted": resource_approval_request["approval_granted"],
        "dispatch_confirmation_guard_status": dispatch_confirmation["status"],
        "dispatch_confirmation_ready_refused_no_token": dispatch_confirmation[
            "ready_refused_no_token"
        ],
        "dispatch_confirmation_allowed": dispatch_confirmation["confirmed"],
        "dispatch_confirmation_token_present": dispatch_confirmation["token_present"],
        "real_run_confirmation_required": True,
        "real_run_confirmation_present": dispatch_confirmation["confirmed"],
        "pywarpx_python_executable": pywarpx_python_executable,
        "runtime_hook_readiness_status": runtime_hook_readiness.get(
            "status", "missing"
        ),
        "final_binding_readiness_status": runtime_hook_readiness.get(
            "final_binding_readiness_status", "missing"
        ),
        "final_particle_grid_bound": runtime_hook_readiness.get(
            "final_particle_grid_bound", "missing"
        ),
        "case_count": len(cases),
        "plan_ready_case_count": plan_ready_count,
        "validation_error_count": validation_error_count,
        "launch_allowed": False,
        "default_action": "do_not_execute_final_runs",
        "plan_generation_allocates_simulation_arrays": False,
        "single_real_electron_records_allowed": False,
        "macro_particle_caps_preserved": True,
        "final_bound_adapter_contract_smoke_summary_path": execution_scaffold.get(
            "final_bound_adapter_contract_smoke_summary_path", "missing"
        ),
        "final_bound_adapter_contract_smoke_ready": adapter_contract_smoke_ready,
        "final_bound_adapter_contract_smoke_status": adapter_contract_smoke_status,
        "final_bound_adapter_contract_smoke_function_invoked_count": (
            execution_scaffold.get(
                "final_bound_adapter_contract_smoke_function_invoked_count",
                "missing",
            )
        ),
        "final_bound_adapter_contract_smoke_ready_count": execution_scaffold.get(
            "final_bound_adapter_contract_smoke_ready_count", "missing"
        ),
        "final_bound_adapter_contract_smoke_callable_now_count": (
            execution_scaffold.get(
                "final_bound_adapter_contract_smoke_callable_now_count",
                "missing",
            )
        ),
        "final_bound_adapter_contract_smoke_attempts_execution_count": (
            execution_scaffold.get(
                "final_bound_adapter_contract_smoke_attempts_execution_count",
                "missing",
            )
        ),
        "guarded_pilot_execute_command": execution_scaffold.get(
            "guarded_pilot_execute_command", "missing"
        ),
        "guarded_pilot_execution_summary_path": execution_scaffold.get(
            "guarded_pilot_execution_summary_path", "missing"
        ),
        "guarded_pilot_execution_ready": guarded_pilot_ready,
        "guarded_pilot_execution_status": guarded_pilot_status,
        "guarded_pilot_macro_particles": execution_scaffold.get(
            "guarded_pilot_macro_particles", "missing"
        ),
        "guarded_pilot_output_package_rehearsal_ready": execution_scaffold.get(
            "guarded_pilot_output_package_rehearsal_ready", "missing"
        ),
        "guarded_pilot_output_package_rehearsal_status": execution_scaffold.get(
            "guarded_pilot_output_package_rehearsal_status", "missing"
        ),
        "guarded_pilot_output_package_rehearsal_summary_path": execution_scaffold.get(
            "guarded_pilot_output_package_rehearsal_summary_path", "missing"
        ),
        "guarded_pilot_output_package_rehearsal_case_count": execution_scaffold.get(
            "guarded_pilot_output_package_rehearsal_case_count", "missing"
        ),
        "guarded_pilot_output_package_rehearsal_required_file_count": (
            execution_scaffold.get(
                "guarded_pilot_output_package_rehearsal_required_file_count",
                "missing",
            )
        ),
        "guarded_pilot_output_package_rehearsal_sampled_schedule_only": (
            execution_scaffold.get(
                "guarded_pilot_output_package_rehearsal_sampled_schedule_only",
                "missing",
            )
        ),
        "guarded_pilot_full_schedule_output_package_rehearsal_ready": (
            execution_scaffold.get(
                "guarded_pilot_full_schedule_output_package_rehearsal_ready",
                "missing",
            )
        ),
        "guarded_pilot_full_schedule_output_package_rehearsal_status": (
            execution_scaffold.get(
                "guarded_pilot_full_schedule_output_package_rehearsal_status",
                "missing",
            )
        ),
        "guarded_pilot_full_schedule_output_package_rehearsal_summary_path": (
            execution_scaffold.get(
                "guarded_pilot_full_schedule_output_package_rehearsal_summary_path",
                "missing",
            )
        ),
        "guarded_pilot_full_schedule_output_package_rehearsal_case_count": (
            execution_scaffold.get(
                "guarded_pilot_full_schedule_output_package_rehearsal_case_count",
                "missing",
            )
        ),
        "guarded_pilot_full_schedule_output_package_rehearsal_required_file_count": (
            execution_scaffold.get(
                "guarded_pilot_full_schedule_output_package_rehearsal_required_file_count",
                "missing",
            )
        ),
        "guarded_pilot_full_schedule_output_package_rehearsal_total_seed_schedule_rows": (
            execution_scaffold.get(
                "guarded_pilot_full_schedule_output_package_rehearsal_total_seed_schedule_rows",
                "missing",
            )
        ),
        "guarded_pilot_full_schedule_output_package_rehearsal_full_schedule_bookkeeping": (
            execution_scaffold.get(
                "guarded_pilot_full_schedule_output_package_rehearsal_full_schedule_bookkeeping",
                "missing",
            )
        ),
        "guarded_pilot_full_schedule_output_package_rehearsal_physics_values_are_schema_rehearsal": (
            execution_scaffold.get(
                "guarded_pilot_full_schedule_output_package_rehearsal_physics_values_are_schema_rehearsal",
                "missing",
            )
        ),
        "single_case_final_path_pilot_command": execution_scaffold.get(
            "single_case_final_path_pilot_command", "missing"
        ),
        "single_case_final_path_pilot_summary_path": execution_scaffold.get(
            "single_case_final_path_pilot_summary_path", "missing"
        ),
        "single_case_final_path_pilot_ready": single_case_final_path_pilot_ready,
        "single_case_final_path_pilot_status": execution_scaffold.get(
            "single_case_final_path_pilot_status", "missing"
        ),
        "single_case_final_path_pilot_case_id": execution_scaffold.get(
            "single_case_final_path_pilot_case_id", "missing"
        ),
        "single_case_final_path_pilot_native_binding_ready": execution_scaffold.get(
            "single_case_final_path_pilot_native_binding_ready", "missing"
        ),
        "single_case_final_path_pilot_grid_coupling_ready": execution_scaffold.get(
            "single_case_final_path_pilot_grid_coupling_ready", "missing"
        ),
        "single_case_final_path_pilot_output_package_ready": execution_scaffold.get(
            "single_case_final_path_pilot_output_package_ready", "missing"
        ),
        "single_case_final_path_pilot_sampled_binding_macro_particles": (
            execution_scaffold.get(
                "single_case_final_path_pilot_sampled_binding_macro_particles",
                "missing",
            )
        ),
        "single_case_final_path_pilot_schedule_rows_streamed": (
            execution_scaffold.get(
                "single_case_final_path_pilot_schedule_rows_streamed", "missing"
            )
        ),
        "single_case_final_path_pilot_rz_cells": execution_scaffold.get(
            "single_case_final_path_pilot_rz_cells", "missing"
        ),
        "single_case_final_path_pilot_final_particle_grid_bound": (
            execution_scaffold.get(
                "single_case_final_path_pilot_final_particle_grid_bound", "missing"
            )
        ),
        "single_case_final_path_pilot_final_run_validated": execution_scaffold.get(
            "single_case_final_path_pilot_final_run_validated", "missing"
        ),
        "single_case_final_path_pilot_launch_allowed": execution_scaffold.get(
            "single_case_final_path_pilot_launch_allowed", "missing"
        ),
        "final_paper_execute_guard_command": execution_scaffold.get(
            "final_paper_execute_guard_command", "missing"
        ),
        "final_paper_execute_guard_summary_path": execution_scaffold.get(
            "final_paper_execute_guard_summary_path", "missing"
        ),
        "final_paper_execute_guard_ready": final_paper_guard_ready,
        "final_paper_execute_guard_status": final_paper_guard_status,
        "final_paper_execute_guard_exit_code": execution_scaffold.get(
            "final_paper_execute_guard_exit_code", "missing"
        ),
        "final_paper_execute_guard_launch_allowed": execution_scaffold.get(
            "final_paper_execute_guard_launch_allowed", "missing"
        ),
        "final_paper_execute_guard_launch_allowed_after_prelaunch_clearance": (
            execution_scaffold.get(
                "final_paper_execute_guard_launch_allowed_after_prelaunch_clearance",
                "missing",
            )
        ),
        "final_paper_execute_guard_prelaunch_blockers_block_launch": (
            execution_scaffold.get(
                "final_paper_execute_guard_prelaunch_blockers_block_launch",
                "missing",
            )
        ),
        "final_paper_execute_guard_postrun_promotion_blockers_block_launch": (
            execution_scaffold.get(
                "final_paper_execute_guard_postrun_promotion_blockers_block_launch",
                "missing",
            )
        ),
        "final_paper_execute_guard_refusal_expected": execution_scaffold.get(
            "final_paper_execute_guard_refusal_expected", "missing"
        ),
        "final_paper_execute_guard_resource_admission_status": execution_scaffold.get(
            "final_paper_execute_guard_resource_admission_status", "missing"
        ),
        "final_paper_execute_guard_resource_admission_allowed": execution_scaffold.get(
            "final_paper_execute_guard_resource_admission_allowed", "missing"
        ),
        "final_paper_execute_guard_approval_token_present": execution_scaffold.get(
            "final_paper_execute_guard_approval_token_present", "missing"
        ),
        "final_paper_execute_guard_blockers": execution_scaffold.get(
            "final_paper_execute_guard_blockers", []
        ),
        "final_paper_execute_guard_prelaunch_blockers": execution_scaffold.get(
            "final_paper_execute_guard_prelaunch_blockers", []
        ),
        "final_paper_execute_guard_postrun_promotion_blockers": (
            execution_scaffold.get(
                "final_paper_execute_guard_postrun_promotion_blockers", []
            )
        ),
        "final_paper_execute_guard_blocker_phase_counts": execution_scaffold.get(
            "final_paper_execute_guard_blocker_phase_counts", {}
        ),
        "final_paper_execute_mode_available": execution_scaffold.get(
            "final_paper_execute_mode_available", "missing"
        ),
        "final_paper_execute_current_status": execution_scaffold.get(
            "final_paper_execute_current_status", "missing"
        ),
        "remaining_launch_blockers": all_blockers,
        "prelaunch_blockers": all_prelaunch_blockers,
        "postrun_promotion_blockers": all_postrun_promotion_blockers,
        "runtime_binding_evidence_blockers": all_runtime_binding_evidence_blockers,
        "required_after_real_run_command_count": len(REQUIRED_AFTER_REAL_RUN_COMMANDS),
        "required_after_real_run_commands": REQUIRED_AFTER_REAL_RUN_COMMANDS,
        "launch_allowed_after_prelaunch_clearance": not all_prelaunch_blockers,
        "prelaunch_blockers_block_launch": bool(all_prelaunch_blockers),
        "postrun_promotion_blockers_block_launch": False,
        "runtime_binding_evidence_blockers_block_launch": False,
        "runtime_binding_evidence_phase": FINAL_BINDING_RUNTIME_EVIDENCE_PHASE,
        "prelaunch_blocker_count": len(all_prelaunch_blockers),
        "postrun_promotion_blocker_count": len(all_postrun_promotion_blockers),
        "runtime_binding_evidence_blocker_count": len(
            all_runtime_binding_evidence_blockers
        ),
        "blocker_phase_counts": {
            "prelaunch": len(all_prelaunch_blockers),
            "postrun_promotion": len(all_postrun_promotion_blockers),
            FINAL_BINDING_RUNTIME_EVIDENCE_PHASE: len(
                all_runtime_binding_evidence_blockers
            ),
        },
        "scaffold_reported_runtime_hooks_reference_ready_not_executable": scaffold_reference_hooks,
        "ready_final_solver_surfaces": runtime_hook_readiness.get(
            "ready_final_solver_surfaces", []
        ),
        "native_smoke_ready_final_solver_surfaces": runtime_hook_readiness.get("native_smoke_ready_final_solver_surfaces", []),
        "unbound_final_solver_surfaces": runtime_hook_readiness.get(
            "unbound_final_solver_surfaces", []
        ),
        "cases": cases,
    }

    args.output_dir.mkdir(parents=True, exist_ok=True)
    json_path = args.output_dir / "final_run_execution_plan.json"
    csv_path = args.output_dir / "final_run_execution_plan.csv"
    md_path = args.output_dir / "final_run_execution_plan.md"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_csv(csv_path, cases)
    write_markdown(md_path, payload)
    print(
        "Wrote Gourbin final-run execution plan; "
        f"status={status} cases={len(cases)} "
        f"plan_ready={plan_ready_count} launch_allowed=False"
    )


if __name__ == "__main__":
    main()
