"""Generate a fail-closed prelaunch audit for Gourbin final paper runs.

This script does not approve resources, launch WarpX, allocate simulation
arrays, or write final solver provenance. It explains every current launch
blocker in the final-run plan and records the exact evidence that must change
before a large final paper run could be considered.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_FINAL_RUN_EXECUTION_PLAN = (
    ROOT / "runs_gourbin_2024" / "final_run_execution_plan.json"
)
DEFAULT_BINDING_READINESS = ROOT / "runs_gourbin_2024" / "final_binding_readiness.json"
DEFAULT_RESOURCE_APPROVAL_REQUEST = (
    ROOT / "runs_gourbin_2024" / "final_resource_approval_request.json"
)
DEFAULT_RESOURCE_ADMISSION_GUARD = (
    ROOT / "runs_gourbin_2024" / "final_resource_admission_guard.json"
)
DEFAULT_DISPATCH_CONFIRMATION_GUARD = (
    ROOT / "runs_gourbin_2024" / "final_dispatch_confirmation_guard.json"
)
DEFAULT_PROVENANCE_VALIDATION = (
    ROOT / "runs_gourbin_2024" / "final_solver_provenance_validation.json"
)
DEFAULT_PROMOTION_AUDIT = (
    ROOT / "runs_gourbin_2024" / "final_promotion_readiness_audit.json"
)
DEFAULT_RUN_VALIDATION = ROOT / "runs_gourbin_2024" / "run_validation_report.json"
DEFAULT_OUTPUT_DIR = ROOT / "runs_gourbin_2024"

BLOCKED_STATUS = "final_prelaunch_audit_blocked_not_final_runs"
FAILED_STATUS = "final_prelaunch_audit_failed"
SCOPE = "prelaunch_audit_only_not_resource_approval_not_final_solver_runs"

EXPECTED_BLOCKERS = {
    "final_paper_run_guard_refuses_until_prerequisites_ready",
    "final_solver_provenance_missing_until_real_run_finishes",
    "manifest_still_points_to_candidate_outputs",
    "requires_explicit_resource_budget_before_large_run",
}
EXPECTED_RUNTIME_BINDING_EVIDENCE_BLOCKERS = {
    "final_charge_current_deposition_arrays_not_bound",
    "final_paper_grid_field_read_write_not_bound",
    "final_particle_array_injection_not_bound",
    "final_particle_grid_not_bound",
    "final_particle_push_state_readback_not_bound",
    "openpmd_final_diagnostic_writer_not_bound",
}
POSTRUN_PROMOTION_BLOCKERS = {
    "final_solver_provenance_missing_until_real_run_finishes",
    "manifest_still_points_to_candidate_outputs",
}
PRELAUNCH_BLOCKERS = EXPECTED_BLOCKERS - POSTRUN_PROMOTION_BLOCKERS

SURFACE_BY_BLOCKER = {
    "final_particle_array_injection_not_bound": "warpx_particle_array_injection",
    "final_particle_push_state_readback_not_bound": "warpx_particle_push_state_readback",
    "final_charge_current_deposition_arrays_not_bound": (
        "warpx_charge_current_deposition_arrays"
    ),
    "final_paper_grid_field_read_write_not_bound": "warpx_paper_grid_field_read_write",
    "openpmd_final_diagnostic_writer_not_bound": "openpmd_final_diagnostic_writer",
}

BLOCKER_SPECS = {
    "requires_explicit_resource_budget_before_large_run": {
        "category": "resource_approval",
        "required_evidence": (
            "Explicit user-approved RAM/disk/concurrency budget with sufficient "
            "margin for the requested final paper run."
        ),
        "clearance_condition": (
            "resource_admission_allowed, resource_approval_granted, and "
            "explicit_resource_budget_approved are true in a current resource "
            "admission guard artifact."
        ),
        "evidence_paths": [
            "runs_gourbin_2024/final_resource_approval_request.json",
            "runs_gourbin_2024/final_resource_admission_guard.json",
        ],
    },
    "final_particle_array_injection_not_bound": {
        "category": "runtime_binding_evidence",
        "required_evidence": (
            "The final executable driver injects the fixed weighted seed schedules "
            "into native WarpX particle arrays for the paper cases."
        ),
        "clearance_condition": (
            "After a real final paper run, accepted final binding evidence shows "
            "warpx_particle_array_injection in ready_final_solver_surfaces."
        ),
        "evidence_paths": ["runs_gourbin_2024/final_binding_readiness.json"],
    },
    "final_particle_push_state_readback_not_bound": {
        "category": "runtime_binding_evidence",
        "required_evidence": (
            "The final executable driver advances and reads back weighted particle "
            "state for the paper cases."
        ),
        "clearance_condition": (
            "After a real final paper run, accepted final binding evidence shows "
            "warpx_particle_push_state_readback in ready_final_solver_surfaces."
        ),
        "evidence_paths": ["runs_gourbin_2024/final_binding_readiness.json"],
    },
    "final_charge_current_deposition_arrays_not_bound": {
        "category": "runtime_binding_evidence",
        "required_evidence": (
            "The final executable driver deposits weighted particle charge/current "
            "into the field-solver arrays used by the paper run."
        ),
        "clearance_condition": (
            "After a real final paper run, accepted final binding evidence shows "
            "warpx_charge_current_deposition_arrays in ready_final_solver_surfaces."
        ),
        "evidence_paths": ["runs_gourbin_2024/final_binding_readiness.json"],
    },
    "final_paper_grid_field_read_write_not_bound": {
        "category": "runtime_binding_evidence",
        "required_evidence": (
            "The final executable driver reads and writes the paper-grid electric "
            "field state used for self-consistent collapse."
        ),
        "clearance_condition": (
            "After a real final paper run, accepted final binding evidence shows "
            "warpx_paper_grid_field_read_write in ready_final_solver_surfaces."
        ),
        "evidence_paths": ["runs_gourbin_2024/final_binding_readiness.json"],
    },
    "openpmd_final_diagnostic_writer_not_bound": {
        "category": "runtime_binding_evidence",
        "required_evidence": (
            "The final executable driver writes and validates openPMD diagnostics "
            "for weighted particles and grid fields."
        ),
        "clearance_condition": (
            "After a real final paper run, accepted final binding evidence shows "
            "openpmd_final_diagnostic_writer in ready_final_solver_surfaces."
        ),
        "evidence_paths": ["runs_gourbin_2024/final_binding_readiness.json"],
    },
    "final_particle_grid_not_bound": {
        "category": "runtime_binding_evidence",
        "required_evidence": (
            "All final particle, deposition, field, and diagnostic surfaces are "
            "bound in the executable paper-run driver."
        ),
        "clearance_condition": (
            "After a real final paper run, accepted final binding evidence marks "
            "final_particle_grid_bound true, ready_final_solver_surfaces covers "
            "all required surfaces, and unbound_final_solver_surfaces is empty."
        ),
        "evidence_paths": ["runs_gourbin_2024/final_binding_readiness.json"],
    },
    "final_paper_run_guard_refuses_until_prerequisites_ready": {
        "category": "execute_guard",
        "required_evidence": (
            "The final paper-run command remains guarded until resource approval "
            "and non-binding prelaunch prerequisites are ready, then requires "
            "explicit final dispatch confirmation before real solver work can "
            "start. Final particle/grid binding evidence is produced and "
            "validated after dispatch."
        ),
        "clearance_condition": (
            "The guard changes only after all other prelaunch blockers clear; until "
            "then the expected status is final_driver_final_paper_run_refused_prerequisites_missing. "
            "After prelaunch clears, the expected status is a post-clearance "
            "real-run-confirmation refusal until final_dispatch_confirmation_guard "
            "is explicitly confirmed. Final-solver provenance and manifest "
            "promotion remain post-run checks."
        ),
        "evidence_paths": [
            "cases/gourbin_2024/final_solver_execution_scaffold/execution_scaffold_summary.json",
            "runs_gourbin_2024/final_run_execution_plan.json",
            "runs_gourbin_2024/final_dispatch_confirmation_guard.json",
        ],
    },
    "final_solver_provenance_missing_until_real_run_finishes": {
        "category": "final_solver_provenance",
        "required_evidence": (
            "Each final paper run directory contains final_solver_provenance.json "
            "that passes the final-solver provenance validator."
        ),
        "clearance_condition": (
            "final_solver_provenance_ready_count is 9 and "
            "can_promote_with_provenance is true."
        ),
        "evidence_paths": ["runs_gourbin_2024/final_solver_provenance_validation.json"],
    },
    "manifest_still_points_to_candidate_outputs": {
        "category": "manifest_promotion",
        "required_evidence": (
            "The run manifest points to validated final solver outputs rather than "
            "candidate/reduced packages."
        ),
        "clearance_condition": (
            "manifest_status_not_passed_count is 0 and auto_promotion_allowed is true "
            "after final solver provenance is ready."
        ),
        "evidence_paths": [
            "runs_gourbin_2024/final_promotion_readiness_audit.json",
            "runs_gourbin_2024/run_validation_report.json",
        ],
    },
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


def int_value(value: Any, default: int = 0) -> int:
    try:
        return int(value)
    except (TypeError, ValueError):
        return default


def blocker_phase(blocker: str) -> str:
    if blocker in POSTRUN_PROMOTION_BLOCKERS:
        return "postrun_promotion"
    if blocker in EXPECTED_RUNTIME_BINDING_EVIDENCE_BLOCKERS:
        return "runtime_binding_evidence_after_dispatch"
    return "prelaunch"


def phase_counts(blockers: list[dict[str, Any]]) -> dict[str, int]:
    counts = {
        "prelaunch": 0,
        "postrun_promotion": 0,
        "runtime_binding_evidence_after_dispatch": 0,
    }
    for blocker in blockers:
        phase = str(blocker.get("gate_phase", "prelaunch"))
        counts[phase] = counts.get(phase, 0) + 1
    return counts


def bool_value(value: Any) -> bool:
    return value is True


def surface_state(blocker: str, binding: dict[str, Any]) -> dict[str, Any]:
    surface = SURFACE_BY_BLOCKER.get(blocker, "")
    ready_surfaces = set(binding.get("ready_final_solver_surfaces", []))
    native_surfaces = set(binding.get("native_smoke_ready_final_solver_surfaces", []))
    unbound_surfaces = set(binding.get("unbound_final_solver_surfaces", []))
    if not surface:
        return {}
    return {
        "surface": surface,
        "native_smoke_ready": surface in native_surfaces,
        "final_ready": surface in ready_surfaces,
        "unbound": surface in unbound_surfaces,
    }


def blocker_record(
    blocker: str,
    plan: dict[str, Any],
    binding: dict[str, Any],
    resource_request: dict[str, Any],
    resource_admission: dict[str, Any],
    dispatch_confirmation: dict[str, Any],
    provenance_validation: dict[str, Any],
    promotion_audit: dict[str, Any],
    run_validation: dict[str, Any],
) -> dict[str, Any]:
    spec = BLOCKER_SPECS.get(
        blocker,
        {
            "category": "unknown",
            "required_evidence": "Unrecognized blocker; inspect the final-run plan.",
            "clearance_condition": "Add an explicit blocker spec before launch.",
            "evidence_paths": ["runs_gourbin_2024/final_run_execution_plan.json"],
        },
    )
    observed: dict[str, Any] = {
        "final_run_plan_status": plan.get("status", "missing"),
        "final_run_plan_launch_allowed": plan.get("launch_allowed", "missing"),
    }
    if spec["category"] == "resource_approval":
        observed.update(
            {
                "resource_approval_request_status": resource_request.get(
                    "status", "missing"
                ),
                "approval_request_is_approval": resource_request.get(
                    "approval_request_is_approval", "missing"
                ),
                "resource_approval_granted": resource_request.get(
                    "resource_approval_granted", "missing"
                ),
                "explicit_resource_budget_approved": resource_request.get(
                    "explicit_resource_budget_approved", "missing"
                ),
                "requested_serial_ram_gib": resource_request.get(
                    "requested_serial_ram_gib", "missing"
                ),
                "resource_admission_guard_status": resource_admission.get(
                    "status", "missing"
                ),
                "approval_token_present": resource_admission.get(
                    "approval_token_present", "missing"
                ),
                "resource_admission_allowed": resource_admission.get(
                    "resource_admission_allowed", "missing"
                ),
            }
        )
    elif spec["category"] == "runtime_binding_evidence":
        observed.update(
            {
                "binding_readiness_status": binding.get("status", "missing"),
                "final_particle_grid_bound": binding.get(
                    "final_particle_grid_bound", "missing"
                ),
                "ready_final_solver_surfaces": binding.get(
                    "ready_final_solver_surfaces", []
                ),
                "unbound_final_solver_surfaces": binding.get(
                    "unbound_final_solver_surfaces", []
                ),
                "surface_state": surface_state(blocker, binding),
            }
        )
    elif spec["category"] == "final_solver_provenance":
        observed.update(
            {
                "provenance_validation_status": provenance_validation.get(
                    "status", "missing"
                ),
                "final_solver_provenance_ready_count": provenance_validation.get(
                    "final_solver_provenance_ready_count", "missing"
                ),
                "provenance_file_missing_count": provenance_validation.get(
                    "provenance_file_missing_count", "missing"
                ),
                "can_promote_with_provenance": provenance_validation.get(
                    "can_promote_with_provenance", "missing"
                ),
            }
        )
    elif spec["category"] == "manifest_promotion":
        observed.update(
            {
                "promotion_audit_status": promotion_audit.get("status", "missing"),
                "manifest_status_not_passed_count": promotion_audit.get(
                    "manifest_status_not_passed_count", "missing"
                ),
                "auto_promotion_allowed": promotion_audit.get(
                    "auto_promotion_allowed", "missing"
                ),
                "run_validation_status": run_validation.get("status", "missing"),
                "validated_run_count": run_validation.get(
                    "validated_run_count", "missing"
                ),
            }
        )
    elif spec["category"] == "execute_guard":
        observed.update(
            {
                "final_paper_execute_guard_status": plan.get(
                    "final_paper_execute_guard_status", "missing"
                ),
                "final_paper_execute_guard_ready": plan.get(
                    "final_paper_execute_guard_ready", "missing"
                ),
                "final_paper_execute_mode_available": plan.get(
                    "final_paper_execute_mode_available", "missing"
                ),
                "dispatch_confirmation_guard_status": dispatch_confirmation.get(
                    "status", "missing"
                ),
                "dispatch_confirmation_allowed": dispatch_confirmation.get(
                    "dispatch_confirmation_allowed", "missing"
                ),
                "dispatch_confirmation_token_present": dispatch_confirmation.get(
                    "dispatch_confirmation_token_present", "missing"
                ),
                "real_run_confirmation_present": dispatch_confirmation.get(
                    "real_run_confirmation_present", "missing"
                ),
            }
        )
    return {
        "blocker_id": blocker,
        "category": spec["category"],
        "gate_phase": blocker_phase(blocker),
        "expected_blocker": (
            blocker in EXPECTED_BLOCKERS
            or blocker in EXPECTED_RUNTIME_BINDING_EVIDENCE_BLOCKERS
        ),
        "required_evidence": spec["required_evidence"],
        "clearance_condition": spec["clearance_condition"],
        "current_evidence_paths": spec["evidence_paths"],
        "current_observed_state": observed,
        "audit_allocates_simulation_arrays": False,
        "audit_launch_allowed": False,
    }


def category_counts(blockers: list[dict[str, Any]]) -> dict[str, int]:
    counts: dict[str, int] = {}
    for blocker in blockers:
        category = str(blocker.get("category", "unknown"))
        counts[category] = counts.get(category, 0) + 1
    return counts


def case_records(plan: dict[str, Any]) -> list[dict[str, Any]]:
    records: list[dict[str, Any]] = []
    for case in plan.get("cases", []):
        blockers = list(case.get("launch_blockers", []))
        prelaunch_blockers = list(case.get("prelaunch_blockers") or [])
        postrun_promotion_blockers = list(
            case.get("postrun_promotion_blockers") or []
        )
        runtime_binding_evidence_blockers = list(
            case.get("runtime_binding_evidence_blockers") or []
        )
        if not prelaunch_blockers and not postrun_promotion_blockers:
            prelaunch_blockers = [
                item for item in blockers if blocker_phase(item) == "prelaunch"
            ]
            postrun_promotion_blockers = [
                item
                for item in blockers
                if blocker_phase(item) == "postrun_promotion"
            ]
        records.append(
            {
                "case_id": case.get("case_id", "missing"),
                "prelaunch_clearance_granted": False,
                "launch_allowed": False,
                "final_run_validated": False,
                "guarded_final_paper_execute_command": case.get(
                    "guarded_final_paper_execute_command", ""
                ),
                "guarded_final_paper_execute_current_status": case.get(
                    "guarded_final_paper_execute_current_status", ""
                ),
                "launch_blocker_count": len(blockers),
                "launch_blockers": blockers,
                "prelaunch_blocker_count": len(prelaunch_blockers),
                "prelaunch_blockers": prelaunch_blockers,
                "postrun_promotion_blocker_count": len(postrun_promotion_blockers),
                "postrun_promotion_blockers": postrun_promotion_blockers,
                "runtime_binding_evidence_blocker_count": len(
                    runtime_binding_evidence_blockers
                ),
                "runtime_binding_evidence_blockers": (
                    runtime_binding_evidence_blockers
                ),
                "runtime_binding_evidence_blockers_block_launch": False,
                "planned_run_dir": case.get("planned_run_dir", ""),
                "final_solver_provenance_path": case.get(
                    "final_solver_provenance_path", ""
                ),
            }
        )
    return records


def build_payload(args: argparse.Namespace) -> dict[str, Any]:
    plan = load_json(args.final_run_execution_plan)
    binding = load_json(args.binding_readiness)
    resource_request = load_json(args.resource_approval_request)
    resource_admission = load_json(args.resource_admission_guard)
    dispatch_confirmation = load_json(args.dispatch_confirmation_guard)
    provenance_validation = load_json(args.provenance_validation)
    promotion_audit = load_json(args.promotion_audit)
    run_validation = load_json(args.run_validation)

    validation_errors: list[str] = []
    if plan.get("status") != "final_run_execution_plan_ready_not_executed":
        validation_errors.append("final_run_execution_plan_not_ready")
    if plan.get("launch_allowed") is not False:
        validation_errors.append("final_run_execution_plan_launch_allowed")
    if int_value(plan.get("case_count"), -1) != 9:
        validation_errors.append("final_run_execution_plan_case_count_not_9")
    if binding.get("status") != "final_binding_readiness_native_smokes_ready_final_particle_grid_unbound":
        validation_errors.append("binding_readiness_status_unexpected")
    if binding.get("final_particle_grid_bound") is not False:
        validation_errors.append("binding_readiness_claims_final_particle_grid_bound")
    if resource_request.get("status") != (
        "final_resource_approval_request_ready_not_approved_not_final_runs"
    ):
        validation_errors.append("resource_approval_request_not_ready")
    if resource_request.get("resource_approval_granted") is not False:
        validation_errors.append("resource_approval_already_granted")
    if resource_admission.get("status") != (
        "final_resource_admission_guard_ready_refused_no_token_not_final_runs"
    ):
        validation_errors.append("resource_admission_guard_not_refused_no_token")
    if resource_admission.get("resource_admission_allowed") is not False:
        validation_errors.append("resource_admission_already_allowed")
    if resource_admission.get("approval_token_present") is not False:
        validation_errors.append("resource_admission_token_present")
    if provenance_validation.get("status") != (
        "final_solver_provenance_validation_ready_missing_final_solver_evidence"
    ):
        validation_errors.append("final_solver_provenance_validation_status_unexpected")
    if int_value(provenance_validation.get("final_solver_provenance_ready_count"), -1) != 0:
        validation_errors.append("final_solver_provenance_ready_count_not_0")
    final_physics_ready_count = int_value(
        promotion_audit.get("final_physics_evidence_ready_count"), -1
    )
    final_physics_missing_count = int_value(
        promotion_audit.get("final_physics_evidence_missing_count"), -1
    )
    promotion_case_count = int_value(promotion_audit.get("case_count"), -1)
    final_physics_state_ok = (
        promotion_case_count == 9
        and final_physics_ready_count in {0, promotion_case_count}
        and final_physics_ready_count + final_physics_missing_count
        == promotion_case_count
    )
    promotion_accounting_ok = (
        int_value(promotion_audit.get("case_count"), -1) == 9
        and int_value(promotion_audit.get("artifact_contract_ready_count"), -1) == 9
        and final_physics_state_ok
        and int_value(promotion_audit.get("final_solver_provenance_ready_count"), -1)
        == 0
        and int_value(promotion_audit.get("manifest_status_not_passed_count"), -1) == 9
        and int_value(promotion_audit.get("only_expected_blocker_count"), -1) == 9
        and promotion_audit.get("auto_promotion_allowed") is False
        and not promotion_audit.get("nonexpected_blocker_cases")
    )
    if not promotion_accounting_ok:
        validation_errors.append("final_promotion_readiness_audit_accounting_unexpected")
    if run_validation.get("status") != "fail":
        validation_errors.append("run_validation_status_not_fail_for_candidate_runs")

    plan_blockers = set(plan.get("remaining_launch_blockers", []))
    plan_prelaunch_blockers = set(plan.get("prelaunch_blockers", []))
    plan_postrun_promotion_blockers = set(
        plan.get("postrun_promotion_blockers", [])
    )
    plan_runtime_binding_evidence_blockers = set(
        plan.get("runtime_binding_evidence_blockers", [])
    )
    unknown_blockers = sorted(plan_blockers - set(BLOCKER_SPECS))
    unknown_runtime_binding_blockers = sorted(
        plan_runtime_binding_evidence_blockers - set(BLOCKER_SPECS)
    )
    missing_expected_blockers = sorted(EXPECTED_BLOCKERS - plan_blockers)
    unexpected_missing_current_blockers = sorted(plan_blockers - EXPECTED_BLOCKERS)
    missing_runtime_binding_blockers = sorted(
        EXPECTED_RUNTIME_BINDING_EVIDENCE_BLOCKERS
        - plan_runtime_binding_evidence_blockers
    )
    unexpected_runtime_binding_blockers = sorted(
        plan_runtime_binding_evidence_blockers
        - EXPECTED_RUNTIME_BINDING_EVIDENCE_BLOCKERS
    )
    if unknown_blockers:
        validation_errors.extend(f"unknown_launch_blocker:{item}" for item in unknown_blockers)
    if unknown_runtime_binding_blockers:
        validation_errors.extend(
            f"unknown_runtime_binding_evidence_blocker:{item}"
            for item in unknown_runtime_binding_blockers
        )
    if missing_expected_blockers:
        validation_errors.extend(
            f"expected_launch_blocker_missing:{item}"
            for item in missing_expected_blockers
        )
    if unexpected_missing_current_blockers:
        validation_errors.extend(
            f"unexpected_launch_blocker:{item}"
            for item in unexpected_missing_current_blockers
        )
    if missing_runtime_binding_blockers:
        validation_errors.extend(
            f"expected_runtime_binding_evidence_blocker_missing:{item}"
            for item in missing_runtime_binding_blockers
        )
    if unexpected_runtime_binding_blockers:
        validation_errors.extend(
            f"unexpected_runtime_binding_evidence_blocker:{item}"
            for item in unexpected_runtime_binding_blockers
        )
    if plan_prelaunch_blockers != (plan_blockers - POSTRUN_PROMOTION_BLOCKERS):
        validation_errors.append("prelaunch_blocker_phase_split_mismatch")
    if plan_postrun_promotion_blockers != (plan_blockers & POSTRUN_PROMOTION_BLOCKERS):
        validation_errors.append("postrun_promotion_blocker_phase_split_mismatch")

    blockers = [
        blocker_record(
            blocker,
            plan,
            binding,
            resource_request,
            resource_admission,
            dispatch_confirmation,
            provenance_validation,
            promotion_audit,
            run_validation,
        )
        for blocker in sorted(plan_blockers)
    ]
    runtime_binding_evidence_records = [
        blocker_record(
            blocker,
            plan,
            binding,
            resource_request,
            resource_admission,
            dispatch_confirmation,
            provenance_validation,
            promotion_audit,
            run_validation,
        )
        for blocker in sorted(plan_runtime_binding_evidence_blockers)
    ]
    current_prelaunch_blockers = [
        item["blocker_id"]
        for item in blockers
        if item.get("gate_phase") == "prelaunch"
    ]
    current_postrun_promotion_blockers = [
        item["blocker_id"]
        for item in blockers
        if item.get("gate_phase") == "postrun_promotion"
    ]
    current_runtime_binding_evidence_blockers = [
        item["blocker_id"] for item in runtime_binding_evidence_records
    ]
    cases = case_records(plan)
    if len(cases) != 9:
        validation_errors.append("prelaunch_case_count_not_9")
    if any(case.get("launch_allowed") is not False for case in cases):
        validation_errors.append("prelaunch_case_launch_allowed")

    status = (
        BLOCKED_STATUS
        if not validation_errors and bool(blockers) and plan.get("launch_allowed") is False
        else FAILED_STATUS
    )
    return {
        "description": "Fail-closed prelaunch audit for Gourbin 2024 final paper runs.",
        "generated_by": "scripts/generate_gourbin_final_prelaunch_audit.py",
        "status": status,
        "scope": SCOPE,
        "final_run_execution_plan_path": workspace_path(args.final_run_execution_plan),
        "binding_readiness_path": workspace_path(args.binding_readiness),
        "resource_approval_request_path": workspace_path(args.resource_approval_request),
        "resource_admission_guard_path": workspace_path(args.resource_admission_guard),
        "dispatch_confirmation_guard_path": workspace_path(
            args.dispatch_confirmation_guard
        ),
        "provenance_validation_path": workspace_path(args.provenance_validation),
        "promotion_audit_path": workspace_path(args.promotion_audit),
        "run_validation_path": workspace_path(args.run_validation),
        "case_count": len(cases),
        "validation_error_count": len(validation_errors),
        "validation_errors": validation_errors,
        "prelaunch_clearance_granted": False,
        "prelaunch_clearance_blocked": True,
        "launch_allowed": False,
        "would_start_warpx": False,
        "would_allocate_simulation_arrays": False,
        "would_write_final_solver_provenance": False,
        "final_run_validated": False,
        "resource_approval_granted": bool_value(
            resource_admission.get("resource_approval_granted")
        ),
        "explicit_resource_budget_approved": bool_value(
            resource_admission.get("explicit_resource_budget_approved")
        ),
        "resource_admission_guard_status": resource_admission.get(
            "status", "missing"
        ),
        "resource_admission_allowed": bool_value(
            resource_admission.get("resource_admission_allowed")
        ),
        "approval_token_present": bool_value(
            resource_admission.get("approval_token_present")
        ),
        "dispatch_confirmation_guard_status": dispatch_confirmation.get(
            "status", "missing"
        ),
        "dispatch_confirmation_allowed": bool_value(
            dispatch_confirmation.get("dispatch_confirmation_allowed")
        ),
        "dispatch_confirmation_token_present": bool_value(
            dispatch_confirmation.get("dispatch_confirmation_token_present")
        ),
        "real_run_confirmation_required": True,
        "real_run_confirmation_present": bool_value(
            dispatch_confirmation.get("real_run_confirmation_present")
        ),
        "final_particle_grid_bound": bool_value(binding.get("final_particle_grid_bound")),
        "ready_final_solver_surfaces": binding.get("ready_final_solver_surfaces", []),
        "native_smoke_ready_final_solver_surfaces": binding.get(
            "native_smoke_ready_final_solver_surfaces", []
        ),
        "unbound_final_solver_surfaces": binding.get(
            "unbound_final_solver_surfaces", []
        ),
        "final_solver_provenance_ready_count": provenance_validation.get(
            "final_solver_provenance_ready_count"
        ),
        "auto_promotion_allowed": bool_value(promotion_audit.get("auto_promotion_allowed")),
        "run_validation_status": run_validation.get("status", "missing"),
        "current_launch_blocker_count": len(blockers),
        "current_launch_blockers": [item["blocker_id"] for item in blockers],
        "current_prelaunch_blocker_count": len(current_prelaunch_blockers),
        "current_prelaunch_blockers": current_prelaunch_blockers,
        "current_postrun_promotion_blocker_count": len(
            current_postrun_promotion_blockers
        ),
        "current_postrun_promotion_blockers": current_postrun_promotion_blockers,
        "expected_launch_blockers": sorted(EXPECTED_BLOCKERS),
        "expected_prelaunch_blockers": sorted(PRELAUNCH_BLOCKERS),
        "expected_postrun_promotion_blockers": sorted(POSTRUN_PROMOTION_BLOCKERS),
        "current_runtime_binding_evidence_blocker_count": len(
            current_runtime_binding_evidence_blockers
        ),
        "current_runtime_binding_evidence_blockers": (
            current_runtime_binding_evidence_blockers
        ),
        "runtime_binding_evidence_blockers_block_launch": False,
        "expected_runtime_binding_evidence_blockers": sorted(
            EXPECTED_RUNTIME_BINDING_EVIDENCE_BLOCKERS
        ),
        "blocker_category_counts": category_counts(
            blockers + runtime_binding_evidence_records
        ),
        "blocker_phase_counts": phase_counts(
            blockers + runtime_binding_evidence_records
        ),
        "blockers": blockers,
        "runtime_binding_evidence_blockers": runtime_binding_evidence_records,
        "cases": cases,
    }


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "blocker_id",
        "category",
        "gate_phase",
        "expected_blocker",
        "required_evidence",
        "clearance_condition",
        "current_evidence_paths",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            flat = {name: row.get(name, "") for name in fieldnames}
            flat["current_evidence_paths"] = ";".join(row.get("current_evidence_paths", []))
            writer.writerow(flat)


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Final Prelaunch Audit",
        "",
        "Generated by `scripts/generate_gourbin_final_prelaunch_audit.py`.",
        "",
        "This is a fail-closed audit. It does not approve resources, launch",
        "WarpX, allocate simulation arrays, or write final solver provenance.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Scope: `{payload['scope']}`.",
        f"- Case count: `{payload['case_count']}`.",
        f"- Prelaunch clearance granted: `{payload['prelaunch_clearance_granted']}`.",
        f"- Launch allowed: `{payload['launch_allowed']}`.",
        f"- Current launch blockers: `{payload['current_launch_blocker_count']}`.",
        f"- Current prelaunch blockers: `{payload['current_prelaunch_blocker_count']}`.",
        f"- Current post-run promotion blockers: `{payload['current_postrun_promotion_blocker_count']}`.",
        f"- Runtime binding evidence blockers: `{payload['current_runtime_binding_evidence_blocker_count']}`.",
        f"- Resource approval granted: `{payload['resource_approval_granted']}`.",
        f"- Final particle/grid bound: `{payload['final_particle_grid_bound']}`.",
        f"- Final solver provenance ready count: `{payload['final_solver_provenance_ready_count']}`.",
        f"- Auto promotion allowed: `{payload['auto_promotion_allowed']}`.",
        "",
        "## Blocker Categories",
        "",
    ]
    for category, count in sorted(payload["blocker_category_counts"].items()):
        lines.append(f"- `{category}`: `{count}`.")
    lines.extend(["", "## Blocker Phases", ""])
    for phase, count in sorted(payload["blocker_phase_counts"].items()):
        lines.append(f"- `{phase}`: `{count}`.")
    lines.extend(
        [
            "",
            "## Blockers",
            "",
            "| Blocker | Phase | Category | Required Evidence |",
            "| --- | --- | --- | --- |",
        ]
    )
    for blocker in payload["blockers"]:
        lines.append(
            f"| `{blocker['blocker_id']}` | `{blocker['gate_phase']}` | "
            f"`{blocker['category']}` | "
            f"{blocker['required_evidence']} |"
        )
    lines.extend(
        [
            "",
            "## Runtime Binding Evidence",
            "",
            "| Blocker | Phase | Category | Required Evidence |",
            "| --- | --- | --- | --- |",
        ]
    )
    for blocker in payload["runtime_binding_evidence_blockers"]:
        lines.append(
            f"| `{blocker['blocker_id']}` | `{blocker['gate_phase']}` | "
            f"`{blocker['category']}` | "
            f"{blocker['required_evidence']} |"
        )
    lines.extend(["", "## Validation Errors", ""])
    if payload["validation_errors"]:
        lines.extend(f"- `{item}`" for item in payload["validation_errors"])
    else:
        lines.append("- None.")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--final-run-execution-plan",
        type=Path,
        default=DEFAULT_FINAL_RUN_EXECUTION_PLAN,
    )
    parser.add_argument(
        "--binding-readiness",
        type=Path,
        default=DEFAULT_BINDING_READINESS,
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
    parser.add_argument(
        "--provenance-validation",
        type=Path,
        default=DEFAULT_PROVENANCE_VALIDATION,
    )
    parser.add_argument("--promotion-audit", type=Path, default=DEFAULT_PROMOTION_AUDIT)
    parser.add_argument("--run-validation", type=Path, default=DEFAULT_RUN_VALIDATION)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    payload = build_payload(args)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    json_path = args.output_dir / "final_prelaunch_audit.json"
    csv_path = args.output_dir / "final_prelaunch_audit.csv"
    md_path = args.output_dir / "final_prelaunch_audit.md"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_csv(csv_path, payload["blockers"] + payload["runtime_binding_evidence_blockers"])
    write_markdown(md_path, payload)
    print(
        "Wrote final prelaunch audit; "
        f"status={payload['status']} blockers={payload['current_launch_blocker_count']} "
        "launch_allowed=False"
    )
    if payload["status"] == FAILED_STATUS:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
