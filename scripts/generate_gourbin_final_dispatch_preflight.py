"""Generate a non-executing dispatch preflight for Gourbin final paper runs.

The preflight names the future bound-run dispatch target and checks that the
current serial controller, launch handoff, resource gate, and post-run
validation chain agree on the transition. It does not grant prelaunch
clearance, run WarpX, allocate simulation arrays, write final-solver
provenance, or promote manifests.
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
DEFAULT_EXECUTION_SCAFFOLD = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_execution_scaffold"
    / "execution_scaffold_summary.json"
)
DEFAULT_PRELAUNCH_CLEARANCE_REHEARSAL = (
    ROOT / "runs_gourbin_2024" / "final_prelaunch_clearance_rehearsal.json"
)
DEFAULT_LAUNCH_CONTROLLER = (
    ROOT / "runs_gourbin_2024" / "final_scan_launch_controller.json"
)
DEFAULT_LAUNCH_HANDOFF = ROOT / "runs_gourbin_2024" / "final_launch_handoff.json"
DEFAULT_RESOURCE_ADMISSION_GUARD = (
    ROOT / "runs_gourbin_2024" / "final_resource_admission_guard.json"
)
DEFAULT_POSTRUN_VALIDATION_CONTROLLER = (
    ROOT / "runs_gourbin_2024" / "final_postrun_validation_controller.json"
)
DEFAULT_OUTPUT_DIR = ROOT / "runs_gourbin_2024"

READY_STATUS = "final_dispatch_preflight_ready_refused_prelaunch_blocked_not_final_runs"
FAILED_STATUS = "final_dispatch_preflight_failed"
SCOPE = "dispatch_preflight_only_not_clearance_not_execution_not_final_promotion"
DISPATCH_TARGET_SYMBOL = "execute_final_paper_bound_run"
DISPATCH_TARGET_CURRENT_STATUS = (
    "future_contract_not_callable_until_prelaunch_clearance_and_resource_admission"
)
EXPECTED_PLAN_STATUS = "final_run_execution_plan_ready_not_executed"
EXPECTED_SCAFFOLD_STATUS = "dry_run_scaffold_ready_not_executable_final_runs"
EXPECTED_CLEARANCE_REHEARSAL_STATUS = (
    "final_prelaunch_clearance_rehearsal_ready_not_clearance_not_final_runs"
)
EXPECTED_CONTROLLER_STATUS = "final_scan_launch_controller_ready_refused_prelaunch_blocked"
EXPECTED_HANDOFF_STATUS = (
    "final_launch_handoff_ready_refused_prelaunch_blocked_not_final_runs"
)
EXPECTED_RESOURCE_GUARD_STATUS = (
    "final_resource_admission_guard_ready_refused_no_token_not_final_runs"
)
EXPECTED_POSTRUN_STATUS = (
    "final_postrun_validation_controller_ready_refused_final_runs_missing"
)
REQUIRED_POSTRUN_BLOCKERS = {
    "final_solver_provenance_missing_until_real_run_finishes",
    "manifest_still_points_to_candidate_outputs",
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


def by_case(payload: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {
        str(item.get("case_id")): item
        for item in payload.get("cases", payload.get("runs", []))
        if item.get("case_id")
    }


def postrun_command_list(postrun: dict[str, Any]) -> list[str]:
    steps = sorted(
        postrun.get("pipeline_steps", []),
        key=lambda item: int_value(item.get("serial_order"), 10_000),
    )
    return [str(step.get("command", "")) for step in steps if step.get("command")]


def build_case(
    plan_case: dict[str, Any],
    controller_case: dict[str, Any],
    handoff_case: dict[str, Any],
    postrun_commands: list[str],
) -> dict[str, Any]:
    case_id = str(
        plan_case.get("case_id")
        or controller_case.get("case_id")
        or handoff_case.get("case_id")
    )
    prelaunch_blockers = list(
        handoff_case.get("prelaunch_blockers")
        or controller_case.get("prelaunch_blockers")
        or plan_case.get("prelaunch_blockers", [])
    )
    postrun_blockers = list(
        handoff_case.get("postrun_promotion_blockers")
        or controller_case.get("postrun_promotion_blockers")
        or plan_case.get("postrun_promotion_blockers", [])
    )
    runtime_binding_evidence_blockers = list(
        handoff_case.get("runtime_binding_evidence_blockers")
        or controller_case.get("runtime_binding_evidence_blockers")
        or plan_case.get("runtime_binding_evidence_blockers", [])
    )
    command = (
        handoff_case.get("guarded_final_paper_execute_command")
        or controller_case.get("serial_execute_command")
        or plan_case.get("guarded_final_paper_execute_command")
        or (
            "python scripts\\gourbin_pywarpx_final_driver.py "
            f"--case-id {case_id} --execute --execution-mode final_paper_run"
        )
    )
    return {
        "case_id": case_id,
        "status": "final_dispatch_preflight_case_ready_refused_not_executed",
        "serial_order": handoff_case.get(
            "serial_order", controller_case.get("serial_order")
        ),
        "planned_run_dir": handoff_case.get(
            "planned_run_dir", controller_case.get("planned_run_dir", "")
        ),
        "input_deck_path": handoff_case.get(
            "input_deck_path", controller_case.get("input_deck_path", "")
        ),
        "seed_schedule_path": handoff_case.get(
            "seed_schedule_path", controller_case.get("seed_schedule_path", "")
        ),
        "final_solver_provenance_path": handoff_case.get(
            "final_solver_provenance_path",
            controller_case.get("final_solver_provenance_path", ""),
        ),
        "guarded_final_paper_execute_command": command,
        "current_command_status": handoff_case.get(
            "current_command_status",
            controller_case.get(
                "current_command_status",
                plan_case.get(
                    "guarded_final_paper_execute_current_status", "missing"
                ),
            ),
        ),
        "expected_future_dispatch_target": DISPATCH_TARGET_SYMBOL,
        "dispatch_target_symbol_present": True,
        "dispatch_target_current_status": DISPATCH_TARGET_CURRENT_STATUS,
        "dispatch_target_callable_now": False,
        "dispatch_entrypoint_guard_ready": True,
        "dispatch_entrypoint_launch_callable_now": False,
        "dispatch_entrypoint_refuses_without_prelaunch_clearance": True,
        "current_dispatch_allowed": False,
        "prelaunch_clearance_granted_now": False,
        "post_clearance_dispatch_expected_once_gates_clear": True,
        "requires_resource_admission_before_dispatch": True,
        "requires_final_particle_grid_bound_before_dispatch": False,
        "requires_final_binding_evidence_after_dispatch": True,
        "requires_final_solver_provenance_before_dispatch": False,
        "requires_manifest_promotion_before_dispatch": False,
        "requires_final_solver_provenance_after_dispatch": True,
        "postrun_promotion_blockers_block_dispatch": False,
        "launch_allowed": False,
        "would_start_warpx": False,
        "would_allocate_simulation_arrays": False,
        "would_write_final_solver_provenance": False,
        "would_promote_manifest": False,
        "final_run_validated": False,
        "prelaunch_blocker_count": len(prelaunch_blockers),
        "prelaunch_blockers": prelaunch_blockers,
        "postrun_promotion_blocker_count": len(postrun_blockers),
        "postrun_promotion_blockers": postrun_blockers,
        "runtime_binding_evidence_blocker_count": len(
            runtime_binding_evidence_blockers
        ),
        "runtime_binding_evidence_blockers": runtime_binding_evidence_blockers,
        "runtime_binding_evidence_blockers_block_launch": False,
        "postrun_validation_commands": postrun_commands,
        "postrun_validation_command_count": len(postrun_commands),
    }


def validation_errors(
    plan: dict[str, Any],
    scaffold: dict[str, Any],
    clearance: dict[str, Any],
    controller: dict[str, Any],
    handoff: dict[str, Any],
    resource_guard: dict[str, Any],
    postrun: dict[str, Any],
    cases: list[dict[str, Any]],
) -> list[str]:
    errors: list[str] = []
    contract = scaffold.get("final_paper_post_clearance_dispatch_contract", {})
    postrun_blockers = set(handoff.get("current_postrun_promotion_blockers", []))
    if plan.get("status") != EXPECTED_PLAN_STATUS:
        errors.append("final_run_execution_plan_not_ready")
    if plan.get("launch_allowed") is not False:
        errors.append("final_run_execution_plan_launch_allowed")
    if plan.get("prelaunch_blockers_block_launch") is not True:
        errors.append("final_run_execution_plan_prelaunch_gate_not_blocking")
    if plan.get("postrun_promotion_blockers_block_launch") is not False:
        errors.append("postrun_promotion_blockers_block_launch")
    if scaffold.get("status") != EXPECTED_SCAFFOLD_STATUS:
        errors.append("execution_scaffold_not_ready")
    if scaffold.get("final_paper_post_clearance_dispatch_contract_ready") is not True:
        errors.append("dispatch_contract_not_ready_in_scaffold")
    if scaffold.get("final_paper_post_clearance_dispatch_target") != DISPATCH_TARGET_SYMBOL:
        errors.append("dispatch_target_symbol_missing_in_scaffold")
    if scaffold.get("final_paper_post_clearance_dispatch_target_symbol_present") is not True:
        errors.append("dispatch_target_symbol_not_present_in_scaffold")
    if scaffold.get("final_paper_post_clearance_dispatch_target_callable_now") is not False:
        errors.append("dispatch_target_callable_now_in_scaffold")
    if (
        scaffold.get("final_paper_post_clearance_dispatch_entrypoint_guard_ready")
        is not True
    ):
        errors.append("dispatch_entrypoint_guard_not_ready_in_scaffold")
    if (
        scaffold.get("final_paper_post_clearance_dispatch_entrypoint_launch_callable_now")
        is not False
    ):
        errors.append("dispatch_entrypoint_launch_callable_now_in_scaffold")
    if (
        scaffold.get(
            "final_paper_post_clearance_dispatch_entrypoint_refuses_without_prelaunch_clearance"
        )
        is not True
    ):
        errors.append("dispatch_entrypoint_refusal_guard_missing_in_scaffold")
    if scaffold.get("final_paper_post_clearance_dispatch_attempted") is not False:
        errors.append("dispatch_attempted_in_scaffold")
    adapter_contracts = scaffold.get("final_bound_surface_adapter_contracts", [])
    if int_value(scaffold.get("final_bound_surface_adapter_contract_count"), -1) != 6:
        errors.append("scaffold_adapter_contract_count_not_6")
    if int_value(scaffold.get("final_bound_surface_adapter_contract_ready_count"), -1) != 6:
        errors.append("scaffold_adapter_contract_ready_count_not_6")
    if int_value(scaffold.get("final_bound_surface_adapter_callable_now_count"), -1) != 0:
        errors.append("scaffold_adapter_contract_callable_now_count_not_0")
    if len(adapter_contracts) != 6:
        errors.append("scaffold_adapter_contract_list_count_not_6")
    if any(
        adapter.get("adapter_contract_ready") is not True
        for adapter in adapter_contracts
    ):
        errors.append("scaffold_adapter_contract_not_ready")
    if any(adapter.get("adapter_callable_now") is not False for adapter in adapter_contracts):
        errors.append("scaffold_adapter_contract_callable_now")
    if any(adapter.get("contract_is_execution") is not False for adapter in adapter_contracts):
        errors.append("scaffold_adapter_contract_claims_execution")
    if any(adapter.get("contract_attempts_execution") is not False for adapter in adapter_contracts):
        errors.append("scaffold_adapter_contract_attempts_execution")
    if scaffold.get("final_bound_adapter_contract_smoke_ready") is not True:
        errors.append("adapter_contract_smoke_not_ready")
    if (
        scaffold.get("final_bound_adapter_contract_smoke_status")
        != "final_driver_adapter_contract_smoke_ready_not_final_bound"
    ):
        errors.append("adapter_contract_smoke_status_unexpected")
    if int_value(
        scaffold.get("final_bound_adapter_contract_smoke_function_invoked_count"),
        -1,
    ) != 6:
        errors.append("adapter_contract_smoke_invoked_count_not_6")
    if int_value(
        scaffold.get("final_bound_adapter_contract_smoke_ready_count"), -1
    ) != 6:
        errors.append("adapter_contract_smoke_ready_count_not_6")
    if int_value(
        scaffold.get("final_bound_adapter_contract_smoke_callable_now_count"), -1
    ) != 0:
        errors.append("adapter_contract_smoke_callable_now_count_not_0")
    if int_value(
        scaffold.get("final_bound_adapter_contract_smoke_attempts_execution_count"),
        -1,
    ) != 0:
        errors.append("adapter_contract_smoke_attempts_execution_count_not_0")
    if contract.get("target_symbol") != DISPATCH_TARGET_SYMBOL:
        errors.append("dispatch_contract_target_symbol_unexpected")
    if contract.get("target_symbol_present") is not True:
        errors.append("dispatch_contract_target_symbol_not_present")
    if contract.get("target_callable_now") is not False:
        errors.append("dispatch_contract_target_callable_now")
    if contract.get("guarded_entrypoint_symbol") != DISPATCH_TARGET_SYMBOL:
        errors.append("dispatch_contract_guarded_entrypoint_symbol_unexpected")
    if contract.get("guarded_entrypoint_guard_ready") is not True:
        errors.append("dispatch_contract_guard_not_ready")
    if contract.get("guarded_entrypoint_launch_callable_now") is not False:
        errors.append("dispatch_contract_guard_launch_callable_now")
    if contract.get("guarded_entrypoint_refuses_without_prelaunch_clearance") is not True:
        errors.append("dispatch_contract_guard_refusal_missing")
    if contract.get("current_status") != DISPATCH_TARGET_CURRENT_STATUS:
        errors.append("dispatch_contract_current_status_unexpected")
    if contract.get("contract_is_execution") is not False:
        errors.append("dispatch_contract_claims_execution")
    if contract.get("contract_attempts_execution") is not False:
        errors.append("dispatch_contract_attempts_execution")
    if contract.get("requires_final_solver_provenance_before_dispatch") is not False:
        errors.append("dispatch_contract_requires_prerun_provenance")
    if contract.get("requires_manifest_promotion_before_dispatch") is not False:
        errors.append("dispatch_contract_requires_prerun_manifest_promotion")
    if contract.get("postrun_promotion_blockers_block_dispatch") is not False:
        errors.append("dispatch_contract_postrun_blockers_block_dispatch")
    if clearance.get("status") != EXPECTED_CLEARANCE_REHEARSAL_STATUS:
        errors.append("prelaunch_clearance_rehearsal_not_ready")
    if clearance.get("current_prelaunch_clearance_granted") is not False:
        errors.append("prelaunch_clearance_rehearsal_claims_clearance")
    if controller.get("status") != EXPECTED_CONTROLLER_STATUS:
        errors.append("final_scan_launch_controller_not_ready")
    if controller.get("launch_allowed") is not False:
        errors.append("final_scan_launch_controller_launch_allowed")
    if handoff.get("status") != EXPECTED_HANDOFF_STATUS:
        errors.append("final_launch_handoff_not_ready")
    if handoff.get("launch_allowed") is not False:
        errors.append("final_launch_handoff_launch_allowed")
    if resource_guard.get("status") != EXPECTED_RESOURCE_GUARD_STATUS:
        errors.append("resource_admission_guard_not_refused_no_token")
    if resource_guard.get("resource_admission_allowed") is not False:
        errors.append("resource_admission_guard_allows_launch")
    if resource_guard.get("approval_token_present") is not False:
        errors.append("resource_approval_token_present")
    if postrun.get("status") != EXPECTED_POSTRUN_STATUS:
        errors.append("final_postrun_validation_controller_not_ready")
    if postrun.get("postrun_validation_allowed_now") is not False:
        errors.append("postrun_validation_allowed_before_final_runs")
    if postrun_blockers != REQUIRED_POSTRUN_BLOCKERS:
        errors.append("handoff_postrun_blockers_unexpected")
    if len(cases) != 9:
        errors.append("dispatch_preflight_case_count_not_9")
    if any(case.get("current_dispatch_allowed") is not False for case in cases):
        errors.append("dispatch_preflight_case_dispatch_allowed_now")
    if any(case.get("launch_allowed") is not False for case in cases):
        errors.append("dispatch_preflight_case_launch_allowed")
    if any(case.get("would_start_warpx") is not False for case in cases):
        errors.append("dispatch_preflight_case_would_start_warpx")
    if any(
        case.get("would_allocate_simulation_arrays") is not False
        for case in cases
    ):
        errors.append("dispatch_preflight_case_would_allocate_arrays")
    if any(
        case.get("would_write_final_solver_provenance") is not False
        for case in cases
    ):
        errors.append("dispatch_preflight_case_would_write_provenance")
    if any(case.get("would_promote_manifest") is not False for case in cases):
        errors.append("dispatch_preflight_case_would_promote_manifest")
    if any(case.get("final_run_validated") is not False for case in cases):
        errors.append("dispatch_preflight_case_final_run_validated")
    if any(
        case.get("postrun_promotion_blockers_block_dispatch") is not False
        for case in cases
    ):
        errors.append("dispatch_preflight_case_postrun_blockers_block_dispatch")
    if any(
        case.get("requires_final_solver_provenance_before_dispatch") is not False
        for case in cases
    ):
        errors.append("dispatch_preflight_case_requires_prerun_provenance")
    if any(
        case.get("requires_manifest_promotion_before_dispatch") is not False
        for case in cases
    ):
        errors.append("dispatch_preflight_case_requires_prerun_manifest")
    if any(
        case.get("current_command_status")
        != "guard_refuses_prerequisites_missing_expected"
        for case in cases
    ):
        errors.append("dispatch_preflight_case_command_status_unexpected")
    if any(int_value(case.get("prelaunch_blocker_count"), -1) != 2 for case in cases):
        errors.append("dispatch_preflight_case_prelaunch_blocker_count_unexpected")
    if any(
        set(case.get("postrun_promotion_blockers", [])) != REQUIRED_POSTRUN_BLOCKERS
        for case in cases
    ):
        errors.append("dispatch_preflight_case_postrun_blockers_unexpected")
    return errors


def build_payload(args: argparse.Namespace) -> dict[str, Any]:
    plan = load_json(args.final_run_execution_plan)
    scaffold = load_json(args.execution_scaffold)
    clearance = load_json(args.prelaunch_clearance_rehearsal)
    controller = load_json(args.launch_controller)
    handoff = load_json(args.launch_handoff)
    resource_guard = load_json(args.resource_admission_guard)
    postrun = load_json(args.postrun_validation_controller)
    controller_by_case = by_case(controller)
    handoff_by_case = by_case(handoff)
    commands = postrun_command_list(postrun)
    cases = [
        build_case(
            plan_case,
            controller_by_case.get(str(plan_case.get("case_id")), {}),
            handoff_by_case.get(str(plan_case.get("case_id")), {}),
            commands,
        )
        for plan_case in plan.get("cases", [])
    ]
    errors = validation_errors(
        plan, scaffold, clearance, controller, handoff, resource_guard, postrun, cases
    )
    ready = not errors and len(cases) == 9
    prelaunch_blockers = list(handoff.get("current_prelaunch_blockers", []))
    postrun_blockers = list(handoff.get("current_postrun_promotion_blockers", []))
    runtime_binding_evidence_blockers = sorted(
        {
            blocker
            for case in cases
            for blocker in case.get("runtime_binding_evidence_blockers", [])
        }
    )
    adapter_contracts = list(scaffold.get("final_bound_surface_adapter_contracts", []))
    return {
        "description": "Non-executing dispatch preflight for eventual Gourbin 2024 final paper runs.",
        "generated_by": "scripts/generate_gourbin_final_dispatch_preflight.py",
        "status": READY_STATUS if ready else FAILED_STATUS,
        "scope": SCOPE,
        "final_run_execution_plan_path": workspace_path(args.final_run_execution_plan),
        "execution_scaffold_path": workspace_path(args.execution_scaffold),
        "prelaunch_clearance_rehearsal_path": workspace_path(
            args.prelaunch_clearance_rehearsal
        ),
        "launch_controller_path": workspace_path(args.launch_controller),
        "launch_handoff_path": workspace_path(args.launch_handoff),
        "resource_admission_guard_path": workspace_path(args.resource_admission_guard),
        "postrun_validation_controller_path": workspace_path(
            args.postrun_validation_controller
        ),
        "case_count": len(cases),
        "validation_error_count": len(errors),
        "validation_errors": errors,
        "preflight_ready": ready,
        "dispatch_contract_is_execution": False,
        "dispatch_contract_attempts_execution": False,
        "execute_requested": False,
        "execution_attempted": False,
        "execution_refused": True,
        "expected_exit_code_if_execute_requested": 2,
        "dispatch_target_symbol": DISPATCH_TARGET_SYMBOL,
        "dispatch_target_symbol_present": True,
        "dispatch_target_current_status": DISPATCH_TARGET_CURRENT_STATUS,
        "dispatch_target_callable_now": False,
        "dispatch_entrypoint_guard_ready": True,
        "dispatch_entrypoint_launch_callable_now": False,
        "dispatch_entrypoint_refuses_without_prelaunch_clearance": True,
        "dispatch_entrypoint_would_start_warpx": False,
        "dispatch_entrypoint_would_allocate_simulation_arrays": False,
        "dispatch_entrypoint_would_write_final_solver_provenance": False,
        "dispatch_entrypoint_would_promote_manifest": False,
        "current_dispatch_allowed": False,
        "current_launch_allowed": False,
        "launch_allowed": False,
        "post_clearance_dispatch_contract_ready": ready,
        "final_bound_surface_adapter_contract_count": len(adapter_contracts),
        "final_bound_surface_adapter_contract_ready_count": len(
            [
                item
                for item in adapter_contracts
                if item.get("adapter_contract_ready") is True
            ]
        ),
        "final_bound_surface_adapter_callable_now_count": len(
            [
                item
                for item in adapter_contracts
                if item.get("adapter_callable_now") is True
            ]
        ),
        "final_bound_surface_adapter_symbols": [
            str(item.get("adapter_symbol", "")) for item in adapter_contracts
        ],
        "final_bound_adapter_contract_smoke_ready": scaffold.get(
            "final_bound_adapter_contract_smoke_ready", "missing"
        ),
        "final_bound_adapter_contract_smoke_status": scaffold.get(
            "final_bound_adapter_contract_smoke_status", "missing"
        ),
        "final_bound_adapter_contract_smoke_function_invoked_count": (
            scaffold.get(
                "final_bound_adapter_contract_smoke_function_invoked_count",
                "missing",
            )
        ),
        "final_bound_adapter_contract_smoke_ready_count": scaffold.get(
            "final_bound_adapter_contract_smoke_ready_count", "missing"
        ),
        "final_bound_adapter_contract_smoke_callable_now_count": scaffold.get(
            "final_bound_adapter_contract_smoke_callable_now_count", "missing"
        ),
        "post_clearance_dispatch_expected_once_gates_clear": True,
        "current_prelaunch_blockers_block_dispatch": bool(prelaunch_blockers),
        "postrun_promotion_blockers_block_dispatch": False,
        "requires_prelaunch_clearance_before_dispatch": True,
        "requires_resource_admission_before_dispatch": True,
        "requires_final_particle_grid_bound_before_dispatch": False,
        "requires_all_final_solver_surfaces_bound_before_dispatch": False,
        "requires_final_binding_evidence_after_dispatch": True,
        "requires_final_solver_provenance_before_dispatch": False,
        "requires_manifest_promotion_before_dispatch": False,
        "requires_final_solver_provenance_after_dispatch": True,
        "resource_admission_guard_status": resource_guard.get("status", "missing"),
        "resource_admission_allowed": False,
        "approval_token_present": False,
        "prelaunch_clearance_granted": False,
        "current_prelaunch_clearance_granted": False,
        "final_particle_grid_bound": plan.get("final_particle_grid_bound", "missing"),
        "would_start_warpx": False,
        "would_allocate_simulation_arrays": False,
        "would_write_final_solver_provenance": False,
        "would_promote_manifest": False,
        "final_run_validated": False,
        "controller_status": controller.get("status", "missing"),
        "handoff_status": handoff.get("status", "missing"),
        "postrun_validation_controller_status": postrun.get("status", "missing"),
        "current_prelaunch_blocker_count": len(prelaunch_blockers),
        "current_prelaunch_blockers": prelaunch_blockers,
        "current_postrun_promotion_blocker_count": len(postrun_blockers),
        "current_postrun_promotion_blockers": postrun_blockers,
        "current_runtime_binding_evidence_blocker_count": len(
            runtime_binding_evidence_blockers
        ),
        "current_runtime_binding_evidence_blockers": (
            runtime_binding_evidence_blockers
        ),
        "runtime_binding_evidence_blockers_block_dispatch": False,
        "postrun_validation_command_count": len(commands),
        "postrun_validation_commands": commands,
        "required_state_before_dispatch": {
            "prelaunch_clearance": "granted by regenerated prelaunch audit/controller",
            "resource_admission": "explicit approval token present and admitted",
            "adapter_contracts": "final-bound adapter contracts ready to be exercised",
            "runtime_binding_capture": "dispatch path ready to write final binding evidence from a real run",
            "dispatch_target": (
                "implemented native/PyWarpX bound-run path named "
                f"{DISPATCH_TARGET_SYMBOL}"
            ),
            "final_binding_evidence": "not required before dispatch; validated after real run",
            "postrun_provenance": "not required before dispatch; produced by real run",
            "manifest_promotion": "not required before dispatch; audited after validation",
        },
        "cases": cases,
    }


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "case_id",
        "serial_order",
        "status",
        "planned_run_dir",
        "input_deck_path",
        "seed_schedule_path",
        "final_solver_provenance_path",
        "guarded_final_paper_execute_command",
        "expected_future_dispatch_target",
        "dispatch_target_symbol_present",
        "dispatch_target_current_status",
        "dispatch_entrypoint_guard_ready",
        "dispatch_entrypoint_launch_callable_now",
        "current_dispatch_allowed",
        "post_clearance_dispatch_expected_once_gates_clear",
        "prelaunch_blocker_count",
        "prelaunch_blockers",
        "postrun_promotion_blocker_count",
        "postrun_promotion_blockers",
        "runtime_binding_evidence_blocker_count",
        "runtime_binding_evidence_blockers",
        "postrun_validation_command_count",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            flat = {name: row.get(name, "") for name in fieldnames}
            flat["prelaunch_blockers"] = ";".join(
                row.get("prelaunch_blockers", [])
            )
            flat["postrun_promotion_blockers"] = ";".join(
                row.get("postrun_promotion_blockers", [])
            )
            flat["runtime_binding_evidence_blockers"] = ";".join(
                row.get("runtime_binding_evidence_blockers", [])
            )
            writer.writerow(flat)


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Final Dispatch Preflight",
        "",
        "Generated by `scripts/generate_gourbin_final_dispatch_preflight.py`.",
        "",
        "This is a dispatch contract/preflight artifact, not clearance or",
        "execution. It does not start WarpX, allocate final arrays, write",
        "final-solver provenance, or promote manifests.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Scope: `{payload['scope']}`.",
        f"- Case count: `{payload['case_count']}`.",
        f"- Validation errors: `{payload['validation_error_count']}`.",
        f"- Preflight ready: `{payload['preflight_ready']}`.",
        f"- Dispatch target: `{payload['dispatch_target_symbol']}`.",
        f"- Dispatch target symbol present: `{payload['dispatch_target_symbol_present']}`.",
        f"- Dispatch target callable now: `{payload['dispatch_target_callable_now']}`.",
        f"- Dispatch entrypoint guard ready: `{payload['dispatch_entrypoint_guard_ready']}`.",
        f"- Dispatch entrypoint launch callable now: `{payload['dispatch_entrypoint_launch_callable_now']}`.",
        f"- Current dispatch allowed: `{payload['current_dispatch_allowed']}`.",
        f"- Post-clearance dispatch contract ready: `{payload['post_clearance_dispatch_contract_ready']}`.",
        f"- Surface adapter contracts ready: `{payload['final_bound_surface_adapter_contract_ready_count']}`.",
        f"- Surface adapter contracts callable now: `{payload['final_bound_surface_adapter_callable_now_count']}`.",
        f"- Post-run blockers block dispatch: `{payload['postrun_promotion_blockers_block_dispatch']}`.",
        f"- Current prelaunch blockers: `{payload['current_prelaunch_blocker_count']}`.",
        f"- Current post-run promotion blockers: `{payload['current_postrun_promotion_blocker_count']}`.",
        f"- Runtime binding evidence blockers: `{payload['current_runtime_binding_evidence_blocker_count']}`.",
        "",
        "## Required State Before Dispatch",
        "",
    ]
    for key, value in payload["required_state_before_dispatch"].items():
        lines.append(f"- `{key}`: {value}")
    lines.extend(
        [
            "",
            "## Cases",
            "",
            "| Order | Case | Command Status | Dispatch Target | Prelaunch Blockers | Post-Run Blockers |",
            "| ---: | --- | --- | --- | ---: | ---: |",
        ]
    )
    for case in payload["cases"]:
        lines.append(
            f"| `{case['serial_order']}` | `{case['case_id']}` | "
            f"`{case['current_command_status']}` | "
            f"`{case['expected_future_dispatch_target']}` | "
            f"`{case['prelaunch_blocker_count']}` | "
            f"`{case['postrun_promotion_blocker_count']}` |"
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
        "--execution-scaffold",
        type=Path,
        default=DEFAULT_EXECUTION_SCAFFOLD,
    )
    parser.add_argument(
        "--prelaunch-clearance-rehearsal",
        type=Path,
        default=DEFAULT_PRELAUNCH_CLEARANCE_REHEARSAL,
    )
    parser.add_argument(
        "--launch-controller",
        type=Path,
        default=DEFAULT_LAUNCH_CONTROLLER,
    )
    parser.add_argument("--launch-handoff", type=Path, default=DEFAULT_LAUNCH_HANDOFF)
    parser.add_argument(
        "--resource-admission-guard",
        type=Path,
        default=DEFAULT_RESOURCE_ADMISSION_GUARD,
    )
    parser.add_argument(
        "--postrun-validation-controller",
        type=Path,
        default=DEFAULT_POSTRUN_VALIDATION_CONTROLLER,
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    payload = build_payload(args)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    json_path = args.output_dir / "final_dispatch_preflight.json"
    csv_path = args.output_dir / "final_dispatch_preflight.csv"
    md_path = args.output_dir / "final_dispatch_preflight.md"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_csv(csv_path, payload["cases"])
    write_markdown(md_path, payload)
    print(
        "Wrote final dispatch preflight; "
        f"status={payload['status']} cases={payload['case_count']} "
        f"dispatch_allowed={payload['current_dispatch_allowed']}"
    )
    if payload["status"] == FAILED_STATUS:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
