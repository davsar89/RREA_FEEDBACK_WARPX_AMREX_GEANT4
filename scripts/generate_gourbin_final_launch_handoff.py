"""Generate a non-executing launch handoff for Gourbin final paper runs.

This artifact is a concrete command handoff, not clearance. It copies the
guarded serial commands, frozen inputs, output paths, resource gate, and
post-run validation sequence into one machine-readable runbook while preserving
the current refusal state. It does not approve resources, launch WarpX,
allocate simulation arrays, write final solver provenance, or promote manifests.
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
DEFAULT_PRELAUNCH_CLEARANCE_REHEARSAL = (
    ROOT / "runs_gourbin_2024" / "final_prelaunch_clearance_rehearsal.json"
)
DEFAULT_LAUNCH_CONTROLLER = (
    ROOT / "runs_gourbin_2024" / "final_scan_launch_controller.json"
)
DEFAULT_RESOURCE_ADMISSION_GUARD = (
    ROOT / "runs_gourbin_2024" / "final_resource_admission_guard.json"
)
DEFAULT_POSTRUN_VALIDATION_CONTROLLER = (
    ROOT / "runs_gourbin_2024" / "final_postrun_validation_controller.json"
)
DEFAULT_OUTPUT_DIR = ROOT / "runs_gourbin_2024"

READY_STATUS = "final_launch_handoff_ready_refused_prelaunch_blocked_not_final_runs"
FAILED_STATUS = "final_launch_handoff_failed"
SCOPE = "launch_handoff_only_not_clearance_not_execution_not_final_promotion"
EXPECTED_PLAN_STATUS = "final_run_execution_plan_ready_not_executed"
EXPECTED_CLEARANCE_REHEARSAL_STATUS = (
    "final_prelaunch_clearance_rehearsal_ready_not_clearance_not_final_runs"
)
EXPECTED_CONTROLLER_STATUS = "final_scan_launch_controller_ready_refused_prelaunch_blocked"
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
REQUIRED_PRELAUNCH_BLOCKER_COUNT = 2
REQUIRED_POSTRUN_BLOCKER_COUNT = 2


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


def build_case(
    plan_case: dict[str, Any],
    controller_case: dict[str, Any],
    postrun_steps: list[dict[str, Any]],
) -> dict[str, Any]:
    case_id = str(plan_case.get("case_id") or controller_case.get("case_id"))
    prelaunch_blockers = list(
        controller_case.get("prelaunch_blockers")
        or plan_case.get("prelaunch_blockers", [])
    )
    postrun_blockers = list(
        controller_case.get("postrun_promotion_blockers")
        or plan_case.get("postrun_promotion_blockers", [])
    )
    runtime_binding_evidence_blockers = list(
        controller_case.get("runtime_binding_evidence_blockers")
        or plan_case.get("runtime_binding_evidence_blockers", [])
    )
    command = (
        controller_case.get("serial_execute_command")
        or plan_case.get("guarded_final_paper_execute_command", "")
    )
    after_run_commands = [
        str(step.get("command", ""))
        for step in sorted(
            postrun_steps,
            key=lambda item: int_value(item.get("serial_order"), 10_000),
        )
        if step.get("command")
    ]
    if not after_run_commands:
        after_run_commands = list(plan_case.get("required_after_real_run_commands", []))
    return {
        "case_id": case_id,
        "status": "final_launch_handoff_case_ready_refused_not_executed",
        "serial_order": controller_case.get("serial_order"),
        "planned_run_dir": controller_case.get(
            "planned_run_dir", plan_case.get("planned_run_dir", "")
        ),
        "input_deck_path": controller_case.get(
            "input_deck_path", plan_case.get("input_deck_path", "")
        ),
        "seed_schedule_path": controller_case.get(
            "seed_schedule_path", plan_case.get("seed_schedule_path", "")
        ),
        "final_solver_provenance_path": controller_case.get(
            "final_solver_provenance_path",
            plan_case.get("final_solver_provenance_path", ""),
        ),
        "guarded_final_paper_execute_command": command,
        "current_command_status": controller_case.get(
            "current_command_status",
            plan_case.get("guarded_final_paper_execute_current_status", "missing"),
        ),
        "launch_allowed": False,
        "prelaunch_clearance_granted": False,
        "resource_admission_allowed": False,
        "approval_token_present": False,
        "would_start_warpx": False,
        "would_allocate_simulation_arrays": False,
        "would_write_final_solver_provenance": False,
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
        "postrun_validation_commands": after_run_commands,
        "postrun_validation_command_count": len(after_run_commands),
        "approval_token_requirement": (
            "A separate explicit resource approval token must be admitted by "
            "final_resource_admission_guard before this command may run."
        ),
    }


def validation_errors(
    plan: dict[str, Any],
    clearance: dict[str, Any],
    controller: dict[str, Any],
    resource_guard: dict[str, Any],
    postrun: dict[str, Any],
    cases: list[dict[str, Any]],
) -> list[str]:
    errors: list[str] = []
    if plan.get("status") != EXPECTED_PLAN_STATUS:
        errors.append("final_run_execution_plan_not_ready")
    if plan.get("launch_allowed") is not False:
        errors.append("final_run_execution_plan_launch_allowed")
    if clearance.get("status") != EXPECTED_CLEARANCE_REHEARSAL_STATUS:
        errors.append("prelaunch_clearance_rehearsal_not_ready")
    if clearance.get("current_prelaunch_clearance_granted") is not False:
        errors.append("prelaunch_clearance_rehearsal_claims_clearance")
    if clearance.get("current_launch_allowed") is not False:
        errors.append("prelaunch_clearance_rehearsal_launch_allowed")
    if clearance.get("rehearsal_attempts_execution") is not False:
        errors.append("prelaunch_clearance_rehearsal_attempts_execution")
    if controller.get("status") != EXPECTED_CONTROLLER_STATUS:
        errors.append("final_scan_launch_controller_not_ready")
    if controller.get("controller_ready") is not True:
        errors.append("final_scan_launch_controller_not_controller_ready")
    if controller.get("launch_allowed") is not False:
        errors.append("final_scan_launch_controller_launch_allowed")
    if controller.get("execution_attempted") is not False:
        errors.append("final_scan_launch_controller_execution_attempted")
    if controller.get("would_start_warpx") is not False:
        errors.append("final_scan_launch_controller_would_start_warpx")
    if int_value(controller.get("max_concurrent_cases"), -1) != 1:
        errors.append("final_scan_launch_controller_not_serial")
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
    if postrun.get("execution_attempted") is not False:
        errors.append("postrun_validation_controller_execution_attempted")
    if int_value(postrun.get("pipeline_step_count"), -1) != 8:
        errors.append("postrun_pipeline_step_count_not_8")
    if len(cases) != 9:
        errors.append("final_launch_handoff_case_count_not_9")
    if any(case.get("launch_allowed") is not False for case in cases):
        errors.append("handoff_case_launch_allowed")
    if any(case.get("would_start_warpx") is not False for case in cases):
        errors.append("handoff_case_would_start_warpx")
    if any(
        case.get("would_allocate_simulation_arrays") is not False for case in cases
    ):
        errors.append("handoff_case_would_allocate_arrays")
    if any(
        case.get("would_write_final_solver_provenance") is not False
        for case in cases
    ):
        errors.append("handoff_case_would_write_provenance")
    if any(case.get("final_run_validated") is not False for case in cases):
        errors.append("handoff_case_final_run_validated")
    if any(
        case.get("current_command_status")
        != "guard_refuses_prerequisites_missing_expected"
        for case in cases
    ):
        errors.append("handoff_case_command_status_unexpected")
    if any(
        case.get("prelaunch_blocker_count") != REQUIRED_PRELAUNCH_BLOCKER_COUNT
        for case in cases
    ):
        errors.append("handoff_case_prelaunch_blocker_count_unexpected")
    if any(
        set(case.get("postrun_promotion_blockers", [])) != REQUIRED_POSTRUN_BLOCKERS
        for case in cases
    ):
        errors.append("handoff_case_postrun_blockers_unexpected")
    return errors


def build_payload(args: argparse.Namespace) -> dict[str, Any]:
    plan = load_json(args.final_run_execution_plan)
    clearance = load_json(args.prelaunch_clearance_rehearsal)
    controller = load_json(args.launch_controller)
    resource_guard = load_json(args.resource_admission_guard)
    postrun = load_json(args.postrun_validation_controller)
    controller_by_case = by_case(controller)
    postrun_steps = list(postrun.get("pipeline_steps", []))
    cases = [
        build_case(
            plan_case,
            controller_by_case.get(str(plan_case.get("case_id")), {}),
            postrun_steps,
        )
        for plan_case in plan.get("cases", [])
    ]
    errors = validation_errors(
        plan, clearance, controller, resource_guard, postrun, cases
    )
    ready = not errors and len(cases) == 9
    current_prelaunch_blockers = list(controller.get("current_prelaunch_blockers", []))
    current_postrun_blockers = list(
        controller.get("current_postrun_promotion_blockers", [])
    )
    return {
        "description": "Concrete non-executing handoff for the eventual serial Gourbin 2024 final paper launch.",
        "generated_by": "scripts/generate_gourbin_final_launch_handoff.py",
        "status": READY_STATUS if ready else FAILED_STATUS,
        "scope": SCOPE,
        "final_run_execution_plan_path": workspace_path(args.final_run_execution_plan),
        "prelaunch_clearance_rehearsal_path": workspace_path(
            args.prelaunch_clearance_rehearsal
        ),
        "launch_controller_path": workspace_path(args.launch_controller),
        "resource_admission_guard_path": workspace_path(args.resource_admission_guard),
        "postrun_validation_controller_path": workspace_path(
            args.postrun_validation_controller
        ),
        "case_count": len(cases),
        "validation_error_count": len(errors),
        "validation_errors": errors,
        "handoff_ready": ready,
        "handoff_is_prelaunch_clearance": False,
        "handoff_attempts_execution": False,
        "execute_requested": False,
        "execution_attempted": False,
        "execution_refused": True,
        "launch_allowed": False,
        "current_launch_allowed": False,
        "prelaunch_clearance_granted": False,
        "current_prelaunch_clearance_granted": False,
        "resource_approval_granted": False,
        "explicit_resource_budget_approved": False,
        "resource_admission_guard_status": resource_guard.get("status", "missing"),
        "resource_admission_allowed": False,
        "approval_token_present": False,
        "would_start_warpx": False,
        "would_allocate_simulation_arrays": False,
        "would_write_final_solver_provenance": False,
        "would_promote_manifest": False,
        "final_run_validated": False,
        "final_particle_grid_bound": plan.get("final_particle_grid_bound", "missing"),
        "controller_status": controller.get("status", "missing"),
        "controller_ready": controller.get("controller_ready") is True,
        "prelaunch_clearance_rehearsal_status": clearance.get("status", "missing"),
        "postrun_validation_controller_status": postrun.get("status", "missing"),
        "serial_execution_required": True,
        "max_concurrent_cases": controller.get("max_concurrent_cases", "missing"),
        "current_launch_blocker_count": len(
            controller.get("current_launch_blockers", [])
        ),
        "current_launch_blockers": controller.get("current_launch_blockers", []),
        "current_prelaunch_blocker_count": len(current_prelaunch_blockers),
        "current_prelaunch_blockers": current_prelaunch_blockers,
        "current_postrun_promotion_blocker_count": len(current_postrun_blockers),
        "current_postrun_promotion_blockers": current_postrun_blockers,
        "blocker_phase_counts": controller.get(
            "blocker_phase_counts",
            {
                "prelaunch": len(current_prelaunch_blockers),
                "postrun_promotion": len(current_postrun_blockers),
            },
        ),
        "postrun_validation_command_count": len(postrun_steps),
        "postrun_validation_commands": [
            {
                "serial_order": step.get("serial_order"),
                "step_id": step.get("step_id"),
                "command": step.get("command"),
                "execution_allowed_now": False,
                "required_before_promotion": step.get("required_before_promotion"),
            }
            for step in postrun_steps
        ],
        "required_state_before_first_command": {
            "prelaunch_clearance": "granted by regenerated prelaunch audit and controller",
            "resource_admission": "explicit approval token present and admitted",
            "adapter_contracts": "final-bound adapter contracts ready to be exercised",
            "runtime_binding_capture": "dispatch path ready to write final binding evidence from a real run",
            "execute_guard": "final_paper_run guard no longer refuses prerequisites",
            "postrun_binding_evidence": "validated after the real final run, before promotion",
        },
        "approval_token_requirement": (
            "This handoff is not an approval token. A separate explicit resource "
            "approval token must be generated and admitted before launch."
        ),
        "postrun_promotion_must_wait_for_final_solver_provenance": True,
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
        "current_command_status",
        "launch_allowed",
        "prelaunch_blocker_count",
        "prelaunch_blockers",
        "postrun_promotion_blocker_count",
        "postrun_promotion_blockers",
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
            writer.writerow(flat)


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Final Launch Handoff",
        "",
        "Generated by `scripts/generate_gourbin_final_launch_handoff.py`.",
        "",
        "This is a concrete command handoff, not launch clearance. It does not",
        "approve resources, launch WarpX, allocate simulation arrays, write final",
        "solver provenance, or promote manifests.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Scope: `{payload['scope']}`.",
        f"- Case count: `{payload['case_count']}`.",
        f"- Validation errors: `{payload['validation_error_count']}`.",
        f"- Handoff ready: `{payload['handoff_ready']}`.",
        f"- Launch allowed: `{payload['launch_allowed']}`.",
        f"- Prelaunch clearance granted: `{payload['prelaunch_clearance_granted']}`.",
        f"- Resource admission allowed: `{payload['resource_admission_allowed']}`.",
        f"- Current prelaunch blockers: `{payload['current_prelaunch_blocker_count']}`.",
        f"- Current post-run promotion blockers: `{payload['current_postrun_promotion_blocker_count']}`.",
        "",
        "## Cases",
        "",
        "| Order | Case | Command Status | Prelaunch Blockers | Post-Run Blockers |",
        "| ---: | --- | --- | ---: | ---: |",
    ]
    for case in payload["cases"]:
        lines.append(
            f"| `{case['serial_order']}` | `{case['case_id']}` | "
            f"`{case['current_command_status']}` | "
            f"`{case['prelaunch_blocker_count']}` | "
            f"`{case['postrun_promotion_blocker_count']}` |"
        )
    lines.extend(["", "## Post-Run Validation Sequence", ""])
    for step in payload["postrun_validation_commands"]:
        lines.append(
            f"{step['serial_order']}. `{step['step_id']}`: `{step['command']}`"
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
        "--prelaunch-clearance-rehearsal",
        type=Path,
        default=DEFAULT_PRELAUNCH_CLEARANCE_REHEARSAL,
    )
    parser.add_argument(
        "--launch-controller",
        type=Path,
        default=DEFAULT_LAUNCH_CONTROLLER,
    )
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
    json_path = args.output_dir / "final_launch_handoff.json"
    csv_path = args.output_dir / "final_launch_handoff.csv"
    md_path = args.output_dir / "final_launch_handoff.md"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_csv(csv_path, payload["cases"])
    write_markdown(md_path, payload)
    print(
        "Wrote final launch handoff; "
        f"status={payload['status']} cases={payload['case_count']} "
        f"launch_allowed={payload['launch_allowed']}"
    )
    if payload["status"] == FAILED_STATUS:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
