"""Generate a non-executing prelaunch-clearance rehearsal for final runs.

This script does not approve resources, bind final solver surfaces, launch
WarpX, write final solver provenance, or promote manifests. It records the
exact state transition that must become true before the serial final-run
controller may start real paper runs, while keeping post-run promotion blockers
separate from launch blockers.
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
DEFAULT_FINAL_PRELAUNCH_AUDIT = (
    ROOT / "runs_gourbin_2024" / "final_prelaunch_audit.json"
)
DEFAULT_FINAL_BINDING_READINESS = (
    ROOT / "runs_gourbin_2024" / "final_binding_readiness.json"
)
DEFAULT_FINAL_BINDING_WORK_ORDER = (
    ROOT / "runs_gourbin_2024" / "final_binding_work_order.json"
)
DEFAULT_RESOURCE_ADMISSION_GUARD = (
    ROOT / "runs_gourbin_2024" / "final_resource_admission_guard.json"
)
DEFAULT_OUTPUT_DIR = ROOT / "runs_gourbin_2024"

READY_STATUS = (
    "final_prelaunch_clearance_rehearsal_ready_not_clearance_not_final_runs"
)
FAILED_STATUS = "final_prelaunch_clearance_rehearsal_failed"
SCOPE = "prelaunch_clearance_rehearsal_only_not_resource_approval_not_final_solver_runs"
PLAN_READY_STATUS = "final_run_execution_plan_ready_not_executed"
PRELAUNCH_BLOCKED_STATUS = "final_prelaunch_audit_blocked_not_final_runs"
BINDING_READY_STATUS = (
    "final_binding_readiness_native_smokes_ready_final_particle_grid_unbound"
)
WORK_ORDER_READY_STATUS = "final_binding_work_order_ready_not_final_bound"
RESOURCE_GUARD_REFUSED_STATUS = (
    "final_resource_admission_guard_ready_refused_no_token_not_final_runs"
)
FINAL_SURFACES = {
    "openpmd_final_diagnostic_writer",
    "warpx_charge_current_deposition_arrays",
    "warpx_paper_grid_field_read_write",
    "warpx_particle_array_injection",
    "warpx_particle_push_state_readback",
}
POSTRUN_PROMOTION_BLOCKERS = {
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
        for item in payload.get("cases", [])
        if item.get("case_id")
    }


def case_record(plan_case: dict[str, Any], audit_case: dict[str, Any]) -> dict[str, Any]:
    prelaunch_blockers = list(
        audit_case.get("prelaunch_blockers") or plan_case.get("prelaunch_blockers", [])
    )
    postrun_blockers = list(
        audit_case.get("postrun_promotion_blockers")
        or plan_case.get("postrun_promotion_blockers", [])
    )
    return {
        "case_id": plan_case.get("case_id", "missing"),
        "status": "prelaunch_clearance_rehearsal_case_ready_not_clearance",
        "current_launch_allowed": False,
        "current_prelaunch_clearance_granted": False,
        "current_final_run_validated": False,
        "current_would_start_warpx": False,
        "current_would_allocate_simulation_arrays": False,
        "current_would_write_final_solver_provenance": False,
        "planned_run_dir": plan_case.get("planned_run_dir", ""),
        "seed_schedule_path": plan_case.get("seed_schedule_path", ""),
        "input_deck_path": plan_case.get("input_deck_path", ""),
        "guarded_final_paper_execute_command": plan_case.get(
            "guarded_final_paper_execute_command", ""
        ),
        "current_prelaunch_blocker_count": len(prelaunch_blockers),
        "current_prelaunch_blockers": prelaunch_blockers,
        "postrun_promotion_blocker_count": len(postrun_blockers),
        "postrun_promotion_blockers": postrun_blockers,
        "postrun_promotion_must_remain_after_launch": True,
        "required_final_surfaces_after_dispatch": sorted(FINAL_SURFACES),
        "required_resource_gate_before_launch": (
            "explicit approval token admitted by final_resource_admission_guard"
        ),
        "required_binding_evidence_after_dispatch": (
            "accepted final binding evidence marks final_particle_grid_bound true "
            "with all five final solver surfaces ready after a real final run"
        ),
        "rehearsal_launch_not_attempted": True,
    }


def validation_errors(
    plan: dict[str, Any],
    audit: dict[str, Any],
    binding: dict[str, Any],
    work_order: dict[str, Any],
    resource_guard: dict[str, Any],
) -> list[str]:
    errors: list[str] = []
    if plan.get("status") != PLAN_READY_STATUS:
        errors.append("final_run_execution_plan_not_ready")
    if plan.get("launch_allowed") is not False:
        errors.append("final_run_execution_plan_launch_allowed")
    if audit.get("status") != PRELAUNCH_BLOCKED_STATUS:
        errors.append("final_prelaunch_audit_not_blocked_expected")
    if audit.get("prelaunch_clearance_granted") is not False:
        errors.append("prelaunch_audit_already_grants_clearance")
    if set(audit.get("current_postrun_promotion_blockers", [])) != POSTRUN_PROMOTION_BLOCKERS:
        errors.append("postrun_promotion_blocker_split_unexpected")
    if int_value(audit.get("current_prelaunch_blocker_count"), -1) != 2:
        errors.append("current_prelaunch_blocker_count_not_2")
    if int_value(audit.get("current_postrun_promotion_blocker_count"), -1) != 2:
        errors.append("current_postrun_promotion_blocker_count_not_2")
    if binding.get("status") != BINDING_READY_STATUS:
        errors.append("final_binding_readiness_status_unexpected")
    if binding.get("final_particle_grid_bound") is not False:
        errors.append("binding_readiness_claims_final_particle_grid_bound")
    if set(binding.get("native_smoke_ready_final_solver_surfaces", [])) != FINAL_SURFACES:
        errors.append("native_smoke_surface_set_incomplete")
    if set(binding.get("ready_final_solver_surfaces", [])):
        errors.append("ready_final_solver_surfaces_should_still_be_empty")
    if set(binding.get("unbound_final_solver_surfaces", [])) != FINAL_SURFACES:
        errors.append("unbound_final_solver_surfaces_not_all_five")
    if work_order.get("status") != WORK_ORDER_READY_STATUS:
        errors.append("final_binding_work_order_not_ready")
    if int_value(work_order.get("task_count"), -1) != 6:
        errors.append("final_binding_work_order_task_count_not_6")
    if resource_guard.get("status") != RESOURCE_GUARD_REFUSED_STATUS:
        errors.append("resource_admission_guard_not_refused_no_token")
    if resource_guard.get("resource_admission_allowed") is not False:
        errors.append("resource_admission_already_allowed")
    if resource_guard.get("approval_token_present") is not False:
        errors.append("resource_approval_token_present")
    return errors


def build_payload(args: argparse.Namespace) -> dict[str, Any]:
    plan = load_json(args.final_run_execution_plan)
    audit = load_json(args.final_prelaunch_audit)
    binding = load_json(args.final_binding_readiness)
    work_order = load_json(args.final_binding_work_order)
    resource_guard = load_json(args.resource_admission_guard)
    errors = validation_errors(plan, audit, binding, work_order, resource_guard)

    audit_by_case = by_case(audit)
    cases = [
        case_record(case, audit_by_case.get(str(case.get("case_id")), {}))
        for case in plan.get("cases", [])
    ]
    if len(cases) != 9:
        errors.append("prelaunch_clearance_rehearsal_case_count_not_9")

    ready = not errors and len(cases) == 9
    current_prelaunch_blockers = list(audit.get("current_prelaunch_blockers", []))
    current_postrun_blockers = list(audit.get("current_postrun_promotion_blockers", []))
    return {
        "description": "RAM-safe rehearsal of the state transition required before Gourbin final paper runs may launch.",
        "generated_by": "scripts/generate_gourbin_final_prelaunch_clearance_rehearsal.py",
        "status": READY_STATUS if ready else FAILED_STATUS,
        "scope": SCOPE,
        "final_run_execution_plan_path": workspace_path(args.final_run_execution_plan),
        "final_prelaunch_audit_path": workspace_path(args.final_prelaunch_audit),
        "final_binding_readiness_path": workspace_path(args.final_binding_readiness),
        "final_binding_work_order_path": workspace_path(args.final_binding_work_order),
        "resource_admission_guard_path": workspace_path(args.resource_admission_guard),
        "case_count": len(cases),
        "validation_error_count": len(errors),
        "validation_errors": errors,
        "current_launch_allowed": False,
        "current_prelaunch_clearance_granted": False,
        "current_resource_admission_allowed": False,
        "current_final_particle_grid_bound": False,
        "current_final_run_validated": False,
        "current_would_start_warpx": False,
        "current_would_allocate_simulation_arrays": False,
        "current_would_write_final_solver_provenance": False,
        "current_would_promote_manifest": False,
        "rehearsal_allocates_simulation_arrays": False,
        "rehearsal_writes_final_solver_provenance": False,
        "rehearsal_promotes_manifest": False,
        "rehearsal_attempts_execution": False,
        "prelaunch_clearance_rehearsed_not_applied": True,
        "current_prelaunch_blocker_count": len(current_prelaunch_blockers),
        "current_prelaunch_blockers": current_prelaunch_blockers,
        "current_postrun_promotion_blocker_count": len(current_postrun_blockers),
        "current_postrun_promotion_blockers": current_postrun_blockers,
        "postrun_promotion_blockers_preserved_for_after_real_run": (
            set(current_postrun_blockers) == POSTRUN_PROMOTION_BLOCKERS
        ),
        "required_final_solver_surfaces_after_dispatch": sorted(FINAL_SURFACES),
        "required_final_solver_surface_count": len(FINAL_SURFACES),
        "current_native_smoke_ready_final_solver_surfaces": binding.get(
            "native_smoke_ready_final_solver_surfaces", []
        ),
        "current_ready_final_solver_surfaces": binding.get(
            "ready_final_solver_surfaces", []
        ),
        "current_unbound_final_solver_surfaces": binding.get(
            "unbound_final_solver_surfaces", []
        ),
        "required_state_before_launch": {
            "resource_gate": "approval token present, valid, admitted, and sufficient",
            "adapter_contract_gate": "final-bound adapter contracts ready to be exercised by the guarded dispatch path",
            "prelaunch_audit_gate": "current_prelaunch_blockers empty",
            "execute_guard_gate": "final_paper_run guard clears prelaunch blockers",
            "postrun_gates": "provenance and manifest promotion remain after-run checks",
        },
        "transition_order": [
            "Generate an explicit resource approval token for serial final runs.",
            "Regenerate final_resource_admission_guard so resource admission clears.",
            "Regenerate final_prelaunch_audit so current_prelaunch_blockers is empty while post-run blockers remain.",
            "Run final_scan_launch_controller serially after clearance.",
            "Only after real runs finish, validate final binding evidence and final_solver_provenance.",
            "Promote manifest status only after final binding, provenance, and final-run validation pass.",
        ],
        "cases": cases,
    }


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "case_id",
        "status",
        "current_launch_allowed",
        "current_prelaunch_blocker_count",
        "current_prelaunch_blockers",
        "postrun_promotion_blocker_count",
        "postrun_promotion_blockers",
        "guarded_final_paper_execute_command",
        "rehearsal_launch_not_attempted",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            flat = {name: row.get(name, "") for name in fieldnames}
            flat["current_prelaunch_blockers"] = ";".join(
                row.get("current_prelaunch_blockers", [])
            )
            flat["postrun_promotion_blockers"] = ";".join(
                row.get("postrun_promotion_blockers", [])
            )
            writer.writerow(flat)


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Final Prelaunch Clearance Rehearsal",
        "",
        "Generated by `scripts/generate_gourbin_final_prelaunch_clearance_rehearsal.py`.",
        "",
        "This is a non-executing transition rehearsal. It does not approve",
        "resources, bind final solver surfaces, launch WarpX, write final solver",
        "provenance, or promote manifests.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Scope: `{payload['scope']}`.",
        f"- Case count: `{payload['case_count']}`.",
        f"- Validation errors: `{payload['validation_error_count']}`.",
        f"- Current launch allowed: `{payload['current_launch_allowed']}`.",
        f"- Current prelaunch clearance granted: `{payload['current_prelaunch_clearance_granted']}`.",
        f"- Current prelaunch blockers: `{payload['current_prelaunch_blocker_count']}`.",
        f"- Current post-run promotion blockers: `{payload['current_postrun_promotion_blocker_count']}`.",
        "",
        "## Current Prelaunch Blockers",
        "",
    ]
    lines.extend(f"- `{item}`" for item in payload["current_prelaunch_blockers"])
    lines.extend(["", "## Post-Run Promotion Blockers", ""])
    lines.extend(
        f"- `{item}`" for item in payload["current_postrun_promotion_blockers"]
    )
    lines.extend(["", "## Required Transition Order", ""])
    lines.extend(f"{index}. {item}" for index, item in enumerate(payload["transition_order"], start=1))
    lines.extend(
        [
            "",
            "## Cases",
            "",
            "| Case | Prelaunch Blockers | Post-Run Promotion Blockers | Launch Attempted |",
            "| --- | ---: | ---: | ---: |",
        ]
    )
    for case in payload["cases"]:
        lines.append(
            f"| `{case['case_id']}` | `{case['current_prelaunch_blocker_count']}` | "
            f"`{case['postrun_promotion_blocker_count']}` | "
            f"`{not case['rehearsal_launch_not_attempted']}` |"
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
        "--final-prelaunch-audit",
        type=Path,
        default=DEFAULT_FINAL_PRELAUNCH_AUDIT,
    )
    parser.add_argument(
        "--final-binding-readiness",
        type=Path,
        default=DEFAULT_FINAL_BINDING_READINESS,
    )
    parser.add_argument(
        "--final-binding-work-order",
        type=Path,
        default=DEFAULT_FINAL_BINDING_WORK_ORDER,
    )
    parser.add_argument(
        "--resource-admission-guard",
        type=Path,
        default=DEFAULT_RESOURCE_ADMISSION_GUARD,
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    payload = build_payload(args)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    json_path = args.output_dir / "final_prelaunch_clearance_rehearsal.json"
    csv_path = args.output_dir / "final_prelaunch_clearance_rehearsal.csv"
    md_path = args.output_dir / "final_prelaunch_clearance_rehearsal.md"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_csv(csv_path, payload["cases"])
    write_markdown(md_path, payload)
    print(
        "Wrote final prelaunch clearance rehearsal; "
        f"status={payload['status']} cases={payload['case_count']} "
        f"prelaunch_blockers={payload['current_prelaunch_blocker_count']}"
    )
    if payload["status"] == FAILED_STATUS:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
