"""Generate a non-approving resource request for Gourbin final paper runs.

This script does not approve or launch WarpX. It converts the current
RAM/disk estimate plus the non-executing final-run plan into a signoff package
that states exactly what would need explicit user approval before large final
paper runs are attempted.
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
DEFAULT_RESOURCE_BUDGET_READINESS = (
    ROOT / "runs_gourbin_2024" / "final_resource_budget_readiness.json"
)
DEFAULT_OUTPUT_DIR = ROOT / "runs_gourbin_2024"

READY_STATUS = "final_resource_approval_request_ready_not_approved_not_final_runs"
FAILED_STATUS = "final_resource_approval_request_failed"
SCOPE = "resource_approval_request_only_not_resource_approval_not_final_solver_runs"
RESOURCE_BUDGET_READY_STATUS = (
    "final_resource_budget_estimated_approval_required_not_final_runs"
)
FINAL_RUN_PLAN_READY_STATUS = "final_run_execution_plan_ready_not_executed"
RESOURCE_BLOCKER = "requires_explicit_resource_budget_before_large_run"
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


def float_value(value: Any, default: float = 0.0) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def by_case(payload: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {
        str(item.get("case_id")): item
        for item in payload.get("cases", [])
        if item.get("case_id")
    }


def case_request(
    plan_case: dict[str, Any],
    budget_case: dict[str, Any],
    non_resource_blockers: list[str],
    non_resource_prelaunch_blockers: list[str],
    postrun_promotion_blockers: list[str],
) -> dict[str, Any]:
    launch_blockers = list(plan_case.get("launch_blockers", []))
    return {
        "case_id": plan_case.get("case_id", "missing"),
        "approval_requested": True,
        "approval_granted": False,
        "launch_allowed": False,
        "final_run_validated": False,
        "would_start_warpx": False,
        "would_allocate_simulation_arrays": False,
        "would_write_final_solver_provenance": False,
        "planned_run_dir": plan_case.get("planned_run_dir", ""),
        "input_deck_path": plan_case.get("input_deck_path", ""),
        "seed_schedule_path": plan_case.get("seed_schedule_path", ""),
        "final_solver_provenance_path": plan_case.get(
            "final_solver_provenance_path", ""
        ),
        "guarded_final_paper_execute_command": plan_case.get(
            "guarded_final_paper_execute_command", ""
        ),
        "guarded_final_paper_execute_current_status": plan_case.get(
            "guarded_final_paper_execute_current_status", ""
        ),
        "nominal_grid_cells": plan_case.get("nominal_grid_cells"),
        "nominal_time_steps": plan_case.get("nominal_time_steps"),
        "max_seed_macro_particles": plan_case.get("max_seed_macro_particles"),
        "max_active_electron_macro_particles": plan_case.get(
            "max_active_electron_macro_particles"
        ),
        "max_active_photon_macro_particles": plan_case.get(
            "max_active_photon_macro_particles"
        ),
        "max_active_positron_macro_particles": budget_case.get(
            "max_active_positron_macro_particles"
        ),
        "local_debug_total_macro_particle_cap": budget_case.get(
            "local_debug_total_macro_particle_cap"
        ),
        "total_active_macro_particle_cap": budget_case.get(
            "total_active_macro_particle_cap"
        ),
        "total_cap_exceeds_local_debug_cap": budget_case.get(
            "total_cap_exceeds_local_debug_cap"
        ),
        "estimated_conservative_peak_gib": budget_case.get(
            "estimated_conservative_peak_gib"
        ),
        "estimated_openpmd_disk_gib_per_case": budget_case.get(
            "estimated_openpmd_disk_gib_per_case"
        ),
        "resource_launch_blocker": (
            RESOURCE_BLOCKER if RESOURCE_BLOCKER in launch_blockers else ""
        ),
        "non_resource_launch_blockers": non_resource_blockers,
        "non_resource_prelaunch_blockers": non_resource_prelaunch_blockers,
        "postrun_promotion_blockers": postrun_promotion_blockers,
        "launch_blockers": launch_blockers,
    }


def validate_budget(payload: dict[str, Any]) -> list[str]:
    errors: list[str] = []
    if not payload:
        return ["final_resource_budget_readiness_missing"]
    if payload.get("status") != RESOURCE_BUDGET_READY_STATUS:
        errors.append("final_resource_budget_readiness_not_approval_required")
    if (
        payload.get("scope")
        != "resource_budget_readiness_only_not_final_solver_runs_not_paper_promotion"
    ):
        errors.append("final_resource_budget_readiness_scope_unexpected")
    if int_value(payload.get("case_count"), -1) != 9:
        errors.append("final_resource_budget_case_count_not_9")
    if int_value(payload.get("validation_error_count"), -1) != 0:
        errors.append("final_resource_budget_has_validation_errors")
    if payload.get("explicit_resource_budget_approved") is not False:
        errors.append("resource_budget_already_approved")
    if payload.get("approved_budget_sufficient") is not False:
        errors.append("resource_budget_sufficiency_claimed_without_approval")
    if payload.get("requires_explicit_resource_budget_before_large_run") is not True:
        errors.append("resource_budget_missing_explicit_approval_gate")
    if payload.get("resource_budget_blocker") != RESOURCE_BLOCKER:
        errors.append("resource_budget_blocker_missing")
    if payload.get("launch_allowed") is not False:
        errors.append("resource_budget_launch_allowed")
    if payload.get("macro_particle_caps_preserved") is not True:
        errors.append("resource_budget_macro_particle_caps_not_preserved")
    if payload.get("per_species_macro_particle_caps_preserved") is not True:
        errors.append("resource_budget_per_species_caps_not_preserved")
    if int_value(payload.get("local_debug_total_macro_particle_cap"), -1) != 10_000:
        errors.append("resource_budget_local_debug_cap_missing")
    if int_value(payload.get("max_total_active_macro_particle_cap"), -1) <= 10_000:
        errors.append("resource_budget_final_total_cap_not_recorded_above_local_debug")
    if (
        payload.get("final_quantitative_total_cap_exceeds_local_debug_policy")
        is not True
    ):
        errors.append("resource_budget_total_cap_exceeds_local_debug_not_recorded")
    if payload.get("total_cap_requires_explicit_human_acknowledgement") is not True:
        errors.append("resource_budget_total_cap_acknowledgement_not_required")
    if float_value(payload.get("serial_conservative_peak_gib")) <= 0.0:
        errors.append("resource_budget_serial_peak_missing")
    if float_value(payload.get("all_cases_openpmd_disk_gib")) <= 0.0:
        errors.append("resource_budget_openpmd_disk_missing")
    return errors


def validate_plan(payload: dict[str, Any]) -> list[str]:
    errors: list[str] = []
    if not payload:
        return ["final_run_execution_plan_missing"]
    if payload.get("status") != FINAL_RUN_PLAN_READY_STATUS:
        errors.append("final_run_execution_plan_not_ready")
    if payload.get("scope") != "execution_plan_only_not_final_solver_runs_not_paper_promotion":
        errors.append("final_run_execution_plan_scope_unexpected")
    if int_value(payload.get("case_count"), -1) != 9:
        errors.append("final_run_execution_plan_case_count_not_9")
    if int_value(payload.get("plan_ready_case_count"), -1) != 9:
        errors.append("final_run_execution_plan_ready_case_count_not_9")
    if int_value(payload.get("validation_error_count"), -1) != 0:
        errors.append("final_run_execution_plan_has_validation_errors")
    if payload.get("launch_allowed") is not False:
        errors.append("final_run_execution_plan_launch_allowed")
    if payload.get("resource_budget_estimate_ready") is not True:
        errors.append("final_run_execution_plan_resource_estimate_not_ready")
    if payload.get("resource_budget_explicitly_approved") is not False:
        errors.append("final_run_execution_plan_resource_approval_claimed")
    if payload.get("final_paper_execute_guard_ready") is not True:
        errors.append("final_paper_execute_guard_not_ready")
    if (
        payload.get("final_paper_execute_guard_status")
        != "final_driver_final_paper_run_refused_prerequisites_missing"
    ):
        errors.append("final_paper_execute_guard_status_unexpected")
    if payload.get("final_particle_grid_bound") is not False:
        errors.append("final_particle_grid_bound_claimed")
    if payload.get("final_paper_execute_mode_available") is not False:
        errors.append("final_paper_execute_mode_available")
    if RESOURCE_BLOCKER not in set(payload.get("remaining_launch_blockers", [])):
        errors.append("resource_launch_blocker_missing_from_plan")
    if not payload.get("prelaunch_blockers"):
        errors.append("final_run_execution_plan_prelaunch_blockers_missing")
    if set(payload.get("postrun_promotion_blockers", [])) != POSTRUN_PROMOTION_BLOCKERS:
        errors.append("final_run_execution_plan_postrun_promotion_blockers_missing")
    return errors


def build_payload(args: argparse.Namespace) -> dict[str, Any]:
    budget = load_json(args.resource_budget_readiness)
    plan = load_json(args.final_run_execution_plan)
    validation_errors = validate_budget(budget) + validate_plan(plan)

    budget_by_case = by_case(budget)
    plan_cases = plan.get("cases", [])
    if len(plan_cases) != 9:
        validation_errors.append("approval_request_plan_case_count_not_9")
    non_resource_blockers = sorted(
        blocker
        for blocker in set(plan.get("remaining_launch_blockers", []))
        if blocker != RESOURCE_BLOCKER
    )
    non_resource_prelaunch_blockers = sorted(
        blocker
        for blocker in set(plan.get("prelaunch_blockers", []))
        if blocker != RESOURCE_BLOCKER
    )
    postrun_promotion_blockers = sorted(
        set(plan.get("postrun_promotion_blockers", []))
    )
    cases = []
    for plan_case in plan_cases:
        case_id = str(plan_case.get("case_id", "missing"))
        budget_case = budget_by_case.get(case_id, {})
        if not budget_case:
            validation_errors.append(f"{case_id}:resource_budget_case_missing")
        case_non_resource_prelaunch = sorted(
            blocker
            for blocker in set(plan_case.get("prelaunch_blockers", []))
            if blocker != RESOURCE_BLOCKER
        )
        case_postrun_promotion = sorted(
            set(plan_case.get("postrun_promotion_blockers", []))
        )
        cases.append(
            case_request(
                plan_case,
                budget_case,
                non_resource_blockers,
                case_non_resource_prelaunch,
                case_postrun_promotion,
            )
        )

    if any(case.get("launch_allowed") is not False for case in cases):
        validation_errors.append("approval_request_case_launch_allowed")
    if any(case.get("approval_granted") is not False for case in cases):
        validation_errors.append("approval_request_case_approval_granted")
    if any(
        int_value(case.get("max_active_electron_macro_particles")) > 10_000
        or int_value(case.get("max_active_photon_macro_particles")) > 10_000
        for case in cases
    ):
        validation_errors.append("approval_request_macro_particle_cap_exceeded")

    status = READY_STATUS if not validation_errors and len(cases) == 9 else FAILED_STATUS
    return {
        "description": "Non-approving resource signoff request for Gourbin 2024 final paper runs.",
        "generated_by": "scripts/generate_gourbin_final_resource_approval_request.py",
        "status": status,
        "scope": SCOPE,
        "final_run_execution_plan_path": workspace_path(args.final_run_execution_plan),
        "resource_budget_readiness_path": workspace_path(args.resource_budget_readiness),
        "final_run_execution_plan_status": plan.get("status", "missing"),
        "resource_budget_readiness_status": budget.get("status", "missing"),
        "case_count": len(cases),
        "validation_error_count": len(validation_errors),
        "validation_errors": validation_errors,
        "approval_request_id": "gourbin_2024_final_paper_runs_serial_concurrency_1",
        "approval_required_before_large_run": True,
        "approval_request_is_approval": False,
        "resource_approval_granted": False,
        "explicit_resource_budget_approved": False,
        "approved_budget_sufficient": False,
        "requested_serial_concurrency": 1,
        "recommended_serial_concurrency": 1,
        "local_debug_total_macro_particle_cap": budget.get(
            "local_debug_total_macro_particle_cap"
        ),
        "max_total_active_macro_particle_cap": budget.get(
            "max_total_active_macro_particle_cap"
        ),
        "per_species_macro_particle_caps_preserved": budget.get(
            "per_species_macro_particle_caps_preserved"
        ),
        "local_debug_total_cap_preserved": budget.get(
            "local_debug_total_cap_preserved"
        ),
        "final_quantitative_total_cap_exceeds_local_debug_policy": budget.get(
            "final_quantitative_total_cap_exceeds_local_debug_policy"
        ),
        "total_cap_requires_explicit_human_acknowledgement": budget.get(
            "total_cap_requires_explicit_human_acknowledgement"
        ),
        "requested_serial_ram_gib": budget.get("serial_conservative_peak_gib"),
        "requested_all_cases_concurrent_ram_gib": budget.get(
            "all_cases_concurrent_conservative_peak_gib"
        ),
        "requested_openpmd_disk_gib": budget.get("all_cases_openpmd_disk_gib"),
        "max_openpmd_disk_gib_per_case": budget.get("max_openpmd_disk_gib_per_case"),
        "recommended_launch_policy": "run_one_case_at_a_time_after_explicit_resource_approval_and_after_non_resource_blockers_clear",
        "resource_launch_blocker": RESOURCE_BLOCKER,
        "remaining_non_resource_launch_blockers": non_resource_blockers,
        "remaining_non_resource_prelaunch_blockers": non_resource_prelaunch_blockers,
        "remaining_postrun_promotion_blockers": postrun_promotion_blockers,
        "blocker_phase_counts": {
            "prelaunch": len(set(plan.get("prelaunch_blockers", []))),
            "postrun_promotion": len(postrun_promotion_blockers),
        },
        "launch_allowed": False,
        "final_run_validated": False,
        "would_start_warpx": False,
        "would_allocate_simulation_arrays": False,
        "would_write_final_solver_provenance": False,
        "single_real_electron_records_allowed": False,
        "macro_particle_caps_preserved": True,
        "final_paper_execute_guard_ready": plan.get(
            "final_paper_execute_guard_ready", False
        ),
        "final_paper_execute_guard_status": plan.get(
            "final_paper_execute_guard_status", "missing"
        ),
        "final_particle_grid_bound": plan.get("final_particle_grid_bound", "missing"),
        "final_paper_execute_mode_available": plan.get(
            "final_paper_execute_mode_available", "missing"
        ),
        "cases": cases,
    }


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "case_id",
        "approval_requested",
        "approval_granted",
        "launch_allowed",
        "planned_run_dir",
        "input_deck_path",
        "seed_schedule_path",
        "guarded_final_paper_execute_command",
        "guarded_final_paper_execute_current_status",
        "nominal_grid_cells",
        "nominal_time_steps",
        "max_active_electron_macro_particles",
        "max_active_photon_macro_particles",
        "max_active_positron_macro_particles",
        "local_debug_total_macro_particle_cap",
        "total_active_macro_particle_cap",
        "total_cap_exceeds_local_debug_cap",
        "estimated_conservative_peak_gib",
        "estimated_openpmd_disk_gib_per_case",
        "resource_launch_blocker",
        "non_resource_launch_blockers",
        "non_resource_prelaunch_blockers",
        "postrun_promotion_blockers",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            flat = {name: row.get(name, "") for name in fieldnames}
            flat["non_resource_launch_blockers"] = ";".join(
                row.get("non_resource_launch_blockers", [])
            )
            flat["non_resource_prelaunch_blockers"] = ";".join(
                row.get("non_resource_prelaunch_blockers", [])
            )
            flat["postrun_promotion_blockers"] = ";".join(
                row.get("postrun_promotion_blockers", [])
            )
            writer.writerow(flat)


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Final Resource Approval Request",
        "",
        "Generated by `scripts/generate_gourbin_final_resource_approval_request.py`.",
        "",
        "This is a request package, not an approval and not final-run evidence.",
        "It does not launch WarpX, allocate simulation arrays, or write final",
        "solver provenance.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Scope: `{payload['scope']}`.",
        f"- Case count: `{payload['case_count']}`.",
        f"- Approval request is approval: `{payload['approval_request_is_approval']}`.",
        f"- Explicit resource budget approved: `{payload['explicit_resource_budget_approved']}`.",
        f"- Launch allowed: `{payload['launch_allowed']}`.",
        f"- Requested serial RAM GiB: `{payload['requested_serial_ram_gib']}`.",
        f"- Requested all-cases concurrent RAM GiB: `{payload['requested_all_cases_concurrent_ram_gib']}`.",
        f"- Requested openPMD disk GiB: `{payload['requested_openpmd_disk_gib']}`.",
        f"- Recommended serial concurrency: `{payload['recommended_serial_concurrency']}`.",
        f"- Local debug total macro-particle cap: `{payload['local_debug_total_macro_particle_cap']}`.",
        f"- Max planned total active macro-particle cap: `{payload['max_total_active_macro_particle_cap']}`.",
        f"- Final total cap exceeds local debug policy: `{payload['final_quantitative_total_cap_exceeds_local_debug_policy']}`.",
        f"- Explicit cap acknowledgement required: `{payload['total_cap_requires_explicit_human_acknowledgement']}`.",
        "",
        "## Non-Resource Prelaunch Blockers",
        "",
    ]
    lines.extend(
        f"- `{item}`"
        for item in payload["remaining_non_resource_prelaunch_blockers"]
    )
    lines.extend(["", "## Post-Run Promotion Blockers", ""])
    lines.extend(
        f"- `{item}`" for item in payload["remaining_postrun_promotion_blockers"]
    )
    lines.extend(
        [
            "",
            "## Non-Resource Launch Blockers",
            "",
        ]
    )
    lines.extend(f"- `{item}`" for item in payload["remaining_non_resource_launch_blockers"])
    lines.extend(
        [
            "",
            "## Cases",
            "",
            "| Case | Local Cap | Planned Cap | Exceeds Local | Peak GiB | Disk GiB | Launch Allowed | Guard Status |",
            "| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |",
        ]
    )
    for case in payload["cases"]:
        lines.append(
            f"| `{case['case_id']}` | "
            f"`{case.get('local_debug_total_macro_particle_cap')}` | "
            f"`{case.get('total_active_macro_particle_cap')}` | "
            f"`{case.get('total_cap_exceeds_local_debug_cap')}` | "
            f"`{case.get('estimated_conservative_peak_gib')}` | "
            f"`{case.get('estimated_openpmd_disk_gib_per_case')}` | "
            f"`{case['launch_allowed']}` | "
            f"`{case.get('guarded_final_paper_execute_current_status')}` |"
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
        "--resource-budget-readiness",
        type=Path,
        default=DEFAULT_RESOURCE_BUDGET_READINESS,
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    payload = build_payload(args)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    json_path = args.output_dir / "final_resource_approval_request.json"
    csv_path = args.output_dir / "final_resource_approval_request.csv"
    md_path = args.output_dir / "final_resource_approval_request.md"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_csv(csv_path, payload["cases"])
    write_markdown(md_path, payload)
    print(
        "Wrote final resource approval request; "
        f"status={payload['status']} cases={payload['case_count']} "
        f"approval=False launch_allowed=False"
    )
    if payload["status"] == FAILED_STATUS:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
