"""Generate final-bound surface acceptance-test definitions.

The final particle/grid/openPMD surfaces must not move from "native smoke
ready" to "final bound" on wording alone.  This script writes a RAM-safe
acceptance-test ledger that names the runtime evidence, validator readbacks,
and negative controls required before future real WarpX runs can mark each
surface ready.

It does not execute WarpX, allocate simulation arrays, write final-solver
provenance, or promote any manifest.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_BINDING_WORK_ORDER = ROOT / "runs_gourbin_2024" / "final_binding_work_order.json"
DEFAULT_IMPLEMENTATION_TRACE = (
    ROOT / "runs_gourbin_2024" / "final_binding_implementation_trace.json"
)
DEFAULT_BINDING_READINESS = ROOT / "runs_gourbin_2024" / "final_binding_readiness.json"
DEFAULT_FINAL_RUN_EXECUTION_PLAN = (
    ROOT / "runs_gourbin_2024" / "final_run_execution_plan.json"
)
DEFAULT_OUTPUT_DIR = ROOT / "runs_gourbin_2024"

READY_STATUS = "final_bound_surface_acceptance_tests_ready_not_executed"
FAILED_STATUS = "final_bound_surface_acceptance_tests_failed"
SCOPE = "acceptance_tests_only_not_final_solver_runs_not_paper_promotion"
TEST_STATUS = "acceptance_test_defined_not_executed"

SURFACE_TEST_TEMPLATES = [
    (
        "runtime_evidence_present",
        "Real final-driver runtime evidence is present and linked to the surface.",
        "final_runtime_evidence",
    ),
    (
        "validator_readback_enforced",
        "The final validator reads back the surface evidence from real final-run outputs.",
        "validator_required_output_files",
    ),
    (
        "negative_control_rejected",
        "Schema-shaped or smoke-only evidence is rejected as final binding.",
        "negative_control_rejection",
    ),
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


def int_value(value: Any, default: int = 0) -> int:
    try:
        return int(value)
    except (TypeError, ValueError):
        return default


def by_task(payload: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {
        str(item.get("task_id")): item
        for item in payload.get("tasks", payload.get("traces", []))
        if item.get("task_id")
    }


def list_value(value: Any) -> list[Any]:
    if isinstance(value, list):
        return value
    return []


def acceptance_tests_for_task(
    task: dict[str, Any],
    trace: dict[str, Any],
    *,
    case_count: int,
    launch_blockers: list[str],
) -> list[dict[str, Any]]:
    task_id = str(task.get("task_id", "missing"))
    surface_id = str(task.get("surface_id", "missing"))
    adapter = trace.get("adapter_contract", {}) if trace else {}
    required_inputs = list_value(adapter.get("required_inputs"))
    runtime_evidence = list_value(adapter.get("final_runtime_evidence"))
    rows: list[dict[str, Any]] = []
    for suffix, title, evidence_key in SURFACE_TEST_TEMPLATES:
        if evidence_key == "final_runtime_evidence":
            evidence_fields = runtime_evidence
        elif evidence_key == "validator_required_output_files":
            evidence_fields = [
                "time_series.csv",
                "density_profile.csv",
                "field_profile.csv",
                "summary.json",
                "field_collapse_metrics.json",
                "macro_particle_counts.csv",
                "low_energy_density_lt_1keV.npz",
                "final_solver_provenance.json",
            ]
        else:
            evidence_fields = [
                "reject_native_smoke_only_status",
                "reject_schema_only_candidate",
                "reject_manifest_status_only_promotion",
            ]
        rows.append(
            {
                "test_id": f"{surface_id}.{suffix}",
                "task_id": task_id,
                "surface_id": surface_id,
                "title": title,
                "status": TEST_STATUS,
                "required_before_surface_ready": True,
                "execution_required": True,
                "test_passed": False,
                "current_evidence_is_sufficient": False,
                "case_count": case_count,
                "adapter_symbol": adapter.get("adapter_symbol", "missing"),
                "adapter_contract_ready": adapter.get(
                    "adapter_contract_ready", False
                ),
                "adapter_callable_now": adapter.get("adapter_callable_now", "missing"),
                "required_inputs": required_inputs,
                "required_input_count": len(required_inputs),
                "required_runtime_evidence": runtime_evidence,
                "required_runtime_evidence_count": len(runtime_evidence),
                "acceptance_evidence_fields": evidence_fields,
                "acceptance_evidence_field_count": len(evidence_fields),
                "required_validator": "scripts\\validate_gourbin_final_runs.py",
                "required_provenance_validator": (
                    "scripts\\validate_gourbin_final_solver_provenance.py"
                ),
                "blocked_by": launch_blockers,
                "launch_allowed": False,
                "would_start_warpx": False,
                "would_allocate_simulation_arrays": False,
                "would_write_final_solver_provenance": False,
                "would_promote_manifest": False,
            }
        )
    return rows


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "test_id",
        "task_id",
        "surface_id",
        "title",
        "status",
        "required_before_surface_ready",
        "execution_required",
        "test_passed",
        "current_evidence_is_sufficient",
        "case_count",
        "adapter_symbol",
        "adapter_contract_ready",
        "adapter_callable_now",
        "required_input_count",
        "required_runtime_evidence_count",
        "acceptance_evidence_field_count",
        "required_validator",
        "required_provenance_validator",
        "blocked_by",
        "launch_allowed",
        "would_start_warpx",
        "would_allocate_simulation_arrays",
        "would_write_final_solver_provenance",
        "would_promote_manifest",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for item in rows:
            row = {name: item.get(name, "") for name in fieldnames}
            row["blocked_by"] = ";".join(item.get("blocked_by", []))
            writer.writerow(row)


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Final-Bound Surface Acceptance Tests",
        "",
        "Generated by `scripts/generate_gourbin_final_bound_surface_acceptance_tests.py`.",
        "",
        "This is an acceptance-test definition ledger only. It does not run",
        "WarpX, allocate arrays, write final-solver provenance, or mark any",
        "surface final-bound.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Scope: `{payload['scope']}`.",
        f"- Case count: `{payload['case_count']}`.",
        f"- Surface count: `{payload['surface_count']}`.",
        f"- Acceptance test count: `{payload['acceptance_test_count']}`.",
        f"- Accepted final surface count: `{payload['accepted_final_surface_count']}`.",
        f"- Final particle/grid bound: `{payload['final_particle_grid_bound']}`.",
        f"- Launch allowed: `{payload['launch_allowed']}`.",
        "",
        "## Surfaces",
        "",
        "| Surface | Task | Tests | Accepted |",
        "| --- | --- | ---: | ---: |",
    ]
    for surface in payload["surfaces"]:
        lines.append(
            f"| `{surface['surface_id']}` | `{surface['task_id']}` | "
            f"`{surface['acceptance_test_count']}` | "
            f"`{surface['surface_acceptance_proven']}` |"
        )
    lines.extend(["", "## Current Blockers", ""])
    lines.extend(f"- `{item}`" for item in payload["current_launch_blockers"])
    lines.extend(["", "## Validation Errors", ""])
    if payload["validation_errors"]:
        lines.extend(f"- `{item}`" for item in payload["validation_errors"])
    else:
        lines.append("- None.")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def build_payload(args: argparse.Namespace) -> dict[str, Any]:
    work_order = load_json(args.binding_work_order)
    trace = load_json(args.implementation_trace)
    binding = load_json(args.binding_readiness)
    execution_plan = load_json(args.final_run_execution_plan)
    work_by_task = by_task(work_order)
    trace_by_task = by_task(trace)

    launch_blockers = sorted(
        set(execution_plan.get("remaining_launch_blockers", []))
        | set(work_order.get("tasks", [{}])[0].get("launch_blockers", []))
    )
    if not launch_blockers:
        launch_blockers = sorted(execution_plan.get("prelaunch_blockers", []))

    tests: list[dict[str, Any]] = []
    surfaces: list[dict[str, Any]] = []
    for task_id, task in work_by_task.items():
        task_tests = acceptance_tests_for_task(
            task,
            trace_by_task.get(task_id, {}),
            case_count=int_value(work_order.get("case_count"), 0),
            launch_blockers=launch_blockers,
        )
        tests.extend(task_tests)
        surfaces.append(
            {
                "task_id": task_id,
                "surface_id": task.get("surface_id", "missing"),
                "launch_blocker": task.get("launch_blocker", "missing"),
                "native_smoke_ready": task.get("native_smoke_ready", "missing"),
                "current_binding_ready": task.get("current_binding_ready", "missing"),
                "currently_unbound": task.get("currently_unbound", "missing"),
                "adapter_contract_ready": trace_by_task.get(task_id, {}).get(
                    "adapter_contract_ready", False
                ),
                "adapter_callable_now": trace_by_task.get(task_id, {}).get(
                    "adapter_callable_now", False
                ),
                "acceptance_test_count": len(task_tests),
                "surface_acceptance_proven": False,
                "surface_can_be_marked_ready": False,
                "ready_final_solver_surface": False,
            }
        )

    validation_errors: list[str] = []
    if not work_order:
        validation_errors.append("final_binding_work_order_missing")
    if work_order.get("status") != "final_binding_work_order_ready_not_final_bound":
        validation_errors.append("final_binding_work_order_not_ready")
    if not trace:
        validation_errors.append("final_binding_implementation_trace_missing")
    if trace.get("status") != "final_binding_implementation_trace_ready_not_final_bound":
        validation_errors.append("final_binding_implementation_trace_not_ready")
    if binding.get("final_particle_grid_bound") is not False:
        validation_errors.append("binding_readiness_claims_final_particle_grid_bound")
    if int_value(work_order.get("task_count"), -1) != 6:
        validation_errors.append("work_order_task_count_not_6")
    if len(surfaces) != 6:
        validation_errors.append("acceptance_surface_count_not_6")
    if len(tests) != 18:
        validation_errors.append("acceptance_test_count_not_18")
    if not all(item.get("adapter_contract_ready") is True for item in surfaces):
        validation_errors.append("surface_adapter_contract_not_ready")
    if any(item.get("adapter_callable_now") is True for item in surfaces):
        validation_errors.append("surface_adapter_callable_now")
    if any(item.get("test_passed") is True for item in tests):
        validation_errors.append("acceptance_test_passed_without_execution")
    if any(item.get("launch_allowed") is True for item in tests):
        validation_errors.append("acceptance_test_launch_allowed")
    if any(item.get("would_start_warpx") is True for item in tests):
        validation_errors.append("acceptance_test_would_start_warpx")
    if any(item.get("would_allocate_simulation_arrays") is True for item in tests):
        validation_errors.append("acceptance_test_would_allocate_simulation_arrays")
    if any(item.get("would_write_final_solver_provenance") is True for item in tests):
        validation_errors.append("acceptance_test_would_write_final_solver_provenance")
    if any(item.get("would_promote_manifest") is True for item in tests):
        validation_errors.append("acceptance_test_would_promote_manifest")

    return {
        "description": "Acceptance-test definitions for future final-bound Gourbin particle/grid surfaces.",
        "generated_by": "scripts/generate_gourbin_final_bound_surface_acceptance_tests.py",
        "status": READY_STATUS if not validation_errors else FAILED_STATUS,
        "scope": SCOPE,
        "binding_work_order_path": workspace_path(args.binding_work_order),
        "implementation_trace_path": workspace_path(args.implementation_trace),
        "binding_readiness_path": workspace_path(args.binding_readiness),
        "final_run_execution_plan_path": workspace_path(args.final_run_execution_plan),
        "acceptance_definitions_ready": not validation_errors,
        "validation_error_count": len(validation_errors),
        "validation_errors": validation_errors,
        "case_count": int_value(work_order.get("case_count"), 0),
        "surface_count": len(surfaces),
        "acceptance_test_count": len(tests),
        "accepted_final_surface_count": 0,
        "surface_acceptance_proven": False,
        "final_particle_grid_bound": False,
        "ready_final_solver_surface_count": 0,
        "unbound_final_solver_surface_count": int_value(
            binding.get("unbound_final_solver_surface_count"), 0
        ),
        "current_launch_blockers": launch_blockers,
        "current_launch_blocker_count": len(launch_blockers),
        "launch_allowed": False,
        "would_start_warpx": False,
        "would_allocate_simulation_arrays": False,
        "would_write_final_solver_provenance": False,
        "would_promote_manifest": False,
        "surfaces": surfaces,
        "acceptance_tests": tests,
    }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--binding-work-order", type=Path, default=DEFAULT_BINDING_WORK_ORDER
    )
    parser.add_argument(
        "--implementation-trace", type=Path, default=DEFAULT_IMPLEMENTATION_TRACE
    )
    parser.add_argument(
        "--binding-readiness", type=Path, default=DEFAULT_BINDING_READINESS
    )
    parser.add_argument(
        "--final-run-execution-plan",
        type=Path,
        default=DEFAULT_FINAL_RUN_EXECUTION_PLAN,
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    payload = build_payload(args)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    json_path = args.output_dir / "final_bound_surface_acceptance_tests.json"
    csv_path = args.output_dir / "final_bound_surface_acceptance_tests.csv"
    md_path = args.output_dir / "final_bound_surface_acceptance_tests.md"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_csv(csv_path, payload["acceptance_tests"])
    write_markdown(md_path, payload)
    print(
        "Wrote final-bound surface acceptance tests; "
        f"status={payload['status']} "
        f"surfaces={payload['surface_count']} tests={payload['acceptance_test_count']}"
    )


if __name__ == "__main__":
    main()
