"""Fail-closed serial launch controller for Gourbin final paper runs.

The default mode is a non-executing controller plan. With ``--execute`` this
script still refuses in the current workspace because prelaunch clearance,
and resource approval are not available. It is the single serial entrypoint
intended to be used later after all prelaunch gates clear.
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
DEFAULT_PRELAUNCH_AUDIT = ROOT / "runs_gourbin_2024" / "final_prelaunch_audit.json"
DEFAULT_PRELAUNCH_CLEARANCE_REHEARSAL = (
    ROOT / "runs_gourbin_2024" / "final_prelaunch_clearance_rehearsal.json"
)
DEFAULT_RESOURCE_APPROVAL_REQUEST = (
    ROOT / "runs_gourbin_2024" / "final_resource_approval_request.json"
)
DEFAULT_RESOURCE_ADMISSION_GUARD = (
    ROOT / "runs_gourbin_2024" / "final_resource_admission_guard.json"
)
DEFAULT_OUTPUT_DIR = ROOT / "runs_gourbin_2024"

READY_REFUSED_STATUS = "final_scan_launch_controller_ready_refused_prelaunch_blocked"
FAILED_STATUS = "final_scan_launch_controller_failed"
SCOPE = "serial_launch_controller_only_not_final_solver_runs"
EXPECTED_PRELAUNCH_STATUS = "final_prelaunch_audit_blocked_not_final_runs"
EXPECTED_PRELAUNCH_CLEARANCE_REHEARSAL_STATUS = (
    "final_prelaunch_clearance_rehearsal_ready_not_clearance_not_final_runs"
)
EXPECTED_PLAN_STATUS = "final_run_execution_plan_ready_not_executed"
EXPECTED_RESOURCE_REQUEST_STATUS = (
    "final_resource_approval_request_ready_not_approved_not_final_runs"
)
EXPECTED_RESOURCE_ADMISSION_STATUS = (
    "final_resource_admission_guard_ready_refused_no_token_not_final_runs"
)
POSTRUN_PROMOTION_BLOCKERS = {
    "final_solver_provenance_missing_until_real_run_finishes",
    "manifest_still_points_to_candidate_outputs",
}
OUTPUT_PACKAGE_FILES = [
    "time_series.csv",
    "density_profile.csv",
    "field_profile.csv",
    "summary.json",
    "field_collapse_metrics.json",
    "macro_particle_counts.csv",
    "low_energy_density_lt_1keV.npz",
]
LAUNCH_TRANSACTION_STATUS_BLOCKED = "launch_transaction_ready_refused_prelaunch_blocked"
LAUNCH_TRANSACTION_JOURNAL_ROOT = "runs_gourbin_2024\\final_launch_journal"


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


def split_blocker_phases(blockers: list[str]) -> tuple[list[str], list[str]]:
    unique = sorted(set(blockers))
    postrun = [item for item in unique if item in POSTRUN_PROMOTION_BLOCKERS]
    prelaunch = [item for item in unique if item not in POSTRUN_PROMOTION_BLOCKERS]
    return prelaunch, postrun


def select_cases(cases: list[dict[str, Any]], case_id: str) -> list[dict[str, Any]]:
    if case_id == "all":
        return cases
    selected = [case for case in cases if str(case.get("case_id")) == case_id]
    if not selected:
        valid = ", ".join(str(case.get("case_id")) for case in cases)
        raise SystemExit(f"Unknown case-id {case_id!r}; valid values: all, {valid}")
    return selected


def expected_success_artifacts(
    planned_run_dir: str, final_solver_provenance_path: str
) -> list[str]:
    return [
        final_solver_provenance_path,
        *[str(Path(planned_run_dir) / name) for name in OUTPUT_PACKAGE_FILES],
    ]


def build_launch_transaction(
    *,
    case_id: str,
    ordinal: int,
    planned_run_dir: str,
    command: str,
    final_solver_provenance_path: str,
    prelaunch_blockers: list[str],
    postrun_promotion_blockers: list[str],
) -> dict[str, Any]:
    log_dir = str(Path(LAUNCH_TRANSACTION_JOURNAL_ROOT) / case_id)
    transaction_id = f"{ordinal:02d}_{case_id}"
    return {
        "transaction_id": transaction_id,
        "case_id": case_id,
        "serial_order": ordinal,
        "status": LAUNCH_TRANSACTION_STATUS_BLOCKED,
        "launch_transaction_allowed_now": False,
        "launch_transaction_attempted": False,
        "launch_transaction_would_start_warpx": False,
        "launch_transaction_would_allocate_simulation_arrays": False,
        "launch_transaction_would_write_final_solver_provenance": False,
        "launch_transaction_would_promote_manifest": False,
        "command": command,
        "working_directory": str(ROOT),
        "journal_dir": log_dir,
        "transaction_jsonl_path": str(Path(log_dir) / "launch_transaction.jsonl"),
        "stdout_path": str(Path(log_dir) / "stdout.txt"),
        "stderr_path": str(Path(log_dir) / "stderr.txt"),
        "exit_code_path": str(Path(log_dir) / "exit_code.json"),
        "prelaunch_blockers": prelaunch_blockers,
        "postrun_promotion_blockers": postrun_promotion_blockers,
        "required_prelaunch_gates": [
            "resource_admission_allowed",
            "prelaunch_clearance_granted",
            "final_bound_adapter_contracts_ready",
            "final_runtime_binding_capture_ready",
        ],
        "required_postrun_gates": [
            "final_binding_evidence_validated",
            "final_solver_provenance_validated",
            "manifest_promoted_to_final_outputs",
            "final_run_validation_passed",
        ],
        "expected_success_artifacts": expected_success_artifacts(
            planned_run_dir, final_solver_provenance_path
        ),
        "expected_success_artifact_count": 1 + len(OUTPUT_PACKAGE_FILES),
    }


def build_case(case: dict[str, Any], ordinal: int) -> dict[str, Any]:
    command = case.get("guarded_final_paper_execute_command") or (
        "python scripts\\gourbin_pywarpx_final_driver.py "
        f"--case-id {case.get('case_id')} --execute --execution-mode final_paper_run"
    )
    launch_blockers = list(case.get("launch_blockers", []))
    prelaunch_blockers = list(case.get("prelaunch_blockers") or [])
    postrun_promotion_blockers = list(case.get("postrun_promotion_blockers") or [])
    if not prelaunch_blockers and not postrun_promotion_blockers:
        prelaunch_blockers, postrun_promotion_blockers = split_blocker_phases(
            launch_blockers
        )
    case_id = str(case.get("case_id", "missing"))
    planned_run_dir = str(case.get("planned_run_dir", ""))
    final_solver_provenance_path = str(case.get("final_solver_provenance_path", ""))
    transaction = build_launch_transaction(
        case_id=case_id,
        ordinal=ordinal,
        planned_run_dir=planned_run_dir,
        command=command,
        final_solver_provenance_path=final_solver_provenance_path,
        prelaunch_blockers=prelaunch_blockers,
        postrun_promotion_blockers=postrun_promotion_blockers,
    )
    return {
        "case_id": case_id,
        "serial_order": ordinal,
        "planned_run_dir": planned_run_dir,
        "input_deck_path": case.get("input_deck_path", ""),
        "seed_schedule_path": case.get("seed_schedule_path", ""),
        "final_solver_provenance_path": final_solver_provenance_path,
        "serial_execute_command": command,
        "current_command_status": case.get(
            "guarded_final_paper_execute_current_status", ""
        ),
        "launch_allowed": False,
        "would_start_warpx": False,
        "would_allocate_simulation_arrays": False,
        "would_write_final_solver_provenance": False,
        "final_run_validated": False,
        "launch_blockers": launch_blockers,
        "prelaunch_blockers": prelaunch_blockers,
        "postrun_promotion_blockers": postrun_promotion_blockers,
        "launch_transaction_id": transaction["transaction_id"],
        "launch_transaction_status": transaction["status"],
        "launch_transaction_allowed_now": transaction[
            "launch_transaction_allowed_now"
        ],
        "launch_transaction_attempted": transaction["launch_transaction_attempted"],
        "launch_transaction_would_start_warpx": transaction[
            "launch_transaction_would_start_warpx"
        ],
        "launch_transaction_journal_dir": transaction["journal_dir"],
        "launch_transaction": transaction,
    }


def validation_errors(
    plan: dict[str, Any],
    prelaunch: dict[str, Any],
    prelaunch_clearance: dict[str, Any],
    resource_request: dict[str, Any],
    resource_admission: dict[str, Any],
    selected_cases: list[dict[str, Any]],
    max_concurrent_cases: int,
) -> list[str]:
    errors: list[str] = []
    if plan.get("status") != EXPECTED_PLAN_STATUS:
        errors.append("final_run_execution_plan_not_ready")
    if plan.get("launch_allowed") is not False:
        errors.append("final_run_execution_plan_launch_allowed")
    if prelaunch.get("status") != EXPECTED_PRELAUNCH_STATUS:
        errors.append("prelaunch_audit_not_blocked_expected")
    if prelaunch.get("prelaunch_clearance_granted") is not False:
        errors.append("prelaunch_clearance_already_granted")
    if prelaunch.get("launch_allowed") is not False:
        errors.append("prelaunch_audit_launch_allowed")
    if prelaunch_clearance.get("status") != EXPECTED_PRELAUNCH_CLEARANCE_REHEARSAL_STATUS:
        errors.append("prelaunch_clearance_rehearsal_not_ready")
    if prelaunch_clearance.get("current_prelaunch_clearance_granted") is not False:
        errors.append("prelaunch_clearance_rehearsal_claims_clearance")
    if prelaunch_clearance.get("current_launch_allowed") is not False:
        errors.append("prelaunch_clearance_rehearsal_launch_allowed")
    if prelaunch_clearance.get("rehearsal_attempts_execution") is not False:
        errors.append("prelaunch_clearance_rehearsal_attempts_execution")
    if resource_request.get("status") != EXPECTED_RESOURCE_REQUEST_STATUS:
        errors.append("resource_approval_request_not_ready")
    if resource_request.get("resource_approval_granted") is not False:
        errors.append("resource_approval_already_granted")
    if resource_request.get("explicit_resource_budget_approved") is not False:
        errors.append("explicit_resource_budget_already_approved")
    if resource_admission.get("status") != EXPECTED_RESOURCE_ADMISSION_STATUS:
        errors.append("resource_admission_guard_not_refused_no_token")
    if resource_admission.get("resource_admission_allowed") is not False:
        errors.append("resource_admission_already_allowed")
    if resource_admission.get("approval_token_present") is not False:
        errors.append("resource_approval_token_present")
    if max_concurrent_cases != 1:
        errors.append("controller_requires_serial_concurrency_1")
    if not selected_cases:
        errors.append("no_cases_selected")
    if any(case.get("launch_allowed") is not False for case in selected_cases):
        errors.append("selected_case_launch_allowed")
    return errors


def build_payload(args: argparse.Namespace) -> dict[str, Any]:
    plan = load_json(args.final_run_execution_plan)
    prelaunch = load_json(args.prelaunch_audit)
    prelaunch_clearance = load_json(args.prelaunch_clearance_rehearsal)
    resource_request = load_json(args.resource_approval_request)
    resource_admission = load_json(args.resource_admission_guard)
    plan_cases = plan.get("cases", [])
    selected_plan_cases = select_cases(plan_cases, args.case_id)
    selected_cases = [
        build_case(case, ordinal)
        for ordinal, case in enumerate(selected_plan_cases, start=1)
    ]
    launch_transactions = [
        case["launch_transaction"]
        for case in selected_cases
        if isinstance(case.get("launch_transaction"), dict)
    ]
    errors = validation_errors(
        plan,
        prelaunch,
        prelaunch_clearance,
        resource_request,
        resource_admission,
        selected_cases,
        args.max_concurrent_cases,
    )
    current_blockers = list(prelaunch.get("current_launch_blockers", []))
    current_prelaunch_blockers = list(
        prelaunch.get("current_prelaunch_blockers") or []
    )
    current_postrun_promotion_blockers = list(
        prelaunch.get("current_postrun_promotion_blockers") or []
    )
    if not current_prelaunch_blockers and not current_postrun_promotion_blockers:
        current_prelaunch_blockers, current_postrun_promotion_blockers = (
            split_blocker_phases(current_blockers)
        )
    controller_ready = not errors and bool(selected_cases)
    transaction_contract_ready = (
        controller_ready
        and len(launch_transactions) == len(selected_cases)
        and all(
            transaction.get("status") == LAUNCH_TRANSACTION_STATUS_BLOCKED
            for transaction in launch_transactions
        )
        and all(
            transaction.get("launch_transaction_allowed_now") is False
            for transaction in launch_transactions
        )
        and all(
            transaction.get("launch_transaction_attempted") is False
            for transaction in launch_transactions
        )
    )
    status = READY_REFUSED_STATUS if controller_ready else FAILED_STATUS
    return {
        "description": "Fail-closed serial controller for Gourbin 2024 final paper runs.",
        "generated_by": "scripts/gourbin_final_scan_launch_controller.py",
        "status": status,
        "scope": SCOPE,
        "final_run_execution_plan_path": workspace_path(args.final_run_execution_plan),
        "prelaunch_audit_path": workspace_path(args.prelaunch_audit),
        "prelaunch_clearance_rehearsal_path": workspace_path(
            args.prelaunch_clearance_rehearsal
        ),
        "resource_approval_request_path": workspace_path(args.resource_approval_request),
        "resource_admission_guard_path": workspace_path(args.resource_admission_guard),
        "case_id_filter": args.case_id,
        "case_count": len(plan_cases),
        "selected_case_count": len(selected_cases),
        "validation_error_count": len(errors),
        "validation_errors": errors,
        "controller_ready": controller_ready,
        "execute_requested": args.execute,
        "execution_attempted": False,
        "execution_refused": True,
        "expected_exit_code_if_execute_requested": 2,
        "launch_allowed": False,
        "prelaunch_clearance_granted": False,
        "prelaunch_clearance_blocked": True,
        "resource_approval_granted": False,
        "explicit_resource_budget_approved": False,
        "resource_admission_guard_status": resource_admission.get(
            "status", "missing"
        ),
        "resource_admission_allowed": False,
        "approval_token_present": bool(resource_admission.get("approval_token_present")),
        "max_concurrent_cases": args.max_concurrent_cases,
        "serial_execution_required": True,
        "launch_transaction_contract_ready": transaction_contract_ready,
        "launch_transaction_count": len(launch_transactions),
        "launch_transaction_allowed_now_count": len(
            [
                item
                for item in launch_transactions
                if item.get("launch_transaction_allowed_now") is True
            ]
        ),
        "launch_transaction_attempted_count": len(
            [
                item
                for item in launch_transactions
                if item.get("launch_transaction_attempted") is True
            ]
        ),
        "launch_transaction_would_start_warpx_count": len(
            [
                item
                for item in launch_transactions
                if item.get("launch_transaction_would_start_warpx") is True
            ]
        ),
        "launch_transaction_would_write_final_solver_provenance_count": len(
            [
                item
                for item in launch_transactions
                if item.get(
                    "launch_transaction_would_write_final_solver_provenance"
                )
                is True
            ]
        ),
        "launch_transaction_journal_root": LAUNCH_TRANSACTION_JOURNAL_ROOT,
        "post_clearance_transaction_order_ready": transaction_contract_ready,
        "post_clearance_launch_transactions_blocked_by_current_prelaunch": bool(
            current_prelaunch_blockers
        ),
        "expected_success_artifact_count_per_case": 1 + len(OUTPUT_PACKAGE_FILES),
        "post_clearance_transaction_order": [
            item.get("transaction_id") for item in launch_transactions
        ],
        "would_start_warpx": False,
        "would_allocate_simulation_arrays": False,
        "would_write_final_solver_provenance": False,
        "final_run_validated": False,
        "plan_status": plan.get("status", "missing"),
        "prelaunch_audit_status": prelaunch.get("status", "missing"),
        "prelaunch_clearance_rehearsal_status": prelaunch_clearance.get(
            "status", "missing"
        ),
        "prelaunch_clearance_rehearsal_ready": (
            prelaunch_clearance.get("status")
            == EXPECTED_PRELAUNCH_CLEARANCE_REHEARSAL_STATUS
        ),
        "prelaunch_clearance_rehearsal_current_prelaunch_blocker_count": (
            prelaunch_clearance.get("current_prelaunch_blocker_count", "missing")
        ),
        "resource_approval_request_status": resource_request.get("status", "missing"),
        "current_launch_blocker_count": len(current_blockers),
        "current_launch_blockers": current_blockers,
        "current_prelaunch_blocker_count": len(current_prelaunch_blockers),
        "current_prelaunch_blockers": current_prelaunch_blockers,
        "current_postrun_promotion_blocker_count": len(
            current_postrun_promotion_blockers
        ),
        "current_postrun_promotion_blockers": current_postrun_promotion_blockers,
        "blocker_phase_counts": prelaunch.get(
            "blocker_phase_counts",
            {
                "prelaunch": len(current_prelaunch_blockers),
                "postrun_promotion": len(current_postrun_promotion_blockers),
            },
        ),
        "refusal_reason": "prelaunch_clearance_blocked",
        "clearance_required_before_execution": [
            "explicit_resource_budget_approved",
            "resource_approval_granted",
            "prelaunch_clearance_granted",
            "final_bound_adapter_contracts_ready",
            "final_runtime_binding_capture_ready",
            "final_binding_evidence_ready_after_real_runs",
            "final_solver_provenance_ready_after_real_runs",
            "manifest_points_to_final_outputs_after_real_runs",
        ],
        "cases": selected_cases,
    }


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "case_id",
        "serial_order",
        "planned_run_dir",
        "input_deck_path",
        "seed_schedule_path",
        "final_solver_provenance_path",
        "serial_execute_command",
        "current_command_status",
        "launch_allowed",
        "launch_transaction_id",
        "launch_transaction_status",
        "launch_transaction_allowed_now",
        "launch_transaction_attempted",
        "launch_transaction_journal_dir",
        "launch_blockers",
        "prelaunch_blockers",
        "postrun_promotion_blockers",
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
            writer.writerow(flat)


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Final Scan Launch Controller",
        "",
        "Generated by `scripts/gourbin_final_scan_launch_controller.py`.",
        "",
        "This is a fail-closed serial controller. It does not approve resources,",
        "launch WarpX, allocate simulation arrays, or write final solver provenance.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Scope: `{payload['scope']}`.",
        f"- Selected cases: `{payload['selected_case_count']}`.",
        f"- Controller ready: `{payload['controller_ready']}`.",
        f"- Execute requested: `{payload['execute_requested']}`.",
        f"- Execution attempted: `{payload['execution_attempted']}`.",
        f"- Execution refused: `{payload['execution_refused']}`.",
        f"- Launch allowed: `{payload['launch_allowed']}`.",
        f"- Max concurrent cases: `{payload['max_concurrent_cases']}`.",
        f"- Launch transaction contract ready: `{payload['launch_transaction_contract_ready']}`.",
        f"- Launch transactions: `{payload['launch_transaction_count']}`.",
        f"- Launch transactions allowed now: `{payload['launch_transaction_allowed_now_count']}`.",
        f"- Launch transactions attempted: `{payload['launch_transaction_attempted_count']}`.",
        f"- Launch transaction journal root: `{payload['launch_transaction_journal_root']}`.",
        f"- Current launch blockers: `{payload['current_launch_blocker_count']}`.",
        f"- Current prelaunch blockers: `{payload['current_prelaunch_blocker_count']}`.",
        f"- Current post-run promotion blockers: `{payload['current_postrun_promotion_blocker_count']}`.",
        f"- Prelaunch-clearance rehearsal ready: `{payload['prelaunch_clearance_rehearsal_ready']}`.",
        f"- Rehearsal prelaunch blockers: `{payload['prelaunch_clearance_rehearsal_current_prelaunch_blocker_count']}`.",
        "",
        "## Cases",
        "",
        "| Order | Case | Transaction | Launch Allowed | Command Status |",
        "| ---: | --- | --- | ---: | --- |",
    ]
    for case in payload["cases"]:
        lines.append(
            f"| `{case['serial_order']}` | `{case['case_id']}` | "
            f"`{case['launch_transaction_id']}` | "
            f"`{case['launch_allowed']}` | `{case['current_command_status']}` |"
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
    parser.add_argument("--prelaunch-audit", type=Path, default=DEFAULT_PRELAUNCH_AUDIT)
    parser.add_argument(
        "--prelaunch-clearance-rehearsal",
        type=Path,
        default=DEFAULT_PRELAUNCH_CLEARANCE_REHEARSAL,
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
    parser.add_argument("--case-id", default="all")
    parser.add_argument("--max-concurrent-cases", type=int, default=1)
    parser.add_argument("--execute", action="store_true")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    payload = build_payload(args)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    json_path = args.output_dir / "final_scan_launch_controller.json"
    csv_path = args.output_dir / "final_scan_launch_controller.csv"
    md_path = args.output_dir / "final_scan_launch_controller.md"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_csv(csv_path, payload["cases"])
    write_markdown(md_path, payload)
    print(
        "Wrote final scan launch controller; "
        f"status={payload['status']} selected_cases={payload['selected_case_count']} "
        "launch_allowed=False"
    )
    if payload["status"] == FAILED_STATUS:
        raise SystemExit(1)
    if args.execute:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
