"""Fail-closed post-run validation controller for Gourbin final paper runs.

This controller defines the ordered validation and promotion-audit steps that
must run after real final paper outputs exist. In the current workspace it
refuses execution because the final scan launch controller has not started any
final run, no final-solver provenance files exist, and zero paper runs are
validated.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_LAUNCH_CONTROLLER = (
    ROOT / "runs_gourbin_2024" / "final_scan_launch_controller.json"
)
DEFAULT_RUN_VALIDATION = ROOT / "runs_gourbin_2024" / "run_validation_report.json"
DEFAULT_PROVENANCE_WRITE_GUARD = (
    ROOT / "runs_gourbin_2024" / "final_solver_provenance_write_guard.json"
)
DEFAULT_PROVENANCE_VALIDATION = (
    ROOT / "runs_gourbin_2024" / "final_solver_provenance_validation.json"
)
DEFAULT_PROMOTION_GUARD = (
    ROOT / "runs_gourbin_2024" / "final_validator_promotion_guard.json"
)
DEFAULT_PROMOTION_AUDIT = (
    ROOT / "runs_gourbin_2024" / "final_promotion_readiness_audit.json"
)
DEFAULT_OUTCOME_CLASSIFICATION = (
    ROOT / "runs_gourbin_2024" / "independent_outcome_classification.json"
)
DEFAULT_OUTPUT_DIR = ROOT / "runs_gourbin_2024"

READY_REFUSED_STATUS = (
    "final_postrun_validation_controller_ready_refused_final_runs_missing"
)
FAILED_STATUS = "final_postrun_validation_controller_failed"
SCOPE = "postrun_validation_controller_only_not_final_promotion"
PROMOTION_AUDIT_READY_STATUSES = {
    "final_promotion_readiness_audit_ready_final_solver_provenance_missing",
    (
        "final_promotion_readiness_audit_ready_final_solver_provenance_and_"
        "physics_evidence_missing"
    ),
}


PIPELINE_STEPS = [
    {
        "step_id": "validate_final_run_outputs",
        "command": "python scripts\\validate_gourbin_final_runs.py",
        "required_before_promotion": True,
        "writes_promotion": False,
        "expected_current_status": "fail",
    },
    {
        "step_id": "guard_final_solver_provenance_write",
        "command": "python scripts\\generate_gourbin_final_solver_provenance_write_guard.py",
        "required_before_promotion": True,
        "writes_promotion": False,
        "expected_current_status": (
            "final_solver_provenance_write_guard_ready_refused_final_runs_missing"
        ),
    },
    {
        "step_id": "validate_final_solver_provenance",
        "command": "python scripts\\validate_gourbin_final_solver_provenance.py",
        "required_before_promotion": True,
        "writes_promotion": False,
        "expected_current_status": (
            "final_solver_provenance_validation_ready_missing_final_solver_evidence"
        ),
    },
    {
        "step_id": "guard_status_only_manifest_promotion",
        "command": "python scripts\\generate_gourbin_final_validator_promotion_guard.py",
        "required_before_promotion": True,
        "writes_promotion": False,
        "expected_current_status": (
            "final_validator_promotion_guard_ready_status_only_promotion_refused"
        ),
    },
    {
        "step_id": "audit_final_promotion_readiness",
        "command": "python scripts\\gourbin_final_promotion_readiness_audit.py",
        "required_before_promotion": True,
        "writes_promotion": False,
        "expected_current_status": "one_of:"
        + ",".join(sorted(PROMOTION_AUDIT_READY_STATUSES)),
    },
    {
        "step_id": "classify_independent_outcome",
        "command": "python scripts\\classify_gourbin_candidate_outcome.py",
        "required_before_promotion": True,
        "writes_promotion": False,
        "expected_current_status": "not_evaluable",
    },
    {
        "step_id": "refresh_verification_report",
        "command": "python scripts\\gourbin_reproduction_report.py",
        "required_before_promotion": True,
        "writes_promotion": False,
        "expected_current_status": "report_refresh_required_after_real_runs",
    },
    {
        "step_id": "refresh_code_bundle",
        "command": "python scripts\\generate_gourbin_code_bundle.py",
        "required_before_promotion": False,
        "writes_promotion": False,
        "expected_current_status": "bundle_refresh_required_after_report",
    },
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


def promotion_accounting_ok(payload: dict[str, Any]) -> bool:
    case_count = int_value(payload.get("case_count"), -1)
    final_physics_ready_count = int_value(
        payload.get("final_physics_evidence_ready_count"), -1
    )
    final_physics_missing_count = int_value(
        payload.get("final_physics_evidence_missing_count"), -1
    )
    final_physics_state_ok = (
        case_count == 9
        and final_physics_ready_count in {0, case_count}
        and final_physics_ready_count + final_physics_missing_count == case_count
    )
    return (
        case_count == 9
        and int_value(payload.get("artifact_contract_ready_count"), -1) == 9
        and final_physics_state_ok
        and payload.get("status") in PROMOTION_AUDIT_READY_STATUSES
        and int_value(payload.get("final_solver_provenance_ready_count"), -1) == 0
        and int_value(payload.get("manifest_status_not_passed_count"), -1) == 9
        and int_value(payload.get("only_expected_blocker_count"), -1) == 9
        and payload.get("auto_promotion_allowed") is False
        and not payload.get("nonexpected_blocker_cases")
    )


def current_status_for_step(
    step_id: str,
    run_validation: dict[str, Any],
    provenance_write_guard: dict[str, Any],
    provenance_validation: dict[str, Any],
    promotion_guard: dict[str, Any],
    promotion_audit: dict[str, Any],
    outcome_classification: dict[str, Any],
) -> str:
    if step_id == "validate_final_run_outputs":
        return str(run_validation.get("status", "missing"))
    if step_id == "guard_final_solver_provenance_write":
        return str(provenance_write_guard.get("status", "missing"))
    if step_id == "validate_final_solver_provenance":
        return str(provenance_validation.get("status", "missing"))
    if step_id == "guard_status_only_manifest_promotion":
        return str(promotion_guard.get("status", "missing"))
    if step_id == "audit_final_promotion_readiness":
        return str(promotion_audit.get("status", "missing"))
    if step_id == "classify_independent_outcome":
        return str(outcome_classification.get("final_claim_decision_class", "missing"))
    return "not_run_in_controller"


def pipeline_records(
    run_validation: dict[str, Any],
    provenance_write_guard: dict[str, Any],
    provenance_validation: dict[str, Any],
    promotion_guard: dict[str, Any],
    promotion_audit: dict[str, Any],
    outcome_classification: dict[str, Any],
) -> list[dict[str, Any]]:
    records: list[dict[str, Any]] = []
    for index, step in enumerate(PIPELINE_STEPS, start=1):
        current_status = current_status_for_step(
            str(step["step_id"]),
            run_validation,
            provenance_write_guard,
            provenance_validation,
            promotion_guard,
            promotion_audit,
            outcome_classification,
        )
        records.append(
            {
                "step_id": step["step_id"],
                "serial_order": index,
                "command": step["command"],
                "current_status": current_status,
                "expected_current_status": step["expected_current_status"],
                "required_before_promotion": step["required_before_promotion"],
                "writes_promotion": step["writes_promotion"],
                "execution_allowed_now": False,
            }
        )
    return records


def build_case_records(
    launch_controller: dict[str, Any],
    run_validation: dict[str, Any],
    provenance_validation: dict[str, Any],
    promotion_audit: dict[str, Any],
) -> list[dict[str, Any]]:
    validation_by_case = {
        str(case.get("case_id")): case for case in run_validation.get("runs", [])
    }
    provenance_by_case = {
        str(case.get("case_id")): case
        for case in provenance_validation.get("cases", [])
    }
    promotion_by_case = {
        str(case.get("case_id")): case for case in promotion_audit.get("cases", [])
    }
    cases: list[dict[str, Any]] = []
    for launch_case in launch_controller.get("cases", []):
        case_id = str(launch_case.get("case_id", "missing"))
        validation_case = validation_by_case.get(case_id, {})
        provenance_case = provenance_by_case.get(case_id, {})
        promotion_case = promotion_by_case.get(case_id, {})
        cases.append(
            {
                "case_id": case_id,
                "serial_order": launch_case.get("serial_order"),
                "planned_run_dir": launch_case.get("planned_run_dir", ""),
                "final_solver_provenance_path": launch_case.get(
                    "final_solver_provenance_path", ""
                ),
                "launch_allowed": False,
                "postrun_validation_allowed_now": False,
                "final_run_validation_status": validation_case.get(
                    "validation_status", "missing"
                ),
                "final_solver_provenance_ready": provenance_case.get(
                    "final_solver_provenance_ready", False
                ),
                "can_promote_now": promotion_case.get("can_promote_now", False),
                "promotion_blockers": promotion_case.get("promotion_blockers", []),
            }
        )
    return cases


def validation_errors(
    launch_controller: dict[str, Any],
    run_validation: dict[str, Any],
    provenance_write_guard: dict[str, Any],
    provenance_validation: dict[str, Any],
    promotion_guard: dict[str, Any],
    promotion_audit: dict[str, Any],
    outcome_classification: dict[str, Any],
    cases: list[dict[str, Any]],
) -> list[str]:
    errors: list[str] = []
    if launch_controller.get("status") != (
        "final_scan_launch_controller_ready_refused_prelaunch_blocked"
    ):
        errors.append("final_scan_launch_controller_status_unexpected")
    if launch_controller.get("launch_allowed") is not False:
        errors.append("final_scan_launch_controller_launch_allowed")
    if run_validation.get("status") != "fail":
        errors.append("run_validation_not_currently_failed")
    if int_value(run_validation.get("run_count"), -1) != 9:
        errors.append("run_validation_case_count_not_9")
    if int_value(run_validation.get("validated_run_count"), -1) != 0:
        errors.append("validated_run_count_not_0")
    if provenance_write_guard.get("status") != (
        "final_solver_provenance_write_guard_ready_refused_final_runs_missing"
    ):
        errors.append("provenance_write_guard_status_unexpected")
    if provenance_write_guard.get("would_write_final_solver_provenance") is not False:
        errors.append("provenance_write_guard_would_write")
    if provenance_write_guard.get("manifest_final_solver_provenance_files_written") is not False:
        errors.append("provenance_write_guard_writes_manifest_provenance")
    if int_value(provenance_write_guard.get("write_allowed_case_count"), -1) != 0:
        errors.append("provenance_write_guard_write_allowed_cases")
    if int_value(
        provenance_write_guard.get("existing_target_final_solver_provenance_count"),
        -1,
    ) != 0:
        errors.append("provenance_write_guard_target_files_exist")
    if provenance_validation.get("status") != (
        "final_solver_provenance_validation_ready_missing_final_solver_evidence"
    ):
        errors.append("provenance_validation_status_unexpected")
    if int_value(provenance_validation.get("final_solver_provenance_ready_count"), -1) != 0:
        errors.append("final_solver_provenance_ready_count_not_0")
    if int_value(provenance_validation.get("provenance_file_missing_count"), -1) != 9:
        errors.append("provenance_file_missing_count_not_9")
    if promotion_guard.get("status") != (
        "final_validator_promotion_guard_ready_status_only_promotion_refused"
    ):
        errors.append("promotion_guard_status_unexpected")
    if promotion_guard.get("manifest_was_modified") is not False:
        errors.append("promotion_guard_modified_manifest")
    if promotion_guard.get("writes_manifest") is not False:
        errors.append("promotion_guard_writes_manifest")
    if promotion_guard.get("writes_final_solver_provenance") is not False:
        errors.append("promotion_guard_writes_final_solver_provenance")
    if promotion_guard.get("promotes_runs") is not False:
        errors.append("promotion_guard_promotes_runs")
    if int_value(
        promotion_guard.get("validated_run_count_after_status_only_mutation"), -1
    ) != 0:
        errors.append("promotion_guard_validates_status_only_runs")
    if int_value(promotion_guard.get("provenance_blocked_case_count"), -1) != 9:
        errors.append("promotion_guard_provenance_block_count_not_9")
    if int_value(
        promotion_guard.get("physics_evidence_blocked_case_count"), -1
    ) not in {0, 9}:
        errors.append("promotion_guard_physics_evidence_block_count_not_0_or_9")
    if not promotion_accounting_ok(promotion_audit):
        errors.append("promotion_audit_accounting_unexpected")
    if outcome_classification.get("classification_scope") != (
        "post_run_candidate_interpretation_not_promotion"
    ):
        errors.append("outcome_classification_scope_unexpected")
    if outcome_classification.get("final_claim_decision_class") != "not_evaluable":
        errors.append("final_claim_decision_not_not_evaluable")
    if len(cases) != 9:
        errors.append("postrun_case_count_not_9")
    if any(case.get("postrun_validation_allowed_now") is not False for case in cases):
        errors.append("postrun_case_validation_allowed_now")
    if any(case.get("can_promote_now") is not False for case in cases):
        errors.append("postrun_case_can_promote_now")
    return errors


def build_payload(args: argparse.Namespace) -> dict[str, Any]:
    launch_controller = load_json(args.launch_controller)
    run_validation = load_json(args.run_validation)
    provenance_write_guard = load_json(args.provenance_write_guard)
    provenance_validation = load_json(args.provenance_validation)
    promotion_guard = load_json(args.promotion_guard)
    promotion_audit = load_json(args.promotion_audit)
    outcome_classification = load_json(args.outcome_classification)
    cases = build_case_records(
        launch_controller,
        run_validation,
        provenance_validation,
        promotion_audit,
    )
    steps = pipeline_records(
        run_validation,
        provenance_write_guard,
        provenance_validation,
        promotion_guard,
        promotion_audit,
        outcome_classification,
    )
    errors = validation_errors(
        launch_controller,
        run_validation,
        provenance_write_guard,
        provenance_validation,
        promotion_guard,
        promotion_audit,
        outcome_classification,
        cases,
    )
    controller_ready = not errors
    return {
        "description": "Fail-closed post-run validation controller for Gourbin 2024 final paper runs.",
        "generated_by": "scripts/gourbin_final_postrun_validation_controller.py",
        "status": READY_REFUSED_STATUS if controller_ready else FAILED_STATUS,
        "scope": SCOPE,
        "launch_controller_path": workspace_path(args.launch_controller),
        "run_validation_path": workspace_path(args.run_validation),
        "provenance_write_guard_path": workspace_path(args.provenance_write_guard),
        "provenance_validation_path": workspace_path(args.provenance_validation),
        "promotion_guard_path": workspace_path(args.promotion_guard),
        "promotion_audit_path": workspace_path(args.promotion_audit),
        "outcome_classification_path": workspace_path(args.outcome_classification),
        "case_count": len(cases),
        "pipeline_step_count": len(steps),
        "validation_error_count": len(errors),
        "validation_errors": errors,
        "controller_ready": controller_ready,
        "execute_requested": args.execute,
        "execution_attempted": False,
        "execution_refused": True,
        "expected_exit_code_if_execute_requested": 2,
        "postrun_validation_allowed_now": False,
        "launch_allowed": False,
        "would_start_warpx": False,
        "would_allocate_simulation_arrays": False,
        "would_write_final_solver_provenance": False,
        "provenance_write_guard_status": provenance_write_guard.get(
            "status", "missing"
        ),
        "provenance_write_guard_write_allowed_count": provenance_write_guard.get(
            "write_allowed_case_count", "missing"
        ),
        "provenance_write_guard_existing_target_count": provenance_write_guard.get(
            "existing_target_final_solver_provenance_count", "missing"
        ),
        "would_promote_manifest": False,
        "auto_promotion_allowed": False,
        "final_run_validated_count": run_validation.get("validated_run_count"),
        "final_solver_provenance_ready_count": provenance_validation.get(
            "final_solver_provenance_ready_count"
        ),
        "provenance_file_missing_count": provenance_validation.get(
            "provenance_file_missing_count"
        ),
        "status_only_promotion_guard_status": promotion_guard.get(
            "status", "missing"
        ),
        "status_only_promotion_guard_validated_count": promotion_guard.get(
            "validated_run_count_after_status_only_mutation", "missing"
        ),
        "status_only_promotion_guard_provenance_blocked_count": promotion_guard.get(
            "provenance_blocked_case_count", "missing"
        ),
        "status_only_promotion_guard_physics_evidence_blocked_count": (
            promotion_guard.get("physics_evidence_blocked_case_count", "missing")
        ),
        "manifest_status_not_passed_count": promotion_audit.get(
            "manifest_status_not_passed_count"
        ),
        "final_claim_decision_class": outcome_classification.get(
            "final_claim_decision_class", "missing"
        ),
        "refusal_reason": "final_run_outputs_and_provenance_missing",
        "pipeline_steps": steps,
        "cases": cases,
    }


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "step_id",
        "serial_order",
        "command",
        "current_status",
        "expected_current_status",
        "required_before_promotion",
        "writes_promotion",
        "execution_allowed_now",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({name: row.get(name, "") for name in fieldnames})


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Final Post-Run Validation Controller",
        "",
        "Generated by `scripts/gourbin_final_postrun_validation_controller.py`.",
        "",
        "This is a fail-closed post-run controller. It does not launch WarpX,",
        "allocate simulation arrays, write final solver provenance, or promote",
        "the manifest.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Scope: `{payload['scope']}`.",
        f"- Case count: `{payload['case_count']}`.",
        f"- Pipeline steps: `{payload['pipeline_step_count']}`.",
        f"- Controller ready: `{payload['controller_ready']}`.",
        f"- Execute requested: `{payload['execute_requested']}`.",
        f"- Execution attempted: `{payload['execution_attempted']}`.",
        f"- Execution refused: `{payload['execution_refused']}`.",
        f"- Post-run validation allowed now: `{payload['postrun_validation_allowed_now']}`.",
        f"- Final run validated count: `{payload['final_run_validated_count']}`.",
        f"- Provenance write guard: `{payload['provenance_write_guard_status']}`.",
        f"- Provenance write-allowed cases: `{payload['provenance_write_guard_write_allowed_count']}`.",
        f"- Final solver provenance ready count: `{payload['final_solver_provenance_ready_count']}`.",
        f"- Status-only promotion guard: `{payload['status_only_promotion_guard_status']}`.",
        f"- Status-only guard validated runs: `{payload['status_only_promotion_guard_validated_count']}`.",
        f"- Status-only guard physics-evidence blocked runs: `{payload['status_only_promotion_guard_physics_evidence_blocked_count']}`.",
        f"- Final claim decision class: `{payload['final_claim_decision_class']}`.",
        "",
        "## Pipeline",
        "",
        "| Order | Step | Current Status | Command |",
        "| ---: | --- | --- | --- |",
    ]
    for step in payload["pipeline_steps"]:
        lines.append(
            f"| `{step['serial_order']}` | `{step['step_id']}` | "
            f"`{step['current_status']}` | `{step['command']}` |"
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
        "--launch-controller",
        type=Path,
        default=DEFAULT_LAUNCH_CONTROLLER,
    )
    parser.add_argument("--run-validation", type=Path, default=DEFAULT_RUN_VALIDATION)
    parser.add_argument(
        "--provenance-write-guard",
        type=Path,
        default=DEFAULT_PROVENANCE_WRITE_GUARD,
    )
    parser.add_argument(
        "--provenance-validation",
        type=Path,
        default=DEFAULT_PROVENANCE_VALIDATION,
    )
    parser.add_argument(
        "--promotion-guard",
        type=Path,
        default=DEFAULT_PROMOTION_GUARD,
    )
    parser.add_argument("--promotion-audit", type=Path, default=DEFAULT_PROMOTION_AUDIT)
    parser.add_argument(
        "--outcome-classification",
        type=Path,
        default=DEFAULT_OUTCOME_CLASSIFICATION,
    )
    parser.add_argument("--execute", action="store_true")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    payload = build_payload(args)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    json_path = args.output_dir / "final_postrun_validation_controller.json"
    csv_path = args.output_dir / "final_postrun_validation_controller.csv"
    md_path = args.output_dir / "final_postrun_validation_controller.md"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_csv(csv_path, payload["pipeline_steps"])
    write_markdown(md_path, payload)
    print(
        "Wrote final post-run validation controller; "
        f"status={payload['status']} steps={payload['pipeline_step_count']} "
        "postrun_validation_allowed=False"
    )
    if payload["status"] == FAILED_STATUS:
        raise SystemExit(1)
    if args.execute:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
