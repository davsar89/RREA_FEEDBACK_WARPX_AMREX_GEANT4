"""Generate a fail-closed final dispatch confirmation guard.

This guard is intentionally separate from the resource admission guard. Resource
admission says a final run could fit the approved local budget; dispatch
confirmation is the last explicit human acknowledgement that the final
paper-run command may be attempted. This script writes a template and a guard
ledger only. It never launches WarpX, allocates simulation arrays, writes final
solver provenance, or promotes run manifests.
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
DEFAULT_RESOURCE_ADMISSION_GUARD = (
    ROOT / "runs_gourbin_2024" / "final_resource_admission_guard.json"
)
DEFAULT_CONFIRMATION_TOKEN = (
    ROOT / "runs_gourbin_2024" / "final_dispatch_confirmation_token.json"
)
DEFAULT_OUTPUT_DIR = ROOT / "runs_gourbin_2024"

REFUSED_STATUS = "final_dispatch_confirmation_guard_ready_refused_no_token_not_final_runs"
CONFIRMED_STATUS = "final_dispatch_confirmation_guard_confirmed_not_launched"
FAILED_STATUS = "final_dispatch_confirmation_guard_failed"
SCOPE = "dispatch_confirmation_guard_only_not_execution_not_final_promotion"
PLAN_READY_STATUS = "final_run_execution_plan_ready_not_executed"
RESOURCE_ADMITTED_STATUS = "final_resource_admission_guard_admitted_not_launched"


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


def token_schema(plan: dict[str, Any]) -> dict[str, Any]:
    return {
        "dispatch_confirmation_id": "gourbin_2024_final_paper_dispatch_v1",
        "confirmation_scope": "gourbin_2024_final_paper_runs_serial_all_9_cases",
        "real_run_dispatch_confirmed_field": "real_run_dispatch_confirmed",
        "real_run_dispatch_confirmed_required_value": True,
        "confirmed_by": "nonempty confirmer name",
        "confirmation_date_utc": "ISO-8601 timestamp",
        "confirmed_execution_mode": "final_paper_run",
        "confirmed_case_count": int_value(plan.get("case_count"), 0),
        "acknowledges_resource_admission_required": True,
        "acknowledges_warpx_final_run_may_start": True,
        "acknowledges_no_single_real_electron_expansion": True,
        "acknowledges_postrun_validation_required": True,
        "acknowledges_final_binding_evidence_created_after_dispatch": True,
    }


def template_token_payload(plan: dict[str, Any]) -> dict[str, Any]:
    schema = token_schema(plan)
    return {
        "dispatch_confirmation_id": schema["dispatch_confirmation_id"],
        "confirmation_scope": schema["confirmation_scope"],
        "real_run_dispatch_confirmed": False,
        "confirmed_by": "",
        "confirmation_date_utc": "",
        "confirmed_execution_mode": "final_paper_run",
        "confirmed_case_count": int_value(plan.get("case_count"), 0),
        "acknowledges_resource_admission_required": False,
        "acknowledges_warpx_final_run_may_start": False,
        "acknowledges_no_single_real_electron_expansion": False,
        "acknowledges_postrun_validation_required": False,
        "acknowledges_final_binding_evidence_created_after_dispatch": False,
    }


def unchanged_template_validation_errors(token: dict[str, Any]) -> list[str]:
    errors: list[str] = []
    if token.get("real_run_dispatch_confirmed") is not True:
        errors.append("dispatch_confirmation_not_confirmed")
    if not str(token.get("confirmed_by", "")).strip():
        errors.append("dispatch_confirmation_confirmed_by_missing")
    if not str(token.get("confirmation_date_utc", "")).strip():
        errors.append("dispatch_confirmation_date_missing")
    if token.get("acknowledges_resource_admission_required") is not True:
        errors.append("dispatch_confirmation_resource_admission_not_acknowledged")
    if token.get("acknowledges_warpx_final_run_may_start") is not True:
        errors.append("dispatch_confirmation_warpx_start_not_acknowledged")
    if token.get("acknowledges_no_single_real_electron_expansion") is not True:
        errors.append("dispatch_confirmation_macro_policy_not_acknowledged")
    if token.get("acknowledges_postrun_validation_required") is not True:
        errors.append("dispatch_confirmation_postrun_validation_not_acknowledged")
    if (
        token.get("acknowledges_final_binding_evidence_created_after_dispatch")
        is not True
    ):
        errors.append("dispatch_confirmation_binding_evidence_not_acknowledged")
    return errors


def validate_token(
    token: dict[str, Any],
    *,
    token_present: bool,
    plan: dict[str, Any],
    resource_guard: dict[str, Any],
) -> tuple[bool, list[str]]:
    if not token_present:
        return False, ["dispatch_confirmation_token_missing"]
    errors: list[str] = []
    schema = token_schema(plan)
    if token.get("dispatch_confirmation_id") != schema["dispatch_confirmation_id"]:
        errors.append("dispatch_confirmation_id_mismatch")
    if token.get("confirmation_scope") != schema["confirmation_scope"]:
        errors.append("dispatch_confirmation_scope_mismatch")
    if token.get("real_run_dispatch_confirmed") is not True:
        errors.append("dispatch_confirmation_not_confirmed")
    if not str(token.get("confirmed_by", "")).strip():
        errors.append("dispatch_confirmation_confirmed_by_missing")
    if not str(token.get("confirmation_date_utc", "")).strip():
        errors.append("dispatch_confirmation_date_missing")
    if token.get("confirmed_execution_mode") != "final_paper_run":
        errors.append("dispatch_confirmation_execution_mode_mismatch")
    if int_value(token.get("confirmed_case_count"), -1) != int_value(
        plan.get("case_count"), -2
    ):
        errors.append("dispatch_confirmation_case_count_mismatch")
    if token.get("acknowledges_resource_admission_required") is not True:
        errors.append("dispatch_confirmation_resource_admission_not_acknowledged")
    if token.get("acknowledges_warpx_final_run_may_start") is not True:
        errors.append("dispatch_confirmation_warpx_start_not_acknowledged")
    if token.get("acknowledges_no_single_real_electron_expansion") is not True:
        errors.append("dispatch_confirmation_macro_policy_not_acknowledged")
    if token.get("acknowledges_postrun_validation_required") is not True:
        errors.append("dispatch_confirmation_postrun_validation_not_acknowledged")
    if (
        token.get("acknowledges_final_binding_evidence_created_after_dispatch")
        is not True
    ):
        errors.append("dispatch_confirmation_binding_evidence_not_acknowledged")
    if resource_guard.get("resource_admission_allowed") is not True:
        errors.append("resource_admission_not_allowed_for_dispatch_confirmation")
    if resource_guard.get("status") != RESOURCE_ADMITTED_STATUS:
        errors.append("resource_admission_guard_not_admitted")
    return not errors, errors


def validate_inputs(plan: dict[str, Any], resource_guard: dict[str, Any]) -> list[str]:
    errors: list[str] = []
    if plan.get("status") != PLAN_READY_STATUS:
        errors.append("final_run_execution_plan_not_ready")
    if int_value(plan.get("case_count"), -1) != 9:
        errors.append("final_run_execution_plan_case_count_not_9")
    if plan.get("launch_allowed") is not False:
        errors.append("final_run_execution_plan_launch_allowed")
    if plan.get("would_start_warpx") is True:
        errors.append("final_run_execution_plan_would_start_warpx")
    if plan.get("single_real_electron_records_allowed") is not False:
        errors.append("final_run_execution_plan_single_real_electrons_allowed")
    if not resource_guard:
        errors.append("resource_admission_guard_missing")
    return errors


def build_cases(plan: dict[str, Any], confirmed: bool) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for case in plan.get("cases", []):
        rows.append(
            {
                "case_id": case.get("case_id", "missing"),
                "real_run_confirmation_required": True,
                "real_run_confirmation_present": confirmed,
                "dispatch_confirmation_allowed": confirmed,
                "launch_allowed": False,
                "would_start_warpx": False,
                "would_allocate_simulation_arrays": False,
                "would_write_final_solver_provenance": False,
                "would_promote_manifest": False,
                "final_run_validated": False,
                "planned_run_dir": case.get("planned_run_dir", ""),
                "guarded_final_paper_execute_command": case.get(
                    "guarded_final_paper_execute_command", ""
                ),
            }
        )
    return rows


def build_payload(args: argparse.Namespace) -> dict[str, Any]:
    plan = load_json(args.final_run_execution_plan)
    resource_guard = load_json(args.resource_admission_guard)
    token_present = args.confirmation_token.exists()
    token = load_json(args.confirmation_token)
    input_errors = validate_inputs(plan, resource_guard)
    token_valid, token_errors = validate_token(
        token,
        token_present=token_present,
        plan=plan,
        resource_guard=resource_guard,
    )
    validation_errors = list(input_errors)
    if token_present:
        validation_errors.extend(token_errors)

    confirmed = token_present and token_valid and not validation_errors
    if confirmed:
        status = CONFIRMED_STATUS
    elif not token_present and not input_errors:
        status = REFUSED_STATUS
    else:
        status = FAILED_STATUS

    template_path = args.output_dir / "final_dispatch_confirmation_token_template.json"
    template = template_token_payload(plan)
    unchanged_errors = unchanged_template_validation_errors(template)
    if not unchanged_errors:
        validation_errors.append("unchanged_dispatch_confirmation_template_valid")

    cases = build_cases(plan, confirmed)
    if len(cases) != 9:
        validation_errors.append("dispatch_confirmation_case_count_not_9")
        status = FAILED_STATUS

    return {
        "description": "Fail-closed dispatch confirmation guard for Gourbin 2024 final paper runs.",
        "generated_by": "scripts/generate_gourbin_final_dispatch_confirmation_guard.py",
        "status": status,
        "scope": SCOPE,
        "final_run_execution_plan_path": workspace_path(args.final_run_execution_plan),
        "resource_admission_guard_path": workspace_path(args.resource_admission_guard),
        "template_path": workspace_path(template_path),
        "actual_confirmation_token_path": workspace_path(args.confirmation_token),
        "dispatch_confirmation_token_present": token_present,
        "dispatch_confirmation_token_valid": token_valid if token_present else False,
        "dispatch_confirmation_token_validation_errors": token_errors,
        "required_dispatch_confirmation_token_schema": token_schema(plan),
        "template_token_payload": template,
        "template_is_confirmation": False,
        "template_writes_actual_confirmation_token": False,
        "unchanged_template_would_validate": False,
        "unchanged_template_validation_errors": unchanged_errors,
        "case_count": len(cases),
        "validation_error_count": len(validation_errors),
        "validation_errors": validation_errors,
        "real_run_confirmation_required": True,
        "real_run_confirmation_present": confirmed,
        "dispatch_confirmation_allowed": confirmed,
        "dispatch_confirmation_refused": not confirmed,
        "refusal_reason": "" if confirmed else "dispatch_confirmation_token_missing",
        "resource_admission_guard_status": resource_guard.get("status", "missing"),
        "resource_admission_allowed": resource_guard.get(
            "resource_admission_allowed", False
        ),
        "launch_allowed": False,
        "would_start_warpx": False,
        "would_allocate_simulation_arrays": False,
        "would_write_final_solver_provenance": False,
        "would_promote_manifest": False,
        "final_particle_grid_bound": False,
        "final_run_validated": False,
        "single_real_electron_records_allowed": False,
        "cases": cases,
    }


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "case_id",
        "real_run_confirmation_required",
        "real_run_confirmation_present",
        "dispatch_confirmation_allowed",
        "launch_allowed",
        "would_start_warpx",
        "would_allocate_simulation_arrays",
        "would_write_final_solver_provenance",
        "would_promote_manifest",
        "final_run_validated",
        "planned_run_dir",
        "guarded_final_paper_execute_command",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({name: row.get(name, "") for name in fieldnames})


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Final Dispatch Confirmation Guard",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Token present: `{payload['dispatch_confirmation_token_present']}`.",
        f"- Dispatch confirmation allowed: `{payload['dispatch_confirmation_allowed']}`.",
        f"- Resource admission allowed: `{payload['resource_admission_allowed']}`.",
        f"- Launch allowed: `{payload['launch_allowed']}`.",
        f"- Would start WarpX: `{payload['would_start_warpx']}`.",
        f"- Case count: `{payload['case_count']}`.",
        f"- Validation errors: `{payload['validation_error_count']}`.",
        "",
        "## Cases",
        "",
        "| Case | Confirmation present | Launch allowed |",
        "| --- | --- | --- |",
    ]
    for case in payload["cases"]:
        lines.append(
            f"| `{case['case_id']}` | `{case['real_run_confirmation_present']}` | "
            f"`{case['launch_allowed']}` |"
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_outputs(args: argparse.Namespace, payload: dict[str, Any]) -> None:
    args.output_dir.mkdir(parents=True, exist_ok=True)
    (args.output_dir / "final_dispatch_confirmation_guard.json").write_text(
        json.dumps(payload, indent=2) + "\n",
        encoding="utf-8",
    )
    (args.output_dir / "final_dispatch_confirmation_token_template.json").write_text(
        json.dumps(payload["template_token_payload"], indent=2) + "\n",
        encoding="utf-8",
    )
    write_csv(args.output_dir / "final_dispatch_confirmation_guard.csv", payload["cases"])
    write_markdown(
        args.output_dir / "final_dispatch_confirmation_guard.md",
        payload,
    )


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--final-run-execution-plan",
        type=Path,
        default=DEFAULT_FINAL_RUN_EXECUTION_PLAN,
    )
    parser.add_argument(
        "--resource-admission-guard",
        type=Path,
        default=DEFAULT_RESOURCE_ADMISSION_GUARD,
    )
    parser.add_argument(
        "--confirmation-token",
        type=Path,
        default=DEFAULT_CONFIRMATION_TOKEN,
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    payload = build_payload(args)
    write_outputs(args, payload)
    print(
        "Wrote final dispatch confirmation guard; "
        f"status={payload['status']} "
        f"confirmed={payload['dispatch_confirmation_allowed']} "
        f"launch={payload['launch_allowed']}"
    )


if __name__ == "__main__":
    main()
