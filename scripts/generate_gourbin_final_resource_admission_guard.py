"""Generate a fail-closed resource admission guard for final paper runs.

This script does not approve resources, launch WarpX, allocate simulation
arrays, or write final-solver provenance.  It checks whether a separate
user-supplied approval token exists and matches the current RAM/disk request.
By default no token exists, so the guard writes a ready refusal artifact.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_RESOURCE_APPROVAL_REQUEST = (
    ROOT / "runs_gourbin_2024" / "final_resource_approval_request.json"
)
DEFAULT_RESOURCE_BUDGET_READINESS = (
    ROOT / "runs_gourbin_2024" / "final_resource_budget_readiness.json"
)
DEFAULT_APPROVAL_TOKEN = ROOT / "runs_gourbin_2024" / "final_resource_approval_token.json"
DEFAULT_OUTPUT_DIR = ROOT / "runs_gourbin_2024"

REFUSED_STATUS = "final_resource_admission_guard_ready_refused_no_token_not_final_runs"
ADMITTED_STATUS = "final_resource_admission_guard_admitted_not_launched"
FAILED_STATUS = "final_resource_admission_guard_failed"
SCOPE = "resource_admission_guard_only_not_resource_approval_not_final_solver_runs"
REQUEST_READY_STATUS = "final_resource_approval_request_ready_not_approved_not_final_runs"
BUDGET_READY_STATUS = "final_resource_budget_estimated_approval_required_not_final_runs"
RESOURCE_BLOCKER = "requires_explicit_resource_budget_before_large_run"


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


def token_schema(request: dict[str, Any]) -> dict[str, Any]:
    return {
        "approval_request_id": request.get("approval_request_id", "missing"),
        "approval_scope": "gourbin_2024_final_paper_runs_serial_concurrency_1",
        "approval_granted_field": "approval_granted",
        "approval_granted_required_value": True,
        "explicit_resource_budget_approved_field": "explicit_resource_budget_approved",
        "explicit_resource_budget_approved_required_value": True,
        "approved_by": "nonempty approver name",
        "approval_date_utc": "ISO-8601 timestamp",
        "approved_ram_gib_minimum": request.get("requested_serial_ram_gib"),
        "approved_openpmd_disk_gib_minimum": request.get("requested_openpmd_disk_gib"),
        "approved_concurrent_cases": 1,
        "acknowledges_ram_risk": True,
        "acknowledges_final_total_macro_cap_exceeds_local_debug_cap": True,
        "acknowledges_non_resource_blockers": True,
        "acknowledges_final_runs_not_validated_yet": True,
    }


def validate_request(request: dict[str, Any]) -> list[str]:
    errors: list[str] = []
    if not request:
        return ["resource_approval_request_missing"]
    if request.get("status") != REQUEST_READY_STATUS:
        errors.append("resource_approval_request_status_unexpected")
    if request.get("approval_request_is_approval") is not False:
        errors.append("request_claims_approval")
    if request.get("resource_approval_granted") is not False:
        errors.append("request_resource_approval_granted")
    if request.get("explicit_resource_budget_approved") is not False:
        errors.append("request_explicit_budget_approved")
    if request.get("launch_allowed") is not False:
        errors.append("request_launch_allowed")
    if request.get("would_start_warpx") is not False:
        errors.append("request_would_start_warpx")
    if int_value(request.get("case_count"), -1) != 9:
        errors.append("request_case_count_not_9")
    if int_value(request.get("recommended_serial_concurrency"), -1) != 1:
        errors.append("request_not_serial_concurrency_1")
    if int_value(request.get("local_debug_total_macro_particle_cap"), -1) != 10_000:
        errors.append("request_local_debug_total_cap_missing")
    if int_value(request.get("max_total_active_macro_particle_cap"), -1) <= 10_000:
        errors.append("request_final_total_cap_not_above_local_debug")
    if (
        request.get("total_cap_requires_explicit_human_acknowledgement")
        is not True
    ):
        errors.append("request_total_cap_acknowledgement_not_required")
    return errors


def validate_budget(budget: dict[str, Any]) -> list[str]:
    errors: list[str] = []
    if not budget:
        return ["resource_budget_readiness_missing"]
    if budget.get("status") != BUDGET_READY_STATUS:
        errors.append("resource_budget_status_unexpected")
    if budget.get("explicit_resource_budget_approved") is not False:
        errors.append("budget_claims_approval")
    if budget.get("launch_allowed") is not False:
        errors.append("budget_launch_allowed")
    if int_value(budget.get("case_count"), -1) != 9:
        errors.append("budget_case_count_not_9")
    if float_value(budget.get("serial_conservative_peak_gib")) <= 0.0:
        errors.append("budget_serial_peak_missing")
    if float_value(budget.get("all_cases_openpmd_disk_gib")) <= 0.0:
        errors.append("budget_disk_estimate_missing")
    if int_value(budget.get("local_debug_total_macro_particle_cap"), -1) != 10_000:
        errors.append("budget_local_debug_total_cap_missing")
    if int_value(budget.get("max_total_active_macro_particle_cap"), -1) <= 10_000:
        errors.append("budget_final_total_cap_not_above_local_debug")
    if (
        budget.get("final_quantitative_total_cap_exceeds_local_debug_policy")
        is not True
    ):
        errors.append("budget_total_cap_exceeds_local_debug_not_recorded")
    if budget.get("total_cap_requires_explicit_human_acknowledgement") is not True:
        errors.append("budget_total_cap_acknowledgement_not_required")
    return errors


def validate_token(
    token: dict[str, Any],
    *,
    token_present: bool,
    request: dict[str, Any],
    budget: dict[str, Any],
) -> tuple[bool, list[str]]:
    if not token_present:
        return False, ["approval_token_missing"]
    errors: list[str] = []
    if token.get("approval_request_id") != request.get("approval_request_id"):
        errors.append("approval_token_request_id_mismatch")
    if token.get("approval_scope") != "gourbin_2024_final_paper_runs_serial_concurrency_1":
        errors.append("approval_token_scope_mismatch")
    if token.get("approval_granted") is not True:
        errors.append("approval_token_not_granted")
    if token.get("explicit_resource_budget_approved") is not True:
        errors.append("approval_token_budget_not_approved")
    if not str(token.get("approved_by", "")).strip():
        errors.append("approval_token_approved_by_missing")
    if not str(token.get("approval_date_utc", "")).strip():
        errors.append("approval_token_date_missing")
    if int_value(token.get("approved_concurrent_cases"), 0) != 1:
        errors.append("approval_token_not_serial_concurrency_1")
    requested_ram = float_value(request.get("requested_serial_ram_gib"))
    approved_ram = float_value(token.get("approved_ram_gib"))
    if approved_ram < requested_ram:
        errors.append("approval_token_ram_below_requested_serial_budget")
    requested_disk = float_value(request.get("requested_openpmd_disk_gib"))
    approved_disk = float_value(token.get("approved_openpmd_disk_gib"))
    if approved_disk < requested_disk:
        errors.append("approval_token_disk_below_requested_all_cases_budget")
    if token.get("acknowledges_ram_risk") is not True:
        errors.append("approval_token_ram_risk_not_acknowledged")
    if (
        token.get("acknowledges_final_total_macro_cap_exceeds_local_debug_cap")
        is not True
    ):
        errors.append("approval_token_total_macro_cap_policy_not_acknowledged")
    if token.get("acknowledges_non_resource_blockers") is not True:
        errors.append("approval_token_non_resource_blockers_not_acknowledged")
    if token.get("acknowledges_final_runs_not_validated_yet") is not True:
        errors.append("approval_token_final_runs_status_not_acknowledged")
    if budget.get("macro_particle_caps_preserved") is not True:
        errors.append("budget_macro_particle_caps_not_preserved")
    return not errors, errors


def case_rows(request: dict[str, Any], admitted: bool) -> list[dict[str, Any]]:
    rows = []
    for case in request.get("cases", []):
        rows.append(
            {
                "case_id": case.get("case_id", "missing"),
                "resource_admission_allowed": admitted,
                "launch_allowed": False,
                "would_start_warpx": False,
                "would_allocate_simulation_arrays": False,
                "would_write_final_solver_provenance": False,
                "estimated_conservative_peak_gib": case.get(
                    "estimated_conservative_peak_gib"
                ),
                "local_debug_total_macro_particle_cap": case.get(
                    "local_debug_total_macro_particle_cap"
                ),
                "total_active_macro_particle_cap": case.get(
                    "total_active_macro_particle_cap"
                ),
                "total_cap_exceeds_local_debug_cap": case.get(
                    "total_cap_exceeds_local_debug_cap"
                ),
                "estimated_openpmd_disk_gib_per_case": case.get(
                    "estimated_openpmd_disk_gib_per_case"
                ),
                "guarded_final_paper_execute_command": case.get(
                    "guarded_final_paper_execute_command", ""
                ),
                "resource_launch_blocker": "" if admitted else RESOURCE_BLOCKER,
            }
        )
    return rows


def build_payload(args: argparse.Namespace) -> dict[str, Any]:
    request = load_json(args.resource_approval_request)
    budget = load_json(args.resource_budget_readiness)
    token_present = args.approval_token.exists()
    token = load_json(args.approval_token)
    request_errors = validate_request(request)
    budget_errors = validate_budget(budget)
    token_valid, token_errors = validate_token(
        token,
        token_present=token_present,
        request=request,
        budget=budget,
    )
    validation_errors = request_errors + budget_errors
    if token_present:
        validation_errors.extend(token_errors)

    admitted = token_present and token_valid and not validation_errors
    if not token_present and not request_errors and not budget_errors:
        status = REFUSED_STATUS
    elif admitted:
        status = ADMITTED_STATUS
    else:
        status = FAILED_STATUS

    cases = case_rows(request, admitted)
    return {
        "description": "Fail-closed resource admission guard for Gourbin 2024 final paper runs.",
        "generated_by": "scripts/generate_gourbin_final_resource_admission_guard.py",
        "status": status,
        "scope": SCOPE,
        "resource_approval_request_path": workspace_path(args.resource_approval_request),
        "resource_budget_readiness_path": workspace_path(args.resource_budget_readiness),
        "approval_token_path": workspace_path(args.approval_token),
        "approval_token_present": token_present,
        "approval_token_valid": token_valid if token_present else False,
        "approval_token_validation_errors": token_errors,
        "required_approval_token_schema": token_schema(request),
        "case_count": len(cases),
        "validation_error_count": len(validation_errors),
        "validation_errors": validation_errors,
        "resource_admission_allowed": admitted,
        "resource_admission_refused": not admitted,
        "refusal_reason": "" if admitted else "approval_token_missing",
        "approval_request_id": request.get("approval_request_id", "missing"),
        "requested_serial_ram_gib": request.get("requested_serial_ram_gib"),
        "requested_openpmd_disk_gib": request.get("requested_openpmd_disk_gib"),
        "requested_serial_concurrency": request.get("requested_serial_concurrency"),
        "local_debug_total_macro_particle_cap": request.get(
            "local_debug_total_macro_particle_cap"
        ),
        "max_total_active_macro_particle_cap": request.get(
            "max_total_active_macro_particle_cap"
        ),
        "final_quantitative_total_cap_exceeds_local_debug_policy": request.get(
            "final_quantitative_total_cap_exceeds_local_debug_policy"
        ),
        "total_cap_requires_explicit_human_acknowledgement": request.get(
            "total_cap_requires_explicit_human_acknowledgement"
        ),
        "approved_ram_gib": token.get("approved_ram_gib") if admitted else None,
        "approved_openpmd_disk_gib": (
            token.get("approved_openpmd_disk_gib") if admitted else None
        ),
        "approved_concurrent_cases": (
            token.get("approved_concurrent_cases") if admitted else 0
        ),
        "approval_request_is_approval": False,
        "resource_approval_granted": admitted,
        "explicit_resource_budget_approved": admitted,
        "approved_budget_sufficient": admitted,
        "launch_allowed": False,
        "would_start_warpx": False,
        "would_allocate_simulation_arrays": False,
        "would_write_final_solver_provenance": False,
        "would_promote_manifest": False,
        "final_run_validated": False,
        "single_real_electron_records_allowed": False,
        "macro_particle_caps_preserved": budget.get(
            "macro_particle_caps_preserved", False
        ),
        "cases": cases,
    }


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "case_id",
        "resource_admission_allowed",
        "launch_allowed",
        "would_start_warpx",
        "would_allocate_simulation_arrays",
        "would_write_final_solver_provenance",
        "local_debug_total_macro_particle_cap",
        "total_active_macro_particle_cap",
        "total_cap_exceeds_local_debug_cap",
        "estimated_conservative_peak_gib",
        "estimated_openpmd_disk_gib_per_case",
        "resource_launch_blocker",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Final Resource Admission Guard",
        "",
        "Generated by `scripts/generate_gourbin_final_resource_admission_guard.py`.",
        "",
        "This is a fail-closed resource admission guard. It does not approve",
        "resources, launch WarpX, allocate simulation arrays, or write final",
        "solver provenance.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Token present: `{payload['approval_token_present']}`.",
        f"- Resource admission allowed: `{payload['resource_admission_allowed']}`.",
        f"- Launch allowed: `{payload['launch_allowed']}`.",
        f"- Requested serial RAM GiB: `{payload['requested_serial_ram_gib']}`.",
        f"- Requested openPMD disk GiB: `{payload['requested_openpmd_disk_gib']}`.",
        f"- Local debug total macro-particle cap: `{payload['local_debug_total_macro_particle_cap']}`.",
        f"- Max planned total active macro-particle cap: `{payload['max_total_active_macro_particle_cap']}`.",
        f"- Final total cap exceeds local debug policy: `{payload['final_quantitative_total_cap_exceeds_local_debug_policy']}`.",
        f"- Explicit cap acknowledgement required: `{payload['total_cap_requires_explicit_human_acknowledgement']}`.",
        "",
        "## Required Token Schema",
        "",
        "```json",
        json.dumps(payload["required_approval_token_schema"], indent=2),
        "```",
        "",
        "## Cases",
        "",
        "| Case | Admission | Local Cap | Planned Cap | Exceeds Local | Peak GiB | Disk GiB |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for case in payload["cases"]:
        lines.append(
            f"| `{case['case_id']}` | "
            f"`{case['resource_admission_allowed']}` | "
            f"`{case.get('local_debug_total_macro_particle_cap')}` | "
            f"`{case.get('total_active_macro_particle_cap')}` | "
            f"`{case.get('total_cap_exceeds_local_debug_cap')}` | "
            f"`{case.get('estimated_conservative_peak_gib')}` | "
            f"`{case.get('estimated_openpmd_disk_gib_per_case')}` |"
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
        "--resource-approval-request",
        type=Path,
        default=DEFAULT_RESOURCE_APPROVAL_REQUEST,
    )
    parser.add_argument(
        "--resource-budget-readiness",
        type=Path,
        default=DEFAULT_RESOURCE_BUDGET_READINESS,
    )
    parser.add_argument("--approval-token", type=Path, default=DEFAULT_APPROVAL_TOKEN)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    payload = build_payload(args)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    json_path = args.output_dir / "final_resource_admission_guard.json"
    csv_path = args.output_dir / "final_resource_admission_guard.csv"
    md_path = args.output_dir / "final_resource_admission_guard.md"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_csv(csv_path, payload["cases"])
    write_markdown(md_path, payload)
    print(
        "Wrote final resource admission guard; "
        f"status={payload['status']} token_present={payload['approval_token_present']} "
        f"admission_allowed={payload['resource_admission_allowed']}"
    )
    if payload["status"] == FAILED_STATUS:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
