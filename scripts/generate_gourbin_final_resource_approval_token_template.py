"""Generate a non-approving resource approval token template.

The template is a human signoff aid for the Gourbin final paper runs. It does
not create the actual approval token consumed by the resource admission guard,
does not approve resources, does not launch WarpX, and does not allocate
simulation arrays. The generated template is intentionally invalid as an
approval until a human fills the required fields and changes the approval and
acknowledgement values in a separate token file.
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
DEFAULT_RESOURCE_ADMISSION_GUARD = (
    ROOT / "runs_gourbin_2024" / "final_resource_admission_guard.json"
)
DEFAULT_RESOURCE_BUDGET_READINESS = (
    ROOT / "runs_gourbin_2024" / "final_resource_budget_readiness.json"
)
DEFAULT_PRELAUNCH_AUDIT = ROOT / "runs_gourbin_2024" / "final_prelaunch_audit.json"
DEFAULT_OUTPUT_DIR = ROOT / "runs_gourbin_2024"

READY_STATUS = "final_resource_approval_token_template_ready_not_approval_not_final_runs"
FAILED_STATUS = "final_resource_approval_token_template_failed"
SCOPE = "resource_approval_token_template_only_not_approval_not_final_solver_runs"
REQUEST_READY_STATUS = "final_resource_approval_request_ready_not_approved_not_final_runs"
GUARD_REFUSED_STATUS = "final_resource_admission_guard_ready_refused_no_token_not_final_runs"
BUDGET_READY_STATUS = "final_resource_budget_estimated_approval_required_not_final_runs"
PRELAUNCH_BLOCKED_STATUS = "final_prelaunch_audit_blocked_not_final_runs"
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


def template_token_payload(
    request: dict[str, Any],
    schema: dict[str, Any],
) -> dict[str, Any]:
    return {
        "approval_request_id": schema.get(
            "approval_request_id", request.get("approval_request_id", "missing")
        ),
        "approval_scope": schema.get(
            "approval_scope",
            "gourbin_2024_final_paper_runs_serial_concurrency_1",
        ),
        "approval_granted": False,
        "explicit_resource_budget_approved": False,
        "approved_by": "",
        "approval_date_utc": "",
        "approved_concurrent_cases": 1,
        "approved_ram_gib": request.get("requested_serial_ram_gib"),
        "approved_openpmd_disk_gib": request.get("requested_openpmd_disk_gib"),
        "acknowledges_ram_risk": False,
        "acknowledges_final_total_macro_cap_exceeds_local_debug_cap": False,
        "acknowledges_non_resource_blockers": False,
        "acknowledges_final_runs_not_validated_yet": False,
    }


def unchanged_template_validation_errors(token: dict[str, Any]) -> list[str]:
    errors: list[str] = []
    if token.get("approval_granted") is not True:
        errors.append("approval_token_not_granted")
    if token.get("explicit_resource_budget_approved") is not True:
        errors.append("approval_token_budget_not_approved")
    if not str(token.get("approved_by", "")).strip():
        errors.append("approval_token_approved_by_missing")
    if not str(token.get("approval_date_utc", "")).strip():
        errors.append("approval_token_date_missing")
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
    return errors


def build_payload(args: argparse.Namespace) -> dict[str, Any]:
    request = load_json(args.resource_approval_request)
    guard = load_json(args.resource_admission_guard)
    budget = load_json(args.resource_budget_readiness)
    prelaunch = load_json(args.prelaunch_audit)
    actual_token_path = ROOT / str(
        guard.get("approval_token_path", "runs_gourbin_2024/final_resource_approval_token.json")
    )
    if not actual_token_path.is_absolute():
        actual_token_path = ROOT / actual_token_path
    template_json_path = args.output_dir / "final_resource_approval_token_template.json"
    schema = guard.get("required_approval_token_schema", {})
    token_template = template_token_payload(request, schema)
    unchanged_errors = unchanged_template_validation_errors(token_template)

    validation_errors: list[str] = []
    if request.get("status") != REQUEST_READY_STATUS:
        validation_errors.append("resource_approval_request_not_ready")
    if request.get("approval_request_is_approval") is not False:
        validation_errors.append("resource_approval_request_claims_approval")
    if request.get("resource_approval_granted") is not False:
        validation_errors.append("resource_approval_request_granted")
    if guard.get("status") != GUARD_REFUSED_STATUS:
        validation_errors.append("resource_admission_guard_not_refused_no_token")
    if guard.get("approval_token_present") is not False:
        validation_errors.append("resource_admission_guard_token_present")
    if guard.get("resource_admission_allowed") is not False:
        validation_errors.append("resource_admission_guard_allows_admission")
    if not isinstance(schema, dict) or not schema:
        validation_errors.append("required_approval_token_schema_missing")
    if budget.get("status") != BUDGET_READY_STATUS:
        validation_errors.append("resource_budget_readiness_not_ready")
    if budget.get("explicit_resource_budget_approved") is not False:
        validation_errors.append("resource_budget_already_approved")
    if prelaunch.get("status") != PRELAUNCH_BLOCKED_STATUS:
        validation_errors.append("prelaunch_audit_not_blocked")
    if RESOURCE_BLOCKER not in set(prelaunch.get("current_prelaunch_blockers", [])):
        validation_errors.append("resource_blocker_missing_from_prelaunch")
    if actual_token_path.exists():
        validation_errors.append("actual_approval_token_exists")
    if actual_token_path.resolve() == template_json_path.resolve():
        validation_errors.append("template_path_matches_actual_token_path")
    if int_value(request.get("case_count"), -1) != 9:
        validation_errors.append("resource_request_case_count_not_9")
    if float_value(request.get("requested_serial_ram_gib")) <= 0.0:
        validation_errors.append("requested_serial_ram_missing")
    if float_value(request.get("requested_openpmd_disk_gib")) <= 0.0:
        validation_errors.append("requested_openpmd_disk_missing")
    if int_value(request.get("local_debug_total_macro_particle_cap"), -1) != 10_000:
        validation_errors.append("request_local_debug_total_cap_missing")
    if int_value(request.get("max_total_active_macro_particle_cap"), -1) <= 10_000:
        validation_errors.append("request_final_total_cap_not_above_local_debug")
    if (
        request.get("total_cap_requires_explicit_human_acknowledgement")
        is not True
    ):
        validation_errors.append("request_total_cap_acknowledgement_not_required")
    if not unchanged_errors:
        validation_errors.append("unchanged_template_would_validate")

    ready = not validation_errors
    return {
        "description": "Non-approving resource approval token template for Gourbin 2024 final paper runs.",
        "generated_by": "scripts/generate_gourbin_final_resource_approval_token_template.py",
        "status": READY_STATUS if ready else FAILED_STATUS,
        "scope": SCOPE,
        "resource_approval_request_path": workspace_path(args.resource_approval_request),
        "resource_admission_guard_path": workspace_path(args.resource_admission_guard),
        "resource_budget_readiness_path": workspace_path(args.resource_budget_readiness),
        "prelaunch_audit_path": workspace_path(args.prelaunch_audit),
        "template_path": workspace_path(template_json_path),
        "actual_approval_token_path": workspace_path(actual_token_path),
        "actual_approval_token_present": actual_token_path.exists(),
        "case_count": int_value(request.get("case_count"), 0),
        "validation_error_count": len(validation_errors),
        "validation_errors": validation_errors,
        "template_ready": ready,
        "template_is_approval": False,
        "template_writes_actual_approval_token": False,
        "approval_request_is_approval": False,
        "approval_granted": False,
        "explicit_resource_budget_approved": False,
        "resource_admission_allowed": False,
        "launch_allowed": False,
        "would_start_warpx": False,
        "would_allocate_simulation_arrays": False,
        "would_write_final_solver_provenance": False,
        "would_promote_manifest": False,
        "final_run_validated": False,
        "approval_request_id": request.get("approval_request_id", "missing"),
        "approval_scope": schema.get(
            "approval_scope",
            "gourbin_2024_final_paper_runs_serial_concurrency_1",
        ),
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
        "required_approval_token_schema": schema,
        "template_token_payload": token_template,
        "unchanged_template_would_validate": False,
        "unchanged_template_validation_errors": unchanged_errors,
        "required_manual_edits_before_actual_token": [
            "write the edited approval to actual_approval_token_path, not the template path",
            "set approval_granted only after explicit human approval",
            "set explicit_resource_budget_approved only after explicit human approval",
            "fill approved_by and approval_date_utc",
            "set acknowledges_final_total_macro_cap_exceeds_local_debug_cap only after reviewing the planned final cap against the local 10000-total debug policy",
            "set all acknowledgement fields only after reviewing RAM risk, macro-particle cap policy, non-resource blockers, and final-run status",
        ],
        "current_prelaunch_blocker_count": int_value(
            prelaunch.get("current_prelaunch_blocker_count"), 0
        ),
        "current_postrun_promotion_blocker_count": int_value(
            prelaunch.get("current_postrun_promotion_blocker_count"), 0
        ),
        "current_prelaunch_blockers": prelaunch.get("current_prelaunch_blockers", []),
        "current_postrun_promotion_blockers": prelaunch.get(
            "current_postrun_promotion_blockers", []
        ),
    }


def write_csv(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "status",
        "template_ready",
        "template_is_approval",
        "template_writes_actual_approval_token",
        "actual_approval_token_present",
        "approval_granted",
        "explicit_resource_budget_approved",
        "resource_admission_allowed",
        "launch_allowed",
        "approval_request_id",
        "requested_serial_ram_gib",
        "requested_openpmd_disk_gib",
        "local_debug_total_macro_particle_cap",
        "max_total_active_macro_particle_cap",
        "total_cap_requires_explicit_human_acknowledgement",
        "template_path",
        "actual_approval_token_path",
        "unchanged_template_validation_errors",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        row = {name: payload.get(name, "") for name in fieldnames}
        row["unchanged_template_validation_errors"] = ";".join(
            payload.get("unchanged_template_validation_errors", [])
        )
        writer.writerow(row)


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Final Resource Approval Token Template",
        "",
        "Generated by `scripts/generate_gourbin_final_resource_approval_token_template.py`.",
        "",
        "This is a template, not an approval token. It is intentionally invalid",
        "until a human edits the required fields and writes a separate approval",
        "token at the actual token path.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Template ready: `{payload['template_ready']}`.",
        f"- Template is approval: `{payload['template_is_approval']}`.",
        f"- Actual approval token present: `{payload['actual_approval_token_present']}`.",
        f"- Resource admission allowed: `{payload['resource_admission_allowed']}`.",
        f"- Launch allowed: `{payload['launch_allowed']}`.",
        f"- Template path: `{payload['template_path']}`.",
        f"- Actual token path: `{payload['actual_approval_token_path']}`.",
        "",
        "## Template Payload",
        "",
        "```json",
        json.dumps(payload["template_token_payload"], indent=2),
        "```",
        "",
        "## Required Manual Edits",
        "",
    ]
    lines.extend(
        f"- {item}" for item in payload["required_manual_edits_before_actual_token"]
    )
    lines.extend(["", "## Unchanged Template Validation Errors", ""])
    lines.extend(
        f"- `{item}`" for item in payload["unchanged_template_validation_errors"]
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
        "--resource-admission-guard",
        type=Path,
        default=DEFAULT_RESOURCE_ADMISSION_GUARD,
    )
    parser.add_argument(
        "--resource-budget-readiness",
        type=Path,
        default=DEFAULT_RESOURCE_BUDGET_READINESS,
    )
    parser.add_argument(
        "--prelaunch-audit",
        type=Path,
        default=DEFAULT_PRELAUNCH_AUDIT,
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    payload = build_payload(args)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    json_path = args.output_dir / "final_resource_approval_token_template.json"
    csv_path = args.output_dir / "final_resource_approval_token_template.csv"
    md_path = args.output_dir / "final_resource_approval_token_template.md"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_csv(csv_path, payload)
    write_markdown(md_path, payload)
    print(
        "Wrote final resource approval token template; "
        f"status={payload['status']} template_is_approval=False "
        f"actual_token_present={payload['actual_approval_token_present']}"
    )
    if payload["status"] == FAILED_STATUS:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
