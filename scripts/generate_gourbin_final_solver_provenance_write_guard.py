"""Generate a fail-closed final-solver provenance write guard.

The final validator requires ``runs_gourbin_2024/<case>/final_solver_provenance.json``
files. This guard defines the write gate for those real provenance files, but
does not write them in the current workspace because no real final paper run
has executed.  Final binding evidence is validated after final-run provenance
exists, so this guard requires runtime surface evidence from the launch
transaction rather than already-accepted final binding evidence.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CONTRACT = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_provenance_contract"
    / "final_solver_provenance_contract.json"
)
DEFAULT_MANIFEST = ROOT / "runs_gourbin_2024" / "run_manifest.json"
DEFAULT_LAUNCH_CONTROLLER = ROOT / "runs_gourbin_2024" / "final_scan_launch_controller.json"
DEFAULT_BINDING_EVIDENCE_VALIDATION = (
    ROOT / "runs_gourbin_2024" / "final_binding_evidence_validation.json"
)
DEFAULT_OUTPUT_DIR = ROOT / "runs_gourbin_2024"

READY_REFUSED_STATUS = (
    "final_solver_provenance_write_guard_ready_refused_final_runs_missing"
)
READY_TO_WRITE_STATUS = "final_solver_provenance_write_guard_ready_to_write_after_real_final_runs"
FAILED_STATUS = "final_solver_provenance_write_guard_failed"
SCOPE = "final_solver_provenance_write_guard_only_not_final_promotion"

REQUIRED_RUNTIME_EVIDENCE_KEYS = [
    "real_final_paper_run_completed",
    "launch_transaction_attempted",
    "launch_transaction_exit_code_zero",
    "final_runtime_binding_evidence_captured",
    "all_final_solver_surfaces_exercised",
    "weighted_macro_particle_diagnostics_written",
    "field_collapse_diagnostics_written",
    "openpmd_final_diagnostics_written",
    "single_real_electron_records_used_false",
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


def resolve_workspace_path(path: str | Path) -> Path:
    item = Path(path)
    return item if item.is_absolute() else ROOT / item


def by_case(payload: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {
        str(item.get("case_id")): item
        for item in payload.get("cases", payload.get("runs", []))
        if item.get("case_id")
    }


def int_value(value: Any, default: int = -1) -> int:
    try:
        return int(value)
    except (TypeError, ValueError):
        return default


def contract_ready(contract: dict[str, Any]) -> bool:
    return (
        contract.get("status") == "final_solver_provenance_contract_ready_not_final_runs"
        and contract.get("scope")
        == "provenance_contract_only_not_final_solver_evidence_not_paper_promotion"
        and int_value(contract.get("case_count")) == 9
        and int_value(contract.get("validation_error_count")) == 0
        and "final_solver_provenance.json"
        == contract.get("required_provenance_file_name")
        and "uses_single_real_electron_records"
        in set(contract.get("required_false_flags", {}).get("macro_particle_policy", []))
    )


def expected_success_files(launch_case: dict[str, Any]) -> list[str]:
    transaction = launch_case.get("launch_transaction", {})
    return [
        workspace_path(path)
        for path in transaction.get("expected_success_artifacts", [])
    ]


def expected_non_provenance_outputs(launch_case: dict[str, Any]) -> list[str]:
    return [
        path
        for path in expected_success_files(launch_case)
        if Path(path).name != "final_solver_provenance.json"
    ]


def build_case(
    manifest_case: dict[str, Any],
    contract_case: dict[str, Any],
    launch_case: dict[str, Any],
    *,
    contract_is_ready: bool,
    binding_validation: dict[str, Any],
) -> dict[str, Any]:
    case_id = str(manifest_case.get("case_id", launch_case.get("case_id", "missing")))
    provenance_path = str(
        launch_case.get(
            "final_solver_provenance_path",
            Path(str(manifest_case.get("run_dir", ""))) / "final_solver_provenance.json",
        )
    )
    provenance_exists = resolve_workspace_path(provenance_path).exists()
    output_paths = expected_non_provenance_outputs(launch_case)
    existing_output_count = sum(1 for path in output_paths if resolve_workspace_path(path).exists())
    launch_transaction = launch_case.get("launch_transaction", {})
    issues: list[str] = []
    if not contract_is_ready:
        issues.append("final_solver_provenance_contract_not_ready")
    if not contract_case:
        issues.append("case_missing_from_provenance_contract")
    if not launch_case:
        issues.append("case_missing_from_launch_controller")
    if launch_transaction.get("launch_transaction_attempted") is not True:
        issues.append("launch_transaction_not_attempted")
    if launch_transaction.get("launch_transaction_allowed_now") is not True:
        issues.append("launch_transaction_not_allowed")
    if launch_transaction.get("launch_transaction_would_write_final_solver_provenance") is not True:
        issues.append("launch_transaction_not_configured_to_write_provenance")
    if str(manifest_case.get("validation_status", "")) != "passed":
        issues.append("manifest_status_not_passed")
    if provenance_exists:
        issues.append("target_final_solver_provenance_already_exists")
    if existing_output_count != len(output_paths):
        issues.append("expected_final_output_files_missing")
    write_allowed = not issues
    return {
        "case_id": case_id,
        "status": (
            "final_solver_provenance_write_case_ready_to_write"
            if write_allowed
            else "final_solver_provenance_write_case_refused"
        ),
        "run_dir": workspace_path(manifest_case.get("run_dir", launch_case.get("planned_run_dir", ""))),
        "target_final_solver_provenance_path": workspace_path(provenance_path),
        "target_final_solver_provenance_exists": provenance_exists,
        "write_allowed": write_allowed,
        "would_write_final_solver_provenance": False,
        "manifest_final_solver_provenance_file_written": False,
        "launch_transaction_id": launch_case.get("launch_transaction_id", ""),
        "launch_transaction_status": launch_case.get("launch_transaction_status", ""),
        "launch_transaction_attempted": launch_transaction.get(
            "launch_transaction_attempted", False
        ),
        "launch_transaction_allowed_now": launch_transaction.get(
            "launch_transaction_allowed_now", False
        ),
        "expected_success_artifacts": expected_success_files(launch_case),
        "expected_non_provenance_output_count": len(output_paths),
        "existing_non_provenance_output_count": existing_output_count,
        "required_runtime_evidence_keys": REQUIRED_RUNTIME_EVIDENCE_KEYS,
        "issue_count": len(issues),
        "issues": issues,
    }


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "case_id",
        "status",
        "write_allowed",
        "would_write_final_solver_provenance",
        "target_final_solver_provenance_exists",
        "launch_transaction_attempted",
        "launch_transaction_allowed_now",
        "issue_count",
        "issues",
        "target_final_solver_provenance_path",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    "case_id": row["case_id"],
                    "status": row["status"],
                    "write_allowed": row["write_allowed"],
                    "would_write_final_solver_provenance": row[
                        "would_write_final_solver_provenance"
                    ],
                    "target_final_solver_provenance_exists": row[
                        "target_final_solver_provenance_exists"
                    ],
                    "launch_transaction_attempted": row[
                        "launch_transaction_attempted"
                    ],
                    "launch_transaction_allowed_now": row[
                        "launch_transaction_allowed_now"
                    ],
                    "issue_count": row["issue_count"],
                    "issues": "; ".join(row["issues"]),
                    "target_final_solver_provenance_path": row[
                        "target_final_solver_provenance_path"
                    ],
                }
            )


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Final-Solver Provenance Write Guard",
        "",
        "Generated by `scripts/generate_gourbin_final_solver_provenance_write_guard.py`.",
        "",
        "This guard does not write final-solver provenance in the current",
        "workspace. It defines the evidence required before a real final run may",
        "write `runs_gourbin_2024/<case>/final_solver_provenance.json`.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Contract ready: `{payload['contract_ready']}`.",
        f"- Binding evidence accepted: `{payload['final_binding_evidence_accepted']}`.",
        f"- Case count: `{payload['case_count']}`.",
        f"- Write-allowed cases: `{payload['write_allowed_case_count']}`.",
        f"- Existing target provenance files: `{payload['existing_target_final_solver_provenance_count']}`.",
        f"- Would write final-solver provenance: `{payload['would_write_final_solver_provenance']}`.",
        "",
        "## Required Runtime Evidence",
        "",
    ]
    lines.extend(f"- `{item}`" for item in payload["required_runtime_evidence_keys"])
    lines.extend(
        [
            "",
            "## Cases",
            "",
            "| Case | Status | Issues |",
            "| --- | --- | --- |",
        ]
    )
    for case in payload["cases"]:
        lines.append(
            f"| `{case['case_id']}` | `{case['status']}` | "
            f"{'; '.join(case['issues'])} |"
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--contract", type=Path, default=DEFAULT_CONTRACT)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument(
        "--launch-controller",
        type=Path,
        default=DEFAULT_LAUNCH_CONTROLLER,
    )
    parser.add_argument(
        "--binding-evidence-validation",
        type=Path,
        default=DEFAULT_BINDING_EVIDENCE_VALIDATION,
    )
    parser.add_argument("--execute", action="store_true")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    contract = load_json(args.contract)
    manifest = load_json(args.manifest)
    launch_controller = load_json(args.launch_controller)
    binding_validation = load_json(args.binding_evidence_validation)
    contract_is_ready = contract_ready(contract)
    contract_by_case = by_case(contract)
    launch_by_case = by_case(launch_controller)
    cases = [
        build_case(
            manifest_case,
            contract_by_case.get(str(manifest_case.get("case_id")), {}),
            launch_by_case.get(str(manifest_case.get("case_id")), {}),
            contract_is_ready=contract_is_ready,
            binding_validation=binding_validation,
        )
        for manifest_case in manifest.get("runs", [])
    ]
    write_allowed_count = sum(1 for case in cases if case["write_allowed"] is True)
    existing_target_count = sum(
        1 for case in cases if case["target_final_solver_provenance_exists"] is True
    )
    validation_errors: list[str] = []
    if not contract_is_ready:
        validation_errors.append("final_solver_provenance_contract_not_ready")
    if int_value(manifest.get("run_count"), len(manifest.get("runs", []))) not in {9, -1}:
        validation_errors.append("manifest_case_count_not_9")
    if len(cases) != 9:
        validation_errors.append("case_count_not_9")
    if binding_validation.get("status") != (
        "final_binding_evidence_validation_ready_missing_final_binding_evidence"
    ):
        validation_errors.append("binding_evidence_validation_status_unexpected")
    if binding_validation.get("final_binding_evidence_accepted") is not False:
        validation_errors.append("binding_evidence_already_accepted")
    if write_allowed_count != 0:
        validation_errors.append("write_allowed_cases_present")
    if existing_target_count != 0:
        validation_errors.append("target_final_solver_provenance_files_exist")
    current_ready = not validation_errors
    status = (
        READY_TO_WRITE_STATUS
        if write_allowed_count == 9 and existing_target_count == 0
        else READY_REFUSED_STATUS
        if current_ready
        else FAILED_STATUS
    )
    payload = {
        "description": "Fail-closed guard for writing final-solver provenance after real Gourbin final paper runs.",
        "generated_by": "scripts/generate_gourbin_final_solver_provenance_write_guard.py",
        "status": status,
        "scope": SCOPE,
        "contract_path": workspace_path(args.contract),
        "manifest_path": workspace_path(args.manifest),
        "launch_controller_path": workspace_path(args.launch_controller),
        "binding_evidence_validation_path": workspace_path(
            args.binding_evidence_validation
        ),
        "contract_ready": contract_is_ready,
        "final_binding_evidence_accepted": binding_validation.get(
            "final_binding_evidence_accepted", False
        ),
        "can_mark_final_particle_grid_bound": binding_validation.get(
            "can_mark_final_particle_grid_bound", False
        ),
        "case_count": len(cases),
        "write_allowed_case_count": write_allowed_count,
        "refused_case_count": len(cases) - write_allowed_count,
        "existing_target_final_solver_provenance_count": existing_target_count,
        "target_final_solver_provenance_file_count": len(cases),
        "execute_requested": args.execute,
        "execution_attempted": False,
        "execution_refused": True,
        "expected_exit_code_if_execute_requested": 2,
        "write_guard_ready": status == READY_REFUSED_STATUS,
        "write_allowed": False,
        "would_write_final_solver_provenance": False,
        "manifest_final_solver_provenance_files_written": False,
        "would_promote_manifest": False,
        "final_run_validated": False,
        "launch_allowed": False,
        "would_start_warpx": False,
        "would_allocate_simulation_arrays": False,
        "required_runtime_evidence_keys": REQUIRED_RUNTIME_EVIDENCE_KEYS,
        "validation_error_count": len(validation_errors),
        "validation_errors": validation_errors,
        "cases": cases,
    }
    args.output_dir.mkdir(parents=True, exist_ok=True)
    json_path = args.output_dir / "final_solver_provenance_write_guard.json"
    csv_path = args.output_dir / "final_solver_provenance_write_guard.csv"
    md_path = args.output_dir / "final_solver_provenance_write_guard.md"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_csv(csv_path, cases)
    write_markdown(md_path, payload)
    print(
        "Wrote final-solver provenance write guard; "
        f"status={status} write_allowed_cases={write_allowed_count} "
        f"existing_target_provenance={existing_target_count}"
    )
    if status == FAILED_STATUS:
        raise SystemExit(1)
    if args.execute:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
