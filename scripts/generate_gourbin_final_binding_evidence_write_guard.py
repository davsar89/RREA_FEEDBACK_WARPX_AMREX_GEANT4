"""Generate a fail-closed final binding-evidence write guard.

The final binding readiness gate can only consume
``runs_gourbin_2024/final_binding_evidence.json`` after real final paper runs
have produced validated outputs, final-solver provenance, launch journals, and
accepted surface evidence. This guard defines that write transition without
writing final binding evidence in the current non-final workspace.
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
    / "final_binding_evidence_contract"
    / "final_binding_evidence_contract.json"
)
DEFAULT_RUN_VALIDATION = ROOT / "runs_gourbin_2024" / "run_validation_report.json"
DEFAULT_PROVENANCE_VALIDATION = (
    ROOT / "runs_gourbin_2024" / "final_solver_provenance_validation.json"
)
DEFAULT_LAUNCH_CONTROLLER = ROOT / "runs_gourbin_2024" / "final_scan_launch_controller.json"
DEFAULT_ACCEPTANCE_TESTS = (
    ROOT / "runs_gourbin_2024" / "final_bound_surface_acceptance_tests.json"
)
DEFAULT_EVIDENCE = ROOT / "runs_gourbin_2024" / "final_binding_evidence.json"
DEFAULT_OUTPUT_DIR = ROOT / "runs_gourbin_2024"

READY_REFUSED_STATUS = (
    "final_binding_evidence_write_guard_ready_refused_final_runs_missing"
)
READY_TO_WRITE_STATUS = "final_binding_evidence_write_guard_ready_to_write"
FAILED_STATUS = "final_binding_evidence_write_guard_failed"
SCOPE = "final_binding_evidence_write_guard_only_not_final_promotion"

FINAL_SOLVER_SURFACES = [
    "warpx_particle_array_injection",
    "warpx_particle_push_state_readback",
    "warpx_charge_current_deposition_arrays",
    "warpx_paper_grid_field_read_write",
    "openpmd_final_diagnostic_writer",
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


def int_value(value: Any, default: int = -1) -> int:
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


def contract_ready(contract: dict[str, Any]) -> bool:
    return (
        contract.get("status") == "final_binding_evidence_contract_ready_not_final_runs"
        and contract.get("scope")
        == "final_binding_evidence_contract_only_not_final_binding_not_final_runs"
        and int_value(contract.get("case_count")) == 9
        and int_value(contract.get("validation_error_count")) == 0
        and contract.get("contract_is_final_binding_evidence") is False
        and set(contract.get("required_final_solver_surfaces", []))
        == set(FINAL_SOLVER_SURFACES)
    )


def acceptance_tests_passed(acceptance: dict[str, Any]) -> bool:
    return (
        acceptance.get("status")
        == "final_bound_surface_acceptance_tests_passed_after_final_runs"
        and int_value(acceptance.get("accepted_final_surface_count")) == 6
        and acceptance.get("surface_acceptance_proven") is True
        and acceptance.get("final_particle_grid_bound") is True
        and int_value(acceptance.get("ready_final_solver_surface_count")) == 5
        and int_value(acceptance.get("unbound_final_solver_surface_count")) == 0
    )


def acceptance_definitions_ready(acceptance: dict[str, Any]) -> bool:
    return (
        acceptance.get("status") == "final_bound_surface_acceptance_tests_ready_not_executed"
        and acceptance.get("acceptance_definitions_ready") is True
        and int_value(acceptance.get("acceptance_test_count")) == 18
        and int_value(acceptance.get("accepted_final_surface_count")) == 0
        and acceptance.get("surface_acceptance_proven") is False
    )


def output_files_exist(paths: list[str]) -> tuple[int, list[str]]:
    missing = [path for path in paths if not resolve_workspace_path(path).exists()]
    return len(paths) - len(missing), missing


def build_case(
    contract_case: dict[str, Any],
    run_case: dict[str, Any],
    provenance_case: dict[str, Any],
    launch_case: dict[str, Any],
    *,
    top_prereqs_ready: bool,
) -> dict[str, Any]:
    case_id = str(contract_case.get("case_id", run_case.get("case_id", "missing")))
    output_files = [
        workspace_path(path)
        for path in contract_case.get("expected_output_package_files", [])
    ]
    existing_output_count, missing_outputs = output_files_exist(output_files)
    launch_transaction = launch_case.get("launch_transaction", {})
    issues: list[str] = []
    if not top_prereqs_ready:
        issues.append("top_level_prerequisites_not_ready")
    if not contract_case:
        issues.append("case_missing_from_binding_contract")
    if run_case.get("validation_status") != "passed":
        issues.append("case_final_run_not_validated")
    if provenance_case.get("final_solver_provenance_ready") is not True:
        issues.append("case_final_solver_provenance_not_ready")
    if launch_transaction.get("launch_transaction_attempted") is not True:
        issues.append("launch_transaction_not_attempted")
    if launch_transaction.get("launch_transaction_would_write_final_solver_provenance") is not True:
        issues.append("launch_transaction_not_configured_for_final_outputs")
    if missing_outputs:
        issues.append("expected_output_package_files_missing")
    write_ready = not issues
    return {
        "case_id": case_id,
        "status": (
            "final_binding_evidence_case_ready_to_write"
            if write_ready
            else "final_binding_evidence_case_refused"
        ),
        "run_dir": workspace_path(contract_case.get("run_dir", "")),
        "launch_transaction_id": contract_case.get("launch_transaction_id", ""),
        "final_solver_provenance_path": workspace_path(
            contract_case.get("expected_final_solver_provenance_path", "")
        ),
        "final_run_validated": run_case.get("validation_status") == "passed",
        "final_solver_provenance_ready": provenance_case.get(
            "final_solver_provenance_ready", False
        ),
        "surface_acceptance_tests_passed": top_prereqs_ready,
        "ready_final_solver_surfaces": FINAL_SOLVER_SURFACES,
        "single_real_electron_records_used": False,
        "output_package_files": output_files,
        "expected_output_file_count": len(output_files),
        "existing_output_file_count": existing_output_count,
        "missing_output_file_count": len(missing_outputs),
        "launch_transaction_attempted": launch_transaction.get(
            "launch_transaction_attempted", False
        ),
        "launch_transaction_status": launch_case.get("launch_transaction_status", ""),
        "write_ready": write_ready,
        "issue_count": len(issues),
        "issues": issues,
    }


def build_evidence_payload(
    cases: list[dict[str, Any]],
    acceptance: dict[str, Any],
    acceptance_tests_path: Path,
) -> dict[str, Any]:
    return {
        "status": "final_binding_evidence_ready",
        "scope": "final_binding_evidence_from_real_final_solver_runs",
        "case_count": len(cases),
        "final_particle_grid_bound": True,
        "ready_final_solver_surface_count": 5,
        "ready_final_solver_surfaces": FINAL_SOLVER_SURFACES,
        "unbound_final_solver_surface_count": 0,
        "unbound_final_solver_surfaces": [],
        "final_run_validated_count": sum(
            1 for case in cases if case["final_run_validated"] is True
        ),
        "final_solver_provenance_ready_count": sum(
            1 for case in cases if case["final_solver_provenance_ready"] is True
        ),
        "final_bound_surface_acceptance_tests_path": workspace_path(
            acceptance_tests_path
        ),
        "accepted_final_surface_count": acceptance.get(
            "accepted_final_surface_count", 0
        ),
        "surface_acceptance_proven": acceptance.get(
            "surface_acceptance_proven", False
        ),
        "single_real_electron_records_used": False,
        "source_is_real_final_solver_run": True,
        "cases": [
            {
                key: case[key]
                for key in [
                    "case_id",
                    "run_dir",
                    "launch_transaction_id",
                    "final_solver_provenance_path",
                    "final_run_validated",
                    "final_solver_provenance_ready",
                    "surface_acceptance_tests_passed",
                    "ready_final_solver_surfaces",
                    "single_real_electron_records_used",
                    "output_package_files",
                ]
            }
            for case in cases
        ],
    }


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "case_id",
        "status",
        "write_ready",
        "final_run_validated",
        "final_solver_provenance_ready",
        "launch_transaction_attempted",
        "expected_output_file_count",
        "existing_output_file_count",
        "missing_output_file_count",
        "issue_count",
        "issues",
        "final_solver_provenance_path",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            flat = {field: row.get(field, "") for field in fieldnames}
            flat["issues"] = "; ".join(row.get("issues", []))
            writer.writerow(flat)


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Final Binding-Evidence Write Guard",
        "",
        "Generated by `scripts/generate_gourbin_final_binding_evidence_write_guard.py`.",
        "",
        "This guard does not write final binding evidence in the current",
        "workspace. It defines the evidence required before",
        "`runs_gourbin_2024/final_binding_evidence.json` may be written.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Contract ready: `{payload['contract_ready']}`.",
        f"- Run validation passed: `{payload['run_validation_passed']}`.",
        f"- Provenance validation passed: `{payload['provenance_validation_passed']}`.",
        f"- Acceptance tests passed: `{payload['acceptance_tests_passed']}`.",
        f"- Launch transactions attempted: `{payload['launch_transaction_attempted_count']}`.",
        f"- Write-ready cases: `{payload['write_ready_case_count']}`.",
        f"- Would write final binding evidence: `{payload['would_write_final_binding_evidence']}`.",
        "",
        "## Cases",
        "",
        "| Case | Status | Issues |",
        "| --- | --- | --- |",
    ]
    for case in payload["cases"]:
        lines.append(
            f"| `{case['case_id']}` | `{case['status']}` | "
            f"{'; '.join(case['issues'])} |"
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--contract", type=Path, default=DEFAULT_CONTRACT)
    parser.add_argument("--run-validation", type=Path, default=DEFAULT_RUN_VALIDATION)
    parser.add_argument(
        "--provenance-validation",
        type=Path,
        default=DEFAULT_PROVENANCE_VALIDATION,
    )
    parser.add_argument(
        "--launch-controller",
        type=Path,
        default=DEFAULT_LAUNCH_CONTROLLER,
    )
    parser.add_argument("--acceptance-tests", type=Path, default=DEFAULT_ACCEPTANCE_TESTS)
    parser.add_argument("--evidence", type=Path, default=DEFAULT_EVIDENCE)
    parser.add_argument("--execute", action="store_true")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    contract = load_json(args.contract)
    run_validation = load_json(args.run_validation)
    provenance = load_json(args.provenance_validation)
    launch = load_json(args.launch_controller)
    acceptance = load_json(args.acceptance_tests)

    contract_is_ready = contract_ready(contract)
    run_validation_passed = (
        run_validation.get("status") == "pass"
        and int_value(run_validation.get("validated_run_count")) == 9
        and int_value(run_validation.get("failed_run_count")) == 0
    )
    provenance_passed = (
        provenance.get("status") == "final_solver_provenance_validation_passed"
        and int_value(provenance.get("final_solver_provenance_ready_count")) == 9
    )
    acceptance_passed = acceptance_tests_passed(acceptance)
    acceptance_ready = acceptance_definitions_ready(acceptance)
    launch_attempted_count = int_value(launch.get("launch_transaction_attempted_count"))
    launch_transactions_attempted = launch_attempted_count == 9
    top_prereqs_ready = (
        contract_is_ready
        and run_validation_passed
        and provenance_passed
        and acceptance_passed
        and launch_transactions_attempted
    )

    run_by_case = by_case(run_validation)
    provenance_by_case = by_case(provenance)
    launch_by_case = by_case(launch)
    cases = [
        build_case(
            contract_case,
            run_by_case.get(str(contract_case.get("case_id")), {}),
            provenance_by_case.get(str(contract_case.get("case_id")), {}),
            launch_by_case.get(str(contract_case.get("case_id")), {}),
            top_prereqs_ready=top_prereqs_ready,
        )
        for contract_case in contract.get("cases", [])
    ]
    write_ready_count = sum(1 for case in cases if case["write_ready"] is True)
    evidence_exists = args.evidence.exists()
    validation_errors: list[str] = []
    if not contract_is_ready:
        validation_errors.append("final_binding_evidence_contract_not_ready")
    if not acceptance_ready and not acceptance_passed:
        validation_errors.append("final_bound_surface_acceptance_tests_not_ready")
    if len(cases) != 9:
        validation_errors.append("case_count_not_9")
    if evidence_exists:
        validation_errors.append("final_binding_evidence_already_exists")
    if top_prereqs_ready and write_ready_count != 9:
        validation_errors.append("top_prereqs_ready_but_not_all_cases_write_ready")
    if not top_prereqs_ready and write_ready_count != 0:
        validation_errors.append("write_ready_cases_present_before_prereqs")

    status = (
        READY_TO_WRITE_STATUS
        if top_prereqs_ready
        and write_ready_count == 9
        and not evidence_exists
        and not validation_errors
        else READY_REFUSED_STATUS
        if contract_is_ready
        and acceptance_ready
        and write_ready_count == 0
        and not evidence_exists
        and not validation_errors
        else FAILED_STATUS
    )
    evidence_payload = (
        build_evidence_payload(cases, acceptance, args.acceptance_tests)
        if status == READY_TO_WRITE_STATUS
        else None
    )
    if args.execute and status == READY_TO_WRITE_STATUS and evidence_payload:
        args.evidence.parent.mkdir(parents=True, exist_ok=True)
        args.evidence.write_text(
            json.dumps(evidence_payload, indent=2) + "\n", encoding="utf-8"
        )

    payload = {
        "description": "Fail-closed guard for writing final binding evidence after real Gourbin final paper runs.",
        "generated_by": "scripts/generate_gourbin_final_binding_evidence_write_guard.py",
        "status": status,
        "scope": SCOPE,
        "contract_path": workspace_path(args.contract),
        "run_validation_path": workspace_path(args.run_validation),
        "provenance_validation_path": workspace_path(args.provenance_validation),
        "launch_controller_path": workspace_path(args.launch_controller),
        "acceptance_tests_path": workspace_path(args.acceptance_tests),
        "final_binding_evidence_path": workspace_path(args.evidence),
        "contract_ready": contract_is_ready,
        "run_validation_passed": run_validation_passed,
        "validated_run_count": run_validation.get("validated_run_count", "missing"),
        "failed_run_count": run_validation.get("failed_run_count", "missing"),
        "provenance_validation_passed": provenance_passed,
        "final_solver_provenance_ready_count": provenance.get(
            "final_solver_provenance_ready_count", "missing"
        ),
        "acceptance_definitions_ready": acceptance_ready,
        "acceptance_tests_passed": acceptance_passed,
        "accepted_final_surface_count": acceptance.get(
            "accepted_final_surface_count", "missing"
        ),
        "surface_acceptance_proven": acceptance.get(
            "surface_acceptance_proven", "missing"
        ),
        "launch_transaction_attempted_count": launch_attempted_count,
        "top_level_prerequisites_ready": top_prereqs_ready,
        "case_count": len(cases),
        "write_ready_case_count": write_ready_count,
        "refused_case_count": len(cases) - write_ready_count,
        "final_binding_evidence_present_before_guard": evidence_exists,
        "execute_requested": args.execute,
        "execution_attempted": bool(args.execute and status == READY_TO_WRITE_STATUS),
        "execution_refused": status != READY_TO_WRITE_STATUS,
        "expected_exit_code_if_execute_requested": (
            0 if status == READY_TO_WRITE_STATUS else 2
        ),
        "write_guard_ready": status == READY_REFUSED_STATUS,
        "write_allowed": status == READY_TO_WRITE_STATUS,
        "would_write_final_binding_evidence": bool(
            status == READY_TO_WRITE_STATUS and args.execute
        ),
        "final_binding_evidence_written": bool(
            args.execute and status == READY_TO_WRITE_STATUS
        ),
        "final_particle_grid_bound": False,
        "final_run_validated": False,
        "launch_allowed": False,
        "would_start_warpx": False,
        "would_allocate_simulation_arrays": False,
        "would_write_final_solver_provenance": False,
        "would_promote_manifest": False,
        "validation_error_count": len(validation_errors),
        "validation_errors": validation_errors,
        "cases": cases,
    }
    args.output_dir.mkdir(parents=True, exist_ok=True)
    json_path = args.output_dir / "final_binding_evidence_write_guard.json"
    csv_path = args.output_dir / "final_binding_evidence_write_guard.csv"
    md_path = args.output_dir / "final_binding_evidence_write_guard.md"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_csv(csv_path, cases)
    write_markdown(md_path, payload)
    print(
        "Wrote final binding-evidence write guard; "
        f"status={status} write_ready_cases={write_ready_count} "
        f"evidence_written={payload['final_binding_evidence_written']}"
    )
    if status == FAILED_STATUS:
        raise SystemExit(1)
    if args.execute and status != READY_TO_WRITE_STATUS:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
