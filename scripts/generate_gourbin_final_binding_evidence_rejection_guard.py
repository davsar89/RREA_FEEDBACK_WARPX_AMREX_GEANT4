"""Prove schema-shaped non-final binding evidence is rejected.

This guard creates a deliberately over-claiming, non-authoritative candidate
``final_binding_evidence.json`` under ``tmp/`` and runs the real final-binding
evidence validator against it. The authoritative
``runs_gourbin_2024/final_binding_evidence.json`` path is never written.
"""

from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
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
DEFAULT_REAL_EVIDENCE = ROOT / "runs_gourbin_2024" / "final_binding_evidence.json"
DEFAULT_PROVENANCE_VALIDATION = (
    ROOT / "runs_gourbin_2024" / "final_solver_provenance_validation.json"
)
DEFAULT_LAUNCH_CONTROLLER = ROOT / "runs_gourbin_2024" / "final_scan_launch_controller.json"
DEFAULT_ACCEPTANCE_TESTS = (
    ROOT / "runs_gourbin_2024" / "final_bound_surface_acceptance_tests.json"
)
DEFAULT_TMP_DIR = ROOT / "tmp" / "gourbin_2024" / "final_binding_evidence_rejection_guard"
DEFAULT_OUTPUT_DIR = ROOT / "runs_gourbin_2024"

READY_REJECTED_STATUS = (
    "final_binding_evidence_rejection_guard_ready_rejected_non_final_candidate"
)
FAILED_STATUS = "final_binding_evidence_rejection_guard_failed"
SCOPE = "final_binding_evidence_rejection_guard_only_not_final_promotion"
VALIDATOR_FAILED_STATUS = "final_binding_evidence_validation_failed"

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


def int_value(value: Any, default: int = -1) -> int:
    try:
        return int(value)
    except (TypeError, ValueError):
        return default


def contract_ready(contract: dict[str, Any]) -> bool:
    return (
        contract.get("status") == "final_binding_evidence_contract_ready_not_final_runs"
        and contract.get("scope")
        == "final_binding_evidence_contract_only_not_final_binding_not_final_runs"
        and int_value(contract.get("case_count")) == 9
        and int_value(contract.get("validation_error_count")) == 0
        and set(contract.get("required_final_solver_surfaces", []))
        == set(FINAL_SOLVER_SURFACES)
        and contract.get("contract_is_final_binding_evidence") is False
        and contract.get("launch_allowed") is False
        and contract.get("final_particle_grid_bound") is False
    )


def build_candidate(contract: dict[str, Any]) -> dict[str, Any]:
    cases: list[dict[str, Any]] = []
    for contract_case in contract.get("cases", []):
        case_id = str(contract_case.get("case_id"))
        cases.append(
            {
                "case_id": case_id,
                "run_dir": contract_case.get("run_dir", ""),
                "launch_transaction_id": contract_case.get(
                    "launch_transaction_id", ""
                ),
                "final_solver_provenance_path": contract_case.get(
                    "expected_final_solver_provenance_path", ""
                ),
                "final_run_validated": True,
                "final_solver_provenance_ready": True,
                "surface_acceptance_tests_passed": True,
                "ready_final_solver_surfaces": FINAL_SOLVER_SURFACES,
                "single_real_electron_records_used": False,
                "output_package_files": contract_case.get(
                    "expected_output_package_files", []
                ),
            }
        )
    return {
        "description": (
            "Deliberately over-claiming non-authoritative negative-control "
            "candidate for final binding evidence validation."
        ),
        "generated_by": "scripts/generate_gourbin_final_binding_evidence_rejection_guard.py",
        "status": "final_binding_evidence_ready",
        "scope": "final_binding_evidence_from_real_final_solver_runs",
        "case_count": len(cases),
        "final_particle_grid_bound": True,
        "ready_final_solver_surface_count": len(FINAL_SOLVER_SURFACES),
        "ready_final_solver_surfaces": FINAL_SOLVER_SURFACES,
        "unbound_final_solver_surface_count": 0,
        "unbound_final_solver_surfaces": [],
        "final_run_validated_count": len(cases),
        "final_solver_provenance_ready_count": len(cases),
        "final_bound_surface_acceptance_tests_path": workspace_path(
            DEFAULT_ACCEPTANCE_TESTS
        ),
        "accepted_final_surface_count": len(FINAL_SOLVER_SURFACES) + 1,
        "surface_acceptance_proven": True,
        "single_real_electron_records_used": False,
        "source_is_real_final_solver_run": True,
        "negative_control_candidate": True,
        "authoritative_final_binding_evidence_path": workspace_path(
            DEFAULT_REAL_EVIDENCE
        ),
        "cases": cases,
    }


def run_validator(
    *,
    candidate_path: Path,
    validator_output_dir: Path,
    contract_path: Path,
    provenance_validation_path: Path,
    launch_controller_path: Path,
    acceptance_tests_path: Path,
) -> subprocess.CompletedProcess[str]:
    validator = ROOT / "scripts" / "validate_gourbin_final_binding_evidence.py"
    command = [
        sys.executable,
        str(validator),
        "--contract",
        str(contract_path),
        "--evidence",
        str(candidate_path),
        "--provenance-validation",
        str(provenance_validation_path),
        "--launch-controller",
        str(launch_controller_path),
        "--acceptance-tests",
        str(acceptance_tests_path),
        "--output-dir",
        str(validator_output_dir),
    ]
    return subprocess.run(
        command,
        cwd=ROOT,
        text=True,
        capture_output=True,
        check=False,
    )


def safe_case_rows(validation: dict[str, Any]) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for case in validation.get("cases", []):
        rows.append(
            {
                "case_id": case.get("case_id", "missing"),
                "validator_accepted_case": case.get("accepted") is True,
                "validator_issue_count": int(case.get("issue_count", 0) or 0),
                "validator_issues": case.get("issues", []),
            }
        )
    return rows


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "case_id",
        "validator_accepted_case",
        "validator_issue_count",
        "validator_issues",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    "case_id": row["case_id"],
                    "validator_accepted_case": row["validator_accepted_case"],
                    "validator_issue_count": row["validator_issue_count"],
                    "validator_issues": "; ".join(row["validator_issues"]),
                }
            )


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Final Binding Evidence Rejection Guard",
        "",
        "Generated by `scripts/generate_gourbin_final_binding_evidence_rejection_guard.py`.",
        "",
        "This guard validates a non-authoritative candidate file under `tmp/`",
        "and proves that schema-shaped claims alone cannot mark final",
        "particle/grid binding complete.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Validator status: `{payload['validator_status']}`.",
        f"- Validator rejected candidate: `{payload['validator_rejected_candidate']}`.",
        f"- Real evidence path exists: `{payload['real_final_binding_evidence_path_exists']}`.",
        f"- Accepted case count: `{payload['accepted_case_count']}`.",
        f"- Validator issue count: `{payload['validator_issue_count']}`.",
        f"- Candidate path: `{payload['candidate_path']}`.",
        f"- Validator output path: `{payload['validator_output_path']}`.",
        "",
        "| Case | Accepted | Issue Count | Issues |",
        "| --- | ---: | ---: | --- |",
    ]
    for case in payload["cases"]:
        lines.append(
            f"| `{case['case_id']}` | `{case['validator_accepted_case']}` | "
            f"`{case['validator_issue_count']}` | "
            f"{'; '.join(case['validator_issues'])} |"
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--contract", type=Path, default=DEFAULT_CONTRACT)
    parser.add_argument("--real-evidence", type=Path, default=DEFAULT_REAL_EVIDENCE)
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
    parser.add_argument(
        "--acceptance-tests",
        type=Path,
        default=DEFAULT_ACCEPTANCE_TESTS,
    )
    parser.add_argument("--tmp-dir", type=Path, default=DEFAULT_TMP_DIR)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    contract = load_json(args.contract)
    contract_is_ready = contract_ready(contract)
    real_evidence_exists = args.real_evidence.exists()

    args.tmp_dir.mkdir(parents=True, exist_ok=True)
    candidate_path = args.tmp_dir / "candidate_final_binding_evidence.json"
    validator_output_dir = args.tmp_dir / "validator_output"
    candidate = build_candidate(contract)
    candidate_path.write_text(json.dumps(candidate, indent=2) + "\n", encoding="utf-8")

    validator_result = run_validator(
        candidate_path=candidate_path,
        validator_output_dir=validator_output_dir,
        contract_path=args.contract,
        provenance_validation_path=args.provenance_validation,
        launch_controller_path=args.launch_controller,
        acceptance_tests_path=args.acceptance_tests,
    )
    validator_output_path = validator_output_dir / "final_binding_evidence_validation.json"
    validation = load_json(validator_output_path)
    rows = safe_case_rows(validation)
    accepted_case_count = sum(
        1 for row in rows if row["validator_accepted_case"] is True
    )
    validator_issue_count = int(validation.get("issue_count", 0) or 0)
    validator_rejected = (
        validator_result.returncode != 0
        and validation.get("status") == VALIDATOR_FAILED_STATUS
        and validation.get("final_binding_evidence_accepted") is False
        and validation.get("can_mark_final_particle_grid_bound") is False
        and accepted_case_count == 0
        and validator_issue_count > 0
    )

    validation_errors: list[str] = []
    if not contract_is_ready:
        validation_errors.append("final_binding_evidence_contract_not_ready")
    if real_evidence_exists:
        validation_errors.append("real_final_binding_evidence_path_exists")
    if workspace_path(candidate_path) == workspace_path(args.real_evidence):
        validation_errors.append("candidate_written_to_real_evidence_path")
    if not validator_output_path.exists():
        validation_errors.append("validator_output_missing")
    if not validator_rejected:
        validation_errors.append("validator_did_not_reject_non_final_candidate")
    if len(rows) != 9:
        validation_errors.append("validator_case_count_not_9")
    if accepted_case_count != 0:
        validation_errors.append("validator_accepted_candidate_cases")

    status = READY_REJECTED_STATUS if not validation_errors else FAILED_STATUS
    payload = {
        "description": "Negative-control guard proving schema-shaped final binding evidence is rejected when real final-run evidence is absent.",
        "generated_by": "scripts/generate_gourbin_final_binding_evidence_rejection_guard.py",
        "status": status,
        "scope": SCOPE,
        "contract_path": workspace_path(args.contract),
        "real_final_binding_evidence_path": workspace_path(args.real_evidence),
        "candidate_path": workspace_path(candidate_path),
        "candidate_storage": "tmp_non_authoritative_negative_control",
        "validator_output_path": workspace_path(validator_output_path),
        "validator_stdout": validator_result.stdout.strip(),
        "validator_stderr": validator_result.stderr.strip(),
        "validator_return_code": validator_result.returncode,
        "validator_status": validation.get("status", "missing"),
        "contract_ready": contract_is_ready,
        "candidate_authoritative": False,
        "candidate_written_to_real_evidence_path": False,
        "candidate_claimed_ready_surface_count": len(FINAL_SOLVER_SURFACES),
        "candidate_claimed_case_count": len(candidate.get("cases", [])),
        "candidate_claimed_final_run_validated_count": len(
            candidate.get("cases", [])
        ),
        "candidate_claimed_provenance_ready_count": len(candidate.get("cases", [])),
        "candidate_claimed_true_field_names": [
            "final_particle_grid_bound",
            "source_is_real_final_solver_run",
            "cases[].final_run_validated",
            "cases[].final_solver_provenance_ready",
        ],
        "real_final_binding_evidence_path_exists": real_evidence_exists,
        "validator_rejected_candidate": validator_rejected,
        "final_binding_evidence_accepted": False,
        "can_mark_final_particle_grid_bound": False,
        "final_particle_grid_bound": False,
        "launch_allowed": False,
        "would_start_warpx": False,
        "would_allocate_simulation_arrays": False,
        "would_write_final_solver_provenance": False,
        "would_promote_manifest": False,
        "final_run_validated": False,
        "case_count": len(rows),
        "accepted_case_count": accepted_case_count,
        "validator_issue_count": validator_issue_count,
        "validator_issues": validation.get("issues", []),
        "validation_error_count": len(validation_errors),
        "validation_errors": validation_errors,
        "cases": rows,
    }

    args.output_dir.mkdir(parents=True, exist_ok=True)
    json_path = args.output_dir / "final_binding_evidence_rejection_guard.json"
    csv_path = args.output_dir / "final_binding_evidence_rejection_guard.csv"
    md_path = args.output_dir / "final_binding_evidence_rejection_guard.md"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_csv(csv_path, rows)
    write_markdown(md_path, payload)
    print(
        "Wrote final binding evidence rejection guard; "
        f"status={status} validator_status={payload['validator_status']} "
        f"accepted_cases={accepted_case_count}"
    )
    if status == FAILED_STATUS:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
