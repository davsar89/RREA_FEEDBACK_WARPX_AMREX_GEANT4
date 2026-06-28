"""Validate future final binding evidence for Gourbin paper runs.

The current expected result is a passing missing-evidence state: the contract is
ready, but ``runs_gourbin_2024/final_binding_evidence.json`` does not exist.
Only a real final solver execution plus final provenance validation may make
this validator accept final particle/grid binding.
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
DEFAULT_EVIDENCE = ROOT / "runs_gourbin_2024" / "final_binding_evidence.json"
DEFAULT_PROVENANCE_VALIDATION = (
    ROOT / "runs_gourbin_2024" / "final_solver_provenance_validation.json"
)
DEFAULT_LAUNCH_CONTROLLER = ROOT / "runs_gourbin_2024" / "final_scan_launch_controller.json"
DEFAULT_ACCEPTANCE_TESTS = (
    ROOT / "runs_gourbin_2024" / "final_bound_surface_acceptance_tests.json"
)
DEFAULT_OUTPUT_DIR = ROOT / "runs_gourbin_2024"

PASS_STATUS = "final_binding_evidence_validation_passed"
MISSING_STATUS = "final_binding_evidence_validation_ready_missing_final_binding_evidence"
FAILED_STATUS = "final_binding_evidence_validation_failed"
VALIDATION_SCOPE = "final_binding_evidence_validation_only_not_paper_promotion"
CONTRACT_STATUS = "final_binding_evidence_contract_ready_not_final_runs"
CONTRACT_SCOPE = "final_binding_evidence_contract_only_not_final_binding_not_final_runs"
EVIDENCE_STATUS = "final_binding_evidence_ready"
EVIDENCE_SCOPE = "final_binding_evidence_from_real_final_solver_runs"
ACCEPTANCE_DEFINITIONS_STATUS = (
    "final_bound_surface_acceptance_tests_ready_not_executed"
)
ACCEPTANCE_DEFINITIONS_SCOPE = (
    "acceptance_tests_only_not_final_solver_runs_not_paper_promotion"
)
ACCEPTANCE_PASSED_STATUS = "final_bound_surface_acceptance_tests_passed"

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


def equivalent_workspace_paths(left: str | Path, right: str | Path) -> bool:
    return workspace_path(resolve_workspace_path(left)) == workspace_path(
        resolve_workspace_path(right)
    )


def int_value(value: Any, default: int = -1) -> int:
    try:
        return int(value)
    except (TypeError, ValueError):
        return default


def contract_cases(contract: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {
        str(case.get("case_id")): case
        for case in contract.get("cases", [])
        if case.get("case_id")
    }


def launch_cases(payload: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {
        str(case.get("case_id")): case
        for case in payload.get("cases", [])
        if case.get("case_id")
    }


def contract_ready(contract: dict[str, Any]) -> bool:
    required_fields = set(contract.get("required_top_level_fields", []))
    required_case_fields = set(contract.get("required_case_fields", []))
    return (
        contract.get("status") == CONTRACT_STATUS
        and contract.get("scope") == CONTRACT_SCOPE
        and int_value(contract.get("case_count")) == 9
        and int_value(contract.get("validation_error_count")) == 0
        and set(contract.get("required_final_solver_surfaces", []))
        == set(FINAL_SOLVER_SURFACES)
        and {
            "status",
            "scope",
            "final_particle_grid_bound",
            "ready_final_solver_surfaces",
            "unbound_final_solver_surfaces",
            "final_bound_surface_acceptance_tests_path",
            "accepted_final_surface_count",
            "surface_acceptance_proven",
            "cases",
        }.issubset(required_fields)
        and {
            "case_id",
            "run_dir",
            "final_solver_provenance_path",
            "surface_acceptance_tests_passed",
            "output_package_files",
        }.issubset(required_case_fields)
        and contract.get("contract_is_final_binding_evidence") is False
        and contract.get("contract_is_approval") is False
        and contract.get("launch_allowed") is False
        and contract.get("final_particle_grid_bound") is False
        and contract.get("final_run_validated") is False
    )


def acceptance_definitions_ready(payload: dict[str, Any]) -> bool:
    tests = payload.get("acceptance_tests", [])
    surfaces = payload.get("surfaces", [])
    required_surfaces = set(FINAL_SOLVER_SURFACES) | {"final_particle_grid_bound"}
    return (
        payload.get("status") == ACCEPTANCE_DEFINITIONS_STATUS
        and payload.get("scope") == ACCEPTANCE_DEFINITIONS_SCOPE
        and payload.get("acceptance_definitions_ready") is True
        and int_value(payload.get("case_count")) == 9
        and int_value(payload.get("surface_count")) == 6
        and int_value(payload.get("acceptance_test_count")) == 18
        and int_value(payload.get("accepted_final_surface_count")) == 0
        and payload.get("surface_acceptance_proven") is False
        and payload.get("final_particle_grid_bound") is False
        and int_value(payload.get("ready_final_solver_surface_count")) == 0
        and int_value(payload.get("unbound_final_solver_surface_count")) == 5
        and payload.get("launch_allowed") is False
        and {str(surface.get("surface_id")) for surface in surfaces}
        == required_surfaces
        and all(
            surface.get("surface_acceptance_proven") is False
            for surface in surfaces
        )
        and all(test.get("test_passed") is False for test in tests)
        and all(
            test.get("current_evidence_is_sufficient") is False for test in tests
        )
    )


def acceptance_tests_passed(payload: dict[str, Any]) -> bool:
    tests = payload.get("acceptance_tests", [])
    surfaces = payload.get("surfaces", [])
    required_surfaces = set(FINAL_SOLVER_SURFACES) | {"final_particle_grid_bound"}
    return (
        payload.get("status") == ACCEPTANCE_PASSED_STATUS
        and int_value(payload.get("case_count")) == 9
        and int_value(payload.get("surface_count")) == 6
        and int_value(payload.get("acceptance_test_count")) == 18
        and int_value(payload.get("accepted_final_surface_count")) == 6
        and payload.get("surface_acceptance_proven") is True
        and {str(surface.get("surface_id")) for surface in surfaces}
        == required_surfaces
        and all(
            surface.get("surface_acceptance_proven") is True
            for surface in surfaces
        )
        and all(
            surface.get("surface_can_be_marked_ready") is True
            for surface in surfaces
        )
        and all(test.get("test_passed") is True for test in tests)
        and all(
            test.get("current_evidence_is_sufficient") is True for test in tests
        )
    )


def required_field_issues(
    payload: dict[str, Any], fields: list[str], prefix: str
) -> list[str]:
    missing = [field for field in fields if field not in payload]
    return [f"{prefix}_fields_missing:" + ",".join(missing)] if missing else []


def expected_output_files(contract_case: dict[str, Any]) -> set[str]:
    return {
        workspace_path(path)
        for path in contract_case.get("expected_output_package_files", [])
    }


def validate_case(
    case_id: str,
    evidence_case: dict[str, Any],
    contract_case: dict[str, Any],
    launch_case: dict[str, Any],
    *,
    evidence_present: bool,
) -> dict[str, Any]:
    issues: list[str] = []
    if not evidence_present:
        issues.append("final_binding_evidence_missing")
    elif not evidence_case:
        issues.append("case_missing_from_final_binding_evidence")
    else:
        issues.extend(
            required_field_issues(
                evidence_case,
                list(contract_case.get("required_case_fields", []))
                if contract_case.get("required_case_fields")
                else [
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
                ],
                "case_required",
            )
        )
        if evidence_case.get("case_id") != case_id:
            issues.append("case_id_mismatch")
        if contract_case and not equivalent_workspace_paths(
            evidence_case.get("run_dir", ""),
            contract_case.get("run_dir", ""),
        ):
            issues.append("run_dir_mismatch")
        if contract_case and not equivalent_workspace_paths(
            evidence_case.get("final_solver_provenance_path", ""),
            contract_case.get("expected_final_solver_provenance_path", ""),
        ):
            issues.append("final_solver_provenance_path_mismatch")
        expected_transaction = str(contract_case.get("launch_transaction_id", ""))
        if expected_transaction and evidence_case.get("launch_transaction_id") != expected_transaction:
            issues.append("launch_transaction_id_mismatch")
        if set(evidence_case.get("ready_final_solver_surfaces", [])) != set(
            FINAL_SOLVER_SURFACES
        ):
            issues.append("case_ready_final_solver_surfaces_mismatch")
        if evidence_case.get("final_run_validated") is not True:
            issues.append("case_final_run_validated_not_true")
        if evidence_case.get("final_solver_provenance_ready") is not True:
            issues.append("case_final_solver_provenance_ready_not_true")
        if evidence_case.get("surface_acceptance_tests_passed") is not True:
            issues.append("case_surface_acceptance_tests_not_passed")
        if evidence_case.get("single_real_electron_records_used") is not False:
            issues.append("case_uses_single_real_electron_records")
        expected_files = expected_output_files(contract_case)
        observed_files = {
            workspace_path(path) for path in evidence_case.get("output_package_files", [])
        }
        if expected_files and observed_files != expected_files:
            issues.append("case_output_package_files_mismatch")
        missing_files = [
            path for path in sorted(observed_files) if not resolve_workspace_path(path).exists()
        ]
        if missing_files:
            issues.append("case_output_package_files_missing_on_disk")
        if launch_case and launch_case.get("launch_transaction_attempted") is not True:
            issues.append("launch_transaction_not_attempted")
    return {
        "case_id": case_id,
        "evidence_case_present": bool(evidence_case),
        "run_dir": workspace_path(
            evidence_case.get("run_dir", contract_case.get("run_dir", ""))
        ),
        "launch_transaction_id": evidence_case.get(
            "launch_transaction_id", contract_case.get("launch_transaction_id", "")
        ),
        "final_solver_provenance_path": workspace_path(
            evidence_case.get(
                "final_solver_provenance_path",
                contract_case.get("expected_final_solver_provenance_path", ""),
            )
        ),
        "final_run_validated": evidence_case.get("final_run_validated", False),
        "final_solver_provenance_ready": evidence_case.get(
            "final_solver_provenance_ready", False
        ),
        "surface_acceptance_tests_passed": evidence_case.get(
            "surface_acceptance_tests_passed", False
        ),
        "ready_final_solver_surface_count": len(
            evidence_case.get("ready_final_solver_surfaces", [])
        ),
        "single_real_electron_records_used": evidence_case.get(
            "single_real_electron_records_used", False
        ),
        "accepted": not issues,
        "issue_count": len(issues),
        "issues": issues,
    }


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "case_id",
                "evidence_case_present",
                "accepted",
                "final_run_validated",
                "final_solver_provenance_ready",
                "surface_acceptance_tests_passed",
                "ready_final_solver_surface_count",
                "issue_count",
                "issues",
                "final_solver_provenance_path",
            ],
        )
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    "case_id": row["case_id"],
                    "evidence_case_present": row["evidence_case_present"],
                    "accepted": row["accepted"],
                    "final_run_validated": row["final_run_validated"],
                    "final_solver_provenance_ready": row[
                        "final_solver_provenance_ready"
                    ],
                    "surface_acceptance_tests_passed": row[
                        "surface_acceptance_tests_passed"
                    ],
                    "ready_final_solver_surface_count": row[
                        "ready_final_solver_surface_count"
                    ],
                    "issue_count": row["issue_count"],
                    "issues": "; ".join(row["issues"]),
                    "final_solver_provenance_path": row[
                        "final_solver_provenance_path"
                    ],
                }
            )


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Final Binding Evidence Validation",
        "",
        "Generated by `scripts/validate_gourbin_final_binding_evidence.py`.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Contract ready: `{payload['contract_ready']}`.",
        f"- Acceptance definitions ready: `{payload['acceptance_definitions_ready']}`.",
        f"- Acceptance tests passed: `{payload['acceptance_tests_passed']}`.",
        f"- Acceptance test status: `{payload['acceptance_test_status']}`.",
        f"- Final binding evidence present: `{payload['final_binding_evidence_present']}`.",
        f"- Final binding evidence accepted: `{payload['final_binding_evidence_accepted']}`.",
        f"- Can mark final particle/grid bound: `{payload['can_mark_final_particle_grid_bound']}`.",
        f"- Issue count: `{payload['issue_count']}`.",
        "",
        "| Case | Evidence Present | Accepted | Issues |",
        "| --- | ---: | ---: | --- |",
    ]
    for case in payload["cases"]:
        lines.append(
            f"| `{case['case_id']}` | `{case['evidence_case_present']}` | "
            f"`{case['accepted']}` | {'; '.join(case['issues'])} |"
        )
    lines.extend(
        [
            "",
            "This validator is intentionally non-promoting. Missing evidence is",
            "the expected current state; accepted evidence must come from real",
            "final solver runs and matching final-solver provenance validation.",
        ]
    )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--contract", type=Path, default=DEFAULT_CONTRACT)
    parser.add_argument("--evidence", type=Path, default=DEFAULT_EVIDENCE)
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
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    contract = load_json(args.contract)
    evidence_present = args.evidence.exists()
    evidence = load_json(args.evidence)
    provenance_validation = load_json(args.provenance_validation)
    launch_controller = load_json(args.launch_controller)
    acceptance_tests = load_json(args.acceptance_tests)
    contract_is_ready = contract_ready(contract)
    acceptance_definitions_are_ready = acceptance_definitions_ready(acceptance_tests)
    acceptance_tests_are_passed = acceptance_tests_passed(acceptance_tests)
    contract_by_case = contract_cases(contract)
    evidence_by_case = contract_cases(evidence)
    launch_by_case = launch_cases(launch_controller)

    top_issues: list[str] = []
    if not contract_is_ready:
        top_issues.append("final_binding_evidence_contract_not_ready")
    if not acceptance_definitions_are_ready and not acceptance_tests_are_passed:
        top_issues.append("final_bound_surface_acceptance_tests_not_ready")
    if not evidence_present:
        top_issues.append("final_binding_evidence_missing")
    else:
        top_issues.extend(
            required_field_issues(
                evidence,
                list(contract.get("required_top_level_fields", [])),
                "top_level_required",
            )
        )
        ready_surfaces = set(evidence.get("ready_final_solver_surfaces", []))
        unbound_surfaces = set(evidence.get("unbound_final_solver_surfaces", []))
        checks = [
            (
                evidence.get("status") == EVIDENCE_STATUS,
                "final_binding_evidence_status_not_ready",
            ),
            (
                evidence.get("scope") == EVIDENCE_SCOPE,
                "final_binding_evidence_scope_mismatch",
            ),
            (
                evidence.get("final_particle_grid_bound") is True,
                "final_binding_evidence_particle_grid_not_bound",
            ),
            (
                ready_surfaces == set(FINAL_SOLVER_SURFACES),
                "final_binding_evidence_ready_surface_set_mismatch",
            ),
            (
                not unbound_surfaces,
                "final_binding_evidence_unbound_surfaces_not_empty",
            ),
            (
                int_value(evidence.get("ready_final_solver_surface_count")) == 5,
                "final_binding_evidence_ready_surface_count_not_5",
            ),
            (
                int_value(evidence.get("unbound_final_solver_surface_count")) == 0,
                "final_binding_evidence_unbound_surface_count_not_0",
            ),
            (
                int_value(evidence.get("case_count")) == 9,
                "final_binding_evidence_case_count_not_9",
            ),
            (
                int_value(evidence.get("final_run_validated_count")) == 9,
                "final_binding_evidence_final_run_validated_count_not_9",
            ),
            (
                int_value(evidence.get("final_solver_provenance_ready_count")) == 9,
                "final_binding_evidence_provenance_ready_count_not_9",
            ),
            (
                equivalent_workspace_paths(
                    evidence.get("final_bound_surface_acceptance_tests_path", ""),
                    args.acceptance_tests,
                ),
                "final_binding_evidence_acceptance_tests_path_mismatch",
            ),
            (
                int_value(evidence.get("accepted_final_surface_count")) == 6,
                "final_binding_evidence_accepted_surface_count_not_6",
            ),
            (
                evidence.get("surface_acceptance_proven") is True,
                "final_binding_evidence_surface_acceptance_not_proven",
            ),
            (
                acceptance_tests_are_passed,
                "external_final_bound_surface_acceptance_tests_not_passed",
            ),
            (
                evidence.get("single_real_electron_records_used") is False,
                "final_binding_evidence_uses_single_real_electron_records",
            ),
            (
                evidence.get("source_is_real_final_solver_run") is True,
                "final_binding_evidence_not_real_final_solver_run",
            ),
            (
                provenance_validation.get("status")
                == "final_solver_provenance_validation_passed",
                "external_final_solver_provenance_validation_not_passed",
            ),
            (
                int_value(
                    provenance_validation.get("final_solver_provenance_ready_count")
                )
                == 9,
                "external_final_solver_provenance_ready_count_not_9",
            ),
        ]
        top_issues.extend(reason for passed, reason in checks if not passed)

    case_ids = sorted(contract_by_case)
    cases = [
        validate_case(
            case_id,
            evidence_by_case.get(case_id, {}),
            contract_by_case.get(case_id, {}),
            launch_by_case.get(case_id, {}),
            evidence_present=evidence_present,
        )
        for case_id in case_ids
    ]
    accepted_case_count = sum(1 for case in cases if case["accepted"] is True)
    case_issues = [
        f"{case['case_id']}:{issue}"
        for case in cases
        for issue in case["issues"]
        if issue != "final_binding_evidence_missing"
    ]
    all_issues = sorted(set(top_issues + case_issues))
    status = (
        PASS_STATUS
        if evidence_present
        and contract_is_ready
        and not all_issues
        and accepted_case_count == 9
        else MISSING_STATUS
        if (
            contract_is_ready
            and acceptance_definitions_are_ready
            and not evidence_present
            and top_issues == ["final_binding_evidence_missing"]
            and len(cases) == 9
        )
        else FAILED_STATUS
    )
    accepted = status == PASS_STATUS
    payload = {
        "description": "Non-promoting validation of future final binding evidence for Gourbin paper cases.",
        "generated_by": "scripts/validate_gourbin_final_binding_evidence.py",
        "status": status,
        "scope": VALIDATION_SCOPE,
        "contract_path": workspace_path(args.contract),
        "final_binding_evidence_path": workspace_path(args.evidence),
        "final_solver_provenance_validation_path": workspace_path(
            args.provenance_validation
        ),
        "launch_controller_path": workspace_path(args.launch_controller),
        "final_bound_surface_acceptance_tests_path": workspace_path(
            args.acceptance_tests
        ),
        "contract_ready": contract_is_ready,
        "acceptance_definitions_ready": acceptance_definitions_are_ready,
        "acceptance_tests_passed": acceptance_tests_are_passed,
        "acceptance_test_status": acceptance_tests.get("status", "missing"),
        "accepted_final_surface_count": (
            acceptance_tests.get("accepted_final_surface_count", "missing")
        ),
        "surface_acceptance_proven": acceptance_tests.get(
            "surface_acceptance_proven", "missing"
        ),
        "final_binding_evidence_present": evidence_present,
        "final_binding_evidence_accepted": accepted,
        "can_mark_final_particle_grid_bound": accepted,
        "final_particle_grid_bound": accepted,
        "launch_allowed": False,
        "would_start_warpx": False,
        "would_allocate_simulation_arrays": False,
        "would_write_final_solver_provenance": False,
        "would_promote_manifest": False,
        "case_count": len(cases),
        "accepted_case_count": accepted_case_count,
        "required_final_solver_surfaces": FINAL_SOLVER_SURFACES,
        "ready_final_solver_surface_count": 5 if accepted else 0,
        "ready_final_solver_surfaces": FINAL_SOLVER_SURFACES if accepted else [],
        "unbound_final_solver_surface_count": 0 if accepted else len(FINAL_SOLVER_SURFACES),
        "unbound_final_solver_surfaces": [] if accepted else FINAL_SOLVER_SURFACES,
        "issue_count": len(all_issues),
        "issues": all_issues,
        "cases": cases,
    }
    args.output_dir.mkdir(parents=True, exist_ok=True)
    json_path = args.output_dir / "final_binding_evidence_validation.json"
    csv_path = args.output_dir / "final_binding_evidence_validation.csv"
    md_path = args.output_dir / "final_binding_evidence_validation.md"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_csv(csv_path, cases)
    write_markdown(md_path, payload)
    print(
        "Wrote final binding evidence validation; "
        f"status={status} contract_ready={contract_is_ready} "
        f"evidence_present={evidence_present} accepted={accepted}"
    )
    if status == FAILED_STATUS:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
