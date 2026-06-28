"""Audit what still blocks Gourbin final-run promotion.

This script does not promote any run. It reads the current final-run manifest
and validation report, then separates artifact/readiness errors from the two
remaining honest promotion blockers:

* manifest entries are not marked ``passed``;
* manifest entries still point to candidate/non-final solver provenance.

The output is intended to keep the path to validated paper runs explicit without
allowing a status-only promotion.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_MANIFEST = ROOT / "runs_gourbin_2024" / "run_manifest.json"
DEFAULT_VALIDATION = ROOT / "runs_gourbin_2024" / "run_validation_report.json"
DEFAULT_REQUIREMENTS = ROOT / "runs_gourbin_2024" / "research_solver_requirements.json"
DEFAULT_PROVENANCE_VALIDATION = (
    ROOT / "runs_gourbin_2024" / "final_solver_provenance_validation.json"
)
DEFAULT_OUTPUT_DIR = ROOT / "runs_gourbin_2024"
READY_STATUS_PROVENANCE_AND_PHYSICS_MISSING = (
    "final_promotion_readiness_audit_ready_final_solver_provenance_and_physics_"
    "evidence_missing"
)
READY_STATUS_PROVENANCE_MISSING = (
    "final_promotion_readiness_audit_ready_final_solver_provenance_missing"
)
FAILED_STATUS = "final_promotion_readiness_audit_failed"
EXPECTED_PROVENANCE_VALIDATION_STATUS = (
    "final_solver_provenance_validation_ready_missing_final_solver_evidence"
)
BASE_EXPECTED_BLOCKERS = {
    "manifest_status_not_passed",
    "final_solver_provenance_missing",
}


def load_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def workspace_path(path: Path | str) -> str:
    item = Path(path)
    try:
        return str(item.resolve().relative_to(ROOT))
    except (OSError, ValueError):
        return str(path)


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def manifest_by_case(manifest: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {str(run.get("case_id")): run for run in manifest.get("runs", [])}


def provenance_by_case(
    provenance_validation: dict[str, Any],
) -> dict[str, dict[str, Any]]:
    return {
        str(case.get("case_id")): case
        for case in provenance_validation.get("cases", [])
        if case.get("case_id")
    }


def case_audit(
    validation_case: dict[str, Any],
    manifest_case: dict[str, Any],
    provenance_case: dict[str, Any],
) -> dict[str, Any]:
    case_id = str(validation_case.get("case_id", ""))
    manifest_status = str(manifest_case.get("validation_status", "missing"))
    artifact_errors = (
        list(validation_case.get("missing_files", []))
        + list(validation_case.get("schema_errors", []))
        + list(validation_case.get("same_setup_certification_errors", []))
        + list(validation_case.get("seed_schedule_errors", []))
        + list(validation_case.get("seed_schedule_output_errors", []))
    )
    artifact_contract_ready = not artifact_errors
    final_physics_errors = list(validation_case.get("final_physics_evidence_errors", []))
    final_physics_ready = validation_case.get("final_physics_evidence_ready") is True
    provenance_ready = provenance_case.get("final_solver_provenance_ready") is True
    blockers: list[str] = []
    if manifest_status != "passed":
        blockers.append("manifest_status_not_passed")
    if not provenance_ready:
        blockers.append("final_solver_provenance_missing")
    if not final_physics_ready:
        blockers.append("final_physics_evidence_missing")
    if artifact_errors:
        blockers.append("artifact_or_certificate_errors_present")
    expected_blockers = set(BASE_EXPECTED_BLOCKERS)
    if not final_physics_ready:
        expected_blockers.add("final_physics_evidence_missing")
    return {
        "case_id": case_id,
        "manifest_status": manifest_status,
        "validator_status": validation_case.get("validation_status"),
        "artifact_contract_ready": artifact_contract_ready,
        "artifact_error_count": len(artifact_errors),
        "final_physics_evidence_ready": final_physics_ready,
        "final_physics_evidence_error_count": len(final_physics_errors),
        "final_solver_provenance_ready": provenance_ready,
        "final_solver_provenance_path": provenance_case.get(
            "provenance_path", "missing"
        ),
        "final_solver_provenance_issues": provenance_case.get("issues", []),
        "solver": manifest_case.get("solver", "missing"),
        "physics_package": manifest_case.get("physics_package", "missing"),
        "promotion_blockers": blockers,
        "expected_blockers": sorted(expected_blockers),
        "only_expected_blockers": set(blockers) == expected_blockers,
        "can_promote_now": False,
    }


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Final Promotion Readiness Audit",
        "",
        "Generated by `scripts/gourbin_final_promotion_readiness_audit.py`.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Case count: `{payload['case_count']}`.",
        f"- Artifact-ready cases: `{payload['artifact_contract_ready_count']}`.",
        f"- Final physics-evidence-ready cases: `{payload['final_physics_evidence_ready_count']}`.",
        f"- Final-solver provenance-ready cases: `{payload['final_solver_provenance_ready_count']}`.",
        f"- Final-solver provenance validation status: `{payload['final_solver_provenance_validation_status']}`.",
        f"- Candidate status blocker count: `{payload['manifest_status_not_passed_count']}`.",
        f"- Auto-promotion allowed: `{payload['auto_promotion_allowed']}`.",
        "",
        "| Case | Artifact Ready | Physics Evidence | Solver Provenance | Manifest Status | Blockers |",
        "| --- | ---: | ---: | ---: | --- | --- |",
    ]
    for case in payload["cases"]:
        lines.append(
            f"| `{case['case_id']}` | `{case['artifact_contract_ready']}` | "
            f"`{case['final_physics_evidence_ready']}` | "
            f"`{case['final_solver_provenance_ready']}` | "
            f"`{case['manifest_status']}` | "
            f"{', '.join(case['promotion_blockers'])} |"
        )
    lines.extend(
        [
            "",
            "This audit is intentionally non-promoting. A run can be marked",
            "`passed` only after final-solver provenance replaces the current",
            "candidate/non-final manifest entries and the real final validator",
            "reports no failure reasons.",
        ]
    )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--validation", type=Path, default=DEFAULT_VALIDATION)
    parser.add_argument("--requirements", type=Path, default=DEFAULT_REQUIREMENTS)
    parser.add_argument(
        "--provenance-validation",
        type=Path,
        default=DEFAULT_PROVENANCE_VALIDATION,
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    manifest = load_json(args.manifest)
    validation = load_json(args.validation)
    requirements = load_json(args.requirements)
    provenance_validation = load_json(args.provenance_validation)
    manifest_cases = manifest_by_case(manifest)
    provenance_cases = provenance_by_case(provenance_validation)
    cases = [
        case_audit(
            validation_case,
            manifest_cases.get(str(validation_case.get("case_id")), {}),
            provenance_cases.get(str(validation_case.get("case_id")), {}),
        )
        for validation_case in validation.get("runs", [])
    ]
    artifact_ready_count = sum(
        1 for case in cases if case["artifact_contract_ready"] is True
    )
    provenance_ready_count = sum(
        1 for case in cases if case["final_solver_provenance_ready"] is True
    )
    final_physics_ready_count = sum(
        1 for case in cases if case["final_physics_evidence_ready"] is True
    )
    manifest_status_not_passed_count = sum(
        1 for case in cases if "manifest_status_not_passed" in case["promotion_blockers"]
    )
    only_expected_blocker_count = sum(
        1 for case in cases if case["only_expected_blockers"] is True
    )
    nonexpected_cases = [
        case["case_id"] for case in cases if case["only_expected_blockers"] is not True
    ]
    solver_prerequisites_ready = (
        validation.get("research_solver_requirements", {}).get(
            "solver_prerequisites_ready"
        )
        is True
    )
    paper_gate = validation.get("paper_promotion_gate", {})
    paper_target_gate_ready = paper_gate.get("paper_target_gate_ready") is True
    convergence_gate_ready = paper_gate.get("convergence_gate_ready") is True
    provenance_validation_status = provenance_validation.get("status", "missing")
    provenance_validation_contract_ready = (
        provenance_validation.get("contract_ready") is True
    )
    final_physics_state_ok = final_physics_ready_count in {0, len(cases)}
    status_ready = (
        len(cases) == 9
        and artifact_ready_count == 9
        and final_physics_state_ok
        and provenance_ready_count == 0
        and manifest_status_not_passed_count == 9
        and only_expected_blocker_count == 9
        and solver_prerequisites_ready
        and paper_target_gate_ready
        and convergence_gate_ready
        and provenance_validation_status == EXPECTED_PROVENANCE_VALIDATION_STATUS
        and provenance_validation_contract_ready
    )
    status = (
        READY_STATUS_PROVENANCE_MISSING
        if status_ready and final_physics_ready_count == len(cases)
        else READY_STATUS_PROVENANCE_AND_PHYSICS_MISSING
        if status_ready and final_physics_ready_count == 0
        else FAILED_STATUS
    )
    current_expected_blockers = set(BASE_EXPECTED_BLOCKERS)
    if final_physics_ready_count == 0:
        current_expected_blockers.add("final_physics_evidence_missing")
    elif final_physics_ready_count not in {0, len(cases)}:
        current_expected_blockers.add("partial_final_physics_evidence")
    payload = {
        "description": "Non-promoting audit of remaining blockers before Gourbin final-run promotion.",
        "generated_by": "scripts/gourbin_final_promotion_readiness_audit.py",
        "status": status,
        "scope": "final_promotion_readiness_audit_only_not_final_promotion",
        "manifest_path": workspace_path(args.manifest),
        "validation_report_path": workspace_path(args.validation),
        "research_solver_requirements_path": workspace_path(args.requirements),
        "final_solver_provenance_validation_path": workspace_path(
            args.provenance_validation
        ),
        "final_solver_provenance_validation_status": provenance_validation_status,
        "final_solver_provenance_validation_contract_ready": (
            provenance_validation_contract_ready
        ),
        "case_count": len(cases),
        "artifact_contract_ready_count": artifact_ready_count,
        "final_physics_evidence_ready_count": final_physics_ready_count,
        "final_physics_evidence_missing_count": len(cases)
        - final_physics_ready_count,
        "final_solver_provenance_ready_count": provenance_ready_count,
        "manifest_status_not_passed_count": manifest_status_not_passed_count,
        "only_expected_blocker_count": only_expected_blocker_count,
        "nonexpected_blocker_cases": nonexpected_cases,
        "solver_prerequisites_ready": solver_prerequisites_ready,
        "paper_target_gate_ready": paper_target_gate_ready,
        "convergence_gate_ready": convergence_gate_ready,
        "research_solver_ready": requirements.get("research_solver_ready"),
        "auto_promotion_allowed": False,
        "expected_blockers": sorted(current_expected_blockers),
        "cases": cases,
    }
    args.output_dir.mkdir(parents=True, exist_ok=True)
    summary_json = args.output_dir / "final_promotion_readiness_audit.json"
    summary_csv = args.output_dir / "final_promotion_readiness_audit.csv"
    summary_md = args.output_dir / "final_promotion_readiness_audit.md"
    summary_json.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_csv(summary_csv, cases)
    write_markdown(summary_md, payload)
    print(
        "Wrote final promotion readiness audit; "
        f"status={status} cases={len(cases)} artifact_ready={artifact_ready_count} "
        f"physics_ready={final_physics_ready_count} "
        f"provenance_ready={provenance_ready_count}"
    )
    if status not in {
        READY_STATUS_PROVENANCE_MISSING,
        READY_STATUS_PROVENANCE_AND_PHYSICS_MISSING,
    }:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
