"""Prove final-run validation cannot be satisfied by manifest status edits alone."""

from __future__ import annotations

import argparse
import copy
import csv
import json
from pathlib import Path
from typing import Any

from validate_gourbin_final_runs import (
    DEFAULT_ANALYTIC_JSON,
    DEFAULT_CONVERGENCE_SUMMARY,
    DEFAULT_FINAL_SOLVER_PROVENANCE_VALIDATION,
    DEFAULT_MANIFEST,
    DEFAULT_RESEARCH_SOLVER_REQUIREMENTS,
    DEFAULT_SCAN_SUMMARY,
    DEFAULT_TARGETS_JSON,
    load_json,
    validate_paper_promotion_gate,
    validate_research_solver_requirements,
    validate_run,
    workspace_path,
)


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT_DIR = ROOT / "runs_gourbin_2024"

READY_STATUS = "final_validator_promotion_guard_ready_status_only_promotion_refused"
FAILED_STATUS = "final_validator_promotion_guard_failed"
SCOPE = "validation_guard_only_not_manifest_write_not_final_promotion"


def promoted_status_run(run: dict[str, Any]) -> dict[str, Any]:
    mutated = copy.deepcopy(run)
    mutated["validation_status"] = "passed"
    mutated["validation_notes"] = (
        "In-memory guard mutation only: manifest status changed to passed "
        "without final-solver provenance."
    )
    return mutated


def build_payload(args: argparse.Namespace) -> dict[str, Any]:
    manifest = load_json(args.manifest)
    research_solver_gate = validate_research_solver_requirements(
        args.research_solver_requirements
    )
    provenance_gate = load_json(args.final_solver_provenance_validation)
    promotion_gate = validate_paper_promotion_gate(
        args.scan_summary,
        args.targets_json,
        args.analytic_json,
        args.convergence_summary,
    )
    mutated_runs = [promoted_status_run(run) for run in manifest.get("runs", [])]
    validations = [
        validate_run(
            run,
            research_solver_gate,
            promotion_gate,
            provenance_gate,
            require_final_provenance=True,
        )
        for run in mutated_runs
    ]
    failed = [run for run in validations if run.get("validation_status") != "passed"]
    provenance_blocked = [
        run
        for run in validations
        if "final solver provenance validation has not passed"
        in run.get("failure_reasons", [])
        and "final_solver_provenance.json is missing"
        in run.get("failure_reasons", [])
    ]
    physics_evidence_blocked = [
        run
        for run in validations
        if run.get("final_physics_evidence_ready") is False
        and run.get("final_physics_evidence_errors")
    ]
    artifact_clean = all(
        not run.get("missing_files")
        and not run.get("schema_errors")
        and not run.get("same_setup_certification_errors")
        and not run.get("seed_schedule_errors")
        and not run.get("seed_schedule_output_errors")
        for run in validations
    )
    physics_evidence_state_ok = len(physics_evidence_blocked) in {0, len(validations)}
    ready = (
        len(validations) == 9
        and len(failed) == 9
        and len(provenance_blocked) == 9
        and physics_evidence_state_ok
        and artifact_clean
        and all(
            run.get("manifest_validation_status") == "passed"
            for run in validations
        )
        and all(
            run.get("final_solver_provenance_ready") is False
            for run in validations
        )
    )
    return {
        "description": "In-memory final validator guard against status-only manifest promotion.",
        "generated_by": "scripts/generate_gourbin_final_validator_promotion_guard.py",
        "status": READY_STATUS if ready else FAILED_STATUS,
        "scope": SCOPE,
        "manifest_path": workspace_path(args.manifest),
        "manifest_was_modified": False,
        "writes_manifest": False,
        "writes_final_solver_provenance": False,
        "promotes_runs": False,
        "mutated_status_in_memory": "passed",
        "run_count": len(validations),
        "status_only_manifest_pass_count": len(
            [
                run
                for run in validations
                if run.get("manifest_validation_status") == "passed"
            ]
        ),
        "validated_run_count_after_status_only_mutation": len(validations) - len(failed),
        "failed_run_count_after_status_only_mutation": len(failed),
        "provenance_blocked_case_count": len(provenance_blocked),
        "physics_evidence_blocked_case_count": len(physics_evidence_blocked),
        "final_solver_provenance_validation_status": provenance_gate.get(
            "status", "missing"
        ),
        "final_solver_provenance_ready_count": provenance_gate.get(
            "final_solver_provenance_ready_count", 0
        ),
        "paper_target_gate_ready": promotion_gate.get(
            "paper_target_gate_ready", False
        ),
        "convergence_gate_ready": promotion_gate.get("convergence_gate_ready", False),
        "solver_prerequisites_ready": research_solver_gate.get(
            "solver_prerequisites_ready", False
        ),
        "guard_ready": ready,
        "cases": validations,
    }


def write_csv(path: Path, cases: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "case_id",
        "manifest_validation_status",
        "validation_status",
        "final_solver_provenance_ready",
        "final_physics_evidence_ready",
        "final_physics_evidence_error_count",
        "failure_reasons",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for case in cases:
            row = {name: case.get(name, "") for name in fieldnames}
            row["final_physics_evidence_error_count"] = len(
                case.get("final_physics_evidence_errors", [])
            )
            row["failure_reasons"] = "; ".join(case.get("failure_reasons", []))
            writer.writerow(row)


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Final Validator Promotion Guard",
        "",
        "Generated by `scripts/generate_gourbin_final_validator_promotion_guard.py`.",
        "",
        "This artifact mutates manifest status in memory only. It does not write",
        "the manifest, create final-solver provenance, promote runs, or launch WarpX.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Run count: `{payload['run_count']}`.",
        f"- In-memory passed manifest statuses: `{payload['status_only_manifest_pass_count']}`.",
        f"- Validated after status-only mutation: `{payload['validated_run_count_after_status_only_mutation']}`.",
        f"- Failed after status-only mutation: `{payload['failed_run_count_after_status_only_mutation']}`.",
        f"- Provenance-blocked cases: `{payload['provenance_blocked_case_count']}`.",
        f"- Final physics-evidence-blocked cases: `{payload['physics_evidence_blocked_case_count']}`.",
        f"- Final-solver provenance validation: `{payload['final_solver_provenance_validation_status']}`.",
        "",
        "## Cases",
        "",
        "| Case | Manifest status in memory | Validation | Physics Evidence | First failures |",
        "| --- | --- | --- | ---: | --- |",
    ]
    for case in payload["cases"]:
        failures = "; ".join(case.get("failure_reasons", [])[:3])
        lines.append(
            f"| `{case['case_id']}` | `{case['manifest_validation_status']}` | "
            f"`{case['validation_status']}` | "
            f"`{case.get('final_physics_evidence_ready')}` | {failures} |"
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument(
        "--research-solver-requirements",
        type=Path,
        default=DEFAULT_RESEARCH_SOLVER_REQUIREMENTS,
    )
    parser.add_argument(
        "--final-solver-provenance-validation",
        type=Path,
        default=DEFAULT_FINAL_SOLVER_PROVENANCE_VALIDATION,
    )
    parser.add_argument("--targets-json", type=Path, default=DEFAULT_TARGETS_JSON)
    parser.add_argument("--analytic-json", type=Path, default=DEFAULT_ANALYTIC_JSON)
    parser.add_argument("--scan-summary", type=Path, default=DEFAULT_SCAN_SUMMARY)
    parser.add_argument(
        "--convergence-summary", type=Path, default=DEFAULT_CONVERGENCE_SUMMARY
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    payload = build_payload(args)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    json_path = args.output_dir / "final_validator_promotion_guard.json"
    csv_path = args.output_dir / "final_validator_promotion_guard.csv"
    md_path = args.output_dir / "final_validator_promotion_guard.md"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_csv(csv_path, payload["cases"])
    write_markdown(md_path, payload)
    print(
        "Wrote final validator promotion guard; "
        f"status={payload['status']} cases={payload['run_count']} "
        f"validated_after_status_only={payload['validated_run_count_after_status_only_mutation']}"
    )
    if payload["status"] != READY_STATUS:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
