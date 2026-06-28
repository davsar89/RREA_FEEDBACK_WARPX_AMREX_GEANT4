"""Rehearse final validation on final-driver full-schedule packages.

This applies ``validate_gourbin_final_runs.validate_run`` to the guarded
final-driver full-schedule bookkeeping output packages.  Paper target and
convergence gates are mocked ready so the rehearsal isolates artifact contract,
same-setup certification, weighted seed-schedule declarations, and schedule
output bookkeeping.  Each case is expected to fail only because the manifest
status is intentionally ``candidate_generated``.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any

from gourbin_pywarpx_final_driver import ROOT, load_json, workspace_path
from validate_gourbin_final_runs import (  # noqa: E402
    validate_research_solver_requirements,
    validate_run,
)


DEFAULT_PACKAGE_SUMMARY = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_execution_scaffold"
    / "ram_light_combined_particle_grid_binding_pilot"
    / "final_driver_full_schedule_output_package_rehearsal"
    / "final_driver_full_schedule_output_package_rehearsal_summary.json"
)
DEFAULT_CASE_MATRIX = ROOT / "cases" / "gourbin_2024" / "case_matrix.json"
DEFAULT_SEED_MANIFEST = (
    ROOT / "cases" / "gourbin_2024" / "seed_schedules" / "seed_schedule_manifest.json"
)
DEFAULT_RESEARCH_SOLVER_REQUIREMENTS = (
    ROOT / "runs_gourbin_2024" / "research_solver_requirements.json"
)
DEFAULT_OUTPUT_DIR = DEFAULT_PACKAGE_SUMMARY.parent
EXPECTED_ONLY_FAILURE_PREFIX = "manifest status is 'candidate_generated', not 'passed'"


def find_case(matrix: dict[str, Any], case_id: str) -> dict[str, Any]:
    for case in matrix.get("cases", []):
        if case.get("case_id") == case_id:
            return case
    return {}


def find_seed_case(seed_manifest: dict[str, Any], case_id: str) -> dict[str, Any]:
    for case in seed_manifest.get("cases", []):
        if case.get("case_id") == case_id:
            return case
    return {}


def build_run_entry(
    package_case: dict[str, Any],
    matrix: dict[str, Any],
    seed_manifest: dict[str, Any],
    seed_manifest_path: Path,
    requirements_path: Path,
) -> dict[str, Any]:
    case_id = str(package_case["case_id"])
    case = find_case(matrix, case_id)
    seed_case = find_seed_case(seed_manifest, case_id)
    config = case.get("paper_config", matrix.get("paper_config", {}))
    return {
        "case_id": case_id,
        "injection_rate_per_s": case.get("injection_rate_per_s"),
        "case_definition_path": workspace_path(DEFAULT_CASE_MATRIX),
        "run_dir": package_case["package_dir"],
        "same_setup_certification_path": str(
            Path(package_case["package_dir"]) / "same_setup_certification.json"
        ),
        "same_setup_certification_required": True,
        "seed_schedule_required": True,
        "seed_schedule_manifest_path": workspace_path(seed_manifest_path),
        "seed_schedule_path": seed_case.get("schedule_path", ""),
        "seed_schedule_case_id": seed_case.get("case_id", ""),
        "solver": "pywarpx_final_driver_full_schedule_rehearsal_not_final",
        "physics_package": "sampled_pilot_schema_rehearsal_not_final",
        "research_solver_requirements_path": workspace_path(requirements_path),
        "uses_weighted_macro_particle_electrons": True,
        "uses_single_real_electron_records": False,
        "low_energy_electron_representation": "grid_density_lt_1keV",
        "uses_legacy_mcc_tables": False,
        "active_macro_particle_cap_policy": {
            "seed_macro_particles": int(config.get("max_seed_macro_particles", 10_000)),
            "electron_macro_particles": int(
                config.get("max_active_electron_mps", 10_000)
            ),
            "photon_macro_particles": int(
                config.get("max_active_photon_mps", 10_000)
            ),
        },
        "validation_status": "candidate_generated",
        "validation_notes": (
            "Final-driver full-schedule output package is validator-compatible "
            "bookkeeping evidence only; not a final paper run."
        ),
        "expected_seed_macro_particles_at_final_time": case.get(
            "expected_seed_macro_particles_at_final_time"
        ),
        "seed_macro_particle_weight": case.get("seed_macro_particle_weight"),
        "injected_physical_electrons_at_final_time": case.get(
            "injected_physical_electrons_at_final_time"
        ),
    }


def write_cases_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    flat_rows = [
        {
            "case_id": row["case_id"],
            "status": row["status"],
            "missing_files": len(row["missing_files"]),
            "schema_errors": len(row["schema_errors"]),
            "certification_errors": len(row["same_setup_certification_errors"]),
            "seed_schedule_errors": len(row["seed_schedule_errors"]),
            "seed_schedule_output_errors": len(row["seed_schedule_output_errors"]),
            "failure_reasons": "; ".join(row["failure_reasons"]),
        }
        for row in rows
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(flat_rows[0].keys()))
        writer.writeheader()
        writer.writerows(flat_rows)


def write_readme(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Final Driver Full-Schedule Validator Rehearsal",
        "",
        "Generated by `scripts/gourbin_final_driver_full_schedule_validator_rehearsal.py`.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Case count: `{payload['case_count']}`.",
        f"- Only manifest-status failure count: `{payload['only_manifest_status_failure_count']}`.",
        f"- Missing file errors: `{payload['missing_file_error_count']}`.",
        f"- Schema errors: `{payload['schema_error_count']}`.",
        f"- Certification errors: `{payload['certification_error_count']}`.",
        f"- Seed schedule errors: `{payload['seed_schedule_error_count']}`.",
        f"- Seed schedule output errors: `{payload['seed_schedule_output_error_count']}`.",
        "",
        "| Case | Status | Failure Reasons |",
        "| --- | --- | --- |",
    ]
    for case in payload["cases"]:
        lines.append(
            f"| `{case['case_id']}` | `{case['status']}` | "
            f"{'; '.join(case['failure_reasons'])} |"
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package-summary", type=Path, default=DEFAULT_PACKAGE_SUMMARY)
    parser.add_argument("--case-matrix", type=Path, default=DEFAULT_CASE_MATRIX)
    parser.add_argument("--seed-manifest", type=Path, default=DEFAULT_SEED_MANIFEST)
    parser.add_argument(
        "--research-solver-requirements",
        type=Path,
        default=DEFAULT_RESEARCH_SOLVER_REQUIREMENTS,
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    package_summary = load_json(args.package_summary)
    matrix = load_json(args.case_matrix)
    seed_manifest = load_json(args.seed_manifest)
    research_solver_gate = validate_research_solver_requirements(
        args.research_solver_requirements
    )
    promotion_gate = {
        "paper_target_gate_ready": True,
        "convergence_gate_ready": True,
        "target_failed_metric_ids": [],
        "convergence_failed_metric_ids": [],
    }
    cases: list[dict[str, Any]] = []
    for package_case in package_summary.get("cases", []):
        run = build_run_entry(
            package_case,
            matrix,
            seed_manifest,
            args.seed_manifest,
            args.research_solver_requirements,
        )
        validated = validate_run(
            run,
            research_solver_gate,
            promotion_gate,
            require_final_provenance=False,
        )
        only_manifest_status_failure = (
            validated["failure_reasons"] == [EXPECTED_ONLY_FAILURE_PREFIX]
        )
        cases.append(
            {
                "case_id": validated["case_id"],
                "status": (
                    "final_driver_full_schedule_validator_rehearsal_ready_not_final_run"
                    if only_manifest_status_failure
                    else "final_driver_full_schedule_validator_rehearsal_failed"
                ),
                "validation_status": validated["validation_status"],
                "run_dir": validated["run_dir"],
                "missing_files": validated["missing_files"],
                "schema_errors": validated["schema_errors"],
                "same_setup_certification_errors": validated[
                    "same_setup_certification_errors"
                ],
                "seed_schedule_errors": validated["seed_schedule_errors"],
                "seed_schedule_output_errors": validated[
                    "seed_schedule_output_errors"
                ],
                "failure_reasons": validated["failure_reasons"],
                "only_manifest_status_failure": only_manifest_status_failure,
            }
        )

    only_manifest_count = sum(
        1 for case in cases if case["only_manifest_status_failure"] is True
    )
    missing_file_errors = sum(len(case["missing_files"]) for case in cases)
    schema_errors = sum(len(case["schema_errors"]) for case in cases)
    certification_errors = sum(
        len(case["same_setup_certification_errors"]) for case in cases
    )
    seed_errors = sum(len(case["seed_schedule_errors"]) for case in cases)
    seed_output_errors = sum(
        len(case["seed_schedule_output_errors"]) for case in cases
    )
    status = (
        "final_driver_full_schedule_validator_rehearsal_ready_not_final_runs"
        if len(cases) == 9
        and only_manifest_count == 9
        and missing_file_errors == 0
        and schema_errors == 0
        and certification_errors == 0
        and seed_errors == 0
        and seed_output_errors == 0
        else "final_driver_full_schedule_validator_rehearsal_failed"
    )
    payload = {
        "description": (
            "Non-promoting final-validator rehearsal for final-driver "
            "full-schedule output-package artifacts."
        ),
        "generated_by": (
            "scripts/gourbin_final_driver_full_schedule_validator_rehearsal.py"
        ),
        "status": status,
        "scope": (
            "final_driver_full_schedule_validator_rehearsal_only_not_final_promotion"
        ),
        "package_summary_path": workspace_path(args.package_summary),
        "research_solver_requirements_path": workspace_path(
            args.research_solver_requirements
        ),
        "case_count": len(cases),
        "only_manifest_status_failure_count": only_manifest_count,
        "expected_failure_reason": EXPECTED_ONLY_FAILURE_PREFIX,
        "missing_file_error_count": missing_file_errors,
        "schema_error_count": schema_errors,
        "certification_error_count": certification_errors,
        "seed_schedule_error_count": seed_errors,
        "seed_schedule_output_error_count": seed_output_errors,
        "paper_target_and_convergence_gates_mocked_ready": True,
        "final_run_validated_count": 0,
        "cases": cases,
    }
    args.output_dir.mkdir(parents=True, exist_ok=True)
    summary_json = (
        args.output_dir / "final_driver_full_schedule_validator_rehearsal_summary.json"
    )
    summary_csv = (
        args.output_dir / "final_driver_full_schedule_validator_rehearsal_cases.csv"
    )
    readme = args.output_dir / "final_driver_full_schedule_validator_rehearsal.md"
    summary_json.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_cases_csv(summary_csv, cases)
    write_readme(readme, payload)
    print(
        "Wrote final-driver full-schedule validator rehearsal; "
        f"status={status} cases={len(cases)} only_manifest={only_manifest_count}"
    )
    if status != "final_driver_full_schedule_validator_rehearsal_ready_not_final_runs":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
