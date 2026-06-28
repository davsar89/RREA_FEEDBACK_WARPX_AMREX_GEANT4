"""Generate the final-run manifest scaffold for Gourbin 2024 paper cases.

The manifest is not a claim that final paper runs have been completed.  It
creates the validation ledger expected by the reproduction audit, with every
case initially marked as not run.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CASE_MATRIX = ROOT / "cases" / "gourbin_2024" / "case_matrix.json"
DEFAULT_REQUIRED_SCHEMA = ROOT / "cases" / "gourbin_2024" / "required_outputs_schema.json"
DEFAULT_OUTPUT_DIR = ROOT / "runs_gourbin_2024"
DEFAULT_RESEARCH_SOLVER_REQUIREMENTS = (
    ROOT / "runs_gourbin_2024" / "research_solver_requirements.json"
)
DEFAULT_SEED_SCHEDULE_MANIFEST = (
    ROOT / "cases" / "gourbin_2024" / "seed_schedules" / "seed_schedule_manifest.json"
)

CONCRETE_OUTPUT_FILES = [
    "time_series.csv",
    "density_profile.csv",
    "field_profile.csv",
    "summary.json",
    "field_collapse_metrics.json",
    "macro_particle_counts.csv",
    "low_energy_density_lt_1keV.npz",
]


def load_json(path: Path) -> dict[str, Any]:
    with path.open("r", encoding="utf-8") as handle:
        return json.load(handle)


def workspace_path(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(ROOT))
    except ValueError:
        return str(path)


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def build_run_entry(
    case: dict[str, Any],
    output_dir: Path,
    requirements_path: Path,
    seed_schedule_manifest_path: Path,
    seed_schedule_by_case: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    case_id = str(case["case_id"])
    run_dir = output_dir / case_id
    seed_schedule = seed_schedule_by_case.get(case_id, {})
    required_file_paths = [run_dir / name for name in CONCRETE_OUTPUT_FILES]
    required_paths = [workspace_path(path) for path in required_file_paths]
    required_outputs_present = all(path.exists() for path in required_file_paths)
    if required_outputs_present:
        solver = "ram_light_weighted_reduced_rz_candidate"
        physics_package = "process_validated_reduced_rz_candidate_not_final"
        validation_status = "candidate_generated"
        validation_notes = (
            "Candidate weighted RZ outputs are present and schema-checkable, "
            "but this is not a passed final paper run. Promotion to passed "
            "requires the research-solver readiness gate, paper-grade physics, "
            "and all target/convergence validation to pass."
        )
    else:
        solver = "final_research_grade_solver_not_selected"
        physics_package = "research_solver_requirements_not_satisfied"
        validation_status = "not_run"
        validation_notes = (
            "Placeholder entry. Replace this status with passed only after a "
            "research-grade final solver run exists and all required outputs "
            "pass validation. Electron particles are weighted macro-particles; "
            "single-real-electron records are not allowed for paper-scale counts."
        )
    return {
        "case_id": case_id,
        "injection_rate_per_s": case["injection_rate_per_s"],
        "case_definition_path": str(
            Path("cases") / "gourbin_2024" / "cases" / f"{case_id}.json"
        ),
        "run_dir": workspace_path(run_dir),
        "same_setup_certification_path": workspace_path(
            run_dir / "same_setup_certification.json"
        ),
        "same_setup_certification_required": True,
        "seed_schedule_required": True,
        "seed_schedule_manifest_path": workspace_path(seed_schedule_manifest_path),
        "seed_schedule_path": seed_schedule.get("schedule_path", ""),
        "seed_schedule_case_id": seed_schedule.get("case_id", ""),
        "solver": solver,
        "physics_package": physics_package,
        "research_solver_requirements_path": workspace_path(requirements_path),
        "uses_weighted_macro_particle_electrons": True,
        "uses_single_real_electron_records": False,
        "low_energy_electron_representation": "grid_density_lt_1keV",
        "uses_legacy_mcc_tables": False,
        "active_macro_particle_cap_policy": {
            "seed_macro_particles": 10_000,
            "electron_macro_particles": 10_000,
            "photon_macro_particles": 10_000,
        },
        "validation_status": validation_status,
        "validation_notes": validation_notes,
        "candidate_required_outputs_present": required_outputs_present,
        "required_output_paths": required_paths,
        "output_requirements": case.get("required_outputs", []),
        "seed_macro_particle_weight": case.get("seed_macro_particle_weight"),
        "expected_seed_macro_particles_at_final_time": case.get(
            "expected_seed_macro_particles_at_final_time"
        ),
        "injected_physical_electrons_at_final_time": case.get(
            "injected_physical_electrons_at_final_time"
        ),
    }


def write_readme(path: Path, manifest: dict[str, Any]) -> None:
    candidate_count = manifest.get("candidate_run_count", 0)
    lines = [
        "# Gourbin 2024 Final Run Manifest",
        "",
        "Generated by `scripts/generate_gourbin_run_manifest.py`.",
        "",
        "This directory is the validation ledger for the final paper-geometry",
        "scan. Entries may be `not_run` or `candidate_generated`, but they",
        "must remain unvalidated until a research-grade solver run satisfies",
        "the readiness gate and target/convergence checks.",
        "",
        "## Current State",
        "",
        f"- Total paper cases: `{manifest['run_count']}`.",
        f"- Candidate packaged runs: `{candidate_count}`.",
        "- Validated paper runs: `0`.",
        f"- Status: `{manifest['status']}`.",
        "",
        "The reproduction audit must keep `deliverable.validated_paper_runs`",
        "failing until all nine entries have `validation_status = passed` and",
        "their required output files exist.",
        "",
        "The companion `research_solver_requirements.json` file is a separate",
        "readiness gate. It must report `research_solver_ready = true` before",
        "any final paper run can pass validation. It also records that electron",
        "particle records are weighted macro-particles, not single real",
        "electrons, and that low-energy electrons are represented as grid",
        "density.",
        "",
        "Each manifest entry also points to one deterministic weighted seed",
        "schedule under `cases/gourbin_2024/seed_schedules`. The final",
        "validator checks that this source schedule matches the case id,",
        "macro-particle count, seed weight, 1 MeV energy, and represented",
        "physical injected-electron count before a run can be promoted.",
        "",
        "Run `python scripts\\validate_gourbin_final_runs.py` after any final",
        "solver attempt. That validator writes `run_validation_report.json`,",
        "`run_validation_report.csv`, and `run_validation_report.md` with",
        "per-case output/schema failure reasons.",
        "",
    ]
    path.write_text("\n".join(lines), encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-matrix", type=Path, default=DEFAULT_CASE_MATRIX)
    parser.add_argument("--required-output-schema", type=Path, default=DEFAULT_REQUIRED_SCHEMA)
    parser.add_argument(
        "--research-solver-requirements",
        type=Path,
        default=DEFAULT_RESEARCH_SOLVER_REQUIREMENTS,
    )
    parser.add_argument(
        "--seed-schedule-manifest",
        type=Path,
        default=DEFAULT_SEED_SCHEDULE_MANIFEST,
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    case_matrix = load_json(args.case_matrix)
    required_schema = load_json(args.required_output_schema)
    research_requirements = (
        load_json(args.research_solver_requirements)
        if args.research_solver_requirements.exists()
        else {}
    )
    seed_manifest = (
        load_json(args.seed_schedule_manifest)
        if args.seed_schedule_manifest.exists()
        else {"cases": []}
    )
    seed_schedule_by_case = {
        str(case.get("case_id")): case for case in seed_manifest.get("cases", [])
    }
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)

    runs = [
        build_run_entry(
            case,
            out,
            args.research_solver_requirements,
            args.seed_schedule_manifest,
            seed_schedule_by_case,
        )
        for case in case_matrix.get("cases", [])
    ]
    candidate_run_count = sum(
        1 for run in runs if run.get("validation_status") == "candidate_generated"
    )
    manifest = {
        "description": "Final paper-run validation manifest for Gourbin 2024 reproduction.",
        "status": (
            "candidate_outputs_present_not_validated"
            if candidate_run_count
            else "scaffold_not_validated_runs"
        ),
        "generated_by": "scripts/generate_gourbin_run_manifest.py",
        "case_matrix_path": workspace_path(args.case_matrix),
        "required_output_schema_path": workspace_path(args.required_output_schema),
        "research_solver_requirements_path": workspace_path(
            args.research_solver_requirements
        ),
        "seed_schedule_manifest_path": workspace_path(args.seed_schedule_manifest),
        "run_count": len(runs),
        "candidate_run_count": candidate_run_count,
        "validated_run_count": 0,
        "validation_policy": {
            "passed_status_required": True,
            "same_setup_certification_required": True,
            "same_setup_certification_must_pass_full_assessment": True,
            "weighted_seed_schedule_required": True,
            "seed_schedule_must_match_case": True,
            "required_output_paths_must_exist": True,
            "weighted_counts_are_physical_counts": True,
            "macro_particle_counts_must_be_reported_separately": True,
            "research_grade_physics_required": True,
            "research_solver_requirements_must_pass": True,
            "legacy_cross_sections_disallowed_for_final": True,
            "electron_particle_records_are_macro_particles": True,
            "single_real_electron_records_disallowed": True,
            "low_energy_electrons_are_grid_density": True,
        },
        "research_solver_requirements_summary": {
            "exists": args.research_solver_requirements.exists(),
            "status": research_requirements.get("status", "missing"),
            "research_solver_ready": research_requirements.get(
                "research_solver_ready", False
            ),
            "solver_prerequisites_ready": research_requirements.get(
                "solver_prerequisites_ready", False
            ),
            "macro_particle_policy_ok": research_requirements.get(
                "macro_particle_policy_ok", False
            ),
        },
        "required_output_schema": required_schema,
        "runs": runs,
    }

    (out / "run_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n",
        encoding="utf-8",
    )
    write_csv(
        out / "run_manifest.csv",
        [
            {
                "case_id": run["case_id"],
                "injection_rate_per_s": run["injection_rate_per_s"],
                "validation_status": run["validation_status"],
                "solver": run["solver"],
                "candidate_required_outputs_present": run[
                    "candidate_required_outputs_present"
                ],
                "run_dir": run["run_dir"],
                "seed_schedule_path": run["seed_schedule_path"],
                "required_output_count": len(run["required_output_paths"]),
            }
            for run in runs
        ],
    )
    write_readme(out / "README.md", manifest)
    print(f"Wrote Gourbin final-run manifest scaffold with {len(runs)} cases to {out}")


if __name__ == "__main__":
    main()
