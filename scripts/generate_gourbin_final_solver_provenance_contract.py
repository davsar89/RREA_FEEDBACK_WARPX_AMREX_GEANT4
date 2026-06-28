"""Generate the final-solver provenance contract for Gourbin paper runs.

This is a non-executable contract.  It defines the evidence a promoted final
run must carry before it can be used for the independent physical assessment:
the same frozen setup, weighted macro-particle semantics, final solver runtime
provenance, and post-run-only comparison to the author targets.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CASE_MATRIX = ROOT / "cases" / "gourbin_2024" / "case_matrix.json"
DEFAULT_SEED_MANIFEST = (
    ROOT / "cases" / "gourbin_2024" / "seed_schedules" / "seed_schedule_manifest.json"
)
DEFAULT_TEMPLATE_MANIFEST = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "warpx_rz_templates"
    / "warpx_rz_template_manifest.json"
)
DEFAULT_OUTPUT_DIR = (
    ROOT / "cases" / "gourbin_2024" / "final_solver_provenance_contract"
)

REQUIRED_SAME_SETUP_FIELDS = {
    "eta": 0.25,
    "altitude_m": 12000.0,
    "domain_radius_m": 1200.0,
    "domain_height_m": 3000.0,
    "acceleration_z_min_m": 0.0,
    "acceleration_z_max_m": 400.0,
    "seed_radius_m": 42.0,
    "seed_energy_eV": 1.0e6,
    "low_energy_cutoff_eV": 1.0e3,
    "electron_count_threshold_eV": 1.0e6,
    "photon_count_threshold_eV": 1.0e3,
    "final_time_s": 1.67e-6,
    "electric_field_v_per_m": 4.0e5,
}

REQUIRED_PROVENANCE_FIELDS = [
    "provenance_kind",
    "case_id",
    "run_id",
    "solver_class",
    "solver_version",
    "execution_mode",
    "execution_command",
    "execution_start_utc",
    "execution_end_utc",
    "input_deck_path",
    "seed_schedule_path",
    "output_dir",
    "same_setup",
    "macro_particle_policy",
    "physics_modules",
    "diagnostics",
    "output_artifacts",
    "independent_assessment",
]

REQUIRED_OUTPUT_ARTIFACT_FILES = [
    "time_series.csv",
    "density_profile.csv",
    "field_profile.csv",
    "summary.json",
    "field_collapse_metrics.json",
    "macro_particle_counts.csv",
    "low_energy_density_lt_1keV.npz",
]

REQUIRED_OUTPUT_ARTIFACT_FIELDS = [
    "path",
    "bytes",
    "sha256",
    "schema_role",
]

REQUIRED_TRUE_FLAGS = {
    "macro_particle_policy": [
        "uses_weighted_macro_particle_electrons",
        "uses_weighted_macro_particle_photons",
        "single_real_electron_records_disallowed",
        "macro_particle_counts_reported_separately",
        "charge_current_and_density_deposition_use_weights",
        "low_energy_electrons_are_grid_density_lt_1keV",
        "active_macro_particle_caps_declared",
    ],
    "physics_modules": [
        "research_electron_collision_transport",
        "bremsstrahlung_photon_source",
        "xcom_photon_transport_events",
        "low_energy_fluid_update",
        "conductivity_coupled_field_update",
        "weighted_diagnostics",
    ],
    "diagnostics": [
        "time_series_weighted_counts",
        "density_profile_low_energy_grid",
        "field_profile_and_collapse_metrics",
        "macro_particle_counts_vs_time",
        "injected_physical_count_vs_time",
    ],
    "independent_assessment": [
        "setup_frozen_before_author_comparison",
        "author_targets_not_used_to_tune_this_run",
        "post_run_comparison_only",
    ],
}


def load_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def workspace_path(path: Path | str) -> str:
    item = Path(path)
    try:
        return str(item.resolve().relative_to(ROOT))
    except (OSError, ValueError):
        return str(path)


def by_case(payload: dict[str, Any], path_key: str = "case_id") -> dict[str, dict[str, Any]]:
    return {str(item.get(path_key)): item for item in payload.get("cases", [])}


def nearly_equal(left: Any, right: Any) -> bool:
    try:
        left_value = float(left)
        right_value = float(right)
    except (TypeError, ValueError):
        return left == right
    scale = max(abs(left_value), abs(right_value), 1.0)
    return abs(left_value - right_value) <= 1.0e-12 * scale


def build_case(
    case: dict[str, Any],
    seed_case: dict[str, Any],
    template_case: dict[str, Any],
) -> dict[str, Any]:
    case_id = str(case["case_id"])
    config = case.get("paper_config", {})
    mismatches = [
        key
        for key, expected in REQUIRED_SAME_SETUP_FIELDS.items()
        if not nearly_equal(config.get(key), expected)
    ]
    if seed_case.get("case_id") != case_id:
        mismatches.append("seed_schedule_case_id")
    if template_case.get("case_id") != case_id:
        mismatches.append("warpx_template_case_id")
    if template_case and not nearly_equal(
        template_case.get("electric_field_v_per_m"), REQUIRED_SAME_SETUP_FIELDS["electric_field_v_per_m"]
    ):
        mismatches.append("template_electric_field_v_per_m")
    status = (
        "provenance_contract_case_ready_not_final_evidence"
        if not mismatches
        else "provenance_contract_case_failed"
    )
    return {
        "case_id": case_id,
        "injection_rate_per_s": case.get("injection_rate_per_s"),
        "expected_provenance_path": workspace_path(
            ROOT / "runs_gourbin_2024" / case_id / "final_solver_provenance.json"
        ),
        "expected_output_dir": workspace_path(ROOT / "runs_gourbin_2024" / case_id),
        "expected_output_artifacts": {
            name: workspace_path(ROOT / "runs_gourbin_2024" / case_id / name)
            for name in REQUIRED_OUTPUT_ARTIFACT_FILES
        },
        "seed_schedule_path": seed_case.get("schedule_path", ""),
        "warpx_rz_template_path": template_case.get("input_path", ""),
        "same_setup_required_values": {
            key: config.get(key) for key in REQUIRED_SAME_SETUP_FIELDS
        },
        "seed_macro_particle_weight": case.get("seed_macro_particle_weight"),
        "expected_seed_macro_particles_at_final_time": case.get(
            "expected_seed_macro_particles_at_final_time"
        ),
        "injected_physical_electrons_at_final_time": case.get(
            "injected_physical_electrons_at_final_time"
        ),
        "validation_error_fields": mismatches,
        "status": status,
    }


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Final-Solver Provenance Contract",
        "",
        "Generated by `scripts/generate_gourbin_final_solver_provenance_contract.py`.",
        "",
        "This contract is not final-run evidence. It defines the evidence that a",
        "future promoted run must provide before the result can be treated as an",
        "independent physical assessment.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Case count: `{payload['case_count']}`.",
        f"- Validation error count: `{payload['validation_error_count']}`.",
        "",
        "## Required Provenance Fields",
        "",
    ]
    lines.extend(f"- `{name}`" for name in payload["required_provenance_fields"])
    lines.extend(
        [
            "",
            "## Required Output Artifacts",
            "",
        ]
    )
    lines.extend(f"- `{name}`" for name in payload["required_output_artifact_files"])
    lines.extend(
        [
            "",
            "## Required Same-Setup Values",
            "",
        ]
    )
    for key, value in payload["same_setup_required_values"].items():
        lines.append(f"- `{key}`: `{value}`")
    lines.extend(
        [
            "",
            "## Cases",
            "",
            "| Case | Seed Schedule | Template | Status |",
            "| --- | --- | --- | --- |",
        ]
    )
    for case in payload["cases"]:
        lines.append(
            f"| `{case['case_id']}` | `{case['seed_schedule_path']}` | "
            f"`{case['warpx_rz_template_path']}` | `{case['status']}` |"
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-matrix", type=Path, default=DEFAULT_CASE_MATRIX)
    parser.add_argument("--seed-manifest", type=Path, default=DEFAULT_SEED_MANIFEST)
    parser.add_argument(
        "--template-manifest", type=Path, default=DEFAULT_TEMPLATE_MANIFEST
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    case_matrix = load_json(args.case_matrix)
    seed_manifest = load_json(args.seed_manifest)
    template_manifest = load_json(args.template_manifest)
    seed_by_case = by_case(seed_manifest)
    template_by_case = by_case(template_manifest)
    cases = [
        build_case(case, seed_by_case.get(str(case.get("case_id")), {}), template_by_case.get(str(case.get("case_id")), {}))
        for case in case_matrix.get("cases", [])
    ]
    validation_error_count = sum(
        len(case["validation_error_fields"]) for case in cases
    )
    payload = {
        "description": "Machine-checkable final-solver provenance contract for Gourbin 2024 independent assessment.",
        "generated_by": "scripts/generate_gourbin_final_solver_provenance_contract.py",
        "status": (
            "final_solver_provenance_contract_ready_not_final_runs"
            if len(cases) == 9 and validation_error_count == 0
            else "final_solver_provenance_contract_failed"
        ),
        "scope": "provenance_contract_only_not_final_solver_evidence_not_paper_promotion",
        "case_matrix_path": workspace_path(args.case_matrix),
        "seed_manifest_path": workspace_path(args.seed_manifest),
        "warpx_rz_template_manifest_path": workspace_path(args.template_manifest),
        "case_count": len(cases),
        "validation_error_count": validation_error_count,
        "required_provenance_file_name": "final_solver_provenance.json",
        "required_provenance_fields": REQUIRED_PROVENANCE_FIELDS,
        "required_output_artifact_files": REQUIRED_OUTPUT_ARTIFACT_FILES,
        "required_output_artifact_fields": REQUIRED_OUTPUT_ARTIFACT_FIELDS,
        "same_setup_required_values": REQUIRED_SAME_SETUP_FIELDS,
        "disallowed_manifest_label_tokens": [
            "candidate",
            "not_final",
            "not_selected",
            "reduced_rz",
            "smoke",
            "rehearsal",
            "scaffold",
        ],
        "required_true_flags": REQUIRED_TRUE_FLAGS,
        "required_false_flags": {
            "macro_particle_policy": [
                "uses_single_real_electron_records",
                "uses_legacy_mcc_tables",
            ],
            "independent_assessment": [
                "author_targets_used_to_tune_this_run",
            ],
        },
        "required_macro_particle_caps": {
            "seed_macro_particles_max": 10_000,
            "active_electron_macro_particles_max": 10_000,
            "active_photon_macro_particles_max": 10_000,
        },
        "acceptance_rule": (
            "A case is final-solver-provenance ready only when its manifest label "
            "contains no disallowed non-final tokens and its final_solver_provenance.json "
            "proves the frozen same setup, weighted macro-particle policy, final "
            "solver execution, required physics modules, required diagnostics, and "
            "post-run-only author comparison."
        ),
        "cases": cases,
    }
    args.output_dir.mkdir(parents=True, exist_ok=True)
    json_path = args.output_dir / "final_solver_provenance_contract.json"
    md_path = args.output_dir / "final_solver_provenance_contract.md"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_markdown(md_path, payload)
    print(
        "Wrote final-solver provenance contract; "
        f"status={payload['status']} cases={len(cases)} "
        f"validation_errors={validation_error_count}"
    )
    if payload["status"] != "final_solver_provenance_contract_ready_not_final_runs":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
