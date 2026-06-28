"""Generate the final-solver coupling contract for Gourbin 2024 cases.

This artifact is not an executable solver and does not promote any run.  It
defines the state fields, operator ordering, process-module inputs/outputs,
fixed source schedules, and diagnostics that a final WarpX/PIC or WarpX-coupled
RZ solver must expose before the nine paper runs can be considered eligible for
validation.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CASE_MATRIX = ROOT / "cases" / "gourbin_2024" / "case_matrix.json"
DEFAULT_SEED_MANIFEST = (
    ROOT / "cases" / "gourbin_2024" / "seed_schedules" / "seed_schedule_manifest.json"
)
DEFAULT_TEMPLATE_MANIFEST = (
    ROOT / "cases" / "gourbin_2024" / "warpx_rz_templates" / "warpx_rz_template_manifest.json"
)
DEFAULT_OUTPUT_DIR = ROOT / "cases" / "gourbin_2024" / "final_solver_contract"

PARTICLE_FIELD_SCHEMA = {
    "electrons": [
        "r_m",
        "z_m",
        "weight_real_electrons",
        "kinetic_energy_eV",
        "mu_z",
        "age_s",
        "generation_id",
        "species_id",
    ],
    "photons": [
        "r_m",
        "z_m",
        "weight_real_photons",
        "energy_eV",
        "mu_z",
        "age_s",
        "generation_id",
        "species_id",
    ],
    "positrons": [
        "r_m",
        "z_m",
        "weight_real_positrons",
        "kinetic_energy_eV",
        "mu_z",
        "age_s",
        "generation_id",
        "species_id",
    ],
}

GRID_FIELD_SCHEMA = [
    "Ez_v_per_m",
    "rho_c_per_m3",
    "low_energy_electron_density_m3",
    "positive_ion_density_m3",
    "negative_ion_density_m3",
    "conductivity_s_per_m",
    "field_fraction",
]

DIAGNOSTIC_SCHEMA = [
    "injection_rate_per_s",
    "time_s",
    "seed_source_mode",
    "seed_schedule_path",
    "seed_schedule_emitted_macro_particles",
    "seed_schedule_remaining_macro_particles",
    "injected_physical_electrons",
    "weighted_high_energy_electrons_ge_1MeV",
    "weighted_photons_ge_1keV",
    "macro_high_energy_electrons",
    "macro_photons",
    "max_low_energy_density_m3",
    "max_positive_ion_density_m3",
    "max_negative_ion_density_m3",
    "mean_acceleration_field_fraction",
    "fraction_acceleration_cells_below_50pct_field",
]

OPERATOR_STEPS = [
    {
        "step_id": "fixed_weighted_seed_source",
        "order": 10,
        "inputs": ["per_case_seed_schedule_csv", "time_s", "dt_s"],
        "outputs": ["electron_macro_particles"],
        "required_evidence": "scheduled_seed_source_weight_conservation",
    },
    {
        "step_id": "high_energy_electron_push",
        "order": 20,
        "inputs": ["electron_macro_particles", "Ez_v_per_m"],
        "outputs": ["updated_electron_positions", "weighted_acceleration_end_flux"],
        "required_evidence": "acceleration_end_weighted_crossing_flux",
    },
    {
        "step_id": "research_electron_collision_transport",
        "order": 30,
        "inputs": ["electron_macro_particles", "estar_air_table", "moller_secondary_kernel"],
        "outputs": [
            "updated_electron_energies",
            "secondary_electron_macro_particles",
            "low_energy_source_density_m3_s",
            "positive_ion_source_density_m3_s",
        ],
        "required_evidence": "electron_stopping_estar_benchmark",
    },
    {
        "step_id": "bremsstrahlung_photon_source",
        "order": 40,
        "inputs": ["electron_macro_particles", "seltzer_berger_air_table"],
        "outputs": ["photon_macro_particles"],
        "required_evidence": "seltzer_berger_bremsstrahlung_tables",
    },
    {
        "step_id": "xcom_photon_transport_events",
        "order": 50,
        "inputs": ["photon_macro_particles", "xcom_air_table"],
        "outputs": [
            "surviving_photon_macro_particles",
            "compton_recoil_electron_macro_particles",
            "photoelectron_macro_particles",
            "pair_electron_macro_particles",
            "pair_positron_macro_particles",
        ],
        "required_evidence": "photon_interaction_kinematics",
    },
    {
        "step_id": "low_energy_fluid_update",
        "order": 60,
        "inputs": [
            "low_energy_source_density_m3_s",
            "positive_ion_source_density_m3_s",
            "attachment_frequency_s",
            "electron_mobility_m2_per_vs",
        ],
        "outputs": [
            "low_energy_electron_density_m3",
            "positive_ion_density_m3",
            "negative_ion_density_m3",
            "conductivity_s_per_m",
        ],
        "required_evidence": "low_energy_ion_charge_bookkeeping",
    },
    {
        "step_id": "conductivity_coupled_field_update",
        "order": 70,
        "inputs": ["conductivity_s_per_m", "Ez_v_per_m", "dt_s"],
        "outputs": ["updated_Ez_v_per_m", "field_fraction", "field_collapse_metrics"],
        "required_evidence": "uniform_maxwell_field_decay",
    },
    {
        "step_id": "macro_particle_population_control",
        "order": 80,
        "inputs": ["electron_macro_particles", "photon_macro_particles", "positron_macro_particles"],
        "outputs": ["bounded_weighted_macro_particles"],
        "required_evidence": "merge_weight_conservation",
    },
    {
        "step_id": "weighted_diagnostics",
        "order": 90,
        "inputs": ["particles", "grid_fields", "seed_schedule_state"],
        "outputs": ["time_series.csv", "density_profile.csv", "field_profile.csv", "summary.json"],
        "required_evidence": "threshold_weighted_electron_count_ge_1MeV",
    },
]


def load_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def workspace_path(path: Path | str) -> str:
    item = Path(path)
    try:
        return str(item.resolve().relative_to(ROOT))
    except (OSError, ValueError):
        return str(path)


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def validate_case(case: dict[str, Any], schedule: dict[str, Any], template: dict[str, Any]) -> list[str]:
    errors: list[str] = []
    config = case["paper_config"]
    if schedule.get("case_id") != case.get("case_id"):
        errors.append("seed schedule case_id mismatch")
    if template.get("case_id") != case.get("case_id"):
        errors.append("WarpX RZ template case_id mismatch")
    if int(schedule.get("seed_macro_particles", 0) or 0) != int(
        case.get("expected_seed_macro_particles_at_final_time", 0) or 0
    ):
        errors.append("seed schedule row count mismatch")
    if not math.isclose(
        float(schedule.get("seed_macro_particle_weight", math.nan)),
        float(case.get("seed_macro_particle_weight", math.nan)),
        rel_tol=1.0e-12,
    ):
        errors.append("seed macro-particle weight mismatch")
    if not math.isclose(
        float(schedule.get("represented_physical_electrons", math.nan)),
        float(case.get("injected_physical_electrons_at_final_time", math.nan)),
        rel_tol=2.0e-12,
    ):
        errors.append("represented physical count mismatch")
    if float(schedule.get("max_sampled_source_radius_m", math.inf)) > float(
        config.get("seed_radius_m", 0.0) or 0.0
    ):
        errors.append("schedule samples outside source hemisphere")
    if template.get("geometry_dims") != "RZ":
        errors.append("template is not RZ geometry")
    if float(template.get("domain_radius_m", math.nan)) != float(config["domain_radius_m"]):
        errors.append("template radius mismatch")
    if float(template.get("domain_height_m", math.nan)) != float(config["domain_height_m"]):
        errors.append("template height mismatch")
    if float(template.get("acceleration_z_max_m", math.nan)) != float(
        config["acceleration_z_max_m"]
    ):
        errors.append("template acceleration-zone length mismatch")
    return errors


def build_case_contract(
    case: dict[str, Any],
    schedule: dict[str, Any],
    template: dict[str, Any],
    out_dir: Path,
) -> dict[str, Any]:
    case_id = str(case["case_id"])
    config = case["paper_config"]
    case_contract_path = out_dir / "cases" / case_id / "final_solver_contract.json"
    case_contract_path.parent.mkdir(parents=True, exist_ok=True)
    errors = validate_case(case, schedule, template)
    payload = {
        "case_id": case_id,
        "status": "contract_ready_not_executable_final_solver" if not errors else "contract_invalid",
        "validation_errors": errors,
        "injection_rate_per_s": case["injection_rate_per_s"],
        "paper_setup": {
            "geometry": "RZ",
            "eta": config["eta"],
            "domain_radius_m": config["domain_radius_m"],
            "domain_height_m": config["domain_height_m"],
            "acceleration_z_min_m": config["acceleration_z_min_m"],
            "acceleration_z_max_m": config["acceleration_z_max_m"],
            "electric_field_v_per_m": config["electric_field_v_per_m"],
            "seed_radius_m": config["seed_radius_m"],
            "seed_energy_eV": config["seed_energy_eV"],
            "final_time_s": config["final_time_s"],
            "nominal_dt_s": config["nominal_dt_s"],
        },
        "fixed_source": {
            "seed_schedule_path": schedule["schedule_path"],
            "seed_macro_particles": schedule["seed_macro_particles"],
            "seed_macro_particle_weight": schedule["seed_macro_particle_weight"],
            "represented_physical_electrons": schedule["represented_physical_electrons"],
        },
        "warpx_rz_template_path": template.get("input_path", ""),
        "particle_field_schema": PARTICLE_FIELD_SCHEMA,
        "grid_field_schema": GRID_FIELD_SCHEMA,
        "diagnostic_schema": DIAGNOSTIC_SCHEMA,
        "operator_steps": OPERATOR_STEPS,
        "macro_particle_cap_policy": {
            "max_seed_macro_particles": config["max_seed_macro_particles"],
            "max_active_electron_mps": config["max_active_electron_mps"],
            "max_active_photon_mps": config["max_active_photon_mps"],
        },
    }
    case_contract_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return {
        "case_id": case_id,
        "injection_rate_per_s": case["injection_rate_per_s"],
        "contract_path": workspace_path(case_contract_path),
        "warpx_rz_template_path": template.get("input_path", ""),
        "seed_schedule_path": schedule["schedule_path"],
        "status": payload["status"],
        "validation_error_count": len(errors),
    }


def write_readme(path: Path, contract: dict[str, Any]) -> None:
    lines = [
        "# Gourbin 2024 Final Solver Coupling Contract",
        "",
        "Generated by `scripts/generate_gourbin_final_solver_contract.py`.",
        "",
        "This is a machine-checkable coupling contract, not an executable final",
        "solver and not a paper-run promotion. It defines the state fields,",
        "operator order, source schedules, and diagnostics that a final WarpX/PIC",
        "or WarpX-coupled RZ implementation must satisfy before the nine runs can",
        "be promoted by `scripts/validate_gourbin_final_runs.py`.",
        "",
        f"- Case count: `{contract['case_count']}`.",
        f"- Contract status: `{contract['status']}`.",
        f"- Validation errors: `{contract['validation_error_count']}`.",
        "",
        "## Operator Order",
        "",
    ]
    for step in contract["operator_steps"]:
        lines.append(
            f"- `{step['order']}` `{step['step_id']}`: inputs "
            f"`{', '.join(step['inputs'])}`; outputs `{', '.join(step['outputs'])}`."
        )
    lines.extend(
        [
            "",
            "## Cases",
            "",
            "| Case | Status | Contract | Seed Schedule |",
            "| --- | --- | --- | --- |",
        ]
    )
    for case in contract["cases"]:
        lines.append(
            f"| `{case['case_id']}` | `{case['status']}` | "
            f"`{case['contract_path']}` | `{case['seed_schedule_path']}` |"
        )
    lines.append("")
    path.write_text("\n".join(lines), encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-matrix", type=Path, default=DEFAULT_CASE_MATRIX)
    parser.add_argument("--seed-manifest", type=Path, default=DEFAULT_SEED_MANIFEST)
    parser.add_argument("--template-manifest", type=Path, default=DEFAULT_TEMPLATE_MANIFEST)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    case_matrix = load_json(args.case_matrix)
    seed_manifest = load_json(args.seed_manifest)
    template_manifest = load_json(args.template_manifest)
    schedules = {str(case["case_id"]): case for case in seed_manifest.get("cases", [])}
    templates = {str(case["case_id"]): case for case in template_manifest.get("cases", [])}
    args.output_dir.mkdir(parents=True, exist_ok=True)

    case_rows: list[dict[str, Any]] = []
    for case in case_matrix.get("cases", []):
        case_id = str(case["case_id"])
        if case_id not in schedules:
            raise SystemExit(f"missing seed schedule for {case_id}")
        if case_id not in templates:
            raise SystemExit(f"missing WarpX RZ template for {case_id}")
        case_rows.append(
            build_case_contract(case, schedules[case_id], templates[case_id], args.output_dir)
        )

    validation_error_count = sum(int(row["validation_error_count"]) for row in case_rows)
    status = (
        "contract_ready_not_executable_final_solver"
        if len(case_rows) == 9 and validation_error_count == 0
        else "contract_invalid"
    )
    contract = {
        "description": "Final solver coupling contract for Gourbin 2024 independent assessment.",
        "generated_by": "scripts/generate_gourbin_final_solver_contract.py",
        "status": status,
        "scope": "contract_only_not_executable_final_solver_not_paper_promotion",
        "case_matrix_path": workspace_path(args.case_matrix),
        "seed_manifest_path": workspace_path(args.seed_manifest),
        "warpx_rz_template_manifest_path": workspace_path(args.template_manifest),
        "case_count": len(case_rows),
        "validation_error_count": validation_error_count,
        "particle_field_schema": PARTICLE_FIELD_SCHEMA,
        "grid_field_schema": GRID_FIELD_SCHEMA,
        "diagnostic_schema": DIAGNOSTIC_SCHEMA,
        "operator_steps": OPERATOR_STEPS,
        "cases": case_rows,
    }
    (args.output_dir / "final_solver_contract.json").write_text(
        json.dumps(contract, indent=2) + "\n",
        encoding="utf-8",
    )
    write_csv(args.output_dir / "final_solver_contract_cases.csv", case_rows)
    write_readme(args.output_dir / "README.md", contract)
    print(
        "Wrote final solver coupling contract; "
        f"cases={len(case_rows)} validation_errors={validation_error_count}"
    )


if __name__ == "__main__":
    main()
