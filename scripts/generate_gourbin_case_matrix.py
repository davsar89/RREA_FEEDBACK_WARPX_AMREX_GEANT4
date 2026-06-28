"""Generate paper-geometry case definitions for the Gourbin 2024 scan.

The generated files are case definitions, not completed simulation outputs.
They encode the paper geometry, injection rates, macro-particle weights, and
required diagnostics so later final-solver runs can be checked consistently.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUT = ROOT / "cases" / "gourbin_2024"
FINAL_SOLVER_STATUS = "guarded_final_solver_scaffold_ready_final_particle_grid_unbound"
FINAL_SOLVER_STATUS_REASON = (
    "The guarded PyWarpX final-driver scaffold, native binding smokes, launch "
    "controller, provenance contract, and post-run validators exist, but the "
    "executable final particle/grid driver is still unbound and no final paper "
    "run has been validated."
)
FINAL_SOLVER_EVIDENCE_PATHS = [
    "runs_gourbin_2024/final_binding_readiness.json",
    "runs_gourbin_2024/final_binding_work_order.json",
    "runs_gourbin_2024/final_run_execution_plan.json",
    "runs_gourbin_2024/final_scan_launch_controller.json",
    "runs_gourbin_2024/final_postrun_validation_controller.json",
]
FINAL_SOLVER_CURRENT_PRELAUNCH_BLOCKERS = [
    "final_particle_array_injection_not_bound",
    "final_particle_push_state_readback_not_bound",
    "final_charge_current_deposition_arrays_not_bound",
    "final_paper_grid_field_read_write_not_bound",
    "openpmd_final_diagnostic_writer_not_bound",
    "final_particle_grid_not_bound",
    "final_paper_run_guard_refuses_until_prerequisites_ready",
    "requires_explicit_resource_budget_before_large_run",
]


def injection_rates() -> list[float]:
    return [2.94 * 10.0**power for power in range(13, 22)]


@dataclass(frozen=True)
class GourbinPaperConfig:
    eta: float = 0.25
    altitude_m: float = 12_000.0
    domain_radius_m: float = 1_200.0
    domain_height_m: float = 3_000.0
    acceleration_z_min_m: float = 0.0
    acceleration_z_max_m: float = 400.0
    seed_region: str = "hemisphere_centered_at_lower_origin"
    seed_radius_m: float = 42.0
    seed_energy_eV: float = 1.0e6
    low_energy_cutoff_eV: float = 1.0e3
    electron_count_threshold_eV: float = 1.0e6
    photon_count_threshold_eV: float = 1.0e3
    final_time_s: float = 1.67e-6
    nominal_dr_m: float = 5.0
    nominal_dz_m: float = 5.0
    nominal_dt_s: float = 2.5e-9
    max_seed_macro_particles: int = 10_000
    max_active_electron_mps: int = 10_000
    max_active_photon_mps: int = 10_000

    @property
    def electric_field_v_per_m(self) -> float:
        return 1.6e6 * self.eta

    @property
    def electric_field_kv_per_cm(self) -> float:
        return self.electric_field_v_per_m / 1.0e5


REQUIRED_OUTPUTS = [
    "time_series.csv",
    "density_profile.csv",
    "field_profile.csv",
    "summary.json",
    "weighted_high_energy_electrons_ge_1MeV_vs_time",
    "weighted_photons_ge_1keV_vs_time",
    "macro_particle_counts_vs_time",
    "low_energy_density_lt_1keV",
    "field_collapse_metrics",
    "injected_physical_count_vs_time",
]


def case_id(rate: float) -> str:
    exponent = int(round(math.log10(rate / 2.94)))
    return f"rate_2.94e{exponent}"


def make_case(config: GourbinPaperConfig, rate: float) -> dict[str, Any]:
    cid = case_id(rate)
    seed_weight = rate * config.final_time_s / config.max_seed_macro_particles
    return {
        "case_id": cid,
        "injection_rate_per_s": rate,
        "injected_physical_electrons_at_final_time": rate * config.final_time_s,
        "seed_macro_particle_weight": seed_weight,
        "expected_seed_macro_particles_at_final_time": config.max_seed_macro_particles,
        "paper_config": asdict(config)
        | {
            "electric_field_v_per_m": config.electric_field_v_per_m,
            "electric_field_kv_per_cm": config.electric_field_kv_per_cm,
        },
        "required_outputs": REQUIRED_OUTPUTS,
        "prototype_reduced_rz_command": (
            "python scripts\\gourbin_reduced_rz_model.py "
            f"--output-dir results\\gourbin_2024\\reduced_rz_single_{cid} "
            "--split-weight-factor 1.0 "
            f"--rates {rate:.8e}"
        ),
        "final_solver_status": FINAL_SOLVER_STATUS,
        "final_solver_status_reason": FINAL_SOLVER_STATUS_REASON,
        "final_solver_evidence_paths": FINAL_SOLVER_EVIDENCE_PATHS,
        "final_solver_current_prelaunch_blockers": (
            FINAL_SOLVER_CURRENT_PRELAUNCH_BLOCKERS
        ),
        "final_solver_bound": False,
        "final_particle_grid_bound": False,
        "final_run_validated": False,
        "launch_allowed": False,
        "would_start_warpx": False,
        "would_allocate_simulation_arrays": False,
        "would_write_final_solver_provenance": False,
        "would_promote_manifest": False,
        "final_solver_requirements": [
            "weighted electron and photon macro-particles",
            "low-energy electron/ion fluid densities",
            "conductivity-coupled field update",
            "research-grade electron collision physics",
            "bremsstrahlung and XCOM-validated photon interactions",
            "macro-particle splitting and merging convergence",
        ],
    }


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def write_readme(path: Path, config: GourbinPaperConfig, case_count: int) -> None:
    lines = [
        "# Gourbin 2024 Case Matrix",
        "",
        "Generated by `scripts/generate_gourbin_case_matrix.py`.",
        "",
        "These are paper-geometry case definitions for the final reproduction",
        "scan. They are not validated run outputs.",
        "",
        "## Geometry",
        "",
        f"- Altitude: `{config.altitude_m:g} m`.",
        f"- Density ratio: `eta = {config.eta:g}`.",
        f"- Domain: RZ cylinder, radius `{config.domain_radius_m:g} m`, height `{config.domain_height_m:g} m`.",
        f"- Acceleration zone: `{config.acceleration_z_min_m:g} <= z <= {config.acceleration_z_max_m:g} m`.",
        f"- Acceleration field: `{config.electric_field_v_per_m:g} V/m` (`{config.electric_field_kv_per_cm:g} kV/cm`).",
        f"- Seed source: `{config.seed_energy_eV:g} eV` electrons in a `{config.seed_radius_m:g} m` hemisphere.",
        "",
        "## Macro-Particle Policy",
        "",
        f"- Maximum seed macro-particles per case: `{config.max_seed_macro_particles}`.",
        f"- Maximum active electron macro-particles for local prototype runs: `{config.max_active_electron_mps}`.",
        f"- Maximum active photon macro-particles for local prototype runs: `{config.max_active_photon_mps}`.",
        "- Population outputs must report weighted physical counts and macro-particle counts separately.",
        "",
        "## Files",
        "",
        "- `case_matrix.json`: complete case definitions.",
        "- `case_matrix.csv`: compact per-rate summary.",
        "- `required_outputs_schema.json`: expected final-solver outputs.",
        "- `cases/*.json`: one case definition per injection rate.",
        "",
        "## Final Solver State",
        "",
        f"- Current status: `{FINAL_SOLVER_STATUS}`.",
        "- The final driver and launch handoff are scaffolded, but not final-bound.",
        "- Every case keeps `launch_allowed = false` and `final_run_validated = false` until explicit resource approval and executable particle/grid binding exist.",
        "",
        f"Total cases: `{case_count}`.",
        "",
    ]
    path.write_text("\n".join(lines), encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--eta", type=float, default=0.25)
    parser.add_argument("--max-seed-macro-particles", type=int, default=10_000)
    parser.add_argument("--max-active-electron-mps", type=int, default=10_000)
    parser.add_argument("--max-active-photon-mps", type=int, default=10_000)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    config = GourbinPaperConfig(
        eta=args.eta,
        max_seed_macro_particles=args.max_seed_macro_particles,
        max_active_electron_mps=args.max_active_electron_mps,
        max_active_photon_mps=args.max_active_photon_mps,
    )
    out = args.output_dir
    case_dir = out / "cases"
    case_dir.mkdir(parents=True, exist_ok=True)

    cases = [make_case(config, rate) for rate in injection_rates()]
    for item in cases:
        (case_dir / f"{item['case_id']}.json").write_text(
            json.dumps(item, indent=2) + "\n",
            encoding="utf-8",
        )

    matrix = {
        "description": "Paper-geometry case matrix for Gourbin and Celestin 2024 reproduction.",
        "status": "case_definitions_only_not_validated_runs",
        "case_count": len(cases),
        "paper_config": asdict(config)
        | {
            "electric_field_v_per_m": config.electric_field_v_per_m,
            "electric_field_kv_per_cm": config.electric_field_kv_per_cm,
        },
        "cases": cases,
    }
    (out / "case_matrix.json").write_text(json.dumps(matrix, indent=2) + "\n", encoding="utf-8")

    rows = [
        {
            "case_id": item["case_id"],
            "injection_rate_per_s": item["injection_rate_per_s"],
            "injected_physical_electrons_at_final_time": item[
                "injected_physical_electrons_at_final_time"
            ],
            "seed_macro_particle_weight": item["seed_macro_particle_weight"],
            "expected_seed_macro_particles_at_final_time": item[
                "expected_seed_macro_particles_at_final_time"
            ],
            "electric_field_v_per_m": item["paper_config"]["electric_field_v_per_m"],
            "acceleration_z_max_m": item["paper_config"]["acceleration_z_max_m"],
            "final_solver_status": item["final_solver_status"],
            "final_particle_grid_bound": item["final_particle_grid_bound"],
            "final_run_validated": item["final_run_validated"],
            "launch_allowed": item["launch_allowed"],
        }
        for item in cases
    ]
    write_csv(out / "case_matrix.csv", rows)

    schema = {
        "description": "Required outputs for each final Gourbin paper scan case.",
        "required_outputs": REQUIRED_OUTPUTS,
        "thresholds": {
            "electron_count_threshold_eV": config.electron_count_threshold_eV,
            "photon_count_threshold_eV": config.photon_count_threshold_eV,
            "low_energy_density_cutoff_eV": config.low_energy_cutoff_eV,
        },
        "diagnostic_units": {
            "weighted_counts": "real particles represented by macro-particle weights",
            "macro_counts": "tracked computational macro-particles",
            "density": "m^-3",
            "field_fraction": "E/E0",
        },
    }
    (out / "required_outputs_schema.json").write_text(
        json.dumps(schema, indent=2) + "\n",
        encoding="utf-8",
    )
    write_readme(out / "README.md", config, len(cases))
    print(f"Wrote {len(cases)} Gourbin paper case definitions to {out}")


if __name__ == "__main__":
    main()
