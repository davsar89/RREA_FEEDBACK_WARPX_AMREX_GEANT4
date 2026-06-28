"""Generate weighted seed macro-particle schedules for Gourbin 2024 cases.

The schedules are final-solver inputs, not claims of completed simulations.
They encode the paper injection rates as deterministic, weighted macro-particle
records distributed in time and in the 42 m lower-origin hemisphere.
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
DEFAULT_OUTPUT_DIR = ROOT / "cases" / "gourbin_2024" / "seed_schedules"
ELECTRON_REST_ENERGY_EV = 510_998.95
ELECTRON_SPECIES_ID = 1


def load_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def workspace_path(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(ROOT))
    except (OSError, ValueError):
        return str(path)


def van_der_corput(index: int, base: int) -> float:
    value = 0.0
    denominator = 1.0
    while index > 0:
        index, remainder = divmod(index, base)
        denominator *= base
        value += remainder / denominator
    return value


def halton(index: int, bases: tuple[int, ...] = (2, 3, 5, 7)) -> tuple[float, ...]:
    # Use one-based indexing so the first point is not exactly on a boundary.
    n = index + 1
    return tuple(van_der_corput(n, base) for base in bases)


def normalized_u_from_kinetic_ev(kinetic_ev: float) -> float:
    gamma = 1.0 + kinetic_ev / ELECTRON_REST_ENERGY_EV
    return math.sqrt(max(gamma * gamma - 1.0, 0.0))


def sample_hemisphere(index: int, radius_m: float) -> dict[str, float]:
    u_radius, u_mu, u_phi, _ = halton(index)
    sphere_radius = radius_m * u_radius ** (1.0 / 3.0)
    mu_z = u_mu
    phi = 2.0 * math.pi * u_phi
    r_transverse = sphere_radius * math.sqrt(max(1.0 - mu_z * mu_z, 0.0))
    x = r_transverse * math.cos(phi)
    y = r_transverse * math.sin(phi)
    z = sphere_radius * mu_z
    return {
        "x_m": x,
        "y_m": y,
        "r_m": r_transverse,
        "z_m": z,
        "phi_rad": phi,
        "source_radius_m": sphere_radius,
    }


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def write_schedule(case: dict[str, Any], output_dir: Path) -> dict[str, Any]:
    case_id = str(case["case_id"])
    config = case["paper_config"]
    n_macro = int(case["expected_seed_macro_particles_at_final_time"])
    final_time_s = float(config["final_time_s"])
    seed_weight = float(case["seed_macro_particle_weight"])
    rate = float(case["injection_rate_per_s"])
    expected_physical = float(case["injected_physical_electrons_at_final_time"])
    seed_energy_ev = float(config["seed_energy_eV"])
    source_radius_m = float(config["seed_radius_m"])
    uz = normalized_u_from_kinetic_ev(seed_energy_ev)

    path = output_dir / f"{case_id}_seed_schedule.csv"
    output_dir.mkdir(parents=True, exist_ok=True)
    represented = 0.0
    max_source_radius = 0.0
    max_z = 0.0
    max_r = 0.0
    with path.open("w", newline="", encoding="utf-8") as handle:
        fieldnames = [
            "case_id",
            "macro_index",
            "time_s",
            "x_m",
            "y_m",
            "r_m",
            "z_m",
            "phi_rad",
            "source_radius_m",
            "kinetic_energy_eV",
            "ux",
            "uy",
            "uz",
            "weight_real_electrons",
            "represented_real_electrons",
            "species_id",
            "generation_id",
            "source_region",
            "direction_model",
        ]
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for index in range(n_macro):
            position = sample_hemisphere(index, source_radius_m)
            time_s = (index + 0.5) * final_time_s / n_macro
            represented += seed_weight
            max_source_radius = max(max_source_radius, position["source_radius_m"])
            max_z = max(max_z, position["z_m"])
            max_r = max(max_r, position["r_m"])
            writer.writerow(
                {
                    "case_id": case_id,
                    "macro_index": index,
                    "time_s": f"{time_s:.17e}",
                    "x_m": f"{position['x_m']:.17e}",
                    "y_m": f"{position['y_m']:.17e}",
                    "r_m": f"{position['r_m']:.17e}",
                    "z_m": f"{position['z_m']:.17e}",
                    "phi_rad": f"{position['phi_rad']:.17e}",
                    "source_radius_m": f"{position['source_radius_m']:.17e}",
                    "kinetic_energy_eV": f"{seed_energy_ev:.17e}",
                    "ux": "0.0",
                    "uy": "0.0",
                    "uz": f"{uz:.17e}",
                    "weight_real_electrons": f"{seed_weight:.17e}",
                    "represented_real_electrons": f"{seed_weight:.17e}",
                    "species_id": ELECTRON_SPECIES_ID,
                    "generation_id": 0,
                    "source_region": "lower_origin_hemisphere",
                    "direction_model": "field_aligned_positive_z",
                }
            )

    absolute_error = represented - expected_physical
    relative_error = absolute_error / expected_physical if expected_physical else 0.0
    return {
        "case_id": case_id,
        "schedule_path": workspace_path(path),
        "injection_rate_per_s": rate,
        "final_time_s": final_time_s,
        "seed_macro_particles": n_macro,
        "seed_macro_particle_weight": seed_weight,
        "expected_physical_electrons": expected_physical,
        "represented_physical_electrons": represented,
        "absolute_error": absolute_error,
        "relative_error": relative_error,
        "first_time_s": 0.5 * final_time_s / n_macro,
        "last_time_s": (n_macro - 0.5) * final_time_s / n_macro,
        "source_radius_limit_m": source_radius_m,
        "max_sampled_source_radius_m": max_source_radius,
        "max_sampled_r_m": max_r,
        "max_sampled_z_m": max_z,
        "seed_energy_eV": seed_energy_ev,
        "direction_model": "field_aligned_positive_z",
    }


def write_markdown(path: Path, manifest: dict[str, Any]) -> None:
    summary = manifest["summary"]
    lines = [
        "# Gourbin Weighted Seed Schedules",
        "",
        "Generated by `scripts/generate_gourbin_seed_schedules.py`.",
        "",
        "These files define deterministic weighted seed macro-particle source",
        "records for the paper-geometry injection-rate scan. They are intended",
        "for the final solver/source loader; they are not simulation outputs.",
        "",
        "## Summary",
        "",
        f"- Cases: `{summary['case_count']}`.",
        f"- Total seed macro-particles: `{summary['total_seed_macro_particles']}`.",
        f"- Maximum relative injected-count error: `{summary['max_abs_relative_error']:.6g}`.",
        f"- Source region: `{manifest['source_region']}`.",
        f"- Direction model: `{manifest['direction_model']}`.",
        "",
        "## Per-Case Schedules",
        "",
        "| Case | Rate [s^-1] | Weight | Macro-particles | Represented electrons | Rel. error |",
        "| --- | ---: | ---: | ---: | ---: | ---: |",
    ]
    for case in manifest["cases"]:
        lines.append(
            f"| `{case['case_id']}` | {case['injection_rate_per_s']:.6e} | "
            f"{case['seed_macro_particle_weight']:.6g} | "
            f"{case['seed_macro_particles']} | "
            f"{case['represented_physical_electrons']:.6g} | "
            f"{case['relative_error']:.3g} |"
        )
    lines.extend(
        [
            "",
            "All physical electron counts are represented by macro-particle weights.",
            "The row count is the computational source count, not the real-electron count.",
            "",
        ]
    )
    path.write_text("\n".join(lines), encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-matrix", type=Path, default=DEFAULT_CASE_MATRIX)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    matrix = load_json(args.case_matrix)
    cases = [write_schedule(case, args.output_dir) for case in matrix.get("cases", [])]
    max_abs_relative_error = max(
        (abs(float(case["relative_error"])) for case in cases),
        default=math.inf,
    )
    total_seed_macro_particles = sum(int(case["seed_macro_particles"]) for case in cases)
    manifest = {
        "description": "Deterministic weighted seed macro-particle schedules for Gourbin 2024 paper cases.",
        "generated_by": "scripts/generate_gourbin_seed_schedules.py",
        "case_matrix_path": workspace_path(args.case_matrix),
        "source_region": "uniform_volume_lower_origin_hemisphere_radius_42m",
        "direction_model": "field_aligned_positive_z",
        "macro_particle_semantics": "Each row is one computational macro-electron; physical source count is carried by weight_real_electrons.",
        "summary": {
            "case_count": len(cases),
            "total_seed_macro_particles": total_seed_macro_particles,
            "max_abs_relative_error": max_abs_relative_error,
            "all_cases_exact_to_float_tolerance": max_abs_relative_error <= 1.0e-12,
        },
        "cases": cases,
    }
    args.output_dir.mkdir(parents=True, exist_ok=True)
    (args.output_dir / "seed_schedule_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n",
        encoding="utf-8",
    )
    write_csv(args.output_dir / "seed_schedule_summary.csv", cases)
    write_markdown(args.output_dir / "README.md", manifest)
    print(
        f"Wrote {len(cases)} seed schedules with "
        f"{total_seed_macro_particles} macro-particles to {args.output_dir}"
    )


if __name__ == "__main__":
    main()
