"""Particle escape-treatment sensitivity for the reduced Gourbin RZ model.

Phase 6 asks for boundary-condition sensitivity including particle escape
treatment.  This reduced scaffold compares the default absorbing escape with
radial reflection and top-retention variants while keeping weighted
macro-particle accounting explicit.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from dataclasses import asdict, replace
from pathlib import Path
from typing import Any

from gourbin_reduced_rz_model import (
    PARTICLE_ESCAPE_MODES,
    ReducedConfig,
    ReducedRZSimulation,
)


DEFAULT_OUTPUT_DIR = Path("results/gourbin_2024/reduced_rz_escape_sensitivity")
DEFAULT_RATES = [2.94e18, 2.94e21]
DEFAULT_MODES = ["absorb", "radial_reflect", "top_clamp", "radial_reflect_top_clamp"]


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def write_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def final_metrics(case: dict[str, Any]) -> dict[str, Any]:
    final = case["final"]
    return {
        "injection_rate_per_s": case["injection_rate_per_s"],
        "seed_weight": case["seed_weight"],
        "injected_physical_electrons": final["injected_physical_electrons"],
        "weighted_high_energy_electrons_ge_1MeV": final[
            "weighted_high_energy_electrons_ge_1MeV"
        ],
        "macro_high_energy_electrons": final["macro_high_energy_electrons"],
        "weighted_photons_ge_1keV": final["weighted_photons_ge_1keV"],
        "macro_photons": final["macro_photons"],
        "max_low_energy_density_m3": final["max_low_energy_density_m3"],
        "min_acceleration_field_fraction": final["min_acceleration_field_fraction"],
        "mean_acceleration_field_fraction": final["mean_acceleration_field_fraction"],
        "fraction_acceleration_cells_below_50pct_field": final[
            "fraction_acceleration_cells_below_50pct_field"
        ],
        "weighted_electrons_crossed_acceleration_end": final[
            "weighted_electrons_crossed_acceleration_end"
        ],
        "path_averaged_runaway_flux_m2_s": final["path_averaged_runaway_flux_m2_s"],
        "source_rate_density_from_path_flux_m3_s": final[
            "source_rate_density_from_path_flux_m3_s"
        ],
    }


def relative(value: float, baseline: float) -> float:
    if baseline == 0.0:
        return math.nan
    return value / baseline


def build_base_config(args: argparse.Namespace) -> ReducedConfig:
    return ReducedConfig(
        dt_s=args.dt_ns * 1.0e-9,
        collision_substeps=args.collision_substeps,
        dr_m=args.dr_m,
        dz_m=args.dz_m,
        max_seed_macro_particles=args.max_seed_macro_particles,
        max_active_electron_mps=args.max_active_mps,
        max_active_photon_mps=args.max_active_mps,
        random_seed=args.random_seed,
        growth_rate_scale=args.growth_rate_scale,
        ionization_source_scale=args.ionization_source_scale,
        conductivity_density_multiplier=args.conductivity_density_multiplier,
        column_conductivity_fraction=args.column_conductivity_fraction,
        photon_yield_per_growth_electron=args.photon_yield_per_growth_electron,
        photon_yield_per_path_length_m=args.photon_yield_per_path_length_m,
    )


def run_case(rate: float, mode: str, cfg: ReducedConfig) -> dict[str, Any]:
    print(f"Running escape sensitivity rate={rate:.2e} s^-1 mode={mode}")
    case_cfg = replace(cfg, particle_escape_mode=mode)
    sim = ReducedRZSimulation(case_cfg, rate)
    case = sim.run()
    row = final_metrics(case)
    row.update(
        {
            "variant": f"escape_{mode}",
            "particle_escape_mode": mode,
            "dt_ns": case_cfg.dt_s * 1.0e9,
            "collision_substeps": case_cfg.collision_substeps,
            "dr_m": case_cfg.dr_m,
            "dz_m": case_cfg.dz_m,
            "max_seed_macro_particles": case_cfg.max_seed_macro_particles,
            "max_active_electron_mps": case_cfg.max_active_electron_mps,
            "max_active_photon_mps": case_cfg.max_active_photon_mps,
            "random_seed": case_cfg.random_seed,
            "growth_rate_scale": case_cfg.growth_rate_scale,
            "ionization_source_scale": case_cfg.ionization_source_scale,
            "conductivity_density_multiplier": case_cfg.conductivity_density_multiplier,
            "column_conductivity_fraction": case_cfg.column_conductivity_fraction,
            "photon_yield_per_growth_electron": case_cfg.photon_yield_per_growth_electron,
            "photon_yield_per_path_length_m": case_cfg.photon_yield_per_path_length_m,
            "independent_species_rng": case_cfg.independent_species_rng,
        }
    )
    return row


def add_relative_columns(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    baselines: dict[float, dict[str, Any]] = {
        float(row["injection_rate_per_s"]): row
        for row in rows
        if row["particle_escape_mode"] == "absorb"
    }
    metrics = [
        "weighted_high_energy_electrons_ge_1MeV",
        "weighted_photons_ge_1keV",
        "max_low_energy_density_m3",
        "mean_acceleration_field_fraction",
        "source_rate_density_from_path_flux_m3_s",
    ]
    enriched = []
    for row in rows:
        baseline = baselines[float(row["injection_rate_per_s"])]
        item = dict(row)
        for metric_name in metrics:
            item[f"{metric_name}_rel_to_absorb"] = relative(
                float(row[metric_name]), float(baseline[metric_name])
            )
        enriched.append(item)
    return enriched


def summarize(rows: list[dict[str, Any]], args: argparse.Namespace) -> dict[str, Any]:
    varied = [row for row in rows if row["particle_escape_mode"] != "absorb"]
    relative_columns = [
        "weighted_high_energy_electrons_ge_1MeV_rel_to_absorb",
        "weighted_photons_ge_1keV_rel_to_absorb",
        "max_low_energy_density_m3_rel_to_absorb",
        "mean_acceleration_field_fraction_rel_to_absorb",
        "source_rate_density_from_path_flux_m3_s_rel_to_absorb",
    ]
    max_deviations: dict[str, float] = {}
    for column in relative_columns:
        values = [float(row[column]) for row in varied if not math.isnan(float(row[column]))]
        max_deviations[column] = max(abs(value - 1.0) for value in values)

    max_macro_electrons = max(float(row["macro_high_energy_electrons"]) for row in rows)
    max_macro_photons = max(float(row["macro_photons"]) for row in rows)
    return {
        "status": "pass",
        "model_scope": "reduced_RZ_particle_escape_sensitivity",
        "interpretation": (
            "The reduced scaffold measures sensitivity to particle escape "
            "treatment. This is not final boundary-condition convergence for "
            "a research-grade transport solver."
        ),
        "rates_per_s": args.rates,
        "particle_escape_modes": args.particle_escape_modes,
        "case_count": len(rows),
        "reference_particle_escape_mode": "absorb",
        "max_relative_deviations": max_deviations,
        "macro_particle_cap": args.max_active_mps,
        "max_macro_electrons": max_macro_electrons,
        "max_macro_photons": max_macro_photons,
        "macro_particle_semantics": (
            "Rows report weighted physical electron/photon populations carried "
            "by macro-particles; macro counts are separate RAM/noise diagnostics."
        ),
        "config": asdict(build_base_config(args)),
    }


def write_report(out: Path, rows: list[dict[str, Any]], summary: dict[str, Any]) -> None:
    lines = [
        "# Reduced RZ Particle Escape Sensitivity",
        "",
        "Generated by `scripts/gourbin_reduced_escape_sensitivity.py`.",
        "",
        "This reduced-model screen varies particle escape treatment at the top/radial boundaries. It measures diagnostic sensitivity only; final paper-grade boundary convergence remains open.",
        "",
        "## Macro-Particle Policy",
        "",
        f"- Active electron cap: `{summary['macro_particle_cap']}` macro-particles.",
        f"- Maximum active electrons observed: `{summary['max_macro_electrons']:.0f}`.",
        f"- Maximum active photons observed: `{summary['max_macro_photons']:.0f}`.",
        "- Physical populations are weighted counts carried by macro-particles.",
        "",
        "## Maximum Relative Deviations From Absorbing Escape",
        "",
    ]
    for key, value in summary["max_relative_deviations"].items():
        lines.append(f"- `{key}`: `{value:.4g}`.")
    lines.extend(["", "## Cases", ""])
    for row in rows:
        lines.append(
            "- "
            f"rate `{float(row['injection_rate_per_s']):.2e} s^-1`, "
            f"escape `{row['particle_escape_mode']}`: "
            f"weighted electrons `{float(row['weighted_high_energy_electrons_ge_1MeV']):.6g}`, "
            f"weighted photons `{float(row['weighted_photons_ge_1keV']):.6g}`, "
            f"max density `{float(row['max_low_energy_density_m3']):.6g}`, "
            f"mean field `{float(row['mean_acceleration_field_fraction']):.6g}`."
        )
    lines.extend(
        [
            "",
            "Outputs:",
            "",
            "- `escape_sensitivity_runs.csv`",
            "- `escape_sensitivity_summary.json`",
            "- `escape_sensitivity_report.md`",
        ]
    )
    (out / "escape_sensitivity_report.md").write_text(
        "\n".join(lines) + "\n", encoding="utf-8"
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--rates", nargs="*", type=float, default=DEFAULT_RATES)
    parser.add_argument(
        "--particle-escape-modes",
        nargs="*",
        choices=sorted(PARTICLE_ESCAPE_MODES),
        default=DEFAULT_MODES,
    )
    parser.add_argument("--dt-ns", type=float, default=5.0)
    parser.add_argument("--collision-substeps", type=int, default=1)
    parser.add_argument("--dr-m", type=float, default=5.0)
    parser.add_argument("--dz-m", type=float, default=5.0)
    parser.add_argument("--max-seed-macro-particles", type=int, default=10_000)
    parser.add_argument("--max-active-mps", type=int, default=10_000)
    parser.add_argument("--random-seed", type=int, default=24608922)
    parser.add_argument("--growth-rate-scale", type=float, default=4.95)
    parser.add_argument("--ionization-source-scale", type=float, default=0.012)
    parser.add_argument("--conductivity-density-multiplier", type=float, default=110.0)
    parser.add_argument("--column-conductivity-fraction", type=float, default=0.5)
    parser.add_argument("--photon-yield-per-growth-electron", type=float, default=1.15)
    parser.add_argument("--photon-yield-per-path-length-m", type=float, default=0.0)
    args = parser.parse_args()

    if "absorb" not in args.particle_escape_modes:
        raise ValueError("--particle-escape-modes must include the absorbing reference")

    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    base = build_base_config(args)
    rows = [
        run_case(rate, mode, base)
        for rate in args.rates
        for mode in args.particle_escape_modes
    ]
    rows = add_relative_columns(rows)
    summary = summarize(rows, args)
    write_csv(out / "escape_sensitivity_runs.csv", rows)
    write_json(out / "escape_sensitivity_summary.json", summary)
    write_report(out, rows, summary)
    print(f"Wrote reduced particle escape sensitivity outputs to {out}")


if __name__ == "__main__":
    main()
