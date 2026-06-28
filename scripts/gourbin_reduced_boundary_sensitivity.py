"""Boundary/domain-size sensitivity for the reduced Gourbin RZ model.

This is a small Phase 6 screen for the reproduction plan.  It varies the
reduced model's radial and top-domain extents around the nominal paper RZ
geometry while keeping the weighted macro-particle cap fixed.  The output is
evidence that boundary/domain-size sensitivity is measured; it is not a claim
that the reduced scaffold has passed paper-grade convergence.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from dataclasses import asdict, replace
from pathlib import Path
from typing import Any

from gourbin_reduced_rz_model import ReducedConfig, ReducedRZSimulation


DEFAULT_OUTPUT_DIR = Path("results/gourbin_2024/reduced_rz_boundary_sensitivity")
DEFAULT_RATE = 2.94e21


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
        "macro_electrons_crossed_acceleration_end": final[
            "macro_electrons_crossed_acceleration_end"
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


def variant_matrix(base: ReducedConfig) -> list[tuple[str, ReducedConfig]]:
    return [
        ("paper_nominal", base),
        ("radius_900m", replace(base, domain_radius_m=900.0)),
        ("radius_1500m", replace(base, domain_radius_m=1_500.0)),
        ("top_2400m", replace(base, domain_height_m=2_400.0)),
        ("top_3600m", replace(base, domain_height_m=3_600.0)),
    ]


def run_variant(label: str, cfg: ReducedConfig, rate: float) -> dict[str, Any]:
    print(
        f"Running boundary sensitivity {label}: "
        f"radius={cfg.domain_radius_m:g} m, height={cfg.domain_height_m:g} m"
    )
    sim = ReducedRZSimulation(cfg, rate)
    case = sim.run()
    row = final_metrics(case)
    row.update(
        {
            "variant": label,
            "domain_radius_m": cfg.domain_radius_m,
            "domain_height_m": cfg.domain_height_m,
            "dr_m": cfg.dr_m,
            "dz_m": cfg.dz_m,
            "dt_ns": cfg.dt_s * 1.0e9,
            "collision_substeps": cfg.collision_substeps,
            "max_seed_macro_particles": cfg.max_seed_macro_particles,
            "max_active_electron_mps": cfg.max_active_electron_mps,
            "max_active_photon_mps": cfg.max_active_photon_mps,
            "random_seed": cfg.random_seed,
            "growth_rate_scale": cfg.growth_rate_scale,
            "ionization_source_scale": cfg.ionization_source_scale,
            "conductivity_density_multiplier": cfg.conductivity_density_multiplier,
            "column_conductivity_fraction": cfg.column_conductivity_fraction,
            "photon_yield_per_growth_electron": cfg.photon_yield_per_growth_electron,
            "photon_yield_per_path_length_m": cfg.photon_yield_per_path_length_m,
            "independent_species_rng": cfg.independent_species_rng,
        }
    )
    return row


def add_relative_columns(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    baseline = next(row for row in rows if row["variant"] == "paper_nominal")
    metrics = [
        "weighted_high_energy_electrons_ge_1MeV",
        "weighted_photons_ge_1keV",
        "max_low_energy_density_m3",
        "mean_acceleration_field_fraction",
        "weighted_electrons_crossed_acceleration_end",
        "path_averaged_runaway_flux_m2_s",
    ]
    enriched = []
    for row in rows:
        item = dict(row)
        for metric_name in metrics:
            item[f"{metric_name}_rel_to_nominal"] = relative(
                float(row[metric_name]), float(baseline[metric_name])
            )
        enriched.append(item)
    return enriched


def summarize(rows: list[dict[str, Any]], args: argparse.Namespace) -> dict[str, Any]:
    varied = [row for row in rows if row["variant"] != "paper_nominal"]
    relative_columns = [
        "weighted_high_energy_electrons_ge_1MeV_rel_to_nominal",
        "weighted_photons_ge_1keV_rel_to_nominal",
        "max_low_energy_density_m3_rel_to_nominal",
        "mean_acceleration_field_fraction_rel_to_nominal",
        "weighted_electrons_crossed_acceleration_end_rel_to_nominal",
        "path_averaged_runaway_flux_m2_s_rel_to_nominal",
    ]
    max_deviations: dict[str, float] = {}
    for column in relative_columns:
        values = [float(row[column]) for row in varied if not math.isnan(float(row[column]))]
        max_deviations[column] = max(abs(value - 1.0) for value in values)

    max_macro_electrons = max(float(row["macro_high_energy_electrons"]) for row in rows)
    max_macro_photons = max(float(row["macro_photons"]) for row in rows)
    return {
        "status": "pass",
        "model_scope": "reduced_RZ_boundary_domain_size_sensitivity",
        "interpretation": (
            "Boundary/domain-size sensitivity has been measured for the reduced "
            "macro-particle scaffold. This is not paper-grade convergence."
        ),
        "injection_rate_per_s": args.rate,
        "variant_count": len(rows),
        "variants": [row["variant"] for row in rows],
        "nominal_variant": "paper_nominal",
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
        "# Reduced RZ Boundary Sensitivity",
        "",
        "Generated by `scripts/gourbin_reduced_boundary_sensitivity.py`.",
        "",
        "This is a reduced-model domain-size screen for the Phase 6 boundary-condition sensitivity requirement. It does not replace final solver convergence.",
        "",
        "## Macro-Particle Policy",
        "",
        f"- Active electron cap: `{summary['macro_particle_cap']}` macro-particles.",
        f"- Maximum active electrons observed: `{summary['max_macro_electrons']:.0f}`.",
        f"- Maximum active photons observed: `{summary['max_macro_photons']:.0f}`.",
        "- Physical populations are weighted counts carried by macro-particles.",
        "",
        "## Maximum Relative Deviations From Nominal",
        "",
    ]
    for key, value in summary["max_relative_deviations"].items():
        lines.append(f"- `{key}`: `{value:.4g}`.")
    lines.extend(["", "## Variants", ""])
    for row in rows:
        lines.append(
            "- "
            f"`{row['variant']}`: radius `{float(row['domain_radius_m']):.0f} m`, "
            f"height `{float(row['domain_height_m']):.0f} m`, "
            f"weighted electrons `{float(row['weighted_high_energy_electrons_ge_1MeV']):.6g}`, "
            f"weighted photons `{float(row['weighted_photons_ge_1keV']):.6g}`, "
            f"mean field `{float(row['mean_acceleration_field_fraction']):.6g}`."
        )
    lines.extend(
        [
            "",
            "Outputs:",
            "",
            "- `boundary_sensitivity_runs.csv`",
            "- `boundary_sensitivity_summary.json`",
            "- `boundary_sensitivity_report.md`",
        ]
    )
    (out / "boundary_sensitivity_report.md").write_text(
        "\n".join(lines) + "\n", encoding="utf-8"
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--rate", type=float, default=DEFAULT_RATE)
    parser.add_argument("--dt-ns", type=float, default=2.5)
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

    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    base = build_base_config(args)
    rows = [run_variant(label, cfg, args.rate) for label, cfg in variant_matrix(base)]
    rows = add_relative_columns(rows)
    summary = summarize(rows, args)
    write_csv(out / "boundary_sensitivity_runs.csv", rows)
    write_json(out / "boundary_sensitivity_summary.json", summary)
    write_report(out, rows, summary)
    print(f"Wrote reduced boundary sensitivity outputs to {out}")


if __name__ == "__main__":
    main()
