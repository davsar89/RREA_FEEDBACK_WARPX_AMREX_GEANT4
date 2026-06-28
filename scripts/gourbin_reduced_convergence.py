"""Convergence checks for the reduced Gourbin RZ macro-particle model.

This script varies one numerical/statistical knob at a time around the reduced
model baseline and writes compact summaries.  It is not a substitute for the
final research-grade convergence suite, but it starts satisfying the plan's
requirement that macro-particle and numerical artifacts be measured rather than
assumed away.
"""

from __future__ import annotations

import argparse
import csv
import json
from dataclasses import asdict, replace
from pathlib import Path
from typing import Any

import numpy as np

from gourbin_reduced_rz_model import (
    ReducedConfig,
    ReducedRZSimulation,
    MERGE_STRATEGIES,
    PARTICLE_GRID_COUPLING_MODES,
    SEED_SAMPLING_MODES,
    TRANSPORT_SAMPLING_MODES,
    collapse_time_metrics,
)


DEFAULT_OUTPUT_DIR = Path("results/gourbin_2024/reduced_rz_convergence")
DEFAULT_RATES = [2.94e18, 2.94e21]


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def final_metrics(case: dict[str, Any]) -> dict[str, Any]:
    final = case["final"]
    collapse = collapse_time_metrics(case["time_series"])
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
        "min_acceleration_field_fraction": final[
            "min_acceleration_field_fraction"
        ],
        "mean_acceleration_field_fraction": final[
            "mean_acceleration_field_fraction"
        ],
        "fraction_acceleration_cells_below_50pct_field": final[
            "fraction_acceleration_cells_below_50pct_field"
        ],
        **collapse,
    }


def run_case(label: str, group: str, rate: float, cfg: ReducedConfig) -> dict[str, Any]:
    print(f"Running {group}/{label} at {rate:.2e} s^-1")
    sim = ReducedRZSimulation(cfg, rate)
    case = sim.run()
    row = final_metrics(case)
    row.update(
        {
            "group": group,
            "case": label,
            "dt_ns": cfg.dt_s * 1.0e9,
            "collision_substeps": cfg.collision_substeps,
            "dr_m": cfg.dr_m,
            "dz_m": cfg.dz_m,
            "max_seed_macro_particles": cfg.max_seed_macro_particles,
            "seed_sampling_mode": cfg.seed_sampling_mode,
            "transport_sampling_mode": cfg.transport_sampling_mode,
            "max_active_electron_mps": cfg.max_active_electron_mps,
            "max_active_photon_mps": cfg.max_active_photon_mps,
            "random_seed": cfg.random_seed,
            "merge_dr_m": cfg.merge_dr_m,
            "merge_dz_m": cfg.merge_dz_m,
            "merge_strategy": cfg.merge_strategy,
            "particle_grid_coupling": cfg.particle_grid_coupling,
            "split_weight_factor": cfg.split_weight_factor,
            "conductivity_density_multiplier": cfg.conductivity_density_multiplier,
            "column_conductivity_fraction": cfg.column_conductivity_fraction,
            "growth_rate_scale": cfg.growth_rate_scale,
            "ionization_source_scale": cfg.ionization_source_scale,
            "photon_yield_per_growth_electron": cfg.photon_yield_per_growth_electron,
            "photon_yield_per_path_length_m": cfg.photon_yield_per_path_length_m,
            "photon_yield_density_feedback_coefficient": (
                cfg.photon_yield_density_feedback_coefficient
            ),
            "photon_yield_density_feedback_scale_m3": (
                cfg.photon_yield_density_feedback_scale_m3
            ),
            "photon_yield_density_feedback_power": (
                cfg.photon_yield_density_feedback_power
            ),
            "low_energy_source_smoothing_m": cfg.low_energy_source_smoothing_m,
            "independent_species_rng": cfg.independent_species_rng,
        }
    )
    return row


def build_matrix(args: argparse.Namespace) -> list[tuple[str, str, float, ReducedConfig]]:
    base = ReducedConfig(
        dt_s=args.dt_ns * 1.0e-9,
        collision_substeps=args.collision_substeps,
        dr_m=args.dr_m,
        dz_m=args.dz_m,
        max_seed_macro_particles=args.max_seed_macro_particles,
        seed_sampling_mode=args.seed_sampling_mode,
        transport_sampling_mode=args.transport_sampling_mode,
        max_active_electron_mps=args.max_active_mps,
        max_active_photon_mps=args.max_active_mps,
        random_seed=args.random_seed,
        merge_dr_m=args.merge_dr_m,
        merge_dz_m=args.merge_dz_m,
        merge_strategy=args.merge_strategy,
        particle_grid_coupling=args.particle_grid_coupling,
        split_weight_factor=args.split_weight_factor,
        growth_rate_scale=args.growth_rate_scale,
        ionization_source_scale=args.ionization_source_scale,
        conductivity_density_multiplier=args.conductivity_density_multiplier,
        column_conductivity_fraction=args.column_conductivity_fraction,
        photon_yield_per_growth_electron=args.photon_yield_per_growth_electron,
        photon_yield_per_path_length_m=args.photon_yield_per_path_length_m,
        photon_yield_density_feedback_coefficient=(
            args.photon_yield_density_feedback_coefficient
        ),
        photon_yield_density_feedback_scale_m3=(
            args.photon_yield_density_feedback_scale_m3
        ),
        photon_yield_density_feedback_power=args.photon_yield_density_feedback_power,
        low_energy_source_smoothing_m=args.low_energy_source_smoothing_m,
    )
    rates = args.rates or DEFAULT_RATES
    highest_rate = max(rates)
    matrix: list[tuple[str, str, float, ReducedConfig]] = []

    for rate in rates:
        matrix.append(("baseline", "baseline", rate, base))

    for cap in [2_500, 5_000, 10_000]:
        cfg = replace(
            base,
            max_seed_macro_particles=cap,
            max_active_electron_mps=cap,
            max_active_photon_mps=cap,
        )
        matrix.append(("macro_weight_cap", f"cap_{cap}", highest_rate, cfg))

    for dt_ns in [5.0, 2.5, 1.25]:
        cfg = replace(base, dt_s=dt_ns * 1.0e-9)
        for rate in rates:
            matrix.append(("timestep", f"dt_{dt_ns:g}ns", rate, cfg))

    for substeps in [1, 2, 4]:
        cfg = replace(base, collision_substeps=substeps)
        for rate in rates:
            matrix.append(("collision_substep", f"substeps_{substeps}", rate, cfg))

    for spacing in [10.0, 5.0, 2.5]:
        cfg = replace(base, dr_m=spacing, dz_m=spacing)
        matrix.append(("grid", f"d_{spacing:g}m", highest_rate, cfg))

    for seed in [args.random_seed, args.random_seed + 1, args.random_seed + 2]:
        cfg = replace(base, random_seed=seed)
        matrix.append(("random_seed", f"seed_{seed}", highest_rate, cfg))

    # Remove exact duplicates while preserving order.
    unique: list[tuple[str, str, float, ReducedConfig]] = []
    seen: set[tuple[str, str, float, str]] = set()
    for group, label, rate, cfg in matrix:
        key = (group, label, rate, json.dumps(asdict(cfg), sort_keys=True))
        if key not in seen:
            seen.add(key)
            unique.append((group, label, rate, cfg))
    return unique


def add_deviation_columns(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    baselines: dict[float, dict[str, Any]] = {}
    for row in rows:
        if row["group"] == "baseline" and row["case"] == "baseline":
            baselines[float(row["injection_rate_per_s"])] = row

    metrics = [
        "weighted_high_energy_electrons_ge_1MeV",
        "weighted_photons_ge_1keV",
        "max_low_energy_density_m3",
        "mean_acceleration_field_fraction",
        "time_mean_field_below_90pct_s",
        "time_mean_field_below_50pct_s",
        "time_mean_field_below_10pct_s",
        "time_fraction_cells_below_50pct_field_ge_50pct_s",
        "time_fraction_cells_below_50pct_field_ge_90pct_s",
        "time_max_low_energy_density_ge_1e14_s",
        "time_max_low_energy_density_ge_1e15_s",
    ]
    enriched = []
    for row in rows:
        item = dict(row)
        baseline = baselines.get(float(row["injection_rate_per_s"]))
        for metric in metrics:
            if (
                baseline is None
                or baseline.get(metric) in ("", None)
                or row.get(metric) in ("", None)
            ):
                item[f"{metric}_rel_to_baseline"] = ""
                continue
            base_value = float(baseline[metric])
            value = float(row[metric])
            item[f"{metric}_rel_to_baseline"] = value / base_value if base_value else ""
        enriched.append(item)
    return enriched


def summarize_groups(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    metrics = [
        "weighted_high_energy_electrons_ge_1MeV_rel_to_baseline",
        "weighted_photons_ge_1keV_rel_to_baseline",
        "max_low_energy_density_m3_rel_to_baseline",
        "mean_acceleration_field_fraction_rel_to_baseline",
        "time_mean_field_below_90pct_s_rel_to_baseline",
        "time_mean_field_below_50pct_s_rel_to_baseline",
        "time_mean_field_below_10pct_s_rel_to_baseline",
        "time_fraction_cells_below_50pct_field_ge_50pct_s_rel_to_baseline",
        "time_fraction_cells_below_50pct_field_ge_90pct_s_rel_to_baseline",
        "time_max_low_energy_density_ge_1e14_s_rel_to_baseline",
        "time_max_low_energy_density_ge_1e15_s_rel_to_baseline",
    ]
    summaries = []
    groups = sorted({row["group"] for row in rows if row["group"] != "baseline"})
    for group in groups:
        group_rows = [row for row in rows if row["group"] == group]
        summary: dict[str, Any] = {"group": group, "runs": len(group_rows)}
        for metric in metrics:
            values = [
                float(row[metric])
                for row in group_rows
                if row.get(metric) not in ("", None)
            ]
            if values:
                deviations = [abs(value - 1.0) for value in values]
                summary[f"{metric}_max_abs_deviation"] = max(deviations)
                summary[f"{metric}_min"] = min(values)
                summary[f"{metric}_max"] = max(values)
            else:
                summary[f"{metric}_max_abs_deviation"] = ""
                summary[f"{metric}_min"] = ""
                summary[f"{metric}_max"] = ""
        summaries.append(summary)
    return summaries


def make_plots(out: Path, rows: list[dict[str, Any]]) -> None:
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as exc:
        print(f"Plotting skipped: {exc}")
        return

    rates = sorted({float(row["injection_rate_per_s"]) for row in rows})
    for rate in rates:
        selected = [
            row
            for row in rows
            if float(row["injection_rate_per_s"]) == rate
            and row["group"] != "baseline"
        ]
        if not selected:
            continue
        labels = [f"{row['group']}:{row['case']}" for row in selected]
        x = np.arange(len(selected))
        fig, ax = plt.subplots(figsize=(9.5, 4.8), dpi=180, constrained_layout=True)
        ax.axhline(1.0, color="black", linewidth=1.0, alpha=0.5)
        ax.plot(
            x,
            [
                float(row["weighted_high_energy_electrons_ge_1MeV_rel_to_baseline"])
                for row in selected
            ],
            marker="o",
            label="electrons",
        )
        ax.plot(
            x,
            [
                float(row["weighted_photons_ge_1keV_rel_to_baseline"])
                for row in selected
            ],
            marker="o",
            label="photons",
        )
        ax.plot(
            x,
            [
                float(row["max_low_energy_density_m3_rel_to_baseline"])
                for row in selected
            ],
            marker="o",
            label="max density",
        )
        ax.set_xticks(x)
        ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=7)
        ax.set_ylabel("relative to baseline")
        ax.set_title(f"Reduced RZ convergence at {rate:.2e} s^-1")
        ax.grid(True, alpha=0.25)
        ax.legend()
        fig.savefig(out / f"convergence_relative_{rate:.2e}.png".replace("+", ""))
        plt.close(fig)


def fmt_deviation(value: Any) -> str:
    if value in ("", None):
        return "n/a"
    return f"{float(value):.4g}"


def fmt_time_us(value: Any) -> str:
    if value in ("", None):
        return "not reached"
    return f"{float(value) * 1.0e6:.4g} us"


def write_report(out: Path, rows: list[dict[str, Any]], summaries: list[dict[str, Any]]) -> None:
    baseline_high = [
        row
        for row in rows
        if row["group"] == "baseline"
        and float(row["injection_rate_per_s"]) == max(
            float(item["injection_rate_per_s"]) for item in rows
        )
    ][0]
    lines = [
        "# Reduced RZ Convergence Summary",
        "",
        "Generated by `scripts/gourbin_reduced_convergence.py`.",
        "",
        "This is a compact convergence screen for the reduced RZ scaffold, not the final research-grade convergence suite.",
        "",
        "## Baseline Saturated Case",
        "",
        f"- Growth-rate scale: `{float(baseline_high['growth_rate_scale']):.6g}`.",
        f"- Ionization source scale: `{float(baseline_high['ionization_source_scale']):.6g}`.",
        f"- Conductivity density multiplier: `{float(baseline_high['conductivity_density_multiplier']):.6g}`.",
        f"- Photon yield per growth electron: `{float(baseline_high['photon_yield_per_growth_electron']):.6g}`.",
        f"- Photon yield per path length: `{float(baseline_high['photon_yield_per_path_length_m']):.6g} m^-1`.",
        f"- Photon yield density-feedback coefficient: `{float(baseline_high['photon_yield_density_feedback_coefficient']):.6g}`.",
        f"- Photon yield density-feedback scale: `{float(baseline_high['photon_yield_density_feedback_scale_m3']):.6g} m^-3`.",
        f"- Photon yield density-feedback power: `{float(baseline_high['photon_yield_density_feedback_power']):.6g}`.",
        f"- Low-energy source smoothing half-width: `{float(baseline_high['low_energy_source_smoothing_m']):.6g} m`.",
        f"- Seed sampling mode: `{baseline_high['seed_sampling_mode']}`.",
        f"- Transport sampling mode: `{baseline_high['transport_sampling_mode']}`.",
        f"- Merge strategy: `{baseline_high['merge_strategy']}`.",
        f"- Particle-grid coupling: `{baseline_high['particle_grid_coupling']}`.",
        f"- Merge cell: `{float(baseline_high['merge_dr_m']):.6g} m x {float(baseline_high['merge_dz_m']):.6g} m`.",
        f"- Split weight factor: `{float(baseline_high['split_weight_factor']):.6g}`.",
        f"- Injection rate: `{float(baseline_high['injection_rate_per_s']):.6g} s^-1`.",
        f"- Final weighted electrons: `{float(baseline_high['weighted_high_energy_electrons_ge_1MeV']):.6g}`.",
        f"- Final weighted photons: `{float(baseline_high['weighted_photons_ge_1keV']):.6g}`.",
        f"- Max low-energy density: `{float(baseline_high['max_low_energy_density_m3']):.6g} m^-3`.",
        f"- Mean field fraction: `{float(baseline_high['mean_acceleration_field_fraction']):.6g}`.",
        f"- Mean field below 50 percent at: `{fmt_time_us(baseline_high.get('time_mean_field_below_50pct_s'))}`.",
        f"- 90 percent of acceleration cells below half field at: `{fmt_time_us(baseline_high.get('time_fraction_cells_below_50pct_field_ge_90pct_s'))}`.",
        f"- Max low-energy density above 1e14 m^-3 at: `{fmt_time_us(baseline_high.get('time_max_low_energy_density_ge_1e14_s'))}`.",
        "",
        "## Max Deviations From Baseline",
        "",
    ]
    for summary in summaries:
        lines.append(
            "- "
            + summary["group"]
            + ": electrons `"
            + f"{summary['weighted_high_energy_electrons_ge_1MeV_rel_to_baseline_max_abs_deviation']:.4g}"
            + "`, photons `"
            + f"{summary['weighted_photons_ge_1keV_rel_to_baseline_max_abs_deviation']:.4g}"
            + "`, density `"
            + f"{summary['max_low_energy_density_m3_rel_to_baseline_max_abs_deviation']:.4g}"
            + "`, mean field `"
            + f"{summary['mean_acceleration_field_fraction_rel_to_baseline_max_abs_deviation']:.4g}"
            + "`, field-50 time `"
            + fmt_deviation(
                summary.get(
                    "time_mean_field_below_50pct_s_rel_to_baseline_max_abs_deviation"
                )
            )
            + "`, 90%-cells-half-field time `"
            + fmt_deviation(
                summary.get(
                    "time_fraction_cells_below_50pct_field_ge_90pct_s_rel_to_baseline_max_abs_deviation"
                )
            )
            + "`, 1e14-density time `"
            + fmt_deviation(
                summary.get(
                    "time_max_low_energy_density_ge_1e14_s_rel_to_baseline_max_abs_deviation"
                )
            )
            + "`."
        )
    lines.extend(
        [
            "",
            "## Interpretation",
            "",
            "The reduced model is sensitive to grid spacing and stochastic seed placement in saturated cases, as expected for a calibrated scaffold with strong local conductivity feedback. These results should be used to choose safer defaults and to define the final solver convergence suite, not to claim paper-level verification.",
            "",
            "Outputs:",
            "",
            "- `convergence_runs.csv`",
            "- `convergence_group_summary.csv`",
            "- `convergence_relative_*.png`",
        ]
    )
    (out / "convergence_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--rates", nargs="*", type=float)
    parser.add_argument("--dt-ns", type=float, default=2.5)
    parser.add_argument("--collision-substeps", type=int, default=1)
    parser.add_argument("--dr-m", type=float, default=5.0)
    parser.add_argument("--dz-m", type=float, default=5.0)
    parser.add_argument("--max-seed-macro-particles", type=int, default=10_000)
    parser.add_argument(
        "--seed-sampling-mode",
        choices=sorted(SEED_SAMPLING_MODES),
        default="random",
    )
    parser.add_argument(
        "--transport-sampling-mode",
        choices=sorted(TRANSPORT_SAMPLING_MODES),
        default="random",
    )
    parser.add_argument("--max-active-mps", type=int, default=10_000)
    parser.add_argument("--random-seed", type=int, default=24608922)
    parser.add_argument("--merge-dr-m", type=float, default=10.0)
    parser.add_argument("--merge-dz-m", type=float, default=10.0)
    parser.add_argument(
        "--merge-strategy",
        choices=sorted(MERGE_STRATEGIES),
        default="cell_moment",
    )
    parser.add_argument(
        "--particle-grid-coupling",
        choices=sorted(PARTICLE_GRID_COUPLING_MODES),
        default="nearest",
    )
    parser.add_argument("--split-weight-factor", type=float, default=0.0)
    parser.add_argument("--growth-rate-scale", type=float, default=4.5)
    parser.add_argument("--ionization-source-scale", type=float, default=0.02)
    parser.add_argument("--conductivity-density-multiplier", type=float, default=90.0)
    parser.add_argument("--column-conductivity-fraction", type=float, default=0.5)
    parser.add_argument("--photon-yield-per-growth-electron", type=float, default=1.1)
    parser.add_argument("--photon-yield-per-path-length-m", type=float, default=1.5e-4)
    parser.add_argument("--photon-yield-density-feedback-coefficient", type=float, default=0.0)
    parser.add_argument("--photon-yield-density-feedback-scale-m3", type=float, default=1.0e15)
    parser.add_argument("--photon-yield-density-feedback-power", type=float, default=1.0)
    parser.add_argument("--low-energy-source-smoothing-m", type=float, default=0.0)
    args = parser.parse_args()

    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for group, label, rate, cfg in build_matrix(args):
        rows.append(run_case(label, group, rate, cfg))
    rows = add_deviation_columns(rows)
    summaries = summarize_groups(rows)
    write_csv(out / "convergence_runs.csv", rows)
    write_csv(out / "convergence_group_summary.csv", summaries)
    write_report(out, rows, summaries)
    make_plots(out, rows)
    print(f"Wrote convergence outputs to {out}")


if __name__ == "__main__":
    main()
