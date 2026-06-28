"""RAM-bounded macro-particle representation sensitivity screen.

This screen asks whether the reduced RZ self-quenching result is stable when
only numerical representation choices are changed: active macro-particle cap,
merge-cell scale, and optional split of heavy macro-particles.  It is evidence
for or against robustness of the reduced scaffold, not a final-paper promotion.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from dataclasses import asdict, replace
from pathlib import Path
from typing import Any

import numpy as np

from gourbin_reduced_rz_model import (
    MERGE_STRATEGIES,
    ReducedConfig,
    ReducedRZSimulation,
    SEED_SAMPLING_MODES,
    TRANSPORT_SAMPLING_MODES,
    collapse_time_metrics,
)


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT_DIR = (
    ROOT / "results" / "gourbin_2024" / "reduced_rz_macro_representation_sensitivity"
)
DEFAULT_RATES = [2.94e21]


def workspace_path(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(ROOT))
    except ValueError:
        return str(path)


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def finite_or_none(value: float | int | None) -> float | int | None:
    if value is None:
        return None
    value = float(value)
    return value if math.isfinite(value) else None


def rel_to_baseline(value: Any, baseline: Any) -> float | None:
    if value in ("", None) or baseline in ("", None):
        return None
    base = float(baseline)
    if base == 0.0:
        return None
    return float(value) / base


def final_metrics(case: dict[str, Any]) -> dict[str, Any]:
    final = case["final"]
    time_series = case["time_series"]
    collapse = collapse_time_metrics(time_series)
    return {
        "injection_rate_per_s": case["injection_rate_per_s"],
        "seed_weight": case["seed_weight"],
        "injected_physical_electrons": final["injected_physical_electrons"],
        "weighted_high_energy_electrons_ge_1MeV": final[
            "weighted_high_energy_electrons_ge_1MeV"
        ],
        "weighted_photons_ge_1keV": final["weighted_photons_ge_1keV"],
        "max_low_energy_density_m3": final["max_low_energy_density_m3"],
        "mean_acceleration_field_fraction": final[
            "mean_acceleration_field_fraction"
        ],
        "min_acceleration_field_fraction": final["min_acceleration_field_fraction"],
        "final_active_electron_macro_particles": final[
            "active_electron_macro_particles"
        ],
        "final_active_photon_macro_particles": final["active_photon_macro_particles"],
        "peak_active_electron_macro_particles": max(
            int(row["active_electron_macro_particles"]) for row in time_series
        ),
        "peak_active_photon_macro_particles": max(
            int(row["active_photon_macro_particles"]) for row in time_series
        ),
        "total_split_electron_macro_particles_added": sum(
            int(row.get("split_electron_macro_particles_added", 0))
            for row in time_series
        ),
        "total_split_photon_macro_particles_added": sum(
            int(row.get("split_photon_macro_particles_added", 0))
            for row in time_series
        ),
        **collapse,
    }


def build_base(args: argparse.Namespace) -> ReducedConfig:
    return ReducedConfig(
        dt_s=args.dt_ns * 1.0e-9,
        collision_substeps=args.collision_substeps,
        dr_m=args.dr_m,
        dz_m=args.dz_m,
        max_seed_macro_particles=args.max_seed_macro_particles,
        seed_sampling_mode=args.seed_sampling_mode,
        transport_sampling_mode=args.transport_sampling_mode,
        max_active_electron_mps=args.max_active_mps,
        max_active_photon_mps=args.max_active_mps,
        max_active_positron_mps=args.max_active_mps,
        random_seed=args.random_seed,
        merge_dr_m=args.merge_dr_m,
        merge_dz_m=args.merge_dz_m,
        merge_strategy=args.merge_strategy,
        split_weight_factor=args.split_weight_factor,
        growth_rate_scale=args.growth_rate_scale,
        ionization_source_scale=args.ionization_source_scale,
        conductivity_density_multiplier=args.conductivity_density_multiplier,
        column_conductivity_fraction=args.column_conductivity_fraction,
        photon_yield_per_growth_electron=args.photon_yield_per_growth_electron,
        photon_yield_per_path_length_m=args.photon_yield_per_path_length_m,
        radial_diffusion_sqrt_m=args.radial_diffusion_sqrt_m,
    )


def variant_configs(base: ReducedConfig, args: argparse.Namespace) -> list[tuple[str, str, ReducedConfig]]:
    variants: list[tuple[str, str, ReducedConfig]] = [
        ("baseline", "baseline", base),
    ]

    for cap in args.cap_sweep:
        if cap == base.max_active_electron_mps:
            continue
        variants.append(
            (
                "macro_cap",
                f"cap_{cap}",
                replace(
                    base,
                    max_seed_macro_particles=cap,
                    max_active_electron_mps=cap,
                    max_active_photon_mps=cap,
                    max_active_positron_mps=cap,
                ),
            )
        )

    for spacing in args.merge_sweep_m:
        if spacing == base.merge_dr_m and spacing == base.merge_dz_m:
            continue
        variants.append(
            (
                "merge_cell",
                f"merge_{spacing:g}m",
                replace(base, merge_dr_m=spacing, merge_dz_m=spacing),
            )
        )

    for strategy in args.merge_strategy_sweep:
        if strategy == base.merge_strategy:
            continue
        variants.append(
            (
                "merge_strategy",
                f"strategy_{strategy}",
                replace(base, merge_strategy=strategy),
            )
        )

    for factor in args.split_sweep:
        if factor == base.split_weight_factor:
            continue
        variants.append(
            (
                "split_weight",
                f"split_{factor:g}",
                replace(base, split_weight_factor=factor),
            )
        )

    if args.include_combined_probe:
        variants.append(
            (
                "combined_probe",
                "cap5000_merge5_split1",
                replace(
                    base,
                    max_seed_macro_particles=min(5_000, base.max_seed_macro_particles),
                    max_active_electron_mps=min(5_000, base.max_active_electron_mps),
                    max_active_photon_mps=min(5_000, base.max_active_photon_mps),
                    max_active_positron_mps=min(5_000, base.max_active_positron_mps),
                    merge_dr_m=5.0,
                    merge_dz_m=5.0,
                    merge_strategy=base.merge_strategy,
                    split_weight_factor=1.0,
                ),
            )
        )

    unique: list[tuple[str, str, ReducedConfig]] = []
    seen: set[str] = set()
    for group, label, cfg in variants:
        key = json.dumps(asdict(cfg), sort_keys=True)
        if key in seen:
            continue
        seen.add(key)
        unique.append((group, label, cfg))
    return unique


def run_screen(args: argparse.Namespace) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    base = build_base(args)
    rows: list[dict[str, Any]] = []
    rates = args.rates or DEFAULT_RATES
    for group, label, cfg in variant_configs(base, args):
        for rate in rates:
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
                    "split_weight_factor": cfg.split_weight_factor,
                    "growth_rate_scale": cfg.growth_rate_scale,
                    "ionization_source_scale": cfg.ionization_source_scale,
                    "conductivity_density_multiplier": cfg.conductivity_density_multiplier,
                    "column_conductivity_fraction": cfg.column_conductivity_fraction,
                    "photon_yield_per_growth_electron": cfg.photon_yield_per_growth_electron,
                    "photon_yield_per_path_length_m": cfg.photon_yield_per_path_length_m,
                    "radial_diffusion_sqrt_m": cfg.radial_diffusion_sqrt_m,
                }
            )
            rows.append(row)
    return add_relative_columns(rows), summarize(rows)


def add_relative_columns(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    baselines = {
        float(row["injection_rate_per_s"]): row
        for row in rows
        if row["group"] == "baseline"
    }
    metrics = [
        "weighted_high_energy_electrons_ge_1MeV",
        "weighted_photons_ge_1keV",
        "max_low_energy_density_m3",
        "mean_acceleration_field_fraction",
        "time_mean_field_below_50pct_s",
        "time_fraction_cells_below_50pct_field_ge_90pct_s",
        "time_max_low_energy_density_ge_1e14_s",
    ]
    enriched: list[dict[str, Any]] = []
    for row in rows:
        item = dict(row)
        baseline = baselines.get(float(row["injection_rate_per_s"]))
        for metric_name in metrics:
            ratio = rel_to_baseline(
                row.get(metric_name),
                baseline.get(metric_name) if baseline else None,
            )
            item[f"{metric_name}_rel_to_baseline"] = finite_or_none(ratio)
        enriched.append(item)
    return enriched


def summarize(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    rows = add_relative_columns(rows)
    metrics = [
        "weighted_high_energy_electrons_ge_1MeV_rel_to_baseline",
        "weighted_photons_ge_1keV_rel_to_baseline",
        "max_low_energy_density_m3_rel_to_baseline",
        "mean_acceleration_field_fraction_rel_to_baseline",
        "time_mean_field_below_50pct_s_rel_to_baseline",
        "time_fraction_cells_below_50pct_field_ge_90pct_s_rel_to_baseline",
        "time_max_low_energy_density_ge_1e14_s_rel_to_baseline",
    ]
    summaries: list[dict[str, Any]] = []
    for group in sorted({str(row["group"]) for row in rows if row["group"] != "baseline"}):
        group_rows = [row for row in rows if row["group"] == group]
        summary: dict[str, Any] = {
            "group": group,
            "runs": len(group_rows),
            "max_peak_active_electron_macro_particles": max(
                int(row["peak_active_electron_macro_particles"]) for row in group_rows
            ),
            "max_peak_active_photon_macro_particles": max(
                int(row["peak_active_photon_macro_particles"]) for row in group_rows
            ),
            "max_active_electron_mps": max(
                int(row["max_active_electron_mps"]) for row in group_rows
            ),
            "max_active_photon_mps": max(
                int(row["max_active_photon_mps"]) for row in group_rows
            ),
        }
        for metric_name in metrics:
            values = [
                float(row[metric_name])
                for row in group_rows
                if row.get(metric_name) not in ("", None)
            ]
            if values:
                deviations = [abs(value - 1.0) for value in values]
                summary[f"{metric_name}_max_abs_deviation"] = finite_or_none(max(deviations))
                summary[f"{metric_name}_min"] = finite_or_none(min(values))
                summary[f"{metric_name}_max"] = finite_or_none(max(values))
            else:
                summary[f"{metric_name}_max_abs_deviation"] = None
                summary[f"{metric_name}_min"] = None
                summary[f"{metric_name}_max"] = None
        summaries.append(summary)
    return summaries


def make_plot(out: Path, rows: list[dict[str, Any]]) -> None:
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as exc:
        print(f"Plotting skipped: {exc}")
        return

    selected = [row for row in rows if row["group"] != "baseline"]
    if not selected:
        return
    labels = [f"{row['group']}:{row['case']}" for row in selected]
    x = np.arange(len(selected))
    fig, ax = plt.subplots(figsize=(10.5, 4.8), dpi=180, constrained_layout=True)
    ax.axhline(1.0, color="black", linewidth=1.0, alpha=0.5)
    for metric_name, label in [
        ("weighted_high_energy_electrons_ge_1MeV_rel_to_baseline", "electrons"),
        ("weighted_photons_ge_1keV_rel_to_baseline", "photons"),
        ("max_low_energy_density_m3_rel_to_baseline", "max density"),
        ("mean_acceleration_field_fraction_rel_to_baseline", "mean field"),
    ]:
        ax.plot(
            x,
            [
                np.nan if row.get(metric_name) is None else float(row[metric_name])
                for row in selected
            ],
            marker="o",
            label=label,
        )
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=7)
    ax.set_ylabel("relative to same-rate baseline")
    ax.set_title("Reduced RZ macro-particle representation sensitivity")
    ax.grid(True, alpha=0.25)
    ax.legend()
    fig.savefig(out / "macro_representation_relative.png")
    plt.close(fig)


def fmt(value: Any) -> str:
    if value in ("", None):
        return "n/a"
    return f"{float(value):.4g}"


def write_report(
    out: Path,
    rows: list[dict[str, Any]],
    summaries: list[dict[str, Any]],
    metadata: dict[str, Any],
) -> None:
    baseline = next(row for row in rows if row["group"] == "baseline")
    lines = [
        "# Macro-Particle Representation Sensitivity",
        "",
        "Generated by `scripts/gourbin_macro_representation_sensitivity.py`.",
        "",
        "This is a RAM-bounded attribution screen for the reduced RZ scaffold. It changes macro-particle representation controls while keeping the physical setup and reduced-model coefficients fixed. It is not promoted as paper-level verification.",
        "",
        "## Baseline",
        "",
        f"- Injection rate: `{float(baseline['injection_rate_per_s']):.6g} s^-1`.",
        f"- Seed sampling: `{baseline['seed_sampling_mode']}`.",
        f"- Transport sampling: `{baseline['transport_sampling_mode']}`.",
        f"- Active macro-particle cap: `{int(baseline['max_active_electron_mps'])}`.",
        f"- Merge strategy: `{baseline['merge_strategy']}`.",
        f"- Merge cell: `{float(baseline['merge_dr_m']):.6g} m x {float(baseline['merge_dz_m']):.6g} m`.",
        f"- Split weight factor: `{float(baseline['split_weight_factor']):.6g}`.",
        f"- Final weighted high-energy electrons: `{float(baseline['weighted_high_energy_electrons_ge_1MeV']):.6g}`.",
        f"- Final weighted photons: `{float(baseline['weighted_photons_ge_1keV']):.6g}`.",
        f"- Max low-energy density: `{float(baseline['max_low_energy_density_m3']):.6g} m^-3`.",
        f"- Mean acceleration field fraction: `{float(baseline['mean_acceleration_field_fraction']):.6g}`.",
        "",
        "## Group Deviations",
        "",
    ]
    for summary in summaries:
        lines.append(
            "- "
            + summary["group"]
            + ": electrons `"
            + fmt(
                summary.get(
                    "weighted_high_energy_electrons_ge_1MeV_rel_to_baseline_max_abs_deviation"
                )
            )
            + "`, photons `"
            + fmt(summary.get("weighted_photons_ge_1keV_rel_to_baseline_max_abs_deviation"))
            + "`, density `"
            + fmt(summary.get("max_low_energy_density_m3_rel_to_baseline_max_abs_deviation"))
            + "`, mean field `"
            + fmt(
                summary.get(
                    "mean_acceleration_field_fraction_rel_to_baseline_max_abs_deviation"
                )
            )
            + "`, peak electron MPs `"
            + str(summary["max_peak_active_electron_macro_particles"])
            + "`."
        )
    lines.extend(
        [
            "",
            "## Interpretation",
            "",
            "Large deviations in this screen mean the reduced result depends on macro-particle representation choices and should be treated as not yet converged. Small deviations would support promotion to a heavier WarpX-coupled convergence suite, but would still not replace that suite.",
            "",
            "## Outputs",
            "",
            "- `macro_representation_runs.csv`",
            "- `macro_representation_group_summary.csv`",
            "- `macro_representation_summary.json`",
            "- `macro_representation_relative.png`",
            "",
            "Status: `" + str(metadata["status"]) + "`.",
        ]
    )
    (out / "macro_representation_report.md").write_text(
        "\n".join(lines) + "\n", encoding="utf-8"
    )


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--rates", nargs="*", type=float)
    parser.add_argument("--dt-ns", type=float, default=5.0)
    parser.add_argument("--collision-substeps", type=int, default=1)
    parser.add_argument("--dr-m", type=float, default=5.0)
    parser.add_argument("--dz-m", type=float, default=5.0)
    parser.add_argument("--max-seed-macro-particles", type=int, default=10_000)
    parser.add_argument("--max-active-mps", type=int, default=10_000)
    parser.add_argument(
        "--seed-sampling-mode",
        choices=sorted(SEED_SAMPLING_MODES),
        default="stratified",
    )
    parser.add_argument(
        "--transport-sampling-mode",
        choices=sorted(TRANSPORT_SAMPLING_MODES),
        default="stratified",
    )
    parser.add_argument("--random-seed", type=int, default=24608922)
    parser.add_argument("--merge-dr-m", type=float, default=10.0)
    parser.add_argument("--merge-dz-m", type=float, default=10.0)
    parser.add_argument(
        "--merge-strategy",
        choices=sorted(MERGE_STRATEGIES),
        default="cell_moment",
    )
    parser.add_argument("--split-weight-factor", type=float, default=0.0)
    parser.add_argument("--cap-sweep", nargs="*", type=int, default=[2_500, 5_000, 10_000])
    parser.add_argument("--merge-sweep-m", nargs="*", type=float, default=[20.0, 5.0, 2.5])
    parser.add_argument(
        "--merge-strategy-sweep",
        nargs="*",
        choices=sorted(MERGE_STRATEGIES),
        default=["systematic_resample"],
    )
    parser.add_argument("--split-sweep", nargs="*", type=float, default=[0.5, 1.0, 2.0])
    parser.add_argument("--include-combined-probe", action="store_true")
    parser.add_argument("--growth-rate-scale", type=float, default=4.95)
    parser.add_argument("--ionization-source-scale", type=float, default=0.012)
    parser.add_argument("--conductivity-density-multiplier", type=float, default=110.0)
    parser.add_argument("--column-conductivity-fraction", type=float, default=0.5)
    parser.add_argument("--photon-yield-per-growth-electron", type=float, default=2.4)
    parser.add_argument("--photon-yield-per-path-length-m", type=float, default=0.0)
    parser.add_argument("--radial-diffusion-sqrt-m", type=float, default=2.8)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if args.max_active_mps > 10_000 or args.max_seed_macro_particles > 10_000:
        raise ValueError("This RAM-bounded screen is capped at 10000 macro-particles.")
    if any(cap > 10_000 for cap in args.cap_sweep):
        raise ValueError("--cap-sweep entries must be <= 10000.")
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    rows, summaries = run_screen(args)
    metadata = {
        "status": "macro_representation_attribution_only_not_final_promotion",
        "output_dir": workspace_path(out),
        "rates_per_s": args.rates or DEFAULT_RATES,
        "args": vars(args),
        "run_count": len(rows),
        "groups": sorted({row["group"] for row in rows}),
        "max_peak_active_electron_macro_particles": max(
            int(row["peak_active_electron_macro_particles"]) for row in rows
        ),
        "max_peak_active_photon_macro_particles": max(
            int(row["peak_active_photon_macro_particles"]) for row in rows
        ),
        "summary": summaries,
    }
    write_csv(out / "macro_representation_runs.csv", rows)
    write_csv(out / "macro_representation_group_summary.csv", summaries)
    (out / "macro_representation_summary.json").write_text(
        json.dumps(metadata, indent=2, sort_keys=True, default=str), encoding="utf-8"
    )
    make_plot(out, rows)
    write_report(out, rows, summaries, metadata)
    print(f"Wrote macro representation sensitivity outputs to {workspace_path(out)}")


if __name__ == "__main__":
    main()
