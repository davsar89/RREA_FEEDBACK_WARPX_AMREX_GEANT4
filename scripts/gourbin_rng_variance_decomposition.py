"""RAM-bounded RNG variance attribution for the reduced Gourbin RZ model.

This screen is not a final-paper convergence proof.  It separates source
placement variance from transport/diffusion RNG variance around the current
best reduced candidate so later convergence work can target the right knob.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np

from gourbin_reduced_rz_model import (
    ReducedConfig,
    ReducedRZSimulation,
    collapse_time_metrics,
)


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT_DIR = (
    ROOT / "results" / "gourbin_2024" / "reduced_rz_rng_variance_decomposition"
)
DEFAULT_RATES = [2.94e18, 2.94e21]
DEFAULT_SEEDS = [24608922, 24608923, 24608924]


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


def rel_spread(values: list[float]) -> tuple[float | None, float | None, float | None]:
    clean = [float(value) for value in values if math.isfinite(float(value))]
    if not clean:
        return None, None, None
    mean = float(np.mean(clean))
    if mean == 0.0:
        return mean, 0.0, 0.0
    spread = max(abs(value - mean) / abs(mean) for value in clean)
    coeff_var = float(np.std(clean, ddof=0) / abs(mean))
    return mean, float(spread), coeff_var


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
        "final_macro_electrons": final["active_electron_macro_particles"],
        "final_macro_photons": final["active_photon_macro_particles"],
        "peak_active_electron_macro_particles": max(
            int(row["active_electron_macro_particles"]) for row in time_series
        ),
        "peak_active_photon_macro_particles": max(
            int(row["active_photon_macro_particles"]) for row in time_series
        ),
        **collapse,
    }


def scenario_configs(base: ReducedConfig) -> list[tuple[str, ReducedConfig]]:
    return [
        (
            "random_source_with_transport_diffusion",
            replace(
                base,
                seed_sampling_mode="random",
                transport_sampling_mode="random",
                radial_diffusion_sqrt_m=2.8,
            ),
        ),
        (
            "stratified_source_with_transport_diffusion",
            replace(
                base,
                seed_sampling_mode="stratified",
                transport_sampling_mode="random",
                radial_diffusion_sqrt_m=2.8,
            ),
        ),
        (
            "stratified_source_stratified_transport_diffusion",
            replace(
                base,
                seed_sampling_mode="stratified",
                transport_sampling_mode="stratified",
                radial_diffusion_sqrt_m=2.8,
            ),
        ),
        (
            "random_source_no_transport_diffusion",
            replace(
                base,
                seed_sampling_mode="random",
                transport_sampling_mode="random",
                radial_diffusion_sqrt_m=0.0,
            ),
        ),
        (
            "stratified_source_no_transport_diffusion",
            replace(
                base,
                seed_sampling_mode="stratified",
                transport_sampling_mode="random",
                radial_diffusion_sqrt_m=0.0,
            ),
        ),
    ]


def run_screen(args: argparse.Namespace) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    base = ReducedConfig(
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
    rates = args.rates or DEFAULT_RATES
    seeds = args.seeds or DEFAULT_SEEDS
    rows: list[dict[str, Any]] = []
    for scenario, cfg0 in scenario_configs(base):
        for rate in rates:
            for seed in seeds:
                cfg = replace(cfg0, random_seed=seed)
                print(f"Running {scenario} seed={seed} rate={rate:.2e} s^-1")
                sim = ReducedRZSimulation(cfg, rate)
                case = sim.run()
                row = final_metrics(case)
                row.update(
                    {
                        "scenario": scenario,
                        "random_seed": seed,
                        "seed_sampling_mode": cfg.seed_sampling_mode,
                        "transport_sampling_mode": cfg.transport_sampling_mode,
                        "radial_diffusion_sqrt_m": cfg.radial_diffusion_sqrt_m,
                        "max_seed_macro_particles": cfg.max_seed_macro_particles,
                        "max_active_electron_mps": cfg.max_active_electron_mps,
                        "max_active_photon_mps": cfg.max_active_photon_mps,
                        "growth_rate_scale": cfg.growth_rate_scale,
                        "ionization_source_scale": cfg.ionization_source_scale,
                        "conductivity_density_multiplier": cfg.conductivity_density_multiplier,
                        "photon_yield_per_growth_electron": cfg.photon_yield_per_growth_electron,
                        "photon_yield_per_path_length_m": cfg.photon_yield_per_path_length_m,
                    }
                )
                rows.append(row)
    return rows, summarize(rows)


def summarize(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    metrics = [
        "weighted_high_energy_electrons_ge_1MeV",
        "weighted_photons_ge_1keV",
        "max_low_energy_density_m3",
        "mean_acceleration_field_fraction",
        "time_mean_field_below_50pct_s",
        "time_fraction_cells_below_50pct_field_ge_90pct_s",
        "time_max_low_energy_density_ge_1e14_s",
    ]
    summary_rows: list[dict[str, Any]] = []
    scenarios = sorted({str(row["scenario"]) for row in rows})
    rates = sorted({float(row["injection_rate_per_s"]) for row in rows})
    for scenario in scenarios:
        scenario_rows = [row for row in rows if row["scenario"] == scenario]
        item: dict[str, Any] = {
            "scenario": scenario,
            "runs": len(scenario_rows),
            "rates": len({float(row["injection_rate_per_s"]) for row in scenario_rows}),
            "seeds": len({int(row["random_seed"]) for row in scenario_rows}),
            "max_peak_active_electron_macro_particles": max(
                int(row["peak_active_electron_macro_particles"])
                for row in scenario_rows
            ),
            "max_peak_active_photon_macro_particles": max(
                int(row["peak_active_photon_macro_particles"]) for row in scenario_rows
            ),
        }
        for metric in metrics:
            max_spread = 0.0
            max_cv = 0.0
            worst_rate = None
            for rate in rates:
                selected = [
                    float(row[metric])
                    for row in scenario_rows
                    if float(row["injection_rate_per_s"]) == rate
                    and row.get(metric) not in ("", None)
                ]
                _, spread, cv = rel_spread(selected)
                if spread is not None and spread >= max_spread:
                    max_spread = spread
                    max_cv = cv or 0.0
                    worst_rate = rate
            item[f"{metric}_max_rel_spread"] = finite_or_none(max_spread)
            item[f"{metric}_max_coeff_var"] = finite_or_none(max_cv)
            item[f"{metric}_worst_rate_per_s"] = finite_or_none(worst_rate)
        summary_rows.append(item)
    return summary_rows


def summary_by_scenario(summary_rows: list[dict[str, Any]]) -> dict[str, dict[str, Any]]:
    return {str(row["scenario"]): row for row in summary_rows}


def write_report(
    out: Path,
    rows: list[dict[str, Any]],
    summary_rows: list[dict[str, Any]],
    metadata: dict[str, Any],
) -> None:
    by_scenario = summary_by_scenario(summary_rows)
    random_default = by_scenario.get("random_source_with_transport_diffusion", {})
    stratified_default = by_scenario.get(
        "stratified_source_with_transport_diffusion", {}
    )
    deterministic = by_scenario.get("stratified_source_no_transport_diffusion", {})
    deterministic_transport = by_scenario.get(
        "stratified_source_stratified_transport_diffusion", {}
    )
    lines = [
        "# RNG Variance Decomposition",
        "",
        "Generated by `scripts/gourbin_rng_variance_decomposition.py`.",
        "",
        "This screen varies random seeds under fixed reduced-model physics. It is a",
        "variance-attribution diagnostic, not a final convergence proof and not a",
        "paper-run promotion.",
        "",
        f"- Rates: `{metadata['rates_per_s']}`.",
        f"- Seeds: `{metadata['random_seeds']}`.",
        f"- Maximum active macro-particle cap: `{metadata['max_active_mps']}`.",
        "",
        "## Key Attribution",
        "",
        "- Random source plus transport diffusion electron spread: "
        f"`{random_default.get('weighted_high_energy_electrons_ge_1MeV_max_rel_spread'):.6g}`.",
        "- Stratified source plus transport diffusion electron spread: "
        f"`{stratified_default.get('weighted_high_energy_electrons_ge_1MeV_max_rel_spread'):.6g}`.",
        "- Stratified source without transport diffusion electron spread: "
        f"`{deterministic.get('weighted_high_energy_electrons_ge_1MeV_max_rel_spread'):.6g}`.",
        "- Stratified source plus stratified transport diffusion electron spread: "
        f"`{deterministic_transport.get('weighted_high_energy_electrons_ge_1MeV_max_rel_spread'):.6g}`.",
        "",
        "## Scenario Summary",
        "",
        "| Scenario | Runs | e Spread | Gamma Spread | Density Spread | Field Spread | Peak MPs e/gamma |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for row in summary_rows:
        lines.append(
            "| `{scenario}` | `{runs}` | `{e:.6g}` | `{g:.6g}` | `{d:.6g}` | `{f:.6g}` | `{me}/{mg}` |".format(
                scenario=row["scenario"],
                runs=row["runs"],
                e=row["weighted_high_energy_electrons_ge_1MeV_max_rel_spread"],
                g=row["weighted_photons_ge_1keV_max_rel_spread"],
                d=row["max_low_energy_density_m3_max_rel_spread"],
                f=row["mean_acceleration_field_fraction_max_rel_spread"],
                me=row["max_peak_active_electron_macro_particles"],
                mg=row["max_peak_active_photon_macro_particles"],
            )
        )
    lines.extend(
        [
            "",
            "## Interpretation",
            "",
            "If the stratified/no-diffusion row has near-zero spread, the reduced solver",
            "is deterministic when both source placement and transport diffusion are",
            "made deterministic. Any remaining spread in the stratified/diffusion row",
            "then comes from transport/diffusion randomness, while the difference",
            "between random-source and stratified-source rows measures source-placement",
            "noise. The final paper run still requires full target agreement and the",
            "predeclared convergence tolerances.",
            "",
            "Outputs:",
            "",
            "- `rng_variance_runs.csv`",
            "- `rng_variance_summary.csv`",
            "- `rng_variance_summary.json`",
        ]
    )
    (out / "rng_variance_decomposition.md").write_text(
        "\n".join(lines) + "\n", encoding="utf-8"
    )


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--rates", type=float, nargs="*", default=DEFAULT_RATES)
    parser.add_argument("--seeds", type=int, nargs="*", default=DEFAULT_SEEDS)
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
    parser.add_argument("--photon-yield-per-growth-electron", type=float, default=2.4)
    parser.add_argument("--photon-yield-per-path-length-m", type=float, default=0.0)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    rows, summary_rows = run_screen(args)
    metadata = {
        "generated_by": "scripts/gourbin_rng_variance_decomposition.py",
        "status": "variance_attribution_only_not_final_promotion",
        "rates_per_s": args.rates,
        "random_seeds": args.seeds,
        "max_active_mps": args.max_active_mps,
        "base_config": {
            "dt_ns": args.dt_ns,
            "collision_substeps": args.collision_substeps,
            "dr_m": args.dr_m,
            "dz_m": args.dz_m,
            "max_seed_macro_particles": args.max_seed_macro_particles,
            "growth_rate_scale": args.growth_rate_scale,
            "ionization_source_scale": args.ionization_source_scale,
            "conductivity_density_multiplier": args.conductivity_density_multiplier,
            "column_conductivity_fraction": args.column_conductivity_fraction,
            "photon_yield_per_growth_electron": args.photon_yield_per_growth_electron,
            "photon_yield_per_path_length_m": args.photon_yield_per_path_length_m,
        },
        "outputs": {
            "runs_csv": workspace_path(out / "rng_variance_runs.csv"),
            "summary_csv": workspace_path(out / "rng_variance_summary.csv"),
            "summary_json": workspace_path(out / "rng_variance_summary.json"),
            "report_md": workspace_path(out / "rng_variance_decomposition.md"),
        },
    }
    payload = {
        **metadata,
        "summary": summary_rows,
    }
    write_csv(out / "rng_variance_runs.csv", rows)
    write_csv(out / "rng_variance_summary.csv", summary_rows)
    (out / "rng_variance_summary.json").write_text(
        json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    write_report(out, rows, summary_rows, metadata)
    print(f"Wrote RNG variance decomposition to {out}")


if __name__ == "__main__":
    main()
