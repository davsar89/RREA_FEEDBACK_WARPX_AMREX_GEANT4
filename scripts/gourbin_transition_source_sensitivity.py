"""Low-energy source-strength sensitivity for the Gourbin reduced candidate.

This screen asks a narrow post-classification question: the current packaged
candidate is slightly below the visible low-energy density threshold at the
paper transition rate, so does a small, predeclared change in low-energy source
strength move the transition without breaking other quantities?

It is a sensitivity screen only.  It does not tune the final solver, update the
packaged candidate, or promote any run.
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
    ReducedConfig,
    ReducedRZSimulation,
    collapse_time_metrics,
    injection_rates,
)


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT_DIR = (
    ROOT / "results" / "gourbin_2024" / "reduced_rz_transition_source_sensitivity"
)
DEFAULT_TARGETS = ROOT / "data" / "gourbin_2024" / "figure_targets.json"
VISIBLE_DENSITY_M3 = 1.0e14


def load_json(path: Path) -> dict[str, Any]:
    if not path.exists():
        return {}
    return json.loads(path.read_text(encoding="utf-8"))


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def workspace_path(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(ROOT))
    except (OSError, ValueError):
        return str(path)


def as_float(value: Any, default: float = math.nan) -> float:
    try:
        if value in ("", None):
            return default
        return float(value)
    except (TypeError, ValueError):
        return default


def ratio(observed: float, target: float) -> float | None:
    if not math.isfinite(observed) or not math.isfinite(target) or target == 0.0:
        return None
    return observed / target


def factor_error(observed: float, target: float) -> float:
    value = ratio(observed, target)
    if value is None or value <= 0.0:
        return math.inf
    return max(value, 1.0 / value)


def first_rate_exceeding(rows: list[dict[str, Any]], column: str, threshold: float) -> float | None:
    for row in sorted(rows, key=lambda item: float(item["injection_rate_per_s"])):
        if float(row[column]) >= threshold:
            return float(row["injection_rate_per_s"])
    return None


def nearest_row(rows: list[dict[str, Any]], rate: float) -> dict[str, Any]:
    return min(
        rows,
        key=lambda row: abs(
            math.log10(float(row["injection_rate_per_s"])) - math.log10(rate)
        ),
    )


def figure3_targets_by_rate(targets: dict[str, Any], species: str) -> dict[float, float]:
    figure3 = targets.get("figure3_time_series", {})
    key = "electron_curves" if species == "electron" else "photon_curves"
    output: dict[float, float] = {}
    for curve in figure3.get(key, []):
        rate = as_float(curve.get("injection_rate_per_s"))
        final = as_float(curve.get("final_count"))
        if math.isfinite(rate) and math.isfinite(final):
            output[rate] = final
    return output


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


def run_factor(factor: float, rates: list[float], base_cfg: ReducedConfig) -> list[dict[str, Any]]:
    cfg = replace(
        base_cfg,
        ionization_source_scale=base_cfg.ionization_source_scale * factor,
    )
    rows: list[dict[str, Any]] = []
    for rate in rates:
        print(f"Running source factor {factor:.6g} at {rate:.2e} s^-1")
        sim = ReducedRZSimulation(cfg, rate)
        case = sim.run()
        row = final_metrics(case)
        row.update(
            {
                "source_factor": factor,
                "base_ionization_source_scale": base_cfg.ionization_source_scale,
                "effective_ionization_source_scale": cfg.ionization_source_scale,
                "growth_rate_scale": cfg.growth_rate_scale,
                "conductivity_density_multiplier": cfg.conductivity_density_multiplier,
                "photon_yield_per_growth_electron": cfg.photon_yield_per_growth_electron,
                "photon_yield_per_path_length_m": cfg.photon_yield_per_path_length_m,
                "max_active_electron_mps": cfg.max_active_electron_mps,
                "max_active_photon_mps": cfg.max_active_photon_mps,
                "seed_sampling_mode": cfg.seed_sampling_mode,
                "independent_species_rng": cfg.independent_species_rng,
            }
        )
        rows.append(row)
    return rows


def summarize_factor(
    factor: float,
    rows: list[dict[str, Any]],
    targets: dict[str, Any],
) -> dict[str, Any]:
    target_bands = targets.get("derived_bands", {})
    transition_target = as_float(
        target_bands.get("first_rate_exceeding_1e14_per_s"), 2.94e17
    )
    transition_observed = first_rate_exceeding(
        rows, "max_low_energy_density_m3", VISIBLE_DENSITY_M3
    )
    strongest = max(rows, key=lambda row: float(row["injection_rate_per_s"]))
    # Figure 4's extracted strongest injected count is represented by the
    # highest paper-rate case in this fixed nine-rate screen.
    near_5e15 = strongest
    high_rows = sorted(rows, key=lambda row: float(row["injection_rate_per_s"]))[-3:]
    electron_targets = figure3_targets_by_rate(targets, "electron")
    photon_targets = figure3_targets_by_rate(targets, "photon")
    electron_factors = []
    photon_factors = []
    for rate, target in electron_targets.items():
        observed = float(nearest_row(rows, rate)["weighted_high_energy_electrons_ge_1MeV"])
        electron_factors.append(factor_error(observed, target))
    for rate, target in photon_targets.items():
        observed = float(nearest_row(rows, rate)["weighted_photons_ge_1keV"])
        photon_factors.append(factor_error(observed, target))
    target_rate_row = nearest_row(rows, transition_target)
    previous_row = nearest_row(rows, transition_target / 10.0)
    return {
        "source_factor": factor,
        "transition_observed_rate_per_s": transition_observed,
        "transition_target_rate_per_s": transition_target,
        "transition_decade_error": (
            abs(math.log10(transition_observed / transition_target))
            if transition_observed and transition_target > 0.0
            else math.inf
        ),
        "target_rate_max_density_m3": target_rate_row["max_low_energy_density_m3"],
        "previous_decade_max_density_m3": previous_row["max_low_energy_density_m3"],
        "previous_decade_crosses_visible_density": (
            previous_row["max_low_energy_density_m3"] >= VISIBLE_DENSITY_M3
        ),
        "figure2_max_density_factor": factor_error(
            max(float(row["max_low_energy_density_m3"]) for row in rows),
            as_float(target_bands.get("figure2_max_density_m3")),
        ),
        "figure4_electron_factor": factor_error(
            float(near_5e15["weighted_high_energy_electrons_ge_1MeV"]),
            as_float(target_bands.get("figure4_electron_count_near_5e15_injected")),
        ),
        "figure4_photon_factor": factor_error(
            float(near_5e15["weighted_photons_ge_1keV"]),
            as_float(target_bands.get("figure4_photon_count_near_5e15_injected")),
        ),
        "figure3_electron_worst_factor": max(electron_factors) if electron_factors else math.inf,
        "figure3_photon_worst_factor": max(photon_factors) if photon_factors else math.inf,
        "high_rate_electron_min": min(
            float(row["weighted_high_energy_electrons_ge_1MeV"]) for row in high_rows
        ),
        "high_rate_electron_max": max(
            float(row["weighted_high_energy_electrons_ge_1MeV"]) for row in high_rows
        ),
        "high_rate_photon_min": min(
            float(row["weighted_photons_ge_1keV"]) for row in high_rows
        ),
        "high_rate_photon_max": max(
            float(row["weighted_photons_ge_1keV"]) for row in high_rows
        ),
        "strongest_mean_field_fraction": strongest["mean_acceleration_field_fraction"],
        "strongest_fraction_below_50pct_field": strongest[
            "fraction_acceleration_cells_below_50pct_field"
        ],
        "max_macro_electrons": max(int(row["macro_high_energy_electrons"]) for row in rows),
        "max_macro_photons": max(int(row["macro_photons"]) for row in rows),
    }


def write_report(
    path: Path,
    summary_rows: list[dict[str, Any]],
    metadata: dict[str, Any],
) -> None:
    best_transition = min(
        summary_rows,
        key=lambda row: (
            float(row["transition_decade_error"]),
            float(row["figure2_max_density_factor"]),
        ),
    )
    lines = [
        "# Transition Source Sensitivity",
        "",
        "Generated by `scripts/gourbin_transition_source_sensitivity.py`.",
        "",
        "This screen varies only the low-energy source strength around the",
        "packaged reduced candidate. It is a sensitivity study, not an",
        "optimization step and not a final-run promotion.",
        "",
        f"- Rates per factor: `{len(metadata['rates_per_s'])}`.",
        f"- Source factors: `{metadata['source_factors']}`.",
        f"- Base ionization source scale: `{metadata['base_config']['ionization_source_scale']}`.",
        f"- Base growth-rate scale: `{metadata['base_config']['growth_rate_scale']}`.",
        f"- Base conductivity density multiplier: `{metadata['base_config']['conductivity_density_multiplier']}`.",
        "",
        "## Best Transition Case In This Screen",
        "",
        f"- Source factor: `{best_transition['source_factor']:.6g}`.",
        f"- Observed transition rate: `{best_transition['transition_observed_rate_per_s']:.6g} s^-1`.",
        f"- Transition decade error: `{best_transition['transition_decade_error']:.6g}`.",
        f"- Figure 2 max-density factor: `{best_transition['figure2_max_density_factor']:.6g}`.",
        f"- Figure 3 electron worst factor: `{best_transition['figure3_electron_worst_factor']:.6g}`.",
        f"- Figure 3 photon worst factor: `{best_transition['figure3_photon_worst_factor']:.6g}`.",
        "",
        "## Factor Summary",
        "",
        "| Source Factor | Transition Rate | Transition Decades | F2 Density Factor | F3 e Worst | F3 gamma Worst | F4 e Factor | F4 gamma Factor | Max MPs e/gamma |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |",
    ]
    for row in summary_rows:
        lines.append(
            f"| `{row['source_factor']:.6g}` | `{row['transition_observed_rate_per_s']:.6g}` | "
            f"`{row['transition_decade_error']:.6g}` | `{row['figure2_max_density_factor']:.6g}` | "
            f"`{row['figure3_electron_worst_factor']:.6g}` | `{row['figure3_photon_worst_factor']:.6g}` | "
            f"`{row['figure4_electron_factor']:.6g}` | `{row['figure4_photon_factor']:.6g}` | "
            f"`{row['max_macro_electrons']}/{row['max_macro_photons']}` |"
        )
    lines.extend(
        [
            "",
            "## Interpretation",
            "",
            "This sensitivity tests whether the low-energy density transition failure",
            "is a small source-strength displacement. A factor that fixes the",
            "transition must still be treated as sensitivity evidence unless the",
            "full nine-rate target and convergence gates also pass.",
            "",
        ]
    )
    path.write_text("\n".join(lines), encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--targets", type=Path, default=DEFAULT_TARGETS)
    parser.add_argument("--source-factors", nargs="*", type=float, default=[1.0, 1.25, 1.4429310670328055, 1.75])
    parser.add_argument("--rates", nargs="*", type=float, default=None)
    parser.add_argument("--growth-rate-scale", type=float, default=4.95)
    parser.add_argument("--ionization-source-scale", type=float, default=0.012)
    parser.add_argument("--conductivity-density-multiplier", type=float, default=110.0)
    parser.add_argument("--photon-yield-per-growth-electron", type=float, default=2.4)
    parser.add_argument("--photon-yield-per-path-length-m", type=float, default=0.0)
    parser.add_argument("--max-active-mps", type=int, default=10_000)
    parser.add_argument("--max-seed-macro-particles", type=int, default=10_000)
    parser.add_argument("--seed-sampling-mode", choices=["random", "stratified"], default="random")
    parser.add_argument("--random-seed", type=int, default=24608922)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    targets = load_json(args.targets)
    rates = args.rates if args.rates else injection_rates()
    base_cfg = ReducedConfig(
        growth_rate_scale=args.growth_rate_scale,
        ionization_source_scale=args.ionization_source_scale,
        conductivity_density_multiplier=args.conductivity_density_multiplier,
        photon_yield_per_growth_electron=args.photon_yield_per_growth_electron,
        photon_yield_per_path_length_m=args.photon_yield_per_path_length_m,
        max_seed_macro_particles=args.max_seed_macro_particles,
        max_active_electron_mps=args.max_active_mps,
        max_active_photon_mps=args.max_active_mps,
        seed_sampling_mode=args.seed_sampling_mode,
        random_seed=args.random_seed,
    )

    run_rows: list[dict[str, Any]] = []
    summary_rows: list[dict[str, Any]] = []
    for factor in args.source_factors:
        rows = run_factor(factor, rates, base_cfg)
        run_rows.extend(rows)
        summary_rows.append(summarize_factor(factor, rows, targets))

    metadata = {
        "description": "Low-energy source-strength sensitivity around the packaged reduced candidate.",
        "generated_by": "scripts/gourbin_transition_source_sensitivity.py",
        "status": "sensitivity_only_not_final_promotion",
        "rates_per_s": rates,
        "source_factors": args.source_factors,
        "base_config": asdict(base_cfg),
        "macro_particle_semantics": "weighted counts are physical populations carried by bounded macro-particles",
        "outputs": {
            "runs_csv": workspace_path(out / "transition_source_sensitivity_runs.csv"),
            "summary_csv": workspace_path(out / "transition_source_sensitivity_summary.csv"),
            "summary_json": workspace_path(out / "transition_source_sensitivity_summary.json"),
            "report_md": workspace_path(out / "transition_source_sensitivity.md"),
        },
    }
    payload = {
        **metadata,
        "summary": summary_rows,
    }
    write_csv(out / "transition_source_sensitivity_runs.csv", run_rows)
    write_csv(out / "transition_source_sensitivity_summary.csv", summary_rows)
    (out / "transition_source_sensitivity_summary.json").write_text(
        json.dumps(payload, indent=2) + "\n", encoding="utf-8"
    )
    write_report(out / "transition_source_sensitivity.md", summary_rows, metadata)
    print(f"Wrote transition source sensitivity to {out}")


if __name__ == "__main__":
    main()
