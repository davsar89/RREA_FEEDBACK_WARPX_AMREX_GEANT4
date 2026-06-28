"""Compare existing reduced-RZ parameter scans with extracted Gourbin targets.

This is an evidence-gathering script, not a new simulation.  It reads existing
`scan_summary.csv` outputs and records which reduced-model parameter choices
are closest to the author Figure 2/3/4 targets.  It is a post-hoc comparison
tool, not an optimizer or a fitting loop.  Sparse two-rate screens are kept
separate from complete nine-rate paper scans.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from dataclasses import dataclass, asdict
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_RESULTS_DIR = ROOT / "results" / "gourbin_2024"
DEFAULT_TARGET_JSON = ROOT / "data" / "gourbin_2024" / "figure_targets.json"
DEFAULT_OUTPUT_DIR = DEFAULT_RESULTS_DIR / "reduced_calibration_screen"
PAPER_RATES = [2.94 * 10.0**power for power in range(13, 22)]


@dataclass
class ScanScore:
    scan_name: str
    scan_path: str
    row_count: int
    compared_figure3_rates: int
    complete_nine_rate_scan: bool
    includes_lowest_rate: bool
    includes_highest_rate: bool
    high_rate_electron_count: float | None
    high_rate_photon_count: float | None
    high_rate_max_density_m3: float | None
    high_rate_mean_field_fraction: float | None
    high_rate_fraction_below_50pct_field: float | None
    figure2_max_density_factor: float | None
    figure4_electron_factor: float | None
    figure4_photon_factor: float | None
    figure3_worst_electron_factor: float | None
    figure3_worst_photon_factor: float | None
    high_rate_mean_field_quench_factor: float | None
    high_rate_below50_field_factor: float | None
    transition_rate_per_s: float | None
    transition_decade_error: float | None
    target_gate_failures: str
    target_gate_pass_count: int
    target_gate_check_count: int
    target_gate_ready: bool
    combined_log_factor_score: float
    growth_rate_scale: float | None
    ionization_source_scale: float | None
    conductivity_density_multiplier: float | None
    column_conductivity_fraction: float | None
    photon_yield_per_growth_electron: float | None
    photon_yield_per_path_length_m: float | None
    dt_s: float | None
    max_active_electron_mps: float | None
    max_active_photon_mps: float | None
    independent_species_rng: bool


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-dir", type=Path, default=DEFAULT_RESULTS_DIR)
    parser.add_argument("--target-json", type=Path, default=DEFAULT_TARGET_JSON)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def load_json(path: Path) -> dict[str, Any]:
    if not path.exists():
        return {}
    return json.loads(path.read_text(encoding="utf-8"))


def load_csv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open("r", newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def workspace_path(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(ROOT))
    except (OSError, ValueError):
        return str(path)


def as_float(row: dict[str, str], key: str) -> float | None:
    value = row.get(key, "")
    if value == "":
        return None
    return float(value)


def finite_factor(observed: float | None, target: float) -> float | None:
    if observed is None or observed <= 0.0 or target <= 0.0:
        return None
    return max(observed / target, target / observed)


def log_factor(factor: float | None) -> float:
    if factor is None or not math.isfinite(factor) or factor <= 0.0:
        return 100.0
    return abs(math.log(factor))


def factor_pass(factor: float | None, tolerance: float = 2.0) -> bool:
    return factor is not None and factor <= tolerance


def ratio_pass(value: float | None, threshold: float, direction: str) -> bool:
    if value is None:
        return False
    if direction == "le":
        return value <= threshold
    if direction == "ge":
        return value >= threshold
    raise ValueError(f"unsupported direction {direction!r}")


def rate_key(rate: float) -> str:
    return f"{rate:.6e}"


def nearest_row(rows: list[dict[str, str]], rate: float) -> dict[str, str] | None:
    if not rows:
        return None
    return min(rows, key=lambda row: abs(math.log(float(row["injection_rate_per_s"]) / rate)))


def has_rate(rows: list[dict[str, str]], rate: float, rel_tol: float = 1.0e-9) -> bool:
    for row in rows:
        current = float(row["injection_rate_per_s"])
        if abs(current - rate) <= rel_tol * max(abs(rate), 1.0):
            return True
    return False


def target_time_series(targets: dict[str, Any], quantity: str) -> dict[str, float]:
    figure3 = targets.get("figure3_time_series", {})
    curves = figure3.get(f"{quantity}_curves", [])
    output: dict[str, float] = {}
    for curve in curves:
        rate = float(curve["injection_rate_per_s"])
        output[rate_key(rate)] = float(curve["final_count"])
    return output


def first_rate_exceeding(rows: list[dict[str, str]], threshold: float) -> float | None:
    for row in sorted(rows, key=lambda item: float(item["injection_rate_per_s"])):
        density = as_float(row, "max_low_energy_density_m3")
        if density is not None and density >= threshold:
            return float(row["injection_rate_per_s"])
    return None


def log_slope(rows: list[dict[str, str]], x_column: str, y_column: str) -> float:
    xs: list[float] = []
    ys: list[float] = []
    for row in rows:
        x_value = as_float(row, x_column)
        y_value = as_float(row, y_column)
        if x_value is not None and y_value is not None and x_value > 0.0 and y_value > 0.0:
            xs.append(math.log10(x_value))
            ys.append(math.log10(y_value))
    if len(xs) < 2:
        return float("nan")
    x_mean = sum(xs) / len(xs)
    y_mean = sum(ys) / len(ys)
    denominator = sum((x - x_mean) ** 2 for x in xs)
    if denominator == 0.0:
        return float("nan")
    return sum((x - x_mean) * (y - y_mean) for x, y in zip(xs, ys)) / denominator


def max_density(rows: list[dict[str, str]]) -> float | None:
    values = [as_float(row, "max_low_energy_density_m3") for row in rows]
    real_values = [value for value in values if value is not None]
    return max(real_values) if real_values else None


def score_scan(path: Path, targets: dict[str, Any]) -> ScanScore | None:
    rows = load_csv(path / "scan_summary.csv")
    if not rows or "injection_rate_per_s" not in rows[0]:
        return None

    config = load_json(path / "config.json")
    bands = targets.get("derived_bands", {})
    figure2_target = float(bands["figure2_max_density_m3"])
    figure4_e_target = float(bands["figure4_electron_count_near_5e15_injected"])
    figure4_p_target = float(bands["figure4_photon_count_near_5e15_injected"])
    transition_target = float(bands["first_rate_exceeding_1e14_per_s"])
    figure3_e_targets = target_time_series(targets, "electron")
    figure3_p_targets = target_time_series(targets, "photon")

    sorted_rows = sorted(rows, key=lambda row: float(row["injection_rate_per_s"]))
    high_row = nearest_row(sorted_rows, PAPER_RATES[-1])
    includes_low = has_rate(sorted_rows, PAPER_RATES[0])
    includes_high = has_rate(sorted_rows, PAPER_RATES[-1])
    complete = all(has_rate(sorted_rows, rate) for rate in PAPER_RATES)

    high_e = as_float(high_row, "weighted_high_energy_electrons_ge_1MeV") if high_row else None
    high_p = as_float(high_row, "weighted_photons_ge_1keV") if high_row else None
    high_density = as_float(high_row, "max_low_energy_density_m3") if high_row else None
    high_mean_field = as_float(high_row, "mean_acceleration_field_fraction") if high_row else None
    high_below50 = as_float(high_row, "fraction_acceleration_cells_below_50pct_field") if high_row else None
    high_rate_rows = [
        row for row in sorted_rows if float(row["injection_rate_per_s"]) >= 2.94e19
    ]
    high_electron_counts = [
        value
        for value in (
            as_float(row, "weighted_high_energy_electrons_ge_1MeV")
            for row in high_rate_rows
        )
        if value is not None
    ]
    high_photon_counts = [
        value
        for value in (
            as_float(row, "weighted_photons_ge_1keV") for row in high_rate_rows
        )
        if value is not None
    ]
    low_slope = log_slope(
        sorted_rows[:4],
        "injected_physical_electrons",
        "weighted_high_energy_electrons_ge_1MeV",
    )
    high_slope = log_slope(
        sorted_rows[-4:],
        "injected_physical_electrons",
        "weighted_high_energy_electrons_ge_1MeV",
    )
    max_electron_mps = max(
        (
            as_float(row, "active_electron_macro_particles")
            or as_float(row, "macro_high_energy_electrons")
            or 0.0
        )
        for row in sorted_rows
    )
    max_photon_mps = max(
        (
            as_float(row, "active_photon_macro_particles")
            or as_float(row, "macro_photons")
            or 0.0
        )
        for row in sorted_rows
    )

    density_factor = finite_factor(max_density(sorted_rows), figure2_target)
    electron_factor = finite_factor(high_e, figure4_e_target)
    photon_factor = finite_factor(high_p, figure4_p_target)
    field_factor = None
    if high_mean_field is not None:
        field_factor = max(high_mean_field / 0.1, 1.0)
    below50_factor = None
    if high_below50 is not None and high_below50 > 0.0:
        below50_factor = max(0.9 / high_below50, 1.0)

    compared = 0
    e_factors: list[float] = []
    p_factors: list[float] = []
    for row in sorted_rows:
        rate = float(row["injection_rate_per_s"])
        key = rate_key(rate)
        observed_e = as_float(row, "weighted_high_energy_electrons_ge_1MeV")
        observed_p = as_float(row, "weighted_photons_ge_1keV")
        if key in figure3_e_targets and observed_e is not None:
            compared += 1
            factor = finite_factor(observed_e, figure3_e_targets[key])
            if factor is not None:
                e_factors.append(factor)
        if key in figure3_p_targets and observed_p is not None:
            factor = finite_factor(observed_p, figure3_p_targets[key])
            if factor is not None:
                p_factors.append(factor)

    transition = first_rate_exceeding(sorted_rows, 1.0e14)
    transition_decade_error = (
        abs(math.log10(transition / transition_target)) if transition else None
    )
    target_failures: list[str] = []
    checks: list[tuple[str, bool]] = [
        ("figure2_max_density_factor2", factor_pass(density_factor)),
        (
            "figure2_transition_rate_decade",
            transition_decade_error is not None and transition_decade_error <= 1.0,
        ),
        ("figure4_electron_count_factor2", factor_pass(electron_factor)),
        ("figure4_photon_count_factor2", factor_pass(photon_factor)),
        (
            "high_rate_electron_plateau_range",
            bool(high_electron_counts)
            and min(high_electron_counts) >= 1.0e17
            and max(high_electron_counts) <= 1.0e18,
        ),
        (
            "high_rate_photon_plateau_range",
            bool(high_photon_counts)
            and min(high_photon_counts) >= 1.0e17
            and max(high_photon_counts) <= 1.0e18,
        ),
        (
            "figure4_branch_bending",
            math.isfinite(low_slope)
            and math.isfinite(high_slope)
            and 0.7 <= low_slope <= 1.3
            and high_slope < low_slope - 0.25,
        ),
        ("strongest_mean_field_quenched", ratio_pass(high_mean_field, 0.1, "le")),
        (
            "strongest_fraction_below_50pct_field",
            ratio_pass(high_below50, 0.9, "ge"),
        ),
        ("electron_macro_particle_cap", max_electron_mps <= 10_000),
        ("photon_macro_particle_cap", max_photon_mps <= 10_000),
        (
            "figure3_electron_final_endpoint_factor2_all_rates",
            complete and len(e_factors) == len(PAPER_RATES) and factor_pass(max(e_factors) if e_factors else None),
        ),
        (
            "figure3_photon_final_endpoint_factor2_all_rates",
            complete and len(p_factors) == len(PAPER_RATES) and factor_pass(max(p_factors) if p_factors else None),
        ),
    ]
    for name, passed in checks:
        if not passed:
            target_failures.append(name)
    target_gate_pass_count = len(checks) - len(target_failures)
    target_gate_ready = complete and not target_failures
    score = (
        log_factor(density_factor)
        + log_factor(electron_factor)
        + log_factor(photon_factor)
        + 0.25 * log_factor(max(e_factors) if e_factors else None)
        + 0.25 * log_factor(max(p_factors) if p_factors else None)
        + 0.5 * log_factor(field_factor)
        + 0.5 * log_factor(below50_factor)
    )
    if not complete:
        score += 0.5
    independent_species_rng = bool(config.get("independent_species_rng", False))
    if not independent_species_rng:
        score += 10.0

    return ScanScore(
        scan_name=path.name,
        scan_path=workspace_path(path),
        row_count=len(rows),
        compared_figure3_rates=compared,
        complete_nine_rate_scan=complete,
        includes_lowest_rate=includes_low,
        includes_highest_rate=includes_high,
        high_rate_electron_count=high_e,
        high_rate_photon_count=high_p,
        high_rate_max_density_m3=high_density,
        high_rate_mean_field_fraction=high_mean_field,
        high_rate_fraction_below_50pct_field=high_below50,
        figure2_max_density_factor=density_factor,
        figure4_electron_factor=electron_factor,
        figure4_photon_factor=photon_factor,
        figure3_worst_electron_factor=max(e_factors) if e_factors else None,
        figure3_worst_photon_factor=max(p_factors) if p_factors else None,
        high_rate_mean_field_quench_factor=field_factor,
        high_rate_below50_field_factor=below50_factor,
        transition_rate_per_s=transition,
        transition_decade_error=transition_decade_error,
        target_gate_failures=";".join(target_failures),
        target_gate_pass_count=target_gate_pass_count,
        target_gate_check_count=len(checks),
        target_gate_ready=target_gate_ready,
        combined_log_factor_score=score,
        growth_rate_scale=config.get("growth_rate_scale"),
        ionization_source_scale=config.get("ionization_source_scale"),
        conductivity_density_multiplier=config.get("conductivity_density_multiplier"),
        column_conductivity_fraction=config.get("column_conductivity_fraction"),
        photon_yield_per_growth_electron=config.get("photon_yield_per_growth_electron"),
        photon_yield_per_path_length_m=config.get("photon_yield_per_path_length_m"),
        dt_s=config.get("dt_s"),
        max_active_electron_mps=config.get("max_active_electron_mps"),
        max_active_photon_mps=config.get("max_active_photon_mps"),
        independent_species_rng=independent_species_rng,
    )


def write_csv(path: Path, scores: list[ScanScore]) -> None:
    rows = [asdict(score) for score in scores]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def fmt(value: Any) -> str:
    if value is None:
        return "n/a"
    if isinstance(value, float):
        return f"{value:.4g}"
    return str(value)


def write_markdown(path: Path, scores: list[ScanScore]) -> None:
    current_scores = [score for score in scores if score.independent_species_rng]
    legacy_scores = [score for score in scores if not score.independent_species_rng]
    ranking_scores = current_scores if current_scores else scores
    ranking_set_name = "current independent-RNG scans" if current_scores else "all scans"
    all_complete = [score for score in scores if score.complete_nine_rate_scan]
    current_complete = [score for score in current_scores if score.complete_nine_rate_scan]
    legacy_complete = [score for score in legacy_scores if score.complete_nine_rate_scan]
    complete = [score for score in ranking_scores if score.complete_nine_rate_scan]
    sparse = [score for score in ranking_scores if not score.complete_nine_rate_scan]
    best_complete = complete[0] if complete else None
    best_sparse = next(
        (
            score
            for score in sparse
            if score.includes_lowest_rate and score.includes_highest_rate
        ),
        sparse[0] if sparse else None,
    )
    best_complete_figure3 = min(
        complete,
        key=lambda score: max(
            score.figure3_worst_electron_factor or math.inf,
            score.figure3_worst_photon_factor or math.inf,
        ),
        default=None,
    )
    lines = [
        "# Reduced RZ Post-Hoc Comparison Screen",
        "",
        "Generated by `scripts/gourbin_reduced_calibration_screen.py`.",
        "",
        "This screen summarizes existing reduced-model outputs only; it does",
        "not run new simulations, tune final WarpX conditions, or convert the",
        "reduced scaffold into a research-grade paper reproduction.",
        "",
        "## Summary",
        "",
        f"- Scans scored: `{len(scores)}`.",
        f"- Current independent-RNG scans: `{len(current_scores)}`.",
        f"- Legacy shared-RNG scans: `{len(legacy_scores)}`.",
        f"- All complete nine-rate scans: `{len(all_complete)}`.",
        f"- Current independent-RNG complete nine-rate scans: `{len(current_complete)}`.",
        f"- Legacy shared-RNG complete nine-rate scans: `{len(legacy_complete)}`.",
        f"- Ranking set: `{ranking_set_name}` (`{len(ranking_scores)}` scans).",
        f"- Ranking-set complete nine-rate scans: `{len(complete)}`.",
        f"- Ranking-set sparse screens: `{len(sparse)}`.",
    ]
    if best_complete:
        lines.extend(
            [
                f"- Closest complete scan by post-hoc score: `{best_complete.scan_name}` "
                f"(score `{best_complete.combined_log_factor_score:.4g}`).",
                f"  Figure 2 max-density factor `{fmt(best_complete.figure2_max_density_factor)}`, "
                f"transition decade error `{fmt(best_complete.transition_decade_error)}`, "
                f"Figure 4 electron factor `{fmt(best_complete.figure4_electron_factor)}`, "
                f"Figure 4 photon factor `{fmt(best_complete.figure4_photon_factor)}`.",
                f"  Target-gate checks passing: "
                f"`{best_complete.target_gate_pass_count}/{best_complete.target_gate_check_count}`.",
            ]
        )
    if best_complete_figure3:
        worst_figure3 = max(
            best_complete_figure3.figure3_worst_electron_factor or math.inf,
            best_complete_figure3.figure3_worst_photon_factor or math.inf,
        )
        lines.extend(
            [
                f"- Closest complete Figure 3 endpoint candidate: "
                f"`{best_complete_figure3.scan_name}` "
                f"(worst Figure 3 factor `{fmt(worst_figure3)}`).",
                f"  Figure 2 max-density factor "
                f"`{fmt(best_complete_figure3.figure2_max_density_factor)}`, "
                f"Figure 4 electron factor "
                f"`{fmt(best_complete_figure3.figure4_electron_factor)}`, "
                f"Figure 4 photon factor "
                f"`{fmt(best_complete_figure3.figure4_photon_factor)}`.",
                f"  Target-gate checks passing: "
                f"`{best_complete_figure3.target_gate_pass_count}/{best_complete_figure3.target_gate_check_count}`.",
            ]
        )
    if best_sparse:
        lines.extend(
            [
                f"- Closest sparse high-rate screen: `{best_sparse.scan_name}` "
                f"(score `{best_sparse.combined_log_factor_score:.4g}`).",
                f"  Figure 2 max-density factor `{fmt(best_sparse.figure2_max_density_factor)}`, "
                f"transition decade error `{fmt(best_sparse.transition_decade_error)}`, "
                f"Figure 4 electron factor `{fmt(best_sparse.figure4_electron_factor)}`, "
                f"Figure 4 photon factor `{fmt(best_sparse.figure4_photon_factor)}`, "
                f"high-rate mean field `{fmt(best_sparse.high_rate_mean_field_fraction)}`.",
            ]
        )

    lines.extend(
        [
            "",
            "## Closest Existing Scans",
            "",
            "| Rank | Scan | Rows | Complete | Gate | Score | F2 density factor | Transition decades | F4 e factor | F4 photon factor | F3 e worst | F3 photon worst | Mean field high-rate | Below 50% field |",
            "| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
        ]
    )
    for index, score in enumerate(ranking_scores[:12], start=1):
        lines.append(
            f"| {index} | `{score.scan_name}` | {score.row_count} | "
            f"{'yes' if score.complete_nine_rate_scan else 'no'} | "
            f"{score.target_gate_pass_count}/{score.target_gate_check_count} | "
            f"{score.combined_log_factor_score:.4g} | "
            f"{fmt(score.figure2_max_density_factor)} | "
            f"{fmt(score.transition_decade_error)} | "
            f"{fmt(score.figure4_electron_factor)} | "
            f"{fmt(score.figure4_photon_factor)} | "
            f"{fmt(score.figure3_worst_electron_factor)} | "
            f"{fmt(score.figure3_worst_photon_factor)} | "
            f"{fmt(score.high_rate_mean_field_fraction)} | "
            f"{fmt(score.high_rate_fraction_below_50pct_field)} |"
        )

    lines.extend(
        [
            "",
            "## Interpretation",
            "",
            "The sparse parameter screens are useful for high-rate sensitivity comparison but",
            "cannot support all-rates Figure 3 claims or validated paper-scan",
            "claims. A complete candidate still needs all nine injection rates,",
            "per-rate time series, field/density outputs, and convergence checks",
            "before it can replace the current baseline/sensitivity evidence in",
            "the acceptance audit.",
            "",
            "The transition-rate error and target-gate checks are reported as",
            "diagnostics, not as optimization penalties. This screen is for",
            "independent comparison of existing reduced-model outputs; it should",
            "not be used to tune WarpX conditions into agreement with Gourbin.",
            "",
        ]
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    args = parse_args()
    targets = load_json(args.target_json)
    scores: list[ScanScore] = []
    for summary in args.results_dir.glob("reduced_rz*/scan_summary.csv"):
        score = score_scan(summary.parent, targets)
        if score:
            scores.append(score)
    scores.sort(key=lambda score: score.combined_log_factor_score)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    write_csv(args.output_dir / "reduced_scan_scores.csv", scores)
    (args.output_dir / "reduced_scan_scores.json").write_text(
        json.dumps({"scores": [asdict(score) for score in scores]}, indent=2) + "\n",
        encoding="utf-8",
    )
    write_markdown(args.output_dir / "reduced_calibration_screen.md", scores)
    print(
        "Wrote reduced post-hoc comparison screen; "
        f"scans={len(scores)} "
        f"complete={sum(score.complete_nine_rate_scan for score in scores)} "
        f"ranking={sum(score.independent_species_rng for score in scores) or len(scores)}"
    )


if __name__ == "__main__":
    main()
