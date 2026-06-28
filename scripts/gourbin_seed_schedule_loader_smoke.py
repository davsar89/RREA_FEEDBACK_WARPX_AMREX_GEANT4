"""Stream and validate Gourbin weighted seed schedules.

This is a source-loader smoke test for the final WarpX-coupled/research solver
path. It reads the deterministic seed CSV files one row at a time, validates
their macro-particle semantics, and writes compact injected-count diagnostics.
It is intentionally not a particle transport simulation.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_SEED_MANIFEST = (
    ROOT / "cases" / "gourbin_2024" / "seed_schedules" / "seed_schedule_manifest.json"
)
DEFAULT_OUTPUT_DIR = ROOT / "results" / "gourbin_2024" / "seed_schedule_loader_smoke"
ELECTRON_REST_ENERGY_EV = 510_998.95


def load_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def workspace_path(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(ROOT))
    except (OSError, ValueError):
        return str(path)


def resolve_workspace_path(path: str) -> Path:
    item = Path(path)
    return item if item.is_absolute() else ROOT / item


def rel_error(observed: float, expected: float) -> float:
    if expected == 0.0:
        return 0.0 if observed == 0.0 else math.inf
    return (observed - expected) / expected


def expected_uz_from_kinetic_ev(kinetic_ev: float) -> float:
    gamma = 1.0 + kinetic_ev / ELECTRON_REST_ENERGY_EV
    return math.sqrt(max(gamma * gamma - 1.0, 0.0))


def parse_float(row: dict[str, str], key: str, errors: list[str]) -> float:
    try:
        return float(row[key])
    except (KeyError, ValueError):
        errors.append(f"could not parse float column {key!r}")
        return math.nan


def parse_int(row: dict[str, str], key: str, errors: list[str]) -> int:
    try:
        return int(row[key])
    except (KeyError, ValueError):
        errors.append(f"could not parse integer column {key!r}")
        return -1


def stream_case(
    case: dict[str, Any],
    bin_count: int,
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    case_id = str(case["case_id"])
    path = resolve_workspace_path(str(case["schedule_path"]))
    expected_rows = int(case["seed_macro_particles"])
    final_time_s = float(case["final_time_s"])
    rate = float(case["injection_rate_per_s"])
    expected_weight = float(case["seed_macro_particle_weight"])
    expected_physical = float(case["expected_physical_electrons"])
    expected_energy_ev = float(case["seed_energy_eV"])
    source_radius_limit_m = float(case["source_radius_limit_m"])
    expected_uz = expected_uz_from_kinetic_ev(expected_energy_ev)

    bins = [
        {
            "macro_particles": 0,
            "weighted_physical_electrons": 0.0,
        }
        for _ in range(bin_count)
    ]
    errors: list[str] = []
    row_count = 0
    total_weighted = 0.0
    previous_time = -math.inf
    max_source_radius_m = 0.0
    max_r_m = 0.0
    max_z_m = 0.0
    max_xy_r_error_m = 0.0
    max_radius_error_m = 0.0
    min_time_s = math.inf
    max_time_s = -math.inf
    weight_values: set[float] = set()
    species_ids: set[int] = set()
    generation_ids: set[int] = set()
    source_regions: set[str] = set()
    direction_models: set[str] = set()

    if not path.exists():
        errors.append("schedule file is missing")
    else:
        with path.open("r", newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            for row in reader:
                row_errors: list[str] = []
                macro_index = parse_int(row, "macro_index", row_errors)
                time_s = parse_float(row, "time_s", row_errors)
                x_m = parse_float(row, "x_m", row_errors)
                y_m = parse_float(row, "y_m", row_errors)
                r_m = parse_float(row, "r_m", row_errors)
                z_m = parse_float(row, "z_m", row_errors)
                source_radius_m = parse_float(row, "source_radius_m", row_errors)
                energy_ev = parse_float(row, "kinetic_energy_eV", row_errors)
                ux = parse_float(row, "ux", row_errors)
                uy = parse_float(row, "uy", row_errors)
                uz = parse_float(row, "uz", row_errors)
                weight = parse_float(row, "weight_real_electrons", row_errors)
                represented = parse_float(row, "represented_real_electrons", row_errors)
                species_id = parse_int(row, "species_id", row_errors)
                generation_id = parse_int(row, "generation_id", row_errors)

                row_count += 1
                if row_errors:
                    errors.extend(row_errors[:3])
                    continue
                if macro_index != row_count - 1:
                    errors.append(
                        f"macro_index discontinuity at row {row_count}: {macro_index}"
                    )
                if time_s < previous_time:
                    errors.append(f"time is not monotonic at row {row_count}")
                previous_time = time_s
                if time_s < 0.0 or time_s > final_time_s:
                    errors.append(f"time outside [0,t_end] at row {row_count}")
                if row.get("case_id") != case_id:
                    errors.append(f"case_id mismatch at row {row_count}")
                if not math.isclose(weight, expected_weight, rel_tol=1.0e-12):
                    errors.append(f"weight mismatch at row {row_count}")
                if not math.isclose(represented, weight, rel_tol=1.0e-12):
                    errors.append(f"represented count mismatch at row {row_count}")
                if not math.isclose(energy_ev, expected_energy_ev, rel_tol=5.0e-12):
                    errors.append(f"seed energy mismatch at row {row_count}")
                if not (
                    math.isclose(ux, 0.0, abs_tol=1.0e-15)
                    and math.isclose(uy, 0.0, abs_tol=1.0e-15)
                    and math.isclose(uz, expected_uz, rel_tol=1.0e-12)
                ):
                    errors.append(f"direction/momentum mismatch at row {row_count}")
                if source_radius_m > source_radius_limit_m + 1.0e-10 or z_m < -1.0e-12:
                    errors.append(f"source position outside hemisphere at row {row_count}")

                xy_r_error = abs(math.hypot(x_m, y_m) - r_m)
                radius_error = abs(math.hypot(r_m, z_m) - source_radius_m)
                max_xy_r_error_m = max(max_xy_r_error_m, xy_r_error)
                max_radius_error_m = max(max_radius_error_m, radius_error)
                max_source_radius_m = max(max_source_radius_m, source_radius_m)
                max_r_m = max(max_r_m, r_m)
                max_z_m = max(max_z_m, z_m)
                min_time_s = min(min_time_s, time_s)
                max_time_s = max(max_time_s, time_s)
                weight_values.add(weight)
                species_ids.add(species_id)
                generation_ids.add(generation_id)
                source_regions.add(row.get("source_region", ""))
                direction_models.add(row.get("direction_model", ""))

                bin_index = min(int((time_s / final_time_s) * bin_count), bin_count - 1)
                bins[bin_index]["macro_particles"] += 1
                bins[bin_index]["weighted_physical_electrons"] += weight
                total_weighted += weight

    if row_count != expected_rows:
        errors.append(f"row count {row_count} does not match expected {expected_rows}")
    if len(weight_values) != 1:
        errors.append("schedule contains more than one seed weight")
    if species_ids != {1}:
        errors.append(f"unexpected species ids: {sorted(species_ids)}")
    if generation_ids != {0}:
        errors.append(f"unexpected generation ids: {sorted(generation_ids)}")
    if source_regions != {"lower_origin_hemisphere"}:
        errors.append(f"unexpected source regions: {sorted(source_regions)}")
    if direction_models != {"field_aligned_positive_z"}:
        errors.append(f"unexpected direction models: {sorted(direction_models)}")
    if max_xy_r_error_m > 1.0e-10 or max_radius_error_m > 1.0e-10:
        errors.append("stored source geometry columns are inconsistent")

    final_relative_error = rel_error(total_weighted, expected_physical)
    if abs(final_relative_error) > 1.0e-12:
        errors.append("final represented physical count is outside tolerance")

    timeseries_rows: list[dict[str, Any]] = []
    max_interval_abs_rel_error = 0.0
    max_cumulative_abs_rel_error = 0.0
    cumulative = 0.0
    for bin_index, item in enumerate(bins):
        start_s = bin_index * final_time_s / bin_count
        end_s = (bin_index + 1) * final_time_s / bin_count
        expected_interval = rate * (end_s - start_s)
        observed_interval = float(item["weighted_physical_electrons"])
        interval_relative_error = rel_error(observed_interval, expected_interval)
        cumulative += observed_interval
        expected_cumulative = rate * end_s
        cumulative_relative_error = rel_error(cumulative, expected_cumulative)
        max_interval_abs_rel_error = max(
            max_interval_abs_rel_error, abs(interval_relative_error)
        )
        max_cumulative_abs_rel_error = max(
            max_cumulative_abs_rel_error, abs(cumulative_relative_error)
        )
        timeseries_rows.append(
            {
                "case_id": case_id,
                "injection_rate_per_s": rate,
                "bin_index": bin_index,
                "time_start_s": start_s,
                "time_end_s": end_s,
                "macro_particles_injected": item["macro_particles"],
                "weighted_physical_electrons_injected": observed_interval,
                "expected_physical_electrons_injected": expected_interval,
                "interval_relative_error": interval_relative_error,
                "cumulative_weighted_physical_electrons": cumulative,
                "expected_cumulative_physical_electrons": expected_cumulative,
                "cumulative_relative_error": cumulative_relative_error,
            }
        )

    if max_interval_abs_rel_error > 1.0e-12:
        errors.append("per-bin represented physical counts are outside tolerance")
    if max_cumulative_abs_rel_error > 1.0e-12:
        errors.append("cumulative represented physical counts are outside tolerance")

    summary = {
        "case_id": case_id,
        "schedule_path": workspace_path(path),
        "row_count": row_count,
        "expected_rows": expected_rows,
        "row_count_ok": row_count == expected_rows,
        "injection_rate_per_s": rate,
        "final_time_s": final_time_s,
        "seed_macro_particle_weight": expected_weight,
        "expected_physical_electrons": expected_physical,
        "streamed_physical_electrons": total_weighted,
        "final_relative_error": final_relative_error,
        "max_interval_abs_relative_error": max_interval_abs_rel_error,
        "max_cumulative_abs_relative_error": max_cumulative_abs_rel_error,
        "min_time_s": min_time_s if math.isfinite(min_time_s) else None,
        "max_time_s": max_time_s if math.isfinite(max_time_s) else None,
        "max_sampled_source_radius_m": max_source_radius_m,
        "max_sampled_r_m": max_r_m,
        "max_sampled_z_m": max_z_m,
        "source_radius_limit_m": source_radius_limit_m,
        "max_xy_r_error_m": max_xy_r_error_m,
        "max_radius_error_m": max_radius_error_m,
        "unique_weight_count": len(weight_values),
        "species_ids": sorted(species_ids),
        "generation_ids": sorted(generation_ids),
        "source_regions": sorted(source_regions),
        "direction_models": sorted(direction_models),
        "rows_buffered_at_once": 1,
        "event_rows_are_macro_particles": True,
        "single_real_electron_records_used": False,
        "error_count": len(errors),
        "errors": errors[:20],
        "passed": not errors,
    }
    return summary, timeseries_rows


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    summary = payload["summary"]
    lines = [
        "# Gourbin Seed Schedule Loader Smoke",
        "",
        "Generated by `scripts/gourbin_seed_schedule_loader_smoke.py`.",
        "",
        "This is a streaming source-loader check. It validates that the fixed",
        "weighted seed schedules can be consumed as macro-particle events while",
        "preserving injected physical counts, without expanding rows into single",
        "real-electron records.",
        "",
        "## Summary",
        "",
        f"- Cases checked: `{summary['case_count']}`.",
        f"- Total rows streamed: `{summary['total_rows_streamed']}`.",
        f"- All cases passed: `{summary['all_cases_passed']}`.",
        f"- Max final relative error: `{summary['max_final_abs_relative_error']:.6g}`.",
        f"- Max per-bin relative error: `{summary['max_interval_abs_relative_error']:.6g}`.",
        f"- Rows buffered at once: `{summary['max_rows_buffered_at_once']}`.",
        "",
        "## Per Case",
        "",
        "| Case | Rows | Weight | Final rel. err. | Bin rel. err. | Passed |",
        "| --- | ---: | ---: | ---: | ---: | --- |",
    ]
    for case in payload["cases"]:
        lines.append(
            f"| `{case['case_id']}` | {case['row_count']} | "
            f"{case['seed_macro_particle_weight']:.6g} | "
            f"{case['final_relative_error']:.3g} | "
            f"{case['max_interval_abs_relative_error']:.3g} | "
            f"`{case['passed']}` |"
        )
    lines.append("")
    path.write_text("\n".join(lines), encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed-manifest", type=Path, default=DEFAULT_SEED_MANIFEST)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--bin-count", type=int, default=100)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if args.bin_count <= 0:
        raise SystemExit("--bin-count must be positive")
    manifest = load_json(args.seed_manifest)
    case_summaries: list[dict[str, Any]] = []
    all_timeseries: list[dict[str, Any]] = []
    for case in manifest.get("cases", []):
        summary, timeseries = stream_case(case, args.bin_count)
        case_summaries.append(summary)
        all_timeseries.extend(timeseries)

    total_rows = sum(int(case["row_count"]) for case in case_summaries)
    max_final_error = max(
        (abs(float(case["final_relative_error"])) for case in case_summaries),
        default=math.inf,
    )
    max_interval_error = max(
        (
            abs(float(case["max_interval_abs_relative_error"]))
            for case in case_summaries
        ),
        default=math.inf,
    )
    max_cumulative_error = max(
        (
            abs(float(case["max_cumulative_abs_relative_error"]))
            for case in case_summaries
        ),
        default=math.inf,
    )
    payload = {
        "description": "Streaming source-loader smoke for fixed weighted Gourbin seed schedules.",
        "generated_by": "scripts/gourbin_seed_schedule_loader_smoke.py",
        "seed_manifest_path": workspace_path(args.seed_manifest),
        "injected_count_timeseries_path": workspace_path(
            args.output_dir / "seed_schedule_injected_count_timeseries.csv"
        ),
        "summary": {
            "case_count": len(case_summaries),
            "total_rows_streamed": total_rows,
            "bin_count": args.bin_count,
            "all_cases_passed": all(case["passed"] for case in case_summaries),
            "max_final_abs_relative_error": max_final_error,
            "max_interval_abs_relative_error": max_interval_error,
            "max_cumulative_abs_relative_error": max_cumulative_error,
            "max_rows_buffered_at_once": max(
                (int(case["rows_buffered_at_once"]) for case in case_summaries),
                default=0,
            ),
            "single_real_electron_records_used": False,
            "event_rows_are_macro_particles": True,
        },
        "cases": case_summaries,
    }

    args.output_dir.mkdir(parents=True, exist_ok=True)
    (args.output_dir / "seed_schedule_loader_smoke_summary.json").write_text(
        json.dumps(payload, indent=2) + "\n",
        encoding="utf-8",
    )
    write_csv(args.output_dir / "seed_schedule_loader_smoke_summary.csv", case_summaries)
    write_csv(
        args.output_dir / "seed_schedule_injected_count_timeseries.csv",
        all_timeseries,
    )
    write_markdown(args.output_dir / "README.md", payload)
    print(
        f"Wrote seed schedule loader smoke for {len(case_summaries)} cases; "
        f"rows={total_rows} all_passed={payload['summary']['all_cases_passed']}"
    )
    if not payload["summary"]["all_cases_passed"]:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
