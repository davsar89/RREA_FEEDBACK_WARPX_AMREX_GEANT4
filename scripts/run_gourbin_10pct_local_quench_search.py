#!/usr/bin/env python3
"""Search for the first 10% local Gourbin field reduction on OLIVIA.

The primary search is a controlled, validated cloud-current closure threshold:
find the smallest prescribed low-energy density in the active channel that
drives a named local field metric to E/E0 <= target.  Optionally, also run the
full v3 strongest-rate schedule with scaled weights to see whether native
transport reaches the same local threshold.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import shutil
import subprocess
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_LOCAL_INPUT = ROOT / "cases/gourbin_2024/amrex_smoke/gourbin_local_quench/inputs"
DEFAULT_EMPTY_SCHEDULE = (
    ROOT / "cases/gourbin_2024/amrex_smoke/gourbin_local_quench/empty_seed_schedule.csv"
)
DEFAULT_V3_INPUT = ROOT / "cases/gourbin_2024/amrex_final_templates_v3_photon_feedback/rate_2.94e21/inputs"
DEFAULT_V3_SCHEDULE = ROOT / "cases/gourbin_2024/seed_schedules/rate_2.94e21_seed_schedule.csv"
DEFAULT_V3_MANIFEST = (
    ROOT
    / "gourbin_rrea_mc_pic_v3_photon_feedback_table_set/manifest.rrea_mc_pic_v3_photon_feedback.json"
)
DEFAULT_OUTPUT = ROOT / "runs_gourbin_2024/local_10pct_quench_search"
QE_C = 1.602176634e-19
EPS0 = 8.8541878128e-12
ELECTRON_MOBILITY_M2_V_S = 0.1
BASE_STRONGEST_RATE_PER_S = 2.94e21

DEFAULT_METRICS = [
    "cloud_abs_e_fraction",
    "field_fraction_mean_0_400m_r42m",
    "field_fraction_sigma_weighted_0_400m_r42m",
    "field_fraction_ne_low_weighted_0_400m_r42m",
    "field_fraction_mean_0_400m_r100m",
    "field_fraction_sigma_weighted_0_400m_r100m",
    "field_fraction_ne_low_weighted_0_400m_r100m",
]


def workspace_path(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(ROOT)).replace("\\", "/")
    except (OSError, ValueError):
        return str(path)


def launcher_prefix(kind: str, ranks: int, cpus_per_rank: int) -> list[str]:
    if kind == "none":
        if ranks != 1:
            raise SystemExit("--launcher=none only supports one rank")
        return []
    if kind == "srun":
        prefix = ["srun", "--kill-on-bad-exit=1", "-n", str(ranks)]
        if cpus_per_rank > 0:
            prefix.extend(["-c", str(cpus_per_rank)])
        return prefix
    if kind == "mpiexec":
        return ["mpiexec", "-n", str(ranks)]
    raise SystemExit(f"unknown launcher: {kind}")


def read_reduced(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        raise SystemExit(f"missing reduced diagnostics: {path}")
    rows = list(csv.DictReader(path.open(newline="", encoding="utf-8")))
    if not rows:
        raise SystemExit(f"empty reduced diagnostics: {path}")
    return rows


def as_float(row: dict[str, str], key: str, default: float = math.nan) -> float:
    text = row.get(key, "")
    if text is None or text == "":
        return default
    try:
        return float(text)
    except ValueError as exc:
        raise SystemExit(f"invalid numeric diagnostic {key}={text!r}") from exc


def clean_dir(path: Path) -> None:
    if path.exists():
        shutil.rmtree(path)
    path.mkdir(parents=True)


def run_command(command: list[str], run_dir: Path, cpus_per_rank: int) -> None:
    env = os.environ.copy()
    if cpus_per_rank > 0:
        env["OMP_NUM_THREADS"] = str(cpus_per_rank)
    with (run_dir / "stdout.txt").open("w", encoding="utf-8") as stdout, (
        run_dir / "stderr.txt"
    ).open("w", encoding="utf-8") as stderr:
        result = subprocess.run(
            command,
            cwd=ROOT,
            env=env,
            text=True,
            stdout=stdout,
            stderr=stderr,
            check=False,
        )
    (run_dir / "command.json").write_text(
        json.dumps(command, indent=2) + "\n",
        encoding="utf-8",
    )
    if result.returncode != 0:
        raise SystemExit(f"WarpX failed with exit {result.returncode}; see {run_dir}")
    stdout_text = (run_dir / "stdout.txt").read_text(encoding="utf-8", errors="replace")
    for token in [
        "Gourbin RREA coupling initialized: implicit conductivity Poisson",
        "Gourbin RREA replacing WarpX electrostatic Poisson",
    ]:
        if token not in stdout_text:
            raise SystemExit(f"missing log token {token!r}; see {run_dir / 'stdout.txt'}")


def metric_crossing(
    rows: list[dict[str, str]],
    metric: str,
    target: float,
) -> dict[str, Any]:
    if metric not in rows[-1]:
        return {
            "metric": metric,
            "available": False,
            "crossed": False,
            "target": target,
        }
    for row in rows:
        value = as_float(row, metric)
        if math.isfinite(value) and value <= target:
            return {
                "metric": metric,
                "available": True,
                "crossed": True,
                "target": target,
                "step": int(as_float(row, "step", -1.0)),
                "time_s": as_float(row, "time_s"),
                "value": value,
                "row": row,
            }
    final = rows[-1]
    return {
        "metric": metric,
        "available": True,
        "crossed": False,
        "target": target,
        "final_step": int(as_float(final, "step", -1.0)),
        "final_time_s": as_float(final, "time_s"),
        "final_value": as_float(final, metric),
        "row": final,
    }


def summarize_metrics(
    rows: list[dict[str, str]],
    metrics: list[str],
    target: float,
) -> dict[str, Any]:
    crossings = {metric: metric_crossing(rows, metric, target) for metric in metrics}
    selected = None
    for metric in metrics:
        info = crossings[metric]
        if info.get("available") and info.get("crossed"):
            selected = info
            break
    if selected is None:
        for metric in metrics:
            info = crossings[metric]
            if info.get("available"):
                selected = info
                break
    return {
        "selected": selected or {"available": False, "crossed": False},
        "crossings": crossings,
    }


def expected_backward_euler_fraction(ne_low_m3: float, steps: int, dt_s: float) -> float:
    sigma = QE_C * ELECTRON_MOBILITY_M2_V_S * ne_low_m3
    return (1.0 / (1.0 + sigma * dt_s / EPS0)) ** steps


def channel_volume(radius_m: float, z_min_m: float, z_max_m: float) -> float:
    return math.pi * radius_m * radius_m * (z_max_m - z_min_m)


def run_uniform_density(
    *,
    density: float,
    warpx_exe: Path,
    input_path: Path,
    schedule: Path,
    output_dir: Path,
    launcher: str,
    ranks: int,
    cpus_per_rank: int,
    max_step: int,
    dt_s: float,
    target: float,
    metrics: list[str],
    radius_m: float,
    z_min_m: float,
    z_max_m: float,
) -> dict[str, Any]:
    run_dir = output_dir / f"uniform_ne_{density:.8e}".replace("+", "")
    clean_dir(run_dir)
    gourbin_output = run_dir / "gourbin_output"
    command = [
        *launcher_prefix(launcher, ranks, cpus_per_rank),
        str(warpx_exe),
        str(input_path),
        f"max_step={max_step}",
        f"warpx.const_dt={dt_s:.17g}",
        f"stop_time={max_step * dt_s:.17g}",
        f"gourbin.debug_uniform_ne_low_m3={density:.17g}",
        f"gourbin.debug_uniform_ne_radius_m={radius_m:.17g}",
        f"gourbin.debug_uniform_ne_z_min_m={z_min_m:.17g}",
        f"gourbin.debug_uniform_ne_z_max_m={z_max_m:.17g}",
        f"gourbin.cloud_current_radius_m={radius_m:.17g}",
        f"gourbin.cloud_current_z_min_m={z_min_m:.17g}",
        f"gourbin.cloud_current_z_max_m={z_max_m:.17g}",
        f"gourbin.seed_schedule_path={schedule}",
        f"rrea_electrons.source_schedule_file={schedule}",
        f"gourbin.output_dir={gourbin_output}",
    ]
    run_command(command, run_dir, cpus_per_rank)
    rows = read_reduced(gourbin_output / "gourbin_reduced.csv")
    metric_summary = summarize_metrics(rows, metrics, target)
    final = rows[-1]
    sigma = QE_C * ELECTRON_MOBILITY_M2_V_S * density
    tau_m = EPS0 / sigma if sigma > 0.0 else math.inf
    volume = channel_volume(radius_m, z_min_m, z_max_m)
    return {
        "mode": "uniform_density_cloud_closure",
        "density_m3": density,
        "total_low_energy_electrons": density * volume,
        "channel_volume_m3": volume,
        "sigma_s_per_m": sigma,
        "tau_m_s": tau_m,
        "expected_final_cloud_abs_e_fraction": expected_backward_euler_fraction(
            density,
            max_step,
            dt_s,
        ),
        "run_dir": workspace_path(run_dir),
        "gourbin_output": workspace_path(gourbin_output),
        "metric_summary": metric_summary,
        "final_row": final,
    }


def search_uniform_density(args: argparse.Namespace, metrics: list[str]) -> dict[str, Any]:
    density_dir = args.output_dir / "uniform_density_search"
    density_dir.mkdir(parents=True, exist_ok=True)
    cache: dict[float, dict[str, Any]] = {}

    def run(density: float) -> dict[str, Any]:
        key = float(f"{density:.8e}")
        if key not in cache:
            cache[key] = run_uniform_density(
                density=density,
                warpx_exe=args.warpx_exe,
                input_path=args.local_input,
                schedule=args.empty_schedule,
                output_dir=density_dir,
                launcher=args.launcher,
                ranks=args.ranks,
                cpus_per_rank=args.cpus_per_rank,
                max_step=args.max_step,
                dt_s=args.dt_s,
                target=args.target,
                metrics=metrics,
                radius_m=args.channel_radius_m,
                z_min_m=args.channel_z_min_m,
                z_max_m=args.channel_z_max_m,
            )
        return cache[key]

    low = args.density_low_m3
    high = args.density_high_m3
    low_result = run(low)
    if low_result["metric_summary"]["selected"].get("crossed"):
        raise SystemExit(f"density_low_m3={low:.6e} already crosses the target")
    high_result = run(high)
    expansions = 0
    while not high_result["metric_summary"]["selected"].get("crossed"):
        expansions += 1
        if expansions > 20:
            raise SystemExit("could not bracket uniform density threshold")
        high *= 2.0
        high_result = run(high)

    for _ in range(args.density_bisect_iterations):
        mid = math.sqrt(low * high)
        mid_result = run(mid)
        if mid_result["metric_summary"]["selected"].get("crossed"):
            high = mid
            high_result = mid_result
        else:
            low = mid
            low_result = mid_result

    rows_path = args.output_dir / "uniform_density_search_runs.csv"
    with rows_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "density_m3",
                "total_low_energy_electrons",
                "metric",
                "crossed",
                "time_s",
                "value",
                "final_value",
                "run_dir",
            ],
        )
        writer.writeheader()
        for result in sorted(cache.values(), key=lambda item: item["density_m3"]):
            selected = result["metric_summary"]["selected"]
            writer.writerow(
                {
                    "density_m3": result["density_m3"],
                    "total_low_energy_electrons": result["total_low_energy_electrons"],
                    "metric": selected.get("metric", ""),
                    "crossed": int(bool(selected.get("crossed"))),
                    "time_s": selected.get("time_s", ""),
                    "value": selected.get("value", ""),
                    "final_value": selected.get("final_value", ""),
                    "run_dir": result["run_dir"],
                }
            )

    return {
        "status": "bracketed",
        "target": args.target,
        "metric_priority": metrics,
        "lower_non_crossing": low_result,
        "upper_crossing": high_result,
        "threshold_density_m3": high_result["density_m3"],
        "threshold_total_low_energy_electrons": high_result["total_low_energy_electrons"],
        "runs_csv": workspace_path(rows_path),
    }


def scaled_schedule_path(source: Path, dest: Path, multiplier: float) -> float:
    total_weight = 0.0
    with source.open(newline="", encoding="utf-8") as src:
        reader = csv.DictReader(src)
        if reader.fieldnames is None:
            raise SystemExit(f"missing schedule header: {source}")
        rows = []
        for row in reader:
            for column in ["weight_real_electrons", "represented_real_electrons"]:
                if column in row and row[column] not in (None, ""):
                    value = float(row[column]) * multiplier
                    row[column] = f"{value:.17e}"
                    if column == "weight_real_electrons":
                        total_weight += value
            rows.append(row)
    with dest.open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=reader.fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    return total_weight


def run_rate_multiplier(
    *,
    multiplier: float,
    args: argparse.Namespace,
    metrics: list[str],
) -> dict[str, Any]:
    run_dir = args.output_dir / "rate_multiplier_search" / f"m_{multiplier:.8e}".replace("+", "")
    clean_dir(run_dir)
    schedule = run_dir / "rate_2.94e21_scaled_seed_schedule.csv"
    total_weight = scaled_schedule_path(args.v3_schedule, schedule, multiplier)
    command = [
        *launcher_prefix(args.launcher, args.ranks, args.cpus_per_rank),
        str(args.warpx_exe),
        str(args.v3_input),
        f"max_step={args.rate_max_step}",
        f"stop_time={args.rate_stop_time_s:.17g}",
        f"gourbin.diag_interval={args.rate_diag_interval}",
        "gourbin.cloud_current_closure=1",
        f"gourbin.cloud_current_radius_m={args.channel_radius_m:.17g}",
        f"gourbin.cloud_current_z_min_m={args.channel_z_min_m:.17g}",
        f"gourbin.cloud_current_z_max_m={args.channel_z_max_m:.17g}",
        "gourbin.cloud_charging_current_density_A_m2=0.0",
        f"gourbin.seed_schedule_path={schedule}",
        f"rrea_electrons.source_schedule_file={schedule}",
        f"gourbin.interaction_table_manifest={args.v3_manifest}",
        f"gourbin.output_dir={run_dir}",
    ]
    run_command(command, run_dir, args.cpus_per_rank)
    rows = read_reduced(run_dir / "gourbin_reduced.csv")
    metric_summary = summarize_metrics(rows, metrics, args.target)
    return {
        "mode": "scaled_strongest_rate_v3_transport",
        "multiplier": multiplier,
        "effective_injection_rate_per_s": BASE_STRONGEST_RATE_PER_S * multiplier,
        "schedule_total_injected_physical_electrons": total_weight,
        "schedule_path": workspace_path(schedule),
        "run_dir": workspace_path(run_dir),
        "metric_summary": metric_summary,
        "final_row": rows[-1],
    }


def search_rate_multiplier(args: argparse.Namespace, metrics: list[str]) -> dict[str, Any]:
    (args.output_dir / "rate_multiplier_search").mkdir(parents=True, exist_ok=True)
    cache: dict[float, dict[str, Any]] = {}

    def run(multiplier: float) -> dict[str, Any]:
        key = float(f"{multiplier:.8e}")
        if key not in cache:
            cache[key] = run_rate_multiplier(multiplier=multiplier, args=args, metrics=metrics)
        return cache[key]

    multipliers = sorted(set(args.rate_multipliers))
    bracket_low: dict[str, Any] | None = None
    bracket_high: dict[str, Any] | None = None
    for multiplier in multipliers:
        result = run(multiplier)
        if result["metric_summary"]["selected"].get("crossed"):
            bracket_high = result
            break
        bracket_low = result

    if bracket_high is not None and bracket_low is not None:
        low = bracket_low["multiplier"]
        high = bracket_high["multiplier"]
        for _ in range(args.rate_bisect_iterations):
            mid = math.sqrt(low * high)
            result = run(mid)
            if result["metric_summary"]["selected"].get("crossed"):
                high = mid
                bracket_high = result
            else:
                low = mid
                bracket_low = result
        status = "bracketed"
    elif bracket_high is not None:
        status = "crossed_at_lowest_multiplier"
    else:
        status = "not_crossed_within_requested_multipliers"

    rows_path = args.output_dir / "rate_multiplier_search_runs.csv"
    with rows_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "multiplier",
                "effective_injection_rate_per_s",
                "schedule_total_injected_physical_electrons",
                "metric",
                "crossed",
                "time_s",
                "value",
                "final_value",
                "run_dir",
            ],
        )
        writer.writeheader()
        for result in sorted(cache.values(), key=lambda item: item["multiplier"]):
            selected = result["metric_summary"]["selected"]
            writer.writerow(
                {
                    "multiplier": result["multiplier"],
                    "effective_injection_rate_per_s": result["effective_injection_rate_per_s"],
                    "schedule_total_injected_physical_electrons": result[
                        "schedule_total_injected_physical_electrons"
                    ],
                    "metric": selected.get("metric", ""),
                    "crossed": int(bool(selected.get("crossed"))),
                    "time_s": selected.get("time_s", ""),
                    "value": selected.get("value", ""),
                    "final_value": selected.get("final_value", ""),
                    "run_dir": result["run_dir"],
                }
            )

    return {
        "status": status,
        "target": args.target,
        "metric_priority": metrics,
        "lower_non_crossing": bracket_low,
        "upper_crossing": bracket_high,
        "threshold_multiplier": None if bracket_high is None else bracket_high["multiplier"],
        "threshold_effective_injection_rate_per_s": None
        if bracket_high is None
        else bracket_high["effective_injection_rate_per_s"],
        "runs_csv": workspace_path(rows_path),
    }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--warpx-exe", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--launcher", choices=["none", "srun", "mpiexec"], default="none")
    parser.add_argument("--ranks", type=int, default=1)
    parser.add_argument("--cpus-per-rank", type=int, default=1)
    parser.add_argument("--target", type=float, default=0.9)
    parser.add_argument("--metric", action="append", dest="metrics")
    parser.add_argument("--channel-radius-m", type=float, default=42.0)
    parser.add_argument("--channel-z-min-m", type=float, default=0.0)
    parser.add_argument("--channel-z-max-m", type=float, default=400.0)
    parser.add_argument("--local-input", type=Path, default=DEFAULT_LOCAL_INPUT)
    parser.add_argument("--empty-schedule", type=Path, default=DEFAULT_EMPTY_SCHEDULE)
    parser.add_argument("--max-step", type=int, default=20)
    parser.add_argument("--dt-s", type=float, default=2.5e-9)
    parser.add_argument("--density-low-m3", type=float, default=1.0e13)
    parser.add_argument("--density-high-m3", type=float, default=2.0e15)
    parser.add_argument("--density-bisect-iterations", type=int, default=12)
    parser.add_argument("--run-rate-search", action="store_true")
    parser.add_argument("--v3-input", type=Path, default=DEFAULT_V3_INPUT)
    parser.add_argument("--v3-schedule", type=Path, default=DEFAULT_V3_SCHEDULE)
    parser.add_argument("--v3-manifest", type=Path, default=DEFAULT_V3_MANIFEST)
    parser.add_argument(
        "--rate-multiplier",
        action="append",
        dest="rate_multipliers",
        type=float,
    )
    parser.add_argument("--rate-bisect-iterations", type=int, default=4)
    parser.add_argument("--rate-max-step", type=int, default=668)
    parser.add_argument("--rate-stop-time-s", type=float, default=1.67e-6)
    parser.add_argument("--rate-diag-interval", type=int, default=10)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    metrics = args.metrics or DEFAULT_METRICS
    if not args.rate_multipliers:
        args.rate_multipliers = [1.0, 2.0, 4.0, 8.0, 16.0]

    density_summary = search_uniform_density(args, metrics)
    rate_summary = None
    if args.run_rate_search:
        rate_summary = search_rate_multiplier(args, metrics)

    summary = {
        "status": "passed",
        "scope": "targeted_10pct_local_field_reduction_search_not_final_production",
        "target_field_fraction": args.target,
        "channel_radius_m": args.channel_radius_m,
        "channel_z_min_m": args.channel_z_min_m,
        "channel_z_max_m": args.channel_z_max_m,
        "uniform_density_threshold": density_summary,
        "rate_multiplier_search": rate_summary,
    }
    summary_path = args.output_dir / "local_10pct_quench_search_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"local_10pct_quench_search passed output={workspace_path(summary_path)}")


if __name__ == "__main__":
    main()
