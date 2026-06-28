#!/usr/bin/env python3
"""Search injected population needed for local quench in profiled atmosphere."""

from __future__ import annotations

import argparse
import csv
import json
import math
import shutil
from pathlib import Path
from typing import Any

from gourbin_profiled_atmosphere import (
    ALTITUDE_AT_Z0_M,
    C_LIGHT_M_S,
    DEFAULT_DENSITY_PROFILE,
    DEFAULT_FIELD_PROFILE,
    DEFAULT_PROFILE_OVERSHOOT_M,
    DEFAULT_PROFILE_PROPAGATION_SPEED_FRACTION,
    DEFAULT_RUNTIME_SAFETY_FACTOR,
    DOMAIN_HEIGHT_M,
    DT_S,
    as_float,
    avalanche_estimate_to_dict,
    ensure_profiles_cover_domain,
    estimate_integrated_avalanche_lengths,
    estimate_runtime_for_region,
    find_lowest_above_threshold_region,
    load_density_ratio_profile,
    load_field_profile,
    load_threshold_profile,
    profile_metadata,
    read_reduced,
    region_to_dict,
    runtime_plan_to_dict,
    write_json,
    write_seed_schedule,
)
from run_gourbin_profiled_e0_six_lambda_search import (
    DEFAULT_BASE_INPUT,
    DEFAULT_MANIFEST,
    DEFAULT_OUTPUT as DEFAULT_E0_OUTPUT,
    e0_label,
    profiled_overrides,
    run_command,
)
from gourbin_profiled_atmosphere import launcher_prefix


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT = ROOT / "runs_gourbin_2024/profiled_quench_search"


def clean_dir(path: Path) -> None:
    if path.exists():
        shutil.rmtree(path)
    path.mkdir(parents=True)


def load_e0_from_summary(path: Path, *, allow_unaccepted: bool = False) -> float:
    payload = json.loads(path.read_text(encoding="utf-8"))
    status = payload.get("status")
    if status != "passed" and not allow_unaccepted:
        raise SystemExit(
            f"calibration summary status is {status!r}, expected 'passed': {path}. "
            "Use --allow-unaccepted-calibration only for debugging."
        )
    selected = payload.get("selected_e0") or {}
    e0 = selected.get("e0_peak_v_per_m")
    if e0 is None:
        raise SystemExit(f"calibration summary has no selected e0: {path}")
    e0 = float(e0)
    if e0 <= 0.0 or not math.isfinite(e0):
        raise SystemExit(f"calibration summary selected E0 is not finite and positive: {path}")
    return e0


def summarize_metric(rows: list[dict[str, str]], metric: str, target: float) -> dict[str, Any]:
    final_value = as_float(rows[-1], metric, default=math.nan)
    for row in rows:
        value = as_float(row, metric, default=math.nan)
        if math.isfinite(value) and value <= target:
            return {
                "metric": metric,
                "crossed": True,
                "target": target,
                "time_s": as_float(row, "time_s", default=math.nan),
                "step": int(float(row.get("step", "0"))),
                "value": value,
                "final_value": final_value,
                "row": row,
            }
    return {
        "metric": metric,
        "crossed": False,
        "target": target,
        "time_s": None,
        "step": None,
        "value": None,
        "final_value": final_value,
        "row": rows[-1],
    }


def result_crossed(result: dict[str, Any]) -> bool:
    return bool(result.get("metric_summary", {}).get("crossed"))


def validate_search_args(args: argparse.Namespace) -> None:
    if args.macro_count <= 0:
        raise SystemExit("--macro-count must be positive")
    if args.base_injected_real_electrons <= 0.0 or not math.isfinite(args.base_injected_real_electrons):
        raise SystemExit("--base-injected-real-electrons must be finite and positive")
    if args.channel_radius_m <= 0.0 or not math.isfinite(args.channel_radius_m):
        raise SystemExit("--channel-radius-m must be finite and positive")
    if args.channel_length_m <= 0.0 or not math.isfinite(args.channel_length_m):
        raise SystemExit("--channel-length-m must be finite and positive")
    if args.ranks <= 0:
        raise SystemExit("--ranks must be positive")
    if args.cpus_per_rank <= 0:
        raise SystemExit("--cpus-per-rank must be positive")
    if args.n_cell_r <= 0 or args.n_cell_z <= 0:
        raise SystemExit("--n-cell-r and --n-cell-z must be positive")
    if args.max_step is not None and args.max_step <= 0:
        raise SystemExit("--max-step must be positive when provided")
    if args.stop_time_s is not None and (
        args.stop_time_s <= 0.0 or not math.isfinite(args.stop_time_s)
    ):
        raise SystemExit("--stop-time-s must be finite and positive when provided")
    if args.dt_s <= 0.0 or not math.isfinite(args.dt_s):
        raise SystemExit("--dt-s must be finite and positive")
    if args.diag_interval <= 0:
        raise SystemExit("--diag-interval must be positive")
    if args.runtime_safety_factor <= 0.0 or not math.isfinite(args.runtime_safety_factor):
        raise SystemExit("--runtime-safety-factor must be finite and positive")
    if args.overshoot_m < 0.0 or not math.isfinite(args.overshoot_m):
        raise SystemExit("--overshoot-m must be finite and nonnegative")
    if args.propagation_speed_fraction_c <= 0.0 or args.propagation_speed_fraction_c > 1.0:
        raise SystemExit("--propagation-speed-fraction-c must be in (0, 1]")
    if args.avalanche_integration_step_m <= 0.0 or not math.isfinite(args.avalanche_integration_step_m):
        raise SystemExit("--avalanche-integration-step-m must be finite and positive")
    if args.target <= 0.0 or not math.isfinite(args.target):
        raise SystemExit("--target must be finite and positive")
    if args.multiplier_expand_factor <= 1.0 or not math.isfinite(args.multiplier_expand_factor):
        raise SystemExit("--multiplier-expand-factor must be finite and greater than 1")
    if args.min_multiplier <= 0.0 or not math.isfinite(args.min_multiplier):
        raise SystemExit("--min-multiplier must be finite and positive")
    if args.max_multiplier <= args.min_multiplier or not math.isfinite(args.max_multiplier):
        raise SystemExit("--max-multiplier must be finite and greater than --min-multiplier")
    if args.bisect_iterations < 0:
        raise SystemExit("--bisect-iterations must be non-negative")
    if args.e0_peak_kv_per_m is not None and (
        args.e0_peak_kv_per_m <= 0.0 or not math.isfinite(args.e0_peak_kv_per_m)
    ):
        raise SystemExit("--e0-peak-kv-per-m must be finite and positive")
    for value in args.multiplier:
        if value <= 0.0 or not math.isfinite(value):
            raise SystemExit(f"all --multiplier values must be finite and positive, got {value!r}")


def run_multiplier(
    *,
    multiplier: float,
    e0_v_per_m: float,
    args: argparse.Namespace,
    profiles: dict[str, Any],
) -> dict[str, Any]:
    field = profiles["field"]
    density = profiles["density"]
    threshold = profiles["threshold"]
    region = find_lowest_above_threshold_region(
        e0_peak_v_per_m=e0_v_per_m,
        field=field,
        threshold=threshold,
        density_ratio=density,
    )
    if region is None:
        raise SystemExit(f"E0={e0_v_per_m:.6g} V/m has no above-threshold altitude region")
    runtime_plan = estimate_runtime_for_region(
        region,
        dt_s=args.dt_s,
        runtime_safety_factor=args.runtime_safety_factor,
        overshoot_m=args.overshoot_m,
        propagation_speed_fraction_c=args.propagation_speed_fraction_c,
    )
    if args.stop_time_s is None:
        stop_time_s = runtime_plan.stop_time_s
        default_max_step = runtime_plan.max_step
    else:
        stop_time_s = args.stop_time_s
        default_max_step = max(1, math.ceil(stop_time_s / args.dt_s))
    max_step = args.max_step if args.max_step is not None else default_max_step
    expected_reachable_altitude_m = (
        region.injection_altitude_m
        + C_LIGHT_M_S * args.propagation_speed_fraction_c * stop_time_s
    )
    runtime_metadata = runtime_plan_to_dict(runtime_plan)
    runtime_metadata.update(
        {
            "effective_stop_time_s": stop_time_s,
            "effective_max_step": max_step,
            "effective_expected_reachable_altitude_m": expected_reachable_altitude_m,
            "fixed_stop_time_override": args.stop_time_s is not None,
            "fixed_max_step_override": args.max_step is not None,
        }
    )
    avalanche_estimate = estimate_integrated_avalanche_lengths(
        field=field,
        density_ratio=density,
        region=region,
        e0_peak_v_per_m=e0_v_per_m,
        integration_step_m=args.avalanche_integration_step_m,
    )
    run_dir = args.output_dir / f"m_{multiplier:.8e}".replace("+", "")
    clean_dir(run_dir)
    case_id = f"profiled_quench_{e0_label(e0_v_per_m)}_m_{multiplier:.8e}".replace("+", "")
    schedule = run_dir / "profiled_quench_seed_schedule.csv"
    injected = write_seed_schedule(
        schedule,
        case_id=case_id,
        injection_z_m=region.injection_z_m,
        macro_count=args.macro_count,
        total_weight_real_electrons=args.base_injected_real_electrons * multiplier,
    )
    cloud_z_min = region.injection_z_m
    cloud_z_max = min(DOMAIN_HEIGHT_M, region.injection_z_m + args.channel_length_m)
    profile_active_z_min = max(0.0, region.bottom_altitude_m - ALTITUDE_AT_Z0_M)
    profile_active_z_max = min(DOMAIN_HEIGHT_M, region.top_altitude_m - ALTITUDE_AT_Z0_M)
    profile_injection_z_min = region.injection_z_m
    profile_injection_z_max = min(
        profile_active_z_max,
        region.injection_z_m + args.channel_length_m,
    )
    command = [
        *launcher_prefix(args.launcher, args.ranks, args.cpus_per_rank),
        str(args.warpx_exe),
        str(args.base_input),
        *profiled_overrides(
            args=args,
            case_id=case_id,
            run_dir=run_dir,
            schedule=schedule,
            e0_v_per_m=e0_v_per_m,
            injected_real_electrons=injected,
            cloud_closure=True,
            cloud_z_min_m=cloud_z_min,
            cloud_z_max_m=cloud_z_max,
            profile_active_z_min_m=profile_active_z_min,
            profile_active_z_max_m=profile_active_z_max,
            profile_injection_z_min_m=profile_injection_z_min,
            profile_injection_z_max_m=profile_injection_z_max,
            stop_time_s=stop_time_s,
            max_step=max_step,
        ),
    ]
    run_command(command, run_dir, args.cpus_per_rank)
    rows = read_reduced(run_dir / "gourbin_reduced.csv")
    metric_summary = summarize_metric(rows, args.metric, args.target)
    selected = metric_summary["row"]
    return {
        "status": "completed",
        "multiplier": multiplier,
        "e0_peak_v_per_m": e0_v_per_m,
        "effective_injected_real_electrons": injected,
        "above_threshold_region": region_to_dict(region),
        "runtime_plan": runtime_metadata,
        "avalanche_estimate": avalanche_estimate_to_dict(avalanche_estimate),
        "cloud_z_min_m": cloud_z_min,
        "cloud_z_max_m": cloud_z_max,
        "profile_active_z_min_m": profile_active_z_min,
        "profile_active_z_max_m": profile_active_z_max,
        "profile_injection_z_min_m": profile_injection_z_min,
        "profile_injection_z_max_m": profile_injection_z_max,
        "stop_time_s": stop_time_s,
        "max_step": max_step,
        "metric_summary": metric_summary,
        "crossing_kinetic_e_ge_1MeV_real": as_float(
            selected,
            "N_kinetic_e_ge_1MeV_real",
            default=math.nan,
        ),
        "crossing_kinetic_e_real": as_float(selected, "N_kinetic_e_real", default=math.nan),
        "crossing_low_e_real": as_float(selected, "N_low_e_real", default=math.nan),
        "crossing_positive_ion_real": as_float(selected, "N_pos_real", default=math.nan),
        "crossing_negative_ion_real": as_float(selected, "N_neg_real", default=math.nan),
        "crossing_max_sigma": as_float(selected, "max_sigma", default=math.nan),
        "crossing_cloud_abs_e_fraction": as_float(
            selected,
            "cloud_abs_e_fraction",
            default=math.nan,
        ),
        "crossing_cloud_abs_e_fraction_initial_local": as_float(
            selected,
            "cloud_abs_e_fraction_initial_local",
            default=math.nan,
        ),
        "run_dir": str(run_dir),
    }


def search(args: argparse.Namespace) -> dict[str, Any]:
    validate_search_args(args)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    e0_v_per_m = args.e0_peak_kv_per_m * 1000.0 if args.e0_peak_kv_per_m is not None else None
    if e0_v_per_m is None:
        e0_v_per_m = load_e0_from_summary(
            args.calibration_summary,
            allow_unaccepted=args.allow_unaccepted_calibration,
        )
    profiles = {
        "field": load_field_profile(args.field_profile),
        "density": load_density_ratio_profile(args.density_profile),
        "threshold": load_threshold_profile(args.density_profile),
    }
    ensure_profiles_cover_domain(profiles["field"], profiles["density"], profiles["threshold"])
    cache: dict[float, dict[str, Any]] = {}

    def run(multiplier: float) -> dict[str, Any]:
        key = float(f"{multiplier:.8e}")
        if key not in cache:
            cache[key] = run_multiplier(
                multiplier=multiplier,
                e0_v_per_m=e0_v_per_m,
                args=args,
                profiles=profiles,
            )
        return cache[key]

    lower = None
    upper = None
    for multiplier in sorted(set(args.multiplier)):
        result = run(multiplier)
        if result_crossed(result):
            upper = result
            break
        lower = result

    while upper is None:
        highest_multiplier = max(cache.values(), key=lambda item: item["multiplier"])["multiplier"]
        if highest_multiplier >= args.max_multiplier:
            break
        next_multiplier = min(args.max_multiplier, highest_multiplier * args.multiplier_expand_factor)
        if next_multiplier <= highest_multiplier * (1.0 + 1.0e-12):
            break
        result = run(next_multiplier)
        if result_crossed(result):
            upper = result
            break
        lower = result

    while lower is None and upper is not None:
        lowest_multiplier = min(cache.values(), key=lambda item: item["multiplier"])["multiplier"]
        if lowest_multiplier <= args.min_multiplier:
            break
        next_multiplier = max(args.min_multiplier, lowest_multiplier / args.multiplier_expand_factor)
        if next_multiplier >= lowest_multiplier * (1.0 - 1.0e-12):
            break
        result = run(next_multiplier)
        if result_crossed(result):
            upper = result
        else:
            lower = result
            break

    if lower is not None and upper is not None:
        lo = lower["multiplier"]
        hi = upper["multiplier"]
        for _ in range(args.bisect_iterations):
            mid = math.sqrt(lo * hi)
            result = run(mid)
            if result_crossed(result):
                hi = mid
                upper = result
            else:
                lo = mid
                lower = result
        status = "passed"
    elif upper is not None:
        status = "crossed_at_lowest_multiplier"
    else:
        status = "not_bracketed"

    rows_path = args.output_dir / "profiled_quench_search_runs.csv"
    with rows_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "multiplier",
                "effective_injected_real_electrons",
                "crossed",
                "crossing_time_s",
                "metric_value",
                "kinetic_e_ge_1MeV_real",
                "low_e_real",
                "n_pos_real",
                "n_neg_real",
                "max_sigma",
                "stop_time_s",
                "max_step",
                "expected_reachable_altitude_m",
                "predicted_avalanche_lengths",
                "run_dir",
            ],
        )
        writer.writeheader()
        for result in sorted(cache.values(), key=lambda item: item["multiplier"]):
            metric = result["metric_summary"]
            writer.writerow(
                {
                    "multiplier": result["multiplier"],
                    "effective_injected_real_electrons": result["effective_injected_real_electrons"],
                    "crossed": int(bool(metric["crossed"])),
                    "crossing_time_s": metric["time_s"],
                    "metric_value": metric["value"],
                    "kinetic_e_ge_1MeV_real": result["crossing_kinetic_e_ge_1MeV_real"],
                    "low_e_real": result["crossing_low_e_real"],
                    "n_pos_real": result["crossing_positive_ion_real"],
                    "n_neg_real": result["crossing_negative_ion_real"],
                    "max_sigma": result["crossing_max_sigma"],
                    "stop_time_s": result["runtime_plan"].get("effective_stop_time_s"),
                    "max_step": result["runtime_plan"].get("effective_max_step"),
                    "expected_reachable_altitude_m": result["runtime_plan"].get(
                        "effective_expected_reachable_altitude_m"
                    ),
                    "predicted_avalanche_lengths": result["avalanche_estimate"].get(
                        "predicted_avalanche_lengths"
                    ),
                    "run_dir": result["run_dir"],
                }
            )

    summary = {
        "status": status,
        "scope": "profiled_atmosphere_local_quench_population_search",
        "metric": args.metric,
        "target": args.target,
        "e0_peak_v_per_m": e0_v_per_m,
        "runtime_policy": {
            "runtime_safety_factor": args.runtime_safety_factor,
            "overshoot_m": args.overshoot_m,
            "propagation_speed_fraction_c": args.propagation_speed_fraction_c,
            "dt_s": args.dt_s,
            "fixed_stop_time_s": args.stop_time_s,
            "fixed_max_step": args.max_step,
            "min_multiplier": args.min_multiplier,
            "max_multiplier": args.max_multiplier,
            "multiplier_expand_factor": args.multiplier_expand_factor,
        },
        "profile_metadata": profile_metadata(
            profiles["field"],
            profiles["density"],
            profiles["threshold"],
        ),
        "lower_non_crossing": lower,
        "upper_crossing": upper,
        "threshold_multiplier": None if upper is None else upper["multiplier"],
        "threshold_injected_real_electrons": None
        if upper is None
        else upper["effective_injected_real_electrons"],
        "runs_csv": str(rows_path),
    }
    write_json(args.output_dir / "profiled_quench_search_summary.json", summary)
    return summary


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--warpx-exe", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--base-input", type=Path, default=DEFAULT_BASE_INPUT)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--field-profile", type=Path, default=DEFAULT_FIELD_PROFILE)
    parser.add_argument("--density-profile", type=Path, default=DEFAULT_DENSITY_PROFILE)
    parser.add_argument(
        "--calibration-summary",
        type=Path,
        default=DEFAULT_E0_OUTPUT / "profiled_e0_six_lambda_search_summary.json",
    )
    parser.add_argument("--allow-unaccepted-calibration", action="store_true")
    parser.add_argument("--e0-peak-kv-per-m", type=float)
    parser.add_argument("--launcher", choices=["none", "srun", "mpiexec"], default="none")
    parser.add_argument("--ranks", type=int, default=1)
    parser.add_argument("--cpus-per-rank", type=int, default=1)
    parser.add_argument("--metric", default="cloud_abs_e_fraction_initial_local")
    parser.add_argument("--target", type=float, default=0.9)
    parser.add_argument("--multiplier", action="append", type=float)
    parser.add_argument("--min-multiplier", type=float, default=1.0e-4)
    parser.add_argument("--max-multiplier", type=float, default=4096.0)
    parser.add_argument("--multiplier-expand-factor", type=float, default=2.0)
    parser.add_argument("--bisect-iterations", type=int, default=6)
    parser.add_argument("--macro-count", type=int, default=1000)
    parser.add_argument("--base-injected-real-electrons", type=float, default=1.0e7)
    parser.add_argument("--channel-radius-m", type=float, default=42.0)
    parser.add_argument("--channel-length-m", type=float, default=400.0)
    parser.add_argument("--n-cell-r", type=int, default=240)
    parser.add_argument("--n-cell-z", type=int, default=1000)
    parser.add_argument("--max-step", type=int)
    parser.add_argument("--stop-time-s", type=float)
    parser.add_argument("--dt-s", type=float, default=DT_S)
    parser.add_argument("--diag-interval", type=int, default=10)
    parser.add_argument("--runtime-safety-factor", type=float, default=DEFAULT_RUNTIME_SAFETY_FACTOR)
    parser.add_argument("--overshoot-m", type=float, default=DEFAULT_PROFILE_OVERSHOOT_M)
    parser.add_argument(
        "--propagation-speed-fraction-c",
        type=float,
        default=DEFAULT_PROFILE_PROPAGATION_SPEED_FRACTION,
    )
    parser.add_argument("--avalanche-integration-step-m", type=float, default=1.0)
    args = parser.parse_args()
    if not args.multiplier:
        args.multiplier = [1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0]
    return args


def main() -> None:
    summary = search(parse_args())
    print(
        json.dumps(
            {
                "status": summary["status"],
                "threshold_multiplier": summary["threshold_multiplier"],
                "threshold_injected_real_electrons": summary["threshold_injected_real_electrons"],
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
