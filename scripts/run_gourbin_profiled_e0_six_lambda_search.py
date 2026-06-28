#!/usr/bin/env python3
"""Find profiled-atmosphere peak E0 that gives about six RREA avalanche lengths."""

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

from gourbin_profiled_atmosphere import (
    ALTITUDE_AT_Z0_M,
    C_LIGHT_M_S,
    DEFAULT_DENSITY_PROFILE,
    DEFAULT_FIELD_PROFILE,
    DEFAULT_PROFILE_OVERSHOOT_M,
    DEFAULT_PROFILE_PROPAGATION_SPEED_FRACTION,
    DEFAULT_RUNTIME_SAFETY_FACTOR,
    DOMAIN_HEIGHT_M,
    DOMAIN_RADIUS_M,
    DT_S,
    as_float,
    avalanche_estimate_to_dict,
    ensure_profiles_cover_domain,
    estimate_integrated_avalanche_lengths,
    estimate_runtime_for_region,
    find_lowest_above_threshold_region,
    format_command,
    launcher_prefix,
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


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_BASE_INPUT = ROOT / "cases/gourbin_2024/amrex_final_templates/rate_2.94e21/inputs"
DEFAULT_MANIFEST = (
    ROOT
    / "gourbin_rrea_mc_pic_v4_full_transport_table_set/manifest.rrea_mc_pic_v4_full_transport.json"
)
DEFAULT_OUTPUT = ROOT / "runs_gourbin_2024/profiled_e0_six_lambda_search"
TARGET_LOG_MULTIPLICATION = 6.0
TARGET_MULTIPLICATION = math.exp(TARGET_LOG_MULTIPLICATION)
ACCEPT_MIN = 250.0
ACCEPT_MAX = 700.0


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
            stdout=stdout,
            stderr=stderr,
            text=True,
            check=False,
        )
    write_json(run_dir / "command.json", command)
    if result.returncode != 0:
        raise SystemExit(f"WarpX failed with exit {result.returncode}; see {run_dir}")


def e0_label(e0_v_per_m: float) -> str:
    return f"E0_{e0_v_per_m / 1000.0:.6f}kVpm".replace(".", "p")


def seed_energy_label(seed_energy_eV: float) -> str:
    energy_mev = seed_energy_eV / 1.0e6
    if abs(energy_mev - round(energy_mev)) < 1.0e-9:
        return f"seed_{int(round(energy_mev))}MeV"
    return f"seed_{energy_mev:.6f}MeV".replace(".", "p")


def normalized_seed_energies(args: argparse.Namespace) -> list[float]:
    values = args.seed_energy_eV or [1.0e6]
    cleaned: list[float] = []
    seen: set[float] = set()
    for value in values:
        if value <= 0.0 or not math.isfinite(value):
            raise SystemExit(f"all --seed-energy-eV values must be finite and positive, got {value!r}")
        key = float(f"{value:.12e}")
        if key in seen:
            continue
        seen.add(key)
        cleaned.append(value)
    return sorted(cleaned)


def profiled_overrides(
    *,
    args: argparse.Namespace,
    case_id: str,
    run_dir: Path,
    schedule: Path,
    e0_v_per_m: float,
    injected_real_electrons: float,
    cloud_closure: bool,
    cloud_z_min_m: float,
    cloud_z_max_m: float,
    profile_active_z_min_m: float,
    profile_active_z_max_m: float,
    profile_injection_z_min_m: float,
    profile_injection_z_max_m: float,
    stop_time_s: float,
    max_step: int,
) -> list[str]:
    return [
        f"gourbin.case_id={case_id}",
        f"gourbin.seed_schedule_path={schedule}",
        f"rrea_electrons.source_schedule_file={schedule}",
        f"rrea_electrons.source_schedule_case_id={case_id}",
        "gourbin.initial_field_mode=altitude_profile",
        f"gourbin.field_profile_path={args.field_profile}",
        f"gourbin.profile_altitude_msl_at_z0_m={ALTITUDE_AT_Z0_M:.17g}",
        f"gourbin.profile_e0_peak_v_per_m={e0_v_per_m:.17g}",
        f"gourbin.acceleration_field_v_per_m={-abs(e0_v_per_m):.17g}",
        f"gourbin.acceleration_z_max_m={DOMAIN_HEIGHT_M:.17g}",
        "gourbin.air_density_model=altitude_profile",
        f"gourbin.density_profile_path={args.density_profile}",
        f"gourbin.transport_density_profile_path={args.density_profile}",
        f"gourbin.interaction_table_manifest={args.manifest}",
        f"gourbin.cloud_current_closure={1 if cloud_closure else 0}",
        f"gourbin.cloud_current_radius_m={args.channel_radius_m:.17g}",
        f"gourbin.cloud_current_z_min_m={cloud_z_min_m:.17g}",
        f"gourbin.cloud_current_z_max_m={cloud_z_max_m:.17g}",
        f"gourbin.profile_active_z_min_m={profile_active_z_min_m:.17g}",
        f"gourbin.profile_active_z_max_m={profile_active_z_max_m:.17g}",
        f"gourbin.profile_injection_z_min_m={profile_injection_z_min_m:.17g}",
        f"gourbin.profile_injection_z_max_m={profile_injection_z_max_m:.17g}",
        "gourbin.cloud_charging_current_density_A_m2=0.0",
        f"gourbin.diag_interval={args.diag_interval}",
        f"gourbin.output_dir={run_dir}",
        "diag0.fields_to_plot=none",
        "diag0.write_species=0",
        "diag0.dump_last_timestep=0",
        "diag0.intervals=1000000000",
        "diag1.fields_to_plot=none",
        "diag1.write_species=0",
        "diag1.dump_last_timestep=0",
        "diag1.intervals=1000000000",
        f"geometry.prob_hi={DOMAIN_RADIUS_M:.17g} {DOMAIN_HEIGHT_M:.17g}",
        f"amr.n_cell={args.n_cell_r} {args.n_cell_z}",
        f"max_step={max_step}",
        f"stop_time={stop_time_s:.17g}",
        f"warpx.const_dt={args.dt_s:.17g}",
        f"my_constants.domain_height_m={DOMAIN_HEIGHT_M:.17g}",
        f"my_constants.altitude_m={ALTITUDE_AT_Z0_M:.17g}",
        f"my_constants.seed_macro_particle_weight={injected_real_electrons / args.macro_count:.17g}",
        f"my_constants.expected_seed_macro_particles={args.macro_count}",
        f"my_constants.injected_physical_electrons_at_final_time={injected_real_electrons:.17g}",
        f"my_constants.final_time_s={stop_time_s:.17g}",
        f"my_constants.dt_const={args.dt_s:.17g}",
    ]


def run_e0_case(
    *,
    e0_v_per_m: float,
    seed_energy_eV: float,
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
    run_dir = args.output_dir / f"{e0_label(e0_v_per_m)}_{seed_energy_label(seed_energy_eV)}"
    clean_dir(run_dir)
    if region is None:
        result = {
            "status": "no_above_threshold_region",
            "e0_peak_v_per_m": e0_v_per_m,
            "seed_energy_eV": seed_energy_eV,
            "above_threshold_region": region_to_dict(None),
            "runtime_plan": runtime_plan_to_dict(None),
            "avalanche_estimate": avalanche_estimate_to_dict(None),
            "execution_decision": "skipped",
            "skip_reason": "no_above_threshold_region",
            "multiplication_ge_1MeV": 0.0,
            "log_multiplication_ge_1MeV": -math.inf,
            "run_dir": str(run_dir),
        }
        write_json(run_dir / "case_summary.json", result)
        return result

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
    avalanche_metadata = avalanche_estimate_to_dict(avalanche_estimate)
    if (
        avalanche_estimate.predicted_avalanche_lengths > args.max_predicted_avalanche_lengths
        and not args.allow_hot_candidates
    ):
        result = {
            "status": "skipped_predicted_explosive",
            "e0_peak_v_per_m": e0_v_per_m,
            "seed_energy_eV": seed_energy_eV,
            "above_threshold_region": region_to_dict(region),
            "runtime_plan": runtime_metadata,
            "avalanche_estimate": avalanche_metadata,
            "execution_decision": "skipped",
            "skip_reason": (
                "predicted_avalanche_lengths "
                f"{avalanche_estimate.predicted_avalanche_lengths:.6g} exceeds "
                f"{args.max_predicted_avalanche_lengths:.6g}; rerun with "
                "--allow-hot-candidates to execute"
            ),
            "multiplication_ge_1MeV": 0.0,
            "log_multiplication_ge_1MeV": -math.inf,
            "run_dir": str(run_dir),
        }
        write_json(run_dir / "case_summary.json", result)
        return result

    case_id = f"profiled_{e0_label(e0_v_per_m)}_{seed_energy_label(seed_energy_eV)}"
    schedule = run_dir / "profiled_seed_schedule.csv"
    injected = write_seed_schedule(
        schedule,
        case_id=case_id,
        injection_z_m=region.injection_z_m,
        macro_count=args.macro_count,
        total_weight_real_electrons=args.injected_real_electrons,
        kinetic_energy_eV=seed_energy_eV,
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
            cloud_closure=False,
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
    final = rows[-1]
    final_ge_1mev = as_float(final, "N_kinetic_e_ge_1MeV_real", default=0.0)
    peak_ge_1mev = max(
        as_float(row, "N_kinetic_e_ge_1MeV_real", default=0.0)
        for row in rows
    )
    peak_row = max(
        rows,
        key=lambda row: as_float(row, "N_kinetic_e_ge_1MeV_real", default=0.0),
    )
    final_multiplication = final_ge_1mev / injected if injected > 0.0 else math.nan
    peak_multiplication = peak_ge_1mev / injected if injected > 0.0 else math.nan
    result = {
        "status": "completed",
        "e0_peak_v_per_m": e0_v_per_m,
        "seed_energy_eV": seed_energy_eV,
        "above_threshold_region": region_to_dict(region),
        "runtime_plan": runtime_metadata,
        "avalanche_estimate": avalanche_metadata,
        "execution_decision": "ran",
        "skip_reason": "",
        "cloud_z_min_m": cloud_z_min,
        "cloud_z_max_m": cloud_z_max,
        "profile_active_z_min_m": profile_active_z_min,
        "profile_active_z_max_m": profile_active_z_max,
        "profile_injection_z_min_m": profile_injection_z_min,
        "profile_injection_z_max_m": profile_injection_z_max,
        "injected_real_electrons": injected,
        "macro_count": args.macro_count,
        "stop_time_s": stop_time_s,
        "max_step": max_step,
        "final_kinetic_e_ge_1MeV_real": final_ge_1mev,
        "final_multiplication_ge_1MeV": final_multiplication,
        "peak_kinetic_e_ge_1MeV_real": peak_ge_1mev,
        "peak_multiplication_ge_1MeV": peak_multiplication,
        "peak_kinetic_e_ge_1MeV_time_s": as_float(peak_row, "time_s", default=math.nan),
        "peak_kinetic_e_ge_1MeV_step": as_float(peak_row, "step", default=math.nan),
        "final_kinetic_e_real": as_float(final, "N_kinetic_e_real", default=math.nan),
        "final_low_energy_e_real": as_float(final, "N_low_e_real", default=math.nan),
        "final_photon_real": as_float(final, "N_photon_real", default=math.nan),
        "multiplication_ge_1MeV": peak_multiplication,
        "log_multiplication_ge_1MeV": math.log(peak_multiplication) if peak_multiplication > 0.0 else -math.inf,
        "field_change_check_cloud_fraction_initial_local": as_float(
            final,
            "cloud_abs_e_fraction_initial_local",
            default=math.nan,
        ),
        "peak_profile_active_abs_e_over_initial_mean_r42m": as_float(
            peak_row,
            "profile_active_abs_e_over_initial_mean_r42m",
            default=math.nan,
        ),
        "peak_profile_injection_abs_e_over_initial_mean_r42m": as_float(
            peak_row,
            "profile_injection_abs_e_over_initial_mean_r42m",
            default=math.nan,
        ),
        "final_profile_active_abs_e_over_initial_mean_r42m": as_float(
            final,
            "profile_active_abs_e_over_initial_mean_r42m",
            default=math.nan,
        ),
        "final_profile_injection_abs_e_over_initial_mean_r42m": as_float(
            final,
            "profile_injection_abs_e_over_initial_mean_r42m",
            default=math.nan,
        ),
        "run_dir": str(run_dir),
        "command": format_command(command),
    }
    write_json(run_dir / "case_summary.json", result)
    return result


def choose_best(results: list[dict[str, Any]]) -> dict[str, Any] | None:
    completed = [result for result in results if result.get("status") == "completed"]
    if not completed:
        return None
    return min(
        completed,
        key=lambda item: abs(item["log_multiplication_ge_1MeV"] - TARGET_LOG_MULTIPLICATION),
    )


def result_multiplication(result: dict[str, Any]) -> float:
    if result.get("status") != "completed":
        return 0.0
    try:
        value = float(result.get("multiplication_ge_1MeV", 0.0))
    except (TypeError, ValueError):
        return 0.0
    return value if math.isfinite(value) and value > 0.0 else 0.0


def find_target_bracket(
    results: list[dict[str, Any]],
    seed_energy_eV: float | None = None,
) -> tuple[dict[str, Any] | None, dict[str, Any] | None]:
    lower: dict[str, Any] | None = None
    upper: dict[str, Any] | None = None
    completed = [result for result in results if result.get("status") == "completed"]
    if seed_energy_eV is not None:
        key = float(f"{seed_energy_eV:.12e}")
        completed = [
            result for result in completed
            if float(f"{float(result.get('seed_energy_eV', 0.0)):.12e}") == key
        ]
    for result in sorted(completed, key=lambda item: item["e0_peak_v_per_m"]):
        if result_multiplication(result) < TARGET_MULTIPLICATION:
            lower = result
        elif upper is None:
            upper = result
            break
    return lower, upper


def validate_search_args(args: argparse.Namespace) -> None:
    if args.macro_count <= 0:
        raise SystemExit("--macro-count must be positive")
    if args.injected_real_electrons <= 0.0 or not math.isfinite(args.injected_real_electrons):
        raise SystemExit("--injected-real-electrons must be finite and positive")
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
    if args.max_predicted_avalanche_lengths <= 0.0 or not math.isfinite(args.max_predicted_avalanche_lengths):
        raise SystemExit("--max-predicted-avalanche-lengths must be finite and positive")
    if args.bisect_iterations < 0:
        raise SystemExit("--bisect-iterations must be non-negative")
    if args.e0_expand_factor <= 1.0 or not math.isfinite(args.e0_expand_factor):
        raise SystemExit("--e0-expand-factor must be finite and greater than 1")
    if args.max_e0_kv_per_m <= 0.0 or not math.isfinite(args.max_e0_kv_per_m):
        raise SystemExit("--max-e0-kv-per-m must be finite and positive")
    args.seed_energy_eV = normalized_seed_energies(args)
    for value in args.e0_kv_per_m:
        if value <= 0.0 or not math.isfinite(value):
            raise SystemExit(f"all --e0-kv-per-m values must be finite and positive, got {value!r}")


def search(args: argparse.Namespace) -> dict[str, Any]:
    validate_search_args(args)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    profiles = {
        "field": load_field_profile(args.field_profile),
        "density": load_density_ratio_profile(args.density_profile),
        "threshold": load_threshold_profile(args.density_profile),
    }
    ensure_profiles_cover_domain(profiles["field"], profiles["density"], profiles["threshold"])

    results: list[dict[str, Any]] = []
    def run_and_record(e0_v_per_m: float, seed_energy_eV: float) -> dict[str, Any]:
        key = float(f"{e0_v_per_m:.12e}")
        seed_key = float(f"{seed_energy_eV:.12e}")
        for existing in results:
            if (
                float(f"{existing['e0_peak_v_per_m']:.12e}") == key
                and float(f"{float(existing.get('seed_energy_eV', 0.0)):.12e}") == seed_key
            ):
                return existing
        result = run_e0_case(
            e0_v_per_m=e0_v_per_m,
            seed_energy_eV=seed_energy_eV,
            args=args,
            profiles=profiles,
        )
        results.append(result)
        return result

    for e0_kv_per_m in sorted(set(args.e0_kv_per_m)):
        for seed_energy_eV in args.seed_energy_eV:
            run_and_record(e0_kv_per_m * 1000.0, seed_energy_eV)

    calibration_seed_energy_eV = args.seed_energy_eV[0]
    matrix_mode = len(args.seed_energy_eV) > 1
    lower, upper = find_target_bracket(results, calibration_seed_energy_eV)
    max_e0_v_per_m = args.max_e0_kv_per_m * 1000.0
    if args.auto_expand_e0 and not matrix_mode:
        while upper is None:
            highest_e0 = max(result["e0_peak_v_per_m"] for result in results)
            if highest_e0 >= max_e0_v_per_m:
                break
            next_e0 = min(max_e0_v_per_m, highest_e0 * args.e0_expand_factor)
            if next_e0 <= highest_e0 * (1.0 + 1.0e-12):
                break
            run_and_record(next_e0, calibration_seed_energy_eV)
            lower, upper = find_target_bracket(results, calibration_seed_energy_eV)

    if not matrix_mode and lower is not None and upper is not None:
        lo = lower["e0_peak_v_per_m"]
        hi = upper["e0_peak_v_per_m"]
        for _ in range(args.bisect_iterations):
            mid = 0.5 * (lo + hi)
            result = run_and_record(mid, calibration_seed_energy_eV)
            if result_multiplication(result) < TARGET_MULTIPLICATION:
                lo = mid
                lower = result
            else:
                hi = mid
                upper = result
    lower, upper = find_target_bracket(results, calibration_seed_energy_eV)

    rows_path = args.output_dir / "profiled_e0_search_runs.csv"
    with rows_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "e0_peak_v_per_m",
                "seed_energy_eV",
                "status",
                "execution_decision",
                "skip_reason",
                "predicted_avalanche_lengths",
                "predicted_multiplication_log",
                "max_field_to_threshold_ratio",
                "multiplication_ge_1MeV",
                "log_multiplication_ge_1MeV",
                "peak_kinetic_e_ge_1MeV_real",
                "peak_multiplication_ge_1MeV",
                "peak_kinetic_e_ge_1MeV_time_s",
                "final_kinetic_e_ge_1MeV_real",
                "final_multiplication_ge_1MeV",
                "injection_altitude_m",
                "above_threshold_bottom_altitude_m",
                "above_threshold_top_altitude_m",
                "injection_to_top_distance_m",
                "stop_time_s",
                "max_step",
                "expected_reachable_altitude_m",
                "profile_active_z_min_m",
                "profile_active_z_max_m",
                "profile_injection_z_min_m",
                "profile_injection_z_max_m",
                "peak_profile_active_abs_e_over_initial_mean_r42m",
                "peak_profile_injection_abs_e_over_initial_mean_r42m",
                "final_profile_active_abs_e_over_initial_mean_r42m",
                "final_profile_injection_abs_e_over_initial_mean_r42m",
                "run_dir",
            ],
        )
        writer.writeheader()
        for result in sorted(results, key=lambda item: (item["e0_peak_v_per_m"], item.get("seed_energy_eV", 0.0))):
            region = result["above_threshold_region"]
            runtime = result.get("runtime_plan", {})
            estimate = result.get("avalanche_estimate", {})
            writer.writerow(
                {
                    "e0_peak_v_per_m": result["e0_peak_v_per_m"],
                    "seed_energy_eV": result.get("seed_energy_eV"),
                    "status": result["status"],
                    "execution_decision": result.get("execution_decision", ""),
                    "skip_reason": result.get("skip_reason", ""),
                    "predicted_avalanche_lengths": estimate.get("predicted_avalanche_lengths"),
                    "predicted_multiplication_log": estimate.get("predicted_multiplication_log"),
                    "max_field_to_threshold_ratio": estimate.get("max_field_to_threshold_ratio"),
                    "multiplication_ge_1MeV": result.get("multiplication_ge_1MeV", ""),
                    "log_multiplication_ge_1MeV": result.get("log_multiplication_ge_1MeV", ""),
                    "peak_kinetic_e_ge_1MeV_real": result.get("peak_kinetic_e_ge_1MeV_real", ""),
                    "peak_multiplication_ge_1MeV": result.get("peak_multiplication_ge_1MeV", ""),
                    "peak_kinetic_e_ge_1MeV_time_s": result.get("peak_kinetic_e_ge_1MeV_time_s", ""),
                    "final_kinetic_e_ge_1MeV_real": result.get("final_kinetic_e_ge_1MeV_real", ""),
                    "final_multiplication_ge_1MeV": result.get("final_multiplication_ge_1MeV", ""),
                    "injection_altitude_m": region.get("injection_altitude_m"),
                    "above_threshold_bottom_altitude_m": region.get("bottom_altitude_m"),
                    "above_threshold_top_altitude_m": region.get("top_altitude_m"),
                    "injection_to_top_distance_m": runtime.get("injection_to_top_distance_m"),
                    "stop_time_s": runtime.get("effective_stop_time_s", runtime.get("stop_time_s")),
                    "max_step": runtime.get("effective_max_step", runtime.get("max_step")),
                    "expected_reachable_altitude_m": runtime.get(
                        "effective_expected_reachable_altitude_m",
                        runtime.get("expected_reachable_altitude_m"),
                    ),
                    "profile_active_z_min_m": result.get("profile_active_z_min_m"),
                    "profile_active_z_max_m": result.get("profile_active_z_max_m"),
                    "profile_injection_z_min_m": result.get("profile_injection_z_min_m"),
                    "profile_injection_z_max_m": result.get("profile_injection_z_max_m"),
                    "peak_profile_active_abs_e_over_initial_mean_r42m": result.get(
                        "peak_profile_active_abs_e_over_initial_mean_r42m"
                    ),
                    "peak_profile_injection_abs_e_over_initial_mean_r42m": result.get(
                        "peak_profile_injection_abs_e_over_initial_mean_r42m"
                    ),
                    "final_profile_active_abs_e_over_initial_mean_r42m": result.get(
                        "final_profile_active_abs_e_over_initial_mean_r42m"
                    ),
                    "final_profile_injection_abs_e_over_initial_mean_r42m": result.get(
                        "final_profile_injection_abs_e_over_initial_mean_r42m"
                    ),
                    "run_dir": result["run_dir"],
                }
            )

    best = choose_best(results)
    accepted = bool(
        best is not None
        and ACCEPT_MIN <= best["multiplication_ge_1MeV"] <= ACCEPT_MAX
    )
    summary = {
        "status": "passed" if accepted else "not_accepted",
        "scope": "profiled_atmosphere_e0_six_avalanche_length_search",
        "target_multiplication": TARGET_MULTIPLICATION,
        "calibration_metric": "peak_multiplication_ge_1MeV",
        "acceptance_window": [ACCEPT_MIN, ACCEPT_MAX],
        "bracket_lower": lower,
        "bracket_upper": upper,
        "execution_policy": {
            "auto_expand_e0": bool(args.auto_expand_e0),
            "max_e0_kv_per_m": args.max_e0_kv_per_m,
            "e0_expand_factor": args.e0_expand_factor,
            "max_predicted_avalanche_lengths": args.max_predicted_avalanche_lengths,
            "allow_hot_candidates": bool(args.allow_hot_candidates),
            "runtime_safety_factor": args.runtime_safety_factor,
            "overshoot_m": args.overshoot_m,
            "propagation_speed_fraction_c": args.propagation_speed_fraction_c,
            "dt_s": args.dt_s,
            "fixed_stop_time_s": args.stop_time_s,
            "fixed_max_step": args.max_step,
            "seed_energy_eV_values": args.seed_energy_eV,
            "seed_energy_matrix_mode": matrix_mode,
        },
        "profile_metadata": profile_metadata(
            profiles["field"],
            profiles["density"],
            profiles["threshold"],
        ),
        "selected_e0": best,
        "runs_csv": str(rows_path),
        "all_results": results,
    }
    write_json(args.output_dir / "profiled_e0_six_lambda_search_summary.json", summary)
    return summary


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--warpx-exe", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--base-input", type=Path, default=DEFAULT_BASE_INPUT)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--field-profile", type=Path, default=DEFAULT_FIELD_PROFILE)
    parser.add_argument("--density-profile", type=Path, default=DEFAULT_DENSITY_PROFILE)
    parser.add_argument("--launcher", choices=["none", "srun", "mpiexec"], default="none")
    parser.add_argument("--ranks", type=int, default=1)
    parser.add_argument("--cpus-per-rank", type=int, default=1)
    parser.add_argument("--e0-kv-per-m", action="append", type=float)
    parser.add_argument("--seed-energy-eV", action="append", type=float)
    parser.add_argument("--auto-expand-e0", action="store_true")
    parser.add_argument("--max-e0-kv-per-m", type=float, default=160.0)
    parser.add_argument("--e0-expand-factor", type=float, default=1.25)
    parser.add_argument("--bisect-iterations", type=int, default=4)
    parser.add_argument("--macro-count", type=int, default=1000)
    parser.add_argument("--injected-real-electrons", type=float, default=1.0e7)
    parser.add_argument("--channel-radius-m", type=float, default=42.0)
    parser.add_argument("--channel-length-m", type=float, default=400.0)
    parser.add_argument("--n-cell-r", type=int, default=240)
    parser.add_argument("--n-cell-z", type=int, default=1000)
    parser.add_argument("--max-step", type=int)
    parser.add_argument("--stop-time-s", type=float)
    parser.add_argument("--dt-s", type=float, default=DT_S)
    parser.add_argument("--diag-interval", type=int, default=20)
    parser.add_argument("--runtime-safety-factor", type=float, default=DEFAULT_RUNTIME_SAFETY_FACTOR)
    parser.add_argument("--overshoot-m", type=float, default=DEFAULT_PROFILE_OVERSHOOT_M)
    parser.add_argument(
        "--propagation-speed-fraction-c",
        type=float,
        default=DEFAULT_PROFILE_PROPAGATION_SPEED_FRACTION,
    )
    parser.add_argument("--avalanche-integration-step-m", type=float, default=1.0)
    parser.add_argument("--max-predicted-avalanche-lengths", type=float, default=8.5)
    parser.add_argument("--allow-hot-candidates", action="store_true")
    args = parser.parse_args()
    if not args.e0_kv_per_m:
        args.e0_kv_per_m = [
            60.0,
            70.0,
            80.0,
            85.0,
            90.0,
            95.0,
            100.0,
            105.0,
            110.0,
            115.0,
            120.0,
            125.0,
            130.0,
            140.0,
            150.0,
            160.0,
        ]
    return args


def main() -> None:
    summary = search(parse_args())
    print(json.dumps({"status": summary["status"], "selected_e0": summary["selected_e0"]}, indent=2))


if __name__ == "__main__":
    main()
