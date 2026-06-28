#!/usr/bin/env python3
"""Run a compact constant-field, constant-density Gourbin/WarpX diagnostic sweep."""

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
    DOMAIN_RADIUS_M,
    DT_S,
    RREA_THRESHOLD_STP_KV_PER_M,
    SOURCE_RADIUS_M,
    as_float,
    format_command,
    launcher_prefix,
    read_reduced,
    write_json,
    write_seed_schedule,
)


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_BASE_INPUT = ROOT / "cases/gourbin_2024/amrex_final_templates/rate_2.94e13/inputs"
DEFAULT_MANIFEST = (
    ROOT
    / "gourbin_rrea_mc_pic_v3_moller_corrected_table_set/manifest.rrea_mc_pic_v3_moller_corrected.json"
)
DEFAULT_OUTPUT = ROOT / "runs_gourbin_2024/constant_field_density_check"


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


def e0_label(e0_kv_per_m: float) -> str:
    return f"E0_{e0_kv_per_m:.6f}kVpm".replace(".", "p")


def analytic_constant_field_estimate(
    *,
    e0_kv_per_m: float,
    density_ratio: float,
    field_length_m: float,
) -> dict[str, float | None]:
    threshold_kv_per_m = RREA_THRESHOLD_STP_KV_PER_M * density_ratio
    if e0_kv_per_m <= threshold_kv_per_m:
        return {
            "threshold_kv_per_m": threshold_kv_per_m,
            "predicted_avalanche_lengths": 0.0,
            "predicted_multiplication": 1.0,
            "lambda_m": None,
        }
    lambda_m = 7300.0 / (e0_kv_per_m - threshold_kv_per_m)
    avalanche_lengths = field_length_m / lambda_m
    multiplication = math.exp(avalanche_lengths) if avalanche_lengths <= 700.0 else None
    return {
        "threshold_kv_per_m": threshold_kv_per_m,
        "predicted_avalanche_lengths": avalanche_lengths,
        "predicted_multiplication": multiplication,
        "lambda_m": lambda_m,
    }


def constant_overrides(
    *,
    args: argparse.Namespace,
    case_id: str,
    run_dir: Path,
    schedule: Path,
    e0_v_per_m: float,
    injected_real_electrons: float,
) -> list[str]:
    return [
        f"gourbin.case_id={case_id}",
        f"gourbin.seed_schedule_path={schedule}",
        f"rrea_electrons.source_schedule_file={schedule}",
        f"rrea_electrons.source_schedule_case_id={case_id}",
        "gourbin.initial_field_mode=constant",
        f"gourbin.acceleration_field_v_per_m={-abs(e0_v_per_m):.17g}",
        f"gourbin.initial_ez_v_per_m={-abs(e0_v_per_m):.17g}",
        f"gourbin.acceleration_z_min_m={args.field_z_min_m:.17g}",
        f"gourbin.acceleration_z_max_m={args.field_z_max_m:.17g}",
        "gourbin.air_density_model=constant_altitude",
        f"gourbin.transport_density_ratio={args.density_ratio:.17g}",
        f"gourbin.interaction_table_manifest={args.manifest}",
        "gourbin.cloud_current_closure=0",
        f"gourbin.cloud_current_radius_m={args.source_radius_m:.17g}",
        f"gourbin.cloud_current_z_min_m={args.field_z_min_m:.17g}",
        f"gourbin.cloud_current_z_max_m={args.field_z_max_m:.17g}",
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
        f"geometry.prob_hi={DOMAIN_RADIUS_M:.17g} {args.domain_height_m:.17g}",
        f"amr.n_cell={args.n_cell_r} {args.n_cell_z}",
        f"max_step={args.max_step}",
        f"stop_time={args.stop_time_s:.17g}",
        f"warpx.const_dt={args.dt_s:.17g}",
        f"my_constants.seed_macro_particle_weight={injected_real_electrons / args.macro_count:.17g}",
        f"my_constants.expected_seed_macro_particles={args.macro_count}",
        f"my_constants.injected_physical_electrons_at_final_time={injected_real_electrons:.17g}",
        f"my_constants.seed_energy_eV={args.seed_energy_eV:.17g}",
        f"my_constants.rho_air_stp_ratio={args.density_ratio:.17g}",
        "my_constants.injection_rate_per_s=0.0",
        f"my_constants.final_time_s={args.stop_time_s:.17g}",
        f"my_constants.dt_const={args.dt_s:.17g}",
        f"my_constants.domain_height_m={args.domain_height_m:.17g}",
    ]


def run_case(e0_kv_per_m: float, args: argparse.Namespace) -> dict[str, Any]:
    case_id = f"constant_{e0_label(e0_kv_per_m)}_density_{args.density_ratio:.6f}_seed_1MeV".replace(".", "p")
    run_dir = args.output_dir / case_id
    clean_dir(run_dir)
    schedule = run_dir / "seed_schedule.csv"
    injected = write_seed_schedule(
        schedule,
        case_id=case_id,
        injection_z_m=args.injection_z_m,
        macro_count=args.macro_count,
        total_weight_real_electrons=args.injected_real_electrons,
        source_radius_m=args.source_radius_m,
        kinetic_energy_eV=args.seed_energy_eV,
        source_region="constant_field_bottom_disk",
    )
    e0_v_per_m = e0_kv_per_m * 1000.0
    command = [
        *launcher_prefix(args.launcher, args.ranks, args.cpus_per_rank),
        str(args.warpx_exe),
        str(args.base_input),
        *constant_overrides(
            args=args,
            case_id=case_id,
            run_dir=run_dir,
            schedule=schedule,
            e0_v_per_m=e0_v_per_m,
            injected_real_electrons=injected,
        ),
    ]
    run_command(command, run_dir, args.cpus_per_rank)
    rows = read_reduced(run_dir / "gourbin_reduced.csv")
    final = rows[-1]
    peak_row = max(
        rows,
        key=lambda row: as_float(row, "N_kinetic_e_ge_1MeV_real", default=0.0),
    )
    peak_ge_1mev = as_float(peak_row, "N_kinetic_e_ge_1MeV_real", default=0.0)
    final_ge_1mev = as_float(final, "N_kinetic_e_ge_1MeV_real", default=0.0)
    estimate = analytic_constant_field_estimate(
        e0_kv_per_m=e0_kv_per_m,
        density_ratio=args.density_ratio,
        field_length_m=args.field_z_max_m - args.field_z_min_m,
    )
    result = {
        "status": "completed",
        "case_id": case_id,
        "e0_kv_per_m": e0_kv_per_m,
        "density_ratio": args.density_ratio,
        "seed_energy_eV": args.seed_energy_eV,
        "macro_count": args.macro_count,
        "injected_real_electrons": injected,
        "field_z_min_m": args.field_z_min_m,
        "field_z_max_m": args.field_z_max_m,
        "analytic_estimate": estimate,
        "peak_kinetic_e_ge_1MeV_real": peak_ge_1mev,
        "peak_multiplication_ge_1MeV": peak_ge_1mev / injected,
        "peak_time_s": as_float(peak_row, "time_s", default=math.nan),
        "final_kinetic_e_ge_1MeV_real": final_ge_1mev,
        "final_multiplication_ge_1MeV": final_ge_1mev / injected,
        "peak_low_energy_e_real": as_float(peak_row, "N_low_e_real", default=math.nan),
        "peak_transport_low_secondary_weight": as_float(
            peak_row,
            "transport_low_secondary_weight",
            default=math.nan,
        ),
        "peak_transport_kinetic_secondary_weight": as_float(
            peak_row,
            "transport_kinetic_secondary_weight",
            default=math.nan,
        ),
        "peak_max_electron_energy_eV": as_float(peak_row, "max_electron_energy_eV", default=math.nan),
        "peak_field_fraction_mean_0_400m_r42m": as_float(
            peak_row,
            "field_fraction_mean_0_400m_r42m",
            default=math.nan,
        ),
        "peak_max_sigma": as_float(peak_row, "max_sigma", default=math.nan),
        "peak_min_tau_m": as_float(peak_row, "min_tau_m", default=math.nan),
        "run_dir": str(run_dir),
        "command": format_command(command),
    }
    write_json(run_dir / "case_summary.json", result)
    return result


def validate_args(args: argparse.Namespace) -> None:
    if args.macro_count <= 0:
        raise SystemExit("--macro-count must be positive")
    if args.injected_real_electrons <= 0.0 or not math.isfinite(args.injected_real_electrons):
        raise SystemExit("--injected-real-electrons must be finite and positive")
    if args.seed_energy_eV <= 0.0 or not math.isfinite(args.seed_energy_eV):
        raise SystemExit("--seed-energy-eV must be finite and positive")
    if args.density_ratio <= 0.0 or not math.isfinite(args.density_ratio):
        raise SystemExit("--density-ratio must be finite and positive")
    if args.field_z_max_m <= args.field_z_min_m:
        raise SystemExit("--field-z-max-m must be greater than --field-z-min-m")
    if args.injection_z_m < 0.0 or args.injection_z_m > args.field_z_max_m:
        raise SystemExit("--injection-z-m must be inside the lower field region")
    if args.dt_s <= 0.0 or args.stop_time_s <= 0.0:
        raise SystemExit("--dt-s and --stop-time-s must be positive")
    if args.max_step <= 0:
        raise SystemExit("--max-step must be positive")
    for value in args.e0_kv_per_m:
        if value <= 0.0 or not math.isfinite(value):
            raise SystemExit(f"invalid --e0-kv-per-m value: {value!r}")


def search(args: argparse.Namespace) -> dict[str, Any]:
    validate_args(args)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    results = [run_case(e0, args) for e0 in sorted(set(args.e0_kv_per_m))]
    rows_path = args.output_dir / "constant_field_density_check_runs.csv"
    fieldnames = [
        "e0_kv_per_m",
        "status",
        "analytic_avalanche_lengths",
        "analytic_multiplication",
        "analytic_lambda_m",
        "peak_multiplication_ge_1MeV",
        "final_multiplication_ge_1MeV",
        "peak_kinetic_e_ge_1MeV_real",
        "final_kinetic_e_ge_1MeV_real",
        "peak_time_s",
        "peak_low_energy_e_real",
        "peak_transport_low_secondary_weight",
        "peak_transport_kinetic_secondary_weight",
        "peak_max_electron_energy_eV",
        "peak_field_fraction_mean_0_400m_r42m",
        "peak_max_sigma",
        "peak_min_tau_m",
        "run_dir",
    ]
    with rows_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for result in results:
            estimate = result["analytic_estimate"]
            writer.writerow(
                {
                    "e0_kv_per_m": result["e0_kv_per_m"],
                    "status": result["status"],
                    "analytic_avalanche_lengths": estimate["predicted_avalanche_lengths"],
                    "analytic_multiplication": estimate["predicted_multiplication"],
                    "analytic_lambda_m": estimate["lambda_m"],
                    "peak_multiplication_ge_1MeV": result["peak_multiplication_ge_1MeV"],
                    "final_multiplication_ge_1MeV": result["final_multiplication_ge_1MeV"],
                    "peak_kinetic_e_ge_1MeV_real": result["peak_kinetic_e_ge_1MeV_real"],
                    "final_kinetic_e_ge_1MeV_real": result["final_kinetic_e_ge_1MeV_real"],
                    "peak_time_s": result["peak_time_s"],
                    "peak_low_energy_e_real": result["peak_low_energy_e_real"],
                    "peak_transport_low_secondary_weight": result[
                        "peak_transport_low_secondary_weight"
                    ],
                    "peak_transport_kinetic_secondary_weight": result[
                        "peak_transport_kinetic_secondary_weight"
                    ],
                    "peak_max_electron_energy_eV": result["peak_max_electron_energy_eV"],
                    "peak_field_fraction_mean_0_400m_r42m": result[
                        "peak_field_fraction_mean_0_400m_r42m"
                    ],
                    "peak_max_sigma": result["peak_max_sigma"],
                    "peak_min_tau_m": result["peak_min_tau_m"],
                    "run_dir": result["run_dir"],
                }
            )
    summary = {
        "status": "passed",
        "scope": "constant_field_density_check",
        "mode": "constant_field_constant_density",
        "density_ratio": args.density_ratio,
        "seed_energy_eV": args.seed_energy_eV,
        "field_region_m": [args.field_z_min_m, args.field_z_max_m],
        "macro_count": args.macro_count,
        "injected_real_electrons": args.injected_real_electrons,
        "summary_csv": str(rows_path),
        "all_results": results,
    }
    write_json(args.output_dir / "constant_field_density_check_summary.json", summary)
    return summary


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--warpx-exe", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--base-input", type=Path, default=DEFAULT_BASE_INPUT)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--launcher", choices=["none", "srun", "mpiexec"], default="none")
    parser.add_argument("--ranks", type=int, default=1)
    parser.add_argument("--cpus-per-rank", type=int, default=1)
    parser.add_argument("--e0-kv-per-m", action="append", type=float)
    parser.add_argument("--density-ratio", type=float, default=0.25)
    parser.add_argument("--seed-energy-eV", type=float, default=1.0e6)
    parser.add_argument("--macro-count", type=int, default=10000)
    parser.add_argument("--injected-real-electrons", type=float, default=10000.0)
    parser.add_argument("--source-radius-m", type=float, default=SOURCE_RADIUS_M)
    parser.add_argument("--injection-z-m", type=float, default=0.0)
    parser.add_argument("--field-z-min-m", type=float, default=0.0)
    parser.add_argument("--field-z-max-m", type=float, default=400.0)
    parser.add_argument("--domain-height-m", type=float, default=3000.0)
    parser.add_argument("--n-cell-r", type=int, default=240)
    parser.add_argument("--n-cell-z", type=int, default=600)
    parser.add_argument("--max-step", type=int, default=668)
    parser.add_argument("--stop-time-s", type=float, default=1.67e-6)
    parser.add_argument("--dt-s", type=float, default=DT_S)
    parser.add_argument("--diag-interval", type=int, default=20)
    args = parser.parse_args()
    if not args.e0_kv_per_m:
        args.e0_kv_per_m = [150.0, 175.0, 200.0, 225.0]
    return args


def main() -> None:
    summary = search(parse_args())
    print(json.dumps({"status": summary["status"], "summary_csv": summary["summary_csv"]}, indent=2))


if __name__ == "__main__":
    main()
