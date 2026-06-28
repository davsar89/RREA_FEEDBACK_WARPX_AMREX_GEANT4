#!/usr/bin/env python3
"""Run a compact one-factor transport-sensitivity matrix for profiled RREA.

This is a diagnostic-only workflow. It enables the C++ debug transport
sensitivity knobs, runs a low-weight profiled case for each one-factor scale,
and writes compact CSV/JSON rankings. It intentionally removes bulky
per-step/video/handoff artifacts after each case.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_WARPX_EXE = (
    ROOT
    / "tmp/profiled_warpx_build_v4local/bin/warpx.rz.NOMPI.OMP.DP.PDP.exe"
)
DEFAULT_OUTPUT_DIR = (
    ROOT / "runs_gourbin_2024/local_v4_transport_sensitivity_matrix_E0_90"
)
CAPTURE_SCRIPT = ROOT / "scripts/run_gourbin_profiled_video_capture.py"


SCALE_SETS: dict[str, list[float]] = {
    "collision_loss": [1.0, 0.75, 0.5, 0.25],
    "hard_moller_mfp": [0.5, 1.0, 2.0, 4.0],
    "hard_moller_energy_loss": [0.25, 0.5, 1.0, 1.5],
    "scattering_theta": [0.25, 0.5, 1.0],
    "electron_wentzel_mfp": [0.5, 1.0, 2.0, 4.0],
    "secondary_excess_energy": [0.5, 1.0, 2.0, 4.0],
}

NEAR_NEUTRAL_SCALE_SETS: dict[str, list[float]] = {
    "collision_loss": [0.9, 1.0, 1.1],
    "hard_moller_mfp": [0.8, 1.0, 1.25],
    "hard_moller_energy_loss": [0.8, 1.0, 1.2],
    "scattering_theta": [0.7, 1.0, 1.3],
    "electron_wentzel_mfp": [0.8, 1.0, 1.25],
    "secondary_excess_energy": [0.8, 1.0, 1.2],
}

CAPTURE_SCALE_ARGS: dict[str, str] = {
    "collision_loss": "gourbin.debug_scale_electron_collision_loss",
    "hard_moller_mfp": "gourbin.debug_scale_hard_moller_mfp",
    "hard_moller_energy_loss": "gourbin.debug_scale_hard_moller_energy_loss",
    "scattering_theta": "gourbin.debug_scale_electron_scattering_theta",
    "electron_wentzel_mfp": "gourbin.debug_scale_electron_wentzel_mfp",
    "secondary_excess_energy": "gourbin.debug_scale_hard_moller_secondary_excess_energy",
}

BULK_DIRS = ["gourbin_diag", "gourbin_video", "fluid_continuation_handoff"]


def scale_tag(value: float) -> str:
    text = f"{value:.6g}".replace("-", "m").replace(".", "p")
    return text


def build_cases(
    *,
    scale_sets: dict[str, list[float]],
    include_duplicate_neutral: bool,
) -> list[dict[str, Any]]:
    cases: list[dict[str, Any]] = [
        {
            "case_id": "baseline_all_scales_1",
            "factor": "baseline",
            "scale": 1.0,
            "scales": {},
        }
    ]
    for factor, values in scale_sets.items():
        for value in values:
            if value == 1.0 and not include_duplicate_neutral:
                continue
            cases.append(
                {
                    "case_id": f"{factor}_scale_{scale_tag(value)}",
                    "factor": factor,
                    "scale": value,
                    "scales": {factor: value},
                }
            )
    return cases


def read_reduced(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def fvalue(row: dict[str, str], key: str, default: float = 0.0) -> float:
    value = row.get(key, "")
    if value == "":
        return default
    try:
        parsed = float(value)
    except ValueError:
        return default
    return parsed if math.isfinite(parsed) else default


def summarize_case(
    *,
    case: dict[str, Any],
    case_dir: Path,
    injected_real_electrons: float,
) -> dict[str, Any]:
    reduced_path = case_dir / "gourbin_reduced.csv"
    rows = read_reduced(reduced_path)
    if not rows:
        raise RuntimeError(f"{reduced_path} has no rows")

    peak_row = max(rows, key=lambda row: fvalue(row, "N_kinetic_e_ge_1MeV_real"))
    final_row = rows[-1]
    peak_real = fvalue(peak_row, "N_kinetic_e_ge_1MeV_real")
    peak_multiplier = peak_real / injected_real_electrons
    final_real = fvalue(final_row, "N_kinetic_e_ge_1MeV_real")
    final_multiplier = final_real / injected_real_electrons
    return {
        "case_id": case["case_id"],
        "factor": case["factor"],
        "scale": case["scale"],
        "output_dir": str(case_dir),
        "status": "completed",
        "peak_N_kinetic_e_ge_1MeV_real": peak_real,
        "peak_multiplier": peak_multiplier,
        "peak_time_s": fvalue(peak_row, "time_s"),
        "final_N_kinetic_e_ge_1MeV_real": final_real,
        "final_multiplier": final_multiplier,
        "max_electron_energy_eV": max(fvalue(row, "max_electron_energy_eV") for row in rows),
        "hard_moller_event_count": max(fvalue(row, "hard_moller_event_count") for row in rows),
        "hard_moller_expected_event_weight": max(
            fvalue(row, "hard_moller_expected_event_weight") for row in rows
        ),
        "hard_moller_sampled_secondary_energy_mean_eV": fvalue(
            final_row,
            "hard_moller_sampled_secondary_energy_mean_eV",
        ),
        "hard_moller_sampled_secondary_energy_max_eV": max(
            fvalue(row, "hard_moller_sampled_secondary_energy_max_eV") for row in rows
        ),
        "restricted_collision_loss_eV": max(
            fvalue(row, "restricted_collision_loss_eV") for row in rows
        ),
        "explicit_hard_moller_energy_loss_eV": max(
            fvalue(row, "explicit_hard_moller_energy_loss_eV") for row in rows
        ),
        "peak_N_low_e_real": max(fvalue(row, "N_low_e_real") for row in rows),
        "peak_N_photon_real": max(fvalue(row, "N_photon_real") for row in rows),
        "peak_N_positron_real": max(fvalue(row, "N_positron_real") for row in rows),
        "manifest_sha256": final_row.get("manifest_sha256", ""),
        "transport_table_class": final_row.get("transport_table_class", ""),
        "debug_transport_sensitivity_active": fvalue(
            final_row,
            "debug_transport_sensitivity_active",
        ),
        "debug_scale_electron_collision_loss": fvalue(
            final_row,
            "debug_scale_electron_collision_loss",
            1.0,
        ),
        "debug_scale_hard_moller_mfp": fvalue(
            final_row,
            "debug_scale_hard_moller_mfp",
            1.0,
        ),
        "debug_scale_hard_moller_energy_loss": fvalue(
            final_row,
            "debug_scale_hard_moller_energy_loss",
            1.0,
        ),
        "debug_scale_electron_scattering_theta": fvalue(
            final_row,
            "debug_scale_electron_scattering_theta",
            1.0,
        ),
        "debug_scale_electron_wentzel_mfp": fvalue(
            final_row,
            "debug_scale_electron_wentzel_mfp",
            1.0,
        ),
        "debug_scale_hard_moller_secondary_excess_energy": fvalue(
            final_row,
            "debug_scale_hard_moller_secondary_excess_energy",
            1.0,
        ),
    }


def write_outputs(output_dir: Path, rows: list[dict[str, Any]], target_multiplier: float) -> None:
    ranked = sorted(rows, key=lambda row: row["peak_multiplier"], reverse=True)
    for rank, row in enumerate(ranked, start=1):
        row["rank_by_peak_multiplier"] = rank
        row["abs_log_multiplier_error_vs_target"] = abs(
            math.log(max(row["peak_multiplier"], 1.0e-300)) - math.log(target_multiplier)
        )

    summary = {
        "status": "completed",
        "target_multiplier": target_multiplier,
        "case_count": len(rows),
        "ranking": ranked,
    }
    json_path = output_dir / "transport_sensitivity_matrix_summary.json"
    json_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    if not ranked:
        return
    csv_path = output_dir / "transport_sensitivity_matrix_summary.csv"
    fieldnames = list(ranked[0].keys())
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(ranked)


def remove_bulk(case_dir: Path) -> None:
    for name in BULK_DIRS:
        shutil.rmtree(case_dir / name, ignore_errors=True)


def run_case(args: argparse.Namespace, case: dict[str, Any]) -> dict[str, Any]:
    case_dir = args.output_dir / case["case_id"]
    case_dir.mkdir(parents=True, exist_ok=True)
    cmd = [
        sys.executable,
        str(CAPTURE_SCRIPT),
        "--warpx-exe",
        str(args.warpx_exe),
        "--output-dir",
        str(case_dir),
        "--video-mode",
        "custom",
        "--e0-peak-kv-per-m",
        f"{args.e0_peak_kv_per_m:.17g}",
        "--macro-count",
        str(args.macro_count),
        "--injected-real-electrons",
        f"{args.injected_real_electrons:.17g}",
        "--cloud-current-closure",
        "0",
        "--stop-time-s",
        f"{args.stop_time_s:.17g}",
        "--early-stop-s",
        f"{args.early_stop_s:.17g}",
        "--diag-interval",
        str(args.diag_interval),
        "--video-nr",
        str(args.video_nr),
        "--video-nz",
        str(args.video_nz),
        "--early-frames",
        str(args.early_frames),
        "--late-frames",
        str(args.late_frames),
        "--video-r-max-m",
        f"{args.video_r_max_m:.17g}",
        "--video-z-max-m",
        f"{args.video_z_max_m:.17g}",
        "--dt-s",
        f"{args.dt_s:.17g}",
        "--extra-warpx-arg",
        "gourbin.debug_transport_sensitivity_enable=1",
    ]
    if args.manifest is not None:
        cmd.extend(["--manifest", str(args.manifest)])
    for factor, value in case["scales"].items():
        cmd.extend([
            "--extra-warpx-arg",
            f"{CAPTURE_SCALE_ARGS[factor]}={value:.17g}",
        ])

    log_path = args.output_dir / f"{case['case_id']}_matrix_runner.log"
    with log_path.open("w", encoding="utf-8") as log:
        log.write(" ".join(cmd) + "\n\n")
        result = subprocess.run(
            cmd,
            cwd=ROOT,
            stdout=log,
            stderr=subprocess.STDOUT,
            text=True,
            check=False,
        )
    if result.returncode != 0:
        remove_bulk(case_dir)
        raise RuntimeError(f"{case['case_id']} failed with exit code {result.returncode}")

    summary = summarize_case(
        case=case,
        case_dir=case_dir,
        injected_real_electrons=args.injected_real_electrons,
    )
    if not args.keep_bulk_outputs:
        remove_bulk(case_dir)
    return summary


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--warpx-exe", type=Path, default=DEFAULT_WARPX_EXE)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--manifest", type=Path)
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--include-duplicate-neutral-cases", action="store_true")
    parser.add_argument("--keep-bulk-outputs", action="store_true")
    parser.add_argument(
        "--scale-preset",
        choices=("broad", "near-neutral"),
        default="broad",
        help="Choose the one-factor scale list. near-neutral uses gentle "
        "perturbations around 1.0 for calibration diagnostics.",
    )
    parser.add_argument("--e0-peak-kv-per-m", type=float, default=90.0)
    parser.add_argument("--macro-count", type=int, default=10000)
    parser.add_argument("--injected-real-electrons", type=float, default=10000.0)
    parser.add_argument("--stop-time-s", type=float, default=4.8e-6)
    parser.add_argument("--early-stop-s", type=float, default=1.0e-6)
    parser.add_argument("--dt-s", type=float, default=2.5e-9)
    parser.add_argument("--diag-interval", type=int, default=10)
    parser.add_argument("--video-nr", type=int, default=64)
    parser.add_argument("--video-nz", type=int, default=128)
    parser.add_argument("--early-frames", type=int, default=3)
    parser.add_argument("--late-frames", type=int, default=2)
    parser.add_argument("--video-r-max-m", type=float, default=300.0)
    parser.add_argument("--video-z-max-m", type=float, default=7000.0)
    parser.add_argument("--target-multiplier", type=float, default=2.687)
    args = parser.parse_args()
    if not args.warpx_exe.exists():
        raise SystemExit(f"WarpX executable not found: {args.warpx_exe}")
    if args.macro_count <= 0 or args.injected_real_electrons <= 0.0:
        raise SystemExit("macro count and injected real electrons must be positive")
    if args.stop_time_s <= 0.0 or args.dt_s <= 0.0:
        raise SystemExit("stop time and dt must be positive")
    if args.diag_interval <= 0:
        raise SystemExit("diag interval must be positive")
    if args.video_nr <= 0 or args.video_nz <= 0:
        raise SystemExit("video grid dimensions must be positive")
    if args.target_multiplier <= 0.0:
        raise SystemExit("target multiplier must be positive")
    return args


def main() -> None:
    args = parse_args()
    if args.output_dir.exists():
        if not args.force:
            raise SystemExit(f"{args.output_dir} exists; pass --force to replace it")
        shutil.rmtree(args.output_dir)
    args.output_dir.mkdir(parents=True)

    rows: list[dict[str, Any]] = []
    scale_sets = (
        NEAR_NEUTRAL_SCALE_SETS
        if args.scale_preset == "near-neutral"
        else SCALE_SETS
    )
    cases = build_cases(
        scale_sets=scale_sets,
        include_duplicate_neutral=args.include_duplicate_neutral_cases,
    )
    for index, case in enumerate(cases, start=1):
        print(f"[{index}/{len(cases)}] {case['case_id']}", flush=True)
        row = run_case(args, case)
        rows.append(row)
        write_outputs(args.output_dir, rows, args.target_multiplier)
        print(
            f"  peak multiplier={row['peak_multiplier']:.6g} "
            f"at t={row['peak_time_s']:.6g} s",
            flush=True,
        )

    write_outputs(args.output_dir, rows, args.target_multiplier)
    print(json.dumps({"status": "completed", "output_dir": str(args.output_dir)}, indent=2))


if __name__ == "__main__":
    main()
