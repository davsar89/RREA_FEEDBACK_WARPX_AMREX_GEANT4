#!/usr/bin/env python3
"""Calibrate the v4 hard-Moller MFP manifest scale for a profiled E0 case.

This is a compact diagnostic tool.  It does not use the runtime debug transport
knobs; instead it writes temporary manifest copies with different
``hard_moller_mfp_scale`` values and runs the normal profiled v4 path.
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
    ROOT / "tmp/profiled_warpx_build_v4local/bin/warpx.rz.NOMPI.OMP.DP.PDP.exe"
)
DEFAULT_MANIFEST = (
    ROOT
    / "gourbin_rrea_mc_pic_v4_full_transport_table_set"
    / "manifest.rrea_mc_pic_v4_full_transport.json"
)
CAPTURE_SCRIPT = ROOT / "scripts/run_gourbin_profiled_video_capture.py"
DEFAULT_OUTPUT = ROOT / "runs_gourbin_2024/local_hard_moller_mfp_scale_calibration_E0_90"
MFP_TABLE = (
    ROOT
    / "gourbin_rrea_mc_pic_v4_full_transport_table_set"
    / "mc_tables/electron_hard_moller_mfp_air.csv"
)
BULK_DIRS = ("gourbin_video", "fluid_continuation_handoff", "gourbin_diag")


def finite_positive(value: float, name: str) -> float:
    if not math.isfinite(value) or value <= 0.0:
        raise argparse.ArgumentTypeError(f"{name} must be finite and positive")
    return value


def load_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def write_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def make_manifest_variant(source: Path, destination: Path, scale: float) -> Path:
    root = source.parent.resolve()
    payload = json.loads(source.read_text(encoding="utf-8"))
    payload["hard_moller_mfp_scale"] = scale
    payload["hard_moller_mfp_scale_status"] = "calibration_candidate_manifest_variant"
    payload["table_variant"] = f"{payload.get('table_variant', 'v4')}_scale_{scale:g}"
    payload["calibration_variant"] = {
        "base_manifest": str(source.resolve()),
        "hard_moller_mfp_scale": scale,
        "path_rewrite": "relative table paths rewritten to absolute paths",
    }

    def rewrite_paths(value: Any) -> Any:
        if isinstance(value, dict):
            out = {}
            for key, item in value.items():
                if key == "path" and isinstance(item, str):
                    p = Path(item)
                    out[key] = str((root / p).resolve()) if not p.is_absolute() else item
                else:
                    out[key] = rewrite_paths(item)
            return out
        if isinstance(value, list):
            return [rewrite_paths(item) for item in value]
        return value

    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(
        json.dumps(rewrite_paths(payload), indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return destination


def peak_row_within_window(rows: list[dict[str, str]], window_end_s: float) -> dict[str, str]:
    if not rows:
        raise RuntimeError("reduced diagnostics are empty")
    candidates = [
        row for row in rows
        if math.isfinite(fvalue(row, "time_s")) and fvalue(row, "time_s") <= window_end_s
    ]
    if not candidates:
        raise RuntimeError("no reduced diagnostic rows fall inside the calibration window")
    return max(candidates, key=lambda row: fvalue(row, "N_kinetic_e_ge_1MeV_real", 0.0))


def fvalue(row: dict[str, str], key: str, default: float = math.nan) -> float:
    try:
        return float(row.get(key, default))
    except (TypeError, ValueError):
        return default


def mfp_audit_rows(scales: list[float]) -> list[dict[str, Any]]:
    if not MFP_TABLE.exists():
        return []
    rows = load_csv(MFP_TABLE)
    energies = (1.0e6, 5.0e6, 1.0e7)
    out: list[dict[str, Any]] = []
    for energy in energies:
        match = min(rows, key=lambda row: abs(float(row["energy_eV"]) - energy))
        mfp = float(match["hard_moller_mfp_m"])
        for scale in scales:
            out.append(
                {
                    "energy_eV": energy,
                    "nearest_table_energy_eV": float(match["energy_eV"]),
                    "hard_moller_mfp_scale": scale,
                    "mfp_stp_m": mfp,
                    "mfp_025stp_m": mfp / 0.25,
                    "mfp_scaled_025stp_m": mfp * scale / 0.25,
                }
            )
    return out


def run_case(args: argparse.Namespace, scale: float) -> dict[str, Any]:
    case_dir = args.output_dir / f"scale_{scale:.6g}".replace(".", "p")
    if case_dir.exists():
        shutil.rmtree(case_dir)
    case_dir.mkdir(parents=True)
    manifest = make_manifest_variant(
        args.manifest,
        args.output_dir / "_calibration_manifests" / f"manifest.scale_{scale:.6g}.json",
        scale,
    )
    command = [
        sys.executable,
        str(CAPTURE_SCRIPT),
        "--warpx-exe",
        str(args.warpx_exe),
        "--output-dir",
        str(case_dir),
        "--manifest",
        str(manifest),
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
        "--early-frames",
        "1",
        "--late-frames",
        "1",
        "--diag-interval",
        str(args.diag_interval),
        "--n-cell-r",
        str(args.n_cell_r),
        "--n-cell-z",
        str(args.n_cell_z),
        "--video-nr",
        "8",
        "--video-nz",
        "8",
    ]
    with (args.output_dir / "_calibration_manifests" / f"command.scale_{scale:.6g}.json").open(
        "w",
        encoding="utf-8",
    ) as stream:
        json.dump({"command": command}, stream, indent=2)
    result = subprocess.run(command, cwd=ROOT, text=True, check=False)
    reduced_path = case_dir / "gourbin_reduced.csv"
    rows = load_csv(reduced_path) if reduced_path.exists() else []
    selected = peak_row_within_window(rows, args.target_time_s) if rows else {}
    injected = args.injected_real_electrons
    n_ge_1mev = fvalue(selected, "N_kinetic_e_ge_1MeV_real", 0.0)
    multiplication = n_ge_1mev / injected if injected > 0.0 else math.nan
    final_row = rows[-1] if rows else {}
    output = {
        "status": "completed" if result.returncode == 0 and rows else "failed",
        "returncode": result.returncode,
        "hard_moller_mfp_scale": scale,
        "case_dir": str(case_dir),
        "calibration_metric": "peak_multiplication_ge_1MeV_within_time_window",
        "target_window_end_s": args.target_time_s,
        "peak_time_s": fvalue(selected, "time_s"),
        "peak_N_kinetic_e_ge_1MeV_real": n_ge_1mev,
        "peak_multiplication_ge_1MeV": multiplication,
        "N_kinetic_e_ge_1MeV_real": n_ge_1mev,
        "multiplication_ge_1MeV": multiplication,
        "target_error": multiplication - args.target_multiplication,
        "target_abs_log_error": abs(math.log(multiplication / args.target_multiplication))
        if multiplication > 0.0 and args.target_multiplication > 0.0
        else math.inf,
        "hard_moller_event_count": fvalue(selected, "hard_moller_event_count", 0.0),
        "hard_moller_event_weight": fvalue(selected, "hard_moller_event_weight", 0.0),
        "hard_moller_expected_event_weight": fvalue(
            selected,
            "hard_moller_expected_event_weight",
            0.0,
        ),
        "max_electron_energy_eV": fvalue(selected, "max_electron_energy_eV", 0.0),
        "hard_moller_mfp_scale_reduced": fvalue(selected, "hard_moller_mfp_scale", math.nan),
        "debug_transport_sensitivity_active": fvalue(
            selected,
            "debug_transport_sensitivity_active",
            math.nan,
        ),
        "final_time_s": fvalue(final_row, "time_s", math.nan),
        "final_multiplication_ge_1MeV": (
            fvalue(final_row, "N_kinetic_e_ge_1MeV_real", 0.0) / injected
            if injected > 0.0 and final_row
            else math.nan
        ),
    }
    if not args.keep_bulk_artifacts:
        for name in BULK_DIRS:
            shutil.rmtree(case_dir / name, ignore_errors=True)
    write_json(case_dir / "calibration_case_summary.json", output)
    return output


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--warpx-exe", type=Path, default=DEFAULT_WARPX_EXE)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--e0-peak-kv-per-m", type=float, default=90.0)
    parser.add_argument(
        "--target-time-s",
        type=float,
        default=5.33e-6,
        help="End of the time window in which peak >=1 MeV multiplication is calibrated.",
    )
    parser.add_argument("--stop-time-s", type=float, default=5.33e-6)
    parser.add_argument("--early-stop-s", type=float, default=1.0e-9)
    parser.add_argument("--target-multiplication", type=float, default=2.67)
    parser.add_argument("--macro-count", type=int, default=10000)
    parser.add_argument("--injected-real-electrons", type=float, default=10000.0)
    parser.add_argument("--diag-interval", type=int, default=10)
    parser.add_argument("--n-cell-r", type=int, default=240)
    parser.add_argument("--n-cell-z", type=int, default=1000)
    parser.add_argument(
        "--scale",
        type=lambda value: finite_positive(float(value), "--scale"),
        action="append",
        default=[],
        help="Candidate hard-Moller MFP scale. May be repeated.",
    )
    parser.add_argument("--keep-bulk-artifacts", action="store_true")
    args = parser.parse_args()
    if not args.scale:
        args.scale = [60.0, 70.0, 80.0, 90.0, 100.0]
    if args.macro_count <= 0:
        raise SystemExit("--macro-count must be positive")
    finite_positive(args.e0_peak_kv_per_m, "--e0-peak-kv-per-m")
    finite_positive(args.target_time_s, "--target-time-s")
    finite_positive(args.stop_time_s, "--stop-time-s")
    finite_positive(args.target_multiplication, "--target-multiplication")
    finite_positive(args.injected_real_electrons, "--injected-real-electrons")
    if args.stop_time_s < args.target_time_s:
        raise SystemExit("--stop-time-s must be at least --target-time-s")
    if args.early_stop_s <= 0.0 or args.early_stop_s >= args.stop_time_s:
        raise SystemExit("--early-stop-s must be in (0, stop_time_s)")
    if args.diag_interval <= 0:
        raise SystemExit("--diag-interval must be positive")
    if not args.warpx_exe.exists():
        raise SystemExit(f"WarpX executable not found: {args.warpx_exe}")
    if not args.manifest.exists():
        raise SystemExit(f"manifest not found: {args.manifest}")
    return args


def main() -> None:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    audit = mfp_audit_rows(args.scale)
    write_csv(args.output_dir / "hard_moller_mfp_scale_audit.csv", audit)
    results = [run_case(args, scale) for scale in args.scale]
    write_csv(args.output_dir / "hard_moller_mfp_scale_calibration.csv", results)
    completed = [row for row in results if row["status"] == "completed"]
    best = min(
        completed,
        key=lambda row: row["target_abs_log_error"],
        default=None,
    )
    summary = {
        "status": "passed" if best is not None else "failed",
        "e0_peak_kv_per_m": args.e0_peak_kv_per_m,
        "calibration_metric": "peak_multiplication_ge_1MeV_within_time_window",
        "target_window_end_s": args.target_time_s,
        "target_multiplication": args.target_multiplication,
        "best": best,
        "results": results,
        "mfp_audit_csv": str(args.output_dir / "hard_moller_mfp_scale_audit.csv"),
        "calibration_csv": str(args.output_dir / "hard_moller_mfp_scale_calibration.csv"),
    }
    write_json(args.output_dir / "hard_moller_mfp_scale_calibration_summary.json", summary)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
