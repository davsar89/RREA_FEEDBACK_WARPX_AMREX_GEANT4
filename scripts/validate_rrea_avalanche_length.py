#!/usr/bin/env python3
"""T4 physics benchmark: constant-field avalanche multiplication at scales = 1.

Runs the existing constant-field/constant-density diagnostic
(``run_rrea_constant_field_density_check.py``) against a DERIVED v4
manifest in which the three calibration scales are reset to 1.0
(hard_moller_mfp_scale, electron_collision_loss_scale,
electron_scattering_theta_scale), then compares the measured multiplication
of the >= 1 MeV population against the Coleman-Dwyer analytic estimate

    M = exp( L / lambda ),   lambda = 7300 kV / (E - 276 kV/m * rho_ratio)

that the diagnostic itself computes.  Acceptance: ln(M_measured) within
--lambda-tolerance (default 25%) of ln(M_analytic) for every field value.
This is a *validation* (the physics must land near the analytic estimate
without tuning), not a calibration.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_MANIFEST = (
    ROOT
    / "rrea_transport_tables/manifest.json"
)
DEFAULT_OUTPUT = ROOT / "runs_rrea/fix_validation_avalanche_length"
RUNNER = ROOT / "scripts/run_rrea_constant_field_density_check.py"

UNIT_SCALES = {
    "hard_moller_mfp_scale": 1.0,
    "electron_collision_loss_scale": 1.0,
    "electron_scattering_theta_scale": 1.0,
}


def make_unit_scale_manifest(source: Path, destination: Path) -> Path:
    root = source.parent.resolve()
    payload = json.loads(source.read_text(encoding="utf-8"))
    for key, value in UNIT_SCALES.items():
        payload[key] = value
        payload[f"{key}_status"] = "physical_default_fix_validation_variant"
    payload["table_variant"] = f"{payload.get('table_variant', 'v4')}_unit_scales"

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


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--warpx-exe", type=Path, required=True)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument(
        "--e0-kv-per-m",
        action="append",
        type=float,
        help="field values to test (default: 100, 120, 150)",
    )
    parser.add_argument("--density-ratio", type=float, default=0.25)
    parser.add_argument("--macro-count", type=int, default=4000)
    parser.add_argument("--lambda-tolerance", type=float, default=0.25)
    parser.add_argument("--cpus-per-rank", type=int, default=2)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    e0_values = args.e0_kv_per_m or [100.0, 120.0, 150.0]
    args.output_dir.mkdir(parents=True, exist_ok=True)
    manifest_variant = make_unit_scale_manifest(
        args.manifest,
        args.output_dir / "manifest_unit_scales.json",
    )

    command = [
        sys.executable,
        str(RUNNER),
        "--warpx-exe",
        str(args.warpx_exe),
        "--manifest",
        str(manifest_variant),
        "--output-dir",
        str(args.output_dir / "cases"),
        "--density-ratio",
        f"{args.density_ratio:.17g}",
        "--macro-count",
        str(args.macro_count),
        "--injected-real-electrons",
        f"{float(args.macro_count):.17g}",
        "--cpus-per-rank",
        str(args.cpus_per_rank),
    ]
    for e0 in e0_values:
        command.extend(["--e0-kv-per-m", f"{e0:.17g}"])
    env = os.environ.copy()
    result = subprocess.run(command, cwd=ROOT, env=env, check=False)
    if result.returncode != 0:
        raise SystemExit(f"constant-field runner failed with exit {result.returncode}")

    failures = []
    report = []
    for summary_path in sorted((args.output_dir / "cases").glob("*/case_summary.json")):
        case = json.loads(summary_path.read_text(encoding="utf-8"))
        analytic = case.get("analytic_estimate", {})
        predicted_lengths = analytic.get("predicted_avalanche_lengths")
        measured_m = case.get("peak_multiplication_ge_1MeV")
        if predicted_lengths is None or not measured_m or measured_m <= 0.0:
            failures.append(f"{summary_path.parent.name}: missing analytic/measured values")
            continue
        measured_lengths = math.log(measured_m)
        entry = {
            "case": summary_path.parent.name,
            "e0_kv_per_m": case.get("e0_kv_per_m"),
            "analytic_avalanche_lengths": predicted_lengths,
            "measured_ln_multiplication": measured_lengths,
            "measured_multiplication": measured_m,
        }
        if predicted_lengths > 0.0:
            rel = abs(measured_lengths - predicted_lengths) / predicted_lengths
            entry["relative_error"] = rel
            entry["passed"] = rel <= args.lambda_tolerance
            if not entry["passed"]:
                failures.append(
                    f"{summary_path.parent.name}: ln(M)={measured_lengths:.3f} vs "
                    f"analytic {predicted_lengths:.3f} (rel {rel:.3f})"
                )
        report.append(entry)

    summary = {
        "validation": "avalanche_length_unit_scales",
        "lambda_tolerance": args.lambda_tolerance,
        "cases": report,
        "failures": failures,
        "passed": bool(report) and not failures,
    }
    (args.output_dir / "avalanche_length_summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    for entry in report:
        status = "PASS" if entry.get("passed") else "FAIL"
        print(
            f"E0={entry['e0_kv_per_m']} kV/m: ln(M) measured {entry['measured_ln_multiplication']:.3f} "
            f"vs analytic {entry['analytic_avalanche_lengths']:.3f} [{status}]"
        )
    if failures or not report:
        raise SystemExit("avalanche-length validation FAILED")
    print("avalanche-length validation passed")


if __name__ == "__main__":
    main()
