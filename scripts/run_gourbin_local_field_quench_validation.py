#!/usr/bin/env python3
"""Run local Gourbin field-quench validation with prescribed low-energy density."""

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
DEFAULT_INPUT = ROOT / "cases/gourbin_2024/amrex_smoke/gourbin_local_quench/inputs"
DEFAULT_SCHEDULE = (
    ROOT / "cases/gourbin_2024/amrex_smoke/gourbin_local_quench/empty_seed_schedule.csv"
)
DEFAULT_OUTPUT = ROOT / "runs_gourbin_2024/local_field_quench_validation"
QE_C = 1.602176634e-19
EPS0 = 8.8541878128e-12
ELECTRON_MOBILITY_M2_V_S = 0.1
DEFAULT_DT_S = 2.5e-9
DEFAULT_STEPS = 20
TEST_DENSITIES_M3 = [1.0e13, 1.0e14, 1.0e15]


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
    try:
        return float(row.get(key, "") or default)
    except ValueError as exc:
        raise SystemExit(f"invalid numeric diagnostic {key}={row.get(key)!r}") from exc


def expected_backward_euler_fraction(ne_low_m3: float, steps: int, dt_s: float) -> float:
    sigma = QE_C * ELECTRON_MOBILITY_M2_V_S * ne_low_m3
    return (1.0 / (1.0 + sigma * dt_s / EPS0)) ** steps


def run_density(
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
) -> dict[str, Any]:
    run_dir = output_dir / f"ne_{density:.0e}_r{ranks}"
    if run_dir.exists():
        shutil.rmtree(run_dir)
    run_dir.mkdir(parents=True)
    gourbin_output = run_dir / "gourbin_output"
    command = [
        *launcher_prefix(launcher, ranks, cpus_per_rank),
        str(warpx_exe),
        str(input_path),
        f"max_step={max_step}",
        f"warpx.const_dt={dt_s:.17g}",
        f"stop_time={max_step * dt_s:.17g}",
        f"gourbin.debug_uniform_ne_low_m3={density:.17g}",
        f"gourbin.seed_schedule_path={schedule}",
        f"rrea_electrons.source_schedule_file={schedule}",
        f"gourbin.output_dir={gourbin_output}",
    ]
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
    (run_dir / "command.json").write_text(json.dumps(command, indent=2) + "\n", encoding="utf-8")
    if result.returncode != 0:
        raise SystemExit(f"uniform ne={density:.3e}: WarpX failed; see {run_dir}")

    stdout_text = (run_dir / "stdout.txt").read_text(encoding="utf-8", errors="replace")
    for token in [
        "Gourbin RREA coupling initialized: implicit conductivity Poisson",
        "Gourbin RREA replacing WarpX electrostatic Poisson",
    ]:
        if token not in stdout_text:
            raise SystemExit(f"uniform ne={density:.3e}: missing log token {token!r}")

    rows = read_reduced(gourbin_output / "gourbin_reduced.csv")
    final = rows[-1]
    observed = as_float(final, "cloud_abs_e_fraction")
    expected = expected_backward_euler_fraction(density, max_step, dt_s)
    abs_error = abs(observed - expected)
    rel_error = abs_error / max(abs(expected), 1.0e-30)
    if rel_error > 1.0e-2:
        raise SystemExit(
            f"uniform ne={density:.3e}: relaxation mismatch observed={observed} "
            f"expected={expected} rel_error={rel_error}"
        )
    if int(as_float(final, "cloud_current_closure_count", default=0.0)) <= 0:
        raise SystemExit(f"uniform ne={density:.3e}: cloud closure counter did not increment")
    for key in [
        "source_low_electron_relative_error",
        "source_positive_ion_relative_error",
        "source_direct_negative_ion_relative_error",
        "ionization_event_relative_error",
        "rho_fluid_charge_balance_relative_error",
    ]:
        if key in final and as_float(final, key) > 1.0e-8:
            raise SystemExit(f"uniform ne={density:.3e}: {key} exceeds 1e-8")
    return {
        "density_m3": density,
        "run_dir": workspace_path(run_dir),
        "gourbin_output": workspace_path(gourbin_output),
        "observed_cloud_abs_e_fraction": observed,
        "expected_cloud_abs_e_fraction": expected,
        "relative_error": rel_error,
        "final_row": final,
    }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--warpx-exe", type=Path, required=True)
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--schedule", type=Path, default=DEFAULT_SCHEDULE)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--launcher", choices=["none", "srun", "mpiexec"], default="none")
    parser.add_argument("--ranks", type=int, default=1)
    parser.add_argument("--cpus-per-rank", type=int, default=1)
    parser.add_argument("--max-step", type=int, default=DEFAULT_STEPS)
    parser.add_argument("--dt-s", type=float, default=DEFAULT_DT_S)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    results = [
        run_density(
            density=density,
            warpx_exe=args.warpx_exe,
            input_path=args.input,
            schedule=args.schedule,
            output_dir=args.output_dir,
            launcher=args.launcher,
            ranks=args.ranks,
            cpus_per_rank=args.cpus_per_rank,
            max_step=args.max_step,
            dt_s=args.dt_s,
        )
        for density in TEST_DENSITIES_M3
    ]
    summary = {
        "status": "passed",
        "scope": "local_field_quench_validation_not_final_production",
        "acceptance": "cloud_abs_e_fraction matches backward-Euler Maxwell relaxation within 1%",
        "densities_m3": TEST_DENSITIES_M3,
        "results": results,
    }
    summary_path = args.output_dir / "local_field_quench_validation_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"local_field_quench_validation passed output={workspace_path(summary_path)}")


if __name__ == "__main__":
    main()
