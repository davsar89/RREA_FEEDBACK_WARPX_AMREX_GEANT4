#!/usr/bin/env python3
"""Run deterministic v3 photon-feedback smoke modes with a Gourbin WarpX build."""

from __future__ import annotations

import argparse
import csv
import json
import os
import shutil
import subprocess
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_INPUT = (
    ROOT / "cases" / "gourbin_2024" / "amrex_smoke" / "gourbin_v3_photon_feedback" / "inputs"
)
DEFAULT_SCHEDULE = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "amrex_smoke"
    / "gourbin_v3_photon_feedback"
    / "one_seed_schedule.csv"
)
DEFAULT_OUTPUT = ROOT / "runs_gourbin_2024" / "v3_photon_feedback_smoke"
V3_MODES = [
    "brems_photon_creation",
    "compton_recoil_electron",
    "compton_scattered_photon_survives",
    "photoelectric_low_energy_deposit",
    "photoelectric_kinetic_electron",
    "pair_production_electron_positron",
    "photon_below_cutoff_deposit",
    "positron_transport_and_thermalization",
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


def read_reduced(path: Path) -> dict[str, str]:
    if not path.exists():
        raise SystemExit(f"missing reduced diagnostics: {path}")
    rows = list(csv.DictReader(path.open(newline="", encoding="utf-8")))
    if not rows:
        raise SystemExit(f"empty reduced diagnostics: {path}")
    return rows[-1]


def as_float(row: dict[str, str], key: str) -> float:
    try:
        return float(row.get(key, "0") or "0")
    except ValueError as exc:
        raise SystemExit(f"invalid numeric diagnostic {key}={row.get(key)!r}") from exc


def run_mode(
    *,
    mode: str,
    warpx_exe: Path,
    input_path: Path,
    schedule: Path,
    output_dir: Path,
    launcher: str,
    ranks: int,
    cpus_per_rank: int,
) -> dict[str, Any]:
    run_dir = output_dir / f"{mode}_r{ranks}"
    if run_dir.exists():
        shutil.rmtree(run_dir)
    run_dir.mkdir(parents=True)
    gourbin_output = run_dir / "gourbin_output"
    command = [
        *launcher_prefix(launcher, ranks, cpus_per_rank),
        str(warpx_exe),
        str(input_path),
        f"gourbin.transport_test_mode={mode}",
        f"gourbin.seed_schedule_path={schedule}",
        f"rrea_electrons.source_schedule_file={schedule}",
        f"gourbin.output_dir={gourbin_output}",
    ]
    env = os.environ.copy()
    if cpus_per_rank > 0:
        env["OMP_NUM_THREADS"] = str(cpus_per_rank)

    stdout_path = run_dir / "stdout.txt"
    stderr_path = run_dir / "stderr.txt"
    with stdout_path.open("w", encoding="utf-8") as stdout, stderr_path.open(
        "w",
        encoding="utf-8",
    ) as stderr:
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
        raise SystemExit(f"{mode}: WarpX failed with exit code {result.returncode}; see {run_dir}")

    stdout_text = stdout_path.read_text(encoding="utf-8", errors="replace")
    for token in [
        "Gourbin RREA coupling initialized: implicit conductivity Poisson",
        "Gourbin RREA replacing WarpX electrostatic Poisson",
    ]:
        if token not in stdout_text:
            raise SystemExit(f"{mode}: missing log token {token!r}")
    row = read_reduced(gourbin_output / "gourbin_reduced.csv")
    return {
        "mode": mode,
        "ranks": ranks,
        "run_dir": workspace_path(run_dir),
        "gourbin_output": workspace_path(gourbin_output),
        "reduced": row,
    }


def require_mode_counters(result: dict[str, Any]) -> None:
    mode = result["mode"]
    row = result["reduced"]
    if int(as_float(row, "poisson_replaced_count")) <= 0:
        raise SystemExit(f"{mode}: poisson replacement counter did not increment")
    if row.get("table_manifest_sha256", "") == "":
        raise SystemExit(f"{mode}: missing manifest SHA")
    if as_float(row, "photon_feedback_enabled") != 1.0:
        raise SystemExit(f"{mode}: photon_feedback_enabled diagnostic is not 1")
    for key in [
        "source_low_electron_relative_error",
        "source_positive_ion_relative_error",
        "source_direct_negative_ion_relative_error",
        "ionization_event_relative_error",
        "rho_fluid_charge_balance_relative_error",
    ]:
        if key in row and as_float(row, key) > 1.0e-8:
            raise SystemExit(f"{mode}: {key} exceeds 1e-8")

    checks = {
        "brems_photon_creation": ("photon_created_weight",),
        "compton_recoil_electron": ("compton_interaction_weight", "kinetic_secondary_weight"),
        "compton_scattered_photon_survives": ("compton_interaction_weight", "photon_created_weight"),
        "photoelectric_low_energy_deposit": ("photoelectric_interaction_weight", "transport_low_secondary_weight"),
        "photoelectric_kinetic_electron": ("photoelectric_interaction_weight", "kinetic_secondary_weight"),
        "pair_production_electron_positron": ("pair_production_weight", "positron_created_weight"),
        "photon_below_cutoff_deposit": ("photon_interaction_weight", "transport_low_secondary_weight"),
        "positron_transport_and_thermalization": ("positron_created_weight", "positron_thermalized_count"),
    }
    for key in checks[mode]:
        if as_float(row, key) <= 0.0:
            raise SystemExit(f"{mode}: expected positive {key}")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--warpx-exe", type=Path, required=True)
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--schedule", type=Path, default=DEFAULT_SCHEDULE)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--launcher", choices=["none", "srun", "mpiexec"], default="none")
    parser.add_argument("--ranks", type=int, default=1)
    parser.add_argument("--cpus-per-rank", type=int, default=1)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    results = [
        run_mode(
            mode=mode,
            warpx_exe=args.warpx_exe,
            input_path=args.input,
            schedule=args.schedule,
            output_dir=args.output_dir,
            launcher=args.launcher,
            ranks=args.ranks,
            cpus_per_rank=args.cpus_per_rank,
        )
        for mode in V3_MODES
    ]
    for result in results:
        require_mode_counters(result)
    payload = {
        "status": "passed",
        "scope": "v3_photon_feedback_smoke_not_final_production",
        "modes": results,
    }
    summary = args.output_dir / "v3_photon_feedback_smoke_summary.json"
    summary.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"v3_photon_feedback_smoke passed output={workspace_path(summary)}")


if __name__ == "__main__":
    main()
