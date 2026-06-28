#!/usr/bin/env python3
"""Run tiny Milestone C transport smoke cases with a Gourbin-enabled WarpX build."""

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
DEFAULT_INPUT = ROOT / "cases" / "gourbin_2024" / "amrex_smoke" / "gourbin_transport" / "inputs"
DEFAULT_SCHEDULE = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "amrex_smoke"
    / "gourbin_transport"
    / "one_seed_schedule.csv"
)
DEFAULT_OUTPUT = ROOT / "runs_gourbin_2024" / "milestone_c_transport_smoke"
MODES = [
    "above_cutoff",
    "below_cutoff",
    "bremsstrahlung",
    "photon_interaction",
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
    run_dir = output_dir / mode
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
        raise SystemExit(f"{mode} failed with exit code {result.returncode}; see {run_dir}")

    stdout_text = stdout_path.read_text(encoding="utf-8", errors="replace")
    required_logs = [
        "Gourbin RREA coupling initialized: implicit conductivity Poisson",
        "Gourbin RREA replacing WarpX electrostatic Poisson",
    ]
    for token in required_logs:
        if token not in stdout_text:
            raise SystemExit(f"{mode}: missing log token {token!r}")

    reduced = read_reduced(gourbin_output / "gourbin_reduced.csv")
    return {
        "mode": mode,
        "run_dir": workspace_path(run_dir),
        "gourbin_output": workspace_path(gourbin_output),
        "reduced": reduced,
    }


def require_mode_counters(result: dict[str, Any]) -> None:
    mode = result["mode"]
    row = result["reduced"]
    injected = int(float(row["injected_macro_count"]))
    if injected != 1:
        raise SystemExit(f"{mode}: expected one injected seed, got {injected}")
    if int(float(row["poisson_replaced_count"])) <= 0:
        raise SystemExit(f"{mode}: poisson replacement counter did not increment")
    if row.get("table_manifest_sha256", "") == "":
        raise SystemExit(f"{mode}: missing table manifest SHA in reduced diagnostics")
    kinetic = float(row.get("kinetic_secondary_weight", "0"))
    photons = float(row.get("photon_created_weight", "0"))
    photon_interactions = float(row.get("photon_interaction_weight", "0"))
    low = float(row.get("transport_low_secondary_weight", "0"))
    ions = float(row.get("total_S_positive_ion", "0"))
    if mode == "above_cutoff" and kinetic <= 0.0:
        raise SystemExit("above_cutoff: expected kinetic secondary weight")
    if mode == "below_cutoff" and (low <= 0.0 or ions <= 0.0):
        raise SystemExit("below_cutoff: expected low electron and positive ion source")
    if mode == "bremsstrahlung" and photons <= 0.0:
        raise SystemExit("bremsstrahlung: expected photon creation")
    if mode == "photon_interaction" and photon_interactions <= 0.0:
        raise SystemExit("photon_interaction: expected photon interaction counter")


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
        for mode in MODES
    ]
    for result in results:
        require_mode_counters(result)
    payload = {
        "status": "passed",
        "scope": "milestone_c_transport_smoke_not_final_production",
        "modes": results,
    }
    summary = args.output_dir / "milestone_c_transport_smoke_summary.json"
    summary.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"milestone_c_transport_smoke passed output={workspace_path(summary)}")


if __name__ == "__main__":
    main()
