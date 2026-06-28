#!/usr/bin/env python3
"""Run Milestone B native WarpX/Gourbin hardening checks.

This harness expects a source-built WarpX RZ executable with the Gourbin overlay.
It runs only tiny deterministic smoke cases.  It does not launch final Gourbin
production cases and it does not certify table-driven RREA physics.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import shutil
import subprocess
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_INPUT = ROOT / "cases" / "gourbin_2024" / "amrex_smoke" / "gourbin_enabled" / "inputs"
DEFAULT_SCHEDULE = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "amrex_smoke"
    / "gourbin_enabled"
    / "three_seed_schedule.csv"
)
DEFAULT_OUTPUT = ROOT / "runs_gourbin_2024" / "milestone_b_hardening"

EXPECTED_MACROS = 3
EXPECTED_WEIGHT = 6.0e6
SEED_LOG_RE = re.compile(
    r"Gourbin RREA injected native seeds: .*?"
    r"injected_macro_count=(?P<macro>[0-9]+), "
    r"injected_physical_weight=(?P<weight>[-+0-9.eE]+), "
    r"native_[A-Za-z0-9_]+_count=(?P<native>[0-9]+)"
)


def workspace_path(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(ROOT)).replace("\\", "/")
    except (OSError, ValueError):
        return str(path)


def parse_ranks(text: str) -> list[int]:
    ranks = [int(part.strip()) for part in text.split(",") if part.strip()]
    if not ranks or any(rank <= 0 for rank in ranks):
        raise argparse.ArgumentTypeError("ranks must be a comma-separated list of positive integers")
    return ranks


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


def parse_seed_log(
    stdout_text: str,
    label: str,
    *,
    required: bool,
) -> dict[str, float] | None:
    matches = list(SEED_LOG_RE.finditer(stdout_text))
    if not matches:
        if not required:
            return None
        raise SystemExit(f"{label}: missing native seed injection log line")
    match = matches[-1]
    return {
        "injected_macro_count": float(match.group("macro")),
        "injected_physical_weight": float(match.group("weight")),
        "native_particle_count": float(match.group("native")),
    }


def latest_checkpoint(run_dir: Path) -> Path:
    candidates = [
        path
        for path in (run_dir / "checkpoints").glob("chk*")
        if path.is_dir() and ((path / "Header").exists() or (path / "WarpXHeader").exists())
    ]
    if not candidates:
        candidates = [
            path
            for path in run_dir.glob("chk*")
            if path.is_dir() and ((path / "Header").exists() or (path / "WarpXHeader").exists())
        ]
    if not candidates:
        raise SystemExit(f"no WarpX checkpoint found under {run_dir}")
    return sorted(candidates)[-1]


def run_case(
    *,
    label: str,
    warpx_exe: Path,
    input_path: Path,
    schedule: Path,
    output_dir: Path,
    launcher: str,
    ranks: int,
    cpus_per_rank: int,
    extra_args: list[str],
    require_reduced: bool = True,
    require_seed_log: bool = True,
) -> dict[str, Any]:
    run_dir = output_dir / label
    if run_dir.exists():
        shutil.rmtree(run_dir)
    run_dir.mkdir(parents=True)

    gourbin_output = run_dir / "gourbin_output"
    command = [
        *launcher_prefix(launcher, ranks, cpus_per_rank),
        str(warpx_exe),
        str(input_path),
        f"gourbin.seed_schedule_path={schedule}",
        f"rrea_electrons.source_schedule_file={schedule}",
        f"gourbin.output_dir={gourbin_output}",
        *extra_args,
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
            cwd=run_dir,
            env=env,
            text=True,
            stdout=stdout,
            stderr=stderr,
            check=False,
        )
    (run_dir / "command.json").write_text(json.dumps(command, indent=2) + "\n", encoding="utf-8")
    if result.returncode != 0:
        raise SystemExit(f"{label} failed with exit code {result.returncode}; see {run_dir}")

    stdout_text = stdout_path.read_text(encoding="utf-8", errors="replace")
    reduced_path = gourbin_output / "gourbin_reduced.csv"
    reduced = read_reduced(reduced_path) if require_reduced else None
    seed_log = parse_seed_log(stdout_text, label, required=require_seed_log)
    return {
        "label": label,
        "run_dir": workspace_path(run_dir),
        "gourbin_output": workspace_path(gourbin_output),
        "reduced": reduced,
        "seed_log": seed_log,
        "stdout_contains_native_count": "native_rrea_electrons_count=3" in stdout_text,
    }


def require_seed_counts(result: dict[str, Any], label: str) -> None:
    source = result["reduced"] or result["seed_log"]
    if source is None:
        raise SystemExit(f"{label}: missing reduced diagnostics and seed log")
    macro_count = int(float(source["injected_macro_count"]))
    physical_weight = float(source["injected_physical_weight"])
    if result["reduced"] and "native_seed_particle_count" in result["reduced"]:
        native_count = int(float(result["reduced"]["native_seed_particle_count"]))
    elif result["seed_log"]:
        native_count = int(float(result["seed_log"]["native_particle_count"]))
    else:
        raise SystemExit(f"{label}: missing native particle count")
    if macro_count != EXPECTED_MACROS:
        raise SystemExit(f"{label}: expected {EXPECTED_MACROS} macros, got {macro_count}")
    if abs(physical_weight - EXPECTED_WEIGHT) > 0.5:
        raise SystemExit(f"{label}: expected weight {EXPECTED_WEIGHT}, got {physical_weight}")
    if native_count != EXPECTED_MACROS:
        raise SystemExit(f"{label}: expected {EXPECTED_MACROS} native particles, got {native_count}")
    if result["seed_log"] and not result["stdout_contains_native_count"]:
        raise SystemExit(f"{label}: missing native_rrea_electrons_count=3 log line")


def comparable_restart_fields(row: dict[str, str]) -> dict[str, float]:
    keys = [
        "injected_macro_count",
        "native_seed_particle_count",
        "injected_physical_weight",
        "next_seed_event",
        "hook_call_count",
        "poisson_replaced_count",
        "total_ne_low",
        "total_n_pos",
        "total_n_neg",
        "total_rho_fluid",
        "max_sigma",
        "rho_pic_old_sum",
        "div_j_pic_sum",
    ]
    return {key: float(row[key]) for key in keys if key in row}


def require_restart_match(continuous: dict[str, Any], restarted: dict[str, Any]) -> None:
    lhs = comparable_restart_fields(continuous["reduced"])
    rhs = comparable_restart_fields(restarted["reduced"])
    if lhs.keys() != rhs.keys():
        raise SystemExit("restart comparison fields differ")
    failures: list[str] = []
    for key in lhs:
        scale = max(abs(lhs[key]), abs(rhs[key]), 1.0)
        if abs(lhs[key] - rhs[key]) > 1.0e-12 * scale:
            failures.append(f"{key}: continuous={lhs[key]} restarted={rhs[key]}")
    if failures:
        raise SystemExit("restart equivalence failed: " + "; ".join(failures))


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--warpx-exe", required=True, type=Path)
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--schedule", type=Path, default=DEFAULT_SCHEDULE)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--launcher", choices=["none", "mpiexec", "srun"], default="mpiexec")
    parser.add_argument("--cpus-per-rank", type=int, default=0)
    parser.add_argument("--ranks", type=parse_ranks, default=parse_ranks("1,2,4"))
    parser.add_argument("--skip-mpi", action="store_true")
    parser.add_argument("--skip-restart", action="store_true")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    warpx_exe = args.warpx_exe.resolve()
    input_path = args.input.resolve()
    schedule = args.schedule.resolve()
    output_dir = args.output_dir.resolve()
    if not warpx_exe.exists():
        raise SystemExit(f"missing WarpX executable: {warpx_exe}")
    if not input_path.exists():
        raise SystemExit(f"missing smoke input: {input_path}")
    if not schedule.exists():
        raise SystemExit(f"missing seed schedule: {schedule}")
    output_dir.mkdir(parents=True, exist_ok=True)

    report: dict[str, Any] = {
        "status": "started",
        "scope": "milestone_b_hardening_not_final_physics",
        "warpx_exe": str(warpx_exe),
        "input": workspace_path(input_path),
        "schedule": workspace_path(schedule),
        "launcher": args.launcher,
        "mpi_seed_uniqueness": [],
        "restart_equivalence": None,
        "adapter_layout": None,
    }

    if not args.skip_mpi:
        for ranks in args.ranks:
            result = run_case(
                label=f"mpi_seed_ranks_{ranks}",
                warpx_exe=warpx_exe,
                input_path=input_path,
                schedule=schedule,
                output_dir=output_dir,
                launcher=args.launcher,
                ranks=ranks,
                cpus_per_rank=args.cpus_per_rank,
                extra_args=[
                    "max_step=1",
                    "gourbin.replace_warpx_poisson=0",
                    "gourbin.fixed_ionization_source_weight=0",
                ],
                require_reduced=False,
            )
            require_seed_counts(result, f"mpi ranks {ranks}")
            result["mode"] = "native_seed_uniqueness_without_gourbin_poisson_replacement"
            report["mpi_seed_uniqueness"].append(result)

    if not args.skip_restart:
        continuous = run_case(
            label="restart_continuous_4",
            warpx_exe=warpx_exe,
            input_path=input_path,
            schedule=schedule,
            output_dir=output_dir,
            launcher=args.launcher,
            ranks=1,
            cpus_per_rank=args.cpus_per_rank,
            extra_args=["max_step=4", "stop_time=4.0e-9", "gourbin.diag_interval=1"],
        )
        first = run_case(
            label="restart_first_2",
            warpx_exe=warpx_exe,
            input_path=input_path,
            schedule=schedule,
            output_dir=output_dir,
            launcher=args.launcher,
            ranks=1,
            cpus_per_rank=args.cpus_per_rank,
            extra_args=[
                "max_step=2",
                "stop_time=2.0e-9",
                "gourbin.diag_interval=1",
                "diagnostics.diags_names=chk",
                "chk.intervals=2",
                "chk.diag_type=Full",
                "chk.format=checkpoint",
                f"chk.file_prefix={output_dir / 'restart_first_2' / 'checkpoints' / 'chk'}",
            ],
        )
        checkpoint = latest_checkpoint(output_dir / "restart_first_2")
        restarted = run_case(
            label="restart_second_to_4",
            warpx_exe=warpx_exe,
            input_path=input_path,
            schedule=schedule,
            output_dir=output_dir,
            launcher=args.launcher,
            ranks=1,
            cpus_per_rank=args.cpus_per_rank,
            extra_args=[
                "max_step=4",
                "stop_time=4.0e-9",
                "gourbin.diag_interval=1",
                f"amr.restart={checkpoint}",
            ],
            require_seed_log=False,
        )
        require_seed_counts(continuous, "restart continuous")
        require_seed_counts(restarted, "restart restarted")
        require_restart_match(continuous, restarted)
        report["restart_equivalence"] = {
            "continuous": continuous,
            "first": first,
            "checkpoint": str(checkpoint),
            "restarted": restarted,
        }

    adapter = run_case(
        label="forced_field_adapters",
        warpx_exe=warpx_exe,
        input_path=input_path,
        schedule=schedule,
        output_dir=output_dir,
        launcher=args.launcher,
        ranks=1,
        cpus_per_rank=args.cpus_per_rank,
        extra_args=[
            "max_step=1",
            "gourbin.diag_interval=1",
            "gourbin.force_field_adapters=1",
        ],
    )
    require_seed_counts(adapter, "forced field adapters")
    row = adapter["reduced"]
    if int(float(row.get("poisson_replaced_count", "0"))) <= 0:
        raise SystemExit("forced field adapter run did not replace Poisson")
    report["adapter_layout"] = adapter

    report["status"] = "passed"
    report_path = output_dir / "milestone_b_hardening_report.json"
    report_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"Milestone B hardening passed: {workspace_path(report_path)}")


if __name__ == "__main__":
    main()
