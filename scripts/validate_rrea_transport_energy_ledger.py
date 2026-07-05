#!/usr/bin/env python3
"""Validate per-step transport energy-ledger closure (T5).

Runs a short constant-field case with ``rrea.debug_transport_energy_ledger``
enabled and asserts, for every RREA_TRANSPORT_ENERGY_LEDGER line, the
single-counted continuous-energy identity

    kinetic_after_continuous == max(0, kinetic_before_continuous - drag_loss)

i.e. the transport's continuous update contains losses only (the WarpX pusher
owns field work; the ledger's field_work column is informational).  It also
checks that discrete channels only remove energy:

    kinetic_final <= kinetic_after_continuous (+ rounding tolerance).

Pre-fix builds fail the first identity because field work was added in the
transport update as well as in the pusher.
"""

from __future__ import annotations

import argparse
import math
import os
import shutil
import subprocess
from pathlib import Path

from rrea_profiled_atmosphere import (
    format_command,
    launcher_prefix,
    write_json,
    write_seed_schedule,
)

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_BASE_INPUT = ROOT / "cases/rrea/amrex_final_templates/rate_2.94e13/inputs"
DEFAULT_MANIFEST = (
    ROOT
    / "rrea_transport_tables/manifest.json"
)
DEFAULT_OUTPUT = ROOT / "runs_rrea/fix_validation_energy_ledger"

LEDGER_PREFIX = "RREA_TRANSPORT_ENERGY_LEDGER,"
# Column order from maybe_print_transport_energy_ledger in
# RreaParticleInteraction.cpp.
LEDGER_COLUMNS = [
    "step",
    "rng_particle_id",
    "particle_weight",
    "r_m",
    "z_m",
    "density_ratio",
    "kinetic_before_continuous_eV",
    "kinetic_after_continuous_eV",
    "kinetic_final_eV",
    "field_work_eV",
    "drag_loss_eV",
    "restricted_collision_loss_eV",
    "hard_moller_table_loss_eV",
    "hard_moller_expected_weight",
    "hard_moller_event_count",
    "hard_moller_secondary_energy_eV",
    "e_parallel_initial_v_per_m",
    "e_parallel_final_v_per_m",
    "threshold_final_v_per_m",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--warpx-exe", type=Path, default=ROOT / "warpx.rz")
    parser.add_argument("--base-input", type=Path, default=DEFAULT_BASE_INPUT)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--e0-kv-per-m", type=float, default=100.0)
    parser.add_argument("--density-ratio", type=float, default=0.25)
    parser.add_argument("--seed-energy-eV", type=float, default=1.0e6)
    parser.add_argument("--macro-count", type=int, default=16)
    parser.add_argument("--max-step", type=int, default=120)
    parser.add_argument("--dt-s", type=float, default=2.5e-9)
    parser.add_argument("--relative-tolerance", type=float, default=1.0e-9)
    parser.add_argument("--launcher", default="none", choices=["none", "srun", "mpiexec"])
    parser.add_argument("--ranks", type=int, default=1)
    parser.add_argument("--cpus-per-rank", type=int, default=2)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    for path, label in [
        (args.warpx_exe, "WarpX executable"),
        (args.base_input, "base input"),
        (args.manifest, "table manifest"),
    ]:
        if not path.exists():
            raise SystemExit(f"missing {label}: {path}")
    run_dir = args.output_dir / "ledger_case"
    if run_dir.exists():
        shutil.rmtree(run_dir)
    run_dir.mkdir(parents=True)
    schedule = run_dir / "seed_schedule.csv"
    write_seed_schedule(
        schedule,
        case_id="ledger_case",
        injection_z_m=10.0,
        macro_count=args.macro_count,
        total_weight_real_electrons=float(args.macro_count),
        source_radius_m=10.0,
        kinetic_energy_eV=args.seed_energy_eV,
        source_region="energy_ledger_disk",
    )
    e0_v_per_m = args.e0_kv_per_m * 1000.0
    stop_time = args.max_step * args.dt_s
    command = [
        *launcher_prefix(args.launcher, args.ranks, args.cpus_per_rank),
        str(args.warpx_exe),
        str(args.base_input),
        "rrea.case_id=ledger_case",
        f"rrea.seed_schedule_path={schedule}",
        f"rrea_electrons.source_schedule_file={schedule}",
        "rrea_electrons.source_schedule_case_id=ledger_case",
        "rrea.initial_field_mode=constant",
        f"rrea.acceleration_field_v_per_m={-abs(e0_v_per_m):.17g}",
        f"rrea.initial_ez_v_per_m={-abs(e0_v_per_m):.17g}",
        "rrea.acceleration_z_min_m=0.0",
        "rrea.acceleration_z_max_m=400.0",
        "rrea.air_density_model=constant_altitude",
        f"rrea.transport_density_ratio={args.density_ratio:.17g}",
        f"rrea.interaction_table_manifest={args.manifest}",
        "rrea.cloud_current_closure=0",
        "rrea.debug_transport_energy_ledger=1",
        "rrea.debug_transport_energy_ledger_step_interval=1",
        "rrea.debug_transport_energy_ledger_particle_mod=1",
        "rrea.diag_interval=1000000",
        f"rrea.output_dir={run_dir}",
        "diag0.fields_to_plot=none",
        "diag0.write_species=0",
        "diag0.dump_last_timestep=0",
        "diag0.intervals=1000000000",
        "diag1.fields_to_plot=none",
        "diag1.write_species=0",
        "diag1.dump_last_timestep=0",
        "diag1.intervals=1000000000",
        "geometry.prob_hi=1200.0 3000.0",
        "amr.n_cell=240 600",
        f"max_step={args.max_step}",
        f"stop_time={stop_time:.17g}",
        f"warpx.const_dt={args.dt_s:.17g}",
        f"my_constants.seed_macro_particle_weight=1.0",
        f"my_constants.expected_seed_macro_particles={args.macro_count}",
        f"my_constants.injected_physical_electrons_at_final_time={float(args.macro_count):.17g}",
        f"my_constants.seed_energy_eV={args.seed_energy_eV:.17g}",
        f"my_constants.rho_air_stp_ratio={args.density_ratio:.17g}",
        "my_constants.injection_rate_per_s=0.0",
        f"my_constants.final_time_s={stop_time:.17g}",
        f"my_constants.dt_const={args.dt_s:.17g}",
        "my_constants.domain_height_m=3000.0",
    ]
    env = os.environ.copy()
    if args.cpus_per_rank > 0:
        env["OMP_NUM_THREADS"] = str(args.cpus_per_rank)
    stdout_path = run_dir / "stdout.txt"
    with stdout_path.open("w", encoding="utf-8") as stdout, (
        run_dir / "stderr.txt"
    ).open("w", encoding="utf-8") as stderr:
        result = subprocess.run(
            command, cwd=ROOT, env=env, stdout=stdout, stderr=stderr, text=True, check=False
        )
    write_json(run_dir / "command.json", command)
    if result.returncode != 0:
        raise SystemExit(f"WarpX failed with exit {result.returncode}; see {run_dir}")

    checked = 0
    worst_continuous = 0.0
    worst_discrete = 0.0
    failures: list[str] = []
    with stdout_path.open(encoding="utf-8") as handle:
        for line in handle:
            if not line.startswith(LEDGER_PREFIX):
                continue
            fields = line.strip().split(",")[1:]
            if len(fields) != len(LEDGER_COLUMNS):
                failures.append(f"unexpected ledger column count: {line.strip()[:120]}")
                continue
            row = dict(zip(LEDGER_COLUMNS, fields))
            k_before = float(row["kinetic_before_continuous_eV"])
            k_after = float(row["kinetic_after_continuous_eV"])
            k_final = float(row["kinetic_final_eV"])
            drag = float(row["drag_loss_eV"])
            expected_after = max(0.0, k_before - drag)
            scale = max(k_before, 1.0)
            continuous_error = abs(k_after - expected_after) / scale
            worst_continuous = max(worst_continuous, continuous_error)
            if continuous_error > args.relative_tolerance:
                failures.append(
                    f"continuous closure violated (step {row['step']}, particle "
                    f"{row['rng_particle_id']}): before={k_before:.6e}, drag={drag:.6e}, "
                    f"after={k_after:.6e}, expected={expected_after:.6e}"
                )
            discrete_excess = (k_final - k_after) / scale
            worst_discrete = max(worst_discrete, discrete_excess)
            if discrete_excess > args.relative_tolerance:
                failures.append(
                    f"discrete channels ADDED energy (step {row['step']}, particle "
                    f"{row['rng_particle_id']}): after={k_after:.6e}, final={k_final:.6e}"
                )
            checked += 1

    summary = {
        "validation": "transport_energy_ledger",
        "ledger_lines_checked": checked,
        "worst_continuous_relative_error": worst_continuous,
        "worst_discrete_relative_excess": worst_discrete,
        "failure_count": len(failures),
        "failures_head": failures[:10],
        "passed": checked > 0 and not failures,
        "run_dir": str(run_dir),
        "command": format_command(command),
    }
    write_json(args.output_dir / "energy_ledger_summary.json", summary)
    print(
        f"ledger lines checked: {checked}; worst continuous error {worst_continuous:.3e}; "
        f"worst discrete excess {worst_discrete:.3e}; failures {len(failures)}"
    )
    if checked == 0:
        raise SystemExit("no ledger lines found; is debug_transport_energy_ledger plumbed?")
    if failures:
        for message in failures[:5]:
            print("FAIL:", message)
        raise SystemExit("transport energy-ledger validation FAILED")
    print("transport energy-ledger validation passed")


if __name__ == "__main__":
    main()
