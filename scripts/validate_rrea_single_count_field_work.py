#!/usr/bin/env python3
"""Validate that electrons gain field energy exactly once per step.

Two short constant-field vacuum-like runs measure d(max_electron_energy)/dt:

1. ``pusher_only``: ``rrea.debug_disable_transport=1`` so only the WarpX
   Higuera pusher acts.  This is the harness sanity case; the slope must be
   e*E0*c within tolerance.
2. ``transport_isolated``: the RREA transport is enabled but every loss and
   scattering channel is suppressed (tiny sensitivity scales, hard-Moller
   secondaries and photon feedback disabled).  A correct single-count
   implementation must reproduce the same e*E0*c slope.  The pre-fix code
   applies the field work both in the pusher and in the transport ledger and
   fails this check with a slope near 2*e*E0*c.

Seeds are injected at 10 MeV so beta is ~1 and the analytic slope is clean.
The run is intentionally tiny (few macros, coarse grid, hundreds of steps) so
it can run locally beside other work.
"""

from __future__ import annotations

import argparse
import math
import os
import shutil
import subprocess
from pathlib import Path
from typing import Any

from rrea_profiled_atmosphere import (
    as_float,
    format_command,
    launcher_prefix,
    read_reduced,
    write_json,
    write_seed_schedule,
)

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_BASE_INPUT = ROOT / "cases/rrea/amrex_final_templates/rate_2.94e13/inputs"
DEFAULT_MANIFEST = (
    ROOT
    / "rrea_transport_tables/manifest.json"
)
DEFAULT_OUTPUT = ROOT / "runs_rrea/fix_validation_single_count_field_work"

C_M_PER_S = 299792458.0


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


def common_overrides(args: argparse.Namespace, case_id: str, run_dir: Path, schedule: Path) -> list[str]:
    e0_v_per_m = args.e0_kv_per_m * 1000.0
    weight = args.injected_real_electrons / args.macro_count
    return [
        f"rrea.case_id={case_id}",
        f"rrea.seed_schedule_path={schedule}",
        f"rrea_electrons.source_schedule_file={schedule}",
        f"rrea_electrons.source_schedule_case_id={case_id}",
        "rrea.initial_field_mode=constant",
        f"rrea.acceleration_field_v_per_m={-abs(e0_v_per_m):.17g}",
        f"rrea.initial_ez_v_per_m={-abs(e0_v_per_m):.17g}",
        f"rrea.acceleration_z_min_m={args.field_z_min_m:.17g}",
        f"rrea.acceleration_z_max_m={args.field_z_max_m:.17g}",
        "rrea.air_density_model=constant_altitude",
        f"rrea.transport_density_ratio={args.density_ratio:.17g}",
        f"rrea.interaction_table_manifest={args.manifest}",
        "rrea.cloud_current_closure=0",
        f"rrea.diag_interval={args.diag_interval}",
        f"rrea.output_dir={run_dir}",
        "diag0.fields_to_plot=none",
        "diag0.write_species=0",
        "diag0.dump_last_timestep=0",
        "diag0.intervals=1000000000",
        "diag1.fields_to_plot=none",
        "diag1.write_species=0",
        "diag1.dump_last_timestep=0",
        "diag1.intervals=1000000000",
        f"geometry.prob_hi={args.domain_radius_m:.17g} {args.domain_height_m:.17g}",
        f"amr.n_cell={args.n_cell_r} {args.n_cell_z}",
        f"max_step={args.max_step}",
        f"stop_time={args.max_step * args.dt_s:.17g}",
        f"warpx.const_dt={args.dt_s:.17g}",
        f"my_constants.seed_macro_particle_weight={weight:.17g}",
        f"my_constants.expected_seed_macro_particles={args.macro_count}",
        f"my_constants.injected_physical_electrons_at_final_time={args.injected_real_electrons:.17g}",
        f"my_constants.seed_energy_eV={args.seed_energy_eV:.17g}",
        f"my_constants.rho_air_stp_ratio={args.density_ratio:.17g}",
        "my_constants.injection_rate_per_s=0.0",
        f"my_constants.final_time_s={args.max_step * args.dt_s:.17g}",
        f"my_constants.dt_const={args.dt_s:.17g}",
        f"my_constants.domain_height_m={args.domain_height_m:.17g}",
    ]


TRANSPORT_ISOLATION_OVERRIDES = [
    # Suppress every loss/scattering channel while keeping the transport code
    # path active, so the only energy change it can apply is its own field-work
    # term (which must be zero-effect after the single-count fix).
    "rrea.debug_transport_sensitivity_enable=1",
    "rrea.debug_scale_electron_collision_loss=1.0e-9",
    "rrea.debug_scale_electron_scattering_theta=1.0e-9",
    "rrea.debug_scale_electron_wentzel_mfp=1.0e9",
    # gs_debug_scale_wiring_fix (EM/fluid review 2026-07): the soft radiative
    # drag (soft_radiative_drag_fix, 2026-07 scattering review) postdates this
    # validator and was eating ~3-8e3 eV/m of the expected e*E0*c slope at
    # STP; suppress it like the other continuous losses.
    "rrea.debug_scale_soft_radiative_drag=1.0e-9",
    "rrea.debug_disable_hard_moller_secondaries=1",
    "rrea.debug_disable_photon_feedback=1",
]


def fit_energy_slope(rows: list[dict[str, str]], skip_fraction: float) -> dict[str, float]:
    samples = [
        (as_float(row, "time_s"), as_float(row, "max_electron_energy_eV"))
        for row in rows
        if math.isfinite(as_float(row, "time_s"))
        and math.isfinite(as_float(row, "max_electron_energy_eV"))
        and as_float(row, "max_electron_energy_eV") > 0.0
    ]
    if len(samples) < 4:
        raise SystemExit("not enough reduced-diagnostic samples to fit a slope")
    start = int(len(samples) * skip_fraction)
    samples = samples[start:]
    n = len(samples)
    mean_t = sum(t for t, _ in samples) / n
    mean_e = sum(e for _, e in samples) / n
    var_t = sum((t - mean_t) ** 2 for t, _ in samples)
    if var_t <= 0.0:
        raise SystemExit("degenerate time axis in reduced diagnostics")
    slope = sum((t - mean_t) * (e - mean_e) for t, e in samples) / var_t
    return {
        "slope_eV_per_s": slope,
        "samples_used": float(n),
        "first_time_s": samples[0][0],
        "last_time_s": samples[-1][0],
        "first_energy_eV": samples[0][1],
        "last_energy_eV": samples[-1][1],
    }


def run_case(
    args: argparse.Namespace,
    case_id: str,
    extra_overrides: list[str],
) -> dict[str, Any]:
    run_dir = args.output_dir / case_id
    clean_dir(run_dir)
    schedule = run_dir / "seed_schedule.csv"
    write_seed_schedule(
        schedule,
        case_id=case_id,
        injection_z_m=args.injection_z_m,
        macro_count=args.macro_count,
        total_weight_real_electrons=args.injected_real_electrons,
        source_radius_m=args.source_radius_m,
        kinetic_energy_eV=args.seed_energy_eV,
        source_region="single_count_field_work_disk",
    )
    command = [
        *launcher_prefix(args.launcher, args.ranks, args.cpus_per_rank),
        str(args.warpx_exe),
        str(args.base_input),
        *common_overrides(args, case_id, run_dir, schedule),
        *extra_overrides,
    ]
    run_command(command, run_dir, args.cpus_per_rank)
    rows = read_reduced(run_dir / "rrea_reduced.csv")
    fit = fit_energy_slope(rows, args.fit_skip_fraction)
    expected = abs(args.e0_kv_per_m) * 1000.0 * C_M_PER_S
    relative_error = abs(fit["slope_eV_per_s"] - expected) / expected
    result = {
        "case_id": case_id,
        "expected_slope_eV_per_s": expected,
        "measured_slope_eV_per_s": fit["slope_eV_per_s"],
        "slope_ratio_measured_over_expected": fit["slope_eV_per_s"] / expected,
        "relative_error": relative_error,
        "tolerance": args.tolerance,
        "passed": relative_error <= args.tolerance,
        "fit": fit,
        "run_dir": str(run_dir),
        "command": format_command(command),
    }
    write_json(run_dir / "case_summary.json", result)
    return result


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--warpx-exe", type=Path, default=ROOT / "warpx.rz")
    parser.add_argument("--base-input", type=Path, default=DEFAULT_BASE_INPUT)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--e0-kv-per-m", type=float, default=100.0)
    parser.add_argument("--density-ratio", type=float, default=1.0)
    parser.add_argument("--seed-energy-eV", type=float, default=1.0e7)
    parser.add_argument("--macro-count", type=int, default=4)
    parser.add_argument("--injected-real-electrons", type=float, default=4.0e3)
    parser.add_argument("--injection-z-m", type=float, default=10.0)
    parser.add_argument("--source-radius-m", type=float, default=10.0)
    parser.add_argument("--field-z-min-m", type=float, default=0.0)
    parser.add_argument("--field-z-max-m", type=float, default=400.0)
    parser.add_argument("--domain-radius-m", type=float, default=1200.0)
    parser.add_argument("--domain-height-m", type=float, default=3000.0)
    parser.add_argument("--n-cell-r", type=int, default=240)
    parser.add_argument("--n-cell-z", type=int, default=600)
    parser.add_argument("--dt-s", type=float, default=2.5e-9)
    parser.add_argument("--max-step", type=int, default=320)
    parser.add_argument("--diag-interval", type=int, default=10)
    parser.add_argument("--fit-skip-fraction", type=float, default=0.2)
    parser.add_argument("--tolerance", type=float, default=0.05)
    parser.add_argument("--launcher", default="none", choices=["none", "srun", "mpiexec"])
    parser.add_argument("--ranks", type=int, default=1)
    parser.add_argument("--cpus-per-rank", type=int, default=2)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if not args.warpx_exe.exists():
        raise SystemExit(f"missing WarpX executable: {args.warpx_exe}")
    if not args.base_input.exists():
        raise SystemExit(f"missing base input: {args.base_input}")
    if not args.manifest.exists():
        raise SystemExit(f"missing table manifest: {args.manifest}")
    args.output_dir.mkdir(parents=True, exist_ok=True)

    # Note: a pusher-only case (rrea.debug_disable_transport=1) cannot be
    # asserted on because max_electron_energy_eV is accumulated inside the
    # transport loop and stays zero when transport is disabled.  The
    # transport-isolated case below is the physical assertion: with every
    # transport loss/scattering channel suppressed, the only remaining energy
    # change is field work, which must appear exactly once (slope = e*E0*c).
    results = {
        "transport_isolated": run_case(
            args,
            "transport_isolated",
            TRANSPORT_ISOLATION_OVERRIDES,
        ),
    }
    all_passed = all(case["passed"] for case in results.values())
    summary = {
        "validation": "single_count_field_work",
        "expected_slope_model": "eV_per_s = e * E0 * c (single-counted field work)",
        "e0_kv_per_m": args.e0_kv_per_m,
        "cases": results,
        "passed": all_passed,
    }
    write_json(args.output_dir / "single_count_field_work_summary.json", summary)
    for name, case in results.items():
        print(
            f"{name}: slope/expected = {case['slope_ratio_measured_over_expected']:.4f} "
            f"(relative error {case['relative_error']:.4f}, "
            f"{'PASS' if case['passed'] else 'FAIL'})"
        )
    if not all_passed:
        raise SystemExit("single-count field-work validation FAILED")
    print("single-count field-work validation passed")


if __name__ == "__main__":
    main()
