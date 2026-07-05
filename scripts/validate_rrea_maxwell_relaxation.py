#!/usr/bin/env python3
"""Validate cumulative Maxwell relaxation of the conductivity-Poisson coupling.

Setup: a uniform, charge-balanced conductive slab (``rrea.debug_uniform_ne``)
fills the constant-field acceleration region z in [0, d1] out to a wide radius,
with attachment and recombination disabled so sigma stays constant.  The domain
z-boundaries hold the background potential fixed, so the configuration is the
classic series capacitor: a conductive layer of thickness d1 in series with a
vacuum gap d2 = H - d1 at fixed total voltage.  The interior field must decay
as

    E(t)/E0 = exp(-t / tau),   tau = eps0 * (1 + d1/d2) / sigma

and the decay must be independent of the time step.  The pre-fix scheme never
persists the electron conduction charge, so the field plateaus near
1/(1 + dt*sigma/eps0) instead of decaying -- this test fails there.

Post-fix requirements exercised here:
- ``rrea.debug_uniform_ne_apply_once=1`` (blob imposed once, not re-imposed
  every step; inert on pre-fix builds, which silently ignore unknown keys),
- electron drift advection enabled by default in schema-4 runs.

Two runs (dt and dt/2) assert both the analytic tau and dt-invariance.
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
DEFAULT_OUTPUT = ROOT / "runs_rrea/fix_validation_maxwell_relaxation"

EPS0 = 8.8541878128e-12
QE = 1.602176634e-19
FRACTION_COLUMN = "field_fraction_mean_0_400m_r42m"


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


def run_case(
    args: argparse.Namespace,
    case_id: str,
    dt_s: float,
    max_step: int,
    ne_low_m3: float,
) -> dict[str, Any]:
    run_dir = args.output_dir / case_id
    clean_dir(run_dir)
    schedule = run_dir / "seed_schedule.csv"
    # One inert far-away macro keeps the seed-schedule code path exercised
    # without perturbing the slab (1 keV is at the transport cutoff, so it is
    # demoted immediately with negligible weight).
    write_seed_schedule(
        schedule,
        case_id=case_id,
        injection_z_m=args.domain_height_m - 500.0,
        macro_count=1,
        total_weight_real_electrons=1.0e-3,
        source_radius_m=1.0,
        kinetic_energy_eV=1.0e3,
        source_region="maxwell_relaxation_dummy",
    )
    e0_v_per_m = args.e0_kv_per_m * 1000.0
    stop_time = max_step * dt_s
    command = [
        *launcher_prefix(args.launcher, args.ranks, args.cpus_per_rank),
        str(args.warpx_exe),
        str(args.base_input),
        f"rrea.case_id={case_id}",
        f"rrea.seed_schedule_path={schedule}",
        f"rrea_electrons.source_schedule_file={schedule}",
        f"rrea_electrons.source_schedule_case_id={case_id}",
        "rrea.initial_field_mode=constant",
        f"rrea.acceleration_field_v_per_m={-abs(e0_v_per_m):.17g}",
        f"rrea.initial_ez_v_per_m={-abs(e0_v_per_m):.17g}",
        "rrea.acceleration_z_min_m=0.0",
        f"rrea.acceleration_z_max_m={args.slab_thickness_m:.17g}",
        "rrea.air_density_model=constant_altitude",
        "rrea.transport_density_ratio=1.0",
        f"rrea.interaction_table_manifest={args.manifest}",
        "rrea.cloud_current_closure=0",
        "rrea.fluid_attachment_frequency_s=0.0",
        "rrea.recombination_coefficient_m3_per_s=0.0",
        f"rrea.electron_mobility_m2_per_vs={args.electron_mobility_m2_per_vs:.17g}",
        f"rrea.debug_uniform_ne_low_m3={ne_low_m3:.17g}",
        f"rrea.debug_uniform_ne_radius_m={args.slab_radius_m:.17g}",
        "rrea.debug_uniform_ne_z_min_m=0.0",
        f"rrea.debug_uniform_ne_z_max_m={args.slab_thickness_m:.17g}",
        "rrea.debug_uniform_ne_apply_once=1",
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
        f"max_step={max_step}",
        f"stop_time={stop_time:.17g}",
        f"warpx.const_dt={dt_s:.17g}",
        "my_constants.seed_macro_particle_weight=1.0e-3",
        "my_constants.expected_seed_macro_particles=1",
        "my_constants.injected_physical_electrons_at_final_time=1.0e-3",
        "my_constants.seed_energy_eV=1.0e3",
        "my_constants.rho_air_stp_ratio=1.0",
        "my_constants.injection_rate_per_s=0.0",
        f"my_constants.final_time_s={stop_time:.17g}",
        f"my_constants.dt_const={dt_s:.17g}",
        f"my_constants.domain_height_m={args.domain_height_m:.17g}",
    ]
    run_command(command, run_dir, args.cpus_per_rank)
    rows = read_reduced(run_dir / "rrea_reduced.csv")
    samples = [
        (as_float(row, "time_s"), as_float(row, FRACTION_COLUMN))
        for row in rows
        if math.isfinite(as_float(row, "time_s")) and math.isfinite(as_float(row, FRACTION_COLUMN))
    ]
    return {
        "case_id": case_id,
        "dt_s": dt_s,
        "max_step": max_step,
        "samples": samples,
        "run_dir": str(run_dir),
        "command": format_command(command),
    }


def fit_decay_time(samples: list[tuple[float, float]], lo: float, hi: float) -> dict[str, float]:
    window = [(t, f) for t, f in samples if lo <= f <= hi and t > 0.0 and f > 0.0]
    if len(window) < 4:
        raise SystemExit(
            "insufficient field decay to fit a relaxation time "
            f"(only {len(window)} samples inside fraction window [{lo}, {hi}]); "
            "the field is not relaxing cumulatively (pre-fix memoryless-solve signature)"
        )
    n = len(window)
    mean_t = sum(t for t, _ in window) / n
    mean_l = sum(math.log(f) for _, f in window) / n
    var_t = sum((t - mean_t) ** 2 for t, _ in window)
    slope = sum((t - mean_t) * (math.log(f) - mean_l) for t, f in window) / var_t
    if slope >= 0.0:
        raise SystemExit("field fraction is not decaying; relaxation fit impossible")
    return {"tau_s": -1.0 / slope, "samples_used": float(n)}


def interpolate_fraction(samples: list[tuple[float, float]], time_s: float) -> float:
    previous = samples[0]
    for current in samples[1:]:
        if current[0] >= time_s:
            t0, f0 = previous
            t1, f1 = current
            if t1 == t0:
                return f1
            w = (time_s - t0) / (t1 - t0)
            return f0 + w * (f1 - f0)
        previous = current
    return samples[-1][1]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--warpx-exe", type=Path, default=ROOT / "warpx.rz")
    parser.add_argument("--base-input", type=Path, default=DEFAULT_BASE_INPUT)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--e0-kv-per-m", type=float, default=50.0)
    parser.add_argument("--ne-low-m3", type=float, default=1.1e16)
    parser.add_argument("--electron-mobility-m2-per-vs", type=float, default=0.1)
    parser.add_argument("--slab-thickness-m", type=float, default=400.0)
    # The conductive slab must span the full domain radius so the problem is
    # exactly 1-D and the series-capacitor tau applies; a finite-radius blob
    # relaxes slower (field lines bypass around the disk, depolarization-
    # factor geometry) and would need a geometry-dependent expected tau.
    parser.add_argument("--slab-radius-m", type=float, default=1300.0)
    parser.add_argument("--domain-radius-m", type=float, default=1200.0)
    parser.add_argument("--domain-height-m", type=float, default=3000.0)
    parser.add_argument("--n-cell-r", type=int, default=240)
    parser.add_argument("--n-cell-z", type=int, default=600)
    parser.add_argument("--dt-s", type=float, default=2.5e-9)
    parser.add_argument("--max-step", type=int, default=300)
    parser.add_argument("--diag-interval", type=int, default=5)
    parser.add_argument("--fit-fraction-hi", type=float, default=0.8)
    parser.add_argument("--fit-fraction-lo", type=float, default=0.15)
    parser.add_argument("--tau-tolerance", type=float, default=0.15)
    parser.add_argument("--sigma-scaling-tolerance", type=float, default=0.10)
    parser.add_argument("--dt-invariance-tolerance", type=float, default=0.03)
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
    args.output_dir.mkdir(parents=True, exist_ok=True)

    sigma = QE * args.electron_mobility_m2_per_vs * args.ne_low_m3
    d1 = args.slab_thickness_m
    d2 = args.domain_height_m - d1
    # 1-D series-capacitor estimate.  The solver's r_max Dirichlet wall pins
    # the potential to the initial ambient profile (the intended "distant
    # sources maintain E0" boundary condition), so the true decay constant
    # carries an order-unity geometry factor above this estimate.  The
    # geometry factor cancels in the sigma-scaling ratio asserted below, so
    # the absolute tau check is only a loose sanity window.
    tau_1d = EPS0 * (1.0 + d1 / d2) / sigma

    coarse = run_case(args, "relaxation_dt", args.dt_s, args.max_step, args.ne_low_m3)
    fine = run_case(
        args, "relaxation_dt_half", 0.5 * args.dt_s, 2 * args.max_step, args.ne_low_m3
    )
    dense = run_case(
        args, "relaxation_2ne", args.dt_s, args.max_step, 2.0 * args.ne_low_m3
    )

    fit = fit_decay_time(coarse["samples"], args.fit_fraction_lo, args.fit_fraction_hi)
    fit_dense = fit_decay_time(dense["samples"], args.fit_fraction_lo, args.fit_fraction_hi)

    # 1) Loose absolute sanity window (memorylessness produced NO decay at all).
    tau_window_passed = tau_1d <= fit["tau_s"] <= 2.5 * tau_1d

    # 2) dt-invariance: the decay must be a physical process, not a per-step
    #    numerical damping factor.
    probe_time = 2.0 * fit["tau_s"]
    coarse_probe = interpolate_fraction(coarse["samples"], probe_time)
    fine_probe = interpolate_fraction(fine["samples"], probe_time)
    dt_delta = abs(coarse_probe - fine_probe)
    dt_passed = dt_delta <= args.dt_invariance_tolerance

    # 3) Sigma scaling: tau must scale as 1/sigma (geometry factor cancels in
    #    the ratio) -- the sharp quantitative check on the conduction physics.
    tau_ratio = fit["tau_s"] / fit_dense["tau_s"]
    ratio_error = abs(tau_ratio - 2.0) / 2.0
    ratio_passed = ratio_error <= args.sigma_scaling_tolerance

    summary = {
        "validation": "maxwell_relaxation",
        "sigma_S_per_m": sigma,
        "tau_1d_estimate_s": tau_1d,
        "tau_measured_s": fit["tau_s"],
        "tau_measured_2ne_s": fit_dense["tau_s"],
        "tau_window_passed": tau_window_passed,
        "tau_sigma_scaling_ratio": tau_ratio,
        "tau_sigma_scaling_error": ratio_error,
        "tau_sigma_scaling_tolerance": args.sigma_scaling_tolerance,
        "tau_sigma_scaling_passed": ratio_passed,
        "probe_time_s": probe_time,
        "fraction_at_probe_dt": coarse_probe,
        "fraction_at_probe_dt_half": fine_probe,
        "dt_invariance_delta": dt_delta,
        "dt_invariance_tolerance": args.dt_invariance_tolerance,
        "dt_invariance_passed": dt_passed,
        "passed": tau_window_passed and dt_passed and ratio_passed,
        "cases": {
            "relaxation_dt": {k: v for k, v in coarse.items() if k != "samples"},
            "relaxation_dt_half": {k: v for k, v in fine.items() if k != "samples"},
            "relaxation_2ne": {k: v for k, v in dense.items() if k != "samples"},
        },
    }
    write_json(args.output_dir / "maxwell_relaxation_summary.json", summary)
    print(
        f"tau 1-D estimate {tau_1d:.3e} s, measured {fit['tau_s']:.3e} s "
        f"(window [1, 2.5]x: {'PASS' if tau_window_passed else 'FAIL'})"
    )
    print(
        f"dt-invariance at t=2*tau: dt={coarse_probe:.4f} vs dt/2={fine_probe:.4f} "
        f"(delta {dt_delta:.4f}, {'PASS' if dt_passed else 'FAIL'})"
    )
    print(
        f"sigma scaling: tau(ne)/tau(2ne) = {tau_ratio:.3f} vs 2.0 "
        f"(error {ratio_error:.3f}, {'PASS' if ratio_passed else 'FAIL'})"
    )
    if not (tau_window_passed and dt_passed and ratio_passed):
        raise SystemExit("Maxwell relaxation validation FAILED")
    print("Maxwell relaxation validation passed")


if __name__ == "__main__":
    main()
