"""Lightweight scalar checks for the Gourbin/Celestin reproduction path.

These checks are intentionally small.  They verify bookkeeping and analytic
field-relaxation behavior before any RAM-heavy particle or field simulation is
attempted.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from typing import Any

import numpy as np


EPS0 = 8.854_187_8128e-12
QE = 1.602_176_634e-19
CLIGHT = 299_792_458.0
DEFAULT_OUTPUT_DIR = Path("results/gourbin_2024/scalar_checks")


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def injection_rates() -> list[float]:
    return [2.94 * 10.0**power for power in range(13, 22)]


def calibrate_mobility(n_sat_m3: float, tau_rrea_s: float) -> float:
    return EPS0 / (QE * n_sat_m3 * tau_rrea_s)


def tau_maxwell_s(n_e_m3: np.ndarray | float, mu_e_m2_per_vs: float) -> np.ndarray | float:
    return EPS0 / (QE * mu_e_m2_per_vs * n_e_m3)


def deterministic_weighted_injection(
    rate_per_s: float,
    t_end_s: float,
    dt_s: float,
    weight: float,
    *,
    emit_final_partial: bool,
) -> dict[str, float | int]:
    n_steps = int(math.ceil(t_end_s / dt_s))
    dt_exact = t_end_s / n_steps
    accumulator = 0.0
    full_macro_particles = 0
    represented = 0.0
    for _step in range(n_steps):
        accumulator += rate_per_s * dt_exact
        emit = int(accumulator // weight)
        if emit:
            full_macro_particles += emit
            represented += emit * weight
            accumulator -= emit * weight

    partial_macro_particles = 0
    if emit_final_partial and accumulator > 0.0:
        partial_macro_particles = 1
        represented += accumulator
        accumulator = 0.0

    expected = rate_per_s * t_end_s
    return {
        "rate_per_s": rate_per_s,
        "dt_s": dt_exact,
        "steps": n_steps,
        "macro_weight": weight,
        "full_macro_particles": full_macro_particles,
        "partial_macro_particles": partial_macro_particles,
        "total_macro_particles": full_macro_particles + partial_macro_particles,
        "expected_physical_electrons": expected,
        "represented_physical_electrons": represented,
        "unrepresented_residual_electrons": accumulator,
        "absolute_error": represented - expected,
        "relative_error": (represented - expected) / expected if expected else 0.0,
    }


def run_weighted_injection_checks(args: argparse.Namespace) -> list[dict[str, Any]]:
    t_end_s = args.final_time_us * 1.0e-6
    dt_s = args.injection_step_m / CLIGHT
    strongest_weight = max(injection_rates()) * t_end_s / args.max_seed_macro_particles
    rows: list[dict[str, Any]] = []
    for rate in injection_rates():
        own_weight = rate * t_end_s / args.max_seed_macro_particles
        for scheme, weight in [
            ("per_case_10000_seed_mps", own_weight),
            ("strongest_case_fixed_weight", strongest_weight),
        ]:
            for partial in [False, True]:
                row = deterministic_weighted_injection(
                    rate, t_end_s, dt_s, weight, emit_final_partial=partial
                )
                row["weight_scheme"] = scheme
                row["emit_final_partial_macro_particle"] = partial
                rows.append(row)
    return rows


def explicit_relaxation_error(
    density_m3: float,
    mu_e_m2_per_vs: float,
    e0_v_per_m: float,
    steps_per_tau: int,
    tau_count: float,
) -> dict[str, float]:
    tau = float(tau_maxwell_s(density_m3, mu_e_m2_per_vs))
    dt = tau / steps_per_tau
    steps = int(math.ceil(tau_count * steps_per_tau))
    field = e0_v_per_m
    rows = []
    for step in range(steps + 1):
        time_s = step * dt
        exact = e0_v_per_m * math.exp(-time_s / tau)
        rows.append((time_s, field, exact))
        field = field * (1.0 - dt / tau)
    final_time, numeric, exact = rows[-1]
    return {
        "density_m3": density_m3,
        "tau_maxwell_s": tau,
        "dt_s": dt,
        "steps": steps,
        "final_time_s": final_time,
        "numeric_final_field_v_per_m": numeric,
        "exact_final_field_v_per_m": exact,
        "relative_final_error": (numeric - exact) / exact if exact else 0.0,
    }


def run_uniform_relaxation_checks(args: argparse.Namespace, mu_e: float) -> list[dict[str, Any]]:
    rows = []
    for density in [1.0e13, 1.0e14, 1.0e15]:
        rows.append(
            explicit_relaxation_error(
                density,
                mu_e,
                args.e0_v_per_m,
                args.relaxation_steps_per_tau,
                args.relaxation_tau_count,
            )
        )
    return rows


def run_local_relaxation(args: argparse.Namespace, mu_e: float) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    z = np.linspace(0.0, args.acceleration_length_m, args.local_grid_points)
    density = args.local_floor_density_m3 + args.local_peak_density_m3 * np.exp(
        -0.5 * ((z - args.local_peak_z_m) / args.local_sigma_m) ** 2
    )
    tau = tau_maxwell_s(density, mu_e)
    times_us = [0.0, 0.25, 0.5, 1.0, args.final_time_us]
    profile_rows: list[dict[str, Any]] = []
    metric_rows: list[dict[str, Any]] = []
    dz = z[1] - z[0] if z.size > 1 else args.acceleration_length_m
    for time_us in times_us:
        time_s = time_us * 1.0e-6
        field = args.e0_v_per_m * np.exp(-time_s / tau)
        for zi, ni, taui, ei in zip(z, density, tau, field):
            profile_rows.append(
                {
                    "time_us": time_us,
                    "z_m": float(zi),
                    "low_energy_density_m3": float(ni),
                    "tau_maxwell_s": float(taui),
                    "field_v_per_m": float(ei),
                    "field_fraction": float(ei / args.e0_v_per_m),
                }
            )
        metric_rows.append(
            {
                "time_us": time_us,
                "mean_field_fraction": float(np.mean(field / args.e0_v_per_m)),
                "min_field_fraction": float(np.min(field / args.e0_v_per_m)),
                "max_field_fraction": float(np.max(field / args.e0_v_per_m)),
                "length_below_90pct_field_m": float(np.sum(field < 0.9 * args.e0_v_per_m) * dz),
                "length_below_50pct_field_m": float(np.sum(field < 0.5 * args.e0_v_per_m) * dz),
                "length_below_10pct_field_m": float(np.sum(field < 0.1 * args.e0_v_per_m) * dz),
            }
        )
    return profile_rows, metric_rows


def write_plots(out: Path, profile_rows: list[dict[str, Any]]) -> None:
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as exc:
        print(f"Plotting skipped: {exc}")
        return

    grouped: dict[float, list[dict[str, Any]]] = {}
    for row in profile_rows:
        grouped.setdefault(float(row["time_us"]), []).append(row)
    fig, ax = plt.subplots(figsize=(7.5, 4.5), dpi=180, constrained_layout=True)
    for time_us, rows in sorted(grouped.items()):
        rows = sorted(rows, key=lambda row: row["z_m"])
        ax.plot(
            [row["z_m"] for row in rows],
            [row["field_fraction"] for row in rows],
            label=f"{time_us:g} us",
        )
    ax.set_xlabel("z [m]")
    ax.set_ylabel("E / E0")
    ax.set_ylim(0.0, 1.05)
    ax.grid(True, alpha=0.25)
    ax.legend()
    fig.savefig(out / "local_maxwell_relaxation_field.png")
    plt.close(fig)


def write_summary(path: Path, outputs: dict[str, Any]) -> None:
    injection_rows = outputs["weighted_injection"]
    uniform_rows = outputs["uniform_relaxation"]
    local_metrics = outputs["local_metrics"]
    worst_partial_error = max(
        abs(row["relative_error"])
        for row in injection_rows
        if row["emit_final_partial_macro_particle"]
    )
    worst_no_partial_error = max(
        abs(row["relative_error"])
        for row in injection_rows
        if not row["emit_final_partial_macro_particle"]
    )
    worst_relaxation_error = max(abs(row["relative_final_error"]) for row in uniform_rows)
    final_local = local_metrics[-1]
    lines = [
        "# Gourbin Scalar Verification Checks",
        "",
        "Generated by `scripts/gourbin_scalar_checks.py`.",
        "",
        "## Weighted Injection",
        "",
        f"- Worst relative error with final partial macro-particle emission: `{worst_partial_error:.6g}`.",
        f"- Worst relative error without final residual emission: `{worst_no_partial_error:.6g}`.",
        "",
        "A production weighted source should either carry the residual between calls or emit a final partial-weight macro-particle for exact physical-count conservation.",
        "",
        "## Uniform Maxwell Relaxation",
        "",
        f"- Worst explicit-update final relative error: `{worst_relaxation_error:.6g}`.",
        "",
        "The analytic target is `E(t) = E0 exp(-t / tau_M)`, with `tau_M = eps0 / (q_e mu_e n_e)`.",
        "",
        "## Local Prescribed Density Relaxation",
        "",
        f"- At the final sampled time `{final_local['time_us']:.6g} us`, mean field fraction is `{final_local['mean_field_fraction']:.6g}`.",
        f"- Length below 50 percent of the initial field is `{final_local['length_below_50pct_field_m']:.6g} m`.",
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--final-time-us", type=float, default=1.67)
    parser.add_argument("--max-seed-macro-particles", type=int, default=10_000)
    parser.add_argument("--injection-step-m", type=float, default=0.25)
    parser.add_argument("--e0-v-per-m", type=float, default=400_000.0)
    parser.add_argument("--n-sat-m3", type=float, default=1.0e15)
    parser.add_argument("--tau-rrea-us", type=float, default=0.516)
    parser.add_argument("--relaxation-steps-per-tau", type=int, default=200)
    parser.add_argument("--relaxation-tau-count", type=float, default=5.0)
    parser.add_argument("--acceleration-length-m", type=float, default=400.0)
    parser.add_argument("--local-grid-points", type=int, default=401)
    parser.add_argument("--local-floor-density-m3", type=float, default=1.0e12)
    parser.add_argument("--local-peak-density-m3", type=float, default=1.0e15)
    parser.add_argument("--local-peak-z-m", type=float, default=250.0)
    parser.add_argument("--local-sigma-m", type=float, default=45.0)
    args = parser.parse_args()

    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    mu_e = calibrate_mobility(args.n_sat_m3, args.tau_rrea_us * 1.0e-6)
    injection = run_weighted_injection_checks(args)
    uniform = run_uniform_relaxation_checks(args, mu_e)
    profile, metrics = run_local_relaxation(args, mu_e)
    write_csv(out / "weighted_injection_check.csv", injection)
    write_csv(out / "uniform_maxwell_relaxation_check.csv", uniform)
    write_csv(out / "local_maxwell_relaxation_profile.csv", profile)
    write_csv(out / "local_maxwell_relaxation_metrics.csv", metrics)
    outputs = {
        "mu_e_m2_per_vs": mu_e,
        "weighted_injection": injection,
        "uniform_relaxation": uniform,
        "local_metrics": metrics,
    }
    (out / "scalar_checks_summary.json").write_text(
        json.dumps(outputs, indent=2, sort_keys=True), encoding="utf-8"
    )
    write_summary(out / "scalar_checks_summary.md", outputs)
    write_plots(out, profile)
    print(f"Wrote scalar checks to {out}")


if __name__ == "__main__":
    main()
