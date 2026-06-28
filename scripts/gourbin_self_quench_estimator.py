"""Analytic self-quenching and macro-particle sizing estimates.

This is not a transport simulation.  It implements the scalar estimates listed
in the Gourbin/Celestin reproduction plan so the codebase has machine-readable
targets before heavier RREA and field-collapse work starts.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path


EPS0 = 8.854_187_8128e-12
QE = 1.602_176_634e-19
CLIGHT = 299_792_458.0

DEFAULT_RESULTS_DIR = Path("results/gourbin_2024")


def injection_rates() -> list[float]:
    return [2.94 * 10.0**power for power in range(13, 22)]


def write_csv(path: Path, rows: list[dict[str, float | int | str]]) -> None:
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def field_for_eta_v_per_m(eta: float) -> float:
    # 16 * eta kV/cm = 1.6e6 * eta V/m.
    return 1.6e6 * eta


def calibrate_mobility(n_sat_m3: float, tau_rrea_s: float) -> float:
    return EPS0 / (QE * n_sat_m3 * tau_rrea_s)


def maxwell_time_s(n_e_m3: float, mu_e_m2_per_vs: float) -> float:
    return EPS0 / (QE * mu_e_m2_per_vs * n_e_m3)


def flux_for_density_m2_s(n_e_m3: float, lambda_i_m: float, nu_att_s: float) -> float:
    return n_e_m3 * lambda_i_m * nu_att_s


def cap_count_for_area(area_m2: float, lambda_i_m: float, nu_att_s: float, mu_e_m2_per_vs: float) -> float:
    return EPS0 * lambda_i_m * nu_att_s * area_m2 / (QE * mu_e_m2_per_vs)


def radius_for_cap(cap_count: float, lambda_i_m: float, nu_att_s: float, mu_e_m2_per_vs: float) -> float:
    area = cap_count * QE * mu_e_m2_per_vs / (EPS0 * lambda_i_m * nu_att_s)
    return math.sqrt(area / math.pi)


def build_outputs(args: argparse.Namespace) -> dict[str, object]:
    eta = args.eta
    t_end_s = args.final_time_us * 1.0e-6
    lambda_i_m = args.lambda_i_mm * 1.0e-3
    tau_att_s = args.attachment_time_us * 1.0e-6
    nu_att_s = 1.0 / tau_att_s
    tau_rrea_s = args.tau_rrea_us * 1.0e-6
    n_sat_m3 = args.n_sat_m3
    n_visible_m3 = args.n_visible_m3
    mu_e = args.mobility_m2_per_vs or calibrate_mobility(n_sat_m3, tau_rrea_s)
    efield_v_m = field_for_eta_v_per_m(eta)
    dt_for_025m_s = 0.25 / CLIGHT

    strongest_injected = max(injection_rates()) * t_end_s
    strongest_weight = strongest_injected / args.max_seed_macro_particles

    injection_rows = []
    for rate in injection_rates():
        injected = rate * t_end_s
        own_weight = injected / args.max_seed_macro_particles
        injection_rows.append(
            {
                "injection_rate_per_s": rate,
                "injected_physical_electrons_at_t_end": injected,
                "seed_weight_for_10000_injected_seed_mps": own_weight,
                "seed_macro_particles_if_using_strongest_case_weight": injected / strongest_weight,
                "seed_macro_particles_per_0p25m_light_step_strongest_weight": rate
                * dt_for_025m_s
                / strongest_weight,
            }
        )

    density_rows = []
    for n_e in [1.0e12, 1.0e13, n_visible_m3, n_sat_m3, 1.0e16]:
        density_rows.append(
            {
                "low_energy_density_m3": n_e,
                "maxwell_relaxation_time_s": maxwell_time_s(n_e, mu_e),
                "flux_required_m2_s": flux_for_density_m2_s(n_e, lambda_i_m, nu_att_s),
                "relative_to_tau_rrea": maxwell_time_s(n_e, mu_e) / tau_rrea_s,
            }
        )

    area_rows = []
    radii = [args.seed_radius_m, 50.0, 100.0, 200.0, 500.0, args.domain_radius_m]
    for radius_m in radii:
        area = math.pi * radius_m * radius_m
        cap = cap_count_for_area(area, lambda_i_m, nu_att_s, mu_e)
        for density in [n_visible_m3, n_sat_m3]:
            active_volume = area * args.acceleration_length_m
            low_count = density * active_volume
            area_rows.append(
                {
                    "radius_m": radius_m,
                    "area_m2": area,
                    "active_length_m": args.acceleration_length_m,
                    "density_target_m3": density,
                    "real_low_energy_electrons_in_volume": low_count,
                    "macro_equivalent_at_strongest_seed_weight": low_count / strongest_weight,
                    "high_energy_cap_count_formula": cap,
                }
            )

    cap_radius_rows = []
    for cap in [1.0e16, 1.0e17, 4.0e17, 1.0e18]:
        cap_radius_rows.append(
            {
                "target_high_energy_cap": cap,
                "required_area_m2": math.pi
                * radius_for_cap(cap, lambda_i_m, nu_att_s, mu_e) ** 2,
                "required_radius_m": radius_for_cap(cap, lambda_i_m, nu_att_s, mu_e),
            }
        )

    summary = {
        "eta": eta,
        "electric_field_v_per_m": efield_v_m,
        "electric_field_kv_per_cm": efield_v_m / 1.0e5,
        "final_time_s": t_end_s,
        "tau_rrea_s": tau_rrea_s,
        "attachment_time_s": tau_att_s,
        "attachment_frequency_s": nu_att_s,
        "ionization_mean_free_path_m": lambda_i_m,
        "n_visible_quench_m3": n_visible_m3,
        "n_saturation_m3": n_sat_m3,
        "electron_mobility_m2_per_vs": mu_e,
        "mobility_source": "calibrated_from_n_sat_and_tau_rrea"
        if args.mobility_m2_per_vs is None
        else "user_supplied",
        "strongest_injection_rate_per_s": max(injection_rates()),
        "strongest_case_injected_physical_electrons": strongest_injected,
        "strongest_case_seed_weight_for_max_macro_particles": strongest_weight,
        "max_seed_macro_particles": args.max_seed_macro_particles,
        "radius_for_1e17_cap_m": radius_for_cap(1.0e17, lambda_i_m, nu_att_s, mu_e),
    }

    analytic_targets = [
        {"quantity": "E_for_eta_0p25_V_per_m", "value": field_for_eta_v_per_m(0.25), "unit": "V/m"},
        {"quantity": "E_for_selected_eta_V_per_m", "value": efield_v_m, "unit": "V/m"},
        {"quantity": "calibrated_mu_e", "value": mu_e, "unit": "m2/V/s"},
        {"quantity": "tau_M_at_1e14", "value": maxwell_time_s(n_visible_m3, mu_e), "unit": "s"},
        {"quantity": "tau_M_at_1e15", "value": maxwell_time_s(n_sat_m3, mu_e), "unit": "s"},
        {"quantity": "flux_for_1e14", "value": flux_for_density_m2_s(n_visible_m3, lambda_i_m, nu_att_s), "unit": "m-2 s-1"},
        {"quantity": "flux_for_1e15", "value": flux_for_density_m2_s(n_sat_m3, lambda_i_m, nu_att_s), "unit": "m-2 s-1"},
        {"quantity": "strongest_seed_weight_10000_mps", "value": strongest_weight, "unit": "real electrons / MP"},
        {"quantity": "radius_for_1e17_cap", "value": summary["radius_for_1e17_cap_m"], "unit": "m"},
    ]

    return {
        "summary": summary,
        "analytic_targets": analytic_targets,
        "injection_rows": injection_rows,
        "density_rows": density_rows,
        "area_rows": area_rows,
        "cap_radius_rows": cap_radius_rows,
    }


def write_summary_markdown(path: Path, outputs: dict[str, object]) -> None:
    summary = outputs["summary"]
    assert isinstance(summary, dict)
    lines = [
        "# Gourbin 2024 Analytic Self-Quenching Targets",
        "",
        "This file is generated by `scripts/gourbin_self_quench_estimator.py`.",
        "",
        "## Scalar Targets",
        "",
        f"- Selected density ratio eta: `{summary['eta']:.6g}`.",
        f"- Acceleration field: `{summary['electric_field_v_per_m']:.6g} V/m` "
        f"(`{summary['electric_field_kv_per_cm']:.6g} kV/cm`).",
        f"- RREA characteristic time: `{summary['tau_rrea_s']:.6g} s`.",
        f"- Attachment time: `{summary['attachment_time_s']:.6g} s`.",
        f"- Ionization mean free path: `{summary['ionization_mean_free_path_m']:.6g} m`.",
        f"- Calibrated electron mobility: `{summary['electron_mobility_m2_per_vs']:.6g} m2/V/s` "
        f"({summary['mobility_source']}).",
        f"- Strongest-case injected physical electrons at final time: "
        f"`{summary['strongest_case_injected_physical_electrons']:.6g}`.",
        f"- Seed weight for a 10,000 macro-particle pilot in the strongest case: "
        f"`{summary['strongest_case_seed_weight_for_max_macro_particles']:.6g}` real electrons/MP.",
        f"- Radius implied by a `1e17` high-energy cap in the analytic formula: "
        f"`{summary['radius_for_1e17_cap_m']:.6g} m`.",
        "",
        "## Interpretation",
        "",
        "The field-collapse threshold is a weighted low-energy electron density, "
        "not the number of computational macro-particles.  A local density of "
        "`1e14 m^-3` gives an early visible conductivity effect, while "
        "`1e15 m^-3` makes the Maxwell relaxation time comparable to the RREA "
        "growth time by construction.",
        "",
        "Detailed CSV outputs:",
        "",
        "- `analytic_targets.csv`",
        "- `analytic_injection_macro_weights.csv`",
        "- `analytic_density_thresholds.csv`",
        "- `analytic_area_caps.csv`",
        "- `analytic_cap_radii.csv`",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--results-dir", type=Path, default=DEFAULT_RESULTS_DIR)
    parser.add_argument("--eta", type=float, default=0.25)
    parser.add_argument("--final-time-us", type=float, default=1.67)
    parser.add_argument("--lambda-i-mm", type=float, default=2.0)
    parser.add_argument("--attachment-time-us", type=float, default=0.5)
    parser.add_argument("--tau-rrea-us", type=float, default=0.516)
    parser.add_argument("--n-visible-m3", type=float, default=1.0e14)
    parser.add_argument("--n-sat-m3", type=float, default=1.0e15)
    parser.add_argument("--mobility-m2-per-vs", type=float)
    parser.add_argument("--seed-radius-m", type=float, default=42.0)
    parser.add_argument("--domain-radius-m", type=float, default=1_200.0)
    parser.add_argument("--acceleration-length-m", type=float, default=400.0)
    parser.add_argument("--max-seed-macro-particles", type=int, default=10_000)
    args = parser.parse_args()

    outputs = build_outputs(args)
    out = args.results_dir
    out.mkdir(parents=True, exist_ok=True)

    write_csv(out / "analytic_targets.csv", outputs["analytic_targets"])  # type: ignore[arg-type]
    write_csv(out / "analytic_injection_macro_weights.csv", outputs["injection_rows"])  # type: ignore[arg-type]
    write_csv(out / "analytic_density_thresholds.csv", outputs["density_rows"])  # type: ignore[arg-type]
    write_csv(out / "analytic_area_caps.csv", outputs["area_rows"])  # type: ignore[arg-type]
    write_csv(out / "analytic_cap_radii.csv", outputs["cap_radius_rows"])  # type: ignore[arg-type]
    (out / "analytic_summary.json").write_text(
        json.dumps(outputs["summary"], indent=2, sort_keys=True),
        encoding="utf-8",
    )
    write_summary_markdown(out / "analytic_summary.md", outputs)
    print(f"Wrote analytic targets to {out}")


if __name__ == "__main__":
    main()
