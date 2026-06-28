"""Run a bounded integrated research-path smoke for the Gourbin solver.

This is not a paper-run promotion script. It exercises the reduced RZ solver
with the research reference-table path enabled end to end, while keeping
macro-particle counts intentionally small for local RAM safety.
"""

from __future__ import annotations

import argparse
import json
from dataclasses import asdict
from pathlib import Path
from typing import Any

from gourbin_reduced_rz_model import (
    DEFAULT_OUTPUT_DIR,
    ReducedConfig,
    ReducedRZSimulation,
    save_case_outputs,
    write_scan_summary,
)


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_SMOKE_DIR = ROOT / "results" / "gourbin_2024" / "integrated_research_solver_smoke"
DEFAULT_PROFILE_JSON = ROOT / "runs_gourbin_2024" / "research_solver_profile.json"
DEFAULT_SWARM_JSON = ROOT / "results" / "gourbin_2024" / "low_energy_swarm_consistency.json"

REQUIRED_CASE_FILES = [
    "time_series.csv",
    "density_profile.csv",
    "field_profile.csv",
    "summary.json",
    "field_collapse_metrics.json",
    "macro_particle_counts.csv",
    "low_energy_density_lt_1keV.npz",
]


def workspace_path(path: Path | str) -> str:
    item = Path(path)
    try:
        return str(item.resolve().relative_to(ROOT))
    except (OSError, ValueError):
        return str(path)


def load_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def swarm_transport_values(path: Path) -> tuple[float, float]:
    payload = load_json(path)
    values = payload.get("interpolated_swarm_values", {})
    mobility = float(values["mobility_m2_per_vs"])
    attachment_frequency = float(values["attachment_frequency_s"])
    if mobility <= 0.0 or attachment_frequency <= 0.0:
        raise ValueError("swarm mobility and attachment frequency must be positive")
    return mobility, attachment_frequency


def build_config(args: argparse.Namespace, mobility: float, attachment_frequency: float) -> ReducedConfig:
    return ReducedConfig(
        dt_s=args.dt_ns * 1.0e-9,
        dr_m=args.dr_m,
        dz_m=args.dz_m,
        max_seed_macro_particles=args.max_seed_macro_particles,
        max_active_electron_mps=args.max_active_electron_mps,
        max_active_photon_mps=args.max_active_photon_mps,
        max_active_positron_mps=args.max_active_positron_mps,
        seed_sampling_mode="stratified",
        particle_escape_mode="absorb",
        growth_rate_scale=args.growth_rate_scale,
        ionization_source_scale=args.ionization_source_scale,
        electron_energy_loss_model="estar",
        photon_source_spectrum_model="seltzer_berger",
        photon_source_angular_model="bethe_heitler",
        photon_spectrum_bin_count=args.photon_spectrum_bin_count,
        photon_spectrum_min_energy_eV=1_000.0,
        photon_attenuation_model="xcom_events",
        photon_interaction_angular_bins=args.photon_interaction_angular_bins,
        photon_yield_per_growth_electron=args.photon_yield_per_growth_electron,
        photon_yield_per_path_length_m=args.photon_yield_per_path_length_m,
        enable_electron_multiple_scattering=True,
        electron_mobility_m2_per_vs=mobility,
        attachment_time_s=1.0 / attachment_frequency,
        radial_diffusion_sqrt_m=0.0,
        split_weight_factor=0.0,
        output_interval_steps=args.output_interval_steps,
    )


def build_profile(
    cfg: ReducedConfig,
    *,
    output_dir: Path,
    summary_json: Path,
    swarm_json: Path,
    status: str,
) -> dict[str, Any]:
    return {
        "description": "Integrated research-path reduced RZ solver profile for Gourbin 2024.",
        "status": status,
        "solver_id": "integrated_research_reduced_rz_v1",
        "solver_script": "scripts/gourbin_reduced_rz_model.py",
        "smoke_driver": "scripts/gourbin_integrated_research_solver_smoke.py",
        "smoke_summary": workspace_path(summary_json),
        "smoke_output_dir": workspace_path(output_dir),
        "weighted_macro_particle_policy": {
            "uses_weighted_macro_particle_electrons": True,
            "uses_single_real_electron_records": False,
            "low_energy_electrons_are_grid_density": True,
            "macro_particle_counts_reported_separately": True,
            "charge_current_and_density_deposition_use_weights": True,
        },
        "legacy_table_policy": {
            "uses_legacy_mcc_cross_sections": False,
            "legacy_mcc_cross_sections_disallowed_for_final": True,
        },
        "coupled_research_processes": {
            "electron_stopping": cfg.electron_energy_loss_model,
            "electron_multiple_scattering": cfg.enable_electron_multiple_scattering,
            "seed_sampling": cfg.seed_sampling_mode,
            "bremsstrahlung_spectrum": cfg.photon_source_spectrum_model,
            "bremsstrahlung_angular_model": cfg.photon_source_angular_model,
            "photon_interactions": cfg.photon_attenuation_model,
            "low_energy_mobility_attachment_source": workspace_path(swarm_json),
            "field_relaxation": "conductivity_coupled_maxwell_relaxation",
            "macro_particle_merging": "enabled_by_solver_caps",
        },
        "reference_tables": {
            "estar_air_csv": cfg.estar_air_csv,
            "xcom_air_csv": cfg.xcom_air_csv,
            "seltzer_berger_mixture_csv": cfg.seltzer_berger_mixture_csv,
            "low_energy_swarm_consistency_json": workspace_path(swarm_json),
        },
        "bounded_local_smoke_config": {
            "rate_per_s": None,
            "dt_s": cfg.dt_s,
            "dr_m": cfg.dr_m,
            "dz_m": cfg.dz_m,
            "max_seed_macro_particles": cfg.max_seed_macro_particles,
            "max_active_electron_mps": cfg.max_active_electron_mps,
            "max_active_photon_mps": cfg.max_active_photon_mps,
            "max_active_positron_mps": cfg.max_active_positron_mps,
            "photon_spectrum_bin_count": cfg.photon_spectrum_bin_count,
        },
    }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_SMOKE_DIR)
    parser.add_argument("--profile-json", type=Path, default=DEFAULT_PROFILE_JSON)
    parser.add_argument("--swarm-json", type=Path, default=DEFAULT_SWARM_JSON)
    parser.add_argument("--rate", type=float, default=2.94e21)
    parser.add_argument("--dt-ns", type=float, default=5.0)
    parser.add_argument("--dr-m", type=float, default=20.0)
    parser.add_argument("--dz-m", type=float, default=20.0)
    parser.add_argument("--max-seed-macro-particles", type=int, default=512)
    parser.add_argument("--max-active-electron-mps", type=int, default=512)
    parser.add_argument("--max-active-photon-mps", type=int, default=512)
    parser.add_argument("--max-active-positron-mps", type=int, default=256)
    parser.add_argument("--growth-rate-scale", type=float, default=1.0)
    parser.add_argument("--ionization-source-scale", type=float, default=0.01)
    parser.add_argument("--photon-yield-per-growth-electron", type=float, default=0.2)
    parser.add_argument("--photon-yield-per-path-length-m", type=float, default=2.0e-5)
    parser.add_argument("--photon-spectrum-bin-count", type=int, default=4)
    parser.add_argument("--photon-interaction-angular-bins", type=int, default=32)
    parser.add_argument("--output-interval-steps", type=int, default=10)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    mobility, attachment_frequency = swarm_transport_values(args.swarm_json)
    cfg = build_config(args, mobility, attachment_frequency)

    args.output_dir.mkdir(parents=True, exist_ok=True)
    sim = ReducedRZSimulation(cfg, args.rate)
    case = sim.run()
    save_case_outputs(args.output_dir, case, cfg, strongest=True)
    write_scan_summary(args.output_dir, [case], cfg, target_bands=None)

    case_dir = args.output_dir / f"rate_{args.rate:.2e}".replace("+", "")
    final = case["final"]
    required_files_present = {
        name: (case_dir / name).exists() for name in REQUIRED_CASE_FILES
    }
    active_counts = {
        "electron_mps": int(final["active_electron_macro_particles"]),
        "photon_mps": int(final["active_photon_macro_particles"]),
        "positron_mps": int(final.get("active_positron_macro_particles", 0)),
    }
    cap_ok = (
        active_counts["electron_mps"] <= cfg.max_active_electron_mps
        and active_counts["photon_mps"] <= cfg.max_active_photon_mps
        and active_counts["positron_mps"] <= cfg.max_active_positron_mps
    )
    process_activity = {
        "weighted_electrons_total": float(final["weighted_electrons_total"]),
        "weighted_photons_total": float(final["weighted_photons_total"]),
        "absorbed_photon_physical": float(final["absorbed_photon_physical"]),
        "created_photon_physical": float(final["created_photon_physical"]),
        "low_energy_source_physical": float(final["low_energy_source_physical"]),
        "max_low_energy_density_m3": float(final["max_low_energy_density_m3"]),
        "electron_mean_energy_eV_weighted": float(final["electron_mean_energy_eV_weighted"]),
        "photon_mean_energy_eV_weighted": float(final["photon_mean_energy_eV_weighted"]),
    }
    status = (
        "pass"
        if cap_ok
        and all(required_files_present.values())
        and process_activity["weighted_electrons_total"] > 0.0
        and process_activity["weighted_photons_total"] > 0.0
        and process_activity["created_photon_physical"] > 0.0
        and process_activity["low_energy_source_physical"] > 0.0
        else "fail"
    )
    summary = {
        "description": "Bounded integrated reduced RZ research-path solver smoke.",
        "status": status,
        "injection_rate_per_s": args.rate,
        "output_dir": workspace_path(args.output_dir),
        "case_dir": workspace_path(case_dir),
        "required_files_present": required_files_present,
        "legacy_mcc_cross_sections_used": False,
        "single_real_electron_records_created": 0,
        "active_macro_particle_counts": active_counts,
        "macro_particle_caps": {
            "electron_mps": cfg.max_active_electron_mps,
            "photon_mps": cfg.max_active_photon_mps,
            "positron_mps": cfg.max_active_positron_mps,
        },
        "process_activity": process_activity,
        "config": asdict(cfg),
    }
    summary_path = args.output_dir / "integrated_research_solver_smoke_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    profile = build_profile(
        cfg,
        output_dir=args.output_dir,
        summary_json=summary_path,
        swarm_json=args.swarm_json,
        status="pass" if status == "pass" else "smoke_failed",
    )
    profile["bounded_local_smoke_config"]["rate_per_s"] = args.rate
    args.profile_json.parent.mkdir(parents=True, exist_ok=True)
    args.profile_json.write_text(json.dumps(profile, indent=2) + "\n", encoding="utf-8")
    print(
        "Wrote integrated research solver smoke "
        f"status={status} to {workspace_path(summary_path)}"
    )


if __name__ == "__main__":
    main()
