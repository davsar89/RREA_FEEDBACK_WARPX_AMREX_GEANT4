"""Run the reduced RZ model with selected low-energy swarm transport values.

This is a lightweight sensitivity run, not a final paper-grade simulation. It
keeps the same macro-particle caps as the reduced scans and uses macro-particle
weights for physical electron/photon populations.
"""

from __future__ import annotations

import argparse
import json
from dataclasses import asdict
from pathlib import Path
from typing import Any

from gourbin_reduced_rz_model import (
    ReducedConfig,
    ReducedRZSimulation,
    injection_rates,
    load_target_bands,
    make_plots,
    save_case_outputs,
    write_scan_summary,
)


DEFAULT_SWARM_JSON = Path("results/gourbin_2024/low_energy_swarm_consistency.json")
DEFAULT_OUTPUT_DIR = Path("results/gourbin_2024/reduced_rz_phelps_swarm")
DEFAULT_TARGET_JSON = Path("data/gourbin_2024/figure_targets.json")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--swarm-json", type=Path, default=DEFAULT_SWARM_JSON)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--target-json", type=Path, default=DEFAULT_TARGET_JSON)
    parser.add_argument("--dt-ns", type=float, default=2.5)
    parser.add_argument("--dr-m", type=float, default=5.0)
    parser.add_argument("--dz-m", type=float, default=5.0)
    parser.add_argument("--max-active-electron-mps", type=int, default=10_000)
    parser.add_argument("--max-active-photon-mps", type=int, default=10_000)
    parser.add_argument("--max-seed-macro-particles", type=int, default=10_000)
    parser.add_argument("--growth-rate-scale", type=float, default=4.5)
    parser.add_argument("--ionization-source-scale", type=float, default=0.02)
    parser.add_argument("--column-conductivity-fraction", type=float, default=0.5)
    parser.add_argument("--conductivity-density-multiplier", type=float, default=90.0)
    parser.add_argument("--photon-yield-per-growth-electron", type=float, default=1.1)
    parser.add_argument("--photon-yield-per-path-length-m", type=float, default=1.5e-4)
    parser.add_argument("--random-seed", type=int, default=24608922)
    parser.add_argument("--split-weight-factor", type=float, default=0.0)
    parser.add_argument("--rates", nargs="*", type=float)
    return parser.parse_args()


def load_swarm_values(path: Path) -> dict[str, Any]:
    payload = json.loads(path.read_text(encoding="utf-8"))
    values = payload.get("interpolated_swarm_values", {})
    mobility = float(values.get("mobility_m2_per_vs", 0.0) or 0.0)
    attachment_frequency = float(values.get("attachment_frequency_s", 0.0) or 0.0)
    if mobility <= 0.0:
        raise ValueError(f"{path} does not contain a positive swarm mobility.")
    if attachment_frequency <= 0.0:
        raise ValueError(f"{path} does not contain a positive attachment frequency.")
    if not values.get("bracketed"):
        raise ValueError(f"{path} does not bracket the modeled reduced field.")
    if not values.get("attachment_bracketed"):
        raise ValueError(f"{path} does not bracket attachment at the modeled field.")
    return {
        "source_path": str(path),
        "source_id": values.get("source_id"),
        "e_over_n_Td": values.get("e_over_n_Td"),
        "mobility_m2_per_vs": mobility,
        "attachment_frequency_s": attachment_frequency,
        "attachment_time_s": 1.0 / attachment_frequency,
        "drift_velocity_m_per_s": values.get("drift_velocity_m_per_s"),
        "mean_energy_eV": values.get("mean_energy_eV"),
    }


def main() -> None:
    args = parse_args()
    swarm = load_swarm_values(args.swarm_json)
    cfg = ReducedConfig(
        dt_s=args.dt_ns * 1.0e-9,
        dr_m=args.dr_m,
        dz_m=args.dz_m,
        max_active_electron_mps=args.max_active_electron_mps,
        max_active_photon_mps=args.max_active_photon_mps,
        max_seed_macro_particles=args.max_seed_macro_particles,
        growth_rate_scale=args.growth_rate_scale,
        ionization_source_scale=args.ionization_source_scale,
        column_conductivity_fraction=args.column_conductivity_fraction,
        conductivity_density_multiplier=args.conductivity_density_multiplier,
        electron_mobility_m2_per_vs=float(swarm["mobility_m2_per_vs"]),
        attachment_time_s=float(swarm["attachment_time_s"]),
        photon_yield_per_growth_electron=args.photon_yield_per_growth_electron,
        photon_yield_per_path_length_m=args.photon_yield_per_path_length_m,
        random_seed=args.random_seed,
        split_weight_factor=args.split_weight_factor,
    )

    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    rates = args.rates if args.rates else injection_rates()
    cases = []
    for rate in rates:
        print(f"Running Phelps/LXCat swarm sensitivity rate {rate:.2e} s^-1")
        sim = ReducedRZSimulation(cfg, rate)
        case = sim.run()
        cases.append(case)
        save_case_outputs(out, case, cfg, strongest=(rate == max(rates)))

    target_bands = load_target_bands(args.target_json)
    write_scan_summary(out, cases, cfg, target_bands)
    make_plots(out, cases, cfg, target_bands)

    metadata = {
        "purpose": "reduced RZ sensitivity using selected low-energy swarm table values",
        "status": "prototype_sensitivity",
        "swarm_values": swarm,
        "macro_particle_semantics": (
            "Tracked electron and photon objects are weighted macro-particles. "
            "weighted_* totals estimate physical populations; macro_* totals are "
            "the bounded numerical particle counts."
        ),
        "rates_per_s": rates,
        "config": asdict(cfg),
    }
    (out / "swarm_coupling_metadata.json").write_text(
        json.dumps(metadata, indent=2, sort_keys=True), encoding="utf-8"
    )
    print(f"Wrote Phelps/LXCat swarm sensitivity outputs to {out}")


if __name__ == "__main__":
    main()
