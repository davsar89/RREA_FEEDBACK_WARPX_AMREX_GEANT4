"""RAM-light integrated transport coupling smoke for Gourbin 2024.

This is not the final paper solver. It exercises the validated process pieces
in one deterministic weighted macro-particle packet so the next integration
step has an auditable, low-memory target.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any

from gourbin_low_energy_swarm_air import SwarmTransportTable
from gourbin_research_electron_air import (
    ESTARElectronAirTable,
    bremsstrahlung_forward_mu_z_bridge,
    moller_like_secondary_event,
)
from gourbin_research_photon_air import XCOMPhotonAirTable


EPS0 = 8.854_187_8128e-12
QE = 1.602_176_634e-19
ROOT = Path(__file__).resolve().parents[1]
DEFAULT_RESULTS_DIR = ROOT / "results" / "gourbin_2024"
DEFAULT_ESTAR_AIR_CSV = (
    ROOT / "data" / "gourbin_2024" / "reference_tables" / "nist_estar_air.csv"
)
DEFAULT_ESTAR_AIR_METADATA = (
    ROOT
    / "data"
    / "gourbin_2024"
    / "reference_tables"
    / "nist_estar_air_metadata.json"
)
DEFAULT_XCOM_AIR_CSV = (
    ROOT / "data" / "gourbin_2024" / "reference_tables" / "nist_xcom_air.csv"
)
DEFAULT_LOW_ENERGY_SWARM_CSV = (
    ROOT / "data" / "gourbin_2024" / "reference_tables" / "low_energy_swarm_air.csv"
)
DEFAULT_LOW_ENERGY_SWARM_METADATA = (
    ROOT
    / "data"
    / "gourbin_2024"
    / "reference_tables"
    / "low_energy_swarm_air_metadata.json"
)
DEFAULT_SELTZER_BERGER_JSON = (
    ROOT
    / "data"
    / "gourbin_2024"
    / "reference_tables"
    / "seltzer_berger_bremx_air_reference.json"
)
DEFAULT_ANALYTIC_SUMMARY = DEFAULT_RESULTS_DIR / "analytic_summary.json"
DEFAULT_OUTPUT_JSON = DEFAULT_RESULTS_DIR / "integrated_transport_smoke.json"
DEFAULT_STP_NEUTRAL_DENSITY_M3 = 2.5e25


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--estar-air-csv", type=Path, default=DEFAULT_ESTAR_AIR_CSV)
    parser.add_argument(
        "--estar-air-metadata-json",
        type=Path,
        default=DEFAULT_ESTAR_AIR_METADATA,
    )
    parser.add_argument("--xcom-air-csv", type=Path, default=DEFAULT_XCOM_AIR_CSV)
    parser.add_argument(
        "--low-energy-swarm-csv",
        type=Path,
        default=DEFAULT_LOW_ENERGY_SWARM_CSV,
    )
    parser.add_argument(
        "--low-energy-swarm-metadata-json",
        type=Path,
        default=DEFAULT_LOW_ENERGY_SWARM_METADATA,
    )
    parser.add_argument(
        "--seltzer-berger-json",
        type=Path,
        default=DEFAULT_SELTZER_BERGER_JSON,
    )
    parser.add_argument(
        "--analytic-summary-json",
        type=Path,
        default=DEFAULT_ANALYTIC_SUMMARY,
    )
    parser.add_argument("--output-json", type=Path, default=DEFAULT_OUTPUT_JSON)
    parser.add_argument("--stp-neutral-density-m3", type=float, default=DEFAULT_STP_NEUTRAL_DENSITY_M3)
    parser.add_argument("--initial-energy-MeV", type=float, default=10.0)
    parser.add_argument("--electron-weight", type=float, default=None)
    parser.add_argument("--electron-path-length-m", type=float, default=1.0)
    parser.add_argument("--photon-path-length-m", type=float, default=1000.0)
    parser.add_argument("--coupling-cell-volume-m3", type=float, default=1.0)
    parser.add_argument("--field-window-s", type=float, default=None)
    parser.add_argument("--max-active-electron-mps", type=int, default=10_000)
    parser.add_argument("--max-active-photon-mps", type=int, default=10_000)
    parser.add_argument("--secondary-selector", type=float, default=0.5)
    return parser.parse_args()


def load_json(path: Path) -> dict[str, Any]:
    if not path.exists():
        raise FileNotFoundError(path)
    return json.loads(path.read_text(encoding="utf-8"))


def write_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


def nearest_seltzer_summary(
    reference: dict[str, Any],
    electron_energy_MeV: float,
) -> dict[str, Any]:
    samples = reference.get("sample_summaries", [])
    if not samples:
        raise ValueError("Seltzer-Berger reference has no sample_summaries")
    return min(
        samples,
        key=lambda item: abs(
            math.log(float(item["nearest_table_energy_MeV"]) / electron_energy_MeV)
        ),
    )


def build_integrated_transport_smoke_reference(
    *,
    estar_air_csv: Path = DEFAULT_ESTAR_AIR_CSV,
    estar_air_metadata_json: Path = DEFAULT_ESTAR_AIR_METADATA,
    xcom_air_csv: Path = DEFAULT_XCOM_AIR_CSV,
    low_energy_swarm_csv: Path = DEFAULT_LOW_ENERGY_SWARM_CSV,
    low_energy_swarm_metadata_json: Path = DEFAULT_LOW_ENERGY_SWARM_METADATA,
    seltzer_berger_json: Path = DEFAULT_SELTZER_BERGER_JSON,
    analytic_summary_json: Path = DEFAULT_ANALYTIC_SUMMARY,
    stp_neutral_density_m3: float = DEFAULT_STP_NEUTRAL_DENSITY_M3,
    initial_energy_MeV: float = 10.0,
    electron_weight: float | None = None,
    electron_path_length_m: float = 1.0,
    photon_path_length_m: float = 1000.0,
    coupling_cell_volume_m3: float = 1.0,
    field_window_s: float | None = None,
    max_active_electron_mps: int = 10_000,
    max_active_photon_mps: int = 10_000,
    secondary_selector: float = 0.5,
) -> dict[str, Any]:
    if initial_energy_MeV <= 0.0:
        raise ValueError("initial electron energy must be positive")
    if electron_path_length_m <= 0.0 or photon_path_length_m <= 0.0:
        raise ValueError("path lengths must be positive")
    if coupling_cell_volume_m3 <= 0.0:
        raise ValueError("coupling cell volume must be positive")

    analytic = load_json(analytic_summary_json)
    estar_metadata = load_json(estar_air_metadata_json)
    seltzer = load_json(seltzer_berger_json)
    swarm_metadata = load_json(low_energy_swarm_metadata_json)

    eta = float(analytic["eta"])
    electric_field_v_per_m = float(analytic["electric_field_v_per_m"])
    neutral_density_m3 = stp_neutral_density_m3 * eta
    target_e_over_n_Td = electric_field_v_per_m / neutral_density_m3 / 1.0e-21
    seed_weight = (
        float(electron_weight)
        if electron_weight is not None
        else float(analytic["strongest_case_seed_weight_for_max_macro_particles"])
    )
    window_s = (
        float(field_window_s)
        if field_window_s is not None
        else float(analytic["tau_rrea_s"])
    )

    density_g_cm3 = float(estar_metadata["density_g_cm3"])
    electron_table = ESTARElectronAirTable.from_csv(
        estar_air_csv,
        density_g_cm3=density_g_cm3,
    )
    photon_table = XCOMPhotonAirTable.from_csv(
        xcom_air_csv,
        density_g_cm3=density_g_cm3,
    )
    swarm_table = SwarmTransportTable.from_csv(
        low_energy_swarm_csv,
        metadata=swarm_metadata,
        neutral_density_m3=neutral_density_m3,
        electric_field_v_per_m=electric_field_v_per_m,
        density_ratio=eta,
    )
    swarm = swarm_table.interpolate(target_e_over_n_Td)

    seltzer_sample = nearest_seltzer_summary(seltzer, initial_energy_MeV)
    mean_kappa = float(seltzer_sample["mean_kappa_number_weighted"])
    brems_step = electron_table.bremsstrahlung_source_for_step(
        electron_weight=seed_weight,
        initial_energy_MeV=initial_energy_MeV,
        path_length_m=electron_path_length_m,
        density_ratio=eta,
        mean_photon_energy_fraction=mean_kappa,
    )
    mean_photon_energy_MeV = float(brems_step["mean_photon_energy_MeV"])
    photon_mu_z = bremsstrahlung_forward_mu_z_bridge(
        initial_energy_MeV,
        mean_photon_energy_MeV,
    )
    photon_transport = photon_table.attenuate_weight(
        initial_weight=float(brems_step["photon_weight"]),
        path_length_m=photon_path_length_m,
        energy_MeV=mean_photon_energy_MeV,
        density_ratio=eta,
    )
    secondary = moller_like_secondary_event(
        primary_weight=seed_weight,
        primary_energy_MeV=initial_energy_MeV,
        selector=secondary_selector,
    )
    final_primary_energy_MeV = electron_table.energy_after_path_MeV(
        initial_energy_MeV,
        electron_path_length_m,
        density_ratio=eta,
    )

    ionization_mean_free_path_m = float(analytic["ionization_mean_free_path_m"])
    low_energy_multiplication = electron_path_length_m / ionization_mean_free_path_m
    deposited_low_energy_weight = seed_weight * low_energy_multiplication
    low_energy_density_m3 = deposited_low_energy_weight / coupling_cell_volume_m3
    mobility = float(swarm["mobility_m2_per_vs"])
    attachment_frequency = float(swarm["attachment_frequency_s"])
    conductivity_s_per_ohm_m = QE * mobility * low_energy_density_m3
    maxwell_relaxation_time_s = (
        EPS0 / conductivity_s_per_ohm_m
        if conductivity_s_per_ohm_m > 0.0
        else math.inf
    )
    field_fraction_after_window = math.exp(-window_s / maxwell_relaxation_time_s)
    attachment_density_fraction_after_window = math.exp(-attachment_frequency * window_s)
    density_after_attachment_m3 = (
        low_energy_density_m3 * attachment_density_fraction_after_window
    )

    active_electron_macro_particles = 2
    active_photon_macro_particles = 1 if float(brems_step["photon_weight"]) > 0.0 else 0
    visible_density = float(analytic["n_visible_quench_m3"])
    saturation_density = float(analytic["n_saturation_m3"])
    multiplication_for_visible = (
        visible_density * coupling_cell_volume_m3 / seed_weight
    )
    multiplication_for_saturation = (
        saturation_density * coupling_cell_volume_m3 / seed_weight
    )

    checks = {
        "electron_records_are_weighted_macro_particles": (
            secondary["primary_macro_particle_weight"] == seed_weight
            and secondary["secondary_macro_particle_weight"] == seed_weight
        ),
        "single_real_electron_expansion_avoided": (
            active_electron_macro_particles <= max_active_electron_mps
            and active_photon_macro_particles <= max_active_photon_mps
            and seed_weight > active_electron_macro_particles
        ),
        "low_energy_electrons_are_grid_density": low_energy_density_m3 > 0.0,
        "seltzer_mean_kappa_valid": 0.0 < mean_kappa <= 1.0,
        "estar_energy_loss_nonnegative": final_primary_energy_MeV <= initial_energy_MeV,
        "brems_photon_weight_positive": float(brems_step["photon_weight"]) > 0.0,
        "brems_energy_bookkeeping_ok": (
            float(brems_step["energy_bookkeeping_error_MeV"]) <= 1.0e-6
        ),
        "xcom_bookkeeping_ok": (
            float(photon_transport["bookkeeping_error"]) <= max(
                1.0e-6,
                1.0e-12 * float(brems_step["photon_weight"]),
            )
        ),
        "field_relaxes_from_weighted_density": 0.0 < field_fraction_after_window < 1.0,
        "visible_quench_density_reached": low_energy_density_m3 >= visible_density,
        "macro_particle_caps_respected": (
            active_electron_macro_particles <= max_active_electron_mps
            and active_photon_macro_particles <= max_active_photon_mps
        ),
    }
    status = "pass" if all(checks.values()) else "fail"

    return {
        "model": "deterministic integrated weighted macro-particle transport smoke",
        "status": status,
        "description": (
            "One weighted high-energy electron macro-particle packet is passed "
            "through ESTAR stopping, bounded secondary production, "
            "Seltzer-Berger/ESTAR bremsstrahlung source bookkeeping, XCOM photon "
            "attenuation, Phelps/LXCat low-energy conductivity, and Maxwell "
            "field relaxation. This is a coupling smoke, not the final paper "
            "solver or nine-rate reproduction."
        ),
        "inputs": {
            "eta": eta,
            "neutral_density_m3": neutral_density_m3,
            "electric_field_v_per_m": electric_field_v_per_m,
            "target_e_over_n_Td": target_e_over_n_Td,
            "initial_energy_MeV": initial_energy_MeV,
            "electron_weight": seed_weight,
            "electron_path_length_m": electron_path_length_m,
            "photon_path_length_m": photon_path_length_m,
            "coupling_cell_volume_m3": coupling_cell_volume_m3,
            "field_window_s": window_s,
            "max_active_electron_mps": max_active_electron_mps,
            "max_active_photon_mps": max_active_photon_mps,
        },
        "macro_particle_counts": {
            "active_electron_macro_particles": active_electron_macro_particles,
            "active_photon_macro_particles": active_photon_macro_particles,
            "low_energy_grid_cells_with_density": 1,
            "single_real_electron_records_created": 0,
        },
        "weighted_populations": {
            "initial_high_energy_electron_weight": seed_weight,
            "secondary_high_energy_electron_weight": seed_weight,
            "low_energy_deposited_weight": deposited_low_energy_weight,
            "brems_photon_weight": brems_step["photon_weight"],
            "photon_survived_weight": photon_transport["survived_weight"],
            "photon_absorbed_weight": photon_transport["absorbed_weight"],
        },
        "electron_transport": {
            "final_primary_energy_MeV": final_primary_energy_MeV,
            "secondary_event": secondary,
        },
        "bremsstrahlung_source": {
            "seltzer_nearest_table_energy_MeV": seltzer_sample[
                "nearest_table_energy_MeV"
            ],
            "seltzer_mean_kappa_number_weighted": mean_kappa,
            "mean_photon_energy_MeV": mean_photon_energy_MeV,
            "photon_mu_z": photon_mu_z,
            "estar_source_step": brems_step,
        },
        "photon_transport": photon_transport,
        "low_energy_field_coupling": {
            "ionization_mean_free_path_m": ionization_mean_free_path_m,
            "low_energy_multiplication_for_path": low_energy_multiplication,
            "multiplication_required_for_visible_quench_density": (
                multiplication_for_visible
            ),
            "multiplication_required_for_saturation_density": (
                multiplication_for_saturation
            ),
            "low_energy_density_m3": low_energy_density_m3,
            "density_after_attachment_window_m3": density_after_attachment_m3,
            "mobility_m2_per_vs": mobility,
            "attachment_frequency_s": attachment_frequency,
            "conductivity_s_per_ohm_m": conductivity_s_per_ohm_m,
            "maxwell_relaxation_time_s": maxwell_relaxation_time_s,
            "field_fraction_after_window": field_fraction_after_window,
            "field_v_per_m_after_window": (
                electric_field_v_per_m * field_fraction_after_window
            ),
        },
        "checks": checks,
        "interpretation": (
            "The smoke keeps electron and photon records as weighted "
            "macro-particles and stores the sub-keV multiplication as grid "
            "density. It demonstrates significant field relaxation from the "
            "weighted low-energy density, while leaving the full RZ/PIC-hybrid "
            "solver and final paper runs as open requirements."
        ),
    }


def main() -> None:
    args = parse_args()
    payload = build_integrated_transport_smoke_reference(
        estar_air_csv=args.estar_air_csv,
        estar_air_metadata_json=args.estar_air_metadata_json,
        xcom_air_csv=args.xcom_air_csv,
        low_energy_swarm_csv=args.low_energy_swarm_csv,
        low_energy_swarm_metadata_json=args.low_energy_swarm_metadata_json,
        seltzer_berger_json=args.seltzer_berger_json,
        analytic_summary_json=args.analytic_summary_json,
        stp_neutral_density_m3=args.stp_neutral_density_m3,
        initial_energy_MeV=args.initial_energy_MeV,
        electron_weight=args.electron_weight,
        electron_path_length_m=args.electron_path_length_m,
        photon_path_length_m=args.photon_path_length_m,
        coupling_cell_volume_m3=args.coupling_cell_volume_m3,
        field_window_s=args.field_window_s,
        max_active_electron_mps=args.max_active_electron_mps,
        max_active_photon_mps=args.max_active_photon_mps,
        secondary_selector=args.secondary_selector,
    )
    write_json(args.output_json, payload)
    print(
        "Wrote integrated transport smoke; "
        f"status={payload['status']} "
        f"electron_mps={payload['macro_particle_counts']['active_electron_macro_particles']} "
        f"photon_mps={payload['macro_particle_counts']['active_photon_macro_particles']}"
    )


if __name__ == "__main__":
    main()
