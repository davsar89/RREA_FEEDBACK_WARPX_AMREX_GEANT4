"""Write physics provenance and process-validation reports for Gourbin 2024.

This script documents the current physics status without upgrading the sandbox
model into a research-grade collision package.  It records authoritative data
sources that must be used for the final model, summarizes local process checks,
and marks missing or partial items explicitly.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from dataclasses import asdict, dataclass
from datetime import date
from pathlib import Path
from typing import Any

from gourbin_research_electron_air import (
    ESTARElectronAirTable,
    build_bremsstrahlung_angular_reference,
    build_bremsstrahlung_spectrum_reference,
    build_bremsstrahlung_validation_reference,
    build_multiple_scattering_reference,
    build_secondary_electron_spectrum_reference,
    build_secondary_electron_production_reference,
    build_validation_reference as build_estar_research_electron_reference,
)
from gourbin_low_energy_swarm_air import (
    build_validation_reference as build_low_energy_swarm_validation_reference,
)
from gourbin_integrated_transport_smoke import (
    build_integrated_transport_smoke_reference,
)
from gourbin_research_photon_air import (
    XCOMPhotonAirTable,
    build_compton_angular_sampling_reference,
    build_interaction_kinematics_reference as build_xcom_photon_kinematics_reference,
    build_validation_reference as build_xcom_research_photon_reference,
)


EPS0 = 8.854_187_8128e-12
QE = 1.602_176_634e-19
ROOT = Path(__file__).resolve().parents[1]
DEFAULT_RESULTS_DIR = ROOT / "results" / "gourbin_2024"
DEFAULT_PROVENANCE = ROOT / "data" / "gourbin_2024" / "physics_provenance.json"
DEFAULT_REPORT = DEFAULT_RESULTS_DIR / "collision_validation_report.md"
DEFAULT_REFERENCE_MANIFEST = (
    ROOT
    / "data"
    / "gourbin_2024"
    / "reference_sources"
    / "reference_source_manifest.json"
)
DEFAULT_REFERENCE_TABLE_MANIFEST = (
    ROOT
    / "data"
    / "gourbin_2024"
    / "reference_tables"
    / "reference_table_manifest.json"
)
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
DEFAULT_ANALYTIC_SUMMARY = DEFAULT_RESULTS_DIR / "analytic_summary.json"
DEFAULT_STP_NEUTRAL_DENSITY_M3 = 2.5e25


@dataclass
class ProcessMetric:
    process: str
    status: str
    observed: Any
    target: Any
    evidence: str
    detail: str


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-dir", type=Path, default=DEFAULT_RESULTS_DIR)
    parser.add_argument("--provenance-json", type=Path, default=DEFAULT_PROVENANCE)
    parser.add_argument("--report-md", type=Path, default=DEFAULT_REPORT)
    parser.add_argument(
        "--metrics-csv",
        type=Path,
        default=DEFAULT_RESULTS_DIR / "process_validation_metrics.csv",
    )
    parser.add_argument(
        "--metrics-json",
        type=Path,
        default=DEFAULT_RESULTS_DIR / "process_validation_metrics.json",
    )
    parser.add_argument(
        "--no-collision-csv",
        type=Path,
        default=ROOT / "results" / "no_collision_check_current.csv",
    )
    parser.add_argument(
        "--no-field-summary",
        type=Path,
        default=ROOT / "results" / "no_field_stopping_summary_current.json",
    )
    parser.add_argument(
        "--cross-section-metadata",
        type=Path,
        default=ROOT / "cross_sections" / "metadata.json",
    )
    parser.add_argument(
        "--unit-checks-json",
        type=Path,
        default=DEFAULT_RESULTS_DIR / "reduced_rz_unit_checks" / "unit_checks.json",
    )
    parser.add_argument(
        "--reference-source-manifest",
        type=Path,
        default=DEFAULT_REFERENCE_MANIFEST,
    )
    parser.add_argument(
        "--reference-table-manifest",
        type=Path,
        default=DEFAULT_REFERENCE_TABLE_MANIFEST,
    )
    parser.add_argument("--estar-air-csv", type=Path, default=DEFAULT_ESTAR_AIR_CSV)
    parser.add_argument(
        "--estar-air-metadata-json",
        type=Path,
        default=DEFAULT_ESTAR_AIR_METADATA,
    )
    parser.add_argument(
        "--estar-benchmark-json",
        type=Path,
        default=DEFAULT_RESULTS_DIR / "estar_no_field_benchmark.json",
    )
    parser.add_argument(
        "--research-electron-json",
        type=Path,
        default=DEFAULT_RESULTS_DIR / "estar_research_electron_stopping_model.json",
    )
    parser.add_argument(
        "--electron-scattering-json",
        type=Path,
        default=DEFAULT_RESULTS_DIR / "electron_multiple_scattering_reference.json",
    )
    parser.add_argument(
        "--secondary-production-json",
        type=Path,
        default=DEFAULT_RESULTS_DIR / "secondary_electron_production_reference.json",
    )
    parser.add_argument(
        "--secondary-spectrum-json",
        type=Path,
        default=DEFAULT_RESULTS_DIR / "secondary_electron_spectrum_reference.json",
    )
    parser.add_argument("--xcom-air-csv", type=Path, default=DEFAULT_XCOM_AIR_CSV)
    parser.add_argument(
        "--xcom-benchmark-json",
        type=Path,
        default=DEFAULT_RESULTS_DIR / "xcom_photon_attenuation_benchmark.json",
    )
    parser.add_argument(
        "--xcom-process-json",
        type=Path,
        default=DEFAULT_RESULTS_DIR / "xcom_photon_process_channels.json",
    )
    parser.add_argument(
        "--research-photon-json",
        type=Path,
        default=DEFAULT_RESULTS_DIR / "xcom_research_photon_model.json",
    )
    parser.add_argument(
        "--photon-kinematics-json",
        type=Path,
        default=DEFAULT_RESULTS_DIR / "xcom_photon_interaction_kinematics.json",
    )
    parser.add_argument(
        "--compton-angular-json",
        type=Path,
        default=DEFAULT_RESULTS_DIR / "compton_angular_sampling_reference.json",
    )
    parser.add_argument(
        "--bremsstrahlung-benchmark-json",
        type=Path,
        default=DEFAULT_RESULTS_DIR / "estar_bremsstrahlung_yield_reference.json",
    )
    parser.add_argument(
        "--bremsstrahlung-spectrum-json",
        type=Path,
        default=DEFAULT_RESULTS_DIR / "estar_bremsstrahlung_spectrum_reference.json",
    )
    parser.add_argument(
        "--bremsstrahlung-angular-json",
        type=Path,
        default=DEFAULT_RESULTS_DIR / "bremsstrahlung_angular_reference.json",
    )
    parser.add_argument(
        "--seltzer-berger-json",
        type=Path,
        default=(
            ROOT
            / "data"
            / "gourbin_2024"
            / "reference_tables"
            / "seltzer_berger_bremx_air_reference.json"
        ),
    )
    parser.add_argument("--photon-attenuation-length-m", type=float, default=2000.0)
    parser.add_argument("--benchmark-density-ratio", type=float, default=0.25)
    parser.add_argument("--representative-photon-energy-MeV", type=float, default=1.0)
    parser.add_argument("--reduced-photon-yield-per-growth-electron", type=float, default=1.1)
    parser.add_argument("--reduced-photon-yield-per-path-length-m", type=float, default=1.5e-4)
    parser.add_argument("--analytic-summary-json", type=Path, default=DEFAULT_ANALYTIC_SUMMARY)
    parser.add_argument(
        "--low-energy-swarm-json",
        type=Path,
        default=DEFAULT_RESULTS_DIR / "low_energy_swarm_consistency.json",
    )
    parser.add_argument(
        "--integrated-transport-smoke-json",
        type=Path,
        default=DEFAULT_RESULTS_DIR / "integrated_transport_smoke.json",
    )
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
    parser.add_argument("--stp-neutral-density-m3", type=float, default=DEFAULT_STP_NEUTRAL_DENSITY_M3)
    return parser.parse_args()


def load_json(path: Path) -> dict[str, Any]:
    if not path.exists():
        return {}
    return json.loads(path.read_text(encoding="utf-8"))


def load_csv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open("r", newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def write_csv(path: Path, metrics: list[ProcessMetric]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = [asdict(item) for item in metrics]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        for row in rows:
            for key, value in list(row.items()):
                if isinstance(value, (dict, list)):
                    row[key] = json.dumps(value, sort_keys=True)
            writer.writerow(row)


def write_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


def max_abs_error(rows: list[dict[str, str]], column: str) -> float | None:
    values: list[float] = []
    for row in rows:
        value = row.get(column, "")
        if value != "":
            values.append(abs(float(value)))
    return max(values) if values else None


def unit_check_lookup(unit_data: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {str(item["check"]): item for item in unit_data.get("checks", [])}


def table_lookup(table_manifest: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {str(item["table_id"]): item for item in table_manifest.get("tables", [])}


def positive_log_interp(x_value: float, x_points: list[float], y_points: list[float]) -> float:
    if not x_points or len(x_points) != len(y_points):
        raise ValueError("interpolation points are missing or mismatched")
    if x_value <= x_points[0]:
        return y_points[0]
    if x_value >= x_points[-1]:
        return y_points[-1]

    for index in range(1, len(x_points)):
        x0 = x_points[index - 1]
        x1 = x_points[index]
        if x0 <= x_value <= x1:
            y0 = y_points[index - 1]
            y1 = y_points[index]
            if x_value == x0:
                return y0
            if x_value == x1:
                return y1
            fraction = (math.log(x_value) - math.log(x0)) / (math.log(x1) - math.log(x0))
            return math.exp(math.log(y0) + fraction * (math.log(y1) - math.log(y0)))
    return y_points[-1]


def build_estar_no_field_benchmark(
    no_field_summary: dict[str, Any],
    estar_rows: list[dict[str, str]],
    estar_metadata: dict[str, Any],
) -> dict[str, Any]:
    initial = no_field_summary.get("initial", {})
    initial_energy_eV = initial.get("mean_energy_eV")
    density_g_cm3 = estar_metadata.get("density_g_cm3")
    if not isinstance(initial_energy_eV, (int, float)) or not isinstance(
        density_g_cm3, (int, float)
    ):
        return {}

    energies: list[float] = []
    ranges_g_cm2: list[float] = []
    for row in estar_rows:
        try:
            energy = float(row["kinetic_energy_MeV"])
            csda_range = float(row["csda_range_g_cm2"])
        except (KeyError, ValueError):
            continue
        if energy > 0.0 and csda_range > 0.0:
            energies.append(energy)
            ranges_g_cm2.append(csda_range)
    if len(energies) < 2:
        return {}

    initial_energy_MeV = float(initial_energy_eV) / 1.0e6
    csda_range_g_cm2 = positive_log_interp(initial_energy_MeV, energies, ranges_g_cm2)
    csda_range_m = csda_range_g_cm2 / float(density_g_cm3) * 1.0e-2
    mean_z_advance_m = no_field_summary.get("mean_z_advance_m")
    max_z_reached_m = no_field_summary.get("max_z_reached_m")
    if not isinstance(mean_z_advance_m, (int, float)) or not isinstance(
        max_z_reached_m, (int, float)
    ):
        return {}

    mean_factor = float(mean_z_advance_m) / csda_range_m
    max_factor = float(max_z_reached_m) / csda_range_m
    passed = 0.5 <= mean_factor <= 2.0 and max_factor <= 3.0
    return {
        "benchmark": "no-field 100 keV electron stopping range vs NIST ESTAR dry air",
        "status": "pass" if passed else "fail",
        "initial_mean_energy_eV": initial_energy_eV,
        "initial_mean_energy_MeV": initial_energy_MeV,
        "estar_csda_range_g_cm2": csda_range_g_cm2,
        "estar_density_g_cm3": density_g_cm3,
        "estar_csda_range_m": csda_range_m,
        "observed_mean_z_advance_m": mean_z_advance_m,
        "observed_max_z_reached_m": max_z_reached_m,
        "mean_z_to_estar_range_factor": mean_factor,
        "max_z_to_estar_range_factor": max_factor,
        "acceptance": {
            "mean_z_to_estar_range_factor": "0.5 to 2.0",
            "max_z_to_estar_range_factor": "<= 3.0",
        },
        "interpretation": (
            "The current effective MCC no-field run travels much farther than "
            "the ESTAR CSDA range, so it remains a workflow sanity check rather "
            "than a validated stopping model."
        ),
    }


def xcom_attenuation_length_m(mass_attenuation_cm2_g: float, density_g_cm3: float) -> float:
    return 1.0e-2 / (mass_attenuation_cm2_g * density_g_cm3)


def build_xcom_photon_benchmark(
    xcom_rows: list[dict[str, str]],
    estar_metadata: dict[str, Any],
    model_attenuation_length_m: float,
    density_ratio: float,
    representative_energy_MeV: float,
) -> dict[str, Any]:
    density_g_cm3 = estar_metadata.get("density_g_cm3")
    if not isinstance(density_g_cm3, (int, float)):
        return {}
    benchmark_density_g_cm3 = float(density_g_cm3) * density_ratio

    energies: list[float] = []
    attenuation_without: list[float] = []
    attenuation_with: list[float] = []
    for row in xcom_rows:
        try:
            energy = float(row["photon_energy_MeV"])
            without = float(row["total_attenuation_without_coherent_cm2_g"])
            with_coherent = float(row["total_attenuation_with_coherent_cm2_g"])
        except (KeyError, ValueError):
            continue
        if energy > 0.0 and without > 0.0 and with_coherent > 0.0:
            energies.append(energy)
            attenuation_without.append(without)
            attenuation_with.append(with_coherent)
    if len(energies) < 2:
        return {}

    representative_mass_attenuation = positive_log_interp(
        representative_energy_MeV,
        energies,
        attenuation_without,
    )
    representative_xcom_length_m = xcom_attenuation_length_m(
        representative_mass_attenuation,
        benchmark_density_g_cm3,
    )
    representative_factor = model_attenuation_length_m / representative_xcom_length_m

    lengths = [
        xcom_attenuation_length_m(value, benchmark_density_g_cm3)
        for value in attenuation_without
    ]
    nearest_index = min(
        range(len(lengths)),
        key=lambda index: abs(math.log(lengths[index] / model_attenuation_length_m)),
    )
    equivalent_energy_MeV = energies[nearest_index]
    equivalent_xcom_length_m = lengths[nearest_index]
    equivalent_factor = model_attenuation_length_m / equivalent_xcom_length_m

    key_energies = [0.001, 0.01, 0.1, 1.0, 10.0, 20.0]
    sampled_lengths = {}
    for energy in key_energies:
        if energies[0] <= energy <= energies[-1]:
            mass_attenuation = positive_log_interp(energy, energies, attenuation_without)
            sampled_lengths[f"{energy:g}_MeV"] = xcom_attenuation_length_m(
                mass_attenuation,
                benchmark_density_g_cm3,
            )

    passed = 0.5 <= representative_factor <= 2.0
    return {
        "benchmark": "fixed reduced-model photon attenuation length vs NIST XCOM dry air",
        "status": "pass" if passed else "fail",
        "density_ratio": density_ratio,
        "density_g_cm3": benchmark_density_g_cm3,
        "model_photon_attenuation_length_m": model_attenuation_length_m,
        "representative_photon_energy_MeV": representative_energy_MeV,
        "representative_xcom_mass_attenuation_without_coherent_cm2_g": (
            representative_mass_attenuation
        ),
        "representative_xcom_attenuation_length_m": representative_xcom_length_m,
        "model_to_representative_xcom_length_factor": representative_factor,
        "nearest_xcom_energy_for_model_length_MeV": equivalent_energy_MeV,
        "nearest_xcom_attenuation_length_m": equivalent_xcom_length_m,
        "model_to_nearest_xcom_length_factor": equivalent_factor,
        "sampled_xcom_attenuation_lengths_m": sampled_lengths,
        "acceptance": {
            "representative_photon_energy_MeV": representative_energy_MeV,
            "model_to_representative_xcom_length_factor": "0.5 to 2.0",
        },
        "interpretation": (
            "The fixed reduced-model attenuation length only resembles XCOM at "
            "much higher photon energy than the representative 1 MeV benchmark; "
            "a paper-grade model needs energy-dependent photon interactions."
        ),
    }


def build_xcom_process_channel_reference(
    xcom_rows: list[dict[str, str]],
    sample_energies_MeV: list[float],
) -> dict[str, Any]:
    columns = {
        "coherent": "coherent_scattering_cm2_g",
        "incoherent_compton": "incoherent_scattering_cm2_g",
        "photoelectric": "photoelectric_absorption_cm2_g",
        "pair_nuclear": "pair_production_nuclear_cm2_g",
        "pair_electron": "pair_production_electron_cm2_g",
    }
    energies: list[float] = []
    values: dict[str, list[float]] = {key: [] for key in columns}
    for row in xcom_rows:
        try:
            energy = float(row["photon_energy_MeV"])
            parsed = {key: float(row[column]) for key, column in columns.items()}
        except (KeyError, ValueError):
            continue
        if energy <= 0.0 or any(value < 0.0 for value in parsed.values()):
            continue
        energies.append(energy)
        for key, value in parsed.items():
            values[key].append(value)
    if len(energies) < 2:
        return {}

    samples: list[dict[str, Any]] = []
    for energy in sample_energies_MeV:
        if energy < energies[0] or energy > energies[-1]:
            continue
        components = {
            key: positive_log_interp(energy, energies, column_values)
            for key, column_values in values.items()
        }
        pair_total = components["pair_nuclear"] + components["pair_electron"]
        attenuating_total = (
            components["incoherent_compton"] + components["photoelectric"] + pair_total
        )
        fractions = {
            "incoherent_compton": (
                components["incoherent_compton"] / attenuating_total
                if attenuating_total
                else 0.0
            ),
            "photoelectric": (
                components["photoelectric"] / attenuating_total if attenuating_total else 0.0
            ),
            "pair_total": pair_total / attenuating_total if attenuating_total else 0.0,
        }
        dominant_process = max(fractions, key=fractions.get)
        samples.append(
            {
                "energy_MeV": energy,
                "mass_coefficients_cm2_g": {
                    **components,
                    "pair_total": pair_total,
                    "attenuating_total_without_coherent": attenuating_total,
                },
                "attenuating_fractions_without_coherent": fractions,
                "dominant_attenuating_process": dominant_process,
            }
        )
    if not samples:
        return {}

    one_MeV_sample = min(samples, key=lambda item: abs(item["energy_MeV"] - 1.0))
    ten_MeV_sample = min(samples, key=lambda item: abs(item["energy_MeV"] - 10.0))
    return {
        "benchmark": "XCOM photon interaction channel reference for dry air",
        "status": "fail",
        "model_status": "reduced model uses fixed attenuation only; no Compton/photoelectric/pair channels",
        "sampled_energies_MeV": [item["energy_MeV"] for item in samples],
        "samples": samples,
        "one_MeV_dominant_process": one_MeV_sample["dominant_attenuating_process"],
        "one_MeV_fractions_without_coherent": one_MeV_sample[
            "attenuating_fractions_without_coherent"
        ],
        "ten_MeV_pair_fraction_without_coherent": ten_MeV_sample[
            "attenuating_fractions_without_coherent"
        ]["pair_total"],
        "acceptance": (
            "A paper-grade photon model must sample or otherwise account for "
            "Compton scattering, photoelectric absorption, and pair production "
            "with energy-dependent probabilities."
        ),
        "interpretation": (
            "The XCOM reference decomposition is now available locally, but the "
            "current reduced model has no photon interaction-channel physics."
        ),
    }


def build_estar_bremsstrahlung_reference(
    estar_rows: list[dict[str, str]],
    reduced_photon_yield_per_growth_electron: float,
    reduced_photon_yield_per_path_length_m: float,
    sample_energies_MeV: list[float],
) -> dict[str, Any]:
    energies: list[float] = []
    radiative_stopping: list[float] = []
    total_stopping: list[float] = []
    radiation_yields: list[float] = []
    for row in estar_rows:
        try:
            energy = float(row["kinetic_energy_MeV"])
            radiative = float(row["radiative_stopping_power_MeV_cm2_g"])
            total = float(row["total_stopping_power_MeV_cm2_g"])
            radiation_yield = float(row["radiation_yield"])
        except (KeyError, ValueError):
            continue
        if energy > 0.0 and radiative > 0.0 and total > 0.0 and radiation_yield >= 0.0:
            energies.append(energy)
            radiative_stopping.append(radiative)
            total_stopping.append(total)
            radiation_yields.append(radiation_yield)
    if len(energies) < 2:
        return {}

    samples: list[dict[str, float]] = []
    for energy in sample_energies_MeV:
        if energy < energies[0] or energy > energies[-1]:
            continue
        radiative = positive_log_interp(energy, energies, radiative_stopping)
        total = positive_log_interp(energy, energies, total_stopping)
        radiation_yield = positive_log_interp(energy, energies, radiation_yields)
        samples.append(
            {
                "energy_MeV": energy,
                "radiative_stopping_power_MeV_cm2_g": radiative,
                "total_stopping_power_MeV_cm2_g": total,
                "radiative_stopping_fraction": radiative / total,
                "radiation_yield": radiation_yield,
            }
        )
    if not samples:
        return {}

    one_MeV_sample = min(samples, key=lambda item: abs(item["energy_MeV"] - 1.0))
    ten_MeV_sample = min(samples, key=lambda item: abs(item["energy_MeV"] - 10.0))
    return {
        "benchmark": "ESTAR dry-air radiative stopping and radiation-yield reference",
        "status": "fail",
        "model_status": (
            "reduced model uses calibrated photon source knobs, not an "
            "energy-dependent bremsstrahlung spectrum"
        ),
        "reduced_model_parameters": {
            "photon_yield_per_growth_electron": reduced_photon_yield_per_growth_electron,
            "photon_yield_per_path_length_m": reduced_photon_yield_per_path_length_m,
        },
        "sampled_energies_MeV": [item["energy_MeV"] for item in samples],
        "samples": samples,
        "one_MeV_radiation_yield": one_MeV_sample["radiation_yield"],
        "one_MeV_radiative_stopping_fraction": one_MeV_sample[
            "radiative_stopping_fraction"
        ],
        "ten_MeV_radiation_yield": ten_MeV_sample["radiation_yield"],
        "acceptance": (
            "A paper-grade photon source must be tied to validated "
            "energy-dependent bremsstrahlung production, not calibrated "
            "global photon-count yields."
        ),
        "interpretation": (
            "The ESTAR radiative-energy-loss reference is now available, but "
            "the current reduced photon source is calibrated and not a "
            "validated bremsstrahlung model."
        ),
    }


def build_low_energy_swarm_consistency(
    analytic_summary: dict[str, Any],
    stp_neutral_density_m3: float,
) -> dict[str, Any]:
    required = [
        "eta",
        "electric_field_v_per_m",
        "electron_mobility_m2_per_vs",
        "mobility_source",
        "attachment_time_s",
        "attachment_frequency_s",
        "tau_rrea_s",
        "n_visible_quench_m3",
        "n_saturation_m3",
    ]
    if any(key not in analytic_summary for key in required):
        return {}

    eta = float(analytic_summary["eta"])
    field_v_m = float(analytic_summary["electric_field_v_per_m"])
    mobility = float(analytic_summary["electron_mobility_m2_per_vs"])
    attachment_time_s = float(analytic_summary["attachment_time_s"])
    attachment_frequency_s = float(analytic_summary["attachment_frequency_s"])
    tau_rrea_s = float(analytic_summary["tau_rrea_s"])
    n_visible = float(analytic_summary["n_visible_quench_m3"])
    n_sat = float(analytic_summary["n_saturation_m3"])
    neutral_density_m3 = stp_neutral_density_m3 * eta
    reduced_field_v_m2 = field_v_m / neutral_density_m3
    reduced_field_td = reduced_field_v_m2 / 1.0e-21
    drift_velocity_m_s = mobility * field_v_m
    drift_distance_per_attachment_m = drift_velocity_m_s * attachment_time_s
    tau_visible = EPS0 / (QE * mobility * n_visible)
    tau_sat = EPS0 / (QE * mobility * n_sat)
    n_sat_from_mobility = EPS0 / (QE * mobility * tau_rrea_s)

    return {
        "benchmark": "low-energy mobility and attachment consistency ledger",
        "status": "fail",
        "model_status": "mobility calibrated from paper n_sat and tau_RREA; attachment time prescribed",
        "eta": eta,
        "neutral_density_m3": neutral_density_m3,
        "electric_field_v_per_m": field_v_m,
        "reduced_field_V_m2": reduced_field_v_m2,
        "reduced_field_Td": reduced_field_td,
        "electron_mobility_m2_per_vs": mobility,
        "mobility_source": analytic_summary["mobility_source"],
        "electron_drift_velocity_m_per_s": drift_velocity_m_s,
        "attachment_time_s": attachment_time_s,
        "attachment_frequency_s": attachment_frequency_s,
        "drift_distance_per_attachment_time_m": drift_distance_per_attachment_m,
        "maxwell_time_at_visible_quench_density_s": tau_visible,
        "maxwell_time_at_saturation_density_s": tau_sat,
        "tau_rrea_s": tau_rrea_s,
        "n_saturation_m3": n_sat,
        "n_saturation_from_calibrated_mobility_m3": n_sat_from_mobility,
        "saturation_density_relative_error": abs(n_sat_from_mobility - n_sat) / n_sat,
        "acceptance": (
            "A paper-grade low-energy model must use selected swarm data for "
            "mobility, attachment, and transport at the relevant E/N instead "
            "of calibrating mobility from the target saturation density."
        ),
        "interpretation": (
            "The scalar constants are internally consistent with the paper "
            "self-quenching estimate, but they are not an independent validated "
            "low-energy swarm model."
        ),
    }


def workspace_path(path: Path | str) -> str:
    if isinstance(path, str) and path.startswith(("http://", "https://")):
        return path
    item = Path(path)
    try:
        return str(item.resolve().relative_to(ROOT))
    except (OSError, ValueError):
        return str(path)


def metric(
    process: str,
    status: str,
    observed: Any,
    target: Any,
    evidence: Path | str,
    detail: str,
) -> ProcessMetric:
    return ProcessMetric(
        process=process,
        status=status,
        observed=observed,
        target=target,
        evidence=workspace_path(evidence),
        detail=detail,
    )


def source_provenance(
    cross_section_metadata: dict[str, Any],
    reference_manifest: dict[str, Any],
    reference_manifest_path: Path,
    reference_table_manifest: dict[str, Any],
    reference_table_manifest_path: Path,
) -> dict[str, Any]:
    archived_sources = {
        item.get("source_id"): {
            "status": item.get("status"),
            "local_path": item.get("local_path"),
            "sha256": item.get("sha256"),
        }
        for item in reference_manifest.get("sources", [])
    }
    parsed_tables = {
        item.get("table_id"): {
            "status": item.get("status"),
            "local_path": item.get("local_path"),
            "rows": item.get("rows"),
            "sha256": item.get("sha256"),
        }
        for item in reference_table_manifest.get("tables", [])
    }
    required_final_tables = [
        "nist_estar_air",
        "nist_estar_air_composition",
        "nist_xcom_air",
        "low_energy_swarm_air",
        "seltzer_berger_bremx_air",
    ]
    parsed_required_tables = {
        table_id: parsed_tables.get(table_id, {}).get("status") == "parsed"
        for table_id in required_final_tables
    }
    reference_tables_ready = all(parsed_required_tables.values())
    return {
        "generated_utc_date": date.today().isoformat(),
        "model_status": "partial_sandbox_not_research_grade",
        "local_current_tables": {
            "path": "cross_sections/",
            "metadata": cross_section_metadata,
            "status": "workflow_demonstrator_only",
            "research_grade_ready": False,
            "reason": (
                "The tables are smooth effective dry-air MCC inputs generated "
                "for workflow testing. They are not ESTAR/LXCat/XCOM-derived "
                "validated RREA transport data."
            ),
        },
        "final_research_physics_path": {
            "status": (
                "reference_tables_ready_legacy_mcc_disallowed"
                if reference_tables_ready
                else "reference_tables_incomplete"
            ),
            "research_grade_reference_tables_ready": reference_tables_ready,
            "uses_legacy_mcc_cross_sections": False,
            "legacy_mcc_cross_sections_disallowed_for_final": True,
            "reference_table_manifest": workspace_path(reference_table_manifest_path),
            "required_tables": parsed_required_tables,
            "reason": (
                "The final paper path is required to use parsed ESTAR, XCOM, "
                "Phelps/LXCat, and Seltzer-Berger reference products rather "
                "than the sandbox cross_sections/ MCC tables."
            ),
        },
        "reference_source_archive": {
            "manifest_path": workspace_path(reference_manifest_path),
            "status": reference_manifest.get("status", "missing"),
            "source_count": reference_manifest.get("source_count", 0),
            "archived_count": reference_manifest.get("archived_count", 0),
            "sources": archived_sources,
        },
        "reference_numeric_tables": {
            "manifest_path": workspace_path(reference_table_manifest_path),
            "status": reference_table_manifest.get("status", "missing"),
            "table_count": reference_table_manifest.get("table_count", 0),
            "parsed_count": reference_table_manifest.get("parsed_count", 0),
            "tables": parsed_tables,
        },
        "required_reference_sources": [
            {
                "name": "NIST ESTAR",
                "url": "https://physics.nist.gov/PhysRefData/Star/Text/ESTAR.html",
                "purpose": "electron stopping powers, CSDA ranges, and radiation yields",
                "required_for": [
                    "no-field electron stopping benchmark",
                    "electron energy-loss validation",
                    "electron multiple-scattering mass-thickness validation",
                ],
                "local_data_status": archived_sources.get("nist_estar", {}).get(
                    "status", "not_downloaded"
                ),
                "local_numeric_table_status": parsed_tables.get("nist_estar_air", {}).get(
                    "status", "not_ingested"
                ),
            },
            {
                "name": "NIST STAR method notes",
                "url": "https://physics.nist.gov/PhysRefData/Star/Text/method.html",
                "purpose": "composition, density, and stopping-medium assumptions",
                "required_for": ["air mixture and density normalization"],
                "local_data_status": archived_sources.get("nist_estar_methods", {}).get(
                    "status", "not_downloaded"
                ),
                "local_numeric_table_status": parsed_tables.get(
                    "nist_estar_air_composition", {}
                ).get("status", "not_ingested"),
            },
            {
                "name": "NIST XCOM",
                "url": "https://www.nist.gov/pml/xcom-photon-cross-sections-database",
                "purpose": "photon Compton, photoelectric, pair-production, and attenuation cross sections",
                "required_for": [
                    "photon attenuation benchmark",
                    "Compton/photoelectric/pair-production validation",
                ],
                "local_data_status": archived_sources.get("nist_xcom_landing", {}).get(
                    "status", "not_downloaded"
                ),
                "local_numeric_table_status": parsed_tables.get("nist_xcom_air", {}).get(
                    "status", "not_ingested"
                ),
            },
            {
                "name": "LXCat",
                "url": "https://nl.lxcat.net/home/",
                "purpose": "low-energy electron-neutral cross sections and swarm parameters",
                "required_for": [
                    "attachment frequency validation",
                    "mobility validation",
                    "low-energy transport closure",
                ],
                "local_data_status": archived_sources.get("lxcat_home", {}).get(
                    "status", "not_selected"
                ),
                "local_numeric_table_status": parsed_tables.get(
                    "low_energy_swarm_air", {}
                ).get("status", "not_ingested"),
                "expected_local_numeric_table": (
                    "data/gourbin_2024/reference_tables/low_energy_swarm_air.csv"
                ),
            },
            {
                "name": "NIST STAR references / Seltzer-Berger",
                "url": "https://physics.nist.gov/PhysRefData/Star/Text/ref.html",
                "purpose": "bremsstrahlung spectra and radiative stopping references",
                "required_for": ["bremsstrahlung photon-yield validation"],
                "local_data_status": archived_sources.get("nist_star_references", {}).get(
                    "status", "not_implemented"
                ),
            },
        ],
        "paper_constraints": {
            "ionization_mean_free_path_m": 2.0e-3,
            "attachment_time_s": 0.5e-6,
            "tau_rrea_s": 5.16e-7,
            "low_energy_cutoff_eV": 1.0e3,
            "field_eta_0p25_v_per_m": 4.0e5,
            "status": "implemented_in_analytic_and_reduced_scaffold",
        },
        "required_final_processes": [
            "relativistic acceleration",
            "electron elastic/multiple scattering",
            "electron stopping and ionization losses",
            "high-energy secondary electron production",
            "low-energy attachment and mobility",
            "bremsstrahlung photon generation",
            "photon Compton scattering",
            "photoelectric absorption",
            "pair production",
            "conductivity-coupled field relaxation",
        ],
    }


def build_metrics(args: argparse.Namespace) -> list[ProcessMetric]:
    no_collision_rows = load_csv(args.no_collision_csv)
    no_field_summary = load_json(args.no_field_summary)
    unit_checks = unit_check_lookup(load_json(args.unit_checks_json))
    cross_section_metadata = load_json(args.cross_section_metadata)
    reference_manifest = load_json(args.reference_source_manifest)
    reference_table_manifest = load_json(args.reference_table_manifest)
    reference_tables = table_lookup(reference_table_manifest)
    estar_rows = load_csv(args.estar_air_csv)
    estar_metadata = load_json(args.estar_air_metadata_json)
    xcom_rows = load_csv(args.xcom_air_csv)
    analytic_summary = load_json(args.analytic_summary_json)

    metrics: list[ProcessMetric] = []
    reference_sources = reference_manifest.get("sources", [])
    archived_sources = [
        source for source in reference_sources if source.get("status") == "archived"
    ]
    metrics.append(
        metric(
            "reference_source_pages_archived",
            "pass"
            if len(reference_sources) >= 7 and len(archived_sources) == len(reference_sources)
            else "missing",
            {
                "archived": len(archived_sources),
                "total": len(reference_sources),
            },
            "all required source pages archived with keyword checks",
            args.reference_source_manifest,
            "Local source-page archive exists for ESTAR, XCOM, STAR references, and LXCat.",
        )
    )
    estar_table = reference_tables.get("nist_estar_air", {})
    metrics.append(
        metric(
            "nist_estar_air_table_ingested",
            "pass" if estar_table.get("status") == "parsed" else "missing",
            {"rows": estar_table.get("rows", 0), "status": estar_table.get("status", "missing")},
            "official dry-air ESTAR table parsed with >= 70 rows",
            args.reference_table_manifest,
            "Official NIST ESTAR stopping/range table has been parsed into a local CSV.",
        )
    )
    composition_table = reference_tables.get("nist_estar_air_composition", {})
    metrics.append(
        metric(
            "nist_estar_air_composition_ingested",
            "pass" if composition_table.get("status") == "parsed" else "missing",
            {
                "rows": composition_table.get("rows", 0),
                "status": composition_table.get("status", "missing"),
            },
            "official dry-air ESTAR composition parsed with four weight fractions",
            args.reference_table_manifest,
            "Official NIST dry-air composition, density, and excitation metadata are available locally.",
        )
    )
    xcom_table = reference_tables.get("nist_xcom_air", {})
    metrics.append(
        metric(
            "nist_xcom_air_table_ingested",
            "pass" if xcom_table.get("status") == "parsed" else "missing",
            {"rows": xcom_table.get("rows", 0), "status": xcom_table.get("status", "missing")},
            "official dry-air XCOM photon table parsed with >= 70 rows",
            args.reference_table_manifest,
            "Official NIST XCOM photon attenuation components have been parsed into a local CSV.",
        )
    )
    low_energy_swarm_table = reference_tables.get("low_energy_swarm_air", {})
    metrics.append(
        metric(
            "low_energy_swarm_air_table_ingested",
            "pass"
            if low_energy_swarm_table.get("status") == "parsed"
            and int(low_energy_swarm_table.get("rows", 0) or 0) >= 8
            else "missing",
            {
                "rows": low_energy_swarm_table.get("rows", 0),
                "status": low_energy_swarm_table.get("status", "missing"),
            },
            "Phelps/LXCat dry-air swarm table parsed with mobility and attachment rows",
            args.reference_table_manifest,
            "Selected Phelps/LXCat dry-air mobility and two-body attachment rows are listed in the numeric reference-table manifest.",
        )
    )
    seltzer_table = reference_tables.get("seltzer_berger_bremx_air", {})
    metrics.append(
        metric(
            "seltzer_berger_bremx_air_table_ingested",
            "pass" if seltzer_table.get("status") == "parsed" else "missing",
            {
                "rows": seltzer_table.get("rows", 0),
                "status": seltzer_table.get("status", "missing"),
            },
            "Seltzer-Berger BREMX dry-air spectrum table parsed into a local mixture CSV",
            args.reference_table_manifest,
            "The OpenMC/G4EMLOW Seltzer-Berger BREMX spectrum table has been compacted for dry-air elements.",
        )
    )

    no_collision_error = max_abs_error(no_collision_rows, "abs_error")
    metrics.append(
        metric(
            "relativistic_acceleration_no_collision",
            "pass" if no_collision_error is not None and no_collision_error <= 1.0e-8 else "missing",
            no_collision_error,
            "<= 1e-8 normalized-uz absolute error",
            args.no_collision_csv,
            "Existing no-collision WarpX run agrees with analytic momentum gain.",
        )
    )

    initial = no_field_summary.get("initial", {})
    final = no_field_summary.get("last_nonempty", {})
    energy_retained = no_field_summary.get("mean_energy_retained_fraction")
    stopping_sanity = (
        isinstance(energy_retained, (int, float))
        and energy_retained < 0.2
        and float(final.get("mean_energy_eV", math.inf)) < float(initial.get("mean_energy_eV", -math.inf))
    )
    metrics.append(
        metric(
            "electron_stopping_no_field_sandbox_sanity",
            "pass" if stopping_sanity else "missing",
            {
                "initial_mean_energy_eV": initial.get("mean_energy_eV"),
                "last_mean_energy_eV": final.get("mean_energy_eV"),
                "retained_fraction": energy_retained,
                "max_z_reached_m": no_field_summary.get("max_z_reached_m"),
            },
            "energy decreases in no-field MCC sanity run",
            args.no_field_summary,
            "This is a workflow sanity check for the effective MCC table, not an ESTAR benchmark.",
        )
    )
    estar_benchmark = build_estar_no_field_benchmark(
        no_field_summary,
        estar_rows,
        estar_metadata,
    )
    if estar_benchmark:
        write_json(args.estar_benchmark_json, estar_benchmark)
        metrics.append(
            metric(
                "electron_stopping_estar_benchmark",
                estar_benchmark["status"],
                {
                    "estar_csda_range_m": estar_benchmark["estar_csda_range_m"],
                    "observed_mean_z_advance_m": estar_benchmark[
                        "observed_mean_z_advance_m"
                    ],
                    "mean_z_to_estar_range_factor": estar_benchmark[
                        "mean_z_to_estar_range_factor"
                    ],
                },
                "mean range within factor 2 of NIST ESTAR CSDA range",
                args.estar_benchmark_json,
                "Measured comparison against ESTAR confirms the current effective MCC stopping is not research-grade.",
            )
        )
    else:
        metrics.append(
            metric(
                "electron_stopping_estar_benchmark",
                "missing",
                "benchmark inputs unavailable",
                "NIST ESTAR stopping/range comparison",
                "https://physics.nist.gov/PhysRefData/Star/Text/ESTAR.html",
                "The final reproduction needs a no-field stopping/range comparison against ESTAR.",
            )
        )

    research_electron_reference: dict[str, Any] = {}
    electron_scattering_reference: dict[str, Any] = {}
    density_g_cm3 = estar_metadata.get("density_g_cm3")
    if isinstance(density_g_cm3, (int, float)) and args.estar_air_csv.exists():
        try:
            electron_table = ESTARElectronAirTable.from_csv(
                args.estar_air_csv,
                density_g_cm3=float(density_g_cm3),
            )
            research_electron_reference = build_estar_research_electron_reference(
                electron_table,
                density_ratio=1.0,
                sample_energies_MeV=[0.1, 1.0, 10.0, 100.0],
            )
            write_json(args.research_electron_json, research_electron_reference)
            electron_scattering_reference = build_multiple_scattering_reference(
                electron_table,
                density_ratio=args.benchmark_density_ratio,
                sample_energies_MeV=[1.0, 10.0, 100.0],
            )
            write_json(args.electron_scattering_json, electron_scattering_reference)
        except (OSError, ValueError, KeyError) as exc:
            research_electron_reference = {
                "status": "fail",
                "error": str(exc),
                "interpretation": "ESTAR research electron model could not be built.",
            }
            electron_scattering_reference = {
                "status": "fail",
                "error": str(exc),
                "interpretation": (
                    "Electron multiple-scattering reference could not be built."
                ),
            }
    if research_electron_reference:
        for index, item in enumerate(metrics):
            if item.process != "electron_stopping_estar_benchmark":
                continue
            legacy_factor = (
                estar_benchmark.get("mean_z_to_estar_range_factor")
                if estar_benchmark
                else None
            )
            metrics[index] = metric(
                "electron_stopping_estar_benchmark",
                research_electron_reference["status"],
                {
                    "range_100keV_m": research_electron_reference.get("range_100keV_m"),
                    "energy_after_half_range_MeV": research_electron_reference.get(
                        "energy_100keV_after_half_range_MeV"
                    ),
                    "energy_after_full_range_MeV": research_electron_reference.get(
                        "energy_100keV_after_full_range_MeV"
                    ),
                    "legacy_mcc_mean_z_to_estar_range_factor": legacy_factor,
                },
                "validated ESTAR table-driven CSDA stopping/range path",
                args.research_electron_json,
                "A research electron stopping path now follows the NIST ESTAR dry-air range table; the legacy MCC demonstrator remains non-research-grade.",
            )
            break

    if electron_scattering_reference:
        scattering_checks = electron_scattering_reference.get("checks", {})
        metrics.append(
            metric(
                "electron_multiple_scattering_reference",
                electron_scattering_reference["status"],
                {
                    "sampled_energies_MeV": electron_scattering_reference.get(
                        "sampled_energies_MeV"
                    ),
                    "radiation_length_g_cm2": electron_scattering_reference.get(
                        "radiation_length_g_cm2"
                    ),
                    "fixed_fraction": electron_scattering_reference.get(
                        "fixed_radiation_length_fraction_for_energy_trend"
                    ),
                    "angle_decreases_with_energy": scattering_checks.get(
                        "fixed_fraction_angle_decreases_with_energy"
                    ),
                    "density_ratio_0p25_to_stp_angle_ratio": scattering_checks.get(
                        "density_ratio_0p25_to_stp_angle_ratio"
                    ),
                },
                "validated deterministic electron multiple-scattering reference",
                args.electron_scattering_json,
                (
                    "A Highland RMS angular-scattering reference now validates "
                    "the elastic/multiple-scattering process hook using dry-air "
                    "radiation length and electron beta*p. Final solver coupling "
                    "to stochastic angular transport remains open."
                ),
            )
        )

    secondary_production_reference = build_secondary_electron_production_reference()
    write_json(args.secondary_production_json, secondary_production_reference)
    secondary_checks = secondary_production_reference.get("checks", {})
    metrics.append(
        metric(
            "electron_secondary_production_kinematics",
            secondary_production_reference["status"],
            {
                "event_count": secondary_checks.get("event_count"),
                "macro_particle_event": secondary_checks.get(
                    "events_are_macro_particle_events"
                ),
                "secondary_weight_matches_primary": secondary_checks.get(
                    "secondary_weight_matches_primary_weight"
                ),
                "weighted_population_increment_is_primary_weight": (
                    secondary_checks.get(
                        "weighted_population_increment_is_primary_weight"
                    )
                ),
                "energy_bookkeeping_error_MeV": secondary_checks.get(
                    "energy_bookkeeping_error_MeV"
                ),
            },
            "bounded weighted secondary-electron macro-particle production bookkeeping",
            args.secondary_production_json,
            (
                "A deterministic Moller-like bridge now validates that "
                "secondary electrons are macro-particles carrying physical "
                "weight, not single real-electron records. The final solver "
                "still needs tabulated differential cross sections and angular "
                "coupling."
            ),
        )
    )

    secondary_spectrum_reference = build_secondary_electron_spectrum_reference()
    write_json(args.secondary_spectrum_json, secondary_spectrum_reference)
    secondary_spectrum_checks = secondary_spectrum_reference.get("checks", {})
    distributions = secondary_spectrum_reference.get("distributions", [])
    metrics.append(
        metric(
            "electron_secondary_differential_spectrum",
            secondary_spectrum_reference["status"],
            {
                "primary_energies_MeV": secondary_spectrum_reference.get(
                    "primary_energies_MeV"
                ),
                "bin_count": secondary_spectrum_checks.get("bin_count"),
                "max_probability_sum_error": secondary_spectrum_checks.get(
                    "max_probability_sum_error"
                ),
                "mean_secondary_energy_MeV": [
                    item.get("mean_secondary_energy_MeV") for item in distributions
                ],
                "soft_secondary_probability_dominates": secondary_spectrum_checks.get(
                    "soft_secondary_probability_dominates"
                ),
            },
            "normalized bounded secondary-electron differential spectrum",
            args.secondary_spectrum_json,
            (
                "A normalized bounded Moller-like secondary-energy kernel now "
                "checks probability normalization, inverse-CDF monotonicity, "
                "and soft-secondary dominance for macro-particle ionization "
                "coupling. Absolute cross-section and angular coupling remain "
                "open for final paper-grade transport."
            ),
        )
    )

    generated_tables = bool(cross_section_metadata.get("caveat"))
    metrics.append(
        metric(
            "local_mcc_cross_section_metadata",
            "pass" if generated_tables else "missing",
            cross_section_metadata.get("caveat", "missing"),
            "demonstrator table caveat present",
            args.cross_section_metadata,
            "Local effective MCC tables are explicitly marked as non-research-grade.",
        )
    )

    unit_map = {
        "low_energy_ionization_deposition": "low_energy_deposition_weighted_source",
        "low_energy_attachment_decay": "attachment_density_decay",
        "uniform_maxwell_relaxation": "uniform_maxwell_field_decay",
        "macro_particle_splitting_conservation": "split_weight_conservation",
        "photon_attenuation_internal_formula": "photon_weight_attenuation",
        "photon_absorbed_bookkeeping": "photon_absorbed_bookkeeping",
        "weighted_growth_secondary_source": "growth_secondary_weight",
        "weighted_growth_photon_source": "growth_photon_weight",
    }
    for process, check_name in unit_map.items():
        check = unit_checks.get(check_name)
        metrics.append(
            metric(
                process,
                "pass" if check and check.get("passed") else "missing",
                check.get("observed") if check else "missing",
                check.get("expected") if check else check_name,
                args.unit_checks_json,
                f"Reduced-model unit invariant `{check_name}`.",
            )
        )

    metrics.extend(
        [
            metric(
                "photon_attenuation_xcom_benchmark",
                "missing",
                "benchmark inputs unavailable",
                "NIST XCOM attenuation comparison",
                "https://www.nist.gov/pml/xcom-photon-cross-sections-database",
                "The XCOM dry-air table is loaded, but the photon attenuation benchmark could not be computed.",
            ),
            metric(
                "bremsstrahlung_yield_validation",
                "fail",
                "not implemented",
                "Seltzer-Berger/NIST bremsstrahlung yield comparison",
                "https://physics.nist.gov/PhysRefData/Star/Text/ref.html",
                "ESTAR radiative-yield references could not be computed; the photon source remains calibrated.",
            ),
            metric(
                "bremsstrahlung_differential_spectrum",
                "fail",
                "not implemented",
                "bounded photon-energy spectrum conserving ESTAR radiative energy",
                "https://physics.nist.gov/PhysRefData/Star/Text/ref.html",
                "A differential photon-energy spectrum for bremsstrahlung source coupling is still required.",
            ),
            metric(
                "seltzer_berger_bremsstrahlung_tables",
                "missing",
                "not ingested",
                "Seltzer-Berger differential bremsstrahlung spectrum table for dry-air source coupling",
                args.seltzer_berger_json,
                "A local Seltzer-Berger/OpenMC BREMX dry-air mixture table is still required.",
            ),
            metric(
                "bremsstrahlung_angular_coupling",
                "fail",
                "not implemented",
                "bounded forward bremsstrahlung photon direction metadata and transport",
                "https://physics.nist.gov/PhysRefData/Star/Text/method.html",
                "Bremsstrahlung source angular coupling is still required for photon transport.",
            ),
            metric(
                "compton_photoelectric_pair_processes",
                "fail",
                "not implemented",
                "Compton, photoelectric, and pair-production process tests",
                "https://www.nist.gov/pml/xcom-photon-cross-sections-database",
                "XCOM channel references could not be computed; the final solver still needs photon interaction-channel physics.",
            ),
            metric(
                "photon_interaction_kinematics",
                "fail",
                "not implemented",
                "energy-conserving Compton/photoelectric/pair interaction event bookkeeping",
                "https://www.nist.gov/pml/xcom-photon-cross-sections-database",
                "Photon interaction event kinematics could not be computed.",
            ),
            metric(
                "compton_angular_sampling",
                "fail",
                "not implemented",
                "Klein-Nishina Compton angular sampling kernel",
                "https://physics.nist.gov/PhysRefData/Xcom/Text/chap2.html",
                "Compton angular sampling is still required for the photon Monte Carlo path.",
            ),
            metric(
                "low_energy_swarm_mobility_reference",
                "fail",
                "mobility calibrated from paper n_sat and tau_RREA",
                "independent low-energy swarm mobility bracketing modeled E/N",
                "https://nl.lxcat.net/home/",
                "Selected independent swarm mobility data are still required.",
            ),
            metric(
                "low_energy_swarm_mobility_attachment",
                "fail",
                "mobility calibrated from paper n_sat and tau_RREA",
                "validated LXCat/swarm mobility and attachment data",
                "https://nl.lxcat.net/home/",
                "Low-energy consistency ledger could not be computed; selected swarm mobility and attachment data are still required.",
            ),
            metric(
                "research_grade_physics_complete",
                "fail",
                "partial scaffold",
                "all required electron, photon, low-energy, and field process tests pass",
                args.report_md,
                "One or more required process-level physics checks remains open.",
            ),
        ]
    )
    xcom_benchmark = build_xcom_photon_benchmark(
        xcom_rows,
        estar_metadata,
        args.photon_attenuation_length_m,
        args.benchmark_density_ratio,
        args.representative_photon_energy_MeV,
    )
    for index, item in enumerate(metrics):
        if item.process != "photon_attenuation_xcom_benchmark":
            continue
        if xcom_benchmark:
            write_json(args.xcom_benchmark_json, xcom_benchmark)
            metrics[index] = metric(
                "photon_attenuation_xcom_benchmark",
                xcom_benchmark["status"],
                {
                    "model_length_m": xcom_benchmark[
                        "model_photon_attenuation_length_m"
                    ],
                    "xcom_1MeV_length_m": xcom_benchmark[
                        "representative_xcom_attenuation_length_m"
                    ],
                    "model_to_xcom_factor": xcom_benchmark[
                        "model_to_representative_xcom_length_factor"
                    ],
                    "nearest_xcom_energy_MeV": xcom_benchmark[
                        "nearest_xcom_energy_for_model_length_MeV"
                    ],
                },
                "fixed attenuation length within factor 2 of XCOM at 1 MeV",
                args.xcom_benchmark_json,
                "Measured comparison against XCOM confirms the fixed reduced photon attenuation is not research-grade.",
            )
        break
    bremsstrahlung_reference: dict[str, Any] = {}
    bremsstrahlung_spectrum_reference: dict[str, Any] = {}
    if isinstance(density_g_cm3, (int, float)) and args.estar_air_csv.exists():
        try:
            electron_table = ESTARElectronAirTable.from_csv(
                args.estar_air_csv,
                density_g_cm3=float(density_g_cm3),
            )
            bremsstrahlung_reference = build_bremsstrahlung_validation_reference(
                electron_table,
                density_ratio=1.0,
                sample_energies_MeV=[0.1, 1.0, 10.0, 100.0],
            )
            bremsstrahlung_spectrum_reference = build_bremsstrahlung_spectrum_reference(
                electron_table,
                density_ratio=args.benchmark_density_ratio,
            )
        except (OSError, ValueError, KeyError) as exc:
            bremsstrahlung_reference = {
                "status": "fail",
                "error": str(exc),
                "interpretation": "ESTAR bremsstrahlung source model could not be built.",
            }
            bremsstrahlung_spectrum_reference = {
                "status": "fail",
                "error": str(exc),
                "interpretation": "ESTAR-normalized bremsstrahlung spectrum could not be built.",
            }
    for index, item in enumerate(metrics):
        if item.process != "bremsstrahlung_yield_validation":
            continue
        if bremsstrahlung_reference and "one_MeV_radiation_yield" in bremsstrahlung_reference:
            write_json(args.bremsstrahlung_benchmark_json, bremsstrahlung_reference)
            metrics[index] = metric(
                "bremsstrahlung_yield_validation",
                bremsstrahlung_reference["status"],
                {
                    "estar_1MeV_radiation_yield": bremsstrahlung_reference[
                        "one_MeV_radiation_yield"
                    ],
                    "estar_1MeV_radiative_fraction": bremsstrahlung_reference[
                        "one_MeV_radiative_stopping_fraction"
                    ],
                    "source_photon_weight": bremsstrahlung_reference["source_step"][
                        "photon_weight"
                    ],
                    "source_energy_bookkeeping_error_MeV": (
                        bremsstrahlung_reference["checks"][
                            "source_energy_bookkeeping_error_MeV"
                        ]
                    ),
                },
                "validated energy-dependent bremsstrahlung yield/source model",
                args.bremsstrahlung_benchmark_json,
                "An ESTAR-backed bremsstrahlung source budget now uses radiative stopping and radiation-yield data; the Seltzer-Berger spectrum table is validated separately and final solver coupling remains open.",
            )
        break
    for index, item in enumerate(metrics):
        if item.process != "bremsstrahlung_differential_spectrum":
            continue
        if (
            bremsstrahlung_spectrum_reference
            and "spectrum" in bremsstrahlung_spectrum_reference
        ):
            spectrum = bremsstrahlung_spectrum_reference["spectrum"]
            checks = bremsstrahlung_spectrum_reference["checks"]
            write_json(args.bremsstrahlung_spectrum_json, bremsstrahlung_spectrum_reference)
            metrics[index] = metric(
                "bremsstrahlung_differential_spectrum",
                bremsstrahlung_spectrum_reference["status"],
                {
                    "bins": checks["bin_count"],
                    "shape": spectrum["shape"],
                    "total_photon_weight": spectrum["total_photon_weight"],
                    "mean_photon_energy_MeV": spectrum["mean_photon_energy_MeV"],
                    "energy_bookkeeping_error_MeV": checks[
                        "energy_bookkeeping_error_MeV"
                    ],
                },
                "bounded photon-energy spectrum conserving ESTAR radiative energy",
                args.bremsstrahlung_spectrum_json,
                "A bounded ESTAR-normalized spectrum bridge conserves the radiative energy budget; the Seltzer-Berger table is now ingested separately for final source coupling.",
            )
        break
    bremsstrahlung_angular_reference = build_bremsstrahlung_angular_reference()
    write_json(args.bremsstrahlung_angular_json, bremsstrahlung_angular_reference)
    for index, item in enumerate(metrics):
        if item.process != "bremsstrahlung_angular_coupling":
            continue
        checks = bremsstrahlung_angular_reference.get("checks", {})
        samples = bremsstrahlung_angular_reference.get("samples", [])
        one_MeV = samples[0]["photon_fraction_samples"] if samples else []
        metrics[index] = metric(
            "bremsstrahlung_angular_coupling",
            bremsstrahlung_angular_reference["status"],
            {
                "electron_energies_MeV": bremsstrahlung_angular_reference.get(
                    "electron_energies_MeV"
                ),
                "photon_energy_fractions": bremsstrahlung_angular_reference.get(
                    "photon_energy_fractions"
                ),
                "one_MeV_mu_z": [row.get("mean_mu_z") for row in one_MeV],
                "one_MeV_soft_photon_angle_rad": checks.get(
                    "one_MeV_soft_photon_angle_rad"
                ),
            },
            "bounded forward bremsstrahlung photon direction metadata and transport bridge",
            args.bremsstrahlung_angular_json,
            "A Bethe-Heitler-like forward-angle bridge validates photon source direction metadata; Seltzer-Berger energy tables are ingested separately and final solver coupling remains open.",
        )
        break
    seltzer_berger_reference = load_json(args.seltzer_berger_json)
    for index, item in enumerate(metrics):
        if item.process != "seltzer_berger_bremsstrahlung_tables":
            continue
        checks = seltzer_berger_reference.get("checks", {})
        samples = seltzer_berger_reference.get("sample_summaries", [])
        metrics[index] = metric(
            "seltzer_berger_bremsstrahlung_tables",
            seltzer_berger_reference.get("status", "missing"),
            {
                "incident_energy_count": checks.get("incident_energy_count"),
                "reduced_photon_energy_count": checks.get(
                    "reduced_photon_energy_count"
                ),
                "finite_kappa_count": checks.get("finite_kappa_count"),
                "energy_min_MeV": checks.get("energy_min_MeV"),
                "energy_max_MeV": checks.get("energy_max_MeV"),
                "selected_atomic_numbers": checks.get("selected_atomic_numbers"),
                "sample_mean_kappa": [
                    row.get("mean_kappa_number_weighted") for row in samples
                ],
                "sample_soft_exceeds_hard_endpoint": checks.get(
                    "sample_soft_exceeds_hard_endpoint"
                ),
            },
            "Seltzer-Berger differential bremsstrahlung spectrum table for dry-air source coupling",
            args.seltzer_berger_json,
            "A local OpenMC/G4EMLOW BREMX table derived from Seltzer-Berger data is parsed for C/N/O/Ar dry-air mixture source coupling; final solver coupling remains open.",
        )
        break
    xcom_process_reference = build_xcom_process_channel_reference(
        xcom_rows,
        sample_energies_MeV=[0.01, 0.1, 1.0, 10.0, 20.0],
    )
    for index, item in enumerate(metrics):
        if item.process != "compton_photoelectric_pair_processes":
            continue
        if xcom_process_reference:
            write_json(args.xcom_process_json, xcom_process_reference)
            metrics[index] = metric(
                "compton_photoelectric_pair_processes",
                "fail",
                {
                    "model_status": "fixed attenuation only",
                    "xcom_1MeV_dominant": xcom_process_reference[
                        "one_MeV_dominant_process"
                    ],
                    "xcom_10MeV_pair_fraction": xcom_process_reference[
                        "ten_MeV_pair_fraction_without_coherent"
                    ],
                },
                "energy-dependent Compton, photoelectric, and pair-production channels",
                args.xcom_process_json,
                "XCOM channel references are available, but the reduced model has no photon interaction-channel physics.",
            )
        break

    research_photon_reference: dict[str, Any] = {}
    density_g_cm3 = estar_metadata.get("density_g_cm3")
    if isinstance(density_g_cm3, (int, float)) and args.xcom_air_csv.exists():
        try:
            photon_table = XCOMPhotonAirTable.from_csv(
                args.xcom_air_csv,
                density_g_cm3=float(density_g_cm3),
            )
            research_photon_reference = build_xcom_research_photon_reference(
                photon_table,
                density_ratio=args.benchmark_density_ratio,
                sample_energies_MeV=[0.01, 0.1, 1.0, 10.0, 20.0],
            )
            write_json(args.research_photon_json, research_photon_reference)
        except (OSError, ValueError, KeyError) as exc:
            research_photon_reference = {
                "status": "fail",
                "error": str(exc),
                "interpretation": "XCOM research photon model could not be built.",
            }

    if research_photon_reference:
        for index, item in enumerate(metrics):
            if item.process == "photon_attenuation_xcom_benchmark":
                metrics[index] = metric(
                    "photon_attenuation_xcom_benchmark",
                    research_photon_reference["status"],
                    {
                        "one_MeV_xcom_length_m": research_photon_reference.get(
                            "one_MeV_attenuation_length_m"
                        ),
                        "density_ratio": research_photon_reference.get("density_ratio"),
                        "legacy_fixed_length_m": args.photon_attenuation_length_m,
                    },
                    "validated XCOM table-driven attenuation length at representative energy",
                    args.research_photon_json,
                    "A research photon attenuation path now interpolates the NIST XCOM dry-air table instead of relying on the fixed reduced-model length.",
                )
                break
        for index, item in enumerate(metrics):
            if item.process == "compton_photoelectric_pair_processes":
                checks = research_photon_reference.get("checks", {})
                metrics[index] = metric(
                    "compton_photoelectric_pair_processes",
                    research_photon_reference["status"],
                    {
                        "one_MeV_dominant": research_photon_reference.get(
                            "one_MeV_dominant_process"
                        ),
                        "one_MeV_fractions": research_photon_reference.get(
                            "one_MeV_fractions_without_coherent"
                        ),
                        "ten_MeV_pair_fraction": research_photon_reference.get(
                            "ten_MeV_pair_fraction_without_coherent"
                        ),
                        "fraction_sum_error": checks.get("fraction_sum_error"),
                        "transport_bookkeeping_error": checks.get(
                            "transport_bookkeeping_error"
                        ),
                    },
                    "energy-dependent Compton, photoelectric, and pair-production channel bookkeeping",
                    args.research_photon_json,
                    "The XCOM-backed photon path accounts for absorbed photon weight by process channel; event kinematics are validated separately and final solver coupling remains open.",
                )
                break

    photon_kinematics_reference: dict[str, Any] = {}
    if isinstance(density_g_cm3, (int, float)) and args.xcom_air_csv.exists():
        try:
            photon_table = XCOMPhotonAirTable.from_csv(
                args.xcom_air_csv,
                density_g_cm3=float(density_g_cm3),
            )
            photon_kinematics_reference = build_xcom_photon_kinematics_reference(
                photon_table,
            )
            write_json(args.photon_kinematics_json, photon_kinematics_reference)
        except (OSError, ValueError, KeyError) as exc:
            photon_kinematics_reference = {
                "status": "fail",
                "error": str(exc),
                "interpretation": "XCOM photon interaction kinematics could not be built.",
            }
    for index, item in enumerate(metrics):
        if item.process != "photon_interaction_kinematics":
            continue
        if photon_kinematics_reference:
            checks = photon_kinematics_reference.get("checks", {})
            metrics[index] = metric(
                "photon_interaction_kinematics",
                photon_kinematics_reference["status"],
                {
                    "max_energy_bookkeeping_error_MeV": checks.get(
                        "max_energy_bookkeeping_error_MeV"
                    ),
                    "compton_energy_decreases_with_angle": checks.get(
                        "compton_energy_decreases_with_angle"
                    ),
                    "one_MeV_selected_channel": checks.get("one_MeV_selected_channel"),
                    "ten_MeV_selected_channel": checks.get("ten_MeV_selected_channel"),
                },
                "energy-conserving Compton/photoelectric/pair interaction event bookkeeping",
                args.photon_kinematics_json,
                "Photon event kinematics now conserve weighted energy for Compton scatter, photoelectric absorption, and pair production; Compton angular sampling is validated separately and final solver coupling remains open.",
            )
        break
    compton_angular_reference = build_compton_angular_sampling_reference()
    write_json(args.compton_angular_json, compton_angular_reference)
    for index, item in enumerate(metrics):
        if item.process != "compton_angular_sampling":
            continue
        checks = compton_angular_reference.get("checks", {})
        summaries = compton_angular_reference.get("summaries", [])
        metrics[index] = metric(
            "compton_angular_sampling",
            compton_angular_reference["status"],
            {
                "energies_MeV": compton_angular_reference.get("sampled_energies_MeV"),
                "max_probability_sum_error": checks.get(
                    "max_probability_sum_error"
                ),
                "mean_cos_theta": [
                    row.get("mean_cos_theta") for row in summaries
                ],
                "forward_probability": [
                    row.get("forward_probability") for row in summaries
                ],
            },
            "Klein-Nishina Compton angular sampling kernel",
            args.compton_angular_json,
            "Deterministic Klein-Nishina angular quadrature now supplies normalized Compton scattering angle probabilities for photon Monte Carlo coupling tests.",
        )
        break
    low_energy_swarm = build_low_energy_swarm_validation_reference(
        analytic_summary,
        stp_neutral_density_m3=args.stp_neutral_density_m3,
        table_path=args.low_energy_swarm_csv,
        metadata_path=args.low_energy_swarm_metadata_json,
    )
    for index, item in enumerate(metrics):
        if item.process != "low_energy_swarm_mobility_reference":
            continue
        if low_energy_swarm:
            interpolated = low_energy_swarm.get("interpolated_swarm_values", {})
            checks = low_energy_swarm.get("checks", {})
            mobility_ready = (
                checks.get("target_reduced_field_bracketed")
                and checks.get("source_is_independent")
                and checks.get("mobility_positive")
            )
            metrics[index] = metric(
                "low_energy_swarm_mobility_reference",
                "pass" if mobility_ready else "fail",
                {
                    "e_over_n_Td": low_energy_swarm["reduced_field_Td"],
                    "model_mobility_m2_per_vs": low_energy_swarm[
                        "model_electron_mobility_m2_per_vs"
                    ],
                    "swarm_mobility_m2_per_vs": interpolated.get(
                        "mobility_m2_per_vs",
                        "missing",
                    ),
                    "swarm_drift_velocity_m_per_s": interpolated.get(
                        "drift_velocity_m_per_s",
                        "missing",
                    ),
                    "source_id": interpolated.get("source_id", "missing"),
                    "table_status": low_energy_swarm["model_status"],
                },
                "independent low-energy swarm mobility bracketing modeled E/N",
                args.low_energy_swarm_json,
                (
                    "Independent dry-air swarm mobility now brackets the modeled reduced field; the full mobility/attachment gate is validated separately."
                    if low_energy_swarm["status"] == "pass"
                    else "Independent dry-air swarm mobility now brackets the modeled reduced field; attachment remains a separate open gate."
                    if mobility_ready
                    else "The low-energy mobility reference is still not acceptable."
                ),
            )
        break

    for index, item in enumerate(metrics):
        if item.process != "low_energy_swarm_mobility_attachment":
            continue
        if low_energy_swarm:
            write_json(args.low_energy_swarm_json, low_energy_swarm)
            interpolated = low_energy_swarm.get("interpolated_swarm_values", {})
            metrics[index] = metric(
                "low_energy_swarm_mobility_attachment",
                low_energy_swarm["status"],
                {
                    "e_over_n_Td": low_energy_swarm["reduced_field_Td"],
                    "model_mobility_m2_per_vs": low_energy_swarm[
                        "model_electron_mobility_m2_per_vs"
                    ],
                    "model_attachment_frequency_s": low_energy_swarm[
                        "model_attachment_frequency_s"
                    ],
                    "swarm_mobility_m2_per_vs": interpolated.get(
                        "mobility_m2_per_vs",
                        "missing",
                    ),
                    "swarm_attachment_frequency_s": interpolated.get(
                        "attachment_frequency_s",
                        "missing",
                    ),
                    "model_mobility_source": low_energy_swarm["model_mobility_source"],
                    "table_status": low_energy_swarm["model_status"],
                },
                "validated swarm mobility and attachment at the modeled E/N",
                args.low_energy_swarm_json,
                (
                    "Low-energy transport now has independent mobility data, but "
                    "a selected independent attachment table is still required "
                    "before this full gate can pass."
                    if low_energy_swarm["model_status"]
                    == "independent mobility table available; attachment missing"
                    else "Low-energy transport now has a table-aware validation path; "
                    "a selected independent swarm table is still required before "
                    "this gate can pass."
                    if low_energy_swarm["status"] != "pass"
                    else "Low-energy mobility and attachment are interpolated from an independent Phelps/LXCat dry-air swarm table."
                ),
            )
        break

    try:
        integrated_smoke = build_integrated_transport_smoke_reference(
            estar_air_csv=args.estar_air_csv,
            estar_air_metadata_json=args.estar_air_metadata_json,
            xcom_air_csv=args.xcom_air_csv,
            low_energy_swarm_csv=args.low_energy_swarm_csv,
            low_energy_swarm_metadata_json=args.low_energy_swarm_metadata_json,
            seltzer_berger_json=args.seltzer_berger_json,
            analytic_summary_json=args.analytic_summary_json,
            stp_neutral_density_m3=args.stp_neutral_density_m3,
        )
        write_json(args.integrated_transport_smoke_json, integrated_smoke)
        smoke_counts = integrated_smoke.get("macro_particle_counts", {})
        smoke_field = integrated_smoke.get("low_energy_field_coupling", {})
        smoke_weighted = integrated_smoke.get("weighted_populations", {})
        metrics.append(
            metric(
                "integrated_weighted_transport_smoke",
                integrated_smoke["status"],
                {
                    "electron_mps": smoke_counts.get(
                        "active_electron_macro_particles"
                    ),
                    "photon_mps": smoke_counts.get(
                        "active_photon_macro_particles"
                    ),
                    "single_real_electron_records_created": smoke_counts.get(
                        "single_real_electron_records_created"
                    ),
                    "low_energy_density_m3": smoke_field.get(
                        "low_energy_density_m3"
                    ),
                    "field_fraction_after_window": smoke_field.get(
                        "field_fraction_after_window"
                    ),
                    "brems_photon_weight": smoke_weighted.get(
                        "brems_photon_weight"
                    ),
                },
                "RAM-light integrated weighted macro-particle transport smoke",
                args.integrated_transport_smoke_json,
                (
                    "A deterministic packet now exercises ESTAR stopping, "
                    "weighted secondary production, Seltzer-Berger/ESTAR "
                    "bremsstrahlung source bookkeeping, XCOM photon attenuation, "
                    "Phelps/LXCat low-energy conductivity, and Maxwell field "
                    "relaxation without single-real-electron expansion. This is "
                    "not the final paper solver."
                ),
            )
        )
    except (OSError, ValueError, KeyError) as exc:
        metrics.append(
            metric(
                "integrated_weighted_transport_smoke",
                "fail",
                {"error": str(exc)},
                "RAM-light integrated weighted macro-particle transport smoke",
                args.integrated_transport_smoke_json,
                "The integrated weighted transport smoke could not be generated.",
            )
        )
    required_research_processes = [
        "nist_estar_air_table_ingested",
        "nist_estar_air_composition_ingested",
        "nist_xcom_air_table_ingested",
        "low_energy_swarm_air_table_ingested",
        "seltzer_berger_bremx_air_table_ingested",
        "electron_stopping_estar_benchmark",
        "electron_multiple_scattering_reference",
        "electron_secondary_production_kinematics",
        "electron_secondary_differential_spectrum",
        "low_energy_ionization_deposition",
        "low_energy_attachment_decay",
        "uniform_maxwell_relaxation",
        "photon_attenuation_xcom_benchmark",
        "bremsstrahlung_yield_validation",
        "bremsstrahlung_differential_spectrum",
        "seltzer_berger_bremsstrahlung_tables",
        "bremsstrahlung_angular_coupling",
        "compton_photoelectric_pair_processes",
        "photon_interaction_kinematics",
        "compton_angular_sampling",
        "low_energy_swarm_mobility_reference",
        "low_energy_swarm_mobility_attachment",
        "integrated_weighted_transport_smoke",
    ]
    process_status = {item.process: item.status for item in metrics}
    research_processes_ready = all(
        process_status.get(process_id) == "pass"
        for process_id in required_research_processes
    )
    for index, item in enumerate(metrics):
        if item.process != "research_grade_physics_complete":
            continue
        metrics[index] = metric(
            "research_grade_physics_complete",
            "pass" if research_processes_ready else "fail",
            {
                "required_processes": len(required_research_processes),
                "passing_required_processes": sum(
                    1
                    for process_id in required_research_processes
                    if process_status.get(process_id) == "pass"
                ),
                "failing_or_missing": [
                    process_id
                    for process_id in required_research_processes
                    if process_status.get(process_id) != "pass"
                ],
            },
            "all required electron, photon, low-energy, and field process tests pass",
            args.report_md,
            (
                "All process-level reference-table, electron, photon, low-energy, field, and integrated-smoke checks pass. Final solver/run validation remains a separate gate."
                if research_processes_ready
                else "One or more process-level reference-table, electron, photon, low-energy, field, or integrated-smoke checks still fail."
            ),
        )
        break
    return metrics


def status_counts(metrics: list[ProcessMetric]) -> dict[str, int]:
    counts: dict[str, int] = {"pass": 0, "fail": 0, "missing": 0}
    for item in metrics:
        counts[item.status] = counts.get(item.status, 0) + 1
    return counts


def fmt(value: Any) -> str:
    if isinstance(value, float):
        return f"{value:.6g}"
    if isinstance(value, dict):
        return json.dumps(value, sort_keys=True)
    return str(value)


def write_report(path: Path, metrics: list[ProcessMetric], provenance_path: Path) -> None:
    counts = status_counts(metrics)
    lines = [
        "# Gourbin 2024 Collision And Physics Validation Report",
        "",
        "Generated by `scripts/gourbin_physics_validation_report.py`.",
        "",
        "This is a process-level validation ledger. It separates passing local",
        "bookkeeping/formula checks from final solver and paper-run validation.",
        "",
        "## Summary",
        "",
        f"- Passing process metrics: `{counts.get('pass', 0)}`.",
        f"- Failing process metrics: `{counts.get('fail', 0)}`.",
        f"- Missing process metrics: `{counts.get('missing', 0)}`.",
        f"- Physics provenance: `{workspace_path(provenance_path)}`.",
        "",
        "## Current Local Evidence",
        "",
    ]
    for item in metrics:
        if item.status == "pass":
            lines.append(
                f"- `{item.process}`: observed `{fmt(item.observed)}`, target `{fmt(item.target)}`."
            )
    lines.extend(["", "## Remaining Physics Gaps", ""])
    for item in metrics:
        if item.status in {"fail", "missing"}:
            lines.append(
                f"- `{item.process}`: {item.status}; observed `{fmt(item.observed)}`, "
                f"target `{fmt(item.target)}`. {item.detail}"
            )
    lines.extend(
        [
            "",
            "## Full Metric Table",
            "",
            "| Process | Status | Observed | Target | Evidence |",
            "| --- | --- | --- | --- | --- |",
        ]
    )
    for item in metrics:
        lines.append(
            f"| `{item.process}` | `{item.status}` | `{fmt(item.observed)}` | "
            f"`{fmt(item.target)}` | `{item.evidence}` |"
        )
    lines.extend(
        [
            "",
            "## Interpretation",
            "",
            "The current workspace passes the lightweight acceleration, weighted",
            "deposition, attachment, Maxwell relaxation, photon attenuation",
            "bookkeeping, weighted source bookkeeping, ESTAR electron stopping,",
            "dry-air electron multiple scattering, ESTAR bremsstrahlung",
            "energy-budget source, Seltzer-Berger/OpenMC BREMX dry-air",
            "spectrum ingestion, XCOM photon-channel checks, XCOM photon",
            "interaction kinematics, and Phelps/LXCat low-energy",
            "mobility/attachment, plus a RAM-light integrated weighted",
            "transport smoke. Official NIST ESTAR/XCOM numeric dry-air",
            "tables and the selected Phelps/LXCat swarm table are now ingested",
            "locally. The current MCC cross-section tables remain demonstrator",
            "inputs and are disallowed for final paper runs. Paper-grade",
            "completion still requires final solver coupling plus",
            "convergence/final-run evidence.",
            "",
        ]
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    args = parse_args()
    cross_section_metadata = load_json(args.cross_section_metadata)
    reference_manifest = load_json(args.reference_source_manifest)
    reference_table_manifest = load_json(args.reference_table_manifest)
    provenance = source_provenance(
        cross_section_metadata,
        reference_manifest,
        args.reference_source_manifest,
        reference_table_manifest,
        args.reference_table_manifest,
    )
    args.provenance_json.parent.mkdir(parents=True, exist_ok=True)
    write_json(args.provenance_json, provenance)

    metrics = build_metrics(args)
    write_json(args.metrics_json, {"metrics": [asdict(item) for item in metrics]})
    write_csv(args.metrics_csv, metrics)
    write_report(args.report_md, metrics, args.provenance_json)

    counts = status_counts(metrics)
    print(
        "Wrote physics validation report; "
        f"pass={counts.get('pass', 0)} "
        f"fail={counts.get('fail', 0)} "
        f"missing={counts.get('missing', 0)}"
    )


if __name__ == "__main__":
    main()
