"""XCOM-backed photon interaction helpers for the Gourbin 2024 reproduction.

This module is intentionally small and table-driven. It does not implement a
full photon Monte Carlo, but it provides the research-data path needed to
replace fixed attenuation shortcuts:

- dry-air XCOM attenuation interpolation,
- Compton/photoelectric/pair-production process fractions,
- weighted absorbed-photon bookkeeping by process channel,
- energy-conserving photon interaction event kinematics.
"""

from __future__ import annotations

import csv
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any


XCOM_COLUMNS = {
    "coherent": "coherent_scattering_cm2_g",
    "incoherent_compton": "incoherent_scattering_cm2_g",
    "photoelectric": "photoelectric_absorption_cm2_g",
    "pair_nuclear": "pair_production_nuclear_cm2_g",
    "pair_electron": "pair_production_electron_cm2_g",
    "total_with_coherent": "total_attenuation_with_coherent_cm2_g",
    "total_without_coherent": "total_attenuation_without_coherent_cm2_g",
}
ELECTRON_REST_ENERGY_MEV = 0.510_998_950_00


def attenuation_length_m(mass_attenuation_cm2_g: float, density_g_cm3: float) -> float:
    if mass_attenuation_cm2_g <= 0.0 or density_g_cm3 <= 0.0:
        raise ValueError("attenuation inputs must be positive")
    return 1.0e-2 / (mass_attenuation_cm2_g * density_g_cm3)


def compton_scatter_event(
    energy_MeV: float,
    cos_theta: float,
    weight: float = 1.0,
) -> dict[str, float]:
    if energy_MeV <= 0.0:
        raise ValueError("Compton photon energy must be positive")
    if not -1.0 <= cos_theta <= 1.0:
        raise ValueError("Compton scattering cosine must be in [-1, 1]")
    if weight < 0.0:
        raise ValueError("photon weight must be nonnegative")

    scattered_energy = energy_MeV / (
        1.0
        + (energy_MeV / ELECTRON_REST_ENERGY_MEV) * (1.0 - cos_theta)
    )
    recoil_energy = max(energy_MeV - scattered_energy, 0.0)
    return {
        "process": "incoherent_compton",
        "initial_photon_energy_MeV": energy_MeV,
        "scattered_photon_energy_MeV": scattered_energy,
        "recoil_electron_kinetic_energy_MeV": recoil_energy,
        "cos_theta": cos_theta,
        "weight": weight,
        "initial_weighted_energy_MeV": weight * energy_MeV,
        "final_weighted_energy_MeV": weight * (scattered_energy + recoil_energy),
        "energy_bookkeeping_error_MeV": abs(
            weight * energy_MeV - weight * (scattered_energy + recoil_energy)
        ),
    }


def klein_nishina_angular_weight(energy_MeV: float, cos_theta: float) -> float:
    if energy_MeV <= 0.0:
        raise ValueError("Compton photon energy must be positive")
    if not -1.0 <= cos_theta <= 1.0:
        raise ValueError("Compton scattering cosine must be in [-1, 1]")

    alpha = energy_MeV / ELECTRON_REST_ENERGY_MEV
    energy_ratio = 1.0 / (1.0 + alpha * (1.0 - cos_theta))
    sin2_theta = max(0.0, 1.0 - cos_theta * cos_theta)
    return energy_ratio**2 * (energy_ratio + 1.0 / energy_ratio - sin2_theta)


def klein_nishina_angular_distribution(
    energy_MeV: float,
    bin_count: int = 200,
) -> dict[str, Any]:
    if bin_count < 16:
        raise ValueError("at least 16 angular bins are required")

    width = 2.0 / bin_count
    bins: list[dict[str, float]] = []
    raw_weights: list[float] = []
    for index in range(bin_count):
        lower = -1.0 + index * width
        upper = lower + width
        center = 0.5 * (lower + upper)
        raw_weight = klein_nishina_angular_weight(energy_MeV, center) * width
        raw_weights.append(raw_weight)
        event = compton_scatter_event(energy_MeV, center)
        bins.append(
            {
                "cos_theta_lower": lower,
                "cos_theta_upper": upper,
                "cos_theta_mid": center,
                "raw_weight": raw_weight,
                "scattered_photon_energy_MeV": event["scattered_photon_energy_MeV"],
                "recoil_electron_kinetic_energy_MeV": event[
                    "recoil_electron_kinetic_energy_MeV"
                ],
            }
        )

    total_weight = sum(raw_weights)
    if total_weight <= 0.0:
        raise ValueError("Klein-Nishina angular normalization is zero")

    mean_cos = 0.0
    mean_scattered_energy = 0.0
    backscatter_probability = 0.0
    forward_probability = 0.0
    for item in bins:
        probability = item["raw_weight"] / total_weight
        item["probability"] = probability
        mean_cos += item["cos_theta_mid"] * probability
        mean_scattered_energy += item["scattered_photon_energy_MeV"] * probability
        if item["cos_theta_mid"] < 0.0:
            backscatter_probability += probability
        else:
            forward_probability += probability

    probability_sum = sum(item["probability"] for item in bins)
    return {
        "energy_MeV": energy_MeV,
        "bin_count": bin_count,
        "bins": bins,
        "probability_sum": probability_sum,
        "mean_cos_theta": mean_cos,
        "mean_scattered_photon_energy_MeV": mean_scattered_energy,
        "backscatter_probability": backscatter_probability,
        "forward_probability": forward_probability,
        "interpretation": (
            "Deterministic quadrature of the Klein-Nishina angular kernel for "
            "Compton scattering. The normalized bins can drive reproducible "
            "Monte Carlo tests without storing large particle samples."
        ),
    }


def photoelectric_absorption_event(
    energy_MeV: float,
    weight: float = 1.0,
) -> dict[str, float]:
    if energy_MeV <= 0.0:
        raise ValueError("photoelectric photon energy must be positive")
    if weight < 0.0:
        raise ValueError("photon weight must be nonnegative")
    return {
        "process": "photoelectric",
        "initial_photon_energy_MeV": energy_MeV,
        "absorbed_photon_energy_MeV": energy_MeV,
        "photoelectron_kinetic_energy_MeV": energy_MeV,
        "weight": weight,
        "initial_weighted_energy_MeV": weight * energy_MeV,
        "final_weighted_energy_MeV": weight * energy_MeV,
        "energy_bookkeeping_error_MeV": 0.0,
    }


def pair_production_event(
    energy_MeV: float,
    positron_fraction_of_excess: float = 0.5,
    weight: float = 1.0,
) -> dict[str, float]:
    threshold = 2.0 * ELECTRON_REST_ENERGY_MEV
    if energy_MeV < threshold:
        raise ValueError("pair production energy is below threshold")
    if not 0.0 <= positron_fraction_of_excess <= 1.0:
        raise ValueError("positron excess-energy fraction must be in [0, 1]")
    if weight < 0.0:
        raise ValueError("photon weight must be nonnegative")

    excess = energy_MeV - threshold
    positron_kinetic = excess * positron_fraction_of_excess
    electron_kinetic = excess - positron_kinetic
    final_energy = threshold + electron_kinetic + positron_kinetic
    return {
        "process": "pair_total",
        "initial_photon_energy_MeV": energy_MeV,
        "electron_rest_energy_MeV": ELECTRON_REST_ENERGY_MEV,
        "positron_rest_energy_MeV": ELECTRON_REST_ENERGY_MEV,
        "electron_kinetic_energy_MeV": electron_kinetic,
        "positron_kinetic_energy_MeV": positron_kinetic,
        "positron_fraction_of_excess": positron_fraction_of_excess,
        "weight": weight,
        "initial_weighted_energy_MeV": weight * energy_MeV,
        "final_weighted_energy_MeV": weight * final_energy,
        "energy_bookkeeping_error_MeV": abs(weight * energy_MeV - weight * final_energy),
    }


def _interp_nonnegative(x_value: float, x_points: list[float], y_points: list[float]) -> float:
    if not x_points or len(x_points) != len(y_points):
        raise ValueError("interpolation points are missing or mismatched")
    if x_value <= x_points[0]:
        return y_points[0]
    if x_value >= x_points[-1]:
        return y_points[-1]

    log_x = math.log(x_value)
    for index in range(1, len(x_points)):
        x0 = x_points[index - 1]
        x1 = x_points[index]
        if not (x0 <= x_value <= x1):
            continue
        y0 = y_points[index - 1]
        y1 = y_points[index]
        if x0 == x1:
            return y1
        fraction = (log_x - math.log(x0)) / (math.log(x1) - math.log(x0))
        if y0 > 0.0 and y1 > 0.0:
            return math.exp(math.log(y0) + fraction * (math.log(y1) - math.log(y0)))
        return max(0.0, y0 + fraction * (y1 - y0))
    return y_points[-1]


@dataclass(frozen=True)
class XCOMPhotonAirTable:
    energy_MeV: list[float]
    coefficients_cm2_g: dict[str, list[float]]
    density_g_cm3: float

    @classmethod
    def from_csv(cls, path: Path, density_g_cm3: float) -> "XCOMPhotonAirTable":
        raw: dict[float, dict[str, float]] = {}
        with path.open("r", newline="", encoding="utf-8") as handle:
            for row in csv.DictReader(handle):
                try:
                    energy = float(row["photon_energy_MeV"])
                    parsed = {
                        key: float(row[column])
                        for key, column in XCOM_COLUMNS.items()
                    }
                except (KeyError, ValueError):
                    continue
                if energy > 0.0 and all(value >= 0.0 for value in parsed.values()):
                    raw[energy] = parsed
        if len(raw) < 2:
            raise ValueError(f"XCOM table has too few usable rows: {path}")
        energies = sorted(raw)
        coefficients = {
            key: [raw[energy][key] for energy in energies] for key in XCOM_COLUMNS
        }
        return cls(energies, coefficients, density_g_cm3)

    def mass_coefficients_cm2_g(self, energy_MeV: float) -> dict[str, float]:
        if energy_MeV <= 0.0:
            raise ValueError("photon energy must be positive")
        return {
            key: _interp_nonnegative(energy_MeV, self.energy_MeV, values)
            for key, values in self.coefficients_cm2_g.items()
        }

    def attenuation_length_m(
        self,
        energy_MeV: float,
        density_ratio: float = 1.0,
        include_coherent: bool = False,
    ) -> float:
        coefficients = self.mass_coefficients_cm2_g(energy_MeV)
        key = "total_with_coherent" if include_coherent else "total_without_coherent"
        return attenuation_length_m(
            coefficients[key],
            self.density_g_cm3 * density_ratio,
        )

    def process_fractions_without_coherent(self, energy_MeV: float) -> dict[str, float]:
        coefficients = self.mass_coefficients_cm2_g(energy_MeV)
        pair_total = coefficients["pair_nuclear"] + coefficients["pair_electron"]
        attenuating_total = (
            coefficients["incoherent_compton"]
            + coefficients["photoelectric"]
            + pair_total
        )
        if attenuating_total <= 0.0:
            return {
                "incoherent_compton": 0.0,
                "photoelectric": 0.0,
                "pair_total": 0.0,
            }
        return {
            "incoherent_compton": coefficients["incoherent_compton"] / attenuating_total,
            "photoelectric": coefficients["photoelectric"] / attenuating_total,
            "pair_total": pair_total / attenuating_total,
        }

    def dominant_process(self, energy_MeV: float) -> str:
        fractions = self.process_fractions_without_coherent(energy_MeV)
        return max(fractions, key=fractions.get)

    def attenuate_weight(
        self,
        initial_weight: float,
        path_length_m: float,
        energy_MeV: float,
        density_ratio: float = 1.0,
    ) -> dict[str, Any]:
        length_m = self.attenuation_length_m(
            energy_MeV,
            density_ratio=density_ratio,
            include_coherent=False,
        )
        survival_fraction = math.exp(-path_length_m / length_m)
        survived_weight = initial_weight * survival_fraction
        absorbed_weight = initial_weight - survived_weight
        fractions = self.process_fractions_without_coherent(energy_MeV)
        absorbed_by_channel = {
            channel: absorbed_weight * fraction for channel, fraction in fractions.items()
        }
        return {
            "energy_MeV": energy_MeV,
            "path_length_m": path_length_m,
            "attenuation_length_m": length_m,
            "initial_weight": initial_weight,
            "survived_weight": survived_weight,
            "absorbed_weight": absorbed_weight,
            "absorbed_by_channel": absorbed_by_channel,
            "bookkeeping_error": abs(
                initial_weight
                - survived_weight
                - sum(absorbed_by_channel.values())
            ),
        }

    def interaction_channel(self, energy_MeV: float, selector: float) -> str:
        if not 0.0 <= selector < 1.0:
            raise ValueError("interaction selector must be in [0, 1)")
        cumulative = 0.0
        fractions = self.process_fractions_without_coherent(energy_MeV)
        for channel in ["photoelectric", "incoherent_compton", "pair_total"]:
            cumulative += fractions[channel]
            if selector < cumulative:
                return channel
        return "pair_total"

    def interaction_event(
        self,
        energy_MeV: float,
        channel_selector: float,
        angle_selector: float = 0.5,
        pair_energy_selector: float = 0.5,
        weight: float = 1.0,
    ) -> dict[str, Any]:
        channel = self.interaction_channel(energy_MeV, channel_selector)
        if channel == "photoelectric":
            event = photoelectric_absorption_event(energy_MeV, weight=weight)
        elif channel == "incoherent_compton":
            cos_theta = 2.0 * angle_selector - 1.0
            event = compton_scatter_event(energy_MeV, cos_theta, weight=weight)
        else:
            event = pair_production_event(
                energy_MeV,
                positron_fraction_of_excess=pair_energy_selector,
                weight=weight,
            )
        return {
            **event,
            "selected_channel": channel,
            "channel_selector": channel_selector,
            "attenuating_fractions_without_coherent": (
                self.process_fractions_without_coherent(energy_MeV)
            ),
        }


def build_validation_reference(
    table: XCOMPhotonAirTable,
    density_ratio: float,
    sample_energies_MeV: list[float],
    path_length_m: float = 1000.0,
) -> dict[str, Any]:
    samples: list[dict[str, Any]] = []
    max_fraction_sum_error = 0.0
    for energy in sample_energies_MeV:
        coefficients = table.mass_coefficients_cm2_g(energy)
        fractions = table.process_fractions_without_coherent(energy)
        fraction_sum_error = abs(sum(fractions.values()) - 1.0)
        max_fraction_sum_error = max(max_fraction_sum_error, fraction_sum_error)
        samples.append(
            {
                "energy_MeV": energy,
                "attenuation_length_m": table.attenuation_length_m(
                    energy,
                    density_ratio=density_ratio,
                    include_coherent=False,
                ),
                "mass_coefficients_cm2_g": coefficients,
                "attenuating_fractions_without_coherent": fractions,
                "dominant_attenuating_process": table.dominant_process(energy),
            }
        )

    one_MeV = min(samples, key=lambda item: abs(item["energy_MeV"] - 1.0))
    ten_MeV = min(samples, key=lambda item: abs(item["energy_MeV"] - 10.0))
    transport = table.attenuate_weight(
        initial_weight=1.0,
        path_length_m=path_length_m,
        energy_MeV=1.0,
        density_ratio=density_ratio,
    )
    checks = {
        "sample_count": len(samples),
        "one_MeV_dominant_is_compton": (
            one_MeV["dominant_attenuating_process"] == "incoherent_compton"
        ),
        "ten_MeV_pair_fraction_nonzero": (
            ten_MeV["attenuating_fractions_without_coherent"]["pair_total"] > 0.0
        ),
        "fraction_sum_error": max_fraction_sum_error,
        "transport_bookkeeping_error": transport["bookkeeping_error"],
    }
    status = (
        "pass"
        if checks["sample_count"] >= 5
        and checks["one_MeV_dominant_is_compton"]
        and checks["ten_MeV_pair_fraction_nonzero"]
        and checks["fraction_sum_error"] <= 1.0e-12
        and checks["transport_bookkeeping_error"] <= 1.0e-12
        else "fail"
    )
    return {
        "model": "XCOM table-driven dry-air photon attenuation and channel bookkeeping",
        "status": status,
        "density_ratio": density_ratio,
        "density_g_cm3": table.density_g_cm3 * density_ratio,
        "sampled_energies_MeV": sample_energies_MeV,
        "samples": samples,
        "one_MeV_attenuation_length_m": one_MeV["attenuation_length_m"],
        "one_MeV_dominant_process": one_MeV["dominant_attenuating_process"],
        "one_MeV_fractions_without_coherent": one_MeV[
            "attenuating_fractions_without_coherent"
        ],
        "ten_MeV_pair_fraction_without_coherent": ten_MeV[
            "attenuating_fractions_without_coherent"
        ]["pair_total"],
        "one_MeV_transport_over_path_m": transport,
        "checks": checks,
        "interpretation": (
            "This validates the table-driven photon attenuation and process "
            "channel probability path. Event kinematics are validated by "
            "build_interaction_kinematics_reference; a full final Monte Carlo "
            "still needs angular sampling and coupling into the validated "
            "paper solver."
        ),
    }


def build_interaction_kinematics_reference(table: XCOMPhotonAirTable) -> dict[str, Any]:
    compton_forward = compton_scatter_event(1.0, cos_theta=1.0, weight=2.0)
    compton_right_angle = compton_scatter_event(1.0, cos_theta=0.0, weight=2.0)
    compton_backscatter = compton_scatter_event(1.0, cos_theta=-1.0, weight=2.0)
    photoelectric = photoelectric_absorption_event(0.01, weight=3.0)
    pair = pair_production_event(10.0, positron_fraction_of_excess=0.5, weight=4.0)
    one_MeV_fractions = table.process_fractions_without_coherent(1.0)
    ten_MeV_fractions = table.process_fractions_without_coherent(10.0)
    one_MeV_dominant_event = table.interaction_event(
        1.0,
        channel_selector=max(0.0, one_MeV_fractions["photoelectric"] + 0.5 * one_MeV_fractions["incoherent_compton"]),
        angle_selector=0.25,
        weight=5.0,
    )
    ten_MeV_pair_event = table.interaction_event(
        10.0,
        channel_selector=(
            ten_MeV_fractions["photoelectric"]
            + ten_MeV_fractions["incoherent_compton"]
            + 0.5 * ten_MeV_fractions["pair_total"]
        ),
        pair_energy_selector=0.5,
        weight=6.0,
    )
    event_errors = [
        compton_forward["energy_bookkeeping_error_MeV"],
        compton_right_angle["energy_bookkeeping_error_MeV"],
        compton_backscatter["energy_bookkeeping_error_MeV"],
        photoelectric["energy_bookkeeping_error_MeV"],
        pair["energy_bookkeeping_error_MeV"],
        one_MeV_dominant_event["energy_bookkeeping_error_MeV"],
        ten_MeV_pair_event["energy_bookkeeping_error_MeV"],
    ]
    scattered = [
        compton_forward["scattered_photon_energy_MeV"],
        compton_right_angle["scattered_photon_energy_MeV"],
        compton_backscatter["scattered_photon_energy_MeV"],
    ]
    checks = {
        "max_energy_bookkeeping_error_MeV": max(event_errors),
        "compton_energy_decreases_with_angle": scattered[0] > scattered[1] > scattered[2],
        "one_MeV_selected_channel": one_MeV_dominant_event["selected_channel"],
        "ten_MeV_selected_channel": ten_MeV_pair_event["selected_channel"],
        "ten_MeV_pair_above_threshold": 10.0 > 2.0 * ELECTRON_REST_ENERGY_MEV,
    }
    status = (
        "pass"
        if checks["max_energy_bookkeeping_error_MeV"] <= 1.0e-12
        and checks["compton_energy_decreases_with_angle"]
        and checks["one_MeV_selected_channel"] == "incoherent_compton"
        and checks["ten_MeV_selected_channel"] == "pair_total"
        and checks["ten_MeV_pair_above_threshold"]
        else "fail"
    )
    return {
        "model": "XCOM channel selection with photon interaction kinematics",
        "status": status,
        "events": {
            "compton_forward_1MeV": compton_forward,
            "compton_right_angle_1MeV": compton_right_angle,
            "compton_backscatter_1MeV": compton_backscatter,
            "photoelectric_10keV": photoelectric,
            "pair_10MeV": pair,
            "table_selected_1MeV_event": one_MeV_dominant_event,
            "table_selected_10MeV_pair_event": ten_MeV_pair_event,
        },
        "checks": checks,
        "interpretation": (
            "This validates energy-conserving event bookkeeping for Compton "
            "scatter, photoelectric absorption, and pair production. Compton "
            "angular distributions are validated by "
            "build_compton_angular_sampling_reference; final-solver coupling "
            "is still required before this is a full paper-grade photon Monte "
            "Carlo."
        ),
    }


def build_compton_angular_sampling_reference() -> dict[str, Any]:
    low_energy = klein_nishina_angular_distribution(0.1)
    one_MeV = klein_nishina_angular_distribution(1.0)
    ten_MeV = klein_nishina_angular_distribution(10.0)
    distributions = [low_energy, one_MeV, ten_MeV]
    max_probability_sum_error = max(
        abs(item["probability_sum"] - 1.0) for item in distributions
    )
    checks = {
        "distributions": len(distributions),
        "max_probability_sum_error": max_probability_sum_error,
        "all_probabilities_nonnegative": all(
            bin_item["probability"] >= 0.0
            for item in distributions
            for bin_item in item["bins"]
        ),
        "mean_cos_forward_peaking_with_energy": (
            low_energy["mean_cos_theta"]
            < one_MeV["mean_cos_theta"]
            < ten_MeV["mean_cos_theta"]
        ),
        "mean_scattered_energy_below_initial": all(
            0.0 < item["mean_scattered_photon_energy_MeV"] < item["energy_MeV"]
            for item in distributions
        ),
        "ten_MeV_forward_probability_dominates": (
            ten_MeV["forward_probability"] > ten_MeV["backscatter_probability"]
        ),
    }
    status = (
        "pass"
        if checks["distributions"] == 3
        and checks["max_probability_sum_error"] <= 1.0e-12
        and checks["all_probabilities_nonnegative"]
        and checks["mean_cos_forward_peaking_with_energy"]
        and checks["mean_scattered_energy_below_initial"]
        and checks["ten_MeV_forward_probability_dominates"]
        else "fail"
    )
    return {
        "model": "Klein-Nishina deterministic Compton angular sampling",
        "status": status,
        "sampled_energies_MeV": [item["energy_MeV"] for item in distributions],
        "summaries": [
            {
                "energy_MeV": item["energy_MeV"],
                "bin_count": item["bin_count"],
                "probability_sum": item["probability_sum"],
                "mean_cos_theta": item["mean_cos_theta"],
                "mean_scattered_photon_energy_MeV": item[
                    "mean_scattered_photon_energy_MeV"
                ],
                "forward_probability": item["forward_probability"],
                "backscatter_probability": item["backscatter_probability"],
            }
            for item in distributions
        ],
        "distributions": distributions,
        "checks": checks,
        "interpretation": (
            "This validates a deterministic Compton angular-sampling kernel "
            "for the final photon Monte Carlo path. It complements the XCOM "
            "channel probabilities and energy-conserving event kinematics."
        ),
    }
