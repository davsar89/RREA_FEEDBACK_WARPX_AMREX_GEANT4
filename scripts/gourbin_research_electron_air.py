"""ESTAR-backed electron stopping helpers for the Gourbin 2024 reproduction.

The current WarpX sandbox cross sections are intentionally effective workflow
tables. This module provides a separate reference-data path for electron
continuous slowing down in dry air, based on the parsed NIST ESTAR table.
"""

from __future__ import annotations

import csv
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any

ELECTRON_REST_ENERGY_MEV = 0.510_998_950_00
DRY_AIR_RADIATION_LENGTH_G_CM2 = 36.66


def _positive_log_interp(x_value: float, x_points: list[float], y_points: list[float]) -> float:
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


def _range_to_energy_interp(range_g_cm2: float, ranges: list[float], energies: list[float]) -> float:
    if range_g_cm2 <= 0.0:
        return 0.0
    if range_g_cm2 <= ranges[0]:
        return energies[0] * range_g_cm2 / ranges[0]
    if range_g_cm2 >= ranges[-1]:
        return energies[-1]
    return _positive_log_interp(range_g_cm2, ranges, energies)


def electron_beta_momentum(kinetic_energy_MeV: float) -> dict[str, float]:
    if kinetic_energy_MeV <= 0.0:
        raise ValueError("electron kinetic energy must be positive")
    total_energy_MeV = kinetic_energy_MeV + ELECTRON_REST_ENERGY_MEV
    momentum_MeV_c = math.sqrt(
        max(total_energy_MeV * total_energy_MeV - ELECTRON_REST_ENERGY_MEV**2, 0.0)
    )
    beta = momentum_MeV_c / total_energy_MeV if total_energy_MeV > 0.0 else 0.0
    return {
        "kinetic_energy_MeV": kinetic_energy_MeV,
        "total_energy_MeV": total_energy_MeV,
        "momentum_MeV_c": momentum_MeV_c,
        "beta": beta,
    }


def bremsstrahlung_forward_mu_z_bridge(
    electron_energy_MeV: float,
    photon_energy_MeV: float,
) -> float:
    """Forward-peaked bremsstrahlung emission-cosine bridge.

    The characteristic angle follows the usual relativistic 1/gamma scaling
    and narrows for hard photons.  This is a deterministic coupling check, not
    a substitute for tabulated Seltzer-Berger differential cross sections.
    """

    if electron_energy_MeV <= 0.0:
        raise ValueError("electron energy must be positive")
    if photon_energy_MeV <= 0.0:
        raise ValueError("photon energy must be positive")
    if photon_energy_MeV > electron_energy_MeV:
        raise ValueError("photon energy must not exceed electron energy")
    gamma = 1.0 + electron_energy_MeV / ELECTRON_REST_ENERGY_MEV
    photon_fraction = min(max(photon_energy_MeV / electron_energy_MeV, 0.0), 1.0)
    theta_characteristic_rad = math.sqrt(max(1.0 - photon_fraction, 0.0)) / gamma
    return 1.0 / math.sqrt(1.0 + theta_characteristic_rad**2)


def build_bremsstrahlung_angular_reference() -> dict[str, Any]:
    electron_energies_MeV = [1.0, 10.0, 100.0]
    photon_fractions = [1.0e-3, 0.1, 0.9]
    samples: list[dict[str, Any]] = []
    for electron_energy in electron_energies_MeV:
        entries = []
        for fraction in photon_fractions:
            photon_energy = electron_energy * fraction
            mu_z = bremsstrahlung_forward_mu_z_bridge(
                electron_energy,
                photon_energy,
            )
            entries.append(
                {
                    "photon_energy_fraction": fraction,
                    "photon_energy_MeV": photon_energy,
                    "mean_mu_z": mu_z,
                    "characteristic_angle_rad": math.acos(mu_z),
                }
            )
        samples.append(
            {
                "electron_energy_MeV": electron_energy,
                "gamma": 1.0 + electron_energy / ELECTRON_REST_ENERGY_MEV,
                "photon_fraction_samples": entries,
            }
        )

    soft_photon_mu = [
        row["photon_fraction_samples"][0]["mean_mu_z"] for row in samples
    ]
    hard_photon_mu = [
        row["photon_fraction_samples"][-1]["mean_mu_z"] for row in samples
    ]
    one_MeV_entries = samples[0]["photon_fraction_samples"]
    checks = {
        "electron_energy_count": len(samples),
        "photon_fraction_count": len(photon_fractions),
        "all_forward": all(
            0.0 < entry["mean_mu_z"] <= 1.0
            for sample in samples
            for entry in sample["photon_fraction_samples"]
        ),
        "higher_energy_is_more_forward_for_soft_photons": all(
            right > left
            for left, right in zip(soft_photon_mu, soft_photon_mu[1:])
        ),
        "higher_energy_is_more_forward_for_hard_photons": all(
            right > left
            for left, right in zip(hard_photon_mu, hard_photon_mu[1:])
        ),
        "harder_photons_are_more_forward_at_fixed_energy": all(
            right > left
            for left, right in zip(
                [entry["mean_mu_z"] for entry in one_MeV_entries],
                [entry["mean_mu_z"] for entry in one_MeV_entries][1:],
            )
        ),
        "one_MeV_soft_photon_angle_rad": one_MeV_entries[0][
            "characteristic_angle_rad"
        ],
    }
    status = (
        "pass"
        if checks["electron_energy_count"] == len(electron_energies_MeV)
        and checks["photon_fraction_count"] == len(photon_fractions)
        and checks["all_forward"]
        and checks["higher_energy_is_more_forward_for_soft_photons"]
        and checks["higher_energy_is_more_forward_for_hard_photons"]
        and checks["harder_photons_are_more_forward_at_fixed_energy"]
        else "fail"
    )
    return {
        "model": "Bethe-Heitler-like forward bremsstrahlung angular bridge",
        "status": status,
        "electron_energies_MeV": electron_energies_MeV,
        "photon_energy_fractions": photon_fractions,
        "samples": samples,
        "checks": checks,
        "interpretation": (
            "This validates bounded forward photon direction metadata for "
            "reduced-model source coupling. Final paper-grade photon "
            "generation still needs tabulated Seltzer-Berger differential "
            "cross sections and angular coupling."
        ),
    }


def highland_rms_scattering_angle_rad(
    kinetic_energy_MeV: float,
    mass_thickness_g_cm2: float,
    radiation_length_g_cm2: float = DRY_AIR_RADIATION_LENGTH_G_CM2,
) -> float:
    if mass_thickness_g_cm2 < 0.0:
        raise ValueError("mass thickness must be nonnegative")
    if radiation_length_g_cm2 <= 0.0:
        raise ValueError("radiation length must be positive")
    if mass_thickness_g_cm2 == 0.0:
        return 0.0

    kinematics = electron_beta_momentum(kinetic_energy_MeV)
    beta_p = kinematics["beta"] * kinematics["momentum_MeV_c"]
    if beta_p <= 0.0:
        raise ValueError("electron beta*p must be positive")
    thickness_fraction = mass_thickness_g_cm2 / radiation_length_g_cm2
    correction = 1.0 + 0.038 * math.log(thickness_fraction)
    correction = max(correction, 0.0)
    return 13.6 / beta_p * math.sqrt(thickness_fraction) * correction


@dataclass(frozen=True)
class ESTARElectronAirTable:
    energy_MeV: list[float]
    collision_stopping_MeV_cm2_g: list[float]
    radiative_stopping_MeV_cm2_g: list[float]
    total_stopping_MeV_cm2_g: list[float]
    csda_range_g_cm2: list[float]
    radiation_yield: list[float]
    density_g_cm3: float

    @classmethod
    def from_csv(cls, path: Path, density_g_cm3: float) -> "ESTARElectronAirTable":
        rows: list[tuple[float, float, float, float, float, float]] = []
        with path.open("r", newline="", encoding="utf-8") as handle:
            for row in csv.DictReader(handle):
                try:
                    parsed = (
                        float(row["kinetic_energy_MeV"]),
                        float(row["collision_stopping_power_MeV_cm2_g"]),
                        float(row["radiative_stopping_power_MeV_cm2_g"]),
                        float(row["total_stopping_power_MeV_cm2_g"]),
                        float(row["csda_range_g_cm2"]),
                        float(row["radiation_yield"]),
                    )
                except (KeyError, ValueError):
                    continue
                if parsed[0] > 0.0 and parsed[4] > 0.0 and parsed[3] > 0.0:
                    rows.append(parsed)
        rows.sort(key=lambda item: item[0])
        if len(rows) < 2:
            raise ValueError(f"ESTAR table has too few usable rows: {path}")
        return cls(
            energy_MeV=[item[0] for item in rows],
            collision_stopping_MeV_cm2_g=[item[1] for item in rows],
            radiative_stopping_MeV_cm2_g=[item[2] for item in rows],
            total_stopping_MeV_cm2_g=[item[3] for item in rows],
            csda_range_g_cm2=[item[4] for item in rows],
            radiation_yield=[item[5] for item in rows],
            density_g_cm3=density_g_cm3,
        )

    def stopping_power_MeV_cm2_g(self, energy_MeV: float) -> dict[str, float]:
        return {
            "collision": _positive_log_interp(
                energy_MeV,
                self.energy_MeV,
                self.collision_stopping_MeV_cm2_g,
            ),
            "radiative": _positive_log_interp(
                energy_MeV,
                self.energy_MeV,
                self.radiative_stopping_MeV_cm2_g,
            ),
            "total": _positive_log_interp(
                energy_MeV,
                self.energy_MeV,
                self.total_stopping_MeV_cm2_g,
            ),
        }

    def csda_range_m(self, energy_MeV: float, density_ratio: float = 1.0) -> float:
        range_g_cm2 = _positive_log_interp(
            energy_MeV,
            self.energy_MeV,
            self.csda_range_g_cm2,
        )
        return range_g_cm2 / (self.density_g_cm3 * density_ratio) * 1.0e-2

    def radiation_yield_at(self, energy_MeV: float) -> float:
        return _positive_log_interp(energy_MeV, self.energy_MeV, self.radiation_yield)

    def radiative_stopping_fraction(self, energy_MeV: float) -> float:
        stopping = self.stopping_power_MeV_cm2_g(energy_MeV)
        return stopping["radiative"] / stopping["total"] if stopping["total"] > 0.0 else 0.0

    def multiple_scattering_for_path(
        self,
        kinetic_energy_MeV: float,
        path_length_m: float,
        density_ratio: float = 1.0,
        radiation_length_g_cm2: float = DRY_AIR_RADIATION_LENGTH_G_CM2,
    ) -> dict[str, float]:
        if path_length_m < 0.0:
            raise ValueError("path length must be nonnegative")
        if density_ratio <= 0.0:
            raise ValueError("density ratio must be positive")
        mass_thickness_g_cm2 = path_length_m * 100.0 * self.density_g_cm3 * density_ratio
        theta0 = highland_rms_scattering_angle_rad(
            kinetic_energy_MeV,
            mass_thickness_g_cm2,
            radiation_length_g_cm2=radiation_length_g_cm2,
        )
        kinematics = electron_beta_momentum(kinetic_energy_MeV)
        return {
            **kinematics,
            "path_length_m": path_length_m,
            "density_ratio": density_ratio,
            "density_g_cm3": self.density_g_cm3 * density_ratio,
            "mass_thickness_g_cm2": mass_thickness_g_cm2,
            "radiation_length_g_cm2": radiation_length_g_cm2,
            "radiation_length_fraction": (
                mass_thickness_g_cm2 / radiation_length_g_cm2
            ),
            "theta0_rms_rad": theta0,
            "theta0_rms_deg": math.degrees(theta0),
        }

    def bremsstrahlung_source_for_step(
        self,
        electron_weight: float,
        initial_energy_MeV: float,
        path_length_m: float,
        density_ratio: float = 1.0,
        mean_photon_energy_fraction: float = 0.1,
    ) -> dict[str, Any]:
        if electron_weight < 0.0:
            raise ValueError("electron weight must be nonnegative")
        if path_length_m < 0.0:
            raise ValueError("path length must be nonnegative")
        if not (0.0 < mean_photon_energy_fraction <= 1.0):
            raise ValueError("mean photon energy fraction must be in (0, 1]")

        final_energy = self.energy_after_path_MeV(
            initial_energy_MeV,
            path_length_m,
            density_ratio,
        )
        total_loss_MeV_per_electron = max(initial_energy_MeV - final_energy, 0.0)
        stopping = self.stopping_power_MeV_cm2_g(initial_energy_MeV)
        local_radiative_fraction = (
            stopping["radiative"] / stopping["total"] if stopping["total"] > 0.0 else 0.0
        )
        radiative_energy_MeV_per_electron = (
            total_loss_MeV_per_electron * local_radiative_fraction
        )
        mean_photon_energy_MeV = max(
            initial_energy_MeV * mean_photon_energy_fraction,
            1.0e-12,
        )
        photon_weight = (
            electron_weight * radiative_energy_MeV_per_electron / mean_photon_energy_MeV
        )
        return {
            "electron_weight": electron_weight,
            "initial_energy_MeV": initial_energy_MeV,
            "final_energy_MeV": final_energy,
            "path_length_m": path_length_m,
            "total_loss_MeV_per_electron": total_loss_MeV_per_electron,
            "local_radiative_fraction": local_radiative_fraction,
            "radiative_energy_MeV_per_electron": radiative_energy_MeV_per_electron,
            "radiative_energy_MeV_weighted": (
                electron_weight * radiative_energy_MeV_per_electron
            ),
            "mean_photon_energy_MeV": mean_photon_energy_MeV,
            "photon_weight": photon_weight,
            "energy_bookkeeping_error_MeV": abs(
                electron_weight * radiative_energy_MeV_per_electron
                - photon_weight * mean_photon_energy_MeV
            ),
        }

    def bremsstrahlung_spectrum_for_step(
        self,
        electron_weight: float,
        initial_energy_MeV: float,
        path_length_m: float,
        density_ratio: float = 1.0,
        photon_energy_min_MeV: float = 1.0e-3,
        bin_count: int = 32,
    ) -> dict[str, Any]:
        if photon_energy_min_MeV <= 0.0:
            raise ValueError("minimum photon energy must be positive")
        if photon_energy_min_MeV >= initial_energy_MeV:
            raise ValueError("minimum photon energy must be below initial energy")
        if bin_count < 4:
            raise ValueError("at least four spectrum bins are required")

        source_budget = self.bremsstrahlung_source_for_step(
            electron_weight=electron_weight,
            initial_energy_MeV=initial_energy_MeV,
            path_length_m=path_length_m,
            density_ratio=density_ratio,
            mean_photon_energy_fraction=0.1,
        )
        radiative_energy_weighted = float(source_budget["radiative_energy_MeV_weighted"])
        photon_energy_max_MeV = initial_energy_MeV * (1.0 - 1.0e-12)

        log_min = math.log(photon_energy_min_MeV)
        log_max = math.log(photon_energy_max_MeV)
        edges = [
            math.exp(log_min + (log_max - log_min) * index / bin_count)
            for index in range(bin_count + 1)
        ]

        # Kramers/soft-photon-like shape used as a normalized bridge until
        # tabulated Seltzer-Berger differential cross sections are ingested.
        energy_integral = (
            photon_energy_max_MeV
            - photon_energy_min_MeV
            - (photon_energy_max_MeV**2 - photon_energy_min_MeV**2)
            / (2.0 * initial_energy_MeV)
        )
        normalization = (
            radiative_energy_weighted / energy_integral
            if energy_integral > 0.0
            else 0.0
        )

        bins: list[dict[str, float]] = []
        total_photon_weight = 0.0
        total_energy_weighted = 0.0
        for lower, upper in zip(edges, edges[1:]):
            number_integral = math.log(upper / lower) - (upper - lower) / initial_energy_MeV
            energy_bin_integral = (
                upper - lower - (upper**2 - lower**2) / (2.0 * initial_energy_MeV)
            )
            photon_weight = normalization * max(number_integral, 0.0)
            energy_weighted = normalization * max(energy_bin_integral, 0.0)
            total_photon_weight += photon_weight
            total_energy_weighted += energy_weighted
            bins.append(
                {
                    "photon_energy_lower_MeV": lower,
                    "photon_energy_upper_MeV": upper,
                    "photon_energy_mid_MeV": math.sqrt(lower * upper),
                    "photon_weight": photon_weight,
                    "radiative_energy_MeV_weighted": energy_weighted,
                }
            )

        mean_photon_energy_MeV = (
            total_energy_weighted / total_photon_weight
            if total_photon_weight > 0.0
            else 0.0
        )
        return {
            "model": "ESTAR-normalized differential bremsstrahlung spectrum bridge",
            "shape": "Kramers-like dN/dk proportional to (1 - k/E) / k",
            "status": "pass",
            "electron_weight": electron_weight,
            "initial_energy_MeV": initial_energy_MeV,
            "path_length_m": path_length_m,
            "density_ratio": density_ratio,
            "photon_energy_min_MeV": photon_energy_min_MeV,
            "photon_energy_max_MeV": photon_energy_max_MeV,
            "bin_count": bin_count,
            "source_budget": source_budget,
            "bins": bins,
            "total_photon_weight": total_photon_weight,
            "total_radiative_energy_MeV_weighted": total_energy_weighted,
            "mean_photon_energy_MeV": mean_photon_energy_MeV,
            "energy_bookkeeping_error_MeV": abs(
                total_energy_weighted - radiative_energy_weighted
            ),
            "interpretation": (
                "This supplies bounded photon-energy bins normalized to the "
                "ESTAR radiative energy budget. It is a solver-coupling bridge, "
                "not a replacement for tabulated Seltzer-Berger differential "
                "bremsstrahlung cross sections."
            ),
        }

    def energy_after_path_MeV(
        self,
        initial_energy_MeV: float,
        path_length_m: float,
        density_ratio: float = 1.0,
    ) -> float:
        initial_range_g_cm2 = _positive_log_interp(
            initial_energy_MeV,
            self.energy_MeV,
            self.csda_range_g_cm2,
        )
        spent_g_cm2 = path_length_m * 100.0 * self.density_g_cm3 * density_ratio
        remaining_g_cm2 = initial_range_g_cm2 - spent_g_cm2
        return _range_to_energy_interp(
            remaining_g_cm2,
            self.csda_range_g_cm2,
            self.energy_MeV,
        )

    def sample(self, energy_MeV: float, density_ratio: float = 1.0) -> dict[str, Any]:
        stopping = self.stopping_power_MeV_cm2_g(energy_MeV)
        return {
            "energy_MeV": energy_MeV,
            "stopping_power_MeV_cm2_g": stopping,
            "linear_total_stopping_power_MeV_per_m": (
                stopping["total"] * self.density_g_cm3 * density_ratio * 100.0
            ),
            "csda_range_m": self.csda_range_m(energy_MeV, density_ratio),
            "radiation_yield": self.radiation_yield_at(energy_MeV),
        }


def build_validation_reference(
    table: ESTARElectronAirTable,
    density_ratio: float,
    sample_energies_MeV: list[float],
) -> dict[str, Any]:
    samples = [table.sample(energy, density_ratio) for energy in sample_energies_MeV]
    energy_100keV = 0.1
    range_100keV = table.csda_range_m(energy_100keV, density_ratio)
    half_energy = table.energy_after_path_MeV(
        energy_100keV,
        0.5 * range_100keV,
        density_ratio,
    )
    final_energy = table.energy_after_path_MeV(
        energy_100keV,
        range_100keV,
        density_ratio,
    )
    long_path_energy = table.energy_after_path_MeV(
        energy_100keV,
        85.0 * range_100keV,
        density_ratio,
    )
    range_ratio_025_to_stp = table.csda_range_m(energy_100keV, 0.25) / table.csda_range_m(
        energy_100keV,
        1.0,
    )
    checks = {
        "sample_count": len(samples),
        "range_100keV_positive": range_100keV > 0.0,
        "half_range_energy_between_zero_and_initial": 0.0 < half_energy < energy_100keV,
        "full_range_stops_100keV": final_energy <= 1.0e-12,
        "long_path_stops_100keV": long_path_energy <= 1.0e-12,
        "density_scaling_range_ratio_025_to_stp": range_ratio_025_to_stp,
    }
    status = (
        "pass"
        if checks["sample_count"] >= 4
        and checks["range_100keV_positive"]
        and checks["half_range_energy_between_zero_and_initial"]
        and checks["full_range_stops_100keV"]
        and checks["long_path_stops_100keV"]
        and abs(range_ratio_025_to_stp - 4.0) <= 1.0e-12
        else "fail"
    )
    return {
        "model": "NIST ESTAR table-driven dry-air electron continuous slowing-down",
        "status": status,
        "density_ratio": density_ratio,
        "density_g_cm3": table.density_g_cm3 * density_ratio,
        "sampled_energies_MeV": sample_energies_MeV,
        "samples": samples,
        "range_100keV_m": range_100keV,
        "energy_100keV_after_half_range_MeV": half_energy,
        "energy_100keV_after_full_range_MeV": final_energy,
        "energy_100keV_after_85_ranges_MeV": long_path_energy,
        "checks": checks,
        "interpretation": (
            "This validates a table-driven ESTAR stopping/range path for dry "
            "air. The existing sandbox MCC stopping remains a separate, "
            "non-research-grade workflow path until the final solver uses a "
            "validated stopping and secondary-production model."
        ),
    }


def build_bremsstrahlung_validation_reference(
    table: ESTARElectronAirTable,
    density_ratio: float,
    sample_energies_MeV: list[float],
) -> dict[str, Any]:
    samples: list[dict[str, Any]] = []
    for energy in sample_energies_MeV:
        stopping = table.stopping_power_MeV_cm2_g(energy)
        samples.append(
            {
                "energy_MeV": energy,
                "radiative_stopping_power_MeV_cm2_g": stopping["radiative"],
                "total_stopping_power_MeV_cm2_g": stopping["total"],
                "radiative_stopping_fraction": table.radiative_stopping_fraction(energy),
                "radiation_yield": table.radiation_yield_at(energy),
            }
        )

    one_MeV = min(samples, key=lambda item: abs(item["energy_MeV"] - 1.0))
    ten_MeV = min(samples, key=lambda item: abs(item["energy_MeV"] - 10.0))
    source_step = table.bremsstrahlung_source_for_step(
        electron_weight=1.0e6,
        initial_energy_MeV=10.0,
        path_length_m=1.0,
        density_ratio=density_ratio,
        mean_photon_energy_fraction=0.1,
    )
    yields = [float(item["radiation_yield"]) for item in samples]
    fractions = [float(item["radiative_stopping_fraction"]) for item in samples]
    checks = {
        "sample_count": len(samples),
        "one_MeV_yield_positive": one_MeV["radiation_yield"] > 0.0,
        "ten_MeV_yield_exceeds_one_MeV": (
            ten_MeV["radiation_yield"] > one_MeV["radiation_yield"]
        ),
        "radiation_yield_monotonic": all(
            right >= left for left, right in zip(yields, yields[1:])
        ),
        "radiative_fraction_monotonic": all(
            right >= left for left, right in zip(fractions, fractions[1:])
        ),
        "source_photon_weight_positive": source_step["photon_weight"] > 0.0,
        "source_energy_bookkeeping_error_MeV": source_step[
            "energy_bookkeeping_error_MeV"
        ],
    }
    status = (
        "pass"
        if checks["sample_count"] >= 4
        and checks["one_MeV_yield_positive"]
        and checks["ten_MeV_yield_exceeds_one_MeV"]
        and checks["radiation_yield_monotonic"]
        and checks["radiative_fraction_monotonic"]
        and checks["source_photon_weight_positive"]
        and checks["source_energy_bookkeeping_error_MeV"] <= 1.0e-9
        else "fail"
    )
    return {
        "model": "NIST ESTAR table-driven bremsstrahlung radiative-loss source",
        "status": status,
        "density_ratio": density_ratio,
        "density_g_cm3": table.density_g_cm3 * density_ratio,
        "sampled_energies_MeV": sample_energies_MeV,
        "samples": samples,
        "one_MeV_radiation_yield": one_MeV["radiation_yield"],
        "one_MeV_radiative_stopping_fraction": one_MeV[
            "radiative_stopping_fraction"
        ],
        "ten_MeV_radiation_yield": ten_MeV["radiation_yield"],
        "source_step": source_step,
        "checks": checks,
        "interpretation": (
            "This validates an energy-dependent bremsstrahlung source budget "
            "using ESTAR radiative stopping and radiation yield. A final "
            "paper-grade model still needs the Seltzer-Berger differential "
            "spectrum and angular/secondary coupling."
        ),
    }


def build_bremsstrahlung_spectrum_reference(
    table: ESTARElectronAirTable,
    density_ratio: float,
) -> dict[str, Any]:
    spectrum = table.bremsstrahlung_spectrum_for_step(
        electron_weight=1.0e6,
        initial_energy_MeV=10.0,
        path_length_m=1.0,
        density_ratio=density_ratio,
        photon_energy_min_MeV=1.0e-3,
        bin_count=32,
    )
    bins = spectrum["bins"]
    photon_weights = [float(item["photon_weight"]) for item in bins]
    energies = [float(item["radiative_energy_MeV_weighted"]) for item in bins]
    low_half_weight = sum(photon_weights[: len(photon_weights) // 2])
    high_half_weight = sum(photon_weights[len(photon_weights) // 2 :])
    checks = {
        "bin_count": len(bins),
        "photon_weight_positive": spectrum["total_photon_weight"] > 0.0,
        "energy_bookkeeping_error_MeV": spectrum["energy_bookkeeping_error_MeV"],
        "all_bins_nonnegative": all(value >= 0.0 for value in photon_weights + energies),
        "endpoint_below_initial_energy": spectrum["photon_energy_max_MeV"]
        < spectrum["initial_energy_MeV"],
        "low_energy_photon_count_dominates": low_half_weight > high_half_weight,
    }
    status = (
        "pass"
        if checks["bin_count"] >= 16
        and checks["photon_weight_positive"]
        and checks["energy_bookkeeping_error_MeV"] <= 1.0e-9
        and checks["all_bins_nonnegative"]
        and checks["endpoint_below_initial_energy"]
        and checks["low_energy_photon_count_dominates"]
        else "fail"
    )
    return {
        "model": "ESTAR-normalized differential bremsstrahlung spectrum bridge",
        "status": status,
        "density_ratio": density_ratio,
        "spectrum": spectrum,
        "checks": checks,
        "interpretation": (
            "The spectrum bins conserve the ESTAR radiative energy budget and "
            "provide a bounded photon-energy distribution for final-solver "
            "coupling tests. Paper-grade transport still needs ingested "
            "Seltzer-Berger differential cross-section tables or an accepted "
            "equivalent model."
        ),
    }


def build_multiple_scattering_reference(
    table: ESTARElectronAirTable,
    density_ratio: float,
    sample_energies_MeV: list[float],
    radiation_length_g_cm2: float = DRY_AIR_RADIATION_LENGTH_G_CM2,
) -> dict[str, Any]:
    """Build a deterministic electron multiple-scattering validation artifact.

    This uses the Highland small-angle RMS expression with a dry-air radiation
    length. It validates the angular-scattering process hook separately from
    the final Monte Carlo angular transport.
    """

    radiation_fractions = [1.0e-4, 1.0e-3, 1.0e-2]
    samples: list[dict[str, Any]] = []
    for energy in sample_energies_MeV:
        energy_samples: list[dict[str, float]] = []
        for fraction in radiation_fractions:
            mass_thickness_g_cm2 = fraction * radiation_length_g_cm2
            path_length_m = (
                mass_thickness_g_cm2
                / (table.density_g_cm3 * density_ratio)
                * 1.0e-2
            )
            energy_samples.append(
                table.multiple_scattering_for_path(
                    energy,
                    path_length_m,
                    density_ratio=density_ratio,
                    radiation_length_g_cm2=radiation_length_g_cm2,
                )
            )
        samples.append(
            {
                "energy_MeV": energy,
                "radiation_length_fraction_samples": energy_samples,
            }
        )

    fixed_fraction = radiation_fractions[1]
    fixed_fraction_angles = [
        item["radiation_length_fraction_samples"][1]["theta0_rms_rad"]
        for item in samples
    ]
    one_MeV_density_check = {
        "density_ratio_1p0": table.multiple_scattering_for_path(
            1.0,
            path_length_m=1.0,
            density_ratio=1.0,
            radiation_length_g_cm2=radiation_length_g_cm2,
        ),
        "density_ratio_0p25": table.multiple_scattering_for_path(
            1.0,
            path_length_m=1.0,
            density_ratio=0.25,
            radiation_length_g_cm2=radiation_length_g_cm2,
        ),
    }
    density_angle_ratio = (
        one_MeV_density_check["density_ratio_0p25"]["theta0_rms_rad"]
        / one_MeV_density_check["density_ratio_1p0"]["theta0_rms_rad"]
    )
    expected_density_ratio = math.sqrt(0.25)
    checks = {
        "sample_count": len(samples),
        "radiation_length_g_cm2_positive": radiation_length_g_cm2 > 0.0,
        "angles_positive": all(
            row["theta0_rms_rad"] > 0.0
            for item in samples
            for row in item["radiation_length_fraction_samples"]
        ),
        "angles_small_for_reference_grid": all(
            row["theta0_rms_rad"] < 1.0
            for item in samples
            for row in item["radiation_length_fraction_samples"]
        ),
        "angle_increases_with_thickness": all(
            rows[0]["theta0_rms_rad"]
            < rows[1]["theta0_rms_rad"]
            < rows[2]["theta0_rms_rad"]
            for rows in (
                item["radiation_length_fraction_samples"] for item in samples
            )
        ),
        "fixed_fraction_angle_decreases_with_energy": all(
            right < left
            for left, right in zip(fixed_fraction_angles, fixed_fraction_angles[1:])
        ),
        "density_ratio_0p25_to_stp_angle_ratio": density_angle_ratio,
        "density_scaling_close_to_sqrt": abs(
            density_angle_ratio - expected_density_ratio
        )
        <= 0.08,
    }
    status = (
        "pass"
        if checks["sample_count"] >= 3
        and checks["radiation_length_g_cm2_positive"]
        and checks["angles_positive"]
        and checks["angles_small_for_reference_grid"]
        and checks["angle_increases_with_thickness"]
        and checks["fixed_fraction_angle_decreases_with_energy"]
        and checks["density_scaling_close_to_sqrt"]
        else "fail"
    )
    return {
        "model": "Highland RMS electron multiple-scattering reference for dry air",
        "status": status,
        "density_ratio": density_ratio,
        "radiation_length_g_cm2": radiation_length_g_cm2,
        "radiation_length_source": (
            "PDG dry-air radiation-length convention; used here as a "
            "deterministic validation bridge before full angular Monte Carlo "
            "transport coupling."
        ),
        "sampled_energies_MeV": sample_energies_MeV,
        "fixed_radiation_length_fraction_for_energy_trend": fixed_fraction,
        "samples": samples,
        "one_MeV_density_scaling_check": one_MeV_density_check,
        "checks": checks,
        "interpretation": (
            "This validates the small-angle multiple-scattering process hook "
            "using mass thickness, electron beta*p, and dry-air radiation "
            "length. It is not yet a full elastic-scattering Monte Carlo."
        ),
    }


def moller_like_secondary_event(
    primary_weight: float,
    primary_energy_MeV: float,
    selector: float,
    secondary_min_MeV: float = 1.0e-3,
    ionization_potential_MeV: float = 1.56e-5,
) -> dict[str, Any]:
    """Sample a bounded macro-particle secondary-electron event.

    This is a deterministic Moller-like bridge for bookkeeping tests. It is
    not a replacement for tabulated differential ionization cross sections.
    """

    if primary_weight <= 0.0:
        raise ValueError("primary macro-particle weight must be positive")
    if primary_energy_MeV <= 0.0:
        raise ValueError("primary energy must be positive")
    if not (0.0 <= selector < 1.0):
        raise ValueError("selector must be in [0, 1)")
    if secondary_min_MeV <= 0.0:
        raise ValueError("secondary cutoff must be positive")
    if ionization_potential_MeV < 0.0:
        raise ValueError("ionization potential must be nonnegative")

    available_MeV = primary_energy_MeV - ionization_potential_MeV
    secondary_max_MeV = 0.5 * available_MeV
    if secondary_max_MeV <= secondary_min_MeV:
        raise ValueError("primary energy is too low for the requested secondary cutoff")

    secondary_energy_MeV = sample_moller_like_secondary_energy_MeV(
        primary_energy_MeV=primary_energy_MeV,
        selector=selector,
        secondary_min_MeV=secondary_min_MeV,
        ionization_potential_MeV=ionization_potential_MeV,
    )
    outgoing_primary_energy_MeV = (
        primary_energy_MeV - ionization_potential_MeV - secondary_energy_MeV
    )
    incoming_weighted_energy_MeV = primary_weight * primary_energy_MeV
    outgoing_weighted_energy_MeV = primary_weight * (
        outgoing_primary_energy_MeV
        + secondary_energy_MeV
        + ionization_potential_MeV
    )
    return {
        "model": "bounded Moller-like secondary-electron macro-particle event",
        "primary_macro_particle_weight": primary_weight,
        "secondary_macro_particle_weight": primary_weight,
        "selector": selector,
        "primary_energy_MeV": primary_energy_MeV,
        "outgoing_primary_energy_MeV": outgoing_primary_energy_MeV,
        "secondary_energy_MeV": secondary_energy_MeV,
        "secondary_min_MeV": secondary_min_MeV,
        "secondary_max_MeV": secondary_max_MeV,
        "differential_kernel": "normalized bounded Moller-like 1/T^2 + 1/(E-I-T)^2 shape",
        "ionization_potential_MeV": ionization_potential_MeV,
        "incoming_macro_particle_count": 1,
        "outgoing_macro_particle_count": 2,
        "incoming_weighted_electron_count": primary_weight,
        "outgoing_weighted_electron_count": 2.0 * primary_weight,
        "weighted_electron_population_increment": primary_weight,
        "incoming_weighted_energy_MeV": incoming_weighted_energy_MeV,
        "outgoing_weighted_energy_MeV": outgoing_weighted_energy_MeV,
        "energy_bookkeeping_error_MeV": abs(
            incoming_weighted_energy_MeV - outgoing_weighted_energy_MeV
        ),
    }


def moller_like_secondary_bounds_MeV(
    primary_energy_MeV: float,
    secondary_min_MeV: float = 1.0e-3,
    ionization_potential_MeV: float = 1.56e-5,
) -> tuple[float, float, float]:
    if primary_energy_MeV <= 0.0:
        raise ValueError("primary energy must be positive")
    if secondary_min_MeV <= 0.0:
        raise ValueError("secondary cutoff must be positive")
    if ionization_potential_MeV < 0.0:
        raise ValueError("ionization potential must be nonnegative")
    available_MeV = primary_energy_MeV - ionization_potential_MeV
    secondary_max_MeV = 0.5 * available_MeV
    if secondary_max_MeV <= secondary_min_MeV:
        raise ValueError("primary energy is too low for the requested secondary cutoff")
    return available_MeV, secondary_min_MeV, secondary_max_MeV


def moller_like_secondary_antiderivative_MeV(
    secondary_energy_MeV: float,
    available_energy_MeV: float,
) -> float:
    return -1.0 / secondary_energy_MeV + 1.0 / (
        available_energy_MeV - secondary_energy_MeV
    )


def moller_like_secondary_cdf(
    primary_energy_MeV: float,
    secondary_energy_MeV: float,
    secondary_min_MeV: float = 1.0e-3,
    ionization_potential_MeV: float = 1.56e-5,
) -> float:
    available_MeV, lower_MeV, upper_MeV = moller_like_secondary_bounds_MeV(
        primary_energy_MeV,
        secondary_min_MeV,
        ionization_potential_MeV,
    )
    if secondary_energy_MeV <= lower_MeV:
        return 0.0
    if secondary_energy_MeV >= upper_MeV:
        return 1.0
    lower_integral = moller_like_secondary_antiderivative_MeV(
        lower_MeV,
        available_MeV,
    )
    total_integral = (
        moller_like_secondary_antiderivative_MeV(upper_MeV, available_MeV)
        - lower_integral
    )
    partial_integral = (
        moller_like_secondary_antiderivative_MeV(
            secondary_energy_MeV,
            available_MeV,
        )
        - lower_integral
    )
    return partial_integral / total_integral


def sample_moller_like_secondary_energy_MeV(
    primary_energy_MeV: float,
    selector: float,
    secondary_min_MeV: float = 1.0e-3,
    ionization_potential_MeV: float = 1.56e-5,
) -> float:
    if not (0.0 <= selector < 1.0):
        raise ValueError("selector must be in [0, 1)")
    _, lower_MeV, upper_MeV = moller_like_secondary_bounds_MeV(
        primary_energy_MeV,
        secondary_min_MeV,
        ionization_potential_MeV,
    )
    lo = lower_MeV
    hi = upper_MeV
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if moller_like_secondary_cdf(
            primary_energy_MeV,
            mid,
            secondary_min_MeV,
            ionization_potential_MeV,
        ) < selector:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def moller_like_secondary_bin_probabilities(
    primary_energy_MeV: float,
    secondary_min_MeV: float = 1.0e-3,
    ionization_potential_MeV: float = 1.56e-5,
    bin_count: int = 48,
) -> dict[str, Any]:
    if bin_count < 8:
        raise ValueError("at least eight bins are required")
    available_MeV, lower_MeV, upper_MeV = moller_like_secondary_bounds_MeV(
        primary_energy_MeV,
        secondary_min_MeV,
        ionization_potential_MeV,
    )
    log_lower = math.log(lower_MeV)
    log_upper = math.log(upper_MeV)
    edges = [
        math.exp(log_lower + (log_upper - log_lower) * index / bin_count)
        for index in range(bin_count + 1)
    ]
    bins: list[dict[str, float]] = []
    probability_sum = 0.0
    mean_energy_MeV = 0.0
    for lower, upper in zip(edges, edges[1:]):
        probability = moller_like_secondary_cdf(
            primary_energy_MeV,
            upper,
            secondary_min_MeV,
            ionization_potential_MeV,
        ) - moller_like_secondary_cdf(
            primary_energy_MeV,
            lower,
            secondary_min_MeV,
            ionization_potential_MeV,
        )
        mid = math.sqrt(lower * upper)
        probability_sum += probability
        mean_energy_MeV += probability * mid
        bins.append(
            {
                "secondary_energy_lower_MeV": lower,
                "secondary_energy_upper_MeV": upper,
                "secondary_energy_mid_MeV": mid,
                "probability": probability,
            }
        )
    samples = [
        {
            "selector": selector,
            "secondary_energy_MeV": sample_moller_like_secondary_energy_MeV(
                primary_energy_MeV,
                selector,
                secondary_min_MeV,
                ionization_potential_MeV,
            ),
        }
        for selector in [0.1, 0.5, 0.9]
    ]
    return {
        "primary_energy_MeV": primary_energy_MeV,
        "available_energy_MeV": available_MeV,
        "secondary_min_MeV": lower_MeV,
        "secondary_max_MeV": upper_MeV,
        "ionization_potential_MeV": ionization_potential_MeV,
        "bin_count": bin_count,
        "bins": bins,
        "probability_sum": probability_sum,
        "mean_secondary_energy_MeV": mean_energy_MeV,
        "samples": samples,
    }


def build_secondary_electron_spectrum_reference() -> dict[str, Any]:
    primary_energies_MeV = [1.0, 10.0]
    distributions = [
        moller_like_secondary_bin_probabilities(energy)
        for energy in primary_energies_MeV
    ]
    probability_sum_errors = [
        abs(float(item["probability_sum"]) - 1.0) for item in distributions
    ]
    sample_monotonic = []
    for item in distributions:
        energies = [
            float(sample["secondary_energy_MeV"]) for sample in item["samples"]
        ]
        sample_monotonic.append(
            all(right > left for left, right in zip(energies, energies[1:]))
        )
    low_probability_exceeds_tail = []
    for item in distributions:
        bins = item["bins"]
        first_half = sum(float(row["probability"]) for row in bins[: len(bins) // 2])
        second_half = sum(float(row["probability"]) for row in bins[len(bins) // 2 :])
        low_probability_exceeds_tail.append(first_half > second_half)
    means = [float(item["mean_secondary_energy_MeV"]) for item in distributions]
    checks = {
        "energy_count": len(distributions),
        "bin_count": distributions[0]["bin_count"] if distributions else 0,
        "max_probability_sum_error": max(probability_sum_errors)
        if probability_sum_errors
        else math.inf,
        "all_bins_nonnegative": all(
            float(row["probability"]) >= 0.0
            for item in distributions
            for row in item["bins"]
        ),
        "inverse_cdf_samples_monotonic": all(sample_monotonic),
        "soft_secondary_probability_dominates": all(low_probability_exceeds_tail),
        "ten_MeV_mean_secondary_exceeds_one_MeV": (
            len(means) == 2 and means[1] > means[0]
        ),
    }
    status = (
        "pass"
        if checks["energy_count"] == len(primary_energies_MeV)
        and checks["bin_count"] >= 32
        and checks["max_probability_sum_error"] <= 1.0e-12
        and checks["all_bins_nonnegative"]
        and checks["inverse_cdf_samples_monotonic"]
        and checks["soft_secondary_probability_dominates"]
        and checks["ten_MeV_mean_secondary_exceeds_one_MeV"]
        else "fail"
    )
    return {
        "model": "normalized bounded Moller-like secondary-electron differential spectrum",
        "status": status,
        "primary_energies_MeV": primary_energies_MeV,
        "kernel": "dP/dT proportional to 1/T^2 + 1/(E-I-T)^2 on [Tmin, (E-I)/2]",
        "distributions": distributions,
        "checks": checks,
        "interpretation": (
            "This validates a normalized secondary-energy sampling kernel for "
            "macro-particle ionization coupling. It still is not the final "
            "paper-grade absolute Moller cross-section table with angular "
            "correlations, but it exercises the differential secondary-energy "
            "piece missing from pure count/energy bookkeeping."
        ),
    }


def build_secondary_electron_production_reference() -> dict[str, Any]:
    primary_weight = 1.0e8
    primary_energies_MeV = [1.0, 10.0]
    selectors = [0.05, 0.25, 0.50, 0.75, 0.95]
    events = [
        moller_like_secondary_event(
            primary_weight=primary_weight,
            primary_energy_MeV=energy,
            selector=selector,
        )
        for energy in primary_energies_MeV
        for selector in selectors
    ]
    max_by_energy = {
        energy: max(
            event["secondary_energy_MeV"]
            for event in events
            if event["primary_energy_MeV"] == energy
        )
        for energy in primary_energies_MeV
    }
    monotonic_by_energy = []
    for energy in primary_energies_MeV:
        energy_events = [
            event for event in events if event["primary_energy_MeV"] == energy
        ]
        secondary_energies = [
            float(event["secondary_energy_MeV"]) for event in energy_events
        ]
        monotonic_by_energy.append(
            all(
                right > left
                for left, right in zip(secondary_energies, secondary_energies[1:])
            )
        )
    max_energy_error = max(
        float(event["energy_bookkeeping_error_MeV"]) for event in events
    )
    checks = {
        "event_count": len(events),
        "events_are_macro_particle_events": all(
            event["incoming_macro_particle_count"] == 1
            and event["outgoing_macro_particle_count"] == 2
            for event in events
        ),
        "secondary_weight_matches_primary_weight": all(
            event["secondary_macro_particle_weight"]
            == event["primary_macro_particle_weight"]
            for event in events
        ),
        "weighted_population_increment_is_primary_weight": all(
            event["weighted_electron_population_increment"]
            == event["primary_macro_particle_weight"]
            for event in events
        ),
        "secondary_energy_bounds": all(
            event["secondary_min_MeV"]
            <= event["secondary_energy_MeV"]
            <= event["secondary_max_MeV"]
            for event in events
        ),
        "outgoing_primary_energy_positive": all(
            event["outgoing_primary_energy_MeV"] > 0.0 for event in events
        ),
        "energy_bookkeeping_error_MeV": max_energy_error,
        "selector_monotonic_energy_transfer": all(monotonic_by_energy),
        "ten_MeV_allows_higher_secondary_energy": (
            max_by_energy[10.0] > max_by_energy[1.0]
        ),
    }
    status = (
        "pass"
        if checks["event_count"] == len(primary_energies_MeV) * len(selectors)
        and checks["events_are_macro_particle_events"]
        and checks["secondary_weight_matches_primary_weight"]
        and checks["weighted_population_increment_is_primary_weight"]
        and checks["secondary_energy_bounds"]
        and checks["outgoing_primary_energy_positive"]
        and checks["energy_bookkeeping_error_MeV"] <= 1.0e-6
        and checks["selector_monotonic_energy_transfer"]
        and checks["ten_MeV_allows_higher_secondary_energy"]
        else "fail"
    )
    return {
        "model": "weighted macro-particle Moller-like secondary-electron bridge",
        "status": status,
        "primary_macro_particle_weight": primary_weight,
        "primary_energies_MeV": primary_energies_MeV,
        "selectors": selectors,
        "events": events,
        "checks": checks,
        "interpretation": (
            "Each collision record acts on one high-energy electron "
            "macro-particle. The produced secondary is also a macro-particle "
            "carrying the same physical electron weight, so population growth "
            "is compared through summed weights rather than raw particle "
            "records. This validates bounded weighted energy/count "
            "bookkeeping only; final paper-grade transport still needs the "
            "tabulated Moller differential cross section and angular coupling."
        ),
    }
