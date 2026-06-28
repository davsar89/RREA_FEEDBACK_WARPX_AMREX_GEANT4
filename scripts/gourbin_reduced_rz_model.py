"""RAM-light reduced RZ macro-particle model for Gourbin 2024 targets.

This is a verification scaffold, not a research-grade replacement for the
Gourbin/Celestin hybrid code.  It implements the required bookkeeping and
couplings in a small axisymmetric model:

- weighted continuous seed macro-particle injection,
- high-energy electron macro-particles,
- photon macro-particles with weights,
- low-energy electron density as an RZ grid field,
- conductivity-driven local Maxwell relaxation of the acceleration field,
- opt-in high-weight macro-particle splitting and dynamic merging,
- full paper injection-rate scan and Figure 1-4 style prototype diagnostics.

The model is intentionally deterministic enough to be regression-tested and
small enough to keep RAM usage modest on a workstation.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

import numpy as np

from gourbin_research_electron_air import (
    ESTARElectronAirTable,
    bremsstrahlung_forward_mu_z_bridge,
)
from gourbin_research_photon_air import (
    XCOMPhotonAirTable,
    klein_nishina_angular_distribution,
)


EPS0 = 8.854_187_8128e-12
QE = 1.602_176_634e-19
CLIGHT = 299_792_458.0
ELECTRON_REST_ENERGY_EV = 510_998.950
DRY_AIR_DENSITY_G_CM3_STP = 0.00120479
DRY_AIR_RADIATION_LENGTH_G_CM2 = 36.66
IONIZATION_POTENTIAL_EV = 15.0
LOW_ENERGY_REFERENCE_CUTOFF_EV = 1_000.0
DEFAULT_OUTPUT_DIR = Path("results/gourbin_2024/reduced_rz")
DEFAULT_XCOM_AIR_CSV = Path("data/gourbin_2024/reference_tables/nist_xcom_air.csv")
DEFAULT_ESTAR_AIR_CSV = Path("data/gourbin_2024/reference_tables/nist_estar_air.csv")
DEFAULT_SELTZER_BERGER_AIR_CSV = Path(
    "data/gourbin_2024/reference_tables/seltzer_berger_bremx_air_mixture.csv"
)
DEFAULT_SEED_SCHEDULE_MANIFEST = Path(
    "cases/gourbin_2024/seed_schedules/seed_schedule_manifest.json"
)
PARTICLE_ESCAPE_MODES = {
    "absorb",
    "radial_reflect",
    "top_clamp",
    "radial_reflect_top_clamp",
}
SEED_SAMPLING_MODES = {"random", "stratified"}
TRANSPORT_SAMPLING_MODES = {"random", "stratified"}
MERGE_STRATEGIES = {"cell_moment", "systematic_resample"}
PARTICLE_GRID_COUPLING_MODES = {"nearest", "linear"}
PHOTON_ATTENUATION_MODELS = {"fixed", "xcom", "xcom_events"}
PHOTON_SOURCE_SPECTRUM_MODELS = {"monoenergetic", "kramers", "seltzer_berger"}
PHOTON_SOURCE_ANGULAR_MODELS = {"forward", "bethe_heitler"}
ELECTRON_ENERGY_LOSS_MODELS = {"none", "estar"}
ELECTRON_SPECIES_ID = 1
PHOTON_SPECIES_ID = 2
POSITRON_SPECIES_ID = 3
HIGH_ENERGY_ELECTRON_THRESHOLD_EV = 1.0e6
HIGH_ENERGY_PHOTON_THRESHOLD_EV = 1.0e3
REDUCED_PHOTON_ENERGY_EV = 1_000.0


def injection_rates() -> list[float]:
    return [2.94 * 10.0**power for power in range(13, 22)]


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def field_for_eta_v_per_m(eta: float) -> float:
    return 1.6e6 * eta


def calibrate_mobility(n_sat_m3: float, tau_rrea_s: float) -> float:
    return EPS0 / (QE * n_sat_m3 * tau_rrea_s)


def electron_multiple_scattering_theta0_rad(
    energy_eV: np.ndarray | float,
    path_length_m: np.ndarray | float,
    density_ratio: float,
    radiation_length_g_cm2: float = DRY_AIR_RADIATION_LENGTH_G_CM2,
) -> np.ndarray:
    """Highland RMS multiple-scattering angle for dry-air mass thickness."""

    if density_ratio <= 0.0:
        raise ValueError("density ratio must be positive")
    if radiation_length_g_cm2 <= 0.0:
        raise ValueError("radiation length must be positive")
    energy_MeV = np.asarray(energy_eV, dtype=np.float64) * 1.0e-6
    path = np.asarray(path_length_m, dtype=np.float64)
    if np.any(energy_MeV <= 0.0):
        raise ValueError("electron energy must be positive")
    if np.any(path < 0.0):
        raise ValueError("path length must be nonnegative")

    rest_MeV = ELECTRON_REST_ENERGY_EV * 1.0e-6
    total_energy_MeV = energy_MeV + rest_MeV
    momentum_MeV_c = np.sqrt(np.maximum(total_energy_MeV**2 - rest_MeV**2, 0.0))
    beta = np.divide(
        momentum_MeV_c,
        total_energy_MeV,
        out=np.zeros_like(momentum_MeV_c),
        where=total_energy_MeV > 0.0,
    )
    beta_p = beta * momentum_MeV_c
    mass_thickness_g_cm2 = path * 100.0 * DRY_AIR_DENSITY_G_CM3_STP * density_ratio
    thickness_fraction = mass_thickness_g_cm2 / radiation_length_g_cm2
    theta0 = np.zeros(np.broadcast_shapes(energy_MeV.shape, path.shape), dtype=np.float64)
    x = np.broadcast_to(thickness_fraction, theta0.shape)
    bp = np.broadcast_to(beta_p, theta0.shape)
    positive = (x > 0.0) & (bp > 0.0)
    correction = np.zeros_like(theta0)
    correction[positive] = np.maximum(1.0 + 0.038 * np.log(x[positive]), 0.0)
    theta0[positive] = 13.6 / bp[positive] * np.sqrt(x[positive]) * correction[positive]
    return theta0


def reduced_bremsstrahlung_spectrum_bins(
    electron_energy_eV: float,
    photon_energy_min_eV: float,
    bin_count: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Return photon energy-bin mids and normalized Kramers-like weights."""

    if electron_energy_eV <= photon_energy_min_eV:
        return (
            np.asarray([max(REDUCED_PHOTON_ENERGY_EV, photon_energy_min_eV)]),
            np.asarray([1.0]),
        )
    if photon_energy_min_eV <= 0.0:
        raise ValueError("minimum photon energy must be positive")
    if bin_count < 1:
        raise ValueError("at least one photon spectrum bin is required")
    bin_count = max(int(bin_count), 1)
    photon_energy_max_eV = electron_energy_eV * (1.0 - 1.0e-12)
    edges = np.exp(
        np.linspace(
            math.log(photon_energy_min_eV),
            math.log(photon_energy_max_eV),
            bin_count + 1,
        )
    )
    weights = []
    for lower, upper in zip(edges[:-1], edges[1:]):
        number_integral = math.log(upper / lower) - (upper - lower) / electron_energy_eV
        weights.append(max(number_integral, 0.0))
    probabilities = np.asarray(weights, dtype=np.float64)
    total = float(np.sum(probabilities))
    if total <= 0.0:
        probabilities = np.full(bin_count, 1.0 / bin_count, dtype=np.float64)
    else:
        probabilities /= total
    mids = np.sqrt(edges[:-1] * edges[1:])
    return mids, probabilities


@dataclass(frozen=True)
class SeltzerBergerAirBremsTable:
    energy_MeV: np.ndarray
    kappa_by_energy: dict[float, np.ndarray]
    number_pdf_by_energy: dict[float, np.ndarray]

    @classmethod
    def from_csv(cls, path: Path) -> "SeltzerBergerAirBremsTable":
        groups: dict[float, list[tuple[float, float]]] = {}
        with path.open(newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            for row in reader:
                energy_MeV = float(row["electron_energy_MeV"])
                kappa = float(row["kappa"])
                number_pdf = float(row["normalized_number_pdf"])
                if (
                    math.isfinite(energy_MeV)
                    and math.isfinite(kappa)
                    and math.isfinite(number_pdf)
                    and energy_MeV > 0.0
                    and 0.0 < kappa <= 1.0
                    and number_pdf > 0.0
                ):
                    groups.setdefault(energy_MeV, []).append((kappa, number_pdf))
        if not groups:
            raise ValueError(f"No Seltzer-Berger rows found in {path}")

        kappa_by_energy: dict[float, np.ndarray] = {}
        number_pdf_by_energy: dict[float, np.ndarray] = {}
        for energy_MeV, values in groups.items():
            values.sort(key=lambda item: item[0])
            kappa_by_energy[energy_MeV] = np.asarray(
                [item[0] for item in values], dtype=np.float64
            )
            number_pdf_by_energy[energy_MeV] = np.asarray(
                [item[1] for item in values], dtype=np.float64
            )
        return cls(
            energy_MeV=np.asarray(sorted(groups), dtype=np.float64),
            kappa_by_energy=kappa_by_energy,
            number_pdf_by_energy=number_pdf_by_energy,
        )

    def nearest_energy_MeV(self, electron_energy_MeV: float) -> float:
        if electron_energy_MeV <= 0.0:
            raise ValueError("electron energy must be positive")
        log_delta = np.abs(np.log(self.energy_MeV) - math.log(electron_energy_MeV))
        return float(self.energy_MeV[int(np.argmin(log_delta))])

    @staticmethod
    def probability_mass(kappa: np.ndarray, number_pdf: np.ndarray) -> np.ndarray:
        if kappa.size == 1:
            return np.asarray([1.0], dtype=np.float64)
        mids = 0.5 * (kappa[:-1] + kappa[1:])
        lower_edge = max(0.0, kappa[0] - (mids[0] - kappa[0]))
        upper_edge = min(1.0, kappa[-1] + (kappa[-1] - mids[-1]))
        edges = np.concatenate(
            [np.asarray([lower_edge], dtype=np.float64), mids, np.asarray([upper_edge])]
        )
        widths = np.maximum(np.diff(edges), 0.0)
        return number_pdf * widths

    def spectrum_bins(
        self,
        electron_energy_eV: float,
        photon_energy_min_eV: float,
        bin_count: int,
    ) -> tuple[np.ndarray, np.ndarray]:
        if electron_energy_eV <= photon_energy_min_eV:
            return (
                np.asarray([max(REDUCED_PHOTON_ENERGY_EV, photon_energy_min_eV)]),
                np.asarray([1.0]),
            )
        if photon_energy_min_eV <= 0.0:
            raise ValueError("minimum photon energy must be positive")
        if bin_count < 1:
            raise ValueError("at least one photon spectrum bin is required")

        reference_energy_MeV = self.nearest_energy_MeV(electron_energy_eV * 1.0e-6)
        kappa = self.kappa_by_energy[reference_energy_MeV]
        number_pdf = self.number_pdf_by_energy[reference_energy_MeV]
        photon_energy_eV = kappa * electron_energy_eV
        mass = self.probability_mass(kappa, number_pdf)
        valid = (
            (photon_energy_eV >= photon_energy_min_eV)
            & (photon_energy_eV <= electron_energy_eV)
            & (mass > 0.0)
        )
        if not np.any(valid):
            return reduced_bremsstrahlung_spectrum_bins(
                electron_energy_eV,
                photon_energy_min_eV,
                bin_count,
            )

        energy = photon_energy_eV[valid]
        probabilities = mass[valid].astype(np.float64)
        probabilities /= float(np.sum(probabilities))
        bin_count = int(bin_count)
        if energy.size <= bin_count:
            return energy, probabilities

        energy_min = float(np.min(energy))
        energy_max = float(np.max(energy))
        if energy_max <= energy_min:
            return np.asarray([energy_min]), np.asarray([1.0])

        edges = np.exp(np.linspace(math.log(energy_min), math.log(energy_max), bin_count + 1))
        index = np.searchsorted(edges, energy, side="right") - 1
        index = np.clip(index, 0, bin_count - 1)
        binned_energy = []
        binned_probability = []
        for bin_index in range(bin_count):
            mask = index == bin_index
            if not np.any(mask):
                continue
            probability = float(np.sum(probabilities[mask]))
            if probability <= 0.0:
                continue
            binned_probability.append(probability)
            binned_energy.append(float(np.sum(energy[mask] * probabilities[mask]) / probability))
        if not binned_probability:
            return energy, probabilities
        binned_probability_array = np.asarray(binned_probability, dtype=np.float64)
        binned_probability_array /= float(np.sum(binned_probability_array))
        return np.asarray(binned_energy, dtype=np.float64), binned_probability_array


def reduced_bremsstrahlung_source_mu_z(
    electron_energy_eV: np.ndarray | float,
    photon_energy_eV: np.ndarray | float,
) -> np.ndarray:
    electron = np.asarray(electron_energy_eV, dtype=np.float64)
    photon = np.asarray(photon_energy_eV, dtype=np.float64)
    electron, photon = np.broadcast_arrays(electron, photon)
    result = np.ones(electron.shape, dtype=np.float64)
    valid = (electron > 0.0) & (photon > 0.0) & (photon <= electron)
    if np.any(valid):
        vectorized = np.vectorize(
            lambda e, p: bremsstrahlung_forward_mu_z_bridge(e * 1.0e-6, p * 1.0e-6),
            otypes=[np.float64],
        )
        result[valid] = vectorized(electron[valid], photon[valid])
    return result


def _positive_log_interp_array(
    values: np.ndarray,
    x_points: list[float],
    y_points: list[float],
) -> np.ndarray:
    xp = np.asarray(x_points, dtype=np.float64)
    yp = np.asarray(y_points, dtype=np.float64)
    if xp.size < 2 or xp.size != yp.size:
        raise ValueError("interpolation points are missing or mismatched")
    if np.any(xp <= 0.0) or np.any(yp <= 0.0):
        raise ValueError("log interpolation requires positive points")
    clipped = np.clip(values, xp[0], xp[-1])
    log_y = np.interp(np.log(clipped), np.log(xp), np.log(yp))
    return np.exp(log_y)


def radical_inverse(indices: np.ndarray, base: int) -> np.ndarray:
    """Vectorized radical-inverse sequence for low-discrepancy sampling."""

    n = np.asarray(indices, dtype=np.uint64).copy()
    out = np.zeros(n.shape, dtype=np.float64)
    factor = 1.0 / float(base)
    while np.any(n):
        out += (n % base).astype(np.float64) * factor
        n //= base
        factor /= float(base)
    return out


def standard_normal_quantile(probabilities: np.ndarray | float) -> np.ndarray:
    """Approximate the inverse CDF of a standard normal distribution."""

    p = np.asarray(probabilities, dtype=np.float64)
    if np.any((p <= 0.0) | (p >= 1.0)):
        raise ValueError("normal quantile probabilities must lie inside (0, 1)")

    a = np.asarray(
        [
            -3.969683028665376e01,
            2.209460984245205e02,
            -2.759285104469687e02,
            1.383577518672690e02,
            -3.066479806614716e01,
            2.506628277459239e00,
        ],
        dtype=np.float64,
    )
    b = np.asarray(
        [
            -5.447609879822406e01,
            1.615858368580409e02,
            -1.556989798598866e02,
            6.680131188771972e01,
            -1.328068155288572e01,
        ],
        dtype=np.float64,
    )
    c = np.asarray(
        [
            -7.784894002430293e-03,
            -3.223964580411365e-01,
            -2.400758277161838e00,
            -2.549732539343734e00,
            4.374664141464968e00,
            2.938163982698783e00,
        ],
        dtype=np.float64,
    )
    d = np.asarray(
        [
            7.784695709041462e-03,
            3.224671290700398e-01,
            2.445134137142996e00,
            3.754408661907416e00,
        ],
        dtype=np.float64,
    )

    out = np.empty_like(p, dtype=np.float64)
    low = 0.02425
    high = 1.0 - low

    lower = p < low
    upper = p > high
    central = ~(lower | upper)

    if np.any(lower):
        q = np.sqrt(-2.0 * np.log(p[lower]))
        out[lower] = (
            (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5])
            / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0)
        )
    if np.any(upper):
        q = np.sqrt(-2.0 * np.log(1.0 - p[upper]))
        out[upper] = -(
            (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5])
            / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0)
        )
    if np.any(central):
        q = p[central] - 0.5
        r = q * q
        out[central] = (
            (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5])
            * q
            / (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1.0)
        )
    return out


def estar_energy_after_path_eV(
    table: ESTARElectronAirTable,
    initial_energy_eV: np.ndarray,
    path_length_m: np.ndarray | float,
    density_ratio: float,
) -> np.ndarray:
    """Vectorized ESTAR CSDA range inversion for reduced macro-particles."""

    if density_ratio <= 0.0:
        raise ValueError("density ratio must be positive")
    initial_energy_eV = np.asarray(initial_energy_eV, dtype=np.float64)
    path = np.asarray(path_length_m, dtype=np.float64)
    path = np.broadcast_to(path, initial_energy_eV.shape)
    initial_energy_MeV = np.maximum(initial_energy_eV * 1.0e-6, 0.0)
    positive = initial_energy_MeV > 0.0
    final_energy_MeV = np.zeros_like(initial_energy_MeV)
    if not np.any(positive):
        return final_energy_MeV

    initial_range_g_cm2 = _positive_log_interp_array(
        initial_energy_MeV[positive],
        table.energy_MeV,
        table.csda_range_g_cm2,
    )
    spent_g_cm2 = (
        path[positive] * 100.0 * table.density_g_cm3 * density_ratio
    )
    remaining_g_cm2 = initial_range_g_cm2 - spent_g_cm2
    ranges = np.asarray(table.csda_range_g_cm2, dtype=np.float64)
    energies = np.asarray(table.energy_MeV, dtype=np.float64)
    remaining_energy = np.zeros_like(remaining_g_cm2)
    small = (remaining_g_cm2 > 0.0) & (remaining_g_cm2 <= ranges[0])
    mid = (remaining_g_cm2 > ranges[0]) & (remaining_g_cm2 < ranges[-1])
    high = remaining_g_cm2 >= ranges[-1]
    remaining_energy[small] = energies[0] * remaining_g_cm2[small] / ranges[0]
    if np.any(mid):
        remaining_energy[mid] = _positive_log_interp_array(
            remaining_g_cm2[mid],
            table.csda_range_g_cm2,
            table.energy_MeV,
        )
    remaining_energy[high] = energies[-1]
    final_energy_MeV[positive] = remaining_energy
    return final_energy_MeV * 1.0e6


@dataclass(frozen=True)
class ReducedConfig:
    independent_species_rng: bool = True
    eta: float = 0.25
    domain_radius_m: float = 1_200.0
    domain_height_m: float = 3_000.0
    acceleration_length_m: float = 400.0
    seed_radius_m: float = 42.0
    seed_energy_eV: float = 1.0e6
    final_time_s: float = 1.67e-6
    dt_s: float = 2.5e-9
    collision_substeps: int = 1
    dr_m: float = 5.0
    dz_m: float = 5.0
    max_active_electron_mps: int = 10_000
    max_active_photon_mps: int = 10_000
    max_active_positron_mps: int = 10_000
    max_seed_macro_particles: int = 10_000
    seed_sampling_mode: str = "random"
    seed_schedule_manifest: str = ""
    transport_sampling_mode: str = "random"
    particle_escape_mode: str = "absorb"
    tau_rrea_s: float = 5.16e-7
    attachment_time_s: float = 0.5e-6
    ionization_mean_free_path_m: float = 2.0e-3
    low_energy_cutoff_eV: float = LOW_ENERGY_REFERENCE_CUTOFF_EV
    n_sat_m3: float = 1.0e15
    n_visible_m3: float = 1.0e14
    electron_mobility_m2_per_vs: float = 0.0
    rrea_threshold_kv_per_m_at_stp: float = 276.0
    growth_rate_scale: float = 4.5
    ionization_source_scale: float = 0.02
    photon_yield_per_growth_electron: float = 1.1
    photon_yield_per_path_length_m: float = 1.5e-4
    photon_yield_density_feedback_coefficient: float = 0.0
    photon_yield_density_feedback_scale_m3: float = 1.0e15
    photon_yield_density_feedback_power: float = 1.0
    low_energy_source_smoothing_m: float = 0.0
    electron_energy_loss_model: str = "none"
    estar_air_csv: str = str(DEFAULT_ESTAR_AIR_CSV)
    photon_source_spectrum_model: str = "monoenergetic"
    seltzer_berger_mixture_csv: str = str(DEFAULT_SELTZER_BERGER_AIR_CSV)
    photon_source_angular_model: str = "forward"
    photon_spectrum_bin_count: int = 8
    photon_spectrum_min_energy_eV: float = 1_000.0
    photon_attenuation_length_m: float = 2_000.0
    photon_attenuation_model: str = "fixed"
    xcom_air_csv: str = str(DEFAULT_XCOM_AIR_CSV)
    photon_interaction_angular_bins: int = 80
    radial_diffusion_sqrt_m: float = 2.8
    enable_electron_multiple_scattering: bool = False
    electron_scattering_radiation_length_g_cm2: float = DRY_AIR_RADIATION_LENGTH_G_CM2
    output_interval_steps: int = 10
    random_seed: int = 24608922
    merge_dr_m: float = 10.0
    merge_dz_m: float = 10.0
    merge_strategy: str = "cell_moment"
    particle_grid_coupling: str = "nearest"
    split_weight_factor: float = 0.0
    density_floor_for_relaxation_m3: float = 1.0
    density_ceiling_for_relaxation_m3: float = 1.0e18
    column_conductivity_fraction: float = 0.5
    conductivity_density_multiplier: float = 90.0
    snapshot_rate_per_s: float = 0.0
    snapshot_count: int = 0
    snapshot_candidate_interval_steps: int = 5
    snapshot_r_max_m: float = 450.0
    snapshot_z_max_m: float = 650.0

    @property
    def e0_v_per_m(self) -> float:
        return field_for_eta_v_per_m(self.eta)

    @property
    def threshold_fraction(self) -> float:
        threshold_v_per_m = self.rrea_threshold_kv_per_m_at_stp * 1_000.0 * self.eta
        return threshold_v_per_m / self.e0_v_per_m

    @property
    def nu_att_s(self) -> float:
        return 1.0 / self.attachment_time_s

    @property
    def mobility(self) -> float:
        if self.electron_mobility_m2_per_vs > 0.0:
            return self.electron_mobility_m2_per_vs
        return calibrate_mobility(self.n_sat_m3, self.tau_rrea_s)

    @property
    def low_energy_source_cutoff_fraction(self) -> float:
        """Reduced-model fraction of ionization secondaries below the cutoff."""

        cutoff = max(float(self.low_energy_cutoff_eV), IONIZATION_POTENTIAL_EV)
        if cutoff <= IONIZATION_POTENTIAL_EV:
            return 0.0
        denominator = math.log(LOW_ENERGY_REFERENCE_CUTOFF_EV / IONIZATION_POTENTIAL_EV)
        fraction = math.log(cutoff / IONIZATION_POTENTIAL_EV) / denominator
        return min(max(fraction, 0.0), 3.0)


@dataclass
class MacroParticles:
    r: np.ndarray
    z: np.ndarray
    w: np.ndarray
    energy_eV: np.ndarray | None = None
    mu_z: np.ndarray | None = None
    age_s: np.ndarray | None = None
    generation: np.ndarray | None = None
    species_id: np.ndarray | None = None

    def __post_init__(self) -> None:
        self.r = np.asarray(self.r, dtype=np.float64)
        self.z = np.asarray(self.z, dtype=np.float64)
        self.w = np.asarray(self.w, dtype=np.float64)
        n = self.w.size
        self.energy_eV = self._metadata_or_default(self.energy_eV, n, 0.0, np.float64)
        self.mu_z = self._metadata_or_default(self.mu_z, n, 1.0, np.float64)
        self.age_s = self._metadata_or_default(self.age_s, n, 0.0, np.float64)
        self.generation = self._metadata_or_default(self.generation, n, 0, np.int64)
        self.species_id = self._metadata_or_default(self.species_id, n, 0, np.int64)

    @staticmethod
    def _metadata_or_default(
        values: np.ndarray | None,
        size: int,
        default: float | int,
        dtype: np.dtype,
    ) -> np.ndarray:
        if values is None:
            return np.full(size, default, dtype=dtype)
        array = np.asarray(values, dtype=dtype)
        if array.ndim == 0:
            return np.full(size, array.item(), dtype=dtype)
        if array.size != size:
            raise ValueError(
                f"Macro-particle metadata length {array.size} does not match weight length {size}"
            )
        return array

    @classmethod
    def empty(cls, *, species_id: int = 0) -> "MacroParticles":
        return cls(
            r=np.empty(0, dtype=np.float64),
            z=np.empty(0, dtype=np.float64),
            w=np.empty(0, dtype=np.float64),
            species_id=np.empty(0, dtype=np.int64) + species_id,
        )

    @property
    def count(self) -> int:
        return int(self.w.size)

    @property
    def weighted_count(self) -> float:
        return float(np.sum(self.w)) if self.w.size else 0.0

    def energy_mask_ge(self, threshold_eV: float) -> np.ndarray:
        if self.w.size == 0:
            return np.empty(0, dtype=bool)
        return self.energy_eV >= threshold_eV

    def weighted_count_ge_energy(self, threshold_eV: float) -> float:
        mask = self.energy_mask_ge(threshold_eV)
        return float(np.sum(self.w[mask])) if mask.size else 0.0

    def count_ge_energy(self, threshold_eV: float) -> int:
        mask = self.energy_mask_ge(threshold_eV)
        return int(np.count_nonzero(mask)) if mask.size else 0

    def append(
        self,
        r: np.ndarray,
        z: np.ndarray,
        w: np.ndarray,
        *,
        energy_eV: np.ndarray | float | None = None,
        mu_z: np.ndarray | float | None = None,
        age_s: np.ndarray | float | None = None,
        generation: np.ndarray | int | None = None,
        species_id: np.ndarray | int | None = None,
    ) -> None:
        w_array = np.asarray(w, dtype=np.float64)
        if w_array.size == 0:
            return
        n = w_array.size
        species_default = int(self.species_id[0]) if self.species_id.size else 0
        self.r = np.concatenate([self.r, np.asarray(r, dtype=np.float64)])
        self.z = np.concatenate([self.z, np.asarray(z, dtype=np.float64)])
        self.w = np.concatenate([self.w, w_array])
        self.energy_eV = np.concatenate(
            [self.energy_eV, self._metadata_or_default(energy_eV, n, 0.0, np.float64)]
        )
        self.mu_z = np.concatenate(
            [self.mu_z, self._metadata_or_default(mu_z, n, 1.0, np.float64)]
        )
        self.age_s = np.concatenate(
            [self.age_s, self._metadata_or_default(age_s, n, 0.0, np.float64)]
        )
        self.generation = np.concatenate(
            [self.generation, self._metadata_or_default(generation, n, 0, np.int64)]
        )
        self.species_id = np.concatenate(
            [
                self.species_id,
                self._metadata_or_default(species_id, n, species_default, np.int64),
            ]
        )

    def filter_in_place(self, mask: np.ndarray) -> None:
        self.r = self.r[mask]
        self.z = self.z[mask]
        self.w = self.w[mask]
        self.energy_eV = self.energy_eV[mask]
        self.mu_z = self.mu_z[mask]
        self.age_s = self.age_s[mask]
        self.generation = self.generation[mask]
        self.species_id = self.species_id[mask]


@dataclass
class ScheduledSeedSource:
    """Fixed weighted seed macro-particle source loaded from a case CSV."""

    case_id: str
    manifest_path: Path
    schedule_path: Path
    injection_rate_per_s: float
    final_time_s: float
    expected_physical_electrons: float
    time_s: np.ndarray
    r_m: np.ndarray
    z_m: np.ndarray
    weight: np.ndarray
    energy_eV: np.ndarray
    mu_z: np.ndarray
    cursor: int = 0
    emitted_physical_electrons: float = 0.0

    @classmethod
    def from_manifest(
        cls,
        manifest_path: Path,
        injection_rate_per_s: float,
        *,
        expected_final_time_s: float,
        expected_seed_energy_eV: float,
    ) -> "ScheduledSeedSource":
        manifest_path = manifest_path.resolve()
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        cases = list(manifest.get("cases", []))
        matching = [
            case
            for case in cases
            if math.isclose(
                float(case["injection_rate_per_s"]),
                injection_rate_per_s,
                rel_tol=1.0e-12,
                abs_tol=0.0,
            )
        ]
        if not matching:
            raise ValueError(
                f"No seed schedule for injection rate {injection_rate_per_s:.6g} "
                f"in {manifest_path}"
            )
        if len(matching) > 1:
            raise ValueError(
                f"Seed manifest {manifest_path} has multiple schedules for "
                f"{injection_rate_per_s:.6g} s^-1"
            )
        case = matching[0]
        schedule_path = cls._resolve_schedule_path(
            str(case["schedule_path"]), manifest_path.parent
        )
        final_time_s = float(case["final_time_s"])
        seed_energy_eV = float(case["seed_energy_eV"])
        if not math.isclose(final_time_s, expected_final_time_s, rel_tol=1.0e-12):
            raise ValueError(
                f"Seed schedule final_time_s={final_time_s:.17g} does not match "
                f"config final_time_s={expected_final_time_s:.17g}"
            )
        if not math.isclose(seed_energy_eV, expected_seed_energy_eV, rel_tol=1.0e-12):
            raise ValueError(
                f"Seed schedule energy={seed_energy_eV:.17g} eV does not match "
                f"config seed_energy_eV={expected_seed_energy_eV:.17g}"
            )
        time_s: list[float] = []
        r_m: list[float] = []
        z_m: list[float] = []
        weight: list[float] = []
        energy_eV: list[float] = []
        mu_z: list[float] = []
        expected_rows = int(case["seed_macro_particles"])
        expected_weight = float(case["seed_macro_particle_weight"])
        case_id = str(case["case_id"])
        previous_time = -math.inf

        with schedule_path.open("r", newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            for row_index, row in enumerate(reader):
                row_case_id = str(row.get("case_id", ""))
                if row_case_id != case_id:
                    raise ValueError(
                        f"Seed schedule case_id mismatch at row {row_index}: "
                        f"{row_case_id!r} != {case_id!r}"
                    )
                t = float(row["time_s"])
                if t < previous_time:
                    raise ValueError(f"Seed schedule time is not monotonic at row {row_index}")
                previous_time = t
                if t < 0.0 or t > final_time_s:
                    raise ValueError(f"Seed schedule time is outside [0,t_end] at row {row_index}")
                w = float(row["weight_real_electrons"])
                represented = float(row.get("represented_real_electrons", w))
                if not math.isclose(w, expected_weight, rel_tol=1.0e-12):
                    raise ValueError(f"Seed weight mismatch at row {row_index}")
                if not math.isclose(represented, w, rel_tol=1.0e-12):
                    raise ValueError(f"Represented count mismatch at row {row_index}")
                e = float(row["kinetic_energy_eV"])
                if not math.isclose(e, seed_energy_eV, rel_tol=1.0e-12):
                    raise ValueError(f"Seed energy mismatch at row {row_index}")
                species_id = int(row.get("species_id", ELECTRON_SPECIES_ID))
                generation_id = int(row.get("generation_id", 0))
                if species_id != ELECTRON_SPECIES_ID or generation_id != 0:
                    raise ValueError(f"Seed species/generation mismatch at row {row_index}")
                time_s.append(t)
                r_m.append(float(row["r_m"]))
                z_m.append(float(row["z_m"]))
                weight.append(w)
                energy_eV.append(e)
                mu_z.append(1.0 if "uz" not in row else float(row["uz"]))

        if len(time_s) != expected_rows:
            raise ValueError(
                f"Seed schedule row count {len(time_s)} does not match expected {expected_rows}"
            )
        total_weight = float(np.sum(np.asarray(weight, dtype=np.float64)))
        expected_physical = float(case["expected_physical_electrons"])
        if not math.isclose(total_weight, expected_physical, rel_tol=2.0e-12):
            raise ValueError(
                f"Seed schedule total weight {total_weight:.17g} does not match "
                f"expected {expected_physical:.17g}"
            )

        return cls(
            case_id=case_id,
            manifest_path=manifest_path,
            schedule_path=schedule_path,
            injection_rate_per_s=float(case["injection_rate_per_s"]),
            final_time_s=final_time_s,
            expected_physical_electrons=expected_physical,
            time_s=np.asarray(time_s, dtype=np.float64),
            r_m=np.asarray(r_m, dtype=np.float64),
            z_m=np.asarray(z_m, dtype=np.float64),
            weight=np.asarray(weight, dtype=np.float64),
            energy_eV=np.asarray(energy_eV, dtype=np.float64),
            mu_z=np.asarray(mu_z, dtype=np.float64),
        )

    @staticmethod
    def _resolve_schedule_path(path_text: str, manifest_dir: Path) -> Path:
        path = Path(path_text)
        if path.is_absolute():
            return path
        candidates = [Path.cwd() / path, manifest_dir / path, manifest_dir.parent / path]
        for candidate in candidates:
            if candidate.exists():
                return candidate.resolve()
        return candidates[0].resolve()

    @property
    def row_count(self) -> int:
        return int(self.time_s.size)

    @property
    def seed_weight(self) -> float:
        return float(self.weight[0]) if self.weight.size else 0.0

    @property
    def remaining_count(self) -> int:
        return self.row_count - self.cursor

    def take_until(self, end_time_s: float, *, drain: bool = False) -> dict[str, np.ndarray]:
        if drain:
            stop = self.row_count
        else:
            stop = int(np.searchsorted(self.time_s, end_time_s, side="right"))
        stop = max(min(stop, self.row_count), self.cursor)
        start = self.cursor
        self.cursor = stop
        emitted_weight = float(np.sum(self.weight[start:stop]))
        self.emitted_physical_electrons += emitted_weight
        return {
            "r": self.r_m[start:stop],
            "z": self.z_m[start:stop],
            "w": self.weight[start:stop],
            "energy_eV": self.energy_eV[start:stop],
            "mu_z": self.mu_z[start:stop],
        }


class ReducedRZSimulation:
    def __init__(self, config: ReducedConfig, injection_rate_per_s: float) -> None:
        if config.seed_sampling_mode not in SEED_SAMPLING_MODES:
            allowed = ", ".join(sorted(SEED_SAMPLING_MODES))
            raise ValueError(
                f"Unsupported seed_sampling_mode={config.seed_sampling_mode!r}; "
                f"expected one of: {allowed}"
            )
        if config.transport_sampling_mode not in TRANSPORT_SAMPLING_MODES:
            allowed = ", ".join(sorted(TRANSPORT_SAMPLING_MODES))
            raise ValueError(
                f"Unsupported transport_sampling_mode={config.transport_sampling_mode!r}; "
                f"expected one of: {allowed}"
            )
        if config.merge_strategy not in MERGE_STRATEGIES:
            allowed = ", ".join(sorted(MERGE_STRATEGIES))
            raise ValueError(
                f"Unsupported merge_strategy={config.merge_strategy!r}; "
                f"expected one of: {allowed}"
            )
        if config.particle_grid_coupling not in PARTICLE_GRID_COUPLING_MODES:
            allowed = ", ".join(sorted(PARTICLE_GRID_COUPLING_MODES))
            raise ValueError(
                f"Unsupported particle_grid_coupling={config.particle_grid_coupling!r}; "
                f"expected one of: {allowed}"
            )
        if config.particle_escape_mode not in PARTICLE_ESCAPE_MODES:
            allowed = ", ".join(sorted(PARTICLE_ESCAPE_MODES))
            raise ValueError(
                f"Unsupported particle_escape_mode={config.particle_escape_mode!r}; "
                f"expected one of: {allowed}"
            )
        if config.photon_attenuation_model not in PHOTON_ATTENUATION_MODELS:
            allowed = ", ".join(sorted(PHOTON_ATTENUATION_MODELS))
            raise ValueError(
                f"Unsupported photon_attenuation_model={config.photon_attenuation_model!r}; "
                f"expected one of: {allowed}"
            )
        if config.photon_source_spectrum_model not in PHOTON_SOURCE_SPECTRUM_MODELS:
            allowed = ", ".join(sorted(PHOTON_SOURCE_SPECTRUM_MODELS))
            raise ValueError(
                f"Unsupported photon_source_spectrum_model={config.photon_source_spectrum_model!r}; "
                f"expected one of: {allowed}"
            )
        if config.photon_source_angular_model not in PHOTON_SOURCE_ANGULAR_MODELS:
            allowed = ", ".join(sorted(PHOTON_SOURCE_ANGULAR_MODELS))
            raise ValueError(
                f"Unsupported photon_source_angular_model={config.photon_source_angular_model!r}; "
                f"expected one of: {allowed}"
            )
        if config.electron_energy_loss_model not in ELECTRON_ENERGY_LOSS_MODELS:
            allowed = ", ".join(sorted(ELECTRON_ENERGY_LOSS_MODELS))
            raise ValueError(
                f"Unsupported electron_energy_loss_model={config.electron_energy_loss_model!r}; "
                f"expected one of: {allowed}"
            )
        if config.photon_yield_density_feedback_coefficient < 0.0:
            raise ValueError("photon_yield_density_feedback_coefficient must be >= 0")
        if config.photon_yield_density_feedback_scale_m3 <= 0.0:
            raise ValueError("photon_yield_density_feedback_scale_m3 must be > 0")
        if config.photon_yield_density_feedback_power <= 0.0:
            raise ValueError("photon_yield_density_feedback_power must be > 0")
        if config.low_energy_source_smoothing_m < 0.0:
            raise ValueError("low_energy_source_smoothing_m must be >= 0")
        self.cfg = config
        self.rate = injection_rate_per_s
        base_seed = config.random_seed + int(round(math.log10(injection_rate_per_s)))
        self.seed_rng = np.random.default_rng(base_seed + 10_000)
        self.electron_rng = np.random.default_rng(base_seed + 20_000)
        self.photon_rng = np.random.default_rng(base_seed + 30_000)
        self.nr = int(round(config.domain_radius_m / config.dr_m))
        self.nz = int(round(config.domain_height_m / config.dz_m))
        self.r_edges = np.linspace(0.0, config.domain_radius_m, self.nr + 1)
        self.z_edges = np.linspace(0.0, config.domain_height_m, self.nz + 1)
        self.r_centers = 0.5 * (self.r_edges[:-1] + self.r_edges[1:])
        self.z_centers = 0.5 * (self.z_edges[:-1] + self.z_edges[1:])
        shell_area = math.pi * (self.r_edges[1:] ** 2 - self.r_edges[:-1] ** 2)
        self.cell_volume = shell_area[:, None] * config.dz_m
        self.low_density = np.zeros((self.nr, self.nz), dtype=np.float64)
        self.positive_ion_density = np.zeros((self.nr, self.nz), dtype=np.float64)
        self.negative_ion_density = np.zeros((self.nr, self.nz), dtype=np.float64)
        self.field_fraction = np.zeros((self.nr, self.nz), dtype=np.float64)
        accel = self.z_centers <= config.acceleration_length_m
        self.field_fraction[:, accel] = 1.0
        self.electrons = MacroParticles.empty(species_id=ELECTRON_SPECIES_ID)
        self.photons = MacroParticles.empty(species_id=PHOTON_SPECIES_ID)
        self.positrons = MacroParticles.empty(species_id=POSITRON_SPECIES_ID)
        self.xcom_photon_table: XCOMPhotonAirTable | None = None
        if config.photon_attenuation_model in {"xcom", "xcom_events"}:
            self.xcom_photon_table = XCOMPhotonAirTable.from_csv(
                Path(config.xcom_air_csv),
                density_g_cm3=DRY_AIR_DENSITY_G_CM3_STP,
            )
        self.compton_mean_scattered_energy_cache: dict[float, float] = {}
        self.estar_electron_table: ESTARElectronAirTable | None = None
        if config.electron_energy_loss_model == "estar":
            self.estar_electron_table = ESTARElectronAirTable.from_csv(
                Path(config.estar_air_csv),
                density_g_cm3=DRY_AIR_DENSITY_G_CM3_STP,
            )
        self.seltzer_berger_brems_table: SeltzerBergerAirBremsTable | None = None
        if config.photon_source_spectrum_model == "seltzer_berger":
            self.seltzer_berger_brems_table = SeltzerBergerAirBremsTable.from_csv(
                Path(config.seltzer_berger_mixture_csv)
            )
        self.seed_schedule_source: ScheduledSeedSource | None = None
        if config.seed_schedule_manifest:
            self.seed_schedule_source = ScheduledSeedSource.from_manifest(
                Path(config.seed_schedule_manifest),
                injection_rate_per_s,
                expected_final_time_s=config.final_time_s,
                expected_seed_energy_eV=config.seed_energy_eV,
            )
            self.seed_weight = self.seed_schedule_source.seed_weight
            self.seed_source_mode = "schedule"
        else:
            self.seed_weight = (
                injection_rate_per_s
                * config.final_time_s
                / config.max_seed_macro_particles
            )
            self.seed_source_mode = "procedural"
        self.seed_sequence_index = 0
        self.transport_sequence_index = 0
        self.injection_time_s = 0.0
        self.injection_residual = 0.0
        self.injected_physical = 0.0
        self.created_high_energy_physical = 0.0
        self.created_photon_physical = 0.0
        self.absorbed_photon_physical = 0.0
        self.absorbed_photon_fixed_physical = 0.0
        self.absorbed_photon_compton_physical = 0.0
        self.absorbed_photon_photoelectric_physical = 0.0
        self.absorbed_photon_pair_physical = 0.0
        self.created_compton_recoil_electron_physical = 0.0
        self.created_photoelectron_physical = 0.0
        self.created_pair_electron_physical = 0.0
        self.created_pair_positron_physical = 0.0
        self.created_compton_scattered_photon_physical = 0.0
        self.low_energy_source_physical = 0.0
        self.low_energy_source_physical_since_diagnostic = 0.0
        self.runaway_path_length_weighted_acceleration_m = 0.0
        self.runaway_path_length_weighted_acceleration_since_diagnostic_m = 0.0
        self.weighted_electrons_crossed_acceleration_end = 0.0
        self.macro_electrons_crossed_acceleration_end = 0
        self.weighted_electrons_crossed_acceleration_end_since_diagnostic = 0.0
        self.macro_electrons_crossed_acceleration_end_since_diagnostic = 0
        self.split_electron_macro_particles_added = 0
        self.split_photon_macro_particles_added = 0
        self.rows: list[dict[str, Any]] = []
        self.profile_rows: list[dict[str, Any]] = []
        self.field_rows: list[dict[str, Any]] = []
        self.snapshot_candidates: list[dict[str, Any]] = []
        self.snapshots: list[dict[str, Any]] = []
        self._cell_volume_grid: np.ndarray | None = None
        self.record_snapshots = (
            config.snapshot_count > 0
            and config.snapshot_rate_per_s > 0.0
            and math.isclose(
                injection_rate_per_s,
                config.snapshot_rate_per_s,
                rel_tol=1.0e-12,
                abs_tol=0.0,
            )
        )

    @staticmethod
    def reflect_to_interval(values: np.ndarray, upper: float) -> np.ndarray:
        if upper <= 0.0:
            return np.zeros_like(values)
        period = 2.0 * upper
        wrapped = np.mod(np.abs(values), period)
        return np.where(wrapped <= upper, wrapped, period - wrapped)

    def apply_escape_mode(self, particles: MacroParticles) -> np.ndarray:
        cfg = self.cfg
        mode = cfg.particle_escape_mode
        if mode in {"radial_reflect", "radial_reflect_top_clamp"}:
            particles.r = self.reflect_to_interval(particles.r, cfg.domain_radius_m)
        if mode in {"top_clamp", "radial_reflect_top_clamp"}:
            particles.z = np.clip(particles.z, 0.0, cfg.domain_height_m)
        return (
            (particles.z >= 0.0)
            & (particles.z <= cfg.domain_height_m)
            & (particles.r <= cfg.domain_radius_m)
            & (particles.w > 0.0)
        )

    def sample_seed_hemisphere(self, count: int, weight: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        cfg = self.cfg
        if cfg.seed_sampling_mode == "stratified":
            indices = np.arange(
                self.seed_sequence_index + 1,
                self.seed_sequence_index + count + 1,
                dtype=np.uint64,
            )
            self.seed_sequence_index += count
            u_rho = radical_inverse(indices, 2)
            u_mu = radical_inverse(indices, 3)
            # Keep samples away from exact cell/domain boundaries.
            eps = np.finfo(np.float64).eps
            u_rho = np.clip(u_rho, eps, 1.0 - eps)
            mu = np.clip(u_mu, eps, 1.0 - eps)
        else:
            rho_random = self.seed_rng.random(count)
            u_rho = np.clip(rho_random, np.finfo(np.float64).eps, 1.0)
            mu = self.seed_rng.random(count)
        rho = cfg.seed_radius_m * u_rho ** (1.0 / 3.0)
        r = rho * np.sqrt(np.maximum(1.0 - mu * mu, 0.0))
        z = rho * mu
        w = np.full(count, weight, dtype=np.float64)
        return r, z, w

    def transport_indices(self, count: int) -> np.ndarray:
        indices = np.arange(
            self.transport_sequence_index + 1,
            self.transport_sequence_index + count + 1,
            dtype=np.uint64,
        )
        self.transport_sequence_index += count
        return indices

    def transport_normal(
        self,
        rng: np.random.Generator,
        scale: np.ndarray | float,
        count: int,
        *,
        base: int,
    ) -> np.ndarray:
        if count <= 0:
            return np.empty(0, dtype=np.float64)
        if self.cfg.transport_sampling_mode == "stratified":
            indices = self.transport_indices(count)
            eps = np.finfo(np.float64).eps
            p = np.clip(radical_inverse(indices, base), eps, 1.0 - eps)
            return standard_normal_quantile(p) * np.asarray(scale, dtype=np.float64)
        return rng.normal(0.0, scale, count)

    def transport_signs(
        self,
        rng: np.random.Generator,
        count: int,
        *,
        base: int,
    ) -> np.ndarray:
        if count <= 0:
            return np.empty(0, dtype=np.float64)
        if self.cfg.transport_sampling_mode == "stratified":
            indices = self.transport_indices(count)
            return np.where(radical_inverse(indices, base) < 0.5, -1.0, 1.0)
        return rng.choice(np.asarray([-1.0, 1.0]), count)

    def inject(self, dt: float, final_step: bool) -> None:
        if self.seed_schedule_source is not None:
            drain = final_step
            end_time_s = min(self.injection_time_s + max(dt, 0.0), self.cfg.final_time_s)
            batch = self.seed_schedule_source.take_until(end_time_s, drain=drain)
            if batch["w"].size:
                self.electrons.append(
                    batch["r"],
                    batch["z"],
                    batch["w"],
                    energy_eV=batch["energy_eV"],
                    mu_z=batch["mu_z"],
                    generation=0,
                    species_id=ELECTRON_SPECIES_ID,
                )
                self.injected_physical += float(np.sum(batch["w"]))
            self.injection_time_s = self.cfg.final_time_s if drain else end_time_s
            return

        self.injection_residual += self.rate * dt
        self.injection_time_s = min(
            self.injection_time_s + max(dt, 0.0), self.cfg.final_time_s
        )
        emit = int(self.injection_residual // self.seed_weight)
        if emit:
            r, z, w = self.sample_seed_hemisphere(emit, self.seed_weight)
            self.electrons.append(
                r,
                z,
                w,
                energy_eV=self.cfg.seed_energy_eV,
                mu_z=1.0,
                generation=0,
                species_id=ELECTRON_SPECIES_ID,
            )
            emitted_weight = emit * self.seed_weight
            self.injected_physical += emitted_weight
            self.injection_residual -= emitted_weight
        if final_step and self.injection_residual > 0.0:
            r, z, w = self.sample_seed_hemisphere(1, self.injection_residual)
            self.electrons.append(
                r,
                z,
                w,
                energy_eV=self.cfg.seed_energy_eV,
                mu_z=1.0,
                generation=0,
                species_id=ELECTRON_SPECIES_ID,
            )
            self.injected_physical += self.injection_residual
            self.injection_residual = 0.0

    def particle_indices(self, particles: MacroParticles) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        cfg = self.cfg
        if particles.count == 0:
            empty = np.empty(0, dtype=np.int64)
            return empty, empty, np.zeros(0, dtype=bool)
        ir = np.floor(particles.r / cfg.dr_m).astype(np.int64)
        iz = np.floor(particles.z / cfg.dz_m).astype(np.int64)
        valid = (
            (ir >= 0)
            & (ir < self.nr)
            & (iz >= 0)
            & (iz < self.nz)
            & np.isfinite(particles.w)
            & (particles.w > 0.0)
        )
        return ir, iz, valid

    def linear_grid_weights(
        self,
        r: np.ndarray,
        z: np.ndarray,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        cfg = self.cfg
        r = np.asarray(r, dtype=np.float64)
        z = np.asarray(z, dtype=np.float64)
        valid = (
            (r >= 0.0)
            & (r <= cfg.domain_radius_m)
            & (z >= 0.0)
            & (z <= cfg.domain_height_m)
        )
        if r.size == 0:
            empty_i = np.empty(0, dtype=np.int64)
            empty_f = np.empty(0, dtype=np.float64)
            return empty_i, empty_i, empty_f, valid

        r_coord = r / cfg.dr_m - 0.5
        z_coord = z / cfg.dz_m - 0.5
        ir0 = np.floor(r_coord).astype(np.int64)
        iz0 = np.floor(z_coord).astype(np.int64)
        fr = np.clip(r_coord - ir0, 0.0, 1.0)
        fz = np.clip(z_coord - iz0, 0.0, 1.0)
        candidates = [
            (ir0, iz0, (1.0 - fr) * (1.0 - fz)),
            (ir0 + 1, iz0, fr * (1.0 - fz)),
            (ir0, iz0 + 1, (1.0 - fr) * fz),
            (ir0 + 1, iz0 + 1, fr * fz),
        ]

        idx_parts: list[np.ndarray] = []
        weight_parts: list[np.ndarray] = []
        for ir_c, iz_c, weight_c in candidates:
            inside = (
                valid
                & (ir_c >= 0)
                & (ir_c < self.nr)
                & (iz_c >= 0)
                & (iz_c < self.nz)
                & (weight_c > 0.0)
            )
            if not np.any(inside):
                continue
            idx_parts.append((ir_c[inside] * self.nz + iz_c[inside]).astype(np.int64))
            weight_parts.append(weight_c[inside].astype(np.float64))

        if not idx_parts:
            empty_i = np.empty(0, dtype=np.int64)
            empty_f = np.empty(0, dtype=np.float64)
            return empty_i, empty_i, empty_f, valid
        repeated_particle_indices = np.concatenate(
            [np.flatnonzero(
                valid
                & (ir_c >= 0)
                & (ir_c < self.nr)
                & (iz_c >= 0)
                & (iz_c < self.nz)
                & (weight_c > 0.0)
            ) for ir_c, iz_c, weight_c in candidates if np.any(
                valid
                & (ir_c >= 0)
                & (ir_c < self.nr)
                & (iz_c >= 0)
                & (iz_c < self.nz)
                & (weight_c > 0.0)
            )]
        )
        flat_indices = np.concatenate(idx_parts)
        weights = np.concatenate(weight_parts)

        norm = np.bincount(
            repeated_particle_indices,
            weights=weights,
            minlength=r.size,
        )
        nonzero = norm[repeated_particle_indices] > 0.0
        return (
            repeated_particle_indices[nonzero],
            flat_indices[nonzero],
            weights[nonzero] / norm[repeated_particle_indices[nonzero]],
            valid,
        )

    def interpolate_grid(self, grid: np.ndarray, r: np.ndarray, z: np.ndarray) -> np.ndarray:
        if self.cfg.particle_grid_coupling == "nearest":
            ir = np.floor(np.asarray(r, dtype=np.float64) / self.cfg.dr_m).astype(np.int64)
            iz = np.floor(np.asarray(z, dtype=np.float64) / self.cfg.dz_m).astype(np.int64)
            out = np.zeros(np.asarray(r).shape, dtype=np.float64)
            valid = (ir >= 0) & (ir < self.nr) & (iz >= 0) & (iz < self.nz)
            out[valid] = grid[ir[valid], iz[valid]]
            return out

        particle_indices, flat_indices, weights, valid = self.linear_grid_weights(r, z)
        out = np.zeros(np.asarray(r).shape, dtype=np.float64)
        if flat_indices.size:
            values = grid.ravel()[flat_indices] * weights
            np.add.at(out, particle_indices, values)
        out[~valid] = 0.0
        return out

    @staticmethod
    def box_sum_2d(values: np.ndarray, half_r: int, half_z: int) -> np.ndarray:
        if half_r <= 0 and half_z <= 0:
            return values.copy()
        half_r = max(half_r, 0)
        half_z = max(half_z, 0)
        padded = np.pad(
            values,
            ((half_r, half_r), (half_z, half_z)),
            mode="constant",
        )
        integral = np.pad(padded, ((1, 0), (1, 0)), mode="constant")
        integral = np.cumsum(np.cumsum(integral, axis=0), axis=1)
        rows = values.shape[0]
        cols = values.shape[1]
        r1 = 2 * half_r + 1
        z1 = 2 * half_z + 1
        return (
            integral[r1 : r1 + rows, z1 : z1 + cols]
            - integral[:rows, z1 : z1 + cols]
            - integral[r1 : r1 + rows, :cols]
            + integral[:rows, :cols]
        )

    def smoothed_source_density(self, source: np.ndarray) -> np.ndarray:
        cfg = self.cfg
        half_r = int(math.floor(cfg.low_energy_source_smoothing_m / cfg.dr_m + 1.0e-12))
        half_z = int(math.floor(cfg.low_energy_source_smoothing_m / cfg.dz_m + 1.0e-12))
        if half_r <= 0 and half_z <= 0:
            return source / self.cell_volume
        if self._cell_volume_grid is None:
            self._cell_volume_grid = np.broadcast_to(
                self.cell_volume, self.low_density.shape
            ).copy()
        window_volume = self.box_sum_2d(self._cell_volume_grid, half_r, half_z)
        source_per_window_volume = np.divide(
            source,
            window_volume,
            out=np.zeros_like(source),
            where=window_volume > 0.0,
        )
        return self.box_sum_2d(source_per_window_volume, half_r, half_z)

    def deposit_low_energy_source(self, dt: float) -> None:
        if self.electrons.count == 0:
            return
        cfg = self.cfg
        ir, iz, valid = self.particle_indices(self.electrons)
        if cfg.particle_grid_coupling == "linear":
            valid &= self.electrons.z <= cfg.acceleration_length_m
        else:
            valid &= self.z_centers[np.clip(iz, 0, self.nz - 1)] <= cfg.acceleration_length_m
        if not np.any(valid):
            return
        source_weight = (
            self.electrons.w[valid]
            * CLIGHT
            * dt
            / cfg.ionization_mean_free_path_m
            * cfg.ionization_source_scale
            * cfg.low_energy_source_cutoff_fraction
        )
        path_length_weighted = float(np.sum(self.electrons.w[valid]) * CLIGHT * dt)
        source_total = float(np.sum(source_weight))
        self.runaway_path_length_weighted_acceleration_m += path_length_weighted
        self.runaway_path_length_weighted_acceleration_since_diagnostic_m += (
            path_length_weighted
        )
        self.low_energy_source_physical += source_total
        self.low_energy_source_physical_since_diagnostic += source_total
        if cfg.particle_grid_coupling == "linear":
            particle_indices, flat, grid_weights, _ = self.linear_grid_weights(
                self.electrons.r[valid],
                self.electrons.z[valid],
            )
            source = np.bincount(
                flat,
                weights=source_weight[particle_indices] * grid_weights,
                minlength=self.nr * self.nz,
            )
        else:
            flat = ir[valid] * self.nz + iz[valid]
            source = np.bincount(flat, weights=source_weight, minlength=self.nr * self.nz)
        source = source.reshape((self.nr, self.nz))
        source_density = self.smoothed_source_density(source)
        self.low_density += source_density
        self.positive_ion_density += source_density

    def update_low_density_and_field(self, dt: float) -> None:
        cfg = self.cfg
        attachment_decay = math.exp(-cfg.nu_att_s * dt)
        if attachment_decay < 1.0:
            attached_density = self.low_density * (1.0 - attachment_decay)
            self.low_density *= attachment_decay
            self.negative_ion_density += attached_density
        accel = self.field_fraction > 0.0
        tau = np.full_like(self.low_density, np.inf)
        column_density = np.max(self.low_density, axis=0)
        effective_density = np.maximum(
            self.low_density,
            cfg.column_conductivity_fraction * column_density[None, :],
        )
        effective_density = cfg.conductivity_density_multiplier * effective_density
        density_for_tau = np.clip(
            effective_density,
            cfg.density_floor_for_relaxation_m3,
            cfg.density_ceiling_for_relaxation_m3,
        )
        positive = density_for_tau > cfg.density_floor_for_relaxation_m3
        tau[positive] = EPS0 / (QE * cfg.mobility * density_for_tau[positive])
        decay = np.ones_like(self.field_fraction)
        local = accel & positive
        decay[local] = np.exp(-dt / tau[local])
        self.field_fraction *= decay
        self.field_fraction = np.clip(self.field_fraction, 0.0, 1.0)

    def photon_density_feedback_multiplier(
        self,
        ir: np.ndarray,
        iz: np.ndarray,
        *,
        r: np.ndarray | None = None,
        z: np.ndarray | None = None,
    ) -> np.ndarray:
        cfg = self.cfg
        shape = np.asarray(ir).shape
        if cfg.photon_yield_density_feedback_coefficient <= 0.0:
            return np.ones(shape, dtype=np.float64)
        if cfg.particle_grid_coupling == "linear" and r is not None and z is not None:
            density = self.interpolate_grid(self.low_density, r, z)
        else:
            density = self.low_density[ir, iz]
        normalized = np.clip(
            density / cfg.photon_yield_density_feedback_scale_m3,
            0.0,
            1.0,
        )
        if cfg.photon_yield_density_feedback_power != 1.0:
            normalized = normalized ** cfg.photon_yield_density_feedback_power
        return 1.0 + cfg.photon_yield_density_feedback_coefficient * normalized

    def rrea_growth_and_photons(self, dt: float) -> None:
        if self.electrons.count == 0:
            return
        cfg = self.cfg
        ir, iz, valid = self.particle_indices(self.electrons)
        if not np.any(valid):
            return
        ir_valid = ir[valid].copy()
        iz_valid = iz[valid].copy()
        w_valid = self.electrons.w[valid].copy()
        r_valid = self.electrons.r[valid].copy()
        z_valid = self.electrons.z[valid].copy()
        energy_valid = self.electrons.energy_eV[valid].copy()
        generation_valid = self.electrons.generation[valid].copy()
        if cfg.particle_grid_coupling == "linear":
            f = self.interpolate_grid(
                self.field_fraction,
                self.electrons.r[valid],
                self.electrons.z[valid],
            )
        else:
            f = self.field_fraction[ir_valid, iz_valid]
        active = f > cfg.threshold_fraction
        if not np.any(active):
            path_photons = (
                w_valid
                * CLIGHT
                * dt
                * cfg.photon_yield_per_path_length_m
                * self.photon_density_feedback_multiplier(
                    ir_valid,
                    iz_valid,
                    r=r_valid,
                    z=z_valid,
                )
            )
            if cfg.particle_grid_coupling == "linear":
                self.spawn_photon_source_from_positions(
                    r_valid,
                    z_valid,
                    path_photons,
                    electron_energy_eV=energy_valid,
                    generations=generation_valid,
                )
            else:
                self.spawn_photon_source_from_particles(
                    ir_valid,
                    iz_valid,
                    path_photons,
                    electron_energy_eV=energy_valid,
                    generations=generation_valid,
                )
            return
        valid_idx = np.flatnonzero(valid)
        grow_idx = valid_idx[active]
        f_active = f[active]
        normalized = (f_active - cfg.threshold_fraction) / (1.0 - cfg.threshold_fraction)
        growth_rate = cfg.growth_rate_scale * np.maximum(normalized, 0.0) / cfg.tau_rrea_s
        delta_w = w_valid[active] * np.expm1(growth_rate * dt)
        positive = delta_w > 0.0
        if np.any(positive):
            grow_idx = grow_idx[positive]
            delta_w = delta_w[positive]
            ir_g = ir[grow_idx]
            iz_g = iz[grow_idx]
            parent_generation = self.electrons.generation[grow_idx]
            parent_energy_eV = self.electrons.energy_eV[grow_idx].copy()
            if cfg.particle_grid_coupling == "linear":
                r_g = self.electrons.r[grow_idx].copy()
                z_g = self.electrons.z[grow_idx].copy()
                self.spawn_charged_particles_from_positions(
                    self.electrons,
                    ELECTRON_SPECIES_ID,
                    r_g,
                    z_g,
                    delta_w,
                    parent_generations=parent_generation,
                    energy_eV=self.cfg.seed_energy_eV,
                )
            else:
                self.spawn_secondaries_by_cell(
                    ir_g,
                    iz_g,
                    delta_w,
                    parent_generations=parent_generation,
                )
            if cfg.particle_grid_coupling == "linear":
                density_multiplier = self.photon_density_feedback_multiplier(
                    ir_g,
                    iz_g,
                    r=r_g,
                    z=z_g,
                )
            else:
                density_multiplier = self.photon_density_feedback_multiplier(ir_g, iz_g)
            photon_growth = (
                delta_w
                * cfg.photon_yield_per_growth_electron
                * density_multiplier
            )
            if cfg.particle_grid_coupling == "linear":
                self.spawn_photon_source_from_positions(
                    r_g,
                    z_g,
                    photon_growth,
                    electron_energy_eV=parent_energy_eV,
                    generations=parent_generation,
                )
            else:
                self.spawn_photon_source_from_particles(
                    ir_g,
                    iz_g,
                    photon_growth,
                    electron_energy_eV=parent_energy_eV,
                    generations=parent_generation,
                )
            self.created_high_energy_physical += float(np.sum(delta_w))
            self.created_photon_physical += float(np.sum(photon_growth))

        path_photons = (
            w_valid
            * CLIGHT
            * dt
            * cfg.photon_yield_per_path_length_m
            * np.maximum(f, 0.05)
            * self.photon_density_feedback_multiplier(
                ir_valid,
                iz_valid,
                r=r_valid,
                z=z_valid,
            )
        )
        if cfg.particle_grid_coupling == "linear":
            self.spawn_photon_source_from_positions(
                r_valid,
                z_valid,
                path_photons,
                electron_energy_eV=energy_valid,
                generations=generation_valid,
            )
        else:
            self.spawn_photon_source_from_particles(
                ir_valid,
                iz_valid,
                path_photons,
                electron_energy_eV=energy_valid,
                generations=generation_valid,
            )
        self.created_photon_physical += float(np.sum(path_photons))

    def spawn_secondaries_by_cell(
        self,
        ir: np.ndarray,
        iz: np.ndarray,
        weights: np.ndarray,
        *,
        parent_generations: np.ndarray | None = None,
        energy_eV: np.ndarray | float | None = None,
    ) -> None:
        self.spawn_charged_particles_by_cell(
            self.electrons,
            ELECTRON_SPECIES_ID,
            ir,
            iz,
            weights,
            parent_generations=parent_generations,
            energy_eV=self.cfg.seed_energy_eV if energy_eV is None else energy_eV,
        )

    def spawn_positrons_by_cell(
        self,
        ir: np.ndarray,
        iz: np.ndarray,
        weights: np.ndarray,
        *,
        parent_generations: np.ndarray | None = None,
        energy_eV: np.ndarray | float | None = None,
    ) -> None:
        self.spawn_charged_particles_by_cell(
            self.positrons,
            POSITRON_SPECIES_ID,
            ir,
            iz,
            weights,
            parent_generations=parent_generations,
            energy_eV=0.0 if energy_eV is None else energy_eV,
        )

    def spawn_charged_particles_by_cell(
        self,
        particles: MacroParticles,
        species_id: int,
        ir: np.ndarray,
        iz: np.ndarray,
        weights: np.ndarray,
        *,
        parent_generations: np.ndarray | None = None,
        energy_eV: np.ndarray | float | None = None,
    ) -> None:
        positive = weights > 0.0
        if not np.any(positive):
            return
        ir = ir[positive]
        iz = iz[positive]
        weights = weights[positive]
        flat = ir * self.nz + iz
        summed = np.bincount(flat, weights=weights, minlength=self.nr * self.nz)
        occupied = np.flatnonzero(summed > 0.0)
        if occupied.size == 0:
            return
        ir_new = occupied // self.nz
        iz_new = occupied % self.nz
        r = self.r_centers[ir_new]
        z = self.z_centers[iz_new]
        if parent_generations is None:
            generation = np.ones(occupied.size, dtype=np.int64)
        else:
            max_generation = np.full(self.nr * self.nz, -1, dtype=np.int64)
            generations = np.asarray(parent_generations, dtype=np.int64)[positive]
            np.maximum.at(max_generation, flat, generations)
            generation = max_generation[occupied] + 1
        if energy_eV is None:
            energy_array = np.zeros(weights.size, dtype=np.float64)
        else:
            energy_array = np.asarray(energy_eV, dtype=np.float64)
            if energy_array.ndim == 0:
                energy_array = np.full(weights.size, float(energy_array), dtype=np.float64)
            else:
                energy_array = energy_array[positive]
        energy_sum = np.bincount(
            flat,
            weights=weights * energy_array,
            minlength=self.nr * self.nz,
        )
        particles.append(
            r,
            z,
            summed[occupied],
            energy_eV=energy_sum[occupied] / summed[occupied],
            mu_z=1.0,
            generation=generation,
            species_id=species_id,
        )

    def spawn_charged_particles_from_positions(
        self,
        particles: MacroParticles,
        species_id: int,
        r: np.ndarray,
        z: np.ndarray,
        weights: np.ndarray,
        *,
        parent_generations: np.ndarray | None = None,
        energy_eV: np.ndarray | float | None = None,
    ) -> None:
        weights = np.asarray(weights, dtype=np.float64)
        r = np.asarray(r, dtype=np.float64)
        z = np.asarray(z, dtype=np.float64)
        positive = (
            (weights > 0.0)
            & (r >= 0.0)
            & (r <= self.cfg.domain_radius_m)
            & (z >= 0.0)
            & (z <= self.cfg.domain_height_m)
        )
        if not np.any(positive):
            return
        weights = weights[positive]
        r = r[positive]
        z = z[positive]
        if parent_generations is None:
            generation = np.ones(weights.size, dtype=np.int64)
        else:
            generation = np.asarray(parent_generations, dtype=np.int64)[positive] + 1
        if energy_eV is None:
            energy_array = np.zeros(weights.size, dtype=np.float64)
        else:
            energy_array = np.asarray(energy_eV, dtype=np.float64)
            if energy_array.ndim == 0:
                energy_array = np.full(weights.size, float(energy_array), dtype=np.float64)
            else:
                energy_array = energy_array[positive]
        particles.append(
            r,
            z,
            weights,
            energy_eV=energy_array,
            mu_z=1.0,
            generation=generation,
            species_id=species_id,
        )

    def spawn_photons_from_particles(
        self,
        ir: np.ndarray,
        iz: np.ndarray,
        weights: np.ndarray,
        *,
        energy_eV: float | None = None,
        mu_z: np.ndarray | float | None = None,
        generations: np.ndarray | None = None,
    ) -> None:
        positive = weights > 0.0
        if not np.any(positive):
            return
        ir = ir[positive]
        iz = iz[positive]
        weights = weights[positive]
        if generations is None:
            generations = np.zeros(weights.size, dtype=np.int64)
        else:
            generations = np.asarray(generations, dtype=np.int64)[positive]
        if mu_z is None:
            mu_z_array = np.ones(weights.size, dtype=np.float64)
        else:
            mu_z_array = np.asarray(mu_z, dtype=np.float64)
            if mu_z_array.ndim == 0:
                mu_z_array = np.full(weights.size, float(mu_z_array), dtype=np.float64)
            else:
                mu_z_array = mu_z_array[positive]
        mu_z_array = np.clip(mu_z_array, 0.0, 1.0)
        flat = ir * self.nz + iz
        summed = np.bincount(flat, weights=weights, minlength=self.nr * self.nz)
        occupied = np.flatnonzero(summed > 0.0)
        if occupied.size == 0:
            return
        ir_new = occupied // self.nz
        iz_new = occupied % self.nz
        r = self.r_centers[ir_new]
        z = self.z_centers[iz_new]
        max_generation = np.full(self.nr * self.nz, -1, dtype=np.int64)
        np.maximum.at(max_generation, flat, generations)
        mu_z_sum = np.bincount(
            flat,
            weights=weights * mu_z_array,
            minlength=self.nr * self.nz,
        )
        self.photons.append(
            r,
            z,
            summed[occupied],
            energy_eV=REDUCED_PHOTON_ENERGY_EV if energy_eV is None else energy_eV,
            mu_z=mu_z_sum[occupied] / summed[occupied],
            generation=max_generation[occupied],
            species_id=PHOTON_SPECIES_ID,
        )

    def spawn_photon_source_from_positions(
        self,
        r: np.ndarray,
        z: np.ndarray,
        weights: np.ndarray,
        *,
        electron_energy_eV: np.ndarray,
        generations: np.ndarray | None = None,
    ) -> None:
        weights = np.asarray(weights, dtype=np.float64)
        r = np.asarray(r, dtype=np.float64)
        z = np.asarray(z, dtype=np.float64)
        positive = (
            (weights > 0.0)
            & (r >= 0.0)
            & (r <= self.cfg.domain_radius_m)
            & (z >= 0.0)
            & (z <= self.cfg.domain_height_m)
        )
        if not np.any(positive):
            return

        r = r[positive]
        z = z[positive]
        weights = weights[positive]
        electron_energy_array = np.asarray(electron_energy_eV, dtype=np.float64)
        if electron_energy_array.ndim == 0:
            electron_energy_array = np.full(weights.size, float(electron_energy_array))
        else:
            electron_energy_array = electron_energy_array[positive]
        if generations is None:
            generation_array = np.zeros(weights.size, dtype=np.int64)
        else:
            generation_array = np.asarray(generations, dtype=np.int64)[positive]

        if self.cfg.photon_source_spectrum_model == "monoenergetic":
            self.photons.append(
                r,
                z,
                weights,
                energy_eV=REDUCED_PHOTON_ENERGY_EV,
                mu_z=self.photon_source_mu_z(
                    electron_energy_array,
                    REDUCED_PHOTON_ENERGY_EV,
                ),
                generation=generation_array,
                species_id=PHOTON_SPECIES_ID,
            )
            return

        representative_energy = float(
            np.average(electron_energy_array, weights=weights)
        )
        if self.cfg.photon_source_spectrum_model == "seltzer_berger":
            if self.seltzer_berger_brems_table is None:
                raise RuntimeError("Seltzer-Berger bremsstrahlung table is not loaded")
            energies, probabilities = self.seltzer_berger_brems_table.spectrum_bins(
                representative_energy,
                self.cfg.photon_spectrum_min_energy_eV,
                self.cfg.photon_spectrum_bin_count,
            )
        else:
            energies, probabilities = reduced_bremsstrahlung_spectrum_bins(
                representative_energy,
                self.cfg.photon_spectrum_min_energy_eV,
                self.cfg.photon_spectrum_bin_count,
            )
        for energy, probability in zip(energies, probabilities):
            if probability <= 0.0:
                continue
            self.photons.append(
                r,
                z,
                weights * probability,
                energy_eV=float(energy),
                mu_z=self.photon_source_mu_z(electron_energy_array, float(energy)),
                generation=generation_array,
                species_id=PHOTON_SPECIES_ID,
            )

    def photon_source_mu_z(
        self,
        electron_energy_eV: np.ndarray,
        photon_energy_eV: float,
    ) -> np.ndarray:
        if self.cfg.photon_source_angular_model == "forward":
            return np.ones(np.asarray(electron_energy_eV).shape, dtype=np.float64)
        return reduced_bremsstrahlung_source_mu_z(electron_energy_eV, photon_energy_eV)

    def compton_mean_scattered_energy_MeV(self, energy_MeV: float) -> float:
        key = round(float(energy_MeV), 12)
        if key not in self.compton_mean_scattered_energy_cache:
            distribution = klein_nishina_angular_distribution(
                float(energy_MeV),
                bin_count=max(int(self.cfg.photon_interaction_angular_bins), 16),
            )
            self.compton_mean_scattered_energy_cache[key] = float(
                distribution["mean_scattered_photon_energy_MeV"]
            )
        return self.compton_mean_scattered_energy_cache[key]

    def apply_xcom_photon_events(self, step_m: float) -> None:
        if self.xcom_photon_table is None:
            raise RuntimeError("XCOM photon table is not loaded")
        if self.photons.count == 0:
            return
        cfg = self.cfg
        ir, iz, valid = self.particle_indices(self.photons)
        if not np.any(valid):
            return

        before_weights = self.photons.w.copy()
        survived_weights = before_weights.copy()
        energies_MeV = np.maximum(self.photons.energy_eV * 1.0e-6, 1.0e-6)
        generations = self.photons.generation.copy()
        photon_spawns: list[tuple[np.ndarray, np.ndarray, np.ndarray, float, np.ndarray]] = []
        electron_spawns: list[tuple[np.ndarray, np.ndarray, np.ndarray, float, np.ndarray]] = []
        positron_spawns: list[tuple[np.ndarray, np.ndarray, np.ndarray, float, np.ndarray]] = []
        absorbed_compton = 0.0
        absorbed_photoelectric = 0.0
        absorbed_pair = 0.0
        spawned_high_energy_electrons = 0.0

        for energy_MeV in np.unique(np.round(energies_MeV[valid], decimals=12)):
            group = valid & np.isclose(energies_MeV, energy_MeV, rtol=0.0, atol=1.0e-12)
            if not np.any(group):
                continue
            length_m = self.xcom_photon_table.attenuation_length_m(
                float(energy_MeV),
                density_ratio=cfg.eta,
                include_coherent=False,
            )
            survival = math.exp(-step_m / length_m)
            interacted = before_weights[group] * (1.0 - survival)
            survived_weights[group] = before_weights[group] * survival
            fractions = self.xcom_photon_table.process_fractions_without_coherent(
                float(energy_MeV)
            )
            compton_weights = interacted * fractions["incoherent_compton"]
            photoelectric_weights = interacted * fractions["photoelectric"]
            pair_weights = interacted * fractions["pair_total"]
            absorbed_compton += float(np.sum(compton_weights))
            absorbed_photoelectric += float(np.sum(photoelectric_weights))
            absorbed_pair += float(np.sum(pair_weights))

            group_ir = ir[group].copy()
            group_iz = iz[group].copy()
            group_generations = generations[group].copy()
            if np.any(compton_weights > 0.0):
                scattered_MeV = self.compton_mean_scattered_energy_MeV(float(energy_MeV))
                recoil_eV = max((float(energy_MeV) - scattered_MeV) * 1.0e6, 0.0)
                photon_spawns.append(
                    (
                        group_ir,
                        group_iz,
                        compton_weights.copy(),
                        scattered_MeV * 1.0e6,
                        group_generations + 1,
                    )
                )
                self.created_compton_scattered_photon_physical += float(
                    np.sum(compton_weights)
                )
                self.created_compton_recoil_electron_physical += float(
                    np.sum(compton_weights)
                )
                if recoil_eV >= HIGH_ENERGY_ELECTRON_THRESHOLD_EV:
                    electron_spawns.append(
                        (
                            group_ir,
                            group_iz,
                            compton_weights.copy(),
                            recoil_eV,
                            group_generations,
                        )
                    )
                    spawned_high_energy_electrons += float(np.sum(compton_weights))
            if np.any(photoelectric_weights > 0.0):
                photoelectron_eV = float(energy_MeV) * 1.0e6
                self.created_photoelectron_physical += float(
                    np.sum(photoelectric_weights)
                )
                if photoelectron_eV >= HIGH_ENERGY_ELECTRON_THRESHOLD_EV:
                    electron_spawns.append(
                        (
                            group_ir,
                            group_iz,
                            photoelectric_weights.copy(),
                            photoelectron_eV,
                            group_generations,
                        )
                    )
                    spawned_high_energy_electrons += float(
                        np.sum(photoelectric_weights)
                    )
            if np.any(pair_weights > 0.0):
                pair_kinetic_eV = max(
                    (float(energy_MeV) - 2.0 * ELECTRON_REST_ENERGY_EV * 1.0e-6)
                    * 0.5
                    * 1.0e6,
                    0.0,
                )
                self.created_pair_electron_physical += float(np.sum(pair_weights))
                self.created_pair_positron_physical += float(np.sum(pair_weights))
                if pair_kinetic_eV >= HIGH_ENERGY_ELECTRON_THRESHOLD_EV:
                    electron_spawns.append(
                        (
                            group_ir,
                            group_iz,
                            pair_weights.copy(),
                            pair_kinetic_eV,
                            group_generations,
                        )
                    )
                    positron_spawns.append(
                        (
                            group_ir,
                            group_iz,
                            pair_weights.copy(),
                            pair_kinetic_eV,
                            group_generations,
                        )
                    )
                    spawned_high_energy_electrons += float(np.sum(pair_weights))

        self.photons.w = survived_weights
        absorbed = absorbed_compton + absorbed_photoelectric + absorbed_pair
        self.absorbed_photon_physical += absorbed
        self.absorbed_photon_compton_physical += absorbed_compton
        self.absorbed_photon_photoelectric_physical += absorbed_photoelectric
        self.absorbed_photon_pair_physical += absorbed_pair
        self.created_high_energy_physical += spawned_high_energy_electrons
        for spawn_ir, spawn_iz, spawn_w, energy_eV, spawn_generations in photon_spawns:
            self.spawn_photons_from_particles(
                spawn_ir,
                spawn_iz,
                spawn_w,
                energy_eV=energy_eV,
                generations=spawn_generations,
            )
        for spawn_ir, spawn_iz, spawn_w, energy_eV, spawn_generations in electron_spawns:
            self.spawn_secondaries_by_cell(
                spawn_ir,
                spawn_iz,
                spawn_w,
                parent_generations=spawn_generations,
                energy_eV=energy_eV,
            )
        for spawn_ir, spawn_iz, spawn_w, energy_eV, spawn_generations in positron_spawns:
            self.spawn_positrons_by_cell(
                spawn_ir,
                spawn_iz,
                spawn_w,
                parent_generations=spawn_generations,
                energy_eV=energy_eV,
            )

    def spawn_photon_source_from_particles(
        self,
        ir: np.ndarray,
        iz: np.ndarray,
        weights: np.ndarray,
        *,
        electron_energy_eV: np.ndarray,
        generations: np.ndarray | None = None,
    ) -> None:
        positive = weights > 0.0
        if not np.any(positive):
            return
        if self.cfg.photon_source_spectrum_model == "monoenergetic":
            self.spawn_photons_from_particles(
                ir,
                iz,
                weights,
                energy_eV=REDUCED_PHOTON_ENERGY_EV,
                mu_z=self.photon_source_mu_z(
                    np.asarray(electron_energy_eV),
                    REDUCED_PHOTON_ENERGY_EV,
                ),
                generations=generations,
            )
            return

        electron_energy_array = np.asarray(electron_energy_eV, dtype=np.float64)
        if electron_energy_array.ndim == 0:
            representative_energy = float(electron_energy_array)
        else:
            representative_energy = float(
                np.average(electron_energy_array[positive], weights=weights[positive])
            )
        if self.cfg.photon_source_spectrum_model == "seltzer_berger":
            if self.seltzer_berger_brems_table is None:
                raise RuntimeError("Seltzer-Berger bremsstrahlung table is not loaded")
            energies, probabilities = self.seltzer_berger_brems_table.spectrum_bins(
                representative_energy,
                self.cfg.photon_spectrum_min_energy_eV,
                self.cfg.photon_spectrum_bin_count,
            )
        else:
            energies, probabilities = reduced_bremsstrahlung_spectrum_bins(
                representative_energy,
                self.cfg.photon_spectrum_min_energy_eV,
                self.cfg.photon_spectrum_bin_count,
            )
        for energy, probability in zip(energies, probabilities):
            if probability <= 0.0:
                continue
            self.spawn_photons_from_particles(
                ir,
                iz,
                weights * probability,
                energy_eV=float(energy),
                mu_z=self.photon_source_mu_z(electron_energy_array, float(energy)),
                generations=generations,
            )

    def move_particles(self, dt: float) -> None:
        cfg = self.cfg
        if self.electrons.count:
            step = CLIGHT * dt
            previous_z = self.electrons.z.copy()
            directional_radial = np.zeros(self.electrons.count, dtype=np.float64)
            if cfg.enable_electron_multiple_scattering:
                theta0 = electron_multiple_scattering_theta0_rad(
                    self.electrons.energy_eV,
                    step,
                    cfg.eta,
                    radiation_length_g_cm2=cfg.electron_scattering_radiation_length_g_cm2,
                )
                current_theta = np.arccos(np.clip(self.electrons.mu_z, 0.0, 1.0))
                signed_delta = self.transport_normal(
                    self.electron_rng,
                    theta0,
                    self.electrons.count,
                    base=5,
                )
                new_theta = np.clip(
                    np.abs(current_theta + signed_delta),
                    0.0,
                    0.5 * math.pi,
                )
                self.electrons.mu_z = np.cos(new_theta)
                radial_sign = self.transport_signs(
                    self.electron_rng,
                    self.electrons.count,
                    base=7,
                )
                directional_radial = step * np.sin(new_theta) * radial_sign
            axial_mu = np.clip(self.electrons.mu_z, 0.0, 1.0)
            next_z = previous_z + step * axial_mu
            crossed = (
                (previous_z < cfg.acceleration_length_m)
                & (next_z >= cfg.acceleration_length_m)
                & (self.electrons.w > 0.0)
            )
            if np.any(crossed):
                crossed_weight = float(np.sum(self.electrons.w[crossed]))
                crossed_macro = int(np.count_nonzero(crossed))
                self.weighted_electrons_crossed_acceleration_end += crossed_weight
                self.macro_electrons_crossed_acceleration_end += crossed_macro
                self.weighted_electrons_crossed_acceleration_end_since_diagnostic += crossed_weight
                self.macro_electrons_crossed_acceleration_end_since_diagnostic += crossed_macro
            self.electrons.z = next_z
            self.electrons.age_s += dt
            scatter = cfg.radial_diffusion_sqrt_m * math.sqrt(step)
            self.electrons.r = np.abs(
                self.electrons.r
                + directional_radial
                + self.transport_normal(
                    self.electron_rng,
                    scatter,
                    self.electrons.count,
                    base=11,
                )
            )
            if cfg.electron_energy_loss_model == "estar":
                if self.estar_electron_table is None:
                    raise RuntimeError("ESTAR electron table is not loaded")
                self.electrons.energy_eV = estar_energy_after_path_eV(
                    self.estar_electron_table,
                    self.electrons.energy_eV,
                    step,
                    cfg.eta,
                )
            mask = self.apply_escape_mode(self.electrons)
            if cfg.electron_energy_loss_model == "estar":
                mask &= self.electrons.energy_eV > 0.0
            self.electrons.filter_in_place(mask)
        if self.positrons.count:
            step = CLIGHT * dt
            axial_mu = np.clip(self.positrons.mu_z, 0.0, 1.0)
            self.positrons.z += step * axial_mu
            self.positrons.age_s += dt
            scatter = cfg.radial_diffusion_sqrt_m * math.sqrt(step)
            self.positrons.r = np.abs(
                self.positrons.r
                + self.transport_normal(
                    self.electron_rng,
                    scatter,
                    self.positrons.count,
                    base=13,
                )
            )
            self.positrons.filter_in_place(self.apply_escape_mode(self.positrons))
        if self.photons.count:
            step = CLIGHT * dt
            axial_mu = np.clip(self.photons.mu_z, 0.0, 1.0)
            radial_mu = np.sqrt(np.maximum(1.0 - axial_mu * axial_mu, 0.0))
            radial_sign = self.transport_signs(
                self.photon_rng,
                self.photons.count,
                base=17,
            )
            self.photons.z += step * axial_mu
            self.photons.age_s += dt
            self.photons.r = np.abs(
                self.photons.r
                + step * radial_mu * radial_sign
                + self.transport_normal(
                    self.photon_rng,
                    0.35 * cfg.radial_diffusion_sqrt_m * math.sqrt(step),
                    self.photons.count,
                    base=19,
                )
            )
            before_weights = self.photons.w.copy()
            if cfg.photon_attenuation_model == "xcom_events":
                self.apply_xcom_photon_events(step)
            elif cfg.photon_attenuation_model == "xcom":
                if self.xcom_photon_table is None:
                    raise RuntimeError("XCOM photon table is not loaded")
                energies_MeV = np.maximum(self.photons.energy_eV * 1.0e-6, 1.0e-6)
                attenuation = np.ones(self.photons.count, dtype=np.float64)
                absorbed_compton = 0.0
                absorbed_photoelectric = 0.0
                absorbed_pair = 0.0
                for energy_MeV in np.unique(np.round(energies_MeV, decimals=12)):
                    mask_energy = np.isclose(energies_MeV, energy_MeV, rtol=0.0, atol=1.0e-12)
                    length_m = self.xcom_photon_table.attenuation_length_m(
                        float(energy_MeV),
                        density_ratio=cfg.eta,
                        include_coherent=False,
                    )
                    attenuation[mask_energy] = math.exp(-step / length_m)
                    fractions = self.xcom_photon_table.process_fractions_without_coherent(
                        float(energy_MeV)
                    )
                    lost = before_weights[mask_energy] * (1.0 - attenuation[mask_energy])
                    lost_sum = float(np.sum(lost))
                    absorbed_compton += lost_sum * fractions["incoherent_compton"]
                    absorbed_photoelectric += lost_sum * fractions["photoelectric"]
                    absorbed_pair += lost_sum * fractions["pair_total"]
                self.photons.w *= attenuation
                absorbed = float(np.sum(before_weights - self.photons.w))
                self.absorbed_photon_physical += absorbed
                self.absorbed_photon_compton_physical += absorbed_compton
                self.absorbed_photon_photoelectric_physical += absorbed_photoelectric
                self.absorbed_photon_pair_physical += absorbed_pair
            else:
                attenuation = math.exp(-step / cfg.photon_attenuation_length_m)
                before = float(np.sum(before_weights))
                self.photons.w *= attenuation
                absorbed = before - float(np.sum(self.photons.w))
                self.absorbed_photon_physical += absorbed
                self.absorbed_photon_fixed_physical += absorbed
            mask = self.apply_escape_mode(self.photons)
            self.photons.filter_in_place(mask)

    def merge_particles(self, particles: MacroParticles, cap: int) -> None:
        if particles.count <= cap:
            return
        if self.cfg.merge_strategy == "systematic_resample":
            self.resample_particles_systematic(particles, cap)
            return
        cfg = self.cfg
        ir = np.floor(particles.r / cfg.merge_dr_m).astype(np.int64)
        iz = np.floor(particles.z / cfg.merge_dz_m).astype(np.int64)
        nr_merge = int(math.ceil(cfg.domain_radius_m / cfg.merge_dr_m))
        nz_merge = int(math.ceil(cfg.domain_height_m / cfg.merge_dz_m))
        valid = (
            (ir >= 0)
            & (ir < nr_merge)
            & (iz >= 0)
            & (iz < nz_merge)
            & (particles.w > 0.0)
        )
        if not np.any(valid):
            particles.filter_in_place(valid)
            return
        flat = ir[valid] * nz_merge + iz[valid]
        total_w = np.bincount(flat, weights=particles.w[valid], minlength=nr_merge * nz_merge)
        total_r = np.bincount(flat, weights=particles.w[valid] * particles.r[valid], minlength=nr_merge * nz_merge)
        total_z = np.bincount(flat, weights=particles.w[valid] * particles.z[valid], minlength=nr_merge * nz_merge)
        total_energy = np.bincount(
            flat,
            weights=particles.w[valid] * particles.energy_eV[valid],
            minlength=nr_merge * nz_merge,
        )
        total_mu_z = np.bincount(
            flat,
            weights=particles.w[valid] * particles.mu_z[valid],
            minlength=nr_merge * nz_merge,
        )
        total_age = np.bincount(
            flat,
            weights=particles.w[valid] * particles.age_s[valid],
            minlength=nr_merge * nz_merge,
        )
        total_generation = np.bincount(
            flat,
            weights=particles.w[valid] * particles.generation[valid],
            minlength=nr_merge * nz_merge,
        )
        total_species = np.bincount(
            flat,
            weights=particles.w[valid] * particles.species_id[valid],
            minlength=nr_merge * nz_merge,
        )
        occupied = np.flatnonzero(total_w > 0.0)
        if occupied.size <= cap:
            particles.r = total_r[occupied] / total_w[occupied]
            particles.z = total_z[occupied] / total_w[occupied]
            particles.w = total_w[occupied]
            particles.energy_eV = total_energy[occupied] / total_w[occupied]
            particles.mu_z = total_mu_z[occupied] / total_w[occupied]
            particles.age_s = total_age[occupied] / total_w[occupied]
            particles.generation = np.rint(
                total_generation[occupied] / total_w[occupied]
            ).astype(np.int64)
            particles.species_id = np.rint(
                total_species[occupied] / total_w[occupied]
            ).astype(np.int64)
            return

        # If the coarse grid still has too many occupied cells, retain the
        # largest-weight cells and merge the tail into the retained nearest bins.
        order = np.argsort(total_w[occupied])[::-1]
        keep = occupied[order[:cap]]
        tail = occupied[order[cap:]]
        r_keep = total_r[keep] / total_w[keep]
        z_keep = total_z[keep] / total_w[keep]
        w_keep = total_w[keep].copy()
        energy_keep = total_energy[keep] / total_w[keep]
        mu_z_keep = total_mu_z[keep] / total_w[keep]
        age_keep = total_age[keep] / total_w[keep]
        generation_keep = total_generation[keep] / total_w[keep]
        species_keep = total_species[keep] / total_w[keep]
        if tail.size:
            r_tail = total_r[tail] / total_w[tail]
            z_tail = total_z[tail] / total_w[tail]
            energy_tail = total_energy[tail] / total_w[tail]
            mu_z_tail = total_mu_z[tail] / total_w[tail]
            age_tail = total_age[tail] / total_w[tail]
            generation_tail = total_generation[tail] / total_w[tail]
            species_tail = total_species[tail] / total_w[tail]
            nearest = np.empty(tail.size, dtype=np.int64)
            max_distance_pairs = 1_000_000
            chunk_size = max(1, min(tail.size, max_distance_pairs // max(1, keep.size)))
            for start in range(0, tail.size, chunk_size):
                stop = min(start + chunk_size, tail.size)
                distance2 = (
                    (r_tail[start:stop, None] - r_keep[None, :]) ** 2
                    + (z_tail[start:stop, None] - z_keep[None, :]) ** 2
                )
                nearest[start:stop] = np.argmin(distance2, axis=1)
            for idx, target in enumerate(nearest):
                old_w = w_keep[target]
                add_w = total_w[tail[idx]]
                new_w = old_w + add_w
                r_keep[target] = (r_keep[target] * old_w + r_tail[idx] * add_w) / new_w
                z_keep[target] = (z_keep[target] * old_w + z_tail[idx] * add_w) / new_w
                energy_keep[target] = (
                    energy_keep[target] * old_w + energy_tail[idx] * add_w
                ) / new_w
                mu_z_keep[target] = (
                    mu_z_keep[target] * old_w + mu_z_tail[idx] * add_w
                ) / new_w
                age_keep[target] = (
                    age_keep[target] * old_w + age_tail[idx] * add_w
                ) / new_w
                generation_keep[target] = (
                    generation_keep[target] * old_w + generation_tail[idx] * add_w
                ) / new_w
                species_keep[target] = (
                    species_keep[target] * old_w + species_tail[idx] * add_w
                ) / new_w
                w_keep[target] = new_w
        particles.r = r_keep
        particles.z = z_keep
        particles.w = w_keep
        particles.energy_eV = energy_keep
        particles.mu_z = mu_z_keep
        particles.age_s = age_keep
        particles.generation = np.rint(generation_keep).astype(np.int64)
        particles.species_id = np.rint(species_keep).astype(np.int64)

    def resample_particles_systematic(
        self, particles: MacroParticles, cap: int
    ) -> None:
        if cap <= 0:
            particles.filter_in_place(np.zeros(particles.count, dtype=bool))
            return
        cfg = self.cfg
        valid = (
            (particles.r >= 0.0)
            & (particles.r <= cfg.domain_radius_m)
            & (particles.z >= 0.0)
            & (particles.z <= cfg.domain_height_m)
            & (particles.w > 0.0)
        )
        if not np.any(valid):
            particles.filter_in_place(valid)
            return
        valid_indices = np.flatnonzero(valid)
        if valid_indices.size <= cap:
            particles.filter_in_place(valid)
            return

        total_weight = float(np.sum(particles.w[valid_indices]))
        if total_weight <= 0.0:
            particles.filter_in_place(np.zeros(particles.count, dtype=bool))
            return

        order_local = np.lexsort(
            (
                particles.energy_eV[valid_indices],
                particles.r[valid_indices],
                particles.z[valid_indices],
            )
        )
        ordered = valid_indices[order_local]
        cumulative = np.cumsum(particles.w[ordered])
        quantiles = (np.arange(cap, dtype=np.float64) + 0.5) * total_weight / cap
        selected = ordered[np.searchsorted(cumulative, quantiles, side="left")]
        new_weight = total_weight / cap

        particles.r = particles.r[selected].copy()
        particles.z = particles.z[selected].copy()
        particles.w = np.full(cap, new_weight, dtype=np.float64)
        particles.energy_eV = particles.energy_eV[selected].copy()
        particles.mu_z = particles.mu_z[selected].copy()
        particles.age_s = particles.age_s[selected].copy()
        particles.generation = particles.generation[selected].copy()
        particles.species_id = particles.species_id[selected].copy()

    def split_heavy_particles(self, particles: MacroParticles, cap: int, target_weight: float) -> int:
        if target_weight <= 0.0 or particles.count == 0 or particles.count >= cap:
            return 0
        heavy = np.flatnonzero(particles.w > target_weight)
        if heavy.size == 0:
            return 0

        available = cap - particles.count
        order = heavy[np.argsort(particles.w[heavy])[::-1]]
        keep = np.ones(particles.count, dtype=bool)
        new_r: list[np.ndarray] = []
        new_z: list[np.ndarray] = []
        new_w: list[np.ndarray] = []
        new_energy: list[np.ndarray] = []
        new_mu_z: list[np.ndarray] = []
        new_age: list[np.ndarray] = []
        new_generation: list[np.ndarray] = []
        new_species: list[np.ndarray] = []
        added = 0

        for idx in order:
            if available <= 0:
                break
            weight = float(particles.w[idx])
            pieces = int(math.ceil(weight / target_weight))
            pieces = min(pieces, available + 1)
            if pieces <= 1:
                continue
            keep[idx] = False
            weights = np.full(pieces, weight / pieces, dtype=np.float64)
            weights[-1] = weight - float(np.sum(weights[:-1]))
            new_r.append(np.full(pieces, particles.r[idx], dtype=np.float64))
            new_z.append(np.full(pieces, particles.z[idx], dtype=np.float64))
            new_w.append(weights)
            new_energy.append(
                np.full(pieces, particles.energy_eV[idx], dtype=np.float64)
            )
            new_mu_z.append(np.full(pieces, particles.mu_z[idx], dtype=np.float64))
            new_age.append(np.full(pieces, particles.age_s[idx], dtype=np.float64))
            new_generation.append(
                np.full(pieces, particles.generation[idx], dtype=np.int64)
            )
            new_species.append(
                np.full(pieces, particles.species_id[idx], dtype=np.int64)
            )
            available -= pieces - 1
            added += pieces - 1

        if added == 0:
            return 0
        particles.r = np.concatenate([particles.r[keep], *new_r])
        particles.z = np.concatenate([particles.z[keep], *new_z])
        particles.w = np.concatenate([particles.w[keep], *new_w])
        particles.energy_eV = np.concatenate([particles.energy_eV[keep], *new_energy])
        particles.mu_z = np.concatenate([particles.mu_z[keep], *new_mu_z])
        particles.age_s = np.concatenate([particles.age_s[keep], *new_age])
        particles.generation = np.concatenate([particles.generation[keep], *new_generation])
        particles.species_id = np.concatenate([particles.species_id[keep], *new_species])
        return added

    def diagnostics(self, step: int, time_s: float, interval_s: float) -> None:
        cfg = self.cfg
        accel_cols = self.z_centers <= cfg.acceleration_length_m
        accel_field = self.field_fraction[:, accel_cols]
        accel_density = self.low_density[:, accel_cols]
        accel_positive_ions = self.positive_ion_density[:, accel_cols]
        accel_negative_ions = self.negative_ion_density[:, accel_cols]
        cell_volume = np.broadcast_to(self.cell_volume, self.low_density.shape)
        accel_cell_volume = cell_volume[:, accel_cols]
        accel_volume = float(np.sum(cell_volume[:, accel_cols]))
        field_values = accel_field.ravel()
        density_values = accel_density.ravel()
        positive_ion_values = accel_positive_ions.ravel()
        negative_ion_values = accel_negative_ions.ravel()
        net_charge_density_values = (
            accel_positive_ions - accel_density - accel_negative_ions
        ).ravel()
        low_energy_electron_physical = float(np.sum(self.low_density * cell_volume))
        positive_ion_physical = float(np.sum(self.positive_ion_density * cell_volume))
        negative_ion_physical = float(np.sum(self.negative_ion_density * cell_volume))
        acceleration_low_energy_electron_physical = float(
            np.sum(accel_density * accel_cell_volume)
        )
        acceleration_positive_ion_physical = float(
            np.sum(accel_positive_ions * accel_cell_volume)
        )
        acceleration_negative_ion_physical = float(
            np.sum(accel_negative_ions * accel_cell_volume)
        )
        below90 = float(np.mean(field_values < 0.9)) if field_values.size else 0.0
        below50 = float(np.mean(field_values < 0.5)) if field_values.size else 0.0
        below10 = float(np.mean(field_values < 0.1)) if field_values.size else 0.0
        crossing_area_m2 = math.pi * cfg.domain_radius_m**2
        interval_weighted_crossing = (
            self.weighted_electrons_crossed_acceleration_end_since_diagnostic
        )
        interval_macro_crossing = (
            self.macro_electrons_crossed_acceleration_end_since_diagnostic
        )
        crossing_rate_s = (
            interval_weighted_crossing / interval_s if interval_s > 0.0 else 0.0
        )
        crossing_flux_m2_s = (
            crossing_rate_s / crossing_area_m2 if crossing_area_m2 > 0.0 else 0.0
        )
        mean_mu_z = (
            float(np.average(self.electrons.mu_z, weights=self.electrons.w))
            if self.electrons.count and float(np.sum(self.electrons.w)) > 0.0
            else 0.0
        )
        min_mu_z = float(np.min(self.electrons.mu_z)) if self.electrons.count else 0.0
        mean_electron_energy_eV = (
            float(np.average(self.electrons.energy_eV, weights=self.electrons.w))
            if self.electrons.count and float(np.sum(self.electrons.w)) > 0.0
            else 0.0
        )
        min_electron_energy_eV = (
            float(np.min(self.electrons.energy_eV)) if self.electrons.count else 0.0
        )
        max_electron_energy_eV = (
            float(np.max(self.electrons.energy_eV)) if self.electrons.count else 0.0
        )
        mean_positron_energy_eV = (
            float(np.average(self.positrons.energy_eV, weights=self.positrons.w))
            if self.positrons.count and float(np.sum(self.positrons.w)) > 0.0
            else 0.0
        )
        mean_photon_energy_eV = (
            float(np.average(self.photons.energy_eV, weights=self.photons.w))
            if self.photons.count and float(np.sum(self.photons.w)) > 0.0
            else 0.0
        )
        mean_photon_mu_z = (
            float(np.average(self.photons.mu_z, weights=self.photons.w))
            if self.photons.count and float(np.sum(self.photons.w)) > 0.0
            else 0.0
        )
        min_photon_mu_z = (
            float(np.min(self.photons.mu_z)) if self.photons.count else 0.0
        )
        max_photon_energy_eV = (
            float(np.max(self.photons.energy_eV)) if self.photons.count else 0.0
        )
        interval_low_energy_source = self.low_energy_source_physical_since_diagnostic
        interval_path_weighted = (
            self.runaway_path_length_weighted_acceleration_since_diagnostic_m
        )
        low_energy_source_rate = (
            interval_low_energy_source / interval_s if interval_s > 0.0 else 0.0
        )
        mean_low_energy_source_rate_density = (
            low_energy_source_rate / accel_volume if accel_volume > 0.0 else 0.0
        )
        path_averaged_runaway_flux = (
            interval_path_weighted / (accel_volume * interval_s)
            if accel_volume > 0.0 and interval_s > 0.0
            else 0.0
        )
        source_rate_density_from_path_flux = (
            path_averaged_runaway_flux
            / cfg.ionization_mean_free_path_m
            * cfg.ionization_source_scale
            * cfg.low_energy_source_cutoff_fraction
        )
        weighted_high_energy_electrons = self.electrons.weighted_count_ge_energy(
            HIGH_ENERGY_ELECTRON_THRESHOLD_EV
        )
        macro_high_energy_electrons = self.electrons.count_ge_energy(
            HIGH_ENERGY_ELECTRON_THRESHOLD_EV
        )
        weighted_photons_ge_1keV = self.photons.weighted_count_ge_energy(
            HIGH_ENERGY_PHOTON_THRESHOLD_EV
        )
        macro_photons_ge_1keV = self.photons.count_ge_energy(
            HIGH_ENERGY_PHOTON_THRESHOLD_EV
        )
        seed_schedule_path = ""
        seed_schedule_emitted = 0
        seed_schedule_remaining = 0
        if self.seed_schedule_source is not None:
            seed_schedule_path = str(self.seed_schedule_source.schedule_path)
            seed_schedule_emitted = self.seed_schedule_source.cursor
            seed_schedule_remaining = self.seed_schedule_source.remaining_count
        self.rows.append(
            {
                "injection_rate_per_s": self.rate,
                "seed_source_mode": self.seed_source_mode,
                "seed_schedule_path": seed_schedule_path,
                "seed_schedule_emitted_macro_particles": seed_schedule_emitted,
                "seed_schedule_remaining_macro_particles": seed_schedule_remaining,
                "step": step,
                "time_s": time_s,
                "injected_physical_electrons": self.injected_physical + self.injection_residual,
                "weighted_high_energy_electrons_ge_1MeV": weighted_high_energy_electrons,
                "macro_high_energy_electrons": self.electrons.count,
                "macro_high_energy_electrons_ge_1MeV": macro_high_energy_electrons,
                "weighted_electrons_total": self.electrons.weighted_count,
                "active_electron_macro_particles": self.electrons.count,
                "electron_mean_mu_z_weighted": mean_mu_z,
                "electron_min_mu_z": min_mu_z,
                "electron_mean_energy_eV_weighted": mean_electron_energy_eV,
                "electron_min_energy_eV": min_electron_energy_eV,
                "electron_max_energy_eV": max_electron_energy_eV,
                "weighted_photons_ge_1keV": weighted_photons_ge_1keV,
                "macro_photons": self.photons.count,
                "macro_photons_ge_1keV": macro_photons_ge_1keV,
                "weighted_photons_total": self.photons.weighted_count,
                "active_photon_macro_particles": self.photons.count,
                "photon_mean_mu_z_weighted": mean_photon_mu_z,
                "photon_min_mu_z": min_photon_mu_z,
                "photon_mean_energy_eV_weighted": mean_photon_energy_eV,
                "photon_max_energy_eV": max_photon_energy_eV,
                "weighted_positrons_total": self.positrons.weighted_count,
                "active_positron_macro_particles": self.positrons.count,
                "positron_mean_energy_eV_weighted": mean_positron_energy_eV,
                "created_high_energy_physical": self.created_high_energy_physical,
                "created_photon_physical": self.created_photon_physical,
                "absorbed_photon_physical": self.absorbed_photon_physical,
                "absorbed_photon_fixed_physical": self.absorbed_photon_fixed_physical,
                "absorbed_photon_compton_physical": self.absorbed_photon_compton_physical,
                "absorbed_photon_photoelectric_physical": self.absorbed_photon_photoelectric_physical,
                "absorbed_photon_pair_physical": self.absorbed_photon_pair_physical,
                "created_compton_scattered_photon_physical": self.created_compton_scattered_photon_physical,
                "created_compton_recoil_electron_physical": self.created_compton_recoil_electron_physical,
                "created_photoelectron_physical": self.created_photoelectron_physical,
                "created_pair_electron_physical": self.created_pair_electron_physical,
                "created_pair_positron_physical": self.created_pair_positron_physical,
                "low_energy_source_physical": self.low_energy_source_physical,
                "interval_low_energy_source_physical": interval_low_energy_source,
                "interval_low_energy_source_rate_s": low_energy_source_rate,
                "mean_low_energy_source_rate_density_m3_s": mean_low_energy_source_rate_density,
                "runaway_path_length_weighted_acceleration_m": self.runaway_path_length_weighted_acceleration_m,
                "interval_runaway_path_length_weighted_acceleration_m": interval_path_weighted,
                "path_averaged_runaway_flux_m2_s": path_averaged_runaway_flux,
                "source_rate_density_from_path_flux_m3_s": source_rate_density_from_path_flux,
                "low_energy_cutoff_eV": cfg.low_energy_cutoff_eV,
                "low_energy_source_cutoff_fraction": cfg.low_energy_source_cutoff_fraction,
                "acceleration_zone_volume_m3": accel_volume,
                "weighted_electrons_crossed_acceleration_end": self.weighted_electrons_crossed_acceleration_end,
                "macro_electrons_crossed_acceleration_end": self.macro_electrons_crossed_acceleration_end,
                "interval_weighted_electrons_crossed_acceleration_end": interval_weighted_crossing,
                "interval_macro_electrons_crossed_acceleration_end": interval_macro_crossing,
                "interval_weighted_electron_rate_crossed_acceleration_end_s": crossing_rate_s,
                "interval_weighted_electron_flux_crossed_acceleration_end_m2_s": crossing_flux_m2_s,
                "acceleration_end_flux_area_m2": crossing_area_m2,
                "split_electron_macro_particles_added": self.split_electron_macro_particles_added,
                "split_photon_macro_particles_added": self.split_photon_macro_particles_added,
                "max_low_energy_density_m3": float(np.max(density_values)) if density_values.size else 0.0,
                "mean_low_energy_density_m3": float(np.mean(density_values)) if density_values.size else 0.0,
                "max_positive_ion_density_m3": float(np.max(positive_ion_values)) if positive_ion_values.size else 0.0,
                "mean_positive_ion_density_m3": float(np.mean(positive_ion_values)) if positive_ion_values.size else 0.0,
                "max_negative_ion_density_m3": float(np.max(negative_ion_values)) if negative_ion_values.size else 0.0,
                "mean_negative_ion_density_m3": float(np.mean(negative_ion_values)) if negative_ion_values.size else 0.0,
                "mean_net_low_energy_charge_density_m3": float(np.mean(net_charge_density_values)) if net_charge_density_values.size else 0.0,
                "low_energy_electron_physical": low_energy_electron_physical,
                "positive_ion_physical": positive_ion_physical,
                "negative_ion_physical": negative_ion_physical,
                "acceleration_low_energy_electron_physical": acceleration_low_energy_electron_physical,
                "acceleration_positive_ion_physical": acceleration_positive_ion_physical,
                "acceleration_negative_ion_physical": acceleration_negative_ion_physical,
                "mean_acceleration_field_fraction": float(np.mean(field_values)) if field_values.size else 0.0,
                "min_acceleration_field_fraction": float(np.min(field_values)) if field_values.size else 0.0,
                "fraction_acceleration_cells_below_90pct_field": below90,
                "fraction_acceleration_cells_below_50pct_field": below50,
                "fraction_acceleration_cells_below_10pct_field": below10,
            }
        )
        self.weighted_electrons_crossed_acceleration_end_since_diagnostic = 0.0
        self.macro_electrons_crossed_acceleration_end_since_diagnostic = 0
        self.low_energy_source_physical_since_diagnostic = 0.0
        self.runaway_path_length_weighted_acceleration_since_diagnostic_m = 0.0

    def electron_population_density(
        self,
        min_energy_eV: float = HIGH_ENERGY_ELECTRON_THRESHOLD_EV,
    ) -> tuple[np.ndarray, np.ndarray]:
        ir, iz, valid = self.particle_indices(self.electrons)
        if self.electrons.count:
            valid = valid & self.electrons.energy_mask_ge(min_energy_eV)
        weighted = np.zeros(self.nr * self.nz, dtype=np.float64)
        macro_count = np.zeros(self.nr * self.nz, dtype=np.int64)
        if np.any(valid):
            flat = ir[valid] * self.nz + iz[valid]
            weighted = np.bincount(
                flat,
                weights=self.electrons.w[valid],
                minlength=self.nr * self.nz,
            )
            macro_count = np.bincount(flat, minlength=self.nr * self.nz)
        weighted_density = weighted.reshape((self.nr, self.nz)) / self.cell_volume
        return weighted_density, macro_count.reshape((self.nr, self.nz))

    def record_snapshot_candidate(self, step: int, time_s: float) -> None:
        cfg = self.cfg
        weighted_density, macro_count = self.electron_population_density()
        weighted_high_energy_electrons = self.electrons.weighted_count_ge_energy(
            HIGH_ENERGY_ELECTRON_THRESHOLD_EV
        )
        macro_high_energy_electrons = self.electrons.count_ge_energy(
            HIGH_ENERGY_ELECTRON_THRESHOLD_EV
        )
        r_mask = self.r_centers <= cfg.snapshot_r_max_m
        z_mask = self.z_centers <= cfg.snapshot_z_max_m
        cropped = np.ix_(r_mask, z_mask)
        self.snapshot_candidates.append(
            {
                "step": int(step),
                "time_s": float(time_s),
                "weighted_high_energy_electrons_ge_1MeV": weighted_high_energy_electrons,
                "macro_high_energy_electrons": self.electrons.count,
                "macro_high_energy_electrons_ge_1MeV": macro_high_energy_electrons,
                "weighted_electrons_total": self.electrons.weighted_count,
                "active_electron_macro_particles": self.electrons.count,
                "injected_physical_electrons": self.injected_physical + self.injection_residual,
                "mean_acceleration_field_fraction": float(
                    np.mean(self.field_fraction[:, self.z_centers <= cfg.acceleration_length_m])
                ),
                "weighted_electron_density_m3": weighted_density[cropped].astype(np.float32),
                "macro_electron_count": macro_count[cropped].astype(np.uint16),
                "low_energy_density_m3": self.low_density[cropped].astype(np.float32),
                "positive_ion_density_m3": self.positive_ion_density[cropped].astype(np.float32),
                "negative_ion_density_m3": self.negative_ion_density[cropped].astype(np.float32),
                "field_fraction": self.field_fraction[cropped].astype(np.float32),
                "r_centers_m": self.r_centers[r_mask].astype(np.float32),
                "z_centers_m": self.z_centers[z_mask].astype(np.float32),
            }
        )

    def select_snapshots(self) -> None:
        candidates = self.snapshot_candidates
        count = self.cfg.snapshot_count
        if not candidates or count <= 0:
            self.snapshots = []
            return
        if len(candidates) <= count:
            self.snapshots = candidates
            return

        populations = np.array(
            [
                max(float(item["weighted_high_energy_electrons_ge_1MeV"]), 1.0)
                for item in candidates
            ],
            dtype=np.float64,
        )
        times = np.array([float(item["time_s"]) for item in candidates], dtype=np.float64)
        chosen: set[int] = {0, len(candidates) - 1}

        if populations[-1] / populations[0] > 10.0:
            targets = np.geomspace(populations[0], populations[-1], count)
            for target in targets:
                idx = int(np.argmin(np.abs(np.log10(populations) - math.log10(target))))
                chosen.add(idx)
        else:
            fractions = np.linspace(0.0, 1.0, count) ** 1.6
            target_times = times[0] + fractions * (times[-1] - times[0])
            for target in target_times:
                chosen.add(int(np.argmin(np.abs(times - target))))

        if len(chosen) < count:
            fractions = np.linspace(0.0, 1.0, count) ** 1.6
            target_times = times[0] + fractions * (times[-1] - times[0])
            ordered = np.argsort([min(abs(times[idx] - target) for target in target_times) for idx in range(len(candidates))])
            for idx in ordered:
                chosen.add(int(idx))
                if len(chosen) >= count:
                    break
        elif len(chosen) > count:
            interior = sorted(chosen - {0, len(candidates) - 1})
            keep: set[int] = {0, len(candidates) - 1}
            if count > 2 and interior:
                pick = np.linspace(0, len(interior) - 1, count - 2).round().astype(int)
                keep.update(interior[int(idx)] for idx in pick)
            chosen = keep

        self.snapshots = [candidates[idx] for idx in sorted(chosen)]

    def final_profiles(self) -> None:
        max_profile = np.max(self.low_density, axis=0)
        positive_ion_max_profile = np.max(self.positive_ion_density, axis=0)
        negative_ion_max_profile = np.max(self.negative_ion_density, axis=0)
        volume = self.cell_volume
        weighted_sum = np.sum(self.low_density * volume, axis=0)
        positive_ion_weighted_sum = np.sum(self.positive_ion_density * volume, axis=0)
        negative_ion_weighted_sum = np.sum(self.negative_ion_density * volume, axis=0)
        net_charge_weighted_sum = np.sum(
            (self.positive_ion_density - self.low_density - self.negative_ion_density)
            * volume,
            axis=0,
        )
        volume_sum = np.sum(volume, axis=0)
        volume_mean = weighted_sum / volume_sum
        positive_ion_volume_mean = positive_ion_weighted_sum / volume_sum
        negative_ion_volume_mean = negative_ion_weighted_sum / volume_sum
        net_charge_volume_mean = net_charge_weighted_sum / volume_sum
        field_mean = np.mean(self.field_fraction, axis=0)
        for (
            z,
            nmax,
            nmean,
            positive_nmax,
            positive_nmean,
            negative_nmax,
            negative_nmean,
            net_nmean,
            fmean,
        ) in zip(
            self.z_centers,
            max_profile,
            volume_mean,
            positive_ion_max_profile,
            positive_ion_volume_mean,
            negative_ion_max_profile,
            negative_ion_volume_mean,
            net_charge_volume_mean,
            field_mean,
        ):
            self.profile_rows.append(
                {
                    "injection_rate_per_s": self.rate,
                    "z_m": float(z),
                    "max_low_energy_density_m3": float(nmax),
                    "volume_mean_low_energy_density_m3": float(nmean),
                    "max_positive_ion_density_m3": float(positive_nmax),
                    "volume_mean_positive_ion_density_m3": float(positive_nmean),
                    "max_negative_ion_density_m3": float(negative_nmax),
                    "volume_mean_negative_ion_density_m3": float(negative_nmean),
                    "volume_mean_net_low_energy_charge_density_m3": float(net_nmean),
                    "mean_field_fraction": float(fmean),
                }
            )
        accel_cols = self.z_centers <= self.cfg.acceleration_length_m
        for z, fmin, fmean in zip(
            self.z_centers[accel_cols],
            np.min(self.field_fraction[:, accel_cols], axis=0),
            np.mean(self.field_fraction[:, accel_cols], axis=0),
        ):
            self.field_rows.append(
                {
                    "injection_rate_per_s": self.rate,
                    "z_m": float(z),
                    "min_field_fraction": float(fmin),
                    "mean_field_fraction": float(fmean),
                }
            )

    def run(self) -> dict[str, Any]:
        cfg = self.cfg
        n_steps = int(math.ceil(cfg.final_time_s / cfg.dt_s))
        dt = cfg.final_time_s / n_steps
        substeps = max(int(cfg.collision_substeps), 1)
        sub_dt = dt / substeps
        last_diagnostic_step: int | None = None
        for step in range(n_steps + 1):
            time_s = step * dt
            final_step = step == n_steps
            for substep in range(substeps):
                inject_dt = sub_dt if not final_step else 0.0
                drain_residual = final_step and substep == 0
                self.inject(inject_dt, drain_residual)
                self.deposit_low_energy_source(sub_dt)
                self.update_low_density_and_field(sub_dt)
                self.rrea_growth_and_photons(sub_dt)
                if cfg.split_weight_factor > 0.0:
                    target_weight = self.seed_weight * cfg.split_weight_factor
                    self.split_electron_macro_particles_added += self.split_heavy_particles(
                        self.electrons,
                        cfg.max_active_electron_mps,
                        target_weight,
                    )
                    self.split_photon_macro_particles_added += self.split_heavy_particles(
                        self.photons,
                        cfg.max_active_photon_mps,
                        target_weight,
                    )
                self.move_particles(sub_dt)
                self.merge_particles(self.electrons, cfg.max_active_electron_mps)
                self.merge_particles(self.photons, cfg.max_active_photon_mps)
                self.merge_particles(self.positrons, cfg.max_active_positron_mps)
            if step % cfg.output_interval_steps == 0 or final_step:
                interval_steps = (
                    step + 1
                    if last_diagnostic_step is None
                    else max(step - last_diagnostic_step, 1)
                )
                self.diagnostics(step, time_s, interval_steps * dt)
                last_diagnostic_step = step
            if self.record_snapshots and (
                step % cfg.snapshot_candidate_interval_steps == 0 or final_step
            ):
                self.record_snapshot_candidate(step, time_s)
        if self.record_snapshots:
            self.select_snapshots()
        self.final_profiles()
        final = self.rows[-1] if self.rows else {}
        return {
            "injection_rate_per_s": self.rate,
            "seed_weight": self.seed_weight,
            "seed_source_mode": self.seed_source_mode,
            "seed_schedule_path": (
                str(self.seed_schedule_source.schedule_path)
                if self.seed_schedule_source is not None
                else ""
            ),
            "seed_schedule_expected_physical_electrons": (
                self.seed_schedule_source.expected_physical_electrons
                if self.seed_schedule_source is not None
                else 0.0
            ),
            "seed_schedule_row_count": (
                self.seed_schedule_source.row_count
                if self.seed_schedule_source is not None
                else 0
            ),
            "seed_schedule_emitted_macro_particles": (
                self.seed_schedule_source.cursor
                if self.seed_schedule_source is not None
                else 0
            ),
            "final": final,
            "time_series": self.rows,
            "profile": self.profile_rows,
            "field_profile": self.field_rows,
            "final_density": self.low_density,
            "final_positive_ion_density": self.positive_ion_density,
            "final_negative_ion_density": self.negative_ion_density,
            "final_field_fraction": self.field_fraction,
            "electron_particles": self.electrons,
            "photon_particles": self.photons,
            "positron_particles": self.positrons,
            "snapshots": self.snapshots,
        }


def conductivity_from_low_energy_density(
    low_density: np.ndarray,
    cfg: ReducedConfig,
) -> np.ndarray:
    """Return the Maxwell-relaxation conductivity used by the reduced model."""

    column_density = np.max(low_density, axis=0)
    effective_density = np.maximum(
        low_density,
        cfg.column_conductivity_fraction * column_density[None, :],
    )
    effective_density = cfg.conductivity_density_multiplier * effective_density
    density_for_conductivity = np.clip(
        effective_density,
        cfg.density_floor_for_relaxation_m3,
        cfg.density_ceiling_for_relaxation_m3,
    )
    active = density_for_conductivity > cfg.density_floor_for_relaxation_m3
    conductivity = np.zeros_like(density_for_conductivity)
    conductivity[active] = QE * cfg.mobility * density_for_conductivity[active]
    return conductivity


def save_case_outputs(out: Path, case: dict[str, Any], cfg: ReducedConfig, strongest: bool) -> None:
    rate = case["injection_rate_per_s"]
    case_dir = out / f"rate_{rate:.2e}".replace("+", "")
    case_dir.mkdir(parents=True, exist_ok=True)
    write_csv(case_dir / "time_series.csv", case["time_series"])
    write_csv(case_dir / "density_profile.csv", case["profile"])
    write_csv(case_dir / "field_profile.csv", case["field_profile"])
    final = dict(case["final"])
    final["seed_weight"] = case["seed_weight"]
    final["seed_source_mode"] = case["seed_source_mode"]
    final["seed_schedule_path"] = case["seed_schedule_path"]
    final["seed_schedule_expected_physical_electrons"] = case[
        "seed_schedule_expected_physical_electrons"
    ]
    final["seed_schedule_row_count"] = case["seed_schedule_row_count"]
    final["seed_schedule_emitted_macro_particles"] = case[
        "seed_schedule_emitted_macro_particles"
    ]
    collapse_metrics = collapse_time_metrics(case["time_series"])
    final.update(collapse_metrics)
    (case_dir / "summary.json").write_text(
        json.dumps(final, indent=2, sort_keys=True), encoding="utf-8"
    )
    field_metrics = {
        "injection_rate_per_s": rate,
        "mean_acceleration_field_fraction": final.get(
            "mean_acceleration_field_fraction"
        ),
        "min_acceleration_field_fraction": final.get(
            "min_acceleration_field_fraction"
        ),
        "fraction_acceleration_cells_below_50pct_field": final.get(
            "fraction_acceleration_cells_below_50pct_field"
        ),
        "fraction_acceleration_cells_below_10pct_field": final.get(
            "fraction_acceleration_cells_below_10pct_field"
        ),
        "fraction_acceleration_cells_below_90pct_field": final.get(
            "fraction_acceleration_cells_below_90pct_field"
        ),
        **collapse_metrics,
    }
    (case_dir / "field_collapse_metrics.json").write_text(
        json.dumps(field_metrics, indent=2, sort_keys=True),
        encoding="utf-8",
    )
    macro_rows = []
    for row in case["time_series"]:
        macro_rows.append(
            {
                "injection_rate_per_s": row["injection_rate_per_s"],
                "time_s": row["time_s"],
                "macro_high_energy_electrons": row["macro_high_energy_electrons"],
                "macro_high_energy_electrons_ge_1MeV": row.get(
                    "macro_high_energy_electrons_ge_1MeV",
                    row["macro_high_energy_electrons"],
                ),
                "active_electron_macro_particles": row.get(
                    "active_electron_macro_particles",
                    row["macro_high_energy_electrons"],
                ),
                "macro_photons": row["macro_photons"],
                "macro_photons_ge_1keV": row.get(
                    "macro_photons_ge_1keV",
                    row["macro_photons"],
                ),
                "active_photon_macro_particles": row.get(
                    "active_photon_macro_particles",
                    row["macro_photons"],
                ),
                "macro_electrons_crossed_acceleration_end": row[
                    "macro_electrons_crossed_acceleration_end"
                ],
                "active_positron_macro_particles": row.get(
                    "active_positron_macro_particles",
                    0,
                ),
                "split_electron_macro_particles_added": row.get(
                    "split_electron_macro_particles_added",
                    0,
                ),
                "split_photon_macro_particles_added": row.get(
                    "split_photon_macro_particles_added",
                    0,
                ),
            }
        )
    write_csv(case_dir / "macro_particle_counts.csv", macro_rows)
    r_centers = np.linspace(
        cfg.dr_m / 2.0,
        cfg.domain_radius_m - cfg.dr_m / 2.0,
        int(round(cfg.domain_radius_m / cfg.dr_m)),
    )
    z_centers = np.linspace(
        cfg.dz_m / 2.0,
        cfg.domain_height_m - cfg.dz_m / 2.0,
        int(round(cfg.domain_height_m / cfg.dz_m)),
    )
    final_density = np.maximum(case["final_density"], 0.0).astype(np.float32)
    final_conductivity = conductivity_from_low_energy_density(
        final_density,
        cfg,
    ).astype(np.float32)
    np.savez_compressed(
        case_dir / "low_energy_density_lt_1keV.npz",
        low_energy_density_m3=final_density,
        low_energy_electron_density_m3=final_density,
        positive_ion_density_m3=case["final_positive_ion_density"].astype(np.float32),
        negative_ion_density_m3=case["final_negative_ion_density"].astype(np.float32),
        conductivity_s_per_m=final_conductivity,
        field_fraction=case["final_field_fraction"].astype(np.float32),
        r_centers_m=r_centers,
        z_centers_m=z_centers,
        low_energy_cutoff_eV=np.asarray([cfg.low_energy_cutoff_eV], dtype=np.float64),
        injection_rate_per_s=np.asarray([rate], dtype=np.float64),
    )
    if strongest:
        np.savez_compressed(
            out / "strongest_case_final_fields.npz",
            low_density=case["final_density"],
            positive_ion_density=case["final_positive_ion_density"],
            negative_ion_density=case["final_negative_ion_density"],
            conductivity_s_per_m=final_conductivity,
            field_fraction=case["final_field_fraction"],
            r_centers=r_centers,
            z_centers=z_centers,
            electron_r=case["electron_particles"].r,
            electron_z=case["electron_particles"].z,
            electron_w=case["electron_particles"].w,
            electron_energy_eV=case["electron_particles"].energy_eV,
            electron_mu_z=case["electron_particles"].mu_z,
            electron_age_s=case["electron_particles"].age_s,
            electron_generation=case["electron_particles"].generation,
            electron_species_id=case["electron_particles"].species_id,
            photon_r=case["photon_particles"].r,
            photon_z=case["photon_particles"].z,
            photon_w=case["photon_particles"].w,
            photon_energy_eV=case["photon_particles"].energy_eV,
            photon_mu_z=case["photon_particles"].mu_z,
            photon_age_s=case["photon_particles"].age_s,
            photon_generation=case["photon_particles"].generation,
            photon_species_id=case["photon_particles"].species_id,
            positron_r=case["positron_particles"].r,
            positron_z=case["positron_particles"].z,
            positron_w=case["positron_particles"].w,
            positron_energy_eV=case["positron_particles"].energy_eV,
            positron_mu_z=case["positron_particles"].mu_z,
            positron_age_s=case["positron_particles"].age_s,
            positron_generation=case["positron_particles"].generation,
            positron_species_id=case["positron_particles"].species_id,
        )
    save_snapshot_outputs(case_dir, case, cfg)


def _first_time_matching(
    rows: list[dict[str, Any]],
    column: str,
    threshold: float,
    direction: str,
) -> float | None:
    for row in rows:
        value = row.get(column)
        if value is None:
            continue
        value_f = float(value)
        if direction == "le" and value_f <= threshold:
            return float(row["time_s"])
        if direction == "ge" and value_f >= threshold:
            return float(row["time_s"])
    return None


def collapse_time_metrics(rows: list[dict[str, Any]]) -> dict[str, float | None]:
    """Extract field-collapse and density-threshold times from diagnostics rows."""

    return {
        "time_mean_field_below_90pct_s": _first_time_matching(
            rows, "mean_acceleration_field_fraction", 0.9, "le"
        ),
        "time_mean_field_below_50pct_s": _first_time_matching(
            rows, "mean_acceleration_field_fraction", 0.5, "le"
        ),
        "time_mean_field_below_10pct_s": _first_time_matching(
            rows, "mean_acceleration_field_fraction", 0.1, "le"
        ),
        "time_fraction_cells_below_50pct_field_ge_50pct_s": _first_time_matching(
            rows, "fraction_acceleration_cells_below_50pct_field", 0.5, "ge"
        ),
        "time_fraction_cells_below_50pct_field_ge_90pct_s": _first_time_matching(
            rows, "fraction_acceleration_cells_below_50pct_field", 0.9, "ge"
        ),
        "time_max_low_energy_density_ge_1e14_s": _first_time_matching(
            rows, "max_low_energy_density_m3", 1.0e14, "ge"
        ),
        "time_max_low_energy_density_ge_1e15_s": _first_time_matching(
            rows, "max_low_energy_density_m3", 1.0e15, "ge"
        ),
    }


def save_snapshot_outputs(case_dir: Path, case: dict[str, Any], cfg: ReducedConfig) -> None:
    snapshots = case.get("snapshots") or []
    if not snapshots:
        return

    density = np.stack([snap["weighted_electron_density_m3"] for snap in snapshots])
    macro_count = np.stack([snap["macro_electron_count"] for snap in snapshots])
    low_density = np.stack([snap["low_energy_density_m3"] for snap in snapshots])
    positive_ion_density = np.stack(
        [snap["positive_ion_density_m3"] for snap in snapshots]
    )
    negative_ion_density = np.stack(
        [snap["negative_ion_density_m3"] for snap in snapshots]
    )
    field_fraction = np.stack([snap["field_fraction"] for snap in snapshots])
    time_s = np.array([snap["time_s"] for snap in snapshots], dtype=np.float64)
    total_weighted_electrons = np.array(
        [snap["weighted_high_energy_electrons_ge_1MeV"] for snap in snapshots],
        dtype=np.float64,
    )
    total_macro_electrons = np.array(
        [
            snap.get(
                "macro_high_energy_electrons_ge_1MeV",
                snap["macro_high_energy_electrons"],
            )
            for snap in snapshots
        ],
        dtype=np.int64,
    )
    total_active_electron_macro_particles = np.array(
        [
            snap.get("active_electron_macro_particles", snap["macro_high_energy_electrons"])
            for snap in snapshots
        ],
        dtype=np.int64,
    )
    r_centers = snapshots[0]["r_centers_m"]
    z_centers = snapshots[0]["z_centers_m"]
    np.savez_compressed(
        case_dir / "electron_population_snapshots.npz",
        weighted_high_energy_electron_density_m3=density,
        macro_electron_count=macro_count,
        low_energy_electron_density_m3=low_density,
        positive_ion_density_m3=positive_ion_density,
        negative_ion_density_m3=negative_ion_density,
        field_fraction=field_fraction,
        time_s=time_s,
        total_weighted_high_energy_electrons_ge_1MeV=total_weighted_electrons,
        total_macro_high_energy_electrons=total_macro_electrons,
        total_active_electron_macro_particles=total_active_electron_macro_particles,
        r_centers_m=r_centers,
        z_centers_m=z_centers,
    )

    metadata = []
    for idx, snap in enumerate(snapshots):
        metadata.append(
            {
                "index": idx,
                "step": snap["step"],
                "time_s": snap["time_s"],
                "time_us": snap["time_s"] * 1.0e6,
                "weighted_high_energy_electrons_ge_1MeV": snap[
                    "weighted_high_energy_electrons_ge_1MeV"
                ],
                "macro_high_energy_electrons": snap["macro_high_energy_electrons"],
                "macro_high_energy_electrons_ge_1MeV": snap.get(
                    "macro_high_energy_electrons_ge_1MeV",
                    snap["macro_high_energy_electrons"],
                ),
                "active_electron_macro_particles": snap.get(
                    "active_electron_macro_particles",
                    snap["macro_high_energy_electrons"],
                ),
                "injected_physical_electrons": snap["injected_physical_electrons"],
                "mean_acceleration_field_fraction": snap[
                    "mean_acceleration_field_fraction"
                ],
            }
        )
    (case_dir / "electron_population_snapshot_metadata.json").write_text(
        json.dumps(
            {
                "description": "Selected RZ snapshots of weighted electron macro-particle population at >=1 MeV. Densities are physical electron counts represented by macro-particle weights per m^3.",
                "injection_rate_per_s": case["injection_rate_per_s"],
                "snapshot_count": len(snapshots),
                "r_max_m": float(r_centers[-1]) if len(r_centers) else 0.0,
                "z_max_m": float(z_centers[-1]) if len(z_centers) else 0.0,
                "snapshots": metadata,
            },
            indent=2,
            sort_keys=True,
        ),
        encoding="utf-8",
    )
    plot_snapshot_grid(
        case_dir,
        density,
        time_s,
        total_weighted_electrons,
        total_macro_electrons,
        r_centers,
        z_centers,
    )


def plot_snapshot_grid(
    case_dir: Path,
    density: np.ndarray,
    time_s: np.ndarray,
    total_weighted_electrons: np.ndarray,
    total_macro_electrons: np.ndarray,
    r_centers: np.ndarray,
    z_centers: np.ndarray,
) -> None:
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as exc:
        print(f"Snapshot plotting skipped: {exc}")
        return

    panels = min(9, density.shape[0])
    positive = np.maximum(density[:panels], 1.0)
    log_density = np.log10(positive)
    vmax = float(np.percentile(log_density, 99.5))
    vmin = max(0.0, min(8.0, vmax - 8.0))
    if vmax <= vmin:
        vmax = vmin + 1.0

    fig, axes = plt.subplots(3, 3, figsize=(10.2, 8.6), dpi=180, constrained_layout=True)
    extent = [
        float(z_centers[0]),
        float(z_centers[-1]),
        float(r_centers[0]),
        float(r_centers[-1]),
    ]
    image = None
    for idx, ax in enumerate(axes.ravel()):
        if idx >= panels:
            ax.axis("off")
            continue
        image = ax.imshow(
            log_density[idx],
            origin="lower",
            aspect="auto",
            extent=extent,
            cmap="magma",
            vmin=vmin,
            vmax=vmax,
        )
        ax.set_title(
            f"t={time_s[idx] * 1.0e6:.3g} us\nMP={int(total_macro_electrons[idx])}, Ne={total_weighted_electrons[idx]:.2e}",
            fontsize=8,
        )
        if idx // 3 == 2:
            ax.set_xlabel("z [m]")
        if idx % 3 == 0:
            ax.set_ylabel("r [m]")
    if image is not None:
        cbar = fig.colorbar(image, ax=axes.ravel().tolist(), shrink=0.92)
        cbar.set_label("log10 weighted >=1 MeV electron density [m^-3]")
    fig.savefig(case_dir / "electron_population_snapshots_3x3.png")
    plt.close(fig)


def load_target_bands(path: Path) -> dict[str, Any] | None:
    if not path.exists():
        return None
    return json.loads(path.read_text(encoding="utf-8"))


def make_plots(out: Path, cases: list[dict[str, Any]], cfg: ReducedConfig, target_bands: dict[str, Any] | None) -> None:
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as exc:
        print(f"Plotting skipped: {exc}")
        return

    rates = [case["injection_rate_per_s"] for case in cases]

    fig, ax = plt.subplots(figsize=(8.0, 4.8), dpi=180, constrained_layout=True)
    for case in cases:
        profile = case["profile"]
        ax.plot(
            [row["z_m"] for row in profile],
            [max(row["max_low_energy_density_m3"], 1.0) for row in profile],
            label=f"{case['injection_rate_per_s']:.2e}",
            linewidth=1.4,
        )
    if target_bands:
        fig2 = target_bands.get("figure2_density_profiles", [])
        for target in fig2:
            ax.scatter(
                [target["z_at_max_density_m"]],
                [target["max_low_energy_density_m3"]],
                s=8,
                color="black",
                alpha=0.35,
            )
    ax.set_yscale("log")
    ax.set_xlim(0.0, cfg.domain_height_m)
    ax.set_ylim(1.0e6, 3.0e16)
    ax.set_xlabel("z [m]")
    ax.set_ylabel("max low-energy electron density [m^-3]")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=6, ncols=2)
    fig.savefig(out / "prototype_figure2_density_profiles.png")
    plt.close(fig)

    fig, (ax_e, ax_g) = plt.subplots(1, 2, figsize=(10.5, 4.2), dpi=180, constrained_layout=True)
    for case in cases:
        rows = case["time_series"]
        label = f"{case['injection_rate_per_s']:.2e}"
        ax_e.plot(
            [row["time_s"] * 1.0e6 for row in rows],
            [max(row["weighted_high_energy_electrons_ge_1MeV"], 1.0) for row in rows],
            label=label,
            linewidth=1.3,
        )
        ax_g.plot(
            [row["time_s"] * 1.0e6 for row in rows],
            [max(row["weighted_photons_ge_1keV"], 1.0) for row in rows],
            label=label,
            linewidth=1.3,
        )
    ax_e.set_yscale("log")
    ax_g.set_yscale("log")
    ax_e.set_xlabel("time [us]")
    ax_g.set_xlabel("time [us]")
    ax_e.set_ylabel("weighted electrons >= 1 MeV")
    ax_g.set_ylabel("weighted photons >= 1 keV")
    ax_e.grid(True, which="both", alpha=0.25)
    ax_g.grid(True, which="both", alpha=0.25)
    ax_g.legend(fontsize=6, ncols=2)
    fig.savefig(out / "prototype_figure3_time_series.png")
    plt.close(fig)

    injected = [case["final"]["injected_physical_electrons"] for case in cases]
    final_e = [case["final"]["weighted_high_energy_electrons_ge_1MeV"] for case in cases]
    final_g = [case["final"]["weighted_photons_ge_1keV"] for case in cases]
    fig, ax = plt.subplots(figsize=(6.8, 4.8), dpi=180, constrained_layout=True)
    ax.plot(injected, final_e, marker="o", label="reduced electrons")
    ax.plot(injected, final_g, marker="o", label="reduced photons")
    if target_bands:
        fig4 = target_bands.get("figure4_final_counts", [])
        for target in fig4:
            ax.scatter(
                [target["closest_to_5e15_injected"]],
                [target["count_closest_to_5e15_injected"]],
                s=40,
                marker="x",
                color="black",
            )
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("injected physical electrons")
    ax.set_ylabel("final weighted count")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend()
    fig.savefig(out / "prototype_figure4_final_counts.png")
    plt.close(fig)

    strongest = cases[-1]
    density = strongest["final_density"]
    r = np.linspace(cfg.dr_m / 2.0, cfg.domain_radius_m - cfg.dr_m / 2.0, density.shape[0])
    z = np.linspace(cfg.dz_m / 2.0, cfg.domain_height_m - cfg.dz_m / 2.0, density.shape[1])
    z_mask = z <= 650.0
    r_mask = r <= 450.0
    image = np.log10(np.maximum(density[np.ix_(r_mask, z_mask)], 1.0))
    fig, ax = plt.subplots(figsize=(7.6, 4.6), dpi=180, constrained_layout=True)
    im = ax.imshow(
        image,
        origin="lower",
        aspect="auto",
        extent=[float(z[z_mask][0]), float(z[z_mask][-1]), float(r[r_mask][0]), float(r[r_mask][-1])],
        cmap="viridis",
        vmin=8.0,
        vmax=15.5,
    )
    ep = strongest["electron_particles"]
    if ep.count:
        sample = np.argsort(ep.w)[-min(ep.count, 700):]
        ax.scatter(ep.z[sample], ep.r[sample], s=1.5, c="black", alpha=0.35)
    ax.set_xlabel("z [m]")
    ax.set_ylabel("r [m]")
    cbar = fig.colorbar(im, ax=ax)
    cbar.set_label("log10 low-energy electron density [m^-3]")
    fig.savefig(out / "prototype_figure1_density_slice.png")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(8.0, 4.5), dpi=180, constrained_layout=True)
    for case in cases:
        rows = case["time_series"]
        ax.plot(
            [row["time_s"] * 1.0e6 for row in rows],
            [row["mean_acceleration_field_fraction"] for row in rows],
            label=f"{case['injection_rate_per_s']:.2e}",
            linewidth=1.3,
        )
    ax.set_xlabel("time [us]")
    ax.set_ylabel("mean acceleration-zone E/E0")
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=6, ncols=2)
    fig.savefig(out / "prototype_field_collapse_time_series.png")
    plt.close(fig)


def write_scan_summary(out: Path, cases: list[dict[str, Any]], cfg: ReducedConfig, target_bands: dict[str, Any] | None) -> None:
    rows = []
    for case in cases:
        final = case["final"]
        collapse = collapse_time_metrics(case["time_series"])
        rows.append(
            {
                "injection_rate_per_s": case["injection_rate_per_s"],
                "seed_source_mode": case["seed_source_mode"],
                "seed_schedule_path": case["seed_schedule_path"],
                "seed_schedule_row_count": case["seed_schedule_row_count"],
                "seed_schedule_emitted_macro_particles": case[
                    "seed_schedule_emitted_macro_particles"
                ],
                "seed_weight": case["seed_weight"],
                "injected_physical_electrons": final["injected_physical_electrons"],
                "weighted_high_energy_electrons_ge_1MeV": final[
                    "weighted_high_energy_electrons_ge_1MeV"
                ],
                "macro_high_energy_electrons": final["macro_high_energy_electrons"],
                "macro_high_energy_electrons_ge_1MeV": final.get(
                    "macro_high_energy_electrons_ge_1MeV",
                    final["macro_high_energy_electrons"],
                ),
                "weighted_electrons_total": final.get(
                    "weighted_electrons_total",
                    final["weighted_high_energy_electrons_ge_1MeV"],
                ),
                "active_electron_macro_particles": final.get(
                    "active_electron_macro_particles",
                    final["macro_high_energy_electrons"],
                ),
                "electron_mean_energy_eV_weighted": final.get(
                    "electron_mean_energy_eV_weighted",
                    cfg.seed_energy_eV,
                ),
                "electron_min_energy_eV": final.get(
                    "electron_min_energy_eV",
                    cfg.seed_energy_eV,
                ),
                "weighted_photons_ge_1keV": final["weighted_photons_ge_1keV"],
                "macro_photons": final["macro_photons"],
                "macro_photons_ge_1keV": final.get(
                    "macro_photons_ge_1keV",
                    final["macro_photons"],
                ),
                "weighted_photons_total": final.get(
                    "weighted_photons_total",
                    final["weighted_photons_ge_1keV"],
                ),
                "active_photon_macro_particles": final.get(
                    "active_photon_macro_particles",
                    final["macro_photons"],
                ),
                "weighted_positrons_total": final.get(
                    "weighted_positrons_total",
                    0.0,
                ),
                "active_positron_macro_particles": final.get(
                    "active_positron_macro_particles",
                    0,
                ),
                "max_low_energy_density_m3": final["max_low_energy_density_m3"],
                "min_acceleration_field_fraction": final[
                    "min_acceleration_field_fraction"
                ],
                "mean_acceleration_field_fraction": final[
                    "mean_acceleration_field_fraction"
                ],
                "fraction_acceleration_cells_below_50pct_field": final[
                    "fraction_acceleration_cells_below_50pct_field"
                ],
                **collapse,
            }
        )
    write_csv(out / "scan_summary.csv", rows)
    (out / "config.json").write_text(
        json.dumps(asdict(cfg), indent=2, sort_keys=True), encoding="utf-8"
    )

    target_lines = []
    if target_bands:
        bands = target_bands.get("derived_bands", {})
        target_lines = [
            "",
            "## Extracted Paper Targets For Orientation",
            "",
            f"- Figure 2 max extracted density: `{bands.get('figure2_max_density_m3'):.6g} m^-3`.",
            f"- Figure 4 electron count near 5e15 injected: `{bands.get('figure4_electron_count_near_5e15_injected'):.6g}`.",
            f"- Figure 4 photon count near 5e15 injected: `{bands.get('figure4_photon_count_near_5e15_injected'):.6g}`.",
        ]
    snapshot_lines = []
    if cfg.snapshot_count > 0 and cfg.snapshot_rate_per_s > 0.0:
        snapshot_dir = f"rate_{cfg.snapshot_rate_per_s:.2e}".replace("+", "")
        snapshot_lines = [
            "",
            "## Electron Population Snapshots",
            "",
            f"- Snapshot rate: `{cfg.snapshot_rate_per_s:.6g} s^-1`.",
            "- Snapshot arrays are weighted physical electron densities carried by high-energy electron macro-particles.",
            f"- `results` path inside this scan: `{snapshot_dir}/electron_population_snapshots.npz`.",
            f"- 3x3 plot path inside this scan: `{snapshot_dir}/electron_population_snapshots_3x3.png`.",
        ]

    final_high = rows[-1]
    report = [
        "# Reduced RZ Gourbin Prototype Scan",
        "",
        "Generated by `scripts/gourbin_reduced_rz_model.py`.",
        "",
        "This is a RAM-light coupled prototype. It uses weighted macro-particles, a low-energy density field, and local conductivity relaxation. It is not a research-grade reproduction of the paper's Monte Carlo/PIC/fluid hybrid model.",
        "",
        "## Configuration",
        "",
        f"- RZ grid: `{cfg.dr_m:g} m x {cfg.dz_m:g} m`, radius `{cfg.domain_radius_m:g} m`, height `{cfg.domain_height_m:g} m`.",
        f"- Acceleration zone: `0 <= z <= {cfg.acceleration_length_m:g} m`.",
        f"- Initial acceleration field: `{cfg.e0_v_per_m:.6g} V/m`.",
        f"- Maximum active electron MPs: `{cfg.max_active_electron_mps}`.",
        f"- Maximum active photon MPs: `{cfg.max_active_photon_mps}`.",
        f"- Seed source mode: `{final_high.get('seed_source_mode', 'procedural')}`.",
        f"- Seed schedule manifest: `{cfg.seed_schedule_manifest or 'none'}`.",
        f"- Low-energy source smoothing half-width: `{cfg.low_energy_source_smoothing_m:.6g} m`.",
        "",
        "## Strongest Injection Case",
        "",
        f"- Injected physical electrons: `{final_high['injected_physical_electrons']:.6g}`.",
        f"- Final weighted high-energy electrons: `{final_high['weighted_high_energy_electrons_ge_1MeV']:.6g}`.",
        f"- Final electron macro-particles: `{final_high['macro_high_energy_electrons']}`.",
        f"- Final weighted photons: `{final_high['weighted_photons_ge_1keV']:.6g}`.",
        f"- Final photon macro-particles: `{final_high['macro_photons']}`.",
        f"- Max low-energy density: `{final_high['max_low_energy_density_m3']:.6g} m^-3`.",
        f"- Mean acceleration-zone field fraction: `{final_high['mean_acceleration_field_fraction']:.6g}`.",
        "",
        "## Outputs",
        "",
        "- `scan_summary.csv`",
        "- `prototype_figure1_density_slice.png`",
        "- `prototype_figure2_density_profiles.png`",
        "- `prototype_figure3_time_series.png`",
        "- `prototype_figure4_final_counts.png`",
        "- `prototype_field_collapse_time_series.png`",
        "- per-rate `time_series.csv`, `density_profile.csv`, `field_profile.csv`, and `summary.json`",
        *snapshot_lines,
        *target_lines,
    ]
    (out / "reduced_rz_report.md").write_text("\n".join(report) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--target-json", type=Path, default=Path("data/gourbin_2024/figure_targets.json"))
    parser.add_argument("--dt-ns", type=float, default=2.5)
    parser.add_argument("--collision-substeps", type=int, default=1)
    parser.add_argument("--dr-m", type=float, default=5.0)
    parser.add_argument("--dz-m", type=float, default=5.0)
    parser.add_argument("--max-active-electron-mps", type=int, default=10_000)
    parser.add_argument("--max-active-photon-mps", type=int, default=10_000)
    parser.add_argument("--max-active-positron-mps", type=int, default=10_000)
    parser.add_argument("--max-seed-macro-particles", type=int, default=10_000)
    parser.add_argument(
        "--seed-schedule-manifest",
        type=str,
        default="",
        help=(
            "Optional fixed weighted seed schedule manifest. When supplied, "
            "source macro-particles are emitted from the per-rate CSV schedule "
            "instead of the procedural source sampler."
        ),
    )
    parser.add_argument(
        "--seed-sampling-mode",
        choices=sorted(SEED_SAMPLING_MODES),
        default="random",
        help="Seed source sampling for the 42 m injection hemisphere.",
    )
    parser.add_argument(
        "--transport-sampling-mode",
        choices=sorted(TRANSPORT_SAMPLING_MODES),
        default="random",
        help="Transport diffusion/scattering sampling for reduced macro-particles.",
    )
    parser.add_argument(
        "--particle-escape-mode",
        choices=sorted(PARTICLE_ESCAPE_MODES),
        default="absorb",
    )
    parser.add_argument("--growth-rate-scale", type=float, default=4.5)
    parser.add_argument("--ionization-source-scale", type=float, default=0.02)
    parser.add_argument("--low-energy-cutoff-ev", type=float, default=LOW_ENERGY_REFERENCE_CUTOFF_EV)
    parser.add_argument("--column-conductivity-fraction", type=float, default=0.5)
    parser.add_argument("--conductivity-density-multiplier", type=float, default=90.0)
    parser.add_argument("--electron-mobility-m2-per-vs", type=float, default=0.0)
    parser.add_argument("--attachment-frequency-s", type=float, default=0.0)
    parser.add_argument("--attachment-time-us", type=float, default=0.0)
    parser.add_argument("--photon-yield-per-growth-electron", type=float, default=1.1)
    parser.add_argument("--photon-yield-per-path-length-m", type=float, default=1.5e-4)
    parser.add_argument("--photon-yield-density-feedback-coefficient", type=float, default=0.0)
    parser.add_argument("--photon-yield-density-feedback-scale-m3", type=float, default=1.0e15)
    parser.add_argument("--photon-yield-density-feedback-power", type=float, default=1.0)
    parser.add_argument("--low-energy-source-smoothing-m", type=float, default=0.0)
    parser.add_argument(
        "--electron-energy-loss-model",
        choices=sorted(ELECTRON_ENERGY_LOSS_MODELS),
        default="none",
    )
    parser.add_argument("--estar-air-csv", type=str, default=str(DEFAULT_ESTAR_AIR_CSV))
    parser.add_argument(
        "--photon-source-spectrum-model",
        choices=sorted(PHOTON_SOURCE_SPECTRUM_MODELS),
        default="monoenergetic",
    )
    parser.add_argument(
        "--seltzer-berger-mixture-csv",
        type=str,
        default=str(DEFAULT_SELTZER_BERGER_AIR_CSV),
    )
    parser.add_argument(
        "--photon-source-angular-model",
        choices=sorted(PHOTON_SOURCE_ANGULAR_MODELS),
        default="forward",
    )
    parser.add_argument("--photon-spectrum-bin-count", type=int, default=8)
    parser.add_argument("--photon-spectrum-min-energy-ev", type=float, default=1_000.0)
    parser.add_argument(
        "--photon-attenuation-model",
        choices=sorted(PHOTON_ATTENUATION_MODELS),
        default="fixed",
    )
    parser.add_argument("--xcom-air-csv", type=str, default=str(DEFAULT_XCOM_AIR_CSV))
    parser.add_argument("--photon-interaction-angular-bins", type=int, default=80)
    parser.add_argument("--radial-diffusion-sqrt-m", type=float, default=2.8)
    parser.add_argument(
        "--enable-electron-multiple-scattering",
        action="store_true",
        help="Opt into Highland RMS electron direction scattering in the reduced transport.",
    )
    parser.add_argument(
        "--electron-scattering-radiation-length-g-cm2",
        type=float,
        default=DRY_AIR_RADIATION_LENGTH_G_CM2,
    )
    parser.add_argument("--random-seed", type=int, default=24608922)
    parser.add_argument("--merge-dr-m", type=float, default=10.0)
    parser.add_argument("--merge-dz-m", type=float, default=10.0)
    parser.add_argument(
        "--merge-strategy",
        choices=sorted(MERGE_STRATEGIES),
        default="cell_moment",
    )
    parser.add_argument(
        "--particle-grid-coupling",
        choices=sorted(PARTICLE_GRID_COUPLING_MODES),
        default="nearest",
    )
    parser.add_argument("--split-weight-factor", type=float, default=0.0)
    parser.add_argument("--snapshot-rate", type=float, default=0.0)
    parser.add_argument("--snapshot-count", type=int, default=0)
    parser.add_argument("--snapshot-candidate-interval-steps", type=int, default=5)
    parser.add_argument("--snapshot-r-max-m", type=float, default=450.0)
    parser.add_argument("--snapshot-z-max-m", type=float, default=650.0)
    parser.add_argument("--rates", nargs="*", type=float)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if args.attachment_frequency_s > 0.0 and args.attachment_time_us > 0.0:
        raise ValueError(
            "Use either --attachment-frequency-s or --attachment-time-us, not both."
        )
    attachment_time_s = ReducedConfig.attachment_time_s
    if args.attachment_frequency_s > 0.0:
        attachment_time_s = 1.0 / args.attachment_frequency_s
    elif args.attachment_time_us > 0.0:
        attachment_time_s = args.attachment_time_us * 1.0e-6
    cfg = ReducedConfig(
        dt_s=args.dt_ns * 1.0e-9,
        collision_substeps=args.collision_substeps,
        dr_m=args.dr_m,
        dz_m=args.dz_m,
        max_active_electron_mps=args.max_active_electron_mps,
        max_active_photon_mps=args.max_active_photon_mps,
        max_active_positron_mps=args.max_active_positron_mps,
        max_seed_macro_particles=args.max_seed_macro_particles,
        seed_schedule_manifest=args.seed_schedule_manifest,
        seed_sampling_mode=args.seed_sampling_mode,
        transport_sampling_mode=args.transport_sampling_mode,
        particle_escape_mode=args.particle_escape_mode,
        growth_rate_scale=args.growth_rate_scale,
        ionization_source_scale=args.ionization_source_scale,
        low_energy_cutoff_eV=args.low_energy_cutoff_ev,
        column_conductivity_fraction=args.column_conductivity_fraction,
        conductivity_density_multiplier=args.conductivity_density_multiplier,
        electron_mobility_m2_per_vs=args.electron_mobility_m2_per_vs,
        attachment_time_s=attachment_time_s,
        photon_yield_per_growth_electron=args.photon_yield_per_growth_electron,
        photon_yield_per_path_length_m=args.photon_yield_per_path_length_m,
        photon_yield_density_feedback_coefficient=(
            args.photon_yield_density_feedback_coefficient
        ),
        photon_yield_density_feedback_scale_m3=(
            args.photon_yield_density_feedback_scale_m3
        ),
        photon_yield_density_feedback_power=args.photon_yield_density_feedback_power,
        low_energy_source_smoothing_m=args.low_energy_source_smoothing_m,
        electron_energy_loss_model=args.electron_energy_loss_model,
        estar_air_csv=args.estar_air_csv,
        photon_source_spectrum_model=args.photon_source_spectrum_model,
        seltzer_berger_mixture_csv=args.seltzer_berger_mixture_csv,
        photon_source_angular_model=args.photon_source_angular_model,
        photon_spectrum_bin_count=args.photon_spectrum_bin_count,
        photon_spectrum_min_energy_eV=args.photon_spectrum_min_energy_ev,
        photon_attenuation_model=args.photon_attenuation_model,
        xcom_air_csv=args.xcom_air_csv,
        photon_interaction_angular_bins=args.photon_interaction_angular_bins,
        radial_diffusion_sqrt_m=args.radial_diffusion_sqrt_m,
        enable_electron_multiple_scattering=args.enable_electron_multiple_scattering,
        electron_scattering_radiation_length_g_cm2=(
            args.electron_scattering_radiation_length_g_cm2
        ),
        random_seed=args.random_seed,
        merge_dr_m=args.merge_dr_m,
        merge_dz_m=args.merge_dz_m,
        merge_strategy=args.merge_strategy,
        particle_grid_coupling=args.particle_grid_coupling,
        split_weight_factor=args.split_weight_factor,
        snapshot_rate_per_s=args.snapshot_rate,
        snapshot_count=args.snapshot_count,
        snapshot_candidate_interval_steps=args.snapshot_candidate_interval_steps,
        snapshot_r_max_m=args.snapshot_r_max_m,
        snapshot_z_max_m=args.snapshot_z_max_m,
    )
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    rates = args.rates if args.rates else injection_rates()
    cases = []
    for rate in rates:
        print(f"Running reduced RZ rate {rate:.2e} s^-1")
        sim = ReducedRZSimulation(cfg, rate)
        case = sim.run()
        cases.append(case)
        save_case_outputs(out, case, cfg, strongest=(rate == max(rates)))
    target_bands = load_target_bands(args.target_json)
    write_scan_summary(out, cases, cfg, target_bands)
    make_plots(out, cases, cfg, target_bands)
    print(f"Wrote reduced RZ outputs to {out}")


if __name__ == "__main__":
    main()
