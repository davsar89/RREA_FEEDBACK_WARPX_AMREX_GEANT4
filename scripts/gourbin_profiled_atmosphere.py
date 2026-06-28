#!/usr/bin/env python3
"""Shared helpers for profiled-atmosphere Gourbin/WarpX runs."""

from __future__ import annotations

import csv
import hashlib
import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_FIELD_PROFILE = ROOT / "EFIELD_profile/digitized_efield_profile.csv"
DEFAULT_DENSITY_PROFILE = ROOT / "EFIELD_profile/rrea_threshold_NRLMSISE00_gulf_284kVpm.csv"
ALTITUDE_AT_Z0_M = 9000.0
DOMAIN_RADIUS_M = 1200.0
DOMAIN_HEIGHT_M = 7000.0
SOURCE_RADIUS_M = 42.0
SEED_ENERGY_EV = 1.0e6
SEED_UZ = 2.78272533713840575
FINAL_TIME_S = 1.67e-6
DT_S = 2.5e-9
C_LIGHT_M_S = 299_792_458.0
RREA_AVALANCHE_NUMERATOR_KV = 7300.0
RREA_THRESHOLD_STP_KV_PER_M = 284.0
DEFAULT_RUNTIME_SAFETY_FACTOR = 1.25
DEFAULT_PROFILE_OVERSHOOT_M = 100.0
DEFAULT_PROFILE_PROPAGATION_SPEED_FRACTION = 0.9


@dataclass(frozen=True)
class Profile:
    path: Path
    altitude_m: list[float]
    values: list[float]
    value_column: str
    sha256: str

    @property
    def max_abs(self) -> float:
        return max(abs(value) for value in self.values)

    def interpolate(self, altitude_m: float) -> float:
        if altitude_m < self.altitude_m[0] or altitude_m > self.altitude_m[-1]:
            raise ValueError(
                f"altitude {altitude_m:.6g} m outside {self.path} range "
                f"[{self.altitude_m[0]:.6g}, {self.altitude_m[-1]:.6g}] m"
            )
        lo = 0
        hi = len(self.altitude_m) - 1
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if self.altitude_m[mid] <= altitude_m:
                lo = mid
            else:
                hi = mid
        span = self.altitude_m[hi] - self.altitude_m[lo]
        if span <= 0:
            return self.values[lo]
        t = (altitude_m - self.altitude_m[lo]) / span
        return (1.0 - t) * self.values[lo] + t * self.values[hi]

    def interpolate_zero_outside(self, altitude_m: float) -> float:
        if altitude_m < self.altitude_m[0] or altitude_m > self.altitude_m[-1]:
            return 0.0
        return self.interpolate(altitude_m)


@dataclass(frozen=True)
class AboveThresholdRegion:
    bottom_altitude_m: float
    top_altitude_m: float
    injection_altitude_m: float
    injection_z_m: float
    width_m: float
    e0_peak_v_per_m: float
    field_at_injection_v_per_m: float
    threshold_at_injection_v_per_m: float
    density_ratio_at_injection: float


@dataclass(frozen=True)
class ProfiledRuntimePlan:
    stop_time_s: float
    max_step: int
    dt_s: float
    runtime_safety_factor: float
    overshoot_m: float
    propagation_speed_fraction_c: float
    propagation_distance_m: float
    injection_to_top_distance_m: float
    light_speed_transit_time_s: float
    expected_reachable_altitude_m: float
    propagation_end_altitude_m: float


@dataclass(frozen=True)
class AvalancheEstimate:
    predicted_avalanche_lengths: float
    predicted_multiplication: float | None
    predicted_multiplication_log: float
    integration_step_m: float
    integrated_distance_m: float
    max_field_to_threshold_ratio: float
    min_field_to_threshold_ratio: float
    runaway_threshold_stp_kv_per_m: float


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_profile(
    path: Path,
    *,
    altitude_column: str,
    value_column: str,
    altitude_scale: float,
    value_scale: float,
    require_positive_values: bool = False,
) -> Profile:
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise ValueError(f"missing CSV header: {path}")
        for column in [altitude_column, value_column]:
            if column not in reader.fieldnames:
                raise ValueError(f"missing column {column!r} in {path}")
        altitude_m: list[float] = []
        values: list[float] = []
        for row_number, row in enumerate(reader, start=2):
            try:
                altitude = float(row[altitude_column]) * altitude_scale
                value = float(row[value_column]) * value_scale
            except (KeyError, TypeError, ValueError) as exc:
                raise ValueError(
                    f"invalid numeric value in {path} row {row_number} "
                    f"for columns {altitude_column!r}/{value_column!r}"
                ) from exc
            if not math.isfinite(altitude) or not math.isfinite(value):
                raise ValueError(
                    f"non-finite value in {path} row {row_number} "
                    f"for columns {altitude_column!r}/{value_column!r}"
                )
            if require_positive_values and value <= 0.0:
                raise ValueError(
                    f"non-positive value in {path} row {row_number} "
                    f"for column {value_column!r}"
                )
            altitude_m.append(altitude)
            values.append(value)
    if len(altitude_m) < 2:
        raise ValueError(f"profile needs at least two rows: {path}")
    for lhs, rhs in zip(altitude_m, altitude_m[1:]):
        if rhs <= lhs:
            raise ValueError(f"profile altitudes must be sorted and unique: {path}")
    if max(abs(value) for value in values) <= 0.0:
        raise ValueError(f"profile values are all zero: {path}")
    return Profile(
        path=path,
        altitude_m=altitude_m,
        values=values,
        value_column=value_column,
        sha256=sha256_file(path),
    )


def load_field_profile(path: Path = DEFAULT_FIELD_PROFILE) -> Profile:
    return read_profile(
        path,
        altitude_column="altitude_km_MSL",
        value_column="minus_Ez_kV_per_m",
        altitude_scale=1000.0,
        value_scale=1000.0,
    )


def load_density_ratio_profile(path: Path = DEFAULT_DENSITY_PROFILE) -> Profile:
    return read_profile(
        path,
        altitude_column="altitude_km_MSL",
        value_column="neutral_number_density_ratio_to_sea_level",
        altitude_scale=1000.0,
        value_scale=1.0,
        require_positive_values=True,
    )


def load_threshold_profile(path: Path = DEFAULT_DENSITY_PROFILE) -> Profile:
    return read_profile(
        path,
        altitude_column="altitude_km_MSL",
        value_column="RREA_Eth_abs_kV_per_m",
        altitude_scale=1000.0,
        value_scale=1000.0,
        require_positive_values=True,
    )


def profiled_abs_field_v_per_m(field: Profile, e0_peak_v_per_m: float, altitude_m: float) -> float:
    return abs(e0_peak_v_per_m * field.interpolate_zero_outside(altitude_m) / field.max_abs)


def profiled_minus_ez_v_per_m(field: Profile, e0_peak_v_per_m: float, altitude_m: float) -> float:
    return e0_peak_v_per_m * field.interpolate_zero_outside(altitude_m) / field.max_abs


def estimate_runtime_for_region(
    region: AboveThresholdRegion,
    *,
    dt_s: float,
    runtime_safety_factor: float = DEFAULT_RUNTIME_SAFETY_FACTOR,
    overshoot_m: float = DEFAULT_PROFILE_OVERSHOOT_M,
    propagation_speed_fraction_c: float = DEFAULT_PROFILE_PROPAGATION_SPEED_FRACTION,
) -> ProfiledRuntimePlan:
    if dt_s <= 0.0:
        raise ValueError("dt_s must be positive")
    if runtime_safety_factor <= 0.0:
        raise ValueError("runtime_safety_factor must be positive")
    if overshoot_m < 0.0:
        raise ValueError("overshoot_m must be nonnegative")
    if propagation_speed_fraction_c <= 0.0 or propagation_speed_fraction_c > 1.0:
        raise ValueError("propagation_speed_fraction_c must be in (0, 1]")
    domain_top_altitude_m = ALTITUDE_AT_Z0_M + DOMAIN_HEIGHT_M
    propagation_end_altitude_m = min(domain_top_altitude_m, region.top_altitude_m + overshoot_m)
    injection_to_top_distance_m = max(0.0, region.top_altitude_m - region.injection_altitude_m)
    propagation_distance_m = max(0.0, propagation_end_altitude_m - region.injection_altitude_m)
    vertical_speed_m_s = C_LIGHT_M_S * propagation_speed_fraction_c
    light_speed_transit_time_s = propagation_distance_m / C_LIGHT_M_S
    stop_time_s = runtime_safety_factor * propagation_distance_m / vertical_speed_m_s
    max_step = max(1, math.ceil(stop_time_s / dt_s))
    stop_time_s = max_step * dt_s
    expected_reachable_altitude_m = region.injection_altitude_m + vertical_speed_m_s * stop_time_s
    return ProfiledRuntimePlan(
        stop_time_s=stop_time_s,
        max_step=max_step,
        dt_s=dt_s,
        runtime_safety_factor=runtime_safety_factor,
        overshoot_m=overshoot_m,
        propagation_speed_fraction_c=propagation_speed_fraction_c,
        propagation_distance_m=propagation_distance_m,
        injection_to_top_distance_m=injection_to_top_distance_m,
        light_speed_transit_time_s=light_speed_transit_time_s,
        expected_reachable_altitude_m=expected_reachable_altitude_m,
        propagation_end_altitude_m=propagation_end_altitude_m,
    )


def runtime_plan_to_dict(plan: ProfiledRuntimePlan | None) -> dict[str, float | int | None]:
    if plan is None:
        return {
            "stop_time_s": None,
            "max_step": None,
            "dt_s": None,
            "runtime_safety_factor": None,
            "overshoot_m": None,
            "propagation_speed_fraction_c": None,
            "propagation_distance_m": None,
            "injection_to_top_distance_m": None,
            "light_speed_transit_time_s": None,
            "expected_reachable_altitude_m": None,
            "propagation_end_altitude_m": None,
        }
    return {
        "stop_time_s": plan.stop_time_s,
        "max_step": plan.max_step,
        "dt_s": plan.dt_s,
        "runtime_safety_factor": plan.runtime_safety_factor,
        "overshoot_m": plan.overshoot_m,
        "propagation_speed_fraction_c": plan.propagation_speed_fraction_c,
        "propagation_distance_m": plan.propagation_distance_m,
        "injection_to_top_distance_m": plan.injection_to_top_distance_m,
        "light_speed_transit_time_s": plan.light_speed_transit_time_s,
        "expected_reachable_altitude_m": plan.expected_reachable_altitude_m,
        "propagation_end_altitude_m": plan.propagation_end_altitude_m,
    }


def estimate_integrated_avalanche_lengths(
    *,
    field: Profile,
    density_ratio: Profile,
    region: AboveThresholdRegion,
    e0_peak_v_per_m: float,
    integration_step_m: float = 1.0,
    runaway_threshold_stp_kv_per_m: float = RREA_THRESHOLD_STP_KV_PER_M,
) -> AvalancheEstimate:
    if integration_step_m <= 0.0:
        raise ValueError("integration_step_m must be positive")
    if runaway_threshold_stp_kv_per_m <= 0.0:
        raise ValueError("runaway_threshold_stp_kv_per_m must be positive")
    distance_m = max(0.0, region.top_altitude_m - region.injection_altitude_m)
    steps = max(1, math.ceil(distance_m / integration_step_m))
    predicted = 0.0
    max_ratio = 0.0
    min_ratio = math.inf
    integrated_distance = 0.0
    for index in range(steps):
        z0 = region.injection_altitude_m + index * distance_m / steps
        z1 = region.injection_altitude_m + (index + 1) * distance_m / steps
        dz = max(0.0, z1 - z0)
        altitude_m = 0.5 * (z0 + z1)
        e_kv_per_m = profiled_abs_field_v_per_m(field, e0_peak_v_per_m, altitude_m) / 1000.0
        threshold_kv_per_m = runaway_threshold_stp_kv_per_m * density_ratio.interpolate(altitude_m)
        if threshold_kv_per_m > 0.0:
            ratio = e_kv_per_m / threshold_kv_per_m
            max_ratio = max(max_ratio, ratio)
            min_ratio = min(min_ratio, ratio)
        if e_kv_per_m > threshold_kv_per_m:
            predicted += dz * (e_kv_per_m - threshold_kv_per_m) / RREA_AVALANCHE_NUMERATOR_KV
            integrated_distance += dz
    multiplication = math.exp(predicted) if predicted <= 700.0 else None
    return AvalancheEstimate(
        predicted_avalanche_lengths=predicted,
        predicted_multiplication=multiplication,
        predicted_multiplication_log=predicted,
        integration_step_m=integration_step_m,
        integrated_distance_m=integrated_distance,
        max_field_to_threshold_ratio=max_ratio,
        min_field_to_threshold_ratio=min_ratio if math.isfinite(min_ratio) else math.nan,
        runaway_threshold_stp_kv_per_m=runaway_threshold_stp_kv_per_m,
    )


def avalanche_estimate_to_dict(estimate: AvalancheEstimate | None) -> dict[str, float | None]:
    if estimate is None:
        return {
            "predicted_avalanche_lengths": None,
            "predicted_multiplication": None,
            "predicted_multiplication_log": None,
            "integration_step_m": None,
            "integrated_distance_m": None,
            "max_field_to_threshold_ratio": None,
            "min_field_to_threshold_ratio": None,
            "runaway_threshold_stp_kv_per_m": None,
        }
    return {
        "predicted_avalanche_lengths": estimate.predicted_avalanche_lengths,
        "predicted_multiplication": estimate.predicted_multiplication,
        "predicted_multiplication_log": estimate.predicted_multiplication_log,
        "integration_step_m": estimate.integration_step_m,
        "integrated_distance_m": estimate.integrated_distance_m,
        "max_field_to_threshold_ratio": estimate.max_field_to_threshold_ratio,
        "min_field_to_threshold_ratio": estimate.min_field_to_threshold_ratio,
        "runaway_threshold_stp_kv_per_m": estimate.runaway_threshold_stp_kv_per_m,
    }


def find_lowest_above_threshold_region(
    *,
    e0_peak_v_per_m: float,
    field: Profile,
    threshold: Profile,
    density_ratio: Profile,
    altitude_min_m: float = ALTITUDE_AT_Z0_M,
    altitude_max_m: float = ALTITUDE_AT_Z0_M + DOMAIN_HEIGHT_M,
    scan_step_m: float = 1.0,
    injection_buffer_m: float = 50.0,
) -> AboveThresholdRegion | None:
    if e0_peak_v_per_m <= 0.0 or not math.isfinite(e0_peak_v_per_m):
        raise ValueError(f"E0 peak must be finite and positive, got {e0_peak_v_per_m!r}")
    if altitude_max_m <= altitude_min_m:
        raise ValueError(
            f"invalid altitude search range [{altitude_min_m}, {altitude_max_m}] m"
        )
    if scan_step_m <= 0.0 or not math.isfinite(scan_step_m):
        raise ValueError(f"scan_step_m must be finite and positive, got {scan_step_m!r}")
    if injection_buffer_m < 0.0 or not math.isfinite(injection_buffer_m):
        raise ValueError(
            f"injection_buffer_m must be finite and non-negative, got {injection_buffer_m!r}"
        )

    def margin(altitude_m: float) -> float:
        # Positive minus-Ez means Ez is negative, so electrons accelerate upward
        # when the seed momentum is +z.
        return profiled_minus_ez_v_per_m(field, e0_peak_v_per_m, altitude_m) - threshold.interpolate(altitude_m)

    def refine_crossing(a: float, b: float) -> float:
        fa = margin(a)
        for _ in range(48):
            mid = 0.5 * (a + b)
            fm = margin(mid)
            if (fa <= 0.0 and fm <= 0.0) or (fa >= 0.0 and fm >= 0.0):
                a = mid
                fa = fm
            else:
                b = mid
        return 0.5 * (a + b)

    n = max(1, int(math.ceil((altitude_max_m - altitude_min_m) / scan_step_m)))
    samples = [altitude_min_m + (altitude_max_m - altitude_min_m) * i / n for i in range(n + 1)]
    inside = [margin(altitude) >= 0.0 for altitude in samples]
    start_index = next((index for index, value in enumerate(inside) if value), None)
    if start_index is None:
        return None
    if start_index == 0:
        bottom = altitude_min_m
    else:
        bottom = refine_crossing(samples[start_index - 1], samples[start_index])
    end_index = start_index
    while end_index + 1 < len(inside) and inside[end_index + 1]:
        end_index += 1
    if end_index + 1 == len(inside):
        top = altitude_max_m
    else:
        top = refine_crossing(samples[end_index], samples[end_index + 1])
    width = top - bottom
    injection_altitude = 0.5 * (bottom + top) if width < 100.0 else bottom + injection_buffer_m
    injection_z = injection_altitude - ALTITUDE_AT_Z0_M
    return AboveThresholdRegion(
        bottom_altitude_m=bottom,
        top_altitude_m=top,
        injection_altitude_m=injection_altitude,
        injection_z_m=injection_z,
        width_m=width,
        e0_peak_v_per_m=e0_peak_v_per_m,
        field_at_injection_v_per_m=profiled_abs_field_v_per_m(field, e0_peak_v_per_m, injection_altitude),
        threshold_at_injection_v_per_m=threshold.interpolate(injection_altitude),
        density_ratio_at_injection=density_ratio.interpolate(injection_altitude),
    )


def deterministic_source_point(index: int, macro_count: int, source_radius_m: float) -> tuple[float, float, float, float, float]:
    golden = 0.6180339887498948482
    u = (index + 0.5) / max(macro_count, 1)
    phi = 2.0 * math.pi * ((index * golden) % 1.0)
    rho = source_radius_m * math.sqrt(u)
    x = rho * math.cos(phi)
    y = rho * math.sin(phi)
    r = math.hypot(x, y)
    z_offset = source_radius_m * (1.0 - u)
    return x, y, r, z_offset, phi


def write_seed_schedule(
    path: Path,
    *,
    case_id: str,
    injection_z_m: float,
    macro_count: int,
    total_weight_real_electrons: float,
    seed_time_window_s: float = 0.0,
    source_radius_m: float = SOURCE_RADIUS_M,
    kinetic_energy_eV: float = SEED_ENERGY_EV,
    uz: float = SEED_UZ,
    source_region: str = "profiled_bottom_above_threshold_disk",
    direction_model: str = "field_aligned_positive_z",
) -> float:
    if macro_count <= 0:
        raise ValueError(f"macro_count must be positive, got {macro_count}")
    if total_weight_real_electrons <= 0.0 or not math.isfinite(total_weight_real_electrons):
        raise ValueError(
            "total_weight_real_electrons must be finite and positive, "
            f"got {total_weight_real_electrons!r}"
        )
    if seed_time_window_s < 0.0 or not math.isfinite(seed_time_window_s):
        raise ValueError(
            f"seed_time_window_s must be finite and non-negative, got {seed_time_window_s!r}"
        )
    if source_radius_m <= 0.0 or not math.isfinite(source_radius_m):
        raise ValueError(f"source_radius_m must be finite and positive, got {source_radius_m!r}")
    if kinetic_energy_eV <= 0.0 or not math.isfinite(kinetic_energy_eV):
        raise ValueError(f"kinetic_energy_eV must be finite and positive, got {kinetic_energy_eV!r}")
    if not math.isfinite(injection_z_m):
        raise ValueError(f"injection_z_m must be finite, got {injection_z_m!r}")
    if not math.isfinite(uz):
        raise ValueError(f"uz must be finite, got {uz!r}")
    path.parent.mkdir(parents=True, exist_ok=True)
    weight = total_weight_real_electrons / macro_count
    fieldnames = [
        "case_id",
        "macro_index",
        "time_s",
        "x_m",
        "y_m",
        "r_m",
        "z_m",
        "phi_rad",
        "source_radius_m",
        "kinetic_energy_eV",
        "ux",
        "uy",
        "uz",
        "weight_real_electrons",
        "represented_real_electrons",
        "species_id",
        "generation_id",
        "source_region",
        "direction_model",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for index in range(macro_count):
            x, y, r, z_offset, phi = deterministic_source_point(index, macro_count, source_radius_m)
            if seed_time_window_s > 0.0:
                time_s = seed_time_window_s * (index + 0.5) / macro_count
            else:
                time_s = 0.0
            writer.writerow(
                {
                    "case_id": case_id,
                    "macro_index": index,
                    "time_s": f"{time_s:.17e}",
                    "x_m": f"{x:.17e}",
                    "y_m": f"{y:.17e}",
                    "r_m": f"{r:.17e}",
                    "z_m": f"{injection_z_m + z_offset:.17e}",
                    "phi_rad": f"{phi:.17e}",
                    "source_radius_m": f"{source_radius_m:.17e}",
                    "kinetic_energy_eV": f"{kinetic_energy_eV:.17e}",
                    "ux": "0.0",
                    "uy": "0.0",
                    "uz": f"{uz:.17e}",
                    "weight_real_electrons": f"{weight:.17e}",
                    "represented_real_electrons": f"{weight:.17e}",
                    "species_id": "1",
                    "generation_id": "0",
                    "source_region": source_region,
                    "direction_model": direction_model,
                }
            )
    return total_weight_real_electrons


def launcher_prefix(kind: str, ranks: int, cpus_per_rank: int) -> list[str]:
    if kind == "none":
        if ranks != 1:
            raise SystemExit("--launcher=none only supports one rank")
        return []
    if kind == "srun":
        prefix = ["srun", "--kill-on-bad-exit=1", "-n", str(ranks)]
        if cpus_per_rank > 0:
            prefix.extend(["-c", str(cpus_per_rank)])
        return prefix
    if kind == "mpiexec":
        return ["mpiexec", "-n", str(ranks)]
    raise SystemExit(f"unknown launcher: {kind}")


def read_reduced(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        raise SystemExit(f"missing reduced diagnostics: {path}")
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        raise SystemExit(f"empty reduced diagnostics: {path}")
    return rows


def as_float(row: dict[str, str], key: str, default: float = math.nan) -> float:
    text = row.get(key, "")
    if text in (None, ""):
        return default
    return float(text)


def profile_metadata(field: Profile, density: Profile, threshold: Profile) -> dict[str, object]:
    return {
        "altitude_mapping": "altitude_m = 9000 + z_m",
        "domain_altitude_min_m": ALTITUDE_AT_Z0_M,
        "domain_altitude_max_m": ALTITUDE_AT_Z0_M + DOMAIN_HEIGHT_M,
        "field_profile_path": str(field.path),
        "field_profile_sha256": field.sha256,
        "field_profile_peak_abs_v_per_m": field.max_abs,
        "field_profile_zero_outside_range": True,
        "field_profile_min_altitude_m": field.altitude_m[0],
        "field_profile_max_altitude_m": field.altitude_m[-1],
        "density_profile_path": str(density.path),
        "density_profile_sha256": density.sha256,
        "threshold_profile_path": str(threshold.path),
        "threshold_profile_sha256": threshold.sha256,
    }


def region_to_dict(region: AboveThresholdRegion | None) -> dict[str, float | None]:
    if region is None:
        return {
            "bottom_altitude_m": None,
            "top_altitude_m": None,
            "injection_altitude_m": None,
            "injection_z_m": None,
            "width_m": None,
            "e0_peak_v_per_m": None,
            "field_at_injection_v_per_m": None,
            "threshold_at_injection_v_per_m": None,
            "density_ratio_at_injection": None,
        }
    return {
        "bottom_altitude_m": region.bottom_altitude_m,
        "top_altitude_m": region.top_altitude_m,
        "injection_altitude_m": region.injection_altitude_m,
        "injection_z_m": region.injection_z_m,
        "width_m": region.width_m,
        "e0_peak_v_per_m": region.e0_peak_v_per_m,
        "field_at_injection_v_per_m": region.field_at_injection_v_per_m,
        "threshold_at_injection_v_per_m": region.threshold_at_injection_v_per_m,
        "density_ratio_at_injection": region.density_ratio_at_injection,
    }


def write_json(path: Path, payload: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def ensure_profiles_cover_domain(field: Profile, density: Profile, threshold: Profile) -> None:
    domain_min = ALTITUDE_AT_Z0_M
    domain_max = ALTITUDE_AT_Z0_M + DOMAIN_HEIGHT_M
    if field.altitude_m[0] > domain_min:
        raise ValueError(
            f"{field.path} does not cover profiled domain lower altitude "
            f"{domain_min} m; field is zero only above its maximum altitude"
        )
    for profile in [density, threshold]:
        if profile.altitude_m[0] > domain_min or profile.altitude_m[-1] < domain_max:
            raise ValueError(
                f"{profile.path} does not cover profiled domain "
                f"[{domain_min}, {domain_max}] m"
            )


def format_command(command: Iterable[str]) -> str:
    return " ".join(str(part) for part in command)
