#!/usr/bin/env python3
"""Standalone smoke checks for the smooth RREA cloud-current closure math."""

from __future__ import annotations

import math

import numpy as np


def gaussian_weight(
    r: np.ndarray,
    z: np.ndarray,
    radius_m: float,
    z_min_m: float,
    z_max_m: float,
) -> np.ndarray:
    sigma_r = max(radius_m, 1.0e-12)
    sigma_z = max(0.5 * (z_max_m - z_min_m), sigma_r, 1.0e-12)
    z0 = 0.5 * (z_min_m + z_max_m)
    exponent = -0.5 * ((r / sigma_r) ** 2 + ((z - z0) / sigma_z) ** 2)
    return np.exp(np.maximum(exponent, -80.0))


def smooth2d(values: np.ndarray, passes: int = 3) -> np.ndarray:
    out = np.array(values, dtype=float, copy=True)
    for _ in range(max(0, passes)):
        padded = np.pad(out, ((1, 1), (1, 1)), mode="edge")
        out = (
            0.50 * padded[1:-1, 1:-1]
            + 0.125 * padded[1:-1, :-2]
            + 0.125 * padded[1:-1, 2:]
            + 0.125 * padded[:-2, 1:-1]
            + 0.125 * padded[2:, 1:-1]
        )
    return out


def build_weights(
    sigma: np.ndarray,
    n_pos: np.ndarray,
    r: np.ndarray,
    z: np.ndarray,
    volume: np.ndarray,
    *,
    radius_m: float = 42.0,
    z_min_m: float = 3000.0,
    z_max_m: float = 3400.0,
    min_carrier_volume_fraction: float = 1.0e-4,
) -> tuple[np.ndarray, str, bool]:
    g = gaussian_weight(r, z, radius_m, z_min_m, z_max_m)
    g_eff = (np.sum(g * volume) ** 2) / max(np.sum(g * g * volume), 1.0e-300)
    threshold = min_carrier_volume_fraction * g_eff

    def candidate(raw: np.ndarray) -> tuple[bool, np.ndarray, float]:
        raw = np.maximum(np.asarray(raw, dtype=float), 0.0)
        peak = float(np.nanmax(raw)) if raw.size else 0.0
        if not math.isfinite(peak) or peak <= 0.0:
            return False, np.zeros_like(g), 0.0
        w = g * raw / peak
        eff = (np.sum(w * volume) ** 2) / max(np.sum(w * w * volume), 1.0e-300)
        return bool(eff >= threshold and np.sum(w * volume) > 0.0), w, eff

    ok, w, _ = candidate(sigma)
    if ok:
        return smooth2d(w), "sigma", False
    ok, w, _ = candidate(n_pos)
    if ok:
        return smooth2d(w), "n_pos", False
    return smooth2d(g), "gaussian_fallback", True


def apply_weighted_scale(
    field: np.ndarray,
    weight: np.ndarray,
    volume: np.ndarray,
    target_fraction: float,
) -> tuple[np.ndarray, float]:
    weight = np.maximum(np.asarray(weight, dtype=float), 0.0)
    before_sum = float(np.sum(weight * np.abs(field) * volume))
    weight_volume = float(np.sum(weight * volume))
    if weight_volume <= 0.0 or before_sum <= 0.0:
        return np.array(field, copy=True), 0.0
    current_mean = before_sum / weight_volume
    target_mean = target_fraction * current_mean
    weighted_abs_e_weight2_sum = float(np.sum(weight * weight * np.abs(field) * volume))
    if weighted_abs_e_weight2_sum <= 0.0:
        return np.array(field, copy=True), 0.0
    alpha = (target_mean - current_mean) * weight_volume / weighted_abs_e_weight2_sum
    wmax = float(np.nanmax(weight))
    if alpha < 0.0 and wmax > 0.0 and 1.0 + alpha * wmax < 0.0:
        alpha = -1.0 / wmax
    scale = np.maximum(1.0 + alpha * weight, 0.0)
    assert np.all(np.isfinite(scale))
    assert np.nanmin(scale) >= 0.0
    return field * scale, alpha


def rz_grid(nr: int = 160, nz: int = 220) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    r_edges = np.linspace(0.0, 160.0, nr + 1)
    z_edges = np.linspace(2600.0, 3800.0, nz + 1)
    r = 0.5 * (r_edges[:-1] + r_edges[1:])
    z = 0.5 * (z_edges[:-1] + z_edges[1:])
    rr, zz = np.meshgrid(r, z)
    dr = r_edges[1] - r_edges[0]
    dz = z_edges[1] - z_edges[0]
    volume = 2.0 * math.pi * np.maximum(rr, 0.5 * dr) * dr * dz
    return rr, zz, volume


def weighted_mean_fraction(
    before: np.ndarray,
    after: np.ndarray,
    weight: np.ndarray,
    volume: np.ndarray,
) -> float:
    denom = float(np.sum(weight * np.abs(before) * volume))
    return float(np.sum(weight * np.abs(after) * volume) / denom)


def assert_no_hard_radius_step(
    scale: np.ndarray,
    r: np.ndarray,
    z: np.ndarray,
    z0: float = 3200.0,
) -> None:
    row = int(np.argmin(np.abs(z[:, 0] - z0)))
    r_line = r[row]
    idx = int(np.argmin(np.abs(r_line - 42.0)))
    local_jump = abs(float(scale[row, idx + 1] - scale[row, idx]))
    assert local_jump < 0.01, f"hard radial step near 42 m: {local_jump}"


def test_uniform_sigma_recovers_target_without_hard_edge() -> None:
    r, z, volume = rz_grid()
    sigma = np.full_like(r, 2.0e-12)
    n_pos = np.zeros_like(r)
    field = -80_000.0 * (1.0 + 0.03 * (z - z.mean()) / np.ptp(z))
    weight, carrier, fallback = build_weights(sigma, n_pos, r, z, volume)
    after, _ = apply_weighted_scale(field, weight, volume, 0.97)
    frac = weighted_mean_fraction(field, after, weight, volume)
    assert carrier == "sigma"
    assert not fallback
    assert abs(frac - 0.97) < 1.0e-12
    assert_no_hard_radius_step(after / field, r, z)
    assert np.any(np.abs(after[:, r[0] > 50.0] / field[:, r[0] > 50.0] - 1.0) > 1.0e-5)


def test_localized_gaussian_sigma_is_smooth() -> None:
    r, z, volume = rz_grid()
    sigma = 1.0e-11 * np.exp(-0.5 * (r / 18.0) ** 2 - 0.5 * ((z - 3180.0) / 95.0) ** 2)
    n_pos = np.zeros_like(r)
    field = np.full_like(r, -80_000.0)
    weight, carrier, fallback = build_weights(sigma, n_pos, r, z, volume)
    after, _ = apply_weighted_scale(field, weight, volume, 0.94)
    scale = after / field
    assert carrier == "sigma"
    assert not fallback
    assert np.all(np.isfinite(scale))
    assert np.nanmin(scale) >= 0.0
    assert np.nanmin(scale) < np.nanmedian(scale)
    assert float(np.nanmax(np.abs(np.diff(scale, axis=1)))) < 0.05
    assert float(np.nanmax(np.abs(np.diff(scale, axis=0)))) < 0.05


def test_positive_ion_secondary_and_zero_fallback() -> None:
    r, z, volume = rz_grid()
    field = np.full_like(r, -80_000.0)
    sigma = np.zeros_like(r)
    n_pos = 1.0e12 * np.exp(-0.5 * (r / 20.0) ** 2 - 0.5 * ((z - 3200.0) / 120.0) ** 2)
    weight, carrier, fallback = build_weights(sigma, n_pos, r, z, volume)
    assert carrier == "n_pos"
    assert not fallback
    after, _ = apply_weighted_scale(field, weight, volume, 0.98)
    assert abs(weighted_mean_fraction(field, after, weight, volume) - 0.98) < 1.0e-12

    weight, carrier, fallback = build_weights(sigma, np.zeros_like(r), r, z, volume)
    assert carrier == "gaussian_fallback"
    assert fallback
    after, _ = apply_weighted_scale(field, weight, volume, 0.96)
    assert abs(weighted_mean_fraction(field, after, weight, volume) - 0.96) < 1.0e-12


def test_no_nan_divzero_or_negative_scale_for_extreme_target() -> None:
    r, z, volume = rz_grid()
    field = np.full_like(r, -80_000.0)
    weight, _, _ = build_weights(np.zeros_like(r), np.zeros_like(r), r, z, volume)
    after, alpha = apply_weighted_scale(field, weight, volume, 0.0)
    scale = after / field
    assert math.isfinite(alpha)
    assert np.all(np.isfinite(scale))
    assert np.nanmin(scale) >= 0.0


def main() -> None:
    test_uniform_sigma_recovers_target_without_hard_edge()
    test_localized_gaussian_sigma_is_smooth()
    test_positive_ion_secondary_and_zero_fallback()
    test_no_nan_divzero_or_negative_scale_for_extreme_target()
    print("smooth cloud-current closure smoke checks passed")


if __name__ == "__main__":
    main()
