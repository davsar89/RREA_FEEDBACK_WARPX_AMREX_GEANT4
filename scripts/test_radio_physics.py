"""Independent symmetry, causality and energy checks for radio analysis."""

from __future__ import annotations

import math

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np

from compute_rrea_em_radio import C, off_axis_fields
from compute_rrea_radio_waveform import EPS0, rc_highpass, spectral_energy_density
from plot_rrea_radio_multiband import (
    draw_scattered_overlay,
    efcm_plate_field,
    lip_vertical_field,
    shared_source_time_limits_us,
)


def _boundary_frames(nr: int = 2, nz: int = 2, count: int = 20, dt: float = 1e-8):
    frame_len = 1 + 4 * (nr + 1) + 2 * nr + nz + 2 * (nz + 1)
    frames = np.zeros((count, frame_len))
    frames[:, 0] = np.arange(count) * dt
    return frames


def test_off_axis_zero_surface_gives_zero_field() -> None:
    frames = _boundary_frames()
    times, electric, magnetic, metadata = off_axis_fields(
        frames=[tuple(row) for row in frames], nr=2, nz=2, dr=10.0, dz=10.0,
        z_lo=0.0, observer_r_m=100.0, observer_z_m=15.0,
        azimuth_samples=16, time_stride=1)
    assert times.size > 0
    assert np.array_equal(electric, np.zeros_like(electric))
    assert np.array_equal(magnetic, np.zeros_like(magnetic))
    assert metadata["surface_to_observer_delay_min_s"] >= 0.0


def test_axisymmetric_off_axis_field_respects_observer_plane_symmetry() -> None:
    nr = nz = 2
    frames = _boundary_frames(nr, nz)
    o_side_bt = 1 + 4 * (nr + 1) + 2 * nr + nz + (nz + 1)
    frames[:, o_side_bt:o_side_bt + nz + 1] = frames[:, 0, None] / 1e-8 * 1e-12
    times, electric, magnetic, _ = off_axis_fields(
        frames=[tuple(row) for row in frames], nr=nr, nz=nz,
        dr=10.0, dz=10.0, z_lo=0.0,
        observer_r_m=100.0, observer_z_m=15.0,
        azimuth_samples=32, time_stride=1)
    assert times[0] >= 80.0 / C - 1e-15
    scale_e = max(np.max(np.abs(electric)), 1e-300)
    scale_b = max(np.max(np.abs(magnetic)), 1e-300)
    assert np.max(np.abs(electric[:, 1])) < 1e-12 * scale_e
    assert np.max(np.abs(magnetic[:, (0, 2)])) < 1e-12 * scale_b


def test_off_axis_azimuth_quadrature_converges() -> None:
    nr = nz = 2
    frames = _boundary_frames(nr, nz)
    o_side_bt = 1 + 4 * (nr + 1) + 2 * nr + nz + (nz + 1)
    frames[:, o_side_bt:o_side_bt + nz + 1] = frames[:, 0, None] / 1e-8 * 1e-12
    args = dict(
        frames=[tuple(row) for row in frames], nr=nr, nz=nz,
        dr=10.0, dz=10.0, z_lo=0.0,
        observer_r_m=100.0, observer_z_m=15.0, time_stride=1)
    times128, e128, _b128, _ = off_axis_fields(azimuth_samples=128, **args)
    times256, e256, _b256, _ = off_axis_fields(azimuth_samples=256, **args)
    np.testing.assert_allclose(times128, times256, rtol=0.0, atol=1e-15)
    scale = max(float(np.max(np.linalg.norm(e256, axis=1))), 1e-300)
    assert float(np.max(np.linalg.norm(e256 - e128, axis=1))) / scale < 5e-3


def test_physical_spectral_energy_uses_unwindowed_parseval() -> None:
    dt = 2.5e-9
    pulse = np.zeros(128)
    pulse[37] = 1.0
    frequency, density = spectral_energy_density(pulse, dt, "none")
    df = frequency[1] - frequency[0]
    spectral = np.sum(density) * df
    # spectral_energy_density is one-sided and includes the mean-subtracted
    # radiation convention. Compare to that exact time-domain signal.
    y = pulse - np.mean(pulse)
    time_domain = C * 8.8541878128e-12 * np.sum(y * y) * dt
    np.testing.assert_allclose(spectral, time_domain, rtol=2e-2)


def test_nominal_instrument_highpass_has_no_dc_gain() -> None:
    signal = np.ones(1000)
    response = rc_highpass(signal, 100e-6, 1e-6)
    assert np.array_equal(response, np.zeros_like(response))


def test_shared_source_time_limits_use_union_of_records() -> None:
    limits = shared_source_time_limits_us(
        np.array([67.0, 80.0, 101.0]),
        np.array([0.0, 28.0, 100.0]),
        np.array([np.nan, 10.0, 102.0]),
    )
    assert limits == (0.0, 102.0)


def test_efcm_plate_reads_exactly_zero_at_nadir() -> None:
    # The plate reads sin(theta)cos(theta)(3N + S): for a vertical dipole at
    # nadir the null is structural (azimuthal symmetry), so it must be EXACT
    # for any current moment, not merely small.
    m = np.sin(np.linspace(0.0, 40.0, 512)) * 1.7e6
    plate = efcm_plate_field(m, 2.5e-9, 8.0e3, 0.0)
    assert np.array_equal(plate, np.zeros_like(plate))


def test_lip_field_mill_keeps_the_quasi_static_step() -> None:
    # A TGF transfers charge moment dp = integral M dt; a 50 S/s field mill
    # records the standing step 2 dp / (4 pi eps0 R^3).  Any high-pass in
    # this path (the y[0] = 0 recursion) would decay the step to zero, so the
    # pin is the closed-form late-time value, held flat.
    dt, r_m = 1.0e-6, 8.0e3
    m = np.zeros(4096)
    m[100:200] = 3.0e5
    lip = lip_vertical_field(m, dt, r_m, 0.0)
    dp = float(np.trapezoid(m, dx=dt))
    expected = 2.0 * dp / (4.0 * math.pi * EPS0 * r_m**3)
    assert abs(lip[-1] - expected) < 1e-6 * abs(expected)
    assert abs(lip[-1] - lip[3000]) < 1e-9 * abs(expected)


def test_scattered_overlay_lives_on_shifted_arrival_axis() -> None:
    # Draw CloudScat on its own absolute-arrival grid shifted by the geometric
    # delay, without resampling to the reduced timeline.
    fig, ax = plt.subplots()
    try:
        t_s = np.linspace(0.0, 400e-6, 137)  # != any reduced-timeline length
        flux = np.exp(-0.5 * ((t_s - 150e-6) / 40e-6) ** 2)
        scattered = {"t_s": t_s, "irr337_lo": flux, "irr337_hi": 2.0 * flux,
                     "irr777": 0.3 * flux}
        delay_us = 25.0
        fraction = draw_scattered_overlay(
            ax, scattered, (0.0, 200.0), delay_us)
        np.testing.assert_allclose(
            ax.lines[0].get_xdata(), t_s * 1e6 - delay_us)
        # Shifted Gaussian centre 125 us, sigma 40 us: mass inside [0, 200]
        # is Phi(1.875) - Phi(-3.125).
        expected = 0.5 * (math.erf(1.875 / math.sqrt(2.0))
                          - math.erf(-3.125 / math.sqrt(2.0)))
        assert abs(fraction - expected) < 5e-3
    finally:
        plt.close(fig)
