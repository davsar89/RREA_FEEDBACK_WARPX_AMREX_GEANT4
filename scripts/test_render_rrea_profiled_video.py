from __future__ import annotations

import csv
import math

import numpy as np
import pytest

from compute_rrea_radio_waveform import (
    BETA_AVALANCHE,
    C_LIGHT,
    DC_N_TGF,
    ELEMENTARY_CHARGE_C,
    EPS0,
    EXACT_JZ_COLUMNS,
    MU0,
    current_moment_series,
    dipole_field_terms,
    radiated_field,
    source_context,
    spectral_energy_density,
)
from plot_rrea_radio_multiband import (
    EFCM_FNY_SLOW_HZ,
    EFCM_TAU_FAST_S,
    EFCM_TAU_SLOW_S,
    apply_lowpass,
    butterworth_lowpass_mask,
    efcm_vertical_field,
    rc_highpass,
)
from compute_rrea_optical_emissions import (
    W_AIR_EV,
    XU_FLOOR_PH_PER_M,
    enhancement_337,
    fy337_ph_per_mev,
    quench_factor_777,
)
from render_rrea_profiled_video import (
    VIDEO_V3_ARRAYS_PER_FRAME,
    VIDEO_V3_FORMAT,
    frame_array_indices,
    lightcurve_strip_series,
    radio_waveform_series,
    require_video_v3_metadata,
)
from rrea_video_contract import parse_warp_control_points, warp_rate_us_per_s_at


@pytest.mark.parametrize(
    "spec",
    [
        "nan:1.0", "0.0:nan", "inf:1.0", "0.0:inf",
        "", "0.0", "0.0:1.0:2.0", "0.0:0.0", "0.0:-1.0", "1.0:1.0,0.0:2.0",
    ],
)
def test_warp_control_point_parser_rejects_bad_specs(spec: str) -> None:
    # Capture and render both call this single parser, so a spec cannot pass
    # capture and fail hours later at render time.
    with pytest.raises(SystemExit):
        parse_warp_control_points(spec, flag_name="--warp-spec")


def test_warp_rate_clamps_outside_and_interpolates_between_points() -> None:
    points = parse_warp_control_points("0.0:2.0,10.0:4.0", flag_name="--warp-spec")
    assert warp_rate_us_per_s_at(-5.0, points) == 2.0
    assert warp_rate_us_per_s_at(25.0, points) == 4.0
    assert warp_rate_us_per_s_at(5.0, points) == pytest.approx(3.0)


def v3_metadata() -> dict[str, object]:
    return {
        "format": VIDEO_V3_FORMAT,
        "arrays_per_frame": list(VIDEO_V3_ARRAYS_PER_FRAME),
    }


def write_reduced_csv(
    path,
    *,
    include_exact_currents: bool = True,
    omitted_column: str | None = None,
    malformed_column: str | None = None,
) -> None:
    fields = [
        "step",
        "time_s",
        "N_kinetic_e_ge_1MeV_real",
        "N_kinetic_e_real",
        "N_positron_real",
    ]
    if include_exact_currents:
        fields.extend(column for column in EXACT_JZ_COLUMNS if column != omitted_column)
    rows = [
        {
            "step": "0",
            "time_s": "0",
            "N_kinetic_e_ge_1MeV_real": "10",
            "N_kinetic_e_real": "12",
            "N_positron_real": "1",
            "global_jz_kinetic_e_A_m": "-10",
            "global_jz_kinetic_e_ge_1MeV_A_m": "-6",
            "global_jz_positron_A_m": "1",
            "global_jz_fluid_A_m": "-2",
        },
        {
            "step": "1",
            "time_s": "1e-6",
            "N_kinetic_e_ge_1MeV_real": "999",
            "N_kinetic_e_real": "999",
            "N_positron_real": "999",
            "global_jz_kinetic_e_A_m": "-999",
            "global_jz_kinetic_e_ge_1MeV_A_m": "-999",
            "global_jz_positron_A_m": "999",
            "global_jz_fluid_A_m": "-999",
        },
        {
            "step": "1",
            "time_s": "1e-6",
            "N_kinetic_e_ge_1MeV_real": "20",
            "N_kinetic_e_real": "24",
            "N_positron_real": "2",
            "global_jz_kinetic_e_A_m": "-20",
            "global_jz_kinetic_e_ge_1MeV_A_m": "-12",
            "global_jz_positron_A_m": "2",
            "global_jz_fluid_A_m": "-3",
        },
        {
            "step": "2",
            "time_s": "2e-6",
            "N_kinetic_e_ge_1MeV_real": "30",
            "N_kinetic_e_real": "36",
            "N_positron_real": "3",
            "global_jz_kinetic_e_A_m": "-30",
            "global_jz_kinetic_e_ge_1MeV_A_m": "-18",
            "global_jz_positron_A_m": "3",
            "global_jz_fluid_A_m": "-4",
        },
    ]
    if malformed_column is not None:
        rows[-1][malformed_column] = "not-a-number"
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def test_video_v3_metadata_is_exact() -> None:
    assert require_video_v3_metadata(v3_metadata()) == VIDEO_V3_ARRAYS_PER_FRAME

    with pytest.raises(SystemExit, match="requires format"):
        require_video_v3_metadata({"arrays_per_frame": list(VIDEO_V3_ARRAYS_PER_FRAME)})

    damaged = v3_metadata()
    damaged["arrays_per_frame"] = list(VIDEO_V3_ARRAYS_PER_FRAME[:3])
    with pytest.raises(SystemExit, match="exact video-v3 five-array order"):
        require_video_v3_metadata(damaged)


def test_frame_indices_reject_non_v3_tensor() -> None:
    frames = np.zeros((2, len(VIDEO_V3_ARRAYS_PER_FRAME), 4, 3))
    indices = frame_array_indices(v3_metadata(), frames)
    assert indices == {"electron": 0, "positive_ion": 1, "field": 2}

    with pytest.raises(SystemExit, match="frame tensor"):
        frame_array_indices(v3_metadata(), frames[:, :3])


def test_exact_current_series_uses_last_restart_row(tmp_path) -> None:
    write_reduced_csv(tmp_path / "rrea_reduced.csv")

    series = current_moment_series(tmp_path)

    np.testing.assert_allclose(series["t_s"], [0.0, 1.0e-6, 2.0e-6])
    np.testing.assert_allclose(series["m_moment"], [-11.0, -21.0, -31.0])
    np.testing.assert_allclose(series["components"]["kinetic_e"], [-10.0, -20.0, -30.0])
    np.testing.assert_allclose(series["n_ge1MeV"], [10.0, 20.0, 30.0])
    assert "mode" not in series


@pytest.mark.parametrize("column", EXACT_JZ_COLUMNS)
def test_exact_current_series_rejects_each_missing_column(tmp_path, column: str) -> None:
    write_reduced_csv(tmp_path / "rrea_reduced.csv", omitted_column=column)

    with pytest.raises(SystemExit, match="missing required exact current-moment columns"):
        current_moment_series(tmp_path)


@pytest.mark.parametrize("column", EXACT_JZ_COLUMNS)
def test_exact_current_series_rejects_each_malformed_column(tmp_path, column: str) -> None:
    write_reduced_csv(tmp_path / "rrea_reduced.csv", malformed_column=column)

    with pytest.raises(SystemExit, match="missing, malformed, or non-finite"):
        current_moment_series(tmp_path)


def write_particle_moments_csv(
    path,
    *,
    rms_r_m: float = 300.0,
    rms_z_m: float = 1000.0,
    span_z_m: float = 4000.0,
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["energetic_weight", "energetic_macro_count", "rms_r_m",
                        "rms_z_m", "min_z_m", "max_z_m"],
        )
        writer.writeheader()
        # A zero-weight frame (skipped) then the peak frame that sets geometry.
        writer.writerow(dict.fromkeys(writer.fieldnames, "0"))
        writer.writerow({
            "energetic_weight": "1e12",
            "energetic_macro_count": "1000",
            "rms_r_m": repr(rms_r_m),
            "rms_z_m": repr(rms_z_m),
            "min_z_m": "0",
            "max_z_m": repr(span_z_m),
        })


def test_radiated_field_is_the_dipole_primitive_radiation_term() -> None:
    dt = 1e-7
    m = np.sin(2.0 * np.pi * 5e4 * np.arange(0.0, 1e-4, dt))
    terms = dipole_field_terms(m, dt, 100e3, np.pi / 2.0, 2.0)

    analytic = 2.0 * MU0 / (4.0 * np.pi * 100e3) * np.gradient(m, dt)
    np.testing.assert_allclose(terms["e_theta_radiation"], analytic, rtol=1e-12)
    np.testing.assert_allclose(
        radiated_field(m, dt, 100e3, np.pi / 2.0, 2.0), analytic, rtol=1e-12
    )
    # The charge moment is a trapezoid from zero, not a cumulative sum: an
    # offset here would ramp the EFCM slow channel.
    assert terms["p_moment"][0] == 0.0
    np.testing.assert_allclose(
        terms["p_moment"][1], 0.5 * (m[0] + m[1]) * dt, rtol=1e-12
    )


@pytest.mark.parametrize("zenith_deg", [0.0, 90.0])
def test_efcm_projection_collapses_to_the_documented_special_cases(
    zenith_deg: float,
) -> None:
    dt = 1e-7
    m = np.linspace(0.0, 1.0, 501)
    zenith = math.radians(zenith_deg)
    terms = dipole_field_terms(m, dt, 8e3, zenith)

    e_z = efcm_vertical_field(m, dt, 8e3, zenith)

    if zenith_deg == 0.0:  # overhead: E_z is E_r, radiation exactly zero
        np.testing.assert_allclose(
            e_z, terms["e_r_static"] + terms["e_r_induction"], rtol=1e-12
        )
        assert np.all(terms["e_theta_radiation"] == 0.0)
    else:  # broadside: E_z = -E_theta, as the ground-receiver panels state
        np.testing.assert_allclose(
            e_z,
            -(terms["e_theta_static"] + terms["e_theta_induction"]
              + terms["e_theta_radiation"]),
            rtol=1e-12,
        )


def test_source_context_smearing_carries_the_beaming_factor(tmp_path) -> None:
    write_reduced_csv(tmp_path / "rrea_reduced.csv")
    write_particle_moments_csv(tmp_path / "rrea_video" / "particle_moments.csv")
    series = current_moment_series(tmp_path)

    overhead = source_context(series, 8e3, 0.0)
    broadside = source_context(series, 100e3, math.pi / 2.0)

    # Axial smearing is compressed by (1 - beta cos theta) because the
    # avalanche moves toward an overhead observer at 0.89c (D&C eqs 18-19);
    # broadside keeps the transverse term alone.
    assert overhead["smear_s"] == pytest.approx(
        4000.0 * (1.0 - BETA_AVALANCHE) / C_LIGHT, rel=1e-12
    )
    assert broadside["smear_s"] == pytest.approx(600.0 / C_LIGHT, rel=1e-12)
    assert overhead["corner_hz"] == pytest.approx(
        1.0 / (2.0 * math.pi * overhead["smear_s"]), rel=1e-12
    )
    # (L/R)^2 is order unity for an aircraft standoff comparable to the span.
    assert overhead["dipole_error"] == pytest.approx((4000.0 / 8e3) ** 2)
    assert broadside["dipole_error"] == pytest.approx((4000.0 / 100e3) ** 2)


def test_source_context_recovers_the_runaway_count(tmp_path) -> None:
    write_reduced_csv(tmp_path / "rrea_reduced.csv")
    write_particle_moments_csv(tmp_path / "rrea_video" / "particle_moments.csv")
    series = current_moment_series(tmp_path)

    context = source_context(series, 100e3, math.pi / 2.0)

    # Inverting D&C eq B2, I_re = e v N_re, on the fixture's peak >= 1 MeV
    # moment (deduped: -6, -12, -18 A*m).
    n_expected = 18.0 / (ELEMENTARY_CHARGE_C * BETA_AVALANCHE * C_LIGHT)
    assert context["n_re"] == pytest.approx(n_expected, rel=1e-12)
    assert context["n_re_ratio"] == pytest.approx(n_expected / DC_N_TGF, rel=1e-12)
    assert context["omega_m"] == pytest.approx(
        math.sqrt(2.0 * math.pi) * 1000.0 * n_expected, rel=1e-12
    )
    # Fluid share of |M| at its peak: -4 of the fixture's last-row -31 A*m.
    assert context["fluid_fraction"] == pytest.approx(4.0 / 31.0)


def test_spectral_energy_density_obeys_parseval() -> None:
    dt = 1e-7
    e_field = 2.0 * np.sin(2.0 * np.pi * 4e4 * np.arange(0.0, 1e-3, dt))

    freq, phi = spectral_energy_density(e_field, dt, "none")

    assert float(np.sum(phi) * (freq[1] - freq[0])) == pytest.approx(
        float(C_LIGHT * EPS0 * np.sum((e_field - np.mean(e_field)) ** 2) * dt),
        rel=1e-6,
    )


def test_renderer_radio_label_reports_the_point_source_corner(tmp_path) -> None:
    write_reduced_csv(tmp_path / "rrea_reduced.csv")
    write_particle_moments_csv(tmp_path / "rrea_video" / "particle_moments.csv")

    _, field_v_m, label = radio_waveform_series(tmp_path)

    assert np.all(np.isfinite(field_v_m))
    assert "point-source corner" in label


def test_renderer_lightcurve_does_not_require_radio_current_columns(tmp_path) -> None:
    write_reduced_csv(tmp_path / "rrea_reduced.csv", include_exact_currents=False)

    result = lightcurve_strip_series(tmp_path)

    assert result is not None
    time_us, population, _label = result
    np.testing.assert_allclose(time_us, [0.0, 1.0, 2.0])
    np.testing.assert_allclose(population, [10.0, 20.0, 30.0])


# --- EFCM instrument-model closures migrated from the retired --self-test
# harnesses (2026-07-26): every reference below is analytic, not a replay ---


def test_efcm_rc_step_response_matches_discrete_and_continuous_forms() -> None:
    dt = 125e-9
    tau = EFCM_TAU_FAST_S
    n = 20000
    x = np.zeros(n)
    x[100:] = 1.0
    y = rc_highpass(x, tau, dt)
    t_rel = (np.arange(n) - 100) * dt
    alpha = tau / (tau + dt)
    y_disc = np.where(t_rel >= 0, alpha ** (t_rel / dt + 1), 0.0)
    assert float(np.max(np.abs(y - y_disc))) < 1e-12
    assert float(np.max(np.abs(y[100:] - np.exp(-t_rel[100:] / tau)))) < 2.0 * dt / tau


@pytest.mark.parametrize(
    ("tau_c", "freqs"),
    [
        (EFCM_TAU_SLOW_S, (0.3, 1.061, 10.0, 1000.0)),
        (EFCM_TAU_FAST_S, (300.0, 1591.5, 1e4, 1e5)),
    ],
)
def test_efcm_rc_gain_matches_the_analytic_transfer_magnitude(tau_c, freqs) -> None:
    for f in freqs:
        dt_s = min(1.0 / (f * 200.0), tau_c / 50.0)
        n = int(40.0 / (f * dt_s))
        t = np.arange(n) * dt_s
        yf = rc_highpass(np.sin(2 * math.pi * f * t), tau_c, dt_s)
        tail = yf[int(0.75 * n):]
        gain = 0.5 * (float(np.max(tail)) - float(np.min(tail)))
        w = 2 * math.pi * f * tau_c
        gain_th = w / math.sqrt(1.0 + w * w)
        assert abs(gain - gain_th) / gain_th < 0.02


def test_derivative_commutes_with_the_rc_response() -> None:
    # d/dt and the RC response are both LTI, so they commute: the plotted
    # derivative may be taken after filtering. Interior only -- np.gradient
    # is one-sided at the two end samples.
    dt = 125e-9
    t = np.arange(0.0, 400e-6, dt)
    sig = np.exp(-((t - 2e-4) ** 2) / (2.0 * (2e-5) ** 2))
    lhs = np.gradient(rc_highpass(sig, EFCM_TAU_FAST_S, dt), dt)
    rhs = rc_highpass(np.gradient(sig, dt), EFCM_TAU_FAST_S, dt)
    assert float(np.max(np.abs(lhs[1:-1] - rhs[1:-1])) / np.max(np.abs(rhs))) < 1e-10


def test_on_axis_dipole_formula_converges_quadratically() -> None:
    # 2p/(4 pi eps0 R^3) vs two point charges: error must shrink as (L/R)^2.
    eps0 = 8.8541878128e-12
    R = 7800.0
    for L in (10.0, 100.0, 1000.0):
        e_formula = 2.0 * L / (4.0 * math.pi * eps0 * R**3)
        e_exact = (1.0 / (R - L / 2) ** 2 - 1.0 / (R + L / 2) ** 2) / (
            4.0 * math.pi * eps0
        )
        assert abs(e_formula - e_exact) / e_exact < 1.5 * (L / R) ** 2 + 1e-9


def test_slow_channel_droop_stays_small_over_a_1ms_record() -> None:
    dt = 125e-9
    t = np.arange(0.0, 1e-3, dt)
    xs = 3.0 * (1.0 - np.exp(-t / 50e-6))
    ys = rc_highpass(xs, EFCM_TAU_SLOW_S, dt)
    assert float(np.max(np.abs(ys - xs)) / np.max(np.abs(xs))) < 0.01


def test_lowpass_mask_pins_dc_and_nyquist() -> None:
    dt = 125e-9
    freq = np.fft.rfftfreq(4096, dt)
    h = butterworth_lowpass_mask(freq, EFCM_FNY_SLOW_HZ)
    assert h[0] == 1.0  # unity at DC: no mean subtraction
    h_at_ny = float(
        butterworth_lowpass_mask(np.array([EFCM_FNY_SLOW_HZ]), EFCM_FNY_SLOW_HZ)[0]
    )
    assert abs(h_at_ny - 1.0 / math.sqrt(2.0)) < 1e-12


def test_padded_lowpass_passes_a_drift_without_wrap_spikes() -> None:
    # A slow drift ends far from where it starts (like the slow channel);
    # unpadded circular filtering would add ~0.5 edge spikes.
    dt = 125e-9
    ramp = np.linspace(0.0, -1.0, 8000)
    filt = apply_lowpass(ramp, EFCM_FNY_SLOW_HZ, dt)
    assert float(np.max(np.abs(filt - ramp))) < 1e-3


def test_optical_yield_chain_reproduces_the_closed_forms() -> None:
    # Gaussian ion-pair rate; totals must reproduce the closed-form product.
    t = np.linspace(0.0, 100e-6, 2001)
    rate = 1e24 * np.exp(-0.5 * ((t - 50e-6) / 5e-6) ** 2)
    pairs_total = np.trapezoid(rate, t)
    dep_mev_s = rate * W_AIR_EV * 1e-6
    fy = fy337_ph_per_mev(np.full_like(t, 250.0), np.full_like(t, 220.0))
    photons = np.trapezoid(dep_mev_s * fy, t)
    expected = pairs_total * W_AIR_EV * 1e-6 * fy[0]
    assert abs(photons / expected - 1.0) < 1e-9
    # AIRFLY P' ~ T^0.86 (alpha_337 = -0.36), not the refuted sqrt(T): at 9 km
    # this must quench ~8% harder than the alpha = 0 convention would.
    assert abs(fy337_ph_per_mev(np.array([308.0]), np.array([230.0]))[0] - 14.53) < 0.05
    assert abs(XU_FLOOR_PH_PER_M - 3.479) < 0.005
    f = enhancement_337(np.array([0.0, 16.0, 69.9, 500.0]))
    assert abs(f[0] - 1.0) < 1e-12
    assert abs(f[1] - 6.2 / XU_FLOOR_PH_PER_M) < 1e-9
    assert abs(f[2] - f[3]) < 1e-12  # clamp at the last anchor
    grid = enhancement_337(np.linspace(0.0, 69.9, 700))
    assert np.all(np.diff(grid) >= -1e-12)  # monotone over the anchored range
    # Jensen demo pinned: mixtures beat f(mean) by >2x here, which is WHY
    # r337_hi is an estimate rather than an upper bound.
    f_mix = 0.5 * (
        enhancement_337(np.array([0.0]))[0] + enhancement_337(np.array([69.9]))[0]
    )
    assert f_mix > 2.0 * enhancement_337(np.array([0.5 * 69.9]))[0]
    q = quench_factor_777(np.array([2.5e25]))[0]
    assert 1e-3 < q < 4e-3  # ground-level quenching ~2e-3
