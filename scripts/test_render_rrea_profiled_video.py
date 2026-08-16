from __future__ import annotations

import csv
import json
import math
from pathlib import Path
from types import SimpleNamespace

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
    cumulative_charge_moment,
    dipole_field_terms,
    finite_source_fields,
    radiated_field,
    source_context,
    spectral_energy_density,
)
from plot_rrea_radio_multiband import (
    EFCM_CHANNELS,
    EFCM_FNY_SLOW_HZ,
    EFCM_TAU_FAST_S,
    EFCM_TAU_SLOW_S,
    apply_lowpass,
    butterworth_lowpass_mask,
    draw_lip_panel,
    efcm_plate_field,
    lip_vertical_field,
    rc_highpass,
)
from compute_rrea_optical_emissions import (
    W_AIR_EV,
    XU_FLOOR_PH_PER_M,
    enhancement_337,
    fy337_ph_per_mev,
    quench_factor_777,
)
import render_rrea_profiled_video as render_module
from render_rrea_profiled_video import (
    VIDEO_V3_ARRAYS_PER_FRAME,
    VIDEO_V3_FORMAT,
    capture_is_complete,
    field_for_panel,
    frame_array_indices,
    lightcurve_strip_series,
    radio_waveform_series,
    render_plan_to_mp4,
    require_video_v3_metadata,
    write_preview_pngs,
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


def test_capture_completeness_gates_the_cloud_scattering_default() -> None:
    # The renderer's derived cloud-scattering default (user 2026-07-27):
    # ON only when the LAST scheduled capture was written (final render);
    # a mid-run preview snapshot stays on the cheap source-rate panel.
    render_map = {
        "segments": {
            "early_dense": {"frames": [{"capture_index": 0}, {"capture_index": 1}]},
            "late": {"frames": [{"capture_index": 1}, {"capture_index": 2}]},
        }
    }
    complete = [{"capture_index": 0}, {"capture_index": 2}]
    partial = [{"capture_index": 0}, {"capture_index": 1}]
    assert capture_is_complete(render_map, complete) is True
    assert capture_is_complete(render_map, partial) is False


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
    fluid_rms: tuple[float, float] | None = None,
) -> None:
    """Write a reduced CSV fixture.

    ``fluid_rms=(rms_z_m, rms_r_m)`` adds the sigma|Ez|-weighted fluid-current
    moments that captures from the B2 engine build onward record.  It is
    OPT-IN so the default fixture keeps exercising the older-capture fallback
    path, which is still live and must not silently stop being tested.
    """
    fields = [
        "step",
        "time_s",
        "N_kinetic_e_ge_1MeV_real",
        "N_kinetic_e_real",
        "N_positron_real",
        "N_photon_real",
    ]
    if include_exact_currents:
        fields.extend(column for column in EXACT_JZ_COLUMNS if column != omitted_column)
    if fluid_rms is not None:
        fields.extend(("fluid_current_rms_z_m", "fluid_current_rms_r_m"))
    rows = [
        {
            "step": "0",
            "time_s": "0",
            "N_kinetic_e_ge_1MeV_real": "10",
            "N_photon_real": "100",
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
            "N_photon_real": "200",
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
            "N_photon_real": "300",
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
    if fluid_rms is not None:
        for row in rows:
            row["fluid_current_rms_z_m"] = repr(float(fluid_rms[0]))
            row["fluid_current_rms_r_m"] = repr(float(fluid_rms[1]))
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
    # The photon and positron grids have been captured since 5f33be8 and went
    # unread until 2026-07-30; they are indices 3 and 4 of the frozen five.
    assert indices == {
        "electron": 0, "positive_ion": 1, "field": 2, "photon": 3, "positron": 4}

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


@pytest.mark.parametrize("zenith_deg", [0.0, 45.0, 90.0])
def test_instrument_projections_collapse_to_the_documented_special_cases(
    zenith_deg: float,
) -> None:
    """The EFCM plate has TWO exact nulls; LIP owns the overhead field.

    The plate (horizontal, along heading -- Kochkin et al. 2021) reads
    sin(t)cos(t)(3N + S): zero at nadir by azimuthal symmetry AND zero at
    t = 90 deg because the equatorial dipole field is purely vertical.  The
    first version of this correction claimed the broadside plate sees
    "static + induction without radiation" -- wrong, E_r carries 2cos(t);
    this test pins the corrected physics at both nulls and at the 45 deg
    maximum, with N and S rebuilt independently of the primitive.
    """
    dt = 1e-7
    m = np.linspace(0.0, 1.0, 501)
    zenith = math.radians(zenith_deg)
    terms = dipole_field_terms(m, dt, 8e3, zenith)

    e_plate = efcm_plate_field(m, dt, 8e3, zenith)
    e_lip = lip_vertical_field(m, dt, 8e3, zenith)

    if zenith_deg in (0.0, 90.0):
        # At 0 the null is bitwise (sin(0) == 0.0); at 90 it carries the
        # cos(pi/2) ~ 6e-17 float residue, so bound it relative to the
        # field that IS there.
        assert np.max(np.abs(e_plate)) <= 1e-14 * np.max(np.abs(e_lip))
    if zenith_deg == 0.0:  # overhead: E_z is E_r, radiation exactly zero
        np.testing.assert_allclose(
            e_lip, terms["e_r_static"] + terms["e_r_induction"], rtol=1e-12
        )
        assert np.all(terms["e_theta_radiation"] == 0.0)
    elif zenith_deg == 90.0:  # broadside: E_z = -E_theta (ground panels)
        np.testing.assert_allclose(
            e_lip,
            -(terms["e_theta_static"] + terms["e_theta_induction"]
              + terms["e_theta_radiation"]),
            rtol=1e-12,
        )
    else:  # 45 deg: rebuild N and S from p/M/dM and pin both projections
        p = terms["p_moment"]
        n_bracket = (p / 8e3**3 + m / (C_LIGHT * 8e3**2)) / (
            4.0 * math.pi * EPS0)
        s_rad = MU0 * np.gradient(m, dt) / (4.0 * math.pi * 8e3)
        sc = math.sin(zenith) * math.cos(zenith)
        np.testing.assert_allclose(
            e_plate, -sc * (3.0 * n_bracket + s_rad), rtol=1e-12)
        np.testing.assert_allclose(
            e_lip,
            n_bracket * (3.0 * math.cos(zenith) ** 2 - 1.0)
            - s_rad * math.sin(zenith) ** 2,
            rtol=1e-12, atol=1e-30,
        )
        # Instrument sign: source ahead, growing positive p -> the static
        # field at the plate points BACKWARD along heading (negative).
        assert e_plate[-1] < 0.0


def test_plate_and_vertical_projections_conserve_the_field_norm() -> None:
    """plate^2 + lip^2 = e_r^2 + e_theta^2: rotation preserves the norm.

    Any future sign or factor slip in either projection breaks this for
    some angle, without the test transcribing either formula.
    """
    dt = 1e-7
    m = np.sin(2.0 * np.pi * 5e4 * np.arange(0.0, 5e-5, dt))
    for zenith in np.linspace(0.0, math.pi / 2.0, 7):
        terms = dipole_field_terms(m, dt, 8e3, zenith)
        e_r = terms["e_r_static"] + terms["e_r_induction"]
        e_theta = (terms["e_theta_static"] + terms["e_theta_induction"]
                   + terms["e_theta_radiation"])
        np.testing.assert_allclose(
            efcm_plate_field(m, dt, 8e3, zenith) ** 2
            + lip_vertical_field(m, dt, 8e3, zenith) ** 2,
            e_r**2 + e_theta**2,
            rtol=1e-10, atol=1e-40,
        )


def test_lip_step_matches_the_static_charge_moment() -> None:
    """A finished pulse leaves 2 p_end/(4 pi eps0 R^3); the panel shows it.

    The mill reads absolute field including DC, so the drawn raw curve must
    be the INPUT array -- through rc_highpass (y[0] = 0) the step would
    read zero, which is the exact mistake the LIP panel exists to avoid.
    """
    dt = 1e-7
    # Compact triangular current pulse: net charge moved, then quiet.
    m = np.zeros(600)
    m[100:200] = np.linspace(0.0, 1.0, 100)
    m[200:300] = np.linspace(1.0, 0.0, 100)
    r_m = 7.8e3
    terms = dipole_field_terms(m, dt, r_m, 0.0)
    e_lip = lip_vertical_field(m, dt, r_m, 0.0)

    step_analytic = 2.0 * terms["p_moment"][-1] / (
        4.0 * math.pi * EPS0 * r_m**3)
    assert step_analytic > 0.0
    np.testing.assert_allclose(e_lip[-1], step_analytic, rtol=1e-12)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots()
    e_static = terms["e_r_static"]
    draw_lip_panel(ax, np.arange(len(m)) * dt * 1e6, e_lip, e_static,
                   note="; test")
    raw_line = ax.get_lines()[0]
    np.testing.assert_allclose(raw_line.get_ydata(), e_lip, rtol=0.0)
    step_lines = [ln for ln in ax.get_lines()
                  if np.ptp(ln.get_ydata()) == 0.0 and len(ln.get_xdata()) == 2]
    assert step_lines and step_lines[0].get_ydata()[0] == e_static[-1]
    plt.close(fig)


def test_finite_source_fields_reduce_to_the_two_charge_pair_and_far_dipole() -> None:
    """One active bin must reproduce the point dipole at its own altitude.

    Also: the horizontal component vanishes identically on axis, and the
    bin-summed moment reproduces the input -- the conservation gate's
    contract.
    """
    dt = 1e-7
    t = np.arange(0.0, 6e-5, dt)
    m_t = np.interp(t, [0.0, 2e-5, 4e-5, 6e-5], [0.0, 1.0, 1.0, 1.0])
    nbins = 8
    z_centers = 500.0 + 1000.0 * np.arange(nbins)
    active = 3  # one bin carries all the current
    jz = np.zeros((len(t), nbins))
    jz[:, active] = m_t
    profile = {
        "time_s": t,
        "z_centers_m": z_centers,
        "jz_fluid_A_m": jz,
        "jz_kinetic_e_A_m": np.zeros_like(jz),
        "jz_positron_A_m": np.zeros_like(jz),
    }
    z0 = 9000.0
    h = 20000.0
    fs = finite_source_fields(profile, t, dt, h, 0.0, z0)

    np.testing.assert_allclose(fs["m_check"], m_t, rtol=1e-12, atol=1e-15)
    np.testing.assert_allclose(fs["e_h"], 0.0, atol=1e-30)
    r_bin = h - (z0 + z_centers[active])
    np.testing.assert_allclose(
        fs["e_z"], lip_vertical_field(m_t, dt, r_bin, 0.0), rtol=1e-12
    )
    terms = dipole_field_terms(m_t, dt, r_bin, 0.0)
    np.testing.assert_allclose(fs["e_z_static"], terms["e_r_static"],
                               rtol=1e-12)


def _two_bin_retarded_profile() -> tuple[dict, np.ndarray, float, float, float]:
    """A profile whose two bins sit at very different ranges from one observer.

    The current is nonzero from the first sample, so a bin whose retarded time
    starts late has real charge to miss.
    """
    dt = 1e-7
    t = np.arange(0.0, 6e-5, dt)
    m_t = np.full_like(t, 3.0)          # steady current from t = 0
    z_centers = np.array([500.0, 5500.0])
    jz = np.zeros((len(t), 2))
    jz[:, 0] = m_t
    jz[:, 1] = m_t
    profile = {
        "time_s": t,
        "z_centers_m": z_centers,
        "jz_fluid_A_m": jz,
        "jz_kinetic_e_A_m": np.zeros_like(jz),
        "jz_positron_A_m": np.zeros_like(jz),
    }
    return profile, t, dt, 9000.0, 20000.0


def test_retarded_window_is_what_every_bin_can_answer() -> None:
    """The authenticated window is set by the extreme bin delays, both ends.

    Outside it the per-bin interpolation is reading source the capture never
    recorded; the old behaviour held the last current, which ramps the charge
    moment linearly for as long as the axis runs.
    """
    profile, t, dt, z0, h = _two_bin_retarded_profile()
    ref = 8000.0
    fs = finite_source_fields(profile, t, dt, h, 0.0, z0, retard_ref_m=ref)

    delays = [
        ((h - (z0 + z)) - ref) / C_LIGHT for z in profile["z_centers_m"]
    ]
    lo, hi = fs["valid_interval_s"]
    assert lo == pytest.approx(t[0] + max(delays), rel=1e-12)
    assert hi == pytest.approx(t[-1] + min(delays), rel=1e-12)
    # A real window, and strictly inside the record: both ends bite.
    assert t[0] < lo < hi < t[-1]


def test_retarded_charge_moment_keeps_the_charge_that_arrived_first() -> None:
    """A near bin must carry the charge banked before its first retarded sample.

    Its retarded time starts inside the record, so integrating the SHIFTED
    current from zero throws away everything the source did before then. The
    static term wears that as a constant offset -- invisible on the EFCM
    panels, which high-pass it away, and wrong everywhere else.
    """
    profile, t, dt, z0, h = _two_bin_retarded_profile()
    ref = 8000.0
    fs = finite_source_fields(profile, t, dt, h, 0.0, z0, retard_ref_m=ref)

    # Rebuild the near bin by hand, the correct way: integrate on the SOURCE
    # axis, then interpolate p at the retarded time.  The HIGHER bin is the
    # near one -- it is closer to an observer above the source.
    near_z = profile["z_centers_m"][1]
    r_near = h - (z0 + near_z)
    delay = (r_near - ref) / C_LIGHT
    assert delay < 0.0  # nearer than the reference: its window opens late
    m_src = profile["jz_fluid_A_m"][:, 1]
    p_src = cumulative_charge_moment(m_src, dt)
    p_expected = np.interp(t - delay, t, p_src, left=0.0, right=p_src[-1])

    # The missing charge is exactly what flowed during |delay|.
    assert p_expected[0] == pytest.approx(3.0 * abs(delay), rel=1e-6)

    far_z = profile["z_centers_m"][0]
    r_far = h - (z0 + far_z)
    delay_far = (r_far - ref) / C_LIGHT
    p_far = np.interp(t - delay_far, t, p_src, left=0.0, right=p_src[-1])
    static_expected = (
        dipole_field_terms(m_src, dt, r_near, 0.0, p_moment=p_expected)[
            "e_r_static"]
        + dipole_field_terms(m_src, dt, r_far, 0.0, p_moment=p_far)[
            "e_r_static"]
    )
    lo, hi = fs["valid_interval_s"]
    inside = (t >= lo) & (t <= hi)
    np.testing.assert_allclose(
        fs["e_z_static"][inside], static_expected[inside], rtol=1e-9)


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
    # This capture predates the fluid moments, so the fluid corner stays nan
    # and the beam value is all there is -- the fallback must keep working.
    assert math.isnan(overhead["smear_fluid_s"])
    assert math.isnan(overhead["corner_fluid_hz"])


def test_fluid_corner_uses_the_current_that_carries_the_moment(tmp_path) -> None:
    """The drawn corner must come from the CONDUCTION current, not the beam.

    smear_s is built from the energetic-beam moments, but the fluid conduction
    current carries ~88% of |M| (Dwyer & Cummer 5.1), so the dominant current
    is the one to quote. The beam value is NOT a bound in a known direction --
    which of the two is larger depends on geometry, because only the beam
    carries the (1 - beta cos theta) front compression.
    """
    from compute_rrea_radio_waveform import source_smear_s

    fluid_z, fluid_r = 420.0, 2180.0
    write_reduced_csv(tmp_path / "rrea_reduced.csv", fluid_rms=(fluid_z, fluid_r))
    write_particle_moments_csv(tmp_path / "rrea_video" / "particle_moments.csv")
    series = current_moment_series(tmp_path)

    overhead = source_context(series, 8e3, 0.0)
    broadside = source_context(series, 100e3, math.pi / 2.0)

    # Same geometry and the same 2*rms convention as dipole_error_fluid, but
    # beta = 0: the conduction current flows in the channel the beam already
    # ionized and has no front of its own to outrun its retardation.
    assert overhead["smear_fluid_s"] == pytest.approx(
        source_smear_s(2.0 * fluid_z, 2.0 * fluid_r, 0.0, beta=0.0), rel=1e-12)
    # No compression at nadir means the spread is exactly the axial extent.
    assert overhead["smear_fluid_s"] == pytest.approx(
        2.0 * fluid_z / C_LIGHT, rel=1e-12)
    assert broadside["smear_fluid_s"] == pytest.approx(
        2.0 * fluid_r / C_LIGHT, rel=1e-12)
    assert overhead["corner_fluid_hz"] == pytest.approx(
        1.0 / (2.0 * math.pi * overhead["smear_fluid_s"]), rel=1e-12)

    # The beam value survives unchanged beside it: this is additive reporting,
    # not a replacement.
    assert overhead["smear_s"] == pytest.approx(
        4000.0 * (1.0 - BETA_AVALANCHE) / C_LIGHT, rel=1e-12)
    # And the ordering is geometry-dependent, which is exactly why neither
    # bounds the other: at nadir the beam's 0.89c advance shrinks its 4 km
    # span ninefold, below the uncompressed 840 m fluid extent.
    assert overhead["corner_fluid_hz"] < overhead["corner_hz"]


def test_smoothing_corner_comes_from_the_kernel_actually_applied() -> None:
    """The printed smoothing corner must describe the realized kernel.

    boxcar rounds the request to samples and then forces an odd length, so a
    0.5 us request at the production 125 ns cadence realizes as 3 taps =
    0.375 us. The figure printed 0.443/request = 886 kHz for months; the
    realized 3-tap kernel is -3 dB at 1.24 MHz, 40% higher. One owner now
    answers both "what did you apply" and "what do you call it".
    """
    from compute_rrea_radio_waveform import (
        boxcar, boxcar_corner_hz, boxcar_kernel_taps)

    dt = 1.25e-7
    assert boxcar_kernel_taps(dt, 0.5e-6, 4096) == 3
    corner = boxcar_corner_hz(dt, 3)
    assert corner == pytest.approx(1.2422e6, rel=1e-3)
    # Not the continuous 0.443/window approximation, which the label used.
    assert corner != pytest.approx(0.443 / 0.5e-6, rel=0.05)

    # The exact discrete response really is -3 dB there: for 3 taps
    # |H(f)| = |1 + 2 cos(2 pi f dt)| / 3.
    gain = abs(1.0 + 2.0 * math.cos(2.0 * math.pi * corner * dt)) / 3.0
    assert gain == pytest.approx(1.0 / math.sqrt(2.0), rel=1e-6)

    # And the kernel the label describes is the one convolved in: a constant
    # survives a moving average, so the realized tap count is what changes.
    y = np.zeros(64)
    y[32] = 1.0
    smoothed = boxcar(y, dt, 0.5e-6)
    assert int(np.count_nonzero(smoothed)) == 3

    # A request below one kernel is not smoothing, and has no corner.
    assert boxcar_kernel_taps(dt, 0.5 * dt, 4096) == 0
    assert boxcar_corner_hz(dt, 0) == math.inf


def test_beaming_compression_uses_the_signed_cosine() -> None:
    """Below the source the front RECEDES, so the spread grows, not shrinks.

    The projection is a length and takes |cos theta|, but the Dwyer-Cummer
    compression (1 - beta cos theta) takes the signed cosine. Folding the sign
    into both made a receding front look like an approaching one, shortening
    the ground spread instead of lengthening it.
    """
    from compute_rrea_radio_waveform import source_smear_s

    axial, radial = 1000.0, 0.0
    above = source_smear_s(axial, radial, math.radians(30.0))
    below = source_smear_s(axial, radial, math.radians(150.0))

    # Same |cos theta|, opposite sign: approaching compresses, receding dilates.
    assert below > above
    cos30 = math.cos(math.radians(30.0))
    assert above == pytest.approx(
        axial * cos30 * (1.0 - BETA_AVALANCHE * cos30) / C_LIGHT, rel=1e-12)
    assert below == pytest.approx(
        axial * cos30 * (1.0 + BETA_AVALANCHE * cos30) / C_LIGHT, rel=1e-12)

    # beta = 0 removes the compression entirely, in either hemisphere.
    for theta in (math.radians(30.0), math.radians(150.0)):
        assert source_smear_s(axial, radial, theta, beta=0.0) == pytest.approx(
            axial * abs(math.cos(theta)) / C_LIGHT, rel=1e-12)


def test_preferred_corner_names_the_current_it_came_from(tmp_path) -> None:
    """One owner decides which corner every consumer draws and compares against.

    The beam-derived corner was once described as bounding the true corner from
    ABOVE, on the reasoning that the conduction current is spread over the
    larger ionized track.  v14's own moments say the reverse -- at the |M| peak
    the fluid rms_z is 422 m against the beam's 3746 m, so the conduction
    current is the more COMPACT one and its corner lands HIGHER.  The beam
    value is therefore not a bound in a known direction, and consumers must not
    silently compare a band against the wrong one.
    """
    from compute_rrea_radio_waveform import preferred_corner

    write_particle_moments_csv(tmp_path / "rrea_video" / "particle_moments.csv")

    # Older capture: no fluid columns, so the beam value is all there is.
    write_reduced_csv(tmp_path / "rrea_reduced.csv")
    beam_only = source_context(current_moment_series(tmp_path), 8e3, 0.0)
    corner, smear, which = preferred_corner(beam_only)
    assert which == "beam"
    assert corner == pytest.approx(beam_only["corner_hz"], rel=1e-12)
    assert smear == pytest.approx(beam_only["smear_s"], rel=1e-12)

    # B2-or-later capture: the dominant current wins.
    write_reduced_csv(tmp_path / "rrea_reduced.csv", fluid_rms=(422.0, 2178.0))
    with_fluid = source_context(current_moment_series(tmp_path), 8e3, 0.0)
    corner, smear, which = preferred_corner(with_fluid)
    assert which == "fluid"
    assert corner == pytest.approx(with_fluid["corner_fluid_hz"], rel=1e-12)
    # The smearing must travel WITH the corner: a reader checking
    # 1/(2 pi t_smear) has to reproduce the corner printed beside it.
    assert smear == pytest.approx(with_fluid["smear_fluid_s"], rel=1e-12)
    assert corner == pytest.approx(1.0 / (2.0 * math.pi * smear), rel=1e-12)
    # And no consumer may still describe the beam value as an upper bound.
    assert "upper bound" not in with_fluid["summary"]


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


def test_video_strip_draws_the_same_slab_as_the_multiband_panel(tmp_path) -> None:
    """User 2026-08-02: the strip must be the thin slab, ALWAYS.

    It reads photon_band_series.csv -- the SAME file the figure's photon
    panel draws -- so the two deliverables cannot disagree. They did for one
    render, when the strip showed the whole-domain all-energy population:
    that differs from the slab by both an energy cut and a volume.
    """
    from extract_rrea_band_series import write_band_series

    write_reduced_csv(tmp_path / "rrea_reduced.csv")
    write_band_series(
        {
            "time_s": np.array([0.0, 1.0e-6, 2.0e-6]),
            "step": [0, 40, 80],
            "n_ge1MeV_real": np.array([0.0, 5.0e13, 7.0e13]),
            "band_altitude_m_msl": 16000.0,
            "band_half_width_m": 50.0,
            "band_r_max_m": 1000.0,
            "band_cell_count": 7,
        },
        tmp_path / "rrea_video" / "photon_band_series.csv",
    )

    _t, slab, title, y_label = lightcurve_strip_series(tmp_path)

    np.testing.assert_allclose(slab, [0.0, 5.0e13, 7.0e13])
    assert "16 km MSL" in title and "slab" in title and "slab" in y_label
    # The slab IS energy-thresholded, unlike the whole-domain photon column
    # this replaced.
    assert "1 MeV" in title


def test_video_strip_refuses_to_substitute_another_curve_for_the_slab(tmp_path) -> None:
    """No band series means NO strip -- never a different quantity drawn in
    its place, which is exactly the confusion this replaced."""
    write_reduced_csv(tmp_path / "rrea_reduced.csv")
    # Neither species falls back to the reduced CSV's whole-domain curve.
    assert lightcurve_strip_series(tmp_path) is None
    assert lightcurve_strip_series(tmp_path, "electron") is None


def test_video_strip_drops_a_band_series_that_lags_the_frames(tmp_path) -> None:
    """A series that stops short of the frames is dropped like a missing one.

    v14 rendered three videos whose top strip was frozen at t=62 us while the
    radio and optical strips ran to t=110 us: the band series is reduced from
    the frame stream by a separate script, and rendering never refreshed it.
    Ending early is the ONLY symptom, so nothing catches it by eye.  The render
    sbatch now re-reduces every time; this is the guard for every other caller.
    """
    from extract_rrea_band_series import write_band_series

    write_reduced_csv(tmp_path / "rrea_reduced.csv")
    write_band_series(
        {
            "time_s": np.array([0.0, 1.0e-6, 2.0e-6]),
            "step": [0, 40, 80],
            "n_ge1MeV_real": np.array([0.0, 5.0e13, 7.0e13]),
            "band_altitude_m_msl": 16000.0,
            "band_half_width_m": 50.0,
            "band_r_max_m": 1000.0,
            "band_cell_count": 7,
        },
        tmp_path / "rrea_video" / "photon_band_series.csv",
    )

    # Covers the frames exactly -- the state right after a re-reduction.
    assert lightcurve_strip_series(tmp_path, frames_end_s=2.0e-6) is not None
    # A live capture may write a frame between the reduction and the render;
    # a shortfall under the tolerance is that race, not staleness.
    assert lightcurve_strip_series(tmp_path, frames_end_s=2.01e-6) is not None
    # v14's actual failure, scaled: the series covers barely half the render.
    assert lightcurve_strip_series(tmp_path, frames_end_s=4.0e-6) is None
    # Omitting frames_end_s keeps the old unchecked behaviour for callers that
    # have no frames in hand (the figure path).
    assert lightcurve_strip_series(tmp_path) is not None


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


def test_cloud_source_quadrature_matches_closed_forms():
    # build_config is pure Python (no cloudscat binary), so the quadrature
    # oracle lives HERE, where CI actually runs it -- the module self_test
    # needs the pinned WSL clone and guards only the transport coupling.
    from rrea_cloud_scattering import build_config

    alt = 10e3
    # Uniform grid, constant rate: the N=5 grid where np.gradient
    # overcounted sum(Q) by exactly 1/(N-1) = 25% -- fails on the old code.
    t = np.linspace(0.0, 40e-6, 5)
    _, total = build_config(
        t, np.full_like(t, 1e12), np.full_like(t, alt), band="337")
    assert abs(total / (1e12 * 40e-6) - 1.0) < 1e-12
    # Irregular grid, constant rate: pins the endpoint halving off-uniform.
    t_irr = np.array([0.0, 1e-6, 5e-6, 40e-6])
    _, total_irr = build_config(
        t_irr, np.full_like(t_irr, 1e12), np.full_like(t_irr, alt),
        band="337")
    assert abs(total_irr / (1e12 * 40e-6) - 1.0) < 1e-12
    # Linear rate on the irregular grid: trapezoid is exact for piecewise-
    # linear integrands on ANY grid, so a wrong INTERIOR weight
    # distribution fails here even when the weight sum happens to be right.
    a, b = 2.0e11, 3.0e16
    _, total_lin = build_config(
        t_irr, a + b * t_irr, np.full_like(t_irr, alt), band="337")
    expected = a * 40e-6 + 0.5 * b * 40e-6**2
    assert abs(total_lin / expected - 1.0) < 1e-12


def test_qe_validity_matches_closed_forms():
    from compute_rrea_radio_waveform import qe_validity

    t = np.linspace(0.0, 100e-6, 11)
    tau0, big_t = 1e-5, 40e-6
    tau = tau0 * np.exp(-t / big_t)
    reduced = {"time_s": t, "min_tau_m": tau}
    geometry = {"frames": {
        "time_s": np.array([20e-6, 60e-6]),
        "span_z_m": np.array([1000.0, 4000.0]),
        "max_r_m": np.array([500.0, 500.0]),
    }}
    qe = qe_validity(reduced, geometry, 7000.0, 10000.0)
    assert qe["available"]
    l_dom = math.hypot(7000.0, 10000.0)
    want_dom = l_dom / (C_LIGHT * float(tau[-1]))
    dom = qe["metrics"]["domain"]
    assert abs(dom["max"] / want_dom - 1.0) < 1e-9
    # The LEGACY one-sided metric reproduces the historical eps_src value
    # exactly: max(span_z, max_r) over c*tau interpolated at frame times;
    # tau decays, so the later, larger frame dominates.
    tau_60 = float(np.interp(60e-6, t, tau))
    want_src = 4000.0 / (C_LIGHT * tau_60)
    legacy = qe["metrics"]["source_legacy_one_sided"]
    assert abs(legacy["max"] / want_src - 1.0) < 1e-9
    assert abs(legacy["time_of_max_s"] - 60e-6) < 1e-15
    # No metric emits a positive timing-validation claim.
    assert "collapse_timing_validated" not in qe
    assert "radio_source_timing_validated" not in qe
    for metric in qe["metrics"].values():
        assert "validated" not in metric["status"].lower()
    # The sigma==0 sentinel (1e300, finite!) must not count as data.
    sentinel = {"time_s": t, "min_tau_m": np.full_like(t, 1.0e300)}
    assert not qe_validity(sentinel, None, 7000.0, 10000.0)["available"]
    # Absent geometry degrades to dom-only, never raises.
    qe2 = qe_validity(reduced, None, 7000.0, 10000.0)
    assert qe2["available"]
    assert "source_legacy_one_sided" not in qe2["metrics"]
    assert qe2["metrics"]["domain"]["available"]


def test_qe_validity_size_sensitivities_and_statuses():
    from compute_rrea_radio_waveform import qe_validity

    t = np.array([0.0, 1e-6])
    reduced = {"time_s": t, "min_tau_m": np.array([1e-6, 1e-6])}
    # Radially dominated source: end-to-end doubles the one-sided legacy
    # metric, and the bbox diagonal follows hypot(span_z, 2*max_r).
    geometry = {"frames": {
        "time_s": t.copy(),
        "span_z_m": np.array([5.0, 5.0]),
        "max_r_m": np.array([20.0, 20.0]),
    }}
    qe = qe_validity(reduced, geometry, 1000.0, 1000.0)
    m = qe["metrics"]
    assert abs(m["source_axis_end_to_end"]["max"]
               / (2.0 * m["source_legacy_one_sided"]["max"]) - 1.0) < 1e-12
    want_bbox = math.hypot(5.0, 40.0) / (C_LIGHT * 1e-6)
    assert abs(m["source_bbox_diagonal"]["max"] / want_bbox - 1.0) < 1e-12
    # Statuses are ordering labels with sampled detection times, and the
    # overall status is the WORST available metric: c*tau = 300 m against a
    # 1414 m mesh diagonal puts the domain outside ordering while every
    # source metric stays below the warning limit.
    tiny = {"time_s": t, "min_tau_m": np.array([1.0, 1.0])}
    qe_ok = qe_validity(tiny, None, 1.0, 1.0)
    assert qe_ok["metrics"]["domain"]["status"] == "WITHIN_QE_ORDERING"
    assert math.isnan(qe_ok["metrics"]["domain"]["first_outside_sample_s"])
    assert m["domain"]["status"] == "OUTSIDE_QE_ORDERING"
    assert m["source_legacy_one_sided"]["status"] == "WITHIN_QE_ORDERING"
    assert qe["overall_status"] == "OUTSIDE_QE_ORDERING"
    assert m["domain"]["first_outside_sample_s"] == 0.0


def test_qe_validity_window_and_extrapolation():
    import pytest
    from compute_rrea_radio_waveform import qe_validity

    t = np.array([0.0, 1e-6, 2e-6])
    reduced = {
        "time_s": t,
        "min_tau_m": np.array([1.0e300, 1e-6, 0.5e-6]),
        "fluid_current_rms_r_m": np.array([5.0, 5.0, 5.0]),
        "fluid_current_rms_z_m": np.array([15.0, 15.0, 15.0]),
    }
    # The sentinel row is excluded, so the window may not reach before the
    # first USABLE sample: extrapolation is forbidden, not silently done.
    with pytest.raises(ValueError, match="without extrapolation"):
        qe_validity(reduced, None, 100.0, 100.0,
                    analysis_time_window_s=(0.0, 2e-6))
    qe = qe_validity(reduced, None, 100.0, 100.0,
                     analysis_time_window_s=(1e-6, 2e-6))
    assert qe["tau_m_min_s_in_window"] == pytest.approx(0.5e-6)
    assert qe["analysis_time_window_s"] == [1e-6, 2e-6]
    # The fluid-current scale rides the same window; 2*max(rms_r, rms_z).
    fluid = qe["metrics"]["fluid_current_rms"]
    assert fluid["max"] == pytest.approx(30.0 / (C_LIGHT * 0.5e-6))
    # Source frames outside the window (or outside tau coverage) are
    # excluded, never extrapolated onto.
    geometry = {"frames": {
        "time_s": np.array([0.5e-6, 1.5e-6, 3e-6]),
        "span_z_m": np.array([30.0, 30.0, 30.0]),
        "max_r_m": np.array([10.0, 10.0, 10.0]),
    }}
    qe_src = qe_validity(reduced, geometry, 100.0, 100.0,
                         analysis_time_window_s=(1e-6, 2e-6))
    legacy = qe_src["metrics"]["source_legacy_one_sided"]
    assert legacy["sample_count"] == 1
    assert legacy["sample_time_min_s"] == pytest.approx(1.5e-6)


def test_qe_validity_dedups_restart_frames_keep_last():
    from compute_rrea_radio_waveform import qe_validity

    t = np.array([0.0, 1e-6, 2e-6])
    reduced = {"time_s": t, "min_tau_m": np.full_like(t, 1e-6)}
    # Restart legs can repeat a frame time; keep-LAST matches the reduced
    # CSV's own dedup convention, so the overlapping stale row never wins.
    geometry = {"frames": {
        "time_s": np.array([0.0, 1e-6, 1e-6, 2e-6]),
        "span_z_m": np.array([10.0, 999.0, 20.0, 30.0]),
        "max_r_m": np.array([1.0, 1.0, 1.0, 1.0]),
    }}
    qe = qe_validity(reduced, geometry, 100.0, 100.0)
    legacy = qe["metrics"]["source_legacy_one_sided"]
    assert legacy["sample_count"] == 3
    assert legacy["max"] == pytest.approx(30.0 / (C_LIGHT * 1e-6))


def test_qe_scope_uncoverable_window_fails_closed_not_traceback():
    import pytest
    from compute_rrea_radio_waveform import (
        QE_SCOPE_WATERMARK,
        qe_scope_for_product,
    )

    # Dense series satisfying the full radio contract (count and gap floors
    # for BOTH required metrics) so only the window placement decides.
    t = 1e-6 + np.arange(41) * 1.25e-7
    series = {
        "reduced": {
            "time_s": t,
            "min_tau_m": np.full_like(t, 1.0),
            "fluid_current_rms_r_m": np.full_like(t, 5.0),
            "fluid_current_rms_z_m": np.full_like(t, 15.0),
        },
        "source_geometry": None,
        "capture_extents": {"z_max_m": 10.0, "r_max_m": 10.0},
    }
    # A window before the first usable sample is a readable fail-closed gate
    # outcome (coverage in the message), never a raw ValueError traceback.
    with pytest.raises(SystemExit, match="QE scope gate failed"):
        qe_scope_for_product(series, window_us=(0.0, 2.0))
    qe, watermark = qe_scope_for_product(
        series, window_us=(0.0, 2.0), allow_outside_scope=True
    )
    assert watermark == QE_SCOPE_WATERMARK
    assert not qe["available"]
    assert "covers" in qe["reason"]
    # A strictly interior covered window on the same series passes without a
    # watermark (interior on purpose: endpoint equality would ride float ULPs).
    qe_ok, watermark_ok = qe_scope_for_product(series, window_us=(1.1, 5.9))
    assert watermark_ok is None
    assert qe_ok["metrics"]["domain"]["status"] == "WITHIN_QE_ORDERING"
    assert qe_ok["metrics"]["fluid_current_rms"]["status"] == "WITHIN_QE_ORDERING"


def test_scope_caption_and_watermark_text():
    from compute_rrea_radio_waveform import (
        QE_SCOPE_WATERMARK,
        format_qe_scope,
        scope_caption_note,
    )

    qe = {"available": False, "reason": "capture extents unavailable"}
    assert "not quantified" in scope_caption_note(qe, None)
    # The overridden caption carries the watermark verbatim, so no consumer
    # can restate a softer status than the gate produced.
    assert QE_SCOPE_WATERMARK in scope_caption_note(qe, QE_SCOPE_WATERMARK)
    assert "UNAVAILABLE" in format_qe_scope(qe, None)


def test_qe_scope_gate_fails_closed_and_watermarks():
    import pytest
    from compute_rrea_radio_waveform import (
        QE_SCOPE_WATERMARK,
        require_qe_scope,
    )

    qe = {
        "analysis_time_window_s": [0.0, 1.0],
        "metrics": {
            "source": {
                "available": True,
                "status": "WITHIN_QE_ORDERING",
                "sample_count": 1,
                "sample_time_min_s": 0.5,
                "sample_time_max_s": 0.5,
                "max_sample_gap_s": float("inf"),
            },
        },
    }
    policy = {"source": {"min_sample_count": 2, "max_sample_gap_s": 0.2}}
    # Sparse coverage fails closed even though the status is within ordering.
    with pytest.raises(SystemExit, match="QE scope gate failed"):
        require_qe_scope(qe, sampling_policy_by_metric=policy,
                         allow_outside_scope=False)
    watermark = require_qe_scope(qe, sampling_policy_by_metric=policy,
                                 allow_outside_scope=True)
    assert watermark == QE_SCOPE_WATERMARK
    # A required metric that is absent entirely is UNAVAILABLE, never a pass.
    with pytest.raises(SystemExit, match="missing=UNAVAILABLE"):
        require_qe_scope(
            qe,
            sampling_policy_by_metric={
                "missing": {"min_sample_count": 1, "max_sample_gap_s": 1.0}},
            allow_outside_scope=False,
        )
    # A dense, within-ordering metric over the full window passes silently.
    dense = {
        "analysis_time_window_s": [0.0, 1.0],
        "metrics": {
            "source": {
                "available": True,
                "status": "WITHIN_QE_ORDERING",
                "sample_count": 11,
                "sample_time_min_s": 0.0,
                "sample_time_max_s": 1.0,
                "max_sample_gap_s": 0.1,
            },
        },
    }
    assert require_qe_scope(dense, sampling_policy_by_metric={
        "source": {"min_sample_count": 11, "max_sample_gap_s": 0.15}},
        allow_outside_scope=False) is None


def test_field_model_scope_sidecar_round_trips(tmp_path):
    import json

    from compute_rrea_radio_waveform import (
        QE_SCOPE_WATERMARK,
        qe_validity,
        write_field_model_scope,
    )

    t = np.linspace(0.0, 2e-6, 5)
    policy = {"domain": {"min_sample_count": 2, "max_sample_gap_s": 1e-6}}
    path = tmp_path / "scope" / "fig_field_model_scope.json"

    # Overridden outside-ordering artifact: watermark recorded verbatim.
    reduced = {"time_s": t, "min_tau_m": np.full_like(t, 1e-9)}
    qe = qe_validity(reduced, None, 7000.0, 10000.0)
    write_field_model_scope(path, qe, policy, QE_SCOPE_WATERMARK)
    payload = json.loads(path.read_text(encoding="utf-8"))
    assert payload["format"] == "rrea_field_model_scope_v2"
    assert payload["field_model"] == "quasi_electrostatic_conductivity_poisson"
    assert payload["qe_definition_version"] == "qe_validity_v2"
    assert payload["overall_status"] == "OUTSIDE_QE_ORDERING"
    assert payload["required_metrics"] == ["domain"]
    assert payload["override_used"] is True
    assert payload["scope_label"] == QE_SCOPE_WATERMARK
    assert payload["first_outside_sample_by_metric_s"]["domain"] == 0.0

    # Within-ordering artifact: no override, and the never-reached detection
    # time is NaN, which has no JSON spelling -- the writer nulls it rather
    # than emitting a token other JSON parsers would reject.
    quiet = {"time_s": t, "min_tau_m": np.full_like(t, 1.0)}
    qe_ok = qe_validity(quiet, None, 7000.0, 10000.0)
    write_field_model_scope(path, qe_ok, policy, None)
    payload = json.loads(path.read_text(encoding="utf-8"))
    assert payload["overall_status"] == "WITHIN_QE_ORDERING"
    assert payload["override_used"] is False
    assert payload["scope_label"] is None
    assert payload["first_outside_sample_by_metric_s"]["domain"] is None
    assert payload["metrics"]["domain"]["first_warning_sample_s"] is None


def test_deposition_weighted_enhancement_two_cell_closed_form():
    from compute_rrea_optical_emissions import (
        deposition_weighted_enhancement,
        enhancement_337,
    )

    # Two radial cells, one z row, one deposition interval.  Fields chosen
    # to land exactly on Xu anchors (16 and 46.5 Td at n = 2.5e25 m^-3).
    n_z = np.array([2.5e25])
    e_kvpm_16 = 16.0 * 1e-21 * 2.5e25 / 1e3
    e_kvpm_46 = 46.5 * 1e-21 * 2.5e25 / 1e3
    n_ion = np.array([
        [[0.0, 0.0]],
        [[3.0e9, 1.0e9]],
        [[2.0e9, 0.5e9]],  # net LOSS: clipped to zero deposition, skipped
    ])
    abs_e = np.array([
        [[e_kvpm_16, e_kvpm_46]],
        [[e_kvpm_16, e_kvpm_46]],
        [[e_kvpm_16, e_kvpm_46]],
    ])
    t = np.array([0.0, 2e-6, 4e-6])
    vol = np.array([1.0, 4.0])
    t_mid, f_local, stats = deposition_weighted_enhancement(
        n_ion, abs_e, t, vol, n_z)
    assert t_mid.shape == (1,) and abs(t_mid[0] - 1e-6) < 1e-18
    w1, w2 = 3.0e9 * 1.0, 1.0e9 * 4.0
    f16 = float(enhancement_337(np.array([16.0]))[0])
    f46 = float(enhancement_337(np.array([46.5]))[0])
    want = (w1 * f16 + w2 * f46) / (w1 + w2)
    assert abs(f_local[0] / want - 1.0) < 1e-12
    assert abs(stats["f_local_mean"] / want - 1.0) < 1e-12
    # f(<E/N>) != <f(E/N)> -- the spatial Jensen gap the three-number
    # printout isolates; log-linear f makes f(mean) sit BELOW the mixture.
    en_mean = (w1 * 16.0 + w2 * 46.5) / (w1 + w2)
    want_mean = float(enhancement_337(np.array([en_mean]))[0])
    assert abs(stats["f_of_mean_en"] / want_mean - 1.0) < 1e-12
    assert stats["f_of_mean_en"] < stats["f_local_mean"]


def test_load_current_profile_dedups_and_reads_closed_form(tmp_path):
    from compute_rrea_radio_waveform import load_current_profile

    header = ["step", "time_s", "z_lo_m", "z_hi_m", "nbins"]
    for comp in ("jz_fluid_A_m", "jz_kinetic_e_A_m", "jz_positron_A_m"):
        header += [f"{comp}_b0", f"{comp}_b1"]
    rows = [
        # step 100 appears twice (restart-leg overlap): keep-LAST wins.
        [100, 1e-6, 0.0, 7000.0, 2, 9.9, 9.9, 9.9, 9.9, 9.9, 9.9],
        [100, 1e-6, 0.0, 7000.0, 2, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0],
        [150, 1.5e-6, 0.0, 7000.0, 2, -1.0, -2.0, 0.5, 0.25, 0.0, 0.0],
    ]
    path = tmp_path / "current_profile.csv"
    path.write_text(
        ",".join(header) + "\n"
        + "\n".join(",".join(str(v) for v in row) for row in rows) + "\n")
    profile = load_current_profile(path)
    assert profile["time_s"].tolist() == [1e-6, 1.5e-6]
    assert profile["z_centers_m"].tolist() == [1750.0, 5250.0]
    assert profile["jz_fluid_A_m"].tolist() == [[1.0, 2.0], [-1.0, -2.0]]
    assert profile["jz_kinetic_e_A_m"].tolist() == [[3.0, 4.0], [0.5, 0.25]]
    assert profile["jz_positron_A_m"].tolist() == [[5.0, 6.0], [0.0, 0.0]]


def test_density_panel_sources_map_onto_real_captured_arrays() -> None:
    """Every density panel must name an array the frozen v3 format carries.

    A typo here would surface as a KeyError deep in the render loop, after the
    frame tensor has been loaded -- for a 24 GiB stream that is a long way to
    go to find out.
    """
    from render_rrea_profiled_video import DENSITY_PANELS, parse_density_panels

    frames = np.zeros((2, len(VIDEO_V3_ARRAYS_PER_FRAME), 4, 3))
    indices = frame_array_indices(v3_metadata(), frames)
    for kind, panel in DENSITY_PANELS.items():
        assert panel.source in indices, f"{kind} names a missing index key"
        assert indices[panel.source] is not None, f"{kind} has no captured array"

    assert parse_density_panels("ion") == ["ion"]
    assert parse_density_panels("photon, positron") == ["photon", "positron"]
    with pytest.raises(SystemExit, match="unknown"):
        parse_density_panels("ion,neutrino")


def test_every_density_panel_is_labelled_and_coloured_as_its_own_species() -> None:
    """No two species may share a title, a colourbar noun or a colour ramp.

    2060626 generalised the density panels onto one code path but left the
    title and colourbar strings hard-coded to the ion wording, so a default
    render drew three panels all captioned "Positive ions on AMReX mesh".
    A per-kind field can only regress by colliding, so collision is what this
    checks -- not that any particular string is present.
    """
    import matplotlib

    from render_rrea_profiled_video import DENSITY_PANELS

    for field in ("title", "quantity", "cmap"):
        values = [getattr(panel, field) for panel in DENSITY_PANELS.values()]
        assert len(set(values)) == len(values), f"density panels share a {field}: {values}"

    # The electron map is not in the dict but shares the figure, so its ramp
    # has to stay distinct from all of them too.
    assert "magma" not in {panel.cmap for panel in DENSITY_PANELS.values()}
    for panel in DENSITY_PANELS.values():
        matplotlib.colormaps[panel.cmap]  # raises KeyError on a typo


class _CountingSink:
    """Stands in for the ffmpeg stdin pipe and counts whole frames written."""

    def __init__(self, path) -> None:
        self._handle = path.open("wb")
        self.writes = 0

    def write(self, data) -> int:
        self.writes += 1
        return self._handle.write(data)

    def close(self) -> None:
        self._handle.close()


def _tiny_render_inputs(nframes: int = 3, nz: int = 6, nr: int = 8):
    """Smallest inputs that drive the real render path.

    Deliberately in-memory: render_plan_to_mp4 and write_preview_pngs take the
    frame tensor directly, so nothing here needs a capture directory or a
    137 GB stream.
    """
    rng = np.random.default_rng(20260731)
    frames = rng.uniform(
        1.0, 1.0e3, size=(nframes, len(VIDEO_V3_ARRAYS_PER_FRAME), nz, nr)
    )
    frame_meta = [
        {"time_s": str(index * 1.0e-6), "total_energetic_weight": str(1.0e9 * (index + 1))}
        for index in range(nframes)
    ]
    plan = [
        {
            "i0": index,
            "i1": index,
            "alpha": 0.0,
            "time_us": float(index),
            "n_view": 1.0e9 * (index + 1),
        }
        for index in range(nframes)
    ]
    limits = {
        "electron_log_limits": (0.0, 3.0),
        "density_log_limits": {
            "ion": (0.0, 3.0),
            "photon": (0.0, 3.0),
            "positron": (0.0, 3.0),
        },
        "field_limits": (0.0, 1.0e3),
        "fraction_limits": (0.5, 1.5),
        "delta_percent_limits": (-10.0, 10.0),
    }
    common = {
        "frames": frames,
        "frame_meta": frame_meta,
        "indices": frame_array_indices(v3_metadata(), frames),
        "r_slice": slice(0, nr),
        "extent": [0.0, 1.0, 0.0, 1.0],
        "x_label": "r (km)",
        "symmetric_radius_display": False,
        "electron_smooth_sigma": 0.0,
        "field_smooth_sigma": 0.0,
        "dpi": 40,
        "style": "default",
        "repair_field_spikes": False,
        **limits,
    }
    return plan, common


def test_render_plan_to_mp4_drives_the_real_frame_loop(tmp_path, monkeypatch) -> None:
    """The MP4 path must actually run; every other test here covers a helper.

    That gap let an in-flight ion->density rename ship three functions whose
    signatures disagreed with their bodies, so the renderer raised before
    drawing a single frame while all 45 tests stayed green.  ffmpeg is stubbed
    because the contract at risk is the Python call graph, not the encoder.
    """
    plan, common = _tiny_render_inputs()
    output_path = tmp_path / "tiny.mp4"
    sinks: list[_CountingSink] = []

    def fake_encoder(*, width, height, fps, crf, preset, output_path):
        sink = _CountingSink(output_path)
        sinks.append(sink)
        return SimpleNamespace(stdin=sink, wait=lambda: 0)

    monkeypatch.setattr(render_module, "start_ffmpeg_rawvideo", fake_encoder)
    render_plan_to_mp4(
        plan=plan,
        panels_grid=[["electron", "abs"]],
        title="tiny",
        output_path=output_path,
        fps=10,
        crf=20,
        preset="ultrafast",
        lightcurve_inset=False,
        **common,
    )
    assert sinks, "the encoder was never started"
    assert sinks[0].writes == len(plan), "one raw frame must reach ffmpeg per plan entry"
    assert output_path.stat().st_size > 0


def test_write_preview_pngs_renders_through_make_frame_plot(tmp_path) -> None:
    """Covers write_preview_pngs and, through it, make_frame_plot."""
    _plan, common = _tiny_render_inputs()
    write_preview_pngs(
        capture_meta=v3_metadata(),
        output_dir=tmp_path,
        panels=["abs"],
        **common,
    )
    assert list((tmp_path / "previews_absE").glob("*.png")), "no preview PNG written"


def _write_capture_dir(root, *, nframes: int = 3, nz: int = 6, nr: int = 8):
    """A capture directory complete enough to drive render() end to end."""
    video = root / "rrea_video"
    video.mkdir(parents=True)
    (video / "video_capture_metadata.json").write_text(
        json.dumps(
            {
                "format": VIDEO_V3_FORMAT,
                "arrays_per_frame": list(VIDEO_V3_ARRAYS_PER_FRAME),
                "nr": nr,
                "nz": nz,
                "real_size_bytes": 8,
                "r_min_m": 0.0,
                "r_max_m": 1000.0,
                "z_min_m": 0.0,
                "z_max_m": 700.0,
                "altitude_msl_at_z0_m": 9000.0,
            }
        ),
        encoding="utf-8",
    )
    rng = np.random.default_rng(20260731)
    payload = rng.uniform(
        1.0, 1.0e3, size=(nframes, len(VIDEO_V3_ARRAYS_PER_FRAME), nz, nr)
    ).astype("<f8")
    (video / "video_frames.bin").write_bytes(payload.tobytes())
    with (video / "video_frame_metadata.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=["capture_index", "time_s", "total_energetic_weight"]
        )
        writer.writeheader()
        for index in range(nframes):
            writer.writerow(
                {
                    "capture_index": index,
                    "time_s": index * 1.0e-6,
                    "total_energetic_weight": 1.0e9 * (index + 1),
                }
            )
    # Two segments, so a correct render() still builds more than one output job.
    (root / "video_render_map.json").write_text(
        json.dumps(
            {
                "segments": {
                    "early_dense": {"frames": [{"capture_index": 0}, {"capture_index": 1}]},
                    "late": {"frames": [{"capture_index": 1}, {"capture_index": 2}]},
                }
            }
        ),
        encoding="utf-8",
    )
    return root


def test_strip_series_are_built_once_for_all_output_jobs(tmp_path, monkeypatch) -> None:
    """The cloudscat transport must not be repeated per output video.

    optical_strip_series runs a ~15 min Monte Carlo, and it used to be called
    inside _render_output_job -- once per job spec, which is two on the default
    render map.  Worse, rrea_cloud_scattering.run_cached is check-then-act with
    no lock, so two concurrent workers both missed the cache and wrote the same
    digest directory.  This pins the hoist: computed once in render(), carried
    on the spec, and the same object reaches every job.
    """
    capture = _write_capture_dir(tmp_path / "capture")
    calls: dict[str, int] = {"radio": 0, "optical": 0, "lightcurve": 0}
    sentinels: dict[str, object] = {}

    def counter(name: str, value: object):
        def wrapped(*args, **kwargs):
            calls[name] += 1
            sentinels[name] = value
            return value
        return wrapped

    monkeypatch.setattr(render_module, "radio_waveform_series", counter("radio", ("radio",)))
    monkeypatch.setattr(render_module, "optical_strip_series", counter("optical", ("optical",)))
    monkeypatch.setattr(
        render_module, "lightcurve_strip_series", counter("lightcurve", ("lightcurve",))
    )
    seen: list[dict[str, object]] = []
    monkeypatch.setattr(
        render_module,
        "render_plan_to_mp4",
        lambda **kwargs: seen.append(kwargs) or Path(kwargs["output_path"]).write_bytes(b"x"),
    )
    monkeypatch.setattr(render_module, "write_preview_pngs", lambda **kwargs: None)

    render_module.render(
        capture,
        tmp_path / "out",
        write_compact_npz=False,
        r_max_display_m=None,
        symmetric_radius_display=False,
        electron_smooth_sigma=0.0,
        field_smooth_sigma=0.0,
        # 'row' with two field panels is what still yields more than one
        # output job now that each job concatenates every segment into a
        # single file; under 'grid' the whole render is one job and the
        # called-once assertions below would hold trivially.
        field_panel="both",
        density_panels=["ion"],
        layout="row",
        crf=20,
        preset="ultrafast",
        dpi=40,
        preview_only=False,
        style="default",
        time_warp=False,
        warp_only=False,
        warp_spec=render_module.DEFAULT_WARP_SPEC,
        lightcurve_inset=False,
        repair_field_spikes=False,
        cloud_scattering=False,
        weak_tgf_threshold=1.0e17,
        jobs=1,
        electron_log_limits_override=None,
        positive_ion_log_limits_override=None,
        field_limits_kvpm_override=None,
        field_fraction_limits_override=None,
        field_delta_percent_limits_override=None,
    )

    assert len(seen) > 1, "fixture must produce more than one output job to be meaningful"
    assert calls == {"radio": 1, "optical": 1, "lightcurve": 1}, (
        f"strip series rebuilt per job: {calls}"
    )
    # ...and the hoisted objects actually reach every job through the spec.
    for kwargs in seen:
        assert kwargs["radio_series"] is sentinels["radio"]
        assert kwargs["optical_strip"] is sentinels["optical"]
        assert kwargs["lightcurve_strip"] is sentinels["lightcurve"]


def _band_capture_meta() -> dict[str, object]:
    """4 columns over 20 m, 10 rows over 100 m, mesh base at 9 km MSL.

    Round numbers so every expectation below is a closed form, not a
    reproduction of the implementation.
    """
    return {
        **v3_metadata(),
        "nr": 4,
        "nz": 10,
        "r_min_m": 0.0,
        "r_max_m": 20.0,
        "z_min_m": 0.0,
        "z_max_m": 100.0,
        "altitude_msl_at_z0_m": 9000.0,
        "real_size_bytes": 8,
    }


def test_ring_volumes_tile_the_disc_exactly() -> None:
    from extract_rrea_band_series import ring_volumes_m3

    volumes = ring_volumes_m3(_band_capture_meta())
    # Annuli partition the disc: they must sum to pi r_max^2 dz with no
    # double counting and no gap at the axis.
    assert volumes.sum() == pytest.approx(math.pi * 20.0**2 * 10.0)
    # The axis column is the SMALLEST, not the largest: a cell-centred
    # 2 pi r dr weighting would give it zero volume instead.
    assert volumes[0] == pytest.approx(math.pi * 5.0**2 * 10.0)
    assert np.all(np.diff(volumes) > 0.0)


def test_band_rows_are_the_cells_whose_centres_fall_inside() -> None:
    from extract_rrea_band_series import band_row_slice

    meta = _band_capture_meta()
    # Row centres are 9005, 9015, ... 9095 m MSL.  +/-15 m of 9050 catches
    # 9035..9065 inclusive.
    assert band_row_slice(
        meta, altitude_m_msl=9050.0, half_width_m=15.0) == slice(3, 7)
    # A half-width under half a cell selects nothing and must fail loudly:
    # an empty band would otherwise write zeros that read as "no photons".
    with pytest.raises(SystemExit, match="no mesh row centre"):
        band_row_slice(meta, altitude_m_msl=9050.0, half_width_m=1.0)
    with pytest.raises(SystemExit, match="no mesh row centre"):
        band_row_slice(meta, altitude_m_msl=15000.0, half_width_m=50.0)
    with pytest.raises(SystemExit, match="half-width must be positive"):
        band_row_slice(meta, altitude_m_msl=9050.0, half_width_m=0.0)


def test_band_series_recovers_a_uniform_density_in_closed_form() -> None:
    from extract_rrea_band_series import band_series

    meta = _band_capture_meta()
    frames = np.zeros((2, len(VIDEO_V3_ARRAYS_PER_FRAME), 10, 4))
    photon = VIDEO_V3_ARRAYS_PER_FRAME.index("n_photon_ge_threshold_m3")
    frames[0, photon, :, :] = 3.0      # uniform 3 m^-3 everywhere
    frames[1, photon, 4, :] = 7.0      # one row inside the band only
    # Every other array is nonzero and must be ignored: an index slip would
    # otherwise silently read electrons or the field magnitude.
    frames[:, [i for i in range(5) if i != photon], :, :] = 1.0e9
    frame_meta = [{"time_s": "0.0", "step": "0"}, {"time_s": "1e-6", "step": "40"}]

    series = band_series(
        frames, frame_meta, meta, species="photon",
        altitude_m_msl=9050.0, half_width_m=15.0)

    disc = math.pi * 20.0**2
    assert series["band_cell_count"] == 4
    # 4 rows x 10 m of a uniform 3 m^-3 column.
    assert series["n_ge1MeV_real"][0] == pytest.approx(3.0 * disc * 40.0)
    # A single 10 m row at 7 m^-3.
    assert series["n_ge1MeV_real"][1] == pytest.approx(7.0 * disc * 10.0)
    assert series["step"] == [0, 40]


def test_band_radius_cap_integrates_the_disc_it_reports() -> None:
    """The cap is edge-aligned, and the REPORTED radius is the one integrated.

    A cap that falls mid-cell cannot be honoured exactly, and the failure mode
    that matters is silent: integrating pi r_request^2 worth of label over a
    different set of columns.  So the slice keeps only columns whose outer edge
    is inside the cap, and band_r_max_m carries that edge -- the figure then
    labels the volume it really summed.
    """
    from extract_rrea_band_series import band_series

    meta = _band_capture_meta()  # nr = 4 over 0-20 m, so dr = 5 m
    frames = np.zeros((1, len(VIDEO_V3_ARRAYS_PER_FRAME), 10, 4))
    frames[0, VIDEO_V3_ARRAYS_PER_FRAME.index("n_photon_ge_threshold_m3")] = 3.0
    frame_meta = [{"time_s": "0.0", "step": "0"}]

    # 12 m falls inside the third column (10-15 m), so only 0-10 m counts.
    capped = band_series(
        frames, frame_meta, meta, species="photon",
        altitude_m_msl=9050.0, half_width_m=15.0, r_max_m=12.0)
    assert capped["band_r_max_m"] == 10.0
    assert capped["n_ge1MeV_real"][0] == pytest.approx(
        3.0 * math.pi * 10.0**2 * 40.0)

    # A cap beyond the mesh is not an error; it degrades to the whole radius.
    whole = band_series(
        frames, frame_meta, meta, species="photon",
        altitude_m_msl=9050.0, half_width_m=15.0, r_max_m=1.0e6)
    assert whole["band_r_max_m"] == 20.0
    assert whole["n_ge1MeV_real"][0] == pytest.approx(
        3.0 * math.pi * 20.0**2 * 40.0)

    # Rows, not cells: the label says "rows", and the radial extent is carried
    # by band_r_max_m instead of being folded into this count.
    assert capped["band_cell_count"] == whole["band_cell_count"] == 4


def test_band_radius_cap_below_one_cell_fails_closed() -> None:
    """Asking for less than one column is a zero lightcurve; refuse instead.

    Same failure the empty-band guard prevents in z: a series of zeros reads
    as "nothing here", not as "you asked for no cells".
    """
    from extract_rrea_band_series import band_column_slice

    with pytest.raises(SystemExit):
        band_column_slice(_band_capture_meta(), r_max_m=4.0)


def test_band_series_round_trips_through_the_csv(tmp_path) -> None:
    from extract_rrea_band_series import (
        band_series,
        load_band_series,
        write_band_series,
    )

    meta = _band_capture_meta()
    frames = np.zeros((3, len(VIDEO_V3_ARRAYS_PER_FRAME), 10, 4))
    frames[:, VIDEO_V3_ARRAYS_PER_FRAME.index("n_photon_ge_threshold_m3")] = 1.5
    frame_meta = [
        {"time_s": repr(index * 2.5e-9), "step": str(index)} for index in range(3)
    ]
    series = band_series(
        frames, frame_meta, meta, species="photon",
        altitude_m_msl=9050.0, half_width_m=15.0)

    # No series before extraction is a normal answer, not an error: the
    # figure keeps its layout and labels the panel as unextracted.
    assert load_band_series(tmp_path, "photon") is None
    write_band_series(
        series, tmp_path / "rrea_video" / "photon_band_series.csv")
    loaded = load_band_series(tmp_path, "photon")

    assert loaded["band_altitude_m_msl"] == 9050.0
    assert loaded["band_half_width_m"] == 15.0
    assert loaded["band_r_max_m"] == 20.0
    assert loaded["band_cell_count"] == 4
    # repr() round-trips binary64 exactly; equality, not approx, is the bar.
    assert list(loaded["time_s"]) == list(series["time_s"])
    assert list(loaded["n_ge1MeV_real"]) == list(
        series["n_ge1MeV_real"])


def test_multiband_panel_rows_are_contiguous_and_fully_named() -> None:
    """The layout is frozen, so its row map must stay a partition.

    Inserting the photon panel moved four axes; before this the offsets were
    hand-counted literals, and a miscount silently overwrites a neighbouring
    panel rather than failing.
    """
    import plot_rrea_radio_multiband as multiband

    rows = [
        multiband.PANEL_LIGHTCURVE,
        multiband.PANEL_LIGHTCURVE_LOG,
        multiband.PANEL_PHOTON_BAND,
        multiband.PANEL_OPTICAL_RATES,
        multiband.PANEL_OPTICAL_IRRADIANCE,
        *(multiband.PANEL_EFCM_FIRST + i
          for i in range(len(multiband.EFCM_CHANNELS))),
        multiband.PANEL_LIP,
        *(multiband.PANEL_RADIO_FIRST + i for i in range(len(multiband.BANDS))),
        multiband.PANEL_SPECTRA,
    ]
    assert rows == list(range(multiband.PANEL_COUNT))
    # The standing rule keeps the optical pair on the same figure, and the
    # photon band belongs with the source lightcurves that precede them.
    assert multiband.PANEL_PHOTON_BAND == multiband.PANEL_LIGHTCURVE_LOG + 1
    assert multiband.PANEL_OPTICAL_RATES == multiband.PANEL_PHOTON_BAND + 1
    # The aircraft instruments are contiguous: EFCM channels then LIP.
    assert multiband.PANEL_LIP == (
        multiband.PANEL_EFCM_FIRST + len(multiband.EFCM_CHANNELS)
    )


def test_field_panels_never_divide_by_a_vanishing_ambient_field() -> None:
    """The fraction/delta panels normalise by the PEAK ambient field.

    A per-cell |E|/|E0| blew up wherever the profile has no ambient field --
    above ~14 km and outside the r taper on this geometry -- filling the
    panel with saturated red and row-to-row stripes that were division
    noise, not screening (user 2026-08-02).
    """
    initial = np.array([[100.0, 100.0], [0.0, 1.0e-9]])  # strong layer, dead layer
    field = np.array([[75.0, 125.0], [10.0, 10.0]])

    fraction = field_for_panel(field, initial, "fraction")

    # Inside the strong layer the cell's own E0 IS the peak, so the panel is
    # numerically what it has always been: a 25% screen reads 0.75.
    assert fraction[0, 0] == pytest.approx(0.75)
    assert fraction[0, 1] == pytest.approx(1.25)
    # Where the ambient vanishes the panel stays bounded and reports the new
    # field against the ambient peak.  The old form gave 1e11 here.
    assert fraction[1, 0] == pytest.approx(1.1)
    assert fraction[1, 1] == pytest.approx(1.1)
    assert np.all(np.isfinite(fraction))

    # delta is the same quantity in percent, and abs is untouched.
    np.testing.assert_allclose(
        field_for_panel(field, initial, "delta"), 100.0 * (fraction - 1.0))
    np.testing.assert_allclose(field_for_panel(field, initial, "abs"), field)


def test_field_fraction_survives_an_all_zero_ambient_profile() -> None:
    """A profile with no field anywhere must not produce inf or nan."""
    initial = np.zeros((2, 2))
    fraction = field_for_panel(np.full((2, 2), 5.0), initial, "fraction")
    assert np.all(np.isfinite(fraction))


def test_band_at_the_domain_top_keeps_only_the_rows_that_exist(capsys) -> None:
    """A band centred on the mesh top is one-sided, and must say so.

    No default sits there any more -- the photon slab moved off the 9-16 km
    domain top, to 15 km and then to 13 km (see the next test) -- but an
    explicit --band-altitude-km-msl can still ask for the edge, and then half
    the nominal slab lies outside the mesh while the +/-50 m label implies a
    full one.
    """
    from extract_rrea_band_series import band_row_slice

    meta = _band_capture_meta()  # rows centred 9005 .. 9095 m MSL, dz = 10 m
    rows = band_row_slice(meta, altitude_m_msl=9095.0, half_width_m=25.0)

    # Only 9075, 9085, 9095 exist; 9105 and 9115 would have been inside.
    assert rows == slice(7, 10)
    assert "clipped by the domain edge" in capsys.readouterr().err


def test_default_slabs_are_interior_to_the_profiled_domain(capsys) -> None:
    """Both default slabs must sit strictly INSIDE the 9-16 km profiled domain.

    The photon default was 16 km -- exactly the domain top -- so every run
    clipped the slab to half its cells and warned about it, and those cells are
    the ones depleted by particles leaving through the outflow boundary. User
    moved it to 15 km on 2026-08-10 and to 13 km on 2026-08-12. This pins the
    property that motivated the first move, not the number itself, so a future
    altitude change stays free but cannot silently land on a boundary again.
    """
    from extract_rrea_band_series import (
        BAND_SPECIES, DEFAULT_BAND_HALF_WIDTH_M, band_row_slice)

    # The production profiled capture spans 9-16 km MSL.
    z_min_msl, z_max_msl, dz = 9000.0, 16000.0, 7.0
    nz = int(round((z_max_msl - z_min_msl) / dz))
    meta = {"nr": 4, "nz": nz, "r_min_m": 0.0, "r_max_m": 20.0,
            "z_min_m": 0.0, "z_max_m": z_max_msl - z_min_msl,
            "altitude_msl_at_z0_m": z_min_msl}

    for species, (altitude, _csv) in BAND_SPECIES.items():
        assert z_min_msl < altitude < z_max_msl, species
        rows = band_row_slice(meta, altitude_m_msl=altitude,
                              half_width_m=DEFAULT_BAND_HALF_WIDTH_M)
        full = int(round(2.0 * DEFAULT_BAND_HALF_WIDTH_M / dz))
        # A full, symmetric slab: no edge clipping, so no warning.
        assert rows.stop - rows.start >= full, species
        assert "clipped" not in capsys.readouterr().err, species


def test_band_fully_inside_the_mesh_reports_no_clipping(capsys) -> None:
    from extract_rrea_band_series import band_row_slice

    band_row_slice(_band_capture_meta(), altitude_m_msl=9050.0, half_width_m=25.0)
    assert "clipped" not in capsys.readouterr().err


def test_each_species_reads_its_own_grid() -> None:
    """One owner (BAND_SPECIES), and two genuinely different reductions.

    The two slabs must read DIFFERENT frame arrays: an index slip would make
    the electron strip silently redraw the photon curve.  Since 2026-08-12
    both species share one altitude, so the altitude can no longer stand in
    as proof that the species switched -- only the array does.
    """
    from extract_rrea_band_series import BAND_SPECIES, band_series

    assert (BAND_SPECIES["photon"][1] != BAND_SPECIES["electron"][1])

    meta = _band_capture_meta()
    frames = np.zeros((1, len(VIDEO_V3_ARRAYS_PER_FRAME), 10, 4))
    frames[0, VIDEO_V3_ARRAYS_PER_FRAME.index("n_photon_ge_threshold_m3")] = 2.0
    frames[0, VIDEO_V3_ARRAYS_PER_FRAME.index(
        "n_energetic_e_ge_threshold_m3")] = 5.0
    frame_meta = [{"time_s": "0.0", "step": "0"}]

    disc_slab = math.pi * 20.0**2 * 40.0  # 4 rows x 10 m over the full disc
    for species, density in (("photon", 2.0), ("electron", 5.0)):
        series = band_series(frames, frame_meta, meta, species=species,
                             altitude_m_msl=9050.0, half_width_m=15.0)
        assert series["n_ge1MeV_real"][0] == pytest.approx(density * disc_slab)


def test_channel_field_is_a_volume_mean_over_the_requested_cylinder() -> None:
    """The channel |E| reduction must be VOLUME-weighted over exactly the
    requested cylinder, and must not silently select an empty region.

    It exists to answer whether the field inside the avalanche channel
    oscillates with the electron population. The reduced CSV cannot: its
    field column is a whole-domain mean that dilutes a channel-confined
    modulation by orders of magnitude. Volume weighting (not plasma
    weighting) is the point -- a plasma-weighted mean cannot separate "the
    field changed" from "the plasma moved".
    """
    from extract_rrea_band_series import channel_field_series

    meta = _band_capture_meta()  # nr=4 over r<=20 m, 10 rows, dz=10 m, base 9000
    n_arrays = len(VIDEO_V3_ARRAYS_PER_FRAME)
    frames = np.zeros((2, n_arrays, 10, 4))
    field = VIDEO_V3_ARRAYS_PER_FRAME.index("abs_E_kVpm")
    # Uniform 7 kV/m inside the cylinder, 99 everywhere else: a volume mean
    # over the selection must return exactly 7, whatever the ring weights are.
    frames[:, field, :, :] = 99.0
    frames[0, field, 2:5, 0:2] = 7.0
    frames[1, field, 2:5, 0:2] = 14.0
    frame_meta = [{"time_s": "0.0", "step": "0"},
                  {"time_s": "1e-6", "step": "40"}]

    s = channel_field_series(frames, frame_meta, meta, r_max_m=10.0,
                             z_lo_m_msl=9020.0, z_hi_m_msl=9045.0)
    assert s["cell_count"] == 6            # 3 rows x 2 columns
    np.testing.assert_allclose(s["mean_abs_e_kvpm"], [7.0, 14.0])
    # Volume, not cell count: the axis ring is smaller than the one outside it.
    assert s["volume_m3"] == pytest.approx(math.pi * 10.0**2 * 30.0)

    # An empty selection is an error, never a series of zeros that would read
    # as "the channel field is flat" -- the exact false conclusion this test
    # protects the oscillation investigation from.
    with pytest.raises(SystemExit):
        channel_field_series(frames, frame_meta, meta, r_max_m=150.0,
                             z_lo_m_msl=20000.0, z_hi_m_msl=21000.0)


def test_channel_field_scan_keeps_each_radius_separable_in_one_file(tmp_path) -> None:
    """A radius scan writes ONE csv whose rows carry their own r_max_m.

    The scan exists because a modulation confined to a narrow channel and one
    diluted by too WIDE a cylinder look identical at a single radius -- the
    mistake that made the reduced CSV's field-fraction mean (then a
    whole-domain mean) read as a flat field. Rows must stay attributable to
    their radius, or the scan
    cannot distinguish them.
    """
    from extract_rrea_band_series import (
        CHANNEL_FIELD_CSV, channel_field_series, write_channel_field_series)

    meta = _band_capture_meta()
    n_arrays = len(VIDEO_V3_ARRAYS_PER_FRAME)
    frames = np.zeros((1, n_arrays, 10, 4))
    field = VIDEO_V3_ARRAYS_PER_FRAME.index("abs_E_kVpm")
    frames[0, field, :, :] = 3.0
    frames[0, field, :, 0] = 30.0      # bright core only in the axis column
    frame_meta = [{"time_s": "0.0", "step": "0"}]

    radii = [5.0, 20.0]
    series = [channel_field_series(frames, frame_meta, meta, r_max_m=r,
                                   z_lo_m_msl=9000.0, z_hi_m_msl=9100.0)
              for r in radii]
    path = tmp_path / "rrea_video" / CHANNEL_FIELD_CSV
    write_channel_field_series(series, path)

    rows = list(csv.DictReader(open(path, newline="", encoding="utf-8")))
    assert len(rows) == 2
    by_r = {float(r["r_max_m"]): float(r["mean_abs_e_kvpm"]) for r in rows}
    assert set(by_r) == set(radii)
    # The narrow cylinder sees the bright core; the wide one dilutes it. That
    # contrast IS the measurement the scan makes.
    assert by_r[5.0] == pytest.approx(30.0)
    assert by_r[20.0] < by_r[5.0]


def test_gain_integral_is_rectified_so_redistribution_moves_it(monkeypatch) -> None:
    """S = int max(E - E_th, 0) dz / 7300 must RECTIFY, and its band mean must not.

    This is the whole reason the reduction exists. The v14 channel |E| mean is
    flat to 0.05% while the population swings 13.7%, which kills a field
    AMPLITUDE drive -- but gain is a rectified functional, so moving field from
    below-threshold rows to above-threshold rows raises S with the mean
    unchanged. A non-rectified S would answer the question the band mean
    already answered and would wrongly read that redistribution as nothing.
    """
    import rrea_profiled_atmosphere as atmosphere
    from extract_rrea_band_series import gain_integral_series

    meta = _band_capture_meta()   # 10 rows, dz = 10 m, base 9000 m MSL, nr=4
    # Flat 100 kV/m onset so the arithmetic is checkable by hand. Patched on
    # the OWNING module: gain_integral_series imports it inside the call, so
    # patching the caller's namespace would silently miss.
    class _FlatProfile:
        def interpolate(self, _altitude_m: float) -> float:
            return 100.0e3
    monkeypatch.setattr(atmosphere, "load_threshold_profile",
                        lambda **_kw: _FlatProfile())

    n_arrays = len(VIDEO_V3_ARRAYS_PER_FRAME)
    field = VIDEO_V3_ARRAYS_PER_FRAME.index("abs_E_kVpm")
    frames = np.zeros((2, n_arrays, 10, 4))
    # Frame 0: every row exactly at threshold -> zero gain, zero column.
    frames[0, field, :, :] = 100.0
    # Frame 1: SAME mean, redistributed -- 5 rows at 110, 5 rows at 90.
    frames[1, field, 0:5, :] = 110.0
    frames[1, field, 5:10, :] = 90.0
    frame_meta = [{"time_s": "0.0", "step": "0"},
                  {"time_s": "1e-6", "step": "40"}]

    s = gain_integral_series(frames, frame_meta, meta, r_max_m=20.0,
                             z_lo_m_msl=9000.0, z_hi_m_msl=9100.0,
                             threshold_stp_kv_per_m=284.0)

    # The band mean is identical in both frames: the flat-mean measurement
    # cannot tell them apart.
    np.testing.assert_allclose(s["band_mean_abs_e_kvpm"], [100.0, 100.0])
    # The SIGNED margin is likewise blind to the redistribution.
    np.testing.assert_allclose(s["m_signed_kvpm"], [0.0, 0.0], atol=1e-12)
    # S is NOT: 5 rows x 10 m x 10 kV/m / 7300 e-folds.
    assert s["s_efolds"][0] == pytest.approx(0.0)
    assert s["s_efolds"][1] == pytest.approx(5 * 10.0 * 10.0 / 7300.0)
    # And the super-threshold column length tracks it directly.
    np.testing.assert_allclose(s["l_super_m"], [0.0, 50.0])


def test_weighted_margin_separates_a_moving_packet_from_a_moving_field(monkeypatch) -> None:
    """The frozen-field / frozen-packet split must attribute correctly.

    A density-weighted margin alone cannot say whether it moved because the
    FIELD changed or because the PLASMA moved -- the confound that made the
    ne_low columns uninterpretable. Freezing one factor at its time average
    isolates the other, and that split is the cause-vs-effect question in
    arithmetic. Here the field is static and only the packet moves, so the
    frozen-FIELD (packet-moving) term must carry the whole signal and the
    frozen-PACKET (field-moving) term must be flat.
    """
    import rrea_profiled_atmosphere as atmosphere
    from extract_rrea_band_series import gain_weighted_series

    meta = _band_capture_meta()          # 10 rows, dz=10 m, base 9000, nr=4
    class _FlatProfile:
        def interpolate(self, _altitude_m: float) -> float:
            return 0.0
    monkeypatch.setattr(atmosphere, "load_threshold_profile",
                        lambda **_kw: _FlatProfile())

    n_arrays = len(VIDEO_V3_ARRAYS_PER_FRAME)
    field = VIDEO_V3_ARRAYS_PER_FRAME.index("abs_E_kVpm")
    elec = VIDEO_V3_ARRAYS_PER_FRAME.index("n_energetic_e_ge_threshold_m3")
    frames = np.zeros((2, n_arrays, 10, 4))
    # STATIC field: a step in z, 20 kV/m low rows, 60 kV/m high rows.
    for f in range(2):
        frames[f, field, 0:5, :] = 20.0
        frames[f, field, 5:10, :] = 60.0
    # The packet MOVES: frame 0 sits in the low rows, frame 1 in the high rows.
    frames[0, elec, 1, :] = 1.0
    frames[1, elec, 7, :] = 1.0
    frame_meta = [{"time_s": "0.0", "step": "0"},
                  {"time_s": "1e-6", "step": "40"}]

    s = gain_weighted_series(frames, frame_meta, meta, r_max_m=20.0,
                             z_lo_m_msl=9000.0, z_hi_m_msl=9100.0,
                             threshold_stp_kv_per_m=284.0)

    # Full signal: the packet samples 20 then 60 kV/m.
    np.testing.assert_allclose(s["m_weighted_kvpm"], [20.0, 60.0])
    # Packet moving through the (time-averaged, here identical) field carries it.
    np.testing.assert_allclose(s["m_frozen_field_kvpm"], [20.0, 60.0])
    # The field never changed, so the field term is constant.
    assert s["m_frozen_packet_kvpm"][0] == pytest.approx(
        s["m_frozen_packet_kvpm"][1])
    # And the reduction reports where the packet actually is.
    assert s["mean_z_m_msl"][0] < s["mean_z_m_msl"][1]


def test_video_strip_switches_species_and_slab_together(tmp_path) -> None:
    """--lightcurve-species electron must draw the ELECTRON slab, and say so."""
    from extract_rrea_band_series import BAND_SPECIES, write_band_series

    # Altitudes come from the owner, so moving a default cannot leave this
    # test asserting a label the extractor no longer writes.
    for name, alt, value in (
        ("photon_band_series.csv", BAND_SPECIES["photon"][0], 1.0e14),
        ("electron_band_series.csv", BAND_SPECIES["electron"][0], 4.0e15),
    ):
        write_band_series(
            {
                "time_s": np.array([0.0, 1.0e-6]),
                "step": [0, 40],
                "n_ge1MeV_real": np.array([0.0, value]),
                "band_altitude_m_msl": alt,
                "band_half_width_m": 50.0,
                "band_r_max_m": 1000.0,
                "band_cell_count": 7,
            },
            tmp_path / "rrea_video" / name,
        )

    _t, photons, p_title, p_y = lightcurve_strip_series(tmp_path)
    _t, electrons, e_title, e_y = lightcurve_strip_series(tmp_path, "electron")

    # The series themselves must switch, which is the property that matters:
    # both slabs now share one altitude, so the label's altitude can no longer
    # prove the strip changed file -- the values and the noun do.
    assert photons[-1] == 1.0e14 and electrons[-1] == 4.0e15
    p_km = f"{BAND_SPECIES['photon'][0] / 1e3:g} km MSL"
    e_km = f"{BAND_SPECIES['electron'][0] / 1e3:g} km MSL"
    assert "photons" in p_title and p_km in p_title and "photons" in p_y
    assert "electrons" in e_title and e_km in e_title
    assert "electrons" in e_y
    assert "photons" not in e_title and "electrons" not in p_title


def test_figure_electron_panels_read_the_electron_slab_not_the_domain(tmp_path) -> None:
    """User 2026-08-02: the figure's electron lightcurve is the 13 km slab.

    It used to be N_kinetic_e_ge_1MeV_real -- the whole domain -- while the
    video strip showed the slab, the same mismatch that was just fixed for
    photons pointing the other way.
    """
    import plot_rrea_radio_multiband as multiband
    from extract_rrea_band_series import write_band_series

    write_band_series(
        {
            "time_s": np.array([0.0, 1.0e-6, 2.0e-6]),
            "step": [0, 40, 80],
            "n_ge1MeV_real": np.array([0.0, 0.0, 4.0e15]),
            "band_altitude_m_msl": 13000.0,
            "band_half_width_m": 50.0,
            "band_r_max_m": 1000.0,
            "band_cell_count": 15,
        },
        tmp_path / "rrea_video" / "electron_band_series.csv",
    )

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from extract_rrea_band_series import load_band_series

    fig, ax = plt.subplots()
    multiband.draw_slab_panel(
        ax, load_band_series(tmp_path, "electron"),
        noun="electrons", color="#ff7f0e", log=False)
    title = ax.get_title(loc="left")
    plt.close(fig)

    assert "13 km MSL" in title and "slab" in title
    assert "electrons" in title
    # The leading all-zero frames are flagged on the panel and explained as an
    # occupancy floor in the figure caption -- the title stays one line.
    assert "shaded 2/3 frames empty" in title


def test_slab_panel_keeps_its_row_when_the_capture_is_unreduced() -> None:
    """A missing slab CSV must not drop a row from the frozen layout."""
    import plot_rrea_radio_multiband as multiband

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots()
    multiband.draw_slab_panel(ax, None, noun="photons", color="#2ca02c", log=True)
    title = ax.get_title(loc="left")
    plt.close(fig)

    assert "not extracted" in title


def test_grid_video_filename_counts_its_panels() -> None:
    """The grid tag was the literal "4panel" while the grid rendered six.

    2060626 added the photon and positron density panels and left the tag
    alone, so every grid video since has been named for a layout it does not
    have. Counting removes the failure mode rather than correcting the count.
    """
    from render_rrea_profiled_video import output_name

    name = output_name("combined", "grid", 4000.0, 24, False, grid_panel_count=6)
    assert "_6panel_" in name and "4panel" not in name
    assert output_name("combined", "grid", 4000.0, 24, False,
                       grid_panel_count=4).count("_4panel_") == 1
    # A non-grid panel keeps its own descriptive tag, uncounted.
    assert "_absE_" in output_name("combined", "abs", 4000.0, 24, False)


def test_run_label_names_the_run_in_both_capture_layouts() -> None:
    """A figure titled "olivia_captures" names the cache, not the run.

    The cluster lays a capture out as <run>/capture, but pull-capture
    flattens it to <run>/, so deriving the title from the parent held for
    the remote shape only -- every figure drawn from a pulled capture was
    mislabelled with the cache directory's name.
    """
    from plot_rrea_radio_multiband import run_label

    assert run_label(
        Path("/w/runs/scratch_e125_200us_v14/capture")
    ) == "scratch_e125_200us_v14"
    assert run_label(
        Path("tmp/olivia_captures/scratch_e125_200us_v14")
    ) == "scratch_e125_200us_v14"
