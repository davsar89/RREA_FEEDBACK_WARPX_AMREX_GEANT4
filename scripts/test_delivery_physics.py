#!/usr/bin/env python3
"""Lean analytic delivery-physics and Maxwell observer contracts."""

from __future__ import annotations

import csv
import gzip
import json
import math
import struct
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from render_rrea_profiled_video import (
    compute_limits,
    field_profile_curves,
    field_profile_x_max,
    smooth2d,
)
from rrea_run_support import C, EPS0
from plot_rrea_electron_creation import load_creation_map, accumulation_panels


def test_creation_density_uses_annular_volume_and_physical_weights(tmp_path):
    path = tmp_path / "electron_creation.bin"
    weights = np.array([[[2*math.pi, 6*math.pi]], [[math.pi, 0.]]], dtype="<f8")
    path.write_bytes(struct.pack("<8s2i7d", b"RREACR1\0", 2, 1,
                               0., 2., 0., 2., 1e6, 1e-3, 6000.) + weights.tobytes())
    data = load_creation_map(path)
    np.testing.assert_allclose(data["density"], [[[1., 1.]], [[.5, 0.]]])
    np.testing.assert_allclose(data["z"], [6000., 6002.])
    assert data["weights"].sum() == pytest.approx(9*math.pi)


def test_creation_intervals_follow_burst_and_partition_unique_weights(tmp_path):
    path = tmp_path / "history.bin.gz"
    with path.open("wb") as out:
        for time_us,total in zip([1,10,11,12,100],[1,2,6,10,12],strict=True):
            weights = np.array([[[total-1.,0.]],[[1.,0.]]],dtype="<f8")
            record = struct.pack("<8s2i7dQ",b"RREACR2\0",2,1,
                                 0.,2.,0.,2.,1e6,time_us*1e-6,6000.,0)
            out.write(gzip.compress(record+weights.tobytes()))
    full, intervals = accumulation_panels(path,count=3)
    np.testing.assert_allclose([(a*1e6,b*1e6) for a,b,_ in intervals],
                               [(0,11),(11,12),(12,100)])
    np.testing.assert_allclose([w.sum() for _,_,w in intervals],[6,4,2])
    np.testing.assert_allclose(sum(w for _,_,w in intervals),full["weights"].sum(axis=0))
    _, manual = accumulation_panels(path,bounds_us=[0,10,100])
    np.testing.assert_allclose([w.sum() for _,_,w in manual],[2,10])
    with pytest.raises(ValueError,match="finer"):
        accumulation_panels(path,bounds_us=[0,10,10.1,100])
    with pytest.raises(ValueError,match="recorded time range"):
        accumulation_panels(path,bounds_us=[0,101])
    with path.open("ab") as out:
        changed_grid = struct.pack("<8s2i7dQ",b"RREACR2\0",2,1,
                                   0.,4.,0.,2.,1e6,110e-6,6000.,0)
        out.write(gzip.compress(changed_grid+weights.tobytes()))
    with pytest.raises(ValueError,match="changes grid"):
        accumulation_panels(path)

SCRIPT = Path(__file__).resolve().parent / "compute_rrea_em_radio.py"

NR, NZ = 4, 6
DR = DZ = 100.0
Z_LO = 0.0
DT = 1.0e-6
FRAME_LEN = 1 + 4 * (NR + 1) + 2 * NR + NZ + 2 * (NZ + 1)
O_TOP_ER = 1
O_TOP_EZ = O_TOP_ER + (NR + 1)
O_TOP_BT = O_TOP_EZ + NR
O_BOT_ER = O_TOP_BT + (NR + 1)
O_BOT_EZ = O_BOT_ER + (NR + 1)
O_BOT_BT = O_BOT_EZ + NR
O_SIDE_ER = O_BOT_BT + (NR + 1)
O_SIDE_EZ = O_SIDE_ER + NZ
O_SIDE_BT = O_SIDE_EZ + (NZ + 1)


def test_field_profile_mean_axis_slice_and_shared_scale() -> None:
    field = np.array([
        [1.0, 3.0, 5.0],
        [10.0, 4.0, 1.0],
    ])
    radial_mean, axis_slice = field_profile_curves(
        field,
        symmetric_radius_display=False,
    )
    np.testing.assert_allclose(radial_mean, [3.0, 5.0])
    np.testing.assert_array_equal(axis_slice, [1.0, 10.0])
    assert field_profile_x_max(radial_mean, axis_slice) == pytest.approx(15.0)

    mirrored = np.concatenate((field[:, ::-1], field), axis=1)
    symmetric_mean, symmetric_axis = field_profile_curves(
        mirrored,
        symmetric_radius_display=True,
    )
    np.testing.assert_allclose(symmetric_mean, radial_mean)
    np.testing.assert_array_equal(symmetric_axis, axis_slice)


def test_smoothing_does_not_darken_the_axis_or_the_edges() -> None:
    # r = 0 is a symmetry axis: a uniform field must stay uniform there.
    np.testing.assert_allclose(smooth2d(np.full((6, 9), 3.0), 0.7), 3.0)


def test_field_profile_scale_covers_late_axis_peak() -> None:
    frames = np.zeros((2, 3, 2, 3), dtype=float)
    frames[:, 0] = 1.0  # energetic electrons
    frames[:, 1] = 1.0  # positive ions
    frames[0, 2] = 2.0  # initial |E|
    frames[1, 2] = np.array([[3.0, 2.0, 1.0], [10.0, 2.0, 1.0]])
    indices = {
        "electron": 0,
        "positive_ion": 1,
        "field": 2,
        "photon": None,
        "positron": None,
    }
    *_, profile_limit = compute_limits(
        frames,
        indices,
        slice(0, 3),
        electron_smooth_sigma=0.0,
        field_smooth_sigma=0.0,
    )
    assert profile_limit == pytest.approx(15.0)


def test_empty_population_gets_a_window_not_a_refusal() -> None:
    # Early in a run there are no photons yet: the panel exists but is empty.
    frames = np.zeros((2, 5, 2, 3), dtype=float)
    frames[:, 0] = 1.0  # energetic electrons
    frames[:, 1] = 1.0  # positive ions
    frames[:, 2] = 2.0  # |E|
    frames[:, 4] = 1.0  # positrons; photons (3) stay zero
    indices = {"electron": 0, "positive_ion": 1, "field": 2,
               "photon": 3, "positron": 4}
    _, density_limits, *_ = compute_limits(
        frames, indices, slice(0, 3),
        electron_smooth_sigma=0.0, field_smooth_sigma=0.0)
    assert density_limits["photon"] == (-3.0, 3.0)
    assert all(np.isfinite(density_limits["positron"]))


def write_capture(
    tmp_path: Path,
    mutate,
    *,
    version: int = 4,
    frame_count: int = 80,
) -> Path:
    capture = tmp_path / "capture"
    (capture / "rrea_video").mkdir(parents=True)
    # The real capture layout: z0 lives in the video metadata, which is the
    # single owner every delivery path reads.
    (capture / "rrea_video" / "video_capture_metadata.json").write_text(
        json.dumps({"altitude_msl_at_z0_m": 0.0}), encoding="utf-8")
    with (capture / "rrea_em_boundary.bin").open("wb") as out:
        out.write(struct.pack("<4q", 0x52454D42, version, NR, NZ))
        out.write(struct.pack("<3d", DR, DZ, Z_LO))
        for k in range(frame_count):
            frame = [0.0] * FRAME_LEN
            frame[0] = k * DT
            mutate(k, frame)
            out.write(struct.pack(f"<{FRAME_LEN}d", *frame))
    return capture


def run_script(
    capture: Path,
    *,
    observer_altitude_km: float = 5.0,
) -> list[dict[str, str]]:
    subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            str(capture),
            "--observer-altitude-km",
            f"{observer_altitude_km:.17g}",
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    with (capture / "rrea_em_on_axis_longitudinal.csv").open(
        newline="", encoding="utf-8"
    ) as handle:
        return list(csv.DictReader(handle))


def test_other_em_boundary_versions_are_rejected(tmp_path, version=3):
    capture = write_capture(tmp_path, lambda _k, _frame: None, version=version)
    result = subprocess.run(
        [sys.executable, str(SCRIPT), str(capture)],
        check=False,
        capture_output=True,
        text=True,
    )
    assert result.returncode != 0
    assert (
        f"unsupported EM boundary record version {version}; expected 4"
        in result.stderr
    )
    assert not (capture / "rrea_em_on_axis_longitudinal.csv").exists()


def test_azimuth_check_refines_both_fields(tmp_path):
    def current(index, frame):
        frame[O_SIDE_BT] = index * 1e-12
    capture = write_capture(tmp_path, current, frame_count=20)
    errors = {}
    for azimuths in (8, 18):
        output = capture / f"observer_{azimuths}.csv"
        subprocess.run([
            sys.executable, str(SCRIPT), str(capture), "--observer-offset-km", "1",
            "--observer-altitude-km", "0.3", "--azimuth-samples", str(azimuths),
            "--convergence-check", "--out", str(output)], check=True, capture_output=True)
        metadata = json.loads(output.with_name(output.stem + "_metadata.json").read_text())
        table = np.genfromtxt(output, delimiter=",", names=True)
        assert np.isfinite(table["by_T"]).all() and np.any(table["by_T"])
        assert table["time_s"][0] == pytest.approx((1000 - NR * DR) / C - DT / 2, abs=1e-20)
        assert metadata["record_mesh"] == [NR, NZ, DR, DZ]  # the figure's resolved band
        errors[azimuths] = [metadata[f"azimuth_convergence_relative_{field}_error"]
                            for field in ("e", "b")]
    # Each error compares N with 2N azimuths: refining N must shrink both.
    assert all(0.0 < fine < coarse for coarse, fine in zip(errors[8], errors[18], strict=True)), errors


def test_static_ring_charge_matches_coulomb(tmp_path):
    ez_surface = 3.0e4
    ring_index = 1  # r_s = 150 m on the top face
    r_s = (ring_index + 0.5) * DR
    z_s = Z_LO + NZ * DZ
    z_obs = 5000.0

    def mutate(_k, frame):
        frame[O_TOP_EZ + ring_index] = ez_surface

    rows = run_script(write_capture(tmp_path, mutate))
    charge = EPS0 * ez_surface * 2.0 * math.pi * r_s * DR
    r_geo = math.hypot(r_s, z_obs - z_s)
    expected = charge * (z_obs - z_s) / (
        4.0 * math.pi * EPS0 * r_geo**3
    )
    late = rows[-1]
    assert float(late["ez_on_axis_total_v_per_m"]) == pytest.approx(
        expected, rel=1e-9
    )
    assert abs(
        float(late["ez_retarded_derivative_kernel_v_per_m"])
    ) < abs(expected) * 1e-9


def test_charge_retardation_kernel_is_in_derivative_column(tmp_path):
    ez_step = 2.0e3
    ring_index = 1
    r_s = (ring_index + 0.5) * DR
    z_s = Z_LO + NZ * DZ
    z_obs = 5000.0

    def mutate(k, frame):
        frame[O_TOP_EZ + ring_index] = ez_step * k

    rows = run_script(write_capture(tmp_path, mutate))
    output_index = 30
    r_geo = math.hypot(r_s, z_obs - z_s)
    cos_alpha = (z_obs - z_s) / r_geo
    ring_over_4pi = 0.5 * r_s * DR
    expected_derivative = (
        ring_over_4pi * cos_alpha * (ez_step / DT) / (C * r_geo)
    )
    row = rows[output_index]
    assert float(row["ez_retarded_derivative_kernel_v_per_m"]) == pytest.approx(
        expected_derivative, rel=2e-9
    )
    assert float(row["ez_on_axis_total_v_per_m"]) == pytest.approx(
        float(row["ez_undifferentiated_kernel_v_per_m"])
        + expected_derivative,
        rel=2e-9,
    )


def test_static_top_er_has_love_magnetic_current_sign(tmp_path):
    er_surface = 2.0e4
    ring_index = 1  # tangential-E node at r_s = 100 m
    r_s = ring_index * DR
    z_s = Z_LO + NZ * DZ
    z_obs = 5000.0

    def mutate(_k, frame):
        frame[O_TOP_ER + ring_index] = er_surface

    rows = run_script(write_capture(tmp_path, mutate))
    r_geo = math.hypot(r_s, z_obs - z_s)
    ring_over_4pi = 0.5 * r_s * DR
    # Top M_theta = -Er and (R_hat x theta_hat)_z = -r_s/R, so
    # their product is positive above the top face.
    expected = ring_over_4pi * r_s * er_surface / r_geo**3
    late = rows[-1]
    assert float(late["ez_on_axis_total_v_per_m"]) == pytest.approx(
        expected, rel=1e-9
    )
    assert abs(
        float(late["ez_retarded_derivative_kernel_v_per_m"])
    ) < abs(expected) * 1e-9


def test_side_btheta_pulse_is_causal_on_half_step_time_axis(tmp_path):
    ring_j = 3  # r = 400 m, z = 300 m side ring
    first_nonzero_frame = 20

    def mutate(k, frame):
        if first_nonzero_frame <= k <= first_nonzero_frame + 2:
            frame[O_SIDE_BT + ring_j] = 1.0e-9

    rows = run_script(write_capture(tmp_path, mutate))
    r_geo = math.hypot(NR * DR, 5000.0 - (Z_LO + ring_j * DZ))
    # Piecewise-linear B begins changing one interval before its first nonzero
    # sample.  Sample k is at (k-1/2)dt, hence the front is (k-3/2)dt.
    source_front = (first_nonzero_frame - 1.5) * DT
    t_arrival = source_front + r_geo / C
    early = [
        abs(float(row["ez_on_axis_total_v_per_m"]))
        for row in rows
        if float(row["time_s"]) < t_arrival
    ]
    late = [
        abs(float(row["ez_on_axis_total_v_per_m"]))
        for row in rows
        if float(row["time_s"]) >= t_arrival
    ]
    assert max(early, default=0.0) == 0.0
    assert max(late, default=0.0) > 0.0
    first_response = min(float(row["time_s"]) for row in rows
                         if abs(float(row["ez_on_axis_total_v_per_m"])) > 0.0)
    assert t_arrival <= first_response <= t_arrival + DT


def test_btheta_derivative_uses_leapfrog_half_step_timestamp(tmp_path):
    ring_j = 1
    z_s = Z_LO + ring_j * DZ
    r_side = NR * DR
    output_index = 40
    target_retarded_time = 19.75 * DT
    target_distance = output_index * DT * C - target_retarded_time * C
    z_obs = z_s + math.sqrt(target_distance**2 - r_side**2)
    b_scale = 1.0e-13

    def mutate(k, frame):
        frame[O_SIDE_BT + ring_j] = b_scale * k * k

    rows = run_script(
        write_capture(tmp_path, mutate),
        observer_altitude_km=z_obs / 1000.0,
    )
    # At t_r=19.75 dt, the half-step axis brackets samples k=20 and 21,
    # giving slope (21^2-20^2)*b_scale/dt = 41*b_scale/dt.  Treating B as
    # integer-time data would instead select the k=19..20 interval (39).
    d_b_dt = 41.0 * b_scale / DT
    ring_over_4pi = 0.5 * r_side * DZ
    expected = -ring_over_4pi * d_b_dt / target_distance
    row = rows[output_index]
    assert float(row["time_s"]) == pytest.approx(output_index * DT)
    assert float(row["ez_on_axis_total_v_per_m"]) == pytest.approx(
        expected, rel=2e-9
    )
    assert float(row["ez_retarded_derivative_kernel_v_per_m"]) == pytest.approx(
        expected, rel=2e-9
    )


def test_observer_series_extends_beyond_source_record_without_extrapolation(
    tmp_path,
):
    last_frame = 9

    def mutate(k, frame):
        # A static top-face charge is enough to prove that delayed source
        # history remains present after the source-record clock ends.
        if k >= 1:
            frame[O_TOP_EZ + 1] = 2.0e3

    capture = write_capture(
        tmp_path,
        mutate,
        frame_count=last_frame + 1,
    )
    rows = run_script(capture)
    source_end = last_frame * DT
    observer_end = float(rows[-1]["time_s"])
    assert observer_end > source_end
    assert float(rows[-1]["ez_on_axis_total_v_per_m"]) != 0.0

    metadata = json.loads(
        (capture / "rrea_em_on_axis_longitudinal_metadata.json").read_text(
            encoding="utf-8"
        )
    )
    assert metadata["propagating_radio_observable"] is False
    assert metadata["post_record_extrapolation"] == "forbidden"
    assert metadata["observer_time_supported_max_s"] == pytest.approx(
        observer_end
    )
    assert metadata["observer_time_supported_max_s"] > source_end


@pytest.mark.parametrize("cloud_result", [False, None, True])
def test_optical_strip_units_values_and_time_axis(monkeypatch, tmp_path, cloud_result):
    import compute_rrea_optical_emissions as optical
    from render_rrea_profiled_video import optical_strip_series

    (tmp_path / "rrea_reduced.csv").touch()
    source = {"t_s": np.array([0.0, 1e-6]), "r337": [2.0, 4.0],
              "swarm": {"note": "swarm unassessed"},
              "r777_mid": [3.0, 6.0], "alt_m": np.array([12.0e3, 12.0e3])}
    transported = {"t_s": np.array([0.0, 10e-6, 20e-6, 23e-6, 40e-6, 50e-6]),
                   "irr337": [0.0, 0.0, 2000.0, 4000.0, 0.0, 0.0],
                   "irr777": [0.0, 0.0, 3000.0, 6000.0, 0.0, 0.0]}
    monkeypatch.setattr(optical, "optical_series", lambda *a, **kw: source)
    monkeypatch.setattr(optical, "scattered_irradiance",
                        lambda *a, **kw: transported if cloud_result else None)
    times, blue, red, title, unit = optical_strip_series(
        tmp_path, cloud_scattering=cloud_result is not False, observer_alt_m=20.0e3)
    if cloud_result:
        # Observer arrival minus the direct 8 km light delay: source time.
        direct_us = 8.0e3 / 299792458.0 * 1e6
        np.testing.assert_allclose(times, np.array([0.0, 10.0, 20.0, 23.0, 40.0, 50.0]) - direct_us)
        np.testing.assert_allclose(blue, [0.0, 0.0, 2.0, 4.0, 0.0, 0.0])
        np.testing.assert_allclose(red, [0.0, 0.0, 3.0, 6.0, 0.0, 0.0])
    else:
        np.testing.assert_allclose(times, [0.0, 1.0])
        np.testing.assert_allclose(blue, [2.0, 4.0])
        np.testing.assert_allclose(red, [3.0, 6.0])
    assert unit == ("mW/m$^2$" if cloud_result else "ph/s")
    assert ("irradiance" if cloud_result else "source rate") in title


@pytest.mark.parametrize("species,density", [("electron", 2.0), ("photon", 5.0)])
def test_band_population_uses_annular_volume_and_reports_selected_edges(species, density):
    from extract_rrea_band_series import band_series
    from rrea_video_stream import VIDEO_V4_FORMAT

    meta = dict(format=VIDEO_V4_FORMAT,
                arrays_per_frame=["n_energetic_e_ge_threshold_m3", "n_positive_ion_m3",
                                  "abs_E_kVpm", "n_photon_ge_threshold_m3",
                                  "n_positron_ge_threshold_m3"],
                nr=3, nz=4, r_min_m=0, r_max_m=6, z_min_m=0, z_max_m=40,
                altitude_msl_at_z0_m=12000)
    frames = np.zeros((1, 5, 4, 3))
    frames[:, 0] = 2.0
    frames[:, 3] = 5.0
    result = band_series(frames, [{"time_s": 1e-6, "step": 400}], meta,
                         species=species, z_lo_m_msl=12010, z_hi_m_msl=12030,
                         r_max_m=5)
    # Two 10-m rows and two full radial cells: radius 4 m, not requested 5 m.
    assert result["n_ge1MeV_real"][0] == pytest.approx(density * math.pi * 4**2 * 20)
    assert (result["band_z_lo_m_msl"], result["band_z_hi_m_msl"],
            result["band_r_max_m"]) == (12010, 12030, 4)


def test_ion_current_rows_are_conduction_current_with_floored_mobility():
    from extract_rrea_band_series import ion_current_row_moments_A_m

    volumes = math.pi * np.diff(np.array([0.0, 2.0, 4.0, 6.0]) ** 2) * 10.0
    ratio = np.array([0.25, 0.01])  # the second row sits below the 0.05 floor
    got = ion_current_row_moments_A_m(
        np.full((2, 3), 1e9), np.full((2, 3), 5e4), ring_volumes_m3=volumes,
        density_ratio=ratio, k_pos_m2_per_vs=1.4e-4, k_neg_m2_per_vs=1.9e-4,
        neg_over_pos=0.5, density_floor=0.05)
    k = 1.4e-4 + 0.5 * 1.9e-4
    row = 1.602176634e-19 * 1e9 * 5e4 * math.pi * 36 * 10
    assert got == pytest.approx([row * k / 0.25, row * k / 0.05], rel=1e-12)


def write_ion_rows(capture, times_s, rows):
    from extract_rrea_band_series import ION_CURRENT_FILE

    (capture / "rrea_video").mkdir(exist_ok=True)
    np.savez(capture / "rrea_video" / ION_CURRENT_FILE, time_s=np.array(times_s),
             step=np.arange(len(times_s)), row_moment_A_m=np.array(rows, dtype=float))


def test_current_strip_takes_low_energy_electrons_as_fluid_minus_ions(tmp_path):
    from render_rrea_profiled_video import current_strip_series

    columns = ["step", "time_s", "global_jz_kinetic_e_A_m", "global_jz_kinetic_e_ge_1MeV_A_m",
               "global_jz_positron_A_m", "global_jz_fluid_A_m", "maxwell_jz_moment_A_m"]
    with open(tmp_path / "rrea_reduced.csv", "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(columns)
        for step, t_s in ((400, 1e-6), (800, 2e-6), (1200, 3e-6)):
            writer.writerow([step, t_s, -2e7, -1.8e7, -1e3, -6e8, -6.2e8])
    write_ion_rows(tmp_path, [1e-6, 3e-6], [[0.4e7, 0.6e7], [1.2e7, 1.8e7]])
    t_us, curves, split = current_strip_series(tmp_path, frames_end_s=3e-6)
    assert "frame-estimated" in split
    assert t_us == pytest.approx([1, 2, 3])
    # kA km; the 1 us ion rows are summed and interpolated onto the reduced rows.
    assert curves["ions"] == pytest.approx([10, 20, 30])
    assert curves["low-energy electrons"] == pytest.approx([590, 580, 570])
    assert curves["total"] == pytest.approx([620] * 3)
    assert curves["tracked (runaway) electrons"] == pytest.approx([20] * 3)
    assert current_strip_series(tmp_path, frames_end_s=10e-6) is None


def test_current_strip_takes_pocket_ions_from_the_engine_split(tmp_path):
    from render_rrea_profiled_video import current_strip_series

    with open(tmp_path / "rrea_reduced.csv", "w", encoding="utf-8") as handle:
        handle.write("step,time_s,global_jz_kinetic_e_A_m,global_jz_kinetic_e_ge_1MeV_A_m,"
                     "global_jz_positron_A_m,global_jz_fluid_A_m,"
                     "global_jz_fluid_electron_A_m,maxwell_jz_moment_A_m\n")
        for step, t_s in ((400, 1e-6), (800, 2e-6)):
            handle.write(f"{step},{t_s},-2e7,-1.8e7,-1e3,-6e8,-5.9e8,-6.2e8\n")
    _, curves, split = current_strip_series(tmp_path)  # no ion file
    assert "engine" in split
    assert curves["ions"] == pytest.approx([10, 10])
    assert curves["low-energy electrons"] == pytest.approx([590, 590])


@pytest.mark.parametrize("overlap", [True, False])
def test_fluid_profile_bins_have_the_engine_heights(overlap):
    from compute_rrea_radio_waveform import fluid_profile_face_weights

    weights = fluid_profile_face_weights(1440, 128, overlap)
    face = np.full(1441, 10000 / 1440)
    face[[0, -1]] *= 0.5
    heights = face @ weights
    assert weights.sum(axis=1) == pytest.approx(np.ones(1441))
    assert heights.sum() == pytest.approx(10000)
    if overlap:  # exact slabs
        assert heights == pytest.approx(np.full(128, 78.125))
    else:  # whole faces to bin j*128//1440: 12/11/11/11 faces
        assert heights[4:8] == pytest.approx(np.array([12, 11, 11, 11]) * 10000 / 1440)


@pytest.mark.parametrize("overlap, fluid_height", [(True, [20, 20]), (False, [15, 25])])
def test_plane_current_strip_divides_each_bin_by_its_height(tmp_path, overlap, fluid_height):
    from render_rrea_profiled_video import plane_current_strip_series

    # nz = 4 rows of 10 m, two 20 m slabs; uniform ion rows u give u/10 A in
    # every slab under either fluid rule.
    header = ["step", "time_s", "z_lo_m", "z_hi_m", "nbins"] + (
        ["fluid_face_overlap"] if overlap else []) + [
        f"{c}_b{b}" for c in ("jz_fluid_A_m", "jz_kinetic_e_A_m", "jz_positron_A_m")
        for b in range(2)]
    (tmp_path / "rrea_video").mkdir()
    with open(tmp_path / "rrea_video" / "current_profile.csv", "w", newline="",
              encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(header)
        for step, t_s in ((400, 1e-6), (800, 2e-6), (1200, 3e-6)):
            writer.writerow([step, t_s, 0, 40, 2] + ([1] if overlap else [])
                            + [-4e5, -2e5, -2e4, -6e4, 0, 0])
    write_ion_rows(tmp_path, [1e-6, 3e-6], [[1e4] * 4, [3e4] * 4])
    t_us, curves, slab = plane_current_strip_series(tmp_path, frames_end_s=3e-6)
    fluid = np.array([4e5, 2e5]) / np.array(fluid_height)
    ion = np.array([1.0, 2.0, 3.0])  # kA, interpolated to 2 us
    assert slab == 20 and t_us == pytest.approx([1, 2, 3])
    assert curves["ions"] == pytest.approx(ion)
    assert curves["low-energy electrons"] == pytest.approx(fluid.max() / 1e3 - ion)
    assert curves["total"] == pytest.approx([max(fluid + [1e3, 3e3]) / 1e3] * 3)
    assert curves["tracked (runaway) electrons"] == pytest.approx([3.0] * 3)


def test_bottom_strips_share_one_time_axis():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from render_rrea_profiled_video import time_synced_strip_axes

    fig = plt.figure()
    axes = time_synced_strip_axes(fig, ["lightcurve", "optical", "current"], (0.0, 720.0))
    # A curve far longer than the window (the cloud-scattered optical tail)
    # is cut at its end and does not widen the axis.
    axes["optical"].plot([0.0, 4500.0], [0.0, 1.0])
    assert all(ax.get_xlim() == (0.0, 720.0) for ax in axes.values())
    # Zooming one strip zooms them all: no strip can have its own time scale.
    axes["current"].set_xlim(60.0, 70.0)
    assert all(ax.get_xlim() == (60.0, 70.0) for ax in axes.values())
    assert all(label.get_visible() for ax in axes.values()
               for label in ax.get_xticklabels())
    plt.close(fig)


@pytest.mark.parametrize("extra,grid", [
    ([], [["electron", "ion", "photon"], ["positron", "abs", "fraction"]]),
    (["rho_C_m3"], [["electron", "ion", "charge", "photon"], ["positron", "abs", "fraction"]]),
    (["rho_C_m3", "n_low_e_m3"],
     [["electron", "low_e", "ion", "charge"], ["photon", "positron", "abs", "fraction"]]),
])
def test_low_energy_electrons_sit_beside_the_ions(extra, grid):
    from render_rrea_profiled_video import frame_array_indices, map_grid
    from rrea_video_stream import VIDEO_V4_FORMAT

    arrays = ["n_energetic_e_ge_threshold_m3", "n_positive_ion_m3", "abs_E_kVpm",
              "n_photon_ge_threshold_m3", "n_positron_ge_threshold_m3", *extra]
    meta = dict(format=VIDEO_V4_FORMAT, arrays_per_frame=arrays)
    indices = frame_array_indices(meta, np.zeros((1, len(arrays), 2, 2)))
    # Captures older than an optional map keep their layout without it.
    assert map_grid(indices, None) == grid
    if "n_low_e_m3" not in extra:
        with pytest.raises(SystemExit):
            map_grid(indices, ["low_e"])
    with pytest.raises(SystemExit):
        frame_array_indices(dict(meta, arrays_per_frame=[*arrays, "n_unknown_m3"]),
                            np.zeros((1, len(arrays) + 1, 2, 2)))


def test_optical_load_reduced_recovers_first_interval(tmp_path):
    from compute_rrea_optical_emissions import load_reduced, native_pair_source_series

    path = tmp_path / "rrea_reduced.csv"
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow([
            "step", "time_s", "ion_pair_source_weight_cumulative",
            "ion_pair_source_z_weighted_m_cumulative", "N_kinetic_e_ge_1MeV_real",
            "transport_energy_loss_eV", "photon_continuous_soft_brems_energy_eV",
        ])
        writer.writerow([50, 1.0e-7, 5.0, 500.0, 1.0, 170.0, 0.0])
        writer.writerow([100, 2.0e-7, 15.0, 2500.0, 2.0, 510.0, 0.0])
    reduced = load_reduced(path)
    assert reduced["time_s"][0] == 0.0
    rate, mean_z = native_pair_source_series(
        reduced["time_s"], reduced["ion_pair_source_weight_cumulative"],
        reduced["ion_pair_source_z_weighted_m_cumulative"], 0.0)
    assert np.trapezoid(rate, reduced["time_s"]) == pytest.approx(15.0, rel=1e-12)
    assert mean_z[0] == pytest.approx(100.0, rel=1e-12)
    # A CSV restarted after a schema archive carries history it cannot resolve.
    header, _, second = path.read_text().splitlines()
    path.write_text(f"{header}\n{second}\n150,3e-07,20.0,3500.0,3.0,680.0,0.0\n")
    with pytest.raises(SystemExit, match="starts at step 100"):
        load_reduced(path)


def test_free_space_arrival_irradiance_conserves_fluence_and_jacobian():
    from compute_rrea_optical_emissions import C, E_PHOTON_337_J, free_space_arrival_irradiance

    t = np.linspace(0.0, 2.0e-5, 201)
    rate = np.full_like(t, 1.0e20)
    for beta in (-0.4, 0.0, 0.5):
        dist = 1.0e4 + beta * C * t
        t_arr, irr = free_space_arrival_irradiance(t, rate, dist, E_PHOTON_337_J, bin_s=1.0e-7)
        expected_fluence = np.trapezoid(
            rate * E_PHOTON_337_J * 1e6 / (4.0 * math.pi * dist * dist), t)
        assert np.sum(irr) * 1.0e-7 == pytest.approx(expected_fluence, rel=1e-12)
        mid = len(irr) // 2
        t_src_mid = (t_arr[mid] - 1.0e4 / C) / (1.0 + beta)
        d_mid = 1.0e4 + beta * C * t_src_mid
        expected_mid = (1.0e20 * E_PHOTON_337_J * 1e6 / (4.0 * math.pi * d_mid**2)) / abs(1.0 + beta)
        assert irr[mid] == pytest.approx(expected_mid, rel=1e-3)
    # Superluminal centroid jump stays strictly monotone, non-negative, and fluence-exact.
    jump_dist = np.where(t < 1.0e-5, 1.2e4, 0.8e4)
    t_arr, irr = free_space_arrival_irradiance(t, rate, jump_dist, E_PHOTON_337_J, bin_s=1.0e-7)
    assert np.all(np.diff(t_arr) > 0.0) and np.all(irr >= 0.0)
    expected = np.trapezoid(rate * E_PHOTON_337_J * 1e6 / (4.0 * math.pi * jump_dist**2), t)
    assert np.sum(irr) * 1.0e-7 == pytest.approx(expected, rel=1e-12)
