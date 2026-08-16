#!/usr/bin/env python3
"""Focused tests for shared production-run inputs; launches no engine."""

from __future__ import annotations

import argparse
import csv
import json
import math
import shutil
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

import rrea_run_support  # noqa: E402

from rrea_cd_contract import (  # noqa: E402
    CD_PLANE_FLUX_V1_HEADER,
    cd_population_ceilings,
)
from rrea_profiled_atmosphere import (  # noqa: E402
    coleman_dwyer_profile_reference,
    conditioned_exponential_seed_energies,
    load_density_ratio_profile,
    load_field_profile,
    load_threshold_profile,
    write_seed_schedule,
)
from rrea_run_support import (  # noqa: E402
    DEFAULT_BASE_INPUT,
    DEFAULT_POPULATION_CONTROL_INTERVAL,
    DEFAULT_SEED_MACRO_COUNT,
    RUN_DIRECTORY_MARKER,
    _manifest_artifact_hashes,
    _validate_inventory_contract,
    population_overrides,
    profiled_overrides,
    prepare_fresh_output_directory,
    redact_command_for_provenance,
    require_schema6_manifest,
    resolved_driver_arguments,
    run_command,
    sha256_file,
    validate_capture_mutation_paths,
    validate_user_warpx_overrides,
)
from run_rrea_profiled_video_capture import (  # noqa: E402
    _restart_command_contract,
    build_cd_plane_z_m,
    build_frame_schedule,
    estimate_video_stream_bytes,
    parse_args,
    plan_cd_plane_flux_trim,
    require_exact_cd_population_ceilings,
    require_identical_file,
    resolve_max_step,
    run_capture,
    write_capture_schedule,
    validate_completed_video_capture,
    validate_restart_capture,
    validate_restart_fingerprints,
    V3_ARRAYS_PER_FRAME,
)


def test_global_defaults_are_loaded_from_json():
    assert DEFAULT_POPULATION_CONTROL_INTERVAL == 10
    assert DEFAULT_SEED_MACRO_COUNT == 1000


def test_capture_defaults_pin_the_dual_source_resolution():
    # These parameters had DISAGREEING defaults between the capture
    # sbatch fallback and the driver argparse literal until 2026-07-26.
    # The sbatch value won (it is what production actually ran); these
    # literal pins are the permanent record of that resolution -- EXCEPT
    # the video grid, where that rule restored a 600 m capture the user
    # had deliberately widened, silently cropping a 22h production frame
    # stream (user 2026-07-27).  FULL-INFO MANDATE since then: the video
    # grid is derived (full domain radius, native pixel counts), its keys
    # are banned from the json; see the derivation tests below.
    capture = rrea_run_support.CAPTURE_DEFAULTS
    for banned in (
        "video_r_max_m", "video_nr", "video_nz",
        "video_r_min_m", "video_z_min_m", "video_z_max_m",
        "n_cell_r", "early_stop_s", "energy_threshold_eV",
    ):
        assert banned not in capture
    assert capture["diag_interval"] == 50
    # The generic default MUST equal the production profile's value. They
    # differed 100x (default 1e14, profile 1e12) until 2026-08-16, and the
    # silent fallback is a demonstrated failure mode, not a hypothetical:
    # hand-built local commands omitted the override, ran 100x-heavy seeds,
    # and their collapse timelines had to be discarded (screening is
    # nonlinear in the seed). Never let these drift apart again.
    assert capture["injected_real_electrons"] == 1.0e12
    assert (capture["injected_real_electrons"]
            == rrea_run_support.RUN_PROFILES["e125_200us_10km"][
                "injected_real_electrons"])
    # Production time/geometry: single-sourced here, mirrored nowhere.
    assert capture["dt_s"] == 2.5e-9
    assert capture["stop_time_s"] == 1.0e-4
    assert capture["domain_radius_m"] == 1200.0
    assert capture["channel_radius_m"] == 42.0
    # Rank-aware grid sizing moved out of the sbatch.
    assert capture["max_grid_size"] == 64
    assert capture["max_grid_size_at_64_ranks"] == 32


def test_run_profile_e125_200us_10km_is_machine_readable():
    profile = rrea_run_support.RUN_PROFILES["e125_200us_10km"]
    assert profile["e0_kv_per_m"] == 125.0
    assert profile["stop_time_s"] == 2.0e-4
    assert profile["domain_radius_m"] == 10000.0
    assert profile["injected_real_electrons"] == 1.0e12
    # 40 steps = 0.1 us at dt 2.5 ns.  A leg killed at walltime loses only the
    # sim time since the last checkpoint, and WarpX 26.06 has no
    # checkpoint-on-signal to fall back on.  Both sides of the trade are
    # MEASURED on v14, not assumed: the saturated rate is ~0.4 us/h (so a
    # 0.5 us cadence was one checkpoint per HOUR of a 2 h leg), and a
    # checkpoint write stalls the loop ~2.0 s on a ~22 s step -- 0.23%
    # overhead to halve the worst-case loss to ~14 min.
    assert profile["checkpoint_interval"] == 40
    # Submission shape (user 2026-08-03): 12 h legs on 32 ranks on the
    # ORDINARY QoS.  legs stays 1 because that is the right default for a
    # FRESH capture, whose length nobody knows yet -- NOT a ban on chaining,
    # which the user allowed 2026-08-13.  A chain is armed once the rate is
    # measured, by passing LEGS (and CHAIN_AFTER) explicitly.
    assert profile["legs"] == 1
    assert profile["leg_ntasks"] == 32
    # An EMPTY leg_qos is the whole point, not an oversight:
    # submit_profiled_video_chain.sh adds --qos only when it is non-empty, so
    # any truthy value here silently reintroduces a QoS override.  Naming
    # "devel" would also cap MaxWall at 02:00:00 under DenyOnLimit, and sbatch
    # REJECTS a longer walltime rather than clamping it -- so these two fields
    # are one decision, and the walltime bound is asserted as a bound.
    assert not profile["leg_qos"]
    assert profile["leg_walltime"] == "12:00:00"
    hours, minutes, seconds = (int(p) for p in profile["leg_walltime"].split(":"))
    assert hours * 3600 + minutes * 60 + seconds <= 12 * 3600
    # n_cell_r and early_stop_s are DERIVED by the driver (native cell
    # size; the absolute EARLY_DENSE_WINDOW_S) -- the profile no longer
    # pins them.
    assert "n_cell_r" not in profile
    assert "early_stop_s" not in profile


def _parse_capture_args(monkeypatch, extra=()):
    import run_rrea_profiled_video_capture as capture_driver

    argv = [
        "run_rrea_profiled_video_capture.py",
        "--warpx-exe", "warpx.exe",
        "--manifest", "manifest.json",
        "--manifest-sha256", "0" * 64,
        "--e0-peak-kv-per-m", "125",
        *extra,
    ]
    monkeypatch.setattr(sys, "argv", argv)
    return capture_driver.parse_args()


def test_driver_resolves_capture_defaults_from_the_single_source(monkeypatch):
    # Token identity is the restart contract: whatever launch path fills a
    # parameter, the resolved value must be the json's -- these literals
    # are the sbatch-effective production values, on EVERY path now.
    args = _parse_capture_args(monkeypatch)
    assert args.dt_s == 2.5e-9
    assert args.stop_time_s == 1.0e-4
    assert args.early_stop_s == 1.0e-5
    assert args.domain_radius_m == 1200.0
    assert args.n_cell_r == 240
    assert args.n_cell_z == 1000
    assert args.channel_radius_m == 42.0
    assert args.energy_threshold_eV == 1.0e6
    assert args.diag_interval == 50
    # FULL-INFO MANDATE: full domain radius, native pixel counts -- all
    # derived, never stored defaults.
    assert args.video_r_max_m == args.domain_radius_m
    assert args.video_nr == args.n_cell_r
    assert args.video_nz == args.n_cell_z
    assert args.video_z_max_m == 7000.0
    assert args.early_frames == 120
    assert args.late_frames == 1600
    assert args.injected_real_electrons == 1.0e12
    # 200 = the AMReX default; 20 (2026-07-26..08-15) starved the bottom
    # solve, whose failures AMReX swallows silently -- prime suspect in the
    # t=8.5 us MLMG abort. Never re-tighten without a measured reason.
    assert args.poisson_max_bottom_iterations == 200
    assert args.macro_count == 1000
    # The population target is deliberately NOT pinned as a literal: it is
    # a user-tuned sizing knob and changing it must touch ONLY the json
    # (user 2026-07-28).  This asserts the plumbing, not the value.
    assert args.population_target_electron_macros == (
        rrea_run_support.DEFAULT_POPULATION_TARGET_ELECTRON_MACROS)
    # Rank-aware grid sizing, previously sbatch-only logic.
    assert args.max_grid_size == 64
    assert _parse_capture_args(
        monkeypatch, ("--ranks", "64")).max_grid_size == 32
    assert _parse_capture_args(
        monkeypatch, ("--ranks", "64", "--max-grid-size", "16")
    ).max_grid_size == 16


def test_driver_resolution_matches_the_production_submission(monkeypatch):
    # The exact e125_200us_10km submission (v10 lineage): explicit profile
    # values win, everything else comes from capture_defaults, and the
    # resolved numbers equal the values recorded in the run's command.json.
    args = _parse_capture_args(monkeypatch, (
        "--stop-time-s", "2.0e-4",
        "--domain-radius-m", "10000",
        "--n-cell-r", "2000",
        "--injected-real-electrons", "1e12",
        "--checkpoint-interval", "40",
        "--ranks", "64",
    ))
    assert args.stop_time_s == 2.0e-4
    # The dense video window is the absolute 10 us that spans the
    # multiplication peak, NOT a fraction of this 200 us stop.  Nothing
    # asserted this before, which is how the window silently regressed to
    # 2 us when the profile's stop moved from 1 ms to 200 us.
    assert args.early_stop_s == 1.0e-5
    assert args.domain_radius_m == 10000.0
    assert args.n_cell_r == 2000
    assert args.injected_real_electrons == 1.0e12
    assert args.checkpoint_interval == 40
    assert args.max_grid_size == 32
    assert args.dt_s == 2.5e-9
    assert args.diag_interval == 50
    assert args.population_target_electron_macros == (
        rrea_run_support.DEFAULT_POPULATION_TARGET_ELECTRON_MACROS)
    # FULL-INFO MANDATE on the 10 km domain: frames span all 10 km at the
    # native 2000-column resolution -- there is no capture-radius knob, so
    # any display radius stays renderable later (user 2026-07-27).
    assert args.video_r_max_m == 10000.0
    assert args.video_nr == 2000
    assert args.video_nz == 1000
    # Deliberate pixel-count override (the C&D campaign thumbnail grid).
    assert _parse_capture_args(monkeypatch, (
        "--video-nr", "64", "--video-nz", "128",
    )).video_nr == 64


def test_defaults_reject_a_profile_pinning_the_dense_window(tmp_path):
    # The dense window is ALWAYS the absolute EARLY_DENSE_WINDOW_S for
    # production.  A profile that pins early_stop_s is exactly how it drifted
    # from 10 us to 2 us, so the loader refuses the key outright rather than
    # letting a profile quietly win over the constant.
    path = _defaults_with_extra_key(
        tmp_path,
        lambda p: p["run_profiles"]["e125_200us_10km"].__setitem__(
            "early_stop_s", 2.0e-6),
    )
    with pytest.raises(SystemExit, match="early_stop_s"):
        rrea_run_support.load_rrea_defaults(path)


def test_field_model_identity_is_pinned_and_fail_closed(tmp_path, monkeypatch):
    # The field MODEL is immutable physics identity (physics_config v2 in the
    # engine); a run-derived QE-ordering status never enters any config.  The
    # default is and stays the QE conductivity-Poisson model until the
    # finite-speed branch passes its promotion gates.
    assert rrea_run_support.CAPTURE_DEFAULTS["field_model"] == (
        rrea_run_support.FIELD_MODEL_QE
    )
    assert rrea_run_support.SUPPORTED_FIELD_MODELS == frozenset(
        (rrea_run_support.FIELD_MODEL_QE,)
    )
    # The reserved Maxwell spelling is rejected at load, not deferred to the
    # engine: a defaults edit cannot pre-enable the unimplemented branch.
    path = _defaults_with_extra_key(
        tmp_path,
        lambda p: p["capture_defaults"].__setitem__(
            "field_model", rrea_run_support.FIELD_MODEL_MAXWELL_RESERVED),
    )
    with pytest.raises(SystemExit, match="not implemented"):
        rrea_run_support.load_rrea_defaults(path)
    # The driver resolves the model from the single source and passes it as
    # a protected rrea.* deck key, so --extra-warpx-arg cannot override it.
    args = _parse_capture_args(monkeypatch, ())
    assert args.field_model == rrea_run_support.FIELD_MODEL_QE
    with pytest.raises(SystemExit, match="protected"):
        rrea_run_support.validate_user_warpx_overrides(
            ["rrea.field_model=maxwell_rz_yee_material_coupled"]
        )


def test_defaults_reject_video_grid_keys_in_json(tmp_path):
    for banned in (
        "video_r_max_m", "video_nr", "video_nz",
        "video_r_min_m", "video_z_min_m", "video_z_max_m",
    ):
        path = _defaults_with_extra_key(
            tmp_path,
            lambda p, k=banned: p["capture_defaults"].__setitem__(k, 600),
        )
        with pytest.raises(SystemExit, match="FULL-INFO MANDATE"):
            rrea_run_support.load_rrea_defaults(path)


def test_derived_capture_parameters(monkeypatch):
    # One-sane-value knobs are derived, and the flags still allow a
    # deliberate study override.
    args = _parse_capture_args(monkeypatch, ("--domain-radius-m", "10000"))
    assert args.n_cell_r == 2000                      # native 5 m cells
    assert args.early_stop_s == 1.0e-5                # absolute 10 us window
    assert args.energy_threshold_eV == 1.0e6          # frozen contract
    assert args.video_z_max_m == 7000.0               # = domain_height_m
    assert args.video_r_min_m == 0.0 and args.video_z_min_m == 0.0
    # The ambient-field taper is ALWAYS on: 0.2 x domain -> domain edge
    # (the v6-v8 chains silently ran laterally uniform; never again).
    assert args.field_taper_r_start_m == 2000.0
    assert args.field_taper_r_end_m == 10000.0
    # The dense window is ABSOLUTE: the same 10 us whether the run stops at
    # 100 us, 200 us or 1 ms.  It used to be stop_time_s/100, which silently
    # shrank the window to 2 us when the production profile moved from a 1 ms
    # to a 200 us stop -- the v13 capture is scheduled with that 2 us window.
    args = _parse_capture_args(monkeypatch, (
        "--stop-time-s", "1e-3", "--n-cell-r", "1000",
    ))
    assert args.early_stop_s == 1.0e-5
    assert args.n_cell_r == 1000
    # Shorter than the window: split in half rather than abort on the
    # stop_time_s > early_stop_s check.
    assert _parse_capture_args(
        monkeypatch, ("--stop-time-s", "4e-6")).early_stop_s == 2.0e-6
    # An explicit study override still wins over the derivation.
    assert _parse_capture_args(
        monkeypatch, ("--early-stop-s", "3e-6")).early_stop_s == 3.0e-6


def _defaults_with_extra_key(tmp_path, mutate):
    payload = json.loads(
        rrea_run_support.DEFAULTS_PATH.read_text(encoding="utf-8")
    )
    mutate(payload)
    path = tmp_path / "rrea_defaults.json"
    path.write_text(json.dumps(payload), encoding="utf-8")
    return path


def test_defaults_reject_unknown_keys_everywhere(tmp_path):
    # A typo'd key must fail LOUD at load, never be silently ignored with
    # the real default silently applied -- the exact confusion mode this
    # file exists to prevent.
    with pytest.raises(SystemExit, match="population_traget"):
        rrea_run_support.load_rrea_defaults(_defaults_with_extra_key(
            tmp_path, lambda p: p.update({"population_traget": 5})))
    with pytest.raises(SystemExit, match="video_nrr"):
        rrea_run_support.load_rrea_defaults(_defaults_with_extra_key(
            tmp_path,
            lambda p: p["capture_defaults"].update({"video_nrr": 9})))
    with pytest.raises(SystemExit, match="stop_tim"):
        rrea_run_support.load_rrea_defaults(_defaults_with_extra_key(
            tmp_path,
            lambda p: p["run_profiles"]["e125_200us_10km"].update(
                {"stop_tim": 1.0})))


def test_resolved_driver_argument_snapshot_is_json_safe_and_filters_secrets(tmp_path):
    snapshot = resolved_driver_arguments(
        argparse.Namespace(
            output_dir=tmp_path / "run" / "capture",
            overwrite_output=True,
            values=(1, 2),
            access_token="must-not-appear",
            extra_warpx_arg=["warpx.verbose=1", "service_token=must-not-appear"],
        )
    )
    assert snapshot["output_dir"] == str((tmp_path / "run" / "capture").resolve())
    assert snapshot["values"] == [1, 2]
    assert "access_token" not in snapshot
    assert snapshot["extra_warpx_arg"][-1] == "service_token=<redacted>"
    json.dumps(snapshot, allow_nan=False)


def test_video_v3_size_uses_all_five_arrays():
    # 2 frames x 5 v3 arrays x 3 x 4 cells x 8 bytes, computed by hand.
    assert estimate_video_stream_bytes(2, 3, 4) == 960


def test_minimal_video_schedule_has_three_physical_frames_for_four_views():
    rows, render_map = build_frame_schedule(
        dt_s=2.5e-9,
        early_frames=2,
        late_frames=2,
        early_stop_s=1.0e-6,
        final_time_s=1.0e-5,
    )
    assert [row["step"] for row in rows] == [1, 400, 4000]
    segments = render_map["segments"]
    assert [
        frame["capture_index"]
        for frame in segments["early_dense"]["frames"]
    ] == [0, 1]
    assert [
        frame["capture_index"]
        for frame in segments["late"]["frames"]
    ] == [1, 2]
    assert sum(len(segment["frames"]) for segment in segments.values()) == 4


def _write_video_v3_fixture(
    output: Path, steps: list[int], *, binary_frame_count: int | None = None
) -> None:
    video = output / "rrea_video"
    video.mkdir(parents=True)
    (video / "video_capture_metadata.json").write_text(
        json.dumps(
            {
                "format": "rrea_video_frames_binary_v3",
                "arrays_per_frame": list(V3_ARRAYS_PER_FRAME),
                "nr": 2,
                "nz": 3,
                "real_size_bytes": 8,
            }
        ),
        encoding="utf-8",
    )
    csv_body = "step\n" + "".join(f"{step}\n" for step in steps)
    for name in (
        "video_frame_metadata.csv",
        "particle_moments.csv",
        "field_direction_moments.csv",
    ):
        (video / name).write_text(csv_body, encoding="utf-8")
    frame_count = len(steps) if binary_frame_count is None else binary_frame_count
    (video / "video_frames.bin").write_bytes(b"\0" * (frame_count * 5 * 2 * 3 * 8))


def test_completed_video_capture_reports_actual_physical_count(tmp_path):
    output = tmp_path / "capture"
    _write_video_v3_fixture(output, [1, 400, 4000])
    assert validate_completed_video_capture(output, [1, 400, 4000]) == 3


def test_completed_video_capture_rejects_missing_scheduled_frame(tmp_path):
    output = tmp_path / "capture"
    _write_video_v3_fixture(output, [1, 4000])
    with pytest.raises(SystemExit, match="do not exactly match scheduled"):
        validate_completed_video_capture(output, [1, 400, 4000])


def test_completed_video_capture_rejects_incomplete_v3_binary(tmp_path):
    output = tmp_path / "capture"
    _write_video_v3_fixture(output, [1, 400, 4000], binary_frame_count=2)
    with pytest.raises(SystemExit, match="require exactly"):
        validate_completed_video_capture(output, [1, 400, 4000])


def test_restart_video_real_size_requires_exact_json_integer(tmp_path):
    output = tmp_path / "capture"
    video = output / "rrea_video"
    video.mkdir(parents=True)
    (output / "rrea_reduced.csv").write_text("step\n0\n", encoding="utf-8")
    for name in (
        "video_frame_metadata.csv",
        "particle_moments.csv",
        "field_direction_moments.csv",
    ):
        (video / name).write_text("step\n0\n", encoding="utf-8")
    (video / "video_frames.bin").write_bytes(b"")
    (video / "video_capture_metadata.json").write_text(
        json.dumps(
            {
                "format": "rrea_video_frames_binary_v3",
                "arrays_per_frame": list(V3_ARRAYS_PER_FRAME),
                "nr": 1,
                "nz": 1,
                "real_size_bytes": 8.5,
            }
        ),
        encoding="utf-8",
    )
    with pytest.raises(SystemExit, match="exact JSON integer"):
        validate_restart_capture(output, 0)


def test_user_override_requires_complete_unprotected_token():
    assert validate_user_warpx_overrides(["warpx.verbose=1"]) == [
        "warpx.verbose=1"
    ]
    with pytest.raises(SystemExit, match="complete key=value"):
        validate_user_warpx_overrides(["diag1"])
    with pytest.raises(SystemExit, match="protected production key"):
        validate_user_warpx_overrides(["warpx.const_dt=1e-9"])
    with pytest.raises(SystemExit, match="sensitive key"):
        validate_user_warpx_overrides(["service_token=do-not-record"])
    assert redact_command_for_provenance(
        ["warpx.rz", "service_token=do-not-record", "warpx.verbose=1"]
    ) == ["warpx.rz", "service_token=<redacted>", "warpx.verbose=1"]


def test_profiled_overrides_consumes_verified_digest_without_manifest_reread(
    monkeypatch, tmp_path
):
    def unexpected_manifest_read(*_args, **_kwargs):
        raise AssertionError("shared override builder must not revalidate the manifest")

    monkeypatch.setattr(
        rrea_run_support,
        "require_schema6_manifest",
        unexpected_manifest_read,
    )
    args = SimpleNamespace(
        channel_length_m=400.0,
        macro_count=100,
        field_profile=tmp_path / "field.csv",
        density_profile=tmp_path / "density.csv",
        manifest=tmp_path / "manifest.json",
        diag_interval=20,
        n_cell_r=4,
        n_cell_z=8,
        dt_s=1.0e-9,
        domain_radius_m=1200.0,
    )
    region = SimpleNamespace(
        bottom_altitude_m=9000.0,
        top_altitude_m=10_000.0,
        injection_z_m=0.0,
    )
    overrides = profiled_overrides(
        args=args,
        case_id="case",
        run_dir=tmp_path / "run",
        schedule=tmp_path / "schedule.csv",
        e0_v_per_m=105_000.0,
        injected_real_electrons=100.0,
        region=region,
        stop_time_s=1.0e-6,
        max_step=1000,
        verified_manifest_sha256="a" * 64,
        population_target=0.0,
    )
    assert "rrea.interaction_table_manifest_sha256=" + "a" * 64 in overrides


@pytest.mark.parametrize(
    "token",
    [
        "rrea.enable=0",
        "warpx.do_electrostatic=none",
        "warpx.poisson_solver=fft",
        "warpx.n_rz_azimuthal_modes=2",
        "amr.n_cell=1 1",
        "geometry.prob_lo=0 0",
        "boundary.field_lo=periodic periodic",
        "algo.particle_shape=3",
        "particles.deposit_on_main_grid=0",
        "species.mass=1",
        "rrea_electrons.do_not_deposit=1",
        "rrea_photons.do_not_gather=1",
        "rrea_positrons.pusher=boris",
        "diagnostics.diags_names=none",
        "diag2.intervals=1",
        "chk.intervals=1",
        "my_constants.domain_radius_m=1",
    ],
)
def test_user_override_blocks_every_protected_namespace(token):
    with pytest.raises(SystemExit, match="protected production key"):
        validate_user_warpx_overrides([token])


def _defaults_with_factors(tmp_path, electron, photon, positron):
    payload = json.loads(
        rrea_run_support.DEFAULTS_PATH.read_text(encoding="utf-8")
    )
    payload["population_ceiling_factors"] = {
        "electron": electron,
        "photon": photon,
        "positron": positron,
    }
    path = tmp_path / "rrea_defaults.json"
    path.write_text(json.dumps(payload), encoding="utf-8")
    return path


def test_defaults_reject_ceiling_factors_that_can_trip_in_healthy_runs(tmp_path):
    # Photon factor 2.0 hard-aborted the 2026-07-26 E125 1 ms production leg
    # at t=9.5 us: photons are never rouletted and pass several times the
    # electron target, so their strict backstop needs wide headroom.
    with pytest.raises(SystemExit, match="photon ceiling factor"):
        rrea_run_support.load_rrea_defaults(
            _defaults_with_factors(tmp_path, 2.0, 2.0, 24.0)
        )
    with pytest.raises(SystemExit, match="positron ceiling factor"):
        rrea_run_support.load_rrea_defaults(
            _defaults_with_factors(tmp_path, 2.0, 64.0, 4.0)
        )
    # The engine rejects a rouletted-species ceiling below 2x its target at
    # startup; catching it at config load turns that into a submit-time error.
    with pytest.raises(SystemExit, match="electron ceiling factor"):
        rrea_run_support.load_rrea_defaults(
            _defaults_with_factors(tmp_path, 1.5, 64.0, 24.0)
        )
    loaded = rrea_run_support.load_rrea_defaults(
        _defaults_with_factors(tmp_path, 2.0, 64.0, 24.0)
    )
    assert loaded["population_ceiling_factors"]["photon"] == 64.0


def test_adaptive_resample_derives_never_trip_ceilings_for_all_species():
    target = 1_000_000
    values = population_overrides(
        population_target=target,
        control_interval=10,
        split_min_weight=1.0e9,
    )
    assert "rrea.population_ceiling_policy=adaptive_resample_v1" in values
    ceilings = {
        species: next(
            int(value.split("=", 1)[1])
            for value in values
            if value.startswith(f"rrea.max_{species}_macros=")
        )
        for species in ("electron", "photon", "positron")
    }
    assert ceilings["electron"] >= (
        rrea_run_support.MIN_ELECTRON_CEILING_FACTOR * target
    )
    for species in ("photon", "positron"):
        assert ceilings[species] >= (
            rrea_run_support.MIN_UNROULETTED_CEILING_FACTOR * target
        )


def test_reference_run_strict_ceilings_are_explicit():
    values = population_overrides(
        population_target=0,
        control_interval=10,
        split_min_weight=1.0,
        strict_ceilings={"electron": 5_000_000, "photon": 10_000_000, "positron": 2_500_000},
    )
    assert "rrea.max_electron_macros=5000000" in values
    assert "rrea.max_photon_macros=10000000" in values


def test_safe_output_replacement_requires_root_marker_and_opt_in(tmp_path):
    root = tmp_path / "runs"
    output = root / "case"
    prepared = prepare_fresh_output_directory(output, run_root=root, overwrite=False)
    (prepared / "result.txt").write_text("owned")
    with pytest.raises(SystemExit, match="overwrite-output"):
        prepare_fresh_output_directory(output, run_root=root, overwrite=False)
    prepare_fresh_output_directory(output, run_root=root, overwrite=True)
    assert not (output / "result.txt").exists()
    unowned = root / "unowned"
    unowned.mkdir()
    (unowned / "data.txt").write_text("user")
    with pytest.raises(SystemExit, match="unowned"):
        prepare_fresh_output_directory(unowned, run_root=root, overwrite=True)
    with pytest.raises(SystemExit, match="strictly below"):
        prepare_fresh_output_directory(root, run_root=root, overwrite=True)


def test_safe_output_rejects_marker_copied_from_another_directory(tmp_path):
    root = tmp_path / "runs"
    owned = prepare_fresh_output_directory(root / "owned", run_root=root, overwrite=False)
    forged = root / "forged"
    forged.mkdir()
    shutil.copyfile(owned / RUN_DIRECTORY_MARKER, forged / RUN_DIRECTORY_MARKER)
    (forged / "data.txt").write_text("keep")
    with pytest.raises(SystemExit, match="does not match"):
        prepare_fresh_output_directory(forged, run_root=root, overwrite=True)
    assert (forged / "data.txt").read_text() == "keep"


def test_safe_output_rejects_linked_marker(tmp_path):
    root = tmp_path / "runs"
    output = root / "linked-marker"
    output.mkdir(parents=True)
    target = tmp_path / "marker.json"
    target.write_text(
        json.dumps(
            {
                "format": "rrea_run_directory_v1",
                "output_dir": str(output.resolve()),
                "run_root": str(root.resolve()),
            }
        )
    )
    try:
        (output / RUN_DIRECTORY_MARKER).symlink_to(target)
    except OSError as exc:
        pytest.skip(f"this host cannot create a test symlink: {exc}")
    with pytest.raises(SystemExit, match="missing or linked"):
        prepare_fresh_output_directory(output, run_root=root, overwrite=True)


def test_safe_output_rejects_nested_link_before_recursive_replacement(tmp_path):
    root = tmp_path / "runs"
    output = prepare_fresh_output_directory(
        root / "owned-with-link", run_root=root, overwrite=False
    )
    external = tmp_path / "external-data"
    external.mkdir()
    (external / "must_survive.txt").write_text("keep")
    try:
        (output / "nested-link").symlink_to(external, target_is_directory=True)
    except OSError as exc:
        pytest.skip(f"this host cannot create a test directory symlink: {exc}")
    with pytest.raises(SystemExit, match="link/reparse entry"):
        prepare_fresh_output_directory(output, run_root=root, overwrite=True)
    assert (external / "must_survive.txt").read_text() == "keep"


def test_manifest_inventory_contract_rejects_omission_addition_and_mismatch():
    artifact_sha = "1" * 64
    manifest_sha = "2" * 64
    artifacts = {"tables/a.csv": artifact_sha}
    valid = [
        (artifact_sha, Path("tables/a.csv")),
        (manifest_sha, Path("manifest.json")),
    ]
    assert _validate_inventory_contract(artifacts, valid, manifest_sha) == {
        **artifacts,
        "manifest.json": manifest_sha,
    }
    with pytest.raises(SystemExit, match="missing"):
        _validate_inventory_contract(artifacts, valid[1:], manifest_sha)
    with pytest.raises(SystemExit, match="extra"):
        _validate_inventory_contract(
            artifacts, [*valid, ("3" * 64, Path("extra.csv"))], manifest_sha
        )
    with pytest.raises(SystemExit, match="disagrees"):
        _validate_inventory_contract(
            artifacts,
            [("4" * 64, Path("tables/a.csv")), valid[1]],
            manifest_sha,
        )


def test_manifest_artifact_collector_rejects_path_escape():
    with pytest.raises(SystemExit, match="unsafe artifact path"):
        _manifest_artifact_hashes(
            {"artifact": {"path": "../escape.csv", "sha256": "1" * 64}}
        )


def test_manifest_validation_rehashes_artifacts_on_every_call(tmp_path):
    bundle = tmp_path / "schema6"
    tables = bundle / "tables"
    tables.mkdir(parents=True)
    artifacts = []
    inventory = []
    for index in range(46):
        relative = Path("tables") / f"artifact_{index:02d}.dat"
        artifact = bundle / relative
        artifact.write_bytes(f"frozen-{index}\n".encode())
        digest = sha256_file(artifact)
        artifacts.append({"path": relative.as_posix(), "sha256": digest})
        inventory.append((digest, relative.as_posix()))

    manifest = bundle / "manifest.json"
    manifest.write_text(
        json.dumps(
            {
                "schema_version": 6,
                "transport_model": "rrea_mc_pic_v6_geant4_10_7_4p04",
                "hard_moller_mfp_scale": 1.0,
                "electron_collision_loss_scale": 1.0,
                "electron_scattering_theta_scale": 1.0,
                "artifacts": artifacts,
            },
            sort_keys=True,
        ),
        encoding="utf-8",
    )
    manifest_sha = sha256_file(manifest)
    inventory.append((manifest_sha, "manifest.json"))
    (bundle / "SHA256SUMS.txt").write_text(
        "".join(f"{digest}  {relative}\n" for digest, relative in inventory),
        encoding="utf-8",
    )

    # A synthetic bundle is by definition not the installed one; this test is
    # about artifact re-hashing, not deployment identity.
    assert require_schema6_manifest(
        manifest, manifest_sha, allow_foreign_bundle=True) == manifest_sha
    (tables / "artifact_00.dat").write_bytes(b"mutated after validation\n")
    with pytest.raises(SystemExit, match="artifact SHA mismatch"):
        require_schema6_manifest(manifest, manifest_sha, allow_foreign_bundle=True)


def test_run_command_records_resolved_launch_environment_and_per_attempt_exits(tmp_path):
    command = [sys.executable, "-c", "pass"]
    run_command(command, tmp_path, 7)
    (tmp_path / "profiled_video_capture_summary.json").write_text("stale")
    (tmp_path / "run_finalized.json").write_text("stale")
    run_command(
        command,
        tmp_path,
        7,
        completion_artifacts_to_invalidate=(
            "profiled_video_capture_summary.json",
            "run_finalized.json",
        ),
    )
    first = json.loads(
        (tmp_path / "command_attempts" / "attempt_0001.json").read_text()
    )
    assert first["environment"]["OMP_NUM_THREADS"] == "7"
    assert (tmp_path / "command_attempts" / "exit_0001.json").exists()
    assert (tmp_path / "command_attempts" / "exit_0002.json").exists()
    latest_exit = json.loads((tmp_path / "command_exit.json").read_text())
    assert Path(latest_exit["attempt_record"]).name == "attempt_0002.json"
    assert not (tmp_path / "command_in_progress.json").exists()
    assert not (tmp_path / "profiled_video_capture_summary.json").exists()
    assert not (tmp_path / "run_finalized.json").exists()


def test_restart_mutation_rejects_linked_artifact(tmp_path):
    capture = tmp_path / "capture"
    capture.mkdir()
    external = tmp_path / "external.csv"
    external.write_text("must survive", encoding="utf-8")
    linked = capture / "rrea_reduced.csv"
    try:
        linked.symlink_to(external)
    except OSError as exc:
        pytest.skip(f"this host cannot create a test symlink: {exc}")
    with pytest.raises(SystemExit, match="link/reparse boundary"):
        validate_capture_mutation_paths(capture, (linked,))
    assert external.read_text(encoding="utf-8") == "must survive"


def test_run_capture_rejects_lexical_output_link_before_resolve(tmp_path):
    run_root = tmp_path / "runs"
    run_root.mkdir()
    external = tmp_path / "external"
    external.mkdir()
    linked_parent = run_root / "linked"
    try:
        linked_parent.symlink_to(external, target_is_directory=True)
    except OSError as exc:
        pytest.skip(f"this host cannot create a test directory symlink: {exc}")
    args = argparse.Namespace(
        warpx_exe=tmp_path / "missing-warpx",
        output_dir=linked_parent / "capture",
        base_input=tmp_path / "missing-inputs",
        manifest=tmp_path / "missing-manifest",
        field_profile=tmp_path / "missing-field",
        density_profile=tmp_path / "missing-density",
        run_root=run_root,
        restart_checkpoint=None,
        checkpoint_prefix=None,
    )
    with pytest.raises(SystemExit, match="symlink/reparse boundary"):
        run_capture(args)


def test_run_capture_executes_no_follow_preflight_before_input_checks(
    tmp_path, monkeypatch
):
    run_root = tmp_path / "runs"
    linked_parent = run_root / "linked"
    linked_parent.mkdir(parents=True)
    original = rrea_run_support._is_link_or_reparse
    monkeypatch.setattr(
        rrea_run_support,
        "_is_link_or_reparse",
        lambda path: path == linked_parent or original(path),
    )
    args = argparse.Namespace(
        warpx_exe=tmp_path / "missing-warpx",
        output_dir=linked_parent / "capture",
        base_input=tmp_path / "missing-inputs",
        manifest=tmp_path / "missing-manifest",
        field_profile=tmp_path / "missing-field",
        density_profile=tmp_path / "missing-density",
        run_root=run_root,
        restart_checkpoint=None,
        checkpoint_prefix=None,
    )
    with pytest.raises(SystemExit, match="symlink/reparse boundary"):
        run_capture(args)


def test_conditioned_cd_spectrum_is_bounded_stratified_and_permuted():
    first = conditioned_exponential_seed_energies(10_000, realization_id=0)
    second = conditioned_exponential_seed_energies(10_000, realization_id=1)
    assert min(first) >= 1.0e3
    assert max(first) <= 1.0e10
    assert first != second
    assert sorted(first) == sorted(second)
    assert math.isclose(sum(first) / len(first), 7.2e6, rel_tol=2.0e-3)
    survival_min = math.exp(-1.0e3 / 7.2e6)
    survival_max = math.exp(-1.0e10 / 7.2e6)
    exact_quantiles = [
        -7.2e6
        * math.log(
            survival_min
            - ((index + 0.5) / len(first)) * (survival_min - survival_max)
        )
        for index in range(len(first))
    ]
    assert sorted(first) == exact_quantiles

    def correlation(left, right):
        left_mean = sum(left) / len(left)
        right_mean = sum(right) / len(right)
        numerator = sum(
            (x - left_mean) * (y - right_mean)
            for x, y in zip(left, right, strict=True)
        )
        denominator = math.sqrt(
            sum((x - left_mean) ** 2 for x in left)
            * sum((y - right_mean) ** 2 for y in right)
        )
        return numerator / denominator

    energy_rank = {
        energy: rank for rank, energy in enumerate(sorted(first))
    }
    ranks = [energy_rank[energy] for energy in first]
    radial_positions = [math.sqrt((index + 0.5) / len(first)) for index in range(len(first))]
    assert abs(correlation(list(range(len(first))), ranks)) < 0.03
    assert abs(correlation(radial_positions, first)) < 0.03


def test_cd_schedule_is_fixed_z_unit_weight_and_uses_requested_radius(tmp_path):
    schedule = tmp_path / "seeds.csv"
    energies = conditioned_exponential_seed_energies(8, realization_id=3)
    write_seed_schedule(
        schedule,
        case_id="cd",
        injection_z_m=123.0,
        macro_count=8,
        total_weight_real_electrons=8.0,
        source_radius_m=17.0,
        kinetic_energies_eV=energies,
        fixed_axial_position=True,
    )
    with schedule.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    assert {float(row["z_m"]) for row in rows} == {123.0}
    assert {float(row["source_radius_m"]) for row in rows} == {17.0}
    assert {float(row["weight_real_electrons"]) for row in rows} == {1.0}
    assert [float(row["kinetic_energy_eV"]) for row in rows] == energies


def test_cd_plane_set_contains_equilibration_positions():
    reference = coleman_dwyer_profile_reference(
        field=load_field_profile(),
        density_ratio=load_density_ratio_profile(),
        threshold_profile=load_threshold_profile(),
        e0_peak_v_per_m=110000.0,
    )
    assert reference is not None
    planes = build_cd_plane_z_m(reference, 1000)
    assert planes == sorted(set(planes))
    for key in ("altitude_at_s284_2p5_m", "altitude_at_s284_3p75_m"):
        target = reference[key] - 9000.0
        assert any(math.isclose(plane, target, abs_tol=1.0e-8) for plane in planes)


def test_cd_population_ceilings_follow_conservative_rounding_rule():
    ceilings = cd_population_ceilings(100_000, 196.44)
    assert ceilings == {
        "electron": 99_000_000,
        "photon": 198_000_000,
        "positron": 50_000_000,
    }
    assert require_exact_cd_population_ceilings(
        {"electron": None, "photon": None, "positron": None}, ceilings
    ) == ceilings
    with pytest.raises(SystemExit, match="may not be overridden"):
        require_exact_cd_population_ceilings(
            {**ceilings, "electron": ceilings["electron"] + 1_000_000}, ceilings
        )


def test_max_step_must_reach_configured_stop_time():
    assert resolve_max_step(None, 20.0e-6, 2.5e-9) == 8000
    assert resolve_max_step(8001, 20.0e-6, 2.5e-9) == 8001
    with pytest.raises(SystemExit, match="cannot reach"):
        resolve_max_step(7999, 20.0e-6, 2.5e-9)


@pytest.mark.parametrize("bad", [0.0, -1.0, math.inf, math.nan])
def test_cd_population_ceilings_reject_invalid_multiplication(bad):
    with pytest.raises(ValueError, match="finite and positive"):
        cd_population_ceilings(100_000, bad)


def test_cd_200k_seed_escalation_requires_explicit_flag_and_reason(monkeypatch):
    common = [
        "capture",
        "--warpx-exe",
        "warpx.rz",
        "--manifest",
        "manifest.json",
        "--manifest-sha256",
        "a" * 64,
        "--e0-peak-kv-per-m",
        "105",
        "--seed-source-model",
        "coleman_dwyer_7p2mev",
    ]
    monkeypatch.setattr(
        sys,
        "argv",
        [
            *common,
            "--cd-seed-escalation-200k",
            "--cd-seed-escalation-reason",
            "ten 100k realizations exceeded the 3 percent CI gate",
        ],
    )
    args = parse_args()
    assert args.macro_count == 200_000
    assert args.injected_real_electrons == 200_000.0
    assert args.cd_seed_design == "escalated_200k_unit_weight"

    monkeypatch.setattr(
        sys,
        "argv",
        [
            *common,
            "--macro-count",
            "200000",
            "--injected-real-electrons",
            "200000",
        ],
    )
    with pytest.raises(SystemExit, match="exactly 100000.*explicit escalation"):
        parse_args()


def _plane_flux_row(
    write_index: int, step: int, time_s: float, plane_index: int, altitude_m: float
) -> list[object]:
    return [
        1,
        write_index,
        step,
        time_s,
        plane_index,
        altitude_m,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        -1,
        -1,
        0,
    ]


def test_cd_plane_restart_plan_keeps_checkpoint_count_and_drops_torn_tail(tmp_path):
    path = tmp_path / "rrea_cd_plane_flux.csv"
    altitudes = [10_000.0, 10_050.0]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(CD_PLANE_FLUX_V1_HEADER)
        for write_index, step in enumerate((10, 20)):
            for plane_index, altitude_m in enumerate(altitudes):
                writer.writerow(
                    _plane_flux_row(
                        write_index, step, step * 1.0e-9, plane_index, altitude_m
                    )
                )
        # Recoverable torn third block strictly after the checkpoint.
        writer.writerow(_plane_flux_row(2, 30, 3.0e-8, 0, altitudes[0]))

    header, kept, dropped = plan_cd_plane_flux_trim(
        path,
        checkpoint_step=20,
        checkpoint_write_count=2,
        expected_altitudes_m=altitudes,
    )
    assert header == list(CD_PLANE_FLUX_V1_HEADER)
    assert len(kept) == 4
    assert dropped == 1


def test_cd_plane_restart_plan_drops_complete_same_step_tail(tmp_path):
    path = tmp_path / "rrea_cd_plane_flux.csv"
    altitudes = [10_000.0, 10_050.0]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(CD_PLANE_FLUX_V1_HEADER)
        for write_index, step, time_s in (
            (0, 10, 1.0e-8),
            (1, 20, 2.0e-8),
            # A final forced write can occur after checkpoint publication at
            # the same WarpX step.  The checkpointed write count is the
            # authoritative append boundary.
            (2, 20, 2.1e-8),
        ):
            for plane_index, altitude_m in enumerate(altitudes):
                writer.writerow(
                    _plane_flux_row(
                        write_index, step, time_s, plane_index, altitude_m
                    )
                )

    header, kept, dropped = plan_cd_plane_flux_trim(
        path,
        checkpoint_step=20,
        checkpoint_write_count=2,
        expected_altitudes_m=altitudes,
    )
    assert header == list(CD_PLANE_FLUX_V1_HEADER)
    assert len(kept) == 4
    assert dropped == 2


def test_cd_plane_restart_plan_rejects_checkpoint_count_mismatch(tmp_path):
    path = tmp_path / "rrea_cd_plane_flux.csv"
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(CD_PLANE_FLUX_V1_HEADER)
        writer.writerow(_plane_flux_row(0, 10, 1.0e-8, 0, 10_000.0))

    with pytest.raises(SystemExit, match="only 0 complete candidate block"):
        plan_cd_plane_flux_trim(
            path,
            checkpoint_step=10,
            checkpoint_write_count=1,
            expected_altitudes_m=[10_000.0, 10_050.0],
        )


@pytest.mark.parametrize(
    ("corrupt_column", "first_value", "second_value", "message"),
    [
        (6, 1.0, float("nan"), "not finite"),
        (7, 0.0, -1.0, "negative"),
        (12, 2.0, 1.0, "decreased"),
        (16, -1.0, float("inf"), "not finite"),
        (18, 0.0, -0.01, "negative"),
    ],
)
def test_cd_plane_restart_rejects_corrupt_retained_diagnostics_before_trim(
    tmp_path, corrupt_column, first_value, second_value, message
):
    path = tmp_path / "rrea_cd_plane_flux.csv"
    first = _plane_flux_row(0, 10, 1.0e-8, 0, 10_000.0)
    second = _plane_flux_row(1, 20, 2.0e-8, 0, 10_000.0)
    first[corrupt_column] = first_value
    second[corrupt_column] = second_value
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(CD_PLANE_FLUX_V1_HEADER)
        writer.writerow(first)
        writer.writerow(second)

    with pytest.raises(SystemExit, match=message):
        plan_cd_plane_flux_trim(
            path,
            checkpoint_step=20,
            checkpoint_write_count=2,
            expected_altitudes_m=[10_000.0],
        )


@pytest.mark.parametrize(
    ("mutations", "message"),
    [
        ({16: -2.0, 17: -1.0, 18: 0.0}, "differs from the recomputed"),
        ({16: 0.0, 17: 0.0, 18: 0.0}, "zero or below"),
        ({6: 10.0, 8: 10.5}, "local_runaway_up_weight exceeds"),
        ({7: 8.0, 11: 9.0}, "e_ge_1mev_down_weight exceeds"),
    ],
)
def test_cd_plane_restart_rejects_inconsistent_field_and_selection_invariants(
    tmp_path, mutations, message
):
    path = tmp_path / "rrea_cd_plane_flux.csv"
    row = _plane_flux_row(0, 10, 1.0e-8, 0, 10_000.0)
    for column, value in mutations.items():
        row[column] = value
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(CD_PLANE_FLUX_V1_HEADER)
        writer.writerow(row)

    with pytest.raises(SystemExit, match=message):
        plan_cd_plane_flux_trim(
            path,
            checkpoint_step=10,
            checkpoint_write_count=1,
            expected_altitudes_m=[10_000.0],
        )


def _restart_fingerprint_case(tmp_path):
    """A checkpoint/capture pair whose every restart fingerprint agrees.

    Each test mutates the STORED side (the metadata/provenance dicts) so
    exactly the targeted comparison disagrees, then runs the validator via
    _validate_restart_fingerprint_case, which writes the dicts to disk.
    """
    output = tmp_path / "capture"
    checkpoint = tmp_path / "chk000010"
    state = checkpoint / "rrea_checkpoint"
    output.mkdir()
    state.mkdir(parents=True)
    base = tmp_path / "inputs"
    base.write_text("warpx.const_dt = 1e-9\n", encoding="utf-8")
    physics = state / "physics_config.txt"
    rank_state = state / "rank_state.bin"
    physics.write_text("rrea.test=1\n", encoding="utf-8")
    rank_state.write_bytes(b"rank-state")
    shas = {
        "executable": "1" * 64,
        "manifest": "2" * 64,
        "schedule": "3" * 64,
        "field": "4" * 64,
        "density": "5" * 64,
        "threshold": "6" * 64,
    }
    metadata = {
        "schema": "rrea_checkpoint_v2",
        "executable_sha256": shas["executable"],
        "expected_interaction_table_manifest_sha256": shas["manifest"],
        "interaction_table_manifest_sha256": shas["manifest"],
        "seed_schedule_sha256": shas["schedule"],
        "writer_nprocs": 4,
        "physics_config_format": "rrea_physics_configuration_v2",
        "physics_config_sha256": sha256_file(physics),
        "rank_state_sha256": sha256_file(rank_state),
    }
    provenance = {
        "warpx_executable_sha256": shas["executable"],
        "base_input_sha256": sha256_file(base),
        "field_profile_sha256": shas["field"],
        "density_profile_sha256": shas["density"],
        "threshold_profile_sha256": shas["threshold"],
        "manifest_sha256": shas["manifest"],
        "seed_schedule_sha256": shas["schedule"],
        "ranks": 4,
    }
    return output, checkpoint, base, metadata, provenance, shas


def _validate_restart_fingerprint_case(
    output,
    checkpoint,
    base,
    metadata,
    provenance,
    shas,
    *,
    ranks=4,
    epoch_break=False,
    epoch_acknowledged=False,
):
    (checkpoint / "rrea_checkpoint" / "metadata.json").write_text(
        json.dumps(metadata), encoding="utf-8"
    )
    (output / "command.json").write_text(
        json.dumps(
            {
                "command": ["warpx.rz", str(base), "rrea.test=1"],
                "metadata": provenance,
            }
        ),
        encoding="utf-8",
    )
    return validate_restart_fingerprints(
        output_dir=output,
        checkpoint=checkpoint,
        current_command=[
            "warpx.rz",
            str(base),
            "rrea.test=1",
            f"amr.restart={checkpoint}",
        ],
        # break implies acknowledged at parse time; this namespace mirrors the
        # post-validation state the validator actually receives.
        args=argparse.Namespace(
            ranks=ranks,
            base_input=base,
            restart_epoch_break=epoch_break,
            restart_epoch_acknowledged=epoch_acknowledged or epoch_break,
        ),
        manifest_sha256=shas["manifest"],
        seed_schedule_sha256=shas["schedule"],
        executable_sha256=shas["executable"],
        field_profile_sha256=shas["field"],
        density_profile_sha256=shas["density"],
        threshold_profile_sha256=shas["threshold"],
    )


@pytest.mark.parametrize(
    "mismatch_key",
    [
        "base_input_sha256",
        "field_profile_sha256",
        "density_profile_sha256",
        "threshold_profile_sha256",
    ],
)
def test_restart_fingerprint_rejects_changed_input_or_profile_before_trim(
    tmp_path, mismatch_key
):
    case = _restart_fingerprint_case(tmp_path)
    _, _, _, _, provenance, _ = case
    provenance[mismatch_key] = "9" * 64
    with pytest.raises(SystemExit, match=f"command.json:{mismatch_key}"):
        _validate_restart_fingerprint_case(*case)


@pytest.mark.parametrize(
    ("scope", "key"),
    [
        ("metadata", "writer_nprocs"),
        ("metadata", "executable_sha256"),
        ("command.json", "ranks"),
        ("command.json", "warpx_executable_sha256"),
        ("command.json", "canonical_sbatch_sha256"),
    ],
)
def test_restart_fingerprint_rejects_rank_exe_and_sbatch_drift_without_escalation(
    tmp_path, scope, key
):
    case = _restart_fingerprint_case(tmp_path)
    _, _, _, metadata, provenance, _ = case
    target = metadata if scope == "metadata" else provenance
    target[key] = 8 if key in ("writer_nprocs", "ranks") else "9" * 64
    expected = key if scope == "metadata" else f"command.json:{key}"
    with pytest.raises(SystemExit, match=expected):
        _validate_restart_fingerprint_case(*case)


def test_epoch_break_tolerates_and_records_checkpoint_writer_deviations(tmp_path):
    case = _restart_fingerprint_case(tmp_path)
    _, _, _, metadata, _, shas = case
    metadata["writer_nprocs"] = 8
    metadata["executable_sha256"] = "9" * 64
    audit = _validate_restart_fingerprint_case(*case, epoch_break=True)
    assert audit["restart_epoch_deviations"] == {
        "writer_nprocs": {"checkpoint": 8, "current": 4},
        "executable_sha256": {
            "checkpoint": "9" * 64,
            "current": shas["executable"],
        },
    }


def test_epoch_break_still_rejects_a_non_relaxed_fingerprint(tmp_path):
    case = _restart_fingerprint_case(tmp_path)
    _, _, _, metadata, provenance, _ = case
    metadata["writer_nprocs"] = 8
    provenance["field_profile_sha256"] = "9" * 64
    with pytest.raises(SystemExit, match="command.json:field_profile_sha256"):
        _validate_restart_fingerprint_case(*case, epoch_break=True)


def test_epoch_acknowledged_tolerates_writeonce_leg1_provenance_drift(tmp_path):
    case = _restart_fingerprint_case(tmp_path)
    _, _, _, _, provenance, _ = case
    provenance["ranks"] = 8
    provenance["warpx_executable_sha256"] = "8" * 64
    provenance["canonical_sbatch_sha256"] = "9" * 64
    audit = _validate_restart_fingerprint_case(*case, epoch_acknowledged=True)
    assert set(audit["restart_epoch_deviations"]) == {
        "command.json:ranks",
        "command.json:warpx_executable_sha256",
        "command.json:canonical_sbatch_sha256",
    }


def test_epoch_acknowledged_still_rejects_checkpoint_writer_nprocs_drift(tmp_path):
    # ack relaxes only the write-once leg-1 record; the checkpoint METADATA
    # rank count stays an engine-strength comparison.
    case = _restart_fingerprint_case(tmp_path)
    _, _, _, _, provenance, _ = case
    provenance["ranks"] = 8
    with pytest.raises(SystemExit, match="writer_nprocs"):
        _validate_restart_fingerprint_case(*case, ranks=8, epoch_acknowledged=True)


def test_restart_contract_frees_checkpoint_cadence_but_still_pins_physics():
    """Cadence must be retunable mid-run; everything else must not be.

    v14 leg 3 died at walltime 143 steps past its last checkpoint, and the
    200->80 interval fix was unappliable: chk.intervals sat in the contract
    only because it is deny-by-default, so the guard refused the restart.
    A cadence change rewrites no state -- but the exemption must stay a
    single key, hence the negative half of this test.
    """
    base = ["warpx.rz", "inputs", "rrea.test=1", "chk.intervals=200"]
    retuned = ["warpx.rz", "inputs", "rrea.test=1", "chk.intervals=80"]
    assert _restart_command_contract(base) == _restart_command_contract(retuned)
    # ... and the same edit to a real physics knob is still caught.
    drifted = ["warpx.rz", "inputs", "rrea.test=2", "chk.intervals=200"]
    assert _restart_command_contract(base) != _restart_command_contract(drifted)


def test_restart_contract_frees_epoch_tokens_but_still_pins_neighbors():
    """The two escalation tokens ride exactly one leg and are dropped again,
    so neither the set nor the drop may read as command drift."""
    base = ["warpx.rz", "inputs", "rrea.test=1"]
    epoch = [
        *base,
        "rrea.allow_restart_epoch_change=1",
        "rrea.restart_epoch_change_reason=exe_rebuild_and_64rank_scaling_test",
    ]
    assert _restart_command_contract(base) == _restart_command_contract(epoch)
    # ... while an adjacent non-mutable token still trips the contract.
    drifted = ["warpx.rz", "inputs", "rrea.test=2"]
    assert _restart_command_contract(base) != _restart_command_contract(drifted)


@pytest.mark.parametrize(
    ("extra", "message"),
    [
        (("--restart-epoch-break",), "requires --restart-epoch-reason"),
        (("--restart-epoch-reason", "why"), "requires --restart-epoch-break"),
        (
            ("--restart-epoch-break", "--restart-epoch-reason", "why"),
            "require --restart-checkpoint",
        ),
        (("--restart-epoch-acknowledged",), "require --restart-checkpoint"),
        (
            (
                "--restart-checkpoint",
                "auto",
                "--restart-epoch-break",
                "--restart-epoch-reason",
                "two words",
            ),
            "whitespace-free",
        ),
    ],
)
def test_epoch_flags_are_restart_only_and_pair_flag_with_reason(
    monkeypatch, extra, message
):
    with pytest.raises(SystemExit, match=message):
        _parse_capture_args(monkeypatch, extra=extra)


def test_epoch_break_implies_acknowledged_on_a_restart_leg(monkeypatch):
    args = _parse_capture_args(
        monkeypatch,
        extra=(
            "--restart-checkpoint",
            "auto",
            "--restart-epoch-break",
            "--restart-epoch-reason",
            "exe_rebuild_and_64rank_scaling_test",
        ),
    )
    assert args.restart_epoch_acknowledged is True


def test_epoch_break_at_64_ranks_demands_an_explicit_max_grid_size(monkeypatch):
    # The rank-aware default would flip amr.max_grid_size 64->32 across the
    # epoch, changing the pinned command token AND the restart BoxArray.
    extra = (
        "--restart-checkpoint",
        "auto",
        "--restart-epoch-break",
        "--restart-epoch-reason",
        "exe_rebuild_and_64rank_scaling_test",
        "--ranks",
        "64",
    )
    with pytest.raises(SystemExit, match="must pass --max-grid-size"):
        _parse_capture_args(monkeypatch, extra=extra)
    args = _parse_capture_args(monkeypatch, extra=(*extra, "--max-grid-size", "64"))
    assert args.max_grid_size == 64


def test_frame_schedule_extends_by_append_so_a_run_can_outgrow_its_stop_time(
    tmp_path,
):
    """A finished run must be continuable past its stop_time, not redone.

    The engine positions frames inside video_frames.bin by capture_index, so
    the only safe extension is one that leaves every captured frame's step AND
    index untouched and appends after them -- exactly what a byte prefix
    proves.  The late segment is linspace(early_stop_s, final_time_s,
    late_frames), so the extension has to land on the SAME grid: keeping the
    spacing (200-10)/1599 us and adding nodes puts 500.03 us at 4125 late
    frames.  This test is the executable form of that arithmetic; without it
    the 200 us capture (~10,000 billing hours) could only be extended by
    rerunning from step 0.
    """
    common = dict(dt_s=2.5e-9, early_frames=120, early_stop_s=10.0e-6)
    base_late, base_final = 1600, 200.0e-6
    spacing = (base_final - common["early_stop_s"]) / (base_late - 1)
    grown_late = 4125
    grown_final = common["early_stop_s"] + spacing * (grown_late - 1)
    assert grown_final == pytest.approx(500.03e-6, rel=1e-4)

    base_rows, _ = build_frame_schedule(
        late_frames=base_late, final_time_s=base_final, **common
    )
    grown_rows, _ = build_frame_schedule(
        late_frames=grown_late, final_time_s=grown_final, **common
    )
    # The prefix is a claim about steps AND capture indices, so check the rows
    # themselves, not only the bytes the driver compares.
    assert grown_rows[: len(base_rows)] == base_rows
    assert len(grown_rows) > len(base_rows)

    stored = tmp_path / "video_capture_steps.csv"
    grown = tmp_path / "grown.csv"
    write_capture_schedule(stored, base_rows)
    write_capture_schedule(grown, grown_rows)
    assert require_identical_file(grown, stored, "frame schedule", allow_append=True)
    assert not require_identical_file(stored, stored, "frame schedule", allow_append=True)

    # The seed schedule shares this helper and must stay strictly identical.
    with pytest.raises(SystemExit):
        require_identical_file(grown, stored, "seed schedule")

    # A schedule that MOVES an existing frame is still refused: shifting the
    # dense window rewrites frames the stream already holds.
    moved, _ = build_frame_schedule(
        dt_s=2.5e-9,
        early_frames=120,
        early_stop_s=9.0e-6,
        late_frames=grown_late,
        final_time_s=grown_final,
    )
    write_capture_schedule(grown, moved)
    with pytest.raises(SystemExit, match="frame schedule"):
        require_identical_file(grown, stored, "frame schedule", allow_append=True)


def test_production_cutoff_stays_below_the_installed_hard_secondary_threshold():
    """The engine aborts on this; check it without a build.

    Hard secondaries are sampled only at or above the manifest's threshold,
    while restricted dE/dx already carries everything below it as continuous
    drag.  If the deck's transport cutoff reached the threshold that energy
    would be counted once as drag and once as a born-then-dropped particle.
    The threshold is manifest-owned and the deck does not set it, so either
    side can move independently -- a bundle at a different Tcut inverts the
    invariant with the deck untouched.
    """
    deck = dict(
        (key.strip(), value.strip())
        for key, _, value in (
            line.partition("=")
            for line in DEFAULT_BASE_INPUT.read_text(encoding="utf-8").splitlines()
            if "=" in line and not line.lstrip().startswith("#")
        )
    )
    cutoff_eV = float(deck["rrea.low_energy_cutoff_eV"])
    manifest = json.loads(
        (
            Path(__file__).resolve().parent.parent
            / "rrea_transport_tables/schema6/production/manifest.json"
        ).read_text(encoding="utf-8")
    )
    threshold_eV = float(manifest["hard_moller_secondary_threshold_eV"])
    assert cutoff_eV < threshold_eV, (
        f"rrea.low_energy_cutoff_eV={cutoff_eV:.17g} must stay strictly below the "
        f"installed hard_moller_secondary_threshold_eV={threshold_eV:.17g}"
    )


def test_manifest_verification_rejects_a_bundle_this_commit_does_not_expect(tmp_path):
    """The operator digest alone is self-referential; the tracked pin is not.

    A digest copied off the cluster proves only that the cluster agrees with
    itself, which is exactly how OLIVIA ran a stale bundle undetected. Every
    run path funnels through require_schema6_manifest, so the cross-check
    against DEFAULT_MANIFEST_SHA256 is what makes a stale bundle unrunnable.
    """
    manifest = tmp_path / "manifest.json"
    manifest.write_text(
        json.dumps({
            "schema_version": 6,
            "transport_model": rrea_run_support.SCHEMA6_TRANSPORT_MODEL,
            "hard_moller_mfp_scale": 1.0,
            "electron_collision_loss_scale": 1.0,
            "electron_scattering_theta_scale": 1.0,
            "tables": [],
        }, sort_keys=True),
        encoding="utf-8",
    )
    # Internally consistent and the operator's digest is correct for the file:
    # every self-referential check passes. Only the tracked pin disagrees.
    self_consistent = sha256_file(manifest)
    assert self_consistent != rrea_run_support.DEFAULT_MANIFEST_SHA256
    with pytest.raises(SystemExit, match="not the one this commit expects"):
        require_schema6_manifest(manifest, self_consistent)


def test_the_installed_bundle_matches_the_tracked_digest():
    # If this fails, the checkout and the installed bundle have diverged and
    # every run would refuse to start -- update the pin in the commit that
    # installs a bundle.
    installed = (
        Path(__file__).resolve().parent.parent
        / "rrea_transport_tables/schema6/production/manifest.json"
    )
    assert sha256_file(installed) == rrea_run_support.DEFAULT_MANIFEST_SHA256
