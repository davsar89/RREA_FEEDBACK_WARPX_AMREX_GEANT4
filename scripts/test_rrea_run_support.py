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
    build_cd_plane_z_m,
    build_frame_schedule,
    estimate_video_stream_bytes,
    parse_args,
    plan_cd_plane_flux_trim,
    require_exact_cd_population_ceilings,
    resolve_max_step,
    run_capture,
    validate_completed_video_capture,
    validate_restart_capture,
    validate_restart_fingerprints,
    V3_ARRAYS_PER_FRAME,
)


def test_global_defaults_are_loaded_from_json():
    assert DEFAULT_POPULATION_CONTROL_INTERVAL == 10
    assert DEFAULT_SEED_MACRO_COUNT == 1000


def test_capture_defaults_pin_the_dual_source_resolution():
    # These five parameters had DISAGREEING defaults between the capture
    # sbatch fallback and the driver argparse literal until 2026-07-26.
    # The sbatch value won (it is what production actually ran); these
    # literal pins are the permanent record of that resolution.
    capture = rrea_run_support.CAPTURE_DEFAULTS
    assert capture["video_nr"] == 600
    assert capture["video_nz"] == 1000
    assert capture["video_r_max_m"] == 600.0
    assert capture["diag_interval"] == 50
    assert capture["injected_real_electrons"] == 1.0e14
    # Production time/geometry: single-sourced here, mirrored nowhere.
    assert capture["dt_s"] == 2.5e-9
    assert capture["stop_time_s"] == 1.0e-4
    assert capture["domain_radius_m"] == 1200.0
    assert capture["channel_radius_m"] == 42.0
    # Rank-aware grid sizing moved out of the sbatch.
    assert capture["max_grid_size"] == 64
    assert capture["max_grid_size_at_64_ranks"] == 32


def test_run_profile_e125_1ms_10km_is_machine_readable():
    profile = rrea_run_support.RUN_PROFILES["e125_1ms_10km"]
    assert profile["e0_kv_per_m"] == 125.0
    assert profile["stop_time_s"] == 1.0e-3
    # Dense-frame window covers the multiplication peak, not just the ramp.
    assert profile["early_stop_s"] == 1.0e-5
    assert profile["domain_radius_m"] == 10000.0
    assert profile["n_cell_r"] == 2000
    assert profile["injected_real_electrons"] == 1.0e12
    assert profile["checkpoint_interval"] == 2000
    assert profile["legs"] == 4
    assert profile["leg_ntasks"] == 64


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
    assert args.early_stop_s == 1.0e-6
    assert args.domain_radius_m == 1200.0
    assert args.n_cell_r == 240
    assert args.n_cell_z == 1000
    assert args.channel_radius_m == 42.0
    assert args.energy_threshold_eV == 1.0e6
    assert args.diag_interval == 50
    assert args.video_nr == 600
    assert args.video_nz == 1000
    assert args.video_r_max_m == 600.0
    assert args.video_z_max_m == 7000.0
    assert args.early_frames == 240
    assert args.late_frames == 1600
    assert args.injected_real_electrons == 1.0e14
    assert args.poisson_max_bottom_iterations == 20
    assert args.macro_count == 1000
    assert args.population_target_electron_macros == 200000
    # Rank-aware grid sizing, previously sbatch-only logic.
    assert args.max_grid_size == 64
    assert _parse_capture_args(
        monkeypatch, ("--ranks", "64")).max_grid_size == 32
    assert _parse_capture_args(
        monkeypatch, ("--ranks", "64", "--max-grid-size", "16")
    ).max_grid_size == 16


def test_driver_resolution_matches_the_v6_submission(monkeypatch):
    # The exact e125_1ms_10km submission (v6 lineage): explicit profile
    # values win, everything else comes from capture_defaults, and the
    # resolved numbers equal the values recorded in the v6 command.json.
    args = _parse_capture_args(monkeypatch, (
        "--stop-time-s", "1.0e-3",
        "--domain-radius-m", "10000",
        "--n-cell-r", "2000",
        "--injected-real-electrons", "1e12",
        "--checkpoint-interval", "2000",
        "--ranks", "64",
    ))
    assert args.stop_time_s == 1.0e-3
    assert args.domain_radius_m == 10000.0
    assert args.n_cell_r == 2000
    assert args.injected_real_electrons == 1.0e12
    assert args.checkpoint_interval == 2000
    assert args.max_grid_size == 32
    assert args.dt_s == 2.5e-9
    assert args.video_nr == 600
    assert args.video_nz == 1000
    assert args.diag_interval == 50
    assert args.population_target_electron_macros == 200000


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
            lambda p: p["run_profiles"]["e125_1ms_10km"].update(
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
    assert estimate_video_stream_bytes(2, 3, 4) == 2 * 5 * 3 * 4 * 8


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
        for frame in segments["early_0_1us"]["frames"]
    ] == [0, 1]
    assert [
        frame["capture_index"]
        for frame in segments["late_1_100us"]["frames"]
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

    assert require_schema6_manifest(manifest, manifest_sha) == manifest_sha
    (tables / "artifact_00.dat").write_bytes(b"mutated after validation\n")
    with pytest.raises(SystemExit, match="artifact SHA mismatch"):
        require_schema6_manifest(manifest, manifest_sha)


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
    output = tmp_path / "capture"
    checkpoint = tmp_path / "chk000010"
    checkpoint_state = checkpoint / "rrea_checkpoint"
    output.mkdir()
    checkpoint_state.mkdir(parents=True)
    old_base = tmp_path / "inputs.old"
    new_base = tmp_path / "inputs.new"
    old_base.write_text("warpx.const_dt = 1e-9\n", encoding="utf-8")
    new_base.write_text("warpx.const_dt = 2e-9\n", encoding="utf-8")
    physics = checkpoint_state / "physics_config.txt"
    rank_state = checkpoint_state / "rank_state.bin"
    physics.write_text("rrea.test=1\n", encoding="utf-8")
    rank_state.write_bytes(b"rank-state")
    executable_sha = "1" * 64
    manifest_sha = "2" * 64
    schedule_sha = "3" * 64
    field_sha = "4" * 64
    density_sha = "5" * 64
    threshold_sha = "6" * 64
    (checkpoint_state / "metadata.json").write_text(
        json.dumps(
            {
                "schema": "rrea_checkpoint_v2",
                "executable_sha256": executable_sha,
                "expected_interaction_table_manifest_sha256": manifest_sha,
                "interaction_table_manifest_sha256": manifest_sha,
                "seed_schedule_sha256": schedule_sha,
                "writer_nprocs": 4,
                "physics_config_format": "rrea_physics_configuration_v1",
                "physics_config_sha256": sha256_file(physics),
                "rank_state_sha256": sha256_file(rank_state),
            }
        ),
        encoding="utf-8",
    )
    prior_command = ["warpx.rz", str(old_base), "rrea.test=1"]
    prior_provenance = {
        "warpx_executable_sha256": executable_sha,
        "base_input_sha256": sha256_file(old_base),
        "field_profile_sha256": field_sha,
        "density_profile_sha256": density_sha,
        "threshold_profile_sha256": threshold_sha,
        "manifest_sha256": manifest_sha,
        "seed_schedule_sha256": schedule_sha,
        "ranks": 4,
    }
    current_base = new_base if mismatch_key == "base_input_sha256" else old_base
    if mismatch_key != "base_input_sha256":
        prior_provenance[mismatch_key] = "9" * 64
    (output / "command.json").write_text(
        json.dumps(
            {
                "command": prior_command,
                "metadata": prior_provenance,
            }
        ),
        encoding="utf-8",
    )

    with pytest.raises(SystemExit, match=f"command.json:{mismatch_key}"):
        validate_restart_fingerprints(
            output_dir=output,
            checkpoint=checkpoint,
            current_command=[
                "warpx.rz",
                str(current_base),
                "rrea.test=1",
                f"amr.restart={checkpoint}",
            ],
            args=argparse.Namespace(ranks=4, base_input=current_base),
            manifest_sha256=manifest_sha,
            seed_schedule_sha256=schedule_sha,
            executable_sha256=executable_sha,
            field_profile_sha256=field_sha,
            density_profile_sha256=density_sha,
            threshold_profile_sha256=threshold_sha,
        )
