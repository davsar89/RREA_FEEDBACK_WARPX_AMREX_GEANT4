"""Lean destructive-filesystem, restart and driver safety tests."""

from __future__ import annotations

import csv
import json
import math
import os
import time
from pathlib import Path
from types import SimpleNamespace

import pytest

from rrea_profiled_atmosphere import (
    coleman_dwyer_profile_reference,
    conditioned_exponential_seed_energies,
    load_density_ratio_profile,
    load_field_profile,
    load_threshold_profile,
    write_seed_schedule,
)
from rrea_run_support import (
    POPULATION_TARGET_PHOTON_FACTOR,
    population_overrides,
    prepare_fresh_output_directory,
    rotate_checkpoints,
    validate_user_warpx_overrides,
)
from run_rrea_profiled_video_capture import (
    build_cd_plane_z_m,
    build_frame_schedule,
    check_legacy_seed_history,
    plan_cd_plane_flux_trim,
    require_compatible_schedule,
    resolve_restart_checkpoint,
    restart_metadata,
    resolve_max_step,
    write_capture_schedule,
)


def _checkpoint(root: Path, step: int, *, complete: bool = True,
                age_s: float = 3600.0) -> Path:
    path = root / f"chk{step:06d}"
    (path / "rrea_checkpoint/Level_0").mkdir(parents=True)
    (path / "WarpXHeader").write_text("header\n")
    if complete:
        (path / "rrea_checkpoint/COMPLETE").write_text("")
    stamp = time.time() - age_s
    for entry in sorted(path.rglob("*"), reverse=True):
        os.utime(entry, (stamp, stamp))
    os.utime(path, (stamp, stamp))
    return path


def test_moved_pocket_run_restarts_from_its_record(tmp_path: Path, monkeypatch) -> None:
    """A restart restating no field inherits the pockets (recorded in another checkout)
    and its own settings; the pockets' derived E0 is not inherited as if stated."""
    import sys

    import run_rrea_profiled_video_capture as driver
    pockets = "EFIELD_profile/charge_pockets_d4km_318MV.csv"
    record = {"charge_pockets": f"/cluster/work/repo_x/{pockets}", "e0_peak_kv_per_m": 116.2,
              "n_cell_z": 504, "checkpoint_interval": 2000, "transport_rng_seed": 122}
    (tmp_path / "command.json").write_text(
        json.dumps({"metadata": {"resolved_driver_arguments": record}}))
    monkeypatch.setattr(sys, "argv", ["run", "--warpx-exe", sys.executable, "--output-dir",
                                      str(tmp_path), "--restart-checkpoint", "auto"])
    args = driver.parse_args()
    assert args.charge_pockets == driver.ROOT / pockets and args.e0_peak_kv_per_m is None
    assert (args.n_cell_z, args.checkpoint_interval, args.transport_rng_seed) == (504, 2000, 122)


def test_setup_fills_a_fresh_run_and_a_restart_keeps_its_own(tmp_path: Path, monkeypatch) -> None:
    """A setup supplies a fresh run's experiment beneath its explicit arguments; a
    restart inherits its recorded setup and refuses another."""
    import sys

    import run_rrea_profiled_video_capture as driver
    from rrea_run_support import resolved_driver_arguments
    out = tmp_path / "out"
    monkeypatch.setattr(sys, "argv", ["run", "--warpx-exe", sys.executable, "--output-dir",
                                      str(out), "--run-root", str(tmp_path), "--setup",
                                      "pockets_charging", "--charging-stop-runaways", "1e13"])
    args = driver.parse_args()
    assert args.charge_pockets == driver.ROOT / "EFIELD_profile/charge_pockets_d4km_299MV.csv"
    assert (args.seed_source_model, args.parma_source_radius_m, args.charging_current_A,
            args.charging_stop_runaways) == ("parma_continuous_column", 1750.0, 1000.0, 1e13)
    out.mkdir()
    (out / "command.json").write_text(json.dumps(
        {"metadata": {"resolved_driver_arguments": resolved_driver_arguments(args)}}))
    restart = ["run", "--warpx-exe", sys.executable, "--output-dir", str(out),
               "--restart-checkpoint", "auto"]
    monkeypatch.setattr(sys, "argv", [*restart, "--setup", "pockets_pulse"])
    with pytest.raises(SystemExit, match="recorded setup"):
        driver.parse_args()
    monkeypatch.setattr(sys, "argv", restart)
    args = driver.parse_args()
    assert (args.setup, args.charging_stop_runaways) == ("pockets_charging", 1e13)


def test_restart_auto_resolves_newest_complete_checkpoint(tmp_path: Path) -> None:
    _checkpoint(tmp_path, 10)
    newest = _checkpoint(tmp_path, 20)
    _checkpoint(tmp_path, 30, complete=False)
    assert resolve_restart_checkpoint(tmp_path, "auto") == newest
    assert resolve_restart_checkpoint(tmp_path, str(newest)) == newest


def test_restart_ownership_and_cutoff_before_trim(tmp_path: Path) -> None:
    a, b, foreign = (_checkpoint(tmp_path, step) for step in (10, 20, 30))
    for chk in (a, b, foreign):
        (chk / "rrea_checkpoint/metadata.json").write_text(json.dumps({
            "case_id": "other" if chk == foreign else "ours", "low_energy_cutoff_eV": 40000,
            "video_frame_write_count": 1, "cd_plane_write_count": 0}))
    assert resolve_restart_checkpoint(tmp_path, "auto", "ours") == b
    with pytest.raises(SystemExit, match="does not belong"):
        resolve_restart_checkpoint(tmp_path, str(foreign), "ours")
    args = SimpleNamespace(low_energy_cutoff_eV=None, restart_epoch_break=False)
    restart_metadata(b, args)
    assert args.low_energy_cutoff_eV == 40000
    args.low_energy_cutoff_eV = 1000
    with pytest.raises(SystemExit, match="epoch-break"):
        restart_metadata(b, args)
    args.restart_epoch_break = True
    restart_metadata(b, args)
    assert args.low_energy_cutoff_eV == 1000
    rotate_checkpoints(tmp_path / "chk", 1, min_age_s=0, case_id="ours")
    assert not a.exists() and b.exists() and foreign.exists()


@pytest.mark.parametrize("layout", ["", "capture"])
def test_legacy_same_case_different_injection(tmp_path, layout):
    chk = _checkpoint(tmp_path / "source", 4)
    schedule = tmp_path / "seeds.csv"
    other = chk.parent / layout / schedule.name
    other.parent.mkdir(exist_ok=True)
    case_id = "profiled_video_E0_105kVpm_cd_r001"
    prefix = f"case_id,time_s,weight_real_electrons\n{case_id},0,"
    schedule.write_text(prefix + "100\n")
    other.write_text(prefix + "80\n")
    with pytest.raises(SystemExit, match="checkpoint seed schedule"):
        check_legacy_seed_history(chk, schedule, schedule, case_id)
    other.write_text(prefix + "100.000000000001\n")
    check_legacy_seed_history(chk, schedule, schedule, case_id)


def test_checkpoint_rotation_keeps_newest_complete_only(tmp_path: Path) -> None:
    for step in (998000, 999000, 1000000, 1001000):
        _checkpoint(tmp_path, step)
    assert rotate_checkpoints(tmp_path / "chk", 2) == 2
    assert sorted(path.name for path in tmp_path.glob("chk*")) == [
        "chk1000000", "chk1001000"]


def test_checkpoint_rotation_never_deletes_incomplete_or_live(tmp_path: Path) -> None:
    _checkpoint(tmp_path, 40)
    live = _checkpoint(tmp_path, 80, age_s=0.0)
    partial = _checkpoint(tmp_path, 120, complete=False)
    _checkpoint(tmp_path, 160)
    rotate_checkpoints(tmp_path / "chk", 1, min_age_s=300.0)
    assert live.exists() and partial.exists()


def test_checkpoint_rotation_orders_by_step_not_mtime(tmp_path: Path) -> None:
    newest = _checkpoint(tmp_path, 1000)
    older = _checkpoint(tmp_path, 200)
    os.utime(older, (newest.stat().st_mtime + 100, newest.stat().st_mtime + 100))
    rotate_checkpoints(tmp_path / "chk", 1)
    assert newest.exists() and not older.exists()


def test_safe_output_requires_owned_marker_and_opt_in(tmp_path: Path) -> None:
    root = tmp_path / "runs"
    output = prepare_fresh_output_directory(root / "case", run_root=root, overwrite=False)
    (output / "result").write_text("owned")
    with pytest.raises(SystemExit, match="overwrite-output"):
        prepare_fresh_output_directory(output, run_root=root, overwrite=False)
    prepare_fresh_output_directory(output, run_root=root, overwrite=True)
    unowned = root / "unowned"
    unowned.mkdir()
    (unowned / "user-data").write_text("keep")
    with pytest.raises(SystemExit, match="unowned"):
        prepare_fresh_output_directory(unowned, run_root=root, overwrite=True)


def test_protected_physics_overrides_are_rejected_as_one_family() -> None:
    # Physics rrea.* keys are refused; execution controls have an allowlist.
    # A user override cannot appear
    # to disable or rescale physics; feedback and positron transport are
    # unconditional in the table loader, not in the deck parser.
    for token in ("rrea.field_model=x", "amr.n_cell=1 1", "geometry.prob_hi=1 1",
                  "boundary.particle_hi=periodic periodic", "algo.particle_shape=3",
                  "rrea.debug_disable_transport=1", "rrea.kinetic_backend=gpu",
                  "rrea.debug_actual_continuity_fixture=1"):
        with pytest.raises(SystemExit, match="protected production key"):
            validate_user_warpx_overrides([token])
    assert validate_user_warpx_overrides(["warpx.verbose=2"]) == ["warpx.verbose=2"]
    diagnostic = ["rrea.electron_creation_bin_m=25", "rrea.gpu_maxwell=0", "rrea.gpu_fluid=1"]
    assert validate_user_warpx_overrides(diagnostic) == diagnostic
    with pytest.raises(SystemExit, match="one number"):
        validate_user_warpx_overrides(["rrea.electron_creation_bin_m=25 rrea.low_energy_cutoff_eV=0"])


CHARGED_RANGE_EV = tuple(json.loads((Path(__file__).resolve().parents[1] / "rrea_transport_tables/schema6/"
    "production/transport_physics.json").read_text())["charged_energy_range_eV"])


def test_cd_spectrum_is_bounded_stratified_and_permuted() -> None:
    first, second = (conditioned_exponential_seed_energies(
        10_000, realization_id=i, energy_range_eV=CHARGED_RANGE_EV) for i in (0, 1))
    assert CHARGED_RANGE_EV[0] <= min(first) <= max(first) <= CHARGED_RANGE_EV[1]
    assert first != second and sorted(first) == sorted(second)
    assert math.isclose(sum(first) / len(first), 7.2e6, rel_tol=2.0e-3)


def test_cd_schedule_is_fixed_z_unit_weight(tmp_path: Path) -> None:
    path = tmp_path / "seeds.csv"
    energies = conditioned_exponential_seed_energies(8, realization_id=3, energy_range_eV=CHARGED_RANGE_EV)
    write_seed_schedule(
        path, case_id="cd", injection_z_m=123.0, macro_count=8,
        total_weight_real_electrons=8.0, source_radius_m=17.0,
        kinetic_energies_eV=energies, fixed_axial_position=True)
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert {float(row["z_m"]) for row in rows} == {123.0}
    assert {float(row["weight_real_electrons"]) for row in rows} == {1.0}
    assert [float(row["kinetic_energy_eV"]) for row in rows] == energies


def test_cd_planes_are_regular_between_inset_endpoints() -> None:
    reference = coleman_dwyer_profile_reference(
        field=load_field_profile(), density_ratio=load_density_ratio_profile(),
        threshold_profile=load_threshold_profile(), e0_peak_v_per_m=110_000.0)
    assert reference is not None
    planes = build_cd_plane_z_m(reference, 1000)
    assert len(planes) >= 3
    interior = [b - a for a, b in zip(planes[1:-2], planes[2:-1])]
    assert all(math.isclose(spacing, 50.0, abs_tol=1e-8) for spacing in interior)


def test_max_step_reaches_stop_time() -> None:
    assert resolve_max_step(None, 20e-6, 2.5e-9) == 8000
    with pytest.raises(SystemExit, match="cannot reach"):
        resolve_max_step(7999, 20e-6, 2.5e-9)


def _plane_row(write: int, step: int, plane: int, altitude: float) -> list[object]:
    return [1, write, step, step * 1e-9, plane, altitude,
            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1, -1, 0]


def test_restart_trim_keeps_the_checkpointed_blocks(tmp_path: Path) -> None:
    path = tmp_path / "flux.csv"
    altitudes = [10_000.0, 10_050.0]
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["format_version", "write_index", "step", "time_s",
                         "plane_index", "altitude_m", *range(13)])
        for write, step in enumerate((10, 20)):
            for plane, altitude in enumerate(altitudes):
                writer.writerow(_plane_row(write, step, plane, altitude))
        writer.writerow(_plane_row(2, 30, 0, altitudes[0]))
    _, kept, dropped = plan_cd_plane_flux_trim(
        path, checkpoint_write_count=2, plane_count=len(altitudes),
        plane_altitudes_m=altitudes)
    assert len(kept) == 4 and dropped == 1
    with pytest.raises(SystemExit):
        plan_cd_plane_flux_trim(path, checkpoint_write_count=3, plane_count=len(altitudes))
    with pytest.raises(SystemExit, match="altitudes disagree"):
        plan_cd_plane_flux_trim(
            path, checkpoint_write_count=2, plane_count=len(altitudes),
            plane_altitudes_m=[10_000.0, 10_100.0])


def test_frame_schedule_extension_is_append_only() -> None:
    base, render_map = build_frame_schedule(
        dt_s=2.5e-9, frame_interval_s=1.19e-7, final_time_s=200e-6)
    assert len(render_map["frames"]) == 1681 and base[0]["step"] == 1
    previous = base
    for final_time in (250e-6, 275e-6, 500e-6, 500e-6):
        grown, _ = build_frame_schedule(
            dt_s=2.5e-9, frame_interval_s=1.19e-7, final_time_s=final_time)
        assert grown[:len(previous)] == previous
        previous = grown
    assert grown[-1]["step"] == round(4201 * 1.19e-7 / 2.5e-9)


def test_restart_changes_only_future_snapshot_spacing(tmp_path: Path) -> None:
    base, _ = build_frame_schedule(
        dt_s=2.5e-9, frame_interval_s=1.19e-7, final_time_s=500e-6)
    old = tmp_path / "old.csv"
    write_capture_schedule(old, base)
    with old.open() as handle:
        retained = list(csv.DictReader(handle))
    grown, render_map = build_frame_schedule(
        dt_s=2.5e-9, frame_interval_s=1e-6, final_time_s=5e-3,
        retained_rows=retained,
        append_after_step=200000)
    new = tmp_path / "new.csv"
    write_capture_schedule(new, grown)
    assert require_compatible_schedule(new, old, "frame schedule", allow_append=True)
    assert len(render_map["frames"]) == 5001
    assert all(math.isclose(f["target_time_s"], i * 1e-6)
               for i, f in enumerate(render_map["frames"]))
    assert render_map["frames"][500]["step"] == base[-1]["step"]
    assert render_map["frames"][500]["captured_time_s"] < 500e-6
    assert len(grown) == len(base) + 4500
    assert grown[len(base)]["step"] == 200400
    assert grown[-1]["step"] == 2000000
    assert all(b["step"] - a["step"] == 400
               for a, b in zip(grown[len(base):], grown[len(base) + 1:]))
    repeated, repeated_map = build_frame_schedule(
        dt_s=2.5e-9, frame_interval_s=1e-6, final_time_s=5e-3,
        retained_rows=grown,
        append_after_step=300000)
    assert repeated == grown and repeated_map == render_map
    with pytest.raises(SystemExit):
        build_frame_schedule(dt_s=2.5e-9, frame_interval_s=1e-6, final_time_s=400e-6,
                             retained_rows=retained)


def test_video_v4_decoder_inverts_the_engine_codec() -> None:
    """The reader inverts the engine's shuffle-then-deflate bit for bit.

    A frame that does not decode exactly would silently corrupt every panel
    drawn from it, so this is pinned rather than assumed.
    """
    import zlib

    import numpy as np

    from rrea_table_pack import byte_unshuffle
    from rrea_video_stream import decode_v4_frame

    rng = np.random.default_rng(20260824)
    # Spans the real payload's character: exact zeros, a huge dynamic range,
    # and a smooth field-like array.
    values = np.concatenate([
        np.zeros(4096, dtype="<f4"),
        (rng.random(4096) * 1e15).astype("<f4"),
        np.linspace(0.0, 180.0, 4096, dtype="<f4"),
    ])
    payload = values.tobytes()
    # The engine's layout (RreaVideoFrameCodec.H): out[j*N + i] = in[i*S + j].
    assert byte_unshuffle(bytes([0, 4, 1, 5, 2, 6, 3, 7]), 4) == bytes(range(8))
    shuffled = np.frombuffer(payload, dtype=np.uint8).reshape(-1, 4).T.tobytes()
    blob = zlib.compress(shuffled, 1)
    assert decode_v4_frame(blob, expected_bytes=len(payload)) == payload
    with pytest.raises(SystemExit, match="expected"):
        decode_v4_frame(blob, expected_bytes=len(payload) + 4)
    with pytest.raises(zlib.error):
        decode_v4_frame(blob[:-1], expected_bytes=len(payload))


def test_video_v4_trim_truncates_on_a_frame_boundary() -> None:
    """Restart must cut the variable-length frame stream exactly at frame N.

    The trim reads the last kept frame's own recorded extent; getting that
    wrong would leave a partial frame that desynchronizes every byte written
    after the restart.
    """
    from run_rrea_profiled_video_capture import frame_stream_end_bytes

    header = ["write_index", "step", "byte_offset", "byte_length"]
    rows = [
        ["0", "10", "0", "700"],
        ["1", "20", "700", "512"],
        ["2", "30", "1212", "913"],
    ]
    assert frame_stream_end_bytes(header, rows, context="t") == 1212 + 913
    # Trimming to the first two frames lands on frame 1's end -- which is not
    # any multiple of a fixed stride.
    assert frame_stream_end_bytes(header, rows[:2], context="t") == 700 + 512
    assert frame_stream_end_bytes(header, [], context="t") == 0

    with pytest.raises(SystemExit):
        frame_stream_end_bytes(["write_index", "step"], rows, context="t")


def test_driver_gives_every_species_a_population_target():
    """Positrons take the electron target, photons the configured factor times it."""
    deck = dict(arg.split("=") for arg in population_overrides(
        population_target=1000.0, control_interval=10, split_min_weight=1.0,
        strict_ceilings=None))
    assert deck["rrea.population_target_electron_macros"] == "1000"
    assert deck["rrea.population_target_positron_macros"] == "1000"
    assert int(deck["rrea.population_target_photon_macros"]) == round(
        POPULATION_TARGET_PHOTON_FACTOR * 1000)
