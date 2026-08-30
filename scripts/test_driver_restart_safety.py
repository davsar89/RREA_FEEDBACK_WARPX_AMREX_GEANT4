"""Lean destructive-filesystem, restart, driver, and OLIVIA safety tests."""

from __future__ import annotations

import csv
import hashlib
import importlib.util
import math
import os
import shutil
import time
from pathlib import Path

import pytest

from rrea_cd_physics import CD_PLANE_FLUX_V1_HEADER
from rrea_profiled_atmosphere import (
    coleman_dwyer_profile_reference,
    conditioned_exponential_seed_energies,
    launcher_prefix,
    load_density_ratio_profile,
    load_field_profile,
    load_threshold_profile,
    write_seed_schedule,
)
from rrea_run_support import (
    RUN_DIRECTORY_MARKER,
    prepare_fresh_output_directory,
    rotate_checkpoints,
    validate_user_warpx_overrides,
)
from run_rrea_profiled_video_capture import (
    build_cd_plane_z_m,
    build_frame_schedule,
    capture_feature_overrides,
    parse_args,
    plan_cd_plane_flux_trim,
    require_compatible_schedule,
    resolve_max_step,
    write_capture_schedule,
)


def test_material_accuracy_controls_resolve_and_reach_engine(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(
        "sys.argv",
        [
            "capture", "--warpx-exe", "warpx", "--transport-config", "tables",
            "--e0-peak-kv-per-m", "130", "--material-conduction-target", "0.04",
            "--material-reaction-target", "0.04", "--material-diffusion-target", "0.4",
            "--population-controller-rng-salt", "7",
        ],
    )
    args = parse_args()
    overrides = capture_feature_overrides(
        args, video_dir=Path("video"), frame_schedule=Path("frames.csv"))
    assert args.dt_s == pytest.approx(2.5e-9)
    assert "rrea.material_conduction_target=0.040000000000000001" in overrides
    assert "rrea.material_diffusion_target=0.40000000000000002" in overrides
    assert "rrea.material_reaction_target=0.040000000000000001" in overrides
    assert "rrea.material_min_substeps=2" in overrides
    assert "rrea.material_max_substeps=64" in overrides
    assert args.population_controller_rng_salt == 7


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


def test_checkpoint_rotation_keeps_newest_complete_only(tmp_path: Path) -> None:
    for step in (40, 80, 120, 160):
        _checkpoint(tmp_path, step)
    assert rotate_checkpoints(tmp_path / "chk", 2) == 2
    assert sorted(path.name for path in tmp_path.glob("chk*")) == [
        "chk000120", "chk000160"]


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


def test_safe_output_rejects_forged_or_linked_ownership(tmp_path: Path) -> None:
    root = tmp_path / "runs"
    owned = prepare_fresh_output_directory(root / "owned", run_root=root, overwrite=False)
    forged = root / "forged"
    forged.mkdir()
    shutil.copyfile(owned / RUN_DIRECTORY_MARKER, forged / RUN_DIRECTORY_MARKER)
    with pytest.raises(SystemExit):
        prepare_fresh_output_directory(forged, run_root=root, overwrite=True)
    linked = root / "linked"
    linked.mkdir()
    try:
        (linked / RUN_DIRECTORY_MARKER).symlink_to(owned / RUN_DIRECTORY_MARKER)
    except OSError as exc:
        pytest.skip(f"symlink unavailable: {exc}")
    with pytest.raises(SystemExit):
        prepare_fresh_output_directory(linked, run_root=root, overwrite=True)


def test_safe_output_rejects_nested_reparse_before_delete(tmp_path: Path) -> None:
    root = tmp_path / "runs"
    output = prepare_fresh_output_directory(root / "owned", run_root=root, overwrite=False)
    external = tmp_path / "external"
    external.mkdir()
    (external / "survive").write_text("yes")
    try:
        (output / "nested").symlink_to(external, target_is_directory=True)
    except OSError as exc:
        pytest.skip(f"symlink unavailable: {exc}")
    with pytest.raises(SystemExit, match="link/reparse"):
        prepare_fresh_output_directory(output, run_root=root, overwrite=True)
    assert (external / "survive").read_text() == "yes"


def test_protected_physics_overrides_are_rejected_as_one_family() -> None:
    # The rrea.* entries are the retired and debug physics controls: photon
    # feedback and positron transport are unconditional, so a deck must not be
    # able to appear to disable or rescale them.  The engine refuses them too.
    for token in ("rrea.field_model=x", "amr.n_cell=1 1", "geometry.prob_hi=1 1",
                  "boundary.particle_hi=periodic periodic", "algo.particle_shape=3",
                  "rrea.debug_disable_transport=1", "rrea.hard_moller_mfp_scale=1",
                  "rrea.debug_disable_photon_feedback=0",
                  "rrea.debug_transport_sensitivity_enable=1",
                  "rrea.debug_actual_continuity_fixture=1"):
        with pytest.raises(SystemExit, match="protected production key"):
            validate_user_warpx_overrides([token])
    assert validate_user_warpx_overrides(["warpx.verbose=2"]) == ["warpx.verbose=2"]


def test_cd_spectrum_is_bounded_stratified_and_permuted() -> None:
    first = conditioned_exponential_seed_energies(10_000, realization_id=0)
    second = conditioned_exponential_seed_energies(10_000, realization_id=1)
    assert 1.0e3 <= min(first) <= max(first) <= 1.0e10
    assert first != second and sorted(first) == sorted(second)
    assert math.isclose(sum(first) / len(first), 7.2e6, rel_tol=2.0e-3)


def test_cd_schedule_is_fixed_z_unit_weight(tmp_path: Path) -> None:
    path = tmp_path / "seeds.csv"
    energies = conditioned_exponential_seed_energies(8, realization_id=3)
    write_seed_schedule(
        path, case_id="cd", injection_z_m=123.0, macro_count=8,
        total_weight_real_electrons=8.0, source_radius_m=17.0,
        kinetic_energies_eV=energies, fixed_axial_position=True)
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert {float(row["z_m"]) for row in rows} == {123.0}
    assert {float(row["weight_real_electrons"]) for row in rows} == {1.0}
    assert [float(row["kinetic_energy_eV"]) for row in rows] == energies


def test_cd_source_contract_catches_each_re_derivation(tmp_path: Path) -> None:
    """Mutation test on the report's three independent seed re-derivations.

    These are the strongest physics checks in the codebase and the engine does
    not stand in for them: RreaSeedSchedule only cross-checks u against the
    energy when |u| > 1e6 m/s, and production writes dimensionless gamma*beta.
    """
    from report_rrea_coleman_dwyer_production import _validate_cd_source
    from rrea_profiled_atmosphere import SOURCE_RADIUS_M

    n = 256
    path = tmp_path / "profiled_video_seed_schedule.csv"
    write_seed_schedule(
        path, case_id="cd", injection_z_m=1902.5, macro_count=n,
        total_weight_real_electrons=float(n), source_radius_m=SOURCE_RADIUS_M,
        kinetic_energies_eV=conditioned_exponential_seed_energies(n, realization_id=3),
        fixed_axial_position=True)
    summary = {"macro_count": n, "cd_seed_design": "x", "seed_realization_id": 3}
    clean = _validate_cd_source(tmp_path, summary)
    assert clean["passed"] and clean["fixed_source_z_m"] == 1902.5

    original = path.read_text()
    for column, perturb, expected in (
        ("uz", 1.0e-12, "seed_energy_momentum_contract_mismatch"),
        ("phi_rad", 1.0e-12, "seed_disk_geometry_or_order_mismatch"),
        ("kinetic_energy_eV", 1.0e-9, "seed_energy_quantiles_or_permutation_mismatch"),
    ):
        rows = original.splitlines()
        index = rows[0].split(",").index(column)
        fields = rows[5].split(",")
        fields[index] = repr(float(fields[index]) * (1.0 + perturb))
        rows[5] = ",".join(fields)
        path.write_text("\n".join(rows) + "\n")
        assert expected in _validate_cd_source(tmp_path, summary)["reason_codes"]
    path.write_text(original)


def test_launcher_runs_every_rank_at_the_requested_priority() -> None:
    """nice goes in front of the launcher, so all ranks inherit one value.

    Renicing afterwards can skew ranks against each other inside a lockstep
    field solve.
    """
    assert launcher_prefix("mpiexec", 12, 1, 19) == [
        "nice", "-n", "19", "mpiexec", "-n", "12"]
    assert launcher_prefix("mpiexec", 12, 1) == ["mpiexec", "-n", "12"]
    assert launcher_prefix("none", 1, 1, 19) == ["nice", "-n", "19"]
    for bad in (-1, 20):
        with pytest.raises(SystemExit, match=r"\[0, 19\]"):
            launcher_prefix("mpiexec", 12, 1, bad)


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


def test_restart_trim_drops_torn_tail_and_rejects_corrupt_state(tmp_path: Path) -> None:
    path = tmp_path / "flux.csv"
    altitudes = [10_000.0, 10_050.0]
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(CD_PLANE_FLUX_V1_HEADER)
        for write, step in enumerate((10, 20)):
            for plane, altitude in enumerate(altitudes):
                writer.writerow(_plane_row(write, step, plane, altitude))
        writer.writerow(_plane_row(2, 30, 0, altitudes[0]))
    _, kept, dropped = plan_cd_plane_flux_trim(
        path, checkpoint_step=20, checkpoint_write_count=2,
        expected_altitudes_m=altitudes)
    assert len(kept) == 4 and dropped == 1
    rows = list(csv.reader(path.open()))
    rows[1][7] = "-1"
    with path.open("w", newline="") as stream:
        csv.writer(stream).writerows(rows)
    with pytest.raises(SystemExit):
        plan_cd_plane_flux_trim(
            path, checkpoint_step=20, checkpoint_write_count=2,
            expected_altitudes_m=altitudes)


def test_frame_schedule_extension_is_append_only(tmp_path: Path) -> None:
    base, _ = build_frame_schedule(
        dt_s=2.5e-9, early_frames=120, early_stop_s=10e-6,
        late_frames=1600, final_time_s=200e-6)
    spacing = (200e-6 - 10e-6) / 1599
    grown, _ = build_frame_schedule(
        dt_s=2.5e-9, early_frames=120, early_stop_s=10e-6,
        late_frames=4125, final_time_s=10e-6 + spacing * 4124)
    assert grown[:len(base)] == base
    old, new = tmp_path / "old.csv", tmp_path / "new.csv"
    write_capture_schedule(old, base)
    write_capture_schedule(new, grown)
    assert require_compatible_schedule(new, old, "frame schedule", allow_append=True)


def test_olivia_totp_uses_public_rfc_hotp_vector() -> None:
    path = Path(__file__).with_name("olivia_askpass.py")
    spec = importlib.util.spec_from_file_location("olivia_askpass_tested", path)
    assert spec is not None and spec.loader is not None
    helper = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(helper)
    assert helper._hotp(b"12345678901234567890", 1, 8, hashlib.sha1) == "94287082"


def test_video_v4_codec_is_exactly_invertible() -> None:
    """The shuffle is a permutation and the frame codec is lossless in float32.

    A frame that does not decode bit-for-bit would silently corrupt every panel
    drawn from it, so this is pinned rather than assumed.
    """
    import numpy as np

    from rrea_video_contract import (
        byte_shuffle,
        byte_unshuffle,
        decode_v4_frame,
        encode_v4_frame,
    )

    rng = np.random.default_rng(20260824)
    # Spans the real payload's character: exact zeros, a huge dynamic range,
    # and a smooth field-like array.
    values = np.concatenate([
        np.zeros(4096, dtype="<f4"),
        (rng.random(4096) * 1e15).astype("<f4"),
        np.linspace(0.0, 180.0, 4096, dtype="<f4"),
    ])
    payload = values.tobytes()

    shuffled = byte_shuffle(payload, 4)
    assert len(shuffled) == len(payload)
    assert byte_unshuffle(shuffled, 4) == payload
    assert sorted(shuffled) == sorted(payload)  # permutation, not a transform

    blob = encode_v4_frame(payload)
    decoded = decode_v4_frame(blob, expected_bytes=len(payload))
    assert decoded == payload
    assert np.array_equal(np.frombuffer(decoded, dtype="<f4"), values)


def test_video_v4_trim_truncates_on_a_frame_boundary(tmp_path: Path) -> None:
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
