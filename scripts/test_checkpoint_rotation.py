#!/usr/bin/env python3
"""Tests for driver-side checkpoint rotation.

A bare-driver capture had nothing bounding its checkpoint set and grew them at
~110 GB/h (measured 2026-08-14). The OLIVIA sbatch rotates its own, but that
file is frozen by the restart hash, so `rotate_checkpoints` is the driver-side
owner of the same rule. These guard the two ways rotation can be catastrophic:
deleting the newest, or deleting one that is still being written.
"""

from __future__ import annotations

import os
import sys
import time
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

from rrea_run_support import rotate_checkpoints  # noqa: E402


def _checkpoint(root: Path, name: str, *, complete: bool = True,
                age_s: float = 3600.0) -> Path:
    """A checkpoint aged `age_s` in the past, so it counts as settled."""
    path = root / name
    (path / "rrea_checkpoint" / "Level_0").mkdir(parents=True)
    (path / "rrea_checkpoint" / "Level_0" / "ne_low_D_00002").write_text(
        "data\n", encoding="utf-8")
    (path / "WarpXHeader").write_text("header\n", encoding="utf-8")
    if complete:
        (path / "rrea_checkpoint" / "COMPLETE").write_text("", encoding="utf-8")
    stamp = time.time() - age_s
    for entry in sorted(path.rglob("*"), reverse=True):
        os.utime(entry, (stamp, stamp))
    os.utime(path, (stamp, stamp))
    return path


def test_warpxheader_alone_does_not_mean_complete(tmp_path):
    """The 2026-08-15 regression at its root.

    WarpXHeader lands BEFORE rrea_checkpoint/ is written, so it was never a
    completeness signal. `rrea_checkpoint/COMPLETE` is what the restart path
    itself requires, which makes it the engine's own statement.
    """
    header_only = tmp_path / "chk000040"
    (header_only / "rrea_checkpoint").mkdir(parents=True)
    (header_only / "WarpXHeader").write_text("header\n", encoding="utf-8")
    stamp = time.time() - 3600.0
    for entry in list(header_only.rglob("*")) + [header_only]:
        os.utime(entry, (stamp, stamp))
    _checkpoint(tmp_path, "chk000080")
    _checkpoint(tmp_path, "chk000120")
    rotate_checkpoints(tmp_path / "chk", 1)
    assert header_only.is_dir(), "header without COMPLETE must never be deleted"


def test_header_present_but_subtree_still_being_written_is_spared():
    """The 2026-08-15 regression, in one test.

    WarpX writes WarpXHeader BEFORE the rrea_checkpoint/ subtree is complete.
    Treating header-presence as "done" deleted a live checkpoint and aborted
    the run with `Could not open file: .../rrea_checkpoint/Level_0/
    ne_low_D_00002`. A checkpoint whose contents are still fresh must survive
    even though its header exists and it is not among the newest `keep`.
    """
    import tempfile

    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        _checkpoint(root, "chk000040")
        live = _checkpoint(root, "chk000080", age_s=0.0)  # header written, still churning
        _checkpoint(root, "chk000120")
        _checkpoint(root, "chk000160")
        rotate_checkpoints(root / "chk", 2, min_age_s=300.0)
        assert live.is_dir(), "a checkpoint still being written must survive"
        assert (live / "rrea_checkpoint" / "Level_0" / "ne_low_D_00002").is_file()
        assert not (root / "chk000040").exists(), "settled old one should go"


def test_keeps_only_the_newest_complete_checkpoints(tmp_path):
    for step in (40, 80, 120, 160):
        _checkpoint(tmp_path, f"chk{step:06d}")
    removed = rotate_checkpoints(tmp_path / "chk", 2)
    assert removed == 2
    assert sorted(p.name for p in tmp_path.glob("chk*")) == [
        "chk000120", "chk000160",
    ]


def test_incomplete_checkpoint_is_never_kept_nor_deleted(tmp_path):
    """A checkpoint mid-write has no WarpXHeader.

    It must not be counted as a keeper (or it would displace a good one), and
    must not be deleted either (the engine is still writing into it).
    """
    _checkpoint(tmp_path, "chk000040")
    _checkpoint(tmp_path, "chk000080")
    partial = _checkpoint(tmp_path, "chk000120", complete=False)
    rotate_checkpoints(tmp_path / "chk", 1)
    assert partial.is_dir(), "an in-progress checkpoint must survive rotation"
    assert (tmp_path / "chk000080").is_dir(), "newest COMPLETE must survive"
    assert not (tmp_path / "chk000040").exists()


def test_old_duplicates_are_always_swept(tmp_path):
    _checkpoint(tmp_path, "chk000040")
    stale = tmp_path / "chk000040.old.2729194"
    (stale / "Level_0").mkdir(parents=True)
    stamp = time.time() - 3600.0
    os.utime(stale / "Level_0", (stamp, stamp))
    os.utime(stale, (stamp, stamp))
    removed = rotate_checkpoints(tmp_path / "chk", 5)
    assert removed == 1
    assert not stale.exists()
    assert (tmp_path / "chk000040").is_dir()


def test_keep_larger_than_the_set_removes_nothing(tmp_path):
    for step in (40, 80):
        _checkpoint(tmp_path, f"chk{step:06d}")
    assert rotate_checkpoints(tmp_path / "chk", 10) == 0
    assert len(list(tmp_path.glob("chk*"))) == 2


def test_keep_below_one_is_refused(tmp_path):
    _checkpoint(tmp_path, "chk000040")
    for keep in (0, -1):
        with pytest.raises(ValueError):
            rotate_checkpoints(tmp_path / "chk", keep)
    assert (tmp_path / "chk000040").is_dir()


def test_missing_parent_is_not_an_error(tmp_path):
    assert rotate_checkpoints(tmp_path / "absent" / "chk", 2) == 0


def test_ordering_is_by_step_not_mtime(tmp_path):
    """Rotation must follow step number; mtimes reorder on copy or restore."""
    newest = _checkpoint(tmp_path, "chk001000")
    older = _checkpoint(tmp_path, "chk000200")
    # Make the OLDER step look freshest on disk.
    newest_mtime = newest.stat().st_mtime
    import os
    os.utime(older, (newest_mtime + 100, newest_mtime + 100))
    rotate_checkpoints(tmp_path / "chk", 1)
    assert newest.is_dir(), "highest step must win regardless of mtime"
    assert not older.exists()


def test_grace_stays_close_to_the_write_cost_not_the_interval():
    """The grace protects everything younger, so an oversized one retains more.

    A 300 s grace against a ~20 s checkpoint cadence held ~17 checkpoints
    instead of `keep`. Keep it a modest multiple of the ~2 s write cost.
    """
    from rrea_run_support import CHECKPOINT_ROTATE_MIN_AGE_S

    assert 10.0 <= CHECKPOINT_ROTATE_MIN_AGE_S <= 120.0


def test_config_ships_a_sane_default():
    from rrea_run_support import CAPTURE_DEFAULTS

    assert CAPTURE_DEFAULTS["checkpoint_keep"] >= 1


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__, "-q"]))


def test_complete_marker_is_gated_on_manifest_coverage_at_marker_time():
    """torn_write_guard_2026_08: COMPLETE must be unreachable on a torn write.

    Empirical failure 2026-08-16: a SIGTERM during WriteCheckpoint flushed
    four fab files after the sidecar walk stabilized, so mesh_state.sha256
    was four entries short -- and COMPLETE was still published. The restart
    gate refused the checkpoint (correctly), but the marker's promise was
    broken and the resume had to fall back a whole checkpoint. This pins the
    fix's structure: inside WriteCheckpoint, the IOProcessor re-walks
    Level_* AFTER the final barrier and refuses to publish the marker unless
    the manifest exactly covers what is on disk at that moment.
    """
    source = (Path(__file__).resolve().parents[1] / "native_amrex_rrea"
              / "warpx_overlay" / "Source" / "Rrea"
              / "RreaWarpXCoupling.cpp").read_text(encoding="utf-8",
                                                   errors="replace")
    guard = source.index("torn_write_guard_2026_08")
    # The guard re-walks the real directory, not a cached list, and aborts
    # with a distinct torn-write message.
    block = source[guard:guard + 3000]
    assert "checkpoint_mesh_files(checkpoint_root)" in block
    assert "torn write" in block
    # Ordering: the abort precedes the marker write, and both sit inside the
    # same IOProcessor block (no barrier between guard and marker that a
    # dying peer could break).
    abort_at = guard + block.index("torn write")
    marker_at = source.index("checkpoint_complete_marker", guard)
    assert abort_at < marker_at
    assert "Barrier" not in source[abort_at:marker_at]
