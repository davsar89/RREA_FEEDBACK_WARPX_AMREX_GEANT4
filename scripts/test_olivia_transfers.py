"""OLIVIA helpers: checkpoint transfers in the driver and historical cluster
layouts, the remote file probe and the TOTP generator."""
import hashlib
import io
import tarfile
from types import SimpleNamespace

import pytest

import olivia
from olivia_askpass import _hotp


def test_olivia_totp_uses_public_rfc_hotp_vector() -> None:
    assert _hotp(b"12345678901234567890", 1, 8, hashlib.sha1) == "94287082"


def test_olivia_file_probe_reports_files_and_fails_on_transport(tmp_path, monkeypatch) -> None:
    (tmp_path / "file name").write_text("")
    (tmp_path / "dir").mkdir()
    paths = [str(tmp_path / n) for n in ("file name", "dir", "absent")]
    # A local shell stands in for ssh: it receives the same quoted command.
    monkeypatch.setattr(olivia, "ssh_argv", lambda: ["bash", "-c"])
    assert olivia.remote_files(paths) == {paths[0]}
    monkeypatch.setattr(olivia, "ssh_argv", lambda: ["false"])
    with pytest.raises(SystemExit):
        olivia.remote_files(paths)


def test_sync_removes_files_the_commit_no_longer_tracks(tmp_path, monkeypatch) -> None:
    def archive(*names: str) -> bytes:
        buffer = io.BytesIO()
        with tarfile.open(fileobj=buffer, mode="w") as tar:
            for name in names:
                tar.addfile(tarfile.TarInfo(name))
        return buffer.getvalue()

    monkeypatch.setattr(olivia, "ssh_argv", lambda: ["bash", "-c"])
    monkeypatch.setattr(olivia, "BASE", tmp_path.as_posix())
    repo = tmp_path / "repo_amrex_latest"
    monkeypatch.setattr(olivia, "head_archive", lambda: ("c1", archive("kept.py", "dir/dropped.py")))
    olivia.cmd_sync(None)
    (repo / "untracked.bin").write_text("run product")
    monkeypatch.setattr(olivia, "head_archive", lambda: ("c2", archive("kept.py")))
    olivia.cmd_sync(None)
    assert sorted(p.name for p in repo.rglob("*") if p.is_file() and p.name[0] != ".") \
        == ["kept.py", "untracked.bin"]


@pytest.mark.parametrize("layout", ["", "/capture"])
def test_remote_checkpoint_requires_complete_in_either_layout(monkeypatch, layout):
    ready = f"/runs/example{layout}/chk000120"
    monkeypatch.setattr(olivia, "text", lambda args: ready + "\n/runs/example/capture/chk000240")
    monkeypatch.setattr(olivia, "remote_files", lambda paths: {
        p for p in paths if p == ready + "/rrea_checkpoint/COMPLETE"})
    assert olivia._newest_complete_checkpoint("/runs/example", "auto") == ready
    assert olivia._newest_complete_checkpoint("/runs/example", "chk000120") == ready
    with pytest.raises(SystemExit):
        olivia._newest_complete_checkpoint("/runs/example", "chk000240")


def _local_run(tmp_path, monkeypatch, checkpoints, remote_listing=""):
    """A local run with COMPLETE checkpoints at the given relative paths."""
    capture = tmp_path / "capture"
    capture.mkdir()
    for relative in olivia.RESTART_REQUIRED_FILES:
        path = capture / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("test")
    for relative in checkpoints:
        marker = tmp_path / relative / "rrea_checkpoint/COMPLETE"
        marker.parent.mkdir(parents=True)
        marker.touch()
    copied = []
    monkeypatch.setattr(olivia, "text", lambda args: remote_listing)
    monkeypatch.setattr(olivia, "ssh", lambda *a, **kw: SimpleNamespace(returncode=0))
    monkeypatch.setattr(olivia, "remote_files", set)
    monkeypatch.setattr(olivia, "_rsync", lambda source, target: copied.append((source, target)))
    return copied


def _push(tmp_path):
    olivia.cmd_push_restart(SimpleNamespace(
        local_run=str(tmp_path), run="scratch_test", checkpoint="auto"))


@pytest.mark.parametrize("layout", ["", "capture/"])
def test_push_uses_real_checkpoint_location(tmp_path, monkeypatch, layout):
    copied = _local_run(tmp_path, monkeypatch, [layout + "chk000120"])
    _push(tmp_path)
    assert copied[0][0] == (tmp_path / layout / "chk000120").as_posix() + "/"
    assert copied[0][1].endswith("/runs/scratch_test/chk000120/")
    # The marker is the last artifact to travel.
    assert copied[-1][1].endswith("/chk000120/rrea_checkpoint/COMPLETE")


def test_push_sends_the_local_continuation_not_the_pulled_checkpoint(tmp_path, monkeypatch):
    copied = _local_run(tmp_path, monkeypatch, ["chk000120", "capture/chk001000"])
    _push(tmp_path)
    assert copied[0][0] == (tmp_path / "capture/chk001000").as_posix() + "/"


@pytest.mark.parametrize("remote_step", [2000, 120])
def test_push_refuses_a_remote_continuation_not_older(tmp_path, monkeypatch, remote_step):
    remote = olivia.BASE + f"/runs/scratch_test/chk{remote_step:06d}"
    _local_run(tmp_path, monkeypatch, ["chk000120"], remote_listing=remote)
    with pytest.raises(SystemExit, match="not older"):
        _push(tmp_path)


def test_push_stops_when_the_remote_lookup_fails(tmp_path, monkeypatch):
    _local_run(tmp_path, monkeypatch, ["chk000120"])
    monkeypatch.setattr(olivia, "text", olivia.sys.exit)  # raises, as a dropped link does
    with pytest.raises(SystemExit):
        _push(tmp_path)
