"""Checkpoint transfers support both the driver and historical cluster layout."""
from types import SimpleNamespace

import pytest

import olivia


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


def test_push_refuses_to_overwrite_a_newer_remote_continuation(tmp_path, monkeypatch):
    remote = olivia.BASE + "/runs/scratch_test/chk002000"
    _local_run(tmp_path, monkeypatch, ["chk000120"], remote_listing=remote)
    with pytest.raises(SystemExit, match="newer"):
        _push(tmp_path)


def test_script_forwards_driver_options_verbatim():
    argv = ["script", "submit_gpu.sh", "CPUS=48", "run", "--dt-s", "2.5e-9"]
    args = olivia.build_parser().parse_args(argv)
    assert args.args == ["CPUS=48", "run", "--dt-s", "2.5e-9"]
