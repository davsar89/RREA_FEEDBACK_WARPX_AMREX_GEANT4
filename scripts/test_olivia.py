"""Argv-construction tests for olivia.py management subcommands (no network)."""

from __future__ import annotations

import argparse
import sys

import pytest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import olivia  # noqa: E402


def _record_remote_calls(monkeypatch):
    calls: list[list[str]] = []

    def fake_text(args, *, stdin=None):
        calls.append(list(args))
        return ""

    monkeypatch.setattr(olivia, "text", fake_text)
    return calls


def test_cancel_scancels_then_shows_the_remaining_queue(monkeypatch):
    calls = _record_remote_calls(monkeypatch)
    olivia.cmd_cancel(argparse.Namespace(job_ids=["1635554", "1635555"]))
    assert calls[0] == ["scancel", "1635554", "1635555"]
    assert calls[1][0] == "squeue"


def test_quota_checks_cost_and_dusage_with_sanitized_python_env(monkeypatch):
    calls = _record_remote_calls(monkeypatch)
    olivia.cmd_quota(argparse.Namespace())
    assert calls[0] == ["cost"]
    assert calls[1][0] == "env"
    assert calls[1][-1] == "dusage"
    # dusage breaks under an inherited Python environment; it must be scrubbed.
    for name in ("PYTHONPATH", "PYTHONHOME", "CONDA_PREFIX", "VIRTUAL_ENV"):
        assert name in calls[1]


def test_parser_wires_the_management_subcommands():
    parser_actions = {
        action.dest: action
        for action in olivia.build_parser()._subparsers._group_actions
    }
    choices = parser_actions["cmd"].choices
    for command in ("run", "script", "jobs", "status", "watch", "push",
                    "pull", "sync",
        "push-tables", "build", "cancel", "quota"):
        assert command in choices


def _fake_bundle(monkeypatch, *, local: str, remote: str) -> list[list[str]]:
    """Fake the ssh layer so the staleness guard is testable without a cluster."""
    calls: list[list[str]] = []

    def fake_text(args, *, stdin=None):
        calls.append(list(args))
        joined = " ".join(args)
        if "sha256sum" in joined and "manifest.json" in joined:
            return f"{remote}  manifest.json\n"
        return "1234567\n"

    monkeypatch.setattr(olivia, "text", fake_text)
    monkeypatch.setattr(olivia, "local_manifest_sha256", lambda: local)
    return calls


def test_build_refuses_to_submit_against_a_stale_cluster_bundle(monkeypatch):
    # sync carries tracked files only, so the cluster keeps its old bundle.
    # The build's smokes validate whichever bundle they load and would report
    # NATIVE_SMOKES_PASSED against a stale one, so this is the only gate.
    calls = _fake_bundle(monkeypatch, local="a" * 64, remote="b" * 64)
    with pytest.raises(SystemExit, match="push-tables"):
        olivia.cmd_build(argparse.Namespace(watch=False))
    assert not any("sbatch" in " ".join(call) for call in calls)


def test_script_rejects_a_manifest_digest_that_is_not_the_current_bundle(tmp_path,
                                                                        monkeypatch):
    # A hand-copied digest naming the cluster's own stale bundle would pass
    # every downstream self-check: it proves only that the cluster agrees
    # with itself.
    calls = _fake_bundle(monkeypatch, local="a" * 64, remote="a" * 64)
    submit = tmp_path / "submit.sh"
    submit.write_text("true\n", encoding="utf-8")
    with pytest.raises(SystemExit, match="not the current bundle"):
        olivia.cmd_script(argparse.Namespace(
            file=str(submit),
            args=[f"{olivia.MANIFEST_SHA_KEY}={'b' * 64}", "RUN_TAG=x"]))
    assert not any("bash" in call and "-s" in call for call in calls)


def test_script_resolves_auto_to_the_verified_current_digest(tmp_path, monkeypatch):
    calls = _fake_bundle(monkeypatch, local="a" * 64, remote="a" * 64)
    submit = tmp_path / "submit.sh"
    submit.write_text("true\n", encoding="utf-8")
    olivia.cmd_script(argparse.Namespace(
        file=str(submit),
        args=[f"{olivia.MANIFEST_SHA_KEY}=auto", "RUN_TAG=x"]))
    forwarded = calls[-1]
    assert f"{olivia.MANIFEST_SHA_KEY}={'a' * 64}" in forwarded
    assert "RUN_TAG=x" in forwarded


def test_script_refuses_auto_while_the_cluster_bundle_is_stale(tmp_path, monkeypatch):
    _fake_bundle(monkeypatch, local="a" * 64, remote="b" * 64)
    submit = tmp_path / "submit.sh"
    submit.write_text("true\n", encoding="utf-8")
    with pytest.raises(SystemExit, match="push-tables"):
        olivia.cmd_script(argparse.Namespace(
            file=str(submit), args=[f"{olivia.MANIFEST_SHA_KEY}=auto"]))


def test_script_strips_cr_before_piping_to_remote_bash(tmp_path, monkeypatch):
    # A CRLF working copy makes `set -euo pipefail` arrive as `pipefail\r`,
    # and remote bash dies with "invalid option name" before a single line
    # runs.  Nothing local catches it: .gitattributes pins the tree to eol=lf
    # and git normalises on commit, so the committed blob is clean and
    # `git status` reports the CRLF file UNMODIFIED.  Only the pipe sees it.
    seen = {}

    def fake_text(args, *, stdin=None):
        seen["args"] = list(args)
        seen["stdin"] = stdin
        return "ok\n"

    monkeypatch.setattr(olivia, "text", fake_text)
    submit = tmp_path / "submit.sh"
    submit.write_bytes(b"set -euo pipefail\r\necho hi\r\n")

    olivia.cmd_script(argparse.Namespace(file=str(submit), args=["RUN_TAG=x"]))

    assert seen["stdin"] == b"set -euo pipefail\necho hi\n"
    assert b"\r" not in seen["stdin"]


def test_push_tables_skips_the_upload_when_the_cluster_is_already_current(monkeypatch,
                                                                         capsys):
    calls = _fake_bundle(monkeypatch, local="a" * 64, remote="a" * 64)
    olivia.cmd_push_tables(argparse.Namespace())
    assert "already current" in capsys.readouterr().out
    # Only the digest probe ran; no 150 MB tar was built or sent.
    assert len(calls) == 1


def _fake_capture_remote(monkeypatch, present: set[str]) -> list[list[str]]:
    """Stand in for the cluster: `present` names the side-cars that exist.

    The tar call reports failure so cmd_pull_capture stops with its own error
    instead of trying to unpack bytes we never produced; the argv it was
    about to run is what the test is really after.
    """
    calls: list[list[str]] = []

    class Result:
        def __init__(self, code: int) -> None:
            self.returncode = code
            self.stdout = b""
            self.stderr = b""

    def fake_ssh(argv, check=True):
        calls.append(list(argv))
        if argv[0] == "test":
            path = argv[2]
            if path.endswith("/capture/rrea_reduced.csv"):
                return Result(0)          # locates the capture/ subdirectory
            return Result(0 if path.rsplit("/capture/", 1)[-1] in present else 1)
        return Result(1)                   # the tar

    monkeypatch.setattr(olivia, "ssh", fake_ssh)
    return calls


def test_pull_capture_fetches_only_the_side_cars_that_exist(monkeypatch, tmp_path):
    """A capture missing a side-car must still pull cleanly.

    The optional files are probed rather than listed unconditionally: a
    missing path fails the remote tar outright, which is why both used to be
    fetched by hand and were easy to forget.
    """
    calls = _fake_capture_remote(
        monkeypatch, {"rrea_video/photon_band_series.csv"})
    with pytest.raises(SystemExit, match="remote tar failed"):
        olivia.cmd_pull_capture(argparse.Namespace(
            captures=["run_a"], dest=tmp_path, list=False))

    tar = [call for call in calls if call[0] == "tar"][0]
    # Every required file, plus the side-car that exists -- and NOT the one
    # that does not, which is what would break the tar.
    for name in olivia.CAPTURE_ANALYSIS_FILES:
        assert name in tar
    assert "rrea_video/photon_band_series.csv" in tar
    assert "rrea_video/current_profile.csv" not in tar


def test_pull_capture_required_and_optional_sets_are_disjoint():
    """The photon band CSV must NOT be required: it exists only after the
    host-side extractor has been run, and a capture that has not been reduced
    still has to pull."""
    assert not set(olivia.CAPTURE_ANALYSIS_FILES) & set(olivia.CAPTURE_OPTIONAL_FILES)
    # Every optional side-car must be one a figure actually reads, and none
    # may be required -- a capture that has not been reduced still has to pull.
    assert all(name.startswith("rrea_video/")
               for name in olivia.CAPTURE_OPTIONAL_FILES)
