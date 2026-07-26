"""Argv-construction tests for olivia.py management subcommands (no network)."""

from __future__ import annotations

import argparse
import sys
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
                    "pull", "sync", "build", "cancel", "quota"):
        assert command in choices
