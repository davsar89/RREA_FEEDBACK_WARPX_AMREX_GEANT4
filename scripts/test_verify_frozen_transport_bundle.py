#!/usr/bin/env python3
"""The bundle verifier must actually fail on tampering, not just pass."""

from __future__ import annotations

import shutil
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

from verify_frozen_transport_bundle import DEFAULT_BUNDLE, verify  # noqa: E402


def _bundle_copy(tmp_path: Path) -> Path:
    if not DEFAULT_BUNDLE.is_dir():
        pytest.skip(f"frozen bundle not present at {DEFAULT_BUNDLE}")
    target = tmp_path / "production"
    shutil.copytree(DEFAULT_BUNDLE, target)
    return target


def test_intact_bundle_verifies():
    if not DEFAULT_BUNDLE.is_dir():
        pytest.skip(f"frozen bundle not present at {DEFAULT_BUNDLE}")
    assert verify(DEFAULT_BUNDLE) == []


def test_modified_table_is_detected(tmp_path):
    bundle = _bundle_copy(tmp_path)
    victim = bundle / "manifest.json"
    victim.write_text(
        victim.read_text(encoding="utf-8") + "\n", encoding="utf-8"
    )
    problems = verify(bundle)
    assert any("digest mismatch" in p and "manifest.json" in p for p in problems)


def test_missing_table_is_detected(tmp_path):
    bundle = _bundle_copy(tmp_path)
    listed = (bundle / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines()
    relative = listed[0].split(None, 1)[1].strip()
    (bundle / relative).unlink()
    assert any(f"missing: {relative}" in p for p in verify(bundle))


def test_extra_file_is_detected(tmp_path):
    # An added file means the bundle is not what was frozen, even though every
    # recorded digest still matches.
    bundle = _bundle_copy(tmp_path)
    (bundle / "stowaway.csv").write_text("1,2,3\n", encoding="utf-8")
    assert any("unlisted file present" in p for p in verify(bundle))
