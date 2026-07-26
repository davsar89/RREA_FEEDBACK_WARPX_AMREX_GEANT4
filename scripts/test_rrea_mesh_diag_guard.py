#!/usr/bin/env python3
"""Guard: no harness may silently write per-step rrea_diag mesh trees.

Root cause of the recurring inode-quota / slow-I/O incidents (job 1483479, and
again 2026-07-22 on the constant-field rig): a harness sets ``rrea.diag_interval``
(the reduced-CSV cadence) but forgets ``rrea.mesh_diag_interval``, so the engine
falls back to the legacy ``-1`` behavior and dumps a ~450-file mesh tree every
diag_interval steps.  On a long run that is millions of inodes and a large
wall-time tax for output NOTHING downstream consumes (analyses read the reduced
CSV / video_diag frames).

The defense asserted here: **every override-building harness is explicit.**
Any ``scripts/*.py`` that emits an ``rrea.diag_interval=`` ParmParse override
must also emit ``rrea.mesh_diag_interval=`` -- set to ``0`` unless the script
is an allow-listed intentional mesh consumer.  (The engine default remains the
legacy ``-1`` = follow diag_interval: the engine source was reverted 2026-07-22
to the exact opt_popctl_20260718 production build, so the harness-level guard
is the protection.)

Run: ``python scripts/test_rrea_mesh_diag_guard.py`` or ``pytest`` it.
"""

from __future__ import annotations

import re
from pathlib import Path

SCRIPTS_DIR = Path(__file__).resolve().parent

# Scripts that DELIBERATELY write mesh trees because they read them back (they
# must still set mesh_diag_interval EXPLICITLY -- just not necessarily to 0).
# Scripts that deliberately write mesh trees because they read them back. (Empty since
# 2026-07-22: the two former mesh consumers, the photon-absorption and positron-band
# validators, were deleted with the validation battery.)
INTENTIONAL_MESH_CONSUMERS: set[str] = set()

_MESH_OVERRIDE_ANY = re.compile(r'rrea\.mesh_diag_interval')
_MESH_OVERRIDE_OFF = re.compile(r'rrea\.mesh_diag_interval\s*=\s*0(?!\d)')


def _emits_diag_interval(text: str) -> bool:
    # Match the override-string form: f"rrea.diag_interval={...}" or
    # "rrea.diag_interval=1" -- not a bare docstring mention.
    return bool(re.search(r'["\']rrea\.diag_interval=', text))


def find_offenders() -> list[str]:
    offenders: list[str] = []
    for path in sorted(SCRIPTS_DIR.glob("*.py")):
        if path.name.startswith("test_") or path.name == Path(__file__).name:
            continue
        text = path.read_text(encoding="utf-8", errors="ignore")
        if not _emits_diag_interval(text):
            continue
        if not _MESH_OVERRIDE_ANY.search(text):
            offenders.append(
                f"{path.name}: emits rrea.diag_interval but never sets "
                f"rrea.mesh_diag_interval (would inherit the mesh-tree default)"
            )
            continue
        if path.name in INTENTIONAL_MESH_CONSUMERS:
            continue
        if not _MESH_OVERRIDE_OFF.search(text):
            offenders.append(
                f"{path.name}: sets rrea.mesh_diag_interval but not to 0 and is "
                f"not an allow-listed mesh consumer"
            )
    return offenders


def test_no_harness_writes_mesh_trees_by_default() -> None:
    offenders = find_offenders()
    assert not offenders, "mesh-diag guard failed:\n  " + "\n  ".join(offenders)


if __name__ == "__main__":
    test_no_harness_writes_mesh_trees_by_default()
    print("OK: all diag_interval harnesses set mesh_diag_interval explicitly")
