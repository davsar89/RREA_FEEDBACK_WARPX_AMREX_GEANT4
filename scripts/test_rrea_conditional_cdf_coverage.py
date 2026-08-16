"""Conditional-CDF coverage: the check the engine makes at load, made early.

`require_group_coverage` in native_amrex_rrea/src/RreaInteractionTables.cpp
requires each conditional inverse-CDF to begin EXACTLY at its active rate
table's final explicit zero node and end at the certified maximum.  The rate is
opened linearly from that final zero to the first positive node, so the CDF
stores one deterministic limiting group there and nothing below it -- the rate
table owns the zeros.

A bundle that violates this loads no further: the engine throws.  Getting the
answer here instead costs a second and names the offending table.

Regression: a 2026-07-29 postprocessor change emitted zero-rate quantile rows
for all 13 sub-cut nodes to close a perceived hole in the CDF between 1 keV and
50 keV.  There was no hole, and the rows pushed the axis front from 50 keV down
to 1333.52 eV.  Every statistical gate in that bundle still reported
promotion_eligible.
"""

from __future__ import annotations

import csv
import json
import os
from pathlib import Path

import pytest

# Defaults to the installed bundle.  RREA_BUNDLE points it at a STAGED one --
# the whole value of this check is catching a bad bundle before it is installed,
# which it could not do while it could only see the installed one.
BUNDLE = Path(os.environ.get("RREA_BUNDLE") or (
    Path(__file__).resolve().parents[1]
    / "rrea_transport_tables" / "schema6" / "production"))

# The engine pins this mapping (RreaInteractionTables.cpp, expected_active_rates).
CDF_TO_RATE = {
    "brems_photon_energy_cdf_air": "electron_tracked_brems_inverse_length_air",
    "positron_brems_photon_energy_cdf_air": "positron_tracked_brems_inverse_length_air",
    "electron_moller_secondary_cdf_air": "electron_hard_moller_inverse_length_air",
    "positron_hard_bhabha_secondary_cdf_air": "positron_hard_bhabha_inverse_length_air",
}

X_COLUMNS = ("primary_energy_eV", "parent_energy_eV")
RATE_X_COLUMNS = ("energy_eV", "kinetic_energy_eV")


def _entries(manifest: dict) -> dict[str, dict]:
    """Every manifest object that names a table, keyed by name."""
    found: dict[str, dict] = {}

    def walk(node: object) -> None:
        if isinstance(node, dict):
            if "name" in node and "path" in node:
                found.setdefault(str(node["name"]), node)
            for value in node.values():
                walk(value)
        elif isinstance(node, list):
            for value in node:
                walk(value)

    walk(manifest)
    return found


def _column(row: dict, candidates: tuple[str, ...]) -> str:
    for name in candidates:
        if name in row:
            return name
    raise AssertionError(f"none of {candidates} in {sorted(row)[:6]}")


def _rows(path: Path) -> list[dict]:
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


@pytest.fixture(scope="module")
def manifest_entries() -> dict[str, dict]:
    manifest_path = BUNDLE / "manifest.json"
    if not manifest_path.is_file():
        # A checkout without the gitignored bundle may legitimately skip.  An
        # operator who NAMED a bundle may not: a mistyped RREA_BUNDLE reporting
        # "skipped" reads as success and would wave a bad bundle through.
        if os.environ.get("RREA_BUNDLE"):
            raise AssertionError(f"RREA_BUNDLE names no bundle: {manifest_path}")
        pytest.skip(f"no installed bundle at {BUNDLE}")
    return _entries(json.loads(manifest_path.read_text(encoding="utf-8")))


@pytest.mark.parametrize("cdf_name", sorted(CDF_TO_RATE))
def test_conditional_cdf_exactly_covers_its_active_rate_domain(
    manifest_entries: dict[str, dict], cdf_name: str
) -> None:
    rate_name = CDF_TO_RATE[cdf_name]
    cdf_entry = manifest_entries.get(cdf_name)
    rate_entry = manifest_entries.get(rate_name)
    assert cdf_entry is not None, f"manifest lacks {cdf_name}"
    assert rate_entry is not None, f"manifest lacks {rate_name}"

    rate_rows = _rows(BUNDLE / str(rate_entry["path"]))
    rate_x = _column(rate_rows[0], RATE_X_COLUMNS)
    rate_value = str(rate_entry["value_column"])
    rate = [(float(row[rate_x]), float(row[rate_value])) for row in rate_rows]

    first_positive = next(
        (index for index, (_, value) in enumerate(rate) if value > 0.0), None)
    assert first_positive is not None, f"{rate_name} has no positive node"

    # The engine's arithmetic: the node immediately below the first positive one.
    cdf_start = rate[first_positive - 1 if first_positive > 0 else 0][0]

    cdf_rows = _rows(BUNDLE / str(cdf_entry["path"]))
    cdf_x = cdf_entry.get("x_column") or _column(cdf_rows[0], X_COLUMNS)
    energies = sorted({float(row[str(cdf_x)]) for row in cdf_rows})

    below = [energy for energy in energies if energy < cdf_start]
    assert not below, (
        f"{cdf_name} has {len(below)} group(s) below its active-rate domain "
        f"(lowest {below[0]!r}); the rate table owns the zeros there and the "
        f"runtime never queries the CDF below {cdf_start!r}"
    )
    assert energies[0] == cdf_start, (
        f"{cdf_name} starts at {energies[0]!r}, but {rate_name}'s final "
        f"explicit zero node is {cdf_start!r}; the engine compares these with =="
    )

    assert energies[-1] == 1.0e10, (
        f"{cdf_name} ends at {energies[-1]!r}, expected the certified maximum 1e10"
    )


def test_cdf_axes_are_strictly_ascending(manifest_entries: dict[str, dict]) -> None:
    """A descending axis is how the 2026-07-29 defect first showed itself."""
    for cdf_name in sorted(CDF_TO_RATE):
        entry = manifest_entries.get(cdf_name)
        assert entry is not None, f"manifest lacks {cdf_name}"
        rows = _rows(BUNDLE / str(entry["path"]))
        x = entry.get("x_column") or _column(rows[0], X_COLUMNS)
        seen: list[float] = []
        for row in rows:
            energy = float(row[str(x)])
            if not seen or energy != seen[-1]:
                seen.append(energy)
        assert seen == sorted(seen), (
            f"{cdf_name} primary-energy axis is not ascending as emitted"
        )
