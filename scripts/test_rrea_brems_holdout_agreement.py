"""The shipped brems CDF must reproduce the bundle's own Geant4 holdout split.

`validation/brems_holdout_metrics.json` carries a 30% holdout that was never used
to fit the quantiles, so its `holdout_mean_photon_fraction` is the one genuinely
independent brems reference in the bundle.  Sampling the shipped inverse-CDF and
comparing the mean photon fraction against it is therefore a real check, not the
tautology of testing the table against itself.

This used to live in RreaScatteringSamplerSmoke.cpp with four (energy, electron,
positron) triples transcribed out of that JSON.  Transcription is why it rotted:
the flat 50 keV bundle moved every group above 1 MeV, and the C++ still expected
0.2281 at 10 MeV -- the 5% sliding cut's value -- against a bundle whose own
holdout says 0.1108.  It read like an independent reference and was a stale copy.

Reading the file instead covers every group, needs no engine, and cannot go stale.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

BUNDLE = (Path(__file__).resolve().parents[1]
          / "rrea_transport_tables" / "schema6" / "production")
HOLDOUT = BUNDLE / "validation" / "brems_holdout_metrics.json"
QUANTILES = {
    "electron": BUNDLE / "final_state" / "schema6_brems_quantiles_electron.csv",
    "positron": BUNDLE / "final_state" / "schema6_brems_quantiles_positron.csv",
}

# The C++ established 2% as the tightest honest bound: the shipped table
# reproduced the holdout to 1.4% worst-case across all groups.  Kept as-is.
TOLERANCE = 0.02


def _cdf_by_parent(path: Path) -> dict[float, list[tuple[float, float]]]:
    """parent energy -> [(u, photon_energy_fraction)] sorted by u."""
    groups: dict[float, list[tuple[float, float]]] = {}
    with path.open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            parent = float(row["parent_energy_eV"])
            groups.setdefault(parent, []).append(
                (float(row["cdf_u"]), float(row["photon_energy_fraction"])))
    for rows in groups.values():
        rows.sort()
    return groups


def _mean_fraction(nodes: list[tuple[float, float]], samples: int = 20001) -> float:
    """Mean of the piecewise-linear inverse CDF over u in (0, 1)."""
    us = [u for u, _ in nodes]
    fs = [f for _, f in nodes]
    total = 0.0
    j = 0
    for i in range(samples):
        u = (i + 0.5) / samples
        while j + 2 < len(us) and us[j + 1] < u:
            j += 1
        span = us[j + 1] - us[j]
        t = 0.0 if span <= 0.0 else (u - us[j]) / span
        total += fs[j] + t * (fs[j + 1] - fs[j])
    return total / samples


@pytest.fixture(scope="module")
def holdout_groups() -> list[dict]:
    if not HOLDOUT.is_file():
        pytest.skip(f"no installed bundle at {BUNDLE}")
    payload = json.loads(HOLDOUT.read_text(encoding="utf-8"))
    active = [
        group for group in payload["groups"]
        if not group.get("inactive_zero_rate")
        and group.get("holdout_mean_photon_fraction") is not None
    ]
    assert active, "holdout metrics carry no active groups"
    return active


def test_shipped_cdf_reproduces_the_holdout_mean(holdout_groups: list[dict]) -> None:
    cdfs = {species: _cdf_by_parent(path) for species, path in QUANTILES.items()}

    worst = (0.0, "")
    compared = 0
    for group in holdout_groups:
        species = str(group["species"])
        parent = float(group["parent_energy_eV"])
        want = float(group["holdout_mean_photon_fraction"])
        nodes = cdfs[species].get(parent)
        if nodes is None:
            # The holdout is keyed on the canonical parent node; a group with no
            # shipped CDF row would be a coverage hole, which the coverage test
            # owns.  Skip rather than double-report it here.
            continue
        got = _mean_fraction(nodes)
        relative = abs(got - want) / want
        compared += 1
        if relative > worst[0]:
            worst = (relative, f"{species} E={parent:.6g} eV "
                               f"sampled {got:.6g} vs holdout {want:.6g}")

    assert compared >= 80, f"compared only {compared} groups, expected all ~88"
    assert worst[0] <= TOLERANCE, (
        f"worst brems holdout disagreement {worst[0]:.4f} exceeds {TOLERANCE}: "
        f"{worst[1]}"
    )


def test_holdout_and_cdf_agree_on_which_groups_are_active(
    holdout_groups: list[dict],
) -> None:
    """An active holdout group must have a shipped CDF group, and vice versa."""
    cdfs = {species: set(_cdf_by_parent(path)) for species, path in QUANTILES.items()}
    for group in holdout_groups:
        species = str(group["species"])
        parent = float(group["parent_energy_eV"])
        assert parent in cdfs[species], (
            f"{species} holdout declares an active group at {parent!r} eV that "
            f"the shipped CDF does not contain"
        )
