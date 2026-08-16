#!/usr/bin/env python3
"""Tests for the population-plateau watcher."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

import watch_rrea_population_plateau as watcher  # noqa: E402


def _series(macros: list[int]):
    return [(40 * i, 2.5e-9 * 40 * i, m) for i, m in enumerate(macros, start=1)]


def test_growing_population_is_not_a_plateau():
    macros = [int(1000 * 1.35**i) for i in range(2 * watcher.WINDOW)]
    growth = watcher.plateau_growth(_series(macros))
    assert growth is not None and growth > watcher.GROWTH_PLATEAU


def test_settled_population_is_a_plateau():
    macros = [1_000_000 + (i % 3) * 500 for i in range(2 * watcher.WINDOW)]
    growth = watcher.plateau_growth(_series(macros))
    assert growth is not None and growth < watcher.GROWTH_PLATEAU


def test_one_low_sample_does_not_fake_a_plateau():
    """A single dip near the end must not read as settled."""
    macros = [int(1000 * 1.4**i) for i in range(2 * watcher.WINDOW)]
    macros[-1] = macros[-2] // 4
    growth = watcher.plateau_growth(_series(macros))
    assert growth is not None and growth > watcher.GROWTH_PLATEAU


def test_roulette_sawtooth_reads_as_settled():
    """The real signal, and what the mean-based first version got wrong.

    Once roulette engages, the population cycles hard (measured: 690k <-> 1.20M
    every few rows). Comparing means reported +247% growth on a run that was
    obviously saturated; the enforced CEILING is what settles.
    """
    cycle = [700_000, 850_000, 1_000_000, 1_200_000]
    macros = (cycle * 10)[: 2 * watcher.WINDOW]
    growth = watcher.plateau_growth(_series(macros))
    assert growth is not None and growth < watcher.GROWTH_PLATEAU
    assert watcher.settled(growth, roulette=8_933_021)


def test_flat_but_no_roulette_is_not_saturation():
    """The pre-avalanche lull is also flat.

    Saturation is the CEILING being enforced, so a flat population only counts
    once the resample ledger shows roulette firing. Without that, the quiet
    start of a run would be reported as saturated.
    """
    assert not watcher.settled(growth=0.001, roulette=0)
    assert watcher.settled(growth=0.001, roulette=5)


def test_growing_population_is_never_saturated_even_with_roulette():
    assert not watcher.settled(growth=0.5, roulette=100)


def test_roulette_is_summed_from_the_resample_ledger(tmp_path):
    header = ("step,time_s,native_seed_particle_count,"
              "resample_thin_rounds,resample_killed_count\n")
    rows = "40,1e-7,1000,0,0\n80,2e-7,2000,1,7\n"
    (tmp_path / "rrea_reduced.csv").write_text(header + rows, encoding="utf-8")
    assert watcher.roulette_fired(tmp_path) == 8


def test_short_series_is_undecided_not_settled():
    assert watcher.plateau_growth(_series([1000] * (2 * watcher.WINDOW - 1))) is None


def test_reads_the_reduced_csv(tmp_path):
    header = "step,time_s,native_seed_particle_count\n"
    rows = "".join(f"{40 * i},{2.5e-9 * 40 * i},{900 + i}\n" for i in range(1, 4))
    (tmp_path / "rrea_reduced.csv").write_text(header + rows, encoding="utf-8")
    series = watcher.population_series(tmp_path)
    assert [macros for _, _, macros in series] == [901, 902, 903]


def test_missing_csv_is_empty_not_an_error(tmp_path):
    assert watcher.population_series(tmp_path) == []


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__, "-q"]))
