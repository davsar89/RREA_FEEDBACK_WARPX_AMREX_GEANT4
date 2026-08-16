#!/usr/bin/env python3
"""Tests for the Phase 4 fluid-closure scan reader."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

import compare_rrea_fluid_closure_scan as scan  # noqa: E402


def test_electron_share_is_density_ratio_independent():
    """Every mobility is reduced by the SAME density ratio, so it cancels.

    If it did not, the share would depend on altitude and could not be read
    off global populations at all.
    """
    mu = (0.076, 1.4e-4, 1.9e-4)
    row = {"total_ne_low": "1e17", "total_n_pos": "2e17", "total_n_neg": "1e17"}
    scaled = {key: str(float(value) * 0.25) for key, value in row.items()}
    assert scan.electron_share(row, mu) == pytest.approx(
        scan.electron_share(scaled, mu))


def test_electrons_dominate_when_mobility_ratio_says_so():
    """Electron mobility is ~500x the ion values, so even a small n_e leads."""
    mu = (0.076, 1.4e-4, 1.9e-4)
    row = {"total_ne_low": "1e16", "total_n_pos": "1e17", "total_n_neg": "1e17"}
    share = scan.electron_share(row, mu)
    assert share is not None and share > 0.9


def test_share_is_none_when_columns_are_missing():
    assert scan.electron_share({"total_ne_low": "1e17"}, (0.076, 1.4e-4, 1.9e-4)) is None


def test_extreme_picks_the_right_end():
    rows = [{"c": "3"}, {"c": "-9"}, {"c": "5"}]
    assert scan.extreme(rows, "c", "min") == -9.0
    assert scan.extreme(rows, "c", "max") == 5.0
    assert scan.extreme(rows, "c", "absmax") == -9.0


def test_screening_uses_extremes_not_final_row():
    """A point that screens hard then rebounds must not read as unscreened."""
    columns = {column for column, _ in scan.SCREENING}
    assert "field_fraction_mean_accel_region" in columns
    assert all(how in ("min", "max", "absmax") for _, how in scan.SCREENING)


def test_mobilities_come_from_the_shipped_config():
    mu_e, mu_pos, mu_neg = scan.mobilities()
    assert mu_e > mu_pos and mu_e > mu_neg  # electrons are far more mobile
    assert 0.0 < mu_pos < 1e-3 and 0.0 < mu_neg < 1e-3


def _write(tmp_path: Path, sigmas: list[float]) -> Path:
    header = ("step,time_s,native_seed_particle_count,total_ne_low,"
              "total_n_pos,total_n_neg,max_sigma\n")
    rows = "".join(
        f"{40 * i},{i * 1e-6},1000,1e17,2e17,1e17,{s}\n"
        for i, s in enumerate(sigmas, start=1)
    )
    (tmp_path / "rrea_reduced.csv").write_text(header + rows, encoding="utf-8")
    return tmp_path


def test_still_rising_sigma_is_flagged_not_read_as_a_peak(tmp_path, capsys):
    """The trap: max-so-far is the latest row while sigma still climbs.

    Reading that as "the |M| peak" compares an early, necessarily
    electron-dominated share against a prediction about ~76 us.
    """
    scan.report_split(_write(tmp_path, [1.0, 2.0, 3.0, 4.0]))
    out = capsys.readouterr().out
    assert "NOT YET COMPARABLE" in out
    assert "still rising" in out


def test_turned_over_sigma_is_read_as_the_peak(tmp_path, capsys):
    scan.report_split(_write(tmp_path, [1.0, 5.0, 4.0, 3.0]))
    out = capsys.readouterr().out
    assert "NOT YET COMPARABLE" not in out
    assert "turned over" in out


def test_no_roulette_precondition_is_enforced():
    """The whole point of this comparator versus the cutoff A/B one."""
    source = Path(scan.__file__).read_text(encoding="utf-8")
    assert "PRECONDITION" not in source
    assert "resample_thin_rounds" not in source


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__, "-q"]))
