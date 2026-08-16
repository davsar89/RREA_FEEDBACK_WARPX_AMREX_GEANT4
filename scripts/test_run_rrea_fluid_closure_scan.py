#!/usr/bin/env python3
"""Tests for the Phase 4 scan point definitions."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

import run_rrea_fluid_closure_scan as runner  # noqa: E402


def _args(tmp_path):
    return argparse.Namespace(
        warpx_exe=Path("/exe"), run_root=tmp_path, manifest=Path("/m.json"),
        manifest_sha256="a" * 64, ranks=12,
        poisson_relative_tolerance=1e-9, poisson_absolute_tolerance=1e-11,
        poisson_max_mg_iterations=1000, poisson_max_bottom_iterations=200,
        injected_real_electrons=1e12)


def test_points_carry_the_production_seed_normalization(tmp_path):
    """The capture_defaults fallback is 1e14 -- 100x the production profile.

    Screening is nonlinear in the seed, so a point that silently ran 1e14
    would live on a different physics timeline than a 1e12 baseline. The
    first local baseline attempt did exactly that (found 2026-08-15).
    """
    argv = runner.command(_args(tmp_path), "nu3_lo",
                          "--attachment-nu3-stp-s", 1.0e7)
    seed = float(argv[argv.index("--injected-real-electrons") + 1])
    assert seed == 1e12


def test_points_inherit_the_survivable_solver_settings(tmp_path):
    """Engine defaults abort at t=8.5 us under the re-anchored closure.

    A scan point that silently ran rtol 1e-10 / atol 1e-12 / budget 200 /
    bottom 20 would die at the same wall as the un-retuned baseline, and the
    unattended chain would compare fragments. Every point command must carry
    the solver settings explicitly, plus its OWN checkpoint prefix so rotation
    against the shared root cannot delete its checkpoints.
    """
    argv = runner.command(_args(tmp_path), "nu3_lo",
                          "--attachment-nu3-stp-s", 1.0e7)
    for flag in ("--poisson-relative-tolerance", "--poisson-absolute-tolerance",
                 "--poisson-max-mg-iterations",
                 "--poisson-max-bottom-iterations", "--overwrite-output"):
        assert flag in argv, flag
    prefix = argv[argv.index("--checkpoint-prefix") + 1]
    assert "scan_nu3_lo" in prefix


def test_every_point_moves_exactly_one_knob(tmp_path):
    """A two-knob point cannot attribute the difference it produces."""
    knobs = set()
    for name, flag, value, why in runner.POINTS:
        argv = runner.command(_args(tmp_path), name, flag, value)
        assert argv.count(flag) == 1
        knobs.add(flag)
    assert len(runner.POINTS) == len(set(n for n, *_ in runner.POINTS))


def test_the_ion_channel_is_covered(tmp_path):
    """Ions carried ~65% of sigma before the re-anchor.

    A scan over the two electron knobs alone measures a third of the closure,
    which is exactly what the plan calls under-specified.
    """
    flags = {flag for _, flag, _, _ in runner.POINTS}
    assert any("ion" in flag for flag in flags)
    assert any("attachment-nu3" in flag for flag in flags)
    assert any("electron-reduced-mobility" in flag for flag in flags)


def test_window_is_20us_not_10(tmp_path):
    """10 us reads the transient's phase, not the screening amplitude."""
    argv = runner.command(_args(tmp_path), *runner.POINTS[0][:3])
    stop = argv[argv.index("--stop-time-s") + 1]
    assert float(stop) == pytest.approx(2.0e-5)


def test_each_point_gets_its_own_output_dir(tmp_path):
    dirs = {
        runner.command(_args(tmp_path), name, flag, value)[
            runner.command(_args(tmp_path), name, flag, value).index("--output-dir") + 1]
        for name, flag, value, _ in runner.POINTS
    }
    assert len(dirs) == len(runner.POINTS)


def test_values_are_inside_their_published_bands():
    values = {name: value for name, _, value, _ in runner.POINTS}
    assert 1.0e7 <= values["nu3_lo"] <= 1.8e7      # de Urquijo-derived band
    assert values["nu3_hi"] == pytest.approx(1.89e7)  # D&C central
    assert 0.074 <= values["mu_e_hi"] <= 0.09      # Dutton measured band
    assert values["ion_mu_neg"] == pytest.approx(2.1e-4)  # D&C


def test_every_point_records_why(tmp_path):
    """A bare number in a scan is unreviewable a month later."""
    for _, _, _, why in runner.POINTS:
        assert why and len(why) > 15


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__, "-q"]))
