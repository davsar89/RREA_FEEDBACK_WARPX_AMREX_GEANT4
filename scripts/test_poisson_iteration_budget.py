#!/usr/bin/env python3
"""Every technical solver knob is retunable on a restart; physics stays pinned.

The re-anchored fluid closure stiffened the conductivity operator until MLMG
exhausted its V-cycles at t=8.5 us, aborting a capture with `MLMG failed`, and
the fix could not be tested from a checkpoint because the knobs were pinned.
User rule (2026-08-15): technical unless it is a physical parameter, and every
technical key must be retunable mid-run. The whole rrea.poisson_* family is
technical, matched by PREFIX in the driver's restart contract so a newly
plumbed member can never ship pinned again (atol did exactly that for half a
day). The accepted trade: a tolerance change is recorded only in argv
provenance, not as an epoch deviation.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

import run_rrea_profiled_video_capture as driver  # noqa: E402


def test_solver_controls_can_be_retuned_from_a_checkpoint():
    """The whole rrea.poisson_* family must pass the restart contract.

    On 2026-08-15 an MLMG failure at t=8.5 us could not be investigated
    without a run from zero because the knobs were pinned by this layer; the
    per-key fix then left rrea.poisson_absolute_tolerance plumbed but still
    pinned. The prefix rule closes the class: exercise the real contract with
    every wired poisson token changed AND a brand-new one added.
    """
    assert "rrea.poisson_" in driver._RESTART_COMMAND_MUTABLE_PREFIXES
    base = ["x=1", "rrea.poisson_relative_tolerance=1e-10",
            "rrea.poisson_absolute_tolerance=1e-12",
            "rrea.poisson_max_mg_iterations=200",
            "rrea.poisson_max_bottom_iterations=20"]
    retuned = ["x=1", "rrea.poisson_relative_tolerance=1e-9",
               "rrea.poisson_absolute_tolerance=1e-11",
               "rrea.poisson_max_mg_iterations=1000",
               "rrea.poisson_max_bottom_iterations=200",
               "rrea.poisson_verbose=2"]
    assert (driver._restart_command_contract(base)
            == driver._restart_command_contract(retuned) == {"x": "1"})


def _coupling_source() -> str:
    return (Path(driver.__file__).resolve().parents[1] / "native_amrex_rrea"
            / "warpx_overlay" / "Source" / "Rrea"
            / "RreaWarpXCoupling.cpp").read_text(encoding="utf-8",
                                                 errors="replace")


def _canonical_body(source: str) -> str:
    start = source.index("CanonicalPhysicsConfiguration() const")
    brace = source.index("{", start)
    depth = 0
    for end in range(brace, len(source)):
        if source[end] == "{":
            depth += 1
        elif source[end] == "}":
            depth -= 1
            if depth == 0:
                return source[brace:end + 1]
    raise AssertionError("unbalanced braces")


def test_technical_parameters_are_not_in_the_canonical_configuration():
    """Rule: technical unless it is a physical parameter.

    A convergence criterion, a thread count, a label and an audit toggle are
    not physics. Gating a restart on them meant a capture had to be thrown
    away to change a solver setting, which cost ~10 h on 2026-08-15.
    """
    body = _canonical_body(_coupling_source())
    for key in (
        "rrea.poisson_relative_tolerance",
        "rrea.poisson_absolute_tolerance",
        "rrea.poisson_bottom_relative_tolerance",
        "rrea.poisson_static_relative_tolerance",
        "rrea.poisson_static_absolute_tolerance",
        "rrea.poisson_max_mg_iterations",
        "rrea.poisson_max_bottom_iterations",
        "rrea.poisson_bottom_solver",
        "rrea.transport_omp_threads",
        "rrea.fluid_omp_threads",
        "rrea.case_id",
        "warpx.load_balance_intervals_active",
    ):
        assert f'"{key}"' not in body, f"technical key back in the gate: {key}"


def test_physical_parameters_are_still_in_the_canonical_configuration():
    """The other half of the rule -- de-bloating must not gut the gate."""
    body = _canonical_body(_coupling_source())
    for key in (
        "rrea.field_profile_sha256",
        "rrea.density_profile_sha256",
        "rrea.seed_schedule_sha256",
        "rrea.interaction_table_manifest_sha256",
        "rrea.population_target_electron_macros",
        "rrea.population_split_min_weight",
        "rrea.max_electron_macros",
        "rrea.acceleration_field_v_per_m",
        "rrea.low_energy_cutoff_eV",
        "rrea.photon_feedback",
        "rrea.rng_seed",
    ):
        assert f'"{key}"' in body, f"physical key dropped from the gate: {key}"


def test_the_physics_gate_is_a_single_check():
    """One gate, one message.

    The digest comparison settles it. A second hand-written comparison of ~40
    JSON fields used to sit further down: it could only ever agree with the
    digest, and it independently re-pinned the poisson keys, so freeing them
    from the canonical set alone would have done nothing.
    """
    source = _coupling_source()
    assert source.count("physics configuration is incompatible") == 1
    assert "physics_config.txt SHA256 mismatch" not in source
    assert "canonical physics configuration is incompatible" not in source


def test_budget_is_a_typed_option_not_a_free_override():
    """rrea.* is a protected prefix; the driver must own this key."""
    import rrea_run_support as support

    with pytest.raises(SystemExit):
        support.validate_user_warpx_overrides(
            ["rrea.poisson_max_mg_iterations=1000"])
    source = Path(driver.__file__).read_text(encoding="utf-8")
    assert "--poisson-max-mg-iterations" in source


def test_tolerance_has_a_typed_option_and_a_sane_range():
    """Loosening it is a physics call, so it must be explicit and bounded."""
    source = Path(driver.__file__).read_text(encoding="utf-8")
    assert "--poisson-relative-tolerance" in source
    assert "--poisson-relative-tolerance must lie in (0, 1)" in source


def test_budget_must_be_positive():
    parser_source = Path(driver.__file__).read_text(encoding="utf-8")
    assert "--poisson-max-mg-iterations must be positive" in parser_source


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__, "-q"]))
