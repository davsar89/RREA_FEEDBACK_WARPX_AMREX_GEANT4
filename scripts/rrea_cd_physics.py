#!/usr/bin/env python3
"""Coleman-Dwyer campaign physics values, cohorts and derived ceilings."""

from __future__ import annotations

import json
import math
from pathlib import Path


CD_INITIAL_SEED_COUNT = 100_000
CD_ESCALATED_SEED_COUNT = 200_000
CD_INITIAL_SEED_DESIGN = "coleman_dwyer_100k_unit_weight"
CD_ESCALATED_SEED_DESIGN = "coleman_dwyer_200k_unit_weight"

# The single all-physics early-time field grid and realization cohorts, read
# by the driver and the report.
CD_ALL_PHYSICS_10US_SCOPE = "early-time-all-physics-cd-comparison-10us"
CD_ALL_PHYSICS_10US_LABEL = "EARLY_TIME_ALL_PHYSICS_CD_COMPARISON_10US"
CD_ALL_PHYSICS_10US_STOP_TIME_S = 10.0e-6
CD_ALL_PHYSICS_10US_E0_KV_PER_M = (
    82.5,
    85.0,
    87.5,
    90.0,
    95.0,
    100.0,
    105.0,
    107.5,
    110.0,
    112.5,
    115.0,
    117.5,
    119.0,
)
CD_COHORT_ENGINEERING = "engineering"
CD_COHORT_CONFIRMATORY_100K = "confirmatory_100k"
CD_COHORT_CONFIRMATORY_200K = "confirmatory_200k"
# Engineering IDs below the production seed count: a reduced-statistics
# timestep ladder, never pooled with or promoted to a scientific ensemble.
CD_COHORT_DIAGNOSTIC = "diagnostic_reduced"
CD_ALL_PHYSICS_ENGINEERING_IDS = tuple(range(3))
CD_ALL_PHYSICS_CONFIRM_100K_IDS = tuple(range(100, 110))
CD_ALL_PHYSICS_CONFIRM_200K_IDS = tuple(range(200, 210))


def cd_all_physics_cohort_name(realization_id: int, seed_count: int) -> str:
    """Return the fixed cohort name, rejecting unplanned IDs or seed counts."""

    if realization_id in CD_ALL_PHYSICS_ENGINEERING_IDS:
        if 0 < seed_count < CD_INITIAL_SEED_COUNT:
            return CD_COHORT_DIAGNOSTIC
        expected_seed_count = CD_INITIAL_SEED_COUNT
        cohort = CD_COHORT_ENGINEERING
    elif realization_id in CD_ALL_PHYSICS_CONFIRM_100K_IDS:
        expected_seed_count = CD_INITIAL_SEED_COUNT
        cohort = CD_COHORT_CONFIRMATORY_100K
    elif realization_id in CD_ALL_PHYSICS_CONFIRM_200K_IDS:
        expected_seed_count = CD_ESCALATED_SEED_COUNT
        cohort = CD_COHORT_CONFIRMATORY_200K
    else:
        raise ValueError(
            f"realization id {realization_id} is outside the fixed all-physics cohorts"
        )
    if seed_count != expected_seed_count:
        raise ValueError(
            f"{cohort} realization {realization_id} requires "
            f"{expected_seed_count} unit-weight seeds"
        )
    return cohort


def cd_transport_rng_seed(realization_id: int) -> int:
    """The one campaign rule mapping a realization id to its transport seed."""

    return 7_000_001 + int(realization_id)


def cd_diagnostic_seed_design(seed_count: int, reason: str | None) -> str:
    """Name a deliberately under-powered engine-diagnostic realization.

    Kept out of ``cd_seed_design`` on purpose: a timestep-convergence study
    needs a RATIO between rungs, which is a paired comparison where seed noise
    largely cancels, so it can run at a fraction of the full statistics.
    That makes it cheap enough to afford three rungs -- but it is not a
    scientific realization, and the design string says so in its own name so a
    reduced-statistics run can never be pooled with scientific ones by accident.
    """
    if not (isinstance(reason, str) and reason.strip()):
        raise ValueError("a diagnostic seed count requires an explicit reason")
    if not isinstance(seed_count, int) or not 0 < seed_count < CD_INITIAL_SEED_COUNT:
        raise ValueError(
            "a diagnostic seed count must be a positive integer below the "
            f"production {CD_INITIAL_SEED_COUNT}"
        )
    return f"diagnostic_reduced_{seed_count}_unit_weight"


def cd_seed_design(seed_count: int, escalation_reason: str | None) -> str:
    """Return one of the two separate unit-weight scientific cohorts; only the
    200k escalation carries (and requires) a reason."""
    if seed_count == CD_INITIAL_SEED_COUNT:
        if escalation_reason:
            raise ValueError("the 100k cohort may not carry an escalation reason")
        return CD_INITIAL_SEED_DESIGN
    if seed_count == CD_ESCALATED_SEED_COUNT:
        if not escalation_reason:
            raise ValueError("the 200k escalation requires an explicit reason")
        return CD_ESCALATED_SEED_DESIGN
    raise ValueError(
        f"C&D seed count must be {CD_INITIAL_SEED_COUNT} or "
        f"{CD_ESCALATED_SEED_COUNT}")


def cd_population_ceilings(seed_count: int, multiplication_276: float) -> dict[str, int]:
    """Return the campaign memory backstops from the conservative 276 curve.

    A strict-ceiling abort is itself a result: a species' projected count reached
    its ceiling (electrons: five times the 276 reference), beyond the recordable range.
    """
    if seed_count <= 0:
        raise ValueError("seed_count must be positive")
    if not math.isfinite(multiplication_276) or multiplication_276 <= 0.0:
        raise ValueError("multiplication_276 must be finite and positive")

    million = 1_000_000

    def round_up_million(value: float) -> int:
        if not math.isfinite(value) or value > (2**63 - 1):
            raise ValueError("population ceiling exceeds the supported integer range")
        return int(math.ceil(value / million) * million)

    electron = round_up_million(5.0 * seed_count * multiplication_276)
    return {
        "electron": electron,
        "photon": round_up_million(2.0 * electron),
        "positron": round_up_million(0.5 * electron),
    }


def cd_transport_cutoffs(config: Path, low_eV: float | None) -> dict[str, float]:
    """Effective energies for interpreting C&D measurements, in checkpoint units."""
    table = json.loads(config.read_text())
    return {
        "low_energy_cutoff_eV": table["charged_energy_range_eV"][0] if low_eV is None else low_eV,
        "photon_cutoff_eV": table["brems_absolute_cutoff_eV"],
        "hard_moller_secondary_threshold_eV": table["hard_moller_secondary_threshold_eV"],
    }


def cd_model_settings(command: list[str]) -> dict:
    """Physical and resampling controls that must stay fixed within a dt ladder."""
    settings = {}
    for token in command:
        if token.startswith(("rrea.population_target_", "rrea.population_control_",
                             "rrea.population_split_", "rrea.charging_current_",
                             "rrea.material_", "rrea.ion_", "rrea.positive_ion_",
                             "rrea.negative_ion_", "rrea.electron_ion_", "rrea.fluid_detachment_")):
            key, value = token.removeprefix("rrea.").split("=", 1)
            settings[key] = value if key == "ion_mobility_model" else float(value)
    return settings
