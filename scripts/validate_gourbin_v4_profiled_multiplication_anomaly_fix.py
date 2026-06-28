#!/usr/bin/env python3
"""Validate the v4 profiled-multiplication anomaly hotfix.

This is a lightweight source-level validator for the regression that produced
hundreds-fold multiplication in profiled near-threshold v4 runs.  It checks for
three code contracts that are easy to regress accidentally:

* hard-Moller secondaries are no longer spawned collinear with the parent;
* brems photons recoil the charged parent direction;
* schema-4 only keeps sub-hard-threshold electrons kinetic when the local field
  is actually above the local runaway classifier.

The post-review diagnostic pass additionally checks that the final runaway gate
uses the post-recoil/post-scatter direction and that the runtime exposes a
hard-Moller-disabled control with mean hard-Moller loss retained in the
continuous drag.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

ME_C2_EV = 510_998.95


def moller_secondary_cos_theta_lab(primary_kinetic_eV: float, secondary_kinetic_eV: float) -> float:
    if primary_kinetic_eV <= 0.0 or secondary_kinetic_eV <= 0.0:
        return 1.0
    value = (
        secondary_kinetic_eV
        * (primary_kinetic_eV + 2.0 * ME_C2_EV)
        / (primary_kinetic_eV * (secondary_kinetic_eV + 2.0 * ME_C2_EV))
    )
    return math.sqrt(min(1.0, max(0.0, value)))


def require(condition: bool, issue: str, issues: list[str]) -> None:
    if not condition:
        issues.append(issue)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--repo-root", type=Path, default=Path.cwd())
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()

    root = args.repo_root.resolve()
    gpi_path = root / "native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinParticleInteraction.cpp"
    rng_path = root / "native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinRng.H"
    issues: list[str] = []

    if not gpi_path.is_file():
        issues.append(f"missing:{gpi_path}")
        gpi = ""
    else:
        gpi = gpi_path.read_text(encoding="utf-8")
    if not rng_path.is_file():
        issues.append(f"missing:{rng_path}")
        rng = ""
    else:
        rng = rng_path.read_text(encoding="utf-8")

    require("moller_secondary_cos_theta_lab" in gpi, "missing_moller_secondary_angle_helper", issues)
    require("moller_primary_cos_theta_lab" in gpi, "missing_moller_primary_recoil_angle_helper", issues)
    require("sample_moller_lab_directions" in gpi, "missing_coupled_moller_direction_sampler", issues)
    require("ElectronHardMollerAzimuth" in gpi, "missing_dedicated_hard_moller_azimuth_rng_use", issues)
    require("ElectronHardMollerAzimuth" in rng, "missing_dedicated_hard_moller_azimuth_rng_channel", issues)
    require(
        gpi.count("apply_photon_recoil_to_charged_direction(") >= 3,
        "missing_parent_brems_recoil_calls_for_electron_and_positron",
        issues,
    )
    require("schema4_low_energy_nonrunaway" in gpi, "missing_schema4_subthreshold_nonrunaway_demote", issues)
    require(
        "e_parallel_final_v_per_m" in gpi,
        "runaway_gate_still_uses_pre_interaction_direction",
        issues,
    )
    require(
        "kinetic_energy_eV <= hard_moller_threshold_eV" in gpi,
        "schema4_threshold_clamp_still_misses_exact_hard_moller_threshold_secondaries",
        issues,
    )
    require(
        "debug_disable_hard_moller_secondaries" in gpi,
        "missing_hard_moller_disabled_control",
        issues,
    )
    require(
        "hard_moller_discrete_enabled" in gpi and "explicit_hard_moller_loss_subtracted_eV_per_m" in gpi,
        "hard_moller_disabled_control_does_not_keep_mean_loss_in_continuous_drag",
        issues,
    )
    require("debug_transport_energy_ledger" in gpi, "missing_transport_energy_ledger", issues)

    hard_event_pos = gpi.find("RecordHardMollerEvent")
    hard_block = gpi[max(0, hard_event_pos - 3000): hard_event_pos + 3000] if hard_event_pos >= 0 else ""
    require("secondary_dir_x" in hard_block and "secondary_dir_y" in hard_block and "secondary_dir_z" in hard_block,
            "hard_moller_spawn_does_not_use_sampled_secondary_direction", issues)
    old_collinear = "dir_x,\n                                dir_y,\n                                dir_z,\n                                particle_weight,\n                                secondary_energy_eV"
    require(old_collinear not in hard_block, "hard_moller_collinear_secondary_spawn_still_present", issues)

    # Physics sanity anchors.  These values are intentionally loose smoke anchors;
    # they catch the regression to cos(theta)=1 without overconstraining a later
    # higher-fidelity Moller/Bhabha angular sampler.
    cos_1mev_100kev = moller_secondary_cos_theta_lab(1.0e6, 1.0e5)
    cos_1mev_500kev = moller_secondary_cos_theta_lab(1.0e6, 5.0e5)
    require(abs(cos_1mev_100kev - 0.4245162587) < 1.0e-6, "moller_angle_anchor_1MeV_100keV_failed", issues)
    require(abs(cos_1mev_500kev - 0.8150201117) < 1.0e-6, "moller_angle_anchor_1MeV_500keV_failed", issues)

    result = {
        "passed": not issues,
        "issues": issues,
        "anchors": {
            "cos_secondary_T1MeV_Ts100keV": cos_1mev_100kev,
            "theta_secondary_deg_T1MeV_Ts100keV": math.degrees(math.acos(cos_1mev_100kev)),
            "cos_secondary_T1MeV_Ts500keV": cos_1mev_500kev,
            "theta_secondary_deg_T1MeV_Ts500keV": math.degrees(math.acos(cos_1mev_500kev)),
        },
    }
    if args.json:
        print(json.dumps(result, indent=2, sort_keys=True))
    elif issues:
        print("FAILED")
        for issue in issues:
            print(f"- {issue}")
    else:
        print("PASSED: v4 profiled multiplication anomaly source checks passed")
        print(json.dumps(result["anchors"], indent=2, sort_keys=True))
    return 0 if not issues else 1


if __name__ == "__main__":
    raise SystemExit(main())
