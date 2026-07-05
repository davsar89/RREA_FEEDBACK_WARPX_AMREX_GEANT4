#!/usr/bin/env python3
"""Focused static/math checks for schema-4 photon and positron runtime contracts."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any

ME_C2_EV = 510_998.95000
PAIR_NUCLEAR_THRESHOLD_EV = 2.0 * ME_C2_EV
PAIR_TRIPLET_THRESHOLD_EV = 4.0 * ME_C2_EV
OLD_PROXY_FILES = {
    "compton_recoil_energy_cdf_air.csv",
    "compton_scatter_angle_cdf_air.csv",
    "pair_energy_share_cdf_air.csv",
    "pair_angle_cdf_air.csv",
    "photoelectric_electron_energy_air.csv",
    "electron_elastic_transport_mfp_air.csv",
    "positron_elastic_transport_mfp_air.csv",
}


def require_tokens(path: Path, tokens: list[str], issues: list[str]) -> None:
    if not path.exists():
        issues.append(f"missing_file:{path.as_posix()}")
        return
    text = path.read_text(encoding="utf-8")
    for token in tokens:
        if token not in text:
            issues.append(f"missing_token:{path.as_posix()}:{token}")


def check_math_contracts(issues: list[str]) -> None:
    photon_e = 1.0e6
    mu = 0.0
    scattered = photon_e / (1.0 + (photon_e / ME_C2_EV) * (1.0 - mu))
    recoil = photon_e - scattered
    if abs((scattered + recoil) - photon_e) > 1.0e-9:
        issues.append("compton_energy_relation_failed")
    if abs(PAIR_NUCLEAR_THRESHOLD_EV - 1.0219979e6) > 1.0:
        issues.append(f"pair_nuclear_threshold_unexpected:{PAIR_NUCLEAR_THRESHOLD_EV}")
    if abs(PAIR_TRIPLET_THRESHOLD_EV - 2.0439958e6) > 1.0:
        issues.append(f"pair_triplet_threshold_unexpected:{PAIR_TRIPLET_THRESHOLD_EV}")

    ez_v_per_m = -81_000.0
    dir_z = 1.0
    electron_work_per_m = -(ez_v_per_m * dir_z)
    positron_work_per_m = ez_v_per_m * dir_z
    if electron_work_per_m <= 0.0 or positron_work_per_m >= 0.0:
        issues.append("positron_opposite_charge_sign_math_failed")
    if abs(electron_work_per_m + positron_work_per_m) > 1.0e-12:
        issues.append("electron_positron_field_work_not_opposite")


def check_manifest_policy(repo_root: Path, issues: list[str]) -> dict[str, Any]:
    manifest_path = repo_root / "rrea_transport_tables" / "manifest.json"
    if not manifest_path.exists():
        issues.append(f"missing_manifest:{manifest_path.as_posix()}")
        return {}
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    table_root = manifest_path.parent / "mc_tables"
    for name in sorted(OLD_PROXY_FILES):
        if (table_root / name).exists():
            issues.append(f"old_schema3_proxy_present_in_schema4:{name}")
    if manifest.get("hard_moller_mfp_scale") != 80.0:
        issues.append(f"hard_moller_mfp_scale_changed:{manifest.get('hard_moller_mfp_scale')}")
    if (
        manifest.get("hard_bhabha_mfp_scale_policy")
        != "use_hard_moller_mfp_scale_for_calibrated_hard_delta_electron_production_consistency"
    ):
        issues.append("hard_bhabha_mfp_scale_policy_missing_or_invalid")
    if manifest.get("electron_collision_loss_scale") != 0.15:
        issues.append(f"electron_collision_loss_scale_changed:{manifest.get('electron_collision_loss_scale')}")
    if manifest.get("electron_scattering_theta_scale") != 0.5:
        issues.append(f"electron_scattering_theta_scale_changed:{manifest.get('electron_scattering_theta_scale')}")
    runtime = manifest.get("runtime_contracts", {})
    if runtime.get("schema4_best_available_runtime_default") is not True:
        issues.append("schema4_best_available_runtime_default_missing")
    return {
        "manifest_status": manifest.get("status"),
        "best_available_runtime_default": runtime.get("schema4_best_available_runtime_default"),
    }


def validate(repo_root: Path) -> dict[str, Any]:
    issues: list[str] = []
    require_tokens(
        repo_root / "native_amrex_rrea" / "src" / "RreaInteractionTables.cpp",
        [
            "SampleComptonKleinNishinaFinalState",
            "SamplePhotoelectricFinalState",
            "SamplePairFinalState",
            "schema4_pair_energy_closure",
            "Schema-4 manifest refuses old proxy table",
        ],
        issues,
    )
    require_tokens(
        repo_root / "native_amrex_rrea" / "warpx_overlay" / "Source" / "RREA" / "RreaParticleInteraction.cpp",
        [
            "schema4_positron_opposite_charge_field_work",
            "e_parallel_positron_v_per_m * ds_sub_m",
            "schema4_compton_scattered_photon_below_cutoff",
            "schema4_pair_below_cutoff_positron_annihilates_at_rest",
            "schema4_positron_annihilation_uses_table_sampler",
            "schema4_local_energy_deposit_uses_w_air",
            "schema4_bhabha_secondary_threshold_guard",
            "RecordPositronBhabhaEvent",
        ],
        issues,
    )
    require_tokens(
        repo_root / "native_amrex_rrea" / "warpx_overlay" / "Source" / "RREA" / "RreaRng.H",
        ["PositronAnnihilationAccept"],
        issues,
    )
    check_math_contracts(issues)
    manifest_summary = check_manifest_policy(repo_root, issues)
    return {
        "status": "passed" if not issues else "failed",
        "issues": issues,
        "manifest_summary": manifest_summary,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, default=Path.cwd())
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()
    payload = validate(args.repo_root.resolve())
    if args.json:
        print(json.dumps(payload, indent=2, sort_keys=True))
    else:
        print(payload["status"])
        for issue in payload["issues"]:
            print(issue)
    return 0 if payload["status"] == "passed" else 1


if __name__ == "__main__":
    raise SystemExit(main())
