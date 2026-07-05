#!/usr/bin/env python3
"""Validate the repo-native schema-4 RREA full-transport table set.

The schema-4 package is the current best available full-transport model.  This
validator checks table hashes, forbidden proxy tables, calibrated defaults, and
runtime sampler/table completeness.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "manifest.json"
REPORT = ROOT / "validation" / "validation_report.rrea_mc_pic_full_transport.json"
PAIR_NUCLEAR_THRESHOLD_EV = 1.0219979e6
PAIR_TRIPLET_THRESHOLD_EV = 2.0439958e6
OLD_PROXY_FILES = {
    "compton_recoil_energy_cdf_air.csv",
    "compton_scatter_angle_cdf_air.csv",
    "pair_energy_share_cdf_air.csv",
    "pair_angle_cdf_air.csv",
    "photoelectric_electron_energy_air.csv",
    "electron_elastic_transport_mfp_air.csv",
    "positron_elastic_transport_mfp_air.csv",
}
REQUIRED_PROCESS_STATUS_KEYS = {
    "electron_collision_loss",
    "electron_hard_moller",
    "electron_bremsstrahlung",
    "compton",
    "photoelectric",
    "pair_production",
    "positron_transport",
    "positron_annihilation",
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def read_csv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open("r", newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def load_manifest() -> dict[str, Any]:
    return json.loads(MANIFEST.read_text(encoding="utf-8"))


def rel(path: Path) -> str:
    try:
        return path.resolve().relative_to(ROOT).as_posix()
    except ValueError:
        return path.as_posix()


def check_table_hashes(manifest: dict[str, Any], issues: list[str]) -> None:
    for section in ("tables", "runtime_model_tables", "source_data"):
        for entry in manifest.get(section, []):
            path = ROOT / str(entry["path"])
            if not path.exists():
                issues.append(f"missing_{section}_file:{entry['path']}")
                continue
            actual = sha256_file(path)
            if actual != entry.get("sha256"):
                issues.append(f"sha256_mismatch:{entry['path']}:{actual}")


def check_old_proxy_absence(issues: list[str]) -> None:
    for name in sorted(OLD_PROXY_FILES):
        if (ROOT / "mc_tables" / name).exists():
            issues.append(f"old_proxy_file_present:{name}")


def check_brems_rate_yield(issues: list[str]) -> float:
    rows = read_csv(ROOT / "mc_tables" / "bremsstrahlung_mfp_air.csv")
    max_rel = 0.0
    for row in rows:
        mean = float(row["mean_photon_energy_eV"])
        mfp = float(row["brems_mfp_m_stp"])
        target = float(row["discrete_radiative_loss_eV_per_m_stp"])
        implied = mean / mfp
        relerr = abs(implied - target) / target if target > 0 else 0.0
        max_rel = max(max_rel, relerr)
        if relerr > 1.0e-10:
            issues.append(f"brems_rate_yield_mismatch:{row['primary_energy_eV']}:{relerr:.6e}")
    return max_rel


def check_brems_cdf(issues: list[str]) -> None:
    groups: dict[str, list[dict[str, str]]] = {}
    for row in read_csv(ROOT / "mc_tables" / "brems_photon_energy_cdf_air.csv"):
        groups.setdefault(row["primary_energy_eV"], []).append(row)
    if not groups:
        issues.append("brems_cdf_empty")
        return
    for energy, rows in groups.items():
        us = [float(r["cdf_u"]) for r in rows]
        photons = [float(r["photon_energy_eV"]) for r in rows]
        if abs(us[0]) > 1e-15 or abs(us[-1] - 1.0) > 1e-15:
            issues.append(f"brems_cdf_missing_endpoints:{energy}")
        if any(us[i] <= us[i - 1] for i in range(1, len(us))):
            issues.append(f"brems_cdf_nonmonotone_u:{energy}")
        if any(photons[i] < photons[i - 1] for i in range(1, len(photons))):
            issues.append(f"brems_cdf_nonmonotone_energy:{energy}")
        primary = float(energy)
        if photons[0] < 0.0 or photons[-1] > primary:
            issues.append(f"brems_cdf_energy_bounds:{energy}")


def check_photon_channels(issues: list[str]) -> float:
    max_err = 0.0
    for row in read_csv(ROOT / "mc_tables" / "photon_channel_probabilities_air.csv"):
        e = float(row["energy_eV"])
        vals = [
            float(row["p_compton_charged_feedback"]),
            float(row["p_photoelectric_charged_feedback"]),
            float(row["p_pair_nuclear_charged_feedback"]),
            float(row["p_pair_triplet_charged_feedback"]),
        ]
        if any(v < -1e-14 or v > 1.0 + 1e-12 for v in vals):
            issues.append(f"photon_channel_probability_out_of_bounds:{e:.12e}")
        total = sum(vals)
        max_err = max(max_err, abs(total - 1.0))
        if abs(total - 1.0) > 5e-12:
            issues.append(f"photon_channel_sum_mismatch:{e:.12e}:{total:.16e}")
        if e < PAIR_NUCLEAR_THRESHOLD_EV and float(row["p_pair_nuclear_charged_feedback"]) != 0.0:
            issues.append(f"pair_nuclear_probability_below_threshold:{e:.12e}")
        if e < PAIR_TRIPLET_THRESHOLD_EV and float(row["p_pair_triplet_charged_feedback"]) != 0.0:
            issues.append(f"pair_triplet_probability_below_threshold:{e:.12e}")
    return max_err


def check_photoelectric_subshell_cdf(issues: list[str]) -> int:
    path = ROOT / "mc_tables" / "photoelectric_subshell_cdf_air.csv"
    if not path.exists():
        issues.append("photoelectric_subshell_cdf_missing")
        return 0
    groups: dict[tuple[str, str], list[dict[str, str]]] = {}
    for row in read_csv(path):
        groups.setdefault((row["primary_energy_eV"], row.get("source_row_index", "")), []).append(row)
    if not groups:
        issues.append("photoelectric_subshell_cdf_empty")
        return 0
    for (energy, source_row_index), rows in groups.items():
        e_ev = float(energy)
        prob_sum = sum(float(r["subshell_probability"]) for r in rows)
        if abs(prob_sum - 1.0) > 1.0e-10:
            issues.append(f"photoelectric_subshell_probability_sum:{energy}:{source_row_index}:{prob_sum:.16e}")
        if abs(float(rows[-1]["cdf_u"]) - 1.0) > 1.0e-12:
            issues.append(f"photoelectric_subshell_cdf_missing_endpoint:{energy}:{source_row_index}")
        prev = -1.0
        for row in rows:
            u = float(row["cdf_u"])
            binding = float(row["binding_energy_eV"])
            relaxation = float(row["relaxation_energy_eV"])
            if u <= prev:
                issues.append(f"photoelectric_subshell_cdf_nonmonotone:{energy}:{source_row_index}")
                break
            prev = u
            if binding < 0.0 or relaxation < 0.0 or binding > e_ev:
                issues.append(f"photoelectric_subshell_energy_bounds:{energy}:{source_row_index}:{row.get('element_symbol','?')}:{row.get('shell_id','?')}")
    edge_rows = [
        r for rows in groups.values() for r in rows
        if r.get("source_edge_label", "").strip() == "18 K"
        and r.get("element_Z") == "18" and r.get("shell_id") == "K"
    ]
    if not edge_rows:
        issues.append("photoelectric_argon_k_edge_high_side_missing")
    return len(groups)


def check_hard_moller_subtraction(issues: list[str]) -> None:
    rows = read_csv(ROOT / "mc_tables" / "electron_total_effective_drag_air.csv")
    seen_nonzero = False
    for row in rows:
        coll = float(row["collision_loss_unrestricted_eV_per_m_stp"])
        hm = float(row["hard_moller_explicit_loss_eV_per_m_stp"])
        restricted = float(row["collision_loss_restricted_eV_per_m_stp"])
        if hm > 1.0e-20:
            seen_nonzero = True
        if restricted < -1e-9:
            issues.append(f"restricted_collision_negative:{row['energy_eV']}")
        if abs(max(0.0, coll - hm) - restricted) > max(1e-6, 1e-10 * coll):
            issues.append(f"hard_moller_subtraction_mismatch:{row['energy_eV']}")
    if not seen_nonzero:
        issues.append("hard_moller_loss_not_subtracted_anywhere")



def check_positron_transport_tables(issues: list[str]) -> None:
    required = {
        "positron_collision_loss_air.csv": ("energy_eV", "positron_collision_loss_eV_per_m_stp"),
        "positron_effective_drag_air.csv": ("energy_eV", "positron_effective_drag_eV_per_m_stp"),
        "positron_hard_bhabha_mfp_air.csv": ("energy_eV", "bhabha_hard_mfp_m_stp"),
        "positron_hard_bhabha_energy_loss_air.csv": ("energy_eV", "hard_bhabha_energy_loss_eV_per_m_stp"),
        "positron_hard_bhabha_secondary_cdf_air.csv": ("primary_energy_eV", "secondary_energy_eV"),
        "positron_bremsstrahlung_mfp_air.csv": ("energy_eV", "positron_brems_mfp_m_stp"),
        "positron_transport_mfp_air.csv": ("energy_eV", "transport_mfp_m_stp"),
        "positron_wentzel_large_angle_mfp_air.csv": ("energy_eV", "large_angle_mfp_m_stp"),
        "electron_transport_mfp_air.csv": ("energy_eV", "transport_mfp_m_stp"),
        "electron_wentzel_large_angle_mfp_air.csv": ("energy_eV", "large_angle_mfp_m_stp"),
    }
    for fname, cols in required.items():
        path = ROOT / "mc_tables" / fname
        if not path.exists():
            issues.append(f"required_v4_transport_table_missing:{fname}")
            continue
        rows = read_csv(path)
        if not rows:
            issues.append(f"required_v4_transport_table_empty:{fname}")
            continue
        for col in cols:
            if col not in rows[0]:
                issues.append(f"required_v4_transport_column_missing:{fname}:{col}")
        value_col = cols[1]
        if value_col in rows[0]:
            for row in rows:
                value = float(row[value_col])
                if not math.isfinite(value) or value <= 0.0:
                    hard_bhabha_loss_below_threshold = (
                        fname == "positron_hard_bhabha_energy_loss_air.csv" and value >= 0.0
                    )
                    disabled_bhabha_mfp_below_threshold = (
                        fname == "positron_hard_bhabha_mfp_air.csv" and value >= 1.0e98
                    )
                    if not (hard_bhabha_loss_below_threshold or disabled_bhabha_mfp_below_threshold):
                        issues.append(f"required_v4_transport_nonpositive:{fname}:{row.get(cols[0], '?')}")
                        break
    groups: dict[str, list[dict[str, str]]] = {}
    cdf_path = ROOT / "mc_tables" / "positron_hard_bhabha_secondary_cdf_air.csv"
    if cdf_path.exists():
        for row in read_csv(cdf_path):
            groups.setdefault(row["primary_energy_eV"], []).append(row)
        for energy, rows in groups.items():
            us = [float(r["cdf_u"]) for r in rows]
            vals = [float(r["secondary_energy_eV"]) for r in rows]
            if abs(us[0]) > 1e-15 or abs(us[-1] - 1.0) > 1e-15:
                issues.append(f"positron_bhabha_cdf_missing_endpoints:{energy}")
            if any(us[i] <= us[i-1] for i in range(1, len(us))):
                issues.append(f"positron_bhabha_cdf_nonmonotone_u:{energy}")
            if any(vals[i] < vals[i-1] for i in range(1, len(vals))):
                issues.append(f"positron_bhabha_cdf_nonmonotone_energy:{energy}")


def check_manifest_policy(manifest: dict[str, Any], issues: list[str], require_final: bool) -> None:
    if str(manifest.get("schema_version")) not in {"4", "5"}:
        issues.append("manifest_not_schema_4_or_5")
    if manifest.get("hard_moller_loss_supplied") is not True:
        issues.append("hard_moller_loss_not_supplied")
    if manifest.get("photon_feedback") != "enabled":
        issues.append("photon_feedback_not_enabled")
    if manifest.get("positron_transport") != "enabled":
        issues.append("positron_transport_not_enabled")
    if manifest.get("status") not in {"current_best_available_v4_full_transport", "current_best_available_v5_gs_transport", "final_candidate_runtime_contracts_passed"}:
        issues.append("manifest_status_not_recognized_current_v4_transport")
    hard_moller_mfp_scale = manifest.get("hard_moller_mfp_scale")
    if not isinstance(hard_moller_mfp_scale, (int, float)) or not math.isfinite(float(hard_moller_mfp_scale)) or float(hard_moller_mfp_scale) <= 0.0:
        issues.append("hard_moller_mfp_scale_missing_or_invalid")
    elif abs(float(hard_moller_mfp_scale) - 1.0) > 1.0e-12:
        issues.append(f"hard_moller_mfp_scale_not_current_default:{hard_moller_mfp_scale}")
    if manifest.get("hard_moller_mfp_scale_status") != "physical_default_after_2026_07_transport_fixes":
        issues.append("hard_moller_mfp_scale_status_not_current_default")
    if (
        manifest.get("hard_bhabha_mfp_scale_policy")
        != "use_hard_moller_mfp_scale_for_calibrated_hard_delta_electron_production_consistency"
    ):
        issues.append("hard_bhabha_mfp_scale_policy_missing_or_invalid")
    electron_collision_loss_scale = manifest.get("electron_collision_loss_scale")
    if (
        not isinstance(electron_collision_loss_scale, (int, float))
        or not math.isfinite(float(electron_collision_loss_scale))
        or float(electron_collision_loss_scale) <= 0.0
    ):
        issues.append("electron_collision_loss_scale_missing_or_invalid")
    elif abs(float(electron_collision_loss_scale) - 1.0) > 1.0e-12:
        issues.append(
            f"electron_collision_loss_scale_not_current_default:{electron_collision_loss_scale}")
    if (
        manifest.get("electron_collision_loss_scale_status")
        != "physical_default_after_2026_07_transport_fixes"
    ):
        issues.append("electron_collision_loss_scale_status_not_current_default")
    electron_scattering_theta_scale = manifest.get("electron_scattering_theta_scale")
    if (
        not isinstance(electron_scattering_theta_scale, (int, float))
        or not math.isfinite(float(electron_scattering_theta_scale))
        or float(electron_scattering_theta_scale) <= 0.0
    ):
        issues.append("electron_scattering_theta_scale_missing_or_invalid")
    elif abs(float(electron_scattering_theta_scale) - 1.0) > 1.0e-12:
        issues.append(
            f"electron_scattering_theta_scale_not_current_default:{electron_scattering_theta_scale}")
    if (
        manifest.get("electron_scattering_theta_scale_status")
        != "physical_default_after_2026_07_transport_fixes"
    ):
        issues.append("electron_scattering_theta_scale_status_not_current_default")
    runtime = manifest.get("runtime_contracts", {})
    if runtime.get("runtime_contracts_enabled_by_default") is not True:
        issues.append("schema4_runtime_contracts_should_be_enabled_by_default")
    if runtime.get("schema4_best_available_runtime_default") is not True:
        issues.append("schema4_best_available_runtime_default_missing")
    if require_final:
        process_status = manifest.get("process_status", {})
        for name in sorted(REQUIRED_PROCESS_STATUS_KEYS):
            if name not in process_status:
                issues.append(f"v4_required_process_status_missing:{name}")


def check_gs_schema5(issues: list[str]) -> None:
    """Structural checks for the schema-5 Goudsmit-Saunderson + positron-brems tables."""
    mc = ROOT / "mc_tables"
    for species in ("electron", "positron"):
        # elastic MFP + screening eta
        mfp = mc / f"{species}_elastic_mfp_air.csv"
        if not mfp.exists():
            issues.append(f"gs_elastic_mfp_missing:{species}")
        else:
            with mfp.open(newline="") as f:
                rows = list(csv.DictReader(f))
            for col in ("primary_energy_eV", "elastic_mfp_m_stp", "screening_eta", "transport_mfp_m_stp"):
                if rows and col not in rows[0]:
                    issues.append(f"gs_elastic_mfp_missing_col:{species}:{col}")
            if any(float(r["elastic_mfp_m_stp"]) <= 0 or float(r["screening_eta"]) <= 0 for r in rows):
                issues.append(f"gs_elastic_mfp_nonpositive:{species}")
        # 2D angle CDF: per (energy, path) group cdf strictly up, one_minus_cos non-increasing
        cdf = mc / f"{species}_gs_angle_cdf_air.csv"
        if not cdf.exists():
            issues.append(f"gs_angle_cdf_missing:{species}")
            continue
        with cdf.open(newline="") as f:
            rows = list(csv.DictReader(f))
        groups: dict[tuple[str, str], list[tuple[float, float]]] = {}
        for r in rows:
            groups.setdefault((r["primary_energy_eV"], r["path_over_elastic_mfp"]), []).append(
                (float(r["cdf"]), float(r["one_minus_cos_theta"])))
        bad_u = bad_x = 0
        for pts in groups.values():
            us = [p[0] for p in pts]
            xs = [p[1] for p in pts]
            if any(us[i] <= us[i - 1] for i in range(1, len(us))):
                bad_u += 1
            if any(xs[i] > xs[i - 1] + 1e-9 for i in range(1, len(xs))):
                bad_x += 1
        if bad_u:
            issues.append(f"gs_angle_cdf_u_nonmonotone:{species}:{bad_u}")
        if bad_x:
            issues.append(f"gs_angle_cdf_cos_nonmonotone:{species}:{bad_x}")
    pcdf = mc / "positron_brems_photon_energy_cdf_air.csv"
    if not pcdf.exists():
        issues.append("positron_brems_cdf_missing")
    else:
        with pcdf.open(newline="") as f:
            rows = list(csv.DictReader(f))
        groups2: dict[str, list[tuple[float, float]]] = {}
        for r in rows:
            groups2.setdefault(r["primary_energy_eV"], []).append(
                (float(r["cdf_u"]), float(r["photon_fraction"])))
        for e, pts in groups2.items():
            us = [p[0] for p in pts]
            if abs(us[0]) > 1e-9 or abs(us[-1] - 1.0) > 1e-9:
                issues.append(f"positron_brems_cdf_endpoints:{e}")
                break


def validate(require_final: bool) -> dict[str, Any]:
    manifest = load_manifest()
    issues: list[str] = []
    check_manifest_policy(manifest, issues, require_final)
    check_table_hashes(manifest, issues)
    check_old_proxy_absence(issues)
    brems_err = check_brems_rate_yield(issues)
    check_brems_cdf(issues)
    photon_err = check_photon_channels(issues)
    photo_groups = check_photoelectric_subshell_cdf(issues)
    check_hard_moller_subtraction(issues)
    if str(manifest.get("schema_version")) == "5":
        check_gs_schema5(issues)
    payload = {
        "status": "passed" if not issues else "failed",
        "schema_version": manifest.get("schema_version"),
        "manifest": rel(MANIFEST),
        "manifest_sha256": sha256_file(MANIFEST),
        "require_final_physics": require_final,
        "old_proxy_files_absent": not any((ROOT / "mc_tables" / name).exists() for name in OLD_PROXY_FILES),
        "brems_rate_yield_max_relative_error": brems_err,
        "photon_channel_probability_max_abs_error": photon_err,
        "photoelectric_subshell_energy_group_count": photo_groups,
        "pair_final_state_runtime_status": manifest.get("process_status", {}).get("pair_final_state", {}).get("status", ""),
        "pair_final_state_model": "correlated_invariant_mass_two_stage_bethe_heitler_style_runtime_sampler",
        "issue_count": len(issues),
        "issues": issues,
    }
    REPORT.parent.mkdir(parents=True, exist_ok=True)
    REPORT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return payload


def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--seed-ok", action="store_true", help=argparse.SUPPRESS)
    ap.add_argument("--require-final-physics", action="store_true", help="Require schema-4 process/table completeness.")
    return ap.parse_args()


def main() -> None:
    args = parse_args()
    payload = validate(require_final=args.require_final_physics)
    print(json.dumps(payload, indent=2, sort_keys=True))
    if payload["issues"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
