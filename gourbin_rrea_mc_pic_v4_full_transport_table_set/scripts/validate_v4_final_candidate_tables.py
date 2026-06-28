#!/usr/bin/env python3
"""Strict validation for Gourbin/WarpX RREA non-Moller v4 final-candidate package."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import random
import sys
from pathlib import Path
from typing import Dict, List

sys.path.insert(0, str(Path(__file__).resolve().parent))
from runtime_reference_samplers import (  # noqa: E402
    ME_C2_EV,
    highland_theta0_rad,
    sample_annihilation_at_rest,
    sample_brems_angle_geant4_tsai,
    sample_compton_free_electron_kn,
    sample_pair_correlated_cascade,
)

PAIR_NUCLEAR_THRESHOLD_EV = 2.0 * ME_C2_EV
PAIR_TRIPLET_THRESHOLD_EV = 4.0 * ME_C2_EV
OLD_PROXY_FILES = [
    "compton_recoil_energy_cdf_air.csv",
    "compton_scatter_angle_cdf_air.csv",
    "pair_energy_share_cdf_air.csv",
    "pair_angle_cdf_air.csv",
    "photoelectric_electron_energy_air.csv",
    "electron_elastic_transport_mfp_air.csv",
    "positron_elastic_transport_mfp_air.csv",
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def read_csv(path: Path) -> List[Dict[str, str]]:
    with path.open("r", newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def validate_manifest(root: Path, outdir: Path, issues: List[str]) -> Dict[str, str]:
    manifest_path = outdir / "manifest.v4_strict_final_candidate.json"
    table_hashes: Dict[str, str] = {}
    if manifest_path.exists():
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        table_hashes = dict(manifest.get("tables_sha256", {}))
        base = outdir
        expected_statuses = {"final_candidate_not_drop_in_v3_runtime"}
    else:
        # The tracked repo table set stores the schema-4 manifest at package root
        # and table paths below mc_tables/.  Keep this validator usable both for
        # the original handoff generated_tables/ layout and the checked-in repo
        # layout used by WarpX runtime tests.
        manifest_path = root / "manifest.rrea_mc_pic_v4_full_transport.json"
        if not manifest_path.exists():
            issues.append("missing schema-4 final-candidate manifest")
            return {}
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        for entry in list(manifest.get("tables", [])) + list(manifest.get("runtime_model_tables", [])):
            rel = Path(entry.get("path", ""))
            if not rel.name:
                continue
            table_hashes[rel.name] = str(entry.get("sha256", ""))
        base = root
        expected_statuses = {
            "final_candidate_not_drop_in_v3_runtime",
            "final_candidate_fail_closed_until_runtime_contracts_pass",
            "final_candidate_runtime_contracts_passed",
        }
    for name, expected in table_hashes.items():
        p = (base / name) if manifest_path.parent == outdir else (base / "mc_tables" / name)
        if not p.exists():
            issues.append(f"manifest table missing: {name}")
            continue
        got = sha256_file(p)
        if got != expected:
            issues.append(f"sha256 mismatch for {name}: manifest={expected} actual={got}")
    for fname in OLD_PROXY_FILES:
        if (outdir / fname).exists():
            issues.append(f"old unsafe proxy file present: {fname}")
    status = manifest.get("status")
    if status not in expected_statuses:
        issues.append(f"unexpected manifest status: {status}")
    return table_hashes


def validate_photon_rates(outdir: Path, issues: List[str]) -> Dict[str, float]:
    rows = read_csv(outdir / "photon_channel_probabilities_air.csv")
    max_norm_err = 0.0
    for r in rows:
        e = float(r["energy_eV"])
        s = sum(float(r[k]) for k in [
            "p_compton_charged_feedback",
            "p_photoelectric_charged_feedback",
            "p_pair_nuclear_charged_feedback",
            "p_pair_triplet_charged_feedback",
        ])
        max_norm_err = max(max_norm_err, abs(s - 1.0))
        if e < PAIR_NUCLEAR_THRESHOLD_EV and float(r["p_pair_nuclear_charged_feedback"]) != 0.0:
            issues.append(f"nuclear pair probability nonzero below threshold at {e:g} eV")
        if e < PAIR_TRIPLET_THRESHOLD_EV and float(r["p_pair_triplet_charged_feedback"]) != 0.0:
            issues.append(f"triplet pair probability nonzero below threshold at {e:g} eV")
    if max_norm_err > 5e-12:
        issues.append(f"photon charged-channel normalization error too large: {max_norm_err:g}")
    return {"photon_channel_probability_max_abs_error": max_norm_err}


def validate_brems(outdir: Path, issues: List[str]) -> Dict[str, float]:
    rows = read_csv(outdir / "bremsstrahlung_mfp_air.csv")
    max_rel = 0.0
    for r in rows:
        implied = float(r["mean_photon_energy_eV"]) / float(r["brems_mfp_m_stp"])
        target = float(r["discrete_radiative_loss_eV_per_m_stp"])
        rel = abs(implied - target) / target if target > 0 else 0.0
        max_rel = max(max_rel, rel)
        if rel > 1e-10:
            issues.append(f"brems rate-yield mismatch at {r['primary_energy_eV']}: rel={rel:g}")
    cdf = read_csv(outdir / "brems_photon_energy_cdf_air.csv")
    groups: Dict[str, List[Dict[str, str]]] = {}
    for r in cdf:
        groups.setdefault(r["primary_energy_eV"], []).append(r)
    for e, g in groups.items():
        if abs(float(g[0]["cdf_u"])) > 1e-15 or abs(float(g[-1]["cdf_u"]) - 1.0) > 1e-15:
            issues.append(f"brems CDF endpoints not exact for {e}")
        us = [float(r["cdf_u"]) for r in g]
        ks = [float(r["photon_fraction"]) for r in g]
        if any(us[i] > us[i+1] for i in range(len(us)-1)):
            issues.append(f"brems CDF not monotonic for {e}")
        if any(k < 0.05 or k > 1.0 for k in ks):
            issues.append(f"brems photon fraction outside cutoff/end bounds for {e}")
    return {"brems_rate_yield_max_relative_error": max_rel}


def validate_runtime_samplers(issues: List[str]) -> Dict[str, float]:
    rng = random.Random(123456789)
    max_compton_residual = 0.0
    for energy in [1e3, 1e4, 1e5, 1e6, 1e8, 1e10]:
        tmax = energy * (2.0 * (energy / ME_C2_EV)) / (1.0 + 2.0 * (energy / ME_C2_EV))
        for _ in range(200):
            ev = sample_compton_free_electron_kn(energy, rng)
            max_compton_residual = max(max_compton_residual, abs(ev.conservation_residual_eV))
            if not (0.0 <= ev.recoil_electron_energy_eV <= tmax * (1.0 + 1e-12)):
                issues.append(f"Compton recoil outside kinematic bounds at {energy:g} eV")
            if abs(ev.scattered_photon_energy_eV + ev.recoil_electron_energy_eV - energy) > max(1e-8, 1e-12 * energy):
                issues.append(f"Compton energy conservation failure at {energy:g} eV")
    for energy in [1e3, 1e5, 1e7, 1e9]:
        for _ in range(100):
            ba = sample_brems_angle_geant4_tsai(energy, rng)
            if not (0.0 <= ba.theta_rad <= math.pi and -1.0 <= ba.cos_theta <= 1.0 and 0.0 <= ba.phi_rad < 2.0 * math.pi):
                issues.append(f"brems angle sampler bounds failure at {energy:g} eV")
    for _ in range(50):
        aa = sample_annihilation_at_rest(rng)
        dot = sum(a*b for a, b in zip(aa.photon1_direction, aa.photon2_direction))
        if abs(dot + 1.0) > 1e-12:
            issues.append("annihilation at rest photons are not back-to-back")
        if abs(aa.photon1_energy_eV - ME_C2_EV) > 1e-9 or abs(aa.photon2_energy_eV - ME_C2_EV) > 1e-9:
            issues.append("annihilation at rest photon energy incorrect")
    pair = sample_pair_correlated_cascade(2.0e6, "nuclear", rng)
    pair_sum = pair.electron_energy_eV + pair.positron_energy_eV + pair.local_deposit_energy_eV
    if abs(pair_sum - (2.0e6 - 2.0 * ME_C2_EV)) > 1.0e-6:
        issues.append("pair nuclear energy conservation failed")
    triplet = sample_pair_correlated_cascade(3.0e6, "triplet", rng)
    triplet_sum = triplet.electron_energy_eV + triplet.positron_energy_eV + triplet.recoil_electron_energy_eV
    if not triplet.creates_target_ion or abs(triplet_sum - (3.0e6 - 2.0 * ME_C2_EV)) > 1.0e-6:
        issues.append("pair triplet energy/ion bookkeeping failed")
    theta = highland_theta0_rad(1e6, 1.0, 303.9533860672814)
    if not (0.1 < theta < 2.0):
        issues.append(f"Highland smoke value out of sanity range: {theta:g}")
    return {"compton_max_kinematic_residual_eV": max_compton_residual, "pair_reference_sampler": "passed"}


def validate_process_status(outdir: Path, issues: List[str]) -> Dict[str, object]:
    rows = read_csv(outdir / "process_status.csv")
    statuses = {r["process"]: r["status"] for r in rows}
    expected_ready = {
        "photoelectric_secondaries": "photoelectric_shell_subshell_final_candidate",
        "pair_final_state": "pair_correlated_kinematic_runtime_final_candidate",
    }
    for proc, expected in expected_ready.items():
        if statuses.get(proc) != expected:
            issues.append(f"process_status {proc} expected {expected}, got {statuses.get(proc)}")
    for proc in ["positron_collision_drag", "elastic_multiple_scattering"]:
        if proc not in statuses:
            issues.append(f"process_status missing {proc}")
        elif statuses[proc].startswith("source_anchored_final") or statuses[proc].startswith("final_candidate"):
            issues.append(f"{proc} incorrectly marked final/final-candidate: {statuses[proc]}")
    return {"process_count": len(rows), "remaining_nonfinal_gates_are_fail_closed": True}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    ap.add_argument("--outdir", type=Path, default=None)
    ap.add_argument("--report", type=Path, default=None)
    args = ap.parse_args()
    root = args.root.resolve()
    outdir = (args.outdir or root / "generated_tables").resolve()
    report = (args.report or root / "validation" / "validation_report.v4_strict_final_candidate.json").resolve()
    issues: List[str] = []
    summary: Dict[str, object] = {}
    summary["table_hashes"] = validate_manifest(root, outdir, issues)
    summary.update(validate_photon_rates(outdir, issues))
    summary.update(validate_brems(outdir, issues))
    summary.update(validate_runtime_samplers(issues))
    summary.update(validate_process_status(outdir, issues))
    summary["passed"] = not issues
    summary["issues"] = issues
    report.parent.mkdir(parents=True, exist_ok=True)
    report.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2, sort_keys=True))
    return 0 if not issues else 1


if __name__ == "__main__":
    raise SystemExit(main())
