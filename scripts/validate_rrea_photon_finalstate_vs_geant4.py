#!/usr/bin/env python3
"""Validate the Geant4-anchored photon final-state samplers (Tier 2).

2026-07 Geant4 photon migration (docs/PHOTON_GEANT4_MIGRATION_PLAN.md).  Cross-
checks the three photon final-state fixes against the Geant4 g4_photon_finalstate
dumps (GEANT4 10.7.4 option4: G4KleinNishinaModel/LowEP Compton, SauterGavrila
photoelectric, G4BetheHeitler5DModel pair):

  A. Compton: Geant4 <E'/E> and <cos theta> vs the analytic free-electron
     Klein-Nishina moments the runtime Khan sampler reproduces.  option4 is pure
     KN only above 20 MeV (LowEP below), so >= 20 MeV is a tight gate and lower
     energies are reported as the expected Doppler/binding deviation.
  B. Photoelectric: Geant4 SauterGavrila <cos theta> vs the analytic
     Sauter-Gavrila moment the runtime sampler reproduces.
  C. Pair: confirms the committed runtime CDF table
     pair_energy_share_cdf_geant4_air.csv faithfully reproduces the raw Geant4
     BetheHeitler5D electron-energy-fraction samples (the generator round-trip),
     and that the sharing is ~symmetric (<x>~0.5).  Also emits the pair-share
     fixture for the C++ sampler smoke.

Compton/photo histograms are read from the (regenerated, uncommitted) Geant4
dump dir; the pair samples are read from the SHA-pinned source_data copy.

usage: validate_rrea_photon_finalstate_vs_geant4.py [--dump-dir DIR] [--json OUT]
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from typing import Dict, List

ROOT = Path(__file__).resolve().parents[1]
TABLE_SET = ROOT / "rrea_transport_tables"
PAIR_SAMPLES = TABLE_SET / "source_data" / "geant4_pair_finalstate_air.csv"
PAIR_CDF_TABLE = TABLE_SET / "mc_tables" / "pair_energy_share_cdf_geant4_air.csv"
DEFAULT_DUMP_DIR = ROOT / "tmp" / "scattering_validation"
ME_C2_EV = 510998.95


def read_csv(path: Path) -> List[Dict[str, str]]:
    with path.open("r", newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def kn_moments(alpha: float):
    """Analytic Klein-Nishina <E'/E> and <cos theta> (dsigma/dmu over mu)."""
    n = 400000
    h = 2.0 / n
    m0 = meps = mmu = 0.0
    for i in range(n + 1):
        mu = -1.0 + h * i
        w = 0.5 if (i == 0 or i == n) else 1.0
        eps = 1.0 / (1.0 + alpha * (1.0 - mu))
        f = eps * eps * (eps + 1.0 / eps - (1.0 - mu * mu))
        m0 += w * f
        meps += w * f * eps
        mmu += w * f * mu
    return meps / m0, mmu / m0


def sauter_gavrila_mean_mu(k_eV: float) -> float:
    gamma = 1.0 + k_eV / ME_C2_EV
    beta = math.sqrt(gamma * gamma - 1.0) / gamma
    b = 0.5 * gamma * (gamma - 1.0) * (gamma - 2.0)
    n = 400000
    h = 2.0 / n
    m0 = mmu = 0.0
    for i in range(n + 1):
        mu = -1.0 + h * i
        w = 0.5 if (i == 0 or i == n) else 1.0
        t = 1.0 - beta * mu
        f = max((1.0 - mu * mu) / (t * t * t * t) * (1.0 + b * t), 0.0)
        m0 += w * f
        mmu += w * f * mu
    return mmu / m0


def tag_of(mev: float) -> str:
    return (f"{mev:.4g}").replace(".", "p") if mev != int(mev) else f"{int(mev)}p0"


def quantile(sorted_xs: List[float], u: float) -> float:
    if not sorted_xs:
        return 0.0
    if u <= 0.0:
        return sorted_xs[0]
    if u >= 1.0:
        return sorted_xs[-1]
    pos = u * (len(sorted_xs) - 1)
    lo = int(math.floor(pos))
    hi = min(lo + 1, len(sorted_xs) - 1)
    return sorted_xs[lo] + (pos - lo) * (sorted_xs[hi] - sorted_xs[lo])


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dump-dir", type=Path, default=DEFAULT_DUMP_DIR)
    parser.add_argument("--json", type=Path,
                        default=ROOT / "runs_rrea" / "photon_finalstate_vs_geant4_validation.json")
    parser.add_argument("--fixture", type=Path,
                        default=DEFAULT_DUMP_DIR / "pair_share_fixture.csv")
    args = parser.parse_args()

    issues: List[str] = []
    report: Dict[str, object] = {}

    # ---- A. Compton vs Klein-Nishina ----
    compton = []
    for mev in (0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0):
        f = args.dump_dir / f"g4_compton_finalstate_{tag_of(mev)}MeV.csv"
        if not f.exists():
            continue
        rows = read_csv(f)
        e0 = mev * 1.0e6
        alpha = e0 / ME_C2_EV
        eps_ref, mu_ref = kn_moments(alpha)
        eps = [float(r["scattered_photon_eV"]) / e0 for r in rows]
        mus = [float(r["scattered_cos_theta"]) for r in rows]
        eps_mean = sum(eps) / len(eps)
        mu_mean = sum(mus) / len(mus)
        tight = mev >= 20.0  # option4 == pure KN only above 20 MeV
        entry = {
            "MeV": mev, "n": len(rows), "pure_kn": tight,
            "g4_mean_scattered_fraction": eps_mean, "kn_mean_scattered_fraction": eps_ref,
            "rel_eps": abs(eps_mean / eps_ref - 1.0),
            "g4_mean_costheta": mu_mean, "kn_mean_costheta": mu_ref,
        }
        compton.append(entry)
        if tight and entry["rel_eps"] > 0.01:
            issues.append(f"compton_kn_mean_deviates_{mev}MeV:{entry['rel_eps']:.4f}")
    report["compton"] = compton

    # ---- B. Photoelectric vs Sauter-Gavrila ----
    photo = []
    for mev in (0.01, 0.03, 0.1):
        f = args.dump_dir / f"g4_photo_finalstate_{tag_of(mev)}MeV.csv"
        if not f.exists():
            continue
        rows = read_csv(f)
        if len(rows) < 1000:
            continue
        t_eV = mev * 1.0e6  # photoelectron kinetic ~ photon energy at these E (binding small)
        mu_ref = sauter_gavrila_mean_mu(t_eV)
        mus = [float(r["photoelectron_cos_theta"]) for r in rows]
        mu_mean = sum(mus) / len(mus)
        entry = {"MeV": mev, "n": len(rows), "g4_mean_costheta": mu_mean,
                 "sauter_gavrila_mean_costheta": mu_ref, "abs_diff": abs(mu_mean - mu_ref)}
        photo.append(entry)
        # Loose gate: binding energy shifts the effective photoelectron energy, so
        # allow 0.05 on <cos theta>.
        if entry["abs_diff"] > 0.05:
            issues.append(f"photoelectron_sg_mean_deviates_{mev}MeV:{entry['abs_diff']:.4f}")
    report["photoelectric"] = photo

    # ---- C. Pair CDF faithfulness + fixture ----
    samples: Dict[float, List[float]] = {}
    for r in read_csv(PAIR_SAMPLES):
        e0 = float(r["primary_energy_eV"])
        denom = float(r["electron_eV"]) + float(r["positron_eV"]) + 2.0 * ME_C2_EV
        if denom > 0.0:
            samples.setdefault(e0, []).append((float(r["electron_eV"]) + ME_C2_EV) / denom)

    table_groups: Dict[float, List] = {}
    for r in read_csv(PAIR_CDF_TABLE):
        e0 = float(r["primary_energy_eV"])
        table_groups.setdefault(e0, []).append((float(r["cdf_u"]), float(r["electron_energy_fraction"])))

    pair = []
    worst_cdf_gap = 0.0
    for e0 in sorted(samples):
        xs = sorted(samples[e0])
        mean_x = sum(xs) / len(xs)
        # Compare the committed table's quantiles to a fresh empirical quantile.
        grp = table_groups.get(e0, [])
        gap = 0.0
        for u, x_table in grp:
            gap = max(gap, abs(x_table - quantile(xs, u)))
        worst_cdf_gap = max(worst_cdf_gap, gap)
        entry = {"MeV": e0 / 1.0e6, "n": len(xs), "mean_electron_fraction": mean_x,
                 "cdf_max_abs_gap_vs_samples": gap}
        pair.append(entry)
        if abs(mean_x - 0.5) > 0.02:
            issues.append(f"pair_asymmetry_{e0/1e6}MeV:{mean_x:.4f}")
    if worst_cdf_gap > 1.0e-6:
        issues.append(f"pair_cdf_table_not_faithful:{worst_cdf_gap:.3e}")
    report["pair"] = pair
    report["pair_cdf_max_abs_gap"] = worst_cdf_gap

    # emit the pair-share fixture (u-grid quantiles per energy) for the C++ smoke
    args.fixture.parent.mkdir(parents=True, exist_ok=True)
    with args.fixture.open("w", newline="", encoding="utf-8") as f:
        f.write("primary_energy_eV,cdf_u,electron_energy_fraction\n")
        for e0 in sorted(samples):
            xs = sorted(samples[e0])
            for k in range(65):
                u = k / 64.0
                f.write(f"{e0:.8e},{u:.8e},{quantile(xs, u):.8e}\n")

    payload = {
        "status": "passed" if not issues else "failed",
        "issue_count": len(issues),
        "issues": issues,
        "fixture": str(args.fixture),
        **report,
    }
    args.json.parent.mkdir(parents=True, exist_ok=True)
    args.json.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({"status": payload["status"], "issue_count": len(issues),
                      "pair_cdf_max_abs_gap": worst_cdf_gap,
                      "compton": compton, "photoelectric": photo}, indent=2, default=str))
    return 0 if not issues else 1


if __name__ == "__main__":
    raise SystemExit(main())
