#!/usr/bin/env python3
"""Validate the RREA elastic multiple-scattering model (Highland, no log term)
against reference formulas and GEANT4 Goudsmit-Saunderson slab benchmarks.

ROLE (2026-07): this validator is an AUDIT ANCHOR for the RETIRED schema-4
analytic Highland/Lynch-Dahl elastic chain ONLY.  Schema 5 replaced that chain
with the Goudsmit-Saunderson screened-Rutherford inverse-CDF tables; those are
validated by scripts/validate_rrea_gs_vs_geant4_slab.py (moment identity,
relative-mean gate, and the Geant4 GS slab comparison).  In particular the "3.1%
core-width" figure that Part 2 here produces is a property of the analytic
Highland theta0 vs the G4 slab, NOT of the schema-5 GS sampler or tables -- do
NOT cite this script as GS-table validation.

Part 1 (always): analytic comparison for e- in STP dry air.
  - repo model (ACTUAL schema-4 runtime chain, RreaInteractionTables.cpp
    ~132-141): x = ds_eff/lambda1 with lambda1 = (beta p c/13.6 MeV)^2 * X0;
    theta_rms = sqrt(x) * max(0.25, 1 + 0.038 ln x). This IS Highland's
    projected sigma but with the Lynch-Dahl log term evaluated at x/lambda1
    instead of x/(X0 beta^2) -- the Phase-A audit finding F10.
  - PDG Highland-Lynch-Dahl: (13.6/beta p c) sqrt(ds/X0) *
    [1 + 0.038 ln(ds/(X0 beta^2))]  (the post-Phase-D expectation)
  - Moliere Gaussian-core estimate: chi_c * sqrt((B - 1.2)/2) (projected),
    informational column (convention-sensitive).
  PASS: repo within 15% of the PDG form for E in [1, 100] MeV at RREA-relevant
  steps. EXPECTED FAIL pre-Phase-D (wrong log argument, ratio up to ~1.3 at
  1 MeV); flips to PASS when the log argument is fixed.

Part 2 (if slab CSVs exist): compare against g4_msc_slab.exe output
(tools/geant4_reference_dump; option4 physics = Goudsmit-Saunderson msc,
secondaries suppressed). For each CSV:
  - Gaussian-core width from the central quantiles of the projected angle
    (sigma_core = IQR/1.349, iterated once on |theta| < 2.5 sigma),
  - compared against the repo theta0 evaluated at the mean of entry/exit
    energy. PASS: ratio within 20%.
  - tail fraction beyond 3*sigma_core (G4-real vs Gaussian 0.27%): the
    missing-tail measurement for the review doc (report only).

Usage:
  python scripts/validate_rrea_elastic_highland_vs_references.py \
      [--steps-m 0.05 0.2 1 5] [--slab-glob tmp/scattering_validation/msc_slab_*.csv]
"""

from __future__ import annotations

import argparse
import csv
import glob
import json
import math
import re
import sys
from pathlib import Path
from typing import Dict, List, Tuple

REPO_ROOT = Path(__file__).resolve().parents[1]

ME_C2_MEV = 0.51099895069
X0_G_CM2 = 36.62
RHO0_G_CM3 = 0.00120479
X0_M = X0_G_CM2 / RHO0_G_CM3 / 100.0  # 303.9 m
ALPHA_FS = 1.0 / 137.035999
DRY_AIR = {  # Z: (weight fraction, A)
    6: (0.000124, 12.011),
    7: (0.755267, 14.0067),
    8: (0.231781, 15.999),
    18: (0.012827, 39.948),
}


def beta_pc_mev(kinetic_mev: float) -> Tuple[float, float]:
    gamma = 1.0 + kinetic_mev / ME_C2_MEV
    beta = math.sqrt(max(1.0 - 1.0 / (gamma * gamma), 1e-30))
    pc = math.sqrt(kinetic_mev * (kinetic_mev + 2.0 * ME_C2_MEV))
    return beta, pc


def theta0_repo(kinetic_mev: float, ds_m: float) -> float:
    """Actual schema-4 runtime theta_rms (post highland_log_argument_fix).

    theta = sqrt(x) * max(0.25, 1 + 0.038 ln(x * (pc/13.6)^2)), x = ds/lambda1,
    capped at 1 rad. The log argument x*(pc/13.6)^2 == ds_eff/(X0 beta^2), so
    this is exactly the PDG Highland-Lynch-Dahl form within the cap/floor.
    (Pre-fix the log argument was x/lambda1 itself -- 25-40 percent too wide
    at 0.3-1 MeV.)
    """
    beta, pc = beta_pc_mev(kinetic_mev)
    lambda1 = (beta * pc / 13.6) ** 2 * X0_M
    x = ds_m / lambda1
    log_arg = x * (pc / 13.6) ** 2
    return min(1.0, math.sqrt(x) * max(0.25, 1.0 + 0.038 * math.log(log_arg)))


def theta0_pdg(kinetic_mev: float, ds_m: float) -> float:
    beta, pc = beta_pc_mev(kinetic_mev)
    x_over_x0 = ds_m / X0_M
    log_term = 1.0 + 0.038 * math.log(x_over_x0 / (beta * beta))
    return (13.6 / (beta * pc)) * math.sqrt(x_over_x0) * max(log_term, 0.1)


def moliere_core_projected(kinetic_mev: float, ds_m: float) -> float:
    """Moliere Gaussian-core projected width chi_c*sqrt((B-1.2)/2) (informational)."""
    beta, pc = beta_pc_mev(kinetic_mev)
    x_g_cm2 = ds_m * 100.0 * RHO0_G_CM3
    chic2 = 0.0
    inv_chia2_weighted = 0.0
    chia2_terms: List[Tuple[float, float]] = []
    for z, (w, a) in DRY_AIR.items():
        chic2 += 0.157 * (z * (z + 1.0) / a) * w * x_g_cm2 / (pc * pc * beta * beta)
        chi0 = (z ** (1.0 / 3.0)) * ALPHA_FS * ME_C2_MEV / (0.885 * pc)
        chia2 = chi0 * chi0 * (1.13 + 3.76 * (ALPHA_FS * z / beta) ** 2)
        chia2_terms.append((z * (z + 1.0) * w / a, chia2))
    # effective screening angle: ln(chi_a^2) weighted by Z(Z+1)w/A
    wsum = sum(t[0] for t in chia2_terms)
    ln_chia2_eff = sum(t[0] * math.log(t[1]) for t in chia2_terms) / wsum
    omega0 = chic2 / (1.167 * math.exp(ln_chia2_eff))
    if omega0 <= math.e:
        return float("nan")
    b = math.log(omega0)
    big_b = b + math.log(max(b, 1.2))
    for _ in range(40):
        big_b = b + math.log(big_b)
    if big_b <= 1.2:
        return float("nan")
    return math.sqrt(chic2 * (big_b - 1.2) / 2.0)


def robust_core_sigma(values: List[float]) -> float:
    vs = sorted(values)
    n = len(vs)
    q1, q3 = vs[n // 4], vs[(3 * n) // 4]
    sigma = (q3 - q1) / 1.349
    if sigma <= 0.0:
        return 0.0
    core = [v for v in vs if abs(v) < 2.5 * sigma]
    if len(core) < 100:
        return sigma
    mean = sum(core) / len(core)
    var = sum((v - mean) ** 2 for v in core) / (len(core) - 1)
    # Renormalize a truncated-at-2.5-sigma Gaussian sample variance (factor
    # for |x|<2.5 sigma: variance ratio = 1 - 2*2.5*phi(2.5)/(2*Phi(2.5)-1)).
    z = 2.5
    phi = math.exp(-0.5 * z * z) / math.sqrt(2.0 * math.pi)
    big_phi = 0.5 * (1.0 + math.erf(z / math.sqrt(2.0))) * 2.0 - 1.0
    trunc_factor = 1.0 - 2.0 * z * phi / big_phi
    return math.sqrt(var / trunc_factor)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--steps-m", nargs="+", type=float, default=[0.05, 0.2, 1.0, 5.0],
                    help="STP-equivalent step lengths (rho_hat*ds) to evaluate")
    ap.add_argument("--slab-glob", default=str(REPO_ROOT / "tmp" / "scattering_validation" / "msc_slab_*.csv"))
    ap.add_argument("--report", default=str(REPO_ROOT / "tmp" / "scattering_validation" / "elastic_highland_report.json"))
    args = ap.parse_args()

    failed = False
    analytic_rows: List[Dict[str, float]] = []
    print("== Part 1: analytic theta0 comparison (e- in STP dry air) ==")
    print(f"{'E_MeV':>8} {'ds_m':>7} {'repo':>10} {'PDG_log':>10} {'repo/PDG':>9} {'Moliere':>10} {'repo/Mol':>9}")
    worst_pdg = 0.0
    for e_mev in (0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0):
        for ds in args.steps_m:
            t_repo = theta0_repo(e_mev, ds)
            t_pdg = theta0_pdg(e_mev, ds)
            t_mol = moliere_core_projected(e_mev, ds)
            r_pdg = t_repo / t_pdg
            r_mol = t_repo / t_mol if t_mol == t_mol and t_mol > 0 else float("nan")
            analytic_rows.append({"E_MeV": e_mev, "ds_m": ds, "theta0_repo": t_repo,
                                  "theta0_pdg": t_pdg, "repo_over_pdg": r_pdg,
                                  "theta0_moliere_core": t_mol, "repo_over_moliere": r_mol})
            print(f"{e_mev:8.1f} {ds:7.2f} {t_repo:10.5f} {t_pdg:10.5f} {r_pdg:9.3f} "
                  f"{t_mol:10.5f} {r_mol:9.3f}")
            if 1.0 <= e_mev <= 100.0:
                worst_pdg = max(worst_pdg, abs(r_pdg - 1.0))
    ok1 = worst_pdg <= 0.15
    print(f"[{'PASS' if ok1 else 'FAIL'}] repo vs PDG Highland-log, E in [1,100] MeV: "
          f"max |ratio-1| = {worst_pdg:.3f} (tolerance 0.15)")
    failed |= not ok1

    slab_results: List[Dict[str, object]] = []
    slab_files = sorted(glob.glob(args.slab_glob))
    if slab_files:
        print("\n== Part 2: GEANT4 Goudsmit-Saunderson slab benchmarks ==")
        print(f"{'file':>34} {'E0_MeV':>7} {'t_m':>5} {'N':>7} {'sigmaG4':>9} {'repo':>9} "
              f"{'G4/repo':>8} {'tail>3s%':>9} {'gauss%':>7}")
        worst_slab = 0.0
        for path in slab_files:
            m = re.search(r"E([0-9.]+)MeV_t([0-9.]+)m", path)
            if not m:
                continue
            e0_mev, t_m = float(m.group(1)), float(m.group(2))
            thetas: List[float] = []
            exit_k: List[float] = []
            with open(path, newline="", encoding="utf-8") as f:
                for row in csv.DictReader(f):
                    thetas.append(float(row["theta_x_rad"]))
                    thetas.append(float(row["theta_y_rad"]))
                    exit_k.append(float(row["exit_kinetic_MeV"]))
            if len(exit_k) < 1000:
                print(f"{Path(path).name:>34}  -- too few crossings ({len(exit_k)}), skipped")
                continue
            sigma_g4 = robust_core_sigma(thetas)
            e_mean = 0.5 * (e0_mev + sum(exit_k) / len(exit_k))
            t_repo = theta0_repo(e_mean, t_m)
            ratio = sigma_g4 / t_repo
            n_tail = sum(1 for t in thetas if abs(t) > 3.0 * sigma_g4)
            tail_pct = 100.0 * n_tail / len(thetas)
            gauss_pct = 0.27
            slab_results.append({"file": Path(path).name, "E0_MeV": e0_mev, "slab_m": t_m,
                                 "events": len(exit_k), "sigma_g4_proj": sigma_g4,
                                 "theta0_repo": t_repo, "g4_over_repo": ratio,
                                 "tail_gt3sigma_pct": tail_pct})
            print(f"{Path(path).name:>34} {e0_mev:7.1f} {t_m:5.1f} {len(exit_k):7d} "
                  f"{sigma_g4:9.5f} {t_repo:9.5f} {ratio:8.3f} {tail_pct:9.3f} {gauss_pct:7.2f}")
            if e0_mev >= 1.0:
                worst_slab = max(worst_slab, abs(ratio - 1.0))
        ok2 = worst_slab <= 0.20 and bool(slab_results)
        print(f"[{'PASS' if ok2 else 'FAIL'}] Gaussian-core width vs G4-GS, E >= 1 MeV: "
              f"max |ratio-1| = {worst_slab:.3f} (tolerance 0.20)")
        failed |= not ok2
    else:
        print("\n(no slab CSVs found -- run g4_msc_slab.exe for Part 2)")

    Path(args.report).parent.mkdir(parents=True, exist_ok=True)
    Path(args.report).write_text(json.dumps({
        "analytic": analytic_rows, "slab": slab_results}, indent=2) + "\n", encoding="utf-8")
    print(f"report: {args.report}")
    print("OVERALL: " + ("FAIL" if failed else "PASS"))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
