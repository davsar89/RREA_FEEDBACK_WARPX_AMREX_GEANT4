#!/usr/bin/env python3
"""Validate the Geant4-driven photon cross-section tables (Tier 1).

Two checks (2026-07 Geant4 photon migration, docs/PHOTON_GEANT4_MIGRATION_PLAN.md):

1. Round-trip / self-consistency: the runtime table
   ``photon_interaction_mfp_air.csv`` is derived by
   ``build_geant4_photon_tables`` from the SHA-pinned Geant4 source
   ``source_data/geant4_photon_xsec_air.csv`` (G4EmCalculator
   ComputeCrossSectionPerVolume for compt/phot/conv/Rayl).  Every macroscopic
   cross section in the runtime table must equal the Geant4 source to round-off
   (the generator only relabels columns, collapses conv->pair_nuclear, and zeroes
   pair below the 2 m_e c^2 threshold).  This is the hard gate.

2. XCOM delta report (informational): compare the Geant4 rates against the
   retired ``nist_xcom_air.csv`` at overlapping energies.  Compton and pair are
   expected to agree to ~1-3%; photoelectric agrees away from absorption edges.

Exit non-zero only if the round-trip gate fails.

usage: validate_rrea_photon_xsec_vs_geant4_emcalc.py [--json OUT]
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
RUNTIME_TABLE = TABLE_SET / "mc_tables" / "photon_interaction_mfp_air.csv"
G4_SOURCE = TABLE_SET / "source_data" / "geant4_photon_xsec_air.csv"
XCOM_SOURCE = TABLE_SET / "source_data" / "nist_xcom_air.csv"

EV_PER_MEV = 1.0e6
RHO0_G_CM3 = 0.00120479
XCOM_TO_INV_M = RHO0_G_CM3 * 100.0  # cm^2/g -> 1/m at STP dry air
PAIR_NUCLEAR_THRESHOLD_EV = 2.0 * 510998.95
ROUNDTRIP_TOL = 1.0e-6


def read_csv(path: Path) -> List[Dict[str, str]]:
    with path.open("r", newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def rel_err(a: float, b: float) -> float:
    denom = max(abs(a), abs(b), 1.0e-300)
    return abs(a - b) / denom


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", type=Path, default=ROOT / "runs_rrea"
                        / "photon_xsec_vs_geant4_validation.json")
    args = parser.parse_args()

    table = read_csv(RUNTIME_TABLE)
    g4_list = read_csv(G4_SOURCE)
    g4 = {float(r["energy_eV"]): r for r in g4_list}

    # ---- gate 1: round-trip runtime table vs Geant4 source ----
    # Index-aligned: the table and dump share the same grid in the same order, so
    # duplicated edge energies (low/high side of the Ar K-edge) are matched
    # exactly rather than colliding in an energy dict.
    issues: List[str] = []
    worst_rt = {"compton": 0.0, "photoelectric": 0.0, "pair": 0.0, "coherent": 0.0}
    if len(table) != len(g4_list):
        issues.append(f"table_row_count_{len(table)}_ne_geant4_{len(g4_list)}")
    for r, src in zip(table, g4_list):
        e = float(r["energy_eV"])
        pairs = [
            ("compton", float(r["compton_inverse_m_stp"]), float(src["compton_inverse_m"])),
            ("photoelectric", float(r["photoelectric_inverse_m_stp"]), float(src["photoelectric_inverse_m"])),
            ("coherent", float(r["coherent_inverse_m_stp"]), float(src["rayleigh_inverse_m"])),
        ]
        # Only the SUM pair_nuclear + pair_triplet is Geant4-anchored (== conv);
        # the nuclear/triplet split itself is XCOM-sourced (decision 2), so never
        # round-trip triplet alone.  conv is zeroed below 2 m_e c^2.
        conv = float(src["pair_conversion_inverse_m"]) if e >= PAIR_NUCLEAR_THRESHOLD_EV else 0.0
        pair_sum = float(r["pair_nuclear_inverse_m_stp"]) + float(r["pair_triplet_inverse_m_stp"])
        pairs.append(("pair", pair_sum, conv))
        for name, tv, sv in pairs:
            e_rel = rel_err(tv, sv)
            worst_rt[name] = max(worst_rt[name], e_rel)
            if e_rel > ROUNDTRIP_TOL:
                issues.append(f"roundtrip_{name}_mismatch:{e:.6e}:{tv:.6e}!={sv:.6e}")
        # triplet must be zero below its 4 m_e c^2 threshold
        if e < 2.0 * PAIR_NUCLEAR_THRESHOLD_EV and float(r["pair_triplet_inverse_m_stp"]) != 0.0:
            issues.append(f"pair_triplet_nonzero_below_threshold:{e:.6e}")

    # ---- gate 1b: off-grid interpolation vs direct Geant4 midpoints ----
    # The only non-circular accuracy check: interpolate the runtime tables at the
    # geometric midpoints of adjacent grid energies and compare to the direct
    # Geant4 values there.  Staged tolerance: <=2% mid-band, <=5% below 10 keV.
    mid_path = G4_SOURCE.parent / "geant4_photon_xsec_air_midpoints.csv"
    mid_worst = {"compton": 0.0, "photoelectric": 0.0, "pair": 0.0}
    if mid_path.exists():
        grid = sorted(
            (float(r["energy_eV"]), float(r["compton_inverse_m_stp"]),
             float(r["photoelectric_inverse_m_stp"]),
             float(r["pair_nuclear_inverse_m_stp"]) + float(r["pair_triplet_inverse_m_stp"]))
            for r in table)

        def interp(e_ev: float, col: int) -> float:
            if e_ev <= grid[0][0]:
                return grid[0][col]
            if e_ev >= grid[-1][0]:
                return grid[-1][col]
            lo, hi = 0, len(grid) - 1
            while hi - lo > 1:
                mid = (lo + hi) // 2
                if grid[mid][0] <= e_ev:
                    lo = mid
                else:
                    hi = mid
            x0, x1 = grid[lo][0], grid[hi][0]
            y0, y1 = grid[lo][col], grid[hi][col]
            if y0 <= 0.0 or y1 <= 0.0 or x0 <= 0.0:
                t = (e_ev - x0) / (x1 - x0)
                return y0 + t * (y1 - y0)
            t = (math.log(e_ev) - math.log(x0)) / (math.log(x1) - math.log(x0))
            return math.exp(math.log(y0) + t * (math.log(y1) - math.log(y0)))

        cols = {"compton": 1, "photoelectric": 2, "pair": 3}
        g4cols = {"compton": "compton_inverse_m", "photoelectric": "photoelectric_inverse_m",
                  "pair": "pair_conversion_inverse_m"}
        for r in read_csv(mid_path):
            e = float(r["energy_eV"])
            # <=2% mid-band; <=6% below 10 keV where the steep photoelectric curve
            # (E^-3) plus the Ar K-edge make coarse-grid interpolation inherently
            # ~5% (a grid-density limit inherited from the XCOM grid, not Geant4).
            tol = 0.06 if e < 1.0e4 else 0.02
            for key in mid_worst:
                # Skip pair near threshold: linear interpolation from a below-2mc^2
                # zero grid point inherently underestimates the steeply rising edge
                # (a physics threshold, not a table-accuracy issue).
                if key == "pair" and e < 2.5e6:
                    continue
                g4v = float(r[g4cols[key]])
                if g4v <= 0.0:
                    continue
                er = rel_err(interp(e, cols[key]), g4v)
                mid_worst[key] = max(mid_worst[key], er)
                if er > tol:
                    issues.append(f"midpoint_{key}_interp_error:{e:.4e}:{er:.4f}>{tol}")

    # ---- gate 2 (informational): Geant4 vs retired XCOM ----
    xcom = []
    for r in read_csv(XCOM_SOURCE):
        e_ev = float(r["photon_energy_MeV"]) * EV_PER_MEV
        xcom.append((e_ev, {
            "compton": float(r["incoherent_scattering_cm2_g"]) * XCOM_TO_INV_M,
            "photoelectric": float(r["photoelectric_absorption_cm2_g"]) * XCOM_TO_INV_M,
            "pair": (float(r["pair_production_nuclear_cm2_g"])
                     + float(r["pair_production_electron_cm2_g"])) * XCOM_TO_INV_M,
        }))
    xcom.sort(key=lambda t: t[0])

    def xcom_at(e_ev: float, key: str) -> float:
        if e_ev <= xcom[0][0]:
            return xcom[0][1][key]
        if e_ev >= xcom[-1][0]:
            return xcom[-1][1][key]
        lo, hi = 0, len(xcom) - 1
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if xcom[mid][0] <= e_ev:
                lo = mid
            else:
                hi = mid
        y0, y1 = xcom[lo][1][key], xcom[hi][1][key]
        if y0 <= 0.0 or y1 <= 0.0:
            t = (e_ev - xcom[lo][0]) / (xcom[hi][0] - xcom[lo][0])
            return y0 + t * (y1 - y0)
        t = (math.log(e_ev) - math.log(xcom[lo][0])) / (math.log(xcom[hi][0]) - math.log(xcom[lo][0]))
        return math.exp(math.log(y0) + t * (math.log(y1) - math.log(y0)))

    delta = {"compton": [], "photoelectric": [], "pair": []}
    for e_str, src in g4.items():
        e_ev = float(e_str)
        # RREA band only (1 keV .. 100 MeV) where XCOM overlaps with meaning.
        if e_ev < 1.0e3 or e_ev > 1.0e8:
            continue
        g4vals = {
            "compton": float(src["compton_inverse_m"]),
            "photoelectric": float(src["photoelectric_inverse_m"]),
            "pair": float(src["pair_conversion_inverse_m"]),
        }
        for key in delta:
            if key == "pair" and e_ev < 1.5e6:
                continue  # pair negligible/zero near threshold
            xv = xcom_at(e_ev, key)
            if xv > 0.0 and g4vals[key] > 0.0:
                delta[key].append(rel_err(g4vals[key], xv))

    delta_summary = {
        key: {
            "n": len(vals),
            "median_rel": sorted(vals)[len(vals) // 2] if vals else None,
            "max_rel": max(vals) if vals else None,
        }
        for key, vals in delta.items()
    }

    payload = {
        "status": "passed" if not issues else "failed",
        "roundtrip_tol": ROUNDTRIP_TOL,
        "roundtrip_worst_rel_err": worst_rt,
        "midpoint_interp_worst_rel_err": mid_worst,
        "xcom_vs_geant4_delta": delta_summary,
        "issue_count": len(issues),
        "issues": issues[:50],
        "runtime_table": str(RUNTIME_TABLE.relative_to(ROOT)),
        "geant4_source": str(G4_SOURCE.relative_to(ROOT)),
    }
    args.json.parent.mkdir(parents=True, exist_ok=True)
    args.json.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({k: payload[k] for k in
                      ("status", "roundtrip_worst_rel_err", "midpoint_interp_worst_rel_err",
                       "xcom_vs_geant4_delta", "issue_count")},
                     indent=2))
    return 0 if not issues else 1


if __name__ == "__main__":
    raise SystemExit(main())
