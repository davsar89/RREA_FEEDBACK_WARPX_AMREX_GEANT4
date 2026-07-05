#!/usr/bin/env python3
"""Compare RREA v4 scattering tables against a G4EmCalculator reference dump.

Consumes the CSV written by tools/geant4_reference_dump (GEANT4 10.7.4,
G4EmStandardPhysics_option4, G4_AIR) and the checked-in v4 mc_tables. Stages:

  E1  ANCHOR GATE: e- unrestricted collisional dE/dx vs the ESTAR-anchored
      table (both are ICRU 37 physics; <=1.5% or the harness/material/units
      are wrong -- nothing else is trusted).
  E2  e- restricted dE/dx (100 keV delta cut) vs collision_loss_restricted
      (<=3%).
  E3  Sigma_eIoni(e-) vs 1/lambda_hard_Moller for K >= 250 keV (<=3%).
  E4  Sigma_eIoni(e+) vs 1/lambda_hard_Bhabha: EXPECTED MISMATCH (table is
      leading-1/T^2 with T_max=K/2). Harness consistency is REQUIRED: the G4
      value must match the B1 full-DCS prediction (<=2%) where available.
  E5  e+ unrestricted and restricted dE/dx vs the positron drag tables:
      measured; >5% over 10 keV-100 MeV triggers the Phase-D table swap.
  E6  Sigma_eBrem(e-, gamma cut = 0.05 E) vs 1/lambda_brems (<=3%). NOTE:
      B1 stage S4b measured a ~5% discretization bias in the checked-in MFP
      table near 1 MeV, so this stage is EXPECTED TO FAIL until the Phase-D
      generator fix regenerates the brems tables.
  E7  Sigma_eBrem(e+) vs the (shared) electron brems table: measured only --
      quantifies the unmodeled positron brems suppression.
  E8  Sigma_annihil(e+) vs 1/lambda_annihilation (<=2%, both Heitler).
  E9  BREMS SHAPE: the tabulated positron (required) and electron (measured)
      brems photon-fraction CDF vs the Geant4 g4_brems_spectrum_*.csv histograms.
      Each above-cutoff emission is PIT'd through the sampling CDF at its own
      pre-step parent energy and the u-distribution chi2-tested against uniform
      (per-energy chi2/dof, gate <=3).  Needs the spectrum dumps (run
      tools/geant4_reference_dump/run_brems_spectrum_dump.ps1); --brems-dump-dir.

Usage:
  python scripts/validate_rrea_scattering_vs_geant4_emcalc.py \
      [--dump tmp/scattering_validation/ref_emcalc_air.csv] \
      [--table-set rrea_transport_tables] \
      [--bhabha-ref tmp/scattering_validation/bhabha_full_dcs_vs_table.csv]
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
from typing import Dict, List, Sequence, Tuple

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
CUT_EV = 1.0e5


def read_csv_rows(path: Path) -> List[Dict[str, str]]:
    with path.open("r", newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def rel_err(a: float, b: float) -> float:
    scale = max(abs(a), abs(b), 1e-300)
    return abs(a - b) / scale


def loglog_interp(x: float, xs: Sequence[float], ys: Sequence[float]) -> float:
    if x <= xs[0]:
        return ys[0]
    if x >= xs[-1]:
        return ys[-1]
    lo, hi = 0, len(xs) - 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if xs[mid] <= x:
            lo = mid
        else:
            hi = mid
    x0, x1, y0, y1 = xs[lo], xs[hi], ys[lo], ys[hi]
    if y0 <= 0.0 or y1 <= 0.0:
        return y0 + (y1 - y0) * (x - x0) / (x1 - x0)
    t = (math.log(x) - math.log(x0)) / (math.log(x1) - math.log(x0))
    return math.exp(math.log(y0) + t * (math.log(y1) - math.log(y0)))


def table_xy(rows: List[Dict[str, str]], xcol: str, ycol: str,
             y_min_valid: float = -1e300, y_max_valid: float = 1e300) -> Tuple[List[float], List[float]]:
    xs, ys = [], []
    for r in rows:
        x, y = float(r[xcol]), float(r[ycol])
        if y_min_valid < y < y_max_valid:
            xs.append(x)
            ys.append(y)
    order = sorted(range(len(xs)), key=lambda i: xs[i])
    return [xs[i] for i in order], [ys[i] for i in order]


def load_brems_cdf_table(path: Path) -> Tuple[np.ndarray, List[Tuple[np.ndarray, np.ndarray]]]:
    """Load a *_brems_photon_energy_cdf_air.csv into per-primary-energy CDF curves.

    Returns (energies_eV sorted, curves) where curves[j] = (photon_fraction asc,
    cdf_u asc) -- the runtime's sampling map at energy node j (draw u, read kappa).
    """
    groups: Dict[float, List[Tuple[float, float]]] = {}
    for r in read_csv_rows(path):
        e = float(r["primary_energy_eV"])
        groups.setdefault(e, []).append((float(r["photon_fraction"]), float(r["cdf_u"])))
    energies = np.array(sorted(groups))
    curves = []
    for e in energies:
        pts = sorted(groups[e])
        curves.append((np.array([p[0] for p in pts]), np.array([p[1] for p in pts])))
    return energies, curves


def brems_pit_u(energies: np.ndarray, curves: List[Tuple[np.ndarray, np.ndarray]],
                parent: np.ndarray, kappa: np.ndarray) -> np.ndarray:
    """Probability-integral transform u = F_table(kappa | parent_energy).

    For each emission the tabulated CDF is evaluated at the emission's OWN pre-step
    parent energy (log-E blend of the two bracketing nodes), so the ionisation
    degradation between emissions is handled exactly -- no fixed-energy assumption.
    Under a faithful table u is Uniform[0,1] whatever the parent-energy weighting.
    """
    logE = np.log(energies)
    lp = np.log(parent)
    lo = np.clip(np.searchsorted(energies, parent) - 1, 0, len(energies) - 2)
    w = np.clip((lp - logE[lo]) / (logE[lo + 1] - logE[lo]), 0.0, 1.0)
    u = np.empty(kappa.shape)
    for j in np.unique(lo):
        m = lo == j
        kap0, u0 = curves[j]
        kap1, u1 = curves[j + 1]
        ulo = np.interp(kappa[m], kap0, u0, left=0.0, right=1.0)
        uhi = np.interp(kappa[m], kap1, u1, left=0.0, right=1.0)
        u[m] = (1.0 - w[m]) * ulo + w[m] * uhi
    return u


def stage_e9_brems_shape(report: "Report", species: str, table_path: Path,
                         dump_dir: Path, required: bool, n_bins: int = 20,
                         min_keep: int = 400) -> None:
    """E9: sampled brems photon-fraction CDF vs the Geant4 spectrum-dump histogram.

    Per dump energy, PIT every above-cutoff emission (kappa = k/E_parent >= the
    table's kappa cutoff) through the tabulated CDF; the resulting u is Uniform[0,1]
    under a faithful table.  The GATE is chi2/dof of the RESOLVED interior shape
    (u in [edge, 1-edge]); the two extreme CDF ends -- kappa at the cutoff and at
    the tip (the F4 model-imposed ramp) -- are the least reliable on both sides, so
    they are DISCLOSED as endpoint occupancy (frac/edge, 1.0 == matches G4) instead
    of gated, mirroring the gs_vs_geant4_slab outer-2% quantile-bin trim.  This is
    the end-to-end check that the runtime's sampled positron/electron brems spectrum
    reproduces G4EmStandardPhysics_option4 (eBrem = G4SeltzerBergerModel).
    """
    if not table_path.exists():
        report.record(f"E9_{species}_brems_cdf_vs_dump", False, required,
                      {"note": f"table missing: {table_path.name}"})
        return
    energies, curves = load_brems_cdf_table(table_path)
    kappa_cut = float(min(c[0][0] for c in curves))  # table photon-fraction floor (0.05)
    files = sorted(glob.glob(str(dump_dir / f"g4_brems_spectrum_{species}_*.csv")))
    per_energy: Dict[str, float] = {}
    endpoint: Dict[str, list] = {}
    worst, worst_e = 0.0, 0.0
    skipped: List[str] = []
    for fp in files:
        m = re.search(r"g4_brems_spectrum_%s_([0-9p]+)MeV" % species, Path(fp).name)
        if not m:
            continue
        e0_mev = float(m.group(1).replace("p", "."))
        rows = read_csv_rows(Path(fp))
        parent = np.array([float(r["parent_energy_eV"]) for r in rows])
        photon = np.array([float(r["photon_energy_eV"]) for r in rows])
        if parent.size == 0:
            continue
        kap = photon / parent
        keep = ((parent >= energies[0]) & (parent <= energies[-1]) &
                (kap >= kappa_cut) & (kap < 1.0))
        n_keep = int(keep.sum())
        if n_keep < min_keep:
            skipped.append(f"{e0_mev:g}MeV(n={n_keep})")
            continue
        u = brems_pit_u(energies, curves, parent[keep], kap[keep])
        edge = 0.025
        interior = (u > edge) & (u < 1.0 - edge)
        n_in = int(interior.sum())
        if n_in < min_keep:
            skipped.append(f"{e0_mev:g}MeV(n_in={n_in})")
            continue
        counts, _ = np.histogram(u[interior], bins=n_bins, range=(edge, 1.0 - edge))
        exp = n_in / n_bins
        chi2_dof = float(np.sum((counts - exp) ** 2 / exp) / (n_bins - 1))
        per_energy[f"{e0_mev:g}MeV"] = round(chi2_dof, 2)
        # endpoint occupancy (frac in the outer edge / edge): 1.0 == the table's
        # cutoff/tip mass matches Geant4; a low tip value flags the F4 tip ramp.
        endpoint[f"{e0_mev:g}MeV"] = [round(float(np.mean(u <= edge)) / edge, 2),
                                      round(float(np.mean(u >= 1.0 - edge)) / edge, 2)]
        if chi2_dof > worst:
            worst, worst_e = chi2_dof, e0_mev
    detail = {"worst_interior_chi2_per_dof": f"{worst:.2f}", "worst_at_MeV": f"{worst_e:g}",
              "n_energies": len(per_energy), "kappa_cutoff": kappa_cut,
              "per_energy_chi2_per_dof": json.dumps(per_energy),
              "endpoint_occupancy_cut_tip": json.dumps(endpoint)}
    if skipped:
        detail["skipped_low_stat"] = ", ".join(skipped)
    if not per_energy:
        # No spectrum dumps present (they live under tmp/, not committed): report a
        # graceful skip rather than failing the required gate in a bare checkout.
        report.record(f"E9_{species}_brems_cdf_vs_dump", False, False,
                      {"status_note": f"skipped: no usable g4_brems_spectrum_{species}_*.csv "
                       f"in {dump_dir} (run tools/geant4_reference_dump/run_brems_spectrum_dump.ps1)",
                       **({"skipped_low_stat": detail["skipped_low_stat"]} if skipped else {})})
        return
    report.record(f"E9_{species}_brems_cdf_vs_dump", worst <= 3.0 and len(per_energy) > 3,
                  required, detail)


class Report:
    def __init__(self) -> None:
        self.stages: Dict[str, Dict[str, object]] = {}
        self.failed_required: List[str] = []

    def record(self, stage: str, ok: bool, required: bool, detail: Dict[str, object]) -> None:
        status = "PASS" if ok else ("FAIL" if required else "MEASURED")
        self.stages[stage] = {"status": status, **detail}
        print(f"[{status}] {stage}: " + ", ".join(f"{k}={v}" for k, v in detail.items()))
        if required and not ok:
            self.failed_required.append(stage)


def compare(report: Report, stage: str, required: bool, tol: float,
            pairs: List[Tuple[float, float, float]], note: str = "") -> float:
    """pairs: (energy_MeV, reference_value, table_value). Returns max rel err."""
    worst, worst_e = 0.0, 0.0
    for e_mev, ref, tab in pairs:
        err = rel_err(ref, tab)
        if err > worst:
            worst, worst_e = err, e_mev
    detail = {"points": len(pairs), "max_rel_err": f"{worst:.4f}", "worst_at_MeV": f"{worst_e:g}",
              "tolerance": tol}
    if note:
        detail["note"] = note
    report.record(stage, worst <= tol and len(pairs) > 10, required, detail)
    return worst


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dump", default=str(REPO_ROOT / "tmp" / "scattering_validation" / "ref_emcalc_air.csv"))
    ap.add_argument("--table-set", default=str(REPO_ROOT / "rrea_transport_tables"))
    ap.add_argument("--bhabha-ref", default=str(REPO_ROOT / "tmp" / "scattering_validation" / "bhabha_full_dcs_vs_table.csv"))
    ap.add_argument("--brems-dump-dir", default=str(REPO_ROOT / "tmp" / "scattering_validation"),
                    help="dir with g4_brems_spectrum_{electron,positron}_*.csv (stage E9)")
    ap.add_argument("--report", default=None)
    args = ap.parse_args()

    dump_path = Path(args.dump)
    if not dump_path.exists():
        print(f"ERROR: dump CSV not found: {dump_path} (build/run tools/geant4_reference_dump first)")
        return 2
    dump = read_csv_rows(dump_path)
    mc = Path(args.table_set) / "mc_tables"

    drag = read_csv_rows(mc / "electron_total_effective_drag_air.csv")
    e_unres = table_xy(drag, "energy_eV", "collision_loss_unrestricted_eV_per_m_stp")
    e_res = table_xy(drag, "energy_eV", "collision_loss_restricted_eV_per_m_stp")
    moller = table_xy(read_csv_rows(mc / "electron_hard_moller_mfp_air.csv"),
                      "energy_eV", "hard_moller_mfp_m", y_max_valid=1e98)
    brems = table_xy(read_csv_rows(mc / "bremsstrahlung_mfp_air.csv"),
                     "primary_energy_eV", "brems_inverse_m_stp", y_min_valid=0.0)
    pos_drag = read_csv_rows(mc / "positron_effective_drag_air.csv")
    p_unres = table_xy(pos_drag, "energy_eV", "positron_collision_loss_unrestricted_eV_per_m_stp")
    p_res = table_xy(pos_drag, "energy_eV", "positron_collision_loss_restricted_eV_per_m_stp")
    bhabha = table_xy(read_csv_rows(mc / "positron_hard_bhabha_mfp_air.csv"),
                      "energy_eV", "bhabha_hard_inverse_m_stp", y_min_valid=0.0)
    annih = table_xy(read_csv_rows(mc / "positron_annihilation_mfp_air.csv"),
                     "kinetic_energy_eV", "annihilation_inverse_m_stp", y_min_valid=0.0)

    bhabha_full = None
    bhabha_ref_path = Path(args.bhabha_ref)
    if bhabha_ref_path.exists():
        rows = read_csv_rows(bhabha_ref_path)
        bhabha_full = table_xy(rows, "energy_eV", "full_inverse_m", y_min_valid=0.0)

    report = Report()

    def in_range(e_ev: float, xs: Sequence[float]) -> bool:
        return xs[0] * 1.0001 <= e_ev <= xs[-1] * 0.9999

    e1, e2, e3, e4c, e6, e8 = [], [], [], [], [], []
    e5u, e5r, e4m, e7, e1b = [], [], [], [], []
    for r in dump:
        e_mev = float(r["energy_MeV"])
        e_ev = e_mev * 1.0e6
        if in_range(e_ev, e_unres[0]):
            # Anchor gate only where G4 uses the MollerBhabha (Berger-Seltzer)
            # model (>= 100 keV); below that G4EmStandardPhysics_option4 uses
            # the Livermore ionisation model, which differs from ESTAR by up
            # to ~1.6% -- reported separately, not a harness defect.
            if e_ev >= 1.0e5:
                e1.append((e_mev, float(r["el_dedx_ioni_unrestricted_eV_per_m"]),
                           loglog_interp(e_ev, *e_unres)))
            else:
                e1b.append((e_mev, float(r["el_dedx_ioni_unrestricted_eV_per_m"]),
                            loglog_interp(e_ev, *e_unres)))
            e2.append((e_mev, float(r["el_dedx_ioni_restricted_eV_per_m"]),
                       loglog_interp(e_ev, *e_res)))
        if e_ev >= 2.5e5 and in_range(e_ev, moller[0]):
            e3.append((e_mev, float(r["el_sigma_eioni_inverse_m"]),
                       1.0 / loglog_interp(e_ev, *moller)))
        if e_ev >= 2.5e5 and in_range(e_ev, bhabha[0]):
            tab = loglog_interp(e_ev, *bhabha)
            g4 = float(r["po_sigma_eioni_inverse_m"])
            if tab > 0.0 and g4 > 0.0:
                e4m.append((e_mev, g4 / tab))
            if bhabha_full is not None and g4 > 0.0:
                full = loglog_interp(e_ev, *bhabha_full)
                if full > 0.0:
                    e4c.append((e_mev, g4, full))
        if in_range(e_ev, p_unres[0]) and e_ev <= 1.0e8:
            e5u.append((e_mev, float(r["po_dedx_ioni_unrestricted_eV_per_m"]),
                        loglog_interp(e_ev, *p_unres)))
            e5r.append((e_mev, float(r["po_dedx_ioni_restricted_eV_per_m"]),
                        loglog_interp(e_ev, *p_res)))
        if in_range(e_ev, brems[0]):
            g4b = float(r["el_sigma_ebrem_inverse_m"])
            if g4b > 0.0:
                e6.append((e_mev, g4b, loglog_interp(e_ev, *brems)))
            g4pb = float(r["po_sigma_ebrem_inverse_m"])
            if g4pb > 0.0:
                e7.append((e_mev, g4pb / loglog_interp(e_ev, *brems)))
        if in_range(e_ev, annih[0]):
            g4a = float(r["po_sigma_annihil_inverse_m"])
            if g4a > 0.0:
                e8.append((e_mev, g4a, loglog_interp(e_ev, *annih)))

    worst_e1 = compare(report, "E1_anchor_el_dedx_unrestricted", True, 0.015, e1,
                       note="E >= 100 keV (MollerBhabha model region)")
    if worst_e1 > 0.015:
        print("E1 anchor gate failed -- material/physics-list/unit mismatch; aborting.")
        return 1
    if len(e1b) > 3:
        compare(report, "E1b_el_dedx_below_100keV_livermore", False, 0.03, e1b,
                note="G4 Livermore vs ESTAR model difference; informational")
    compare(report, "E2_el_dedx_restricted", True, 0.03, e2)
    compare(report, "E3_moller_rate", True, 0.03, e3)
    if e4c:
        compare(report, "E4_bhabha_harness_consistency_G4_vs_fullDCS", True, 0.02, e4c,
                note="G4 MollerBhabha vs B1 full-DCS quadrature; both true Bhabha")
    else:
        report.record("E4_bhabha_harness_consistency_G4_vs_fullDCS", False, False,
                      {"note": "B1 ratio CSV missing; run validate_rrea_scattering_vs_geant4_data.py first"})
    if e4m:
        lo = min(e4m, key=lambda t: t[0])
        mid = min(e4m, key=lambda t: abs(t[0] - 1.0))
        hi = max(e4m, key=lambda t: t[0])
        report.record("E4_bhabha_table_mismatch", True, False, {
            "ratio_G4_over_table_examples": json.dumps({
                f"{lo[0]:g}MeV": f"{lo[1]:.3f}", f"{mid[0]:g}MeV": f"{mid[1]:.3f}",
                f"{hi[0]:g}MeV": f"{hi[1]:.3f}"}),
            "note": "expected mismatch; fixed by Phase-D full-DCS Bhabha tables"})
    worst_u = compare(report, "E5_positron_dedx_unrestricted", False, 0.05, e5u,
                      note=">5% over 10 keV-100 MeV triggers Phase-D positron dE/dx swap")
    compare(report, "E5_positron_dedx_restricted", False, 0.05, e5r)
    compare(report, "E6_brems_rate", True, 0.03, e6,
            note="expected FAIL pre-Phase-D: B1 S4b measured ~5% table discretization bias near 1 MeV")
    if e7:
        by_e = {f"{e:g}MeV": f"{ratio:.3f}" for e, ratio in e7 if any(abs(e - k) / k < 0.03 for k in (0.1, 1.0, 10.0, 100.0))}
        report.record("E7_positron_brems_suppression", True, False, {
            "ratio_G4pos_over_eltable": json.dumps(by_e),
            "note": "measured only; fix if >5% at >=1 MeV"})
    compare(report, "E8_annihilation_rate", True, 0.02, e8)

    # E9: end-to-end brems photon-fraction shape -- the tabulated sampling CDF vs
    # the Geant4 spectrum-dump histogram (PIT chi2/dof, gate <=3).  Positron is the
    # deliverable of the positron-brems upgrade (required); the electron side is a
    # dump-vs-repo-SB consistency cross-check (measured).
    brems_dump_dir = Path(args.brems_dump_dir)
    stage_e9_brems_shape(report, "positron", mc / "positron_brems_photon_energy_cdf_air.csv",
                         brems_dump_dir, required=True)
    stage_e9_brems_shape(report, "electron", mc / "brems_photon_energy_cdf_air.csv",
                         brems_dump_dir, required=False)

    payload = {"stages": report.stages,
               "positron_dedx_swap_recommended": bool(worst_u > 0.05)}
    report_path = Path(args.report) if args.report else dump_path.parent / "scattering_vs_geant4_emcalc_report.json"
    report_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"report: {report_path}")
    if report.failed_required:
        print("OVERALL: FAIL (" + ", ".join(report.failed_required) + ")")
        return 1
    print("OVERALL: PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
