#!/usr/bin/env python3
"""In-run discrete-channel event-rate cross-check (2026-07 scattering review, stage C).

Drives a short constant-field WarpX run (via run_rrea_constant_field_density_check.py)
with mono-energetic 10 MeV seeds and compares the per-channel event rates
recorded in rrea_reduced.csv against the interaction-table mean free paths:

  observed hard-Moller event weight   vs   integral N_kin(t) beta c dt / lambda_Moller(E0_seed, rho)
  observed brems photon weight        vs   the same with lambda_brems
  observed hard-Moller event weight   vs   accumulated expected event weight
                                           (Bernoulli-machinery consistency)

This validates the RUNTIME wiring (density scaling, bounded_probability,
subcycling) at the ~8% level; the tables themselves are validated externally
at the 2-3% level by the B1/B2 harness stages. Tolerance per channel:
max(4/sqrt(N_events), 0.08) plus a small allowance for secondary
contamination (kinetic secondaries carry ~<10% of the path at these settings).

Usage:
  python scripts/validate_rrea_channel_rates_in_run.py \
      [--warpx-exe tmp/build_warpx_rrea/bin/warpx.rz.NOMPI.OMP.DP.PDP.EB.exe] \
      [--reuse]   # skip the run if the CSV already exists
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
ME_C2_EV = 510_998.95069
C_M_S = 299_792_458.0

E0_KV_PER_M = 100.0
DENSITY_RATIO = 0.25
SEED_ENERGY_EV = 1.0e7
MACRO_COUNT = 30000
MAX_STEP = 15


def loglog_interp(x, xs, ys):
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
    t = (math.log(x) - math.log(xs[lo])) / (math.log(xs[hi]) - math.log(xs[lo]))
    return math.exp(math.log(ys[lo]) + t * (math.log(ys[hi]) - math.log(ys[lo])))


def load_table(path: Path, xcol: str, ycol: str, y_max_valid: float = 1e98):
    xs, ys = [], []
    with path.open(newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            x, y = float(row[xcol]), float(row[ycol])
            if 0.0 < y < y_max_valid:
                xs.append(x)
                ys.append(y)
    return xs, ys


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--warpx-exe", default=str(REPO_ROOT / "tmp" / "build_warpx_rrea" / "bin"
                                               / "warpx.rz.NOMPI.OMP.DP.PDP.EB.exe"))
    ap.add_argument("--output-dir", default=str(REPO_ROOT / "tmp" / "scattering_validation"
                                                / "channel_rates_run"))
    ap.add_argument("--table-set", default=str(REPO_ROOT / "rrea_transport_tables"))
    ap.add_argument("--reuse", action="store_true")
    args = ap.parse_args()

    out_dir = Path(args.output_dir)
    csv_paths = list(out_dir.glob("*/rrea_reduced.csv")) + list(out_dir.glob("cases/*/rrea_reduced.csv"))
    if not (args.reuse and csv_paths):
        cmd = [
            sys.executable,
            str(REPO_ROOT / "scripts" / "run_rrea_constant_field_density_check.py"),
            "--warpx-exe", args.warpx_exe,
            "--output-dir", str(out_dir),
            # The driver's default manifest is the LEGACY v3 moller-corrected
            # set; this validation targets the schema-4 full-transport tables.
            "--manifest", str(Path(args.table_set) / "manifest.json"),
            "--e0-kv-per-m", str(E0_KV_PER_M),
            "--density-ratio", str(DENSITY_RATIO),
            "--seed-energy-eV", str(SEED_ENERGY_EV),
            "--macro-count", str(MACRO_COUNT),
            "--injected-real-electrons", str(float(MACRO_COUNT)),
            "--max-step", str(MAX_STEP),
            "--stop-time-s", "1.0",
            "--diag-interval", "1",
        ]
        env = dict(os.environ)
        env["PATH"] = "C:\\Strawberry\\c\\bin;" + env.get("PATH", "")
        print("running:", " ".join(cmd))
        proc = subprocess.run(cmd, env=env, cwd=str(REPO_ROOT))
        if proc.returncode != 0:
            print("FAIL: WarpX driver run failed")
            return 1
        csv_paths = list(out_dir.glob("*/rrea_reduced.csv")) + list(out_dir.glob("cases/*/rrea_reduced.csv"))
    if not csv_paths:
        print("FAIL: no rrea_reduced.csv produced")
        return 1
    reduced = csv_paths[0]
    print(f"parsing {reduced}")
    rows = list(csv.DictReader(reduced.open(newline="", encoding="utf-8")))
    if len(rows) < 5:
        print("FAIL: too few diagnostic rows")
        return 1

    mc = Path(args.table_set) / "mc_tables"
    mfp_m = load_table(mc / "electron_hard_moller_mfp_air.csv", "energy_eV", "hard_moller_mfp_m")
    brems_inv = load_table(mc / "bremsstrahlung_mfp_air.csv", "primary_energy_eV", "brems_inverse_m_stp")

    gamma = 1.0 + SEED_ENERGY_EV / ME_C2_EV
    beta = math.sqrt(1.0 - 1.0 / (gamma * gamma))
    lam_moller = loglog_interp(SEED_ENERGY_EV, *mfp_m) / DENSITY_RATIO
    lam_brems = 1.0 / (loglog_interp(SEED_ENERGY_EV, *brems_inv) * DENSITY_RATIO)

    # Weighted kinetic-electron path length via per-step trapezoid.
    path_m = 0.0
    for a, b in zip(rows[:-1], rows[1:]):
        dt = float(b["time_s"]) - float(a["time_s"])
        n_mean = 0.5 * (float(a["N_kinetic_e_real"]) + float(b["N_kinetic_e_real"]))
        path_m += n_mean * beta * C_M_S * dt

    def channel(label, weight_col, count_col, lam, extra_tol=0.0):
        observed = float(rows[-1][weight_col]) - float(rows[0][weight_col])
        count = int(float(rows[-1][count_col]) - float(rows[0][count_col]))
        predicted = path_m / lam
        if predicted <= 0.0 or count <= 0:
            print(f"[FAIL] {label}: no events (count={count}, predicted={predicted:.3g})")
            return False
        ratio = observed / predicted
        tol = max(4.0 / math.sqrt(count), 0.08) + extra_tol
        ok = abs(ratio - 1.0) <= tol
        print(f"[{'PASS' if ok else 'FAIL'}] {label}: observed={observed:.5g}, predicted={predicted:.5g}, "
              f"ratio={ratio:.4f}, events={count}, tol={tol:.3f} (lambda={lam:.4g} m)")
        return ok

    ok = True
    ok &= channel("moller_rate_in_run", "hard_moller_event_weight", "hard_moller_event_count",
                  lam_moller)
    ok &= channel("brems_rate_in_run", "electron_brems_photon_weight", "electron_brems_photon_count",
                  lam_brems)

    observed = float(rows[-1]["hard_moller_event_weight"])
    expected = float(rows[-1]["hard_moller_expected_event_weight"])
    count = int(float(rows[-1]["hard_moller_event_count"]))
    if expected > 0.0 and count > 0:
        ratio = observed / expected
        tol = 4.0 / math.sqrt(count)
        bern_ok = abs(ratio - 1.0) <= tol
        print(f"[{'PASS' if bern_ok else 'FAIL'}] moller_bernoulli_consistency: observed/expected = "
              f"{ratio:.4f} (tol {tol:.3f}, {count} events)")
        ok &= bern_ok
    else:
        print("[FAIL] moller_bernoulli_consistency: no expectation accumulated")
        ok = False

    report = {
        "path_m_weighted": path_m,
        "lambda_moller_m": lam_moller,
        "lambda_brems_m": lam_brems,
        "rows": len(rows),
        "final": {k: rows[-1][k] for k in (
            "step", "time_s", "N_kinetic_e_real", "hard_moller_event_count",
            "hard_moller_event_weight", "hard_moller_expected_event_weight",
            "electron_brems_photon_count", "electron_brems_photon_weight")},
        "status": "PASS" if ok else "FAIL",
    }
    report_path = out_dir / "channel_rates_report.json"
    report_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"report: {report_path}")
    print("OVERALL:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
