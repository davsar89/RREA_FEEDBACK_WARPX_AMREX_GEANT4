#!/usr/bin/env python3
"""Validate the schema-5 Goudsmit-Saunderson elastic angle tables.

Part 1 (always): pure-Python self-consistency, reimplementing the runtime table
interpolation (log(1-cos) bilinear over (log E, log n), then linear in cos across
CDF nodes -- IDENTICAL to RreaInteractionTables.cpp::sample_gs_angle_cos):
  (a) DETERMINISTIC relative-mean gate: <1-cos>_table / (1 - exp(-n*gbar_1)) in
      [0.7,1.3] at every (E,n) grid node ([0.6,1.5] at interpolated points), over
      all 36 energies x n in {10,40,300,3000,3e4} plus interpolated points above
      5e7 eV.  This is the gate that catches the pre-fix high-E corruption (F1):
      the near-isotropic tables score ratio ~1e7.  The <1-cos> integral excludes
      the measure-zero backscatter-supremum node (u=0, cos=-1) whose linear bridge
      is a shared u-grid artifact (see gs_elastic_model / the fix plan).
  (b) MONOTONICITY: <1-cos> strictly decreasing in E at fixed n across the grid.
  (c) MC moment identity <P_l> = exp(-n*gbar_l) (l=1,2,3) at a representative set.

Part 2 (if tmp/scattering_validation/msc_slab_*.csv exist): a runtime-equivalent
slab walk (the GS/Poisson hybrid, mirroring RreaParticleInteraction.cpp) is
propagated through each Geant4 slab's thickness and its forward exit-angle
distribution compared to the Geant4 G4EmStandardPhysics_option4 slab (core sigma
ratio |r-1|<=0.10, >3sigma_core tail-fraction ratio in [0.5,2.0], projected-angle
chi2/dof <= 3), for e- and e+.  These gates are REQUIRED for E0 <= 100 MeV -- the
range where option4 uses Goudsmit-Saunderson msc (matching the runtime tables) and
where RREA electrons live; the 100 MeV rows lock the F1 scaled-regime fix (100 MeV
is above the ~81 MeV GS saturation boundary, so those table rows are eta-scaled).
Above 100 MeV option4 switches to WentzelVI single/multiple scattering (a different
model), so those slabs are reported for information only and never fail the run.

Writes tmp/scattering_validation/gs_report.json; exit 1 on any required failure.
"""
from __future__ import annotations

import argparse
import csv
import glob
import json
import math
import os
import re
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
TABLE_SET = ROOT / "rrea_transport_tables"
sys.path.insert(0, str(TABLE_SET / "scripts"))
import gs_elastic_model as gs  # noqa: E402

MC = TABLE_SET / "mc_tables"


def load_gs_table(path: Path):
    groups: dict[tuple[float, float], list[tuple[float, float]]] = {}
    with path.open(newline="") as f:
        for r in csv.DictReader(f):
            key = (float(r["primary_energy_eV"]), float(r["path_over_elastic_mfp"]))
            groups.setdefault(key, []).append((float(r["cdf"]), float(r["one_minus_cos_theta"])))
    energies = sorted({k[0] for k in groups})
    paths = sorted({k[1] for k in groups})
    u_nodes = np.array([p[0] for p in groups[(energies[0], paths[0])]])
    logx = np.zeros((len(energies), len(paths), len(u_nodes)))
    for ie, e in enumerate(energies):
        for ip, p in enumerate(paths):
            logx[ie, ip] = np.log(np.array([q[1] for q in groups[(e, p)]]))
    return np.array(energies), np.array(paths), u_nodes, logx


def runtime_cos_of_u(lE, lN, logx, u_nodes, e, n):
    """Reimplement RreaInteractionTables.cpp::sample_gs_angle_cos exactly."""
    def br(a, v):
        i = min(max(int(np.searchsorted(a, v)) - 1, 0), len(a) - 2)
        return i, min(max((v - a[i]) / (a[i + 1] - a[i]), 0.0), 1.0)
    ie, te = br(lE, math.log(e))
    ip, tn = br(lN, math.log(n))
    lv = ((1 - te) * (1 - tn) * logx[ie, ip] + te * (1 - tn) * logx[ie + 1, ip]
          + (1 - te) * tn * logx[ie, ip + 1] + te * tn * logx[ie + 1, ip + 1])
    return np.maximum.accumulate(np.clip(1.0 - np.exp(lv), -1.0, 1.0))


def _legP(l, x):
    return {1: x, 2: 0.5 * (3 * x * x - 1), 3: 0.5 * (5 * x**3 - 3 * x)}[l]


def _resolved_mean_1mcos(cos_u: np.ndarray, u_nodes: np.ndarray) -> float:
    """<1-cos> by trapezoid of x(u)=1-cos over the RESOLVED grid (u_1..1).

    The u=0 node stores cos=-1 (x=2, the backscatter supremum of the support, a
    measure-zero endpoint identical in saturated and scaled rows); its linear
    bridge over [0,u_1] injects a fixed ~1e-7 floor that dominates the raw
    trapezoid only once <1-cos> < ~2e-7 (small n at very high E).  That bridge is
    a shared u-grid artifact, not physics, so the meaningful mean skips [0,u_1].
    """
    x = 1.0 - cos_u
    return float(np.sum(0.5 * (x[2:] + x[1:-1]) * np.diff(u_nodes[1:])))


def part1(report: dict, issues: list[str]) -> None:
    rng = np.random.default_rng(20260703)
    n_samp = 1_000_000
    stat = 1.0 / math.sqrt(n_samp)
    results = {}
    for species, fname in (("electron", "electron_gs_angle_cdf_air.csv"),
                           ("positron", "positron_gs_angle_cdf_air.csv")):
        path = MC / fname
        if not path.exists():
            issues.append(f"gs_table_missing:{species}")
            continue
        energies, paths, u_nodes, logx = load_gs_table(path)
        lE, lN = np.log(energies), np.log(paths)

        # --- (a) DETERMINISTIC relative-mean gate over the FULL grid (F1) -------
        # <1-cos>_table / (1 - exp(-n*gbar_1)) must sit in [0.7,1.3] at every node
        # (log-interp points [0.6,1.5]); this is the gate that fails on the pre-fix
        # near-isotropic high-E tables (ratio ~1e7) and passes post-fix.
        n_grid = [n for n in (10.0, 40.0, 300.0, 3000.0, 3.0e4) if paths[0] <= n <= paths[-1]]
        mid_pts = [(9.0e7, 60.0), (1.7e8, 500.0), (3.0e8, 3000.0), (6.0e8, 120.0),
                   (8.0e8, 2.0e4), (5.5e7, 25.0)]  # >5e7 eV interpolated (E,n)
        worst_mean_node = 1.0
        worst_mean_mid = 1.0
        mean_fail = []
        for e in energies:
            for n in n_grid:
                cos_u = runtime_cos_of_u(lE, lN, logx, u_nodes, e, n)
                mean_tab = _resolved_mean_1mcos(cos_u, u_nodes)
                mean_ana = 1.0 - gs.gs_moment(e, n, 1)
                ratio = mean_tab / mean_ana if mean_ana > 0 else float("inf")
                worst_mean_node = max(worst_mean_node, ratio, 1.0 / ratio)
                if not (0.7 <= ratio <= 1.3):
                    mean_fail.append((float(e), float(n), round(ratio, 4)))
        for e, n in mid_pts:
            cos_u = runtime_cos_of_u(lE, lN, logx, u_nodes, e, n)
            ratio = _resolved_mean_1mcos(cos_u, u_nodes) / (1.0 - gs.gs_moment(e, n, 1))
            worst_mean_mid = max(worst_mean_mid, ratio, 1.0 / ratio)
            if not (0.6 <= ratio <= 1.5):
                mean_fail.append((float(e), float(n), round(ratio, 4)))
        if mean_fail:
            issues.append(f"gs_relative_mean_out_of_band:{species}:{mean_fail[:8]}")

        # --- (b) MONOTONICITY of <1-cos> in E at fixed n (via runtime interp) ---
        # Small-angle property: gate above 1 MeV only (below ~1 MeV screened-
        # Rutherford scattering is broad-angle and the resolved mean need not be
        # monotone).  This is the range the high-E fix targets.
        e_mono = energies[energies >= 1.0e6]
        mono_fail = []
        for n in n_grid:
            means = np.array([_resolved_mean_1mcos(
                runtime_cos_of_u(lE, lN, logx, u_nodes, e, n), u_nodes) for e in e_mono])
            d = np.diff(means)
            bad = np.where(d >= 0.0)[0]
            if len(bad):
                mono_fail.append((float(n), [float(e_mono[b]) for b in bad[:4]]))
        if mono_fail:
            issues.append(f"gs_mean_not_monotone_in_E:{species}:{mono_fail}")

        # --- (c) MC moment identity (absolute, l=1,2,3) at a representative set --
        worst_node = worst_mid = 0.0
        node_pts = [(energies[i], paths[j]) for i, j in
                    ((5, 8), (12, 20), (20, 30), (28, 15), (32, 25))]  # 32 = ~2.7e8 eV (scaled)
        mc_mid_pts = [(1.5e5, 45.0), (7e5, 200.0), (5e6, 900.0), (3e7, 6000.0), (3e5, 15.0)]
        for e, n in node_pts + mc_mid_pts:
            cos_u = runtime_cos_of_u(lE, lN, logx, u_nodes, e, n)
            us = rng.random(n_samp)
            mus = np.interp(us, u_nodes, cos_u)
            is_node = (e, n) in node_pts
            for l in (1, 2, 3):
                dev = abs(float(np.mean(_legP(l, mus))) - gs.gs_moment(e, n, l))
                if is_node:
                    worst_node = max(worst_node, dev)
                else:
                    worst_mid = max(worst_mid, dev)
        if worst_node > 6 * stat + 2e-3:
            issues.append(f"gs_moment_identity_at_nodes:{species}:{worst_node:.3e}")
        if worst_mid > 1.5e-2:
            issues.append(f"gs_moment_identity_interp:{species}:{worst_mid:.3e}")

        results[species] = {
            "worst_relative_mean_node": worst_mean_node,
            "worst_relative_mean_interp": worst_mean_mid,
            "relative_mean_failures": mean_fail[:8],
            "monotonicity_failures": mono_fail,
            "worst_mc_moment_dev_node": worst_node,
            "worst_mc_moment_dev_interp": worst_mid,
        }
    report["part1"] = results
    report["part1_stat_floor"] = stat


def robust_core_sigma(vals: np.ndarray) -> float:
    if len(vals) < 8:
        return float("nan")
    q1, q3 = np.percentile(vals, [25, 75])
    sig = (q3 - q1) / 1.349
    core = vals[np.abs(vals) < 3 * sig] if sig > 0 else vals
    if len(core) > 8:
        q1, q3 = np.percentile(core, [25, 75])
        sig = (q3 - q1) / 1.349
    return float(sig)


def _rotate_directions(dirs: np.ndarray, cos_theta: np.ndarray, phi: np.ndarray) -> np.ndarray:
    """Rotate each unit direction by polar (cos_theta) about itself, azimuth phi.

    Standard PENELOPE/Geant4 frame rotation; the |uz|~1 pole is handled separately.
    """
    ct = np.clip(cos_theta, -1.0, 1.0)
    st = np.sqrt(np.clip(1.0 - ct * ct, 0.0, 1.0))
    cph, sph = np.cos(phi), np.sin(phi)
    ux, uy, uz = dirs[:, 0], dirs[:, 1], dirs[:, 2]
    d = np.sqrt(np.clip(1.0 - uz * uz, 0.0, 1.0))
    out = np.empty_like(dirs)
    big = d > 1.0e-9
    b = big
    out[b, 0] = ux[b] * ct[b] + st[b] * (ux[b] * uz[b] * cph[b] - uy[b] * sph[b]) / d[b]
    out[b, 1] = uy[b] * ct[b] + st[b] * (uy[b] * uz[b] * cph[b] + ux[b] * sph[b]) / d[b]
    out[b, 2] = uz[b] * ct[b] - st[b] * d[b] * cph[b]
    p = ~big
    sgn = np.sign(uz[p]); sgn[sgn == 0] = 1.0
    out[p, 0] = st[p] * cph[p]
    out[p, 1] = st[p] * sph[p]
    out[p, 2] = sgn * ct[p]
    out /= np.linalg.norm(out, axis=1, keepdims=True)
    return out


def runtime_slab_walk(energies, paths, u_nodes, logx, e0_mev, exit_ke_mev,
                      thickness_m, n_particles, rng, n_sub_target=100.0):
    """Propagate n_particles through the slab with the runtime GS/Poisson hybrid.

    Mirrors RreaParticleInteraction.cpp: n = s/lambda_el chooses the branch
    (Poisson single-scatters for n<10, GS 2D inverse-CDF for 10<=n<=1e5, isotropic
    above).  Fixed mean energy = 0.5*(entry + median exit KE) (plan 2.2 step 1;
    no full loss model).  Returns forward-exit projected angles theta_x.
    """
    lE, lN = np.log(energies), np.log(paths)
    e_mean_ev = 0.5 * (e0_mev + exit_ke_mev) * 1.0e6
    lam, _transport, eta_eff = gs.elastic_and_transport_mfp_stp(e_mean_ev)
    n_total = thickness_m / lam
    if n_total >= gs.N_FEW:
        n_steps = max(1, int(round(n_total / n_sub_target)))
        n_sub = n_total / n_steps
    else:
        n_steps, n_sub = 1, n_total
    dirs = np.zeros((n_particles, 3)); dirs[:, 2] = 1.0
    cos_of_u = (runtime_cos_of_u(lE, lN, logx, u_nodes, e_mean_ev, n_sub)
                if gs.N_FEW <= n_sub < gs.N_ISO else None)
    for _ in range(n_steps):
        if n_sub >= gs.N_ISO:
            cos = 2.0 * rng.random(n_particles) - 1.0
            dirs = _rotate_directions(dirs, cos, 2.0 * np.pi * rng.random(n_particles))
        elif n_sub >= gs.N_FEW:
            cos = np.interp(rng.random(n_particles), u_nodes, cos_of_u)
            dirs = _rotate_directions(dirs, cos, 2.0 * np.pi * rng.random(n_particles))
        else:  # Poisson few-collision: K single screened-Rutherford scatters
            k = rng.poisson(n_sub, size=n_particles)
            for j in range(int(k.max()) if n_particles else 0):
                m = k > j
                nm = int(m.sum())
                if not nm:
                    break
                uu = rng.random(nm)
                cos = 1.0 - 2.0 * eta_eff * uu / (1.0 + eta_eff - uu)
                dirs[m] = _rotate_directions(dirs[m], cos, 2.0 * np.pi * rng.random(nm))
    fwd = dirs[:, 2] > 0.0  # G4 records downstream-face exits only
    theta_x = np.arctan2(dirs[fwd, 0], dirs[fwd, 2])
    return theta_x, {"E_mean_MeV": e_mean_ev / 1e6, "lambda_el_m": lam,
                     "n_total": n_total, "n_sub": n_sub, "n_steps": n_steps}


def part2(report: dict, issues: list[str], slab_glob: str) -> None:
    files = sorted(glob.glob(slab_glob))
    if not files:
        report["part2_status"] = "skipped_no_slab_csv"
        return
    rng = np.random.default_rng(20260703)
    slab_results = []
    pat = re.compile(r"msc_slab_(e[+-])?_?E([0-9.]+)MeV_t([0-9.eE+-]+)m")
    tables = {}
    for species, fname in (("e-", "electron_gs_angle_cdf_air.csv"),
                           ("e+", "positron_gs_angle_cdf_air.csv")):
        p = MC / fname
        if p.exists():
            tables[species] = load_gs_table(p)
    for fpath in files:
        m = pat.search(os.path.basename(fpath))
        if not m:
            continue
        species = m.group(1) or "e-"
        e0 = float(m.group(2))
        thickness_m = float(m.group(3))
        thetas, exit_ke = [], []
        with open(fpath, newline="") as f:
            for r in csv.DictReader(f):
                thetas.append(float(r["theta_x_rad"]))
                exit_ke.append(float(r.get("exit_kinetic_MeV", r.get("kinetic_MeV", e0))))
        g4 = np.array(thetas)
        if len(g4) < 1000 or species not in tables:
            continue
        exit_ke_med = float(np.median(exit_ke))
        energies, paths, u_nodes, logx = tables[species]
        model, info = runtime_slab_walk(energies, paths, u_nodes, logx, e0, exit_ke_med,
                                        thickness_m, max(200_000, len(g4)), rng)

        sig_g4 = robust_core_sigma(g4)
        sig_m = robust_core_sigma(model)
        sig_ratio = sig_m / sig_g4 if sig_g4 > 0 else float("inf")
        tf_g4 = float(np.mean(np.abs(g4) > 3 * sig_g4))
        tf_m = float(np.mean(np.abs(model) > 3 * sig_m))
        tail_ratio = (tf_m / tf_g4) if tf_g4 > 0 else float("inf")
        # projected-angle chi2/dof over shared quantile bins (model scaled to G4 N)
        edges = np.quantile(g4, np.linspace(0.02, 0.98, 21))
        edges = np.unique(np.concatenate(([-np.inf], edges, [np.inf])))
        hg, _ = np.histogram(g4, edges)
        hm, _ = np.histogram(model, edges)
        s = hg.sum() / max(hm.sum(), 1)
        keep = (hg + hm) > 0
        chi2 = float(np.sum((s * hm[keep] - hg[keep]) ** 2 / (s * s * hm[keep] + hg[keep] + 1e-9)))
        dof = max(int(keep.sum()) - 1, 1)
        chi2_dof = chi2 / dof

        # G4EmStandardPhysics_option4 uses Goudsmit-Saunderson msc only up to the
        # G4EmParameters MscEnergyLimit (100 MeV); ABOVE 100 MeV it switches to
        # WentzelVI + single Coulomb scattering -- a different model from the GS
        # tables the runtime emulates.  RREA electrons stay below 100 MeV, so the
        # gates are REQUIRED for E0 <= 100 MeV (the physics-relevant, GS-vs-GS
        # range that the 100 MeV rows lock as the F1 scaled-regime fix) and only
        # INFORMATIONAL above it.  This split must never relax the strict <=100 MeV
        # gates -- they still catch any lower-energy regression.
        required = e0 <= 100.0
        gate_sig = abs(sig_ratio - 1.0) <= 0.10
        gate_tail = 0.5 <= tail_ratio <= 2.0
        gate_chi2 = chi2_dof <= 3.0
        rec = {"file": os.path.basename(fpath), "species": species, "E_MeV": e0,
               "thickness_m": thickness_m, "n_g4": len(g4), "n_model": len(model),
               "core_sigma_g4": sig_g4, "core_sigma_model": sig_m, "core_sigma_ratio": sig_ratio,
               "tail_frac_g4": tf_g4, "tail_frac_model": tf_m, "tail_ratio": tail_ratio,
               "chi2_per_dof": chi2_dof, "required": required,
               "g4_msc_model": "GS" if required else "WentzelVI(>100MeV informational)",
               "gates": {"core_sigma": gate_sig, "tail": gate_tail, "chi2": gate_chi2},
               "walk": info}
        slab_results.append(rec)
        tag = f"{species}:E{e0:g}:t{thickness_m:g}"
        sink = issues if required else report.setdefault("part2_informational_above_100MeV", [])
        if not gate_sig:
            sink.append(f"gs_slab_core_sigma:{tag}:ratio={sig_ratio:.3f}")
        if not gate_tail:
            sink.append(f"gs_slab_tail_fraction:{tag}:ratio={tail_ratio:.3f}")
        if not gate_chi2:
            sink.append(f"gs_slab_chi2:{tag}:chi2/dof={chi2_dof:.2f}")
    report["part2_slabs"] = slab_results
    report["part2_status"] = "compared" if slab_results else "skipped_no_parsable_csv"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--slab-glob", default=str(ROOT / "tmp" / "scattering_validation" / "msc_slab_*.csv"))
    ap.add_argument("--report", default=str(ROOT / "tmp" / "scattering_validation" / "gs_report.json"))
    args = ap.parse_args()
    report: dict = {}
    issues: list[str] = []
    part1(report, issues)
    part2(report, issues, args.slab_glob)
    report["issues"] = issues
    report["status"] = "passed" if not issues else "failed"
    Path(args.report).parent.mkdir(parents=True, exist_ok=True)
    Path(args.report).write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2, sort_keys=True))
    return 0 if not issues else 1


if __name__ == "__main__":
    raise SystemExit(main())
