#!/usr/bin/env python3
"""Validate RREA v4 scattering tables against GEANT4 G4EMLOW data and analytic references.

External validation path for the discrete electron/positron scattering channels
(2026-07 scattering review). Stages, each with PASS/FAIL and a max-deviation
number:

  S2  dataset identity gate: G4EMLOW7.13 brem_SB per-Z scaled DCS must equal the
      repo's Seltzer-Berger BREMX component CSV at shared grid points (<=0.1%).
      If this fails the parser is wrong -- everything downstream is untrusted.
  S3  air-mixture rebuild: mixture shape DCS rebuilt from G4EMLOW per-Z data vs
      the repo mixture CSV (<=0.5%).
  S4a repo-pipeline reproduction: rerun the exact generator integration (kappa
      >= 0.05 trapezoid) on the repo mixture CSV and require bitwise-level
      agreement with mc_tables (<=1e-6 relative).
  S4b independent fine integration (dense log grid in kappa, from G4EMLOW data)
      vs mc_tables: measures the discretization error of the checked-in tables
      (PASS <= 3%).
  S5  soft radiative remainder: radiative loss below the kappa=0.05 photon
      cutoff, from BOTH ESTAR-minus-discrete and direct SB integration; this is
      the energy the runtime currently applies nowhere. Informational table +
      weak consistency check (ratio of the two estimates in [0.5, 2]).
  S6  analytic Moller: independent numeric quadrature of the Moller DCS vs the
      hard-Moller MFP/loss tables (<=0.5%) and secondary CDF (|delta u| <=
      0.005).
  S7  full-Bhabha yardstick: the repo Bhabha tables use only the leading 1/T^2
      term with T_max = K/2. Compare against the full Bhabha DCS (B1..B4 terms,
      true endpoint T_max = K). EXPECTED MISMATCH -- this stage measures the
      error curves that the Phase-D fix must close; it never gates the exit
      code. A T_max = K/2 full-DCS variant separates endpoint vs B-term
      contributions.

Outputs: JSON report + Bhabha ratio CSV + fine brems CDF fixture (for the
sampler smoke) under --out-dir (default tmp/scattering_validation).

Usage:
  python scripts/validate_rrea_scattering_vs_geant4_data.py \
      [--g4emlow F:/GEANT4/geant4-v10.7.4-install/share/Geant4-10.7.4/data/G4EMLOW7.13] \
      [--table-set rrea_transport_tables] \
      [--out-dir tmp/scattering_validation]
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

REPO_ROOT = Path(__file__).resolve().parents[1]

# Constants -- must match the table generators exactly.
ME_C2_EV = 510_998.95069
RE_M = 2.8179403262e-15
NA = 6.02214076e23
MB_TO_M2 = 1.0e-31
RHO0_KG_M3 = 1.20479
EV_PER_MEV = 1.0e6
HARD_SECONDARY_THRESHOLD_EV = 1.0e5
BREMS_KAPPA_MIN = 0.05

DRY_AIR = {
    6: {"symbol": "C", "weight_fraction": 0.000124, "atomic_weight_g_mol": 12.011},
    7: {"symbol": "N", "weight_fraction": 0.755267, "atomic_weight_g_mol": 14.0067},
    8: {"symbol": "O", "weight_fraction": 0.231781, "atomic_weight_g_mol": 15.999},
    18: {"symbol": "Ar", "weight_fraction": 0.012827, "atomic_weight_g_mol": 39.948},
}

FIXTURE_ENERGIES_MEV = [0.3, 1.0, 5.0, 20.0, 100.0]


def atom_number_density_total() -> float:
    total = 0.0
    for v in DRY_AIR.values():
        aw_kg_mol = v["atomic_weight_g_mol"] * 1.0e-3
        total += RHO0_KG_M3 * v["weight_fraction"] / aw_kg_mol * NA
    return total


def atom_fractions() -> Dict[int, float]:
    per_z = {z: v["weight_fraction"] / v["atomic_weight_g_mol"] for z, v in DRY_AIR.items()}
    total = sum(per_z.values())
    return {z: x / total for z, x in per_z.items()}


def electron_number_density() -> float:
    rho_g_m3 = RHO0_KG_M3 * 1000.0
    z_over_a = sum(z * v["weight_fraction"] / v["atomic_weight_g_mol"] for z, v in DRY_AIR.items())
    return rho_g_m3 * NA * z_over_a


def gamma_beta2_tau(kinetic_eV: float) -> Tuple[float, float, float]:
    tau = kinetic_eV / ME_C2_EV
    gamma = 1.0 + tau
    beta2 = 1.0 - 1.0 / (gamma * gamma)
    return gamma, beta2, tau


def trapezoid_integral(xs: Sequence[float], ys: Sequence[float]) -> float:
    return sum(0.5 * (xs[i + 1] - xs[i]) * (ys[i] + ys[i + 1]) for i in range(len(xs) - 1))


def cumulative_trapezoid(xs: Sequence[float], ys: Sequence[float]) -> List[float]:
    out = [0.0]
    total = 0.0
    for i in range(len(xs) - 1):
        total += 0.5 * (xs[i + 1] - xs[i]) * (ys[i] + ys[i + 1])
        out.append(total)
    return out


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
    x0, x1 = xs[lo], xs[hi]
    y0, y1 = ys[lo], ys[hi]
    if y0 <= 0.0 or y1 <= 0.0:
        t = (x - x0) / (x1 - x0)
        return y0 + t * (y1 - y0)
    t = (math.log(x) - math.log(x0)) / (math.log(x1) - math.log(x0))
    return math.exp(math.log(y0) + t * (math.log(y1) - math.log(y0)))


def read_csv_rows(path: Path) -> List[Dict[str, str]]:
    with path.open("r", newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def rel_err(a: float, b: float) -> float:
    scale = max(abs(a), abs(b), 1e-300)
    return abs(a - b) / scale


# ---------------------------------------------------------------------------
# G4EMLOW brem_SB parsing
# ---------------------------------------------------------------------------

def parse_brem_sb(path: Path) -> Tuple[List[float], List[float], List[List[float]]]:
    """Parse a G4EMLOW brem_SB/brZZ file.

    Token layout: 3 header ints (flag, n_kappa, n_energy), n_kappa reduced
    photon energies, n_energy ln(T/MeV) values, then n_energy rows of n_kappa
    scaled DCS values S = (beta^2/Z^2) * k * dsigma/dk in mb.
    Returns (kappas, energies_MeV, S[energy][kappa]).
    """
    tokens = path.read_text().split()
    n_kappa = int(tokens[1])
    n_energy = int(tokens[2])
    pos = 3
    kappas = [float(t) for t in tokens[pos:pos + n_kappa]]
    pos += n_kappa
    ln_e = [float(t) for t in tokens[pos:pos + n_energy]]
    pos += n_energy
    energies_mev = [math.exp(v) for v in ln_e]
    grid: List[List[float]] = []
    for _ in range(n_energy):
        row = [float(t) for t in tokens[pos:pos + n_kappa]]
        pos += n_kappa
        grid.append(row)
    if len(grid[-1]) != n_kappa:
        raise ValueError(f"truncated brem_SB file: {path}")
    return kappas, energies_mev, grid


def match_index(value: float, grid: Sequence[float], rel_tol: float) -> int:
    best, best_err = -1, rel_tol
    for i, g in enumerate(grid):
        e = rel_err(value, g)
        if e <= best_err:
            best, best_err = i, e
    return best


# ---------------------------------------------------------------------------
# Analytic Moller / Bhabha references
# ---------------------------------------------------------------------------

def moller_dcs_per_eps(kinetic_eV: float, eps: float) -> float:
    """Moller DCS dsigma/deps per target electron [m^2], eps = T/K in (0, 1/2]."""
    gamma, beta2, tau = gamma_beta2_tau(kinetic_eV)
    g2 = gamma * gamma
    term = (
        1.0 / (eps * eps)
        + 1.0 / ((1.0 - eps) * (1.0 - eps))
        + (tau * tau) / g2
        - ((2.0 * gamma - 1.0) / g2) / (eps * (1.0 - eps))
    )
    return (2.0 * math.pi * RE_M * RE_M / (beta2 * tau)) * term


def moller_tail_bracket(kinetic_eV: float, eps_low: float) -> float:
    if not (0.0 < eps_low < 0.5):
        return 0.0
    gamma, _beta2, tau = gamma_beta2_tau(kinetic_eV)
    g2 = gamma * gamma
    return (
        (tau * tau / g2) * (0.5 - eps_low)
        + 1.0 / eps_low
        - 1.0 / (1.0 - eps_low)
        - ((2.0 * gamma - 1.0) / g2) * math.log((1.0 - eps_low) / eps_low)
    )


def moller_sigma_m2(kinetic_eV: float, threshold_eV: float) -> float:
    if kinetic_eV <= 2.0 * threshold_eV:
        return 0.0
    gamma, beta2, tau = gamma_beta2_tau(kinetic_eV)
    bracket = moller_tail_bracket(kinetic_eV, threshold_eV / kinetic_eV)
    if bracket <= 0.0:
        return 0.0
    return (2.0 * math.pi * RE_M * RE_M / (beta2 * tau)) * bracket


def log_grid(lo: float, hi: float, n: int) -> List[float]:
    l0, l1 = math.log(lo), math.log(hi)
    return [math.exp(l0 + (l1 - l0) * i / (n - 1)) for i in range(n)]


def moller_hard_loss_eV_per_m(kinetic_eV: float, threshold_eV: float, n_e: float, n_pts: int = 4000) -> float:
    """n_e * integral T dsigma/dT over [threshold, K/2], numeric quadrature."""
    if kinetic_eV <= 2.0 * threshold_eV:
        return 0.0
    eps = log_grid(threshold_eV / kinetic_eV, 0.5, n_pts)
    integrand = [kinetic_eV * e * moller_dcs_per_eps(kinetic_eV, e) for e in eps]
    return n_e * trapezoid_integral(eps, integrand)


def bhabha_dcs_per_eps(kinetic_eV: float, eps: float) -> float:
    """Full Bhabha DCS dsigma/deps per target electron [m^2], eps = T/K in (0, 1]."""
    gamma, beta2, tau = gamma_beta2_tau(kinetic_eV)
    y = 1.0 / (gamma + 1.0)
    one_2y = 1.0 - 2.0 * y
    b1 = 2.0 - y * y
    b2 = one_2y * (3.0 + y * y)
    b3 = one_2y * one_2y + one_2y ** 3
    b4 = one_2y ** 3
    term = 1.0 / (beta2 * eps * eps) - b1 / eps + b2 - b3 * eps + b4 * eps * eps
    return (2.0 * math.pi * RE_M * RE_M / tau) * term


def bhabha_sigma_and_loss(kinetic_eV: float, threshold_eV: float, n_e: float,
                          eps_max: float = 1.0, n_pts: int = 4000) -> Tuple[float, float]:
    """Full-DCS hard-Bhabha (rate 1/m, loss eV/m) via numeric quadrature."""
    eps_c = threshold_eV / kinetic_eV
    if eps_c >= eps_max:
        return 0.0, 0.0
    eps = log_grid(eps_c, eps_max, n_pts)
    dcs = [max(bhabha_dcs_per_eps(kinetic_eV, e), 0.0) for e in eps]
    sigma = trapezoid_integral(eps, dcs)
    loss = kinetic_eV * trapezoid_integral(eps, [e * d for e, d in zip(eps, dcs)])
    return n_e * sigma, n_e * loss


# ---------------------------------------------------------------------------
# Stages
# ---------------------------------------------------------------------------

class Report:
    def __init__(self) -> None:
        self.stages: Dict[str, Dict[str, object]] = {}
        self.failed_required: List[str] = []

    def record(self, stage: str, ok: bool, required: bool, detail: Dict[str, object]) -> None:
        status = "PASS" if ok else ("FAIL" if required else "MEASURED")
        self.stages[stage] = {"status": status, **detail}
        print(f"[{status}] {stage}: " + ", ".join(f"{k}={v}" for k, v in detail.items() if not isinstance(v, (list, dict))))
        if required and not ok:
            self.failed_required.append(stage)


def stage2_identity(report: Report, g4emlow: Path, table_set: Path) -> Dict[int, Tuple[List[float], List[float], List[List[float]]]]:
    comp_rows = read_csv_rows(table_set / "source_data" / "seltzer_berger_bremx_air_components.csv")
    sb: Dict[int, Tuple[List[float], List[float], List[List[float]]]] = {}
    for z in DRY_AIR:
        sb[z] = parse_brem_sb(g4emlow / "brem_SB" / f"br{z}")
    # The G4EMLOW brem_SB files are Geant4's re-fit of the same Seltzer-Berger
    # dataset; they differ from raw BREMX only at the photon tip (kappa >=
    # 0.99995) for E >= ~800 MeV (max ~2.8% at kappa=1, multi-GeV). That region
    # carries negligible integral weight and is far above RREA energies, so the
    # identity gate applies to kappa <= 0.9999 and E <= 1 GeV; the tip
    # deviation is reported separately.
    worst = 0.0
    worst_where = ""
    worst_tip = 0.0
    compared = 0
    for r in comp_rows:
        z = int(r["atomic_number"])
        e_mev = float(r["electron_energy_MeV"])
        kappa = float(r["kappa"])
        repo_s = float(r["scaled_dcs_mb"])
        kappas, energies, grid = sb[z]
        # Repo kappa=0 corresponds to the G4 kappa=1e-12 column.
        k_lookup = 1.0e-12 if kappa == 0.0 else kappa
        ki = match_index(k_lookup, kappas, 1e-6)
        ei = match_index(e_mev, energies, 1e-3)
        if ki < 0 or ei < 0:
            continue  # kappa points absent from the G4 grid (none expected) or energy mismatch
        err = rel_err(repo_s, grid[ei][ki])
        if kappa > 0.9999 or e_mev > 1000.0:
            worst_tip = max(worst_tip, err)
            continue
        compared += 1
        if err > worst:
            worst, worst_where = err, f"Z={z} E={e_mev}MeV kappa={kappa}"
    ok = compared > 5000 and worst <= 1e-3
    report.record("S2_dataset_identity", ok, True, {
        "compared_points": compared, "max_rel_err": f"{worst:.3e}", "worst_at": worst_where,
        "excluded_tip_or_multiGeV_max_rel_err": f"{worst_tip:.3e}"})
    if not ok:
        raise SystemExit("S2 dataset-identity gate failed -- parser or dataset mismatch; aborting.")
    return sb


def rebuild_mixture_shape(sb: Dict[int, Tuple[List[float], List[float], List[List[float]]]],
                          e_mev: float, kappa: float) -> float:
    """Mixture shape DCS [mb/atom per unit kappa] from G4EMLOW per-Z data."""
    fractions = atom_fractions()
    _gamma, beta2, _tau = gamma_beta2_tau(e_mev * EV_PER_MEV)
    total = 0.0
    for z, (kappas, energies, grid) in sb.items():
        ki = match_index(1.0e-12 if kappa == 0.0 else kappa, kappas, 1e-6)
        ei = match_index(e_mev, energies, 1e-3)
        if ki < 0 or ei < 0:
            raise ValueError(f"grid point not found: Z={z} E={e_mev} kappa={kappa}")
        total += fractions[z] * grid[ei][ki] * z * z
    return total / (beta2 * kappa) if kappa > 0.0 else float("nan")


def stage3_mixture(report: Report, sb, table_set: Path) -> None:
    mix_rows = read_csv_rows(table_set / "source_data" / "seltzer_berger_bremx_air_mixture.csv")
    worst, worst_where, compared = 0.0, "", 0
    for r in mix_rows:
        kappa = float(r["kappa"])
        if kappa <= 0.0:
            continue
        e_mev = float(r["electron_energy_MeV"])
        if kappa > 0.9999 or e_mev > 1000.0:
            continue  # G4 tip re-fit region, excluded as in S2
        repo_shape = float(r["mixture_shape_dcs_arb"])
        rebuilt = rebuild_mixture_shape(sb, e_mev, kappa)
        compared += 1
        err = rel_err(repo_shape, rebuilt)
        if err > worst:
            worst, worst_where = err, f"E={e_mev}MeV kappa={kappa}"
    ok = compared > 1000 and worst <= 5e-3
    report.record("S3_mixture_rebuild", ok, True, {
        "compared_points": compared, "max_rel_err": f"{worst:.3e}", "worst_at": worst_where})


def pipeline_from_mixture(mix_rows: List[Dict[str, str]]) -> Dict[float, Dict[str, object]]:
    """Exact replica of build_brems_tables() (post-2026-07 dense-integration form).

    Mirrors the generator: the smooth auxiliary s(kappa) = kappa*dsigma/dkappa
    is interpolated linearly in ln(kappa) onto a 2000-point log grid; CDF node
    values come from the dense cumulative at the source nodes plus the
    inserted low-kappa nodes.
    """
    n_atoms = atom_number_density_total()
    extra_cdf_nodes = [0.06, 0.07, 0.085, 0.115, 0.135, 0.16, 0.185]
    dense_n = 2000
    grouped: Dict[float, List[Tuple[float, float]]] = defaultdict(list)
    for r in mix_rows:
        e_mev = float(r["electron_energy_MeV"])
        kappa = float(r["kappa"])
        if kappa < BREMS_KAPPA_MIN or kappa <= 0.0:
            continue
        grouped[e_mev].append((kappa, float(r["mixture_shape_dcs_arb"]) * MB_TO_M2 * n_atoms))
    out: Dict[float, Dict[str, object]] = {}
    for e_mev in sorted(grouped):
        pairs = sorted(grouped[e_mev])
        kappas = [p[0] for p in pairs]
        y = [p[1] for p in pairs]
        if len(kappas) < 2:
            continue
        ln_k = [math.log(k) for k in kappas]
        s_vals = [k * yy for k, yy in zip(kappas, y)]

        def s_of(kappa: float) -> float:
            lk = math.log(kappa)
            if lk <= ln_k[0]:
                return s_vals[0]
            if lk >= ln_k[-1]:
                return s_vals[-1]
            lo, hi = 0, len(ln_k) - 1
            while hi - lo > 1:
                mid = (lo + hi) // 2
                if ln_k[mid] <= lk:
                    lo = mid
                else:
                    hi = mid
            t = (lk - ln_k[lo]) / (ln_k[hi] - ln_k[lo])
            return s_vals[lo] + t * (s_vals[hi] - s_vals[lo])

        l0, l1 = math.log(kappas[0]), math.log(kappas[-1])
        dense = [math.exp(l0 + (l1 - l0) * i / dense_n) for i in range(dense_n + 1)]
        dense[0] = kappas[0]
        dense[-1] = kappas[-1]
        y_dense = [s_of(k) / k for k in dense]
        number_int = trapezoid_integral(dense, y_dense)
        energy_int = trapezoid_integral(dense, [s_of(k) for k in dense])
        if number_int <= 0.0:
            continue
        cum_dense = cumulative_trapezoid(dense, y_dense)
        total = cum_dense[-1]
        node_set = sorted(set(kappas) | {n for n in extra_cdf_nodes if kappas[0] < n < kappas[-1]})

        def u_of(kappa: float) -> float:
            if kappa <= dense[0]:
                return 0.0
            if kappa >= dense[-1]:
                return 1.0
            lo, hi = 0, len(dense) - 1
            while hi - lo > 1:
                mid = (lo + hi) // 2
                if dense[mid] <= kappa:
                    lo = mid
                else:
                    hi = mid
            t = (kappa - dense[lo]) / (dense[hi] - dense[lo])
            return (cum_dense[lo] + t * (cum_dense[hi] - cum_dense[lo])) / total

        e_ev = e_mev * EV_PER_MEV
        cdf = []
        for i, k in enumerate(node_set):
            u = u_of(k)
            if i == 0:
                u = 0.0
            elif i == len(node_set) - 1:
                u = 1.0
            cdf.append((k, u))
        out[e_mev] = {
            "inverse_m": number_int,
            "loss_eV_per_m": e_ev * energy_int,
            "mean_photon_eV": (energy_int / number_int) * e_ev,
            "cdf": cdf,
        }
    return out


def stage4a_pipeline(report: Report, table_set: Path) -> Dict[float, Dict[str, object]]:
    mix_rows = read_csv_rows(table_set / "source_data" / "seltzer_berger_bremx_air_mixture.csv")
    mine = pipeline_from_mixture(mix_rows)
    mfp_rows = read_csv_rows(table_set / "mc_tables" / "bremsstrahlung_mfp_air.csv")
    cdf_rows = read_csv_rows(table_set / "mc_tables" / "brems_photon_energy_cdf_air.csv")
    worst = 0.0
    for r in mfp_rows:
        e_mev = float(r["primary_energy_MeV"])
        if e_mev not in mine:
            report.record("S4a_pipeline_reproduction", False, True, {"missing_energy_MeV": e_mev})
            return mine
        m = mine[e_mev]
        worst = max(worst,
                    rel_err(float(r["brems_inverse_m_stp"]), m["inverse_m"]),
                    rel_err(float(r["discrete_radiative_loss_eV_per_m_stp"]), m["loss_eV_per_m"]),
                    rel_err(float(r["mean_photon_energy_eV"]), m["mean_photon_eV"]))
    cdf_worst = 0.0
    for r in cdf_rows:
        e_mev = float(r["primary_energy_MeV"])
        kappa = float(r["photon_fraction"])
        u_repo = float(r["cdf_u"])
        cdf = dict(mine[e_mev]["cdf"])
        u_mine = cdf.get(kappa)
        if u_mine is None:
            u_mine = min(cdf.items(), key=lambda kv: abs(kv[0] - kappa))[1]
        cdf_worst = max(cdf_worst, abs(u_repo - u_mine))
    ok = worst <= 1e-6 and cdf_worst <= 1e-6
    report.record("S4a_pipeline_reproduction", ok, True, {
        "max_rel_err_scalars": f"{worst:.3e}", "max_abs_err_cdf_u": f"{cdf_worst:.3e}"})
    return mine


def fine_brems_integrals(sb, e_mev: float, n_pts: int = 2000) -> Tuple[float, float, List[Tuple[float, float]]]:
    """Dense-grid (converged) number/energy integrals over kappa in [0.05, 1].

    A(kappa) = sum_i x_i Z_i^2 S_i(kappa) is smooth; interpolate it linearly in
    ln(kappa), then dsigma/dkappa = A/(beta^2 kappa). Returns
    (inverse_m, loss_eV_per_m, fine CDF as (kappa, u) list).
    """
    fractions = atom_fractions()
    _g, beta2, _t = gamma_beta2_tau(e_mev * EV_PER_MEV)
    ref_kappas = None
    a_vals = None
    for z, (kappas, energies, grid) in sb.items():
        ei = match_index(e_mev, energies, 1e-3)
        if ei < 0:
            raise ValueError(f"energy {e_mev} MeV not on the SB grid")
        if ref_kappas is None:
            ref_kappas = kappas
            a_vals = [0.0] * len(kappas)
        for i, s in enumerate(grid[ei]):
            a_vals[i] += fractions[z] * z * z * s
    n_atoms = atom_number_density_total()
    dense = log_grid(BREMS_KAPPA_MIN, 1.0, n_pts)
    ln_k = [math.log(k) for k in ref_kappas]

    def a_of(kappa: float) -> float:
        lk = math.log(kappa)
        if lk <= ln_k[0]:
            return a_vals[0]
        if lk >= ln_k[-1]:
            return a_vals[-1]
        lo, hi = 0, len(ln_k) - 1
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if ln_k[mid] <= lk:
                lo = mid
            else:
                hi = mid
        t = (lk - ln_k[lo]) / (ln_k[hi] - ln_k[lo])
        return a_vals[lo] + t * (a_vals[hi] - a_vals[lo])

    shape = [n_atoms * MB_TO_M2 * a_of(k) / (beta2 * k) for k in dense]
    number_int = trapezoid_integral(dense, shape)
    energy_int = trapezoid_integral(dense, [k * s for k, s in zip(dense, shape)])
    cum = cumulative_trapezoid(dense, shape)
    total = cum[-1]
    cdf = [(k, c / total) for k, c in zip(dense, cum)]
    return number_int, (e_mev * EV_PER_MEV) * energy_int, cdf


def stage4b_fine(report: Report, sb, table_set: Path, out_dir: Path) -> None:
    mfp_rows = read_csv_rows(table_set / "mc_tables" / "bremsstrahlung_mfp_air.csv")
    worst_rate, worst_loss, worst_where = 0.0, 0.0, ""
    for r in mfp_rows:
        e_mev = float(r["primary_energy_MeV"])
        inv_fine, loss_fine, _cdf = fine_brems_integrals(sb, e_mev, n_pts=800)
        e1 = rel_err(float(r["brems_inverse_m_stp"]), inv_fine)
        e2 = rel_err(float(r["discrete_radiative_loss_eV_per_m_stp"]), loss_fine)
        if max(e1, e2) > max(worst_rate, worst_loss):
            worst_where = f"E={e_mev}MeV"
        worst_rate = max(worst_rate, e1)
        worst_loss = max(worst_loss, e2)
    ok = worst_rate <= 0.03 and worst_loss <= 0.03
    report.record("S4b_fine_integration", ok, True, {
        "max_rate_rel_err": f"{worst_rate:.4f}", "max_loss_rel_err": f"{worst_loss:.4f}",
        "worst_at": worst_where})
    # Fixture for the sampler smoke: fine CDF at selected energies.
    fixture = out_dir / "brems_fine_cdf_fixture.csv"
    with fixture.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["primary_energy_MeV", "photon_fraction", "cdf_u"])
        for e_mev in FIXTURE_ENERGIES_MEV:
            _inv, _loss, cdf = fine_brems_integrals(sb, e_mev, n_pts=2000)
            for k, u in cdf:
                w.writerow([f"{e_mev:.6g}", f"{k:.10e}", f"{u:.10e}"])
    print(f"  wrote {fixture}")


def stage5_soft_radiative(report: Report, sb, table_set: Path) -> List[Dict[str, float]]:
    rad_rows = read_csv_rows(table_set / "mc_tables" / "electron_radiative_loss_air.csv")
    drag_rows = read_csv_rows(table_set / "mc_tables" / "electron_total_effective_drag_air.csv")
    mfp_rows = read_csv_rows(table_set / "mc_tables" / "bremsstrahlung_mfp_air.csv")
    rad_e = [float(r["energy_eV"]) for r in rad_rows]
    rad_v = [float(r["radiative_loss_total_eV_per_m_stp"]) for r in rad_rows]
    tot_e = [float(r["energy_eV"]) for r in drag_rows]
    tot_v = [float(r["total_stopping_loss_unrestricted_eV_per_m_stp"]) for r in drag_rows]
    fractions = atom_fractions()
    n_atoms = atom_number_density_total()
    table: List[Dict[str, float]] = []
    worst_ratio_dev = 0.0
    for r in mfp_rows:
        e_mev = float(r["primary_energy_MeV"])
        e_ev = e_mev * EV_PER_MEV
        if e_ev < rad_e[0] or e_ev > rad_e[-1]:
            continue
        _g, beta2, _t = gamma_beta2_tau(e_ev)
        # Direct SB soft integral: loss_soft = K * n_atoms * 1e-31 / beta^2 *
        # integral_0^0.05 A(kappa) dkappa  (kappa * dsigma/dkappa = A/beta^2).
        a_pts: List[Tuple[float, float]] = []
        for z, (kappas, energies, grid) in sb.items():
            ei = match_index(e_mev, energies, 1e-3)
            for i, k in enumerate(kappas):
                if k <= BREMS_KAPPA_MIN + 1e-12:
                    a_pts.append((k, fractions[z] * z * z * grid[ei][i]))
        merged: Dict[float, float] = defaultdict(float)
        for k, a in a_pts:
            merged[k] += a
        ks = sorted(merged)
        a_vals = [merged[k] for k in ks]
        if ks[0] > 1e-11:
            ks.insert(0, 0.0)
            a_vals.insert(0, a_vals[0])
        else:
            ks[0] = 0.0  # treat the 1e-12 column as kappa -> 0
        soft_sb = e_ev * n_atoms * MB_TO_M2 / beta2 * trapezoid_integral(ks, a_vals)
        rad_total = loglog_interp(e_ev, rad_e, rad_v)
        discrete = float(r["discrete_radiative_loss_eV_per_m_stp"])
        soft_estar = rad_total - discrete
        total_stop = loglog_interp(e_ev, tot_e, tot_v)
        entry = {
            "energy_MeV": e_mev,
            "soft_sb_eV_per_m": soft_sb,
            "soft_estar_minus_discrete_eV_per_m": soft_estar,
            "soft_over_radiative_pct": 100.0 * soft_estar / rad_total if rad_total > 0 else 0.0,
            "soft_over_total_stopping_pct": 100.0 * soft_estar / total_stop if total_stop > 0 else 0.0,
        }
        table.append(entry)
        if 0.1 <= e_mev <= 100.0 and soft_sb > 0.0 and soft_estar > 0.0:
            ratio = soft_estar / soft_sb
            worst_ratio_dev = max(worst_ratio_dev, abs(math.log(ratio)))
    ok = worst_ratio_dev <= math.log(2.0)
    sample = {f"{t['energy_MeV']}MeV": f"{t['soft_over_total_stopping_pct']:.3f}%"
              for t in table if t["energy_MeV"] in (1.0, 10.0, 100.0, 1000.0)}
    report.record("S5_soft_radiative_remainder", ok, False, {
        "max_ln_ratio_estar_vs_sb": f"{worst_ratio_dev:.3f}",
        "soft_pct_of_total_stopping": json.dumps(sample)})
    return table


def stage6_moller(report: Report, table_set: Path) -> None:
    n_e = electron_number_density()
    mfp_rows = read_csv_rows(table_set / "mc_tables" / "electron_hard_moller_mfp_air.csv")
    loss_rows = read_csv_rows(table_set / "mc_tables" / "electron_hard_moller_energy_loss_air.csv")
    cdf_rows = read_csv_rows(table_set / "mc_tables" / "electron_moller_secondary_cdf_air.csv")

    # Quadrature self-check: numeric integral of the DCS must reproduce the
    # closed-form bracket (validates the independent quadrature machinery).
    for k_ev in (5.0e5, 5.0e6, 5.0e7):
        eps = log_grid(HARD_SECONDARY_THRESHOLD_EV / k_ev, 0.5, 8000)
        sigma_num = trapezoid_integral(eps, [moller_dcs_per_eps(k_ev, e) for e in eps])
        sigma_cf = moller_sigma_m2(k_ev, HARD_SECONDARY_THRESHOLD_EV)
        if rel_err(sigma_num, sigma_cf) > 5e-4:
            report.record("S6_moller", False, True, {
                "quadrature_self_check_failed_at_eV": k_ev,
                "num": sigma_num, "closed_form": sigma_cf})
            return

    worst_mfp, worst_loss, worst_cdf = 0.0, 0.0, 0.0
    n_mfp = 0
    for r in mfp_rows:
        k_ev = float(r["energy_eV"])
        mfp_repo = float(r["hard_moller_mfp_m"])
        if mfp_repo >= 1e98:
            continue
        sigma = moller_sigma_m2(k_ev, HARD_SECONDARY_THRESHOLD_EV)
        if sigma <= 0.0:
            continue
        n_mfp += 1
        worst_mfp = max(worst_mfp, rel_err(mfp_repo, 1.0 / (n_e * sigma)))
    n_loss = 0
    for r in loss_rows:
        k_ev = float(r["energy_eV"])
        loss_repo = float(r["hard_moller_energy_loss_eV_per_m"])
        if loss_repo <= 1e-20:
            continue
        n_loss += 1
        worst_loss = max(worst_loss, rel_err(loss_repo, moller_hard_loss_eV_per_m(
            k_ev, HARD_SECONDARY_THRESHOLD_EV, n_e)))
    for r in cdf_rows:
        k_ev = float(r["primary_energy_eV"])
        t_ev = float(r["secondary_energy_eV"])
        u_repo = float(r["cdf_u"])
        x0 = HARD_SECONDARY_THRESHOLD_EV / k_ev
        x = min(max(t_ev / k_ev, x0), 0.5)
        total = moller_tail_bracket(k_ev, x0)
        if total <= 0.0:
            continue
        u_ana = 1.0 if x >= 0.5 else (total - moller_tail_bracket(k_ev, x)) / total
        worst_cdf = max(worst_cdf, abs(u_repo - u_ana))
    ok = worst_mfp <= 5e-3 and worst_loss <= 5e-3 and worst_cdf <= 5e-3 and n_mfp > 50 and n_loss > 50
    report.record("S6_moller", ok, True, {
        "mfp_points": n_mfp, "max_mfp_rel_err": f"{worst_mfp:.3e}",
        "loss_points": n_loss, "max_loss_rel_err": f"{worst_loss:.3e}",
        "max_cdf_abs_err": f"{worst_cdf:.3e}"})


def stage7_bhabha(report: Report, table_set: Path, out_dir: Path) -> None:
    n_e = electron_number_density()
    mfp_rows = read_csv_rows(table_set / "mc_tables" / "positron_hard_bhabha_mfp_air.csv")
    loss_rows = {float(r["energy_eV"]): float(r["hard_bhabha_energy_loss_eV_per_m_stp"])
                 for r in read_csv_rows(table_set / "mc_tables" / "positron_hard_bhabha_energy_loss_air.csv")}
    ne_table = float(mfp_rows[0]["electron_density_m3_stp"])
    if rel_err(ne_table, n_e) > 1e-9:
        report.record("S7_bhabha_yardstick", False, False, {
            "electron_density_mismatch": f"{ne_table} vs {n_e}"})
        return
    out_csv = out_dir / "bhabha_full_dcs_vs_table.csv"
    key_energies = (0.15e6, 0.2e6, 0.5e6, 1.0e6, 5.0e6, 2.0e7, 1.0e8)
    summary: Dict[str, Dict[str, str]] = {}
    dead_window = 0
    with out_csv.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["energy_eV", "table_inverse_m", "full_inverse_m", "full_halfK_inverse_m",
                    "table_loss_eV_per_m", "full_loss_eV_per_m", "full_halfK_loss_eV_per_m",
                    "rate_ratio_full_over_table", "loss_ratio_full_over_table"])
        for r in mfp_rows:
            k_ev = float(r["energy_eV"])
            if k_ev <= HARD_SECONDARY_THRESHOLD_EV:
                continue
            table_inv = float(r["bhabha_hard_inverse_m_stp"])
            table_loss = loss_rows.get(k_ev, 0.0)
            full_inv, full_loss = bhabha_sigma_and_loss(k_ev, HARD_SECONDARY_THRESHOLD_EV, n_e, 1.0)
            half_inv, half_loss = bhabha_sigma_and_loss(k_ev, HARD_SECONDARY_THRESHOLD_EV, n_e, 0.5)
            if table_inv <= 0.0 and full_inv > 0.0:
                dead_window += 1
            rr = full_inv / table_inv if table_inv > 0.0 else float("inf")
            lr = full_loss / table_loss if table_loss > 1e-20 else float("inf")
            w.writerow([f"{k_ev:.6e}", f"{table_inv:.6e}", f"{full_inv:.6e}", f"{half_inv:.6e}",
                        f"{table_loss:.6e}", f"{full_loss:.6e}", f"{half_loss:.6e}",
                        f"{rr:.6f}" if math.isfinite(rr) else "inf",
                        f"{lr:.6f}" if math.isfinite(lr) else "inf"])
            for ke in key_energies:
                if rel_err(k_ev, ke) < 5e-3:
                    summary[f"{ke/1e6:g}MeV"] = {
                        "rate_full/table": f"{rr:.3f}" if math.isfinite(rr) else "table=0,full>0",
                        "loss_full/table": f"{lr:.3f}" if math.isfinite(lr) else "table=0,full>0",
                    }
    report.record("S7_bhabha_yardstick", True, False, {
        "dead_window_rows_table0_full_positive": dead_window,
        "ratio_csv": str(out_csv), "summary": json.dumps(summary)})


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--g4emlow", default="F:/GEANT4/geant4-v10.7.4-install/share/Geant4-10.7.4/data/G4EMLOW7.13")
    ap.add_argument("--table-set", default=str(REPO_ROOT / "rrea_transport_tables"))
    ap.add_argument("--out-dir", default=str(REPO_ROOT / "tmp" / "scattering_validation"))
    ap.add_argument("--report", default=None, help="Report JSON path (default <out-dir>/scattering_vs_geant4_data_report.json)")
    args = ap.parse_args()

    g4emlow = Path(args.g4emlow)
    table_set = Path(args.table_set)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    report_path = Path(args.report) if args.report else out_dir / "scattering_vs_geant4_data_report.json"

    if not (g4emlow / "brem_SB" / "br7").exists():
        print(f"ERROR: G4EMLOW brem_SB data not found under {g4emlow}")
        return 2

    report = Report()
    sb = stage2_identity(report, g4emlow, table_set)
    stage3_mixture(report, sb, table_set)
    stage4a_pipeline(report, table_set)
    stage4b_fine(report, sb, table_set, out_dir)
    soft_table = stage5_soft_radiative(report, sb, table_set)
    stage6_moller(report, table_set)
    stage7_bhabha(report, table_set, out_dir)

    payload = {
        "stages": report.stages,
        "soft_radiative_table": soft_table,
        "constants": {
            "electron_density_m3_stp": electron_number_density(),
            "atom_density_m3_stp": atom_number_density_total(),
            "hard_secondary_threshold_eV": HARD_SECONDARY_THRESHOLD_EV,
            "brems_kappa_min": BREMS_KAPPA_MIN,
        },
    }
    report_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"report: {report_path}")
    if report.failed_required:
        print("OVERALL: FAIL (" + ", ".join(report.failed_required) + ")")
        return 1
    print("OVERALL: PASS (S7 Bhabha mismatch is measured by design; see ratio CSV)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
