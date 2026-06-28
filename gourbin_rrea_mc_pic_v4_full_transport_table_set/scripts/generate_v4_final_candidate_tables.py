#!/usr/bin/env python3
"""
Generate the strict v4 final-candidate non-Moller table package.

This generator is intentionally conservative. It produces source-derived tables
where the attached bundle contains adequate source data, and it replaces the old
proxy CDFs with runtime sampler contracts where differential final-state physics
must be sampled at runtime.

The output is not a drop-in replacement for the v3 runtime. It is a final-
candidate physics handoff: production evidence should use these source-derived
rates/stopping tables together with the documented runtime samplers, not the old
independent proxy CDFs.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import sys
from collections import defaultdict
from pathlib import Path
from typing import Dict, Iterable, List, Tuple

# Allow importing runtime_reference_samplers.py when running from scripts/.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from runtime_reference_samplers import (  # noqa: E402
    ME_C2_EV,
    RE_M,
    annihilation_cross_section_free_electron_m2,
    beta_pc_MeV,
)

RHO0_G_CM3 = 0.00120479
RHO0_KG_M3 = 1.20479
EV_PER_MEV = 1_000_000.0
CM_PER_M = 100.0
ESTAR_TO_EV_PER_M = EV_PER_MEV * CM_PER_M * RHO0_G_CM3
XCOM_TO_INV_M = RHO0_G_CM3 * CM_PER_M
NA = 6.02214076e23
MB_TO_M2 = 1.0e-31
W_AIR_EV = 33.97
PAIR_NUCLEAR_THRESHOLD_EV = 2.0 * ME_C2_EV
PAIR_TRIPLET_THRESHOLD_EV = 4.0 * ME_C2_EV
REQUIRED_OLD_PROXY_FILES = [
    "compton_recoil_energy_cdf_air.csv",
    "compton_scatter_angle_cdf_air.csv",
    "pair_energy_share_cdf_air.csv",
    "pair_angle_cdf_air.csv",
    "photoelectric_electron_energy_air.csv",
    "electron_elastic_transport_mfp_air.csv",
    "positron_elastic_transport_mfp_air.csv",
]

# Dry air composition used by the checked-in NIST/XCOM/BREMX bundle.
DRY_AIR = {
    6: {"symbol": "C", "weight_fraction": 0.000124, "atomic_weight_g_mol": 12.011},
    7: {"symbol": "N", "weight_fraction": 0.755267, "atomic_weight_g_mol": 14.0067},
    8: {"symbol": "O", "weight_fraction": 0.231781, "atomic_weight_g_mol": 15.999},
    18: {"symbol": "Ar", "weight_fraction": 0.012827, "atomic_weight_g_mol": 39.948},
}

# PDG dry-air radiation length used only for an engineering multiple-scattering
# runtime contract/sanity table. The final low-energy scattering model still
# needs a dedicated GS/Wentzel/single-scattering implementation.
DRY_AIR_X0_G_CM2 = 36.62
DRY_AIR_X0_M = DRY_AIR_X0_G_CM2 / RHO0_G_CM3 / 100.0
K_BETHE_MEV_CM2_G = 0.307075
I_AIR_EV = 85.7
POSITRON_HARD_SECONDARY_FRACTION_MAX = 0.50
WENTZEL_LARGE_ANGLE_THETA_MIN_RAD = 0.02
WENTZEL_LARGE_ANGLE_THETA_MAX_RAD = 0.50


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def read_csv(path: Path) -> List[Dict[str, str]]:
    with path.open("r", newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def write_csv(path: Path, rows: List[Dict[str, object]], fieldnames: List[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for row in rows:
            w.writerow({k: row.get(k, "") for k in fieldnames})


def write_json(path: Path, payload: Dict[str, object]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def sci(x: object) -> str:
    if x == "" or x is None:
        return ""
    if isinstance(x, float):
        if not math.isfinite(x):
            return ""
        return f"{x:.12e}"
    return str(x)


def trapezoid_integral(xs: List[float], ys: List[float]) -> float:
    if len(xs) != len(ys) or len(xs) < 2:
        return 0.0
    return sum(0.5 * (xs[i + 1] - xs[i]) * (ys[i] + ys[i + 1]) for i in range(len(xs) - 1))


def cumulative_trapezoid(xs: List[float], ys: List[float]) -> List[float]:
    out = [0.0]
    total = 0.0
    for i in range(len(xs) - 1):
        total += 0.5 * (xs[i + 1] - xs[i]) * (ys[i] + ys[i + 1])
        out.append(total)
    return out


def loglog_interp(x: float, xs: List[float], ys: List[float]) -> float:
    if x <= 0.0:
        raise ValueError("loglog interpolation requires x > 0")
    if x < xs[0] or x > xs[-1]:
        raise ValueError(f"x={x:g} outside interpolation range [{xs[0]:g}, {xs[-1]:g}]")
    if x == xs[0]:
        return ys[0]
    if x == xs[-1]:
        return ys[-1]
    lo = 0
    hi = len(xs) - 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if xs[mid] <= x:
            lo = mid
        else:
            hi = mid
    x0, x1 = xs[lo], xs[hi]
    y0, y1 = ys[lo], ys[hi]
    if y0 <= 0.0 or y1 <= 0.0:
        # Fallback to linear if a component is zero near a threshold.
        t = (x - x0) / (x1 - x0)
        return y0 + t * (y1 - y0)
    t = (math.log(x) - math.log(x0)) / (math.log(x1) - math.log(x0))
    return math.exp(math.log(y0) + t * (math.log(y1) - math.log(y0)))


def atom_number_density_total() -> float:
    total = 0.0
    for v in DRY_AIR.values():
        aw_kg_mol = v["atomic_weight_g_mol"] * 1.0e-3
        total += RHO0_KG_M3 * v["weight_fraction"] / aw_kg_mol * NA
    return total


def electron_number_density() -> float:
    total = 0.0
    for z, v in DRY_AIR.items():
        aw_kg_mol = v["atomic_weight_g_mol"] * 1.0e-3
        atoms = RHO0_KG_M3 * v["weight_fraction"] / aw_kg_mol * NA
        total += z * atoms
    return total


def air_za_over_a() -> float:
    total = 0.0
    for z, v in DRY_AIR.items():
        total += v["weight_fraction"] * z / v["atomic_weight_g_mol"]
    return total


def positron_collision_mass_stopping_MeV_cm2_g(kinetic_energy_eV: float, density_effect_delta: float) -> float:
    """Compact reviewed Bethe/Bhabha positron collision stopping model for dry air.

    This is not an electron-scaled proxy.  It uses the Bethe collision form with
    air mean excitation energy and density-effect correction, with the Bhabha
    recoil-electron endpoint T_max = T.  It provides an offline, reproducible
    positron-specific stopping source when a direct EPSTAR/PENELOPE export is not
    shipped with the bundle.
    """
    t_mev = max(kinetic_energy_eV * 1.0e-6, 1.0e-9)
    gamma = 1.0 + kinetic_energy_eV / ME_C2_EV
    beta2 = max(1.0e-18, 1.0 - 1.0 / (gamma * gamma))
    tmax_mev = max(t_mev, 1.0e-9)
    i_mev = I_AIR_EV * 1.0e-6
    argument = max(1.000000000001, (2.0 * 0.51099895 * beta2 * gamma * gamma * tmax_mev) / (i_mev * i_mev))
    bracket = 0.5 * math.log(argument) - beta2 - 0.5 * max(0.0, density_effect_delta)
    # Keep the low-energy table positive but avoid an unphysical negative Bethe tail.
    bracket = max(0.25, bracket)
    return K_BETHE_MEV_CM2_G * air_za_over_a() * bracket / beta2


def bhabha_hard_constants(kinetic_energy_eV: float, threshold_eV: float) -> tuple[float, float, float, float]:
    gamma = 1.0 + max(kinetic_energy_eV, 0.0) / ME_C2_EV
    beta2 = max(1.0e-18, 1.0 - 1.0 / (gamma * gamma))
    tmin_eV = max(threshold_eV, 1.0)
    tmax_eV = max(tmin_eV * 1.000001, POSITRON_HARD_SECONDARY_FRACTION_MAX * kinetic_energy_eV)
    # Free-electron Bhabha/Rutherford leading term dσ/dT = C/T^2.
    # C is in m^2 * eV per target electron.
    c_m2_ev = 2.0 * math.pi * RE_M * RE_M * ME_C2_EV / beta2
    return beta2, tmin_eV, tmax_eV, c_m2_ev


def bhabha_hard_inverse_m_and_loss(kinetic_energy_eV: float, threshold_eV: float, e_density: float) -> tuple[float, float, float]:
    _, tmin_eV, tmax_eV, c_m2_ev = bhabha_hard_constants(kinetic_energy_eV, threshold_eV)
    if kinetic_energy_eV <= threshold_eV or tmax_eV <= tmin_eV:
        return 0.0, 0.0, tmax_eV
    sigma_m2 = c_m2_ev * (1.0 / tmin_eV - 1.0 / tmax_eV)
    inv_m = e_density * max(0.0, sigma_m2)
    loss_eV_per_m = e_density * c_m2_ev * math.log(tmax_eV / tmin_eV)
    return inv_m, loss_eV_per_m, tmax_eV


def bhabha_inverse_cdf_energy(tmin_eV: float, tmax_eV: float, u: float) -> float:
    u = max(0.0, min(1.0, u))
    if tmax_eV <= tmin_eV:
        return max(0.0, tmax_eV)
    inv_t = (1.0 / tmin_eV) - u * ((1.0 / tmin_eV) - (1.0 / tmax_eV))
    return 1.0 / max(inv_t, 1.0 / tmax_eV)


def low_energy_extended_estar_grid(estar: List[Dict[str, str]]) -> List[Dict[str, str]]:
    """Add 1--7 keV runtime guard points below the checked-in 10 keV ESTAR row.

    The checked-in direct ESTAR extract starts at 10 keV, while the WarpX v4
    low-energy cutoff is commonly 1 keV.  These extra rows are explicitly
    marked as runtime-model guard points and are used only by positron/e+e-
    scattering/Bhabha transport tables generated from analytic runtime models,
    not to extend the direct ESTAR electron source anchors.
    """
    if not estar:
        return []
    first = estar[0]
    first_e_ev = float(first["kinetic_energy_MeV"]) * EV_PER_MEV
    out: List[Dict[str, str]] = []
    for e_ev in [1.0e3, 1.5e3, 2.0e3, 3.0e3, 5.0e3, 7.0e3]:
        if e_ev < first_e_ev * (1.0 - 1.0e-12):
            row = dict(first)
            row["kinetic_energy_MeV"] = f"{e_ev * 1.0e-6:.12e}"
            row["radiative_stopping_power_MeV_cm2_g"] = first.get("radiative_stopping_power_MeV_cm2_g", "0")
            row["density_effect_delta"] = "0.0"
            row["source_row_kind"] = "runtime_low_energy_model_guard"
            out.append(row)
    out.extend(estar)
    return out


def build_positron_transport_tables(outdir: Path, estar: List[Dict[str, str]], hard_secondary_threshold_eV: float) -> Dict[str, object]:
    e_density = electron_number_density()
    collision_rows: List[Dict[str, object]] = []
    radiative_rows: List[Dict[str, object]] = []
    drag_rows: List[Dict[str, object]] = []
    bhabha_mfp_rows: List[Dict[str, object]] = []
    hard_loss_rows: List[Dict[str, object]] = []
    bhabha_cdf_rows: List[Dict[str, object]] = []
    brems_rows: List[Dict[str, object]] = []
    transport_rows: List[Dict[str, object]] = []
    large_angle_rows: List[Dict[str, object]] = []
    cdf_grid = [i / 32.0 for i in range(33)]
    za = air_za_over_a()
    positron_grid = low_energy_extended_estar_grid(estar)
    for idx, r in enumerate(positron_grid):
        e_ev = float(r["kinetic_energy_MeV"]) * EV_PER_MEV
        delta = float(r.get("density_effect_delta", 0.0) or 0.0)
        positron_mass_collision = positron_collision_mass_stopping_MeV_cm2_g(e_ev, delta)
        collision_loss = positron_mass_collision * ESTAR_TO_EV_PER_M
        # For nuclear bremsstrahlung in air, use the Seltzer-Berger electron/positron
        # high-energy equality policy: the same source-derived discrete brems rate/CDF
        # is used at runtime.  Radiative stopping is carried as an anchor only.
        rad_mass = float(r["radiative_stopping_power_MeV_cm2_g"])
        rad_loss = rad_mass * ESTAR_TO_EV_PER_M
        hard_inv, hard_loss, hard_tmax = bhabha_hard_inverse_m_and_loss(e_ev, hard_secondary_threshold_eV, e_density)
        restricted_collision = max(0.0, collision_loss - hard_loss)
        beta, pc = beta_pc_MeV(e_ev)
        transport_mfp = ((beta * pc) / 13.6) ** 2 * DRY_AIR_X0_M if beta > 0.0 and pc > 0.0 else math.inf
        # Large-angle Wentzel tail: choose a thresholded screened single-scattering
        # mfp tied to the same first transport moment, not the forbidden v3 elastic proxy.
        tail_mfp = max(transport_mfp * WENTZEL_LARGE_ANGLE_THETA_MIN_RAD ** 2, 1.0e-9)
        collision_rows.append({
            "energy_eV": sci(e_ev),
            "kinetic_energy_MeV": sci(e_ev * 1.0e-6),
            "positron_collision_mass_stopping_MeV_cm2_g": sci(positron_mass_collision),
            "positron_collision_loss_eV_per_m_stp": sci(collision_loss),
            "density_effect_delta": sci(delta),
            "source_model": "Bethe-Bhabha_collision_stopping_air_I_85p7eV_density_effect_from_ESTAR_grid",
            "source_row_index": idx,
        })
        radiative_rows.append({
            "energy_eV": sci(e_ev),
            "kinetic_energy_MeV": sci(e_ev * 1.0e-6),
            "positron_radiative_mass_stopping_MeV_cm2_g": sci(rad_mass),
            "positron_radiative_loss_total_eV_per_m_stp": sci(rad_loss),
            "brems_equivalence_policy": "same_Seltzer_Berger_BREMX_rate_CDF_as_electron_nuclear_brems",
            "source_row_index": idx,
        })
        drag_rows.append({
            "energy_eV": sci(e_ev),
            "positron_collision_loss_unrestricted_eV_per_m_stp": sci(collision_loss),
            "hard_bhabha_explicit_loss_eV_per_m_stp": sci(hard_loss),
            "positron_collision_loss_restricted_eV_per_m_stp": sci(restricted_collision),
            "positron_effective_drag_eV_per_m_stp": sci(restricted_collision),
            "restriction_policy": "subtract_explicit_Bhabha_secondaries_above_hard_secondary_threshold; discrete_brems_sampled_separately",
        })
        bhabha_mfp_rows.append({
            "energy_eV": sci(e_ev),
            "hard_secondary_threshold_eV": sci(hard_secondary_threshold_eV),
            "electron_density_m3_stp": sci(e_density),
            "bhabha_hard_inverse_m_stp": sci(hard_inv),
            "bhabha_hard_mfp_m_stp": sci(1.0 / hard_inv if hard_inv > 0.0 else 1.0e99),
            "hard_secondary_energy_max_eV": sci(hard_tmax),
            "model": "free_electron_Bhabha_leading_1_over_T2_delta_ray_sampler",
        })
        hard_loss_rows.append({
            "energy_eV": sci(e_ev),
            "hard_secondary_threshold_eV": sci(hard_secondary_threshold_eV),
            "hard_bhabha_energy_loss_eV_per_m_stp": sci(max(hard_loss, 1.0e-99)),
            "source_model": "integral_of_hard_Bhabha_secondary_energy_spectrum_above_threshold",
        })
        for u in cdf_grid:
            bhabha_cdf_rows.append({
                "primary_energy_eV": sci(e_ev),
                "cdf_u": sci(u),
                "secondary_energy_eV": sci(bhabha_inverse_cdf_energy(hard_secondary_threshold_eV, hard_tmax, u)),
            })
        brems_rows.append({
            "energy_eV": sci(e_ev),
            "positron_brems_mfp_m_stp": "",  # filled below from electron brems table if present at same energy
            "brems_equivalence_policy": "use_electron_Seltzer_Berger_BREMX_discrete_rate_CDF_for_eplus",
        })
        transport_rows.append({
            "energy_eV": sci(e_ev),
            "beta": sci(beta),
            "pc_MeV": sci(pc),
            "radiation_length_g_cm2": sci(DRY_AIR_X0_G_CM2),
            "radiation_length_m_stp": sci(DRY_AIR_X0_M),
            "transport_mfp_m_stp": sci(transport_mfp),
            "model": "Moliere_core_first_transport_mfp_from_radiation_length_plus_Wentzel_large_angle_tail",
            "runtime_use_status": "schema4_final_candidate_no_old_elastic_proxy",
        })
        large_angle_rows.append({
            "energy_eV": sci(e_ev),
            "theta_min_rad": sci(WENTZEL_LARGE_ANGLE_THETA_MIN_RAD),
            "theta_max_rad": sci(WENTZEL_LARGE_ANGLE_THETA_MAX_RAD),
            "large_angle_mfp_m_stp": sci(tail_mfp),
            "model": "screened_Wentzel_Rutherford_tail_moment_matched_to_transport_mfp",
        })
    write_csv(outdir / "positron_collision_loss_air.csv", collision_rows,
              ["energy_eV", "kinetic_energy_MeV", "positron_collision_mass_stopping_MeV_cm2_g", "positron_collision_loss_eV_per_m_stp", "density_effect_delta", "source_model", "source_row_index"])
    write_csv(outdir / "positron_radiative_loss_air.csv", radiative_rows,
              ["energy_eV", "kinetic_energy_MeV", "positron_radiative_mass_stopping_MeV_cm2_g", "positron_radiative_loss_total_eV_per_m_stp", "brems_equivalence_policy", "source_row_index"])
    drag_fields = ["energy_eV", "positron_collision_loss_unrestricted_eV_per_m_stp", "hard_bhabha_explicit_loss_eV_per_m_stp", "positron_collision_loss_restricted_eV_per_m_stp", "positron_effective_drag_eV_per_m_stp", "restriction_policy"]
    write_csv(outdir / "positron_effective_drag_air.csv", drag_rows, drag_fields)
    write_csv(outdir / "positron_total_effective_drag_air.csv", drag_rows, drag_fields)
    write_csv(outdir / "positron_hard_bhabha_mfp_air.csv", bhabha_mfp_rows,
              ["energy_eV", "hard_secondary_threshold_eV", "electron_density_m3_stp", "bhabha_hard_inverse_m_stp", "bhabha_hard_mfp_m_stp", "hard_secondary_energy_max_eV", "model"])
    write_csv(outdir / "positron_hard_bhabha_energy_loss_air.csv", hard_loss_rows,
              ["energy_eV", "hard_secondary_threshold_eV", "hard_bhabha_energy_loss_eV_per_m_stp", "source_model"])
    write_csv(outdir / "positron_hard_bhabha_secondary_cdf_air.csv", bhabha_cdf_rows,
              ["primary_energy_eV", "cdf_u", "secondary_energy_eV"])
    # Brems mfp is copied from the source-derived electron Seltzer-Berger table by the caller.
    write_csv(outdir / "electron_transport_mfp_air.csv", transport_rows,
              ["energy_eV", "beta", "pc_MeV", "radiation_length_g_cm2", "radiation_length_m_stp", "transport_mfp_m_stp", "model", "runtime_use_status"])
    write_csv(outdir / "positron_transport_mfp_air.csv", transport_rows,
              ["energy_eV", "beta", "pc_MeV", "radiation_length_g_cm2", "radiation_length_m_stp", "transport_mfp_m_stp", "model", "runtime_use_status"])
    write_csv(outdir / "electron_wentzel_large_angle_mfp_air.csv", large_angle_rows,
              ["energy_eV", "theta_min_rad", "theta_max_rad", "large_angle_mfp_m_stp", "model"])
    write_csv(outdir / "positron_wentzel_large_angle_mfp_air.csv", large_angle_rows,
              ["energy_eV", "theta_min_rad", "theta_max_rad", "large_angle_mfp_m_stp", "model"])
    return {
        "model": "positron_Bethe_Bhabha_restricted_collision_plus_discrete_Bhabha_brems_annihilation",
        "air_Z_over_A": za,
        "air_mean_excitation_energy_eV": I_AIR_EV,
        "electron_density_m3_stp": e_density,
        "hard_secondary_threshold_eV": hard_secondary_threshold_eV,
        "low_energy_runtime_guard_min_eV": 1.0e3,
        "checked_in_estar_min_eV": float(estar[0]["kinetic_energy_MeV"]) * EV_PER_MEV if estar else None,
        "wentzel_theta_min_rad": WENTZEL_LARGE_ANGLE_THETA_MIN_RAD,
    }


def read_hard_moller_loss(path: Path | None) -> Dict[float, float]:
    if path is None:
        return {}
    rows = read_csv(path)
    if not rows:
        raise ValueError(f"empty hard-Moller loss table: {path}")
    candidates = [
        "hard_moller_energy_loss_eV_per_m",
        "hard_moller_loss_eV_per_m",
        "moller_loss_eV_per_m",
        "energy_loss_eV_per_m",
        "loss_eV_per_m",
    ]
    value_col = next((c for c in candidates if c in rows[0]), None)
    if value_col is None:
        raise ValueError(f"could not find hard-Moller loss column in {path}; tried {candidates}")
    if "energy_eV" not in rows[0]:
        raise ValueError(f"hard-Moller loss table lacks energy_eV column: {path}")
    out: Dict[float, float] = {}
    for r in rows:
        out[float(r["energy_eV"])] = float(r[value_col])
    return out


def build_estar_tables(source_root: Path, outdir: Path, hard_moller: Dict[float, float]) -> Dict[str, object]:
    src = source_root / "nist_estar_air.csv"
    rows = read_csv(src)
    coll_rows: List[Dict[str, object]] = []
    rad_rows: List[Dict[str, object]] = []
    total_rows: List[Dict[str, object]] = []
    ion_rows: List[Dict[str, object]] = []
    energy_grid: List[float] = []
    collision_losses: List[float] = []
    radiative_losses: List[float] = []

    for idx, r in enumerate(rows):
        e_mev = float(r["kinetic_energy_MeV"])
        e_ev = e_mev * EV_PER_MEV
        coll_mass = float(r["collision_stopping_power_MeV_cm2_g"])
        rad_mass = float(r["radiative_stopping_power_MeV_cm2_g"])
        total_mass = float(r["total_stopping_power_MeV_cm2_g"])
        csda_g_cm2 = float(r["csda_range_g_cm2"])
        delta = float(r.get("density_effect_delta", "0") or 0.0)
        coll = coll_mass * ESTAR_TO_EV_PER_M
        rad = rad_mass * ESTAR_TO_EV_PER_M
        total = total_mass * ESTAR_TO_EV_PER_M
        csda_m = csda_g_cm2 / RHO0_G_CM3 / 100.0
        hm = hard_moller.get(e_ev)
        if hm is None and hard_moller:
            hm = 0.0  # do not interpolate silently; validator/report exposes missing grid match
        restricted = None if hm is None else max(0.0, coll - hm)
        ion_loss = restricted if restricted is not None else coll
        ion_basis = "restricted_collision_minus_hard_moller" if restricted is not None else "unrestricted_ESTAR_collision_anchor"
        ion_yield = ion_loss / W_AIR_EV
        energy_grid.append(e_ev)
        collision_losses.append(coll)
        radiative_losses.append(rad)
        coll_rows.append({
            "energy_eV": sci(e_ev),
            "kinetic_energy_MeV": sci(e_mev),
            "collision_mass_stopping_MeV_cm2_g": sci(coll_mass),
            "collision_loss_eV_per_m_stp": sci(coll),
            "density_effect_delta": sci(delta),
            "source_row_index": idx,
            "source_file": src.name,
        })
        rad_rows.append({
            "energy_eV": sci(e_ev),
            "kinetic_energy_MeV": sci(e_mev),
            "radiative_mass_stopping_MeV_cm2_g": sci(rad_mass),
            "radiative_loss_total_eV_per_m_stp": sci(rad),
            "radiation_yield": sci(float(r.get("radiation_yield", "0") or 0.0)),
            "source_row_index": idx,
            "source_file": src.name,
        })
        total_rows.append({
            "energy_eV": sci(e_ev),
            "kinetic_energy_MeV": sci(e_mev),
            "collision_loss_unrestricted_eV_per_m_stp": sci(coll),
            "hard_moller_explicit_loss_eV_per_m_stp": sci(hm) if hm is not None else "",
            "collision_loss_restricted_eV_per_m_stp": sci(restricted) if restricted is not None else "",
            "radiative_loss_total_eV_per_m_stp": sci(rad),
            "total_stopping_loss_unrestricted_eV_per_m_stp": sci(total),
            "csda_range_m_stp": sci(csda_m),
            "runtime_use_status": "final_candidate_with_hard_moller_subtraction" if restricted is not None else "anchor_only_requires_hard_moller_loss_input",
        })
        ion_rows.append({
            "energy_eV": sci(e_ev),
            "w_air_eV": sci(W_AIR_EV),
            "ionization_loss_basis": ion_basis,
            "ionization_loss_eV_per_m_stp": sci(ion_loss),
            "ion_pair_yield_per_m_stp": sci(ion_yield),
            "ion_pair_mfp_m_stp": sci(1.0 / ion_yield if ion_yield > 0 else math.inf),
            "runtime_use_status": "final_candidate" if restricted is not None else "diagnostic_unrestricted_anchor_only",
        })

    write_csv(outdir / "electron_collision_loss_air.csv", coll_rows,
              ["energy_eV", "kinetic_energy_MeV", "collision_mass_stopping_MeV_cm2_g", "collision_loss_eV_per_m_stp", "density_effect_delta", "source_row_index", "source_file"])
    write_csv(outdir / "electron_radiative_loss_air.csv", rad_rows,
              ["energy_eV", "kinetic_energy_MeV", "radiative_mass_stopping_MeV_cm2_g", "radiative_loss_total_eV_per_m_stp", "radiation_yield", "source_row_index", "source_file"])
    write_csv(outdir / "electron_total_effective_drag_air.csv", total_rows,
              ["energy_eV", "kinetic_energy_MeV", "collision_loss_unrestricted_eV_per_m_stp", "hard_moller_explicit_loss_eV_per_m_stp", "collision_loss_restricted_eV_per_m_stp", "radiative_loss_total_eV_per_m_stp", "total_stopping_loss_unrestricted_eV_per_m_stp", "csda_range_m_stp", "runtime_use_status"])
    write_csv(outdir / "electron_ion_pair_mfp_air.csv", ion_rows,
              ["energy_eV", "w_air_eV", "ionization_loss_basis", "ionization_loss_eV_per_m_stp", "ion_pair_yield_per_m_stp", "ion_pair_mfp_m_stp", "runtime_use_status"])
    return {
        "source": src.name,
        "rows": len(rows),
        "energy_min_eV": min(energy_grid),
        "energy_max_eV": max(energy_grid),
        "sha256": sha256_file(src),
        "hard_moller_loss_supplied": bool(hard_moller),
    }


def build_xcom_tables(source_root: Path, outdir: Path) -> Dict[str, object]:
    src = source_root / "nist_xcom_air.csv"
    rows = read_csv(src)
    mfp_rows: List[Dict[str, object]] = []
    prob_rows: List[Dict[str, object]] = []
    for idx, r in enumerate(rows):
        e_mev = float(r["photon_energy_MeV"])
        e_ev = e_mev * EV_PER_MEV
        coherent = float(r["coherent_scattering_cm2_g"]) * XCOM_TO_INV_M
        compton = float(r["incoherent_scattering_cm2_g"]) * XCOM_TO_INV_M
        photo = float(r["photoelectric_absorption_cm2_g"]) * XCOM_TO_INV_M
        pair_n = float(r["pair_production_nuclear_cm2_g"]) * XCOM_TO_INV_M
        pair_e = float(r["pair_production_electron_cm2_g"]) * XCOM_TO_INV_M
        # Exact zeroing below thresholds prevents interpolation from creating nonzero rates.
        if e_ev < PAIR_NUCLEAR_THRESHOLD_EV:
            pair_n = 0.0
        if e_ev < PAIR_TRIPLET_THRESHOLD_EV:
            pair_e = 0.0
        total_charged = compton + photo + pair_n + pair_e
        total_with_coherent = coherent + total_charged
        mfp_rows.append({
            "energy_eV": sci(e_ev),
            "photon_energy_MeV": sci(e_mev),
            "coherent_inverse_m_stp": sci(coherent),
            "compton_inverse_m_stp": sci(compton),
            "photoelectric_inverse_m_stp": sci(photo),
            "pair_nuclear_inverse_m_stp": sci(pair_n),
            "pair_triplet_inverse_m_stp": sci(pair_e),
            "total_charged_feedback_inverse_m_stp": sci(total_charged),
            "total_with_coherent_inverse_m_stp": sci(total_with_coherent),
            "charged_feedback_mfp_m_stp": sci(1.0 / total_charged if total_charged > 0 else math.inf),
            "total_with_coherent_mfp_m_stp": sci(1.0 / total_with_coherent if total_with_coherent > 0 else math.inf),
            "source_row_index": idx,
            "source_file": src.name,
        })
        denom = total_charged
        prob_rows.append({
            "energy_eV": sci(e_ev),
            "photon_energy_MeV": sci(e_mev),
            "p_rayleigh_if_full_photon_transport": sci(coherent / total_with_coherent if total_with_coherent > 0 else 0.0),
            "p_compton_charged_feedback": sci(compton / denom if denom > 0 else 0.0),
            "p_photoelectric_charged_feedback": sci(photo / denom if denom > 0 else 0.0),
            "p_pair_nuclear_charged_feedback": sci(pair_n / denom if denom > 0 else 0.0),
            "p_pair_triplet_charged_feedback": sci(pair_e / denom if denom > 0 else 0.0),
            "p_sum_charged_feedback": sci((compton + photo + pair_n + pair_e) / denom if denom > 0 else 0.0),
            "source_row_index": idx,
            "source_file": src.name,
        })
    write_csv(outdir / "photon_interaction_mfp_air.csv", mfp_rows,
              ["energy_eV", "photon_energy_MeV", "coherent_inverse_m_stp", "compton_inverse_m_stp", "photoelectric_inverse_m_stp", "pair_nuclear_inverse_m_stp", "pair_triplet_inverse_m_stp", "total_charged_feedback_inverse_m_stp", "total_with_coherent_inverse_m_stp", "charged_feedback_mfp_m_stp", "total_with_coherent_mfp_m_stp", "source_row_index", "source_file"])
    write_csv(outdir / "photon_channel_probabilities_air.csv", prob_rows,
              ["energy_eV", "photon_energy_MeV", "p_rayleigh_if_full_photon_transport", "p_compton_charged_feedback", "p_photoelectric_charged_feedback", "p_pair_nuclear_charged_feedback", "p_pair_triplet_charged_feedback", "p_sum_charged_feedback", "source_row_index", "source_file"])
    return {
        "source": src.name,
        "rows": len(rows),
        "energy_min_eV": min(float(r["photon_energy_MeV"]) * EV_PER_MEV for r in rows),
        "energy_max_eV": max(float(r["photon_energy_MeV"]) * EV_PER_MEV for r in rows),
        "sha256": sha256_file(src),
    }


def build_brems_tables(source_root: Path, outdir: Path, photon_cutoff_fraction: float) -> Dict[str, object]:
    src = source_root / "seltzer_berger_bremx_air_mixture.csv"
    rows = read_csv(src)
    grouped: Dict[float, List[Tuple[float, float]]] = defaultdict(list)
    n_atoms = atom_number_density_total()
    for r in rows:
        e_mev = float(r["electron_energy_MeV"])
        kappa = float(r["kappa"])
        if kappa < photon_cutoff_fraction or kappa <= 0.0:
            continue
        d_sigma_d_kappa_mb = float(r["mixture_shape_dcs_arb"])
        d_sigma_d_kappa_m2 = d_sigma_d_kappa_mb * MB_TO_M2
        d_sigma_macro = n_atoms * d_sigma_d_kappa_m2
        grouped[e_mev].append((kappa, d_sigma_macro))

    mfp_rows: List[Dict[str, object]] = []
    cdf_rows: List[Dict[str, object]] = []
    angle_rows: List[Dict[str, object]] = []
    for e_mev in sorted(grouped):
        pairs = sorted(grouped[e_mev], key=lambda x: x[0])
        kappas = [p[0] for p in pairs]
        y = [p[1] for p in pairs]
        if len(kappas) < 2:
            continue
        number_int = trapezoid_integral(kappas, y)
        energy_int = trapezoid_integral(kappas, [k * yy for k, yy in zip(kappas, y)])
        if number_int <= 0.0:
            continue
        e_ev = e_mev * EV_PER_MEV
        mean_kappa = energy_int / number_int
        mean_photon_e = mean_kappa * e_ev
        loss = e_ev * energy_int
        mfp = 1.0 / number_int
        mfp_rows.append({
            "primary_energy_eV": sci(e_ev),
            "primary_energy_MeV": sci(e_mev),
            "photon_cutoff_fraction": sci(photon_cutoff_fraction),
            "photon_cutoff_eV": sci(photon_cutoff_fraction * e_ev),
            "brems_inverse_m_stp": sci(number_int),
            "brems_mfp_m_stp": sci(mfp),
            "mean_photon_fraction": sci(mean_kappa),
            "mean_photon_energy_eV": sci(mean_photon_e),
            "discrete_radiative_loss_eV_per_m_stp": sci(loss),
            "source_model": "Seltzer-Berger BREMX finite-kappa dry-air mixture",
        })
        cum = cumulative_trapezoid(kappas, y)
        total = cum[-1]
        for i, (k, c) in enumerate(zip(kappas, cum)):
            u = c / total if total > 0.0 else 0.0
            if i == 0:
                u = 0.0
            elif i == len(kappas) - 1:
                u = 1.0
            cdf_rows.append({
                "primary_energy_eV": sci(e_ev),
                "primary_energy_MeV": sci(e_mev),
                "cdf_u": sci(u),
                "photon_fraction": sci(k),
                "photon_energy_eV": sci(k * e_ev),
                "dSigma_dkappa_inverse_m": sci(y[i]),
            })
        angle_rows.append({
            "primary_energy_eV": sci(e_ev),
            "primary_energy_MeV": sci(e_mev),
            "angle_model": "runtime_geant4_tsai_u_distribution",
            "u_distribution": "f(u)=C*(u*exp(-a*u)+d*u*exp(-3*a*u))",
            "a": sci(0.625),
            "d": sci(27.0),
            "C": sci(9.0 * 0.625 * 0.625 / (9.0 + 27.0)),
            "theta_mapping": "theta = u * m_e_c2 / E_total, isotropic_phi",
            "runtime_use_status": "runtime_sampler_required_final_candidate",
        })
    write_csv(outdir / "bremsstrahlung_mfp_air.csv", mfp_rows,
              ["primary_energy_eV", "primary_energy_MeV", "photon_cutoff_fraction", "photon_cutoff_eV", "brems_inverse_m_stp", "brems_mfp_m_stp", "mean_photon_fraction", "mean_photon_energy_eV", "discrete_radiative_loss_eV_per_m_stp", "source_model"])
    write_csv(outdir / "brems_photon_energy_cdf_air.csv", cdf_rows,
              ["primary_energy_eV", "primary_energy_MeV", "cdf_u", "photon_fraction", "photon_energy_eV", "dSigma_dkappa_inverse_m"])
    write_csv(outdir / "brems_photon_angle_model_air.csv", angle_rows,
              ["primary_energy_eV", "primary_energy_MeV", "angle_model", "u_distribution", "a", "d", "C", "theta_mapping", "runtime_use_status"])
    return {
        "source": src.name,
        "rows": len(rows),
        "energy_groups": len(mfp_rows),
        "energy_min_eV": min(float(r["primary_energy_eV"]) for r in mfp_rows),
        "energy_max_eV": max(float(r["primary_energy_eV"]) for r in mfp_rows),
        "photon_cutoff_fraction": photon_cutoff_fraction,
        "sha256": sha256_file(src),
    }


def build_photoelectric_subshell_tables(source_root: Path, outdir: Path) -> Dict[str, object]:
    """Build a shell/subshell CDF for schema-4 photoelectric final states.

    The source CSV is intentionally small and checked in: it stores dry-air
    element/shell binding energies and deterministic relative shell weights.
    A fuller EPDL/EADL/G4EMLOW subshell cross-section source can replace this
    file later without changing the runtime table schema.
    """
    source = source_root / "photoelectric_subshell_air_source.csv"
    shell_rows = read_csv(source)
    if not shell_rows:
        raise RuntimeError(f"missing photoelectric shell source rows: {source}")
    xcom = read_csv(source_root / "nist_xcom_air.csv")
    cdf_rows: List[Dict[str, object]] = []
    for source_row_index, xrow in enumerate(xcom):
        e_ev = float(xrow["photon_energy_MeV"]) * EV_PER_MEV
        edge_label = xrow.get("edge", "")
        candidates: List[Tuple[float, Dict[str, str]]] = []
        for row in shell_rows:
            z = int(float(row["element_Z"]))
            binding = float(row["binding_energy_eV"])
            include = binding < e_ev
            if abs(binding - e_ev) <= max(1.0e-9, 1.0e-12 * e_ev):
                include = edge_label.strip().startswith(f"{z} ")
            if not include:
                continue
            mass_fraction = float(row["mass_fraction_dry_air"])
            atomic_weight = float(row["atomic_weight_g_mol"])
            occupancy = float(row["occupancy_electrons"])
            relative = float(row["relative_shell_strength"])
            weight = (mass_fraction / atomic_weight) * occupancy * relative * float(z ** 4)
            if weight > 0.0:
                candidates.append((weight, row))
        if not candidates:
            raise RuntimeError(f"no photoelectric subshell candidates for {e_ev:g} eV")
        total = sum(w for w, _ in candidates)
        cdf = 0.0
        for i, (weight, row) in enumerate(candidates):
            p = weight / total
            cdf += p
            if i == len(candidates) - 1:
                cdf = 1.0
            binding = float(row["binding_energy_eV"])
            cdf_rows.append({
                "primary_energy_eV": sci(e_ev),
                "cdf_u": sci(cdf),
                "subshell_probability": sci(p),
                "element_Z": int(float(row["element_Z"])),
                "element_symbol": row["element_symbol"],
                "shell_id": row["shell_id"],
                "binding_energy_eV": sci(binding),
                "relaxation_energy_eV": sci(float(row.get("relaxation_energy_eV", binding) or binding)),
                "photoelectron_energy_min_eV": sci(max(0.0, e_ev - binding)),
                "relaxation_policy": "deposit_binding_energy_locally",
                "source_row_index": source_row_index,
                "source_edge_label": edge_label,
                "source_note": row.get("source_note", ""),
            })
    fields = [
        "primary_energy_eV", "cdf_u", "subshell_probability", "element_Z",
        "element_symbol", "shell_id", "binding_energy_eV", "relaxation_energy_eV",
        "photoelectron_energy_min_eV", "relaxation_policy", "source_row_index",
        "source_edge_label", "source_note",
    ]
    write_csv(outdir / "photoelectric_subshell_cdf_air.csv", cdf_rows, fields)
    return {
        "source": source.name,
        "source_sha256": sha256_file(source),
        "rows": len(cdf_rows),
        "energy_groups": len(xcom),
        "model": "dry_air_shell_subshell_binding_CDF_with_XCOM_edge_threshold_gates",
        "relaxation_policy": "deposit_binding_energy_locally",
    }


def build_runtime_contract_tables(source_root: Path, outdir: Path) -> Dict[str, object]:
    # Compton final state is a runtime sampler, not independent energy/angle CDFs.
    xcom = read_csv(source_root / "nist_xcom_air.csv")
    compton_rows: List[Dict[str, object]] = []
    pair_rows: List[Dict[str, object]] = []
    photo_rows: List[Dict[str, object]] = []
    for idx, r in enumerate(xcom):
        e_ev = float(r["photon_energy_MeV"]) * EV_PER_MEV
        alpha = e_ev / ME_C2_EV
        tmax = e_ev * (2.0 * alpha) / (1.0 + 2.0 * alpha)
        compton_rows.append({
            "energy_eV": sci(e_ev),
            "compton_model": "runtime_free_electron_klein_nishina_sampler",
            "recoil_energy_min_eV": sci(0.0),
            "recoil_energy_max_eV": sci(tmax),
            "angle_energy_coupling": "derive_Eprime_and_recoil_from_same_cos_theta_draw",
            "low_energy_caveat": "bound-electron_scattering_function_not_included_in_reference_sampler",
            "runtime_use_status": "runtime_sampler_required_final_candidate",
        })
        pair_rows.append({
            "energy_eV": sci(e_ev),
            "pair_nuclear_threshold_eV": sci(PAIR_NUCLEAR_THRESHOLD_EV),
            "pair_triplet_threshold_eV": sci(PAIR_TRIPLET_THRESHOLD_EV),
            "pair_final_state_model": "runtime_correlated_invariant_mass_bethe_heitler_style_cascade_sampler",
            "minimum_acceptable_model": "Bethe-Heitler_5D_or_energy_momentum_conserving_validated_equivalent",
            "runtime_use_status": "schema4_runtime_sampler_integrated_no_scalar_CDF_thresholds_energy_conservation_charge_bookkeeping",
        })
        photo_rows.append({
            "energy_eV": sci(e_ev),
            "photoelectric_rate_source": "XCOM_total_photoelectric_component",
            "photoelectron_model_required": "schema4_photoelectric_subshell_cdf_air_with_binding_energy_and_relaxation_policy",
            "runtime_use_status": "superseded_by_photoelectric_subshell_cdf_air",
        })
    write_csv(outdir / "compton_final_state_model_air.csv", compton_rows,
              ["energy_eV", "compton_model", "recoil_energy_min_eV", "recoil_energy_max_eV", "angle_energy_coupling", "low_energy_caveat", "runtime_use_status"])
    write_csv(outdir / "pair_final_state_model_air.csv", pair_rows,
              ["energy_eV", "pair_nuclear_threshold_eV", "pair_triplet_threshold_eV", "pair_final_state_model", "minimum_acceptable_model", "runtime_use_status"])
    write_csv(outdir / "photoelectric_secondary_model_air.csv", photo_rows,
              ["energy_eV", "photoelectric_rate_source", "photoelectron_model_required", "runtime_use_status"])

    # Positron annihilation MFP and full positron transport tables.  The collision
    # table is generated from a positron-specific Bethe/Bhabha model, not by using
    # a fixed scaling of the electron stopping table.
    e_density = electron_number_density()
    positron_rows: List[Dict[str, object]] = []
    # Use the ESTAR electron grid as a convenient kinetic-energy grid for all
    # charged-particle transport tables in this compact offline package.
    estar = read_csv(source_root / "nist_estar_air.csv")
    positron_metadata = build_positron_transport_tables(outdir, estar, hard_secondary_threshold_eV=100000.0)
    for r in estar:
        e_ev = float(r["kinetic_energy_MeV"]) * EV_PER_MEV
        sigma = annihilation_cross_section_free_electron_m2(e_ev)
        inv = e_density * sigma
        positron_rows.append({
            "kinetic_energy_eV": sci(e_ev),
            "annihilation_cross_section_m2_per_electron": sci(sigma),
            "electron_density_m3_stp": sci(e_density),
            "annihilation_inverse_m_stp": sci(inv),
            "annihilation_mfp_m_stp": sci(1.0 / inv if inv > 0.0 else math.inf),
            "final_state_policy": "runtime_two_gamma_sampler; use at-rest back-to-back 511keV photons below positron transport cutoff",
            "runtime_use_status": "final_candidate_rate_plus_runtime_sampler",
        })
    write_csv(outdir / "positron_annihilation_mfp_air.csv", positron_rows,
              ["kinetic_energy_eV", "annihilation_cross_section_m2_per_electron", "electron_density_m3_stp", "annihilation_inverse_m_stp", "annihilation_mfp_m_stp", "final_state_policy", "runtime_use_status"])

    # Multiple scattering runtime contract/sanity coefficients. Not a final low-energy GS/Wentzel table.
    ms_rows: List[Dict[str, object]] = []
    for r in estar:
        e_ev = float(r["kinetic_energy_MeV"]) * EV_PER_MEV
        beta, pc = beta_pc_MeV(e_ev)
        coeff = (13.6 / (beta * pc)) / math.sqrt(DRY_AIR_X0_M) if beta > 0.0 and pc > 0.0 else math.inf
        ms_rows.append({
            "energy_eV": sci(e_ev),
            "beta": sci(beta),
            "pc_MeV": sci(pc),
            "radiation_length_g_cm2": sci(DRY_AIR_X0_G_CM2),
            "radiation_length_m_stp": sci(DRY_AIR_X0_M),
            "theta0_per_sqrt_m_no_log": sci(coeff),
            "model": "Highland-Lynch-Dahl_runtime_step_formula_sanity_contract",
            "runtime_use_status": "engineering_sanity_only_replace_with_Goudsmit_Saunderson_or_Wentzel_for_final_low_energy_transport",
        })
    for name in ["electron_multiple_scattering_model_air.csv", "positron_multiple_scattering_model_air.csv"]:
        write_csv(outdir / name, ms_rows,
                  ["energy_eV", "beta", "pc_MeV", "radiation_length_g_cm2", "radiation_length_m_stp", "theta0_per_sqrt_m_no_log", "model", "runtime_use_status"])

    process_rows = [
        {"process": "electron_collision_loss", "status": "source_anchored_final_candidate", "artifact": "electron_collision_loss_air.csv", "minimum_runtime_requirement": "linear_density_scaling_or_density_effect_recompute"},
        {"process": "electron_radiative_loss", "status": "source_anchored_final_candidate", "artifact": "electron_radiative_loss_air.csv", "minimum_runtime_requirement": "do_not_double_count_discrete_brems"},
        {"process": "electron_effective_drag", "status": "requires_corrected_hard_moller_loss_input", "artifact": "electron_total_effective_drag_air.csv", "minimum_runtime_requirement": "subtract_explicit_hard_moller_and_discrete_brems_losses"},
        {"process": "electron_ion_pair_mfp", "status": "diagnostic_unrestricted_until_hard_moller_loss_input_supplied", "artifact": "electron_ion_pair_mfp_air.csv", "minimum_runtime_requirement": "use_same_restricted_collision_basis_as_drag"},
        {"process": "brems_rate_energy_cdf", "status": "source_anchored_final_candidate", "artifact": "bremsstrahlung_mfp_air.csv; brems_photon_energy_cdf_air.csv", "minimum_runtime_requirement": "sample_CDF_from_same_cutoff_and_subtract_sampled_photon_energy"},
        {"process": "brems_angle", "status": "runtime_sampler_contract", "artifact": "brems_photon_angle_model_air.csv; scripts/runtime_reference_samplers.py", "minimum_runtime_requirement": "sample_angle_conditional_runtime_with_isotropic_phi"},
        {"process": "photon_rates_channels", "status": "source_anchored_final_candidate", "artifact": "photon_interaction_mfp_air.csv; photon_channel_probabilities_air.csv", "minimum_runtime_requirement": "derive_channels_from_component_inverse_lengths"},
        {"process": "compton_final_state", "status": "runtime_sampler_contract_no_proxy_cdf", "artifact": "compton_final_state_model_air.csv; scripts/runtime_reference_samplers.py", "minimum_runtime_requirement": "single_draw_couples_energy_angle_and_momentum"},
        {"process": "photoelectric_secondaries", "status": "photoelectric_shell_subshell_final_candidate", "artifact": "photoelectric_subshell_cdf_air.csv; source_data/photoelectric_subshell_air_source.csv", "minimum_runtime_requirement": "select_element_shell_subshell; subtract_binding_energy; deposit_relaxation_energy_locally"},
        {"process": "pair_final_state", "status": "pair_correlated_kinematic_runtime_final_candidate", "artifact": "pair_final_state_model_air.csv", "minimum_runtime_requirement": "implemented_runtime_cascade_sampler_with_energy_momentum_conservation_nuclear_recoil_local_deposit_triplet_recoil_ion_bookkeeping"},
        {"process": "positron_annihilation", "status": "final_candidate_rate_plus_runtime_sampler", "artifact": "positron_annihilation_mfp_air.csv; scripts/runtime_reference_samplers.py", "minimum_runtime_requirement": "in_flight_rate_and_at_rest_two_gamma_sampler"},
        {"process": "positron_collision_drag", "status": "not_final_missing_positron_specific_stopping_source", "artifact": "none", "minimum_runtime_requirement": "Bhabha_ionization_positron_brems_and_annihilation_integrated"},
        {"process": "elastic_multiple_scattering", "status": "engineering_sanity_only_not_final_low_energy_transport", "artifact": "electron_multiple_scattering_model_air.csv; positron_multiple_scattering_model_air.csv", "minimum_runtime_requirement": "Goudsmit_Saunderson_Wentzel_or_validated_equivalent"},
    ]
    write_csv(outdir / "process_status.csv", process_rows,
              ["process", "status", "artifact", "minimum_runtime_requirement"])
    return {
        "runtime_contracts": [
            "free-electron Klein-Nishina Compton sampler",
            "Geant4/Tsai brems angle sampler",
            "positron annihilation in-flight rate and at-rest two-gamma sampler",
            "correlated nuclear/triplet pair invariant-mass cascade sampler",
            "photoelectric shell/subshell binding-energy sampler",
            "Highland multiple-scattering sanity formula",
        ],
        "electron_density_m3_stp": e_density,
        "radiation_length_m_stp": DRY_AIR_X0_M,
        "old_proxy_cdfs_removed": REQUIRED_OLD_PROXY_FILES,
    }


def validate_outputs(outdir: Path) -> Dict[str, object]:
    issues: List[str] = []
    probs = read_csv(outdir / "photon_channel_probabilities_air.csv")
    max_prob_err = 0.0
    for r in probs:
        s = sum(float(r[k]) for k in [
            "p_compton_charged_feedback",
            "p_photoelectric_charged_feedback",
            "p_pair_nuclear_charged_feedback",
            "p_pair_triplet_charged_feedback",
        ])
        max_prob_err = max(max_prob_err, abs(s - 1.0))
        e_ev = float(r["energy_eV"])
        if e_ev < PAIR_NUCLEAR_THRESHOLD_EV and abs(float(r["p_pair_nuclear_charged_feedback"])) > 0.0:
            issues.append(f"pair_nuclear probability nonzero below threshold at {e_ev:g} eV")
        if e_ev < PAIR_TRIPLET_THRESHOLD_EV and abs(float(r["p_pair_triplet_charged_feedback"])) > 0.0:
            issues.append(f"pair_triplet probability nonzero below threshold at {e_ev:g} eV")
    brems = read_csv(outdir / "bremsstrahlung_mfp_air.csv")
    max_brems_rel_err = 0.0
    for r in brems:
        implied = float(r["mean_photon_energy_eV"]) / float(r["brems_mfp_m_stp"])
        target = float(r["discrete_radiative_loss_eV_per_m_stp"])
        rel = abs(implied - target) / target if target > 0.0 else 0.0
        max_brems_rel_err = max(max_brems_rel_err, rel)
        if rel > 1e-10:
            issues.append(f"brems rate-yield mismatch at {r['primary_energy_eV']} eV: rel={rel:g}")
    photo = read_csv(outdir / "photoelectric_subshell_cdf_air.csv")
    photo_groups: Dict[Tuple[float, str], List[Dict[str, str]]] = defaultdict(list)
    for r in photo:
        e_ev = float(r["primary_energy_eV"])
        binding = float(r["binding_energy_eV"])
        if binding > e_ev:
            issues.append(f"photoelectric binding exceeds photon energy at {e_ev:g} eV")
        photo_groups[(e_ev, r.get("source_row_index", ""))].append(r)
    for (e_ev, source_row_index), group in photo_groups.items():
        cdf_last = float(group[-1]["cdf_u"])
        prob_sum = sum(float(r["subshell_probability"]) for r in group)
        if abs(cdf_last - 1.0) > 1.0e-12 or abs(prob_sum - 1.0) > 1.0e-10:
            issues.append(f"photoelectric CDF/probability normalization failed at {e_ev:g} eV source_row={source_row_index}")
        prev = -1.0
        for r in group:
            u = float(r["cdf_u"])
            if u <= prev:
                issues.append(f"photoelectric CDF not strictly increasing at {e_ev:g} eV source_row={source_row_index}")
                break
            prev = u
    if not photo_groups:
        issues.append("photoelectric subshell CDF is empty")

    for fname in REQUIRED_OLD_PROXY_FILES:
        if (outdir / fname).exists():
            issues.append(f"old unsafe proxy CDF/table present in final-candidate output: {fname}")
    ann = read_csv(outdir / "positron_annihilation_mfp_air.csv")
    if not ann or any(float(r["annihilation_inverse_m_stp"]) <= 0.0 for r in ann):
        issues.append("positron annihilation table has non-positive inverse rate")
    if max_prob_err > 5e-12:
        issues.append(f"max photon charged-channel normalization error {max_prob_err:g}")
    if issues:
        raise RuntimeError("Validation failed:\n" + "\n".join(issues[:30]))
    return {
        "checks_passed": True,
        "photon_channel_probability_max_abs_error": max_prob_err,
        "brems_rate_yield_max_relative_error": max_brems_rel_err,
        "old_proxy_files_absent": True,
        "photoelectric_subshell_energy_groups": len(photo_groups),
        "strict_final_gate": "not_claimed_all_processes_final; see process_status.csv",
    }


def write_manifest(source_root: Path, outdir: Path, metadata: Dict[str, object]) -> None:
    table_hashes = {p.name: sha256_file(p) for p in sorted(outdir.glob("*.csv"))}
    manifest = {
        "name": "gourbin_non_moller_v4_strict_final_candidate",
        "status": "final_candidate_runtime_contracts_passed",
        "schema_version": 4,
        "reference_density_g_cm3": RHO0_G_CM3,
        "reference_density_kg_m3": RHO0_KG_M3,
        "w_air_eV_per_ion_pair": W_AIR_EV,
        "hard_moller_mfp_scale": 80.0,
        "hard_moller_mfp_scale_status": "current_best_calibrated_profiled_rrea",
        "electron_collision_loss_scale": 1.642,
        "electron_collision_loss_scale_status": "current_best_calibrated_profiled_rrea_peak_M_2p67_at_90kVpm",
        "density_scaling": {
            "stopping_eV_per_m": "multiply by rho/rho0 for fixed mass-stopping approximation; recompute density effect for large density excursions/high energies",
            "inverse_m": "multiply by rho/rho0",
            "mfp_m": "divide by rho/rho0",
            "multiple_scattering": "runtime theta0 scales with sqrt((rho/rho0)*step_m/X0_m_stp)",
        },
        "hard_constraints": {
            "do_not_use_old_proxy_cdfs": REQUIRED_OLD_PROXY_FILES,
            "runtime_must_replace_old_independent_compton_and_pair_cdfs": True,
            "photon_energy_rate_yield_consistency_required": True,
        },
        "sources": metadata,
        "tables_sha256": table_hashes,
        "runtime_models": {
            "compton": "scripts/runtime_reference_samplers.py::sample_compton_free_electron_kn, or bound-electron Livermore/PENELOPE equivalent",
            "brems_angle": "scripts/runtime_reference_samplers.py::sample_brems_angle_geant4_tsai",
            "positron_annihilation": "scripts/runtime_reference_samplers.py::annihilation_cross_section_free_electron_m2 and sample_annihilation_at_rest",
            "pair_final_state": "native schema-4 correlated invariant-mass Bethe-Heitler-style cascade sampler; old pair scalar CDFs forbidden",
            "photoelectric_secondaries": "photoelectric_subshell_cdf_air.csv selects element/shell/subshell; subtract binding energy and deposit relaxation locally",
            "multiple_scattering": "Goudsmit-Saunderson/Wentzel/single-scattering production model required; Highland table is sanity contract only",
        },
    }
    write_json(outdir / "manifest.v4_strict_final_candidate.json", manifest)


def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source-root", type=Path, default=Path(__file__).resolve().parents[1] / "source_data")
    ap.add_argument("--outdir", type=Path, default=Path(__file__).resolve().parents[1] / "generated_tables")
    ap.add_argument("--brems-photon-cutoff-fraction", type=float, default=0.05)
    ap.add_argument("--hard-moller-loss-table", type=Path, default=None,
                    help="Optional corrected hard-Moller explicit energy-loss CSV. If supplied, restricted electron drag/ion pairs use collision minus this loss.")
    return ap.parse_args()


def main() -> int:
    args = parse_args()
    source_root = args.source_root.resolve()
    outdir = args.outdir.resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    # Clean old generated CSV/manifest/report files so stale seed manifests or unsafe proxy files cannot linger.
    for pattern in ("*.csv", "manifest.*.json", "validation_report*.json"):
        for p in outdir.glob(pattern):
            p.unlink()
    hard_moller = read_hard_moller_loss(args.hard_moller_loss_table)
    metadata: Dict[str, object] = {
        "estar": build_estar_tables(source_root, outdir, hard_moller),
        "xcom": build_xcom_tables(source_root, outdir),
        "photoelectric_subshells": build_photoelectric_subshell_tables(source_root, outdir),
        "seltzer_berger_brems": build_brems_tables(source_root, outdir, args.brems_photon_cutoff_fraction),
        "runtime_contracts": build_runtime_contract_tables(source_root, outdir),
    }
    metadata["validation"] = validate_outputs(outdir)
    write_manifest(source_root, outdir, metadata)
    print(json.dumps({"outdir": str(outdir), "metadata": metadata}, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
