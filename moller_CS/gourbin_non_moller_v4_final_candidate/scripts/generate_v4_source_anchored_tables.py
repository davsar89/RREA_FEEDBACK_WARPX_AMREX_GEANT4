#!/usr/bin/env python3
"""
Generate source-anchored seed tables for the WarpX/Gourbin RREA MC/PIC
non-Moller table upgrade.

This is NOT a complete final non-Moller physics generator. It intentionally
builds only the parts that can be generated from checked-in sources in this
handoff package:

  * ESTAR-derived electron collision/radiative stopping anchors.
  * XCOM-derived photon component inverse lengths and channel probabilities.
  * Seltzer-Berger BREMX-derived brems photon-energy CDF and internally
    consistent brems MFP/loss table for a finite photon-fraction cutoff.

It does not generate final Compton, photoelectric, pair, elastic/multiple-
scattering, or positron-specific physics tables. Those require runtime
samplers and/or additional source data, as described in README.md.

The script uses only the Python standard library for OLIVIA/offline portability.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from collections import defaultdict
from pathlib import Path
from typing import Dict, Iterable, List, Tuple

# Reference dry-air density used by the existing bundle.
RHO0_G_CM3 = 0.00120479
RHO0_KG_M3 = 1.20479
EV_PER_MEV = 1_000_000.0
CM_PER_M = 100.0
XCOM_TO_INV_M = RHO0_G_CM3 * CM_PER_M  # cm^2/g * g/cm^3 * cm/m
ESTAR_TO_EV_PER_M = EV_PER_MEV * CM_PER_M * RHO0_G_CM3
ME_C2_MEV = 0.51099895
NA = 6.02214076e23
MB_TO_M2 = 1.0e-31

# Dry-air mixture used in the Seltzer-Berger reference JSON.
# Weight fractions are used to compute atom densities; atomic weights are in g/mol.
DRY_AIR = {
    6: {"weight_fraction": 0.000124, "atomic_weight_g_mol": 12.011},
    7: {"weight_fraction": 0.755267, "atomic_weight_g_mol": 14.0067},
    8: {"weight_fraction": 0.231781, "atomic_weight_g_mol": 15.999},
    18: {"weight_fraction": 0.012827, "atomic_weight_g_mol": 39.948},
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def read_csv(path: Path) -> List[Dict[str, str]]:
    with path.open("r", newline="") as f:
        return list(csv.DictReader(f))


def write_csv(path: Path, rows: List[Dict[str, object]], fieldnames: List[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for row in rows:
            w.writerow({k: row.get(k, "") for k in fieldnames})


def sci(x: float) -> str:
    if x == "" or x is None:
        return ""
    if isinstance(x, float):
        if not math.isfinite(x):
            return ""
        return f"{x:.12e}"
    return str(x)


def beta2_from_kinetic_mev(t_mev: float) -> float:
    gamma = 1.0 + t_mev / ME_C2_MEV
    return 1.0 - 1.0 / (gamma * gamma)


def trapezoid_integral(xs: List[float], ys: List[float]) -> float:
    if len(xs) != len(ys) or len(xs) < 2:
        return 0.0
    total = 0.0
    for i in range(len(xs) - 1):
        dx = xs[i + 1] - xs[i]
        total += 0.5 * dx * (ys[i] + ys[i + 1])
    return total


def cumulative_trapezoid(xs: List[float], ys: List[float]) -> List[float]:
    out = [0.0]
    total = 0.0
    for i in range(len(xs) - 1):
        dx = xs[i + 1] - xs[i]
        total += 0.5 * dx * (ys[i] + ys[i + 1])
        out.append(total)
    return out


def build_estar_tables(source_root: Path, outdir: Path) -> Dict[str, object]:
    src = source_root / "nist_estar_air.csv"
    rows = read_csv(src)
    coll_rows: List[Dict[str, object]] = []
    rad_rows: List[Dict[str, object]] = []
    total_rows: List[Dict[str, object]] = []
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
            "radiative_loss_total_eV_per_m_stp": sci(rad),
            "total_stopping_loss_eV_per_m_stp": sci(total),
            "csda_range_m_stp": sci(csda_m),
            "note": "ESTAR unrestricted anchor only; subtract explicit hard-Moller and discrete brems losses before runtime drag use.",
        })
    write_csv(outdir / "electron_collision_loss_air.csv", coll_rows,
              ["energy_eV", "kinetic_energy_MeV", "collision_mass_stopping_MeV_cm2_g", "collision_loss_eV_per_m_stp", "density_effect_delta", "source_row_index", "source_file"])
    write_csv(outdir / "electron_radiative_loss_air.csv", rad_rows,
              ["energy_eV", "kinetic_energy_MeV", "radiative_mass_stopping_MeV_cm2_g", "radiative_loss_total_eV_per_m_stp", "radiation_yield", "source_row_index", "source_file"])
    write_csv(outdir / "electron_total_stopping_anchor_air.csv", total_rows,
              ["energy_eV", "kinetic_energy_MeV", "collision_loss_unrestricted_eV_per_m_stp", "radiative_loss_total_eV_per_m_stp", "total_stopping_loss_eV_per_m_stp", "csda_range_m_stp", "note"])
    return {"source": src.name, "rows": len(rows), "sha256": sha256_file(src)}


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
        total_charged = compton + photo + pair_n + pair_e
        total_with_coherent = coherent + total_charged
        # Charged-feedback probabilities exclude coherent scattering by default.
        inv = {"rayleigh": coherent, "compton": compton, "photoelectric": photo, "pair_nuclear": pair_n, "pair_triplet": pair_e}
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
    return {"source": src.name, "rows": len(rows), "sha256": sha256_file(src)}


def atom_number_density_total() -> float:
    total = 0.0
    for v in DRY_AIR.values():
        wf = v["weight_fraction"]
        aw_kg_mol = v["atomic_weight_g_mol"] * 1.0e-3
        total += RHO0_KG_M3 * wf / aw_kg_mol * NA
    return total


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
        # mixture_shape_dcs_arb is the atom-fraction-weighted dσ/dκ in mb/atom.
        d_sigma_d_kappa_mb = float(r["mixture_shape_dcs_arb"])
        d_sigma_d_kappa_m2 = d_sigma_d_kappa_mb * MB_TO_M2
        d_sigma_macro = n_atoms * d_sigma_d_kappa_m2  # m^-1 per unit kappa
        grouped[e_mev].append((kappa, d_sigma_macro))

    mfp_rows: List[Dict[str, object]] = []
    cdf_rows: List[Dict[str, object]] = []
    for e_mev in sorted(grouped):
        pairs = sorted(grouped[e_mev], key=lambda x: x[0])
        kappas = [p[0] for p in pairs]
        y = [p[1] for p in pairs]
        if len(kappas) < 2:
            continue
        number_int = trapezoid_integral(kappas, y)
        energy_int = trapezoid_integral(kappas, [k * yy for k, yy in zip(kappas, y)])
        if number_int <= 0:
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
        for k, c in zip(kappas, cum):
            u = c / total if total > 0 else 0.0
            cdf_rows.append({
                "primary_energy_eV": sci(e_ev),
                "primary_energy_MeV": sci(e_mev),
                "cdf_u": sci(u),
                "photon_fraction": sci(k),
                "photon_energy_eV": sci(k * e_ev),
                "dSigma_dkappa_inverse_m": sci(y[kappas.index(k)]),
            })
        # Force exact endpoint formatting for inverse-CDF consumers.
        if cdf_rows:
            cdf_rows[-len(kappas)]["cdf_u"] = sci(0.0)
            cdf_rows[-1]["cdf_u"] = sci(1.0)
    write_csv(outdir / "bremsstrahlung_mfp_air.csv", mfp_rows,
              ["primary_energy_eV", "primary_energy_MeV", "photon_cutoff_fraction", "photon_cutoff_eV", "brems_inverse_m_stp", "brems_mfp_m_stp", "mean_photon_fraction", "mean_photon_energy_eV", "discrete_radiative_loss_eV_per_m_stp", "source_model"])
    write_csv(outdir / "brems_photon_energy_cdf_air.csv", cdf_rows,
              ["primary_energy_eV", "primary_energy_MeV", "cdf_u", "photon_fraction", "photon_energy_eV", "dSigma_dkappa_inverse_m"])
    return {"source": src.name, "rows": len(rows), "sha256": sha256_file(src), "photon_cutoff_fraction": photon_cutoff_fraction, "energy_groups": len(grouped)}


def validate_outputs(outdir: Path) -> Dict[str, object]:
    issues: List[str] = []
    # Photon channel probabilities sum to one for charged-feedback channels.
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
        if e_ev < 1.0219979e6 and float(r["p_pair_nuclear_charged_feedback"]) != 0.0:
            issues.append(f"pair_nuclear nonzero below threshold at {e_ev:g} eV")
        if e_ev < 2.0439958e6 and float(r["p_pair_triplet_charged_feedback"]) != 0.0:
            issues.append(f"pair_triplet nonzero below threshold at {e_ev:g} eV")
    # Brems consistency: mean photon energy / mfp = tabulated discrete loss.
    brems = read_csv(outdir / "bremsstrahlung_mfp_air.csv")
    max_brems_rel_err = 0.0
    for r in brems:
        implied = float(r["mean_photon_energy_eV"]) / float(r["brems_mfp_m_stp"])
        target = float(r["discrete_radiative_loss_eV_per_m_stp"])
        rel = abs(implied - target) / target if target > 0 else 0.0
        max_brems_rel_err = max(max_brems_rel_err, rel)
        if rel > 1e-10:
            issues.append(f"brems rate-yield mismatch at {r['primary_energy_eV']} eV: rel={rel:g}")
    if max_prob_err > 5e-12:
        issues.append(f"max photon charged-channel normalization error {max_prob_err:g}")
    if issues:
        raise RuntimeError("Validation failed:\n" + "\n".join(issues[:20]))
    return {
        "photon_channel_probability_max_abs_error": max_prob_err,
        "brems_rate_yield_max_relative_error": max_brems_rel_err,
        "checks_passed": True,
    }


def write_manifest(source_root: Path, outdir: Path, metadata: Dict[str, object]) -> None:
    table_hashes = {}
    for p in sorted(outdir.glob("*.csv")):
        table_hashes[p.name] = sha256_file(p)
    manifest = {
        "name": "gourbin_non_moller_v4_source_anchored_seed",
        "status": "seed_not_complete_final_physics",
        "reference_density_g_cm3": RHO0_G_CM3,
        "density_scaling": {
            "stopping_eV_per_m": "multiply by rho/rho0 for fixed mass-stopping approximation",
            "inverse_m": "multiply by rho/rho0",
            "mfp_m": "divide by rho/rho0",
        },
        "scope": {
            "generated": [
                "electron ESTAR stopping anchors",
                "XCOM photon component rates and charged-feedback channel probabilities",
                "Seltzer-Berger finite-kappa brems MFP/CDF with internal rate-yield consistency",
            ],
            "not_generated_final": [
                "restricted electron drag after hard-Moller subtraction",
                "positron-specific stopping/drag/annihilation",
                "Compton correlated final-state sampler",
                "photoelectric shell/subshell secondaries",
                "pair-production correlated final-state sampler",
                "elastic/multiple-scattering transport model",
            ],
        },
        "sources": metadata,
        "tables_sha256": table_hashes,
    }
    with (outdir / "manifest.v4_source_anchored_seed.json").open("w") as f:
        json.dump(manifest, f, indent=2, sort_keys=True)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--source-root", type=Path, default=Path(__file__).resolve().parents[1] / "source_data")
    ap.add_argument("--outdir", type=Path, default=Path(__file__).resolve().parents[1] / "generated_tables")
    ap.add_argument("--brems-photon-cutoff-fraction", type=float, default=0.05,
                    help="Finite reduced photon energy cutoff kappa_min. The checked-in BREMX finite grid starts at 0.05.")
    args = ap.parse_args()

    source_root = args.source_root.resolve()
    outdir = args.outdir.resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    metadata = {
        "estar": build_estar_tables(source_root, outdir),
        "xcom": build_xcom_tables(source_root, outdir),
        "seltzer_berger_brems": build_brems_tables(source_root, outdir, args.brems_photon_cutoff_fraction),
    }
    validation = validate_outputs(outdir)
    metadata["validation"] = validation
    write_manifest(source_root, outdir, metadata)
    print(json.dumps({"outdir": str(outdir), "metadata": metadata}, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
