#!/usr/bin/env python3
"""
Generate dry-air hard Moller (delta-ray / knock-on) mean-free-path tables.

Physics model:
  Integrated Moller cross section for an incident electron of kinetic energy K
  producing a secondary electron with kinetic energy T_sec >= T_cut. The target
  electrons are treated as free and initially at rest, and the lower-energy
  outgoing electron is counted as the secondary, so K must exceed 2*T_cut.

Primary source formulae:
  - Geant4 Physics Reference Manual, electron/positron ionisation, Moller
    total cross section and mean free path.
    https://geant4.web.cern.ch/documentation/pipelines/master/prm_html/PhysicsReferenceManual/electromagnetic/electron_incident/ionisation/eion.html
  - EGSnrc/PIRS-701, section 2.4.3.i, Moller scattering.
    https://nrc-cnrc.github.io/EGSnrc/doc/pirs701-egsnrc.pdf
  - Dry-air density/composition/I-value from NIST STAR material composition.
    https://physics.nist.gov/cgi-bin/Star/compos.pl?matno=104&refer=ap

Outputs are STP/NIST-near-sea-level by default. For density_ratio=rho/rho0,
mean free paths scale as lambda(density_ratio) = lambda_STP / density_ratio.
"""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path
from typing import Iterable, List, Tuple

# Fundamental constants (CODATA exact/standard values where applicable)
AVOGADRO = 6.02214076e23            # mol^-1, exact
ELECTRON_RE_M = 2.8179403262e-15    # m, classical electron radius
ME_C2_EV = 510_998.95069            # eV, electron rest energy

# NIST STAR: Air, dry (near sea level), 20 C, 101325 Pa
# Density = 1.20479E-03 g/cm^3, mean excitation energy I = 85.7 eV.
# Composition by mass fraction: C, N, O, Ar.
AIR_RHO0_KG_M3 = 1.20479
AIR_MEAN_EXCITATION_EV = 85.7
AIR_COMPOSITION: Tuple[Tuple[str, int, float, float], ...] = (
    # symbol, Z, mass fraction, molar mass g/mol
    ("C",  6, 0.000124, 12.011),
    ("N",  7, 0.755267, 14.0067),
    ("O",  8, 0.231781, 15.999),
    ("Ar", 18, 0.012827, 39.948),
)

NO_EVENT_MFP_M = 1.0e99  # finite sentinel for K <= 2*T_cut; easier for C++ table readers than inf


def dry_air_electron_density_m3(rho_kg_m3: float = AIR_RHO0_KG_M3) -> float:
    """Return electron density n_e in m^-3 from mass composition."""
    rho_g_m3 = rho_kg_m3 * 1000.0
    z_over_a = sum(w * z / a_g_mol for _sym, z, w, a_g_mol in AIR_COMPOSITION)
    return rho_g_m3 * AVOGADRO * z_over_a


def gamma_beta_tau(primary_eV: float) -> Tuple[float, float, float]:
    """Return gamma, beta^2, tau=K/(m_e c^2)."""
    tau = primary_eV / ME_C2_EV
    gamma = 1.0 + tau
    beta2 = 1.0 - 1.0 / (gamma * gamma)
    return gamma, beta2, tau


def moller_tail_bracket(primary_eV: float, eps_low: float) -> float:
    """Dimensionless integral bracket from eps_low to 1/2.

    eps_low = T_low / K.  This is the bracket in Geant4's integrated Moller
    cross section, with x replaced by eps_low:

      B(eps) = tau^2/gamma^2*(1/2-eps) + 1/eps - 1/(1-eps)
               - (2 gamma - 1)/gamma^2 * ln((1-eps)/eps)

    B(1/2)=0, B(eps_low)>0 for 0<eps_low<1/2.
    """
    if not (0.0 < eps_low < 0.5):
        return 0.0
    gamma, _beta2, tau = gamma_beta_tau(primary_eV)
    return (
        (tau * tau / (gamma * gamma)) * (0.5 - eps_low)
        + 1.0 / eps_low
        - 1.0 / (1.0 - eps_low)
        - ((2.0 * gamma - 1.0) / (gamma * gamma)) * math.log((1.0 - eps_low) / eps_low)
    )


def moller_sigma_per_target_electron_m2(primary_eV: float, threshold_eV: float) -> float:
    """Integrated Moller cross section per target electron, in m^2.

    Counts explicit secondaries with kinetic energy >= threshold_eV.
    Returns 0 if production is kinematically unavailable.
    """
    if primary_eV <= 2.0 * threshold_eV or threshold_eV <= 0.0:
        return 0.0
    gamma, beta2, tau = gamma_beta_tau(primary_eV)
    if beta2 <= 0.0 or tau <= 0.0:
        return 0.0
    x = threshold_eV / primary_eV
    bracket = moller_tail_bracket(primary_eV, x)
    if bracket <= 0.0:
        return 0.0
    return (2.0 * math.pi * ELECTRON_RE_M * ELECTRON_RE_M / (beta2 * tau)) * bracket


def hard_moller_mfp_m(primary_eV: float, threshold_eV: float, density_ratio: float = 1.0) -> float:
    """Mean free path in dry air, meters, for density_ratio=rho/rho0."""
    sigma_e = moller_sigma_per_target_electron_m2(primary_eV, threshold_eV)
    if sigma_e <= 0.0 or density_ratio <= 0.0:
        return NO_EVENT_MFP_M
    ne = dry_air_electron_density_m3(AIR_RHO0_KG_M3) * density_ratio
    return 1.0 / (ne * sigma_e)


def logspace(start: float, stop: float, n: int) -> List[float]:
    if n <= 1:
        return [start]
    l0 = math.log10(start)
    l1 = math.log10(stop)
    return [10.0 ** (l0 + (l1 - l0) * i / (n - 1)) for i in range(n)]


def energy_grid(threshold_eV: float, points_per_decade: int = 24) -> List[float]:
    """Primary kinetic-energy grid from 1 keV to 10 GeV with threshold breakpoints."""
    e_min, e_max = 1.0e3, 1.0e10
    n = int(points_per_decade * (math.log10(e_max) - math.log10(e_min))) + 1
    values = set(logspace(e_min, e_max, n))
    # Useful exact breakpoints and near-threshold points for interpolation.
    for p in range(3, 11):
        values.add(10.0 ** p)
        values.add(2.0 * 10.0 ** p)
        values.add(5.0 * 10.0 ** p)
    for factor in (1.0, 1.000001, 1.001, 1.01, 1.1, 2.0, 5.0, 10.0):
        e = 2.0 * threshold_eV * factor
        if e_min <= e <= e_max:
            values.add(e)
    return sorted(v for v in values if e_min <= v <= e_max)


def safe_label(threshold_eV: float) -> str:
    if abs(threshold_eV - 1.0e3) < 1e-9:
        return "T1keV"
    if abs(threshold_eV - 1.0e4) < 1e-9:
        return "T10keV"
    if abs(threshold_eV - 1.0e5) < 1e-9:
        return "T100keV"
    if abs(threshold_eV - 1.0e6) < 1e-9:
        return "T1MeV"
    return f"T{threshold_eV:.6g}eV".replace("+", "").replace(".", "p")


def write_mfp_csv(path: Path, threshold_eV: float, density_ratio: float, points_per_decade: int) -> None:
    rows = energy_grid(threshold_eV, points_per_decade)
    with path.open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["energy_eV", "hard_moller_mfp_m"])
        for energy in rows:
            writer.writerow([f"{energy:.10e}", f"{hard_moller_mfp_m(energy, threshold_eV, density_ratio):.10e}"])


def secondary_grid(threshold_eV: float, tmax_eV: float, n: int) -> List[float]:
    """Log-spaced secondary kinetic-energy grid from threshold to tmax=K/2."""
    if tmax_eV <= threshold_eV:
        return []
    if n < 2:
        return [threshold_eV, tmax_eV]
    vals = logspace(threshold_eV, tmax_eV, n)
    vals[0] = threshold_eV
    vals[-1] = tmax_eV
    return vals


def moller_secondary_cdf(primary_eV: float, threshold_eV: float, secondary_eV: float) -> float:
    """CDF P(T_sec <= secondary_eV | T_sec >= threshold_eV), exact integral."""
    if primary_eV <= 2.0 * threshold_eV:
        return float("nan")
    tmax = 0.5 * primary_eV
    if secondary_eV <= threshold_eV:
        return 0.0
    if secondary_eV >= tmax:
        return 1.0
    x0 = threshold_eV / primary_eV
    x = secondary_eV / primary_eV
    total = moller_tail_bracket(primary_eV, x0)
    if total <= 0.0:
        return float("nan")
    tail = moller_tail_bracket(primary_eV, x)
    cdf = (total - tail) / total
    # Roundoff guard.
    if cdf < 0.0 and cdf > -1e-14:
        cdf = 0.0
    if cdf > 1.0 and cdf < 1.0 + 1e-14:
        cdf = 1.0
    return cdf


def write_cdf_csv(path: Path, threshold_eV: float, points_per_decade: int, cdf_bins: int) -> None:
    primaries = [e for e in energy_grid(threshold_eV, points_per_decade) if e > 2.0 * threshold_eV * (1.0 + 1e-12)]
    with path.open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["primary_energy_eV", "secondary_energy_eV", "cdf"])
        for primary in primaries:
            tmax = 0.5 * primary
            for sec in secondary_grid(threshold_eV, tmax, cdf_bins):
                cdf = moller_secondary_cdf(primary, threshold_eV, sec)
                writer.writerow([f"{primary:.10e}", f"{sec:.10e}", f"{cdf:.10e}"])


def write_metadata(path: Path, thresholds: Iterable[float], density_ratio: float) -> None:
    ne0 = dry_air_electron_density_m3(AIR_RHO0_KG_M3)
    with path.open("w") as f:
        f.write("Dry-air hard Moller / knock-on electron production tables\n")
        f.write(f"rho0_kg_m3 = {AIR_RHO0_KG_M3:.8g}\n")
        f.write(f"electron_density_STP_m^-3 = {ne0:.10e}\n")
        f.write(f"mean_excitation_energy_eV = {AIR_MEAN_EXCITATION_EV:.8g}  # not used in hard Moller sigma; validates T_cut >> I\n")
        f.write(f"density_ratio_written = {density_ratio:.8g}\n")
        f.write("density_scaling: mfp(density_ratio) = mfp_STP / density_ratio\n")
        f.write("no_event_mfp_m = 1.0e99 for K <= 2*T_cut\n")
        f.write("thresholds_eV = " + ", ".join(f"{t:.10g}" for t in thresholds) + "\n")
        f.write("air_composition_mass_fractions = " + ", ".join(f"{sym}:{w}" for sym, _z, w, _a in AIR_COMPOSITION) + "\n")


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate hard-Moller mean-free-path tables for dry air.")
    parser.add_argument("--output-dir", default=".", help="Directory for CSV outputs.")
    parser.add_argument("--threshold-eV", type=float, action="append",
                        help="Secondary kinetic threshold. May be repeated. Default: 1keV,10keV,100keV,1MeV.")
    parser.add_argument("--density-ratio", type=float, default=1.0,
                        help="rho/rho0 for the written MFP values. Default 1.0 (STP/NIST dry air).")
    parser.add_argument("--points-per-decade", type=int, default=24,
                        help="Log-grid resolution for primary energies.")
    parser.add_argument("--make-cdf", action="store_true",
                        help="Also write electron_moller_secondary_cdf_air.csv for the first threshold.")
    parser.add_argument("--cdf-bins", type=int, default=256,
                        help="Secondary-energy grid points per primary energy for CDF table.")
    args = parser.parse_args()

    outdir = Path(args.output_dir)
    outdir.mkdir(parents=True, exist_ok=True)
    thresholds = args.threshold_eV if args.threshold_eV else [1.0e3, 1.0e4, 1.0e5, 1.0e6]

    for tcut in thresholds:
        label = safe_label(tcut)
        path = outdir / f"electron_hard_moller_mfp_air_{label}.csv"
        write_mfp_csv(path, tcut, args.density_ratio, args.points_per_decade)
        print(f"wrote {path}  (T_cut={tcut:g} eV, density_ratio={args.density_ratio:g})")

    # Historical/simulation default name: copy/generate for the first threshold.
    default_path = outdir / "electron_hard_moller_mfp_air.csv"
    write_mfp_csv(default_path, thresholds[0], args.density_ratio, args.points_per_decade)
    print(f"wrote {default_path}  (default T_cut={thresholds[0]:g} eV)")

    if args.make_cdf:
        cdf_path = outdir / "electron_moller_secondary_cdf_air.csv"
        write_cdf_csv(cdf_path, thresholds[0], args.points_per_decade, args.cdf_bins)
        print(f"wrote {cdf_path}  (default T_cut={thresholds[0]:g} eV)")

    metadata_path = outdir / "electron_hard_moller_mfp_air_metadata.txt"
    write_metadata(metadata_path, thresholds, args.density_ratio)
    print(f"wrote {metadata_path}")


if __name__ == "__main__":
    main()
