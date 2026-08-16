#!/usr/bin/env python3
"""Check the low-energy fluid closure's constants against published swarm data.

The frozen transport bundle has an independent-reference closure (the
closed-form/holdout checks in RreaScatteringSamplerSmoke.cpp).  The fluid
closure had none: `attachment_nu3_stp_s` and
`electron_reduced_mobility_stp_m2_per_vs` were literature-sourced in a comment
and never re-checked against the literature.  This is that check.

Two classes of number live here and they are NOT equal in status:

  REFERENCE  published values, cited, taken as true (Chanin/Phelps/Biondi,
             de Urquijo et al., Dwyer & Cummer).  Edit only to correct a
             citation.
  DERIVED    this repo's arithmetic on top of them.  Every one is recomputed
             on each run and must be re-checked before being quoted forward.

ATTRIBUTION CORRECTION (2026-08-16, external review): J. Phys. D 57, 125205
(2024) was previously misattributed here to "Dujko et al.".  The paper is by
J. de Urquijo, O. Gonzalez-Magana, E. Basurto and A. M. Juarez (DOI
10.1088/1361-6463/ad164a), verified against the publisher record.  The same
correction retired two derived claims this file used to make:

  1. "Measured mobility coverage begins at 36 Td."  Wrong for this source:
     its dry-air Table 2 reports measured FLUX drift velocities down to 3 Td,
     directly covering this run's 3-18 Td operating band.  The Korolov (bulk,
     36+ Td), Roznerski & Leja (TOF, 50+ Td) and Dutton (mixed provenance)
     datasets are kept below as labeled cross-checks, not as the anchor.
  2. "Attachment is up to ~9x stronger at 3 Td."  That compared the
     eta/N^2 COEFFICIENT (which is 8.7x its 18 Td value at 3 Td).  The
     temporal attachment FREQUENCY is nu3 ~ W_F * eta/N^2 * N^2, and W_F
     falls toward low E/N, so the frequency ratio is only ~3.1x (vs 18 Td)
     and ~2.6x relative to the shipped constant.

The primary verdict (`constant_nu3_refuted`) is deliberately DRIFT-VELOCITY
FREE: it needs only the measured eta/N^2 table plus monotonicity of w(E/N).

Usage:
    python scripts/verify_fluid_closure_anchors.py
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import rrea_profiled_atmosphere as atmosphere  # noqa: E402

REPO = Path(__file__).resolve().parent.parent

# --------------------------------------------------------------------------
# REFERENCE -- published, cited, taken as true.
# --------------------------------------------------------------------------

# Chanin, Phelps & Biondi, Phys. Rev. 128, 219 (1962).  Three-body attachment
# to O2 vs mean electron energy.  k3 RISES to a maximum then decreases.
CPB_K3_THERMAL_300K_CM6_S = 2.8e-30
CPB_K3_PEAK_CM6_S = 5.0e-30
CPB_K3_PEAK_MEAN_ENERGY_EV = 0.09

# de Urquijo, Gonzalez-Magana, Basurto & Juarez, J. Phys. D 57, 125205
# (2024), DOI 10.1088/1361-6463/ad164a.  Pulsed-Townsend measurements at room
# temperature; dry-air (0% H2O) columns of Table 2 (flux drift velocity W_F,
# ~1-1.5% uncertainty) and Table 5 (density-squared-normalized three-body
# attachment coefficient eta/N^2, 6-10% for dry air).  The paper defines the
# three-body rate coefficient as k3 = W_F * eta/N^2.
#
# W_F is the FLUX drift velocity, which is the correct velocity for the
# number-flux/conductivity closure this repo runs, and it is MEASURED down to
# 3 Td.  The raw low-field attachment nodes (3.3-4.5 Td) are nonmonotonic;
# that scatter is real measurement structure and is kept as printed.
DE_URQUIJO_DRY_AIR = (
    # E/N [Td], W_F [1e5 cm/s], eta/N^2 [1e-39 cm^5]
    (3.0, 10.9, 50.30),
    (3.3, 11.2, 65.70),
    (3.6, 11.8, 63.80),
    (4.0, 12.4, 38.40),
    (4.5, 13.0, 56.90),
    (5.0, 13.6, 26.40),
    (5.5, 14.3, 30.50),
    (6.0, 15.0, 20.20),
    (6.5, 15.6, 24.30),
    (7.0, 16.3, 16.40),
    (8.0, 17.5, 13.60),
    (9.0, 18.9, 12.20),
    (10.0, 20.1, 10.30),
    (12.0, 22.8, 8.62),
    (14.0, 25.3, 7.07),
    (16.0, 27.8, 6.81),
    (18.0, 30.2, 5.79),
    (20.0, 32.6, 5.08),
    (23.0, 36.1, 4.51),
    (26.0, 39.4, 4.16),
    (30.0, 43.7, 3.54),
)
# Same paper: two-body (dissociative) attachment takes over above this band.
DE_URQUIJO_TWO_BODY_TAKEOVER_TD = (35.0, 40.0)
# The E/N row the shipped field-independent pair numerically reproduces (the
# Tier-0 re-anchor was derived over 10-18 Td from Dutton drift data, and in
# flux terms it landed on the 10 Td row).
DE_URQUIJO_ANCHOR_ROW_TD = 10.0

# Dwyer & Cummer, JGR Space Physics 118, 3769 (2013) -- the reference
# calculation for this exact observable.  Sec 5.1 para 23: "At TGF altitudes,
# tau is on the order of 1 us."  Para 55 quotes n = 0.23 at 13 km.
DC_TAU_ATTACHMENT_S = 1.0e-6
DC_TAU_ORDER_OF_BRACKET_S = (0.5e-6, 2.0e-6)
DC_QUOTED_AT_DENSITY_RATIO = 0.23

# Korolov, Vass & Donko, J. Phys. D 49, 415203 (2016), Table A1: MEASURED
# BULK electron drift velocity in SYNTHETIC AIR at 293 K, scanning drift tube
# under time-of-flight conditions.  (E/N in Td, W in 1e4 m s^-1), as printed.
# Measurements start at 36 Td, so this dataset cannot carry the 3-18 Td
# operating band; it anchors the 100 Td endpoint of Line C and locates where
# the SUPERSEDED mobility belonged.  Bulk W is not the flux W the conductivity
# closure needs; below ~125 Td the two definitions measurably diverge.
KOROLOV_W_SYNTHETIC_AIR_293K = (
    (36.01, 5.40), (43.81, 6.10), (57.54, 7.35), (70.39, 8.40),
    (78.99, 9.50), (94.89, 11.0), (107.6, 12.3), (124.9, 14.2),
    (143.3, 15.6), (177.1, 18.7), (209.8, 22.0), (245.9, 26.0),
    (325.3, 31.4), (403.3, 37.5), (510.5, 43.9), (528.6, 42.3),
    (614.6, 52.8), (781.1, 63.7), (996.5, 76.1), (1260.0, 87.4),
    (1459.0, 98.0), (1889.0, 125.0),
)
KOROLOV_W_UNIT_M_S = 1.0e4
KOROLOV_MEASURED_RANGE_TD = (36.01, 1889.0)

# Roznerski & Leja, J. Phys. D 17, 279 (1984), Table 1, AIR column, in
# 1e4 m/s.  Bradbury-Nielsen time-of-flight, dry air (H2O < 10 ppm,
# CO2 < 1 ppm), 293-296 K.  NOTE: the abstract quotes a range reaching three
# decades below this, but TABLE 1 IS ONLY E/N >= 50 Td -- air under 27.5 Td
# appears in their figure 3 as plotted points, never tabulated, so it cannot
# be transcribed from this paper at all.
ROZNERSKI_LEJA_W_AIR = (
    (50.0, 8.725), (75.0, 11.82), (100.0, 13.24), (125.0, 14.12),
    (150.0, 16.32), (175.0, 18.99), (200.0, 21.52), (250.0, 25.71),
    (300.0, 31.65), (400.0, 39.60),
)

# Dutton, J. Phys. Chem. Ref. Data 4, 577 (1975) -- the swarm compilation.
# Table 1.31, air, W in 1e5 m/s (printed as 1e7 cm/s); E/N printed as
# 1e-17 V cm^2, which is numerically Td.
# PROVENANCE PER ROW MATTERS AND IS CARRIED: 'T' = Heylen 1962, a THEORETICAL
# Boltzmann solution; 'E' = experiment (Frommhold 1964 / Ryzko 1965).  Every
# row in the 10-25 Td band -- exactly this run's operating band -- is 'T'.
# Dutton's first EXPERIMENTAL air point in this table is 26.42 Td.
DUTTON_W_AIR = (
    (9.98, 0.222, "T"), (11.51, 0.244, "T"), (12.76, 0.264, "T"),
    (13.87, 0.283, "T"), (15.42, 0.31, "T"), (16.94, 0.34, "T"),
    (18.58, 0.37, "T"), (20.18, 0.40, "T"), (22.18, 0.43, "T"),
    (24.04, 0.46, "T"), (26.42, 0.50, "E"), (29.38, 0.54, "T"),
    (33.4, 0.60, "T"), (36.3, 0.64, "T"), (39.8, 0.69, "T"),
    (43.3, 0.73, "T"), (47.5, 0.78, "T"), (52.8, 0.86, "T"),
    (56.6, 0.90, "T"), (62.2, 0.97, "T"), (67.6, 1.04, "T"),
    (75.0, 1.12, "T"), (82.4, 1.20, "T"), (90.6, 1.28, "T"),
    (103.0, 1.40, "T"), (106.3, 1.25, "E"), (114.2, 1.30, "E"),
    (122.1, 1.31, "E"), (137.2, 1.51, "E"), (152.2, 1.67, "E"),
    (183.1, 1.94, "E"),
)
# Dutton Table 1.32, air, W_M in 1e5 m/s.  ALL EXPERIMENTAL (Townsend 1913,
# Huxley 1949) and it DOES cover 10-19 Td.  W_M is the magnetic-deflection
# drift velocity, which is not identical to a time-of-flight W -- that is the
# caveat that kept this from being a drop-in anchor.
DUTTON_WM_AIR = (
    (10.02, 0.231), (10.80, 0.227), (11.81, 0.295), (12.67, 0.256),
    (13.45, 0.288), (14.51, 0.302), (16.20, 0.32), (16.99, 0.32),
    (17.81, 0.38), (18.36, 0.36), (19.15, 0.36), (23.52, 0.47),
    (24.75, 0.44), (29.52, 0.55), (30.1, 0.53), (32.1, 0.55),
    (33.2, 0.56), (44.3, 0.73), (49.1, 0.77), (59.2, 0.89),
)
DUTTON_W_UNIT_M_S = 1.0e5

# The SUPERSEDED mobility, kept ONLY so Line F can still say what was refuted
# and where that value actually belonged.  This is history, not configuration:
# the shipped constants are read from config/rrea_defaults.json and are never
# transcribed into this file (the test enforces that against whatever is
# currently shipped, so re-shipping this number would be caught).
HISTORICAL_MU_E_M2_PER_VS = 0.05
# The band the local log-log slope is read over: the lowest measured decade of
# the Korolov table, nearest this run's operating point.
KOROLOV_SLOPE_BAND_TD = (36.01, 143.3)

LOSCHMIDT_CM3 = 2.6868e19
LOSCHMIDT_M3 = 2.6868e25
AIR_MEAN_MOLECULAR_MASS_KG = 4.809e-26
TOWNSEND_V_M2 = 1.0e-21


# --------------------------------------------------------------------------
# DERIVED -- unit-explicit conversions from the de Urquijo dry-air columns.
#
#   W_F                 cm/s     (printed unit 1e5 cm/s)
#   eta/N^2             cm^5     (printed unit 1e-39 cm^5)
#   k3 = W_F * eta/N^2  cm^6/s
#   N0^2                cm^-6
#   nu3_ref = k3*N0^2   s^-1     (frequency at the reference density N0)
#   K0 = W_F/(E/N * N0) m^2/V/s  (reduced flux mobility at N0)
# --------------------------------------------------------------------------


def derived_coefficients(
    en_td: float,
    w_units_1e5_cm_s: float,
    eta_over_n2_units_1e39_cm5: float,
) -> tuple[float, float, float]:
    """DERIVED: (K0 [m^2/V/s], k3 [cm^6/s], nu3_ref [1/s]) from printed rows."""
    if not (en_td > 0.0):
        raise ValueError("E/N must be positive")
    w_cm_s = w_units_1e5_cm_s * 1.0e5
    w_m_s = w_cm_s * 1.0e-2
    eta_over_n2_cm5 = eta_over_n2_units_1e39_cm5 * 1.0e-39
    k0_m2_per_v_s = w_m_s / (en_td * TOWNSEND_V_M2 * LOSCHMIDT_M3)
    k3_cm6_per_s = w_cm_s * eta_over_n2_cm5
    nu3_ref_s = k3_cm6_per_s * LOSCHMIDT_CM3**2
    return k0_m2_per_v_s, k3_cm6_per_s, nu3_ref_s


def de_urquijo_row(en_td: float) -> tuple[float, float, float]:
    """DERIVED at an exact table node: (K0, k3, nu3_ref)."""
    for td, w_u, eta_u in DE_URQUIJO_DRY_AIR:
        if td == en_td:
            return derived_coefficients(td, w_u, eta_u)
    raise KeyError(f"{en_td} Td is not a de Urquijo dry-air node")


def _loglog_interp(pairs: list[tuple[float, float]], x: float):
    """DERIVED: log-log interpolation inside a positive dataset, else None."""
    for (x_a, y_a), (x_b, y_b) in zip(pairs, pairs[1:]):
        if x_a <= x <= x_b:
            frac = (math.log(x) - math.log(x_a)) / (math.log(x_b) - math.log(x_a))
            return math.exp(math.log(y_a) + frac * (math.log(y_b) - math.log(y_a)))
    return None


def de_urquijo_k0(en_td: float):
    """DERIVED: measured reduced FLUX mobility K0(E/N), 3-30 Td, else None."""
    pairs = [(td, derived_coefficients(td, w_u, eta_u)[0])
             for td, w_u, eta_u in DE_URQUIJO_DRY_AIR]
    return _loglog_interp(pairs, en_td)


def de_urquijo_nu3_ref(en_td: float):
    """DERIVED: measured nu3 at the reference density, 3-30 Td, else None."""
    pairs = [(td, derived_coefficients(td, w_u, eta_u)[2])
             for td, w_u, eta_u in DE_URQUIJO_DRY_AIR]
    return _loglog_interp(pairs, en_td)


def de_urquijo_w_pairs_m_s() -> list[tuple[float, float]]:
    return [(td, w_u * 1.0e5 * 1.0e-2) for td, w_u, _ in DE_URQUIJO_DRY_AIR]


def de_urquijo_eta_rows() -> tuple[tuple[float, float], ...]:
    """(E/N [Td], eta/N^2 [1e-39 cm^5]) rows, for the eta-only arguments."""
    return tuple((td, eta_u) for td, _, eta_u in DE_URQUIJO_DRY_AIR)


def measured_w_m_s(e_over_n_td: float) -> float:
    """DERIVED from MEASURED data: log-log interpolation of Korolov Table A1.

    Outside the measured range this is an extrapolation on the endpoint slope;
    callers that can be handed a value below 36 Td must check
    `is_extrapolated` and label the result.  (For the 3-30 Td band itself the
    de Urquijo FLUX velocities above are measured and preferred.)
    """
    pts = [(td, w * KOROLOV_W_UNIT_M_S) for td, w in KOROLOV_W_SYNTHETIC_AIR_293K]
    inside = _loglog_interp(pts, e_over_n_td)
    if inside is not None:
        return inside
    (td_a, w_a), (td_b, w_b) = (
        (pts[0], pts[1]) if e_over_n_td < pts[0][0] else (pts[-2], pts[-1]))
    slope = (math.log(w_b) - math.log(w_a)) / (math.log(td_b) - math.log(td_a))
    return math.exp(math.log(w_a)
                    + slope * (math.log(e_over_n_td) - math.log(td_a)))


def is_extrapolated(e_over_n_td: float) -> bool:
    """True when `e_over_n_td` falls outside the MEASURED Korolov table."""
    lo, hi = KOROLOV_MEASURED_RANGE_TD
    return not (lo <= e_over_n_td <= hi)


def measured_w_exponent(band_td: tuple[float, float] = KOROLOV_SLOPE_BAND_TD) -> float:
    """DERIVED: log-log slope p of the MEASURED W(E/N) over `band_td`."""
    lo, hi = band_td
    return ((math.log(measured_w_m_s(hi)) - math.log(measured_w_m_s(lo)))
            / (math.log(hi) - math.log(lo)))


def reduced_mobility_stp_at(e_over_n_td: float) -> float:
    """DERIVED: mu at STP density implied by the MEASURED Korolov W.

    The engine holds mu*N fixed (LowEnergyFluidFaceTransport.cpp divides the
    shipped reduced mobility by the density ratio), so the shipped constant is
    exactly mu*N / N_Loschmidt, and mu*N = W / (E/N).
    """
    return (measured_w_m_s(e_over_n_td)
            / (e_over_n_td * TOWNSEND_V_M2 * LOSCHMIDT_M3))


def invert_reduced_mobility_td(mu_stp: float) -> tuple[float, bool]:
    """DERIVED: the E/N at which MEASURED Korolov mu*N equals the value.

    Returns (E/N in Td, bracketed_inside_measured_data).  mu falls with E/N
    across the measured band, so the crossing is unique where it exists.
    """
    pts = [(td, reduced_mobility_stp_at(td))
           for td, _ in KOROLOV_W_SYNTHETIC_AIR_293K]
    for (td_a, mu_a), (td_b, mu_b) in zip(pts, pts[1:]):
        if (mu_a - mu_stp) * (mu_b - mu_stp) <= 0.0 and mu_a != mu_b:
            frac = ((math.log(mu_stp) - math.log(mu_a))
                    / (math.log(mu_b) - math.log(mu_a)))
            return math.exp(math.log(td_a)
                            + frac * (math.log(td_b) - math.log(td_a))), True
    return float("nan"), False


def korolov_pairs_m_s() -> list[tuple[float, float]]:
    return [(td, w * KOROLOV_W_UNIT_M_S) for td, w in KOROLOV_W_SYNTHETIC_AIR_293K]


def roznerski_pairs_m_s() -> list[tuple[float, float]]:
    return [(td, w * KOROLOV_W_UNIT_M_S) for td, w in ROZNERSKI_LEJA_W_AIR]


def dutton_w_pairs_m_s() -> list[tuple[float, float]]:
    return [(td, w * DUTTON_W_UNIT_M_S) for td, w, _ in DUTTON_W_AIR]


def dutton_wm_pairs_m_s() -> list[tuple[float, float]]:
    return [(td, w * DUTTON_W_UNIT_M_S) for td, w in DUTTON_WM_AIR]


def invert_any(pairs_m_s: list[tuple[float, float]], mu_stp: float) -> float:
    """DERIVED: the E/N at which an arbitrary (E/N, W) dataset reaches mu_stp."""
    pts = [(td, w / (td * TOWNSEND_V_M2 * LOSCHMIDT_M3)) for td, w in pairs_m_s]
    for (td_a, mu_a), (td_b, mu_b) in zip(pts, pts[1:]):
        if (mu_a - mu_stp) * (mu_b - mu_stp) <= 0.0 and mu_a != mu_b:
            frac = ((math.log(mu_stp) - math.log(mu_a))
                    / (math.log(mu_b) - math.log(mu_a)))
            return math.exp(math.log(td_a)
                            + frac * (math.log(td_b) - math.log(td_a)))
    return float("nan")


def interp_pairs(pairs_m_s: list[tuple[float, float]], e_over_n_td: float):
    """DERIVED: log-log interpolation inside a dataset, or None if outside."""
    return _loglog_interp(pairs_m_s, e_over_n_td)


# DERIVED, but from MEASURED data rather than assumption.  These two names
# are the sensitivity axis of Line C(ii); Phase 1b replaced their values with
# the Korolov table above and kept the names so the scan and its test still
# read the same.
W_AIR_AT_100TD_M_S = measured_w_m_s(100.0)
W_SUBLINEAR_EXPONENT = measured_w_exponent()


def code_constants() -> dict[str, float]:
    """The values actually shipped, read from the single source."""
    defaults = json.loads(
        (REPO / "config" / "rrea_defaults.json").read_text(encoding="utf-8")
    )
    capture = defaults["capture_defaults"]
    profile = defaults["run_profiles"]["e125_200us_10km"]
    return {
        "nu3_stp_s": float(capture["attachment_nu3_stp_s"]),
        "nu2_stp_s": float(capture["attachment_nu2_stp_s"]),
        "mu_e_reduced_stp": float(capture["electron_reduced_mobility_stp_m2_per_vs"]),
        "e0_v_per_m": float(profile["e0_kv_per_m"]) * 1.0e3,
    }


def reduced_field_td(altitude_m: float, e0_v_per_m: float) -> tuple[float, float, float]:
    """DERIVED: (E in V/m, N in m^-3, E/N in Td) from the repo's own profiles."""
    field = atmosphere.load_field_profile()
    density = atmosphere.load_air_density_profile()
    e_v_per_m = atmosphere.profiled_abs_field_v_per_m(field, e0_v_per_m, altitude_m)
    n_m3 = density.interpolate(altitude_m) / AIR_MEAN_MOLECULAR_MASS_KG
    return e_v_per_m, n_m3, (e_v_per_m / n_m3) / TOWNSEND_V_M2


def required_drift_velocity_m_s(nu3_stp_s: float) -> list[tuple[float, float, float]]:
    """DERIVED: w that each E/N would need for a CONSTANT nu3 to be correct.

    The code asserts nu/N^2 = nu3(STP)/N0^2 at every E/N.  de Urquijo measures
    eta/N^2, and nu/N^2 = w * eta/N^2.  So a constant nu3 pins w exactly.
    """
    k_eff = nu3_stp_s / LOSCHMIDT_CM3**2  # cm^6/s
    out = []
    for e_over_n_td, eta39 in de_urquijo_eta_rows():
        w_cm_s = k_eff / (eta39 * 1.0e-39)
        out.append((e_over_n_td, eta39, w_cm_s / 100.0))
    return out


def plausible_drift_velocity_m_s(e_over_n_td: float, exponent: float) -> float:
    """DERIVED, and the sensitivity axis: w anchored at 100 Td, sublinear."""
    return W_AIR_AT_100TD_M_S * (e_over_n_td / 100.0) ** exponent


def main() -> int:
    code = code_constants()
    lines: list[str] = []
    emit = lines.append

    emit("REFERENCE values are trusted; DERIVED values are this repo's own")
    emit("arithmetic and must be re-checked before being quoted forward.")
    emit("")

    # ---- operating point -------------------------------------------------
    emit("== DERIVED: operating point ==")
    peak_td = 0.0
    for alt_km in (12.0, 12.2, 12.4, 12.5, 12.7, 13.0):
        e_v, n_m3, td = reduced_field_td(alt_km * 1.0e3, code["e0_v_per_m"])
        peak_td = max(peak_td, td)
        emit(f"  {alt_km:5.1f} km   E = {e_v/1e3:6.1f} kV/m   "
             f"N = {n_m3:.3e} m^-3   E/N = {td:5.1f} Td")
    emit(f"  peak E/N over the source layer: {peak_td:.1f} Td")
    emit("")

    # ---- Line A: is the shipped constant the THERMAL value? --------------
    emit("== Line A: is nu3 anchored at zero field? ==")
    k3_implied = code["nu3_stp_s"] / (0.21 * LOSCHMIDT_CM3) ** 2
    emit(f"  REFERENCE  CPB thermal k3 (300 K)      = {CPB_K3_THERMAL_300K_CM6_S:.2e} cm^6/s")
    emit(f"  DERIVED    k3 implied by shipped nu3   = {k3_implied:.2e} cm^6/s"
         "   (O2 third body)")
    emit(f"  DERIVED    ratio                       = "
         f"{k3_implied/CPB_K3_THERMAL_300K_CM6_S:.2f}x")
    anchored_thermal = 0.5 < k3_implied / CPB_K3_THERMAL_300K_CM6_S < 2.0
    emit(f"  VERDICT: shipped constant is still the thermal value: "
         f"{anchored_thermal}")
    emit("           (False is the CORRECT post-re-anchor answer; True would")
    emit("            mean the zero-field constant had come back)")
    emit("")

    # ---- Line B: does k3 depend on energy at all? ------------------------
    emit("== Line B: energy dependence exists (CPB) ==")
    emit(f"  REFERENCE  k3 peaks at {CPB_K3_PEAK_CM6_S:.1e} cm^6/s at "
         f"{CPB_K3_PEAK_MEAN_ENERGY_EV} eV, then decreases")
    emit(f"  REFERENCE  peak/thermal = "
         f"{CPB_K3_PEAK_CM6_S/CPB_K3_THERMAL_300K_CM6_S:.2f}x  -- so k3 first RISES")
    emit("  NOTE: CPB alone does NOT support a large drop by ~0.7 eV; the")
    emit("        magnitude comes from de Urquijo below, not from CPB.")
    emit("")

    # ---- Line C(i): the drift-velocity-FREE refutation -------------------
    # Deliberately evaluated against the THERMAL anchor implied by CPB, not
    # against whatever is shipped.  That keeps this a permanent statement of
    # physics -- "a zero-field-anchored constant nu3 is impossible here" --
    # instead of a claim that silently becomes vacuous once the value is
    # corrected.  It is the refutation that justified the re-anchor.
    nu3_thermal = CPB_K3_THERMAL_300K_CM6_S * (0.21 * LOSCHMIDT_CM3) ** 2
    emit("== Line C(i): a THERMALLY anchored nu3 vs de Urquijo -- no w needed ==")
    emit(f"  Historical anchor = CPB thermal k3 -> nu3(STP) = {nu3_thermal:.2e} /s")
    emit("  For that constant nu3 to be right, w(E/N) would have to be:")
    required = required_drift_velocity_m_s(nu3_thermal)
    impossible = []
    for e_over_n_td, eta39, w_req in required:
        flag = ""
        if w_req > W_AIR_AT_100TD_M_S and e_over_n_td < 100.0:
            flag = "  <-- EXCEEDS w(100 Td); impossible"
            impossible.append(e_over_n_td)
        emit(f"    {e_over_n_td:5.1f} Td   eta/N^2 = {eta39:6.2f}e-39 cm^5   "
             f"w_required = {w_req:.2e} m/s{flag}")
    refuted = bool(impossible)
    emit(f"  MEASURED   w(air, 100 Td) = {W_AIR_AT_100TD_M_S:.2e} m/s "
         "(Korolov Table A1, interpolated between the 94.89 and 107.6 Td")
    emit("             points -- inside the data, not an extrapolation), "
         "and w rises monotonically")
    emit(f"  VERDICT: constant-nu3 model REFUTED: {refuted}"
         f"  (impossible at {impossible} Td)")
    emit("")

    # ---- Line C(ii): magnitude, with its sensitivity --------------------
    emit("== Line C(ii): how far off the THERMAL anchor was (w-dependent) ==")
    for exponent in (0.70, 0.83, 0.90):
        row = []
        for e_over_n_td, eta39 in de_urquijo_eta_rows():
            if e_over_n_td not in (10.0, 14.0, 18.0):
                continue
            w_m_s = plausible_drift_velocity_m_s(e_over_n_td, exponent)
            k_eff_true = (w_m_s * 100.0) * (eta39 * 1.0e-39)
            k_eff_code = nu3_thermal / LOSCHMIDT_CM3**2
            row.append(f"{e_over_n_td:.0f} Td: {k_eff_code/k_eff_true:5.1f}x")
        emit(f"  w exponent p={exponent:.2f}  ->  code too HIGH by   "
             + "   ".join(row))
    emit(f"  MEASURED slope over {KOROLOV_SLOPE_BAND_TD[0]:.0f}-"
         f"{KOROLOV_SLOPE_BAND_TD[1]:.0f} Td: p = {W_SUBLINEAR_EXPONENT:.2f} "
         "(Korolov Table A1)")
    emit("  NOTE: the de Urquijo FLUX velocities now cover 3-30 Td directly;")
    emit("        the exponent scan above brackets the historical estimate")
    emit("        that predated them, and its direction is invariant.")
    emit("")

    # ---- Line D: Dwyer & Cummer cross-check -----------------------------
    emit("== Line D: cross-check against Dwyer & Cummer ==")
    _, _, td_125 = reduced_field_td(12.5e3, code["e0_v_per_m"])
    ratio_125 = atmosphere.load_air_density_profile().interpolate(12.5e3) / 1.293
    nu_code_125 = code["nu3_stp_s"] * ratio_125**2
    emit(f"  DERIVED    code tau at 12.5 km = {1e9/nu_code_125:6.1f} ns "
         f"(density ratio {ratio_125:.4f}, E/N {td_125:.1f} Td)")
    for tau_dc in (DC_TAU_ORDER_OF_BRACKET_S[0], DC_TAU_ATTACHMENT_S,
                   DC_TAU_ORDER_OF_BRACKET_S[1]):
        nu_stp = (1.0 / tau_dc) / DC_QUOTED_AT_DENSITY_RATIO**2
        emit(f"  DERIVED    D&C tau={tau_dc*1e6:.1f} us @ n=0.23  ->  "
             f"nu3(STP) = {nu_stp:.2e} /s   "
             f"(shipped/D&C = {code['nu3_stp_s']/nu_stp:5.2f}x)")
    emit("  CAVEAT: D&C take tau from Morrow & Lowke, so this is NOT")
    emit("          independent of a Morrow-&-Lowke-derived estimate.")
    emit("")

    # ---- Line E: is nu2 = 0 defensible? ---------------------------------
    emit("== Line E: is nu2 = 0 defensible here? ==")
    lo, hi = DE_URQUIJO_TWO_BODY_TAKEOVER_TD
    emit(f"  REFERENCE  two-body takes over at {lo:.0f}-{hi:.0f} Td (de Urquijo)")
    emit(f"  DERIVED    peak operating E/N = {peak_td:.1f} Td, "
         f"{lo/peak_td:.1f}x below takeover")
    emit(f"  VERDICT: nu2 = 0 defensible: {peak_td < lo}"
         f"   (shipped nu2 = {code['nu2_stp_s']:.1f})")
    emit("")

    # ---- Line F: where is the MOBILITY anchored? ------------------------
    # Phase 1b located the SUPERSEDED mobility with Korolov's measurement;
    # the 2026-08-16 attribution correction added the de Urquijo FLUX
    # velocities, which reach the operating band directly.
    emit("== Line F: where is mu_e anchored? (MEASURED swarm data) ==")
    k_lo, k_hi = KOROLOV_MEASURED_RANGE_TD
    emit(f"  REFERENCE  Korolov/Vass/Donko 2016 Table A1, synthetic air 293 K,"
         f" {k_lo:.0f}-{k_hi:.0f} Td (BULK)")
    emit("  REFERENCE  de Urquijo 2024 Table 2, dry air, 3-30 Td (FLUX)")
    anchor_td, bracketed = invert_reduced_mobility_td(HISTORICAL_MU_E_M2_PER_VS)
    emit(f"  DERIVED    the SUPERSEDED mu_e = {HISTORICAL_MU_E_M2_PER_VS:.4f} "
         f"m^2/Vs was Korolov's value at E/N = {anchor_td:.0f} Td,")
    emit(f"             i.e. {anchor_td/peak_td:.1f}x above this run's peak "
         f"operating point of {peak_td:.1f} Td.  That is what was wrong.")
    emit(f"             bracketed inside measured data (no extrapolation): "
         f"{bracketed}")
    emit("")
    emit("  -- CROSS-DATASET, on the HISTORICAL anchor: Korolov alone would")
    emit("     have overstated how tight this is --")
    datasets = (
        ("Korolov 2016 (BULK, measured) ", korolov_pairs_m_s()),
        ("Roznerski & Leja 1984 (TOF)   ", roznerski_pairs_m_s()),
        ("Dutton 1975 T1.31 (mostly thy)", dutton_w_pairs_m_s()),
    )
    for name, pairs in datasets:
        emit(f"    {name} -> historical anchor at "
             f"{invert_any(pairs, HISTORICAL_MU_E_M2_PER_VS):5.0f} Td")
    emit("  They agree to a few % ABOVE ~125 Td and diverge BELOW it, where")
    emit("  three-body attachment is strong -- the signature of a bulk-vs-flux")
    emit("  definition difference.  Ratios of W to Korolov's bulk values:")
    for probe_td in (50.0, 75.0, 100.0, 125.0, 150.0):
        w_k = interp_pairs(korolov_pairs_m_s(), probe_td)
        w_r = interp_pairs(roznerski_pairs_m_s(), probe_td)
        w_d = interp_pairs(dutton_w_pairs_m_s(), probe_td)
        if w_k:
            r_txt = f"{w_r/w_k:.2f}x" if w_r else "  -  "
            d_txt = f"{w_d/w_k:.2f}x" if w_d else "  -  "
            emit(f"    {probe_td:5.0f} Td   R&L/Korolov {r_txt}   "
                 f"Dutton/Korolov {d_txt}")
    emit("")
    emit(f"  -- INSIDE the operating band: mu at {peak_td:.1f} Td --")
    mu_flux_peak = de_urquijo_k0(peak_td)
    flux_ratio = (mu_flux_peak / code["mu_e_reduced_stp"]
                  if mu_flux_peak else float("nan"))
    emit(f"    de Urquijo FLUX   mu = {mu_flux_peak:.4f} m^2/Vs = "
         f"{flux_ratio:.2f}x shipped   (MEASURED, the transport-correct")
    emit("                      velocity for the number-flux/sigma closure)")
    band_ratios = []
    for label, pairs, note in (
        ("Dutton T1.31 W  ", dutton_w_pairs_m_s(), "Heylen 1962 THEORY in this band"),
        ("Dutton T1.32 W_M", dutton_wm_pairs_m_s(), "EXPERIMENTAL (Townsend/Huxley)"),
    ):
        w_band = interp_pairs(pairs, peak_td)
        if w_band:
            mu_band = w_band / (peak_td * TOWNSEND_V_M2 * LOSCHMIDT_M3)
            band_ratios.append(mu_band / code["mu_e_reduced_stp"])
            emit(f"    {label}  mu = {mu_band:.4f} m^2/Vs = "
                 f"{mu_band/code['mu_e_reduced_stp']:.2f}x shipped   ({note})")
    emit("  READING: the Tier-0 re-anchor was derived from the Dutton columns,")
    emit("  which bracket the shipped value at the peak; the measured FLUX")
    emit("  mobility there is LOWER.  In flux terms the shipped constant is")
    emit(f"  the de Urquijo {DE_URQUIJO_ANCHOR_ROW_TD:.0f} Td row (Line G),")
    emit("  and the residual E/N dependence across 3-30 Td is the table")
    emit("  closure's job (en_table_flux_v1), not a constant's.")
    emit("")

    # ---- Line G: what row do the SHIPPED constants sit on? --------------
    # This is the regression test the Tier-0 re-anchor leaves behind.  Lines
    # A-F above document how the old anchors were refuted; THIS line is the
    # one that fails if someone moves a shipped constant off its target.
    emit("== Line G: the SHIPPED pair vs the measured dry-air table ==")
    emit("  DERIVED  matched-source rows (K0 and nu3_ref from W_F, eta/N^2):")
    for td in (3.0, 6.0, 10.0, 14.0, 18.0, 30.0):
        k0_row, _, nu3_row = de_urquijo_row(td)
        emit(f"    {td:5.1f} Td   K0 = {k0_row:.5f} m^2/Vs "
             f"({k0_row/code['mu_e_reduced_stp']:.2f}x shipped)   "
             f"nu3_ref = {nu3_row:.3e} /s "
             f"({nu3_row/code['nu3_stp_s']:.2f}x shipped)")
    k0_anchor, _, nu3_anchor = de_urquijo_row(DE_URQUIJO_ANCHOR_ROW_TD)
    mu_ratio = code["mu_e_reduced_stp"] / k0_anchor
    nu3_ratio = code["nu3_stp_s"] / nu3_anchor
    mu_ok = 0.95 <= mu_ratio <= 1.05
    nu3_ok = 0.95 <= nu3_ratio <= 1.05
    emit(f"  GATE     shipped pair == the {DE_URQUIJO_ANCHOR_ROW_TD:.0f} Td row "
         "within measurement-level tolerance:")
    emit(f"    mu_e  shipped / K0({DE_URQUIJO_ANCHOR_ROW_TD:.0f} Td) = "
         f"{mu_ratio:.4f}   -> in [0.95, 1.05]: {mu_ok}")
    emit(f"    nu3   shipped / nu3_ref({DE_URQUIJO_ANCHOR_ROW_TD:.0f} Td) = "
         f"{nu3_ratio:.4f}   -> in [0.95, 1.05]: {nu3_ok}")
    dc_central = (1.0 / DC_TAU_ATTACHMENT_S) / DC_QUOTED_AT_DENSITY_RATIO**2
    emit(f"  CROSS    Dwyer & Cummer imply {dc_central:.2e} /s, "
         f"{dc_central/code['nu3_stp_s']:.2f}x the shipped nu3 -- independent"
         " of de Urquijo")
    k0_3, _, nu3_3 = de_urquijo_row(3.0)
    _, _, nu3_18 = de_urquijo_row(18.0)
    eta = dict(de_urquijo_eta_rows())
    emit("  NOTE: the shipped pair stays field-INDEPENDENT.  At 3 Td the")
    emit(f"        eta/N^2 COEFFICIENT is {eta[3.0]/eta[18.0]:.1f}x its 18 Td "
         "value, but the attachment")
    emit(f"        FREQUENCY (times W_F) is {nu3_3/nu3_18:.1f}x -- and "
         f"{nu3_3/code['nu3_stp_s']:.2f}x the shipped nu3,")
    emit(f"        with mobility {k0_3/code['mu_e_reduced_stp']:.2f}x shipped "
         "there.  The screened core is still")
    emit("        under-attached and under-mobile; that residual is what the")
    emit("        en_table closure models resolve.")
    emit("")

    emit("== SUMMARY ==")
    emit("  HISTORY (why the Tier 0 re-anchor happened):")
    emit(f"    a thermally anchored nu3 is refuted (Line C):  {refuted}"
         "   <- drift-velocity free")
    anchors_td = [invert_any(p, HISTORICAL_MU_E_M2_PER_VS)
                  for p in (korolov_pairs_m_s(), roznerski_pairs_m_s(),
                            dutton_w_pairs_m_s())]
    emit(f"    the superseded mu_e belonged at {min(anchors_td):.0f}-"
         f"{max(anchors_td):.0f} Td across three datasets, "
         f"not {peak_td:.1f} Td")
    emit("")
    emit("  CURRENT STATE:")
    emit(f"    nu3 still sitting at the thermal value (Line A):  "
         f"{anchored_thermal}   <- must stay False")
    emit(f"    nu2 = 0 still defensible (Line E):                "
         f"{peak_td < lo}")
    emit(f"    measured FLUX mu at the peak / shipped:           "
         f"{flux_ratio:.2f}x  <- the constant model's residual")
    if band_ratios:
        emit(f"    Dutton-column mu at the peak / shipped:           "
             f"{min(band_ratios):.2f}-{max(band_ratios):.2f}x  <- the "
             "re-anchor's derivation basis")

    emit("")
    emit("  GATE (Tier 0 shipped values, the regression test):")
    emit(f"    mu_e matches the de Urquijo {DE_URQUIJO_ANCHOR_ROW_TD:.0f} Td "
         f"flux row:  {mu_ok}")
    emit(f"    nu3 matches the de Urquijo {DE_URQUIJO_ANCHOR_ROW_TD:.0f} Td "
         f"frequency:  {nu3_ok}")

    print("\n".join(lines))
    return 0 if (nu3_ok and mu_ok) else 1


if __name__ == "__main__":
    raise SystemExit(main())
