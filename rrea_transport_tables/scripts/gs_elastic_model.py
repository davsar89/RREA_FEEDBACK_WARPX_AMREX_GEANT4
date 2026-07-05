#!/usr/bin/env python3
"""Goudsmit-Saunderson screened-Rutherford elastic-scattering model for dry air.

Shared physics module for the schema-4 -> schema-5 elastic upgrade
(docs/GS_POSITRON_BREMS_UPGRADE_PLAN.md, decision D2).  It is imported by both
the offline table generator (build_gs_elastic_tables) and the GS validators, so
the runtime C++ inverse-CDF sampler and the Python acceptance checks agree by
construction.

Everything here is ANALYTIC screened-Rutherford (Wentzel/Moliere screening) --
no Geant4 input.  The Geant4 GoudsmitSaunderson slab runs only *validate* the
tables downstream; they are not an input.

Physics
-------
Single-scattering DCS per element Z (screened Rutherford, Z(Z+1) includes the
inelastic/atomic-electron term):

    dsigma_i/dOmega  =  kappa(E) * Z(Z+1) / (1 - cos(theta) + 2*eta_i)^2

with the Molière/Thomas-Fermi screening parameter (plan D2)

    eta(E,Z) = (1.7e-5 * Z^(2/3) / (tau*(tau+2))) * (1.13 + 3.76*(alpha*Z/beta)^2)

and the relativistic Rutherford prefactor kappa(E) = (e^2 / (pc*beta))^2 in fm^2
(e^2 = alpha*hbar*c = 1.44 MeV*fm).  tau = T/mc^2.

The normalized single-scatter angular distribution p_i(cos) is exactly
invertible (single_scatter_inverse_cdf).  Its Legendre moments have the closed
form  <P_l>_i = l * (Q_{l-1}(z0) - z0*Q_l(z0)) ,  z0 = 1 + 2*eta_i,  where Q_l is
the Legendre function of the second kind (Neumann integral
Q_l(z) = 0.5 * integral_{-1}^{1} P_l(c)/(z-c) dc), computed by a numerically
stable Miller backward recurrence (Q_l is the recessive solution).

Goudsmit-Saunderson multiple-scattering distribution after n = s/lambda_el mean
elastic collisions:

    f(mu; E, n) = sum_l (l + 1/2) * P_l(mu) * exp(-n * gbar_l(E))

with the mixture per-collision moments
gbar_l = 1 - <P_l>_mix,  <P_l>_mix = (sum_i N_i sigma_el,i <P_l>_i) / (sum_i N_i sigma_el,i).
gbar_0 = 0, gbar_1 = <1-cos> per collision, exp(-n*gbar_l) = <P_l> of f (the GS
moment identity used as the strongest internal test).

Regimes
-------
n < N_FEW (=10): runtime samples K ~ Poisson(n) single scatters (analytic CDF).
N_FEW <= n <= N_ISO (=1e5): one GS inverse-CDF draw at (E, n).
n > N_ISO: isotropic.
"""
from __future__ import annotations

import math
from functools import lru_cache
from typing import Dict, Tuple

import numpy as np

# --- Physical constants (match runtime_reference_samplers / the generator) ----
ME_C2_EV = 510998.95
ME_C2_MEV = ME_C2_EV * 1.0e-6
ALPHA = 1.0 / 137.035999084
HBARC_MEV_FM = 197.3269804
E2_MEV_FM = ALPHA * HBARC_MEV_FM  # e^2 in MeV*fm ~ 1.4400
NA = 6.02214076e23
RHO0_KG_M3 = 1.20479  # dry air at STP, matches generate_v4 RHO0_KG_M3
FM2_TO_M2 = 1.0e-30

# Hybrid thresholds (also written into the manifest runtime_contracts).
N_FEW = 10.0
N_ISO = 1.0e5

# Floor for the stored one_minus_cos value (so log-space interpolation is finite
# at the mu=1 delta nodes); cos = 1 - 1e-10 is indistinguishable from forward.
GS_X_FLOOR = 1.0e-10

# Dry-air composition (weight fraction, atomic weight g/mol); mirrors DRY_AIR in
# generate_v4_final_candidate_tables.py:58-63 and seltzer_berger_bremx_air_reference.json.
DRY_AIR: Dict[int, Tuple[float, float]] = {
    6: (0.000124, 12.011),
    7: (0.755267, 14.0067),
    8: (0.231781, 15.999),
    18: (0.012827, 39.948),
}
AIR_Z = (6, 7, 8, 18)


def _number_densities_stp() -> Dict[int, float]:
    """Per-element atom number density at STP (atoms/m^3)."""
    return {z: RHO0_KG_M3 * wf / (aw * 1.0e-3) * NA for z, (wf, aw) in DRY_AIR.items()}


_N_BY_Z = _number_densities_stp()
AIR_NUMBER_DENSITY_STP = sum(_N_BY_Z.values())
AIR_ATOM_FRACTION = {z: _N_BY_Z[z] / AIR_NUMBER_DENSITY_STP for z in AIR_Z}

# Series construction limits.
_L_HARD_CAP = 120000  # max Legendre order stored per energy
_GBAR_SATURATION = 0.99995  # grow the series until gbar_l reaches this (delta sep.)

# --- High-energy eta-scaling path (2026-07 fix; F1) --------------------------
# Above the saturation boundary (~81 MeV, where l_sat ~ 6/sqrt(eta_min) exceeds
# _L_HARD_CAP so the direct Legendre series can no longer resolve the forward
# peak), the direct series rings and clip+renorm manufactures a bogus near-
# isotropic distribution.  There the GS quantiles are built instead by SCALING
# exact reference quantiles (computed at eta_eff = ETA_REF, comfortably
# saturated) and SPLICING the analytic single-hard-scatter tail.  See
# docs/GS_HIGH_ENERGY_ELASTIC_FIX_PLAN_2026_07.md Phase 1.
#
# Scaling property: the screened-Rutherford single-scatter shape in y=(1-cos)/eta
# is universal as eta->0 (p(y)=2/(y+2)^2), so at fixed n the GS quantiles scale
# x(u;E,n) = x(u;E_ref,n) * eta_eff(E)/eta_eff(E_ref) up to O(eta*ln(1/eta)).
# ETA_REF must sit where _mixture_gbar saturates well below _L_HARD_CAP (asserted
# in _reference_energy) AND small enough that the reference stays near-forward
# across the whole path grid (up to n ~ 1e5): a broad reference (large n*g1_ref)
# breaks the small-angle scaling, so 1e-6 (E_ref ~ 3.9 MeV) under-scatters the
# high-n high-E rows.  1e-7 -> E_ref ~ 13.3 MeV keeps every scaled (E,n) resolved
# mean in [0.75, 1.01] of the analytic 1-exp(-n*g1); l_sat ~ 2e4 << _L_HARD_CAP.
ETA_REF = 1.0e-7
# Backscatter-end tail-probability (t = u in the shipped orientation) below which
# the single-hard-scatter splice applies.  Valid where t <~ 1e-2.
SPLICE_EPS = 5.0e-3


def kinematics(energy_eV: float) -> Tuple[float, float, float, float]:
    """Return (tau=T/mc^2, gamma, beta, pc_MeV)."""
    tau = energy_eV / ME_C2_EV
    gamma = 1.0 + tau
    beta2 = 1.0 - 1.0 / (gamma * gamma)
    beta = math.sqrt(max(beta2, 1.0e-30))
    pc_mev = ME_C2_MEV * math.sqrt(tau * (tau + 2.0))
    return tau, gamma, beta, pc_mev


def screening_eta(energy_eV: float, z: int) -> float:
    """Molière/Thomas-Fermi screening parameter eta(E, Z) (plan D2)."""
    tau, _gamma, beta, _pc = kinematics(energy_eV)
    return (1.7e-5 * z ** (2.0 / 3.0) / (tau * (tau + 2.0))) * (
        1.13 + 3.76 * (ALPHA * z / beta) ** 2
    )


def _rutherford_kappa_fm2(energy_eV: float) -> float:
    _tau, _gamma, beta, pc = kinematics(energy_eV)
    return (E2_MEV_FM / (pc * beta)) ** 2


def _sigma_el_fm2(kappa: float, z: int, eta: float) -> float:
    # integral over full solid angle of the screened-Rutherford DCS.
    return math.pi * kappa * z * (z + 1.0) / (eta * (1.0 + eta))


def _sigma_1_fm2(kappa: float, z: int, eta: float) -> float:
    # first transport cross section (weighted by 1-cos).
    return 2.0 * math.pi * kappa * z * (z + 1.0) * (
        math.log((1.0 + eta) / eta) - 1.0 / (1.0 + eta)
    )


def _g1_single(eta: float) -> float:
    """Per-collision <1-cos> for a single screened-Rutherford eta."""
    return 2.0 * eta * (1.0 + eta) * math.log((1.0 + eta) / eta) - 2.0 * eta


def _solve_eta_for_g1(g1_target: float) -> float:
    """Invert g1(eta) (monotone increasing on (0, inf), range (0, 2))."""
    g1_target = min(max(g1_target, 1.0e-15), 1.999999)
    lo, hi = 1.0e-15, 1.0e3
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if _g1_single(mid) < g1_target:
            lo = mid
        else:
            hi = mid
    return math.sqrt(lo * hi)


@lru_cache(maxsize=4096)
def elastic_and_transport_mfp_stp(energy_eV: float) -> Tuple[float, float, float]:
    """Return (lambda_el_m, transport_mfp_m, eta_eff) at STP.

    lambda_el   = 1 / sum_i N_i sigma_el,i          (total elastic MFP)
    transport   = 1 / sum_i N_i sigma_1,i  = 1/G_1  (first transport MFP)
    eta_eff     effective single-eta reproducing the mixture <1-cos>/collision,
                used by the runtime few-collision analytic single-scatter draw.
    """
    kappa = _rutherford_kappa_fm2(energy_eV)
    sig_el = 0.0
    g1_macro = 0.0
    for z in AIR_Z:
        eta = screening_eta(energy_eV, z)
        ni = _N_BY_Z[z]
        sig_el += ni * _sigma_el_fm2(kappa, z, eta) * FM2_TO_M2
        g1_macro += ni * _sigma_1_fm2(kappa, z, eta) * FM2_TO_M2
    lambda_el = 1.0 / sig_el
    transport_mfp = 1.0 / g1_macro
    g1_per_collision = g1_macro / sig_el  # = <1-cos> averaged over collisions
    eta_eff = _solve_eta_for_g1(g1_per_collision)
    return lambda_el, transport_mfp, eta_eff


def single_scatter_inverse_cdf(u: float, eta: float) -> float:
    """Analytic screened-Rutherford single-scatter cos(theta) draw for u in [0,1).

    p(x) dx = A/(x + 2*eta)^2 dx, x = 1 - cos in [0,2] => F(x) = (1+eta) x/(x+2eta),
    inverse  x = 2 eta u / (1 + eta - u).  Shared spec for the C++ few-collision
    branch (SampleSingleElasticCosTheta must match this bit for bit).
    """
    u = min(max(u, 0.0), 1.0 - 1.0e-15)
    x = 2.0 * eta * u / (1.0 + eta - u)
    return 1.0 - x


def _legendre_moments(eta: float, l_max: int) -> np.ndarray:
    """<P_l> for l = 0..l_max of the screened-Rutherford single-scatter dist.

    Uses Q_l(z0) (Legendre 2nd kind) by Miller backward recurrence: Q_l is the
    recessive solution so downward recurrence is stable; the arbitrary start
    scale cancels on normalising to the exact Q_0.  All Q_l > 0 for z0 > 1.
    """
    z0 = 1.0 + 2.0 * eta
    ac = math.acosh(z0)  # decay rate of Q_l; buffer must suppress growing P_l.
    buffer = int(min(2_000_000, max(300, math.ceil(34.0 / max(ac, 1.0e-12)))))
    top = l_max + buffer

    q = np.zeros(l_max + 1, dtype=np.float64)
    q_lp1 = 0.0  # Q_{l+1}
    q_l = 1.0    # Q_l (arbitrary start at l = top)
    for l in range(top, 0, -1):
        q_lm1 = ((2 * l + 1) * z0 * q_l - (l + 1) * q_lp1) / l
        if (l - 1) <= l_max:
            q[l - 1] = q_lm1
        q_lp1 = q_l
        q_l = q_lm1
        if q_l > 1.0e250:  # renormalise the growing (backward) sequence
            scale = 1.0e-250
            q_l *= scale
            q_lp1 *= scale
            if (l - 1) <= l_max:
                q[l - 1:] *= scale

    q0_true = 0.5 * math.log((z0 + 1.0) / (z0 - 1.0))
    q *= q0_true / q[0]

    c = np.empty(l_max + 1, dtype=np.float64)
    c[0] = 1.0
    ls = np.arange(1, l_max + 1, dtype=np.float64)
    c[1:] = ls * (q[:-1] - z0 * q[1:])  # l*(Q_{l-1} - z0 Q_l)
    return c


@lru_cache(maxsize=2048)
def _mixture_gbar(energy_eV: float) -> Tuple[np.ndarray, int, bool]:
    """Mixture per-collision moments gbar_l for l = 0.._L (adaptive); l_sat; saturated.

    gbar_l = 1 - (sum_i w_i <P_l>_i)/(sum_i w_i),  w_i = N_i sigma_el,i.
    Adaptive l_max: grown until gbar saturates near 1 (forward peak resolved),
    capped at _L_HARD_CAP.  `saturated` is False when the cap was hit before the
    series reached _GBAR_SATURATION -- i.e. the direct Legendre series is
    UNRELIABLE at this energy and callers must use the eta-scaling path
    (gs_inverse_cdf handles the dispatch).  gbar[1] is always the exact analytic
    per-collision <1-cos> (the higher-l tail is what is unresolved when
    unsaturated), so gs_moment(l=1) stays exact everywhere.
    """
    kappa = _rutherford_kappa_fm2(energy_eV)
    etas = [screening_eta(energy_eV, z) for z in AIR_Z]
    weights = [
        _N_BY_Z[z] * _sigma_el_fm2(kappa, z, eta) for z, eta in zip(AIR_Z, etas)
    ]
    wtot = sum(weights)
    # Exact mixture first moment (per collision). gbar[1] from the Legendre
    # recurrence is 1 - c_1 with c_1 ~ 1 - O(1e-8) at high E -> catastrophic
    # cancellation; the closed form is exact, so overwrite it below.
    g1_analytic = sum(w * _g1_single(eta) for w, eta in zip(weights, etas)) / wtot

    # Estimate saturation order from the smallest eta (sharpest element).
    eta_min = min(etas)
    l_guess = int(min(_L_HARD_CAP, max(400, 26.0 / math.sqrt(eta_min))))
    while True:
        cbar = np.zeros(l_guess + 1)
        for w, eta in zip(weights, etas):
            cbar += w * _legendre_moments(eta, l_guess)
        cbar /= wtot
        gbar = 1.0 - cbar
        gbar[0] = 0.0
        gbar[1] = g1_analytic
        if gbar[l_guess] >= _GBAR_SATURATION or l_guess >= _L_HARD_CAP:
            break
        l_guess = int(min(_L_HARD_CAP, l_guess * 2))
    sat = gbar >= _GBAR_SATURATION
    saturated = bool(sat.any())  # gbar monotone in l => any() == gbar[-1] saturated
    l_sat = int(np.argmax(sat)) if saturated else l_guess
    return gbar, l_sat, saturated


@lru_cache(maxsize=1)
def _reference_energy() -> float:
    """Energy (eV) at which eta_eff == ETA_REF -- the anchor for the scaling path.

    eta_eff decreases monotonically with energy, so a simple log-space bisection
    on elastic_and_transport_mfp_stp brackets it.  Asserts the reference is
    comfortably saturated so its direct-series quantiles are exact.
    """
    lo, hi = 1.0e6, 8.0e7  # eta_eff(1 MeV) ~ 1e-5 >> ETA_REF >> eta_eff(80 MeV) ~ 2.6e-9
    _l, _t, eta_lo = elastic_and_transport_mfp_stp(lo)
    _l, _t, eta_hi = elastic_and_transport_mfp_stp(hi)
    assert eta_lo > ETA_REF > eta_hi, "ETA_REF not bracketed by [1,80] MeV"
    for _ in range(100):
        mid = math.sqrt(lo * hi)
        _l, _t, eta = elastic_and_transport_mfp_stp(mid)
        if eta > ETA_REF:
            lo = mid  # eta too large -> need higher energy
        else:
            hi = mid
    e_ref = math.sqrt(lo * hi)
    _gbar, _l_sat, saturated = _mixture_gbar(e_ref)
    assert saturated, "ETA_REF reference energy is not saturated; lower ETA_REF"
    return e_ref


# Cache of exact reference quantiles keyed on (n, u-grid); the direct series at
# E_ref is reused across every high-E row that scales from it at the same n.
_REF_Q_CACHE: Dict[Tuple[float, bytes], np.ndarray] = {}


def _reference_quantiles(n: float, u: np.ndarray) -> np.ndarray:
    key = (float(n), u.tobytes())
    cached = _REF_Q_CACHE.get(key)
    if cached is None:
        cached = gs_inverse_cdf(_reference_energy(), n, u)
        _REF_Q_CACHE[key] = cached
    return cached


def _series_l_max(gbar: np.ndarray, n: float) -> int:
    """Truncate the delta-separated GS series where its coefficient is negligible.

    coeff_l ~ (l+1/2)*(exp(-n gbar_l) - exp(-n)); this decays to 0 as gbar_l->1,
    so the series converges (unlike the raw series, whose exp(-n) floor is the
    no-collision delta that Gibbs-rings near mu=1)."""
    l_cap = len(gbar) - 1
    reg = np.exp(-n * gbar) - math.exp(-n)
    peak = reg[0]  # = 1 - exp(-n)
    if peak <= 0.0:
        return l_cap
    keep = np.where(reg > 1.0e-9 * peak)[0]
    l = int(keep[-1]) + 1 if len(keep) else 2
    return int(min(l_cap, max(2, l)))


def _clenshaw_legendre(coeffs: np.ndarray, x: np.ndarray) -> np.ndarray:
    """Sum_k coeffs[k] P_k(x) by Clenshaw recurrence (S = y_0)."""
    n = len(coeffs) - 1
    y1 = np.zeros_like(x)
    y2 = np.zeros_like(x)
    for k in range(n, -1, -1):
        ak = (2.0 * k + 1.0) / (k + 1.0)
        bk1 = -(k + 1.0) / (k + 2.0)
        yk = coeffs[k] + ak * x * y1 + bk1 * y2
        y2 = y1
        y1 = yk
    return y1


def _mu_grid(mean_x: float) -> np.ndarray:
    """cos(theta) grid dense near mu=1 (forward peak at x = 1-mu -> 0)."""
    x_lo = max(1.0e-14, mean_x * 1.0e-5)
    x_mid = min(2.0, max(0.2, mean_x * 40.0))
    log_part = np.geomspace(x_lo, x_mid, 3200)
    lin_part = np.linspace(x_mid, 2.0, 400)
    x = np.unique(np.concatenate(([0.0], log_part, lin_part, [2.0])))
    mu = 1.0 - x
    return np.sort(mu)


def gs_distribution(energy_eV: float, n: float):
    """Return (mu_grid, pdf_reg, cdf_reg, delta_mass) for the GS dist at (E, n).

    The no-collision delta e^{-n} at mu=1 is separated analytically: the smooth
    part f_reg uses coefficients (l+1/2)*(exp(-n gbar_l) - e^{-n}), which converge
    (no Gibbs).  cdf_reg runs 0 -> (1 - delta_mass); the caller adds the delta.

    Only valid where the direct Legendre series saturates (forward peak resolved
    within _L_HARD_CAP AND the Miller recurrence buffer uncapped).  Fails closed
    otherwise -- the high-E scaling path (gs_inverse_cdf) must be used instead.
    """
    gbar, _l_sat, saturated = _mixture_gbar(energy_eV)
    if not saturated:
        raise ValueError(
            "gs_distribution called on an unsaturated (high-E) energy "
            f"{energy_eV:.6e} eV; use the scaling path via gs_inverse_cdf"
        )
    # Direct series requires an uncapped Miller buffer (guaranteed in the
    # saturated regime, eta_min >= ~2.5e-9 -> 34/ac <= ~3.4e5 < 2e6).
    ac_min = math.acosh(1.0 + 2.0 * min(screening_eta(energy_eV, z) for z in AIR_Z))
    assert math.ceil(34.0 / ac_min) <= 2_000_000, "direct-series Miller buffer capped"
    l_max = _series_l_max(gbar, n)
    ls = np.arange(l_max + 1, dtype=np.float64)
    e_n = math.exp(-n)  # no-collision (delta) probability
    coeffs = (ls + 0.5) * (np.exp(-n * gbar[: l_max + 1]) - e_n)
    mean_x = 1.0 - math.exp(-n * gbar[1])  # <1-cos> = 1 - <P_1>
    mu = _mu_grid(mean_x)
    pdf = np.clip(_clenshaw_legendre(coeffs, mu), 0.0, None)
    cdf = np.concatenate(([0.0], np.cumsum(0.5 * (pdf[1:] + pdf[:-1]) * np.diff(mu))))
    total = cdf[-1]
    if total <= 0.0:
        cdf = np.full_like(mu, 1.0 - e_n)
    else:
        cdf *= (1.0 - e_n) / total  # regular mass integrates to 1 - e_n
    return mu, pdf, cdf, e_n


def default_u_nodes(n_end: int = 64) -> np.ndarray:
    """Canonical 128-ish CDF node grid, dense at BOTH ends.

    The large-angle tail (the physics this upgrade fixes) lives at u -> 0
    (cos -> -1); the forward peak at u -> 1.  The inverse CDF mu(u) is steep at
    both, so linear interpolation between nodes needs both ends resolved.  This
    set is baked into the GS tables so the runtime sampler and the validators
    interpolate identical nodes.
    """
    half = np.geomspace(1.0e-7, 0.5, n_end)
    u = np.concatenate(([0.0], half, 1.0 - half[::-1], [1.0]))
    return np.unique(np.clip(u, 0.0, 1.0))


def _gs_inverse_cdf_scaled(energy_eV: float, n: float, u: np.ndarray) -> np.ndarray:
    """High-E GS quantiles by eta-scaling a saturated reference + tail splice (F1).

    Used where the direct Legendre series is unsaturated (E above ~81 MeV).  The
    shipped CDF orientation runs u = 0 at backscatter (1-cos = 2) to u = 1 at
    forward, so the large-deflection tail lives at u -> 0 and its tail
    probability is t = u directly.
    """
    e_n = math.exp(-n)
    mu_ref = _reference_quantiles(n, u)              # exact direct series at E_ref
    x_ref = 1.0 - mu_ref
    _l, _t, eta = elastic_and_transport_mfp_stp(energy_eV)
    _lr, _tr, eta_ref = elastic_and_transport_mfp_stp(_reference_energy())
    x = x_ref * (eta / eta_ref)                       # scaling property (core)
    # Analytic single-hard-scatter tail at the backscatter (u -> 0) end: t = u.
    #   t ~= n*S1(x),  S1(x) = eta*(2 - x)/(x + 2*eta)  => x_tail = 2*eta*(n-t)/(t+n*eta)
    tail = u < SPLICE_EPS
    t = u[tail]
    x_tail = np.minimum(2.0 * eta * (n - t) / (t + n * eta), 2.0)
    x[tail] = np.maximum(x[tail], x_tail)             # extends the truncated scaled tail
    # x must DESCEND monotonically from 2.0 (u=0) to the floor (u=1); enforce via a
    # cumulative max in the descending-u direction (idempotent where already sound).
    x = np.maximum.accumulate(x[::-1])[::-1]
    x = np.clip(x, GS_X_FLOOR, 2.0)
    mu = 1.0 - x
    mu[u >= 1.0 - e_n] = 1.0                          # no-collision delta at mu = 1
    return mu


def gs_inverse_cdf(energy_eV: float, n: float, u_nodes: np.ndarray) -> np.ndarray:
    """cos(theta) at the requested CDF nodes u in [0,1] for the GS dist at (E,n).

    Dispatches on the direct-series saturation flag: saturated energies use the
    exact Legendre inverse CDF (bit-identical to the pre-fix path); unsaturated
    high-E energies use the eta-scaling + tail-splice path (F1 fix).
    """
    u = np.asarray(u_nodes, dtype=np.float64)
    if n >= N_ISO:
        return 2.0 * u - 1.0  # isotropic
    _gbar, _l_sat, saturated = _mixture_gbar(energy_eV)
    if not saturated:
        return _gs_inverse_cdf_scaled(energy_eV, n, u)
    mu, _pdf, cdf, e_n = gs_distribution(energy_eV, n)
    out = np.interp(u, cdf, mu)  # cdf spans 0 .. (1 - e_n)
    out[u >= 1.0 - e_n] = 1.0    # no-collision delta at mu = 1
    return out


def gs_moment(energy_eV: float, n: float, l: int) -> float:
    """Exact GS moment <P_l> = exp(-n*gbar_l) (used by the moment-identity test).

    Valid at every energy including the unsaturated high-E regime: gbar[1] is the
    exact analytic per-collision <1-cos>, and the low-l coefficients (l = 2, 3)
    come from the Miller recurrence, whose growing-solution contamination is
    ~exp(-2*ac*buffer) ~ 3e-14 even at 1 GeV (buffer cap 2e6) -- far below the
    catastrophic-cancellation floor of 1 - <P_l>.  Saturation only affects the
    high-l TAIL (l ~ 6/sqrt(eta)), which this moment does not read for small l.
    """
    gbar, _l_sat, _saturated = _mixture_gbar(energy_eV)
    if l >= len(gbar):
        return 0.0
    return math.exp(-n * gbar[l])


# ---------------------------------------------------------------------------
# Self-test: the GS moment identity is the strongest internal check.
# ---------------------------------------------------------------------------
def _legendre_P(l: int, x: np.ndarray) -> np.ndarray:
    if l == 0:
        return np.ones_like(x)
    if l == 1:
        return x
    p0 = np.ones_like(x)
    p1 = x
    for k in range(1, l):
        p2 = ((2 * k + 1) * x * p1 - k * p0) / (k + 1)
        p0, p1 = p1, p2
    return p1


def _selftest() -> int:
    rng = np.random.default_rng(20260703)
    u_nodes = default_u_nodes()

    print("== eta_eff g1 match and mfp sanity ==")
    for e_mev in (0.1, 1.0, 10.0, 100.0):
        e_ev = e_mev * 1.0e6
        lam, tr, eta_eff = elastic_and_transport_mfp_stp(e_ev)
        gbar, l_sat, _sat = _mixture_gbar(e_ev)
        # mixture g1 (per collision) vs eta_eff single g1
        g1_mix = gbar[1]
        g1_eff = _g1_single(eta_eff)
        rel = abs(g1_eff - g1_mix) / g1_mix
        print(f"  E={e_mev:6.2f} MeV  lambda_el={lam*1e3:.4e} mm  transport_mfp={tr*1e3:.4e} mm"
              f"  eta_eff={eta_eff:.3e}  g1_mix={g1_mix:.4e}  l_sat={l_sat}  g1match_rel={rel:.2e}")
        assert rel < 1e-6, "eta_eff does not reproduce mixture g1"

    print("== recursion vs brute-force quadrature for <P_l> (single eta) ==")
    for e_mev in (0.5, 5.0):
        eta = screening_eta(e_mev * 1e6, 7)
        c = _legendre_moments(eta, 8)
        # brute-force: <P_l> = integral_0^1 P_l(c(u)) du with c(u)=1-2eta u/(1+eta-u)
        uu = (np.arange(2_000_000) + 0.5) / 2_000_000
        cc = 1.0 - 2.0 * eta * uu / (1.0 + eta - uu)
        for l in (1, 2, 3, 5, 8):
            brute = float(np.mean(_legendre_P(l, cc)))
            rel = abs(c[l] - brute) / max(abs(brute), 1e-12)
            print(f"  E={e_mev} MeV eta={eta:.3e} l={l}: recursion={c[l]:.6e} quad={brute:.6e} rel={rel:.2e}")
            assert rel < 3e-4, "recursion vs quadrature mismatch"

    print("== GS moment identity: sampled <P_l> vs exp(-n gbar_l) (absolute dev) ==")
    n_samp = 1_000_000
    stat = 1.0 / math.sqrt(n_samp)  # P_l in [-1,1] => Var <= 1
    worst = 0.0
    for e_mev in (0.1, 1.0, 10.0):
        for n in (10.0, 50.0, 300.0, 3000.0, 30000.0):
            e_ev = e_mev * 1e6
            mu_nodes = gs_inverse_cdf(e_ev, n, u_nodes)
            us = rng.random(n_samp)
            mus = np.interp(us, u_nodes, mu_nodes)
            for l in (1, 2, 3):
                samp = float(np.mean(_legendre_P(l, mus)))
                exact = gs_moment(e_ev, n, l)
                dev = abs(samp - exact)
                worst = max(worst, dev)
                flag = "" if dev < 6 * stat else "  <-- CHECK"
                print(f"  E={e_mev:5.1f} n={n:8.0f} l={l}: samp={samp:+.6f} exact={exact:+.6f} dev={dev:.2e}{flag}")
    print(f"worst absolute moment deviation: {worst:.3e}  (6*stat = {6*stat:.2e})")
    assert worst < 6 * stat + 2e-3, "GS moment identity violated beyond statistics"

    print("== few-collision single-scatter <1-mu> check (stat-aware) ==")
    for e_mev in (0.3, 3.0):
        _lam, _tr, eta_eff = elastic_and_transport_mfp_stp(e_mev * 1e6)
        n_ss = 16_000_000
        us = rng.random(n_ss)
        x = 2.0 * eta_eff * us / (1.0 + eta_eff - us)  # 1 - cos
        mean_1mmu = float(np.mean(x))
        sem = float(np.std(x)) / math.sqrt(n_ss)
        g1 = _g1_single(eta_eff)
        dev = abs(mean_1mmu - g1)
        print(f"  E={e_mev} MeV eta_eff={eta_eff:.3e} <1-mu>={mean_1mmu:.5e} g1={g1:.5e}"
              f" dev={dev:.2e} sem={sem:.2e} ({dev/sem:.1f} sigma)")
        assert dev < 6.0 * sem, "single-scatter mean beyond 6 sigma"

    # Resolved-grid <1-cos>: integral of x(u) du EXCLUDING the first interval
    # [0, u_1].  The u=0 node stores x=2 (the distribution's backscatter supremum,
    # a measure-zero support endpoint present identically in saturated and scaled
    # rows); linear interpolation bridges it over [0,u_1], injecting a fixed ~1e-7
    # floor into the raw trapezoid that dominates only once <1-cos> < ~2e-7 (i.e.
    # small n at very high E).  That bridge is a shared u-grid artifact, NOT the
    # F1 corruption, so the physically meaningful mean integrates the resolved grid.
    def _resolved_mean(x, uu):
        return float(np.sum(0.5 * (x[2:] + x[1:-1]) * np.diff(uu[1:])))

    print("== high-E scaling overlap: scaled vs direct core quantiles (saturated E) ==")
    e_ref = _reference_energy()
    print(f"  E_ref = {e_ref/1e6:.3f} MeV  (eta_eff = ETA_REF = {ETA_REF:.1e})")
    # eta-scaling is a small-angle property; validate it in the regime the scaling
    # path actually operates in at high E (narrow distribution, small n*g1).  At the
    # low reference energies the direct series exists, so n is capped where the
    # distribution stays small-angle.  The deep tail (u < SPLICE_EPS) is the analytic
    # single-hard-scatter splice, validated by the mean gate below, not pointwise.
    worst_overlap = 0.0
    for e_mev in (10.0, 30.0):
        e_ev = e_mev * 1e6
        _g, _ls, sat = _mixture_gbar(e_ev)
        assert sat, f"{e_mev} MeV expected saturated for the overlap test"
        for n in (10.0, 100.0):
            x_dir = 1.0 - gs_inverse_cdf(e_ev, n, u_nodes)          # direct (saturated)
            x_scl = 1.0 - _gs_inverse_cdf_scaled(e_ev, n, u_nodes)  # forced scaling path
            e_n = math.exp(-n)
            core = (u_nodes >= SPLICE_EPS) & (u_nodes < 1.0 - e_n) & (x_dir > 10.0 * GS_X_FLOOR)
            rel = float(np.max(np.abs(x_scl[core] / x_dir[core] - 1.0)))
            worst_overlap = max(worst_overlap, rel)
            print(f"  E={e_mev:5.1f} n={n:7.0f}: worst core |x_scaled/x_direct - 1| = {rel:.3e}")
            assert rel < 0.02, "scaling path deviates from direct series beyond 2% in the core"
    print(f"worst core overlap deviation: {worst_overlap:.3e}")

    print("== tail-splice: resolved-grid mean vs 1 - exp(-n*g1) at high E (F1 gate) ==")
    for e_mev in (100.0, 500.0, 1000.0):
        e_ev = e_mev * 1e6
        for n in (10.0, 100.0, 1000.0, 1.0e4):
            x = 1.0 - gs_inverse_cdf(e_ev, n, u_nodes)
            mean_tab = _resolved_mean(x, u_nodes)
            mean_ana = 1.0 - gs_moment(e_ev, n, 1)
            ratio = mean_tab / mean_ana
            print(f"  E={e_mev:6.0f} MeV n={n:8.0f}: <1-cos>_resolved={mean_tab:.4e} "
                  f"analytic={mean_ana:.4e} ratio={ratio:.3f}")
            assert 0.7 <= ratio <= 1.3, "high-E resolved table mean outside [0.7,1.3] (F1 gate)"

    print("== monotonicity: x(u fixed) strictly decreasing in E above 1 MeV ==")
    e_grid = np.array([10.0 ** (3.0 + 6.0 * i / 35.0) for i in range(36)])
    e_hi = e_grid[e_grid >= 1.0e6]
    u_probe = np.array([0.5, 0.9])
    for n in (10.0, 100.0, 1.0e4):
        xs = np.array([1.0 - gs_inverse_cdf(e, n, u_probe) for e in e_hi])  # (nE, 2)
        for col, uq in enumerate(u_probe):
            d = np.diff(xs[:, col])
            worst_up = float(np.max(d)) if len(d) else 0.0
            ok = bool(np.all(d < 0.0))
            print(f"  n={n:8.0f} u={uq:.1f}: strictly-decreasing={ok}  worst dE step={worst_up:+.2e}")
            assert ok, f"x(u={uq}) not strictly decreasing in E at n={n}"

    print("SELFTEST OK")
    return 0


if __name__ == "__main__":
    raise SystemExit(_selftest())
