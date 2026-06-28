#!/usr/bin/env python3
"""
Reference runtime samplers for the strict Gourbin/WarpX RREA non-Moller v4
final-candidate package.

These routines are deliberately small, dependency-free, and deterministic when
called with a supplied random.Random instance. They are not a replacement for a
production C++/AMReX implementation; they are executable physics contracts and
validation references for the runtime samplers that should replace the old proxy
CDF files.
"""
from __future__ import annotations

import math
import random
from dataclasses import dataclass
from typing import Tuple

ME_C2_EV = 510_998.95
ME_C2_MEV = 0.51099895
RE_M = 2.8179403262e-15
PI = math.pi
AMU_C2_EV = 931_494_102.42
DRY_AIR_EFFECTIVE_NUCLEAR_MASS_EV = 14.534 * AMU_C2_EV
PAIR_NUCLEAR_THRESHOLD_EV = 2.0 * ME_C2_EV
PAIR_TRIPLET_THRESHOLD_EV = 4.0 * ME_C2_EV

Vector3 = Tuple[float, float, float]


@dataclass(frozen=True)
class ComptonEvent:
    incident_photon_energy_eV: float
    scattered_photon_energy_eV: float
    recoil_electron_energy_eV: float
    cos_theta_photon: float
    phi_photon_rad: float
    scattered_photon_direction: Vector3
    recoil_electron_momentum_eVc: Vector3
    conservation_residual_eV: float


@dataclass(frozen=True)
class BremsAngle:
    theta_rad: float
    phi_rad: float
    cos_theta: float
    u: float


@dataclass(frozen=True)
class AnnihilationAtRestEvent:
    photon1_energy_eV: float
    photon2_energy_eV: float
    photon1_direction: Vector3
    photon2_direction: Vector3


@dataclass(frozen=True)
class PairEvent:
    channel: str
    electron_energy_eV: float
    positron_energy_eV: float
    recoil_electron_energy_eV: float
    local_deposit_energy_eV: float
    electron_direction: Vector3
    positron_direction: Vector3
    recoil_direction: Vector3
    creates_target_ion: bool
    energy_residual_eV: float


def _unit_from_costheta_phi(mu: float, phi: float) -> Vector3:
    mu = max(-1.0, min(1.0, mu))
    sint = math.sqrt(max(0.0, 1.0 - mu * mu))
    return (sint * math.cos(phi), sint * math.sin(phi), mu)


def _norm(v: Vector3) -> Vector3:
    n = math.sqrt(sum(x * x for x in v))
    if n <= 0.0:
        return (0.0, 0.0, 1.0)
    return (v[0] / n, v[1] / n, v[2] / n)


def _kallen(a: float, b: float, c: float) -> float:
    return a * a + b * b + c * c - 2.0 * (a * b + a * c + b * c)


def _boost_z(p: tuple[float, float, float, float], beta: float) -> tuple[float, float, float, float]:
    beta = max(-0.999999999999, min(0.999999999999, beta))
    gamma = 1.0 / math.sqrt(max(1e-300, 1.0 - beta * beta))
    e, px, py, pz = p
    return (gamma * (e + beta * pz), px, py, gamma * (pz + beta * e))


def _boost_vec(
    p: tuple[float, float, float, float], beta: Vector3
) -> tuple[float, float, float, float]:
    bx, by, bz = beta
    b2 = bx * bx + by * by + bz * bz
    if b2 <= 0.0:
        return p
    if b2 >= 1.0:
        scale = 0.999999999999 / math.sqrt(b2)
        bx *= scale; by *= scale; bz *= scale
        b2 = bx * bx + by * by + bz * bz
    gamma = 1.0 / math.sqrt(max(1e-300, 1.0 - b2))
    e, px, py, pz = p
    bp = bx * px + by * py + bz * pz
    factor = ((gamma - 1.0) * bp / b2) + gamma * e
    return (gamma * (e + bp), px + factor * bx, py + factor * by, pz + factor * bz)


def _basis(axis: Vector3) -> tuple[Vector3, Vector3, Vector3]:
    a = _norm(axis)
    ref = (1.0, 0.0, 0.0) if abs(a[2]) > 0.9 else (0.0, 0.0, 1.0)
    b1 = _norm((ref[1] * a[2] - ref[2] * a[1], ref[2] * a[0] - ref[0] * a[2], ref[0] * a[1] - ref[1] * a[0]))
    b2 = _norm((a[1] * b1[2] - a[2] * b1[1], a[2] * b1[0] - a[0] * b1[2], a[0] * b1[1] - a[1] * b1[0]))
    return a, b1, b2


def _direction_about(axis: Vector3, costheta: float, phi: float) -> Vector3:
    a, b1, b2 = _basis(axis)
    costheta = max(-1.0, min(1.0, costheta))
    sintheta = math.sqrt(max(0.0, 1.0 - costheta * costheta))
    return _norm((
        costheta * a[0] + sintheta * (math.cos(phi) * b1[0] + math.sin(phi) * b2[0]),
        costheta * a[1] + sintheta * (math.cos(phi) * b1[1] + math.sin(phi) * b2[1]),
        costheta * a[2] + sintheta * (math.cos(phi) * b1[2] + math.sin(phi) * b2[2]),
    ))


def sample_pair_correlated_cascade(
    photon_energy_eV: float, channel: str, rng: random.Random
) -> PairEvent:
    """Reference schema-4 correlated pair final-state sampler.

    This mirrors the C++ runtime contract: scalar pair rates are XCOM-derived;
    this function only supplies correlated secondaries.  It samples a pair
    invariant mass with Bethe-Heitler-style low-mass emphasis and performs
    gamma+target -> recoil+virtual-pair followed by virtual-pair -> e-+e+ with
    exact Lorentz boosts.  Incoming photon is along +z.
    """
    triplet = channel.lower() in {"triplet", "pairtriplet", "pair_triplet"}
    target_mass = ME_C2_EV if triplet else DRY_AIR_EFFECTIVE_NUCLEAR_MASS_EV
    threshold = PAIR_TRIPLET_THRESHOLD_EV if triplet else PAIR_NUCLEAR_THRESHOLD_EV
    if photon_energy_eV < threshold:
        raise ValueError("photon energy below pair threshold")
    sqrt_s = target_mass * math.sqrt(1.0 + 2.0 * photon_energy_eV / target_mass)
    mu_min = 2.0 * ME_C2_EV
    mu_max = sqrt_s - target_mass
    if mu_max < mu_min:
        raise ValueError("finite-recoil threshold rejected the event")
    u_mu = rng.random()
    mu = mu_min if mu_max <= mu_min else mu_min * math.exp(math.log(mu_max / mu_min) * u_mu * u_mu)
    s_inv = sqrt_s * sqrt_s
    p_pair_cm = math.sqrt(max(0.0, _kallen(s_inv, mu * mu, target_mass * target_mass))) / (2.0 * sqrt_s)
    e_pair_cm = (s_inv + mu * mu - target_mass * target_mass) / (2.0 * sqrt_s)
    e_recoil_cm = (s_inv + target_mass * target_mass - mu * mu) / (2.0 * sqrt_s)
    u_pair = rng.random()
    cos_pair = 1.0 - 2.0 * u_pair * u_pair * u_pair
    sin_pair = math.sqrt(max(0.0, 1.0 - cos_pair * cos_pair))
    phi_pair = 2.0 * PI * rng.random()
    n = (sin_pair * math.cos(phi_pair), sin_pair * math.sin(phi_pair), cos_pair)
    pair_lab = _boost_z((e_pair_cm, p_pair_cm * n[0], p_pair_cm * n[1], p_pair_cm * n[2]), photon_energy_eV / (photon_energy_eV + target_mass))
    recoil_lab = _boost_z((e_recoil_cm, -p_pair_cm * n[0], -p_pair_cm * n[1], -p_pair_cm * n[2]), photon_energy_eV / (photon_energy_eV + target_mass))
    pair_dir = _norm((pair_lab[1], pair_lab[2], pair_lab[3]))
    lep_e = mu / 2.0
    lep_p = math.sqrt(max(0.0, lep_e * lep_e - ME_C2_EV * ME_C2_EV))
    lep_dir = _direction_about(pair_dir, 2.0 * rng.random() - 1.0, 2.0 * PI * rng.random())
    beta_pair = (pair_lab[1] / pair_lab[0], pair_lab[2] / pair_lab[0], pair_lab[3] / pair_lab[0])
    e_lab = _boost_vec((lep_e, lep_p * lep_dir[0], lep_p * lep_dir[1], lep_p * lep_dir[2]), beta_pair)
    p_lab = _boost_vec((lep_e, -lep_p * lep_dir[0], -lep_p * lep_dir[1], -lep_p * lep_dir[2]), beta_pair)
    e_ke = max(0.0, e_lab[0] - ME_C2_EV)
    p_ke = max(0.0, p_lab[0] - ME_C2_EV)
    recoil_ke = max(0.0, recoil_lab[0] - (ME_C2_EV if triplet else target_mass))
    expected = photon_energy_eV - 2.0 * ME_C2_EV
    local_deposit = 0.0 if triplet else recoil_ke
    residual = expected - (e_ke + p_ke + recoil_ke)
    if not triplet and abs(residual) <= max(1.0, 1.0e-8 * photon_energy_eV):
        local_deposit = max(0.0, local_deposit + residual)
        residual = 0.0
    return PairEvent(
        channel="triplet" if triplet else "nuclear",
        electron_energy_eV=e_ke,
        positron_energy_eV=p_ke,
        recoil_electron_energy_eV=recoil_ke if triplet else 0.0,
        local_deposit_energy_eV=local_deposit,
        electron_direction=_norm((e_lab[1], e_lab[2], e_lab[3])),
        positron_direction=_norm((p_lab[1], p_lab[2], p_lab[3])),
        recoil_direction=_norm((recoil_lab[1], recoil_lab[2], recoil_lab[3])),
        creates_target_ion=triplet,
        energy_residual_eV=residual,
    )


def sample_compton_free_electron_kn(incident_photon_energy_eV: float, rng: random.Random) -> ComptonEvent:
    """Sample a free-electron Klein-Nishina Compton event.

    Incoming photon is along +z. The scattered photon angle is sampled from
    dσ/dΩ ∝ r²(r + 1/r - sin²θ), where r = E'/E. The recoil electron energy
    and momentum are derived from the same sampled angle, enforcing exact
    free-electron kinematics.
    """
    if incident_photon_energy_eV <= 0.0:
        raise ValueError("incident_photon_energy_eV must be positive")
    alpha = incident_photon_energy_eV / ME_C2_EV

    # Rejection over cos(theta) in [-1, 1]. The unnormalised KN weight is <= 2
    # with equality at theta = 0.
    while True:
        mu = 2.0 * rng.random() - 1.0
        r = 1.0 / (1.0 + alpha * (1.0 - mu))
        sin2 = max(0.0, 1.0 - mu * mu)
        weight = r * r * (r + 1.0 / r - sin2)
        if 2.0 * rng.random() <= weight:
            break

    phi = 2.0 * PI * rng.random()
    scattered_energy = incident_photon_energy_eV * r
    recoil_energy = incident_photon_energy_eV - scattered_energy
    photon_dir = _unit_from_costheta_phi(mu, phi)

    # Momentum in eV/c. Incoming photon momentum is E/c along +z.
    kx = scattered_energy * photon_dir[0]
    ky = scattered_energy * photon_dir[1]
    kz = scattered_energy * photon_dir[2]
    recoil_p = (-kx, -ky, incident_photon_energy_eV - kz)
    # Relativistic kinetic energy implied by recoil momentum.
    p2 = recoil_p[0] ** 2 + recoil_p[1] ** 2 + recoil_p[2] ** 2
    recoil_energy_from_p = math.sqrt(p2 + ME_C2_EV ** 2) - ME_C2_EV
    residual = recoil_energy_from_p - recoil_energy
    return ComptonEvent(
        incident_photon_energy_eV=incident_photon_energy_eV,
        scattered_photon_energy_eV=scattered_energy,
        recoil_electron_energy_eV=recoil_energy,
        cos_theta_photon=mu,
        phi_photon_rad=phi,
        scattered_photon_direction=photon_dir,
        recoil_electron_momentum_eVc=recoil_p,
        conservation_residual_eV=residual,
    )


def compton_tmax_eV(incident_photon_energy_eV: float) -> float:
    alpha = incident_photon_energy_eV / ME_C2_EV
    return incident_photon_energy_eV * (2.0 * alpha) / (1.0 + 2.0 * alpha)


def sample_brems_angle_geant4_tsai(parent_kinetic_energy_eV: float, rng: random.Random) -> BremsAngle:
    """Sample the Geant4/Tsai brems photon angular proxy used by G4.

    This is the Geant4 documented f(u)=C(u exp(-a u) + d u exp(-3 a u))
    model with a=0.625, d=27. The incoming electron is assumed along +z;
    the runtime should rotate the result to the parent direction.
    """
    if parent_kinetic_energy_eV <= 0.0:
        raise ValueError("parent_kinetic_energy_eV must be positive")
    a = 0.625
    d = 27.0
    # Geant4 text uses E in GeV for the angular mapping u = E theta / m.
    # Use total electron energy for E.
    total_energy_eV = parent_kinetic_energy_eV + ME_C2_EV
    total_energy_GeV = total_energy_eV * 1.0e-9
    m_GeV = ME_C2_EV * 1.0e-9
    umax = total_energy_GeV * PI / m_GeV
    while True:
        b = a if rng.random() < 9.0 / (9.0 + d) else 3.0 * a
        u = -math.log(max(1e-300, rng.random() * rng.random())) / b
        if u <= umax:
            break
    theta = u * m_GeV / total_energy_GeV
    theta = min(theta, PI)
    phi = 2.0 * PI * rng.random()
    return BremsAngle(theta_rad=theta, phi_rad=phi, cos_theta=math.cos(theta), u=u)


def annihilation_cross_section_free_electron_m2(positron_kinetic_energy_eV: float) -> float:
    """Two-photon e+ annihilation cross section on an electron at rest.

    Formula is expressed in terms of the positron Lorentz factor gamma.
    It is appropriate for in-flight annihilation rate estimates; at-rest
    annihilation final-state sampling should use two back-to-back 511 keV photons.
    """
    if positron_kinetic_energy_eV < 0.0:
        raise ValueError("positron_kinetic_energy_eV must be non-negative")
    gamma = 1.0 + positron_kinetic_energy_eV / ME_C2_EV
    if gamma <= 1.0 + 1e-12:
        # The in-flight cross section diverges as 1/beta; production runtimes
        # should switch to at-rest annihilation when the positron is thermalized.
        gamma = 1.0 + 1e-12
    beta = math.sqrt(max(0.0, 1.0 - 1.0 / (gamma * gamma)))
    g2m1 = gamma * gamma - 1.0
    sqrt_g2m1 = gamma * beta
    term = ((gamma * gamma + 4.0 * gamma + 1.0) / g2m1) * math.log(gamma + sqrt_g2m1) - (gamma + 3.0) / sqrt_g2m1
    sigma = PI * RE_M * RE_M / (gamma + 1.0) * term
    return max(0.0, sigma)


def sample_annihilation_at_rest(rng: random.Random) -> AnnihilationAtRestEvent:
    mu = 2.0 * rng.random() - 1.0
    phi = 2.0 * PI * rng.random()
    d1 = _unit_from_costheta_phi(mu, phi)
    d2 = (-d1[0], -d1[1], -d1[2])
    return AnnihilationAtRestEvent(
        photon1_energy_eV=ME_C2_EV,
        photon2_energy_eV=ME_C2_EV,
        photon1_direction=d1,
        photon2_direction=d2,
    )


def beta_pc_MeV(kinetic_energy_eV: float) -> Tuple[float, float]:
    t = kinetic_energy_eV * 1.0e-6
    total = t + ME_C2_MEV
    pc = math.sqrt(max(0.0, t * (t + 2.0 * ME_C2_MEV)))
    beta = pc / total if total > 0.0 else 0.0
    return beta, pc


def highland_theta0_rad(kinetic_energy_eV: float, step_m: float, radiation_length_m: float, charge_abs: float = 1.0) -> float:
    """Highland-Lynch-Dahl projected RMS scattering angle for a step.

    This is an engineering multiple-scattering contract/sanity model; a final
    low-energy e± transport implementation should use a dedicated Goudsmit-
    Saunderson/Wentzel/single-scattering model.
    """
    if step_m <= 0.0 or radiation_length_m <= 0.0:
        return 0.0
    beta, pc = beta_pc_MeV(kinetic_energy_eV)
    if beta <= 0.0 or pc <= 0.0:
        return math.inf
    x = step_m / radiation_length_m
    if x <= 0.0:
        return 0.0
    correction = 1.0 + 0.038 * math.log(x)
    return (13.6 / (beta * pc)) * charge_abs * math.sqrt(x) * correction

@dataclass(frozen=True)
class AnnihilationInFlightEvent:
    photon1_energy_eV: float
    photon2_energy_eV: float
    photon1_direction: Vector3
    photon2_direction: Vector3
    energy_residual_eV: float


@dataclass(frozen=True)
class WentzelMoliereScatter:
    theta_x_rad: float
    theta_y_rad: float
    large_angle_tail: bool
    tail_theta_rad: float
    tail_phi_rad: float


def sample_annihilation_in_flight(positron_kinetic_energy_eV: float, rng: random.Random) -> AnnihilationInFlightEvent:
    """Sample e+e- -> 2 gamma with the atomic electron initially at rest.

    Incoming positron is along +z. The two photons are isotropic in the CM and
    boosted to the lab, conserving total energy exactly to roundoff.
    """
    gamma_p = 1.0 + max(0.0, positron_kinetic_energy_eV) / ME_C2_EV
    beta_p = math.sqrt(max(0.0, 1.0 - 1.0 / (gamma_p * gamma_p)))
    total_lab = (gamma_p + 1.0) * ME_C2_EV
    beta_cm = math.sqrt(max(0.0, gamma_p * gamma_p - 1.0)) / (gamma_p + 1.0)
    gamma_cm = 1.0 / math.sqrt(max(1.0e-300, 1.0 - beta_cm * beta_cm))
    e_star = ME_C2_EV * math.sqrt(0.5 * (gamma_p + 1.0))
    mu_star = 2.0 * rng.random() - 1.0
    phi = 2.0 * PI * rng.random()
    sin_star = math.sqrt(max(0.0, 1.0 - mu_star * mu_star))
    e1 = gamma_cm * e_star * (1.0 + beta_cm * mu_star)
    e2 = total_lab - e1
    p1_para = gamma_cm * e_star * (mu_star + beta_cm)
    p1_perp = e_star * sin_star
    p2_para = gamma_cm * e_star * (-mu_star + beta_cm)
    p2_perp = -p1_perp
    mu1 = max(-1.0, min(1.0, p1_para / max(e1, 1.0e-300)))
    mu2 = max(-1.0, min(1.0, p2_para / max(e2, 1.0e-300)))
    d1 = _unit_from_costheta_phi(mu1, phi)
    d2 = _unit_from_costheta_phi(mu2, phi + PI)
    return AnnihilationInFlightEvent(
        photon1_energy_eV=e1,
        photon2_energy_eV=e2,
        photon1_direction=d1,
        photon2_direction=d2,
        energy_residual_eV=total_lab - e1 - e2,
    )


def sample_wentzel_moliere_scatter(theta_rms_rad: float, rng: random.Random, tail_probability: float = 0.0) -> WentzelMoliereScatter:
    """Sample a projected Moliere core plus optional screened-Wentzel tail.

    The core is Gaussian in the projected angles.  The tail uses a finite-range
    screened Rutherford inverse-CDF in theta^2; the runtime should rotate the
    resulting kick around the charged-particle direction.
    """
    theta_rms_rad = max(0.0, theta_rms_rad)
    tail_probability = max(0.0, min(1.0, tail_probability))
    if rng.random() < tail_probability:
        theta_min = 0.02
        theta_max = 0.50
        theta_screen = max(1.0e-6, 0.10 * max(theta_rms_rad, 1.0e-6))
        y0 = theta_min * theta_min
        y1 = theta_max * theta_max
        a = theta_screen * theta_screen
        u = rng.random()
        inv_y = 1.0 / (y0 + a) - u * (1.0 / (y0 + a) - 1.0 / (y1 + a))
        theta = math.sqrt(max(0.0, 1.0 / inv_y - a))
        phi = 2.0 * PI * rng.random()
        return WentzelMoliereScatter(
            theta_x_rad=theta * math.cos(phi),
            theta_y_rad=theta * math.sin(phi),
            large_angle_tail=True,
            tail_theta_rad=theta,
            tail_phi_rad=phi,
        )
    u1 = max(1.0e-16, rng.random())
    u2 = rng.random()
    r = math.sqrt(-2.0 * math.log(u1))
    phi = 2.0 * PI * u2
    return WentzelMoliereScatter(
        theta_x_rad=theta_rms_rad * r * math.cos(phi),
        theta_y_rad=theta_rms_rad * r * math.sin(phi),
        large_angle_tail=False,
        tail_theta_rad=0.0,
        tail_phi_rad=0.0,
    )
