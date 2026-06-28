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


def _unit_from_costheta_phi(mu: float, phi: float) -> Vector3:
    mu = max(-1.0, min(1.0, mu))
    sint = math.sqrt(max(0.0, 1.0 - mu * mu))
    return (sint * math.cos(phi), sint * math.sin(phi), mu)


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
