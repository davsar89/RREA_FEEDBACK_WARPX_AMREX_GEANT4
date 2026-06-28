"""Prototype event logic for a future custom RREA collision operator.

This is not wired into WarpX. It exists to make the Stage B physics extension
explicit: continuous losses, hard ionization sampling, secondary creation, and
population control are separated from the Stage A background_mcc deck.
"""

from __future__ import annotations

from dataclasses import dataclass
import math
import random


ME_C2_EV = 510_998.95
CLIGHT = 299_792_458.0


@dataclass
class Electron:
    z_m: float
    kinetic_ev: float
    weight: float = 1.0


def beta_from_kinetic_ev(kinetic_ev: float) -> float:
    gamma = 1.0 + kinetic_ev / ME_C2_EV
    return math.sqrt(max(1.0 - 1.0 / (gamma * gamma), 0.0))


def hard_ionization_cross_section_m2(kinetic_ev: float) -> float:
    threshold = 10_000.0
    if kinetic_ev <= threshold:
        return 0.0
    x = kinetic_ev / threshold
    return 1.0e-24 * math.log(x) / x


def stopping_loss_ev_per_m(kinetic_ev: float, density_ratio: float) -> float:
    # Placeholder scale for dry air near STP. Replace with ESTAR interpolation.
    floor = 2.0e5
    relativistic_softening = 1.0 / (1.0 + kinetic_ev / 5.0e7)
    return density_ratio * floor * relativistic_softening


def sample_secondary_energy_ev(primary_kinetic_ev: float, rng: random.Random) -> float:
    # Moller-like crude 1/E sampling between 10 keV and half the primary energy.
    low = 10_000.0
    high = max(low, 0.5 * primary_kinetic_ev)
    u = rng.random()
    return low * (high / low) ** u


def advance_population(
    electrons: list[Electron],
    dz_m: float,
    *,
    efield_v_per_m: float,
    density_m3: float = 2.5e25,
    density_ratio: float = 1.0,
    rng: random.Random | None = None,
    max_particles: int = 200_000,
) -> list[Electron]:
    rng = rng or random.Random()
    gained_ev = efield_v_per_m * dz_m
    next_electrons: list[Electron] = []

    for electron in electrons:
        kinetic_ev = max(
            0.0,
            electron.kinetic_ev
            + gained_ev
            - stopping_loss_ev_per_m(electron.kinetic_ev, density_ratio) * dz_m,
        )
        beta = beta_from_kinetic_ev(kinetic_ev)
        sigma = hard_ionization_cross_section_m2(kinetic_ev)
        probability = 1.0 - math.exp(-density_m3 * sigma * dz_m / max(beta, 1.0e-6))

        if rng.random() < probability and kinetic_ev > 20_000.0:
            secondary_ev = sample_secondary_energy_ev(kinetic_ev, rng)
            kinetic_ev = max(10_000.0, kinetic_ev - secondary_ev - 34.0)
            next_electrons.append(
                Electron(electron.z_m + dz_m, secondary_ev, electron.weight)
            )

        next_electrons.append(Electron(electron.z_m + dz_m, kinetic_ev, electron.weight))

    if len(next_electrons) > max_particles:
        stride = math.ceil(len(next_electrons) / max_particles)
        thinned = next_electrons[::stride]
        factor = len(next_electrons) / len(thinned)
        for electron in thinned:
            electron.weight *= factor
        return thinned
    return next_electrons

