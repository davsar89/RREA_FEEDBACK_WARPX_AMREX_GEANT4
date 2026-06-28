#!/usr/bin/env python3
"""Deterministic checks for Gourbin transport guard math."""

from __future__ import annotations

import math


ELECTRON_REST_ENERGY_EV = 510_998.95
C_M_PER_S = 299_792_458.0


def selected_subcycles(max_tau: float, target_tau: float = 0.05, cap: int = 256) -> tuple[int, bool]:
    requested = max(1, math.ceil(max_tau / max(target_tau, 1.0e-12)))
    return min(requested, cap), requested > cap


def proper_velocity_from_kinetic_ev(kinetic_ev: float) -> float:
    gamma = 1.0 + max(kinetic_ev, 0.0) / ELECTRON_REST_ENERGY_EV
    return C_M_PER_S * math.sqrt(max(gamma * gamma - 1.0, 0.0))


def kinetic_ev_from_proper_velocity(u: float) -> float:
    gamma = math.sqrt(1.0 + (u / C_M_PER_S) ** 2)
    return (gamma - 1.0) * ELECTRON_REST_ENERGY_EV


def assert_close(lhs: float, rhs: float, rel: float = 1.0e-12) -> None:
    scale = max(abs(lhs), abs(rhs), 1.0)
    if abs(lhs - rhs) > rel * scale:
        raise AssertionError(f"{lhs} != {rhs}")


def main() -> None:
    for tau, expected in [(0.0, 1), (0.049, 1), (0.051, 2), (2.5, 50)]:
        count, capped = selected_subcycles(tau)
        assert count == expected
        assert not capped
    count, capped = selected_subcycles(20.0, target_tau=0.05, cap=256)
    assert count == 256
    assert capped

    for kinetic_ev in [1.0e5, 1.0e6, 1.0e7, 1.0e8]:
        u = proper_velocity_from_kinetic_ev(kinetic_ev)
        recovered = kinetic_ev_from_proper_velocity(u)
        assert_close(recovered, kinetic_ev, rel=2.0e-14)

        gamma = 1.0 + kinetic_ev / ELECTRON_REST_ENERGY_EV
        beta = math.sqrt(max(1.0 - 1.0 / (gamma * gamma), 0.0))
        assert_close(u, gamma * beta * C_M_PER_S, rel=2.0e-14)

    print("gourbin_transport_guard_math_passed")


if __name__ == "__main__":
    main()
