"""Compiled time interpolation for the recorded Love-equivalence surface.

Each kernel contributes c0*f(t-R/c) + c1*df/dt, with linear source-time
interpolation, zero prehistory, and the supplied separate E/B time origins.
Geometry and quadrature coefficients belong to compute_rrea_em_radio.py.
Pins: analytic Coulomb/dipole, causal fronts and axis tests in test_radio_physics.
"""

import numpy as np
from numba import njit, prange


@njit(cache=True, parallel=True)
def retarded_surface_sum(window, steps, origin, source_count, dt,
                         offsets, base, fractions, c_value, c_derivative):
    """Sum one owned time window; independent observer times run in parallel."""
    n_components = c_value.shape[1]
    value_out = np.zeros((len(steps), n_components))
    derivative_out = np.zeros_like(value_out)
    for i in prange(len(steps)):
        step = steps[i]
        for j in range(len(offsets)):
            k = step + base[j]
            if k < 0:
                continue
            fraction = fractions[j]
            if k >= source_count - 1:
                k, fraction = source_count - 2, 1.
            f0 = window[k - origin, offsets[j]]
            difference = window[k - origin + 1, offsets[j]] - f0
            value = f0 + fraction * difference
            derivative = difference / dt
            for c in range(n_components):
                value_out[i, c] += c_value[j, c] * value
                derivative_out[i, c] += c_derivative[j, c] * derivative
    return value_out, derivative_out
