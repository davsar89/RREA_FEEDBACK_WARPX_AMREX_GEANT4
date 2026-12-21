"""Committed pin for the PARMA continuous cosmic-ray source module.

Synthetic tables only -- no Fortran, no probe.  The number balance
Q_s(>E) = streaming + chi (L_s - B_s), with its unit conversions, is verified
against closed forms: continuous drag, a discrete absorber, events that lower
a primary by less than one grid interval, births from another species and from
stopped positrons, and the streaming term and face inflow of a linear zenith
law.  Macro allocation between the charged species is proportional to
physical rate; every sampling channel is an exact stratified quantile set per
species of a CDF built here from the table; grids are compared with doubled
resolution; a longer schedule regenerates the shorter one as its prefix.
"""

from __future__ import annotations

import json
import math
from bisect import bisect_right
from dataclasses import replace
from pathlib import Path

import pytest

from rrea_parma_source import (
    ParmaSourceTable,
    PreparedParmaSource,
    SPECIES,
    SPECIES_SEED_ID,
    SPEED_OF_LIGHT_CM_PER_S,
    _build_grids,
    _density_ratios,
    annihilation_line_flux,
    _production_cumulative,
    _invert_piecewise_linear_density,
    engine_balance,
    ensure_parma_source_table,
    load_parma_source_table,
    parma_source_audit,
    relativistic_beta,
    write_parma_seed_schedule,
    write_parma_source_table,
)
from rrea_profiled_atmosphere import (
    ALTITUDE_AT_Z0_M, DEFAULT_DENSITY_PROFILE, DOMAIN_HEIGHT_M, DOMAIN_RADIUS_M,
    ELECTRON_REST_ENERGY_EV, atmospheric_depth_g_cm2, local_profile, write_seed_schedule)
from rrea_run_support import load_rrea_defaults, DEFAULTS_PATH, required_time_steps
from run_rrea_profiled_video_capture import require_compatible_schedule

MIN_EV = 1.0e5
MAX_EV = 1.0e10
E_MIN, E_MAX = MIN_EV / 1.0e6, MAX_EV / 1.0e6
# phi_s = c_s (E/MeV)^-2: int_E phi dE' = c_s (1/E - 1/E_max).
POWER_LAW = {"electron": 3.0e-4, "positron": 1.0e-4, "photon": 2.0e-2}
# A thin medium: the face inflow is a sizeable share of every stream.
DRAG_EV_PER_M, ABSORPTION_PER_M = 200.0, 2.0e-4
TOP_Z_M = math.nextafter(DOMAIN_HEIGHT_M, 0.0)


def plain_rates(energy_eV, *, drag=DRAG_EV_PER_M) -> dict:
    """A constant continuous drag for e-/e+ and a constant absorber for all
    three species, in the probe's layout; no event leaves a particle."""
    n = len(energy_eV)
    rates = {f"yield_above_per_m_{p}_{s}": [0.0] * (n * (n - 1))
             for p in SPECIES for s in SPECIES}
    rates.update({f"discrete_per_m_{p}": [ABSORPTION_PER_M] * (n - 1) for p in SPECIES})
    rates.update({f"continuous_drag_eV_per_m_{p}": [drag] * n for p in SPECIES[:2]})
    return rates


def synthetic_table(
    *,
    flux={name: (lambda energy_eV, c=c: c * (energy_eV / 1.0e6) ** -2)
          for name, c in POWER_LAW.items()},
    altitude_fn=lambda altitude_km: 1.0,
    ang_fn=lambda mu, energy_eV, altitude_km: 1.0,
    refine: int = 1,
    with_line: bool = False,
    energy_bounds: tuple[float, float] = (MIN_EV, MAX_EV),
) -> ParmaSourceTable:
    """Flux flux[s](E) altitude_fn(z) in the plain-rate medium, chi = 1."""
    altitude_km, energy_eV, angular_energy_eV, mu = _build_grids(
        *energy_bounds, refine
    )
    reference = {name: [flux[name](e) for e in energy_eV] for name in SPECIES}
    rates = plain_rates(energy_eV)
    line = annihilation_line_flux(energy_eV, reference, rates) if with_line else 0.0
    loss, births = engine_balance(energy_eV, reference, rates, line)
    law = [[[ang_fn(m, e, a) for m in mu] for e in angular_energy_eV]
           for a in altitude_km]

    def per_altitude(rows: dict) -> dict:
        return {name: [[altitude_fn(a) * v for v in rows[name]] for a in altitude_km]
                for name in SPECIES}

    return ParmaSourceTable(
        latitude_deg=28.7,
        longitude_deg=-80.8,
        minimum_energy_eV=energy_bounds[0],
        maximum_energy_eV=energy_bounds[1],
        solar_w_index=50.0,
        rigidity_gv=2.0,
        altitude_km=altitude_km,
        energy_eV=energy_eV,
        spec_cm2_s_mev=per_altitude(reference),
        line_flux_cm2_s=[altitude_fn(a) * line for a in altitude_km],
        angular_energy_eV=angular_energy_eV,
        mu=mu,
        angular={5: law, 6: law},
        density_ratio=[1.0 for _ in altitude_km],
        loss_cm3_s=per_altitude(loss),
        births_cm3_s=per_altitude(births),
    )


def piecewise_linear_cdf(x: list[float], density: list[float], value: float) -> float:
    """Forward CDF at value of a density linear between the nodes x."""
    cumulative = [0.0]
    for i in range(1, len(x)):
        cumulative.append(
            cumulative[-1] + 0.5 * (density[i] + density[i - 1]) * (x[i] - x[i - 1]))
    k = min(max(bisect_right(x, value) - 1, 0), len(x) - 2)
    t = (value - x[k]) / (x[k + 1] - x[k])
    partial = (density[k] * t + 0.5 * (density[k + 1] - density[k]) * t * t) * (
        x[k + 1] - x[k])
    return (cumulative[k] + partial) / cumulative[-1]


def read_schedule(path: Path) -> list[dict]:
    import csv

    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def species_rows(rows: list[dict], name: str, *, bath: bool) -> list[dict]:
    return [r for r in rows if int(r["species_id"]) == SPECIES_SEED_ID[name]
            and (r["source_region"] == "parma_column_bath") == bath]


def test_engine_balance_closed_forms():
    _, energy_eV, _, _ = _build_grids(MIN_EV, MAX_EV)
    n = len(energy_eV)
    widths = [hi - lo for lo, hi in zip(energy_eV, energy_eV[1:])]
    thresholds = [math.nextafter(e, math.inf) if j and e == energy_eV[j - 1] else e
                  for j, e in enumerate(energy_eV)]

    def survivors(rate, lowest_primary_eV):
        """Interval means of a yield `rate` from primaries above a bound."""
        return [rate * (min(max((energy_eV[i + 1] - lowest_primary_eV(t)) / widths[i], 0.0), 1.0)
                        if widths[i] else float(energy_eV[i] >= lowest_primary_eV(t)))
                for t in thresholds for i in range(n - 1)]

    # Power laws with drag S, an absorber sigma and photons that leave an
    # electron above T when E' >= 2T (rate kappa):
    #   L(>E) = c [S E^-2 + sigma (1/E - 1/Emax)],
    #   B_e(>E) = kappa c_photon (1/(2E) - 1/Emax),
    # and positrons stopping at the floor leave two photons below m c^2.
    kappa = 0.3
    power = {name: [c * (e / 1.0e6) ** -2 for e in energy_eV]
             for name, c in POWER_LAW.items()}
    rates = plain_rates(energy_eV)
    rates["yield_above_per_m_photon_electron"] = survivors(kappa, lambda t: 2.0 * t)
    loss, births = engine_balance(energy_eV, power, rates)
    for j, e in enumerate(e / 1.0e6 for e in energy_eV[:n // 2]):
        for name, c in POWER_LAW.items():
            assert loss[name][j] == pytest.approx(c * (
                (name != "photon") * 1.0e-8 * DRAG_EV_PER_M * e ** -2
                + 1.0e-2 * ABSORPTION_PER_M * (1.0 / e - 1.0 / E_MAX)), rel=5e-3)
        assert births["electron"][j] == pytest.approx(
            1.0e-2 * kappa * POWER_LAW["photon"] * (0.5 / e - 1.0 / E_MAX), rel=5e-3)
        assert births["positron"][j] == 0.0
        assert births["photon"][j] == (
            2.0e-8 * DRAG_EV_PER_M * power["positron"][0]
            if thresholds[j] <= ELECTRON_REST_ENERGY_EV else 0.0)
    # Events that lower a primary by a fraction f, less than one grid
    # interval, in a flat spectrum: sigma phi T f/(1 - f) cross T per volume,
    # which is phi times the drag sigma f T of those events as f -> 0.
    f = 0.01
    rates = plain_rates(energy_eV, drag=0.0)
    rates["yield_above_per_m_electron_electron"] = survivors(
        ABSORPTION_PER_M, lambda t: t / (1.0 - f))
    loss, births = engine_balance(energy_eV, dict.fromkeys(SPECIES, [1.0] * n), rates)
    for j, t in enumerate(energy_eV[:-1]):
        assert loss["electron"][j] - births["electron"][j] == pytest.approx(
            1.0e-8 * ABSORPTION_PER_M * t * f / (1.0 - f), rel=1e-6)


@pytest.mark.parametrize("nodes", [32, 64, 128])
@pytest.mark.parametrize("slope", [-0.04, 0.04])
def test_exact_line_balance_streaming_and_sampling(monkeypatch, nodes, slope):
    import rrea_parma_source as source
    monkeypatch.setattr(source, "SPECTRAL_ENERGY_NODE_COUNT", nodes)
    a = 0.6
    table = synthetic_table(
        flux={"electron": lambda e: 0.0, "positron": lambda e: 1.0, "photon": lambda e: 0.0},
        altitude_fn=lambda z: 1.0 + slope * (z - 6.0),
        ang_fn=lambda mu, e, z: 1.0 + a * mu, with_line=True)
    phi = 2.0e-6 * DRAG_EV_PER_M / ABSORPTION_PER_M
    assert table.line_flux_cm2_s[0] == pytest.approx(phi, rel=1e-12)
    prepared = PreparedParmaSource(table)
    for iz, line in enumerate(table.line_flux_cm2_s):
        assert table.loss_cm3_s["photon"][iz] == pytest.approx(table.births_cm3_s["photon"][iz], rel=1e-12)
        assert prepared.bath_density_cm3["photon"][iz] == pytest.approx(line / SPEED_OF_LIGHT_CM_PER_S, rel=1e-12)
        assert prepared.balance["photon"]["streaming"][iz][0] == pytest.approx(-phi * slope * a / 3e5, rel=2e-4)
        assert prepared.production_rate["photon"][iz] == pytest.approx(max(-phi * slope * a / 3e5, 0.0), rel=2e-4)
    for region, iz, sign in (("bottom", 0, -1), ("top", -1, 1)):
        assert prepared.face_rate_cm2_s["photon"][region] == pytest.approx(
            table.line_flux_cm2_s[iz] * (0.25 + sign * a / 6), rel=2e-4)
    for region in ("bath", "top", "bottom") + (("cylinder",) if slope < 0 else ()):
        for z in (6.0, 9.123, 16.0):
            assert {prepared.sample_energy_eV("photon", region, (i + 0.5) / 31, z)
                    for i in range(31)} == {ELECTRON_REST_ENERGY_EV}


def test_line_fraction_between_altitudes_and_projected_counts():
    # The continuous inverse must also retain precision as a slope vanishes.
    assert _invert_piecewise_linear_density([0., 1.], [1., 1. + 1e-12],
        [0., 1. + 0.5e-12], 0.37) == pytest.approx(0.37, abs=2e-13)
    assert _invert_piecewise_linear_density([0., 1., 2., 3.], [1., 0., 0., 1.],
        [0., 0.5, 0.5, 1.], 0.5) == 2.0
    table = synthetic_table(with_line=True)
    # Vary the atom independently of the continuum to expose quantile blending.
    table = replace(table, line_flux_cm2_s=[(i + 1) ** 2 for i in range(len(table.altitude_km))])
    prepared = PreparedParmaSource(table)
    z = 0.25 * table.altitude_km[0] + 0.75 * table.altitude_km[1]
    continuum = prepared.bath_density_cm3["photon"][0] * SPEED_OF_LIGHT_CM_PER_S - 1.0
    expected = 3.25 / (3.25 + continuum)
    energies = [prepared.sample_energy_eV("photon", "bath", (i + 0.5) / 2000, z) for i in range(2000)]
    assert energies.count(ELECTRON_REST_ENERGY_EV) / 2000 == pytest.approx(expected, abs=1 / 2000)
    # A positive jump is an atom; a negative one is removed by the same envelope
    # as any other negative band. No derivative stencil moves it to neighbours.
    assert _production_cumulative([9, 7, 3, 0]) == [0, 2, 6, 9]
    assert _production_cumulative([9, 3, 7, 0]) == [0, 2, 2, 9]


@pytest.mark.parametrize("bounds", [(1e5, 3e5), (1e6, 1e7),
                                     (ELECTRON_REST_ENERGY_EV, 1e7), (1e5, ELECTRON_REST_ENERGY_EV)])
def test_line_at_or_outside_source_bounds(tmp_path, bounds):
    table = synthetic_table(with_line=True, energy_bounds=bounds)
    has_line = bounds[0] <= ELECTRON_REST_ENERGY_EV <= bounds[1]
    assert bool(table.line_flux_cm2_s[0]) == has_line
    assert table.energy_eV.count(ELECTRON_REST_ENERGY_EV) == (2 if has_line else 0)
    stored = tmp_path / "table.txt"
    write_parma_source_table(table, stored)
    assert load_parma_source_table(stored) == table
    prepared = PreparedParmaSource(table)
    assert all(bounds[0] <= prepared.sample_energy_eV("photon", "bath", (i + 0.5) / 100, 9.0) <= bounds[1]
               for i in range(100))


def test_streaming_and_face_inflow_of_a_linear_zenith_law():
    # Zenith law 1 + a mu (mu = 1 down), flux growing by b per km: the net
    # downward current phi a/3 gains b phi a/3 per km, which the external
    # source does not have to supply, and phi (1/4 +- a/6) enters at the top
    # and bottom faces.
    a, b = 0.6, 0.05
    table = synthetic_table(
        ang_fn=lambda m, e, z: 1.0 + a * m,
        altitude_fn=lambda z: 1.0 + b * (z - ALTITUDE_AT_Z0_M / 1000.0))
    prepared = PreparedParmaSource(table)
    for name, c in POWER_LAW.items():
        flux = c * (1.0 / E_MIN - 1.0 / E_MAX)
        terms = prepared.balance[name]
        for row, loss, births, external in zip(
                terms["streaming"], terms["loss"], terms["births"], terms["external"]):
            assert row[0] == pytest.approx(-(a / 3.0) * b * flux / 1.0e5, rel=5e-3)
            assert external[0] == pytest.approx(row[0] + loss[0] - births[0], rel=1e-12)
        faces = prepared.face_rate_cm2_s[name]
        assert faces["bottom"] == pytest.approx(flux * (0.25 - a / 6.0), rel=5e-3)
        assert faces["top"] == pytest.approx(
            flux * (1.0 + b * DOMAIN_HEIGHT_M / 1000.0) * (0.25 + a / 6.0), rel=5e-3)


def test_rates_weights_and_bath_per_species(tmp_path):
    # Isotropic, uniform in altitude: no streaming, phi/4 through each face,
    # and Q(>E_min) - Q(>E_max) of the plain-rate medium per volume, where the
    # positrons stopping at the floor already supply two photons each.
    table = synthetic_table()
    prepared = PreparedParmaSource(table)
    radius_m = 2000.0
    audit = parma_source_audit(prepared, source_radius_m=radius_m)
    rate, area_cm2 = {}, {}
    for name, c in POWER_LAW.items():
        flux = c * (1.0 / E_MIN - 1.0 / E_MAX)
        volume = 1.0e-2 * ABSORPTION_PER_M * flux + 1.0e-8 * DRAG_EV_PER_M * (
            -2.0 * POWER_LAW["positron"] * E_MIN ** -2 if name == "photon"
            else c * (E_MIN ** -2 - E_MAX ** -2))
        for value in prepared.production_rate[name]:
            assert value == pytest.approx(volume, rel=5e-3)
        entry = audit["species"][name]
        assert entry["source_radius_m"] == (
            DOMAIN_RADIUS_M if name == "photon" else radius_m)
        area_cm2[name] = math.pi * (entry["source_radius_m"] * 100.0) ** 2
        assert entry["physical_particles_per_s"] == pytest.approx(
            area_cm2[name] * (volume * DOMAIN_HEIGHT_M * 100.0 + flux / 2.0), rel=5e-3)
        # The bookkeeping pins below use the module's own rates exactly.
        rate[name] = entry["physical_particles_per_s"]
    # Proportional charged allocation and exact per-species weights; both
    # baths outlast this interval, so each takes its n macros and the stream
    # its share of them.
    n = 400
    stop_time_s = 2.0e-6
    total, audit = write_parma_seed_schedule(
        tmp_path / "s.csv",
        table=table,
        case_id="pin",
        macro_count=n,
        realization_id=0,
        stop_time_s=stop_time_s,
        source_radius_m=radius_m,
    )
    counts = audit["species_macro_counts"]
    share = {group: sum(rate[s] for s in group) * stop_time_s / sum(
                 audit["species"][s]["physical_bath_particles"] for s in group)
             for group in (("electron", "positron"), ("photon",))}
    assert 0.05 < share[("photon",)] < 0.5 < share[("electron", "positron")] < 1.0
    charged = round(n * share[("electron", "positron")])
    electrons = round(charged * rate["electron"] / (rate["electron"] + rate["positron"]))
    assert counts == {"electron": electrons, "positron": charged - electrons,
                      "photon": round(n * share[("photon",)])}
    assert abs(audit["bath_macro_counts"]["photon"] - n) <= n / (2 * counts["photon"]) + 1
    long = write_parma_seed_schedule(
        tmp_path / "long.csv", table=table, case_id="pin", macro_count=n,
        realization_id=0, stop_time_s=100.0 * stop_time_s, source_radius_m=radius_m,
    )[1]["species_macro_counts"]
    assert long["electron"] + long["positron"] == long["photon"] == n
    weights = audit["species_macro_weights"]
    rows = read_schedule(tmp_path / "s.csv")
    injected = 0.0
    for name, c in POWER_LAW.items():
        assert math.isclose(
            weights[name], rate[name] * stop_time_s / counts[name], rel_tol=1e-12)
        # Bath pin: n = phi/(beta c) integrated over the same grids, computed
        # here with an independently coded trapezoid.
        density = [c * (e / 1.0e6) ** -2 / SPEED_OF_LIGHT_CM_PER_S
                   / (1.0 if name == "photon" else relativistic_beta(e))
                   for e in table.energy_eV]
        expected_bath = area_cm2[name] * DOMAIN_HEIGHT_M * 100.0 * sum(
            0.5 * (lo + hi) * (e_hi - e_lo) / 1.0e6 for lo, hi, e_lo, e_hi in zip(
                density, density[1:], table.energy_eV, table.energy_eV[1:]))
        assert math.isclose(
            audit["species"][name]["physical_bath_particles"], expected_bath,
            rel_tol=1e-12), name
        assert audit["bath_macro_counts"][name] == round(expected_bath / weights[name]) > 0
        stream_rows = species_rows(rows, name, bath=False)
        bath_rows = species_rows(rows, name, bath=True)
        assert len(stream_rows) == counts[name]
        assert len(bath_rows) == audit["bath_macro_counts"][name]
        assert all(float(r["time_s"]) == 0.0 for r in bath_rows)
        # The audit weight is the weight of every row: the driver's split floor.
        assert {float(r["weight_real_electrons"])
                for r in stream_rows + bath_rows} == {weights[name]}
        injected += weights[name] * (len(stream_rows) + len(bath_rows))
    assert math.isclose(total, injected, rel_tol=1e-12)


def test_every_channel_is_an_exact_stratified_quantile_set(tmp_path):
    # z-constant table so conditional CDFs equal their node CDFs exactly;
    # species spectra differ so the Latin hypercubes are distinct.
    def law(mu):
        return 1.0 + 0.5 * mu

    table = synthetic_table(
        flux={"electron": lambda e: 1.0e6 / e,
              "positron": lambda e: 0.5e6 / e * (e / 1.0e6) ** -0.2,
              "photon": lambda e: 2.0 * (e / 1.0e6) ** -1.5},
        ang_fn=lambda m, e, a: law(m),
    )
    n = 512
    stop_time_s = 1.0e-5
    radius_m = 2000.0
    path = tmp_path / "schedule.csv"
    _, audit = write_parma_seed_schedule(
        path,
        table=table,
        case_id="quantiles",
        macro_count=n,
        realization_id=3,
        stop_time_s=stop_time_s,
        source_radius_m=radius_m,
    )
    rows = read_schedule(path)
    counts = audit["species_macro_counts"]
    bath_counts = audit["bath_macro_counts"]
    assert min(bath_counts.values()) > 0
    prepared = PreparedParmaSource(table)
    zenith = {"cylinder": [law(m) for m in table.mu],
              "top": [max(m, 0.0) * law(m) for m in table.mu],
              "bottom": [max(-m, 0.0) * law(m) for m in table.mu]}
    zenith["bath"] = zenith["cylinder"]
    for name in SPECIES:
        spectrum = table.spec_cm2_s_mev[name][0]
        # Stream: the birth density q(E) in the volume, the flux spectrum on a
        # face (the inward share of this law is the same at every energy);
        # bath: n = phi/(beta c), c cancels.
        energy_density = {
            "top": spectrum, "bottom": spectrum,
            "bath": [phi / (1.0 if name == "photon" else relativistic_beta(e))
                     for phi, e in zip(spectrum, table.energy_eV)]}
        faces = {region: value / prepared.column_rate_cm2_s[name]
                 for region, value in prepared.face_rate_cm2_s[name].items()}
        species_radius_m = DOMAIN_RADIUS_M if name == "photon" else radius_m
        for bath, block in ((False, counts[name]), (True, bath_counts[name])):
            block_rows = species_rows(rows, name, bath=bath)
            expected = [(i + 0.5) / block for i in range(block)]
            regions = [r["source_region"].removeprefix("parma_column_") for r in block_rows]

            def assert_quantiles(values, label):
                assert len(values) == block, label
                for got, want in zip(sorted(values), expected):
                    assert math.isclose(
                        got, want, rel_tol=0.0, abs_tol=1e-9
                    ), f"{name} bath={bath} {label}"

            altitudes = [float(r["z_m"]) / DOMAIN_HEIGHT_M for r in block_rows]
            if bath:
                # Altitude-independent density: uniform in altitude.
                assert_quantiles(altitudes, "altitude")
            else:
                times = [float(r["time_s"]) / stop_time_s for r in block_rows]
                assert times == sorted(times)
                for got, want in zip(times, expected):
                    assert math.isclose(got, want, rel_tol=1e-12)
                # The faces are the end atoms of the altitude distribution,
                # which is uniform in between.
                assert {"top", "bottom", "cylinder"} == set(regions)
                for (z, region), want in zip(sorted(zip(altitudes, regions)), expected):
                    if region == "bottom":
                        assert z == 0.0 and want < faces["bottom"], name
                    elif region == "top":
                        assert z == TOP_Z_M / DOMAIN_HEIGHT_M and want > 1.0 - faces["top"], name
                    else:
                        z = faces["bottom"] + (1.0 - faces["bottom"] - faces["top"]) * z
                        assert math.isclose(z, want, rel_tol=0.0, abs_tol=1e-9), name
            def energy_quantile(row, region):
                energy = float(row["kinetic_energy_eV"])
                if region != "cylinder":
                    return piecewise_linear_cdf(table.energy_eV, energy_density[region], energy)
                grid, cdf = table.energy_eV, prepared.cumulative[name][region][0]
                j = min(bisect_right(grid, energy) - 1, len(grid) - 2)
                f = (energy - grid[j]) / (grid[j + 1] - grid[j])
                return (cdf[j] + f * (cdf[j + 1] - cdf[j])) / cdf[-1]
            assert_quantiles([energy_quantile(r, region) for r, region in zip(block_rows, regions)], "energy")
            assert_quantiles(
                [piecewise_linear_cdf(table.mu, zenith[region], -float(r["uz"]))
                 for r, region in zip(block_rows, regions)],
                "mu",
            )
            assert_quantiles(
                [(float(r["x_m"]) ** 2 + float(r["y_m"]) ** 2) / species_radius_m ** 2
                 for r in block_rows], "radius")
            for a, b, label in (("y_m", "x_m", "position azimuth"), ("uy", "ux", "direction azimuth")):
                assert_quantiles(
                    [(math.atan2(float(r[a]), float(r[b])) / (2.0 * math.pi)) % 1.0
                     for r in block_rows], label)
    # A different realization permutes differently but keeps the marginals
    # (the radius is the channel whose law does not depend on the region).
    other = tmp_path / "other.csv"
    write_parma_seed_schedule(
        other, table=table, case_id="quantiles", macro_count=n, realization_id=4,
        stop_time_s=stop_time_s, source_radius_m=radius_m)
    radii, other_radii = ([math.hypot(float(r["x_m"]), float(r["y_m"])) for r in schedule]
                          for schedule in (rows, read_schedule(other)))
    assert radii != other_radii
    assert sorted(radii) == pytest.approx(sorted(other_radii))


def test_extensions_keep_the_original_bath_weights_and_events(tmp_path):
    table = synthetic_table(with_line=True)
    interval, radius, count = 2e-6, 2000.0, 40
    arguments = dict(table=table, case_id="extension", macro_count=count,
                     realization_id=7, source_radius_m=radius)
    original = tmp_path / "original.csv"
    _, first = write_parma_seed_schedule(original, stop_time_s=interval, **arguments)
    previous = read_schedule(original)
    bath = [row for row in previous if row["source_region"] == "parma_column_bath"]
    assert bath
    weight = {str(SPECIES_SEED_ID[name]): value
              for name, value in first["species_macro_weights"].items()}
    per_interval = sum(first["species_macro_counts"].values())
    for duration in (1.37 * interval, 2 * interval, 5 * interval):
        target = tmp_path / "extended.csv"
        total, audit = write_parma_seed_schedule(
            target, stop_time_s=duration, sampling_interval_s=interval, **arguments)
        rows = read_schedule(target)
        assert rows[:len(previous)] == previous
        assert [row for row in rows if row["source_region"] == "parma_column_bath"] == bath
        assert len({row["macro_index"] for row in rows}) == len(rows)
        assert all(float(row["time_s"]) < duration for row in rows)
        stream = [row for row in rows if row["source_region"] != "parma_column_bath"]
        assert abs(len(stream) - per_interval * duration / interval) <= 2
        assert all(math.isclose(float(row["weight_real_electrons"]), weight[row["species_id"]],
                                rel_tol=1e-12) for row in rows)
        assert math.isclose(total, sum(weight[row["species_id"]] for row in rows),
                            rel_tol=1e-12)
        assert audit["sampling_interval_s"] == interval
        previous = rows
    photons = [row for row in stream if row["species_id"] == "3"]
    first_energies = [row["kinetic_energy_eV"] for row in photons
                      if float(row["time_s"]) < interval]
    second_energies = [row["kinetic_energy_eV"] for row in photons
                       if interval <= float(row["time_s"]) < 2 * interval]
    assert first_energies != second_energies


@pytest.mark.parametrize("model", ["parma_continuous_column", "parma_plus_1mev_pulse"])
def test_field_epoch_keeps_the_original_injection(tmp_path, monkeypatch, model):
    import sys
    import run_rrea_profiled_video_capture as driver

    output = tmp_path / "capture"
    table = synthetic_table()
    monkeypatch.setattr(driver, "ensure_parma_source_table", lambda *a, **kw: table)
    monkeypatch.setitem(driver.PARMA_CONTINUOUS_SOURCE_DEFAULTS, "macro_count", 32)

    launches = []

    def launch(command, directory, threads, *, provenance, **kwargs):
        launches.append(provenance["resolved_driver_arguments"])
        if not (directory / "command.json").exists():
            (directory / "command.json").write_text(json.dumps(dict(command=command, metadata=provenance)))

    monkeypatch.setattr(driver, "run_command", launch)
    monkeypatch.setattr(driver, "validate_completed_video_capture", lambda *a: 1)
    monkeypatch.setattr(driver, "require_restart_video_config_match", lambda *a: None)
    monkeypatch.setattr(driver, "trim_restart_capture", lambda *a, **kw: {})
    argv = ["run", "--run-root", str(tmp_path), "--output-dir", str(output),
            "--warpx-exe", sys.executable]
    # The restart restates only its field and stop time: the rest is the run's own.
    own = ["--seed-source-model", model, "--macro-count", "32", "--transport-rng-seed", "122",
           "--checkpoint-interval", "500",
           *(["--injected-real-electrons", "1e9"] if model == "parma_plus_1mev_pulse" else [])]
    monkeypatch.setattr(sys, "argv", argv + own + ["--e0-peak-kv-per-m", "105", "--stop-time-s", "1e-5"])
    original = driver.run_capture(driver.parse_args())
    schedule = output / "profiled_video_seed_schedule.csv"
    initial = read_schedule(schedule)

    def checkpoint(step: int) -> None:
        chk = output / f"chk{step:06d}/rrea_checkpoint"
        chk.mkdir(parents=True)
        (chk / "COMPLETE").touch()
        (chk / "metadata.json").write_text(json.dumps({
            "case_id": original["case_id"], "low_energy_cutoff_eV": 1000,
            "video_frame_write_count": 11, "cd_plane_write_count": 0}))

    checkpoint(4000)
    (output / "parma_source_table.txt").touch()
    # The next segment stops exactly on a stream photon of the second interval
    # (stratified times repeat each interval), so its last step passes that seed.
    dt = launches[0]["dt_s"]
    stop = 1e-5 + min(float(r["time_s"]) for r in initial
                      if r["species_id"] == "3" and float(r["time_s"]) > 0)
    restart = argv + ["--e0-peak-kv-per-m", "110", "--restart-checkpoint", "auto"]
    monkeypatch.setattr(sys, "argv", restart + ["--stop-time-s", repr(stop)])
    with pytest.raises(SystemExit, match="ambient field"):
        driver.run_capture(driver.parse_args())
    epoch = ["--restart-epoch-break", "--restart-epoch-reason", "new_field"]
    sys.argv.extend(epoch)
    resumed = driver.run_capture(driver.parse_args())
    extended = read_schedule(schedule)
    assert resumed["case_id"] == original["case_id"]
    kept = ("seed_source_model", "macro_count", "transport_rng_seed", "checkpoint_interval",
            "injected_real_electrons")
    assert [launches[-1][k] for k in kept] == [launches[0][k] for k in kept]
    assert extended[:len(initial)] == initial and len(extended) > len(initial)
    assert all(float(r["time_s"]) >= 1e-5 for r in extended[len(initial):])
    # A seed before that segment's last step ends, even when the engine's clock
    # overshoots it by rounding, was in its schedule: none appears later.
    steps = required_time_steps(stop, dt)
    checkpoint(steps)
    monkeypatch.setattr(sys, "argv", restart + ["--stop-time-s", "2e-5", *epoch])
    driver.run_capture(driver.parse_args())
    final = read_schedule(schedule)
    assert final[:len(extended)] == extended
    assert all(float(r["time_s"]) > steps * dt * (1 + 1e-9) for r in final[len(extended):])


def test_pulse_addition_preserves_parma_and_extends_only_the_stream(tmp_path):
    pulse_count, pulse_weight = 13, 1e12
    table = synthetic_table()
    interval = 1e-5
    parma = dict(table=table, case_id="combined", macro_count=200,
                 realization_id=3, source_radius_m=2000.0, sampling_interval_s=interval)
    pulse = dict(case_id="combined", injection_z_m=1000.0, macro_count=pulse_count,
                 total_weight_real_electrons=pulse_weight, source_radius_m=42.0)
    background = tmp_path / "parma.csv"
    background_total, audit = write_parma_seed_schedule(background, stop_time_s=interval, **parma)
    combined = tmp_path / "combined.csv"
    assert write_seed_schedule(combined, **pulse) == pulse_weight
    total, combined_audit = write_parma_seed_schedule(
        combined, stop_time_s=interval, append_offset=pulse_count, **parma)
    assert total == pytest.approx(background_total)
    assert combined_audit == audit
    rows = read_schedule(combined)
    burst, bath_and_stream = rows[:pulse_count], rows[pulse_count:]
    assert sum(float(r["weight_real_electrons"]) for r in burst) == pytest.approx(pulse_weight)
    assert all(float(r["time_s"]) == 0 and float(r["kinetic_energy_eV"]) == 1e6
               and r["species_id"] == "1" for r in burst)
    assert len({r["macro_index"] for r in rows}) == len(rows)
    assert len(bath_and_stream) == len(read_schedule(background))
    for actual, expected in zip(bath_and_stream, read_schedule(background)):
        assert int(actual["macro_index"]) == int(expected["macro_index"]) + pulse_count
        for key in expected.keys() - {"macro_index"}:
            if key in {"case_id", "source_region"}:
                assert actual[key] == expected[key]
            else:
                assert float(actual[key]) == pytest.approx(float(expected[key]), rel=1e-13, abs=1e-15)
    assert {r["species_id"] for r in bath_and_stream if float(r["time_s"]) == 0} == {"1", "2", "3"}
    extended = tmp_path / "extended.csv"
    write_seed_schedule(extended, **pulse)
    write_parma_seed_schedule(extended, stop_time_s=3 * interval, append_offset=pulse_count, **parma)
    assert require_compatible_schedule(extended, combined, "combined seeds", allow_append=True)
    added = read_schedule(extended)[len(rows):]
    assert all(r["source_region"] != "parma_column_bath" and float(r["time_s"]) >= interval
               for r in added)
    assert {r["species_id"] for r in added if float(r["time_s"]) > 2.9 * interval} == {"1", "2", "3"}


def test_domain_bounds_directions_and_species_columns(tmp_path):
    table = synthetic_table(
        altitude_fn=lambda a: 1.0 + 0.1 * (a - 9.0),
        ang_fn=lambda m, e, a: 1.0 + 0.5 * m,
    )
    stop_time_s = 2.0e-5
    radius_m = 2000.0
    path = tmp_path / "schedule.csv"
    write_parma_seed_schedule(
        path, table=table, case_id="bounds", macro_count=256, realization_id=0,
        stop_time_s=stop_time_s, source_radius_m=radius_m)
    rows = read_schedule(path)
    assert {r["source_region"] for r in rows} == {
        f"parma_column_{region}" for region in ("bath", "cylinder", "top", "bottom")}
    for index, r in enumerate(rows):
        assert int(r["macro_index"]) == index
        assert int(r["species_id"]) in (1, 2, 3)
        assert MIN_EV <= float(r["kinetic_energy_eV"]) <= MAX_EV
        assert 0.0 <= float(r["time_s"]) < stop_time_s
        assert math.hypot(float(r["x_m"]), float(r["y_m"])) < (
            DOMAIN_RADIUS_M if r["species_id"] == "3" else radius_m)
        assert 0.0 <= float(r["z_m"]) < DOMAIN_HEIGHT_M
        ux, uy, uz = float(r["ux"]), float(r["uy"]), float(r["uz"])
        assert math.isclose(
            math.sqrt(ux * ux + uy * uy + uz * uz), 1.0, rel_tol=1e-12
        )
        # A face birth starts on its face and moves into the domain.
        if r["source_region"] == "parma_column_top":
            assert float(r["z_m"]) == TOP_Z_M and uz < 0.0
        if r["source_region"] == "parma_column_bottom":
            assert float(r["z_m"]) == 0.0 and uz > 0.0


def test_grid_refinement_converges_sub_percent():
    arguments = dict(
        flux={"electron": lambda e: (e / 1.0e6) ** -1.8,
              "positron": lambda e: 0.02 * (e / 1.0e6) ** -1.9,
              "photon": lambda e: 4.0 * (e / 1.0e6) ** -1.6},
        altitude_fn=lambda a: 1.0 + 0.08 * (a - 9.0),
        ang_fn=lambda m, e, a: math.exp(1.2 * m))
    base = PreparedParmaSource(synthetic_table(**arguments))
    fine = PreparedParmaSource(synthetic_table(refine=2, **arguments))
    for name in SPECIES:
        for label, value in (
                ("column birth rate", lambda p: p.column_rate_cm2_s[name]),
                ("volume births at the floor", lambda p: p.production_rate[name][0]),
                ("top inflow", lambda p: p.face_rate_cm2_s[name]["top"]),
                ("bath column", lambda p: p.bath_column_cm2[name])):
            assert value(base) == pytest.approx(value(fine), rel=0.01), f"{name} {label}"


def test_stored_table_reloads_and_echo_fails_closed(tmp_path):
    table = synthetic_table(with_line=True)
    stored = tmp_path / "parma_source_table.txt"
    write_parma_source_table(table, stored)
    query = dict(latitude_deg=28.7, longitude_deg=-80.8, minimum_energy_eV=MIN_EV,
                 maximum_energy_eV=MAX_EV, probe=Path("unused"), transport_config=Path("unused"))
    assert ensure_parma_source_table(stored, **query) == table
    with pytest.raises(SystemExit, match="latitude_deg"):
        ensure_parma_source_table(stored, **{**query, "latitude_deg": 60.0})
    cfg = tmp_path / "transport.json"
    cfg.write_text(json.dumps({"reference_density_kg_m3": 1.225}), encoding="utf-8")
    atmosphere = {**query, "density_profile": DEFAULT_DENSITY_PROFILE, "transport_config": cfg}
    with pytest.raises(SystemExit, match="density_ratio"):
        ensure_parma_source_table(stored, **atmosphere)
    # A warmer profile top leaves every node density but moves PARMA's depth X(z).
    alt_m = [1000.0 * a for a in table.altitude_km]
    write_parma_source_table(replace(
        table, density_ratio=_density_ratios(table.altitude_km, DEFAULT_DENSITY_PROFILE, cfg),
        atmospheric_depth_g_cm2=atmospheric_depth_g_cm2(alt_m, DEFAULT_DENSITY_PROFILE)), stored)
    assert ensure_parma_source_table(stored, **atmosphere) == load_parma_source_table(stored)
    rows = [line.split(",") for line in DEFAULT_DENSITY_PROFILE.read_text().splitlines()]
    k = rows[0].index("temperature_K")
    rows[-1][k] = str(float(rows[-1][k]) + 10.0)
    (warmer := tmp_path / "warmer_top.csv").write_text("\n".join(map(",".join, rows)) + "\n")
    with pytest.raises(SystemExit, match="atmospheric_depth"):
        ensure_parma_source_table(stored, **{**atmosphere, "density_profile": warmer})


def test_recorded_profile_is_used_or_refused(tmp_path):
    # A moved capture finds its profile by name; PARMA's depth reads the run's.
    assert local_profile(tmp_path / DEFAULT_DENSITY_PROFILE.name) == DEFAULT_DENSITY_PROFILE
    with pytest.raises(SystemExit, match="not in"):
        local_profile(tmp_path / "absent.csv")
    with pytest.raises(FileNotFoundError):
        atmospheric_depth_g_cm2([12000.0], tmp_path / "absent.csv")


def test_defaults_validation_rejects_bad_parma_blocks(tmp_path):
    def rejected(mutate, match):
        payload = json.loads(DEFAULTS_PATH.read_text(encoding="utf-8"))
        mutate(payload)
        candidate = tmp_path / "defaults.json"
        candidate.write_text(json.dumps(payload), encoding="utf-8")
        with pytest.raises(SystemExit, match=match):
            load_rrea_defaults(candidate)

    rejected(
        lambda p: p.update(seed_source_model="coleman_dwyer_7p2mev"),
        "seed_source_model",
    )
    rejected(
        lambda p: p["parma_continuous_source"].update(latitude_deg=95.0),
        "latitude_deg",
    )
    rejected(
        lambda p: p["parma_continuous_source"].update(minimum_energy_eV=1.0e4),
        "minimum_energy_eV",
    )
    rejected(
        lambda p: p["parma_continuous_source"].update(macro_count=0),
        "macro_count",
    )
