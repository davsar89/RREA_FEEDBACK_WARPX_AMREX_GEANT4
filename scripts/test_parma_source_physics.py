"""Committed pin for the PARMA continuous-column e-/e+ source module.

Synthetic tables only -- no Fortran, no upstream clone.  The CSDA birth rate
Q(>E) = chi (phi(E) S - B(>E)) (including the unit conversions) is verified
against its closed form per species, with and without the engine's own hard
events B; macro allocation
between the species is proportional to physical rate; every sampling channel
is an exact stratified quantile set per species of a CDF built here from the
table, independently of the sampler; grids are compared with doubled
resolution; a longer schedule regenerates the shorter one as its prefix.
"""

from __future__ import annotations

import json
import math
from bisect import bisect_right
from pathlib import Path

import pytest

from rrea_parma_source import (
    ParmaSourceTable,
    PreparedParmaSource,
    SPECIES_SEED_ID,
    SPEED_OF_LIGHT_CM_PER_S,
    _build_grids,
    ensure_parma_source_table,
    hard_event_births,
    load_parma_source_table,
    parma_source_audit,
    relativistic_beta,
    write_parma_seed_schedule,
    write_parma_source_table,
)
from rrea_profiled_atmosphere import ALTITUDE_AT_Z0_M, DOMAIN_HEIGHT_M, write_seed_schedule
from rrea_run_support import load_rrea_defaults, DEFAULTS_PATH
from run_rrea_profiled_video_capture import require_compatible_schedule

MIN_EV = 1.0e5
MAX_EV = 1.0e10


def synthetic_table(
    *,
    electron_fn=lambda energy_eV, altitude_km: (energy_eV / 1.0e6) ** -2,
    positron_fn=lambda energy_eV, altitude_km: 0.5 * (energy_eV / 1.0e6) ** -2,
    ang_fn=lambda mu, energy_eV, altitude_km: 1.0,
    refine: int = 1,
    stopping: float = 2.0e5,
    kernel: dict | None = None,
) -> ParmaSourceTable:
    altitude_km, energy_eV, angular_energy_eV, mu = _build_grids(
        MIN_EV, MAX_EV, refine
    )
    electron = [[electron_fn(e, a) for e in energy_eV] for a in altitude_km]
    positron = [[positron_fn(e, a) for e in energy_eV] for a in altitude_km]
    births = [hard_event_births(energy_eV, e, p, kernel) if kernel
              else dict.fromkeys(("electron", "positron"), [0.0] * len(energy_eV))
              for e, p in zip(electron, positron)]
    return ParmaSourceTable(
        latitude_deg=28.7,
        longitude_deg=-80.8,
        minimum_energy_eV=MIN_EV,
        maximum_energy_eV=MAX_EV,
        solar_w_index=50.0,
        solar_status=1,
        rigidity_gv=2.0,
        altitude_km=altitude_km,
        depth_g_cm2=[100.0 for _ in altitude_km],
        energy_eV=energy_eV,
        electron_spec_cm2_s_mev=electron,
        positron_spec_cm2_s_mev=positron,
        angular_energy_eV=angular_energy_eV,
        mu=mu,
        angular=[
            [[ang_fn(m, e, a) for m in mu] for e in angular_energy_eV]
            for a in altitude_km
        ],
        stopping_eV_per_m_stp=[stopping for _ in energy_eV],
        density_ratio=[1.0 for _ in altitude_km],
        hard_births_cm3_s={name: [row[name] for row in births] for name in births[0]},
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


def test_csda_birth_rate_pin_per_species(tmp_path):
    # phi_s = c_s (E/MeV)^-2 with constant drag S and chi = 1: births above E
    # are Q(>E) = c_s S (E/MeV)^-2 per cm^3 s at every altitude, independent
    # of the column height (a phi/H source would scale as 1/H).  The engine's
    # own hard events come off that.  A knock-on kernel k (1/T - 2/E') for
    # E' > 2T (E in MeV, k in MeV/m) gives the births above T
    # int phi Sigma dE' = c k [1/(4T^2) - 1/(T Emax) + 1/Emax^2], and a
    # constant annihilation inverse length a loses c a (1/E - 1/Emax)
    # positrons above E.  The zero kernel is the plain CSDA pin.
    c_electron, c_positron, stopping = 3.0e-4, 1.0e-4, 2.0e5
    _, energy_eV, _, _ = _build_grids(MIN_EV, MAX_EV)
    e_min, e_max = MIN_EV / 1.0e6, MAX_EV / 1.0e6
    shape = [max(1.0e6 / t - 2.0e6 / e, 0.0) for t in energy_eV for e in energy_eV]
    for k_moller, k_bhabha, annihilation in ((0.0, 0.0, 0.0), (0.2, 0.3, 0.5)):
        table = synthetic_table(
            electron_fn=lambda e, a: c_electron * (e / 1.0e6) ** -2,
            positron_fn=lambda e, a: c_positron * (e / 1.0e6) ** -2,
            stopping=stopping,
            kernel={"moller_above_per_m": [k_moller * v for v in shape],
                    "bhabha_above_per_m": [k_bhabha * v for v in shape],
                    "annihilation_per_m": [annihilation] * len(energy_eV)},
        )
        prepared = PreparedParmaSource(table)
        per_volume = stopping * 1.0e-8 * (e_min ** -2 - e_max ** -2)
        expected = {
            "electron": c_electron * per_volume
            - 1.0e-2 * (c_electron * k_moller + c_positron * k_bhabha)
            * (0.25 / e_min ** 2 - 1.0 / (e_min * e_max) + e_max ** -2),
            "positron": c_positron * (
                per_volume + 1.0e-2 * annihilation * (1.0 / e_min - 1.0 / e_max)),
        }
        for name, wanted in expected.items():
            for rate in prepared.production_rate[name]:
                assert rate == pytest.approx(wanted, rel=5e-3)
    write_parma_source_table(table, tmp_path / "table.txt")
    assert load_parma_source_table(tmp_path / "table.txt") == table
    radius_m = 2000.0
    audit = parma_source_audit(prepared, source_radius_m=radius_m)
    area_cm2 = math.pi * (radius_m * 100.0) ** 2
    column_cm3 = area_cm2 * DOMAIN_HEIGHT_M * 100.0
    assert audit["physical_electrons_per_s"] == pytest.approx(
        column_cm3 * expected["electron"], rel=5e-3)
    assert audit["physical_positrons_per_s"] == pytest.approx(
        column_cm3 * expected["positron"], rel=5e-3)
    # The bookkeeping pins below use the module's own rates exactly.
    expected_e = audit["physical_electrons_per_s"]
    expected_p = audit["physical_positrons_per_s"]
    assert math.isclose(
        audit["physical_particles_per_s_total"],
        expected_e + expected_p,
        rel_tol=1e-12,
    )
    half = parma_source_audit(prepared, source_radius_m=radius_m / 2.0)
    assert math.isclose(
        half["physical_particles_per_s_total"],
        (expected_e + expected_p) / 4.0,
        rel_tol=1e-12,
    )
    # Proportional macro allocation and exact per-species weights.
    n = 400
    stop_time_s = 2.0e-4
    total, audit = write_parma_seed_schedule(
        tmp_path / "s.csv",
        table=table,
        case_id="pin",
        macro_count=n,
        realization_id=0,
        stop_time_s=stop_time_s,
        source_radius_m=radius_m,
    )
    expected_stream_total = (expected_e + expected_p) * stop_time_s
    assert math.isclose(
        total,
        expected_stream_total + audit["bath_injected_real_particles"],
        rel_tol=1e-12,
    )
    counts = audit["species_macro_counts"]
    assert counts["electron"] + counts["positron"] == n
    assert counts["electron"] == round(
        n * expected_e / (expected_e + expected_p)
    )
    weights = audit["species_macro_weights"]
    assert math.isclose(
        weights["electron"],
        expected_e * stop_time_s / counts["electron"],
        rel_tol=1e-12,
    )
    assert math.isclose(
        weights["positron"],
        expected_p * stop_time_s / counts["positron"],
        rel_tol=1e-12,
    )
    # Bath pin: n = phi/(beta c) integrated over the same grids, computed
    # here with an independently coded trapezoid.
    energy_mev = [e / 1.0e6 for e in energy_eV]
    for name, c_species in (
        ("electron", c_electron), ("positron", c_positron)
    ):
        density_integral = 0.0
        for i in range(1, len(energy_mev)):
            lo = c_species * energy_mev[i - 1] ** -2 / (
                relativistic_beta(energy_eV[i - 1]) * SPEED_OF_LIGHT_CM_PER_S
            )
            hi = c_species * energy_mev[i] ** -2 / (
                relativistic_beta(energy_eV[i]) * SPEED_OF_LIGHT_CM_PER_S
            )
            density_integral += 0.5 * (lo + hi) * (
                energy_mev[i] - energy_mev[i - 1]
            )
        expected_bath = area_cm2 * density_integral * DOMAIN_HEIGHT_M * 100.0
        assert math.isclose(
            audit["species"][name]["physical_bath_particles"],
            expected_bath,
            rel_tol=1e-12,
        ), name
        assert audit["bath_macro_counts"][name] == round(
            expected_bath / audit["species_macro_weights"][name]
        )
    # Per-species injected weight sums reproduce each species' physics
    # (stream) plus the macro-quantized bath.
    rows = read_schedule(tmp_path / "s.csv")
    for name, expected_rate in (
        ("electron", expected_e), ("positron", expected_p)
    ):
        stream_rows = [
            r for r in rows
            if int(r["species_id"]) == SPECIES_SEED_ID[name]
            and r["source_region"] == "parma_column_cylinder"
        ]
        bath_rows = [
            r for r in rows
            if int(r["species_id"]) == SPECIES_SEED_ID[name]
            and r["source_region"] == "parma_column_bath"
        ]
        assert len(stream_rows) == counts[name]
        assert len(bath_rows) == audit["bath_macro_counts"][name]
        assert all(float(r["time_s"]) == 0.0 for r in bath_rows)
        injected = sum(float(r["weight_real_electrons"]) for r in stream_rows)
        assert math.isclose(
            injected, expected_rate * stop_time_s, rel_tol=1e-9
        )


def test_every_channel_is_an_exact_stratified_quantile_set(tmp_path):
    # z-constant table so conditional CDFs equal their node CDFs exactly;
    # species spectra differ so the two Latin hypercubes are distinct.
    table = synthetic_table(
        electron_fn=lambda e, a: 1.0e6 / e,
        positron_fn=lambda e, a: 0.5e6 / e * (e / 1.0e6) ** -0.2,
        ang_fn=lambda m, e, a: 1.0 + 0.5 * m,
    )
    n = 512
    # Short enough that the t=0 bath gets macros of its own (none at 2e-4 s).
    stop_time_s = 1.0e-7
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
    assert len(rows) == n + sum(bath_counts.values())
    assert min(bath_counts.values()) > 0
    prepared = PreparedParmaSource(table)
    altitude_lo, altitude_hi = table.altitude_km[0], table.altitude_km[-1]
    for name in ("electron", "positron"):
        # Stream: the birth density q(E); bath: n = phi/(beta c), c cancels.
        bath_density = [phi / relativistic_beta(e) for phi, e in
                        zip(table.species_spec(name)[0], table.energy_eV)]
        for region, block, energy_density in (
            ("parma_column_cylinder", counts[name], prepared.production[name][0]),
            ("parma_column_bath", bath_counts[name], bath_density),
        ):
            block_rows = [
                r for r in rows
                if int(r["species_id"]) == SPECIES_SEED_ID[name]
                and r["source_region"] == region
            ]
            assert len(block_rows) == block
            expected = [(i + 0.5) / block for i in range(block)]

            def assert_quantiles(values, label):
                assert len(values) == block, label
                for got, want in zip(sorted(values), expected):
                    assert math.isclose(
                        got, want, rel_tol=0.0, abs_tol=1e-9
                    ), f"{name} {region} {label}"

            if region == "parma_column_bath":
                assert all(float(r["time_s"]) == 0.0 for r in block_rows)
            else:
                times = [float(r["time_s"]) / stop_time_s for r in block_rows]
                assert times == sorted(times)
                for got, want in zip(times, expected):
                    assert math.isclose(got, want, rel_tol=1e-12)
            # Altitude-independent rate: uniform in altitude.
            assert_quantiles(
                [
                    ((float(r["z_m"]) + ALTITUDE_AT_Z0_M) / 1000.0 - altitude_lo)
                    / (altitude_hi - altitude_lo)
                    for r in block_rows
                ],
                "altitude",
            )
            assert_quantiles(
                [
                    piecewise_linear_cdf(
                        table.energy_eV, energy_density,
                        float(r["kinetic_energy_eV"]))
                    for r in block_rows
                ],
                "energy",
            )
            # Angular law 1 + mu/2 on [-1, 1]: CDF ((mu + 1) + (mu^2 - 1)/4) / 2.
            assert_quantiles(
                [
                    ((mu + 1.0) + 0.25 * (mu * mu - 1.0)) / 2.0
                    for mu in (-float(r["uz"]) for r in block_rows)
                ],
                "mu",
            )
            assert_quantiles(
                [(float(r["r_m"]) / radius_m) ** 2 for r in block_rows],
                "radius",
            )
            assert_quantiles(
                [float(r["phi_rad"]) / (2.0 * math.pi) for r in block_rows],
                "position azimuth",
            )
            assert_quantiles(
                [
                    (math.atan2(float(r["uy"]), float(r["ux"]))
                     / (2.0 * math.pi)) % 1.0
                    for r in block_rows
                ],
                "direction azimuth",
            )
    # A different realization permutes differently but keeps the marginals.
    other = tmp_path / "other.csv"
    write_parma_seed_schedule(
        other,
        table=table,
        case_id="quantiles",
        macro_count=n,
        realization_id=4,
        stop_time_s=stop_time_s,
        source_radius_m=radius_m,
    )
    energies = [float(r["kinetic_energy_eV"]) for r in rows]
    other_energies = [
        float(r["kinetic_energy_eV"]) for r in read_schedule(other)
    ]
    assert energies != other_energies
    assert sorted(energies) == pytest.approx(sorted(other_energies))


def test_extensions_keep_the_original_bath_weights_and_events(tmp_path):
    table = synthetic_table(electron_fn=lambda energy, altitude: 3e-4 * (energy / 1e6) ** -2,
                            positron_fn=lambda energy, altitude: 1e-4 * (energy / 1e6) ** -2)
    interval, radius, count = 2e-4, 2000.0, 40
    arguments = dict(table=table, case_id="extension", macro_count=count,
                     realization_id=7, source_radius_m=radius)
    original = tmp_path / "original.csv"
    _, first = write_parma_seed_schedule(original, stop_time_s=interval, **arguments)
    previous = read_schedule(original)
    bath = [row for row in previous if row["source_region"] == "parma_column_bath"]
    expected_weight = first["physical_particles_per_s_total"] * interval / count
    for duration in (1.37 * interval, 2 * interval, 5 * interval):
        target = tmp_path / "extended.csv"
        total, audit = write_parma_seed_schedule(
            target, stop_time_s=duration, sampling_interval_s=interval, **arguments)
        rows = read_schedule(target)
        assert rows[:len(previous)] == previous
        assert [row for row in rows if row["source_region"] == "parma_column_bath"] == bath
        assert len({row["macro_index"] for row in rows}) == len(rows)
        assert all(float(row["time_s"]) < duration for row in rows)
        stream = [row for row in rows if row["source_region"] == "parma_column_cylinder"]
        assert abs(len(stream) - count * duration / interval) <= 1
        assert all(math.isclose(float(row["weight_real_electrons"]), expected_weight,
                                rel_tol=1e-12) for row in rows)
        assert math.isclose(total, expected_weight * len(rows), rel_tol=1e-12)
        assert audit["sampling_interval_s"] == interval
        previous = rows
    electrons = [row for row in stream if row["species_id"] == "1"]
    first_energies = [row["kinetic_energy_eV"] for row in electrons
                      if float(row["time_s"]) < interval]
    second_energies = [row["kinetic_energy_eV"] for row in electrons
                       if interval <= float(row["time_s"]) < 2 * interval]
    assert first_energies != second_energies


@pytest.mark.parametrize("pulse_count,pulse_weight", [(5, 1e4), (13, 1e12)])
def test_pulse_addition_preserves_parma_and_extends_only_the_stream(tmp_path, pulse_count, pulse_weight):
    table = synthetic_table(electron_fn=lambda e, z: 3e-4 * (e / 1e6) ** -2,
                            positron_fn=lambda e, z: 1e-4 * (e / 1e6) ** -2)
    interval = 1e-7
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
            if key in {"case_id", "source_region", "direction_model"}:
                assert actual[key] == expected[key]
            else:
                assert float(actual[key]) == pytest.approx(float(expected[key]), rel=1e-13, abs=1e-15)
    assert {r["species_id"] for r in bath_and_stream if float(r["time_s"]) == 0} == {"1", "2"}
    extended = tmp_path / "extended.csv"
    write_seed_schedule(extended, **pulse)
    write_parma_seed_schedule(extended, stop_time_s=3 * interval, append_offset=pulse_count, **parma)
    assert require_compatible_schedule(extended, combined, "combined seeds", allow_append=True)
    added = read_schedule(extended)[len(rows):]
    assert all(r["source_region"] == "parma_column_cylinder" and float(r["time_s"]) >= interval
               for r in added)
    assert {r["species_id"] for r in added if float(r["time_s"]) > 2.9 * interval} == {"1", "2"}


def test_domain_bounds_directions_and_species_columns(tmp_path):
    table = synthetic_table(
        electron_fn=lambda e, a: (1.0e6 / e) * (1.0 + 0.1 * (a - 9.0)),
        positron_fn=lambda e, a: (0.4e6 / e) * (1.0 + 0.05 * (a - 9.0)),
        ang_fn=lambda m, e, a: 1.0 + 0.5 * m,
    )
    n = 256
    stop_time_s = 2.0e-4
    radius_m = 2000.0
    path = tmp_path / "schedule.csv"
    total, audit = write_parma_seed_schedule(
        path,
        table=table,
        case_id="bounds",
        macro_count=n,
        realization_id=0,
        stop_time_s=stop_time_s,
        source_radius_m=radius_m,
    )
    rows = read_schedule(path)
    weights = audit["species_macro_weights"]
    seen_indices = set()
    for index, r in enumerate(rows):
        assert int(r["macro_index"]) == index
        assert int(r["macro_index"]) not in seen_indices
        seen_indices.add(int(r["macro_index"]))
        species_id = int(r["species_id"])
        assert species_id in (1, 2)
        assert r["generation_id"] == "0"
        assert MIN_EV <= float(r["kinetic_energy_eV"]) <= MAX_EV
        assert 0.0 <= float(r["time_s"]) < stop_time_s
        x, y = float(r["x_m"]), float(r["y_m"])
        assert math.isclose(float(r["r_m"]), math.hypot(x, y), rel_tol=1e-15)
        assert float(r["r_m"]) < radius_m
        assert 0.0 <= float(r["z_m"]) < DOMAIN_HEIGHT_M
        ux, uy, uz = float(r["ux"]), float(r["uy"]), float(r["uz"])
        assert math.isclose(
            math.sqrt(ux * ux + uy * uy + uz * uz), 1.0, rel_tol=1e-12
        )
        assert -1.0 <= uz <= 1.0
        name = "electron" if species_id == 1 else "positron"
        assert math.isclose(
            float(r["weight_real_electrons"]), weights[name], rel_tol=1e-15
        )
    assert math.isclose(
        sum(float(r["weight_real_electrons"]) for r in rows),
        total,
        rel_tol=1e-9,
    )


def test_grid_refinement_converges_sub_percent():
    def electron(e, a):
        return (e / 1.0e6) ** -1.8 * (1.0 + 0.08 * (a - 9.0))

    def positron(e, a):
        return 0.5 * (e / 1.0e6) ** -1.9 * (1.0 + 0.06 * (a - 9.0))

    def ang(m, e, a):
        return math.exp(1.2 * m)

    base = PreparedParmaSource(
        synthetic_table(electron_fn=electron, positron_fn=positron, ang_fn=ang)
    )
    fine = PreparedParmaSource(
        synthetic_table(
            electron_fn=electron, positron_fn=positron, ang_fn=ang, refine=2
        )
    )
    for name in ("electron", "positron"):
        for coarse_value, fine_value, label in (
            (
                base.column_rate_cm2_s[name],
                fine.column_rate_cm2_s[name],
                "column birth rate",
            ),
            (
                base.mean_energy_eV_per_altitude(name)[0],
                fine.mean_energy_eV_per_altitude(name)[0],
                "mean energy",
            ),
            (
                base.mean_mu_per_altitude(name)[0],
                fine.mean_mu_per_altitude(name)[0],
                "mean mu",
            ),
        ):
            assert abs(coarse_value - fine_value) <= 0.01 * abs(fine_value), (
                f"{name} {label}"
            )


def test_stored_table_reloads_and_echo_fails_closed(tmp_path):
    table = synthetic_table(
        electron_fn=lambda e, a: 1.0e6 / e,
        positron_fn=lambda e, a: 0.3e6 / e,
    )
    stored = tmp_path / "parma_source_table.txt"
    write_parma_source_table(table, stored)
    loaded = ensure_parma_source_table(
        stored,
        latitude_deg=28.7,
        longitude_deg=-80.8,
        minimum_energy_eV=MIN_EV,
        maximum_energy_eV=MAX_EV,
        probe=Path("unused"),
        transport_config=Path("unused"),
    )
    assert loaded.energy_eV == table.energy_eV
    assert loaded.electron_spec_cm2_s_mev == table.electron_spec_cm2_s_mev
    assert loaded.positron_spec_cm2_s_mev == table.positron_spec_cm2_s_mev
    assert loaded.angular == table.angular
    with pytest.raises(SystemExit, match="latitude_deg"):
        ensure_parma_source_table(
            stored,
            latitude_deg=60.0,
            longitude_deg=-80.8,
            minimum_energy_eV=MIN_EV,
            maximum_energy_eV=MAX_EV,
            probe=Path("unused"),
            transport_config=Path("unused"),
        )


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
