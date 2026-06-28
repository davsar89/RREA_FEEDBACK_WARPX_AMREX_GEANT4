"""Unit-level invariant checks for the reduced Gourbin RZ model."""

from __future__ import annotations

import argparse
import csv
import json
import math
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np

from gourbin_reduced_rz_model import (
    CLIGHT,
    ELECTRON_SPECIES_ID,
    EPS0,
    PHOTON_SPECIES_ID,
    POSITRON_SPECIES_ID,
    QE,
    REDUCED_PHOTON_ENERGY_EV,
    DRY_AIR_RADIATION_LENGTH_G_CM2,
    HIGH_ENERGY_ELECTRON_THRESHOLD_EV,
    HIGH_ENERGY_PHOTON_THRESHOLD_EV,
    MacroParticles,
    ReducedConfig,
    ReducedRZSimulation,
    ScheduledSeedSource,
    SeltzerBergerAirBremsTable,
    collapse_time_metrics,
    electron_multiple_scattering_theta0_rad,
    estar_energy_after_path_eV,
    reduced_bremsstrahlung_spectrum_bins,
    standard_normal_quantile,
)


DEFAULT_OUTPUT_DIR = Path("results/gourbin_2024/reduced_rz_unit_checks")


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def check_result(
    name: str,
    observed: float,
    expected: float,
    *,
    rtol: float = 1.0e-12,
    atol: float = 1.0e-12,
    detail: str = "",
) -> dict[str, Any]:
    observed = float(observed)
    expected = float(expected)
    abs_error = abs(observed - expected)
    rel_error = abs_error / abs(expected) if expected != 0.0 else abs_error
    passed = abs_error <= atol + rtol * abs(expected)
    return {
        "check": name,
        "observed": observed,
        "expected": expected,
        "absolute_error": abs_error,
        "relative_error": rel_error,
        "rtol": rtol,
        "atol": atol,
        "passed": bool(passed),
        "detail": detail,
    }


def weighted_injection_check() -> list[dict[str, Any]]:
    cfg = ReducedConfig(
        domain_radius_m=100.0,
        domain_height_m=200.0,
        acceleration_length_m=100.0,
        final_time_s=1.0e-6,
        dt_s=1.0e-8,
        dr_m=5.0,
        dz_m=5.0,
        max_seed_macro_particles=137,
        max_active_electron_mps=1_000,
        max_active_photon_mps=1_000,
        radial_diffusion_sqrt_m=0.0,
    )
    rate = 3.7e15
    sim = ReducedRZSimulation(cfg, rate)
    steps = int(math.ceil(cfg.final_time_s / cfg.dt_s))
    dt = cfg.final_time_s / steps
    for step in range(steps + 1):
        sim.inject(dt if step < steps else 0.0, final_step=(step == steps))
    expected = rate * cfg.final_time_s
    return [
        check_result(
            "weighted_injection_physical_count",
            sim.electrons.weighted_count,
            expected,
            rtol=2.0e-14,
            detail="sum of emitted macro-particle weights equals rate*time",
        ),
        check_result(
            "weighted_injection_residual_zero",
            sim.injection_residual,
            0.0,
            atol=1.0e-9,
            detail="final partial-weight macro-particle drains source residual",
        ),
    ]


def scheduled_seed_source_check() -> list[dict[str, Any]]:
    tmp = DEFAULT_OUTPUT_DIR / "scheduled_seed_source_check"
    tmp.mkdir(parents=True, exist_ok=True)
    schedule_path = tmp / "rate_1.00e12_seed_schedule.csv"
    manifest_path = tmp / "seed_schedule_manifest.json"
    rows = [
        {
            "case_id": "rate_1.00e12",
            "macro_index": index,
            "time_s": time_s,
            "x_m": 0.0,
            "y_m": r_m,
            "r_m": r_m,
            "z_m": z_m,
            "phi_rad": math.pi / 2.0,
            "source_radius_m": math.hypot(r_m, z_m),
            "kinetic_energy_eV": 1.0e6,
            "ux": 0.0,
            "uy": 0.0,
            "uz": math.sqrt((1.0 + 1.0e6 / 510_998.95) ** 2 - 1.0),
            "weight_real_electrons": weight,
            "represented_real_electrons": weight,
            "species_id": ELECTRON_SPECIES_ID,
            "generation_id": 0,
            "source_region": "lower_origin_hemisphere",
            "direction_model": "field_aligned_positive_z",
        }
        for index, (time_s, r_m, z_m, weight) in enumerate(
            [
                (0.10e-6, 1.0, 2.0, 25.0),
                (0.26e-6, 2.0, 3.0, 25.0),
                (0.51e-6, 3.0, 4.0, 25.0),
                (0.99e-6, 4.0, 5.0, 25.0),
            ]
        )
    ]
    write_csv(schedule_path, rows)
    manifest = {
        "cases": [
            {
                "case_id": "rate_1.00e12",
                "schedule_path": str(schedule_path),
                "injection_rate_per_s": 1.0e12,
                "final_time_s": 1.0e-6,
                "seed_macro_particles": len(rows),
                "seed_macro_particle_weight": 25.0,
                "expected_physical_electrons": 100.0,
                "seed_energy_eV": 1.0e6,
            }
        ]
    }
    manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")

    source = ScheduledSeedSource.from_manifest(
        manifest_path,
        1.0e12,
        expected_final_time_s=1.0e-6,
        expected_seed_energy_eV=1.0e6,
    )
    first_batch = source.take_until(0.50e-6)
    second_batch = source.take_until(1.0e-6)

    cfg = ReducedConfig(
        domain_radius_m=50.0,
        domain_height_m=500.0,
        acceleration_length_m=100.0,
        final_time_s=1.0e-6,
        dt_s=0.25e-6,
        dr_m=5.0,
        dz_m=5.0,
        max_seed_macro_particles=4,
        max_active_electron_mps=100,
        max_active_photon_mps=100,
        growth_rate_scale=0.0,
        ionization_source_scale=0.0,
        photon_yield_per_growth_electron=0.0,
        photon_yield_per_path_length_m=0.0,
        radial_diffusion_sqrt_m=0.0,
        seed_schedule_manifest=str(manifest_path),
    )
    sim = ReducedRZSimulation(cfg, 1.0e12)
    case = sim.run()
    final = case["final"]
    return [
        check_result(
            "scheduled_seed_source_first_batch_count",
            first_batch["w"].size,
            2.0,
            rtol=0.0,
            atol=0.0,
            detail="schedule source emits rows whose timestamps are inside the current source window",
        ),
        check_result(
            "scheduled_seed_source_second_batch_count",
            second_batch["w"].size,
            2.0,
            rtol=0.0,
            atol=0.0,
            detail="schedule source emits the remaining rows by final time",
        ),
        check_result(
            "scheduled_seed_source_weight_conservation",
            final["injected_physical_electrons"],
            100.0,
            rtol=0.0,
            atol=1.0e-12,
            detail="solver source mode injects exactly the scheduled macro-particle weights",
        ),
        check_result(
            "scheduled_seed_source_row_drain",
            final["seed_schedule_remaining_macro_particles"],
            0.0,
            rtol=0.0,
            atol=0.0,
            detail="final source drain consumes every fixed schedule row",
        ),
        check_result(
            "scheduled_seed_source_mode_metadata",
            1.0 if final["seed_source_mode"] == "schedule" else 0.0,
            1.0,
            rtol=0.0,
            atol=0.0,
            detail="time-series and summary metadata identify scheduled source ingestion",
        ),
    ]


def substepped_weighted_injection_check() -> list[dict[str, Any]]:
    cfg = ReducedConfig(
        domain_radius_m=100.0,
        domain_height_m=200.0,
        acceleration_length_m=100.0,
        final_time_s=5.0e-8,
        dt_s=1.0e-8,
        collision_substeps=4,
        dr_m=5.0,
        dz_m=5.0,
        max_seed_macro_particles=97,
        max_active_electron_mps=1_000,
        max_active_photon_mps=1_000,
        growth_rate_scale=0.0,
        ionization_source_scale=0.0,
        photon_yield_per_growth_electron=0.0,
        photon_yield_per_path_length_m=0.0,
        radial_diffusion_sqrt_m=0.0,
    )
    rate = 8.3e14
    sim = ReducedRZSimulation(cfg, rate)
    case = sim.run()
    expected = rate * cfg.final_time_s
    return [
        check_result(
            "substepped_weighted_injection_physical_count",
            case["final"]["injected_physical_electrons"],
            expected,
            rtol=2.0e-14,
            detail="substepped continuous injection preserves weighted rate*time",
        ),
        check_result(
            "substepped_weighted_injection_residual_zero",
            sim.injection_residual,
            0.0,
            atol=1.0e-9,
            detail="final residual drain still works with collision/source substeps",
        ),
    ]


def stratified_seed_sampling_check() -> list[dict[str, Any]]:
    cfg = ReducedConfig(
        domain_radius_m=100.0,
        domain_height_m=200.0,
        acceleration_length_m=100.0,
        final_time_s=1.0e-6,
        dt_s=1.0e-8,
        dr_m=5.0,
        dz_m=5.0,
        max_seed_macro_particles=256,
        max_active_electron_mps=1_000,
        max_active_photon_mps=1_000,
        seed_sampling_mode="stratified",
        growth_rate_scale=0.0,
        ionization_source_scale=0.0,
        photon_yield_per_growth_electron=0.0,
        photon_yield_per_path_length_m=0.0,
        radial_diffusion_sqrt_m=0.0,
    )
    first = ReducedRZSimulation(cfg, 5.0e15)
    second = ReducedRZSimulation(replace(cfg, random_seed=cfg.random_seed + 99), 5.0e15)
    r1, z1, w1 = first.sample_seed_hemisphere(256, 7.0)
    r2, z2, w2 = second.sample_seed_hemisphere(256, 7.0)
    rho = np.sqrt(r1 * r1 + z1 * z1)
    max_delta = max(
        float(np.max(np.abs(r1 - r2))),
        float(np.max(np.abs(z1 - z2))),
        float(np.max(np.abs(w1 - w2))),
    )
    sim = ReducedRZSimulation(cfg, 5.0e15)
    case = sim.run()
    return [
        check_result(
            "stratified_seed_sampling_reproducible",
            max_delta,
            0.0,
            rtol=0.0,
            atol=0.0,
            detail="stratified seed placement is deterministic and independent of random seed shifts",
        ),
        check_result(
            "stratified_seed_sampling_inside_hemisphere",
            float(np.max(rho <= cfg.seed_radius_m) and np.min(z1) >= 0.0),
            1.0,
            rtol=0.0,
            atol=0.0,
            detail="stratified source samples stay inside the 42 m positive-z seed hemisphere",
        ),
        check_result(
            "stratified_seed_sampling_weight_conservation",
            case["final"]["injected_physical_electrons"],
            5.0e15 * cfg.final_time_s,
            rtol=2.0e-14,
            detail="stratified injection preserves weighted source rate*time",
        ),
    ]


def stratified_transport_sampling_check() -> list[dict[str, Any]]:
    quantiles = standard_normal_quantile(np.asarray([0.158655254, 0.5, 0.841344746]))
    cfg = ReducedConfig(
        domain_radius_m=500.0,
        domain_height_m=700.0,
        acceleration_length_m=400.0,
        final_time_s=5.0e-8,
        dt_s=1.0e-8,
        dr_m=5.0,
        dz_m=5.0,
        max_seed_macro_particles=64,
        max_active_electron_mps=1_000,
        max_active_photon_mps=1_000,
        seed_sampling_mode="stratified",
        transport_sampling_mode="stratified",
        growth_rate_scale=0.0,
        ionization_source_scale=0.0,
        photon_yield_per_growth_electron=0.0,
        photon_yield_per_path_length_m=0.0,
        radial_diffusion_sqrt_m=2.8,
    )
    first = ReducedRZSimulation(cfg, 2.0e15)
    second = ReducedRZSimulation(replace(cfg, random_seed=cfg.random_seed + 99), 2.0e15)
    first_case = first.run()
    second_case = second.run()
    r_delta = float(np.max(np.abs(first.electrons.r - second.electrons.r)))
    z_delta = float(np.max(np.abs(first.electrons.z - second.electrons.z)))
    moved_radially = float(np.max(first.electrons.r) > 0.0)
    return [
        check_result(
            "standard_normal_quantile_median",
            float(quantiles[1]),
            0.0,
            atol=1.0e-12,
            detail="deterministic transport quantile has zero median",
        ),
        check_result(
            "standard_normal_quantile_one_sigma_symmetry",
            float(max(abs(quantiles[0] + 1.0), abs(quantiles[2] - 1.0))),
            0.0,
            atol=1.0e-4,
            detail="deterministic transport quantile maps common one-sigma probabilities",
        ),
        check_result(
            "stratified_transport_sampling_reproducible_r",
            r_delta,
            0.0,
            atol=0.0,
            rtol=0.0,
            detail="stratified transport diffusion is independent of random seed shifts",
        ),
        check_result(
            "stratified_transport_sampling_reproducible_z",
            z_delta,
            0.0,
            atol=0.0,
            rtol=0.0,
            detail="stratified transport leaves axial motion reproducible across random seed shifts",
        ),
        check_result(
            "stratified_transport_sampling_moves_radially",
            moved_radially,
            1.0,
            atol=0.0,
            rtol=0.0,
            detail="stratified transport still applies finite radial diffusion",
        ),
        check_result(
            "stratified_transport_sampling_weighted_count",
            first_case["final"]["injected_physical_electrons"],
            second_case["final"]["injected_physical_electrons"],
            rtol=0.0,
            atol=0.0,
            detail="deterministic transport does not alter weighted source accounting",
        ),
    ]


def macro_particle_required_fields_check() -> list[dict[str, Any]]:
    cfg = ReducedConfig(
        domain_radius_m=100.0,
        domain_height_m=200.0,
        acceleration_length_m=100.0,
        final_time_s=1.0e-8,
        dt_s=1.0e-8,
        dr_m=5.0,
        dz_m=5.0,
        max_seed_macro_particles=4,
        max_active_electron_mps=100,
        max_active_photon_mps=100,
        radial_diffusion_sqrt_m=0.0,
    )
    sim = ReducedRZSimulation(cfg, 4.0e12)
    sim.inject(cfg.final_time_s, final_step=True)
    seed_count = sim.electrons.count
    seed_fields_ready = all(
        array.size == seed_count
        for array in [
            sim.electrons.energy_eV,
            sim.electrons.mu_z,
            sim.electrons.age_s,
            sim.electrons.generation,
            sim.electrons.species_id,
        ]
    )
    sim.electrons = MacroParticles(
        r=np.asarray([2.5, 7.5]),
        z=np.asarray([2.5, 7.5]),
        w=np.asarray([10.0, 20.0]),
        energy_eV=np.asarray([cfg.seed_energy_eV, cfg.seed_energy_eV]),
        mu_z=np.asarray([1.0, 1.0]),
        age_s=np.asarray([0.0, 0.0]),
        generation=np.asarray([0, 2]),
        species_id=np.asarray([ELECTRON_SPECIES_ID, ELECTRON_SPECIES_ID]),
    )
    ir = np.asarray([0, 1])
    iz = np.asarray([0, 1])
    weights = np.asarray([3.0, 4.0])
    parent_generation = np.asarray([0, 2])
    sim.spawn_secondaries_by_cell(
        ir,
        iz,
        weights,
        parent_generations=parent_generation,
    )
    sim.spawn_photons_from_particles(
        ir,
        iz,
        weights,
        generations=parent_generation,
    )
    dt = 2.0e-9
    sim.move_particles(dt)
    return [
        check_result(
            "macro_particle_required_metadata_arrays_present",
            1.0 if seed_fields_ready else 0.0,
            1.0,
            atol=0.0,
            detail="macro-particle records carry energy, direction, age, generation, and species arrays",
        ),
        check_result(
            "macro_particle_seed_energy_field",
            float(np.mean(sim.electrons.energy_eV[:seed_count])),
            cfg.seed_energy_eV,
            rtol=1.0e-15,
            detail="seed electron macro-particles carry the configured 1 MeV energy marker",
        ),
        check_result(
            "macro_particle_electron_species_id",
            float(np.min(sim.electrons.species_id)),
            float(ELECTRON_SPECIES_ID),
            atol=0.0,
            detail="electron macro-particle species id is explicit",
        ),
        check_result(
            "macro_particle_secondary_generation_increment",
            float(np.max(sim.electrons.generation)),
            3.0,
            atol=0.0,
            detail="secondary electron macro-particles increment parent generation for debugging",
        ),
        check_result(
            "macro_particle_photon_species_id",
            float(np.min(sim.photons.species_id)),
            float(PHOTON_SPECIES_ID),
            atol=0.0,
            detail="photon macro-particle species id is explicit",
        ),
        check_result(
            "macro_particle_photon_energy_marker",
            float(np.mean(sim.photons.energy_eV)),
            REDUCED_PHOTON_ENERGY_EV,
            rtol=1.0e-15,
            detail="reduced photon macro-particles carry a threshold energy marker",
        ),
        check_result(
            "macro_particle_age_advances_on_move",
            float(np.min(sim.electrons.age_s)),
            dt,
            rtol=1.0e-15,
            detail="macro-particle age advances during particle movement",
        ),
    ]


def energy_threshold_population_diagnostic_check() -> list[dict[str, Any]]:
    cfg = ReducedConfig(
        domain_radius_m=50.0,
        domain_height_m=100.0,
        dr_m=5.0,
        dz_m=5.0,
        radial_diffusion_sqrt_m=0.0,
    )
    sim = ReducedRZSimulation(cfg, 1.0e12)
    sim.electrons = MacroParticles(
        r=np.asarray([2.5, 7.5, 12.5]),
        z=np.asarray([2.5, 7.5, 12.5]),
        w=np.asarray([1.0, 2.0, 3.0]),
        energy_eV=np.asarray([0.5e6, 1.0e6, 2.0e6]),
        species_id=ELECTRON_SPECIES_ID,
    )
    sim.photons = MacroParticles(
        r=np.asarray([2.5, 7.5, 12.5]),
        z=np.asarray([2.5, 7.5, 12.5]),
        w=np.asarray([5.0, 7.0, 11.0]),
        energy_eV=np.asarray([500.0, 1_000.0, 2_000.0]),
        species_id=PHOTON_SPECIES_ID,
    )
    sim.diagnostics(step=0, time_s=0.0, interval_s=1.0e-9)
    row = sim.rows[-1]
    weighted_density, macro_count = sim.electron_population_density()
    integrated_density_weight = float(np.sum(weighted_density * sim.cell_volume))
    return [
        check_result(
            "threshold_weighted_electron_count_ge_1MeV",
            row["weighted_high_energy_electrons_ge_1MeV"],
            5.0,
            rtol=1.0e-15,
            detail="weighted electron population sums macro-particle weights only at >=1 MeV",
        ),
        check_result(
            "threshold_macro_electron_count_ge_1MeV",
            float(row["macro_high_energy_electrons_ge_1MeV"]),
            2.0,
            atol=0.0,
            detail="thresholded electron macro-particle count is separate from active record count",
        ),
        check_result(
            "threshold_active_electron_macro_count",
            float(row["active_electron_macro_particles"]),
            3.0,
            atol=0.0,
            detail="active electron macro-particle count still includes sub-threshold records for RAM accounting",
        ),
        check_result(
            "threshold_weighted_photon_count_ge_1keV",
            row["weighted_photons_ge_1keV"],
            18.0,
            rtol=1.0e-15,
            detail="weighted photon population sums macro-particle weights only at >=1 keV",
        ),
        check_result(
            "threshold_active_photon_macro_count",
            float(row["active_photon_macro_particles"]),
            3.0,
            atol=0.0,
            detail="active photon macro-particle count stays separate from thresholded photon population",
        ),
        check_result(
            "threshold_snapshot_density_integral",
            integrated_density_weight,
            5.0,
            rtol=1.0e-15,
            detail="snapshot density integrates to the weighted >=1 MeV electron population",
        ),
        check_result(
            "threshold_snapshot_macro_count",
            float(np.sum(macro_count)),
            2.0,
            atol=0.0,
            detail="snapshot macro-count grid excludes sub-threshold electron records",
        ),
        check_result(
            "threshold_constants_match_labels",
            HIGH_ENERGY_ELECTRON_THRESHOLD_EV / HIGH_ENERGY_PHOTON_THRESHOLD_EV,
            1.0e3,
            rtol=1.0e-15,
            detail="diagnostic labels remain tied to explicit 1 MeV and 1 keV thresholds",
        ),
    ]


def estar_electron_energy_loss_transport_check() -> list[dict[str, Any]]:
    cfg = ReducedConfig(
        domain_radius_m=50.0,
        domain_height_m=100.0,
        dr_m=5.0,
        dz_m=5.0,
        eta=0.25,
        electron_energy_loss_model="estar",
        radial_diffusion_sqrt_m=0.0,
    )
    sim = ReducedRZSimulation(cfg, 1.0e12)
    assert sim.estar_electron_table is not None
    range_1MeV_m = sim.estar_electron_table.csda_range_m(1.0, cfg.eta)
    range_100keV_m = sim.estar_electron_table.csda_range_m(0.1, cfg.eta)
    path_m = 0.5 * range_1MeV_m
    expected_energy_eV = float(
        sim.estar_electron_table.energy_after_path_MeV(1.0, path_m, cfg.eta)
        * 1.0e6
    )
    vector_energy_eV = float(
        estar_energy_after_path_eV(
            sim.estar_electron_table,
            np.asarray([1.0e6]),
            path_m,
            cfg.eta,
        )[0]
    )
    sim.electrons = MacroParticles(
        r=np.asarray([2.5, 7.5]),
        z=np.asarray([2.5, 7.5]),
        w=np.asarray([4.0, 9.0]),
        energy_eV=np.asarray([1.0e6, 1.0e5]),
        species_id=ELECTRON_SPECIES_ID,
    )
    sim.move_particles(path_m / CLIGHT)
    sim.diagnostics(step=0, time_s=path_m / CLIGHT, interval_s=path_m / CLIGHT)
    row = sim.rows[-1]
    remaining_energy = float(sim.electrons.energy_eV[0]) if sim.electrons.count else 0.0
    return [
        check_result(
            "estar_energy_after_path_vector_matches_table",
            vector_energy_eV,
            expected_energy_eV,
            rtol=1.0e-15,
            detail="vectorized reduced ESTAR range inversion matches the table helper",
        ),
        check_result(
            "estar_energy_loss_decreases_survivor_energy",
            remaining_energy,
            expected_energy_eV,
            rtol=1.0e-15,
            detail="1 MeV electron macro-particle loses energy over half its ESTAR range",
        ),
        check_result(
            "estar_energy_loss_stops_short_range_electron",
            float(sim.electrons.count),
            1.0,
            atol=0.0,
            detail="100 keV macro-particle is removed after a path longer than its ESTAR range",
        ),
        check_result(
            "estar_energy_loss_conserves_survivor_weight",
            sim.electrons.weighted_count,
            4.0,
            rtol=1.0e-15,
            detail="surviving macro-particle keeps its represented physical-electron weight",
        ),
        check_result(
            "estar_energy_loss_threshold_population_drop",
            row["weighted_high_energy_electrons_ge_1MeV"],
            0.0,
            atol=0.0,
            detail="after ESTAR slowing, the surviving electron has dropped below the >=1 MeV population threshold",
        ),
        check_result(
            "estar_energy_loss_total_population_separate",
            row["weighted_electrons_total"],
            4.0,
            rtol=1.0e-15,
            detail="total active survivor weight remains reported separately from thresholded high-energy population",
        ),
        check_result(
            "estar_energy_loss_short_range_setup",
            1.0 if path_m > range_100keV_m else 0.0,
            1.0,
            atol=0.0,
            detail="test path is longer than the 100 keV ESTAR range and shorter than the 1 MeV range",
        ),
    ]


def low_energy_deposition_check() -> list[dict[str, Any]]:
    cfg = ReducedConfig(
        domain_radius_m=50.0,
        domain_height_m=100.0,
        acceleration_length_m=50.0,
        dr_m=5.0,
        dz_m=5.0,
        ionization_source_scale=0.25,
        radial_diffusion_sqrt_m=0.0,
    )
    sim = ReducedRZSimulation(cfg, 1.0e12)
    sim.electrons = MacroParticles(
        r=np.asarray([2.5, 7.5, 7.5]),
        z=np.asarray([2.5, 7.5, 75.0]),
        w=np.asarray([10.0, 20.0, 40.0]),
    )
    dt = 2.0e-9
    sim.deposit_low_energy_source(dt)
    deposited = float(np.sum(sim.low_density * sim.cell_volume))
    active_weight = 30.0
    expected = active_weight * CLIGHT * dt / cfg.ionization_mean_free_path_m * cfg.ionization_source_scale
    return [
        check_result(
            "low_energy_deposition_weighted_source",
            deposited,
            expected,
            rtol=1.0e-13,
            detail="density*cell_volume equals weighted ionization source in acceleration zone",
        )
    ]


def linear_particle_grid_coupling_check() -> list[dict[str, Any]]:
    cfg = ReducedConfig(
        domain_radius_m=20.0,
        domain_height_m=20.0,
        acceleration_length_m=20.0,
        dr_m=10.0,
        dz_m=10.0,
        ionization_source_scale=0.5,
        particle_grid_coupling="linear",
        radial_diffusion_sqrt_m=0.0,
    )
    sim = ReducedRZSimulation(cfg, 1.0e12)
    sim.electrons = MacroParticles(
        r=np.asarray([5.0, 10.0, 15.0]),
        z=np.asarray([5.0, 10.0, 15.0]),
        w=np.asarray([2.0, 3.0, 5.0]),
        energy_eV=np.full(3, cfg.seed_energy_eV),
        species_id=ELECTRON_SPECIES_ID,
    )
    dt = 1.0e-9
    expected_source = (
        sim.electrons.weighted_count
        * CLIGHT
        * dt
        / cfg.ionization_mean_free_path_m
        * cfg.ionization_source_scale
        * cfg.low_energy_source_cutoff_fraction
    )
    sim.deposit_low_energy_source(dt)
    integrated_source = float(np.sum(sim.low_density * sim.cell_volume))
    grid = np.asarray([[1.0, 2.0], [3.0, 4.0]], dtype=np.float64)
    interpolated_center = sim.interpolate_grid(
        grid,
        np.asarray([10.0]),
        np.asarray([10.0]),
    )[0]
    return [
        check_result(
            "linear_grid_deposition_weight_conservation",
            integrated_source,
            expected_source,
            rtol=1.0e-14,
            detail="linear particle-grid source deposition conserves integrated physical source",
        ),
        check_result(
            "linear_grid_interpolation_center_average",
            float(interpolated_center),
            2.5,
            rtol=1.0e-15,
            detail="linear particle-grid interpolation averages neighboring cell-centered values",
        ),
    ]


def low_energy_cutoff_scaling_check() -> list[dict[str, Any]]:
    base_cfg = ReducedConfig(
        domain_radius_m=50.0,
        domain_height_m=100.0,
        acceleration_length_m=50.0,
        dr_m=5.0,
        dz_m=5.0,
        ionization_source_scale=0.25,
        radial_diffusion_sqrt_m=0.0,
    )
    particles = MacroParticles(
        r=np.asarray([2.5, 7.5]),
        z=np.asarray([2.5, 7.5]),
        w=np.asarray([10.0, 20.0]),
    )
    dt = 2.0e-9

    def deposited_for_cutoff(cutoff_eV: float) -> tuple[float, float]:
        cfg = replace(base_cfg, low_energy_cutoff_eV=cutoff_eV)
        sim = ReducedRZSimulation(cfg, 1.0e12)
        sim.electrons = MacroParticles(
            r=particles.r.copy(),
            z=particles.z.copy(),
            w=particles.w.copy(),
        )
        sim.deposit_low_energy_source(dt)
        deposited = float(np.sum(sim.low_density * sim.cell_volume))
        return deposited, cfg.low_energy_source_cutoff_fraction

    reference, reference_fraction = deposited_for_cutoff(1_000.0)
    low, low_fraction = deposited_for_cutoff(500.0)
    high, high_fraction = deposited_for_cutoff(2_000.0)
    return [
        check_result(
            "low_energy_cutoff_reference_fraction",
            reference_fraction,
            1.0,
            rtol=1.0e-15,
            detail="1 keV paper split is the reduced-model reference cutoff",
        ),
        check_result(
            "low_energy_cutoff_500eV_source_scaling",
            low / reference,
            low_fraction,
            rtol=1.0e-14,
            detail="0.5 keV cutoff deposits a smaller weighted low-energy source",
        ),
        check_result(
            "low_energy_cutoff_2keV_source_scaling",
            high / reference,
            high_fraction,
            rtol=1.0e-14,
            detail="2 keV cutoff deposits a larger weighted low-energy source",
        ),
    ]


def low_energy_source_from_runaway_flux_check() -> list[dict[str, Any]]:
    cfg = ReducedConfig(
        domain_radius_m=20.0,
        domain_height_m=40.0,
        acceleration_length_m=20.0,
        dr_m=10.0,
        dz_m=10.0,
        ionization_source_scale=0.5,
        radial_diffusion_sqrt_m=0.0,
    )
    sim = ReducedRZSimulation(cfg, 1.0e12)
    sim.electrons = MacroParticles(
        r=np.asarray([2.5, 12.5, 12.5]),
        z=np.asarray([2.5, 7.5, 35.0]),
        w=np.asarray([3.0, 7.0, 11.0]),
    )
    dt = 3.0e-9
    sim.deposit_low_energy_source(dt)
    sim.diagnostics(step=1, time_s=dt, interval_s=dt)
    row = sim.rows[-1]
    cell_volume = np.broadcast_to(sim.cell_volume, sim.low_density.shape)
    acceleration_volume = float(
        np.sum(cell_volume[:, sim.z_centers <= cfg.acceleration_length_m])
    )
    active_weight = 10.0
    expected_path_weighted = active_weight * CLIGHT * dt
    expected_source = (
        expected_path_weighted
        / cfg.ionization_mean_free_path_m
        * cfg.ionization_source_scale
        * cfg.low_energy_source_cutoff_fraction
    )
    expected_flux = expected_path_weighted / (acceleration_volume * dt)
    expected_source_rate_density = (
        expected_flux
        / cfg.ionization_mean_free_path_m
        * cfg.ionization_source_scale
        * cfg.low_energy_source_cutoff_fraction
    )
    return [
        check_result(
            "low_energy_source_weighted_path_length",
            float(row["interval_runaway_path_length_weighted_acceleration_m"]),
            expected_path_weighted,
            rtol=1.0e-15,
            detail="weighted runaway path length is summed over active acceleration-zone macro-particles",
        ),
        check_result(
            "low_energy_source_total_from_path_flux",
            float(row["interval_low_energy_source_physical"]),
            expected_source,
            rtol=1.0e-15,
            detail="low-energy source total follows weighted path length divided by ionization mean free path",
        ),
        check_result(
            "low_energy_source_path_averaged_flux",
            float(row["path_averaged_runaway_flux_m2_s"]),
            expected_flux,
            rtol=1.0e-15,
            detail="path-averaged runaway flux has units weighted electrons per m^2 per second",
        ),
        check_result(
            "low_energy_source_rate_density_from_flux",
            float(row["source_rate_density_from_path_flux_m3_s"]),
            expected_source_rate_density,
            rtol=1.0e-15,
            detail="source-rate density equals path-averaged runaway flux divided by lambda_i with source scale",
        ),
        check_result(
            "low_energy_source_rate_density_matches_deposition",
            float(row["mean_low_energy_source_rate_density_m3_s"]),
            expected_source_rate_density,
            rtol=1.0e-15,
            detail="diagnostic source-rate density matches the actual weighted low-energy deposition",
        ),
    ]


def attachment_decay_check() -> list[dict[str, Any]]:
    cfg = ReducedConfig(
        domain_radius_m=50.0,
        domain_height_m=100.0,
        acceleration_length_m=50.0,
        dr_m=5.0,
        dz_m=5.0,
        attachment_time_s=0.5e-6,
    )
    sim = ReducedRZSimulation(cfg, 1.0e12)
    initial = 2.0e14
    dt = 1.5e-7
    sim.low_density[:, :] = initial
    sim.field_fraction[:, :] = 0.0
    sim.update_low_density_and_field(dt)
    expected = initial * math.exp(-dt / cfg.attachment_time_s)
    return [
        check_result(
            "attachment_density_decay",
            float(np.mean(sim.low_density)),
            expected,
            rtol=1.0e-14,
            detail="low-energy density decays exponentially with attachment time",
        )
    ]


def low_energy_ion_fluid_bookkeeping_check() -> list[dict[str, Any]]:
    cfg = ReducedConfig(
        domain_radius_m=50.0,
        domain_height_m=100.0,
        acceleration_length_m=50.0,
        dr_m=5.0,
        dz_m=5.0,
        ionization_source_scale=0.25,
        attachment_time_s=0.5e-6,
        radial_diffusion_sqrt_m=0.0,
    )
    sim = ReducedRZSimulation(cfg, 1.0e12)
    sim.electrons = MacroParticles(
        r=np.asarray([2.5, 7.5]),
        z=np.asarray([2.5, 7.5]),
        w=np.asarray([10.0, 20.0]),
    )
    source_dt = 2.0e-9
    sim.deposit_low_energy_source(source_dt)
    volume = np.broadcast_to(sim.cell_volume, sim.low_density.shape)
    deposited_electrons = float(np.sum(sim.low_density * volume))
    deposited_positive_ions = float(np.sum(sim.positive_ion_density * volume))
    attach_dt = 1.5e-7
    decay = math.exp(-attach_dt / cfg.attachment_time_s)
    sim.field_fraction[:, :] = 0.0
    sim.update_low_density_and_field(attach_dt)
    remaining_electrons = float(np.sum(sim.low_density * volume))
    negative_ions = float(np.sum(sim.negative_ion_density * volume))
    positive_ions = float(np.sum(sim.positive_ion_density * volume))
    return [
        check_result(
            "low_energy_positive_ion_density_from_source",
            deposited_positive_ions,
            deposited_electrons,
            rtol=1.0e-14,
            detail="ionization deposits matching positive-ion and mobile low-energy electron density",
        ),
        check_result(
            "low_energy_attachment_to_negative_ions",
            negative_ions,
            deposited_electrons * (1.0 - decay),
            rtol=1.0e-14,
            detail="attachment converts removed mobile low-energy electrons into negative-ion density",
        ),
        check_result(
            "low_energy_ion_charge_bookkeeping",
            positive_ions,
            remaining_electrons + negative_ions,
            rtol=1.0e-14,
            detail="positive ion density balances remaining mobile electrons plus attached negative ions",
        ),
    ]


def low_energy_source_smoothing_check() -> list[dict[str, Any]]:
    cfg = ReducedConfig(
        domain_radius_m=20.0,
        domain_height_m=20.0,
        dr_m=5.0,
        dz_m=5.0,
        low_energy_source_smoothing_m=5.0,
    )
    sim = ReducedRZSimulation(cfg, 1.0e12)
    source = np.zeros((sim.nr, sim.nz), dtype=np.float64)
    source[1, 1] = 18.0
    smoothed_density = sim.smoothed_source_density(source)
    volume = np.broadcast_to(sim.cell_volume, source.shape)
    window_volume = float(np.sum(volume[0:3, 0:3]))
    expected_density = source[1, 1] / window_volume
    total_smoothed = float(np.sum(smoothed_density * volume))
    return [
        check_result(
            "low_energy_source_smoothing_conserves_weight",
            total_smoothed,
            float(np.sum(source)),
            rtol=1.0e-15,
            detail="volume-aware source smoothing preserves represented low-energy electron count",
        ),
        check_result(
            "low_energy_source_smoothing_center_density",
            float(smoothed_density[1, 1]),
            expected_density,
            rtol=1.0e-15,
            detail="smoothed source density equals source weight divided by fixed physical window volume",
        ),
        check_result(
            "low_energy_source_smoothing_compact_support",
            float(smoothed_density[3, 3]),
            0.0,
            atol=0.0,
            detail="smoothing only populates cells inside the requested source neighborhood",
        ),
    ]


def maxwell_relaxation_check() -> list[dict[str, Any]]:
    cfg = ReducedConfig(
        domain_radius_m=50.0,
        domain_height_m=100.0,
        acceleration_length_m=50.0,
        dr_m=5.0,
        dz_m=5.0,
        attachment_time_s=1.0e99,
        column_conductivity_fraction=0.0,
        conductivity_density_multiplier=1.0,
    )
    sim = ReducedRZSimulation(cfg, 1.0e12)
    density = 1.0e15
    dt = 0.2e-6
    sim.low_density[:, :] = density
    sim.field_fraction[:, :] = 1.0
    sim.update_low_density_and_field(dt)
    tau = EPS0 / (QE * cfg.mobility * density)
    expected = math.exp(-dt / tau)
    return [
        check_result(
            "uniform_maxwell_field_decay",
            float(np.mean(sim.field_fraction)),
            expected,
            rtol=1.0e-13,
            detail="uniform density gives exact local Maxwell relaxation factor",
        )
    ]


def merge_conservation_check() -> list[dict[str, Any]]:
    cfg = ReducedConfig(
        domain_radius_m=100.0,
        domain_height_m=100.0,
        dr_m=5.0,
        dz_m=5.0,
        merge_dr_m=20.0,
        merge_dz_m=20.0,
    )
    sim = ReducedRZSimulation(cfg, 1.0e12)
    particles = MacroParticles(
        r=np.asarray([1.0, 2.0, 22.0, 24.0, 41.0]),
        z=np.asarray([1.0, 2.0, 22.0, 23.0, 41.0]),
        w=np.asarray([1.0, 3.0, 5.0, 7.0, 11.0]),
        energy_eV=np.asarray([1.0e6, 1.0e6, 2.0e6, 2.0e6, 3.0e6]),
        mu_z=np.ones(5),
        age_s=np.asarray([0.0, 1.0e-9, 2.0e-9, 3.0e-9, 4.0e-9]),
        generation=np.asarray([0, 0, 1, 1, 2]),
        species_id=np.full(5, ELECTRON_SPECIES_ID),
    )
    initial_weight = particles.weighted_count
    initial_r_moment = float(np.sum(particles.r * particles.w))
    initial_z_moment = float(np.sum(particles.z * particles.w))
    initial_energy_moment = float(np.sum(particles.energy_eV * particles.w))
    sim.merge_particles(particles, cap=4)
    return [
        check_result(
            "merge_weight_conservation",
            particles.weighted_count,
            initial_weight,
            rtol=1.0e-15,
            detail="merge preserves total macro-particle physical weight",
        ),
        check_result(
            "merge_r_moment_conservation",
            float(np.sum(particles.r * particles.w)),
            initial_r_moment,
            rtol=1.0e-15,
            detail="within occupied-bin path, merge preserves weighted r moment",
        ),
        check_result(
            "merge_z_moment_conservation",
            float(np.sum(particles.z * particles.w)),
            initial_z_moment,
            rtol=1.0e-15,
            detail="within occupied-bin path, merge preserves weighted z moment",
        ),
        check_result(
            "merge_macro_count",
            float(particles.count),
            3.0,
            atol=0.0,
            detail="five particles collapse into three occupied merge cells",
        ),
        check_result(
            "merge_energy_moment_conservation",
            float(np.sum(particles.energy_eV * particles.w)),
            initial_energy_moment,
            rtol=1.0e-15,
            detail="merge preserves weighted energy marker moment",
        ),
        check_result(
            "merge_species_metadata_preserved",
            float(np.min(particles.species_id)),
            float(ELECTRON_SPECIES_ID),
            atol=0.0,
            detail="merge preserves species metadata for same-species macro-particles",
        ),
    ]


def systematic_resample_merge_check() -> list[dict[str, Any]]:
    cfg = ReducedConfig(
        domain_radius_m=100.0,
        domain_height_m=100.0,
        dr_m=5.0,
        dz_m=5.0,
        merge_strategy="systematic_resample",
    )
    sim = ReducedRZSimulation(cfg, 1.0e12)
    particles = MacroParticles(
        r=np.asarray([1.0, 2.0, 5.0, 12.0, 40.0, -1.0]),
        z=np.asarray([1.0, 4.0, 8.0, 15.0, 50.0, 20.0]),
        w=np.asarray([1.0, 2.0, 3.0, 4.0, 5.0, 100.0]),
        energy_eV=np.asarray([1.0e6, 1.1e6, 1.2e6, 1.3e6, 1.4e6, 9.9e6]),
        mu_z=np.ones(6),
        age_s=np.linspace(0.0, 5.0e-9, 6),
        generation=np.asarray([0, 0, 1, 1, 2, 99]),
        species_id=np.full(6, ELECTRON_SPECIES_ID),
    )
    expected_weight = 15.0
    sim.merge_particles(particles, cap=3)
    return [
        check_result(
            "systematic_resample_weight_conservation",
            particles.weighted_count,
            expected_weight,
            rtol=1.0e-15,
            detail="systematic cap resampling preserves valid physical weight",
        ),
        check_result(
            "systematic_resample_macro_count",
            float(particles.count),
            3.0,
            atol=0.0,
            detail="systematic cap resampling respects the requested macro-particle cap",
        ),
        check_result(
            "systematic_resample_equal_representative_weight",
            float(np.max(particles.w) - np.min(particles.w)),
            0.0,
            atol=1.0e-15,
            detail="systematic representatives carry equal physical weight",
        ),
        check_result(
            "systematic_resample_invalid_particle_removed",
            float(np.min(particles.r) >= 0.0),
            1.0,
            atol=0.0,
            detail="systematic cap resampling removes invalid escaped particles",
        ),
        check_result(
            "systematic_resample_species_metadata_preserved",
            float(np.min(particles.species_id)),
            float(ELECTRON_SPECIES_ID),
            atol=0.0,
            detail="systematic cap resampling preserves same-species metadata",
        ),
    ]


def split_conservation_check() -> list[dict[str, Any]]:
    cfg = ReducedConfig(
        domain_radius_m=100.0,
        domain_height_m=100.0,
        dr_m=5.0,
        dz_m=5.0,
    )
    sim = ReducedRZSimulation(cfg, 1.0e12)
    particles = MacroParticles(
        r=np.asarray([10.0, 30.0]),
        z=np.asarray([20.0, 40.0]),
        w=np.asarray([10.0, 3.0]),
        energy_eV=np.asarray([1.0e6, 2.0e6]),
        mu_z=np.ones(2),
        age_s=np.asarray([1.0e-9, 2.0e-9]),
        generation=np.asarray([2, 3]),
        species_id=np.full(2, ELECTRON_SPECIES_ID),
    )
    initial_weight = particles.weighted_count
    initial_r_moment = float(np.sum(particles.r * particles.w))
    initial_z_moment = float(np.sum(particles.z * particles.w))
    initial_energy_moment = float(np.sum(particles.energy_eV * particles.w))
    added = sim.split_heavy_particles(particles, cap=10, target_weight=4.0)
    return [
        check_result(
            "split_weight_conservation",
            particles.weighted_count,
            initial_weight,
            rtol=1.0e-15,
            detail="splitting preserves total macro-particle physical weight",
        ),
        check_result(
            "split_r_moment_conservation",
            float(np.sum(particles.r * particles.w)),
            initial_r_moment,
            rtol=1.0e-15,
            detail="splitting preserves weighted r moment",
        ),
        check_result(
            "split_z_moment_conservation",
            float(np.sum(particles.z * particles.w)),
            initial_z_moment,
            rtol=1.0e-15,
            detail="splitting preserves weighted z moment",
        ),
        check_result(
            "split_macro_count_added",
            float(added),
            2.0,
            atol=0.0,
            detail="one heavy particle split into three pieces adds two macro-particles",
        ),
        check_result(
            "split_max_weight_limit",
            float(np.max(particles.w)),
            10.0 / 3.0,
            rtol=1.0e-15,
            detail="split pieces are below the target weight when cap allows",
        ),
        check_result(
            "split_energy_moment_conservation",
            float(np.sum(particles.energy_eV * particles.w)),
            initial_energy_moment,
            rtol=1.0e-15,
            detail="splitting preserves weighted energy marker moment",
        ),
        check_result(
            "split_generation_metadata_preserved",
            float(np.max(particles.generation)),
            3.0,
            atol=0.0,
            detail="splitting preserves generation metadata on duplicated pieces",
        ),
    ]


def photon_attenuation_check() -> list[dict[str, Any]]:
    cfg = ReducedConfig(
        domain_radius_m=100.0,
        domain_height_m=1_000.0,
        dr_m=5.0,
        dz_m=5.0,
        photon_attenuation_length_m=2_000.0,
        radial_diffusion_sqrt_m=0.0,
    )
    sim = ReducedRZSimulation(cfg, 1.0e12)
    sim.photons = MacroParticles(
        r=np.asarray([5.0, 10.0, 15.0]),
        z=np.asarray([100.0, 110.0, 120.0]),
        w=np.asarray([2.0, 3.0, 5.0]),
    )
    initial = sim.photons.weighted_count
    dt = 1.0e-7
    step = CLIGHT * dt
    sim.move_particles(dt)
    expected = initial * math.exp(-step / cfg.photon_attenuation_length_m)
    return [
        check_result(
            "photon_weight_attenuation",
            sim.photons.weighted_count,
            expected,
            rtol=1.0e-15,
            detail="photon weights attenuate exponentially over path length",
        ),
        check_result(
            "photon_absorbed_bookkeeping",
            sim.absorbed_photon_physical,
            initial - expected,
            rtol=1.0e-14,
            detail="absorbed photon count equals lost weighted photon count",
        ),
    ]


def xcom_photon_attenuation_check() -> list[dict[str, Any]]:
    cfg = ReducedConfig(
        domain_radius_m=100.0,
        domain_height_m=1_000.0,
        dr_m=5.0,
        dz_m=5.0,
        eta=0.25,
        photon_attenuation_model="xcom",
        radial_diffusion_sqrt_m=0.0,
    )
    sim = ReducedRZSimulation(cfg, 1.0e12)
    sim.photons = MacroParticles(
        r=np.asarray([5.0, 10.0]),
        z=np.asarray([100.0, 110.0]),
        w=np.asarray([100.0, 200.0]),
        energy_eV=np.asarray([1.0e6, 10.0e6]),
        species_id=PHOTON_SPECIES_ID,
    )
    assert sim.xcom_photon_table is not None
    dt = 100.0 / CLIGHT
    expected_survived = 0.0
    expected_absorbed = 0.0
    expected_compton = 0.0
    expected_photoelectric = 0.0
    expected_pair = 0.0
    attenuations = []
    for energy_eV, weight in zip(sim.photons.energy_eV, sim.photons.w):
        energy_MeV = float(energy_eV) * 1.0e-6
        length_m = sim.xcom_photon_table.attenuation_length_m(
            energy_MeV,
            density_ratio=cfg.eta,
            include_coherent=False,
        )
        attenuation = math.exp(-100.0 / length_m)
        attenuations.append(attenuation)
        survived = float(weight) * attenuation
        absorbed = float(weight) - survived
        fractions = sim.xcom_photon_table.process_fractions_without_coherent(energy_MeV)
        expected_survived += survived
        expected_absorbed += absorbed
        expected_compton += absorbed * fractions["incoherent_compton"]
        expected_photoelectric += absorbed * fractions["photoelectric"]
        expected_pair += absorbed * fractions["pair_total"]
    sim.move_particles(dt)
    observed_channel_sum = (
        sim.absorbed_photon_compton_physical
        + sim.absorbed_photon_photoelectric_physical
        + sim.absorbed_photon_pair_physical
    )
    return [
        check_result(
            "xcom_photon_energy_dependent_attenuation",
            1.0 if attenuations[1] > attenuations[0] else 0.0,
            1.0,
            atol=0.0,
            detail="10 MeV photons survive a 100 m dry-air path more often than 1 MeV photons in XCOM mode",
        ),
        check_result(
            "xcom_photon_weight_attenuation",
            sim.photons.weighted_count,
            expected_survived,
            rtol=1.0e-15,
            detail="XCOM-mode photon weights attenuate with interpolated dry-air attenuation lengths",
        ),
        check_result(
            "xcom_photon_absorbed_channel_bookkeeping",
            observed_channel_sum,
            expected_absorbed,
            rtol=1.0e-15,
            detail="absorbed XCOM photon weight is apportioned to Compton, photoelectric, and pair channels",
        ),
        check_result(
            "xcom_photon_pair_channel_positive",
            1.0 if sim.absorbed_photon_pair_physical > 0.0 else 0.0,
            1.0,
            atol=0.0,
            detail="10 MeV XCOM attenuation contributes positive pair-production absorbed weight",
        ),
    ]


def xcom_photon_event_coupling_check() -> list[dict[str, Any]]:
    cfg = ReducedConfig(
        domain_radius_m=100.0,
        domain_height_m=1_000.0,
        dr_m=5.0,
        dz_m=5.0,
        eta=0.25,
        photon_attenuation_model="xcom_events",
        photon_interaction_angular_bins=64,
        radial_diffusion_sqrt_m=0.0,
        max_active_electron_mps=100,
        max_active_photon_mps=100,
        max_active_positron_mps=100,
    )
    sim = ReducedRZSimulation(cfg, 1.0e12)
    sim.photons = MacroParticles(
        r=np.asarray([5.0]),
        z=np.asarray([100.0]),
        w=np.asarray([1000.0]),
        energy_eV=np.asarray([10.0e6]),
        species_id=PHOTON_SPECIES_ID,
    )
    assert sim.xcom_photon_table is not None
    path_m = 100.0
    energy_MeV = 10.0
    length_m = sim.xcom_photon_table.attenuation_length_m(
        energy_MeV,
        density_ratio=cfg.eta,
        include_coherent=False,
    )
    survival = math.exp(-path_m / length_m)
    interacted = 1000.0 * (1.0 - survival)
    fractions = sim.xcom_photon_table.process_fractions_without_coherent(energy_MeV)
    expected_compton = interacted * fractions["incoherent_compton"]
    expected_photoelectric = interacted * fractions["photoelectric"]
    expected_pair = interacted * fractions["pair_total"]
    expected_photons = 1000.0 * survival + expected_compton
    sim.move_particles(path_m / CLIGHT)
    return [
        check_result(
            "xcom_event_photon_weight_after_compton_split",
            sim.photons.weighted_count,
            expected_photons,
            rtol=1.0e-14,
            detail="XCOM event mode keeps survived primary photons plus Compton-scattered photon macro-particle weight",
        ),
        check_result(
            "xcom_event_compton_channel_weight",
            sim.absorbed_photon_compton_physical,
            expected_compton,
            rtol=1.0e-14,
            detail="Compton interaction weight follows XCOM channel fraction",
        ),
        check_result(
            "xcom_event_pair_channel_weight",
            sim.absorbed_photon_pair_physical,
            expected_pair,
            rtol=1.0e-14,
            detail="pair-production interaction weight follows XCOM channel fraction",
        ),
        check_result(
            "xcom_event_electron_product_weight",
            sim.electrons.weighted_count,
            interacted,
            rtol=1.0e-14,
            detail="Compton recoil, photoelectron, and pair electron products are weighted macro-particles",
        ),
        check_result(
            "xcom_event_positron_product_weight",
            sim.positrons.weighted_count,
            expected_pair,
            rtol=1.0e-14,
            detail="pair production creates a separate weighted positron macro-particle population",
        ),
        check_result(
            "xcom_event_scattered_photon_energy_decreases",
            1.0
            if sim.photons.count >= 2
            and float(np.min(sim.photons.energy_eV)) < 10.0e6
            and float(np.max(sim.photons.energy_eV)) <= 10.0e6
            else 0.0,
            1.0,
            atol=0.0,
            detail="Compton-scattered photons carry lower energy metadata than the primary photon",
        ),
        check_result(
            "xcom_event_positron_species_id",
            float(np.min(sim.positrons.species_id)) if sim.positrons.count else 0.0,
            float(POSITRON_SPECIES_ID),
            atol=0.0,
            detail="pair products use an explicit positron species id",
        ),
        check_result(
            "xcom_event_channel_sum_bookkeeping",
            (
                sim.absorbed_photon_compton_physical
                + sim.absorbed_photon_photoelectric_physical
                + sim.absorbed_photon_pair_physical
            ),
            interacted,
            rtol=1.0e-14,
            detail="XCOM event channel weights sum to the total interacting photon weight",
        ),
    ]


def bremsstrahlung_spectrum_source_check() -> list[dict[str, Any]]:
    cfg = ReducedConfig(
        domain_radius_m=50.0,
        domain_height_m=1000.0,
        dr_m=5.0,
        dz_m=5.0,
        photon_source_spectrum_model="kramers",
        photon_source_angular_model="bethe_heitler",
        photon_spectrum_bin_count=6,
        photon_attenuation_length_m=1.0e99,
        radial_diffusion_sqrt_m=0.0,
    )
    sim = ReducedRZSimulation(cfg, 1.0e12)
    ir = np.asarray([1, 1], dtype=np.int64)
    iz = np.asarray([2, 2], dtype=np.int64)
    weights = np.asarray([10.0, 20.0], dtype=np.float64)
    energies, probabilities = reduced_bremsstrahlung_spectrum_bins(
        cfg.seed_energy_eV,
        cfg.photon_spectrum_min_energy_eV,
        cfg.photon_spectrum_bin_count,
    )
    sim.spawn_photon_source_from_particles(
        ir,
        iz,
        weights,
        electron_energy_eV=np.asarray([cfg.seed_energy_eV, cfg.seed_energy_eV]),
        generations=np.asarray([0, 0], dtype=np.int64),
    )
    photon_mu_before = sim.photons.mu_z.copy()
    photon_z_before = sim.photons.z.copy()
    photon_w_before = sim.photons.w.copy()
    dt = 1.0e-9
    sim.move_particles(dt)
    weighted_z_advance = float(
        np.average(sim.photons.z - photon_z_before, weights=photon_w_before)
    )
    expected_z_advance = float(
        CLIGHT * dt * np.average(photon_mu_before, weights=photon_w_before)
    )
    return [
        check_result(
            "bremsstrahlung_spectrum_probability_sum",
            float(np.sum(probabilities)),
            1.0,
            rtol=1.0e-15,
            detail="reduced Kramers-like bremsstrahlung spectrum probabilities sum to one",
        ),
        check_result(
            "bremsstrahlung_spectrum_weight_conservation",
            sim.photons.weighted_count,
            float(np.sum(weights)),
            rtol=1.0e-15,
            detail="spectral photon source conserves the calibrated total photon macro-particle weight",
        ),
        check_result(
            "bremsstrahlung_spectrum_energy_bin_count",
            float(sim.photons.count),
            float(cfg.photon_spectrum_bin_count),
            atol=0.0,
            detail="same-cell spectral source emits one photon macro-particle per energy bin",
        ),
        check_result(
            "bremsstrahlung_spectrum_energy_metadata_range",
            1.0
            if float(np.max(sim.photons.energy_eV)) > REDUCED_PHOTON_ENERGY_EV
            and float(np.min(sim.photons.energy_eV)) >= cfg.photon_spectrum_min_energy_eV
            else 0.0,
            1.0,
            atol=0.0,
            detail="spectral photon source carries bounded photon energy metadata above the old marker",
        ),
        check_result(
            "bremsstrahlung_angular_mu_z_forward",
            1.0
            if float(np.min(photon_mu_before)) > 0.0
            and float(np.max(photon_mu_before)) <= 1.0
            and float(np.min(photon_mu_before)) < 1.0
            else 0.0,
            1.0,
            atol=0.0,
            detail="Bethe-Heitler-like source gives bounded forward photon direction metadata",
        ),
        check_result(
            "bremsstrahlung_angular_harder_photons_more_forward",
            1.0 if bool(np.all(np.diff(photon_mu_before) > 0.0)) else 0.0,
            1.0,
            atol=0.0,
            detail="higher photon-energy bins are assigned more forward source directions",
        ),
        check_result(
            "photon_transport_uses_mu_z",
            weighted_z_advance,
            expected_z_advance,
            rtol=1.0e-14,
            detail="photon transport advances by c*dt*mu_z instead of a fixed axial step",
        ),
    ]


def seltzer_berger_spectrum_source_check() -> list[dict[str, Any]]:
    cfg = ReducedConfig(
        domain_radius_m=50.0,
        domain_height_m=1000.0,
        dr_m=5.0,
        dz_m=5.0,
        photon_source_spectrum_model="seltzer_berger",
        photon_source_angular_model="bethe_heitler",
        photon_spectrum_bin_count=5,
        photon_spectrum_min_energy_eV=1_000.0,
        photon_attenuation_length_m=1.0e99,
        radial_diffusion_sqrt_m=0.0,
    )
    sim = ReducedRZSimulation(cfg, 1.0e12)
    assert isinstance(sim.seltzer_berger_brems_table, SeltzerBergerAirBremsTable)
    energies, probabilities = sim.seltzer_berger_brems_table.spectrum_bins(
        cfg.seed_energy_eV,
        cfg.photon_spectrum_min_energy_eV,
        cfg.photon_spectrum_bin_count,
    )
    ir = np.asarray([1, 1, 1], dtype=np.int64)
    iz = np.asarray([2, 2, 2], dtype=np.int64)
    weights = np.asarray([10.0, 20.0, 30.0], dtype=np.float64)
    sim.spawn_photon_source_from_particles(
        ir,
        iz,
        weights,
        electron_energy_eV=np.asarray(
            [cfg.seed_energy_eV, cfg.seed_energy_eV, cfg.seed_energy_eV],
            dtype=np.float64,
        ),
        generations=np.asarray([0, 0, 0], dtype=np.int64),
    )
    expected_weight = float(np.sum(weights))
    expected_mean_energy = float(np.sum(energies * probabilities))
    observed_mean_energy = float(np.average(sim.photons.energy_eV, weights=sim.photons.w))
    return [
        check_result(
            "seltzer_berger_spectrum_probability_sum",
            float(np.sum(probabilities)),
            1.0,
            rtol=1.0e-15,
            detail="Seltzer-Berger bremsstrahlung spectrum probabilities sum to one",
        ),
        check_result(
            "seltzer_berger_spectrum_weight_conservation",
            sim.photons.weighted_count,
            expected_weight,
            rtol=1.0e-15,
            detail="Seltzer-Berger photon source conserves the represented photon weight",
        ),
        check_result(
            "seltzer_berger_spectrum_macro_particle_cap",
            float(sim.photons.count <= cfg.photon_spectrum_bin_count),
            1.0,
            atol=0.0,
            detail="same-cell Seltzer-Berger source emits bounded photon macro-particle bins",
        ),
        check_result(
            "seltzer_berger_spectrum_weighted_mean_energy",
            observed_mean_energy,
            expected_mean_energy,
            rtol=1.0e-15,
            detail="spawned photon macro-particles preserve the table-weighted mean spectrum energy",
        ),
        check_result(
            "seltzer_berger_spectrum_nonmonoenergetic_energy",
            1.0
            if observed_mean_energy > 10.0 * REDUCED_PHOTON_ENERGY_EV
            and float(np.max(sim.photons.energy_eV)) > float(np.min(sim.photons.energy_eV))
            else 0.0,
            1.0,
            atol=0.0,
            detail="Seltzer-Berger source does not collapse to the old 1 keV monoenergetic marker",
        ),
        check_result(
            "seltzer_berger_source_not_real_electron_records",
            1.0 if sim.photons.weighted_count > sim.photons.count else 0.0,
            1.0,
            atol=0.0,
            detail="source represents physical photons in macro-particle weights, not one record per particle",
        ),
    ]


def growth_source_bookkeeping_check() -> list[dict[str, Any]]:
    cfg = ReducedConfig(
        domain_radius_m=50.0,
        domain_height_m=100.0,
        acceleration_length_m=50.0,
        dr_m=5.0,
        dz_m=5.0,
        radial_diffusion_sqrt_m=0.0,
        photon_yield_per_path_length_m=0.0,
    )
    sim = ReducedRZSimulation(cfg, 1.0e12)
    sim.electrons = MacroParticles(
        r=np.asarray([2.5]),
        z=np.asarray([2.5]),
        w=np.asarray([100.0]),
    )
    sim.field_fraction[:, :] = 1.0
    before_e = sim.electrons.weighted_count
    before_g = sim.photons.weighted_count
    dt = 1.0e-9
    sim.rrea_growth_and_photons(dt)
    delta_e = sim.electrons.weighted_count - before_e
    delta_g = sim.photons.weighted_count - before_g
    expected_delta_e = 100.0 * math.expm1(cfg.growth_rate_scale * dt / cfg.tau_rrea_s)
    expected_delta_g = expected_delta_e * cfg.photon_yield_per_growth_electron
    return [
        check_result(
            "growth_secondary_weight",
            delta_e,
            expected_delta_e,
            rtol=1.0e-13,
            detail="new electron macro-particle weight equals exponential growth increment",
        ),
        check_result(
            "growth_photon_weight",
            delta_g,
            expected_delta_g,
            rtol=1.0e-13,
            detail="growth photon source uses weighted electron growth increment",
        ),
    ]


def density_feedback_photon_source_check() -> list[dict[str, Any]]:
    cfg = ReducedConfig(
        domain_radius_m=50.0,
        domain_height_m=100.0,
        acceleration_length_m=50.0,
        dr_m=5.0,
        dz_m=5.0,
        radial_diffusion_sqrt_m=0.0,
        photon_yield_per_growth_electron=0.5,
        photon_yield_per_path_length_m=0.0,
        photon_yield_density_feedback_coefficient=2.0,
        photon_yield_density_feedback_scale_m3=1.0e14,
        photon_yield_density_feedback_power=1.0,
    )
    sim = ReducedRZSimulation(cfg, 1.0e12)
    sim.electrons = MacroParticles(
        r=np.asarray([2.5]),
        z=np.asarray([2.5]),
        w=np.asarray([100.0]),
    )
    sim.low_density[0, 0] = 5.0e13
    sim.field_fraction[:, :] = 1.0
    before_e = sim.electrons.weighted_count
    before_g = sim.photons.weighted_count
    dt = 1.0e-9
    sim.rrea_growth_and_photons(dt)
    delta_e = sim.electrons.weighted_count - before_e
    delta_g = sim.photons.weighted_count - before_g
    expected_delta_e = 100.0 * math.expm1(cfg.growth_rate_scale * dt / cfg.tau_rrea_s)
    expected_multiplier = 1.0 + cfg.photon_yield_density_feedback_coefficient * 0.5
    expected_delta_g = (
        expected_delta_e
        * cfg.photon_yield_per_growth_electron
        * expected_multiplier
    )
    return [
        check_result(
            "density_feedback_does_not_change_electron_growth",
            delta_e,
            expected_delta_e,
            rtol=1.0e-13,
            detail="density-coupled photon yield leaves the electron growth increment unchanged",
        ),
        check_result(
            "density_feedback_photon_growth_weight",
            delta_g,
            expected_delta_g,
            rtol=1.0e-13,
            detail="growth photon source is multiplied by bounded local low-energy density feedback",
        ),
        check_result(
            "density_feedback_multiplier_bounded_formula",
            float(sim.photon_density_feedback_multiplier(np.asarray([0]), np.asarray([0]))[0]),
            expected_multiplier,
            rtol=1.0e-15,
            detail="density-feedback multiplier follows 1 + coefficient * clipped(n/scale)^power",
        ),
    ]


def weighted_secondary_macro_particle_check() -> list[dict[str, Any]]:
    cfg = ReducedConfig(
        domain_radius_m=50.0,
        domain_height_m=100.0,
        dr_m=5.0,
        dz_m=5.0,
    )
    sim = ReducedRZSimulation(cfg, 1.0e12)
    ir = np.asarray([1, 1, 1, 2], dtype=np.int64)
    iz = np.asarray([3, 3, 3, 4], dtype=np.int64)
    weights = np.asarray([1.2e8, 3.4e8, 5.6e8, 7.8e8], dtype=np.float64)
    sim.spawn_secondaries_by_cell(ir, iz, weights)
    expected_total = float(np.sum(weights))
    first_cell_weight = float(np.sum(weights[:3]))
    return [
        check_result(
            "secondary_macro_weight_conservation",
            sim.electrons.weighted_count,
            expected_total,
            rtol=1.0e-15,
            detail="summed secondary macro-particle weights equal represented physical electrons",
        ),
        check_result(
            "secondary_macro_record_count",
            float(sim.electrons.count),
            2.0,
            atol=0.0,
            detail="four weighted secondary contributions in two cells produce two macro-particle records",
        ),
        check_result(
            "secondary_macro_cell_aggregation",
            float(np.max(sim.electrons.w)),
            first_cell_weight,
            rtol=1.0e-15,
            detail="same-cell secondary contributions are aggregated as macro-particle weight",
        ),
        check_result(
            "secondary_not_one_record_per_real_electron",
            1.0 if sim.electrons.count < sim.electrons.weighted_count else 0.0,
            1.0,
            atol=0.0,
            detail="tracked electron records are macro-particles, not single real electrons",
        ),
    ]


def acceleration_end_flux_diagnostic_check() -> list[dict[str, Any]]:
    cfg = ReducedConfig(
        domain_radius_m=10.0,
        domain_height_m=100.0,
        acceleration_length_m=50.0,
        dr_m=5.0,
        dz_m=5.0,
        radial_diffusion_sqrt_m=0.0,
    )
    sim = ReducedRZSimulation(cfg, 1.0e12)
    sim.electrons = MacroParticles(
        r=np.asarray([1.0, 2.0, 3.0]),
        z=np.asarray([49.0, 49.5, 60.0]),
        w=np.asarray([10.0, 20.0, 40.0]),
    )
    dt = 2.0 / CLIGHT
    sim.move_particles(dt)
    sim.diagnostics(step=1, time_s=dt, interval_s=dt)
    row = sim.rows[-1]
    expected_weighted_crossing = 30.0
    expected_macro_crossing = 2.0
    expected_rate = expected_weighted_crossing / dt
    expected_flux = expected_rate / (math.pi * cfg.domain_radius_m**2)
    return [
        check_result(
            "acceleration_end_weighted_crossing_count",
            float(row["weighted_electrons_crossed_acceleration_end"]),
            expected_weighted_crossing,
            rtol=1.0e-15,
            detail="weighted electrons crossing z=acceleration_length are summed by macro-particle weights",
        ),
        check_result(
            "acceleration_end_macro_crossing_count",
            float(row["macro_electrons_crossed_acceleration_end"]),
            expected_macro_crossing,
            atol=0.0,
            detail="raw crossing macro-particle count is reported separately from weighted count",
        ),
        check_result(
            "acceleration_end_weighted_crossing_rate",
            float(row["interval_weighted_electron_rate_crossed_acceleration_end_s"]),
            expected_rate,
            rtol=1.0e-15,
            detail="interval crossing rate is weighted physical electrons per second",
        ),
        check_result(
            "acceleration_end_weighted_crossing_flux",
            float(row["interval_weighted_electron_flux_crossed_acceleration_end_m2_s"]),
            expected_flux,
            rtol=1.0e-15,
            detail="diagnostic flux is weighted crossing rate divided by the RZ plane area",
        ),
    ]


def electron_multiple_scattering_transport_check() -> list[dict[str, Any]]:
    cfg = ReducedConfig(
        domain_radius_m=100.0,
        domain_height_m=200.0,
        acceleration_length_m=150.0,
        dr_m=5.0,
        dz_m=5.0,
        eta=0.25,
        radial_diffusion_sqrt_m=0.0,
        enable_electron_multiple_scattering=True,
        max_active_electron_mps=10_000,
    )
    sim = ReducedRZSimulation(cfg, 1.0e12)
    group_size = 2048
    energies = np.repeat(np.asarray([1.0e6, 10.0e6, 100.0e6]), group_size)
    weights = np.ones(energies.size, dtype=np.float64)
    previous_z = np.full(energies.size, 10.0, dtype=np.float64)
    sim.electrons = MacroParticles(
        r=np.full(energies.size, 50.0, dtype=np.float64),
        z=previous_z.copy(),
        w=weights,
        energy_eV=energies,
        mu_z=np.ones(energies.size, dtype=np.float64),
        species_id=ELECTRON_SPECIES_ID,
    )
    initial_weight = sim.electrons.weighted_count
    path_length_m = (
        1.0e-3
        * DRY_AIR_RADIATION_LENGTH_G_CM2
        / (0.00120479 * cfg.eta)
        * 1.0e-2
    )
    theta0 = electron_multiple_scattering_theta0_rad(
        np.asarray([1.0e6, 10.0e6, 100.0e6]),
        path_length_m,
        cfg.eta,
    )
    dt = path_length_m / CLIGHT
    sim.move_particles(dt)
    mean_mu = [
        float(np.mean(sim.electrons.mu_z[index * group_size : (index + 1) * group_size]))
        for index in range(3)
    ]
    axial_residual = float(
        np.max(
            np.abs(
                (sim.electrons.z - previous_z)
                - path_length_m * np.clip(sim.electrons.mu_z, 0.0, 1.0)
            )
        )
    )
    return [
        check_result(
            "multiple_scattering_theta0_energy_order",
            1.0 if theta0[0] > theta0[1] > theta0[2] else 0.0,
            1.0,
            atol=0.0,
            detail="Highland RMS scattering angle decreases with electron energy at fixed mass thickness",
        ),
        check_result(
            "multiple_scattering_direction_changes",
            1.0 if float(np.mean(sim.electrons.mu_z)) < 1.0 else 0.0,
            1.0,
            atol=0.0,
            detail="enabled electron multiple scattering changes forward direction cosine",
        ),
        check_result(
            "multiple_scattering_higher_energy_more_forward",
            1.0 if mean_mu[0] < mean_mu[1] < mean_mu[2] else 0.0,
            1.0,
            atol=0.0,
            detail="higher-energy electron groups remain more forward directed",
        ),
        check_result(
            "multiple_scattering_axial_advance_uses_mu_z",
            axial_residual,
            0.0,
            atol=1.0e-12,
            detail="electron axial displacement is c*dt*mu_z after scattering",
        ),
        check_result(
            "multiple_scattering_weight_conservation",
            sim.electrons.weighted_count,
            initial_weight,
            rtol=1.0e-15,
            detail="direction scattering conserves macro-particle weights",
        ),
    ]


def particle_escape_mode_check() -> list[dict[str, Any]]:
    base_cfg = ReducedConfig(
        domain_radius_m=10.0,
        domain_height_m=20.0,
        acceleration_length_m=10.0,
        dr_m=5.0,
        dz_m=5.0,
        radial_diffusion_sqrt_m=0.0,
    )
    absorbing = ReducedRZSimulation(base_cfg, 1.0e12)
    absorbing.electrons = MacroParticles(
        r=np.asarray([12.0, 6.0]),
        z=np.asarray([25.0, 10.0]),
        w=np.asarray([3.0, 7.0]),
    )
    mask = absorbing.apply_escape_mode(absorbing.electrons)
    absorbing.electrons.filter_in_place(mask)

    retained_cfg = replace(base_cfg, particle_escape_mode="radial_reflect_top_clamp")
    retained = ReducedRZSimulation(retained_cfg, 1.0e12)
    retained.electrons = MacroParticles(
        r=np.asarray([12.0, 6.0]),
        z=np.asarray([25.0, 10.0]),
        w=np.asarray([3.0, 7.0]),
    )
    mask = retained.apply_escape_mode(retained.electrons)
    retained.electrons.filter_in_place(mask)
    return [
        check_result(
            "particle_escape_absorb_removes_outside_domain",
            absorbing.electrons.weighted_count,
            7.0,
            rtol=1.0e-15,
            detail="default absorbing escape removes out-of-domain weighted macro-particles",
        ),
        check_result(
            "particle_escape_reflect_clamp_preserves_weight",
            retained.electrons.weighted_count,
            10.0,
            rtol=1.0e-15,
            detail="reflect/clamp sensitivity mode retains weighted macro-particles inside the domain",
        ),
        check_result(
            "particle_escape_reflect_clamp_bounds_radius",
            float(np.max(retained.electrons.r)),
            8.0,
            rtol=1.0e-15,
            detail="radial reflection maps r=12 m into an R=10 m domain at r=8 m",
        ),
        check_result(
            "particle_escape_reflect_clamp_bounds_top",
            float(np.max(retained.electrons.z)),
            20.0,
            rtol=1.0e-15,
            detail="top clamp retains escaped macro-particles at the upper boundary",
        ),
    ]


def photon_yield_rng_independence_check() -> list[dict[str, Any]]:
    cfg = ReducedConfig(
        domain_radius_m=80.0,
        domain_height_m=160.0,
        acceleration_length_m=100.0,
        final_time_s=8.0e-8,
        dt_s=4.0e-9,
        dr_m=10.0,
        dz_m=10.0,
        max_seed_macro_particles=64,
        max_active_electron_mps=500,
        max_active_photon_mps=500,
        growth_rate_scale=3.0,
        photon_yield_per_growth_electron=0.2,
        photon_yield_per_path_length_m=1.0e-4,
        radial_diffusion_sqrt_m=1.5,
        random_seed=123456,
    )
    low_photon = ReducedRZSimulation(cfg, 2.0e15)
    high_photon = ReducedRZSimulation(
        replace(cfg, photon_yield_per_growth_electron=2.0),
        2.0e15,
    )
    low_photon.run()
    high_photon.run()
    same_shape = (
        low_photon.electrons.r.shape == high_photon.electrons.r.shape
        and low_photon.electrons.z.shape == high_photon.electrons.z.shape
        and low_photon.electrons.w.shape == high_photon.electrons.w.shape
    )
    if same_shape and low_photon.electrons.count:
        max_particle_delta = max(
            float(np.max(np.abs(low_photon.electrons.r - high_photon.electrons.r))),
            float(np.max(np.abs(low_photon.electrons.z - high_photon.electrons.z))),
            float(np.max(np.abs(low_photon.electrons.w - high_photon.electrons.w))),
        )
    elif same_shape:
        max_particle_delta = 0.0
    else:
        max_particle_delta = math.inf

    photon_weight_difference = abs(
        low_photon.photons.weighted_count - high_photon.photons.weighted_count
    )
    photon_difference_flag = 1.0 if photon_weight_difference > 0.0 else 0.0
    return [
        check_result(
            "photon_yield_independent_electron_weight",
            high_photon.electrons.weighted_count,
            low_photon.electrons.weighted_count,
            rtol=0.0,
            atol=0.0,
            detail="changing photon yield must not perturb electron weights without photon feedback",
        ),
        check_result(
            "photon_yield_independent_electron_particles",
            max_particle_delta,
            0.0,
            rtol=0.0,
            atol=0.0,
            detail="electron RNG stream is independent from photon macro-particle count",
        ),
        check_result(
            "photon_yield_independent_density_field",
            max(
                float(np.max(np.abs(low_photon.low_density - high_photon.low_density))),
                float(
                    np.max(
                        np.abs(
                            low_photon.field_fraction
                            - high_photon.field_fraction
                        )
                    )
                ),
            ),
            0.0,
            rtol=0.0,
            atol=0.0,
            detail="field and low-energy density do not depend on photon RNG bookkeeping",
        ),
        check_result(
            "photon_yield_changes_photon_weight",
            photon_difference_flag,
            1.0,
            rtol=0.0,
            atol=0.0,
            detail="the check is sensitive because photon yield still changes photon output",
        ),
    ]


def collapse_time_metric_check() -> list[dict[str, Any]]:
    rows = [
        {
            "time_s": 0.0,
            "mean_acceleration_field_fraction": 1.0,
            "fraction_acceleration_cells_below_50pct_field": 0.0,
            "max_low_energy_density_m3": 1.0e12,
        },
        {
            "time_s": 1.0e-7,
            "mean_acceleration_field_fraction": 0.88,
            "fraction_acceleration_cells_below_50pct_field": 0.2,
            "max_low_energy_density_m3": 2.0e14,
        },
        {
            "time_s": 2.0e-7,
            "mean_acceleration_field_fraction": 0.49,
            "fraction_acceleration_cells_below_50pct_field": 0.55,
            "max_low_energy_density_m3": 9.0e14,
        },
        {
            "time_s": 3.0e-7,
            "mean_acceleration_field_fraction": 0.08,
            "fraction_acceleration_cells_below_50pct_field": 0.92,
            "max_low_energy_density_m3": 2.0e15,
        },
    ]
    metrics = collapse_time_metrics(rows)
    return [
        check_result(
            "collapse_time_mean_field_below_90pct",
            metrics["time_mean_field_below_90pct_s"],
            1.0e-7,
            detail="field-collapse timing records the first diagnostic crossing below 90 percent field",
        ),
        check_result(
            "collapse_time_mean_field_below_50pct",
            metrics["time_mean_field_below_50pct_s"],
            2.0e-7,
            detail="field-collapse timing records the first diagnostic crossing below 50 percent field",
        ),
        check_result(
            "collapse_time_mean_field_below_10pct",
            metrics["time_mean_field_below_10pct_s"],
            3.0e-7,
            detail="field-collapse timing records the first diagnostic crossing below 10 percent field",
        ),
        check_result(
            "collapse_time_fraction_cells_below_half_field_ge_50pct",
            metrics["time_fraction_cells_below_50pct_field_ge_50pct_s"],
            2.0e-7,
            detail="field-collapse timing records when half the acceleration cells are below half field",
        ),
        check_result(
            "collapse_time_fraction_cells_below_half_field_ge_90pct",
            metrics["time_fraction_cells_below_50pct_field_ge_90pct_s"],
            3.0e-7,
            detail="field-collapse timing records when 90 percent of acceleration cells are below half field",
        ),
        check_result(
            "collapse_time_density_ge_1e14",
            metrics["time_max_low_energy_density_ge_1e14_s"],
            1.0e-7,
            detail="density-threshold timing records the first 1e14 m^-3 crossing",
        ),
        check_result(
            "collapse_time_density_ge_1e15",
            metrics["time_max_low_energy_density_ge_1e15_s"],
            3.0e-7,
            detail="density-threshold timing records the first 1e15 m^-3 crossing",
        ),
    ]


def run_checks() -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for check in [
        weighted_injection_check,
        scheduled_seed_source_check,
        substepped_weighted_injection_check,
        stratified_seed_sampling_check,
        stratified_transport_sampling_check,
        macro_particle_required_fields_check,
        energy_threshold_population_diagnostic_check,
        estar_electron_energy_loss_transport_check,
        low_energy_deposition_check,
        linear_particle_grid_coupling_check,
        low_energy_cutoff_scaling_check,
        low_energy_source_from_runaway_flux_check,
        attachment_decay_check,
        low_energy_ion_fluid_bookkeeping_check,
        low_energy_source_smoothing_check,
        maxwell_relaxation_check,
        merge_conservation_check,
        systematic_resample_merge_check,
        split_conservation_check,
        photon_attenuation_check,
        xcom_photon_attenuation_check,
        xcom_photon_event_coupling_check,
        bremsstrahlung_spectrum_source_check,
        seltzer_berger_spectrum_source_check,
        growth_source_bookkeeping_check,
        density_feedback_photon_source_check,
        weighted_secondary_macro_particle_check,
        acceleration_end_flux_diagnostic_check,
        electron_multiple_scattering_transport_check,
        particle_escape_mode_check,
        photon_yield_rng_independence_check,
        collapse_time_metric_check,
    ]:
        rows.extend(check())
    return rows


def write_summary(path: Path, rows: list[dict[str, Any]]) -> None:
    passed = sum(1 for row in rows if row["passed"])
    failed = len(rows) - passed
    lines = [
        "# Reduced RZ Unit Checks",
        "",
        "Generated by `scripts/gourbin_reduced_unit_checks.py`.",
        "",
        f"- Passed checks: `{passed}`.",
        f"- Failed checks: `{failed}`.",
        "",
    ]
    if failed:
        lines.append("## Failures")
        lines.append("")
        for row in rows:
            if not row["passed"]:
                lines.append(
                    f"- `{row['check']}` observed `{row['observed']}` expected `{row['expected']}`."
                )
        lines.append("")
    lines.extend(
        [
            "## Covered Invariants",
            "",
            "- weighted seed injection physical-count conservation",
            "- substepped weighted injection conservation",
            "- stratified seed source sampling",
            "- stratified transport diffusion sampling",
            "- required macro-particle metadata fields",
            "- energy-thresholded weighted population diagnostics",
            "- opt-in ESTAR electron energy-loss transport",
            "- weighted low-energy density deposition",
            "- linear particle-grid deposition/interpolation conservation",
            "- field-collapse and density-threshold timing extraction",
            "- low-energy cutoff scaling for deposited source density",
            "- low-energy source-rate density from weighted runaway flux",
            "- attachment decay",
            "- positive/negative low-energy ion fluid bookkeeping",
            "- opt-in conservative low-energy source smoothing",
            "- uniform Maxwell relaxation",
            "- merge weight and moment conservation",
            "- systematic cap-resampling weight conservation",
            "- split weight and moment conservation",
            "- photon attenuation and absorbed-weight bookkeeping",
            "- opt-in XCOM photon attenuation and channel bookkeeping",
            "- opt-in XCOM photon interaction-event coupling",
            "- opt-in bremsstrahlung photon spectrum source bookkeeping",
            "- opt-in bremsstrahlung photon angular/source transport bookkeeping",
            "- weighted growth and photon source bookkeeping",
            "- opt-in low-energy-density photon-yield feedback bookkeeping",
            "- weighted secondary-electron macro-particle records",
            "- weighted acceleration-zone exit flux diagnostics",
            "- opt-in electron multiple-scattering direction transport",
            "- particle escape treatment bookkeeping",
            "- independent seed/electron/photon RNG streams",
        ]
    )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    args = parser.parse_args()

    rows = run_checks()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    write_csv(args.output_dir / "unit_checks.csv", rows)
    (args.output_dir / "unit_checks.json").write_text(
        json.dumps({"checks": rows}, indent=2, sort_keys=True),
        encoding="utf-8",
    )
    write_summary(args.output_dir / "unit_checks_summary.md", rows)
    failed = [row for row in rows if not row["passed"]]
    print(
        f"Wrote {len(rows)} reduced RZ unit checks to {args.output_dir}; "
        f"failed={len(failed)}"
    )
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
