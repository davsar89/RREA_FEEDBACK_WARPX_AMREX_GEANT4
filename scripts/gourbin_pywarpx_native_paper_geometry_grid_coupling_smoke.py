"""Exercise coarse paper-geometry grid coupling through native PyWarpX callbacks.

This is a RAM-light grid-coupling smoke, not a final paper run. It initializes
native WarpX on the Gourbin paper RZ extents with the same coarse grid used by
the paper-geometry preflight, registers the final hook skeletons through native
callback points, streams the fixed weighted seed schedules, and updates
Python-side grid arrays for:

* low-energy electron density,
* positive and negative ion density,
* conductivity,
* finite 400 m acceleration-region ``Ez`` relaxation,
* zero initial field above the acceleration region.

The arrays are tiny (24 x 64 by default) and are explicitly not the final
paper-resolution solver state. Passing this smoke means the native callback
path can couple weighted sources into paper-domain-shaped grid fields without
single-real-electron expansion; it does not validate the final paper scan.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable

import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "1")

from gourbin_pywarpx_callback_smoke import (  # noqa: E402
    HOOK_ORDER,
    ScheduleCursor,
)
from gourbin_pywarpx_final_driver import (  # noqa: E402
    DEFAULT_CONTRACT,
    ROOT,
    load_json,
    probe_pywarpx_environment,
    resolve_workspace_path,
    select_cases,
    workspace_path,
)
from gourbin_pywarpx_native_bridge_smoke import (  # noqa: E402
    CALLBACK_POINT_ORDER,
    close_cursors,
    install_native_callbacks,
)
from gourbin_pywarpx_native_grid_coupling_smoke import (  # noqa: E402
    DEFAULT_MOBILITY_M2_PER_VS,
    EPSILON0,
    QE,
)
from gourbin_pywarpx_native_paper_geometry_preflight import (  # noqa: E402
    DEFAULT_TEMPLATE_MANIFEST,
    PAPER_GEOMETRY,
    PREFLIGHT_DOMAIN,
    estimated_field_bytes,
    paper_cell_counts,
    template_geometry_ok,
)


DEFAULT_OUTPUT_DIR = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_native_paper_geometry_grid_coupling_smoke"
)
DEFAULT_EZ_V_PER_M = float(PAPER_GEOMETRY["electric_field_v_per_m"])


def configure_native_paper_rz(output_dir: Path, domain: dict[str, Any]) -> None:
    import pywarpx

    pywarpx.geometry.dims = "RZ"
    pywarpx.amr.n_cell = list(domain["n_cell"])
    pywarpx.amr.max_grid_size = int(domain["max_grid_size"])
    pywarpx.amr.max_level = int(domain["max_level"])
    pywarpx.geometry.prob_lo = list(domain["prob_lo"])
    pywarpx.geometry.prob_hi = list(domain["prob_hi"])
    pywarpx.boundary.field_lo = ["none", "none"]
    pywarpx.boundary.field_hi = ["none", "none"]
    pywarpx.boundary.particle_lo = ["none", "absorbing"]
    pywarpx.boundary.particle_hi = ["absorbing", "absorbing"]
    pywarpx.algo.maxwell_solver = "Yee"
    pywarpx.algo.particle_shape = 1
    pywarpx.warpx.verbose = 0
    pywarpx.warpx.const_dt = float(domain["const_dt_s"])
    pywarpx.warpx.used_inputs_file = str(
        output_dir / "warpx_used_inputs_native_paper_geometry_grid_coupling"
    )


def grid_geometry(domain: dict[str, Any]) -> dict[str, np.ndarray]:
    nr = int(domain["n_cell"][0])
    nz = int(domain["n_cell"][1])
    r_edges = np.linspace(0.0, float(PAPER_GEOMETRY["domain_radius_m"]), nr + 1)
    z_edges = np.linspace(0.0, float(PAPER_GEOMETRY["domain_height_m"]), nz + 1)
    r_centers = 0.5 * (r_edges[:-1] + r_edges[1:])
    z_centers = 0.5 * (z_edges[:-1] + z_edges[1:])
    r_grid, z_grid = np.meshgrid(r_centers, z_centers, indexing="ij")
    dr2 = r_edges[1:] ** 2 - r_edges[:-1] ** 2
    dz = np.diff(z_edges)
    cell_volume_m3 = math.pi * dr2[:, None] * dz[None, :]
    acceleration_mask = (
        (z_grid >= float(PAPER_GEOMETRY["acceleration_z_min_m"]))
        & (z_grid <= float(PAPER_GEOMETRY["acceleration_z_max_m"]))
    )
    zero_field_mask = ~acceleration_mask
    source_radius_m = 42.0
    source_mask = np.sqrt(r_grid**2 + z_grid**2) <= source_radius_m
    if not bool(np.any(source_mask)):
        source_mask[0, 0] = True
    weights = source_mask.astype(float)
    source_weights = weights / float(np.sum(weights))
    initial_ez_v_per_m = np.where(acceleration_mask, DEFAULT_EZ_V_PER_M, 0.0)
    return {
        "r_centers_m": r_centers,
        "z_centers_m": z_centers,
        "cell_volume_m3": cell_volume_m3,
        "source_mask": source_mask,
        "source_weights": source_weights,
        "acceleration_mask": acceleration_mask,
        "zero_field_mask": zero_field_mask,
        "initial_ez_v_per_m": initial_ez_v_per_m,
    }


@dataclass
class PaperGridCoupledState:
    case_id: str
    schedule_cursor: ScheduleCursor
    final_time_s: float
    dt_s: float
    geometry: dict[str, np.ndarray]
    mobility_m2_per_vs: float = DEFAULT_MOBILITY_M2_PER_VS
    time_s: float = 0.0
    step_index: int = 0
    hook_trace: list[str] = field(default_factory=list)
    diagnostic_rows: list[dict[str, float]] = field(default_factory=list)
    active_electron_macro_particles_scalar_count: int = 0
    active_photon_macro_particles_scalar_count: int = 0
    active_positron_macro_particles_scalar_count: int = 0
    injected_weighted_electrons: float = 0.0
    high_energy_electron_weight: float = 0.0
    photon_weight: float = 0.0
    positron_weight: float = 0.0
    absorbed_photon_weight: float = 0.0
    weighted_diagnostic_count: int = 0

    def __post_init__(self) -> None:
        shape = self.geometry["initial_ez_v_per_m"].shape
        self.low_energy_electron_density_m3 = np.zeros(shape, dtype=float)
        self.positive_ion_density_m3 = np.zeros(shape, dtype=float)
        self.negative_ion_density_m3 = np.zeros(shape, dtype=float)
        self.conductivity_s_per_m = np.zeros(shape, dtype=float)
        self.ez_v_per_m = self.geometry["initial_ez_v_per_m"].astype(float).copy()
        self.pending_low_energy_source_weight = np.zeros(shape, dtype=float)
        self.pending_positive_ion_source_weight = np.zeros(shape, dtype=float)
        self.total_low_energy_source_weight = 0.0
        self.total_positive_ion_source_weight = 0.0
        self.total_deposited_low_energy_weight = 0.0
        self.total_deposited_positive_ion_weight = 0.0
        self.total_attached_density_integral = 0.0
        self.previous_mean_acceleration_field_fraction = 1.0
        self.field_update_monotonic = True

    @property
    def step_end_s(self) -> float:
        return min(self.final_time_s, self.time_s + self.dt_s)

    @property
    def acceleration_mask(self) -> np.ndarray:
        return self.geometry["acceleration_mask"]

    @property
    def zero_field_mask(self) -> np.ndarray:
        return self.geometry["zero_field_mask"]

    @property
    def cell_volume_m3(self) -> np.ndarray:
        return self.geometry["cell_volume_m3"]

    def trace(self, hook_id: str) -> None:
        self.hook_trace.append(hook_id)

    def pywarpx_weighted_schedule_particle_injection_callback(self) -> None:
        hook_id = "pywarpx_weighted_schedule_particle_injection_callback"
        self.trace(hook_id)
        emitted_rows, emitted_weight = self.schedule_cursor.consume_until(
            self.step_end_s
        )
        self.active_electron_macro_particles_scalar_count += emitted_rows
        self.injected_weighted_electrons += emitted_weight
        self.high_energy_electron_weight += emitted_weight

    def pywarpx_research_electron_collision_transport_callback(self) -> None:
        hook_id = "pywarpx_research_electron_collision_transport_callback"
        self.trace(hook_id)
        collision_fraction = min(2.5e-4, max(self.dt_s / 1.0e-6, 0.0) * 5.0e-4)
        source_weight = self.high_energy_electron_weight * collision_fraction
        secondary_weight = source_weight * 0.02
        deposited = source_weight * self.geometry["source_weights"]
        self.pending_low_energy_source_weight += deposited
        self.pending_positive_ion_source_weight += deposited
        self.total_low_energy_source_weight += source_weight
        self.total_positive_ion_source_weight += source_weight
        self.high_energy_electron_weight += secondary_weight

    def pywarpx_bremsstrahlung_photon_source_callback(self) -> None:
        hook_id = "pywarpx_bremsstrahlung_photon_source_callback"
        self.trace(hook_id)
        photon_source_weight = self.high_energy_electron_weight * min(
            1.0e-4, max(self.dt_s / 1.0e-6, 0.0) * 2.0e-4
        )
        if photon_source_weight > 0.0:
            self.photon_weight += photon_source_weight
            self.active_photon_macro_particles_scalar_count += 1

    def pywarpx_xcom_photon_event_callback(self) -> None:
        hook_id = "pywarpx_xcom_photon_event_callback"
        self.trace(hook_id)
        interaction_fraction = min(5.0e-5, max(self.dt_s / 1.0e-6, 0.0) * 1.0e-4)
        interacted = self.photon_weight * interaction_fraction
        self.photon_weight = max(self.photon_weight - interacted, 0.0)
        self.absorbed_photon_weight += interacted
        recoil_weight = interacted * 0.2
        pair_weight = interacted * 0.02
        self.high_energy_electron_weight += recoil_weight + pair_weight
        self.positron_weight += pair_weight
        if recoil_weight + pair_weight > 0.0:
            self.active_electron_macro_particles_scalar_count += 1
        if pair_weight > 0.0:
            self.active_positron_macro_particles_scalar_count += 1

    def pywarpx_low_energy_fluid_density_update_callback(self) -> None:
        hook_id = "pywarpx_low_energy_fluid_density_update_callback"
        self.trace(hook_id)
        density_source = self.pending_low_energy_source_weight / self.cell_volume_m3
        ion_source = self.pending_positive_ion_source_weight / self.cell_volume_m3
        attachment_fraction = min(self.dt_s / 5.0e-7, 0.25)
        attached_density = self.low_energy_electron_density_m3 * attachment_fraction
        self.low_energy_electron_density_m3 = np.maximum(
            self.low_energy_electron_density_m3 + density_source - attached_density,
            0.0,
        )
        self.positive_ion_density_m3 += ion_source
        self.negative_ion_density_m3 += attached_density
        self.total_deposited_low_energy_weight += float(
            np.sum(self.pending_low_energy_source_weight)
        )
        self.total_deposited_positive_ion_weight += float(
            np.sum(self.pending_positive_ion_source_weight)
        )
        self.total_attached_density_integral += float(
            np.sum(attached_density * self.cell_volume_m3)
        )
        self.pending_low_energy_source_weight.fill(0.0)
        self.pending_positive_ion_source_weight.fill(0.0)
        self.conductivity_s_per_m = (
            QE * self.mobility_m2_per_vs * self.low_energy_electron_density_m3
        )

    def pywarpx_conductivity_coupled_field_update_callback(self) -> None:
        hook_id = "pywarpx_conductivity_coupled_field_update_callback"
        self.trace(hook_id)
        decay = np.exp(-self.conductivity_s_per_m * self.dt_s / EPSILON0)
        self.ez_v_per_m[self.acceleration_mask] *= decay[self.acceleration_mask]
        mean_fraction = self.mean_acceleration_field_fraction
        self.field_update_monotonic = (
            self.field_update_monotonic
            and mean_fraction <= self.previous_mean_acceleration_field_fraction + 1.0e-15
        )
        self.previous_mean_acceleration_field_fraction = mean_fraction

    @property
    def acceleration_field_fraction(self) -> np.ndarray:
        return self.ez_v_per_m[self.acceleration_mask] / DEFAULT_EZ_V_PER_M

    @property
    def mean_acceleration_field_fraction(self) -> float:
        return float(np.mean(self.acceleration_field_fraction))

    @property
    def min_acceleration_field_fraction(self) -> float:
        return float(np.min(self.acceleration_field_fraction))

    @property
    def max_zero_region_abs_field_v_per_m(self) -> float:
        return float(np.max(np.abs(self.ez_v_per_m[self.zero_field_mask])))

    def pywarpx_weighted_output_diagnostic_writer(self) -> None:
        hook_id = "pywarpx_weighted_output_diagnostic_writer"
        self.trace(hook_id)
        self.weighted_diagnostic_count += 1
        if self.step_index == 0 or self.step_end_s >= self.final_time_s:
            self.diagnostic_rows.append(
                {
                    "time_s": self.step_end_s,
                    "injected_weighted_electrons": self.injected_weighted_electrons,
                    "weighted_high_energy_electrons_ge_1MeV": self.high_energy_electron_weight,
                    "weighted_photons_ge_1keV": self.photon_weight,
                    "macro_high_energy_electrons_scalar_count": float(
                        self.active_electron_macro_particles_scalar_count
                    ),
                    "macro_photons_scalar_count": float(
                        self.active_photon_macro_particles_scalar_count
                    ),
                    "max_low_energy_density_m3": float(
                        np.max(self.low_energy_electron_density_m3)
                    ),
                    "max_conductivity_s_per_m": float(
                        np.max(self.conductivity_s_per_m)
                    ),
                    "mean_acceleration_field_fraction": self.mean_acceleration_field_fraction,
                    "min_acceleration_field_fraction": self.min_acceleration_field_fraction,
                    "fraction_acceleration_cells_below_50pct_field": float(
                        np.mean(self.acceleration_field_fraction < 0.5)
                    ),
                    "max_zero_region_abs_field_v_per_m": self.max_zero_region_abs_field_v_per_m,
                }
            )


def build_states(
    cases: list[dict[str, Any]], domain: dict[str, Any]
) -> tuple[list[PaperGridCoupledState], list[ScheduleCursor]]:
    geometry = grid_geometry(domain)
    states: list[PaperGridCoupledState] = []
    cursors: list[ScheduleCursor] = []
    for case in cases:
        case_contract = load_json(resolve_workspace_path(str(case["contract_path"])))
        fixed_source = case_contract["fixed_source"]
        paper_setup = case_contract["paper_setup"]
        cursor = ScheduleCursor(
            resolve_workspace_path(str(fixed_source["seed_schedule_path"])),
            str(case["case_id"]),
        )
        cursor.__enter__()
        cursors.append(cursor)
        states.append(
            PaperGridCoupledState(
                case_id=str(case["case_id"]),
                schedule_cursor=cursor,
                final_time_s=float(paper_setup["final_time_s"]),
                dt_s=float(paper_setup["nominal_dt_s"]),
                geometry=geometry,
            )
        )
    return states, cursors


def make_native_callbacks(
    states: list[PaperGridCoupledState],
) -> dict[str, Callable[[], None]]:
    functions: dict[str, Callable[[], None]] = {}
    for hook_id in HOOK_ORDER:

        def callback(hook_id: str = hook_id) -> None:
            for state in states:
                getattr(state, hook_id)()

        functions[hook_id] = callback
    return functions


def execute_native_callback_points(states: list[PaperGridCoupledState]) -> int:
    import pywarpx

    callback_point_calls = 0
    final_time_s = max(state.final_time_s for state in states)
    dt_s = min(state.dt_s for state in states)
    time_s = 0.0
    while time_s < final_time_s - 0.5 * dt_s:
        for callback_point in CALLBACK_POINT_ORDER:
            pywarpx.libwarpx.libwarpx_so.execute_python_callback(callback_point)
            callback_point_calls += 1
        time_s = min(final_time_s, time_s + dt_s)
        for state in states:
            state.time_s = min(state.final_time_s, state.time_s + state.dt_s)
            state.step_index += 1
    return callback_point_calls


def masked_uniform_maxwell_relaxation_check(domain: dict[str, Any]) -> dict[str, Any]:
    geometry = grid_geometry(domain)
    density_m3 = 1.0e14
    dt_s = 5.0e-8
    steps = 20
    sigma = QE * DEFAULT_MOBILITY_M2_PER_VS * density_m3
    field = geometry["initial_ez_v_per_m"].astype(float).copy()
    conductivity = np.where(geometry["acceleration_mask"], sigma, 0.0)
    for _ in range(steps):
        decay = np.exp(-conductivity * dt_s / EPSILON0)
        field[geometry["acceleration_mask"]] *= decay[geometry["acceleration_mask"]]
    observed_fraction = float(
        np.mean(field[geometry["acceleration_mask"]] / DEFAULT_EZ_V_PER_M)
    )
    expected_fraction = math.exp(-sigma * dt_s * steps / EPSILON0)
    zero_region_max_abs = float(np.max(np.abs(field[geometry["zero_field_mask"]])))
    abs_error = abs(observed_fraction - expected_fraction)
    return {
        "density_m3": density_m3,
        "mobility_m2_per_vs": DEFAULT_MOBILITY_M2_PER_VS,
        "sigma_s_per_m": sigma,
        "dt_s": dt_s,
        "steps": steps,
        "observed_acceleration_field_fraction": observed_fraction,
        "expected_acceleration_field_fraction": expected_fraction,
        "zero_region_max_abs_field_v_per_m": zero_region_max_abs,
        "abs_error": abs_error,
        "passed": abs_error <= 1.0e-14 and zero_region_max_abs == 0.0,
    }


def case_payload(
    state: PaperGridCoupledState,
    case: dict[str, Any],
    output_dir: Path,
    domain: dict[str, Any],
) -> dict[str, Any]:
    case_contract = load_json(resolve_workspace_path(str(case["contract_path"])))
    expected_weight = float(case_contract["fixed_source"]["represented_physical_electrons"])
    expected_rows = int(case_contract["fixed_source"]["seed_macro_particles"])
    weight_error = state.schedule_cursor.represented_weight_streamed - expected_weight
    expected_trace: list[str] = []
    for _ in range(state.step_index):
        expected_trace.extend(HOOK_ORDER)
    hook_order_ok = state.hook_trace == expected_trace
    schedule_ok = (
        state.schedule_cursor.rows_streamed == expected_rows
        and state.schedule_cursor.case_id_mismatch_count == 0
        and abs(weight_error) <= max(1.0, expected_weight) * 2.0e-12
    )
    seed_schedule_cap_ok = (
        state.schedule_cursor.rows_streamed <= 10_000
        and state.schedule_cursor.max_rows_buffered_at_once <= 1
    )
    deposition_error = abs(
        state.total_deposited_low_energy_weight - state.total_low_energy_source_weight
    )
    positive_ion_deposition_error = abs(
        state.total_deposited_positive_ion_weight
        - state.total_positive_ion_source_weight
    )
    deposition_tol = max(1.0, state.total_low_energy_source_weight) * 1.0e-12
    grid_nonnegative = all(
        bool(np.all(array >= -1.0e-30))
        for array in [
            state.low_energy_electron_density_m3,
            state.positive_ion_density_m3,
            state.negative_ion_density_m3,
            state.conductivity_s_per_m,
            state.ez_v_per_m,
        ]
    )
    density_positive = float(np.max(state.low_energy_electron_density_m3)) > 0.0
    zero_field_preserved = state.max_zero_region_abs_field_v_per_m == 0.0
    status = (
        "native_paper_geometry_grid_coupling_smoke_ready_not_final_run"
        if hook_order_ok
        and schedule_ok
        and seed_schedule_cap_ok
        and deposition_error <= deposition_tol
        and positive_ion_deposition_error <= deposition_tol
        and grid_nonnegative
        and density_positive
        and zero_field_preserved
        and state.field_update_monotonic
        else "native_paper_geometry_grid_coupling_smoke_failed"
    )
    case_dir = output_dir / "cases" / str(case["case_id"])
    case_dir.mkdir(parents=True, exist_ok=True)
    fields_path = case_dir / "native_paper_geometry_grid_coupling_fields.npz"
    np.savez_compressed(
        fields_path,
        r_centers_m=state.geometry["r_centers_m"],
        z_centers_m=state.geometry["z_centers_m"],
        cell_volume_m3=state.cell_volume_m3,
        source_mask=state.geometry["source_mask"],
        acceleration_mask=state.acceleration_mask,
        zero_field_mask=state.zero_field_mask,
        initial_ez_v_per_m=state.geometry["initial_ez_v_per_m"],
        ez_v_per_m=state.ez_v_per_m,
        low_energy_electron_density_m3=state.low_energy_electron_density_m3,
        positive_ion_density_m3=state.positive_ion_density_m3,
        negative_ion_density_m3=state.negative_ion_density_m3,
        conductivity_s_per_m=state.conductivity_s_per_m,
    )
    payload = {
        "case_id": state.case_id,
        "status": status,
        "scope": "native_paper_geometry_grid_coupling_smoke_only_not_final_promotion",
        "contract_path": case["contract_path"],
        "warpx_template_path": case_contract.get("warpx_template", {}).get("input_path", ""),
        "seed_schedule_path": workspace_path(state.schedule_cursor.path),
        "grid_fields_npz_path": workspace_path(fields_path),
        "paper_geometry": PAPER_GEOMETRY,
        "preflight_domain": domain,
        "grid_shape": list(state.ez_v_per_m.shape),
        "grid_field_arrays_allocated": True,
        "particle_arrays_allocated": False,
        "single_real_electron_records_used": False,
        "final_run_validated": False,
        "hook_order_ok": hook_order_ok,
        "schedule_rows_streamed": state.schedule_cursor.rows_streamed,
        "expected_schedule_rows": expected_rows,
        "represented_weight_streamed": state.schedule_cursor.represented_weight_streamed,
        "expected_represented_weight": expected_weight,
        "represented_weight_error": weight_error,
        "case_id_mismatch_count": state.schedule_cursor.case_id_mismatch_count,
        "max_rows_buffered_at_once": state.schedule_cursor.max_rows_buffered_at_once,
        "seed_schedule_cap_ok": seed_schedule_cap_ok,
        "step_count": state.step_index,
        "hook_invocation_count": len(state.hook_trace),
        "weighted_diagnostic_count": state.weighted_diagnostic_count,
        "source_deposition_weight_conserved": deposition_error <= deposition_tol,
        "source_deposition_weight_error": deposition_error,
        "positive_ion_deposition_weight_error": positive_ion_deposition_error,
        "density_fields_nonnegative": grid_nonnegative,
        "field_update_monotonic": state.field_update_monotonic,
        "finite_acceleration_region_cells": int(np.sum(state.acceleration_mask)),
        "zero_initial_field_region_cells": int(np.sum(state.zero_field_mask)),
        "source_region_cells": int(np.sum(state.geometry["source_mask"])),
        "zero_field_preserved": zero_field_preserved,
        "scalar_placeholder_counters_are_not_allocated_particles": True,
        "active_macro_particle_scalar_counts": {
            "electron_mps": state.active_electron_macro_particles_scalar_count,
            "photon_mps": state.active_photon_macro_particles_scalar_count,
            "positron_mps": state.active_positron_macro_particles_scalar_count,
        },
        "diagnostic_rows": state.diagnostic_rows,
        "final_grid_summary": {
            "max_low_energy_electron_density_m3": float(
                np.max(state.low_energy_electron_density_m3)
            ),
            "total_low_energy_electron_weight_equivalent": float(
                np.sum(state.low_energy_electron_density_m3 * state.cell_volume_m3)
            ),
            "max_positive_ion_density_m3": float(
                np.max(state.positive_ion_density_m3)
            ),
            "max_negative_ion_density_m3": float(
                np.max(state.negative_ion_density_m3)
            ),
            "max_conductivity_s_per_m": float(np.max(state.conductivity_s_per_m)),
            "mean_acceleration_field_fraction": state.mean_acceleration_field_fraction,
            "min_acceleration_field_fraction": state.min_acceleration_field_fraction,
            "fraction_acceleration_cells_below_50pct_field": float(
                np.mean(state.acceleration_field_fraction < 0.5)
            ),
            "max_zero_region_abs_field_v_per_m": state.max_zero_region_abs_field_v_per_m,
        },
        "final_weighted_particle_summary": {
            "injected_weighted_electrons": state.injected_weighted_electrons,
            "weighted_high_energy_electrons_ge_1MeV": state.high_energy_electron_weight,
            "weighted_photons_ge_1keV": state.photon_weight,
            "weighted_positrons": state.positron_weight,
        },
    }
    case_path = case_dir / "native_paper_geometry_grid_coupling_smoke.json"
    payload["native_paper_geometry_grid_coupling_smoke_path"] = workspace_path(case_path)
    case_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return payload


def write_cases_csv(path: Path, cases: list[dict[str, Any]]) -> None:
    rows = [
        {
            "case_id": case["case_id"],
            "status": case["status"],
            "schedule_rows_streamed": case["schedule_rows_streamed"],
            "represented_weight_streamed": case["represented_weight_streamed"],
            "hook_invocation_count": case["hook_invocation_count"],
            "max_low_energy_electron_density_m3": case["final_grid_summary"][
                "max_low_energy_electron_density_m3"
            ],
            "mean_acceleration_field_fraction": case["final_grid_summary"][
                "mean_acceleration_field_fraction"
            ],
            "max_zero_region_abs_field_v_per_m": case["final_grid_summary"][
                "max_zero_region_abs_field_v_per_m"
            ],
            "native_paper_geometry_grid_coupling_smoke_path": case[
                "native_paper_geometry_grid_coupling_smoke_path"
            ],
        }
        for case in cases
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def write_readme(path: Path, summary: dict[str, Any]) -> None:
    lines = [
        "# Gourbin 2024 Native Paper-Geometry Grid Coupling Smoke",
        "",
        "Generated by `scripts/gourbin_pywarpx_native_paper_geometry_grid_coupling_smoke.py`.",
        "",
        "This initializes native WarpX on the paper RZ extents with a coarse",
        "grid, streams the fixed weighted schedules, and updates Python-side",
        "paper-domain grid arrays for low-energy density, ion density,",
        "conductivity, and finite-region Ez relaxation. It is not a final",
        "paper-resolution run and not a paper-run promotion.",
        "",
        f"- Status: `{summary['status']}`.",
        f"- Case count: `{summary['case_count']}`.",
        f"- Ready cases: `{summary['ready_case_count']}`.",
        f"- RZ cells: `{summary['preflight_domain_cell_counts']['total_rz_cells']}`.",
        f"- Acceleration-region cells: `{summary['preflight_domain_cell_counts']['acceleration_region_rz_cells']}`.",
        f"- Zero-initial-field cells: `{summary['preflight_domain_cell_counts']['zero_initial_field_rz_cells']}`.",
        f"- Schedule rows streamed: `{summary['total_schedule_rows_streamed']}`.",
        f"- Max rows buffered at once: `{summary['max_rows_buffered_at_once']}`.",
        "",
        "## Cases",
        "",
        "| Case | Status | Rows | Max density | Mean accel-field fraction |",
        "| --- | --- | ---: | ---: | ---: |",
    ]
    for case in summary["cases"]:
        grid = case["final_grid_summary"]
        lines.append(
            f"| `{case['case_id']}` | `{case['status']}` | "
            f"`{case['schedule_rows_streamed']}` | "
            f"`{grid['max_low_energy_electron_density_m3']:.6g}` | "
            f"`{grid['mean_acceleration_field_fraction']:.12g}` |"
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--contract-json", type=Path, default=DEFAULT_CONTRACT)
    parser.add_argument("--template-manifest", type=Path, default=DEFAULT_TEMPLATE_MANIFEST)
    parser.add_argument("--case-id", default="all")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--radial-cells", type=int, default=PREFLIGHT_DOMAIN["n_cell"][0])
    parser.add_argument("--axial-cells", type=int, default=PREFLIGHT_DOMAIN["n_cell"][1])
    parser.add_argument("--max-rz-cells", type=int, default=2000)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    domain = dict(PREFLIGHT_DOMAIN)
    domain["n_cell"] = [int(args.radial_cells), int(args.axial_cells)]
    if int(args.radial_cells) * int(args.axial_cells) > int(args.max_rz_cells):
        raise SystemExit(
            "Refusing paper-geometry grid coupling smoke above "
            f"{args.max_rz_cells} RZ cells without an explicit larger cap."
        )
    if int(args.radial_cells) % 8 or int(args.axial_cells) % 8:
        raise SystemExit(
            "Refusing paper-geometry grid coupling smoke because AMReX requires "
            "both RZ cell counts to be divisible by blocking_factor=8."
        )
    domain["cell_size_m"] = [
        PAPER_GEOMETRY["domain_radius_m"] / int(args.radial_cells),
        PAPER_GEOMETRY["domain_height_m"] / int(args.axial_cells),
    ]

    contract = load_json(args.contract_json)
    selected_cases = select_cases(contract, args.case_id)
    template_check = template_geometry_ok(args.template_manifest, selected_cases)
    pywarpx_environment = probe_pywarpx_environment()

    import pywarpx
    import pywarpx.callbacks as callbacks

    configure_native_paper_rz(args.output_dir, domain)
    states: list[PaperGridCoupledState] = []
    cursors: list[ScheduleCursor] = []
    native_initialized = False
    registration: dict[str, Any] = {}
    native_callback_point_call_count = 0
    errors: list[str] = []
    try:
        states, cursors = build_states(selected_cases, domain)
        functions = make_native_callbacks(states)
        pywarpx.warpx.init(max_step=int(domain["max_step"]))
        native_initialized = True
        registration = install_native_callbacks(functions)
        native_callback_point_call_count = execute_native_callback_points(states)
    except Exception as exc:
        errors.append(str(exc))
    finally:
        close_cursors(cursors)
        try:
            callbacks.clear_all()
        except Exception as exc:
            errors.append(f"callback clear failed: {exc}")
        if native_initialized:
            try:
                pywarpx.warpx.finalize()
                pywarpx.libwarpx.initialized = False
            except Exception as exc:
                errors.append(f"native finalize failed: {exc}")

    case_payloads = [
        case_payload(state, case, args.output_dir, domain)
        for state, case in zip(states, selected_cases)
    ]
    ready_case_count = sum(
        1
        for case in case_payloads
        if case["status"] == "native_paper_geometry_grid_coupling_smoke_ready_not_final_run"
    )
    registration_ok = bool(registration) and all(
        item.get("installed") is True for item in registration.values()
    )
    total_rows = sum(int(case["schedule_rows_streamed"]) for case in case_payloads)
    total_hook_invocations = sum(
        int(case["hook_invocation_count"]) for case in case_payloads
    )
    max_rows_buffered = max(
        [int(case["max_rows_buffered_at_once"]) for case in case_payloads] or [0]
    )
    relaxation_check = masked_uniform_maxwell_relaxation_check(domain)
    validation_errors = (
        errors
        + template_check["errors"]
        + [
            f"{case['case_id']}: {case['status']}"
            for case in case_payloads
            if case["status"]
            != "native_paper_geometry_grid_coupling_smoke_ready_not_final_run"
        ]
    )
    if not relaxation_check["passed"]:
        validation_errors.append("masked uniform Maxwell relaxation check failed")
    status = (
        "native_paper_geometry_grid_coupling_smoke_ready_not_final_runs"
        if native_initialized
        and registration_ok
        and ready_case_count == len(case_payloads)
        and template_check["paper_geometry_matches_templates"]
        and total_rows == len(case_payloads) * 10_000
        and max_rows_buffered <= 1
        and relaxation_check["passed"]
        and not validation_errors
        else "native_paper_geometry_grid_coupling_smoke_failed"
    )
    cell_counts = paper_cell_counts(domain)
    geometry = grid_geometry(domain)
    summary = {
        "description": "Native PyWarpX/libwarpx paper-geometry grid-coupling smoke for Gourbin final hooks.",
        "generated_by": "scripts/gourbin_pywarpx_native_paper_geometry_grid_coupling_smoke.py",
        "status": status,
        "scope": "native_paper_geometry_grid_coupling_smoke_only_not_executable_final_solver_not_paper_promotion",
        "contract_path": workspace_path(args.contract_json),
        "template_geometry_check": template_check,
        "case_count": len(case_payloads),
        "ready_case_count": ready_case_count,
        "validation_error_count": len(validation_errors),
        "validation_errors": validation_errors,
        "paper_geometry": PAPER_GEOMETRY,
        "preflight_domain": domain,
        "preflight_domain_cell_counts": cell_counts,
        "source_region_cell_count": int(np.sum(geometry["source_mask"])),
        "estimated_field_and_scratch_bytes": estimated_field_bytes(domain),
        "native_warpx_initialized": native_initialized,
        "native_callback_registration_ok": registration_ok,
        "native_callback_point_call_count": native_callback_point_call_count,
        "registration": registration,
        "callback_point_order": CALLBACK_POINT_ORDER,
        "hook_order": HOOK_ORDER,
        "grid_field_schema": [
            "r_centers_m",
            "z_centers_m",
            "cell_volume_m3",
            "source_mask",
            "acceleration_mask",
            "zero_field_mask",
            "initial_ez_v_per_m",
            "ez_v_per_m",
            "low_energy_electron_density_m3",
            "positive_ion_density_m3",
            "negative_ion_density_m3",
            "conductivity_s_per_m",
        ],
        "total_schedule_rows_streamed": total_rows,
        "total_hook_invocation_count": total_hook_invocations,
        "max_rows_buffered_at_once": max_rows_buffered,
        "single_real_electron_records_used": False,
        "particle_arrays_allocated": False,
        "grid_field_arrays_allocated": True,
        "final_run_validated": False,
        "masked_uniform_maxwell_relaxation_check": relaxation_check,
        "pywarpx_environment": pywarpx_environment,
        "cases": case_payloads,
    }
    summary_path = args.output_dir / "native_paper_geometry_grid_coupling_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    write_cases_csv(
        args.output_dir / "native_paper_geometry_grid_coupling_cases.csv",
        case_payloads,
    )
    write_readme(args.output_dir / "README.md", summary)
    print(
        "Wrote native paper-geometry grid-coupling smoke; "
        f"status={status} cases={len(case_payloads)} ready={ready_case_count} "
        f"rows={total_rows} cells={cell_counts['total_rz_cells']}"
    )
    if validation_errors:
        sys.exit(1)


if __name__ == "__main__":
    main()
