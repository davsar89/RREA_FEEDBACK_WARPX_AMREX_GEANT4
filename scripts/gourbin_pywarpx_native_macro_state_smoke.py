"""Exercise bounded weighted macro-particle state through native callbacks.

This is a RAM-light state-coupling smoke, not a final paper run.  It initializes
the same tiny 4x4 native RZ WarpX domain used by the other PyWarpX smokes,
registers the planned Gourbin hook skeletons through native libwarpx callback
points, and carries final-solver-side weighted macro-particle arrays with the
contract fields.

The smoke verifies that fixed seed schedules can become bounded electron
macro-particle records, that photon/positron macro-particle records carry
number weights, that low-energy products deposit to grid density fields, and
that weighted diagnostics are computed from weights rather than raw record
counts.  It does not allocate real-electron records and does not promote any
output as a validated paper result.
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
    PYWARPX_CALLBACK_POINTS,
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
    NATIVE_DOMAIN,
    close_cursors,
    install_native_callbacks,
)
from gourbin_pywarpx_native_grid_coupling_smoke import (  # noqa: E402
    DEFAULT_EZ_V_PER_M,
    DEFAULT_MOBILITY_M2_PER_VS,
    EPSILON0,
    GRID_SHAPE,
    QE,
    SOURCE_MASK,
    source_volume_m3,
)


DEFAULT_OUTPUT_DIR = (
    ROOT / "cases" / "gourbin_2024" / "final_solver_native_macro_state_smoke"
)
MAX_ELECTRON_MACRO_PARTICLES = 10_000
MAX_PHOTON_MACRO_PARTICLES = 10_000
MAX_POSITRON_MACRO_PARTICLES = 10_000
ELECTRON_FIELDS = [
    "r_m",
    "z_m",
    "weight_real_electrons",
    "kinetic_energy_eV",
    "mu_z",
    "age_s",
    "generation_id",
    "species_id",
]
PHOTON_FIELDS = [
    "r_m",
    "z_m",
    "weight_real_photons",
    "energy_eV",
    "mu_z",
    "age_s",
    "generation_id",
    "species_id",
]
POSITRON_FIELDS = [
    "r_m",
    "z_m",
    "weight_real_positrons",
    "kinetic_energy_eV",
    "mu_z",
    "age_s",
    "generation_id",
    "species_id",
]


def configure_tiny_native_rz(output_dir: Path) -> None:
    import pywarpx

    pywarpx.geometry.dims = "RZ"
    pywarpx.amr.n_cell = NATIVE_DOMAIN["n_cell"]
    pywarpx.amr.max_grid_size = NATIVE_DOMAIN["max_grid_size"]
    pywarpx.amr.max_level = NATIVE_DOMAIN["max_level"]
    pywarpx.geometry.prob_lo = NATIVE_DOMAIN["prob_lo"]
    pywarpx.geometry.prob_hi = NATIVE_DOMAIN["prob_hi"]
    pywarpx.boundary.field_lo = ["none", "periodic"]
    pywarpx.boundary.field_hi = ["none", "periodic"]
    pywarpx.boundary.particle_lo = ["none", "periodic"]
    pywarpx.boundary.particle_hi = ["absorbing", "periodic"]
    pywarpx.algo.maxwell_solver = "Yee"
    pywarpx.algo.particle_shape = 1
    pywarpx.warpx.verbose = 0
    pywarpx.warpx.const_dt = NATIVE_DOMAIN["const_dt_s"]
    pywarpx.warpx.used_inputs_file = str(
        output_dir / "warpx_used_inputs_native_macro_state"
    )


@dataclass
class StreamingScheduleCursor:
    path: Path
    case_id: str
    handle: Any | None = None
    reader: csv.DictReader | None = None
    next_row: dict[str, str] | None = None
    rows_streamed: int = 0
    represented_weight_streamed: float = 0.0
    max_rows_buffered_at_once: int = 1
    case_id_mismatch_count: int = 0

    def __enter__(self) -> "StreamingScheduleCursor":
        self.handle = self.path.open("r", newline="", encoding="utf-8")
        self.reader = csv.DictReader(self.handle)
        self.next_row = next(self.reader, None)
        return self

    def __exit__(self, *_exc: object) -> None:
        if self.handle is not None:
            self.handle.close()

    def consume_until(
        self, time_s: float, on_row: Callable[[dict[str, str]], None]
    ) -> tuple[int, float]:
        if self.reader is None:
            raise RuntimeError("schedule cursor was not opened")
        emitted_rows = 0
        emitted_weight = 0.0
        while self.next_row is not None and float(self.next_row["time_s"]) <= time_s:
            row = self.next_row
            if row.get("case_id") != self.case_id:
                self.case_id_mismatch_count += 1
            weight = float(row["represented_real_electrons"])
            on_row(row)
            emitted_rows += 1
            emitted_weight += weight
            self.rows_streamed += 1
            self.represented_weight_streamed += weight
            self.next_row = next(self.reader, None)
        return emitted_rows, emitted_weight


class MacroParticleTable:
    def __init__(self, fields: list[str], capacity: int) -> None:
        self.fields = fields
        self.capacity = capacity
        self.count = 0
        self.arrays = {field: np.zeros(capacity, dtype=float) for field in fields}
        self.merged_overflow_weight = 0.0

    def append(self, values: dict[str, float]) -> bool:
        if self.count >= self.capacity:
            self.merged_overflow_weight += float(
                values.get("weight_real_electrons", 0.0)
                or values.get("weight_real_photons", 0.0)
                or values.get("weight_real_positrons", 0.0)
                or 0.0
            )
            return False
        index = self.count
        for field in self.fields:
            self.arrays[field][index] = float(values.get(field, 0.0))
        self.count += 1
        return True

    def active(self, field: str) -> np.ndarray:
        return self.arrays[field][: self.count]

    def sum(self, field: str) -> float:
        return float(np.sum(self.active(field)))

    def weighted_mean(self, field: str, weight_field: str) -> float:
        weights = self.active(weight_field)
        total = float(np.sum(weights))
        if total <= 0.0:
            return 0.0
        return float(np.sum(self.active(field) * weights) / total)

    def scale_weights(self, weight_field: str, factor: float) -> float:
        if self.count == 0:
            return 0.0
        weights = self.active(weight_field)
        removed = float(np.sum(weights * (1.0 - factor)))
        weights *= factor
        return removed

    def age(self, dt_s: float) -> None:
        if "age_s" in self.arrays and self.count:
            self.arrays["age_s"][: self.count] += dt_s

    def schema_ok(self) -> bool:
        return sorted(self.fields) == sorted(self.arrays.keys())


@dataclass
class MacroStateSmokeState:
    case_id: str
    schedule_cursor: StreamingScheduleCursor
    final_time_s: float
    dt_s: float
    source_volume_m3: float
    mobility_m2_per_vs: float = DEFAULT_MOBILITY_M2_PER_VS
    time_s: float = 0.0
    step_index: int = 0
    hook_trace: list[str] = field(default_factory=list)
    diagnostic_rows: list[dict[str, float]] = field(default_factory=list)
    injected_weighted_electrons: float = 0.0
    total_low_energy_source_weight = 0.0
    total_deposited_low_energy_weight = 0.0
    total_positive_ion_source_weight = 0.0
    total_deposited_positive_ion_weight = 0.0
    weighted_diagnostic_count: int = 0
    field_update_monotonic: bool = True
    previous_mean_field_fraction: float = 1.0

    def __post_init__(self) -> None:
        self.electrons = MacroParticleTable(
            ELECTRON_FIELDS, MAX_ELECTRON_MACRO_PARTICLES
        )
        self.photons = MacroParticleTable(PHOTON_FIELDS, MAX_PHOTON_MACRO_PARTICLES)
        self.positrons = MacroParticleTable(
            POSITRON_FIELDS, MAX_POSITRON_MACRO_PARTICLES
        )
        source_cells = int(SOURCE_MASK.sum())
        cell_volume = self.source_volume_m3 / float(source_cells)
        self.cell_volume_m3 = np.full(GRID_SHAPE, cell_volume, dtype=float)
        self.low_energy_electron_density_m3 = np.zeros(GRID_SHAPE, dtype=float)
        self.positive_ion_density_m3 = np.zeros(GRID_SHAPE, dtype=float)
        self.negative_ion_density_m3 = np.zeros(GRID_SHAPE, dtype=float)
        self.conductivity_s_per_m = np.zeros(GRID_SHAPE, dtype=float)
        self.ez_v_per_m = np.full(GRID_SHAPE, DEFAULT_EZ_V_PER_M, dtype=float)
        self.pending_low_energy_source_weight = np.zeros(GRID_SHAPE, dtype=float)
        self.pending_positive_ion_source_weight = np.zeros(GRID_SHAPE, dtype=float)
        weights = SOURCE_MASK.astype(float)
        self.source_weights = weights / weights.sum()

    @property
    def step_end_s(self) -> float:
        return min(self.final_time_s, self.time_s + self.dt_s)

    @property
    def mean_field_fraction(self) -> float:
        return float(np.mean(self.ez_v_per_m / DEFAULT_EZ_V_PER_M))

    @property
    def min_field_fraction(self) -> float:
        return float(np.min(self.ez_v_per_m / DEFAULT_EZ_V_PER_M))

    def trace(self, hook_id: str) -> None:
        self.hook_trace.append(hook_id)

    def append_seed_electron(self, row: dict[str, str]) -> None:
        ux = float(row["ux"])
        uy = float(row["uy"])
        uz = float(row["uz"])
        norm = math.sqrt(ux * ux + uy * uy + uz * uz)
        mu_z = uz / norm if norm > 0.0 else 1.0
        self.electrons.append(
            {
                "r_m": float(row["r_m"]),
                "z_m": float(row["z_m"]),
                "weight_real_electrons": float(row["weight_real_electrons"]),
                "kinetic_energy_eV": float(row["kinetic_energy_eV"]),
                "mu_z": mu_z,
                "age_s": 0.0,
                "generation_id": float(row["generation_id"]),
                "species_id": float(row["species_id"]),
            }
        )

    def pywarpx_weighted_schedule_particle_injection_callback(self) -> None:
        hook_id = "pywarpx_weighted_schedule_particle_injection_callback"
        self.trace(hook_id)
        _, emitted_weight = self.schedule_cursor.consume_until(
            self.step_end_s, self.append_seed_electron
        )
        self.injected_weighted_electrons += emitted_weight

    def pywarpx_research_electron_collision_transport_callback(self) -> None:
        hook_id = "pywarpx_research_electron_collision_transport_callback"
        self.trace(hook_id)
        electron_weight = self.electrons.sum("weight_real_electrons")
        collision_fraction = min(2.5e-4, max(self.dt_s / 1.0e-6, 0.0) * 5.0e-4)
        source_weight = electron_weight * collision_fraction
        self.pending_low_energy_source_weight += source_weight * self.source_weights
        self.pending_positive_ion_source_weight += source_weight * self.source_weights
        self.total_low_energy_source_weight += source_weight
        self.total_positive_ion_source_weight += source_weight
        if self.electrons.count:
            energy = self.electrons.active("kinetic_energy_eV")
            energy *= 1.0 - min(collision_fraction * 0.1, 1.0e-4)

    def pywarpx_bremsstrahlung_photon_source_callback(self) -> None:
        hook_id = "pywarpx_bremsstrahlung_photon_source_callback"
        self.trace(hook_id)
        electron_weight = self.electrons.sum("weight_real_electrons")
        photon_weight = electron_weight * min(
            1.0e-4, max(self.dt_s / 1.0e-6, 0.0) * 2.0e-4
        )
        if photon_weight <= 0.0:
            return
        self.photons.append(
            {
                "r_m": self.electrons.weighted_mean("r_m", "weight_real_electrons"),
                "z_m": self.electrons.weighted_mean("z_m", "weight_real_electrons"),
                "weight_real_photons": photon_weight,
                "energy_eV": 1.0e5,
                "mu_z": 1.0,
                "age_s": 0.0,
                "generation_id": 1.0,
                "species_id": 2.0,
            }
        )

    def pywarpx_xcom_photon_event_callback(self) -> None:
        hook_id = "pywarpx_xcom_photon_event_callback"
        self.trace(hook_id)
        interaction_fraction = min(5.0e-5, max(self.dt_s / 1.0e-6, 0.0) * 1.0e-4)
        interacted = self.photons.scale_weights(
            "weight_real_photons", 1.0 - interaction_fraction
        )
        pair_weight = interacted * 0.02
        if pair_weight <= 0.0:
            return
        self.positrons.append(
            {
                "r_m": self.photons.weighted_mean("r_m", "weight_real_photons"),
                "z_m": self.photons.weighted_mean("z_m", "weight_real_photons"),
                "weight_real_positrons": pair_weight,
                "kinetic_energy_eV": 5.0e5,
                "mu_z": 1.0,
                "age_s": 0.0,
                "generation_id": 2.0,
                "species_id": 3.0,
            }
        )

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
        self.pending_low_energy_source_weight.fill(0.0)
        self.pending_positive_ion_source_weight.fill(0.0)
        self.conductivity_s_per_m = (
            QE * self.mobility_m2_per_vs * self.low_energy_electron_density_m3
        )

    def pywarpx_conductivity_coupled_field_update_callback(self) -> None:
        hook_id = "pywarpx_conductivity_coupled_field_update_callback"
        self.trace(hook_id)
        decay = np.exp(-self.conductivity_s_per_m * self.dt_s / EPSILON0)
        self.ez_v_per_m *= decay
        mean_fraction = self.mean_field_fraction
        self.field_update_monotonic = (
            self.field_update_monotonic
            and mean_fraction <= self.previous_mean_field_fraction + 1.0e-15
        )
        self.previous_mean_field_fraction = mean_fraction

    def pywarpx_weighted_output_diagnostic_writer(self) -> None:
        hook_id = "pywarpx_weighted_output_diagnostic_writer"
        self.trace(hook_id)
        self.weighted_diagnostic_count += 1
        if self.step_index == 0 or self.step_end_s >= self.final_time_s:
            self.diagnostic_rows.append(
                {
                    "time_s": self.step_end_s,
                    "injected_weighted_electrons": self.injected_weighted_electrons,
                    "weighted_high_energy_electrons_ge_1MeV": self.electrons.sum(
                        "weight_real_electrons"
                    ),
                    "weighted_photons_ge_1keV": self.photons.sum(
                        "weight_real_photons"
                    ),
                    "weighted_positrons": self.positrons.sum(
                        "weight_real_positrons"
                    ),
                    "macro_high_energy_electrons": float(self.electrons.count),
                    "macro_photons": float(self.photons.count),
                    "macro_positrons": float(self.positrons.count),
                    "max_low_energy_density_m3": float(
                        np.max(self.low_energy_electron_density_m3)
                    ),
                    "mean_acceleration_field_fraction": self.mean_field_fraction,
                    "min_acceleration_field_fraction": self.min_field_fraction,
                }
            )

    def age_particles(self) -> None:
        self.electrons.age(self.dt_s)
        self.photons.age(self.dt_s)
        self.positrons.age(self.dt_s)


def build_states(
    cases: list[dict[str, Any]],
) -> tuple[list[MacroStateSmokeState], list[StreamingScheduleCursor]]:
    states: list[MacroStateSmokeState] = []
    cursors: list[StreamingScheduleCursor] = []
    for case in cases:
        case_contract = load_json(resolve_workspace_path(str(case["contract_path"])))
        fixed_source = case_contract["fixed_source"]
        paper_setup = case_contract["paper_setup"]
        cursor = StreamingScheduleCursor(
            resolve_workspace_path(str(fixed_source["seed_schedule_path"])),
            str(case["case_id"]),
        )
        cursor.__enter__()
        cursors.append(cursor)
        states.append(
            MacroStateSmokeState(
                case_id=str(case["case_id"]),
                schedule_cursor=cursor,
                final_time_s=float(paper_setup["final_time_s"]),
                dt_s=float(paper_setup["nominal_dt_s"]),
                source_volume_m3=source_volume_m3(case_contract),
            )
        )
    return states, cursors


def make_native_callbacks(
    states: list[MacroStateSmokeState],
) -> dict[str, Callable[[], None]]:
    functions: dict[str, Callable[[], None]] = {}
    for hook_id in HOOK_ORDER:

        def callback(hook_id: str = hook_id) -> None:
            for state in states:
                getattr(state, hook_id)()

        functions[hook_id] = callback
    return functions


def execute_native_callback_points(states: list[MacroStateSmokeState]) -> int:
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
            state.age_particles()
    return callback_point_calls


def save_particle_arrays(state: MacroStateSmokeState, case_dir: Path) -> Path:
    path = case_dir / "native_macro_particle_state.npz"
    payload: dict[str, np.ndarray] = {}
    for prefix, table in [
        ("electron", state.electrons),
        ("photon", state.photons),
        ("positron", state.positrons),
    ]:
        for field in table.fields:
            payload[f"{prefix}_{field}"] = table.active(field).copy()
    np.savez_compressed(path, **payload)
    return path


def save_grid_arrays(state: MacroStateSmokeState, case_dir: Path) -> Path:
    path = case_dir / "native_macro_state_grid_fields.npz"
    np.savez_compressed(
        path,
        low_energy_electron_density_m3=state.low_energy_electron_density_m3,
        positive_ion_density_m3=state.positive_ion_density_m3,
        negative_ion_density_m3=state.negative_ion_density_m3,
        conductivity_s_per_m=state.conductivity_s_per_m,
        ez_v_per_m=state.ez_v_per_m,
        cell_volume_m3=state.cell_volume_m3,
    )
    return path


def case_payload(
    state: MacroStateSmokeState, case: dict[str, Any], output_dir: Path
) -> dict[str, Any]:
    case_contract = load_json(resolve_workspace_path(str(case["contract_path"])))
    expected_weight = float(case_contract["fixed_source"]["represented_physical_electrons"])
    expected_rows = int(case_contract["fixed_source"]["seed_macro_particles"])
    expected_trace: list[str] = []
    for _ in range(state.step_index):
        expected_trace.extend(HOOK_ORDER)
    hook_order_ok = state.hook_trace == expected_trace
    weight_error = state.schedule_cursor.represented_weight_streamed - expected_weight
    electron_weight_sum = state.electrons.sum("weight_real_electrons")
    electron_weight_error = electron_weight_sum - expected_weight
    deposition_error = abs(
        state.total_deposited_low_energy_weight - state.total_low_energy_source_weight
    )
    deposition_tol = max(1.0, state.total_low_energy_source_weight) * 1.0e-12
    min_electron_weight = (
        float(np.min(state.electrons.active("weight_real_electrons")))
        if state.electrons.count
        else 0.0
    )
    schema_ok = (
        state.electrons.schema_ok()
        and state.photons.schema_ok()
        and state.positrons.schema_ok()
    )
    counts_within_cap = (
        state.electrons.count <= MAX_ELECTRON_MACRO_PARTICLES
        and state.photons.count <= MAX_PHOTON_MACRO_PARTICLES
        and state.positrons.count <= MAX_POSITRON_MACRO_PARTICLES
    )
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
    schedule_ok = (
        state.schedule_cursor.rows_streamed == expected_rows
        and state.schedule_cursor.case_id_mismatch_count == 0
        and abs(weight_error) <= max(1.0, expected_weight) * 2.0e-12
    )
    electron_weight_ok = abs(electron_weight_error) <= max(1.0, expected_weight) * 2.0e-12
    status = (
        "native_macro_state_smoke_ready_not_executable_final_run"
        if hook_order_ok
        and schedule_ok
        and electron_weight_ok
        and deposition_error <= deposition_tol
        and min_electron_weight > 1.0
        and schema_ok
        and counts_within_cap
        and grid_nonnegative
        and state.field_update_monotonic
        else "native_macro_state_smoke_failed"
    )
    case_dir = output_dir / "cases" / str(case["case_id"])
    case_dir.mkdir(parents=True, exist_ok=True)
    particles_path = save_particle_arrays(state, case_dir)
    fields_path = save_grid_arrays(state, case_dir)
    return {
        "case_id": state.case_id,
        "status": status,
        "scope": "native_macro_state_smoke_only_not_paper_promotion",
        "contract_path": case["contract_path"],
        "seed_schedule_path": workspace_path(state.schedule_cursor.path),
        "particle_arrays_npz_path": workspace_path(particles_path),
        "grid_fields_npz_path": workspace_path(fields_path),
        "particle_arrays_allocated": True,
        "grid_field_arrays_allocated": True,
        "single_real_electron_records_used": False,
        "electron_schema_fields": ELECTRON_FIELDS,
        "photon_schema_fields": PHOTON_FIELDS,
        "positron_schema_fields": POSITRON_FIELDS,
        "particle_schema_ok": schema_ok,
        "hook_order_ok": hook_order_ok,
        "schedule_rows_streamed": state.schedule_cursor.rows_streamed,
        "expected_schedule_rows": expected_rows,
        "represented_weight_streamed": state.schedule_cursor.represented_weight_streamed,
        "expected_represented_weight": expected_weight,
        "represented_weight_error": weight_error,
        "electron_weight_sum": electron_weight_sum,
        "electron_weight_error": electron_weight_error,
        "case_id_mismatch_count": state.schedule_cursor.case_id_mismatch_count,
        "max_rows_buffered_at_once": state.schedule_cursor.max_rows_buffered_at_once,
        "step_count": state.step_index,
        "hook_invocation_count": len(state.hook_trace),
        "weighted_diagnostic_count": state.weighted_diagnostic_count,
        "source_deposition_weight_conserved": deposition_error <= deposition_tol,
        "source_deposition_weight_error": deposition_error,
        "density_fields_nonnegative": grid_nonnegative,
        "field_update_monotonic": state.field_update_monotonic,
        "macro_particle_caps": {
            "electron_mps": MAX_ELECTRON_MACRO_PARTICLES,
            "photon_mps": MAX_PHOTON_MACRO_PARTICLES,
            "positron_mps": MAX_POSITRON_MACRO_PARTICLES,
        },
        "active_macro_particle_counts": {
            "electron_mps": state.electrons.count,
            "photon_mps": state.photons.count,
            "positron_mps": state.positrons.count,
        },
        "min_electron_macro_particle_weight": min_electron_weight,
        "diagnostic_rows": state.diagnostic_rows,
        "final_grid_summary": {
            "max_low_energy_electron_density_m3": float(
                np.max(state.low_energy_electron_density_m3)
            ),
            "max_conductivity_s_per_m": float(np.max(state.conductivity_s_per_m)),
            "mean_field_fraction": state.mean_field_fraction,
            "min_field_fraction": state.min_field_fraction,
        },
        "final_weighted_particle_summary": {
            "injected_weighted_electrons": state.injected_weighted_electrons,
            "weighted_high_energy_electrons_ge_1MeV": electron_weight_sum,
            "weighted_photons_ge_1keV": state.photons.sum("weight_real_photons"),
            "weighted_positrons": state.positrons.sum("weight_real_positrons"),
        },
    }


def write_case_artifacts(output_dir: Path, cases: list[dict[str, Any]]) -> None:
    for case in cases:
        case_dir = output_dir / "cases" / str(case["case_id"])
        case_dir.mkdir(parents=True, exist_ok=True)
        path = case_dir / "native_macro_state_smoke.json"
        case["native_macro_state_smoke_path"] = workspace_path(path)
        path.write_text(json.dumps(case, indent=2) + "\n", encoding="utf-8")


def write_cases_csv(path: Path, cases: list[dict[str, Any]]) -> None:
    rows = [
        {
            "case_id": case["case_id"],
            "status": case["status"],
            "schedule_rows_streamed": case["schedule_rows_streamed"],
            "electron_macro_particles": case["active_macro_particle_counts"][
                "electron_mps"
            ],
            "photon_macro_particles": case["active_macro_particle_counts"][
                "photon_mps"
            ],
            "electron_weight_sum": case["electron_weight_sum"],
            "min_electron_macro_particle_weight": case[
                "min_electron_macro_particle_weight"
            ],
            "native_macro_state_smoke_path": case["native_macro_state_smoke_path"],
        }
        for case in cases
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def write_readme(path: Path, summary: dict[str, Any]) -> None:
    lines = [
        "# Gourbin 2024 PyWarpX Native Macro-State Smoke",
        "",
        "Generated by `scripts/gourbin_pywarpx_native_macro_state_smoke.py`.",
        "",
        "This initializes a tiny native RZ WarpX domain, installs the planned",
        "hook skeletons through native PyWarpX callback installers, and carries",
        "bounded weighted electron/photon/positron macro-particle arrays with",
        "the final contract fields. It is not a final solver run and not a",
        "paper-run promotion.",
        "",
        f"- Status: `{summary['status']}`.",
        f"- Case count: `{summary['case_count']}`.",
        f"- Ready cases: `{summary['ready_case_count']}`.",
        f"- Schedule rows streamed: `{summary['total_schedule_rows_streamed']}`.",
        f"- Hook invocations: `{summary['total_hook_invocation_count']}`.",
        f"- Max electron macro-particles per case: `{summary['max_active_electron_macro_particles']}`.",
        "",
        "## Cases",
        "",
        "| Case | Status | Electron MPs | Photon MPs | Electron weight |",
        "| --- | --- | ---: | ---: | ---: |",
    ]
    for case in summary["cases"]:
        counts = case["active_macro_particle_counts"]
        lines.append(
            f"| `{case['case_id']}` | `{case['status']}` | "
            f"`{counts['electron_mps']}` | `{counts['photon_mps']}` | "
            f"`{case['electron_weight_sum']:.6g}` |"
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--contract-json", type=Path, default=DEFAULT_CONTRACT)
    parser.add_argument("--case-id", default="all")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    contract = load_json(args.contract_json)
    selected_cases = select_cases(contract, args.case_id)
    pywarpx_environment = probe_pywarpx_environment()

    import pywarpx
    import pywarpx.callbacks as callbacks

    configure_tiny_native_rz(args.output_dir)
    states: list[MacroStateSmokeState] = []
    cursors: list[StreamingScheduleCursor] = []
    native_initialized = False
    registration: dict[str, Any] = {}
    native_callback_point_call_count = 0
    errors: list[str] = []
    try:
        states, cursors = build_states(selected_cases)
        functions = make_native_callbacks(states)
        pywarpx.warpx.init(max_step=NATIVE_DOMAIN["max_step"])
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
        case_payload(state, case, args.output_dir)
        for state, case in zip(states, selected_cases)
    ]
    write_case_artifacts(args.output_dir, case_payloads)
    ready_case_count = sum(
        1
        for case in case_payloads
        if case["status"] == "native_macro_state_smoke_ready_not_executable_final_run"
    )
    registration_ok = bool(registration) and all(
        item.get("installed") is True for item in registration.values()
    )
    hook_order_ok = all(case.get("hook_order_ok") is True for case in case_payloads)
    total_rows = sum(int(case["schedule_rows_streamed"]) for case in case_payloads)
    total_hook_invocations = sum(
        int(case["hook_invocation_count"]) for case in case_payloads
    )
    max_rows_buffered = max(
        int(case["max_rows_buffered_at_once"]) for case in case_payloads
    )
    validation_errors = errors + [
        f"{case['case_id']}: {case['status']}"
        for case in case_payloads
        if case["status"] != "native_macro_state_smoke_ready_not_executable_final_run"
    ]
    status = (
        "native_macro_state_smoke_ready_not_executable_final_runs"
        if native_initialized
        and registration_ok
        and hook_order_ok
        and ready_case_count == len(case_payloads)
        and not validation_errors
        else "native_macro_state_smoke_failed"
    )
    max_counts = {
        "electron_mps": max(
            case["active_macro_particle_counts"]["electron_mps"]
            for case in case_payloads
        ),
        "photon_mps": max(
            case["active_macro_particle_counts"]["photon_mps"]
            for case in case_payloads
        ),
        "positron_mps": max(
            case["active_macro_particle_counts"]["positron_mps"]
            for case in case_payloads
        ),
    }
    min_electron_weight = min(
        case["min_electron_macro_particle_weight"] for case in case_payloads
    )
    summary = {
        "description": "Native PyWarpX/libwarpx weighted macro-particle state smoke for Gourbin final hooks.",
        "generated_by": "scripts/gourbin_pywarpx_native_macro_state_smoke.py",
        "status": status,
        "scope": "native_macro_state_smoke_only_not_executable_final_solver_not_paper_promotion",
        "contract_path": workspace_path(args.contract_json),
        "case_count": len(case_payloads),
        "ready_case_count": ready_case_count,
        "validation_error_count": len(validation_errors),
        "validation_errors": validation_errors,
        "tiny_native_domain": NATIVE_DOMAIN,
        "native_warpx_initialized": native_initialized,
        "native_callback_registration_ok": registration_ok,
        "native_callback_point_call_count": native_callback_point_call_count,
        "registration": registration,
        "callback_point_order": CALLBACK_POINT_ORDER,
        "hook_order": HOOK_ORDER,
        "particle_field_schema": {
            "electrons": ELECTRON_FIELDS,
            "photons": PHOTON_FIELDS,
            "positrons": POSITRON_FIELDS,
        },
        "total_schedule_rows_streamed": total_rows,
        "total_hook_invocation_count": total_hook_invocations,
        "max_rows_buffered_at_once": max_rows_buffered,
        "single_real_electron_records_used": False,
        "particle_arrays_allocated": True,
        "grid_field_arrays_allocated": True,
        "macro_particle_caps": {
            "electron_mps": MAX_ELECTRON_MACRO_PARTICLES,
            "photon_mps": MAX_PHOTON_MACRO_PARTICLES,
            "positron_mps": MAX_POSITRON_MACRO_PARTICLES,
        },
        "max_active_electron_macro_particles": max_counts["electron_mps"],
        "max_active_photon_macro_particles": max_counts["photon_mps"],
        "max_active_positron_macro_particles": max_counts["positron_mps"],
        "min_electron_macro_particle_weight": min_electron_weight,
        "pywarpx_environment": pywarpx_environment,
        "cases": case_payloads,
    }
    summary_path = args.output_dir / "native_macro_state_smoke_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    write_cases_csv(args.output_dir / "native_macro_state_smoke_cases.csv", case_payloads)
    write_readme(args.output_dir / "README.md", summary)
    print(
        "Wrote PyWarpX native macro-state smoke; "
        f"status={status} cases={len(case_payloads)} ready={ready_case_count} "
        f"validation_errors={len(validation_errors)}"
    )
    if validation_errors:
        sys.exit(1)


if __name__ == "__main__":
    main()
