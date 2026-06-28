"""Exercise reference-backed process kernels through native PyWarpX callbacks.

This is a RAM-light process-coupling smoke, not a final paper run. It
initializes the same tiny native RZ WarpX domain used by the other native
smokes, installs the planned Gourbin hook skeletons through native libwarpx
callback points, streams all fixed weighted seed schedules, and calls the
reference-backed process helpers already validated elsewhere:

* ESTAR stopping and bremsstrahlung energy bookkeeping,
* bounded Moller-like secondary-electron event bookkeeping,
* Seltzer-Berger-derived mean bremsstrahlung photon energy fraction,
* XCOM photon attenuation/channel bookkeeping,
* low-energy swarm mobility/attachment,
* conductivity-driven Maxwell field relaxation.

The state is aggregate per case, so no single-real-electron records and no
large particle arrays are created. Passing this smoke means the native callback
path can call the research process kernels under the fixed schedules; it does
not prove a promoted WarpX/PIC paper reproduction.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable

os.environ.setdefault("OMP_NUM_THREADS", "1")

from gourbin_integrated_transport_smoke import (  # noqa: E402
    DEFAULT_ANALYTIC_SUMMARY,
    DEFAULT_ESTAR_AIR_CSV,
    DEFAULT_ESTAR_AIR_METADATA,
    DEFAULT_LOW_ENERGY_SWARM_CSV,
    DEFAULT_LOW_ENERGY_SWARM_METADATA,
    DEFAULT_SELTZER_BERGER_JSON,
    DEFAULT_STP_NEUTRAL_DENSITY_M3,
    DEFAULT_XCOM_AIR_CSV,
    nearest_seltzer_summary,
)
from gourbin_low_energy_swarm_air import SwarmTransportTable  # noqa: E402
from gourbin_pywarpx_callback_smoke import (  # noqa: E402
    HOOK_ORDER,
    PYWARPX_CALLBACK_POINTS,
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
    NATIVE_DOMAIN,
    close_cursors,
    configure_tiny_native_rz as configure_bridge_tiny_native_rz,
    install_native_callbacks,
)
from gourbin_pywarpx_native_grid_coupling_smoke import (  # noqa: E402
    EPSILON0,
    QE,
    source_volume_m3,
)
from gourbin_research_electron_air import (  # noqa: E402
    ESTARElectronAirTable,
    bremsstrahlung_forward_mu_z_bridge,
    electron_beta_momentum,
    moller_like_secondary_event,
)
from gourbin_research_photon_air import XCOMPhotonAirTable  # noqa: E402


DEFAULT_OUTPUT_DIR = (
    ROOT / "cases" / "gourbin_2024" / "final_solver_native_research_process_smoke"
)
C_LIGHT_M_PER_S = 299_792_458.0
MAX_ELECTRON_MACRO_PARTICLES = 10_000
MAX_PHOTON_MACRO_PARTICLES = 10_000
MAX_POSITRON_MACRO_PARTICLES = 10_000


def configure_tiny_native_rz(output_dir: Path) -> None:
    import pywarpx

    configure_bridge_tiny_native_rz(output_dir)
    pywarpx.warpx.used_inputs_file = str(
        output_dir / "warpx_used_inputs_native_research_process"
    )


def write_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


@dataclass(frozen=True)
class ResearchProcessKernels:
    analytic: dict[str, Any]
    electron_table: ESTARElectronAirTable
    photon_table: XCOMPhotonAirTable
    swarm: dict[str, Any]
    mean_kappa: float
    reference_paths: dict[str, str]
    eta: float
    neutral_density_m3: float
    target_e_over_n_Td: float

    @classmethod
    def from_paths(
        cls,
        *,
        analytic_summary_json: Path,
        estar_air_csv: Path,
        estar_air_metadata_json: Path,
        xcom_air_csv: Path,
        low_energy_swarm_csv: Path,
        low_energy_swarm_metadata_json: Path,
        seltzer_berger_json: Path,
        stp_neutral_density_m3: float,
        initial_energy_MeV: float,
    ) -> "ResearchProcessKernels":
        analytic = load_json(analytic_summary_json)
        estar_metadata = load_json(estar_air_metadata_json)
        swarm_metadata = load_json(low_energy_swarm_metadata_json)
        seltzer = load_json(seltzer_berger_json)
        eta = float(analytic["eta"])
        electric_field_v_per_m = float(analytic["electric_field_v_per_m"])
        neutral_density_m3 = stp_neutral_density_m3 * eta
        target_e_over_n_Td = electric_field_v_per_m / neutral_density_m3 / 1.0e-21
        density_g_cm3 = float(estar_metadata["density_g_cm3"])
        electron_table = ESTARElectronAirTable.from_csv(
            estar_air_csv,
            density_g_cm3=density_g_cm3,
        )
        photon_table = XCOMPhotonAirTable.from_csv(
            xcom_air_csv,
            density_g_cm3=density_g_cm3,
        )
        swarm_table = SwarmTransportTable.from_csv(
            low_energy_swarm_csv,
            metadata=swarm_metadata,
            neutral_density_m3=neutral_density_m3,
            electric_field_v_per_m=electric_field_v_per_m,
            density_ratio=eta,
        )
        swarm = swarm_table.interpolate(target_e_over_n_Td)
        seltzer_sample = nearest_seltzer_summary(seltzer, initial_energy_MeV)
        return cls(
            analytic=analytic,
            electron_table=electron_table,
            photon_table=photon_table,
            swarm=swarm,
            mean_kappa=float(seltzer_sample["mean_kappa_number_weighted"]),
            reference_paths={
                "analytic_summary_json": workspace_path(analytic_summary_json),
                "estar_air_csv": workspace_path(estar_air_csv),
                "estar_air_metadata_json": workspace_path(estar_air_metadata_json),
                "xcom_air_csv": workspace_path(xcom_air_csv),
                "low_energy_swarm_csv": workspace_path(low_energy_swarm_csv),
                "low_energy_swarm_metadata_json": workspace_path(
                    low_energy_swarm_metadata_json
                ),
                "seltzer_berger_json": workspace_path(seltzer_berger_json),
            },
            eta=eta,
            neutral_density_m3=neutral_density_m3,
            target_e_over_n_Td=target_e_over_n_Td,
        )


@dataclass
class ResearchProcessState:
    case_id: str
    schedule_cursor: ScheduleCursor
    kernels: ResearchProcessKernels
    final_time_s: float
    dt_s: float
    source_volume_m3: float
    electric_field_v_per_m: float
    initial_energy_MeV: float
    time_s: float = 0.0
    step_index: int = 0
    hook_trace: list[str] = field(default_factory=list)
    diagnostic_rows: list[dict[str, float]] = field(default_factory=list)
    injected_weighted_electrons: float = 0.0
    high_energy_electron_weight: float = 0.0
    photon_weight: float = 0.0
    positron_weight: float = 0.0
    absorbed_photon_weight: float = 0.0
    low_energy_source_weight: float = 0.0
    positive_ion_source_weight: float = 0.0
    low_energy_electron_density_m3: float = 0.0
    positive_ion_density_m3: float = 0.0
    negative_ion_density_m3: float = 0.0
    conductivity_s_per_m: float = 0.0
    field_fraction: float = 1.0
    previous_field_fraction: float = 1.0
    field_update_monotonic: bool = True
    representative_electron_energy_MeV: float = 1.0
    representative_photon_energy_MeV: float = 0.18879901895548304
    representative_photon_mu_z: float = 1.0
    active_electron_macro_particles: int = 0
    active_photon_macro_particles: int = 0
    active_positron_macro_particles: int = 0
    weighted_diagnostic_count: int = 0
    process_call_counts: dict[str, int] = field(default_factory=dict)
    max_energy_bookkeeping_error_MeV: float = 0.0
    max_xcom_bookkeeping_error: float = 0.0
    max_low_energy_source_per_step: float = 0.0
    total_path_length_m: float = 0.0
    total_radiative_energy_MeV_weighted: float = 0.0
    total_attached_density_integral: float = 0.0

    def __post_init__(self) -> None:
        self.representative_electron_energy_MeV = self.initial_energy_MeV
        self.representative_photon_energy_MeV = max(
            self.initial_energy_MeV * self.kernels.mean_kappa,
            1.0e-6,
        )
        self.representative_photon_mu_z = bremsstrahlung_forward_mu_z_bridge(
            self.initial_energy_MeV,
            min(self.representative_photon_energy_MeV, self.initial_energy_MeV),
        )

    @property
    def step_end_s(self) -> float:
        return min(self.final_time_s, self.time_s + self.dt_s)

    def trace(self, hook_id: str) -> None:
        self.hook_trace.append(hook_id)

    def count_process(self, name: str) -> None:
        self.process_call_counts[name] = self.process_call_counts.get(name, 0) + 1

    def electron_path_length_m(self) -> float:
        energy = max(self.representative_electron_energy_MeV, 1.0e-6)
        beta = electron_beta_momentum(energy)["beta"]
        return beta * C_LIGHT_M_PER_S * self.dt_s

    def pywarpx_weighted_schedule_particle_injection_callback(self) -> None:
        hook_id = "pywarpx_weighted_schedule_particle_injection_callback"
        self.trace(hook_id)
        emitted_rows, emitted_weight = self.schedule_cursor.consume_until(
            self.step_end_s
        )
        self.active_electron_macro_particles += emitted_rows
        self.injected_weighted_electrons += emitted_weight
        self.high_energy_electron_weight += emitted_weight

    def pywarpx_research_electron_collision_transport_callback(self) -> None:
        hook_id = "pywarpx_research_electron_collision_transport_callback"
        self.trace(hook_id)
        if self.high_energy_electron_weight <= 0.0:
            return
        path_length_m = self.electron_path_length_m()
        self.total_path_length_m += path_length_m
        self.count_process("estar_stopping")
        final_energy = self.kernels.electron_table.energy_after_path_MeV(
            self.representative_electron_energy_MeV,
            path_length_m,
            density_ratio=self.kernels.eta,
        )
        field_gain_MeV = (
            self.electric_field_v_per_m * path_length_m * self.field_fraction / 1.0e6
        )
        self.representative_electron_energy_MeV = max(
            final_energy + field_gain_MeV,
            1.0e-3,
        )
        self.count_process("moller_secondary_bookkeeping")
        secondary = moller_like_secondary_event(
            primary_weight=1.0,
            primary_energy_MeV=max(self.representative_electron_energy_MeV, 0.01),
            selector=0.5,
        )
        self.max_energy_bookkeeping_error_MeV = max(
            self.max_energy_bookkeeping_error_MeV,
            float(secondary["energy_bookkeeping_error_MeV"]),
        )
        ionization_mfp_m = float(self.kernels.analytic["ionization_mean_free_path_m"])
        low_energy_multiplier = path_length_m / ionization_mfp_m
        source_weight = self.high_energy_electron_weight * low_energy_multiplier
        self.low_energy_source_weight += source_weight
        self.positive_ion_source_weight += source_weight
        self.max_low_energy_source_per_step = max(
            self.max_low_energy_source_per_step,
            source_weight,
        )

    def pywarpx_bremsstrahlung_photon_source_callback(self) -> None:
        hook_id = "pywarpx_bremsstrahlung_photon_source_callback"
        self.trace(hook_id)
        if self.high_energy_electron_weight <= 0.0:
            return
        path_length_m = self.electron_path_length_m()
        self.count_process("estar_bremsstrahlung_source")
        brems = self.kernels.electron_table.bremsstrahlung_source_for_step(
            electron_weight=self.high_energy_electron_weight,
            initial_energy_MeV=max(self.representative_electron_energy_MeV, 1.0e-3),
            path_length_m=path_length_m,
            density_ratio=self.kernels.eta,
            mean_photon_energy_fraction=self.kernels.mean_kappa,
        )
        photon_source_weight = float(brems["photon_weight"])
        self.max_energy_bookkeeping_error_MeV = max(
            self.max_energy_bookkeeping_error_MeV,
            float(brems["energy_bookkeeping_error_MeV"]),
        )
        self.total_radiative_energy_MeV_weighted += float(
            brems["radiative_energy_MeV_weighted"]
        )
        if photon_source_weight <= 0.0:
            return
        old_weight = self.photon_weight
        old_energy = self.representative_photon_energy_MeV
        new_energy = float(brems["mean_photon_energy_MeV"])
        self.photon_weight += photon_source_weight
        self.representative_photon_energy_MeV = (
            old_weight * old_energy + photon_source_weight * new_energy
        ) / self.photon_weight
        self.representative_photon_mu_z = bremsstrahlung_forward_mu_z_bridge(
            max(self.representative_electron_energy_MeV, self.representative_photon_energy_MeV),
            min(
                self.representative_photon_energy_MeV,
                max(self.representative_electron_energy_MeV, self.representative_photon_energy_MeV),
            ),
        )
        self.active_photon_macro_particles += 1

    def pywarpx_xcom_photon_event_callback(self) -> None:
        hook_id = "pywarpx_xcom_photon_event_callback"
        self.trace(hook_id)
        if self.photon_weight <= 0.0:
            return
        path_length_m = self.electron_path_length_m()
        energy = max(self.representative_photon_energy_MeV, 1.0e-6)
        self.count_process("xcom_photon_attenuation")
        transport = self.kernels.photon_table.attenuate_weight(
            initial_weight=self.photon_weight,
            path_length_m=path_length_m,
            energy_MeV=energy,
            density_ratio=self.kernels.eta,
        )
        self.photon_weight = float(transport["survived_weight"])
        self.absorbed_photon_weight += float(transport["absorbed_weight"])
        self.max_xcom_bookkeeping_error = max(
            self.max_xcom_bookkeeping_error,
            float(transport["bookkeeping_error"]),
        )
        channels = transport["absorbed_by_channel"]
        compton_weight = float(channels.get("incoherent_compton", 0.0))
        pair_weight = float(channels.get("pair_total", 0.0))
        if compton_weight > 0.0:
            self.high_energy_electron_weight += compton_weight
        if pair_weight > 0.0 and energy >= 2.0 * 0.510_998_950_00:
            self.positron_weight += pair_weight
            self.high_energy_electron_weight += pair_weight
            self.active_positron_macro_particles += 1

    def pywarpx_low_energy_fluid_density_update_callback(self) -> None:
        hook_id = "pywarpx_low_energy_fluid_density_update_callback"
        self.trace(hook_id)
        self.count_process("swarm_low_energy_attachment_mobility")
        density_source = self.low_energy_source_weight / self.source_volume_m3
        ion_source = self.positive_ion_source_weight / self.source_volume_m3
        attachment_frequency = float(self.kernels.swarm["attachment_frequency_s"])
        attachment_fraction = 1.0 - math.exp(-attachment_frequency * self.dt_s)
        attached_density = self.low_energy_electron_density_m3 * attachment_fraction
        self.low_energy_electron_density_m3 = max(
            self.low_energy_electron_density_m3 + density_source - attached_density,
            0.0,
        )
        self.positive_ion_density_m3 += ion_source
        self.negative_ion_density_m3 += attached_density
        self.total_attached_density_integral += attached_density * self.source_volume_m3
        self.low_energy_source_weight = 0.0
        self.positive_ion_source_weight = 0.0
        mobility = float(self.kernels.swarm["mobility_m2_per_vs"])
        self.conductivity_s_per_m = QE * mobility * self.low_energy_electron_density_m3

    def pywarpx_conductivity_coupled_field_update_callback(self) -> None:
        hook_id = "pywarpx_conductivity_coupled_field_update_callback"
        self.trace(hook_id)
        self.count_process("conductivity_maxwell_relaxation")
        decay = math.exp(-self.conductivity_s_per_m * self.dt_s / EPSILON0)
        self.field_fraction = max(min(self.field_fraction * decay, 1.0), 0.0)
        self.field_update_monotonic = (
            self.field_update_monotonic
            and self.field_fraction <= self.previous_field_fraction + 1.0e-15
        )
        self.previous_field_fraction = self.field_fraction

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
                    "weighted_positrons": self.positron_weight,
                    "macro_high_energy_electrons": float(
                        self.active_electron_macro_particles
                    ),
                    "macro_photons": float(self.active_photon_macro_particles),
                    "macro_positrons": float(self.active_positron_macro_particles),
                    "low_energy_electron_density_m3": self.low_energy_electron_density_m3,
                    "positive_ion_density_m3": self.positive_ion_density_m3,
                    "negative_ion_density_m3": self.negative_ion_density_m3,
                    "conductivity_s_per_m": self.conductivity_s_per_m,
                    "field_fraction": self.field_fraction,
                    "representative_electron_energy_MeV": self.representative_electron_energy_MeV,
                    "representative_photon_energy_MeV": self.representative_photon_energy_MeV,
                }
            )


def build_states(
    cases: list[dict[str, Any]],
    kernels: ResearchProcessKernels,
) -> tuple[list[ResearchProcessState], list[ScheduleCursor]]:
    states: list[ResearchProcessState] = []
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
            ResearchProcessState(
                case_id=str(case["case_id"]),
                schedule_cursor=cursor,
                kernels=kernels,
                final_time_s=float(paper_setup["final_time_s"]),
                dt_s=float(paper_setup["nominal_dt_s"]),
                source_volume_m3=source_volume_m3(case_contract),
                electric_field_v_per_m=float(paper_setup["electric_field_v_per_m"]),
                initial_energy_MeV=float(paper_setup["seed_energy_eV"]) / 1.0e6,
            )
        )
    return states, cursors


def make_native_callbacks(
    states: list[ResearchProcessState],
) -> dict[str, Callable[[], None]]:
    functions: dict[str, Callable[[], None]] = {}
    for hook_id in HOOK_ORDER:

        def callback(hook_id: str = hook_id) -> None:
            for state in states:
                getattr(state, hook_id)()

        functions[hook_id] = callback
    return functions


def execute_native_callback_points(states: list[ResearchProcessState]) -> int:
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


def case_payload(
    state: ResearchProcessState,
    case: dict[str, Any],
    output_dir: Path,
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
    caps_ok = (
        state.active_electron_macro_particles <= MAX_ELECTRON_MACRO_PARTICLES
        and state.active_photon_macro_particles <= MAX_PHOTON_MACRO_PARTICLES
        and state.active_positron_macro_particles <= MAX_POSITRON_MACRO_PARTICLES
    )
    required_processes = {
        "estar_stopping",
        "moller_secondary_bookkeeping",
        "estar_bremsstrahlung_source",
        "xcom_photon_attenuation",
        "swarm_low_energy_attachment_mobility",
        "conductivity_maxwell_relaxation",
    }
    process_ready = required_processes.issubset(
        {
            key
            for key, value in state.process_call_counts.items()
            if int(value) > 0
        }
    )
    xcom_tol = max(1.0, state.photon_weight + state.absorbed_photon_weight) * 1.0e-9
    nonnegative_state = all(
        value >= -1.0e-30
        for value in [
            state.injected_weighted_electrons,
            state.high_energy_electron_weight,
            state.photon_weight,
            state.positron_weight,
            state.absorbed_photon_weight,
            state.low_energy_electron_density_m3,
            state.positive_ion_density_m3,
            state.negative_ion_density_m3,
            state.conductivity_s_per_m,
            state.field_fraction,
        ]
    )
    status = (
        "native_research_process_smoke_ready_not_executable_final_run"
        if hook_order_ok
        and schedule_ok
        and caps_ok
        and process_ready
        and nonnegative_state
        and state.low_energy_electron_density_m3 > 0.0
        and state.conductivity_s_per_m > 0.0
        and state.field_fraction < 1.0
        and state.field_update_monotonic
        and state.max_xcom_bookkeeping_error <= xcom_tol
        else "native_research_process_smoke_failed"
    )
    payload = {
        "case_id": state.case_id,
        "status": status,
        "scope": "native_research_process_smoke_only_not_executable_final_solver_not_paper_promotion",
        "contract_path": case["contract_path"],
        "seed_schedule_path": workspace_path(state.schedule_cursor.path),
        "hook_order_ok": hook_order_ok,
        "schedule_rows_streamed": state.schedule_cursor.rows_streamed,
        "expected_schedule_rows": expected_rows,
        "represented_weight_streamed": state.schedule_cursor.represented_weight_streamed,
        "expected_represented_weight": expected_weight,
        "represented_weight_error": weight_error,
        "case_id_mismatch_count": state.schedule_cursor.case_id_mismatch_count,
        "max_rows_buffered_at_once": state.schedule_cursor.max_rows_buffered_at_once,
        "step_count": state.step_index,
        "hook_invocation_count": len(state.hook_trace),
        "weighted_diagnostic_count": state.weighted_diagnostic_count,
        "single_real_electron_records_used": False,
        "particle_arrays_allocated": False,
        "aggregate_case_state_only": True,
        "process_call_counts": state.process_call_counts,
        "process_ready": process_ready,
        "macro_particle_caps": {
            "electron_mps": MAX_ELECTRON_MACRO_PARTICLES,
            "photon_mps": MAX_PHOTON_MACRO_PARTICLES,
            "positron_mps": MAX_POSITRON_MACRO_PARTICLES,
        },
        "active_macro_particle_counts": {
            "electron_mps": state.active_electron_macro_particles,
            "photon_mps": state.active_photon_macro_particles,
            "positron_mps": state.active_positron_macro_particles,
        },
        "caps_ok": caps_ok,
        "density_fields_nonnegative": nonnegative_state,
        "field_update_monotonic": state.field_update_monotonic,
        "max_energy_bookkeeping_error_MeV": state.max_energy_bookkeeping_error_MeV,
        "max_xcom_bookkeeping_error": state.max_xcom_bookkeeping_error,
        "final_state": {
            "injected_weighted_electrons": state.injected_weighted_electrons,
            "weighted_high_energy_electrons_ge_1MeV": state.high_energy_electron_weight,
            "weighted_photons_ge_1keV": state.photon_weight,
            "weighted_positrons": state.positron_weight,
            "absorbed_photon_weight": state.absorbed_photon_weight,
            "low_energy_electron_density_m3": state.low_energy_electron_density_m3,
            "positive_ion_density_m3": state.positive_ion_density_m3,
            "negative_ion_density_m3": state.negative_ion_density_m3,
            "conductivity_s_per_m": state.conductivity_s_per_m,
            "field_fraction": state.field_fraction,
            "representative_electron_energy_MeV": state.representative_electron_energy_MeV,
            "representative_photon_energy_MeV": state.representative_photon_energy_MeV,
            "representative_photon_mu_z": state.representative_photon_mu_z,
            "total_path_length_m": state.total_path_length_m,
            "total_radiative_energy_MeV_weighted": state.total_radiative_energy_MeV_weighted,
            "total_attached_density_integral": state.total_attached_density_integral,
        },
        "diagnostic_rows": state.diagnostic_rows,
    }
    case_dir = output_dir / "cases" / state.case_id
    case_dir.mkdir(parents=True, exist_ok=True)
    path = case_dir / "native_research_process_smoke.json"
    write_json(path, payload)
    payload["native_research_process_smoke_path"] = workspace_path(path)
    write_json(path, payload)
    return payload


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
            "weighted_high_energy_electrons_ge_1MeV": case["final_state"][
                "weighted_high_energy_electrons_ge_1MeV"
            ],
            "weighted_photons_ge_1keV": case["final_state"][
                "weighted_photons_ge_1keV"
            ],
            "low_energy_electron_density_m3": case["final_state"][
                "low_energy_electron_density_m3"
            ],
            "field_fraction": case["final_state"]["field_fraction"],
            "native_research_process_smoke_path": case[
                "native_research_process_smoke_path"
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
        "# Gourbin 2024 PyWarpX Native Research-Process Smoke",
        "",
        "Generated by `scripts/gourbin_pywarpx_native_research_process_smoke.py`.",
        "",
        "This initializes a tiny native RZ WarpX domain, installs the planned",
        "hook skeletons through native PyWarpX callback installers, streams all",
        "fixed weighted seed schedules, and calls the reference-backed ESTAR,",
        "Seltzer-Berger, XCOM, low-energy swarm, and Maxwell-relaxation process",
        "helpers from the native callback path. It uses aggregate case state,",
        "not large particle arrays, and is not a final paper-run promotion.",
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
        "| Case | Status | Electron MPs | Photon MPs | Field fraction |",
        "| --- | --- | ---: | ---: | ---: |",
    ]
    for case in summary["cases"]:
        counts = case["active_macro_particle_counts"]
        lines.append(
            f"| `{case['case_id']}` | `{case['status']}` | "
            f"`{counts['electron_mps']}` | `{counts['photon_mps']}` | "
            f"`{case['final_state']['field_fraction']:.6g}` |"
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--contract-json", type=Path, default=DEFAULT_CONTRACT)
    parser.add_argument("--case-id", default="all")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument(
        "--analytic-summary-json",
        type=Path,
        default=DEFAULT_ANALYTIC_SUMMARY,
    )
    parser.add_argument("--estar-air-csv", type=Path, default=DEFAULT_ESTAR_AIR_CSV)
    parser.add_argument(
        "--estar-air-metadata-json",
        type=Path,
        default=DEFAULT_ESTAR_AIR_METADATA,
    )
    parser.add_argument("--xcom-air-csv", type=Path, default=DEFAULT_XCOM_AIR_CSV)
    parser.add_argument(
        "--low-energy-swarm-csv",
        type=Path,
        default=DEFAULT_LOW_ENERGY_SWARM_CSV,
    )
    parser.add_argument(
        "--low-energy-swarm-metadata-json",
        type=Path,
        default=DEFAULT_LOW_ENERGY_SWARM_METADATA,
    )
    parser.add_argument(
        "--seltzer-berger-json",
        type=Path,
        default=DEFAULT_SELTZER_BERGER_JSON,
    )
    parser.add_argument(
        "--stp-neutral-density-m3",
        type=float,
        default=DEFAULT_STP_NEUTRAL_DENSITY_M3,
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    contract = load_json(args.contract_json)
    selected_cases = select_cases(contract, args.case_id)
    first_contract = load_json(
        resolve_workspace_path(str(selected_cases[0]["contract_path"]))
    )
    initial_energy_MeV = float(first_contract["paper_setup"]["seed_energy_eV"]) / 1.0e6
    kernels = ResearchProcessKernels.from_paths(
        analytic_summary_json=args.analytic_summary_json,
        estar_air_csv=args.estar_air_csv,
        estar_air_metadata_json=args.estar_air_metadata_json,
        xcom_air_csv=args.xcom_air_csv,
        low_energy_swarm_csv=args.low_energy_swarm_csv,
        low_energy_swarm_metadata_json=args.low_energy_swarm_metadata_json,
        seltzer_berger_json=args.seltzer_berger_json,
        stp_neutral_density_m3=args.stp_neutral_density_m3,
        initial_energy_MeV=initial_energy_MeV,
    )
    pywarpx_environment = probe_pywarpx_environment()

    import pywarpx
    import pywarpx.callbacks as callbacks

    configure_tiny_native_rz(args.output_dir)
    states: list[ResearchProcessState] = []
    cursors: list[ScheduleCursor] = []
    native_initialized = False
    registration: dict[str, Any] = {}
    native_callback_point_call_count = 0
    errors: list[str] = []
    try:
        states, cursors = build_states(selected_cases, kernels)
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
    ready_case_count = sum(
        1
        for case in case_payloads
        if case["status"]
        == "native_research_process_smoke_ready_not_executable_final_run"
    )
    registration_ok = bool(registration) and all(
        item.get("installed") is True for item in registration.values()
    )
    validation_errors = errors + [
        f"{case['case_id']}: {case['status']}"
        for case in case_payloads
        if case["status"]
        != "native_research_process_smoke_ready_not_executable_final_run"
    ]
    total_rows = sum(int(case["schedule_rows_streamed"]) for case in case_payloads)
    total_hook_invocations = sum(
        int(case["hook_invocation_count"]) for case in case_payloads
    )
    max_rows_buffered = max(
        [int(case["max_rows_buffered_at_once"]) for case in case_payloads] or [0]
    )
    max_counts = {
        "electron_mps": max(
            [case["active_macro_particle_counts"]["electron_mps"] for case in case_payloads]
            or [0]
        ),
        "photon_mps": max(
            [case["active_macro_particle_counts"]["photon_mps"] for case in case_payloads]
            or [0]
        ),
        "positron_mps": max(
            [case["active_macro_particle_counts"]["positron_mps"] for case in case_payloads]
            or [0]
        ),
    }
    status = (
        "native_research_process_smoke_ready_not_executable_final_runs"
        if native_initialized
        and registration_ok
        and ready_case_count == len(case_payloads)
        and total_rows == len(case_payloads) * 10_000
        and max_rows_buffered <= 1
        and not validation_errors
        else "native_research_process_smoke_failed"
    )
    summary = {
        "description": "Native PyWarpX/libwarpx reference-process coupling smoke for Gourbin final hooks.",
        "generated_by": "scripts/gourbin_pywarpx_native_research_process_smoke.py",
        "status": status,
        "scope": "native_research_process_smoke_only_not_executable_final_solver_not_paper_promotion",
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
        "reference_process_models": [
            "ESTAR electron stopping",
            "bounded Moller-like secondary bookkeeping",
            "Seltzer-Berger/OpenMC BREMX mean photon-energy fraction",
            "ESTAR-normalized bremsstrahlung source",
            "XCOM photon attenuation/channel bookkeeping",
            "low-energy swarm mobility/attachment",
            "conductivity Maxwell relaxation",
        ],
        "reference_paths": kernels.reference_paths,
        "process_inputs": {
            "eta": kernels.eta,
            "neutral_density_m3": kernels.neutral_density_m3,
            "target_e_over_n_Td": kernels.target_e_over_n_Td,
            "swarm_mobility_m2_per_vs": kernels.swarm.get("mobility_m2_per_vs"),
            "swarm_attachment_frequency_s": kernels.swarm.get(
                "attachment_frequency_s"
            ),
            "seltzer_mean_kappa_number_weighted": kernels.mean_kappa,
        },
        "total_schedule_rows_streamed": total_rows,
        "total_hook_invocation_count": total_hook_invocations,
        "max_rows_buffered_at_once": max_rows_buffered,
        "single_real_electron_records_used": False,
        "particle_arrays_allocated": False,
        "aggregate_case_state_only": True,
        "macro_particle_caps": {
            "electron_mps": MAX_ELECTRON_MACRO_PARTICLES,
            "photon_mps": MAX_PHOTON_MACRO_PARTICLES,
            "positron_mps": MAX_POSITRON_MACRO_PARTICLES,
        },
        "max_active_electron_macro_particles": max_counts["electron_mps"],
        "max_active_photon_macro_particles": max_counts["photon_mps"],
        "max_active_positron_macro_particles": max_counts["positron_mps"],
        "pywarpx_environment": pywarpx_environment,
        "cases": case_payloads,
    }
    summary_path = args.output_dir / "native_research_process_smoke_summary.json"
    write_json(summary_path, summary)
    write_cases_csv(
        args.output_dir / "native_research_process_smoke_cases.csv",
        case_payloads,
    )
    write_readme(args.output_dir / "README.md", summary)
    print(
        "Wrote PyWarpX native research-process smoke; "
        f"status={status} cases={len(case_payloads)} ready={ready_case_count} "
        f"rows={total_rows}"
    )


if __name__ == "__main__":
    main()
