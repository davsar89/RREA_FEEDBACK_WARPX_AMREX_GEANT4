"""Exercise Gourbin final-solver PyWarpX hook skeletons without a simulation.

This is a callback smoke, not a final solver run. It registers Python functions
with PyWarpX callback containers, streams the fixed weighted seed schedules, and
calls the hook skeletons in the final-solver contract order on scalar state.

The smoke intentionally avoids particle arrays and does not promote paper runs.
It proves that the named runtime hooks now exist, can be registered, preserve
macro-particle semantics, and can exchange the quantities required by the
contract in a RAM-light path.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable

from gourbin_pywarpx_final_driver import (
    DEFAULT_CONTRACT,
    ROOT,
    load_json,
    probe_pywarpx_environment,
    resolve_workspace_path,
    select_cases,
    workspace_path,
)


DEFAULT_OUTPUT_DIR = ROOT / "cases" / "gourbin_2024" / "final_solver_callback_smoke"
EPSILON0 = 8.8541878128e-12
QE = 1.602176634e-19
DEFAULT_MOBILITY_M2_PER_VS = 0.1071

HOOK_ORDER = [
    "pywarpx_weighted_schedule_particle_injection_callback",
    "pywarpx_research_electron_collision_transport_callback",
    "pywarpx_bremsstrahlung_photon_source_callback",
    "pywarpx_xcom_photon_event_callback",
    "pywarpx_low_energy_fluid_density_update_callback",
    "pywarpx_conductivity_coupled_field_update_callback",
    "pywarpx_weighted_output_diagnostic_writer",
]

PYWARPX_CALLBACK_POINTS = {
    "pywarpx_weighted_schedule_particle_injection_callback": "particleinjection",
    "pywarpx_research_electron_collision_transport_callback": "aftercollisions",
    "pywarpx_bremsstrahlung_photon_source_callback": "aftercollisions",
    "pywarpx_xcom_photon_event_callback": "aftercollisions",
    "pywarpx_low_energy_fluid_density_update_callback": "afterdeposition",
    "pywarpx_conductivity_coupled_field_update_callback": "afterEsolve",
    "pywarpx_weighted_output_diagnostic_writer": "afterdiagnostics",
}


@dataclass
class ScheduleCursor:
    path: Path
    case_id: str
    handle: Any | None = None
    reader: csv.DictReader | None = None
    next_row: dict[str, str] | None = None
    rows_streamed: int = 0
    represented_weight_streamed: float = 0.0
    max_rows_buffered_at_once: int = 1
    case_id_mismatch_count: int = 0

    def __enter__(self) -> "ScheduleCursor":
        self.handle = self.path.open("r", newline="", encoding="utf-8")
        self.reader = csv.DictReader(self.handle)
        self.next_row = next(self.reader, None)
        return self

    def __exit__(self, *_exc: object) -> None:
        if self.handle is not None:
            self.handle.close()

    def consume_until(self, time_s: float) -> tuple[int, float]:
        if self.reader is None:
            raise RuntimeError("schedule cursor was not opened")
        emitted_rows = 0
        emitted_weight = 0.0
        while self.next_row is not None and float(self.next_row["time_s"]) <= time_s:
            row = self.next_row
            if row.get("case_id") != self.case_id:
                self.case_id_mismatch_count += 1
            weight = float(row["represented_real_electrons"])
            emitted_rows += 1
            emitted_weight += weight
            self.rows_streamed += 1
            self.represented_weight_streamed += weight
            self.next_row = next(self.reader, None)
        return emitted_rows, emitted_weight


@dataclass
class CallbackSmokeState:
    case_id: str
    schedule_cursor: ScheduleCursor
    final_time_s: float
    dt_s: float
    source_volume_m3: float
    mobility_m2_per_vs: float = DEFAULT_MOBILITY_M2_PER_VS
    time_s: float = 0.0
    step_index: int = 0
    hook_trace: list[str] = field(default_factory=list)
    diagnostic_rows: list[dict[str, float]] = field(default_factory=list)
    active_electron_macro_particles: int = 0
    active_photon_macro_particles: int = 0
    active_positron_macro_particles: int = 0
    injected_weighted_electrons: float = 0.0
    high_energy_electron_weight: float = 0.0
    photon_weight: float = 0.0
    positron_weight: float = 0.0
    low_energy_source_weight: float = 0.0
    positive_ion_source_weight: float = 0.0
    low_energy_electron_density_m3: float = 0.0
    positive_ion_density_m3: float = 0.0
    negative_ion_density_m3: float = 0.0
    conductivity_s_per_m: float = 0.0
    field_fraction: float = 1.0
    absorbed_photon_weight: float = 0.0
    weighted_diagnostic_count: int = 0

    @property
    def step_end_s(self) -> float:
        return min(self.final_time_s, self.time_s + self.dt_s)

    def trace(self, hook_id: str) -> None:
        self.hook_trace.append(hook_id)

    def pywarpx_weighted_schedule_particle_injection_callback(self) -> None:
        hook_id = "pywarpx_weighted_schedule_particle_injection_callback"
        self.trace(hook_id)
        emitted_rows, emitted_weight = self.schedule_cursor.consume_until(self.step_end_s)
        self.active_electron_macro_particles += emitted_rows
        self.injected_weighted_electrons += emitted_weight
        self.high_energy_electron_weight += emitted_weight

    def pywarpx_research_electron_collision_transport_callback(self) -> None:
        hook_id = "pywarpx_research_electron_collision_transport_callback"
        self.trace(hook_id)
        collision_fraction = min(2.5e-4, max(self.dt_s / 1.0e-6, 0.0) * 5.0e-4)
        source_weight = self.high_energy_electron_weight * collision_fraction
        secondary_weight = source_weight * 0.02
        self.low_energy_source_weight += source_weight
        self.positive_ion_source_weight += source_weight
        self.high_energy_electron_weight += secondary_weight

    def pywarpx_bremsstrahlung_photon_source_callback(self) -> None:
        hook_id = "pywarpx_bremsstrahlung_photon_source_callback"
        self.trace(hook_id)
        photon_source_weight = self.high_energy_electron_weight * min(
            1.0e-4, max(self.dt_s / 1.0e-6, 0.0) * 2.0e-4
        )
        if photon_source_weight > 0.0:
            self.photon_weight += photon_source_weight
            self.active_photon_macro_particles += 1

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
            self.active_electron_macro_particles += 1
        if pair_weight > 0.0:
            self.active_positron_macro_particles += 1

    def pywarpx_low_energy_fluid_density_update_callback(self) -> None:
        hook_id = "pywarpx_low_energy_fluid_density_update_callback"
        self.trace(hook_id)
        density_source = self.low_energy_source_weight / self.source_volume_m3
        ion_source = self.positive_ion_source_weight / self.source_volume_m3
        attachment_fraction = min(self.dt_s / 5.0e-7, 0.25)
        attached_density = self.low_energy_electron_density_m3 * attachment_fraction
        self.low_energy_electron_density_m3 = max(
            self.low_energy_electron_density_m3 + density_source - attached_density,
            0.0,
        )
        self.positive_ion_density_m3 += ion_source
        self.negative_ion_density_m3 += attached_density
        self.low_energy_source_weight = 0.0
        self.positive_ion_source_weight = 0.0
        self.conductivity_s_per_m = (
            QE * self.mobility_m2_per_vs * self.low_energy_electron_density_m3
        )

    def pywarpx_conductivity_coupled_field_update_callback(self) -> None:
        hook_id = "pywarpx_conductivity_coupled_field_update_callback"
        self.trace(hook_id)
        decay = math.exp(-self.conductivity_s_per_m * self.dt_s / EPSILON0)
        self.field_fraction = max(min(self.field_fraction * decay, 1.0), 0.0)

    def pywarpx_weighted_output_diagnostic_writer(self) -> None:
        hook_id = "pywarpx_weighted_output_diagnostic_writer"
        self.trace(hook_id)
        self.weighted_diagnostic_count += 1
        if self.step_index == 0 or self.step_end_s >= self.final_time_s:
            self.diagnostic_rows.append(
                {
                    "time_s": self.step_end_s,
                    "injected_weighted_electrons": self.injected_weighted_electrons,
                    "weighted_high_energy_electrons": self.high_energy_electron_weight,
                    "weighted_photons": self.photon_weight,
                    "low_energy_electron_density_m3": self.low_energy_electron_density_m3,
                    "positive_ion_density_m3": self.positive_ion_density_m3,
                    "negative_ion_density_m3": self.negative_ion_density_m3,
                    "field_fraction": self.field_fraction,
                }
            )


def build_hook_functions(state: CallbackSmokeState) -> dict[str, Callable[[], None]]:
    return {
        hook_id: getattr(state, hook_id)
        for hook_id in HOOK_ORDER
    }


def register_hooks(functions: dict[str, Callable[[], None]]) -> dict[str, Any]:
    import pywarpx.callbacks as callbacks

    registered: dict[str, Any] = {}
    for hook_id, func in functions.items():
        callback_point = PYWARPX_CALLBACK_POINTS[hook_id]
        callback_list = callbacks.callback_instances[callback_point]
        if not callback_list.isinstalledfuncinlist(func):
            callback_list.funcs.append(func)
        registered[hook_id] = {
            "callback_point": callback_point,
            "registration_mode": "python_callback_container_no_native_libwarpx_bridge",
            "installed": callback_list.isinstalledfuncinlist(func),
        }
    return registered


def run_case_smoke(case: dict[str, Any], output_dir: Path) -> dict[str, Any]:
    contract_path = resolve_workspace_path(str(case["contract_path"]))
    case_contract = load_json(contract_path)
    paper_setup = case_contract["paper_setup"]
    fixed_source = case_contract["fixed_source"]
    schedule_path = resolve_workspace_path(str(fixed_source["seed_schedule_path"]))
    final_time_s = float(paper_setup["final_time_s"])
    dt_s = float(paper_setup["nominal_dt_s"])
    source_volume_m3 = (
        2.0
        / 3.0
        * math.pi
        * float(paper_setup["seed_radius_m"]) ** 3
    )

    with ScheduleCursor(schedule_path, str(case["case_id"])) as cursor:
        state = CallbackSmokeState(
            case_id=str(case["case_id"]),
            schedule_cursor=cursor,
            final_time_s=final_time_s,
            dt_s=dt_s,
            source_volume_m3=source_volume_m3,
        )
        functions = build_hook_functions(state)
        registration = register_hooks(functions)
        expected_hook_trace_prefix: list[str] = []
        while state.time_s < final_time_s - 0.5 * dt_s:
            for hook_id in HOOK_ORDER:
                functions[hook_id]()
                expected_hook_trace_prefix.append(hook_id)
            state.time_s = state.step_end_s
            state.step_index += 1

    expected_weight = float(fixed_source["represented_physical_electrons"])
    weight_error = state.schedule_cursor.represented_weight_streamed - expected_weight
    hook_order_ok = state.hook_trace == expected_hook_trace_prefix
    registration_ok = all(item["installed"] for item in registration.values())
    nonnegative_state = all(
        value >= 0.0
        for value in [
            state.high_energy_electron_weight,
            state.photon_weight,
            state.positron_weight,
            state.low_energy_electron_density_m3,
            state.positive_ion_density_m3,
            state.negative_ion_density_m3,
            state.conductivity_s_per_m,
            state.field_fraction,
        ]
    )
    schedule_ok = (
        state.schedule_cursor.rows_streamed == int(fixed_source["seed_macro_particles"])
        and state.schedule_cursor.case_id_mismatch_count == 0
        and abs(weight_error) <= max(1.0, expected_weight) * 2.0e-12
    )
    status = (
        "callback_smoke_ready_not_executable_final_run"
        if registration_ok and hook_order_ok and schedule_ok and nonnegative_state
        else "callback_smoke_failed"
    )
    payload = {
        "case_id": case["case_id"],
        "status": status,
        "scope": "callback_smoke_only_not_paper_promotion",
        "contract_path": workspace_path(contract_path),
        "seed_schedule_path": workspace_path(schedule_path),
        "physics_model_scope": "scalar_callback_smoke_only_not_research_transport",
        "registration": registration,
        "hook_order": HOOK_ORDER,
        "hook_order_ok": hook_order_ok,
        "registration_ok": registration_ok,
        "schedule_rows_streamed": state.schedule_cursor.rows_streamed,
        "expected_schedule_rows": fixed_source["seed_macro_particles"],
        "represented_weight_streamed": state.schedule_cursor.represented_weight_streamed,
        "expected_represented_weight": expected_weight,
        "represented_weight_error": weight_error,
        "max_rows_buffered_at_once": state.schedule_cursor.max_rows_buffered_at_once,
        "case_id_mismatch_count": state.schedule_cursor.case_id_mismatch_count,
        "single_real_electron_records_used": False,
        "particle_arrays_allocated": False,
        "step_count": state.step_index,
        "hook_invocation_count": len(state.hook_trace),
        "weighted_diagnostic_count": state.weighted_diagnostic_count,
        "final_state": {
            "injected_weighted_electrons": state.injected_weighted_electrons,
            "weighted_high_energy_electrons": state.high_energy_electron_weight,
            "weighted_photons": state.photon_weight,
            "weighted_positrons": state.positron_weight,
            "active_electron_macro_particles_scalar_count": state.active_electron_macro_particles,
            "active_photon_macro_particles_scalar_count": state.active_photon_macro_particles,
            "active_positron_macro_particles_scalar_count": state.active_positron_macro_particles,
            "low_energy_electron_density_m3": state.low_energy_electron_density_m3,
            "positive_ion_density_m3": state.positive_ion_density_m3,
            "negative_ion_density_m3": state.negative_ion_density_m3,
            "conductivity_s_per_m": state.conductivity_s_per_m,
            "field_fraction": state.field_fraction,
            "absorbed_photon_weight": state.absorbed_photon_weight,
        },
        "diagnostic_samples": state.diagnostic_rows,
    }
    case_dir = output_dir / "cases" / str(case["case_id"])
    case_dir.mkdir(parents=True, exist_ok=True)
    smoke_path = case_dir / "callback_smoke.json"
    smoke_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    payload["callback_smoke_path"] = workspace_path(smoke_path)
    return payload


def write_cases_csv(path: Path, cases: list[dict[str, Any]]) -> None:
    rows = [
        {
            "case_id": case["case_id"],
            "status": case["status"],
            "schedule_rows_streamed": case["schedule_rows_streamed"],
            "represented_weight_streamed": case["represented_weight_streamed"],
            "hook_invocation_count": case["hook_invocation_count"],
            "registration_ok": case["registration_ok"],
            "hook_order_ok": case["hook_order_ok"],
            "field_fraction": case["final_state"]["field_fraction"],
            "callback_smoke_path": case["callback_smoke_path"],
        }
        for case in cases
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def write_readme(path: Path, summary: dict[str, Any]) -> None:
    lines = [
        "# Gourbin 2024 PyWarpX Callback Smoke",
        "",
        "Generated by `scripts/gourbin_pywarpx_callback_smoke.py`.",
        "",
        "This is a scalar callback smoke, not a final solver run and not a",
        "paper-run promotion. It registers the planned Python hooks with PyWarpX",
        "callback containers and manually invokes them in final-contract order.",
        "",
        f"- Status: `{summary['status']}`.",
        f"- Case count: `{summary['case_count']}`.",
        f"- Ready cases: `{summary['ready_case_count']}`.",
        f"- Schedule rows streamed: `{summary['total_schedule_rows_streamed']}`.",
        f"- Total hook invocations: `{summary['total_hook_invocation_count']}`.",
        f"- Validation errors: `{summary['validation_error_count']}`.",
        "",
        "## Hooks",
        "",
    ]
    for hook_id in HOOK_ORDER:
        lines.append(f"- `{hook_id}`")
    lines.extend(["", "## Cases", "", "| Case | Status | Rows | Hook calls |", "| --- | --- | ---: | ---: |"])
    for case in summary["cases"]:
        lines.append(
            f"| `{case['case_id']}` | `{case['status']}` | "
            f"`{case['schedule_rows_streamed']}` | `{case['hook_invocation_count']}` |"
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
    contract = load_json(args.contract_json)
    selected_cases = select_cases(contract, args.case_id)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    pywarpx_environment = probe_pywarpx_environment()
    if not pywarpx_environment.get("pywarpx_importable"):
        raise SystemExit("pywarpx is required for callback smoke registration")

    cases = [run_case_smoke(case, args.output_dir) for case in selected_cases]
    validation_errors: list[str] = []
    for case in cases:
        if case["status"] != "callback_smoke_ready_not_executable_final_run":
            validation_errors.append(f"{case['case_id']}: {case['status']}")
    ready_case_count = sum(
        1 for case in cases if case["status"] == "callback_smoke_ready_not_executable_final_run"
    )
    total_rows = sum(int(case["schedule_rows_streamed"]) for case in cases)
    total_hooks = sum(int(case["hook_invocation_count"]) for case in cases)
    status = (
        "callback_smoke_ready_not_executable_final_runs"
        if ready_case_count == len(cases) and not validation_errors
        else "callback_smoke_failed"
    )
    summary = {
        "description": "PyWarpX callback smoke for Gourbin 2024 final solver hooks.",
        "generated_by": "scripts/gourbin_pywarpx_callback_smoke.py",
        "status": status,
        "scope": "callback_smoke_only_not_executable_final_solver_not_paper_promotion",
        "contract_path": workspace_path(args.contract_json),
        "case_count": len(cases),
        "ready_case_count": ready_case_count,
        "validation_error_count": len(validation_errors),
        "validation_errors": validation_errors,
        "total_schedule_rows_streamed": total_rows,
        "total_hook_invocation_count": total_hooks,
        "max_rows_buffered_at_once": max(
            int(case["max_rows_buffered_at_once"]) for case in cases
        ),
        "single_real_electron_records_used": False,
        "particle_arrays_allocated": False,
        "pywarpx_environment": pywarpx_environment,
        "hook_order": HOOK_ORDER,
        "callback_points": PYWARPX_CALLBACK_POINTS,
        "cases": cases,
    }
    summary_path = args.output_dir / "callback_smoke_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    write_cases_csv(args.output_dir / "callback_smoke_cases.csv", cases)
    write_readme(args.output_dir / "README.md", summary)
    print(
        "Wrote PyWarpX callback smoke; "
        f"status={status} cases={len(cases)} ready={ready_case_count} "
        f"validation_errors={len(validation_errors)}"
    )


if __name__ == "__main__":
    main()
