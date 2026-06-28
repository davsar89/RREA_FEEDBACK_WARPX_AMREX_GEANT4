"""Exercise native libwarpx callback registration for Gourbin hook skeletons.

This is a native bridge smoke, not a final paper run. It initializes a tiny
4x4 RZ WarpX domain, registers the planned Gourbin hook skeletons through the
native PyWarpX callback installers, executes the native callback points in
final-contract order, and streams all fixed weighted seed schedules into scalar
state.

The smoke deliberately uses a tiny vacuum domain and scalar hook state. It does
not allocate Gourbin particle arrays, does not run the 3 km paper geometry, and
does not promote any output as a validated paper result.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import sys
from pathlib import Path
from typing import Any, Callable

os.environ.setdefault("OMP_NUM_THREADS", "1")

from gourbin_pywarpx_callback_smoke import (  # noqa: E402
    CallbackSmokeState,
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


DEFAULT_OUTPUT_DIR = ROOT / "cases" / "gourbin_2024" / "final_solver_native_bridge_smoke"
CALLBACK_POINT_ORDER = [
    "particleinjection",
    "aftercollisions",
    "afterdeposition",
    "afterEsolve",
    "afterdiagnostics",
]
NATIVE_DOMAIN = {
    "geometry": "RZ",
    "n_cell": [4, 4],
    "prob_lo": [0.0, 0.0],
    "prob_hi": [1.0, 1.0],
    "max_grid_size": 4,
    "max_level": 0,
    "const_dt_s": 1.0e-12,
    "max_step": 0,
}


def source_volume_m3(case_contract: dict[str, Any]) -> float:
    import math

    radius = float(case_contract["paper_setup"]["seed_radius_m"])
    return 2.0 / 3.0 * math.pi * radius**3


def build_states(cases: list[dict[str, Any]]) -> tuple[list[CallbackSmokeState], list[ScheduleCursor]]:
    states: list[CallbackSmokeState] = []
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
            CallbackSmokeState(
                case_id=str(case["case_id"]),
                schedule_cursor=cursor,
                final_time_s=float(paper_setup["final_time_s"]),
                dt_s=float(paper_setup["nominal_dt_s"]),
                source_volume_m3=source_volume_m3(case_contract),
            )
        )
    return states, cursors


def close_cursors(cursors: list[ScheduleCursor]) -> None:
    for cursor in cursors:
        cursor.__exit__(None, None, None)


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
    pywarpx.warpx.used_inputs_file = str(output_dir / "warpx_used_inputs_native_bridge")


def make_native_callbacks(
    states: list[CallbackSmokeState],
) -> dict[str, Callable[[], None]]:
    functions: dict[str, Callable[[], None]] = {}
    for hook_id in HOOK_ORDER:
        def callback(hook_id: str = hook_id) -> None:
            for state in states:
                getattr(state, hook_id)()

        functions[hook_id] = callback
    return functions


def install_native_callbacks(functions: dict[str, Callable[[], None]]) -> dict[str, Any]:
    import pywarpx.callbacks as callbacks

    installers = {
        "particleinjection": callbacks.installparticleinjection,
        "aftercollisions": callbacks.installaftercollisions,
        "afterdeposition": callbacks.installafterdeposition,
        "afterEsolve": callbacks.installafterEsolve,
        "afterdiagnostics": callbacks.installafterdiagnostics,
    }
    registration: dict[str, Any] = {}
    for hook_id, func in functions.items():
        callback_point = PYWARPX_CALLBACK_POINTS[hook_id]
        installers[callback_point](func)
        registration[hook_id] = {
            "callback_point": callback_point,
            "registration_mode": "native_libwarpx_add_python_callback",
            "installed": bool(callbacks.isinstalled(callback_point, func)),
        }
    return registration


def execute_native_callback_points(states: list[CallbackSmokeState]) -> int:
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


def case_payload(state: CallbackSmokeState, case: dict[str, Any]) -> dict[str, Any]:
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
    nonnegative_state = all(
        value >= 0.0
        for value in [
            state.injected_weighted_electrons,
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
    status = (
        "native_bridge_smoke_ready_not_executable_final_run"
        if hook_order_ok and schedule_ok and nonnegative_state
        else "native_bridge_smoke_failed"
    )
    return {
        "case_id": state.case_id,
        "status": status,
        "scope": "native_bridge_smoke_only_not_paper_promotion",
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
        "particle_arrays_allocated": False,
        "single_real_electron_records_used": False,
        "final_state": {
            "injected_weighted_electrons": state.injected_weighted_electrons,
            "weighted_high_energy_electrons": state.high_energy_electron_weight,
            "weighted_photons": state.photon_weight,
            "weighted_positrons": state.positron_weight,
            "low_energy_electron_density_m3": state.low_energy_electron_density_m3,
            "positive_ion_density_m3": state.positive_ion_density_m3,
            "negative_ion_density_m3": state.negative_ion_density_m3,
            "conductivity_s_per_m": state.conductivity_s_per_m,
            "field_fraction": state.field_fraction,
        },
    }


def write_case_artifacts(output_dir: Path, cases: list[dict[str, Any]]) -> None:
    for case in cases:
        case_dir = output_dir / "cases" / str(case["case_id"])
        case_dir.mkdir(parents=True, exist_ok=True)
        path = case_dir / "native_bridge_smoke.json"
        case["native_bridge_smoke_path"] = workspace_path(path)
        path.write_text(json.dumps(case, indent=2) + "\n", encoding="utf-8")


def write_cases_csv(path: Path, cases: list[dict[str, Any]]) -> None:
    rows = [
        {
            "case_id": case["case_id"],
            "status": case["status"],
            "schedule_rows_streamed": case["schedule_rows_streamed"],
            "represented_weight_streamed": case["represented_weight_streamed"],
            "hook_invocation_count": case["hook_invocation_count"],
            "hook_order_ok": case["hook_order_ok"],
            "field_fraction": case["final_state"]["field_fraction"],
            "native_bridge_smoke_path": case["native_bridge_smoke_path"],
        }
        for case in cases
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def write_readme(path: Path, summary: dict[str, Any]) -> None:
    lines = [
        "# Gourbin 2024 PyWarpX Native Bridge Smoke",
        "",
        "Generated by `scripts/gourbin_pywarpx_native_bridge_smoke.py`.",
        "",
        "This initializes a tiny native RZ WarpX domain and registers the",
        "planned hook skeletons through the native PyWarpX callback installers.",
        "It is not a final solver run and not a paper-run promotion.",
        "",
        f"- Status: `{summary['status']}`.",
        f"- Case count: `{summary['case_count']}`.",
        f"- Ready cases: `{summary['ready_case_count']}`.",
        f"- Native callback point calls: `{summary['native_callback_point_call_count']}`.",
        f"- Hook invocations: `{summary['total_hook_invocation_count']}`.",
        f"- Schedule rows streamed: `{summary['total_schedule_rows_streamed']}`.",
        f"- Tiny native cells: `{summary['tiny_native_domain']['n_cell']}`.",
        "",
        "## Cases",
        "",
        "| Case | Status | Rows | Hook calls |",
        "| --- | --- | ---: | ---: |",
    ]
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
    args.output_dir.mkdir(parents=True, exist_ok=True)
    contract = load_json(args.contract_json)
    selected_cases = select_cases(contract, args.case_id)
    pywarpx_environment = probe_pywarpx_environment()

    import pywarpx
    import pywarpx.callbacks as callbacks

    configure_tiny_native_rz(args.output_dir)
    states: list[CallbackSmokeState] = []
    cursors: list[ScheduleCursor] = []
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
        case_payload(state, case) for state, case in zip(states, selected_cases)
    ]
    write_case_artifacts(args.output_dir, case_payloads)
    ready_case_count = sum(
        1
        for case in case_payloads
        if case["status"] == "native_bridge_smoke_ready_not_executable_final_run"
    )
    registration_ok = bool(registration) and all(
        item.get("installed") is True for item in registration.values()
    )
    hook_order_ok = all(case.get("hook_order_ok") is True for case in case_payloads)
    total_rows = sum(int(case["schedule_rows_streamed"]) for case in case_payloads)
    total_hook_invocations = sum(
        int(case["hook_invocation_count"]) for case in case_payloads
    )
    validation_errors = errors + [
        f"{case['case_id']}: {case['status']}"
        for case in case_payloads
        if case["status"] != "native_bridge_smoke_ready_not_executable_final_run"
    ]
    status = (
        "native_bridge_smoke_ready_not_executable_final_runs"
        if native_initialized
        and registration_ok
        and hook_order_ok
        and ready_case_count == len(case_payloads)
        and not validation_errors
        else "native_bridge_smoke_failed"
    )
    summary = {
        "description": "Native PyWarpX/libwarpx bridge smoke for Gourbin final hooks.",
        "generated_by": "scripts/gourbin_pywarpx_native_bridge_smoke.py",
        "status": status,
        "scope": "native_bridge_smoke_only_not_executable_final_solver_not_paper_promotion",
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
        "total_schedule_rows_streamed": total_rows,
        "total_hook_invocation_count": total_hook_invocations,
        "max_rows_buffered_at_once": max(
            int(case["max_rows_buffered_at_once"]) for case in case_payloads
        ),
        "single_real_electron_records_used": False,
        "particle_arrays_allocated": False,
        "pywarpx_environment": pywarpx_environment,
        "cases": case_payloads,
    }
    summary_path = args.output_dir / "native_bridge_smoke_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    write_cases_csv(args.output_dir / "native_bridge_smoke_cases.csv", case_payloads)
    write_readme(args.output_dir / "README.md", summary)
    print(
        "Wrote PyWarpX native bridge smoke; "
        f"status={status} cases={len(case_payloads)} ready={ready_case_count} "
        f"validation_errors={len(validation_errors)}"
    )
    if validation_errors:
        sys.exit(1)


if __name__ == "__main__":
    main()
