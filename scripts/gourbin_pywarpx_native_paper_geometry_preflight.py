"""Initialize a RAM-light native WarpX RZ paper-geometry preflight.

This is a geometry/runtime preflight, not a final paper run. It uses the real
Gourbin paper extents, 1200 m radius by 3000 m height, but a deliberately
coarse 50 m RZ grid and ``max_step = 0``. It then registers the planned final
hook skeletons through native PyWarpX/libwarpx callback points and streams the
fixed weighted seed schedules through scalar state.

Passing this script proves that the native callback path can be initialized on
the paper domain extents while preserving the fixed macro-particle schedules.
It does not perform full particle/field coupling, does not use the final
5 m-ish production grid, and does not promote any result as a validated paper
scan.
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
from gourbin_pywarpx_native_bridge_smoke import (  # noqa: E402
    CALLBACK_POINT_ORDER,
    close_cursors,
    install_native_callbacks,
    source_volume_m3,
)


DEFAULT_OUTPUT_DIR = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_native_paper_geometry_preflight"
)
DEFAULT_TEMPLATE_MANIFEST = (
    ROOT / "cases" / "gourbin_2024" / "warpx_rz_templates" / "warpx_rz_template_manifest.json"
)
PAPER_GEOMETRY = {
    "geometry": "RZ",
    "domain_radius_m": 1200.0,
    "domain_height_m": 3000.0,
    "acceleration_z_min_m": 0.0,
    "acceleration_z_max_m": 400.0,
    "electric_field_v_per_m": 400_000.0,
    "eta": 0.25,
}
PREFLIGHT_DOMAIN = {
    "geometry": "RZ",
    "n_cell": [24, 64],
    "cell_size_m": [50.0, 46.875],
    "prob_lo": [0.0, 0.0],
    "prob_hi": [PAPER_GEOMETRY["domain_radius_m"], PAPER_GEOMETRY["domain_height_m"]],
    "max_grid_size": 32,
    "max_level": 0,
    "const_dt_s": 2.5e-9,
    "max_step": 0,
    "grid_scope": "coarse_preflight_grid_not_final_resolution",
}


def paper_cell_counts(domain: dict[str, Any]) -> dict[str, int]:
    nr = int(domain["n_cell"][0])
    nz = int(domain["n_cell"][1])
    dz = float(domain["cell_size_m"][1])
    z_min = float(PAPER_GEOMETRY["acceleration_z_min_m"])
    z_max = float(PAPER_GEOMETRY["acceleration_z_max_m"])
    acceleration_z_cells = 0
    zero_field_z_cells = 0
    for iz in range(nz):
        z_center = (iz + 0.5) * dz
        if z_min <= z_center <= z_max:
            acceleration_z_cells += 1
        elif z_center > z_max:
            zero_field_z_cells += 1
    return {
        "radial_cells": nr,
        "axial_cells": nz,
        "total_rz_cells": nr * nz,
        "acceleration_z_cells": acceleration_z_cells,
        "acceleration_region_rz_cells": acceleration_z_cells * nr,
        "zero_initial_field_z_cells": zero_field_z_cells,
        "zero_initial_field_rz_cells": zero_field_z_cells * nr,
    }


def estimated_field_bytes(domain: dict[str, Any]) -> int:
    cells = paper_cell_counts(domain)["total_rz_cells"]
    # Six EM components plus charge/current-like scalar scratch arrays.
    return cells * 10 * 8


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
        output_dir / "warpx_used_inputs_native_paper_geometry_preflight"
    )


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


def make_native_callbacks(states: list[CallbackSmokeState]) -> dict[str, Callable[[], None]]:
    functions: dict[str, Callable[[], None]] = {}
    for hook_id in HOOK_ORDER:

        def callback(hook_id: str = hook_id) -> None:
            for state in states:
                getattr(state, hook_id)()

        functions[hook_id] = callback
    return functions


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


def template_geometry_ok(template_manifest: Path, selected_cases: list[dict[str, Any]]) -> dict[str, Any]:
    payload = load_json(template_manifest)
    cases_by_id = {str(item.get("case_id")): item for item in payload.get("cases", [])}
    errors: list[str] = []
    for case in selected_cases:
        case_id = str(case["case_id"])
        item = cases_by_id.get(case_id)
        if not item:
            errors.append(f"{case_id}: template manifest entry missing")
            continue
        checks = {
            "geometry_dims": item.get("geometry_dims") == PAPER_GEOMETRY["geometry"],
            "domain_radius_m": float(item.get("domain_radius_m", -1.0))
            == PAPER_GEOMETRY["domain_radius_m"],
            "domain_height_m": float(item.get("domain_height_m", -1.0))
            == PAPER_GEOMETRY["domain_height_m"],
            "acceleration_z_max_m": float(item.get("acceleration_z_max_m", -1.0))
            == PAPER_GEOMETRY["acceleration_z_max_m"],
            "electric_field_v_per_m": float(item.get("electric_field_v_per_m", -1.0))
            == PAPER_GEOMETRY["electric_field_v_per_m"],
        }
        errors.extend(f"{case_id}: template {key} mismatch" for key, ok in checks.items() if not ok)
    return {
        "template_manifest_path": workspace_path(template_manifest),
        "template_case_count": len(cases_by_id),
        "selected_case_count": len(selected_cases),
        "paper_geometry_matches_templates": not errors,
        "errors": errors,
    }


def case_payload(state: CallbackSmokeState, case: dict[str, Any]) -> dict[str, Any]:
    case_contract = load_json(resolve_workspace_path(str(case["contract_path"])))
    expected_weight = float(case_contract["fixed_source"]["represented_physical_electrons"])
    expected_rows = int(case_contract["fixed_source"]["seed_macro_particles"])
    expected_trace: list[str] = []
    for _ in range(state.step_index):
        expected_trace.extend(HOOK_ORDER)
    weight_error = state.schedule_cursor.represented_weight_streamed - expected_weight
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
        "native_paper_geometry_preflight_ready_not_final_run"
        if hook_order_ok and schedule_ok and seed_schedule_cap_ok and nonnegative_state
        else "native_paper_geometry_preflight_failed"
    )
    return {
        "case_id": state.case_id,
        "status": status,
        "scope": "native_paper_geometry_preflight_only_not_final_promotion",
        "contract_path": case["contract_path"],
        "warpx_template_path": case_contract.get("warpx_template", {}).get("input_path", ""),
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
        "active_macro_particle_counts": {
            "electron_mps": state.active_electron_macro_particles,
            "photon_mps": state.active_photon_macro_particles,
            "positron_mps": state.active_positron_macro_particles,
        },
        "active_macro_particle_count_note": (
            "Scalar callback placeholder counters only; this preflight allocates "
            "no particle arrays. The seed schedule cap and one-row streaming are "
            "the RAM assertions for this artifact."
        ),
        "macro_particle_caps": {
            "seed_schedule_rows_per_case": 10_000,
            "rows_buffered_at_once": 1,
        },
        "seed_schedule_cap_ok": seed_schedule_cap_ok,
        "scalar_placeholder_counters_are_not_allocated_particles": True,
        "single_real_electron_records_used": False,
        "particle_arrays_allocated": False,
        "final_run_validated": False,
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
        path = case_dir / "native_paper_geometry_preflight.json"
        case["native_paper_geometry_preflight_path"] = workspace_path(path)
        path.write_text(json.dumps(case, indent=2) + "\n", encoding="utf-8")


def write_cases_csv(path: Path, cases: list[dict[str, Any]]) -> None:
    rows = [
        {
            "case_id": case["case_id"],
            "status": case["status"],
            "schedule_rows_streamed": case["schedule_rows_streamed"],
            "represented_weight_streamed": case["represented_weight_streamed"],
            "hook_invocation_count": case["hook_invocation_count"],
            "electron_macro_particles": case["active_macro_particle_counts"]["electron_mps"],
            "photon_macro_particles": case["active_macro_particle_counts"]["photon_mps"],
            "field_fraction": case["final_state"]["field_fraction"],
            "native_paper_geometry_preflight_path": case["native_paper_geometry_preflight_path"],
        }
        for case in cases
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def write_readme(path: Path, summary: dict[str, Any]) -> None:
    lines = [
        "# Gourbin 2024 Native Paper-Geometry Preflight",
        "",
        "Generated by `scripts/gourbin_pywarpx_native_paper_geometry_preflight.py`.",
        "",
        "This initializes native WarpX on the Gourbin paper RZ extents with a",
        "coarse 50 m preflight grid, registers the final hook skeletons through",
        "native callback points, and streams the fixed weighted seed schedules.",
        "It is not a full paper-resolution run and not a paper-run promotion.",
        "",
        f"- Status: `{summary['status']}`.",
        f"- Case count: `{summary['case_count']}`.",
        f"- Ready cases: `{summary['ready_case_count']}`.",
        f"- RZ cells: `{summary['preflight_domain_cell_counts']['total_rz_cells']}`.",
        f"- Estimated field/scratch bytes: `{summary['estimated_field_and_scratch_bytes']}`.",
        f"- Schedule rows streamed: `{summary['total_schedule_rows_streamed']}`.",
        f"- Max rows buffered at once: `{summary['max_rows_buffered_at_once']}`.",
        "",
        "## Cases",
        "",
        "| Case | Status | Rows | Electron MPs | Field fraction |",
        "| --- | --- | ---: | ---: | ---: |",
    ]
    for case in summary["cases"]:
        counts = case["active_macro_particle_counts"]
        lines.append(
            f"| `{case['case_id']}` | `{case['status']}` | "
            f"`{case['schedule_rows_streamed']}` | `{counts['electron_mps']}` | "
            f"`{case['final_state']['field_fraction']:.6g}` |"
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
            "Refusing paper-geometry preflight above "
            f"{args.max_rz_cells} RZ cells without an explicit larger cap."
        )
    if int(args.radial_cells) % 8 or int(args.axial_cells) % 8:
        raise SystemExit(
            "Refusing paper-geometry preflight because AMReX requires both "
            "RZ cell counts to be divisible by blocking_factor=8."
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
    states: list[CallbackSmokeState] = []
    cursors: list[ScheduleCursor] = []
    native_initialized = False
    registration: dict[str, Any] = {}
    native_callback_point_call_count = 0
    errors: list[str] = []
    try:
        states, cursors = build_states(selected_cases)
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
        case_payload(state, case) for state, case in zip(states, selected_cases)
    ]
    write_case_artifacts(args.output_dir, case_payloads)
    ready_case_count = sum(
        1
        for case in case_payloads
        if case["status"] == "native_paper_geometry_preflight_ready_not_final_run"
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
    validation_errors = (
        errors
        + template_check["errors"]
        + [
            f"{case['case_id']}: {case['status']}"
            for case in case_payloads
            if case["status"] != "native_paper_geometry_preflight_ready_not_final_run"
        ]
    )
    status = (
        "native_paper_geometry_preflight_ready_not_final_runs"
        if native_initialized
        and registration_ok
        and ready_case_count == len(case_payloads)
        and template_check["paper_geometry_matches_templates"]
        and total_rows == len(case_payloads) * 10_000
        and max_rows_buffered <= 1
        and not validation_errors
        else "native_paper_geometry_preflight_failed"
    )
    summary = {
        "description": "Native PyWarpX/libwarpx paper-geometry preflight for Gourbin final hooks.",
        "generated_by": "scripts/gourbin_pywarpx_native_paper_geometry_preflight.py",
        "status": status,
        "scope": "native_paper_geometry_preflight_only_not_executable_final_solver_not_paper_promotion",
        "contract_path": workspace_path(args.contract_json),
        "template_geometry_check": template_check,
        "case_count": len(case_payloads),
        "ready_case_count": ready_case_count,
        "validation_error_count": len(validation_errors),
        "validation_errors": validation_errors,
        "paper_geometry": PAPER_GEOMETRY,
        "preflight_domain": domain,
        "preflight_domain_cell_counts": paper_cell_counts(domain),
        "estimated_field_and_scratch_bytes": estimated_field_bytes(domain),
        "native_warpx_initialized": native_initialized,
        "native_callback_registration_ok": registration_ok,
        "native_callback_point_call_count": native_callback_point_call_count,
        "registration": registration,
        "callback_point_order": CALLBACK_POINT_ORDER,
        "hook_order": HOOK_ORDER,
        "callback_points": PYWARPX_CALLBACK_POINTS,
        "total_schedule_rows_streamed": total_rows,
        "total_hook_invocation_count": total_hook_invocations,
        "max_rows_buffered_at_once": max_rows_buffered,
        "single_real_electron_records_used": False,
        "particle_arrays_allocated": False,
        "final_run_validated": False,
        "pywarpx_environment": pywarpx_environment,
        "cases": case_payloads,
    }
    summary_path = args.output_dir / "native_paper_geometry_preflight_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    write_cases_csv(
        args.output_dir / "native_paper_geometry_preflight_cases.csv",
        case_payloads,
    )
    write_readme(args.output_dir / "README.md", summary)
    print(
        "Wrote native paper-geometry preflight; "
        f"status={status} cases={len(case_payloads)} ready={ready_case_count} "
        f"rows={total_rows} cells={paper_cell_counts(domain)['total_rz_cells']}"
    )
    if validation_errors:
        sys.exit(1)


if __name__ == "__main__":
    main()
