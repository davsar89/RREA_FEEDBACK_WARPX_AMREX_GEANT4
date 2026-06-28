"""Trace final binding work-order tasks to guarded driver surfaces.

This is a RAM-safe audit artifact.  It does not run WarpX, allocate final
simulation arrays, write final-solver provenance, or promote candidate outputs.
It verifies that every unbound final particle/grid/openPMD work-order task has
an explicit route through ``scripts/gourbin_pywarpx_final_driver.py`` and that
the route remains guarded until real final-paper evidence exists.
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import json
from pathlib import Path
from types import ModuleType
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_WORK_ORDER = ROOT / "runs_gourbin_2024" / "final_binding_work_order.json"
DEFAULT_BINDING_READINESS = ROOT / "runs_gourbin_2024" / "final_binding_readiness.json"
DEFAULT_LAUNCH_CONTROLLER = ROOT / "runs_gourbin_2024" / "final_scan_launch_controller.json"
DEFAULT_PILOT_SUMMARY = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_execution_scaffold"
    / "ram_light_combined_particle_grid_binding_pilot"
    / "final_driver_ram_light_binding_pilot_summary.json"
)
DEFAULT_DRIVER = ROOT / "scripts" / "gourbin_pywarpx_final_driver.py"
DEFAULT_OUTPUT_DIR = ROOT / "runs_gourbin_2024"

READY_STATUS = "final_binding_implementation_trace_ready_not_final_bound"
FAILED_STATUS = "final_binding_implementation_trace_failed"
SCOPE = "implementation_trace_only_not_final_solver_runs_not_paper_promotion"

REQUIRED_TASK_IDS = {
    "bind_weighted_seed_schedule_to_final_particle_arrays",
    "bind_final_particle_push_state_readback",
    "bind_weighted_charge_current_deposition_arrays",
    "bind_paper_grid_field_read_write_and_feedback",
    "bind_final_openpmd_weighted_diagnostic_writer",
    "bind_executable_final_particle_grid_driver",
}

REQUIRED_SURFACE_IDS = {
    "warpx_particle_array_injection",
    "warpx_particle_push_state_readback",
    "warpx_charge_current_deposition_arrays",
    "warpx_paper_grid_field_read_write",
    "openpmd_final_diagnostic_writer",
    "final_particle_grid_bound",
}

REQUIRED_BLOCKERS = {
    "final_particle_array_injection_not_bound",
    "final_particle_push_state_readback_not_bound",
    "final_charge_current_deposition_arrays_not_bound",
    "final_paper_grid_field_read_write_not_bound",
    "openpmd_final_diagnostic_writer_not_bound",
    "final_particle_grid_not_bound",
}
ADAPTER_CONTRACT_STATUS = "adapter_contract_only_not_callable_until_final_binding"


def workspace_path(path: Path | str) -> str:
    item = Path(path)
    try:
        return str(item.resolve().relative_to(ROOT))
    except (OSError, ValueError):
        return str(path)


def load_json(path: Path) -> dict[str, Any]:
    if not path.exists():
        return {}
    return json.loads(path.read_text(encoding="utf-8"))


def int_value(value: Any, default: int = 0) -> int:
    try:
        return int(value)
    except (TypeError, ValueError):
        return default


def import_driver(path: Path) -> ModuleType:
    spec = importlib.util.spec_from_file_location(
        "gourbin_pywarpx_final_driver_trace_target", path
    )
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Could not import driver from {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def top_level_key_exists(payload: dict[str, Any], key: str) -> bool:
    return key in payload


def registry_by_task(driver: ModuleType) -> dict[str, dict[str, Any]]:
    registry = getattr(driver, "FINAL_BINDING_DRIVER_SURFACE_REGISTRY", [])
    return {
        str(item.get("task_id")): dict(item)
        for item in registry
        if item.get("task_id")
    }


def work_order_by_task(work_order: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {
        str(item.get("task_id")): dict(item)
        for item in work_order.get("tasks", [])
        if item.get("task_id")
    }


def trace_task(
    task_id: str,
    *,
    work_task: dict[str, Any],
    registry_entry: dict[str, Any],
    driver: ModuleType,
    pilot_summary: dict[str, Any],
) -> dict[str, Any]:
    driver_symbols = [str(item) for item in registry_entry.get("driver_symbols", [])]
    missing_symbols = [symbol for symbol in driver_symbols if not hasattr(driver, symbol)]
    adapter_symbol = str(registry_entry.get("post_clearance_adapter_symbol", ""))
    adapter_missing = not adapter_symbol or not hasattr(driver, adapter_symbol)
    adapter_contract: dict[str, Any] = {}
    adapter_error = ""
    if not adapter_missing:
        try:
            adapter_contract = getattr(driver, adapter_symbol)()
        except Exception as exc:  # pragma: no cover - defensive import audit
            adapter_error = str(exc)
    pilot_keys = [
        str(item) for item in registry_entry.get("pilot_evidence_keys", [])
    ]
    missing_pilot_keys = [
        key for key in pilot_keys if not top_level_key_exists(pilot_summary, key)
    ]
    surface_match = (
        str(work_task.get("surface_id")) == str(registry_entry.get("surface_id"))
    )
    blocker_match = (
        str(work_task.get("launch_blocker"))
        == str(registry_entry.get("launch_blocker"))
    )
    adapter_contract_ready = (
        bool(adapter_contract)
        and not adapter_missing
        and not adapter_error
        and adapter_contract.get("task_id") == task_id
        and adapter_contract.get("surface_id") == registry_entry.get("surface_id")
        and adapter_contract.get("adapter_symbol") == adapter_symbol
        and adapter_contract.get("adapter_contract_ready") is True
        and adapter_contract.get("adapter_callable_now") is False
        and adapter_contract.get("current_status") == ADAPTER_CONTRACT_STATUS
        and adapter_contract.get("contract_is_execution") is False
        and adapter_contract.get("contract_attempts_execution") is False
        and adapter_contract.get("would_start_warpx_now") is False
        and adapter_contract.get("would_allocate_simulation_arrays_now") is False
        and adapter_contract.get("would_write_final_solver_provenance_now") is False
        and adapter_contract.get("would_promote_manifest_now") is False
        and bool(adapter_contract.get("required_inputs"))
        and bool(adapter_contract.get("final_runtime_evidence"))
    )
    task_ready = (
        bool(work_task)
        and bool(registry_entry)
        and surface_match
        and blocker_match
        and work_task.get("native_smoke_ready") is True
        and work_task.get("current_binding_ready") is False
        and work_task.get("currently_unbound") is True
        and registry_entry.get("driver_surface_status")
        in {
            "routed_through_guarded_pilot_not_final_bound",
            "aggregate_guarded_not_final_bound",
        }
        and bool(driver_symbols)
        and not missing_symbols
        and bool(pilot_keys)
        and not missing_pilot_keys
        and adapter_contract_ready
        and bool(registry_entry.get("final_acceptance_gate"))
    )
    return {
        "task_id": task_id,
        "surface_id": registry_entry.get("surface_id", work_task.get("surface_id")),
        "launch_blocker": registry_entry.get(
            "launch_blocker", work_task.get("launch_blocker")
        ),
        "implementation_target": work_task.get(
            "implementation_target", "scripts/gourbin_pywarpx_final_driver.py"
        ),
        "driver_surface_status": registry_entry.get("driver_surface_status"),
        "driver_symbols": driver_symbols,
        "missing_driver_symbols": missing_symbols,
        "post_clearance_adapter_symbol": adapter_symbol,
        "adapter_contract": adapter_contract,
        "adapter_contract_ready": adapter_contract_ready,
        "adapter_contract_missing": adapter_missing,
        "adapter_contract_error": adapter_error,
        "adapter_callable_now": adapter_contract.get("adapter_callable_now"),
        "pilot_evidence_keys": pilot_keys,
        "missing_pilot_evidence_keys": missing_pilot_keys,
        "surface_match": surface_match,
        "launch_blocker_match": blocker_match,
        "native_smoke_ready": work_task.get("native_smoke_ready"),
        "current_binding_ready": work_task.get("current_binding_ready"),
        "currently_unbound": work_task.get("currently_unbound"),
        "final_acceptance_gate": registry_entry.get("final_acceptance_gate"),
        "implementation_trace_ready": task_ready,
    }


def build_trace(
    *,
    work_order: dict[str, Any],
    binding: dict[str, Any],
    launch_controller: dict[str, Any],
    pilot_summary: dict[str, Any],
    driver: ModuleType,
    driver_path: Path,
    work_order_path: Path,
    binding_path: Path,
    launch_controller_path: Path,
    pilot_summary_path: Path,
) -> dict[str, Any]:
    work_by_task = work_order_by_task(work_order)
    registry = registry_by_task(driver)
    all_task_ids = sorted(REQUIRED_TASK_IDS | set(work_by_task) | set(registry))
    traces = [
        trace_task(
            task_id,
            work_task=work_by_task.get(task_id, {}),
            registry_entry=registry.get(task_id, {}),
            driver=driver,
            pilot_summary=pilot_summary,
        )
        for task_id in all_task_ids
    ]

    task_ids = {item["task_id"] for item in traces}
    surface_ids = {str(item.get("surface_id")) for item in traces}
    blockers = {str(item.get("launch_blocker")) for item in traces}
    validation_errors: list[str] = []
    if work_order.get("status") != "final_binding_work_order_ready_not_final_bound":
        validation_errors.append("work_order_status_not_ready")
    if binding.get("status") != "final_binding_readiness_native_smokes_ready_final_particle_grid_unbound":
        validation_errors.append("binding_readiness_status_not_smoke_ready_unbound")
    if launch_controller.get("launch_allowed") is not False:
        validation_errors.append("launch_controller_allows_launch")
    if launch_controller.get("execution_attempted") is not False:
        validation_errors.append("launch_controller_execution_attempted")
    if pilot_summary.get("status") != "final_driver_ram_light_binding_pilot_ready_not_final_runs":
        validation_errors.append("guarded_pilot_summary_not_ready")
    if pilot_summary.get("final_particle_grid_bound") is not False:
        validation_errors.append("guarded_pilot_claims_final_particle_grid_bound")
    if pilot_summary.get("final_run_validated") is not False:
        validation_errors.append("guarded_pilot_claims_final_run_validated")
    if pilot_summary.get("launch_allowed") is not False:
        validation_errors.append("guarded_pilot_allows_launch")
    if binding.get("final_particle_grid_bound") is not False:
        validation_errors.append("binding_readiness_claims_final_particle_grid_bound")
    if int_value(binding.get("ready_final_solver_surface_count"), -1) != 0:
        validation_errors.append("binding_readiness_has_ready_final_surfaces")
    if int_value(binding.get("unbound_final_solver_surface_count"), -1) != 5:
        validation_errors.append("binding_readiness_unbound_surface_count_not_5")
    if task_ids != REQUIRED_TASK_IDS:
        validation_errors.append("trace_task_ids_mismatch")
    if surface_ids != REQUIRED_SURFACE_IDS:
        validation_errors.append("trace_surface_ids_mismatch")
    if blockers != REQUIRED_BLOCKERS:
        validation_errors.append("trace_launch_blockers_mismatch")
    if len(traces) != 6:
        validation_errors.append("trace_count_not_6")
    for trace in traces:
        if trace.get("implementation_trace_ready") is not True:
            validation_errors.append(f"{trace['task_id']}:implementation_trace_not_ready")

    adapter_ready_count = len(
        [item for item in traces if item.get("adapter_contract_ready") is True]
    )
    adapter_callable_count = len(
        [item for item in traces if item.get("adapter_callable_now") is True]
    )
    if adapter_ready_count != 6:
        validation_errors.append("adapter_contract_ready_count_not_6")
    if adapter_callable_count != 0:
        validation_errors.append("adapter_contract_callable_now_count_not_0")

    ready = not validation_errors
    return {
        "description": (
            "RAM-safe trace from final particle/grid binding work-order tasks "
            "to guarded PyWarpX final-driver surfaces."
        ),
        "generated_by": "scripts/generate_gourbin_final_binding_implementation_trace.py",
        "status": READY_STATUS if ready else FAILED_STATUS,
        "scope": SCOPE,
        "driver_path": workspace_path(driver_path),
        "work_order_path": workspace_path(work_order_path),
        "binding_readiness_path": workspace_path(binding_path),
        "launch_controller_path": workspace_path(launch_controller_path),
        "guarded_pilot_summary_path": workspace_path(pilot_summary_path),
        "case_count": int_value(work_order.get("case_count"), 0),
        "trace_count": len(traces),
        "surface_trace_count": len(
            [item for item in traces if item.get("surface_id") != "final_particle_grid_bound"]
        ),
        "aggregate_trace_count": len(
            [item for item in traces if item.get("surface_id") == "final_particle_grid_bound"]
        ),
        "task_ids": sorted(task_ids),
        "surface_ids": sorted(surface_ids),
        "launch_blockers": sorted(blockers),
        "implementation_trace_ready": ready,
        "validation_error_count": len(validation_errors),
        "validation_errors": validation_errors,
        "ready_trace_count": len(
            [item for item in traces if item.get("implementation_trace_ready") is True]
        ),
        "adapter_contract_count": len(traces),
        "adapter_contract_ready_count": adapter_ready_count,
        "adapter_contract_callable_now_count": adapter_callable_count,
        "post_clearance_adapter_contracts_ready": adapter_ready_count == 6
        and adapter_callable_count == 0,
        "native_smoke_ready_surface_count": int_value(
            binding.get("native_smoke_ready_final_solver_surface_count"), 0
        ),
        "ready_final_solver_surface_count": int_value(
            binding.get("ready_final_solver_surface_count"), -1
        ),
        "unbound_final_solver_surface_count": int_value(
            binding.get("unbound_final_solver_surface_count"), -1
        ),
        "final_particle_grid_bound": False,
        "launch_allowed": False,
        "would_start_warpx": False,
        "would_allocate_simulation_arrays": False,
        "would_write_final_solver_provenance": False,
        "would_promote_manifest": False,
        "final_run_validated": False,
        "guarded_pilot_ready": pilot_summary.get("status")
        == "final_driver_ram_light_binding_pilot_ready_not_final_runs",
        "launch_controller_status": launch_controller.get("status", "missing"),
        "traces": traces,
    }


def write_csv(path: Path, traces: list[dict[str, Any]]) -> None:
    fieldnames = [
        "task_id",
        "surface_id",
        "launch_blocker",
        "driver_surface_status",
        "implementation_trace_ready",
        "native_smoke_ready",
        "current_binding_ready",
        "currently_unbound",
        "driver_symbols",
        "missing_driver_symbols",
        "post_clearance_adapter_symbol",
        "adapter_contract_ready",
        "adapter_callable_now",
        "pilot_evidence_keys",
        "missing_pilot_evidence_keys",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for trace in traces:
            row = {field: trace.get(field, "") for field in fieldnames}
            for key in (
                "driver_symbols",
                "missing_driver_symbols",
                "pilot_evidence_keys",
                "missing_pilot_evidence_keys",
            ):
                row[key] = "; ".join(str(item) for item in trace.get(key, []))
            writer.writerow(row)


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Final Binding Implementation Trace",
        "",
        "Generated by `scripts/generate_gourbin_final_binding_implementation_trace.py`.",
        "",
        "This is a RAM-safe implementation trace. It verifies that every",
        "unbound final particle/grid/openPMD work-order task has a guarded",
        "driver route and explicit final evidence gate. It is not final-run",
        "evidence and does not mark the final particle/grid driver bound.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Trace count: `{payload['trace_count']}`.",
        f"- Ready traces: `{payload['ready_trace_count']}`.",
        f"- Adapter contracts ready: `{payload['adapter_contract_ready_count']}`.",
        f"- Adapter contracts callable now: `{payload['adapter_contract_callable_now_count']}`.",
        f"- Validation errors: `{payload['validation_error_count']}`.",
        f"- Final particle/grid bound: `{payload['final_particle_grid_bound']}`.",
        f"- Launch allowed: `{payload['launch_allowed']}`.",
        "",
        "## Traces",
        "",
        "| Task | Surface | Ready | Adapter Ready | Driver status |",
        "| --- | --- | --- | --- | --- |",
    ]
    for trace in payload["traces"]:
        lines.append(
            f"| `{trace['task_id']}` | `{trace['surface_id']}` | "
            f"`{trace['implementation_trace_ready']}` | "
            f"`{trace['adapter_contract_ready']}` | "
            f"`{trace['driver_surface_status']}` |"
        )
    if payload["validation_errors"]:
        lines.extend(["", "## Validation Errors", ""])
        lines.extend(f"- `{item}`" for item in payload["validation_errors"])
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work-order", type=Path, default=DEFAULT_WORK_ORDER)
    parser.add_argument("--binding-readiness", type=Path, default=DEFAULT_BINDING_READINESS)
    parser.add_argument("--launch-controller", type=Path, default=DEFAULT_LAUNCH_CONTROLLER)
    parser.add_argument("--guarded-pilot-summary", type=Path, default=DEFAULT_PILOT_SUMMARY)
    parser.add_argument("--driver", type=Path, default=DEFAULT_DRIVER)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    driver = import_driver(args.driver)
    payload = build_trace(
        work_order=load_json(args.work_order),
        binding=load_json(args.binding_readiness),
        launch_controller=load_json(args.launch_controller),
        pilot_summary=load_json(args.guarded_pilot_summary),
        driver=driver,
        driver_path=args.driver,
        work_order_path=args.work_order,
        binding_path=args.binding_readiness,
        launch_controller_path=args.launch_controller,
        pilot_summary_path=args.guarded_pilot_summary,
    )
    args.output_dir.mkdir(parents=True, exist_ok=True)
    json_path = args.output_dir / "final_binding_implementation_trace.json"
    csv_path = args.output_dir / "final_binding_implementation_trace.csv"
    md_path = args.output_dir / "final_binding_implementation_trace.md"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_csv(csv_path, payload["traces"])
    write_markdown(md_path, payload)
    print(
        "Wrote final binding implementation trace; "
        f"status={payload['status']} traces={payload['trace_count']} "
        f"final_particle_grid_bound={payload['final_particle_grid_bound']}"
    )
    if payload["status"] != READY_STATUS:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
