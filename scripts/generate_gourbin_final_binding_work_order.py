"""Generate a concrete work order for final particle/grid binding.

This is a RAM-safe planning artifact. It does not implement binding, launch
WarpX, allocate simulation arrays, or mark any final solver surface ready. It
turns the current unbound final solver surfaces into explicit engineering tasks
with supporting smoke evidence and final acceptance evidence.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_BINDING_READINESS = ROOT / "runs_gourbin_2024" / "final_binding_readiness.json"
DEFAULT_PRELAUNCH_AUDIT = ROOT / "runs_gourbin_2024" / "final_prelaunch_audit.json"
DEFAULT_LAUNCH_CONTROLLER = (
    ROOT / "runs_gourbin_2024" / "final_scan_launch_controller.json"
)
DEFAULT_OUTPUT_DIR = ROOT / "runs_gourbin_2024"

READY_STATUS = "final_binding_work_order_ready_not_final_bound"
FAILED_STATUS = "final_binding_work_order_failed"
SCOPE = "binding_work_order_only_not_final_solver_runs_not_paper_promotion"

SURFACE_TASKS = {
    "warpx_particle_array_injection": {
        "task_id": "bind_weighted_seed_schedule_to_final_particle_arrays",
        "launch_blocker": "final_particle_array_injection_not_bound",
        "title": "Bind fixed weighted seed schedules to final WarpX particle arrays",
        "implementation_target": "scripts/gourbin_pywarpx_final_driver.py",
        "supporting_native_smoke": (
            "cases/gourbin_2024/final_solver_native_particle_container_smoke/"
            "native_particle_container_smoke_summary.json"
        ),
        "supporting_smoke_command": (
            "conda run -n warpx-rrea python "
            "scripts\\gourbin_pywarpx_native_particle_container_smoke.py"
        ),
        "required_final_evidence": (
            "A real final-paper driver run consumes each fixed seed schedule into "
            "native WarpX particle arrays with macro-particle weights and per-case "
            "metadata preserved."
        ),
    },
    "warpx_particle_push_state_readback": {
        "task_id": "bind_final_particle_push_state_readback",
        "launch_blocker": "final_particle_push_state_readback_not_bound",
        "title": "Bind final particle push and weighted state readback",
        "implementation_target": "scripts/gourbin_pywarpx_final_driver.py",
        "supporting_native_smoke": (
            "cases/gourbin_2024/final_solver_native_particle_container_smoke/"
            "native_particle_container_smoke_summary.json"
        ),
        "supporting_smoke_command": (
            "conda run -n warpx-rrea python "
            "scripts\\gourbin_pywarpx_native_particle_container_smoke.py"
        ),
        "required_final_evidence": (
            "A real final-paper driver run advances weighted macro-particles and "
            "reads back position, momentum/energy, weight, species, age, and "
            "generation fields without single-real-electron expansion."
        ),
    },
    "warpx_charge_current_deposition_arrays": {
        "task_id": "bind_weighted_charge_current_deposition_arrays",
        "launch_blocker": "final_charge_current_deposition_arrays_not_bound",
        "title": "Bind weighted charge/current deposition to final solver arrays",
        "implementation_target": "scripts/gourbin_pywarpx_final_driver.py",
        "supporting_native_smoke": (
            "cases/gourbin_2024/final_solver_native_deposition_readback_smoke/"
            "native_deposition_readback_smoke_summary.json"
        ),
        "supporting_smoke_command": (
            "conda run -n warpx-rrea python "
            "scripts\\gourbin_pywarpx_native_deposition_readback_smoke.py"
        ),
        "required_final_evidence": (
            "A real final-paper driver run deposits weighted electron charge and "
            "current into the same field-solver arrays used for the self-consistent "
            "paper-grid field update."
        ),
    },
    "warpx_paper_grid_field_read_write": {
        "task_id": "bind_paper_grid_field_read_write_and_feedback",
        "launch_blocker": "final_paper_grid_field_read_write_not_bound",
        "title": "Bind paper-grid electric field read/write and conductivity feedback",
        "implementation_target": "scripts/gourbin_pywarpx_final_driver.py",
        "supporting_native_smoke": (
            "cases/gourbin_2024/final_solver_native_paper_geometry_grid_coupling_smoke/"
            "native_paper_geometry_grid_coupling_summary.json"
        ),
        "supporting_smoke_command": (
            "conda run -n warpx-rrea python "
            "scripts\\gourbin_pywarpx_native_paper_geometry_grid_coupling_smoke.py"
        ),
        "required_final_evidence": (
            "A real final-paper driver run updates the paper-domain electric field "
            "from weighted low-energy density, ion density, conductivity, and "
            "current deposition while preserving the zero-field region."
        ),
    },
    "openpmd_final_diagnostic_writer": {
        "task_id": "bind_final_openpmd_weighted_diagnostic_writer",
        "launch_blocker": "openpmd_final_diagnostic_writer_not_bound",
        "title": "Bind final openPMD weighted particle/grid diagnostic writer",
        "implementation_target": "scripts/gourbin_pywarpx_final_driver.py",
        "supporting_native_smoke": (
            "cases/gourbin_2024/final_solver_native_openpmd_diagnostic_smoke/"
            "native_openpmd_diagnostic_smoke_summary.json"
        ),
        "supporting_smoke_command": (
            "conda run -n warpx-rrea python "
            "scripts\\gourbin_pywarpx_native_openpmd_diagnostic_smoke.py"
        ),
        "required_final_evidence": (
            "A real final-paper driver run writes openPMD diagnostics containing "
            "weighted high-energy particles, photons, positrons, and paper-grid "
            "field/density arrays required by the final validator."
        ),
    },
}

AGGREGATE_TASK = {
    "task_id": "bind_executable_final_particle_grid_driver",
    "surface_id": "final_particle_grid_bound",
    "launch_blocker": "final_particle_grid_not_bound",
    "title": "Bind all final particle/grid surfaces in the executable paper driver",
    "implementation_target": "scripts/gourbin_pywarpx_final_driver.py",
    "supporting_native_smoke": (
        "cases/gourbin_2024/final_solver_native_integrated_process_binding_smoke/"
        "native_integrated_process_binding_smoke_summary.json"
    ),
    "supporting_smoke_command": (
        "conda run -n warpx-rrea python "
        "scripts\\gourbin_pywarpx_native_integrated_process_binding_smoke.py"
    ),
    "required_final_evidence": (
        "final_particle_grid_bound is true, ready_final_solver_surfaces contains "
        "all five final surfaces, unbound_final_solver_surfaces is empty, and the "
        "final paper launch guard is allowed only after resource approval."
    ),
}


def load_json(path: Path) -> dict[str, Any]:
    if not path.exists():
        return {}
    return json.loads(path.read_text(encoding="utf-8"))


def workspace_path(path: Path | str) -> str:
    item = Path(path)
    try:
        return str(item.resolve().relative_to(ROOT))
    except (OSError, ValueError):
        return str(path)


def int_value(value: Any, default: int = 0) -> int:
    try:
        return int(value)
    except (TypeError, ValueError):
        return default


def surface_evidence(binding: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {
        str(surface.get("surface_id")): surface
        for surface in binding.get("surfaces", [])
        if surface.get("surface_id")
    }


def build_surface_task(surface_id: str, binding: dict[str, Any]) -> dict[str, Any]:
    spec = SURFACE_TASKS[surface_id]
    evidence_by_surface = surface_evidence(binding)
    surface = evidence_by_surface.get(surface_id, {})
    return {
        "task_id": spec["task_id"],
        "surface_id": surface_id,
        "launch_blocker": spec["launch_blocker"],
        "title": spec["title"],
        "status": "pending_final_binding_implementation",
        "implementation_target": spec["implementation_target"],
        "supporting_native_smoke": spec["supporting_native_smoke"],
        "supporting_smoke_command": spec["supporting_smoke_command"],
        "native_smoke_ready": surface.get("native_smoke_ready") is True,
        "current_binding_ready": surface.get("binding_ready") is True,
        "currently_unbound": True,
        "required_final_evidence": spec["required_final_evidence"],
        "acceptance_gate": (
            f"`{surface_id}` appears in ready_final_solver_surfaces and is absent "
            "from unbound_final_solver_surfaces in final_binding_readiness.json."
        ),
    }


def build_payload(args: argparse.Namespace) -> dict[str, Any]:
    binding = load_json(args.binding_readiness)
    prelaunch = load_json(args.prelaunch_audit)
    launch_controller = load_json(args.launch_controller)
    validation_errors: list[str] = []

    if binding.get("status") != "final_binding_readiness_native_smokes_ready_final_particle_grid_unbound":
        validation_errors.append("binding_readiness_status_unexpected")
    if binding.get("final_particle_grid_bound") is not False:
        validation_errors.append("final_particle_grid_bound_claimed")
    if int_value(binding.get("native_smoke_ready_final_solver_surface_count"), -1) != 5:
        validation_errors.append("native_smoke_ready_surface_count_not_5")
    if int_value(binding.get("ready_final_solver_surface_count"), -1) != 0:
        validation_errors.append("ready_final_solver_surface_count_not_0")
    if int_value(binding.get("unbound_final_solver_surface_count"), -1) != 5:
        validation_errors.append("unbound_final_solver_surface_count_not_5")
    if prelaunch.get("status") != "final_prelaunch_audit_blocked_not_final_runs":
        validation_errors.append("prelaunch_audit_status_unexpected")
    if launch_controller.get("status") != (
        "final_scan_launch_controller_ready_refused_prelaunch_blocked"
    ):
        validation_errors.append("launch_controller_status_unexpected")

    unbound_surfaces = list(binding.get("unbound_final_solver_surfaces", []))
    expected_surfaces = set(SURFACE_TASKS)
    if set(unbound_surfaces) != expected_surfaces:
        validation_errors.append("unbound_surface_set_unexpected")

    tasks = [build_surface_task(surface, binding) for surface in sorted(expected_surfaces)]
    aggregate_task = {
        **AGGREGATE_TASK,
        "status": "pending_final_binding_implementation",
        "native_smoke_ready": binding.get("integrated_process_binding_smoke_ready") is True,
        "current_binding_ready": binding.get("final_particle_grid_bound") is True,
        "currently_unbound": binding.get("final_particle_grid_bound") is False,
        "acceptance_gate": (
            "final_particle_grid_bound is true, ready_final_solver_surface_count is 5, "
            "and unbound_final_solver_surface_count is 0."
        ),
    }
    all_tasks = tasks + [aggregate_task]
    if any(task.get("current_binding_ready") is True for task in tasks):
        validation_errors.append("surface_task_claims_current_binding_ready")
    if aggregate_task["current_binding_ready"] is True:
        validation_errors.append("aggregate_task_claims_current_binding_ready")
    if any(task.get("native_smoke_ready") is not True for task in all_tasks):
        validation_errors.append("task_missing_native_smoke_support")

    return {
        "description": "Concrete work order for unbound Gourbin final particle/grid surfaces.",
        "generated_by": "scripts/generate_gourbin_final_binding_work_order.py",
        "status": READY_STATUS if not validation_errors else FAILED_STATUS,
        "scope": SCOPE,
        "binding_readiness_path": workspace_path(args.binding_readiness),
        "prelaunch_audit_path": workspace_path(args.prelaunch_audit),
        "launch_controller_path": workspace_path(args.launch_controller),
        "case_count": 9,
        "validation_error_count": len(validation_errors),
        "validation_errors": validation_errors,
        "work_order_ready": not validation_errors,
        "task_count": len(all_tasks),
        "surface_task_count": len(tasks),
        "aggregate_task_count": 1,
        "native_smoke_ready_surface_count": binding.get(
            "native_smoke_ready_final_solver_surface_count"
        ),
        "ready_final_solver_surface_count": binding.get(
            "ready_final_solver_surface_count"
        ),
        "unbound_final_solver_surface_count": binding.get(
            "unbound_final_solver_surface_count"
        ),
        "final_particle_grid_bound": False,
        "launch_allowed": False,
        "would_start_warpx": False,
        "would_allocate_simulation_arrays": False,
        "would_write_final_solver_provenance": False,
        "would_promote_manifest": False,
        "implementation_target": "scripts/gourbin_pywarpx_final_driver.py",
        "required_before_launch_clearance": True,
        "tasks": all_tasks,
    }


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "task_id",
        "surface_id",
        "launch_blocker",
        "status",
        "implementation_target",
        "native_smoke_ready",
        "current_binding_ready",
        "currently_unbound",
        "supporting_native_smoke",
        "acceptance_gate",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({name: row.get(name, "") for name in fieldnames})


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Final Binding Work Order",
        "",
        "Generated by `scripts/generate_gourbin_final_binding_work_order.py`.",
        "",
        "This work order is not final-run evidence. It does not launch WarpX,",
        "allocate simulation arrays, write final-solver provenance, or mark any",
        "final solver surface as bound.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Scope: `{payload['scope']}`.",
        f"- Task count: `{payload['task_count']}`.",
        f"- Surface tasks: `{payload['surface_task_count']}`.",
        f"- Native-smoke-ready surfaces: `{payload['native_smoke_ready_surface_count']}`.",
        f"- Ready final-solver surfaces: `{payload['ready_final_solver_surface_count']}`.",
        f"- Unbound final-solver surfaces: `{payload['unbound_final_solver_surface_count']}`.",
        f"- Final particle/grid bound: `{payload['final_particle_grid_bound']}`.",
        f"- Launch allowed: `{payload['launch_allowed']}`.",
        "",
        "## Tasks",
        "",
        "| Task | Surface | Blocker | Native Smoke | Acceptance Gate |",
        "| --- | --- | --- | ---: | --- |",
    ]
    for task in payload["tasks"]:
        lines.append(
            f"| `{task['task_id']}` | `{task.get('surface_id', '')}` | "
            f"`{task['launch_blocker']}` | `{task['native_smoke_ready']}` | "
            f"{task['acceptance_gate']} |"
        )
    lines.extend(["", "## Validation Errors", ""])
    if payload["validation_errors"]:
        lines.extend(f"- `{item}`" for item in payload["validation_errors"])
    else:
        lines.append("- None.")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--binding-readiness",
        type=Path,
        default=DEFAULT_BINDING_READINESS,
    )
    parser.add_argument("--prelaunch-audit", type=Path, default=DEFAULT_PRELAUNCH_AUDIT)
    parser.add_argument(
        "--launch-controller",
        type=Path,
        default=DEFAULT_LAUNCH_CONTROLLER,
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    payload = build_payload(args)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    json_path = args.output_dir / "final_binding_work_order.json"
    csv_path = args.output_dir / "final_binding_work_order.csv"
    md_path = args.output_dir / "final_binding_work_order.md"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_csv(csv_path, payload["tasks"])
    write_markdown(md_path, payload)
    print(
        "Wrote final binding work order; "
        f"status={payload['status']} tasks={payload['task_count']} "
        "final_particle_grid_bound=False"
    )
    if payload["status"] == FAILED_STATUS:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
