"""Generate readiness evidence for Gourbin final-runtime hooks.

This script does not execute a paper run. It verifies that the seven required
final-runtime hook names are now available through a stable module and that the
existing native PyWarpX reference-process smoke exercised the same hooks through
libwarpx callback points. The result remains non-promoting because the hooks
are still aggregate/reference callbacks, not full WarpX particle-grid bindings.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any

import gourbin_final_runtime_hooks as runtime_hooks


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CONTRACT = (
    ROOT / "cases" / "gourbin_2024" / "final_solver_contract" / "final_solver_contract.json"
)
DEFAULT_NATIVE_RESEARCH_PROCESS_SMOKE = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_native_research_process_smoke"
    / "native_research_process_smoke_summary.json"
)
DEFAULT_BINDING_READINESS = ROOT / "runs_gourbin_2024" / "final_binding_readiness.json"
DEFAULT_OUTPUT_DIR = ROOT / "runs_gourbin_2024"

READY_STATUS = "final_runtime_hooks_reference_aggregate_ready_not_warpx_bound"
FAILED_STATUS = "final_runtime_hooks_reference_aggregate_failed"
SCOPE = "runtime_hook_readiness_only_not_final_solver_runs_not_paper_promotion"
BINDING_READY_STATUS = "final_binding_readiness_all_native_surfaces_bound_ready_not_final_runs"
BINDING_SMOKE_READY_STATUS = "final_binding_readiness_native_smokes_ready_final_particle_grid_unbound"
FINAL_SOLVER_SURFACES = [
    "warpx_particle_array_injection",
    "warpx_particle_push_state_readback",
    "warpx_charge_current_deposition_arrays",
    "warpx_paper_grid_field_read_write",
    "openpmd_final_diagnostic_writer",
]
BOUND_FINAL_SOLVER_SURFACES: list[str] = []

STEP_TO_HOOK = {
    "fixed_weighted_seed_source": "pywarpx_weighted_schedule_particle_injection_callback",
    "research_electron_collision_transport": "pywarpx_research_electron_collision_transport_callback",
    "bremsstrahlung_photon_source": "pywarpx_bremsstrahlung_photon_source_callback",
    "xcom_photon_transport_events": "pywarpx_xcom_photon_event_callback",
    "low_energy_fluid_update": "pywarpx_low_energy_fluid_density_update_callback",
    "conductivity_coupled_field_update": "pywarpx_conductivity_coupled_field_update_callback",
    "weighted_diagnostics": "pywarpx_weighted_output_diagnostic_writer",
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


def int_value(value: Any, default: int = -1) -> int:
    try:
        return int(value)
    except (TypeError, ValueError):
        return default


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "hook_id",
        "contract_step_id",
        "callback_point",
        "callable_present",
        "native_smoke_installed",
        "native_smoke_callback_point",
        "status",
        "issues",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            flat = {name: row.get(name, "") for name in fieldnames}
            flat["issues"] = ";".join(row.get("issues", []))
            writer.writerow(flat)


def contract_step_order(contract: dict[str, Any]) -> list[str]:
    steps = sorted(
        contract.get("operator_steps", []),
        key=lambda item: int(item.get("order", 0) or 0),
    )
    return [str(step.get("step_id")) for step in steps]


def build_hook_rows(
    contract: dict[str, Any],
    native_smoke: dict[str, Any],
) -> list[dict[str, Any]]:
    hook_by_id = {record["hook_id"]: record for record in runtime_hooks.hook_records()}
    native_registration = native_smoke.get("registration", {})
    rows: list[dict[str, Any]] = []
    for step_id in STEP_TO_HOOK:
        hook_id = STEP_TO_HOOK[step_id]
        record = hook_by_id.get(hook_id, {})
        native_record = native_registration.get(hook_id, {})
        issues: list[str] = []
        if not record.get("callable_present"):
            issues.append("callable_missing")
        if record.get("callback_point") != runtime_hooks.PYWARPX_CALLBACK_POINTS.get(hook_id):
            issues.append("callback_point_mapping_mismatch")
        if native_record.get("installed") is not True:
            issues.append("native_smoke_hook_not_installed")
        if native_record.get("callback_point") != record.get("callback_point"):
            issues.append("native_smoke_callback_point_mismatch")
        rows.append(
            {
                "hook_id": hook_id,
                "contract_step_id": step_id,
                "callback_point": record.get("callback_point", "missing"),
                "callable_present": record.get("callable_present") is True,
                "native_smoke_installed": native_record.get("installed") is True,
                "native_smoke_callback_point": native_record.get(
                    "callback_point", "missing"
                ),
                "status": "pass" if not issues else "fail",
                "issues": issues,
            }
        )
    return rows


def binding_summary(payload: dict[str, Any]) -> dict[str, Any]:
    if not payload:
        return {
            "ready": False,
            "smoke_ready": False,
            "status": "missing",
            "native_smoke_ready_final_solver_surfaces": [],
            "ready_final_solver_surfaces": [],
            "unbound_final_solver_surfaces": runtime_hooks.UNBOUND_FINAL_SOLVER_SURFACES,
        }
    native_smoke_surfaces = list(payload.get("native_smoke_ready_final_solver_surfaces", []))
    ready_surfaces = list(payload.get("ready_final_solver_surfaces", []))
    unbound_surfaces = list(payload.get("unbound_final_solver_surfaces", []))
    final_ready = (
        payload.get("status") == BINDING_READY_STATUS
        and payload.get("scope")
        == "binding_readiness_only_not_final_solver_runs_not_paper_promotion"
        and int_value(payload.get("validation_error_count")) == 0
        and payload.get("final_particle_grid_bound") is True
        and sorted(ready_surfaces) == sorted(FINAL_SOLVER_SURFACES)
        and not unbound_surfaces
    )
    smoke_ready = (
        payload.get("status") == BINDING_SMOKE_READY_STATUS
        and payload.get("scope")
        == "binding_readiness_only_not_final_solver_runs_not_paper_promotion"
        and int_value(payload.get("validation_error_count")) == 0
        and payload.get("particle_container_injection_readback_ready") is True
        and payload.get("charge_current_deposition_arrays_ready") is True
        and payload.get("openpmd_final_diagnostic_writer_ready") is True
        and payload.get("combined_particle_grid_binding_smoke_ready") is True
        and payload.get("integrated_process_binding_smoke_ready") is True
        and payload.get("paper_grid_field_read_write_ready") is True
        and payload.get("validator_style_output_package_ready") is True
        and payload.get("final_particle_grid_bound") is False
        and payload.get("launch_allowed") is False
        and payload.get("single_real_electron_records_allowed") is False
        and payload.get("final_run_validated") is False
        and sorted(native_smoke_surfaces) == sorted(FINAL_SOLVER_SURFACES)
        and not ready_surfaces
        and sorted(unbound_surfaces) == sorted(FINAL_SOLVER_SURFACES)
    )
    return {
        "ready": final_ready,
        "smoke_ready": smoke_ready,
        "status": payload.get("status", "missing"),
        "native_smoke_ready_final_solver_surfaces": (
            native_smoke_surfaces if smoke_ready or final_ready else []
        ),
        "ready_final_solver_surfaces": ready_surfaces if final_ready else [],
        "unbound_final_solver_surfaces": (
            unbound_surfaces if smoke_ready or final_ready else runtime_hooks.UNBOUND_FINAL_SOLVER_SURFACES
        ),
    }


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Final Runtime Hook Readiness",
        "",
        "Generated by `scripts/generate_gourbin_final_runtime_hook_readiness.py`.",
        "",
        "This is not final-run evidence. It verifies that the seven planned",
        "runtime hook callables exist in a stable module and were exercised by",
        "the existing native reference-process smoke. Promotion still needs",
        "provenance-producing final execution, not just binding smokes.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Hook count: `{payload['hook_count']}`.",
        f"- Ready hook count: `{payload['ready_hook_count']}`.",
        f"- Native smoke ready: `{payload['native_research_process_smoke_ready']}`.",
        f"- Binding readiness: `{payload['final_binding_readiness_status']}`.",
        f"- Binding smoke readiness: `{payload['final_binding_smoke_readiness_ready']}`.",
        f"- Ready final-solver surfaces: `{payload['ready_final_solver_surfaces']}`.",
        f"- Final particle/grid bound: `{payload['final_particle_grid_bound']}`.",
        "",
        "## Hooks",
        "",
        "| Hook | Contract Step | Callback Point | Status |",
        "| --- | --- | --- | --- |",
    ]
    for hook in payload["hooks"]:
        lines.append(
            f"| `{hook['hook_id']}` | `{hook['contract_step_id']}` | "
            f"`{hook['callback_point']}` | `{hook['status']}` |"
        )
    lines.extend(
        [
            "",
            "## Remaining Unbound Final-Solver Surfaces",
            "",
        ]
    )
    lines.extend(f"- `{item}`" for item in payload["unbound_final_solver_surfaces"])
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--contract", type=Path, default=DEFAULT_CONTRACT)
    parser.add_argument(
        "--native-research-process-smoke",
        type=Path,
        default=DEFAULT_NATIVE_RESEARCH_PROCESS_SMOKE,
    )
    parser.add_argument(
        "--binding-readiness",
        type=Path,
        default=DEFAULT_BINDING_READINESS,
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    contract = load_json(args.contract)
    native_smoke = load_json(args.native_research_process_smoke)
    binding_readiness = load_json(args.binding_readiness)
    binding = binding_summary(binding_readiness)
    hooks = build_hook_rows(contract, native_smoke)
    step_order = contract_step_order(contract)
    expected_hook_order = [STEP_TO_HOOK[step] for step in STEP_TO_HOOK]
    required_steps_present = set(STEP_TO_HOOK).issubset(set(step_order))
    hook_order_matches_contract = (
        [STEP_TO_HOOK[step] for step in step_order if step in STEP_TO_HOOK]
        == expected_hook_order
    )
    native_ready = (
        native_smoke.get("status")
        == "native_research_process_smoke_ready_not_executable_final_runs"
        and native_smoke.get("scope")
        == "native_research_process_smoke_only_not_executable_final_solver_not_paper_promotion"
        and int(native_smoke.get("case_count", 0) or 0) == 9
        and int(native_smoke.get("ready_case_count", 0) or 0) == 9
        and int(native_smoke.get("validation_error_count", -1)) == 0
        and native_smoke.get("native_callback_registration_ok") is True
        and int(native_smoke.get("total_schedule_rows_streamed", 0) or 0) == 90_000
        and native_smoke.get("single_real_electron_records_used") is False
        and native_smoke.get("particle_arrays_allocated") is False
        and native_smoke.get("aggregate_case_state_only") is True
    )
    ready_hook_count = sum(1 for hook in hooks if hook["status"] == "pass")
    validation_errors: list[str] = []
    if not required_steps_present:
        validation_errors.append("required_contract_steps_missing")
    if not hook_order_matches_contract:
        validation_errors.append("hook_order_does_not_match_contract_order")
    if not native_ready:
        validation_errors.append("native_research_process_smoke_not_ready")
    validation_errors.extend(
        f"{hook['hook_id']}:{issue}"
        for hook in hooks
        for issue in hook.get("issues", [])
    )
    status = (
        READY_STATUS
        if len(hooks) == 7
        and ready_hook_count == 7
        and binding["smoke_ready"]
        and not validation_errors
        else FAILED_STATUS
    )
    payload = {
        "description": "Reference-backed aggregate final-runtime hook readiness for Gourbin 2024.",
        "generated_by": "scripts/generate_gourbin_final_runtime_hook_readiness.py",
        "status": status,
        "scope": SCOPE,
        "contract_path": workspace_path(args.contract),
        "native_research_process_smoke_path": workspace_path(
            args.native_research_process_smoke
        ),
        "final_binding_readiness_path": workspace_path(args.binding_readiness),
        "final_binding_readiness_status": binding["status"],
        "final_binding_readiness_ready": binding["ready"],
        "final_binding_smoke_readiness_ready": binding["smoke_ready"],
        "implementation_module": "scripts/gourbin_final_runtime_hooks.py",
        "implementation_scope": runtime_hooks.IMPLEMENTATION_SCOPE,
        "hook_count": len(hooks),
        "ready_hook_count": ready_hook_count,
        "validation_error_count": len(validation_errors),
        "validation_errors": validation_errors,
        "required_contract_steps_present": required_steps_present,
        "hook_order_matches_contract": hook_order_matches_contract,
        "native_research_process_smoke_ready": native_ready,
        "final_particle_grid_bound": False,
        "launch_allowed": False,
        "single_real_electron_records_allowed": False,
        "particle_arrays_allocated_by_reference_path": False,
        "native_smoke_ready_final_solver_surfaces": binding["native_smoke_ready_final_solver_surfaces"],
        "ready_final_solver_surfaces": binding["ready_final_solver_surfaces"],
        "unbound_final_solver_surfaces": binding["unbound_final_solver_surfaces"],
        "hooks": hooks,
    }
    args.output_dir.mkdir(parents=True, exist_ok=True)
    json_path = args.output_dir / "final_runtime_hook_readiness.json"
    csv_path = args.output_dir / "final_runtime_hook_readiness.csv"
    md_path = args.output_dir / "final_runtime_hook_readiness.md"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_csv(csv_path, hooks)
    write_markdown(md_path, payload)
    print(
        "Wrote final runtime hook readiness; "
        f"status={status} hooks={len(hooks)} ready={ready_hook_count} "
        "final_particle_grid_bound=False"
    )


if __name__ == "__main__":
    main()
