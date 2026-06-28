"""Generate a RAM-safe final-run resource budget readiness report.

This script does not launch WarpX. It consumes the current non-executing
final-run plan and estimates per-case memory/disk budget for the Gourbin paper
RZ runs. The default output is deliberately not an approval: a large final run
still requires an explicit user-supplied RAM budget before launch blockers can
be removed.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_FINAL_RUN_EXECUTION_PLAN = (
    ROOT / "runs_gourbin_2024" / "final_run_execution_plan.json"
)
DEFAULT_OUTPUT_DIR = ROOT / "runs_gourbin_2024"

READY_STATUS = "final_resource_budget_approved_not_executed"
ESTIMATED_STATUS = "final_resource_budget_estimated_approval_required_not_final_runs"
FAILED_STATUS = "final_resource_budget_failed"
SCOPE = "resource_budget_readiness_only_not_final_solver_runs_not_paper_promotion"

BYTES_PER_GIB = 1024**3
FLOAT64_BYTES = 8
FIELD_COMPONENT_COUNT = 28
FIELD_GUARD_AND_LAYOUT_FACTOR = 1.5
FIELD_SCRATCH_FACTOR = 3.0
PARTICLE_RECORD_BYTES = 192
PARTICLE_SCRATCH_FACTOR = 2.0
OPENPMD_RECORD_COMPONENTS = 7
OPENPMD_DIAGNOSTIC_INTERVALS_PER_CASE = 68
FIXED_RUNTIME_OVERHEAD_BYTES = 512 * 1024**2
SAFETY_FACTOR = 2.0
DEFAULT_POSITRON_CAP = 10_000
LOCAL_DEBUG_TOTAL_MACRO_PARTICLE_CAP = 10_000
FINAL_QUANTITATIVE_PER_SPECIES_MACRO_PARTICLE_CAP = 10_000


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


def float_value(value: Any, default: float = 0.0) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def gib(value: float) -> float:
    return value / BYTES_PER_GIB


def estimate_case(case: dict[str, Any]) -> dict[str, Any]:
    grid_budget = case.get("grid_budget", {})
    cells = int_value(case.get("nominal_grid_cells"))
    steps = int_value(case.get("nominal_time_steps"))
    scalar_grid_bytes = int_value(
        grid_budget.get("scalar_grid_storage_bytes_no_amrex_overhead")
    )
    electron_cap = int_value(case.get("max_active_electron_macro_particles"), 10_000)
    photon_cap = int_value(case.get("max_active_photon_macro_particles"), 10_000)
    positron_cap = int_value(case.get("max_active_positron_macro_particles"), DEFAULT_POSITRON_CAP)
    total_active_macro_cap = electron_cap + photon_cap + positron_cap

    native_field_bytes = (
        cells
        * FIELD_COMPONENT_COUNT
        * FLOAT64_BYTES
        * FIELD_GUARD_AND_LAYOUT_FACTOR
        * FIELD_SCRATCH_FACTOR
    )
    particle_bytes = (
        total_active_macro_cap * PARTICLE_RECORD_BYTES * PARTICLE_SCRATCH_FACTOR
    )
    openpmd_step_bytes = (
        total_active_macro_cap * OPENPMD_RECORD_COMPONENTS * FLOAT64_BYTES
    )
    diagnostic_disk_bytes = openpmd_step_bytes * min(
        max(steps, 1), OPENPMD_DIAGNOSTIC_INTERVALS_PER_CASE
    )
    raw_working_set_bytes = (
        scalar_grid_bytes
        + native_field_bytes
        + particle_bytes
        + openpmd_step_bytes
        + FIXED_RUNTIME_OVERHEAD_BYTES
    )
    conservative_peak_bytes = raw_working_set_bytes * SAFETY_FACTOR

    return {
        "case_id": case.get("case_id", "missing"),
        "nominal_grid_cells": cells,
        "nominal_time_steps": steps,
        "scalar_grid_storage_bytes_no_amrex_overhead": scalar_grid_bytes,
        "estimated_native_field_component_count": FIELD_COMPONENT_COUNT,
        "estimated_native_field_bytes": int(native_field_bytes),
        "max_active_electron_macro_particles": electron_cap,
        "max_active_photon_macro_particles": photon_cap,
        "max_active_positron_macro_particles": positron_cap,
        "total_active_macro_particle_cap": total_active_macro_cap,
        "local_debug_total_macro_particle_cap": LOCAL_DEBUG_TOTAL_MACRO_PARTICLE_CAP,
        "final_quantitative_per_species_macro_particle_cap": (
            FINAL_QUANTITATIVE_PER_SPECIES_MACRO_PARTICLE_CAP
        ),
        "total_cap_exceeds_local_debug_cap": (
            total_active_macro_cap > LOCAL_DEBUG_TOTAL_MACRO_PARTICLE_CAP
        ),
        "estimated_particle_storage_bytes": int(particle_bytes),
        "estimated_openpmd_step_bytes": int(openpmd_step_bytes),
        "estimated_openpmd_disk_bytes_per_case": int(diagnostic_disk_bytes),
        "fixed_runtime_overhead_bytes": FIXED_RUNTIME_OVERHEAD_BYTES,
        "safety_factor": SAFETY_FACTOR,
        "estimated_raw_working_set_bytes": int(raw_working_set_bytes),
        "estimated_conservative_peak_bytes": int(conservative_peak_bytes),
        "estimated_conservative_peak_gib": gib(conservative_peak_bytes),
        "estimated_openpmd_disk_gib_per_case": gib(diagnostic_disk_bytes),
        "launch_allowed": False,
    }


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "case_id",
        "nominal_grid_cells",
        "nominal_time_steps",
        "local_debug_total_macro_particle_cap",
        "final_quantitative_per_species_macro_particle_cap",
        "total_active_macro_particle_cap",
        "total_cap_exceeds_local_debug_cap",
        "estimated_native_field_bytes",
        "estimated_particle_storage_bytes",
        "estimated_conservative_peak_bytes",
        "estimated_conservative_peak_gib",
        "estimated_openpmd_disk_bytes_per_case",
        "estimated_openpmd_disk_gib_per_case",
        "launch_allowed",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({name: row.get(name, "") for name in fieldnames})


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Final Resource Budget Readiness",
        "",
        "Generated by `scripts/generate_gourbin_final_resource_budget_readiness.py`.",
        "",
        "This is not final-run evidence and does not approve a launch. It records",
        "a conservative serial-run budget estimate for the paper RZ cases and",
        "keeps launch disabled unless an explicit RAM budget is supplied.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Scope: `{payload['scope']}`.",
        f"- Case count: `{payload['case_count']}`.",
        f"- Explicit budget approved: `{payload['explicit_resource_budget_approved']}`.",
        f"- Approved RAM GiB: `{payload['approved_ram_gib']}`.",
        f"- Approved concurrent cases: `{payload['approved_concurrent_cases']}`.",
        f"- Serial conservative peak GiB: `{payload['serial_conservative_peak_gib']}`.",
        f"- Concurrent conservative peak GiB: `{payload['approved_concurrency_conservative_peak_gib']}`.",
        f"- Local debug total macro-particle cap: `{payload['local_debug_total_macro_particle_cap']}`.",
        f"- Max planned total active macro-particle cap: `{payload['max_total_active_macro_particle_cap']}`.",
        f"- Final total cap exceeds local debug policy: `{payload['final_quantitative_total_cap_exceeds_local_debug_policy']}`.",
        f"- Explicit cap acknowledgement required: `{payload['total_cap_requires_explicit_human_acknowledgement']}`.",
        f"- Launch allowed: `{payload['launch_allowed']}`.",
        "",
        "## Cases",
        "",
        "| Case | Grid Cells | Steps | Local Cap | Planned Cap | Exceeds Local | Peak GiB | openPMD Disk GiB |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for case in payload["cases"]:
        lines.append(
            f"| `{case['case_id']}` | `{case['nominal_grid_cells']}` | "
            f"`{case['nominal_time_steps']}` | "
            f"`{case['local_debug_total_macro_particle_cap']}` | "
            f"`{case['total_active_macro_particle_cap']}` | "
            f"`{case['total_cap_exceeds_local_debug_cap']}` | "
            f"`{case['estimated_conservative_peak_gib']:.6g}` | "
            f"`{case['estimated_openpmd_disk_gib_per_case']:.6g}` |"
        )
    lines.extend(["", "## Validation Errors", ""])
    if payload["validation_errors"]:
        lines.extend(f"- `{item}`" for item in payload["validation_errors"])
    else:
        lines.append("- None.")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def build_payload(args: argparse.Namespace) -> dict[str, Any]:
    plan = load_json(args.final_run_execution_plan)
    cases = [estimate_case(case) for case in plan.get("cases", [])]
    validation_errors: list[str] = []
    if not plan:
        validation_errors.append("final_run_execution_plan_missing")
    if plan.get("status") != "final_run_execution_plan_ready_not_executed":
        validation_errors.append("final_run_execution_plan_not_ready")
    if plan.get("launch_allowed") is not False:
        validation_errors.append("final_run_execution_plan_launch_allowed")
    if len(cases) != 9:
        validation_errors.append("case_count_not_9")
    if any(int_value(case.get("nominal_grid_cells")) != 144_000 for case in cases):
        validation_errors.append("nominal_grid_cells_not_144000")
    if any(int_value(case.get("nominal_time_steps")) != 668 for case in cases):
        validation_errors.append("nominal_time_steps_not_668")
    if any(
        int_value(case.get("max_active_electron_macro_particles")) > 10_000
        or int_value(case.get("max_active_photon_macro_particles")) > 10_000
        or int_value(case.get("max_active_positron_macro_particles")) > 10_000
        for case in cases
    ):
        validation_errors.append("macro_particle_cap_exceeds_10000")
    if any(
        int_value(case.get("local_debug_total_macro_particle_cap"))
        != LOCAL_DEBUG_TOTAL_MACRO_PARTICLE_CAP
        for case in cases
    ):
        validation_errors.append("local_debug_total_macro_particle_cap_mismatch")

    serial_peak_bytes = max(
        (int_value(case.get("estimated_conservative_peak_bytes")) for case in cases),
        default=0,
    )
    serial_disk_bytes = max(
        (int_value(case.get("estimated_openpmd_disk_bytes_per_case")) for case in cases),
        default=0,
    )
    approved_concurrent_cases = max(1, int_value(args.approved_concurrent_cases, 1))
    approved_concurrency_bytes = serial_peak_bytes * approved_concurrent_cases
    all_cases_concurrent_bytes = serial_peak_bytes * max(len(cases), 1)
    all_cases_disk_bytes = sum(
        int_value(case.get("estimated_openpmd_disk_bytes_per_case")) for case in cases
    )
    max_total_active_macro_particle_cap = max(
        (int_value(case.get("total_active_macro_particle_cap")) for case in cases),
        default=0,
    )
    final_total_cap_exceeds_local_debug_policy = any(
        case.get("total_cap_exceeds_local_debug_cap") is True for case in cases
    )

    approved_ram_gib = args.approved_ram_gib
    explicit_approved = approved_ram_gib is not None
    approved_budget_sufficient = (
        explicit_approved and gib(approved_concurrency_bytes) <= float(approved_ram_gib)
    )
    if explicit_approved and not approved_budget_sufficient:
        validation_errors.append("approved_ram_budget_below_conservative_estimate")

    status = (
        READY_STATUS
        if explicit_approved and approved_budget_sufficient and not validation_errors
        else ESTIMATED_STATUS
        if not explicit_approved and not validation_errors
        else FAILED_STATUS
    )
    return {
        "description": "RAM-safe resource budget readiness for Gourbin 2024 final paper runs.",
        "generated_by": "scripts/generate_gourbin_final_resource_budget_readiness.py",
        "status": status,
        "scope": SCOPE,
        "final_run_execution_plan_path": workspace_path(args.final_run_execution_plan),
        "case_count": len(cases),
        "validation_error_count": len(validation_errors),
        "validation_errors": validation_errors,
        "estimation_parameters": {
            "field_component_count": FIELD_COMPONENT_COUNT,
            "field_guard_and_layout_factor": FIELD_GUARD_AND_LAYOUT_FACTOR,
            "field_scratch_factor": FIELD_SCRATCH_FACTOR,
            "particle_record_bytes": PARTICLE_RECORD_BYTES,
            "particle_scratch_factor": PARTICLE_SCRATCH_FACTOR,
            "openpmd_record_components": OPENPMD_RECORD_COMPONENTS,
            "openpmd_diagnostic_intervals_per_case": OPENPMD_DIAGNOSTIC_INTERVALS_PER_CASE,
            "fixed_runtime_overhead_bytes": FIXED_RUNTIME_OVERHEAD_BYTES,
            "safety_factor": SAFETY_FACTOR,
            "local_debug_total_macro_particle_cap": LOCAL_DEBUG_TOTAL_MACRO_PARTICLE_CAP,
            "final_quantitative_per_species_macro_particle_cap": (
                FINAL_QUANTITATIVE_PER_SPECIES_MACRO_PARTICLE_CAP
            ),
            "estimate_is_conservative_not_allocation": True,
        },
        "local_debug_total_macro_particle_cap": LOCAL_DEBUG_TOTAL_MACRO_PARTICLE_CAP,
        "final_quantitative_per_species_macro_particle_cap": (
            FINAL_QUANTITATIVE_PER_SPECIES_MACRO_PARTICLE_CAP
        ),
        "max_total_active_macro_particle_cap": max_total_active_macro_particle_cap,
        "per_species_macro_particle_caps_preserved": True,
        "local_debug_total_cap_preserved": (
            max_total_active_macro_particle_cap <= LOCAL_DEBUG_TOTAL_MACRO_PARTICLE_CAP
        ),
        "final_quantitative_total_cap_exceeds_local_debug_policy": (
            final_total_cap_exceeds_local_debug_policy
        ),
        "total_cap_requires_explicit_human_acknowledgement": (
            final_total_cap_exceeds_local_debug_policy
        ),
        "explicit_resource_budget_approved": explicit_approved,
        "approved_ram_gib": approved_ram_gib,
        "approved_concurrent_cases": approved_concurrent_cases,
        "approved_by": args.approved_by if explicit_approved else "",
        "approved_budget_sufficient": approved_budget_sufficient,
        "serial_conservative_peak_bytes": serial_peak_bytes,
        "serial_conservative_peak_gib": gib(serial_peak_bytes),
        "approved_concurrency_conservative_peak_bytes": approved_concurrency_bytes,
        "approved_concurrency_conservative_peak_gib": gib(approved_concurrency_bytes),
        "all_cases_concurrent_conservative_peak_bytes": all_cases_concurrent_bytes,
        "all_cases_concurrent_conservative_peak_gib": gib(all_cases_concurrent_bytes),
        "max_openpmd_disk_bytes_per_case": serial_disk_bytes,
        "max_openpmd_disk_gib_per_case": gib(serial_disk_bytes),
        "all_cases_openpmd_disk_bytes": all_cases_disk_bytes,
        "all_cases_openpmd_disk_gib": gib(all_cases_disk_bytes),
        "requires_explicit_resource_budget_before_large_run": not explicit_approved,
        "resource_budget_blocker": (
            "" if explicit_approved else "requires_explicit_resource_budget_before_large_run"
        ),
        "launch_allowed": False,
        "single_real_electron_records_allowed": False,
        "macro_particle_caps_preserved": True,
        "cases": cases,
    }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--final-run-execution-plan",
        type=Path,
        default=DEFAULT_FINAL_RUN_EXECUTION_PLAN,
    )
    parser.add_argument("--approved-ram-gib", type=float, default=None)
    parser.add_argument("--approved-concurrent-cases", type=int, default=1)
    parser.add_argument("--approved-by", default="")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    payload = build_payload(args)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    json_path = args.output_dir / "final_resource_budget_readiness.json"
    csv_path = args.output_dir / "final_resource_budget_readiness.csv"
    md_path = args.output_dir / "final_resource_budget_readiness.md"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_csv(csv_path, payload["cases"])
    write_markdown(md_path, payload)
    print(
        "Wrote final resource budget readiness; "
        f"status={payload['status']} cases={payload['case_count']} "
        f"serial_peak_gib={payload['serial_conservative_peak_gib']:.3f} "
        f"approved={payload['explicit_resource_budget_approved']}"
    )
    if payload["status"] == FAILED_STATUS:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
