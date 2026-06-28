"""Generate the non-executing final-solver convergence plan.

This is a planning artifact for the Gourbin 2024 paper runs.  It enumerates
the final WarpX convergence variants that must be run after the executable
particle/grid driver, resource approval, final-solver provenance, and final
validators exist.  It does not launch WarpX, allocate simulation arrays, write
final provenance, or promote reduced/candidate convergence evidence.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CASE_MATRIX = ROOT / "cases" / "gourbin_2024" / "case_matrix.json"
DEFAULT_FINAL_RUN_EXECUTION_PLAN = (
    ROOT / "runs_gourbin_2024" / "final_run_execution_plan.json"
)
DEFAULT_RUN_VALIDATION_REPORT = (
    ROOT / "runs_gourbin_2024" / "run_validation_report.json"
)
DEFAULT_RESOURCE_BUDGET_READINESS = (
    ROOT / "runs_gourbin_2024" / "final_resource_budget_readiness.json"
)
DEFAULT_REDUCED_CONVERGENCE_EVIDENCE = (
    ROOT
    / "results"
    / "gourbin_2024"
    / "convergence"
    / "convergence_evidence_manifest.json"
)
DEFAULT_OUTPUT_DIR = ROOT / "runs_gourbin_2024"

READY_STATUS = "final_solver_convergence_plan_ready_not_executed"
FAILED_STATUS = "final_solver_convergence_plan_failed"
SCOPE = "final_solver_convergence_plan_only_not_final_solver_runs_not_paper_promotion"
VARIANT_STATUS = "final_solver_convergence_variant_planned_blocked_not_executed"
TOLERANCE = 0.2
DEFAULT_MAX_MACRO_PARTICLE_CAP = 10_000

REQUIRED_FAMILY_IDS = [
    "macro_particle_weight",
    "active_macro_particle_cap",
    "merge_cell_spacing",
    "heavy_particle_split_policy",
    "particle_grid_coupling",
    "timestep",
    "collision_substep",
    "grid",
    "random_seed",
    "boundary",
    "low_energy_cutoff",
]
ACCEPTANCE_METRICS = [
    "weighted_high_energy_electrons_ge_1MeV_final_count",
    "weighted_photons_ge_1keV_final_count",
    "max_low_energy_electron_density_m3",
    "mean_acceleration_field_fraction",
    "field_collapse_time_metrics",
    "effect_classification",
]
PLAN_ONLY_BLOCKERS = [
    "final_validated_baseline_missing",
    "final_solver_convergence_runs_missing",
    "final_solver_convergence_provenance_missing",
]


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


def case_ids(case_matrix: dict[str, Any], plan: dict[str, Any]) -> list[str]:
    ids = [str(item.get("case_id")) for item in plan.get("cases", []) if item.get("case_id")]
    if ids:
        return ids
    return [
        str(item.get("case_id"))
        for item in case_matrix.get("cases", [])
        if item.get("case_id")
    ]


def reduced_convergence_summary(payload: dict[str, Any]) -> dict[str, Any]:
    status = str(payload.get("status", "missing")) if payload else "missing"
    convergence_status = payload.get("convergence_status", {}) if payload else {}
    return {
        "status": status,
        "ready": (
            status == "paper_quality_convergence_ready"
            and convergence_status.get("paper_quality_convergence_ready") is True
            and not convergence_status.get("failed_metric_ids")
        ),
        "run_count": payload.get("run_count") if payload else None,
        "groups": payload.get("groups", []) if payload else [],
        "tolerance": convergence_status.get("tolerance"),
        "failed_metric_ids": convergence_status.get("failed_metric_ids", []),
        "max_deviations": convergence_status.get("max_deviations", {}),
        "promotion_policy": payload.get("promotion_policy") if payload else None,
    }


def variant(
    family_id: str,
    variant_id: str,
    label: str,
    knob_name: str,
    knob_value: Any,
    *,
    required_for_completion: bool = True,
    planned_max_macro_particles: int = DEFAULT_MAX_MACRO_PARTICLE_CAP,
    resource_class: str = "nominal_current_cap",
    note: str = "",
    optional_reason: str = "",
    estimated_resource_multiplier: float = 1.0,
) -> dict[str, Any]:
    return {
        "family_id": family_id,
        "variant_id": variant_id,
        "label": label,
        "status": VARIANT_STATUS,
        "knob_name": knob_name,
        "knob_value": knob_value,
        "required_for_completion": required_for_completion,
        "optional_reason": optional_reason,
        "resource_class": resource_class,
        "planned_max_active_macro_particles": planned_max_macro_particles,
        "respects_current_10000_macro_particle_cap": (
            planned_max_macro_particles <= DEFAULT_MAX_MACRO_PARTICLE_CAP
        ),
        "estimated_resource_multiplier": estimated_resource_multiplier,
        "requires_final_validated_baseline": True,
        "requires_final_solver_provenance": True,
        "requires_explicit_resource_approval": True,
        "execute_now": False,
        "launch_allowed": False,
        "would_start_warpx": False,
        "would_allocate_simulation_arrays": False,
        "would_write_final_solver_provenance": False,
        "would_promote_manifest": False,
        "final_run_validated": False,
        "final_solver_convergence_proven": False,
        "acceptance_metrics": ACCEPTANCE_METRICS,
        "acceptance_tolerance": TOLERANCE,
        "note": note,
    }


def build_variants(max_macro_particle_cap: int) -> list[dict[str, Any]]:
    cap = min(max_macro_particle_cap, DEFAULT_MAX_MACRO_PARTICLE_CAP)
    return [
        variant(
            "macro_particle_weight",
            "effective_weight_1p0",
            "Baseline effective macro-particle weight",
            "effective_macro_particle_weight_factor",
            1.0,
            planned_max_macro_particles=cap,
            note="Baseline bounded split/merge transport weight under the 10000 active macro-particle cap.",
        ),
        variant(
            "macro_particle_weight",
            "effective_weight_0p5",
            "Half effective macro-particle weight",
            "effective_macro_particle_weight_factor",
            0.5,
            planned_max_macro_particles=cap,
            note="Conserving physical source count while lowering effective transport weight through controlled split/merge under the active cap.",
            estimated_resource_multiplier=1.25,
        ),
        variant(
            "macro_particle_weight",
            "effective_weight_0p25",
            "Quarter effective macro-particle weight",
            "effective_macro_particle_weight_factor",
            0.25,
            planned_max_macro_particles=cap,
            note="Required bounded-cap weight convergence point; if variance remains high this family must not be promoted.",
            estimated_resource_multiplier=1.5,
        ),
        variant(
            "macro_particle_weight",
            "effective_weight_0p125_optional",
            "Eighth effective macro-particle weight",
            "effective_macro_particle_weight_factor",
            0.125,
            required_for_completion=False,
            planned_max_macro_particles=cap,
            resource_class="optional_if_ram_allows_under_current_cap",
            optional_reason="Plan text marks W/8 as optional if RAM allows.",
            note="Optional stricter point; it remains blocked by the same final-run and resource gates.",
            estimated_resource_multiplier=2.0,
        ),
        variant(
            "active_macro_particle_cap",
            "cap_2500",
            "Lower active macro-particle cap",
            "active_macro_particle_cap",
            2500,
            planned_max_macro_particles=2500,
            estimated_resource_multiplier=0.75,
        ),
        variant(
            "active_macro_particle_cap",
            "cap_5000",
            "Intermediate active macro-particle cap",
            "active_macro_particle_cap",
            5000,
            planned_max_macro_particles=5000,
            estimated_resource_multiplier=0.875,
        ),
        variant(
            "active_macro_particle_cap",
            "cap_10000",
            "Nominal active macro-particle cap",
            "active_macro_particle_cap",
            cap,
            planned_max_macro_particles=cap,
        ),
        variant(
            "merge_cell_spacing",
            "merge_spacing_0p5",
            "Half nominal merge-cell spacing",
            "merge_cell_spacing_factor",
            0.5,
            planned_max_macro_particles=cap,
            estimated_resource_multiplier=1.15,
        ),
        variant(
            "merge_cell_spacing",
            "merge_spacing_1p0",
            "Nominal merge-cell spacing",
            "merge_cell_spacing_factor",
            1.0,
            planned_max_macro_particles=cap,
        ),
        variant(
            "merge_cell_spacing",
            "merge_spacing_2p0",
            "Double nominal merge-cell spacing",
            "merge_cell_spacing_factor",
            2.0,
            planned_max_macro_particles=cap,
            estimated_resource_multiplier=0.9,
        ),
        variant(
            "heavy_particle_split_policy",
            "split_disabled",
            "Disable heavy-particle splitting",
            "heavy_particle_split_policy",
            "disabled",
            planned_max_macro_particles=cap,
            note="Required negative control; large shifts indicate weight artifacts.",
        ),
        variant(
            "heavy_particle_split_policy",
            "split_nominal",
            "Nominal heavy-particle splitting",
            "heavy_particle_split_policy",
            "nominal",
            planned_max_macro_particles=cap,
        ),
        variant(
            "heavy_particle_split_policy",
            "split_aggressive",
            "Aggressive heavy-particle splitting",
            "heavy_particle_split_policy",
            "aggressive",
            planned_max_macro_particles=cap,
            estimated_resource_multiplier=1.35,
        ),
        variant(
            "particle_grid_coupling",
            "nearest_cell",
            "Nearest-cell particle/grid coupling",
            "particle_grid_coupling",
            "nearest_cell",
            planned_max_macro_particles=cap,
        ),
        variant(
            "particle_grid_coupling",
            "linear_cloud_in_cell",
            "Linear cloud-in-cell particle/grid coupling",
            "particle_grid_coupling",
            "linear_cloud_in_cell",
            planned_max_macro_particles=cap,
            estimated_resource_multiplier=1.05,
        ),
        variant(
            "particle_grid_coupling",
            "quadratic_tsc_optional",
            "Quadratic TSC particle/grid coupling",
            "particle_grid_coupling",
            "quadratic_tsc",
            required_for_completion=False,
            planned_max_macro_particles=cap,
            resource_class="optional_shape_function_extension",
            optional_reason="Nearest-cell versus smoother coupling is required; quadratic TSC is an optional stricter smoother.",
            estimated_resource_multiplier=1.15,
        ),
        variant(
            "timestep",
            "dt_0p5x",
            "Half nominal timestep",
            "timestep_factor",
            0.5,
            planned_max_macro_particles=cap,
            estimated_resource_multiplier=2.0,
        ),
        variant(
            "timestep",
            "dt_1p0x",
            "Nominal timestep",
            "timestep_factor",
            1.0,
            planned_max_macro_particles=cap,
        ),
        variant(
            "timestep",
            "dt_2p0x",
            "Double nominal timestep",
            "timestep_factor",
            2.0,
            planned_max_macro_particles=cap,
            note="Requires final CFL/stability check before execution.",
            estimated_resource_multiplier=0.5,
        ),
        variant(
            "collision_substep",
            "collision_substeps_1",
            "One collision substep",
            "collision_substep_count",
            1,
            planned_max_macro_particles=cap,
        ),
        variant(
            "collision_substep",
            "collision_substeps_2",
            "Two collision substeps",
            "collision_substep_count",
            2,
            planned_max_macro_particles=cap,
            estimated_resource_multiplier=1.25,
        ),
        variant(
            "collision_substep",
            "collision_substeps_4",
            "Four collision substeps",
            "collision_substep_count",
            4,
            planned_max_macro_particles=cap,
            estimated_resource_multiplier=1.75,
        ),
        variant(
            "grid",
            "grid_10m",
            "Coarse 10 m RZ grid",
            "grid_spacing_m",
            10.0,
            planned_max_macro_particles=cap,
            estimated_resource_multiplier=0.5,
        ),
        variant(
            "grid",
            "grid_5m",
            "Nominal 5 m RZ grid",
            "grid_spacing_m",
            5.0,
            planned_max_macro_particles=cap,
        ),
        variant(
            "grid",
            "grid_2p5m",
            "Refined 2.5 m RZ grid",
            "grid_spacing_m",
            2.5,
            planned_max_macro_particles=cap,
            resource_class="higher_grid_memory_requires_approval",
            estimated_resource_multiplier=4.0,
        ),
        variant(
            "random_seed",
            "seed_0",
            "Random seed 0",
            "random_seed_index",
            0,
            planned_max_macro_particles=cap,
        ),
        variant(
            "random_seed",
            "seed_1",
            "Random seed 1",
            "random_seed_index",
            1,
            planned_max_macro_particles=cap,
        ),
        variant(
            "random_seed",
            "seed_2",
            "Random seed 2",
            "random_seed_index",
            2,
            planned_max_macro_particles=cap,
        ),
        variant(
            "boundary",
            "boundary_nominal",
            "Nominal paper domain and boundary",
            "boundary_variant",
            "nominal",
            planned_max_macro_particles=cap,
        ),
        variant(
            "boundary",
            "boundary_radial_padding_1p5",
            "1.5x radial padding",
            "boundary_variant",
            "radial_padding_1p5",
            planned_max_macro_particles=cap,
            resource_class="higher_grid_memory_requires_approval",
            estimated_resource_multiplier=1.5,
        ),
        variant(
            "boundary",
            "boundary_absorber_check",
            "Absorbing-boundary sensitivity",
            "boundary_variant",
            "absorbing_layer_check",
            planned_max_macro_particles=cap,
            estimated_resource_multiplier=1.1,
        ),
        variant(
            "low_energy_cutoff",
            "cutoff_500eV",
            "0.5 keV low-energy fluid cutoff",
            "low_energy_cutoff_eV",
            500.0,
            planned_max_macro_particles=cap,
            estimated_resource_multiplier=1.15,
        ),
        variant(
            "low_energy_cutoff",
            "cutoff_1000eV",
            "1 keV low-energy fluid cutoff",
            "low_energy_cutoff_eV",
            1000.0,
            planned_max_macro_particles=cap,
        ),
        variant(
            "low_energy_cutoff",
            "cutoff_2000eV",
            "2 keV low-energy fluid cutoff",
            "low_energy_cutoff_eV",
            2000.0,
            planned_max_macro_particles=cap,
            estimated_resource_multiplier=0.9,
        ),
    ]


def summarize_families(variants: list[dict[str, Any]]) -> list[dict[str, Any]]:
    summaries: list[dict[str, Any]] = []
    for family_id in REQUIRED_FAMILY_IDS:
        family_variants = [item for item in variants if item["family_id"] == family_id]
        required = [
            item for item in family_variants if item["required_for_completion"] is True
        ]
        optional = [
            item for item in family_variants if item["required_for_completion"] is False
        ]
        summaries.append(
            {
                "family_id": family_id,
                "variant_count": len(family_variants),
                "required_variant_count": len(required),
                "optional_variant_count": len(optional),
                "variant_ids": [item["variant_id"] for item in family_variants],
                "required_variant_ids": [item["variant_id"] for item in required],
                "optional_variant_ids": [item["variant_id"] for item in optional],
                "acceptance_metrics": ACCEPTANCE_METRICS,
                "acceptance_tolerance": TOLERANCE,
                "status": "planned_blocked_not_executed",
            }
        )
    return summaries


def write_csv(path: Path, variants: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "family_id",
        "variant_id",
        "label",
        "status",
        "knob_name",
        "knob_value",
        "required_for_completion",
        "resource_class",
        "planned_max_active_macro_particles",
        "respects_current_10000_macro_particle_cap",
        "estimated_resource_multiplier",
        "requires_final_validated_baseline",
        "requires_final_solver_provenance",
        "requires_explicit_resource_approval",
        "execute_now",
        "launch_allowed",
        "would_start_warpx",
        "would_allocate_simulation_arrays",
        "would_write_final_solver_provenance",
        "would_promote_manifest",
        "final_run_validated",
        "final_solver_convergence_proven",
        "acceptance_tolerance",
        "acceptance_metrics",
        "blocked_by",
        "note",
        "optional_reason",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for item in variants:
            row = {name: item.get(name, "") for name in fieldnames}
            row["acceptance_metrics"] = ";".join(item.get("acceptance_metrics", []))
            row["blocked_by"] = ";".join(item.get("blocked_by", []))
            writer.writerow(row)


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Final-Solver Convergence Plan",
        "",
        "Generated by `scripts/generate_gourbin_final_solver_convergence_plan.py`.",
        "",
        "This is a non-executing plan. It does not launch WarpX, allocate",
        "simulation arrays, write final-solver provenance, or promote reduced",
        "convergence evidence as final paper evidence.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Scope: `{payload['scope']}`.",
        f"- Plan ready: `{payload['plan_ready']}`.",
        f"- Final solver convergence proven: `{payload['final_solver_convergence_proven']}`.",
        f"- Final validated runs: `{payload['final_validated_run_count']}` of `{payload['final_run_count']}`.",
        f"- Case count: `{payload['case_count']}`.",
        f"- Family count: `{payload['family_count']}`.",
        f"- Variant count: `{payload['variant_count']}`.",
        f"- Required variant count: `{payload['required_variant_count']}`.",
        f"- Required case-variant runs: `{payload['required_case_variant_run_count']}`.",
        f"- Launch allowed: `{payload['launch_allowed']}`.",
        f"- Resource admission allowed: `{payload['resource_admission_allowed']}`.",
        f"- Reduced convergence evidence status: `{payload['reduced_convergence_evidence_status']}`.",
        f"- Reduced evidence is final solver convergence: `{payload['reduced_evidence_is_final_solver_convergence']}`.",
        "",
        "## Required Families",
        "",
        "| Family | Required Variants | Optional Variants |",
        "| --- | ---: | ---: |",
    ]
    for family in payload["families"]:
        lines.append(
            f"| `{family['family_id']}` | `{family['required_variant_count']}` | "
            f"`{family['optional_variant_count']}` |"
        )

    lines.extend(["", "## Current Blockers", ""])
    lines.extend(f"- `{item}`" for item in payload["current_execution_blockers"])
    lines.extend(
        [
            "",
            "## Variants",
            "",
            "| Family | Variant | Required | Max Macro-Particles | Launch |",
            "| --- | --- | ---: | ---: | ---: |",
        ]
    )
    for item in payload["variants"]:
        lines.append(
            f"| `{item['family_id']}` | `{item['variant_id']}` | "
            f"`{item['required_for_completion']}` | "
            f"`{item['planned_max_active_macro_particles']}` | "
            f"`{item['launch_allowed']}` |"
        )

    lines.extend(["", "## Validation Errors", ""])
    if payload["validation_errors"]:
        lines.extend(f"- `{item}`" for item in payload["validation_errors"])
    else:
        lines.append("- None.")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def build_payload(args: argparse.Namespace) -> dict[str, Any]:
    case_matrix = load_json(args.case_matrix)
    execution_plan = load_json(args.final_run_execution_plan)
    validation = load_json(args.run_validation_report)
    resource_budget = load_json(args.resource_budget_readiness)
    reduced_evidence = load_json(args.reduced_convergence_evidence)

    ids = case_ids(case_matrix, execution_plan)
    max_cap = int_value(
        args.max_macro_particle_cap,
        int_value(
            case_matrix.get("paper_config", {}).get("max_active_electron_mps"),
            DEFAULT_MAX_MACRO_PARTICLE_CAP,
        ),
    )
    variants = build_variants(max_cap)
    current_execution_blockers = sorted(
        set(execution_plan.get("remaining_launch_blockers", []))
        | set(execution_plan.get("prelaunch_blockers", []))
        | set(execution_plan.get("postrun_promotion_blockers", []))
        | set(PLAN_ONLY_BLOCKERS)
    )
    for item in variants:
        item["blocked_by"] = current_execution_blockers
        item["case_count"] = len(ids)
        item["planned_case_variant_run_count"] = len(ids)
        item["source_schedule_rows_per_case"] = 10_000
        item["physical_source_count_preserved"] = True

    families = summarize_families(variants)
    family_ids = sorted({item["family_id"] for item in variants})
    required_variants = [
        item for item in variants if item.get("required_for_completion") is True
    ]
    optional_variants = [
        item for item in variants if item.get("required_for_completion") is False
    ]
    reduced_summary = reduced_convergence_summary(reduced_evidence)

    validation_errors: list[str] = []
    if not case_matrix:
        validation_errors.append("case_matrix_missing")
    if not execution_plan:
        validation_errors.append("final_run_execution_plan_missing")
    if execution_plan and execution_plan.get("status") != "final_run_execution_plan_ready_not_executed":
        validation_errors.append("final_run_execution_plan_not_ready")
    if execution_plan and execution_plan.get("launch_allowed") is not False:
        validation_errors.append("final_run_execution_plan_launch_allowed")
    if not validation:
        validation_errors.append("run_validation_report_missing")
    if int_value(validation.get("run_count"), -1) != 9:
        validation_errors.append("run_validation_report_case_count_not_9")
    if int_value(validation.get("validated_run_count"), -1) != 0:
        validation_errors.append("current_workspace_has_unexpected_validated_final_runs")
    if not resource_budget:
        validation_errors.append("final_resource_budget_readiness_missing")
    if resource_budget and resource_budget.get("launch_allowed") is not False:
        validation_errors.append("resource_budget_readiness_launch_allowed")
    if len(ids) != 9:
        validation_errors.append("case_id_count_not_9")
    if set(REQUIRED_FAMILY_IDS) != set(family_ids):
        validation_errors.append("required_convergence_family_set_mismatch")
    if not all(item["launch_allowed"] is False for item in variants):
        validation_errors.append("variant_launch_allowed")
    if not all(item["execute_now"] is False for item in variants):
        validation_errors.append("variant_execute_now")
    if not all(item["would_start_warpx"] is False for item in variants):
        validation_errors.append("variant_would_start_warpx")
    if not all(item["would_allocate_simulation_arrays"] is False for item in variants):
        validation_errors.append("variant_would_allocate_simulation_arrays")
    if not all(item["would_write_final_solver_provenance"] is False for item in variants):
        validation_errors.append("variant_would_write_final_solver_provenance")
    if not all(item["would_promote_manifest"] is False for item in variants):
        validation_errors.append("variant_would_promote_manifest")
    if not all(item["requires_final_validated_baseline"] is True for item in variants):
        validation_errors.append("variant_missing_baseline_gate")
    if not all(item["requires_final_solver_provenance"] is True for item in variants):
        validation_errors.append("variant_missing_provenance_gate")
    if not all(
        item["planned_max_active_macro_particles"] <= DEFAULT_MAX_MACRO_PARTICLE_CAP
        for item in variants
    ):
        validation_errors.append("variant_exceeds_current_10000_macro_particle_cap")

    return {
        "description": "Non-executing final-solver convergence plan for Gourbin 2024 paper runs.",
        "generated_by": "scripts/generate_gourbin_final_solver_convergence_plan.py",
        "status": READY_STATUS if not validation_errors else FAILED_STATUS,
        "scope": SCOPE,
        "case_matrix_path": workspace_path(args.case_matrix),
        "final_run_execution_plan_path": workspace_path(args.final_run_execution_plan),
        "run_validation_report_path": workspace_path(args.run_validation_report),
        "resource_budget_readiness_path": workspace_path(args.resource_budget_readiness),
        "reduced_convergence_evidence_path": workspace_path(
            args.reduced_convergence_evidence
        ),
        "plan_ready": not validation_errors,
        "validation_error_count": len(validation_errors),
        "validation_errors": validation_errors,
        "case_count": len(ids),
        "case_ids": ids,
        "family_count": len(families),
        "required_family_ids": REQUIRED_FAMILY_IDS,
        "variant_count": len(variants),
        "required_variant_count": len(required_variants),
        "optional_variant_count": len(optional_variants),
        "required_case_variant_run_count": len(required_variants) * len(ids),
        "optional_case_variant_run_count": len(optional_variants) * len(ids),
        "baseline_reused_across_families": True,
        "acceptance_metrics": ACCEPTANCE_METRICS,
        "acceptance_tolerance": TOLERANCE,
        "current_max_macro_particle_cap": DEFAULT_MAX_MACRO_PARTICLE_CAP,
        "requested_max_macro_particle_cap": max_cap,
        "all_variants_respect_current_10000_macro_particle_cap": all(
            item["planned_max_active_macro_particles"] <= DEFAULT_MAX_MACRO_PARTICLE_CAP
            for item in variants
        ),
        "final_run_execution_plan_status": execution_plan.get("status", "missing"),
        "final_run_execution_plan_ready": (
            execution_plan.get("status") == "final_run_execution_plan_ready_not_executed"
            and execution_plan.get("launch_allowed") is False
        ),
        "run_validation_status": validation.get("status", "missing"),
        "final_run_count": int_value(validation.get("run_count"), 0),
        "final_validated_run_count": int_value(validation.get("validated_run_count"), 0),
        "final_failed_run_count": int_value(validation.get("failed_run_count"), 0),
        "final_solver_convergence_proven": False,
        "final_validated_baseline_available": False,
        "final_solver_convergence_runs_exist": False,
        "final_solver_provenance_ready_count": 0,
        "reduced_convergence_evidence_status": reduced_summary["status"],
        "reduced_convergence_evidence_ready": reduced_summary["ready"],
        "reduced_convergence_evidence_groups": reduced_summary["groups"],
        "reduced_convergence_evidence_run_count": reduced_summary["run_count"],
        "reduced_convergence_evidence_tolerance": reduced_summary["tolerance"],
        "reduced_convergence_evidence_failed_metric_ids": (
            reduced_summary["failed_metric_ids"]
        ),
        "reduced_convergence_evidence_max_deviations": (
            reduced_summary["max_deviations"]
        ),
        "reduced_evidence_is_final_solver_convergence": False,
        "reduced_evidence_reference_only": True,
        "current_execution_blockers": current_execution_blockers,
        "current_execution_blocker_count": len(current_execution_blockers),
        "prelaunch_blockers": execution_plan.get("prelaunch_blockers", []),
        "postrun_promotion_blockers": execution_plan.get(
            "postrun_promotion_blockers", []
        ),
        "resource_budget_readiness_status": resource_budget.get("status", "missing"),
        "resource_admission_allowed": False,
        "launch_allowed": False,
        "would_start_warpx": False,
        "would_allocate_simulation_arrays": False,
        "would_write_final_solver_provenance": False,
        "would_promote_manifest": False,
        "default_action": "do_not_execute_final_solver_convergence_runs",
        "families": families,
        "variants": variants,
    }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-matrix", type=Path, default=DEFAULT_CASE_MATRIX)
    parser.add_argument(
        "--final-run-execution-plan",
        type=Path,
        default=DEFAULT_FINAL_RUN_EXECUTION_PLAN,
    )
    parser.add_argument(
        "--run-validation-report",
        type=Path,
        default=DEFAULT_RUN_VALIDATION_REPORT,
    )
    parser.add_argument(
        "--resource-budget-readiness",
        type=Path,
        default=DEFAULT_RESOURCE_BUDGET_READINESS,
    )
    parser.add_argument(
        "--reduced-convergence-evidence",
        type=Path,
        default=DEFAULT_REDUCED_CONVERGENCE_EVIDENCE,
    )
    parser.add_argument(
        "--max-macro-particle-cap",
        type=int,
        default=DEFAULT_MAX_MACRO_PARTICLE_CAP,
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    payload = build_payload(args)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    json_path = args.output_dir / "final_solver_convergence_plan.json"
    csv_path = args.output_dir / "final_solver_convergence_plan.csv"
    md_path = args.output_dir / "final_solver_convergence_plan.md"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_csv(csv_path, payload["variants"])
    write_markdown(md_path, payload)
    print(
        "Wrote final solver convergence plan; "
        f"status={payload['status']} "
        f"families={payload['family_count']} "
        f"variants={payload['variant_count']} "
        f"required_case_variant_runs={payload['required_case_variant_run_count']}"
    )


if __name__ == "__main__":
    main()
