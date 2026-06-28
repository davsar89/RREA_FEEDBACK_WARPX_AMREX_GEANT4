"""Write a RAM-safe evidence-gap ledger for the Gourbin Definition of Done.

This script reads the strict Definition-of-Done audit and the current final-run
guards, then records what proof is still missing for every incomplete item.  It
does not launch WarpX, allocate simulation arrays, write final-solver
provenance, or promote any run.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT_DIR = ROOT / "runs_gourbin_2024"
DEFAULT_AUDIT = DEFAULT_OUTPUT_DIR / "definition_of_done_audit.json"
DEFAULT_PRELAUNCH = DEFAULT_OUTPUT_DIR / "final_prelaunch_audit.json"
DEFAULT_DISPATCH = DEFAULT_OUTPUT_DIR / "final_dispatch_preflight.json"
DEFAULT_BINDING_WORK_ORDER = DEFAULT_OUTPUT_DIR / "final_binding_work_order.json"
DEFAULT_RESOURCE_ADMISSION = DEFAULT_OUTPUT_DIR / "final_resource_admission_guard.json"
DEFAULT_VALIDATION = DEFAULT_OUTPUT_DIR / "run_validation_report.json"
DEFAULT_PROVENANCE = DEFAULT_OUTPUT_DIR / "final_solver_provenance_validation.json"
DEFAULT_OUTCOME = DEFAULT_OUTPUT_DIR / "independent_outcome_classification.json"

STATUS = "definition_of_done_evidence_gaps_ready_final_runs_missing"
SCOPE = "definition_of_done_evidence_gap_ledger_only_not_final_promotion"


ITEM_CLOSURE_SPECS: dict[str, dict[str, Any]] = {
    "source_data_extracted_and_replotted": {
        "gap_category": "closed_current_evidence",
        "required_final_evidence": [],
        "closure_artifacts": [
            "data/gourbin_2024/source_metadata.json",
            "data/gourbin_2024/figure_targets.json",
            "results/gourbin_2024/target_replots",
        ],
        "closure_commands": [],
    },
    "analytic_self_quench_saturation_scale": {
        "gap_category": "closed_current_evidence",
        "required_final_evidence": [],
        "closure_artifacts": [
            "results/gourbin_2024/analytic_summary.json",
        ],
        "closure_commands": [],
    },
    "weighted_macro_particle_electrons_and_photons": {
        "gap_category": "final_run_verification_required",
        "required_final_evidence": [
            "all nine final paper runs carry weighted electron and photon macro-particle diagnostics",
            "weighted physical counts and macro-particle counts remain separate in final outputs",
            "no single-real-electron expansion appears in final solver provenance",
        ],
        "closure_artifacts": [
            "runs_gourbin_2024/*/summary.json",
            "runs_gourbin_2024/*/macro_particle_counts.csv",
            "runs_gourbin_2024/*/final_solver_provenance.json",
        ],
        "closure_commands": [
            "python scripts/validate_gourbin_final_solver_provenance.py",
            "python scripts/validate_gourbin_final_runs.py",
        ],
    },
    "low_energy_electrons_are_density_fluid": {
        "gap_category": "final_run_verification_required",
        "required_final_evidence": [
            "all nine final paper runs write low-energy electron density as grid/fluid data",
            "final solver provenance identifies sub-keV electrons as density fields, not tracked real particles",
            "field-collapse diagnostics consume weighted low-energy density from final outputs",
        ],
        "closure_artifacts": [
            "runs_gourbin_2024/*/low_energy_density_lt_1keV.npz",
            "runs_gourbin_2024/*/field_collapse_metrics.json",
            "runs_gourbin_2024/*/final_solver_provenance.json",
        ],
        "closure_commands": [
            "python scripts/validate_gourbin_final_solver_provenance.py",
            "python scripts/validate_gourbin_final_runs.py",
        ],
    },
    "self_consistent_conductivity_field_collapse": {
        "gap_category": "final_run_verification_required",
        "required_final_evidence": [
            "all nine final paper runs bind conductivity/current feedback into the executable field solver",
            "final field profiles show collapse from weighted density/current rather than manual field reduction",
            "final solver provenance records the bound particle/grid field-update path",
        ],
        "closure_artifacts": [
            "runs_gourbin_2024/final_binding_readiness.json",
            "runs_gourbin_2024/*/field_profile.csv",
            "runs_gourbin_2024/*/field_collapse_metrics.json",
            "runs_gourbin_2024/*/final_solver_provenance.json",
        ],
        "closure_commands": [
            "python scripts/generate_gourbin_final_binding_readiness.py",
            "python scripts/validate_gourbin_final_solver_provenance.py",
            "python scripts/validate_gourbin_final_runs.py",
        ],
    },
    "full_injection_rate_scan_reproduces_figures_1_to_4": {
        "gap_category": "final_nine_rate_scan_required",
        "required_final_evidence": [
            "serial final paper scan has run for all nine injection rates",
            "all nine run directories pass schema, same-setup, seed-schedule, provenance, target, and convergence gates",
            "independent outcome classification is based on validated final runs rather than candidate outputs",
        ],
        "closure_artifacts": [
            "runs_gourbin_2024/run_validation_report.json",
            "runs_gourbin_2024/independent_outcome_classification.json",
            "results/gourbin_2024/reproduction_report.md",
        ],
        "closure_commands": [
            "python scripts/gourbin_final_scan_launch_controller.py --execute",
            "python scripts/validate_gourbin_final_runs.py",
            "python scripts/classify_gourbin_candidate_outcome.py",
        ],
    },
    "macro_particle_weight_convergence_not_artifact": {
        "gap_category": "final_solver_convergence_required",
        "required_final_evidence": [
            "final solver macro-particle weight/cap variants pass weighted-count stability gates",
            "final solver grid, timestep, collision-substep, boundary, and cutoff variants preserve the same effect class",
            "convergence evidence is tied to validated final solver outputs rather than reduced candidate outputs",
        ],
        "closure_artifacts": [
            "runs_gourbin_2024/final_solver_convergence_plan.json",
            "results/gourbin_2024/convergence/convergence_evidence_manifest.json",
            "results/gourbin_2024/convergence_summary.csv",
            "runs_gourbin_2024/run_validation_report.json",
        ],
        "closure_commands": [
            "python scripts/generate_gourbin_final_solver_convergence_plan.py",
            "python scripts/validate_gourbin_final_runs.py",
            "python scripts/gourbin_reproduction_report.py",
        ],
    },
    "final_report_classifies_reproduced_and_out_of_scope_claims": {
        "gap_category": "closed_current_evidence",
        "required_final_evidence": [],
        "closure_artifacts": [
            "results/gourbin_2024/reproduction_report.md",
            "runs_gourbin_2024/independent_outcome_classification.json",
        ],
        "closure_commands": [],
    },
}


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


def gap_status(item_status: str) -> str:
    if item_status == "satisfied":
        return "closed_by_current_evidence"
    if item_status.startswith("prerequisite_satisfied"):
        return "open_prerequisite_only_final_run_unverified"
    if item_status == "not_satisfied_final_solver_convergence_missing":
        return "open_final_solver_convergence_missing"
    return "open_final_run_evidence_missing"


def evidence_strength(item_status: str) -> str:
    if item_status == "satisfied":
        return "current_evidence_satisfies_plan_item"
    if item_status.startswith("prerequisite_satisfied"):
        return "prerequisite_evidence_only_not_final_run_proof"
    return "missing_required_final_evidence"


def blocker_subset(item_id: str, prelaunch_blockers: list[str]) -> list[str]:
    if item_id == "weighted_macro_particle_electrons_and_photons":
        wanted = {
            "final_particle_array_injection_not_bound",
            "final_particle_push_state_readback_not_bound",
            "openpmd_final_diagnostic_writer_not_bound",
            "final_particle_grid_not_bound",
        }
    elif item_id == "low_energy_electrons_are_density_fluid":
        wanted = {
            "final_paper_grid_field_read_write_not_bound",
            "openpmd_final_diagnostic_writer_not_bound",
            "final_particle_grid_not_bound",
        }
    elif item_id == "self_consistent_conductivity_field_collapse":
        wanted = {
            "final_charge_current_deposition_arrays_not_bound",
            "final_paper_grid_field_read_write_not_bound",
            "final_particle_grid_not_bound",
        }
    elif item_id == "full_injection_rate_scan_reproduces_figures_1_to_4":
        wanted = set(prelaunch_blockers)
    elif item_id == "macro_particle_weight_convergence_not_artifact":
        wanted = {
            "final_particle_array_injection_not_bound",
            "final_particle_push_state_readback_not_bound",
            "final_charge_current_deposition_arrays_not_bound",
            "final_paper_grid_field_read_write_not_bound",
            "openpmd_final_diagnostic_writer_not_bound",
            "final_particle_grid_not_bound",
            "requires_explicit_resource_budget_before_large_run",
        }
    else:
        wanted = set()
    return [item for item in prelaunch_blockers if item in wanted]


def build_gap_rows(args: argparse.Namespace) -> list[dict[str, Any]]:
    audit = load_json(args.audit)
    prelaunch = load_json(args.prelaunch_audit)
    dispatch = load_json(args.dispatch_preflight)
    resource = load_json(args.resource_admission_guard)
    validation = load_json(args.validation_report)
    provenance = load_json(args.provenance_validation)
    outcome = load_json(args.outcome_classification)

    prelaunch_blockers = list(prelaunch.get("current_prelaunch_blockers", []))
    runtime_binding_evidence_blockers = list(
        prelaunch.get("current_runtime_binding_evidence_blockers", [])
    )
    postrun_blockers = list(prelaunch.get("current_postrun_promotion_blockers", []))
    final_validated = int(validation.get("validated_run_count", 0) or 0)
    final_run_count = int(validation.get("run_count", 0) or 0)

    rows: list[dict[str, Any]] = []
    for item in audit.get("items", []):
        item_id = str(item.get("item_id"))
        item_status = str(item.get("status"))
        spec = ITEM_CLOSURE_SPECS.get(item_id, {})
        missing = list(spec.get("required_final_evidence", []))
        closed = item_status == "satisfied"
        row_prelaunch = blocker_subset(item_id, prelaunch_blockers)
        row_runtime_binding = blocker_subset(
            item_id, runtime_binding_evidence_blockers
        )
        row_postrun = postrun_blockers if not closed else []
        rows.append(
            {
                "item_id": item_id,
                "definition_of_done_text": item.get("definition_of_done_text", ""),
                "definition_of_done_status": item_status,
                "gap_status": gap_status(item_status),
                "gap_category": spec.get("gap_category", "unclassified"),
                "evidence_strength": evidence_strength(item_status),
                "current_evidence": item.get("evidence", []),
                "required_final_evidence": missing,
                "required_final_evidence_count": len(missing),
                "closure_artifacts": list(spec.get("closure_artifacts", [])),
                "closure_commands": list(spec.get("closure_commands", [])),
                "related_prelaunch_blockers": row_prelaunch,
                "related_prelaunch_blocker_count": len(row_prelaunch),
                "related_runtime_binding_evidence_blockers": row_runtime_binding,
                "related_runtime_binding_evidence_blocker_count": len(
                    row_runtime_binding
                ),
                "related_postrun_promotion_blockers": row_postrun,
                "related_postrun_promotion_blocker_count": len(row_postrun),
                "final_validated_run_count": final_validated,
                "final_run_count": final_run_count,
                "final_particle_grid_bound": prelaunch.get(
                    "final_particle_grid_bound", False
                ),
                "resource_admission_allowed": resource.get(
                    "resource_admission_allowed", False
                ),
                "dispatch_target_callable_now": dispatch.get(
                    "dispatch_target_callable_now", False
                ),
                "final_solver_provenance_ready_count": provenance.get(
                    "final_solver_provenance_ready_count", 0
                ),
                "final_claim_decision_class": outcome.get(
                    "final_claim_decision_class", "missing"
                ),
            }
        )
    return rows


def build_payload(args: argparse.Namespace) -> dict[str, Any]:
    audit = load_json(args.audit)
    prelaunch = load_json(args.prelaunch_audit)
    dispatch = load_json(args.dispatch_preflight)
    work_order = load_json(args.binding_work_order)
    resource = load_json(args.resource_admission_guard)
    validation = load_json(args.validation_report)
    provenance = load_json(args.provenance_validation)
    rows = build_gap_rows(args)
    open_rows = [row for row in rows if row["gap_status"] != "closed_by_current_evidence"]
    final_validated = int(validation.get("validated_run_count", 0) or 0)
    final_run_count = int(validation.get("run_count", 0) or 0)
    return {
        "description": "Evidence-gap ledger for the Gourbin 2024 Definition of Done.",
        "generated_by": "scripts/generate_gourbin_definition_of_done_gap_ledger.py",
        "status": STATUS,
        "scope": SCOPE,
        "audit_path": workspace_path(args.audit),
        "prelaunch_audit_path": workspace_path(args.prelaunch_audit),
        "dispatch_preflight_path": workspace_path(args.dispatch_preflight),
        "binding_work_order_path": workspace_path(args.binding_work_order),
        "resource_admission_guard_path": workspace_path(args.resource_admission_guard),
        "run_validation_report_path": workspace_path(args.validation_report),
        "final_solver_provenance_validation_path": workspace_path(
            args.provenance_validation
        ),
        "definition_of_done_status": audit.get("status"),
        "definition_of_done_complete": audit.get("definition_of_done_complete"),
        "item_count": len(rows),
        "closed_gap_count": len(rows) - len(open_rows),
        "open_gap_count": len(open_rows),
        "open_gap_item_ids": [row["item_id"] for row in open_rows],
        "final_validated_run_count": final_validated,
        "final_run_count": final_run_count,
        "run_validation_status": validation.get("status"),
        "final_solver_provenance_ready_count": provenance.get(
            "final_solver_provenance_ready_count", 0
        ),
        "provenance_file_missing_count": provenance.get(
            "provenance_file_missing_count", 0
        ),
        "prelaunch_blocker_count": prelaunch.get("current_prelaunch_blocker_count"),
        "prelaunch_blockers": prelaunch.get("current_prelaunch_blockers", []),
        "runtime_binding_evidence_blocker_count": prelaunch.get(
            "current_runtime_binding_evidence_blocker_count"
        ),
        "runtime_binding_evidence_blockers": prelaunch.get(
            "current_runtime_binding_evidence_blockers", []
        ),
        "postrun_promotion_blocker_count": prelaunch.get(
            "current_postrun_promotion_blocker_count"
        ),
        "postrun_promotion_blockers": prelaunch.get(
            "current_postrun_promotion_blockers", []
        ),
        "binding_task_count": work_order.get("task_count"),
        "final_particle_grid_bound": prelaunch.get("final_particle_grid_bound", False),
        "ready_final_solver_surface_count": len(
            prelaunch.get("ready_final_solver_surfaces", [])
        ),
        "unbound_final_solver_surface_count": len(
            prelaunch.get("unbound_final_solver_surfaces", [])
        ),
        "resource_admission_allowed": resource.get("resource_admission_allowed", False),
        "approval_token_present": resource.get("approval_token_present", False),
        "dispatch_target_callable_now": dispatch.get(
            "dispatch_target_callable_now", False
        ),
        "launch_allowed": False,
        "would_start_warpx": False,
        "would_allocate_simulation_arrays": False,
        "would_write_final_solver_provenance": False,
        "would_promote_manifest": False,
        "final_run_validated": False,
        "rows": rows,
    }


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    fieldnames = [
        "item_id",
        "definition_of_done_status",
        "gap_status",
        "gap_category",
        "evidence_strength",
        "required_final_evidence_count",
        "related_prelaunch_blocker_count",
        "related_runtime_binding_evidence_blocker_count",
        "related_postrun_promotion_blocker_count",
        "closure_artifacts",
        "closure_commands",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for item in rows:
            row = {field: item.get(field, "") for field in fieldnames}
            row["closure_artifacts"] = "; ".join(item.get("closure_artifacts", []))
            row["closure_commands"] = "; ".join(item.get("closure_commands", []))
            writer.writerow(row)


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Definition Of Done Evidence Gaps",
        "",
        "Generated by `scripts/generate_gourbin_definition_of_done_gap_ledger.py`.",
        "",
        "This ledger is read-only. It names the evidence still required to turn",
        "current prerequisite/scaffold evidence into completed final-run evidence.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Open gaps: `{payload['open_gap_count']}`.",
        f"- Closed gaps: `{payload['closed_gap_count']}`.",
        f"- Final validated runs: `{payload['final_validated_run_count']}` of `{payload['final_run_count']}`.",
        f"- Prelaunch blockers: `{payload['prelaunch_blocker_count']}`.",
        f"- Runtime binding evidence blockers: `{payload['runtime_binding_evidence_blocker_count']}`.",
        f"- Post-run promotion blockers: `{payload['postrun_promotion_blocker_count']}`.",
        "",
        "| Item | Gap Status | Missing Final Evidence | Closure Artifacts |",
        "| --- | --- | --- | --- |",
    ]
    for row in payload["rows"]:
        missing = "<br>".join(
            f"`{item}`" for item in row.get("required_final_evidence", [])
        )
        if not missing:
            missing = "`none`"
        artifacts = "<br>".join(f"`{item}`" for item in row.get("closure_artifacts", []))
        lines.append(
            f"| `{row['item_id']}` | `{row['gap_status']}` | {missing} | {artifacts} |"
        )
    lines.extend(["", "## Current Open Gap Items", ""])
    lines.extend(f"- `{item}`" for item in payload["open_gap_item_ids"])
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", type=Path, default=DEFAULT_AUDIT)
    parser.add_argument("--prelaunch-audit", type=Path, default=DEFAULT_PRELAUNCH)
    parser.add_argument("--dispatch-preflight", type=Path, default=DEFAULT_DISPATCH)
    parser.add_argument(
        "--binding-work-order", type=Path, default=DEFAULT_BINDING_WORK_ORDER
    )
    parser.add_argument(
        "--resource-admission-guard", type=Path, default=DEFAULT_RESOURCE_ADMISSION
    )
    parser.add_argument("--validation-report", type=Path, default=DEFAULT_VALIDATION)
    parser.add_argument("--provenance-validation", type=Path, default=DEFAULT_PROVENANCE)
    parser.add_argument(
        "--outcome-classification", type=Path, default=DEFAULT_OUTCOME
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    payload = build_payload(args)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    json_path = args.output_dir / "definition_of_done_gap_ledger.json"
    csv_path = args.output_dir / "definition_of_done_gap_ledger.csv"
    md_path = args.output_dir / "definition_of_done_gap_ledger.md"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_csv(csv_path, payload["rows"])
    write_markdown(md_path, payload)
    print(
        "Wrote Gourbin Definition-of-Done gap ledger; "
        f"status={payload['status']} open={payload['open_gap_count']} "
        f"closed={payload['closed_gap_count']} final="
        f"{payload['final_validated_run_count']}/{payload['final_run_count']}"
    )


if __name__ == "__main__":
    main()
