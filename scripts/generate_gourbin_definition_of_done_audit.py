"""Audit the Gourbin reproduction plan Definition of Done.

This is a RAM-safe evidence ledger.  It reads existing JSON/Markdown/PNG/CSV
artifacts and writes a strict item-by-item audit of section 10 in
``docs/legacy_nonfinal/early_reproduction_plans/GOURBIN_2024_REPRODUCTION_PLAN.md``.
It does not launch WarpX, allocate
simulation arrays, write final-solver provenance, or promote runs.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT_DIR = ROOT / "runs_gourbin_2024"
DEFAULT_SOURCE_METADATA = ROOT / "data" / "gourbin_2024" / "source_metadata.json"
DEFAULT_TARGETS = ROOT / "data" / "gourbin_2024" / "figure_targets.json"
DEFAULT_TARGET_REPLOTS = ROOT / "results" / "gourbin_2024" / "target_replots"
DEFAULT_ANALYTIC_SUMMARY = ROOT / "results" / "gourbin_2024" / "analytic_summary.json"
DEFAULT_REQUIREMENTS = ROOT / "runs_gourbin_2024" / "research_solver_requirements.json"
DEFAULT_VALIDATION = ROOT / "runs_gourbin_2024" / "run_validation_report.json"
DEFAULT_OUTCOME = ROOT / "runs_gourbin_2024" / "independent_outcome_classification.json"
DEFAULT_REPORT = ROOT / "results" / "gourbin_2024" / "reproduction_report.md"
DEFAULT_CONVERGENCE = (
    ROOT / "results" / "gourbin_2024" / "convergence" / "convergence_group_summary.csv"
)
DEFAULT_FINAL_SOLVER_CONVERGENCE_PLAN = (
    ROOT / "runs_gourbin_2024" / "final_solver_convergence_plan.json"
)

STATUS_NOT_MET = "definition_of_done_not_met_final_runs_missing"
STATUS_COMPLETE = "definition_of_done_complete"
SCOPE = "definition_of_done_audit_only_not_final_promotion"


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


def read_text(path: Path) -> str:
    if not path.exists():
        return ""
    return path.read_text(encoding="utf-8")


def component_by_id(requirements: dict[str, Any], component_id: str) -> dict[str, Any]:
    for item in requirements.get("components", []):
        if item.get("component_id") == component_id:
            return item
    return {}


def file_count(path: Path, pattern: str) -> int:
    if not path.exists():
        return 0
    return len(list(path.glob(pattern)))


def bool_status(condition: bool, *, final_runs_missing: bool = False) -> str:
    if condition and final_runs_missing:
        return "prerequisite_satisfied_final_run_unverified"
    if condition:
        return "satisfied"
    return "not_satisfied"


def audit_items(args: argparse.Namespace) -> list[dict[str, Any]]:
    source = load_json(args.source_metadata)
    targets = load_json(args.targets)
    analytic = load_json(args.analytic_summary)
    requirements = load_json(args.requirements)
    validation = load_json(args.validation_report)
    outcome = load_json(args.outcome_classification)
    final_convergence_plan = load_json(args.final_solver_convergence_plan)
    report_text = read_text(args.reproduction_report).lower()

    source_files = source.get("files", [])
    md5_ok_count = len(
        [
            item
            for item in source_files
            if item.get("computed_md5")
            and item.get("computed_md5") == item.get("known_md5_from_plan")
        ]
    )
    replot_count = file_count(args.target_replots, "*.png")
    figure_targets_ok = (
        bool(targets.get("figure1_density_map"))
        and len(targets.get("figure2_density_profiles", [])) == 9
        and targets.get("figure3_time_series", {}).get("status") == "extracted"
        and len(targets.get("figure4_final_counts", [])) >= 2
    )
    final_validated = int(validation.get("validated_run_count", 0) or 0)
    final_run_count = int(validation.get("run_count", 0) or 0)
    final_runs_complete = final_validated == 9 and final_run_count == 9

    macro_policy_ok = requirements.get("macro_particle_policy_ok") is True
    low_energy_component = component_by_id(requirements, "low_energy_ion_fluid_fields")
    maxwell_component = component_by_id(requirements, "maxwell_relaxation")
    integrated_component = component_by_id(requirements, "integrated_research_transport_solver")
    convergence_component = component_by_id(requirements, "macro_particle_convergence")
    final_convergence_plan_component = component_by_id(
        requirements, "final_solver_convergence_plan"
    )

    target_gate_ready = any(
        item.get("metric_id") == "deliverable.final_run_paper_promotion_gate"
        and item.get("status") == "pass"
        for item in load_json(ROOT / "docs" / "GOURBIN_2024_VERIFICATION_REPORT.json").get(
            "metrics", []
        )
    )
    # The canonical report is Markdown-only in this workspace, so fall back to the
    # final validator fields when no JSON metric export exists.
    paper_target_and_convergence_ready = (
        bool(validation.get("paper_target_gate_ready"))
        and bool(validation.get("convergence_gate_ready"))
    ) or "deliverable.final_run_paper_promotion_gate" in report_text

    return [
        {
            "item_id": "source_data_extracted_and_replotted",
            "definition_of_done_text": "The author figure data have been extracted and replotted.",
            "status": bool_status(
                len(source_files) == 4 and md5_ok_count == 4 and figure_targets_ok and replot_count >= 5
            ),
            "required_for_completion": True,
            "evidence": [
                workspace_path(args.source_metadata),
                workspace_path(args.targets),
                workspace_path(args.target_replots),
            ],
            "observed": {
                "source_file_count": len(source_files),
                "md5_ok_count": md5_ok_count,
                "figure_targets_ok": figure_targets_ok,
                "target_replot_png_count": replot_count,
            },
        },
        {
            "item_id": "analytic_self_quench_saturation_scale",
            "definition_of_done_text": "The analytic self-quenching estimate reproduces the paper saturation scale.",
            "status": bool_status(
                abs(float(analytic.get("n_saturation_m3", 0.0)) - 1.0e15) / 1.0e15
                <= 0.05
                and abs(float(analytic.get("n_visible_quench_m3", 0.0)) - 1.0e14)
                / 1.0e14
                <= 0.05
                and float(analytic.get("radius_for_1e17_cap_m", 0.0)) > 0.0
            ),
            "required_for_completion": True,
            "evidence": [workspace_path(args.analytic_summary)],
            "observed": {
                "n_saturation_m3": analytic.get("n_saturation_m3"),
                "n_visible_quench_m3": analytic.get("n_visible_quench_m3"),
                "radius_for_1e17_cap_m": analytic.get("radius_for_1e17_cap_m"),
                "seed_weight_10k": analytic.get(
                    "strongest_case_seed_weight_for_max_macro_particles"
                ),
            },
        },
        {
            "item_id": "weighted_macro_particle_electrons_and_photons",
            "definition_of_done_text": "The simulation uses weighted macro-particle electrons and photons.",
            "status": bool_status(macro_policy_ok, final_runs_missing=not final_runs_complete),
            "required_for_completion": True,
            "evidence": [workspace_path(args.requirements)],
            "observed": {
                "macro_particle_policy_ok": macro_policy_ok,
                "final_validated_run_count": final_validated,
                "final_run_count": final_run_count,
            },
        },
        {
            "item_id": "low_energy_electrons_are_density_fluid",
            "definition_of_done_text": "Low-energy electrons are represented as density/fluid for field quenching.",
            "status": bool_status(
                low_energy_component.get("status") == "pass",
                final_runs_missing=not final_runs_complete,
            ),
            "required_for_completion": True,
            "evidence": [str(low_energy_component.get("evidence", ""))],
            "observed": {
                "component_status": low_energy_component.get("status", "missing"),
                "final_validated_run_count": final_validated,
            },
        },
        {
            "item_id": "self_consistent_conductivity_field_collapse",
            "definition_of_done_text": (
                "The electric field can collapse through self-consistent "
                "conductivity/current, not by manually reducing a fixed field."
            ),
            "status": bool_status(
                maxwell_component.get("status") == "pass"
                and integrated_component.get("status") == "pass",
                final_runs_missing=not final_runs_complete,
            ),
            "required_for_completion": True,
            "evidence": [
                str(maxwell_component.get("evidence", "")),
                str(integrated_component.get("evidence", "")),
            ],
            "observed": {
                "maxwell_relaxation_status": maxwell_component.get("status", "missing"),
                "integrated_solver_status": integrated_component.get(
                    "status", "missing"
                ),
                "final_validated_run_count": final_validated,
            },
        },
        {
            "item_id": "full_injection_rate_scan_reproduces_figures_1_to_4",
            "definition_of_done_text": (
                "The full injection-rate scan reproduces the qualitative and "
                "quantitative trends of Figures 1-4."
            ),
            "status": "satisfied" if final_runs_complete else "not_satisfied_final_runs_missing",
            "required_for_completion": True,
            "evidence": [
                workspace_path(args.validation_report),
                workspace_path(args.outcome_classification),
            ],
            "observed": {
                "validation_status": validation.get("status"),
                "validated_run_count": final_validated,
                "failed_run_count": validation.get("failed_run_count"),
                "paper_target_and_convergence_ready": paper_target_and_convergence_ready,
                "final_claim_decision_class": outcome.get("final_claim_decision_class"),
            },
        },
        {
            "item_id": "macro_particle_weight_convergence_not_artifact",
            "definition_of_done_text": (
                "Macro-particle weight convergence shows the result is not "
                "caused by the chosen statistical weight."
            ),
            "status": (
                "satisfied"
                if final_runs_complete and convergence_component.get("status") == "pass"
                else "not_satisfied_final_solver_convergence_missing"
            ),
            "required_for_completion": True,
            "evidence": [
                workspace_path(args.convergence_summary),
                str(convergence_component.get("evidence", "")),
                workspace_path(args.final_solver_convergence_plan),
                str(final_convergence_plan_component.get("evidence", "")),
            ],
            "observed": {
                "reduced_convergence_status": convergence_component.get(
                    "status", "missing"
                ),
                "final_solver_convergence_plan_status": final_convergence_plan.get(
                    "status", "missing"
                ),
                "final_solver_convergence_plan_component_status": (
                    final_convergence_plan_component.get("status", "missing")
                ),
                "planned_family_count": final_convergence_plan.get(
                    "family_count", "missing"
                ),
                "planned_variant_count": final_convergence_plan.get(
                    "variant_count", "missing"
                ),
                "required_case_variant_run_count": final_convergence_plan.get(
                    "required_case_variant_run_count", "missing"
                ),
                "reduced_evidence_is_final_solver_convergence": (
                    final_convergence_plan.get(
                        "reduced_evidence_is_final_solver_convergence", "missing"
                    )
                ),
                "final_validated_run_count": final_validated,
                "final_solver_convergence_proven": final_runs_complete,
            },
        },
        {
            "item_id": "final_report_classifies_reproduced_and_out_of_scope_claims",
            "definition_of_done_text": (
                "The final report states which paper claims were reproduced, "
                "qualitatively matched, or remain out of scope."
            ),
            "status": bool_status(
                args.reproduction_report.exists()
                and "final_claim_decision_class" in json.dumps(outcome)
                and "not complete" in report_text
            ),
            "required_for_completion": True,
            "evidence": [
                workspace_path(args.reproduction_report),
                workspace_path(args.outcome_classification),
            ],
            "observed": {
                "report_exists": args.reproduction_report.exists(),
                "final_claim_decision_class": outcome.get("final_claim_decision_class"),
                "report_states_not_complete": "not complete" in report_text,
            },
        },
    ]


def write_csv(path: Path, items: list[dict[str, Any]]) -> None:
    fieldnames = [
        "item_id",
        "status",
        "required_for_completion",
        "definition_of_done_text",
        "evidence",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for item in items:
            row = {field: item.get(field, "") for field in fieldnames}
            row["evidence"] = "; ".join(str(path) for path in item.get("evidence", []))
            writer.writerow(row)


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Definition Of Done Audit",
        "",
        "Generated by `scripts/generate_gourbin_definition_of_done_audit.py`.",
        "",
        "This audit maps section 10 of",
        "`docs/legacy_nonfinal/early_reproduction_plans/GOURBIN_2024_REPRODUCTION_PLAN.md`",
        "to current machine-readable evidence. It is strict: prerequisite",
        "evidence is not treated as completion of the final paper runs.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Satisfied items: `{payload['satisfied_item_count']}`.",
        f"- Partial items: `{payload['partial_item_count']}`.",
        f"- Unsatisfied items: `{payload['unsatisfied_item_count']}`.",
        f"- Final validated runs: `{payload['final_validated_run_count']}` of `{payload['final_run_count']}`.",
        "",
        "| Item | Status | Evidence |",
        "| --- | --- | --- |",
    ]
    for item in payload["items"]:
        evidence = "<br>".join(f"`{path}`" for path in item.get("evidence", []))
        lines.append(f"| `{item['item_id']}` | `{item['status']}` | {evidence} |")
    lines.extend(["", "## Remaining Completion Blockers", ""])
    lines.extend(f"- `{item}`" for item in payload["remaining_completion_blockers"])
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def build_payload(args: argparse.Namespace) -> dict[str, Any]:
    items = audit_items(args)
    satisfied = [
        item for item in items if str(item.get("status")) == "satisfied"
    ]
    partial = [
        item
        for item in items
        if str(item.get("status")).startswith("prerequisite_satisfied")
    ]
    unsatisfied = [
        item
        for item in items
        if item not in satisfied and item not in partial
    ]
    validation = load_json(args.validation_report)
    final_validated = int(validation.get("validated_run_count", 0) or 0)
    final_run_count = int(validation.get("run_count", 0) or 0)
    remaining = [
        item["item_id"]
        for item in items
        if str(item.get("status")) != "satisfied"
    ]
    complete = len(satisfied) == len(items) and final_validated == 9 and final_run_count == 9
    return {
        "description": "Strict Definition-of-Done audit for the Gourbin 2024 reproduction plan.",
        "generated_by": "scripts/generate_gourbin_definition_of_done_audit.py",
        "status": STATUS_COMPLETE if complete else STATUS_NOT_MET,
        "scope": SCOPE,
        "plan_path": (
            "docs\\legacy_nonfinal\\early_reproduction_plans\\"
            "GOURBIN_2024_REPRODUCTION_PLAN.md"
        ),
        "item_count": len(items),
        "satisfied_item_count": len(satisfied),
        "partial_item_count": len(partial),
        "unsatisfied_item_count": len(unsatisfied),
        "final_validated_run_count": final_validated,
        "final_run_count": final_run_count,
        "definition_of_done_complete": complete,
        "remaining_completion_blockers": remaining,
        "launch_allowed": False,
        "would_start_warpx": False,
        "would_allocate_simulation_arrays": False,
        "would_write_final_solver_provenance": False,
        "would_promote_manifest": False,
        "items": items,
    }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-metadata", type=Path, default=DEFAULT_SOURCE_METADATA)
    parser.add_argument("--targets", type=Path, default=DEFAULT_TARGETS)
    parser.add_argument("--target-replots", type=Path, default=DEFAULT_TARGET_REPLOTS)
    parser.add_argument("--analytic-summary", type=Path, default=DEFAULT_ANALYTIC_SUMMARY)
    parser.add_argument("--requirements", type=Path, default=DEFAULT_REQUIREMENTS)
    parser.add_argument("--validation-report", type=Path, default=DEFAULT_VALIDATION)
    parser.add_argument("--outcome-classification", type=Path, default=DEFAULT_OUTCOME)
    parser.add_argument("--reproduction-report", type=Path, default=DEFAULT_REPORT)
    parser.add_argument("--convergence-summary", type=Path, default=DEFAULT_CONVERGENCE)
    parser.add_argument(
        "--final-solver-convergence-plan",
        type=Path,
        default=DEFAULT_FINAL_SOLVER_CONVERGENCE_PLAN,
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    payload = build_payload(args)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    json_path = args.output_dir / "definition_of_done_audit.json"
    csv_path = args.output_dir / "definition_of_done_audit.csv"
    md_path = args.output_dir / "definition_of_done_audit.md"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_csv(csv_path, payload["items"])
    write_markdown(md_path, payload)
    print(
        "Wrote Gourbin Definition-of-Done audit; "
        f"status={payload['status']} satisfied={payload['satisfied_item_count']} "
        f"partial={payload['partial_item_count']} unsatisfied={payload['unsatisfied_item_count']}"
    )


if __name__ == "__main__":
    main()
