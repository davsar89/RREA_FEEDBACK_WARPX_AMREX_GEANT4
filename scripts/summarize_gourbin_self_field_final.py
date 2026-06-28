#!/usr/bin/env python3
"""Summarize nine-case Gourbin self-field-collapse evidence."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

from gourbin_final_selector import DEFAULT_SELECTOR, expected_case_ids, load_selected_physics


VALID_FINAL_CLASSES = {
    "strong_self_field_collapse",
    "localized_self_field_collapse",
    "partial_self_field_quench",
    "no_self_field_collapse_at_1e17",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("analysis_json", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--output-csv", type=Path, default=None)
    parser.add_argument("--output-json", type=Path, default=None)
    parser.add_argument("--selected-physics-manifest", type=Path, default=DEFAULT_SELECTOR)
    parser.add_argument("--strict-final", action="store_true")
    return parser.parse_args()


def unique_nonempty(results: list[dict[str, object]], key: str) -> set[str]:
    values: set[str] = set()
    for result in results:
        provenance = result.get("provenance", {})
        if isinstance(provenance, dict):
            value = provenance.get(key, "")
        else:
            value = ""
        if value not in (None, ""):
            values.add(str(value))
    return values


def strict_summary_issues(results: list[dict[str, object]], selector: dict[str, object]) -> list[str]:
    issues: list[str] = []
    expected = expected_case_ids(selector)
    seen = [str(result.get("case_id", "")) for result in results]
    if sorted(seen) != sorted(expected):
        issues.append(f"case_set_mismatch:{seen}")
    for case_id in expected:
        if seen.count(case_id) != 1:
            issues.append(f"case_duplicate_or_missing:{case_id}:{seen.count(case_id)}")
    if any(result.get("classification") == "invalid_run" for result in results):
        issues.append("invalid_run_present")
    for result in results:
        if result.get("strict_final_issues"):
            issues.append(f"case_strict_issues:{result.get('case_id')}")
    for key in [
        "source_commit",
        "executable_sha256",
        "template_manifest_sha256",
        "table_manifest_sha256",
        "slurm_array_family",
    ]:
        values = unique_nonempty(results, key)
        if len(values) != 1:
            issues.append(f"mixed_or_missing_{key}:{sorted(values)}")
    table_sha = unique_nonempty(results, "table_manifest_sha256")
    if table_sha and next(iter(table_sha)) != selector.get("interaction_table_manifest_sha256"):
        issues.append("table_manifest_sha_not_selected")
    return issues


def main() -> None:
    args = parse_args()
    selector = load_selected_physics(args.selected_physics_manifest)
    payload = json.loads(args.analysis_json.read_text(encoding="utf-8"))
    results = payload.get("classifications", [])
    counts: dict[str, int] = {}
    for result in results:
        cls = str(result.get("classification", "invalid_run"))
        counts[cls] = counts.get(cls, 0) + 1

    strict_issues = strict_summary_issues(results, selector) if args.strict_final else []
    all_nine = len(results) == 9
    invalid = counts.get("invalid_run", 0)
    final_status = (
        "passed"
        if all_nine and invalid == 0 and not strict_issues
        else "blocked"
    )

    lines = [
        "# Gourbin Self-Field Collapse 1e17 Final Report",
        "",
        f"v3 final analysis status: {final_status}.",
        f"Selected table manifest SHA-256: `{selector['interaction_table_manifest_sha256']}`.",
        "",
        "## Decision",
        "",
    ]
    if final_status == "passed":
        if counts.get("strong_self_field_collapse", 0) or counts.get("localized_self_field_collapse", 0):
            decision = "Self-field collapse emerges at or before the 1e17 real-electron threshold in at least one case."
        elif counts.get("partial_self_field_quench", 0):
            decision = "A partial self-field quench emerges near the 1e17 real-electron threshold."
        elif counts.get("threshold_not_reached", 0) == len(results):
            decision = "The 1e17 real-electron threshold is not reached in the completed final runs."
        else:
            decision = "No self-field collapse is observed at the 1e17 real-electron threshold in the completed final runs."
    else:
        decision = "No final decision: nine-case production evidence is incomplete or invalid."
    lines.append(decision)
    lines.extend(
        [
            "",
            "## Classification Counts",
            "",
            "| Classification | Count |",
            "| --- | ---: |",
        ]
    )
    for name in [
        "strong_self_field_collapse",
        "localized_self_field_collapse",
        "partial_self_field_quench",
        "no_self_field_collapse_at_1e17",
        "threshold_not_reached",
        "invalid_run",
    ]:
        lines.append(f"| `{name}` | {counts.get(name, 0)} |")
    lines.extend(
        [
            "",
            "## Strict Final Gates",
            "",
            "| Gate | Status |",
            "| --- | --- |",
            f"| Exact selected case set | `{'passed' if not any(issue.startswith('case_') for issue in strict_issues) else 'blocked'}` |",
            f"| One source commit/executable/template/table/slurm family | `{'passed' if not any(issue.startswith('mixed_or_missing') for issue in strict_issues) else 'blocked'}` |",
            f"| No invalid or stale runs | `{'passed' if invalid == 0 and not any(issue.startswith('case_strict') for issue in strict_issues) else 'blocked'}` |",
            "",
            "Strict issues:",
            "",
        ]
    )
    if strict_issues:
        for issue in strict_issues:
            lines.append(f"- `{issue}`")
    else:
        lines.append("- `none`")
    lines.extend(
        [
            "",
            "## Cases",
            "",
            "| Case | Classification | N_inst_e_real | Selected local metric | Selected field fraction | Global mean field fraction | Manifest SHA |",
            "| --- | --- | ---: | --- | ---: | ---: | --- |",
        ]
    )
    rows: list[dict[str, object]] = []
    for result in results:
        metrics = result.get("threshold_row") or result.get("max_threshold_row", {})
        row = {
            "case_id": result.get("case_id", ""),
            "classification": result.get("classification", ""),
            "threshold_crossed": result.get("threshold_crossed", ""),
            "threshold_time_s": result.get("threshold_time_s", ""),
            "threshold_step": result.get("threshold_step", ""),
            "N_inst_e_real": metrics.get("N_inst_e_real", ""),
            "selected_local_field_metric": metrics.get("selected_local_field_metric", ""),
            "selected_local_field_fraction": metrics.get("selected_local_field_fraction", ""),
            "field_fraction_mean_0_400m": metrics.get("field_fraction_mean_0_400m", ""),
            "field_fraction_min_0_400m": metrics.get("field_fraction_min_0_400m", ""),
            "field_fraction_p10_0_400m": metrics.get("field_fraction_p10_0_400m", ""),
            "table_manifest_sha256": result.get("table_manifest_sha256", ""),
            "reduced_csv": result.get("reduced_csv", ""),
        }
        rows.append(row)
        lines.append(
            f"| `{row['case_id']}` | `{row['classification']}` | "
            f"`{float(row['N_inst_e_real']):.6g}` | "
            f"`{row['selected_local_field_metric']}` | "
            f"`{float(row['selected_local_field_fraction']):.6g}` | "
            f"`{float(row['field_fraction_mean_0_400m']):.6g}` | "
            f"`{row['table_manifest_sha256']}` |"
        )
    lines.append("")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text("\n".join(lines), encoding="utf-8")
    print(f"wrote {args.output}")
    summary = {
        "status": final_status,
        "n_cases": len(results),
        "classification_counts": counts,
        "strict_final_issues": strict_issues,
        "selected_physics_manifest": selector["_selector_path"],
        "selected_table_manifest_sha256": selector["interaction_table_manifest_sha256"],
        "rows": rows,
    }
    if args.output_json is not None:
        args.output_json.parent.mkdir(parents=True, exist_ok=True)
        args.output_json.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
        print(f"wrote {args.output_json}")
    if args.output_csv is not None:
        args.output_csv.parent.mkdir(parents=True, exist_ok=True)
        with args.output_csv.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
            writer.writeheader()
            writer.writerows(rows)
        print(f"wrote {args.output_csv}")
    if final_status != "passed":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
