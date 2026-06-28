#!/usr/bin/env python3
"""Classify Gourbin self-field collapse from native WarpX/AMReX diagnostics."""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from typing import Any

from gourbin_final_selector import DEFAULT_SELECTOR, expected_case_ids, load_selected_physics


THRESHOLD_REAL_ELECTRONS = 1.0e17
VALID_FINAL_TRANSPORT_TABLE_CLASSES = {
    "rrea_per_particle_mc_pic_photon_feedback",
}
LOCAL_FIELD_METRIC_PRIORITY = [
    "field_fraction_mean_0_400m_r42m",
    "field_fraction_mean_0_400m_r100m",
    "field_fraction_sigma_weighted_0_400m_r42m",
    "field_fraction_sigma_weighted_0_400m_r100m",
    "field_fraction_ne_low_weighted_0_400m_r42m",
    "field_fraction_ne_low_weighted_0_400m_r100m",
    "field_fraction_top1pct_sigma_0_400m_r100m",
    "field_fraction_top1pct_ne_low_0_400m_r100m",
]


def read_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def as_float(row: dict[str, str], *names: str, default: float = math.nan) -> float:
    for name in names:
        value = row.get(name)
        if value not in (None, ""):
            try:
                return float(value)
            except ValueError:
                pass
    return default


def finite_float(row: dict[str, str], name: str) -> float | None:
    value = as_float(row, name, default=math.nan)
    if math.isfinite(value):
        return value
    return None


def load_provenance(case_dir: Path) -> dict[str, Any]:
    for path in [
        case_dir / "run_provenance.json",
        case_dir / "gourbin_output" / "run_provenance.json",
    ]:
        if path.exists():
            return json.loads(path.read_text(encoding="utf-8"))
    return {}


def select_local_field_metric(row: dict[str, str]) -> tuple[str, float]:
    candidates: list[tuple[str, float]] = []
    for name in LOCAL_FIELD_METRIC_PRIORITY:
        value = finite_float(row, name)
        if value is not None:
            candidates.append((name, value))
    if candidates:
        return min(candidates, key=lambda item: item[1])
    fallback = as_float(
        row,
        "global_field_fraction_mean_0_400m",
        "field_fraction_mean_0_400m",
        "mean_acceleration_field_fraction",
        "mean_field_fraction",
    )
    return ("field_fraction_mean_0_400m_global_fallback", fallback)


def classify_row(row: dict[str, str]) -> tuple[str, dict[str, float]]:
    table_class = row.get("transport_table_class", "")
    debug_fixed = as_float(row, "debug_fixed_source_active", default=0.0)
    test_mode = as_float(row, "transport_test_mode_active", default=0.0)
    manifest_sha = row.get("manifest_sha256") or row.get("table_manifest_sha256", "")
    n_inst = as_float(row, "N_inst_e_real", "n_inst_e_real")
    global_mean_field = as_float(
        row,
        "global_field_fraction_mean_0_400m",
        "field_fraction_mean_0_400m",
        "mean_acceleration_field_fraction",
        "mean_field_fraction",
    )
    min_field = as_float(
        row,
        "field_fraction_min_0_400m",
        "min_acceleration_field_fraction",
        "min_field_fraction",
    )
    p10_field = as_float(
        row,
        "field_fraction_p10_0_400m",
        default=math.nan,
    )
    selected_field_metric_name, selected_field = select_local_field_metric(row)
    r42_mean = as_float(row, "field_fraction_mean_0_400m_r42m", default=math.nan)
    r100_mean = as_float(row, "field_fraction_mean_0_400m_r100m", default=math.nan)
    sigma_weighted_r100 = as_float(
        row,
        "field_fraction_sigma_weighted_0_400m_r100m",
        default=math.nan,
    )
    ne_weighted_r100 = as_float(
        row,
        "field_fraction_ne_low_weighted_0_400m_r100m",
        default=math.nan,
    )
    below_half = as_float(
        row,
        "fraction_acceleration_volume_below_half_field",
        "fraction_acceleration_cells_below_50pct_field",
        default=0.0,
    )
    max_sigma = as_float(row, "max_sigma", "max_conductivity_s_per_m", default=0.0)
    max_ne_low = as_float(row, "max_ne_low", default=0.0)
    poisson = as_float(row, "poisson_replaced_count", default=0.0)
    transport = as_float(row, "transport_ionization_weight", default=0.0)
    low_secondaries = as_float(row, "transport_low_secondary_weight", default=0.0)
    kinetic_secondaries = as_float(row, "transport_kinetic_secondary_weight", default=0.0)
    photon_weight = as_float(row, "photon_created_weight", "total_bremsstrahlung_photons", default=0.0)
    photon_interaction_weight = as_float(row, "photon_interaction_weight", default=0.0)
    photon_seeded_electron_weight = as_float(row, "photon_seeded_electron_weight", default=0.0)
    photon_feedback = as_float(row, "photon_feedback_enabled", default=0.0)
    positron_transport = as_float(row, "positron_transport_enabled", default=0.0)
    cumulative = as_float(row, "N_cumulative_e_created", default=math.nan)
    step = as_float(row, "step", "iteration", default=math.nan)
    time_s = as_float(row, "time_s", "time", default=math.nan)

    metrics = {
        "step": step,
        "time_s": time_s,
        "N_inst_e_real": n_inst,
        "field_fraction_mean_0_400m": global_mean_field,
        "selected_local_field_fraction": selected_field,
        "field_fraction_mean_0_400m_r42m": r42_mean,
        "field_fraction_mean_0_400m_r100m": r100_mean,
        "field_fraction_sigma_weighted_0_400m_r100m": sigma_weighted_r100,
        "field_fraction_ne_low_weighted_0_400m_r100m": ne_weighted_r100,
        "field_fraction_min_0_400m": min_field,
        "field_fraction_p10_0_400m": p10_field,
        "fraction_acceleration_volume_below_half_field": below_half,
        "N_cumulative_e_created": cumulative,
        "max_sigma": max_sigma,
        "max_ne_low": max_ne_low,
        "poisson_replaced_count": poisson,
        "transport_ionization_weight": transport,
        "transport_low_secondary_weight": low_secondaries,
        "transport_kinetic_secondary_weight": kinetic_secondaries,
        "photon_created_weight": photon_weight,
        "photon_interaction_weight": photon_interaction_weight,
        "photon_seeded_electron_weight": photon_seeded_electron_weight,
    }

    metrics["selected_local_field_metric"] = selected_field_metric_name  # type: ignore[assignment]

    if any(math.isnan(metrics[name]) for name in ["N_inst_e_real", "selected_local_field_fraction"]):
        return "invalid_run", metrics
    if table_class not in VALID_FINAL_TRANSPORT_TABLE_CLASSES:
        return "invalid_run", metrics
    if debug_fixed != 0.0 or test_mode != 0.0 or not manifest_sha:
        return "invalid_run", metrics
    if poisson <= 0.0 or transport <= 0.0:
        return "invalid_run", metrics
    if table_class == "rrea_per_particle_mc_pic_photon_feedback":
        if photon_feedback != 1.0 or positron_transport != 1.0:
            return "invalid_run", metrics
    if n_inst < THRESHOLD_REAL_ELECTRONS:
        return "threshold_not_reached", metrics
    if selected_field <= 0.5:
        return "strong_self_field_collapse", metrics
    if selected_field > 0.5 and p10_field <= 0.5:
        return "localized_self_field_collapse", metrics
    if 0.5 < selected_field <= 0.9:
        return "partial_self_field_quench", metrics
    if selected_field > 0.9 and p10_field > 0.5:
        return "no_self_field_collapse_at_1e17", metrics
    if max_sigma > 0.0 or min_field < 0.9 or below_half > 0.0:
        return "partial_self_field_quench", metrics
    return "no_self_field_collapse_at_1e17", metrics


STRICT_ZERO_COLUMNS = [
    "debug_fixed_source_active",
    "transport_test_mode_active",
    "debug_disable_transport_active",
    "debug_disable_diagnostics_active",
    "debug_skip_poisson_solve_active",
    "debug_disable_field_copyback_active",
    "debug_disable_checkpoint_active",
    "force_field_adapters_active",
    "cloud_current_closure_active",
    "debug_uniform_ne_low_m3_active",
    "strict_transport_abort",
]


def strict_final_issues(
    *,
    case_id: str,
    row: dict[str, str],
    provenance: dict[str, Any],
    selector: dict[str, Any],
    expected_source_commit: str | None,
    expected_executable_sha256: str | None,
    expected_template_manifest_sha256: str | None,
    expected_slurm_family: str | None,
) -> list[str]:
    issues: list[str] = []
    selected_sha = str(selector["interaction_table_manifest_sha256"])
    required_columns = [str(name) for name in selector.get("required_diagnostic_columns", [])]
    for column in required_columns:
        if column not in row:
            issues.append(f"missing_required_column:{column}")
    if case_id not in expected_case_ids(selector):
        issues.append(f"unexpected_case_id:{case_id}")
    if (row.get("table_manifest_sha256") or row.get("manifest_sha256")) != selected_sha:
        issues.append("row_manifest_sha_mismatch")
    if row.get("transport_table_class") != selector.get("table_class"):
        issues.append("row_table_class_mismatch")
    if as_float(row, "photon_feedback_enabled", default=math.nan) != 1.0:
        issues.append("row_photon_feedback_not_enabled")
    if as_float(row, "positron_transport_enabled", default=math.nan) != 1.0:
        issues.append("row_positron_transport_not_enabled")
    for column in STRICT_ZERO_COLUMNS:
        if column in row and as_float(row, column, default=math.nan) != 0.0:
            issues.append(f"row_strict_zero_violation:{column}")
    if as_float(row, "poisson_replaced_count", default=0.0) <= 0.0:
        issues.append("row_poisson_replacement_missing")
    if as_float(row, "transport_ionization_weight", default=0.0) <= 0.0:
        issues.append("row_transport_missing")
    if as_float(row, "transport_optical_depth_violation_count", default=math.nan) != 0.0:
        issues.append("row_optical_depth_guard_violation")
    guard_fraction = as_float(row, "max_table_energy_guard_fraction", default=math.nan)
    allowed_guard_fraction = float(selector.get("transport_guards", {}).get("table_energy_guard_fraction", 0.9))
    if not math.isfinite(guard_fraction) or guard_fraction > allowed_guard_fraction:
        issues.append("row_table_energy_guard_violation")
    if not provenance:
        issues.append("provenance_missing")
        return issues
    required_provenance = [str(name) for name in selector.get("required_provenance_fields", [])]
    for field in required_provenance:
        if field not in provenance or provenance.get(field) in (None, ""):
            issues.append(f"missing_required_provenance:{field}")
    if str(provenance.get("case_id", "")) != case_id:
        issues.append("provenance_case_id_mismatch")
    if provenance.get("selected_physics_manifest_sha256") != selector.get("_selector_sha256"):
        issues.append("provenance_selector_sha_mismatch")
    if provenance.get("table_manifest_sha256") != selected_sha:
        issues.append("provenance_table_sha_mismatch")
    if provenance.get("table_class") != selector.get("table_class"):
        issues.append("provenance_table_class_mismatch")
    if provenance.get("transport_model") != selector.get("transport_model"):
        issues.append("provenance_transport_model_mismatch")
    if expected_source_commit and provenance.get("source_commit") != expected_source_commit:
        issues.append("provenance_source_commit_mismatch")
    if expected_executable_sha256 and provenance.get("executable_sha256") != expected_executable_sha256:
        issues.append("provenance_executable_sha_mismatch")
    if expected_template_manifest_sha256 and provenance.get("template_manifest_sha256") != expected_template_manifest_sha256:
        issues.append("provenance_template_manifest_sha_mismatch")
    if expected_slurm_family and provenance.get("slurm_array_family") != expected_slurm_family:
        issues.append("provenance_slurm_family_mismatch")
    return issues


def analyze_case(
    case_dir: Path,
    *,
    selector: dict[str, Any] | None = None,
    strict_final: bool = False,
    expected_source_commit: str | None = None,
    expected_executable_sha256: str | None = None,
    expected_template_manifest_sha256: str | None = None,
    expected_slurm_family: str | None = None,
) -> dict[str, Any]:
    reduced = case_dir / "gourbin_reduced.csv"
    if not reduced.exists():
        reduced = case_dir / "gourbin_output" / "gourbin_reduced.csv"
    if not reduced.exists():
        return {
            "case_id": case_dir.name,
            "classification": "invalid_run",
            "error": "missing_gourbin_reduced_csv",
        }

    rows = read_rows(reduced)
    if not rows:
        return {
            "case_id": case_dir.name,
            "classification": "invalid_run",
            "error": "empty_gourbin_reduced_csv",
        }

    threshold_row = next(
        (
            row for row in rows
            if as_float(row, "N_inst_e_real", "n_inst_e_real", default=-1.0)
            >= THRESHOLD_REAL_ELECTRONS
        ),
        None,
    )
    best_row = max(
        rows,
        key=lambda row: as_float(row, "N_inst_e_real", "n_inst_e_real", default=-1.0),
    )
    classification_row = threshold_row if threshold_row is not None else best_row
    classification, metrics = classify_row(classification_row)
    final_row = rows[-1]
    final_classification, final_metrics = classify_row(final_row)
    if (
        classification != "invalid_run"
        and classification != "threshold_not_reached"
        and classification_row.get("transport_table_class") == "rrea_per_particle_mc_pic_photon_feedback"
    ):
        max_photon_created = max(
            as_float(row, "photon_created_weight", "total_bremsstrahlung_photons", default=0.0)
            for row in rows
        )
        max_photon_interaction = max(
            as_float(row, "photon_interaction_weight", default=0.0)
            for row in rows
        )
        max_photon_seeded = max(
            as_float(row, "photon_seeded_electron_weight", default=0.0)
            for row in rows
        )
        if max_photon_created <= 0.0 or max_photon_interaction <= 0.0 or max_photon_seeded <= 0.0:
            classification = "invalid_run"
            metrics["photon_created_weight"] = max_photon_created
            metrics["photon_interaction_weight"] = max_photon_interaction
            metrics["photon_seeded_electron_weight"] = max_photon_seeded
    provenance = load_provenance(case_dir)
    strict_issues: list[str] = []
    if strict_final:
        if selector is None:
            raise ValueError("strict_final requires selector")
        strict_issues = strict_final_issues(
            case_id=case_dir.name,
            row=classification_row,
            provenance=provenance,
            selector=selector,
            expected_source_commit=expected_source_commit,
            expected_executable_sha256=expected_executable_sha256,
            expected_template_manifest_sha256=expected_template_manifest_sha256,
            expected_slurm_family=expected_slurm_family,
        )
        if strict_issues:
            classification = "invalid_run"
    return {
        "case_id": case_dir.name,
        "classification": classification,
        "final_classification": final_classification,
        "threshold_crossed": threshold_row is not None,
        "threshold_step": metrics.get("step") if threshold_row is not None else "",
        "threshold_time_s": metrics.get("time_s") if threshold_row is not None else "",
        "reduced_csv": str(reduced),
        "row_count": len(rows),
        "threshold_row": metrics if threshold_row is not None else {},
        "max_threshold_row": metrics,
        "final_row": final_metrics,
        "table_manifest_sha256": classification_row.get("table_manifest_sha256", ""),
        "strict_final_issues": strict_issues,
        "provenance": {
            key: provenance.get(key, "")
            for key in [
                "source_commit",
                "executable_sha256",
                "template_manifest_sha256",
                "table_manifest_sha256",
                "selected_physics_manifest_sha256",
                "slurm_job_id",
                "slurm_array_job_id",
                "slurm_array_family",
                "run_scope",
            ]
        },
    }


def discover_case_dirs(root: Path) -> list[Path]:
    if (root / "gourbin_reduced.csv").exists() or (root / "gourbin_output" / "gourbin_reduced.csv").exists():
        return [root]
    return sorted(
        path for path in root.iterdir()
        if path.is_dir()
        and (
            (path / "gourbin_reduced.csv").exists()
            or (path / "gourbin_output" / "gourbin_reduced.csv").exists()
        )
    )


def write_outputs(results: list[dict[str, Any]], output_dir: Path) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    summary = {
        "status": "passed" if results and all(r.get("classification") != "invalid_run" for r in results) else "failed",
        "threshold_real_electrons": THRESHOLD_REAL_ELECTRONS,
        "case_count": len(results),
        "classifications": results,
    }
    (output_dir / "self_field_collapse_analysis.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )

    columns = [
        "case_id",
        "classification",
        "final_classification",
        "N_inst_e_real",
        "selected_local_field_metric",
        "selected_local_field_fraction",
        "field_fraction_mean_0_400m",
        "field_fraction_mean_0_400m_r42m",
        "field_fraction_mean_0_400m_r100m",
        "field_fraction_sigma_weighted_0_400m_r100m",
        "field_fraction_ne_low_weighted_0_400m_r100m",
        "field_fraction_min_0_400m",
        "field_fraction_p10_0_400m",
        "N_cumulative_e_created",
        "fraction_acceleration_volume_below_half_field",
        "max_sigma",
        "max_ne_low",
        "poisson_replaced_count",
        "transport_ionization_weight",
        "transport_low_secondary_weight",
        "transport_kinetic_secondary_weight",
        "photon_created_weight",
        "photon_interaction_weight",
        "photon_seeded_electron_weight",
        "manifest_sha256",
        "table_manifest_sha256",
        "source_commit",
        "executable_sha256",
        "template_manifest_sha256",
        "selected_physics_manifest_sha256",
        "slurm_array_job_id",
        "slurm_array_family",
        "strict_final_issues",
    ]
    with (output_dir / "self_field_collapse_analysis.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        for result in results:
            row = {
                "case_id": result.get("case_id", ""),
                "classification": result.get("classification", ""),
                "final_classification": result.get("final_classification", ""),
                "manifest_sha256": result.get("table_manifest_sha256", ""),
                "table_manifest_sha256": result.get("table_manifest_sha256", ""),
                "strict_final_issues": ";".join(result.get("strict_final_issues", [])),
            }
            row.update(result.get("max_threshold_row", {}))
            row.update(result.get("provenance", {}))
            writer.writerow({key: row.get(key, "") for key in columns})

    lines = [
        "# Gourbin Self-Field Collapse Analysis",
        "",
        f"Status: {summary['status']}.",
        f"Threshold: `{THRESHOLD_REAL_ELECTRONS:.3e}` real electrons.",
        "Primary collapse metric: lowest available local/channel field fraction; "
        "the legacy full-radius mean is used only as a fallback.",
        "",
        "| Case | Classification | N_inst_e_real | Selected metric | Selected field fraction | Global mean field fraction |",
        "| --- | --- | ---: | --- | ---: | ---: |",
    ]
    for result in results:
        metrics = result.get("max_threshold_row", {})
        lines.append(
            "| `{}` | `{}` | `{:.6g}` | `{}` | `{:.6g}` | `{:.6g}` |".format(
                result.get("case_id", ""),
                result.get("classification", ""),
                float(metrics.get("N_inst_e_real", math.nan)),
                metrics.get("selected_local_field_metric", ""),
                float(metrics.get("selected_local_field_fraction", math.nan)),
                float(metrics.get("field_fraction_mean_0_400m", math.nan)),
            )
        )
    lines.append("")
    (output_dir / "self_field_collapse_analysis.md").write_text("\n".join(lines), encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_root", type=Path)
    parser.add_argument("--output-dir", type=Path, default=None)
    parser.add_argument("--selected-physics-manifest", type=Path, default=DEFAULT_SELECTOR)
    parser.add_argument("--strict-final", action="store_true")
    parser.add_argument("--expected-source-commit", default=None)
    parser.add_argument("--expected-executable-sha256", default=None)
    parser.add_argument("--expected-template-manifest-sha256", default=None)
    parser.add_argument("--expected-slurm-family", default=None)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    selector = load_selected_physics(args.selected_physics_manifest)
    case_dirs = discover_case_dirs(args.run_root)
    results = [
        analyze_case(
            case_dir,
            selector=selector,
            strict_final=args.strict_final,
            expected_source_commit=args.expected_source_commit,
            expected_executable_sha256=args.expected_executable_sha256,
            expected_template_manifest_sha256=args.expected_template_manifest_sha256,
            expected_slurm_family=args.expected_slurm_family,
        )
        for case_dir in case_dirs
    ]
    output_dir = args.output_dir or (args.run_root / "self_field_analysis")
    write_outputs(results, output_dir)
    print(f"analyzed {len(results)} cases into {output_dir}")
    if not results or any(result.get("classification") == "invalid_run" for result in results):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
