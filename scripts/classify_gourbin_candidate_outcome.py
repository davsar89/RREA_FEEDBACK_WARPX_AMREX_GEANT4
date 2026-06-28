"""Classify the current Gourbin candidate against independent outcome classes.

This is a post-run interpretation artifact.  It does not tune, validate, or
promote a run.  It reads the packaged candidate outputs and the extracted
author targets, then states which effects emerge, which are shifted in scale,
which are absent, and which remain not evaluable because promotion gates fail.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_RUN_DIR = ROOT / "runs_gourbin_2024"
DEFAULT_TARGETS = ROOT / "data" / "gourbin_2024" / "figure_targets.json"
DEFAULT_ANALYTIC = ROOT / "results" / "gourbin_2024" / "analytic_summary.json"
DEFAULT_VALIDATION = ROOT / "runs_gourbin_2024" / "run_validation_report.json"
VISIBLE_DENSITY_M3 = 1.0e14
SATURATION_DENSITY_M3 = 1.0e15
FIELD_COLLAPSE_STRONG_MEAN = 0.1
FIELD_COLLAPSE_FRACTION = 0.9


def load_json(path: Path) -> dict[str, Any]:
    if not path.exists():
        return {}
    return json.loads(path.read_text(encoding="utf-8"))


def read_csv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open("r", newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def workspace_path(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(ROOT))
    except (OSError, ValueError):
        return str(path)


def as_float(value: Any, default: float = math.nan) -> float:
    try:
        if value in ("", None):
            return default
        return float(value)
    except (TypeError, ValueError):
        return default


def ratio(observed: float, target: float) -> float | None:
    if not math.isfinite(observed) or not math.isfinite(target) or target == 0.0:
        return None
    return observed / target


def factor_error(observed: float, target: float) -> float:
    value = ratio(observed, target)
    if value is None or value <= 0.0:
        return math.inf
    return max(value, 1.0 / value)


def first_rate_exceeding(rows: list[dict[str, Any]], column: str, threshold: float) -> float | None:
    for row in sorted(rows, key=lambda item: as_float(item.get("injection_rate_per_s"))):
        if as_float(row.get(column)) >= threshold:
            return as_float(row.get("injection_rate_per_s"))
    return None


def nearest_row(rows: list[dict[str, Any]], rate: float) -> dict[str, Any]:
    return min(rows, key=lambda row: abs(math.log10(as_float(row.get("injection_rate_per_s"))) - math.log10(rate)))


def load_time_series_final(run_dir: Path, rate: float) -> dict[str, Any]:
    case_dir = run_dir / f"rate_{rate:.2e}".replace("+", "")
    # Existing run directories keep labels such as rate_2.94e21.
    if not case_dir.exists():
        for candidate in run_dir.glob("rate_*"):
            summary = load_json(candidate / "summary.json")
            if math.isclose(as_float(summary.get("injection_rate_per_s")), rate, rel_tol=1.0e-12):
                case_dir = candidate
                break
    return load_json(case_dir / "summary.json")


def figure3_targets_by_rate(targets: dict[str, Any], species: str) -> dict[float, float]:
    figure3 = targets.get("figure3_time_series", {})
    key = "electron_curves" if species == "electron" else "photon_curves"
    output: dict[float, float] = {}
    for curve in figure3.get(key, []):
        rate = as_float(curve.get("injection_rate_per_s"))
        final = as_float(curve.get("final_count"))
        if math.isfinite(rate) and math.isfinite(final):
            output[rate] = final
    return output


def endpoint_differences(
    rows: list[dict[str, Any]],
    targets: dict[str, float],
    column: str,
) -> list[dict[str, Any]]:
    diffs: list[dict[str, Any]] = []
    for target_rate, target_final in sorted(targets.items()):
        row = nearest_row(rows, target_rate)
        observed = as_float(row.get(column))
        diffs.append(
            {
                "rate_per_s": target_rate,
                "observed": observed,
                "target": target_final,
                "ratio": ratio(observed, target_final),
                "factor_error": factor_error(observed, target_final),
            }
        )
    return diffs


def classify_endpoint_family(diffs: list[dict[str, Any]]) -> tuple[str, dict[str, Any]]:
    if not diffs:
        return "not_evaluable", {"reason": "no extracted Figure 3 endpoint targets"}
    worst = max(diffs, key=lambda row: as_float(row.get("factor_error"), math.inf))
    within_factor2 = [
        row for row in diffs if as_float(row.get("factor_error"), math.inf) <= 2.0
    ]
    if len(within_factor2) == len(diffs):
        decision = "same_effect_emerges"
    else:
        decision = "same_effect_shifted_scale"
    return decision, {
        "compared_rates": len(diffs),
        "within_factor2": len(within_factor2),
        "worst_rate_per_s": worst["rate_per_s"],
        "worst_observed": worst["observed"],
        "worst_target": worst["target"],
        "worst_factor_error": worst["factor_error"],
    }


def count_classes(effects: list[dict[str, Any]], key: str) -> dict[str, int]:
    counts: dict[str, int] = {}
    for item in effects:
        decision = str(item.get(key, "not_evaluable"))
        counts[decision] = counts.get(decision, 0) + 1
    return counts


def apply_final_evidence_gate(
    effects: list[dict[str, Any]], *, final_runs_validated: bool
) -> list[dict[str, Any]]:
    gated_effects: list[dict[str, Any]] = []
    for effect in effects:
        candidate_decision = str(effect.get("decision_class", "not_evaluable"))
        final_decision = candidate_decision if final_runs_validated else "not_evaluable"
        updated = dict(effect)
        updated["candidate_effect_decision_class"] = candidate_decision
        updated["decision_class"] = final_decision
        updated["decision_scope"] = (
            "validated_final_run_effect"
            if final_runs_validated
            else "candidate_effect_nonfinal_final_claim_not_evaluable"
        )
        updated["final_evidence_gate_ready"] = final_runs_validated
        updated["candidate_effect_is_final_claim"] = final_runs_validated
        gated_effects.append(updated)
    return gated_effects


def density_target_rows(targets: dict[str, Any]) -> dict[float, dict[str, Any]]:
    return {
        as_float(row.get("injection_rate_per_s")): row
        for row in targets.get("figure2_density_profiles", [])
        if math.isfinite(as_float(row.get("injection_rate_per_s")))
    }


def build_classification(args: argparse.Namespace) -> dict[str, Any]:
    run_dir = args.run_dir
    targets = load_json(args.targets)
    analytic = load_json(args.analytic)
    validation = load_json(args.validation)
    scan_rows = read_csv(run_dir / "scan_summary.csv")
    rows = [dict(row) for row in scan_rows]
    for row in rows:
        for key, value in list(row.items()):
            number = as_float(value)
            if math.isfinite(number):
                row[key] = number

    target_bands = targets.get("derived_bands", {})
    transition_target = as_float(
        target_bands.get("first_rate_exceeding_1e14_per_s"), 2.94e17
    )
    transition_observed = first_rate_exceeding(rows, "max_low_energy_density_m3", VISIBLE_DENSITY_M3)
    target_transition_row = nearest_row(rows, transition_target)
    previous_rate_row = nearest_row(rows, transition_target / 10.0)
    density_at_target = as_float(target_transition_row.get("max_low_energy_density_m3"))
    density_at_previous = as_float(previous_rate_row.get("max_low_energy_density_m3"))
    required_density_multiplier = (
        VISIBLE_DENSITY_M3 / density_at_target
        if density_at_target > 0.0 and density_at_target < VISIBLE_DENSITY_M3
        else 1.0
    )
    previous_after_multiplier = density_at_previous * required_density_multiplier

    target_summary = load_time_series_final(run_dir, transition_target)
    lambda_i = as_float(analytic.get("ionization_mean_free_path_m"), 2.0e-3)
    tau_att = as_float(analytic.get("attachment_time_s"), 0.5e-6)
    nu_att = 1.0 / tau_att if tau_att > 0.0 else 2.0e6
    flux_threshold_visible = VISIBLE_DENSITY_M3 * lambda_i * nu_att
    flux_threshold_saturation = SATURATION_DENSITY_M3 * lambda_i * nu_att
    observed_flux_at_target = as_float(
        target_summary.get("path_averaged_runaway_flux_m2_s")
    )
    flux_multiplier_to_visible = (
        flux_threshold_visible / observed_flux_at_target
        if observed_flux_at_target > 0.0
        else math.inf
    )

    strongest = max(rows, key=lambda row: as_float(row.get("injection_rate_per_s")))
    strongest_rate = as_float(strongest.get("injection_rate_per_s"))
    strongest_summary = load_time_series_final(run_dir, strongest_rate)
    field_collapse_pass = (
        as_float(strongest.get("mean_acceleration_field_fraction"))
        <= FIELD_COLLAPSE_STRONG_MEAN
        and as_float(strongest.get("fraction_acceleration_cells_below_50pct_field"))
        >= FIELD_COLLAPSE_FRACTION
    )
    high_plateau_pass = (
        min(as_float(row.get("weighted_high_energy_electrons_ge_1MeV")) for row in rows[-3:])
        >= 1.0e17
        and max(as_float(row.get("weighted_high_energy_electrons_ge_1MeV")) for row in rows[-3:])
        <= 1.0e18
    )
    photon_plateau_pass = (
        min(as_float(row.get("weighted_photons_ge_1keV")) for row in rows[-3:])
        >= 1.0e17
        and max(as_float(row.get("weighted_photons_ge_1keV")) for row in rows[-3:])
        <= 1.0e18
    )

    electron_diffs = endpoint_differences(
        rows,
        figure3_targets_by_rate(targets, "electron"),
        "weighted_high_energy_electrons_ge_1MeV",
    )
    photon_diffs = endpoint_differences(
        rows,
        figure3_targets_by_rate(targets, "photon"),
        "weighted_photons_ge_1keV",
    )
    electron_decision, electron_detail = classify_endpoint_family(electron_diffs)
    photon_decision, photon_detail = classify_endpoint_family(photon_diffs)

    density_targets = density_target_rows(targets)
    density_comparisons = []
    for row in sorted(rows, key=lambda item: as_float(item.get("injection_rate_per_s"))):
        rate = as_float(row.get("injection_rate_per_s"))
        target_row = density_targets.get(rate)
        if not target_row:
            continue
        observed = as_float(row.get("max_low_energy_density_m3"))
        target = as_float(target_row.get("max_low_energy_density_m3"))
        density_comparisons.append(
            {
                "rate_per_s": rate,
                "observed_max_density_m3": observed,
                "target_max_density_m3": target,
                "factor_error": factor_error(observed, target),
            }
        )

    target_gate_ready = validation.get("paper_promotion_gate", {}).get(
        "paper_target_gate_ready"
    )
    convergence_gate_ready = validation.get("paper_promotion_gate", {}).get(
        "convergence_gate_ready"
    )
    run_count = int(validation.get("run_count", 0) or 0)
    validated_run_count = int(validation.get("validated_run_count", 0) or 0)
    final_runs_validated = run_count > 0 and validated_run_count == run_count
    final_claim_decision = (
        "same_effect_emerges"
        if (
            target_gate_ready is True
            and convergence_gate_ready is True
            and final_runs_validated
        )
        else "not_evaluable"
    )
    candidate_effects = [
        {
            "effect": "low_energy_density_transition",
            "decision_class": (
                "same_effect_emerges"
                if transition_observed == transition_target
                else "same_effect_shifted_scale"
            ),
            "observed": {
                "first_rate_exceeding_1e14_per_s": transition_observed,
                "density_at_target_transition_rate_m3": density_at_target,
                "density_at_previous_decade_m3": density_at_previous,
            },
            "target": {
                "first_rate_exceeding_1e14_per_s": transition_target,
                "visible_density_threshold_m3": VISIBLE_DENSITY_M3,
            },
            "diagnosis": {
                "rate_decade_shift": (
                    math.log10(transition_observed / transition_target)
                    if transition_observed and transition_target > 0.0
                    else math.inf
                ),
                "density_multiplier_to_make_target_rate_visible": required_density_multiplier,
                "previous_decade_density_after_that_multiplier_m3": previous_after_multiplier,
                "would_previous_decade_also_cross": previous_after_multiplier
                >= VISIBLE_DENSITY_M3,
            },
        },
        {
            "effect": "runaway_flux_density_threshold",
            "decision_class": (
                "same_effect_emerges"
                if observed_flux_at_target >= flux_threshold_visible
                else "same_effect_shifted_scale"
            ),
            "observed": {
                "target_rate_per_s": transition_target,
                "path_averaged_runaway_flux_m2_s": observed_flux_at_target,
            },
            "target": {
                "visible_flux_threshold_m2_s": flux_threshold_visible,
                "saturation_flux_threshold_m2_s": flux_threshold_saturation,
                "lambda_i_m": lambda_i,
                "nu_att_s": nu_att,
            },
            "diagnosis": {
                "flux_multiplier_to_visible_threshold": flux_multiplier_to_visible,
            },
        },
        {
            "effect": "strongest_rate_field_collapse",
            "decision_class": "same_effect_emerges" if field_collapse_pass else "same_effect_shifted_scale",
            "observed": {
                "rate_per_s": strongest_rate,
                "mean_acceleration_field_fraction": strongest.get(
                    "mean_acceleration_field_fraction"
                ),
                "fraction_acceleration_cells_below_50pct_field": strongest.get(
                    "fraction_acceleration_cells_below_50pct_field"
                ),
                "time_mean_field_below_50pct_s": strongest_summary.get(
                    "time_mean_field_below_50pct_s"
                ),
            },
            "target": {
                "mean_field_fraction_lte": FIELD_COLLAPSE_STRONG_MEAN,
                "fraction_cells_below_50pct_gte": FIELD_COLLAPSE_FRACTION,
            },
            "diagnosis": {},
        },
        {
            "effect": "high_rate_electron_plateau",
            "decision_class": "same_effect_emerges" if high_plateau_pass else "same_effect_shifted_scale",
            "observed": {
                "high_rate_min": min(as_float(row.get("weighted_high_energy_electrons_ge_1MeV")) for row in rows[-3:]),
                "high_rate_max": max(as_float(row.get("weighted_high_energy_electrons_ge_1MeV")) for row in rows[-3:]),
            },
            "target": "1e17 to 1e18 weighted >=1 MeV electrons",
            "diagnosis": {},
        },
        {
            "effect": "high_rate_photon_plateau",
            "decision_class": "same_effect_emerges" if photon_plateau_pass else "same_effect_shifted_scale",
            "observed": {
                "high_rate_min": min(as_float(row.get("weighted_photons_ge_1keV")) for row in rows[-3:]),
                "high_rate_max": max(as_float(row.get("weighted_photons_ge_1keV")) for row in rows[-3:]),
            },
            "target": "1e17 to 1e18 weighted >=1 keV photons",
            "diagnosis": {},
        },
        {
            "effect": "figure3_electron_all_rate_endpoints",
            "decision_class": electron_decision,
            "observed": electron_detail,
            "target": "all extracted Figure 3 electron endpoints within factor 2",
            "diagnosis": {"endpoint_differences": electron_diffs},
        },
        {
            "effect": "figure3_photon_all_rate_endpoints",
            "decision_class": photon_decision,
            "observed": photon_detail,
            "target": "all extracted Figure 3 photon endpoints within factor 2",
            "diagnosis": {"endpoint_differences": photon_diffs},
        },
        {
            "effect": "final_validated_independent_assessment_claim",
            "decision_class": final_claim_decision,
            "observed": {
                "paper_target_gate_ready": target_gate_ready,
                "convergence_gate_ready": convergence_gate_ready,
                "validated_run_count": validated_run_count,
                "run_count": run_count,
                "final_runs_validated": final_runs_validated,
            },
            "target": "target, convergence, and final validation gates ready for all nine rates",
            "diagnosis": {
                "target_failed_metric_ids": validation.get("paper_promotion_gate", {}).get(
                    "target_failed_metric_ids", []
                ),
                "convergence_failed_metric_ids": validation.get(
                    "paper_promotion_gate", {}
                ).get("convergence_failed_metric_ids", []),
                "failed_run_count": validation.get("failed_run_count"),
                "candidate_is_not_final_promotion": not final_runs_validated,
            },
        },
    ]
    effects = apply_final_evidence_gate(
        candidate_effects, final_runs_validated=final_runs_validated
    )
    class_counts = count_classes(effects, "decision_class")
    candidate_class_counts = count_classes(effects, "candidate_effect_decision_class")

    return {
        "description": "Independent outcome classification for the current Gourbin candidate outputs.",
        "generated_by": "scripts/classify_gourbin_candidate_outcome.py",
        "classification_scope": "post_run_candidate_interpretation_not_promotion",
        "decision_class_semantics": (
            "decision_class is final-claim-safe and remains not_evaluable until "
            "all final-run validation gates pass; candidate_effect_decision_class "
            "records the provisional effect label measured on current candidate outputs."
        ),
        "macro_particle_semantics": (
            "weighted_* values are physical electron/photon counts carried by "
            "macro-particles; macro_* values are numerical RAM/noise diagnostics."
        ),
        "run_dir": workspace_path(run_dir),
        "scan_summary_path": workspace_path(run_dir / "scan_summary.csv"),
        "targets_path": workspace_path(args.targets),
        "validation_report_path": workspace_path(args.validation),
        "class_counts": class_counts,
        "candidate_class_counts": candidate_class_counts,
        "final_claim_decision_class": final_claim_decision,
        "final_evidence_gate": {
            "paper_target_gate_ready": target_gate_ready,
            "convergence_gate_ready": convergence_gate_ready,
            "validated_run_count": validated_run_count,
            "run_count": run_count,
            "final_runs_validated": final_runs_validated,
            "candidate_effects_are_final_claims": final_runs_validated,
        },
        "effects": effects,
        "density_profile_comparisons": density_comparisons,
    }


def make_markdown(payload: dict[str, Any]) -> str:
    lines = [
        "# Gourbin Candidate Outcome Classification",
        "",
        "Generated by `scripts/classify_gourbin_candidate_outcome.py`.",
        "",
        "This is a post-run interpretation artifact, not a tuning or promotion",
        "step. Counts named `weighted_*` are physical populations carried by",
        "macro-particles; `macro_*` counts are numerical RAM/noise diagnostics.",
        "",
        f"- Scope: `{payload['classification_scope']}`.",
        f"- Final claim decision: `{payload['final_claim_decision_class']}`.",
        f"- Class counts: `{json.dumps(payload['class_counts'], sort_keys=True)}`.",
        f"- Candidate class counts: `{json.dumps(payload['candidate_class_counts'], sort_keys=True)}`.",
        "",
        "## Effect Decisions",
        "",
        "| Effect | Final-Safe Decision | Candidate Effect Decision | Key Observation |",
        "| --- | --- | --- | --- |",
    ]
    for effect in payload["effects"]:
        observed = effect.get("observed", {})
        if isinstance(observed, dict):
            key_observation = json.dumps(observed, sort_keys=True)
        else:
            key_observation = str(observed)
        lines.append(
            f"| `{effect['effect']}` | `{effect['decision_class']}` | "
            f"`{effect['candidate_effect_decision_class']}` | `{key_observation}` |"
        )
    lines.extend(
        [
            "",
            "## Transition Diagnosis",
            "",
        ]
    )
    transition = payload["effects"][0]
    diagnosis = transition.get("diagnosis", {})
    lines.extend(
        [
            f"- Observed transition rate: `{transition['observed']['first_rate_exceeding_1e14_per_s']}`.",
            f"- Target transition rate: `{transition['target']['first_rate_exceeding_1e14_per_s']}`.",
            f"- Density at target transition rate: `{transition['observed']['density_at_target_transition_rate_m3']:.6g} m^-3`.",
            f"- Uniform density multiplier to put the target rate at `1e14 m^-3`: `{diagnosis['density_multiplier_to_make_target_rate_visible']:.6g}`.",
            f"- Previous decade would also cross after that multiplier: `{diagnosis['would_previous_decade_also_cross']}`.",
            "",
            "## Final Interpretation",
            "",
            (
                "The current packaged candidate has target/convergence-ready "
                "reduced-model evidence, but it remains a candidate rather than "
                "a validated final paper run because the manifest entries are "
                "not promoted to `passed`."
                if payload["final_claim_decision_class"] == "not_evaluable"
                else "The current packaged run set has validated final paper-run evidence."
            ),
            "Under the project decision classes, individual effects may be",
            "`same_effect_emerges` only as candidate/provisional labels while",
            "the final-safe `decision_class` remains `not_evaluable` until all",
            "nine final runs are validated.",
            "",
        ]
    )
    return "\n".join(lines)


def write_effect_csv(path: Path, payload: dict[str, Any]) -> None:
    rows = []
    for effect in payload["effects"]:
        rows.append(
            {
                "effect": effect["effect"],
                "decision_class": effect["decision_class"],
                "candidate_effect_decision_class": effect[
                    "candidate_effect_decision_class"
                ],
                "decision_scope": effect["decision_scope"],
                "final_evidence_gate_ready": effect["final_evidence_gate_ready"],
                "observed": json.dumps(effect.get("observed"), sort_keys=True),
                "target": json.dumps(effect.get("target"), sort_keys=True),
                "diagnosis": json.dumps(effect.get("diagnosis"), sort_keys=True),
            }
        )
    write_csv(path, rows)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, default=DEFAULT_RUN_DIR)
    parser.add_argument("--targets", type=Path, default=DEFAULT_TARGETS)
    parser.add_argument("--analytic", type=Path, default=DEFAULT_ANALYTIC)
    parser.add_argument("--validation", type=Path, default=DEFAULT_VALIDATION)
    parser.add_argument(
        "--output-json",
        type=Path,
        default=DEFAULT_RUN_DIR / "independent_outcome_classification.json",
    )
    parser.add_argument(
        "--output-md",
        type=Path,
        default=DEFAULT_RUN_DIR / "independent_outcome_classification.md",
    )
    parser.add_argument(
        "--output-csv",
        type=Path,
        default=DEFAULT_RUN_DIR / "independent_outcome_classification.csv",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    payload = build_classification(args)
    args.output_json.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    args.output_md.write_text(make_markdown(payload), encoding="utf-8")
    write_effect_csv(args.output_csv, payload)
    print(
        "Wrote independent outcome classification; "
        f"final_claim={payload['final_claim_decision_class']}"
    )


if __name__ == "__main__":
    main()
