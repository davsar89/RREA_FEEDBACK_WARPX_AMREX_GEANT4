"""Generate a verification report for the Gourbin 2024 reproduction effort.

The report is intentionally evidence-oriented: it compares extracted author
targets, analytic estimates, reduced RZ scan outputs, unit checks, and
convergence screens.  It does not mark the reproduction complete when the
current evidence only supports a prototype or calibrated scaffold.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any


DEFAULT_RESULTS_DIR = Path("results/gourbin_2024")
DEFAULT_TARGETS_JSON = Path("data/gourbin_2024/figure_targets.json")
DEFAULT_PAPER_TARGETS_JSON = Path("data/gourbin_2024/targets.json")
DEFAULT_DOC_REPORT = Path(
    "docs/legacy_nonfinal/reduced_rz_verification/GOURBIN_2024_VERIFICATION_REPORT.md"
)


@dataclass
class Metric:
    metric_id: str
    status: str
    observed: Any
    target: Any
    ratio_to_target: Any
    detail: str
    evidence: str


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-dir", type=Path, default=DEFAULT_RESULTS_DIR)
    parser.add_argument("--targets-json", type=Path, default=DEFAULT_TARGETS_JSON)
    parser.add_argument("--paper-targets-json", type=Path, default=DEFAULT_PAPER_TARGETS_JSON)
    parser.add_argument(
        "--source-metadata-json",
        type=Path,
        default=Path("data/gourbin_2024/source_metadata.json"),
    )
    parser.add_argument(
        "--download-manifest-json",
        type=Path,
        default=Path("data/gourbin_2024/download_manifest.json"),
    )
    parser.add_argument(
        "--figure-files-dir",
        type=Path,
        default=Path("data/gourbin_2024/figure_files"),
    )
    parser.add_argument(
        "--target-replot-dir",
        type=Path,
        default=DEFAULT_RESULTS_DIR / "target_replots",
    )
    parser.add_argument(
        "--main-scan",
        type=Path,
        default=DEFAULT_RESULTS_DIR / "reduced_rz" / "scan_summary.csv",
    )
    parser.add_argument(
        "--sensitivity-scan",
        type=Path,
        default=DEFAULT_RESULTS_DIR / "reduced_rz_m75" / "scan_summary.csv",
    )
    parser.add_argument(
        "--best-complete-scan",
        type=Path,
        default=DEFAULT_RESULTS_DIR
        / "reduced_rz_density_feedback_smooth10_s0p06_m45_pg1p15_c5_cap10k_full"
        / "scan_summary.csv",
    )
    parser.add_argument(
        "--packaged-candidate-scan",
        type=Path,
        default=Path("runs_gourbin_2024/scan_summary.csv"),
    )
    parser.add_argument(
        "--unit-checks-json",
        type=Path,
        default=DEFAULT_RESULTS_DIR / "reduced_rz_unit_checks" / "unit_checks.json",
    )
    parser.add_argument(
        "--convergence-csv",
        type=Path,
        default=DEFAULT_RESULTS_DIR / "convergence_summary.csv",
    )
    parser.add_argument(
        "--stratified-convergence-csv",
        type=Path,
        default=DEFAULT_RESULTS_DIR
        / "reduced_rz_convergence_stratified"
        / "convergence_group_summary.csv",
    )
    parser.add_argument(
        "--stratified-transport-convergence-csv",
        type=Path,
        default=DEFAULT_RESULTS_DIR
        / "reduced_rz_convergence_stratified_transport"
        / "convergence_group_summary.csv",
    )
    parser.add_argument(
        "--rng-variance-decomposition-json",
        type=Path,
        default=DEFAULT_RESULTS_DIR
        / "reduced_rz_rng_variance_decomposition"
        / "rng_variance_summary.json",
    )
    parser.add_argument(
        "--macro-representation-json",
        type=Path,
        default=DEFAULT_RESULTS_DIR
        / "reduced_rz_macro_representation_sensitivity"
        / "macro_representation_summary.json",
    )
    parser.add_argument(
        "--systematic-resample-convergence-csv",
        type=Path,
        default=DEFAULT_RESULTS_DIR
        / "reduced_rz_convergence_stratified_transport_resample"
        / "convergence_group_summary.csv",
    )
    parser.add_argument(
        "--systematic-resample-scan",
        type=Path,
        default=DEFAULT_RESULTS_DIR
        / "reduced_rz_param_g4p95_s0p012_m110_pg2p4_py0_strat_transport_resample_cap10k_full"
        / "scan_summary.csv",
    )
    parser.add_argument(
        "--linear-grid-convergence-csv",
        type=Path,
        default=DEFAULT_RESULTS_DIR
        / "reduced_rz_convergence_stratified_transport_resample_linear_grid"
        / "convergence_group_summary.csv",
    )
    parser.add_argument(
        "--linear-grid-scan",
        type=Path,
        default=DEFAULT_RESULTS_DIR
        / "reduced_rz_param_g4p95_s0p012_m110_pg2p4_py0_strat_transport_resample_linear_grid_cap10k_full"
        / "scan_summary.csv",
    )
    parser.add_argument(
        "--boundary-sensitivity-json",
        type=Path,
        default=DEFAULT_RESULTS_DIR
        / "reduced_rz_boundary_sensitivity"
        / "boundary_sensitivity_summary.json",
    )
    parser.add_argument(
        "--cutoff-sensitivity-json",
        type=Path,
        default=DEFAULT_RESULTS_DIR
        / "reduced_rz_cutoff_sensitivity"
        / "cutoff_sensitivity_summary.json",
    )
    parser.add_argument(
        "--substep-sensitivity-json",
        type=Path,
        default=DEFAULT_RESULTS_DIR
        / "reduced_rz_substep_sensitivity"
        / "substep_sensitivity_summary.json",
    )
    parser.add_argument(
        "--escape-sensitivity-json",
        type=Path,
        default=DEFAULT_RESULTS_DIR
        / "reduced_rz_escape_sensitivity"
        / "escape_sensitivity_summary.json",
    )
    parser.add_argument(
        "--photon-transport-sensitivity-json",
        type=Path,
        default=DEFAULT_RESULTS_DIR
        / "reduced_rz_photon_transport_sensitivity"
        / "photon_transport_sensitivity_summary.json",
    )
    parser.add_argument(
        "--density-feedback-candidate-validation-json",
        type=Path,
        default=DEFAULT_RESULTS_DIR
        / "density_feedback_candidate_validation"
        / "run_validation_report.json",
    )
    parser.add_argument(
        "--smoothed-density-feedback-candidate-validation-json",
        type=Path,
        default=DEFAULT_RESULTS_DIR
        / "smooth10_s0p06_m45_pg1p15_c5_candidate_validation"
        / "run_validation_report.json",
    )
    parser.add_argument(
        "--schedule-source-candidate-scan",
        type=Path,
        default=DEFAULT_RESULTS_DIR
        / "reduced_rz_density_feedback_smooth10_s0p06_m45_pg1p15_c5_schedule_source_cap10k_full"
        / "scan_summary.csv",
    )
    parser.add_argument(
        "--schedule-source-candidate-validation-json",
        type=Path,
        default=DEFAULT_RESULTS_DIR
        / "smooth10_s0p06_m45_pg1p15_c5_schedule_source_candidate_validation"
        / "run_validation_report.json",
    )
    parser.add_argument(
        "--process-validation-csv",
        type=Path,
        default=DEFAULT_RESULTS_DIR / "process_validation_metrics.csv",
    )
    parser.add_argument(
        "--physics-provenance-json",
        type=Path,
        default=Path("data/gourbin_2024/physics_provenance.json"),
    )
    parser.add_argument(
        "--case-matrix-json",
        type=Path,
        default=Path("cases/gourbin_2024/case_matrix.json"),
    )
    parser.add_argument(
        "--required-output-schema-json",
        type=Path,
        default=Path("cases/gourbin_2024/required_outputs_schema.json"),
    )
    parser.add_argument(
        "--seed-schedule-manifest-json",
        type=Path,
        default=Path("cases/gourbin_2024/seed_schedules/seed_schedule_manifest.json"),
    )
    parser.add_argument(
        "--seed-schedule-loader-smoke-json",
        type=Path,
        default=DEFAULT_RESULTS_DIR
        / "seed_schedule_loader_smoke"
        / "seed_schedule_loader_smoke_summary.json",
    )
    parser.add_argument(
        "--seed-schedule-solver-smoke-scan",
        type=Path,
        default=DEFAULT_RESULTS_DIR
        / "reduced_rz_seed_schedule_source_smoke"
        / "scan_summary.csv",
    )
    parser.add_argument(
        "--warpx-rz-template-manifest-json",
        type=Path,
        default=Path(
            "cases/gourbin_2024/warpx_rz_templates/warpx_rz_template_manifest.json"
        ),
    )
    parser.add_argument(
        "--warpx-rz-template-cert-dir",
        type=Path,
        default=DEFAULT_RESULTS_DIR / "same_setup_certification",
    )
    parser.add_argument(
        "--final-solver-contract-json",
        type=Path,
        default=Path(
            "cases/gourbin_2024/final_solver_contract/final_solver_contract.json"
        ),
    )
    parser.add_argument(
        "--final-solver-provenance-contract-json",
        type=Path,
        default=Path(
            "cases/gourbin_2024/final_solver_provenance_contract/final_solver_provenance_contract.json"
        ),
    )
    parser.add_argument(
        "--final-solver-provenance-validation-json",
        type=Path,
        default=Path("runs_gourbin_2024/final_solver_provenance_validation.json"),
    )
    parser.add_argument(
        "--final-solver-provenance-write-guard-json",
        type=Path,
        default=Path("runs_gourbin_2024/final_solver_provenance_write_guard.json"),
    )
    parser.add_argument(
        "--final-binding-evidence-contract-json",
        type=Path,
        default=Path(
            "cases/gourbin_2024/final_binding_evidence_contract/final_binding_evidence_contract.json"
        ),
    )
    parser.add_argument(
        "--final-binding-evidence-validation-json",
        type=Path,
        default=Path("runs_gourbin_2024/final_binding_evidence_validation.json"),
    )
    parser.add_argument(
        "--final-binding-evidence-rejection-guard-json",
        type=Path,
        default=Path("runs_gourbin_2024/final_binding_evidence_rejection_guard.json"),
    )
    parser.add_argument(
        "--final-binding-evidence-write-guard-json",
        type=Path,
        default=Path("runs_gourbin_2024/final_binding_evidence_write_guard.json"),
    )
    parser.add_argument(
        "--final-solver-provenance-rehearsal-json",
        type=Path,
        default=Path(
            "cases/gourbin_2024/final_solver_provenance_rehearsal/final_solver_provenance_rehearsal_summary.json"
        ),
    )
    parser.add_argument(
        "--final-run-execution-plan-json",
        type=Path,
        default=Path("runs_gourbin_2024/final_run_execution_plan.json"),
    )
    parser.add_argument(
        "--final-solver-convergence-plan-json",
        type=Path,
        default=Path("runs_gourbin_2024/final_solver_convergence_plan.json"),
    )
    parser.add_argument(
        "--final-resource-budget-readiness-json",
        type=Path,
        default=Path("runs_gourbin_2024/final_resource_budget_readiness.json"),
    )
    parser.add_argument(
        "--final-resource-approval-request-json",
        type=Path,
        default=Path("runs_gourbin_2024/final_resource_approval_request.json"),
    )
    parser.add_argument(
        "--final-resource-approval-token-template-json",
        type=Path,
        default=Path("runs_gourbin_2024/final_resource_approval_token_template.json"),
    )
    parser.add_argument(
        "--final-resource-admission-guard-json",
        type=Path,
        default=Path("runs_gourbin_2024/final_resource_admission_guard.json"),
    )
    parser.add_argument(
        "--final-resource-admission-rehearsal-json",
        type=Path,
        default=Path(
            "runs_gourbin_2024/final_resource_admission_rehearsal/final_resource_admission_rehearsal_summary.json"
        ),
    )
    parser.add_argument(
        "--final-dispatch-confirmation-guard-json",
        type=Path,
        default=Path("runs_gourbin_2024/final_dispatch_confirmation_guard.json"),
    )
    parser.add_argument(
        "--final-paper-post-clearance-dispatch-rehearsal-json",
        type=Path,
        default=Path(
            "cases/gourbin_2024/final_solver_execution_scaffold/final_paper_post_clearance_dispatch_rehearsal/final_paper_post_clearance_dispatch_plan/final_driver_final_paper_post_clearance_dispatch_plan_summary.json"
        ),
    )
    parser.add_argument(
        "--final-prelaunch-audit-json",
        type=Path,
        default=Path("runs_gourbin_2024/final_prelaunch_audit.json"),
    )
    parser.add_argument(
        "--final-prelaunch-clearance-rehearsal-json",
        type=Path,
        default=Path("runs_gourbin_2024/final_prelaunch_clearance_rehearsal.json"),
    )
    parser.add_argument(
        "--final-scan-launch-controller-json",
        type=Path,
        default=Path("runs_gourbin_2024/final_scan_launch_controller.json"),
    )
    parser.add_argument(
        "--final-launch-handoff-json",
        type=Path,
        default=Path("runs_gourbin_2024/final_launch_handoff.json"),
    )
    parser.add_argument(
        "--final-dispatch-preflight-json",
        type=Path,
        default=Path("runs_gourbin_2024/final_dispatch_preflight.json"),
    )
    parser.add_argument(
        "--final-postrun-validation-controller-json",
        type=Path,
        default=Path("runs_gourbin_2024/final_postrun_validation_controller.json"),
    )
    parser.add_argument(
        "--final-validator-promotion-guard-json",
        type=Path,
        default=Path("runs_gourbin_2024/final_validator_promotion_guard.json"),
    )
    parser.add_argument(
        "--definition-of-done-audit-json",
        type=Path,
        default=Path("runs_gourbin_2024/definition_of_done_audit.json"),
    )
    parser.add_argument(
        "--definition-of-done-gap-ledger-json",
        type=Path,
        default=Path("runs_gourbin_2024/definition_of_done_gap_ledger.json"),
    )
    parser.add_argument(
        "--final-runtime-hook-readiness-json",
        type=Path,
        default=Path("runs_gourbin_2024/final_runtime_hook_readiness.json"),
    )
    parser.add_argument(
        "--final-binding-readiness-json",
        type=Path,
        default=Path("runs_gourbin_2024/final_binding_readiness.json"),
    )
    parser.add_argument(
        "--final-binding-work-order-json",
        type=Path,
        default=Path("runs_gourbin_2024/final_binding_work_order.json"),
    )
    parser.add_argument(
        "--final-binding-implementation-trace-json",
        type=Path,
        default=Path("runs_gourbin_2024/final_binding_implementation_trace.json"),
    )
    parser.add_argument(
        "--final-bound-surface-acceptance-tests-json",
        type=Path,
        default=Path("runs_gourbin_2024/final_bound_surface_acceptance_tests.json"),
    )
    parser.add_argument(
        "--final-solver-execution-scaffold-json",
        type=Path,
        default=Path(
            "cases/gourbin_2024/final_solver_execution_scaffold/execution_scaffold_summary.json"
        ),
    )
    parser.add_argument(
        "--final-solver-callback-smoke-json",
        type=Path,
        default=Path(
            "cases/gourbin_2024/final_solver_callback_smoke/callback_smoke_summary.json"
        ),
    )
    parser.add_argument(
        "--final-solver-native-bridge-smoke-json",
        type=Path,
        default=Path(
            "cases/gourbin_2024/final_solver_native_bridge_smoke/native_bridge_smoke_summary.json"
        ),
    )
    parser.add_argument(
        "--final-solver-native-paper-geometry-preflight-json",
        type=Path,
        default=Path(
            "cases/gourbin_2024/final_solver_native_paper_geometry_preflight/native_paper_geometry_preflight_summary.json"
        ),
    )
    parser.add_argument(
        "--final-solver-native-paper-geometry-grid-coupling-json",
        type=Path,
        default=Path(
            "cases/gourbin_2024/final_solver_native_paper_geometry_grid_coupling_smoke/native_paper_geometry_grid_coupling_summary.json"
        ),
    )
    parser.add_argument(
        "--final-solver-native-paper-geometry-grid-output-package-json",
        type=Path,
        default=Path(
            "cases/gourbin_2024/final_solver_native_paper_geometry_grid_output_package_smoke/native_paper_geometry_grid_output_package_smoke_summary.json"
        ),
    )
    parser.add_argument(
        "--final-solver-native-paper-geometry-grid-output-certification-json",
        type=Path,
        default=Path(
            "cases/gourbin_2024/final_solver_native_paper_geometry_grid_output_package_smoke/native_paper_geometry_grid_output_package_certification_summary.json"
        ),
    )
    parser.add_argument(
        "--final-solver-native-paper-geometry-grid-validator-rehearsal-json",
        type=Path,
        default=Path(
            "cases/gourbin_2024/final_solver_native_paper_geometry_grid_output_package_smoke/native_paper_geometry_grid_final_validator_rehearsal_summary.json"
        ),
    )
    parser.add_argument(
        "--final-solver-native-grid-coupling-smoke-json",
        type=Path,
        default=Path(
            "cases/gourbin_2024/final_solver_native_grid_coupling_smoke/native_grid_coupling_smoke_summary.json"
        ),
    )
    parser.add_argument(
        "--final-solver-native-macro-state-smoke-json",
        type=Path,
        default=Path(
            "cases/gourbin_2024/final_solver_native_macro_state_smoke/native_macro_state_smoke_summary.json"
        ),
    )
    parser.add_argument(
        "--final-solver-native-research-process-smoke-json",
        type=Path,
        default=Path(
            "cases/gourbin_2024/final_solver_native_research_process_smoke/native_research_process_smoke_summary.json"
        ),
    )
    parser.add_argument(
        "--final-solver-native-research-process-output-package-smoke-json",
        type=Path,
        default=Path(
            "cases/gourbin_2024/final_solver_native_research_process_output_package_smoke/native_research_process_output_package_smoke_summary.json"
        ),
    )
    parser.add_argument(
        "--final-solver-native-research-process-output-certification-smoke-json",
        type=Path,
        default=Path(
            "cases/gourbin_2024/final_solver_native_research_process_output_package_smoke/native_research_process_output_package_certification_summary.json"
        ),
    )
    parser.add_argument(
        "--final-solver-native-research-process-validator-rehearsal-json",
        type=Path,
        default=Path(
            "cases/gourbin_2024/final_solver_native_research_process_output_package_smoke/native_research_process_final_validator_rehearsal_summary.json"
        ),
    )
    parser.add_argument(
        "--final-solver-native-output-package-smoke-json",
        type=Path,
        default=Path(
            "cases/gourbin_2024/final_solver_native_output_package_smoke/native_output_package_smoke_summary.json"
        ),
    )
    parser.add_argument(
        "--final-solver-native-output-certification-smoke-json",
        type=Path,
        default=Path(
            "cases/gourbin_2024/final_solver_native_output_package_smoke/native_output_package_certification_summary.json"
        ),
    )
    parser.add_argument(
        "--final-solver-native-validator-rehearsal-json",
        type=Path,
        default=Path(
            "cases/gourbin_2024/final_solver_native_output_package_smoke/native_final_validator_rehearsal_summary.json"
        ),
    )
    parser.add_argument(
        "--final-driver-full-schedule-output-certification-json",
        type=Path,
        default=Path(
            "cases/gourbin_2024/final_solver_execution_scaffold/ram_light_combined_particle_grid_binding_pilot/final_driver_full_schedule_output_package_rehearsal/final_driver_full_schedule_output_package_certification_summary.json"
        ),
    )
    parser.add_argument(
        "--final-driver-full-schedule-validator-rehearsal-json",
        type=Path,
        default=Path(
            "cases/gourbin_2024/final_solver_execution_scaffold/ram_light_combined_particle_grid_binding_pilot/final_driver_full_schedule_output_package_rehearsal/final_driver_full_schedule_validator_rehearsal_summary.json"
        ),
    )
    parser.add_argument(
        "--run-manifest-json",
        type=Path,
        default=Path("runs_gourbin_2024/run_manifest.json"),
    )
    parser.add_argument(
        "--research-solver-requirements-json",
        type=Path,
        default=Path("runs_gourbin_2024/research_solver_requirements.json"),
    )
    parser.add_argument(
        "--run-validation-json",
        type=Path,
        default=Path("runs_gourbin_2024/run_validation_report.json"),
    )
    parser.add_argument(
        "--final-promotion-readiness-audit-json",
        type=Path,
        default=Path("runs_gourbin_2024/final_promotion_readiness_audit.json"),
    )
    parser.add_argument(
        "--candidate-cert-summary-json",
        type=Path,
        default=Path(
            "runs_gourbin_2024/candidate_same_setup_certification_summary.json"
        ),
    )
    parser.add_argument(
        "--candidate-outcome-classification-json",
        type=Path,
        default=Path("runs_gourbin_2024/independent_outcome_classification.json"),
    )
    parser.add_argument(
        "--transition-source-sensitivity-json",
        type=Path,
        default=DEFAULT_RESULTS_DIR
        / "reduced_rz_transition_source_sensitivity"
        / "transition_source_sensitivity_summary.json",
    )
    parser.add_argument(
        "--current-same-setup-cert-json",
        type=Path,
        default=DEFAULT_RESULTS_DIR
        / "same_setup_certification"
        / "current_1km_whole_field.json",
    )
    parser.add_argument(
        "--independent-assessment-json",
        type=Path,
        default=DEFAULT_RESULTS_DIR / "warpx_independent_assessment" / "assessment.json",
    )
    parser.add_argument(
        "--electron-snapshot-dir",
        type=Path,
        default=DEFAULT_RESULTS_DIR
        / "reduced_rz_population_snapshots_strongest"
        / "rate_2.94e21",
    )
    parser.add_argument(
        "--swarm-consistency-json",
        type=Path,
        default=DEFAULT_RESULTS_DIR / "low_energy_swarm_consistency.json",
    )
    parser.add_argument(
        "--swarm-sensitivity-dir",
        type=Path,
        default=DEFAULT_RESULTS_DIR / "reduced_rz_phelps_swarm",
    )
    parser.add_argument(
        "--author-comparison-dir",
        type=Path,
        default=DEFAULT_RESULTS_DIR / "reduced_author_comparison",
    )
    parser.add_argument(
        "--analytic-json",
        type=Path,
        default=DEFAULT_RESULTS_DIR / "analytic_summary.json",
    )
    parser.add_argument(
        "--output-md",
        type=Path,
        default=DEFAULT_RESULTS_DIR / "reproduction_report.md",
    )
    parser.add_argument(
        "--output-json",
        type=Path,
        default=DEFAULT_RESULTS_DIR / "reproduction_comparison_metrics.json",
    )
    parser.add_argument(
        "--output-csv",
        type=Path,
        default=DEFAULT_RESULTS_DIR / "reproduction_comparison_metrics.csv",
    )
    parser.add_argument(
        "--doc-md",
        type=Path,
        default=DEFAULT_DOC_REPORT,
        help="Optional docs mirror of the verification report.",
    )
    return parser.parse_args()


def load_json(path: Path) -> dict[str, Any]:
    with path.open("r", encoding="utf-8") as handle:
        return json.load(handle)


def numeric(value: str) -> Any:
    try:
        if value.strip() == "":
            return value
        return float(value)
    except ValueError:
        return value


def maybe_json(value: Any) -> Any:
    if not isinstance(value, str):
        return value
    text = value.strip()
    if not text or text[0] not in "[{":
        return value
    try:
        return json.loads(text)
    except json.JSONDecodeError:
        return value


def load_csv(path: Path) -> list[dict[str, Any]]:
    with path.open("r", newline="", encoding="utf-8") as handle:
        return [{key: numeric(value) for key, value in row.items()} for row in csv.DictReader(handle)]


def write_csv(path: Path, metrics: list[Metric]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = [asdict(metric) for metric in metrics]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        for row in rows:
            for key, value in list(row.items()):
                if isinstance(value, (dict, list)):
                    row[key] = json.dumps(value, sort_keys=True)
            writer.writerow(row)


def ratio(observed: float | None, target: float | None) -> float | None:
    if observed is None or target in (None, 0.0):
        return None
    return observed / target


def factor_error_value(observed: float | None, target: float | None) -> float | None:
    value = ratio(observed, target)
    if value is None or value <= 0.0:
        return None
    return max(value, 1.0 / value)


def factor_status(observed: float, target: float, factor: float) -> str:
    value = ratio(observed, target)
    if value is None:
        return "missing"
    return "pass" if 1.0 / factor <= value <= factor else "fail"


def bool_status(condition: bool) -> str:
    return "pass" if condition else "fail"


def nearest_row(rows: list[dict[str, Any]], column: str, target: float) -> dict[str, Any]:
    return min(rows, key=lambda row: abs(float(row[column]) - target))


def first_rate_exceeding(rows: list[dict[str, Any]], column: str, threshold: float) -> float | None:
    sorted_rows = sorted(rows, key=lambda row: float(row["injection_rate_per_s"]))
    for row in sorted_rows:
        if float(row[column]) >= threshold:
            return float(row["injection_rate_per_s"])
    return None


def rate_dir_name(rate: float) -> str:
    return f"rate_{rate:.2e}".replace("+", "")


def log_slope(rows: list[dict[str, Any]], x_column: str, y_column: str) -> float:
    xs: list[float] = []
    ys: list[float] = []
    for row in rows:
        x_value = float(row[x_column])
        y_value = float(row[y_column])
        if x_value > 0.0 and y_value > 0.0:
            xs.append(math.log10(x_value))
            ys.append(math.log10(y_value))
    if len(xs) < 2:
        return float("nan")
    x_mean = sum(xs) / len(xs)
    y_mean = sum(ys) / len(ys)
    denominator = sum((x - x_mean) ** 2 for x in xs)
    if denominator == 0.0:
        return float("nan")
    return sum((x - x_mean) * (y - y_mean) for x, y in zip(xs, ys)) / denominator


def log10_factor_error(observed: float, target: float) -> float:
    if observed <= 0.0 or target <= 0.0:
        return float("inf")
    return abs(math.log10(observed / target))


def metric(
    metric_id: str,
    status: str,
    observed: Any,
    target: Any,
    detail: str,
    evidence: Path | str,
    ratio_value: Any = None,
) -> Metric:
    return Metric(
        metric_id=metric_id,
        status=status,
        observed=observed,
        target=target,
        ratio_to_target=ratio_value,
        detail=detail,
        evidence=str(evidence),
    )


def scan_metrics(
    label: str,
    scan_path: Path,
    targets: dict[str, Any],
    analytic: dict[str, Any],
) -> list[Metric]:
    if not scan_path.exists():
        return [
            metric(
                f"{label}.scan_available",
                "missing",
                "missing",
                "scan_summary.csv",
                "Reduced scan summary is missing.",
                scan_path,
            )
        ]

    rows = load_csv(scan_path)
    rows_sorted = sorted(rows, key=lambda row: float(row["injection_rate_per_s"]))
    strongest = rows_sorted[-1]
    target_bands = targets["derived_bands"]
    strongest_target_injected = float(analytic["strongest_case_injected_physical_electrons"])
    near_strongest = nearest_row(rows_sorted, "injected_physical_electrons", strongest_target_injected)

    max_density = max(float(row["max_low_energy_density_m3"]) for row in rows_sorted)
    figure2_max_density = float(target_bands["figure2_max_density_m3"])
    transition_target = float(target_bands["first_rate_exceeding_1e14_per_s"])
    transition_observed = first_rate_exceeding(rows_sorted, "max_low_energy_density_m3", 1.0e14)
    transition_decades = (
        abs(math.log10(transition_observed / transition_target))
        if transition_observed is not None
        else None
    )

    figure4_electron_target = float(target_bands["figure4_electron_count_near_5e15_injected"])
    figure4_photon_target = float(target_bands["figure4_photon_count_near_5e15_injected"])
    final_electrons = float(near_strongest["weighted_high_energy_electrons_ge_1MeV"])
    final_photons = float(near_strongest["weighted_photons_ge_1keV"])

    high_rate_rows = [
        row for row in rows_sorted if float(row["injection_rate_per_s"]) >= 2.94e19
    ]
    high_electrons = [
        float(row["weighted_high_energy_electrons_ge_1MeV"]) for row in high_rate_rows
    ]
    high_photons = [float(row["weighted_photons_ge_1keV"]) for row in high_rate_rows]
    low_slope = log_slope(rows_sorted[:4], "injected_physical_electrons", "weighted_high_energy_electrons_ge_1MeV")
    high_slope = log_slope(rows_sorted[-4:], "injected_physical_electrons", "weighted_high_energy_electrons_ge_1MeV")

    max_electron_mps = max(float(row["macro_high_energy_electrons"]) for row in rows_sorted)
    max_photon_mps = max(float(row["macro_photons"]) for row in rows_sorted)
    macro_cap = float(analytic.get("max_seed_macro_particles", 10_000))

    output: list[Metric] = [
        metric(
            f"{label}.figure2_max_density_factor2",
            factor_status(max_density, figure2_max_density, factor=2.0),
            max_density,
            figure2_max_density,
            "Maximum low-energy density should match extracted Figure 2 within a factor of 2.",
            scan_path,
            ratio(max_density, figure2_max_density),
        ),
        metric(
            f"{label}.figure2_transition_rate_decade",
            bool_status(transition_observed is not None and transition_decades <= 1.0),
            transition_observed,
            transition_target,
            "First scan rate with max density >= 1e14 m^-3 should be within one injection decade.",
            scan_path,
            transition_decades,
        ),
        metric(
            f"{label}.figure4_electron_count_factor2",
            factor_status(final_electrons, figure4_electron_target, factor=2.0),
            final_electrons,
            figure4_electron_target,
            "Final weighted >=1 MeV electron count near 5e15 injected should match Figure 4 within a factor of 2.",
            scan_path,
            ratio(final_electrons, figure4_electron_target),
        ),
        metric(
            f"{label}.figure4_photon_count_factor2",
            factor_status(final_photons, figure4_photon_target, factor=2.0),
            final_photons,
            figure4_photon_target,
            "Final weighted >=1 keV photon count near 5e15 injected should match Figure 4 within a factor of 2.",
            scan_path,
            ratio(final_photons, figure4_photon_target),
        ),
        metric(
            f"{label}.high_rate_electron_plateau_range",
            bool_status(min(high_electrons) >= 1.0e17 and max(high_electrons) <= 1.0e18),
            {"min": min(high_electrons), "max": max(high_electrons)},
            "1e17 to 1e18",
            "Highest-rate electron counts should sit in the paper's saturated plateau range.",
            scan_path,
        ),
        metric(
            f"{label}.high_rate_photon_plateau_range",
            bool_status(min(high_photons) >= 1.0e17 and max(high_photons) <= 1.0e18),
            {"min": min(high_photons), "max": max(high_photons)},
            "1e17 to 1e18",
            "Highest-rate photon counts should sit in the paper's saturated plateau range.",
            scan_path,
        ),
        metric(
            f"{label}.figure4_branch_bending",
            bool_status(0.7 <= low_slope <= 1.3 and high_slope < low_slope - 0.25),
            {"low_branch_log_slope": low_slope, "high_branch_log_slope": high_slope},
            "low slope about 1 and high slope substantially smaller",
            "Final-count curve should be roughly linear at low injection and bend in the saturated branch.",
            scan_path,
        ),
        metric(
            f"{label}.strongest_mean_field_quenched",
            bool_status(float(strongest["mean_acceleration_field_fraction"]) <= 0.1),
            float(strongest["mean_acceleration_field_fraction"]),
            "<= 0.1",
            "Strongest injection should leave the acceleration-zone mean field strongly collapsed.",
            scan_path,
        ),
        metric(
            f"{label}.strongest_fraction_below_50pct_field",
            bool_status(float(strongest["fraction_acceleration_cells_below_50pct_field"]) >= 0.9),
            float(strongest["fraction_acceleration_cells_below_50pct_field"]),
            ">= 0.9",
            "Most acceleration-zone cells should fall below half field for the strongest injection.",
            scan_path,
        ),
        metric(
            f"{label}.electron_macro_particle_cap",
            bool_status(max_electron_mps <= macro_cap),
            max_electron_mps,
            f"<= {macro_cap:g}",
            "Tracked electron macro-particles should stay within the local RAM policy cap.",
            scan_path,
        ),
        metric(
            f"{label}.photon_macro_particle_cap",
            bool_status(max_photon_mps <= macro_cap),
            max_photon_mps,
            f"<= {macro_cap:g}",
            "Tracked photon macro-particles should stay within the local RAM policy cap.",
            scan_path,
        ),
    ]
    return output


def figure3_curve_metrics(label: str, scan_path: Path, targets: dict[str, Any]) -> list[Metric]:
    scan_dir = scan_path.parent
    figure3 = targets.get("figure3_time_series", {})
    if figure3.get("status") != "extracted":
        return [
            metric(
                f"{label}.figure3_time_series_targets_available",
                "missing",
                figure3.get("status", "missing"),
                "extracted Figure 3 curves",
                "Figure 3 target curves are required before time-series comparisons.",
                targets.get("targets_path", "data/gourbin_2024/figure_targets.json"),
            )
        ]

    output: list[Metric] = []
    quantities = [
        (
            "electron",
            "electron_curves",
            "weighted_high_energy_electrons_ge_1MeV",
            ">=1 MeV electron",
        ),
        (
            "photon",
            "photon_curves",
            "weighted_photons_ge_1keV",
            ">=1 keV photon",
        ),
    ]
    for short_name, curve_key, column, description in quantities:
        comparisons: list[dict[str, float]] = []
        missing_rates: list[float] = []
        for curve in figure3.get(curve_key, []):
            rate = float(curve["injection_rate_per_s"])
            time_series_path = scan_dir / rate_dir_name(rate) / "time_series.csv"
            if not time_series_path.exists():
                missing_rates.append(rate)
                continue
            rows = load_csv(time_series_path)
            if not rows:
                missing_rates.append(rate)
                continue
            observed_final = float(rows[-1][column])
            target_final = float(curve["final_count"])
            comparisons.append(
                {
                    "rate": rate,
                    "observed_final": observed_final,
                    "target_final": target_final,
                    "ratio": ratio(observed_final, target_final) or float("nan"),
                    "log10_error": log10_factor_error(observed_final, target_final),
                }
            )

        if missing_rates or not comparisons:
            output.append(
                metric(
                    f"{label}.figure3_{short_name}_time_series_available",
                    "missing",
                    {"compared": len(comparisons), "missing_rates": missing_rates},
                    "9 per-rate time_series.csv files",
                    f"Reduced scan must expose per-rate {description} time-series outputs.",
                    scan_dir,
                )
            )
            continue

        worst = max(comparisons, key=lambda item: item["log10_error"])
        output.append(
            metric(
                f"{label}.figure3_{short_name}_final_endpoint_factor2_all_rates",
                bool_status(worst["log10_error"] <= math.log10(2.0)),
                {
                    "compared_rates": len(comparisons),
                    "worst_rate": worst["rate"],
                    "worst_observed": worst["observed_final"],
                    "worst_target": worst["target_final"],
                },
                "all Figure 3 final endpoints within factor 2",
                f"Reduced {description} final time-series endpoints should match extracted Figure 3 curves across all injection rates.",
                scan_dir,
                worst["log10_error"],
            )
        )

    return output


def unit_check_metrics(path: Path) -> list[Metric]:
    if not path.exists():
        return [
            metric(
                "unit_checks.available",
                "missing",
                "missing",
                "unit_checks.json",
                "Reduced macro-particle unit-check output is missing.",
                path,
            )
        ]
    data = load_json(path)
    checks = data.get("checks", [])
    failed = [check for check in checks if not check.get("passed", False)]
    output = [
        metric(
            "unit_checks.all_pass",
            bool_status(len(checks) > 0 and len(failed) == 0),
            {"checks": len(checks), "failed": len(failed)},
            "all reduced macro-particle unit checks pass",
            "Bookkeeping tests cover weighted injection, deposition, low-energy ion fluid charge bookkeeping, thresholded population diagnostics, opt-in ESTAR electron energy loss, secondary macro-electron records, acceleration-end flux diagnostics, merging, photons, opt-in bremsstrahlung spectra including Seltzer-Berger source coupling, opt-in XCOM attenuation/channel and interaction-event bookkeeping, field relaxation, and opt-in electron multiple-scattering transport.",
            path,
        )
    ]
    lookup = {str(check.get("check")): check for check in checks}
    flux_check_names = [
        "acceleration_end_weighted_crossing_count",
        "acceleration_end_macro_crossing_count",
        "acceleration_end_weighted_crossing_rate",
        "acceleration_end_weighted_crossing_flux",
    ]
    flux_checks = [lookup.get(name) for name in flux_check_names]
    flux_ready = all(check is not None and check.get("passed") for check in flux_checks)
    output.append(
        metric(
            "diagnostics.weighted_acceleration_end_flux",
            bool_status(flux_ready),
            {
                str(check.get("check")): check.get("observed")
                for check in flux_checks
                if check is not None
            },
            "weighted flux through z = acceleration_length with macro count separated",
            "The plan requires weighted flux through z=400 m; the reduced model must report physical weighted crossings separately from raw macro-particle crossing counts.",
            path,
        )
    )
    source_flux_check_names = [
        "low_energy_source_weighted_path_length",
        "low_energy_source_total_from_path_flux",
        "low_energy_source_path_averaged_flux",
        "low_energy_source_rate_density_from_flux",
        "low_energy_source_rate_density_matches_deposition",
    ]
    source_flux_checks = [lookup.get(name) for name in source_flux_check_names]
    source_flux_ready = all(
        check is not None and check.get("passed") for check in source_flux_checks
    )
    output.append(
        metric(
            "diagnostics.low_energy_source_from_runaway_flux",
            bool_status(source_flux_ready),
            {
                str(check.get("check")): check.get("observed")
                for check in source_flux_checks
                if check is not None
            },
            "low-energy source-rate density from weighted runaway flux",
            "The plan requires the low-energy source rate to be tied to runaway flux; the reduced model must report the weighted path-flux relation used for source deposition.",
            path,
        )
    )
    ion_fluid_check_names = [
        "low_energy_positive_ion_density_from_source",
        "low_energy_attachment_to_negative_ions",
        "low_energy_ion_charge_bookkeeping",
    ]
    ion_fluid_checks = [lookup.get(name) for name in ion_fluid_check_names]
    ion_fluid_ready = all(
        check is not None and check.get("passed") for check in ion_fluid_checks
    )
    output.append(
        metric(
            "physics.low_energy_ion_fluid_bookkeeping",
            bool_status(ion_fluid_ready),
            {
                str(check.get("check")): check.get("observed")
                for check in ion_fluid_checks
                if check is not None
            },
            "ionization and attachment update positive/negative low-energy ion grid fields",
            "The independent assessment must not treat sub-keV electrons as tracked real particles; low-energy ion/electron charge bookkeeping must be carried by grid fields.",
            path,
        )
    )
    particle_field_check_names = [
        "macro_particle_required_metadata_arrays_present",
        "macro_particle_seed_energy_field",
        "macro_particle_electron_species_id",
        "macro_particle_secondary_generation_increment",
        "macro_particle_photon_species_id",
        "macro_particle_photon_energy_marker",
        "macro_particle_age_advances_on_move",
        "merge_energy_moment_conservation",
        "merge_species_metadata_preserved",
        "split_energy_moment_conservation",
        "split_generation_metadata_preserved",
    ]
    particle_field_checks = [lookup.get(name) for name in particle_field_check_names]
    particle_fields_ready = all(
        check is not None and check.get("passed") for check in particle_field_checks
    )
    output.append(
        metric(
            "policy.required_macro_particle_fields",
            bool_status(particle_fields_ready),
            {
                str(check.get("check")): check.get("observed")
                for check in particle_field_checks
                if check is not None
            },
            "macro-particle records include position, energy, direction, weight, species, age, and generation bookkeeping",
            "Phase 2 requires macro-particle records to carry position, momentum/energy, direction, weight, species id, and age or generation metadata.",
            path,
        )
    )
    threshold_check_names = [
        "threshold_weighted_electron_count_ge_1MeV",
        "threshold_macro_electron_count_ge_1MeV",
        "threshold_active_electron_macro_count",
        "threshold_weighted_photon_count_ge_1keV",
        "threshold_active_photon_macro_count",
        "threshold_snapshot_density_integral",
        "threshold_snapshot_macro_count",
        "threshold_constants_match_labels",
    ]
    threshold_checks = [lookup.get(name) for name in threshold_check_names]
    threshold_ready = all(
        check is not None and check.get("passed") for check in threshold_checks
    )
    output.append(
        metric(
            "diagnostics.energy_threshold_weighted_populations",
            bool_status(threshold_ready),
            {
                str(check.get("check")): check.get("observed")
                for check in threshold_checks
                if check is not None
            },
            "weighted >=1 MeV electron and >=1 keV photon populations are thresholded macro-particle weights",
            "Paper-style population curves and 2D electron-population snapshots must be weighted physical counts carried by macro-particles, with active macro-particle counts reported separately for RAM policy.",
            path,
        )
    )
    estar_loss_check_names = [
        "estar_energy_after_path_vector_matches_table",
        "estar_energy_loss_decreases_survivor_energy",
        "estar_energy_loss_stops_short_range_electron",
        "estar_energy_loss_conserves_survivor_weight",
        "estar_energy_loss_threshold_population_drop",
        "estar_energy_loss_total_population_separate",
        "estar_energy_loss_short_range_setup",
    ]
    estar_loss_checks = [lookup.get(name) for name in estar_loss_check_names]
    estar_loss_ready = all(
        check is not None and check.get("passed") for check in estar_loss_checks
    )
    output.append(
        metric(
            "transport.reduced_estar_electron_energy_loss_coupling",
            bool_status(estar_loss_ready),
            {
                str(check.get("check")): check.get("observed")
                for check in estar_loss_checks
                if check is not None
            },
            "opt-in reduced electron transport loses energy using the NIST ESTAR CSDA range table",
            "Phase 3 requires electron stopping and energy bookkeeping; the reduced transport must have an auditable RAM-light ESTAR energy-loss path before final collision coupling.",
            path,
        )
    )
    scattering_check_names = [
        "multiple_scattering_theta0_energy_order",
        "multiple_scattering_direction_changes",
        "multiple_scattering_higher_energy_more_forward",
        "multiple_scattering_axial_advance_uses_mu_z",
        "multiple_scattering_weight_conservation",
    ]
    scattering_checks = [lookup.get(name) for name in scattering_check_names]
    scattering_ready = all(
        check is not None and check.get("passed") for check in scattering_checks
    )
    output.append(
        metric(
            "transport.reduced_electron_multiple_scattering_coupling",
            bool_status(scattering_ready),
            {
                str(check.get("check")): check.get("observed")
                for check in scattering_checks
                if check is not None
            },
            "opt-in reduced electron multiple scattering changes direction while conserving macro-particle weights",
            "Phase 3 requires electron elastic/multiple scattering; the reduced transport must have an auditable RAM-light direction-coupling path before final Monte Carlo coupling.",
            path,
        )
    )
    xcom_photon_check_names = [
        "xcom_photon_energy_dependent_attenuation",
        "xcom_photon_weight_attenuation",
        "xcom_photon_absorbed_channel_bookkeeping",
        "xcom_photon_pair_channel_positive",
    ]
    xcom_photon_checks = [lookup.get(name) for name in xcom_photon_check_names]
    xcom_photon_ready = all(
        check is not None and check.get("passed") for check in xcom_photon_checks
    )
    output.append(
        metric(
            "transport.reduced_xcom_photon_attenuation_coupling",
            bool_status(xcom_photon_ready),
            {
                str(check.get("check")): check.get("observed")
                for check in xcom_photon_checks
                if check is not None
            },
            "opt-in reduced photon transport uses XCOM attenuation and absorbed-channel bookkeeping",
            "Phase 3 requires photon propagation and Compton/photoelectric/pair process accounting; the reduced transport must have an auditable RAM-light XCOM coupling path before final photon Monte Carlo coupling.",
            path,
        )
    )
    xcom_event_check_names = [
        "xcom_event_photon_weight_after_compton_split",
        "xcom_event_compton_channel_weight",
        "xcom_event_pair_channel_weight",
        "xcom_event_electron_product_weight",
        "xcom_event_positron_product_weight",
        "xcom_event_scattered_photon_energy_decreases",
        "xcom_event_positron_species_id",
        "xcom_event_channel_sum_bookkeeping",
    ]
    xcom_event_checks = [lookup.get(name) for name in xcom_event_check_names]
    xcom_event_ready = all(
        check is not None and check.get("passed") for check in xcom_event_checks
    )
    output.append(
        metric(
            "transport.reduced_xcom_photon_event_coupling",
            bool_status(xcom_event_ready),
            {
                str(check.get("check")): check.get("observed")
                for check in xcom_event_checks
                if check is not None
            },
            "opt-in reduced photon transport applies XCOM Compton/photoelectric/pair event products",
            "Phase 3 requires photon Compton scattering, photoelectric absorption, pair production, and optional positron bookkeeping; the reduced transport must have an auditable event-coupling path before final photon Monte Carlo coupling.",
            path,
        )
    )
    brems_spectrum_check_names = [
        "bremsstrahlung_spectrum_probability_sum",
        "bremsstrahlung_spectrum_weight_conservation",
        "bremsstrahlung_spectrum_energy_bin_count",
        "bremsstrahlung_spectrum_energy_metadata_range",
    ]
    brems_spectrum_checks = [lookup.get(name) for name in brems_spectrum_check_names]
    brems_spectrum_ready = all(
        check is not None and check.get("passed") for check in brems_spectrum_checks
    )
    output.append(
        metric(
            "transport.reduced_bremsstrahlung_spectrum_source",
            bool_status(brems_spectrum_ready),
            {
                str(check.get("check")): check.get("observed")
                for check in brems_spectrum_checks
                if check is not None
            },
            "opt-in reduced photon source emits a bounded bremsstrahlung-like energy spectrum with conserved macro-particle weight",
            "Phase 3 requires bremsstrahlung photon generation and energy spectra; the reduced transport must have an auditable RAM-light spectral photon-source path before final Seltzer-Berger coupling.",
            path,
        )
    )
    seltzer_source_check_names = [
        "seltzer_berger_spectrum_probability_sum",
        "seltzer_berger_spectrum_weight_conservation",
        "seltzer_berger_spectrum_macro_particle_cap",
        "seltzer_berger_spectrum_weighted_mean_energy",
        "seltzer_berger_spectrum_nonmonoenergetic_energy",
        "seltzer_berger_source_not_real_electron_records",
    ]
    seltzer_source_checks = [lookup.get(name) for name in seltzer_source_check_names]
    seltzer_source_ready = all(
        check is not None and check.get("passed") for check in seltzer_source_checks
    )
    output.append(
        metric(
            "transport.reduced_seltzer_berger_spectrum_source",
            bool_status(seltzer_source_ready),
            {
                str(check.get("check")): check.get("observed")
                for check in seltzer_source_checks
                if check is not None
            },
            "opt-in reduced photon source uses Seltzer-Berger dry-air bremsstrahlung bins with conserved macro-particle weight",
            "Phase 3 requires tabulated Seltzer-Berger photon spectra; the reduced transport must prove the table-coupled source preserves macro-particle weighting before final transport integration.",
            path,
        )
    )
    return output


def seed_schedule_solver_smoke_metrics(path: Path) -> list[Metric]:
    if not path.exists():
        return [
            metric(
                "deliverable.seed_schedule_solver_ingestion",
                "missing",
                "missing",
                "schedule-source solver smoke scan",
                "A solver-path smoke should consume the fixed weighted seed schedule, not only validate the CSV loader.",
                path,
            )
        ]
    rows = load_csv(path)
    if not rows:
        return [
            metric(
                "deliverable.seed_schedule_solver_ingestion",
                "missing",
                "empty scan",
                "nonempty schedule-source solver smoke scan",
                "The schedule-source solver smoke scan exists but has no rows.",
                path,
            )
        ]
    strongest = max(rows, key=lambda row: float(row.get("injection_rate_per_s", 0.0)))
    mode_ok = strongest.get("seed_source_mode") == "schedule"
    emitted = int(
        float(strongest.get("seed_schedule_emitted_macro_particles", 0.0) or 0.0)
    )
    row_count = int(float(strongest.get("seed_schedule_row_count", 0.0) or 0.0))
    injected = float(strongest.get("injected_physical_electrons", 0.0) or 0.0)
    seed_weight = float(strongest.get("seed_weight", 0.0) or 0.0)
    expected = seed_weight * row_count
    rel_error = abs(injected - expected) / expected if expected else math.inf
    schedule_path = str(strongest.get("seed_schedule_path", ""))
    ready = (
        mode_ok
        and emitted == row_count
        and row_count == 10_000
        and rel_error <= 2.0e-12
        and bool(schedule_path)
    )
    return [
        metric(
            "deliverable.seed_schedule_solver_ingestion",
            bool_status(ready),
            {
                "seed_source_mode": strongest.get("seed_source_mode"),
                "rate": strongest.get("injection_rate_per_s"),
                "seed_schedule_path": schedule_path,
                "row_count": row_count,
                "emitted_macro_particles": emitted,
                "injected_physical_electrons": injected,
                "expected_from_schedule_weights": expected,
                "relative_error": rel_error,
            },
            "solver consumes fixed 10000-row weighted seed schedule with exact represented count",
            "The final solver path must use the predeclared weighted seed schedules as source input; this RAM-light smoke verifies source ingestion for the strongest paper rate.",
            path,
            rel_error,
        )
    ]


def convergence_metrics(path: Path) -> list[Metric]:
    if not path.exists():
        return [
            metric(
                "convergence.available",
                "missing",
                "missing",
                "convergence_group_summary.csv",
                "Reduced convergence summary is missing.",
                path,
            )
        ]
    rows = load_csv(path)
    worst_electron = max(
        float(row["weighted_high_energy_electrons_ge_1MeV_rel_to_baseline_max_abs_deviation"])
        for row in rows
    )
    worst_photon = max(
        float(row["weighted_photons_ge_1keV_rel_to_baseline_max_abs_deviation"])
        for row in rows
    )
    worst_density = max(
        float(row["max_low_energy_density_m3_rel_to_baseline_max_abs_deviation"])
        for row in rows
    )
    worst_field = max(
        float(row["mean_acceleration_field_fraction_rel_to_baseline_max_abs_deviation"])
        for row in rows
    )
    collapse_columns = [
        "time_mean_field_below_50pct_s_rel_to_baseline_max_abs_deviation",
        "time_fraction_cells_below_50pct_field_ge_90pct_s_rel_to_baseline_max_abs_deviation",
        "time_max_low_energy_density_ge_1e14_s_rel_to_baseline_max_abs_deviation",
    ]
    collapse_deviations = [
        float(row[column])
        for row in rows
        for column in collapse_columns
        if row.get(column) not in ("", None)
    ]
    collapse_metrics_compared = [
        column
        for column in collapse_columns
        if any(row.get(column) not in ("", None) for row in rows)
    ]
    collapse_metric = (
        metric(
            "convergence.field_collapse_time_tolerance",
            bool_status(max(collapse_deviations) <= 0.2),
            {
                "collapse_time_max_rel_deviation": max(collapse_deviations),
                "metrics_compared": collapse_metrics_compared,
            },
            "<= 0.2",
            "Paper-quality convergence requires field-collapse and density-threshold times stable within the chosen tolerance.",
            path,
        )
        if collapse_deviations
        else metric(
            "convergence.field_collapse_time_tolerance",
            "missing",
            "missing",
            "collapse-time deviation columns",
            "Reduced convergence summary must include field-collapse timing deviations.",
            path,
        )
    )
    return [
        metric(
            "convergence.final_count_tolerance",
            bool_status(worst_electron <= 0.2 and worst_photon <= 0.2),
            {"electron_max_rel_deviation": worst_electron, "photon_max_rel_deviation": worst_photon},
            "<= 0.2",
            "Paper-quality convergence requires weighted final counts stable within the chosen tolerance.",
            path,
        ),
        metric(
            "convergence.field_density_tolerance",
            bool_status(worst_density <= 0.2 and worst_field <= 0.2),
            {"density_max_rel_deviation": worst_density, "field_max_rel_deviation": worst_field},
            "<= 0.2",
            "Density and field-collapse metrics should be stable in convergence screens.",
            path,
        ),
        collapse_metric,
    ]


def stratified_convergence_metrics(path: Path) -> list[Metric]:
    if not path.exists():
        return [
            metric(
                "sensitivity.stratified_seed_convergence_screen",
                "missing",
                "missing",
                "stratified source convergence screen",
                "A RAM-light stratified seed-source convergence screen has not been generated.",
                path,
            )
        ]

    rows = load_csv(path)
    run_path = path.with_name("convergence_runs.csv")
    run_rows = load_csv(run_path) if run_path.exists() else []
    random_seed = next((row for row in rows if row.get("group") == "random_seed"), None)
    seed_modes = {row.get("seed_sampling_mode") for row in run_rows if row.get("seed_sampling_mode")}
    max_electron_cap = max(
        (float(row.get("max_active_electron_mps", 0.0) or 0.0) for row in run_rows),
        default=0.0,
    )
    max_photon_cap = max(
        (float(row.get("max_active_photon_mps", 0.0) or 0.0) for row in run_rows),
        default=0.0,
    )
    random_seed_electron_deviation = (
        float(
            random_seed[
                "weighted_high_energy_electrons_ge_1MeV_rel_to_baseline_max_abs_deviation"
            ]
        )
        if random_seed
        else math.inf
    )
    random_seed_photon_deviation = (
        float(
            random_seed[
                "weighted_photons_ge_1keV_rel_to_baseline_max_abs_deviation"
            ]
        )
        if random_seed
        else math.inf
    )
    measured = (
        bool(rows)
        and bool(run_rows)
        and random_seed is not None
        and seed_modes == {"stratified"}
        and max_electron_cap <= 10_000
        and max_photon_cap <= 10_000
    )
    return [
        metric(
            "sensitivity.stratified_seed_convergence_screen",
            bool_status(measured),
            {
                "groups": sorted({row.get("group") for row in rows}),
                "seed_sampling_modes": sorted(seed_modes),
                "run_count": len(run_rows),
                "max_active_electron_cap": max_electron_cap,
                "max_active_photon_cap": max_photon_cap,
                "random_seed_electron_max_rel_deviation": random_seed_electron_deviation,
                "random_seed_photon_max_rel_deviation": random_seed_photon_deviation,
            },
            "stratified source convergence screen measured under <=10000 macro-particle caps",
            "Phase 6 requires random-seed and macro-particle sensitivity evidence. This screen measures a deterministic stratified source option separately from the default random source sampler, with weighted physical counts and macro-particle caps preserved.",
            path,
        )
    ]


def stratified_transport_convergence_metrics(path: Path) -> list[Metric]:
    if not path.exists():
        return [
            metric(
                "sensitivity.stratified_transport_convergence_screen",
                "missing",
                "missing",
                "stratified source and transport convergence screen",
                "A RAM-light deterministic source/transport convergence screen has not been generated.",
                path,
            )
        ]

    rows = load_csv(path)
    run_path = path.with_name("convergence_runs.csv")
    run_rows = load_csv(run_path) if run_path.exists() else []
    random_seed = next((row for row in rows if row.get("group") == "random_seed"), None)
    seed_modes = {
        row.get("seed_sampling_mode")
        for row in run_rows
        if row.get("seed_sampling_mode")
    }
    transport_modes = {
        row.get("transport_sampling_mode")
        for row in run_rows
        if row.get("transport_sampling_mode")
    }
    max_electron_cap = max(
        (float(row.get("max_active_electron_mps", 0.0) or 0.0) for row in run_rows),
        default=0.0,
    )
    max_photon_cap = max(
        (float(row.get("max_active_photon_mps", 0.0) or 0.0) for row in run_rows),
        default=0.0,
    )

    def deviation(key: str) -> float:
        if not random_seed:
            return math.inf
        try:
            return float(random_seed[key])
        except (KeyError, TypeError, ValueError):
            return math.inf

    random_seed_electron_deviation = deviation(
        "weighted_high_energy_electrons_ge_1MeV_rel_to_baseline_max_abs_deviation"
    )
    random_seed_photon_deviation = deviation(
        "weighted_photons_ge_1keV_rel_to_baseline_max_abs_deviation"
    )
    random_seed_density_deviation = deviation(
        "max_low_energy_density_m3_rel_to_baseline_max_abs_deviation"
    )
    random_seed_field_deviation = deviation(
        "mean_acceleration_field_fraction_rel_to_baseline_max_abs_deviation"
    )
    groups = sorted({row.get("group") for row in rows})
    measured = (
        bool(rows)
        and bool(run_rows)
        and random_seed is not None
        and seed_modes == {"stratified"}
        and transport_modes == {"stratified"}
        and max_electron_cap <= 10_000
        and max_photon_cap <= 10_000
        and random_seed_electron_deviation <= 1.0e-12
        and random_seed_photon_deviation <= 1.0e-12
        and random_seed_density_deviation <= 1.0e-12
        and random_seed_field_deviation <= 1.0e-12
    )
    return [
        metric(
            "sensitivity.stratified_transport_convergence_screen",
            bool_status(measured),
            {
                "groups": groups,
                "seed_sampling_modes": sorted(seed_modes),
                "transport_sampling_modes": sorted(transport_modes),
                "run_count": len(run_rows),
                "max_active_electron_cap": max_electron_cap,
                "max_active_photon_cap": max_photon_cap,
                "random_seed_electron_max_rel_deviation": random_seed_electron_deviation,
                "random_seed_photon_max_rel_deviation": random_seed_photon_deviation,
                "random_seed_density_max_rel_deviation": random_seed_density_deviation,
                "random_seed_field_max_rel_deviation": random_seed_field_deviation,
            },
            "deterministic source and transport convergence screen under <=10000 macro-particle caps",
            (
                "Phase 6 requires separating numerical convergence from stochastic "
                "sampling noise. This screen repeats the reduced convergence matrix "
                "with stratified source and stratified transport sampling, while "
                "preserving the non-promoting status of the reduced candidate."
            ),
            path,
        )
    ]


def rng_variance_decomposition_metrics(path: Path) -> list[Metric]:
    if not path.exists():
        return [
            metric(
                "sensitivity.rng_variance_decomposition_screen",
                "fail",
                "missing",
                "RNG variance decomposition screen",
                "A RAM-bounded source-vs-transport RNG variance attribution screen has not been generated.",
                path,
            )
        ]

    payload = load_json(path)
    rows = payload.get("summary", [])
    by_scenario = {row.get("scenario"): row for row in rows}

    required = {
        "random_source_with_transport_diffusion",
        "stratified_source_with_transport_diffusion",
        "stratified_source_stratified_transport_diffusion",
        "random_source_no_transport_diffusion",
        "stratified_source_no_transport_diffusion",
    }

    def value(scenario: str, key: str, default: float = math.inf) -> float:
        try:
            return float(by_scenario.get(scenario, {}).get(key, default))
        except (TypeError, ValueError):
            return default

    random_diff_e = value(
        "random_source_with_transport_diffusion",
        "weighted_high_energy_electrons_ge_1MeV_max_rel_spread",
    )
    random_diff_g = value(
        "random_source_with_transport_diffusion",
        "weighted_photons_ge_1keV_max_rel_spread",
    )
    strat_diff_e = value(
        "stratified_source_with_transport_diffusion",
        "weighted_high_energy_electrons_ge_1MeV_max_rel_spread",
    )
    strat_diff_g = value(
        "stratified_source_with_transport_diffusion",
        "weighted_photons_ge_1keV_max_rel_spread",
    )
    random_no_diff_e = value(
        "random_source_no_transport_diffusion",
        "weighted_high_energy_electrons_ge_1MeV_max_rel_spread",
    )
    deterministic_e = value(
        "stratified_source_no_transport_diffusion",
        "weighted_high_energy_electrons_ge_1MeV_max_rel_spread",
    )
    deterministic_transport_e = value(
        "stratified_source_stratified_transport_diffusion",
        "weighted_high_energy_electrons_ge_1MeV_max_rel_spread",
    )
    deterministic_g = value(
        "stratified_source_no_transport_diffusion",
        "weighted_photons_ge_1keV_max_rel_spread",
    )
    deterministic_transport_g = value(
        "stratified_source_stratified_transport_diffusion",
        "weighted_photons_ge_1keV_max_rel_spread",
    )
    deterministic_density = value(
        "stratified_source_no_transport_diffusion",
        "max_low_energy_density_m3_max_rel_spread",
    )
    deterministic_transport_density = value(
        "stratified_source_stratified_transport_diffusion",
        "max_low_energy_density_m3_max_rel_spread",
    )
    peak_e = max(
        (
            value(str(row.get("scenario")), "max_peak_active_electron_macro_particles", 0.0)
            for row in rows
        ),
        default=math.inf,
    )
    peak_g = max(
        (
            value(str(row.get("scenario")), "max_peak_active_photon_macro_particles", 0.0)
            for row in rows
        ),
        default=math.inf,
    )

    measured = (
        payload.get("status") == "variance_attribution_only_not_final_promotion"
        and required.issubset(by_scenario)
        and len(payload.get("rates_per_s", [])) >= 2
        and len(payload.get("random_seeds", [])) >= 3
        and peak_e <= 10_000
        and peak_g <= 10_000
        and deterministic_e <= 1.0e-12
        and deterministic_g <= 1.0e-12
        and deterministic_density <= 1.0e-12
        and deterministic_transport_e <= 1.0e-12
        and deterministic_transport_g <= 1.0e-12
        and deterministic_transport_density <= 1.0e-12
        and strat_diff_e < random_diff_e
        and strat_diff_g < random_diff_g
        and random_no_diff_e < random_diff_e
    )
    return [
        metric(
            "sensitivity.rng_variance_decomposition_screen",
            bool_status(measured),
            {
                "status": payload.get("status"),
                "scenarios": sorted(str(key) for key in by_scenario),
                "rates": len(payload.get("rates_per_s", [])),
                "seeds": len(payload.get("random_seeds", [])),
                "random_source_diffusion_electron_spread": random_diff_e,
                "random_source_diffusion_photon_spread": random_diff_g,
                "stratified_source_diffusion_electron_spread": strat_diff_e,
                "stratified_source_diffusion_photon_spread": strat_diff_g,
                "random_source_no_diffusion_electron_spread": random_no_diff_e,
                "stratified_no_diffusion_electron_spread": deterministic_e,
                "stratified_no_diffusion_photon_spread": deterministic_g,
                "stratified_no_diffusion_density_spread": deterministic_density,
                "stratified_transport_diffusion_electron_spread": deterministic_transport_e,
                "stratified_transport_diffusion_photon_spread": deterministic_transport_g,
                "stratified_transport_diffusion_density_spread": deterministic_transport_density,
                "max_peak_active_electron_macro_particles": peak_e,
                "max_peak_active_photon_macro_particles": peak_g,
            },
            "source-vs-transport RNG variance attribution under <=10000 macro-particle caps",
            (
                "Phase 6 convergence failures need a variance attribution screen. "
                "This diagnostic keeps the macro-particle cap fixed, separates "
                "source-placement noise from transport/diffusion RNG, and preserves "
                "the non-promoting status of the reduced candidate."
            ),
            path,
        )
    ]


def macro_representation_metrics(path: Path) -> list[Metric]:
    if not path.exists():
        return [
            metric(
                "sensitivity.macro_representation_screen",
                "fail",
                "missing",
                "macro-particle representation sensitivity screen",
                (
                    "A RAM-bounded cap/merge/split sensitivity screen is needed "
                    "before treating reduced self-quenching results as robust."
                ),
                path,
            )
        ]

    payload = load_json(path)
    groups = set(str(group) for group in payload.get("groups", []))
    summary_rows = payload.get("summary", [])
    by_group = {str(row.get("group")): row for row in summary_rows}

    def max_value(key: str) -> float:
        values = []
        for row in summary_rows:
            try:
                values.append(float(row.get(key, 0.0) or 0.0))
            except (TypeError, ValueError):
                values.append(math.inf)
        return max(values, default=math.inf)

    max_active_e = max_value("max_active_electron_mps")
    max_active_g = max_value("max_active_photon_mps")
    peak_e = float(payload.get("max_peak_active_electron_macro_particles", math.inf))
    peak_g = float(payload.get("max_peak_active_photon_macro_particles", math.inf))

    def deviation(group: str, metric_name: str) -> float:
        try:
            return float(by_group.get(group, {}).get(metric_name, math.inf))
        except (TypeError, ValueError):
            return math.inf

    required_groups = {
        "baseline",
        "macro_cap",
        "merge_cell",
        "merge_strategy",
        "split_weight",
    }
    measured = (
        payload.get("status") == "macro_representation_attribution_only_not_final_promotion"
        and required_groups.issubset(groups)
        and int(payload.get("run_count", 0) or 0) >= 7
        and max_active_e <= 10_000
        and max_active_g <= 10_000
        and peak_e <= 10_000
        and peak_g <= 10_000
    )
    return [
        metric(
            "sensitivity.macro_representation_screen",
            bool_status(measured),
            {
                "status": payload.get("status"),
                "groups": sorted(groups),
                "run_count": payload.get("run_count"),
                "max_active_electron_mps": max_active_e,
                "max_active_photon_mps": max_active_g,
                "peak_active_electron_macro_particles": peak_e,
                "peak_active_photon_macro_particles": peak_g,
                "macro_cap_electron_max_abs_deviation": deviation(
                    "macro_cap",
                    "weighted_high_energy_electrons_ge_1MeV_rel_to_baseline_max_abs_deviation",
                ),
                "merge_cell_electron_max_abs_deviation": deviation(
                    "merge_cell",
                    "weighted_high_energy_electrons_ge_1MeV_rel_to_baseline_max_abs_deviation",
                ),
                "merge_strategy_electron_max_abs_deviation": deviation(
                    "merge_strategy",
                    "weighted_high_energy_electrons_ge_1MeV_rel_to_baseline_max_abs_deviation",
                ),
                "split_weight_electron_max_abs_deviation": deviation(
                    "split_weight",
                    "weighted_high_energy_electrons_ge_1MeV_rel_to_baseline_max_abs_deviation",
                ),
                "macro_cap_density_max_abs_deviation": deviation(
                    "macro_cap",
                    "max_low_energy_density_m3_rel_to_baseline_max_abs_deviation",
                ),
                "merge_cell_density_max_abs_deviation": deviation(
                    "merge_cell",
                    "max_low_energy_density_m3_rel_to_baseline_max_abs_deviation",
                ),
                "merge_strategy_density_max_abs_deviation": deviation(
                    "merge_strategy",
                    "max_low_energy_density_m3_rel_to_baseline_max_abs_deviation",
                ),
                "split_weight_density_max_abs_deviation": deviation(
                    "split_weight",
                    "max_low_energy_density_m3_rel_to_baseline_max_abs_deviation",
                ),
            },
            "cap, merge-cell, merge-strategy, and split-weight sensitivity measured under <=10000 macro-particle caps",
            (
                "This is attribution evidence only. Large deviations indicate "
                "the reduced result remains representation-sensitive and should "
                "not be promoted as converged paper-level evidence."
            ),
            path,
        )
    ]


def systematic_resample_convergence_metrics(path: Path) -> list[Metric]:
    if not path.exists():
        return [
            metric(
                "sensitivity.systematic_resample_convergence_screen",
                "fail",
                "missing",
                "systematic-resample convergence screen",
                (
                    "The improved macro-particle resampling strategy needs its "
                    "own RAM-bounded convergence screen before it can inform the "
                    "final solver path."
                ),
                path,
            )
        ]

    rows = load_csv(path)
    run_path = path.with_name("convergence_runs.csv")
    run_rows = load_csv(run_path) if run_path.exists() else []
    by_group = {str(row.get("group")): row for row in rows}
    seed_modes = {
        row.get("seed_sampling_mode")
        for row in run_rows
        if row.get("seed_sampling_mode")
    }
    transport_modes = {
        row.get("transport_sampling_mode")
        for row in run_rows
        if row.get("transport_sampling_mode")
    }
    merge_strategies = {
        row.get("merge_strategy")
        for row in run_rows
        if row.get("merge_strategy")
    }
    max_electron_cap = max(
        (float(row.get("max_active_electron_mps", 0.0) or 0.0) for row in run_rows),
        default=0.0,
    )
    max_photon_cap = max(
        (float(row.get("max_active_photon_mps", 0.0) or 0.0) for row in run_rows),
        default=0.0,
    )

    def deviation(group: str, key: str) -> float:
        try:
            return float(by_group.get(group, {}).get(key, math.inf))
        except (TypeError, ValueError):
            return math.inf

    e_key = "weighted_high_energy_electrons_ge_1MeV_rel_to_baseline_max_abs_deviation"
    g_key = "weighted_photons_ge_1keV_rel_to_baseline_max_abs_deviation"
    density_key = "max_low_energy_density_m3_rel_to_baseline_max_abs_deviation"
    field_key = "mean_acceleration_field_fraction_rel_to_baseline_max_abs_deviation"
    macro_weight_e = deviation("macro_weight_cap", e_key)
    macro_weight_g = deviation("macro_weight_cap", g_key)
    timestep_e = deviation("timestep", e_key)
    timestep_g = deviation("timestep", g_key)
    substep_e = deviation("collision_substep", e_key)
    substep_g = deviation("collision_substep", g_key)
    grid_e = deviation("grid", e_key)
    grid_g = deviation("grid", g_key)
    grid_density = deviation("grid", density_key)
    grid_field = deviation("grid", field_key)
    random_seed_e = deviation("random_seed", e_key)
    random_seed_g = deviation("random_seed", g_key)

    measured = (
        bool(rows)
        and bool(run_rows)
        and seed_modes == {"stratified"}
        and transport_modes == {"stratified"}
        and merge_strategies == {"systematic_resample"}
        and max_electron_cap <= 10_000
        and max_photon_cap <= 10_000
        and random_seed_e <= 1.0e-12
        and random_seed_g <= 1.0e-12
        and macro_weight_e <= 0.2
        and macro_weight_g <= 0.2
        and timestep_e <= 0.2
        and timestep_g <= 0.2
        and substep_e <= 0.2
        and substep_g <= 0.2
        and grid_e > 0.2
    )
    return [
        metric(
            "sensitivity.systematic_resample_convergence_screen",
            bool_status(measured),
            {
                "groups": sorted(by_group),
                "run_count": len(run_rows),
                "seed_sampling_modes": sorted(seed_modes),
                "transport_sampling_modes": sorted(transport_modes),
                "merge_strategies": sorted(merge_strategies),
                "max_active_electron_cap": max_electron_cap,
                "max_active_photon_cap": max_photon_cap,
                "random_seed_electron_deviation": random_seed_e,
                "random_seed_photon_deviation": random_seed_g,
                "macro_weight_electron_deviation": macro_weight_e,
                "macro_weight_photon_deviation": macro_weight_g,
                "timestep_electron_deviation": timestep_e,
                "timestep_photon_deviation": timestep_g,
                "collision_substep_electron_deviation": substep_e,
                "collision_substep_photon_deviation": substep_g,
                "grid_electron_deviation": grid_e,
                "grid_photon_deviation": grid_g,
                "grid_density_deviation": grid_density,
                "grid_field_deviation": grid_field,
            },
            "systematic-resample convergence screen under <=10000 macro-particle caps, with remaining grid sensitivity exposed",
            (
                "This screen is non-promoting evidence. It shows that systematic "
                "weighted resampling reduces macro-weight/timestep/substep "
                "count sensitivity, while grid sensitivity still blocks "
                "paper-level convergence."
            ),
            path,
        )
    ]


def systematic_resample_scan_metrics(
    scan_path: Path,
    targets: dict[str, Any],
    analytic: dict[str, Any],
) -> list[Metric]:
    if not scan_path.exists():
        return [
            metric(
                "sensitivity.systematic_resample_scan_screen",
                "fail",
                "missing",
                "systematic-resample nine-rate scan",
                "A complete nine-rate systematic-resample scan has not been generated.",
                scan_path,
            )
        ]

    rows = sorted(load_csv(scan_path), key=lambda row: float(row["injection_rate_per_s"]))
    config_path = scan_path.parent / "config.json"
    config = load_json(config_path) if config_path.exists() else {}
    target_bands = targets["derived_bands"]
    strongest_target_injected = float(analytic["strongest_case_injected_physical_electrons"])
    near_strongest = nearest_row(rows, "injected_physical_electrons", strongest_target_injected)
    max_density = max(float(row["max_low_energy_density_m3"]) for row in rows)
    transition_observed = first_rate_exceeding(rows, "max_low_energy_density_m3", 1.0e14)
    transition_target = float(target_bands["first_rate_exceeding_1e14_per_s"])
    transition_decades = (
        abs(math.log10(transition_observed / transition_target))
        if transition_observed is not None
        else math.inf
    )
    figure2_factor = factor_error_value(
        max_density,
        float(target_bands["figure2_max_density_m3"]),
    )
    figure4_e_factor = factor_error_value(
        float(near_strongest["weighted_high_energy_electrons_ge_1MeV"]),
        float(target_bands["figure4_electron_count_near_5e15_injected"]),
    )
    figure4_g_factor = factor_error_value(
        float(near_strongest["weighted_photons_ge_1keV"]),
        float(target_bands["figure4_photon_count_near_5e15_injected"]),
    )
    max_electron_mps = max(float(row["macro_high_energy_electrons"]) for row in rows)
    max_photon_mps = max(float(row["macro_photons"]) for row in rows)
    rates = {float(row["injection_rate_per_s"]) for row in rows}
    expected_rates = set(injection_rates()) if "injection_rates" in globals() else set()
    complete = len(rows) == 9 and (not expected_rates or rates == expected_rates)
    measured = (
        complete
        and config.get("merge_strategy") == "systematic_resample"
        and config.get("seed_sampling_mode") == "stratified"
        and config.get("transport_sampling_mode") == "stratified"
        and max_electron_mps <= 10_000
        and max_photon_mps <= 10_000
    )
    return [
        metric(
            "sensitivity.systematic_resample_scan_screen",
            bool_status(measured),
            {
                "rates": len(rows),
                "merge_strategy": config.get("merge_strategy"),
                "seed_sampling_mode": config.get("seed_sampling_mode"),
                "transport_sampling_mode": config.get("transport_sampling_mode"),
                "max_electron_macro_particles": max_electron_mps,
                "max_photon_macro_particles": max_photon_mps,
                "figure2_density_factor": figure2_factor,
                "transition_decade_error": transition_decades,
                "figure4_electron_factor": figure4_e_factor,
                "figure4_photon_factor": figure4_g_factor,
                "strongest_mean_field_fraction": float(
                    rows[-1]["mean_acceleration_field_fraction"]
                ),
                "strongest_fraction_below_50pct_field": float(
                    rows[-1]["fraction_acceleration_cells_below_50pct_field"]
                ),
                "paper_target_gaps_remaining": [
                    "figure4_electron_count_factor2",
                    "figure3_electron_final_endpoint_factor2_all_rates",
                    "figure3_photon_final_endpoint_factor2_all_rates",
                ],
            },
            "complete systematic-resample nine-rate scan measured without paper-run promotion",
            (
                "The scan improves Figure 2 density and transition-rate behavior "
                "while retaining explicit Figure 3/Figure 4 electron gaps. It is "
                "sensitivity evidence, not an accepted final paper scan."
            ),
            scan_path,
        )
    ]


def linear_grid_coupling_metrics(
    convergence_path: Path,
    scan_path: Path,
    targets: dict[str, Any],
    analytic: dict[str, Any],
) -> list[Metric]:
    output: list[Metric] = []
    if not convergence_path.exists():
        output.append(
            metric(
                "sensitivity.linear_particle_grid_convergence_screen",
                "fail",
                "missing",
                "linear particle-grid convergence screen",
                "A linear particle-grid coupling convergence screen has not been generated.",
                convergence_path,
            )
        )
    else:
        rows = load_csv(convergence_path)
        run_path = convergence_path.with_name("convergence_runs.csv")
        run_rows = load_csv(run_path) if run_path.exists() else []
        by_group = {str(row.get("group")): row for row in rows}
        couplings = {
            row.get("particle_grid_coupling")
            for row in run_rows
            if row.get("particle_grid_coupling")
        }
        strategies = {
            row.get("merge_strategy")
            for row in run_rows
            if row.get("merge_strategy")
        }

        def deviation(group: str, key: str) -> float:
            try:
                return float(by_group.get(group, {}).get(key, math.inf))
            except (TypeError, ValueError):
                return math.inf

        e_key = "weighted_high_energy_electrons_ge_1MeV_rel_to_baseline_max_abs_deviation"
        g_key = "weighted_photons_ge_1keV_rel_to_baseline_max_abs_deviation"
        density_key = "max_low_energy_density_m3_rel_to_baseline_max_abs_deviation"
        field_key = "mean_acceleration_field_fraction_rel_to_baseline_max_abs_deviation"
        measured = (
            bool(rows)
            and bool(run_rows)
            and couplings == {"linear"}
            and strategies == {"systematic_resample"}
        )
        output.append(
            metric(
                "sensitivity.linear_particle_grid_convergence_screen",
                bool_status(measured),
                {
                    "groups": sorted(by_group),
                    "run_count": len(run_rows),
                    "particle_grid_couplings": sorted(couplings),
                    "merge_strategies": sorted(strategies),
                    "macro_weight_electron_deviation": deviation("macro_weight_cap", e_key),
                    "macro_weight_photon_deviation": deviation("macro_weight_cap", g_key),
                    "timestep_electron_deviation": deviation("timestep", e_key),
                    "timestep_photon_deviation": deviation("timestep", g_key),
                    "collision_substep_electron_deviation": deviation("collision_substep", e_key),
                    "collision_substep_photon_deviation": deviation("collision_substep", g_key),
                    "grid_electron_deviation": deviation("grid", e_key),
                    "grid_photon_deviation": deviation("grid", g_key),
                    "grid_density_deviation": deviation("grid", density_key),
                    "grid_field_deviation": deviation("grid", field_key),
                },
                "linear particle-grid coupling screen measured; convergence remains blocked",
                (
                    "This is attribution evidence only. Linear particle-grid "
                    "coupling improves some high-rate target factors but worsens "
                    "timestep/substep sensitivity and does not solve grid convergence."
                ),
                convergence_path,
            )
        )

    if not scan_path.exists():
        output.append(
            metric(
                "sensitivity.linear_particle_grid_scan_screen",
                "fail",
                "missing",
                "linear particle-grid nine-rate scan",
                "A complete nine-rate linear particle-grid scan has not been generated.",
                scan_path,
            )
        )
        return output

    rows = sorted(load_csv(scan_path), key=lambda row: float(row["injection_rate_per_s"]))
    config_path = scan_path.parent / "config.json"
    config = load_json(config_path) if config_path.exists() else {}
    target_bands = targets["derived_bands"]
    strongest_target_injected = float(analytic["strongest_case_injected_physical_electrons"])
    near_strongest = nearest_row(rows, "injected_physical_electrons", strongest_target_injected)
    max_density = max(float(row["max_low_energy_density_m3"]) for row in rows)
    transition_observed = first_rate_exceeding(rows, "max_low_energy_density_m3", 1.0e14)
    transition_target = float(target_bands["first_rate_exceeding_1e14_per_s"])
    transition_decades = (
        abs(math.log10(transition_observed / transition_target))
        if transition_observed is not None
        else math.inf
    )
    figure2_factor = factor_error_value(
        max_density,
        float(target_bands["figure2_max_density_m3"]),
    )
    figure4_e_factor = factor_error_value(
        float(near_strongest["weighted_high_energy_electrons_ge_1MeV"]),
        float(target_bands["figure4_electron_count_near_5e15_injected"]),
    )
    figure4_g_factor = factor_error_value(
        float(near_strongest["weighted_photons_ge_1keV"]),
        float(target_bands["figure4_photon_count_near_5e15_injected"]),
    )
    max_electron_mps = max(float(row["macro_high_energy_electrons"]) for row in rows)
    max_photon_mps = max(float(row["macro_photons"]) for row in rows)
    measured = (
        len(rows) == 9
        and config.get("particle_grid_coupling") == "linear"
        and config.get("merge_strategy") == "systematic_resample"
        and max_electron_mps <= 10_000
        and max_photon_mps <= 10_000
    )
    output.append(
        metric(
            "sensitivity.linear_particle_grid_scan_screen",
            bool_status(measured),
            {
                "rates": len(rows),
                "particle_grid_coupling": config.get("particle_grid_coupling"),
                "merge_strategy": config.get("merge_strategy"),
                "max_electron_macro_particles": max_electron_mps,
                "max_photon_macro_particles": max_photon_mps,
                "figure2_density_factor": figure2_factor,
                "transition_decade_error": transition_decades,
                "figure4_electron_factor": figure4_e_factor,
                "figure4_photon_factor": figure4_g_factor,
                "strongest_mean_field_fraction": float(
                    rows[-1]["mean_acceleration_field_fraction"]
                ),
                "strongest_fraction_below_50pct_field": float(
                    rows[-1]["fraction_acceleration_cells_below_50pct_field"]
                ),
                "paper_target_gaps_remaining": [
                    "figure3_photon_final_endpoint_factor2_all_rates",
                ],
            },
            "complete linear particle-grid nine-rate scan measured without paper-run promotion",
            (
                "The scan is close to several target factors but remains "
                "non-promoting because the corresponding convergence screen "
                "does not pass grid/timestep/substep tolerances."
            ),
            scan_path,
        )
    )
    return output


def boundary_sensitivity_metrics(path: Path) -> list[Metric]:
    if not path.exists():
        return [
            metric(
                "sensitivity.boundary_condition_screen",
                "fail",
                "missing",
                "boundary/domain-size sensitivity measured",
                "The plan requires boundary-condition sensitivity; no reduced boundary/domain-size screen was found.",
                path,
            )
        ]

    payload = load_json(path)
    cap = float(payload.get("macro_particle_cap", 0.0) or 0.0)
    max_macro_electrons = float(payload.get("max_macro_electrons", math.inf) or math.inf)
    max_macro_photons = float(payload.get("max_macro_photons", math.inf) or math.inf)
    semantics = str(payload.get("macro_particle_semantics", "")).lower()
    variants = payload.get("variants", [])
    deviations = payload.get("max_relative_deviations", {})
    measured = (
        payload.get("status") == "pass"
        and payload.get("nominal_variant") in variants
        and int(payload.get("variant_count", 0) or 0) >= 5
        and isinstance(deviations, dict)
        and bool(deviations)
        and cap > 0.0
        and max_macro_electrons <= cap
        and max_macro_photons <= cap
        and "weighted" in semantics
        and "macro" in semantics
    )
    return [
        metric(
            "sensitivity.boundary_condition_screen",
            bool_status(measured),
            {
                "variant_count": payload.get("variant_count"),
                "variants": variants,
                "max_relative_deviations": deviations,
                "max_macro_electrons": max_macro_electrons,
                "max_macro_photons": max_macro_photons,
                "macro_particle_cap": cap,
            },
            "boundary/domain-size sensitivity measured with weighted macro-particle caps",
            "Phase 6 requires boundary-condition sensitivity. The reduced screen varies radial/top extents and reports weighted physical counts separately from macro-particle counts.",
            path,
        )
    ]


def cutoff_sensitivity_metrics(path: Path) -> list[Metric]:
    if not path.exists():
        return [
            metric(
                "sensitivity.low_energy_cutoff_screen",
                "fail",
                "missing",
                "0.5/1/2 keV low-energy cutoff sensitivity measured",
                "The plan requires low-energy cutoff sensitivity; no reduced cutoff screen was found.",
                path,
            )
        ]

    payload = load_json(path)
    cap = float(payload.get("macro_particle_cap", 0.0) or 0.0)
    max_macro_electrons = float(payload.get("max_macro_electrons", math.inf) or math.inf)
    max_macro_photons = float(payload.get("max_macro_photons", math.inf) or math.inf)
    semantics = str(payload.get("macro_particle_semantics", "")).lower()
    cutoffs = {float(value) for value in payload.get("cutoffs_eV", [])}
    rates = payload.get("rates_per_s", [])
    deviations = payload.get("max_relative_deviations", {})
    measured = (
        payload.get("status") == "pass"
        and {500.0, 1_000.0, 2_000.0}.issubset(cutoffs)
        and int(payload.get("case_count", 0) or 0) >= 6
        and len(rates) >= 2
        and isinstance(deviations, dict)
        and bool(deviations)
        and cap > 0.0
        and max_macro_electrons <= cap
        and max_macro_photons <= cap
        and "weighted" in semantics
        and "macro" in semantics
    )
    return [
        metric(
            "sensitivity.low_energy_cutoff_screen",
            bool_status(measured),
            {
                "case_count": payload.get("case_count"),
                "rates_per_s": rates,
                "cutoffs_eV": sorted(cutoffs),
                "max_relative_deviations": deviations,
                "max_macro_electrons": max_macro_electrons,
                "max_macro_photons": max_macro_photons,
                "macro_particle_cap": cap,
            },
            "0.5/1/2 keV low-energy cutoff sensitivity measured with weighted macro-particle caps",
            "Phase 6 requires sensitivity around the 1 keV low/high-energy split. The reduced screen varies the cutoff and reports weighted physical counts separately from macro-particle counts.",
            path,
        )
    ]


def substep_sensitivity_metrics(path: Path) -> list[Metric]:
    if not path.exists():
        return [
            metric(
                "sensitivity.collision_substep_screen",
                "fail",
                "missing",
                "1/2/4 source-collision substep sensitivity measured",
                "The plan requires collision-substep sensitivity; no reduced substep screen was found.",
                path,
            )
        ]

    payload = load_json(path)
    cap = float(payload.get("macro_particle_cap", 0.0) or 0.0)
    max_macro_electrons = float(payload.get("max_macro_electrons", math.inf) or math.inf)
    max_macro_photons = float(payload.get("max_macro_photons", math.inf) or math.inf)
    semantics = str(payload.get("macro_particle_semantics", "")).lower()
    substeps = {int(value) for value in payload.get("collision_substeps", [])}
    rates = payload.get("rates_per_s", [])
    deviations = payload.get("max_relative_deviations", {})
    measured = (
        payload.get("status") == "pass"
        and {1, 2, 4}.issubset(substeps)
        and int(payload.get("case_count", 0) or 0) >= 6
        and len(rates) >= 2
        and isinstance(deviations, dict)
        and bool(deviations)
        and cap > 0.0
        and max_macro_electrons <= cap
        and max_macro_photons <= cap
        and "weighted" in semantics
        and "macro" in semantics
    )
    return [
        metric(
            "sensitivity.collision_substep_screen",
            bool_status(measured),
            {
                "case_count": payload.get("case_count"),
                "rates_per_s": rates,
                "collision_substeps": sorted(substeps),
                "max_relative_deviations": deviations,
                "max_macro_electrons": max_macro_electrons,
                "max_macro_photons": max_macro_photons,
                "macro_particle_cap": cap,
            },
            "1/2/4 source-collision substep sensitivity measured with weighted macro-particle caps",
            "Phase 6 requires collision-substep sensitivity. The reduced screen varies source/field/growth/move substeps and reports weighted physical counts separately from macro-particle counts.",
            path,
        )
    ]


def escape_sensitivity_metrics(path: Path) -> list[Metric]:
    if not path.exists():
        return [
            metric(
                "sensitivity.particle_escape_screen",
                "fail",
                "missing",
                "absorbing/reflected/clamped particle escape sensitivity measured",
                "The plan requires particle escape treatment sensitivity; no reduced escape screen was found.",
                path,
            )
        ]

    payload = load_json(path)
    cap = float(payload.get("macro_particle_cap", 0.0) or 0.0)
    max_macro_electrons = float(payload.get("max_macro_electrons", math.inf) or math.inf)
    max_macro_photons = float(payload.get("max_macro_photons", math.inf) or math.inf)
    semantics = str(payload.get("macro_particle_semantics", "")).lower()
    modes = {str(value) for value in payload.get("particle_escape_modes", [])}
    rates = payload.get("rates_per_s", [])
    deviations = payload.get("max_relative_deviations", {})
    required_modes = {"absorb", "radial_reflect", "top_clamp", "radial_reflect_top_clamp"}
    measured = (
        payload.get("status") == "pass"
        and required_modes.issubset(modes)
        and int(payload.get("case_count", 0) or 0) >= 8
        and len(rates) >= 2
        and isinstance(deviations, dict)
        and bool(deviations)
        and cap > 0.0
        and max_macro_electrons <= cap
        and max_macro_photons <= cap
        and "weighted" in semantics
        and "macro" in semantics
    )
    return [
        metric(
            "sensitivity.particle_escape_screen",
            bool_status(measured),
            {
                "case_count": payload.get("case_count"),
                "rates_per_s": rates,
                "particle_escape_modes": sorted(modes),
                "max_relative_deviations": deviations,
                "max_macro_electrons": max_macro_electrons,
                "max_macro_photons": max_macro_photons,
                "macro_particle_cap": cap,
            },
            "absorbing/reflected/clamped particle escape sensitivity measured with weighted macro-particle caps",
            "Phase 6 requires particle escape treatment sensitivity. The reduced screen varies escape handling and reports weighted physical counts separately from macro-particle counts.",
            path,
        )
    ]


def photon_transport_sensitivity_metrics(path: Path) -> list[Metric]:
    if not path.exists():
        return [
            metric(
                "sensitivity.photon_transport_physics_screen",
                "fail",
                "missing",
                "same-setup photon transport sensitivity measured",
                "The plan requires independent assessment of photon-production behavior; no bounded photon-transport sensitivity package was found.",
                path,
            )
        ]

    payload = load_json(path)
    cap_electrons = float(payload.get("macro_particle_cap_electrons", 0.0) or 0.0)
    cap_photons = float(payload.get("macro_particle_cap_photons", 0.0) or 0.0)
    max_macro_electrons = float(payload.get("max_macro_electrons", math.inf) or math.inf)
    max_macro_photons = float(payload.get("max_macro_photons", math.inf) or math.inf)
    semantics = str(payload.get("macro_particle_semantics", "")).lower()
    rates = payload.get("rates_per_s", [])
    variants = {str(value) for value in payload.get("variants", [])}
    summaries = payload.get("variant_summaries", {})
    references = payload.get("physics_reference_tables", {})
    required_variants = {
        "candidate_monoenergetic_fixed_attenuation",
        "seltzer_berger_bethe_heitler_xcom",
    }
    measured = (
        payload.get("status") == "pass"
        and payload.get("promotion_status") == "sensitivity_only_not_final_promotion"
        and required_variants.issubset(variants)
        and int(payload.get("case_count", 0) or 0) >= 6
        and len(rates) >= 3
        and payload.get("same_setup_common_fields_match") is True
        and isinstance(summaries, dict)
        and required_variants.issubset(set(summaries))
        and bool(references.get("seltzer_berger_mixture_csv"))
        and bool(references.get("xcom_air_csv"))
        and cap_electrons > 0.0
        and cap_photons > 0.0
        and max_macro_electrons <= cap_electrons
        and max_macro_photons <= cap_photons
        and "weighted" in semantics
        and "macro" in semantics
    )
    observed = {
        "case_count": payload.get("case_count"),
        "rates_per_s": rates,
        "variants": sorted(variants),
        "same_setup_common_fields_match": payload.get(
            "same_setup_common_fields_match"
        ),
        "variant_summaries": summaries,
        "max_macro_electrons": max_macro_electrons,
        "max_macro_photons": max_macro_photons,
        "macro_particle_cap_electrons": cap_electrons,
        "macro_particle_cap_photons": cap_photons,
    }
    return [
        metric(
            "sensitivity.photon_transport_physics_screen",
            bool_status(measured),
            observed,
            "same-setup photon transport sensitivity measured under weighted macro-particle caps",
            "A bounded photon-physics screen compares the current monoenergetic/fixed-attenuation candidate with Seltzer-Berger spectrum, Bethe-Heitler angular spread, and XCOM attenuation while preserving the common electron-source/field setup.",
            path,
        )
    ]


def density_feedback_candidate_validation_metrics(path: Path) -> list[Metric]:
    if not path.exists():
        return [
            metric(
                "sensitivity.density_feedback_photon_candidate_screen",
                "fail",
                "missing",
                "density-feedback photon candidate validation measured",
                "A separate validation run should test whether the density-feedback/path photon hypothesis passes paper targets without being promoted past convergence.",
                path,
            )
        ]

    payload = load_json(path)
    gate = payload.get("paper_promotion_gate", {})
    target_failures = gate.get("target_failed_metric_ids", [])
    convergence_failures = gate.get("convergence_failed_metric_ids", [])
    target_ready = gate.get("paper_target_gate_ready") is True
    convergence_ready = gate.get("convergence_gate_ready") is True
    required_convergence_failures = {
        "convergence.final_count_tolerance",
        "convergence.field_density_tolerance",
    }
    measured = (
        target_ready
        and not convergence_ready
        and not target_failures
        and required_convergence_failures.issubset(set(convergence_failures))
        and int(payload.get("run_count", 0) or 0) == 9
    )
    observed = {
        "paper_target_gate_ready": target_ready,
        "target_failed_metric_ids": target_failures,
        "convergence_gate_ready": convergence_ready,
        "convergence_failed_metric_ids": convergence_failures,
        "scan_summary_path": gate.get("scan_summary_path"),
        "convergence_summary_path": gate.get("convergence_summary_path"),
        "run_count": payload.get("run_count"),
        "validated_run_count": payload.get("validated_run_count"),
    }
    return [
        metric(
            "sensitivity.density_feedback_photon_candidate_screen",
            bool_status(measured),
            observed,
            "paper target gate passes while convergence gate remains non-promoting",
            (
                "The opt-in low-energy-density/path photon-yield hypothesis is "
                "validated as a bounded target-improving screen: it removes the "
                "Figure 3 photon endpoint failure, but final-count and "
                "field/density convergence still block final paper promotion."
            ),
            path,
        )
    ]


def smoothed_density_feedback_candidate_validation_metrics(path: Path) -> list[Metric]:
    if not path.exists():
        return [
            metric(
                "sensitivity.smoothed_density_feedback_candidate_screen",
                "fail",
                "missing",
                "smoothed density-feedback candidate validation measured",
                "A separate validation run should test whether finite-width low-energy source smoothing preserves paper targets and convergence under weighted macro-particle caps.",
                path,
            )
        ]

    payload = load_json(path)
    gate = payload.get("paper_promotion_gate", {})
    target_failures = gate.get("target_failed_metric_ids", [])
    convergence_failures = gate.get("convergence_failed_metric_ids", [])
    target_ready = gate.get("paper_target_gate_ready") is True
    convergence_ready = gate.get("convergence_gate_ready") is True
    measured = (
        target_ready
        and convergence_ready
        and not target_failures
        and not convergence_failures
        and int(payload.get("run_count", 0) or 0) == 9
        and int(payload.get("validated_run_count", 0) or 0) == 0
    )
    observed = {
        "paper_target_gate_ready": target_ready,
        "target_failed_metric_ids": target_failures,
        "convergence_gate_ready": convergence_ready,
        "convergence_failed_metric_ids": convergence_failures,
        "scan_summary_path": gate.get("scan_summary_path"),
        "convergence_summary_path": gate.get("convergence_summary_path"),
        "run_count": payload.get("run_count"),
        "validated_run_count": payload.get("validated_run_count"),
    }
    return [
        metric(
            "sensitivity.smoothed_density_feedback_candidate_screen",
            bool_status(measured),
            observed,
            "target and convergence gates pass while final-run promotion remains blocked",
            (
                "The finite-width low-energy source smoothing candidate is an "
                "independent reduced-model assessment: it reproduces the paper-scale "
                "density, field quench, and electron/photon endpoints under 10k "
                "macro-particle caps, while remaining explicitly non-promoted as a "
                "final research-grade WarpX/PIC result."
            ),
            path,
        )
    ]


def schedule_source_candidate_validation_metrics(path: Path) -> list[Metric]:
    if not path.exists():
        return [
            metric(
                "sensitivity.schedule_source_candidate_screen",
                "fail",
                "missing",
                "schedule-source candidate validation measured",
                "A separate validation run should test whether fixed seed-schedule ingestion preserves the smoothed candidate target and convergence gates.",
                path,
            )
        ]

    payload = load_json(path)
    gate = payload.get("paper_promotion_gate", {})
    target_failures = gate.get("target_failed_metric_ids", [])
    convergence_failures = gate.get("convergence_failed_metric_ids", [])
    target_ready = gate.get("paper_target_gate_ready") is True
    convergence_ready = gate.get("convergence_gate_ready") is True
    measured = (
        target_ready
        and convergence_ready
        and not target_failures
        and not convergence_failures
        and int(payload.get("run_count", 0) or 0) == 9
        and int(payload.get("validated_run_count", 0) or 0) == 0
    )
    observed = {
        "paper_target_gate_ready": target_ready,
        "target_failed_metric_ids": target_failures,
        "convergence_gate_ready": convergence_ready,
        "convergence_failed_metric_ids": convergence_failures,
        "scan_summary_path": gate.get("scan_summary_path"),
        "convergence_summary_path": gate.get("convergence_summary_path"),
        "run_count": payload.get("run_count"),
        "validated_run_count": payload.get("validated_run_count"),
    }
    return [
        metric(
            "sensitivity.schedule_source_candidate_screen",
            bool_status(measured),
            observed,
            "fixed seed-schedule candidate target and convergence gates pass while final promotion remains blocked",
            (
                "The smoothed density-feedback candidate was rerun with the "
                "predeclared per-rate seed schedules as the solver source. "
                "This verifies that fixed source ingestion preserves the reduced "
                "target/convergence result, while still not promoting the run as "
                "a final research-grade WarpX/PIC paper scan."
            ),
            path,
        )
    ]


def physics_validation_metrics(process_csv: Path, provenance_json: Path) -> list[Metric]:
    output: list[Metric] = []
    if provenance_json.exists():
        provenance = load_json(provenance_json)
        final_path = provenance.get("final_research_physics_path", {})
        final_path_ready = (
            final_path.get("research_grade_reference_tables_ready") is True
            and final_path.get("uses_legacy_mcc_cross_sections") is False
            and final_path.get("legacy_mcc_cross_sections_disallowed_for_final")
            is True
        )
        output.append(
            metric(
                "physics.provenance_available",
                "pass",
                "exists",
                "data/gourbin_2024/physics_provenance.json",
                "Physics provenance ledger exists.",
                provenance_json,
            )
        )
        output.append(
            metric(
                "physics.final_research_table_path_ready",
                bool_status(final_path_ready),
                {
                    "status": final_path.get("status", "missing"),
                    "research_grade_reference_tables_ready": final_path.get(
                        "research_grade_reference_tables_ready", False
                    ),
                    "uses_legacy_mcc_cross_sections": final_path.get(
                        "uses_legacy_mcc_cross_sections", "missing"
                    ),
                    "legacy_mcc_cross_sections_disallowed_for_final": final_path.get(
                        "legacy_mcc_cross_sections_disallowed_for_final", "missing"
                    ),
                },
                "parsed ESTAR/XCOM/Phelps/Seltzer-Berger reference-table path with legacy MCC tables disallowed",
                "Final reproduction should use the separate research reference-table path, while the sandbox cross_sections/ MCC tables remain excluded from final paper runs.",
                provenance_json,
            )
        )
    else:
        output.append(
            metric(
                "physics.provenance_available",
                "missing",
                "missing",
                "data/gourbin_2024/physics_provenance.json",
                "Physics provenance ledger is missing.",
                provenance_json,
            )
        )

    if process_csv.exists():
        rows = load_csv(process_csv)
        failed = [row for row in rows if row.get("status") == "fail"]
        missing = [row for row in rows if row.get("status") == "missing"]
        process_rows = {str(row.get("process")): row for row in rows}
        output.append(
            metric(
                "physics.process_validation_metrics_available",
                "pass",
                {"rows": len(rows), "fail": len(failed), "missing": len(missing)},
                "process_validation_metrics.csv",
                "Process-validation metrics were generated.",
                process_csv,
            )
        )
        for process_id, metric_id, fallback_target, detail in [
            (
                "electron_stopping_estar_benchmark",
                "physics.electron_stopping_estar_benchmark",
                "validated ESTAR table-driven electron stopping/range path",
                "Electron stopping should follow the parsed NIST ESTAR dry-air CSDA range and stopping-power table.",
            ),
            (
                "electron_multiple_scattering_reference",
                "physics.electron_multiple_scattering_reference",
                "validated deterministic electron multiple-scattering reference",
                "Electron elastic/multiple scattering should have a dry-air mass-thickness angular reference before final Monte Carlo coupling.",
            ),
            (
                "electron_secondary_production_kinematics",
                "physics.electron_secondary_production_kinematics",
                "bounded weighted secondary-electron macro-particle production bookkeeping",
                "Secondary electron production should create weighted macro-particle electrons, not single real-electron records.",
            ),
            (
                "electron_secondary_differential_spectrum",
                "physics.electron_secondary_differential_spectrum",
                "normalized bounded secondary-electron differential spectrum",
                "High-energy electron impact ionization should have a normalized secondary-energy kernel before final transport coupling.",
            ),
            (
                "photon_attenuation_xcom_benchmark",
                "physics.photon_attenuation_xcom_benchmark",
                "validated XCOM photon attenuation path",
                "Photon attenuation should use the parsed NIST XCOM dry-air table at the representative energy.",
            ),
            (
                "bremsstrahlung_yield_validation",
                "physics.bremsstrahlung_yield_validation",
                "validated energy-dependent bremsstrahlung yield/source model",
                "Bremsstrahlung photon source weights should be tied to ESTAR radiative stopping and radiation-yield data.",
            ),
            (
                "bremsstrahlung_differential_spectrum",
                "physics.bremsstrahlung_differential_spectrum",
                "bounded photon-energy spectrum conserving ESTAR radiative energy",
                "Bremsstrahlung source coupling should use a differential photon-energy spectrum, not only a mean photon energy.",
            ),
            (
                "seltzer_berger_bremsstrahlung_tables",
                "physics.seltzer_berger_bremsstrahlung_tables",
                "Seltzer-Berger differential bremsstrahlung spectrum table for dry-air source coupling",
                "Paper-grade bremsstrahlung source coupling should ingest Seltzer-Berger tabulated spectra or an accepted equivalent.",
            ),
            (
                "bremsstrahlung_angular_coupling",
                "physics.bremsstrahlung_angular_coupling",
                "bounded forward bremsstrahlung photon direction metadata and transport bridge",
                "Bremsstrahlung source coupling should assign bounded forward photon directions before final transport coupling.",
            ),
            (
                "compton_photoelectric_pair_processes",
                "physics.xcom_photon_process_channels",
                "energy-dependent Compton/photoelectric/pair channel bookkeeping",
                "Photon process probabilities should include Compton, photoelectric, and pair-production channels from XCOM.",
            ),
            (
                "photon_interaction_kinematics",
                "physics.xcom_photon_interaction_kinematics",
                "energy-conserving Compton/photoelectric/pair interaction event bookkeeping",
                "Photon interaction events should conserve weighted energy for Compton scatter, photoelectric absorption, and pair production.",
            ),
            (
                "compton_angular_sampling",
                "physics.compton_angular_sampling",
                "Klein-Nishina Compton angular sampling kernel",
                "Compton scattering should have a normalized angular sampling kernel for photon Monte Carlo coupling.",
            ),
            (
                "low_energy_swarm_air_table_ingested",
                "physics.low_energy_swarm_air_table_ingested",
                "Phelps/LXCat low-energy swarm table parsed with mobility and attachment rows",
                "The selected Phelps/LXCat dry-air swarm table should be part of the numeric reference-table provenance.",
            ),
            (
                "low_energy_swarm_mobility_reference",
                "physics.low_energy_swarm_mobility_reference",
                "independent low-energy swarm mobility bracketing modeled E/N",
                "Low-energy electron mobility should come from independent swarm data at the modeled reduced field.",
            ),
            (
                "low_energy_swarm_mobility_attachment",
                "physics.low_energy_swarm_mobility_attachment",
                "validated swarm mobility and attachment at the modeled E/N",
                "Low-energy mobility and attachment should both come from independent swarm data at the modeled reduced field.",
            ),
            (
                "integrated_weighted_transport_smoke",
                "physics.integrated_weighted_transport_smoke",
                "RAM-light integrated weighted macro-particle transport smoke",
                "A bounded integration smoke should exercise weighted electron, photon, low-energy density, and field-relaxation coupling before final paper runs.",
            ),
        ]:
            row = process_rows.get(process_id)
            if row:
                output.append(
                    metric(
                        metric_id,
                        str(row.get("status", "missing")),
                        maybe_json(row.get("observed")),
                        row.get("target", fallback_target),
                        detail,
                        str(row.get("evidence", process_csv)),
                    )
                )
        output.append(
            metric(
                "physics.research_grade_process_validation_complete",
                bool_status(len(rows) > 0 and not failed and not missing),
                {"fail": len(failed), "missing": len(missing)},
                "0 fail and 0 missing",
                "All required process-level electron/photon/low-energy/field checks must pass.",
                process_csv,
            )
        )
    else:
        output.append(
            metric(
                "physics.process_validation_metrics_available",
                "missing",
                "missing",
                "results/gourbin_2024/process_validation_metrics.csv",
                "Process-validation metrics are missing.",
                process_csv,
            )
        )
    return output


def deliverable_metrics(args: argparse.Namespace) -> list[Metric]:
    output: list[Metric] = []
    expected = [
        (
            "deliverable.final_reproduction_report",
            args.output_md,
            "results/gourbin_2024/reproduction_report.md",
            "Machine-generated reproduction report should exist.",
        ),
        (
            "deliverable.verification_report",
            args.doc_md,
            "docs/legacy_nonfinal/reduced_rz_verification/GOURBIN_2024_VERIFICATION_REPORT.md",
            "Verification report required by Phase 6 should exist.",
        ),
        (
            "deliverable.physics_provenance",
            Path("data/gourbin_2024/physics_provenance.json"),
            "data/gourbin_2024/physics_provenance.json",
            "Research-grade cross-section and swarm-data provenance is still required.",
        ),
        (
            "deliverable.collision_validation_report",
            args.results_dir / "collision_validation_report.md",
            "results/gourbin_2024/collision_validation_report.md",
            "Process-level collision/photon validation report is still required.",
        ),
    ]
    for metric_id, path, target, detail in expected:
        output.append(
            metric(
                metric_id,
                bool_status(path.exists()),
                "exists" if path.exists() else "missing",
                target,
                detail,
                path,
            )
        )

    if args.independent_assessment_json.exists():
        assessment = load_json(args.independent_assessment_json)
        protocol = assessment.get("decision_protocol", {})
        class_names = {
            str(item.get("class"))
            for item in protocol.get("decision_classes", [])
            if item.get("class")
        }
        required_classes = {
            "same_effect_emerges",
            "same_effect_shifted_scale",
            "effect_absent",
            "not_evaluable",
        }
        protocol_ok = (
            assessment.get("assessment_kind")
            == "independent_or_semi_independent_physical_assessment"
            and assessment.get("not_a_fit_to_gourbin_outputs") is True
            and bool(protocol.get("assessment_question"))
            and len(protocol.get("fixed_before_run", [])) >= 6
            and len(protocol.get("post_run_comparisons", [])) >= 4
            and required_classes.issubset(class_names)
            and len(protocol.get("anti_overfit_rules", [])) >= 4
        )
        output.append(
            metric(
                "policy.independent_physical_assessment_protocol",
                bool_status(protocol_ok),
                {
                    "assessment_kind": assessment.get("assessment_kind"),
                    "not_a_fit_to_gourbin_outputs": assessment.get(
                        "not_a_fit_to_gourbin_outputs"
                    ),
                    "fixed_before_run": len(protocol.get("fixed_before_run", [])),
                    "post_run_comparisons": len(
                        protocol.get("post_run_comparisons", [])
                    ),
                    "decision_classes": sorted(class_names),
                    "anti_overfit_rules": len(protocol.get("anti_overfit_rules", [])),
                },
                "frozen-input independent/semi-independent assessment protocol",
                (
                    "The workflow should ask whether the same effects emerge from "
                    "the same physical setup, not tune inputs to reproduce figures."
                ),
                args.independent_assessment_json,
            )
        )
    else:
        output.append(
            metric(
                "policy.independent_physical_assessment_protocol",
                "fail",
                "missing",
                "results/gourbin_2024/warpx_independent_assessment/assessment.json",
                "The independent/semi-independent assessment protocol is missing.",
                args.independent_assessment_json,
            )
        )

    comparison_dir = args.author_comparison_dir
    comparison_json = comparison_dir / "reduced_author_comparison_metrics.json"
    comparison_plots = [
        comparison_dir / "figure1_author_vs_reduced_density_map.png",
        comparison_dir / "figure2_author_vs_reduced_density_profiles.png",
        comparison_dir / "figure3_author_vs_reduced_time_series.png",
        comparison_dir / "figure4_author_vs_reduced_final_counts.png",
    ]
    comparison_metric_count = 0
    comparison_factor2_count = 0
    figure1_metric_count = 0
    figure1_max_factor = math.inf
    if comparison_json.exists():
        comparison_payload = load_json(comparison_json)
        comparison_metrics = comparison_payload.get("metrics", [])
        comparison_metric_count = len(comparison_metrics)
        comparison_factor2_count = sum(
            1
            for item in comparison_metrics
            if float(item.get("factor", math.inf)) <= 2.0
        )
        figure1_factors = [
            float(item.get("factor", math.inf))
            for item in comparison_metrics
            if item.get("figure") == "Figure 1"
        ]
        figure1_metric_count = len(figure1_factors)
        if figure1_factors:
            figure1_max_factor = max(figure1_factors)
    comparison_ready = comparison_json.exists() and all(path.exists() for path in comparison_plots)
    output.append(
        metric(
            "deliverable.author_reduced_figure_overlays",
            bool_status(comparison_ready and comparison_metric_count >= 48),
            {
                "plots": sum(1 for path in comparison_plots if path.exists()),
                "metrics": comparison_metric_count,
                "within_factor2": comparison_factor2_count,
            },
            "Figure 1/2/3/4 author-vs-reduced overlay plots and comparison metrics",
            "Reduced prototype figure-equivalent plots should directly overlay extracted author data.",
            comparison_dir / "reduced_author_comparison.md",
        )
    )
    output.append(
        metric(
            "deliverable.figure1_author_reduced_density_map",
            bool_status(
                (comparison_dir / "figure1_author_vs_reduced_density_map.png").exists()
                and figure1_metric_count >= 3
                and math.isfinite(figure1_max_factor)
            ),
            {
                "figure1_metrics": figure1_metric_count,
                "max_factor": figure1_max_factor if math.isfinite(figure1_max_factor) else "missing",
                "png": (
                    comparison_dir / "figure1_author_vs_reduced_density_map.png"
                ).exists(),
            },
            "Figure 1 strongest-case density-map comparison artifact",
            "Figure 1 evidence should include the extracted density CData, reduced strongest-case density map, and high-energy electron marker extent metrics.",
            comparison_dir / "figure1_author_vs_reduced_density_map.png",
        )
    )

    if args.case_matrix_json.exists():
        matrix = load_json(args.case_matrix_json)
        cases = matrix.get("cases", [])
        rates = [float(case.get("injection_rate_per_s", 0.0)) for case in cases]
        paper_config = matrix.get("paper_config", {})
        strongest = max(cases, key=lambda case: float(case.get("injection_rate_per_s", 0.0))) if cases else {}
        expected_rates = [2.94 * 10.0**power for power in range(13, 22)]
        final_solver_statuses = {
            str(case.get("final_solver_status", "missing")) for case in cases
        }
        conservative_final_flags_ok = all(
            case.get("final_particle_grid_bound") is False
            and case.get("final_run_validated") is False
            and case.get("launch_allowed") is False
            and case.get("would_start_warpx") is False
            and case.get("would_allocate_simulation_arrays") is False
            and case.get("would_write_final_solver_provenance") is False
            and case.get("would_promote_manifest") is False
            for case in cases
        )
        rates_ok = len(rates) == len(expected_rates) and all(
            abs(observed - expected) <= 1.0e-12 * expected
            for observed, expected in zip(sorted(rates), expected_rates)
        )
        geometry_ok = (
            float(paper_config.get("domain_radius_m", 0.0)) == 1200.0
            and float(paper_config.get("domain_height_m", 0.0)) == 3000.0
            and float(paper_config.get("acceleration_z_max_m", 0.0)) == 400.0
            and float(paper_config.get("seed_radius_m", 0.0)) == 42.0
            and float(paper_config.get("electric_field_v_per_m", 0.0)) == 400000.0
        )
        output.append(
            metric(
                "deliverable.paper_case_matrix",
                bool_status(
                    rates_ok
                    and geometry_ok
                    and final_solver_statuses
                    == {
                        "guarded_final_solver_scaffold_ready_final_particle_grid_unbound"
                    }
                    and conservative_final_flags_ok
                ),
                {
                    "cases": len(cases),
                    "geometry_ok": geometry_ok,
                    "strongest_seed_weight": strongest.get("seed_macro_particle_weight"),
                    "final_solver_statuses": sorted(final_solver_statuses),
                    "conservative_final_flags_ok": conservative_final_flags_ok,
                },
                "9 paper rates, 3 km x 1.2 km RZ, 400 m acceleration zone, 42 m seed hemisphere",
                "Paper-geometry case definitions are required before final scan execution and must not carry stale or over-promoting final solver status.",
                args.case_matrix_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.paper_case_matrix",
                "missing",
                "missing",
                "cases/gourbin_2024/case_matrix.json",
                "Paper-geometry case matrix is missing.",
                args.case_matrix_json,
            )
        )

    if args.required_output_schema_json.exists():
        schema = load_json(args.required_output_schema_json)
        required = schema.get("required_outputs", [])
        output.append(
            metric(
                "deliverable.required_output_schema",
                bool_status(len(required) >= 10),
                len(required),
                ">= 10 required output entries",
                "Required final-solver output schema should be explicit.",
                args.required_output_schema_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.required_output_schema",
                "missing",
                "missing",
                "cases/gourbin_2024/required_outputs_schema.json",
                "Required final-output schema is missing.",
                args.required_output_schema_json,
            )
        )

    if args.seed_schedule_manifest_json.exists():
        seed_manifest = load_json(args.seed_schedule_manifest_json)
        cases = seed_manifest.get("cases", [])
        summary = seed_manifest.get("summary", {})
        files_exist = all(Path(case.get("schedule_path", "")).exists() for case in cases)
        macro_counts_ok = all(int(case.get("seed_macro_particles", 0) or 0) == 10_000 for case in cases)
        bounds_ok = all(
            float(case.get("max_sampled_source_radius_m", math.inf) or math.inf)
            <= float(case.get("source_radius_limit_m", 0.0) or 0.0)
            <= 42.0
            for case in cases
        )
        weights_ok = all(
            float(case.get("seed_macro_particle_weight", 0.0) or 0.0) > 0.0
            and float(case.get("represented_physical_electrons", 0.0) or 0.0)
            > 0.0
            for case in cases
        )
        schedule_ok = (
            int(summary.get("case_count", 0) or 0) == 9
            and int(summary.get("total_seed_macro_particles", 0) or 0) == 90_000
            and float(summary.get("max_abs_relative_error", math.inf) or math.inf)
            <= 1.0e-12
            and files_exist
            and macro_counts_ok
            and bounds_ok
            and weights_ok
        )
        output.append(
            metric(
                "deliverable.weighted_seed_source_schedules",
                bool_status(schedule_ok),
                {
                    "case_count": summary.get("case_count"),
                    "total_seed_macro_particles": summary.get(
                        "total_seed_macro_particles"
                    ),
                    "max_abs_relative_error": summary.get("max_abs_relative_error"),
                    "schedule_files_exist": files_exist,
                    "macro_counts_ok": macro_counts_ok,
                    "hemisphere_bounds_ok": bounds_ok,
                    "direction_model": seed_manifest.get("direction_model"),
                },
                "9 deterministic weighted seed schedules with 10000 macro-electrons per paper rate",
                (
                    "Phase 2 requires paper injection rates converted into "
                    "weighted macro-particle source terms without expanding to "
                    "single real-electron records."
                ),
                args.seed_schedule_manifest_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.weighted_seed_source_schedules",
                "fail",
                "missing",
                "cases/gourbin_2024/seed_schedules/seed_schedule_manifest.json",
                "Weighted paper-rate seed source schedules are missing.",
                args.seed_schedule_manifest_json,
            )
        )

    if args.seed_schedule_loader_smoke_json.exists():
        loader_smoke = load_json(args.seed_schedule_loader_smoke_json)
        loader_summary = loader_smoke.get("summary", {})
        loader_cases = loader_smoke.get("cases", [])
        loader_ok = (
            int(loader_summary.get("case_count", 0) or 0) == 9
            and int(loader_summary.get("total_rows_streamed", 0) or 0) == 90_000
            and loader_summary.get("all_cases_passed") is True
            and float(
                loader_summary.get("max_final_abs_relative_error", math.inf)
                or math.inf
            )
            <= 1.0e-12
            and float(
                loader_summary.get("max_interval_abs_relative_error", math.inf)
                or math.inf
            )
            <= 1.0e-12
            and int(loader_summary.get("max_rows_buffered_at_once", 0) or 0) <= 1
            and loader_summary.get("single_real_electron_records_used") is False
            and loader_summary.get("event_rows_are_macro_particles") is True
            and all(
                int(case.get("row_count", 0) or 0) == 10_000
                and case.get("passed") is True
                and case.get("single_real_electron_records_used") is False
                for case in loader_cases
            )
        )
        output.append(
            metric(
                "deliverable.seed_schedule_loader_smoke",
                bool_status(loader_ok),
                {
                    "case_count": loader_summary.get("case_count"),
                    "total_rows_streamed": loader_summary.get("total_rows_streamed"),
                    "all_cases_passed": loader_summary.get("all_cases_passed"),
                    "max_final_abs_relative_error": loader_summary.get(
                        "max_final_abs_relative_error"
                    ),
                    "max_interval_abs_relative_error": loader_summary.get(
                        "max_interval_abs_relative_error"
                    ),
                    "max_rows_buffered_at_once": loader_summary.get(
                        "max_rows_buffered_at_once"
                    ),
                    "single_real_electron_records_used": loader_summary.get(
                        "single_real_electron_records_used"
                    ),
                },
                "streaming source-loader smoke for all 9 weighted seed schedules",
                (
                    "Phase 2 requires continuous weighted injection to preserve "
                    "R_inj * t physical counts without expanding macro-particle "
                    "rows into single-real-electron records."
                ),
                args.seed_schedule_loader_smoke_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.seed_schedule_loader_smoke",
                "fail",
                "missing",
                "results/gourbin_2024/seed_schedule_loader_smoke/seed_schedule_loader_smoke_summary.json",
                "A streaming source-loader smoke should validate weighted seed schedule ingestion.",
                args.seed_schedule_loader_smoke_json,
            )
        )

    if args.warpx_rz_template_manifest_json.exists():
        template_manifest = load_json(args.warpx_rz_template_manifest_json)
        template_cases = template_manifest.get("cases", [])
        certs: list[dict[str, Any]] = []
        for case in template_cases:
            cert_name = (
                f"paper_rz_template_{str(case.get('case_id', '')).replace('.', '_')}.json"
            )
            cert_path = args.warpx_rz_template_cert_dir / cert_name
            cert = load_json(cert_path) if cert_path.exists() else {}
            if cert:
                certs.append(cert)
        templates_ok = (
            int(template_manifest.get("case_count", 0) or 0) == 9
            and len(template_cases) == 9
            and all(Path(case.get("input_path", "")).exists() for case in template_cases)
            and all(
                str(case.get("geometry_dims")) == "RZ"
                and float(case.get("domain_radius_m", 0.0) or 0.0) == 1200.0
                and float(case.get("domain_height_m", 0.0) or 0.0) == 3000.0
                and float(case.get("acceleration_z_max_m", 0.0) or 0.0) == 400.0
                and float(case.get("electric_field_v_per_m", 0.0) or 0.0)
                == 400000.0
                for case in template_cases
            )
            and len(certs) == 9
            and all(cert.get("geometry_and_source_setup_ok") is True for cert in certs)
            and all(cert.get("self_quenching_assessment_ready") is False for cert in certs)
            and all(
                cert.get("full_electron_photon_assessment_ready") is False
                for cert in certs
            )
            and all(
                "low_energy_density_feedback_declared"
                in cert.get("failed_required_checks", [])
                for cert in certs
            )
        )
        output.append(
            metric(
                "deliverable.warpx_rz_same_setup_templates",
                bool_status(templates_ok),
                {
                    "template_cases": len(template_cases),
                    "certificates": len(certs),
                    "all_geometry_source_ok": all(
                        cert.get("geometry_and_source_setup_ok") is True
                        for cert in certs
                    ),
                    "all_self_quenching_ready": all(
                        cert.get("self_quenching_assessment_ready") is True
                        for cert in certs
                    ),
                    "all_full_assessment_ready": all(
                        cert.get("full_electron_photon_assessment_ready") is True
                        for cert in certs
                    ),
                    "expected_blocker": "low_energy_density_feedback_declared",
                },
                "9 WarpX RZ paper-setup templates with geometry/source certificates",
                (
                    "Phase 5 requires the paper geometry and source conditions "
                    "to be fixed before final runs; these templates deliberately "
                    "remain unpromoted until low-energy feedback and photon "
                    "modules are coupled."
                ),
                args.warpx_rz_template_manifest_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.warpx_rz_same_setup_templates",
                "fail",
                "missing",
                "cases/gourbin_2024/warpx_rz_templates/warpx_rz_template_manifest.json",
                "WarpX RZ paper-setup templates are missing.",
                args.warpx_rz_template_manifest_json,
            )
        )

    if args.final_solver_contract_json.exists():
        contract = load_json(args.final_solver_contract_json)
        particle_schema = contract.get("particle_field_schema", {})
        grid_schema = set(contract.get("grid_field_schema", []))
        diagnostic_schema = set(contract.get("diagnostic_schema", []))
        step_ids = {
            str(step.get("step_id"))
            for step in contract.get("operator_steps", [])
            if step.get("step_id")
        }
        case_status_counts: dict[str, int] = {}
        case_contract_files = 0
        for case in contract.get("cases", []):
            status = str(case.get("status", "missing"))
            case_status_counts[status] = case_status_counts.get(status, 0) + 1
            if Path(str(case.get("contract_path", ""))).exists():
                case_contract_files += 1
        required_particle_weights = {
            "electrons": "weight_real_electrons",
            "photons": "weight_real_photons",
            "positrons": "weight_real_positrons",
        }
        required_grid_fields = {
            "Ez_v_per_m",
            "low_energy_electron_density_m3",
            "positive_ion_density_m3",
            "negative_ion_density_m3",
            "conductivity_s_per_m",
        }
        required_diagnostics = {
            "seed_source_mode",
            "seed_schedule_emitted_macro_particles",
            "weighted_high_energy_electrons_ge_1MeV",
            "weighted_photons_ge_1keV",
            "max_low_energy_density_m3",
            "mean_acceleration_field_fraction",
        }
        required_steps = {
            "fixed_weighted_seed_source",
            "research_electron_collision_transport",
            "bremsstrahlung_photon_source",
            "xcom_photon_transport_events",
            "low_energy_fluid_update",
            "conductivity_coupled_field_update",
            "weighted_diagnostics",
        }
        try:
            case_count = int(contract.get("case_count"))
        except (TypeError, ValueError):
            case_count = -1
        try:
            validation_error_count = int(contract.get("validation_error_count"))
        except (TypeError, ValueError):
            validation_error_count = -1
        contract_ready = (
            contract.get("status") == "contract_ready_not_executable_final_solver"
            and contract.get("scope")
            == "contract_only_not_executable_final_solver_not_paper_promotion"
            and case_count == 9
            and validation_error_count == 0
            and all(
                required_weight in set(particle_schema.get(species, []))
                for species, required_weight in required_particle_weights.items()
            )
            and required_grid_fields.issubset(grid_schema)
            and required_diagnostics.issubset(diagnostic_schema)
            and required_steps.issubset(step_ids)
            and case_status_counts.get(
                "contract_ready_not_executable_final_solver", 0
            )
            == 9
            and case_contract_files == 9
        )
        output.append(
            metric(
                "deliverable.final_solver_coupling_contract",
                bool_status(contract_ready),
                {
                    "status": contract.get("status"),
                    "scope": contract.get("scope"),
                    "case_count": case_count,
                    "validation_error_count": validation_error_count,
                    "operator_steps": len(step_ids),
                    "case_status_counts": case_status_counts,
                    "case_contract_files": case_contract_files,
                    "grid_fields_present": sorted(
                        required_grid_fields.intersection(grid_schema)
                    ),
                    "diagnostics_present": sorted(
                        required_diagnostics.intersection(diagnostic_schema)
                    ),
                },
                "non-executable 9-case final-solver coupling contract",
                (
                    "The final solver handoff must specify weighted macro-particle "
                    "species, low-energy electron/ion density fields, "
                    "conductivity-coupled field update order, fixed schedules, "
                    "and weighted diagnostics without promoting final runs."
                ),
                args.final_solver_contract_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.final_solver_coupling_contract",
                "missing",
                "missing",
                "cases/gourbin_2024/final_solver_contract/final_solver_contract.json",
                "The final solver coupling contract is missing.",
                args.final_solver_contract_json,
            )
        )

    if args.final_solver_provenance_contract_json.exists():
        provenance_contract = load_json(args.final_solver_provenance_contract_json)
        same_setup = provenance_contract.get("same_setup_required_values", {})
        required_fields = set(
            provenance_contract.get("required_provenance_fields", [])
        )
        disallowed_tokens = set(
            provenance_contract.get("disallowed_manifest_label_tokens", [])
        )
        required_true = provenance_contract.get("required_true_flags", {})
        required_false = provenance_contract.get("required_false_flags", {})
        required_artifact_files = set(
            provenance_contract.get("required_output_artifact_files", [])
        )
        required_artifact_fields = set(
            provenance_contract.get("required_output_artifact_fields", [])
        )
        try:
            provenance_contract_case_count = int(
                provenance_contract.get("case_count")
            )
        except (TypeError, ValueError):
            provenance_contract_case_count = -1
        try:
            provenance_contract_error_count = int(
                provenance_contract.get("validation_error_count")
            )
        except (TypeError, ValueError):
            provenance_contract_error_count = -1
        required_same_setup = {
            "eta",
            "altitude_m",
            "domain_radius_m",
            "domain_height_m",
            "acceleration_z_max_m",
            "seed_radius_m",
            "seed_energy_eV",
            "low_energy_cutoff_eV",
            "electric_field_v_per_m",
        }
        required_top_fields = {
            "provenance_kind",
            "case_id",
            "run_id",
            "solver_class",
            "execution_command",
            "input_deck_path",
            "seed_schedule_path",
            "same_setup",
            "macro_particle_policy",
            "physics_modules",
            "diagnostics",
            "output_artifacts",
            "independent_assessment",
        }
        required_output_artifacts = {
            "time_series.csv",
            "density_profile.csv",
            "field_profile.csv",
            "summary.json",
            "field_collapse_metrics.json",
            "macro_particle_counts.csv",
            "low_energy_density_lt_1keV.npz",
        }
        required_output_artifact_fields = {"path", "bytes", "sha256", "schema_role"}
        provenance_contract_ready = (
            provenance_contract.get("status")
            == "final_solver_provenance_contract_ready_not_final_runs"
            and provenance_contract.get("scope")
            == "provenance_contract_only_not_final_solver_evidence_not_paper_promotion"
            and provenance_contract_case_count == 9
            and provenance_contract_error_count == 0
            and required_same_setup.issubset(same_setup)
            and required_top_fields.issubset(required_fields)
            and required_output_artifacts.issubset(required_artifact_files)
            and required_output_artifact_fields.issubset(required_artifact_fields)
            and all(
                required_output_artifacts.issubset(
                    set(case.get("expected_output_artifacts", {}))
                )
                for case in provenance_contract.get("cases", [])
            )
            and {"candidate", "not_final", "reduced_rz", "smoke"}.issubset(
                disallowed_tokens
            )
            and len(required_true.get("macro_particle_policy", [])) >= 6
            and len(required_true.get("physics_modules", [])) >= 5
            and len(required_true.get("diagnostics", [])) >= 5
            and len(required_true.get("independent_assessment", [])) >= 3
            and "uses_single_real_electron_records"
            in set(required_false.get("macro_particle_policy", []))
        )
        output.append(
            metric(
                "deliverable.final_solver_provenance_contract",
                bool_status(provenance_contract_ready),
                {
                    "status": provenance_contract.get("status"),
                    "scope": provenance_contract.get("scope"),
                    "case_count": provenance_contract_case_count,
                    "validation_error_count": provenance_contract_error_count,
                    "required_provenance_fields": len(required_fields),
                    "required_output_artifact_files": sorted(required_artifact_files),
                    "required_output_artifact_fields": sorted(required_artifact_fields),
                    "same_setup_fields": len(same_setup),
                    "disallowed_tokens": sorted(disallowed_tokens),
                },
                "final-solver runtime provenance contract for independent assessment",
                (
                    "The final promotion path should require proof of the same "
                    "frozen setup, final solver execution, weighted macro-particle "
                    "semantics, required physics/diagnostics, and post-run-only "
                    "author comparison before any candidate can be promoted."
                ),
                args.final_solver_provenance_contract_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.final_solver_provenance_contract",
                "missing",
                "missing",
                "cases/gourbin_2024/final_solver_provenance_contract/final_solver_provenance_contract.json",
                "The final-solver provenance contract is missing.",
                args.final_solver_provenance_contract_json,
            )
        )

    if args.final_solver_provenance_validation_json.exists():
        provenance_validation = load_json(args.final_solver_provenance_validation_json)
        provenance_cases = provenance_validation.get("cases", [])
        try:
            provenance_case_count = int(provenance_validation.get("case_count"))
        except (TypeError, ValueError):
            provenance_case_count = -1
        try:
            provenance_ready_count = int(
                provenance_validation.get("final_solver_provenance_ready_count")
            )
        except (TypeError, ValueError):
            provenance_ready_count = -1
        try:
            provenance_missing_count = int(
                provenance_validation.get("provenance_file_missing_count")
            )
        except (TypeError, ValueError):
            provenance_missing_count = -1
        try:
            only_expected_count = int(
                provenance_validation.get("only_expected_current_issue_count")
            )
        except (TypeError, ValueError):
            only_expected_count = -1
        provenance_validation_ready = (
            provenance_validation.get("status")
            == "final_solver_provenance_validation_ready_missing_final_solver_evidence"
            and provenance_validation.get("scope")
            == "final_solver_provenance_validation_only_not_paper_promotion"
            and provenance_validation.get("contract_ready") is True
            and provenance_case_count == 9
            and provenance_ready_count == 0
            and provenance_missing_count == 9
            and only_expected_count == 9
            and provenance_validation.get("can_promote_with_provenance") is False
            and all(
                case.get("final_solver_provenance_ready") is False
                for case in provenance_cases
            )
        )
        output.append(
            metric(
                "deliverable.final_solver_provenance_validation",
                bool_status(provenance_validation_ready),
                {
                    "status": provenance_validation.get("status"),
                    "contract_ready": provenance_validation.get("contract_ready"),
                    "case_count": provenance_case_count,
                    "final_solver_provenance_ready_count": provenance_ready_count,
                    "provenance_file_missing_count": provenance_missing_count,
                    "manifest_label_nonfinal_count": provenance_validation.get(
                        "manifest_label_nonfinal_count"
                    ),
                    "expected_current_issues": provenance_validation.get(
                        "expected_current_issues", []
                    ),
                },
                "non-promoting final-solver provenance validation",
                (
                    "The current candidate packages should remain non-promoting "
                    "until every paper-rate case has final_solver_provenance.json "
                    "from a real final solver execution."
                ),
                args.final_solver_provenance_validation_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.final_solver_provenance_validation",
                "missing",
                "missing",
                "runs_gourbin_2024/final_solver_provenance_validation.json",
                "The final-solver provenance validation report is missing.",
                args.final_solver_provenance_validation_json,
            )
        )

    if args.final_solver_provenance_write_guard_json.exists():
        provenance_write_guard = load_json(args.final_solver_provenance_write_guard_json)
        guard_cases = provenance_write_guard.get("cases", [])
        try:
            guard_case_count = int(provenance_write_guard.get("case_count"))
        except (TypeError, ValueError):
            guard_case_count = -1
        try:
            write_allowed_count = int(
                provenance_write_guard.get("write_allowed_case_count")
            )
        except (TypeError, ValueError):
            write_allowed_count = -1
        try:
            existing_target_count = int(
                provenance_write_guard.get(
                    "existing_target_final_solver_provenance_count"
                )
            )
        except (TypeError, ValueError):
            existing_target_count = -1
        try:
            guard_validation_errors = int(
                provenance_write_guard.get("validation_error_count")
            )
        except (TypeError, ValueError):
            guard_validation_errors = -1
        provenance_write_guard_ready = (
            provenance_write_guard.get("status")
            == "final_solver_provenance_write_guard_ready_refused_final_runs_missing"
            and provenance_write_guard.get("scope")
            == "final_solver_provenance_write_guard_only_not_final_promotion"
            and provenance_write_guard.get("contract_ready") is True
            and provenance_write_guard.get("final_binding_evidence_accepted")
            is False
            and provenance_write_guard.get("can_mark_final_particle_grid_bound")
            is False
            and guard_case_count == 9
            and write_allowed_count == 0
            and existing_target_count == 0
            and guard_validation_errors == 0
            and provenance_write_guard.get("write_guard_ready") is True
            and provenance_write_guard.get("write_allowed") is False
            and provenance_write_guard.get("would_write_final_solver_provenance")
            is False
            and provenance_write_guard.get(
                "manifest_final_solver_provenance_files_written"
            )
            is False
            and provenance_write_guard.get("would_promote_manifest") is False
            and provenance_write_guard.get("launch_allowed") is False
            and provenance_write_guard.get("would_start_warpx") is False
            and provenance_write_guard.get("would_allocate_simulation_arrays")
            is False
            and len(guard_cases) == 9
            and all(case.get("write_allowed") is False for case in guard_cases)
            and all(
                case.get("would_write_final_solver_provenance") is False
                for case in guard_cases
            )
            and all(
                case.get("target_final_solver_provenance_exists") is False
                for case in guard_cases
            )
        )
        output.append(
            metric(
                "deliverable.final_solver_provenance_write_guard",
                bool_status(provenance_write_guard_ready),
                {
                    "status": provenance_write_guard.get("status"),
                    "case_count": guard_case_count,
                    "write_allowed_case_count": write_allowed_count,
                    "existing_target_final_solver_provenance_count": (
                        existing_target_count
                    ),
                    "validation_error_count": guard_validation_errors,
                    "final_binding_evidence_accepted": provenance_write_guard.get(
                        "final_binding_evidence_accepted"
                    ),
                    "would_write_final_solver_provenance": provenance_write_guard.get(
                        "would_write_final_solver_provenance"
                    ),
                },
                "fail-closed final-solver provenance write guard",
                (
                    "The post-run chain should define the guarded write path "
                    "for final_solver_provenance.json while refusing to write "
                    "until real final runs and final binding evidence exist."
                ),
                args.final_solver_provenance_write_guard_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.final_solver_provenance_write_guard",
                "missing",
                "missing",
                "runs_gourbin_2024/final_solver_provenance_write_guard.json",
                "The final-solver provenance write guard is missing.",
                args.final_solver_provenance_write_guard_json,
            )
        )

    if args.final_binding_evidence_contract_json.exists():
        binding_contract = load_json(args.final_binding_evidence_contract_json)
        binding_surfaces = set(
            binding_contract.get("required_final_solver_surfaces", [])
        )
        binding_top_fields = set(
            binding_contract.get("required_top_level_fields", [])
        )
        binding_case_fields = set(binding_contract.get("required_case_fields", []))
        try:
            binding_contract_case_count = int(binding_contract.get("case_count"))
        except (TypeError, ValueError):
            binding_contract_case_count = -1
        try:
            binding_contract_error_count = int(
                binding_contract.get("validation_error_count")
            )
        except (TypeError, ValueError):
            binding_contract_error_count = -1
        all_surfaces = {
            "warpx_particle_array_injection",
            "warpx_particle_push_state_readback",
            "warpx_charge_current_deposition_arrays",
            "warpx_paper_grid_field_read_write",
            "openpmd_final_diagnostic_writer",
        }
        binding_contract_ready = (
            binding_contract.get("status")
            == "final_binding_evidence_contract_ready_not_final_runs"
            and binding_contract.get("scope")
            == "final_binding_evidence_contract_only_not_final_binding_not_final_runs"
            and binding_contract_case_count == 9
            and binding_contract_error_count == 0
            and binding_surfaces == all_surfaces
            and {
                "final_particle_grid_bound",
                "ready_final_solver_surfaces",
                "unbound_final_solver_surfaces",
                "final_run_validated_count",
                "final_solver_provenance_ready_count",
                "final_bound_surface_acceptance_tests_path",
                "accepted_final_surface_count",
                "surface_acceptance_proven",
                "source_is_real_final_solver_run",
                "cases",
            }.issubset(binding_top_fields)
            and {
                "case_id",
                "run_dir",
                "launch_transaction_id",
                "final_solver_provenance_path",
                "final_run_validated",
                "final_solver_provenance_ready",
                "surface_acceptance_tests_passed",
                "output_package_files",
            }.issubset(binding_case_fields)
            and binding_contract.get("contract_is_approval") is False
            and binding_contract.get("contract_is_final_binding_evidence") is False
            and binding_contract.get("launch_allowed") is False
            and binding_contract.get("would_start_warpx") is False
            and binding_contract.get("would_allocate_simulation_arrays") is False
            and binding_contract.get("would_write_final_solver_provenance") is False
            and binding_contract.get("would_promote_manifest") is False
            and binding_contract.get("final_particle_grid_bound") is False
            and binding_contract.get("final_run_validated") is False
        )
        output.append(
            metric(
                "deliverable.final_binding_evidence_contract",
                bool_status(binding_contract_ready),
                {
                    "status": binding_contract.get("status"),
                    "scope": binding_contract.get("scope"),
                    "case_count": binding_contract_case_count,
                    "validation_error_count": binding_contract_error_count,
                    "required_final_solver_surfaces": sorted(binding_surfaces),
                    "required_top_level_fields": len(binding_top_fields),
                    "required_case_fields": len(binding_case_fields),
                    "contract_is_final_binding_evidence": binding_contract.get(
                        "contract_is_final_binding_evidence"
                    ),
                    "launch_allowed": binding_contract.get("launch_allowed"),
                },
                "contract for future final particle/grid binding evidence",
                (
                    "The final binding transition should have a strict schema "
                    "requiring all five final solver surfaces, all nine final "
                    "runs, final-solver provenance, macro-particle semantics, "
                    "and no single-real-electron records before binding can be "
                    "accepted."
                ),
                args.final_binding_evidence_contract_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.final_binding_evidence_contract",
                "missing",
                "missing",
                "cases/gourbin_2024/final_binding_evidence_contract/final_binding_evidence_contract.json",
                "The final binding evidence contract is missing.",
                args.final_binding_evidence_contract_json,
            )
        )

    if args.final_binding_evidence_validation_json.exists():
        binding_validation = load_json(args.final_binding_evidence_validation_json)
        binding_validation_cases = binding_validation.get("cases", [])
        try:
            binding_validation_case_count = int(
                binding_validation.get("case_count")
            )
        except (TypeError, ValueError):
            binding_validation_case_count = -1
        try:
            binding_validation_issue_count = int(
                binding_validation.get("issue_count")
            )
        except (TypeError, ValueError):
            binding_validation_issue_count = -1
        binding_validation_ready = (
            binding_validation.get("status")
            == "final_binding_evidence_validation_ready_missing_final_binding_evidence"
            and binding_validation.get("scope")
            == "final_binding_evidence_validation_only_not_paper_promotion"
            and binding_validation.get("contract_ready") is True
            and binding_validation.get("acceptance_definitions_ready") is True
            and binding_validation.get("acceptance_tests_passed") is False
            and binding_validation.get("acceptance_test_status")
            == "final_bound_surface_acceptance_tests_ready_not_executed"
            and binding_validation.get("surface_acceptance_proven") is False
            and binding_validation.get("final_binding_evidence_present") is False
            and binding_validation.get("final_binding_evidence_accepted") is False
            and binding_validation.get("can_mark_final_particle_grid_bound") is False
            and binding_validation.get("final_particle_grid_bound") is False
            and binding_validation.get("launch_allowed") is False
            and binding_validation.get("would_start_warpx") is False
            and binding_validation.get("would_allocate_simulation_arrays") is False
            and binding_validation.get("would_write_final_solver_provenance")
            is False
            and binding_validation.get("would_promote_manifest") is False
            and binding_validation_case_count == 9
            and binding_validation.get("accepted_case_count") == 0
            and binding_validation_issue_count == 1
            and binding_validation.get("issues") == ["final_binding_evidence_missing"]
            and all(
                case.get("accepted") is False for case in binding_validation_cases
            )
        )
        output.append(
            metric(
                "deliverable.final_binding_evidence_validation",
                bool_status(binding_validation_ready),
                {
                    "status": binding_validation.get("status"),
                    "contract_ready": binding_validation.get("contract_ready"),
                    "acceptance_definitions_ready": binding_validation.get(
                        "acceptance_definitions_ready"
                    ),
                    "acceptance_tests_passed": binding_validation.get(
                        "acceptance_tests_passed"
                    ),
                    "acceptance_test_status": binding_validation.get(
                        "acceptance_test_status"
                    ),
                    "surface_acceptance_proven": binding_validation.get(
                        "surface_acceptance_proven"
                    ),
                    "final_binding_evidence_present": binding_validation.get(
                        "final_binding_evidence_present"
                    ),
                    "final_binding_evidence_accepted": binding_validation.get(
                        "final_binding_evidence_accepted"
                    ),
                    "can_mark_final_particle_grid_bound": binding_validation.get(
                        "can_mark_final_particle_grid_bound"
                    ),
                    "case_count": binding_validation_case_count,
                    "accepted_case_count": binding_validation.get(
                        "accepted_case_count"
                    ),
                    "issue_count": binding_validation_issue_count,
                    "issues": binding_validation.get("issues", []),
                },
                "non-promoting validation of future final binding evidence",
                (
                    "The current state should keep final binding evidence "
                    "missing and unaccepted until a real final solver run "
                    "writes final binding evidence and final-solver provenance."
                ),
                args.final_binding_evidence_validation_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.final_binding_evidence_validation",
                "missing",
                "missing",
                "runs_gourbin_2024/final_binding_evidence_validation.json",
                "The final binding evidence validation report is missing.",
                args.final_binding_evidence_validation_json,
            )
        )

    if args.final_binding_evidence_rejection_guard_json.exists():
        rejection_guard = load_json(args.final_binding_evidence_rejection_guard_json)
        guard_cases = rejection_guard.get("cases", [])
        try:
            guard_case_count = int(rejection_guard.get("case_count"))
        except (TypeError, ValueError):
            guard_case_count = -1
        try:
            accepted_case_count = int(rejection_guard.get("accepted_case_count"))
        except (TypeError, ValueError):
            accepted_case_count = -1
        try:
            validator_issue_count = int(rejection_guard.get("validator_issue_count"))
        except (TypeError, ValueError):
            validator_issue_count = -1
        try:
            guard_validation_errors = int(
                rejection_guard.get("validation_error_count")
            )
        except (TypeError, ValueError):
            guard_validation_errors = -1
        rejection_guard_ready = (
            rejection_guard.get("status")
            == "final_binding_evidence_rejection_guard_ready_rejected_non_final_candidate"
            and rejection_guard.get("scope")
            == "final_binding_evidence_rejection_guard_only_not_final_promotion"
            and rejection_guard.get("contract_ready") is True
            and rejection_guard.get("candidate_authoritative") is False
            and rejection_guard.get("candidate_written_to_real_evidence_path")
            is False
            and rejection_guard.get("real_final_binding_evidence_path_exists")
            is False
            and rejection_guard.get("validator_rejected_candidate") is True
            and rejection_guard.get("validator_status")
            == "final_binding_evidence_validation_failed"
            and rejection_guard.get("final_binding_evidence_accepted") is False
            and rejection_guard.get("can_mark_final_particle_grid_bound") is False
            and rejection_guard.get("final_particle_grid_bound") is False
            and rejection_guard.get("launch_allowed") is False
            and rejection_guard.get("would_start_warpx") is False
            and rejection_guard.get("would_allocate_simulation_arrays") is False
            and rejection_guard.get("would_write_final_solver_provenance") is False
            and rejection_guard.get("would_promote_manifest") is False
            and guard_case_count == 9
            and accepted_case_count == 0
            and validator_issue_count > 0
            and guard_validation_errors == 0
            and len(guard_cases) == 9
            and all(
                case.get("validator_accepted_case") is False
                for case in guard_cases
            )
        )
        output.append(
            metric(
                "deliverable.final_binding_evidence_rejection_guard",
                bool_status(rejection_guard_ready),
                {
                    "status": rejection_guard.get("status"),
                    "validator_status": rejection_guard.get("validator_status"),
                    "candidate_path": rejection_guard.get("candidate_path"),
                    "real_final_binding_evidence_path_exists": rejection_guard.get(
                        "real_final_binding_evidence_path_exists"
                    ),
                    "validator_rejected_candidate": rejection_guard.get(
                        "validator_rejected_candidate"
                    ),
                    "case_count": guard_case_count,
                    "accepted_case_count": accepted_case_count,
                    "validator_issue_count": validator_issue_count,
                    "validation_error_count": guard_validation_errors,
                },
                "negative-control rejection of non-final binding evidence",
                (
                    "The evidence gate should reject an over-claiming "
                    "schema-shaped candidate unless real final-run provenance, "
                    "launch transactions, and output files are present."
                ),
                args.final_binding_evidence_rejection_guard_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.final_binding_evidence_rejection_guard",
                "missing",
                "missing",
                "runs_gourbin_2024/final_binding_evidence_rejection_guard.json",
                "The final binding evidence rejection guard is missing.",
                args.final_binding_evidence_rejection_guard_json,
            )
        )

    if args.final_binding_evidence_write_guard_json.exists():
        write_guard = load_json(args.final_binding_evidence_write_guard_json)
        write_cases = write_guard.get("cases", [])
        try:
            write_case_count = int(write_guard.get("case_count"))
        except (TypeError, ValueError):
            write_case_count = -1
        try:
            write_ready_case_count = int(write_guard.get("write_ready_case_count"))
        except (TypeError, ValueError):
            write_ready_case_count = -1
        try:
            write_validation_errors = int(write_guard.get("validation_error_count"))
        except (TypeError, ValueError):
            write_validation_errors = -1
        write_guard_ready = (
            write_guard.get("status")
            == "final_binding_evidence_write_guard_ready_refused_final_runs_missing"
            and write_guard.get("scope")
            == "final_binding_evidence_write_guard_only_not_final_promotion"
            and write_guard.get("contract_ready") is True
            and write_guard.get("run_validation_passed") is False
            and int(write_guard.get("validated_run_count", -1)) == 0
            and int(write_guard.get("failed_run_count", -1)) == 9
            and write_guard.get("provenance_validation_passed") is False
            and int(write_guard.get("final_solver_provenance_ready_count", -1))
            == 0
            and write_guard.get("acceptance_definitions_ready") is True
            and write_guard.get("acceptance_tests_passed") is False
            and int(write_guard.get("accepted_final_surface_count", -1)) == 0
            and write_guard.get("surface_acceptance_proven") is False
            and int(write_guard.get("launch_transaction_attempted_count", -1)) == 0
            and write_guard.get("top_level_prerequisites_ready") is False
            and write_case_count == 9
            and write_ready_case_count == 0
            and int(write_guard.get("refused_case_count", -1)) == 9
            and write_guard.get("final_binding_evidence_present_before_guard")
            is False
            and write_guard.get("execute_requested") is False
            and write_guard.get("execution_attempted") is False
            and write_guard.get("execution_refused") is True
            and int(write_guard.get("expected_exit_code_if_execute_requested", -1))
            == 2
            and write_guard.get("write_guard_ready") is True
            and write_guard.get("write_allowed") is False
            and write_guard.get("would_write_final_binding_evidence") is False
            and write_guard.get("final_binding_evidence_written") is False
            and write_guard.get("final_particle_grid_bound") is False
            and write_guard.get("final_run_validated") is False
            and write_guard.get("launch_allowed") is False
            and write_guard.get("would_start_warpx") is False
            and write_guard.get("would_allocate_simulation_arrays") is False
            and write_guard.get("would_write_final_solver_provenance") is False
            and write_guard.get("would_promote_manifest") is False
            and write_validation_errors == 0
            and len(write_cases) == 9
            and all(case.get("write_ready") is False for case in write_cases)
            and all(
                case.get("single_real_electron_records_used") is False
                for case in write_cases
            )
        )
        output.append(
            metric(
                "deliverable.final_binding_evidence_write_guard",
                bool_status(write_guard_ready),
                {
                    "status": write_guard.get("status"),
                    "case_count": write_case_count,
                    "write_ready_case_count": write_ready_case_count,
                    "validated_run_count": write_guard.get("validated_run_count"),
                    "final_solver_provenance_ready_count": write_guard.get(
                        "final_solver_provenance_ready_count"
                    ),
                    "accepted_final_surface_count": write_guard.get(
                        "accepted_final_surface_count"
                    ),
                    "launch_transaction_attempted_count": write_guard.get(
                        "launch_transaction_attempted_count"
                    ),
                    "final_binding_evidence_written": write_guard.get(
                        "final_binding_evidence_written"
                    ),
                    "would_write_final_binding_evidence": write_guard.get(
                        "would_write_final_binding_evidence"
                    ),
                    "validation_error_count": write_validation_errors,
                },
                "Fail-closed final binding-evidence write guard",
                (
                    "The post-run binding-evidence writer should refuse until "
                    "all real final runs, provenance files, launch journals, "
                    "and surface-acceptance checks are present."
                ),
                args.final_binding_evidence_write_guard_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.final_binding_evidence_write_guard",
                "missing",
                "missing",
                "runs_gourbin_2024/final_binding_evidence_write_guard.json",
                "The final binding-evidence write guard is missing.",
                args.final_binding_evidence_write_guard_json,
            )
        )

    if args.final_solver_provenance_rehearsal_json.exists():
        provenance_rehearsal = load_json(args.final_solver_provenance_rehearsal_json)
        rehearsal_cases = provenance_rehearsal.get("cases", [])
        try:
            rehearsal_case_count = int(provenance_rehearsal.get("case_count"))
        except (TypeError, ValueError):
            rehearsal_case_count = -1
        try:
            rehearsal_ready_count = int(provenance_rehearsal.get("ready_case_count"))
        except (TypeError, ValueError):
            rehearsal_ready_count = -1
        try:
            rehearsal_validation_errors = int(
                provenance_rehearsal.get("validation_error_count")
            )
        except (TypeError, ValueError):
            rehearsal_validation_errors = -1
        try:
            rehearsal_final_ready_count = int(
                provenance_rehearsal.get("final_solver_provenance_ready_count")
            )
        except (TypeError, ValueError):
            rehearsal_final_ready_count = -1
        try:
            rehearsal_full_schedule_rows = int(
                provenance_rehearsal.get("full_schedule_total_seed_schedule_rows")
            )
        except (TypeError, ValueError):
            rehearsal_full_schedule_rows = -1
        try:
            rehearsal_full_schedule_rows_per_case = int(
                provenance_rehearsal.get(
                    "full_schedule_expected_schedule_rows_per_case"
                )
            )
        except (TypeError, ValueError):
            rehearsal_full_schedule_rows_per_case = -1
        provenance_rehearsal_ready = (
            provenance_rehearsal.get("status")
            == "final_solver_provenance_rehearsal_ready_not_final_runs"
            and provenance_rehearsal.get("scope")
            == "provenance_rehearsal_only_not_final_solver_evidence_not_paper_promotion"
            and rehearsal_case_count == 9
            and rehearsal_ready_count == 9
            and rehearsal_validation_errors == 0
            and rehearsal_final_ready_count == 0
            and provenance_rehearsal.get("contract_ready") is True
            and provenance_rehearsal.get("pilot_execution_ready") is True
            and provenance_rehearsal.get("integrated_process_binding_smoke_ready")
            is True
            and provenance_rehearsal.get("full_schedule_output_rehearsal_ready")
            is True
            and provenance_rehearsal.get("full_schedule_output_rehearsal_status")
            == "final_driver_full_schedule_output_package_rehearsal_ready_not_final_runs"
            and rehearsal_full_schedule_rows == 90000
            and rehearsal_full_schedule_rows_per_case == 10000
            and provenance_rehearsal.get("full_schedule_bookkeeping_rehearsal")
            is True
            and provenance_rehearsal.get("full_schedule_sampled_schedule_only")
            is False
            and provenance_rehearsal.get(
                "full_schedule_physics_values_are_schema_rehearsal"
            )
            is True
            and provenance_rehearsal.get("binding_readiness_ready") is True
            and provenance_rehearsal.get("writes_manifest_final_solver_provenance")
            is False
            and provenance_rehearsal.get("manifest_final_solver_provenance_files_written")
            is False
            and provenance_rehearsal.get("final_particle_grid_bound") is False
            and provenance_rehearsal.get("final_run_validated") is False
            and provenance_rehearsal.get("launch_allowed") is False
            and all(
                case.get("validation_error_count") == 0 for case in rehearsal_cases
            )
            and all(
                case.get("final_solver_provenance_ready") is False
                for case in rehearsal_cases
            )
        )
        output.append(
            metric(
                "deliverable.final_solver_provenance_rehearsal",
                bool_status(provenance_rehearsal_ready),
                {
                    "status": provenance_rehearsal.get("status"),
                    "case_count": rehearsal_case_count,
                    "ready_case_count": rehearsal_ready_count,
                    "validation_error_count": rehearsal_validation_errors,
                    "pilot_execution_ready": provenance_rehearsal.get(
                        "pilot_execution_ready"
                    ),
                    "integrated_process_binding_smoke_ready": (
                        provenance_rehearsal.get(
                            "integrated_process_binding_smoke_ready"
                        )
                    ),
                    "full_schedule_output_rehearsal_ready": (
                        provenance_rehearsal.get(
                            "full_schedule_output_rehearsal_ready"
                        )
                    ),
                    "full_schedule_total_seed_schedule_rows": (
                        rehearsal_full_schedule_rows
                    ),
                    "full_schedule_expected_schedule_rows_per_case": (
                        rehearsal_full_schedule_rows_per_case
                    ),
                    "full_schedule_bookkeeping_rehearsal": (
                        provenance_rehearsal.get(
                            "full_schedule_bookkeeping_rehearsal"
                        )
                    ),
                    "full_schedule_sampled_schedule_only": (
                        provenance_rehearsal.get("full_schedule_sampled_schedule_only")
                    ),
                    "binding_readiness_ready": provenance_rehearsal.get(
                        "binding_readiness_ready"
                    ),
                    "final_solver_provenance_ready_count": (
                        rehearsal_final_ready_count
                    ),
                    "writes_manifest_final_solver_provenance": (
                        provenance_rehearsal.get(
                            "writes_manifest_final_solver_provenance"
                        )
                    ),
                    "would_fail_final_validator_reason": provenance_rehearsal.get(
                        "would_fail_final_validator_reason"
                    ),
                },
                "non-promoting provenance schema rehearsal tied to RAM-light executable pilot evidence",
                (
                    "The final-solver provenance shape should be rehearsed from "
                    "the guarded pilot and integrated process/binding smoke "
                    "without writing promotable final_solver_provenance.json files."
                ),
                args.final_solver_provenance_rehearsal_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.final_solver_provenance_rehearsal",
                "missing",
                "missing",
                "cases/gourbin_2024/final_solver_provenance_rehearsal/final_solver_provenance_rehearsal_summary.json",
                "The non-promoting final-solver provenance rehearsal is missing.",
                args.final_solver_provenance_rehearsal_json,
            )
        )

    if args.final_binding_readiness_json.exists():
        binding_readiness = load_json(args.final_binding_readiness_json)
        try:
            binding_validation_errors = int(
                binding_readiness.get("validation_error_count")
            )
        except (TypeError, ValueError):
            binding_validation_errors = -1
        ready_surfaces = set(
            binding_readiness.get("ready_final_solver_surfaces", [])
        )
        native_smoke_surfaces = set(
            binding_readiness.get("native_smoke_ready_final_solver_surfaces", [])
        )
        unbound_surfaces = set(
            binding_readiness.get("unbound_final_solver_surfaces", [])
        )
        auxiliary_surfaces = set(
            binding_readiness.get("auxiliary_ready_surfaces", [])
        )
        all_surfaces = {
            "warpx_particle_array_injection",
            "warpx_particle_push_state_readback",
            "warpx_charge_current_deposition_arrays",
            "warpx_paper_grid_field_read_write",
            "openpmd_final_diagnostic_writer",
        }
        expected_ready: set[str] = set()
        binding_ready = (
            binding_readiness.get("status")
            == "final_binding_readiness_native_smokes_ready_final_particle_grid_unbound"
            and binding_readiness.get("scope")
            == "binding_readiness_only_not_final_solver_runs_not_paper_promotion"
            and binding_validation_errors == 0
            and binding_readiness.get("particle_container_injection_readback_ready")
            is True
            and binding_readiness.get("charge_current_deposition_arrays_ready")
            is True
            and binding_readiness.get("openpmd_final_diagnostic_writer_ready")
            is True
            and binding_readiness.get("combined_particle_grid_binding_smoke_ready")
            is True
            and binding_readiness.get("integrated_process_binding_smoke_ready")
            is True
            and binding_readiness.get("paper_grid_field_read_write_ready") is True
            and binding_readiness.get("validator_style_output_package_ready") is True
            and binding_readiness.get("final_binding_evidence_contract_ready") is True
            and binding_readiness.get("final_binding_evidence_present") is False
            and binding_readiness.get("final_binding_evidence_accepted") is False
            and int(
                binding_readiness.get("final_binding_evidence_error_count", 0) or 0
            )
            == 1
            and binding_readiness.get("final_binding_evidence_errors")
            == ["final_binding_evidence_missing"]
            and binding_readiness.get("final_binding_evidence_validation_status")
            == "final_binding_evidence_validation_ready_missing_final_binding_evidence"
            and binding_readiness.get("final_binding_evidence_validation_ready")
            is True
            and int(
                binding_readiness.get("final_binding_evidence_validation_issue_count", 0)
                or 0
            )
            == 1
            and binding_readiness.get("final_particle_grid_bound") is False
            and binding_readiness.get("launch_allowed") is False
            and binding_readiness.get("single_real_electron_records_allowed") is False
            and binding_readiness.get("final_run_validated") is False
            and ready_surfaces == expected_ready
            and native_smoke_surfaces == all_surfaces
            and unbound_surfaces == all_surfaces
            and ready_surfaces.isdisjoint(unbound_surfaces)
            and ready_surfaces | unbound_surfaces == all_surfaces
            and "validator_style_grid_output_package_writer" in auxiliary_surfaces
        )
        output.append(
            metric(
                "deliverable.final_binding_readiness",
                bool_status(binding_ready),
                {
                    "status": binding_readiness.get("status"),
                    "scope": binding_readiness.get("scope"),
                    "validation_error_count": binding_validation_errors,
                    "particle_container_injection_readback_ready": binding_readiness.get(
                        "particle_container_injection_readback_ready"
                    ),
                    "charge_current_deposition_arrays_ready": binding_readiness.get(
                        "charge_current_deposition_arrays_ready"
                    ),
                    "openpmd_final_diagnostic_writer_ready": binding_readiness.get(
                        "openpmd_final_diagnostic_writer_ready"
                    ),
                    "combined_particle_grid_binding_smoke_ready": binding_readiness.get(
                        "combined_particle_grid_binding_smoke_ready"
                    ),
                    "integrated_process_binding_smoke_ready": binding_readiness.get(
                        "integrated_process_binding_smoke_ready"
                    ),
                    "final_binding_evidence_present": binding_readiness.get(
                        "final_binding_evidence_present"
                    ),
                    "final_binding_evidence_accepted": binding_readiness.get(
                        "final_binding_evidence_accepted"
                    ),
                    "final_binding_evidence_error_count": binding_readiness.get(
                        "final_binding_evidence_error_count"
                    ),
                    "final_binding_evidence_contract_ready": binding_readiness.get(
                        "final_binding_evidence_contract_ready"
                    ),
                    "final_binding_evidence_validation_status": binding_readiness.get(
                        "final_binding_evidence_validation_status"
                    ),
                    "final_binding_evidence_validation_ready": binding_readiness.get(
                        "final_binding_evidence_validation_ready"
                    ),
                    "final_binding_evidence_validation_issue_count": binding_readiness.get(
                        "final_binding_evidence_validation_issue_count"
                    ),
                    "ready_final_solver_surfaces": sorted(ready_surfaces),
                    "native_smoke_ready_final_solver_surfaces": sorted(native_smoke_surfaces),
                    "unbound_final_solver_surfaces": sorted(unbound_surfaces),
                    "auxiliary_ready_surfaces": sorted(auxiliary_surfaces),
                    "final_particle_grid_bound": binding_readiness.get(
                        "final_particle_grid_bound"
                    ),
                },
                "native final binding ledger with particle-container, deposition, openPMD diagnostic, and grid field read/write evidenced",
                (
                    "The binding audit should account for every final WarpX "
                    "surface, mark only native weighted particle-container "
                    "injection, one-step push-state readback, charge/current "
                    "deposition array readback, openPMD diagnostic writer "
                    "readback, and paper-grid field read/write as ready from "
                    "RAM-light native smokes."
                ),
                args.final_binding_readiness_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.final_binding_readiness",
                "missing",
                "missing",
                "runs_gourbin_2024/final_binding_readiness.json",
                "The partial final binding readiness report is missing.",
                args.final_binding_readiness_json,
            )
        )

    if args.final_binding_work_order_json.exists():
        work_order = load_json(args.final_binding_work_order_json)
        tasks = work_order.get("tasks", [])
        task_ids = {str(task.get("task_id")) for task in tasks}
        launch_blockers = {str(task.get("launch_blocker")) for task in tasks}
        required_task_ids = {
            "bind_weighted_seed_schedule_to_final_particle_arrays",
            "bind_final_particle_push_state_readback",
            "bind_weighted_charge_current_deposition_arrays",
            "bind_paper_grid_field_read_write_and_feedback",
            "bind_final_openpmd_weighted_diagnostic_writer",
            "bind_executable_final_particle_grid_driver",
        }
        required_blockers = {
            "final_particle_array_injection_not_bound",
            "final_particle_push_state_readback_not_bound",
            "final_charge_current_deposition_arrays_not_bound",
            "final_paper_grid_field_read_write_not_bound",
            "openpmd_final_diagnostic_writer_not_bound",
            "final_particle_grid_not_bound",
        }
        try:
            work_order_errors = int(work_order.get("validation_error_count"))
        except (TypeError, ValueError):
            work_order_errors = -1
        work_order_ready = (
            work_order.get("status") == "final_binding_work_order_ready_not_final_bound"
            and work_order.get("scope")
            == "binding_work_order_only_not_final_solver_runs_not_paper_promotion"
            and int(work_order.get("case_count", 0) or 0) == 9
            and work_order_errors == 0
            and work_order.get("work_order_ready") is True
            and int(work_order.get("task_count", 0) or 0) == 6
            and int(work_order.get("surface_task_count", 0) or 0) == 5
            and int(work_order.get("aggregate_task_count", 0) or 0) == 1
            and int(work_order.get("native_smoke_ready_surface_count", 0) or 0) == 5
            and int(work_order.get("ready_final_solver_surface_count", -1)) == 0
            and int(work_order.get("unbound_final_solver_surface_count", 0) or 0)
            == 5
            and work_order.get("final_particle_grid_bound") is False
            and work_order.get("launch_allowed") is False
            and work_order.get("would_start_warpx") is False
            and work_order.get("would_allocate_simulation_arrays") is False
            and work_order.get("would_write_final_solver_provenance") is False
            and work_order.get("would_promote_manifest") is False
            and required_task_ids.issubset(task_ids)
            and required_blockers.issubset(launch_blockers)
            and len(tasks) == 6
            and all(task.get("native_smoke_ready") is True for task in tasks)
            and all(task.get("current_binding_ready") is False for task in tasks)
            and all(task.get("currently_unbound") is True for task in tasks)
        )
        output.append(
            metric(
                "deliverable.final_binding_work_order",
                bool_status(work_order_ready),
                {
                    "status": work_order.get("status"),
                    "case_count": work_order.get("case_count"),
                    "task_count": work_order.get("task_count"),
                    "validation_error_count": work_order_errors,
                    "native_smoke_ready_surface_count": work_order.get(
                        "native_smoke_ready_surface_count"
                    ),
                    "ready_final_solver_surface_count": work_order.get(
                        "ready_final_solver_surface_count"
                    ),
                    "unbound_final_solver_surface_count": work_order.get(
                        "unbound_final_solver_surface_count"
                    ),
                    "final_particle_grid_bound": work_order.get(
                        "final_particle_grid_bound"
                    ),
                    "task_ids": sorted(task_ids),
                    "launch_blockers": sorted(launch_blockers),
                },
                "final binding work order for unbound particle/grid surfaces",
                (
                    "The final solver path should translate each unbound "
                    "particle/grid/openPMD surface into a concrete implementation "
                    "task with native smoke support and final acceptance evidence."
                ),
                args.final_binding_work_order_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.final_binding_work_order",
                "missing",
                "missing",
                "runs_gourbin_2024/final_binding_work_order.json",
                "The final binding work order is missing.",
                args.final_binding_work_order_json,
            )
        )

    if args.final_binding_implementation_trace_json.exists():
        trace = load_json(args.final_binding_implementation_trace_json)
        traces = trace.get("traces", [])
        task_ids = {str(item.get("task_id")) for item in traces}
        surface_ids = {str(item.get("surface_id")) for item in traces}
        launch_blockers = {str(item.get("launch_blocker")) for item in traces}
        required_task_ids = {
            "bind_weighted_seed_schedule_to_final_particle_arrays",
            "bind_final_particle_push_state_readback",
            "bind_weighted_charge_current_deposition_arrays",
            "bind_paper_grid_field_read_write_and_feedback",
            "bind_final_openpmd_weighted_diagnostic_writer",
            "bind_executable_final_particle_grid_driver",
        }
        required_surfaces = {
            "warpx_particle_array_injection",
            "warpx_particle_push_state_readback",
            "warpx_charge_current_deposition_arrays",
            "warpx_paper_grid_field_read_write",
            "openpmd_final_diagnostic_writer",
            "final_particle_grid_bound",
        }
        required_blockers = {
            "final_particle_array_injection_not_bound",
            "final_particle_push_state_readback_not_bound",
            "final_charge_current_deposition_arrays_not_bound",
            "final_paper_grid_field_read_write_not_bound",
            "openpmd_final_diagnostic_writer_not_bound",
            "final_particle_grid_not_bound",
        }
        try:
            trace_errors = int(trace.get("validation_error_count"))
        except (TypeError, ValueError):
            trace_errors = -1
        trace_ready = (
            trace.get("status")
            == "final_binding_implementation_trace_ready_not_final_bound"
            and trace.get("scope")
            == "implementation_trace_only_not_final_solver_runs_not_paper_promotion"
            and int(trace.get("case_count", 0) or 0) == 9
            and trace_errors == 0
            and trace.get("implementation_trace_ready") is True
            and int(trace.get("trace_count", 0) or 0) == 6
            and int(trace.get("ready_trace_count", 0) or 0) == 6
            and int(trace.get("adapter_contract_count", 0) or 0) == 6
            and int(trace.get("adapter_contract_ready_count", 0) or 0) == 6
            and int(trace.get("adapter_contract_callable_now_count", -1)) == 0
            and trace.get("post_clearance_adapter_contracts_ready") is True
            and int(trace.get("surface_trace_count", 0) or 0) == 5
            and int(trace.get("aggregate_trace_count", 0) or 0) == 1
            and int(trace.get("native_smoke_ready_surface_count", 0) or 0) == 5
            and int(trace.get("ready_final_solver_surface_count", -1)) == 0
            and int(trace.get("unbound_final_solver_surface_count", 0) or 0) == 5
            and trace.get("final_particle_grid_bound") is False
            and trace.get("launch_allowed") is False
            and trace.get("would_start_warpx") is False
            and trace.get("would_allocate_simulation_arrays") is False
            and trace.get("would_write_final_solver_provenance") is False
            and trace.get("would_promote_manifest") is False
            and trace.get("final_run_validated") is False
            and trace.get("guarded_pilot_ready") is True
            and task_ids == required_task_ids
            and surface_ids == required_surfaces
            and launch_blockers == required_blockers
            and len(traces) == 6
            and all(item.get("implementation_trace_ready") is True for item in traces)
            and all(item.get("adapter_contract_ready") is True for item in traces)
            and all(item.get("adapter_callable_now") is False for item in traces)
            and all(item.get("native_smoke_ready") is True for item in traces)
            and all(item.get("current_binding_ready") is False for item in traces)
            and all(item.get("currently_unbound") is True for item in traces)
            and all(not item.get("missing_driver_symbols") for item in traces)
            and all(not item.get("missing_pilot_evidence_keys") for item in traces)
        )
        output.append(
            metric(
                "deliverable.final_binding_implementation_trace",
                bool_status(trace_ready),
                {
                    "status": trace.get("status"),
                    "case_count": trace.get("case_count"),
                    "trace_count": trace.get("trace_count"),
                    "ready_trace_count": trace.get("ready_trace_count"),
                    "adapter_contract_count": trace.get("adapter_contract_count"),
                    "adapter_contract_ready_count": trace.get(
                        "adapter_contract_ready_count"
                    ),
                    "adapter_contract_callable_now_count": trace.get(
                        "adapter_contract_callable_now_count"
                    ),
                    "post_clearance_adapter_contracts_ready": trace.get(
                        "post_clearance_adapter_contracts_ready"
                    ),
                    "validation_error_count": trace_errors,
                    "ready_final_solver_surface_count": trace.get(
                        "ready_final_solver_surface_count"
                    ),
                    "unbound_final_solver_surface_count": trace.get(
                        "unbound_final_solver_surface_count"
                    ),
                    "final_particle_grid_bound": trace.get(
                        "final_particle_grid_bound"
                    ),
                    "task_ids": sorted(task_ids),
                    "surface_ids": sorted(surface_ids),
                    "launch_blockers": sorted(launch_blockers),
                },
                "guarded driver trace for each unbound final binding task",
                (
                    "The final driver should expose explicit guarded routes for "
                    "all six binding work-order tasks without claiming final "
                    "particle/grid binding or permitting launch."
                ),
                args.final_binding_implementation_trace_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.final_binding_implementation_trace",
                "missing",
                "missing",
                "runs_gourbin_2024/final_binding_implementation_trace.json",
                "The final binding implementation trace is missing.",
                args.final_binding_implementation_trace_json,
            )
        )

    if args.final_bound_surface_acceptance_tests_json.exists():
        acceptance = load_json(args.final_bound_surface_acceptance_tests_json)
        tests = acceptance.get("acceptance_tests", [])
        surfaces = acceptance.get("surfaces", [])
        surface_ids = {str(surface.get("surface_id")) for surface in surfaces}
        required_surfaces = {
            "warpx_particle_array_injection",
            "warpx_particle_push_state_readback",
            "warpx_charge_current_deposition_arrays",
            "warpx_paper_grid_field_read_write",
            "openpmd_final_diagnostic_writer",
            "final_particle_grid_bound",
        }
        acceptance_ready = (
            acceptance.get("status")
            == "final_bound_surface_acceptance_tests_ready_not_executed"
            and acceptance.get("scope")
            == "acceptance_tests_only_not_final_solver_runs_not_paper_promotion"
            and acceptance.get("acceptance_definitions_ready") is True
            and int(acceptance.get("validation_error_count", -1)) == 0
            and int(acceptance.get("case_count", 0) or 0) == 9
            and int(acceptance.get("surface_count", 0) or 0) == 6
            and int(acceptance.get("acceptance_test_count", 0) or 0) == 18
            and int(acceptance.get("accepted_final_surface_count", -1)) == 0
            and acceptance.get("surface_acceptance_proven") is False
            and acceptance.get("final_particle_grid_bound") is False
            and int(acceptance.get("ready_final_solver_surface_count", -1)) == 0
            and int(acceptance.get("unbound_final_solver_surface_count", 0) or 0) == 5
            and acceptance.get("launch_allowed") is False
            and acceptance.get("would_start_warpx") is False
            and acceptance.get("would_allocate_simulation_arrays") is False
            and acceptance.get("would_write_final_solver_provenance") is False
            and acceptance.get("would_promote_manifest") is False
            and surface_ids == required_surfaces
            and all(surface.get("adapter_contract_ready") is True for surface in surfaces)
            and all(surface.get("adapter_callable_now") is False for surface in surfaces)
            and all(surface.get("surface_acceptance_proven") is False for surface in surfaces)
            and all(surface.get("surface_can_be_marked_ready") is False for surface in surfaces)
            and all(
                test.get("status") == "acceptance_test_defined_not_executed"
                for test in tests
            )
            and all(test.get("required_before_surface_ready") is True for test in tests)
            and all(test.get("execution_required") is True for test in tests)
            and all(test.get("test_passed") is False for test in tests)
            and all(test.get("current_evidence_is_sufficient") is False for test in tests)
            and all(test.get("launch_allowed") is False for test in tests)
            and all(test.get("would_start_warpx") is False for test in tests)
            and all(
                test.get("would_allocate_simulation_arrays") is False
                for test in tests
            )
            and all(
                test.get("would_write_final_solver_provenance") is False
                for test in tests
            )
            and all(test.get("would_promote_manifest") is False for test in tests)
        )
        output.append(
            metric(
                "deliverable.final_bound_surface_acceptance_tests",
                bool_status(acceptance_ready),
                {
                    "status": acceptance.get("status"),
                    "scope": acceptance.get("scope"),
                    "case_count": acceptance.get("case_count"),
                    "surface_count": acceptance.get("surface_count"),
                    "acceptance_test_count": acceptance.get("acceptance_test_count"),
                    "accepted_final_surface_count": acceptance.get(
                        "accepted_final_surface_count"
                    ),
                    "surface_acceptance_proven": acceptance.get(
                        "surface_acceptance_proven"
                    ),
                    "final_particle_grid_bound": acceptance.get(
                        "final_particle_grid_bound"
                    ),
                    "ready_final_solver_surface_count": acceptance.get(
                        "ready_final_solver_surface_count"
                    ),
                    "unbound_final_solver_surface_count": acceptance.get(
                        "unbound_final_solver_surface_count"
                    ),
                    "validation_error_count": acceptance.get(
                        "validation_error_count"
                    ),
                    "surface_ids": sorted(surface_ids),
                    "launch_allowed": acceptance.get("launch_allowed"),
                },
                "final-bound surface acceptance tests are defined but unexecuted",
                (
                    "The final binding path should have explicit runtime "
                    "evidence and negative-control tests for each surface, "
                    "while refusing to accept any surface before real final-run "
                    "outputs and provenance exist."
                ),
                args.final_bound_surface_acceptance_tests_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.final_bound_surface_acceptance_tests",
                "missing",
                "missing",
                "runs_gourbin_2024/final_bound_surface_acceptance_tests.json",
                "The final-bound surface acceptance-test ledger is missing.",
                args.final_bound_surface_acceptance_tests_json,
            )
        )

    if args.final_runtime_hook_readiness_json.exists():
        hook_readiness = load_json(args.final_runtime_hook_readiness_json)
        hooks = hook_readiness.get("hooks", [])
        try:
            hook_count = int(hook_readiness.get("hook_count"))
        except (TypeError, ValueError):
            hook_count = -1
        try:
            ready_hook_count = int(hook_readiness.get("ready_hook_count"))
        except (TypeError, ValueError):
            ready_hook_count = -1
        try:
            validation_error_count = int(
                hook_readiness.get("validation_error_count")
            )
        except (TypeError, ValueError):
            validation_error_count = -1
        required_surfaces = {
            "warpx_particle_array_injection",
            "warpx_particle_push_state_readback",
            "warpx_charge_current_deposition_arrays",
            "warpx_paper_grid_field_read_write",
            "openpmd_final_diagnostic_writer",
        }
        ready_surfaces = set(hook_readiness.get("ready_final_solver_surfaces", []))
        native_smoke_surfaces = set(hook_readiness.get("native_smoke_ready_final_solver_surfaces", []))
        unbound_surfaces = set(
            hook_readiness.get("unbound_final_solver_surfaces", [])
        )
        surfaces_accounted = required_surfaces == (ready_surfaces | unbound_surfaces)
        expected_ready_surfaces: set[str] = set()
        surface_state_ok = (
            ready_surfaces == expected_ready_surfaces
            and unbound_surfaces == required_surfaces
            and native_smoke_surfaces == required_surfaces
            and hook_readiness.get("final_binding_smoke_readiness_ready") is True
            and hook_readiness.get("final_binding_readiness_ready") is False
        )
        hook_readiness_ready = (
            hook_readiness.get("status")
            == "final_runtime_hooks_reference_aggregate_ready_not_warpx_bound"
            and hook_readiness.get("scope")
            == "runtime_hook_readiness_only_not_final_solver_runs_not_paper_promotion"
            and hook_count == 7
            and ready_hook_count == 7
            and validation_error_count == 0
            and hook_readiness.get("required_contract_steps_present") is True
            and hook_readiness.get("hook_order_matches_contract") is True
            and hook_readiness.get("native_research_process_smoke_ready") is True
            and hook_readiness.get("final_particle_grid_bound") is False
            and hook_readiness.get("launch_allowed") is False
            and hook_readiness.get("single_real_electron_records_allowed") is False
            and hook_readiness.get("particle_arrays_allocated_by_reference_path")
            is False
            and surfaces_accounted
            and surface_state_ok
            and all(hook.get("status") == "pass" for hook in hooks)
        )
        output.append(
            metric(
                "deliverable.final_runtime_hook_readiness",
                bool_status(hook_readiness_ready),
                {
                    "status": hook_readiness.get("status"),
                    "scope": hook_readiness.get("scope"),
                    "hook_count": hook_count,
                    "ready_hook_count": ready_hook_count,
                    "validation_error_count": validation_error_count,
                    "native_research_process_smoke_ready": hook_readiness.get(
                        "native_research_process_smoke_ready"
                    ),
                    "final_particle_grid_bound": hook_readiness.get(
                        "final_particle_grid_bound"
                    ),
                    "final_binding_readiness_status": hook_readiness.get(
                        "final_binding_readiness_status"
                    ),
                    "ready_final_solver_surfaces": sorted(ready_surfaces),
                    "native_smoke_ready_final_solver_surfaces": sorted(native_smoke_surfaces),
                    "unbound_final_solver_surfaces": sorted(unbound_surfaces),
                },
                "reference-backed final runtime hooks with explicit remaining unbound final-solver surfaces",
                (
                    "The final hook surface should exist before the full solver "
                    "can run as a promotable WarpX-coupled solver, while "
                    "staying non-promoting until final diagnostics, provenance, "
                    "manifest promotion, and resource budgeting are ready."
                ),
                args.final_runtime_hook_readiness_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.final_runtime_hook_readiness",
                "missing",
                "missing",
                "runs_gourbin_2024/final_runtime_hook_readiness.json",
                "The final runtime hook readiness report is missing.",
                args.final_runtime_hook_readiness_json,
            )
        )

    if args.final_resource_budget_readiness_json.exists():
        budget = load_json(args.final_resource_budget_readiness_json)
        budget_cases = budget.get("cases", [])
        try:
            budget_case_count = int(budget.get("case_count"))
        except (TypeError, ValueError):
            budget_case_count = -1
        try:
            budget_validation_errors = int(budget.get("validation_error_count"))
        except (TypeError, ValueError):
            budget_validation_errors = -1
        serial_peak = float(budget.get("serial_conservative_peak_gib", 0.0) or 0.0)
        all_cases_peak = float(
            budget.get("all_cases_concurrent_conservative_peak_gib", 0.0) or 0.0
        )
        budget_ready = (
            budget.get("status")
            == "final_resource_budget_estimated_approval_required_not_final_runs"
            and budget.get("scope")
            == "resource_budget_readiness_only_not_final_solver_runs_not_paper_promotion"
            and budget_case_count == 9
            and budget_validation_errors == 0
            and budget.get("explicit_resource_budget_approved") is False
            and budget.get("approved_budget_sufficient") is False
            and budget.get("requires_explicit_resource_budget_before_large_run")
            is True
            and budget.get("resource_budget_blocker")
            == "requires_explicit_resource_budget_before_large_run"
            and budget.get("launch_allowed") is False
            and budget.get("single_real_electron_records_allowed") is False
            and budget.get("macro_particle_caps_preserved") is True
            and budget.get("per_species_macro_particle_caps_preserved") is True
            and int(budget.get("local_debug_total_macro_particle_cap", 0) or 0)
            == 10_000
            and int(budget.get("max_total_active_macro_particle_cap", 0) or 0)
            == 30_000
            and budget.get("local_debug_total_cap_preserved") is False
            and budget.get("final_quantitative_total_cap_exceeds_local_debug_policy")
            is True
            and budget.get("total_cap_requires_explicit_human_acknowledgement")
            is True
            and serial_peak > 0.0
            and all_cases_peak >= serial_peak
            and len(budget_cases) == 9
            and all(
                int(case.get("total_active_macro_particle_cap", 0) or 0) <= 30_000
                for case in budget_cases
            )
            and all(
                int(case.get("local_debug_total_macro_particle_cap", 0) or 0)
                == 10_000
                for case in budget_cases
            )
            and all(
                case.get("total_cap_exceeds_local_debug_cap") is True
                for case in budget_cases
            )
            and all(case.get("launch_allowed") is False for case in budget_cases)
        )
        output.append(
            metric(
                "deliverable.final_resource_budget_readiness",
                bool_status(budget_ready),
                {
                    "status": budget.get("status"),
                    "case_count": budget_case_count,
                    "validation_error_count": budget_validation_errors,
                    "explicit_resource_budget_approved": budget.get(
                        "explicit_resource_budget_approved"
                    ),
                    "approved_budget_sufficient": budget.get(
                        "approved_budget_sufficient"
                    ),
                    "serial_conservative_peak_gib": budget.get(
                        "serial_conservative_peak_gib"
                    ),
                    "all_cases_concurrent_conservative_peak_gib": budget.get(
                        "all_cases_concurrent_conservative_peak_gib"
                    ),
                    "all_cases_openpmd_disk_gib": budget.get(
                        "all_cases_openpmd_disk_gib"
                    ),
                    "local_debug_total_macro_particle_cap": budget.get(
                        "local_debug_total_macro_particle_cap"
                    ),
                    "max_total_active_macro_particle_cap": budget.get(
                        "max_total_active_macro_particle_cap"
                    ),
                    "final_quantitative_total_cap_exceeds_local_debug_policy": (
                        budget.get(
                            "final_quantitative_total_cap_exceeds_local_debug_policy"
                        )
                    ),
                    "total_cap_requires_explicit_human_acknowledgement": (
                        budget.get(
                            "total_cap_requires_explicit_human_acknowledgement"
                        )
                    ),
                    "resource_budget_blocker": budget.get("resource_budget_blocker"),
                },
                "RAM-safe final-run resource budget estimate",
                (
                    "The final run path should carry a conservative RAM/disk "
                    "estimate and stay launch-disabled until explicit resource "
                    "approval is supplied."
                ),
                args.final_resource_budget_readiness_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.final_resource_budget_readiness",
                "missing",
                "missing",
                "runs_gourbin_2024/final_resource_budget_readiness.json",
                "The RAM-safe resource budget readiness report is missing.",
                args.final_resource_budget_readiness_json,
            )
        )

    if args.final_resource_approval_request_json.exists():
        request = load_json(args.final_resource_approval_request_json)
        request_cases = request.get("cases", [])
        try:
            request_case_count = int(request.get("case_count"))
        except (TypeError, ValueError):
            request_case_count = -1
        try:
            request_validation_errors = int(request.get("validation_error_count"))
        except (TypeError, ValueError):
            request_validation_errors = -1
        non_resource_prelaunch_blockers = set(
            request.get("remaining_non_resource_prelaunch_blockers", [])
        )
        postrun_promotion_blockers = set(
            request.get("remaining_postrun_promotion_blockers", [])
        )
        required_postrun_promotion_blockers = {
            "final_solver_provenance_missing_until_real_run_finishes",
            "manifest_still_points_to_candidate_outputs",
        }
        required_non_resource_prelaunch_blockers = {
            "final_paper_run_guard_refuses_until_prerequisites_ready",
        }
        phase_counts = request.get("blocker_phase_counts", {})
        request_ready = (
            request.get("status")
            == "final_resource_approval_request_ready_not_approved_not_final_runs"
            and request.get("scope")
            == "resource_approval_request_only_not_resource_approval_not_final_solver_runs"
            and request.get("final_run_execution_plan_status")
            == "final_run_execution_plan_ready_not_executed"
            and request.get("resource_budget_readiness_status")
            == "final_resource_budget_estimated_approval_required_not_final_runs"
            and request_case_count == 9
            and request_validation_errors == 0
            and request.get("approval_required_before_large_run") is True
            and request.get("approval_request_is_approval") is False
            and request.get("resource_approval_granted") is False
            and request.get("explicit_resource_budget_approved") is False
            and request.get("approved_budget_sufficient") is False
            and int(request.get("recommended_serial_concurrency", 0) or 0) == 1
            and float(request.get("requested_serial_ram_gib", 0.0) or 0.0) > 0.0
            and float(
                request.get("requested_all_cases_concurrent_ram_gib", 0.0) or 0.0
            )
            >= float(request.get("requested_serial_ram_gib", 0.0) or 0.0)
            and float(request.get("requested_openpmd_disk_gib", 0.0) or 0.0) > 0.0
            and request.get("resource_launch_blocker")
            == "requires_explicit_resource_budget_before_large_run"
            and non_resource_prelaunch_blockers
            == required_non_resource_prelaunch_blockers
            and postrun_promotion_blockers == required_postrun_promotion_blockers
            and phase_counts.get("prelaunch")
            == len(non_resource_prelaunch_blockers) + 1
            and phase_counts.get("postrun_promotion")
            == len(postrun_promotion_blockers)
            and request.get("launch_allowed") is False
            and request.get("final_run_validated") is False
            and request.get("would_start_warpx") is False
            and request.get("would_allocate_simulation_arrays") is False
            and request.get("would_write_final_solver_provenance") is False
            and request.get("single_real_electron_records_allowed") is False
            and request.get("macro_particle_caps_preserved") is True
            and request.get("per_species_macro_particle_caps_preserved") is True
            and int(request.get("local_debug_total_macro_particle_cap", 0) or 0)
            == 10_000
            and int(request.get("max_total_active_macro_particle_cap", 0) or 0)
            == 30_000
            and request.get("local_debug_total_cap_preserved") is False
            and request.get(
                "final_quantitative_total_cap_exceeds_local_debug_policy"
            )
            is True
            and request.get("total_cap_requires_explicit_human_acknowledgement")
            is True
            and request.get("final_paper_execute_guard_ready") is True
            and request.get("final_paper_execute_guard_status")
            == "final_driver_final_paper_run_refused_prerequisites_missing"
            and request.get("final_particle_grid_bound") is False
            and request.get("final_paper_execute_mode_available") is False
            and len(request_cases) == 9
            and all(case.get("approval_requested") is True for case in request_cases)
            and all(case.get("approval_granted") is False for case in request_cases)
            and all(case.get("launch_allowed") is False for case in request_cases)
            and all(case.get("would_start_warpx") is False for case in request_cases)
            and all(
                int(case.get("local_debug_total_macro_particle_cap", 0) or 0)
                == 10_000
                for case in request_cases
            )
            and all(
                int(case.get("total_active_macro_particle_cap", 0) or 0) == 30_000
                for case in request_cases
            )
            and all(
                case.get("total_cap_exceeds_local_debug_cap") is True
                for case in request_cases
            )
            and all(
                set(case.get("non_resource_prelaunch_blockers", []))
                == required_non_resource_prelaunch_blockers
                for case in request_cases
            )
            and all(
                set(case.get("postrun_promotion_blockers", []))
                == required_postrun_promotion_blockers
                for case in request_cases
            )
        )
        output.append(
            metric(
                "deliverable.final_resource_approval_request",
                bool_status(request_ready),
                {
                    "status": request.get("status"),
                    "case_count": request_case_count,
                    "validation_error_count": request_validation_errors,
                    "approval_request_is_approval": request.get(
                        "approval_request_is_approval"
                    ),
                    "resource_approval_granted": request.get(
                        "resource_approval_granted"
                    ),
                    "requested_serial_ram_gib": request.get(
                        "requested_serial_ram_gib"
                    ),
                    "requested_all_cases_concurrent_ram_gib": request.get(
                        "requested_all_cases_concurrent_ram_gib"
                    ),
                    "requested_openpmd_disk_gib": request.get(
                        "requested_openpmd_disk_gib"
                    ),
                    "local_debug_total_macro_particle_cap": request.get(
                        "local_debug_total_macro_particle_cap"
                    ),
                    "max_total_active_macro_particle_cap": request.get(
                        "max_total_active_macro_particle_cap"
                    ),
                    "final_quantitative_total_cap_exceeds_local_debug_policy": (
                        request.get(
                            "final_quantitative_total_cap_exceeds_local_debug_policy"
                        )
                    ),
                    "total_cap_requires_explicit_human_acknowledgement": (
                        request.get(
                            "total_cap_requires_explicit_human_acknowledgement"
                        )
                    ),
                    "remaining_non_resource_launch_blockers": request.get(
                        "remaining_non_resource_launch_blockers"
                    ),
                    "remaining_non_resource_prelaunch_blockers": sorted(
                        non_resource_prelaunch_blockers
                    ),
                    "remaining_postrun_promotion_blockers": sorted(
                        postrun_promotion_blockers
                    ),
                    "blocker_phase_counts": phase_counts,
                    "launch_allowed": request.get("launch_allowed"),
                },
                "Non-approving resource request for final paper runs",
                (
                    "The final run path should have a signoff package listing "
                    "the RAM/disk request and covered guarded commands while "
                    "explicitly not granting approval or launching WarpX."
                ),
                args.final_resource_approval_request_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.final_resource_approval_request",
                "missing",
                "missing",
                "runs_gourbin_2024/final_resource_approval_request.json",
                "The non-approving final resource request package is missing.",
                args.final_resource_approval_request_json,
            )
        )

    if args.final_resource_approval_token_template_json.exists():
        template_payload = load_json(args.final_resource_approval_token_template_json)
        token_template = template_payload.get("template_token_payload", {})
        unchanged_errors = set(
            template_payload.get("unchanged_template_validation_errors", [])
        )
        required_unchanged_errors = {
            "approval_token_not_granted",
            "approval_token_budget_not_approved",
            "approval_token_approved_by_missing",
            "approval_token_date_missing",
            "approval_token_ram_risk_not_acknowledged",
            "approval_token_total_macro_cap_policy_not_acknowledged",
            "approval_token_non_resource_blockers_not_acknowledged",
            "approval_token_final_runs_status_not_acknowledged",
        }
        try:
            token_template_case_count = int(template_payload.get("case_count"))
        except (TypeError, ValueError):
            token_template_case_count = -1
        try:
            token_template_errors = int(
                template_payload.get("validation_error_count")
            )
        except (TypeError, ValueError):
            token_template_errors = -1
        token_template_ready = (
            template_payload.get("status")
            == "final_resource_approval_token_template_ready_not_approval_not_final_runs"
            and template_payload.get("scope")
            == "resource_approval_token_template_only_not_approval_not_final_solver_runs"
            and token_template_case_count == 9
            and token_template_errors == 0
            and template_payload.get("template_ready") is True
            and template_payload.get("template_is_approval") is False
            and template_payload.get("template_writes_actual_approval_token")
            is False
            and template_payload.get("actual_approval_token_present") is False
            and template_payload.get("approval_request_is_approval") is False
            and template_payload.get("approval_granted") is False
            and template_payload.get("explicit_resource_budget_approved") is False
            and template_payload.get("resource_admission_allowed") is False
            and template_payload.get("launch_allowed") is False
            and template_payload.get("would_start_warpx") is False
            and template_payload.get("would_allocate_simulation_arrays") is False
            and template_payload.get("would_write_final_solver_provenance") is False
            and template_payload.get("would_promote_manifest") is False
            and template_payload.get("final_run_validated") is False
            and template_payload.get("unchanged_template_would_validate") is False
            and required_unchanged_errors.issubset(unchanged_errors)
            and isinstance(
                template_payload.get("required_approval_token_schema"), dict
            )
            and bool(template_payload.get("required_approval_token_schema"))
            and token_template.get("approval_granted") is False
            and token_template.get("explicit_resource_budget_approved") is False
            and token_template.get("acknowledges_ram_risk") is False
            and token_template.get(
                "acknowledges_final_total_macro_cap_exceeds_local_debug_cap"
            )
            is False
            and token_template.get("acknowledges_non_resource_blockers") is False
            and token_template.get("acknowledges_final_runs_not_validated_yet")
            is False
            and int(
                template_payload.get("local_debug_total_macro_particle_cap", 0) or 0
            )
            == 10_000
            and int(
                template_payload.get("max_total_active_macro_particle_cap", 0) or 0
            )
            == 30_000
            and template_payload.get(
                "final_quantitative_total_cap_exceeds_local_debug_policy"
            )
            is True
            and template_payload.get(
                "total_cap_requires_explicit_human_acknowledgement"
            )
            is True
            and int(token_template.get("approved_concurrent_cases", 0) or 0) == 1
            and float(
                template_payload.get("requested_serial_ram_gib", 0.0) or 0.0
            )
            > 0.0
            and float(
                template_payload.get("requested_openpmd_disk_gib", 0.0) or 0.0
            )
            > 0.0
            and int(
                template_payload.get("current_prelaunch_blocker_count", 0) or 0
            )
            == 2
            and int(
                template_payload.get(
                    "current_postrun_promotion_blocker_count", 0
                )
                or 0
            )
            == 2
        )
        output.append(
            metric(
                "deliverable.final_resource_approval_token_template",
                bool_status(token_template_ready),
                {
                    "status": template_payload.get("status"),
                    "case_count": token_template_case_count,
                    "validation_error_count": token_template_errors,
                    "template_ready": template_payload.get("template_ready"),
                    "template_is_approval": template_payload.get(
                        "template_is_approval"
                    ),
                    "template_writes_actual_approval_token": template_payload.get(
                        "template_writes_actual_approval_token"
                    ),
                    "actual_approval_token_present": template_payload.get(
                        "actual_approval_token_present"
                    ),
                    "resource_admission_allowed": template_payload.get(
                        "resource_admission_allowed"
                    ),
                    "approval_granted": template_payload.get("approval_granted"),
                    "explicit_resource_budget_approved": template_payload.get(
                        "explicit_resource_budget_approved"
                    ),
                    "unchanged_template_would_validate": template_payload.get(
                        "unchanged_template_would_validate"
                    ),
                    "unchanged_template_validation_errors": sorted(
                        unchanged_errors
                    ),
                    "local_debug_total_macro_particle_cap": template_payload.get(
                        "local_debug_total_macro_particle_cap"
                    ),
                    "max_total_active_macro_particle_cap": template_payload.get(
                        "max_total_active_macro_particle_cap"
                    ),
                    "total_cap_requires_explicit_human_acknowledgement": (
                        template_payload.get(
                            "total_cap_requires_explicit_human_acknowledgement"
                        )
                    ),
                },
                "Non-approving resource approval token template",
                (
                    "The final run path should expose a human-editable token "
                    "template while proving the template itself is not approval "
                    "and cannot clear resource admission unchanged."
                ),
                args.final_resource_approval_token_template_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.final_resource_approval_token_template",
                "missing",
                "missing",
                "runs_gourbin_2024/final_resource_approval_token_template.json",
                "The non-approving final resource approval token template is missing.",
                args.final_resource_approval_token_template_json,
            )
        )

    if args.final_resource_admission_guard_json.exists():
        guard = load_json(args.final_resource_admission_guard_json)
        guard_cases = guard.get("cases", [])
        try:
            guard_case_count = int(guard.get("case_count"))
        except (TypeError, ValueError):
            guard_case_count = -1
        try:
            guard_validation_errors = int(guard.get("validation_error_count"))
        except (TypeError, ValueError):
            guard_validation_errors = -1
        guard_ready = (
            guard.get("status")
            == "final_resource_admission_guard_ready_refused_no_token_not_final_runs"
            and guard.get("scope")
            == "resource_admission_guard_only_not_resource_approval_not_final_solver_runs"
            and guard_case_count == 9
            and guard_validation_errors == 0
            and guard.get("approval_token_present") is False
            and guard.get("approval_token_valid") is False
            and guard.get("resource_admission_allowed") is False
            and guard.get("resource_admission_refused") is True
            and guard.get("refusal_reason") == "approval_token_missing"
            and guard.get("approval_request_is_approval") is False
            and guard.get("resource_approval_granted") is False
            and guard.get("explicit_resource_budget_approved") is False
            and guard.get("approved_budget_sufficient") is False
            and guard.get("launch_allowed") is False
            and guard.get("would_start_warpx") is False
            and guard.get("would_allocate_simulation_arrays") is False
            and guard.get("would_write_final_solver_provenance") is False
            and guard.get("would_promote_manifest") is False
            and guard.get("final_run_validated") is False
            and guard.get("single_real_electron_records_allowed") is False
            and guard.get("macro_particle_caps_preserved") is True
            and int(guard.get("local_debug_total_macro_particle_cap", 0) or 0)
            == 10_000
            and int(guard.get("max_total_active_macro_particle_cap", 0) or 0)
            == 30_000
            and guard.get("final_quantitative_total_cap_exceeds_local_debug_policy")
            is True
            and guard.get("total_cap_requires_explicit_human_acknowledgement")
            is True
            and isinstance(guard.get("required_approval_token_schema"), dict)
            and guard.get("required_approval_token_schema", {}).get(
                "acknowledges_final_total_macro_cap_exceeds_local_debug_cap"
            )
            is True
            and guard.get("required_approval_token_schema", {}).get(
                "approved_concurrent_cases"
            )
            == 1
            and len(guard_cases) == 9
            and all(
                case.get("resource_admission_allowed") is False
                for case in guard_cases
            )
            and all(case.get("launch_allowed") is False for case in guard_cases)
            and all(case.get("would_start_warpx") is False for case in guard_cases)
            and all(
                int(case.get("local_debug_total_macro_particle_cap", 0) or 0)
                == 10_000
                for case in guard_cases
            )
            and all(
                int(case.get("total_active_macro_particle_cap", 0) or 0) == 30_000
                for case in guard_cases
            )
            and all(
                case.get("total_cap_exceeds_local_debug_cap") is True
                for case in guard_cases
            )
            and all(
                case.get("resource_launch_blocker")
                == "requires_explicit_resource_budget_before_large_run"
                for case in guard_cases
            )
        )
        output.append(
            metric(
                "deliverable.final_resource_admission_guard",
                bool_status(guard_ready),
                {
                    "status": guard.get("status"),
                    "case_count": guard_case_count,
                    "validation_error_count": guard_validation_errors,
                    "approval_token_present": guard.get("approval_token_present"),
                    "resource_admission_allowed": guard.get(
                        "resource_admission_allowed"
                    ),
                    "resource_approval_granted": guard.get(
                        "resource_approval_granted"
                    ),
                    "requested_serial_ram_gib": guard.get(
                        "requested_serial_ram_gib"
                    ),
                    "requested_openpmd_disk_gib": guard.get(
                        "requested_openpmd_disk_gib"
                    ),
                    "local_debug_total_macro_particle_cap": guard.get(
                        "local_debug_total_macro_particle_cap"
                    ),
                    "max_total_active_macro_particle_cap": guard.get(
                        "max_total_active_macro_particle_cap"
                    ),
                    "total_cap_requires_explicit_human_acknowledgement": (
                        guard.get(
                            "total_cap_requires_explicit_human_acknowledgement"
                        )
                    ),
                    "launch_allowed": guard.get("launch_allowed"),
                },
                "Fail-closed resource admission guard for final paper runs",
                (
                    "The final run path should require a separate explicit "
                    "resource approval token before resource admission can clear."
                ),
                args.final_resource_admission_guard_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.final_resource_admission_guard",
                "missing",
                "missing",
                "runs_gourbin_2024/final_resource_admission_guard.json",
                "The fail-closed final resource admission guard is missing.",
                args.final_resource_admission_guard_json,
            )
        )

    if args.final_resource_admission_rehearsal_json.exists():
        rehearsal = load_json(args.final_resource_admission_rehearsal_json)
        try:
            rehearsal_case_count = int(rehearsal.get("rehearsal_case_count"))
        except (TypeError, ValueError):
            rehearsal_case_count = -1
        try:
            rehearsal_validation_errors = int(
                rehearsal.get("validation_error_count")
            )
        except (TypeError, ValueError):
            rehearsal_validation_errors = -1
        rehearsal_ready = (
            rehearsal.get("status")
            == "final_resource_admission_rehearsal_ready_tmp_token_admitted_not_launched"
            and rehearsal.get("scope")
            == "resource_admission_rehearsal_only_tmp_token_not_approval_not_final_runs"
            and rehearsal_validation_errors == 0
            and rehearsal.get("tmp_token_present") is True
            and rehearsal.get("tmp_approval_token_under_tmp") is True
            and rehearsal.get("tmp_token_is_actual_token") is False
            and rehearsal.get("actual_approval_token_present") is False
            and rehearsal.get("rehearsal_guard_status")
            == "final_resource_admission_guard_admitted_not_launched"
            and rehearsal.get("rehearsal_resource_admission_allowed") is True
            and rehearsal.get("rehearsal_resource_approval_granted") is True
            and rehearsal.get("rehearsal_explicit_resource_budget_approved") is True
            and rehearsal.get("rehearsal_approved_budget_sufficient") is True
            and rehearsal.get("rehearsal_launch_allowed") is False
            and rehearsal.get("rehearsal_would_start_warpx") is False
            and rehearsal.get("rehearsal_would_allocate_simulation_arrays") is False
            and rehearsal.get("rehearsal_would_write_final_solver_provenance")
            is False
            and rehearsal.get("rehearsal_would_promote_manifest") is False
            and rehearsal.get("rehearsal_final_run_validated") is False
            and rehearsal_case_count == 9
            and int(
                rehearsal.get(
                    "rehearsal_case_resource_admission_allowed_count", 0
                )
                or 0
            )
            == 9
            and int(rehearsal.get("rehearsal_case_launch_allowed_count", -1)) == 0
            and rehearsal.get("rehearsal_token_is_user_approval") is False
            and rehearsal.get("rehearsal_writes_actual_approval_token") is False
            and rehearsal.get("rehearsal_attempts_execution") is False
            and int(
                rehearsal.get("local_debug_total_macro_particle_cap", 0) or 0
            )
            == 10_000
            and int(rehearsal.get("max_total_active_macro_particle_cap", 0) or 0)
            == 30_000
            and rehearsal.get("total_cap_requires_explicit_human_acknowledgement")
            is True
            and float(rehearsal.get("approved_ram_gib", 0.0) or 0.0)
            >= float(rehearsal.get("requested_serial_ram_gib", 0.0) or 0.0)
            and float(rehearsal.get("approved_openpmd_disk_gib", 0.0) or 0.0)
            >= float(rehearsal.get("requested_openpmd_disk_gib", 0.0) or 0.0)
        )
        output.append(
            metric(
                "deliverable.final_resource_admission_rehearsal",
                bool_status(rehearsal_ready),
                {
                    "status": rehearsal.get("status"),
                    "validation_error_count": rehearsal_validation_errors,
                    "tmp_token_present": rehearsal.get("tmp_token_present"),
                    "tmp_approval_token_under_tmp": rehearsal.get(
                        "tmp_approval_token_under_tmp"
                    ),
                    "tmp_token_is_actual_token": rehearsal.get(
                        "tmp_token_is_actual_token"
                    ),
                    "actual_approval_token_present": rehearsal.get(
                        "actual_approval_token_present"
                    ),
                    "rehearsal_guard_status": rehearsal.get(
                        "rehearsal_guard_status"
                    ),
                    "rehearsal_resource_admission_allowed": rehearsal.get(
                        "rehearsal_resource_admission_allowed"
                    ),
                    "rehearsal_launch_allowed": rehearsal.get(
                        "rehearsal_launch_allowed"
                    ),
                    "rehearsal_would_start_warpx": rehearsal.get(
                        "rehearsal_would_start_warpx"
                    ),
                    "rehearsal_case_count": rehearsal_case_count,
                },
                "Temporary-token resource admission rehearsal",
                (
                    "The final resource gate should be testable with a valid "
                    "temporary token while proving that the real approval token "
                    "is still absent and no launch/allocation/provenance path runs."
                ),
                args.final_resource_admission_rehearsal_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.final_resource_admission_rehearsal",
                "missing",
                "missing",
                "runs_gourbin_2024/final_resource_admission_rehearsal/final_resource_admission_rehearsal_summary.json",
                "The temporary-token final resource admission rehearsal is missing.",
                args.final_resource_admission_rehearsal_json,
            )
        )

    if args.final_dispatch_confirmation_guard_json.exists():
        confirmation = load_json(args.final_dispatch_confirmation_guard_json)
        confirmation_cases = confirmation.get("cases", [])
        unchanged_errors = set(
            confirmation.get("unchanged_template_validation_errors", [])
        )
        required_unchanged_errors = {
            "dispatch_confirmation_not_confirmed",
            "dispatch_confirmation_confirmed_by_missing",
            "dispatch_confirmation_date_missing",
            "dispatch_confirmation_resource_admission_not_acknowledged",
            "dispatch_confirmation_warpx_start_not_acknowledged",
            "dispatch_confirmation_macro_policy_not_acknowledged",
            "dispatch_confirmation_postrun_validation_not_acknowledged",
            "dispatch_confirmation_binding_evidence_not_acknowledged",
        }
        try:
            confirmation_case_count = int(confirmation.get("case_count"))
        except (TypeError, ValueError):
            confirmation_case_count = -1
        try:
            confirmation_errors = int(confirmation.get("validation_error_count"))
        except (TypeError, ValueError):
            confirmation_errors = -1
        template = confirmation.get("template_token_payload", {})
        confirmation_ready = (
            confirmation.get("status")
            == "final_dispatch_confirmation_guard_ready_refused_no_token_not_final_runs"
            and confirmation.get("scope")
            == "dispatch_confirmation_guard_only_not_execution_not_final_promotion"
            and confirmation_case_count == 9
            and confirmation_errors == 0
            and confirmation.get("dispatch_confirmation_token_present") is False
            and confirmation.get("dispatch_confirmation_token_valid") is False
            and confirmation.get("dispatch_confirmation_allowed") is False
            and confirmation.get("dispatch_confirmation_refused") is True
            and confirmation.get("real_run_confirmation_required") is True
            and confirmation.get("real_run_confirmation_present") is False
            and confirmation.get("template_is_confirmation") is False
            and confirmation.get("template_writes_actual_confirmation_token")
            is False
            and confirmation.get("unchanged_template_would_validate") is False
            and required_unchanged_errors.issubset(unchanged_errors)
            and template.get("real_run_dispatch_confirmed") is False
            and template.get("acknowledges_warpx_final_run_may_start") is False
            and confirmation.get("resource_admission_allowed") is False
            and confirmation.get("launch_allowed") is False
            and confirmation.get("would_start_warpx") is False
            and confirmation.get("would_allocate_simulation_arrays") is False
            and confirmation.get("would_write_final_solver_provenance") is False
            and confirmation.get("would_promote_manifest") is False
            and confirmation.get("final_particle_grid_bound") is False
            and confirmation.get("final_run_validated") is False
            and confirmation.get("single_real_electron_records_allowed") is False
            and len(confirmation_cases) == 9
            and all(
                case.get("real_run_confirmation_present") is False
                for case in confirmation_cases
            )
            and all(
                case.get("dispatch_confirmation_allowed") is False
                for case in confirmation_cases
            )
            and all(case.get("launch_allowed") is False for case in confirmation_cases)
            and all(
                case.get("would_start_warpx") is False
                for case in confirmation_cases
            )
        )
        output.append(
            metric(
                "deliverable.final_dispatch_confirmation_guard",
                bool_status(confirmation_ready),
                {
                    "status": confirmation.get("status"),
                    "case_count": confirmation_case_count,
                    "validation_error_count": confirmation_errors,
                    "dispatch_confirmation_token_present": confirmation.get(
                        "dispatch_confirmation_token_present"
                    ),
                    "dispatch_confirmation_allowed": confirmation.get(
                        "dispatch_confirmation_allowed"
                    ),
                    "real_run_confirmation_required": confirmation.get(
                        "real_run_confirmation_required"
                    ),
                    "real_run_confirmation_present": confirmation.get(
                        "real_run_confirmation_present"
                    ),
                    "resource_admission_allowed": confirmation.get(
                        "resource_admission_allowed"
                    ),
                    "launch_allowed": confirmation.get("launch_allowed"),
                    "would_start_warpx": confirmation.get("would_start_warpx"),
                },
                "Fail-closed final dispatch confirmation guard",
                (
                    "The final-paper path should require a separate real-run "
                    "dispatch confirmation token after resource admission and "
                    "before any WarpX final run can start."
                ),
                args.final_dispatch_confirmation_guard_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.final_dispatch_confirmation_guard",
                "missing",
                "missing",
                "runs_gourbin_2024/final_dispatch_confirmation_guard.json",
                "The fail-closed final dispatch confirmation guard is missing.",
                args.final_dispatch_confirmation_guard_json,
            )
        )

    if args.final_paper_post_clearance_dispatch_rehearsal_json.exists():
        dispatch = load_json(args.final_paper_post_clearance_dispatch_rehearsal_json)
        dispatch_cases = dispatch.get("cases", [])
        try:
            dispatch_case_count = int(dispatch.get("case_count"))
        except (TypeError, ValueError):
            dispatch_case_count = -1
        try:
            dispatch_ready_count = int(dispatch.get("ready_case_count"))
        except (TypeError, ValueError):
            dispatch_ready_count = -1
        try:
            dispatch_errors = int(dispatch.get("validation_error_count"))
        except (TypeError, ValueError):
            dispatch_errors = -1
        postrun_blockers = set(dispatch.get("postrun_promotion_blockers", []))
        runtime_blockers = set(dispatch.get("runtime_binding_evidence_blockers", []))
        dispatch_ready = (
            dispatch.get("status")
            == "final_driver_final_paper_run_post_clearance_ready_real_run_confirmation_required"
            and dispatch.get("scope")
            == "final_paper_post_clearance_dispatch_plan_only_not_solver_execution_not_paper_promotion"
            and dispatch.get("execution_mode") == "final_paper_run"
            and dispatch.get("dispatch_entrypoint_symbol") == "execute_final_paper_bound_run"
            and dispatch.get("dispatch_entrypoint_guard_invoked") is True
            and dispatch.get("dispatch_entrypoint_refused") is True
            and dispatch.get("dispatch_entrypoint_refusal_reason")
            == "real_final_run_dispatch_confirmation_missing"
            and dispatch.get("prelaunch_clearance_observed") is True
            and dispatch.get("resource_admission_allowed") is True
            and dispatch.get("real_run_confirmation_required") is True
            and dispatch.get("real_run_confirmation_present") is False
            and dispatch_case_count == 9
            and dispatch_ready_count == 9
            and dispatch.get("launch_allowed") is False
            and dispatch.get("would_start_warpx") is False
            and dispatch.get("would_allocate_simulation_arrays") is False
            and dispatch.get("would_write_final_solver_provenance") is False
            and dispatch.get("would_promote_manifest") is False
            and dispatch.get("final_particle_grid_bound") is False
            and dispatch.get("final_run_validated") is False
            and postrun_blockers
            == {
                "final_solver_provenance_missing_until_real_run_finishes",
                "manifest_still_points_to_candidate_outputs",
            }
            and runtime_blockers
            == {
                "final_charge_current_deposition_arrays_not_bound",
                "final_paper_grid_field_read_write_not_bound",
                "final_particle_array_injection_not_bound",
                "final_particle_grid_not_bound",
                "final_particle_push_state_readback_not_bound",
                "openpmd_final_diagnostic_writer_not_bound",
            }
            and dispatch.get("postrun_promotion_blockers_preserved_for_after_real_run")
            is True
            and dispatch.get(
                "runtime_binding_evidence_blockers_preserved_for_after_dispatch"
            )
            is True
            and dispatch_errors == 0
            and len(dispatch_cases) == 9
            and all(
                case.get("status")
                == "final_paper_dispatch_case_ready_real_run_confirmation_required"
                for case in dispatch_cases
            )
            and all(
                case.get("prelaunch_clearance_observed") is True
                for case in dispatch_cases
            )
            and all(
                case.get("resource_admission_allowed") is True
                for case in dispatch_cases
            )
            and all(case.get("would_start_warpx") is False for case in dispatch_cases)
            and all(
                case.get("would_allocate_simulation_arrays") is False
                for case in dispatch_cases
            )
        )
        output.append(
            metric(
                "deliverable.final_paper_post_clearance_dispatch_rehearsal",
                bool_status(dispatch_ready),
                {
                    "status": dispatch.get("status"),
                    "case_count": dispatch_case_count,
                    "ready_case_count": dispatch_ready_count,
                    "prelaunch_clearance_observed": dispatch.get(
                        "prelaunch_clearance_observed"
                    ),
                    "resource_admission_allowed": dispatch.get(
                        "resource_admission_allowed"
                    ),
                    "real_run_confirmation_required": dispatch.get(
                        "real_run_confirmation_required"
                    ),
                    "launch_allowed": dispatch.get("launch_allowed"),
                    "would_start_warpx": dispatch.get("would_start_warpx"),
                    "would_allocate_simulation_arrays": dispatch.get(
                        "would_allocate_simulation_arrays"
                    ),
                    "validation_error_count": dispatch_errors,
                },
                "Post-clearance final-paper dispatch rehearsal",
                (
                    "After resource admission is clear, the final-paper entrypoint "
                    "should reach a guarded dispatch-ready state while preserving "
                    "after-run evidence gates and still starting no WarpX work."
                ),
                args.final_paper_post_clearance_dispatch_rehearsal_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.final_paper_post_clearance_dispatch_rehearsal",
                "missing",
                "missing",
                "cases/gourbin_2024/final_solver_execution_scaffold/final_paper_post_clearance_dispatch_rehearsal/final_paper_post_clearance_dispatch_plan/final_driver_final_paper_post_clearance_dispatch_plan_summary.json",
                "The post-clearance final-paper dispatch rehearsal is missing.",
                args.final_paper_post_clearance_dispatch_rehearsal_json,
            )
        )

    if args.final_prelaunch_audit_json.exists():
        audit = load_json(args.final_prelaunch_audit_json)
        audit_cases = audit.get("cases", [])
        blockers = set(audit.get("current_launch_blockers", []))
        prelaunch_blockers = set(audit.get("current_prelaunch_blockers", []))
        postrun_promotion_blockers = set(
            audit.get("current_postrun_promotion_blockers", [])
        )
        runtime_binding_evidence_blockers = set(
            audit.get("current_runtime_binding_evidence_blockers", [])
        )
        required_blockers = {
            "final_paper_run_guard_refuses_until_prerequisites_ready",
            "final_solver_provenance_missing_until_real_run_finishes",
            "manifest_still_points_to_candidate_outputs",
            "requires_explicit_resource_budget_before_large_run",
        }
        required_runtime_binding_evidence_blockers = {
            "final_particle_array_injection_not_bound",
            "final_particle_grid_not_bound",
            "final_particle_push_state_readback_not_bound",
            "final_charge_current_deposition_arrays_not_bound",
            "final_paper_grid_field_read_write_not_bound",
            "openpmd_final_diagnostic_writer_not_bound",
        }
        required_postrun_promotion_blockers = {
            "final_solver_provenance_missing_until_real_run_finishes",
            "manifest_still_points_to_candidate_outputs",
        }
        required_after_real_run_commands = [
            "python scripts\\validate_gourbin_final_runs.py",
            "python scripts\\generate_gourbin_final_solver_provenance_write_guard.py",
            "python scripts\\validate_gourbin_final_solver_provenance.py",
            "python scripts\\generate_gourbin_final_validator_promotion_guard.py",
            "python scripts\\gourbin_final_promotion_readiness_audit.py",
            "python scripts\\classify_gourbin_candidate_outcome.py",
            "python scripts\\gourbin_reproduction_report.py",
            "python scripts\\generate_gourbin_code_bundle.py",
        ]
        required_prelaunch_blockers = (
            required_blockers - required_postrun_promotion_blockers
        )
        categories = audit.get("blocker_category_counts", {})
        phase_counts = audit.get("blocker_phase_counts", {})
        try:
            audit_case_count = int(audit.get("case_count"))
        except (TypeError, ValueError):
            audit_case_count = -1
        try:
            audit_validation_errors = int(audit.get("validation_error_count"))
        except (TypeError, ValueError):
            audit_validation_errors = -1
        audit_ready = (
            audit.get("status") == "final_prelaunch_audit_blocked_not_final_runs"
            and audit.get("scope")
            == "prelaunch_audit_only_not_resource_approval_not_final_solver_runs"
            and audit_case_count == 9
            and audit_validation_errors == 0
            and audit.get("prelaunch_clearance_granted") is False
            and audit.get("prelaunch_clearance_blocked") is True
            and audit.get("launch_allowed") is False
            and audit.get("would_start_warpx") is False
            and audit.get("would_allocate_simulation_arrays") is False
            and audit.get("would_write_final_solver_provenance") is False
            and audit.get("final_run_validated") is False
            and audit.get("resource_approval_granted") is False
            and audit.get("explicit_resource_budget_approved") is False
            and audit.get("resource_admission_guard_status")
            == "final_resource_admission_guard_ready_refused_no_token_not_final_runs"
            and audit.get("resource_admission_allowed") is False
            and audit.get("approval_token_present") is False
            and audit.get("final_particle_grid_bound") is False
            and int(audit.get("final_solver_provenance_ready_count", -1)) == 0
            and audit.get("auto_promotion_allowed") is False
            and audit.get("run_validation_status") == "fail"
            and blockers == required_blockers
            and prelaunch_blockers == required_prelaunch_blockers
            and postrun_promotion_blockers == required_postrun_promotion_blockers
            and runtime_binding_evidence_blockers
            == required_runtime_binding_evidence_blockers
            and int(audit.get("current_launch_blocker_count", 0) or 0) == len(blockers)
            and int(audit.get("current_prelaunch_blocker_count", 0) or 0)
            == len(prelaunch_blockers)
            and int(audit.get("current_postrun_promotion_blocker_count", 0) or 0)
            == len(postrun_promotion_blockers)
            and int(
                audit.get("current_runtime_binding_evidence_blocker_count", 0)
                or 0
            )
            == len(runtime_binding_evidence_blockers)
            and phase_counts.get("prelaunch") == len(prelaunch_blockers)
            and phase_counts.get("postrun_promotion")
            == len(postrun_promotion_blockers)
            and phase_counts.get("runtime_binding_evidence_after_dispatch")
            == len(runtime_binding_evidence_blockers)
            and categories.get("runtime_binding_evidence") == 6
            and categories.get("resource_approval") == 1
            and categories.get("execute_guard") == 1
            and categories.get("final_solver_provenance") == 1
            and categories.get("manifest_promotion") == 1
            and len(audit_cases) == 9
            and all(case.get("launch_allowed") is False for case in audit_cases)
            and all(
                case.get("prelaunch_clearance_granted") is False
                for case in audit_cases
            )
        )
        output.append(
            metric(
                "deliverable.final_prelaunch_audit",
                bool_status(audit_ready),
                {
                    "status": audit.get("status"),
                    "case_count": audit_case_count,
                    "validation_error_count": audit_validation_errors,
                    "prelaunch_clearance_granted": audit.get(
                        "prelaunch_clearance_granted"
                    ),
                    "current_launch_blocker_count": audit.get(
                        "current_launch_blocker_count"
                    ),
                    "current_launch_blockers": sorted(blockers),
                    "current_prelaunch_blockers": sorted(prelaunch_blockers),
                    "current_postrun_promotion_blockers": sorted(
                        postrun_promotion_blockers
                    ),
                    "blocker_category_counts": categories,
                    "blocker_phase_counts": phase_counts,
                    "resource_approval_granted": audit.get(
                        "resource_approval_granted"
                    ),
                    "resource_admission_guard_status": audit.get(
                        "resource_admission_guard_status"
                    ),
                    "resource_admission_allowed": audit.get(
                        "resource_admission_allowed"
                    ),
                    "approval_token_present": audit.get("approval_token_present"),
                    "final_particle_grid_bound": audit.get(
                        "final_particle_grid_bound"
                    ),
                    "final_solver_provenance_ready_count": audit.get(
                        "final_solver_provenance_ready_count"
                    ),
                    "auto_promotion_allowed": audit.get("auto_promotion_allowed"),
                },
                "Fail-closed final-run prelaunch blocker audit",
                (
                    "The final run path should have a machine-readable audit "
                    "that maps every remaining blocker to required evidence "
                    "while proving launch and promotion are still disabled."
                ),
                args.final_prelaunch_audit_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.final_prelaunch_audit",
                "missing",
                "missing",
                "runs_gourbin_2024/final_prelaunch_audit.json",
                "The fail-closed final prelaunch audit is missing.",
                args.final_prelaunch_audit_json,
            )
        )

    if args.final_prelaunch_clearance_rehearsal_json.exists():
        rehearsal = load_json(args.final_prelaunch_clearance_rehearsal_json)
        rehearsal_cases = rehearsal.get("cases", [])
        prelaunch_blockers = set(rehearsal.get("current_prelaunch_blockers", []))
        postrun_blockers = set(
            rehearsal.get("current_postrun_promotion_blockers", [])
        )
        required_postrun_blockers = {
            "final_solver_provenance_missing_until_real_run_finishes",
            "manifest_still_points_to_candidate_outputs",
        }
        required_surfaces = {
            "openpmd_final_diagnostic_writer",
            "warpx_charge_current_deposition_arrays",
            "warpx_paper_grid_field_read_write",
            "warpx_particle_array_injection",
            "warpx_particle_push_state_readback",
        }
        try:
            rehearsal_case_count = int(rehearsal.get("case_count"))
        except (TypeError, ValueError):
            rehearsal_case_count = -1
        try:
            rehearsal_validation_errors = int(
                rehearsal.get("validation_error_count")
            )
        except (TypeError, ValueError):
            rehearsal_validation_errors = -1
        rehearsal_ready = (
            rehearsal.get("status")
            == "final_prelaunch_clearance_rehearsal_ready_not_clearance_not_final_runs"
            and rehearsal.get("scope")
            == "prelaunch_clearance_rehearsal_only_not_resource_approval_not_final_solver_runs"
            and rehearsal_case_count == 9
            and rehearsal_validation_errors == 0
            and rehearsal.get("current_launch_allowed") is False
            and rehearsal.get("current_prelaunch_clearance_granted") is False
            and rehearsal.get("current_resource_admission_allowed") is False
            and rehearsal.get("current_final_particle_grid_bound") is False
            and rehearsal.get("current_final_run_validated") is False
            and rehearsal.get("current_would_start_warpx") is False
            and rehearsal.get("current_would_allocate_simulation_arrays") is False
            and rehearsal.get("current_would_write_final_solver_provenance") is False
            and rehearsal.get("current_would_promote_manifest") is False
            and rehearsal.get("rehearsal_allocates_simulation_arrays") is False
            and rehearsal.get("rehearsal_writes_final_solver_provenance") is False
            and rehearsal.get("rehearsal_promotes_manifest") is False
            and rehearsal.get("rehearsal_attempts_execution") is False
            and rehearsal.get("prelaunch_clearance_rehearsed_not_applied") is True
            and int(rehearsal.get("current_prelaunch_blocker_count", 0) or 0)
            == len(prelaunch_blockers)
            and len(prelaunch_blockers) == 2
            and int(
                rehearsal.get("current_postrun_promotion_blocker_count", 0) or 0
            )
            == len(postrun_blockers)
            and postrun_blockers == required_postrun_blockers
            and rehearsal.get(
                "postrun_promotion_blockers_preserved_for_after_real_run"
            )
            is True
            and set(
                rehearsal.get("required_final_solver_surfaces_after_dispatch", [])
            )
            == required_surfaces
            and int(
                rehearsal.get("required_final_solver_surface_count", 0) or 0
            )
            == 5
            and set(
                rehearsal.get("current_native_smoke_ready_final_solver_surfaces", [])
            )
            == required_surfaces
            and not rehearsal.get("current_ready_final_solver_surfaces", [])
            and set(rehearsal.get("current_unbound_final_solver_surfaces", []))
            == required_surfaces
            and len(rehearsal.get("transition_order", [])) == 6
            and len(rehearsal_cases) == 9
            and all(
                case.get("current_launch_allowed") is False
                for case in rehearsal_cases
            )
            and all(
                case.get("rehearsal_launch_not_attempted") is True
                for case in rehearsal_cases
            )
        )
        output.append(
            metric(
                "deliverable.final_prelaunch_clearance_rehearsal",
                bool_status(rehearsal_ready),
                {
                    "status": rehearsal.get("status"),
                    "case_count": rehearsal_case_count,
                    "validation_error_count": rehearsal_validation_errors,
                    "current_launch_allowed": rehearsal.get(
                        "current_launch_allowed"
                    ),
                    "current_prelaunch_clearance_granted": rehearsal.get(
                        "current_prelaunch_clearance_granted"
                    ),
                    "current_prelaunch_blocker_count": rehearsal.get(
                        "current_prelaunch_blocker_count"
                    ),
                    "current_postrun_promotion_blocker_count": rehearsal.get(
                        "current_postrun_promotion_blocker_count"
                    ),
                    "postrun_promotion_blockers_preserved_for_after_real_run": (
                        rehearsal.get(
                            "postrun_promotion_blockers_preserved_for_after_real_run"
                        )
                    ),
                    "required_final_solver_surface_count": rehearsal.get(
                        "required_final_solver_surface_count"
                    ),
                    "transition_order_count": len(
                        rehearsal.get("transition_order", [])
                    ),
                },
                "Non-executing final prelaunch-clearance rehearsal",
                (
                    "The final run path should have a machine-readable rehearsal "
                    "of the clearance transition from current prelaunch blockers "
                    "to serial launch readiness, without granting clearance or "
                    "dropping post-run promotion gates."
                ),
                args.final_prelaunch_clearance_rehearsal_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.final_prelaunch_clearance_rehearsal",
                "missing",
                "missing",
                "runs_gourbin_2024/final_prelaunch_clearance_rehearsal.json",
                "The non-executing final prelaunch-clearance rehearsal is missing.",
                args.final_prelaunch_clearance_rehearsal_json,
            )
        )

    if args.final_scan_launch_controller_json.exists():
        controller = load_json(args.final_scan_launch_controller_json)
        controller_cases = controller.get("cases", [])
        try:
            controller_case_count = int(controller.get("case_count"))
        except (TypeError, ValueError):
            controller_case_count = -1
        try:
            selected_case_count = int(controller.get("selected_case_count"))
        except (TypeError, ValueError):
            selected_case_count = -1
        try:
            controller_validation_errors = int(controller.get("validation_error_count"))
        except (TypeError, ValueError):
            controller_validation_errors = -1
        controller_ready = (
            controller.get("status")
            == "final_scan_launch_controller_ready_refused_prelaunch_blocked"
            and controller.get("scope") == "serial_launch_controller_only_not_final_solver_runs"
            and controller_case_count == 9
            and selected_case_count == 9
            and controller_validation_errors == 0
            and controller.get("controller_ready") is True
            and controller.get("execute_requested") is False
            and controller.get("execution_attempted") is False
            and controller.get("execution_refused") is True
            and int(controller.get("expected_exit_code_if_execute_requested", 0) or 0)
            == 2
            and controller.get("launch_allowed") is False
            and controller.get("prelaunch_clearance_granted") is False
            and controller.get("prelaunch_clearance_blocked") is True
            and controller.get("resource_approval_granted") is False
            and controller.get("explicit_resource_budget_approved") is False
            and controller.get("resource_admission_guard_status")
            == "final_resource_admission_guard_ready_refused_no_token_not_final_runs"
            and controller.get("resource_admission_allowed") is False
            and controller.get("approval_token_present") is False
            and int(controller.get("max_concurrent_cases", 0) or 0) == 1
            and controller.get("serial_execution_required") is True
            and controller.get("launch_transaction_contract_ready") is True
            and int(controller.get("launch_transaction_count", 0) or 0) == 9
            and int(controller.get("launch_transaction_allowed_now_count", -1)) == 0
            and int(controller.get("launch_transaction_attempted_count", -1)) == 0
            and int(
                controller.get("launch_transaction_would_start_warpx_count", -1)
            )
            == 0
            and int(
                controller.get(
                    "launch_transaction_would_write_final_solver_provenance_count",
                    -1,
                )
            )
            == 0
            and controller.get("post_clearance_transaction_order_ready") is True
            and controller.get(
                "post_clearance_launch_transactions_blocked_by_current_prelaunch"
            )
            is True
            and int(controller.get("expected_success_artifact_count_per_case", 0) or 0)
            == 8
            and controller.get("would_start_warpx") is False
            and controller.get("would_allocate_simulation_arrays") is False
            and controller.get("would_write_final_solver_provenance") is False
            and controller.get("final_run_validated") is False
            and controller.get("plan_status") == "final_run_execution_plan_ready_not_executed"
            and controller.get("prelaunch_audit_status")
            == "final_prelaunch_audit_blocked_not_final_runs"
            and controller.get("prelaunch_clearance_rehearsal_status")
            == "final_prelaunch_clearance_rehearsal_ready_not_clearance_not_final_runs"
            and controller.get("prelaunch_clearance_rehearsal_ready") is True
            and int(
                controller.get(
                    "prelaunch_clearance_rehearsal_current_prelaunch_blocker_count",
                    0,
                )
                or 0
            )
            == 2
            and controller.get("resource_approval_request_status")
            == "final_resource_approval_request_ready_not_approved_not_final_runs"
            and controller.get("resource_admission_guard_status")
            == "final_resource_admission_guard_ready_refused_no_token_not_final_runs"
            and int(controller.get("current_launch_blocker_count", 0) or 0) == 4
            and len(controller_cases) == 9
            and all(case.get("launch_allowed") is False for case in controller_cases)
            and all(case.get("would_start_warpx") is False for case in controller_cases)
            and all(
                case.get("current_command_status")
                == "guard_refuses_prerequisites_missing_expected"
                for case in controller_cases
            )
            and all(
                case.get("launch_transaction_status")
                == "launch_transaction_ready_refused_prelaunch_blocked"
                for case in controller_cases
            )
            and all(
                case.get("launch_transaction_allowed_now") is False
                for case in controller_cases
            )
            and all(
                case.get("launch_transaction_attempted") is False
                for case in controller_cases
            )
            and all(
                case.get("launch_transaction_would_start_warpx") is False
                for case in controller_cases
            )
        )
        output.append(
            metric(
                "deliverable.final_scan_launch_controller",
                bool_status(controller_ready),
                {
                    "status": controller.get("status"),
                    "case_count": controller_case_count,
                    "selected_case_count": selected_case_count,
                    "validation_error_count": controller_validation_errors,
                    "controller_ready": controller.get("controller_ready"),
                    "execute_requested": controller.get("execute_requested"),
                    "execution_attempted": controller.get("execution_attempted"),
                    "execution_refused": controller.get("execution_refused"),
                    "launch_allowed": controller.get("launch_allowed"),
                    "max_concurrent_cases": controller.get("max_concurrent_cases"),
                    "launch_transaction_contract_ready": controller.get(
                        "launch_transaction_contract_ready"
                    ),
                    "launch_transaction_count": controller.get(
                        "launch_transaction_count"
                    ),
                    "launch_transaction_allowed_now_count": controller.get(
                        "launch_transaction_allowed_now_count"
                    ),
                    "launch_transaction_attempted_count": controller.get(
                        "launch_transaction_attempted_count"
                    ),
                    "post_clearance_transaction_order_ready": controller.get(
                        "post_clearance_transaction_order_ready"
                    ),
                    "resource_admission_guard_status": controller.get(
                        "resource_admission_guard_status"
                    ),
                    "resource_admission_allowed": controller.get(
                        "resource_admission_allowed"
                    ),
                    "approval_token_present": controller.get(
                        "approval_token_present"
                    ),
                    "current_launch_blocker_count": controller.get(
                        "current_launch_blocker_count"
                    ),
                    "prelaunch_clearance_rehearsal_status": controller.get(
                        "prelaunch_clearance_rehearsal_status"
                    ),
                    "prelaunch_clearance_rehearsal_ready": controller.get(
                        "prelaunch_clearance_rehearsal_ready"
                    ),
                    "refusal_reason": controller.get("refusal_reason"),
                },
                "Fail-closed serial final-scan launch controller",
                (
                    "The final paper scan should have one serial guarded entrypoint "
                    "that maps cases to commands while refusing execution until "
                    "prelaunch/resource/binding/provenance gates clear."
                ),
                args.final_scan_launch_controller_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.final_scan_launch_controller",
                "missing",
                "missing",
                "runs_gourbin_2024/final_scan_launch_controller.json",
                "The fail-closed serial final-scan launch controller is missing.",
                args.final_scan_launch_controller_json,
            )
        )

    if args.final_launch_handoff_json.exists():
        handoff = load_json(args.final_launch_handoff_json)
        handoff_cases = handoff.get("cases", [])
        postrun_commands = handoff.get("postrun_validation_commands", [])
        postrun_command_values = [
            command.get("command") if isinstance(command, dict) else str(command)
            for command in postrun_commands
        ]
        prelaunch_blockers = set(handoff.get("current_prelaunch_blockers", []))
        postrun_blockers = set(
            handoff.get("current_postrun_promotion_blockers", [])
        )
        required_postrun_blockers = {
            "final_solver_provenance_missing_until_real_run_finishes",
            "manifest_still_points_to_candidate_outputs",
        }
        try:
            handoff_case_count = int(handoff.get("case_count"))
        except (TypeError, ValueError):
            handoff_case_count = -1
        try:
            handoff_validation_errors = int(handoff.get("validation_error_count"))
        except (TypeError, ValueError):
            handoff_validation_errors = -1
        handoff_ready = (
            handoff.get("status")
            == "final_launch_handoff_ready_refused_prelaunch_blocked_not_final_runs"
            and handoff.get("scope")
            == "launch_handoff_only_not_clearance_not_execution_not_final_promotion"
            and handoff_case_count == 9
            and handoff_validation_errors == 0
            and handoff.get("handoff_ready") is True
            and handoff.get("handoff_is_prelaunch_clearance") is False
            and handoff.get("handoff_attempts_execution") is False
            and handoff.get("execute_requested") is False
            and handoff.get("execution_attempted") is False
            and handoff.get("execution_refused") is True
            and handoff.get("launch_allowed") is False
            and handoff.get("current_launch_allowed") is False
            and handoff.get("prelaunch_clearance_granted") is False
            and handoff.get("current_prelaunch_clearance_granted") is False
            and handoff.get("resource_approval_granted") is False
            and handoff.get("explicit_resource_budget_approved") is False
            and handoff.get("resource_admission_guard_status")
            == "final_resource_admission_guard_ready_refused_no_token_not_final_runs"
            and handoff.get("resource_admission_allowed") is False
            and handoff.get("approval_token_present") is False
            and handoff.get("would_start_warpx") is False
            and handoff.get("would_allocate_simulation_arrays") is False
            and handoff.get("would_write_final_solver_provenance") is False
            and handoff.get("would_promote_manifest") is False
            and handoff.get("final_run_validated") is False
            and handoff.get("final_particle_grid_bound") is False
            and handoff.get("controller_status")
            == "final_scan_launch_controller_ready_refused_prelaunch_blocked"
            and handoff.get("controller_ready") is True
            and handoff.get("prelaunch_clearance_rehearsal_status")
            == "final_prelaunch_clearance_rehearsal_ready_not_clearance_not_final_runs"
            and handoff.get("postrun_validation_controller_status")
            == "final_postrun_validation_controller_ready_refused_final_runs_missing"
            and handoff.get("serial_execution_required") is True
            and int(handoff.get("max_concurrent_cases", 0) or 0) == 1
            and int(handoff.get("current_launch_blocker_count", 0) or 0) == 4
            and int(handoff.get("current_prelaunch_blocker_count", 0) or 0)
            == len(prelaunch_blockers)
            and len(prelaunch_blockers) == 2
            and int(
                handoff.get("current_postrun_promotion_blocker_count", 0) or 0
            )
            == len(postrun_blockers)
            and postrun_blockers == required_postrun_blockers
            and int(handoff.get("postrun_validation_command_count", 0) or 0) == 8
            and len(postrun_commands) == 8
            and "python scripts\\generate_gourbin_final_solver_provenance_write_guard.py"
            in postrun_command_values
            and handoff.get(
                "postrun_promotion_must_wait_for_final_solver_provenance"
            )
            is True
            and len(handoff_cases) == 9
            and all(case.get("launch_allowed") is False for case in handoff_cases)
            and all(case.get("would_start_warpx") is False for case in handoff_cases)
            and all(
                case.get("would_allocate_simulation_arrays") is False
                for case in handoff_cases
            )
            and all(
                case.get("would_write_final_solver_provenance") is False
                for case in handoff_cases
            )
            and all(case.get("final_run_validated") is False for case in handoff_cases)
            and all(
                case.get("current_command_status")
                == "guard_refuses_prerequisites_missing_expected"
                for case in handoff_cases
            )
            and all(
                int(case.get("prelaunch_blocker_count", 0) or 0) == 2
                for case in handoff_cases
            )
            and all(
                set(case.get("postrun_promotion_blockers", []))
                == required_postrun_blockers
                for case in handoff_cases
            )
        )
        output.append(
            metric(
                "deliverable.final_launch_handoff",
                bool_status(handoff_ready),
                {
                    "status": handoff.get("status"),
                    "case_count": handoff_case_count,
                    "validation_error_count": handoff_validation_errors,
                    "handoff_ready": handoff.get("handoff_ready"),
                    "handoff_is_prelaunch_clearance": handoff.get(
                        "handoff_is_prelaunch_clearance"
                    ),
                    "execution_attempted": handoff.get("execution_attempted"),
                    "launch_allowed": handoff.get("launch_allowed"),
                    "resource_admission_allowed": handoff.get(
                        "resource_admission_allowed"
                    ),
                    "approval_token_present": handoff.get(
                        "approval_token_present"
                    ),
                    "current_prelaunch_blocker_count": handoff.get(
                        "current_prelaunch_blocker_count"
                    ),
                    "current_postrun_promotion_blocker_count": handoff.get(
                        "current_postrun_promotion_blocker_count"
                    ),
                    "postrun_validation_command_count": handoff.get(
                        "postrun_validation_command_count"
                    ),
                    "controller_status": handoff.get("controller_status"),
                    "postrun_validation_controller_status": handoff.get(
                        "postrun_validation_controller_status"
                    ),
                },
                "Non-executing final launch handoff",
                (
                    "The final paper scan should have a concrete non-executing "
                    "handoff that maps serial guarded commands, frozen inputs, "
                    "provenance paths, resource gates, and post-run validation "
                    "commands without granting clearance."
                ),
                args.final_launch_handoff_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.final_launch_handoff",
                "missing",
                "missing",
                "runs_gourbin_2024/final_launch_handoff.json",
                "The non-executing final launch handoff is missing.",
                args.final_launch_handoff_json,
            )
        )

    if args.final_dispatch_preflight_json.exists():
        preflight = load_json(args.final_dispatch_preflight_json)
        preflight_cases = preflight.get("cases", [])
        preflight_postrun_commands = preflight.get("postrun_validation_commands", [])
        preflight_postrun_command_values = [
            command.get("command") if isinstance(command, dict) else str(command)
            for command in preflight_postrun_commands
        ]
        prelaunch_blockers = set(preflight.get("current_prelaunch_blockers", []))
        postrun_blockers = set(
            preflight.get("current_postrun_promotion_blockers", [])
        )
        required_postrun_blockers = {
            "final_solver_provenance_missing_until_real_run_finishes",
            "manifest_still_points_to_candidate_outputs",
        }
        try:
            preflight_case_count = int(preflight.get("case_count"))
        except (TypeError, ValueError):
            preflight_case_count = -1
        try:
            preflight_validation_errors = int(
                preflight.get("validation_error_count")
            )
        except (TypeError, ValueError):
            preflight_validation_errors = -1
        dispatch_preflight_ready = (
            preflight.get("status")
            == "final_dispatch_preflight_ready_refused_prelaunch_blocked_not_final_runs"
            and preflight.get("scope")
            == "dispatch_preflight_only_not_clearance_not_execution_not_final_promotion"
            and preflight_case_count == 9
            and preflight_validation_errors == 0
            and preflight.get("preflight_ready") is True
            and preflight.get("dispatch_contract_is_execution") is False
            and preflight.get("dispatch_contract_attempts_execution") is False
            and preflight.get("execute_requested") is False
            and preflight.get("execution_attempted") is False
            and preflight.get("execution_refused") is True
            and int(
                preflight.get("expected_exit_code_if_execute_requested", 0) or 0
            )
            == 2
            and preflight.get("dispatch_target_symbol")
            == "execute_final_paper_bound_run"
            and preflight.get("dispatch_target_symbol_present") is True
            and preflight.get("dispatch_target_current_status")
            == "future_contract_not_callable_until_prelaunch_clearance_and_resource_admission"
            and preflight.get("dispatch_target_callable_now") is False
            and preflight.get("dispatch_entrypoint_guard_ready") is True
            and preflight.get("dispatch_entrypoint_launch_callable_now") is False
            and preflight.get("dispatch_entrypoint_refuses_without_prelaunch_clearance")
            is True
            and preflight.get("dispatch_entrypoint_would_start_warpx") is False
            and preflight.get("dispatch_entrypoint_would_allocate_simulation_arrays")
            is False
            and preflight.get(
                "dispatch_entrypoint_would_write_final_solver_provenance"
            )
            is False
            and preflight.get("dispatch_entrypoint_would_promote_manifest") is False
            and preflight.get("current_dispatch_allowed") is False
            and preflight.get("current_launch_allowed") is False
            and preflight.get("launch_allowed") is False
            and preflight.get("post_clearance_dispatch_contract_ready") is True
            and int(
                preflight.get("final_bound_surface_adapter_contract_count", 0)
                or 0
            )
            == 6
            and int(
                preflight.get(
                    "final_bound_surface_adapter_contract_ready_count", 0
                )
                or 0
            )
            == 6
            and int(
                preflight.get(
                    "final_bound_surface_adapter_callable_now_count", -1
                )
            )
            == 0
            and preflight.get("final_bound_adapter_contract_smoke_ready") is True
            and preflight.get("final_bound_adapter_contract_smoke_status")
            == "final_driver_adapter_contract_smoke_ready_not_final_bound"
            and int(
                preflight.get(
                    "final_bound_adapter_contract_smoke_function_invoked_count",
                    0,
                )
                or 0
            )
            == 6
            and int(
                preflight.get("final_bound_adapter_contract_smoke_ready_count", 0)
                or 0
            )
            == 6
            and int(
                preflight.get(
                    "final_bound_adapter_contract_smoke_callable_now_count", -1
                )
            )
            == 0
            and preflight.get("post_clearance_dispatch_expected_once_gates_clear")
            is True
            and preflight.get("current_prelaunch_blockers_block_dispatch") is True
            and preflight.get("postrun_promotion_blockers_block_dispatch") is False
            and preflight.get("requires_prelaunch_clearance_before_dispatch") is True
            and preflight.get("requires_resource_admission_before_dispatch") is True
            and preflight.get("requires_final_particle_grid_bound_before_dispatch")
            is False
            and preflight.get(
                "requires_all_final_solver_surfaces_bound_before_dispatch"
            )
            is False
            and preflight.get("requires_final_binding_evidence_after_dispatch")
            is True
            and preflight.get("requires_final_solver_provenance_before_dispatch")
            is False
            and preflight.get("requires_manifest_promotion_before_dispatch") is False
            and preflight.get("requires_final_solver_provenance_after_dispatch")
            is True
            and preflight.get("resource_admission_guard_status")
            == "final_resource_admission_guard_ready_refused_no_token_not_final_runs"
            and preflight.get("resource_admission_allowed") is False
            and preflight.get("approval_token_present") is False
            and preflight.get("prelaunch_clearance_granted") is False
            and preflight.get("current_prelaunch_clearance_granted") is False
            and preflight.get("final_particle_grid_bound") is False
            and preflight.get("would_start_warpx") is False
            and preflight.get("would_allocate_simulation_arrays") is False
            and preflight.get("would_write_final_solver_provenance") is False
            and preflight.get("would_promote_manifest") is False
            and preflight.get("final_run_validated") is False
            and preflight.get("controller_status")
            == "final_scan_launch_controller_ready_refused_prelaunch_blocked"
            and preflight.get("handoff_status")
            == "final_launch_handoff_ready_refused_prelaunch_blocked_not_final_runs"
            and preflight.get("postrun_validation_controller_status")
            == "final_postrun_validation_controller_ready_refused_final_runs_missing"
            and int(preflight.get("current_prelaunch_blocker_count", 0) or 0)
            == len(prelaunch_blockers)
            and len(prelaunch_blockers) == 2
            and int(
                preflight.get("current_postrun_promotion_blocker_count", 0) or 0
            )
            == len(postrun_blockers)
            and postrun_blockers == required_postrun_blockers
            and int(preflight.get("postrun_validation_command_count", 0) or 0)
            == 8
            and "python scripts\\generate_gourbin_final_solver_provenance_write_guard.py"
            in preflight_postrun_command_values
            and len(preflight_cases) == 9
            and all(
                case.get("current_dispatch_allowed") is False
                for case in preflight_cases
            )
            and all(case.get("launch_allowed") is False for case in preflight_cases)
            and all(
                case.get("would_start_warpx") is False
                for case in preflight_cases
            )
            and all(
                case.get("would_allocate_simulation_arrays") is False
                for case in preflight_cases
            )
            and all(
                case.get("would_write_final_solver_provenance") is False
                for case in preflight_cases
            )
            and all(
                case.get("would_promote_manifest") is False
                for case in preflight_cases
            )
            and all(
                case.get("final_run_validated") is False
                for case in preflight_cases
            )
            and all(
                case.get("expected_future_dispatch_target")
                == "execute_final_paper_bound_run"
                for case in preflight_cases
            )
            and all(
                case.get("dispatch_target_symbol_present") is True
                for case in preflight_cases
            )
            and all(
                case.get("dispatch_target_callable_now") is False
                for case in preflight_cases
            )
            and all(
                case.get("dispatch_entrypoint_guard_ready") is True
                for case in preflight_cases
            )
            and all(
                case.get("dispatch_entrypoint_launch_callable_now") is False
                for case in preflight_cases
            )
            and all(
                case.get("dispatch_entrypoint_refuses_without_prelaunch_clearance")
                is True
                for case in preflight_cases
            )
            and all(
                case.get("postrun_promotion_blockers_block_dispatch") is False
                for case in preflight_cases
            )
            and all(
                case.get("requires_final_solver_provenance_before_dispatch")
                is False
                for case in preflight_cases
            )
            and all(
                case.get("requires_manifest_promotion_before_dispatch") is False
                for case in preflight_cases
            )
            and all(
                case.get("requires_final_solver_provenance_after_dispatch") is True
                for case in preflight_cases
            )
            and all(
                case.get("current_command_status")
                == "guard_refuses_prerequisites_missing_expected"
                for case in preflight_cases
            )
            and all(
                int(case.get("prelaunch_blocker_count", 0) or 0) == 2
                for case in preflight_cases
            )
            and all(
                set(case.get("postrun_promotion_blockers", []))
                == required_postrun_blockers
                for case in preflight_cases
            )
        )
        output.append(
            metric(
                "deliverable.final_dispatch_preflight",
                bool_status(dispatch_preflight_ready),
                {
                    "status": preflight.get("status"),
                    "case_count": preflight_case_count,
                    "validation_error_count": preflight_validation_errors,
                    "preflight_ready": preflight.get("preflight_ready"),
                    "dispatch_target_symbol": preflight.get(
                        "dispatch_target_symbol"
                    ),
                    "dispatch_target_symbol_present": preflight.get(
                        "dispatch_target_symbol_present"
                    ),
                    "dispatch_target_callable_now": preflight.get(
                        "dispatch_target_callable_now"
                    ),
                    "dispatch_entrypoint_guard_ready": preflight.get(
                        "dispatch_entrypoint_guard_ready"
                    ),
                    "dispatch_entrypoint_launch_callable_now": preflight.get(
                        "dispatch_entrypoint_launch_callable_now"
                    ),
                    "current_dispatch_allowed": preflight.get(
                        "current_dispatch_allowed"
                    ),
                    "post_clearance_dispatch_contract_ready": preflight.get(
                        "post_clearance_dispatch_contract_ready"
                    ),
                    "final_bound_surface_adapter_contract_count": preflight.get(
                        "final_bound_surface_adapter_contract_count"
                    ),
                    "final_bound_surface_adapter_contract_ready_count": preflight.get(
                        "final_bound_surface_adapter_contract_ready_count"
                    ),
                    "final_bound_surface_adapter_callable_now_count": preflight.get(
                        "final_bound_surface_adapter_callable_now_count"
                    ),
                    "final_bound_adapter_contract_smoke_ready": preflight.get(
                        "final_bound_adapter_contract_smoke_ready"
                    ),
                    "final_bound_adapter_contract_smoke_status": preflight.get(
                        "final_bound_adapter_contract_smoke_status"
                    ),
                    "final_bound_adapter_contract_smoke_function_invoked_count": preflight.get(
                        "final_bound_adapter_contract_smoke_function_invoked_count"
                    ),
                    "final_bound_adapter_contract_smoke_ready_count": preflight.get(
                        "final_bound_adapter_contract_smoke_ready_count"
                    ),
                    "final_bound_adapter_contract_smoke_callable_now_count": preflight.get(
                        "final_bound_adapter_contract_smoke_callable_now_count"
                    ),
                    "postrun_promotion_blockers_block_dispatch": preflight.get(
                        "postrun_promotion_blockers_block_dispatch"
                    ),
                    "current_prelaunch_blocker_count": preflight.get(
                        "current_prelaunch_blocker_count"
                    ),
                    "current_postrun_promotion_blocker_count": preflight.get(
                        "current_postrun_promotion_blocker_count"
                    ),
                    "postrun_validation_command_count": preflight.get(
                        "postrun_validation_command_count"
                    ),
                },
                "Non-executing final dispatch preflight",
                (
                    "The final paper workflow should name the future bound-run "
                    "dispatch target while proving that it is not callable in "
                    "the current prelaunch-blocked workspace and that post-run "
                    "provenance/manifest checks remain after-dispatch gates."
                ),
                args.final_dispatch_preflight_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.final_dispatch_preflight",
                "missing",
                "missing",
                "runs_gourbin_2024/final_dispatch_preflight.json",
                "The non-executing final dispatch preflight is missing.",
                args.final_dispatch_preflight_json,
            )
        )

    if args.final_postrun_validation_controller_json.exists():
        postrun = load_json(args.final_postrun_validation_controller_json)
        postrun_cases = postrun.get("cases", [])
        postrun_steps = postrun.get("pipeline_steps", [])
        step_ids = {str(step.get("step_id")) for step in postrun_steps}
        required_steps = {
            "validate_final_run_outputs",
            "guard_final_solver_provenance_write",
            "validate_final_solver_provenance",
            "guard_status_only_manifest_promotion",
            "audit_final_promotion_readiness",
            "classify_independent_outcome",
            "refresh_verification_report",
            "refresh_code_bundle",
        }
        try:
            postrun_case_count = int(postrun.get("case_count"))
        except (TypeError, ValueError):
            postrun_case_count = -1
        try:
            postrun_step_count = int(postrun.get("pipeline_step_count"))
        except (TypeError, ValueError):
            postrun_step_count = -1
        try:
            postrun_validation_errors = int(postrun.get("validation_error_count"))
        except (TypeError, ValueError):
            postrun_validation_errors = -1
        postrun_ready = (
            postrun.get("status")
            == "final_postrun_validation_controller_ready_refused_final_runs_missing"
            and postrun.get("scope") == "postrun_validation_controller_only_not_final_promotion"
            and postrun_case_count == 9
            and postrun_step_count == 8
            and postrun.get("provenance_write_guard_status")
            == "final_solver_provenance_write_guard_ready_refused_final_runs_missing"
            and int(postrun.get("provenance_write_guard_write_allowed_count", -1))
            == 0
            and int(postrun.get("provenance_write_guard_existing_target_count", -1))
            == 0
            and postrun_validation_errors == 0
            and postrun.get("controller_ready") is True
            and postrun.get("execute_requested") is False
            and postrun.get("execution_attempted") is False
            and postrun.get("execution_refused") is True
            and int(postrun.get("expected_exit_code_if_execute_requested", 0) or 0)
            == 2
            and postrun.get("postrun_validation_allowed_now") is False
            and postrun.get("launch_allowed") is False
            and postrun.get("would_start_warpx") is False
            and postrun.get("would_allocate_simulation_arrays") is False
            and postrun.get("would_write_final_solver_provenance") is False
            and postrun.get("would_promote_manifest") is False
            and postrun.get("auto_promotion_allowed") is False
            and int(postrun.get("final_run_validated_count", -1)) == 0
            and int(postrun.get("final_solver_provenance_ready_count", -1)) == 0
            and int(postrun.get("provenance_file_missing_count", -1)) == 9
            and int(postrun.get("manifest_status_not_passed_count", -1)) == 9
            and postrun.get("final_claim_decision_class") == "not_evaluable"
            and required_steps.issubset(step_ids)
            and len(postrun_cases) == 9
            and all(
                case.get("postrun_validation_allowed_now") is False
                for case in postrun_cases
            )
            and all(case.get("can_promote_now") is False for case in postrun_cases)
        )
        output.append(
            metric(
                "deliverable.final_postrun_validation_controller",
                bool_status(postrun_ready),
                {
                    "status": postrun.get("status"),
                    "case_count": postrun_case_count,
                    "pipeline_step_count": postrun_step_count,
                    "validation_error_count": postrun_validation_errors,
                    "controller_ready": postrun.get("controller_ready"),
                    "execute_requested": postrun.get("execute_requested"),
                    "execution_attempted": postrun.get("execution_attempted"),
                    "execution_refused": postrun.get("execution_refused"),
                    "postrun_validation_allowed_now": postrun.get(
                        "postrun_validation_allowed_now"
                    ),
                    "final_run_validated_count": postrun.get(
                        "final_run_validated_count"
                    ),
                    "final_solver_provenance_ready_count": postrun.get(
                        "final_solver_provenance_ready_count"
                    ),
                    "final_claim_decision_class": postrun.get(
                        "final_claim_decision_class"
                    ),
                    "pipeline_step_ids": sorted(step_ids),
                    "refusal_reason": postrun.get("refusal_reason"),
                },
                "Fail-closed final post-run validation controller",
                (
                    "The final paper workflow should define the validation, "
                    "provenance, promotion-audit, outcome-classification, and "
                    "report-refresh sequence while refusing promotion until real "
                    "final outputs exist."
                ),
                args.final_postrun_validation_controller_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.final_postrun_validation_controller",
                "missing",
                "missing",
                "runs_gourbin_2024/final_postrun_validation_controller.json",
                "The fail-closed final post-run validation controller is missing.",
                args.final_postrun_validation_controller_json,
            )
        )

    if args.final_run_execution_plan_json.exists():
        execution_plan = load_json(args.final_run_execution_plan_json)
        plan_cases = execution_plan.get("cases", [])
        try:
            plan_case_count = int(execution_plan.get("case_count"))
        except (TypeError, ValueError):
            plan_case_count = -1
        try:
            plan_ready_count = int(execution_plan.get("plan_ready_case_count"))
        except (TypeError, ValueError):
            plan_ready_count = -1
        try:
            validation_error_count = int(
                execution_plan.get("validation_error_count")
            )
        except (TypeError, ValueError):
            validation_error_count = -1
        blockers = set(execution_plan.get("remaining_launch_blockers", []))
        prelaunch_blockers = set(execution_plan.get("prelaunch_blockers", []))
        postrun_promotion_blockers = set(
            execution_plan.get("postrun_promotion_blockers", [])
        )
        runtime_binding_evidence_blockers = set(
            execution_plan.get("runtime_binding_evidence_blockers", [])
        )
        phase_counts = execution_plan.get("blocker_phase_counts", {})
        try:
            plan_guarded_pilot_macro_particles = int(
                execution_plan.get("guarded_pilot_macro_particles")
            )
        except (TypeError, ValueError):
            plan_guarded_pilot_macro_particles = -1
        required_blockers = {
            "final_paper_run_guard_refuses_until_prerequisites_ready",
            "final_solver_provenance_missing_until_real_run_finishes",
            "manifest_still_points_to_candidate_outputs",
            "requires_explicit_resource_budget_before_large_run",
        }
        required_runtime_binding_evidence_blockers = {
            "final_particle_array_injection_not_bound",
            "final_particle_grid_not_bound",
            "final_particle_push_state_readback_not_bound",
            "final_charge_current_deposition_arrays_not_bound",
            "final_paper_grid_field_read_write_not_bound",
            "openpmd_final_diagnostic_writer_not_bound",
        }
        required_postrun_promotion_blockers = {
            "final_solver_provenance_missing_until_real_run_finishes",
            "manifest_still_points_to_candidate_outputs",
        }
        required_prelaunch_blockers = (
            required_blockers - required_postrun_promotion_blockers
        )
        execution_plan_ready = (
            execution_plan.get("status") == "final_run_execution_plan_ready_not_executed"
            and execution_plan.get("scope")
            == "execution_plan_only_not_final_solver_runs_not_paper_promotion"
            and plan_case_count == 9
            and plan_ready_count == 9
            and validation_error_count == 0
            and execution_plan.get("launch_allowed") is False
            and execution_plan.get("launch_allowed_after_prelaunch_clearance")
            is False
            and execution_plan.get("prelaunch_blockers_block_launch") is True
            and execution_plan.get("postrun_promotion_blockers_block_launch")
            is False
            and execution_plan.get("default_action") == "do_not_execute_final_runs"
            and execution_plan.get("required_after_real_run_commands")
            == required_after_real_run_commands
            and int(
                execution_plan.get("required_after_real_run_command_count", 0)
                or 0
            )
            == len(required_after_real_run_commands)
            and execution_plan.get("runtime_hook_readiness_status")
            == "final_runtime_hooks_reference_aggregate_ready_not_warpx_bound"
            and execution_plan.get("final_particle_grid_bound") is False
            and execution_plan.get("plan_generation_allocates_simulation_arrays")
            is False
            and execution_plan.get("single_real_electron_records_allowed") is False
            and execution_plan.get("macro_particle_caps_preserved") is True
            and execution_plan.get("final_bound_adapter_contract_smoke_ready")
            is True
            and execution_plan.get("final_bound_adapter_contract_smoke_status")
            == "final_driver_adapter_contract_smoke_ready_not_final_bound"
            and int(
                execution_plan.get(
                    "final_bound_adapter_contract_smoke_function_invoked_count",
                    0,
                )
                or 0
            )
            == 6
            and int(
                execution_plan.get(
                    "final_bound_adapter_contract_smoke_ready_count", 0
                )
                or 0
            )
            == 6
            and int(
                execution_plan.get(
                    "final_bound_adapter_contract_smoke_callable_now_count", -1
                )
            )
            == 0
            and int(
                execution_plan.get(
                    "final_bound_adapter_contract_smoke_attempts_execution_count",
                    -1,
                )
            )
            == 0
            and execution_plan.get("guarded_pilot_execution_ready") is True
            and execution_plan.get("guarded_pilot_execution_status")
            == "final_driver_ram_light_binding_pilot_ready_not_final_runs"
            and 0 < plan_guarded_pilot_macro_particles <= 100
            and execution_plan.get("guarded_pilot_output_package_rehearsal_ready")
            is True
            and execution_plan.get("guarded_pilot_output_package_rehearsal_status")
            == "final_driver_output_package_rehearsal_ready_not_final_runs"
            and int(
                execution_plan.get(
                    "guarded_pilot_output_package_rehearsal_case_count", 0
                )
                or 0
            )
            == 9
            and int(
                execution_plan.get(
                    "guarded_pilot_output_package_rehearsal_required_file_count",
                    0,
                )
                or 0
            )
            == 63
            and execution_plan.get(
                "guarded_pilot_output_package_rehearsal_sampled_schedule_only"
            )
            is True
            and execution_plan.get(
                "guarded_pilot_full_schedule_output_package_rehearsal_ready"
            )
            is True
            and execution_plan.get(
                "guarded_pilot_full_schedule_output_package_rehearsal_status"
            )
            == "final_driver_full_schedule_output_package_rehearsal_ready_not_final_runs"
            and int(
                execution_plan.get(
                    "guarded_pilot_full_schedule_output_package_rehearsal_case_count",
                    0,
                )
                or 0
            )
            == 9
            and int(
                execution_plan.get(
                    "guarded_pilot_full_schedule_output_package_rehearsal_required_file_count",
                    0,
                )
                or 0
            )
            == 63
            and int(
                execution_plan.get(
                    "guarded_pilot_full_schedule_output_package_rehearsal_total_seed_schedule_rows",
                    0,
                )
                or 0
            )
            == 90_000
            and execution_plan.get(
                "guarded_pilot_full_schedule_output_package_rehearsal_full_schedule_bookkeeping"
            )
            is True
            and execution_plan.get(
                "guarded_pilot_full_schedule_output_package_rehearsal_physics_values_are_schema_rehearsal"
            )
            is True
            and execution_plan.get("final_solver_provenance_rehearsal_ready") is True
            and execution_plan.get("final_solver_provenance_rehearsal_status")
            == "final_solver_provenance_rehearsal_ready_not_final_runs"
            and execution_plan.get(
                "final_solver_provenance_rehearsal_full_schedule_ready"
            )
            is True
            and execution_plan.get(
                "final_solver_provenance_rehearsal_full_schedule_status"
            )
            == "final_driver_full_schedule_output_package_rehearsal_ready_not_final_runs"
            and int(
                execution_plan.get(
                    "final_solver_provenance_rehearsal_full_schedule_total_seed_rows",
                    0,
                )
                or 0
            )
            == 90_000
            and int(
                execution_plan.get(
                    "final_solver_provenance_rehearsal_full_schedule_rows_per_case",
                    0,
                )
                or 0
            )
            == 10_000
            and execution_plan.get(
                "final_solver_provenance_rehearsal_full_schedule_bookkeeping"
            )
            is True
            and execution_plan.get(
                "final_solver_provenance_rehearsal_full_schedule_sampled_schedule_only"
            )
            is False
            and execution_plan.get(
                "final_solver_provenance_rehearsal_physics_values_are_schema_rehearsal"
            )
            is True
            and execution_plan.get("final_paper_execute_guard_ready") is True
            and execution_plan.get("final_paper_execute_guard_status")
            == "final_driver_final_paper_run_refused_prerequisites_missing"
            and int(execution_plan.get("final_paper_execute_guard_exit_code", -1) or -1)
            == 2
            and execution_plan.get("final_paper_execute_guard_launch_allowed") is False
            and execution_plan.get("final_paper_execute_guard_refusal_expected") is True
            and execution_plan.get("final_paper_execute_guard_resource_admission_status")
            == "final_resource_admission_guard_ready_refused_no_token_not_final_runs"
            and execution_plan.get("final_paper_execute_guard_resource_admission_allowed")
            is False
            and execution_plan.get("final_paper_execute_guard_approval_token_present")
            is False
            and execution_plan.get(
                "final_paper_execute_guard_launch_allowed_after_prelaunch_clearance"
            )
            is False
            and execution_plan.get(
                "final_paper_execute_guard_prelaunch_blockers_block_launch"
            )
            is True
            and execution_plan.get(
                "final_paper_execute_guard_postrun_promotion_blockers_block_launch"
            )
            is False
            and execution_plan.get("final_paper_execute_mode_available") is False
            and execution_plan.get("resource_budget_estimate_ready") is True
            and execution_plan.get("resource_budget_readiness_status")
            in {
                "final_resource_budget_estimated_approval_required_not_final_runs",
                "final_resource_budget_approved_not_executed",
            }
            and float(
                execution_plan.get("resource_budget_serial_conservative_peak_gib", 0.0)
                or 0.0
            )
            > 0.0
            and blockers == required_blockers
            and prelaunch_blockers == required_prelaunch_blockers
            and postrun_promotion_blockers == required_postrun_promotion_blockers
            and runtime_binding_evidence_blockers
            == required_runtime_binding_evidence_blockers
            and phase_counts.get("prelaunch") == len(prelaunch_blockers)
            and phase_counts.get("postrun_promotion")
            == len(postrun_promotion_blockers)
            and phase_counts.get("runtime_binding_evidence_after_dispatch")
            == len(runtime_binding_evidence_blockers)
            and all(case.get("launch_allowed") is False for case in plan_cases)
            and all(
                set(case.get("prelaunch_blockers", []))
                == required_prelaunch_blockers
                for case in plan_cases
            )
            and all(
                set(case.get("runtime_binding_evidence_blockers", []))
                == required_runtime_binding_evidence_blockers
                for case in plan_cases
            )
            and all(
                set(case.get("postrun_promotion_blockers", []))
                == required_postrun_promotion_blockers
                for case in plan_cases
            )
            and all(
                case.get("status")
                == "final_run_execution_plan_case_ready_not_executed"
                for case in plan_cases
            )
            and all(
                case.get("required_after_real_run_commands")
                == required_after_real_run_commands
                for case in plan_cases
            )
            and all(
                int(case.get("required_after_real_run_command_count", 0) or 0)
                == len(required_after_real_run_commands)
                for case in plan_cases
            )
            and all(
                int(case.get("nominal_grid_cells", 0) or 0) == 144_000
                for case in plan_cases
            )
            and all(
                int(case.get("nominal_time_steps", 0) or 0) == 668
                for case in plan_cases
            )
        )
        output.append(
            metric(
                "deliverable.final_run_execution_plan",
                bool_status(execution_plan_ready),
                {
                    "status": execution_plan.get("status"),
                    "scope": execution_plan.get("scope"),
                    "case_count": plan_case_count,
                    "plan_ready_case_count": plan_ready_count,
                    "validation_error_count": validation_error_count,
                    "launch_allowed": execution_plan.get("launch_allowed"),
                    "launch_allowed_after_prelaunch_clearance": execution_plan.get(
                        "launch_allowed_after_prelaunch_clearance"
                    ),
                    "prelaunch_blockers_block_launch": execution_plan.get(
                        "prelaunch_blockers_block_launch"
                    ),
                    "postrun_promotion_blockers_block_launch": execution_plan.get(
                        "postrun_promotion_blockers_block_launch"
                    ),
                    "default_action": execution_plan.get("default_action"),
                    "required_after_real_run_command_count": execution_plan.get(
                        "required_after_real_run_command_count"
                    ),
                    "runtime_hook_readiness_status": execution_plan.get(
                        "runtime_hook_readiness_status"
                    ),
                    "final_particle_grid_bound": execution_plan.get(
                        "final_particle_grid_bound"
                    ),
                    "final_bound_adapter_contract_smoke_ready": execution_plan.get(
                        "final_bound_adapter_contract_smoke_ready"
                    ),
                    "final_bound_adapter_contract_smoke_status": execution_plan.get(
                        "final_bound_adapter_contract_smoke_status"
                    ),
                    "final_bound_adapter_contract_smoke_function_invoked_count": execution_plan.get(
                        "final_bound_adapter_contract_smoke_function_invoked_count"
                    ),
                    "final_bound_adapter_contract_smoke_ready_count": execution_plan.get(
                        "final_bound_adapter_contract_smoke_ready_count"
                    ),
                    "final_bound_adapter_contract_smoke_callable_now_count": execution_plan.get(
                        "final_bound_adapter_contract_smoke_callable_now_count"
                    ),
                    "remaining_launch_blockers": sorted(blockers),
                    "prelaunch_blockers": sorted(prelaunch_blockers),
                    "postrun_promotion_blockers": sorted(
                        postrun_promotion_blockers
                    ),
                    "blocker_phase_counts": phase_counts,
                    "final_solver_provenance_rehearsal_status": (
                        execution_plan.get("final_solver_provenance_rehearsal_status")
                    ),
                    "final_solver_provenance_rehearsal_ready": (
                        execution_plan.get("final_solver_provenance_rehearsal_ready")
                    ),
                    "final_solver_provenance_rehearsal_full_schedule_ready": (
                        execution_plan.get(
                            "final_solver_provenance_rehearsal_full_schedule_ready"
                        )
                    ),
                    "final_solver_provenance_rehearsal_full_schedule_total_seed_rows": (
                        execution_plan.get(
                            "final_solver_provenance_rehearsal_full_schedule_total_seed_rows"
                        )
                    ),
                    "final_solver_provenance_rehearsal_full_schedule_bookkeeping": (
                        execution_plan.get(
                            "final_solver_provenance_rehearsal_full_schedule_bookkeeping"
                        )
                    ),
                    "guarded_pilot_execution_ready": execution_plan.get(
                        "guarded_pilot_execution_ready"
                    ),
                    "guarded_pilot_execution_status": execution_plan.get(
                        "guarded_pilot_execution_status"
                    ),
                    "guarded_pilot_macro_particles": (
                        plan_guarded_pilot_macro_particles
                    ),
                    "guarded_pilot_output_package_rehearsal_ready": (
                        execution_plan.get(
                            "guarded_pilot_output_package_rehearsal_ready"
                        )
                    ),
                    "guarded_pilot_output_package_rehearsal_status": (
                        execution_plan.get(
                            "guarded_pilot_output_package_rehearsal_status"
                        )
                    ),
                    "guarded_pilot_output_package_rehearsal_case_count": (
                        execution_plan.get(
                            "guarded_pilot_output_package_rehearsal_case_count"
                        )
                    ),
                    "guarded_pilot_output_package_rehearsal_required_file_count": (
                        execution_plan.get(
                            "guarded_pilot_output_package_rehearsal_required_file_count"
                        )
                    ),
                    "guarded_pilot_output_package_rehearsal_sampled_schedule_only": (
                        execution_plan.get(
                            "guarded_pilot_output_package_rehearsal_sampled_schedule_only"
                        )
                    ),
                    "guarded_pilot_full_schedule_output_package_rehearsal_ready": (
                        execution_plan.get(
                            "guarded_pilot_full_schedule_output_package_rehearsal_ready"
                        )
                    ),
                    "guarded_pilot_full_schedule_output_package_rehearsal_status": (
                        execution_plan.get(
                            "guarded_pilot_full_schedule_output_package_rehearsal_status"
                        )
                    ),
                    "guarded_pilot_full_schedule_output_package_rehearsal_case_count": (
                        execution_plan.get(
                            "guarded_pilot_full_schedule_output_package_rehearsal_case_count"
                        )
                    ),
                    "guarded_pilot_full_schedule_output_package_rehearsal_required_file_count": (
                        execution_plan.get(
                            "guarded_pilot_full_schedule_output_package_rehearsal_required_file_count"
                        )
                    ),
                    "guarded_pilot_full_schedule_output_package_rehearsal_total_seed_schedule_rows": (
                        execution_plan.get(
                            "guarded_pilot_full_schedule_output_package_rehearsal_total_seed_schedule_rows"
                        )
                    ),
                    "guarded_pilot_full_schedule_output_package_rehearsal_full_schedule_bookkeeping": (
                        execution_plan.get(
                            "guarded_pilot_full_schedule_output_package_rehearsal_full_schedule_bookkeeping"
                        )
                    ),
                    "guarded_pilot_full_schedule_output_package_rehearsal_physics_values_are_schema_rehearsal": (
                        execution_plan.get(
                            "guarded_pilot_full_schedule_output_package_rehearsal_physics_values_are_schema_rehearsal"
                        )
                    ),
                    "final_paper_execute_guard_ready": execution_plan.get(
                        "final_paper_execute_guard_ready"
                    ),
                    "final_paper_execute_guard_status": execution_plan.get(
                        "final_paper_execute_guard_status"
                    ),
                    "final_paper_execute_guard_exit_code": execution_plan.get(
                        "final_paper_execute_guard_exit_code"
                    ),
                    "final_paper_execute_guard_resource_admission_status": (
                        execution_plan.get(
                            "final_paper_execute_guard_resource_admission_status"
                        )
                    ),
                    "final_paper_execute_guard_resource_admission_allowed": (
                        execution_plan.get(
                            "final_paper_execute_guard_resource_admission_allowed"
                        )
                    ),
                    "final_paper_execute_guard_approval_token_present": (
                        execution_plan.get(
                            "final_paper_execute_guard_approval_token_present"
                        )
                    ),
                    "final_paper_execute_guard_launch_allowed_after_prelaunch_clearance": (
                        execution_plan.get(
                            "final_paper_execute_guard_launch_allowed_after_prelaunch_clearance"
                        )
                    ),
                    "final_paper_execute_guard_prelaunch_blockers_block_launch": (
                        execution_plan.get(
                            "final_paper_execute_guard_prelaunch_blockers_block_launch"
                        )
                    ),
                    "final_paper_execute_guard_postrun_promotion_blockers_block_launch": (
                        execution_plan.get(
                            "final_paper_execute_guard_postrun_promotion_blockers_block_launch"
                        )
                    ),
                    "final_paper_execute_mode_available": execution_plan.get(
                        "final_paper_execute_mode_available"
                    ),
                    "resource_budget_readiness_status": execution_plan.get(
                        "resource_budget_readiness_status"
                    ),
                    "resource_budget_estimate_ready": execution_plan.get(
                        "resource_budget_estimate_ready"
                    ),
                    "resource_budget_explicitly_approved": execution_plan.get(
                        "resource_budget_explicitly_approved"
                    ),
                    "resource_budget_serial_conservative_peak_gib": execution_plan.get(
                        "resource_budget_serial_conservative_peak_gib"
                    ),
                },
                "RAM-safe non-executing final-run launch plan",
                (
                    "The final run path should be explicit for every paper-rate "
                    "case while staying launch-disabled until an executable "
                    "final solver command, provenance output, manifest "
                    "promotion, and resource budgeting are actually ready."
                ),
                args.final_run_execution_plan_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.final_run_execution_plan",
                "missing",
                "missing",
                "runs_gourbin_2024/final_run_execution_plan.json",
                "The RAM-safe final-run execution plan is missing.",
                args.final_run_execution_plan_json,
            )
        )

    if args.final_solver_convergence_plan_json.exists():
        convergence_plan = load_json(args.final_solver_convergence_plan_json)
        plan_variants = convergence_plan.get("variants", [])
        required_family_ids = set(convergence_plan.get("required_family_ids", []))
        expected_family_ids = {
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
        }
        convergence_plan_ready = (
            convergence_plan.get("status")
            == "final_solver_convergence_plan_ready_not_executed"
            and convergence_plan.get("scope")
            == "final_solver_convergence_plan_only_not_final_solver_runs_not_paper_promotion"
            and convergence_plan.get("plan_ready") is True
            and int(convergence_plan.get("validation_error_count", -1)) == 0
            and int(convergence_plan.get("case_count", 0) or 0) == 9
            and int(convergence_plan.get("family_count", 0) or 0)
            >= len(expected_family_ids)
            and int(convergence_plan.get("variant_count", 0) or 0) >= 34
            and int(convergence_plan.get("required_variant_count", 0) or 0) >= 32
            and int(convergence_plan.get("required_case_variant_run_count", 0) or 0)
            >= 288
            and required_family_ids == expected_family_ids
            and convergence_plan.get("final_run_execution_plan_ready") is True
            and int(convergence_plan.get("final_validated_run_count", -1)) == 0
            and convergence_plan.get("final_validated_baseline_available") is False
            and convergence_plan.get("final_solver_convergence_runs_exist") is False
            and convergence_plan.get("final_solver_convergence_proven") is False
            and convergence_plan.get("reduced_evidence_is_final_solver_convergence")
            is False
            and convergence_plan.get("reduced_evidence_reference_only") is True
            and convergence_plan.get(
                "all_variants_respect_current_10000_macro_particle_cap"
            )
            is True
            and convergence_plan.get("launch_allowed") is False
            and convergence_plan.get("resource_admission_allowed") is False
            and convergence_plan.get("would_start_warpx") is False
            and convergence_plan.get("would_allocate_simulation_arrays") is False
            and convergence_plan.get("would_write_final_solver_provenance") is False
            and convergence_plan.get("would_promote_manifest") is False
            and all(variant.get("execute_now") is False for variant in plan_variants)
            and all(
                variant.get("launch_allowed") is False for variant in plan_variants
            )
            and all(
                variant.get("requires_final_validated_baseline") is True
                for variant in plan_variants
            )
            and all(
                variant.get("requires_final_solver_provenance") is True
                for variant in plan_variants
            )
            and all(
                variant.get("would_start_warpx") is False
                for variant in plan_variants
            )
            and all(
                variant.get("would_allocate_simulation_arrays") is False
                for variant in plan_variants
            )
            and all(
                variant.get("would_write_final_solver_provenance") is False
                for variant in plan_variants
            )
            and all(
                variant.get("would_promote_manifest") is False
                for variant in plan_variants
            )
        )
        output.append(
            metric(
                "deliverable.final_solver_convergence_plan",
                bool_status(convergence_plan_ready),
                {
                    "status": convergence_plan.get("status"),
                    "scope": convergence_plan.get("scope"),
                    "case_count": convergence_plan.get("case_count"),
                    "family_count": convergence_plan.get("family_count"),
                    "variant_count": convergence_plan.get("variant_count"),
                    "required_variant_count": convergence_plan.get(
                        "required_variant_count"
                    ),
                    "required_case_variant_run_count": convergence_plan.get(
                        "required_case_variant_run_count"
                    ),
                    "validation_error_count": convergence_plan.get(
                        "validation_error_count"
                    ),
                    "final_run_execution_plan_ready": convergence_plan.get(
                        "final_run_execution_plan_ready"
                    ),
                    "final_validated_run_count": convergence_plan.get(
                        "final_validated_run_count"
                    ),
                    "final_solver_convergence_proven": convergence_plan.get(
                        "final_solver_convergence_proven"
                    ),
                    "reduced_convergence_evidence_status": convergence_plan.get(
                        "reduced_convergence_evidence_status"
                    ),
                    "reduced_evidence_is_final_solver_convergence": convergence_plan.get(
                        "reduced_evidence_is_final_solver_convergence"
                    ),
                    "all_variants_respect_current_10000_macro_particle_cap": convergence_plan.get(
                        "all_variants_respect_current_10000_macro_particle_cap"
                    ),
                    "current_execution_blocker_count": convergence_plan.get(
                        "current_execution_blocker_count"
                    ),
                    "launch_allowed": convergence_plan.get("launch_allowed"),
                },
                "RAM-safe final-solver convergence matrix remains planned, blocked, and non-promoting",
                (
                    "The final solver convergence plan should enumerate the "
                    "macro-weight, cap, merge, split, grid-coupling, timestep, "
                    "substep, grid, seed, boundary, and cutoff variants while "
                    "making clear that reduced convergence evidence is only a "
                    "reference and final convergence is not yet proven."
                ),
                args.final_solver_convergence_plan_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.final_solver_convergence_plan",
                "missing",
                "missing",
                "runs_gourbin_2024/final_solver_convergence_plan.json",
                "The non-executing final-solver convergence plan is missing.",
                args.final_solver_convergence_plan_json,
            )
        )

    if args.final_solver_execution_scaffold_json.exists():
        scaffold = load_json(args.final_solver_execution_scaffold_json)
        environment = scaffold.get("pywarpx_environment", {})
        cases = scaffold.get("cases", [])
        case_status_counts: dict[str, int] = {}
        direct_executable_count = 0
        dry_run_files = 0
        for case in cases:
            status = str(case.get("status", "missing"))
            case_status_counts[status] = case_status_counts.get(status, 0) + 1
            if case.get("dry_run_checks", {}).get("direct_warpx_input_executable"):
                direct_executable_count += 1
            if Path(str(case.get("dry_run_path", ""))).exists():
                dry_run_files += 1
        try:
            scaffold_case_count = int(scaffold.get("case_count"))
        except (TypeError, ValueError):
            scaffold_case_count = -1
        try:
            ready_case_count = int(scaffold.get("ready_case_count"))
        except (TypeError, ValueError):
            ready_case_count = -1
        try:
            validation_error_count = int(scaffold.get("validation_error_count"))
        except (TypeError, ValueError):
            validation_error_count = -1
        try:
            total_rows = int(scaffold.get("total_schedule_rows_streamed"))
        except (TypeError, ValueError):
            total_rows = -1
        try:
            max_buffered = int(scaffold.get("max_rows_buffered_at_once"))
        except (TypeError, ValueError):
            max_buffered = -1
        reference_hooks = scaffold.get(
            "final_runtime_hooks_reference_ready_not_executable", []
        )
        pilot_ready = scaffold.get("guarded_pilot_execution_ready") is True
        pilot_status = scaffold.get("guarded_pilot_execution_status")
        pilot_mode = scaffold.get("guarded_pilot_execution_mode")
        try:
            pilot_macro_particles = int(scaffold.get("guarded_pilot_macro_particles"))
        except (TypeError, ValueError):
            pilot_macro_particles = -1
        pilot_non_promoting = (
            scaffold.get("guarded_pilot_final_particle_grid_bound") is False
            and scaffold.get("guarded_pilot_final_run_validated") is False
            and scaffold.get("guarded_pilot_launch_allowed") is False
            and scaffold.get("final_paper_execute_mode_available") is False
        )
        adapter_contract_smoke_ready = (
            scaffold.get("final_bound_adapter_contract_smoke_ready") is True
            and scaffold.get("final_bound_adapter_contract_smoke_status")
            == "final_driver_adapter_contract_smoke_ready_not_final_bound"
            and int(
                scaffold.get(
                    "final_bound_adapter_contract_smoke_function_invoked_count",
                    0,
                )
                or 0
            )
            == 6
            and int(
                scaffold.get("final_bound_adapter_contract_smoke_ready_count", 0)
                or 0
            )
            == 6
            and int(
                scaffold.get(
                    "final_bound_adapter_contract_smoke_callable_now_count", -1
                )
            )
            == 0
            and int(
                scaffold.get(
                    "final_bound_adapter_contract_smoke_attempts_execution_count",
                    -1,
                )
            )
            == 0
            and int(
                scaffold.get(
                    "final_bound_adapter_contract_smoke_validation_error_count",
                    -1,
                )
            )
            == 0
            and scaffold.get(
                "final_bound_adapter_contract_smoke_final_particle_grid_bound"
            )
            is False
            and scaffold.get("final_bound_adapter_contract_smoke_launch_allowed")
            is False
        )
        pilot_output_package_ready = (
            scaffold.get("guarded_pilot_output_package_rehearsal_ready") is True
            and scaffold.get("guarded_pilot_output_package_rehearsal_status")
            == "final_driver_output_package_rehearsal_ready_not_final_runs"
            and int(
                scaffold.get(
                    "guarded_pilot_output_package_rehearsal_case_count", 0
                )
                or 0
            )
            == 9
            and int(
                scaffold.get(
                    "guarded_pilot_output_package_rehearsal_required_file_count",
                    0,
                )
                or 0
            )
            == 63
            and scaffold.get(
                "guarded_pilot_output_package_rehearsal_sampled_schedule_only"
            )
            is True
        )
        full_schedule_output_package_ready = (
            scaffold.get(
                "guarded_pilot_full_schedule_output_package_rehearsal_ready"
            )
            is True
            and scaffold.get(
                "guarded_pilot_full_schedule_output_package_rehearsal_status"
            )
            == "final_driver_full_schedule_output_package_rehearsal_ready_not_final_runs"
            and int(
                scaffold.get(
                    "guarded_pilot_full_schedule_output_package_rehearsal_case_count",
                    0,
                )
                or 0
            )
            == 9
            and int(
                scaffold.get(
                    "guarded_pilot_full_schedule_output_package_rehearsal_required_file_count",
                    0,
                )
                or 0
            )
            == 63
            and int(
                scaffold.get(
                    "guarded_pilot_full_schedule_output_package_rehearsal_total_seed_schedule_rows",
                    0,
                )
                or 0
            )
            == 90_000
            and scaffold.get(
                "guarded_pilot_full_schedule_output_package_rehearsal_full_schedule_bookkeeping"
            )
            is True
            and scaffold.get(
                "guarded_pilot_full_schedule_output_package_rehearsal_physics_values_are_schema_rehearsal"
            )
            is True
        )
        final_paper_prelaunch_blockers = set(
            scaffold.get("final_paper_execute_guard_prelaunch_blockers", [])
        )
        final_paper_postrun_blockers = set(
            scaffold.get("final_paper_execute_guard_postrun_promotion_blockers", [])
        )
        final_paper_runtime_binding_evidence_blockers = set(
            scaffold.get(
                "final_paper_execute_guard_runtime_binding_evidence_blockers", []
            )
        )
        required_final_paper_prelaunch_blockers = {
            "final_paper_run_guard_refuses_until_prerequisites_ready",
            "requires_explicit_resource_budget_before_large_run",
        }
        required_final_paper_runtime_binding_evidence_blockers = {
            "final_charge_current_deposition_arrays_not_bound",
            "final_paper_grid_field_read_write_not_bound",
            "final_particle_array_injection_not_bound",
            "final_particle_grid_not_bound",
            "final_particle_push_state_readback_not_bound",
            "openpmd_final_diagnostic_writer_not_bound",
        }
        required_final_paper_postrun_blockers = {
            "final_solver_provenance_missing_until_real_run_finishes",
            "manifest_still_points_to_candidate_outputs",
        }
        final_paper_guard_ready = (
            scaffold.get("final_paper_execute_guard_ready") is True
            and scaffold.get("final_paper_execute_guard_status")
            == "final_driver_final_paper_run_refused_prerequisites_missing"
            and int(scaffold.get("final_paper_execute_guard_exit_code", -1) or -1)
            == 2
            and scaffold.get("final_paper_execute_guard_launch_allowed") is False
            and scaffold.get("final_paper_execute_guard_refusal_expected") is True
            and scaffold.get("final_paper_execute_guard_resource_admission_status")
            == "final_resource_admission_guard_ready_refused_no_token_not_final_runs"
            and scaffold.get("final_paper_execute_guard_resource_admission_allowed")
            is False
            and scaffold.get("final_paper_execute_guard_approval_token_present")
            is False
            and scaffold.get(
                "final_paper_execute_guard_launch_allowed_after_prelaunch_clearance"
            )
            is False
            and scaffold.get(
                "final_paper_execute_guard_prelaunch_blockers_block_launch"
            )
            is True
            and scaffold.get(
                "final_paper_execute_guard_postrun_promotion_blockers_block_launch"
            )
            is False
            and final_paper_prelaunch_blockers
            == required_final_paper_prelaunch_blockers
            and final_paper_postrun_blockers
            == required_final_paper_postrun_blockers
            and final_paper_runtime_binding_evidence_blockers
            == required_final_paper_runtime_binding_evidence_blockers
        )
        scaffold_ready = (
            scaffold.get("status")
            == "dry_run_scaffold_ready_not_executable_final_runs"
            and scaffold.get("scope")
            == "dry_run_only_not_executable_final_solver_not_paper_promotion"
            and scaffold_case_count == 9
            and ready_case_count == 9
            and validation_error_count == 0
            and total_rows == 90_000
            and max_buffered <= 1
            and scaffold.get("single_real_electron_records_used") is False
            and scaffold.get("source_rows_are_macro_particles") is True
            and environment.get("pywarpx_importable") is True
            and environment.get("openpmd_api_importable") is True
            and environment.get("required_callbacks_present") is True
            and case_status_counts.get(
                "dry_run_ready_not_executable_final_run", 0
            )
            == 9
            and dry_run_files == 9
            and len(reference_hooks) == 7
            and adapter_contract_smoke_ready
            and pilot_ready
            and pilot_status == "final_driver_ram_light_binding_pilot_ready_not_final_runs"
            and pilot_mode == "ram_light_combined_particle_grid_binding_pilot"
            and 0 < pilot_macro_particles <= 100
            and pilot_non_promoting
            and pilot_output_package_ready
            and full_schedule_output_package_ready
            and final_paper_guard_ready
        )
        output.append(
            metric(
                "deliverable.pywarpx_final_driver_dry_run_scaffold",
                bool_status(scaffold_ready),
                {
                    "status": scaffold.get("status"),
                    "scope": scaffold.get("scope"),
                    "case_count": scaffold_case_count,
                    "ready_case_count": ready_case_count,
                    "validation_error_count": validation_error_count,
                    "total_schedule_rows_streamed": total_rows,
                    "max_rows_buffered_at_once": max_buffered,
                    "pywarpx_importable": environment.get("pywarpx_importable"),
                    "openpmd_api_importable": environment.get(
                        "openpmd_api_importable"
                    ),
                    "required_callbacks_present": environment.get(
                        "required_callbacks_present"
                    ),
                    "warpx_executables": environment.get("warpx_executables"),
                    "case_status_counts": case_status_counts,
                    "dry_run_files": dry_run_files,
                    "direct_warpx_input_executable_cases": direct_executable_count,
                    "reference_ready_not_executable_hooks": len(reference_hooks),
                    "final_bound_adapter_contract_smoke_ready": scaffold.get(
                        "final_bound_adapter_contract_smoke_ready"
                    ),
                    "final_bound_adapter_contract_smoke_status": scaffold.get(
                        "final_bound_adapter_contract_smoke_status"
                    ),
                    "final_bound_adapter_contract_smoke_function_invoked_count": scaffold.get(
                        "final_bound_adapter_contract_smoke_function_invoked_count"
                    ),
                    "final_bound_adapter_contract_smoke_ready_count": scaffold.get(
                        "final_bound_adapter_contract_smoke_ready_count"
                    ),
                    "final_bound_adapter_contract_smoke_callable_now_count": scaffold.get(
                        "final_bound_adapter_contract_smoke_callable_now_count"
                    ),
                    "final_bound_adapter_contract_smoke_attempts_execution_count": scaffold.get(
                        "final_bound_adapter_contract_smoke_attempts_execution_count"
                    ),
                    "guarded_pilot_execution_ready": pilot_ready,
                    "guarded_pilot_execution_status": pilot_status,
                    "guarded_pilot_execution_mode": pilot_mode,
                    "guarded_pilot_macro_particles": pilot_macro_particles,
                    "guarded_pilot_output_package_rehearsal_ready": scaffold.get(
                        "guarded_pilot_output_package_rehearsal_ready"
                    ),
                    "guarded_pilot_output_package_rehearsal_status": scaffold.get(
                        "guarded_pilot_output_package_rehearsal_status"
                    ),
                    "guarded_pilot_output_package_rehearsal_case_count": (
                        scaffold.get(
                            "guarded_pilot_output_package_rehearsal_case_count"
                        )
                    ),
                    "guarded_pilot_output_package_rehearsal_required_file_count": (
                        scaffold.get(
                            "guarded_pilot_output_package_rehearsal_required_file_count"
                        )
                    ),
                    "guarded_pilot_output_package_rehearsal_sampled_schedule_only": (
                        scaffold.get(
                            "guarded_pilot_output_package_rehearsal_sampled_schedule_only"
                        )
                    ),
                    "guarded_pilot_full_schedule_output_package_rehearsal_ready": scaffold.get(
                        "guarded_pilot_full_schedule_output_package_rehearsal_ready"
                    ),
                    "guarded_pilot_full_schedule_output_package_rehearsal_status": scaffold.get(
                        "guarded_pilot_full_schedule_output_package_rehearsal_status"
                    ),
                    "guarded_pilot_full_schedule_output_package_rehearsal_case_count": (
                        scaffold.get(
                            "guarded_pilot_full_schedule_output_package_rehearsal_case_count"
                        )
                    ),
                    "guarded_pilot_full_schedule_output_package_rehearsal_required_file_count": (
                        scaffold.get(
                            "guarded_pilot_full_schedule_output_package_rehearsal_required_file_count"
                        )
                    ),
                    "guarded_pilot_full_schedule_output_package_rehearsal_total_seed_schedule_rows": (
                        scaffold.get(
                            "guarded_pilot_full_schedule_output_package_rehearsal_total_seed_schedule_rows"
                        )
                    ),
                    "guarded_pilot_full_schedule_output_package_rehearsal_full_schedule_bookkeeping": (
                        scaffold.get(
                            "guarded_pilot_full_schedule_output_package_rehearsal_full_schedule_bookkeeping"
                        )
                    ),
                    "guarded_pilot_full_schedule_output_package_rehearsal_physics_values_are_schema_rehearsal": (
                        scaffold.get(
                            "guarded_pilot_full_schedule_output_package_rehearsal_physics_values_are_schema_rehearsal"
                        )
                    ),
                    "guarded_pilot_final_particle_grid_bound": scaffold.get(
                        "guarded_pilot_final_particle_grid_bound"
                    ),
                    "guarded_pilot_final_run_validated": scaffold.get(
                        "guarded_pilot_final_run_validated"
                    ),
                    "guarded_pilot_launch_allowed": scaffold.get(
                        "guarded_pilot_launch_allowed"
                    ),
                    "final_paper_execute_mode_available": scaffold.get(
                        "final_paper_execute_mode_available"
                    ),
                    "final_paper_execute_guard_ready": scaffold.get(
                        "final_paper_execute_guard_ready"
                    ),
                    "final_paper_execute_guard_status": scaffold.get(
                        "final_paper_execute_guard_status"
                    ),
                    "final_paper_execute_guard_exit_code": scaffold.get(
                        "final_paper_execute_guard_exit_code"
                    ),
                    "final_paper_execute_guard_resource_admission_status": scaffold.get(
                        "final_paper_execute_guard_resource_admission_status"
                    ),
                    "final_paper_execute_guard_resource_admission_allowed": scaffold.get(
                        "final_paper_execute_guard_resource_admission_allowed"
                    ),
                    "final_paper_execute_guard_approval_token_present": scaffold.get(
                        "final_paper_execute_guard_approval_token_present"
                    ),
                    "final_paper_execute_guard_launch_allowed_after_prelaunch_clearance": scaffold.get(
                        "final_paper_execute_guard_launch_allowed_after_prelaunch_clearance"
                    ),
                    "final_paper_execute_guard_prelaunch_blockers_block_launch": scaffold.get(
                        "final_paper_execute_guard_prelaunch_blockers_block_launch"
                    ),
                    "final_paper_execute_guard_postrun_promotion_blockers_block_launch": scaffold.get(
                        "final_paper_execute_guard_postrun_promotion_blockers_block_launch"
                    ),
                    "final_paper_execute_guard_prelaunch_blockers": sorted(
                        final_paper_prelaunch_blockers
                    ),
                    "final_paper_execute_guard_postrun_promotion_blockers": sorted(
                        final_paper_postrun_blockers
                    ),
                },
                "dry-run PyWarpX final-driver scaffold plus guarded RAM-light execute pilot",
                (
                    "The final execution path should prove that fixed weighted "
                    "seed schedules can be streamed into a PyWarpX driver "
                    "interface and that the driver can execute a bounded native "
                    "particle/grid/openPMD pilot without single-real-electron "
                    "expansion, while final_paper_run requests fail closed "
                    "until final particle/grid binding exists."
                ),
                args.final_solver_execution_scaffold_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.pywarpx_final_driver_dry_run_scaffold",
                "missing",
                "missing",
                "cases/gourbin_2024/final_solver_execution_scaffold/execution_scaffold_summary.json",
                "The PyWarpX final-driver dry-run scaffold is missing.",
                args.final_solver_execution_scaffold_json,
            )
        )

    if args.final_solver_callback_smoke_json.exists():
        smoke = load_json(args.final_solver_callback_smoke_json)
        environment = smoke.get("pywarpx_environment", {})
        cases = smoke.get("cases", [])
        case_status_counts: dict[str, int] = {}
        registration_ok_count = 0
        hook_order_ok_count = 0
        smoke_files = 0
        for case in cases:
            status = str(case.get("status", "missing"))
            case_status_counts[status] = case_status_counts.get(status, 0) + 1
            if case.get("registration_ok") is True:
                registration_ok_count += 1
            if case.get("hook_order_ok") is True:
                hook_order_ok_count += 1
            if Path(str(case.get("callback_smoke_path", ""))).exists():
                smoke_files += 1
        try:
            smoke_case_count = int(smoke.get("case_count"))
        except (TypeError, ValueError):
            smoke_case_count = -1
        try:
            ready_case_count = int(smoke.get("ready_case_count"))
        except (TypeError, ValueError):
            ready_case_count = -1
        try:
            validation_error_count = int(smoke.get("validation_error_count"))
        except (TypeError, ValueError):
            validation_error_count = -1
        try:
            total_rows = int(smoke.get("total_schedule_rows_streamed"))
        except (TypeError, ValueError):
            total_rows = -1
        try:
            total_hooks = int(smoke.get("total_hook_invocation_count"))
        except (TypeError, ValueError):
            total_hooks = -1
        try:
            max_buffered = int(smoke.get("max_rows_buffered_at_once"))
        except (TypeError, ValueError):
            max_buffered = -1
        smoke_ready = (
            smoke.get("status") == "callback_smoke_ready_not_executable_final_runs"
            and smoke.get("scope")
            == "callback_smoke_only_not_executable_final_solver_not_paper_promotion"
            and smoke_case_count == 9
            and ready_case_count == 9
            and validation_error_count == 0
            and total_rows == 90_000
            and total_hooks > 0
            and max_buffered <= 1
            and smoke.get("single_real_electron_records_used") is False
            and smoke.get("particle_arrays_allocated") is False
            and environment.get("pywarpx_importable") is True
            and environment.get("callback_module_importable") is True
            and case_status_counts.get(
                "callback_smoke_ready_not_executable_final_run", 0
            )
            == 9
            and registration_ok_count == 9
            and hook_order_ok_count == 9
            and smoke_files == 9
        )
        output.append(
            metric(
                "deliverable.pywarpx_final_hook_callback_smoke",
                bool_status(smoke_ready),
                {
                    "status": smoke.get("status"),
                    "scope": smoke.get("scope"),
                    "case_count": smoke_case_count,
                    "ready_case_count": ready_case_count,
                    "validation_error_count": validation_error_count,
                    "total_schedule_rows_streamed": total_rows,
                    "total_hook_invocation_count": total_hooks,
                    "max_rows_buffered_at_once": max_buffered,
                    "particle_arrays_allocated": smoke.get(
                        "particle_arrays_allocated"
                    ),
                    "case_status_counts": case_status_counts,
                    "registration_ok_count": registration_ok_count,
                    "hook_order_ok_count": hook_order_ok_count,
                    "smoke_files": smoke_files,
                    "callback_points": smoke.get("callback_points"),
                },
                "scalar PyWarpX callback smoke for all final hook skeletons",
                (
                    "The final Python-side solver path should have concrete "
                    "hook skeletons for schedule injection, electron/photon "
                    "processes, low-energy density, field update, and weighted "
                    "diagnostics, exercised without particle-array expansion."
                ),
                args.final_solver_callback_smoke_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.pywarpx_final_hook_callback_smoke",
                "missing",
                "missing",
                "cases/gourbin_2024/final_solver_callback_smoke/callback_smoke_summary.json",
                "The PyWarpX final-hook callback smoke is missing.",
                args.final_solver_callback_smoke_json,
            )
        )

    if args.final_solver_native_bridge_smoke_json.exists():
        native_smoke = load_json(args.final_solver_native_bridge_smoke_json)
        cases = native_smoke.get("cases", [])
        registration = native_smoke.get("registration", {})
        case_status_counts: dict[str, int] = {}
        hook_order_ok_count = 0
        smoke_files = 0
        for case in cases:
            status = str(case.get("status", "missing"))
            case_status_counts[status] = case_status_counts.get(status, 0) + 1
            if case.get("hook_order_ok") is True:
                hook_order_ok_count += 1
            if Path(str(case.get("native_bridge_smoke_path", ""))).exists():
                smoke_files += 1
        try:
            smoke_case_count = int(native_smoke.get("case_count"))
        except (TypeError, ValueError):
            smoke_case_count = -1
        try:
            ready_case_count = int(native_smoke.get("ready_case_count"))
        except (TypeError, ValueError):
            ready_case_count = -1
        try:
            validation_error_count = int(native_smoke.get("validation_error_count"))
        except (TypeError, ValueError):
            validation_error_count = -1
        try:
            native_callback_points = int(
                native_smoke.get("native_callback_point_call_count")
            )
        except (TypeError, ValueError):
            native_callback_points = -1
        try:
            total_rows = int(native_smoke.get("total_schedule_rows_streamed"))
        except (TypeError, ValueError):
            total_rows = -1
        try:
            total_hooks = int(native_smoke.get("total_hook_invocation_count"))
        except (TypeError, ValueError):
            total_hooks = -1
        try:
            max_buffered = int(native_smoke.get("max_rows_buffered_at_once"))
        except (TypeError, ValueError):
            max_buffered = -1
        registration_modes = sorted(
            {
                str(item.get("registration_mode", "missing"))
                for item in registration.values()
            }
        )
        native_ready = (
            native_smoke.get("status")
            == "native_bridge_smoke_ready_not_executable_final_runs"
            and native_smoke.get("scope")
            == "native_bridge_smoke_only_not_executable_final_solver_not_paper_promotion"
            and smoke_case_count == 9
            and ready_case_count == 9
            and validation_error_count == 0
            and native_smoke.get("native_warpx_initialized") is True
            and native_smoke.get("native_callback_registration_ok") is True
            and native_callback_points > 0
            and total_rows == 90_000
            and total_hooks > 0
            and max_buffered <= 1
            and native_smoke.get("single_real_electron_records_used") is False
            and native_smoke.get("particle_arrays_allocated") is False
            and len(registration) >= 7
            and all(item.get("installed") is True for item in registration.values())
            and case_status_counts.get(
                "native_bridge_smoke_ready_not_executable_final_run", 0
            )
            == 9
            and hook_order_ok_count == 9
            and smoke_files == 9
        )
        output.append(
            metric(
                "deliverable.pywarpx_native_bridge_callback_smoke",
                bool_status(native_ready),
                {
                    "status": native_smoke.get("status"),
                    "scope": native_smoke.get("scope"),
                    "case_count": smoke_case_count,
                    "ready_case_count": ready_case_count,
                    "validation_error_count": validation_error_count,
                    "native_warpx_initialized": native_smoke.get(
                        "native_warpx_initialized"
                    ),
                    "native_callback_registration_ok": native_smoke.get(
                        "native_callback_registration_ok"
                    ),
                    "native_callback_point_call_count": native_callback_points,
                    "total_schedule_rows_streamed": total_rows,
                    "total_hook_invocation_count": total_hooks,
                    "max_rows_buffered_at_once": max_buffered,
                    "particle_arrays_allocated": native_smoke.get(
                        "particle_arrays_allocated"
                    ),
                    "case_status_counts": case_status_counts,
                    "hook_order_ok_count": hook_order_ok_count,
                    "smoke_files": smoke_files,
                    "registration_modes": registration_modes,
                    "tiny_native_domain": native_smoke.get("tiny_native_domain"),
                },
                "native PyWarpX callback bridge smoke for final hook skeletons",
                (
                    "The final Python-side solver path should install the "
                    "planned hook skeletons through native libwarpx callback "
                    "points in a tiny RAM-light domain before full particle "
                    "and field coupling is promoted."
                ),
                args.final_solver_native_bridge_smoke_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.pywarpx_native_bridge_callback_smoke",
                "missing",
                "missing",
                "cases/gourbin_2024/final_solver_native_bridge_smoke/native_bridge_smoke_summary.json",
                "The PyWarpX native callback bridge smoke is missing.",
                args.final_solver_native_bridge_smoke_json,
            )
        )

    if args.final_solver_native_paper_geometry_preflight_json.exists():
        preflight = load_json(args.final_solver_native_paper_geometry_preflight_json)
        cases = preflight.get("cases", [])
        registration = preflight.get("registration", {})
        template_check = preflight.get("template_geometry_check", {})
        geometry = preflight.get("paper_geometry", {})
        cell_counts = preflight.get("preflight_domain_cell_counts", {})
        case_status_counts: dict[str, int] = {}
        hook_order_ok_count = 0
        seed_cap_ok_count = 0
        case_files = 0
        for case in cases:
            status = str(case.get("status", "missing"))
            case_status_counts[status] = case_status_counts.get(status, 0) + 1
            if case.get("hook_order_ok") is True:
                hook_order_ok_count += 1
            if case.get("seed_schedule_cap_ok") is True:
                seed_cap_ok_count += 1
            if Path(str(case.get("native_paper_geometry_preflight_path", ""))).exists():
                case_files += 1
        try:
            case_count = int(preflight.get("case_count"))
        except (TypeError, ValueError):
            case_count = -1
        try:
            ready_case_count = int(preflight.get("ready_case_count"))
        except (TypeError, ValueError):
            ready_case_count = -1
        try:
            validation_error_count = int(preflight.get("validation_error_count"))
        except (TypeError, ValueError):
            validation_error_count = -1
        try:
            total_rows = int(preflight.get("total_schedule_rows_streamed"))
        except (TypeError, ValueError):
            total_rows = -1
        try:
            max_buffered = int(preflight.get("max_rows_buffered_at_once"))
        except (TypeError, ValueError):
            max_buffered = -1
        try:
            total_cells = int(cell_counts.get("total_rz_cells"))
        except (TypeError, ValueError):
            total_cells = -1
        try:
            acceleration_cells = int(cell_counts.get("acceleration_region_rz_cells"))
            zero_field_cells = int(cell_counts.get("zero_initial_field_rz_cells"))
        except (TypeError, ValueError):
            acceleration_cells = -1
            zero_field_cells = -1
        preflight_ready = (
            preflight.get("status")
            == "native_paper_geometry_preflight_ready_not_final_runs"
            and preflight.get("scope")
            == "native_paper_geometry_preflight_only_not_executable_final_solver_not_paper_promotion"
            and case_count == 9
            and ready_case_count == 9
            and validation_error_count == 0
            and preflight.get("native_warpx_initialized") is True
            and preflight.get("native_callback_registration_ok") is True
            and template_check.get("paper_geometry_matches_templates") is True
            and geometry.get("geometry") == "RZ"
            and float(geometry.get("domain_radius_m", 0.0) or 0.0) == 1200.0
            and float(geometry.get("domain_height_m", 0.0) or 0.0) == 3000.0
            and float(geometry.get("acceleration_z_max_m", 0.0) or 0.0) == 400.0
            and float(geometry.get("electric_field_v_per_m", 0.0) or 0.0)
            == 400_000.0
            and total_cells > 0
            and total_cells <= 2_000
            and acceleration_cells > 0
            and zero_field_cells > 0
            and total_rows == 90_000
            and max_buffered <= 1
            and preflight.get("single_real_electron_records_used") is False
            and preflight.get("particle_arrays_allocated") is False
            and preflight.get("final_run_validated") is False
            and all(item.get("installed") is True for item in registration.values())
            and case_status_counts.get(
                "native_paper_geometry_preflight_ready_not_final_run", 0
            )
            == 9
            and hook_order_ok_count == 9
            and seed_cap_ok_count == 9
            and case_files == 9
        )
        output.append(
            metric(
                "deliverable.pywarpx_native_paper_geometry_preflight",
                bool_status(preflight_ready),
                {
                    "status": preflight.get("status"),
                    "scope": preflight.get("scope"),
                    "case_count": case_count,
                    "ready_case_count": ready_case_count,
                    "validation_error_count": validation_error_count,
                    "paper_geometry": geometry,
                    "cell_counts": cell_counts,
                    "estimated_field_and_scratch_bytes": preflight.get(
                        "estimated_field_and_scratch_bytes"
                    ),
                    "template_geometry_matches_templates": template_check.get(
                        "paper_geometry_matches_templates"
                    ),
                    "native_warpx_initialized": preflight.get(
                        "native_warpx_initialized"
                    ),
                    "native_callback_registration_ok": preflight.get(
                        "native_callback_registration_ok"
                    ),
                    "total_schedule_rows_streamed": total_rows,
                    "max_rows_buffered_at_once": max_buffered,
                    "particle_arrays_allocated": preflight.get(
                        "particle_arrays_allocated"
                    ),
                    "case_status_counts": case_status_counts,
                    "hook_order_ok_count": hook_order_ok_count,
                    "seed_cap_ok_count": seed_cap_ok_count,
                    "case_files": case_files,
                },
                "native PyWarpX preflight on Gourbin paper RZ extents",
                (
                    "The final native path should initialize the 1200 m by "
                    "3000 m RZ paper extents with the finite 400 m acceleration "
                    "region before attempting full particle/field coupling."
                ),
                args.final_solver_native_paper_geometry_preflight_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.pywarpx_native_paper_geometry_preflight",
                "missing",
                "missing",
                "cases/gourbin_2024/final_solver_native_paper_geometry_preflight/native_paper_geometry_preflight_summary.json",
                "The PyWarpX native paper-geometry preflight is missing.",
                args.final_solver_native_paper_geometry_preflight_json,
            )
        )

    if args.final_solver_native_paper_geometry_grid_coupling_json.exists():
        grid_paper = load_json(args.final_solver_native_paper_geometry_grid_coupling_json)
        cases = grid_paper.get("cases", [])
        registration = grid_paper.get("registration", {})
        template_check = grid_paper.get("template_geometry_check", {})
        geometry = grid_paper.get("paper_geometry", {})
        cell_counts = grid_paper.get("preflight_domain_cell_counts", {})
        relaxation_check = grid_paper.get("masked_uniform_maxwell_relaxation_check", {})
        case_status_counts: dict[str, int] = {}
        hook_order_ok_count = 0
        seed_cap_ok_count = 0
        deposition_ok_count = 0
        zero_field_ok_count = 0
        case_files = 0
        npz_files = 0
        density_positive_count = 0
        for case in cases:
            status = str(case.get("status", "missing"))
            case_status_counts[status] = case_status_counts.get(status, 0) + 1
            final_grid = case.get("final_grid_summary", {})
            if case.get("hook_order_ok") is True:
                hook_order_ok_count += 1
            if case.get("seed_schedule_cap_ok") is True:
                seed_cap_ok_count += 1
            if case.get("source_deposition_weight_conserved") is True:
                deposition_ok_count += 1
            if case.get("zero_field_preserved") is True:
                zero_field_ok_count += 1
            if float(final_grid.get("max_low_energy_electron_density_m3", 0.0) or 0.0) > 0.0:
                density_positive_count += 1
            if Path(str(case.get("native_paper_geometry_grid_coupling_smoke_path", ""))).exists():
                case_files += 1
            if Path(str(case.get("grid_fields_npz_path", ""))).exists():
                npz_files += 1
        try:
            case_count = int(grid_paper.get("case_count"))
        except (TypeError, ValueError):
            case_count = -1
        try:
            ready_case_count = int(grid_paper.get("ready_case_count"))
        except (TypeError, ValueError):
            ready_case_count = -1
        try:
            validation_error_count = int(grid_paper.get("validation_error_count"))
        except (TypeError, ValueError):
            validation_error_count = -1
        try:
            total_rows = int(grid_paper.get("total_schedule_rows_streamed"))
        except (TypeError, ValueError):
            total_rows = -1
        try:
            max_buffered = int(grid_paper.get("max_rows_buffered_at_once"))
        except (TypeError, ValueError):
            max_buffered = -1
        try:
            total_cells = int(cell_counts.get("total_rz_cells"))
            acceleration_cells = int(cell_counts.get("acceleration_region_rz_cells"))
            zero_field_cells = int(cell_counts.get("zero_initial_field_rz_cells"))
        except (TypeError, ValueError):
            total_cells = -1
            acceleration_cells = -1
            zero_field_cells = -1
        grid_paper_ready = (
            grid_paper.get("status")
            == "native_paper_geometry_grid_coupling_smoke_ready_not_final_runs"
            and grid_paper.get("scope")
            == "native_paper_geometry_grid_coupling_smoke_only_not_executable_final_solver_not_paper_promotion"
            and case_count == 9
            and ready_case_count == 9
            and validation_error_count == 0
            and grid_paper.get("native_warpx_initialized") is True
            and grid_paper.get("native_callback_registration_ok") is True
            and template_check.get("paper_geometry_matches_templates") is True
            and geometry.get("geometry") == "RZ"
            and float(geometry.get("domain_radius_m", 0.0) or 0.0) == 1200.0
            and float(geometry.get("domain_height_m", 0.0) or 0.0) == 3000.0
            and float(geometry.get("acceleration_z_max_m", 0.0) or 0.0) == 400.0
            and total_cells > 0
            and total_cells <= 2_000
            and acceleration_cells > 0
            and zero_field_cells > 0
            and int(grid_paper.get("source_region_cell_count", 0) or 0) > 0
            and total_rows == 90_000
            and max_buffered <= 1
            and grid_paper.get("single_real_electron_records_used") is False
            and grid_paper.get("particle_arrays_allocated") is False
            and grid_paper.get("grid_field_arrays_allocated") is True
            and grid_paper.get("final_run_validated") is False
            and relaxation_check.get("passed") is True
            and all(item.get("installed") is True for item in registration.values())
            and case_status_counts.get(
                "native_paper_geometry_grid_coupling_smoke_ready_not_final_run", 0
            )
            == 9
            and hook_order_ok_count == 9
            and seed_cap_ok_count == 9
            and deposition_ok_count == 9
            and zero_field_ok_count == 9
            and density_positive_count == 9
            and case_files == 9
            and npz_files == 9
        )
        output.append(
            metric(
                "deliverable.pywarpx_native_paper_geometry_grid_coupling_smoke",
                bool_status(grid_paper_ready),
                {
                    "status": grid_paper.get("status"),
                    "scope": grid_paper.get("scope"),
                    "case_count": case_count,
                    "ready_case_count": ready_case_count,
                    "validation_error_count": validation_error_count,
                    "paper_geometry": geometry,
                    "cell_counts": cell_counts,
                    "source_region_cell_count": grid_paper.get(
                        "source_region_cell_count"
                    ),
                    "template_geometry_matches_templates": template_check.get(
                        "paper_geometry_matches_templates"
                    ),
                    "total_schedule_rows_streamed": total_rows,
                    "max_rows_buffered_at_once": max_buffered,
                    "grid_field_arrays_allocated": grid_paper.get(
                        "grid_field_arrays_allocated"
                    ),
                    "particle_arrays_allocated": grid_paper.get(
                        "particle_arrays_allocated"
                    ),
                    "masked_uniform_maxwell_relaxation_check": relaxation_check,
                    "case_status_counts": case_status_counts,
                    "hook_order_ok_count": hook_order_ok_count,
                    "seed_cap_ok_count": seed_cap_ok_count,
                    "deposition_ok_count": deposition_ok_count,
                    "zero_field_ok_count": zero_field_ok_count,
                    "density_positive_count": density_positive_count,
                    "case_files": case_files,
                    "npz_files": npz_files,
                },
                "native PyWarpX grid coupling on Gourbin paper RZ extents",
                (
                    "The final native path should update paper-domain-shaped "
                    "low-energy density, ion, conductivity, and finite-region "
                    "Ez arrays before attempting the full paper scan."
                ),
                args.final_solver_native_paper_geometry_grid_coupling_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.pywarpx_native_paper_geometry_grid_coupling_smoke",
                "missing",
                "missing",
                "cases/gourbin_2024/final_solver_native_paper_geometry_grid_coupling_smoke/native_paper_geometry_grid_coupling_summary.json",
                "The PyWarpX native paper-geometry grid-coupling smoke is missing.",
                args.final_solver_native_paper_geometry_grid_coupling_json,
            )
        )

    if args.final_solver_native_paper_geometry_grid_output_package_json.exists():
        grid_package = load_json(
            args.final_solver_native_paper_geometry_grid_output_package_json
        )
        cases = grid_package.get("cases", [])
        case_status_counts: dict[str, int] = {}
        package_dirs = 0
        required_file_sets = 0
        final_validated_false = 0
        schedule_complete_count = 0
        grid_projection_count = 0
        aggregate_false_count = 0
        zero_field_ok_count = 0
        source_ready_count = 0
        max_electron_mps = 0
        max_photon_mps = 0
        for case in cases:
            status = str(case.get("status", "missing"))
            case_status_counts[status] = case_status_counts.get(status, 0) + 1
            if Path(str(case.get("package_dir", ""))).exists():
                package_dirs += 1
            files = case.get("required_files", {})
            if case.get("required_files_present") is True and all(
                Path(str(path)).exists() for path in files.values()
            ):
                required_file_sets += 1
            if case.get("final_run_validated") is False:
                final_validated_false += 1
            if int(case.get("seed_schedule_remaining_macro_particles", -1)) == 0:
                schedule_complete_count += 1
            if case.get("paper_geometry_grid_projection") is True:
                grid_projection_count += 1
            if case.get("aggregate_projection_only") is False:
                aggregate_false_count += 1
            if (
                case.get("zero_field_preserved") is True
                and float(case.get("max_zero_region_abs_field_v_per_m", 1.0)) == 0.0
            ):
                zero_field_ok_count += 1
            if (
                case.get("source_case_status")
                == "native_paper_geometry_grid_coupling_smoke_ready_not_final_run"
            ):
                source_ready_count += 1
            try:
                max_electron_mps = max(
                    max_electron_mps, int(case.get("macro_electron_count") or 0)
                )
                max_photon_mps = max(
                    max_photon_mps, int(case.get("macro_photon_count") or 0)
                )
            except (TypeError, ValueError):
                pass
        try:
            package_case_count = int(grid_package.get("case_count"))
        except (TypeError, ValueError):
            package_case_count = -1
        try:
            ready_case_count = int(grid_package.get("ready_case_count"))
        except (TypeError, ValueError):
            ready_case_count = -1
        try:
            validation_error_count = int(
                grid_package.get("validation_error_count")
            )
        except (TypeError, ValueError):
            validation_error_count = -1
        try:
            required_files_per_case = int(
                grid_package.get("required_files_per_case")
            )
        except (TypeError, ValueError):
            required_files_per_case = -1
        grid_package_ready = (
            grid_package.get("status")
            == "native_paper_geometry_grid_output_package_smoke_ready_not_executable_final_runs"
            and grid_package.get("scope")
            == "native_paper_geometry_grid_output_package_smoke_only_not_executable_final_solver_not_paper_promotion"
            and package_case_count == 9
            and ready_case_count == 9
            and validation_error_count == 0
            and required_files_per_case == 7
            and grid_package.get("paper_geometry_grid_projection") is True
            and grid_package.get("aggregate_projection_only") is False
            and grid_package.get("final_run_validated") is False
            and case_status_counts.get(
                "native_paper_geometry_grid_output_package_smoke_ready_not_final_run",
                0,
            )
            == 9
            and package_dirs == 9
            and required_file_sets == 9
            and final_validated_false == 9
            and schedule_complete_count == 9
            and grid_projection_count == 9
            and aggregate_false_count == 9
            and zero_field_ok_count == 9
            and source_ready_count == 9
        )
        output.append(
            metric(
                "deliverable.native_paper_geometry_grid_output_package_smoke",
                bool_status(grid_package_ready),
                {
                    "status": grid_package.get("status"),
                    "scope": grid_package.get("scope"),
                    "case_count": package_case_count,
                    "ready_case_count": ready_case_count,
                    "validation_error_count": validation_error_count,
                    "required_files_per_case": required_files_per_case,
                    "paper_geometry_grid_projection": grid_package.get(
                        "paper_geometry_grid_projection"
                    ),
                    "aggregate_projection_only": grid_package.get(
                        "aggregate_projection_only"
                    ),
                    "case_status_counts": case_status_counts,
                    "package_dirs": package_dirs,
                    "required_file_sets": required_file_sets,
                    "schedule_complete_count": schedule_complete_count,
                    "grid_projection_count": grid_projection_count,
                    "aggregate_false_count": aggregate_false_count,
                    "zero_field_ok_count": zero_field_ok_count,
                    "source_ready_count": source_ready_count,
                    "final_validated_false": final_validated_false,
                    "max_macro_electron_count": max_electron_mps,
                    "max_macro_photon_count": max_photon_mps,
                },
                "native paper-geometry grid output package smoke",
                (
                    "The native paper-geometry grid-coupling path should emit "
                    "time series, paper-domain density profile, field profile, "
                    "summary, field-collapse metrics, macro-count CSV, and "
                    "low-energy density NPZ artifacts for all nine cases "
                    "without promoting them as final paper runs."
                ),
                args.final_solver_native_paper_geometry_grid_output_package_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.native_paper_geometry_grid_output_package_smoke",
                "missing",
                "missing",
                "cases/gourbin_2024/final_solver_native_paper_geometry_grid_output_package_smoke/native_paper_geometry_grid_output_package_smoke_summary.json",
                "The native paper-geometry grid output-package smoke is missing.",
                args.final_solver_native_paper_geometry_grid_output_package_json,
            )
        )

    if args.final_solver_native_paper_geometry_grid_output_certification_json.exists():
        grid_cert = load_json(
            args.final_solver_native_paper_geometry_grid_output_certification_json
        )
        certs = grid_cert.get("certifications", [])
        cert_files = 0
        full_ready = 0
        final_false = 0
        no_failed_required = 0
        grid_projection = 0
        aggregate_false = 0
        for cert in certs:
            run_dir = Path(str(cert.get("run_dir", "")))
            if (run_dir / "same_setup_certification.json").exists() and (
                run_dir / "same_setup_certification.md"
            ).exists():
                cert_files += 1
            if (
                cert.get("geometry_and_source_setup_ok") is True
                and cert.get("self_quenching_assessment_ready") is True
                and cert.get("full_electron_photon_assessment_ready") is True
            ):
                full_ready += 1
            if cert.get("final_run_validated") is False:
                final_false += 1
            if not cert.get("failed_required_checks"):
                no_failed_required += 1
            if cert.get("paper_geometry_grid_projection") is True:
                grid_projection += 1
            if cert.get("aggregate_projection_only") is False:
                aggregate_false += 1
        try:
            cert_case_count = int(grid_cert.get("case_count"))
        except (TypeError, ValueError):
            cert_case_count = -1
        try:
            validation_error_count = int(grid_cert.get("validation_error_count"))
        except (TypeError, ValueError):
            validation_error_count = -1
        grid_cert_ready = (
            grid_cert.get("status")
            == "native_paper_geometry_grid_output_package_certification_smoke_ready_not_final_runs"
            and grid_cert.get("scope")
            == "native_paper_geometry_grid_output_package_certification_smoke_only_not_final_promotion"
            and cert_case_count == 9
            and int(grid_cert.get("geometry_and_source_ready_count", 0) or 0) == 9
            and int(grid_cert.get("self_quenching_ready_count", 0) or 0) == 9
            and int(grid_cert.get("full_electron_photon_ready_count", 0) or 0) == 9
            and int(grid_cert.get("paper_geometry_grid_projection_count", 0) or 0) == 9
            and int(grid_cert.get("aggregate_projection_false_count", 0) or 0) == 9
            and int(grid_cert.get("final_run_validated_count", -1)) == 0
            and validation_error_count == 0
            and cert_files == 9
            and full_ready == 9
            and final_false == 9
            and no_failed_required == 9
            and grid_projection == 9
            and aggregate_false == 9
        )
        output.append(
            metric(
                "deliverable.native_paper_geometry_grid_output_package_certification_smoke",
                bool_status(grid_cert_ready),
                {
                    "status": grid_cert.get("status"),
                    "scope": grid_cert.get("scope"),
                    "case_count": cert_case_count,
                    "geometry_and_source_ready_count": grid_cert.get(
                        "geometry_and_source_ready_count"
                    ),
                    "self_quenching_ready_count": grid_cert.get(
                        "self_quenching_ready_count"
                    ),
                    "full_electron_photon_ready_count": grid_cert.get(
                        "full_electron_photon_ready_count"
                    ),
                    "paper_geometry_grid_projection_count": grid_cert.get(
                        "paper_geometry_grid_projection_count"
                    ),
                    "aggregate_projection_false_count": grid_cert.get(
                        "aggregate_projection_false_count"
                    ),
                    "final_run_validated_count": grid_cert.get(
                        "final_run_validated_count"
                    ),
                    "validation_error_count": validation_error_count,
                    "cert_files": cert_files,
                    "full_ready": full_ready,
                    "final_validated_false": final_false,
                    "no_failed_required": no_failed_required,
                    "grid_projection": grid_projection,
                    "aggregate_false": aggregate_false,
                },
                "native paper-geometry grid output-package certification smoke",
                (
                    "The native paper-geometry grid output packages should carry "
                    "per-case same-setup certificates proving geometry/source, "
                    "self-quenching, electron/photon readiness, and grid-projection "
                    "status while keeping final validation false."
                ),
                args.final_solver_native_paper_geometry_grid_output_certification_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.native_paper_geometry_grid_output_package_certification_smoke",
                "missing",
                "missing",
                "cases/gourbin_2024/final_solver_native_paper_geometry_grid_output_package_smoke/native_paper_geometry_grid_output_package_certification_summary.json",
                "The native paper-geometry grid output-package certification smoke is missing.",
                args.final_solver_native_paper_geometry_grid_output_certification_json,
            )
        )

    if args.final_solver_native_paper_geometry_grid_validator_rehearsal_json.exists():
        grid_rehearsal = load_json(
            args.final_solver_native_paper_geometry_grid_validator_rehearsal_json
        )
        cases = grid_rehearsal.get("cases", [])
        expected_reason = grid_rehearsal.get("expected_failure_reason")
        validation_error_count = sum(
            int(grid_rehearsal.get(key, 0) or 0)
            for key in [
                "missing_file_error_count",
                "schema_error_count",
                "certification_error_count",
                "seed_schedule_error_count",
                "seed_schedule_output_error_count",
            ]
        )
        case_status_counts: dict[str, int] = {}
        expected_failure_reason_count = 0
        only_manifest_failure_count = 0
        for case in cases:
            status = str(case.get("status", "missing"))
            case_status_counts[status] = case_status_counts.get(status, 0) + 1
            if case.get("failure_reasons") == [expected_reason]:
                expected_failure_reason_count += 1
            if case.get("only_manifest_status_failure") is True:
                only_manifest_failure_count += 1
        try:
            rehearsal_case_count = int(grid_rehearsal.get("case_count"))
        except (TypeError, ValueError):
            rehearsal_case_count = -1
        grid_rehearsal_ready = (
            grid_rehearsal.get("status")
            == "native_paper_geometry_grid_final_validator_rehearsal_ready_not_final_runs"
            and grid_rehearsal.get("scope")
            == "native_paper_geometry_grid_final_validator_rehearsal_only_not_final_promotion"
            and rehearsal_case_count == 9
            and int(
                grid_rehearsal.get("only_manifest_status_failure_count", 0) or 0
            )
            == 9
            and validation_error_count == 0
            and int(grid_rehearsal.get("final_run_validated_count", -1)) == 0
            and grid_rehearsal.get("paper_target_and_convergence_gates_mocked_ready")
            is True
            and case_status_counts.get("validator_rehearsal_ready_not_final_run", 0)
            == 9
            and expected_failure_reason_count == 9
            and only_manifest_failure_count == 9
        )
        output.append(
            metric(
                "deliverable.native_paper_geometry_grid_final_validator_rehearsal",
                bool_status(grid_rehearsal_ready),
                {
                    "status": grid_rehearsal.get("status"),
                    "scope": grid_rehearsal.get("scope"),
                    "case_count": rehearsal_case_count,
                    "only_manifest_status_failure_count": grid_rehearsal.get(
                        "only_manifest_status_failure_count"
                    ),
                    "missing_file_error_count": grid_rehearsal.get(
                        "missing_file_error_count"
                    ),
                    "schema_error_count": grid_rehearsal.get("schema_error_count"),
                    "certification_error_count": grid_rehearsal.get(
                        "certification_error_count"
                    ),
                    "seed_schedule_error_count": grid_rehearsal.get(
                        "seed_schedule_error_count"
                    ),
                    "seed_schedule_output_error_count": grid_rehearsal.get(
                        "seed_schedule_output_error_count"
                    ),
                    "final_run_validated_count": grid_rehearsal.get(
                        "final_run_validated_count"
                    ),
                    "paper_target_and_convergence_gates_mocked_ready": grid_rehearsal.get(
                        "paper_target_and_convergence_gates_mocked_ready"
                    ),
                    "case_status_counts": case_status_counts,
                    "expected_failure_reason": expected_reason,
                    "expected_failure_reason_count": expected_failure_reason_count,
                    "only_manifest_failure_count": only_manifest_failure_count,
                },
                "native paper-geometry grid final-validator rehearsal",
                (
                    "The real final-run validator should find no artifact, "
                    "schema, same-setup certificate, or seed-schedule errors "
                    "in the native paper-geometry grid output packages; each "
                    "package should fail only because it is deliberately not "
                    "marked passed."
                ),
                args.final_solver_native_paper_geometry_grid_validator_rehearsal_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.native_paper_geometry_grid_final_validator_rehearsal",
                "missing",
                "missing",
                "cases/gourbin_2024/final_solver_native_paper_geometry_grid_output_package_smoke/native_paper_geometry_grid_final_validator_rehearsal_summary.json",
                "The native paper-geometry grid final-validator rehearsal summary is missing.",
                args.final_solver_native_paper_geometry_grid_validator_rehearsal_json,
            )
        )

    if args.final_solver_native_grid_coupling_smoke_json.exists():
        grid_smoke = load_json(args.final_solver_native_grid_coupling_smoke_json)
        cases = grid_smoke.get("cases", [])
        registration = grid_smoke.get("registration", {})
        uniform_relaxation = grid_smoke.get("uniform_maxwell_relaxation_grid_check", {})
        case_status_counts: dict[str, int] = {}
        hook_order_ok_count = 0
        deposition_ok_count = 0
        nonnegative_count = 0
        monotonic_count = 0
        smoke_files = 0
        field_npz_files = 0
        max_density = 0.0
        min_field_fraction = 1.0
        for case in cases:
            status = str(case.get("status", "missing"))
            case_status_counts[status] = case_status_counts.get(status, 0) + 1
            if case.get("hook_order_ok") is True:
                hook_order_ok_count += 1
            if case.get("source_deposition_weight_conserved") is True:
                deposition_ok_count += 1
            if case.get("density_fields_nonnegative") is True:
                nonnegative_count += 1
            if case.get("field_update_monotonic") is True:
                monotonic_count += 1
            if Path(str(case.get("native_grid_coupling_smoke_path", ""))).exists():
                smoke_files += 1
            if Path(str(case.get("grid_fields_npz_path", ""))).exists():
                field_npz_files += 1
            final_grid = case.get("final_grid_summary", {})
            try:
                max_density = max(
                    max_density,
                    float(final_grid.get("max_low_energy_electron_density_m3") or 0.0),
                )
            except (TypeError, ValueError):
                pass
            try:
                min_field_fraction = min(
                    min_field_fraction,
                    float(final_grid.get("min_field_fraction") or 1.0),
                )
            except (TypeError, ValueError):
                pass
        try:
            smoke_case_count = int(grid_smoke.get("case_count"))
        except (TypeError, ValueError):
            smoke_case_count = -1
        try:
            ready_case_count = int(grid_smoke.get("ready_case_count"))
        except (TypeError, ValueError):
            ready_case_count = -1
        try:
            validation_error_count = int(grid_smoke.get("validation_error_count"))
        except (TypeError, ValueError):
            validation_error_count = -1
        try:
            native_callback_points = int(
                grid_smoke.get("native_callback_point_call_count")
            )
        except (TypeError, ValueError):
            native_callback_points = -1
        try:
            total_rows = int(grid_smoke.get("total_schedule_rows_streamed"))
        except (TypeError, ValueError):
            total_rows = -1
        try:
            total_hooks = int(grid_smoke.get("total_hook_invocation_count"))
        except (TypeError, ValueError):
            total_hooks = -1
        try:
            max_buffered = int(grid_smoke.get("max_rows_buffered_at_once"))
        except (TypeError, ValueError):
            max_buffered = -1
        registration_modes = sorted(
            {
                str(item.get("registration_mode", "missing"))
                for item in registration.values()
            }
        )
        grid_ready = (
            grid_smoke.get("status")
            == "native_grid_coupling_smoke_ready_not_executable_final_runs"
            and grid_smoke.get("scope")
            == "native_grid_coupling_smoke_only_not_executable_final_solver_not_paper_promotion"
            and smoke_case_count == 9
            and ready_case_count == 9
            and validation_error_count == 0
            and grid_smoke.get("native_warpx_initialized") is True
            and grid_smoke.get("native_callback_registration_ok") is True
            and native_callback_points > 0
            and total_rows == 90_000
            and total_hooks > 0
            and max_buffered <= 1
            and grid_smoke.get("single_real_electron_records_used") is False
            and grid_smoke.get("particle_arrays_allocated") is False
            and grid_smoke.get("grid_field_arrays_allocated") is True
            and uniform_relaxation.get("passed") is True
            and len(registration) >= 7
            and all(item.get("installed") is True for item in registration.values())
            and case_status_counts.get(
                "native_grid_coupling_smoke_ready_not_executable_final_run", 0
            )
            == 9
            and hook_order_ok_count == 9
            and deposition_ok_count == 9
            and nonnegative_count == 9
            and monotonic_count == 9
            and smoke_files == 9
            and field_npz_files == 9
        )
        output.append(
            metric(
                "deliverable.pywarpx_native_grid_coupling_smoke",
                bool_status(grid_ready),
                {
                    "status": grid_smoke.get("status"),
                    "scope": grid_smoke.get("scope"),
                    "case_count": smoke_case_count,
                    "ready_case_count": ready_case_count,
                    "validation_error_count": validation_error_count,
                    "native_warpx_initialized": grid_smoke.get(
                        "native_warpx_initialized"
                    ),
                    "native_callback_registration_ok": grid_smoke.get(
                        "native_callback_registration_ok"
                    ),
                    "native_callback_point_call_count": native_callback_points,
                    "total_schedule_rows_streamed": total_rows,
                    "total_hook_invocation_count": total_hooks,
                    "max_rows_buffered_at_once": max_buffered,
                    "particle_arrays_allocated": grid_smoke.get(
                        "particle_arrays_allocated"
                    ),
                    "grid_field_arrays_allocated": grid_smoke.get(
                        "grid_field_arrays_allocated"
                    ),
                    "case_status_counts": case_status_counts,
                    "hook_order_ok_count": hook_order_ok_count,
                    "deposition_ok_count": deposition_ok_count,
                    "density_nonnegative_count": nonnegative_count,
                    "field_update_monotonic_count": monotonic_count,
                    "smoke_files": smoke_files,
                    "field_npz_files": field_npz_files,
                    "registration_modes": registration_modes,
                    "grid_shape": grid_smoke.get("grid_shape"),
                    "max_low_energy_electron_density_m3": max_density,
                    "min_field_fraction": min_field_fraction,
                    "uniform_relaxation_abs_error": uniform_relaxation.get(
                        "abs_error"
                    ),
                },
                "native PyWarpX tiny-grid density/conductivity/Ez coupling smoke",
                (
                    "The final Python-side solver path should update weighted "
                    "low-energy grid density, ion density, conductivity, and "
                    "Ez relaxation through native callback points before full "
                    "particle and field coupling is promoted."
                ),
                args.final_solver_native_grid_coupling_smoke_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.pywarpx_native_grid_coupling_smoke",
                "missing",
                "missing",
                "cases/gourbin_2024/final_solver_native_grid_coupling_smoke/native_grid_coupling_smoke_summary.json",
                "The PyWarpX native tiny-grid coupling smoke is missing.",
                args.final_solver_native_grid_coupling_smoke_json,
            )
        )

    if args.final_solver_native_macro_state_smoke_json.exists():
        macro_smoke = load_json(args.final_solver_native_macro_state_smoke_json)
        cases = macro_smoke.get("cases", [])
        registration = macro_smoke.get("registration", {})
        caps = macro_smoke.get("macro_particle_caps", {})
        schemas = macro_smoke.get("particle_field_schema", {})
        required_schema_fields = {
            "electrons": {
                "r_m",
                "z_m",
                "weight_real_electrons",
                "kinetic_energy_eV",
                "mu_z",
                "age_s",
                "generation_id",
                "species_id",
            },
            "photons": {
                "r_m",
                "z_m",
                "weight_real_photons",
                "energy_eV",
                "mu_z",
                "age_s",
                "generation_id",
                "species_id",
            },
            "positrons": {
                "r_m",
                "z_m",
                "weight_real_positrons",
                "kinetic_energy_eV",
                "mu_z",
                "age_s",
                "generation_id",
                "species_id",
            },
        }
        schema_ready = all(
            required_schema_fields[species].issubset(set(schemas.get(species, [])))
            for species in required_schema_fields
        )
        case_status_counts: dict[str, int] = {}
        hook_order_ok_count = 0
        schema_ok_count = 0
        deposition_ok_count = 0
        nonnegative_count = 0
        monotonic_count = 0
        smoke_files = 0
        particle_npz_files = 0
        field_npz_files = 0
        max_electron_mps = 0
        max_photon_mps = 0
        max_positron_mps = 0
        min_electron_weight = float("inf")
        for case in cases:
            status = str(case.get("status", "missing"))
            case_status_counts[status] = case_status_counts.get(status, 0) + 1
            if case.get("hook_order_ok") is True:
                hook_order_ok_count += 1
            if case.get("particle_schema_ok") is True:
                schema_ok_count += 1
            if case.get("source_deposition_weight_conserved") is True:
                deposition_ok_count += 1
            if case.get("density_fields_nonnegative") is True:
                nonnegative_count += 1
            if case.get("field_update_monotonic") is True:
                monotonic_count += 1
            if Path(str(case.get("native_macro_state_smoke_path", ""))).exists():
                smoke_files += 1
            if Path(str(case.get("particle_arrays_npz_path", ""))).exists():
                particle_npz_files += 1
            if Path(str(case.get("grid_fields_npz_path", ""))).exists():
                field_npz_files += 1
            counts = case.get("active_macro_particle_counts", {})
            try:
                max_electron_mps = max(
                    max_electron_mps, int(counts.get("electron_mps") or 0)
                )
                max_photon_mps = max(max_photon_mps, int(counts.get("photon_mps") or 0))
                max_positron_mps = max(
                    max_positron_mps, int(counts.get("positron_mps") or 0)
                )
            except (TypeError, ValueError):
                pass
            try:
                min_electron_weight = min(
                    min_electron_weight,
                    float(case.get("min_electron_macro_particle_weight") or 0.0),
                )
            except (TypeError, ValueError):
                pass
        if min_electron_weight == float("inf"):
            min_electron_weight = 0.0
        try:
            smoke_case_count = int(macro_smoke.get("case_count"))
        except (TypeError, ValueError):
            smoke_case_count = -1
        try:
            ready_case_count = int(macro_smoke.get("ready_case_count"))
        except (TypeError, ValueError):
            ready_case_count = -1
        try:
            validation_error_count = int(macro_smoke.get("validation_error_count"))
        except (TypeError, ValueError):
            validation_error_count = -1
        try:
            native_callback_points = int(
                macro_smoke.get("native_callback_point_call_count")
            )
        except (TypeError, ValueError):
            native_callback_points = -1
        try:
            total_rows = int(macro_smoke.get("total_schedule_rows_streamed"))
        except (TypeError, ValueError):
            total_rows = -1
        try:
            total_hooks = int(macro_smoke.get("total_hook_invocation_count"))
        except (TypeError, ValueError):
            total_hooks = -1
        try:
            max_buffered = int(macro_smoke.get("max_rows_buffered_at_once"))
        except (TypeError, ValueError):
            max_buffered = -1
        registration_modes = sorted(
            {
                str(item.get("registration_mode", "missing"))
                for item in registration.values()
            }
        )
        macro_ready = (
            macro_smoke.get("status")
            == "native_macro_state_smoke_ready_not_executable_final_runs"
            and macro_smoke.get("scope")
            == "native_macro_state_smoke_only_not_executable_final_solver_not_paper_promotion"
            and smoke_case_count == 9
            and ready_case_count == 9
            and validation_error_count == 0
            and macro_smoke.get("native_warpx_initialized") is True
            and macro_smoke.get("native_callback_registration_ok") is True
            and native_callback_points > 0
            and total_rows == 90_000
            and total_hooks > 0
            and max_buffered <= 1
            and macro_smoke.get("single_real_electron_records_used") is False
            and macro_smoke.get("particle_arrays_allocated") is True
            and macro_smoke.get("grid_field_arrays_allocated") is True
            and schema_ready
            and max_electron_mps <= int(caps.get("electron_mps", 0) or 0)
            and max_photon_mps <= int(caps.get("photon_mps", 0) or 0)
            and max_positron_mps <= int(caps.get("positron_mps", 0) or 0)
            and min_electron_weight > 1.0
            and len(registration) >= 7
            and all(item.get("installed") is True for item in registration.values())
            and case_status_counts.get(
                "native_macro_state_smoke_ready_not_executable_final_run", 0
            )
            == 9
            and hook_order_ok_count == 9
            and schema_ok_count == 9
            and deposition_ok_count == 9
            and nonnegative_count == 9
            and monotonic_count == 9
            and smoke_files == 9
            and particle_npz_files == 9
            and field_npz_files == 9
        )
        output.append(
            metric(
                "deliverable.pywarpx_native_macro_state_smoke",
                bool_status(macro_ready),
                {
                    "status": macro_smoke.get("status"),
                    "scope": macro_smoke.get("scope"),
                    "case_count": smoke_case_count,
                    "ready_case_count": ready_case_count,
                    "validation_error_count": validation_error_count,
                    "native_warpx_initialized": macro_smoke.get(
                        "native_warpx_initialized"
                    ),
                    "native_callback_registration_ok": macro_smoke.get(
                        "native_callback_registration_ok"
                    ),
                    "native_callback_point_call_count": native_callback_points,
                    "total_schedule_rows_streamed": total_rows,
                    "total_hook_invocation_count": total_hooks,
                    "max_rows_buffered_at_once": max_buffered,
                    "particle_arrays_allocated": macro_smoke.get(
                        "particle_arrays_allocated"
                    ),
                    "grid_field_arrays_allocated": macro_smoke.get(
                        "grid_field_arrays_allocated"
                    ),
                    "case_status_counts": case_status_counts,
                    "hook_order_ok_count": hook_order_ok_count,
                    "particle_schema_ok_count": schema_ok_count,
                    "deposition_ok_count": deposition_ok_count,
                    "density_nonnegative_count": nonnegative_count,
                    "field_update_monotonic_count": monotonic_count,
                    "smoke_files": smoke_files,
                    "particle_npz_files": particle_npz_files,
                    "field_npz_files": field_npz_files,
                    "registration_modes": registration_modes,
                    "macro_particle_caps": caps,
                    "max_active_electron_macro_particles": max_electron_mps,
                    "max_active_photon_macro_particles": max_photon_mps,
                    "max_active_positron_macro_particles": max_positron_mps,
                    "min_electron_macro_particle_weight": min_electron_weight,
                    "schema_ready": schema_ready,
                },
                "native PyWarpX bounded weighted macro-particle state smoke",
                (
                    "The final Python-side solver path should carry weighted "
                    "electron/photon/positron macro-particle records with the "
                    "contract fields and keep them inside declared caps before "
                    "full particle and field coupling is promoted."
                ),
                args.final_solver_native_macro_state_smoke_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.pywarpx_native_macro_state_smoke",
                "missing",
                "missing",
                "cases/gourbin_2024/final_solver_native_macro_state_smoke/native_macro_state_smoke_summary.json",
                "The PyWarpX native weighted macro-particle state smoke is missing.",
                args.final_solver_native_macro_state_smoke_json,
            )
        )

    if args.final_solver_native_research_process_smoke_json.exists():
        process_smoke = load_json(args.final_solver_native_research_process_smoke_json)
        cases = process_smoke.get("cases", [])
        registration = process_smoke.get("registration", {})
        caps = process_smoke.get("macro_particle_caps", {})
        required_processes = {
            "estar_stopping",
            "moller_secondary_bookkeeping",
            "estar_bremsstrahlung_source",
            "xcom_photon_attenuation",
            "swarm_low_energy_attachment_mobility",
            "conductivity_maxwell_relaxation",
        }
        case_status_counts: dict[str, int] = {}
        hook_order_ok_count = 0
        process_ready_count = 0
        required_process_count = 0
        caps_ok_count = 0
        nonnegative_count = 0
        monotonic_count = 0
        smoke_files = 0
        max_electron_mps = 0
        max_photon_mps = 0
        max_positron_mps = 0
        max_density = 0.0
        min_field_fraction = 1.0
        max_xcom_error = 0.0
        for case in cases:
            status = str(case.get("status", "missing"))
            case_status_counts[status] = case_status_counts.get(status, 0) + 1
            if case.get("hook_order_ok") is True:
                hook_order_ok_count += 1
            if case.get("process_ready") is True:
                process_ready_count += 1
            process_calls = case.get("process_call_counts", {})
            if required_processes.issubset(
                {
                    key
                    for key, value in process_calls.items()
                    if int(value or 0) > 0
                }
            ):
                required_process_count += 1
            if case.get("caps_ok") is True:
                caps_ok_count += 1
            if case.get("density_fields_nonnegative") is True:
                nonnegative_count += 1
            if case.get("field_update_monotonic") is True:
                monotonic_count += 1
            if Path(str(case.get("native_research_process_smoke_path", ""))).exists():
                smoke_files += 1
            counts = case.get("active_macro_particle_counts", {})
            try:
                max_electron_mps = max(
                    max_electron_mps, int(counts.get("electron_mps") or 0)
                )
                max_photon_mps = max(max_photon_mps, int(counts.get("photon_mps") or 0))
                max_positron_mps = max(
                    max_positron_mps, int(counts.get("positron_mps") or 0)
                )
            except (TypeError, ValueError):
                pass
            final_state = case.get("final_state", {})
            try:
                max_density = max(
                    max_density,
                    float(final_state.get("low_energy_electron_density_m3") or 0.0),
                )
                min_field_fraction = min(
                    min_field_fraction,
                    float(final_state.get("field_fraction") or 1.0),
                )
                max_xcom_error = max(
                    max_xcom_error,
                    float(case.get("max_xcom_bookkeeping_error") or 0.0),
                )
            except (TypeError, ValueError):
                pass
        try:
            process_case_count = int(process_smoke.get("case_count"))
        except (TypeError, ValueError):
            process_case_count = -1
        try:
            ready_case_count = int(process_smoke.get("ready_case_count"))
        except (TypeError, ValueError):
            ready_case_count = -1
        try:
            validation_error_count = int(process_smoke.get("validation_error_count"))
        except (TypeError, ValueError):
            validation_error_count = -1
        try:
            native_callback_points = int(
                process_smoke.get("native_callback_point_call_count")
            )
        except (TypeError, ValueError):
            native_callback_points = -1
        try:
            total_rows = int(process_smoke.get("total_schedule_rows_streamed"))
        except (TypeError, ValueError):
            total_rows = -1
        try:
            total_hooks = int(process_smoke.get("total_hook_invocation_count"))
        except (TypeError, ValueError):
            total_hooks = -1
        try:
            max_buffered = int(process_smoke.get("max_rows_buffered_at_once"))
        except (TypeError, ValueError):
            max_buffered = -1
        registration_modes = sorted(
            {
                str(item.get("registration_mode", "missing"))
                for item in registration.values()
            }
        )
        reference_paths = process_smoke.get("reference_paths", {})
        reference_paths_exist = all(Path(str(path)).exists() for path in reference_paths.values())
        process_ready = (
            process_smoke.get("status")
            == "native_research_process_smoke_ready_not_executable_final_runs"
            and process_smoke.get("scope")
            == "native_research_process_smoke_only_not_executable_final_solver_not_paper_promotion"
            and process_case_count == 9
            and ready_case_count == 9
            and validation_error_count == 0
            and process_smoke.get("native_warpx_initialized") is True
            and process_smoke.get("native_callback_registration_ok") is True
            and native_callback_points > 0
            and total_rows == 90_000
            and total_hooks > 0
            and max_buffered <= 1
            and process_smoke.get("single_real_electron_records_used") is False
            and process_smoke.get("particle_arrays_allocated") is False
            and process_smoke.get("aggregate_case_state_only") is True
            and len(process_smoke.get("reference_process_models", [])) >= 7
            and reference_paths_exist
            and max_electron_mps <= int(caps.get("electron_mps", 0) or 0)
            and max_photon_mps <= int(caps.get("photon_mps", 0) or 0)
            and max_positron_mps <= int(caps.get("positron_mps", 0) or 0)
            and len(registration) >= 7
            and all(item.get("installed") is True for item in registration.values())
            and case_status_counts.get(
                "native_research_process_smoke_ready_not_executable_final_run", 0
            )
            == 9
            and hook_order_ok_count == 9
            and process_ready_count == 9
            and required_process_count == 9
            and caps_ok_count == 9
            and nonnegative_count == 9
            and monotonic_count == 9
            and smoke_files == 9
            and max_density > 0.0
            and min_field_fraction < 1.0
        )
        output.append(
            metric(
                "deliverable.pywarpx_native_research_process_smoke",
                bool_status(process_ready),
                {
                    "status": process_smoke.get("status"),
                    "scope": process_smoke.get("scope"),
                    "case_count": process_case_count,
                    "ready_case_count": ready_case_count,
                    "validation_error_count": validation_error_count,
                    "native_warpx_initialized": process_smoke.get(
                        "native_warpx_initialized"
                    ),
                    "native_callback_registration_ok": process_smoke.get(
                        "native_callback_registration_ok"
                    ),
                    "native_callback_point_call_count": native_callback_points,
                    "total_schedule_rows_streamed": total_rows,
                    "total_hook_invocation_count": total_hooks,
                    "max_rows_buffered_at_once": max_buffered,
                    "particle_arrays_allocated": process_smoke.get(
                        "particle_arrays_allocated"
                    ),
                    "aggregate_case_state_only": process_smoke.get(
                        "aggregate_case_state_only"
                    ),
                    "case_status_counts": case_status_counts,
                    "hook_order_ok_count": hook_order_ok_count,
                    "process_ready_count": process_ready_count,
                    "required_process_count": required_process_count,
                    "caps_ok_count": caps_ok_count,
                    "density_nonnegative_count": nonnegative_count,
                    "field_update_monotonic_count": monotonic_count,
                    "smoke_files": smoke_files,
                    "registration_modes": registration_modes,
                    "reference_process_models": process_smoke.get(
                        "reference_process_models", []
                    ),
                    "reference_paths_exist": reference_paths_exist,
                    "macro_particle_caps": caps,
                    "max_active_electron_macro_particles": max_electron_mps,
                    "max_active_photon_macro_particles": max_photon_mps,
                    "max_active_positron_macro_particles": max_positron_mps,
                    "max_low_energy_electron_density_m3": max_density,
                    "min_field_fraction": min_field_fraction,
                    "max_xcom_bookkeeping_error": max_xcom_error,
                },
                "native PyWarpX reference-process callback smoke",
                (
                    "The final Python-side solver path should call ESTAR, "
                    "bounded Moller-like secondary, Seltzer-Berger/ESTAR "
                    "bremsstrahlung, XCOM, low-energy swarm, and Maxwell "
                    "relaxation kernels from native callback points while "
                    "streaming weighted schedules under macro-particle caps."
                ),
                args.final_solver_native_research_process_smoke_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.pywarpx_native_research_process_smoke",
                "missing",
                "missing",
                "cases/gourbin_2024/final_solver_native_research_process_smoke/native_research_process_smoke_summary.json",
                "The PyWarpX native reference-process callback smoke is missing.",
                args.final_solver_native_research_process_smoke_json,
            )
        )

    if args.final_solver_native_research_process_output_package_smoke_json.exists():
        process_package = load_json(
            args.final_solver_native_research_process_output_package_smoke_json
        )
        cases = process_package.get("cases", [])
        case_status_counts: dict[str, int] = {}
        package_dirs = 0
        required_file_sets = 0
        final_validated_false = 0
        schedule_complete_count = 0
        process_ready_count = 0
        aggregate_projection_count = 0
        max_electron_mps = 0
        max_photon_mps = 0
        for case in cases:
            status = str(case.get("status", "missing"))
            case_status_counts[status] = case_status_counts.get(status, 0) + 1
            if Path(str(case.get("package_dir", ""))).exists():
                package_dirs += 1
            files = case.get("required_files", {})
            if case.get("required_files_present") is True and all(
                Path(str(path)).exists() for path in files.values()
            ):
                required_file_sets += 1
            if case.get("final_run_validated") is False:
                final_validated_false += 1
            if int(case.get("seed_schedule_remaining_macro_particles", -1)) == 0:
                schedule_complete_count += 1
            if case.get("process_ready") is True:
                process_ready_count += 1
            if case.get("aggregate_projection_only") is True:
                aggregate_projection_count += 1
            try:
                max_electron_mps = max(
                    max_electron_mps, int(case.get("macro_electron_count") or 0)
                )
                max_photon_mps = max(
                    max_photon_mps, int(case.get("macro_photon_count") or 0)
                )
            except (TypeError, ValueError):
                pass
        try:
            package_case_count = int(process_package.get("case_count"))
        except (TypeError, ValueError):
            package_case_count = -1
        try:
            ready_case_count = int(process_package.get("ready_case_count"))
        except (TypeError, ValueError):
            ready_case_count = -1
        try:
            validation_error_count = int(
                process_package.get("validation_error_count")
            )
        except (TypeError, ValueError):
            validation_error_count = -1
        try:
            required_files_per_case = int(
                process_package.get("required_files_per_case")
            )
        except (TypeError, ValueError):
            required_files_per_case = -1
        process_package_ready = (
            process_package.get("status")
            == "native_research_process_output_package_smoke_ready_not_executable_final_runs"
            and process_package.get("scope")
            == "native_research_process_output_package_smoke_only_not_executable_final_solver_not_paper_promotion"
            and package_case_count == 9
            and ready_case_count == 9
            and validation_error_count == 0
            and required_files_per_case == 7
            and process_package.get("aggregate_projection_only") is True
            and process_package.get("final_run_validated") is False
            and case_status_counts.get(
                "native_research_process_output_package_smoke_ready_not_final_run",
                0,
            )
            == 9
            and package_dirs == 9
            and required_file_sets == 9
            and final_validated_false == 9
            and schedule_complete_count == 9
            and process_ready_count == 9
            and aggregate_projection_count == 9
        )
        output.append(
            metric(
                "deliverable.native_research_process_output_package_smoke",
                bool_status(process_package_ready),
                {
                    "status": process_package.get("status"),
                    "scope": process_package.get("scope"),
                    "case_count": package_case_count,
                    "ready_case_count": ready_case_count,
                    "validation_error_count": validation_error_count,
                    "required_files_per_case": required_files_per_case,
                    "aggregate_projection_only": process_package.get(
                        "aggregate_projection_only"
                    ),
                    "case_status_counts": case_status_counts,
                    "package_dirs": package_dirs,
                    "required_file_sets": required_file_sets,
                    "schedule_complete_count": schedule_complete_count,
                    "process_ready_count": process_ready_count,
                    "aggregate_projection_count": aggregate_projection_count,
                    "final_validated_false": final_validated_false,
                    "max_macro_electron_count": max_electron_mps,
                    "max_macro_photon_count": max_photon_mps,
                },
                "native reference-process output package smoke",
                (
                    "The native reference-process callback path should be able "
                    "to emit time series, density profile, field profile, "
                    "summary, field-collapse metrics, macro-count CSV, and "
                    "low-energy density NPZ artifacts for all nine cases while "
                    "preserving process readiness and non-promotion status."
                ),
                args.final_solver_native_research_process_output_package_smoke_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.native_research_process_output_package_smoke",
                "missing",
                "missing",
                "cases/gourbin_2024/final_solver_native_research_process_output_package_smoke/native_research_process_output_package_smoke_summary.json",
                "The native reference-process output package smoke is missing.",
                args.final_solver_native_research_process_output_package_smoke_json,
            )
        )

    if args.final_solver_native_research_process_output_certification_smoke_json.exists():
        process_cert = load_json(
            args.final_solver_native_research_process_output_certification_smoke_json
        )
        certs = process_cert.get("certifications", [])
        cert_files = 0
        full_ready = 0
        final_false = 0
        no_failed_required = 0
        for cert in certs:
            run_dir = Path(str(cert.get("run_dir", "")))
            if (run_dir / "same_setup_certification.json").exists() and (
                run_dir / "same_setup_certification.md"
            ).exists():
                cert_files += 1
            if (
                cert.get("geometry_and_source_setup_ok") is True
                and cert.get("self_quenching_assessment_ready") is True
                and cert.get("full_electron_photon_assessment_ready") is True
            ):
                full_ready += 1
            if cert.get("final_run_validated") is False:
                final_false += 1
            if not cert.get("failed_required_checks"):
                no_failed_required += 1
        try:
            cert_case_count = int(process_cert.get("case_count"))
        except (TypeError, ValueError):
            cert_case_count = -1
        try:
            validation_error_count = int(process_cert.get("validation_error_count"))
        except (TypeError, ValueError):
            validation_error_count = -1
        process_cert_ready = (
            process_cert.get("status")
            == "native_research_process_output_package_certification_smoke_ready_not_final_runs"
            and process_cert.get("scope")
            == "native_research_process_output_package_certification_smoke_only_not_final_promotion"
            and cert_case_count == 9
            and int(process_cert.get("geometry_and_source_ready_count", 0) or 0) == 9
            and int(process_cert.get("self_quenching_ready_count", 0) or 0) == 9
            and int(process_cert.get("full_electron_photon_ready_count", 0) or 0) == 9
            and int(process_cert.get("final_run_validated_count", -1)) == 0
            and validation_error_count == 0
            and cert_files == 9
            and full_ready == 9
            and final_false == 9
            and no_failed_required == 9
        )
        output.append(
            metric(
                "deliverable.native_research_process_output_package_certification_smoke",
                bool_status(process_cert_ready),
                {
                    "status": process_cert.get("status"),
                    "scope": process_cert.get("scope"),
                    "case_count": cert_case_count,
                    "geometry_and_source_ready_count": process_cert.get(
                        "geometry_and_source_ready_count"
                    ),
                    "self_quenching_ready_count": process_cert.get(
                        "self_quenching_ready_count"
                    ),
                    "full_electron_photon_ready_count": process_cert.get(
                        "full_electron_photon_ready_count"
                    ),
                    "final_run_validated_count": process_cert.get(
                        "final_run_validated_count"
                    ),
                    "validation_error_count": validation_error_count,
                    "cert_files": cert_files,
                    "full_ready": full_ready,
                    "final_validated_false": final_false,
                    "no_failed_required": no_failed_required,
                },
                "native reference-process output-package certification smoke",
                (
                    "The native reference-process output packages should carry "
                    "per-case same-setup certificates proving geometry/source, "
                    "self-quenching, and electron/photon assessment readiness "
                    "while keeping final validation false."
                ),
                args.final_solver_native_research_process_output_certification_smoke_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.native_research_process_output_package_certification_smoke",
                "missing",
                "missing",
                "cases/gourbin_2024/final_solver_native_research_process_output_package_smoke/native_research_process_output_package_certification_summary.json",
                "The native reference-process output-package certification smoke is missing.",
                args.final_solver_native_research_process_output_certification_smoke_json,
            )
        )

    if args.final_solver_native_research_process_validator_rehearsal_json.exists():
        process_rehearsal = load_json(
            args.final_solver_native_research_process_validator_rehearsal_json
        )
        cases = process_rehearsal.get("cases", [])
        expected_reason = process_rehearsal.get("expected_failure_reason")
        validation_error_count = sum(
            int(process_rehearsal.get(key, 0) or 0)
            for key in [
                "missing_file_error_count",
                "schema_error_count",
                "certification_error_count",
                "seed_schedule_error_count",
                "seed_schedule_output_error_count",
            ]
        )
        case_status_counts: dict[str, int] = {}
        expected_failure_reason_count = 0
        only_manifest_failure_count = 0
        for case in cases:
            status = str(case.get("status", "missing"))
            case_status_counts[status] = case_status_counts.get(status, 0) + 1
            if case.get("failure_reasons") == [expected_reason]:
                expected_failure_reason_count += 1
            if case.get("only_manifest_status_failure") is True:
                only_manifest_failure_count += 1
        try:
            rehearsal_case_count = int(process_rehearsal.get("case_count"))
        except (TypeError, ValueError):
            rehearsal_case_count = -1
        process_rehearsal_ready = (
            process_rehearsal.get("status")
            == "native_research_process_final_validator_rehearsal_ready_not_final_runs"
            and process_rehearsal.get("scope")
            == "native_research_process_final_validator_rehearsal_only_not_final_promotion"
            and rehearsal_case_count == 9
            and int(
                process_rehearsal.get("only_manifest_status_failure_count", 0)
                or 0
            )
            == 9
            and validation_error_count == 0
            and int(process_rehearsal.get("final_run_validated_count", -1)) == 0
            and process_rehearsal.get("paper_target_and_convergence_gates_mocked_ready")
            is True
            and case_status_counts.get("validator_rehearsal_ready_not_final_run", 0)
            == 9
            and expected_failure_reason_count == 9
            and only_manifest_failure_count == 9
        )
        output.append(
            metric(
                "deliverable.native_research_process_final_validator_rehearsal",
                bool_status(process_rehearsal_ready),
                {
                    "status": process_rehearsal.get("status"),
                    "scope": process_rehearsal.get("scope"),
                    "case_count": rehearsal_case_count,
                    "only_manifest_status_failure_count": process_rehearsal.get(
                        "only_manifest_status_failure_count"
                    ),
                    "missing_file_error_count": process_rehearsal.get(
                        "missing_file_error_count"
                    ),
                    "schema_error_count": process_rehearsal.get(
                        "schema_error_count"
                    ),
                    "certification_error_count": process_rehearsal.get(
                        "certification_error_count"
                    ),
                    "seed_schedule_error_count": process_rehearsal.get(
                        "seed_schedule_error_count"
                    ),
                    "seed_schedule_output_error_count": process_rehearsal.get(
                        "seed_schedule_output_error_count"
                    ),
                    "final_run_validated_count": process_rehearsal.get(
                        "final_run_validated_count"
                    ),
                    "paper_target_and_convergence_gates_mocked_ready": process_rehearsal.get(
                        "paper_target_and_convergence_gates_mocked_ready"
                    ),
                    "case_status_counts": case_status_counts,
                    "expected_failure_reason": expected_reason,
                    "expected_failure_reason_count": expected_failure_reason_count,
                    "only_manifest_failure_count": only_manifest_failure_count,
                },
                "native reference-process final-validator rehearsal",
                (
                    "The real final-run validator should find no artifact, "
                    "schema, same-setup certificate, or seed-schedule errors "
                    "in the native reference-process output packages; each "
                    "package should fail only because it is deliberately not "
                    "marked passed."
                ),
                args.final_solver_native_research_process_validator_rehearsal_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.native_research_process_final_validator_rehearsal",
                "missing",
                "missing",
                "cases/gourbin_2024/final_solver_native_research_process_output_package_smoke/native_research_process_final_validator_rehearsal_summary.json",
                "The native reference-process final-validator rehearsal summary is missing.",
                args.final_solver_native_research_process_validator_rehearsal_json,
            )
        )

    if args.final_solver_native_output_package_smoke_json.exists():
        package_smoke = load_json(args.final_solver_native_output_package_smoke_json)
        cases = package_smoke.get("cases", [])
        case_status_counts: dict[str, int] = {}
        package_dirs = 0
        required_file_sets = 0
        final_validated_false = 0
        schedule_complete_count = 0
        max_electron_mps = 0
        max_photon_mps = 0
        for case in cases:
            status = str(case.get("status", "missing"))
            case_status_counts[status] = case_status_counts.get(status, 0) + 1
            if Path(str(case.get("package_dir", ""))).exists():
                package_dirs += 1
            files = case.get("required_files", {})
            if case.get("required_files_present") is True and all(
                Path(str(path)).exists() for path in files.values()
            ):
                required_file_sets += 1
            if case.get("final_run_validated") is False:
                final_validated_false += 1
            if int(case.get("seed_schedule_remaining_macro_particles", -1)) == 0:
                schedule_complete_count += 1
            try:
                max_electron_mps = max(
                    max_electron_mps, int(case.get("macro_electron_count") or 0)
                )
                max_photon_mps = max(
                    max_photon_mps, int(case.get("macro_photon_count") or 0)
                )
            except (TypeError, ValueError):
                pass
        try:
            package_case_count = int(package_smoke.get("case_count"))
        except (TypeError, ValueError):
            package_case_count = -1
        try:
            ready_case_count = int(package_smoke.get("ready_case_count"))
        except (TypeError, ValueError):
            ready_case_count = -1
        try:
            validation_error_count = int(package_smoke.get("validation_error_count"))
        except (TypeError, ValueError):
            validation_error_count = -1
        try:
            required_files_per_case = int(package_smoke.get("required_files_per_case"))
        except (TypeError, ValueError):
            required_files_per_case = -1
        package_ready = (
            package_smoke.get("status")
            == "native_output_package_smoke_ready_not_executable_final_runs"
            and package_smoke.get("scope")
            == "native_output_package_smoke_only_not_executable_final_solver_not_paper_promotion"
            and package_case_count == 9
            and ready_case_count == 9
            and validation_error_count == 0
            and required_files_per_case == 7
            and package_smoke.get("final_run_validated") is False
            and case_status_counts.get(
                "native_output_package_smoke_ready_not_final_run", 0
            )
            == 9
            and package_dirs == 9
            and required_file_sets == 9
            and final_validated_false == 9
            and schedule_complete_count == 9
        )
        output.append(
            metric(
                "deliverable.native_output_package_smoke",
                bool_status(package_ready),
                {
                    "status": package_smoke.get("status"),
                    "scope": package_smoke.get("scope"),
                    "case_count": package_case_count,
                    "ready_case_count": ready_case_count,
                    "validation_error_count": validation_error_count,
                    "required_files_per_case": required_files_per_case,
                    "case_status_counts": case_status_counts,
                    "package_dirs": package_dirs,
                    "required_file_sets": required_file_sets,
                    "schedule_complete_count": schedule_complete_count,
                    "final_validated_false": final_validated_false,
                    "max_macro_electron_count": max_electron_mps,
                    "max_macro_photon_count": max_photon_mps,
                },
                "native final-output package smoke for validator-style artifacts",
                (
                    "The final Python-side solver path should be able to emit "
                    "time series, density profile, field profile, summary, "
                    "field-collapse metrics, macro-count CSV, and low-energy "
                    "density NPZ artifacts for all nine cases without promoting "
                    "them as final paper runs."
                ),
                args.final_solver_native_output_package_smoke_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.native_output_package_smoke",
                "missing",
                "missing",
                "cases/gourbin_2024/final_solver_native_output_package_smoke/native_output_package_smoke_summary.json",
                "The native final-output package smoke is missing.",
                args.final_solver_native_output_package_smoke_json,
            )
        )

    if args.final_solver_native_output_certification_smoke_json.exists():
        cert_smoke = load_json(args.final_solver_native_output_certification_smoke_json)
        certs = cert_smoke.get("certifications", [])
        cert_files = 0
        full_ready = 0
        final_false = 0
        no_failed_required = 0
        for cert in certs:
            run_dir = Path(str(cert.get("run_dir", "")))
            if (run_dir / "same_setup_certification.json").exists() and (
                run_dir / "same_setup_certification.md"
            ).exists():
                cert_files += 1
            if (
                cert.get("geometry_and_source_setup_ok") is True
                and cert.get("self_quenching_assessment_ready") is True
                and cert.get("full_electron_photon_assessment_ready") is True
            ):
                full_ready += 1
            if cert.get("final_run_validated") is False:
                final_false += 1
            if not cert.get("failed_required_checks"):
                no_failed_required += 1
        try:
            cert_case_count = int(cert_smoke.get("case_count"))
        except (TypeError, ValueError):
            cert_case_count = -1
        try:
            validation_error_count = int(cert_smoke.get("validation_error_count"))
        except (TypeError, ValueError):
            validation_error_count = -1
        cert_ready = (
            cert_smoke.get("status")
            == "native_output_package_certification_smoke_ready_not_final_runs"
            and cert_smoke.get("scope")
            == "native_output_package_certification_smoke_only_not_final_promotion"
            and cert_case_count == 9
            and int(cert_smoke.get("geometry_and_source_ready_count", 0) or 0) == 9
            and int(cert_smoke.get("self_quenching_ready_count", 0) or 0) == 9
            and int(cert_smoke.get("full_electron_photon_ready_count", 0) or 0) == 9
            and int(cert_smoke.get("final_run_validated_count", -1)) == 0
            and validation_error_count == 0
            and cert_files == 9
            and full_ready == 9
            and final_false == 9
            and no_failed_required == 9
        )
        output.append(
            metric(
                "deliverable.native_output_package_certification_smoke",
                bool_status(cert_ready),
                {
                    "status": cert_smoke.get("status"),
                    "scope": cert_smoke.get("scope"),
                    "case_count": cert_case_count,
                    "geometry_and_source_ready_count": cert_smoke.get(
                        "geometry_and_source_ready_count"
                    ),
                    "self_quenching_ready_count": cert_smoke.get(
                        "self_quenching_ready_count"
                    ),
                    "full_electron_photon_ready_count": cert_smoke.get(
                        "full_electron_photon_ready_count"
                    ),
                    "final_run_validated_count": cert_smoke.get(
                        "final_run_validated_count"
                    ),
                    "validation_error_count": validation_error_count,
                    "cert_files": cert_files,
                    "full_ready": full_ready,
                    "final_validated_false": final_false,
                    "no_failed_required": no_failed_required,
                },
                "native output-package same-setup/readiness certification smoke",
                (
                    "The native output packages should carry per-case same-setup "
                    "certificates proving geometry/source, self-quenching, and "
                    "electron/photon assessment readiness while keeping final "
                    "validation false."
                ),
                args.final_solver_native_output_certification_smoke_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.native_output_package_certification_smoke",
                "missing",
                "missing",
                "cases/gourbin_2024/final_solver_native_output_package_smoke/native_output_package_certification_summary.json",
                "The native output-package certification smoke is missing.",
                args.final_solver_native_output_certification_smoke_json,
            )
        )

    if args.final_solver_native_validator_rehearsal_json.exists():
        validator_rehearsal = load_json(
            args.final_solver_native_validator_rehearsal_json
        )
        cases = validator_rehearsal.get("cases", [])
        expected_reason = validator_rehearsal.get("expected_failure_reason")
        validation_error_count = sum(
            int(validator_rehearsal.get(key, 0) or 0)
            for key in [
                "missing_file_error_count",
                "schema_error_count",
                "certification_error_count",
                "seed_schedule_error_count",
                "seed_schedule_output_error_count",
            ]
        )
        case_status_counts: dict[str, int] = {}
        expected_failure_reason_count = 0
        only_manifest_failure_count = 0
        for case in cases:
            status = str(case.get("status", "missing"))
            case_status_counts[status] = case_status_counts.get(status, 0) + 1
            if case.get("failure_reasons") == [expected_reason]:
                expected_failure_reason_count += 1
            if case.get("only_manifest_status_failure") is True:
                only_manifest_failure_count += 1
        try:
            rehearsal_case_count = int(validator_rehearsal.get("case_count"))
        except (TypeError, ValueError):
            rehearsal_case_count = -1
        rehearsal_ready = (
            validator_rehearsal.get("status")
            == "native_final_validator_rehearsal_ready_not_final_runs"
            and validator_rehearsal.get("scope")
            == "native_final_validator_rehearsal_only_not_final_promotion"
            and rehearsal_case_count == 9
            and int(
                validator_rehearsal.get("only_manifest_status_failure_count", 0) or 0
            )
            == 9
            and validation_error_count == 0
            and int(validator_rehearsal.get("final_run_validated_count", -1)) == 0
            and validator_rehearsal.get("paper_target_and_convergence_gates_mocked_ready")
            is True
            and case_status_counts.get("validator_rehearsal_ready_not_final_run", 0)
            == 9
            and expected_failure_reason_count == 9
            and only_manifest_failure_count == 9
        )
        output.append(
            metric(
                "deliverable.native_final_validator_rehearsal",
                bool_status(rehearsal_ready),
                {
                    "status": validator_rehearsal.get("status"),
                    "scope": validator_rehearsal.get("scope"),
                    "case_count": rehearsal_case_count,
                    "only_manifest_status_failure_count": validator_rehearsal.get(
                        "only_manifest_status_failure_count"
                    ),
                    "missing_file_error_count": validator_rehearsal.get(
                        "missing_file_error_count"
                    ),
                    "schema_error_count": validator_rehearsal.get(
                        "schema_error_count"
                    ),
                    "certification_error_count": validator_rehearsal.get(
                        "certification_error_count"
                    ),
                    "seed_schedule_error_count": validator_rehearsal.get(
                        "seed_schedule_error_count"
                    ),
                    "seed_schedule_output_error_count": validator_rehearsal.get(
                        "seed_schedule_output_error_count"
                    ),
                    "final_run_validated_count": validator_rehearsal.get(
                        "final_run_validated_count"
                    ),
                    "paper_target_and_convergence_gates_mocked_ready": validator_rehearsal.get(
                        "paper_target_and_convergence_gates_mocked_ready"
                    ),
                    "case_status_counts": case_status_counts,
                    "expected_failure_reason": expected_reason,
                    "expected_failure_reason_count": expected_failure_reason_count,
                    "only_manifest_failure_count": only_manifest_failure_count,
                },
                "native final-validator rehearsal for non-promoting output packages",
                (
                    "The real final-run validator should find no artifact, "
                    "schema, same-setup certificate, or seed-schedule errors "
                    "in the native output packages; each package should fail "
                    "only because it is deliberately not marked passed."
                ),
                args.final_solver_native_validator_rehearsal_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.native_final_validator_rehearsal",
                "missing",
                "missing",
                "cases/gourbin_2024/final_solver_native_output_package_smoke/native_final_validator_rehearsal_summary.json",
                "The native final-validator rehearsal summary is missing.",
                args.final_solver_native_validator_rehearsal_json,
            )
        )

    if args.final_driver_full_schedule_output_certification_json.exists():
        cert_payload = load_json(
            args.final_driver_full_schedule_output_certification_json
        )
        certs = cert_payload.get("certifications", [])
        cert_files = 0
        full_ready = 0
        final_false = 0
        no_failed_required = 0
        for cert in certs:
            run_dir = Path(str(cert.get("run_dir", "")))
            if (run_dir / "same_setup_certification.json").exists() and (
                run_dir / "same_setup_certification.md"
            ).exists():
                cert_files += 1
            if (
                cert.get("geometry_and_source_setup_ok") is True
                and cert.get("self_quenching_assessment_ready") is True
                and cert.get("full_electron_photon_assessment_ready") is True
            ):
                full_ready += 1
            if cert.get("final_run_validated") is False:
                final_false += 1
            if not cert.get("failed_required_checks"):
                no_failed_required += 1
        try:
            cert_case_count = int(cert_payload.get("case_count"))
        except (TypeError, ValueError):
            cert_case_count = -1
        try:
            validation_error_count = int(cert_payload.get("validation_error_count"))
        except (TypeError, ValueError):
            validation_error_count = -1
        cert_ready = (
            cert_payload.get("status")
            == "final_driver_full_schedule_output_package_certification_rehearsal_ready_not_final_runs"
            and cert_payload.get("scope")
            == "final_driver_full_schedule_output_package_certification_rehearsal_only_not_final_promotion"
            and cert_case_count == 9
            and int(cert_payload.get("geometry_and_source_ready_count", 0) or 0)
            == 9
            and int(cert_payload.get("self_quenching_ready_count", 0) or 0) == 9
            and int(cert_payload.get("full_electron_photon_ready_count", 0) or 0)
            == 9
            and int(cert_payload.get("final_run_validated_count", -1)) == 0
            and validation_error_count == 0
            and cert_files == 9
            and full_ready == 9
            and final_false == 9
            and no_failed_required == 9
        )
        output.append(
            metric(
                "deliverable.final_driver_full_schedule_output_certification_rehearsal",
                bool_status(cert_ready),
                {
                    "status": cert_payload.get("status"),
                    "scope": cert_payload.get("scope"),
                    "case_count": cert_case_count,
                    "geometry_and_source_ready_count": cert_payload.get(
                        "geometry_and_source_ready_count"
                    ),
                    "self_quenching_ready_count": cert_payload.get(
                        "self_quenching_ready_count"
                    ),
                    "full_electron_photon_ready_count": cert_payload.get(
                        "full_electron_photon_ready_count"
                    ),
                    "final_run_validated_count": cert_payload.get(
                        "final_run_validated_count"
                    ),
                    "validation_error_count": validation_error_count,
                    "cert_files": cert_files,
                    "full_ready": full_ready,
                    "final_validated_false": final_false,
                    "no_failed_required": no_failed_required,
                },
                "final-driver full-schedule output-package certification rehearsal",
                (
                    "The final-driver full-schedule output package should carry "
                    "per-case same-setup certificates proving geometry/source, "
                    "self-quenching, and electron/photon assessment readiness "
                    "while keeping final validation false."
                ),
                args.final_driver_full_schedule_output_certification_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.final_driver_full_schedule_output_certification_rehearsal",
                "missing",
                "missing",
                "cases/gourbin_2024/final_solver_execution_scaffold/ram_light_combined_particle_grid_binding_pilot/final_driver_full_schedule_output_package_rehearsal/final_driver_full_schedule_output_package_certification_summary.json",
                "The final-driver full-schedule output certification rehearsal is missing.",
                args.final_driver_full_schedule_output_certification_json,
            )
        )

    if args.final_driver_full_schedule_validator_rehearsal_json.exists():
        validator_payload = load_json(
            args.final_driver_full_schedule_validator_rehearsal_json
        )
        cases = validator_payload.get("cases", [])
        expected_reason = validator_payload.get("expected_failure_reason")
        validation_error_count = sum(
            int(validator_payload.get(key, 0) or 0)
            for key in [
                "missing_file_error_count",
                "schema_error_count",
                "certification_error_count",
                "seed_schedule_error_count",
                "seed_schedule_output_error_count",
            ]
        )
        case_status_counts: dict[str, int] = {}
        expected_failure_reason_count = 0
        only_manifest_failure_count = 0
        for case in cases:
            status = str(case.get("status", "missing"))
            case_status_counts[status] = case_status_counts.get(status, 0) + 1
            if case.get("failure_reasons") == [expected_reason]:
                expected_failure_reason_count += 1
            if case.get("only_manifest_status_failure") is True:
                only_manifest_failure_count += 1
        try:
            rehearsal_case_count = int(validator_payload.get("case_count"))
        except (TypeError, ValueError):
            rehearsal_case_count = -1
        rehearsal_ready = (
            validator_payload.get("status")
            == "final_driver_full_schedule_validator_rehearsal_ready_not_final_runs"
            and validator_payload.get("scope")
            == "final_driver_full_schedule_validator_rehearsal_only_not_final_promotion"
            and rehearsal_case_count == 9
            and int(
                validator_payload.get("only_manifest_status_failure_count", 0) or 0
            )
            == 9
            and validation_error_count == 0
            and int(validator_payload.get("final_run_validated_count", -1)) == 0
            and validator_payload.get("paper_target_and_convergence_gates_mocked_ready")
            is True
            and case_status_counts.get(
                "final_driver_full_schedule_validator_rehearsal_ready_not_final_run",
                0,
            )
            == 9
            and expected_failure_reason_count == 9
            and only_manifest_failure_count == 9
        )
        output.append(
            metric(
                "deliverable.final_driver_full_schedule_validator_rehearsal",
                bool_status(rehearsal_ready),
                {
                    "status": validator_payload.get("status"),
                    "scope": validator_payload.get("scope"),
                    "case_count": rehearsal_case_count,
                    "only_manifest_status_failure_count": validator_payload.get(
                        "only_manifest_status_failure_count"
                    ),
                    "missing_file_error_count": validator_payload.get(
                        "missing_file_error_count"
                    ),
                    "schema_error_count": validator_payload.get("schema_error_count"),
                    "certification_error_count": validator_payload.get(
                        "certification_error_count"
                    ),
                    "seed_schedule_error_count": validator_payload.get(
                        "seed_schedule_error_count"
                    ),
                    "seed_schedule_output_error_count": validator_payload.get(
                        "seed_schedule_output_error_count"
                    ),
                    "final_run_validated_count": validator_payload.get(
                        "final_run_validated_count"
                    ),
                    "paper_target_and_convergence_gates_mocked_ready": (
                        validator_payload.get(
                            "paper_target_and_convergence_gates_mocked_ready"
                        )
                    ),
                    "case_status_counts": case_status_counts,
                    "expected_failure_reason": expected_reason,
                    "expected_failure_reason_count": expected_failure_reason_count,
                    "only_manifest_failure_count": only_manifest_failure_count,
                },
                "final-driver full-schedule final-validator rehearsal",
                (
                    "The real final-run validator should find no artifact, "
                    "schema, same-setup certificate, or seed-schedule errors "
                    "in the final-driver full-schedule package; each package "
                    "should fail only because it is deliberately not marked "
                    "passed."
                ),
                args.final_driver_full_schedule_validator_rehearsal_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.final_driver_full_schedule_validator_rehearsal",
                "missing",
                "missing",
                "cases/gourbin_2024/final_solver_execution_scaffold/ram_light_combined_particle_grid_binding_pilot/final_driver_full_schedule_output_package_rehearsal/final_driver_full_schedule_validator_rehearsal_summary.json",
                "The final-driver full-schedule validator rehearsal summary is missing.",
                args.final_driver_full_schedule_validator_rehearsal_json,
            )
        )

    if args.current_same_setup_cert_json.exists():
        certificate = load_json(args.current_same_setup_cert_json)
        failed_checks = certificate.get("failed_required_checks", [])
        current_cert_ok = (
            certificate.get("geometry_and_source_setup_ok") is False
            and certificate.get("self_quenching_assessment_ready") is False
            and certificate.get("full_electron_photon_assessment_ready") is False
            and len(failed_checks) >= 8
        )
        output.append(
            metric(
                "deliverable.current_warpx_same_setup_certificate",
                bool_status(current_cert_ok),
                {
                    "geometry_and_source_setup_ok": certificate.get(
                        "geometry_and_source_setup_ok"
                    ),
                    "self_quenching_assessment_ready": certificate.get(
                        "self_quenching_assessment_ready"
                    ),
                    "full_electron_photon_assessment_ready": certificate.get(
                        "full_electron_photon_assessment_ready"
                    ),
                    "failed_required_checks": failed_checks,
                },
                "machine-checkable certificate showing current 1 km deck is not the Gourbin same setup",
                (
                    "The current WarpX sanity deck should be assessed independently "
                    "and explicitly rejected as a same-setup self-quenching test."
                ),
                args.current_same_setup_cert_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.current_warpx_same_setup_certificate",
                "fail",
                "missing",
                "results/gourbin_2024/same_setup_certification/current_1km_whole_field.json",
                "The current WarpX sanity deck needs a same-setup certification artifact.",
                args.current_same_setup_cert_json,
            )
        )

    if args.research_solver_requirements_json.exists():
        requirements = load_json(args.research_solver_requirements_json)
        policy = requirements.get("macro_particle_policy", {})
        legacy = requirements.get("legacy_table_policy", {})
        components = requirements.get("components", [])
        blocking = requirements.get("blocking_gaps", [])
        required_policy_flags = [
            "electron_records_are_macro_particles",
            "single_real_electron_records_disallowed",
            "all_counts_for_comparison_are_weighted_physical_counts",
            "high_energy_electron_diagnostics_are_weighted",
            "photon_diagnostics_are_weighted",
            "macro_particle_counts_reported_separately",
            "charge_current_and_density_deposition_use_weights",
            "field_quenching_uses_weighted_low_energy_density",
            "low_energy_electrons_are_grid_density_not_tracked_real_particles",
        ]
        policy_ok = (
            requirements.get("macro_particle_policy_ok") is True
            and all(policy.get(key) is True for key in required_policy_flags)
            and int(policy.get("local_pilot_max_active_electron_macro_particles", 0) or 0)
            <= 10_000
            and int(policy.get("local_pilot_max_active_photon_macro_particles", 0) or 0)
            <= 10_000
        )
        legacy_ok = legacy.get("legacy_cross_sections_disallowed_for_final") is True
        ledger_ok = (
            policy_ok
            and legacy_ok
            and len(components) >= 20
            and "research_solver_ready" in requirements
            and "solver_prerequisites_ready" in requirements
            and (
                requirements.get("research_solver_ready") is True
                or len(blocking) > 0
            )
        )
        output.append(
            metric(
                "deliverable.research_solver_requirements_manifest",
                bool_status(ledger_ok),
                {
                    "research_solver_ready": requirements.get(
                        "research_solver_ready"
                    ),
                    "solver_prerequisites_ready": requirements.get(
                        "solver_prerequisites_ready"
                    ),
                    "components": len(components),
                    "blocking_gaps": len(blocking),
                    "solver_prerequisite_gaps": len(
                        requirements.get("solver_prerequisite_gaps", [])
                    ),
                    "macro_particle_policy_ok": policy_ok,
                    "legacy_cross_sections_disallowed_for_final": legacy_ok,
                },
                "requirements ledger with weighted macro-particle policy and final-solver blocking gaps",
                "Final paper-run validation should be gated by a research-solver requirements ledger; solver prerequisites are tracked separately from the final nine-rate validation gate.",
                args.research_solver_requirements_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.research_solver_requirements_manifest",
                "fail",
                "missing",
                "runs_gourbin_2024/research_solver_requirements.json",
                "Final paper-run validation needs an explicit research-solver requirements ledger.",
                args.research_solver_requirements_json,
            )
        )

    snapshot_metadata = args.electron_snapshot_dir / "electron_population_snapshot_metadata.json"
    snapshot_npz = args.electron_snapshot_dir / "electron_population_snapshots.npz"
    snapshot_png = args.electron_snapshot_dir / "electron_population_snapshots_3x3.png"
    if snapshot_metadata.exists():
        snapshot = load_json(snapshot_metadata)
        snapshots = snapshot.get("snapshots", [])
        first = snapshots[0] if snapshots else {}
        last = snapshots[-1] if snapshots else {}
        final_macro = int(last.get("macro_high_energy_electrons", 0) or 0)
        first_weighted = float(first.get("weighted_high_energy_electrons_ge_1MeV", 0.0) or 0.0)
        final_weighted = float(last.get("weighted_high_energy_electrons_ge_1MeV", 0.0) or 0.0)
        ok = (
            len(snapshots) >= 9
            and snapshot_npz.exists()
            and snapshot_png.exists()
            and final_macro > 0
            and final_macro <= 10_000
            and final_weighted > first_weighted > 0.0
        )
        output.append(
            metric(
                "deliverable.electron_population_3x3_snapshots",
                bool_status(ok),
                {
                    "snapshots": len(snapshots),
                    "first_macro_electrons": first.get("macro_high_energy_electrons"),
                    "final_macro_electrons": last.get("macro_high_energy_electrons"),
                    "first_weighted_electrons": first.get(
                        "weighted_high_energy_electrons_ge_1MeV"
                    ),
                    "final_weighted_electrons": last.get(
                        "weighted_high_energy_electrons_ge_1MeV"
                    ),
                    "npz": snapshot_npz.exists(),
                    "png": snapshot_png.exists(),
                },
                "9 selected 2D time snapshots with weighted electron density arrays",
                "Electron-population evolution must keep weighted physical counts separate from tracked macro-particle counts.",
                snapshot_metadata,
            )
        )
        description = str(snapshot.get("description", "")).lower()
        weighted_values = [
            float(item.get("weighted_high_energy_electrons_ge_1MeV", 0.0) or 0.0)
            for item in snapshots
        ]
        macro_values = [
            int(item.get("macro_high_energy_electrons", 0) or 0)
            for item in snapshots
        ]
        final_weight_per_macro = (
            final_weighted / final_macro if final_macro > 0 and final_weighted > 0.0 else 0.0
        )
        weighting_ok = (
            len(snapshots) >= 9
            and "weighted" in description
            and "macro" in description
            and all(value > 0.0 for value in weighted_values)
            and all(value > 0 for value in macro_values)
            and final_macro <= 10_000
            and final_weighted > float(final_macro)
            and final_weight_per_macro > 1.0e6
        )
        output.append(
            metric(
                "deliverable.electron_snapshot_macro_weighting",
                bool_status(weighting_ok),
                {
                    "final_macro_electrons": final_macro,
                    "final_weighted_electrons": final_weighted,
                    "final_weight_per_macro": final_weight_per_macro,
                    "metadata_mentions_weighted": "weighted" in description,
                    "metadata_mentions_macro": "macro" in description,
                },
                "weighted physical electron population represented by <=10000 macro-particles",
                "The 2D electron-population diagnostic must show weighted physical populations, not one record per real electron.",
                snapshot_metadata,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.electron_population_3x3_snapshots",
                "fail",
                "missing",
                "electron_population_snapshot_metadata.json plus NPZ and 3x3 PNG",
                "Requested electron-population 2D time-slice diagnostic is missing.",
                snapshot_metadata,
            )
        )
        output.append(
            metric(
                "deliverable.electron_snapshot_macro_weighting",
                "fail",
                "missing",
                "weighted physical electron population represented by <=10000 macro-particles",
                "The 2D electron-population diagnostic must show weighted physical populations, not one record per real electron.",
                snapshot_metadata,
            )
        )

    swarm_scan = args.swarm_sensitivity_dir / "scan_summary.csv"
    swarm_metadata_path = args.swarm_sensitivity_dir / "swarm_coupling_metadata.json"
    if swarm_scan.exists() and swarm_metadata_path.exists() and args.swarm_consistency_json.exists():
        rows = sorted(load_csv(swarm_scan), key=lambda row: float(row["injection_rate_per_s"]))
        metadata = load_json(swarm_metadata_path)
        swarm_payload = load_json(args.swarm_consistency_json)
        values = swarm_payload.get("interpolated_swarm_values", {})
        cfg = metadata.get("config", {})
        observed_mobility = float(cfg.get("electron_mobility_m2_per_vs", 0.0) or 0.0)
        expected_mobility = float(values.get("mobility_m2_per_vs", 0.0) or 0.0)
        observed_attachment_time = float(cfg.get("attachment_time_s", 0.0) or 0.0)
        expected_attachment_frequency = float(values.get("attachment_frequency_s", 0.0) or 0.0)
        expected_attachment_time = (
            1.0 / expected_attachment_frequency
            if expected_attachment_frequency > 0.0
            else 0.0
        )
        expected_rates = [2.94 * 10.0**power for power in range(13, 22)]
        rates = [float(row["injection_rate_per_s"]) for row in rows]
        max_macro_electrons = max(
            float(row["macro_high_energy_electrons"]) for row in rows
        ) if rows else math.inf
        max_macro_photons = max(float(row["macro_photons"]) for row in rows) if rows else math.inf
        cap = float(cfg.get("max_active_electron_mps", math.inf))
        photon_cap = float(cfg.get("max_active_photon_mps", math.inf))
        semantics = str(metadata.get("macro_particle_semantics", "")).lower()
        ok = (
            len(rows) == len(expected_rates)
            and all(
                abs(observed - expected) <= 1.0e-12 * expected
                for observed, expected in zip(rates, expected_rates)
            )
            and expected_mobility > 0.0
            and abs(observed_mobility - expected_mobility) <= 1.0e-9 * expected_mobility
            and expected_attachment_time > 0.0
            and abs(observed_attachment_time - expected_attachment_time)
            <= 1.0e-9 * expected_attachment_time
            and cap <= 10_000
            and photon_cap <= 10_000
            and max_macro_electrons <= cap
            and max_macro_photons <= photon_cap
            and "macro" in semantics
            and "weighted" in semantics
        )
        output.append(
            metric(
                "deliverable.reduced_swarm_table_sensitivity",
                bool_status(ok),
                {
                    "rates": len(rows),
                    "mobility_m2_per_vs": observed_mobility,
                    "attachment_time_s": observed_attachment_time,
                    "max_macro_electrons": max_macro_electrons,
                    "max_macro_photons": max_macro_photons,
                },
                "9-rate capped reduced sensitivity using selected swarm mobility and attachment",
                "The selected Phelps/LXCat low-energy mobility and attachment values should be coupled into a reproducible reduced-model sensitivity run with weighted macro-particle counts.",
                swarm_metadata_path,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.reduced_swarm_table_sensitivity",
                "fail",
                {
                    "scan": swarm_scan.exists(),
                    "metadata": swarm_metadata_path.exists(),
                    "swarm_consistency": args.swarm_consistency_json.exists(),
                },
                "reduced_rz_phelps_swarm scan, metadata, and selected swarm table",
                "A reduced-model sensitivity run using selected swarm mobility and attachment is still required.",
                swarm_metadata_path,
            )
        )

    if args.run_manifest_json.exists():
        run_manifest = load_json(args.run_manifest_json)
        runs = run_manifest.get("runs", [])
        if args.final_validator_promotion_guard_json.exists():
            guard = load_json(args.final_validator_promotion_guard_json)
            guard_ready = (
                guard.get("status")
                == "final_validator_promotion_guard_ready_status_only_promotion_refused"
                and guard.get("scope")
                == "validation_guard_only_not_manifest_write_not_final_promotion"
                and guard.get("manifest_was_modified") is False
                and guard.get("writes_manifest") is False
                and guard.get("writes_final_solver_provenance") is False
                and guard.get("promotes_runs") is False
                and int(guard.get("run_count", 0) or 0) == 9
                and int(guard.get("status_only_manifest_pass_count", 0) or 0)
                == 9
                and int(
                    guard.get(
                        "validated_run_count_after_status_only_mutation", -1
                    )
                )
                == 0
                and int(
                    guard.get("failed_run_count_after_status_only_mutation", 0)
                    or 0
                )
                == 9
                and int(guard.get("provenance_blocked_case_count", 0) or 0) == 9
                and int(guard.get("physics_evidence_blocked_case_count", -1))
                in {0, 9}
                and guard.get("guard_ready") is True
            )
            output.append(
                metric(
                    "deliverable.final_validator_promotion_guard",
                    bool_status(guard_ready),
                    {
                        "status": guard.get("status"),
                        "run_count": guard.get("run_count"),
                        "status_only_manifest_pass_count": guard.get(
                            "status_only_manifest_pass_count"
                        ),
                        "validated_run_count_after_status_only_mutation": guard.get(
                            "validated_run_count_after_status_only_mutation"
                        ),
                        "failed_run_count_after_status_only_mutation": guard.get(
                            "failed_run_count_after_status_only_mutation"
                        ),
                        "provenance_blocked_case_count": guard.get(
                            "provenance_blocked_case_count"
                        ),
                        "physics_evidence_blocked_case_count": guard.get(
                            "physics_evidence_blocked_case_count"
                        ),
                    },
                    "status-only manifest promotion is refused",
                    (
                        "The final validator must still reject all nine cases "
                        "when manifest status is changed to passed in memory but "
                        "required final-solver provenance is absent."
                    ),
                    args.final_validator_promotion_guard_json,
                )
            )
        else:
            output.append(
                metric(
                    "deliverable.final_validator_promotion_guard",
                    "missing",
                    "missing",
                    "status-only manifest promotion guard",
                    "The final validator promotion guard artifact is missing.",
                    args.final_validator_promotion_guard_json,
                )
            )
        if args.definition_of_done_audit_json.exists():
            dod = load_json(args.definition_of_done_audit_json)
            remaining = set(dod.get("remaining_completion_blockers", []))
            dod_audit_ready = (
                dod.get("status") == "definition_of_done_not_met_final_runs_missing"
                and dod.get("scope") == "definition_of_done_audit_only_not_final_promotion"
                and int(dod.get("item_count", 0) or 0) == 8
                and int(dod.get("satisfied_item_count", 0) or 0) == 3
                and int(dod.get("partial_item_count", 0) or 0) == 3
                and int(dod.get("unsatisfied_item_count", 0) or 0) == 2
                and int(dod.get("final_validated_run_count", -1)) == 0
                and int(dod.get("final_run_count", 0) or 0) == 9
                and dod.get("definition_of_done_complete") is False
                and dod.get("launch_allowed") is False
                and dod.get("would_start_warpx") is False
                and dod.get("would_allocate_simulation_arrays") is False
                and dod.get("would_write_final_solver_provenance") is False
                and dod.get("would_promote_manifest") is False
                and "full_injection_rate_scan_reproduces_figures_1_to_4"
                in remaining
                and "macro_particle_weight_convergence_not_artifact" in remaining
            )
            output.append(
                metric(
                    "deliverable.definition_of_done_audit",
                    bool_status(dod_audit_ready),
                    {
                        "status": dod.get("status"),
                        "item_count": dod.get("item_count"),
                        "satisfied_item_count": dod.get("satisfied_item_count"),
                        "partial_item_count": dod.get("partial_item_count"),
                        "unsatisfied_item_count": dod.get("unsatisfied_item_count"),
                        "final_validated_run_count": dod.get(
                            "final_validated_run_count"
                        ),
                        "remaining_completion_blockers": dod.get(
                            "remaining_completion_blockers"
                        ),
                    },
                    "strict Definition-of-Done audit remains not complete until final runs exist",
                    (
                        "The report should expose the plan's Definition of Done "
                        "as a strict evidence audit, while preserving the fact "
                        "that final paper runs are still missing."
                    ),
                    args.definition_of_done_audit_json,
                )
            )
        else:
            output.append(
                metric(
                    "deliverable.definition_of_done_audit",
                    "missing",
                    "missing",
                    "strict Definition-of-Done audit artifact",
                    "The Definition-of-Done audit artifact is missing.",
                    args.definition_of_done_audit_json,
                )
            )
        if args.definition_of_done_gap_ledger_json.exists():
            gap_ledger = load_json(args.definition_of_done_gap_ledger_json)
            open_gap_items = set(gap_ledger.get("open_gap_item_ids", []))
            gap_rows = gap_ledger.get("rows", [])
            gap_ledger_ready = (
                gap_ledger.get("status")
                == "definition_of_done_evidence_gaps_ready_final_runs_missing"
                and gap_ledger.get("scope")
                == "definition_of_done_evidence_gap_ledger_only_not_final_promotion"
                and int(gap_ledger.get("item_count", 0) or 0) == 8
                and int(gap_ledger.get("closed_gap_count", 0) or 0) == 3
                and int(gap_ledger.get("open_gap_count", 0) or 0) == 5
                and int(gap_ledger.get("final_validated_run_count", -1)) == 0
                and int(gap_ledger.get("final_run_count", 0) or 0) == 9
                and int(gap_ledger.get("prelaunch_blocker_count", 0) or 0) == 2
                and int(
                    gap_ledger.get("runtime_binding_evidence_blocker_count", 0)
                    or 0
                )
                == 6
                and int(gap_ledger.get("postrun_promotion_blocker_count", 0) or 0)
                == 2
                and gap_ledger.get("definition_of_done_complete") is False
                and gap_ledger.get("final_particle_grid_bound") is False
                and gap_ledger.get("resource_admission_allowed") is False
                and gap_ledger.get("dispatch_target_callable_now") is False
                and gap_ledger.get("launch_allowed") is False
                and gap_ledger.get("would_start_warpx") is False
                and gap_ledger.get("would_allocate_simulation_arrays") is False
                and gap_ledger.get("would_write_final_solver_provenance") is False
                and gap_ledger.get("would_promote_manifest") is False
                and len(gap_rows) == 8
                and all(
                    row.get("gap_status") == "closed_by_current_evidence"
                    for row in gap_rows
                    if row.get("item_id")
                    in {
                        "source_data_extracted_and_replotted",
                        "analytic_self_quench_saturation_scale",
                        "final_report_classifies_reproduced_and_out_of_scope_claims",
                    }
                )
                and "full_injection_rate_scan_reproduces_figures_1_to_4"
                in open_gap_items
                and "macro_particle_weight_convergence_not_artifact" in open_gap_items
            )
            output.append(
                metric(
                    "deliverable.definition_of_done_gap_ledger",
                    bool_status(gap_ledger_ready),
                    {
                        "status": gap_ledger.get("status"),
                        "item_count": gap_ledger.get("item_count"),
                        "closed_gap_count": gap_ledger.get("closed_gap_count"),
                        "open_gap_count": gap_ledger.get("open_gap_count"),
                        "final_validated_run_count": gap_ledger.get(
                            "final_validated_run_count"
                        ),
                        "prelaunch_blocker_count": gap_ledger.get(
                            "prelaunch_blocker_count"
                        ),
                        "runtime_binding_evidence_blocker_count": gap_ledger.get(
                            "runtime_binding_evidence_blocker_count"
                        ),
                        "postrun_promotion_blocker_count": gap_ledger.get(
                            "postrun_promotion_blocker_count"
                        ),
                        "open_gap_item_ids": gap_ledger.get("open_gap_item_ids"),
                    },
                    "read-only Definition-of-Done evidence gaps remain tied to final-run blockers",
                    (
                        "The report should expose exactly which final-run "
                        "evidence is still missing for each incomplete "
                        "Definition-of-Done item without enabling launch or "
                        "promotion."
                    ),
                    args.definition_of_done_gap_ledger_json,
                )
            )
        else:
            output.append(
                metric(
                    "deliverable.definition_of_done_gap_ledger",
                    "missing",
                    "missing",
                    "Definition-of-Done evidence-gap ledger",
                    "The Definition-of-Done evidence-gap ledger artifact is missing.",
                    args.definition_of_done_gap_ledger_json,
                )
            )
        run_validation: dict[str, Any] = {}
        validation_runs: list[dict[str, Any]] = []
        if args.run_validation_json.exists():
            run_validation = load_json(args.run_validation_json)
            validation_runs = run_validation.get("runs", [])
            candidate_clean = [
                run
                for run in validation_runs
                if str(run.get("manifest_validation_status"))
                == "candidate_generated"
                and not run.get("missing_files")
                and not run.get("schema_errors")
            ]
            output.append(
                metric(
                    "deliverable.final_run_validation_report",
                    bool_status(
                        int(run_validation.get("run_count", 0) or 0) == 9
                        and len(validation_runs) == 9
                    ),
                    {
                        "run_count": run_validation.get("run_count"),
                        "validated_run_count": run_validation.get(
                            "validated_run_count"
                        ),
                        "failed_run_count": run_validation.get("failed_run_count"),
                    },
                    "concrete validator report for all 9 final paper runs",
                    "Final paper runs should be promoted only through a concrete output/schema validator, not by manifest intent alone.",
                    args.run_validation_json,
                )
            )
            output.append(
                metric(
                    "deliverable.validated_nine_rate_paper_runs",
                    bool_status(
                        run_validation.get("status") == "pass"
                        and int(run_validation.get("run_count", 0) or 0) == 9
                        and int(run_validation.get("validated_run_count", 0) or 0)
                        == 9
                        and int(run_validation.get("failed_run_count", 0) or 0)
                        == 0
                        and all(
                            run.get("validation_status") == "passed"
                            for run in validation_runs
                        )
                    ),
                    {
                        "status": run_validation.get("status"),
                        "run_count": run_validation.get("run_count"),
                        "validated_run_count": run_validation.get(
                            "validated_run_count"
                        ),
                        "failed_run_count": run_validation.get("failed_run_count"),
                        "failed_cases": [
                            run.get("case_id", "missing")
                            for run in validation_runs
                            if run.get("validation_status") != "passed"
                        ],
                    },
                    "all 9 final paper runs pass validation",
                    (
                        "The reproduction is incomplete until every paper "
                        "injection-rate case is promoted through the strict "
                        "final-run validator."
                    ),
                    args.run_validation_json,
                )
            )
            output.append(
                metric(
                    "deliverable.final_run_candidate_packages",
                    bool_status(len(candidate_clean) == 9),
                    {
                        "candidate_runs": len(candidate_clean),
                        "total_runs": len(validation_runs),
                        "all_missing_file_counts_zero": all(
                            not run.get("missing_files") for run in validation_runs
                        ),
                        "all_schema_error_counts_zero": all(
                            not run.get("schema_errors") for run in validation_runs
                        ),
                    },
                    "9 candidate final-run packages with required files and schemas",
                    (
                        "Candidate final-run directories should contain the "
                        "strict output files and schemas before any run is "
                        "eligible for research-solver promotion."
                    ),
                    args.run_validation_json,
                )
            )
            certification_gate_enforced = (
                run_manifest.get("validation_policy", {}).get(
                    "same_setup_certification_required"
                )
                is True
                and run_manifest.get("validation_policy", {}).get(
                    "same_setup_certification_must_pass_full_assessment"
                )
                is True
                and all(
                    run.get("same_setup_certification_path")
                    and run.get("same_setup_certification_required") is True
                    for run in runs
                )
                and all(
                    "same_setup_certification_path" in run
                    and "same_setup_certification_errors" in run
                    for run in validation_runs
                )
            )
            missing_cert_count = sum(
                1
                for run in validation_runs
                if "same-setup certification file is missing"
                in run.get("same_setup_certification_errors", [])
            )
            output.append(
                metric(
                    "deliverable.final_run_same_setup_certification_gate",
                    bool_status(certification_gate_enforced),
                    {
                        "manifest_policy_requires_certificate": run_manifest.get(
                            "validation_policy", {}
                        ).get("same_setup_certification_required"),
                        "manifest_policy_requires_full_assessment": run_manifest.get(
                            "validation_policy", {}
                        ).get("same_setup_certification_must_pass_full_assessment"),
                        "runs_with_certification_path": sum(
                            1
                            for run in runs
                            if run.get("same_setup_certification_path")
                        ),
                        "validation_runs_with_certification_checks": sum(
                            1
                            for run in validation_runs
                            if "same_setup_certification_errors" in run
                        ),
                        "validation_runs_with_nonempty_certification_errors": sum(
                            1
                            for run in validation_runs
                            if run.get("same_setup_certification_errors")
                        ),
                        "missing_certification_files": missing_cert_count,
                    },
                    "final-run validator enforces per-case same-setup certificates",
                    (
                        "Final paper runs must carry a same-setup certificate "
                        "before outputs can be promoted as independent assessment evidence."
                    ),
                    args.run_validation_json,
                )
            )
            if args.candidate_cert_summary_json.exists():
                cert_summary = load_json(args.candidate_cert_summary_json)
                certificate_count = int(
                    cert_summary.get("certificate_count", 0) or 0
                )
                certificates_ok = (
                    certificate_count == 9
                    and cert_summary.get("all_geometry_and_source_setup_ok") is True
                    and cert_summary.get("all_self_quenching_assessment_ready")
                    is True
                    and cert_summary.get(
                        "all_full_electron_photon_assessment_ready"
                    )
                    is True
                    and int(cert_summary.get("final_run_validated_count", 0) or 0)
                    == 0
                )
                output.append(
                    metric(
                        "deliverable.final_run_candidate_same_setup_certificates",
                        bool_status(certificates_ok),
                        {
                            "certificate_count": certificate_count,
                            "all_geometry_and_source_setup_ok": cert_summary.get(
                                "all_geometry_and_source_setup_ok"
                            ),
                            "all_self_quenching_assessment_ready": cert_summary.get(
                                "all_self_quenching_assessment_ready"
                            ),
                            "all_full_electron_photon_assessment_ready": cert_summary.get(
                                "all_full_electron_photon_assessment_ready"
                            ),
                            "final_run_validated_count": cert_summary.get(
                                "final_run_validated_count"
                            ),
                        },
                        "9 non-promoting candidate same-setup readiness certificates",
                        (
                            "Candidate run packages should prove fixed setup, "
                            "weighted seed source, macro-particle policy, "
                            "low-energy field feedback diagnostics, and photon "
                            "diagnostic readiness without claiming final validation."
                        ),
                        args.candidate_cert_summary_json,
                    )
                )
            else:
                output.append(
                    metric(
                        "deliverable.final_run_candidate_same_setup_certificates",
                        "fail",
                        "missing",
                        "runs_gourbin_2024/candidate_same_setup_certification_summary.json",
                        "Candidate same-setup readiness certificates are missing.",
                        args.candidate_cert_summary_json,
                    )
                )
            seed_schedule_gate_enforced = (
                run_manifest.get("validation_policy", {}).get(
                    "weighted_seed_schedule_required"
                )
                is True
                and run_manifest.get("validation_policy", {}).get(
                    "seed_schedule_must_match_case"
                )
                is True
                and all(
                    run.get("seed_schedule_required") is True
                    and run.get("seed_schedule_manifest_path")
                    and run.get("seed_schedule_path")
                    for run in runs
                )
                and all(
                    "seed_schedule_errors" in run
                    and "seed_schedule_output_errors" in run
                    and "seed_schedule_path" in run
                    and "seed_schedule_manifest_path" in run
                    for run in validation_runs
                )
                and all(not run.get("seed_schedule_errors") for run in validation_runs)
                and all(
                    not run.get("seed_schedule_output_errors")
                    for run in validation_runs
                )
            )
            output.append(
                metric(
                    "deliverable.final_run_seed_schedule_gate",
                    bool_status(seed_schedule_gate_enforced),
                    {
                        "manifest_policy_requires_seed_schedule": run_manifest.get(
                            "validation_policy", {}
                        ).get("weighted_seed_schedule_required"),
                        "manifest_policy_requires_case_match": run_manifest.get(
                            "validation_policy", {}
                        ).get("seed_schedule_must_match_case"),
                        "runs_with_seed_schedule_path": sum(
                            1 for run in runs if run.get("seed_schedule_path")
                        ),
                        "validation_runs_with_seed_schedule_checks": sum(
                            1
                            for run in validation_runs
                            if "seed_schedule_errors" in run
                        ),
                        "runs_with_nonempty_seed_schedule_errors": sum(
                            1
                            for run in validation_runs
                            if run.get("seed_schedule_errors")
                        ),
                        "validation_runs_with_seed_schedule_output_checks": sum(
                            1
                            for run in validation_runs
                            if "seed_schedule_output_errors" in run
                        ),
                        "runs_with_nonempty_seed_schedule_output_errors": sum(
                            1
                            for run in validation_runs
                            if run.get("seed_schedule_output_errors")
                        ),
                    },
                    "final-run validator enforces fixed weighted seed schedules",
                    (
                        "Final paper runs must use the predeclared per-case "
                        "weighted macro-electron source schedule before their "
                        "outputs can be used as independent assessment evidence."
                    ),
                    args.run_validation_json,
                )
            )
            if args.candidate_outcome_classification_json.exists():
                classification = load_json(args.candidate_outcome_classification_json)
                class_counts = classification.get("class_counts", {})
                candidate_class_counts = classification.get("candidate_class_counts", {})
                effects = classification.get("effects", [])
                classification_ok = (
                    classification.get("classification_scope")
                    == "post_run_candidate_interpretation_not_promotion"
                    and classification.get("final_claim_decision_class")
                    == "not_evaluable"
                    and len(effects) >= 8
                    and int(class_counts.get("not_evaluable", 0) or 0)
                    == len(effects)
                    and int(candidate_class_counts.get("same_effect_emerges", 0) or 0)
                    >= 1
                    and int(
                        candidate_class_counts.get("same_effect_shifted_scale", 0)
                        or 0
                    )
                    >= 1
                    and int(candidate_class_counts.get("not_evaluable", 0) or 0)
                    >= 1
                    and classification.get("final_evidence_gate", {}).get(
                        "final_runs_validated"
                    )
                    is False
                    and classification.get("final_evidence_gate", {}).get(
                        "candidate_effects_are_final_claims"
                    )
                    is False
                    and all(
                        effect.get("decision_class") == "not_evaluable"
                        for effect in effects
                    )
                    and all(
                        effect.get("candidate_effect_decision_class")
                        in {
                            "same_effect_emerges",
                            "same_effect_shifted_scale",
                            "effect_absent",
                            "not_evaluable",
                        }
                        for effect in effects
                    )
                    and "weighted_*" in classification.get(
                        "macro_particle_semantics", ""
                    )
                )
                transition = next(
                    (
                        effect
                        for effect in effects
                        if effect.get("effect") == "low_energy_density_transition"
                    ),
                    {},
                )
                output.append(
                    metric(
                        "deliverable.independent_outcome_classification",
                        bool_status(classification_ok),
                        {
                            "final_claim_decision_class": classification.get(
                                "final_claim_decision_class"
                            ),
                            "class_counts": class_counts,
                            "candidate_class_counts": candidate_class_counts,
                            "final_evidence_gate": classification.get(
                                "final_evidence_gate"
                            ),
                            "effect_count": len(effects),
                            "transition_decision": transition.get(
                                "decision_class"
                            ),
                            "transition_candidate_decision": transition.get(
                                "candidate_effect_decision_class"
                            ),
                            "transition_diagnosis": transition.get("diagnosis"),
                        },
                        "post-run independent outcome classification without promotion",
                        (
                            "Candidate outputs should be interpreted with the "
                            "predeclared decision classes while separating "
                            "candidate/provisional effect labels from final-safe "
                            "decision classes and preserving weighted "
                            "macro-particle semantics."
                        ),
                        args.candidate_outcome_classification_json,
                    )
                )
            else:
                output.append(
                    metric(
                        "deliverable.independent_outcome_classification",
                        "fail",
                        "missing",
                        "runs_gourbin_2024/independent_outcome_classification.json",
                        "The current candidate needs a post-run decision-class interpretation artifact.",
                        args.candidate_outcome_classification_json,
                    )
                )
            if args.transition_source_sensitivity_json.exists():
                sensitivity = load_json(args.transition_source_sensitivity_json)
                summary_rows = sensitivity.get("summary", [])
                baseline = next(
                    (
                        row
                        for row in summary_rows
                        if abs(float(row.get("source_factor", 0.0)) - 1.0)
                        < 1.0e-12
                    ),
                    {},
                )
                best_transition = min(
                    summary_rows,
                    key=lambda row: (
                        float(row.get("transition_decade_error", math.inf)),
                        float(row.get("figure2_max_density_factor", math.inf)),
                    ),
                ) if summary_rows else {}
                screen_ok = (
                    sensitivity.get("status") == "sensitivity_only_not_final_promotion"
                    and len(summary_rows) >= 4
                    and len(sensitivity.get("rates_per_s", [])) == 9
                    and float(
                        best_transition.get("transition_decade_error", math.inf)
                    )
                    < float(baseline.get("transition_decade_error", math.inf))
                    and int(best_transition.get("max_macro_electrons", 10_001))
                    <= 10_000
                    and int(best_transition.get("max_macro_photons", 10_001))
                    <= 10_000
                )
                output.append(
                    metric(
                        "sensitivity.transition_source_strength_screen",
                        bool_status(screen_ok),
                        {
                            "status": sensitivity.get("status"),
                            "source_factors": sensitivity.get("source_factors"),
                            "rates": len(sensitivity.get("rates_per_s", [])),
                            "baseline_transition_decade_error": baseline.get(
                                "transition_decade_error"
                            ),
                            "best_transition_source_factor": best_transition.get(
                                "source_factor"
                            ),
                            "best_transition_decade_error": best_transition.get(
                                "transition_decade_error"
                            ),
                            "best_transition_figure2_density_factor": best_transition.get(
                                "figure2_max_density_factor"
                            ),
                            "best_transition_figure3_electron_worst_factor": best_transition.get(
                                "figure3_electron_worst_factor"
                            ),
                            "best_transition_figure3_photon_worst_factor": best_transition.get(
                                "figure3_photon_worst_factor"
                            ),
                            "best_transition_max_macro_electrons": best_transition.get(
                                "max_macro_electrons"
                            ),
                            "best_transition_max_macro_photons": best_transition.get(
                                "max_macro_photons"
                            ),
                        },
                        "low-energy source-strength sensitivity around current candidate",
                        (
                            "A bounded sensitivity screen should test whether the "
                            "transition-rate mismatch is a small low-energy "
                            "source-strength displacement without promoting the "
                            "candidate or hiding Figure 3/convergence failures."
                        ),
                        args.transition_source_sensitivity_json,
                    )
                )
            else:
                output.append(
                    metric(
                        "sensitivity.transition_source_strength_screen",
                        "fail",
                        "missing",
                        "results/gourbin_2024/reduced_rz_transition_source_sensitivity/transition_source_sensitivity_summary.json",
                        "A transition-focused low-energy source sensitivity screen is missing.",
                        args.transition_source_sensitivity_json,
                    )
                )
            promotion_gate = run_validation.get("paper_promotion_gate", {})
            output.append(
                metric(
                    "deliverable.final_run_paper_promotion_gate",
                    bool_status(
                        promotion_gate.get("paper_target_gate_ready") is True
                        and promotion_gate.get("convergence_gate_ready") is True
                    ),
                    {
                        "paper_target_gate_ready": promotion_gate.get(
                            "paper_target_gate_ready"
                        ),
                        "target_failed_metric_ids": promotion_gate.get(
                            "target_failed_metric_ids", []
                        ),
                        "convergence_gate_ready": promotion_gate.get(
                            "convergence_gate_ready"
                        ),
                        "convergence_failed_metric_ids": promotion_gate.get(
                            "convergence_failed_metric_ids", []
                        ),
                    },
                    "paper target and convergence gates ready",
                    (
                        "Final paper runs should only be promoted after the "
                        "weighted macro-particle outputs match extracted "
                        "paper targets and pass convergence tolerances."
                    ),
                    args.run_validation_json,
                )
            )
            if args.final_promotion_readiness_audit_json.exists():
                promotion_audit = load_json(
                    args.final_promotion_readiness_audit_json
                )
                cases = promotion_audit.get("cases", [])
                case_count = int(promotion_audit.get("case_count", 0) or 0)
                artifact_ready_count = int(
                    promotion_audit.get("artifact_contract_ready_count", 0) or 0
                )
                final_physics_ready_count = int(
                    promotion_audit.get("final_physics_evidence_ready_count", -1)
                )
                final_physics_missing_count = int(
                    promotion_audit.get("final_physics_evidence_missing_count", 0)
                    or 0
                )
                final_physics_state_ok = (
                    case_count == 9
                    and final_physics_ready_count in {0, case_count}
                    and final_physics_ready_count + final_physics_missing_count
                    == case_count
                )
                provenance_ready_count = int(
                    promotion_audit.get("final_solver_provenance_ready_count", -1)
                )
                manifest_not_passed_count = int(
                    promotion_audit.get("manifest_status_not_passed_count", 0) or 0
                )
                only_expected_count = int(
                    promotion_audit.get("only_expected_blocker_count", 0) or 0
                )
                audit_ready = (
                    promotion_audit.get("status")
                    in {
                        "final_promotion_readiness_audit_ready_final_solver_provenance_missing",
                        "final_promotion_readiness_audit_ready_final_solver_provenance_and_physics_evidence_missing",
                    }
                    and promotion_audit.get("scope")
                    == "final_promotion_readiness_audit_only_not_final_promotion"
                    and case_count == 9
                    and artifact_ready_count == 9
                    and final_physics_state_ok
                    and provenance_ready_count == 0
                    and manifest_not_passed_count == 9
                    and only_expected_count == 9
                    and promotion_audit.get("solver_prerequisites_ready") is True
                    and promotion_audit.get("paper_target_gate_ready") is True
                    and promotion_audit.get("convergence_gate_ready") is True
                    and promotion_audit.get(
                        "final_solver_provenance_validation_status"
                    )
                    == "final_solver_provenance_validation_ready_missing_final_solver_evidence"
                    and promotion_audit.get(
                        "final_solver_provenance_validation_contract_ready"
                    )
                    is True
                    and promotion_audit.get("auto_promotion_allowed") is False
                    and not promotion_audit.get("nonexpected_blocker_cases")
                    and all(
                        case.get("artifact_contract_ready") is True
                        for case in cases
                    )
                    and all(
                        case.get("final_physics_evidence_ready")
                        is (final_physics_ready_count == case_count)
                        for case in cases
                    )
                    and all(
                        case.get("final_solver_provenance_ready") is False
                        for case in cases
                    )
                    and all(
                        case.get("only_expected_blockers") is True
                        for case in cases
                    )
                    and all(case.get("can_promote_now") is False for case in cases)
                )
                output.append(
                    metric(
                        "deliverable.final_promotion_readiness_audit",
                        bool_status(audit_ready),
                        {
                            "status": promotion_audit.get("status"),
                            "case_count": case_count,
                            "artifact_contract_ready_count": artifact_ready_count,
                            "final_physics_evidence_ready_count": final_physics_ready_count,
                            "final_physics_evidence_missing_count": final_physics_missing_count,
                            "final_solver_provenance_ready_count": provenance_ready_count,
                            "manifest_status_not_passed_count": manifest_not_passed_count,
                            "only_expected_blocker_count": only_expected_count,
                            "solver_prerequisites_ready": promotion_audit.get(
                                "solver_prerequisites_ready"
                            ),
                            "paper_target_gate_ready": promotion_audit.get(
                                "paper_target_gate_ready"
                            ),
                            "convergence_gate_ready": promotion_audit.get(
                                "convergence_gate_ready"
                            ),
                            "final_solver_provenance_validation_status": promotion_audit.get(
                                "final_solver_provenance_validation_status"
                            ),
                            "final_solver_provenance_validation_contract_ready": promotion_audit.get(
                                "final_solver_provenance_validation_contract_ready"
                            ),
                            "auto_promotion_allowed": promotion_audit.get(
                                "auto_promotion_allowed"
                            ),
                            "expected_blockers": promotion_audit.get(
                                "expected_blockers", []
                            ),
                        },
                        "final promotion readiness audit without status-only promotion",
                        (
                            "The promotion audit should show that all schema and "
                            "certificate gates are clean while final promotion remains "
                            "blocked by missing final physics evidence, missing "
                            "final-solver provenance, and non-passed manifest status."
                        ),
                        args.final_promotion_readiness_audit_json,
                    )
                )
            else:
                output.append(
                    metric(
                        "deliverable.final_promotion_readiness_audit",
                        "missing",
                        "missing",
                        "runs_gourbin_2024/final_promotion_readiness_audit.json",
                        "The final promotion readiness audit is missing.",
                        args.final_promotion_readiness_audit_json,
                    )
                )
            complete = [
                run
                for run in validation_runs
                if run.get("validation_status") == "passed"
            ]
        else:
            complete = [
                run
                for run in runs
                if run.get("validation_status") == "passed"
                and all(Path(path).exists() for path in run.get("required_output_paths", []))
            ]
            output.append(
                metric(
                    "deliverable.final_run_validation_report",
                    "fail",
                    "missing",
                    "runs_gourbin_2024/run_validation_report.json",
                    "Concrete final-run validation report is missing.",
                    args.run_validation_json,
                )
            )
        output.append(
            metric(
                "deliverable.validated_paper_runs",
                bool_status(len(complete) == 9),
                {
                    "validated_runs": len(complete),
                    "total_runs": len(validation_runs) if validation_runs else len(runs),
                    "validation_report": args.run_validation_json.exists(),
                },
                "9 validated final paper scan runs",
                "Final paper scan outputs must exist and pass validation for all injection rates.",
                args.run_validation_json if args.run_validation_json.exists() else args.run_manifest_json,
            )
        )
    else:
        output.append(
            metric(
                "deliverable.validated_paper_runs",
                "fail",
                "missing run manifest",
                "runs_gourbin_2024/run_manifest.json with 9 passed runs",
                "Final validated paper scan run outputs are still required.",
                args.run_manifest_json,
            )
        )
    return output


def source_data_metrics(args: argparse.Namespace, paper_targets: dict[str, Any]) -> list[Metric]:
    expected_source = paper_targets.get("source_data", {})
    expected_md5 = expected_source.get("expected_md5", {})
    expected_names = sorted(expected_md5)
    expected_doi = expected_source.get("figshare_doi", "10.6084/m9.figshare.24608922.v1")
    expected_api = expected_source.get(
        "figshare_article_api", "https://api.figshare.com/v2/articles/24608922"
    )

    output: list[Metric] = []

    if args.source_metadata_json.exists():
        metadata = load_json(args.source_metadata_json)
        files = metadata.get("files", [])
        names = sorted(file_info.get("name", "") for file_info in files)
        metadata_ok = (
            metadata.get("doi") == expected_doi
            and metadata.get("figshare_url") == expected_api
            and len(files) >= len(expected_names)
            and all(name in names for name in expected_names)
        )
        output.append(
            metric(
                "source.figshare_metadata_archived",
                bool_status(metadata_ok),
                {
                    "doi": metadata.get("doi"),
                    "files": len(files),
                    "license": metadata.get("license", {}).get("name"),
                },
                {
                    "doi": expected_doi,
                    "api": expected_api,
                    "files": expected_names,
                },
                "Figshare article metadata for the author source data should be archived locally.",
                args.source_metadata_json,
            )
        )
    else:
        output.append(
            metric(
                "source.figshare_metadata_archived",
                "missing",
                "missing",
                args.source_metadata_json,
                "Figshare source-data metadata is missing.",
                args.source_metadata_json,
            )
        )

    if args.download_manifest_json.exists():
        manifest = load_json(args.download_manifest_json)
        files = manifest.get("files", [])
        by_name = {file_info.get("name"): file_info for file_info in files}
        verified = [
            name
            for name in expected_names
            if by_name.get(name, {}).get("md5_ok") is True
            and by_name.get(name, {}).get("observed_md5") == expected_md5[name]
            and by_name.get(name, {}).get("figshare_md5") == expected_md5[name]
            and by_name.get(name, {}).get("known_md5_from_plan") == expected_md5[name]
        ]
        output.append(
            metric(
                "source.figure_file_hashes_verified",
                bool_status(len(verified) == len(expected_names) and len(expected_names) == 4),
                {
                    "expected_files": len(expected_names),
                    "manifest_files": len(files),
                    "verified_md5": len(verified),
                },
                "4 author .fig files with observed, Figshare, and plan MD5 agreement",
                "Downloaded author source figures should be hash-verified before extraction.",
                args.download_manifest_json,
            )
        )
    else:
        output.append(
            metric(
                "source.figure_file_hashes_verified",
                "missing",
                "missing",
                args.download_manifest_json,
                "Download manifest with source-data MD5 checks is missing.",
                args.download_manifest_json,
            )
        )

    figure_paths = [args.figure_files_dir / name for name in expected_names]
    available = [path for path in figure_paths if path.exists() and path.stat().st_size > 0]
    output.append(
        metric(
            "source.figure_files_available",
            bool_status(len(available) == len(expected_names) and len(expected_names) == 4),
            {
                "expected_files": len(expected_names),
                "available_files": len(available),
                "bytes": {path.name: path.stat().st_size for path in available},
            },
            "Figure1.fig through Figure4.fig present with nonzero size",
            "The author MATLAB figure files should be available for deterministic target extraction.",
            args.figure_files_dir,
        )
    )

    replot_paths = [
        args.target_replot_dir / "Figure1_first_image.png",
        args.target_replot_dir / "Figure1_lines.png",
        args.target_replot_dir / "Figure2_lines.png",
        args.target_replot_dir / "Figure3_lines.png",
        args.target_replot_dir / "Figure4_lines.png",
    ]
    existing_replots = [path for path in replot_paths if path.exists() and path.stat().st_size > 0]
    output.append(
        metric(
            "source.target_replots_available",
            bool_status(len(existing_replots) == len(replot_paths)),
            {
                "expected_replots": len(replot_paths),
                "available_replots": len(existing_replots),
            },
            "5 extracted-source target replot PNGs",
            "Extraction QA should include quick-look replots of the author source-data targets.",
            args.target_replot_dir,
        )
    )

    policy = paper_targets.get("macro_particle_policy", {})
    policy_ok = (
        policy.get("all_counts_for_comparison_are_weighted_physical_counts") is True
        and policy.get("low_energy_electrons_are_grid_density_not_tracked_real_particles") is True
        and float(policy.get("local_pilot_max_seed_macro_particles", 0.0) or 0.0) <= 10_000
        and float(policy.get("strongest_case_seed_weight_for_pilot", 0.0) or 0.0) > 0.0
    )
    output.append(
        metric(
            "policy.weighted_macro_particle_convention",
            bool_status(policy_ok),
            policy,
            "weighted physical counts carried by macro-particles; <=10000 local pilot MPs",
            "The reproduction policy must not interpret paper-scale electron counts as one computational particle per real electron.",
            args.paper_targets_json,
        )
    )

    return output


def source_target_metrics(targets: dict[str, Any], targets_path: Path) -> list[Metric]:
    figure3_status = targets.get("figure3_time_series", {}).get("status", "missing")
    figure1 = targets.get("figure1_density_map", {})
    figure1_image = figure1.get("image", {})
    figure1_lines = figure1.get("lines", [])
    figure1_ok = bool(figure1_image.get("c_shape")) and len(figure1_lines) > 0
    figure3_detail = (
        "Figure 3 electron/photon time-series targets are extracted from the MATLAB MCOS payload."
        if figure3_status == "extracted"
        else "Figure 3 time-series data still require extraction."
    )
    return [
        metric(
            "source.figure1_targets_extracted",
            bool_status(figure1_ok),
            {
                "image_shape": figure1_image.get("c_shape"),
                "lines": len(figure1_lines),
                "npz_path": figure1_image.get("npz_path"),
            },
            "Figure 1 density CData and overlay lines",
            "Figure 1 author density-map targets are extracted to machine-readable arrays and line traces.",
            targets_path,
        ),
        metric(
            "source.figure2_targets_extracted",
            bool_status(bool(targets.get("figure2_density_profiles"))),
            len(targets.get("figure2_density_profiles", [])),
            "9 injection-rate profiles",
            "Figure 2 author density profiles are extracted to machine-readable targets.",
            targets_path,
        ),
        metric(
            "source.figure4_targets_extracted",
            bool_status(bool(targets.get("figure4_final_counts"))),
            len(targets.get("figure4_final_counts", [])),
            "electron and photon final-count curves",
            "Figure 4 author final-count targets are extracted.",
            targets_path,
        ),
        metric(
            "source.figure3_targets_extracted",
            "pass" if figure3_status == "extracted" else "missing",
            figure3_status,
            "extracted",
            figure3_detail,
            targets_path,
        ),
    ]


def analytic_metrics(analytic: dict[str, Any], analytic_path: Path) -> list[Metric]:
    return [
        metric(
            "analytic.field_for_eta_0p25",
            factor_status(float(analytic["electric_field_v_per_m"]), 4.0e5, factor=1.001),
            float(analytic["electric_field_v_per_m"]),
            4.0e5,
            "For eta=0.25, 16 eta kV/cm should equal 400 kV/m.",
            analytic_path,
            ratio(float(analytic["electric_field_v_per_m"]), 4.0e5),
        ),
        metric(
            "analytic.saturation_density",
            factor_status(float(analytic["n_saturation_m3"]), 1.0e15, factor=1.001),
            float(analytic["n_saturation_m3"]),
            1.0e15,
            "Analytic calculator should retain the paper's low-energy saturation scale.",
            analytic_path,
            ratio(float(analytic["n_saturation_m3"]), 1.0e15),
        ),
        metric(
            "analytic.seed_weight_10k_policy",
            bool_status(float(analytic["strongest_case_seed_weight_for_max_macro_particles"]) > 0.0),
            float(analytic["strongest_case_seed_weight_for_max_macro_particles"]),
            "positive real-electron weight per seed macro-particle",
            "Strongest paper injection must be represented by weighted macro-particle seeds.",
            analytic_path,
        ),
    ]


def status_counts(metrics: list[Metric]) -> dict[str, int]:
    counts = {"pass": 0, "fail": 0, "missing": 0, "warn": 0}
    for item in metrics:
        counts[item.status] = counts.get(item.status, 0) + 1
    return counts


def fmt(value: Any) -> str:
    if isinstance(value, float):
        if math.isnan(value):
            return "nan"
        return f"{value:.6g}"
    if isinstance(value, dict):
        return json.dumps(value, sort_keys=True)
    return str(value)


def write_markdown(path: Path, metrics: list[Metric], args: argparse.Namespace) -> None:
    counts = status_counts(metrics)
    failing = [item for item in metrics if item.status in {"fail", "missing"}]
    passing = [item for item in metrics if item.status == "pass"]
    best_scan_name = args.best_complete_scan.parent.name
    protocol: dict[str, Any] = {}
    if args.independent_assessment_json.exists():
        protocol = load_json(args.independent_assessment_json).get(
            "decision_protocol", {}
        )
    figure3_missing = any(
        item.metric_id == "source.figure3_targets_extracted" and item.status != "pass"
        for item in metrics
    )
    final_gate = next(
        (
            item
            for item in metrics
            if item.metric_id == "deliverable.final_run_paper_promotion_gate"
        ),
        None,
    )
    final_gate_ready = (
        final_gate is not None
        and final_gate.status == "pass"
        and isinstance(final_gate.observed, dict)
        and final_gate.observed.get("paper_target_gate_ready") is True
        and final_gate.observed.get("convergence_gate_ready") is True
    )
    if figure3_missing:
        completion_detail = [
            "RAM-light reduced RZ scaffold and several passing bookkeeping checks, but",
            "it still needs Figure 3 time-series targets, passing numerical",
            "convergence, and final validated paper runs.",
        ]
    elif final_gate_ready:
        completion_detail = [
            "RAM-light reduced RZ scaffold, extracted Figure 1/2/3/4 targets,",
            "passing process-level physics checks, and a packaged reduced",
            "candidate whose target and convergence gates pass. It still lacks",
            "validated final paper runs from the research-grade WarpX/PIC solver.",
        ]
    else:
        completion_detail = [
            "RAM-light reduced RZ scaffold, extracted Figure 1/2/3/4 targets, and",
            "passing process-level physics checks, but it still lacks passing",
            "numerical convergence, quantitative all-rate Figure 3 agreement,",
            "and final validated paper runs.",
        ]

    lines = [
        "# Gourbin 2024 Verification Report",
        "",
        "Generated by `scripts/gourbin_reproduction_report.py`.",
        "",
        "This report audits the current workspace against",
        "`docs/legacy_nonfinal/early_reproduction_plans/GOURBIN_2024_REPRODUCTION_PLAN.md`.",
        "Population values below are",
        "weighted physical counts carried by macro-particles unless explicitly",
        "labeled as macro-particle counts.",
        "",
        "## Independent Assessment Protocol",
        "",
        "The governing question is whether the same effects emerge when WarpX or",
        "the final WarpX-coupled solver starts from the same physical setup, not",
        "whether parameters can be adjusted until the plots match.",
        "",
        "Inputs frozen before comparison include eta, RZ geometry, acceleration",
        "zone and field, source geometry, injection rates, weighted seed schedules,",
        "macro-particle cap policy, and required diagnostics. Author figure data",
        "are used only after a run, for comparison against weighted density,",
        "electron, photon, and field-collapse metrics.",
        "",
        "Decision classes are `same_effect_emerges`,",
        "`same_effect_shifted_scale`, `effect_absent`, and `not_evaluable`.",
        f"Protocol artifact: `{args.independent_assessment_json}`.",
        "",
        "## Completion Status",
        "",
        "The reproduction is not complete. The current workspace has a useful",
        *completion_detail,
        "",
        "## Metric Summary",
        "",
        f"- Passing metrics: `{counts.get('pass', 0)}`.",
        f"- Failing metrics: `{counts.get('fail', 0)}`.",
        f"- Missing metrics: `{counts.get('missing', 0)}`.",
        f"- Warning metrics: `{counts.get('warn', 0)}`.",
        "",
        "## Failing Or Non-Promoting Metrics",
        "",
    ]
    if protocol:
        question = protocol.get("assessment_question")
        if question:
            lines.insert(
                lines.index("## Completion Status") - 1,
                f"Assessment question: {question}",
            )
            lines.insert(lines.index("## Completion Status") - 1, "")

    if failing:
        for item in failing:
            lines.append(
                f"- `{item.metric_id}`: {item.status}; observed `{fmt(item.observed)}`, "
                f"target `{fmt(item.target)}`. {item.detail}"
            )
    else:
        lines.append("- None recorded by this audit.")

    lines.extend(
        [
            "",
            "## Passing Evidence",
            "",
        ]
    )
    for item in passing:
        lines.append(
            f"- `{item.metric_id}`: observed `{fmt(item.observed)}`, target `{fmt(item.target)}`."
        )

    lines.extend(
        [
            "",
            "## Full Metric Table",
            "",
            "| Metric | Status | Observed | Target | Ratio/Deviation | Evidence |",
            "| --- | --- | --- | --- | --- | --- |",
        ]
    )
    for item in metrics:
        lines.append(
            f"| `{item.metric_id}` | `{item.status}` | `{fmt(item.observed)}` | "
            f"`{fmt(item.target)}` | `{fmt(item.ratio_to_target)}` | `{item.evidence}` |"
        )

    lines.extend(
        [
            "",
            "## Generated Artifacts",
            "",
            f"- Markdown report: `{args.output_md}`.",
            f"- JSON metrics: `{args.output_json}`.",
            f"- CSV metrics: `{args.output_csv}`.",
            f"- Docs mirror: `{args.doc_md}`.",
            "",
            "## Interpretation",
            "",
            "The reduced baseline reproduces several qualitative self-quenching signs:",
            "weighted macro-particle bookkeeping is explicit, strong high-rate field",
            "collapse occurs, and the final-count curve bends away from the low-rate",
            "linear branch. The nearby `reduced_rz_m75` sensitivity matches the",
            "extracted Figure 4 electron and photon endpoints within a factor of 2,",
            f"and `{best_scan_name}` is the current best combined complete",
            "reduced-scan candidate for the Figure 2/Figure 4/field-collapse",
            "tradeoff. All reduced scans still fail at least one all-rate Figure 3",
            "endpoint criterion, and the convergence screen shows large dependence",
            "on grid, timestep, random seed, and macro-particle weight/cap. These",
            "are prototype results, not final paper verification.",
            "",
        ]
    )

    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    args = parse_args()
    targets = load_json(args.targets_json)
    paper_targets = load_json(args.paper_targets_json) if args.paper_targets_json.exists() else {}
    analytic = load_json(args.analytic_json)

    metrics: list[Metric] = []
    metrics.extend(source_data_metrics(args, paper_targets))
    metrics.extend(source_target_metrics(targets, args.targets_json))
    metrics.extend(analytic_metrics(analytic, args.analytic_json))
    metrics.extend(unit_check_metrics(args.unit_checks_json))
    metrics.extend(seed_schedule_solver_smoke_metrics(args.seed_schedule_solver_smoke_scan))
    metrics.extend(scan_metrics("reduced_rz_baseline", args.main_scan, targets, analytic))
    metrics.extend(figure3_curve_metrics("reduced_rz_baseline", args.main_scan, targets))
    metrics.extend(scan_metrics("reduced_rz_m75_sensitivity", args.sensitivity_scan, targets, analytic))
    metrics.extend(figure3_curve_metrics("reduced_rz_m75_sensitivity", args.sensitivity_scan, targets))
    metrics.extend(
        scan_metrics(
            "reduced_rz_best_complete_candidate",
            args.best_complete_scan,
            targets,
            analytic,
        )
    )
    metrics.extend(
        figure3_curve_metrics(
            "reduced_rz_best_complete_candidate",
            args.best_complete_scan,
            targets,
        )
    )
    metrics.extend(
        scan_metrics(
            "reduced_rz_packaged_candidate",
            args.packaged_candidate_scan,
            targets,
            analytic,
        )
    )
    metrics.extend(
        figure3_curve_metrics(
            "reduced_rz_packaged_candidate",
            args.packaged_candidate_scan,
            targets,
        )
    )
    metrics.extend(convergence_metrics(args.convergence_csv))
    metrics.extend(stratified_convergence_metrics(args.stratified_convergence_csv))
    metrics.extend(
        stratified_transport_convergence_metrics(
            args.stratified_transport_convergence_csv
        )
    )
    metrics.extend(rng_variance_decomposition_metrics(args.rng_variance_decomposition_json))
    metrics.extend(macro_representation_metrics(args.macro_representation_json))
    metrics.extend(
        systematic_resample_convergence_metrics(
            args.systematic_resample_convergence_csv
        )
    )
    metrics.extend(
        systematic_resample_scan_metrics(
            args.systematic_resample_scan,
            targets,
            analytic,
        )
    )
    metrics.extend(
        linear_grid_coupling_metrics(
            args.linear_grid_convergence_csv,
            args.linear_grid_scan,
            targets,
            analytic,
        )
    )
    metrics.extend(boundary_sensitivity_metrics(args.boundary_sensitivity_json))
    metrics.extend(cutoff_sensitivity_metrics(args.cutoff_sensitivity_json))
    metrics.extend(substep_sensitivity_metrics(args.substep_sensitivity_json))
    metrics.extend(escape_sensitivity_metrics(args.escape_sensitivity_json))
    metrics.extend(
        photon_transport_sensitivity_metrics(args.photon_transport_sensitivity_json)
    )
    metrics.extend(
        density_feedback_candidate_validation_metrics(
            args.density_feedback_candidate_validation_json
        )
    )
    metrics.extend(
        smoothed_density_feedback_candidate_validation_metrics(
            args.smoothed_density_feedback_candidate_validation_json
        )
    )
    metrics.extend(
        scan_metrics(
            "reduced_rz_schedule_source_candidate",
            args.schedule_source_candidate_scan,
            targets,
            analytic,
        )
    )
    metrics.extend(
        figure3_curve_metrics(
            "reduced_rz_schedule_source_candidate",
            args.schedule_source_candidate_scan,
            targets,
        )
    )
    metrics.extend(
        schedule_source_candidate_validation_metrics(
            args.schedule_source_candidate_validation_json
        )
    )
    metrics.extend(physics_validation_metrics(args.process_validation_csv, args.physics_provenance_json))
    metrics.extend(deliverable_metrics(args))

    args.output_json.parent.mkdir(parents=True, exist_ok=True)
    args.output_json.write_text(
        json.dumps({"metrics": [asdict(item) for item in metrics]}, indent=2),
        encoding="utf-8",
    )
    write_csv(args.output_csv, metrics)
    write_markdown(args.output_md, metrics, args)
    if args.doc_md:
        write_markdown(args.doc_md, metrics, args)

    counts = status_counts(metrics)
    print(
        "Wrote Gourbin verification report; "
        f"pass={counts.get('pass', 0)} "
        f"fail={counts.get('fail', 0)} "
        f"missing={counts.get('missing', 0)}"
    )


if __name__ == "__main__":
    main()
