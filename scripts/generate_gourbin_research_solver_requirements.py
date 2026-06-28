"""Generate a research-solver readiness ledger for Gourbin 2024 runs.

This script does not certify the current reduced model as paper-grade.  It
turns the existing process checks, provenance files, and macro-particle unit
checks into a single requirements document that final paper runs must satisfy
before they can be promoted by the validator.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT_DIR = ROOT / "runs_gourbin_2024"
DEFAULT_PROCESS_VALIDATION = ROOT / "results" / "gourbin_2024" / "process_validation_metrics.csv"
DEFAULT_PHYSICS_PROVENANCE = ROOT / "data" / "gourbin_2024" / "physics_provenance.json"
DEFAULT_TARGETS = ROOT / "data" / "gourbin_2024" / "targets.json"
DEFAULT_UNIT_CHECKS = (
    ROOT / "results" / "gourbin_2024" / "reduced_rz_unit_checks" / "unit_checks.json"
)
DEFAULT_CONVERGENCE = (
    ROOT / "results" / "gourbin_2024" / "reduced_rz_convergence_stratified"
    / "convergence_group_summary.csv"
)
DEFAULT_SOLVER_PROFILE = ROOT / "runs_gourbin_2024" / "research_solver_profile.json"
DEFAULT_SOLVER_SMOKE = (
    ROOT / "results" / "gourbin_2024" / "integrated_research_solver_smoke"
    / "integrated_research_solver_smoke_summary.json"
)
DEFAULT_FINAL_SOLVER_CONTRACT = (
    ROOT / "cases" / "gourbin_2024" / "final_solver_contract"
    / "final_solver_contract.json"
)
DEFAULT_FINAL_SOLVER_PROVENANCE_CONTRACT = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_provenance_contract"
    / "final_solver_provenance_contract.json"
)
DEFAULT_FINAL_SOLVER_PROVENANCE_VALIDATION = (
    ROOT / "runs_gourbin_2024" / "final_solver_provenance_validation.json"
)
DEFAULT_FINAL_SOLVER_PROVENANCE_WRITE_GUARD = (
    ROOT / "runs_gourbin_2024" / "final_solver_provenance_write_guard.json"
)
DEFAULT_FINAL_BINDING_EVIDENCE_REJECTION_GUARD = (
    ROOT / "runs_gourbin_2024" / "final_binding_evidence_rejection_guard.json"
)
DEFAULT_FINAL_BINDING_EVIDENCE_WRITE_GUARD = (
    ROOT / "runs_gourbin_2024" / "final_binding_evidence_write_guard.json"
)
DEFAULT_FINAL_SOLVER_PROVENANCE_REHEARSAL = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_provenance_rehearsal"
    / "final_solver_provenance_rehearsal_summary.json"
)
DEFAULT_FINAL_RUN_EXECUTION_PLAN = (
    ROOT / "runs_gourbin_2024" / "final_run_execution_plan.json"
)
DEFAULT_FINAL_SOLVER_CONVERGENCE_PLAN = (
    ROOT / "runs_gourbin_2024" / "final_solver_convergence_plan.json"
)
DEFAULT_FINAL_RESOURCE_BUDGET_READINESS = (
    ROOT / "runs_gourbin_2024" / "final_resource_budget_readiness.json"
)
DEFAULT_FINAL_RESOURCE_APPROVAL_REQUEST = (
    ROOT / "runs_gourbin_2024" / "final_resource_approval_request.json"
)
DEFAULT_FINAL_RESOURCE_APPROVAL_TOKEN_TEMPLATE = (
    ROOT / "runs_gourbin_2024" / "final_resource_approval_token_template.json"
)
DEFAULT_FINAL_RESOURCE_ADMISSION_GUARD = (
    ROOT / "runs_gourbin_2024" / "final_resource_admission_guard.json"
)
DEFAULT_FINAL_RESOURCE_ADMISSION_REHEARSAL = (
    ROOT
    / "runs_gourbin_2024"
    / "final_resource_admission_rehearsal"
    / "final_resource_admission_rehearsal_summary.json"
)
DEFAULT_FINAL_DISPATCH_CONFIRMATION_GUARD = (
    ROOT / "runs_gourbin_2024" / "final_dispatch_confirmation_guard.json"
)
DEFAULT_FINAL_PRELAUNCH_AUDIT = (
    ROOT / "runs_gourbin_2024" / "final_prelaunch_audit.json"
)
DEFAULT_FINAL_PRELAUNCH_CLEARANCE_REHEARSAL = (
    ROOT / "runs_gourbin_2024" / "final_prelaunch_clearance_rehearsal.json"
)
DEFAULT_FINAL_SCAN_LAUNCH_CONTROLLER = (
    ROOT / "runs_gourbin_2024" / "final_scan_launch_controller.json"
)
DEFAULT_FINAL_LAUNCH_HANDOFF = (
    ROOT / "runs_gourbin_2024" / "final_launch_handoff.json"
)
DEFAULT_FINAL_DISPATCH_PREFLIGHT = (
    ROOT / "runs_gourbin_2024" / "final_dispatch_preflight.json"
)
DEFAULT_FINAL_POSTRUN_VALIDATION_CONTROLLER = (
    ROOT / "runs_gourbin_2024" / "final_postrun_validation_controller.json"
)
DEFAULT_FINAL_VALIDATOR_PROMOTION_GUARD = (
    ROOT / "runs_gourbin_2024" / "final_validator_promotion_guard.json"
)
DEFAULT_FINAL_RUNTIME_HOOK_READINESS = (
    ROOT / "runs_gourbin_2024" / "final_runtime_hook_readiness.json"
)
DEFAULT_FINAL_BINDING_READINESS = (
    ROOT / "runs_gourbin_2024" / "final_binding_readiness.json"
)
DEFAULT_FINAL_BINDING_WORK_ORDER = (
    ROOT / "runs_gourbin_2024" / "final_binding_work_order.json"
)
DEFAULT_FINAL_BINDING_IMPLEMENTATION_TRACE = (
    ROOT / "runs_gourbin_2024" / "final_binding_implementation_trace.json"
)
DEFAULT_FINAL_BOUND_SURFACE_ACCEPTANCE_TESTS = (
    ROOT / "runs_gourbin_2024" / "final_bound_surface_acceptance_tests.json"
)
DEFAULT_FINAL_SOLVER_EXECUTION_SCAFFOLD = (
    ROOT / "cases" / "gourbin_2024" / "final_solver_execution_scaffold"
    / "execution_scaffold_summary.json"
)
DEFAULT_FINAL_PAPER_POST_CLEARANCE_DISPATCH_REHEARSAL = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_execution_scaffold"
    / "final_paper_post_clearance_dispatch_rehearsal"
    / "final_paper_post_clearance_dispatch_plan"
    / "final_driver_final_paper_post_clearance_dispatch_plan_summary.json"
)
DEFAULT_FINAL_SOLVER_CALLBACK_SMOKE = (
    ROOT / "cases" / "gourbin_2024" / "final_solver_callback_smoke"
    / "callback_smoke_summary.json"
)
DEFAULT_FINAL_SOLVER_NATIVE_BRIDGE_SMOKE = (
    ROOT / "cases" / "gourbin_2024" / "final_solver_native_bridge_smoke"
    / "native_bridge_smoke_summary.json"
)
DEFAULT_FINAL_SOLVER_NATIVE_PAPER_GEOMETRY_PREFLIGHT = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_native_paper_geometry_preflight"
    / "native_paper_geometry_preflight_summary.json"
)
DEFAULT_FINAL_SOLVER_NATIVE_PAPER_GEOMETRY_GRID_COUPLING_SMOKE = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_native_paper_geometry_grid_coupling_smoke"
    / "native_paper_geometry_grid_coupling_summary.json"
)
DEFAULT_FINAL_SOLVER_NATIVE_PAPER_GEOMETRY_GRID_OUTPUT_PACKAGE_SMOKE = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_native_paper_geometry_grid_output_package_smoke"
    / "native_paper_geometry_grid_output_package_smoke_summary.json"
)
DEFAULT_FINAL_SOLVER_NATIVE_PAPER_GEOMETRY_GRID_OUTPUT_CERTIFICATION_SMOKE = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_native_paper_geometry_grid_output_package_smoke"
    / "native_paper_geometry_grid_output_package_certification_summary.json"
)
DEFAULT_FINAL_SOLVER_NATIVE_PAPER_GEOMETRY_GRID_VALIDATOR_REHEARSAL = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_native_paper_geometry_grid_output_package_smoke"
    / "native_paper_geometry_grid_final_validator_rehearsal_summary.json"
)
DEFAULT_FINAL_SOLVER_NATIVE_GRID_COUPLING_SMOKE = (
    ROOT / "cases" / "gourbin_2024" / "final_solver_native_grid_coupling_smoke"
    / "native_grid_coupling_smoke_summary.json"
)
DEFAULT_FINAL_SOLVER_NATIVE_MACRO_STATE_SMOKE = (
    ROOT / "cases" / "gourbin_2024" / "final_solver_native_macro_state_smoke"
    / "native_macro_state_smoke_summary.json"
)
DEFAULT_FINAL_SOLVER_NATIVE_RESEARCH_PROCESS_SMOKE = (
    ROOT / "cases" / "gourbin_2024" / "final_solver_native_research_process_smoke"
    / "native_research_process_smoke_summary.json"
)
DEFAULT_FINAL_SOLVER_NATIVE_RESEARCH_PROCESS_OUTPUT_PACKAGE_SMOKE = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_native_research_process_output_package_smoke"
    / "native_research_process_output_package_smoke_summary.json"
)
DEFAULT_FINAL_SOLVER_NATIVE_RESEARCH_PROCESS_OUTPUT_CERTIFICATION_SMOKE = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_native_research_process_output_package_smoke"
    / "native_research_process_output_package_certification_summary.json"
)
DEFAULT_FINAL_SOLVER_NATIVE_RESEARCH_PROCESS_VALIDATOR_REHEARSAL = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_native_research_process_output_package_smoke"
    / "native_research_process_final_validator_rehearsal_summary.json"
)
DEFAULT_FINAL_SOLVER_NATIVE_OUTPUT_PACKAGE_SMOKE = (
    ROOT / "cases" / "gourbin_2024" / "final_solver_native_output_package_smoke"
    / "native_output_package_smoke_summary.json"
)
DEFAULT_FINAL_SOLVER_NATIVE_OUTPUT_CERTIFICATION_SMOKE = (
    ROOT / "cases" / "gourbin_2024" / "final_solver_native_output_package_smoke"
    / "native_output_package_certification_summary.json"
)
DEFAULT_FINAL_SOLVER_NATIVE_VALIDATOR_REHEARSAL = (
    ROOT / "cases" / "gourbin_2024" / "final_solver_native_output_package_smoke"
    / "native_final_validator_rehearsal_summary.json"
)
DEFAULT_FINAL_DRIVER_FULL_SCHEDULE_OUTPUT_CERTIFICATION_REHEARSAL = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_execution_scaffold"
    / "ram_light_combined_particle_grid_binding_pilot"
    / "final_driver_full_schedule_output_package_rehearsal"
    / "final_driver_full_schedule_output_package_certification_summary.json"
)
DEFAULT_FINAL_DRIVER_FULL_SCHEDULE_VALIDATOR_REHEARSAL = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_execution_scaffold"
    / "ram_light_combined_particle_grid_binding_pilot"
    / "final_driver_full_schedule_output_package_rehearsal"
    / "final_driver_full_schedule_validator_rehearsal_summary.json"
)
DEFAULT_FINAL_PROMOTION_READINESS_AUDIT = (
    ROOT / "runs_gourbin_2024" / "final_promotion_readiness_audit.json"
)

READY_PASS_STATUSES = {"pass"}

PROCESS_COMPONENTS = [
    (
        "electron_stopping_estar",
        "electron_stopping_estar_benchmark",
        "electron_transport",
        "ESTAR stopping and CSDA range",
        "Electron stopping must use validated dry-air ESTAR data.",
    ),
    (
        "electron_multiple_scattering",
        "electron_multiple_scattering_reference",
        "electron_transport",
        "Multiple scattering reference",
        "Electron angular transport must be benchmarked against a dry-air mass-thickness reference.",
    ),
    (
        "secondary_electron_kinematics",
        "electron_secondary_production_kinematics",
        "electron_transport",
        "Weighted secondary-electron kinematics",
        "Impact ionization must create weighted macro-particle secondaries, not real-electron records.",
    ),
    (
        "secondary_electron_spectrum",
        "electron_secondary_differential_spectrum",
        "electron_transport",
        "Secondary-electron differential spectrum",
        "The secondary-energy kernel must be normalized before final Monte Carlo coupling.",
    ),
    (
        "xcom_photon_attenuation",
        "photon_attenuation_xcom_benchmark",
        "photon_transport",
        "XCOM photon attenuation",
        "Photon attenuation must use parsed dry-air XCOM data.",
    ),
    (
        "xcom_photon_channels",
        "compton_photoelectric_pair_processes",
        "photon_transport",
        "Compton, photoelectric, and pair channels",
        "Photon process weights must be distributed by XCOM channel fractions.",
    ),
    (
        "xcom_photon_kinematics",
        "photon_interaction_kinematics",
        "photon_transport",
        "Photon interaction kinematics",
        "Compton, photoelectric, and pair events must conserve weighted energy.",
    ),
    (
        "compton_angular_sampling",
        "compton_angular_sampling",
        "photon_transport",
        "Klein-Nishina Compton angular sampling",
        "Compton scattering needs a normalized angular sampling kernel.",
    ),
    (
        "bremsstrahlung_yield",
        "bremsstrahlung_yield_validation",
        "photon_transport",
        "Bremsstrahlung yield",
        "Photon source weights must be tied to ESTAR radiative stopping and radiation-yield data.",
    ),
    (
        "bremsstrahlung_spectrum_bridge",
        "bremsstrahlung_differential_spectrum",
        "photon_transport",
        "Bremsstrahlung differential-spectrum bridge",
        "The current bridge must conserve radiative energy while a final tabulated spectrum is added.",
    ),
    (
        "bremsstrahlung_angular_bridge",
        "bremsstrahlung_angular_coupling",
        "photon_transport",
        "Bremsstrahlung angular bridge",
        "Photon source coupling must assign bounded forward direction metadata before final transport integration.",
    ),
    (
        "seltzer_berger_bremsstrahlung_tables",
        "seltzer_berger_bremsstrahlung_tables",
        "photon_transport",
        "Seltzer-Berger bremsstrahlung tables",
        "Final paper transport should ingest a tabulated Seltzer-Berger differential spectrum or an equivalently validated source.",
    ),
    (
        "low_energy_swarm_table",
        "low_energy_swarm_air_table_ingested",
        "low_energy_fluid",
        "Low-energy swarm table",
        "Dry-air low-energy mobility and attachment tables must be available.",
    ),
    (
        "low_energy_mobility",
        "low_energy_swarm_mobility_reference",
        "low_energy_fluid",
        "Low-energy mobility reference",
        "Mobility must be supported by independent swarm data at the modeled reduced field.",
    ),
    (
        "low_energy_mobility_attachment",
        "low_energy_swarm_mobility_attachment",
        "low_energy_fluid",
        "Low-energy mobility and attachment",
        "Attachment and mobility must be selected from independent swarm data.",
    ),
    (
        "integrated_weighted_transport_smoke",
        "integrated_weighted_transport_smoke",
        "solver_integration",
        "Integrated weighted transport smoke",
        "A bounded smoke must exercise weighted electron, photon, low-energy density, and field-relaxation coupling without single-real-electron expansion.",
    ),
]

UNIT_CHECK_COMPONENTS = [
    (
        "weighted_seed_injection",
        "weighted_injection_physical_count",
        "macro_particle_policy",
        "Weighted seed injection",
        "Injected physical electrons must equal the sum of seed macro-particle weights.",
    ),
    (
        "fixed_seed_schedule_solver_source",
        "scheduled_seed_source_weight_conservation",
        "macro_particle_policy",
        "Fixed seed-schedule solver source",
        "The solver source path must consume predeclared weighted seed schedule rows exactly.",
    ),
    (
        "macro_particle_metadata",
        "macro_particle_required_metadata_arrays_present",
        "macro_particle_policy",
        "Required macro-particle metadata",
        "Tracked particles must carry position, energy, direction, weight, species, and age/generation metadata.",
    ),
    (
        "weighted_threshold_diagnostics",
        "threshold_weighted_electron_count_ge_1MeV",
        "macro_particle_policy",
        "Weighted threshold diagnostics",
        "High-energy electron diagnostics must report weighted physical counts separately from macro counts.",
    ),
    (
        "weighted_low_energy_deposition",
        "low_energy_deposition_weighted_source",
        "low_energy_fluid",
        "Weighted low-energy deposition",
        "Sub-keV electron production must deposit weighted physical density to the grid.",
    ),
    (
        "low_energy_ion_fluid_fields",
        "low_energy_ion_charge_bookkeeping",
        "low_energy_fluid",
        "Low-energy ion fluid fields",
        "Ionization and attachment must update positive/negative ion density fields without expanding low-energy electrons into real particles.",
    ),
    (
        "maxwell_relaxation",
        "uniform_maxwell_field_decay",
        "field_coupling",
        "Uniform Maxwell relaxation",
        "The field update must reproduce conductivity-driven exponential field decay.",
    ),
    (
        "macro_particle_merging",
        "merge_weight_conservation",
        "macro_particle_policy",
        "Macro-particle merging",
        "Merging must conserve represented physical weight and moments.",
    ),
    (
        "macro_particle_splitting",
        "split_weight_conservation",
        "macro_particle_policy",
        "Macro-particle splitting",
        "Splitting must conserve represented physical weight and moments.",
    ),
    (
        "secondary_not_real_records",
        "secondary_not_one_record_per_real_electron",
        "macro_particle_policy",
        "Secondary electrons remain macro-particles",
        "A secondary electron record must represent weighted physical electrons, not one real electron.",
    ),
]


def load_json(path: Path) -> dict[str, Any]:
    if not path.exists():
        return {}
    return json.loads(path.read_text(encoding="utf-8"))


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


def load_process_rows(path: Path) -> dict[str, dict[str, Any]]:
    if not path.exists():
        return {}
    with path.open("r", newline="", encoding="utf-8") as handle:
        return {str(row["process"]): row for row in csv.DictReader(handle)}


def load_unit_checks(path: Path) -> dict[str, dict[str, Any]]:
    payload = load_json(path)
    checks = payload.get("checks", [])
    return {str(row.get("check")): row for row in checks}


def workspace_path(path: Path | str) -> str:
    item = Path(path)
    try:
        return str(item.resolve().relative_to(ROOT))
    except (OSError, ValueError):
        return str(path)


def component(
    component_id: str,
    category: str,
    title: str,
    status: str,
    requirement: str,
    evidence: Path | str,
    detail: str,
    *,
    required_for_ready: bool = True,
    observed: Any = None,
) -> dict[str, Any]:
    return {
        "component_id": component_id,
        "category": category,
        "title": title,
        "status": status,
        "required_for_ready": required_for_ready,
        "requirement": requirement,
        "observed": observed,
        "evidence": workspace_path(evidence),
        "detail": detail,
    }


def process_component(
    rows: dict[str, dict[str, Any]],
    component_id: str,
    process_id: str,
    category: str,
    title: str,
    requirement: str,
    process_csv: Path,
) -> dict[str, Any]:
    row = rows.get(process_id)
    if row is None:
        return component(
            component_id,
            category,
            title,
            "missing",
            requirement,
            process_csv,
            f"Process metric {process_id!r} is missing.",
        )
    return component(
        component_id,
        category,
        title,
        str(row.get("status", "missing")),
        row.get("target", requirement),
        row.get("evidence", process_csv),
        row.get("detail", requirement),
        observed=maybe_json(row.get("observed")),
    )


def unit_component(
    checks: dict[str, dict[str, Any]],
    component_id: str,
    check_id: str,
    category: str,
    title: str,
    requirement: str,
    unit_checks_json: Path,
) -> dict[str, Any]:
    row = checks.get(check_id)
    if row is None:
        return component(
            component_id,
            category,
            title,
            "missing",
            requirement,
            unit_checks_json,
            f"Unit check {check_id!r} is missing.",
        )
    return component(
        component_id,
        category,
        title,
        "pass" if row.get("passed") is True else "fail",
        requirement,
        unit_checks_json,
        row.get("detail", requirement),
        observed=row.get("observed"),
    )


def convergence_component(path: Path) -> dict[str, Any]:
    if not path.exists():
        return component(
            "macro_particle_convergence",
            "numerical_convergence",
            "Macro-particle and numerical convergence",
            "missing",
            "Convergence screen must exist and satisfy final tolerances.",
            path,
            "The stratified convergence screen is missing.",
        )
    with path.open("r", newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    max_deviation = 0.0
    for row in rows:
        for key in ("electron_max_rel_deviation", "photon_max_rel_deviation"):
            try:
                max_deviation = max(max_deviation, float(row.get(key, 0.0) or 0.0))
            except ValueError:
                pass
    status = "pass" if rows and max_deviation <= 0.2 else "fail"
    return component(
        "macro_particle_convergence",
        "numerical_convergence",
        "Macro-particle and numerical convergence",
        status,
        "Weighted final counts stable to <= 20% across required convergence dimensions.",
        path,
        "Current reduced convergence screens remain sensitivity studies, not paper-quality convergence.",
        observed={"groups": len(rows), "max_final_count_relative_deviation": max_deviation},
    )


def final_solver_convergence_plan_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_solver_convergence_plan",
            "numerical_convergence",
            "Final-solver convergence plan",
            "missing",
            "A non-executing final-solver convergence matrix must enumerate the paper-run variants without promoting reduced convergence evidence.",
            path,
            "The final-solver convergence plan is missing.",
        )

    variants = payload.get("variants", [])
    families = payload.get("families", [])
    required_families = set(payload.get("required_family_ids", []))
    required_family_ids = {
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
    ready = (
        payload.get("status") == "final_solver_convergence_plan_ready_not_executed"
        and payload.get("scope")
        == "final_solver_convergence_plan_only_not_final_solver_runs_not_paper_promotion"
        and payload.get("plan_ready") is True
        and int(payload.get("validation_error_count", -1)) == 0
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("family_count", 0) or 0) >= len(required_family_ids)
        and int(payload.get("variant_count", 0) or 0) >= 34
        and int(payload.get("required_variant_count", 0) or 0) >= 32
        and int(payload.get("required_case_variant_run_count", 0) or 0) >= 288
        and required_families == required_family_ids
        and payload.get("final_run_execution_plan_ready") is True
        and int(payload.get("final_validated_run_count", -1)) == 0
        and payload.get("final_validated_baseline_available") is False
        and payload.get("final_solver_convergence_runs_exist") is False
        and payload.get("final_solver_convergence_proven") is False
        and payload.get("reduced_evidence_is_final_solver_convergence") is False
        and payload.get("reduced_evidence_reference_only") is True
        and payload.get("all_variants_respect_current_10000_macro_particle_cap")
        is True
        and payload.get("launch_allowed") is False
        and payload.get("resource_admission_allowed") is False
        and payload.get("would_start_warpx") is False
        and payload.get("would_allocate_simulation_arrays") is False
        and payload.get("would_write_final_solver_provenance") is False
        and payload.get("would_promote_manifest") is False
        and all(variant.get("execute_now") is False for variant in variants)
        and all(variant.get("launch_allowed") is False for variant in variants)
        and all(
            variant.get("requires_final_validated_baseline") is True
            for variant in variants
        )
        and all(
            variant.get("requires_final_solver_provenance") is True
            for variant in variants
        )
        and all(
            variant.get("would_start_warpx") is False for variant in variants
        )
        and all(
            variant.get("would_allocate_simulation_arrays") is False
            for variant in variants
        )
        and all(
            variant.get("would_write_final_solver_provenance") is False
            for variant in variants
        )
        and all(variant.get("would_promote_manifest") is False for variant in variants)
    )
    return component(
        "final_solver_convergence_plan",
        "numerical_convergence",
        "Final-solver convergence plan",
        "pass" if ready else "fail",
        "A non-executing final-solver convergence matrix must enumerate the paper-run variants without promoting reduced convergence evidence.",
        path,
        (
            "The plan enumerates the required final-solver convergence families, keeps every variant launch-disabled, references reduced convergence only as non-final context, and leaves final convergence unproven until validated final runs exist."
            if ready
            else "The final-solver convergence plan is incomplete or overclaims final convergence readiness."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "scope": payload.get("scope", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "family_count": payload.get("family_count", "missing"),
            "variant_count": payload.get("variant_count", "missing"),
            "required_variant_count": payload.get(
                "required_variant_count", "missing"
            ),
            "required_case_variant_run_count": payload.get(
                "required_case_variant_run_count", "missing"
            ),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
            "final_run_execution_plan_ready": payload.get(
                "final_run_execution_plan_ready", "missing"
            ),
            "final_validated_run_count": payload.get(
                "final_validated_run_count", "missing"
            ),
            "final_solver_convergence_proven": payload.get(
                "final_solver_convergence_proven", "missing"
            ),
            "reduced_convergence_evidence_status": payload.get(
                "reduced_convergence_evidence_status", "missing"
            ),
            "reduced_evidence_is_final_solver_convergence": payload.get(
                "reduced_evidence_is_final_solver_convergence", "missing"
            ),
            "all_variants_respect_current_10000_macro_particle_cap": payload.get(
                "all_variants_respect_current_10000_macro_particle_cap",
                "missing",
            ),
            "launch_allowed": payload.get("launch_allowed", "missing"),
            "family_ids": [family.get("family_id") for family in families],
        },
    )


def final_solver_contract_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_solver_coupling_contract",
            "solver_integration",
            "Final solver coupling contract",
            "missing",
            "A final solver coupling contract must define weighted particles, grid fields, operator order, and diagnostics.",
            path,
            "The final solver coupling contract is missing.",
        )

    particle_schema = payload.get("particle_field_schema", {})
    grid_schema = set(payload.get("grid_field_schema", []))
    diagnostic_schema = set(payload.get("diagnostic_schema", []))
    step_ids = {
        str(step.get("step_id"))
        for step in payload.get("operator_steps", [])
        if step.get("step_id")
    }
    case_statuses = [
        str(case.get("status", "missing")) for case in payload.get("cases", [])
    ]
    required_particle_species = {"electrons", "photons", "positrons"}
    required_weight_fields = {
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
    species_ready = required_particle_species.issubset(particle_schema)
    weight_fields_ready = all(
        required_weight in set(particle_schema.get(species, []))
        for species, required_weight in required_weight_fields.items()
    )
    cases_ready = (
        len(case_statuses) == 9
        and all(
            status == "contract_ready_not_executable_final_solver"
            for status in case_statuses
        )
    )
    validation_error_count = payload.get("validation_error_count", -1)
    if validation_error_count is None:
        validation_error_count = -1
    ready = (
        payload.get("status") == "contract_ready_not_executable_final_solver"
        and payload.get("scope")
        == "contract_only_not_executable_final_solver_not_paper_promotion"
        and int(payload.get("case_count", 0) or 0) == 9
        and int(validation_error_count) == 0
        and species_ready
        and weight_fields_ready
        and required_grid_fields.issubset(grid_schema)
        and required_diagnostics.issubset(diagnostic_schema)
        and required_steps.issubset(step_ids)
        and cases_ready
    )
    return component(
        "final_solver_coupling_contract",
        "solver_integration",
        "Final solver coupling contract",
        "pass" if ready else "fail",
        "A final solver coupling contract must define weighted particles, grid fields, operator order, and diagnostics.",
        path,
        (
            "The contract defines weighted electron/photon/positron particles, low-energy electron and ion grid fields, source schedules, operator order, and diagnostics while explicitly remaining non-executable."
            if ready
            else "The final solver coupling contract is incomplete or missing required non-promotion safeguards."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "scope": payload.get("scope", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
            "particle_species": sorted(particle_schema),
            "grid_fields_present": sorted(required_grid_fields.intersection(grid_schema)),
            "diagnostics_present": sorted(
                required_diagnostics.intersection(diagnostic_schema)
            ),
            "operator_steps_present": sorted(required_steps.intersection(step_ids)),
            "case_statuses": sorted(set(case_statuses)),
        },
    )


def final_solver_provenance_contract_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_solver_provenance_contract",
            "final_runs",
            "Final-solver provenance contract",
            "missing",
            "A final-solver provenance contract must define the runtime evidence required before candidate outputs can be promoted.",
            path,
            "The final-solver provenance contract is missing.",
        )

    cases = payload.get("cases", [])
    same_setup = payload.get("same_setup_required_values", {})
    required_fields = set(payload.get("required_provenance_fields", []))
    required_true = payload.get("required_true_flags", {})
    required_false = payload.get("required_false_flags", {})
    disallowed_tokens = set(payload.get("disallowed_manifest_label_tokens", []))
    required_artifact_files = set(payload.get("required_output_artifact_files", []))
    required_artifact_fields = set(payload.get("required_output_artifact_fields", []))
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
    ready = (
        payload.get("status") == "final_solver_provenance_contract_ready_not_final_runs"
        and payload.get("scope")
        == "provenance_contract_only_not_final_solver_evidence_not_paper_promotion"
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("validation_error_count", -1)) == 0
        and len(cases) == 9
        and required_same_setup.issubset(same_setup)
        and required_top_fields.issubset(required_fields)
        and required_output_artifacts.issubset(required_artifact_files)
        and required_output_artifact_fields.issubset(required_artifact_fields)
        and all(
            required_output_artifacts.issubset(
                set(case.get("expected_output_artifacts", {}))
            )
            for case in cases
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
    return component(
        "final_solver_provenance_contract",
        "final_runs",
        "Final-solver provenance contract",
        "pass" if ready else "fail",
        "A final-solver provenance contract must define the runtime evidence required before candidate outputs can be promoted.",
        path,
        (
            "The provenance contract defines the required final-solver execution evidence, frozen same-setup values, weighted macro-particle flags, required physics/diagnostic flags, and anti-overfit assessment flags for all nine cases."
            if ready
            else "The provenance contract is incomplete or missing required non-promotion safeguards."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "scope": payload.get("scope", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
            "required_provenance_fields": sorted(required_fields),
            "required_output_artifact_files": sorted(required_artifact_files),
            "required_output_artifact_fields": sorted(required_artifact_fields),
            "same_setup_fields": sorted(same_setup),
            "disallowed_manifest_label_tokens": sorted(disallowed_tokens),
        },
    )


def final_solver_provenance_validation_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_solver_provenance_validation",
            "final_runs",
            "Final-solver provenance validation",
            "missing",
            "The promotion path must validate final-solver provenance separately from artifact presence.",
            path,
            "The final-solver provenance validation report is missing.",
        )

    cases = payload.get("cases", [])
    ready = (
        payload.get("status")
        == "final_solver_provenance_validation_ready_missing_final_solver_evidence"
        and payload.get("scope")
        == "final_solver_provenance_validation_only_not_paper_promotion"
        and payload.get("contract_ready") is True
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("final_solver_provenance_ready_count", -1)) == 0
        and int(payload.get("provenance_file_missing_count", 0) or 0) == 9
        and int(payload.get("only_expected_current_issue_count", 0) or 0) == 9
        and payload.get("can_promote_with_provenance") is False
        and all(case.get("final_solver_provenance_ready") is False for case in cases)
    )
    return component(
        "final_solver_provenance_validation",
        "final_runs",
        "Final-solver provenance validation",
        "pass" if ready else "fail",
        "The promotion path must validate final-solver provenance separately from artifact presence.",
        path,
        (
            "The provenance validation correctly reports zero provenance-ready cases because final_solver_provenance.json is missing for all nine current candidate outputs, while the provenance contract itself is ready."
            if ready
            else "The provenance validation found unexpected provenance issues or no longer matches the known non-final candidate state."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "scope": payload.get("scope", "missing"),
            "contract_ready": payload.get("contract_ready", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "final_solver_provenance_ready_count": payload.get(
                "final_solver_provenance_ready_count", "missing"
            ),
            "provenance_file_missing_count": payload.get(
                "provenance_file_missing_count", "missing"
            ),
            "manifest_label_nonfinal_count": payload.get(
                "manifest_label_nonfinal_count", "missing"
            ),
            "expected_current_issues": payload.get("expected_current_issues", []),
        },
    )


def final_solver_provenance_write_guard_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_solver_provenance_write_guard",
            "final_runs",
            "Fail-closed final-solver provenance write guard",
            "missing",
            "A guarded post-run writer must refuse to create manifest final_solver_provenance.json files until real final-run evidence and final binding evidence exist.",
            path,
            "The final-solver provenance write guard artifact is missing.",
        )

    cases = payload.get("cases", [])
    ready = (
        payload.get("status")
        == "final_solver_provenance_write_guard_ready_refused_final_runs_missing"
        and payload.get("scope")
        == "final_solver_provenance_write_guard_only_not_final_promotion"
        and payload.get("contract_ready") is True
        and payload.get("final_binding_evidence_accepted") is False
        and payload.get("can_mark_final_particle_grid_bound") is False
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("write_allowed_case_count", -1)) == 0
        and int(payload.get("existing_target_final_solver_provenance_count", -1))
        == 0
        and int(payload.get("validation_error_count", -1)) == 0
        and payload.get("write_guard_ready") is True
        and payload.get("write_allowed") is False
        and payload.get("would_write_final_solver_provenance") is False
        and payload.get("manifest_final_solver_provenance_files_written") is False
        and payload.get("would_promote_manifest") is False
        and payload.get("launch_allowed") is False
        and payload.get("would_start_warpx") is False
        and payload.get("would_allocate_simulation_arrays") is False
        and len(cases) == 9
        and all(case.get("write_allowed") is False for case in cases)
        and all(
            case.get("would_write_final_solver_provenance") is False
            for case in cases
        )
        and all(
            case.get("target_final_solver_provenance_exists") is False
            for case in cases
        )
    )
    return component(
        "final_solver_provenance_write_guard",
        "final_runs",
        "Fail-closed final-solver provenance write guard",
        "pass" if ready else "fail",
        "A guarded post-run writer must refuse to create manifest final_solver_provenance.json files until real final-run evidence and final binding evidence exist.",
        path,
        (
            "The provenance write guard is present, tied to all nine manifest paths, and refuses to write because real final-run evidence and final binding evidence are absent."
            if ready
            else "The provenance write guard is missing, writes manifest provenance prematurely, or is detached from the current final-run evidence gates."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "write_allowed_case_count": payload.get(
                "write_allowed_case_count", "missing"
            ),
            "existing_target_final_solver_provenance_count": payload.get(
                "existing_target_final_solver_provenance_count", "missing"
            ),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
            "would_write_final_solver_provenance": payload.get(
                "would_write_final_solver_provenance", "missing"
            ),
        },
    )


def final_binding_evidence_rejection_guard_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_binding_evidence_rejection_guard",
            "final_runs",
            "Final binding evidence rejection guard",
            "missing",
            "A schema-shaped but non-final binding evidence candidate must be rejected before any downstream ledger can mark final particle/grid binding complete.",
            path,
            "The final binding evidence rejection guard artifact is missing.",
        )

    cases = payload.get("cases", [])
    ready = (
        payload.get("status")
        == "final_binding_evidence_rejection_guard_ready_rejected_non_final_candidate"
        and payload.get("scope")
        == "final_binding_evidence_rejection_guard_only_not_final_promotion"
        and payload.get("contract_ready") is True
        and payload.get("candidate_authoritative") is False
        and payload.get("candidate_written_to_real_evidence_path") is False
        and payload.get("real_final_binding_evidence_path_exists") is False
        and payload.get("validator_rejected_candidate") is True
        and payload.get("validator_status") == "final_binding_evidence_validation_failed"
        and payload.get("final_binding_evidence_accepted") is False
        and payload.get("can_mark_final_particle_grid_bound") is False
        and payload.get("final_particle_grid_bound") is False
        and payload.get("launch_allowed") is False
        and payload.get("would_start_warpx") is False
        and payload.get("would_allocate_simulation_arrays") is False
        and payload.get("would_write_final_solver_provenance") is False
        and payload.get("would_promote_manifest") is False
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("accepted_case_count", -1)) == 0
        and int(payload.get("validator_issue_count", 0) or 0) > 0
        and int(payload.get("validation_error_count", -1)) == 0
        and len(cases) == 9
        and all(case.get("validator_accepted_case") is False for case in cases)
        and all(int(case.get("validator_issue_count", 0) or 0) > 0 for case in cases)
    )
    return component(
        "final_binding_evidence_rejection_guard",
        "final_runs",
        "Final binding evidence rejection guard",
        "pass" if ready else "fail",
        "A schema-shaped but non-final binding evidence candidate must be rejected before any downstream ledger can mark final particle/grid binding complete.",
        path,
        (
            "The guard keeps the over-claiming candidate outside the authoritative evidence path and proves the real validator rejects it with zero accepted cases."
            if ready
            else "The guard is missing, writes to the authoritative evidence path, or fails to prove that non-final binding evidence is rejected."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "validator_status": payload.get("validator_status", "missing"),
            "candidate_path": payload.get("candidate_path", "missing"),
            "real_final_binding_evidence_path_exists": payload.get(
                "real_final_binding_evidence_path_exists", "missing"
            ),
            "validator_rejected_candidate": payload.get(
                "validator_rejected_candidate", "missing"
            ),
            "case_count": payload.get("case_count", "missing"),
            "accepted_case_count": payload.get("accepted_case_count", "missing"),
            "validator_issue_count": payload.get(
                "validator_issue_count", "missing"
            ),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
        },
    )


def final_binding_evidence_write_guard_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_binding_evidence_write_guard",
            "final_runs",
            "Fail-closed final binding-evidence write guard",
            "missing",
            "A guarded post-run writer must refuse to create final_binding_evidence.json until all real final-run, provenance, launch, and surface-acceptance evidence is present.",
            path,
            "The final binding-evidence write guard artifact is missing.",
        )

    cases = payload.get("cases", [])
    ready = (
        payload.get("status")
        == "final_binding_evidence_write_guard_ready_refused_final_runs_missing"
        and payload.get("scope")
        == "final_binding_evidence_write_guard_only_not_final_promotion"
        and payload.get("contract_ready") is True
        and payload.get("run_validation_passed") is False
        and int(payload.get("validated_run_count", -1)) == 0
        and int(payload.get("failed_run_count", -1)) == 9
        and payload.get("provenance_validation_passed") is False
        and int(payload.get("final_solver_provenance_ready_count", -1)) == 0
        and payload.get("acceptance_definitions_ready") is True
        and payload.get("acceptance_tests_passed") is False
        and int(payload.get("accepted_final_surface_count", -1)) == 0
        and payload.get("surface_acceptance_proven") is False
        and int(payload.get("launch_transaction_attempted_count", -1)) == 0
        and payload.get("top_level_prerequisites_ready") is False
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("write_ready_case_count", -1)) == 0
        and int(payload.get("refused_case_count", -1)) == 9
        and payload.get("final_binding_evidence_present_before_guard") is False
        and payload.get("execute_requested") is False
        and payload.get("execution_attempted") is False
        and payload.get("execution_refused") is True
        and int(payload.get("expected_exit_code_if_execute_requested", -1)) == 2
        and payload.get("write_guard_ready") is True
        and payload.get("write_allowed") is False
        and payload.get("would_write_final_binding_evidence") is False
        and payload.get("final_binding_evidence_written") is False
        and payload.get("final_particle_grid_bound") is False
        and payload.get("final_run_validated") is False
        and payload.get("launch_allowed") is False
        and payload.get("would_start_warpx") is False
        and payload.get("would_allocate_simulation_arrays") is False
        and payload.get("would_write_final_solver_provenance") is False
        and payload.get("would_promote_manifest") is False
        and int(payload.get("validation_error_count", -1)) == 0
        and len(cases) == 9
        and all(case.get("write_ready") is False for case in cases)
        and all(
            case.get("single_real_electron_records_used") is False
            for case in cases
        )
    )
    return component(
        "final_binding_evidence_write_guard",
        "final_runs",
        "Fail-closed final binding-evidence write guard",
        "pass" if ready else "fail",
        "A guarded post-run writer must refuse to create final_binding_evidence.json until all real final-run, provenance, launch, and surface-acceptance evidence is present.",
        path,
        (
            "The binding-evidence write guard is present, tied to all nine future output packages, and refuses to write because real final-run/provenance/launch/surface-acceptance evidence is absent."
            if ready
            else "The binding-evidence write guard is missing, writes final binding evidence prematurely, or is detached from the current final-run evidence gates."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "write_ready_case_count": payload.get(
                "write_ready_case_count", "missing"
            ),
            "validated_run_count": payload.get("validated_run_count", "missing"),
            "final_solver_provenance_ready_count": payload.get(
                "final_solver_provenance_ready_count", "missing"
            ),
            "accepted_final_surface_count": payload.get(
                "accepted_final_surface_count", "missing"
            ),
            "launch_transaction_attempted_count": payload.get(
                "launch_transaction_attempted_count", "missing"
            ),
            "final_binding_evidence_written": payload.get(
                "final_binding_evidence_written", "missing"
            ),
            "would_write_final_binding_evidence": payload.get(
                "would_write_final_binding_evidence", "missing"
            ),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
        },
    )


def final_solver_provenance_rehearsal_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_solver_provenance_rehearsal",
            "final_runs",
            "Final-solver provenance rehearsal",
            "missing",
            "The executable pilot path must prove that final-solver provenance can be shaped without writing promotable final-run evidence.",
            path,
            "The final-solver provenance rehearsal report is missing.",
        )

    cases = payload.get("cases", [])
    ready = (
        payload.get("status") == "final_solver_provenance_rehearsal_ready_not_final_runs"
        and payload.get("scope")
        == "provenance_rehearsal_only_not_final_solver_evidence_not_paper_promotion"
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("ready_case_count", -1)) == 9
        and int(payload.get("validation_error_count", -1)) == 0
        and int(payload.get("final_solver_provenance_ready_count", -1)) == 0
        and payload.get("contract_ready") is True
        and payload.get("pilot_execution_ready") is True
        and payload.get("integrated_process_binding_smoke_ready") is True
        and payload.get("full_schedule_output_rehearsal_ready") is True
        and payload.get("full_schedule_output_rehearsal_status")
        == "final_driver_full_schedule_output_package_rehearsal_ready_not_final_runs"
        and int(payload.get("full_schedule_total_seed_schedule_rows", -1) or -1)
        == 90000
        and int(payload.get("full_schedule_expected_schedule_rows_per_case", -1) or -1)
        == 10000
        and payload.get("full_schedule_bookkeeping_rehearsal") is True
        and payload.get("full_schedule_sampled_schedule_only") is False
        and payload.get("full_schedule_physics_values_are_schema_rehearsal") is True
        and payload.get("binding_readiness_ready") is True
        and payload.get("writes_manifest_final_solver_provenance") is False
        and payload.get("manifest_final_solver_provenance_files_written") is False
        and payload.get("final_particle_grid_bound") is False
        and payload.get("final_run_validated") is False
        and payload.get("launch_allowed") is False
        and all(case.get("validation_error_count") == 0 for case in cases)
        and all(case.get("final_solver_provenance_ready") is False for case in cases)
        and all(
            case.get("writes_manifest_final_solver_provenance") is False
            for case in cases
        )
    )
    return component(
        "final_solver_provenance_rehearsal",
        "final_runs",
        "Final-solver provenance rehearsal",
        "pass" if ready else "fail",
        "The executable pilot path must prove that final-solver provenance can be shaped without writing promotable final-run evidence.",
        path,
        (
            "The rehearsal builds contract-shaped per-case provenance templates from the guarded pilot and integrated process/binding smoke while keeping final provenance-ready cases at zero and writing nothing to the manifest final_solver_provenance.json paths."
            if ready
            else "The provenance rehearsal is missing required pilot evidence, overclaims promotable final provenance, or writes to a protected final-run path."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "scope": payload.get("scope", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "ready_case_count": payload.get("ready_case_count", "missing"),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
            "pilot_execution_ready": payload.get(
                "pilot_execution_ready", "missing"
            ),
            "integrated_process_binding_smoke_ready": payload.get(
                "integrated_process_binding_smoke_ready", "missing"
            ),
            "full_schedule_output_rehearsal_ready": payload.get(
                "full_schedule_output_rehearsal_ready", "missing"
            ),
            "full_schedule_total_seed_schedule_rows": payload.get(
                "full_schedule_total_seed_schedule_rows", "missing"
            ),
            "full_schedule_bookkeeping_rehearsal": payload.get(
                "full_schedule_bookkeeping_rehearsal", "missing"
            ),
            "full_schedule_sampled_schedule_only": payload.get(
                "full_schedule_sampled_schedule_only", "missing"
            ),
            "binding_readiness_ready": payload.get(
                "binding_readiness_ready", "missing"
            ),
            "final_solver_provenance_ready_count": payload.get(
                "final_solver_provenance_ready_count", "missing"
            ),
            "writes_manifest_final_solver_provenance": payload.get(
                "writes_manifest_final_solver_provenance", "missing"
            ),
            "would_fail_final_validator_reason": payload.get(
                "would_fail_final_validator_reason", "missing"
            ),
        },
    )


def final_binding_readiness_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_binding_readiness",
            "solver_integration",
            "Partial final-solver binding readiness",
            "missing",
            "Known final WarpX binding surfaces must be accounted for before launching final paper runs.",
            path,
            "The final binding readiness report is missing.",
        )

    ready_surfaces = set(payload.get("ready_final_solver_surfaces", []))
    native_smoke_surfaces = set(payload.get("native_smoke_ready_final_solver_surfaces", []))
    unbound_surfaces = set(payload.get("unbound_final_solver_surfaces", []))
    auxiliary_surfaces = set(payload.get("auxiliary_ready_surfaces", []))
    all_final_surfaces = {
        "warpx_particle_array_injection",
        "warpx_particle_push_state_readback",
        "warpx_charge_current_deposition_arrays",
        "warpx_paper_grid_field_read_write",
        "openpmd_final_diagnostic_writer",
    }
    expected_ready: set[str] = set()
    expected_unbound = all_final_surfaces
    ready = (
        payload.get("status")
        == "final_binding_readiness_native_smokes_ready_final_particle_grid_unbound"
        and payload.get("scope")
        == "binding_readiness_only_not_final_solver_runs_not_paper_promotion"
        and int(payload.get("validation_error_count", -1)) == 0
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
        and ready_surfaces == expected_ready
        and native_smoke_surfaces == all_final_surfaces
        and unbound_surfaces == expected_unbound
        and "validator_style_grid_output_package_writer" in auxiliary_surfaces
        and ready_surfaces.isdisjoint(unbound_surfaces)
        and ready_surfaces | unbound_surfaces == all_final_surfaces
    )
    return component(
        "final_binding_readiness",
        "solver_integration",
        "Partial final-solver binding readiness",
        "pass" if ready else "fail",
        "Known final WarpX binding surfaces must be accounted for before launching final paper runs.",
        path,
        (
            "The RAM-light binding audit marks native smoke evidence for weighted particle injection, push readback, deposition readback, openPMD readback, and paper-grid field read/write, while correctly keeping all final solver surfaces unbound until the executable particle/grid driver exists."
            if ready
            else "The binding audit is missing, over-claims final binding from smoke evidence, or leaves a final surface unaccounted."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "scope": payload.get("scope", "missing"),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
            "particle_container_injection_readback_ready": payload.get(
                "particle_container_injection_readback_ready", "missing"
            ),
            "charge_current_deposition_arrays_ready": payload.get(
                "charge_current_deposition_arrays_ready", "missing"
            ),
            "openpmd_final_diagnostic_writer_ready": payload.get(
                "openpmd_final_diagnostic_writer_ready", "missing"
            ),
            "combined_particle_grid_binding_smoke_ready": payload.get(
                "combined_particle_grid_binding_smoke_ready", "missing"
            ),
            "integrated_process_binding_smoke_ready": payload.get(
                "integrated_process_binding_smoke_ready", "missing"
            ),
            "ready_final_solver_surfaces": sorted(ready_surfaces),
            "native_smoke_ready_final_solver_surfaces": sorted(native_smoke_surfaces),
            "unbound_final_solver_surfaces": sorted(unbound_surfaces),
            "auxiliary_ready_surfaces": sorted(auxiliary_surfaces),
            "final_particle_grid_bound": payload.get(
                "final_particle_grid_bound", "missing"
            ),
        },
    )


def final_binding_work_order_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_binding_work_order",
            "solver_integration",
            "Final particle/grid binding work order",
            "missing",
            "Each unbound final particle/grid surface must have an implementation task and acceptance gate before final launch approval.",
            path,
            "The final binding work order is missing.",
        )

    tasks = payload.get("tasks", [])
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
    ready = (
        payload.get("status") == "final_binding_work_order_ready_not_final_bound"
        and payload.get("scope")
        == "binding_work_order_only_not_final_solver_runs_not_paper_promotion"
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("validation_error_count", -1)) == 0
        and payload.get("work_order_ready") is True
        and int(payload.get("task_count", 0) or 0) == 6
        and int(payload.get("surface_task_count", 0) or 0) == 5
        and int(payload.get("aggregate_task_count", 0) or 0) == 1
        and int(payload.get("native_smoke_ready_surface_count", 0) or 0) == 5
        and int(payload.get("ready_final_solver_surface_count", -1)) == 0
        and int(payload.get("unbound_final_solver_surface_count", 0) or 0) == 5
        and payload.get("final_particle_grid_bound") is False
        and payload.get("launch_allowed") is False
        and payload.get("would_start_warpx") is False
        and payload.get("would_allocate_simulation_arrays") is False
        and payload.get("would_write_final_solver_provenance") is False
        and payload.get("would_promote_manifest") is False
        and payload.get("required_before_launch_clearance") is True
        and required_task_ids.issubset(task_ids)
        and required_blockers.issubset(launch_blockers)
        and len(tasks) == 6
        and all(task.get("native_smoke_ready") is True for task in tasks)
        and all(task.get("current_binding_ready") is False for task in tasks)
        and all(task.get("currently_unbound") is True for task in tasks)
    )
    return component(
        "final_binding_work_order",
        "solver_integration",
        "Final particle/grid binding work order",
        "pass" if ready else "fail",
        "Each unbound final particle/grid surface must have an implementation task and acceptance gate before final launch approval.",
        path,
        (
            "The work order maps all five unbound final solver surfaces plus the aggregate particle/grid binding task to implementation targets, supporting native smoke evidence, launch blockers, and final acceptance gates without claiming binding."
            if ready
            else "The final binding work order is missing, incomplete, executable by default, or overclaims final binding readiness."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "task_count": payload.get("task_count", "missing"),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
            "native_smoke_ready_surface_count": payload.get(
                "native_smoke_ready_surface_count", "missing"
            ),
            "ready_final_solver_surface_count": payload.get(
                "ready_final_solver_surface_count", "missing"
            ),
            "unbound_final_solver_surface_count": payload.get(
                "unbound_final_solver_surface_count", "missing"
            ),
            "final_particle_grid_bound": payload.get(
                "final_particle_grid_bound", "missing"
            ),
            "task_ids": sorted(task_ids),
            "launch_blockers": sorted(launch_blockers),
        },
    )


def final_binding_implementation_trace_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_binding_implementation_trace",
            "solver_integration",
            "Final particle/grid binding implementation trace",
            "missing",
            "Every final binding work-order task must trace to an explicit guarded final-driver route before final launch approval.",
            path,
            "The final binding implementation trace is missing.",
        )

    traces = payload.get("traces", [])
    task_ids = {str(trace.get("task_id")) for trace in traces}
    surface_ids = {str(trace.get("surface_id")) for trace in traces}
    launch_blockers = {str(trace.get("launch_blocker")) for trace in traces}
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
    ready = (
        payload.get("status")
        == "final_binding_implementation_trace_ready_not_final_bound"
        and payload.get("scope")
        == "implementation_trace_only_not_final_solver_runs_not_paper_promotion"
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("validation_error_count", -1)) == 0
        and payload.get("implementation_trace_ready") is True
        and int(payload.get("trace_count", 0) or 0) == 6
        and int(payload.get("ready_trace_count", 0) or 0) == 6
        and int(payload.get("adapter_contract_count", 0) or 0) == 6
        and int(payload.get("adapter_contract_ready_count", 0) or 0) == 6
        and int(payload.get("adapter_contract_callable_now_count", -1)) == 0
        and payload.get("post_clearance_adapter_contracts_ready") is True
        and int(payload.get("surface_trace_count", 0) or 0) == 5
        and int(payload.get("aggregate_trace_count", 0) or 0) == 1
        and int(payload.get("native_smoke_ready_surface_count", 0) or 0) == 5
        and int(payload.get("ready_final_solver_surface_count", -1)) == 0
        and int(payload.get("unbound_final_solver_surface_count", 0) or 0) == 5
        and payload.get("final_particle_grid_bound") is False
        and payload.get("launch_allowed") is False
        and payload.get("would_start_warpx") is False
        and payload.get("would_allocate_simulation_arrays") is False
        and payload.get("would_write_final_solver_provenance") is False
        and payload.get("would_promote_manifest") is False
        and payload.get("final_run_validated") is False
        and payload.get("guarded_pilot_ready") is True
        and task_ids == required_task_ids
        and surface_ids == required_surfaces
        and launch_blockers == required_blockers
        and len(traces) == 6
        and all(
            trace.get("implementation_trace_ready") is True for trace in traces
        )
        and all(trace.get("adapter_contract_ready") is True for trace in traces)
        and all(trace.get("adapter_callable_now") is False for trace in traces)
        and all(trace.get("native_smoke_ready") is True for trace in traces)
        and all(trace.get("current_binding_ready") is False for trace in traces)
        and all(trace.get("currently_unbound") is True for trace in traces)
        and all(not trace.get("missing_driver_symbols") for trace in traces)
        and all(not trace.get("missing_pilot_evidence_keys") for trace in traces)
    )
    return component(
        "final_binding_implementation_trace",
        "solver_integration",
        "Final particle/grid binding implementation trace",
        "pass" if ready else "fail",
        "Every final binding work-order task must trace to an explicit guarded final-driver route before final launch approval.",
        path,
        (
            "The trace maps all six binding tasks to guarded driver symbols and pilot evidence keys, while keeping every final particle/grid surface unbound until real final-paper evidence exists."
            if ready
            else "The final binding implementation trace is missing, incomplete, detached from the driver, or overclaims final binding readiness."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "trace_count": payload.get("trace_count", "missing"),
            "ready_trace_count": payload.get("ready_trace_count", "missing"),
            "adapter_contract_count": payload.get(
                "adapter_contract_count", "missing"
            ),
            "adapter_contract_ready_count": payload.get(
                "adapter_contract_ready_count", "missing"
            ),
            "adapter_contract_callable_now_count": payload.get(
                "adapter_contract_callable_now_count", "missing"
            ),
            "post_clearance_adapter_contracts_ready": payload.get(
                "post_clearance_adapter_contracts_ready", "missing"
            ),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
            "ready_final_solver_surface_count": payload.get(
                "ready_final_solver_surface_count", "missing"
            ),
            "unbound_final_solver_surface_count": payload.get(
                "unbound_final_solver_surface_count", "missing"
            ),
            "final_particle_grid_bound": payload.get(
                "final_particle_grid_bound", "missing"
            ),
            "task_ids": sorted(task_ids),
            "surface_ids": sorted(surface_ids),
            "launch_blockers": sorted(launch_blockers),
        },
    )


def final_bound_surface_acceptance_tests_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_bound_surface_acceptance_tests",
            "solver_integration",
            "Final-bound surface acceptance tests",
            "missing",
            "Every future final-bound particle/grid/openPMD surface must have explicit acceptance tests before it can be marked ready.",
            path,
            "The final-bound surface acceptance-test ledger is missing.",
        )

    tests = payload.get("acceptance_tests", [])
    surfaces = payload.get("surfaces", [])
    surface_ids = {str(surface.get("surface_id")) for surface in surfaces}
    required_surfaces = {
        "warpx_particle_array_injection",
        "warpx_particle_push_state_readback",
        "warpx_charge_current_deposition_arrays",
        "warpx_paper_grid_field_read_write",
        "openpmd_final_diagnostic_writer",
        "final_particle_grid_bound",
    }
    ready = (
        payload.get("status") == "final_bound_surface_acceptance_tests_ready_not_executed"
        and payload.get("scope")
        == "acceptance_tests_only_not_final_solver_runs_not_paper_promotion"
        and payload.get("acceptance_definitions_ready") is True
        and int(payload.get("validation_error_count", -1)) == 0
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("surface_count", 0) or 0) == 6
        and int(payload.get("acceptance_test_count", 0) or 0) == 18
        and int(payload.get("accepted_final_surface_count", -1)) == 0
        and payload.get("surface_acceptance_proven") is False
        and payload.get("final_particle_grid_bound") is False
        and int(payload.get("ready_final_solver_surface_count", -1)) == 0
        and int(payload.get("unbound_final_solver_surface_count", 0) or 0) == 5
        and payload.get("launch_allowed") is False
        and payload.get("would_start_warpx") is False
        and payload.get("would_allocate_simulation_arrays") is False
        and payload.get("would_write_final_solver_provenance") is False
        and payload.get("would_promote_manifest") is False
        and surface_ids == required_surfaces
        and all(surface.get("adapter_contract_ready") is True for surface in surfaces)
        and all(surface.get("adapter_callable_now") is False for surface in surfaces)
        and all(surface.get("surface_acceptance_proven") is False for surface in surfaces)
        and all(surface.get("surface_can_be_marked_ready") is False for surface in surfaces)
        and all(test.get("status") == "acceptance_test_defined_not_executed" for test in tests)
        and all(test.get("required_before_surface_ready") is True for test in tests)
        and all(test.get("execution_required") is True for test in tests)
        and all(test.get("test_passed") is False for test in tests)
        and all(test.get("current_evidence_is_sufficient") is False for test in tests)
        and all(test.get("launch_allowed") is False for test in tests)
        and all(test.get("would_start_warpx") is False for test in tests)
        and all(test.get("would_allocate_simulation_arrays") is False for test in tests)
        and all(test.get("would_write_final_solver_provenance") is False for test in tests)
        and all(test.get("would_promote_manifest") is False for test in tests)
    )
    return component(
        "final_bound_surface_acceptance_tests",
        "solver_integration",
        "Final-bound surface acceptance tests",
        "pass" if ready else "fail",
        "Every future final-bound particle/grid/openPMD surface must have explicit acceptance tests before it can be marked ready.",
        path,
        (
            "The acceptance-test ledger defines three final-runtime tests for each of the six binding surfaces, keeps all tests unexecuted, and forbids marking any surface ready until real final-run evidence exists."
            if ready
            else "The final-bound surface acceptance-test ledger is incomplete or overclaims runtime acceptance."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "scope": payload.get("scope", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "surface_count": payload.get("surface_count", "missing"),
            "acceptance_test_count": payload.get("acceptance_test_count", "missing"),
            "accepted_final_surface_count": payload.get(
                "accepted_final_surface_count", "missing"
            ),
            "surface_acceptance_proven": payload.get(
                "surface_acceptance_proven", "missing"
            ),
            "final_particle_grid_bound": payload.get(
                "final_particle_grid_bound", "missing"
            ),
            "ready_final_solver_surface_count": payload.get(
                "ready_final_solver_surface_count", "missing"
            ),
            "unbound_final_solver_surface_count": payload.get(
                "unbound_final_solver_surface_count", "missing"
            ),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
            "surface_ids": sorted(surface_ids),
            "launch_allowed": payload.get("launch_allowed", "missing"),
        },
    )


def final_runtime_hook_readiness_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_runtime_hook_readiness",
            "solver_integration",
            "Final runtime hook readiness",
            "missing",
            "The final runtime hook surface must be implemented as reference-backed callbacks before full particle-grid binding can be completed.",
            path,
            "The final runtime hook readiness report is missing.",
        )

    hooks = payload.get("hooks", [])
    required_surfaces = {
        "warpx_particle_array_injection",
        "warpx_particle_push_state_readback",
        "warpx_charge_current_deposition_arrays",
        "warpx_paper_grid_field_read_write",
        "openpmd_final_diagnostic_writer",
    }
    ready_surfaces = set(payload.get("ready_final_solver_surfaces", []))
    native_smoke_surfaces = set(payload.get("native_smoke_ready_final_solver_surfaces", []))
    unbound_surfaces = set(payload.get("unbound_final_solver_surfaces", []))
    surfaces_accounted = required_surfaces == (ready_surfaces | unbound_surfaces)
    surface_state_ok = (
        not ready_surfaces
        and unbound_surfaces == required_surfaces
        and native_smoke_surfaces == required_surfaces
        and payload.get("final_binding_smoke_readiness_ready") is True
        and payload.get("final_binding_readiness_ready") is False
    )
    ready = (
        payload.get("status")
        == "final_runtime_hooks_reference_aggregate_ready_not_warpx_bound"
        and payload.get("scope")
        == "runtime_hook_readiness_only_not_final_solver_runs_not_paper_promotion"
        and int(payload.get("hook_count", 0) or 0) == 7
        and int(payload.get("ready_hook_count", 0) or 0) == 7
        and int(payload.get("validation_error_count", -1)) == 0
        and payload.get("required_contract_steps_present") is True
        and payload.get("hook_order_matches_contract") is True
        and payload.get("native_research_process_smoke_ready") is True
        and payload.get("final_particle_grid_bound") is False
        and payload.get("launch_allowed") is False
        and payload.get("single_real_electron_records_allowed") is False
        and payload.get("particle_arrays_allocated_by_reference_path") is False
        and surfaces_accounted
        and surface_state_ok
        and len(hooks) == 7
        and all(hook.get("status") == "pass" for hook in hooks)
    )
    return component(
        "final_runtime_hook_readiness",
        "solver_integration",
        "Final runtime hook readiness",
        "pass" if ready else "fail",
        "The final runtime hook surface must be implemented as reference-backed callbacks before full particle-grid binding can be completed.",
        path,
        (
            "The seven required runtime hooks are available through a stable module and have native PyWarpX/libwarpx reference-process smoke evidence, while provenance-producing executable final runs remain explicitly blocked."
            if ready
            else "The runtime hook readiness report is incomplete or incorrectly claims final particle-grid binding."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "scope": payload.get("scope", "missing"),
            "hook_count": payload.get("hook_count", "missing"),
            "ready_hook_count": payload.get("ready_hook_count", "missing"),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
            "native_research_process_smoke_ready": payload.get(
                "native_research_process_smoke_ready", "missing"
            ),
            "final_particle_grid_bound": payload.get(
                "final_particle_grid_bound", "missing"
            ),
            "final_binding_readiness_status": payload.get(
                "final_binding_readiness_status", "missing"
            ),
            "ready_final_solver_surfaces": sorted(ready_surfaces),
            "native_smoke_ready_final_solver_surfaces": sorted(native_smoke_surfaces),
            "unbound_final_solver_surfaces": sorted(unbound_surfaces),
        },
    )


def final_run_execution_plan_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_run_execution_plan",
            "final_runs",
            "RAM-safe final-run execution plan",
            "missing",
            "A non-executing final-run plan must bind every paper case to frozen inputs, output directories, provenance paths, and launch blockers.",
            path,
            "The RAM-safe final-run execution plan is missing.",
        )

    cases = payload.get("cases", [])
    blockers = set(payload.get("remaining_launch_blockers", []))
    prelaunch_blockers = set(payload.get("prelaunch_blockers", []))
    postrun_promotion_blockers = set(payload.get("postrun_promotion_blockers", []))
    runtime_binding_evidence_blockers = set(
        payload.get("runtime_binding_evidence_blockers", [])
    )
    phase_counts = payload.get("blocker_phase_counts", {})
    resource_status = payload.get("resource_budget_readiness_status")
    try:
        guarded_pilot_macro_particles = int(
            payload.get("guarded_pilot_macro_particles")
        )
    except (TypeError, ValueError):
        guarded_pilot_macro_particles = -1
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
    required_prelaunch_blockers = required_blockers - required_postrun_promotion_blockers
    ready = (
        payload.get("status") == "final_run_execution_plan_ready_not_executed"
        and payload.get("scope")
        == "execution_plan_only_not_final_solver_runs_not_paper_promotion"
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("plan_ready_case_count", 0) or 0) == 9
        and int(payload.get("validation_error_count", -1)) == 0
        and payload.get("launch_allowed") is False
        and payload.get("default_action") == "do_not_execute_final_runs"
        and payload.get("required_after_real_run_commands")
        == required_after_real_run_commands
        and int(payload.get("required_after_real_run_command_count", 0) or 0)
        == len(required_after_real_run_commands)
        and payload.get("runtime_hook_readiness_status")
        == "final_runtime_hooks_reference_aggregate_ready_not_warpx_bound"
        and payload.get("final_particle_grid_bound") is False
        and payload.get("plan_generation_allocates_simulation_arrays") is False
        and payload.get("single_real_electron_records_allowed") is False
        and payload.get("macro_particle_caps_preserved") is True
        and payload.get("final_bound_adapter_contract_smoke_ready") is True
        and payload.get("final_bound_adapter_contract_smoke_status")
        == "final_driver_adapter_contract_smoke_ready_not_final_bound"
        and int(
            payload.get(
                "final_bound_adapter_contract_smoke_function_invoked_count", 0
            )
            or 0
        )
        == 6
        and int(
            payload.get("final_bound_adapter_contract_smoke_ready_count", 0) or 0
        )
        == 6
        and int(
            payload.get("final_bound_adapter_contract_smoke_callable_now_count", -1)
        )
        == 0
        and int(
            payload.get(
                "final_bound_adapter_contract_smoke_attempts_execution_count", -1
            )
        )
        == 0
        and payload.get("resource_budget_estimate_ready") is True
        and payload.get("final_solver_provenance_rehearsal_ready") is True
        and payload.get("final_solver_provenance_rehearsal_status")
        == "final_solver_provenance_rehearsal_ready_not_final_runs"
        and payload.get("final_solver_provenance_rehearsal_full_schedule_ready")
        is True
        and payload.get("final_solver_provenance_rehearsal_full_schedule_status")
        == "final_driver_full_schedule_output_package_rehearsal_ready_not_final_runs"
        and int(
            payload.get(
                "final_solver_provenance_rehearsal_full_schedule_total_seed_rows",
                0,
            )
            or 0
        )
        == 90_000
        and int(
            payload.get(
                "final_solver_provenance_rehearsal_full_schedule_rows_per_case",
                0,
            )
            or 0
        )
        == 10_000
        and payload.get("final_solver_provenance_rehearsal_full_schedule_bookkeeping")
        is True
        and payload.get(
            "final_solver_provenance_rehearsal_full_schedule_sampled_schedule_only"
        )
        is False
        and payload.get(
            "final_solver_provenance_rehearsal_physics_values_are_schema_rehearsal"
        )
        is True
        and payload.get("guarded_pilot_execution_ready") is True
        and payload.get("guarded_pilot_execution_status")
        == "final_driver_ram_light_binding_pilot_ready_not_final_runs"
        and 0 < guarded_pilot_macro_particles <= 100
        and payload.get("guarded_pilot_output_package_rehearsal_ready") is True
        and payload.get("guarded_pilot_output_package_rehearsal_status")
        == "final_driver_output_package_rehearsal_ready_not_final_runs"
        and int(
            payload.get("guarded_pilot_output_package_rehearsal_case_count", 0)
            or 0
        )
        == 9
        and int(
            payload.get(
                "guarded_pilot_output_package_rehearsal_required_file_count", 0
            )
            or 0
        )
        == 63
        and payload.get(
            "guarded_pilot_output_package_rehearsal_sampled_schedule_only"
        )
        is True
        and payload.get(
            "guarded_pilot_full_schedule_output_package_rehearsal_ready"
        )
        is True
        and payload.get(
            "guarded_pilot_full_schedule_output_package_rehearsal_status"
        )
        == "final_driver_full_schedule_output_package_rehearsal_ready_not_final_runs"
        and int(
            payload.get(
                "guarded_pilot_full_schedule_output_package_rehearsal_case_count",
                0,
            )
            or 0
        )
        == 9
        and int(
            payload.get(
                "guarded_pilot_full_schedule_output_package_rehearsal_required_file_count",
                0,
            )
            or 0
        )
        == 63
        and int(
            payload.get(
                "guarded_pilot_full_schedule_output_package_rehearsal_total_seed_schedule_rows",
                0,
            )
            or 0
        )
        == 90_000
        and payload.get(
            "guarded_pilot_full_schedule_output_package_rehearsal_full_schedule_bookkeeping"
        )
        is True
        and payload.get(
            "guarded_pilot_full_schedule_output_package_rehearsal_physics_values_are_schema_rehearsal"
        )
        is True
        and payload.get("final_paper_execute_guard_ready") is True
        and payload.get("final_paper_execute_guard_status")
        == "final_driver_final_paper_run_refused_prerequisites_missing"
        and int(payload.get("final_paper_execute_guard_exit_code", -1) or -1) == 2
        and payload.get("final_paper_execute_guard_launch_allowed") is False
        and payload.get("final_paper_execute_guard_refusal_expected") is True
        and payload.get("final_paper_execute_guard_resource_admission_status")
        == "final_resource_admission_guard_ready_refused_no_token_not_final_runs"
        and payload.get("final_paper_execute_guard_resource_admission_allowed")
        is False
        and payload.get("final_paper_execute_guard_approval_token_present") is False
        and payload.get("final_paper_execute_guard_launch_allowed_after_prelaunch_clearance") is False
        and payload.get("final_paper_execute_guard_prelaunch_blockers_block_launch") is True
        and payload.get("final_paper_execute_guard_postrun_promotion_blockers_block_launch") is False
        and payload.get("final_paper_execute_mode_available") is False
        and payload.get("launch_allowed_after_prelaunch_clearance") is False
        and payload.get("prelaunch_blockers_block_launch") is True
        and payload.get("postrun_promotion_blockers_block_launch") is False
        and resource_status
        in {
            "final_resource_budget_estimated_approval_required_not_final_runs",
            "final_resource_budget_approved_not_executed",
        }
        and float(payload.get("resource_budget_serial_conservative_peak_gib", 0.0) or 0.0)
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
        and len(cases) == 9
        and all(case.get("launch_allowed") is False for case in cases)
        and all(
            set(case.get("prelaunch_blockers", []))
            == required_prelaunch_blockers
            for case in cases
        )
        and all(
            set(case.get("runtime_binding_evidence_blockers", []))
            == required_runtime_binding_evidence_blockers
            for case in cases
        )
        and all(
            set(case.get("postrun_promotion_blockers", []))
            == required_postrun_promotion_blockers
            for case in cases
        )
        and all(
            case.get("status") == "final_run_execution_plan_case_ready_not_executed"
            for case in cases
        )
        and all(
            case.get("required_after_real_run_commands")
            == required_after_real_run_commands
            for case in cases
        )
        and all(
            int(case.get("required_after_real_run_command_count", 0) or 0)
            == len(required_after_real_run_commands)
            for case in cases
        )
        and all(int(case.get("nominal_grid_cells", 0) or 0) == 144_000 for case in cases)
        and all(int(case.get("nominal_time_steps", 0) or 0) == 668 for case in cases)
        and all(
            int(case.get("max_active_electron_macro_particles", 0) or 0) <= 10_000
            for case in cases
        )
        and all(
            int(case.get("max_active_photon_macro_particles", 0) or 0) <= 10_000
            for case in cases
        )
    )
    return component(
        "final_run_execution_plan",
        "final_runs",
        "RAM-safe final-run execution plan",
        "pass" if ready else "fail",
        "A non-executing final-run plan must bind every paper case to frozen inputs, output directories, provenance paths, and launch blockers.",
        path,
        (
            "The execution plan maps all nine paper cases to frozen RZ inputs, fixed seed schedules, run directories, final_solver_provenance.json paths, dry-run commands, nominal grid/step budgets, and launch blockers while keeping final-run launch disabled."
            if ready
            else "The final-run execution plan is incomplete, executable by default, or missing RAM/non-promotion safeguards."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "scope": payload.get("scope", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "plan_ready_case_count": payload.get(
                "plan_ready_case_count", "missing"
            ),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
            "launch_allowed": payload.get("launch_allowed", "missing"),
            "default_action": payload.get("default_action", "missing"),
            "required_after_real_run_command_count": payload.get(
                "required_after_real_run_command_count", "missing"
            ),
            "runtime_hook_readiness_status": payload.get(
                "runtime_hook_readiness_status", "missing"
            ),
            "final_particle_grid_bound": payload.get(
                "final_particle_grid_bound", "missing"
            ),
            "final_bound_adapter_contract_smoke_ready": payload.get(
                "final_bound_adapter_contract_smoke_ready", "missing"
            ),
            "final_bound_adapter_contract_smoke_status": payload.get(
                "final_bound_adapter_contract_smoke_status", "missing"
            ),
            "final_bound_adapter_contract_smoke_function_invoked_count": (
                payload.get(
                    "final_bound_adapter_contract_smoke_function_invoked_count",
                    "missing",
                )
            ),
            "final_bound_adapter_contract_smoke_ready_count": payload.get(
                "final_bound_adapter_contract_smoke_ready_count", "missing"
            ),
            "final_bound_adapter_contract_smoke_callable_now_count": payload.get(
                "final_bound_adapter_contract_smoke_callable_now_count", "missing"
            ),
            "remaining_launch_blockers": sorted(blockers),
            "prelaunch_blockers": sorted(prelaunch_blockers),
            "postrun_promotion_blockers": sorted(postrun_promotion_blockers),
            "blocker_phase_counts": phase_counts,
            "final_solver_provenance_rehearsal_status": payload.get(
                "final_solver_provenance_rehearsal_status", "missing"
            ),
            "final_solver_provenance_rehearsal_ready": payload.get(
                "final_solver_provenance_rehearsal_ready", "missing"
            ),
            "final_solver_provenance_rehearsal_full_schedule_ready": payload.get(
                "final_solver_provenance_rehearsal_full_schedule_ready", "missing"
            ),
            "final_solver_provenance_rehearsal_full_schedule_total_seed_rows": payload.get(
                "final_solver_provenance_rehearsal_full_schedule_total_seed_rows",
                "missing",
            ),
            "final_solver_provenance_rehearsal_full_schedule_bookkeeping": payload.get(
                "final_solver_provenance_rehearsal_full_schedule_bookkeeping",
                "missing",
            ),
            "guarded_pilot_execution_ready": payload.get(
                "guarded_pilot_execution_ready", "missing"
            ),
            "guarded_pilot_execution_status": payload.get(
                "guarded_pilot_execution_status", "missing"
            ),
            "guarded_pilot_macro_particles": guarded_pilot_macro_particles,
            "guarded_pilot_output_package_rehearsal_ready": payload.get(
                "guarded_pilot_output_package_rehearsal_ready", "missing"
            ),
            "guarded_pilot_output_package_rehearsal_status": payload.get(
                "guarded_pilot_output_package_rehearsal_status", "missing"
            ),
            "guarded_pilot_output_package_rehearsal_case_count": payload.get(
                "guarded_pilot_output_package_rehearsal_case_count", "missing"
            ),
            "guarded_pilot_output_package_rehearsal_required_file_count": (
                payload.get(
                    "guarded_pilot_output_package_rehearsal_required_file_count",
                    "missing",
                )
            ),
            "guarded_pilot_output_package_rehearsal_sampled_schedule_only": (
                payload.get(
                    "guarded_pilot_output_package_rehearsal_sampled_schedule_only",
                    "missing",
                )
            ),
            "guarded_pilot_full_schedule_output_package_rehearsal_ready": (
                payload.get(
                    "guarded_pilot_full_schedule_output_package_rehearsal_ready",
                    "missing",
                )
            ),
            "guarded_pilot_full_schedule_output_package_rehearsal_status": (
                payload.get(
                    "guarded_pilot_full_schedule_output_package_rehearsal_status",
                    "missing",
                )
            ),
            "guarded_pilot_full_schedule_output_package_rehearsal_case_count": (
                payload.get(
                    "guarded_pilot_full_schedule_output_package_rehearsal_case_count",
                    "missing",
                )
            ),
            "guarded_pilot_full_schedule_output_package_rehearsal_required_file_count": (
                payload.get(
                    "guarded_pilot_full_schedule_output_package_rehearsal_required_file_count",
                    "missing",
                )
            ),
            "guarded_pilot_full_schedule_output_package_rehearsal_total_seed_schedule_rows": (
                payload.get(
                    "guarded_pilot_full_schedule_output_package_rehearsal_total_seed_schedule_rows",
                    "missing",
                )
            ),
            "guarded_pilot_full_schedule_output_package_rehearsal_full_schedule_bookkeeping": (
                payload.get(
                    "guarded_pilot_full_schedule_output_package_rehearsal_full_schedule_bookkeeping",
                    "missing",
                )
            ),
            "guarded_pilot_full_schedule_output_package_rehearsal_physics_values_are_schema_rehearsal": (
                payload.get(
                    "guarded_pilot_full_schedule_output_package_rehearsal_physics_values_are_schema_rehearsal",
                    "missing",
                )
            ),
            "final_paper_execute_guard_ready": payload.get(
                "final_paper_execute_guard_ready", "missing"
            ),
            "final_paper_execute_guard_status": payload.get(
                "final_paper_execute_guard_status", "missing"
            ),
            "final_paper_execute_guard_exit_code": payload.get(
                "final_paper_execute_guard_exit_code", "missing"
            ),
            "final_paper_execute_guard_resource_admission_status": payload.get(
                "final_paper_execute_guard_resource_admission_status", "missing"
            ),
            "final_paper_execute_guard_resource_admission_allowed": payload.get(
                "final_paper_execute_guard_resource_admission_allowed", "missing"
            ),
            "final_paper_execute_guard_approval_token_present": payload.get(
                "final_paper_execute_guard_approval_token_present", "missing"
            ),
            "final_paper_execute_guard_launch_allowed_after_prelaunch_clearance": payload.get(
                "final_paper_execute_guard_launch_allowed_after_prelaunch_clearance",
                "missing",
            ),
            "final_paper_execute_guard_prelaunch_blockers_block_launch": payload.get(
                "final_paper_execute_guard_prelaunch_blockers_block_launch",
                "missing",
            ),
            "final_paper_execute_guard_postrun_promotion_blockers_block_launch": payload.get(
                "final_paper_execute_guard_postrun_promotion_blockers_block_launch",
                "missing",
            ),
            "final_paper_execute_mode_available": payload.get(
                "final_paper_execute_mode_available", "missing"
            ),
            "launch_allowed_after_prelaunch_clearance": payload.get(
                "launch_allowed_after_prelaunch_clearance", "missing"
            ),
            "prelaunch_blockers_block_launch": payload.get(
                "prelaunch_blockers_block_launch", "missing"
            ),
            "postrun_promotion_blockers_block_launch": payload.get(
                "postrun_promotion_blockers_block_launch", "missing"
            ),
            "resource_budget_readiness_status": resource_status,
            "resource_budget_estimate_ready": payload.get(
                "resource_budget_estimate_ready", "missing"
            ),
            "resource_budget_explicitly_approved": payload.get(
                "resource_budget_explicitly_approved", "missing"
            ),
            "resource_budget_serial_conservative_peak_gib": payload.get(
                "resource_budget_serial_conservative_peak_gib", "missing"
            ),
        },
    )


def final_resource_budget_readiness_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_resource_budget_readiness",
            "final_runs",
            "RAM-safe final-run resource budget estimate",
            "missing",
            "A conservative resource estimate must exist before any final paper run can be approved.",
            path,
            "The final resource budget readiness report is missing.",
        )

    cases = payload.get("cases", [])
    ready = (
        payload.get("status")
        == "final_resource_budget_estimated_approval_required_not_final_runs"
        and payload.get("scope")
        == "resource_budget_readiness_only_not_final_solver_runs_not_paper_promotion"
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("validation_error_count", -1)) == 0
        and payload.get("explicit_resource_budget_approved") is False
        and payload.get("approved_budget_sufficient") is False
        and payload.get("requires_explicit_resource_budget_before_large_run") is True
        and payload.get("resource_budget_blocker")
        == "requires_explicit_resource_budget_before_large_run"
        and payload.get("launch_allowed") is False
        and payload.get("single_real_electron_records_allowed") is False
        and payload.get("macro_particle_caps_preserved") is True
        and payload.get("per_species_macro_particle_caps_preserved") is True
        and int(payload.get("local_debug_total_macro_particle_cap", 0) or 0)
        == 10_000
        and int(payload.get("max_total_active_macro_particle_cap", 0) or 0)
        == 30_000
        and payload.get("local_debug_total_cap_preserved") is False
        and payload.get("final_quantitative_total_cap_exceeds_local_debug_policy")
        is True
        and payload.get("total_cap_requires_explicit_human_acknowledgement")
        is True
        and float(payload.get("serial_conservative_peak_gib", 0.0) or 0.0) > 0.0
        and float(payload.get("all_cases_concurrent_conservative_peak_gib", 0.0) or 0.0)
        >= float(payload.get("serial_conservative_peak_gib", 0.0) or 0.0)
        and len(cases) == 9
        and all(
            int(case.get("total_active_macro_particle_cap", 0) or 0) <= 30_000
            for case in cases
        )
        and all(
            int(case.get("local_debug_total_macro_particle_cap", 0) or 0)
            == 10_000
            for case in cases
        )
        and all(
            case.get("total_cap_exceeds_local_debug_cap") is True
            for case in cases
        )
        and all(case.get("launch_allowed") is False for case in cases)
    )
    return component(
        "final_resource_budget_readiness",
        "final_runs",
        "RAM-safe final-run resource budget estimate",
        "pass" if ready else "fail",
        "A conservative resource estimate must exist before any final paper run can be approved.",
        path,
        (
            "The resource budget ledger estimates serial and concurrent memory/disk needs, preserves the 10,000-per-species macro-particle cap, and keeps launch disabled until explicit approval is supplied."
            if ready
            else "The resource budget ledger is missing, executable by default, over cap, or not in the expected approval-required state."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
            "explicit_resource_budget_approved": payload.get(
                "explicit_resource_budget_approved", "missing"
            ),
            "approved_budget_sufficient": payload.get(
                "approved_budget_sufficient", "missing"
            ),
            "serial_conservative_peak_gib": payload.get(
                "serial_conservative_peak_gib", "missing"
            ),
            "all_cases_concurrent_conservative_peak_gib": payload.get(
                "all_cases_concurrent_conservative_peak_gib", "missing"
            ),
            "all_cases_openpmd_disk_gib": payload.get(
                "all_cases_openpmd_disk_gib", "missing"
            ),
            "local_debug_total_macro_particle_cap": payload.get(
                "local_debug_total_macro_particle_cap", "missing"
            ),
            "max_total_active_macro_particle_cap": payload.get(
                "max_total_active_macro_particle_cap", "missing"
            ),
            "final_quantitative_total_cap_exceeds_local_debug_policy": payload.get(
                "final_quantitative_total_cap_exceeds_local_debug_policy", "missing"
            ),
            "total_cap_requires_explicit_human_acknowledgement": payload.get(
                "total_cap_requires_explicit_human_acknowledgement", "missing"
            ),
            "resource_budget_blocker": payload.get(
                "resource_budget_blocker", "missing"
            ),
        },
    )


def final_resource_approval_request_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_resource_approval_request",
            "final_runs",
            "Non-approving final-run resource approval request",
            "missing",
            "A resource signoff package must state what RAM/disk budget would be needed while proving it is not an approval or launch.",
            path,
            "The final resource approval request package is missing.",
        )

    cases = payload.get("cases", [])
    non_resource_prelaunch_blockers = set(
        payload.get("remaining_non_resource_prelaunch_blockers", [])
    )
    postrun_promotion_blockers = set(
        payload.get("remaining_postrun_promotion_blockers", [])
    )
    required_postrun_promotion_blockers = {
        "final_solver_provenance_missing_until_real_run_finishes",
        "manifest_still_points_to_candidate_outputs",
    }
    required_non_resource_prelaunch_blockers = {
        "final_paper_run_guard_refuses_until_prerequisites_ready",
    }
    phase_counts = payload.get("blocker_phase_counts", {})
    ready = (
        payload.get("status")
        == "final_resource_approval_request_ready_not_approved_not_final_runs"
        and payload.get("scope")
        == "resource_approval_request_only_not_resource_approval_not_final_solver_runs"
        and payload.get("final_run_execution_plan_status")
        == "final_run_execution_plan_ready_not_executed"
        and payload.get("resource_budget_readiness_status")
        == "final_resource_budget_estimated_approval_required_not_final_runs"
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("validation_error_count", -1)) == 0
        and payload.get("approval_required_before_large_run") is True
        and payload.get("approval_request_is_approval") is False
        and payload.get("resource_approval_granted") is False
        and payload.get("explicit_resource_budget_approved") is False
        and payload.get("approved_budget_sufficient") is False
        and int(payload.get("recommended_serial_concurrency", 0) or 0) == 1
        and float(payload.get("requested_serial_ram_gib", 0.0) or 0.0) > 0.0
        and float(payload.get("requested_all_cases_concurrent_ram_gib", 0.0) or 0.0)
        >= float(payload.get("requested_serial_ram_gib", 0.0) or 0.0)
        and float(payload.get("requested_openpmd_disk_gib", 0.0) or 0.0) > 0.0
        and payload.get("resource_launch_blocker")
        == "requires_explicit_resource_budget_before_large_run"
        and non_resource_prelaunch_blockers
        == required_non_resource_prelaunch_blockers
        and postrun_promotion_blockers == required_postrun_promotion_blockers
        and phase_counts.get("prelaunch") == len(non_resource_prelaunch_blockers) + 1
        and phase_counts.get("postrun_promotion") == len(postrun_promotion_blockers)
        and payload.get("launch_allowed") is False
        and payload.get("final_run_validated") is False
        and payload.get("would_start_warpx") is False
        and payload.get("would_allocate_simulation_arrays") is False
        and payload.get("would_write_final_solver_provenance") is False
        and payload.get("single_real_electron_records_allowed") is False
        and payload.get("macro_particle_caps_preserved") is True
        and payload.get("per_species_macro_particle_caps_preserved") is True
        and int(payload.get("local_debug_total_macro_particle_cap", 0) or 0)
        == 10_000
        and int(payload.get("max_total_active_macro_particle_cap", 0) or 0)
        == 30_000
        and payload.get("local_debug_total_cap_preserved") is False
        and payload.get("final_quantitative_total_cap_exceeds_local_debug_policy")
        is True
        and payload.get("total_cap_requires_explicit_human_acknowledgement")
        is True
        and payload.get("final_paper_execute_guard_ready") is True
        and payload.get("final_paper_execute_guard_status")
        == "final_driver_final_paper_run_refused_prerequisites_missing"
        and payload.get("final_particle_grid_bound") is False
        and payload.get("final_paper_execute_mode_available") is False
        and len(cases) == 9
        and all(case.get("approval_requested") is True for case in cases)
        and all(case.get("approval_granted") is False for case in cases)
        and all(case.get("launch_allowed") is False for case in cases)
        and all(case.get("would_start_warpx") is False for case in cases)
        and all(
            int(case.get("local_debug_total_macro_particle_cap", 0) or 0)
            == 10_000
            for case in cases
        )
        and all(
            int(case.get("total_active_macro_particle_cap", 0) or 0) == 30_000
            for case in cases
        )
        and all(
            case.get("total_cap_exceeds_local_debug_cap") is True
            for case in cases
        )
        and all(
            set(case.get("non_resource_prelaunch_blockers", []))
            == required_non_resource_prelaunch_blockers
            for case in cases
        )
        and all(
            set(case.get("postrun_promotion_blockers", []))
            == required_postrun_promotion_blockers
            for case in cases
        )
        and all(
            case.get("guarded_final_paper_execute_current_status")
            == "guard_refuses_prerequisites_missing_expected"
            for case in cases
        )
    )
    return component(
        "final_resource_approval_request",
        "final_runs",
        "Non-approving final-run resource approval request",
        "pass" if ready else "fail",
        "A resource signoff package must state what RAM/disk budget would be needed while proving it is not an approval or launch.",
        path,
        (
            "The request package records serial RAM, all-cases concurrent RAM, openPMD disk needs, covered guarded commands, and remaining launch blockers while explicitly withholding approval and launch."
            if ready
            else "The resource approval request is missing, claims approval, allows launch, or is not tied to the current plan and resource estimate."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
            "approval_request_is_approval": payload.get(
                "approval_request_is_approval", "missing"
            ),
            "resource_approval_granted": payload.get(
                "resource_approval_granted", "missing"
            ),
            "requested_serial_ram_gib": payload.get(
                "requested_serial_ram_gib", "missing"
            ),
            "requested_all_cases_concurrent_ram_gib": payload.get(
                "requested_all_cases_concurrent_ram_gib", "missing"
            ),
            "requested_openpmd_disk_gib": payload.get(
                "requested_openpmd_disk_gib", "missing"
            ),
            "local_debug_total_macro_particle_cap": payload.get(
                "local_debug_total_macro_particle_cap", "missing"
            ),
            "max_total_active_macro_particle_cap": payload.get(
                "max_total_active_macro_particle_cap", "missing"
            ),
            "final_quantitative_total_cap_exceeds_local_debug_policy": payload.get(
                "final_quantitative_total_cap_exceeds_local_debug_policy", "missing"
            ),
            "total_cap_requires_explicit_human_acknowledgement": payload.get(
                "total_cap_requires_explicit_human_acknowledgement", "missing"
            ),
            "remaining_non_resource_launch_blockers": payload.get(
                "remaining_non_resource_launch_blockers", []
            ),
            "remaining_non_resource_prelaunch_blockers": sorted(
                non_resource_prelaunch_blockers
            ),
            "remaining_postrun_promotion_blockers": sorted(
                postrun_promotion_blockers
            ),
            "blocker_phase_counts": phase_counts,
            "launch_allowed": payload.get("launch_allowed", "missing"),
        },
    )


def final_resource_approval_token_template_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_resource_approval_token_template",
            "final_runs",
            "Non-approving resource approval token template",
            "missing",
            "A token template must show the exact resource approval fields while proving it is not an approval token and does not clear resource admission.",
            path,
            "The final resource approval token template is missing.",
        )

    template = payload.get("template_token_payload", {})
    unchanged_errors = set(payload.get("unchanged_template_validation_errors", []))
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
    ready = (
        payload.get("status")
        == "final_resource_approval_token_template_ready_not_approval_not_final_runs"
        and payload.get("scope")
        == "resource_approval_token_template_only_not_approval_not_final_solver_runs"
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("validation_error_count", -1)) == 0
        and payload.get("template_ready") is True
        and payload.get("template_is_approval") is False
        and payload.get("template_writes_actual_approval_token") is False
        and payload.get("actual_approval_token_present") is False
        and payload.get("approval_request_is_approval") is False
        and payload.get("approval_granted") is False
        and payload.get("explicit_resource_budget_approved") is False
        and payload.get("resource_admission_allowed") is False
        and payload.get("launch_allowed") is False
        and payload.get("would_start_warpx") is False
        and payload.get("would_allocate_simulation_arrays") is False
        and payload.get("would_write_final_solver_provenance") is False
        and payload.get("would_promote_manifest") is False
        and payload.get("final_run_validated") is False
        and payload.get("unchanged_template_would_validate") is False
        and required_unchanged_errors.issubset(unchanged_errors)
        and isinstance(payload.get("required_approval_token_schema"), dict)
        and bool(payload.get("required_approval_token_schema"))
        and template.get("approval_granted") is False
        and template.get("explicit_resource_budget_approved") is False
        and template.get("acknowledges_ram_risk") is False
        and template.get(
            "acknowledges_final_total_macro_cap_exceeds_local_debug_cap"
        )
        is False
        and template.get("acknowledges_non_resource_blockers") is False
        and template.get("acknowledges_final_runs_not_validated_yet") is False
        and int(payload.get("local_debug_total_macro_particle_cap", 0) or 0)
        == 10_000
        and int(payload.get("max_total_active_macro_particle_cap", 0) or 0)
        == 30_000
        and payload.get("final_quantitative_total_cap_exceeds_local_debug_policy")
        is True
        and payload.get("total_cap_requires_explicit_human_acknowledgement")
        is True
        and int(template.get("approved_concurrent_cases", 0) or 0) == 1
        and float(payload.get("requested_serial_ram_gib", 0.0) or 0.0) > 0.0
        and float(payload.get("requested_openpmd_disk_gib", 0.0) or 0.0) > 0.0
        and int(payload.get("current_prelaunch_blocker_count", 0) or 0) == 2
        and int(payload.get("current_postrun_promotion_blocker_count", 0) or 0)
        == 2
    )
    return component(
        "final_resource_approval_token_template",
        "final_runs",
        "Non-approving resource approval token template",
        "pass" if ready else "fail",
        "A token template must show the exact resource approval fields while proving it is not an approval token and does not clear resource admission.",
        path,
        (
            "The token template records the required signoff fields while keeping the actual approval token absent, the unchanged template invalid, and all admission/launch flags false."
            if ready
            else "The token template is missing, accidentally valid as approval, points at the real token path, or clears resource admission prematurely."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
            "template_ready": payload.get("template_ready", "missing"),
            "template_is_approval": payload.get(
                "template_is_approval", "missing"
            ),
            "template_writes_actual_approval_token": payload.get(
                "template_writes_actual_approval_token", "missing"
            ),
            "actual_approval_token_present": payload.get(
                "actual_approval_token_present", "missing"
            ),
            "resource_admission_allowed": payload.get(
                "resource_admission_allowed", "missing"
            ),
            "approval_granted": payload.get("approval_granted", "missing"),
            "explicit_resource_budget_approved": payload.get(
                "explicit_resource_budget_approved", "missing"
            ),
            "unchanged_template_would_validate": payload.get(
                "unchanged_template_would_validate", "missing"
            ),
            "unchanged_template_validation_errors": sorted(unchanged_errors),
            "local_debug_total_macro_particle_cap": payload.get(
                "local_debug_total_macro_particle_cap", "missing"
            ),
            "max_total_active_macro_particle_cap": payload.get(
                "max_total_active_macro_particle_cap", "missing"
            ),
            "total_cap_requires_explicit_human_acknowledgement": payload.get(
                "total_cap_requires_explicit_human_acknowledgement", "missing"
            ),
        },
    )


def final_resource_admission_guard_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_resource_admission_guard",
            "final_runs",
            "Fail-closed final-run resource admission guard",
            "missing",
            "A separate resource admission guard must refuse execution unless a matching explicit approval token exists.",
            path,
            "The final resource admission guard artifact is missing.",
        )

    cases = payload.get("cases", [])
    ready = (
        payload.get("status")
        == "final_resource_admission_guard_ready_refused_no_token_not_final_runs"
        and payload.get("scope")
        == "resource_admission_guard_only_not_resource_approval_not_final_solver_runs"
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("validation_error_count", -1)) == 0
        and payload.get("approval_token_present") is False
        and payload.get("approval_token_valid") is False
        and payload.get("resource_admission_allowed") is False
        and payload.get("resource_admission_refused") is True
        and payload.get("refusal_reason") == "approval_token_missing"
        and payload.get("approval_request_is_approval") is False
        and payload.get("resource_approval_granted") is False
        and payload.get("explicit_resource_budget_approved") is False
        and payload.get("approved_budget_sufficient") is False
        and payload.get("launch_allowed") is False
        and payload.get("would_start_warpx") is False
        and payload.get("would_allocate_simulation_arrays") is False
        and payload.get("would_write_final_solver_provenance") is False
        and payload.get("would_promote_manifest") is False
        and payload.get("final_run_validated") is False
        and payload.get("single_real_electron_records_allowed") is False
        and payload.get("macro_particle_caps_preserved") is True
        and int(payload.get("local_debug_total_macro_particle_cap", 0) or 0)
        == 10_000
        and int(payload.get("max_total_active_macro_particle_cap", 0) or 0)
        == 30_000
        and payload.get("final_quantitative_total_cap_exceeds_local_debug_policy")
        is True
        and payload.get("total_cap_requires_explicit_human_acknowledgement")
        is True
        and isinstance(payload.get("required_approval_token_schema"), dict)
        and payload.get("required_approval_token_schema", {}).get(
            "acknowledges_final_total_macro_cap_exceeds_local_debug_cap"
        )
        is True
        and payload.get("required_approval_token_schema", {}).get(
            "approved_concurrent_cases"
        )
        == 1
        and len(cases) == 9
        and all(case.get("resource_admission_allowed") is False for case in cases)
        and all(case.get("launch_allowed") is False for case in cases)
        and all(case.get("would_start_warpx") is False for case in cases)
        and all(
            int(case.get("local_debug_total_macro_particle_cap", 0) or 0)
            == 10_000
            for case in cases
        )
        and all(
            int(case.get("total_active_macro_particle_cap", 0) or 0) == 30_000
            for case in cases
        )
        and all(
            case.get("total_cap_exceeds_local_debug_cap") is True
            for case in cases
        )
        and all(
            case.get("resource_launch_blocker")
            == "requires_explicit_resource_budget_before_large_run"
            for case in cases
        )
    )
    return component(
        "final_resource_admission_guard",
        "final_runs",
        "Fail-closed final-run resource admission guard",
        "pass" if ready else "fail",
        "A separate resource admission guard must refuse execution unless a matching explicit approval token exists.",
        path,
        (
            "The admission guard defines the approval-token schema, validates the current request/budget, and refuses resource admission because no token is present, while launch and allocation stay disabled."
            if ready
            else "The resource admission guard is missing, admits resources without a valid token, or allows launch/allocation."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
            "approval_token_present": payload.get(
                "approval_token_present", "missing"
            ),
            "resource_admission_allowed": payload.get(
                "resource_admission_allowed", "missing"
            ),
            "resource_approval_granted": payload.get(
                "resource_approval_granted", "missing"
            ),
            "requested_serial_ram_gib": payload.get(
                "requested_serial_ram_gib", "missing"
            ),
            "requested_openpmd_disk_gib": payload.get(
                "requested_openpmd_disk_gib", "missing"
            ),
            "local_debug_total_macro_particle_cap": payload.get(
                "local_debug_total_macro_particle_cap", "missing"
            ),
            "max_total_active_macro_particle_cap": payload.get(
                "max_total_active_macro_particle_cap", "missing"
            ),
            "total_cap_requires_explicit_human_acknowledgement": payload.get(
                "total_cap_requires_explicit_human_acknowledgement", "missing"
            ),
            "launch_allowed": payload.get("launch_allowed", "missing"),
        },
    )


def final_resource_admission_rehearsal_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_resource_admission_rehearsal",
            "final_runs",
            "Temporary-token resource admission rehearsal",
            "missing",
            "A temporary-token rehearsal must prove that a valid approval token clears only the resource-admission gate, without creating the actual token or launching WarpX.",
            path,
            "The final resource admission rehearsal artifact is missing.",
        )

    ready = (
        payload.get("status")
        == "final_resource_admission_rehearsal_ready_tmp_token_admitted_not_launched"
        and payload.get("scope")
        == "resource_admission_rehearsal_only_tmp_token_not_approval_not_final_runs"
        and int(payload.get("validation_error_count", -1)) == 0
        and payload.get("tmp_token_present") is True
        and payload.get("tmp_approval_token_under_tmp") is True
        and payload.get("tmp_token_is_actual_token") is False
        and payload.get("actual_approval_token_present") is False
        and payload.get("rehearsal_guard_status")
        == "final_resource_admission_guard_admitted_not_launched"
        and payload.get("rehearsal_resource_admission_allowed") is True
        and payload.get("rehearsal_resource_approval_granted") is True
        and payload.get("rehearsal_explicit_resource_budget_approved") is True
        and payload.get("rehearsal_approved_budget_sufficient") is True
        and payload.get("rehearsal_launch_allowed") is False
        and payload.get("rehearsal_would_start_warpx") is False
        and payload.get("rehearsal_would_allocate_simulation_arrays") is False
        and payload.get("rehearsal_would_write_final_solver_provenance") is False
        and payload.get("rehearsal_would_promote_manifest") is False
        and payload.get("rehearsal_final_run_validated") is False
        and int(payload.get("rehearsal_case_count", 0) or 0) == 9
        and int(
            payload.get("rehearsal_case_resource_admission_allowed_count", 0)
            or 0
        )
        == 9
        and int(payload.get("rehearsal_case_launch_allowed_count", -1)) == 0
        and payload.get("rehearsal_token_is_user_approval") is False
        and payload.get("rehearsal_writes_actual_approval_token") is False
        and payload.get("rehearsal_attempts_execution") is False
        and int(payload.get("local_debug_total_macro_particle_cap", 0) or 0)
        == 10_000
        and int(payload.get("max_total_active_macro_particle_cap", 0) or 0)
        == 30_000
        and payload.get("total_cap_requires_explicit_human_acknowledgement")
        is True
        and float(payload.get("approved_ram_gib", 0.0) or 0.0)
        >= float(payload.get("requested_serial_ram_gib", 0.0) or 0.0)
        and float(payload.get("approved_openpmd_disk_gib", 0.0) or 0.0)
        >= float(payload.get("requested_openpmd_disk_gib", 0.0) or 0.0)
    )
    return component(
        "final_resource_admission_rehearsal",
        "final_runs",
        "Temporary-token resource admission rehearsal",
        "pass" if ready else "fail",
        "A temporary-token rehearsal must prove that a valid approval token clears only the resource-admission gate, without creating the actual token or launching WarpX.",
        path,
        (
            "The rehearsal writes a valid token only under tmp, proves the shared admission guard would admit resources, and keeps the real approval token absent with all launch/allocation/provenance flags false."
            if ready
            else "The temporary-token rehearsal is missing, fails to admit the guard path, touches the real approval token, or allows launch/allocation."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
            "tmp_token_present": payload.get("tmp_token_present", "missing"),
            "tmp_approval_token_under_tmp": payload.get(
                "tmp_approval_token_under_tmp", "missing"
            ),
            "tmp_token_is_actual_token": payload.get(
                "tmp_token_is_actual_token", "missing"
            ),
            "actual_approval_token_present": payload.get(
                "actual_approval_token_present", "missing"
            ),
            "rehearsal_guard_status": payload.get(
                "rehearsal_guard_status", "missing"
            ),
            "rehearsal_resource_admission_allowed": payload.get(
                "rehearsal_resource_admission_allowed", "missing"
            ),
            "rehearsal_launch_allowed": payload.get(
                "rehearsal_launch_allowed", "missing"
            ),
            "rehearsal_would_start_warpx": payload.get(
                "rehearsal_would_start_warpx", "missing"
            ),
            "rehearsal_case_count": payload.get(
                "rehearsal_case_count", "missing"
            ),
        },
    )


def final_dispatch_confirmation_guard_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_dispatch_confirmation_guard",
            "final_runs",
            "Fail-closed final dispatch confirmation guard",
            "missing",
            "A separate dispatch confirmation guard must refuse real final-run dispatch unless an explicit confirmation token exists.",
            path,
            "The final dispatch confirmation guard artifact is missing.",
        )

    cases = payload.get("cases", [])
    unchanged_errors = set(payload.get("unchanged_template_validation_errors", []))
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
    template = payload.get("template_token_payload", {})
    ready = (
        payload.get("status")
        == "final_dispatch_confirmation_guard_ready_refused_no_token_not_final_runs"
        and payload.get("scope")
        == "dispatch_confirmation_guard_only_not_execution_not_final_promotion"
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("validation_error_count", -1)) == 0
        and payload.get("dispatch_confirmation_token_present") is False
        and payload.get("dispatch_confirmation_token_valid") is False
        and payload.get("dispatch_confirmation_allowed") is False
        and payload.get("dispatch_confirmation_refused") is True
        and payload.get("refusal_reason") == "dispatch_confirmation_token_missing"
        and payload.get("real_run_confirmation_required") is True
        and payload.get("real_run_confirmation_present") is False
        and payload.get("template_is_confirmation") is False
        and payload.get("template_writes_actual_confirmation_token") is False
        and payload.get("unchanged_template_would_validate") is False
        and required_unchanged_errors.issubset(unchanged_errors)
        and isinstance(payload.get("required_dispatch_confirmation_token_schema"), dict)
        and bool(payload.get("required_dispatch_confirmation_token_schema"))
        and template.get("real_run_dispatch_confirmed") is False
        and template.get("acknowledges_resource_admission_required") is False
        and template.get("acknowledges_warpx_final_run_may_start") is False
        and template.get("acknowledges_no_single_real_electron_expansion") is False
        and template.get("acknowledges_postrun_validation_required") is False
        and template.get("acknowledges_final_binding_evidence_created_after_dispatch")
        is False
        and payload.get("resource_admission_allowed") is False
        and payload.get("launch_allowed") is False
        and payload.get("would_start_warpx") is False
        and payload.get("would_allocate_simulation_arrays") is False
        and payload.get("would_write_final_solver_provenance") is False
        and payload.get("would_promote_manifest") is False
        and payload.get("final_particle_grid_bound") is False
        and payload.get("final_run_validated") is False
        and payload.get("single_real_electron_records_allowed") is False
        and len(cases) == 9
        and all(case.get("real_run_confirmation_required") is True for case in cases)
        and all(case.get("real_run_confirmation_present") is False for case in cases)
        and all(case.get("dispatch_confirmation_allowed") is False for case in cases)
        and all(case.get("launch_allowed") is False for case in cases)
        and all(case.get("would_start_warpx") is False for case in cases)
        and all(case.get("would_allocate_simulation_arrays") is False for case in cases)
        and all(
            case.get("would_write_final_solver_provenance") is False
            for case in cases
        )
    )
    return component(
        "final_dispatch_confirmation_guard",
        "final_runs",
        "Fail-closed final dispatch confirmation guard",
        "pass" if ready else "fail",
        "A separate dispatch confirmation guard must refuse real final-run dispatch unless an explicit confirmation token exists.",
        path,
        (
            "The dispatch confirmation guard writes an invalid-by-default template, keeps the real confirmation token absent, refuses dispatch, and leaves all launch/allocation/provenance flags false."
            if ready
            else "The dispatch confirmation guard is missing, accidentally confirms dispatch, or allows launch/allocation."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
            "dispatch_confirmation_token_present": payload.get(
                "dispatch_confirmation_token_present", "missing"
            ),
            "dispatch_confirmation_allowed": payload.get(
                "dispatch_confirmation_allowed", "missing"
            ),
            "real_run_confirmation_required": payload.get(
                "real_run_confirmation_required", "missing"
            ),
            "real_run_confirmation_present": payload.get(
                "real_run_confirmation_present", "missing"
            ),
            "resource_admission_allowed": payload.get(
                "resource_admission_allowed", "missing"
            ),
            "launch_allowed": payload.get("launch_allowed", "missing"),
            "would_start_warpx": payload.get("would_start_warpx", "missing"),
            "unchanged_template_validation_errors": sorted(unchanged_errors),
        },
    )


def final_paper_post_clearance_dispatch_rehearsal_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_paper_post_clearance_dispatch_rehearsal",
            "final_runs",
            "Post-clearance final-paper dispatch rehearsal",
            "missing",
            "The final-paper command must have a fail-closed post-clearance state after resource admission clears, without starting WarpX until an explicit real-run confirmation exists.",
            path,
            "The post-clearance final-paper dispatch rehearsal artifact is missing.",
        )

    cases = payload.get("cases", [])
    postrun_blockers = set(payload.get("postrun_promotion_blockers", []))
    runtime_blockers = set(payload.get("runtime_binding_evidence_blockers", []))
    ready = (
        payload.get("status")
        == "final_driver_final_paper_run_post_clearance_ready_real_run_confirmation_required"
        and payload.get("scope")
        == "final_paper_post_clearance_dispatch_plan_only_not_solver_execution_not_paper_promotion"
        and payload.get("execution_mode") == "final_paper_run"
        and payload.get("dispatch_entrypoint_symbol") == "execute_final_paper_bound_run"
        and payload.get("dispatch_entrypoint_guard_invoked") is True
        and payload.get("dispatch_entrypoint_refused") is True
        and payload.get("dispatch_entrypoint_refusal_reason")
        == "real_final_run_dispatch_confirmation_missing"
        and payload.get("prelaunch_clearance_observed") is True
        and payload.get("resource_admission_allowed") is True
        and payload.get("real_run_confirmation_required") is True
        and payload.get("real_run_confirmation_present") is False
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("ready_case_count", 0) or 0) == 9
        and payload.get("launch_allowed") is False
        and payload.get("would_start_warpx") is False
        and payload.get("would_allocate_simulation_arrays") is False
        and payload.get("would_write_final_solver_provenance") is False
        and payload.get("would_promote_manifest") is False
        and payload.get("final_particle_grid_bound") is False
        and payload.get("final_run_validated") is False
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
        and payload.get("postrun_promotion_blockers_preserved_for_after_real_run")
        is True
        and payload.get("runtime_binding_evidence_blockers_preserved_for_after_dispatch")
        is True
        and int(payload.get("validation_error_count", -1)) == 0
        and len(cases) == 9
        and all(
            case.get("status")
            == "final_paper_dispatch_case_ready_real_run_confirmation_required"
            for case in cases
        )
        and all(case.get("prelaunch_clearance_observed") is True for case in cases)
        and all(case.get("resource_admission_allowed") is True for case in cases)
        and all(case.get("real_run_confirmation_required") is True for case in cases)
        and all(case.get("would_start_warpx") is False for case in cases)
        and all(case.get("would_allocate_simulation_arrays") is False for case in cases)
        and all(
            case.get("would_write_final_solver_provenance") is False
            for case in cases
        )
    )
    return component(
        "final_paper_post_clearance_dispatch_rehearsal",
        "final_runs",
        "Post-clearance final-paper dispatch rehearsal",
        "pass" if ready else "fail",
        "The final-paper command must have a fail-closed post-clearance state after resource admission clears, without starting WarpX until an explicit real-run confirmation exists.",
        path,
        (
            "The final-paper command reaches a post-clearance, resource-admitted dispatch state using the temporary admitted guard, preserves post-run/runtime evidence gates, and still starts no WarpX work."
            if ready
            else "The post-clearance dispatch rehearsal is missing, starts work prematurely, or does not preserve the after-dispatch evidence gates."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "ready_case_count": payload.get("ready_case_count", "missing"),
            "prelaunch_clearance_observed": payload.get(
                "prelaunch_clearance_observed", "missing"
            ),
            "resource_admission_allowed": payload.get(
                "resource_admission_allowed", "missing"
            ),
            "real_run_confirmation_required": payload.get(
                "real_run_confirmation_required", "missing"
            ),
            "launch_allowed": payload.get("launch_allowed", "missing"),
            "would_start_warpx": payload.get("would_start_warpx", "missing"),
            "would_allocate_simulation_arrays": payload.get(
                "would_allocate_simulation_arrays", "missing"
            ),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
        },
    )


def final_prelaunch_audit_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_prelaunch_audit",
            "final_runs",
            "Fail-closed final-run prelaunch audit",
            "missing",
            "A prelaunch audit must identify every remaining final-run blocker before any large run can be considered.",
            path,
            "The final prelaunch audit is missing.",
        )

    blockers = set(payload.get("current_launch_blockers", []))
    prelaunch_blockers = set(payload.get("current_prelaunch_blockers", []))
    postrun_promotion_blockers = set(
        payload.get("current_postrun_promotion_blockers", [])
    )
    runtime_binding_evidence_blockers = set(
        payload.get("current_runtime_binding_evidence_blockers", [])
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
    required_prelaunch_blockers = required_blockers - required_postrun_promotion_blockers
    categories = payload.get("blocker_category_counts", {})
    phase_counts = payload.get("blocker_phase_counts", {})
    ready = (
        payload.get("status") == "final_prelaunch_audit_blocked_not_final_runs"
        and payload.get("scope")
        == "prelaunch_audit_only_not_resource_approval_not_final_solver_runs"
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("validation_error_count", -1)) == 0
        and payload.get("prelaunch_clearance_granted") is False
        and payload.get("prelaunch_clearance_blocked") is True
        and payload.get("launch_allowed") is False
        and payload.get("would_start_warpx") is False
        and payload.get("would_allocate_simulation_arrays") is False
        and payload.get("would_write_final_solver_provenance") is False
        and payload.get("final_run_validated") is False
        and payload.get("resource_approval_granted") is False
        and payload.get("explicit_resource_budget_approved") is False
        and payload.get("resource_admission_guard_status")
        == "final_resource_admission_guard_ready_refused_no_token_not_final_runs"
        and payload.get("resource_admission_allowed") is False
        and payload.get("approval_token_present") is False
        and payload.get("final_particle_grid_bound") is False
        and int(payload.get("final_solver_provenance_ready_count", -1)) == 0
        and payload.get("auto_promotion_allowed") is False
        and payload.get("run_validation_status") == "fail"
        and blockers == required_blockers
        and prelaunch_blockers == required_prelaunch_blockers
        and postrun_promotion_blockers == required_postrun_promotion_blockers
        and runtime_binding_evidence_blockers
        == required_runtime_binding_evidence_blockers
        and int(payload.get("current_launch_blocker_count", 0) or 0) == len(blockers)
        and int(payload.get("current_prelaunch_blocker_count", 0) or 0)
        == len(prelaunch_blockers)
        and int(payload.get("current_postrun_promotion_blocker_count", 0) or 0)
        == len(postrun_promotion_blockers)
        and int(
            payload.get("current_runtime_binding_evidence_blocker_count", 0)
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
        and len(payload.get("cases", [])) == 9
        and all(case.get("launch_allowed") is False for case in payload.get("cases", []))
        and all(
            case.get("prelaunch_clearance_granted") is False
            for case in payload.get("cases", [])
        )
    )
    return component(
        "final_prelaunch_audit",
        "final_runs",
        "Fail-closed final-run prelaunch audit",
        "pass" if ready else "fail",
        "A prelaunch audit must identify every remaining final-run blocker before any large run can be considered.",
        path,
        (
            "The prelaunch audit maps current prelaunch blockers and post-run promotion blockers to required evidence, groups them by resource, binding, provenance, manifest, and guard categories, and keeps launch disabled while prelaunch blockers remain."
            if ready
            else "The prelaunch audit is missing, executable by default, or does not account for the current launch blockers."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
            "prelaunch_clearance_granted": payload.get(
                "prelaunch_clearance_granted", "missing"
            ),
            "current_launch_blocker_count": payload.get(
                "current_launch_blocker_count", "missing"
            ),
            "current_launch_blockers": sorted(blockers),
            "current_prelaunch_blockers": sorted(prelaunch_blockers),
            "current_postrun_promotion_blockers": sorted(
                postrun_promotion_blockers
            ),
            "blocker_category_counts": categories,
            "blocker_phase_counts": phase_counts,
            "resource_approval_granted": payload.get(
                "resource_approval_granted", "missing"
            ),
            "resource_admission_guard_status": payload.get(
                "resource_admission_guard_status", "missing"
            ),
            "resource_admission_allowed": payload.get(
                "resource_admission_allowed", "missing"
            ),
            "approval_token_present": payload.get(
                "approval_token_present", "missing"
            ),
            "final_particle_grid_bound": payload.get(
                "final_particle_grid_bound", "missing"
            ),
            "final_solver_provenance_ready_count": payload.get(
                "final_solver_provenance_ready_count", "missing"
            ),
            "auto_promotion_allowed": payload.get(
                "auto_promotion_allowed", "missing"
            ),
        },
    )


def final_prelaunch_clearance_rehearsal_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_prelaunch_clearance_rehearsal",
            "final_runs",
            "Non-executing final prelaunch-clearance rehearsal",
            "missing",
            "A prelaunch-clearance rehearsal must define the transition from current blockers to serial launch readiness without approving or launching runs.",
            path,
            "The final prelaunch-clearance rehearsal artifact is missing.",
        )

    cases = payload.get("cases", [])
    prelaunch_blockers = set(payload.get("current_prelaunch_blockers", []))
    postrun_blockers = set(payload.get("current_postrun_promotion_blockers", []))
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
    ready = (
        payload.get("status")
        == "final_prelaunch_clearance_rehearsal_ready_not_clearance_not_final_runs"
        and payload.get("scope")
        == "prelaunch_clearance_rehearsal_only_not_resource_approval_not_final_solver_runs"
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("validation_error_count", -1)) == 0
        and payload.get("current_launch_allowed") is False
        and payload.get("current_prelaunch_clearance_granted") is False
        and payload.get("current_resource_admission_allowed") is False
        and payload.get("current_final_particle_grid_bound") is False
        and payload.get("current_final_run_validated") is False
        and payload.get("current_would_start_warpx") is False
        and payload.get("current_would_allocate_simulation_arrays") is False
        and payload.get("current_would_write_final_solver_provenance") is False
        and payload.get("current_would_promote_manifest") is False
        and payload.get("rehearsal_allocates_simulation_arrays") is False
        and payload.get("rehearsal_writes_final_solver_provenance") is False
        and payload.get("rehearsal_promotes_manifest") is False
        and payload.get("rehearsal_attempts_execution") is False
        and payload.get("prelaunch_clearance_rehearsed_not_applied") is True
        and int(payload.get("current_prelaunch_blocker_count", 0) or 0)
        == len(prelaunch_blockers)
        and len(prelaunch_blockers) == 2
        and int(payload.get("current_postrun_promotion_blocker_count", 0) or 0)
        == len(postrun_blockers)
        and postrun_blockers == required_postrun_blockers
        and payload.get("postrun_promotion_blockers_preserved_for_after_real_run")
        is True
        and set(payload.get("required_final_solver_surfaces_after_dispatch", []))
        == required_surfaces
        and int(payload.get("required_final_solver_surface_count", 0) or 0) == 5
        and set(payload.get("current_native_smoke_ready_final_solver_surfaces", []))
        == required_surfaces
        and not payload.get("current_ready_final_solver_surfaces", [])
        and set(payload.get("current_unbound_final_solver_surfaces", []))
        == required_surfaces
        and len(payload.get("transition_order", [])) == 6
        and len(cases) == 9
        and all(case.get("current_launch_allowed") is False for case in cases)
        and all(case.get("rehearsal_launch_not_attempted") is True for case in cases)
        and all(
            set(case.get("postrun_promotion_blockers", []))
            == required_postrun_blockers
            for case in cases
        )
    )
    return component(
        "final_prelaunch_clearance_rehearsal",
        "final_runs",
        "Non-executing final prelaunch-clearance rehearsal",
        "pass" if ready else "fail",
        "A prelaunch-clearance rehearsal must define the transition from current blockers to serial launch readiness without approving or launching runs.",
        path,
        (
            "The rehearsal names the remaining prelaunch blockers, preserves post-run promotion blockers, and records the ordered transition needed before serial final runs may start, while all launch/allocation/provenance flags stay false."
            if ready
            else "The prelaunch-clearance rehearsal is missing, executable by default, or does not preserve the blocker phase semantics."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
            "current_launch_allowed": payload.get(
                "current_launch_allowed", "missing"
            ),
            "current_prelaunch_clearance_granted": payload.get(
                "current_prelaunch_clearance_granted", "missing"
            ),
            "current_prelaunch_blocker_count": payload.get(
                "current_prelaunch_blocker_count", "missing"
            ),
            "current_postrun_promotion_blocker_count": payload.get(
                "current_postrun_promotion_blocker_count", "missing"
            ),
            "postrun_promotion_blockers_preserved_for_after_real_run": (
                payload.get(
                    "postrun_promotion_blockers_preserved_for_after_real_run",
                    "missing",
                )
            ),
            "required_final_solver_surface_count": payload.get(
                "required_final_solver_surface_count", "missing"
            ),
            "transition_order_count": len(payload.get("transition_order", [])),
        },
    )


def final_scan_launch_controller_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_scan_launch_controller",
            "final_runs",
            "Fail-closed serial final-scan launch controller",
            "missing",
            "A serial launch controller must exist before final paper runs so execution has one guarded entrypoint.",
            path,
            "The final scan launch controller artifact is missing.",
        )

    cases = payload.get("cases", [])
    ready = (
        payload.get("status")
        == "final_scan_launch_controller_ready_refused_prelaunch_blocked"
        and payload.get("scope") == "serial_launch_controller_only_not_final_solver_runs"
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("selected_case_count", 0) or 0) == 9
        and int(payload.get("validation_error_count", -1)) == 0
        and payload.get("controller_ready") is True
        and payload.get("execute_requested") is False
        and payload.get("execution_attempted") is False
        and payload.get("execution_refused") is True
        and int(payload.get("expected_exit_code_if_execute_requested", 0) or 0) == 2
        and payload.get("launch_allowed") is False
        and payload.get("prelaunch_clearance_granted") is False
        and payload.get("prelaunch_clearance_blocked") is True
        and payload.get("resource_approval_granted") is False
        and payload.get("explicit_resource_budget_approved") is False
        and payload.get("resource_admission_guard_status")
        == "final_resource_admission_guard_ready_refused_no_token_not_final_runs"
        and payload.get("resource_admission_allowed") is False
        and payload.get("approval_token_present") is False
        and int(payload.get("max_concurrent_cases", 0) or 0) == 1
        and payload.get("serial_execution_required") is True
        and payload.get("would_start_warpx") is False
        and payload.get("would_allocate_simulation_arrays") is False
        and payload.get("would_write_final_solver_provenance") is False
        and payload.get("final_run_validated") is False
        and payload.get("plan_status") == "final_run_execution_plan_ready_not_executed"
        and payload.get("prelaunch_audit_status")
        == "final_prelaunch_audit_blocked_not_final_runs"
        and payload.get("prelaunch_clearance_rehearsal_status")
        == "final_prelaunch_clearance_rehearsal_ready_not_clearance_not_final_runs"
        and payload.get("prelaunch_clearance_rehearsal_ready") is True
        and int(
            payload.get(
                "prelaunch_clearance_rehearsal_current_prelaunch_blocker_count",
                0,
            )
            or 0
        )
        == 2
        and payload.get("resource_approval_request_status")
        == "final_resource_approval_request_ready_not_approved_not_final_runs"
        and payload.get("resource_admission_guard_status")
        == "final_resource_admission_guard_ready_refused_no_token_not_final_runs"
        and int(payload.get("current_launch_blocker_count", 0) or 0) == 4
        and len(cases) == 9
        and all(case.get("launch_allowed") is False for case in cases)
        and all(case.get("would_start_warpx") is False for case in cases)
        and all(
            case.get("current_command_status")
            == "guard_refuses_prerequisites_missing_expected"
            for case in cases
        )
    )
    return component(
        "final_scan_launch_controller",
        "final_runs",
        "Fail-closed serial final-scan launch controller",
        "pass" if ready else "fail",
        "A serial launch controller must exist before final paper runs so execution has one guarded entrypoint.",
        path,
        (
            "The launch controller maps all nine final paper cases to serial guarded commands while refusing execution because prelaunch clearance and resource approval are absent."
            if ready
            else "The launch controller is missing, executable by default, not serial, or not tied to the current prelaunch gates."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "selected_case_count": payload.get("selected_case_count", "missing"),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
            "controller_ready": payload.get("controller_ready", "missing"),
            "execute_requested": payload.get("execute_requested", "missing"),
            "execution_attempted": payload.get("execution_attempted", "missing"),
            "execution_refused": payload.get("execution_refused", "missing"),
            "launch_allowed": payload.get("launch_allowed", "missing"),
            "max_concurrent_cases": payload.get("max_concurrent_cases", "missing"),
            "resource_admission_guard_status": payload.get(
                "resource_admission_guard_status", "missing"
            ),
            "resource_admission_allowed": payload.get(
                "resource_admission_allowed", "missing"
            ),
            "approval_token_present": payload.get(
                "approval_token_present", "missing"
            ),
            "current_launch_blocker_count": payload.get(
                "current_launch_blocker_count", "missing"
            ),
            "current_launch_blockers": payload.get("current_launch_blockers", []),
            "prelaunch_clearance_rehearsal_status": payload.get(
                "prelaunch_clearance_rehearsal_status", "missing"
            ),
            "prelaunch_clearance_rehearsal_ready": payload.get(
                "prelaunch_clearance_rehearsal_ready", "missing"
            ),
            "refusal_reason": payload.get("refusal_reason", "missing"),
        },
    )


def final_launch_handoff_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_launch_handoff",
            "final_runs",
            "Non-executing final launch handoff",
            "missing",
            "A concrete handoff must map every final paper case to the guarded serial launch command, frozen inputs, provenance path, and post-run validation sequence without granting clearance.",
            path,
            "The final launch handoff artifact is missing.",
        )

    cases = payload.get("cases", [])
    postrun_commands = payload.get("postrun_validation_commands", [])
    postrun_command_values = [
        command.get("command") if isinstance(command, dict) else str(command)
        for command in postrun_commands
    ]
    prelaunch_blockers = set(payload.get("current_prelaunch_blockers", []))
    postrun_blockers = set(payload.get("current_postrun_promotion_blockers", []))
    required_postrun_blockers = {
        "final_solver_provenance_missing_until_real_run_finishes",
        "manifest_still_points_to_candidate_outputs",
    }
    ready = (
        payload.get("status")
        == "final_launch_handoff_ready_refused_prelaunch_blocked_not_final_runs"
        and payload.get("scope")
        == "launch_handoff_only_not_clearance_not_execution_not_final_promotion"
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("validation_error_count", -1)) == 0
        and payload.get("handoff_ready") is True
        and payload.get("handoff_is_prelaunch_clearance") is False
        and payload.get("handoff_attempts_execution") is False
        and payload.get("execute_requested") is False
        and payload.get("execution_attempted") is False
        and payload.get("execution_refused") is True
        and payload.get("launch_allowed") is False
        and payload.get("current_launch_allowed") is False
        and payload.get("prelaunch_clearance_granted") is False
        and payload.get("current_prelaunch_clearance_granted") is False
        and payload.get("resource_approval_granted") is False
        and payload.get("explicit_resource_budget_approved") is False
        and payload.get("resource_admission_guard_status")
        == "final_resource_admission_guard_ready_refused_no_token_not_final_runs"
        and payload.get("resource_admission_allowed") is False
        and payload.get("approval_token_present") is False
        and payload.get("would_start_warpx") is False
        and payload.get("would_allocate_simulation_arrays") is False
        and payload.get("would_write_final_solver_provenance") is False
        and payload.get("would_promote_manifest") is False
        and payload.get("final_run_validated") is False
        and payload.get("final_particle_grid_bound") is False
        and payload.get("controller_status")
        == "final_scan_launch_controller_ready_refused_prelaunch_blocked"
        and payload.get("controller_ready") is True
        and payload.get("prelaunch_clearance_rehearsal_status")
        == "final_prelaunch_clearance_rehearsal_ready_not_clearance_not_final_runs"
        and payload.get("postrun_validation_controller_status")
        == "final_postrun_validation_controller_ready_refused_final_runs_missing"
        and payload.get("serial_execution_required") is True
        and int(payload.get("max_concurrent_cases", 0) or 0) == 1
        and int(payload.get("current_launch_blocker_count", 0) or 0) == 4
        and int(payload.get("current_prelaunch_blocker_count", 0) or 0)
        == len(prelaunch_blockers)
        and len(prelaunch_blockers) == 2
        and int(payload.get("current_postrun_promotion_blocker_count", 0) or 0)
        == len(postrun_blockers)
        and postrun_blockers == required_postrun_blockers
        and int(payload.get("postrun_validation_command_count", 0) or 0) == 8
        and len(postrun_commands) == 8
        and "python scripts\\generate_gourbin_final_solver_provenance_write_guard.py"
        in postrun_command_values
        and payload.get("postrun_promotion_must_wait_for_final_solver_provenance")
        is True
        and len(cases) == 9
        and all(case.get("launch_allowed") is False for case in cases)
        and all(case.get("would_start_warpx") is False for case in cases)
        and all(
            case.get("would_allocate_simulation_arrays") is False
            for case in cases
        )
        and all(
            case.get("would_write_final_solver_provenance") is False
            for case in cases
        )
        and all(case.get("final_run_validated") is False for case in cases)
        and all(
            case.get("current_command_status")
            == "guard_refuses_prerequisites_missing_expected"
            for case in cases
        )
        and all(int(case.get("prelaunch_blocker_count", 0) or 0) == 2 for case in cases)
        and all(
            set(case.get("postrun_promotion_blockers", []))
            == required_postrun_blockers
            for case in cases
        )
    )
    return component(
        "final_launch_handoff",
        "final_runs",
        "Non-executing final launch handoff",
        "pass" if ready else "fail",
        "A concrete handoff must map every final paper case to the guarded serial launch command, frozen inputs, provenance path, and post-run validation sequence without granting clearance.",
        path,
        (
            "The handoff maps all nine paper cases to serial guarded commands, frozen input decks, seed schedules, provenance paths, and post-run validation commands while preserving prelaunch refusal and non-promotion flags."
            if ready
            else "The final launch handoff is missing, executable by default, detached from the controller, or grants clearance prematurely."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
            "handoff_ready": payload.get("handoff_ready", "missing"),
            "handoff_is_prelaunch_clearance": payload.get(
                "handoff_is_prelaunch_clearance", "missing"
            ),
            "execution_attempted": payload.get("execution_attempted", "missing"),
            "launch_allowed": payload.get("launch_allowed", "missing"),
            "resource_admission_allowed": payload.get(
                "resource_admission_allowed", "missing"
            ),
            "approval_token_present": payload.get(
                "approval_token_present", "missing"
            ),
            "current_prelaunch_blocker_count": payload.get(
                "current_prelaunch_blocker_count", "missing"
            ),
            "current_postrun_promotion_blocker_count": payload.get(
                "current_postrun_promotion_blocker_count", "missing"
            ),
            "postrun_validation_command_count": payload.get(
                "postrun_validation_command_count", "missing"
            ),
            "controller_status": payload.get("controller_status", "missing"),
            "postrun_validation_controller_status": payload.get(
                "postrun_validation_controller_status", "missing"
            ),
        },
    )


def final_dispatch_preflight_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_dispatch_preflight",
            "final_runs",
            "Non-executing final dispatch preflight",
            "missing",
            "A dispatch preflight must name the future bound-run target and verify that the current controller/handoff/post-run chain stays non-executing until prelaunch gates clear.",
            path,
            "The final dispatch preflight artifact is missing.",
        )

    cases = payload.get("cases", [])
    postrun_commands = payload.get("postrun_validation_commands", [])
    postrun_command_values = [
        command.get("command") if isinstance(command, dict) else str(command)
        for command in postrun_commands
    ]
    prelaunch_blockers = set(payload.get("current_prelaunch_blockers", []))
    postrun_blockers = set(payload.get("current_postrun_promotion_blockers", []))
    required_postrun_blockers = {
        "final_solver_provenance_missing_until_real_run_finishes",
        "manifest_still_points_to_candidate_outputs",
    }
    ready = (
        payload.get("status")
        == "final_dispatch_preflight_ready_refused_prelaunch_blocked_not_final_runs"
        and payload.get("scope")
        == "dispatch_preflight_only_not_clearance_not_execution_not_final_promotion"
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("validation_error_count", -1)) == 0
        and payload.get("preflight_ready") is True
        and payload.get("dispatch_contract_is_execution") is False
        and payload.get("dispatch_contract_attempts_execution") is False
        and payload.get("execute_requested") is False
        and payload.get("execution_attempted") is False
        and payload.get("execution_refused") is True
        and int(payload.get("expected_exit_code_if_execute_requested", 0) or 0)
        == 2
        and payload.get("dispatch_target_symbol") == "execute_final_paper_bound_run"
        and payload.get("dispatch_target_symbol_present") is True
        and payload.get("dispatch_target_current_status")
        == "future_contract_not_callable_until_prelaunch_clearance_and_resource_admission"
        and payload.get("dispatch_target_callable_now") is False
        and payload.get("dispatch_entrypoint_guard_ready") is True
        and payload.get("dispatch_entrypoint_launch_callable_now") is False
        and payload.get("dispatch_entrypoint_refuses_without_prelaunch_clearance")
        is True
        and payload.get("dispatch_entrypoint_would_start_warpx") is False
        and payload.get("dispatch_entrypoint_would_allocate_simulation_arrays")
        is False
        and payload.get("dispatch_entrypoint_would_write_final_solver_provenance")
        is False
        and payload.get("dispatch_entrypoint_would_promote_manifest") is False
        and payload.get("current_dispatch_allowed") is False
        and payload.get("current_launch_allowed") is False
        and payload.get("launch_allowed") is False
        and payload.get("post_clearance_dispatch_contract_ready") is True
        and int(payload.get("final_bound_surface_adapter_contract_count", 0) or 0)
        == 6
        and int(
            payload.get("final_bound_surface_adapter_contract_ready_count", 0)
            or 0
        )
        == 6
        and int(
            payload.get("final_bound_surface_adapter_callable_now_count", -1)
        )
        == 0
        and payload.get("final_bound_adapter_contract_smoke_ready") is True
        and payload.get("final_bound_adapter_contract_smoke_status")
        == "final_driver_adapter_contract_smoke_ready_not_final_bound"
        and int(
            payload.get(
                "final_bound_adapter_contract_smoke_function_invoked_count", 0
            )
            or 0
        )
        == 6
        and int(
            payload.get("final_bound_adapter_contract_smoke_ready_count", 0) or 0
        )
        == 6
        and int(
            payload.get("final_bound_adapter_contract_smoke_callable_now_count", -1)
        )
        == 0
        and payload.get("post_clearance_dispatch_expected_once_gates_clear") is True
        and payload.get("current_prelaunch_blockers_block_dispatch") is True
        and payload.get("postrun_promotion_blockers_block_dispatch") is False
        and payload.get("requires_prelaunch_clearance_before_dispatch") is True
        and payload.get("requires_resource_admission_before_dispatch") is True
        and payload.get("requires_final_particle_grid_bound_before_dispatch") is False
        and payload.get("requires_all_final_solver_surfaces_bound_before_dispatch")
        is False
        and payload.get("requires_final_binding_evidence_after_dispatch") is True
        and payload.get("requires_final_solver_provenance_before_dispatch") is False
        and payload.get("requires_manifest_promotion_before_dispatch") is False
        and payload.get("requires_final_solver_provenance_after_dispatch") is True
        and payload.get("resource_admission_guard_status")
        == "final_resource_admission_guard_ready_refused_no_token_not_final_runs"
        and payload.get("resource_admission_allowed") is False
        and payload.get("approval_token_present") is False
        and payload.get("prelaunch_clearance_granted") is False
        and payload.get("current_prelaunch_clearance_granted") is False
        and payload.get("final_particle_grid_bound") is False
        and payload.get("would_start_warpx") is False
        and payload.get("would_allocate_simulation_arrays") is False
        and payload.get("would_write_final_solver_provenance") is False
        and payload.get("would_promote_manifest") is False
        and payload.get("final_run_validated") is False
        and payload.get("controller_status")
        == "final_scan_launch_controller_ready_refused_prelaunch_blocked"
        and payload.get("handoff_status")
        == "final_launch_handoff_ready_refused_prelaunch_blocked_not_final_runs"
        and payload.get("postrun_validation_controller_status")
        == "final_postrun_validation_controller_ready_refused_final_runs_missing"
        and int(payload.get("current_prelaunch_blocker_count", 0) or 0)
        == len(prelaunch_blockers)
        and len(prelaunch_blockers) == 2
        and int(payload.get("current_postrun_promotion_blocker_count", 0) or 0)
        == len(postrun_blockers)
        and postrun_blockers == required_postrun_blockers
        and int(payload.get("postrun_validation_command_count", 0) or 0) == 8
        and "python scripts\\generate_gourbin_final_solver_provenance_write_guard.py"
        in postrun_command_values
        and len(cases) == 9
        and all(case.get("current_dispatch_allowed") is False for case in cases)
        and all(case.get("launch_allowed") is False for case in cases)
        and all(case.get("would_start_warpx") is False for case in cases)
        and all(
            case.get("would_allocate_simulation_arrays") is False
            for case in cases
        )
        and all(
            case.get("would_write_final_solver_provenance") is False
            for case in cases
        )
        and all(case.get("would_promote_manifest") is False for case in cases)
        and all(case.get("final_run_validated") is False for case in cases)
        and all(
            case.get("expected_future_dispatch_target")
            == "execute_final_paper_bound_run"
            for case in cases
        )
        and all(case.get("dispatch_target_symbol_present") is True for case in cases)
        and all(case.get("dispatch_target_callable_now") is False for case in cases)
        and all(case.get("dispatch_entrypoint_guard_ready") is True for case in cases)
        and all(
            case.get("dispatch_entrypoint_launch_callable_now") is False
            for case in cases
        )
        and all(
            case.get("dispatch_entrypoint_refuses_without_prelaunch_clearance")
            is True
            for case in cases
        )
        and all(
            case.get("postrun_promotion_blockers_block_dispatch") is False
            for case in cases
        )
        and all(
            case.get("requires_final_solver_provenance_before_dispatch") is False
            for case in cases
        )
        and all(
            case.get("requires_manifest_promotion_before_dispatch") is False
            for case in cases
        )
        and all(
            case.get("requires_final_solver_provenance_after_dispatch") is True
            for case in cases
        )
        and all(
            case.get("current_command_status")
            == "guard_refuses_prerequisites_missing_expected"
            for case in cases
        )
        and all(int(case.get("prelaunch_blocker_count", 0) or 0) == 2 for case in cases)
        and all(
            set(case.get("postrun_promotion_blockers", []))
            == required_postrun_blockers
            for case in cases
        )
    )
    return component(
        "final_dispatch_preflight",
        "final_runs",
        "Non-executing final dispatch preflight",
        "pass" if ready else "fail",
        "A dispatch preflight must name the future bound-run target and verify that the current controller/handoff/post-run chain stays non-executing until prelaunch gates clear.",
        path,
        (
            "The preflight names the future bound-run dispatch target, confirms it is not callable now, and preserves the post-run provenance/manifest blockers as after-dispatch checks."
            if ready
            else "The dispatch preflight is missing, executable by default, detached from the controller/handoff chain, or treats post-run evidence as a pre-run launch gate."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
            "preflight_ready": payload.get("preflight_ready", "missing"),
            "dispatch_target_symbol": payload.get(
                "dispatch_target_symbol", "missing"
            ),
            "dispatch_target_symbol_present": payload.get(
                "dispatch_target_symbol_present", "missing"
            ),
            "dispatch_target_callable_now": payload.get(
                "dispatch_target_callable_now", "missing"
            ),
            "dispatch_entrypoint_guard_ready": payload.get(
                "dispatch_entrypoint_guard_ready", "missing"
            ),
            "dispatch_entrypoint_launch_callable_now": payload.get(
                "dispatch_entrypoint_launch_callable_now", "missing"
            ),
            "current_dispatch_allowed": payload.get(
                "current_dispatch_allowed", "missing"
            ),
            "post_clearance_dispatch_contract_ready": payload.get(
                "post_clearance_dispatch_contract_ready", "missing"
            ),
            "final_bound_surface_adapter_contract_count": payload.get(
                "final_bound_surface_adapter_contract_count", "missing"
            ),
            "final_bound_surface_adapter_contract_ready_count": payload.get(
                "final_bound_surface_adapter_contract_ready_count", "missing"
            ),
            "final_bound_surface_adapter_callable_now_count": payload.get(
                "final_bound_surface_adapter_callable_now_count", "missing"
            ),
            "final_bound_adapter_contract_smoke_ready": payload.get(
                "final_bound_adapter_contract_smoke_ready", "missing"
            ),
            "final_bound_adapter_contract_smoke_status": payload.get(
                "final_bound_adapter_contract_smoke_status", "missing"
            ),
            "final_bound_adapter_contract_smoke_function_invoked_count": (
                payload.get(
                    "final_bound_adapter_contract_smoke_function_invoked_count",
                    "missing",
                )
            ),
            "final_bound_adapter_contract_smoke_ready_count": payload.get(
                "final_bound_adapter_contract_smoke_ready_count", "missing"
            ),
            "final_bound_adapter_contract_smoke_callable_now_count": payload.get(
                "final_bound_adapter_contract_smoke_callable_now_count", "missing"
            ),
            "postrun_promotion_blockers_block_dispatch": payload.get(
                "postrun_promotion_blockers_block_dispatch", "missing"
            ),
            "current_prelaunch_blocker_count": payload.get(
                "current_prelaunch_blocker_count", "missing"
            ),
            "current_postrun_promotion_blocker_count": payload.get(
                "current_postrun_promotion_blocker_count", "missing"
            ),
            "postrun_validation_command_count": payload.get(
                "postrun_validation_command_count", "missing"
            ),
        },
    )


def final_postrun_validation_controller_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_postrun_validation_controller",
            "final_runs",
            "Fail-closed final post-run validation controller",
            "missing",
            "A post-run controller must define the validation, provenance, promotion-audit, outcome-classification, and report sequence after final runs.",
            path,
            "The final post-run validation controller artifact is missing.",
        )

    steps = payload.get("pipeline_steps", [])
    cases = payload.get("cases", [])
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
    step_ids = {str(step.get("step_id")) for step in steps}
    ready = (
        payload.get("status")
        == "final_postrun_validation_controller_ready_refused_final_runs_missing"
        and payload.get("scope") == "postrun_validation_controller_only_not_final_promotion"
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("pipeline_step_count", 0) or 0) == 8
        and payload.get("provenance_write_guard_status")
        == "final_solver_provenance_write_guard_ready_refused_final_runs_missing"
        and int(payload.get("provenance_write_guard_write_allowed_count", -1))
        == 0
        and int(payload.get("provenance_write_guard_existing_target_count", -1))
        == 0
        and int(payload.get("validation_error_count", -1)) == 0
        and payload.get("controller_ready") is True
        and payload.get("execute_requested") is False
        and payload.get("execution_attempted") is False
        and payload.get("execution_refused") is True
        and int(payload.get("expected_exit_code_if_execute_requested", 0) or 0) == 2
        and payload.get("postrun_validation_allowed_now") is False
        and payload.get("launch_allowed") is False
        and payload.get("would_start_warpx") is False
        and payload.get("would_allocate_simulation_arrays") is False
        and payload.get("would_write_final_solver_provenance") is False
        and payload.get("would_promote_manifest") is False
        and payload.get("auto_promotion_allowed") is False
        and int(payload.get("final_run_validated_count", -1)) == 0
        and int(payload.get("final_solver_provenance_ready_count", -1)) == 0
        and int(payload.get("provenance_file_missing_count", -1)) == 9
        and int(payload.get("manifest_status_not_passed_count", -1)) == 9
        and payload.get("final_claim_decision_class") == "not_evaluable"
        and required_steps.issubset(step_ids)
        and len(cases) == 9
        and all(case.get("postrun_validation_allowed_now") is False for case in cases)
        and all(case.get("can_promote_now") is False for case in cases)
    )
    return component(
        "final_postrun_validation_controller",
        "final_runs",
        "Fail-closed final post-run validation controller",
        "pass" if ready else "fail",
        "A post-run controller must define the validation, provenance, promotion-audit, outcome-classification, and report sequence after final runs.",
        path,
        (
            "The post-run controller defines the full validation and report-refresh sequence while refusing execution because final outputs and final-solver provenance are not present."
            if ready
            else "The post-run validation controller is missing, executable by default, or not tied to the current final-run validation/provenance gates."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "pipeline_step_count": payload.get("pipeline_step_count", "missing"),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
            "controller_ready": payload.get("controller_ready", "missing"),
            "execute_requested": payload.get("execute_requested", "missing"),
            "execution_attempted": payload.get("execution_attempted", "missing"),
            "execution_refused": payload.get("execution_refused", "missing"),
            "postrun_validation_allowed_now": payload.get(
                "postrun_validation_allowed_now", "missing"
            ),
            "final_run_validated_count": payload.get(
                "final_run_validated_count", "missing"
            ),
            "final_solver_provenance_ready_count": payload.get(
                "final_solver_provenance_ready_count", "missing"
            ),
            "final_claim_decision_class": payload.get(
                "final_claim_decision_class", "missing"
            ),
            "pipeline_step_ids": sorted(step_ids),
            "refusal_reason": payload.get("refusal_reason", "missing"),
        },
    )


def final_solver_execution_scaffold_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_solver_execution_scaffold",
            "solver_integration",
            "PyWarpX final-driver dry-run scaffold",
            "missing",
            "A dry-run execution scaffold must prove fixed schedules can feed the final PyWarpX driver path without expanding real electrons.",
            path,
            "The PyWarpX final-driver dry-run scaffold is missing.",
        )

    environment = payload.get("pywarpx_environment", {})
    cases = payload.get("cases", [])
    case_statuses = [str(case.get("status", "missing")) for case in cases]
    reference_hooks = payload.get(
        "final_runtime_hooks_reference_ready_not_executable", []
    )
    pilot_ready = payload.get("guarded_pilot_execution_ready") is True
    pilot_status = payload.get("guarded_pilot_execution_status")
    pilot_mode = payload.get("guarded_pilot_execution_mode")
    pilot_macro_particles = payload.get("guarded_pilot_macro_particles", 10_001)
    try:
        pilot_macro_particle_count = int(pilot_macro_particles)
    except (TypeError, ValueError):
        pilot_macro_particle_count = -1
    pilot_non_promoting = (
        payload.get("guarded_pilot_final_particle_grid_bound") is False
        and payload.get("guarded_pilot_final_run_validated") is False
        and payload.get("guarded_pilot_launch_allowed") is False
        and payload.get("final_paper_execute_mode_available") is False
    )
    adapter_contract_smoke_ready = (
        payload.get("final_bound_adapter_contract_smoke_ready") is True
        and payload.get("final_bound_adapter_contract_smoke_status")
        == "final_driver_adapter_contract_smoke_ready_not_final_bound"
        and int(
            payload.get(
                "final_bound_adapter_contract_smoke_function_invoked_count", 0
            )
            or 0
        )
        == 6
        and int(
            payload.get("final_bound_adapter_contract_smoke_ready_count", 0) or 0
        )
        == 6
        and int(
            payload.get("final_bound_adapter_contract_smoke_callable_now_count", -1)
        )
        == 0
        and int(
            payload.get(
                "final_bound_adapter_contract_smoke_attempts_execution_count", -1
            )
        )
        == 0
        and int(
            payload.get(
                "final_bound_adapter_contract_smoke_validation_error_count", -1
            )
        )
        == 0
        and payload.get(
            "final_bound_adapter_contract_smoke_final_particle_grid_bound"
        )
        is False
        and payload.get("final_bound_adapter_contract_smoke_launch_allowed")
        is False
    )
    pilot_output_package_ready = (
        payload.get("guarded_pilot_output_package_rehearsal_ready") is True
        and payload.get("guarded_pilot_output_package_rehearsal_status")
        == "final_driver_output_package_rehearsal_ready_not_final_runs"
        and int(
            payload.get("guarded_pilot_output_package_rehearsal_case_count", 0)
            or 0
        )
        == 9
        and int(
            payload.get(
                "guarded_pilot_output_package_rehearsal_required_file_count", 0
            )
            or 0
        )
        == 63
        and payload.get(
            "guarded_pilot_output_package_rehearsal_sampled_schedule_only"
        )
        is True
    )
    full_schedule_output_package_ready = (
        payload.get("guarded_pilot_full_schedule_output_package_rehearsal_ready")
        is True
        and payload.get(
            "guarded_pilot_full_schedule_output_package_rehearsal_status"
        )
        == "final_driver_full_schedule_output_package_rehearsal_ready_not_final_runs"
        and int(
            payload.get(
                "guarded_pilot_full_schedule_output_package_rehearsal_case_count",
                0,
            )
            or 0
        )
        == 9
        and int(
            payload.get(
                "guarded_pilot_full_schedule_output_package_rehearsal_required_file_count",
                0,
            )
            or 0
        )
        == 63
        and int(
            payload.get(
                "guarded_pilot_full_schedule_output_package_rehearsal_total_seed_schedule_rows",
                0,
            )
            or 0
        )
        == 90_000
        and payload.get(
            "guarded_pilot_full_schedule_output_package_rehearsal_full_schedule_bookkeeping"
        )
        is True
        and payload.get(
            "guarded_pilot_full_schedule_output_package_rehearsal_physics_values_are_schema_rehearsal"
        )
        is True
    )
    final_paper_prelaunch_blockers = set(
        payload.get("final_paper_execute_guard_prelaunch_blockers", [])
    )
    final_paper_postrun_blockers = set(
        payload.get("final_paper_execute_guard_postrun_promotion_blockers", [])
    )
    final_paper_runtime_binding_evidence_blockers = set(
        payload.get("final_paper_execute_guard_runtime_binding_evidence_blockers", [])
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
        payload.get("final_paper_execute_guard_ready") is True
        and payload.get("final_paper_execute_guard_status")
        == "final_driver_final_paper_run_refused_prerequisites_missing"
        and int(payload.get("final_paper_execute_guard_exit_code", -1) or -1) == 2
        and payload.get("final_paper_execute_guard_launch_allowed") is False
        and payload.get("final_paper_execute_guard_refusal_expected") is True
        and payload.get("final_paper_execute_guard_launch_allowed_after_prelaunch_clearance") is False
        and payload.get("final_paper_execute_guard_prelaunch_blockers_block_launch") is True
        and payload.get("final_paper_execute_guard_postrun_promotion_blockers_block_launch") is False
        and final_paper_prelaunch_blockers == required_final_paper_prelaunch_blockers
        and final_paper_postrun_blockers == required_final_paper_postrun_blockers
        and final_paper_runtime_binding_evidence_blockers
        == required_final_paper_runtime_binding_evidence_blockers
    )
    validation_error_count = payload.get("validation_error_count", -1)
    if validation_error_count is None:
        validation_error_count = -1
    ready = (
        payload.get("status") == "dry_run_scaffold_ready_not_executable_final_runs"
        and payload.get("scope")
        == "dry_run_only_not_executable_final_solver_not_paper_promotion"
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("ready_case_count", 0) or 0) == 9
        and int(validation_error_count) == 0
        and int(payload.get("total_schedule_rows_streamed", 0) or 0) == 90_000
        and int(payload.get("max_rows_buffered_at_once", 0) or 0) <= 1
        and payload.get("single_real_electron_records_used") is False
        and payload.get("source_rows_are_macro_particles") is True
        and environment.get("pywarpx_importable") is True
        and environment.get("openpmd_api_importable") is True
        and environment.get("required_callbacks_present") is True
        and all(
            status == "dry_run_ready_not_executable_final_run"
            for status in case_statuses
        )
        and len(reference_hooks) == 7
        and adapter_contract_smoke_ready
        and pilot_ready
        and pilot_status == "final_driver_ram_light_binding_pilot_ready_not_final_runs"
        and pilot_mode == "ram_light_combined_particle_grid_binding_pilot"
        and 0 < pilot_macro_particle_count <= 100
        and pilot_non_promoting
        and pilot_output_package_ready
        and full_schedule_output_package_ready
        and final_paper_guard_ready
    )
    return component(
        "final_solver_execution_scaffold",
        "solver_integration",
        "PyWarpX final-driver dry-run scaffold",
        "pass" if ready else "fail",
        "A dry-run execution scaffold must prove fixed schedules can feed the final PyWarpX driver path without expanding real electrons.",
        path,
        (
            "The scaffold streams all fixed schedule rows, verifies PyWarpX callback availability, records the reference-ready-but-not-executable runtime hooks, exposes a RAM-light guarded execute pilot, and fails closed for final_paper_run requests until prerequisites are ready."
            if ready
            else "The PyWarpX dry-run scaffold is incomplete or lacks required non-promotion safeguards."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "scope": payload.get("scope", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "ready_case_count": payload.get("ready_case_count", "missing"),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
            "total_schedule_rows_streamed": payload.get(
                "total_schedule_rows_streamed", "missing"
            ),
            "max_rows_buffered_at_once": payload.get(
                "max_rows_buffered_at_once", "missing"
            ),
            "pywarpx_importable": environment.get("pywarpx_importable", "missing"),
            "openpmd_api_importable": environment.get(
                "openpmd_api_importable", "missing"
            ),
            "required_callbacks_present": environment.get(
                "required_callbacks_present", "missing"
            ),
            "warpx_executables": environment.get("warpx_executables", {}),
            "case_statuses": sorted(set(case_statuses)),
            "reference_ready_not_executable_hook_count": len(reference_hooks),
            "final_bound_adapter_contract_smoke_ready": payload.get(
                "final_bound_adapter_contract_smoke_ready", "missing"
            ),
            "final_bound_adapter_contract_smoke_status": payload.get(
                "final_bound_adapter_contract_smoke_status", "missing"
            ),
            "final_bound_adapter_contract_smoke_function_invoked_count": (
                payload.get(
                    "final_bound_adapter_contract_smoke_function_invoked_count",
                    "missing",
                )
            ),
            "final_bound_adapter_contract_smoke_ready_count": payload.get(
                "final_bound_adapter_contract_smoke_ready_count", "missing"
            ),
            "final_bound_adapter_contract_smoke_callable_now_count": payload.get(
                "final_bound_adapter_contract_smoke_callable_now_count", "missing"
            ),
            "final_bound_adapter_contract_smoke_attempts_execution_count": (
                payload.get(
                    "final_bound_adapter_contract_smoke_attempts_execution_count",
                    "missing",
                )
            ),
            "guarded_pilot_execution_ready": payload.get(
                "guarded_pilot_execution_ready", "missing"
            ),
            "guarded_pilot_execution_status": pilot_status or "missing",
            "guarded_pilot_execution_mode": pilot_mode or "missing",
            "guarded_pilot_macro_particles": pilot_macro_particle_count,
            "guarded_pilot_output_package_rehearsal_ready": payload.get(
                "guarded_pilot_output_package_rehearsal_ready", "missing"
            ),
            "guarded_pilot_output_package_rehearsal_status": payload.get(
                "guarded_pilot_output_package_rehearsal_status", "missing"
            ),
            "guarded_pilot_output_package_rehearsal_case_count": payload.get(
                "guarded_pilot_output_package_rehearsal_case_count", "missing"
            ),
            "guarded_pilot_output_package_rehearsal_required_file_count": (
                payload.get(
                    "guarded_pilot_output_package_rehearsal_required_file_count",
                    "missing",
                )
            ),
            "guarded_pilot_output_package_rehearsal_sampled_schedule_only": (
                payload.get(
                    "guarded_pilot_output_package_rehearsal_sampled_schedule_only",
                    "missing",
                )
            ),
            "guarded_pilot_full_schedule_output_package_rehearsal_ready": (
                payload.get(
                    "guarded_pilot_full_schedule_output_package_rehearsal_ready",
                    "missing",
                )
            ),
            "guarded_pilot_full_schedule_output_package_rehearsal_status": (
                payload.get(
                    "guarded_pilot_full_schedule_output_package_rehearsal_status",
                    "missing",
                )
            ),
            "guarded_pilot_full_schedule_output_package_rehearsal_case_count": (
                payload.get(
                    "guarded_pilot_full_schedule_output_package_rehearsal_case_count",
                    "missing",
                )
            ),
            "guarded_pilot_full_schedule_output_package_rehearsal_required_file_count": (
                payload.get(
                    "guarded_pilot_full_schedule_output_package_rehearsal_required_file_count",
                    "missing",
                )
            ),
            "guarded_pilot_full_schedule_output_package_rehearsal_total_seed_schedule_rows": (
                payload.get(
                    "guarded_pilot_full_schedule_output_package_rehearsal_total_seed_schedule_rows",
                    "missing",
                )
            ),
            "guarded_pilot_full_schedule_output_package_rehearsal_full_schedule_bookkeeping": (
                payload.get(
                    "guarded_pilot_full_schedule_output_package_rehearsal_full_schedule_bookkeeping",
                    "missing",
                )
            ),
            "guarded_pilot_full_schedule_output_package_rehearsal_physics_values_are_schema_rehearsal": (
                payload.get(
                    "guarded_pilot_full_schedule_output_package_rehearsal_physics_values_are_schema_rehearsal",
                    "missing",
                )
            ),
            "guarded_pilot_final_particle_grid_bound": payload.get(
                "guarded_pilot_final_particle_grid_bound", "missing"
            ),
            "guarded_pilot_final_run_validated": payload.get(
                "guarded_pilot_final_run_validated", "missing"
            ),
            "guarded_pilot_launch_allowed": payload.get(
                "guarded_pilot_launch_allowed", "missing"
            ),
            "final_paper_execute_mode_available": payload.get(
                "final_paper_execute_mode_available", "missing"
            ),
            "final_paper_execute_guard_ready": payload.get(
                "final_paper_execute_guard_ready", "missing"
            ),
            "final_paper_execute_guard_status": payload.get(
                "final_paper_execute_guard_status", "missing"
            ),
            "final_paper_execute_guard_exit_code": payload.get(
                "final_paper_execute_guard_exit_code", "missing"
            ),
            "final_paper_execute_guard_resource_admission_status": payload.get(
                "final_paper_execute_guard_resource_admission_status", "missing"
            ),
            "final_paper_execute_guard_resource_admission_allowed": payload.get(
                "final_paper_execute_guard_resource_admission_allowed", "missing"
            ),
            "final_paper_execute_guard_approval_token_present": payload.get(
                "final_paper_execute_guard_approval_token_present", "missing"
            ),
            "final_paper_execute_guard_launch_allowed_after_prelaunch_clearance": payload.get(
                "final_paper_execute_guard_launch_allowed_after_prelaunch_clearance",
                "missing",
            ),
            "final_paper_execute_guard_prelaunch_blockers_block_launch": payload.get(
                "final_paper_execute_guard_prelaunch_blockers_block_launch",
                "missing",
            ),
            "final_paper_execute_guard_postrun_promotion_blockers_block_launch": payload.get(
                "final_paper_execute_guard_postrun_promotion_blockers_block_launch",
                "missing",
            ),
            "final_paper_execute_guard_prelaunch_blockers": sorted(
                final_paper_prelaunch_blockers
            ),
            "final_paper_execute_guard_postrun_promotion_blockers": sorted(
                final_paper_postrun_blockers
            ),
        },
    )


def final_solver_callback_smoke_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_solver_callback_smoke",
            "solver_integration",
            "PyWarpX final-hook callback smoke",
            "missing",
            "The planned final PyWarpX hook skeletons must register and exchange scalar state in contract order.",
            path,
            "The PyWarpX final-hook callback smoke is missing.",
        )

    environment = payload.get("pywarpx_environment", {})
    cases = payload.get("cases", [])
    case_statuses = [str(case.get("status", "missing")) for case in cases]
    hook_order = payload.get("hook_order", [])
    callback_points = payload.get("callback_points", {})
    validation_error_count = payload.get("validation_error_count", -1)
    if validation_error_count is None:
        validation_error_count = -1
    ready = (
        payload.get("status") == "callback_smoke_ready_not_executable_final_runs"
        and payload.get("scope")
        == "callback_smoke_only_not_executable_final_solver_not_paper_promotion"
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("ready_case_count", 0) or 0) == 9
        and int(validation_error_count) == 0
        and int(payload.get("total_schedule_rows_streamed", 0) or 0) == 90_000
        and int(payload.get("total_hook_invocation_count", 0) or 0) > 0
        and int(payload.get("max_rows_buffered_at_once", 0) or 0) <= 1
        and payload.get("single_real_electron_records_used") is False
        and payload.get("particle_arrays_allocated") is False
        and environment.get("pywarpx_importable") is True
        and environment.get("callback_module_importable") is True
        and len(hook_order) >= 7
        and len(callback_points) >= 5
        and all(
            status == "callback_smoke_ready_not_executable_final_run"
            for status in case_statuses
        )
        and all(case.get("registration_ok") is True for case in cases)
        and all(case.get("hook_order_ok") is True for case in cases)
    )
    return component(
        "final_solver_callback_smoke",
        "solver_integration",
        "PyWarpX final-hook callback smoke",
        "pass" if ready else "fail",
        "The planned final PyWarpX hook skeletons must register and exchange scalar state in contract order.",
        path,
        (
            "The callback smoke registers all planned hook skeletons in PyWarpX Python callback containers, streams all fixed schedule rows, and invokes the hooks in final-contract order without particle arrays."
            if ready
            else "The PyWarpX final-hook callback smoke is incomplete or missing non-promotion safeguards."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "scope": payload.get("scope", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "ready_case_count": payload.get("ready_case_count", "missing"),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
            "total_schedule_rows_streamed": payload.get(
                "total_schedule_rows_streamed", "missing"
            ),
            "total_hook_invocation_count": payload.get(
                "total_hook_invocation_count", "missing"
            ),
            "max_rows_buffered_at_once": payload.get(
                "max_rows_buffered_at_once", "missing"
            ),
            "particle_arrays_allocated": payload.get(
                "particle_arrays_allocated", "missing"
            ),
            "hook_count": len(hook_order),
            "callback_points": callback_points,
            "case_statuses": sorted(set(case_statuses)),
        },
    )


def final_solver_native_bridge_smoke_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_solver_native_bridge_smoke",
            "solver_integration",
            "PyWarpX native callback bridge smoke",
            "missing",
            "The planned final PyWarpX hook skeletons must install through native libwarpx callback points in a tiny RAM-light domain.",
            path,
            "The PyWarpX native callback bridge smoke is missing.",
        )

    cases = payload.get("cases", [])
    registration = payload.get("registration", {})
    case_statuses = [str(case.get("status", "missing")) for case in cases]
    validation_error_count = payload.get("validation_error_count", -1)
    if validation_error_count is None:
        validation_error_count = -1
    registration_modes = sorted(
        {
            str(item.get("registration_mode", "missing"))
            for item in registration.values()
        }
    )
    ready = (
        payload.get("status") == "native_bridge_smoke_ready_not_executable_final_runs"
        and payload.get("scope")
        == "native_bridge_smoke_only_not_executable_final_solver_not_paper_promotion"
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("ready_case_count", 0) or 0) == 9
        and int(validation_error_count) == 0
        and payload.get("native_warpx_initialized") is True
        and payload.get("native_callback_registration_ok") is True
        and int(payload.get("native_callback_point_call_count", 0) or 0) > 0
        and int(payload.get("total_schedule_rows_streamed", 0) or 0) == 90_000
        and int(payload.get("total_hook_invocation_count", 0) or 0) > 0
        and int(payload.get("max_rows_buffered_at_once", 0) or 0) <= 1
        and payload.get("single_real_electron_records_used") is False
        and payload.get("particle_arrays_allocated") is False
        and len(registration) >= 7
        and all(item.get("installed") is True for item in registration.values())
        and all(
            status == "native_bridge_smoke_ready_not_executable_final_run"
            for status in case_statuses
        )
        and all(case.get("hook_order_ok") is True for case in cases)
    )
    return component(
        "final_solver_native_bridge_smoke",
        "solver_integration",
        "PyWarpX native callback bridge smoke",
        "pass" if ready else "fail",
        "The planned final PyWarpX hook skeletons must install through native libwarpx callback points in a tiny RAM-light domain.",
        path,
        (
            "The native bridge smoke initializes a tiny RZ WarpX domain, installs all planned final hook skeletons through libwarpx callback points, streams the fixed schedules, and records native callback traffic without particle arrays."
            if ready
            else "The PyWarpX native callback bridge smoke is incomplete or missing non-promotion safeguards."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "scope": payload.get("scope", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "ready_case_count": payload.get("ready_case_count", "missing"),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
            "native_warpx_initialized": payload.get(
                "native_warpx_initialized", "missing"
            ),
            "native_callback_registration_ok": payload.get(
                "native_callback_registration_ok", "missing"
            ),
            "native_callback_point_call_count": payload.get(
                "native_callback_point_call_count", "missing"
            ),
            "total_schedule_rows_streamed": payload.get(
                "total_schedule_rows_streamed", "missing"
            ),
            "total_hook_invocation_count": payload.get(
                "total_hook_invocation_count", "missing"
            ),
            "max_rows_buffered_at_once": payload.get(
                "max_rows_buffered_at_once", "missing"
            ),
            "particle_arrays_allocated": payload.get(
                "particle_arrays_allocated", "missing"
            ),
            "registration_modes": registration_modes,
            "tiny_native_domain": payload.get("tiny_native_domain", {}),
            "case_statuses": sorted(set(case_statuses)),
        },
    )


def final_solver_native_paper_geometry_preflight_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_solver_native_paper_geometry_preflight",
            "solver_integration",
            "PyWarpX native paper-geometry preflight",
            "missing",
            "The native final-solver callback path must initialize on the Gourbin paper RZ extents before final paper runs.",
            path,
            "The PyWarpX native paper-geometry preflight is missing.",
        )

    cases = payload.get("cases", [])
    registration = payload.get("registration", {})
    case_statuses = [str(case.get("status", "missing")) for case in cases]
    cell_counts = payload.get("preflight_domain_cell_counts", {})
    geometry = payload.get("paper_geometry", {})
    template_check = payload.get("template_geometry_check", {})
    validation_error_count = payload.get("validation_error_count", -1)
    if validation_error_count is None:
        validation_error_count = -1
    ready = (
        payload.get("status") == "native_paper_geometry_preflight_ready_not_final_runs"
        and payload.get("scope")
        == "native_paper_geometry_preflight_only_not_executable_final_solver_not_paper_promotion"
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("ready_case_count", 0) or 0) == 9
        and int(validation_error_count) == 0
        and payload.get("native_warpx_initialized") is True
        and payload.get("native_callback_registration_ok") is True
        and template_check.get("paper_geometry_matches_templates") is True
        and geometry.get("geometry") == "RZ"
        and float(geometry.get("domain_radius_m", 0.0) or 0.0) == 1200.0
        and float(geometry.get("domain_height_m", 0.0) or 0.0) == 3000.0
        and float(geometry.get("acceleration_z_max_m", 0.0) or 0.0) == 400.0
        and float(geometry.get("electric_field_v_per_m", 0.0) or 0.0) == 400_000.0
        and int(cell_counts.get("total_rz_cells", 0) or 0) > 0
        and int(cell_counts.get("total_rz_cells", 10**9) or 10**9) <= 2_000
        and int(cell_counts.get("acceleration_region_rz_cells", 0) or 0) > 0
        and int(cell_counts.get("zero_initial_field_rz_cells", 0) or 0) > 0
        and int(payload.get("native_callback_point_call_count", 0) or 0) > 0
        and int(payload.get("total_schedule_rows_streamed", 0) or 0) == 90_000
        and int(payload.get("total_hook_invocation_count", 0) or 0) > 0
        and int(payload.get("max_rows_buffered_at_once", 0) or 0) <= 1
        and payload.get("single_real_electron_records_used") is False
        and payload.get("particle_arrays_allocated") is False
        and payload.get("final_run_validated") is False
        and all(item.get("installed") is True for item in registration.values())
        and all(
            status == "native_paper_geometry_preflight_ready_not_final_run"
            for status in case_statuses
        )
        and all(case.get("hook_order_ok") is True for case in cases)
        and all(case.get("seed_schedule_cap_ok") is True for case in cases)
    )
    return component(
        "final_solver_native_paper_geometry_preflight",
        "solver_integration",
        "PyWarpX native paper-geometry preflight",
        "pass" if ready else "fail",
        "The native final-solver callback path must initialize on the Gourbin paper RZ extents before final paper runs.",
        path,
        (
            "The native preflight initializes WarpX on the 1200 m by 3000 m RZ paper extents with a coarse RAM-light grid, installs final hook callbacks, confirms the finite 400 m acceleration region, streams all fixed schedules one row at a time, and keeps the artifact non-promoting."
            if ready
            else "The native paper-geometry preflight is incomplete or missing required non-promotion safeguards."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "scope": payload.get("scope", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "ready_case_count": payload.get("ready_case_count", "missing"),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
            "paper_geometry": geometry,
            "preflight_domain": payload.get("preflight_domain", {}),
            "cell_counts": cell_counts,
            "estimated_field_and_scratch_bytes": payload.get(
                "estimated_field_and_scratch_bytes", "missing"
            ),
            "template_geometry_matches_templates": template_check.get(
                "paper_geometry_matches_templates", "missing"
            ),
            "native_warpx_initialized": payload.get(
                "native_warpx_initialized", "missing"
            ),
            "native_callback_registration_ok": payload.get(
                "native_callback_registration_ok", "missing"
            ),
            "total_schedule_rows_streamed": payload.get(
                "total_schedule_rows_streamed", "missing"
            ),
            "max_rows_buffered_at_once": payload.get(
                "max_rows_buffered_at_once", "missing"
            ),
            "particle_arrays_allocated": payload.get(
                "particle_arrays_allocated", "missing"
            ),
            "case_statuses": sorted(set(case_statuses)),
        },
    )


def final_solver_native_paper_geometry_grid_coupling_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_solver_native_paper_geometry_grid_coupling_smoke",
            "solver_integration",
            "PyWarpX native paper-geometry grid coupling",
            "missing",
            "The native final-solver path must couple weighted sources into paper-domain-shaped low-energy, conductivity, and Ez grid fields before final paper runs.",
            path,
            "The PyWarpX native paper-geometry grid-coupling smoke is missing.",
        )

    cases = payload.get("cases", [])
    registration = payload.get("registration", {})
    case_statuses = [str(case.get("status", "missing")) for case in cases]
    cell_counts = payload.get("preflight_domain_cell_counts", {})
    geometry = payload.get("paper_geometry", {})
    template_check = payload.get("template_geometry_check", {})
    relaxation_check = payload.get("masked_uniform_maxwell_relaxation_check", {})
    validation_error_count = payload.get("validation_error_count", -1)
    if validation_error_count is None:
        validation_error_count = -1

    def case_grid_ready(case: dict[str, Any]) -> bool:
        final_grid = case.get("final_grid_summary", {})
        return (
            case.get("hook_order_ok") is True
            and case.get("seed_schedule_cap_ok") is True
            and case.get("source_deposition_weight_conserved") is True
            and case.get("density_fields_nonnegative") is True
            and case.get("field_update_monotonic") is True
            and case.get("zero_field_preserved") is True
            and case.get("particle_arrays_allocated") is False
            and case.get("grid_field_arrays_allocated") is True
            and float(final_grid.get("max_low_energy_electron_density_m3", 0.0) or 0.0)
            > 0.0
            and float(final_grid.get("max_zero_region_abs_field_v_per_m", 1.0))
            == 0.0
            and Path(str(case.get("grid_fields_npz_path", ""))).exists()
            and Path(
                str(case.get("native_paper_geometry_grid_coupling_smoke_path", ""))
            ).exists()
        )

    ready = (
        payload.get("status")
        == "native_paper_geometry_grid_coupling_smoke_ready_not_final_runs"
        and payload.get("scope")
        == "native_paper_geometry_grid_coupling_smoke_only_not_executable_final_solver_not_paper_promotion"
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("ready_case_count", 0) or 0) == 9
        and int(validation_error_count) == 0
        and payload.get("native_warpx_initialized") is True
        and payload.get("native_callback_registration_ok") is True
        and template_check.get("paper_geometry_matches_templates") is True
        and geometry.get("geometry") == "RZ"
        and float(geometry.get("domain_radius_m", 0.0) or 0.0) == 1200.0
        and float(geometry.get("domain_height_m", 0.0) or 0.0) == 3000.0
        and float(geometry.get("acceleration_z_max_m", 0.0) or 0.0) == 400.0
        and int(cell_counts.get("total_rz_cells", 0) or 0) > 0
        and int(cell_counts.get("total_rz_cells", 10**9) or 10**9) <= 2_000
        and int(cell_counts.get("acceleration_region_rz_cells", 0) or 0) > 0
        and int(cell_counts.get("zero_initial_field_rz_cells", 0) or 0) > 0
        and int(payload.get("source_region_cell_count", 0) or 0) > 0
        and int(payload.get("total_schedule_rows_streamed", 0) or 0) == 90_000
        and int(payload.get("max_rows_buffered_at_once", 0) or 0) <= 1
        and payload.get("single_real_electron_records_used") is False
        and payload.get("particle_arrays_allocated") is False
        and payload.get("grid_field_arrays_allocated") is True
        and payload.get("final_run_validated") is False
        and relaxation_check.get("passed") is True
        and all(item.get("installed") is True for item in registration.values())
        and all(
            status == "native_paper_geometry_grid_coupling_smoke_ready_not_final_run"
            for status in case_statuses
        )
        and all(case_grid_ready(case) for case in cases)
    )
    return component(
        "final_solver_native_paper_geometry_grid_coupling_smoke",
        "solver_integration",
        "PyWarpX native paper-geometry grid coupling",
        "pass" if ready else "fail",
        "The native final-solver path must couple weighted sources into paper-domain-shaped low-energy, conductivity, and Ez grid fields before final paper runs.",
        path,
        (
            "The paper-geometry grid-coupling smoke initializes native WarpX on the paper RZ extents, streams all fixed schedules, deposits weighted low-energy and ion density into coarse paper-domain arrays, updates conductivity and finite-region Ez relaxation, preserves zero field above the acceleration region, and remains non-promoting."
            if ready
            else "The native paper-geometry grid-coupling smoke is incomplete or missing required non-promotion/grid-field safeguards."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "scope": payload.get("scope", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "ready_case_count": payload.get("ready_case_count", "missing"),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
            "paper_geometry": geometry,
            "preflight_domain": payload.get("preflight_domain", {}),
            "cell_counts": cell_counts,
            "source_region_cell_count": payload.get(
                "source_region_cell_count", "missing"
            ),
            "estimated_field_and_scratch_bytes": payload.get(
                "estimated_field_and_scratch_bytes", "missing"
            ),
            "template_geometry_matches_templates": template_check.get(
                "paper_geometry_matches_templates", "missing"
            ),
            "total_schedule_rows_streamed": payload.get(
                "total_schedule_rows_streamed", "missing"
            ),
            "max_rows_buffered_at_once": payload.get(
                "max_rows_buffered_at_once", "missing"
            ),
            "grid_field_schema": payload.get("grid_field_schema", []),
            "masked_uniform_maxwell_relaxation_check": relaxation_check,
            "particle_arrays_allocated": payload.get(
                "particle_arrays_allocated", "missing"
            ),
            "grid_field_arrays_allocated": payload.get(
                "grid_field_arrays_allocated", "missing"
            ),
            "case_statuses": sorted(set(case_statuses)),
        },
    )


def final_solver_native_paper_geometry_grid_output_package_smoke_component(
    path: Path,
) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_solver_native_paper_geometry_grid_output_package_smoke",
            "solver_integration",
            "Native paper-geometry grid output package smoke",
            "missing",
            "The native paper-geometry grid-coupling path must emit the seven validator-style per-case output artifacts without promoting them as final paper runs.",
            path,
            "The native paper-geometry grid output-package smoke is missing.",
        )

    cases = payload.get("cases", [])
    case_statuses = [str(case.get("status", "missing")) for case in cases]
    validation_error_count = payload.get("validation_error_count", -1)
    if validation_error_count is None:
        validation_error_count = -1

    def required_paths_exist(case: dict[str, Any]) -> bool:
        files = case.get("required_files", {})
        return all(Path(str(path)).exists() for path in files.values())

    ready = (
        payload.get("status")
        == "native_paper_geometry_grid_output_package_smoke_ready_not_executable_final_runs"
        and payload.get("scope")
        == "native_paper_geometry_grid_output_package_smoke_only_not_executable_final_solver_not_paper_promotion"
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("ready_case_count", 0) or 0) == 9
        and int(validation_error_count) == 0
        and int(payload.get("required_files_per_case", 0) or 0) == 7
        and payload.get("paper_geometry_grid_projection") is True
        and payload.get("aggregate_projection_only") is False
        and payload.get("final_run_validated") is False
        and all(
            status
            == "native_paper_geometry_grid_output_package_smoke_ready_not_final_run"
            for status in case_statuses
        )
        and all(case.get("required_files_present") is True for case in cases)
        and all(required_paths_exist(case) for case in cases)
        and all(int(case.get("seed_schedule_remaining_macro_particles", -1)) == 0 for case in cases)
        and all(not case.get("summary_missing_keys") for case in cases)
        and all(not case.get("field_collapse_missing_keys") for case in cases)
        and all(case.get("paper_geometry_grid_projection") is True for case in cases)
        and all(case.get("aggregate_projection_only") is False for case in cases)
        and all(case.get("zero_field_preserved") is True for case in cases)
        and all(float(case.get("max_zero_region_abs_field_v_per_m", 1.0)) == 0.0 for case in cases)
        and all(
            case.get("source_case_status")
            == "native_paper_geometry_grid_coupling_smoke_ready_not_final_run"
            for case in cases
        )
        and all(case.get("final_run_validated") is False for case in cases)
    )
    max_electron_mps = max(
        [int(case.get("macro_electron_count", 0) or 0) for case in cases] or [0]
    )
    max_photon_mps = max(
        [int(case.get("macro_photon_count", 0) or 0) for case in cases] or [0]
    )
    return component(
        "final_solver_native_paper_geometry_grid_output_package_smoke",
        "solver_integration",
        "Native paper-geometry grid output package smoke",
        "pass" if ready else "fail",
        "The native paper-geometry grid-coupling path must emit the seven validator-style per-case output artifacts without promoting them as final paper runs.",
        path,
        (
            "The native paper-geometry grid output-package smoke writes time series, paper-domain density and field profiles, summary, field-collapse metrics, macro-count CSV, and low-energy density NPZ files for all nine cases while preserving grid projection and non-promotion status."
            if ready
            else "The native paper-geometry grid output-package smoke is incomplete or missing required grid-projection/non-promotion safeguards."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "scope": payload.get("scope", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "ready_case_count": payload.get("ready_case_count", "missing"),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
            "required_files_per_case": payload.get(
                "required_files_per_case", "missing"
            ),
            "paper_geometry_grid_projection": payload.get(
                "paper_geometry_grid_projection", "missing"
            ),
            "aggregate_projection_only": payload.get(
                "aggregate_projection_only", "missing"
            ),
            "final_run_validated": payload.get("final_run_validated", "missing"),
            "max_macro_electron_count": max_electron_mps,
            "max_macro_photon_count": max_photon_mps,
            "case_statuses": sorted(set(case_statuses)),
        },
    )


def final_solver_native_paper_geometry_grid_output_certification_smoke_component(
    path: Path,
) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_solver_native_paper_geometry_grid_output_certification_smoke",
            "solver_integration",
            "Native paper-geometry grid output-package certification smoke",
            "missing",
            "Native paper-geometry grid output packages must carry same-setup/readiness certificates while remaining non-promoted final runs.",
            path,
            "The native paper-geometry grid output-package certification smoke is missing.",
        )

    certs = payload.get("certifications", [])
    validation_error_count = payload.get("validation_error_count", -1)
    if validation_error_count is None:
        validation_error_count = -1
    ready = (
        payload.get("status")
        == "native_paper_geometry_grid_output_package_certification_smoke_ready_not_final_runs"
        and payload.get("scope")
        == "native_paper_geometry_grid_output_package_certification_smoke_only_not_final_promotion"
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("geometry_and_source_ready_count", 0) or 0) == 9
        and int(payload.get("self_quenching_ready_count", 0) or 0) == 9
        and int(payload.get("full_electron_photon_ready_count", 0) or 0) == 9
        and int(payload.get("paper_geometry_grid_projection_count", 0) or 0) == 9
        and int(payload.get("aggregate_projection_false_count", 0) or 0) == 9
        and int(payload.get("final_run_validated_count", -1)) == 0
        and int(validation_error_count) == 0
        and all(cert.get("geometry_and_source_setup_ok") is True for cert in certs)
        and all(cert.get("self_quenching_assessment_ready") is True for cert in certs)
        and all(cert.get("full_electron_photon_assessment_ready") is True for cert in certs)
        and all(cert.get("paper_geometry_grid_projection") is True for cert in certs)
        and all(cert.get("aggregate_projection_only") is False for cert in certs)
        and all(cert.get("final_run_validated") is False for cert in certs)
        and all(not cert.get("failed_required_checks") for cert in certs)
    )
    return component(
        "final_solver_native_paper_geometry_grid_output_certification_smoke",
        "solver_integration",
        "Native paper-geometry grid output-package certification smoke",
        "pass" if ready else "fail",
        "Native paper-geometry grid output packages must carry same-setup/readiness certificates while remaining non-promoted final runs.",
        path,
        (
            "The native paper-geometry grid output-package certification smoke writes per-case same-setup certificates with geometry/source, self-quenching, electron/photon readiness, and grid-projection evidence true while keeping final_run_validated false."
            if ready
            else "The native paper-geometry grid output-package certification smoke is incomplete or missing non-promotion/grid-projection safeguards."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "scope": payload.get("scope", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "geometry_and_source_ready_count": payload.get(
                "geometry_and_source_ready_count", "missing"
            ),
            "self_quenching_ready_count": payload.get(
                "self_quenching_ready_count", "missing"
            ),
            "full_electron_photon_ready_count": payload.get(
                "full_electron_photon_ready_count", "missing"
            ),
            "paper_geometry_grid_projection_count": payload.get(
                "paper_geometry_grid_projection_count", "missing"
            ),
            "aggregate_projection_false_count": payload.get(
                "aggregate_projection_false_count", "missing"
            ),
            "final_run_validated_count": payload.get(
                "final_run_validated_count", "missing"
            ),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
        },
    )


def final_solver_native_paper_geometry_grid_validator_rehearsal_component(
    path: Path,
) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_solver_native_paper_geometry_grid_validator_rehearsal",
            "solver_integration",
            "Native paper-geometry grid final-validator rehearsal",
            "missing",
            "Native paper-geometry grid output packages must be clean under the real final validator except for the intentional non-promoted manifest status.",
            path,
            "The native paper-geometry grid final-validator rehearsal is missing.",
        )

    cases = payload.get("cases", [])
    validation_error_count = sum(
        int(payload.get(key, 0) or 0)
        for key in [
            "missing_file_error_count",
            "schema_error_count",
            "certification_error_count",
            "seed_schedule_error_count",
            "seed_schedule_output_error_count",
        ]
    )
    expected_reason = payload.get("expected_failure_reason")
    ready = (
        payload.get("status")
        == "native_paper_geometry_grid_final_validator_rehearsal_ready_not_final_runs"
        and payload.get("scope")
        == "native_paper_geometry_grid_final_validator_rehearsal_only_not_final_promotion"
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("only_manifest_status_failure_count", 0) or 0) == 9
        and validation_error_count == 0
        and int(payload.get("final_run_validated_count", -1)) == 0
        and payload.get("paper_target_and_convergence_gates_mocked_ready") is True
        and all(case.get("status") == "validator_rehearsal_ready_not_final_run" for case in cases)
        and all(case.get("failure_reasons") == [expected_reason] for case in cases)
    )
    return component(
        "final_solver_native_paper_geometry_grid_validator_rehearsal",
        "solver_integration",
        "Native paper-geometry grid final-validator rehearsal",
        "pass" if ready else "fail",
        "Native paper-geometry grid output packages must be clean under the real final validator except for the intentional non-promoted manifest status.",
        path,
        (
            "The native paper-geometry grid final-validator rehearsal calls the real validate_run path and finds no missing files, schema errors, certification errors, or seed-schedule errors; each case fails only because it is not marked passed."
            if ready
            else "The native paper-geometry grid final-validator rehearsal found artifact, schema, certification, or seed-schedule issues beyond the intentional non-promotion status."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "scope": payload.get("scope", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "only_manifest_status_failure_count": payload.get(
                "only_manifest_status_failure_count", "missing"
            ),
            "missing_file_error_count": payload.get(
                "missing_file_error_count", "missing"
            ),
            "schema_error_count": payload.get("schema_error_count", "missing"),
            "certification_error_count": payload.get(
                "certification_error_count", "missing"
            ),
            "seed_schedule_error_count": payload.get(
                "seed_schedule_error_count", "missing"
            ),
            "seed_schedule_output_error_count": payload.get(
                "seed_schedule_output_error_count", "missing"
            ),
            "final_run_validated_count": payload.get(
                "final_run_validated_count", "missing"
            ),
            "expected_failure_reason": expected_reason,
        },
    )


def final_solver_native_grid_coupling_smoke_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_solver_native_grid_coupling_smoke",
            "solver_integration",
            "PyWarpX native tiny-grid coupling smoke",
            "missing",
            "The final PyWarpX hook skeletons must update weighted low-energy grid fields, conductivity, and Ez relaxation through native callback points in a RAM-light smoke.",
            path,
            "The PyWarpX native tiny-grid coupling smoke is missing.",
        )

    cases = payload.get("cases", [])
    registration = payload.get("registration", {})
    case_statuses = [str(case.get("status", "missing")) for case in cases]
    validation_error_count = payload.get("validation_error_count", -1)
    if validation_error_count is None:
        validation_error_count = -1
    uniform_relaxation = payload.get("uniform_maxwell_relaxation_grid_check", {})
    registration_modes = sorted(
        {
            str(item.get("registration_mode", "missing"))
            for item in registration.values()
        }
    )
    ready = (
        payload.get("status")
        == "native_grid_coupling_smoke_ready_not_executable_final_runs"
        and payload.get("scope")
        == "native_grid_coupling_smoke_only_not_executable_final_solver_not_paper_promotion"
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("ready_case_count", 0) or 0) == 9
        and int(validation_error_count) == 0
        and payload.get("native_warpx_initialized") is True
        and payload.get("native_callback_registration_ok") is True
        and int(payload.get("native_callback_point_call_count", 0) or 0) > 0
        and int(payload.get("total_schedule_rows_streamed", 0) or 0) == 90_000
        and int(payload.get("total_hook_invocation_count", 0) or 0) > 0
        and int(payload.get("max_rows_buffered_at_once", 0) or 0) <= 1
        and payload.get("single_real_electron_records_used") is False
        and payload.get("particle_arrays_allocated") is False
        and payload.get("grid_field_arrays_allocated") is True
        and uniform_relaxation.get("passed") is True
        and len(registration) >= 7
        and all(item.get("installed") is True for item in registration.values())
        and all(
            status == "native_grid_coupling_smoke_ready_not_executable_final_run"
            for status in case_statuses
        )
        and all(case.get("hook_order_ok") is True for case in cases)
        and all(case.get("source_deposition_weight_conserved") is True for case in cases)
        and all(case.get("density_fields_nonnegative") is True for case in cases)
        and all(case.get("field_update_monotonic") is True for case in cases)
    )
    max_density = max(
        [
            float(
                case.get("final_grid_summary", {}).get(
                    "max_low_energy_electron_density_m3", 0.0
                )
                or 0.0
            )
            for case in cases
        ]
        or [0.0]
    )
    min_field_fraction = min(
        [
            float(case.get("final_grid_summary", {}).get("min_field_fraction", 1.0) or 1.0)
            for case in cases
        ]
        or [1.0]
    )
    return component(
        "final_solver_native_grid_coupling_smoke",
        "solver_integration",
        "PyWarpX native tiny-grid coupling smoke",
        "pass" if ready else "fail",
        "The final PyWarpX hook skeletons must update weighted low-energy grid fields, conductivity, and Ez relaxation through native callback points in a RAM-light smoke.",
        path,
        (
            "The native tiny-grid smoke streams the fixed schedules, deposits weighted low-energy source terms into grid density fields, derives conductivity, relaxes Ez monotonically, and verifies the uniform Maxwell decay law without particle arrays."
            if ready
            else "The PyWarpX native tiny-grid coupling smoke is incomplete or missing non-promotion safeguards."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "scope": payload.get("scope", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "ready_case_count": payload.get("ready_case_count", "missing"),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
            "native_warpx_initialized": payload.get(
                "native_warpx_initialized", "missing"
            ),
            "native_callback_registration_ok": payload.get(
                "native_callback_registration_ok", "missing"
            ),
            "native_callback_point_call_count": payload.get(
                "native_callback_point_call_count", "missing"
            ),
            "total_schedule_rows_streamed": payload.get(
                "total_schedule_rows_streamed", "missing"
            ),
            "total_hook_invocation_count": payload.get(
                "total_hook_invocation_count", "missing"
            ),
            "max_rows_buffered_at_once": payload.get(
                "max_rows_buffered_at_once", "missing"
            ),
            "particle_arrays_allocated": payload.get(
                "particle_arrays_allocated", "missing"
            ),
            "grid_field_arrays_allocated": payload.get(
                "grid_field_arrays_allocated", "missing"
            ),
            "registration_modes": registration_modes,
            "grid_shape": payload.get("grid_shape", "missing"),
            "max_low_energy_electron_density_m3": max_density,
            "min_field_fraction": min_field_fraction,
            "uniform_relaxation_abs_error": uniform_relaxation.get(
                "abs_error", "missing"
            ),
            "case_statuses": sorted(set(case_statuses)),
        },
    )


def final_solver_native_macro_state_smoke_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_solver_native_macro_state_smoke",
            "solver_integration",
            "PyWarpX native weighted macro-particle state smoke",
            "missing",
            "The final PyWarpX hook skeletons must carry bounded weighted electron/photon/positron macro-particle arrays with the contract fields through native callback points.",
            path,
            "The PyWarpX native weighted macro-particle state smoke is missing.",
        )

    cases = payload.get("cases", [])
    registration = payload.get("registration", {})
    schemas = payload.get("particle_field_schema", {})
    caps = payload.get("macro_particle_caps", {})
    case_statuses = [str(case.get("status", "missing")) for case in cases]
    validation_error_count = payload.get("validation_error_count", -1)
    if validation_error_count is None:
        validation_error_count = -1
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
    registration_modes = sorted(
        {
            str(item.get("registration_mode", "missing"))
            for item in registration.values()
        }
    )
    ready = (
        payload.get("status")
        == "native_macro_state_smoke_ready_not_executable_final_runs"
        and payload.get("scope")
        == "native_macro_state_smoke_only_not_executable_final_solver_not_paper_promotion"
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("ready_case_count", 0) or 0) == 9
        and int(validation_error_count) == 0
        and payload.get("native_warpx_initialized") is True
        and payload.get("native_callback_registration_ok") is True
        and int(payload.get("native_callback_point_call_count", 0) or 0) > 0
        and int(payload.get("total_schedule_rows_streamed", 0) or 0) == 90_000
        and int(payload.get("total_hook_invocation_count", 0) or 0) > 0
        and int(payload.get("max_rows_buffered_at_once", 0) or 0) <= 1
        and payload.get("single_real_electron_records_used") is False
        and payload.get("particle_arrays_allocated") is True
        and payload.get("grid_field_arrays_allocated") is True
        and schema_ready
        and int(payload.get("max_active_electron_macro_particles", 10**9) or 10**9)
        <= int(caps.get("electron_mps", 0) or 0)
        and int(payload.get("max_active_photon_macro_particles", 10**9) or 10**9)
        <= int(caps.get("photon_mps", 0) or 0)
        and int(payload.get("max_active_positron_macro_particles", 10**9) or 10**9)
        <= int(caps.get("positron_mps", 0) or 0)
        and float(payload.get("min_electron_macro_particle_weight", 0.0) or 0.0) > 1.0
        and len(registration) >= 7
        and all(item.get("installed") is True for item in registration.values())
        and all(
            status == "native_macro_state_smoke_ready_not_executable_final_run"
            for status in case_statuses
        )
        and all(case.get("hook_order_ok") is True for case in cases)
        and all(case.get("particle_schema_ok") is True for case in cases)
        and all(case.get("source_deposition_weight_conserved") is True for case in cases)
        and all(case.get("density_fields_nonnegative") is True for case in cases)
        and all(case.get("field_update_monotonic") is True for case in cases)
    )
    return component(
        "final_solver_native_macro_state_smoke",
        "solver_integration",
        "PyWarpX native weighted macro-particle state smoke",
        "pass" if ready else "fail",
        "The final PyWarpX hook skeletons must carry bounded weighted electron/photon/positron macro-particle arrays with the contract fields through native callback points.",
        path,
        (
            "The native macro-state smoke streams fixed schedules into weighted electron macro-particle arrays, carries photon/positron weighted records, deposits low-energy source terms to grid fields, and keeps all active macro-particle counts inside the declared caps."
            if ready
            else "The PyWarpX native weighted macro-particle state smoke is incomplete or missing non-promotion safeguards."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "scope": payload.get("scope", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "ready_case_count": payload.get("ready_case_count", "missing"),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
            "native_warpx_initialized": payload.get(
                "native_warpx_initialized", "missing"
            ),
            "native_callback_registration_ok": payload.get(
                "native_callback_registration_ok", "missing"
            ),
            "native_callback_point_call_count": payload.get(
                "native_callback_point_call_count", "missing"
            ),
            "total_schedule_rows_streamed": payload.get(
                "total_schedule_rows_streamed", "missing"
            ),
            "total_hook_invocation_count": payload.get(
                "total_hook_invocation_count", "missing"
            ),
            "particle_arrays_allocated": payload.get(
                "particle_arrays_allocated", "missing"
            ),
            "grid_field_arrays_allocated": payload.get(
                "grid_field_arrays_allocated", "missing"
            ),
            "macro_particle_caps": caps,
            "max_active_electron_macro_particles": payload.get(
                "max_active_electron_macro_particles", "missing"
            ),
            "max_active_photon_macro_particles": payload.get(
                "max_active_photon_macro_particles", "missing"
            ),
            "max_active_positron_macro_particles": payload.get(
                "max_active_positron_macro_particles", "missing"
            ),
            "min_electron_macro_particle_weight": payload.get(
                "min_electron_macro_particle_weight", "missing"
            ),
            "schema_ready": schema_ready,
            "registration_modes": registration_modes,
            "case_statuses": sorted(set(case_statuses)),
        },
    )

def final_solver_native_research_process_smoke_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_solver_native_research_process_smoke",
            "solver_integration",
            "Native reference-process coupling smoke",
            "missing",
            "The native final-solver callback path must call reference-backed ESTAR, XCOM, low-energy swarm, and Maxwell-relaxation process kernels without expanding real electrons.",
            path,
            "The native reference-process coupling smoke is missing.",
        )

    cases = payload.get("cases", [])
    case_statuses = [str(case.get("status", "missing")) for case in cases]
    caps = payload.get("macro_particle_caps", {})
    required_processes = {
        "estar_stopping",
        "moller_secondary_bookkeeping",
        "estar_bremsstrahlung_source",
        "xcom_photon_attenuation",
        "swarm_low_energy_attachment_mobility",
        "conductivity_maxwell_relaxation",
    }
    case_process_ready = all(
        required_processes.issubset(
            {
                key
                for key, value in case.get("process_call_counts", {}).items()
                if int(value or 0) > 0
            }
        )
        for case in cases
    )
    reference_paths = payload.get("reference_paths", {})
    reference_paths_exist = all(
        (ROOT / str(path)).exists() for path in reference_paths.values()
    )
    try:
        case_count = int(payload.get("case_count", 0) or 0)
        ready_case_count = int(payload.get("ready_case_count", 0) or 0)
        validation_error_count = int(payload.get("validation_error_count", -1))
        total_rows = int(payload.get("total_schedule_rows_streamed", -1))
        total_hooks = int(payload.get("total_hook_invocation_count", -1))
        max_buffered = int(payload.get("max_rows_buffered_at_once", -1))
        max_electron_mps = int(payload.get("max_active_electron_macro_particles", -1))
        max_photon_mps = int(payload.get("max_active_photon_macro_particles", -1))
        max_positron_mps = int(payload.get("max_active_positron_macro_particles", -1))
    except (TypeError, ValueError):
        case_count = ready_case_count = validation_error_count = -1
        total_rows = total_hooks = max_buffered = -1
        max_electron_mps = max_photon_mps = max_positron_mps = -1
    ready = (
        payload.get("status")
        == "native_research_process_smoke_ready_not_executable_final_runs"
        and payload.get("scope")
        == "native_research_process_smoke_only_not_executable_final_solver_not_paper_promotion"
        and case_count == 9
        and ready_case_count == 9
        and validation_error_count == 0
        and payload.get("native_warpx_initialized") is True
        and payload.get("native_callback_registration_ok") is True
        and int(payload.get("native_callback_point_call_count", 0) or 0) > 0
        and total_rows == 90_000
        and total_hooks > 0
        and max_buffered <= 1
        and payload.get("single_real_electron_records_used") is False
        and payload.get("particle_arrays_allocated") is False
        and payload.get("aggregate_case_state_only") is True
        and len(payload.get("reference_process_models", [])) >= 7
        and reference_paths_exist
        and max_electron_mps <= int(caps.get("electron_mps", 0) or 0)
        and max_photon_mps <= int(caps.get("photon_mps", 0) or 0)
        and max_positron_mps <= int(caps.get("positron_mps", 0) or 0)
        and all(
            status == "native_research_process_smoke_ready_not_executable_final_run"
            for status in case_statuses
        )
        and all(case.get("hook_order_ok") is True for case in cases)
        and all(case.get("process_ready") is True for case in cases)
        and case_process_ready
        and all(case.get("caps_ok") is True for case in cases)
        and all(case.get("density_fields_nonnegative") is True for case in cases)
        and all(case.get("field_update_monotonic") is True for case in cases)
        and all(
            case.get("final_state", {}).get("low_energy_electron_density_m3", 0.0)
            > 0.0
            for case in cases
        )
        and all(
            case.get("final_state", {}).get("field_fraction", 1.0) < 1.0
            for case in cases
        )
    )
    return component(
        "final_solver_native_research_process_smoke",
        "solver_integration",
        "Native reference-process coupling smoke",
        "pass" if ready else "fail",
        "The native final-solver callback path must call reference-backed ESTAR, XCOM, low-energy swarm, and Maxwell-relaxation process kernels without expanding real electrons.",
        path,
        (
            "The native research-process smoke streams all nine fixed schedules through native callback points and calls ESTAR, bounded Moller-like, Seltzer-Berger/ESTAR bremsstrahlung, XCOM, swarm, and Maxwell-relaxation kernels under macro-particle caps."
            if ready
            else "The native research-process smoke is incomplete, missing reference process calls, or violates macro-particle/callback safeguards."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "scope": payload.get("scope", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "ready_case_count": payload.get("ready_case_count", "missing"),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
            "native_callback_point_call_count": payload.get(
                "native_callback_point_call_count", "missing"
            ),
            "total_schedule_rows_streamed": payload.get(
                "total_schedule_rows_streamed", "missing"
            ),
            "total_hook_invocation_count": payload.get(
                "total_hook_invocation_count", "missing"
            ),
            "max_rows_buffered_at_once": payload.get(
                "max_rows_buffered_at_once", "missing"
            ),
            "single_real_electron_records_used": payload.get(
                "single_real_electron_records_used", "missing"
            ),
            "particle_arrays_allocated": payload.get(
                "particle_arrays_allocated", "missing"
            ),
            "aggregate_case_state_only": payload.get(
                "aggregate_case_state_only", "missing"
            ),
            "reference_process_models": payload.get(
                "reference_process_models", []
            ),
            "reference_paths_exist": reference_paths_exist,
            "max_active_electron_macro_particles": payload.get(
                "max_active_electron_macro_particles", "missing"
            ),
            "max_active_photon_macro_particles": payload.get(
                "max_active_photon_macro_particles", "missing"
            ),
            "max_active_positron_macro_particles": payload.get(
                "max_active_positron_macro_particles", "missing"
            ),
            "case_statuses": sorted(set(case_statuses)),
            "case_process_ready": case_process_ready,
        },
    )


def final_solver_native_output_package_smoke_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_solver_native_output_package_smoke",
            "solver_integration",
            "Native final-output package smoke",
            "missing",
            "The native final-solver path must be able to emit the seven validator-style per-case output artifacts without promoting them as final paper runs.",
            path,
            "The native final-output package smoke is missing.",
        )

    cases = payload.get("cases", [])
    case_statuses = [str(case.get("status", "missing")) for case in cases]
    validation_error_count = payload.get("validation_error_count", -1)
    if validation_error_count is None:
        validation_error_count = -1
    ready = (
        payload.get("status")
        == "native_output_package_smoke_ready_not_executable_final_runs"
        and payload.get("scope")
        == "native_output_package_smoke_only_not_executable_final_solver_not_paper_promotion"
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("ready_case_count", 0) or 0) == 9
        and int(validation_error_count) == 0
        and int(payload.get("required_files_per_case", 0) or 0) == 7
        and payload.get("final_run_validated") is False
        and all(
            status == "native_output_package_smoke_ready_not_final_run"
            for status in case_statuses
        )
        and all(case.get("required_files_present") is True for case in cases)
        and all(int(case.get("seed_schedule_remaining_macro_particles", -1)) == 0 for case in cases)
        and all(not case.get("summary_missing_keys") for case in cases)
        and all(not case.get("field_collapse_missing_keys") for case in cases)
        and all(case.get("final_run_validated") is False for case in cases)
    )
    max_electron_mps = max(
        [int(case.get("macro_electron_count", 0) or 0) for case in cases] or [0]
    )
    max_photon_mps = max(
        [int(case.get("macro_photon_count", 0) or 0) for case in cases] or [0]
    )
    return component(
        "final_solver_native_output_package_smoke",
        "solver_integration",
        "Native final-output package smoke",
        "pass" if ready else "fail",
        "The native final-solver path must be able to emit the seven validator-style per-case output artifacts without promoting them as final paper runs.",
        path,
        (
            "The native output package smoke writes time series, density profile, field profile, summary, field-collapse metrics, macro-count CSV, and low-energy density NPZ files for all nine cases while preserving non-promotion status."
            if ready
            else "The native output package smoke is incomplete or missing non-promotion safeguards."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "scope": payload.get("scope", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "ready_case_count": payload.get("ready_case_count", "missing"),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
            "required_files_per_case": payload.get(
                "required_files_per_case", "missing"
            ),
            "final_run_validated": payload.get("final_run_validated", "missing"),
            "max_macro_electron_count": max_electron_mps,
            "max_macro_photon_count": max_photon_mps,
            "case_statuses": sorted(set(case_statuses)),
        },
    )


def final_solver_native_research_process_output_package_smoke_component(
    path: Path,
) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_solver_native_research_process_output_package_smoke",
            "solver_integration",
            "Native reference-process output package smoke",
            "missing",
            "The native reference-process callback path must be able to emit the seven validator-style per-case output artifacts without promoting them as final paper runs.",
            path,
            "The native reference-process output package smoke is missing.",
        )

    cases = payload.get("cases", [])
    case_statuses = [str(case.get("status", "missing")) for case in cases]
    validation_error_count = payload.get("validation_error_count", -1)
    if validation_error_count is None:
        validation_error_count = -1
    ready = (
        payload.get("status")
        == "native_research_process_output_package_smoke_ready_not_executable_final_runs"
        and payload.get("scope")
        == "native_research_process_output_package_smoke_only_not_executable_final_solver_not_paper_promotion"
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("ready_case_count", 0) or 0) == 9
        and int(validation_error_count) == 0
        and int(payload.get("required_files_per_case", 0) or 0) == 7
        and payload.get("aggregate_projection_only") is True
        and payload.get("final_run_validated") is False
        and all(
            status
            == "native_research_process_output_package_smoke_ready_not_final_run"
            for status in case_statuses
        )
        and all(case.get("required_files_present") is True for case in cases)
        and all(case.get("process_ready") is True for case in cases)
        and all(int(case.get("seed_schedule_remaining_macro_particles", -1)) == 0 for case in cases)
        and all(not case.get("summary_missing_keys") for case in cases)
        and all(not case.get("field_collapse_missing_keys") for case in cases)
        and all(case.get("aggregate_projection_only") is True for case in cases)
        and all(case.get("final_run_validated") is False for case in cases)
    )
    max_electron_mps = max(
        [int(case.get("macro_electron_count", 0) or 0) for case in cases] or [0]
    )
    max_photon_mps = max(
        [int(case.get("macro_photon_count", 0) or 0) for case in cases] or [0]
    )
    return component(
        "final_solver_native_research_process_output_package_smoke",
        "solver_integration",
        "Native reference-process output package smoke",
        "pass" if ready else "fail",
        "The native reference-process callback path must be able to emit the seven validator-style per-case output artifacts without promoting them as final paper runs.",
        path,
        (
            "The native reference-process output package smoke writes time series, density profile, field profile, summary, field-collapse metrics, macro-count CSV, and low-energy density NPZ files for all nine cases while preserving process readiness and non-promotion status."
            if ready
            else "The native reference-process output package smoke is incomplete or missing non-promotion/process-readiness safeguards."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "scope": payload.get("scope", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "ready_case_count": payload.get("ready_case_count", "missing"),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
            "required_files_per_case": payload.get(
                "required_files_per_case", "missing"
            ),
            "aggregate_projection_only": payload.get(
                "aggregate_projection_only", "missing"
            ),
            "final_run_validated": payload.get("final_run_validated", "missing"),
            "max_macro_electron_count": max_electron_mps,
            "max_macro_photon_count": max_photon_mps,
            "case_statuses": sorted(set(case_statuses)),
        },
    )


def final_solver_native_research_process_output_certification_smoke_component(
    path: Path,
) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_solver_native_research_process_output_certification_smoke",
            "solver_integration",
            "Native reference-process output-package certification smoke",
            "missing",
            "Native reference-process output packages must carry same-setup/readiness certificates while remaining non-promoted final runs.",
            path,
            "The native reference-process output-package certification smoke is missing.",
        )

    certs = payload.get("certifications", [])
    validation_error_count = payload.get("validation_error_count", -1)
    if validation_error_count is None:
        validation_error_count = -1
    ready = (
        payload.get("status")
        == "native_research_process_output_package_certification_smoke_ready_not_final_runs"
        and payload.get("scope")
        == "native_research_process_output_package_certification_smoke_only_not_final_promotion"
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("geometry_and_source_ready_count", 0) or 0) == 9
        and int(payload.get("self_quenching_ready_count", 0) or 0) == 9
        and int(payload.get("full_electron_photon_ready_count", 0) or 0) == 9
        and int(payload.get("final_run_validated_count", -1)) == 0
        and int(validation_error_count) == 0
        and all(cert.get("geometry_and_source_setup_ok") is True for cert in certs)
        and all(cert.get("self_quenching_assessment_ready") is True for cert in certs)
        and all(cert.get("full_electron_photon_assessment_ready") is True for cert in certs)
        and all(cert.get("final_run_validated") is False for cert in certs)
        and all(not cert.get("failed_required_checks") for cert in certs)
    )
    return component(
        "final_solver_native_research_process_output_certification_smoke",
        "solver_integration",
        "Native reference-process output-package certification smoke",
        "pass" if ready else "fail",
        "Native reference-process output packages must carry same-setup/readiness certificates while remaining non-promoted final runs.",
        path,
        (
            "The native reference-process output-package certification smoke writes per-case same-setup certificates with geometry/source, self-quenching, and electron/photon readiness true while keeping final_run_validated false."
            if ready
            else "The native reference-process output-package certification smoke is incomplete or missing non-promotion safeguards."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "scope": payload.get("scope", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "geometry_and_source_ready_count": payload.get(
                "geometry_and_source_ready_count", "missing"
            ),
            "self_quenching_ready_count": payload.get(
                "self_quenching_ready_count", "missing"
            ),
            "full_electron_photon_ready_count": payload.get(
                "full_electron_photon_ready_count", "missing"
            ),
            "final_run_validated_count": payload.get(
                "final_run_validated_count", "missing"
            ),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
        },
    )


def final_solver_native_research_process_validator_rehearsal_component(
    path: Path,
) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_solver_native_research_process_validator_rehearsal",
            "solver_integration",
            "Native reference-process final-validator rehearsal",
            "missing",
            "Native reference-process output packages must be clean under the real final validator except for the intentional non-promoted manifest status.",
            path,
            "The native reference-process final-validator rehearsal is missing.",
        )

    cases = payload.get("cases", [])
    validation_error_count = sum(
        int(payload.get(key, 0) or 0)
        for key in [
            "missing_file_error_count",
            "schema_error_count",
            "certification_error_count",
            "seed_schedule_error_count",
            "seed_schedule_output_error_count",
        ]
    )
    expected_reason = payload.get("expected_failure_reason")
    ready = (
        payload.get("status")
        == "native_research_process_final_validator_rehearsal_ready_not_final_runs"
        and payload.get("scope")
        == "native_research_process_final_validator_rehearsal_only_not_final_promotion"
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("only_manifest_status_failure_count", 0) or 0) == 9
        and validation_error_count == 0
        and int(payload.get("final_run_validated_count", -1)) == 0
        and payload.get("paper_target_and_convergence_gates_mocked_ready") is True
        and all(case.get("status") == "validator_rehearsal_ready_not_final_run" for case in cases)
        and all(case.get("failure_reasons") == [expected_reason] for case in cases)
    )
    return component(
        "final_solver_native_research_process_validator_rehearsal",
        "solver_integration",
        "Native reference-process final-validator rehearsal",
        "pass" if ready else "fail",
        "Native reference-process output packages must be clean under the real final validator except for the intentional non-promoted manifest status.",
        path,
        (
            "The native reference-process final-validator rehearsal calls the real validate_run path and finds no missing files, schema errors, certification errors, or seed-schedule errors; each case fails only because it is not marked passed."
            if ready
            else "The native reference-process final-validator rehearsal found artifact, schema, certification, or seed-schedule issues beyond the intentional non-promotion status."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "scope": payload.get("scope", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "only_manifest_status_failure_count": payload.get(
                "only_manifest_status_failure_count", "missing"
            ),
            "missing_file_error_count": payload.get(
                "missing_file_error_count", "missing"
            ),
            "schema_error_count": payload.get("schema_error_count", "missing"),
            "certification_error_count": payload.get(
                "certification_error_count", "missing"
            ),
            "seed_schedule_error_count": payload.get(
                "seed_schedule_error_count", "missing"
            ),
            "seed_schedule_output_error_count": payload.get(
                "seed_schedule_output_error_count", "missing"
            ),
            "final_run_validated_count": payload.get(
                "final_run_validated_count", "missing"
            ),
            "expected_failure_reason": expected_reason,
        },
    )


def final_solver_native_output_certification_smoke_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_solver_native_output_certification_smoke",
            "solver_integration",
            "Native output-package certification smoke",
            "missing",
            "Native output packages must carry same-setup/readiness certificates while remaining non-promoted final runs.",
            path,
            "The native output-package certification smoke is missing.",
        )

    certs = payload.get("certifications", [])
    validation_error_count = payload.get("validation_error_count", -1)
    if validation_error_count is None:
        validation_error_count = -1
    ready = (
        payload.get("status") == "native_output_package_certification_smoke_ready_not_final_runs"
        and payload.get("scope")
        == "native_output_package_certification_smoke_only_not_final_promotion"
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("geometry_and_source_ready_count", 0) or 0) == 9
        and int(payload.get("self_quenching_ready_count", 0) or 0) == 9
        and int(payload.get("full_electron_photon_ready_count", 0) or 0) == 9
        and int(payload.get("final_run_validated_count", -1)) == 0
        and int(validation_error_count) == 0
        and all(cert.get("geometry_and_source_setup_ok") is True for cert in certs)
        and all(cert.get("self_quenching_assessment_ready") is True for cert in certs)
        and all(cert.get("full_electron_photon_assessment_ready") is True for cert in certs)
        and all(cert.get("final_run_validated") is False for cert in certs)
        and all(not cert.get("failed_required_checks") for cert in certs)
    )
    return component(
        "final_solver_native_output_certification_smoke",
        "solver_integration",
        "Native output-package certification smoke",
        "pass" if ready else "fail",
        "Native output packages must carry same-setup/readiness certificates while remaining non-promoted final runs.",
        path,
        (
            "The native output-package certification smoke writes per-case same-setup certificates with geometry/source, self-quenching, and electron/photon readiness true while keeping final_run_validated false."
            if ready
            else "The native output-package certification smoke is incomplete or missing non-promotion safeguards."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "scope": payload.get("scope", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "geometry_and_source_ready_count": payload.get(
                "geometry_and_source_ready_count", "missing"
            ),
            "self_quenching_ready_count": payload.get(
                "self_quenching_ready_count", "missing"
            ),
            "full_electron_photon_ready_count": payload.get(
                "full_electron_photon_ready_count", "missing"
            ),
            "final_run_validated_count": payload.get(
                "final_run_validated_count", "missing"
            ),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
        },
    )


def final_solver_native_validator_rehearsal_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_solver_native_validator_rehearsal",
            "solver_integration",
            "Native final-validator rehearsal",
            "missing",
            "Native output packages must be clean under the real final validator except for the intentional non-promoted manifest status.",
            path,
            "The native final-validator rehearsal is missing.",
        )

    cases = payload.get("cases", [])
    validation_error_count = sum(
        int(payload.get(key, 0) or 0)
        for key in [
            "missing_file_error_count",
            "schema_error_count",
            "certification_error_count",
            "seed_schedule_error_count",
            "seed_schedule_output_error_count",
        ]
    )
    expected_reason = payload.get("expected_failure_reason")
    ready = (
        payload.get("status") == "native_final_validator_rehearsal_ready_not_final_runs"
        and payload.get("scope") == "native_final_validator_rehearsal_only_not_final_promotion"
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("only_manifest_status_failure_count", 0) or 0) == 9
        and validation_error_count == 0
        and int(payload.get("final_run_validated_count", -1)) == 0
        and payload.get("paper_target_and_convergence_gates_mocked_ready") is True
        and all(case.get("status") == "validator_rehearsal_ready_not_final_run" for case in cases)
        and all(case.get("failure_reasons") == [expected_reason] for case in cases)
    )
    return component(
        "final_solver_native_validator_rehearsal",
        "solver_integration",
        "Native final-validator rehearsal",
        "pass" if ready else "fail",
        "Native output packages must be clean under the real final validator except for the intentional non-promoted manifest status.",
        path,
        (
            "The native final-validator rehearsal calls the real validate_run path and finds no missing files, schema errors, certification errors, or seed-schedule errors; each case fails only because it is not marked passed."
            if ready
            else "The native final-validator rehearsal found artifact, schema, certification, or seed-schedule issues beyond the intentional non-promotion status."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "scope": payload.get("scope", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "only_manifest_status_failure_count": payload.get(
                "only_manifest_status_failure_count", "missing"
            ),
            "missing_file_error_count": payload.get(
                "missing_file_error_count", "missing"
            ),
            "schema_error_count": payload.get("schema_error_count", "missing"),
            "certification_error_count": payload.get(
                "certification_error_count", "missing"
            ),
            "seed_schedule_error_count": payload.get(
                "seed_schedule_error_count", "missing"
            ),
            "seed_schedule_output_error_count": payload.get(
                "seed_schedule_output_error_count", "missing"
            ),
            "final_run_validated_count": payload.get(
                "final_run_validated_count", "missing"
            ),
            "expected_failure_reason": expected_reason,
        },
    )


def final_driver_full_schedule_output_certification_rehearsal_component(
    path: Path,
) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_driver_full_schedule_output_certification_rehearsal",
            "solver_integration",
            "Final-driver full-schedule output certification rehearsal",
            "missing",
            "The final-driver full-schedule output package must carry same-setup/readiness certificates while remaining non-promoted.",
            path,
            "The final-driver full-schedule output certification rehearsal is missing.",
        )

    certs = payload.get("certifications", [])
    validation_error_count = payload.get("validation_error_count", -1)
    if validation_error_count is None:
        validation_error_count = -1
    ready = (
        payload.get("status")
        == "final_driver_full_schedule_output_package_certification_rehearsal_ready_not_final_runs"
        and payload.get("scope")
        == "final_driver_full_schedule_output_package_certification_rehearsal_only_not_final_promotion"
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("geometry_and_source_ready_count", 0) or 0) == 9
        and int(payload.get("self_quenching_ready_count", 0) or 0) == 9
        and int(payload.get("full_electron_photon_ready_count", 0) or 0) == 9
        and int(payload.get("final_run_validated_count", -1)) == 0
        and int(validation_error_count) == 0
        and all(cert.get("geometry_and_source_setup_ok") is True for cert in certs)
        and all(cert.get("self_quenching_assessment_ready") is True for cert in certs)
        and all(
            cert.get("full_electron_photon_assessment_ready") is True
            for cert in certs
        )
        and all(cert.get("final_run_validated") is False for cert in certs)
        and all(not cert.get("failed_required_checks") for cert in certs)
    )
    return component(
        "final_driver_full_schedule_output_certification_rehearsal",
        "solver_integration",
        "Final-driver full-schedule output certification rehearsal",
        "pass" if ready else "fail",
        "The final-driver full-schedule output package must carry same-setup/readiness certificates while remaining non-promoted.",
        path,
        (
            "The final-driver full-schedule output certification rehearsal writes per-case certificates with geometry/source, self-quenching, and electron/photon readiness true while keeping final_run_validated false."
            if ready
            else "The final-driver full-schedule output certification rehearsal is incomplete or missing non-promotion safeguards."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "scope": payload.get("scope", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "geometry_and_source_ready_count": payload.get(
                "geometry_and_source_ready_count", "missing"
            ),
            "self_quenching_ready_count": payload.get(
                "self_quenching_ready_count", "missing"
            ),
            "full_electron_photon_ready_count": payload.get(
                "full_electron_photon_ready_count", "missing"
            ),
            "final_run_validated_count": payload.get(
                "final_run_validated_count", "missing"
            ),
            "validation_error_count": payload.get(
                "validation_error_count", "missing"
            ),
        },
    )


def final_driver_full_schedule_validator_rehearsal_component(
    path: Path,
) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_driver_full_schedule_validator_rehearsal",
            "solver_integration",
            "Final-driver full-schedule final-validator rehearsal",
            "missing",
            "The final-driver full-schedule output package must be clean under the real final validator except for the intentional non-promoted manifest status.",
            path,
            "The final-driver full-schedule final-validator rehearsal is missing.",
        )

    cases = payload.get("cases", [])
    validation_error_count = sum(
        int(payload.get(key, 0) or 0)
        for key in [
            "missing_file_error_count",
            "schema_error_count",
            "certification_error_count",
            "seed_schedule_error_count",
            "seed_schedule_output_error_count",
        ]
    )
    expected_reason = payload.get("expected_failure_reason")
    ready = (
        payload.get("status")
        == "final_driver_full_schedule_validator_rehearsal_ready_not_final_runs"
        and payload.get("scope")
        == "final_driver_full_schedule_validator_rehearsal_only_not_final_promotion"
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("only_manifest_status_failure_count", 0) or 0) == 9
        and validation_error_count == 0
        and int(payload.get("final_run_validated_count", -1)) == 0
        and payload.get("paper_target_and_convergence_gates_mocked_ready") is True
        and all(
            case.get("status")
            == "final_driver_full_schedule_validator_rehearsal_ready_not_final_run"
            for case in cases
        )
        and all(case.get("failure_reasons") == [expected_reason] for case in cases)
    )
    return component(
        "final_driver_full_schedule_validator_rehearsal",
        "solver_integration",
        "Final-driver full-schedule final-validator rehearsal",
        "pass" if ready else "fail",
        "The final-driver full-schedule output package must be clean under the real final validator except for the intentional non-promoted manifest status.",
        path,
        (
            "The final-driver full-schedule final-validator rehearsal calls the real validate_run path and finds no missing files, schema errors, certification errors, or seed-schedule errors; each case fails only because it is not marked passed."
            if ready
            else "The final-driver full-schedule final-validator rehearsal found artifact, schema, certification, or seed-schedule issues beyond the intentional non-promotion status."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "scope": payload.get("scope", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "only_manifest_status_failure_count": payload.get(
                "only_manifest_status_failure_count", "missing"
            ),
            "missing_file_error_count": payload.get(
                "missing_file_error_count", "missing"
            ),
            "schema_error_count": payload.get("schema_error_count", "missing"),
            "certification_error_count": payload.get(
                "certification_error_count", "missing"
            ),
            "seed_schedule_error_count": payload.get(
                "seed_schedule_error_count", "missing"
            ),
            "seed_schedule_output_error_count": payload.get(
                "seed_schedule_output_error_count", "missing"
            ),
            "final_run_validated_count": payload.get(
                "final_run_validated_count", "missing"
            ),
            "expected_failure_reason": expected_reason,
        },
    )


def final_promotion_readiness_audit_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_promotion_readiness_audit",
            "final_runs",
            "Final promotion readiness audit",
            "missing",
            "The final-run promotion path must expose artifact readiness and remaining blockers without allowing status-only promotion.",
            path,
            "The final promotion readiness audit is missing.",
        )

    cases = payload.get("cases", [])
    case_count = int(payload.get("case_count", 0) or 0)
    final_physics_ready_count = int(
        payload.get("final_physics_evidence_ready_count", -1)
    )
    final_physics_missing_count = int(
        payload.get("final_physics_evidence_missing_count", 0) or 0
    )
    final_physics_state_ok = (
        case_count == 9
        and final_physics_ready_count in {0, case_count}
        and final_physics_ready_count + final_physics_missing_count == case_count
    )
    status_ok = payload.get("status") in {
        "final_promotion_readiness_audit_ready_final_solver_provenance_missing",
        "final_promotion_readiness_audit_ready_final_solver_provenance_and_physics_evidence_missing",
        "final_promotion_readiness_audit_failed",
    }
    ready = (
        status_ok
        and payload.get("scope")
        == "final_promotion_readiness_audit_only_not_final_promotion"
        and case_count == 9
        and int(payload.get("artifact_contract_ready_count", 0) or 0) == 9
        and final_physics_state_ok
        and int(payload.get("final_solver_provenance_ready_count", -1)) == 0
        and int(payload.get("manifest_status_not_passed_count", 0) or 0) == 9
        and int(payload.get("only_expected_blocker_count", 0) or 0) == 9
        and payload.get("paper_target_gate_ready") is True
        and payload.get("convergence_gate_ready") is True
        and payload.get("final_solver_provenance_validation_status")
        == "final_solver_provenance_validation_ready_missing_final_solver_evidence"
        and payload.get("final_solver_provenance_validation_contract_ready") is True
        and payload.get("auto_promotion_allowed") is False
        and not payload.get("nonexpected_blocker_cases")
        and all(case.get("artifact_contract_ready") is True for case in cases)
        and all(
            case.get("final_physics_evidence_ready")
            is (final_physics_ready_count == case_count)
            for case in cases
        )
        and all(case.get("final_solver_provenance_ready") is False for case in cases)
        and all(case.get("only_expected_blockers") is True for case in cases)
        and all(case.get("can_promote_now") is False for case in cases)
    )
    return component(
        "final_promotion_readiness_audit",
        "final_runs",
        "Final promotion readiness audit",
        "pass" if ready else "fail",
        "The final-run promotion path must expose artifact readiness and remaining blockers without allowing status-only promotion.",
        path,
        (
            "The final promotion readiness audit shows all nine candidate output directories are schema/certificate-ready, while promotion remains blocked by missing final-solver provenance, missing final physics evidence, and non-passed manifest status."
            if ready
            else "The final promotion readiness audit is missing expected blocker accounting or found artifact/readiness errors."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "scope": payload.get("scope", "missing"),
            "case_count": payload.get("case_count", "missing"),
            "artifact_contract_ready_count": payload.get(
                "artifact_contract_ready_count", "missing"
            ),
            "final_physics_evidence_ready_count": payload.get(
                "final_physics_evidence_ready_count", "missing"
            ),
            "final_physics_evidence_missing_count": payload.get(
                "final_physics_evidence_missing_count", "missing"
            ),
            "final_solver_provenance_ready_count": payload.get(
                "final_solver_provenance_ready_count", "missing"
            ),
            "manifest_status_not_passed_count": payload.get(
                "manifest_status_not_passed_count", "missing"
            ),
            "only_expected_blocker_count": payload.get(
                "only_expected_blocker_count", "missing"
            ),
            "solver_prerequisites_ready": payload.get(
                "solver_prerequisites_ready", "missing"
            ),
            "paper_target_gate_ready": payload.get(
                "paper_target_gate_ready", "missing"
            ),
            "convergence_gate_ready": payload.get(
                "convergence_gate_ready", "missing"
            ),
            "final_solver_provenance_validation_status": payload.get(
                "final_solver_provenance_validation_status", "missing"
            ),
            "final_solver_provenance_validation_contract_ready": payload.get(
                "final_solver_provenance_validation_contract_ready", "missing"
            ),
            "auto_promotion_allowed": payload.get(
                "auto_promotion_allowed", "missing"
            ),
            "expected_blockers": payload.get("expected_blockers", []),
        },
    )


def integrated_solver_component(profile_path: Path, smoke_path: Path) -> dict[str, Any]:
    profile = load_json(profile_path)
    smoke = load_json(smoke_path)
    required_processes = profile.get("coupled_research_processes", {})
    policy = profile.get("weighted_macro_particle_policy", {})
    legacy = profile.get("legacy_table_policy", {})
    smoke_counts = smoke.get("active_macro_particle_counts", {})
    caps = smoke.get("macro_particle_caps", {})
    process_activity = smoke.get("process_activity", {})
    required_files = smoke.get("required_files_present", {})
    required_process_keys = [
        "electron_stopping",
        "electron_multiple_scattering",
        "bremsstrahlung_spectrum",
        "bremsstrahlung_angular_model",
        "photon_interactions",
        "low_energy_mobility_attachment_source",
        "field_relaxation",
        "macro_particle_merging",
    ]
    process_keys_ready = all(required_processes.get(key) for key in required_process_keys)
    def count_value(values: dict[str, Any], key: str, default: int) -> int:
        value = values.get(key, default)
        return default if value is None else int(value)

    policy_ready = (
        policy.get("uses_weighted_macro_particle_electrons") is True
        and policy.get("uses_single_real_electron_records") is False
        and policy.get("low_energy_electrons_are_grid_density") is True
        and policy.get("macro_particle_counts_reported_separately") is True
        and policy.get("charge_current_and_density_deposition_use_weights") is True
        and legacy.get("uses_legacy_mcc_cross_sections") is False
        and legacy.get("legacy_mcc_cross_sections_disallowed_for_final") is True
    )
    cap_ready = (
        count_value(smoke_counts, "electron_mps", 10**9)
        <= count_value(caps, "electron_mps", 0)
        and count_value(smoke_counts, "photon_mps", 10**9)
        <= count_value(caps, "photon_mps", 0)
        and count_value(smoke_counts, "positron_mps", 10**9)
        <= count_value(caps, "positron_mps", 0)
    )
    activity_ready = (
        float(process_activity.get("weighted_electrons_total", 0.0) or 0.0) > 0.0
        and float(process_activity.get("weighted_photons_total", 0.0) or 0.0) > 0.0
        and float(process_activity.get("created_photon_physical", 0.0) or 0.0) > 0.0
        and float(process_activity.get("low_energy_source_physical", 0.0) or 0.0) > 0.0
    )
    ready = (
        profile.get("status") == "pass"
        and smoke.get("status") == "pass"
        and process_keys_ready
        and policy_ready
        and cap_ready
        and activity_ready
        and bool(required_files)
        and all(required_files.values())
    )
    return component(
        "integrated_research_transport_solver",
        "solver_integration",
        "Integrated research transport solver",
        "pass" if ready else "fail",
        "Validated electron, photon, low-energy fluid, and field modules must be coupled in one final RZ/PIC-hybrid solver.",
        smoke_path if smoke else profile_path,
        (
            "Integrated reduced RZ research-path smoke couples ESTAR stopping, electron multiple scattering, Seltzer-Berger bremsstrahlung, Bethe-Heitler direction metadata, XCOM photon events, Phelps/LXCat mobility/attachment, weighted low-energy deposition, and conductivity field relaxation under macro-particle caps."
            if ready
            else "Integrated research transport profile or smoke evidence is incomplete."
        ),
        observed={
            "profile_status": profile.get("status", "missing"),
            "smoke_status": smoke.get("status", "missing"),
            "coupled_processes": required_processes,
            "active_macro_particle_counts": smoke_counts,
            "macro_particle_caps": caps,
            "legacy_mcc_used": smoke.get("legacy_mcc_cross_sections_used", "missing"),
            "single_real_electron_records_created": smoke.get(
                "single_real_electron_records_created", "missing"
            ),
        },
    )


def build_macro_policy(targets: dict[str, Any]) -> dict[str, Any]:
    policy = targets.get("macro_particle_policy", {})
    seed_cap = int(policy.get("local_pilot_max_seed_macro_particles", 10_000) or 10_000)
    return {
        "electron_records_are_macro_particles": True,
        "single_real_electron_records_disallowed": True,
        "all_counts_for_comparison_are_weighted_physical_counts": bool(
            policy.get("all_counts_for_comparison_are_weighted_physical_counts")
        ),
        "high_energy_electron_diagnostics_are_weighted": True,
        "photon_diagnostics_are_weighted": True,
        "macro_particle_counts_reported_separately": True,
        "charge_current_and_density_deposition_use_weights": True,
        "field_quenching_uses_weighted_low_energy_density": True,
        "low_energy_electrons_are_grid_density_not_tracked_real_particles": bool(
            policy.get("low_energy_electrons_are_grid_density_not_tracked_real_particles")
        ),
        "local_pilot_max_seed_macro_particles": seed_cap,
        "local_pilot_max_active_electron_macro_particles": min(seed_cap, 10_000),
        "local_pilot_max_active_photon_macro_particles": min(seed_cap, 10_000),
        "strongest_case_seed_weight_for_pilot": policy.get(
            "strongest_case_seed_weight_for_pilot"
        ),
    }


def macro_policy_ok(policy: dict[str, Any]) -> bool:
    required_true = [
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
    return (
        all(policy.get(key) is True for key in required_true)
        and int(policy.get("local_pilot_max_seed_macro_particles", 0) or 0) <= 10_000
        and int(policy.get("local_pilot_max_active_electron_macro_particles", 0) or 0)
        <= 10_000
        and int(policy.get("local_pilot_max_active_photon_macro_particles", 0) or 0)
        <= 10_000
        and float(policy.get("strongest_case_seed_weight_for_pilot", 0.0) or 0.0) > 0.0
    )


FINAL_RUN_COMPONENT_ID = "validated_nine_rate_paper_runs"


def final_validator_promotion_guard_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            "final_validator_promotion_guard",
            "final_runs",
            "Final validator status-only promotion guard",
            "missing",
            "Status-only manifest edits must not satisfy final paper-run validation.",
            path,
            "The final validator promotion guard artifact is missing.",
        )

    ready = (
        payload.get("status")
        == "final_validator_promotion_guard_ready_status_only_promotion_refused"
        and payload.get("scope")
        == "validation_guard_only_not_manifest_write_not_final_promotion"
        and payload.get("manifest_was_modified") is False
        and payload.get("writes_manifest") is False
        and payload.get("writes_final_solver_provenance") is False
        and payload.get("promotes_runs") is False
        and int(payload.get("run_count", 0) or 0) == 9
        and int(payload.get("status_only_manifest_pass_count", 0) or 0) == 9
        and int(payload.get("validated_run_count_after_status_only_mutation", -1))
        == 0
        and int(payload.get("failed_run_count_after_status_only_mutation", 0) or 0)
        == 9
        and int(payload.get("provenance_blocked_case_count", 0) or 0) == 9
        and int(payload.get("physics_evidence_blocked_case_count", -1)) in {0, 9}
        and payload.get("guard_ready") is True
    )
    return component(
        "final_validator_promotion_guard",
        "final_runs",
        "Final validator status-only promotion guard",
        "pass" if ready else "fail",
        "Status-only manifest edits must not satisfy final paper-run validation.",
        path,
        (
            "The guard proves that marking all nine manifest entries passed in memory still validates 0/9 runs without final-solver provenance and final physics evidence."
            if ready
            else "The guard is missing, wrote promotable state, or allowed status-only manifest promotion to validate runs."
        ),
        observed={
            "status": payload.get("status", "missing"),
            "run_count": payload.get("run_count", "missing"),
            "status_only_manifest_pass_count": payload.get(
                "status_only_manifest_pass_count", "missing"
            ),
            "validated_run_count_after_status_only_mutation": payload.get(
                "validated_run_count_after_status_only_mutation", "missing"
            ),
            "failed_run_count_after_status_only_mutation": payload.get(
                "failed_run_count_after_status_only_mutation", "missing"
            ),
            "provenance_blocked_case_count": payload.get(
                "provenance_blocked_case_count", "missing"
            ),
            "physics_evidence_blocked_case_count": payload.get(
                "physics_evidence_blocked_case_count", "missing"
            ),
            "final_solver_provenance_validation_status": payload.get(
                "final_solver_provenance_validation_status", "missing"
            ),
        },
    )


def final_run_validation_component(path: Path) -> dict[str, Any]:
    payload = load_json(path)
    if not payload:
        return component(
            FINAL_RUN_COMPONENT_ID,
            "final_runs",
            "Validated nine-rate paper scan",
            "missing",
            "All nine paper injection rates must pass output/schema and figure-target validation.",
            path,
            "The final-run validation report is missing.",
            observed={
                "run_count": 0,
                "validated_run_count": 0,
                "failed_run_count": 0,
            },
        )

    runs = payload.get("runs", [])
    run_count = int(payload.get("run_count", len(runs)) or 0)
    validated_run_count = int(payload.get("validated_run_count", 0) or 0)
    failed_run_count = int(payload.get("failed_run_count", 0) or 0)
    failed_cases = [
        {
            "case_id": run.get("case_id", "missing"),
            "manifest_validation_status": run.get(
                "manifest_validation_status", "missing"
            ),
            "validation_status": run.get("validation_status", "missing"),
            "failure_reasons": run.get("failure_reasons", [])[:3],
        }
        for run in runs
        if run.get("validation_status") != "passed"
    ]
    ready = (
        payload.get("status") == "pass"
        and run_count == 9
        and validated_run_count == 9
        and failed_run_count == 0
        and len(runs) == 9
        and all(run.get("validation_status") == "passed" for run in runs)
    )
    detail = (
        "All nine final paper runs passed output/schema and figure-target validation."
        if ready
        else (
            "Final paper runs are not yet validated: "
            f"{validated_run_count}/9 passed, {failed_run_count} failed."
        )
    )
    return component(
        FINAL_RUN_COMPONENT_ID,
        "final_runs",
        "Validated nine-rate paper scan",
        "pass" if ready else "fail",
        "All nine paper injection rates must pass output/schema and figure-target validation.",
        path,
        detail,
        observed={
            "status": payload.get("status", "missing"),
            "run_count": run_count,
            "validated_run_count": validated_run_count,
            "failed_run_count": failed_run_count,
            "failed_cases": failed_cases[:9],
        },
    )


def readiness_summary(
    components: list[dict[str, Any]],
    *,
    exclude_component_ids: set[str] | None = None,
) -> dict[str, int]:
    exclude_component_ids = exclude_component_ids or set()
    counts: dict[str, int] = {
        "required_components": 0,
        "pass": 0,
        "fail": 0,
        "missing": 0,
        "open": 0,
        "warn": 0,
    }
    for item in components:
        if item.get("component_id") in exclude_component_ids:
            continue
        if not item.get("required_for_ready", True):
            continue
        counts["required_components"] += 1
        status = str(item.get("status", "missing"))
        counts[status] = counts.get(status, 0) + 1
    return counts


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin 2024 Research Solver Requirements",
        "",
        "Generated by `scripts/generate_gourbin_research_solver_requirements.py`.",
        "",
        "This is a readiness gate, not a certification of completed paper runs.",
        "Final runs must use weighted electron macro-particles; one real electron",
        "per particle record is explicitly disallowed.",
        "",
        "## Status",
        "",
        f"- Research solver ready: `{payload['research_solver_ready']}`.",
        f"- Solver prerequisites ready: `{payload['solver_prerequisites_ready']}`.",
        f"- Status: `{payload['status']}`.",
        f"- Required components: `{payload['readiness_summary']['required_components']}`.",
        f"- Passing required components: `{payload['readiness_summary'].get('pass', 0)}`.",
        f"- Failing required components: `{payload['readiness_summary'].get('fail', 0)}`.",
        f"- Missing required components: `{payload['readiness_summary'].get('missing', 0)}`.",
        f"- Solver prerequisite components: `{payload['solver_prerequisite_summary']['required_components']}`.",
        f"- Passing solver prerequisites: `{payload['solver_prerequisite_summary'].get('pass', 0)}`.",
        f"- Failing solver prerequisites: `{payload['solver_prerequisite_summary'].get('fail', 0)}`.",
        "",
        "## Macro-Particle Policy",
        "",
    ]
    for key, value in payload["macro_particle_policy"].items():
        lines.append(f"- `{key}`: `{value}`.")
    lines.extend(["", "## Blocking Gaps", ""])
    gaps = payload.get("blocking_gaps", [])
    if gaps:
        for item in gaps:
            lines.append(f"- `{item['component_id']}`: {item['detail']}")
    else:
        lines.append("- None recorded.")
    lines.extend(
        [
            "",
            "## Components",
            "",
            "| Component | Status | Category | Requirement | Evidence |",
            "| --- | --- | --- | --- | --- |",
        ]
    )
    for item in payload["components"]:
        lines.append(
            f"| `{item['component_id']}` | `{item['status']}` | "
            f"`{item['category']}` | {item['requirement']} | `{item['evidence']}` |"
        )
    path.write_text("\n".join(lines), encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--process-validation", type=Path, default=DEFAULT_PROCESS_VALIDATION)
    parser.add_argument("--physics-provenance", type=Path, default=DEFAULT_PHYSICS_PROVENANCE)
    parser.add_argument("--targets", type=Path, default=DEFAULT_TARGETS)
    parser.add_argument("--unit-checks", type=Path, default=DEFAULT_UNIT_CHECKS)
    parser.add_argument("--convergence", type=Path, default=DEFAULT_CONVERGENCE)
    parser.add_argument("--solver-profile", type=Path, default=DEFAULT_SOLVER_PROFILE)
    parser.add_argument("--solver-smoke", type=Path, default=DEFAULT_SOLVER_SMOKE)
    parser.add_argument(
        "--final-solver-contract",
        type=Path,
        default=DEFAULT_FINAL_SOLVER_CONTRACT,
    )
    parser.add_argument(
        "--final-solver-provenance-contract",
        type=Path,
        default=DEFAULT_FINAL_SOLVER_PROVENANCE_CONTRACT,
    )
    parser.add_argument(
        "--final-solver-provenance-validation",
        type=Path,
        default=DEFAULT_FINAL_SOLVER_PROVENANCE_VALIDATION,
    )
    parser.add_argument(
        "--final-solver-provenance-write-guard",
        type=Path,
        default=DEFAULT_FINAL_SOLVER_PROVENANCE_WRITE_GUARD,
    )
    parser.add_argument(
        "--final-binding-evidence-rejection-guard",
        type=Path,
        default=DEFAULT_FINAL_BINDING_EVIDENCE_REJECTION_GUARD,
    )
    parser.add_argument(
        "--final-binding-evidence-write-guard",
        type=Path,
        default=DEFAULT_FINAL_BINDING_EVIDENCE_WRITE_GUARD,
    )
    parser.add_argument(
        "--final-solver-provenance-rehearsal",
        type=Path,
        default=DEFAULT_FINAL_SOLVER_PROVENANCE_REHEARSAL,
    )
    parser.add_argument(
        "--final-run-execution-plan",
        type=Path,
        default=DEFAULT_FINAL_RUN_EXECUTION_PLAN,
    )
    parser.add_argument(
        "--final-solver-convergence-plan",
        type=Path,
        default=DEFAULT_FINAL_SOLVER_CONVERGENCE_PLAN,
    )
    parser.add_argument(
        "--final-resource-budget-readiness",
        type=Path,
        default=DEFAULT_FINAL_RESOURCE_BUDGET_READINESS,
    )
    parser.add_argument(
        "--final-resource-approval-request",
        type=Path,
        default=DEFAULT_FINAL_RESOURCE_APPROVAL_REQUEST,
    )
    parser.add_argument(
        "--final-resource-approval-token-template",
        type=Path,
        default=DEFAULT_FINAL_RESOURCE_APPROVAL_TOKEN_TEMPLATE,
    )
    parser.add_argument(
        "--final-resource-admission-guard",
        type=Path,
        default=DEFAULT_FINAL_RESOURCE_ADMISSION_GUARD,
    )
    parser.add_argument(
        "--final-resource-admission-rehearsal",
        type=Path,
        default=DEFAULT_FINAL_RESOURCE_ADMISSION_REHEARSAL,
    )
    parser.add_argument(
        "--final-dispatch-confirmation-guard",
        type=Path,
        default=DEFAULT_FINAL_DISPATCH_CONFIRMATION_GUARD,
    )
    parser.add_argument(
        "--final-paper-post-clearance-dispatch-rehearsal",
        type=Path,
        default=DEFAULT_FINAL_PAPER_POST_CLEARANCE_DISPATCH_REHEARSAL,
    )
    parser.add_argument(
        "--final-prelaunch-audit",
        type=Path,
        default=DEFAULT_FINAL_PRELAUNCH_AUDIT,
    )
    parser.add_argument(
        "--final-prelaunch-clearance-rehearsal",
        type=Path,
        default=DEFAULT_FINAL_PRELAUNCH_CLEARANCE_REHEARSAL,
    )
    parser.add_argument(
        "--final-scan-launch-controller",
        type=Path,
        default=DEFAULT_FINAL_SCAN_LAUNCH_CONTROLLER,
    )
    parser.add_argument(
        "--final-launch-handoff",
        type=Path,
        default=DEFAULT_FINAL_LAUNCH_HANDOFF,
    )
    parser.add_argument(
        "--final-dispatch-preflight",
        type=Path,
        default=DEFAULT_FINAL_DISPATCH_PREFLIGHT,
    )
    parser.add_argument(
        "--final-postrun-validation-controller",
        type=Path,
        default=DEFAULT_FINAL_POSTRUN_VALIDATION_CONTROLLER,
    )
    parser.add_argument(
        "--final-validator-promotion-guard",
        type=Path,
        default=DEFAULT_FINAL_VALIDATOR_PROMOTION_GUARD,
    )
    parser.add_argument(
        "--final-runtime-hook-readiness",
        type=Path,
        default=DEFAULT_FINAL_RUNTIME_HOOK_READINESS,
    )
    parser.add_argument(
        "--final-binding-readiness",
        type=Path,
        default=DEFAULT_FINAL_BINDING_READINESS,
    )
    parser.add_argument(
        "--final-binding-work-order",
        type=Path,
        default=DEFAULT_FINAL_BINDING_WORK_ORDER,
    )
    parser.add_argument(
        "--final-binding-implementation-trace",
        type=Path,
        default=DEFAULT_FINAL_BINDING_IMPLEMENTATION_TRACE,
    )
    parser.add_argument(
        "--final-bound-surface-acceptance-tests",
        type=Path,
        default=DEFAULT_FINAL_BOUND_SURFACE_ACCEPTANCE_TESTS,
    )
    parser.add_argument(
        "--final-solver-execution-scaffold",
        type=Path,
        default=DEFAULT_FINAL_SOLVER_EXECUTION_SCAFFOLD,
    )
    parser.add_argument(
        "--final-solver-callback-smoke",
        type=Path,
        default=DEFAULT_FINAL_SOLVER_CALLBACK_SMOKE,
    )
    parser.add_argument(
        "--final-solver-native-bridge-smoke",
        type=Path,
        default=DEFAULT_FINAL_SOLVER_NATIVE_BRIDGE_SMOKE,
    )
    parser.add_argument(
        "--final-solver-native-paper-geometry-preflight",
        type=Path,
        default=DEFAULT_FINAL_SOLVER_NATIVE_PAPER_GEOMETRY_PREFLIGHT,
    )
    parser.add_argument(
        "--final-solver-native-paper-geometry-grid-coupling-smoke",
        type=Path,
        default=DEFAULT_FINAL_SOLVER_NATIVE_PAPER_GEOMETRY_GRID_COUPLING_SMOKE,
    )
    parser.add_argument(
        "--final-solver-native-paper-geometry-grid-output-package-smoke",
        type=Path,
        default=DEFAULT_FINAL_SOLVER_NATIVE_PAPER_GEOMETRY_GRID_OUTPUT_PACKAGE_SMOKE,
    )
    parser.add_argument(
        "--final-solver-native-paper-geometry-grid-output-certification-smoke",
        type=Path,
        default=DEFAULT_FINAL_SOLVER_NATIVE_PAPER_GEOMETRY_GRID_OUTPUT_CERTIFICATION_SMOKE,
    )
    parser.add_argument(
        "--final-solver-native-paper-geometry-grid-validator-rehearsal",
        type=Path,
        default=DEFAULT_FINAL_SOLVER_NATIVE_PAPER_GEOMETRY_GRID_VALIDATOR_REHEARSAL,
    )
    parser.add_argument(
        "--final-solver-native-grid-coupling-smoke",
        type=Path,
        default=DEFAULT_FINAL_SOLVER_NATIVE_GRID_COUPLING_SMOKE,
    )
    parser.add_argument(
        "--final-solver-native-macro-state-smoke",
        type=Path,
        default=DEFAULT_FINAL_SOLVER_NATIVE_MACRO_STATE_SMOKE,
    )
    parser.add_argument(
        "--final-solver-native-research-process-smoke",
        type=Path,
        default=DEFAULT_FINAL_SOLVER_NATIVE_RESEARCH_PROCESS_SMOKE,
    )
    parser.add_argument(
        "--final-solver-native-research-process-output-package-smoke",
        type=Path,
        default=DEFAULT_FINAL_SOLVER_NATIVE_RESEARCH_PROCESS_OUTPUT_PACKAGE_SMOKE,
    )
    parser.add_argument(
        "--final-solver-native-research-process-output-certification-smoke",
        type=Path,
        default=DEFAULT_FINAL_SOLVER_NATIVE_RESEARCH_PROCESS_OUTPUT_CERTIFICATION_SMOKE,
    )
    parser.add_argument(
        "--final-solver-native-research-process-validator-rehearsal",
        type=Path,
        default=DEFAULT_FINAL_SOLVER_NATIVE_RESEARCH_PROCESS_VALIDATOR_REHEARSAL,
    )
    parser.add_argument(
        "--final-solver-native-output-package-smoke",
        type=Path,
        default=DEFAULT_FINAL_SOLVER_NATIVE_OUTPUT_PACKAGE_SMOKE,
    )
    parser.add_argument(
        "--final-solver-native-output-certification-smoke",
        type=Path,
        default=DEFAULT_FINAL_SOLVER_NATIVE_OUTPUT_CERTIFICATION_SMOKE,
    )
    parser.add_argument(
        "--final-solver-native-validator-rehearsal",
        type=Path,
        default=DEFAULT_FINAL_SOLVER_NATIVE_VALIDATOR_REHEARSAL,
    )
    parser.add_argument(
        "--final-driver-full-schedule-output-certification-rehearsal",
        type=Path,
        default=DEFAULT_FINAL_DRIVER_FULL_SCHEDULE_OUTPUT_CERTIFICATION_REHEARSAL,
    )
    parser.add_argument(
        "--final-driver-full-schedule-validator-rehearsal",
        type=Path,
        default=DEFAULT_FINAL_DRIVER_FULL_SCHEDULE_VALIDATOR_REHEARSAL,
    )
    parser.add_argument(
        "--final-promotion-readiness-audit",
        type=Path,
        default=DEFAULT_FINAL_PROMOTION_READINESS_AUDIT,
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    process_rows = load_process_rows(args.process_validation)
    checks = load_unit_checks(args.unit_checks)
    provenance = load_json(args.physics_provenance)
    targets = load_json(args.targets)

    components: list[dict[str, Any]] = []
    for spec in PROCESS_COMPONENTS:
        components.append(process_component(process_rows, *spec, args.process_validation))
    for spec in UNIT_CHECK_COMPONENTS:
        components.append(unit_component(checks, *spec, args.unit_checks))

    local_tables = provenance.get("local_current_tables", {})
    legacy_disallowed = component(
        "legacy_mcc_tables_disallowed_for_final",
        "provenance",
        "Legacy MCC tables disallowed for final paper runs",
        "pass" if local_tables.get("research_grade_ready") is False else "fail",
        "Final paper runs must not use workflow-demonstrator MCC tables.",
        args.physics_provenance,
        str(local_tables.get("reason", "Legacy-table provenance is missing.")),
        observed={
            "status": local_tables.get("status"),
            "research_grade_ready": local_tables.get("research_grade_ready"),
        },
    )
    components.append(legacy_disallowed)
    components.append(convergence_component(args.convergence))

    components.extend(
        [
            final_solver_contract_component(args.final_solver_contract),
            final_solver_provenance_contract_component(
                args.final_solver_provenance_contract
            ),
            final_solver_provenance_validation_component(
                args.final_solver_provenance_validation
            ),
            final_solver_provenance_write_guard_component(
                args.final_solver_provenance_write_guard
            ),
            final_binding_evidence_rejection_guard_component(
                args.final_binding_evidence_rejection_guard
            ),
            final_binding_evidence_write_guard_component(
                args.final_binding_evidence_write_guard
            ),
            final_solver_provenance_rehearsal_component(
                args.final_solver_provenance_rehearsal
            ),
            final_binding_readiness_component(args.final_binding_readiness),
            final_binding_work_order_component(args.final_binding_work_order),
            final_binding_implementation_trace_component(
                args.final_binding_implementation_trace
            ),
            final_bound_surface_acceptance_tests_component(
                args.final_bound_surface_acceptance_tests
            ),
            final_runtime_hook_readiness_component(
                args.final_runtime_hook_readiness
            ),
            final_resource_budget_readiness_component(
                args.final_resource_budget_readiness
            ),
            final_resource_approval_request_component(
                args.final_resource_approval_request
            ),
            final_resource_approval_token_template_component(
                args.final_resource_approval_token_template
            ),
            final_resource_admission_guard_component(
                args.final_resource_admission_guard
            ),
            final_resource_admission_rehearsal_component(
                args.final_resource_admission_rehearsal
            ),
            final_dispatch_confirmation_guard_component(
                args.final_dispatch_confirmation_guard
            ),
            final_paper_post_clearance_dispatch_rehearsal_component(
                args.final_paper_post_clearance_dispatch_rehearsal
            ),
            final_prelaunch_audit_component(args.final_prelaunch_audit),
            final_prelaunch_clearance_rehearsal_component(
                args.final_prelaunch_clearance_rehearsal
            ),
            final_scan_launch_controller_component(
                args.final_scan_launch_controller
            ),
            final_launch_handoff_component(args.final_launch_handoff),
            final_dispatch_preflight_component(args.final_dispatch_preflight),
            final_postrun_validation_controller_component(
                args.final_postrun_validation_controller
            ),
            final_run_execution_plan_component(args.final_run_execution_plan),
            final_solver_convergence_plan_component(
                args.final_solver_convergence_plan
            ),
            final_solver_execution_scaffold_component(
                args.final_solver_execution_scaffold
            ),
            final_solver_callback_smoke_component(args.final_solver_callback_smoke),
            final_solver_native_bridge_smoke_component(
                args.final_solver_native_bridge_smoke
            ),
            final_solver_native_paper_geometry_preflight_component(
                args.final_solver_native_paper_geometry_preflight
            ),
            final_solver_native_paper_geometry_grid_coupling_component(
                args.final_solver_native_paper_geometry_grid_coupling_smoke
            ),
            final_solver_native_paper_geometry_grid_output_package_smoke_component(
                args.final_solver_native_paper_geometry_grid_output_package_smoke
            ),
            final_solver_native_paper_geometry_grid_output_certification_smoke_component(
                args.final_solver_native_paper_geometry_grid_output_certification_smoke
            ),
            final_solver_native_paper_geometry_grid_validator_rehearsal_component(
                args.final_solver_native_paper_geometry_grid_validator_rehearsal
            ),
            final_solver_native_grid_coupling_smoke_component(
                args.final_solver_native_grid_coupling_smoke
            ),
            final_solver_native_macro_state_smoke_component(
                args.final_solver_native_macro_state_smoke
            ),
            final_solver_native_research_process_smoke_component(
                args.final_solver_native_research_process_smoke
            ),
            final_solver_native_research_process_output_package_smoke_component(
                args.final_solver_native_research_process_output_package_smoke
            ),
            final_solver_native_research_process_output_certification_smoke_component(
                args.final_solver_native_research_process_output_certification_smoke
            ),
            final_solver_native_research_process_validator_rehearsal_component(
                args.final_solver_native_research_process_validator_rehearsal
            ),
            final_solver_native_output_package_smoke_component(
                args.final_solver_native_output_package_smoke
            ),
            final_solver_native_output_certification_smoke_component(
                args.final_solver_native_output_certification_smoke
            ),
            final_solver_native_validator_rehearsal_component(
                args.final_solver_native_validator_rehearsal
            ),
            final_driver_full_schedule_output_certification_rehearsal_component(
                args.final_driver_full_schedule_output_certification_rehearsal
            ),
            final_driver_full_schedule_validator_rehearsal_component(
                args.final_driver_full_schedule_validator_rehearsal
            ),
            final_promotion_readiness_audit_component(
                args.final_promotion_readiness_audit
            ),
            final_validator_promotion_guard_component(
                args.final_validator_promotion_guard
            ),
            integrated_solver_component(args.solver_profile, args.solver_smoke),
            final_run_validation_component(
                DEFAULT_OUTPUT_DIR / "run_validation_report.json"
            ),
        ]
    )

    macro_policy = build_macro_policy(targets)
    macro_policy_component = component(
        "macro_particle_policy_complete",
        "macro_particle_policy",
        "Macro-particle electron policy",
        "pass" if macro_policy_ok(macro_policy) else "fail",
        "Electron particle records are weighted macro-particles; single real-electron records are disallowed.",
        args.targets,
        "The final solver must carry physical counts in macro-particle weights and store sub-keV electrons as grid density.",
        observed=macro_policy,
    )
    components.insert(0, macro_policy_component)

    summary = readiness_summary(components)
    solver_prerequisite_summary = readiness_summary(
        components,
        exclude_component_ids={FINAL_RUN_COMPONENT_ID},
    )
    required_not_pass = [
        item
        for item in components
        if item.get("required_for_ready", True)
        and str(item.get("status")) not in READY_PASS_STATUSES
    ]
    solver_prerequisite_gaps = [
        item
        for item in components
        if item.get("component_id") != FINAL_RUN_COMPONENT_ID
        and item.get("required_for_ready", True)
        and str(item.get("status")) not in READY_PASS_STATUSES
    ]
    research_solver_ready = not required_not_pass
    solver_prerequisites_ready = not solver_prerequisite_gaps
    status = (
        "ready"
        if research_solver_ready
        else "solver_prerequisites_ready_final_runs_not_validated"
        if solver_prerequisites_ready
        else "requirements_defined_not_ready"
    )
    payload = {
        "description": "Research-solver requirements gate for Gourbin 2024 final paper runs.",
        "generated_by": "scripts/generate_gourbin_research_solver_requirements.py",
        "status": status,
        "research_solver_ready": research_solver_ready,
        "solver_prerequisites_ready": solver_prerequisites_ready,
        "macro_particle_policy": macro_policy,
        "macro_particle_policy_ok": macro_policy_ok(macro_policy),
        "legacy_table_policy": {
            "legacy_cross_sections_disallowed_for_final": True,
            "legacy_cross_sections_path": "cross_sections/",
            "local_current_tables_status": local_tables.get("status", "missing"),
            "local_current_tables_research_grade_ready": local_tables.get(
                "research_grade_ready", False
            ),
        },
        "readiness_summary": summary,
        "solver_prerequisite_summary": solver_prerequisite_summary,
        "blocking_gaps": required_not_pass,
        "solver_prerequisite_gaps": solver_prerequisite_gaps,
        "components": components,
    }

    args.output_dir.mkdir(parents=True, exist_ok=True)
    json_path = args.output_dir / "research_solver_requirements.json"
    md_path = args.output_dir / "research_solver_requirements.md"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_markdown(md_path, payload)
    print(
        "Wrote research solver requirements; "
        f"ready={research_solver_ready} "
        f"required_pass={summary.get('pass', 0)} "
        f"required_fail={summary.get('fail', 0)} "
        f"required_missing={summary.get('missing', 0)}"
    )


if __name__ == "__main__":
    main()
