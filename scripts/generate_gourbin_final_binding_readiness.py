"""Generate partial final-solver binding readiness for Gourbin paper runs.

This script is deliberately RAM-light. It does not launch WarpX or load grid
NPZ arrays. It audits existing native smoke summaries to decide which
final-solver surfaces have concrete binding evidence and which must remain
explicit launch blockers.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_GRID_COUPLING = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_native_paper_geometry_grid_coupling_smoke"
    / "native_paper_geometry_grid_coupling_summary.json"
)
DEFAULT_PARTICLE_CONTAINER = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_native_particle_container_smoke"
    / "native_particle_container_smoke_summary.json"
)
DEFAULT_DEPOSITION_READBACK = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_native_deposition_readback_smoke"
    / "native_deposition_readback_smoke_summary.json"
)
DEFAULT_OPENPMD_DIAGNOSTIC = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_native_openpmd_diagnostic_smoke"
    / "native_openpmd_diagnostic_smoke_summary.json"
)
DEFAULT_COMBINED_BINDING_SMOKE = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_native_combined_particle_grid_binding_smoke"
    / "native_combined_particle_grid_binding_smoke_summary.json"
)
DEFAULT_INTEGRATED_PROCESS_BINDING_SMOKE = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_native_integrated_process_binding_smoke"
    / "native_integrated_process_binding_smoke_summary.json"
)
DEFAULT_GRID_OUTPUT_PACKAGE = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_native_paper_geometry_grid_output_package_smoke"
    / "native_paper_geometry_grid_output_package_smoke_summary.json"
)
DEFAULT_FINAL_BINDING_EVIDENCE_CONTRACT = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_binding_evidence_contract"
    / "final_binding_evidence_contract.json"
)
DEFAULT_FINAL_BINDING_EVIDENCE = (
    ROOT / "runs_gourbin_2024" / "final_binding_evidence.json"
)
DEFAULT_FINAL_BINDING_EVIDENCE_VALIDATION = (
    ROOT / "runs_gourbin_2024" / "final_binding_evidence_validation.json"
)
DEFAULT_OUTPUT_DIR = ROOT / "runs_gourbin_2024"

READY_STATUS = "final_binding_readiness_all_native_surfaces_bound_ready_not_final_runs"
SMOKE_READY_STATUS = "final_binding_readiness_native_smokes_ready_final_particle_grid_unbound"
FAILED_STATUS = "final_binding_readiness_failed"
SCOPE = "binding_readiness_only_not_final_solver_runs_not_paper_promotion"

FINAL_SOLVER_SURFACES = [
    "warpx_particle_array_injection",
    "warpx_particle_push_state_readback",
    "warpx_charge_current_deposition_arrays",
    "warpx_paper_grid_field_read_write",
    "openpmd_final_diagnostic_writer",
]
GRID_FIELD_SURFACE = "warpx_paper_grid_field_read_write"
PARTICLE_INJECTION_SURFACE = "warpx_particle_array_injection"
PARTICLE_PUSH_READBACK_SURFACE = "warpx_particle_push_state_readback"
DEPOSITION_ARRAY_SURFACE = "warpx_charge_current_deposition_arrays"
OPENPMD_DIAGNOSTIC_SURFACE = "openpmd_final_diagnostic_writer"
AUXILIARY_OUTPUT_SURFACE = "validator_style_grid_output_package_writer"
FINAL_BINDING_EVIDENCE_READY_STATUS = "final_binding_evidence_ready"
FINAL_BINDING_EVIDENCE_SCOPE = "final_binding_evidence_from_real_final_solver_runs"
FINAL_BINDING_EVIDENCE_CONTRACT_STATUS = (
    "final_binding_evidence_contract_ready_not_final_runs"
)
FINAL_BINDING_EVIDENCE_VALIDATION_PASS_STATUS = (
    "final_binding_evidence_validation_passed"
)
FINAL_BINDING_EVIDENCE_VALIDATION_MISSING_STATUS = (
    "final_binding_evidence_validation_ready_missing_final_binding_evidence"
)
FINAL_BOUND_SURFACE_ACCEPTANCE_DEFINITIONS_STATUS = (
    "final_bound_surface_acceptance_tests_ready_not_executed"
)
FINAL_BOUND_SURFACE_ACCEPTANCE_PASSED_STATUS = (
    "final_bound_surface_acceptance_tests_passed"
)

REQUIRED_GRID_FIELDS = {
    "r_centers_m",
    "z_centers_m",
    "cell_volume_m3",
    "source_mask",
    "acceleration_mask",
    "zero_field_mask",
    "initial_ez_v_per_m",
    "ez_v_per_m",
    "low_energy_electron_density_m3",
    "positive_ion_density_m3",
    "negative_ion_density_m3",
    "conductivity_s_per_m",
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


def workspace_exists(path: str) -> bool:
    if not path:
        return False
    item = Path(path)
    if not item.is_absolute():
        item = ROOT / item
    return item.exists()


def int_value(value: Any, default: int = -1) -> int:
    try:
        return int(value)
    except (TypeError, ValueError):
        return default


def float_value(value: Any, default: float = 0.0) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def validate_grid_coupling(payload: dict[str, Any]) -> tuple[bool, list[str]]:
    errors: list[str] = []
    if not payload:
        return False, ["grid_coupling_summary_missing"]

    geometry = payload.get("paper_geometry", {})
    cell_counts = payload.get("preflight_domain_cell_counts", {})
    template_check = payload.get("template_geometry_check", {})
    relaxation_check = payload.get("masked_uniform_maxwell_relaxation_check", {})
    grid_fields = set(payload.get("grid_field_schema", []))
    cases = payload.get("cases", [])
    registration = payload.get("registration", {})

    checks = [
        (
            payload.get("status")
            == "native_paper_geometry_grid_coupling_smoke_ready_not_final_runs",
            "grid_coupling_status_not_ready",
        ),
        (
            payload.get("scope")
            == "native_paper_geometry_grid_coupling_smoke_only_not_executable_final_solver_not_paper_promotion",
            "grid_coupling_scope_mismatch",
        ),
        (int_value(payload.get("case_count")) == 9, "grid_coupling_case_count_not_9"),
        (
            int_value(payload.get("ready_case_count")) == 9,
            "grid_coupling_ready_case_count_not_9",
        ),
        (
            int_value(payload.get("validation_error_count")) == 0,
            "grid_coupling_validation_errors_present",
        ),
        (
            template_check.get("paper_geometry_matches_templates") is True,
            "grid_coupling_template_geometry_mismatch",
        ),
        (geometry.get("geometry") == "RZ", "grid_coupling_geometry_not_rz"),
        (
            float_value(geometry.get("domain_radius_m")) == 1200.0,
            "grid_coupling_radius_not_1200m",
        ),
        (
            float_value(geometry.get("domain_height_m")) == 3000.0,
            "grid_coupling_height_not_3000m",
        ),
        (
            float_value(geometry.get("acceleration_z_max_m")) == 400.0,
            "grid_coupling_acceleration_length_not_400m",
        ),
        (
            float_value(geometry.get("electric_field_v_per_m")) == 400000.0,
            "grid_coupling_efield_not_400kv_per_m",
        ),
        (float_value(geometry.get("eta")) == 0.25, "grid_coupling_eta_not_0p25"),
        (
            0 < int_value(cell_counts.get("total_rz_cells")) <= 2_000,
            "grid_coupling_not_ram_light",
        ),
        (
            int_value(cell_counts.get("acceleration_region_rz_cells")) > 0,
            "grid_coupling_no_acceleration_cells",
        ),
        (
            int_value(cell_counts.get("zero_initial_field_rz_cells")) > 0,
            "grid_coupling_no_zero_field_cells",
        ),
        (
            int_value(payload.get("estimated_field_and_scratch_bytes")) <= 1_000_000,
            "grid_coupling_memory_budget_too_large",
        ),
        (
            payload.get("native_warpx_initialized") is True,
            "grid_coupling_native_warpx_not_initialized",
        ),
        (
            payload.get("native_callback_registration_ok") is True,
            "grid_coupling_native_callbacks_not_registered",
        ),
        (
            all(item.get("installed") is True for item in registration.values())
            and len(registration) == 7,
            "grid_coupling_registration_incomplete",
        ),
        (
            REQUIRED_GRID_FIELDS.issubset(grid_fields),
            "grid_coupling_required_grid_fields_missing",
        ),
        (
            int_value(payload.get("total_schedule_rows_streamed")) == 90_000,
            "grid_coupling_schedule_rows_not_90000",
        ),
        (
            int_value(payload.get("max_rows_buffered_at_once")) <= 1,
            "grid_coupling_not_streaming_one_row_at_a_time",
        ),
        (
            payload.get("single_real_electron_records_used") is False,
            "grid_coupling_uses_single_real_electron_records",
        ),
        (
            payload.get("particle_arrays_allocated") is False,
            "grid_coupling_allocates_particle_arrays",
        ),
        (
            payload.get("grid_field_arrays_allocated") is True,
            "grid_coupling_grid_arrays_not_allocated",
        ),
        (
            payload.get("final_run_validated") is False,
            "grid_coupling_claims_final_validation",
        ),
        (
            relaxation_check.get("passed") is True
            and float_value(relaxation_check.get("zero_region_max_abs_field_v_per_m"), 1.0)
            == 0.0,
            "grid_coupling_relaxation_or_zero_field_check_failed",
        ),
    ]
    errors.extend(reason for passed, reason in checks if not passed)

    if len(cases) != 9:
        errors.append("grid_coupling_case_records_not_9")
    for case in cases:
        case_id = str(case.get("case_id", "missing"))
        final_grid = case.get("final_grid_summary", {})
        case_checks = [
            (
                case.get("status")
                == "native_paper_geometry_grid_coupling_smoke_ready_not_final_run",
                "case_status_not_ready",
            ),
            (case.get("hook_order_ok") is True, "hook_order_not_ok"),
            (case.get("seed_schedule_cap_ok") is True, "seed_schedule_cap_not_ok"),
            (
                case.get("source_deposition_weight_conserved") is True,
                "source_deposition_weight_not_conserved",
            ),
            (
                case.get("density_fields_nonnegative") is True,
                "density_fields_not_nonnegative",
            ),
            (case.get("field_update_monotonic") is True, "field_update_not_monotonic"),
            (case.get("zero_field_preserved") is True, "zero_field_not_preserved"),
            (
                case.get("particle_arrays_allocated") is False,
                "case_allocates_particle_arrays",
            ),
            (
                case.get("grid_field_arrays_allocated") is True,
                "case_grid_arrays_not_allocated",
            ),
            (
                case.get("single_real_electron_records_used") is False,
                "case_uses_single_real_electron_records",
            ),
            (case.get("final_run_validated") is False, "case_claims_final_validation"),
            (
                int_value(case.get("schedule_rows_streamed")) == 10_000
                and int_value(case.get("expected_schedule_rows")) == 10_000,
                "case_schedule_rows_not_10000",
            ),
            (
                float_value(final_grid.get("max_low_energy_electron_density_m3")) > 0.0,
                "case_final_grid_density_not_positive",
            ),
            (
                float_value(final_grid.get("max_zero_region_abs_field_v_per_m"), 1.0)
                == 0.0,
                "case_final_grid_zero_region_field_nonzero",
            ),
            (
                workspace_exists(str(case.get("grid_fields_npz_path", ""))),
                "case_grid_fields_npz_missing",
            ),
            (
                workspace_exists(
                    str(case.get("native_paper_geometry_grid_coupling_smoke_path", ""))
                ),
                "case_grid_coupling_detail_json_missing",
            ),
        ]
        errors.extend(
            f"{case_id}:{reason}" for passed, reason in case_checks if not passed
        )
    return not errors, errors


def validate_particle_container(payload: dict[str, Any]) -> tuple[bool, list[str]]:
    errors: list[str] = []
    if not payload:
        return False, ["particle_container_summary_missing"]

    cases = payload.get("cases", [])
    domain = payload.get("native_domain", {})
    checks = [
        (
            payload.get("status")
            == "native_particle_container_smoke_ready_not_executable_final_runs",
            "particle_container_status_not_ready",
        ),
        (
            payload.get("scope")
            == "native_particle_container_smoke_only_not_executable_final_solver_not_paper_promotion",
            "particle_container_scope_mismatch",
        ),
        (
            int_value(payload.get("case_count")) == 9,
            "particle_container_case_count_not_9",
        ),
        (
            int_value(payload.get("ready_case_count")) == 9,
            "particle_container_ready_case_count_not_9",
        ),
        (
            int_value(payload.get("rows_per_case")) == 10,
            "particle_container_rows_per_case_not_10",
        ),
        (
            int_value(payload.get("total_sampled_schedule_rows")) == 90,
            "particle_container_sampled_rows_not_90",
        ),
        (domain.get("geometry") == "RZ", "particle_container_geometry_not_rz"),
        (
            int_value((domain.get("n_cell") or [0, 0])[0], 0)
            * int_value((domain.get("n_cell") or [0, 0])[1], 0)
            == 16,
            "particle_container_not_tiny_grid",
        ),
        (
            domain.get("grid_scope")
            == "coarse_particle_container_binding_grid_not_final_resolution",
            "particle_container_grid_scope_mismatch",
        ),
        (
            payload.get("native_warpx_initialized") is True,
            "particle_container_native_warpx_not_initialized",
        ),
        (
            payload.get("actual_warpx_particle_container_used") is True,
            "particle_container_not_actual_warpx_container",
        ),
        (
            payload.get("species_name") == "electrons",
            "particle_container_species_not_electrons",
        ),
        (
            payload.get("electron_species_deposits_current") is True,
            "particle_container_electron_deposition_disabled",
        ),
        (
            payload.get("electron_species_push_enabled") is True,
            "particle_container_electron_push_disabled",
        ),
        (
            payload.get("particle_array_injection_method")
            == "WarpXParticleContainer.add_particles",
            "particle_container_injection_method_mismatch",
        ),
        (
            int_value(payload.get("particle_push_steps")) == 1,
            "particle_container_push_step_count_mismatch",
        ),
        (
            int_value(payload.get("particle_count_before_step")) == 90,
            "particle_container_count_before_step_mismatch",
        ),
        (
            int_value(payload.get("particle_count_after_step")) == 90,
            "particle_container_count_after_step_mismatch",
        ),
        (
            int_value(payload.get("expected_particle_count")) == 90,
            "particle_container_expected_count_mismatch",
        ),
        (
            float_value(payload.get("weight_relative_error_after_step"), 1.0)
            <= 1.0e-12,
            "particle_container_weight_after_step_mismatch",
        ),
        (
            float_value(payload.get("energy_sum_after_step"), 0.0) >= 0.0,
            "particle_container_energy_readback_not_finite",
        ),
        (
            payload.get("metadata_arrays_read_back") is True,
            "particle_container_metadata_not_read_back",
        ),
        (
            payload.get("single_real_electron_records_used") is False,
            "particle_container_uses_single_real_electron_records",
        ),
        (
            int_value(payload.get("macro_particle_records_injected")) == 90,
            "particle_container_macro_particle_count_mismatch",
        ),
        (
            int_value(payload.get("max_macro_particles_in_smoke")) <= 100,
            "particle_container_not_ram_light",
        ),
        (
            payload.get("charge_current_deposition_exercised_by_step") is True,
            "particle_container_step_did_not_exercise_deposition",
        ),
        (
            payload.get("charge_current_deposition_arrays_read_back") is False,
            "particle_container_overclaims_deposition_array_readback",
        ),
        (
            payload.get("final_run_validated") is False,
            "particle_container_claims_final_validation",
        ),
        (
            payload.get("launch_allowed") is False,
            "particle_container_launch_allowed",
        ),
        (
            int_value(payload.get("validation_error_count")) == 0,
            "particle_container_validation_errors_present",
        ),
    ]
    errors.extend(reason for passed, reason in checks if not passed)
    if len(cases) != 9:
        errors.append("particle_container_case_records_not_9")
    for case in cases:
        case_id = str(case.get("case_id", "missing"))
        expected_weight = float_value(case.get("expected_weight_sum"), 0.0)
        case_checks = [
            (
                case.get("status")
                == "native_particle_container_smoke_ready_not_final_run",
                "case_status_not_ready",
            ),
            (
                int_value(case.get("sampled_schedule_rows")) == 10,
                "case_sampled_rows_not_10",
            ),
            (
                int_value(case.get("readback_macro_particles_after_step")) == 10,
                "case_readback_count_not_10",
            ),
            (expected_weight > 0.0, "case_expected_weight_not_positive"),
            (
                float_value(case.get("weight_relative_error_after_step"), 1.0)
                <= 1.0e-12,
                "case_weight_readback_mismatch",
            ),
            (
                case.get("metadata_case_index_readback_ok") is True,
                "case_index_metadata_readback_failed",
            ),
            (
                case.get("metadata_macro_index_readback_ok") is True,
                "macro_index_metadata_readback_failed",
            ),
            (
                workspace_exists(str(case.get("seed_schedule_path", ""))),
                "case_seed_schedule_missing",
            ),
            (
                case.get("final_run_validated") is False,
                "case_claims_final_validation",
            ),
        ]
        errors.extend(
            f"{case_id}:{reason}" for passed, reason in case_checks if not passed
        )
    return not errors, errors


def validate_deposition_readback(payload: dict[str, Any]) -> tuple[bool, list[str]]:
    errors: list[str] = []
    if not payload:
        return False, ["deposition_readback_summary_missing"]

    cases = payload.get("cases", [])
    domain = payload.get("native_domain", {})
    summaries = {
        str(item.get("name")): item for item in payload.get("field_array_summaries", [])
    }
    rho = summaries.get("rho_fp", {})
    jx = summaries.get("Jx_fp", {})
    jy = summaries.get("Jy_fp", {})
    jz = summaries.get("Jz_fp", {})
    weight_sum = float_value(payload.get("weight_sum_after_step"), 0.0)
    expected_weight = float_value(payload.get("expected_weight_sum"), 0.0)
    weight_relative_error = (
        abs(weight_sum - expected_weight) / expected_weight
        if expected_weight > 0.0
        else 1.0
    )
    checks = [
        (
            payload.get("status")
            == "native_deposition_readback_smoke_ready_not_executable_final_runs",
            "deposition_readback_status_not_ready",
        ),
        (
            payload.get("scope")
            == "native_deposition_readback_smoke_only_not_executable_final_solver_not_paper_promotion",
            "deposition_readback_scope_mismatch",
        ),
        (
            int_value(payload.get("case_count")) == 9,
            "deposition_readback_case_count_not_9",
        ),
        (
            int_value(payload.get("ready_case_count")) == 9,
            "deposition_readback_ready_case_count_not_9",
        ),
        (
            int_value(payload.get("rows_per_case")) == 10,
            "deposition_readback_rows_per_case_not_10",
        ),
        (
            int_value(payload.get("total_sampled_schedule_rows")) == 90,
            "deposition_readback_sampled_rows_not_90",
        ),
        (domain.get("geometry") == "RZ", "deposition_readback_geometry_not_rz"),
        (
            int_value((domain.get("n_cell") or [0, 0])[0], 0)
            * int_value((domain.get("n_cell") or [0, 0])[1], 0)
            == 16,
            "deposition_readback_not_tiny_grid",
        ),
        (
            domain.get("grid_scope")
            == "coarse_particle_container_binding_grid_not_final_resolution",
            "deposition_readback_grid_scope_mismatch",
        ),
        (
            payload.get("native_warpx_initialized") is True,
            "deposition_readback_native_warpx_not_initialized",
        ),
        (
            payload.get("actual_warpx_particle_container_used") is True,
            "deposition_readback_not_actual_warpx_container",
        ),
        (
            payload.get("particle_array_injection_method")
            == "WarpXParticleContainer.add_particles",
            "deposition_readback_injection_method_mismatch",
        ),
        (
            int_value(payload.get("particle_push_steps")) == 1,
            "deposition_readback_push_step_count_mismatch",
        ),
        (
            payload.get("charge_density_deposition_method")
            == "ParticleContainerWrapper.deposit_charge_density",
            "deposition_readback_charge_deposition_method_mismatch",
        ),
        (
            payload.get("charge_density_array_name") == "rho_fp",
            "deposition_readback_charge_array_name_mismatch",
        ),
        (
            payload.get("current_array_name") == "current_fp",
            "deposition_readback_current_array_name_mismatch",
        ),
        (
            sorted(payload.get("current_array_components", []))
            == ["Jx_fp", "Jy_fp", "Jz_fp"],
            "deposition_readback_current_components_mismatch",
        ),
        (
            int_value(payload.get("particle_count_after_injection")) == 90,
            "deposition_readback_count_after_injection_mismatch",
        ),
        (
            int_value(payload.get("particle_count_after_step")) == 90,
            "deposition_readback_count_after_step_mismatch",
        ),
        (
            int_value(payload.get("expected_particle_count")) == 90,
            "deposition_readback_expected_count_mismatch",
        ),
        (
            expected_weight > 0.0 and weight_relative_error <= 1.0e-12,
            "deposition_readback_weight_after_step_mismatch",
        ),
        (
            payload.get("charge_density_array_read_back") is True,
            "deposition_readback_charge_array_not_read_back",
        ),
        (
            payload.get("current_arrays_read_back") is True,
            "deposition_readback_current_arrays_not_read_back",
        ),
        (
            payload.get("any_current_array_nonzero") is True,
            "deposition_readback_current_arrays_all_zero",
        ),
        (
            rho.get("all_finite") is True
            and int_value(rho.get("nonzero_count"), 0) > 0
            and float_value(rho.get("abs_sum")) > 0.0,
            "deposition_readback_rho_summary_not_nonzero",
        ),
        (
            all(item.get("all_finite") is True for item in [jx, jy, jz]),
            "deposition_readback_current_summary_not_finite",
        ),
        (
            int_value(jz.get("nonzero_count"), 0) > 0
            and float_value(jz.get("abs_sum")) > 0.0,
            "deposition_readback_jz_summary_not_nonzero",
        ),
        (
            workspace_exists(str(payload.get("field_arrays_npz_path", ""))),
            "deposition_readback_field_npz_missing",
        ),
        (
            payload.get("single_real_electron_records_used") is False,
            "deposition_readback_uses_single_real_electron_records",
        ),
        (
            int_value(payload.get("macro_particle_records_injected")) == 90,
            "deposition_readback_macro_particle_count_mismatch",
        ),
        (
            int_value(payload.get("max_macro_particles_in_smoke")) <= 100,
            "deposition_readback_not_ram_light",
        ),
        (
            payload.get("final_particle_grid_bound") is False,
            "deposition_readback_overclaims_final_particle_grid_binding",
        ),
        (
            payload.get("final_run_validated") is False,
            "deposition_readback_claims_final_validation",
        ),
        (
            payload.get("launch_allowed") is False,
            "deposition_readback_launch_allowed",
        ),
        (
            int_value(payload.get("validation_error_count")) == 0,
            "deposition_readback_validation_errors_present",
        ),
    ]
    errors.extend(reason for passed, reason in checks if not passed)
    if len(cases) != 9:
        errors.append("deposition_readback_case_records_not_9")
    for case in cases:
        case_id = str(case.get("case_id", "missing"))
        case_checks = [
            (
                case.get("status")
                == "native_deposition_readback_smoke_ready_not_final_run",
                "case_status_not_ready",
            ),
            (
                int_value(case.get("sampled_schedule_rows")) == 10,
                "case_sampled_rows_not_10",
            ),
            (
                float_value(case.get("expected_weight_sum"), 0.0) > 0.0,
                "case_expected_weight_not_positive",
            ),
            (
                float_value(case.get("expected_charge_c"), 1.0) < 0.0,
                "case_expected_charge_not_negative",
            ),
            (
                workspace_exists(str(case.get("seed_schedule_path", ""))),
                "case_seed_schedule_missing",
            ),
            (
                case.get("final_run_validated") is False,
                "case_claims_final_validation",
            ),
        ]
        errors.extend(
            f"{case_id}:{reason}" for passed, reason in case_checks if not passed
        )
    return not errors, errors


def validate_openpmd_diagnostic(payload: dict[str, Any]) -> tuple[bool, list[str]]:
    errors: list[str] = []
    if not payload:
        return False, ["openpmd_diagnostic_summary_missing"]

    cases = payload.get("cases", [])
    domain = payload.get("native_domain", {})
    readback = payload.get("openpmd_readback", {})
    weight_sum = float_value(payload.get("weight_sum_after_step"), 0.0)
    expected_weight = float_value(payload.get("expected_weight_sum"), 0.0)
    diag_weight = float_value(readback.get("electron_weight_sum"), 0.0)
    weight_relative_error = (
        abs(weight_sum - expected_weight) / expected_weight
        if expected_weight > 0.0
        else 1.0
    )
    diag_weight_relative_error = (
        abs(diag_weight - expected_weight) / expected_weight
        if expected_weight > 0.0
        else 1.0
    )
    checks = [
        (
            payload.get("status")
            == "native_openpmd_diagnostic_smoke_ready_not_executable_final_runs",
            "openpmd_diagnostic_status_not_ready",
        ),
        (
            payload.get("scope")
            == "native_openpmd_diagnostic_smoke_only_not_executable_final_solver_not_paper_promotion",
            "openpmd_diagnostic_scope_mismatch",
        ),
        (
            int_value(payload.get("case_count")) == 9,
            "openpmd_diagnostic_case_count_not_9",
        ),
        (
            int_value(payload.get("ready_case_count")) == 9,
            "openpmd_diagnostic_ready_case_count_not_9",
        ),
        (
            int_value(payload.get("rows_per_case")) == 10,
            "openpmd_diagnostic_rows_per_case_not_10",
        ),
        (
            int_value(payload.get("total_sampled_schedule_rows")) == 90,
            "openpmd_diagnostic_sampled_rows_not_90",
        ),
        (domain.get("geometry") == "RZ", "openpmd_diagnostic_geometry_not_rz"),
        (
            int_value((domain.get("n_cell") or [0, 0])[0], 0)
            * int_value((domain.get("n_cell") or [0, 0])[1], 0)
            == 16,
            "openpmd_diagnostic_not_tiny_grid",
        ),
        (
            domain.get("grid_scope")
            == "coarse_particle_container_binding_grid_not_final_resolution",
            "openpmd_diagnostic_grid_scope_mismatch",
        ),
        (
            payload.get("native_warpx_initialized") is True,
            "openpmd_diagnostic_native_warpx_not_initialized",
        ),
        (
            payload.get("actual_warpx_particle_container_used") is True,
            "openpmd_diagnostic_not_actual_warpx_container",
        ),
        (
            payload.get("particle_array_injection_method")
            == "WarpXParticleContainer.add_particles",
            "openpmd_diagnostic_injection_method_mismatch",
        ),
        (
            int_value(payload.get("particle_push_steps")) == 1,
            "openpmd_diagnostic_push_step_count_mismatch",
        ),
        (
            payload.get("diagnostic_format") == "openpmd",
            "openpmd_diagnostic_format_mismatch",
        ),
        (
            payload.get("diagnostic_type") == "Full",
            "openpmd_diagnostic_type_mismatch",
        ),
        (
            payload.get("diagnostic_write_species") is True,
            "openpmd_diagnostic_species_not_written",
        ),
        (
            "electrons" in payload.get("diagnostic_species", []),
            "openpmd_diagnostic_electrons_not_configured",
        ),
        (
            "air_ions" in payload.get("diagnostic_species", []),
            "openpmd_diagnostic_air_ions_not_configured",
        ),
        (
            sorted(payload.get("diagnostic_electron_variables", []))
            == ["ux", "uy", "uz", "w", "x", "y", "z"],
            "openpmd_diagnostic_electron_variables_mismatch",
        ),
        (
            int_value(payload.get("particle_count_after_injection")) == 90,
            "openpmd_diagnostic_count_after_injection_mismatch",
        ),
        (
            int_value(payload.get("particle_count_after_step")) == 90,
            "openpmd_diagnostic_count_after_step_mismatch",
        ),
        (
            int_value(payload.get("expected_particle_count")) == 90,
            "openpmd_diagnostic_expected_count_mismatch",
        ),
        (
            expected_weight > 0.0
            and weight_relative_error <= 1.0e-12
            and diag_weight_relative_error <= 1.0e-12,
            "openpmd_diagnostic_weight_mismatch",
        ),
        (
            readback.get("openpmd_readable") is True,
            "openpmd_diagnostic_not_readable",
        ),
        (
            int_value(readback.get("electron_macro_particle_count")) == 90,
            "openpmd_diagnostic_electron_count_mismatch",
        ),
        (
            readback.get("electron_arrays_all_finite") is True,
            "openpmd_diagnostic_electron_arrays_not_finite",
        ),
        (
            "electrons" in readback.get("available_species", []),
            "openpmd_diagnostic_electrons_species_missing",
        ),
        (
            readback.get("air_ions_available") is True,
            "openpmd_diagnostic_air_ions_species_missing",
        ),
        (
            all(workspace_exists(str(path)) for path in readback.get("openpmd_files", []))
            and len(readback.get("openpmd_files", [])) >= 1,
            "openpmd_diagnostic_files_missing",
        ),
        (
            workspace_exists(str(readback.get("diag_path", ""))),
            "openpmd_diagnostic_path_missing",
        ),
        (
            payload.get("single_real_electron_records_used") is False,
            "openpmd_diagnostic_uses_single_real_electron_records",
        ),
        (
            int_value(payload.get("macro_particle_records_injected")) == 90,
            "openpmd_diagnostic_macro_particle_count_mismatch",
        ),
        (
            int_value(payload.get("max_macro_particles_in_smoke")) <= 100,
            "openpmd_diagnostic_not_ram_light",
        ),
        (
            payload.get("final_particle_grid_bound") is False,
            "openpmd_diagnostic_overclaims_final_particle_grid_binding",
        ),
        (
            payload.get("final_run_validated") is False,
            "openpmd_diagnostic_claims_final_validation",
        ),
        (
            payload.get("launch_allowed") is False,
            "openpmd_diagnostic_launch_allowed",
        ),
        (
            int_value(payload.get("validation_error_count")) == 0,
            "openpmd_diagnostic_validation_errors_present",
        ),
    ]
    errors.extend(reason for passed, reason in checks if not passed)
    if len(cases) != 9:
        errors.append("openpmd_diagnostic_case_records_not_9")
    for case in cases:
        case_id = str(case.get("case_id", "missing"))
        case_checks = [
            (
                case.get("status")
                == "native_openpmd_diagnostic_smoke_ready_not_final_run",
                "case_status_not_ready",
            ),
            (
                int_value(case.get("sampled_schedule_rows")) == 10,
                "case_sampled_rows_not_10",
            ),
            (
                float_value(case.get("expected_weight_sum"), 0.0) > 0.0,
                "case_expected_weight_not_positive",
            ),
            (
                float_value(case.get("expected_charge_c"), 1.0) < 0.0,
                "case_expected_charge_not_negative",
            ),
            (
                workspace_exists(str(case.get("seed_schedule_path", ""))),
                "case_seed_schedule_missing",
            ),
            (
                case.get("final_run_validated") is False,
                "case_claims_final_validation",
            ),
        ]
        errors.extend(
            f"{case_id}:{reason}" for passed, reason in case_checks if not passed
        )
    return not errors, errors


def validate_combined_binding_smoke(payload: dict[str, Any]) -> tuple[bool, list[str]]:
    errors: list[str] = []
    if not payload:
        return False, ["combined_particle_grid_binding_smoke_summary_missing"]

    openpmd = payload.get("openpmd_readback", {})
    cases = payload.get("cases", [])
    checks = [
        (
            payload.get("status")
            == "native_combined_particle_grid_binding_smoke_ready_not_executable_final_runs",
            "combined_binding_smoke_status_not_ready",
        ),
        (
            payload.get("scope")
            == "native_combined_particle_grid_binding_smoke_only_not_executable_final_solver_not_paper_promotion",
            "combined_binding_smoke_scope_mismatch",
        ),
        (
            int_value(payload.get("case_count")) == 9,
            "combined_binding_smoke_case_count_not_9",
        ),
        (
            int_value(payload.get("ready_case_count")) == 9,
            "combined_binding_smoke_ready_case_count_not_9",
        ),
        (
            int_value(payload.get("rows_per_case")) == 10,
            "combined_binding_smoke_rows_per_case_not_10",
        ),
        (
            int_value(payload.get("total_sampled_schedule_rows")) == 90,
            "combined_binding_smoke_sampled_rows_not_90",
        ),
        (
            payload.get("native_warpx_initialized") is True,
            "combined_binding_smoke_native_warpx_not_initialized",
        ),
        (
            payload.get("combined_particle_grid_driver_exercised") is True,
            "combined_binding_smoke_driver_not_exercised",
        ),
        (
            payload.get("actual_warpx_particle_container_used") is True,
            "combined_binding_smoke_not_actual_particle_container",
        ),
        (
            payload.get("particle_array_injection_method")
            == "WarpXParticleContainer.add_particles",
            "combined_binding_smoke_injection_method_mismatch",
        ),
        (
            int_value(payload.get("particle_push_steps")) == 1,
            "combined_binding_smoke_push_step_count_mismatch",
        ),
        (
            int_value(payload.get("particle_count_after_step")) == 90,
            "combined_binding_smoke_particle_count_after_step_mismatch",
        ),
        (
            float_value(payload.get("weight_relative_error_after_step"), 1.0)
            <= 1.0e-12,
            "combined_binding_smoke_weight_readback_mismatch",
        ),
        (
            payload.get("metadata_case_macro_pair_readback_ok") is True,
            "combined_binding_smoke_case_macro_pair_readback_failed",
        ),
        (
            payload.get("charge_density_array_read_back") is True,
            "combined_binding_smoke_charge_density_not_read_back",
        ),
        (
            payload.get("current_arrays_read_back") is True,
            "combined_binding_smoke_current_arrays_not_read_back",
        ),
        (
            payload.get("any_current_array_nonzero") is True,
            "combined_binding_smoke_current_arrays_all_zero",
        ),
        (
            payload.get("paper_grid_field_read_write_ready") is True,
            "combined_binding_smoke_paper_grid_not_ready",
        ),
        (
            workspace_exists(str(payload.get("paper_grid_fields_npz_path", ""))),
            "combined_binding_smoke_paper_grid_npz_missing",
        ),
        (
            openpmd.get("openpmd_readable") is True,
            "combined_binding_smoke_openpmd_not_readable",
        ),
        (
            int_value(openpmd.get("electron_macro_particle_count")) == 90,
            "combined_binding_smoke_openpmd_electron_count_mismatch",
        ),
        (
            float_value(payload.get("openpmd_electron_weight_relative_error"), 1.0)
            <= 1.0e-12,
            "combined_binding_smoke_openpmd_weight_mismatch",
        ),
        (
            payload.get("single_real_electron_records_used") is False,
            "combined_binding_smoke_uses_single_real_electron_records",
        ),
        (
            int_value(payload.get("max_macro_particles_in_smoke")) == 90,
            "combined_binding_smoke_macro_particle_count_not_ram_light",
        ),
        (
            payload.get("final_particle_grid_bound") is False,
            "combined_binding_smoke_overclaims_final_particle_grid_bound",
        ),
        (
            payload.get("final_run_validated") is False,
            "combined_binding_smoke_claims_final_validation",
        ),
        (
            payload.get("launch_allowed") is False,
            "combined_binding_smoke_launch_allowed",
        ),
        (
            int_value(payload.get("validation_error_count")) == 0,
            "combined_binding_smoke_validation_errors_present",
        ),
    ]
    errors.extend(reason for passed, reason in checks if not passed)
    if len(cases) != 9:
        errors.append("combined_binding_smoke_case_records_not_9")
    for case in cases:
        case_id = str(case.get("case_id", "missing"))
        case_checks = [
            (
                case.get("status")
                == "native_combined_particle_grid_binding_smoke_ready_not_final_run",
                "case_status_not_ready",
            ),
            (
                int_value(case.get("sampled_schedule_rows")) == 10,
                "case_sampled_rows_not_10",
            ),
            (
                case.get("metadata_case_macro_pair_readback_ok") is True,
                "case_macro_pair_metadata_readback_failed",
            ),
            (
                case.get("final_run_validated") is False,
                "case_claims_final_validation",
            ),
        ]
        errors.extend(
            f"{case_id}:{reason}" for passed, reason in case_checks if not passed
        )
    return not errors, errors


def validate_integrated_process_binding_smoke(
    payload: dict[str, Any],
) -> tuple[bool, list[str]]:
    errors: list[str] = []
    if not payload:
        return False, ["integrated_process_binding_smoke_summary_missing"]

    openpmd = payload.get("openpmd_readback", {})
    cases = payload.get("cases", [])
    checks = [
        (
            payload.get("status")
            == "native_integrated_process_binding_smoke_ready_not_final_runs",
            "integrated_process_binding_smoke_status_not_ready",
        ),
        (
            payload.get("scope")
            == "native_integrated_process_binding_smoke_only_not_executable_final_solver_not_paper_promotion",
            "integrated_process_binding_smoke_scope_mismatch",
        ),
        (
            int_value(payload.get("case_count")) == 9,
            "integrated_process_binding_smoke_case_count_not_9",
        ),
        (
            int_value(payload.get("ready_case_count")) == 9,
            "integrated_process_binding_smoke_ready_case_count_not_9",
        ),
        (
            payload.get("native_warpx_initialized") is True,
            "integrated_process_binding_smoke_native_warpx_not_initialized",
        ),
        (
            payload.get("same_native_session_exercised") is True,
            "integrated_process_binding_smoke_not_same_native_session",
        ),
        (
            payload.get("native_callback_registration_ok") is True,
            "integrated_process_binding_smoke_native_callbacks_not_registered",
        ),
        (
            payload.get("callbacks_cleared_before_particle_step") is True,
            "integrated_process_binding_smoke_callbacks_not_cleared",
        ),
        (
            payload.get("research_process_path_ready") is True,
            "integrated_process_binding_smoke_research_process_not_ready",
        ),
        (
            int_value(payload.get("research_ready_case_count")) == 9,
            "integrated_process_binding_smoke_research_ready_count_not_9",
        ),
        (
            int_value(payload.get("total_schedule_rows_streamed_by_process_callbacks"))
            == 90_000,
            "integrated_process_binding_smoke_process_rows_not_90000",
        ),
        (
            int_value(payload.get("total_hook_invocation_count")) == 42_084,
            "integrated_process_binding_smoke_hook_count_mismatch",
        ),
        (
            payload.get("particle_grid_binding_path_ready") is True,
            "integrated_process_binding_smoke_particle_grid_not_ready",
        ),
        (
            payload.get("combined_particle_grid_driver_exercised") is True,
            "integrated_process_binding_smoke_combined_driver_not_exercised",
        ),
        (
            payload.get("actual_warpx_particle_container_used") is True,
            "integrated_process_binding_smoke_not_actual_particle_container",
        ),
        (
            payload.get("particle_array_injection_method")
            == "WarpXParticleContainer.add_particles",
            "integrated_process_binding_smoke_injection_method_mismatch",
        ),
        (
            int_value(payload.get("particle_push_steps")) == 1,
            "integrated_process_binding_smoke_push_step_count_mismatch",
        ),
        (
            int_value(payload.get("particle_count_after_step")) == 90,
            "integrated_process_binding_smoke_particle_count_after_step_mismatch",
        ),
        (
            float_value(payload.get("weight_relative_error_after_step"), 1.0)
            <= 1.0e-12,
            "integrated_process_binding_smoke_weight_readback_mismatch",
        ),
        (
            payload.get("metadata_case_macro_pair_readback_ok") is True,
            "integrated_process_binding_smoke_case_macro_pair_readback_failed",
        ),
        (
            payload.get("charge_density_array_read_back") is True,
            "integrated_process_binding_smoke_charge_density_not_read_back",
        ),
        (
            payload.get("current_arrays_read_back") is True,
            "integrated_process_binding_smoke_current_arrays_not_read_back",
        ),
        (
            payload.get("any_current_array_nonzero") is True,
            "integrated_process_binding_smoke_current_arrays_all_zero",
        ),
        (
            payload.get("paper_grid_field_read_write_ready") is True,
            "integrated_process_binding_smoke_paper_grid_not_ready",
        ),
        (
            workspace_exists(str(payload.get("paper_grid_fields_npz_path", ""))),
            "integrated_process_binding_smoke_paper_grid_npz_missing",
        ),
        (
            openpmd.get("openpmd_readable") is True,
            "integrated_process_binding_smoke_openpmd_not_readable",
        ),
        (
            int_value(openpmd.get("electron_macro_particle_count")) == 90,
            "integrated_process_binding_smoke_openpmd_electron_count_mismatch",
        ),
        (
            float_value(payload.get("openpmd_electron_weight_relative_error"), 1.0)
            <= 1.0e-12,
            "integrated_process_binding_smoke_openpmd_weight_mismatch",
        ),
        (
            payload.get("single_real_electron_records_used") is False,
            "integrated_process_binding_smoke_uses_single_real_electron_records",
        ),
        (
            payload.get("particle_arrays_allocated_for_process_path") is False,
            "integrated_process_binding_smoke_process_path_allocated_particles",
        ),
        (
            int_value(payload.get("max_macro_particles_in_smoke")) == 90,
            "integrated_process_binding_smoke_macro_particle_count_not_ram_light",
        ),
        (
            payload.get("final_particle_grid_bound") is False,
            "integrated_process_binding_smoke_overclaims_final_particle_grid_bound",
        ),
        (
            payload.get("final_run_validated") is False,
            "integrated_process_binding_smoke_claims_final_validation",
        ),
        (
            payload.get("launch_allowed") is False,
            "integrated_process_binding_smoke_launch_allowed",
        ),
        (
            int_value(payload.get("validation_error_count")) == 0,
            "integrated_process_binding_smoke_validation_errors_present",
        ),
    ]
    errors.extend(reason for passed, reason in checks if not passed)
    if len(cases) != 9:
        errors.append("integrated_process_binding_smoke_case_records_not_9")
    for case in cases:
        case_id = str(case.get("case_id", "missing"))
        case_checks = [
            (
                case.get("status")
                == "native_integrated_process_binding_smoke_ready_not_final_run",
                "case_status_not_ready",
            ),
            (
                case.get("research_status")
                == "native_research_process_smoke_ready_not_executable_final_run",
                "case_research_status_not_ready",
            ),
            (
                int_value(case.get("sampled_particle_rows")) == 10,
                "case_sampled_particle_rows_not_10",
            ),
            (
                case.get("metadata_case_macro_pair_readback_ok") is True,
                "case_macro_pair_metadata_readback_failed",
            ),
            (
                case.get("research_process_ready") is True,
                "case_research_process_not_ready",
            ),
            (
                case.get("final_run_validated") is False,
                "case_claims_final_validation",
            ),
        ]
        errors.extend(
            f"{case_id}:{reason}" for passed, reason in case_checks if not passed
        )
    return not errors, errors


def validate_grid_output_package(payload: dict[str, Any]) -> tuple[bool, list[str]]:
    errors: list[str] = []
    if not payload:
        return False, ["grid_output_package_summary_missing"]

    cases = payload.get("cases", [])
    checks = [
        (
            payload.get("status")
            == "native_paper_geometry_grid_output_package_smoke_ready_not_executable_final_runs",
            "grid_output_package_status_not_ready",
        ),
        (
            payload.get("scope")
            == "native_paper_geometry_grid_output_package_smoke_only_not_executable_final_solver_not_paper_promotion",
            "grid_output_package_scope_mismatch",
        ),
        (
            int_value(payload.get("case_count")) == 9,
            "grid_output_package_case_count_not_9",
        ),
        (
            int_value(payload.get("ready_case_count")) == 9,
            "grid_output_package_ready_case_count_not_9",
        ),
        (
            int_value(payload.get("validation_error_count")) == 0,
            "grid_output_package_validation_errors_present",
        ),
        (
            int_value(payload.get("required_files_per_case")) == 7,
            "grid_output_package_required_file_count_not_7",
        ),
        (
            payload.get("paper_geometry_grid_projection") is True,
            "grid_output_package_not_grid_projected",
        ),
        (
            payload.get("aggregate_projection_only") is False,
            "grid_output_package_aggregate_only",
        ),
        (
            payload.get("final_run_validated") is False,
            "grid_output_package_claims_final_validation",
        ),
    ]
    errors.extend(reason for passed, reason in checks if not passed)

    if len(cases) != 9:
        errors.append("grid_output_package_case_records_not_9")
    for case in cases:
        case_id = str(case.get("case_id", "missing"))
        files = case.get("required_files", {})
        case_checks = [
            (
                case.get("status")
                == "native_paper_geometry_grid_output_package_smoke_ready_not_final_run",
                "case_status_not_ready",
            ),
            (case.get("required_files_present") is True, "case_required_files_missing"),
            (
                len(files) == 7 and all(workspace_exists(str(path)) for path in files.values()),
                "case_required_file_paths_missing",
            ),
            (
                not case.get("summary_missing_keys"),
                "case_summary_required_keys_missing",
            ),
            (
                not case.get("field_collapse_missing_keys"),
                "case_field_collapse_required_keys_missing",
            ),
            (
                int_value(case.get("seed_schedule_remaining_macro_particles")) == 0,
                "case_seed_schedule_not_consumed",
            ),
            (
                int_value(case.get("macro_electron_count")) <= 10_000,
                "case_electron_macro_count_exceeds_cap",
            ),
            (
                int_value(case.get("macro_photon_count")) <= 10_000,
                "case_photon_macro_count_exceeds_cap",
            ),
            (
                case.get("paper_geometry_grid_projection") is True,
                "case_not_grid_projected",
            ),
            (case.get("aggregate_projection_only") is False, "case_aggregate_only"),
            (case.get("zero_field_preserved") is True, "case_zero_field_not_preserved"),
            (
                float_value(case.get("max_zero_region_abs_field_v_per_m"), 1.0)
                == 0.0,
                "case_zero_region_field_nonzero",
            ),
            (case.get("final_run_validated") is False, "case_claims_final_validation"),
        ]
        errors.extend(
            f"{case_id}:{reason}" for passed, reason in case_checks if not passed
        )
    return not errors, errors


def validate_final_binding_evidence(
    payload: dict[str, Any], *, evidence_present: bool
) -> tuple[bool, list[str]]:
    if not evidence_present:
        return False, ["final_binding_evidence_missing"]
    errors: list[str] = []
    ready_surfaces = set(payload.get("ready_final_solver_surfaces", []))
    unbound_surfaces = set(payload.get("unbound_final_solver_surfaces", []))
    checks = [
        (
            payload.get("status") == FINAL_BINDING_EVIDENCE_READY_STATUS,
            "final_binding_evidence_status_not_ready",
        ),
        (
            payload.get("scope") == FINAL_BINDING_EVIDENCE_SCOPE,
            "final_binding_evidence_scope_mismatch",
        ),
        (
            payload.get("final_particle_grid_bound") is True,
            "final_binding_evidence_particle_grid_not_bound",
        ),
        (
            ready_surfaces == set(FINAL_SOLVER_SURFACES),
            "final_binding_evidence_ready_surface_set_mismatch",
        ),
        (
            not unbound_surfaces,
            "final_binding_evidence_unbound_surfaces_not_empty",
        ),
        (
            int_value(payload.get("ready_final_solver_surface_count"), -1) == 5,
            "final_binding_evidence_ready_surface_count_not_5",
        ),
        (
            int_value(payload.get("unbound_final_solver_surface_count"), -1) == 0,
            "final_binding_evidence_unbound_surface_count_not_0",
        ),
        (
            int_value(payload.get("case_count"), -1) == 9,
            "final_binding_evidence_case_count_not_9",
        ),
        (
            int_value(payload.get("final_run_validated_count"), -1) == 9,
            "final_binding_evidence_final_run_validated_count_not_9",
        ),
        (
            int_value(payload.get("final_solver_provenance_ready_count"), -1) == 9,
            "final_binding_evidence_provenance_ready_count_not_9",
        ),
        (
            payload.get("single_real_electron_records_used") is False,
            "final_binding_evidence_uses_single_real_electron_records",
        ),
        (
            payload.get("source_is_real_final_solver_run") is True,
            "final_binding_evidence_not_real_final_solver_run",
        ),
    ]
    errors.extend(reason for passed, reason in checks if not passed)
    return not errors, errors


def validate_final_binding_evidence_contract(
    payload: dict[str, Any],
) -> tuple[bool, list[str]]:
    if not payload:
        return False, ["final_binding_evidence_contract_missing"]
    errors: list[str] = []
    checks = [
        (
            payload.get("status") == FINAL_BINDING_EVIDENCE_CONTRACT_STATUS,
            "final_binding_evidence_contract_status_not_ready",
        ),
        (
            payload.get("scope")
            == "final_binding_evidence_contract_only_not_final_binding_not_final_runs",
            "final_binding_evidence_contract_scope_mismatch",
        ),
        (
            int_value(payload.get("case_count"), -1) == 9,
            "final_binding_evidence_contract_case_count_not_9",
        ),
        (
            int_value(payload.get("validation_error_count"), -1) == 0,
            "final_binding_evidence_contract_errors_present",
        ),
        (
            set(payload.get("required_final_solver_surfaces", []))
            == set(FINAL_SOLVER_SURFACES),
            "final_binding_evidence_contract_surface_set_mismatch",
        ),
        (
            payload.get("contract_is_final_binding_evidence") is False,
            "final_binding_evidence_contract_overclaims_evidence",
        ),
        (
            payload.get("launch_allowed") is False,
            "final_binding_evidence_contract_allows_launch",
        ),
        (
            payload.get("final_particle_grid_bound") is False,
            "final_binding_evidence_contract_claims_binding",
        ),
    ]
    errors.extend(reason for passed, reason in checks if not passed)
    return not errors, errors


def validate_final_binding_evidence_validation(
    payload: dict[str, Any], *, validation_present: bool, evidence_present: bool
) -> tuple[bool, list[str]]:
    if not validation_present:
        return False, ["final_binding_evidence_validation_missing"]
    errors: list[str] = []
    if evidence_present:
        checks = [
            (
                payload.get("status") == FINAL_BINDING_EVIDENCE_VALIDATION_PASS_STATUS,
                "final_binding_evidence_validation_not_passed",
            ),
            (
                payload.get("final_binding_evidence_accepted") is True,
                "final_binding_evidence_validation_not_accepted",
            ),
            (
                payload.get("can_mark_final_particle_grid_bound") is True,
                "final_binding_evidence_validation_cannot_mark_bound",
            ),
            (
                payload.get("acceptance_tests_passed") is True,
                "final_binding_evidence_validation_acceptance_tests_not_passed",
            ),
            (
                payload.get("acceptance_test_status")
                == FINAL_BOUND_SURFACE_ACCEPTANCE_PASSED_STATUS,
                "final_binding_evidence_validation_acceptance_status_not_passed",
            ),
            (
                int_value(payload.get("accepted_final_surface_count"), -1) == 6,
                "final_binding_evidence_validation_accepted_surface_count_not_6",
            ),
            (
                payload.get("surface_acceptance_proven") is True,
                "final_binding_evidence_validation_surface_acceptance_not_proven",
            ),
            (
                int_value(payload.get("issue_count"), -1) == 0,
                "final_binding_evidence_validation_issues_present",
            ),
        ]
    else:
        checks = [
            (
                payload.get("status")
                == FINAL_BINDING_EVIDENCE_VALIDATION_MISSING_STATUS,
                "final_binding_evidence_validation_status_not_missing_ready",
            ),
            (
                payload.get("contract_ready") is True,
                "final_binding_evidence_validation_contract_not_ready",
            ),
            (
                payload.get("final_binding_evidence_present") is False,
                "final_binding_evidence_validation_overclaims_evidence_present",
            ),
            (
                payload.get("final_binding_evidence_accepted") is False,
                "final_binding_evidence_validation_overclaims_acceptance",
            ),
            (
                payload.get("can_mark_final_particle_grid_bound") is False,
                "final_binding_evidence_validation_overclaims_binding",
            ),
            (
                payload.get("acceptance_definitions_ready") is True,
                "final_binding_evidence_validation_acceptance_definitions_not_ready",
            ),
            (
                payload.get("acceptance_tests_passed") is False,
                "final_binding_evidence_validation_overclaims_acceptance_tests",
            ),
            (
                payload.get("acceptance_test_status")
                == FINAL_BOUND_SURFACE_ACCEPTANCE_DEFINITIONS_STATUS,
                "final_binding_evidence_validation_acceptance_status_mismatch",
            ),
            (
                int_value(payload.get("accepted_final_surface_count"), -1) == 0,
                "final_binding_evidence_validation_accepted_surface_count_not_0",
            ),
            (
                payload.get("surface_acceptance_proven") is False,
                "final_binding_evidence_validation_overclaims_surface_acceptance",
            ),
            (
                int_value(payload.get("issue_count"), -1) == 1,
                "final_binding_evidence_validation_issue_count_not_1",
            ),
            (
                payload.get("issues") == ["final_binding_evidence_missing"],
                "final_binding_evidence_validation_issue_list_mismatch",
            ),
        ]
    errors.extend(reason for passed, reason in checks if not passed)
    return not errors, errors


def surface_rows(
    *,
    particle_ready: bool,
    deposition_ready: bool,
    openpmd_ready: bool,
    grid_ready: bool,
    package_ready: bool,
    particle_path: Path,
    deposition_path: Path,
    openpmd_path: Path,
    grid_path: Path,
    package_path: Path,
    final_particle_grid_bound: bool,
) -> list[dict[str, Any]]:
    rows = []
    for surface in FINAL_SOLVER_SURFACES:
        native_smoke_ready = (
            (surface == GRID_FIELD_SURFACE and grid_ready)
            or (
                surface
                in {PARTICLE_INJECTION_SURFACE, PARTICLE_PUSH_READBACK_SURFACE}
                and particle_ready
            )
            or (surface == DEPOSITION_ARRAY_SURFACE and deposition_ready)
            or (surface == OPENPMD_DIAGNOSTIC_SURFACE and openpmd_ready)
        )
        bound = native_smoke_ready and final_particle_grid_bound
        evidence = ""
        if surface == GRID_FIELD_SURFACE:
            evidence = workspace_path(grid_path)
        elif surface in {PARTICLE_INJECTION_SURFACE, PARTICLE_PUSH_READBACK_SURFACE}:
            evidence = workspace_path(particle_path)
        elif surface == DEPOSITION_ARRAY_SURFACE:
            evidence = workspace_path(deposition_path)
        elif surface == OPENPMD_DIAGNOSTIC_SURFACE:
            evidence = workspace_path(openpmd_path)
        rows.append(
            {
                "surface_id": surface,
                "surface_category": "final_solver_surface",
                "native_smoke_ready": native_smoke_ready,
                "binding_ready": bound,
                "status": (
                    "pass"
                    if bound
                    else "smoke_ready_unbound"
                    if native_smoke_ready
                    else "open"
                ),
                "evidence": evidence,
                "detail": (
                    "Native smoke evidence exists, but this surface is not final-run bound until the executable particle/grid driver is attached."
                    if native_smoke_ready and not bound
                    else "Coarse paper-domain RZ grid-field arrays are read/written through the native callback smoke."
                    if surface == GRID_FIELD_SURFACE and bound
                    else "A real WarpX electron particle container accepted weighted schedule macro-particles, advanced one step, and preserved count/weight/metadata readback."
                    if surface
                    in {PARTICLE_INJECTION_SURFACE, PARTICLE_PUSH_READBACK_SURFACE}
                    and bound
                    else "Native WarpX rho_fp and current_fp arrays were populated/read back from weighted macro-particle charge/current deposition on the tiny paper-extent RZ grid."
                    if surface == DEPOSITION_ARRAY_SURFACE and bound
                    else "Native WarpX openPMD diagnostics wrote and read back weighted electron macro-particle records for electrons and the declared air-ion species on the tiny paper-extent RZ grid."
                    if surface == OPENPMD_DIAGNOSTIC_SURFACE and bound
                    else "No final WarpX binding evidence yet; keep this surface as a launch blocker."
                ),
            }
        )
    rows.append(
        {
            "surface_id": AUXILIARY_OUTPUT_SURFACE,
            "surface_category": "auxiliary_validator_style_output",
            "native_smoke_ready": package_ready,
            "binding_ready": package_ready,
            "status": "pass" if package_ready else "open",
            "evidence": workspace_path(package_path),
            "detail": (
                "Validator-shaped CSV/JSON/NPZ output packages exist for all nine paper-grid smoke cases; this is not an openPMD final diagnostic writer."
                if package_ready
                else "Validator-shaped output package evidence is incomplete."
            ),
        }
    )
    return rows


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    fieldnames = [
        "surface_id",
        "surface_category",
        "native_smoke_ready",
        "binding_ready",
        "status",
        "evidence",
        "detail",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Final Binding Readiness",
        "",
        "Generated by `scripts/generate_gourbin_final_binding_readiness.py`.",
        "",
        "This is not final-run evidence. It audits existing RAM-light native",
        "paper-geometry smoke summaries and records which final WarpX binding",
        "surfaces have partial evidence.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Scope: `{payload['scope']}`.",
        f"- Native-smoke-ready final-solver surfaces: `{payload['native_smoke_ready_final_solver_surface_count']}`.",
        f"- Final-bound solver surfaces: `{payload['ready_final_solver_surface_count']}`.",
        f"- Unbound final-solver surfaces: `{payload['unbound_final_solver_surface_count']}`.",
        f"- Final binding evidence present: `{payload['final_binding_evidence_present']}`.",
        f"- Final binding evidence accepted: `{payload['final_binding_evidence_accepted']}`.",
        f"- Final binding evidence errors: `{payload['final_binding_evidence_error_count']}`.",
        f"- Final binding evidence contract ready: `{payload['final_binding_evidence_contract_ready']}`.",
        f"- Final binding evidence validation status: `{payload['final_binding_evidence_validation_status']}`.",
        f"- Final binding evidence validation ready: `{payload['final_binding_evidence_validation_ready']}`.",
        f"- Particle container ready: `{payload['particle_container_injection_readback_ready']}`.",
        f"- Charge/current deposition arrays ready: `{payload['charge_current_deposition_arrays_ready']}`.",
        f"- openPMD diagnostic writer ready: `{payload['openpmd_final_diagnostic_writer_ready']}`.",
        f"- Combined particle/grid binding smoke ready: `{payload['combined_particle_grid_binding_smoke_ready']}`.",
        f"- Integrated process/binding smoke ready: `{payload['integrated_process_binding_smoke_ready']}`.",
        f"- Grid coupling ready: `{payload['paper_grid_field_read_write_ready']}`.",
        f"- Output package ready: `{payload['validator_style_output_package_ready']}`.",
        f"- Launch allowed: `{payload['launch_allowed']}`.",
        "",
        "## Surface Ledger",
        "",
        "| Surface | Category | Status |",
        "| --- | --- | --- |",
    ]
    for row in payload["surfaces"]:
        lines.append(
            f"| `{row['surface_id']}` | `{row['surface_category']}` | `{row['status']}` |"
        )
    lines.extend(["", "## Remaining Unbound Final-Solver Surfaces", ""])
    lines.extend(f"- `{item}`" for item in payload["unbound_final_solver_surfaces"])
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid-coupling", type=Path, default=DEFAULT_GRID_COUPLING)
    parser.add_argument(
        "--particle-container",
        type=Path,
        default=DEFAULT_PARTICLE_CONTAINER,
    )
    parser.add_argument(
        "--deposition-readback",
        type=Path,
        default=DEFAULT_DEPOSITION_READBACK,
    )
    parser.add_argument(
        "--openpmd-diagnostic",
        type=Path,
        default=DEFAULT_OPENPMD_DIAGNOSTIC,
    )
    parser.add_argument(
        "--combined-binding-smoke",
        type=Path,
        default=DEFAULT_COMBINED_BINDING_SMOKE,
    )
    parser.add_argument(
        "--integrated-process-binding-smoke",
        type=Path,
        default=DEFAULT_INTEGRATED_PROCESS_BINDING_SMOKE,
    )
    parser.add_argument(
        "--grid-output-package",
        type=Path,
        default=DEFAULT_GRID_OUTPUT_PACKAGE,
    )
    parser.add_argument(
        "--final-binding-evidence-contract",
        type=Path,
        default=DEFAULT_FINAL_BINDING_EVIDENCE_CONTRACT,
    )
    parser.add_argument(
        "--final-binding-evidence",
        type=Path,
        default=DEFAULT_FINAL_BINDING_EVIDENCE,
    )
    parser.add_argument(
        "--final-binding-evidence-validation",
        type=Path,
        default=DEFAULT_FINAL_BINDING_EVIDENCE_VALIDATION,
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    grid_coupling = load_json(args.grid_coupling)
    particle_container = load_json(args.particle_container)
    deposition_readback = load_json(args.deposition_readback)
    openpmd_diagnostic = load_json(args.openpmd_diagnostic)
    combined_binding_smoke = load_json(args.combined_binding_smoke)
    integrated_process_binding_smoke = load_json(args.integrated_process_binding_smoke)
    grid_output_package = load_json(args.grid_output_package)
    final_binding_evidence_contract = load_json(args.final_binding_evidence_contract)
    final_binding_evidence_present = args.final_binding_evidence.exists()
    final_binding_evidence = load_json(args.final_binding_evidence)
    final_binding_evidence_validation_present = (
        args.final_binding_evidence_validation.exists()
    )
    final_binding_evidence_validation = load_json(
        args.final_binding_evidence_validation
    )
    grid_ready, grid_errors = validate_grid_coupling(grid_coupling)
    particle_ready, particle_errors = validate_particle_container(particle_container)
    deposition_ready, deposition_errors = validate_deposition_readback(deposition_readback)
    openpmd_ready, openpmd_errors = validate_openpmd_diagnostic(openpmd_diagnostic)
    combined_ready, combined_errors = validate_combined_binding_smoke(
        combined_binding_smoke
    )
    integrated_ready, integrated_errors = validate_integrated_process_binding_smoke(
        integrated_process_binding_smoke
    )
    package_ready, package_errors = validate_grid_output_package(grid_output_package)
    contract_ready, contract_errors = validate_final_binding_evidence_contract(
        final_binding_evidence_contract
    )
    direct_final_particle_grid_bound, final_binding_evidence_errors = (
        validate_final_binding_evidence(
            final_binding_evidence,
            evidence_present=final_binding_evidence_present,
        )
    )
    (
        binding_evidence_validation_ready,
        binding_evidence_validation_errors,
    ) = validate_final_binding_evidence_validation(
        final_binding_evidence_validation,
        validation_present=final_binding_evidence_validation_present,
        evidence_present=final_binding_evidence_present,
    )
    validation_accepts_binding = (
        binding_evidence_validation_ready
        and final_binding_evidence_validation.get("status")
        == FINAL_BINDING_EVIDENCE_VALIDATION_PASS_STATUS
        and final_binding_evidence_validation.get("final_binding_evidence_accepted")
        is True
    )
    final_particle_grid_bound = (
        direct_final_particle_grid_bound
        and contract_ready
        and validation_accepts_binding
    )
    rows = surface_rows(
        particle_ready=particle_ready,
        deposition_ready=deposition_ready,
        openpmd_ready=openpmd_ready,
        grid_ready=grid_ready,
        package_ready=package_ready,
        particle_path=args.particle_container,
        deposition_path=args.deposition_readback,
        openpmd_path=args.openpmd_diagnostic,
        grid_path=args.grid_coupling,
        package_path=args.grid_output_package,
        final_particle_grid_bound=final_particle_grid_bound,
    )
    native_smoke_ready_final_surfaces = [
        row["surface_id"]
        for row in rows
        if row["surface_category"] == "final_solver_surface"
        and row.get("native_smoke_ready") is True
    ]
    ready_final_surfaces = [
        row["surface_id"]
        for row in rows
        if row["surface_category"] == "final_solver_surface"
        and row["binding_ready"] is True
    ]
    unbound_surfaces = [
        surface for surface in FINAL_SOLVER_SURFACES if surface not in ready_final_surfaces
    ]
    validation_errors = (
        particle_errors
        + deposition_errors
        + openpmd_errors
        + combined_errors
        + integrated_errors
        + grid_errors
        + package_errors
        + contract_errors
        + binding_evidence_validation_errors
    )
    if final_binding_evidence_present and final_binding_evidence_errors:
        validation_errors.extend(final_binding_evidence_errors)
    native_smokes_ready = (
        particle_ready
        and deposition_ready
        and openpmd_ready
        and combined_ready
        and integrated_ready
        and grid_ready
        and package_ready
        and sorted(native_smoke_ready_final_surfaces) == sorted(FINAL_SOLVER_SURFACES)
        and not validation_errors
    )
    status = (
        READY_STATUS
        if native_smokes_ready
        and final_particle_grid_bound
        and sorted(ready_final_surfaces) == sorted(FINAL_SOLVER_SURFACES)
        else SMOKE_READY_STATUS
        if native_smokes_ready
        and not final_particle_grid_bound
        else FAILED_STATUS
    )
    payload = {
        "description": "Partial final-solver binding readiness for Gourbin 2024.",
        "generated_by": "scripts/generate_gourbin_final_binding_readiness.py",
        "status": status,
        "scope": SCOPE,
        "particle_container_summary_path": workspace_path(args.particle_container),
        "deposition_readback_summary_path": workspace_path(args.deposition_readback),
        "openpmd_diagnostic_summary_path": workspace_path(args.openpmd_diagnostic),
        "combined_particle_grid_binding_smoke_summary_path": workspace_path(
            args.combined_binding_smoke
        ),
        "integrated_process_binding_smoke_summary_path": workspace_path(
            args.integrated_process_binding_smoke
        ),
        "grid_coupling_summary_path": workspace_path(args.grid_coupling),
        "grid_output_package_summary_path": workspace_path(args.grid_output_package),
        "final_binding_evidence_contract_path": workspace_path(
            args.final_binding_evidence_contract
        ),
        "final_binding_evidence_contract_ready": contract_ready,
        "final_binding_evidence_path": workspace_path(args.final_binding_evidence),
        "final_binding_evidence_present": final_binding_evidence_present,
        "final_binding_evidence_accepted": final_particle_grid_bound,
        "final_binding_evidence_error_count": len(final_binding_evidence_errors),
        "final_binding_evidence_errors": final_binding_evidence_errors,
        "final_binding_evidence_validation_path": workspace_path(
            args.final_binding_evidence_validation
        ),
        "final_binding_evidence_validation_present": (
            final_binding_evidence_validation_present
        ),
        "final_binding_evidence_validation_status": (
            final_binding_evidence_validation.get("status", "missing")
        ),
        "final_binding_evidence_validation_ready": binding_evidence_validation_ready,
        "final_binding_evidence_validation_issue_count": int_value(
            final_binding_evidence_validation.get("issue_count"), -1
        ),
        "validation_error_count": len(validation_errors),
        "validation_errors": validation_errors,
        "particle_container_injection_readback_ready": particle_ready,
        "charge_current_deposition_arrays_ready": deposition_ready,
        "openpmd_final_diagnostic_writer_ready": openpmd_ready,
        "combined_particle_grid_binding_smoke_ready": combined_ready,
        "integrated_process_binding_smoke_ready": integrated_ready,
        "paper_grid_field_read_write_ready": grid_ready,
        "validator_style_output_package_ready": package_ready,
        "final_particle_grid_bound": final_particle_grid_bound,
        "launch_allowed": False,
        "single_real_electron_records_allowed": False,
        "final_run_validated": False,
        "native_smoke_ready_final_solver_surface_count": len(native_smoke_ready_final_surfaces),
        "native_smoke_ready_final_solver_surfaces": native_smoke_ready_final_surfaces,
        "ready_final_solver_surface_count": len(ready_final_surfaces),
        "ready_final_solver_surfaces": ready_final_surfaces,
        "unbound_final_solver_surface_count": len(unbound_surfaces),
        "unbound_final_solver_surfaces": unbound_surfaces,
        "auxiliary_ready_surfaces": [
            row["surface_id"]
            for row in rows
            if row["surface_category"] != "final_solver_surface"
            and row["binding_ready"] is True
        ],
        "surfaces": rows,
    }

    args.output_dir.mkdir(parents=True, exist_ok=True)
    json_path = args.output_dir / "final_binding_readiness.json"
    csv_path = args.output_dir / "final_binding_readiness.csv"
    md_path = args.output_dir / "final_binding_readiness.md"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_csv(csv_path, rows)
    write_markdown(md_path, payload)
    print(
        "Wrote final binding readiness; "
        f"status={status} native_smoke_surfaces={len(native_smoke_ready_final_surfaces)} "
        f"final_bound_surfaces={len(ready_final_surfaces)} unbound_final_surfaces={len(unbound_surfaces)}"
    )


if __name__ == "__main__":
    main()
