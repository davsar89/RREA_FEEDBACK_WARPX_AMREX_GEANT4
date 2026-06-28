"""PyWarpX execution scaffold for Gourbin 2024 final cases.

This script is deliberately a dry-run harness by default. It consumes the
machine-checkable final-solver contract, streams the fixed weighted seed
schedules, inspects the WarpX RZ setup templates, and checks that the local
PyWarpX callback surface needed by a Python-side final driver is present.

It also exposes one guarded, RAM-light executable pilot mode. That mode runs the
tiny combined native particle/grid/openPMD binding path through this driver,
writes a validator-shaped output-package rehearsal from the sampled pilot state,
and keeps all final-promotion flags false. It is not a final paper simulation
and does not promote any run. Passing the dry run or pilot only means the fixed
inputs can be handed to an executable PyWarpX driver path without expanding real
electrons into particle records.
"""

from __future__ import annotations

import argparse
import csv
import importlib
import json
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CONTRACT = (
    ROOT / "cases" / "gourbin_2024" / "final_solver_contract"
    / "final_solver_contract.json"
)
DEFAULT_OUTPUT_DIR = (
    ROOT / "cases" / "gourbin_2024" / "final_solver_execution_scaffold"
)
DEFAULT_FINAL_BINDING_READINESS = ROOT / "runs_gourbin_2024" / "final_binding_readiness.json"
DEFAULT_FINAL_RESOURCE_BUDGET_READINESS = (
    ROOT / "runs_gourbin_2024" / "final_resource_budget_readiness.json"
)
DEFAULT_FINAL_RESOURCE_ADMISSION_GUARD = (
    ROOT / "runs_gourbin_2024" / "final_resource_admission_guard.json"
)
DEFAULT_FINAL_DISPATCH_CONFIRMATION_GUARD = (
    ROOT / "runs_gourbin_2024" / "final_dispatch_confirmation_guard.json"
)
DEFAULT_FINAL_PROVENANCE_VALIDATION = (
    ROOT / "runs_gourbin_2024" / "final_solver_provenance_validation.json"
)
DEFAULT_RUN_MANIFEST = ROOT / "runs_gourbin_2024" / "run_manifest.json"
PILOT_EXECUTION_MODE = "ram_light_combined_particle_grid_binding_pilot"
SINGLE_CASE_FINAL_PATH_PILOT_EXECUTION_MODE = "single_case_paper_final_path_pilot"
FINAL_PAPER_EXECUTION_MODE = "final_paper_run"
PILOT_READY_STATUS = "final_driver_ram_light_binding_pilot_ready_not_final_runs"
PILOT_FAILED_STATUS = "final_driver_ram_light_binding_pilot_failed"
SINGLE_CASE_FINAL_PATH_PILOT_READY_STATUS = (
    "final_driver_single_case_paper_final_path_pilot_ready_not_final_run"
)
SINGLE_CASE_FINAL_PATH_PILOT_FAILED_STATUS = (
    "final_driver_single_case_paper_final_path_pilot_failed"
)
SINGLE_CASE_FINAL_PATH_OUTPUT_PACKAGE_READY_STATUS = (
    "single_case_paper_final_path_output_package_ready_not_final_run"
)
SINGLE_CASE_FINAL_PATH_OUTPUT_PACKAGE_FAILED_STATUS = (
    "single_case_paper_final_path_output_package_failed"
)
FINAL_PAPER_REFUSAL_STATUS = (
    "final_driver_final_paper_run_refused_prerequisites_missing"
)
FINAL_PAPER_REFUSAL_FAILED_STATUS = "final_driver_final_paper_run_refusal_failed"
FINAL_PAPER_POST_CLEARANCE_DISPATCH_STATUS = (
    "final_driver_final_paper_run_post_clearance_ready_real_run_confirmation_required"
)
FINAL_PAPER_POST_CLEARANCE_DISPATCH_FAILED_STATUS = (
    "final_driver_final_paper_run_post_clearance_dispatch_plan_failed"
)
FINAL_PAPER_CONFIRMED_EXECUTABLE_MISSING_STATUS = (
    "final_driver_final_paper_run_confirmed_but_executable_binding_missing"
)
DEFAULT_PILOT_ROWS_PER_CASE = 10
DEFAULT_SINGLE_CASE_PILOT_RADIAL_CELLS = 24
DEFAULT_SINGLE_CASE_PILOT_AXIAL_CELLS = 64
DEFAULT_SINGLE_CASE_PILOT_MAX_RZ_CELLS = 2000
OUTPUT_PACKAGE_REHEARSAL_STATUS = (
    "final_driver_output_package_rehearsal_ready_not_final_runs"
)
OUTPUT_PACKAGE_REHEARSAL_FAILED_STATUS = "final_driver_output_package_rehearsal_failed"
FULL_SCHEDULE_OUTPUT_PACKAGE_REHEARSAL_STATUS = (
    "final_driver_full_schedule_output_package_rehearsal_ready_not_final_runs"
)
FULL_SCHEDULE_OUTPUT_PACKAGE_REHEARSAL_FAILED_STATUS = (
    "final_driver_full_schedule_output_package_rehearsal_failed"
)
ADAPTER_CONTRACT_SMOKE_STATUS = (
    "final_driver_adapter_contract_smoke_ready_not_final_bound"
)
ADAPTER_CONTRACT_SMOKE_FAILED_STATUS = "final_driver_adapter_contract_smoke_failed"

REQUIRED_SCHEDULE_COLUMNS = {
    "case_id",
    "macro_index",
    "time_s",
    "r_m",
    "z_m",
    "kinetic_energy_eV",
    "ux",
    "uy",
    "uz",
    "weight_real_electrons",
    "represented_real_electrons",
    "species_id",
    "generation_id",
}

REQUIRED_CALLBACKS = [
    "installparticleinjection",
    "installloadExternalFields",
    "installafterEsolve",
    "installafterdeposition",
    "installafterdiagnostics",
    "installafterstep",
]

# The hooks now exist through the reference-backed runtime-hook module.  The
# final paper execute mode is still blocked, while the guarded RAM-light pilot
# can run; keep hook readiness separate from final-run promotion semantics.
FINAL_RUNTIME_HOOKS_REFERENCE_READY_NOT_EXECUTABLE = [
    "pywarpx_weighted_schedule_particle_injection_callback",
    "pywarpx_research_electron_collision_transport_callback",
    "pywarpx_bremsstrahlung_photon_source_callback",
    "pywarpx_xcom_photon_event_callback",
    "pywarpx_low_energy_fluid_density_update_callback",
    "pywarpx_conductivity_coupled_field_update_callback",
    "pywarpx_weighted_output_diagnostic_writer",
]
POSTRUN_PROMOTION_BLOCKERS = {
    "final_solver_provenance_missing_until_real_run_finishes",
    "manifest_still_points_to_candidate_outputs",
}
FINAL_PAPER_GUARD_BLOCKER = "final_paper_run_guard_refuses_until_prerequisites_ready"
DISPATCH_CONFIRMATION_BLOCKER = (
    "requires_explicit_final_dispatch_confirmation_before_real_run"
)
FINAL_PARTICLE_GRID_BLOCKER = "final_particle_grid_not_bound"
RESOURCE_BUDGET_BLOCKER = "requires_explicit_resource_budget_before_large_run"
UNBOUND_FINAL_SOLVER_SURFACE_BLOCKERS = {
    "warpx_particle_array_injection": "final_particle_array_injection_not_bound",
    "warpx_particle_push_state_readback": "final_particle_push_state_readback_not_bound",
    "warpx_charge_current_deposition_arrays": "final_charge_current_deposition_arrays_not_bound",
    "warpx_paper_grid_field_read_write": "final_paper_grid_field_read_write_not_bound",
    "openpmd_final_diagnostic_writer": "openpmd_final_diagnostic_writer_not_bound",
}
FINAL_PAPER_POST_CLEARANCE_DISPATCH_TARGET = "execute_final_paper_bound_run"
FINAL_PAPER_POST_CLEARANCE_DISPATCH_CONTRACT = {
    "target_symbol": FINAL_PAPER_POST_CLEARANCE_DISPATCH_TARGET,
    "target_symbol_present": True,
    "target_callable_now": False,
    "current_status": (
        "future_contract_not_callable_until_prelaunch_clearance_and_resource_admission"
    ),
    "guarded_entrypoint_symbol": FINAL_PAPER_POST_CLEARANCE_DISPATCH_TARGET,
    "guarded_entrypoint_guard_ready": True,
    "guarded_entrypoint_refuses_without_prelaunch_clearance": True,
    "guarded_entrypoint_launch_callable_now": False,
    "contract_is_execution": False,
    "contract_attempts_execution": False,
    "requires_prelaunch_clearance": True,
    "requires_resource_admission": True,
    "requires_final_particle_grid_bound_before_dispatch": False,
    "requires_all_final_solver_surfaces_bound_before_dispatch": False,
    "requires_final_binding_evidence_after_dispatch": True,
    "requires_final_solver_provenance_before_dispatch": False,
    "requires_manifest_promotion_before_dispatch": False,
    "requires_final_solver_provenance_after_dispatch": True,
    "postrun_promotion_blockers_block_dispatch": False,
    "would_start_warpx_now": False,
    "would_allocate_simulation_arrays_now": False,
    "would_write_final_solver_provenance_now": False,
}

TIME_SERIES_COLUMNS = [
    "injection_rate_per_s",
    "seed_source_mode",
    "seed_schedule_path",
    "seed_schedule_emitted_macro_particles",
    "seed_schedule_remaining_macro_particles",
    "step",
    "time_s",
    "injected_physical_electrons",
    "weighted_high_energy_electrons_ge_1MeV",
    "macro_high_energy_electrons",
    "weighted_photons_ge_1keV",
    "macro_photons",
    "weighted_electrons_crossed_acceleration_end",
    "macro_electrons_crossed_acceleration_end",
    "interval_weighted_electron_flux_crossed_acceleration_end_m2_s",
    "max_low_energy_density_m3",
    "mean_acceleration_field_fraction",
    "min_acceleration_field_fraction",
    "fraction_acceleration_cells_below_50pct_field",
]
DENSITY_PROFILE_COLUMNS = [
    "injection_rate_per_s",
    "z_m",
    "max_low_energy_density_m3",
    "volume_mean_low_energy_density_m3",
    "max_positive_ion_density_m3",
    "volume_mean_positive_ion_density_m3",
    "max_negative_ion_density_m3",
    "volume_mean_negative_ion_density_m3",
    "volume_mean_net_low_energy_charge_density_m3",
    "mean_field_fraction",
]
FIELD_PROFILE_COLUMNS = [
    "injection_rate_per_s",
    "z_m",
    "min_field_fraction",
    "mean_field_fraction",
]
MACRO_COUNT_COLUMNS = [
    "injection_rate_per_s",
    "time_s",
    "macro_high_energy_electrons",
    "macro_high_energy_electrons_ge_1MeV",
    "active_electron_macro_particles",
    "macro_photons",
    "macro_photons_ge_1keV",
    "active_photon_macro_particles",
    "macro_electrons_crossed_acceleration_end",
    "active_positron_macro_particles",
]
OUTPUT_PACKAGE_FILES = [
    "time_series.csv",
    "density_profile.csv",
    "field_profile.csv",
    "summary.json",
    "field_collapse_metrics.json",
    "macro_particle_counts.csv",
    "low_energy_density_lt_1keV.npz",
]
FINAL_SURFACE_ADAPTER_CONTRACT_STATUS = (
    "adapter_contract_only_not_callable_until_final_binding"
)
FINAL_BOUND_SURFACE_ADAPTER_SPECS = [
    {
        "task_id": "bind_weighted_seed_schedule_to_final_particle_arrays",
        "surface_id": "warpx_particle_array_injection",
        "adapter_symbol": "final_particle_array_injection_adapter_contract",
        "required_inputs": [
            "fixed_weighted_seed_schedule_csv",
            "case_contract_fixed_source",
            "native_warpx_electron_species",
        ],
        "final_runtime_evidence": [
            "native_particle_count_after_full_schedule_injection",
            "native_weight_sum_after_full_schedule_injection",
            "case_macro_pair_metadata_readback",
        ],
    },
    {
        "task_id": "bind_final_particle_push_state_readback",
        "surface_id": "warpx_particle_push_state_readback",
        "adapter_symbol": "final_particle_push_readback_adapter_contract",
        "required_inputs": [
            "native_warpx_electron_species",
            "final_warpx_time_step",
            "macro_particle_state_components",
        ],
        "final_runtime_evidence": [
            "post_push_position_readback",
            "post_push_momentum_energy_readback",
            "post_push_weight_species_age_generation_readback",
        ],
    },
    {
        "task_id": "bind_weighted_charge_current_deposition_arrays",
        "surface_id": "warpx_charge_current_deposition_arrays",
        "adapter_symbol": "final_charge_current_deposition_adapter_contract",
        "required_inputs": [
            "weighted_electron_macro_particles",
            "native_warpx_charge_density_array",
            "native_warpx_current_density_arrays",
        ],
        "final_runtime_evidence": [
            "weighted_charge_density_array_readback",
            "weighted_current_density_array_readback",
            "deposition_arrays_used_by_field_update",
        ],
    },
    {
        "task_id": "bind_paper_grid_field_read_write_and_feedback",
        "surface_id": "warpx_paper_grid_field_read_write",
        "adapter_symbol": "final_paper_grid_field_feedback_adapter_contract",
        "required_inputs": [
            "paper_domain_low_energy_density_grid",
            "paper_domain_ion_density_grids",
            "paper_domain_conductivity_grid",
            "native_warpx_electric_field_array",
        ],
        "final_runtime_evidence": [
            "finite_acceleration_region_field_relaxation",
            "zero_field_region_preserved",
            "low_energy_density_feedback_applied_to_field_solver_state",
        ],
    },
    {
        "task_id": "bind_final_openpmd_weighted_diagnostic_writer",
        "surface_id": "openpmd_final_diagnostic_writer",
        "adapter_symbol": "final_openpmd_diagnostic_writer_adapter_contract",
        "required_inputs": [
            "weighted_particle_species_state",
            "paper_grid_field_density_state",
            "final_solver_provenance_context",
        ],
        "final_runtime_evidence": [
            "openpmd_weighted_particle_records",
            "openpmd_paper_grid_field_density_records",
            "validator_required_output_files",
        ],
    },
    {
        "task_id": "bind_executable_final_particle_grid_driver",
        "surface_id": "final_particle_grid_bound",
        "adapter_symbol": "final_particle_grid_driver_adapter_contract",
        "required_inputs": [
            "all_surface_adapter_contracts",
            "resource_admission_token",
            "serial_final_scan_launch_controller",
        ],
        "final_runtime_evidence": [
            "final_particle_grid_bound_true",
            "ready_final_solver_surface_count_5",
            "unbound_final_solver_surface_count_0",
        ],
    },
]

# Static routing table between the binding work order and this guarded driver.
# These entries are intentionally not final-bound claims; they identify where
# each surface is handled today and what evidence is still needed before launch.
FINAL_BINDING_DRIVER_SURFACE_REGISTRY = [
    {
        "task_id": "bind_weighted_seed_schedule_to_final_particle_arrays",
        "surface_id": "warpx_particle_array_injection",
        "launch_blocker": "final_particle_array_injection_not_bound",
        "driver_surface_status": "routed_through_guarded_pilot_not_final_bound",
        "driver_symbols": [
            "stream_schedule_summary",
            "build_case_dry_run",
            "execute_ram_light_binding_pilot",
            "final_particle_array_injection_adapter_contract",
            "write_final_paper_refusal",
        ],
        "post_clearance_adapter_symbol": (
            "final_particle_array_injection_adapter_contract"
        ),
        "pilot_evidence_keys": [
            "actual_warpx_particle_container_used",
            "particle_count_after_injection",
            "macro_particle_records_injected",
            "metadata_case_macro_pair_readback_ok",
        ],
        "final_acceptance_gate": (
            "real final-paper run consumes each fixed weighted seed schedule "
            "into native WarpX particle arrays with macro weights and per-case "
            "metadata preserved"
        ),
    },
    {
        "task_id": "bind_final_particle_push_state_readback",
        "surface_id": "warpx_particle_push_state_readback",
        "launch_blocker": "final_particle_push_state_readback_not_bound",
        "driver_surface_status": "routed_through_guarded_pilot_not_final_bound",
        "driver_symbols": [
            "execute_ram_light_binding_pilot",
            "final_particle_push_readback_adapter_contract",
            "write_pilot_markdown",
            "write_final_paper_refusal",
        ],
        "post_clearance_adapter_symbol": (
            "final_particle_push_readback_adapter_contract"
        ),
        "pilot_evidence_keys": [
            "particle_count_after_step",
            "weight_sum_after_step",
            "metadata_case_macro_pair_readback_ok",
        ],
        "final_acceptance_gate": (
            "real final-paper run advances weighted macro-particles and reads "
            "back position, momentum/energy, weight, species, age, and "
            "generation fields"
        ),
    },
    {
        "task_id": "bind_weighted_charge_current_deposition_arrays",
        "surface_id": "warpx_charge_current_deposition_arrays",
        "launch_blocker": "final_charge_current_deposition_arrays_not_bound",
        "driver_surface_status": "routed_through_guarded_pilot_not_final_bound",
        "driver_symbols": [
            "execute_ram_light_binding_pilot",
            "final_charge_current_deposition_adapter_contract",
            "write_pilot_markdown",
            "write_final_paper_refusal",
        ],
        "post_clearance_adapter_symbol": (
            "final_charge_current_deposition_adapter_contract"
        ),
        "pilot_evidence_keys": [
            "charge_density_array_read_back",
            "current_arrays_read_back",
            "charge_density_deposition_method",
            "any_current_array_nonzero",
        ],
        "final_acceptance_gate": (
            "real final-paper run deposits weighted charge/current into the "
            "same field-solver arrays used for self-consistent field update"
        ),
    },
    {
        "task_id": "bind_paper_grid_field_read_write_and_feedback",
        "surface_id": "warpx_paper_grid_field_read_write",
        "launch_blocker": "final_paper_grid_field_read_write_not_bound",
        "driver_surface_status": "routed_through_guarded_pilot_not_final_bound",
        "driver_symbols": [
            "execute_ram_light_binding_pilot",
            "final_paper_grid_field_feedback_adapter_contract",
            "write_pilot_markdown",
            "write_final_paper_refusal",
        ],
        "post_clearance_adapter_symbol": (
            "final_paper_grid_field_feedback_adapter_contract"
        ),
        "pilot_evidence_keys": [
            "paper_grid_field_read_write_ready",
            "paper_grid_zero_region_max_abs_field_v_per_m",
            "paper_grid_mean_acceleration_field_fraction",
        ],
        "final_acceptance_gate": (
            "real final-paper run updates paper-domain electric fields from "
            "weighted low-energy density, ion density, conductivity, and "
            "current deposition while preserving the zero-field region"
        ),
    },
    {
        "task_id": "bind_final_openpmd_weighted_diagnostic_writer",
        "surface_id": "openpmd_final_diagnostic_writer",
        "launch_blocker": "openpmd_final_diagnostic_writer_not_bound",
        "driver_surface_status": "routed_through_guarded_pilot_not_final_bound",
        "driver_symbols": [
            "execute_ram_light_binding_pilot",
            "final_openpmd_diagnostic_writer_adapter_contract",
            "write_pilot_markdown",
            "write_final_paper_refusal",
        ],
        "post_clearance_adapter_symbol": (
            "final_openpmd_diagnostic_writer_adapter_contract"
        ),
        "pilot_evidence_keys": [
            "openpmd_readback",
            "openpmd_electron_weight_relative_error",
        ],
        "final_acceptance_gate": (
            "real final-paper run writes openPMD diagnostics containing "
            "weighted high-energy particles, photons, positrons, and paper-grid "
            "field/density arrays required by the final validator"
        ),
    },
    {
        "task_id": "bind_executable_final_particle_grid_driver",
        "surface_id": "final_particle_grid_bound",
        "launch_blocker": "final_particle_grid_not_bound",
        "driver_surface_status": "aggregate_guarded_not_final_bound",
        "driver_symbols": [
            "execute_ram_light_binding_pilot",
            "execute_final_paper_bound_run",
            "final_paper_refusal_case",
            "final_particle_grid_driver_adapter_contract",
            "write_final_paper_refusal",
            "main",
        ],
        "post_clearance_adapter_symbol": (
            "final_particle_grid_driver_adapter_contract"
        ),
        "pilot_evidence_keys": [
            "combined_particle_grid_driver_exercised",
            "driver_execute_path_exercised",
            "final_particle_grid_bound",
        ],
        "final_acceptance_gate": (
            "final_particle_grid_bound is true only after a real final-paper "
            "driver run binds all five surfaces, resource approval exists, "
            "and launch/provenance/manifest gates are satisfied"
        ),
    },
]


def workspace_path(path: Path | str) -> str:
    item = Path(path)
    try:
        return str(item.resolve().relative_to(ROOT))
    except (OSError, ValueError):
        return str(path)


def driver_invocation(case_id: str, execution_mode: str | None = None) -> str:
    command = (
        f"{sys.executable} scripts\\gourbin_pywarpx_final_driver.py --case-id {case_id}"
    )
    if execution_mode:
        command += f" --execute --execution-mode {execution_mode}"
    return command


def guarded_pilot_invocation() -> str:
    return (
        driver_invocation("all", PILOT_EXECUTION_MODE)
        + f" --pilot-rows-per-case {DEFAULT_PILOT_ROWS_PER_CASE}"
    )


def single_case_final_path_pilot_invocation(case_id: str = "rate_2.94e13") -> str:
    return (
        driver_invocation(case_id, SINGLE_CASE_FINAL_PATH_PILOT_EXECUTION_MODE)
        + f" --pilot-rows-per-case {DEFAULT_PILOT_ROWS_PER_CASE}"
        + f" --single-case-radial-cells {DEFAULT_SINGLE_CASE_PILOT_RADIAL_CELLS}"
        + f" --single-case-axial-cells {DEFAULT_SINGLE_CASE_PILOT_AXIAL_CELLS}"
    )


def split_blocker_phases(blockers: list[str]) -> tuple[list[str], list[str]]:
    unique = sorted(set(blockers))
    postrun = [item for item in unique if item in POSTRUN_PROMOTION_BLOCKERS]
    prelaunch = [item for item in unique if item not in POSTRUN_PROMOTION_BLOCKERS]
    return prelaunch, postrun


def final_bound_surface_adapter_record(task_id: str) -> dict[str, Any]:
    for spec in FINAL_BOUND_SURFACE_ADAPTER_SPECS:
        if spec["task_id"] == task_id:
            return {
                "task_id": spec["task_id"],
                "surface_id": spec["surface_id"],
                "adapter_symbol": spec["adapter_symbol"],
                "adapter_contract_ready": True,
                "adapter_callable_now": False,
                "current_status": FINAL_SURFACE_ADAPTER_CONTRACT_STATUS,
                "contract_is_execution": False,
                "contract_attempts_execution": False,
                "requires_prelaunch_clearance": True,
                "requires_resource_admission": True,
                "requires_final_particle_grid_bound_before_dispatch": False,
                "requires_final_binding_evidence_after_dispatch": True,
                "would_start_warpx_now": False,
                "would_allocate_simulation_arrays_now": False,
                "would_write_final_solver_provenance_now": False,
                "would_promote_manifest_now": False,
                "required_inputs": list(spec["required_inputs"]),
                "final_runtime_evidence": list(spec["final_runtime_evidence"]),
            }
    raise KeyError(f"unknown final surface adapter task_id: {task_id}")


def final_bound_surface_adapter_records() -> list[dict[str, Any]]:
    return [
        final_bound_surface_adapter_record(str(spec["task_id"]))
        for spec in FINAL_BOUND_SURFACE_ADAPTER_SPECS
    ]


def final_bound_surface_adapter_function_map() -> dict[str, Any]:
    return {
        "final_particle_array_injection_adapter_contract": (
            final_particle_array_injection_adapter_contract
        ),
        "final_particle_push_readback_adapter_contract": (
            final_particle_push_readback_adapter_contract
        ),
        "final_charge_current_deposition_adapter_contract": (
            final_charge_current_deposition_adapter_contract
        ),
        "final_paper_grid_field_feedback_adapter_contract": (
            final_paper_grid_field_feedback_adapter_contract
        ),
        "final_openpmd_diagnostic_writer_adapter_contract": (
            final_openpmd_diagnostic_writer_adapter_contract
        ),
        "final_particle_grid_driver_adapter_contract": (
            final_particle_grid_driver_adapter_contract
        ),
    }


def final_particle_array_injection_adapter_contract() -> dict[str, Any]:
    return final_bound_surface_adapter_record(
        "bind_weighted_seed_schedule_to_final_particle_arrays"
    )


def final_particle_push_readback_adapter_contract() -> dict[str, Any]:
    return final_bound_surface_adapter_record("bind_final_particle_push_state_readback")


def final_charge_current_deposition_adapter_contract() -> dict[str, Any]:
    return final_bound_surface_adapter_record(
        "bind_weighted_charge_current_deposition_arrays"
    )


def final_paper_grid_field_feedback_adapter_contract() -> dict[str, Any]:
    return final_bound_surface_adapter_record(
        "bind_paper_grid_field_read_write_and_feedback"
    )


def final_openpmd_diagnostic_writer_adapter_contract() -> dict[str, Any]:
    return final_bound_surface_adapter_record(
        "bind_final_openpmd_weighted_diagnostic_writer"
    )


def final_particle_grid_driver_adapter_contract() -> dict[str, Any]:
    return final_bound_surface_adapter_record(
        "bind_executable_final_particle_grid_driver"
    )


def load_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def load_json_if_exists(path: Path) -> dict[str, Any]:
    if not path.exists():
        return {}
    return load_json(path)


def int_value(value: Any, default: int = 0) -> int:
    try:
        return int(value)
    except (TypeError, ValueError):
        return default


def resolve_workspace_path(path_text: str) -> Path:
    path = Path(path_text.replace("\\", "/"))
    if path.is_absolute():
        return path
    return ROOT / path


def probe_pywarpx_environment() -> dict[str, Any]:
    result: dict[str, Any] = {
        "python_executable": sys.executable,
        "python_version": sys.version.split()[0],
        "warpx_executables": {
            name: shutil.which(name) for name in ("warpx", "warpx.2d", "warpx.rz")
        },
        "pywarpx_importable": False,
        "openpmd_api_importable": False,
        "callback_module_importable": False,
        "required_callbacks_present": False,
        "missing_callbacks": REQUIRED_CALLBACKS[:],
        "pywarpx_path": None,
        "callbacks_path": None,
        "openpmd_api_path": None,
    }
    try:
        pywarpx = importlib.import_module("pywarpx")
        result["pywarpx_importable"] = True
        result["pywarpx_path"] = getattr(pywarpx, "__file__", None)
    except Exception as exc:  # pragma: no cover - depends on local env
        result["pywarpx_import_error"] = str(exc)
        return result

    try:
        openpmd_api = importlib.import_module("openpmd_api")
        result["openpmd_api_importable"] = True
        result["openpmd_api_path"] = getattr(openpmd_api, "__file__", None)
    except Exception as exc:  # pragma: no cover - depends on local env
        result["openpmd_api_import_error"] = str(exc)

    try:
        callbacks = importlib.import_module("pywarpx.callbacks")
        result["callback_module_importable"] = True
        result["callbacks_path"] = getattr(callbacks, "__file__", None)
        missing = [name for name in REQUIRED_CALLBACKS if not hasattr(callbacks, name)]
        result["missing_callbacks"] = missing
        result["required_callbacks_present"] = not missing
    except Exception as exc:  # pragma: no cover - depends on local env
        result["callback_import_error"] = str(exc)
    return result


def stream_schedule_summary(path: Path, case_id: str) -> dict[str, Any]:
    summary: dict[str, Any] = {
        "path": workspace_path(path),
        "exists": path.exists(),
        "required_columns_present": False,
        "row_count": 0,
        "case_id_mismatch_count": 0,
        "weight_sum": 0.0,
        "represented_sum": 0.0,
        "min_time_s": None,
        "max_time_s": None,
        "max_r_m": 0.0,
        "max_z_m": 0.0,
        "max_source_radius_m": 0.0,
        "max_rows_buffered_at_once": 1,
        "errors": [],
    }
    if not path.exists():
        summary["errors"].append("seed schedule file missing")
        return summary

    with path.open("r", newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        fieldnames = set(reader.fieldnames or [])
        missing_columns = sorted(REQUIRED_SCHEDULE_COLUMNS - fieldnames)
        summary["required_columns_present"] = not missing_columns
        if missing_columns:
            summary["errors"].append(f"missing schedule columns: {missing_columns}")
            return summary
        for row in reader:
            summary["row_count"] += 1
            if row.get("case_id") != case_id:
                summary["case_id_mismatch_count"] += 1
            weight = float(row["weight_real_electrons"])
            represented = float(row["represented_real_electrons"])
            time_s = float(row["time_s"])
            r_m = float(row["r_m"])
            z_m = float(row["z_m"])
            source_radius = float(row.get("source_radius_m", "0.0") or 0.0)
            summary["weight_sum"] += weight
            summary["represented_sum"] += represented
            summary["min_time_s"] = (
                time_s
                if summary["min_time_s"] is None
                else min(float(summary["min_time_s"]), time_s)
            )
            summary["max_time_s"] = (
                time_s
                if summary["max_time_s"] is None
                else max(float(summary["max_time_s"]), time_s)
            )
            summary["max_r_m"] = max(float(summary["max_r_m"]), r_m)
            summary["max_z_m"] = max(float(summary["max_z_m"]), z_m)
            summary["max_source_radius_m"] = max(
                float(summary["max_source_radius_m"]), source_radius
            )

    if summary["case_id_mismatch_count"]:
        summary["errors"].append("schedule case_id mismatch")
    return summary


def inspect_template(path: Path) -> dict[str, Any]:
    result = {
        "path": workspace_path(path),
        "exists": path.exists(),
        "declares_rz_geometry": False,
        "declares_weighted_schedule_source": False,
        "declares_external_ez_field": False,
        "direct_warpx_input_executable": False,
        "nonstandard_features": [],
        "errors": [],
    }
    if not path.exists():
        result["errors"].append("WarpX RZ template missing")
        return result
    text = path.read_text(encoding="utf-8")
    result["declares_rz_geometry"] = "geometry.dims = RZ" in text
    result["declares_weighted_schedule_source"] = (
        "injection_style = gourbin_weighted_schedule" in text
    )
    result["declares_external_ez_field"] = "Ez_external_grid_function" in text
    if result["declares_weighted_schedule_source"]:
        result["nonstandard_features"].append("gourbin_weighted_schedule")
    result["direct_warpx_input_executable"] = (
        result["declares_rz_geometry"]
        and result["declares_external_ez_field"]
        and not result["declares_weighted_schedule_source"]
    )
    if not result["declares_rz_geometry"]:
        result["errors"].append("template does not declare RZ geometry")
    if not result["declares_weighted_schedule_source"]:
        result["errors"].append("template does not declare weighted schedule source")
    if not result["declares_external_ez_field"]:
        result["errors"].append("template does not declare external Ez field")
    return result


def select_cases(contract: dict[str, Any], case_id: str) -> list[dict[str, Any]]:
    cases = contract.get("cases", [])
    if case_id == "all":
        return cases
    selected = [case for case in cases if case.get("case_id") == case_id]
    if not selected:
        raise SystemExit(f"case_id {case_id!r} not found in final solver contract")
    return selected


def build_case_dry_run(
    case: dict[str, Any],
    *,
    pywarpx_environment: dict[str, Any],
    output_dir: Path,
) -> dict[str, Any]:
    case_id = str(case["case_id"])
    per_case_contract = load_json(resolve_workspace_path(str(case["contract_path"])))
    fixed_source = per_case_contract.get("fixed_source", {})
    paper_setup = per_case_contract.get("paper_setup", {})
    schedule_path = resolve_workspace_path(str(fixed_source.get("seed_schedule_path", "")))
    template_path = resolve_workspace_path(str(per_case_contract.get("warpx_rz_template_path", "")))
    schedule = stream_schedule_summary(schedule_path, case_id)
    template = inspect_template(template_path)

    expected_rows = int(fixed_source.get("seed_macro_particles", 0) or 0)
    expected_weight = float(fixed_source.get("represented_physical_electrons", 0.0) or 0.0)
    schedule_ready = (
        schedule["exists"]
        and schedule["required_columns_present"]
        and int(schedule["row_count"]) == expected_rows
        and schedule["case_id_mismatch_count"] == 0
        and abs(float(schedule["represented_sum"]) - expected_weight)
        <= max(1.0, expected_weight) * 2.0e-12
        and float(schedule["max_source_radius_m"])
        <= float(paper_setup.get("seed_radius_m", 0.0) or 0.0)
    )
    template_ready = (
        template["exists"]
        and template["declares_rz_geometry"]
        and template["declares_weighted_schedule_source"]
        and template["declares_external_ez_field"]
    )
    pywarpx_ready = (
        pywarpx_environment.get("pywarpx_importable") is True
        and pywarpx_environment.get("openpmd_api_importable") is True
        and pywarpx_environment.get("required_callbacks_present") is True
    )
    status = (
        "dry_run_ready_not_executable_final_run"
        if schedule_ready and template_ready and pywarpx_ready
        else "dry_run_incomplete"
    )
    payload = {
        "case_id": case_id,
        "status": status,
        "scope": "dry_run_only_not_paper_promotion",
        "pywarpx_driver": "scripts/gourbin_pywarpx_final_driver.py",
        "contract_path": case["contract_path"],
        "schedule": schedule,
        "warpx_rz_template": template,
        "paper_setup": paper_setup,
        "operator_steps": per_case_contract.get("operator_steps", []),
        "macro_particle_cap_policy": per_case_contract.get(
            "macro_particle_cap_policy", {}
        ),
        "pywarpx_runtime_callbacks_required": REQUIRED_CALLBACKS,
        "pywarpx_python_executable": sys.executable,
        "final_runtime_hooks_reference_ready_not_executable": (
            FINAL_RUNTIME_HOOKS_REFERENCE_READY_NOT_EXECUTABLE
        ),
        "guarded_pilot_execute_command": guarded_pilot_invocation(),
        "final_paper_execute_guard_command": driver_invocation(
            case_id, FINAL_PAPER_EXECUTION_MODE
        ),
        "final_paper_execute_command_current_status": (
            "guard_refuses_prerequisites_missing_expected"
        ),
        "dry_run_checks": {
            "schedule_ready": schedule_ready,
            "template_ready": template_ready,
            "pywarpx_callback_surface_ready": pywarpx_ready,
            "direct_warpx_input_executable": template["direct_warpx_input_executable"],
            "single_real_electron_records_used": False,
            "source_rows_streamed_not_expanded": True,
        },
    }
    case_dir = output_dir / "cases" / case_id
    case_dir.mkdir(parents=True, exist_ok=True)
    dry_run_path = case_dir / "pywarpx_final_driver_dry_run.json"
    dry_run_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    payload["dry_run_path"] = workspace_path(dry_run_path)
    return payload


def pilot_summary_path(output_dir: Path) -> Path:
    return (
        output_dir
        / PILOT_EXECUTION_MODE
        / "final_driver_ram_light_binding_pilot_summary.json"
    )


def load_guarded_pilot_summary(output_dir: Path) -> dict[str, Any]:
    path = pilot_summary_path(output_dir)
    if not path.exists():
        return {}
    return load_json(path)


def single_case_final_path_pilot_dir(output_dir: Path) -> Path:
    return output_dir / SINGLE_CASE_FINAL_PATH_PILOT_EXECUTION_MODE


def single_case_final_path_pilot_summary_path(output_dir: Path) -> Path:
    return (
        single_case_final_path_pilot_dir(output_dir)
        / "single_case_paper_final_path_pilot_summary.json"
    )


def load_single_case_final_path_pilot_summary(output_dir: Path) -> dict[str, Any]:
    path = single_case_final_path_pilot_summary_path(output_dir)
    if not path.exists():
        return {}
    return load_json(path)


def output_package_rehearsal_dir(output_dir: Path) -> Path:
    return output_dir / PILOT_EXECUTION_MODE / "final_driver_output_package_rehearsal"


def output_package_rehearsal_summary_path(output_dir: Path) -> Path:
    return output_package_rehearsal_dir(output_dir) / (
        "final_driver_output_package_rehearsal_summary.json"
    )


def full_schedule_output_package_rehearsal_dir(output_dir: Path) -> Path:
    return (
        output_dir
        / PILOT_EXECUTION_MODE
        / "final_driver_full_schedule_output_package_rehearsal"
    )


def full_schedule_output_package_rehearsal_summary_path(output_dir: Path) -> Path:
    return full_schedule_output_package_rehearsal_dir(output_dir) / (
        "final_driver_full_schedule_output_package_rehearsal_summary.json"
    )


def rate_from_case_id(case_id: str) -> float:
    return float(case_id.removeprefix("rate_"))


def write_rows_csv(path: Path, rows: list[dict[str, Any]], columns: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def write_output_package_rehearsal_markdown(
    path: Path, summary: dict[str, Any]
) -> None:
    lines = [
        "# Final Driver Output Package Rehearsal",
        "",
        "Generated by `scripts/gourbin_pywarpx_final_driver.py --execute`.",
        "",
        "This is a RAM-light schema rehearsal from sampled pilot state. It is not",
        "a final paper run, does not validate a final result, does not write final",
        "solver provenance, and does not promote any output.",
        "",
        f"- Status: `{summary['status']}`.",
        f"- Case count: `{summary['case_count']}`.",
        f"- Ready case count: `{summary['ready_case_count']}`.",
        f"- Sampled schedule only: `{summary['sampled_schedule_only']}`.",
        f"- Final run validated: `{summary['final_run_validated']}`.",
        f"- Launch allowed: `{summary['launch_allowed']}`.",
        "",
        "## Cases",
        "",
        "| Case | Status | Files | Sampled Rows | Package Dir |",
        "| --- | --- | ---: | ---: | --- |",
    ]
    for case in summary["cases"]:
        lines.append(
            f"| `{case['case_id']}` | `{case['status']}` | "
            f"`{case['required_file_count']}` | "
            f"`{case['sampled_schedule_rows']}` | `{case['package_dir']}` |"
        )
    if summary["validation_errors"]:
        lines.extend(["", "## Validation Errors", ""])
        lines.extend(f"- `{error}`" for error in summary["validation_errors"])
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_full_schedule_output_package_rehearsal_markdown(
    path: Path, summary: dict[str, Any]
) -> None:
    lines = [
        "# Final Driver Full-Schedule Output Package Rehearsal",
        "",
        "Generated by `scripts/gourbin_pywarpx_final_driver.py --execute`.",
        "",
        "This is a RAM-light bookkeeping and schema rehearsal. It consumes the",
        "full fixed seed-schedule row counts for each case and writes",
        "validator-shaped artifacts, but its physics fields are derived from the",
        "sampled pilot arrays. It is not a final paper run, does not validate a",
        "final result, does not write final solver provenance, and does not",
        "promote any output.",
        "",
        f"- Status: `{summary['status']}`.",
        f"- Case count: `{summary['case_count']}`.",
        f"- Ready case count: `{summary['ready_case_count']}`.",
        f"- Full schedule bookkeeping: `{summary['full_schedule_bookkeeping_rehearsal']}`.",
        f"- Physics values are schema rehearsal: `{summary['physics_values_are_schema_rehearsal']}`.",
        f"- Final run validated: `{summary['final_run_validated']}`.",
        f"- Launch allowed: `{summary['launch_allowed']}`.",
        "",
        "## Cases",
        "",
        "| Case | Status | Files | Schedule Rows | Remaining Rows | Package Dir |",
        "| --- | --- | ---: | ---: | ---: | --- |",
    ]
    for case in summary["cases"]:
        lines.append(
            f"| `{case['case_id']}` | `{case['status']}` | "
            f"`{case['required_file_count']}` | "
            f"`{case['seed_schedule_row_count']}` | "
            f"`{case['seed_schedule_remaining_macro_particles']}` | "
            f"`{case['package_dir']}` |"
        )
    if summary["validation_errors"]:
        lines.extend(["", "## Validation Errors", ""])
        lines.extend(f"- `{error}`" for error in summary["validation_errors"])
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_pilot_output_package_rehearsal(
    pilot_payload: dict[str, Any], pilot_dir: Path
) -> dict[str, Any]:
    import numpy as np

    package_dir = pilot_dir / "final_driver_output_package_rehearsal"
    package_dir.mkdir(parents=True, exist_ok=True)
    fields_path = resolve_workspace_path(str(pilot_payload["paper_grid_fields_npz_path"]))
    with np.load(fields_path) as data:
        fields = {key: data[key].copy() for key in data.files}

    base_density = fields["low_energy_electron_density_m3"]
    base_positive = fields["positive_ion_density_m3"]
    base_negative = fields["negative_ion_density_m3"]
    conductivity = fields["conductivity_s_per_m"]
    cell_volume = fields["cell_volume_m3"]
    ez = fields["ez_v_per_m"]
    z_values = fields["z_centers_m"]
    field_fraction = ez / 4.0e5
    total_weight = max(float(pilot_payload.get("expected_weight_sum", 0.0) or 0.0), 1.0)
    dt_s = float(pilot_payload.get("native_domain", {}).get("const_dt_s", 1.0e-12))
    step_count = int(pilot_payload.get("particle_push_steps", 1) or 1)
    time_s = dt_s * step_count
    cases_out: list[dict[str, Any]] = []
    validation_errors: list[str] = []

    for case in pilot_payload.get("cases", []):
        case_id = str(case["case_id"])
        rate = rate_from_case_id(case_id)
        case_dir = package_dir / "cases" / case_id
        case_dir.mkdir(parents=True, exist_ok=True)
        schedule_path = resolve_workspace_path(str(case["seed_schedule_path"]))
        schedule = stream_schedule_summary(schedule_path, case_id)
        sampled_rows = int(case.get("sampled_schedule_rows", 0) or 0)
        expected_rows = int(schedule.get("row_count", 0) or 0)
        represented_total = float(schedule.get("represented_sum", 0.0) or 0.0)
        sampled_weight = float(case.get("expected_weight_sum", 0.0) or 0.0)
        remaining_rows = max(expected_rows - sampled_rows, 0)
        scale = sampled_weight / total_weight
        density = base_density * scale
        positive = base_positive * scale
        negative = base_negative * scale
        case_conductivity = conductivity * scale
        max_density = float(np.max(density))
        mean_field_fraction = float(np.mean(field_fraction))
        min_field_fraction = float(np.min(field_fraction))
        fraction_below_50 = float(np.mean(field_fraction < 0.5))

        time_rows = [
            {
                "injection_rate_per_s": rate,
                "seed_source_mode": "schedule",
                "seed_schedule_path": workspace_path(schedule_path),
                "seed_schedule_emitted_macro_particles": 0,
                "seed_schedule_remaining_macro_particles": expected_rows,
                "step": 0,
                "time_s": 0.0,
                "injected_physical_electrons": 0.0,
                "weighted_high_energy_electrons_ge_1MeV": 0.0,
                "macro_high_energy_electrons": 0,
                "weighted_photons_ge_1keV": 0.0,
                "macro_photons": 0,
                "weighted_electrons_crossed_acceleration_end": 0.0,
                "macro_electrons_crossed_acceleration_end": 0,
                "interval_weighted_electron_flux_crossed_acceleration_end_m2_s": 0.0,
                "max_low_energy_density_m3": 0.0,
                "mean_acceleration_field_fraction": 1.0,
                "min_acceleration_field_fraction": 1.0,
                "fraction_acceleration_cells_below_50pct_field": 0.0,
            },
            {
                "injection_rate_per_s": rate,
                "seed_source_mode": "schedule",
                "seed_schedule_path": workspace_path(schedule_path),
                "seed_schedule_emitted_macro_particles": sampled_rows,
                "seed_schedule_remaining_macro_particles": remaining_rows,
                "step": step_count,
                "time_s": time_s,
                "injected_physical_electrons": sampled_weight,
                "weighted_high_energy_electrons_ge_1MeV": sampled_weight,
                "macro_high_energy_electrons": sampled_rows,
                "weighted_photons_ge_1keV": 0.0,
                "macro_photons": 0,
                "weighted_electrons_crossed_acceleration_end": 0.0,
                "macro_electrons_crossed_acceleration_end": 0,
                "interval_weighted_electron_flux_crossed_acceleration_end_m2_s": 0.0,
                "max_low_energy_density_m3": max_density,
                "mean_acceleration_field_fraction": mean_field_fraction,
                "min_acceleration_field_fraction": min_field_fraction,
                "fraction_acceleration_cells_below_50pct_field": fraction_below_50,
            },
        ]
        write_rows_csv(case_dir / "time_series.csv", time_rows, TIME_SERIES_COLUMNS)

        density_rows: list[dict[str, Any]] = []
        field_rows: list[dict[str, Any]] = []
        for iz, z_m in enumerate(z_values):
            volume = cell_volume[:, iz]
            volume_sum = float(np.sum(volume))
            density_slice = density[:, iz]
            positive_slice = positive[:, iz]
            negative_slice = negative[:, iz]
            field_slice = field_fraction[:, iz]
            density_rows.append(
                {
                    "injection_rate_per_s": rate,
                    "z_m": float(z_m),
                    "max_low_energy_density_m3": float(np.max(density_slice)),
                    "volume_mean_low_energy_density_m3": float(
                        np.sum(density_slice * volume) / volume_sum
                    ),
                    "max_positive_ion_density_m3": float(np.max(positive_slice)),
                    "volume_mean_positive_ion_density_m3": float(
                        np.sum(positive_slice * volume) / volume_sum
                    ),
                    "max_negative_ion_density_m3": float(np.max(negative_slice)),
                    "volume_mean_negative_ion_density_m3": float(
                        np.sum(negative_slice * volume) / volume_sum
                    ),
                    "volume_mean_net_low_energy_charge_density_m3": float(
                        np.sum(
                            (
                                positive_slice
                                - negative_slice
                                - density_slice
                            )
                            * volume
                        )
                        / volume_sum
                    ),
                    "mean_field_fraction": float(np.mean(field_slice)),
                }
            )
            field_rows.append(
                {
                    "injection_rate_per_s": rate,
                    "z_m": float(z_m),
                    "min_field_fraction": float(np.min(field_slice)),
                    "mean_field_fraction": float(np.mean(field_slice)),
                }
            )
        write_rows_csv(case_dir / "density_profile.csv", density_rows, DENSITY_PROFILE_COLUMNS)
        write_rows_csv(case_dir / "field_profile.csv", field_rows, FIELD_PROFILE_COLUMNS)
        macro_rows = [
            {
                "injection_rate_per_s": rate,
                "time_s": row["time_s"],
                "macro_high_energy_electrons": row["macro_high_energy_electrons"],
                "macro_high_energy_electrons_ge_1MeV": row[
                    "macro_high_energy_electrons"
                ],
                "active_electron_macro_particles": row["macro_high_energy_electrons"],
                "macro_photons": row["macro_photons"],
                "macro_photons_ge_1keV": row["macro_photons"],
                "active_photon_macro_particles": row["macro_photons"],
                "macro_electrons_crossed_acceleration_end": row[
                    "macro_electrons_crossed_acceleration_end"
                ],
                "active_positron_macro_particles": 0,
            }
            for row in time_rows
        ]
        write_rows_csv(case_dir / "macro_particle_counts.csv", macro_rows, MACRO_COUNT_COLUMNS)
        np.savez_compressed(
            case_dir / "low_energy_density_lt_1keV.npz",
            low_energy_electron_density_m3=density,
            positive_ion_density_m3=positive,
            negative_ion_density_m3=negative,
            conductivity_s_per_m=case_conductivity,
            field_fraction=field_fraction,
            z_m=z_values,
            sampled_schedule_only=True,
        )
        case_summary = {
            "status": "final_driver_output_package_rehearsal_ready_not_final_run",
            "scope": (
                "final_driver_output_package_rehearsal_only_not_final_solver_run_"
                "not_paper_promotion"
            ),
            "injection_rate_per_s": rate,
            "seed_source_mode": "schedule",
            "seed_schedule_path": workspace_path(schedule_path),
            "seed_schedule_row_count": expected_rows,
            "seed_schedule_emitted_macro_particles": sampled_rows,
            "seed_schedule_remaining_macro_particles": remaining_rows,
            "seed_schedule_expected_physical_electrons": represented_total,
            "injected_physical_electrons": sampled_weight,
            "seed_weight": sampled_weight / float(max(sampled_rows, 1)),
            "low_energy_cutoff_eV": 1000.0,
            "weighted_high_energy_electrons_ge_1MeV": sampled_weight,
            "macro_high_energy_electrons": sampled_rows,
            "weighted_photons_ge_1keV": 0.0,
            "macro_photons": 0,
            "photon_mean_energy_eV_weighted": 0.0,
            "max_low_energy_density_m3": max_density,
            "mean_acceleration_field_fraction": mean_field_fraction,
            "min_acceleration_field_fraction": min_field_fraction,
            "fraction_acceleration_cells_below_50pct_field": fraction_below_50,
            "weighted_electrons_crossed_acceleration_end": 0.0,
            "macro_electrons_crossed_acceleration_end": 0,
            "interval_weighted_electron_flux_crossed_acceleration_end_m2_s": 0.0,
            "active_electron_macro_particles": sampled_rows,
            "active_photon_macro_particles": 0,
            "sampled_schedule_only": True,
            "final_run_validated": False,
            "launch_allowed": False,
        }
        (case_dir / "summary.json").write_text(
            json.dumps(case_summary, indent=2) + "\n", encoding="utf-8"
        )
        field_collapse = {
            "mean_acceleration_field_fraction": mean_field_fraction,
            "min_acceleration_field_fraction": min_field_fraction,
            "fraction_acceleration_cells_below_50pct_field": fraction_below_50,
            "time_mean_field_below_50pct_s": None,
            "time_max_low_energy_density_ge_1e14_s": None,
        }
        (case_dir / "field_collapse_metrics.json").write_text(
            json.dumps(field_collapse, indent=2) + "\n", encoding="utf-8"
        )
        missing_files = [
            name for name in OUTPUT_PACKAGE_FILES if not (case_dir / name).exists()
        ]
        if missing_files:
            validation_errors.append(f"{case_id}: missing files {missing_files}")
        cases_out.append(
            {
                "case_id": case_id,
                "status": (
                    "final_driver_output_package_rehearsal_ready_not_final_run"
                    if not missing_files
                    else "final_driver_output_package_rehearsal_failed"
                ),
                "package_dir": workspace_path(case_dir),
                "required_file_count": len(OUTPUT_PACKAGE_FILES),
                "required_files": {
                    name: workspace_path(case_dir / name)
                    for name in OUTPUT_PACKAGE_FILES
                },
                "required_files_present": not missing_files,
                "sampled_schedule_rows": sampled_rows,
                "seed_schedule_row_count": expected_rows,
                "seed_schedule_remaining_macro_particles": remaining_rows,
                "injected_physical_electrons": sampled_weight,
                "sampled_schedule_only": True,
                "final_run_validated": False,
                "launch_allowed": False,
            }
        )

    ready_case_count = sum(
        1
        for case in cases_out
        if case["status"] == "final_driver_output_package_rehearsal_ready_not_final_run"
    )
    ready = (
        ready_case_count == len(cases_out) == 9
        and not validation_errors
        and pilot_payload.get("final_particle_grid_bound") is False
        and pilot_payload.get("final_run_validated") is False
        and pilot_payload.get("launch_allowed") is False
    )
    summary = {
        "description": "Validator-shaped output package rehearsal from the final-driver RAM-light pilot.",
        "generated_by": "scripts/gourbin_pywarpx_final_driver.py",
        "status": (
            OUTPUT_PACKAGE_REHEARSAL_STATUS
            if ready
            else OUTPUT_PACKAGE_REHEARSAL_FAILED_STATUS
        ),
        "scope": (
            "final_driver_output_package_rehearsal_only_not_final_solver_run_"
            "not_paper_promotion"
        ),
        "pilot_summary_path": workspace_path(
            pilot_dir / "final_driver_ram_light_binding_pilot_summary.json"
        ),
        "case_count": len(cases_out),
        "ready_case_count": ready_case_count,
        "required_file_count_per_case": len(OUTPUT_PACKAGE_FILES),
        "total_required_file_count": len(OUTPUT_PACKAGE_FILES) * len(cases_out),
        "validation_error_count": len(validation_errors),
        "validation_errors": validation_errors,
        "sampled_schedule_only": True,
        "pilot_rows_per_case": pilot_payload.get("pilot_rows_per_case", "missing"),
        "single_real_electron_records_used": False,
        "final_particle_grid_bound": False,
        "final_run_validated": False,
        "launch_allowed": False,
        "would_write_final_solver_provenance": False,
        "would_promote_manifest": False,
        "cases": cases_out,
    }
    summary_path = package_dir / "final_driver_output_package_rehearsal_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    write_rows_csv(
        package_dir / "final_driver_output_package_rehearsal_cases.csv",
        cases_out,
        [
            "case_id",
            "status",
            "package_dir",
            "required_file_count",
            "required_files_present",
            "sampled_schedule_rows",
            "seed_schedule_row_count",
            "seed_schedule_remaining_macro_particles",
            "injected_physical_electrons",
            "sampled_schedule_only",
            "final_run_validated",
            "launch_allowed",
        ],
    )
    write_output_package_rehearsal_markdown(
        package_dir / "final_driver_output_package_rehearsal_summary.md", summary
    )
    return summary


def write_full_schedule_output_package_rehearsal(
    pilot_payload: dict[str, Any], pilot_dir: Path
) -> dict[str, Any]:
    import numpy as np

    package_dir = pilot_dir / "final_driver_full_schedule_output_package_rehearsal"
    package_dir.mkdir(parents=True, exist_ok=True)
    fields_path = resolve_workspace_path(str(pilot_payload["paper_grid_fields_npz_path"]))
    with np.load(fields_path) as data:
        fields = {key: data[key].copy() for key in data.files}

    base_density = fields["low_energy_electron_density_m3"]
    base_positive = fields["positive_ion_density_m3"]
    base_negative = fields["negative_ion_density_m3"]
    conductivity = fields["conductivity_s_per_m"]
    cell_volume = fields["cell_volume_m3"]
    ez = fields["ez_v_per_m"]
    z_values = fields["z_centers_m"]
    field_fraction = ez / 4.0e5
    cases_with_schedules: list[tuple[dict[str, Any], dict[str, Any], Path]] = []
    for case in pilot_payload.get("cases", []):
        case_id = str(case["case_id"])
        schedule_path = resolve_workspace_path(str(case["seed_schedule_path"]))
        schedule = stream_schedule_summary(schedule_path, case_id)
        cases_with_schedules.append((case, schedule, schedule_path))
    represented_total_all_cases = max(
        sum(float(schedule.get("represented_sum", 0.0) or 0.0) for _, schedule, _ in cases_with_schedules),
        1.0,
    )
    step_count = int(pilot_payload.get("particle_push_steps", 1) or 1)
    cases_out: list[dict[str, Any]] = []
    validation_errors: list[str] = []

    for case, schedule, schedule_path in cases_with_schedules:
        case_id = str(case["case_id"])
        rate = rate_from_case_id(case_id)
        case_dir = package_dir / "cases" / case_id
        case_dir.mkdir(parents=True, exist_ok=True)
        sampled_rows = int(case.get("sampled_schedule_rows", 0) or 0)
        expected_rows = int(schedule.get("row_count", 0) or 0)
        represented_total = float(schedule.get("represented_sum", 0.0) or 0.0)
        seed_weight = represented_total / float(max(expected_rows, 1))
        time_s = float(schedule.get("max_time_s", 0.0) or 0.0)
        scale = represented_total / represented_total_all_cases
        density = base_density * scale
        positive = base_positive * scale
        negative = base_negative * scale
        case_conductivity = conductivity * scale
        max_density = float(np.max(density))
        mean_field_fraction = float(np.mean(field_fraction))
        min_field_fraction = float(np.min(field_fraction))
        fraction_below_50 = float(np.mean(field_fraction < 0.5))

        time_rows = [
            {
                "injection_rate_per_s": rate,
                "seed_source_mode": "schedule",
                "seed_schedule_path": workspace_path(schedule_path),
                "seed_schedule_emitted_macro_particles": 0,
                "seed_schedule_remaining_macro_particles": expected_rows,
                "step": 0,
                "time_s": 0.0,
                "injected_physical_electrons": 0.0,
                "weighted_high_energy_electrons_ge_1MeV": 0.0,
                "macro_high_energy_electrons": 0,
                "weighted_photons_ge_1keV": 0.0,
                "macro_photons": 0,
                "weighted_electrons_crossed_acceleration_end": 0.0,
                "macro_electrons_crossed_acceleration_end": 0,
                "interval_weighted_electron_flux_crossed_acceleration_end_m2_s": 0.0,
                "max_low_energy_density_m3": 0.0,
                "mean_acceleration_field_fraction": 1.0,
                "min_acceleration_field_fraction": 1.0,
                "fraction_acceleration_cells_below_50pct_field": 0.0,
            },
            {
                "injection_rate_per_s": rate,
                "seed_source_mode": "schedule",
                "seed_schedule_path": workspace_path(schedule_path),
                "seed_schedule_emitted_macro_particles": expected_rows,
                "seed_schedule_remaining_macro_particles": 0,
                "step": step_count,
                "time_s": time_s,
                "injected_physical_electrons": represented_total,
                "weighted_high_energy_electrons_ge_1MeV": represented_total,
                "macro_high_energy_electrons": expected_rows,
                "weighted_photons_ge_1keV": 0.0,
                "macro_photons": 0,
                "weighted_electrons_crossed_acceleration_end": 0.0,
                "macro_electrons_crossed_acceleration_end": 0,
                "interval_weighted_electron_flux_crossed_acceleration_end_m2_s": 0.0,
                "max_low_energy_density_m3": max_density,
                "mean_acceleration_field_fraction": mean_field_fraction,
                "min_acceleration_field_fraction": min_field_fraction,
                "fraction_acceleration_cells_below_50pct_field": fraction_below_50,
            },
        ]
        write_rows_csv(case_dir / "time_series.csv", time_rows, TIME_SERIES_COLUMNS)

        density_rows: list[dict[str, Any]] = []
        field_rows: list[dict[str, Any]] = []
        for iz, z_m in enumerate(z_values):
            volume = cell_volume[:, iz]
            volume_sum = float(np.sum(volume))
            density_slice = density[:, iz]
            positive_slice = positive[:, iz]
            negative_slice = negative[:, iz]
            field_slice = field_fraction[:, iz]
            density_rows.append(
                {
                    "injection_rate_per_s": rate,
                    "z_m": float(z_m),
                    "max_low_energy_density_m3": float(np.max(density_slice)),
                    "volume_mean_low_energy_density_m3": float(
                        np.sum(density_slice * volume) / volume_sum
                    ),
                    "max_positive_ion_density_m3": float(np.max(positive_slice)),
                    "volume_mean_positive_ion_density_m3": float(
                        np.sum(positive_slice * volume) / volume_sum
                    ),
                    "max_negative_ion_density_m3": float(np.max(negative_slice)),
                    "volume_mean_negative_ion_density_m3": float(
                        np.sum(negative_slice * volume) / volume_sum
                    ),
                    "volume_mean_net_low_energy_charge_density_m3": float(
                        np.sum((positive_slice - negative_slice - density_slice) * volume)
                        / volume_sum
                    ),
                    "mean_field_fraction": float(np.mean(field_slice)),
                }
            )
            field_rows.append(
                {
                    "injection_rate_per_s": rate,
                    "z_m": float(z_m),
                    "min_field_fraction": float(np.min(field_slice)),
                    "mean_field_fraction": float(np.mean(field_slice)),
                }
            )
        write_rows_csv(case_dir / "density_profile.csv", density_rows, DENSITY_PROFILE_COLUMNS)
        write_rows_csv(case_dir / "field_profile.csv", field_rows, FIELD_PROFILE_COLUMNS)
        macro_rows = [
            {
                "injection_rate_per_s": rate,
                "time_s": row["time_s"],
                "macro_high_energy_electrons": row["macro_high_energy_electrons"],
                "macro_high_energy_electrons_ge_1MeV": row[
                    "macro_high_energy_electrons"
                ],
                "active_electron_macro_particles": row["macro_high_energy_electrons"],
                "macro_photons": row["macro_photons"],
                "macro_photons_ge_1keV": row["macro_photons"],
                "active_photon_macro_particles": row["macro_photons"],
                "macro_electrons_crossed_acceleration_end": row[
                    "macro_electrons_crossed_acceleration_end"
                ],
                "active_positron_macro_particles": 0,
            }
            for row in time_rows
        ]
        write_rows_csv(case_dir / "macro_particle_counts.csv", macro_rows, MACRO_COUNT_COLUMNS)
        np.savez_compressed(
            case_dir / "low_energy_density_lt_1keV.npz",
            low_energy_electron_density_m3=density,
            positive_ion_density_m3=positive,
            negative_ion_density_m3=negative,
            conductivity_s_per_m=case_conductivity,
            field_fraction=field_fraction,
            z_m=z_values,
            sampled_schedule_only=False,
            full_schedule_bookkeeping_rehearsal=True,
            physics_values_are_schema_rehearsal=True,
        )
        case_summary = {
            "status": "final_driver_full_schedule_output_package_rehearsal_ready_not_final_run",
            "scope": (
                "final_driver_full_schedule_output_package_rehearsal_only_"
                "not_final_solver_run_not_paper_promotion"
            ),
            "injection_rate_per_s": rate,
            "seed_source_mode": "schedule",
            "seed_schedule_path": workspace_path(schedule_path),
            "seed_schedule_row_count": expected_rows,
            "seed_schedule_emitted_macro_particles": expected_rows,
            "seed_schedule_remaining_macro_particles": 0,
            "seed_schedule_expected_physical_electrons": represented_total,
            "injected_physical_electrons": represented_total,
            "seed_weight": seed_weight,
            "low_energy_cutoff_eV": 1000.0,
            "weighted_high_energy_electrons_ge_1MeV": represented_total,
            "macro_high_energy_electrons": expected_rows,
            "weighted_photons_ge_1keV": 0.0,
            "macro_photons": 0,
            "photon_mean_energy_eV_weighted": 0.0,
            "max_low_energy_density_m3": max_density,
            "mean_acceleration_field_fraction": mean_field_fraction,
            "min_acceleration_field_fraction": min_field_fraction,
            "fraction_acceleration_cells_below_50pct_field": fraction_below_50,
            "weighted_electrons_crossed_acceleration_end": 0.0,
            "macro_electrons_crossed_acceleration_end": 0,
            "interval_weighted_electron_flux_crossed_acceleration_end_m2_s": 0.0,
            "active_electron_macro_particles": expected_rows,
            "active_photon_macro_particles": 0,
            "sampled_schedule_only": False,
            "full_schedule_bookkeeping_rehearsal": True,
            "simulated_from_sampled_pilot_fields": True,
            "physics_values_are_schema_rehearsal": True,
            "final_particle_grid_bound": False,
            "final_run_validated": False,
            "launch_allowed": False,
        }
        (case_dir / "summary.json").write_text(
            json.dumps(case_summary, indent=2) + "\n", encoding="utf-8"
        )
        field_collapse = {
            "mean_acceleration_field_fraction": mean_field_fraction,
            "min_acceleration_field_fraction": min_field_fraction,
            "fraction_acceleration_cells_below_50pct_field": fraction_below_50,
            "time_mean_field_below_50pct_s": None,
            "time_max_low_energy_density_ge_1e14_s": None,
            "full_schedule_bookkeeping_rehearsal": True,
            "physics_values_are_schema_rehearsal": True,
        }
        (case_dir / "field_collapse_metrics.json").write_text(
            json.dumps(field_collapse, indent=2) + "\n", encoding="utf-8"
        )
        missing_files = [
            name for name in OUTPUT_PACKAGE_FILES if not (case_dir / name).exists()
        ]
        if schedule.get("errors"):
            validation_errors.append(f"{case_id}: schedule errors {schedule['errors']}")
        if expected_rows != 10_000:
            validation_errors.append(f"{case_id}: expected 10000 schedule rows, got {expected_rows}")
        if missing_files:
            validation_errors.append(f"{case_id}: missing files {missing_files}")
        cases_out.append(
            {
                "case_id": case_id,
                "status": (
                    "final_driver_full_schedule_output_package_rehearsal_ready_not_final_run"
                    if not missing_files and not schedule.get("errors") and expected_rows == 10_000
                    else "final_driver_full_schedule_output_package_rehearsal_failed"
                ),
                "package_dir": workspace_path(case_dir),
                "required_file_count": len(OUTPUT_PACKAGE_FILES),
                "required_files": {
                    name: workspace_path(case_dir / name)
                    for name in OUTPUT_PACKAGE_FILES
                },
                "required_files_present": not missing_files,
                "sampled_schedule_rows": sampled_rows,
                "seed_schedule_row_count": expected_rows,
                "seed_schedule_emitted_macro_particles": expected_rows,
                "seed_schedule_remaining_macro_particles": 0,
                "seed_schedule_expected_physical_electrons": represented_total,
                "injected_physical_electrons": represented_total,
                "sampled_schedule_only": False,
                "full_schedule_bookkeeping_rehearsal": True,
                "simulated_from_sampled_pilot_fields": True,
                "physics_values_are_schema_rehearsal": True,
                "final_particle_grid_bound": False,
                "final_run_validated": False,
                "launch_allowed": False,
            }
        )

    ready_case_count = sum(
        1
        for case in cases_out
        if case["status"]
        == "final_driver_full_schedule_output_package_rehearsal_ready_not_final_run"
    )
    ready = (
        ready_case_count == len(cases_out) == 9
        and not validation_errors
        and pilot_payload.get("final_particle_grid_bound") is False
        and pilot_payload.get("final_run_validated") is False
        and pilot_payload.get("launch_allowed") is False
    )
    summary = {
        "description": (
            "Validator-shaped full-schedule bookkeeping rehearsal from the "
            "final-driver RAM-light pilot."
        ),
        "generated_by": "scripts/gourbin_pywarpx_final_driver.py",
        "status": (
            FULL_SCHEDULE_OUTPUT_PACKAGE_REHEARSAL_STATUS
            if ready
            else FULL_SCHEDULE_OUTPUT_PACKAGE_REHEARSAL_FAILED_STATUS
        ),
        "scope": (
            "final_driver_full_schedule_output_package_rehearsal_only_"
            "not_final_solver_run_not_paper_promotion"
        ),
        "pilot_summary_path": workspace_path(
            pilot_dir / "final_driver_ram_light_binding_pilot_summary.json"
        ),
        "case_count": len(cases_out),
        "ready_case_count": ready_case_count,
        "required_file_count_per_case": len(OUTPUT_PACKAGE_FILES),
        "total_required_file_count": len(OUTPUT_PACKAGE_FILES) * len(cases_out),
        "validation_error_count": len(validation_errors),
        "validation_errors": validation_errors,
        "sampled_schedule_only": False,
        "full_schedule_bookkeeping_rehearsal": True,
        "simulated_from_sampled_pilot_fields": True,
        "physics_values_are_schema_rehearsal": True,
        "expected_schedule_rows_per_case": 10_000,
        "total_seed_schedule_rows": sum(
            int(case.get("seed_schedule_row_count", 0) or 0) for case in cases_out
        ),
        "pilot_rows_per_case": pilot_payload.get("pilot_rows_per_case", "missing"),
        "single_real_electron_records_used": False,
        "final_particle_grid_bound": False,
        "final_run_validated": False,
        "launch_allowed": False,
        "would_write_final_solver_provenance": False,
        "would_promote_manifest": False,
        "cases": cases_out,
    }
    summary_path = (
        package_dir / "final_driver_full_schedule_output_package_rehearsal_summary.json"
    )
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    write_rows_csv(
        package_dir / "final_driver_full_schedule_output_package_rehearsal_cases.csv",
        cases_out,
        [
            "case_id",
            "status",
            "package_dir",
            "required_file_count",
            "required_files_present",
            "sampled_schedule_rows",
            "seed_schedule_row_count",
            "seed_schedule_emitted_macro_particles",
            "seed_schedule_remaining_macro_particles",
            "injected_physical_electrons",
            "sampled_schedule_only",
            "full_schedule_bookkeeping_rehearsal",
            "physics_values_are_schema_rehearsal",
            "final_run_validated",
            "launch_allowed",
        ],
    )
    write_full_schedule_output_package_rehearsal_markdown(
        package_dir / "final_driver_full_schedule_output_package_rehearsal_summary.md",
        summary,
    )
    return summary


def adapter_contract_smoke_dir(output_dir: Path) -> Path:
    return output_dir / "final_bound_adapter_contract_smoke"


def adapter_contract_smoke_summary_path(output_dir: Path) -> Path:
    return (
        adapter_contract_smoke_dir(output_dir)
        / "final_bound_adapter_contract_smoke_summary.json"
    )


def write_adapter_contract_smoke_csv(
    path: Path, rows: list[dict[str, Any]]
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "task_id",
        "surface_id",
        "adapter_symbol",
        "function_invoked",
        "contract_ready",
        "adapter_callable_now",
        "contract_attempts_execution",
        "would_start_warpx_now",
        "would_allocate_simulation_arrays_now",
        "would_write_final_solver_provenance_now",
        "would_promote_manifest_now",
        "required_input_count",
        "final_runtime_evidence_count",
        "issue_count",
        "issues",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            flat = {name: row.get(name, "") for name in fieldnames}
            flat["issues"] = "; ".join(row.get("issues", []))
            writer.writerow(flat)


def write_adapter_contract_smoke_markdown(
    path: Path, payload: dict[str, Any]
) -> None:
    lines = [
        "# Final Bound Adapter Contract Smoke",
        "",
        "Generated by `scripts/gourbin_pywarpx_final_driver.py`.",
        "",
        "This RAM-safe smoke invokes the final-driver adapter contract",
        "functions. It does not make the adapters launch-callable, does not",
        "start WarpX, does not allocate final arrays, and does not promote any",
        "final binding surface.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Function-invoked count: `{payload['adapter_contract_function_invoked_count']}`.",
        f"- Ready contract count: `{payload['adapter_contract_ready_count']}`.",
        f"- Callable-now count: `{payload['adapter_callable_now_count']}`.",
        f"- Validation errors: `{payload['validation_error_count']}`.",
        f"- Final particle/grid bound: `{payload['final_particle_grid_bound']}`.",
        f"- Launch allowed: `{payload['launch_allowed']}`.",
        "",
        "| Surface | Adapter | Ready | Callable Now | Issues |",
        "| --- | --- | ---: | ---: | --- |",
    ]
    for row in payload["adapter_contracts"]:
        lines.append(
            f"| `{row['surface_id']}` | `{row['adapter_symbol']}` | "
            f"`{row['contract_ready']}` | `{row['adapter_callable_now']}` | "
            f"{'; '.join(row['issues'])} |"
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def adapter_contract_smoke_row(spec: dict[str, Any]) -> dict[str, Any]:
    symbol = str(spec["adapter_symbol"])
    issues: list[str] = []
    function_map = final_bound_surface_adapter_function_map()
    contract: dict[str, Any] = {}
    function_invoked = False
    invocation_error = ""
    function = function_map.get(symbol)
    if function is None:
        issues.append("adapter_function_missing")
    else:
        try:
            contract = function()
            function_invoked = True
        except Exception as exc:  # pragma: no cover - defensive smoke guard
            invocation_error = str(exc)
            issues.append("adapter_function_invocation_failed")

    required_inputs = list(contract.get("required_inputs", []))
    runtime_evidence = list(contract.get("final_runtime_evidence", []))
    checks = [
        (
            contract.get("task_id") == spec.get("task_id"),
            "task_id_mismatch",
        ),
        (
            contract.get("surface_id") == spec.get("surface_id"),
            "surface_id_mismatch",
        ),
        (
            contract.get("adapter_symbol") == symbol,
            "adapter_symbol_mismatch",
        ),
        (
            contract.get("adapter_contract_ready") is True,
            "adapter_contract_not_ready",
        ),
        (
            contract.get("adapter_callable_now") is False,
            "adapter_callable_now_true",
        ),
        (
            contract.get("current_status") == FINAL_SURFACE_ADAPTER_CONTRACT_STATUS,
            "adapter_contract_status_mismatch",
        ),
        (
            contract.get("contract_is_execution") is False,
            "contract_claims_execution",
        ),
        (
            contract.get("contract_attempts_execution") is False,
            "contract_attempts_execution",
        ),
        (
            contract.get("requires_prelaunch_clearance") is True,
            "missing_prelaunch_clearance_requirement",
        ),
        (
            contract.get("requires_resource_admission") is True,
            "missing_resource_admission_requirement",
        ),
        (
            contract.get("requires_final_particle_grid_bound_before_dispatch")
            is False,
            "requires_final_particle_grid_before_dispatch",
        ),
        (
            contract.get("requires_final_binding_evidence_after_dispatch")
            is True,
            "missing_final_binding_evidence_after_dispatch_requirement",
        ),
        (
            contract.get("would_start_warpx_now") is False,
            "would_start_warpx_now_true",
        ),
        (
            contract.get("would_allocate_simulation_arrays_now") is False,
            "would_allocate_simulation_arrays_now_true",
        ),
        (
            contract.get("would_write_final_solver_provenance_now") is False,
            "would_write_final_solver_provenance_now_true",
        ),
        (
            contract.get("would_promote_manifest_now") is False,
            "would_promote_manifest_now_true",
        ),
        (bool(required_inputs), "required_inputs_missing"),
        (bool(runtime_evidence), "final_runtime_evidence_missing"),
    ]
    issues.extend(reason for passed, reason in checks if not passed)
    ready = function_invoked and not issues
    return {
        "task_id": spec.get("task_id"),
        "surface_id": spec.get("surface_id"),
        "adapter_symbol": symbol,
        "function_invoked": function_invoked,
        "invocation_error": invocation_error,
        "contract_ready": ready,
        "adapter_callable_now": contract.get("adapter_callable_now", "missing"),
        "contract_attempts_execution": contract.get(
            "contract_attempts_execution", "missing"
        ),
        "would_start_warpx_now": contract.get("would_start_warpx_now", "missing"),
        "would_allocate_simulation_arrays_now": contract.get(
            "would_allocate_simulation_arrays_now", "missing"
        ),
        "would_write_final_solver_provenance_now": contract.get(
            "would_write_final_solver_provenance_now", "missing"
        ),
        "would_promote_manifest_now": contract.get(
            "would_promote_manifest_now", "missing"
        ),
        "required_input_count": len(required_inputs),
        "final_runtime_evidence_count": len(runtime_evidence),
        "required_inputs": required_inputs,
        "final_runtime_evidence": runtime_evidence,
        "issue_count": len(issues),
        "issues": issues,
        "contract": contract,
    }


def write_adapter_contract_smoke(output_dir: Path) -> dict[str, Any]:
    smoke_dir = adapter_contract_smoke_dir(output_dir)
    smoke_dir.mkdir(parents=True, exist_ok=True)
    rows = [
        adapter_contract_smoke_row(spec)
        for spec in FINAL_BOUND_SURFACE_ADAPTER_SPECS
    ]
    validation_errors: list[str] = []
    if len(rows) != 6:
        validation_errors.append("adapter_contract_count_not_6")
    if any(row["contract_ready"] is not True for row in rows):
        validation_errors.append("adapter_contract_not_ready")
    if any(row["adapter_callable_now"] is not False for row in rows):
        validation_errors.append("adapter_callable_now_true")
    if any(row["contract_attempts_execution"] is not False for row in rows):
        validation_errors.append("adapter_contract_attempts_execution")
    if any(row["would_start_warpx_now"] is not False for row in rows):
        validation_errors.append("adapter_would_start_warpx_now")
    if any(row["would_allocate_simulation_arrays_now"] is not False for row in rows):
        validation_errors.append("adapter_would_allocate_simulation_arrays_now")
    if any(row["would_write_final_solver_provenance_now"] is not False for row in rows):
        validation_errors.append("adapter_would_write_final_solver_provenance_now")
    if any(row["would_promote_manifest_now"] is not False for row in rows):
        validation_errors.append("adapter_would_promote_manifest_now")

    ready_count = sum(1 for row in rows if row["contract_ready"] is True)
    function_invoked_count = sum(1 for row in rows if row["function_invoked"] is True)
    callable_count = sum(1 for row in rows if row["adapter_callable_now"] is True)
    ready = (
        not validation_errors
        and ready_count == function_invoked_count == len(rows) == 6
        and callable_count == 0
    )
    payload = {
        "description": "RAM-safe smoke for final-driver adapter contract functions.",
        "generated_by": "scripts/gourbin_pywarpx_final_driver.py",
        "status": (
            ADAPTER_CONTRACT_SMOKE_STATUS
            if ready
            else ADAPTER_CONTRACT_SMOKE_FAILED_STATUS
        ),
        "scope": "adapter_contract_smoke_only_not_final_binding_not_paper_promotion",
        "adapter_contract_count": len(rows),
        "adapter_contract_function_invoked_count": function_invoked_count,
        "adapter_contract_ready_count": ready_count,
        "adapter_callable_now_count": callable_count,
        "contract_attempts_execution_count": sum(
            1 for row in rows if row["contract_attempts_execution"] is True
        ),
        "would_start_warpx_count": sum(
            1 for row in rows if row["would_start_warpx_now"] is True
        ),
        "would_allocate_simulation_arrays_count": sum(
            1 for row in rows if row["would_allocate_simulation_arrays_now"] is True
        ),
        "would_write_final_solver_provenance_count": sum(
            1
            for row in rows
            if row["would_write_final_solver_provenance_now"] is True
        ),
        "would_promote_manifest_count": sum(
            1 for row in rows if row["would_promote_manifest_now"] is True
        ),
        "validation_error_count": len(validation_errors),
        "validation_errors": validation_errors,
        "final_particle_grid_bound": False,
        "final_run_validated": False,
        "launch_allowed": False,
        "would_start_warpx": False,
        "would_allocate_simulation_arrays": False,
        "would_write_final_solver_provenance": False,
        "would_promote_manifest": False,
        "adapter_contracts": rows,
    }
    summary_path = adapter_contract_smoke_summary_path(output_dir)
    summary_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_adapter_contract_smoke_csv(
        smoke_dir / "final_bound_adapter_contract_smoke.csv", rows
    )
    write_adapter_contract_smoke_markdown(
        smoke_dir / "final_bound_adapter_contract_smoke_summary.md", payload
    )
    return payload


def final_paper_refusal_dir(output_dir: Path) -> Path:
    return output_dir / "final_paper_run_refusal"


def final_paper_refusal_summary_path(output_dir: Path) -> Path:
    return final_paper_refusal_dir(output_dir) / "final_driver_final_paper_run_refusal_summary.json"


def load_final_paper_refusal_summary(output_dir: Path) -> dict[str, Any]:
    return load_json_if_exists(final_paper_refusal_summary_path(output_dir))


def final_paper_post_clearance_dispatch_dir(output_dir: Path) -> Path:
    return output_dir / "final_paper_post_clearance_dispatch_plan"


def final_paper_post_clearance_dispatch_summary_path(output_dir: Path) -> Path:
    return (
        final_paper_post_clearance_dispatch_dir(output_dir)
        / "final_driver_final_paper_post_clearance_dispatch_plan_summary.json"
    )


def write_pilot_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Final Driver RAM-Light Binding Pilot",
        "",
        "Generated by `scripts/gourbin_pywarpx_final_driver.py --execute`.",
        "",
        "This is executable driver-path evidence only. It runs a tiny native",
        "particle/grid/openPMD binding path and deliberately keeps final-run",
        "promotion disabled.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Execution mode: `{payload['execution_mode']}`.",
        f"- Case count: `{payload['case_count']}`.",
        f"- Ready cases: `{payload['ready_case_count']}`.",
        f"- Sampled macro-particles: `{payload['macro_particle_records_injected']}`.",
        f"- Combined driver exercised: `{payload['combined_particle_grid_driver_exercised']}`.",
        f"- Output package rehearsal: `{payload['output_package_rehearsal_status']}`.",
        f"- Output package rehearsal ready: `{payload['output_package_rehearsal_ready']}`.",
        f"- Output package rehearsal path: `{payload['output_package_rehearsal_summary_path']}`.",
        f"- Full-schedule output package rehearsal: `{payload['full_schedule_output_package_rehearsal_status']}`.",
        f"- Full-schedule output package rehearsal ready: `{payload['full_schedule_output_package_rehearsal_ready']}`.",
        f"- Full-schedule output package rehearsal path: `{payload['full_schedule_output_package_rehearsal_summary_path']}`.",
        f"- Final particle/grid bound: `{payload['final_particle_grid_bound']}`.",
        f"- Final run validated: `{payload['final_run_validated']}`.",
        f"- Launch allowed: `{payload['launch_allowed']}`.",
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def by_case(payload: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {
        str(item.get("case_id")): item
        for item in payload.get("cases", payload.get("runs", []))
        if item.get("case_id")
    }


def dispatch_confirmation_allowed(payload: dict[str, Any]) -> bool:
    return (
        payload.get("status")
        == "final_dispatch_confirmation_guard_confirmed_not_launched"
        and payload.get("dispatch_confirmation_allowed") is True
        and payload.get("real_run_confirmation_present") is True
        and payload.get("dispatch_confirmation_token_present") is True
        and payload.get("dispatch_confirmation_token_valid") is True
        and payload.get("launch_allowed") is False
        and payload.get("would_start_warpx") is False
    )


def final_paper_refusal_case(
    case: dict[str, Any],
    *,
    binding: dict[str, Any],
    resource_budget: dict[str, Any],
    resource_admission: dict[str, Any],
    dispatch_confirmation: dict[str, Any],
    provenance_validation: dict[str, Any],
    manifest_run: dict[str, Any],
    output_dir: Path,
) -> dict[str, Any]:
    case_id = str(case["case_id"])
    prelaunch_blockers = []
    postrun_promotion_blockers = []
    runtime_binding_evidence_blockers = []
    if binding.get("final_particle_grid_bound") is not True:
        runtime_binding_evidence_blockers.append(FINAL_PARTICLE_GRID_BLOCKER)
    for surface in sorted(binding.get("unbound_final_solver_surfaces", [])):
        runtime_binding_evidence_blockers.append(
            UNBOUND_FINAL_SOLVER_SURFACE_BLOCKERS.get(
                surface, f"final_surface_unbound_{surface}"
            )
        )
    run_status = manifest_run.get("validation_status", "missing")
    if run_status != "passed":
        postrun_promotion_blockers.append("manifest_still_points_to_candidate_outputs")
    resource_admitted = (
        resource_admission.get("status")
        == "final_resource_admission_guard_admitted_not_launched"
        and resource_admission.get("resource_admission_allowed") is True
        and resource_admission.get("resource_approval_granted") is True
        and resource_admission.get("explicit_resource_budget_approved") is True
        and resource_admission.get("approved_budget_sufficient") is True
    )
    dispatch_confirmed = dispatch_confirmation_allowed(dispatch_confirmation)
    if not resource_admitted:
        prelaunch_blockers.append(RESOURCE_BUDGET_BLOCKER)
    if provenance_validation.get("final_solver_provenance_ready_count") != 9:
        postrun_promotion_blockers.append(
            "final_solver_provenance_missing_until_real_run_finishes"
        )
    if prelaunch_blockers:
        prelaunch_blockers.append(FINAL_PAPER_GUARD_BLOCKER)
    prelaunch_blockers = sorted(set(prelaunch_blockers))
    postrun_promotion_blockers = sorted(set(postrun_promotion_blockers))
    runtime_binding_evidence_blockers = sorted(
        set(runtime_binding_evidence_blockers)
    )
    all_blockers = sorted(set(prelaunch_blockers + postrun_promotion_blockers))
    return {
        "case_id": case_id,
        "status": "final_paper_run_refused_prerequisites_missing",
        "execution_mode": FINAL_PAPER_EXECUTION_MODE,
        "requested_command": (
            "python scripts\\gourbin_pywarpx_final_driver.py "
            f"--case-id {case_id} --execute --execution-mode {FINAL_PAPER_EXECUTION_MODE}"
        ),
        "launch_allowed": False,
        "launch_allowed_after_prelaunch_clearance": not prelaunch_blockers,
        "prelaunch_blockers_block_launch": bool(prelaunch_blockers),
        "postrun_promotion_blockers_block_launch": False,
        "refusal_expected": True,
        "would_allocate_simulation_arrays": False,
        "would_write_final_solver_provenance": False,
        "final_run_validated": False,
        "final_particle_grid_bound": binding.get("final_particle_grid_bound", "missing"),
        "manifest_status": run_status,
        "resource_budget_readiness_status": resource_budget.get("status", "missing"),
        "resource_admission_guard_status": resource_admission.get("status", "missing"),
        "resource_admission_allowed": resource_admission.get(
            "resource_admission_allowed", False
        ),
        "approval_token_present": resource_admission.get(
            "approval_token_present", False
        ),
        "dispatch_confirmation_guard_status": dispatch_confirmation.get(
            "status", "missing"
        ),
        "dispatch_confirmation_allowed": dispatch_confirmation.get(
            "dispatch_confirmation_allowed", False
        ),
        "dispatch_confirmation_token_present": dispatch_confirmation.get(
            "dispatch_confirmation_token_present", False
        ),
        "real_run_confirmation_required": True,
        "real_run_confirmation_present": dispatch_confirmed,
        "real_run_confirmation_blocker": (
            "" if dispatch_confirmed else DISPATCH_CONFIRMATION_BLOCKER
        ),
        "final_solver_provenance_validation_status": provenance_validation.get(
            "status", "missing"
        ),
        "launch_blockers": all_blockers,
        "prelaunch_blockers": prelaunch_blockers,
        "postrun_promotion_blockers": postrun_promotion_blockers,
        "runtime_binding_evidence_blockers": runtime_binding_evidence_blockers,
        "prelaunch_blocker_count": len(prelaunch_blockers),
        "postrun_promotion_blocker_count": len(postrun_promotion_blockers),
        "runtime_binding_evidence_blocker_count": len(
            runtime_binding_evidence_blockers
        ),
        "runtime_binding_evidence_blockers_block_launch": False,
        "blocker_phase_counts": {
            "prelaunch": len(prelaunch_blockers),
            "postrun_promotion": len(postrun_promotion_blockers),
            "runtime_binding_evidence_after_dispatch": len(
                runtime_binding_evidence_blockers
            ),
        },
        "refusal_phase": (
            "prelaunch_blocked"
            if prelaunch_blockers
            else "postrun_promotion_blocked"
        ),
        "refusal_path": workspace_path(final_paper_refusal_summary_path(output_dir)),
    }


def write_final_paper_refusal_csv(path: Path, cases: list[dict[str, Any]]) -> None:
    fieldnames = [
        "case_id",
        "status",
        "launch_allowed",
        "refusal_expected",
        "launch_allowed_after_prelaunch_clearance",
        "prelaunch_blockers_block_launch",
        "postrun_promotion_blockers_block_launch",
        "would_allocate_simulation_arrays",
        "would_write_final_solver_provenance",
        "final_run_validated",
        "manifest_status",
        "dispatch_confirmation_guard_status",
        "dispatch_confirmation_allowed",
        "dispatch_confirmation_token_present",
        "real_run_confirmation_required",
        "real_run_confirmation_present",
        "real_run_confirmation_blocker",
        "launch_blockers",
        "prelaunch_blockers",
        "postrun_promotion_blockers",
        "runtime_binding_evidence_blockers",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for case in cases:
            row = {name: case.get(name, "") for name in fieldnames}
            row["launch_blockers"] = "; ".join(case.get("launch_blockers", []))
            row["prelaunch_blockers"] = "; ".join(
                case.get("prelaunch_blockers", [])
            )
            row["postrun_promotion_blockers"] = "; ".join(
                case.get("postrun_promotion_blockers", [])
            )
            row["runtime_binding_evidence_blockers"] = "; ".join(
                case.get("runtime_binding_evidence_blockers", [])
            )
            writer.writerow(row)


def write_final_paper_refusal_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Final Paper Run Guard Refusal",
        "",
        "Generated by `scripts/gourbin_pywarpx_final_driver.py`.",
        "",
        "This is a launch guard artifact. It records why the final paper execute",
        "mode refuses to run and does not allocate simulation arrays, write",
        "final-solver provenance, or promote candidate outputs.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Execution mode: `{payload['execution_mode']}`.",
        f"- Case count: `{payload['case_count']}`.",
        f"- Refused cases: `{payload['refused_case_count']}`.",
        f"- Launch allowed: `{payload['launch_allowed']}`.",
        f"- Dispatch confirmation status: `{payload['dispatch_confirmation_guard_status']}`.",
        f"- Dispatch confirmation allowed: `{payload['dispatch_confirmation_allowed']}`.",
        f"- Real-run confirmation present: `{payload['real_run_confirmation_present']}`.",
        f"- Final particle/grid bound: `{payload['final_particle_grid_bound']}`.",
        f"- Final run validated: `{payload['final_run_validated']}`.",
        f"- Prelaunch blockers: `{payload['prelaunch_blocker_count']}`.",
        f"- Post-run promotion blockers: `{payload['postrun_promotion_blocker_count']}`.",
        f"- Runtime binding evidence blockers: `{payload['runtime_binding_evidence_blocker_count']}`.",
        "",
        "## Prelaunch Blockers",
        "",
    ]
    lines.extend(f"- `{item}`" for item in payload["prelaunch_blockers"])
    lines.extend(
        [
            "",
            "## Post-Run Promotion Blockers",
            "",
        ]
    )
    lines.extend(f"- `{item}`" for item in payload["postrun_promotion_blockers"])
    lines.extend(
        [
            "",
            "## Runtime Binding Evidence Blockers",
            "",
        ]
    )
    lines.extend(
        f"- `{item}`" for item in payload["runtime_binding_evidence_blockers"]
    )
    lines.extend(
        [
            "",
            "## All Blockers",
            "",
        ]
    )
    lines.extend(f"- `{item}`" for item in payload["launch_blockers"])
    lines.extend(
        [
            "",
            "## Cases",
            "",
            "| Case | Status | Blockers |",
            "| --- | --- | --- |",
        ]
    )
    for case in payload["cases"]:
        lines.append(
            f"| `{case['case_id']}` | `{case['status']}` | "
            f"{'; '.join(case['launch_blockers'])} |"
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_final_paper_refusal(
    cases: list[dict[str, Any]],
    *,
    output_dir: Path,
    contract_path: Path,
    resource_admission_guard_path: Path = DEFAULT_FINAL_RESOURCE_ADMISSION_GUARD,
    dispatch_confirmation_guard_path: Path = DEFAULT_FINAL_DISPATCH_CONFIRMATION_GUARD,
    dispatch_entrypoint_guard_invoked: bool = False,
) -> dict[str, Any]:
    refusal_dir = final_paper_refusal_dir(output_dir)
    refusal_dir.mkdir(parents=True, exist_ok=True)
    binding = load_json_if_exists(DEFAULT_FINAL_BINDING_READINESS)
    resource_budget = load_json_if_exists(DEFAULT_FINAL_RESOURCE_BUDGET_READINESS)
    resource_admission = load_json_if_exists(resource_admission_guard_path)
    dispatch_confirmation = load_json_if_exists(dispatch_confirmation_guard_path)
    provenance_validation = load_json_if_exists(DEFAULT_FINAL_PROVENANCE_VALIDATION)
    manifest = load_json_if_exists(DEFAULT_RUN_MANIFEST)
    manifest_by_case = by_case(manifest)
    case_payloads = [
        final_paper_refusal_case(
            case,
            binding=binding,
            resource_budget=resource_budget,
            resource_admission=resource_admission,
            dispatch_confirmation=dispatch_confirmation,
            provenance_validation=provenance_validation,
            manifest_run=manifest_by_case.get(str(case.get("case_id")), {}),
            output_dir=output_dir,
        )
        for case in cases
    ]
    all_blockers = sorted(
        {
            blocker
            for case in case_payloads
            for blocker in case.get("launch_blockers", [])
        }
    )
    all_prelaunch_blockers, all_postrun_promotion_blockers = split_blocker_phases(
        all_blockers
    )
    all_runtime_binding_evidence_blockers = sorted(
        {
            blocker
            for case in case_payloads
            for blocker in case.get("runtime_binding_evidence_blockers", [])
        }
    )
    ready = (
        bool(case_payloads)
        and all(case.get("launch_allowed") is False for case in case_payloads)
        and all(case.get("refusal_expected") is True for case in case_payloads)
        and all(case.get("would_allocate_simulation_arrays") is False for case in case_payloads)
        and all(case.get("would_write_final_solver_provenance") is False for case in case_payloads)
        and all(case.get("final_run_validated") is False for case in case_payloads)
        and binding.get("final_particle_grid_bound") is False
    )
    payload = {
        "description": "Guarded final-paper-run refusal for Gourbin 2024 final cases.",
        "generated_by": "scripts/gourbin_pywarpx_final_driver.py",
        "status": FINAL_PAPER_REFUSAL_STATUS if ready else FINAL_PAPER_REFUSAL_FAILED_STATUS,
        "scope": "final_paper_run_refusal_only_not_solver_execution_not_paper_promotion",
        "contract_path": workspace_path(contract_path),
        "execution_mode": FINAL_PAPER_EXECUTION_MODE,
        "dispatch_entrypoint_symbol": FINAL_PAPER_POST_CLEARANCE_DISPATCH_TARGET,
        "dispatch_entrypoint_symbol_present": True,
        "dispatch_entrypoint_guard_ready": True,
        "dispatch_entrypoint_guard_invoked": dispatch_entrypoint_guard_invoked,
        "dispatch_entrypoint_launch_callable_now": False,
        "dispatch_entrypoint_refused": True,
        "dispatch_entrypoint_refusal_reason": (
            "prelaunch_prerequisites_missing"
            if all_prelaunch_blockers
            else "postrun_promotion_prerequisites_missing"
        ),
        "dispatch_entrypoint_contract": FINAL_PAPER_POST_CLEARANCE_DISPATCH_CONTRACT,
        "dispatch_entrypoint_would_start_warpx": False,
        "dispatch_entrypoint_would_allocate_simulation_arrays": False,
        "dispatch_entrypoint_would_write_final_solver_provenance": False,
        "dispatch_entrypoint_would_promote_manifest": False,
        "dispatch_entrypoint_final_run_validated": False,
        "requested_case_count": len(case_payloads),
        "case_count": len(case_payloads),
        "refused_case_count": len(
            [case for case in case_payloads if case["launch_allowed"] is False]
        ),
        "launch_allowed": False,
        "launch_allowed_after_prelaunch_clearance": not all_prelaunch_blockers,
        "prelaunch_blockers_block_launch": bool(all_prelaunch_blockers),
        "postrun_promotion_blockers_block_launch": False,
        "refusal_expected": True,
        "would_allocate_simulation_arrays": False,
        "would_write_final_solver_provenance": False,
        "final_run_validated": False,
        "final_particle_grid_bound": binding.get("final_particle_grid_bound", "missing"),
        "final_binding_readiness_status": binding.get("status", "missing"),
        "resource_budget_readiness_status": resource_budget.get("status", "missing"),
        "resource_admission_guard_status": resource_admission.get("status", "missing"),
        "resource_admission_guard_path": workspace_path(resource_admission_guard_path),
        "resource_admission_allowed": resource_admission.get(
            "resource_admission_allowed", False
        ),
        "approval_token_present": resource_admission.get(
            "approval_token_present", False
        ),
        "dispatch_confirmation_guard_status": dispatch_confirmation.get(
            "status", "missing"
        ),
        "dispatch_confirmation_guard_path": workspace_path(
            dispatch_confirmation_guard_path
        ),
        "dispatch_confirmation_allowed": dispatch_confirmation.get(
            "dispatch_confirmation_allowed", False
        ),
        "dispatch_confirmation_token_present": dispatch_confirmation.get(
            "dispatch_confirmation_token_present", False
        ),
        "real_run_confirmation_required": True,
        "real_run_confirmation_present": dispatch_confirmation_allowed(
            dispatch_confirmation
        ),
        "real_run_confirmation_blocker": (
            ""
            if dispatch_confirmation_allowed(dispatch_confirmation)
            else DISPATCH_CONFIRMATION_BLOCKER
        ),
        "final_solver_provenance_validation_status": provenance_validation.get(
            "status", "missing"
        ),
        "launch_blockers": all_blockers,
        "prelaunch_blockers": all_prelaunch_blockers,
        "postrun_promotion_blockers": all_postrun_promotion_blockers,
        "runtime_binding_evidence_blockers": all_runtime_binding_evidence_blockers,
        "prelaunch_blocker_count": len(all_prelaunch_blockers),
        "postrun_promotion_blocker_count": len(all_postrun_promotion_blockers),
        "runtime_binding_evidence_blocker_count": len(
            all_runtime_binding_evidence_blockers
        ),
        "runtime_binding_evidence_blockers_block_launch": False,
        "blocker_phase_counts": {
            "prelaunch": len(all_prelaunch_blockers),
            "postrun_promotion": len(all_postrun_promotion_blockers),
            "runtime_binding_evidence_after_dispatch": len(
                all_runtime_binding_evidence_blockers
            ),
        },
        "cases": case_payloads,
    }
    summary_path = final_paper_refusal_summary_path(output_dir)
    summary_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_final_paper_refusal_csv(
        refusal_dir / "final_driver_final_paper_run_refusal_cases.csv",
        case_payloads,
    )
    write_final_paper_refusal_markdown(
        refusal_dir / "final_driver_final_paper_run_refusal_summary.md",
        payload,
    )
    return payload


def write_final_paper_post_clearance_dispatch_csv(
    path: Path, cases: list[dict[str, Any]]
) -> None:
    fieldnames = [
        "case_id",
        "status",
        "prelaunch_clearance_observed",
        "resource_admission_allowed",
        "dispatch_confirmation_guard_status",
        "dispatch_confirmation_allowed",
        "real_run_confirmation_required",
        "real_run_confirmation_present",
        "would_start_warpx",
        "would_allocate_simulation_arrays",
        "would_write_final_solver_provenance",
        "postrun_promotion_blockers",
        "runtime_binding_evidence_blockers",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for case in cases:
            row = {name: case.get(name, "") for name in fieldnames}
            row["postrun_promotion_blockers"] = "; ".join(
                case.get("postrun_promotion_blockers", [])
            )
            row["runtime_binding_evidence_blockers"] = "; ".join(
                case.get("runtime_binding_evidence_blockers", [])
            )
            writer.writerow(row)


def write_final_paper_post_clearance_dispatch_markdown(
    path: Path, payload: dict[str, Any]
) -> None:
    lines = [
        "# Gourbin Final Paper Post-Clearance Dispatch Plan",
        "",
        "Generated by `scripts/gourbin_pywarpx_final_driver.py --execute`.",
        "",
        "This plan is emitted only after the prelaunch/resource gate is clear in",
        "the supplied resource-admission guard. It still does not launch WarpX,",
        "allocate final arrays, write final-solver provenance, or promote outputs.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Case count: `{payload['case_count']}`.",
        f"- Resource admission allowed: `{payload['resource_admission_allowed']}`.",
        f"- Prelaunch clearance observed: `{payload['prelaunch_clearance_observed']}`.",
        f"- Dispatch confirmation status: `{payload['dispatch_confirmation_guard_status']}`.",
        f"- Dispatch confirmation allowed: `{payload['dispatch_confirmation_allowed']}`.",
        f"- Real-run confirmation required: `{payload['real_run_confirmation_required']}`.",
        f"- Real-run confirmation present: `{payload['real_run_confirmation_present']}`.",
        f"- Would start WarpX: `{payload['would_start_warpx']}`.",
        f"- Would allocate simulation arrays: `{payload['would_allocate_simulation_arrays']}`.",
        "",
        "## Cases",
        "",
        "| Case | Status | Post-run blockers | Runtime binding blockers |",
        "| --- | --- | --- | --- |",
    ]
    for case in payload["cases"]:
        lines.append(
            f"| `{case['case_id']}` | `{case['status']}` | "
            f"{'; '.join(case['postrun_promotion_blockers'])} | "
            f"{'; '.join(case['runtime_binding_evidence_blockers'])} |"
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_final_paper_post_clearance_dispatch_plan(
    refusal_payload: dict[str, Any],
    *,
    output_dir: Path,
    contract_path: Path,
    resource_admission_guard_path: Path,
) -> dict[str, Any]:
    dispatch_dir = final_paper_post_clearance_dispatch_dir(output_dir)
    dispatch_dir.mkdir(parents=True, exist_ok=True)
    cases = []
    for case in refusal_payload.get("cases", []):
        cases.append(
            {
                "case_id": case.get("case_id", "missing"),
                "status": "final_paper_dispatch_case_ready_real_run_confirmation_required",
                "prelaunch_clearance_observed": True,
                "resource_admission_allowed": case.get(
                    "resource_admission_allowed", False
                ),
                "dispatch_confirmation_guard_status": case.get(
                    "dispatch_confirmation_guard_status", "missing"
                ),
                "dispatch_confirmation_allowed": case.get(
                    "dispatch_confirmation_allowed", False
                ),
                "real_run_confirmation_required": True,
                "real_run_confirmation_present": case.get(
                    "real_run_confirmation_present", False
                ),
                "would_start_warpx": False,
                "would_allocate_simulation_arrays": False,
                "would_write_final_solver_provenance": False,
                "would_promote_manifest": False,
                "final_run_validated": False,
                "postrun_promotion_blockers": case.get(
                    "postrun_promotion_blockers", []
                ),
                "runtime_binding_evidence_blockers": case.get(
                    "runtime_binding_evidence_blockers", []
                ),
            }
        )
    validation_errors: list[str] = []
    if refusal_payload.get("prelaunch_blocker_count") != 0:
        validation_errors.append("prelaunch_blockers_not_clear")
    if refusal_payload.get("resource_admission_allowed") is not True:
        validation_errors.append("resource_admission_not_allowed")
    if not cases:
        validation_errors.append("case_count_zero")
    if any(case["would_start_warpx"] is not False for case in cases):
        validation_errors.append("case_would_start_warpx")
    if any(case["would_allocate_simulation_arrays"] is not False for case in cases):
        validation_errors.append("case_would_allocate_arrays")
    ready = not validation_errors
    real_run_confirmed = (
        ready and refusal_payload.get("real_run_confirmation_present") is True
    )
    payload = {
        "description": "Post-clearance final-paper dispatch plan for Gourbin 2024 final cases.",
        "generated_by": "scripts/gourbin_pywarpx_final_driver.py",
        "status": (
            FINAL_PAPER_CONFIRMED_EXECUTABLE_MISSING_STATUS
            if real_run_confirmed
            else (
                FINAL_PAPER_POST_CLEARANCE_DISPATCH_STATUS
                if ready
                else FINAL_PAPER_POST_CLEARANCE_DISPATCH_FAILED_STATUS
            )
        ),
        "scope": "final_paper_post_clearance_dispatch_plan_only_not_solver_execution_not_paper_promotion",
        "contract_path": workspace_path(contract_path),
        "resource_admission_guard_path": workspace_path(resource_admission_guard_path),
        "dispatch_confirmation_guard_path": refusal_payload.get(
            "dispatch_confirmation_guard_path", "missing"
        ),
        "dispatch_confirmation_guard_status": refusal_payload.get(
            "dispatch_confirmation_guard_status", "missing"
        ),
        "dispatch_confirmation_allowed": refusal_payload.get(
            "dispatch_confirmation_allowed", False
        ),
        "dispatch_confirmation_token_present": refusal_payload.get(
            "dispatch_confirmation_token_present", False
        ),
        "execution_mode": FINAL_PAPER_EXECUTION_MODE,
        "dispatch_entrypoint_symbol": FINAL_PAPER_POST_CLEARANCE_DISPATCH_TARGET,
        "dispatch_entrypoint_guard_invoked": True,
        "dispatch_entrypoint_refused": True,
        "dispatch_entrypoint_refusal_reason": (
            "final_executable_particle_grid_binding_missing"
            if real_run_confirmed
            else "real_final_run_dispatch_confirmation_missing"
        ),
        "prelaunch_clearance_observed": ready,
        "resource_admission_allowed": refusal_payload.get(
            "resource_admission_allowed", False
        ),
        "real_run_confirmation_required": True,
        "real_run_confirmation_present": real_run_confirmed,
        "case_count": len(cases),
        "ready_case_count": len(cases) if ready else 0,
        "launch_allowed": False,
        "would_start_warpx": False,
        "would_allocate_simulation_arrays": False,
        "would_write_final_solver_provenance": False,
        "would_promote_manifest": False,
        "final_particle_grid_bound": False,
        "final_run_validated": False,
        "postrun_promotion_blockers": refusal_payload.get(
            "postrun_promotion_blockers", []
        ),
        "runtime_binding_evidence_blockers": refusal_payload.get(
            "runtime_binding_evidence_blockers", []
        ),
        "postrun_promotion_blockers_preserved_for_after_real_run": True,
        "runtime_binding_evidence_blockers_preserved_for_after_dispatch": True,
        "validation_error_count": len(validation_errors),
        "validation_errors": validation_errors,
        "cases": cases,
    }
    summary_path = final_paper_post_clearance_dispatch_summary_path(output_dir)
    summary_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_final_paper_post_clearance_dispatch_csv(
        dispatch_dir / "final_driver_final_paper_post_clearance_dispatch_plan_cases.csv",
        cases,
    )
    write_final_paper_post_clearance_dispatch_markdown(
        dispatch_dir / "final_driver_final_paper_post_clearance_dispatch_plan_summary.md",
        payload,
    )
    return payload


def execute_final_paper_bound_run(
    cases: list[dict[str, Any]],
    *,
    output_dir: Path,
    contract_path: Path,
    resource_admission_guard_path: Path = DEFAULT_FINAL_RESOURCE_ADMISSION_GUARD,
    dispatch_confirmation_guard_path: Path = DEFAULT_FINAL_DISPATCH_CONFIRMATION_GUARD,
) -> dict[str, Any]:
    """Fail-closed dispatch entrypoint for the future final paper run."""
    refusal_payload = write_final_paper_refusal(
        cases,
        output_dir=output_dir,
        contract_path=contract_path,
        resource_admission_guard_path=resource_admission_guard_path,
        dispatch_confirmation_guard_path=dispatch_confirmation_guard_path,
        dispatch_entrypoint_guard_invoked=True,
    )
    if refusal_payload.get("prelaunch_blocker_count") == 0:
        return write_final_paper_post_clearance_dispatch_plan(
            refusal_payload,
            output_dir=output_dir,
            contract_path=contract_path,
            resource_admission_guard_path=resource_admission_guard_path,
        )
    return refusal_payload


def write_single_case_final_path_pilot_csv(
    path: Path, payload: dict[str, Any]
) -> None:
    rows = [
        {
            "case_id": payload.get("case_id", ""),
            "status": payload.get("status", ""),
            "native_combined_binding_sample_ready": payload.get(
                "native_combined_binding_sample_ready", ""
            ),
            "paper_geometry_grid_coupling_ready": payload.get(
                "paper_geometry_grid_coupling_ready", ""
            ),
            "paper_geometry_output_package_ready": payload.get(
                "paper_geometry_output_package_ready", ""
            ),
            "sampled_binding_macro_particles": payload.get(
                "sampled_binding_macro_particles", ""
            ),
            "paper_geometry_schedule_rows_streamed": payload.get(
                "paper_geometry_schedule_rows_streamed", ""
            ),
            "paper_geometry_rz_cells": payload.get("paper_geometry_rz_cells", ""),
            "output_package_summary_path": payload.get(
                "paper_geometry_output_package_summary_path", ""
            ),
            "final_particle_grid_bound": payload.get("final_particle_grid_bound", ""),
            "final_run_validated": payload.get("final_run_validated", ""),
            "launch_allowed": payload.get("launch_allowed", ""),
        }
    ]
    write_rows_csv(path, rows, list(rows[0].keys()))


def write_single_case_final_path_pilot_markdown(
    path: Path, payload: dict[str, Any]
) -> None:
    lines = [
        "# Single-Case Paper Final-Path Pilot",
        "",
        "Generated by `scripts/gourbin_pywarpx_final_driver.py --execute`.",
        "",
        "This is a RAM-light executable pilot for one selected paper case. It",
        "combines a tiny native particle/grid/openPMD binding sample with a",
        "full 10,000-row paper-geometry grid/callback stream and writes",
        "validator-shaped output-package files. It is not a final paper run,",
        "does not bind the final particle/grid driver, and does not promote any",
        "result.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Case: `{payload['case_id']}`.",
        f"- Native binding sample ready: `{payload['native_combined_binding_sample_ready']}`.",
        f"- Paper-geometry grid coupling ready: `{payload['paper_geometry_grid_coupling_ready']}`.",
        f"- Output package ready: `{payload['paper_geometry_output_package_ready']}`.",
        f"- Sampled native macro-particles: `{payload['sampled_binding_macro_particles']}`.",
        f"- Paper-geometry schedule rows streamed: `{payload['paper_geometry_schedule_rows_streamed']}`.",
        f"- Final particle/grid bound: `{payload['final_particle_grid_bound']}`.",
        f"- Final run validated: `{payload['final_run_validated']}`.",
        f"- Launch allowed: `{payload['launch_allowed']}`.",
    ]
    if payload["validation_errors"]:
        lines.extend(["", "## Validation Errors", ""])
        lines.extend(f"- `{error}`" for error in payload["validation_errors"])
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def execute_single_case_final_path_pilot(
    cases: list[dict[str, Any]],
    *,
    output_dir: Path,
    contract_path: Path,
    rows_per_case: int,
    case_id: str,
    radial_cells: int,
    axial_cells: int,
    max_rz_cells: int,
) -> dict[str, Any]:
    if case_id == "all" or len(cases) != 1:
        raise SystemExit(
            "The single-case paper final-path pilot requires one explicit --case-id."
        )
    if rows_per_case <= 0 or rows_per_case > 100:
        raise SystemExit("--pilot-rows-per-case must be in [1, 100].")
    if radial_cells <= 0 or axial_cells <= 0:
        raise SystemExit("--single-case-radial-cells and --single-case-axial-cells must be positive.")
    if radial_cells * axial_cells > max_rz_cells:
        raise SystemExit(
            "Refusing single-case paper final-path pilot above "
            f"{max_rz_cells} RZ cells."
        )

    case = cases[0]
    pilot_root = single_case_final_path_pilot_dir(output_dir)
    case_dir = pilot_root / "cases" / case_id
    binding_dir = case_dir / "native_combined_particle_grid_sample"
    grid_dir = case_dir / "paper_geometry_grid_coupling"
    package_dir = case_dir / "paper_geometry_output_package"
    for directory in [binding_dir, grid_dir, package_dir]:
        directory.mkdir(parents=True, exist_ok=True)

    validation_errors: list[str] = []
    combined_payload: dict[str, Any] = {}
    try:
        from gourbin_pywarpx_native_combined_particle_grid_binding_smoke import (
            run_smoke,
            write_case_csv,
            write_markdown as write_combined_markdown,
        )

        combined_payload = run_smoke(cases, binding_dir, rows_per_case)
        (binding_dir / "native_combined_particle_grid_binding_smoke_summary.json").write_text(
            json.dumps(combined_payload, indent=2) + "\n", encoding="utf-8"
        )
        write_case_csv(
            binding_dir / "native_combined_particle_grid_binding_smoke_cases.csv",
            combined_payload.get("cases", []),
        )
        write_combined_markdown(
            binding_dir / "native_combined_particle_grid_binding_smoke_summary.md",
            combined_payload,
        )
    except Exception as exc:  # pragma: no cover - depends on local PyWarpX build
        validation_errors.append(
            f"single_case_native_combined_binding_sample_failed:{type(exc).__name__}:{exc}"
        )

    combined_binding_ready = (
        int_value(combined_payload.get("case_count"), -1) == 1
        and int_value(combined_payload.get("ready_case_count"), -1) == 1
        and int_value(combined_payload.get("validation_error_count"), -1) == 0
        and combined_payload.get("combined_particle_grid_driver_exercised") is True
        and combined_payload.get("actual_warpx_particle_container_used") is True
        and int_value(combined_payload.get("particle_count_after_step"), -1)
        == rows_per_case
        and combined_payload.get("charge_density_array_read_back") is True
        and combined_payload.get("current_arrays_read_back") is True
        and combined_payload.get("paper_grid_field_read_write_ready") is True
        and combined_payload.get("openpmd_readback", {}).get("openpmd_readable")
        is True
        and combined_payload.get("final_particle_grid_bound") is False
        and combined_payload.get("final_run_validated") is False
        and combined_payload.get("launch_allowed") is False
    )
    if not combined_binding_ready:
        validation_errors.append("single_case_native_combined_binding_sample_not_ready")

    grid_command = [
        sys.executable,
        str(ROOT / "scripts" / "gourbin_pywarpx_native_paper_geometry_grid_coupling_smoke.py"),
        "--contract-json",
        str(contract_path),
        "--case-id",
        case_id,
        "--output-dir",
        str(grid_dir),
        "--radial-cells",
        str(radial_cells),
        "--axial-cells",
        str(axial_cells),
        "--max-rz-cells",
        str(max_rz_cells),
    ]
    grid_returncode: int | None = None
    grid_stdout = ""
    grid_stderr = ""
    try:
        completed = subprocess.run(
            grid_command,
            cwd=ROOT,
            capture_output=True,
            text=True,
            check=False,
        )
        grid_returncode = completed.returncode
        grid_stdout = completed.stdout.strip()
        grid_stderr = completed.stderr.strip()
    except Exception as exc:  # pragma: no cover - depends on local PyWarpX build
        validation_errors.append(
            f"single_case_paper_geometry_grid_coupling_failed:{type(exc).__name__}:{exc}"
        )

    grid_summary_path = grid_dir / "native_paper_geometry_grid_coupling_summary.json"
    grid_summary = load_json_if_exists(grid_summary_path)
    paper_grid_ready = (
        grid_returncode == 0
        and grid_summary.get("status")
        == "native_paper_geometry_grid_coupling_smoke_ready_not_final_runs"
        and int_value(grid_summary.get("case_count"), -1) == 1
        and int_value(grid_summary.get("ready_case_count"), -1) == 1
        and int_value(grid_summary.get("validation_error_count"), -1) == 0
        and int_value(grid_summary.get("total_schedule_rows_streamed"), -1) == 10_000
        and int_value(grid_summary.get("max_rows_buffered_at_once"), -1) <= 1
        and grid_summary.get("single_real_electron_records_used") is False
        and grid_summary.get("particle_arrays_allocated") is False
        and grid_summary.get("grid_field_arrays_allocated") is True
        and grid_summary.get("final_run_validated") is False
    )
    if not paper_grid_ready:
        validation_errors.append("single_case_paper_geometry_grid_coupling_not_ready")

    package_summary: dict[str, Any] = {}
    package_case_payload: dict[str, Any] = {}
    try:
        if paper_grid_ready and grid_summary.get("cases"):
            from gourbin_native_paper_geometry_grid_output_package_smoke import (
                READY_CASE_STATUS as PAPER_GRID_OUTPUT_PACKAGE_READY_CASE_STATUS,
                package_case,
                write_cases_csv as write_package_cases_csv,
                write_readme as write_package_readme,
            )

            package_case_payload = package_case(grid_summary["cases"][0], package_dir)
            package_ready_case_count = int(
                package_case_payload.get("status")
                == PAPER_GRID_OUTPUT_PACKAGE_READY_CASE_STATUS
            )
            package_validation_errors = (
                []
                if package_ready_case_count == 1
                else [f"{case_id}: {package_case_payload.get('status', 'missing')}"]
            )
            package_summary = {
                "description": (
                    "Single-case paper-geometry final-path output package "
                    "from the guarded final-driver pilot."
                ),
                "generated_by": "scripts/gourbin_pywarpx_final_driver.py",
                "status": (
                    SINGLE_CASE_FINAL_PATH_OUTPUT_PACKAGE_READY_STATUS
                    if package_ready_case_count == 1
                    else SINGLE_CASE_FINAL_PATH_OUTPUT_PACKAGE_FAILED_STATUS
                ),
                "scope": (
                    "single_case_paper_final_path_output_package_only_"
                    "not_final_solver_run_not_paper_promotion"
                ),
                "paper_geometry_grid_coupling_summary_path": workspace_path(
                    grid_summary_path
                ),
                "case_count": 1,
                "ready_case_count": package_ready_case_count,
                "validation_error_count": len(package_validation_errors),
                "validation_errors": package_validation_errors,
                "required_files_per_case": len(OUTPUT_PACKAGE_FILES),
                "paper_geometry_grid_projection": True,
                "aggregate_projection_only": False,
                "single_real_electron_records_used": False,
                "final_particle_grid_bound": False,
                "final_run_validated": False,
                "launch_allowed": False,
                "would_write_final_solver_provenance": False,
                "would_promote_manifest": False,
                "cases": [package_case_payload],
            }
            (
                package_dir
                / "single_case_paper_final_path_output_package_summary.json"
            ).write_text(json.dumps(package_summary, indent=2) + "\n", encoding="utf-8")
            write_package_cases_csv(
                package_dir / "single_case_paper_final_path_output_package_cases.csv",
                [package_case_payload],
            )
            write_package_readme(
                package_dir / "single_case_paper_final_path_output_package_summary.md",
                package_summary,
            )
        else:
            package_summary = {
                "status": SINGLE_CASE_FINAL_PATH_OUTPUT_PACKAGE_FAILED_STATUS,
                "validation_errors": ["paper_geometry_grid_coupling_not_ready"],
                "case_count": 0,
                "ready_case_count": 0,
                "final_run_validated": False,
                "launch_allowed": False,
            }
    except Exception as exc:  # pragma: no cover - packaging should be pure Python
        validation_errors.append(
            f"single_case_paper_geometry_output_package_failed:{type(exc).__name__}:{exc}"
        )

    package_ready = (
        package_summary.get("status")
        == SINGLE_CASE_FINAL_PATH_OUTPUT_PACKAGE_READY_STATUS
        and int_value(package_summary.get("case_count"), -1) == 1
        and int_value(package_summary.get("ready_case_count"), -1) == 1
        and int_value(package_summary.get("validation_error_count"), -1) == 0
        and package_summary.get("paper_geometry_grid_projection") is True
        and package_summary.get("aggregate_projection_only") is False
        and package_summary.get("final_particle_grid_bound") is False
        and package_summary.get("final_run_validated") is False
        and package_summary.get("launch_allowed") is False
    )
    if not package_ready:
        validation_errors.append("single_case_paper_geometry_output_package_not_ready")

    ready = combined_binding_ready and paper_grid_ready and package_ready and not validation_errors
    grid_cells = grid_summary.get("preflight_domain_cell_counts", {}).get(
        "total_rz_cells", radial_cells * axial_cells
    )
    payload = {
        "description": (
            "Guarded single-case paper final-path pilot combining native "
            "particle/grid binding evidence with full-schedule paper-geometry "
            "grid callback/output-package evidence."
        ),
        "generated_by": "scripts/gourbin_pywarpx_final_driver.py",
        "status": (
            SINGLE_CASE_FINAL_PATH_PILOT_READY_STATUS
            if ready
            else SINGLE_CASE_FINAL_PATH_PILOT_FAILED_STATUS
        ),
        "scope": (
            "single_case_paper_final_path_pilot_only_not_final_solver_run_"
            "not_paper_promotion"
        ),
        "execution_mode": SINGLE_CASE_FINAL_PATH_PILOT_EXECUTION_MODE,
        "case_id": case_id,
        "contract_path": workspace_path(contract_path),
        "case_count": 1,
        "ready_case_count": 1 if ready else 0,
        "pilot_summary_path": workspace_path(
            single_case_final_path_pilot_summary_path(output_dir)
        ),
        "case_dir": workspace_path(case_dir),
        "native_combined_binding_sample_ready": combined_binding_ready,
        "native_combined_binding_sample_status": combined_payload.get(
            "status", "missing"
        ),
        "native_combined_binding_sample_status_note": (
            "underlying all-rate smoke status may be failed for a deliberate "
            "single-case invocation; readiness is evaluated from the single-case "
            "surface checks in this pilot"
        ),
        "native_combined_binding_sample_summary_path": workspace_path(
            binding_dir / "native_combined_particle_grid_binding_smoke_summary.json"
        ),
        "sampled_binding_macro_particles": combined_payload.get(
            "macro_particle_records_injected", 0
        ),
        "paper_geometry_grid_coupling_ready": paper_grid_ready,
        "paper_geometry_grid_coupling_status": grid_summary.get("status", "missing"),
        "paper_geometry_grid_coupling_summary_path": workspace_path(grid_summary_path),
        "paper_geometry_grid_coupling_command": " ".join(grid_command),
        "paper_geometry_grid_coupling_returncode": grid_returncode,
        "paper_geometry_grid_coupling_stdout": grid_stdout,
        "paper_geometry_grid_coupling_stderr": grid_stderr,
        "paper_geometry_schedule_rows_streamed": grid_summary.get(
            "total_schedule_rows_streamed", 0
        ),
        "paper_geometry_max_rows_buffered_at_once": grid_summary.get(
            "max_rows_buffered_at_once", "missing"
        ),
        "paper_geometry_rz_cells": grid_cells,
        "paper_geometry_radial_cells": radial_cells,
        "paper_geometry_axial_cells": axial_cells,
        "paper_geometry_max_rz_cells": max_rz_cells,
        "paper_geometry_output_package_ready": package_ready,
        "paper_geometry_output_package_status": package_summary.get(
            "status", "missing"
        ),
        "paper_geometry_output_package_summary_path": workspace_path(
            package_dir / "single_case_paper_final_path_output_package_summary.json"
        ),
        "paper_geometry_output_package_case": package_case_payload,
        "native_ram_light_warpx_pilot_executed": True,
        "single_real_electron_records_used": False,
        "source_rows_are_macro_particles": True,
        "final_particle_grid_bound": False,
        "final_run_validated": False,
        "launch_allowed": False,
        "would_start_warpx": False,
        "would_allocate_simulation_arrays": False,
        "would_write_final_solver_provenance": False,
        "would_promote_manifest": False,
        "validation_error_count": len(validation_errors),
        "validation_errors": validation_errors,
        "cases": [
            {
                "case_id": case_id,
                "case_contract_path": case.get("contract_path"),
                "native_combined_binding_sample_ready": combined_binding_ready,
                "paper_geometry_grid_coupling_ready": paper_grid_ready,
                "paper_geometry_output_package_ready": package_ready,
                "final_particle_grid_bound": False,
                "final_run_validated": False,
                "launch_allowed": False,
            }
        ],
    }
    summary_path = single_case_final_path_pilot_summary_path(output_dir)
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    summary_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_single_case_final_path_pilot_csv(
        pilot_root / "single_case_paper_final_path_pilot_cases.csv", payload
    )
    write_single_case_final_path_pilot_markdown(
        pilot_root / "single_case_paper_final_path_pilot_summary.md", payload
    )
    return payload



def execute_ram_light_binding_pilot(
    cases: list[dict[str, Any]],
    *,
    output_dir: Path,
    rows_per_case: int,
    case_id: str,
) -> dict[str, Any]:
    if case_id != "all":
        raise SystemExit(
            "The guarded binding pilot samples every paper rate; use --case-id all."
        )
    if rows_per_case <= 0 or rows_per_case > 100:
        raise SystemExit("--pilot-rows-per-case must be in [1, 100].")

    from gourbin_pywarpx_native_combined_particle_grid_binding_smoke import (
        run_smoke,
        write_case_csv,
    )

    pilot_dir = output_dir / PILOT_EXECUTION_MODE
    pilot_dir.mkdir(parents=True, exist_ok=True)
    payload = run_smoke(cases, pilot_dir, rows_per_case)
    underlying_status = payload.get("status")
    binding_ready = (
        underlying_status
        == "native_combined_particle_grid_binding_smoke_ready_not_executable_final_runs"
        and int(payload.get("case_count", 0) or 0) == 9
        and int(payload.get("ready_case_count", 0) or 0) == 9
        and int(payload.get("validation_error_count", -1)) == 0
        and payload.get("combined_particle_grid_driver_exercised") is True
        and payload.get("final_particle_grid_bound") is False
        and payload.get("final_run_validated") is False
        and payload.get("launch_allowed") is False
        and int(payload.get("max_macro_particles_in_smoke", 10_001) or 10_001)
        <= 100
    )
    payload.update(
        {
            "generated_by": "scripts/gourbin_pywarpx_final_driver.py",
            "underlying_generated_by": (
                "scripts/gourbin_pywarpx_native_combined_particle_grid_binding_smoke.py"
            ),
            "underlying_combined_binding_status": underlying_status,
            "scope": (
                "final_driver_ram_light_binding_pilot_only_not_final_solver_runs_"
                "not_paper_promotion"
            ),
            "execution_mode": PILOT_EXECUTION_MODE,
            "driver_execute_path_exercised": True,
            "pilot_rows_per_case": rows_per_case,
            "pilot_summary_path": workspace_path(pilot_summary_path(output_dir)),
            "final_particle_grid_bound": False,
            "final_run_validated": False,
            "launch_allowed": False,
        }
    )
    package_rehearsal = write_pilot_output_package_rehearsal(payload, pilot_dir)
    full_schedule_package_rehearsal = write_full_schedule_output_package_rehearsal(
        payload, pilot_dir
    )
    output_package_ready = (
        package_rehearsal.get("status") == OUTPUT_PACKAGE_REHEARSAL_STATUS
        and int(package_rehearsal.get("ready_case_count", 0) or 0) == 9
        and int(package_rehearsal.get("validation_error_count", -1)) == 0
        and package_rehearsal.get("sampled_schedule_only") is True
        and package_rehearsal.get("final_run_validated") is False
        and package_rehearsal.get("launch_allowed") is False
    )
    full_schedule_output_package_ready = (
        full_schedule_package_rehearsal.get("status")
        == FULL_SCHEDULE_OUTPUT_PACKAGE_REHEARSAL_STATUS
        and int(full_schedule_package_rehearsal.get("ready_case_count", 0) or 0)
        == 9
        and int(
            full_schedule_package_rehearsal.get("validation_error_count", -1)
        )
        == 0
        and full_schedule_package_rehearsal.get(
            "full_schedule_bookkeeping_rehearsal"
        )
        is True
        and full_schedule_package_rehearsal.get("sampled_schedule_only") is False
        and full_schedule_package_rehearsal.get("final_run_validated") is False
        and full_schedule_package_rehearsal.get("launch_allowed") is False
    )
    ready = binding_ready and output_package_ready and full_schedule_output_package_ready
    payload.update(
        {
            "status": PILOT_READY_STATUS if ready else PILOT_FAILED_STATUS,
            "output_package_rehearsal_ready": output_package_ready,
            "output_package_rehearsal_status": package_rehearsal.get(
                "status", "missing"
            ),
            "output_package_rehearsal_summary_path": workspace_path(
                pilot_dir
                / "final_driver_output_package_rehearsal"
                / "final_driver_output_package_rehearsal_summary.json"
            ),
            "output_package_rehearsal_case_count": package_rehearsal.get(
                "case_count", "missing"
            ),
            "output_package_rehearsal_required_file_count": package_rehearsal.get(
                "total_required_file_count", "missing"
            ),
            "output_package_rehearsal_sampled_schedule_only": (
                package_rehearsal.get("sampled_schedule_only", "missing")
            ),
            "output_package_rehearsal_final_run_validated": (
                package_rehearsal.get("final_run_validated", "missing")
            ),
            "output_package_rehearsal_launch_allowed": package_rehearsal.get(
                "launch_allowed", "missing"
            ),
            "full_schedule_output_package_rehearsal_ready": (
                full_schedule_output_package_ready
            ),
            "full_schedule_output_package_rehearsal_status": (
                full_schedule_package_rehearsal.get("status", "missing")
            ),
            "full_schedule_output_package_rehearsal_summary_path": workspace_path(
                pilot_dir
                / "final_driver_full_schedule_output_package_rehearsal"
                / "final_driver_full_schedule_output_package_rehearsal_summary.json"
            ),
            "full_schedule_output_package_rehearsal_case_count": (
                full_schedule_package_rehearsal.get("case_count", "missing")
            ),
            "full_schedule_output_package_rehearsal_required_file_count": (
                full_schedule_package_rehearsal.get(
                    "total_required_file_count", "missing"
                )
            ),
            "full_schedule_output_package_rehearsal_total_seed_schedule_rows": (
                full_schedule_package_rehearsal.get(
                    "total_seed_schedule_rows", "missing"
                )
            ),
            "full_schedule_output_package_rehearsal_full_schedule_bookkeeping": (
                full_schedule_package_rehearsal.get(
                    "full_schedule_bookkeeping_rehearsal", "missing"
                )
            ),
            "full_schedule_output_package_rehearsal_physics_values_are_schema_rehearsal": (
                full_schedule_package_rehearsal.get(
                    "physics_values_are_schema_rehearsal", "missing"
                )
            ),
            "full_schedule_output_package_rehearsal_final_run_validated": (
                full_schedule_package_rehearsal.get(
                    "final_run_validated", "missing"
                )
            ),
            "full_schedule_output_package_rehearsal_launch_allowed": (
                full_schedule_package_rehearsal.get("launch_allowed", "missing")
            ),
        }
    )
    summary_path = pilot_summary_path(output_dir)
    summary_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_case_csv(
        pilot_dir / "final_driver_ram_light_binding_pilot_cases.csv",
        payload["cases"],
    )
    write_pilot_markdown(
        pilot_dir / "final_driver_ram_light_binding_pilot_summary.md",
        payload,
    )
    return payload


def write_csv(path: Path, cases: list[dict[str, Any]]) -> None:
    rows = [
        {
            "case_id": case["case_id"],
            "status": case["status"],
            "schedule_rows": case["schedule"]["row_count"],
            "schedule_represented_sum": case["schedule"]["represented_sum"],
            "schedule_errors": "; ".join(case["schedule"]["errors"]),
            "template_errors": "; ".join(case["warpx_rz_template"]["errors"]),
            "pywarpx_callback_surface_ready": case["dry_run_checks"][
                "pywarpx_callback_surface_ready"
            ],
            "direct_warpx_input_executable": case["dry_run_checks"][
                "direct_warpx_input_executable"
            ],
            "dry_run_path": case["dry_run_path"],
        }
        for case in cases
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def write_readme(path: Path, summary: dict[str, Any]) -> None:
    lines = [
        "# Gourbin 2024 PyWarpX Final Driver Dry Run",
        "",
        "Generated by `scripts/gourbin_pywarpx_final_driver.py`.",
        "",
        "This is an execution scaffold and dry-run probe, not a final solver",
        "execution and not a paper-run promotion.",
        "",
        f"- Status: `{summary['status']}`.",
        f"- Case count: `{summary['case_count']}`.",
        f"- Ready dry-run cases: `{summary['ready_case_count']}`.",
        f"- Validation errors: `{summary['validation_error_count']}`.",
        f"- PyWarpX importable: `{summary['pywarpx_environment']['pywarpx_importable']}`.",
        f"- Required callbacks present: `{summary['pywarpx_environment']['required_callbacks_present']}`.",
        f"- Adapter contract smoke ready: `{summary['final_bound_adapter_contract_smoke_ready']}`.",
        f"- Guarded pilot execution ready: `{summary['guarded_pilot_execution_ready']}`.",
        f"- Single-case final-path pilot ready: `{summary['single_case_final_path_pilot_ready']}`.",
        f"- Final paper guard ready: `{summary['final_paper_execute_guard_ready']}`.",
        f"- Final paper guard status: `{summary['final_paper_execute_guard_status']}`.",
        "",
        "## Guarded Execute Modes",
        "",
        f"- `{PILOT_EXECUTION_MODE}`",
        f"- `{SINGLE_CASE_FINAL_PATH_PILOT_EXECUTION_MODE}`",
        f"- `{FINAL_PAPER_EXECUTION_MODE}` guard refusal",
        "",
        "## Reference-Ready Runtime Hooks",
        "",
    ]
    for hook in FINAL_RUNTIME_HOOKS_REFERENCE_READY_NOT_EXECUTABLE:
        lines.append(f"- `{hook}`")
    lines.extend(["", "## Cases", "", "| Case | Status | Schedule rows | Dry run |", "| --- | --- | ---: | --- |"])
    for case in summary["cases"]:
        lines.append(
            f"| `{case['case_id']}` | `{case['status']}` | "
            f"`{case['schedule']['row_count']}` | `{case['dry_run_path']}` |"
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--contract-json", type=Path, default=DEFAULT_CONTRACT)
    parser.add_argument("--case-id", default="all")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument(
        "--resource-admission-guard",
        type=Path,
        default=DEFAULT_FINAL_RESOURCE_ADMISSION_GUARD,
        help="Resource admission guard to consult for final paper execution.",
    )
    parser.add_argument(
        "--dispatch-confirmation-guard",
        type=Path,
        default=DEFAULT_FINAL_DISPATCH_CONFIRMATION_GUARD,
        help="Dispatch confirmation guard to consult for final paper execution.",
    )
    parser.add_argument(
        "--execute",
        action="store_true",
        help="Run a guarded execution mode. Final paper execution writes a refusal artifact until prerequisites are ready.",
    )
    parser.add_argument(
        "--execution-mode",
        default=PILOT_EXECUTION_MODE,
        choices=[
            PILOT_EXECUTION_MODE,
            SINGLE_CASE_FINAL_PATH_PILOT_EXECUTION_MODE,
            FINAL_PAPER_EXECUTION_MODE,
        ],
    )
    parser.add_argument(
        "--pilot-rows-per-case",
        type=int,
        default=DEFAULT_PILOT_ROWS_PER_CASE,
        help="Rows per paper case for the guarded RAM-light pilot.",
    )
    parser.add_argument(
        "--single-case-radial-cells",
        type=int,
        default=DEFAULT_SINGLE_CASE_PILOT_RADIAL_CELLS,
        help="Radial RZ cells for the guarded single-case paper final-path pilot.",
    )
    parser.add_argument(
        "--single-case-axial-cells",
        type=int,
        default=DEFAULT_SINGLE_CASE_PILOT_AXIAL_CELLS,
        help="Axial RZ cells for the guarded single-case paper final-path pilot.",
    )
    parser.add_argument(
        "--single-case-max-rz-cells",
        type=int,
        default=DEFAULT_SINGLE_CASE_PILOT_MAX_RZ_CELLS,
        help="Hard RZ-cell cap for the guarded single-case paper final-path pilot.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    contract = load_json(args.contract_json)
    selected_cases = select_cases(contract, args.case_id)
    args.output_dir.mkdir(parents=True, exist_ok=True)

    if args.execute and args.execution_mode == PILOT_EXECUTION_MODE:
        payload = execute_ram_light_binding_pilot(
            selected_cases,
            output_dir=args.output_dir,
            rows_per_case=args.pilot_rows_per_case,
            case_id=args.case_id,
        )
        print(
            "Wrote PyWarpX final-driver RAM-light binding pilot; "
            f"status={payload['status']} cases={payload['case_count']} "
            f"ready={payload['ready_case_count']} "
            f"particles={payload['particle_count_after_step']}"
        )
        if payload["status"] != PILOT_READY_STATUS:
            raise SystemExit(1)
        return

    if args.execute and args.execution_mode == SINGLE_CASE_FINAL_PATH_PILOT_EXECUTION_MODE:
        payload = execute_single_case_final_path_pilot(
            selected_cases,
            output_dir=args.output_dir,
            contract_path=args.contract_json,
            rows_per_case=args.pilot_rows_per_case,
            case_id=args.case_id,
            radial_cells=args.single_case_radial_cells,
            axial_cells=args.single_case_axial_cells,
            max_rz_cells=args.single_case_max_rz_cells,
        )
        print(
            "Wrote single-case paper final-path pilot; "
            f"status={payload['status']} case={payload['case_id']} "
            f"sample_particles={payload['sampled_binding_macro_particles']} "
            f"schedule_rows={payload['paper_geometry_schedule_rows_streamed']}"
        )
        if payload["status"] != SINGLE_CASE_FINAL_PATH_PILOT_READY_STATUS:
            raise SystemExit(1)
        return

    if args.execute and args.execution_mode == FINAL_PAPER_EXECUTION_MODE:
        payload = execute_final_paper_bound_run(
            selected_cases,
            output_dir=args.output_dir,
            contract_path=args.contract_json,
            resource_admission_guard_path=args.resource_admission_guard,
            dispatch_confirmation_guard_path=args.dispatch_confirmation_guard,
        )
        print(
            "Refused final paper PyWarpX execution; "
            f"status={payload['status']} cases={payload['case_count']} "
            f"blockers={len(payload.get('launch_blockers', []))}"
        )
        raise SystemExit(2)

    pywarpx_environment = probe_pywarpx_environment()
    case_payloads = [
        build_case_dry_run(
            case,
            pywarpx_environment=pywarpx_environment,
            output_dir=args.output_dir,
        )
        for case in selected_cases
    ]
    validation_errors = [
        f"{case['case_id']}: {error}"
        for case in case_payloads
        for error in (
            case["schedule"]["errors"] + case["warpx_rz_template"]["errors"]
        )
    ]
    ready_case_count = sum(
        1
        for case in case_payloads
        if case["status"] == "dry_run_ready_not_executable_final_run"
    )
    total_schedule_rows = sum(int(case["schedule"]["row_count"]) for case in case_payloads)
    pilot_summary = load_guarded_pilot_summary(args.output_dir)
    pilot_ready = (
        pilot_summary.get("status") == PILOT_READY_STATUS
        and pilot_summary.get("execution_mode") == PILOT_EXECUTION_MODE
        and int(pilot_summary.get("validation_error_count", -1)) == 0
        and pilot_summary.get("driver_execute_path_exercised") is True
        and pilot_summary.get("output_package_rehearsal_ready") is True
        and pilot_summary.get("output_package_rehearsal_sampled_schedule_only") is True
        and pilot_summary.get("output_package_rehearsal_final_run_validated") is False
        and pilot_summary.get("output_package_rehearsal_launch_allowed") is False
        and pilot_summary.get("full_schedule_output_package_rehearsal_ready") is True
        and pilot_summary.get("full_schedule_output_package_rehearsal_status")
        == FULL_SCHEDULE_OUTPUT_PACKAGE_REHEARSAL_STATUS
        and pilot_summary.get(
            "full_schedule_output_package_rehearsal_full_schedule_bookkeeping"
        )
        is True
        and pilot_summary.get(
            "full_schedule_output_package_rehearsal_physics_values_are_schema_rehearsal"
        )
        is True
        and pilot_summary.get(
            "full_schedule_output_package_rehearsal_final_run_validated"
        )
        is False
        and pilot_summary.get("full_schedule_output_package_rehearsal_launch_allowed")
        is False
        and pilot_summary.get("final_particle_grid_bound") is False
        and pilot_summary.get("final_run_validated") is False
        and pilot_summary.get("launch_allowed") is False
    )
    single_case_pilot_summary = load_single_case_final_path_pilot_summary(
        args.output_dir
    )
    single_case_final_path_pilot_ready = (
        single_case_pilot_summary.get("status")
        == SINGLE_CASE_FINAL_PATH_PILOT_READY_STATUS
        and single_case_pilot_summary.get("execution_mode")
        == SINGLE_CASE_FINAL_PATH_PILOT_EXECUTION_MODE
        and int_value(single_case_pilot_summary.get("case_count"), -1) == 1
        and int_value(single_case_pilot_summary.get("validation_error_count"), -1)
        == 0
        and single_case_pilot_summary.get("native_combined_binding_sample_ready")
        is True
        and single_case_pilot_summary.get("paper_geometry_grid_coupling_ready")
        is True
        and single_case_pilot_summary.get("paper_geometry_output_package_ready")
        is True
        and int_value(
            single_case_pilot_summary.get("paper_geometry_schedule_rows_streamed"), -1
        )
        == 10_000
        and int_value(
            single_case_pilot_summary.get("paper_geometry_max_rows_buffered_at_once"),
            2,
        )
        <= 1
        and single_case_pilot_summary.get("single_real_electron_records_used")
        is False
        and single_case_pilot_summary.get("final_particle_grid_bound") is False
        and single_case_pilot_summary.get("final_run_validated") is False
        and single_case_pilot_summary.get("launch_allowed") is False
    )
    final_paper_refusal = write_final_paper_refusal(
        selected_cases,
        output_dir=args.output_dir,
        contract_path=args.contract_json,
    )
    final_paper_guard_ready = (
        final_paper_refusal.get("status") == FINAL_PAPER_REFUSAL_STATUS
        and final_paper_refusal.get("launch_allowed") is False
        and final_paper_refusal.get("refusal_expected") is True
        and final_paper_refusal.get("dispatch_entrypoint_symbol_present") is True
        and final_paper_refusal.get("dispatch_entrypoint_guard_ready") is True
        and final_paper_refusal.get("dispatch_entrypoint_launch_callable_now") is False
        and final_paper_refusal.get("would_allocate_simulation_arrays") is False
        and final_paper_refusal.get("would_write_final_solver_provenance") is False
        and final_paper_refusal.get("final_run_validated") is False
    )
    adapter_contract_smoke = write_adapter_contract_smoke(args.output_dir)
    adapter_contract_smoke_ready = (
        adapter_contract_smoke.get("status") == ADAPTER_CONTRACT_SMOKE_STATUS
        and int(adapter_contract_smoke.get("adapter_contract_count", 0) or 0) == 6
        and int(
            adapter_contract_smoke.get(
                "adapter_contract_function_invoked_count", 0
            )
            or 0
        )
        == 6
        and int(adapter_contract_smoke.get("adapter_contract_ready_count", 0) or 0)
        == 6
        and int(adapter_contract_smoke.get("adapter_callable_now_count", -1)) == 0
        and int(
            adapter_contract_smoke.get("contract_attempts_execution_count", -1)
        )
        == 0
        and int(adapter_contract_smoke.get("validation_error_count", -1)) == 0
        and adapter_contract_smoke.get("final_particle_grid_bound") is False
        and adapter_contract_smoke.get("final_run_validated") is False
        and adapter_contract_smoke.get("launch_allowed") is False
        and adapter_contract_smoke.get("would_start_warpx") is False
        and adapter_contract_smoke.get("would_allocate_simulation_arrays") is False
        and adapter_contract_smoke.get("would_write_final_solver_provenance") is False
        and adapter_contract_smoke.get("would_promote_manifest") is False
    )
    status = (
        "dry_run_scaffold_ready_not_executable_final_runs"
        if ready_case_count == len(case_payloads)
        and not validation_errors
        and pywarpx_environment.get("required_callbacks_present") is True
        and adapter_contract_smoke_ready
        else "dry_run_scaffold_incomplete"
    )
    adapter_contracts = final_bound_surface_adapter_records()
    summary = {
        "description": "PyWarpX dry-run execution scaffold for Gourbin 2024 final cases.",
        "generated_by": "scripts/gourbin_pywarpx_final_driver.py",
        "status": status,
        "scope": "dry_run_only_not_executable_final_solver_not_paper_promotion",
        "contract_path": workspace_path(args.contract_json),
        "case_count": len(case_payloads),
        "ready_case_count": ready_case_count,
        "validation_error_count": len(validation_errors),
        "validation_errors": validation_errors,
        "total_schedule_rows_streamed": total_schedule_rows,
        "max_rows_buffered_at_once": 1,
        "single_real_electron_records_used": False,
        "source_rows_are_macro_particles": True,
        "guarded_execute_modes": [
            PILOT_EXECUTION_MODE,
            SINGLE_CASE_FINAL_PATH_PILOT_EXECUTION_MODE,
            FINAL_PAPER_EXECUTION_MODE,
        ],
        "final_binding_driver_surface_count": len(
            FINAL_BINDING_DRIVER_SURFACE_REGISTRY
        ),
        "final_binding_driver_surfaces_final_bound": False,
        "final_binding_driver_surface_registry": FINAL_BINDING_DRIVER_SURFACE_REGISTRY,
        "final_bound_surface_adapter_contract_count": len(adapter_contracts),
        "final_bound_surface_adapter_contract_ready_count": len(
            [
                item
                for item in adapter_contracts
                if item.get("adapter_contract_ready") is True
            ]
        ),
        "final_bound_surface_adapter_callable_now_count": len(
            [
                item
                for item in adapter_contracts
                if item.get("adapter_callable_now") is True
            ]
        ),
        "final_bound_surface_adapter_contracts": adapter_contracts,
        "final_bound_adapter_contract_smoke_summary_path": workspace_path(
            adapter_contract_smoke_summary_path(args.output_dir)
        ),
        "final_bound_adapter_contract_smoke_ready": adapter_contract_smoke_ready,
        "final_bound_adapter_contract_smoke_status": adapter_contract_smoke.get(
            "status", "missing"
        ),
        "final_bound_adapter_contract_smoke_function_invoked_count": (
            adapter_contract_smoke.get(
                "adapter_contract_function_invoked_count", "missing"
            )
        ),
        "final_bound_adapter_contract_smoke_ready_count": (
            adapter_contract_smoke.get("adapter_contract_ready_count", "missing")
        ),
        "final_bound_adapter_contract_smoke_callable_now_count": (
            adapter_contract_smoke.get("adapter_callable_now_count", "missing")
        ),
        "final_bound_adapter_contract_smoke_attempts_execution_count": (
            adapter_contract_smoke.get(
                "contract_attempts_execution_count", "missing"
            )
        ),
        "final_bound_adapter_contract_smoke_validation_error_count": (
            adapter_contract_smoke.get("validation_error_count", "missing")
        ),
        "final_bound_adapter_contract_smoke_final_particle_grid_bound": (
            adapter_contract_smoke.get("final_particle_grid_bound", "missing")
        ),
        "final_bound_adapter_contract_smoke_launch_allowed": (
            adapter_contract_smoke.get("launch_allowed", "missing")
        ),
        "final_paper_post_clearance_dispatch_contract": (
            FINAL_PAPER_POST_CLEARANCE_DISPATCH_CONTRACT
        ),
        "final_paper_post_clearance_dispatch_target": (
            FINAL_PAPER_POST_CLEARANCE_DISPATCH_TARGET
        ),
        "final_paper_post_clearance_dispatch_target_symbol_present": True,
        "final_paper_post_clearance_dispatch_contract_ready": True,
        "final_paper_post_clearance_dispatch_target_callable_now": False,
        "final_paper_post_clearance_dispatch_entrypoint_guard_ready": True,
        "final_paper_post_clearance_dispatch_entrypoint_launch_callable_now": False,
        "final_paper_post_clearance_dispatch_entrypoint_refuses_without_prelaunch_clearance": True,
        "final_paper_post_clearance_dispatch_attempted": False,
        "pywarpx_python_executable": sys.executable,
        "guarded_pilot_execute_command": guarded_pilot_invocation(),
        "guarded_pilot_execution_summary_path": (
            workspace_path(pilot_summary_path(args.output_dir))
        ),
        "guarded_pilot_execution_ready": pilot_ready,
        "guarded_pilot_execution_status": pilot_summary.get("status", "missing"),
        "guarded_pilot_execution_mode": pilot_summary.get(
            "execution_mode", "missing"
        ),
        "guarded_pilot_macro_particles": pilot_summary.get(
            "macro_particle_records_injected", "missing"
        ),
        "guarded_pilot_output_package_rehearsal_ready": pilot_summary.get(
            "output_package_rehearsal_ready", "missing"
        ),
        "guarded_pilot_output_package_rehearsal_status": pilot_summary.get(
            "output_package_rehearsal_status", "missing"
        ),
        "guarded_pilot_output_package_rehearsal_summary_path": pilot_summary.get(
            "output_package_rehearsal_summary_path", "missing"
        ),
        "guarded_pilot_output_package_rehearsal_case_count": pilot_summary.get(
            "output_package_rehearsal_case_count", "missing"
        ),
        "guarded_pilot_output_package_rehearsal_required_file_count": (
            pilot_summary.get(
                "output_package_rehearsal_required_file_count", "missing"
            )
        ),
        "guarded_pilot_output_package_rehearsal_sampled_schedule_only": (
            pilot_summary.get(
                "output_package_rehearsal_sampled_schedule_only", "missing"
            )
        ),
        "guarded_pilot_full_schedule_output_package_rehearsal_ready": (
            pilot_summary.get(
                "full_schedule_output_package_rehearsal_ready", "missing"
            )
        ),
        "guarded_pilot_full_schedule_output_package_rehearsal_status": (
            pilot_summary.get(
                "full_schedule_output_package_rehearsal_status", "missing"
            )
        ),
        "guarded_pilot_full_schedule_output_package_rehearsal_summary_path": (
            pilot_summary.get(
                "full_schedule_output_package_rehearsal_summary_path", "missing"
            )
        ),
        "guarded_pilot_full_schedule_output_package_rehearsal_case_count": (
            pilot_summary.get(
                "full_schedule_output_package_rehearsal_case_count", "missing"
            )
        ),
        "guarded_pilot_full_schedule_output_package_rehearsal_required_file_count": (
            pilot_summary.get(
                "full_schedule_output_package_rehearsal_required_file_count",
                "missing",
            )
        ),
        "guarded_pilot_full_schedule_output_package_rehearsal_total_seed_schedule_rows": (
            pilot_summary.get(
                "full_schedule_output_package_rehearsal_total_seed_schedule_rows",
                "missing",
            )
        ),
        "guarded_pilot_full_schedule_output_package_rehearsal_full_schedule_bookkeeping": (
            pilot_summary.get(
                "full_schedule_output_package_rehearsal_full_schedule_bookkeeping",
                "missing",
            )
        ),
        "guarded_pilot_full_schedule_output_package_rehearsal_physics_values_are_schema_rehearsal": (
            pilot_summary.get(
                "full_schedule_output_package_rehearsal_physics_values_are_schema_rehearsal",
                "missing",
            )
        ),
        "guarded_pilot_final_particle_grid_bound": pilot_summary.get(
            "final_particle_grid_bound", "missing"
        ),
        "guarded_pilot_final_run_validated": pilot_summary.get(
            "final_run_validated", "missing"
        ),
        "guarded_pilot_launch_allowed": pilot_summary.get(
            "launch_allowed", "missing"
        ),
        "single_case_final_path_pilot_command": single_case_final_path_pilot_invocation(),
        "single_case_final_path_pilot_summary_path": workspace_path(
            single_case_final_path_pilot_summary_path(args.output_dir)
        ),
        "single_case_final_path_pilot_ready": single_case_final_path_pilot_ready,
        "single_case_final_path_pilot_status": single_case_pilot_summary.get(
            "status", "missing"
        ),
        "single_case_final_path_pilot_case_id": single_case_pilot_summary.get(
            "case_id", "missing"
        ),
        "single_case_final_path_pilot_native_binding_ready": (
            single_case_pilot_summary.get(
                "native_combined_binding_sample_ready", "missing"
            )
        ),
        "single_case_final_path_pilot_grid_coupling_ready": (
            single_case_pilot_summary.get(
                "paper_geometry_grid_coupling_ready", "missing"
            )
        ),
        "single_case_final_path_pilot_output_package_ready": (
            single_case_pilot_summary.get(
                "paper_geometry_output_package_ready", "missing"
            )
        ),
        "single_case_final_path_pilot_sampled_binding_macro_particles": (
            single_case_pilot_summary.get("sampled_binding_macro_particles", "missing")
        ),
        "single_case_final_path_pilot_schedule_rows_streamed": (
            single_case_pilot_summary.get(
                "paper_geometry_schedule_rows_streamed", "missing"
            )
        ),
        "single_case_final_path_pilot_rz_cells": single_case_pilot_summary.get(
            "paper_geometry_rz_cells", "missing"
        ),
        "single_case_final_path_pilot_final_particle_grid_bound": (
            single_case_pilot_summary.get("final_particle_grid_bound", "missing")
        ),
        "single_case_final_path_pilot_final_run_validated": (
            single_case_pilot_summary.get("final_run_validated", "missing")
        ),
        "single_case_final_path_pilot_launch_allowed": (
            single_case_pilot_summary.get("launch_allowed", "missing")
        ),
        "final_paper_execute_guard_command": driver_invocation(
            "all", FINAL_PAPER_EXECUTION_MODE
        ),
        "final_paper_execute_guard_summary_path": workspace_path(
            final_paper_refusal_summary_path(args.output_dir)
        ),
        "final_paper_execute_guard_ready": final_paper_guard_ready,
        "final_paper_execute_guard_status": final_paper_refusal.get(
            "status", "missing"
        ),
        "final_paper_execute_guard_resource_admission_status": (
            final_paper_refusal.get("resource_admission_guard_status", "missing")
        ),
        "final_paper_execute_guard_resource_admission_allowed": (
            final_paper_refusal.get("resource_admission_allowed", False)
        ),
        "final_paper_execute_guard_approval_token_present": (
            final_paper_refusal.get("approval_token_present", False)
        ),
        "final_paper_execute_guard_dispatch_confirmation_status": (
            final_paper_refusal.get("dispatch_confirmation_guard_status", "missing")
        ),
        "final_paper_execute_guard_dispatch_confirmation_allowed": (
            final_paper_refusal.get("dispatch_confirmation_allowed", False)
        ),
        "final_paper_execute_guard_dispatch_confirmation_token_present": (
            final_paper_refusal.get("dispatch_confirmation_token_present", False)
        ),
        "final_paper_execute_guard_real_run_confirmation_required": (
            final_paper_refusal.get("real_run_confirmation_required", True)
        ),
        "final_paper_execute_guard_real_run_confirmation_present": (
            final_paper_refusal.get("real_run_confirmation_present", False)
        ),
        "final_paper_execute_guard_exit_code": 2,
        "final_paper_execute_guard_launch_allowed": final_paper_refusal.get(
            "launch_allowed", "missing"
        ),
        "final_paper_execute_guard_launch_allowed_after_prelaunch_clearance": (
            final_paper_refusal.get(
                "launch_allowed_after_prelaunch_clearance", "missing"
            )
        ),
        "final_paper_execute_guard_prelaunch_blockers_block_launch": (
            final_paper_refusal.get("prelaunch_blockers_block_launch", "missing")
        ),
        "final_paper_execute_guard_postrun_promotion_blockers_block_launch": (
            final_paper_refusal.get(
                "postrun_promotion_blockers_block_launch", "missing"
            )
        ),
        "final_paper_execute_guard_refusal_expected": final_paper_refusal.get(
            "refusal_expected", "missing"
        ),
        "final_paper_execute_guard_blockers": final_paper_refusal.get(
            "launch_blockers", []
        ),
        "final_paper_execute_guard_prelaunch_blockers": final_paper_refusal.get(
            "prelaunch_blockers", []
        ),
        "final_paper_execute_guard_postrun_promotion_blockers": (
            final_paper_refusal.get("postrun_promotion_blockers", [])
        ),
        "final_paper_execute_guard_runtime_binding_evidence_blockers": (
            final_paper_refusal.get("runtime_binding_evidence_blockers", [])
        ),
        "final_paper_execute_guard_runtime_binding_evidence_blocker_count": (
            final_paper_refusal.get("runtime_binding_evidence_blocker_count", 0)
        ),
        "final_paper_execute_guard_blocker_phase_counts": final_paper_refusal.get(
            "blocker_phase_counts", {}
        ),
        "final_paper_execute_mode_available": False,
        "final_paper_execute_current_status": final_paper_refusal.get(
            "status", "missing"
        ),
        "pywarpx_environment": pywarpx_environment,
        "final_runtime_hooks_reference_ready_not_executable": (
            FINAL_RUNTIME_HOOKS_REFERENCE_READY_NOT_EXECUTABLE
        ),
        "cases": case_payloads,
    }
    summary_path = args.output_dir / "execution_scaffold_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    write_csv(args.output_dir / "execution_scaffold_cases.csv", case_payloads)
    write_readme(args.output_dir / "README.md", summary)
    print(
        "Wrote PyWarpX final-driver dry-run scaffold; "
        f"status={status} cases={len(case_payloads)} "
        f"ready={ready_case_count} validation_errors={len(validation_errors)}"
    )


if __name__ == "__main__":
    main()
