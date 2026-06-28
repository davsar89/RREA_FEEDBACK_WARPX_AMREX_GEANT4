"""Validate that the Gourbin final path is AMReX/WarpX field-solver bound.

This is a static/preflight validator.  It does not launch WarpX and does not
promote results.  Its purpose is to reject the known non-final patterns before
any OLIVIA run: particle-only external fields, parsed RZ external fields,
disabled deposition, reduced-model provenance, or Python field overwrites.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
from typing import Any

try:
    from gourbin_final_selector import (
        DEFAULT_SELECTOR,
        expected_case_ids,
        load_selected_physics,
        selected_manifest_path,
        selected_template_dir,
        validate_selected_manifest,
    )
except ModuleNotFoundError:
    _ROOT_FOR_SELECTOR = Path(__file__).resolve().parents[1]
    DEFAULT_SELECTOR = _ROOT_FOR_SELECTOR / "cases/gourbin_2024/final_selected_physics_manifest.json"

    def load_selected_physics(path: Path) -> dict[str, Any]:
        if not path.exists():
            return {}
        payload = json.loads(path.read_text(encoding="utf-8"))
        try:
            selector_path = str(path.resolve().relative_to(_ROOT_FOR_SELECTOR)).replace("\\", "/")
        except (OSError, ValueError):
            selector_path = str(path)
        payload["_selector_path"] = selector_path
        payload["_selector_sha256"] = sha256_file(path) if "sha256_file" in globals() else hashlib.sha256(path.read_bytes()).hexdigest()
        return payload

    def selected_template_dir(selector: dict[str, Any]) -> Path:
        rel = selector.get("template_dir", "cases/gourbin_2024/amrex_final_templates")
        return _ROOT_FOR_SELECTOR / str(rel)

    def selected_manifest_path(selector: dict[str, Any]) -> Path:
        rel = selector.get("interaction_table_manifest", "")
        return _ROOT_FOR_SELECTOR / str(rel) if rel else Path()

    def expected_case_ids(selector: dict[str, Any]) -> list[str]:
        return list(selector.get("expected_case_ids", []))

    def validate_selected_manifest(selector: dict[str, Any]) -> list[str]:
        issues: list[str] = []
        if not selector:
            issues.append("selected_physics_manifest_missing_or_empty")
        return issues


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_TEMPLATE_DIR = ROOT / "cases" / "gourbin_2024" / "amrex_final_templates"
DEFAULT_BUNDLE = ROOT / "docs" / "GOURBIN_2024_AMREX_CODE_BUNDLE.md"
DEFAULT_OUTPUT = ROOT / "runs_gourbin_2024" / "amrex_final_requirements_validation.json"
SMOKE_TABLE_MANIFEST = ROOT / "native_amrex_gourbin/tables/smoke/manifest.json"
RREA_MC_PIC_V2_MANIFEST = ROOT / "gourbin_rrea_mc_pic_v2_table_set/manifest.rrea_mc_pic_v2.json"
RREA_MC_PIC_V3_MANIFEST = (
    ROOT
    / "gourbin_rrea_mc_pic_v3_photon_feedback_table_set"
    / "manifest.rrea_mc_pic_v3_photon_feedback.json"
)
RREA_MC_PIC_V4_MANIFEST = (
    ROOT
    / "gourbin_rrea_mc_pic_v4_full_transport_table_set"
    / "manifest.rrea_mc_pic_v4_full_transport.json"
)
PRODUCTION_TABLE_MANIFEST = RREA_MC_PIC_V2_MANIFEST

V4_OLD_PROXY_FILES = [
    "compton_recoil_energy_cdf_air.csv",
    "compton_scatter_angle_cdf_air.csv",
    "pair_energy_share_cdf_air.csv",
    "pair_angle_cdf_air.csv",
    "photoelectric_electron_energy_air.csv",
    "electron_elastic_transport_mfp_air.csv",
    "positron_elastic_transport_mfp_air.csv",
]

V4_FINAL_READY_STATUSES = {
    "source_anchored_final_candidate",
    "source_anchored_final_candidate_with_corrected_hard_moller_subtraction",
    "source_anchored_final_candidate_with_restricted_collision_basis",
    "corrected_moller_validated",
    "runtime_sampler_final_ready",
    "final_candidate_rate_plus_runtime_sampler",
    "photoelectric_shell_subshell_final_candidate",
    "pair_correlated_kinematic_runtime_final_candidate",
    "validated_final_runtime_model",
}

REQUIRED_SOURCE_FILES = [
    "native_amrex_gourbin/CMakeLists.txt",
    "native_amrex_gourbin/include/gourbin/GourbinAmrexAdvance.H",
    "native_amrex_gourbin/include/gourbin/ConductivityPoissonSolver.H",
    "native_amrex_gourbin/include/gourbin/GourbinFieldInitializer.H",
    "native_amrex_gourbin/include/gourbin/GourbinEventAccumulator.H",
    "native_amrex_gourbin/include/gourbin/GourbinInteractionTables.H",
    "native_amrex_gourbin/include/gourbin/GourbinSeedSchedule.H",
    "native_amrex_gourbin/include/gourbin/LowEnergyFluidState.H",
    "native_amrex_gourbin/src/GourbinAmrexAdvance.cpp",
    "native_amrex_gourbin/src/ConductivityPoissonSolver.cpp",
    "native_amrex_gourbin/src/GourbinFieldInitializer.cpp",
    "native_amrex_gourbin/src/GourbinEventAccumulator.cpp",
    "native_amrex_gourbin/src/GourbinInteractionTables.cpp",
    "native_amrex_gourbin/src/GourbinInteractionTablesSmoke.cpp",
    "native_amrex_gourbin/src/GourbinSeedSchedule.cpp",
    "native_amrex_gourbin/src/LowEnergyFluidState.cpp",
    "native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinWarpXCoupling.H",
    "native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinWarpXCoupling.cpp",
    "native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinAirInteraction.H",
    "native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinAirInteraction.cpp",
    "native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinParticleInteraction.H",
    "native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinParticleInteraction.cpp",
    "native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinRng.H",
    "native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinRng.cpp",
    "scripts/prepare_gourbin_warpx_source.py",
    "scripts/run_gourbin_milestone_b_hardening.py",
    "scripts/validate_gourbin_milestone_b_hardening.py",
]

FORBIDDEN_TEMPLATE_TOKENS = [
    "schema_version = 1",
    "schema_version = 2",
    "native_amrex_gourbin/tables/smoke/manifest.json",
    "gourbin_rrea_mc_pic_v2_table_set/manifest.rrea_mc_pic_v2.json",
    "rrea_per_particle_mc_pic_no_photon_feedback",
    "rrea_mc_pic_v2_no_photon_feedback",
    "gourbin.photon_feedback = disabled",
    "gourbin.photon_feedback = 0",
    "particles.E_external_particle",
    "particles.Ez_external_particle_function",
    "warpx.Ez_external_grid_function",
    "algo.maxwell_solver = none",
    "do_not_deposit = 1",
    "fields_to_plot = Ex Ey Ez",
    "fields_to_plot = Ex Ey Ez rho jx jy jz",
    "particles.species_names = electrons positive_ions negative_ions",
    "positive_ions.do_not_deposit",
    "negative_ions.do_not_deposit",
    "gourbin_weighted_schedule",
    "gourbin.debug_fixed_ionization_source",
    "gourbin.fixed_ionization_source_weight",
    "gourbin.transport_test_mode",
    "gourbin.debug_disable_transport",
    "gourbin.debug_disable_diagnostics",
    "gourbin.debug_skip_poisson_solve",
    "gourbin.debug_disable_field_copyback",
    "gourbin.debug_disable_checkpoint",
    "gourbin.debug_transport_sensitivity_enable",
    "gourbin.debug_scale_electron_collision_loss",
    "gourbin.debug_scale_hard_moller_mfp",
    "gourbin.debug_scale_hard_moller_energy_loss",
    "gourbin.debug_scale_electron_scattering_theta",
    "gourbin.debug_scale_electron_wentzel_mfp",
    "gourbin.debug_scale_hard_moller_secondary_excess_energy",
    "gourbin.force_field_adapters = 1",
    "gourbin.cloud_current_closure = 1",
    "gourbin.debug_uniform_ne_low_m3",
    "gourbin.parsed_external_field",
    "particle_external_field_used_for_acceleration = 1",
    "rrea_electrons.do_not_deposit = 1",
    "rrea_positrons.do_not_deposit = 1",
]

REQUIRED_TEMPLATE_TOKENS = [
    "geometry.dims = RZ",
    "warpx.do_electrostatic = labframe",
    "warpx.poisson_solver = multigrid",
    "algo.current_deposition = esirkepov",
    "particles.species_names = rrea_electrons rrea_photons rrea_positrons",
    "rrea_electrons.species_type = electron",
    "rrea_electrons.do_not_deposit = 0",
    "rrea_electrons.injection_style = none",
    "rrea_photons.species_type = photon",
    "rrea_positrons.species_type = positron",
    "rrea_positrons.do_not_deposit = 0",
    "gourbin.enable = 1",
    "gourbin.seed_species = rrea_electrons",
    "gourbin.electron_species = rrea_electrons",
    "gourbin.photon_species = rrea_photons",
    "gourbin.positron_species = rrea_positrons",
    "gourbin.interaction_table_manifest",
    "gourbin.photon_feedback = 1",
    "gourbin.enable_positron_transport = 1",
    "gourbin.transport_max_optical_depth_per_substep = 0.05",
    "gourbin.transport_table_energy_guard_fraction = 0.9",
    "gourbin.transport_strict_guards = 1",
    "gourbin.rng_seed",
    "gourbin.replace_warpx_poisson = 1",
    "gourbin.field_solver_owner = AMReX_WarpX",
    "gourbin.field_update_method = implicit_conductivity_poisson",
    "gourbin.initial_field_owner = cxx_gourbin_field_initializer",
    "gourbin.low_energy_cutoff_eV = 1000.0",
]

REQUIRED_SOURCE_TOKENS = {
    "native_amrex_gourbin/src/ConductivityPoissonSolver.cpp": [
        "amrex::MLABecLaplacian",
        "amrex::MLMG",
        "linop.setBCoeffs",
        "linop.setLevelBC(lev, optional_level_ptr(state.phi_boundary, lev))",
        "rho(i, j, k)",
        "value -= dt_s * divj",
        "value += rho_external",
        "ConductivityPoissonSolver::Solve",
    ],
    "native_amrex_gourbin/src/LowEnergyFluidState.cpp": [
        "qe * (",
        "electron_mobility_m2_per_vs",
        "eps0 / sigma",
        "UpdateFromIonizationSource",
        "source_attachment_factor",
        "m_s_low_electron",
        "m_s_positive_ion",
        "m_s_direct_negative_ion",
        "ComputeFluidChargeDensity",
    ],
    "native_amrex_gourbin/src/GourbinEventAccumulator.cpp": [
        "GourbinEventAccumulator::AddLowElectronSource",
        "GourbinEventAccumulator::AddPositiveIonSource",
        "GourbinEventAccumulator::AddDirectNegativeIonSource",
        "NormalizeAndSync",
        "volume * dt_s",
    ],
    "native_amrex_gourbin/src/GourbinInteractionTables.cpp": [
        "GourbinSha256File",
        "loglog_linear",
        "energy out of range",
        "strictly increasing",
        "density_ratio",
        "schema_version",
        "electron_moller_secondary_cdf_air",
        "SampleMollerSecondaryEnergy",
        "ElectronEffectiveDrag",
        "ElectronCollisionLoss",
        "secondary energy must be lower than primary",
    ],
    "native_amrex_gourbin/src/GourbinInteractionTablesSmoke.cpp": [
        "ElectronStoppingPower",
        "ElectronIonizationMeanFreePath",
        "log-log midpoint",
    ],
    "native_amrex_gourbin/src/GourbinSeedSchedule.cpp": [
        "GourbinSeedSchedule::Load",
        "sha256_file",
        "weight_real_electrons",
        "std::sort",
    ],
    "native_amrex_gourbin/src/GourbinFieldInitializer.cpp": [
        "GourbinFieldInitializer::InitializePhi",
        "ComputeBackgroundChargeDensity",
        "rho(i, j, k) = -eps0 * laplace_phi",
    ],
    "native_amrex_gourbin/src/GourbinAmrexAdvance.cpp": [
        "GourbinAmrexAdvance::AdvanceOneStep",
        "fluid.UpdateFromIonizationSource",
        "fluid.ComputeConductivity",
        "fluid.FluidChargeDensity",
        "m_rho_total",
        "rho_external.push_back",
        "phi_boundary.push_back",
        "ConductivityPoissonSolver::Solve",
    ],
    "native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinWarpXCoupling.cpp": [
        "GourbinWarpXCoupling::BeforeFieldSolve",
        "replace_warpx_poisson",
        "GourbinAmrexAdvance",
        "GourbinEventAccumulator",
        "GourbinSeedSchedule",
        "AddNParticles",
        "uniqueparticles",
        "m_next_seed_event",
        "m_injected_macro_count",
        "native_seed_particle_count",
        "m_injected_physical_weight",
        "VisMF::Write",
        "VisMF::Read",
        "metadata.json",
        "m_using_field_adapters",
        "CopyWarpXFieldsToAdapters",
        "CopyAdaptersToWarpXFields",
        "m_rho_pic_old_initialized",
        "AllRhoPicOldInitialized",
        "rho_pic_old_initialized",
        "force_field_adapters",
        "WriteCheckpoint",
        "ReadCheckpoint",
        "AccumulateIonizationEvent",
        "LowElectronSourceRate",
        "PositiveIonSourceRate",
        "interaction_table_manifest",
        "interaction_table_manifest_sha256",
        "CreateKineticElectron",
        "CreatePhoton",
        "RecordPhotonInteraction",
        "transport_energy_loss_eV",
        "GatherFieldRZ",
        "AccumulateLowEnergyElectron",
        "RefreshNativeParticleCounts",
        "cloud_current_closure",
        "ApplyCloudCurrentClosure",
        "debug_uniform_ne_low_m3",
        "ApplyDebugUniformLowEnergyDensity",
        "field_fraction_mean_0_400m_",
        "field_fraction_sigma_weighted_0_400m_",
        "source_low_electron_relative_error",
        "rho_fluid_charge_balance_relative_error",
        "predicted_abs_e_decay_v_m_s",
    ],
    "native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinAirInteraction.cpp": [
        "GourbinAirInteraction::Apply",
        "debug_fixed_ionization_source",
        "gourbin.fixed_ionization_source_weight requires",
        "AccumulateIonizationEvent",
        "m_particle_interaction.Apply",
    ],
    "native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinParticleInteraction.cpp": [
        "IsRreaMcPicV2",
        "WarpXParIter",
        "ElectronEffectiveDrag",
        "ElectronCollisionLoss",
        "ElectronHardMollerMeanFreePath",
        "SampleMollerSecondaryEnergy",
        "ElectronMultipleScatteringThetaRms",
        "RunawayThresholdField",
        "deleteInvalidParticles",
        "CreateKineticElectron",
        "AccumulateLowEnergyElectron",
        "above_cutoff",
        "below_cutoff",
    ],
    "native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinRng.cpp": [
        "counter_splitmix64_v1",
        "Uniform01",
    ],
    "scripts/prepare_gourbin_warpx_source.py": [
        "add_subdirectory(Source/Gourbin)",
        "GOURBIN_AMREX_OVERLAY",
        "ComputeSpaceChargeField",
        "InjectScheduledSeeds",
        "WriteCheckpoint",
        "ReadCheckpoint",
        "getdt(0)",
        "getistep(0)",
        "gett_new(0)",
    ],
    "scripts/run_gourbin_milestone_b_hardening.py": [
        "mpi_seed_uniqueness",
        "restart_equivalence",
        "adapter_layout",
        "native_rrea_electrons_count=3",
        "gourbin.replace_warpx_poisson=0",
        "native_seed_uniqueness_without_gourbin_poisson_replacement",
        "EXPECTED_WEIGHT = 6.0e6",
    ],
    "scripts/validate_gourbin_milestone_b_hardening.py": [
        "smoke_schedule_duplicate_header",
        "m_rho_pic_old_initialized",
        "amrex_milestone_b_hardening_static_passed",
    ],
}

FORBIDDEN_SOURCE_TOKENS = {
    "native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinParticleInteraction.cpp": [
        "active_electron_weight =\n            coupling.InjectedPhysicalWeight() + coupling.KineticSecondaryWeight()",
        "kinetic_fraction = amrex::Real(0.05)",
        "table_driven_milestone_c",
    ],
}

MILESTONE_C_REQUIRED_FILES = [
    "native_amrex_gourbin/tables/smoke/manifest.json",
    "native_amrex_gourbin/src/GourbinInteractionTablesSmoke.cpp",
    "native_amrex_gourbin/tables/smoke/electron_loss_air.csv",
    "native_amrex_gourbin/tables/smoke/positron_loss_air.csv",
    "native_amrex_gourbin/tables/smoke/electron_ionization_air.csv",
    "native_amrex_gourbin/tables/smoke/bremsstrahlung_air.csv",
    "native_amrex_gourbin/tables/smoke/photon_interactions_air.csv",
    "gourbin_rrea_mc_pic_v2_table_set/manifest.rrea_mc_pic_v2.json",
    "gourbin_rrea_mc_pic_v2_table_set/mc_tables/electron_collision_loss_air.csv",
    "gourbin_rrea_mc_pic_v2_table_set/mc_tables/electron_effective_drag_air.csv",
    "gourbin_rrea_mc_pic_v2_table_set/mc_tables/electron_ion_pair_mfp_air.csv",
    "gourbin_rrea_mc_pic_v2_table_set/mc_tables/electron_moller_secondary_cdf_air.csv",
    "gourbin_rrea_mc_pic_v2_table_set/mc_tables/electron_elastic_transport_mfp_air.csv",
    "gourbin_rrea_mc_pic_v2_table_set/mc_tables/electron_multiple_scattering_air.csv",
    "gourbin_rrea_mc_pic_v2_table_set/mc_tables/electron_runaway_threshold_air.csv",
    "gourbin_rrea_mc_pic_v2_table_set/scripts/validate_rrea_mc_pic_v2_tables.py",
    "scripts/build_gourbin_production_tables.py",
    "scripts/validate_gourbin_production_tables.py",
    "scripts/analyze_gourbin_self_field_collapse.py",
    "scripts/summarize_gourbin_self_field_final.py",
    "cases/gourbin_2024/amrex_smoke/gourbin_transport/inputs",
    "cases/gourbin_2024/amrex_smoke/gourbin_transport/one_seed_schedule.csv",
    "cluster/olivia/slurm_gourbin_milestone_c_transport_smoke.sbatch",
    "cluster/olivia/slurm_gourbin_2024_two_rate_pilot.sbatch",
    "cluster/olivia/slurm_gourbin_2024_self_field_final_array.sbatch",
    "scripts/run_gourbin_milestone_c_transport_smoke.py",
    "scripts/validate_gourbin_milestone_c_transport.py",
    "docs/MILESTONE_C_LOCAL_VALIDATION_RESULT.md",
    "docs/MILESTONE_C_OLIVIA_VALIDATION_RESULT.md",
]

V3_PHOTON_FEEDBACK_REQUIRED_FILES = [
    "gourbin_rrea_mc_pic_v3_photon_feedback_table_set/manifest.rrea_mc_pic_v3_photon_feedback.json",
    "gourbin_rrea_mc_pic_v3_photon_feedback_table_set/inventory.sha256.json",
    "gourbin_rrea_mc_pic_v3_photon_feedback_table_set/README.md",
    "gourbin_rrea_mc_pic_v3_photon_feedback_table_set/source_data/estar_dry_air_curated.csv",
    "gourbin_rrea_mc_pic_v3_photon_feedback_table_set/source_data/xcom_dry_air_curated.csv",
    "gourbin_rrea_mc_pic_v3_photon_feedback_table_set/source_data/grrr_reference_constants.json",
    "gourbin_rrea_mc_pic_v3_photon_feedback_table_set/mc_tables/photon_channel_probabilities_air.csv",
    "gourbin_rrea_mc_pic_v3_photon_feedback_table_set/mc_tables/compton_recoil_energy_cdf_air.csv",
    "gourbin_rrea_mc_pic_v3_photon_feedback_table_set/mc_tables/photoelectric_electron_energy_air.csv",
    "gourbin_rrea_mc_pic_v3_photon_feedback_table_set/mc_tables/pair_energy_share_cdf_air.csv",
    "gourbin_rrea_mc_pic_v3_photon_feedback_table_set/scripts/build_gourbin_grrr_reference_tables.py",
    "gourbin_rrea_mc_pic_v3_photon_feedback_table_set/scripts/build_gourbin_v3_photon_feedback_tables.py",
    "gourbin_rrea_mc_pic_v3_photon_feedback_table_set/scripts/validate_gourbin_photon_feedback_tables.py",
    "cases/gourbin_2024/amrex_smoke/gourbin_v3_photon_feedback/inputs",
    "cases/gourbin_2024/amrex_smoke/gourbin_v3_photon_feedback/one_seed_schedule.csv",
    "cases/gourbin_2024/amrex_smoke/gourbin_local_quench/inputs",
    "cases/gourbin_2024/amrex_smoke/gourbin_local_quench/empty_seed_schedule.csv",
    "scripts/run_gourbin_v3_photon_feedback_smoke.py",
    "scripts/run_gourbin_local_field_quench_validation.py",
    "cluster/olivia/slurm_gourbin_v3_photon_feedback_smoke.sbatch",
    "cluster/olivia/slurm_gourbin_local_field_quench_validation.sbatch",
    "cluster/olivia/slurm_gourbin_v3_two_rate_pilot.sbatch",
    "cluster/olivia/slurm_gourbin_v3_self_field_final_array.sbatch",
    "cases/gourbin_2024/final_selected_physics_manifest.json",
    "cases/gourbin_2024/amrex_final_templates/amrex_final_template_manifest.json",
    "docs/GOURBIN_V3_PHOTON_FEEDBACK_TABLE_REVIEW.md",
    "docs/GOURBIN_V3_PHOTON_FEEDBACK_IMPLEMENTATION.md",
    "docs/GOURBIN_V3_FINAL_PATH_STATUS.md",
]

V3_FORBIDDEN_TEMPLATE_TOKENS = [
    "rrea_per_particle_mc_pic_no_photon_feedback",
    "gourbin.photon_feedback = disabled",
    "schema_version = 2",
    "gourbin.debug_fixed_ionization_source",
    "gourbin.fixed_ionization_source_weight",
    "gourbin.transport_test_mode",
]

V3_REQUIRED_TEMPLATE_TOKENS = [
    "gourbin.transport_model = rrea_mc_pic_v3_photon_feedback",
    "gourbin.photon_feedback = 1",
    "gourbin.enable_positron_transport = 1",
    "gourbin_rrea_mc_pic_v3_photon_feedback_table_set/manifest.rrea_mc_pic_v3_photon_feedback.json",
    "particles.species_names = rrea_electrons rrea_photons rrea_positrons",
    "rrea_photons.species_type = photon",
    "rrea_positrons.species_type = positron",
    "gourbin.enable_particle_thinning = 1",
    "gourbin.max_photon_macros",
    "gourbin.preserve_energy_budget = 1",
    "gourbin.transport_max_optical_depth_per_substep = 0.05",
    "gourbin.transport_strict_guards = 1",
]

V4_REQUIRED_TEMPLATE_TOKENS = [
    "gourbin.transport_model = rrea_mc_pic_v4_full_transport",
    "gourbin.photon_feedback = 1",
    "gourbin.enable_positron_transport = 1",
    "gourbin_rrea_mc_pic_v4_full_transport_table_set/manifest.rrea_mc_pic_v4_full_transport.json",
    "particles.species_names = rrea_electrons rrea_photons rrea_positrons",
    "rrea_photons.species_type = photon",
    "rrea_positrons.species_type = positron",
    "gourbin.transport_max_optical_depth_per_substep = 0.05",
    "gourbin.transport_strict_guards = 1",
]

MILESTONE_B_REQUIRED_FILES = [
    "cases/gourbin_2024/amrex_smoke/gourbin_enabled/inputs",
    "cases/gourbin_2024/amrex_smoke/gourbin_enabled/three_seed_schedule.csv",
    "cluster/olivia/slurm_gourbin_milestone_b_hardening.sbatch",
    "scripts/run_gourbin_milestone_b_hardening.py",
    "scripts/validate_gourbin_milestone_b_hardening.py",
    "docs/MILESTONE_B_OLIVIA_SMOKE_RESULT.md",
]

MILESTONE_B_FORBIDDEN_SOURCE_TOKENS = {
    "native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinWarpXCoupling.cpp": [
        "Final promotion remains blocked until this function creates",
        "amrex::ignore_unused(step, time_s, dt_s);",
    ],
}

MILESTONE_B_REQUIRED_SMOKE_TOKENS = [
    "gourbin.enable = 1",
    "gourbin.replace_warpx_poisson = 1",
    "gourbin.debug_fixed_ionization_source = 1",
    "gourbin.fixed_ionization_source_weight = 1.0e6",
    "max_step = 1",
    "gourbin.diag_interval = 1",
    "rrea_electrons.injection_style = none",
]

FINAL_PHYSICS_EVIDENCE_FILES = [
    "docs/GOURBIN_V3_PHOTON_FEEDBACK_TABLE_REVIEW.md",
    "docs/GOURBIN_V3_FINAL_PILOT_RESULT.md",
    "docs/GOURBIN_V3_FINAL_OLIVIA_RUN_RESULT.md",
    "docs/GOURBIN_V3_SELF_FIELD_COLLAPSE_1E17_FINAL_REPORT.md",
    "docs/GOURBIN_V3_SELF_FIELD_COLLAPSE_ANALYSIS.json",
    "docs/GOURBIN_LOCAL_FIELD_QUENCH_VALIDATION_RESULT.md",
    "docs/self_field_collapse_1e17_summary.csv",
    "docs/self_field_collapse_1e17_summary.json",
]

SMOKE_TABLE_SOURCE_MARKERS = [
    "smoke",
    "synthetic",
    "replace_before_final_production",
    "deterministic_smoke_table",
]

FORBIDDEN_PROVENANCE_VALUES = {
    "particle_external_field_used_for_acceleration": True,
    "python_field_overwrite_used": True,
    "parsed_rz_external_field_used": True,
    "debug_transport_sensitivity_active": 1,
}

REQUIRED_PROVENANCE_VALUES = {
    "field_solver_owner": "AMReX/WarpX",
    "field_update_method": "implicit_conductivity_poisson",
    "all_final_species_deposit": True,
}


def workspace_path(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(ROOT))
    except (OSError, ValueError):
        return str(path)


def load_json(path: Path) -> dict[str, Any]:
    if not path.exists():
        return {}
    return json.loads(path.read_text(encoding="utf-8"))


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def has_exact_line(path: Path, expected: str) -> bool:
    if not path.exists():
        return False
    return any(
        line.strip() == expected
        for line in path.read_text(encoding="utf-8").splitlines()
    )


def validate_sources() -> list[str]:
    issues: list[str] = []
    for rel in REQUIRED_SOURCE_FILES:
        if not (ROOT / rel).exists():
            issues.append(f"required_source_missing:{rel}")
    for rel, tokens in REQUIRED_SOURCE_TOKENS.items():
        path = ROOT / rel
        if not path.exists():
            continue
        text = path.read_text(encoding="utf-8")
        for token in tokens:
            if token not in text:
                issues.append(f"required_source_token_missing:{rel}:{token}")
    for rel, tokens in FORBIDDEN_SOURCE_TOKENS.items():
        path = ROOT / rel
        if not path.exists():
            continue
        text = path.read_text(encoding="utf-8")
        for token in tokens:
            if token in text:
                issues.append(f"forbidden_source_token:{rel}:{token}")
    return issues


def validate_templates(
    template_dir: Path,
    *,
    require_photon_feedback: bool = False,
    selector: dict[str, Any] | None = None,
) -> list[str]:
    issues: list[str] = []
    expected_cases = expected_case_ids(selector) if selector else []
    if selector:
        expected_template_dir = selected_template_dir(selector)
        try:
            if template_dir.resolve() != expected_template_dir.resolve():
                issues.append(
                    "template_dir_not_selected:"
                    f"{workspace_path(template_dir)}:{workspace_path(expected_template_dir)}"
                )
        except OSError:
            issues.append(f"template_dir_unresolvable:{workspace_path(template_dir)}")
    manifest_name = "amrex_final_template_manifest.json"
    if selector:
        manifest_name = Path(str(selector.get("template_manifest", manifest_name))).name
    manifest = template_dir / manifest_name
    if not manifest.exists():
        issues.append("amrex_template_manifest_missing")
        return issues
    payload = load_json(manifest)
    cases = payload.get("cases", [])
    if expected_cases:
        if len(cases) != len(expected_cases):
            issues.append(f"amrex_template_case_count_invalid:{len(cases)}")
    elif len(cases) != 9:
        issues.append(f"amrex_template_case_count_invalid:{len(cases)}")
    case_ids = [str(case.get("case_id", "")) for case in cases]
    if expected_cases and sorted(case_ids) != sorted(expected_cases):
        issues.append(f"amrex_template_case_ids_invalid:{case_ids}")
    if selector:
        selector_path_token = selector.get("_selector_path")
        selector_sha_token = selector.get("_selector_sha256")
        if selector_path_token and payload.get("selected_physics_manifest") != selector_path_token:
            issues.append("template_manifest_selector_path_mismatch")
        if selector_sha_token and payload.get("selected_physics_manifest_sha256") != selector_sha_token:
            issues.append("template_manifest_selector_sha_mismatch")
        if payload.get("transport_model") != selector.get("transport_model"):
            issues.append("template_manifest_transport_model_mismatch")
        if payload.get("interaction_table_manifest_sha256") != selector.get("interaction_table_manifest_sha256"):
            issues.append("template_manifest_table_sha_mismatch")
    for case in cases:
        path = ROOT / str(case.get("input_path", ""))
        if not path.exists():
            issues.append(f"template_input_missing:{case.get('case_id')}")
            continue
        if selector:
            if case.get("transport_model") != selector.get("transport_model"):
                issues.append(f"template_case_transport_model_mismatch:{case.get('case_id')}")
            if case.get("interaction_table_manifest_sha256") != selector.get("interaction_table_manifest_sha256"):
                issues.append(f"template_case_table_sha_mismatch:{case.get('case_id')}")
        text = path.read_text(encoding="utf-8")
        for token in FORBIDDEN_TEMPLATE_TOKENS:
            if token in text:
                issues.append(f"template_forbidden_token:{case.get('case_id')}:{token}")
        required_tokens = list(REQUIRED_TEMPLATE_TOKENS)
        for token in required_tokens:
            if token not in text:
                issues.append(f"template_required_token_missing:{case.get('case_id')}:{token}")
        if selector:
            selected_manifest = str(selector["interaction_table_manifest"]).replace("\\", "/")
            selected_sha = str(selector["interaction_table_manifest_sha256"])
            if selected_manifest not in text:
                issues.append(f"template_selected_manifest_path_missing:{case.get('case_id')}")
            if selected_sha not in text:
                issues.append(f"template_selected_manifest_sha_missing:{case.get('case_id')}")
            selector_path_token = selector.get("_selector_path")
            selector_sha_token = selector.get("_selector_sha256")
            if selector_path_token and str(selector_path_token) not in text:
                issues.append(f"template_selector_path_missing:{case.get('case_id')}")
            if selector_sha_token and str(selector_sha_token) not in text:
                issues.append(f"template_selector_sha_missing:{case.get('case_id')}")
            max_subcycles = selector.get("transport_guards", {}).get("max_subcycles")
            if max_subcycles is not None:
                token = f"gourbin.transport_max_subcycles = {int(max_subcycles)}"
                if token not in text:
                    issues.append(
                        f"template_selected_transport_guard_missing:{case.get('case_id')}:{token}"
                    )
        selected_transport_model = str(selector.get("transport_model", "")) if selector else ""
        if selected_transport_model == "rrea_mc_pic_v4_full_transport":
            for token in V4_REQUIRED_TEMPLATE_TOKENS:
                if token not in text:
                    issues.append(f"template_v4_required_token_missing:{case.get('case_id')}:{token}")
        elif require_photon_feedback:
            for token in V3_REQUIRED_TEMPLATE_TOKENS:
                if token not in text:
                    issues.append(f"template_v3_required_token_missing:{case.get('case_id')}:{token}")
    return issues


def validate_milestone_b(template_dir: Path) -> list[str]:
    issues: list[str] = []
    for rel in MILESTONE_B_REQUIRED_FILES:
        if not (ROOT / rel).exists():
            issues.append(f"milestone_b_required_file_missing:{rel}")

    smoke_input = ROOT / "cases/gourbin_2024/amrex_smoke/gourbin_enabled/inputs"
    if smoke_input.exists():
        text = smoke_input.read_text(encoding="utf-8")
        for token in MILESTONE_B_REQUIRED_SMOKE_TOKENS:
            if token not in text:
                issues.append(f"milestone_b_smoke_token_missing:{token}")

    smoke_schedule = ROOT / "cases/gourbin_2024/amrex_smoke/gourbin_enabled/three_seed_schedule.csv"
    if smoke_schedule.exists():
        data = smoke_schedule.read_text(encoding="utf-8").splitlines()
        if len([line for line in data if line.strip()]) != 4:
            issues.append("milestone_b_smoke_schedule_not_three_events")
        header = data[0].split(",") if data else []
        if len(header) != len(set(header)):
            issues.append("milestone_b_smoke_schedule_duplicate_header")
        if "weight_real_electrons" not in header:
            issues.append("milestone_b_smoke_schedule_missing_weight_column")
        if "z_m" not in header or "r_m" not in header:
            issues.append("milestone_b_smoke_schedule_missing_rz_columns")

    for rel, tokens in MILESTONE_B_FORBIDDEN_SOURCE_TOKENS.items():
        path = ROOT / rel
        if not path.exists():
            continue
        text = path.read_text(encoding="utf-8")
        for token in tokens:
            if token in text:
                issues.append(f"milestone_b_forbidden_source_token:{rel}:{token}")

    slurm = ROOT / "cluster/olivia/slurm_build_warpx_amrex_overlay_smoke.sbatch"
    if slurm.exists():
        text = slurm.read_text(encoding="utf-8")
        for token in [
            "Gourbin-enabled WarpX smoke test",
            "Gourbin RREA replacing WarpX electrostatic Poisson",
            "native_rrea_electrons_count=3",
            "gourbin_reduced.csv",
            "validate_gourbin_milestone_b_hardening.py",
        ]:
            if token not in text:
                issues.append(f"milestone_b_slurm_smoke_token_missing:{token}")

    hardening_slurm = ROOT / "cluster/olivia/slurm_gourbin_milestone_b_hardening.sbatch"
    if hardening_slurm.exists():
        text = hardening_slurm.read_text(encoding="utf-8")
        for token in [
            "run_gourbin_milestone_b_hardening.py",
            "--ranks 1,2,4",
            "--launcher srun",
            "cost before submitting",
        ]:
            if token not in text:
                issues.append(f"milestone_b_hardening_slurm_token_missing:{token}")

    prep = ROOT / "scripts/prepare_gourbin_warpx_source.py"
    if prep.exists():
        text = prep.read_text(encoding="utf-8")
        for token in [
            "patch_checkpoint_writer",
            "patch_checkpoint_reader",
            "WriteCheckpoint(checkpointname)",
            "ReadCheckpoint(restart_chkfile)",
        ]:
            if token not in text:
                issues.append(f"milestone_b_prepare_hook_missing:{token}")

    manifest = template_dir / "amrex_final_template_manifest.json"
    if manifest.exists():
        for case in load_json(manifest).get("cases", []):
            path = ROOT / str(case.get("input_path", ""))
            if not path.exists():
                continue
            text = path.read_text(encoding="utf-8")
            if "gourbin.fixed_ionization_source_weight" in text:
                issues.append(f"milestone_b_final_template_has_debug_source:{case.get('case_id')}")
            if "gourbin.debug_fixed_ionization_source" in text:
                issues.append(f"milestone_b_final_template_has_debug_flag:{case.get('case_id')}")
            if "gourbin_weighted_schedule" in text:
                issues.append(f"milestone_b_final_template_has_placeholder_injection:{case.get('case_id')}")
    return issues


def validate_milestone_c(
    template_dir: Path,
    *,
    require_final_physics: bool,
    require_photon_feedback: bool = False,
) -> list[str]:
    issues: list[str] = []
    for rel in MILESTONE_C_REQUIRED_FILES:
        if not (ROOT / rel).exists():
            issues.append(f"milestone_c_required_file_missing:{rel}")

    smoke_input = ROOT / "cases/gourbin_2024/amrex_smoke/gourbin_transport/inputs"
    if smoke_input.exists():
        text = smoke_input.read_text(encoding="utf-8")
        for token in [
            "gourbin.interaction_table_manifest",
            "gourbin.transport_test_mode = above_cutoff",
            "gourbin.rng_seed",
            "particles.species_names = rrea_electrons rrea_photons rrea_positrons",
        ]:
            if token not in text:
                issues.append(f"milestone_c_smoke_token_missing:{token}")
        if "gourbin.fixed_ionization_source_weight" in text:
            issues.append("milestone_c_transport_smoke_contains_debug_fixed_source")

    manifest = SMOKE_TABLE_MANIFEST
    if manifest.exists():
        try:
            payload = load_json(manifest)
        except json.JSONDecodeError as exc:
            issues.append(f"milestone_c_manifest_json_invalid:{exc}")
        else:
            names = {table.get("name") for table in payload.get("tables", [])}
            for name in [
                "electron_loss_air",
                "positron_loss_air",
                "electron_ionization_air",
                "bremsstrahlung_air",
                "photon_interactions_air",
            ]:
                if name not in names:
                    issues.append(f"milestone_c_manifest_table_missing:{name}")

    final_manifest = template_dir / "amrex_final_template_manifest.json"
    if final_manifest.exists():
        for case in load_json(final_manifest).get("cases", []):
            path = ROOT / str(case.get("input_path", ""))
            if not path.exists():
                continue
            text = path.read_text(encoding="utf-8")
            if "gourbin.interaction_table_manifest" not in text:
                issues.append(f"milestone_c_final_template_missing_manifest:{case.get('case_id')}")
            if require_final_physics and not require_photon_feedback and (
                'gourbin.interaction_table_manifest = "gourbin_rrea_mc_pic_v2_table_set/manifest.rrea_mc_pic_v2.json"'
                not in text
            ):
                issues.append(f"final_template_not_pinned_to_rrea_mc_pic_v2_manifest:{case.get('case_id')}")
            if "gourbin.transport_test_mode" in text:
                issues.append(f"milestone_c_final_template_has_test_mode:{case.get('case_id')}")
            if "gourbin.fixed_ionization_source_weight" in text:
                issues.append(f"milestone_c_final_template_has_debug_source:{case.get('case_id')}")

    return issues


def validate_final_physics_evidence(
    *,
    stage: str,
    require_final_physics: bool,
    selector: dict[str, Any],
) -> list[str]:
    if stage == "static" and not require_final_physics:
        return []

    issues: list[str] = []
    issues.extend(validate_selected_manifest(selector))
    selected_sha = str(selector["interaction_table_manifest_sha256"])
    if selector.get("transport_model") == "rrea_mc_pic_v4_full_transport":
        if stage in {"final-array", "postrun"} or require_final_physics:
            pilot = ROOT / "docs/GOURBIN_V4_FINAL_PILOT_RESULT.md"
            if not pilot.exists():
                issues.append("v4_final_pilot_result_missing")
            else:
                pilot_text = pilot.read_text(encoding="utf-8")
                if not has_exact_line(pilot, "v4 final pilot status: passed."):
                    issues.append("v4_final_pilot_not_passed")
                if selected_sha not in pilot_text:
                    issues.append("v4_final_pilot_missing_selected_manifest_sha")

        if stage == "postrun":
            final_run = ROOT / "docs/GOURBIN_V4_FINAL_OLIVIA_RUN_RESULT.md"
            if not final_run.exists():
                issues.append("v4_final_olivia_run_result_missing")
            else:
                final_run_text = final_run.read_text(encoding="utf-8")
                if not has_exact_line(final_run, "v4 final OLIVIA run status: passed."):
                    issues.append("v4_final_olivia_run_not_passed")
                if not has_exact_line(final_run, "All nine v4 final cases status: passed."):
                    issues.append("v4_final_nine_case_status_not_passed")
                if selected_sha not in final_run_text:
                    issues.append("v4_final_olivia_run_missing_selected_manifest_sha")

            final_report = ROOT / "docs/GOURBIN_V4_SELF_FIELD_COLLAPSE_FINAL_REPORT.md"
            if not final_report.exists():
                issues.append("v4_final_self_field_report_missing")
            else:
                final_report_text = final_report.read_text(encoding="utf-8")
                if not has_exact_line(final_report, "v4 final analysis status: passed."):
                    issues.append("v4_final_self_field_report_not_passed")
                if selected_sha not in final_report_text:
                    issues.append("v4_final_self_field_report_missing_selected_manifest_sha")

        local_quench = ROOT / "docs/GOURBIN_LOCAL_FIELD_QUENCH_VALIDATION_RESULT.md"
        if local_quench.exists():
            if not has_exact_line(local_quench, "Local field-quench validation status: passed."):
                issues.append("local_field_quench_validation_not_passed")
        return issues

    review = ROOT / "docs/GOURBIN_V3_PHOTON_FEEDBACK_TABLE_REVIEW.md"
    if not review.exists():
        issues.append("v3_table_review_missing")
    elif not has_exact_line(review, "v3 photon-feedback table review status: passed."):
        issues.append("v3_table_review_not_passed")

    if stage in {"final-array", "postrun"} or require_final_physics:
        pilot = ROOT / "docs/GOURBIN_V3_FINAL_PILOT_RESULT.md"
        if not pilot.exists():
            issues.append("v3_final_pilot_result_missing")
        else:
            pilot_text = pilot.read_text(encoding="utf-8")
            if not has_exact_line(pilot, "v3 final pilot status: passed."):
                issues.append("v3_final_pilot_not_passed")
            if selected_sha not in pilot_text:
                issues.append("v3_final_pilot_missing_selected_manifest_sha")

    if stage == "postrun":
        final_run = ROOT / "docs/GOURBIN_V3_FINAL_OLIVIA_RUN_RESULT.md"
        if not final_run.exists():
            issues.append("v3_final_olivia_run_result_missing")
        else:
            final_run_text = final_run.read_text(encoding="utf-8")
            if not has_exact_line(final_run, "v3 final OLIVIA run status: passed."):
                issues.append("v3_final_olivia_run_not_passed")
            if not has_exact_line(final_run, "All nine v3 final cases status: passed."):
                issues.append("v3_final_nine_case_status_not_passed")
            if selected_sha not in final_run_text:
                issues.append("v3_final_olivia_run_missing_selected_manifest_sha")

        final_report = ROOT / "docs/GOURBIN_V3_SELF_FIELD_COLLAPSE_1E17_FINAL_REPORT.md"
        if not final_report.exists():
            issues.append("v3_final_self_field_report_missing")
        else:
            final_report_text = final_report.read_text(encoding="utf-8")
            if not has_exact_line(final_report, "v3 final analysis status: passed."):
                issues.append("v3_final_self_field_report_not_passed")
            if selected_sha not in final_report_text:
                issues.append("v3_final_self_field_report_missing_selected_manifest_sha")

    local_quench = ROOT / "docs/GOURBIN_LOCAL_FIELD_QUENCH_VALIDATION_RESULT.md"
    if local_quench.exists():
        if not has_exact_line(local_quench, "Local field-quench validation status: passed."):
            issues.append("local_field_quench_validation_not_passed")
    return issues


def validate_photon_feedback(template_dir: Path, *, require_final_physics: bool) -> list[str]:
    issues: list[str] = []
    for rel in V3_PHOTON_FEEDBACK_REQUIRED_FILES:
        if not (ROOT / rel).exists():
            issues.append(f"v3_photon_feedback_required_file_missing:{rel}")

    if RREA_MC_PIC_V3_MANIFEST.exists():
        try:
            payload = load_json(RREA_MC_PIC_V3_MANIFEST)
        except json.JSONDecodeError as exc:
            issues.append(f"v3_manifest_json_invalid:{exc}")
        else:
            if str(payload.get("schema_version")) != "3":
                issues.append("v3_manifest_not_schema_3")
            if payload.get("table_class") != "rrea_per_particle_mc_pic_photon_feedback":
                issues.append("v3_manifest_wrong_table_class")
            if payload.get("photon_feedback") != "enabled":
                issues.append("v3_manifest_photon_feedback_not_enabled")
            if payload.get("positron_transport") != "enabled":
                issues.append("v3_manifest_positron_transport_not_enabled")
            if payload.get("review_status") != "passed":
                issues.append("v3_manifest_review_not_passed")
    else:
        issues.append("v3_manifest_missing")

    final_manifest = template_dir / "amrex_final_template_manifest.json"
    if final_manifest.exists():
        for case in load_json(final_manifest).get("cases", []):
            path = ROOT / str(case.get("input_path", ""))
            if not path.exists():
                continue
            text = path.read_text(encoding="utf-8")
            for token in V3_REQUIRED_TEMPLATE_TOKENS:
                if token not in text:
                    issues.append(f"v3_template_required_token_missing:{case.get('case_id')}:{token}")
            for token in V3_FORBIDDEN_TEMPLATE_TOKENS:
                if token in text:
                    issues.append(f"v3_template_forbidden_token:{case.get('case_id')}:{token}")
    else:
        issues.append("v3_template_manifest_missing")

    source_tokens = {
        "native_amrex_gourbin/include/gourbin/GourbinInteractionTables.H": [
            "IsRreaMcPicV3PhotonFeedback",
            "PhotonFeedbackEnabled",
            "SamplePhotonChannel",
            "SamplePairElectronShare",
            "PositronEffectiveDrag",
        ],
        "native_amrex_gourbin/src/GourbinInteractionTables.cpp": [
            "schema != \"1\" && schema != \"2\" && schema != \"3\"",
            "photon_channel_probabilities_air",
            "brems_photon_energy_cdf_air",
            "Nuclear pair probability must be zero below",
            "Triplet pair probability must be zero below",
        ],
        "native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinParticleInteraction.cpp": [
            "IsRreaMcPicV3PhotonFeedback",
            "GourbinPhotonChannel::Compton",
            "GourbinPhotonChannel::Photoelectric",
            "GourbinPhotonChannel::PairProduction",
            "CreateLocalPhotons",
            "CreateLocalKineticPositrons",
            "RecordPairProduction",
        ],
        "native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinWarpXCoupling.cpp": [
            "photon_feedback_enabled",
            "positron_transport_enabled",
            "compton_interaction_count",
            "pair_production_count",
            "photon_seeded_positron_weight",
        ],
    }
    for rel, tokens in source_tokens.items():
        path = ROOT / rel
        if not path.exists():
            issues.append(f"v3_source_missing:{rel}")
            continue
        text = path.read_text(encoding="utf-8")
        for token in tokens:
            if token not in text:
                issues.append(f"v3_source_token_missing:{rel}:{token}")

    return issues




def validate_v4_transport(*, require_final_physics: bool) -> list[str]:
    issues: list[str] = []
    if not RREA_MC_PIC_V4_MANIFEST.exists():
        return [f"v4_manifest_missing:{workspace_path(RREA_MC_PIC_V4_MANIFEST)}"]
    try:
        manifest = load_json(RREA_MC_PIC_V4_MANIFEST)
    except json.JSONDecodeError as exc:
        return [f"v4_manifest_json_invalid:{exc}"]
    if str(manifest.get("schema_version")) != "4":
        issues.append("v4_manifest_not_schema_4")
    if manifest.get("table_class") != "rrea_per_particle_mc_pic_v4_full_transport":
        issues.append("v4_manifest_wrong_table_class")
    if manifest.get("transport_model") != "rrea_mc_pic_v4_full_transport":
        issues.append("v4_manifest_wrong_transport_model")
    if manifest.get("hard_moller_loss_supplied") is not True:
        issues.append("v4_manifest_hard_moller_loss_not_supplied")
    if manifest.get("status") not in {"final_candidate_fail_closed_until_runtime_contracts_pass", "final_candidate_runtime_contracts_complete_pending_olivia_evidence", "final_candidate_runtime_contracts_passed"}:
        issues.append("v4_manifest_not_recognized_final_candidate")
    hard_moller_mfp_scale = manifest.get("hard_moller_mfp_scale")
    if not isinstance(hard_moller_mfp_scale, (int, float)) or not math.isfinite(float(hard_moller_mfp_scale)) or float(hard_moller_mfp_scale) <= 0.0:
        issues.append("v4_manifest_hard_moller_mfp_scale_missing_or_invalid")
    elif abs(float(hard_moller_mfp_scale) - 80.0) > 1.0e-12:
        issues.append(f"v4_manifest_hard_moller_mfp_scale_not_current_default:{hard_moller_mfp_scale}")
    if manifest.get("hard_moller_mfp_scale_status") != "current_best_calibrated_profiled_rrea":
        issues.append("v4_manifest_hard_moller_mfp_scale_status_not_current_default")
    electron_collision_loss_scale = manifest.get("electron_collision_loss_scale")
    if (
        not isinstance(electron_collision_loss_scale, (int, float))
        or not math.isfinite(float(electron_collision_loss_scale))
        or float(electron_collision_loss_scale) <= 0.0
    ):
        issues.append("v4_manifest_electron_collision_loss_scale_missing_or_invalid")
    elif abs(float(electron_collision_loss_scale) - 1.642) > 1.0e-12:
        issues.append(
            f"v4_manifest_electron_collision_loss_scale_not_current_default:{electron_collision_loss_scale}")
    if (
        manifest.get("electron_collision_loss_scale_status")
        != "current_best_calibrated_profiled_rrea_peak_M_2p67_at_90kVpm"
    ):
        issues.append("v4_manifest_electron_collision_loss_scale_status_not_current_default")
    runtime = manifest.get("runtime_contracts", {})
    if runtime.get("runtime_contracts_enabled_by_default") is not True:
        issues.append("v4_runtime_contracts_not_enabled_by_default")
    if runtime.get("final_transport_requires_gourbin_require_v4_final_physics_and_all_statuses_final") is not True:
        issues.append("v4_manifest_missing_final_physics_gate")
    table_root = RREA_MC_PIC_V4_MANIFEST.parent / "mc_tables"
    for name in V4_OLD_PROXY_FILES:
        if (table_root / name).exists():
            issues.append(f"v4_old_proxy_table_present:{name}")
    for entry in manifest.get("tables", []):
        path = RREA_MC_PIC_V4_MANIFEST.parent / str(entry.get("path", ""))
        if not path.exists():
            issues.append(f"v4_table_missing:{entry.get('path')}")
            continue
        actual = sha256_file(path)
        if actual != entry.get("sha256"):
            issues.append(f"v4_table_sha_mismatch:{entry.get('path')}:{actual}")
    if require_final_physics:
        if runtime.get("final_production_ready") is not True:
            issues.append("v4_final_production_not_ready")
        for name, status in manifest.get("process_status", {}).items():
            value = str(status.get("status", ""))
            if value not in V4_FINAL_READY_STATUSES:
                issues.append(f"v4_process_not_final_ready:{name}:{value}")
    else:
        # Runtime contracts may be complete after the v4 positron/scattering patch.
        pass
    source_tokens = {
        "native_amrex_gourbin/include/gourbin/GourbinInteractionTables.H": [
            "IsRreaMcPicV4FullTransport",
            "HardMollerMfpScale",
            "SampleComptonKleinNishinaFinalState",
            "SamplePhotoelectricFinalState",
            "SamplePairFinalState",
            "GourbinPairFinalState",
            "PositronAnnihilationMeanFreePath",
        ],
        "native_amrex_gourbin/src/GourbinInteractionTables.cpp": [
            "schema != \"1\" && schema != \"2\" && schema != \"3\" && schema != \"4\"",
            "Schema-4 manifest refuses old proxy table",
            "p_pair_nuclear_charged_feedback",
            "photoelectric_subshell_cdf_air",
            "SamplePairFinalState",
            "kPairTripletThresholdEv",
            "hard_moller_loss_supplied",
        ],
        "native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinParticleInteraction.cpp": [
            "SampleComptonKleinNishinaFinalState",
            "SamplePhotoelectricFinalState",
            "relaxation_pair_weight",
            "schema4_low_energy_nonrunaway",
            "SamplePairFinalState",
            "PairInvariant",
            "pair_local_pair_weight",
        ],
        "native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinWarpXCoupling.cpp": [
            "require_v4_final_physics",
            "pair_recoil_electron_energy_eV",
            "pair_local_deposit_energy_eV",
        ],
    }
    for rel, tokens in source_tokens.items():
        path = ROOT / rel
        if not path.exists():
            issues.append(f"v4_source_missing:{rel}")
            continue
        text = path.read_text(encoding="utf-8")
        for token in tokens:
            if token not in text:
                issues.append(f"v4_source_token_missing:{rel}:{token}")
    return issues

def nested_value(payload: dict[str, Any], key: str) -> Any:
    if key in payload:
        return payload[key]
    provenance = payload.get("solver_provenance", {})
    if isinstance(provenance, dict) and key in provenance:
        return provenance[key]
    field = payload.get("field_solver", {})
    if isinstance(field, dict) and key in field:
        return field[key]
    return None


def validate_provenance(path: Path | None) -> list[str]:
    if path is None:
        return []
    issues: list[str] = []
    payload = load_json(path)
    if not payload:
        issues.append("provenance_missing_or_empty")
        return issues
    for key, forbidden in FORBIDDEN_PROVENANCE_VALUES.items():
        if nested_value(payload, key) == forbidden:
            issues.append(f"provenance_forbidden_value:{key}")
    for key, expected in REQUIRED_PROVENANCE_VALUES.items():
        if nested_value(payload, key) != expected:
            issues.append(f"provenance_required_value_mismatch:{key}")
    return issues


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--template-dir", type=Path, default=DEFAULT_TEMPLATE_DIR)
    parser.add_argument("--bundle", type=Path, default=DEFAULT_BUNDLE)
    parser.add_argument("--provenance", type=Path, default=None)
    parser.add_argument("--selected-physics-manifest", type=Path, default=DEFAULT_SELECTOR)
    parser.add_argument(
        "--stage",
        choices=["static", "pilot", "final-array", "postrun"],
        default="static",
        help="Validation stage. Static never requires new OLIVIA evidence; later stages fail closed.",
    )
    parser.add_argument("--require-bundle", action="store_true")
    parser.add_argument("--require-final-physics", action="store_true")
    parser.add_argument("--require-photon-feedback", action="store_true")
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if args.require_final_physics and args.stage == "static":
        args.stage = "final-array"
    selector = load_selected_physics(args.selected_physics_manifest)
    require_photon_feedback = True
    selected_template = selected_template_dir(selector)
    if args.template_dir == DEFAULT_TEMPLATE_DIR:
        args.template_dir = selected_template

    foundation_issues = []
    selector_issues = validate_selected_manifest(selector)
    foundation_issues.extend(validate_sources())
    foundation_issues.extend(
        validate_templates(
            args.template_dir,
            require_photon_feedback=require_photon_feedback,
            selector=selector,
        )
    )
    milestone_b_issues = validate_milestone_b(args.template_dir)
    milestone_c_issues = validate_milestone_c(
        args.template_dir,
        require_final_physics=args.stage in {"final-array", "postrun"},
        require_photon_feedback=require_photon_feedback,
    )
    final_physics_issues = validate_final_physics_evidence(
        stage=args.stage,
        require_final_physics=args.require_final_physics,
        selector=selector,
    )
    if selector.get("transport_model") == "rrea_mc_pic_v4_full_transport":
        photon_feedback_issues = []
    else:
        photon_feedback_issues = validate_photon_feedback(
            args.template_dir,
            require_final_physics=args.stage in {"final-array", "postrun"},
        )
    v4_transport_issues = validate_v4_transport(require_final_physics=args.require_final_physics)
    issues = []
    issues.extend(selector_issues)
    issues.extend(foundation_issues)
    issues.extend(milestone_b_issues)
    issues.extend(milestone_c_issues)
    issues.extend(final_physics_issues)
    issues.extend(photon_feedback_issues)
    issues.extend(v4_transport_issues)
    issues.extend(validate_provenance(args.provenance))
    if args.require_bundle and not args.bundle.exists():
        issues.append(f"pre_olivia_review_bundle_missing:{workspace_path(args.bundle)}")
    final_physics_ready = args.stage == "postrun" and not issues
    payload = {
        "status": "amrex_final_requirements_passed" if not issues else "amrex_final_requirements_failed",
        "milestone_b_status": (
            "amrex_milestone_b_coupling_ready"
            if not issues
            else "amrex_milestone_b_coupling_blocked"
        ),
        "amrex_final_physics_ready": final_physics_ready,
        "amrex_photon_feedback_ready": not photon_feedback_issues,
        "milestone_c_status": (
            "amrex_milestone_c_transport_ready"
            if not milestone_c_issues
            else "amrex_milestone_c_transport_blocked"
        ),
        "scope": "selected_v4_transport_validation_prepare_only",
        "stage": args.stage,
        "selected_physics_manifest": selector.get("_selector_path", workspace_path(args.selected_physics_manifest)),
        "selected_physics_manifest_sha256": selector.get(
            "_selector_sha256",
            sha256_file(args.selected_physics_manifest) if args.selected_physics_manifest.exists() else "",
        ),
        "selected_table_manifest": selector["interaction_table_manifest"],
        "selected_table_manifest_sha256": selector["interaction_table_manifest_sha256"],
        "selected_table_class": selector["table_class"],
        "selected_transport_model": selector["transport_model"],
        "issue_count": len(issues),
        "issues": issues,
        "selector_issue_count": len(selector_issues),
        "selector_issues": selector_issues,
        "foundation_issue_count": len(foundation_issues),
        "foundation_issues": foundation_issues,
        "milestone_b_issue_count": len(milestone_b_issues),
        "milestone_b_issues": milestone_b_issues,
        "milestone_c_issue_count": len(milestone_c_issues),
        "milestone_c_issues": milestone_c_issues,
        "final_physics_issue_count": len(final_physics_issues),
        "final_physics_issues": final_physics_issues,
        "photon_feedback_issue_count": len(photon_feedback_issues),
        "photon_feedback_issues": photon_feedback_issues,
        "v4_transport_issue_count": len(v4_transport_issues),
        "v4_transport_issues": v4_transport_issues,
        "required_source_files": REQUIRED_SOURCE_FILES,
        "template_dir": workspace_path(args.template_dir),
        "bundle_path": workspace_path(args.bundle),
        "bundle_exists": args.bundle.exists(),
        "olivia_run_allowed": False,
        "olivia_run_policy": selector.get("cluster_submission_policy", "prepare_only"),
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"{payload['status']} issues={len(issues)} output={workspace_path(args.output)}")
    if issues:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
