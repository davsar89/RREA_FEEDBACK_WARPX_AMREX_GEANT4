"""Generate a compact line-numbered Gourbin 2024 project bundle.

The output is a review dossier, not a simulation launcher.  It embeds the
current source and the key setup/evidence files with stable source line
numbers.  Large generated ledgers, raw diagnostics, full seed schedules, and
local OLIVIA credentials are inventoried instead of copied.
"""

from __future__ import annotations

import hashlib
import json
import subprocess
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "docs" / "GOURBIN_2024_CODE_BUNDLE.md"

# Keep the generated Markdown artifact itself small enough for ordinary Git
# hosting review while retaining complete file inventory and hashes.
INLINE_TEXT_LIMIT_BYTES = 75_000
TOP_SKIPPED_COUNT = 120

CORE_SOURCE_NAMES = {
    "analyze_openpmd_rrea.py",
    "build_hybrid_n2_o2_cross_sections.py",
    "classify_gourbin_candidate_outcome.py",
    "fetch_gourbin_reference_sources.py",
    "fetch_n2_o2_cross_section_sources.py",
    "generate_gourbin_case_matrix.py",
    "generate_gourbin_code_bundle.py",
    "generate_gourbin_definition_of_done_audit.py",
    "generate_gourbin_definition_of_done_gap_ledger.py",
    "generate_gourbin_final_binding_evidence_contract.py",
    "generate_gourbin_final_binding_readiness.py",
    "generate_gourbin_final_binding_work_order.py",
    "generate_gourbin_final_bound_surface_acceptance_tests.py",
    "generate_gourbin_final_dispatch_preflight.py",
    "generate_gourbin_final_launch_handoff.py",
    "generate_gourbin_final_prelaunch_audit.py",
    "generate_gourbin_final_resource_budget_readiness.py",
    "generate_gourbin_final_run_execution_plan.py",
    "generate_gourbin_final_solver_contract.py",
    "generate_gourbin_final_solver_provenance_contract.py",
    "generate_gourbin_amrex_code_bundle.py",
    "generate_gourbin_amrex_final_templates.py",
    "generate_gourbin_research_solver_requirements.py",
    "generate_gourbin_run_manifest.py",
    "generate_gourbin_seed_schedules.py",
    "generate_gourbin_warpx_rz_templates.py",
    "generate_warpx_independent_assessment.py",
    "gourbin_final_postrun_validation_controller.py",
    "gourbin_final_scan_launch_controller.py",
    "gourbin_final_runtime_hooks.py",
    "gourbin_final_warpx_pic_bound_run.py",
    "gourbin_2024_amrex_final_driver.py",
    "gourbin_n2_o2_mcc_common.py",
    "gourbin_n2_o2_mcc_pilot_analysis.py",
    "gourbin_olivia_n2_o2_mcc_timestep_scan.py",
    "gourbin_pywarpx_final_driver.py",
    "gourbin_pywarpx_n2_o2_mcc_smoke.py",
    "gourbin_reproduction_report.py",
    "gourbin_unified_native_feedback_attempt.py",
    "rrea_common.py",
    "run_warpx_case.ps1",
    "validate_gourbin_final_binding_evidence.py",
    "validate_gourbin_final_runs.py",
    "validate_gourbin_final_solver_provenance.py",
    "validate_gourbin_amrex_final_requirements.py",
}

ROOT_CONTEXT_FILES = {
    ".gitattributes",
    ".gitignore",
    "AGENTS.md",
    "README.md",
    "environment.yml",
    "warpx_used_inputs",
}

KEY_CASE_PATHS = {
    "cases/case_manifest.json",
    "cases/gourbin_2024/final_selected_physics_manifest.json",
    "cases/gourbin_2024/README.md",
    "cases/gourbin_2024/case_matrix.csv",
    "cases/gourbin_2024/case_matrix.json",
    "cases/gourbin_2024/required_outputs_schema.json",
    "cases/gourbin_2024/seed_schedules/README.md",
    "cases/gourbin_2024/seed_schedules/seed_schedule_manifest.json",
    "cases/gourbin_2024/seed_schedules/seed_schedule_summary.csv",
}

KEY_CASE_DIR_PREFIXES = (
    "cases/convergence/",
    "cases/gourbin_2024/cases/",
    "cases/gourbin_2024/final_binding_evidence_contract/",
    "cases/gourbin_2024/final_solver_contract/",
    "cases/gourbin_2024/final_solver_provenance_contract/",
    "cases/gourbin_2024/amrex_final_templates/",
    "cases/gourbin_2024/warpx_rz_templates/",
)

KEY_CASE_SUMMARY_PATHS = {
    "cases/gourbin_2024/final_solver_native_paper_geometry_preflight/README.md",
    "cases/gourbin_2024/final_solver_native_paper_geometry_preflight/native_paper_geometry_preflight_cases.csv",
    "cases/gourbin_2024/final_solver_native_paper_geometry_preflight/native_paper_geometry_preflight_summary.json",
}

KEY_DOC_PATHS = {
    "docs/README.md",
}

KEY_DOC_NAMES = {
    "GOURBIN_2024_FINAL_WARPX_PIC_IMPLEMENTATION_REPORT.tex",
    "GOURBIN_2024_AMREX_FINAL_BOUND_IMPLEMENTATION.md",
    "GOURBIN_2024_AMREX_CODE_BUNDLE.md",
    "GOURBIN_2024_N2_O2_CROSS_SECTION_SOURCE_PATH.md",
    "GOURBIN_V3_FINAL_PATH_STATUS.md",
    "GOURBIN_V3_FINAL_PILOT_RESULT.md",
    "GOURBIN_V3_FINAL_OLIVIA_RUN_RESULT.md",
    "GOURBIN_V3_SELF_FIELD_COLLAPSE_1E17_FINAL_REPORT.md",
    "GOURBIN_V3_SELF_FIELD_COLLAPSE_ANALYSIS.json",
    "GOURBIN_V3_PHOTON_FEEDBACK_IMPLEMENTATION.md",
    "GOURBIN_V3_PHOTON_FEEDBACK_TABLE_REVIEW.md",
    "GOURBIN_LOCAL_FIELD_QUENCH_VALIDATION_RESULT.md",
    "GOURBIN_RERUN_GUIDE.md",
    "RUN_REPORT.md",
    "self_field_collapse_1e17_summary.csv",
    "self_field_collapse_1e17_summary.json",
}

KEY_DATA_PATHS = {
    "data/gourbin_2024/download_manifest.json",
    "data/gourbin_2024/figure_targets.json",
    "data/gourbin_2024/physics_provenance.json",
    "data/gourbin_2024/source_metadata.json",
    "data/gourbin_2024/targets.json",
    "data/gourbin_2024/extracted_figures/extraction_summary.json",
    "data/gourbin_2024/extracted_figures/image_manifest.json",
    "data/gourbin_2024/hybrid_n2_o2_cross_sections/metadata.json",
    "data/gourbin_2024/hybrid_n2_o2_cross_sections/warpx_tables/metadata.json",
    "data/gourbin_2024/mcc_n2_o2_cross_sections/metadata.json",
    "data/gourbin_2024/mcc_n2_o2_cross_sections_source_candidates/metadata.json",
    "data/gourbin_2024/reference_sources/reference_source_manifest.csv",
    "data/gourbin_2024/reference_sources/reference_source_manifest.json",
    "data/gourbin_2024/reference_tables/reference_table_manifest.csv",
    "data/gourbin_2024/reference_tables/reference_table_manifest.json",
}

KEY_RUN_SUBDIR_PREFIXES = (
    "runs_gourbin_2024/olivia_full_schedule_attempts/",
)

KEY_RUN_PATHS = {
    "runs_gourbin_2024/README.md",
    "runs_gourbin_2024/candidate_same_setup_certification_summary.json",
    "runs_gourbin_2024/config.json",
    "runs_gourbin_2024/definition_of_done_audit.json",
    "runs_gourbin_2024/definition_of_done_gap_ledger.json",
    "runs_gourbin_2024/final_binding_evidence_validation.json",
    "runs_gourbin_2024/final_binding_evidence_write_guard.json",
    "runs_gourbin_2024/final_binding_readiness.json",
    "runs_gourbin_2024/final_binding_work_order.json",
    "runs_gourbin_2024/final_bound_surface_acceptance_tests.json",
    "runs_gourbin_2024/final_dispatch_preflight.json",
    "runs_gourbin_2024/final_launch_handoff.json",
    "runs_gourbin_2024/final_postrun_validation_controller.json",
    "runs_gourbin_2024/final_prelaunch_audit.json",
    "runs_gourbin_2024/final_promotion_readiness_audit.json",
    "runs_gourbin_2024/final_resource_budget_readiness.json",
    "runs_gourbin_2024/final_run_execution_plan.json",
    "runs_gourbin_2024/final_runtime_hook_readiness.json",
    "runs_gourbin_2024/final_scan_launch_controller.json",
    "runs_gourbin_2024/final_solver_convergence_plan.json",
    "runs_gourbin_2024/final_solver_provenance_validation.json",
    "runs_gourbin_2024/final_solver_provenance_write_guard.json",
    "runs_gourbin_2024/final_validator_promotion_guard.json",
    "runs_gourbin_2024/independent_outcome_classification.json",
    "runs_gourbin_2024/reduced_rz_report.md",
    "runs_gourbin_2024/research_solver_profile.json",
    "runs_gourbin_2024/research_solver_requirements.json",
    "runs_gourbin_2024/run_manifest.json",
    "runs_gourbin_2024/run_validation_report.json",
}

SENSITIVE_RELATIVE_PATHS = {
    "REMOTE_OLIVIA.md",
    "QR_olivia_ssh.jpg",
    "docs/OLIVIA_SSH_TOTP_GUIDE.md",
}

EXCLUDED_DIR_PARTS = {
    ".git",
    "__pycache__",
    ".pytest_cache",
    "external",
    "tmp",
}

BINARY_EXTENSIONS = {
    ".bp5",
    ".fig",
    ".gz",
    ".jpg",
    ".jpeg",
    ".npz",
    ".pdf",
    ".png",
    ".pyc",
    ".tar",
    ".zip",
}

TEXT_EXTENSIONS = {
    ".aux",
    ".c",
    ".cc",
    ".cfg",
    ".cmake",
    ".cpp",
    ".cxx",
    ".csv",
    ".dat",
    ".err",
    ".h",
    ".hh",
    ".html",
    ".hpp",
    ".ini",
    ".json",
    ".log",
    ".md",
    ".out",
    ".patch",
    ".ps1",
    ".py",
    ".sbatch",
    ".sh",
    ".tex",
    ".toc",
    ".toml",
    ".txt",
    ".yaml",
    ".yml",
}

TEXT_NAMES = {
    ".gitattributes",
    ".gitignore",
    "inputs",
    "warpx_used_inputs",
}

SECRET_MARKERS = (
    "pass" + "word:",
    "otp" + "auth://",
    "otp" + "auth-migration://",
    "BEGIN " + "OPENSSH PRIVATE KEY",
    "BEGIN " + "RSA PRIVATE KEY",
)


def rel(path: Path) -> str:
    return path.relative_to(ROOT).as_posix()


def read_text(path: Path) -> str:
    return path.read_text(encoding="utf-8", errors="replace")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def json_file(path: str) -> dict[str, Any]:
    full = ROOT / path
    if not full.exists():
        return {"_missing": path}
    try:
        return json.loads(read_text(full))
    except json.JSONDecodeError as exc:
        return {"_error": f"{path}: {exc}"}


def line_count(path: Path) -> int:
    return len(read_text(path).splitlines())


def numbered_text(path: Path) -> str:
    lines = read_text(path).splitlines()
    rendered: list[str] = []
    for idx, line in enumerate(lines, 1):
        stripped = line.rstrip()
        rendered.append(f"{idx:05d} | {stripped}" if stripped else f"{idx:05d} |")
    return "\n".join(rendered)


def git_status() -> str:
    try:
        result = subprocess.run(
            ["git", "status", "--short"],
            cwd=ROOT,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            check=False,
        )
    except OSError as exc:
        return f"git status unavailable: {exc}"
    text = result.stdout.strip()
    if not text:
        return "clean"
    rows = [line for line in text.splitlines() if line.strip()]
    codes: dict[str, int] = {}
    for line in rows:
        code = line[:2].strip() or "??"
        codes[code] = codes.get(code, 0) + 1
    summary = ", ".join(f"{code}:{count}" for code, count in sorted(codes.items()))
    return f"dirty: {len(rows)} paths ({summary})"


def project_snapshot() -> dict[str, Any]:
    case_matrix = json_file("cases/gourbin_2024/case_matrix.json")
    requirements = json_file("runs_gourbin_2024/research_solver_requirements.json")
    binding = json_file("runs_gourbin_2024/final_binding_readiness.json")
    execution_plan = json_file("runs_gourbin_2024/final_run_execution_plan.json")
    resource = json_file("runs_gourbin_2024/final_resource_budget_readiness.json")
    validation = json_file("runs_gourbin_2024/run_validation_report.json")
    outcome = json_file("runs_gourbin_2024/independent_outcome_classification.json")
    selected_physics = json_file("cases/gourbin_2024/final_selected_physics_manifest.json")
    final_summary = json_file("docs/self_field_collapse_1e17_summary.json")

    paper_config = case_matrix.get("paper_config", {})
    return {
        "generated_at_utc": datetime.now(timezone.utc)
        .replace(microsecond=0)
        .isoformat(),
        "workspace": str(ROOT),
        "git_status_short": git_status(),
        "goal": (
            "Reproduce or independently evaluate Gourbin 2024 self-quenching "
            "results with the most faithful WarpX/PIC-hybrid simulation that is "
            "practical on a few-day cluster allocation."
        ),
        "practical_cluster_target": {
            "resource_class": "OLIVIA-class Slurm campaign",
            "cpus": "about 128",
            "ram_gib": "about 400",
            "walltime": "a few days, staged through pilots before full scan",
            "policy": "Use sbatch/squeue/sacct and Slurm logs only for expensive runs.",
        },
        "paper_case_contract": {
            "case_count": case_matrix.get("case_count"),
            "rates_per_s": [
                case.get("injection_rate_per_s")
                for case in case_matrix.get("cases", [])
            ],
            "eta": paper_config.get("eta"),
            "altitude_m": paper_config.get("altitude_m"),
            "domain_radius_m": paper_config.get("domain_radius_m"),
            "domain_height_m": paper_config.get("domain_height_m"),
            "acceleration_z_max_m": paper_config.get("acceleration_z_max_m"),
            "electric_field_v_per_m": paper_config.get("electric_field_v_per_m"),
            "nominal_dr_m": paper_config.get("nominal_dr_m"),
            "nominal_dz_m": paper_config.get("nominal_dz_m"),
            "nominal_dt_s": paper_config.get("nominal_dt_s"),
            "final_time_s": paper_config.get("final_time_s"),
            "max_seed_macro_particles": paper_config.get(
                "max_seed_macro_particles"
            ),
            "max_active_electron_mps": paper_config.get(
                "max_active_electron_mps"
            ),
            "max_active_photon_mps": paper_config.get("max_active_photon_mps"),
        },
        "current_readiness": {
            "research_solver_ready": requirements.get("research_solver_ready"),
            "solver_prerequisites_ready": requirements.get(
                "solver_prerequisites_ready"
            ),
            "readiness_summary": requirements.get("readiness_summary"),
            "blocking_gaps": requirements.get("blocking_gaps"),
            "final_binding_status": binding.get("status"),
            "ready_final_solver_surface_count": binding.get(
                "ready_final_solver_surface_count"
            ),
            "unbound_final_solver_surface_count": binding.get(
                "unbound_final_solver_surface_count"
            ),
            "final_particle_grid_bound": binding.get("final_particle_grid_bound"),
            "execution_plan_status": execution_plan.get("status"),
            "default_action": execution_plan.get("default_action"),
            "validated_run_count": validation.get("validated_run_count"),
            "failed_run_count": validation.get("failed_run_count"),
            "final_claim_decision_class": outcome.get(
                "final_claim_decision_class"
            ),
            "active_final_status": (
                "v3 final path executed on OLIVIA; strict postrun summary passed"
                if final_summary.get("status") == "passed"
                else selected_physics.get("active_status_text")
            ),
            "final_summary_status": final_summary.get("status"),
            "final_classification_counts": final_summary.get("classification_counts"),
            "selected_transport_model": selected_physics.get("transport_model"),
            "selected_table_class": selected_physics.get("table_class"),
            "selected_table_manifest_sha256": selected_physics.get(
                "interaction_table_manifest_sha256"
            ),
            "legacy_cleanup_policy": selected_physics.get("legacy_cleanup_policy"),
            "selected_manifest_status_note": (
                "The selector file is byte-stable provenance. Its embedded "
                "pre-run active_status_text is preserved for SHA stability; "
                "current execution status comes from the v3 final summary and "
                "status documents."
            ),
        },
        "resource_model_from_repo": {
            "status": resource.get("status"),
            "serial_conservative_peak_gib": resource.get(
                "serial_conservative_peak_gib"
            ),
            "all_cases_concurrent_conservative_peak_gib": resource.get(
                "all_cases_concurrent_conservative_peak_gib"
            ),
            "all_cases_openpmd_disk_gib": resource.get(
                "all_cases_openpmd_disk_gib"
            ),
            "approval_required": resource.get(
                "requires_explicit_resource_budget_before_large_run"
            ),
            "launch_allowed": resource.get("launch_allowed"),
        },
    }


def excluded_by_path(path: Path) -> str | None:
    r = rel(path)
    if r == rel(OUTPUT):
        return "generated bundle output"
    if r in SENSITIVE_RELATIVE_PATHS:
        return "local credential or OLIVIA 2FA material"
    if any(part in EXCLUDED_DIR_PARTS for part in path.relative_to(ROOT).parts):
        return "excluded working/cache directory"
    if "diags" in path.relative_to(ROOT).parts:
        return "raw openPMD diagnostic tree"
    if any(part.endswith(".bp5") for part in path.relative_to(ROOT).parts):
        return "raw openPMD BP5 diagnostic"
    return None


def is_text_candidate(path: Path) -> bool:
    if path.name in TEXT_NAMES:
        return True
    if path.suffix.lower() in TEXT_EXTENSIONS:
        return True
    if path.suffix.lower() in BINARY_EXTENSIONS:
        return False
    try:
        sample = path.read_bytes()[:8192]
    except OSError:
        return False
    return b"\x00" not in sample


def text_contains_secret(path: Path) -> bool:
    text = read_text(path)
    lowered = text.lower()
    if any(marker.lower() in lowered for marker in SECRET_MARKERS):
        return True
    return False


def is_summary_or_ledger(path: Path) -> bool:
    name = path.name.lower()
    if name in {
        "summary.json",
        "summary.md",
        "field_collapse_metrics.json",
        "final_solver_provenance.json",
        "same_setup_certification.json",
        "same_setup_certification.md",
        "pilot_physics_summary.md",
        "attempt_summary.json",
        "attempt_summary.md",
        "submitted_job.sbatch",
        "slurm_accounting.txt",
        "slurm_stdout.out",
        "slurm_stderr.err",
    }:
        return True
    return (
        name.endswith("_summary.json")
        or name.endswith("_summary.md")
        or name.endswith("_report.json")
        or name.endswith("_report.md")
        or name.endswith("_validation.json")
        or name.endswith("_validation.md")
        or name.endswith("_readiness.json")
        or name.endswith("_readiness.md")
        or name.endswith("_audit.json")
        or name.endswith("_audit.md")
        or name.endswith("_plan.json")
        or name.endswith("_plan.md")
        or name.endswith("_guard.json")
        or name.endswith("_guard.md")
        or name.endswith("_controller.json")
        or name.endswith("_controller.md")
        or name.endswith("_contract.json")
        or name.endswith("_contract.md")
        or name.endswith("_manifest.json")
        or name.endswith("_manifest.csv")
        or name.endswith("_cases.csv")
    )


def compact_skip_reason(path: Path) -> str | None:
    r = rel(path)

    if r in ROOT_CONTEXT_FILES:
        return None
    if r.startswith("scripts/") and path.suffix.lower() in {
        ".py",
        ".ps1",
        ".sbatch",
        ".sh",
    }:
        return None
    if r.startswith("cluster/olivia/") and path.suffix.lower() in {
        ".sbatch",
        ".sh",
        ".ps1",
    }:
        return None
    if r.startswith(
        (
            "gourbin_rrea_mc_pic_v2_table_set/scripts/",
            "gourbin_rrea_mc_pic_v3_photon_feedback_table_set/scripts/",
        )
    ) and path.suffix.lower() == ".py":
        return None
    if r.startswith("native_amrex_gourbin/"):
        return None
    if r.startswith("docs/"):
        if r in KEY_DOC_PATHS or path.name in KEY_DOC_NAMES:
            return None
        return "compact bundle keeps only key project documentation"
    if r in KEY_CASE_PATHS:
        return None
    if r in KEY_CASE_SUMMARY_PATHS:
        return None
    if any(r.startswith(prefix) for prefix in KEY_CASE_DIR_PREFIXES):
        if "seed_schedules/" in r and path.name.startswith("rate_"):
            return "full seed schedule CSV inventoried; manifest and summary are included"
        if (
            r.startswith("cases/gourbin_2024/final_solver_contract/cases/")
            or r.startswith(
                "cases/gourbin_2024/final_solver_native_paper_geometry_preflight/cases/"
            )
        ):
            return "compact bundle keeps root contract/preflight summaries, not every per-case copy"
        if path.name == "inputs" or path.suffix.lower() in {".json", ".csv", ".md"}:
            return None
    if r.startswith("cases/gourbin_2024/") and is_summary_or_ledger(path):
        return "compact bundle skips generated case smoke/rehearsal ledgers"
    if r.startswith("cases/") and path.name.startswith("inputs_"):
        return None
    if r.startswith("validation/"):
        return None
    if r.startswith("cross_sections/"):
        if path.name == "metadata.json":
            return None
        return "compact bundle inventories crude demonstrator cross-section tables"
    if r in KEY_DATA_PATHS:
        return None
    if r.startswith("data/gourbin_2024/") and (
        path.name == "metadata.json" or is_summary_or_ledger(path)
    ):
        return None
    if r.startswith("runs_gourbin_2024/"):
        if r in KEY_RUN_PATHS:
            return None
        if any(r.startswith(prefix) for prefix in KEY_RUN_SUBDIR_PREFIXES):
            if path.name in {
                "attempt_summary.json",
                "slurm_accounting.txt",
                "slurm_stdout.out",
                "slurm_stderr.err",
                "submitted_job.sbatch",
            }:
                return None
        return "compact bundle keeps only high-signal run state and selected Slurm artifacts"

    return "compact bundle excludes non-core generated artifact"


def category_for(path: Path) -> str:
    r = rel(path)
    if r.startswith("scripts/"):
        return "Source Code"
    if r.startswith("cluster/olivia/"):
        return "Cluster Slurm Workflows"
    if r.startswith(
        (
            "gourbin_rrea_mc_pic_v2_table_set/scripts/",
            "gourbin_rrea_mc_pic_v3_photon_feedback_table_set/scripts/",
        )
    ):
        return "Packaged Table-Set Validation Code"
    if r.startswith("native_amrex_gourbin/"):
        return "Native AMReX/WarpX Gourbin Code"
    if r.startswith("cases/"):
        return "Case Inputs, Schedules, And Contracts"
    if r.startswith("cross_sections/"):
        return "Local Demonstrator Cross Sections"
    if r.startswith("data/gourbin_2024/"):
        return "Gourbin Reference Data And Cross-Section Sources"
    if r.startswith("docs/"):
        return "Project Documentation"
    if r.startswith("runs_gourbin_2024/"):
        return "Gourbin Run Evidence And Validation Ledgers"
    if r.startswith("results/"):
        return "Analysis Results"
    if r.startswith("validation/"):
        return "Validation Decks"
    if r.startswith("runs_"):
        return "Local Run Metadata"
    return "Root Project Context"


def why_for(path: Path) -> str:
    r = rel(path)
    if r.startswith("scripts/"):
        return "Executable project logic included with source line numbers."
    if r.startswith("cluster/olivia/"):
        return "OLIVIA Slurm wrapper or cluster workflow script."
    if r.startswith(
        (
            "gourbin_rrea_mc_pic_v2_table_set/scripts/",
            "gourbin_rrea_mc_pic_v3_photon_feedback_table_set/scripts/",
        )
    ):
        return "Packaged table-set builder or validator logic."
    if r.startswith("native_amrex_gourbin/"):
        return "Native AMReX/WarpX solver, overlay, CMake, or interaction-table input."
    if "seed_schedules" in r:
        return "Fixed weighted macro-particle seed schedule for paper-rate cases."
    if "warpx_rz_templates" in r or path.name == "inputs":
        return "WarpX input deck or generated paper-geometry template."
    if r.startswith("cases/gourbin_2024/"):
        if r == "cases/gourbin_2024/final_selected_physics_manifest.json":
            return (
                "Byte-stable selected-physics manifest. Its embedded pre-run "
                "status text is retained to preserve the accepted provenance "
                "SHA; current status is in the bundle snapshot and v3 final "
                "status documents."
            )
        return "Gourbin paper-case contract, schema, or per-rate setup."
    if r.startswith("runs_gourbin_2024/"):
        return "Generated evidence, guard, validator, pilot, or Slurm-run ledger."
    if r.startswith("data/gourbin_2024/"):
        return "Reference target, source, extracted figure, or physics table input."
    if r.startswith("cross_sections/"):
        return "Local demonstrator cross-section input."
    if r.startswith("docs/"):
        return "Human-readable plan, status, report, or implementation note."
    if r.startswith("results/"):
        return "Post-run analysis artifact."
    return "Project context file."


def collect_files() -> tuple[list[Path], list[dict[str, Any]]]:
    included: list[Path] = []
    skipped: list[dict[str, Any]] = []

    candidate_paths = sorted(ROOT.rglob("*"), key=lambda p: p.as_posix())
    for path in candidate_paths:
        try:
            if any(part in EXCLUDED_DIR_PARTS for part in path.relative_to(ROOT).parts):
                continue
            if not path.is_file():
                continue
        except OSError as exc:
            skipped.append(
                {
                    "path": rel(path),
                    "bytes": 0,
                    "reason": f"inaccessible filesystem entry: {exc}",
                }
            )
            continue
        reason = excluded_by_path(path)
        size = path.stat().st_size
        if reason:
            skipped.append({"path": rel(path), "bytes": size, "reason": reason})
            continue
        if path.suffix.lower() in BINARY_EXTENSIONS:
            skipped.append({"path": rel(path), "bytes": size, "reason": "binary artifact"})
            continue
        if not is_text_candidate(path):
            skipped.append({"path": rel(path), "bytes": size, "reason": "non-text artifact"})
            continue
        if size > INLINE_TEXT_LIMIT_BYTES:
            skipped.append(
                {
                    "path": rel(path),
                    "bytes": size,
                    "reason": f"text file over {INLINE_TEXT_LIMIT_BYTES} byte inline limit",
                    "lines": line_count(path),
                }
            )
            continue
        if text_contains_secret(path):
            skipped.append(
                {"path": rel(path), "bytes": size, "reason": "secret-like text marker"}
            )
            continue
        compact_reason = compact_skip_reason(path)
        if compact_reason:
            item: dict[str, Any] = {
                "path": rel(path),
                "bytes": size,
                "reason": compact_reason,
            }
            if rel(path).startswith("scripts/") and path.suffix.lower() in {
                ".py",
                ".ps1",
            }:
                item["lines"] = line_count(path)
                item["sha256"] = sha256(path)
            skipped.append(item)
            continue
        included.append(path)

    return included, skipped


def skipped_summary(skipped: list[dict[str, Any]]) -> dict[str, Any]:
    by_reason: dict[str, dict[str, int]] = defaultdict(lambda: {"count": 0, "bytes": 0})
    by_top_dir: dict[str, dict[str, int]] = defaultdict(lambda: {"count": 0, "bytes": 0})
    for item in skipped:
        reason = item["reason"]
        by_reason[reason]["count"] += 1
        by_reason[reason]["bytes"] += item["bytes"]
        top = item["path"].split("/", 1)[0]
        by_top_dir[top]["count"] += 1
        by_top_dir[top]["bytes"] += item["bytes"]
    return {
        "by_reason": dict(sorted(by_reason.items())),
        "by_top_path": dict(sorted(by_top_dir.items())),
        "non_core_source_inventory": sorted(
            (
                {
                    "path": item["path"],
                    "bytes": item["bytes"],
                    "lines": item.get("lines"),
                    "sha256": item.get("sha256"),
                }
                for item in skipped
                if item["reason"] == "non-core source script inventoried with hash"
            ),
            key=lambda item: item["path"],
        ),
        "largest_skipped": sorted(skipped, key=lambda item: item["bytes"], reverse=True)[
            :TOP_SKIPPED_COUNT
        ],
    }


def included_manifest(included: list[Path]) -> list[dict[str, Any]]:
    manifest = []
    for path in included:
        manifest.append(
            {
                "path": rel(path),
                "category": category_for(path),
                "bytes": path.stat().st_size,
                "lines": line_count(path),
                "sha256": sha256(path),
                "why": why_for(path),
            }
        )
    return manifest


def render_front_matter(
    included: list[Path], manifest: list[dict[str, Any]], skipped: list[dict[str, Any]]
) -> list[str]:
    category_counts: dict[str, dict[str, int]] = defaultdict(
        lambda: {"files": 0, "lines": 0, "bytes": 0}
    )
    for item in manifest:
        category_counts[item["category"]]["files"] += 1
        category_counts[item["category"]]["lines"] += item["lines"]
        category_counts[item["category"]]["bytes"] += item["bytes"]

    lines = [
        "# Gourbin 2024 WarpX Project Bundle",
        "",
        "This is a single-file, line-numbered project dossier for the current",
        "`F:\\WarpX` workspace.  It is meant to support review of the code and",
        "evidence path for reproducing, or independently evaluating as precisely",
        "as practical, the Gourbin 2024 RREA self-quenching results.",
        "",
        "The practical target encoded here is a few-day OLIVIA-class Slurm",
        "campaign with roughly 128 CPUs and 400 GiB RAM available, staged through",
        "low/high pilot runs, diagnostics, and convergence checks before any",
        "nine-rate final scan.  It is not a claim that the current checkout has",
        "already produced final paper-grade results.",
        "",
        "Local remote-access secrets are intentionally not included.  Raw openPMD",
        "diagnostic trees, large binary outputs, PDFs, image assets, and very large",
        "generated cross-section tables are inventoried instead of copied inline.",
        "",
        "Line numbers are source-file line numbers from this checkout, rendered as",
        "`00042 | text` inside each block.",
        "",
        "## Project Snapshot",
        "",
        "````json",
        json.dumps(project_snapshot(), indent=2),
        "````",
        "",
        "## Independent Evaluation Goal",
        "",
        "- Reproduce the Gourbin 2024 setup where feasible: eta `0.25`, about",
        "  `12 km` altitude, RZ paper geometry, `400 kV/m` initial acceleration",
        "  field over `0 <= z <= 400 m`, `5 m x 5 m` nominal grid, `1.67e-6 s`",
        "  final time, and nine injection rates from `2.94e13` to `2.94e21 s^-1`.",
        "- Keep particle counts physical by using weighted macro-particles and by",
        "  reporting weighted physical counts separately from macro-particle counts.",
        "- Use the cluster budget for precision where it matters: schedule-faithful",
        "  high/low pilots, timestep checks, N2/O2 MCC behavior, field feedback,",
        "  seed/cutoff sensitivity, and final figures generated only from validated",
        "  final outputs.",
        "- Avoid pretending a brute-force impossible calculation was done.  Candidate,",
        "  smoke, reduced, rehearsal, and pilot artifacts remain labeled as such",
        "  until final solver binding, provenance, and nine validated runs pass.",
        "",
        "## Inclusion Summary",
        "",
        "| Category | Files | Lines | Bytes |",
        "| --- | ---: | ---: | ---: |",
    ]
    for category, counts in sorted(category_counts.items()):
        lines.append(
            f"| {category} | {counts['files']} | {counts['lines']} | {counts['bytes']} |"
        )

    lines.extend(
        [
            "",
            f"Included text files: `{len(included)}`.",
            f"Skipped/inventoried files: `{len(skipped)}`.",
            "",
            "## Included File Manifest",
            "",
            "| File | Category | Lines | Bytes | SHA-256 | Why Included |",
            "| --- | --- | ---: | ---: | --- | --- |",
        ]
    )
    for item in manifest:
        lines.append(
            "| `{path}` | {category} | {lines} | {bytes} | `{sha}` | {why} |".format(
                path=item["path"],
                category=item["category"],
                lines=item["lines"],
                bytes=item["bytes"],
                sha=item["sha256"],
                why=item["why"],
            )
        )

    lines.extend(
        [
            "",
            "## Skipped And Inventoried Artifacts",
            "",
            "````json",
            json.dumps(skipped_summary(skipped), indent=2),
            "````",
            "",
            "## Line-Numbered Contents",
            "",
        ]
    )
    return lines


def main() -> None:
    included, skipped = collect_files()
    manifest = included_manifest(included)

    output_lines = render_front_matter(included, manifest, skipped)

    for item, path in zip(manifest, included, strict=True):
        output_lines.extend(
            [
                f"### `{item['path']}`",
                "",
                item["why"],
                "",
                f"Category: {item['category']}.",
                f"Bytes: `{item['bytes']}`. Lines: `{item['lines']}`.",
                f"SHA-256: `{item['sha256']}`.",
                "",
                "````text",
                numbered_text(path),
                "````",
                "",
            ]
        )

    OUTPUT.write_text("\n".join(output_lines).rstrip() + "\n", encoding="utf-8")
    print(f"Wrote {rel(OUTPUT)}")
    print(f"Included {len(included)} files; skipped/inventoried {len(skipped)} files")


if __name__ == "__main__":
    main()
