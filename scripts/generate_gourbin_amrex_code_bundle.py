"""Generate the pre-OLIVIA AMReX/WarpX Gourbin review bundle.

The bundle is a line-numbered Markdown dossier for external review.  It must be
created before any final AMReX run is submitted on OLIVIA.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
from datetime import datetime, timezone
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT = ROOT / "docs" / "GOURBIN_2024_AMREX_CODE_BUNDLE.md"

REVIEW_FILES = [
    "native_amrex_gourbin/README.md",
    "native_amrex_gourbin/CMakeLists.txt",
    "native_amrex_gourbin/include/gourbin/GourbinConstants.H",
    "native_amrex_gourbin/include/gourbin/GourbinFieldInitializer.H",
    "native_amrex_gourbin/include/gourbin/GourbinEventAccumulator.H",
    "native_amrex_gourbin/include/gourbin/GourbinInteractionTables.H",
    "native_amrex_gourbin/include/gourbin/GourbinSeedSchedule.H",
    "native_amrex_gourbin/include/gourbin/LowEnergyFluidState.H",
    "native_amrex_gourbin/include/gourbin/ConductivityPoissonSolver.H",
    "native_amrex_gourbin/include/gourbin/GourbinAmrexAdvance.H",
    "native_amrex_gourbin/src/GourbinFieldInitializer.cpp",
    "native_amrex_gourbin/src/GourbinEventAccumulator.cpp",
    "native_amrex_gourbin/src/GourbinInteractionTables.cpp",
    "native_amrex_gourbin/src/GourbinInteractionTablesSmoke.cpp",
    "native_amrex_gourbin/src/GourbinSeedSchedule.cpp",
    "native_amrex_gourbin/src/LowEnergyFluidState.cpp",
    "native_amrex_gourbin/src/ConductivityPoissonSolver.cpp",
    "native_amrex_gourbin/src/GourbinAmrexAdvance.cpp",
    "native_amrex_gourbin/src/GourbinAmrexStandaloneDriver.cpp",
    "native_amrex_gourbin/warpx_overlay/Source/Gourbin/CMakeLists.txt",
    "native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinAirInteraction.H",
    "native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinAirInteraction.cpp",
    "native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinParticleInteraction.H",
    "native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinParticleInteraction.cpp",
    "native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinRng.H",
    "native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinRng.cpp",
    "native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinWarpXCoupling.H",
    "native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinWarpXCoupling.cpp",
    "native_amrex_gourbin/tables/smoke/manifest.json",
    "native_amrex_gourbin/tables/smoke/electron_loss_air.csv",
    "native_amrex_gourbin/tables/smoke/positron_loss_air.csv",
    "native_amrex_gourbin/tables/smoke/electron_ionization_air.csv",
    "native_amrex_gourbin/tables/smoke/bremsstrahlung_air.csv",
    "native_amrex_gourbin/tables/smoke/photon_interactions_air.csv",
    "cluster/olivia/slurm_gourbin_amrex_standalone.sbatch",
    "cluster/olivia/slurm_build_warpx_amrex_overlay_smoke.sbatch",
    "cluster/olivia/slurm_gourbin_milestone_b_hardening.sbatch",
    "cluster/olivia/slurm_gourbin_milestone_c_transport_smoke.sbatch",
    "cluster/olivia/slurm_gourbin_v3_photon_feedback_smoke.sbatch",
    "cluster/olivia/slurm_gourbin_2024_two_rate_pilot.sbatch",
    "cluster/olivia/slurm_gourbin_2024_self_field_final_array.sbatch",
    "cluster/olivia/slurm_gourbin_v3_two_rate_pilot.sbatch",
    "cluster/olivia/slurm_gourbin_v3_self_field_final_array.sbatch",
    "cluster/olivia/slurm_gourbin_10pct_local_quench_search.sbatch",
    "scripts/generate_gourbin_amrex_final_templates.py",
    "scripts/build_gourbin_production_tables.py",
    "scripts/validate_gourbin_production_tables.py",
    "scripts/analyze_gourbin_self_field_collapse.py",
    "scripts/summarize_gourbin_self_field_final.py",
    "scripts/validate_gourbin_amrex_final_requirements.py",
    "scripts/validate_gourbin_milestone_b_hardening.py",
    "scripts/validate_gourbin_milestone_c_transport.py",
    "scripts/run_gourbin_milestone_b_hardening.py",
    "scripts/run_gourbin_milestone_c_transport_smoke.py",
    "scripts/run_gourbin_v3_photon_feedback_smoke.py",
    "scripts/run_gourbin_10pct_local_quench_search.py",
    "scripts/prepare_gourbin_warpx_source.py",
    "scripts/gourbin_2024_amrex_final_driver.py",
    "scripts/slurm_gourbin_2024_amrex_final.sbatch",
    "cases/gourbin_2024/amrex_smoke/gourbin_enabled/inputs",
    "cases/gourbin_2024/amrex_smoke/gourbin_enabled/three_seed_schedule.csv",
    "cases/gourbin_2024/amrex_smoke/gourbin_transport/inputs",
    "cases/gourbin_2024/amrex_smoke/gourbin_transport/one_seed_schedule.csv",
    "cases/gourbin_2024/amrex_smoke/gourbin_v3_photon_feedback/inputs",
    "cases/gourbin_2024/amrex_smoke/gourbin_v3_photon_feedback/one_seed_schedule.csv",
    "gourbin_rrea_mc_pic_v3_photon_feedback_table_set/README.md",
    "gourbin_rrea_mc_pic_v3_photon_feedback_table_set/manifest.rrea_mc_pic_v3_photon_feedback.json",
    "gourbin_rrea_mc_pic_v3_photon_feedback_table_set/inventory.sha256.json",
    "gourbin_rrea_mc_pic_v3_photon_feedback_table_set/source_data/source_policy.json",
    "gourbin_rrea_mc_pic_v3_photon_feedback_table_set/source_data/grrr_reference_constants.json",
    "gourbin_rrea_mc_pic_v3_photon_feedback_table_set/mc_tables/photon_channel_probabilities_air.csv",
    "gourbin_rrea_mc_pic_v3_photon_feedback_table_set/mc_tables/brems_photon_energy_cdf_air.csv",
    "gourbin_rrea_mc_pic_v3_photon_feedback_table_set/mc_tables/compton_recoil_energy_cdf_air.csv",
    "gourbin_rrea_mc_pic_v3_photon_feedback_table_set/mc_tables/photoelectric_electron_energy_air.csv",
    "gourbin_rrea_mc_pic_v3_photon_feedback_table_set/mc_tables/pair_energy_share_cdf_air.csv",
    "gourbin_rrea_mc_pic_v3_photon_feedback_table_set/scripts/build_gourbin_grrr_reference_tables.py",
    "gourbin_rrea_mc_pic_v3_photon_feedback_table_set/scripts/build_gourbin_v3_photon_feedback_tables.py",
    "gourbin_rrea_mc_pic_v3_photon_feedback_table_set/scripts/validate_gourbin_photon_feedback_tables.py",
    "gourbin_rrea_mc_pic_v4_full_transport_table_set/README.md",
    "gourbin_rrea_mc_pic_v4_full_transport_table_set/manifest.rrea_mc_pic_v4_full_transport.json",
    "gourbin_rrea_mc_pic_v4_full_transport_table_set/inventory.sha256.json",
    "gourbin_rrea_mc_pic_v4_full_transport_table_set/SHA256SUMS.txt",
    "gourbin_rrea_mc_pic_v4_full_transport_table_set/scripts/validate_gourbin_v4_full_transport_tables.py",
    "gourbin_rrea_mc_pic_v4_full_transport_table_set/scripts/validate_v4_final_candidate_tables.py",
    "cases/gourbin_2024/final_selected_physics_manifest.json",
    "cases/gourbin_2024/amrex_v4_candidate_templates/amrex_v4_candidate_template_manifest.json",
    "cases/gourbin_2024/amrex_v4_candidate_templates/v4_fail_closed_smoke/inputs",
    "docs/MILESTONE_B_OLIVIA_SMOKE_RESULT.md",
    "docs/MILESTONE_C_OLIVIA_VALIDATION_RESULT.md",
    "docs/MILESTONE_C_LOCAL_VALIDATION_RESULT.md",
    "docs/MILESTONE_C_TRANSPORT_IMPLEMENTATION.md",
    "docs/GOURBIN_V3_PHOTON_FEEDBACK_TABLE_REVIEW.md",
    "docs/GOURBIN_V3_PHOTON_FEEDBACK_IMPLEMENTATION.md",
    "docs/GOURBIN_V3_FINAL_PILOT_RESULT.md",
    "docs/GOURBIN_V3_FINAL_OLIVIA_RUN_RESULT.md",
    "docs/GOURBIN_V3_SELF_FIELD_COLLAPSE_1E17_FINAL_REPORT.md",
    "docs/GOURBIN_V3_SELF_FIELD_COLLAPSE_ANALYSIS.json",
    "docs/GOURBIN_LOCAL_FIELD_QUENCH_VALIDATION_RESULT.md",
    "docs/GOURBIN_RERUN_GUIDE.md",
    "docs/README.md",
    "docs/GOURBIN_2024_FINAL_WARPX_PIC_IMPLEMENTATION_REPORT.tex",
    "docs/self_field_collapse_1e17_summary.csv",
    "docs/self_field_collapse_1e17_summary.json",
    "environment.yml",
    "AGENTS.md",
]

OPTIONAL_REVIEW_FILES = [
    "cases/gourbin_2024/amrex_final_templates/README.md",
    "cases/gourbin_2024/amrex_final_templates/amrex_final_template_manifest.json",
    "cases/gourbin_2024/amrex_final_templates_v3_photon_feedback/README.md",
    "cases/gourbin_2024/amrex_final_templates_v3_photon_feedback/amrex_final_template_manifest.json",
    "docs/GOURBIN_2024_AMREX_FINAL_BOUND_IMPLEMENTATION.md",
]

SENSITIVE_NAMES = {
    "REMOTE_OLIVIA.md",
    "QR_olivia_ssh.jpg",
    "OLIVIA_SSH_TOTP_GUIDE.md",
}


def workspace_path(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(ROOT)).replace("\\", "/")
    except (OSError, ValueError):
        return str(path)


def git_commit() -> str:
    try:
        return subprocess.check_output(
            ["git", "rev-parse", "--short", "HEAD"],
            cwd=ROOT,
            text=True,
            stderr=subprocess.DEVNULL,
        ).strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def language_for(path: Path) -> str:
    suffix = path.suffix.lower()
    if suffix in {".cpp", ".h", ".hpp"}:
        return "cpp"
    if suffix == ".py":
        return "python"
    if suffix == ".json":
        return "json"
    if suffix in {".yml", ".yaml"}:
        return "yaml"
    if suffix == ".sbatch":
        return "bash"
    return "text"


def numbered_text(path: Path) -> str:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    numbered = []
    for idx, line in enumerate(lines, start=1):
        stripped = line.rstrip()
        numbered.append(f"{idx:05d} | {stripped}" if stripped else f"{idx:05d} |")
    return "\n".join(numbered)


def assert_not_sensitive(paths: list[Path]) -> None:
    sensitive = [
        workspace_path(path)
        for path in paths
        if path.name in SENSITIVE_NAMES or any(part in SENSITIVE_NAMES for part in path.parts)
    ]
    if sensitive:
        raise SystemExit("Sensitive files selected for bundle: " + ", ".join(sensitive))


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument(
        "--reviewed-source-commit",
        default=os.environ.get("GOURBIN_REVIEWED_SOURCE_COMMIT"),
        help=(
            "Source commit under review. Defaults to HEAD unless "
            "GOURBIN_REVIEWED_SOURCE_COMMIT is set."
        ),
    )
    parser.add_argument(
        "--bundle-artifact-status",
        default=os.environ.get(
            "GOURBIN_BUNDLE_ARTIFACT_STATUS",
            "tracked in the commit containing this generated bundle",
        ),
        help="Committed status or tag for this Markdown artifact.",
    )
    parser.add_argument(
        "--milestone-c-olivia-status",
        default=os.environ.get(
            "GOURBIN_MILESTONE_C_OLIVIA_STATUS",
            "v4 full-transport validation is now the default static gate; strict final production remains fail-closed pending v4 pilot/final evidence",
        ),
        help="Human-readable Milestone C OLIVIA gate status.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    paths = [ROOT / rel for rel in REVIEW_FILES]
    paths.extend(ROOT / rel for rel in OPTIONAL_REVIEW_FILES if (ROOT / rel).exists())
    missing = [workspace_path(path) for path in paths if not path.exists()]
    if missing:
        raise SystemExit("Missing review files: " + ", ".join(missing))
    assert_not_sensitive(paths)

    generated = datetime.now(timezone.utc).replace(microsecond=0).isoformat()
    reviewed_source_commit = args.reviewed_source_commit or git_commit()
    lines = [
        "# Gourbin 2024 AMReX/WarpX Final-Bound Code Bundle",
        "",
        f"Generated UTC: `{generated}`",
        f"Reviewed source commit: `{reviewed_source_commit}`",
        f"Bundle artifact commit/status: `{args.bundle_artifact_status}`",
        f"Milestone C OLIVIA status: `{args.milestone_c_olivia_status}`",
        "",
        "This bundle is the line-numbered review and evidence dossier for the",
        "custom AMReX/WarpX field-solver implementation. It intentionally excludes",
        "local credentials, QR images, generated run outputs, and raw cluster logs.",
        "",
        "## Current V4 Status",
        "",
        "- Status: v4 full-transport RREA MC/PIC is the active selected path;",
        "  the final validator runs schema-4 transport checks by default.",
        "- Completed: native seed schedule parsing, native WarpX `AddNParticles`",
        "  injection, Gourbin Poisson replacement hook, AMReX/VisMF diagnostics,",
        "  checkpoint metadata, RZ field-layout adapters, SHA-verified interaction",
        "  tables, counter-based RNG, deterministic transport smoke modes, kinetic",
        "  electron/photon creation helpers, and final-template manifest wiring.",
        "- Validation status: local/static v4 validation passes; strict final",
        "  production remains fail-closed until v4 pilot/final evidence and all",
        "  final process-status gates pass.",
        "- Calibrated defaults: `hard_moller_mfp_scale = 80.0` and",
        "  `electron_collision_loss_scale = 1.642` are normal v4 manifest-backed",
        "  physics settings, not debug overrides.",
        "",
        "## Reviewer Focus",
        "",
        "- This is a WarpX-native AMReX v4 full-transport candidate with photon feedback enabled.",
        "- Please review field ownership, `rho_fluid` coupling, RZ event-source normalization,",
        "  split low-energy mesh sources, table manifest validation, RNG determinism,",
        "  high/low secondary splitting, and WarpX particle/photon creation hooks.",
        "- Evaluate v4 as the active selected path; older v2/v3 outputs are historical",
        "  evidence only and are not the current default validation target.",
        "",
        "## Architecture Summary",
        "",
        "- Final field ownership is AMReX/WarpX, not particle-only external fields.",
        "- Low-energy charged species are AMReX fluid MultiFabs.",
        "- Conductivity enters an implicit Poisson field solve.",
        "- OLIVIA Slurm execution is refused until this bundle exists.",
        "",
        "## File Inventory",
        "",
        "| Path | Bytes | SHA256 |",
        "| --- | ---: | --- |",
    ]
    for path in paths:
        lines.append(f"| `{workspace_path(path)}` | {path.stat().st_size} | `{sha256(path)}` |")
    lines.append("")

    for path in paths:
        rel = workspace_path(path)
        lines.extend(
            [
                f"## {rel}",
                "",
                f"```{language_for(path)}",
                numbered_text(path),
                "```",
                "",
            ]
        )

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text("\n".join(lines), encoding="utf-8")
    print(f"Wrote {workspace_path(args.output)}")


if __name__ == "__main__":
    main()
