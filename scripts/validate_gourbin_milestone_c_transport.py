#!/usr/bin/env python3
"""Static checks for Gourbin Milestone C transport scaffolding."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import subprocess
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT = ROOT / "runs_gourbin_2024" / "milestone_c_transport_static.json"
MANIFEST = ROOT / "native_amrex_gourbin" / "tables" / "smoke" / "manifest.json"
SMOKE_INPUT = ROOT / "cases" / "gourbin_2024" / "amrex_smoke" / "gourbin_transport" / "inputs"
OLIVIA_RESULT = ROOT / "docs" / "MILESTONE_C_OLIVIA_VALIDATION_RESULT.md"

REQUIRED_TABLES = {
    "electron_loss_air",
    "positron_loss_air",
    "electron_ionization_air",
    "bremsstrahlung_air",
    "photon_interactions_air",
}

REQUIRED_FILES = [
    "native_amrex_gourbin/include/gourbin/GourbinInteractionTables.H",
    "native_amrex_gourbin/src/GourbinInteractionTables.cpp",
    "native_amrex_gourbin/src/GourbinInteractionTablesSmoke.cpp",
    "native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinRng.H",
    "native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinRng.cpp",
    "native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinParticleInteraction.H",
    "native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinParticleInteraction.cpp",
    "cases/gourbin_2024/amrex_smoke/gourbin_transport/inputs",
    "cases/gourbin_2024/amrex_smoke/gourbin_transport/one_seed_schedule.csv",
    "cluster/olivia/slurm_gourbin_milestone_c_transport_smoke.sbatch",
    "scripts/run_gourbin_milestone_c_transport_smoke.py",
    "docs/MILESTONE_C_LOCAL_VALIDATION_RESULT.md",
    "docs/MILESTONE_C_OLIVIA_VALIDATION_RESULT.md",
]

SOURCE_TOKEN_CHECKS = {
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
    ],
    "native_amrex_gourbin/src/GourbinInteractionTablesSmoke.cpp": [
        "ElectronStoppingPower",
        "ElectronIonizationMeanFreePath",
        "log-log midpoint",
    ],
    "native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinParticleInteraction.cpp": [
        "IsRreaMcPicV2",
        "WarpXParIter",
        "ElectronEffectiveDrag",
        "ElectronCollisionLoss",
        "ElectronHardMollerMeanFreePath",
        "SampleMollerSecondaryEnergy",
        "deleteInvalidParticles",
        "CreateKineticElectron",
        "AccumulateLowEnergyElectron",
        "above_cutoff",
        "below_cutoff",
    ],
    "native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinWarpXCoupling.cpp": [
        "interaction_table_manifest",
        "interaction_table_manifest_sha256",
        "rng_scheme",
        "transport_energy_loss_eV",
        "transport_photon_energy_eV",
    ],
    "scripts/generate_gourbin_amrex_final_templates.py": [
        "gourbin.interaction_table_manifest",
        "gourbin.transport_model = rrea_mc_pic_v2_no_photon_feedback",
        "gourbin.rng_seed",
    ],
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


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_table(path: Path, value_column: str) -> list[tuple[float, float]]:
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    data: list[tuple[float, float]] = []
    for row in rows:
        data.append((float(row["energy_eV"]), float(row[value_column])))
    return data


def validate_tables() -> tuple[list[str], dict[str, Any]]:
    issues: list[str] = []
    metadata: dict[str, Any] = {}
    if not MANIFEST.exists():
        return [f"manifest_missing:{workspace_path(MANIFEST)}"], metadata

    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    metadata["manifest_sha256"] = sha256_file(MANIFEST)
    tables = manifest.get("tables", [])
    names = {table.get("name") for table in tables}
    for name in sorted(REQUIRED_TABLES - names):
        issues.append(f"required_table_missing:{name}")
    metadata["table_count"] = len(tables)
    metadata["table_names"] = sorted(name for name in names if isinstance(name, str))

    for table in tables:
        name = table.get("name", "<missing>")
        rel_path = table.get("path")
        value_column = table.get("value_column")
        expected_sha = table.get("sha256")
        if not isinstance(rel_path, str) or not isinstance(value_column, str):
            issues.append(f"table_manifest_fields_invalid:{name}")
            continue
        path = MANIFEST.parent / rel_path
        if not path.exists():
            issues.append(f"table_file_missing:{name}:{workspace_path(path)}")
            continue
        actual_sha = sha256_file(path)
        if actual_sha != expected_sha:
            issues.append(f"table_sha256_mismatch:{name}:{actual_sha}")
        try:
            data = read_table(path, value_column)
        except (KeyError, ValueError) as exc:
            issues.append(f"table_parse_failed:{name}:{exc}")
            continue
        if len(data) < 2:
            issues.append(f"table_too_short:{name}")
        for idx, (energy, value) in enumerate(data):
            if energy <= 0.0 or value <= 0.0:
                issues.append(f"table_nonpositive_value:{name}:{idx}")
            if idx > 0 and energy <= data[idx - 1][0]:
                issues.append(f"table_unsorted_or_duplicate_energy:{name}:{idx}")
        if table.get("interpolation") != "loglog_linear":
            issues.append(f"table_interpolation_invalid:{name}")
        if table.get("extrapolation") != "forbidden":
            issues.append(f"table_extrapolation_invalid:{name}")

    electron_loss = next((item for item in tables if item.get("name") == "electron_loss_air"), None)
    if isinstance(electron_loss, dict):
        data = read_table(MANIFEST.parent / str(electron_loss["path"]), str(electron_loss["value_column"]))
        e0, v0 = data[1]
        e1, v1 = data[2]
        midpoint = math.sqrt(e0 * e1)
        interp = math.exp(math.log(v0) + 0.5 * (math.log(v1) - math.log(v0)))
        if not (e0 < midpoint < e1 and interp > 0.0):
            issues.append("loglog_midpoint_validation_failed")
        metadata["electron_loss_loglog_midpoint"] = {
            "energy_eV": midpoint,
            "value": interp,
        }
    return issues, metadata


def validate_tokens() -> list[str]:
    issues: list[str] = []
    for rel in REQUIRED_FILES:
        if not (ROOT / rel).exists():
            issues.append(f"required_file_missing:{rel}")
    for rel, tokens in SOURCE_TOKEN_CHECKS.items():
        path = ROOT / rel
        if not path.exists():
            issues.append(f"source_file_missing:{rel}")
            continue
        text = path.read_text(encoding="utf-8")
        for token in tokens:
            if token not in text:
                issues.append(f"source_token_missing:{rel}:{token}")
    if SMOKE_INPUT.exists():
        text = SMOKE_INPUT.read_text(encoding="utf-8")
        for token in [
            "gourbin.interaction_table_manifest",
            "gourbin.transport_test_mode = above_cutoff",
            "gourbin.rng_seed",
            "particles.species_names = rrea_electrons rrea_photons rrea_positrons",
        ]:
            if token not in text:
                issues.append(f"smoke_input_token_missing:{token}")
        if "gourbin.fixed_ionization_source_weight" in text:
            issues.append("transport_smoke_contains_debug_fixed_source")
    return issues


def validate_final_templates() -> list[str]:
    issues: list[str] = []
    template_root = ROOT / "cases" / "gourbin_2024" / "amrex_final_templates"
    inputs = sorted(template_root.glob("rate_*/inputs"))
    if not inputs:
        issues.append("final_templates_missing")
        return issues
    for path in inputs:
        text = path.read_text(encoding="utf-8")
        rel = workspace_path(path)
        if "gourbin_weighted_schedule" in text:
            issues.append(f"final_template_forbidden_gourbin_weighted_schedule:{rel}")
        if "gourbin.fixed_ionization_source_weight" in text:
            issues.append(f"final_template_forbidden_fixed_source:{rel}")
        if "gourbin.interaction_table_manifest" not in text:
            issues.append(f"final_template_missing_table_manifest:{rel}")
    return issues


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--require-olivia", action="store_true")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    issues: list[str] = []
    table_issues, table_metadata = validate_tables()
    issues.extend(table_issues)
    issues.extend(validate_tokens())
    issues.extend(validate_final_templates())
    olivia_status = "pending"
    if OLIVIA_RESULT.exists():
        text = OLIVIA_RESULT.read_text(encoding="utf-8")
        if "Milestone C smoke status: passed" in text:
            olivia_status = "passed"
        elif "Milestone C smoke status:" in text:
            olivia_status = "not_passed"
    if args.require_olivia and olivia_status != "passed":
        issues.append(f"olivia_milestone_c_result_not_passed:{olivia_status}")

    payload: dict[str, Any] = {
        "status": "amrex_milestone_c_transport_static_passed" if not issues else "failed",
        "scope": "milestone_c_transport_scaffolding_not_final_production",
        "reviewed_source_commit": git_commit(),
        "amrex_final_physics_ready": False,
        "olivia_status": olivia_status,
        "issue_count": len(issues),
        "issues": issues,
        "tables": table_metadata,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"{payload['status']} issues={len(issues)} output={workspace_path(args.output)}")
    if issues:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
