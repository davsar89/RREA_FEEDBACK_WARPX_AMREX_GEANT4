#!/usr/bin/env python3
"""Static checks for Gourbin Milestone B hardening artifacts."""

from __future__ import annotations

import argparse
import csv
import json
import subprocess
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT = ROOT / "runs_gourbin_2024" / "milestone_b_hardening_static.json"
SMOKE_SCHEDULE = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "amrex_smoke"
    / "gourbin_enabled"
    / "three_seed_schedule.csv"
)


REQUIRED_FILES = [
    "scripts/run_gourbin_milestone_b_hardening.py",
    "cluster/olivia/slurm_gourbin_milestone_b_hardening.sbatch",
    "docs/MILESTONE_B_OLIVIA_SMOKE_RESULT.md",
]

SOURCE_TOKEN_CHECKS = {
    "native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinWarpXCoupling.H": [
        "m_rho_pic_old_initialized",
        "AllRhoPicOldInitialized",
        "m_force_field_adapters",
    ],
    "native_amrex_gourbin/warpx_overlay/Source/Gourbin/GourbinWarpXCoupling.cpp": [
        "m_rho_pic_old_initialized",
        "rho_pic_old_initialized",
        "native_seed_particle_count",
        "first div_j_pic fallback is zeroed",
        "AllRhoPicOldInitialized",
        "force_field_adapters",
        "debug_fixed_ionization_source",
    ],
    "native_amrex_gourbin/src/GourbinSeedSchedule.cpp": [
        "Duplicate seed schedule column",
        "optional_cell(row, columns, \"macro_index\")",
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


def validate_schedule() -> list[str]:
    issues: list[str] = []
    if not SMOKE_SCHEDULE.exists():
        return [f"smoke_schedule_missing:{workspace_path(SMOKE_SCHEDULE)}"]
    with SMOKE_SCHEDULE.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        headers = reader.fieldnames or []
        if len(headers) != len(set(headers)):
            issues.append("smoke_schedule_duplicate_header")
        required = {
            "case_id",
            "time_s",
            "x_m",
            "y_m",
            "z_m",
            "r_m",
            "kinetic_energy_eV",
            "ux",
            "uy",
            "uz",
            "weight_real_electrons",
        }
        missing = sorted(required - set(headers))
        for column in missing:
            issues.append(f"smoke_schedule_required_column_missing:{column}")
        rows = list(reader)
    if len(rows) != 3:
        issues.append(f"smoke_schedule_expected_3_rows_got:{len(rows)}")
    try:
        weight = sum(float(row["weight_real_electrons"]) for row in rows)
    except (KeyError, ValueError) as exc:
        issues.append(f"smoke_schedule_weight_parse_failed:{exc}")
    else:
        if abs(weight - 6.0e6) > 0.5:
            issues.append(f"smoke_schedule_weight_sum_invalid:{weight}")
    return issues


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
    return issues


def validate_optional_run_evidence(path: Path | None) -> list[str]:
    if path is None:
        return []
    if not path.exists():
        return [f"hardening_report_missing:{workspace_path(path)}"]
    payload = json.loads(path.read_text(encoding="utf-8"))
    issues: list[str] = []
    if payload.get("status") != "passed":
        issues.append(f"hardening_report_status_not_passed:{payload.get('status')}")
    if len(payload.get("mpi_seed_uniqueness", [])) < 3:
        issues.append("hardening_report_mpi_rank_count_missing")
    for item in payload.get("mpi_seed_uniqueness", []):
        if item.get("mode") != "native_seed_uniqueness_without_gourbin_poisson_replacement":
            issues.append(f"hardening_report_mpi_seed_mode_invalid:{item.get('label')}")
    if payload.get("restart_equivalence") is None:
        issues.append("hardening_report_restart_equivalence_missing")
    if payload.get("adapter_layout") is None:
        issues.append("hardening_report_adapter_layout_missing")
    return issues


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--hardening-report", type=Path, default=None)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    issues: list[str] = []
    issues.extend(validate_schedule())
    issues.extend(validate_tokens())
    issues.extend(validate_optional_run_evidence(args.hardening_report))
    payload: dict[str, Any] = {
        "status": "amrex_milestone_b_hardening_static_passed" if not issues else "failed",
        "scope": "static_hardening_artifacts_not_final_physics",
        "reviewed_source_commit": git_commit(),
        "issue_count": len(issues),
        "issues": issues,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"{payload['status']} issues={len(issues)} output={workspace_path(args.output)}")
    if issues:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
