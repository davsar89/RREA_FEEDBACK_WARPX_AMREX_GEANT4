"""Preflight and launch planner for the AMReX/WarpX Gourbin final path.

This driver does not run WarpX by default.  It exists to keep final execution
behind the static validator gate and to print the exact build/run commands for
a source-built WarpX executable with the Gourbin AMReX extension.  Line-numbered
review bundles are generated on demand, not required as checked-in artifacts.
"""

from __future__ import annotations

import argparse
import json
import shlex
import subprocess
import sys
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_TEMPLATE_DIR = ROOT / "cases" / "gourbin_2024" / "amrex_final_templates"
DEFAULT_BUNDLE = ROOT / "docs" / "GOURBIN_2024_AMREX_CODE_BUNDLE.md"
DEFAULT_EXECUTABLE = ROOT / "build" / "warpx-gourbin" / "bin" / "warpx.rz"
DEFAULT_OUTPUT_DIR = ROOT / "runs_gourbin_2024" / "amrex_final"
DEFAULT_PREPARED_WARPX_SOURCE = ROOT / "build" / "WarpX-26.06-gourbin-src"


def workspace_path(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(ROOT))
    except (OSError, ValueError):
        return str(path)


def run_command(command: list[str]) -> int:
    print("+ " + " ".join(shlex.quote(part) for part in command))
    return subprocess.call(command, cwd=ROOT)


def regenerate_templates(template_dir: Path) -> None:
    command = [
        sys.executable,
        "scripts/generate_gourbin_amrex_final_templates.py",
        "--output-dir",
        str(template_dir),
    ]
    rc = run_command(command)
    if rc != 0:
        raise SystemExit(rc)


def load_template_manifest(template_dir: Path) -> dict[str, Any]:
    manifest = template_dir / "amrex_final_template_manifest.json"
    if not manifest.exists():
        raise SystemExit(
            "AMReX final templates are missing; run "
            "`python scripts/generate_gourbin_amrex_final_templates.py` first."
        )
    return json.loads(manifest.read_text(encoding="utf-8"))


def validate_preflight(args: argparse.Namespace) -> None:
    regenerate_templates(args.template_dir)
    command = [
        sys.executable,
        "scripts/validate_gourbin_amrex_final_requirements.py",
        "--template-dir",
        str(args.template_dir),
    ]
    rc = run_command(command)
    if rc != 0:
        raise SystemExit(rc)


def build_commands(args: argparse.Namespace) -> list[str]:
    build_dir = args.build_dir.resolve()
    install_dir = args.install_prefix.resolve()
    upstream_source_dir = args.warpx_source_dir.resolve()
    prepared_source_dir = args.prepared_warpx_source_dir.resolve()
    overlay_dir = ROOT / "native_amrex_gourbin"
    return [
        " ".join(
            [
                shlex.quote(sys.executable),
                "scripts/prepare_gourbin_warpx_source.py",
                "--warpx-source",
                shlex.quote(str(upstream_source_dir)),
                "--output-dir",
                shlex.quote(str(prepared_source_dir)),
                "--overlay-dir",
                shlex.quote(str(overlay_dir)),
                "--force",
            ]
        ),
        " ".join(
            [
                "cmake",
                "-S",
                shlex.quote(str(prepared_source_dir)),
                "-B",
                shlex.quote(str(build_dir)),
                "-DWarpX_DIMS=RZ",
                "-DWarpX_APP=ON",
                "-DWarpX_OPENPMD=ON",
                "-DWarpX_MPI=ON",
                "-DWarpX_QED=OFF",
                f"-DGOURBIN_AMREX_OVERLAY={shlex.quote(str(overlay_dir))}",
                "-DGOURBIN_AMREX_BUILD_STANDALONE=OFF",
                "-DGOURBIN_AMREX_INSTALL=OFF",
                f"-DCMAKE_INSTALL_PREFIX={shlex.quote(str(install_dir))}",
            ]
        ),
        " ".join(["cmake", "--build", shlex.quote(str(build_dir)), "--parallel"]),
        " ".join(["cmake", "--install", shlex.quote(str(build_dir))]),
    ]


def slurm_command(args: argparse.Namespace) -> str:
    return " ".join(
        [
            "GOURBIN_WARPX_EXE=" + shlex.quote(str(args.executable.resolve())),
            "GOURBIN_TEMPLATE_DIR=" + shlex.quote(str(args.template_dir.resolve())),
            "GOURBIN_OUTPUT_DIR=" + shlex.quote(str(args.output_dir.resolve())),
            "sbatch",
            "scripts/slurm_gourbin_2024_amrex_final.sbatch",
        ]
    )


def write_launch_plan(args: argparse.Namespace) -> None:
    manifest = load_template_manifest(args.template_dir)
    payload = {
        "status": "amrex_final_launch_plan_ready_not_submitted",
        "scope": "static_validator_and_source_built_warpx_gate",
        "source_integration_required": True,
        "source_integration_note": (
            "The Slurm launcher requires a source-built WarpX executable that "
            "is prepared by scripts/prepare_gourbin_warpx_source.py, links "
            "native_amrex_gourbin::gourbin_amrex_field_solver, and calls "
            "gourbin::warpx::GourbinWarpXCoupling::BeforeFieldSolve from the "
            "WarpX electrostatic field-solve stage."
        ),
        "overlay_cmake_target": "gourbin_amrex_field_solver",
        "warpx_handoff_symbol": "gourbin::warpx::GourbinWarpXCoupling::BeforeFieldSolve",
        "prepare_source_script": "scripts/prepare_gourbin_warpx_source.py",
        "prepared_warpx_source_dir": workspace_path(args.prepared_warpx_source_dir),
        "olivia_pre_submission_quota_command": "cost",
        "case_count": len(manifest.get("cases", [])),
        "template_manifest": workspace_path(args.template_dir / "amrex_final_template_manifest.json"),
        "review_bundle_note": (
            "Generate docs/GOURBIN_2024_AMREX_CODE_BUNDLE.md on demand with "
            "scripts/generate_gourbin_amrex_code_bundle.py when a reviewer "
            "or evidence package explicitly requires it."
        ),
        "executable": workspace_path(args.executable),
        "build_commands": build_commands(args),
        "slurm_command": slurm_command(args),
        "olivia_submission_allowed": args.executable.exists(),
    }
    args.output_dir.mkdir(parents=True, exist_ok=True)
    path = args.output_dir / "amrex_final_launch_plan.json"
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"Wrote {workspace_path(path)}")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["preflight", "plan-build", "plan-slurm"])
    parser.add_argument("--template-dir", type=Path, default=DEFAULT_TEMPLATE_DIR)
    parser.add_argument("--bundle", type=Path, default=DEFAULT_BUNDLE, help=argparse.SUPPRESS)
    parser.add_argument("--warpx-source-dir", type=Path, default=ROOT / "external" / "WarpX-26.06")
    parser.add_argument("--prepared-warpx-source-dir", type=Path, default=DEFAULT_PREPARED_WARPX_SOURCE)
    parser.add_argument("--build-dir", type=Path, default=ROOT / "build" / "warpx-gourbin")
    parser.add_argument("--install-prefix", type=Path, default=ROOT / "build" / "warpx-gourbin-install")
    parser.add_argument("--executable", type=Path, default=DEFAULT_EXECUTABLE)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    validate_preflight(args)
    if args.mode == "preflight":
        return
    write_launch_plan(args)
    if args.mode == "plan-build":
        for command in build_commands(args):
            print(command)
    elif args.mode == "plan-slurm":
        print(slurm_command(args))


if __name__ == "__main__":
    main()
