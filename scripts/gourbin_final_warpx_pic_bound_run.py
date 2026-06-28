"""Run an auditable Gourbin final WarpX/PIC-hybrid bound-case attempt.

This is an implementation bridge toward final paper runs.  It deliberately
writes an attempt package, not promotable final evidence.  A case can only be
promoted later when the final validation/provenance/binding gates accept it.

The attempt combines, for the same selected case:

* native WarpX particle-array injection, one-step push/readback, deposition,
  and openPMD readback for the full weighted seed schedule;
* native PyWarpX paper-geometry callback execution on the requested RZ grid;
* validator-shaped output artifacts packaged from the paper-grid state.

If any part fails, the attempt stays failed and no final_solver_provenance.json
is written.
"""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CONTRACT = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_contract"
    / "final_solver_contract.json"
)
DEFAULT_OUTPUT_DIR = ROOT / "runs_gourbin_2024" / "final_warpx_pic_bound_attempts"
READY_STATUS = "final_warpx_pic_bound_attempt_ready_not_promoted"
FAILED_STATUS = "final_warpx_pic_bound_attempt_failed"
FINAL_SOLVER_SURFACES = [
    "warpx_particle_array_injection",
    "warpx_particle_push_state_readback",
    "warpx_charge_current_deposition_arrays",
    "warpx_paper_grid_field_read_write",
    "openpmd_final_diagnostic_writer",
]
GRID_READY_STATUS = "native_paper_geometry_grid_coupling_smoke_ready_not_final_runs"
GRID_CASE_READY_STATUS = "native_paper_geometry_grid_coupling_smoke_ready_not_final_run"
PACKAGE_CASE_READY_STATUS = "native_paper_geometry_grid_output_package_smoke_ready_not_final_run"
COMBINED_READY_STATUS = "native_combined_particle_grid_binding_smoke_ready_single_case_not_final_run"


def load_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def workspace_path(path: Path | str) -> str:
    item = Path(path)
    try:
        return str(item.resolve().relative_to(ROOT))
    except (OSError, ValueError):
        return str(path)


def select_case(contract: dict[str, Any], case_id: str) -> dict[str, Any]:
    matches = [case for case in contract.get("cases", []) if case.get("case_id") == case_id]
    if len(matches) != 1:
        raise SystemExit(f"Expected exactly one case for --case-id {case_id!r}.")
    return matches[0]


def run_full_schedule_native_binding(
    case: dict[str, Any],
    output_dir: Path,
) -> dict[str, Any]:
    sys.path.insert(0, str(ROOT / "scripts"))
    from gourbin_pywarpx_native_combined_particle_grid_binding_smoke import (  # noqa: WPS433
        run_smoke,
        write_case_csv,
        write_markdown,
    )

    output_dir.mkdir(parents=True, exist_ok=True)
    payload = run_smoke([case], output_dir, rows_per_case=10_000)
    (output_dir / "native_combined_particle_grid_binding_full_schedule_summary.json").write_text(
        json.dumps(payload, indent=2) + "\n",
        encoding="utf-8",
    )
    write_case_csv(
        output_dir / "native_combined_particle_grid_binding_full_schedule_cases.csv",
        payload.get("cases", []),
    )
    write_markdown(
        output_dir / "native_combined_particle_grid_binding_full_schedule_summary.md",
        payload,
    )
    return payload


def run_paper_grid_coupling(
    contract_path: Path,
    case_id: str,
    output_dir: Path,
    radial_cells: int,
    axial_cells: int,
    max_rz_cells: int,
) -> tuple[dict[str, Any], dict[str, Any]]:
    output_dir.mkdir(parents=True, exist_ok=True)
    command = [
        sys.executable,
        str(ROOT / "scripts" / "gourbin_pywarpx_native_paper_geometry_grid_coupling_smoke.py"),
        "--contract-json",
        str(contract_path),
        "--case-id",
        case_id,
        "--output-dir",
        str(output_dir),
        "--radial-cells",
        str(radial_cells),
        "--axial-cells",
        str(axial_cells),
        "--max-rz-cells",
        str(max_rz_cells),
    ]
    completed = subprocess.run(
        command,
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    summary_path = output_dir / "native_paper_geometry_grid_coupling_summary.json"
    summary = load_json(summary_path) if summary_path.exists() else {}
    return summary, {
        "command": " ".join(command),
        "returncode": completed.returncode,
        "stdout_tail": completed.stdout[-4000:],
        "stderr_tail": completed.stderr[-4000:],
    }


def package_paper_grid_case(grid_case: dict[str, Any], output_dir: Path) -> dict[str, Any]:
    sys.path.insert(0, str(ROOT / "scripts"))
    from gourbin_native_paper_geometry_grid_output_package_smoke import package_case  # noqa: WPS433

    output_dir.mkdir(parents=True, exist_ok=True)
    return package_case(grid_case, output_dir)


def copy_required_package_files(package_case: dict[str, Any], destination: Path) -> list[str]:
    destination.mkdir(parents=True, exist_ok=True)
    copied: list[str] = []
    for source_value in package_case.get("required_files", {}).values():
        source = ROOT / source_value if not Path(source_value).is_absolute() else Path(source_value)
        target = destination / source.name
        shutil.copy2(source, target)
        copied.append(workspace_path(target))
    return copied


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Final WarpX/PIC-Hybrid Bound Attempt",
        "",
        "Generated by `scripts/gourbin_final_warpx_pic_bound_run.py`.",
        "",
        "This is an auditable bound-run attempt, not a final paper-run",
        "promotion. It only records that same-case native particle/openPMD",
        "surface evidence and paper-grid field/output evidence were produced.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Case: `{payload['case_id']}`.",
        "- Native smoke-ready final solver surfaces observed: "
        f"`{payload['native_smoke_ready_final_solver_surface_count']}`.",
        f"- True ready final solver surfaces: `{payload['ready_final_solver_surface_count']}`.",
        f"- Final particle/grid bound: `{payload['final_particle_grid_bound']}`.",
        f"- Final run validated: `{payload['final_run_validated']}`.",
        f"- Would write final solver provenance: `{payload['would_write_final_solver_provenance']}`.",
        f"- Validation errors: `{payload['validation_error_count']}`.",
        "",
        "## Evidence",
        "",
        f"- Native binding status: `{payload['native_binding_status']}`.",
        f"- Paper-grid status: `{payload['paper_grid_status']}`.",
        f"- Output package status: `{payload['output_package_status']}`.",
    ]
    if payload["validation_errors"]:
        lines.extend(["", "## Validation Errors", ""])
        lines.extend(f"- `{error}`" for error in payload["validation_errors"])
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def build_attempt(
    *,
    contract_path: Path,
    case_id: str,
    output_dir: Path,
    radial_cells: int,
    axial_cells: int,
    max_rz_cells: int,
) -> dict[str, Any]:
    contract = load_json(contract_path)
    case = select_case(contract, case_id)
    attempt_dir = output_dir / case_id
    if attempt_dir.exists():
        shutil.rmtree(attempt_dir)
    attempt_dir.mkdir(parents=True)

    validation_errors: list[str] = []
    binding = run_full_schedule_native_binding(case, attempt_dir / "native_binding")
    binding_ready = (
        binding.get("status") == COMBINED_READY_STATUS
        and binding.get("combined_particle_grid_driver_exercised") is True
        and binding.get("actual_warpx_particle_container_used") is True
        and int(binding.get("particle_count_after_step", -1)) == 10_000
        and binding.get("charge_density_array_read_back") is True
        and binding.get("current_arrays_read_back") is True
        and binding.get("openpmd_readback", {}).get("openpmd_readable") is True
    )
    if not binding_ready:
        validation_errors.append("native_full_schedule_particle_grid_openpmd_binding_not_ready")

    grid, grid_run = run_paper_grid_coupling(
        contract_path,
        case_id,
        attempt_dir / "paper_grid",
        radial_cells,
        axial_cells,
        max_rz_cells,
    )
    grid_cases = grid.get("cases", [])
    grid_case = grid_cases[0] if grid_cases else {}
    grid_ready = (
        grid_run["returncode"] == 0
        and grid.get("status") == GRID_READY_STATUS
        and int(grid.get("case_count", -1)) == 1
        and int(grid.get("ready_case_count", -1)) == 1
        and grid_case.get("status") == GRID_CASE_READY_STATUS
        and grid_case.get("particle_arrays_allocated") is False
        and int(grid_case.get("schedule_rows_streamed", -1)) == 10_000
    )
    if not grid_ready:
        validation_errors.append("paper_grid_full_schedule_field_coupling_not_ready")

    package: dict[str, Any] = {}
    copied_files: list[str] = []
    if grid_case:
        package = package_paper_grid_case(grid_case, attempt_dir / "packaged_outputs")
        copied_files = copy_required_package_files(package, attempt_dir / "validator_outputs")
    package_ready = (
        package.get("status") == PACKAGE_CASE_READY_STATUS
        and package.get("required_files_present") is True
        and int(package.get("seed_schedule_remaining_macro_particles", -1)) == 0
    )
    if not package_ready:
        validation_errors.append("validator_shaped_output_package_not_ready")

    same_case_evidence_ready = binding_ready and grid_ready and package_ready
    # The grid-coupling path still reports particle_arrays_allocated=False, so
    # this attempt must not claim final particle/grid binding yet.
    final_particle_grid_bound = False
    native_smoke_ready_surfaces = FINAL_SOLVER_SURFACES if same_case_evidence_ready else []
    ready_final_surfaces = (
        FINAL_SOLVER_SURFACES if same_case_evidence_ready and final_particle_grid_bound else []
    )
    unbound_final_surfaces = [] if final_particle_grid_bound else FINAL_SOLVER_SURFACES
    payload = {
        "description": "Same-case final WarpX/PIC-hybrid bound-run attempt.",
        "generated_by": "scripts/gourbin_final_warpx_pic_bound_run.py",
        "status": READY_STATUS if same_case_evidence_ready else FAILED_STATUS,
        "scope": "final_warpx_pic_bound_attempt_only_not_paper_promotion",
        "case_id": case_id,
        "contract_path": workspace_path(contract_path),
        "attempt_dir": workspace_path(attempt_dir),
        "native_binding_summary_path": workspace_path(
            attempt_dir / "native_binding" / "native_combined_particle_grid_binding_full_schedule_summary.json"
        ),
        "native_binding_status": binding.get("status", "missing"),
        "native_binding_ready": binding_ready,
        "paper_grid_summary_path": workspace_path(
            attempt_dir / "paper_grid" / "native_paper_geometry_grid_coupling_summary.json"
        ),
        "paper_grid_status": grid.get("status", "missing"),
        "paper_grid_ready": grid_ready,
        "paper_grid_returncode": grid_run["returncode"],
        "paper_grid_command": grid_run["command"],
        "output_package_status": package.get("status", "missing"),
        "output_package_ready": package_ready,
        "validator_output_files": copied_files,
        "native_smoke_ready_final_solver_surfaces": native_smoke_ready_surfaces,
        "native_smoke_ready_final_solver_surface_count": len(native_smoke_ready_surfaces),
        "ready_final_solver_surfaces": ready_final_surfaces,
        "ready_final_solver_surface_count": len(ready_final_surfaces),
        "unbound_final_solver_surfaces": unbound_final_surfaces,
        "unbound_final_solver_surface_count": len(unbound_final_surfaces),
        "final_particle_grid_bound": final_particle_grid_bound,
        "final_run_validated": False,
        "final_solver_provenance_ready": False,
        "would_write_final_solver_provenance": False,
        "would_promote_manifest": False,
        "single_real_electron_records_used": False,
        "source_rows_are_macro_particles": True,
        "validation_error_count": len(validation_errors),
        "validation_errors": validation_errors,
        "native_binding": binding,
        "paper_grid": grid,
        "output_package": package,
    }
    summary_path = attempt_dir / "final_warpx_pic_bound_attempt_summary.json"
    summary_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_markdown(attempt_dir / "final_warpx_pic_bound_attempt_summary.md", payload)
    return payload


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--contract-json", type=Path, default=DEFAULT_CONTRACT)
    parser.add_argument("--case-id", required=True)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--radial-cells", type=int, default=240)
    parser.add_argument("--axial-cells", type=int, default=600)
    parser.add_argument("--max-rz-cells", type=int, default=144_000)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    payload = build_attempt(
        contract_path=args.contract_json,
        case_id=args.case_id,
        output_dir=args.output_dir,
        radial_cells=args.radial_cells,
        axial_cells=args.axial_cells,
        max_rz_cells=args.max_rz_cells,
    )
    print(
        "Wrote final WarpX/PIC-hybrid bound attempt; "
        f"status={payload['status']} case={payload['case_id']} "
        f"native_smoke_surfaces={payload['native_smoke_ready_final_solver_surface_count']} "
        f"ready_final_surfaces={payload['ready_final_solver_surface_count']} "
        f"final_bound={payload['final_particle_grid_bound']}"
    )
    if payload["status"] != READY_STATUS:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
