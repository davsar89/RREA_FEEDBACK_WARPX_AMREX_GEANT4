"""Exercise native WarpX charge/current deposition array readback.

This is a RAM-light binding smoke, not a final paper run. It reuses the tiny
paper-extent RZ particle-container setup, injects a small sample of weighted
macro-particles from every fixed Gourbin seed schedule, deposits charge density
into ``rho_fp``, advances one native step to exercise current deposition, and
reads back the native ``rho_fp`` and ``current_fp`` MultiFabs.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import warnings
from pathlib import Path
from typing import Any

import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "1")

from gourbin_pywarpx_final_driver import (  # noqa: E402
    DEFAULT_CONTRACT,
    ROOT,
    load_json,
    probe_pywarpx_environment,
    resolve_workspace_path,
    select_cases,
    workspace_path,
)
from gourbin_pywarpx_native_particle_container_smoke import (  # noqa: E402
    NATIVE_DOMAIN,
    configure_native_paper_rz_particle_domain,
    read_schedule_rows,
)


DEFAULT_OUTPUT_DIR = (
    ROOT / "cases" / "gourbin_2024" / "final_solver_native_deposition_readback_smoke"
)
DEFAULT_ROWS_PER_CASE = 10
E_CHARGE_C = 1.602176634e-19
C_M_PER_S = 299792458.0


def build_schedule_rows(cases: list[dict[str, Any]], rows_per_case: int) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    schedule_rows: list[dict[str, Any]] = []
    case_payloads: list[dict[str, Any]] = []
    for case_index, case in enumerate(cases):
        case_id = str(case["case_id"])
        case_contract = load_json(resolve_workspace_path(str(case["contract_path"])))
        schedule_path = resolve_workspace_path(
            str(case_contract["fixed_source"]["seed_schedule_path"])
        )
        rows = read_schedule_rows(schedule_path, case_id, rows_per_case)
        expected_weight = float(sum(row["weight"] for row in rows))
        schedule_rows.extend({**row, "case_index": case_index} for row in rows)
        case_payloads.append(
            {
                "case_id": case_id,
                "case_index": case_index,
                "seed_schedule_path": workspace_path(schedule_path),
                "sampled_schedule_rows": len(rows),
                "expected_weight_sum": expected_weight,
                "expected_charge_c": -E_CHARGE_C * expected_weight,
            }
        )
    return schedule_rows, case_payloads


def particle_arrays(rows: list[dict[str, Any]]) -> dict[str, np.ndarray]:
    return {
        "x": np.array([row["x_m"] for row in rows], dtype=float),
        "y": np.array([row["y_m"] for row in rows], dtype=float),
        "z": np.array([row["z_m"] for row in rows], dtype=float),
        # Schedules store dimensionless gamma*beta; WarpX expects gamma*v in m/s.
        "ux": C_M_PER_S * np.array([row["ux"] for row in rows], dtype=float),
        "uy": C_M_PER_S * np.array([row["uy"] for row in rows], dtype=float),
        "uz": C_M_PER_S * np.array([row["uz"] for row in rows], dtype=float),
        "w": np.array([row["weight"] for row in rows], dtype=float),
        "gourbin_case_index": np.array(
            [row["case_index"] for row in rows], dtype=float
        ),
        "gourbin_macro_index": np.array(
            [row["macro_index"] for row in rows], dtype=float
        ),
        "gourbin_kinetic_energy_eV": np.array(
            [row["kinetic_energy_eV"] for row in rows], dtype=float
        ),
        "gourbin_schedule_time_s": np.array(
            [row["time_s"] for row in rows], dtype=float
        ),
    }


def finite_array_summary(name: str, array: np.ndarray) -> dict[str, Any]:
    finite = np.isfinite(array)
    finite_count = int(np.count_nonzero(finite))
    nonzero = np.abs(array) > 0.0
    return {
        "name": name,
        "read_back": True,
        "shape": [int(item) for item in array.shape],
        "size": int(array.size),
        "finite_count": finite_count,
        "all_finite": finite_count == int(array.size),
        "nonzero_count": int(np.count_nonzero(nonzero)),
        "sum": float(np.sum(array)) if array.size else 0.0,
        "abs_sum": float(np.sum(np.abs(array))) if array.size else 0.0,
        "min": float(np.min(array)) if array.size else 0.0,
        "max": float(np.max(array)) if array.size else 0.0,
        "abs_max": float(np.max(np.abs(array))) if array.size else 0.0,
    }


def read_multifab_array(wrapper_factory: Any) -> np.ndarray:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        wrapper = wrapper_factory(0)
        return np.asarray(wrapper[()], dtype=float)


def ensure_rho_multifab_allocated(fields_module: Any) -> str:
    try:
        read_multifab_array(fields_module.RhoFPWrapper)
        return "rho_fp_preallocated"
    except Exception:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            fields_module.MultiFabWrapper(
                mf_name="rho_fp",
                level=0,
                create_new=True,
                ncomp=2,
                ngrow=4,
                initial_value=0.0,
            )
        return "rho_fp_allocated_in_native_multifab_register"


def write_field_npz(path: Path, arrays: dict[str, np.ndarray]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(path, **arrays)


def write_case_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    fieldnames = [
        "case_id",
        "case_index",
        "status",
        "sampled_schedule_rows",
        "expected_weight_sum",
        "expected_charge_c",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({name: row.get(name, "") for name in fieldnames})


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Native Deposition-Array Readback Smoke",
        "",
        "Generated by `scripts/gourbin_pywarpx_native_deposition_readback_smoke.py`.",
        "",
        "This is not final-run evidence. It proves a small weighted sample of",
        "the fixed seed schedules can be deposited into native WarpX field",
        "MultiFabs and read back without expanding to single-real-electron",
        "records.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Scope: `{payload['scope']}`.",
        f"- Sampled macro-particles: `{payload['macro_particle_records_injected']}`.",
        f"- Charge density array read back: `{payload['charge_density_array_read_back']}`.",
        f"- Current arrays read back: `{payload['current_arrays_read_back']}`.",
        f"- Any current array nonzero: `{payload['any_current_array_nonzero']}`.",
        f"- Launch allowed: `{payload['launch_allowed']}`.",
        "",
        "## Native Field Arrays",
        "",
        "| Field | Shape | Nonzero Cells | Abs Max |",
        "| --- | --- | ---: | ---: |",
    ]
    for summary in payload["field_array_summaries"]:
        lines.append(
            f"| `{summary['name']}` | `{summary['shape']}` | "
            f"`{summary['nonzero_count']}` | `{summary['abs_max']}` |"
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def run_smoke(cases: list[dict[str, Any]], output_dir: Path, rows_per_case: int) -> dict[str, Any]:
    import pywarpx
    import pywarpx.fields as fields
    from pywarpx.particle_containers import ParticleContainerWrapper

    schedule_rows, case_payloads = build_schedule_rows(cases, rows_per_case)
    arrays = particle_arrays(schedule_rows)
    expected_particle_count = len(schedule_rows)
    expected_weight_sum = float(np.sum(arrays["w"]))
    expected_total_charge_c = -E_CHARGE_C * expected_weight_sum

    native_initialized = False
    validation_errors: list[str] = []
    particle_count_after_injection = -1
    particle_count_after_step = -1
    weight_sum_after_injection = math.nan
    weight_sum_after_step = math.nan
    rho_array = np.array([], dtype=float)
    current_arrays: dict[str, np.ndarray] = {}
    rho_allocation_method = "not_attempted"

    try:
        configure_native_paper_rz_particle_domain(output_dir)
        pywarpx.warpx.init(max_step=NATIVE_DOMAIN["max_step"])
        native_initialized = True
        container = pywarpx.libwarpx.warpx.multi_particle_container().get("electrons")
        container.add_particles(unique_particles=False, **arrays)
        particle_count_after_injection = int(
            container.total_number_of_particles(True, False)
        )
        weight_sum_after_injection = float(container.sum_particle_weight(False))

        wrapper = ParticleContainerWrapper("electrons")
        rho_allocation_method = ensure_rho_multifab_allocated(fields)
        wrapper.deposit_charge_density(0, clear_rho=True, sync_rho=True)
        rho_array = read_multifab_array(fields.RhoFPWrapper)

        pywarpx.warpx.step(1)
        particle_count_after_step = int(container.total_number_of_particles(True, False))
        weight_sum_after_step = float(container.sum_particle_weight(False))
        for name, factory in [
            ("Jx_fp", fields.JxFPWrapper),
            ("Jy_fp", fields.JyFPWrapper),
            ("Jz_fp", fields.JzFPWrapper),
        ]:
            current_arrays[name] = read_multifab_array(factory)
    except Exception as exc:  # pragma: no cover - environment dependent
        validation_errors.append(
            f"native_deposition_readback_smoke_failed:{type(exc).__name__}:{exc}"
        )
    finally:
        if native_initialized:
            try:
                pywarpx.warpx.finalize()
                pywarpx.libwarpx.initialized = False
            except Exception as exc:  # pragma: no cover - environment dependent
                validation_errors.append(
                    f"native_finalize_failed:{type(exc).__name__}:{exc}"
                )

    field_arrays = {"rho_fp": rho_array, **current_arrays}
    field_array_summaries = [
        finite_array_summary(name, array) for name, array in field_arrays.items()
    ]
    charge_summary = field_array_summaries[0] if field_array_summaries else {}
    current_summaries = [
        summary for summary in field_array_summaries if summary["name"].startswith("J")
    ]
    charge_density_array_read_back = (
        bool(charge_summary)
        and charge_summary.get("all_finite") is True
        and int(charge_summary.get("nonzero_count", 0)) > 0
        and float(charge_summary.get("abs_sum", 0.0)) > 0.0
    )
    current_arrays_read_back = (
        len(current_summaries) == 3
        and all(summary.get("all_finite") is True for summary in current_summaries)
        and all(int(summary.get("size", 0)) > 0 for summary in current_summaries)
    )
    any_current_array_nonzero = any(
        int(summary.get("nonzero_count", 0)) > 0
        and float(summary.get("abs_sum", 0.0)) > 0.0
        for summary in current_summaries
    )
    field_npz_path = output_dir / "native_deposition_readback_fields.npz"
    write_field_npz(field_npz_path, field_arrays)

    for case in case_payloads:
        case["status"] = (
            "native_deposition_readback_smoke_ready_not_final_run"
            if int(case["sampled_schedule_rows"]) == rows_per_case
            else "native_deposition_readback_smoke_failed"
        )
        case["final_run_validated"] = False

    if particle_count_after_injection != expected_particle_count:
        validation_errors.append("particle_count_after_injection_mismatch")
    if particle_count_after_step != expected_particle_count:
        validation_errors.append("particle_count_after_step_mismatch")
    if expected_weight_sum <= 0.0 or not math.isfinite(expected_weight_sum):
        validation_errors.append("expected_weight_sum_not_positive")
    if not math.isfinite(weight_sum_after_step):
        validation_errors.append("weight_sum_after_step_not_finite")
    elif abs(weight_sum_after_step - expected_weight_sum) / expected_weight_sum > 1.0e-12:
        validation_errors.append("weight_sum_after_step_mismatch")
    if not charge_density_array_read_back:
        validation_errors.append("charge_density_array_not_read_back")
    if not current_arrays_read_back:
        validation_errors.append("current_arrays_not_read_back")
    if not any_current_array_nonzero:
        validation_errors.append("current_arrays_all_zero")
    if any(case["status"].endswith("failed") for case in case_payloads):
        validation_errors.append("case_sampling_failed")

    ready_case_count = sum(
        1
        for case in case_payloads
        if case["status"] == "native_deposition_readback_smoke_ready_not_final_run"
    )
    status = (
        "native_deposition_readback_smoke_ready_not_executable_final_runs"
        if not validation_errors
        and len(cases) == 9
        and ready_case_count == 9
        and expected_particle_count == rows_per_case * 9
        else "native_deposition_readback_smoke_failed"
    )
    return {
        "description": "Native PyWarpX/libwarpx charge-current deposition array readback smoke for Gourbin weighted seeds.",
        "generated_by": "scripts/gourbin_pywarpx_native_deposition_readback_smoke.py",
        "status": status,
        "scope": "native_deposition_readback_smoke_only_not_executable_final_solver_not_paper_promotion",
        "contract_path": workspace_path(DEFAULT_CONTRACT),
        "case_count": len(cases),
        "ready_case_count": ready_case_count,
        "rows_per_case": rows_per_case,
        "total_sampled_schedule_rows": expected_particle_count,
        "native_domain": NATIVE_DOMAIN,
        "native_warpx_initialized": native_initialized,
        "actual_warpx_particle_container_used": True,
        "particle_array_injection_method": "WarpXParticleContainer.add_particles",
        "particle_push_steps": 1,
        "charge_density_deposition_method": "ParticleContainerWrapper.deposit_charge_density",
        "charge_density_array_name": "rho_fp",
        "charge_density_array_allocation_method": rho_allocation_method,
        "current_array_name": "current_fp",
        "current_array_components": ["Jx_fp", "Jy_fp", "Jz_fp"],
        "particle_count_after_injection": particle_count_after_injection,
        "particle_count_after_step": particle_count_after_step,
        "expected_particle_count": expected_particle_count,
        "weight_sum_after_injection": weight_sum_after_injection,
        "weight_sum_after_step": weight_sum_after_step,
        "expected_weight_sum": expected_weight_sum,
        "expected_total_charge_c": expected_total_charge_c,
        "charge_density_array_read_back": charge_density_array_read_back,
        "current_arrays_read_back": current_arrays_read_back,
        "any_current_array_nonzero": any_current_array_nonzero,
        "field_array_summaries": field_array_summaries,
        "field_arrays_npz_path": workspace_path(field_npz_path),
        "single_real_electron_records_used": False,
        "macro_particle_records_injected": expected_particle_count,
        "max_macro_particles_in_smoke": expected_particle_count,
        "final_particle_grid_bound": False,
        "final_run_validated": False,
        "launch_allowed": False,
        "validation_error_count": len(validation_errors),
        "validation_errors": validation_errors,
        "pywarpx_environment": probe_pywarpx_environment(),
        "cases": case_payloads,
    }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--contract", type=Path, default=DEFAULT_CONTRACT)
    parser.add_argument("--case-id", default="all")
    parser.add_argument("--rows-per-case", type=int, default=DEFAULT_ROWS_PER_CASE)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    contract = load_json(args.contract)
    cases = select_cases(contract, args.case_id)
    if args.case_id != "all":
        raise SystemExit("This smoke is defined for --case-id all so every paper rate is sampled.")
    if args.rows_per_case <= 0 or args.rows_per_case > 100:
        raise SystemExit("--rows-per-case must be in [1, 100] for RAM-light smoke mode.")

    args.output_dir.mkdir(parents=True, exist_ok=True)
    payload = run_smoke(cases, args.output_dir, args.rows_per_case)
    json_path = args.output_dir / "native_deposition_readback_smoke_summary.json"
    csv_path = args.output_dir / "native_deposition_readback_smoke_summary.csv"
    md_path = args.output_dir / "native_deposition_readback_smoke_summary.md"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_case_csv(csv_path, payload["cases"])
    write_markdown(md_path, payload)
    print(
        "Wrote native deposition-readback smoke; "
        f"status={payload['status']} cases={payload['case_count']} "
        f"ready={payload['ready_case_count']} particles={payload['particle_count_after_step']}"
    )
    if payload["status"] != "native_deposition_readback_smoke_ready_not_executable_final_runs":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
