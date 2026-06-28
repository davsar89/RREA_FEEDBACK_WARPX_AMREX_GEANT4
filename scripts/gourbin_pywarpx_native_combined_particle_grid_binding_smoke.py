"""Exercise a combined native particle/grid/diagnostic binding path.

This is a RAM-light binding smoke, not a final paper run. It executes one tiny
native RZ WarpX run that combines the binding surfaces previously checked by
separate smokes:

* weighted macro-particle array injection,
* one native particle push/readback,
* charge/current deposition array readback,
* paper-domain grid field write/readback through Python-side arrays,
* native openPMD electron diagnostic write/readback.

The output is intentionally not promoted to final solver binding evidence by
itself. It is a stricter combined-driver smoke that helps prevent independent
surface smokes from being mistaken for a full final paper run.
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
    select_cases,
    workspace_path,
)
from gourbin_pywarpx_native_deposition_readback_smoke import (  # noqa: E402
    E_CHARGE_C,
    build_schedule_rows,
    ensure_rho_multifab_allocated,
    finite_array_summary,
    particle_arrays,
    read_multifab_array,
)
from gourbin_pywarpx_native_openpmd_diagnostic_smoke import (  # noqa: E402
    OPENPMD_DIAG_NAME,
    clean_diagnostic_output,
    configure_native_paper_rz_openpmd_domain,
    read_openpmd_summary,
)
from gourbin_pywarpx_native_paper_geometry_grid_coupling_smoke import (  # noqa: E402
    DEFAULT_EZ_V_PER_M,
    DEFAULT_MOBILITY_M2_PER_VS,
    EPSILON0,
    PAPER_GEOMETRY,
    QE,
    grid_geometry,
)
from gourbin_pywarpx_native_particle_container_smoke import (  # noqa: E402
    NATIVE_DOMAIN,
    concatenate,
    particle_identity_pairs,
)


DEFAULT_OUTPUT_DIR = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_native_combined_particle_grid_binding_smoke"
)
DEFAULT_ROWS_PER_CASE = 10
GRID_DOMAIN = {
    "n_cell": [8, 8],
    "const_dt_s": NATIVE_DOMAIN["const_dt_s"],
    "grid_scope": "tiny_combined_particle_grid_binding_grid_not_final_resolution",
}


def write_case_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    fieldnames = [
        "case_id",
        "case_index",
        "status",
        "sampled_schedule_rows",
        "expected_weight_sum",
        "metadata_case_macro_pair_readback_ok",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({name: row.get(name, "") for name in fieldnames})


def build_paper_grid_fields(total_weight: float, output_dir: Path) -> dict[str, Any]:
    geometry = grid_geometry(GRID_DOMAIN)
    source_weight = max(total_weight, 0.0) * 1.0e-4
    low_energy_density = (
        source_weight * geometry["source_weights"] / geometry["cell_volume_m3"]
    )
    positive_ion_density = low_energy_density.copy()
    negative_ion_density = np.zeros_like(low_energy_density)
    conductivity = QE * DEFAULT_MOBILITY_M2_PER_VS * low_energy_density
    ez = geometry["initial_ez_v_per_m"].astype(float).copy()
    decay = np.exp(-conductivity * float(GRID_DOMAIN["const_dt_s"]) / EPSILON0)
    ez[geometry["acceleration_mask"]] *= decay[geometry["acceleration_mask"]]
    fields_path = output_dir / "combined_particle_grid_binding_fields.npz"
    np.savez_compressed(
        fields_path,
        r_centers_m=geometry["r_centers_m"],
        z_centers_m=geometry["z_centers_m"],
        cell_volume_m3=geometry["cell_volume_m3"],
        source_mask=geometry["source_mask"],
        acceleration_mask=geometry["acceleration_mask"],
        zero_field_mask=geometry["zero_field_mask"],
        initial_ez_v_per_m=geometry["initial_ez_v_per_m"],
        ez_v_per_m=ez,
        low_energy_electron_density_m3=low_energy_density,
        positive_ion_density_m3=positive_ion_density,
        negative_ion_density_m3=negative_ion_density,
        conductivity_s_per_m=conductivity,
    )
    acceleration_fraction = (
        ez[geometry["acceleration_mask"]] / DEFAULT_EZ_V_PER_M
    )
    zero_abs = float(np.max(np.abs(ez[geometry["zero_field_mask"]])))
    grid_ready = (
        bool(np.all(np.isfinite(low_energy_density)))
        and bool(np.all(np.isfinite(conductivity)))
        and bool(np.all(np.isfinite(ez)))
        and float(np.max(low_energy_density)) > 0.0
        and float(np.min(acceleration_fraction)) <= 1.0
        and zero_abs == 0.0
    )
    return {
        "paper_grid_fields_npz_path": workspace_path(fields_path),
        "paper_grid_shape": [int(item) for item in ez.shape],
        "paper_grid_field_read_write_ready": grid_ready,
        "paper_grid_total_low_energy_weight_equivalent": float(
            np.sum(low_energy_density * geometry["cell_volume_m3"])
        ),
        "paper_grid_max_low_energy_density_m3": float(np.max(low_energy_density)),
        "paper_grid_max_conductivity_s_per_m": float(np.max(conductivity)),
        "paper_grid_mean_acceleration_field_fraction": float(
            np.mean(acceleration_fraction)
        ),
        "paper_grid_min_acceleration_field_fraction": float(
            np.min(acceleration_fraction)
        ),
        "paper_grid_zero_region_max_abs_field_v_per_m": zero_abs,
        "paper_geometry": PAPER_GEOMETRY,
        "paper_grid_domain": GRID_DOMAIN,
    }


def run_smoke(
    cases: list[dict[str, Any]], output_dir: Path, rows_per_case: int
) -> dict[str, Any]:
    import pywarpx
    import pywarpx.fields as fields
    from pywarpx.particle_containers import ParticleContainerWrapper

    clean_diagnostic_output(output_dir)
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
    energy_sum_after_step = math.nan
    readback_case_indices = np.array([], dtype=float)
    readback_macro_indices = np.array([], dtype=float)
    readback_weights = np.array([], dtype=float)
    rho_array = np.array([], dtype=float)
    current_arrays: dict[str, np.ndarray] = {}
    rho_allocation_method = "not_attempted"
    previous_cwd = Path.cwd()

    try:
        os.chdir(output_dir)
        configure_native_paper_rz_openpmd_domain()
        pywarpx.warpx.used_inputs_file = str(
            output_dir / "warpx_used_inputs_native_combined_particle_grid_binding"
        )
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
        energy_sum_after_step = float(container.sum_particle_energy(False))
        for name, factory in [
            ("Jx_fp", fields.JxFPWrapper),
            ("Jy_fp", fields.JyFPWrapper),
            ("Jz_fp", fields.JzFPWrapper),
        ]:
            current_arrays[name] = read_multifab_array(factory)

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            readback_case_indices = concatenate(
                wrapper.get_particle_real_arrays(
                    "gourbin_case_index", 0, copy_to_host=True
                )
            )
            readback_macro_indices = concatenate(
                wrapper.get_particle_real_arrays(
                    "gourbin_macro_index", 0, copy_to_host=True
                )
            )
            readback_weights = concatenate(
                wrapper.get_particle_weight(0, copy_to_host=True)
            )
    except Exception as exc:  # pragma: no cover - environment dependent
        validation_errors.append(
            f"native_combined_particle_grid_binding_smoke_failed:{type(exc).__name__}:{exc}"
        )
    finally:
        os.chdir(previous_cwd)
        if native_initialized:
            try:
                pywarpx.warpx.finalize()
                pywarpx.libwarpx.initialized = False
            except Exception as exc:  # pragma: no cover - environment dependent
                validation_errors.append(f"native_finalize_failed:{type(exc).__name__}:{exc}")

    openpmd_readback, openpmd_errors = read_openpmd_summary(
        output_dir / "diags" / OPENPMD_DIAG_NAME
    )
    validation_errors.extend(openpmd_errors)
    paper_grid = build_paper_grid_fields(expected_weight_sum, output_dir)

    readback_identity_pairs = particle_identity_pairs(
        readback_case_indices, readback_macro_indices
    )
    expected_identity_pairs = {
        (int(row["case_index"]), int(row["macro_index"])) for row in schedule_rows
    }
    metadata_case_macro_pair_readback_ok = expected_identity_pairs.issubset(
        readback_identity_pairs
    )
    weight_relative_error_after_step = (
        abs(weight_sum_after_step - expected_weight_sum) / expected_weight_sum
        if expected_weight_sum > 0.0 and math.isfinite(weight_sum_after_step)
        else math.inf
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
    )
    current_arrays_read_back = (
        len(current_summaries) == 3
        and all(summary.get("all_finite") is True for summary in current_summaries)
        and all(int(summary.get("size", 0)) > 0 for summary in current_summaries)
    )
    any_current_array_nonzero = any(
        int(summary.get("nonzero_count", 0)) > 0 for summary in current_summaries
    )
    diagnostic_weight_sum = float(
        openpmd_readback.get("electron_weight_sum", math.nan)
    )
    diagnostic_weight_relative_error = (
        abs(diagnostic_weight_sum - expected_weight_sum) / expected_weight_sum
        if expected_weight_sum > 0.0 and math.isfinite(diagnostic_weight_sum)
        else math.inf
    )

    ready_case_count = 0
    for case in case_payloads:
        case_index = int(case["case_index"])
        expected_case_pairs = {
            (case_index, int(row["macro_index"]))
            for row in schedule_rows
            if int(row["case_index"]) == case_index
        }
        metadata_case_ok = expected_case_pairs.issubset(readback_identity_pairs)
        case_ready = int(case["sampled_schedule_rows"]) == rows_per_case and metadata_case_ok
        case.update(
            {
                "status": (
                    "native_combined_particle_grid_binding_smoke_ready_not_final_run"
                    if case_ready
                    else "native_combined_particle_grid_binding_smoke_failed"
                ),
                "metadata_case_macro_pair_readback_ok": metadata_case_ok,
                "final_run_validated": False,
            }
        )
        ready_case_count += int(case_ready)

    if particle_count_after_injection != expected_particle_count:
        validation_errors.append("particle_count_after_injection_mismatch")
    if particle_count_after_step != expected_particle_count:
        validation_errors.append("particle_count_after_step_mismatch")
    if weight_relative_error_after_step > 1.0e-12:
        validation_errors.append("weight_sum_after_step_mismatch")
    if readback_weights.size != expected_particle_count:
        validation_errors.append("particle_weight_readback_count_mismatch")
    if not metadata_case_macro_pair_readback_ok:
        validation_errors.append("case_macro_pair_metadata_readback_mismatch")
    if not charge_density_array_read_back:
        validation_errors.append("charge_density_array_not_read_back")
    if not current_arrays_read_back:
        validation_errors.append("current_arrays_not_read_back")
    if not any_current_array_nonzero:
        validation_errors.append("current_arrays_all_zero")
    if not paper_grid["paper_grid_field_read_write_ready"]:
        validation_errors.append("paper_grid_field_read_write_not_ready")
    if openpmd_readback.get("electron_macro_particle_count") != expected_particle_count:
        validation_errors.append("openpmd_electron_count_mismatch")
    if diagnostic_weight_relative_error > 1.0e-12:
        validation_errors.append("openpmd_electron_weight_sum_mismatch")
    if openpmd_readback.get("electron_arrays_all_finite") is not True:
        validation_errors.append("openpmd_electron_arrays_not_finite")
    if ready_case_count != len(cases):
        validation_errors.append("case_readiness_count_mismatch")

    combined_surfaces_ready = (
        particle_count_after_injection == expected_particle_count
        and particle_count_after_step == expected_particle_count
        and metadata_case_macro_pair_readback_ok
        and weight_relative_error_after_step <= 1.0e-12
        and charge_density_array_read_back
        and current_arrays_read_back
        and any_current_array_nonzero
        and paper_grid["paper_grid_field_read_write_ready"]
        and openpmd_readback.get("openpmd_readable") is True
        and openpmd_readback.get("electron_macro_particle_count") == expected_particle_count
        and diagnostic_weight_relative_error <= 1.0e-12
    )
    base_ready = (
        not validation_errors
        and ready_case_count == len(cases)
        and expected_particle_count == rows_per_case * len(cases)
        and combined_surfaces_ready
    )
    if base_ready and len(cases) == 9:
        status = "native_combined_particle_grid_binding_smoke_ready_not_executable_final_runs"
    elif base_ready:
        status = "native_combined_particle_grid_binding_smoke_ready_single_case_not_final_run"
    else:
        status = "native_combined_particle_grid_binding_smoke_failed"
    return {
        "description": "Combined native PyWarpX/libwarpx particle-grid binding smoke for Gourbin weighted seeds.",
        "generated_by": "scripts/gourbin_pywarpx_native_combined_particle_grid_binding_smoke.py",
        "status": status,
        "scope": "native_combined_particle_grid_binding_smoke_only_not_executable_final_solver_not_paper_promotion",
        "contract_path": workspace_path(DEFAULT_CONTRACT),
        "case_count": len(cases),
        "ready_case_count": ready_case_count,
        "rows_per_case": rows_per_case,
        "total_sampled_schedule_rows": expected_particle_count,
        "native_domain": NATIVE_DOMAIN,
        "native_warpx_initialized": native_initialized,
        "combined_particle_grid_driver_exercised": combined_surfaces_ready,
        "actual_warpx_particle_container_used": True,
        "particle_array_injection_method": "WarpXParticleContainer.add_particles",
        "particle_push_steps": 1,
        "particle_count_after_injection": particle_count_after_injection,
        "particle_count_after_step": particle_count_after_step,
        "expected_particle_count": expected_particle_count,
        "weight_sum_after_injection": weight_sum_after_injection,
        "weight_sum_after_step": weight_sum_after_step,
        "expected_weight_sum": expected_weight_sum,
        "weight_relative_error_after_step": weight_relative_error_after_step,
        "energy_sum_after_step": energy_sum_after_step,
        "metadata_case_macro_pair_readback_ok": metadata_case_macro_pair_readback_ok,
        "charge_density_deposition_method": "ParticleContainerWrapper.deposit_charge_density",
        "charge_density_array_name": "rho_fp",
        "charge_density_array_allocation_method": rho_allocation_method,
        "charge_density_array_read_back": charge_density_array_read_back,
        "current_array_components": ["Jx_fp", "Jy_fp", "Jz_fp"],
        "current_arrays_read_back": current_arrays_read_back,
        "any_current_array_nonzero": any_current_array_nonzero,
        "field_array_summaries": field_array_summaries,
        "expected_total_charge_c": expected_total_charge_c,
        "openpmd_readback": openpmd_readback,
        "openpmd_electron_weight_relative_error": diagnostic_weight_relative_error,
        **paper_grid,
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


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Native Combined Particle/Grid Binding Smoke",
        "",
        "Generated by `scripts/gourbin_pywarpx_native_combined_particle_grid_binding_smoke.py`.",
        "",
        "This is not final-run evidence. It proves the tiny native driver can",
        "exercise weighted particle injection, one-step push/readback, native",
        "charge/current deposition readback, paper-grid field arrays, and openPMD",
        "electron diagnostic readback in one execution path.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Case count: `{payload['case_count']}`.",
        f"- Ready cases: `{payload['ready_case_count']}`.",
        f"- Sampled macro-particles: `{payload['macro_particle_records_injected']}`.",
        f"- Combined driver exercised: `{payload['combined_particle_grid_driver_exercised']}`.",
        f"- Final particle/grid bound: `{payload['final_particle_grid_bound']}`.",
        f"- Launch allowed: `{payload['launch_allowed']}`.",
        "",
        "## Surface Checks",
        "",
        f"- Particle count after step: `{payload['particle_count_after_step']}`.",
        f"- Metadata pair readback: `{payload['metadata_case_macro_pair_readback_ok']}`.",
        f"- Charge density array read back: `{payload['charge_density_array_read_back']}`.",
        f"- Current arrays read back: `{payload['current_arrays_read_back']}`.",
        f"- Paper grid ready: `{payload['paper_grid_field_read_write_ready']}`.",
        f"- openPMD readable: `{payload['openpmd_readback']['openpmd_readable']}`.",
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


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
    json_path = args.output_dir / "native_combined_particle_grid_binding_smoke_summary.json"
    csv_path = args.output_dir / "native_combined_particle_grid_binding_smoke_summary.csv"
    md_path = args.output_dir / "native_combined_particle_grid_binding_smoke_summary.md"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_case_csv(csv_path, payload["cases"])
    write_markdown(md_path, payload)
    print(
        "Wrote native combined particle/grid binding smoke; "
        f"status={payload['status']} cases={payload['case_count']} "
        f"ready={payload['ready_case_count']} "
        f"particles={payload['particle_count_after_step']}"
    )
    if payload["status"] != "native_combined_particle_grid_binding_smoke_ready_not_executable_final_runs":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
