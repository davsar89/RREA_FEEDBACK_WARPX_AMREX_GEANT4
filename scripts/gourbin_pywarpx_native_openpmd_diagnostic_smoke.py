"""Exercise native WarpX openPMD diagnostic write/readback.

This is a RAM-light binding smoke, not a final paper run. It initializes a
tiny paper-extent RZ WarpX domain, injects a small weighted macro-particle
sample from every fixed Gourbin seed schedule, writes an openPMD full
diagnostic, and reopens the diagnostic to verify the electron records and
weights are readable.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import shutil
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
    build_schedule_rows,
    particle_arrays,
)
from gourbin_pywarpx_native_particle_container_smoke import (  # noqa: E402
    NATIVE_DOMAIN,
    REAL_METADATA_ATTRIBUTES,
)


DEFAULT_OUTPUT_DIR = (
    ROOT / "cases" / "gourbin_2024" / "final_solver_native_openpmd_diagnostic_smoke"
)
DEFAULT_ROWS_PER_CASE = 10
OPENPMD_DIAG_NAME = "diag1"


def configure_native_paper_rz_openpmd_domain() -> None:
    import pywarpx
    from pywarpx.Diagnostics import new_diagnostic

    pywarpx.geometry.dims = "RZ"
    pywarpx.amr.n_cell = NATIVE_DOMAIN["n_cell"]
    pywarpx.amr.max_grid_size = NATIVE_DOMAIN["max_grid_size"]
    pywarpx.amr.max_level = NATIVE_DOMAIN["max_level"]
    pywarpx.geometry.prob_lo = NATIVE_DOMAIN["prob_lo"]
    pywarpx.geometry.prob_hi = NATIVE_DOMAIN["prob_hi"]
    pywarpx.boundary.field_lo = ["none", "none"]
    pywarpx.boundary.field_hi = ["none", "none"]
    pywarpx.boundary.particle_lo = ["none", "absorbing"]
    pywarpx.boundary.particle_hi = ["absorbing", "absorbing"]
    pywarpx.algo.maxwell_solver = "Yee"
    pywarpx.algo.particle_shape = 1
    pywarpx.warpx.verbose = 0
    pywarpx.warpx.const_dt = NATIVE_DOMAIN["const_dt_s"]
    pywarpx.warpx.used_inputs_file = "warpx_used_inputs_native_openpmd_diagnostic"

    pywarpx.particles.species_names = ["electrons", "air_ions"]
    electrons = pywarpx.new_species("electrons")
    electrons.species_type = "electron"
    electrons.injection_style = "none"
    electrons.initialize_self_fields = 0
    electrons.do_not_deposit = 0
    electrons.do_not_push = 0
    electrons.do_not_gather = 0
    electrons.addRealAttributes = REAL_METADATA_ATTRIBUTES
    for attr in REAL_METADATA_ATTRIBUTES:
        electrons.add_new_attr(f"attribute.{attr}(x,y,z,ux,uy,uz,t)", "0.0")

    air_ions = pywarpx.new_species("air_ions")
    air_ions.charge = 1.602176634e-19
    air_ions.mass = 4.81e-26
    air_ions.injection_style = "none"
    air_ions.initialize_self_fields = 0
    air_ions.do_not_deposit = 0
    air_ions.do_not_push = 1

    diag1 = new_diagnostic(OPENPMD_DIAG_NAME)
    diag1.diag_type = "Full"
    diag1.format = "openpmd"
    diag1.fields_to_plot = "none"
    diag1.intervals = "1"
    diag1.dump_last_timestep = 1
    diag1.write_species = 1
    diag1.file_prefix = f"diags/{OPENPMD_DIAG_NAME}"
    diag1.electrons.variables = ["x", "y", "z", "ux", "uy", "uz", "w"]
    diag1.air_ions.variables = ["x", "y", "z", "ux", "uy", "uz", "w"]


def clean_diagnostic_output(output_dir: Path) -> None:
    diags = output_dir / "diags"
    if diags.exists():
        shutil.rmtree(diags)


def read_openpmd_summary(diag_path: Path) -> tuple[dict[str, Any], list[str]]:
    errors: list[str] = []
    summary: dict[str, Any] = {
        "diag_path": workspace_path(diag_path),
        "openpmd_files": sorted(
            workspace_path(path) for path in diag_path.glob("openpmd_*.bp5")
        ),
        "openpmd_readable": False,
        "available_iterations": [],
        "available_species": [],
        "selected_iteration": None,
        "electron_record_components": [],
        "electron_macro_particle_count": 0,
        "electron_weight_sum": math.nan,
        "electron_arrays_all_finite": False,
        "air_ions_available": False,
        "n2_ions_available": False,
        "o2_ions_available": False,
        "species_summaries": {},
    }
    if not diag_path.exists():
        return summary, ["openpmd_diag_path_missing"]
    if not summary["openpmd_files"]:
        return summary, ["openpmd_bp5_files_missing"]

    try:
        from openpmd_viewer import OpenPMDTimeSeries

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            ts = OpenPMDTimeSeries(str(diag_path))
        iterations = [int(item) for item in ts.iterations]
        species = list(getattr(ts, "avail_species", []))
        summary["available_iterations"] = iterations
        summary["available_species"] = species
        summary["air_ions_available"] = "air_ions" in species
        summary["n2_ions_available"] = "n2_ions" in species
        summary["o2_ions_available"] = "o2_ions" in species
        if "electrons" not in species:
            return summary, ["openpmd_electrons_species_missing"]
        if not iterations:
            return summary, ["openpmd_iterations_missing"]

        iteration = iterations[-1]
        summary["selected_iteration"] = int(iteration)
        for species_name in species:
            try:
                arrays_for_species = ts.get_particle(
                    ["x", "y", "z", "ux", "uy", "uz", "w"],
                    species=species_name,
                    iteration=iteration,
                    plot=False,
                )
                arrays_for_species = [np.asarray(item) for item in arrays_for_species]
                weights = arrays_for_species[-1]
                summary["species_summaries"][species_name] = {
                    "macro_particle_count": int(weights.size),
                    "weight_sum": float(np.sum(weights)) if weights.size else 0.0,
                    "arrays_all_finite": bool(
                        all(np.all(np.isfinite(item)) for item in arrays_for_species)
                    ),
                }
            except Exception as exc:
                summary["species_summaries"][species_name] = {
                    "read_error": f"{type(exc).__name__}:{exc}",
                }
        x, y, z, ux, uy, uz, w = ts.get_particle(
            ["x", "y", "z", "ux", "uy", "uz", "w"],
            species="electrons",
            iteration=iteration,
            plot=False,
        )
        arrays = [np.asarray(item) for item in [x, y, z, ux, uy, uz, w]]
        finite = all(np.all(np.isfinite(item)) for item in arrays)
        summary.update(
            {
                "openpmd_readable": True,
                "readback_backend": "openpmd_viewer",
                "electron_record_components": ["x", "y", "z", "ux", "uy", "uz", "w"],
                "electron_macro_particle_count": int(np.asarray(w).size),
                "electron_weight_sum": float(np.sum(w)),
                "electron_arrays_all_finite": bool(finite),
                "electron_z_min_m": float(np.min(z)) if np.asarray(z).size else "",
                "electron_z_max_m": float(np.max(z)) if np.asarray(z).size else "",
            }
        )
    except Exception as exc:  # pragma: no cover - environment dependent
        api_summary, api_errors = read_openpmd_summary_with_api(diag_path, summary)
        if api_errors:
            summary.update(api_summary)
            errors.append(f"openpmd_viewer_readback_failed:{type(exc).__name__}:{exc}")
            errors.extend(api_errors)
        else:
            summary.update(api_summary)
    return summary, errors


def read_openpmd_summary_with_api(
    diag_path: Path,
    base_summary: dict[str, Any],
) -> tuple[dict[str, Any], list[str]]:
    summary = dict(base_summary)
    errors: list[str] = []
    try:
        import openpmd_api as io

        series = io.Series(str(diag_path / "openpmd_%T.bp5"), io.Access.read_only)
        iterations = [int(item) for item in series.iterations]
        summary["available_iterations"] = iterations
        if not iterations:
            series.close()
            return summary, ["openpmd_api_iterations_missing"]
        iteration = iterations[-1]
        summary["selected_iteration"] = int(iteration)
        openpmd_iteration = series.iterations[iteration]
        species = [str(item) for item in openpmd_iteration.particles]
        summary["available_species"] = species
        summary["air_ions_available"] = "air_ions" in species
        summary["n2_ions_available"] = "n2_ions" in species
        summary["o2_ions_available"] = "o2_ions" in species
        if "electrons" not in species:
            series.close()
            return summary, ["openpmd_api_electrons_species_missing"]

        def load_component(species_name: str, record_name: str, component_name: str | None) -> np.ndarray:
            record = openpmd_iteration.particles[species_name][record_name]
            components = list(record)
            if component_name is None:
                selected = components[0]
            elif component_name in components:
                selected = component_name
            else:
                raise KeyError(f"{species_name}.{record_name}.{component_name} missing")
            array = record[selected].load_chunk()
            series.flush()
            return np.asarray(array)

        summary["species_summaries"] = {}
        for species_name in species:
            try:
                arrays_for_species = [
                    load_component(species_name, "position", "x"),
                    load_component(species_name, "position", "y"),
                    load_component(species_name, "position", "z"),
                    load_component(species_name, "momentum", "x"),
                    load_component(species_name, "momentum", "y"),
                    load_component(species_name, "momentum", "z"),
                    load_component(species_name, "weighting", None),
                ]
                weights = arrays_for_species[-1]
                summary["species_summaries"][species_name] = {
                    "macro_particle_count": int(weights.size),
                    "weight_sum": float(np.sum(weights)) if weights.size else 0.0,
                    "arrays_all_finite": bool(
                        all(np.all(np.isfinite(item)) for item in arrays_for_species)
                    ),
                }
            except Exception as exc:
                summary["species_summaries"][species_name] = {
                    "read_error": f"{type(exc).__name__}:{exc}",
                }

        electron_arrays = [
            load_component("electrons", "position", "x"),
            load_component("electrons", "position", "y"),
            load_component("electrons", "position", "z"),
            load_component("electrons", "momentum", "x"),
            load_component("electrons", "momentum", "y"),
            load_component("electrons", "momentum", "z"),
            load_component("electrons", "weighting", None),
        ]
        x, _y, z, _ux, _uy, _uz, w = electron_arrays
        finite = all(np.all(np.isfinite(item)) for item in electron_arrays)
        summary.update(
            {
                "openpmd_readable": True,
                "readback_backend": "openpmd_api",
                "electron_record_components": ["x", "y", "z", "ux", "uy", "uz", "w"],
                "electron_macro_particle_count": int(w.size),
                "electron_weight_sum": float(np.sum(w)) if w.size else 0.0,
                "electron_arrays_all_finite": bool(finite),
                "electron_z_min_m": float(np.min(z)) if z.size else "",
                "electron_z_max_m": float(np.max(z)) if z.size else "",
            }
        )
        series.close()
    except Exception as exc:  # pragma: no cover - environment dependent
        errors.append(f"openpmd_api_readback_failed:{type(exc).__name__}:{exc}")
    return summary, errors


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
        "# Gourbin Native openPMD Diagnostic Smoke",
        "",
        "Generated by `scripts/gourbin_pywarpx_native_openpmd_diagnostic_smoke.py`.",
        "",
        "This is not final-run evidence. It proves a small sample of fixed",
        "weighted seed schedule rows can be written by the native WarpX openPMD",
        "diagnostic path and read back as weighted macro-particle electron",
        "records.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Scope: `{payload['scope']}`.",
        f"- Sampled macro-particles: `{payload['macro_particle_records_injected']}`.",
        f"- openPMD readable: `{payload['openpmd_readback']['openpmd_readable']}`.",
        f"- Diagnostic electron macro-particles: `{payload['openpmd_readback']['electron_macro_particle_count']}`.",
        f"- Diagnostic electron weight sum: `{payload['openpmd_readback']['electron_weight_sum']}`.",
        f"- Launch allowed: `{payload['launch_allowed']}`.",
        "",
        "## Diagnostic Files",
        "",
    ]
    lines.extend(f"- `{item}`" for item in payload["openpmd_readback"]["openpmd_files"])
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def run_smoke(
    cases: list[dict[str, Any]], output_dir: Path, rows_per_case: int
) -> dict[str, Any]:
    import pywarpx

    clean_diagnostic_output(output_dir)
    schedule_rows, case_payloads = build_schedule_rows(cases, rows_per_case)
    arrays = particle_arrays(schedule_rows)
    expected_particle_count = len(schedule_rows)
    expected_weight_sum = float(np.sum(arrays["w"]))

    native_initialized = False
    validation_errors: list[str] = []
    particle_count_after_injection = -1
    particle_count_after_step = -1
    weight_sum_after_injection = math.nan
    weight_sum_after_step = math.nan

    previous_cwd = Path.cwd()
    try:
        os.chdir(output_dir)
        configure_native_paper_rz_openpmd_domain()
        pywarpx.warpx.init(max_step=NATIVE_DOMAIN["max_step"])
        native_initialized = True
        container = pywarpx.libwarpx.warpx.multi_particle_container().get("electrons")
        container.add_particles(unique_particles=False, **arrays)
        particle_count_after_injection = int(
            container.total_number_of_particles(True, False)
        )
        weight_sum_after_injection = float(container.sum_particle_weight(False))
        pywarpx.warpx.step(1)
        particle_count_after_step = int(container.total_number_of_particles(True, False))
        weight_sum_after_step = float(container.sum_particle_weight(False))
    except Exception as exc:  # pragma: no cover - environment dependent
        validation_errors.append(
            f"native_openpmd_diagnostic_smoke_failed:{type(exc).__name__}:{exc}"
        )
    finally:
        os.chdir(previous_cwd)
        if native_initialized:
            try:
                pywarpx.warpx.finalize()
                pywarpx.libwarpx.initialized = False
            except Exception as exc:  # pragma: no cover - environment dependent
                validation_errors.append(
                    f"native_finalize_failed:{type(exc).__name__}:{exc}"
                )

    openpmd_readback, openpmd_errors = read_openpmd_summary(
        output_dir / "diags" / OPENPMD_DIAG_NAME
    )
    validation_errors.extend(openpmd_errors)

    for case in case_payloads:
        case["status"] = (
            "native_openpmd_diagnostic_smoke_ready_not_final_run"
            if int(case["sampled_schedule_rows"]) == rows_per_case
            else "native_openpmd_diagnostic_smoke_failed"
        )
        case["final_run_validated"] = False

    diagnostic_count = int(openpmd_readback.get("electron_macro_particle_count") or 0)
    diagnostic_weight_sum = float(
        openpmd_readback.get("electron_weight_sum")
        if math.isfinite(float(openpmd_readback.get("electron_weight_sum", math.nan)))
        else math.nan
    )
    diagnostic_weight_relative_error = (
        abs(diagnostic_weight_sum - expected_weight_sum) / expected_weight_sum
        if expected_weight_sum > 0.0 and math.isfinite(diagnostic_weight_sum)
        else math.inf
    )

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
    if diagnostic_count != expected_particle_count:
        validation_errors.append("openpmd_electron_count_mismatch")
    if diagnostic_weight_relative_error > 1.0e-12:
        validation_errors.append("openpmd_electron_weight_sum_mismatch")
    if openpmd_readback.get("electron_arrays_all_finite") is not True:
        validation_errors.append("openpmd_electron_arrays_not_finite")
    if any(case["status"].endswith("failed") for case in case_payloads):
        validation_errors.append("case_sampling_failed")

    ready_case_count = sum(
        1
        for case in case_payloads
        if case["status"] == "native_openpmd_diagnostic_smoke_ready_not_final_run"
    )
    status = (
        "native_openpmd_diagnostic_smoke_ready_not_executable_final_runs"
        if not validation_errors
        and len(cases) == 9
        and ready_case_count == 9
        and expected_particle_count == rows_per_case * 9
        else "native_openpmd_diagnostic_smoke_failed"
    )
    return {
        "description": "Native PyWarpX/libwarpx openPMD diagnostic writer/readback smoke for Gourbin weighted seeds.",
        "generated_by": "scripts/gourbin_pywarpx_native_openpmd_diagnostic_smoke.py",
        "status": status,
        "scope": "native_openpmd_diagnostic_smoke_only_not_executable_final_solver_not_paper_promotion",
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
        "diagnostic_name": OPENPMD_DIAG_NAME,
        "diagnostic_type": "Full",
        "diagnostic_format": "openpmd",
        "diagnostic_fields_to_plot": "none",
        "diagnostic_write_species": True,
        "diagnostic_species": ["electrons", "air_ions"],
        "diagnostic_electron_variables": ["x", "y", "z", "ux", "uy", "uz", "w"],
        "particle_count_after_injection": particle_count_after_injection,
        "particle_count_after_step": particle_count_after_step,
        "expected_particle_count": expected_particle_count,
        "weight_sum_after_injection": weight_sum_after_injection,
        "weight_sum_after_step": weight_sum_after_step,
        "expected_weight_sum": expected_weight_sum,
        "openpmd_readback": openpmd_readback,
        "openpmd_electron_weight_relative_error": diagnostic_weight_relative_error,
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
    json_path = args.output_dir / "native_openpmd_diagnostic_smoke_summary.json"
    csv_path = args.output_dir / "native_openpmd_diagnostic_smoke_summary.csv"
    md_path = args.output_dir / "native_openpmd_diagnostic_smoke_summary.md"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_case_csv(csv_path, payload["cases"])
    write_markdown(md_path, payload)
    print(
        "Wrote native openPMD diagnostic smoke; "
        f"status={payload['status']} cases={payload['case_count']} "
        f"ready={payload['ready_case_count']} "
        f"diagnostic_particles={payload['openpmd_readback']['electron_macro_particle_count']}"
    )
    if payload["status"] != "native_openpmd_diagnostic_smoke_ready_not_executable_final_runs":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
