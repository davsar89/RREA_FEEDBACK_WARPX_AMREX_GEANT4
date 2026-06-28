"""Exercise real WarpX particle-container injection/readback for Gourbin seeds.

This is a RAM-light binding smoke, not a final paper run. It initializes a
single coarse RZ WarpX domain on the Gourbin paper extents, declares a real
WarpX electron species, injects a small sample of weighted macro-particles from
each fixed seed schedule with ``WarpXParticleContainer.add_particles``, advances
one tiny step, and reads back container counts, weights, and schedule metadata.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import sys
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


DEFAULT_OUTPUT_DIR = (
    ROOT / "cases" / "gourbin_2024" / "final_solver_native_particle_container_smoke"
)
DEFAULT_ROWS_PER_CASE = 10
C_M_PER_S = 299792458.0
NATIVE_DOMAIN = {
    "geometry": "RZ",
    "n_cell": [4, 4],
    "prob_lo": [0.0, 0.0],
    "prob_hi": [1200.0, 3000.0],
    "max_grid_size": 4,
    "max_level": 0,
    "const_dt_s": 1.0e-12,
    "max_step": 1,
    "grid_scope": "coarse_particle_container_binding_grid_not_final_resolution",
}
REAL_METADATA_ATTRIBUTES = [
    "gourbin_case_index",
    "gourbin_macro_index",
    "gourbin_kinetic_energy_eV",
    "gourbin_schedule_time_s",
]


def read_schedule_rows(path: Path, case_id: str, limit: int) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    with path.open("r", newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            if len(rows) >= limit:
                break
            if row.get("case_id") != case_id:
                continue
            rows.append(
                {
                    "case_id": row["case_id"],
                    "macro_index": int(row["macro_index"]),
                    "time_s": float(row["time_s"]),
                    "x_m": float(row["r_m"]),
                    "y_m": 0.0,
                    "z_m": float(row["z_m"]),
                    "ux": float(row["ux"]),
                    "uy": float(row["uy"]),
                    "uz": float(row["uz"]),
                    "weight": float(row["weight_real_electrons"]),
                    "kinetic_energy_eV": float(row["kinetic_energy_eV"]),
                }
            )
    return rows


def configure_native_paper_rz_particle_domain(output_dir: Path) -> None:
    import pywarpx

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
    pywarpx.warpx.used_inputs_file = str(
        output_dir / "warpx_used_inputs_native_particle_container"
    )

    pywarpx.particles.species_names = ["electrons"]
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


def concatenate(arrays: list[Any]) -> np.ndarray:
    pieces = [np.asarray(item) for item in arrays if np.asarray(item).size]
    if not pieces:
        return np.array([], dtype=float)
    return np.concatenate(pieces)


def particle_identity_pairs(case_indices: np.ndarray, macro_indices: np.ndarray) -> set[tuple[int, int]]:
    """Return rounded ``(case_index, macro_index)`` pairs read back from WarpX.

    ``gourbin_macro_index`` is only unique within a case.  Checking a global set
    of macro indices can therefore pass even if metadata from one case is missing
    or duplicated by another case.  Pairing the case and macro indices keeps the
    smoke sensitive to per-case metadata corruption.
    """

    if case_indices.size != macro_indices.size:
        return set()
    return set(zip(np.rint(case_indices).astype(int), np.rint(macro_indices).astype(int)))


def count_by_case(values: np.ndarray, weights: np.ndarray, case_count: int) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    rounded = np.rint(values).astype(int) if values.size else np.array([], dtype=int)
    for case_index in range(case_count):
        mask = rounded == case_index
        rows.append(
            {
                "case_index": case_index,
                "readback_macro_particles": int(np.count_nonzero(mask)),
                "readback_weight_sum": float(np.sum(weights[mask])) if weights.size else 0.0,
            }
        )
    return rows


def write_case_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    fieldnames = [
        "case_id",
        "case_index",
        "status",
        "sampled_schedule_rows",
        "expected_weight_sum",
        "readback_macro_particles_after_step",
        "readback_weight_sum_after_step",
        "weight_relative_error_after_step",
        "metadata_case_index_readback_ok",
        "metadata_macro_index_readback_ok",
        "metadata_case_macro_pair_readback_ok",
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({name: row.get(name, "") for name in fieldnames})


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Native Particle-Container Smoke",
        "",
        "Generated by `scripts/gourbin_pywarpx_native_particle_container_smoke.py`.",
        "",
        "This is not final-run evidence. It proves a small sample of fixed",
        "weighted seed schedule rows can enter a real WarpX electron particle",
        "container, survive one native step, and be counted/read back with",
        "weights and schedule metadata intact.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Scope: `{payload['scope']}`.",
        f"- Case count: `{payload['case_count']}`.",
        f"- Ready case count: `{payload['ready_case_count']}`.",
        f"- Sampled schedule rows: `{payload['total_sampled_schedule_rows']}`.",
        f"- Particle count after step: `{payload['particle_count_after_step']}`.",
        f"- Weight relative error after step: `{payload['weight_relative_error_after_step']}`.",
        f"- Charge/current deposition exercised by one step: `{payload['charge_current_deposition_exercised_by_step']}`.",
        f"- Launch allowed: `{payload['launch_allowed']}`.",
        "",
        "## Cases",
        "",
        "| Case | Status | Sampled MPs | Readback MPs | Weight Error |",
        "| --- | --- | ---: | ---: | ---: |",
    ]
    for case in payload["cases"]:
        lines.append(
            f"| `{case['case_id']}` | `{case['status']}` | "
            f"`{case['sampled_schedule_rows']}` | "
            f"`{case['readback_macro_particles_after_step']}` | "
            f"`{case['weight_relative_error_after_step']}` |"
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def run_smoke(cases: list[dict[str, Any]], output_dir: Path, rows_per_case: int) -> dict[str, Any]:
    import pywarpx
    from pywarpx.particle_containers import ParticleContainerWrapper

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
            }
        )

    x = np.array([row["x_m"] for row in schedule_rows], dtype=float)
    y = np.array([row["y_m"] for row in schedule_rows], dtype=float)
    z = np.array([row["z_m"] for row in schedule_rows], dtype=float)
    # Schedules store dimensionless gamma*beta; WarpX expects gamma*v in m/s.
    ux = C_M_PER_S * np.array([row["ux"] for row in schedule_rows], dtype=float)
    uy = C_M_PER_S * np.array([row["uy"] for row in schedule_rows], dtype=float)
    uz = C_M_PER_S * np.array([row["uz"] for row in schedule_rows], dtype=float)
    weights = np.array([row["weight"] for row in schedule_rows], dtype=float)
    case_indices = np.array([row["case_index"] for row in schedule_rows], dtype=float)
    macro_indices = np.array([row["macro_index"] for row in schedule_rows], dtype=float)
    kinetic_energy = np.array(
        [row["kinetic_energy_eV"] for row in schedule_rows], dtype=float
    )
    schedule_time = np.array([row["time_s"] for row in schedule_rows], dtype=float)

    native_initialized = False
    errors: list[str] = []
    particle_count_before_step = -1
    particle_count_after_step = -1
    weight_sum_before_step = math.nan
    weight_sum_after_step = math.nan
    energy_sum_after_step = math.nan
    readback_case_indices = np.array([], dtype=float)
    readback_macro_indices = np.array([], dtype=float)
    readback_weights = np.array([], dtype=float)
    try:
        configure_native_paper_rz_particle_domain(output_dir)
        pywarpx.warpx.init(max_step=NATIVE_DOMAIN["max_step"])
        native_initialized = True
        container = pywarpx.libwarpx.warpx.multi_particle_container().get("electrons")
        container.add_particles(
            x=x,
            y=y,
            z=z,
            ux=ux,
            uy=uy,
            uz=uz,
            w=weights,
            unique_particles=False,
            gourbin_case_index=case_indices,
            gourbin_macro_index=macro_indices,
            gourbin_kinetic_energy_eV=kinetic_energy,
            gourbin_schedule_time_s=schedule_time,
        )
        particle_count_before_step = int(container.total_number_of_particles(True, False))
        weight_sum_before_step = float(container.sum_particle_weight(False))
        pywarpx.warpx.step(1)
        particle_count_after_step = int(container.total_number_of_particles(True, False))
        weight_sum_after_step = float(container.sum_particle_weight(False))
        energy_sum_after_step = float(container.sum_particle_energy(False))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            wrapper = ParticleContainerWrapper("electrons")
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
        errors.append(f"native_particle_container_smoke_failed:{type(exc).__name__}:{exc}")
    finally:
        if native_initialized:
            try:
                pywarpx.warpx.finalize()
                pywarpx.libwarpx.initialized = False
            except Exception as exc:  # pragma: no cover - environment dependent
                errors.append(f"native_finalize_failed:{type(exc).__name__}:{exc}")

    expected_total_count = len(schedule_rows)
    expected_total_weight = float(np.sum(weights))
    weight_error_after = weight_sum_after_step - expected_total_weight
    weight_relative_error_after = (
        abs(weight_error_after) / expected_total_weight
        if expected_total_weight > 0.0 and math.isfinite(weight_sum_after_step)
        else math.inf
    )
    by_case = count_by_case(readback_case_indices, readback_weights, len(cases))
    by_case_by_index = {row["case_index"]: row for row in by_case}
    readback_identity_pairs = particle_identity_pairs(
        readback_case_indices, readback_macro_indices
    )
    expected_identity_pairs = {
        (int(row["case_index"]), int(row["macro_index"])) for row in schedule_rows
    }
    metadata_case_macro_pair_readback_ok = expected_identity_pairs.issubset(readback_identity_pairs)

    ready_case_count = 0
    for case in case_payloads:
        case_index = int(case["case_index"])
        observed = by_case_by_index.get(case_index, {})
        count_after = int(observed.get("readback_macro_particles", 0) or 0)
        weight_after = float(observed.get("readback_weight_sum", 0.0) or 0.0)
        expected_weight = float(case["expected_weight_sum"])
        case_weight_error = weight_after - expected_weight
        case_relative_error = (
            abs(case_weight_error) / expected_weight if expected_weight > 0.0 else math.inf
        )
        metadata_case_ok = count_after == int(case["sampled_schedule_rows"])
        expected_case_pairs = {
            (case_index, int(row["macro_index"]))
            for row in schedule_rows
            if int(row["case_index"]) == case_index
        }
        metadata_case_macro_pair_ok = expected_case_pairs.issubset(readback_identity_pairs)
        case_ready = (
            int(case["sampled_schedule_rows"]) == rows_per_case
            and metadata_case_ok
            and metadata_case_macro_pair_ok
            and case_relative_error <= 1.0e-12
        )
        case.update(
            {
                "status": (
                    "native_particle_container_smoke_ready_not_final_run"
                    if case_ready
                    else "native_particle_container_smoke_failed"
                ),
                "scope": "native_particle_container_smoke_only_not_paper_promotion",
                "readback_macro_particles_after_step": count_after,
                "readback_weight_sum_after_step": weight_after,
                "weight_error_after_step": case_weight_error,
                "weight_relative_error_after_step": case_relative_error,
                "metadata_case_index_readback_ok": metadata_case_ok,
                "metadata_macro_index_readback_ok": metadata_case_macro_pair_ok,
                "metadata_case_macro_pair_readback_ok": metadata_case_macro_pair_ok,
                "final_run_validated": False,
            }
        )
        ready_case_count += int(case_ready)

    validation_errors = errors[:]
    if particle_count_before_step != expected_total_count:
        validation_errors.append("particle_count_before_step_mismatch")
    if particle_count_after_step != expected_total_count:
        validation_errors.append("particle_count_after_step_mismatch")
    if weight_relative_error_after > 1.0e-12:
        validation_errors.append("particle_weight_sum_after_step_mismatch")
    if readback_case_indices.size != expected_total_count:
        validation_errors.append("case_metadata_readback_count_mismatch")
    if readback_weights.size != expected_total_count:
        validation_errors.append("weight_array_readback_count_mismatch")
    if not metadata_case_macro_pair_readback_ok:
        validation_errors.append("case_macro_pair_metadata_readback_mismatch")
    if ready_case_count != len(cases):
        validation_errors.append("case_readiness_count_mismatch")

    status = (
        "native_particle_container_smoke_ready_not_executable_final_runs"
        if not validation_errors
        and len(cases) == 9
        and ready_case_count == 9
        and expected_total_count == rows_per_case * 9
        else "native_particle_container_smoke_failed"
    )
    return {
        "description": "Native PyWarpX/libwarpx real particle-container binding smoke for Gourbin weighted seeds.",
        "generated_by": "scripts/gourbin_pywarpx_native_particle_container_smoke.py",
        "status": status,
        "scope": "native_particle_container_smoke_only_not_executable_final_solver_not_paper_promotion",
        "contract_path": workspace_path(DEFAULT_CONTRACT),
        "case_count": len(cases),
        "ready_case_count": ready_case_count,
        "rows_per_case": rows_per_case,
        "total_sampled_schedule_rows": expected_total_count,
        "native_domain": NATIVE_DOMAIN,
        "native_warpx_initialized": native_initialized,
        "actual_warpx_particle_container_used": True,
        "species_name": "electrons",
        "electron_species_deposits_current": True,
        "electron_species_push_enabled": True,
        "particle_array_injection_method": "WarpXParticleContainer.add_particles",
        "particle_push_steps": 1,
        "particle_count_before_step": particle_count_before_step,
        "particle_count_after_step": particle_count_after_step,
        "expected_particle_count": expected_total_count,
        "weight_sum_before_step": weight_sum_before_step,
        "weight_sum_after_step": weight_sum_after_step,
        "expected_weight_sum": expected_total_weight,
        "weight_error_after_step": weight_error_after,
        "weight_relative_error_after_step": weight_relative_error_after,
        "energy_sum_after_step": energy_sum_after_step,
        "metadata_attributes": REAL_METADATA_ATTRIBUTES,
        "metadata_arrays_read_back": readback_case_indices.size == expected_total_count,
        "metadata_case_macro_pair_readback_ok": metadata_case_macro_pair_readback_ok,
        "single_real_electron_records_used": False,
        "macro_particle_records_injected": expected_total_count,
        "max_macro_particles_in_smoke": expected_total_count,
        "charge_current_deposition_exercised_by_step": True,
        "charge_current_deposition_arrays_read_back": False,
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
    json_path = args.output_dir / "native_particle_container_smoke_summary.json"
    csv_path = args.output_dir / "native_particle_container_smoke_summary.csv"
    md_path = args.output_dir / "native_particle_container_smoke_summary.md"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_case_csv(csv_path, payload["cases"])
    write_markdown(md_path, payload)
    print(
        "Wrote native particle-container smoke; "
        f"status={payload['status']} cases={payload['case_count']} "
        f"ready={payload['ready_case_count']} particles={payload['particle_count_after_step']}"
    )
    if payload["status"] != "native_particle_container_smoke_ready_not_executable_final_runs":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
