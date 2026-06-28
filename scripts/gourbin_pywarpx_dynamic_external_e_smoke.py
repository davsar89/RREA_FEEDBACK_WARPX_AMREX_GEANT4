"""Check whether native WarpX sees per-step Python-updated Ez.

This is a focused executable smoke for the final Gourbin external-E plan. It
does not use Gourbin outputs and does not promote any final evidence. It
initializes a tiny RZ WarpX run, writes one selected electric-field target from
Python, advances one electron for two one-step pushes, changes the field
between those pushes, and checks that the native particle momentum response
changes consistently.  The targets are intentionally tested one process at a
time because PyWarpX global state is not safely reusable for multiple
independent RZ initializations in a single Python process.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import shutil
import warnings
from pathlib import Path
from typing import Any

import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "1")

from gourbin_pywarpx_final_driver import ROOT, probe_pywarpx_environment, workspace_path
from gourbin_pywarpx_native_particle_container_smoke import concatenate


DEFAULT_OUTPUT_DIR = (
    ROOT / "cases" / "gourbin_2024" / "final_solver_dynamic_external_e_smoke"
)
READY_STATUS = "dynamic_external_e_smoke_ready"
FAILED_STATUS = "dynamic_external_e_smoke_failed"
E_CHARGE_C = 1.602176634e-19
ELECTRON_MASS_KG = 9.1093837139e-31
C_M_PER_S = 299792458.0
FIELD_TARGETS = ("external", "fp", "aux", "fp_and_aux")


def _write_wrapper_triplet(
    ex_wrapper: Any,
    ey_wrapper: Any,
    ez_wrapper: Any,
    ez_v_per_m: float,
) -> dict[str, Any]:
    ex_wrapper[()] = 0.0
    ey_wrapper[()] = 0.0
    ez_wrapper[()] = ez_v_per_m
    ez_array = np.asarray(ez_wrapper[()], dtype=float)
    return {
        "ez_shape": [int(item) for item in ez_array.shape],
        "ez_min_v_per_m": float(np.min(ez_array)),
        "ez_max_v_per_m": float(np.max(ez_array)),
        "ez_mean_v_per_m": float(np.mean(ez_array)),
    }


def write_ez(target: str, ez_v_per_m: float) -> dict[str, Any]:
    import pywarpx.fields as fields

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if target == "external":
            summaries = [
                _write_wrapper_triplet(
                    fields.ExFPExternalWrapper(0),
                    fields.EyFPExternalWrapper(0),
                    fields.EzFPExternalWrapper(0),
                    ez_v_per_m,
                )
            ]
        elif target == "fp":
            summaries = [
                _write_wrapper_triplet(
                    fields.ExFPWrapper(0),
                    fields.EyFPWrapper(0),
                    fields.EzFPWrapper(0),
                    ez_v_per_m,
                )
            ]
        elif target == "aux":
            summaries = [
                _write_wrapper_triplet(
                    fields.ExWrapper(0),
                    fields.EyWrapper(0),
                    fields.EzWrapper(0),
                    ez_v_per_m,
                )
            ]
        elif target == "fp_and_aux":
            summaries = [
                _write_wrapper_triplet(
                    fields.ExFPWrapper(0),
                    fields.EyFPWrapper(0),
                    fields.EzFPWrapper(0),
                    ez_v_per_m,
                ),
                _write_wrapper_triplet(
                    fields.ExWrapper(0),
                    fields.EyWrapper(0),
                    fields.EzWrapper(0),
                    ez_v_per_m,
                ),
            ]
        else:
            raise ValueError(f"unknown field target: {target}")
    ez_shape = summaries[0]["ez_shape"]
    if len(summaries) > 1 and summaries[1]["ez_shape"] != ez_shape:
        ez_shape = ["mixed"]
    return {
        "target": target,
        "wrapper_count": len(summaries),
        "ez_shape": ez_shape,
        "ez_min_v_per_m": float(min(item["ez_min_v_per_m"] for item in summaries)),
        "ez_max_v_per_m": float(max(item["ez_max_v_per_m"] for item in summaries)),
        "ez_mean_v_per_m": float(
            sum(item["ez_mean_v_per_m"] for item in summaries) / len(summaries)
        ),
        "wrapper_summaries": summaries,
    }


def configure(output_dir: Path, dt_s: float, target: str) -> None:
    import pywarpx
    from pywarpx.Diagnostics import new_diagnostic

    pywarpx.geometry.dims = "RZ"
    pywarpx.amr.n_cell = [8, 16]
    pywarpx.amr.max_grid_size = 8
    pywarpx.amr.max_level = 0
    pywarpx.geometry.prob_lo = [0.0, 0.0]
    pywarpx.geometry.prob_hi = [40.0, 80.0]
    pywarpx.boundary.field_lo = ["none", "none"]
    pywarpx.boundary.field_hi = ["none", "none"]
    pywarpx.boundary.particle_lo = ["none", "absorbing"]
    pywarpx.boundary.particle_hi = ["absorbing", "absorbing"]
    pywarpx.algo.maxwell_solver = "Yee"
    pywarpx.algo.particle_shape = 1
    pywarpx.warpx.verbose = 0
    pywarpx.warpx.const_dt = dt_s
    if target == "external":
        pywarpx.warpx.E_ext_grid_init_style = "load_from_python"
    pywarpx.warpx.used_inputs_file = str(output_dir / "warpx_used_inputs_dynamic_external_e_smoke")

    pywarpx.particles.species_names = ["electrons"]
    electrons = pywarpx.new_species("electrons")
    electrons.species_type = "electron"
    electrons.injection_style = "none"
    electrons.initialize_self_fields = 0
    electrons.do_not_deposit = 1
    electrons.do_not_push = 0
    electrons.do_not_gather = 0

    diag = new_diagnostic("diag1")
    diag.diag_type = "Full"
    diag.format = "openpmd"
    diag.fields_to_plot = "none"
    diag.intervals = "1"
    diag.dump_last_timestep = 1
    diag.write_species = 1
    diag.file_prefix = "diags/diag1"
    diag.electrons.variables = ["x", "y", "z", "ux", "uy", "uz", "w"]


def electron_uz() -> float:
    from pywarpx.particle_containers import ParticleContainerWrapper

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        wrapper = ParticleContainerWrapper("electrons")
        uz = concatenate(wrapper.get_particle_uz(0, copy_to_host=True))
    return float(uz[0]) if uz.size else math.nan


def run_smoke(
    output_dir: Path,
    first_ez: float,
    second_ez: float,
    dt_s: float,
    target: str,
) -> dict[str, Any]:
    import pywarpx

    if target not in FIELD_TARGETS:
        raise ValueError(f"target must be one of {FIELD_TARGETS}, got {target!r}")
    if output_dir.exists():
        shutil.rmtree(output_dir)
    output_dir.mkdir(parents=True)
    validation_errors: list[str] = []
    native_initialized = False
    summaries: list[dict[str, Any]] = []
    uz_values: list[float] = []
    previous_cwd = Path.cwd()
    callbacks = None
    try:
        os.chdir(output_dir)
        current_ez = {"value": first_ez}

        def apply_current_field() -> None:
            summaries.append(write_ez(target, float(current_ez["value"])))

        configure(output_dir, dt_s, target)
        import pywarpx.callbacks as callbacks_module

        callbacks = callbacks_module
        if target == "external":
            callbacks.installloadExternalFields(apply_current_field)
        else:
            callbacks.installbeforestep(apply_current_field)
            callbacks.installafterEsolve(apply_current_field)
        pywarpx.warpx.init(max_step=2)
        native_initialized = True
        apply_current_field()
        container = pywarpx.libwarpx.warpx.multi_particle_container().get("electrons")
        container.add_particles(
            x=np.array([2.0]),
            y=np.array([0.0]),
            z=np.array([5.0]),
            ux=np.array([0.0]),
            uy=np.array([0.0]),
            uz=np.array([0.0]),
            w=np.array([1.0]),
            unique_particles=False,
        )
        uz_values.append(electron_uz())
        pywarpx.warpx.step(1)
        uz_values.append(electron_uz())
        current_ez["value"] = second_ez
        apply_current_field()
        pywarpx.warpx.step(1)
        uz_values.append(electron_uz())
    except Exception as exc:  # pragma: no cover - depends on local WarpX build
        validation_errors.append(f"dynamic_external_e_smoke_failed:{type(exc).__name__}:{exc}")
    finally:
        os.chdir(previous_cwd)
        if callbacks is not None:
            try:
                callbacks.clear_all()
            except Exception as exc:
                validation_errors.append(f"callback_clear_failed:{type(exc).__name__}:{exc}")
        if native_initialized:
            try:
                pywarpx.warpx.finalize()
                pywarpx.libwarpx.initialized = False
            except Exception as exc:
                validation_errors.append(f"native_finalize_failed:{type(exc).__name__}:{exc}")

    first_delta = uz_values[1] - uz_values[0] if len(uz_values) >= 2 else math.nan
    second_delta = uz_values[2] - uz_values[1] if len(uz_values) >= 3 else math.nan
    first_expected_sign = -math.copysign(1.0, first_ez) if first_ez else 0.0
    second_expected_sign = -math.copysign(1.0, second_ez) if second_ez else 0.0
    sign_response_ok = (
        len(uz_values) == 3
        and math.isfinite(first_delta)
        and math.isfinite(second_delta)
        and first_delta != 0.0
        and second_delta != 0.0
        and math.copysign(1.0, first_delta) == first_expected_sign
        and math.copysign(1.0, second_delta) == second_expected_sign
        and math.copysign(1.0, first_delta) != math.copysign(1.0, second_delta)
    )
    field_write_ok = (
        len(summaries) >= 2
        and abs(float(summaries[0]["ez_mean_v_per_m"]) - first_ez) <= max(1.0, abs(first_ez)) * 1.0e-12
        and abs(float(summaries[-1]["ez_mean_v_per_m"]) - second_ez) <= max(1.0, abs(second_ez)) * 1.0e-12
    )
    if not field_write_ok:
        validation_errors.append("external_ez_multifab_write_readback_failed")
    if not sign_response_ok:
        validation_errors.append("native_particle_push_did_not_track_dynamic_external_e_sign")
    status = READY_STATUS if not validation_errors else FAILED_STATUS
    return {
        "description": "Dynamic Python-updated Ez native WarpX push smoke.",
        "generated_by": "scripts/gourbin_pywarpx_dynamic_external_e_smoke.py",
        "status": status,
        "scope": "dynamic_external_e_smoke_only_not_final_solver_evidence",
        "field_target": target,
        "output_dir": workspace_path(output_dir),
        "dt_s": dt_s,
        "first_ez_v_per_m": first_ez,
        "second_ez_v_per_m": second_ez,
        "native_warpx_initialized": native_initialized,
        "field_write_readback_ok": field_write_ok,
        "native_particle_push_dynamic_e_coupled": sign_response_ok,
        "external_field_write_readback_ok": field_write_ok if target == "external" else None,
        "native_particle_push_dynamic_external_e_coupled": (
            sign_response_ok if target == "external" else None
        ),
        "uz_initial": uz_values[0] if len(uz_values) > 0 else math.nan,
        "uz_after_first_step": uz_values[1] if len(uz_values) > 1 else math.nan,
        "uz_after_second_step": uz_values[2] if len(uz_values) > 2 else math.nan,
        "first_delta_uz": first_delta,
        "second_delta_uz": second_delta,
        "external_ez_write_summaries": summaries,
        "validation_error_count": len(validation_errors),
        "validation_errors": validation_errors,
        "pywarpx_environment": probe_pywarpx_environment(),
    }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--target", choices=FIELD_TARGETS, default="external")
    parser.add_argument("--first-ez", type=float, default=-1.0e6)
    parser.add_argument("--second-ez", type=float, default=1.0e6)
    parser.add_argument("--dt", type=float, default=1.0e-9)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    payload = run_smoke(
        args.output_dir,
        args.first_ez,
        args.second_ez,
        args.dt,
        args.target,
    )
    json_path = args.output_dir / "dynamic_external_e_smoke_summary.json"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(
        "Wrote dynamic external-E smoke; "
        f"status={payload['status']} "
        f"target={payload['field_target']} "
        f"coupled={payload['native_particle_push_dynamic_e_coupled']} "
        f"du1={payload['first_delta_uz']} du2={payload['second_delta_uz']}"
    )
    if payload["status"] != READY_STATUS:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
