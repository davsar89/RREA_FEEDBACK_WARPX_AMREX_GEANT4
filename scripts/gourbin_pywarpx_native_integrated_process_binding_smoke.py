"""Exercise reference processes and native particle/grid binding together.

This is a RAM-light integration smoke, not a final paper run. It initializes one
tiny native RZ WarpX session, executes the reference-backed Gourbin process
callbacks over the fixed weighted seed schedules, then uses the same native
session for weighted macro-particle injection, one push/readback,
charge/current deposition readback, paper-grid field array write/readback, and
openPMD diagnostic readback.

Passing this smoke means the process and particle/grid binding evidence can
coexist in one executable PyWarpX path. It deliberately keeps all final-run
promotion flags false.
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

from gourbin_integrated_transport_smoke import (  # noqa: E402
    DEFAULT_ANALYTIC_SUMMARY,
    DEFAULT_ESTAR_AIR_CSV,
    DEFAULT_ESTAR_AIR_METADATA,
    DEFAULT_LOW_ENERGY_SWARM_CSV,
    DEFAULT_LOW_ENERGY_SWARM_METADATA,
    DEFAULT_SELTZER_BERGER_JSON,
    DEFAULT_STP_NEUTRAL_DENSITY_M3,
    DEFAULT_XCOM_AIR_CSV,
)
from gourbin_pywarpx_final_driver import (  # noqa: E402
    DEFAULT_CONTRACT,
    ROOT,
    load_json,
    probe_pywarpx_environment,
    select_cases,
    workspace_path,
)
from gourbin_pywarpx_native_bridge_smoke import (  # noqa: E402
    close_cursors,
    install_native_callbacks,
)
from gourbin_pywarpx_native_combined_particle_grid_binding_smoke import (  # noqa: E402
    build_paper_grid_fields,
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
from gourbin_pywarpx_native_particle_container_smoke import (  # noqa: E402
    NATIVE_DOMAIN,
    concatenate,
    particle_identity_pairs,
)
from gourbin_pywarpx_native_research_process_smoke import (  # noqa: E402
    HOOK_ORDER,
    ResearchProcessKernels,
    build_states,
    case_payload as research_case_payload,
    execute_native_callback_points,
    make_native_callbacks,
)


DEFAULT_OUTPUT_DIR = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_native_integrated_process_binding_smoke"
)
DEFAULT_ROWS_PER_CASE = 10
READY_STATUS = "native_integrated_process_binding_smoke_ready_not_final_runs"
FAILED_STATUS = "native_integrated_process_binding_smoke_failed"


def write_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


def write_cases_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    fieldnames = [
        "case_id",
        "status",
        "research_status",
        "sampled_particle_rows",
        "metadata_case_macro_pair_readback_ok",
        "final_run_validated",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({name: row.get(name, "") for name in fieldnames})


def execute_smoke(
    *,
    cases: list[dict[str, Any]],
    output_dir: Path,
    rows_per_case: int,
    kernels: ResearchProcessKernels,
) -> dict[str, Any]:
    import pywarpx
    import pywarpx.callbacks as callbacks
    import pywarpx.fields as fields
    from pywarpx.particle_containers import ParticleContainerWrapper

    clean_diagnostic_output(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    schedule_rows, binding_case_payloads = build_schedule_rows(cases, rows_per_case)
    arrays = particle_arrays(schedule_rows)
    expected_particle_count = len(schedule_rows)
    expected_weight_sum = float(np.sum(arrays["w"]))
    expected_total_charge_c = -E_CHARGE_C * expected_weight_sum

    states = []
    cursors = []
    research_case_payloads: list[dict[str, Any]] = []
    validation_errors: list[str] = []
    native_initialized = False
    callbacks_cleared_before_particle_step = False
    native_callback_point_call_count = 0
    registration: dict[str, Any] = {}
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
        states, cursors = build_states(cases, kernels)
        configure_native_paper_rz_openpmd_domain()
        pywarpx.warpx.used_inputs_file = str(
            output_dir / "warpx_used_inputs_native_integrated_process_binding"
        )
        pywarpx.warpx.init(max_step=NATIVE_DOMAIN["max_step"])
        native_initialized = True

        registration = install_native_callbacks(make_native_callbacks(states))
        native_callback_point_call_count = execute_native_callback_points(states)
        research_case_payloads = [
            research_case_payload(state, case, output_dir)
            for state, case in zip(states, cases)
        ]
        callbacks.clear_all()
        callbacks_cleared_before_particle_step = True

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
            "native_integrated_process_binding_smoke_failed:"
            f"{type(exc).__name__}:{exc}"
        )
    finally:
        close_cursors(cursors)
        try:
            callbacks.clear_all()
        except Exception as exc:  # pragma: no cover - environment dependent
            validation_errors.append(f"callback_clear_failed:{type(exc).__name__}:{exc}")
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
    diagnostic_weight_sum = float(
        openpmd_readback.get("electron_weight_sum", math.nan)
    )
    diagnostic_weight_relative_error = (
        abs(diagnostic_weight_sum - expected_weight_sum) / expected_weight_sum
        if expected_weight_sum > 0.0 and math.isfinite(diagnostic_weight_sum)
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

    research_ready_count = sum(
        1
        for case in research_case_payloads
        if case.get("status")
        == "native_research_process_smoke_ready_not_executable_final_run"
    )
    total_schedule_rows_streamed = sum(
        int(case.get("schedule_rows_streamed", 0) or 0)
        for case in research_case_payloads
    )
    total_hook_invocation_count = sum(
        int(case.get("hook_invocation_count", 0) or 0)
        for case in research_case_payloads
    )
    required_processes = {
        "estar_stopping",
        "moller_secondary_bookkeeping",
        "estar_bremsstrahlung_source",
        "xcom_photon_attenuation",
        "swarm_low_energy_attachment_mobility",
        "conductivity_maxwell_relaxation",
    }
    process_ready_all_cases = all(
        required_processes.issubset(
            {
                name
                for name, count in case.get("process_call_counts", {}).items()
                if int(count) > 0
            }
        )
        for case in research_case_payloads
    )
    research_ready = (
        len(research_case_payloads) == len(cases)
        and research_ready_count == len(cases)
        and total_schedule_rows_streamed == len(cases) * 10_000
        and total_hook_invocation_count > 0
        and process_ready_all_cases
    )

    binding_ready = (
        particle_count_after_injection == expected_particle_count
        and particle_count_after_step == expected_particle_count
        and metadata_case_macro_pair_readback_ok
        and readback_weights.size == expected_particle_count
        and weight_relative_error_after_step <= 1.0e-12
        and charge_density_array_read_back
        and current_arrays_read_back
        and any_current_array_nonzero
        and paper_grid["paper_grid_field_read_write_ready"]
        and openpmd_readback.get("openpmd_readable") is True
        and openpmd_readback.get("electron_macro_particle_count")
        == expected_particle_count
        and diagnostic_weight_relative_error <= 1.0e-12
    )
    registration_ok = bool(registration) and all(
        item.get("installed") is True for item in registration.values()
    )

    if not research_ready:
        validation_errors.append("reference_process_path_not_ready")
    if not binding_ready:
        validation_errors.append("particle_grid_binding_path_not_ready")
    if not callbacks_cleared_before_particle_step:
        validation_errors.append("callbacks_not_cleared_before_particle_step")
    if not registration_ok:
        validation_errors.append("native_callback_registration_not_ready")

    cases_out: list[dict[str, Any]] = []
    for index, case in enumerate(cases):
        case_id = str(case["case_id"])
        case_index = index
        expected_case_pairs = {
            (case_index, int(row["macro_index"]))
            for row in schedule_rows
            if int(row["case_index"]) == case_index
        }
        metadata_case_ok = expected_case_pairs.issubset(readback_identity_pairs)
        research_case = next(
            (
                item
                for item in research_case_payloads
                if str(item.get("case_id")) == case_id
            ),
            {},
        )
        case_ready = (
            metadata_case_ok
            and research_case.get("status")
            == "native_research_process_smoke_ready_not_executable_final_run"
        )
        cases_out.append(
            {
                "case_id": case_id,
                "case_index": case_index,
                "status": (
                    "native_integrated_process_binding_smoke_ready_not_final_run"
                    if case_ready
                    else "native_integrated_process_binding_smoke_failed"
                ),
                "research_status": research_case.get("status", "missing"),
                "sampled_particle_rows": rows_per_case,
                "metadata_case_macro_pair_readback_ok": metadata_case_ok,
                "research_process_ready": research_case.get("process_ready", False),
                "final_run_validated": False,
            }
        )

    ready_case_count = sum(
        1
        for case in cases_out
        if case["status"] == "native_integrated_process_binding_smoke_ready_not_final_run"
    )
    integrated_ready = (
        native_initialized
        and registration_ok
        and research_ready
        and binding_ready
        and callbacks_cleared_before_particle_step
        and ready_case_count == len(cases)
        and expected_particle_count == rows_per_case * len(cases)
        and not validation_errors
    )
    status = READY_STATUS if integrated_ready else FAILED_STATUS

    return {
        "description": "Tiny native PyWarpX integrated reference-process and particle/grid binding smoke.",
        "generated_by": "scripts/gourbin_pywarpx_native_integrated_process_binding_smoke.py",
        "status": status,
        "scope": (
            "native_integrated_process_binding_smoke_only_not_executable_final_solver_"
            "not_paper_promotion"
        ),
        "contract_path": workspace_path(DEFAULT_CONTRACT),
        "case_count": len(cases),
        "ready_case_count": ready_case_count,
        "validation_error_count": len(validation_errors),
        "validation_errors": validation_errors,
        "tiny_native_domain": NATIVE_DOMAIN,
        "native_warpx_initialized": native_initialized,
        "same_native_session_exercised": native_initialized,
        "native_callback_registration_ok": registration_ok,
        "callbacks_cleared_before_particle_step": callbacks_cleared_before_particle_step,
        "native_callback_point_call_count": native_callback_point_call_count,
        "hook_order": HOOK_ORDER,
        "research_process_path_ready": research_ready,
        "research_ready_case_count": research_ready_count,
        "reference_process_models_exercised": sorted(required_processes),
        "total_schedule_rows_streamed_by_process_callbacks": total_schedule_rows_streamed,
        "total_hook_invocation_count": total_hook_invocation_count,
        "particle_grid_binding_path_ready": binding_ready,
        "combined_particle_grid_driver_exercised": binding_ready,
        "actual_warpx_particle_container_used": True,
        "particle_array_injection_method": "WarpXParticleContainer.add_particles",
        "particle_push_steps": 1,
        "rows_per_case": rows_per_case,
        "macro_particle_records_injected": expected_particle_count,
        "max_macro_particles_in_smoke": expected_particle_count,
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
        "particle_arrays_allocated_for_process_path": False,
        "final_particle_grid_bound": False,
        "final_run_validated": False,
        "launch_allowed": False,
        "pywarpx_environment": probe_pywarpx_environment(),
        "process_inputs": {
            "eta": kernels.eta,
            "neutral_density_m3": kernels.neutral_density_m3,
            "target_e_over_n_Td": kernels.target_e_over_n_Td,
            "swarm_mobility_m2_per_vs": kernels.swarm.get("mobility_m2_per_vs"),
            "swarm_attachment_frequency_s": kernels.swarm.get(
                "attachment_frequency_s"
            ),
            "seltzer_mean_kappa_number_weighted": kernels.mean_kappa,
        },
        "reference_paths": kernels.reference_paths,
        "cases": cases_out,
    }


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Native Integrated Process/Binding Smoke",
        "",
        "Generated by `scripts/gourbin_pywarpx_native_integrated_process_binding_smoke.py`.",
        "",
        "This is not final-run evidence. It proves a tiny native PyWarpX path can",
        "execute the reference process callbacks and then use real weighted",
        "particle/grid/openPMD binding surfaces in the same native session.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Case count: `{payload['case_count']}`.",
        f"- Ready cases: `{payload['ready_case_count']}`.",
        f"- Process path ready: `{payload['research_process_path_ready']}`.",
        f"- Particle/grid binding ready: `{payload['particle_grid_binding_path_ready']}`.",
        f"- Sampled macro-particles: `{payload['macro_particle_records_injected']}`.",
        f"- Process schedule rows streamed: `{payload['total_schedule_rows_streamed_by_process_callbacks']}`.",
        f"- Final particle/grid bound: `{payload['final_particle_grid_bound']}`.",
        f"- Launch allowed: `{payload['launch_allowed']}`.",
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--contract", type=Path, default=DEFAULT_CONTRACT)
    parser.add_argument("--case-id", default="all")
    parser.add_argument("--rows-per-case", type=int, default=DEFAULT_ROWS_PER_CASE)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument(
        "--analytic-summary-json",
        type=Path,
        default=DEFAULT_ANALYTIC_SUMMARY,
    )
    parser.add_argument("--estar-air-csv", type=Path, default=DEFAULT_ESTAR_AIR_CSV)
    parser.add_argument(
        "--estar-air-metadata-json",
        type=Path,
        default=DEFAULT_ESTAR_AIR_METADATA,
    )
    parser.add_argument("--xcom-air-csv", type=Path, default=DEFAULT_XCOM_AIR_CSV)
    parser.add_argument(
        "--low-energy-swarm-csv",
        type=Path,
        default=DEFAULT_LOW_ENERGY_SWARM_CSV,
    )
    parser.add_argument(
        "--low-energy-swarm-metadata-json",
        type=Path,
        default=DEFAULT_LOW_ENERGY_SWARM_METADATA,
    )
    parser.add_argument(
        "--seltzer-berger-json",
        type=Path,
        default=DEFAULT_SELTZER_BERGER_JSON,
    )
    parser.add_argument(
        "--stp-neutral-density-m3",
        type=float,
        default=DEFAULT_STP_NEUTRAL_DENSITY_M3,
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if args.case_id != "all":
        raise SystemExit("This integrated smoke samples every paper rate; use --case-id all.")
    if args.rows_per_case <= 0 or args.rows_per_case > 100:
        raise SystemExit("--rows-per-case must be in [1, 100] for RAM-light smoke mode.")

    contract = load_json(args.contract)
    cases = select_cases(contract, args.case_id)
    first_contract = load_json(ROOT / str(cases[0]["contract_path"]))
    initial_energy_MeV = float(first_contract["paper_setup"]["seed_energy_eV"]) / 1.0e6
    kernels = ResearchProcessKernels.from_paths(
        analytic_summary_json=args.analytic_summary_json,
        estar_air_csv=args.estar_air_csv,
        estar_air_metadata_json=args.estar_air_metadata_json,
        xcom_air_csv=args.xcom_air_csv,
        low_energy_swarm_csv=args.low_energy_swarm_csv,
        low_energy_swarm_metadata_json=args.low_energy_swarm_metadata_json,
        seltzer_berger_json=args.seltzer_berger_json,
        stp_neutral_density_m3=args.stp_neutral_density_m3,
        initial_energy_MeV=initial_energy_MeV,
    )

    args.output_dir.mkdir(parents=True, exist_ok=True)
    payload = execute_smoke(
        cases=cases,
        output_dir=args.output_dir,
        rows_per_case=args.rows_per_case,
        kernels=kernels,
    )
    json_path = args.output_dir / "native_integrated_process_binding_smoke_summary.json"
    csv_path = args.output_dir / "native_integrated_process_binding_smoke_cases.csv"
    md_path = args.output_dir / "native_integrated_process_binding_smoke_summary.md"
    write_json(json_path, payload)
    write_cases_csv(csv_path, payload["cases"])
    write_markdown(md_path, payload)
    print(
        "Wrote native integrated process/binding smoke; "
        f"status={payload['status']} cases={payload['case_count']} "
        f"ready={payload['ready_case_count']} "
        f"particles={payload['particle_count_after_step']}"
    )
    if payload["status"] != READY_STATUS:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
