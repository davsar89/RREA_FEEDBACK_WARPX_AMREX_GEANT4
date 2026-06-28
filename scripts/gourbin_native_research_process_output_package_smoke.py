"""Package native reference-process smoke data into final-run output shapes.

This script is a RAM-light artifact-contract smoke, not a final paper run. It
reads ``scripts/gourbin_pywarpx_native_research_process_smoke.py`` outputs and
writes the seven files that a final Gourbin paper-run directory must eventually
provide:

* time_series.csv
* density_profile.csv
* field_profile.csv
* summary.json
* field_collapse_metrics.json
* macro_particle_counts.csv
* low_energy_density_lt_1keV.npz

The source state is aggregate per case, so the spatial profiles here are
declared aggregate projections over the acceleration region, not a replacement
for full WarpX/PIC paper-geometry field and particle diagnostics.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any

import numpy as np

from gourbin_native_output_package_smoke import (  # noqa: E402
    DENSITY_COLUMNS,
    FIELD_COLLAPSE_KEYS,
    FIELD_COLUMNS,
    MACRO_COUNT_COLUMNS,
    SUMMARY_REQUIRED_KEYS,
    TIME_SERIES_COLUMNS,
    rate_from_case_id,
    write_csv,
    z_centers,
)
from gourbin_pywarpx_final_driver import ROOT, load_json, workspace_path  # noqa: E402


DEFAULT_RESEARCH_PROCESS_SUMMARY = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_native_research_process_smoke"
    / "native_research_process_smoke_summary.json"
)
DEFAULT_OUTPUT_DIR = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_native_research_process_output_package_smoke"
)
PROFILE_BIN_COUNT = 4


def write_json(path: Path, payload: dict[str, Any]) -> None:
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


def final_diagnostic(case: dict[str, Any]) -> dict[str, Any]:
    rows = case.get("diagnostic_rows", [])
    return rows[-1] if rows else {}


def initial_time_row(
    *,
    rate: float,
    seed_schedule_path: str,
    expected_rows: int,
) -> dict[str, Any]:
    return {
        "injection_rate_per_s": rate,
        "seed_source_mode": "schedule",
        "seed_schedule_path": workspace_path(seed_schedule_path),
        "seed_schedule_emitted_macro_particles": 0,
        "seed_schedule_remaining_macro_particles": expected_rows,
        "step": 0,
        "time_s": 0.0,
        "injected_physical_electrons": 0.0,
        "weighted_high_energy_electrons_ge_1MeV": 0.0,
        "macro_high_energy_electrons": 0,
        "weighted_photons_ge_1keV": 0.0,
        "macro_photons": 0,
        "weighted_electrons_crossed_acceleration_end": 0.0,
        "macro_electrons_crossed_acceleration_end": 0,
        "interval_weighted_electron_flux_crossed_acceleration_end_m2_s": 0.0,
        "max_low_energy_density_m3": 0.0,
        "mean_acceleration_field_fraction": 1.0,
        "min_acceleration_field_fraction": 1.0,
        "fraction_acceleration_cells_below_50pct_field": 0.0,
    }


def final_time_row(case: dict[str, Any], rate: float) -> dict[str, Any]:
    final_state = case["final_state"]
    counts = case["active_macro_particle_counts"]
    emitted_rows = int(case["schedule_rows_streamed"])
    expected_rows = int(case["expected_schedule_rows"])
    field_fraction = float(final_state["field_fraction"])
    final_diag = final_diagnostic(case)
    time_s = float(final_diag.get("time_s", 1.67e-6))
    return {
        "injection_rate_per_s": rate,
        "seed_source_mode": "schedule",
        "seed_schedule_path": workspace_path(case["seed_schedule_path"]),
        "seed_schedule_emitted_macro_particles": emitted_rows,
        "seed_schedule_remaining_macro_particles": max(expected_rows - emitted_rows, 0),
        "step": int(case["step_count"]),
        "time_s": time_s,
        "injected_physical_electrons": float(
            final_state["injected_weighted_electrons"]
        ),
        "weighted_high_energy_electrons_ge_1MeV": float(
            final_state["weighted_high_energy_electrons_ge_1MeV"]
        ),
        "macro_high_energy_electrons": int(counts["electron_mps"]),
        "weighted_photons_ge_1keV": float(final_state["weighted_photons_ge_1keV"]),
        "macro_photons": int(counts["photon_mps"]),
        "weighted_electrons_crossed_acceleration_end": 0.0,
        "macro_electrons_crossed_acceleration_end": 0,
        "interval_weighted_electron_flux_crossed_acceleration_end_m2_s": 0.0,
        "max_low_energy_density_m3": float(
            final_state["low_energy_electron_density_m3"]
        ),
        "mean_acceleration_field_fraction": field_fraction,
        "min_acceleration_field_fraction": field_fraction,
        "fraction_acceleration_cells_below_50pct_field": (
            1.0 if field_fraction < 0.5 else 0.0
        ),
    }


def write_profiles(case_dir: Path, case: dict[str, Any], rate: float) -> dict[str, Any]:
    final_state = case["final_state"]
    z_values = z_centers(PROFILE_BIN_COUNT)
    low_energy = float(final_state["low_energy_electron_density_m3"])
    positive = float(final_state["positive_ion_density_m3"])
    negative = float(final_state["negative_ion_density_m3"])
    field_fraction = float(final_state["field_fraction"])
    conductivity = float(final_state["conductivity_s_per_m"])
    density_rows: list[dict[str, Any]] = []
    field_rows: list[dict[str, Any]] = []
    for z_m in z_values:
        density_rows.append(
            {
                "injection_rate_per_s": rate,
                "z_m": float(z_m),
                "max_low_energy_density_m3": low_energy,
                "volume_mean_low_energy_density_m3": low_energy,
                "max_positive_ion_density_m3": positive,
                "volume_mean_positive_ion_density_m3": positive,
                "max_negative_ion_density_m3": negative,
                "volume_mean_negative_ion_density_m3": negative,
                "volume_mean_net_low_energy_charge_density_m3": (
                    positive - negative - low_energy
                ),
                "mean_field_fraction": field_fraction,
            }
        )
        field_rows.append(
            {
                "injection_rate_per_s": rate,
                "z_m": float(z_m),
                "min_field_fraction": field_fraction,
                "mean_field_fraction": field_fraction,
            }
        )
    write_csv(case_dir / "density_profile.csv", density_rows, DENSITY_COLUMNS)
    write_csv(case_dir / "field_profile.csv", field_rows, FIELD_COLUMNS)

    density = np.full((1, PROFILE_BIN_COUNT), low_energy, dtype=float)
    positive_density = np.full((1, PROFILE_BIN_COUNT), positive, dtype=float)
    negative_density = np.full((1, PROFILE_BIN_COUNT), negative, dtype=float)
    conductivity_grid = np.full((1, PROFILE_BIN_COUNT), conductivity, dtype=float)
    field_grid = np.full((1, PROFILE_BIN_COUNT), field_fraction, dtype=float)
    np.savez_compressed(
        case_dir / "low_energy_density_lt_1keV.npz",
        low_energy_electron_density_m3=density,
        positive_ion_density_m3=positive_density,
        negative_ion_density_m3=negative_density,
        conductivity_s_per_m=conductivity_grid,
        field_fraction=field_grid,
        z_m=z_values,
        aggregate_projection_only=np.array([1], dtype=np.int8),
    )
    return {
        "max_low_energy_density_m3": low_energy,
        "mean_field_fraction": field_fraction,
        "min_field_fraction": field_fraction,
        "fraction_acceleration_cells_below_50pct_field": (
            1.0 if field_fraction < 0.5 else 0.0
        ),
    }


def package_case(case: dict[str, Any], output_dir: Path) -> dict[str, Any]:
    case_id = str(case["case_id"])
    rate = rate_from_case_id(case_id)
    case_dir = output_dir / "cases" / case_id
    case_dir.mkdir(parents=True, exist_ok=True)

    expected_rows = int(case["expected_schedule_rows"])
    emitted_rows = int(case["schedule_rows_streamed"])
    expected_weight = float(case["expected_represented_weight"])
    remaining_rows = max(expected_rows - emitted_rows, 0)
    seed_weight = expected_weight / float(expected_rows)
    final_state = case["final_state"]
    counts = case["active_macro_particle_counts"]

    time_rows = [
        initial_time_row(
            rate=rate,
            seed_schedule_path=str(case["seed_schedule_path"]),
            expected_rows=expected_rows,
        ),
        final_time_row(case, rate),
    ]
    write_csv(case_dir / "time_series.csv", time_rows, TIME_SERIES_COLUMNS)
    profile_summary = write_profiles(case_dir, case, rate)

    macro_rows = [
        {
            "injection_rate_per_s": rate,
            "time_s": row["time_s"],
            "macro_high_energy_electrons": row["macro_high_energy_electrons"],
            "macro_high_energy_electrons_ge_1MeV": row[
                "macro_high_energy_electrons"
            ],
            "active_electron_macro_particles": row["macro_high_energy_electrons"],
            "macro_photons": row["macro_photons"],
            "macro_photons_ge_1keV": row["macro_photons"],
            "active_photon_macro_particles": row["macro_photons"],
            "macro_electrons_crossed_acceleration_end": row[
                "macro_electrons_crossed_acceleration_end"
            ],
            "active_positron_macro_particles": (
                int(counts["positron_mps"]) if row["time_s"] else 0
            ),
        }
        for row in time_rows
    ]
    write_csv(case_dir / "macro_particle_counts.csv", macro_rows, MACRO_COUNT_COLUMNS)

    summary = {
        "status": "native_research_process_output_package_smoke_ready_not_final_run",
        "scope": "native_research_process_output_package_smoke_only_not_paper_promotion",
        "source_smoke": "native_research_process_smoke",
        "aggregate_projection_only": True,
        "injection_rate_per_s": rate,
        "seed_source_mode": "schedule",
        "seed_schedule_path": workspace_path(case["seed_schedule_path"]),
        "seed_schedule_row_count": expected_rows,
        "seed_schedule_emitted_macro_particles": emitted_rows,
        "seed_schedule_remaining_macro_particles": remaining_rows,
        "seed_schedule_expected_physical_electrons": expected_weight,
        "injected_physical_electrons": float(
            final_state["injected_weighted_electrons"]
        ),
        "seed_weight": seed_weight,
        "low_energy_cutoff_eV": 1000.0,
        "weighted_high_energy_electrons_ge_1MeV": float(
            final_state["weighted_high_energy_electrons_ge_1MeV"]
        ),
        "macro_high_energy_electrons": int(counts["electron_mps"]),
        "weighted_photons_ge_1keV": float(final_state["weighted_photons_ge_1keV"]),
        "macro_photons": int(counts["photon_mps"]),
        "electron_mean_energy_eV_weighted": float(
            final_state["representative_electron_energy_MeV"]
        )
        * 1.0e6,
        "electron_mean_mu_z_weighted": 1.0,
        "photon_mean_energy_eV_weighted": float(
            final_state["representative_photon_energy_MeV"]
        )
        * 1.0e6,
        "photon_mean_mu_z_weighted": float(
            final_state["representative_photon_mu_z"]
        ),
        "positron_mean_energy_eV_weighted": 0.0,
        "weighted_positrons_total": float(final_state["weighted_positrons"]),
        "active_positron_macro_particles": int(counts["positron_mps"]),
        "max_low_energy_density_m3": profile_summary["max_low_energy_density_m3"],
        "mean_acceleration_field_fraction": profile_summary[
            "mean_field_fraction"
        ],
        "min_acceleration_field_fraction": profile_summary["min_field_fraction"],
        "fraction_acceleration_cells_below_50pct_field": profile_summary[
            "fraction_acceleration_cells_below_50pct_field"
        ],
        "weighted_electrons_crossed_acceleration_end": 0.0,
        "macro_electrons_crossed_acceleration_end": 0,
        "interval_weighted_electron_flux_crossed_acceleration_end_m2_s": 0.0,
        "active_electron_macro_particles": int(counts["electron_mps"]),
        "active_photon_macro_particles": int(counts["photon_mps"]),
        "process_call_counts": case.get("process_call_counts", {}),
        "process_ready": case.get("process_ready"),
        "max_energy_bookkeeping_error_MeV": case.get(
            "max_energy_bookkeeping_error_MeV"
        ),
        "max_xcom_bookkeeping_error": case.get("max_xcom_bookkeeping_error"),
        "final_run_validated": False,
    }
    write_json(case_dir / "summary.json", summary)

    field_collapse = {
        "mean_acceleration_field_fraction": summary[
            "mean_acceleration_field_fraction"
        ],
        "min_acceleration_field_fraction": summary["min_acceleration_field_fraction"],
        "fraction_acceleration_cells_below_50pct_field": summary[
            "fraction_acceleration_cells_below_50pct_field"
        ],
        "time_mean_field_below_50pct_s": (
            float(final_diagnostic(case).get("time_s", 1.67e-6))
            if summary["mean_acceleration_field_fraction"] < 0.5
            else None
        ),
        "time_max_low_energy_density_ge_1e14_s": (
            float(final_diagnostic(case).get("time_s", 1.67e-6))
            if summary["max_low_energy_density_m3"] >= 1.0e14
            else None
        ),
    }
    write_json(case_dir / "field_collapse_metrics.json", field_collapse)

    files = [
        "time_series.csv",
        "density_profile.csv",
        "field_profile.csv",
        "summary.json",
        "field_collapse_metrics.json",
        "macro_particle_counts.csv",
        "low_energy_density_lt_1keV.npz",
    ]
    summary_missing = sorted(SUMMARY_REQUIRED_KEYS - set(summary.keys()))
    collapse_missing = sorted(FIELD_COLLAPSE_KEYS - set(field_collapse.keys()))
    status = (
        "native_research_process_output_package_smoke_ready_not_final_run"
        if not summary_missing
        and not collapse_missing
        and remaining_rows == 0
        and case.get("process_ready") is True
        else "native_research_process_output_package_smoke_failed"
    )
    return {
        "case_id": case_id,
        "status": status,
        "scope": "native_research_process_output_package_smoke_only_not_paper_promotion",
        "package_dir": workspace_path(case_dir),
        "required_files": {name: workspace_path(case_dir / name) for name in files},
        "required_file_count": len(files),
        "required_files_present": all((case_dir / name).exists() for name in files),
        "summary_missing_keys": summary_missing,
        "field_collapse_missing_keys": collapse_missing,
        "time_series_columns": TIME_SERIES_COLUMNS,
        "density_profile_columns": DENSITY_COLUMNS,
        "field_profile_columns": FIELD_COLUMNS,
        "macro_particle_count_columns": MACRO_COUNT_COLUMNS,
        "seed_schedule_rows_streamed": emitted_rows,
        "seed_schedule_remaining_macro_particles": remaining_rows,
        "weighted_electron_count": summary["weighted_high_energy_electrons_ge_1MeV"],
        "weighted_photon_count": summary["weighted_photons_ge_1keV"],
        "macro_electron_count": int(counts["electron_mps"]),
        "macro_photon_count": int(counts["photon_mps"]),
        "process_ready": case.get("process_ready"),
        "aggregate_projection_only": True,
        "final_run_validated": False,
    }


def write_cases_csv(path: Path, cases: list[dict[str, Any]]) -> None:
    rows = [
        {
            "case_id": case["case_id"],
            "status": case["status"],
            "package_dir": case["package_dir"],
            "required_file_count": case["required_file_count"],
            "required_files_present": case["required_files_present"],
            "seed_schedule_rows_streamed": case["seed_schedule_rows_streamed"],
            "weighted_electron_count": case["weighted_electron_count"],
            "weighted_photon_count": case["weighted_photon_count"],
            "macro_electron_count": case["macro_electron_count"],
            "macro_photon_count": case["macro_photon_count"],
            "process_ready": case["process_ready"],
        }
        for case in cases
    ]
    write_csv(path, rows, list(rows[0].keys()))


def write_readme(path: Path, summary: dict[str, Any]) -> None:
    lines = [
        "# Gourbin 2024 Native Reference-Process Output Package Smoke",
        "",
        "Generated by `scripts/gourbin_native_research_process_output_package_smoke.py`.",
        "",
        "This packages native reference-process callback-smoke data into the seven",
        "validator-style output files expected from final paper-run directories.",
        "The profiles are aggregate projections, not full paper-geometry fields.",
        "This is not a final solver run and not a paper-run promotion.",
        "",
        f"- Status: `{summary['status']}`.",
        f"- Case count: `{summary['case_count']}`.",
        f"- Ready cases: `{summary['ready_case_count']}`.",
        f"- Required files per case: `{summary['required_files_per_case']}`.",
        "",
        "| Case | Status | Files present | Weighted electrons | Weighted photons |",
        "| --- | --- | ---: | ---: | ---: |",
    ]
    for case in summary["cases"]:
        lines.append(
            f"| `{case['case_id']}` | `{case['status']}` | "
            f"`{case['required_files_present']}` | "
            f"`{case['weighted_electron_count']:.6g}` | "
            f"`{case['weighted_photon_count']:.6g}` |"
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--research-process-summary",
        type=Path,
        default=DEFAULT_RESEARCH_PROCESS_SUMMARY,
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    process_summary = load_json(args.research_process_summary)
    cases = [
        package_case(case, args.output_dir)
        for case in process_summary.get("cases", [])
    ]
    ready_case_count = sum(
        1
        for case in cases
        if case["status"]
        == "native_research_process_output_package_smoke_ready_not_final_run"
    )
    validation_errors = [
        f"{case['case_id']}: {case['status']}"
        for case in cases
        if case["status"]
        != "native_research_process_output_package_smoke_ready_not_final_run"
    ]
    status = (
        "native_research_process_output_package_smoke_ready_not_executable_final_runs"
        if len(cases) == 9 and ready_case_count == 9 and not validation_errors
        else "native_research_process_output_package_smoke_failed"
    )
    summary = {
        "description": "Native reference-process output package smoke for Gourbin final-run artifact shapes.",
        "generated_by": "scripts/gourbin_native_research_process_output_package_smoke.py",
        "status": status,
        "scope": "native_research_process_output_package_smoke_only_not_executable_final_solver_not_paper_promotion",
        "research_process_summary_path": workspace_path(args.research_process_summary),
        "case_count": len(cases),
        "ready_case_count": ready_case_count,
        "validation_error_count": len(validation_errors),
        "validation_errors": validation_errors,
        "required_files_per_case": 7,
        "time_series_columns": TIME_SERIES_COLUMNS,
        "density_profile_columns": DENSITY_COLUMNS,
        "field_profile_columns": FIELD_COLUMNS,
        "summary_required_keys": sorted(SUMMARY_REQUIRED_KEYS),
        "field_collapse_required_keys": sorted(FIELD_COLLAPSE_KEYS),
        "aggregate_projection_only": True,
        "final_run_validated": False,
        "cases": cases,
    }
    summary_path = (
        args.output_dir / "native_research_process_output_package_smoke_summary.json"
    )
    write_json(summary_path, summary)
    write_cases_csv(
        args.output_dir / "native_research_process_output_package_smoke_cases.csv",
        cases,
    )
    write_readme(args.output_dir / "README.md", summary)
    print(
        "Wrote native research-process output package smoke; "
        f"status={status} cases={len(cases)} ready={ready_case_count} "
        f"validation_errors={len(validation_errors)}"
    )
    if validation_errors:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
