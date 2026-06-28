"""Package native macro-state smoke data into final-run output file shapes.

This script is a RAM-light artifact-contract smoke, not a final paper run.  It
reads ``scripts/gourbin_pywarpx_native_macro_state_smoke.py`` outputs and writes
the seven files that a final Gourbin paper-run directory must eventually
provide:

* time_series.csv
* density_profile.csv
* field_profile.csv
* summary.json
* field_collapse_metrics.json
* macro_particle_counts.csv
* low_energy_density_lt_1keV.npz

The package lives under ``cases/gourbin_2024`` and is deliberately excluded from
``runs_gourbin_2024`` final promotion.  Its purpose is to verify schema,
weighted-count bookkeeping, seed-schedule reporting, and compact NPZ field
output before expensive final coupled runs are attempted.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any

import numpy as np

from gourbin_pywarpx_final_driver import ROOT, load_json, resolve_workspace_path, workspace_path


DEFAULT_MACRO_STATE_SUMMARY = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_native_macro_state_smoke"
    / "native_macro_state_smoke_summary.json"
)
DEFAULT_OUTPUT_DIR = (
    ROOT / "cases" / "gourbin_2024" / "final_solver_native_output_package_smoke"
)
TIME_SERIES_COLUMNS = [
    "injection_rate_per_s",
    "seed_source_mode",
    "seed_schedule_path",
    "seed_schedule_emitted_macro_particles",
    "seed_schedule_remaining_macro_particles",
    "step",
    "time_s",
    "injected_physical_electrons",
    "weighted_high_energy_electrons_ge_1MeV",
    "macro_high_energy_electrons",
    "weighted_photons_ge_1keV",
    "macro_photons",
    "weighted_electrons_crossed_acceleration_end",
    "macro_electrons_crossed_acceleration_end",
    "interval_weighted_electron_flux_crossed_acceleration_end_m2_s",
    "max_low_energy_density_m3",
    "mean_acceleration_field_fraction",
    "min_acceleration_field_fraction",
    "fraction_acceleration_cells_below_50pct_field",
]
DENSITY_COLUMNS = [
    "injection_rate_per_s",
    "z_m",
    "max_low_energy_density_m3",
    "volume_mean_low_energy_density_m3",
    "max_positive_ion_density_m3",
    "volume_mean_positive_ion_density_m3",
    "max_negative_ion_density_m3",
    "volume_mean_negative_ion_density_m3",
    "volume_mean_net_low_energy_charge_density_m3",
    "mean_field_fraction",
]
FIELD_COLUMNS = [
    "injection_rate_per_s",
    "z_m",
    "min_field_fraction",
    "mean_field_fraction",
]
MACRO_COUNT_COLUMNS = [
    "injection_rate_per_s",
    "time_s",
    "macro_high_energy_electrons",
    "macro_high_energy_electrons_ge_1MeV",
    "active_electron_macro_particles",
    "macro_photons",
    "macro_photons_ge_1keV",
    "active_photon_macro_particles",
    "macro_electrons_crossed_acceleration_end",
    "active_positron_macro_particles",
]
SUMMARY_REQUIRED_KEYS = {
    "injection_rate_per_s",
    "seed_source_mode",
    "seed_schedule_path",
    "seed_schedule_row_count",
    "seed_schedule_emitted_macro_particles",
    "seed_schedule_remaining_macro_particles",
    "seed_schedule_expected_physical_electrons",
    "injected_physical_electrons",
    "seed_weight",
    "low_energy_cutoff_eV",
    "weighted_high_energy_electrons_ge_1MeV",
    "macro_high_energy_electrons",
    "weighted_photons_ge_1keV",
    "macro_photons",
    "max_low_energy_density_m3",
    "mean_acceleration_field_fraction",
    "weighted_electrons_crossed_acceleration_end",
    "interval_weighted_electron_flux_crossed_acceleration_end_m2_s",
    "active_electron_macro_particles",
    "active_photon_macro_particles",
}
FIELD_COLLAPSE_KEYS = {
    "mean_acceleration_field_fraction",
    "min_acceleration_field_fraction",
    "fraction_acceleration_cells_below_50pct_field",
    "time_mean_field_below_50pct_s",
    "time_max_low_energy_density_ge_1e14_s",
}


def rate_from_case_id(case_id: str) -> float:
    return float(case_id.removeprefix("rate_"))


def write_csv(path: Path, rows: list[dict[str, Any]], columns: list[str]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def load_npz(path: str) -> dict[str, np.ndarray]:
    with np.load(resolve_workspace_path(path)) as data:
        return {key: data[key].copy() for key in data.files}


def weighted_mean(values: np.ndarray, weights: np.ndarray) -> float:
    total = float(np.sum(weights))
    if total <= 0.0:
        return 0.0
    return float(np.sum(values * weights) / total)


def z_centers(count: int) -> np.ndarray:
    # These are output-package coordinates for the paper acceleration zone, not
    # the tiny native domain coordinates used for callback execution.
    dz_m = 400.0 / float(count)
    return np.linspace(0.5 * dz_m, 400.0 - 0.5 * dz_m, count)


def final_diagnostic(case: dict[str, Any]) -> dict[str, Any]:
    rows = case.get("diagnostic_rows", [])
    return rows[-1] if rows else {}


def package_case(case: dict[str, Any], output_dir: Path) -> dict[str, Any]:
    case_id = str(case["case_id"])
    rate = rate_from_case_id(case_id)
    case_dir = output_dir / "cases" / case_id
    case_dir.mkdir(parents=True, exist_ok=True)
    fields = load_npz(str(case["grid_fields_npz_path"]))
    particles = load_npz(str(case["particle_arrays_npz_path"]))
    density = fields["low_energy_electron_density_m3"]
    positive = fields["positive_ion_density_m3"]
    negative = fields["negative_ion_density_m3"]
    ez = fields["ez_v_per_m"]
    cell_volume = fields["cell_volume_m3"]
    field_fraction = ez / 4.0e5
    final_grid = case["final_grid_summary"]
    final_particles = case["final_weighted_particle_summary"]
    final_diag = final_diagnostic(case)
    emitted_rows = int(case["schedule_rows_streamed"])
    expected_rows = int(case["expected_schedule_rows"])
    remaining_rows = max(expected_rows - emitted_rows, 0)
    expected_weight = float(case["expected_represented_weight"])
    seed_weight = expected_weight / float(expected_rows)
    macro_counts = case["active_macro_particle_counts"]
    time_s = float(final_diag.get("time_s", 1.67e-6))
    weighted_electrons = float(
        final_particles["weighted_high_energy_electrons_ge_1MeV"]
    )
    weighted_photons = float(final_particles["weighted_photons_ge_1keV"])
    electron_mean_energy = weighted_mean(
        particles["electron_kinetic_energy_eV"],
        particles["electron_weight_real_electrons"],
    )
    electron_mean_mu_z = weighted_mean(
        particles["electron_mu_z"],
        particles["electron_weight_real_electrons"],
    )
    photon_mean_energy = weighted_mean(
        particles["photon_energy_eV"],
        particles["photon_weight_real_photons"],
    )
    photon_mean_mu_z = weighted_mean(
        particles["photon_mu_z"],
        particles["photon_weight_real_photons"],
    )
    positron_mean_energy = weighted_mean(
        particles["positron_kinetic_energy_eV"],
        particles["positron_weight_real_positrons"],
    )
    weighted_crossed = 0.0
    macro_crossed = 0
    flux = 0.0

    time_rows = [
        {
            "injection_rate_per_s": rate,
            "seed_source_mode": "schedule",
            "seed_schedule_path": workspace_path(case["seed_schedule_path"]),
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
        },
        {
            "injection_rate_per_s": rate,
            "seed_source_mode": "schedule",
            "seed_schedule_path": workspace_path(case["seed_schedule_path"]),
            "seed_schedule_emitted_macro_particles": emitted_rows,
            "seed_schedule_remaining_macro_particles": remaining_rows,
            "step": int(case["step_count"]),
            "time_s": time_s,
            "injected_physical_electrons": float(
                final_particles["injected_weighted_electrons"]
            ),
            "weighted_high_energy_electrons_ge_1MeV": weighted_electrons,
            "macro_high_energy_electrons": int(macro_counts["electron_mps"]),
            "weighted_photons_ge_1keV": weighted_photons,
            "macro_photons": int(macro_counts["photon_mps"]),
            "weighted_electrons_crossed_acceleration_end": weighted_crossed,
            "macro_electrons_crossed_acceleration_end": macro_crossed,
            "interval_weighted_electron_flux_crossed_acceleration_end_m2_s": flux,
            "max_low_energy_density_m3": float(
                final_grid["max_low_energy_electron_density_m3"]
            ),
            "mean_acceleration_field_fraction": float(
                final_grid["mean_field_fraction"]
            ),
            "min_acceleration_field_fraction": float(final_grid["min_field_fraction"]),
            "fraction_acceleration_cells_below_50pct_field": float(
                np.mean(field_fraction < 0.5)
            ),
        },
    ]
    write_csv(case_dir / "time_series.csv", time_rows, TIME_SERIES_COLUMNS)

    z_values = z_centers(density.shape[1])
    density_rows: list[dict[str, Any]] = []
    field_rows: list[dict[str, Any]] = []
    for iz, z_m in enumerate(z_values):
        density_slice = density[:, iz]
        positive_slice = positive[:, iz]
        negative_slice = negative[:, iz]
        field_slice = field_fraction[:, iz]
        volume_slice = cell_volume[:, iz]
        volume_total = float(np.sum(volume_slice))
        density_rows.append(
            {
                "injection_rate_per_s": rate,
                "z_m": float(z_m),
                "max_low_energy_density_m3": float(np.max(density_slice)),
                "volume_mean_low_energy_density_m3": float(
                    np.sum(density_slice * volume_slice) / volume_total
                ),
                "max_positive_ion_density_m3": float(np.max(positive_slice)),
                "volume_mean_positive_ion_density_m3": float(
                    np.sum(positive_slice * volume_slice) / volume_total
                ),
                "max_negative_ion_density_m3": float(np.max(negative_slice)),
                "volume_mean_negative_ion_density_m3": float(
                    np.sum(negative_slice * volume_slice) / volume_total
                ),
                "volume_mean_net_low_energy_charge_density_m3": float(
                    np.sum((positive_slice - negative_slice - density_slice) * volume_slice)
                    / volume_total
                ),
                "mean_field_fraction": float(np.mean(field_slice)),
            }
        )
        field_rows.append(
            {
                "injection_rate_per_s": rate,
                "z_m": float(z_m),
                "min_field_fraction": float(np.min(field_slice)),
                "mean_field_fraction": float(np.mean(field_slice)),
            }
        )
    write_csv(case_dir / "density_profile.csv", density_rows, DENSITY_COLUMNS)
    write_csv(case_dir / "field_profile.csv", field_rows, FIELD_COLUMNS)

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
                int(macro_counts["positron_mps"]) if row["time_s"] else 0
            ),
        }
        for row in time_rows
    ]
    write_csv(case_dir / "macro_particle_counts.csv", macro_rows, MACRO_COUNT_COLUMNS)

    np.savez_compressed(
        case_dir / "low_energy_density_lt_1keV.npz",
        low_energy_electron_density_m3=density,
        positive_ion_density_m3=positive,
        negative_ion_density_m3=negative,
        conductivity_s_per_m=fields["conductivity_s_per_m"],
        field_fraction=field_fraction,
        z_m=z_values,
    )

    summary = {
        "status": "native_output_package_smoke_ready_not_final_run",
        "scope": "native_output_package_smoke_only_not_paper_promotion",
        "injection_rate_per_s": rate,
        "seed_source_mode": "schedule",
        "seed_schedule_path": workspace_path(case["seed_schedule_path"]),
        "seed_schedule_row_count": expected_rows,
        "seed_schedule_emitted_macro_particles": emitted_rows,
        "seed_schedule_remaining_macro_particles": remaining_rows,
        "seed_schedule_expected_physical_electrons": expected_weight,
        "injected_physical_electrons": float(
            final_particles["injected_weighted_electrons"]
        ),
        "seed_weight": seed_weight,
        "low_energy_cutoff_eV": 1000.0,
        "weighted_high_energy_electrons_ge_1MeV": weighted_electrons,
        "macro_high_energy_electrons": int(macro_counts["electron_mps"]),
        "weighted_photons_ge_1keV": weighted_photons,
        "macro_photons": int(macro_counts["photon_mps"]),
        "electron_mean_energy_eV_weighted": electron_mean_energy,
        "electron_mean_mu_z_weighted": electron_mean_mu_z,
        "photon_mean_energy_eV_weighted": photon_mean_energy,
        "photon_mean_mu_z_weighted": photon_mean_mu_z,
        "positron_mean_energy_eV_weighted": positron_mean_energy,
        "weighted_positrons_total": float(final_particles["weighted_positrons"]),
        "active_positron_macro_particles": int(macro_counts["positron_mps"]),
        "max_low_energy_density_m3": float(
            final_grid["max_low_energy_electron_density_m3"]
        ),
        "mean_acceleration_field_fraction": float(final_grid["mean_field_fraction"]),
        "min_acceleration_field_fraction": float(final_grid["min_field_fraction"]),
        "fraction_acceleration_cells_below_50pct_field": float(
            np.mean(field_fraction < 0.5)
        ),
        "weighted_electrons_crossed_acceleration_end": weighted_crossed,
        "macro_electrons_crossed_acceleration_end": macro_crossed,
        "interval_weighted_electron_flux_crossed_acceleration_end_m2_s": flux,
        "active_electron_macro_particles": int(macro_counts["electron_mps"]),
        "active_photon_macro_particles": int(macro_counts["photon_mps"]),
        "final_run_validated": False,
    }
    (case_dir / "summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    field_collapse = {
        "mean_acceleration_field_fraction": summary[
            "mean_acceleration_field_fraction"
        ],
        "min_acceleration_field_fraction": summary["min_acceleration_field_fraction"],
        "fraction_acceleration_cells_below_50pct_field": summary[
            "fraction_acceleration_cells_below_50pct_field"
        ],
        "time_mean_field_below_50pct_s": None,
        "time_max_low_energy_density_ge_1e14_s": None,
    }
    (case_dir / "field_collapse_metrics.json").write_text(
        json.dumps(field_collapse, indent=2) + "\n", encoding="utf-8"
    )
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
    return {
        "case_id": case_id,
        "status": (
            "native_output_package_smoke_ready_not_final_run"
            if not summary_missing and not collapse_missing and remaining_rows == 0
            else "native_output_package_smoke_failed"
        ),
        "scope": "native_output_package_smoke_only_not_paper_promotion",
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
        "weighted_electron_count": weighted_electrons,
        "weighted_photon_count": weighted_photons,
        "macro_electron_count": int(macro_counts["electron_mps"]),
        "macro_photon_count": int(macro_counts["photon_mps"]),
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
        }
        for case in cases
    ]
    write_csv(path, rows, list(rows[0].keys()))


def write_readme(path: Path, summary: dict[str, Any]) -> None:
    lines = [
        "# Gourbin 2024 Native Output Package Smoke",
        "",
        "Generated by `scripts/gourbin_native_output_package_smoke.py`.",
        "",
        "This packages native macro-state smoke data into the seven output files",
        "expected from final paper-run directories. It is a schema/artifact smoke",
        "only and is not a final solver run or paper-run promotion.",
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
        "--macro-state-summary",
        type=Path,
        default=DEFAULT_MACRO_STATE_SUMMARY,
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    macro_summary = load_json(args.macro_state_summary)
    cases = [package_case(case, args.output_dir) for case in macro_summary.get("cases", [])]
    ready_case_count = sum(
        1
        for case in cases
        if case["status"] == "native_output_package_smoke_ready_not_final_run"
    )
    validation_errors = [
        f"{case['case_id']}: {case['status']}"
        for case in cases
        if case["status"] != "native_output_package_smoke_ready_not_final_run"
    ]
    status = (
        "native_output_package_smoke_ready_not_executable_final_runs"
        if len(cases) == 9 and ready_case_count == 9 and not validation_errors
        else "native_output_package_smoke_failed"
    )
    summary = {
        "description": "Native macro-state output package smoke for Gourbin final-run artifact shapes.",
        "generated_by": "scripts/gourbin_native_output_package_smoke.py",
        "status": status,
        "scope": "native_output_package_smoke_only_not_executable_final_solver_not_paper_promotion",
        "macro_state_summary_path": workspace_path(args.macro_state_summary),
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
        "final_run_validated": False,
        "cases": cases,
    }
    summary_path = args.output_dir / "native_output_package_smoke_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    write_cases_csv(args.output_dir / "native_output_package_smoke_cases.csv", cases)
    write_readme(args.output_dir / "README.md", summary)
    print(
        "Wrote native output package smoke; "
        f"status={status} cases={len(cases)} ready={ready_case_count} "
        f"validation_errors={len(validation_errors)}"
    )
    if validation_errors:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
