"""Package paper-geometry grid-coupling smoke data into final-run output shapes.

This script is a RAM-light artifact-contract smoke, not a final paper run. It
reads ``scripts/gourbin_pywarpx_native_paper_geometry_grid_coupling_smoke.py``
outputs and writes the seven files that a final Gourbin paper-run directory
must eventually provide:

* time_series.csv
* density_profile.csv
* field_profile.csv
* summary.json
* field_collapse_metrics.json
* macro_particle_counts.csv
* low_energy_density_lt_1keV.npz

Unlike the aggregate output-package smokes, the spatial profiles here are
projected from coarse paper-geometry RZ grid arrays spanning the 1200 m by
3000 m domain. The package remains deliberately excluded from final promotion.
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
    load_npz,
    rate_from_case_id,
    write_csv,
)
from gourbin_pywarpx_final_driver import ROOT, load_json, workspace_path  # noqa: E402


DEFAULT_GRID_COUPLING_SUMMARY = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_native_paper_geometry_grid_coupling_smoke"
    / "native_paper_geometry_grid_coupling_summary.json"
)
DEFAULT_OUTPUT_DIR = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_native_paper_geometry_grid_output_package_smoke"
)
READY_CASE_STATUS = "native_paper_geometry_grid_output_package_smoke_ready_not_final_run"
FAILED_CASE_STATUS = "native_paper_geometry_grid_output_package_smoke_failed"
READY_SUMMARY_STATUS = (
    "native_paper_geometry_grid_output_package_smoke_ready_not_executable_final_runs"
)
FAILED_SUMMARY_STATUS = "native_paper_geometry_grid_output_package_smoke_failed"
CASE_SCOPE = "native_paper_geometry_grid_output_package_smoke_only_not_paper_promotion"
SUMMARY_SCOPE = (
    "native_paper_geometry_grid_output_package_smoke_only_not_executable_final_solver_not_paper_promotion"
)
SOURCE_READY_CASE_STATUS = "native_paper_geometry_grid_coupling_smoke_ready_not_final_run"
MAX_ACTIVE_ELECTRON_MACRO_PARTICLES = 10_000
MAX_ACTIVE_PHOTON_MACRO_PARTICLES = 10_000
PHOTON_REPRESENTATIVE_ENERGY_EV = 1.0e3


def write_json(path: Path, payload: dict[str, Any]) -> None:
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


def final_diagnostic(case: dict[str, Any]) -> dict[str, Any]:
    rows = case.get("diagnostic_rows", [])
    return rows[-1] if rows else {}


def field_fraction_grid(fields: dict[str, np.ndarray]) -> np.ndarray:
    initial = fields["initial_ez_v_per_m"]
    current = fields["ez_v_per_m"]
    return np.divide(
        current,
        initial,
        out=np.zeros_like(current, dtype=float),
        where=np.abs(initial) > 0.0,
    )


def volume_mean(values: np.ndarray, weights: np.ndarray) -> float:
    total = float(np.sum(weights))
    if total <= 0.0:
        return 0.0
    return float(np.sum(values * weights) / total)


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
    final_grid = case["final_grid_summary"]
    final_particles = case["final_weighted_particle_summary"]
    counts = case["active_macro_particle_scalar_counts"]
    final_diag = final_diagnostic(case)
    emitted_rows = int(case["schedule_rows_streamed"])
    expected_rows = int(case["expected_schedule_rows"])
    active_electrons = min(
        int(counts["electron_mps"]), MAX_ACTIVE_ELECTRON_MACRO_PARTICLES
    )
    active_photons = min(int(counts["photon_mps"]), MAX_ACTIVE_PHOTON_MACRO_PARTICLES)
    return {
        "injection_rate_per_s": rate,
        "seed_source_mode": "schedule",
        "seed_schedule_path": workspace_path(case["seed_schedule_path"]),
        "seed_schedule_emitted_macro_particles": emitted_rows,
        "seed_schedule_remaining_macro_particles": max(expected_rows - emitted_rows, 0),
        "step": int(case["step_count"]),
        "time_s": float(final_diag.get("time_s", 1.67e-6)),
        "injected_physical_electrons": float(
            final_particles["injected_weighted_electrons"]
        ),
        "weighted_high_energy_electrons_ge_1MeV": float(
            final_particles["weighted_high_energy_electrons_ge_1MeV"]
        ),
        "macro_high_energy_electrons": active_electrons,
        "weighted_photons_ge_1keV": float(
            final_particles["weighted_photons_ge_1keV"]
        ),
        "macro_photons": active_photons,
        "weighted_electrons_crossed_acceleration_end": 0.0,
        "macro_electrons_crossed_acceleration_end": 0,
        "interval_weighted_electron_flux_crossed_acceleration_end_m2_s": 0.0,
        "max_low_energy_density_m3": float(
            final_grid["max_low_energy_electron_density_m3"]
        ),
        "mean_acceleration_field_fraction": float(
            final_grid["mean_acceleration_field_fraction"]
        ),
        "min_acceleration_field_fraction": float(
            final_grid["min_acceleration_field_fraction"]
        ),
        "fraction_acceleration_cells_below_50pct_field": float(
            final_grid["fraction_acceleration_cells_below_50pct_field"]
        ),
    }


def write_profiles(
    case_dir: Path,
    case: dict[str, Any],
    fields: dict[str, np.ndarray],
    rate: float,
) -> dict[str, Any]:
    density = fields["low_energy_electron_density_m3"]
    positive = fields["positive_ion_density_m3"]
    negative = fields["negative_ion_density_m3"]
    cell_volume = fields["cell_volume_m3"]
    z_values = fields["z_centers_m"]
    fraction = field_fraction_grid(fields)
    density_rows: list[dict[str, Any]] = []
    field_rows: list[dict[str, Any]] = []
    for iz, z_m in enumerate(z_values):
        density_slice = density[:, iz]
        positive_slice = positive[:, iz]
        negative_slice = negative[:, iz]
        volume_slice = cell_volume[:, iz]
        field_slice = fraction[:, iz]
        density_rows.append(
            {
                "injection_rate_per_s": rate,
                "z_m": float(z_m),
                "max_low_energy_density_m3": float(np.max(density_slice)),
                "volume_mean_low_energy_density_m3": volume_mean(
                    density_slice, volume_slice
                ),
                "max_positive_ion_density_m3": float(np.max(positive_slice)),
                "volume_mean_positive_ion_density_m3": volume_mean(
                    positive_slice, volume_slice
                ),
                "max_negative_ion_density_m3": float(np.max(negative_slice)),
                "volume_mean_negative_ion_density_m3": volume_mean(
                    negative_slice, volume_slice
                ),
                "volume_mean_net_low_energy_charge_density_m3": volume_mean(
                    positive_slice - negative_slice - density_slice, volume_slice
                ),
                "mean_field_fraction": volume_mean(field_slice, volume_slice),
            }
        )
        field_rows.append(
            {
                "injection_rate_per_s": rate,
                "z_m": float(z_m),
                "min_field_fraction": float(np.min(field_slice)),
                "mean_field_fraction": volume_mean(field_slice, volume_slice),
            }
        )
    write_csv(case_dir / "density_profile.csv", density_rows, DENSITY_COLUMNS)
    write_csv(case_dir / "field_profile.csv", field_rows, FIELD_COLUMNS)
    np.savez_compressed(
        case_dir / "low_energy_density_lt_1keV.npz",
        r_centers_m=fields["r_centers_m"],
        z_centers_m=z_values,
        cell_volume_m3=cell_volume,
        source_mask=fields["source_mask"],
        acceleration_mask=fields["acceleration_mask"],
        zero_field_mask=fields["zero_field_mask"],
        initial_ez_v_per_m=fields["initial_ez_v_per_m"],
        ez_v_per_m=fields["ez_v_per_m"],
        field_fraction=fraction,
        low_energy_electron_density_m3=density,
        positive_ion_density_m3=positive,
        negative_ion_density_m3=negative,
        conductivity_s_per_m=fields["conductivity_s_per_m"],
        paper_geometry_grid_projection=np.array([1], dtype=np.int8),
        aggregate_projection_only=np.array([0], dtype=np.int8),
    )
    final_grid = case["final_grid_summary"]
    return {
        "max_low_energy_density_m3": float(
            final_grid["max_low_energy_electron_density_m3"]
        ),
        "mean_acceleration_field_fraction": float(
            final_grid["mean_acceleration_field_fraction"]
        ),
        "min_acceleration_field_fraction": float(
            final_grid["min_acceleration_field_fraction"]
        ),
        "fraction_acceleration_cells_below_50pct_field": float(
            final_grid["fraction_acceleration_cells_below_50pct_field"]
        ),
        "max_zero_region_abs_field_v_per_m": float(
            final_grid["max_zero_region_abs_field_v_per_m"]
        ),
        "paper_domain_z_min_m": float(np.min(z_values)),
        "paper_domain_z_max_m": float(np.max(z_values)),
        "rz_cell_count": int(np.size(density)),
    }


def write_macro_counts(
    case_dir: Path,
    rows: list[dict[str, Any]],
    final_counts: dict[str, Any],
) -> None:
    final_active_electrons = min(
        int(final_counts["electron_mps"]), MAX_ACTIVE_ELECTRON_MACRO_PARTICLES
    )
    final_active_photons = min(
        int(final_counts["photon_mps"]), MAX_ACTIVE_PHOTON_MACRO_PARTICLES
    )
    macro_rows = [
        {
            "injection_rate_per_s": row["injection_rate_per_s"],
            "time_s": row["time_s"],
            "macro_high_energy_electrons": row["macro_high_energy_electrons"],
            "macro_high_energy_electrons_ge_1MeV": row[
                "macro_high_energy_electrons"
            ],
            "active_electron_macro_particles": (
                final_active_electrons if row["time_s"] else 0
            ),
            "macro_photons": row["macro_photons"],
            "macro_photons_ge_1keV": row["macro_photons"],
            "active_photon_macro_particles": (
                final_active_photons if row["time_s"] else 0
            ),
            "macro_electrons_crossed_acceleration_end": row[
                "macro_electrons_crossed_acceleration_end"
            ],
            "active_positron_macro_particles": (
                int(final_counts["positron_mps"]) if row["time_s"] else 0
            ),
        }
        for row in rows
    ]
    write_csv(case_dir / "macro_particle_counts.csv", macro_rows, MACRO_COUNT_COLUMNS)


def package_case(case: dict[str, Any], output_dir: Path) -> dict[str, Any]:
    case_id = str(case["case_id"])
    rate = rate_from_case_id(case_id)
    case_dir = output_dir / "cases" / case_id
    case_dir.mkdir(parents=True, exist_ok=True)

    fields = load_npz(str(case["grid_fields_npz_path"]))
    final_grid = case["final_grid_summary"]
    final_particles = case["final_weighted_particle_summary"]
    counts = case["active_macro_particle_scalar_counts"]
    active_electrons = min(
        int(counts["electron_mps"]), MAX_ACTIVE_ELECTRON_MACRO_PARTICLES
    )
    active_photons = min(int(counts["photon_mps"]), MAX_ACTIVE_PHOTON_MACRO_PARTICLES)
    expected_rows = int(case["expected_schedule_rows"])
    emitted_rows = int(case["schedule_rows_streamed"])
    expected_weight = float(case["expected_represented_weight"])
    remaining_rows = max(expected_rows - emitted_rows, 0)
    seed_weight = expected_weight / float(expected_rows)

    time_rows = [
        initial_time_row(
            rate=rate,
            seed_schedule_path=str(case["seed_schedule_path"]),
            expected_rows=expected_rows,
        ),
        final_time_row(case, rate),
    ]
    write_csv(case_dir / "time_series.csv", time_rows, TIME_SERIES_COLUMNS)
    profile_summary = write_profiles(case_dir, case, fields, rate)
    write_macro_counts(case_dir, time_rows, counts)

    summary = {
        "status": READY_CASE_STATUS,
        "scope": CASE_SCOPE,
        "source_smoke": "native_paper_geometry_grid_coupling_smoke",
        "paper_geometry_grid_projection": True,
        "aggregate_projection_only": False,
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
        "weighted_high_energy_electrons_ge_1MeV": float(
            final_particles["weighted_high_energy_electrons_ge_1MeV"]
        ),
        "macro_high_energy_electrons": active_electrons,
        "weighted_photons_ge_1keV": float(final_particles["weighted_photons_ge_1keV"]),
        "macro_photons": active_photons,
        "electron_mean_energy_eV_weighted": None,
        "electron_mean_mu_z_weighted": None,
        "photon_mean_energy_eV_weighted": PHOTON_REPRESENTATIVE_ENERGY_EV,
        "photon_mean_mu_z_weighted": None,
        "photon_energy_diagnostic": (
            "paper-geometry grid-coupling smoke lower-bound representative "
            "energy for >=1 keV weighted photon diagnostics"
        ),
        "positron_mean_energy_eV_weighted": None,
        "weighted_positrons_total": float(final_particles["weighted_positrons"]),
        "active_positron_macro_particles": int(counts["positron_mps"]),
        "max_low_energy_density_m3": profile_summary["max_low_energy_density_m3"],
        "max_positive_ion_density_m3": float(final_grid["max_positive_ion_density_m3"]),
        "max_negative_ion_density_m3": float(final_grid["max_negative_ion_density_m3"]),
        "max_conductivity_s_per_m": float(final_grid["max_conductivity_s_per_m"]),
        "mean_acceleration_field_fraction": profile_summary[
            "mean_acceleration_field_fraction"
        ],
        "min_acceleration_field_fraction": profile_summary[
            "min_acceleration_field_fraction"
        ],
        "fraction_acceleration_cells_below_50pct_field": profile_summary[
            "fraction_acceleration_cells_below_50pct_field"
        ],
        "max_zero_region_abs_field_v_per_m": profile_summary[
            "max_zero_region_abs_field_v_per_m"
        ],
        "weighted_electrons_crossed_acceleration_end": 0.0,
        "macro_electrons_crossed_acceleration_end": 0,
        "interval_weighted_electron_flux_crossed_acceleration_end_m2_s": 0.0,
        "active_electron_macro_particles": active_electrons,
        "active_photon_macro_particles": active_photons,
        "raw_scalar_electron_macro_counter_before_capping": int(counts["electron_mps"]),
        "raw_scalar_photon_macro_counter_before_capping": int(counts["photon_mps"]),
        "active_macro_particle_cap_policy": {
            "electron_macro_particles": MAX_ACTIVE_ELECTRON_MACRO_PARTICLES,
            "photon_macro_particles": MAX_ACTIVE_PHOTON_MACRO_PARTICLES,
        },
        "macro_particle_count_capping": (
            "scalar callback counters are merged to the local active macro-particle "
            "cap in this output package; weighted physical counts are unchanged"
        ),
        "paper_domain_z_min_m": profile_summary["paper_domain_z_min_m"],
        "paper_domain_z_max_m": profile_summary["paper_domain_z_max_m"],
        "rz_cell_count": profile_summary["rz_cell_count"],
        "source_grid_fields_npz_path": workspace_path(case["grid_fields_npz_path"]),
        "zero_field_preserved": case.get("zero_field_preserved"),
        "source_case_status": case.get("status"),
        "scalar_placeholder_counters_are_not_allocated_particles": case.get(
            "scalar_placeholder_counters_are_not_allocated_particles"
        ),
        "final_run_validated": False,
    }
    write_json(case_dir / "summary.json", summary)

    final_diag = final_diagnostic(case)
    time_s = float(final_diag.get("time_s", 1.67e-6))
    field_collapse = {
        "mean_acceleration_field_fraction": summary[
            "mean_acceleration_field_fraction"
        ],
        "min_acceleration_field_fraction": summary["min_acceleration_field_fraction"],
        "fraction_acceleration_cells_below_50pct_field": summary[
            "fraction_acceleration_cells_below_50pct_field"
        ],
        "time_mean_field_below_50pct_s": (
            time_s if summary["mean_acceleration_field_fraction"] < 0.5 else None
        ),
        "time_max_low_energy_density_ge_1e14_s": (
            time_s if summary["max_low_energy_density_m3"] >= 1.0e14 else None
        ),
        "max_zero_region_abs_field_v_per_m": summary[
            "max_zero_region_abs_field_v_per_m"
        ],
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
    files_present = all((case_dir / name).exists() for name in files)
    ready = (
        not summary_missing
        and not collapse_missing
        and files_present
        and remaining_rows == 0
        and case.get("status") == SOURCE_READY_CASE_STATUS
        and case.get("zero_field_preserved") is True
        and case.get("final_run_validated") is False
        and summary["paper_geometry_grid_projection"] is True
        and summary["aggregate_projection_only"] is False
    )
    status = READY_CASE_STATUS if ready else FAILED_CASE_STATUS
    if status != summary["status"]:
        summary["status"] = status
        write_json(case_dir / "summary.json", summary)
    return {
        "case_id": case_id,
        "status": status,
        "scope": CASE_SCOPE,
        "package_dir": workspace_path(case_dir),
        "required_files": {name: workspace_path(case_dir / name) for name in files},
        "required_file_count": len(files),
        "required_files_present": files_present,
        "summary_missing_keys": summary_missing,
        "field_collapse_missing_keys": collapse_missing,
        "seed_schedule_rows_streamed": emitted_rows,
        "seed_schedule_remaining_macro_particles": remaining_rows,
        "weighted_electron_count": summary["weighted_high_energy_electrons_ge_1MeV"],
        "weighted_photon_count": summary["weighted_photons_ge_1keV"],
        "macro_electron_count": active_electrons,
        "macro_photon_count": active_photons,
        "raw_scalar_electron_macro_counter_before_capping": int(counts["electron_mps"]),
        "raw_scalar_photon_macro_counter_before_capping": int(counts["photon_mps"]),
        "source_case_status": case.get("status"),
        "paper_geometry_grid_projection": True,
        "aggregate_projection_only": False,
        "zero_field_preserved": case.get("zero_field_preserved"),
        "max_zero_region_abs_field_v_per_m": summary[
            "max_zero_region_abs_field_v_per_m"
        ],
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
            "paper_geometry_grid_projection": case["paper_geometry_grid_projection"],
            "aggregate_projection_only": case["aggregate_projection_only"],
            "zero_field_preserved": case["zero_field_preserved"],
        }
        for case in cases
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def write_readme(path: Path, summary: dict[str, Any]) -> None:
    lines = [
        "# Gourbin 2024 Native Paper-Geometry Grid Output Package Smoke",
        "",
        "Generated by `scripts/gourbin_native_paper_geometry_grid_output_package_smoke.py`.",
        "",
        "This packages coarse paper-geometry grid-coupling smoke data into the",
        "seven validator-style output files expected from final paper-run",
        "directories. It uses paper-domain RZ grid arrays, but it is not a final",
        "WarpX paper-resolution run and not a paper-run promotion.",
        "",
        f"- Status: `{summary['status']}`.",
        f"- Case count: `{summary['case_count']}`.",
        f"- Ready cases: `{summary['ready_case_count']}`.",
        f"- Required files per case: `{summary['required_files_per_case']}`.",
        f"- Paper-geometry grid projection: `{summary['paper_geometry_grid_projection']}`.",
        f"- Aggregate projection only: `{summary['aggregate_projection_only']}`.",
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
        "--paper-geometry-grid-coupling-summary",
        type=Path,
        default=DEFAULT_GRID_COUPLING_SUMMARY,
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    grid_summary = load_json(args.paper_geometry_grid_coupling_summary)
    cases = [
        package_case(case, args.output_dir)
        for case in grid_summary.get("cases", [])
    ]
    ready_case_count = sum(1 for case in cases if case["status"] == READY_CASE_STATUS)
    validation_errors = [
        f"{case['case_id']}: {case['status']}"
        for case in cases
        if case["status"] != READY_CASE_STATUS
    ]
    status = (
        READY_SUMMARY_STATUS
        if len(cases) == 9 and ready_case_count == 9 and not validation_errors
        else FAILED_SUMMARY_STATUS
    )
    summary = {
        "description": "Native paper-geometry grid output package smoke for Gourbin final-run artifact shapes.",
        "generated_by": "scripts/gourbin_native_paper_geometry_grid_output_package_smoke.py",
        "status": status,
        "scope": SUMMARY_SCOPE,
        "paper_geometry_grid_coupling_summary_path": workspace_path(
            args.paper_geometry_grid_coupling_summary
        ),
        "source_smoke": "native_paper_geometry_grid_coupling_smoke",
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
        "paper_geometry_grid_projection": True,
        "aggregate_projection_only": False,
        "final_run_validated": False,
        "cases": cases,
    }
    summary_path = args.output_dir / "native_paper_geometry_grid_output_package_smoke_summary.json"
    write_json(summary_path, summary)
    write_cases_csv(
        args.output_dir / "native_paper_geometry_grid_output_package_smoke_cases.csv",
        cases,
    )
    write_readme(args.output_dir / "README.md", summary)
    print(
        "Wrote native paper-geometry grid output-package smoke; "
        f"status={status} cases={len(cases)} ready={ready_case_count}"
    )
    if validation_errors:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
