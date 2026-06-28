"""Validate final Gourbin 2024 paper-run outputs.

This validator is deliberately stricter than the manifest scaffold.  It does
not promote any run by itself; it inspects each manifest entry, checks concrete
files and required diagnostic columns, and writes actionable failure reasons.
"""

from __future__ import annotations

import argparse
import ast
import csv
import json
import math
import struct
import zipfile
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_MANIFEST = ROOT / "runs_gourbin_2024" / "run_manifest.json"
DEFAULT_OUTPUT_DIR = ROOT / "runs_gourbin_2024"
DEFAULT_RESEARCH_SOLVER_REQUIREMENTS = (
    ROOT / "runs_gourbin_2024" / "research_solver_requirements.json"
)
DEFAULT_FINAL_SOLVER_PROVENANCE_VALIDATION = (
    ROOT / "runs_gourbin_2024" / "final_solver_provenance_validation.json"
)
DEFAULT_TARGETS_JSON = ROOT / "data" / "gourbin_2024" / "figure_targets.json"
DEFAULT_ANALYTIC_JSON = ROOT / "results" / "gourbin_2024" / "analytic_summary.json"
DEFAULT_SCAN_SUMMARY = ROOT / "runs_gourbin_2024" / "scan_summary.csv"
DEFAULT_CONVERGENCE_SUMMARY = (
    ROOT
    / "results"
    / "gourbin_2024"
    / "convergence_summary.csv"
)

TIME_SERIES_COLUMNS = {
    "injection_rate_per_s",
    "seed_source_mode",
    "seed_schedule_path",
    "seed_schedule_emitted_macro_particles",
    "seed_schedule_remaining_macro_particles",
    "time_s",
    "injected_physical_electrons",
    "weighted_high_energy_electrons_ge_1MeV",
    "macro_high_energy_electrons",
    "macro_high_energy_electrons_ge_1MeV",
    "weighted_electrons_total",
    "active_electron_macro_particles",
    "weighted_photons_ge_1keV",
    "macro_photons",
    "macro_photons_ge_1keV",
    "weighted_photons_total",
    "active_photon_macro_particles",
    "weighted_electrons_crossed_acceleration_end",
    "macro_electrons_crossed_acceleration_end",
    "interval_weighted_electron_flux_crossed_acceleration_end_m2_s",
    "low_energy_cutoff_eV",
    "max_low_energy_density_m3",
    "mean_low_energy_density_m3",
    "max_positive_ion_density_m3",
    "mean_positive_ion_density_m3",
    "max_negative_ion_density_m3",
    "mean_negative_ion_density_m3",
    "mean_net_low_energy_charge_density_m3",
    "mean_acceleration_field_fraction",
    "min_acceleration_field_fraction",
    "fraction_acceleration_cells_below_50pct_field",
}

DENSITY_PROFILE_COLUMNS = {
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
}

FIELD_PROFILE_COLUMNS = {
    "injection_rate_per_s",
    "z_m",
    "min_field_fraction",
    "mean_field_fraction",
}

SUMMARY_KEYS = {
    "injection_rate_per_s",
    "seed_source_mode",
    "seed_schedule_path",
    "seed_schedule_row_count",
    "seed_schedule_emitted_macro_particles",
    "seed_schedule_remaining_macro_particles",
    "seed_schedule_expected_physical_electrons",
    "injected_physical_electrons",
    "weighted_high_energy_electrons_ge_1MeV",
    "macro_high_energy_electrons",
    "weighted_photons_ge_1keV",
    "macro_photons",
    "macro_high_energy_electrons_ge_1MeV",
    "macro_photons_ge_1keV",
    "active_electron_macro_particles",
    "active_photon_macro_particles",
    "low_energy_cutoff_eV",
    "max_low_energy_density_m3",
    "mean_low_energy_density_m3",
    "max_positive_ion_density_m3",
    "mean_positive_ion_density_m3",
    "max_negative_ion_density_m3",
    "mean_negative_ion_density_m3",
    "mean_net_low_energy_charge_density_m3",
    "mean_acceleration_field_fraction",
    "min_acceleration_field_fraction",
    "fraction_acceleration_cells_below_50pct_field",
}

FIELD_COLLAPSE_KEYS = {
    "mean_acceleration_field_fraction",
    "min_acceleration_field_fraction",
    "fraction_acceleration_cells_below_50pct_field",
    "fraction_acceleration_cells_below_10pct_field",
    "fraction_acceleration_cells_below_90pct_field",
    "time_mean_field_below_50pct_s",
    "time_max_low_energy_density_ge_1e14_s",
}

MACRO_PARTICLE_COUNTS_COLUMNS = {
    "injection_rate_per_s",
    "time_s",
    "macro_high_energy_electrons",
    "macro_high_energy_electrons_ge_1MeV",
    "active_electron_macro_particles",
    "macro_photons",
    "macro_photons_ge_1keV",
    "active_photon_macro_particles",
    "macro_electrons_crossed_acceleration_end",
}

LOW_ENERGY_NPZ_ARRAYS = {
    "low_energy_electron_density_m3",
    "positive_ion_density_m3",
    "negative_ion_density_m3",
    "conductivity_s_per_m",
    "field_fraction",
    "r_centers_m",
    "z_centers_m",
    "low_energy_cutoff_eV",
    "injection_rate_per_s",
}

FINAL_SOLVER_PROVENANCE_PASS_STATUS = "final_solver_provenance_validation_passed"
DISALLOWED_FINAL_SOLVER_LABEL_TOKENS = {
    "candidate",
    "not_final",
    "not final",
    "reduced",
    "ram_light",
    "smoke",
    "rehearsal",
}


def load_json(path: Path) -> dict[str, Any]:
    if not path.exists():
        return {}
    return json.loads(path.read_text(encoding="utf-8"))


def workspace_path(path: Path | str) -> str:
    item = Path(path)
    try:
        return str(item.resolve().relative_to(ROOT))
    except (OSError, ValueError):
        return str(path)


def resolve_workspace_path(path: str) -> Path:
    item = Path(path)
    if item.is_absolute():
        return item
    return ROOT / item


def csv_columns(path: Path) -> set[str]:
    if not path.exists():
        return set()
    with path.open("r", newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        return set(reader.fieldnames or [])


def json_keys(path: Path) -> set[str]:
    payload = load_json(path)
    return set(payload.keys()) if isinstance(payload, dict) else set()


def equivalent_workspace_paths(left: str | Path, right: str | Path) -> bool:
    return workspace_path(resolve_workspace_path(str(left))) == workspace_path(
        resolve_workspace_path(str(right))
    )


def numeric(value: str | None) -> Any:
    if value is None:
        return value
    try:
        if value.strip() == "":
            return value
        return float(value)
    except ValueError:
        return value


def load_csv_rows(path: Path) -> list[dict[str, Any]]:
    with path.open("r", newline="", encoding="utf-8") as handle:
        return [
            {key: numeric(value) for key, value in row.items()}
            for row in csv.DictReader(handle)
        ]


def as_float(value: Any, default: float = float("nan")) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def as_int(value: Any, default: int = -1) -> int:
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return default


def finite_between(value: Any, lower: float, upper: float) -> bool:
    number = as_float(value)
    return math.isfinite(number) and lower <= number <= upper


def npy_header_from_zip_member(handle: Any) -> dict[str, Any]:
    magic = handle.read(6)
    if magic != b"\x93NUMPY":
        raise ValueError("not a NumPy .npy member")
    major, minor = handle.read(2)
    if (major, minor) == (1, 0):
        header_len = struct.unpack("<H", handle.read(2))[0]
    elif (major, minor) in {(2, 0), (3, 0)}:
        header_len = struct.unpack("<I", handle.read(4))[0]
    else:
        raise ValueError(f"unsupported .npy version {major}.{minor}")
    header = handle.read(header_len)
    text = header.decode("latin1" if major < 3 else "utf-8").strip()
    return ast.literal_eval(text)


def npz_member_headers(path: Path) -> tuple[dict[str, dict[str, Any]], list[str]]:
    headers: dict[str, dict[str, Any]] = {}
    errors: list[str] = []
    try:
        with zipfile.ZipFile(path) as archive:
            for member in archive.namelist():
                if not member.endswith(".npy"):
                    continue
                array_name = Path(member).stem
                try:
                    with archive.open(member) as handle:
                        header = npy_header_from_zip_member(handle)
                except (OSError, ValueError, SyntaxError) as exc:
                    errors.append(f"low_energy_density_lt_1keV.npz:{array_name}_header_error:{exc}")
                    continue
                info = archive.getinfo(member)
                headers[array_name] = {
                    "shape": list(header.get("shape", ())),
                    "dtype": str(header.get("descr", "")),
                    "fortran_order": bool(header.get("fortran_order", False)),
                    "bytes": info.file_size,
                }
    except (OSError, zipfile.BadZipFile) as exc:
        errors.append(f"low_energy_density_lt_1keV.npz_unreadable:{exc}")
    return headers, errors


def positive_array_header(header: dict[str, Any]) -> bool:
    shape = header.get("shape", [])
    if not shape:
        return True
    return all(int(item) > 0 for item in shape)


def ratio(observed: float | None, target: float | None) -> float | None:
    if observed is None or target in (None, 0.0):
        return None
    return observed / target


def bool_status(condition: bool) -> str:
    return "pass" if condition else "fail"


def factor_status(observed: float, target: float, factor: float) -> str:
    value = ratio(observed, target)
    if value is None:
        return "missing"
    return bool_status(1.0 / factor <= value <= factor)


def log10_factor_error(observed: float, target: float) -> float:
    if observed <= 0.0 or target <= 0.0:
        return float("inf")
    return abs(math.log10(observed / target))


def nearest_row(rows: list[dict[str, Any]], column: str, target: float) -> dict[str, Any]:
    return min(rows, key=lambda row: abs(float(row[column]) - target))


def first_rate_exceeding(
    rows: list[dict[str, Any]], column: str, threshold: float
) -> float | None:
    for row in sorted(rows, key=lambda item: float(item["injection_rate_per_s"])):
        if float(row[column]) >= threshold:
            return float(row["injection_rate_per_s"])
    return None


def rate_dir_name(rate: float) -> str:
    return f"rate_{rate:.2e}".replace("+", "")


def log_slope(rows: list[dict[str, Any]], x_column: str, y_column: str) -> float:
    xs: list[float] = []
    ys: list[float] = []
    for row in rows:
        x_value = float(row[x_column])
        y_value = float(row[y_column])
        if x_value > 0.0 and y_value > 0.0:
            xs.append(math.log10(x_value))
            ys.append(math.log10(y_value))
    if len(xs) < 2:
        return float("nan")
    x_mean = sum(xs) / len(xs)
    y_mean = sum(ys) / len(ys)
    denominator = sum((x - x_mean) ** 2 for x in xs)
    if denominator == 0.0:
        return float("nan")
    return sum((x - x_mean) * (y - y_mean) for x, y in zip(xs, ys)) / denominator


def metric(
    metric_id: str,
    status: str,
    observed: Any,
    target: Any,
    detail: str,
    evidence: Path | str,
    ratio_to_target: Any = None,
) -> dict[str, Any]:
    return {
        "metric_id": metric_id,
        "status": status,
        "observed": observed,
        "target": target,
        "ratio_to_target": ratio_to_target,
        "detail": detail,
        "evidence": workspace_path(evidence),
    }


def failed_metric_ids(metrics: list[dict[str, Any]]) -> list[str]:
    return [
        str(item["metric_id"])
        for item in metrics
        if item.get("status") not in {"pass", "skipped"}
    ]


def compact_metric_ids(metrics: list[dict[str, Any]], limit: int = 6) -> str:
    ids = failed_metric_ids(metrics)
    if len(ids) <= limit:
        return ", ".join(ids)
    return ", ".join(ids[:limit]) + f", ... +{len(ids) - limit} more"


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        fieldnames = [
        "case_id",
        "injection_rate_per_s",
        "validation_status",
        "missing_file_count",
        "schema_error_count",
        "final_physics_evidence_ready",
        "final_physics_evidence_error_count",
        "final_solver_provenance_ready",
        "final_solver_provenance_issues",
        "failure_reasons",
    ]
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def required_file_map(run_dir: Path) -> dict[str, Path]:
    return {
        "time_series.csv": run_dir / "time_series.csv",
        "density_profile.csv": run_dir / "density_profile.csv",
        "field_profile.csv": run_dir / "field_profile.csv",
        "summary.json": run_dir / "summary.json",
        "field_collapse_metrics.json": run_dir / "field_collapse_metrics.json",
        "macro_particle_counts.csv": run_dir / "macro_particle_counts.csv",
        "low_energy_density_lt_1keV.npz": run_dir / "low_energy_density_lt_1keV.npz",
    }


def by_case(payload: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {
        str(item.get("case_id")): item
        for item in payload.get("cases", payload.get("runs", []))
        if item.get("case_id")
    }


def label_has_disallowed_final_token(run: dict[str, Any]) -> bool:
    label = f"{run.get('solver', '')} {run.get('physics_package', '')}".lower()
    return any(token in label for token in DISALLOWED_FINAL_SOLVER_LABEL_TOKENS)


def validate_research_solver_requirements(path: Path) -> dict[str, Any]:
    required_policy_flags = [
        "electron_records_are_macro_particles",
        "single_real_electron_records_disallowed",
        "all_counts_for_comparison_are_weighted_physical_counts",
        "high_energy_electron_diagnostics_are_weighted",
        "photon_diagnostics_are_weighted",
        "macro_particle_counts_reported_separately",
        "charge_current_and_density_deposition_use_weights",
        "field_quenching_uses_weighted_low_energy_density",
        "low_energy_electrons_are_grid_density_not_tracked_real_particles",
    ]
    if not path.exists():
        return {
            "path": workspace_path(path),
            "exists": False,
            "research_solver_ready": False,
            "solver_prerequisites_ready": False,
            "macro_particle_policy_ok": False,
            "legacy_cross_sections_disallowed_for_final": False,
            "status": "missing",
            "failure_reasons": ["research solver requirements ledger is missing"],
        }

    payload = load_json(path)
    policy = payload.get("macro_particle_policy", {})
    legacy = payload.get("legacy_table_policy", {})
    macro_policy_ok = (
        payload.get("macro_particle_policy_ok") is True
        and all(policy.get(key) is True for key in required_policy_flags)
        and int(policy.get("local_pilot_max_active_electron_macro_particles", 0) or 0)
        <= 10_000
        and int(policy.get("local_pilot_max_active_photon_macro_particles", 0) or 0)
        <= 10_000
    )
    legacy_disallowed = legacy.get("legacy_cross_sections_disallowed_for_final") is True
    research_solver_ready = payload.get("research_solver_ready") is True
    solver_prerequisites_ready = payload.get("solver_prerequisites_ready") is True
    reasons: list[str] = []
    if not solver_prerequisites_ready:
        reasons.append("solver prerequisites are not ready")
    if not macro_policy_ok:
        reasons.append("macro-particle electron policy is incomplete")
    if not legacy_disallowed:
        reasons.append("legacy cross_sections tables are not disallowed for final runs")
    return {
        "path": workspace_path(path),
        "exists": True,
        "research_solver_ready": research_solver_ready,
        "solver_prerequisites_ready": solver_prerequisites_ready,
        "macro_particle_policy_ok": macro_policy_ok,
        "legacy_cross_sections_disallowed_for_final": legacy_disallowed,
        "status": payload.get("status", "missing"),
        "readiness_summary": payload.get("readiness_summary", {}),
        "solver_prerequisite_summary": payload.get(
            "solver_prerequisite_summary", {}
        ),
        "blocking_gap_count": len(payload.get("blocking_gaps", [])),
        "solver_prerequisite_gap_count": len(
            payload.get("solver_prerequisite_gaps", [])
        ),
        "failure_reasons": reasons,
    }


def scan_target_metrics(
    scan_summary_path: Path,
    targets: dict[str, Any],
    analytic: dict[str, Any],
    output_dir: Path,
) -> list[dict[str, Any]]:
    if not scan_summary_path.exists():
        return [
            metric(
                "paper_target.scan_summary_available",
                "missing",
                "missing",
                "scan_summary.csv",
                "Final candidate scan summary is required before paper target comparisons.",
                scan_summary_path,
            )
        ]
    if not targets:
        return [
            metric(
                "paper_target.figure_targets_available",
                "missing",
                "missing",
                "data/gourbin_2024/figure_targets.json",
                "Extracted Gourbin figure targets are required before paper target comparisons.",
                DEFAULT_TARGETS_JSON,
            )
        ]
    if not analytic:
        return [
            metric(
                "paper_target.analytic_summary_available",
                "missing",
                "missing",
                "results/gourbin_2024/analytic_summary.json",
                "Analytic injected-count summary is required before paper target comparisons.",
                DEFAULT_ANALYTIC_JSON,
            )
        ]

    rows = load_csv_rows(scan_summary_path)
    if not rows:
        return [
            metric(
                "paper_target.scan_summary_nonempty",
                "missing",
                0,
                ">= 1 row",
                "Final candidate scan summary must contain the nine paper scan rates.",
                scan_summary_path,
            )
        ]

    rows_sorted = sorted(rows, key=lambda row: float(row["injection_rate_per_s"]))
    strongest = rows_sorted[-1]
    target_bands = targets.get("derived_bands", {})
    strongest_target_injected = float(
        analytic.get("strongest_case_injected_physical_electrons", 0.0)
    )
    near_strongest = nearest_row(
        rows_sorted, "injected_physical_electrons", strongest_target_injected
    )

    max_density = max(float(row["max_low_energy_density_m3"]) for row in rows_sorted)
    figure2_max_density = float(target_bands.get("figure2_max_density_m3", 0.0))
    transition_target = float(target_bands.get("first_rate_exceeding_1e14_per_s", 0.0))
    transition_observed = first_rate_exceeding(
        rows_sorted, "max_low_energy_density_m3", 1.0e14
    )
    transition_decades = (
        abs(math.log10(transition_observed / transition_target))
        if transition_observed is not None and transition_target > 0.0
        else None
    )

    figure4_electron_target = float(
        target_bands.get("figure4_electron_count_near_5e15_injected", 0.0)
    )
    figure4_photon_target = float(
        target_bands.get("figure4_photon_count_near_5e15_injected", 0.0)
    )
    final_electrons = float(near_strongest["weighted_high_energy_electrons_ge_1MeV"])
    final_photons = float(near_strongest["weighted_photons_ge_1keV"])

    high_rate_rows = [
        row for row in rows_sorted if float(row["injection_rate_per_s"]) >= 2.94e19
    ]
    high_electrons = [
        float(row["weighted_high_energy_electrons_ge_1MeV"]) for row in high_rate_rows
    ]
    high_photons = [float(row["weighted_photons_ge_1keV"]) for row in high_rate_rows]
    low_slope = log_slope(
        rows_sorted[:4],
        "injected_physical_electrons",
        "weighted_high_energy_electrons_ge_1MeV",
    )
    high_slope = log_slope(
        rows_sorted[-4:],
        "injected_physical_electrons",
        "weighted_high_energy_electrons_ge_1MeV",
    )

    macro_cap = float(analytic.get("max_seed_macro_particles", 10_000))
    max_electron_mps = max(float(row["macro_high_energy_electrons"]) for row in rows_sorted)
    max_photon_mps = max(float(row["macro_photons"]) for row in rows_sorted)

    output: list[dict[str, Any]] = [
        metric(
            "paper_target.figure2_max_density_factor2",
            factor_status(max_density, figure2_max_density, factor=2.0),
            max_density,
            figure2_max_density,
            "Maximum low-energy density should match extracted Figure 2 within a factor of 2.",
            scan_summary_path,
            ratio(max_density, figure2_max_density),
        ),
        metric(
            "paper_target.figure2_transition_rate_decade",
            bool_status(
                transition_observed is not None
                and transition_decades is not None
                and transition_decades <= 1.0
            ),
            transition_observed,
            transition_target,
            "First scan rate with max density >= 1e14 m^-3 should be within one injection decade.",
            scan_summary_path,
            transition_decades,
        ),
        metric(
            "paper_target.figure4_electron_count_factor2",
            factor_status(final_electrons, figure4_electron_target, factor=2.0),
            final_electrons,
            figure4_electron_target,
            "Final weighted >=1 MeV electron count near 5e15 injected should match Figure 4 within a factor of 2.",
            scan_summary_path,
            ratio(final_electrons, figure4_electron_target),
        ),
        metric(
            "paper_target.figure4_photon_count_factor2",
            factor_status(final_photons, figure4_photon_target, factor=2.0),
            final_photons,
            figure4_photon_target,
            "Final weighted >=1 keV photon count near 5e15 injected should match Figure 4 within a factor of 2.",
            scan_summary_path,
            ratio(final_photons, figure4_photon_target),
        ),
        metric(
            "paper_target.high_rate_electron_plateau_range",
            bool_status(
                bool(high_electrons)
                and min(high_electrons) >= 1.0e17
                and max(high_electrons) <= 1.0e18
            ),
            {
                "min": min(high_electrons) if high_electrons else None,
                "max": max(high_electrons) if high_electrons else None,
            },
            "1e17 to 1e18",
            "Highest-rate weighted electron counts should sit in the saturated plateau range.",
            scan_summary_path,
        ),
        metric(
            "paper_target.high_rate_photon_plateau_range",
            bool_status(
                bool(high_photons)
                and min(high_photons) >= 1.0e17
                and max(high_photons) <= 1.0e18
            ),
            {
                "min": min(high_photons) if high_photons else None,
                "max": max(high_photons) if high_photons else None,
            },
            "1e17 to 1e18",
            "Highest-rate weighted photon counts should sit in the saturated plateau range.",
            scan_summary_path,
        ),
        metric(
            "paper_target.figure4_branch_bending",
            bool_status(
                math.isfinite(low_slope)
                and math.isfinite(high_slope)
                and 0.7 <= low_slope <= 1.3
                and high_slope < low_slope - 0.25
            ),
            {"low_branch_log_slope": low_slope, "high_branch_log_slope": high_slope},
            "low slope about 1 and high slope substantially smaller",
            "Weighted final-count curve should be roughly linear at low injection and bend in the saturated branch.",
            scan_summary_path,
        ),
        metric(
            "paper_target.strongest_mean_field_quenched",
            bool_status(float(strongest["mean_acceleration_field_fraction"]) <= 0.1),
            float(strongest["mean_acceleration_field_fraction"]),
            "<= 0.1",
            "Strongest injection should leave the acceleration-zone mean field strongly collapsed.",
            scan_summary_path,
        ),
        metric(
            "paper_target.strongest_fraction_below_50pct_field",
            bool_status(
                float(strongest["fraction_acceleration_cells_below_50pct_field"])
                >= 0.9
            ),
            float(strongest["fraction_acceleration_cells_below_50pct_field"]),
            ">= 0.9",
            "Most acceleration-zone cells should fall below half field for the strongest injection.",
            scan_summary_path,
        ),
        metric(
            "paper_target.electron_macro_particle_cap",
            bool_status(max_electron_mps <= macro_cap),
            max_electron_mps,
            f"<= {macro_cap:g}",
            "Tracked electron macro-particle records must stay within the RAM cap.",
            scan_summary_path,
        ),
        metric(
            "paper_target.photon_macro_particle_cap",
            bool_status(max_photon_mps <= macro_cap),
            max_photon_mps,
            f"<= {macro_cap:g}",
            "Tracked photon macro-particle records must stay within the RAM cap.",
            scan_summary_path,
        ),
    ]

    output.extend(figure3_target_metrics(output_dir, targets))
    return output


def figure3_target_metrics(
    output_dir: Path,
    targets: dict[str, Any],
) -> list[dict[str, Any]]:
    figure3 = targets.get("figure3_time_series", {})
    if figure3.get("status") != "extracted":
        return [
            metric(
                "paper_target.figure3_time_series_targets_available",
                "missing",
                figure3.get("status", "missing"),
                "extracted Figure 3 curves",
                "Figure 3 targets are required before final time-series comparisons.",
                DEFAULT_TARGETS_JSON,
            )
        ]

    output: list[dict[str, Any]] = []
    quantities = [
        (
            "electron",
            "electron_curves",
            "weighted_high_energy_electrons_ge_1MeV",
            ">=1 MeV electron",
        ),
        (
            "photon",
            "photon_curves",
            "weighted_photons_ge_1keV",
            ">=1 keV photon",
        ),
    ]
    for short_name, curve_key, column, description in quantities:
        comparisons: list[dict[str, float]] = []
        missing_rates: list[float] = []
        for curve in figure3.get(curve_key, []):
            rate = float(curve["injection_rate_per_s"])
            time_series_path = output_dir / rate_dir_name(rate) / "time_series.csv"
            if not time_series_path.exists():
                missing_rates.append(rate)
                continue
            rows = load_csv_rows(time_series_path)
            if not rows or column not in rows[-1]:
                missing_rates.append(rate)
                continue
            observed_final = float(rows[-1][column])
            target_final = float(curve["final_count"])
            comparisons.append(
                {
                    "rate": rate,
                    "observed_final": observed_final,
                    "target_final": target_final,
                    "ratio": ratio(observed_final, target_final) or float("nan"),
                    "log10_error": log10_factor_error(observed_final, target_final),
                }
            )

        if missing_rates or not comparisons:
            output.append(
                metric(
                    f"paper_target.figure3_{short_name}_time_series_available",
                    "missing",
                    {"compared": len(comparisons), "missing_rates": missing_rates},
                    "9 per-rate time_series.csv files",
                    f"Final runs must expose per-rate {description} time-series outputs.",
                    output_dir,
                )
            )
            continue

        worst = max(comparisons, key=lambda item: item["log10_error"])
        output.append(
            metric(
                f"paper_target.figure3_{short_name}_final_endpoint_factor2_all_rates",
                bool_status(worst["log10_error"] <= math.log10(2.0)),
                {
                    "compared_rates": len(comparisons),
                    "worst_rate": worst["rate"],
                    "worst_observed": worst["observed_final"],
                    "worst_target": worst["target_final"],
                },
                "all Figure 3 final endpoints within factor 2",
                f"Final weighted {description} endpoints should match extracted Figure 3 curves across all injection rates.",
                output_dir,
                worst["log10_error"],
            )
        )

    return output


def convergence_metrics(path: Path) -> list[dict[str, Any]]:
    if not path.exists():
        return [
            metric(
                "convergence.available",
                "missing",
                "missing",
                "convergence_group_summary.csv",
                "Convergence summary is required before final paper-run promotion.",
                path,
            )
        ]

    rows = load_csv_rows(path)
    if not rows:
        return [
            metric(
                "convergence.nonempty",
                "missing",
                0,
                ">= 1 row",
                "Convergence summary must contain at least one perturbation group.",
                path,
            )
        ]

    worst_electron = max(
        float(row["weighted_high_energy_electrons_ge_1MeV_rel_to_baseline_max_abs_deviation"])
        for row in rows
    )
    worst_photon = max(
        float(row["weighted_photons_ge_1keV_rel_to_baseline_max_abs_deviation"])
        for row in rows
    )
    worst_density = max(
        float(row["max_low_energy_density_m3_rel_to_baseline_max_abs_deviation"])
        for row in rows
    )
    worst_field = max(
        float(row["mean_acceleration_field_fraction_rel_to_baseline_max_abs_deviation"])
        for row in rows
    )
    collapse_columns = [
        "time_mean_field_below_50pct_s_rel_to_baseline_max_abs_deviation",
        "time_fraction_cells_below_50pct_field_ge_90pct_s_rel_to_baseline_max_abs_deviation",
        "time_max_low_energy_density_ge_1e14_s_rel_to_baseline_max_abs_deviation",
    ]
    collapse_deviations = [
        float(row[column])
        for row in rows
        for column in collapse_columns
        if row.get(column) not in ("", None)
    ]
    collapse_compared = [
        column
        for column in collapse_columns
        if any(row.get(column) not in ("", None) for row in rows)
    ]

    output = [
        metric(
            "convergence.final_count_tolerance",
            bool_status(worst_electron <= 0.2 and worst_photon <= 0.2),
            {
                "electron_max_rel_deviation": worst_electron,
                "photon_max_rel_deviation": worst_photon,
            },
            "<= 0.2",
            "Paper-quality convergence requires weighted final counts stable within tolerance.",
            path,
        ),
        metric(
            "convergence.field_density_tolerance",
            bool_status(worst_density <= 0.2 and worst_field <= 0.2),
            {"density_max_rel_deviation": worst_density, "field_max_rel_deviation": worst_field},
            "<= 0.2",
            "Density and field-collapse state should be stable in convergence screens.",
            path,
        ),
    ]
    if collapse_deviations:
        output.append(
            metric(
                "convergence.field_collapse_time_tolerance",
                bool_status(max(collapse_deviations) <= 0.2),
                {
                    "collapse_time_max_rel_deviation": max(collapse_deviations),
                    "metrics_compared": collapse_compared,
                },
                "<= 0.2",
                "Paper-quality convergence requires field-collapse timing stable within tolerance.",
                path,
            )
        )
    else:
        output.append(
            metric(
                "convergence.field_collapse_time_tolerance",
                "missing",
                "missing",
                "collapse-time deviation columns",
                "Convergence summary must include field-collapse timing deviations.",
                path,
            )
        )
    return output


def validate_paper_promotion_gate(
    scan_summary_path: Path,
    targets_json_path: Path,
    analytic_json_path: Path,
    convergence_summary_path: Path,
) -> dict[str, Any]:
    targets = load_json(targets_json_path)
    analytic = load_json(analytic_json_path)
    target_metrics = scan_target_metrics(
        scan_summary_path, targets, analytic, scan_summary_path.parent
    )
    convergence = convergence_metrics(convergence_summary_path)
    target_failures = failed_metric_ids(target_metrics)
    convergence_failures = failed_metric_ids(convergence)
    return {
        "scan_summary_path": workspace_path(scan_summary_path),
        "targets_json_path": workspace_path(targets_json_path),
        "analytic_json_path": workspace_path(analytic_json_path),
        "convergence_summary_path": workspace_path(convergence_summary_path),
        "paper_target_gate_ready": not target_failures,
        "convergence_gate_ready": not convergence_failures,
        "target_metric_count": len(target_metrics),
        "target_failed_metric_ids": target_failures,
        "convergence_metric_count": len(convergence),
        "convergence_failed_metric_ids": convergence_failures,
        "target_metrics": target_metrics,
        "convergence_metrics": convergence,
        "failure_reasons": [
            reason
            for reason in [
                (
                    "paper target gate is not satisfied: "
                    + compact_metric_ids(target_metrics)
                    if target_failures
                    else ""
                ),
                (
                    "convergence gate is not satisfied: "
                    + compact_metric_ids(convergence)
                    if convergence_failures
                    else ""
                ),
            ]
            if reason
        ],
    }


def missing_columns(path: Path, required: set[str]) -> list[str]:
    return sorted(required - csv_columns(path))


def final_physics_evidence_errors(
    required_files: dict[str, Path],
    run: dict[str, Any],
) -> tuple[list[str], dict[str, Any]]:
    errors: list[str] = []
    observed: dict[str, Any] = {}

    summary_path = required_files["summary.json"]
    summary = load_json(summary_path) if summary_path.exists() else {}
    time_rows = (
        load_csv_rows(required_files["time_series.csv"])
        if required_files["time_series.csv"].exists()
        else []
    )
    macro_rows = (
        load_csv_rows(required_files["macro_particle_counts.csv"])
        if required_files["macro_particle_counts.csv"].exists()
        else []
    )
    collapse = (
        load_json(required_files["field_collapse_metrics.json"])
        if required_files["field_collapse_metrics.json"].exists()
        else {}
    )

    if summary:
        if not math.isclose(as_float(summary.get("low_energy_cutoff_eV")), 1000.0):
            errors.append("summary.json low_energy_cutoff_eV is not 1000 eV")
        for key in [
            "mean_acceleration_field_fraction",
            "min_acceleration_field_fraction",
            "fraction_acceleration_cells_below_50pct_field",
        ]:
            if not finite_between(summary.get(key), 0.0, 1.0):
                errors.append(f"summary.json {key} is not a finite fraction")
        active_cap = run.get("active_macro_particle_cap_policy", {})
        electron_cap = as_int(active_cap.get("electron_macro_particles"), 10_000)
        photon_cap = as_int(active_cap.get("photon_macro_particles"), 10_000)
        if as_int(summary.get("active_electron_macro_particles")) > electron_cap:
            errors.append("summary.json active electron macro-particle cap exceeded")
        if as_int(summary.get("active_photon_macro_particles")) > photon_cap:
            errors.append("summary.json active photon macro-particle cap exceeded")
        if as_float(summary.get("weighted_high_energy_electrons_ge_1MeV")) < as_float(
            summary.get("macro_high_energy_electrons_ge_1MeV")
        ):
            errors.append("summary.json weighted electron count is below macro count")
        if as_float(summary.get("weighted_photons_ge_1keV")) < as_float(
            summary.get("macro_photons_ge_1keV")
        ):
            errors.append("summary.json weighted photon count is below macro count")
        observed["summary_final_field_fraction"] = summary.get(
            "mean_acceleration_field_fraction"
        )
        observed["summary_max_low_energy_density_m3"] = summary.get(
            "max_low_energy_density_m3"
        )
        observed["summary_active_electron_macro_particles"] = summary.get(
            "active_electron_macro_particles"
        )
        observed["summary_active_photon_macro_particles"] = summary.get(
            "active_photon_macro_particles"
        )

    if time_rows:
        final_row = time_rows[-1]
        if summary and not math.isclose(
            as_float(final_row.get("weighted_high_energy_electrons_ge_1MeV")),
            as_float(summary.get("weighted_high_energy_electrons_ge_1MeV")),
            rel_tol=1.0e-9,
            abs_tol=1.0e-6,
        ):
            errors.append("time_series.csv final weighted electron count mismatches summary.json")
        if summary and not math.isclose(
            as_float(final_row.get("weighted_photons_ge_1keV")),
            as_float(summary.get("weighted_photons_ge_1keV")),
            rel_tol=1.0e-9,
            abs_tol=1.0e-6,
        ):
            errors.append("time_series.csv final weighted photon count mismatches summary.json")
        if summary and not math.isclose(
            as_float(final_row.get("max_low_energy_density_m3")),
            as_float(summary.get("max_low_energy_density_m3")),
            rel_tol=1.0e-9,
            abs_tol=1.0e-6,
        ):
            errors.append("time_series.csv final low-energy density mismatches summary.json")

    if macro_rows:
        macro_final = macro_rows[-1]
        if summary and as_int(macro_final.get("active_electron_macro_particles")) != as_int(
            summary.get("active_electron_macro_particles")
        ):
            errors.append(
                "macro_particle_counts.csv final active electron macro count mismatches summary.json"
            )
        if summary and as_int(macro_final.get("active_photon_macro_particles")) != as_int(
            summary.get("active_photon_macro_particles")
        ):
            errors.append(
                "macro_particle_counts.csv final active photon macro count mismatches summary.json"
            )

    if collapse:
        for key in [
            "mean_acceleration_field_fraction",
            "min_acceleration_field_fraction",
            "fraction_acceleration_cells_below_50pct_field",
        ]:
            if not finite_between(collapse.get(key), 0.0, 1.0):
                errors.append(f"field_collapse_metrics.json {key} is not a finite fraction")
        if summary and not math.isclose(
            as_float(collapse.get("mean_acceleration_field_fraction")),
            as_float(summary.get("mean_acceleration_field_fraction")),
            rel_tol=1.0e-9,
            abs_tol=1.0e-12,
        ):
            errors.append(
                "field_collapse_metrics.json mean field fraction mismatches summary.json"
            )

    npz_path = required_files["low_energy_density_lt_1keV.npz"]
    if npz_path.exists():
        headers, header_errors = npz_member_headers(npz_path)
        errors.extend(header_errors)
        missing_arrays = sorted(LOW_ENERGY_NPZ_ARRAYS - set(headers))
        if missing_arrays:
            errors.append(
                "low_energy_density_lt_1keV.npz missing arrays: "
                + ", ".join(missing_arrays)
            )
        for name in sorted(LOW_ENERGY_NPZ_ARRAYS.intersection(headers)):
            if not positive_array_header(headers[name]):
                errors.append(f"low_energy_density_lt_1keV.npz {name} has empty shape")
        observed["low_energy_density_npz_arrays"] = sorted(headers)
        observed["low_energy_density_npz_required_arrays"] = sorted(
            LOW_ENERGY_NPZ_ARRAYS
        )

    return errors, observed


def validate_run(
    run: dict[str, Any],
    research_solver_gate: dict[str, Any],
    promotion_gate: dict[str, Any],
    provenance_gate: dict[str, Any] | None = None,
    *,
    require_final_provenance: bool = True,
) -> dict[str, Any]:
    run_dir = resolve_workspace_path(str(run.get("run_dir", "")))
    required_files = required_file_map(run_dir)
    missing_files = [
        workspace_path(path) for path in required_files.values() if not path.exists()
    ]
    schema_errors: list[str] = []

    time_series = required_files["time_series.csv"]
    if time_series.exists():
        missing = missing_columns(time_series, TIME_SERIES_COLUMNS)
        if missing:
            schema_errors.append(f"time_series.csv missing columns: {', '.join(missing)}")

    density_profile = required_files["density_profile.csv"]
    if density_profile.exists():
        missing = missing_columns(density_profile, DENSITY_PROFILE_COLUMNS)
        if missing:
            schema_errors.append(
                f"density_profile.csv missing columns: {', '.join(missing)}"
            )

    field_profile = required_files["field_profile.csv"]
    if field_profile.exists():
        missing = missing_columns(field_profile, FIELD_PROFILE_COLUMNS)
        if missing:
            schema_errors.append(f"field_profile.csv missing columns: {', '.join(missing)}")

    summary_json = required_files["summary.json"]
    if summary_json.exists():
        missing = sorted(SUMMARY_KEYS - json_keys(summary_json))
        if missing:
            schema_errors.append(f"summary.json missing keys: {', '.join(missing)}")

    collapse_json = required_files["field_collapse_metrics.json"]
    if collapse_json.exists():
        missing = sorted(FIELD_COLLAPSE_KEYS - json_keys(collapse_json))
        if missing:
            schema_errors.append(
                f"field_collapse_metrics.json missing keys: {', '.join(missing)}"
            )

    macro_counts = required_files["macro_particle_counts.csv"]
    if macro_counts.exists():
        missing = missing_columns(macro_counts, MACRO_PARTICLE_COUNTS_COLUMNS)
        if missing:
            schema_errors.append(
                f"macro_particle_counts.csv missing columns: {', '.join(missing)}"
            )

    final_physics_errors, final_physics_observed = final_physics_evidence_errors(
        required_files,
        run,
    )

    failure_reasons: list[str] = []
    manifest_status = str(run.get("validation_status", "missing"))
    solver = str(run.get("solver", "missing"))
    physics_package = str(run.get("physics_package", "missing"))
    provenance_path_value = str(
        run.get("final_solver_provenance_path", run_dir / "final_solver_provenance.json")
    )
    provenance_path = resolve_workspace_path(provenance_path_value)
    provenance_gate = provenance_gate or {}
    provenance_by_case = by_case(provenance_gate)
    provenance_case = provenance_by_case.get(str(run.get("case_id")), {})
    provenance_issues = list(provenance_case.get("issues", []))
    certification_path_value = str(run.get("same_setup_certification_path", ""))
    certification_path = (
        resolve_workspace_path(certification_path_value)
        if certification_path_value
        else run_dir / "same_setup_certification.json"
    )
    certification = load_json(certification_path)
    certification_errors: list[str] = []
    if run.get("same_setup_certification_required", True) is not True:
        certification_errors.append("same-setup certification is not declared required")
    if not certification_path.exists():
        certification_errors.append("same-setup certification file is missing")
    else:
        if certification.get("case_id") not in {"", run.get("case_id")}:
            certification_errors.append(
                "same-setup certification case_id does not match manifest case"
            )
        if certification.get("geometry_and_source_setup_ok") is not True:
            certification_errors.append("geometry/source setup certification failed")
        if certification.get("self_quenching_assessment_ready") is not True:
            certification_errors.append("self-quenching setup certification failed")
        if certification.get("full_electron_photon_assessment_ready") is not True:
            certification_errors.append("full electron/photon setup certification failed")

    seed_schedule_errors: list[str] = []
    seed_schedule_output_errors: list[str] = []
    seed_manifest_path_value = str(run.get("seed_schedule_manifest_path", ""))
    seed_manifest_path = (
        resolve_workspace_path(seed_manifest_path_value)
        if seed_manifest_path_value
        else ROOT / "cases" / "gourbin_2024" / "seed_schedules" / "seed_schedule_manifest.json"
    )
    seed_schedule_path_value = str(run.get("seed_schedule_path", ""))
    seed_schedule_path = (
        resolve_workspace_path(seed_schedule_path_value)
        if seed_schedule_path_value
        else Path()
    )
    if run.get("seed_schedule_required", True) is not True:
        seed_schedule_errors.append("weighted seed schedule is not declared required")
    if not seed_manifest_path.exists():
        seed_schedule_errors.append("seed schedule manifest file is missing")
        seed_manifest = {}
    else:
        seed_manifest = load_json(seed_manifest_path)
    if not seed_schedule_path_value:
        seed_schedule_errors.append("seed schedule path is missing from manifest entry")
    elif not seed_schedule_path.exists():
        seed_schedule_errors.append("seed schedule file is missing")
    seed_case = {}
    for item in seed_manifest.get("cases", []):
        if item.get("case_id") == run.get("case_id"):
            seed_case = item
            break
    if not seed_case:
        seed_schedule_errors.append("seed schedule case is missing from manifest")
    else:
        if run.get("seed_schedule_case_id") not in {"", run.get("case_id")}:
            seed_schedule_errors.append("seed schedule case_id does not match run case")
        if seed_schedule_path_value and workspace_path(seed_schedule_path) != workspace_path(
            resolve_workspace_path(str(seed_case.get("schedule_path", "")))
        ):
            seed_schedule_errors.append("seed schedule path does not match schedule manifest")
        if int(seed_case.get("seed_macro_particles", 0) or 0) != int(
            run.get("expected_seed_macro_particles_at_final_time", 0) or 0
        ):
            seed_schedule_errors.append("seed macro-particle row count does not match case")
        if not math.isclose(
            float(seed_case.get("seed_macro_particle_weight", math.nan)),
            float(run.get("seed_macro_particle_weight", math.nan)),
            rel_tol=1.0e-6,
        ):
            seed_schedule_errors.append("seed macro-particle weight does not match case")
        if not math.isclose(
            float(seed_case.get("represented_physical_electrons", math.nan)),
            float(run.get("injected_physical_electrons_at_final_time", math.nan)),
            rel_tol=1.0e-12,
        ):
            seed_schedule_errors.append("seed schedule represented count does not match case")
        if float(seed_case.get("max_sampled_source_radius_m", math.inf)) > float(
            seed_case.get("source_radius_limit_m", 0.0) or 0.0
        ):
            seed_schedule_errors.append("seed schedule has particles outside source radius")
        if not math.isclose(
            float(seed_case.get("seed_energy_eV", math.nan)),
            1.0e6,
            rel_tol=5.0e-3,
        ):
            seed_schedule_errors.append("seed schedule energy is not 1 MeV")

    if summary_json.exists():
        summary = load_json(summary_json)
        if summary.get("seed_source_mode") != "schedule":
            seed_schedule_output_errors.append(
                "summary.json does not report schedule seed_source_mode"
            )
        summary_schedule_path = str(summary.get("seed_schedule_path", ""))
        if not summary_schedule_path:
            seed_schedule_output_errors.append(
                "summary.json seed_schedule_path is missing"
            )
        elif seed_schedule_path_value and not equivalent_workspace_paths(
            summary_schedule_path,
            seed_schedule_path,
        ):
            seed_schedule_output_errors.append(
                "summary.json seed_schedule_path does not match manifest"
            )
        expected_rows = int(seed_case.get("seed_macro_particles", 0) or 0)
        if expected_rows:
            if int(summary.get("seed_schedule_row_count", -1)) != expected_rows:
                seed_schedule_output_errors.append(
                    "summary.json seed_schedule_row_count does not match schedule"
                )
            if int(summary.get("seed_schedule_emitted_macro_particles", -1)) != expected_rows:
                seed_schedule_output_errors.append(
                    "summary.json did not emit all seed schedule rows"
                )
        if int(summary.get("seed_schedule_remaining_macro_particles", -1)) != 0:
            seed_schedule_output_errors.append(
                "summary.json reports unconsumed seed schedule rows"
            )
        expected_physical = float(seed_case.get("represented_physical_electrons", math.nan))
        summary_expected = float(
            summary.get("seed_schedule_expected_physical_electrons", math.nan)
        )
        if not math.isclose(summary_expected, expected_physical, rel_tol=1.0e-12):
            seed_schedule_output_errors.append(
                "summary.json represented seed count does not match schedule"
            )

    if time_series.exists():
        rows = load_csv_rows(time_series)
        if rows:
            modes = {str(row.get("seed_source_mode", "")) for row in rows}
            if modes != {"schedule"}:
                seed_schedule_output_errors.append(
                    "time_series.csv does not consistently report schedule seed_source_mode"
                )
            final_row = rows[-1]
            expected_rows = int(seed_case.get("seed_macro_particles", 0) or 0)
            if expected_rows and int(
                final_row.get("seed_schedule_emitted_macro_particles", -1)
            ) != expected_rows:
                seed_schedule_output_errors.append(
                    "time_series.csv final row did not emit all seed schedule rows"
                )
            if int(final_row.get("seed_schedule_remaining_macro_particles", -1)) != 0:
                seed_schedule_output_errors.append(
                    "time_series.csv final row reports unconsumed seed schedule rows"
                )
            final_schedule_path = str(final_row.get("seed_schedule_path", ""))
            if seed_schedule_path_value and not equivalent_workspace_paths(
                final_schedule_path,
                seed_schedule_path,
            ):
                seed_schedule_output_errors.append(
                    "time_series.csv seed_schedule_path does not match manifest"
                )

    if manifest_status != "passed":
        failure_reasons.append(f"manifest status is {manifest_status!r}, not 'passed'")
    if solver == "final_research_grade_solver_not_selected":
        failure_reasons.append("research-grade solver has not been selected")
    if require_final_provenance and label_has_disallowed_final_token(run):
        failure_reasons.append(
            "solver or physics package label contains a non-final token"
        )
    if research_solver_gate.get("solver_prerequisites_ready") is not True:
        failure_reasons.append("solver prerequisites are not ready")
    if (
        require_final_provenance
        and provenance_gate.get("status") != FINAL_SOLVER_PROVENANCE_PASS_STATUS
    ):
        failure_reasons.append(
            "final solver provenance validation has not passed"
        )
    if (
        require_final_provenance
        and provenance_case.get("final_solver_provenance_ready") is not True
    ):
        failure_reasons.append(
            "case final_solver_provenance.json is missing or not ready"
        )
    if require_final_provenance and not provenance_path.exists():
        failure_reasons.append("final_solver_provenance.json is missing")
    if require_final_provenance and provenance_issues:
        failure_reasons.append(
            "final solver provenance issues: " + ", ".join(provenance_issues[:4])
        )
    if promotion_gate.get("paper_target_gate_ready") is not True:
        failure_reasons.append(
            "paper target gate is not satisfied: "
            + ", ".join(promotion_gate.get("target_failed_metric_ids", [])[:6])
            + (
                f", ... +{len(promotion_gate.get('target_failed_metric_ids', [])) - 6} more"
                if len(promotion_gate.get("target_failed_metric_ids", [])) > 6
                else ""
            )
        )
    if promotion_gate.get("convergence_gate_ready") is not True:
        failure_reasons.append(
            "convergence gate is not satisfied: "
            + ", ".join(promotion_gate.get("convergence_failed_metric_ids", [])[:6])
        )
    if run.get("uses_weighted_macro_particle_electrons") is not True:
        failure_reasons.append("run does not declare weighted electron macro-particles")
    if run.get("uses_single_real_electron_records") is not False:
        failure_reasons.append("single real-electron particle records are not disallowed")
    if run.get("low_energy_electron_representation") != "grid_density_lt_1keV":
        failure_reasons.append("low-energy electrons are not represented as <1 keV grid density")
    if run.get("uses_legacy_mcc_tables") is True:
        failure_reasons.append("run uses legacy workflow-demonstrator MCC tables")
    if manifest_status == "passed" and run.get("uses_legacy_mcc_tables") is not False:
        failure_reasons.append("passed runs must explicitly declare no legacy MCC tables")
    failure_reasons.extend(certification_errors)
    failure_reasons.extend(seed_schedule_errors)
    failure_reasons.extend(seed_schedule_output_errors)
    if missing_files:
        failure_reasons.append(f"{len(missing_files)} required files are missing")
    if schema_errors:
        failure_reasons.extend(schema_errors)
    if manifest_status == "passed" and final_physics_errors:
        failure_reasons.extend(final_physics_errors)

    validation_status = "passed" if not failure_reasons else "failed"
    return {
        "case_id": run.get("case_id"),
        "injection_rate_per_s": run.get("injection_rate_per_s"),
        "run_dir": workspace_path(run_dir),
        "manifest_validation_status": manifest_status,
        "solver": solver,
        "physics_package": physics_package,
        "validation_status": validation_status,
        "final_solver_provenance_path": workspace_path(provenance_path),
        "final_solver_provenance_ready": provenance_case.get(
            "final_solver_provenance_ready", False
        ),
        "final_solver_provenance_issues": provenance_issues,
        "missing_files": missing_files,
        "schema_errors": schema_errors,
        "final_physics_evidence_errors": final_physics_errors,
        "final_physics_evidence_observed": final_physics_observed,
        "final_physics_evidence_ready": not final_physics_errors,
        "same_setup_certification_path": workspace_path(certification_path),
        "same_setup_certification_errors": certification_errors,
        "seed_schedule_manifest_path": workspace_path(seed_manifest_path),
        "seed_schedule_path": (
            workspace_path(seed_schedule_path) if seed_schedule_path_value else ""
        ),
        "seed_schedule_errors": seed_schedule_errors,
        "seed_schedule_output_errors": seed_schedule_output_errors,
        "failure_reasons": failure_reasons,
        "checked_files": {
            name: workspace_path(path) for name, path in required_files.items()
        },
    }


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Final Run Validation",
        "",
        "Generated by `scripts/validate_gourbin_final_runs.py`.",
        "",
        f"- Total runs checked: `{payload['run_count']}`.",
        f"- Validated runs: `{payload['validated_run_count']}`.",
        f"- Failed runs: `{payload['failed_run_count']}`.",
        f"- Research solver ready: `{payload['research_solver_requirements']['research_solver_ready']}`.",
        f"- Solver prerequisites ready: `{payload['research_solver_requirements']['solver_prerequisites_ready']}`.",
        f"- Macro-particle policy ready: `{payload['research_solver_requirements']['macro_particle_policy_ok']}`.",
        f"- Final-solver provenance validation: `{payload['final_solver_provenance_validation']['status']}`.",
        f"- Final-solver provenance-ready cases: `{payload['final_solver_provenance_validation']['final_solver_provenance_ready_count']}`.",
        f"- Final physics-evidence-ready cases: `{payload['final_physics_evidence_ready_count']}`.",
        f"- Paper target gate ready: `{payload['paper_promotion_gate']['paper_target_gate_ready']}`.",
        f"- Convergence gate ready: `{payload['paper_promotion_gate']['convergence_gate_ready']}`.",
        "",
    ]
    target_failures = payload["paper_promotion_gate"]["target_failed_metric_ids"]
    convergence_failures = payload["paper_promotion_gate"][
        "convergence_failed_metric_ids"
    ]
    if target_failures or convergence_failures:
        lines.extend(["## Promotion Gate Failures", ""])
        if target_failures:
            lines.append("Paper target metrics:")
            lines.extend(f"- `{item}`" for item in target_failures)
            lines.append("")
        if convergence_failures:
            lines.append("Convergence metrics:")
            lines.extend(f"- `{item}`" for item in convergence_failures)
            lines.append("")
    failures = [run for run in payload["runs"] if run["validation_status"] != "passed"]
    if failures:
        lines.extend(["## Failures", ""])
        for run in failures:
            reasons = "; ".join(run["failure_reasons"]) or "unknown"
            lines.append(f"- `{run['case_id']}`: {reasons}.")
        lines.append("")
    physics_gaps = [
        run for run in payload["runs"] if run["final_physics_evidence_errors"]
    ]
    if physics_gaps:
        lines.extend(["## Final Physics Evidence Gaps", ""])
        for run in physics_gaps:
            reasons = "; ".join(run["final_physics_evidence_errors"])
            lines.append(f"- `{run['case_id']}`: {reasons}.")
        lines.append("")
    lines.extend(
        [
            "## Required Time-Series Columns",
            "",
            ", ".join(f"`{name}`" for name in sorted(TIME_SERIES_COLUMNS)),
            "",
        ]
    )
    path.write_text("\n".join(lines), encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument(
        "--research-solver-requirements",
        type=Path,
        default=DEFAULT_RESEARCH_SOLVER_REQUIREMENTS,
    )
    parser.add_argument(
        "--final-solver-provenance-validation",
        type=Path,
        default=DEFAULT_FINAL_SOLVER_PROVENANCE_VALIDATION,
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--targets-json", type=Path, default=DEFAULT_TARGETS_JSON)
    parser.add_argument("--analytic-json", type=Path, default=DEFAULT_ANALYTIC_JSON)
    parser.add_argument("--scan-summary", type=Path, default=DEFAULT_SCAN_SUMMARY)
    parser.add_argument(
        "--convergence-summary", type=Path, default=DEFAULT_CONVERGENCE_SUMMARY
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    manifest = load_json(args.manifest)
    research_solver_gate = validate_research_solver_requirements(
        args.research_solver_requirements
    )
    provenance_gate = load_json(args.final_solver_provenance_validation)
    promotion_gate = validate_paper_promotion_gate(
        args.scan_summary,
        args.targets_json,
        args.analytic_json,
        args.convergence_summary,
    )
    runs = [
        validate_run(run, research_solver_gate, promotion_gate, provenance_gate)
        for run in manifest.get("runs", [])
    ]
    validated = [run for run in runs if run["validation_status"] == "passed"]
    failed = [run for run in runs if run["validation_status"] != "passed"]
    final_physics_ready = [
        run for run in runs if run["final_physics_evidence_ready"] is True
    ]
    payload = {
        "description": "Concrete validation report for Gourbin 2024 final paper runs.",
        "generated_by": "scripts/validate_gourbin_final_runs.py",
        "manifest_path": workspace_path(args.manifest),
        "research_solver_requirements": research_solver_gate,
        "final_solver_provenance_validation": {
            "path": workspace_path(args.final_solver_provenance_validation),
            "status": provenance_gate.get("status", "missing"),
            "case_count": provenance_gate.get("case_count", 0),
            "final_solver_provenance_ready_count": provenance_gate.get(
                "final_solver_provenance_ready_count", 0
            ),
            "provenance_file_missing_count": provenance_gate.get(
                "provenance_file_missing_count", 0
            ),
            "can_promote_with_provenance": provenance_gate.get(
                "can_promote_with_provenance", False
            ),
        },
        "paper_promotion_gate": promotion_gate,
        "run_count": len(runs),
        "validated_run_count": len(validated),
        "failed_run_count": len(failed),
        "final_physics_evidence_ready_count": len(final_physics_ready),
        "final_physics_evidence_missing_count": len(runs) - len(final_physics_ready),
        "status": "pass" if len(runs) == 9 and len(validated) == 9 else "fail",
        "time_series_required_columns": sorted(TIME_SERIES_COLUMNS),
        "density_profile_required_columns": sorted(DENSITY_PROFILE_COLUMNS),
        "field_profile_required_columns": sorted(FIELD_PROFILE_COLUMNS),
        "summary_required_keys": sorted(SUMMARY_KEYS),
        "field_collapse_required_keys": sorted(FIELD_COLLAPSE_KEYS),
        "macro_particle_counts_required_columns": sorted(
            MACRO_PARTICLE_COUNTS_COLUMNS
        ),
        "low_energy_npz_required_arrays": sorted(LOW_ENERGY_NPZ_ARRAYS),
        "runs": runs,
    }
    args.output_dir.mkdir(parents=True, exist_ok=True)
    json_path = args.output_dir / "run_validation_report.json"
    csv_path = args.output_dir / "run_validation_report.csv"
    md_path = args.output_dir / "run_validation_report.md"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_csv(
        csv_path,
        [
            {
                "case_id": run["case_id"],
                "injection_rate_per_s": run["injection_rate_per_s"],
                "validation_status": run["validation_status"],
                "missing_file_count": len(run["missing_files"]),
                "schema_error_count": len(run["schema_errors"]),
                "final_physics_evidence_ready": run[
                    "final_physics_evidence_ready"
                ],
                "final_physics_evidence_error_count": len(
                    run["final_physics_evidence_errors"]
                ),
                "final_solver_provenance_ready": run[
                    "final_solver_provenance_ready"
                ],
                "final_solver_provenance_issues": "; ".join(
                    run["final_solver_provenance_issues"]
                ),
                "failure_reasons": "; ".join(run["failure_reasons"]),
            }
            for run in runs
        ],
    )
    write_markdown(md_path, payload)
    print(
        f"Wrote final-run validation report; "
        f"passed={len(validated)} failed={len(failed)} total={len(runs)}"
    )


if __name__ == "__main__":
    main()
