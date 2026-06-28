"""Certify same-setup readiness for packaged Gourbin final-run candidates.

This certifier is intentionally narrower than final validation.  It checks that
each packaged run carries the fixed paper setup, weighted seed schedule, and
diagnostics needed to assess self-quenching and photon production.  It does not
promote candidate outputs to final paper runs; target agreement and convergence
remain the job of ``validate_gourbin_final_runs.py``.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import zipfile
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_RUN_MANIFEST = ROOT / "runs_gourbin_2024" / "run_manifest.json"
DEFAULT_CASE_MATRIX = ROOT / "cases" / "gourbin_2024" / "case_matrix.json"
DEFAULT_SEED_MANIFEST = (
    ROOT / "cases" / "gourbin_2024" / "seed_schedules" / "seed_schedule_manifest.json"
)

REQUIRED_OUTPUT_FILES = [
    "time_series.csv",
    "density_profile.csv",
    "field_profile.csv",
    "summary.json",
    "field_collapse_metrics.json",
    "macro_particle_counts.csv",
    "low_energy_density_lt_1keV.npz",
]

TIME_SERIES_COLUMNS = {
    "time_s",
    "injection_rate_per_s",
    "injected_physical_electrons",
    "weighted_high_energy_electrons_ge_1MeV",
    "macro_high_energy_electrons",
    "weighted_photons_ge_1keV",
    "macro_photons",
    "max_low_energy_density_m3",
    "mean_acceleration_field_fraction",
    "weighted_electrons_crossed_acceleration_end",
    "macro_electrons_crossed_acceleration_end",
    "interval_weighted_electron_flux_crossed_acceleration_end_m2_s",
}

DENSITY_COLUMNS = {
    "injection_rate_per_s",
    "z_m",
    "max_low_energy_density_m3",
    "volume_mean_low_energy_density_m3",
    "mean_field_fraction",
}

FIELD_COLUMNS = {
    "injection_rate_per_s",
    "z_m",
    "min_field_fraction",
    "mean_field_fraction",
}

MACRO_COUNT_COLUMNS = {
    "time_s",
    "macro_high_energy_electrons",
    "macro_photons",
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

SUMMARY_KEYS = {
    "injection_rate_per_s",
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


@dataclass
class Check:
    check_id: str
    status: str
    expected: Any
    observed: Any
    note: str
    level: str = "required"


def load_json(path: Path) -> dict[str, Any]:
    if not path.exists():
        return {}
    return json.loads(path.read_text(encoding="utf-8"))


def workspace_path(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(ROOT))
    except (OSError, ValueError):
        return str(path)


def resolve_workspace_path(value: str | Path) -> Path:
    path = Path(value)
    if path.is_absolute():
        return path
    return ROOT / path


def rel_close(observed: float | None, expected: float, rel_tol: float) -> bool:
    if observed is None or not math.isfinite(observed):
        return False
    return abs(observed - expected) <= rel_tol * max(abs(expected), 1.0)


def bool_status(value: bool) -> str:
    return "pass" if value else "fail"


def add_check(
    checks: list[Check],
    check_id: str,
    passed: bool,
    expected: Any,
    observed: Any,
    note: str,
    level: str = "required",
) -> None:
    checks.append(
        Check(
            check_id=check_id,
            status=bool_status(passed),
            expected=expected,
            observed=observed,
            note=note,
            level=level,
        )
    )


def add_info(
    checks: list[Check],
    check_id: str,
    expected: Any,
    observed: Any,
    note: str,
) -> None:
    checks.append(
        Check(
            check_id=check_id,
            status="info",
            expected=expected,
            observed=observed,
            note=note,
            level="informational",
        )
    )


def csv_header_and_last(path: Path) -> tuple[set[str], dict[str, str]]:
    if not path.exists():
        return set(), {}
    with path.open("r", newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        header = set(reader.fieldnames or [])
        last: dict[str, str] = {}
        for row in reader:
            last = row
    return header, last


def as_float(mapping: dict[str, Any], key: str) -> float | None:
    try:
        value = mapping.get(key)
        if value in ("", None):
            return None
        return float(value)
    except (TypeError, ValueError):
        return None


def finite_nonnegative(value: float | None) -> bool:
    return value is not None and math.isfinite(value) and value >= 0.0


def npz_members(path: Path) -> list[str]:
    if not path.exists() or path.stat().st_size <= 0:
        return []
    try:
        with zipfile.ZipFile(path) as archive:
            return sorted(archive.namelist())
    except zipfile.BadZipFile:
        return []


def find_case(matrix: dict[str, Any], case_id: str) -> dict[str, Any]:
    for case in matrix.get("cases", []):
        if case.get("case_id") == case_id:
            return case
    return {}


def find_seed_case(seed_manifest: dict[str, Any], case_id: str) -> dict[str, Any]:
    for case in seed_manifest.get("cases", []):
        if case.get("case_id") == case_id:
            return case
    return {}


def certify_run(
    run: dict[str, Any],
    matrix: dict[str, Any],
    seed_manifest: dict[str, Any],
) -> dict[str, Any]:
    case_id = str(run.get("case_id", ""))
    case = find_case(matrix, case_id)
    seed_case = find_seed_case(seed_manifest, case_id)
    config = case.get("paper_config", matrix.get("paper_config", {}))
    run_dir = resolve_workspace_path(run.get("run_dir", ""))
    summary_path = run_dir / "summary.json"
    field_collapse_path = run_dir / "field_collapse_metrics.json"
    time_series_path = run_dir / "time_series.csv"
    density_profile_path = run_dir / "density_profile.csv"
    field_profile_path = run_dir / "field_profile.csv"
    macro_counts_path = run_dir / "macro_particle_counts.csv"
    density_npz_path = run_dir / "low_energy_density_lt_1keV.npz"

    summary = load_json(summary_path)
    field_collapse = load_json(field_collapse_path)
    time_header, time_last = csv_header_and_last(time_series_path)
    density_header, density_last = csv_header_and_last(density_profile_path)
    field_header, field_last = csv_header_and_last(field_profile_path)
    macro_header, macro_last = csv_header_and_last(macro_counts_path)
    members = npz_members(density_npz_path)
    checks: list[Check] = []

    required_paths = [run_dir / name for name in REQUIRED_OUTPUT_FILES]
    missing_outputs = [workspace_path(path) for path in required_paths if not path.exists()]
    add_check(
        checks,
        "candidate_output_files_present",
        not missing_outputs,
        REQUIRED_OUTPUT_FILES,
        missing_outputs or "all present",
        "All concrete output files needed for final validation should exist.",
    )

    geometry_ok = (
        rel_close(as_float(config, "eta"), 0.25, 1.0e-9)
        and rel_close(as_float(config, "domain_radius_m"), 1200.0, 1.0e-9)
        and rel_close(as_float(config, "domain_height_m"), 3000.0, 1.0e-9)
        and rel_close(as_float(config, "acceleration_z_min_m"), 0.0, 1.0e-9)
        and rel_close(as_float(config, "acceleration_z_max_m"), 400.0, 1.0e-9)
        and rel_close(as_float(config, "seed_radius_m"), 42.0, 1.0e-9)
        and rel_close(as_float(config, "seed_energy_eV"), 1.0e6, 5.0e-3)
        and rel_close(as_float(config, "electric_field_v_per_m"), 4.0e5, 1.0e-9)
    )
    add_check(
        checks,
        "paper_geometry_and_source_definition",
        geometry_ok,
        "eta=0.25, RZ 1.2 km x 3 km, 0-400 m field, 42 m 1 MeV source",
        {
            "eta": config.get("eta"),
            "domain_radius_m": config.get("domain_radius_m"),
            "domain_height_m": config.get("domain_height_m"),
            "acceleration_z_max_m": config.get("acceleration_z_max_m"),
            "seed_radius_m": config.get("seed_radius_m"),
            "seed_energy_eV": config.get("seed_energy_eV"),
            "electric_field_v_per_m": config.get("electric_field_v_per_m"),
        },
        "The candidate must inherit the fixed paper setup, not output-tuned geometry.",
    )

    seed_schedule_path = resolve_workspace_path(str(seed_case.get("schedule_path", "")))
    expected_injected = as_float(case, "injected_physical_electrons_at_final_time")
    expected_weight = as_float(case, "seed_macro_particle_weight")
    seed_ok = (
        bool(seed_case)
        and seed_schedule_path.exists()
        and seed_case.get("case_id") == case_id
        and int(seed_case.get("seed_macro_particles", 0) or 0)
        == int(case.get("expected_seed_macro_particles_at_final_time", 0) or 0)
        and rel_close(as_float(seed_case, "seed_macro_particle_weight"), expected_weight or math.nan, 1.0e-6)
        and rel_close(as_float(seed_case, "represented_physical_electrons"), expected_injected or math.nan, 1.0e-12)
        and rel_close(as_float(seed_case, "seed_energy_eV"), 1.0e6, 5.0e-3)
        and as_float(seed_case, "max_sampled_source_radius_m") is not None
        and as_float(seed_case, "source_radius_limit_m") is not None
        and as_float(seed_case, "max_sampled_source_radius_m")
        <= as_float(seed_case, "source_radius_limit_m")
    )
    add_check(
        checks,
        "weighted_seed_schedule_matches_case",
        seed_ok,
        {
            "case_id": case_id,
            "seed_macro_particles": case.get(
                "expected_seed_macro_particles_at_final_time"
            ),
            "seed_weight": expected_weight,
            "represented_physical_electrons": expected_injected,
        },
        {
            "schedule_path": workspace_path(seed_schedule_path),
            "schedule_exists": seed_schedule_path.exists(),
            "seed_macro_particles": seed_case.get("seed_macro_particles"),
            "seed_weight": seed_case.get("seed_macro_particle_weight"),
            "represented_physical_electrons": seed_case.get(
                "represented_physical_electrons"
            ),
            "max_sampled_source_radius_m": seed_case.get(
                "max_sampled_source_radius_m"
            ),
        },
        "The weighted source schedule is the fixed input condition for this rate.",
    )

    summary_columns_ok = SUMMARY_KEYS.issubset(summary)
    time_columns_ok = TIME_SERIES_COLUMNS.issubset(time_header)
    density_columns_ok = DENSITY_COLUMNS.issubset(density_header)
    field_columns_ok = FIELD_COLUMNS.issubset(field_header)
    macro_columns_ok = MACRO_COUNT_COLUMNS.issubset(macro_header)
    collapse_keys_ok = FIELD_COLLAPSE_KEYS.issubset(field_collapse)
    add_check(
        checks,
        "required_diagnostic_schema_present",
        all(
            [
                summary_columns_ok,
                time_columns_ok,
                density_columns_ok,
                field_columns_ok,
                macro_columns_ok,
                collapse_keys_ok,
            ]
        ),
        "summary/time/density/field/macro/collapse schemas",
        {
            "summary_missing": sorted(SUMMARY_KEYS - set(summary)),
            "time_series_missing": sorted(TIME_SERIES_COLUMNS - time_header),
            "density_profile_missing": sorted(DENSITY_COLUMNS - density_header),
            "field_profile_missing": sorted(FIELD_COLUMNS - field_header),
            "macro_counts_missing": sorted(MACRO_COUNT_COLUMNS - macro_header),
            "field_collapse_missing": sorted(FIELD_COLLAPSE_KEYS - set(field_collapse)),
        },
        "The candidate must expose the same weighted quantities used for comparison.",
    )

    injected_summary = as_float(summary, "injected_physical_electrons")
    injected_last = as_float(time_last, "injected_physical_electrons")
    injected_ok = (
        rel_close(injected_summary, expected_injected or math.nan, 1.0e-12)
        and rel_close(injected_last, expected_injected or math.nan, 1.0e-12)
        and rel_close(as_float(summary, "seed_weight"), expected_weight or math.nan, 1.0e-6)
    )
    add_check(
        checks,
        "injected_physical_count_matches_schedule",
        injected_ok,
        expected_injected,
        {
            "summary_injected": injected_summary,
            "time_series_final_injected": injected_last,
            "summary_seed_weight": as_float(summary, "seed_weight"),
            "expected_seed_weight": expected_weight,
        },
        "Injected counts are weighted physical electrons, not single particle records.",
    )

    low_energy_ok = (
        density_npz_path.exists()
        and bool(members)
        and rel_close(as_float(summary, "low_energy_cutoff_eV"), 1000.0, 1.0e-9)
        and finite_nonnegative(as_float(summary, "max_low_energy_density_m3"))
        and finite_nonnegative(as_float(density_last, "max_low_energy_density_m3"))
    )
    add_check(
        checks,
        "low_energy_density_feedback_diagnostic",
        low_energy_ok,
        "<1 keV weighted grid-density diagnostic and source-density coupling",
        {
            "npz_members": members,
            "low_energy_cutoff_eV": summary.get("low_energy_cutoff_eV"),
            "summary_max_low_energy_density_m3": summary.get(
                "max_low_energy_density_m3"
            ),
            "density_profile_last_max_low_energy_density_m3": density_last.get(
                "max_low_energy_density_m3"
            ),
        },
        "Self-quenching assessment requires weighted sub-keV density as a grid field.",
    )

    field_ok = (
        collapse_keys_ok
        and finite_nonnegative(as_float(summary, "mean_acceleration_field_fraction"))
        and finite_nonnegative(as_float(summary, "min_acceleration_field_fraction"))
        and finite_nonnegative(as_float(field_last, "mean_field_fraction"))
        and finite_nonnegative(as_float(field_last, "min_field_fraction"))
    )
    add_check(
        checks,
        "field_collapse_diagnostic",
        field_ok,
        "field profile and collapse timing metrics",
        {
            "summary_mean_field_fraction": summary.get(
                "mean_acceleration_field_fraction"
            ),
            "summary_min_field_fraction": summary.get(
                "min_acceleration_field_fraction"
            ),
            "collapse_metric_keys": sorted(field_collapse),
        },
        "Field collapse must be assessable from evolved or relaxed field diagnostics.",
    )

    electron_ok = (
        finite_nonnegative(as_float(summary, "weighted_high_energy_electrons_ge_1MeV"))
        and finite_nonnegative(as_float(time_last, "weighted_high_energy_electrons_ge_1MeV"))
        and finite_nonnegative(as_float(summary, "weighted_electrons_crossed_acceleration_end"))
        and int(summary.get("macro_high_energy_electrons", -1) or -1) >= 0
    )
    add_check(
        checks,
        "weighted_high_energy_electron_diagnostics",
        electron_ok,
        ">=1 MeV weighted electron and acceleration-end flux diagnostics",
        {
            "weighted_high_energy_electrons_ge_1MeV": summary.get(
                "weighted_high_energy_electrons_ge_1MeV"
            ),
            "macro_high_energy_electrons": summary.get("macro_high_energy_electrons"),
            "weighted_electrons_crossed_acceleration_end": summary.get(
                "weighted_electrons_crossed_acceleration_end"
            ),
            "interval_weighted_electron_flux_crossed_acceleration_end_m2_s": summary.get(
                "interval_weighted_electron_flux_crossed_acceleration_end_m2_s"
            ),
        },
        "Figure 3/4 electron comparison uses weighted physical counts.",
    )

    photon_ok = (
        finite_nonnegative(as_float(summary, "weighted_photons_ge_1keV"))
        and finite_nonnegative(as_float(time_last, "weighted_photons_ge_1keV"))
        and int(summary.get("macro_photons", -1)) >= 0
        and finite_nonnegative(as_float(summary, "photon_mean_energy_eV_weighted"))
    )
    add_check(
        checks,
        "weighted_photon_diagnostics",
        photon_ok,
        ">=1 keV weighted photon diagnostics",
        {
            "weighted_photons_ge_1keV": summary.get("weighted_photons_ge_1keV"),
            "macro_photons": summary.get("macro_photons"),
            "photon_mean_energy_eV_weighted": summary.get(
                "photon_mean_energy_eV_weighted"
            ),
        },
        "Figure 3/4 photon comparison requires photon macro-particles with weights.",
    )

    cap = run.get("active_macro_particle_cap_policy", {})
    electron_cap = int(cap.get("electron_macro_particles", 10_000) or 10_000)
    photon_cap = int(cap.get("photon_macro_particles", 10_000) or 10_000)
    macro_cap_ok = (
        int(summary.get("active_electron_macro_particles", 0) or 0) <= electron_cap
        and int(summary.get("active_photon_macro_particles", 0) or 0) <= photon_cap
        and int(macro_last.get("active_electron_macro_particles", 0) or 0) <= electron_cap
        and int(macro_last.get("active_photon_macro_particles", 0) or 0) <= photon_cap
    )
    add_check(
        checks,
        "macro_particle_caps_respected",
        macro_cap_ok,
        {"electron_macro_particles": electron_cap, "photon_macro_particles": photon_cap},
        {
            "summary_active_electron_macro_particles": summary.get(
                "active_electron_macro_particles"
            ),
            "summary_active_photon_macro_particles": summary.get(
                "active_photon_macro_particles"
            ),
            "macro_counts_final_active_electron_macro_particles": macro_last.get(
                "active_electron_macro_particles"
            ),
            "macro_counts_final_active_photon_macro_particles": macro_last.get(
                "active_photon_macro_particles"
            ),
        },
        "Candidate diagnostics must remain inside the local RAM macro-particle caps.",
    )

    macro_policy_ok = (
        run.get("uses_weighted_macro_particle_electrons") is True
        and run.get("uses_single_real_electron_records") is False
        and run.get("low_energy_electron_representation") == "grid_density_lt_1keV"
        and run.get("uses_legacy_mcc_tables") is False
    )
    add_check(
        checks,
        "macro_particle_policy_declared",
        macro_policy_ok,
        "weighted macro-particles, no single-real-electron records, low-energy grid density",
        {
            "uses_weighted_macro_particle_electrons": run.get(
                "uses_weighted_macro_particle_electrons"
            ),
            "uses_single_real_electron_records": run.get(
                "uses_single_real_electron_records"
            ),
            "low_energy_electron_representation": run.get(
                "low_energy_electron_representation"
            ),
            "uses_legacy_mcc_tables": run.get("uses_legacy_mcc_tables"),
        },
        "The candidate must preserve the macro-particle convention required by the plan.",
    )

    add_info(
        checks,
        "candidate_not_promoted",
        "target/convergence validation remains external to this certificate",
        {
            "manifest_validation_status": run.get("validation_status"),
            "solver": run.get("solver"),
            "physics_package": run.get("physics_package"),
        },
        "This certificate is setup/diagnostic readiness evidence only; it is not a final-run pass.",
    )

    setup_required = {
        "candidate_output_files_present",
        "paper_geometry_and_source_definition",
        "weighted_seed_schedule_matches_case",
        "required_diagnostic_schema_present",
        "injected_physical_count_matches_schedule",
        "macro_particle_policy_declared",
    }
    self_required = setup_required | {
        "low_energy_density_feedback_diagnostic",
        "field_collapse_diagnostic",
        "macro_particle_caps_respected",
    }
    full_required = self_required | {
        "weighted_high_energy_electron_diagnostics",
        "weighted_photon_diagnostics",
    }
    status_by_id = {item.check_id: item.status for item in checks}

    def all_pass(ids: set[str]) -> bool:
        return all(status_by_id.get(check_id) == "pass" for check_id in ids)

    failed_required = [
        item.check_id
        for item in checks
        if item.status == "fail" and item.level == "required"
    ]
    summary_payload = {
        "description": "Same-setup readiness certificate for a packaged final-run candidate.",
        "generated_by": "scripts/certify_gourbin_final_run_candidates.py",
        "certification_scope": "candidate_output_assessment_ready_not_final_promotion",
        "case_id": case_id,
        "run_dir": workspace_path(run_dir),
        "case_definition_path": run.get("case_definition_path"),
        "seed_schedule_path": seed_case.get("schedule_path", run.get("seed_schedule_path")),
        "geometry_and_source_setup_ok": all_pass(setup_required),
        "self_quenching_assessment_ready": all_pass(self_required),
        "full_electron_photon_assessment_ready": all_pass(full_required),
        "final_run_validated": False,
        "promotion_requires_target_and_convergence_gates": True,
        "failed_required_checks": failed_required,
        "informational_checks": [
            item.check_id for item in checks if item.level == "informational"
        ],
        "checks": [asdict(item) for item in checks],
    }
    return summary_payload


def make_markdown(cert: dict[str, Any]) -> str:
    lines = [
        "# Gourbin Candidate Same-Setup Certificate",
        "",
        "Generated by `scripts/certify_gourbin_final_run_candidates.py`.",
        "",
        f"- Case id: `{cert['case_id']}`.",
        f"- Run directory: `{cert['run_dir']}`.",
        f"- Scope: `{cert['certification_scope']}`.",
        f"- Geometry/source setup OK: `{cert['geometry_and_source_setup_ok']}`.",
        f"- Self-quenching assessment ready: `{cert['self_quenching_assessment_ready']}`.",
        f"- Full electron/photon assessment ready: `{cert['full_electron_photon_assessment_ready']}`.",
        f"- Final run validated: `{cert['final_run_validated']}`.",
        "",
        "This certificate only checks fixed setup, weighted source, macro-particle",
        "policy, and diagnostic readiness. It does not claim that the candidate",
        "matches Gourbin/Celestin targets or passes convergence.",
        "",
        "## Failed Required Checks",
        "",
    ]
    failed = cert.get("failed_required_checks", [])
    lines.extend([f"- `{item}`" for item in failed] if failed else ["- none"])
    lines.extend(
        [
            "",
            "## Check Table",
            "",
            "| Check | Status | Expected | Observed | Note |",
            "| --- | --- | --- | --- | --- |",
        ]
    )
    for item in cert.get("checks", []):
        expected = json.dumps(item.get("expected"), ensure_ascii=True, sort_keys=True)
        observed = json.dumps(item.get("observed"), ensure_ascii=True, sort_keys=True)
        lines.append(
            f"| `{item['check_id']}` | `{item['status']}` | "
            f"`{expected}` | `{observed}` | {item['note']} |"
        )
    lines.append("")
    return "\n".join(lines)


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def write_summary(output_dir: Path, certs: list[dict[str, Any]]) -> None:
    rows = [
        {
            "case_id": cert["case_id"],
            "geometry_and_source_setup_ok": cert["geometry_and_source_setup_ok"],
            "self_quenching_assessment_ready": cert[
                "self_quenching_assessment_ready"
            ],
            "full_electron_photon_assessment_ready": cert[
                "full_electron_photon_assessment_ready"
            ],
            "final_run_validated": cert["final_run_validated"],
            "failed_required_count": len(cert.get("failed_required_checks", [])),
            "run_dir": cert["run_dir"],
        }
        for cert in certs
    ]
    payload = {
        "description": "Summary of candidate same-setup certificates.",
        "generated_by": "scripts/certify_gourbin_final_run_candidates.py",
        "certificate_count": len(certs),
        "all_geometry_and_source_setup_ok": all(
            cert.get("geometry_and_source_setup_ok") is True for cert in certs
        ),
        "all_self_quenching_assessment_ready": all(
            cert.get("self_quenching_assessment_ready") is True for cert in certs
        ),
        "all_full_electron_photon_assessment_ready": all(
            cert.get("full_electron_photon_assessment_ready") is True
            for cert in certs
        ),
        "final_run_validated_count": sum(
            1 for cert in certs if cert.get("final_run_validated") is True
        ),
        "certificates": rows,
    }
    summary_json = output_dir / "candidate_same_setup_certification_summary.json"
    summary_csv = output_dir / "candidate_same_setup_certification_summary.csv"
    summary_md = output_dir / "candidate_same_setup_certification_summary.md"
    summary_json.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_csv(summary_csv, rows)
    lines = [
        "# Candidate Same-Setup Certification Summary",
        "",
        "Generated by `scripts/certify_gourbin_final_run_candidates.py`.",
        "",
        f"- Certificates: `{payload['certificate_count']}`.",
        f"- All geometry/source setup OK: `{payload['all_geometry_and_source_setup_ok']}`.",
        f"- All self-quenching assessment ready: `{payload['all_self_quenching_assessment_ready']}`.",
        f"- All full electron/photon assessment ready: `{payload['all_full_electron_photon_assessment_ready']}`.",
        f"- Final validated runs: `{payload['final_run_validated_count']}`.",
        "",
        "These certificates remove missing setup/diagnostic evidence from the",
        "candidate packages. They do not override the independent target and",
        "convergence promotion gates.",
        "",
        "| Case | Geometry/Source | Self-Quenching Ready | Full Ready | Failed Checks |",
        "| --- | --- | --- | --- | --- |",
    ]
    for row in rows:
        lines.append(
            f"| `{row['case_id']}` | `{row['geometry_and_source_setup_ok']}` | "
            f"`{row['self_quenching_assessment_ready']}` | "
            f"`{row['full_electron_photon_assessment_ready']}` | "
            f"`{row['failed_required_count']}` |"
        )
    lines.append("")
    summary_md.write_text("\n".join(lines), encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-manifest", type=Path, default=DEFAULT_RUN_MANIFEST)
    parser.add_argument("--case-matrix", type=Path, default=DEFAULT_CASE_MATRIX)
    parser.add_argument("--seed-manifest", type=Path, default=DEFAULT_SEED_MANIFEST)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    run_manifest = load_json(args.run_manifest)
    matrix = load_json(args.case_matrix)
    seed_manifest = load_json(args.seed_manifest)
    certs: list[dict[str, Any]] = []
    for run in run_manifest.get("runs", []):
        cert = certify_run(run, matrix, seed_manifest)
        run_dir = resolve_workspace_path(run.get("run_dir", ""))
        json_path = run_dir / "same_setup_certification.json"
        md_path = run_dir / "same_setup_certification.md"
        json_path.write_text(json.dumps(cert, indent=2) + "\n", encoding="utf-8")
        md_path.write_text(make_markdown(cert), encoding="utf-8")
        certs.append(cert)
    write_summary(resolve_workspace_path(args.run_manifest).parent, certs)
    ready = sum(
        1
        for cert in certs
        if cert.get("full_electron_photon_assessment_ready") is True
    )
    print(
        "Wrote candidate same-setup certificates; "
        f"full_assessment_ready={ready}/{len(certs)}"
    )
    if ready != len(certs):
        raise SystemExit(2)


if __name__ == "__main__":
    main()
