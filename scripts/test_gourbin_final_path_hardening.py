#!/usr/bin/env python3
"""Unit-style checks for the Gourbin v3 final path hardening."""

from __future__ import annotations

import csv
import json
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
sys.path.insert(0, str(SCRIPTS))

from analyze_gourbin_self_field_collapse import analyze_case, write_outputs  # noqa: E402
from gourbin_final_selector import DEFAULT_SELECTOR, expected_case_ids, load_selected_physics  # noqa: E402


def write_csv(path: Path, row: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(row.keys()), lineterminator="\n")
        writer.writeheader()
        writer.writerow(row)


def base_row(selector: dict[str, Any]) -> dict[str, Any]:
    row: dict[str, Any] = {
        "step": 10,
        "time_s": 1.0e-7,
        "N_inst_e_real": 1.1e17,
        "N_cumulative_e_created": 1.1e17,
        "field_fraction_mean_0_400m": 0.95,
        "field_fraction_mean_0_400m_r42m": 0.95,
        "field_fraction_min_0_400m": 0.92,
        "field_fraction_p10_0_400m": 0.93,
        "fraction_acceleration_volume_below_half_field": 0.0,
        "max_sigma": 1.0,
        "max_ne_low": 1.0,
        "poisson_replaced_count": 1,
        "transport_ionization_weight": 1.0,
        "transport_low_secondary_weight": 1.0,
        "transport_kinetic_secondary_weight": 1.0,
        "photon_created_weight": 1.0,
        "photon_interaction_weight": 1.0,
        "photon_seeded_electron_weight": 1.0,
        "table_manifest_sha256": selector["interaction_table_manifest_sha256"],
        "manifest_sha256": selector["interaction_table_manifest_sha256"],
        "transport_table_class": selector["table_class"],
        "photon_feedback_enabled": 1,
        "positron_transport_enabled": 1,
        "debug_fixed_source_active": 0,
        "transport_test_mode_active": 0,
        "debug_disable_transport_active": 0,
        "debug_disable_diagnostics_active": 0,
        "debug_skip_poisson_solve_active": 0,
        "debug_disable_field_copyback_active": 0,
        "debug_disable_checkpoint_active": 0,
        "force_field_adapters_active": 0,
        "cloud_current_closure_active": 0,
        "debug_uniform_ne_low_m3_active": 0,
        "max_transport_optical_depth": 0.05,
        "max_transport_subcycles": 1,
        "transport_optical_depth_violation_count": 0,
        "max_electron_energy_eV": 1.0e6,
        "max_photon_energy_eV": 1.0e6,
        "max_positron_energy_eV": 1.0e6,
        "max_table_energy_guard_fraction": 0.01,
        "strict_transport_abort": 0,
    }
    return row


def base_provenance(selector: dict[str, Any], case_id: str) -> dict[str, Any]:
    return {
        "run_scope": "v3_final_array",
        "case_id": case_id,
        "selected_physics_manifest": selector["_selector_abs_path"],
        "selected_physics_manifest_sha256": selector["_selector_sha256"],
        "table_manifest": selector["_interaction_table_manifest_abs_path"],
        "table_manifest_sha256": selector["interaction_table_manifest_sha256"],
        "table_class": selector["table_class"],
        "transport_model": selector["transport_model"],
        "template_manifest": "template.json",
        "template_manifest_sha256": "template_sha",
        "input_sha256": "input_sha",
        "source_commit": "commit_sha",
        "executable_sha256": "exe_sha",
        "slurm_job_id": "123",
        "slurm_array_job_id": "456",
        "slurm_array_family": "v3_final_456",
        "command_line": "warpx inputs",
    }


def write_case(root: Path, selector: dict[str, Any], case_id: str, *, row_patch: dict[str, Any] | None = None) -> Path:
    case_dir = root / case_id
    row = base_row(selector)
    if row_patch:
        row.update(row_patch)
    write_csv(case_dir / "gourbin_reduced.csv", row)
    provenance = base_provenance(selector, case_id)
    (case_dir / "run_provenance.json").write_text(
        json.dumps(provenance, indent=2) + "\n",
        encoding="utf-8",
    )
    return case_dir


def expect_invalid(case_dir: Path, selector: dict[str, Any]) -> None:
    result = analyze_case(case_dir, selector=selector, strict_final=True)
    if result["classification"] != "invalid_run":
        raise AssertionError(f"expected invalid_run for {case_dir}")


def main() -> None:
    selector = load_selected_physics(DEFAULT_SELECTOR)
    assert selector["table_class"] == "rrea_per_particle_mc_pic_photon_feedback"
    assert len(expected_case_ids(selector)) == 9

    subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts" / "validate_gourbin_amrex_final_requirements.py"),
            "--stage",
            "static",
            "--require-bundle",
        ],
        cwd=ROOT,
        check=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )

    with tempfile.TemporaryDirectory(prefix="gourbin_final_hardening_") as tmp:
        root = Path(tmp)
        expected = expected_case_ids(selector)
        valid_case = write_case(root, selector, expected[0])
        result = analyze_case(valid_case, selector=selector, strict_final=True)
        assert result["classification"] != "invalid_run", result

        expect_invalid(
            write_case(root, selector, expected[1], row_patch={"transport_table_class": "rrea_per_particle_mc_pic_no_photon_feedback"}),
            selector,
        )
        expect_invalid(
            write_case(root, selector, expected[2], row_patch={"poisson_replaced_count": 0}),
            selector,
        )
        expect_invalid(
            write_case(root, selector, expected[3], row_patch={"debug_disable_transport_active": 1}),
            selector,
        )
        expect_invalid(
            write_case(root, selector, expected[4], row_patch={"table_manifest_sha256": "bad"}),
            selector,
        )
        expect_invalid(
            write_case(root, selector, expected[5], row_patch={"transport_optical_depth_violation_count": 1}),
            selector,
        )

        analysis_root = root / "analysis_valid"
        for case_id in expected:
            write_case(analysis_root, selector, case_id)
        results = [
            analyze_case(analysis_root / case_id, selector=selector, strict_final=True)
            for case_id in expected
        ]
        output_dir = root / "outputs"
        write_outputs(results, output_dir)
        summary_json = output_dir / "self_field_collapse_analysis.json"
        subprocess.run(
            [
                sys.executable,
                str(ROOT / "scripts" / "summarize_gourbin_self_field_final.py"),
                str(summary_json),
                "--selected-physics-manifest",
                str(DEFAULT_SELECTOR),
                "--strict-final",
                "--output",
                str(root / "summary.md"),
                "--output-json",
                str(root / "summary.json"),
            ],
            cwd=ROOT,
            check=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )

        duplicate_payload = json.loads(summary_json.read_text(encoding="utf-8"))
        duplicate_payload["classifications"][1]["case_id"] = duplicate_payload["classifications"][0]["case_id"]
        duplicate_json = root / "duplicate_analysis.json"
        duplicate_json.write_text(json.dumps(duplicate_payload, indent=2) + "\n", encoding="utf-8")
        failed = subprocess.run(
            [
                sys.executable,
                str(ROOT / "scripts" / "summarize_gourbin_self_field_final.py"),
                str(duplicate_json),
                "--selected-physics-manifest",
                str(DEFAULT_SELECTOR),
                "--strict-final",
                "--output",
                str(root / "duplicate_summary.md"),
            ],
            cwd=ROOT,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        if failed.returncode == 0:
            raise AssertionError("duplicate/stale summary should fail")

    print("gourbin_final_path_hardening_tests_passed")


if __name__ == "__main__":
    main()
