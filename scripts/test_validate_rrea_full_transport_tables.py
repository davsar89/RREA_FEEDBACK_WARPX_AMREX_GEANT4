from __future__ import annotations

import json
from pathlib import Path

from rrea_file_integrity import sha256_file
from rrea_run_support import SCHEMA6_TRANSPORT_MODEL
from validate_rrea_full_transport_tables import (
    REQUIRED_FINAL_STATE_PATHS,
    REQUIRED_TABLE_NAMES,
    REQUIRED_VALIDATION_PATHS,
    _check_runtime_policy,
    validate_schema6_bundle,
)


def _write_artifact(path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.name == "fixture_manifest.json":
        return
    if path.name == "pair_final_state_samples_air.index.json":
        path.write_text('{"nodes": []}\n', encoding="utf-8")
    elif path.suffix == ".json":
        path.write_text("{}\n", encoding="utf-8")
    elif path.suffix == ".csv":
        path.write_text("x,value\n1,1\n", encoding="utf-8")
    else:
        path.write_bytes(b"frozen-test-artifact\n")


def _complete_test_bundle(tmp_path: Path) -> Path:
    bundle = tmp_path / "schema6"
    table_path = Path("mc_tables/all_runtime_columns.csv")
    _write_artifact(bundle / table_path)

    final_paths = sorted(REQUIRED_FINAL_STATE_PATHS)
    validation_paths = sorted(REQUIRED_VALIDATION_PATHS)
    for relative in final_paths + validation_paths:
        _write_artifact(bundle / relative)

    # The manifest is the sole inventory: no SHA256SUMS.txt, no fixture manifest,
    # and no pinned artifact count.  Only the required runtime, final-state and
    # validation paths are declared.
    provenance_paths: list[Path] = []

    def artifact(relative: str | Path) -> dict[str, str]:
        text = Path(relative).as_posix()
        return {"path": text, "sha256": sha256_file(bundle / text)}

    tables = [
        {
            "name": name,
            **artifact(table_path),
            "x_column": "x",
            "value_column": "value",
        }
        for name in sorted(REQUIRED_TABLE_NAMES)
    ]
    manifest = {
        "schema_version": 6,
        "name": "rrea_mc_pic_schema6_full_transport",
        "transport_model": SCHEMA6_TRANSPORT_MODEL,
        "hard_moller_mfp_scale": 1.0,
        "electron_collision_loss_scale": 1.0,
        "electron_scattering_theta_scale": 1.0,
        "photon_feedback_enabled": True,
        "positron_transport_enabled": True,
        "charged_energy_range_eV": [1.0e3, 1.0e10],
        "photon_energy_range_eV": [1.0e3, 1.0e11],
        "runtime_production_policy": {
            "production_model": SCHEMA6_TRANSPORT_MODEL,
            "validation_model": "rrea_schema6_validation_debug",
            "manifest_path_and_sha_required_before_state_mutation": True,
            "physics_off_only_with_explicit_sensitivity": True,
            "required_enabled_processes": ["photon_feedback", "positron_transport"],
        },
        "tables": tables,
        "final_state_artifacts": [artifact(path) for path in final_paths],
        "validation_artifacts": [artifact(path) for path in validation_paths],
        "provenance_artifacts": [artifact(path) for path in provenance_paths],
    }
    manifest_path = bundle / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, sort_keys=True), encoding="utf-8")
    return manifest_path


def test_complete_schema6_bundle_passes_and_ignores_unrelated_extra_file(tmp_path):
    manifest = _complete_test_bundle(tmp_path)
    (manifest.parent / "operator-notes.txt").write_text("not bundle-owned\n")
    payload = validate_schema6_bundle(manifest, sha256_file(manifest))
    assert payload["status"] == "passed", payload["issues"]
    # Not pinned to a literal: the count is a property of the bundle, and the
    # digest loop is what protects it.
    assert payload["declared_artifact_count"] > 0


def test_schema6_bundle_detects_post_manifest_artifact_mutation(tmp_path):
    manifest = _complete_test_bundle(tmp_path)
    (manifest.parent / "mc_tables/all_runtime_columns.csv").write_text(
        "x,value\n1,2\n", encoding="utf-8"
    )
    payload = validate_schema6_bundle(manifest, sha256_file(manifest))
    assert payload["status"] == "failed"
    assert any("declared_artifact_sha256_mismatch" in issue for issue in payload["issues"])


def test_runtime_policy_rejects_nonunity_physical_scale():
    issues: list[str] = []
    _check_runtime_policy(
        {
            "schema_version": 6,
            "name": "rrea_mc_pic_schema6_full_transport",
            "transport_model": SCHEMA6_TRANSPORT_MODEL,
            "hard_moller_mfp_scale": 0.97,
            "electron_collision_loss_scale": 1.0,
            "electron_scattering_theta_scale": 1.0,
            "photon_feedback_enabled": True,
            "positron_transport_enabled": True,
            "charged_energy_range_eV": [1.0e3, 1.0e10],
            "photon_energy_range_eV": [1.0e3, 1.0e11],
            "runtime_production_policy": {
                "production_model": SCHEMA6_TRANSPORT_MODEL,
                "validation_model": "rrea_schema6_validation_debug",
                "manifest_path_and_sha_required_before_state_mutation": True,
                "physics_off_only_with_explicit_sensitivity": True,
                "required_enabled_processes": [
                    "photon_feedback",
                    "positron_transport",
                ],
            },
        },
        issues,
    )
    assert "hard_moller_mfp_scale_must_be_physical_unity" in issues
