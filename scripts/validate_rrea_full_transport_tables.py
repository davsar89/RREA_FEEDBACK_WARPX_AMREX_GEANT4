#!/usr/bin/env python3
"""Validate the frozen schema-6 production transport bundle.

The default is the promoted schema-6 bundle used by production.  The check is
deliberately read-only and covers its authenticated inventory, every artifact
hash, production/runtime identity, physical unity scales, and the files and
columns required by the native schema-6 loader.  Files outside the declared
inventory are ignored.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from typing import Any, Sequence

from rrea_file_integrity import sha256_file
from rrea_run_support import (
    DEFAULT_MANIFEST_SHA256,
    SCHEMA6_TRANSPORT_MODEL,
    _manifest_artifact_hashes,
)

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_MANIFEST = (
    ROOT / "rrea_transport_tables" / "schema6" / "production" / "manifest.json"
)
DEFAULT_REPORT = (
    ROOT / "runs_rrea" / "full_transport_tables_schema6_validation.json"
)
REPORT_FORMAT = "rrea_full_transport_tables_validation_report_v1"
EXPECTED_SCALES = (
    "hard_moller_mfp_scale",
    "electron_collision_loss_scale",
    "electron_scattering_theta_scale",
)
REQUIRED_TABLE_NAMES = {
    "photon_compton_inverse_length_air",
    "photon_photoelectric_inverse_length_air",
    "photon_pair_nuclear_inverse_length_air",
    "photon_pair_triplet_inverse_length_air",
    "electron_collision_stopping_air",
    "electron_soft_radiative_stopping_air",
    "electron_hard_moller_inverse_length_air",
    "electron_tracked_brems_inverse_length_air",
    "electron_elastic_transport_inverse_length_air",
    "positron_collision_stopping_air",
    "positron_soft_radiative_stopping_air",
    "positron_hard_bhabha_inverse_length_air",
    "positron_tracked_brems_inverse_length_air",
    "positron_elastic_transport_inverse_length_air",
    "positron_annihilation_inverse_length_air",
    "electron_moller_secondary_cdf_air",
    "positron_hard_bhabha_secondary_cdf_air",
    "electron_gs_angle_cdf_air",
    "positron_gs_angle_cdf_air",
    "electron_wentzel_vi_angle_cdf_air",
    "positron_wentzel_vi_angle_cdf_air",
    "brems_photon_energy_cdf_air",
    "positron_brems_photon_energy_cdf_air",
    "photoelectric_subshell_cdf_air",
    "electron_elastic_mfp_air",
    "positron_elastic_mfp_air",
}
REQUIRED_FINAL_STATE_PATHS = {
    "final_state/pair_final_state_samples_air.bin",
    "final_state/pair_final_state_samples_air.index.json",
    "final_state/pair_channel_fraction_air.csv",
    "final_state/pair_channel_fraction_air_metadata.json",
    "final_state/schema6_brems_quantiles_electron.csv",
    "final_state/schema6_brems_quantiles_positron.csv",
    "final_state/schema6_brems_quantiles_metadata.json",
    "final_state/moller_bhabha_secondary_cdf_metadata.json",
    "final_state/elastic_transport_option4_metadata.json",
    "final_state/gs_angle_option4_metadata.json",
    "final_state/wentzel_angle_option4_metadata.json",
    "final_state/photoelectric_subshell_air.csv",
    "final_state/photoelectric_subshell_air_metadata.json",
}
REQUIRED_VALIDATION_PATHS = {
    "validation/photon_process_quarterpoints_air.csv",
    "validation/photon_adaptive_metrics.json",
    "validation/photoelectric_shell_sum_metrics.json",
    "validation/photon_final_state_geant4_events.csv",
    "validation/photon_final_state_geant4_metrics.json",
    "validation/charged_transport_quarterpoints_air.csv",
    "validation/charged_adaptive_metrics.json",
    "validation/pair_final_state_holdout_metrics.json",
    "validation/brems_holdout_metrics.json",
    "validation/gs_slab_electron.csv",
    "validation/gs_slab_positron.csv",
    "validation/wentzel_slab_electron.csv",
    "validation/wentzel_slab_positron.csv",
}


def _issue(issues: list[str], condition: bool, message: str) -> None:
    if not condition:
        issues.append(message)


def _exact_range(value: object, expected: tuple[float, float]) -> bool:
    if not isinstance(value, list) or len(value) != 2:
        return False
    try:
        numbers = tuple(float(item) for item in value)
    except (TypeError, ValueError):
        return False
    return all(math.isfinite(item) for item in numbers) and numbers == expected


def _declared_paths(entries: object) -> set[str]:
    if not isinstance(entries, list):
        return set()
    return {
        str(entry.get("path"))
        for entry in entries
        if isinstance(entry, dict) and isinstance(entry.get("path"), str)
    }


def _check_runtime_policy(manifest: dict[str, Any], issues: list[str]) -> None:
    _issue(issues, manifest.get("schema_version") == 6, "schema_version_must_be_6")
    _issue(
        issues,
        manifest.get("transport_model") == SCHEMA6_TRANSPORT_MODEL,
        "transport_model_not_schema6_production",
    )
    _issue(
        issues,
        manifest.get("name") == "rrea_mc_pic_schema6_full_transport",
        "manifest_name_not_schema6_full_transport",
    )
    for key in EXPECTED_SCALES:
        value = manifest.get(key)
        valid = (
            isinstance(value, (int, float))
            and not isinstance(value, bool)
            and math.isfinite(float(value))
            and float(value) == 1.0
        )
        _issue(issues, valid, f"{key}_must_be_physical_unity")
    _issue(
        issues,
        manifest.get("photon_feedback_enabled") is True,
        "photon_feedback_not_enabled",
    )
    _issue(
        issues,
        manifest.get("positron_transport_enabled") is True,
        "positron_transport_not_enabled",
    )
    _issue(
        issues,
        _exact_range(manifest.get("charged_energy_range_eV"), (1.0e3, 1.0e10)),
        "charged_energy_range_not_1keV_to_10GeV",
    )
    _issue(
        issues,
        _exact_range(manifest.get("photon_energy_range_eV"), (1.0e3, 1.0e11)),
        "photon_energy_range_not_1keV_to_100GeV",
    )

    policy = manifest.get("runtime_production_policy")
    if not isinstance(policy, dict):
        issues.append("runtime_production_policy_missing")
        return
    _issue(
        issues,
        policy.get("production_model") == SCHEMA6_TRANSPORT_MODEL,
        "runtime_production_model_mismatch",
    )
    _issue(
        issues,
        policy.get("validation_model") == "rrea_schema6_validation_debug",
        "runtime_validation_model_mismatch",
    )
    _issue(
        issues,
        policy.get("manifest_path_and_sha_required_before_state_mutation") is True,
        "runtime_manifest_identity_gate_missing",
    )
    _issue(
        issues,
        policy.get("physics_off_only_with_explicit_sensitivity") is True,
        "runtime_explicit_sensitivity_gate_missing",
    )
    enabled = policy.get("required_enabled_processes")
    _issue(
        issues,
        isinstance(enabled, list)
        and {"photon_feedback", "positron_transport"}.issubset(set(enabled)),
        "runtime_required_processes_incomplete",
    )


def _check_runtime_tables(
    manifest: dict[str, Any], bundle: Path, issues: list[str]
) -> None:
    entries = manifest.get("tables")
    if not isinstance(entries, list):
        issues.append("tables_not_an_array")
        return
    names: list[str] = []
    for index, entry in enumerate(entries):
        if not isinstance(entry, dict):
            issues.append(f"table_entry_not_object:{index}")
            continue
        name = entry.get("name")
        if not isinstance(name, str) or not name:
            issues.append(f"table_name_missing:{index}")
            continue
        names.append(name)
        relative = entry.get("path")
        if not isinstance(relative, str):
            issues.append(f"table_path_missing:{name}")
            continue
        path = bundle / relative
        if path.suffix.lower() != ".csv" or not path.is_file():
            issues.append(f"runtime_table_missing_or_not_csv:{name}:{relative}")
            continue
        try:
            with path.open("r", newline="", encoding="utf-8") as handle:
                reader = csv.reader(handle)
                header = next(reader, [])
                first_row = next(reader, None)
        except (OSError, UnicodeError, csv.Error) as exc:
            issues.append(f"runtime_table_unreadable:{name}:{type(exc).__name__}")
            continue
        required_columns: set[str] = set()
        for key in ("x_column", "value_column"):
            value = entry.get(key)
            if isinstance(value, str):
                required_columns.add(value)
        for key in ("columns", "secondary_value_columns"):
            value = entry.get(key, [])
            if isinstance(value, list):
                required_columns.update(item for item in value if isinstance(item, str))
        missing_columns = sorted(required_columns - set(header))
        if missing_columns:
            issues.append(
                f"runtime_table_columns_missing:{name}:{','.join(missing_columns)}"
            )
        if first_row is None:
            issues.append(f"runtime_table_empty:{name}")

    duplicates = sorted({name for name in names if names.count(name) > 1})
    if duplicates:
        issues.append(f"duplicate_runtime_table_names:{','.join(duplicates)}")
    missing = sorted(REQUIRED_TABLE_NAMES - set(names))
    if missing:
        issues.append(f"required_runtime_tables_missing:{','.join(missing)}")


def _check_declared_artifact_sets(
    manifest: dict[str, Any], bundle: Path, issues: list[str]
) -> None:
    final_paths = _declared_paths(manifest.get("final_state_artifacts"))
    missing_final = sorted(REQUIRED_FINAL_STATE_PATHS - final_paths)
    if missing_final:
        issues.append(f"required_final_state_artifacts_missing:{','.join(missing_final)}")
    validation_paths = _declared_paths(manifest.get("validation_artifacts"))
    missing_validation = sorted(REQUIRED_VALIDATION_PATHS - validation_paths)
    if missing_validation:
        issues.append(
            f"required_validation_artifacts_missing:{','.join(missing_validation)}"
        )

    pair_binary = bundle / "final_state" / "pair_final_state_samples_air.bin"
    if not pair_binary.is_file() or pair_binary.stat().st_size <= 0:
        issues.append("pair_final_state_sample_binary_empty")
    pair_index = bundle / "final_state" / "pair_final_state_samples_air.index.json"
    try:
        index_payload = json.loads(pair_index.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as exc:
        issues.append(f"pair_final_state_index_unreadable:{type(exc).__name__}")
    else:
        _issue(
            issues,
            isinstance(index_payload, dict) and bool(index_payload),
            "pair_final_state_index_empty",
        )

    # The validation-fixture manifest is no longer shipped.  It restated each
    # validation artifact's path and sha256 from this same manifest and then
    # checked the two agreed -- one file compared against a copy of itself in the
    # same bundle.  The declared-artifact digest loop above verifies those files
    # against the bytes on disk, which is the check that had content.


def validate_schema6_bundle(
    manifest_path: Path, expected_manifest_sha256: str
) -> dict[str, Any]:
    """Return a machine-readable, read-only validation result."""
    manifest_path = manifest_path.expanduser().resolve()
    issues: list[str] = []
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as exc:
        return {
            "status": "failed",
            "manifest": str(manifest_path),
            "issue_count": 1,
            "issues": [f"manifest_unreadable:{type(exc).__name__}"],
        }
    if not isinstance(manifest, dict):
        return {
            "status": "failed",
            "manifest": str(manifest_path),
            "issue_count": 1,
            "issues": ["manifest_root_not_object"],
        }

    manifest_sha = sha256_file(manifest_path)
    expected = expected_manifest_sha256.strip().lower()
    if len(expected) != 64 or any(char not in "0123456789abcdef" for char in expected):
        issues.append("expected_manifest_sha256_not_64_hex")
    elif manifest_sha != expected:
        issues.append(
            f"manifest_sha256_mismatch:expected={expected}:actual={manifest_sha}"
        )

    bundle = manifest_path.parent
    artifact_count = 0
    # The manifest is the sole inventory.  A bundle no longer ships
    # SHA256SUMS.txt: it restated every digest the manifest already carries, and
    # the engine re-hashes each table as it loads it, so the outer list could
    # only ever agree or be wrong.  Verify the manifest's own digests directly.
    try:
        artifact_hashes = _manifest_artifact_hashes(manifest)
        artifact_count = len(artifact_hashes)
        for relative, wanted in artifact_hashes.items():
            path = bundle / relative
            if not path.is_file():
                issues.append(f"declared_artifact_missing:{relative}")
                continue
            actual = sha256_file(path)
            if actual != wanted:
                issues.append(
                    f"declared_artifact_sha256_mismatch:{relative}:"
                    f"expected={wanted}:actual={actual}"
                )
    except (OSError, UnicodeError, ValueError, KeyError) as exc:
        issues.append(f"artifact_validation_error:{type(exc).__name__}:{exc}")

    _check_runtime_policy(manifest, issues)
    _check_runtime_tables(manifest, bundle, issues)
    _check_declared_artifact_sets(manifest, bundle, issues)
    unique_issues = list(dict.fromkeys(issues))
    return {
        "status": "passed" if not unique_issues else "failed",
        "schema_version": manifest.get("schema_version"),
        "transport_model": manifest.get("transport_model"),
        "manifest": str(manifest_path),
        "manifest_sha256": manifest_sha,
        "expected_manifest_sha256": expected,
        "declared_artifact_count": artifact_count,
        "required_runtime_table_count": len(REQUIRED_TABLE_NAMES),
        "unity_transport_scales": {
            key: manifest.get(key) for key in EXPECTED_SCALES
        },
        "extra_undeclared_files_policy": "ignored",
        "issue_count": len(unique_issues),
        "issues": unique_issues,
    }


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument(
        "--expected-manifest-sha256",
        help=(
            "Independently approved manifest digest. The frozen default has a "
            "pinned digest; an alternate --manifest requires this option."
        ),
    )
    parser.add_argument("--json", type=Path, default=DEFAULT_REPORT)
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    manifest = args.manifest.expanduser().resolve()
    expected_sha = args.expected_manifest_sha256
    if expected_sha is None:
        if manifest != DEFAULT_MANIFEST.resolve():
            raise SystemExit(
                "an alternate --manifest requires --expected-manifest-sha256"
            )
        expected_sha = DEFAULT_MANIFEST_SHA256
    payload = validate_schema6_bundle(manifest, expected_sha)
    payload["format"] = REPORT_FORMAT
    args.json.parent.mkdir(parents=True, exist_ok=True)
    args.json.write_text(
        json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(json.dumps(payload, indent=2, sort_keys=True))
    return 0 if payload["status"] == "passed" else 1


if __name__ == "__main__":
    raise SystemExit(main())
