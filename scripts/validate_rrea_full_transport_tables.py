#!/usr/bin/env python3
"""Validate schema-6 transport data semantically.

The default is the shipped production bundle. The read-only check covers
physical metadata, required files and runtime columns.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from typing import Any, Sequence

from rrea_table_pack import load_columns
from rrea_run_support import SCHEMA6_TRANSPORT_MODEL

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CONFIG = (
    ROOT / "rrea_transport_tables" / "schema6" / "production" / "transport_physics.json"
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


def _check_runtime_policy(config: dict[str, Any], issues: list[str]) -> None:
    _issue(issues, config.get("schema_version") == 6, "schema_version_must_be_6")
    _issue(
        issues,
        config.get("transport_model") == SCHEMA6_TRANSPORT_MODEL,
        "transport_model_not_schema6_production",
    )
    _issue(
        issues,
        config.get("name") == "rrea_mc_pic_schema6_full_transport",
        "table_config_name_not_schema6_full_transport",
    )
    for key in EXPECTED_SCALES:
        value = config.get(key)
        valid = (
            isinstance(value, (int, float))
            and not isinstance(value, bool)
            and math.isfinite(float(value))
            and float(value) == 1.0
        )
        _issue(issues, valid, f"{key}_must_be_physical_unity")
    _issue(
        issues,
        config.get("photon_feedback_enabled") is True,
        "photon_feedback_not_enabled",
    )
    _issue(
        issues,
        config.get("positron_transport_enabled") is True,
        "positron_transport_not_enabled",
    )
    _issue(
        issues,
        _exact_range(config.get("charged_energy_range_eV"), (1.0e3, 1.0e10)),
        "charged_energy_range_not_1keV_to_10GeV",
    )
    _issue(
        issues,
        _exact_range(config.get("photon_energy_range_eV"), (1.0e3, 1.0e11)),
        "photon_energy_range_not_1keV_to_100GeV",
    )

    policy = config.get("runtime_production_policy")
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
    config: dict[str, Any], bundle: Path, issues: list[str]
) -> None:
    entries = config.get("tables")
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
        if not path.is_file():
            issues.append(f"runtime_table_missing:{name}:{relative}")
            continue
        try:
            if relative.endswith(".csv.rtb"):
                packed = load_columns(path)
                header = list(packed)
                first_row = next(zip(*packed.values(), strict=True), None)
            elif path.suffix.lower() == ".csv":
                with path.open("r", newline="", encoding="utf-8") as handle:
                    reader = csv.reader(handle)
                    header = next(reader, [])
                    first_row = next(reader, None)
            else:
                raise ValueError("unsupported runtime table format")
        except (OSError, UnicodeError, csv.Error, ValueError, KeyError) as exc:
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


def _check_required_artifacts(
    bundle: Path, issues: list[str]
) -> None:
    """Validate the pair index this Python layer semantically consumes.

    The engine validates other table files when it opens them.
    """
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

def validate_schema6_bundle(
    config_path: Path
) -> dict[str, Any]:
    """Return a machine-readable, read-only validation result."""
    config_path = config_path.expanduser().resolve()
    issues: list[str] = []
    try:
        config = json.loads(config_path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as exc:
        return {
            "status": "failed",
            "transport_config": str(config_path),
            "issue_count": 1,
            "issues": [f"config_unreadable:{type(exc).__name__}"],
        }
    if not isinstance(config, dict):
        return {
            "status": "failed",
            "transport_config": str(config_path),
            "issue_count": 1,
            "issues": ["config_root_not_object"],
        }

    bundle = config_path.parent

    _check_runtime_policy(config, issues)
    _check_runtime_tables(config, bundle, issues)
    _check_required_artifacts(bundle, issues)
    unique_issues = list(dict.fromkeys(issues))
    return {
        "status": "passed" if not unique_issues else "failed",
        "schema_version": config.get("schema_version"),
        "transport_model": config.get("transport_model"),
        "transport_config": str(config_path),
        "required_runtime_table_count": len(REQUIRED_TABLE_NAMES),
        "unity_transport_scales": {
            key: config.get(key) for key in EXPECTED_SCALES
        },
        "issue_count": len(unique_issues),
        "issues": unique_issues,
    }


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--transport-config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--json", type=Path, default=DEFAULT_REPORT)
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    config = args.transport_config.expanduser().resolve()
    payload = validate_schema6_bundle(config)
    payload["format"] = REPORT_FORMAT
    args.json.parent.mkdir(parents=True, exist_ok=True)
    args.json.write_text(
        json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(json.dumps(payload, indent=2, sort_keys=True))
    return 0 if payload["status"] == "passed" else 1


if __name__ == "__main__":
    raise SystemExit(main())
