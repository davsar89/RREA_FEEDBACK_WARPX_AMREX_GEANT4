#!/usr/bin/env python3
"""Small, shared run-contract helpers for the profiled RREA drivers.

This module contains no source scheduling or capture policy.  It centralizes
the pieces which must be identical for every profiled production-path
launcher: frozen defaults, schema-6 bundle verification, the neutral
profile/population override builder, protected user overrides, safe
fresh-output handling, and pre-launch provenance.
"""

from __future__ import annotations

import json
import math
import os
import re
import shutil
import stat
import subprocess
from pathlib import Path
from typing import Any, Iterable

from rrea_file_integrity import sha256_file
from rrea_profiled_atmosphere import (
    ALTITUDE_AT_Z0_M,
    DOMAIN_HEIGHT_M,
    DOMAIN_RADIUS_M,
)


ROOT = Path(__file__).resolve().parents[1]
DEFAULTS_PATH = ROOT / "config/rrea_defaults.json"
DEFAULT_BASE_INPUT = ROOT / "cases/rrea/production/inputs"
SCHEMA6_TRANSPORT_MODEL = "rrea_mc_pic_v6_geant4_10_7_4p04"
RUN_DIRECTORY_MARKER = ".rrea_run_directory.json"

# The engine refuses a rouletted-species ceiling below 2x its resample target
# at startup; only electrons are rouletted, so photon/positron ceilings are
# strict never-trip backstops.  Those populations pass several times the
# electron target before their escape/annihilation steady state (photon factor
# 2.0 aborted the 2026-07-26 E125 1 ms production leg at t=9.5 us).
MIN_ELECTRON_CEILING_FACTOR = 2.0
MIN_UNROULETTED_CEILING_FACTOR = 16.0


def required_time_steps(stop_time_s: float, dt_s: float) -> int:
    """Ceiling division without adding a step for a roundoff-level integer."""
    if (
        not math.isfinite(stop_time_s)
        or not math.isfinite(dt_s)
        or stop_time_s <= 0.0
        or dt_s <= 0.0
    ):
        raise ValueError("stop_time_s and dt_s must be finite and positive")
    ratio = stop_time_s / dt_s
    nearest = round(ratio)
    if math.isclose(ratio, nearest, rel_tol=8.0 * math.ulp(1.0), abs_tol=0.0):
        return int(nearest)
    return int(math.ceil(ratio))


# The full key sets of the single-source defaults file.  Unknown keys are a
# load-time error everywhere in the file: a typo'd key must fail LOUD, never
# be silently ignored with the real default silently applied.
_TOP_LEVEL_KEYS = frozenset((
    "_comment",
    "population_target_electron_macros",
    "population_control_interval",
    "population_ceiling_factors",
    "seed_macro_count",
    "capture_defaults",
    "run_profiles",
))
_CAPTURE_NUMERIC_KEYS = frozenset((
    "dt_s", "stop_time_s", "early_stop_s",
    "domain_radius_m", "domain_height_m",
    "n_cell_r", "n_cell_z",
    "energy_threshold_eV", "channel_radius_m", "channel_length_m",
    "seed_energy_eV", "seed_time_window_s",
    "diag_interval", "injected_real_electrons",
    "video_nr", "video_nz",
    "video_r_min_m", "video_r_max_m", "video_z_min_m", "video_z_max_m",
    "early_frames", "late_frames", "warp_capture_fps",
    "positive_ion_reduced_mobility_stp_m2_per_vs",
    "negative_ion_reduced_mobility_stp_m2_per_vs",
    "ion_mobility_density_ratio_floor", "ion_drift_cfl",
    "electron_reduced_mobility_stp_m2_per_vs",
    "attachment_nu2_stp_s", "attachment_nu3_stp_s",
    "max_grid_size", "max_grid_size_at_64_ranks",
    "poisson_max_bottom_iterations",
))
# Numeric capture keys allowed to be exactly zero.
_CAPTURE_ZERO_OK_KEYS = frozenset((
    "video_r_min_m", "video_z_min_m", "attachment_nu2_stp_s",
    "seed_time_window_s",
))
_CAPTURE_STRING_KEYS = frozenset((
    "ion_mobility_model", "electron_mobility_model",
    "fluid_attachment_model",
))
_CAPTURE_KEYS = _CAPTURE_NUMERIC_KEYS | _CAPTURE_STRING_KEYS
_PROFILE_KEYS = frozenset((
    "_purpose",
    "e0_kv_per_m", "stop_time_s", "dt_s", "early_stop_s",
    "domain_radius_m", "domain_height_m", "n_cell_r", "n_cell_z",
    "injected_real_electrons", "checkpoint_interval",
    "legs", "leg_walltime", "leg_ntasks",
))


def _reject_unknown_keys(
    path: Path, section: str, present: Any, allowed: frozenset[str]
) -> None:
    unknown = sorted(set(present) - allowed)
    if unknown:
        raise SystemExit(
            f"{path}: unknown key(s) in {section}: {', '.join(unknown)} -- "
            f"this file is the single source and rejects typos loudly"
        )


def load_rrea_defaults(path: Path = DEFAULTS_PATH) -> dict[str, Any]:
    try:
        defaults = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise SystemExit(f"cannot read single-source RREA defaults {path}: {exc}") from exc
    _reject_unknown_keys(path, "the top level", defaults, _TOP_LEVEL_KEYS)
    for key in (
        "population_target_electron_macros",
        "population_control_interval",
        "seed_macro_count",
    ):
        value = defaults.get(key)
        if not isinstance(value, int) or value < 0:
            raise SystemExit(f"{path}: {key!r} must be a non-negative integer (got {value!r})")
    if defaults["population_control_interval"] <= 0:
        raise SystemExit(f"{path}: population_control_interval must be positive")
    if defaults["seed_macro_count"] <= 0:
        raise SystemExit(f"{path}: seed_macro_count must be positive")
    factors = defaults.get("population_ceiling_factors")
    if not isinstance(factors, dict):
        raise SystemExit(f"{path}: population_ceiling_factors must be an object")
    for species in ("electron", "photon", "positron"):
        value = factors.get(species)
        if not isinstance(value, (int, float)) or not math.isfinite(float(value)) or value <= 0:
            raise SystemExit(
                f"{path}: population_ceiling_factors.{species} must be positive "
                f"(got {value!r})"
            )
    if factors["electron"] < MIN_ELECTRON_CEILING_FACTOR:
        raise SystemExit(
            f"{path}: electron ceiling factor must be >= "
            f"{MIN_ELECTRON_CEILING_FACTOR} (engine band requirement for the "
            f"rouletted species)"
        )
    for species in ("photon", "positron"):
        if factors[species] < MIN_UNROULETTED_CEILING_FACTOR:
            raise SystemExit(
                f"{path}: {species} ceiling factor must be >= "
                f"{MIN_UNROULETTED_CEILING_FACTOR}; un-rouletted populations "
                f"pass several times the electron target, and an undersized "
                f"strict backstop hard-aborts mid-run"
            )
    capture = defaults.get("capture_defaults")
    if not isinstance(capture, dict):
        raise SystemExit(f"{path}: capture_defaults must be an object")
    _reject_unknown_keys(path, "capture_defaults", capture, _CAPTURE_KEYS)
    missing = sorted(_CAPTURE_KEYS - set(capture))
    if missing:
        raise SystemExit(
            f"{path}: capture_defaults is missing: {', '.join(missing)}"
        )
    for key in sorted(_CAPTURE_NUMERIC_KEYS):
        value = capture[key]
        floor_ok = (
            value >= 0 if key in _CAPTURE_ZERO_OK_KEYS else value > 0
        ) if isinstance(value, (int, float)) else False
        if (
            not isinstance(value, (int, float))
            or isinstance(value, bool)
            or not math.isfinite(float(value))
            or not floor_ok
        ):
            raise SystemExit(
                f"{path}: capture_defaults.{key} must be a finite "
                f"{'non-negative' if key in _CAPTURE_ZERO_OK_KEYS else 'positive'}"
                f" number (got {value!r})"
            )
    for key in sorted(_CAPTURE_STRING_KEYS):
        if not isinstance(capture[key], str) or not capture[key]:
            raise SystemExit(
                f"{path}: capture_defaults.{key} must be a non-empty string"
            )
    profiles = defaults.get("run_profiles")
    if not isinstance(profiles, dict):
        raise SystemExit(f"{path}: run_profiles must be an object")
    for name, profile in profiles.items():
        if not isinstance(profile, dict):
            raise SystemExit(f"{path}: run_profiles.{name} must be an object")
        _reject_unknown_keys(
            path, f"run_profiles.{name}", profile, _PROFILE_KEYS
        )
    return defaults


RREA_DEFAULTS = load_rrea_defaults()
DEFAULT_POPULATION_TARGET_ELECTRON_MACROS = int(
    RREA_DEFAULTS["population_target_electron_macros"]
)
DEFAULT_POPULATION_CONTROL_INTERVAL = int(RREA_DEFAULTS["population_control_interval"])
DEFAULT_SEED_MACRO_COUNT = int(RREA_DEFAULTS["seed_macro_count"])
POPULATION_CEILING_FACTORS = {
    species: float(RREA_DEFAULTS["population_ceiling_factors"][species])
    for species in ("electron", "photon", "positron")
}
CAPTURE_DEFAULTS = RREA_DEFAULTS["capture_defaults"]
RUN_PROFILES = RREA_DEFAULTS["run_profiles"]

_SENSITIVE_ARGUMENT_FRAGMENTS = (
    "password",
    "secret",
    "token",
    "credential",
    "api_key",
    "apikey",
)


def _is_sensitive_name(name: str) -> bool:
    lowered = name.lower()
    return any(fragment in lowered for fragment in _SENSITIVE_ARGUMENT_FRAGMENTS)


def redact_command_for_provenance(command: Iterable[str]) -> list[str]:
    """Redact secret-shaped key=value tokens without changing launch argv."""
    redacted = []
    for raw in command:
        token = str(raw)
        if "=" in token:
            name, _ = token.split("=", maxsplit=1)
            if _is_sensitive_name(name.lstrip("-")):
                token = f"{name}=<redacted>"
        redacted.append(token)
    return redacted


def resolved_driver_arguments(args: Any) -> dict[str, Any]:
    """Return a JSON-safe, path-resolved, secret-filtered argparse snapshot."""

    def convert(value: Any, key_hint: str = "") -> Any:
        if isinstance(value, Path):
            return str(value.expanduser().resolve())
        if value is None or isinstance(value, (bool, int, float)):
            return value
        if isinstance(value, str):
            if "=" in value:
                name, payload = value.split("=", maxsplit=1)
                if _is_sensitive_name(name):
                    return f"{name}=<redacted>"
                return f"{name}={payload}"
            return value
        if isinstance(value, (list, tuple)):
            return [convert(item, key_hint) for item in value]
        if isinstance(value, dict):
            return {
                str(key): convert(item, str(key))
                for key, item in value.items()
                if not _is_sensitive_name(str(key))
            }
        raise TypeError(
            f"driver argument {key_hint!r} has unsupported provenance type "
            f"{type(value).__name__}"
        )

    values = vars(args)
    return {
        key: convert(value, key)
        for key, value in sorted(values.items())
        if not _is_sensitive_name(key)
    }


def _parse_checksum_inventory(path: Path) -> list[tuple[str, Path]]:
    records: list[tuple[str, Path]] = []
    try:
        lines = path.read_text(encoding="utf-8").splitlines()
    except (OSError, UnicodeDecodeError) as exc:
        raise SystemExit(f"cannot read schema-6 checksum inventory {path}: {exc}") from exc
    for line_number, raw in enumerate(lines, start=1):
        line = raw.strip()
        if not line:
            continue
        parts = line.split(maxsplit=1)
        if len(parts) != 2:
            raise SystemExit(f"{path}:{line_number}: malformed checksum record")
        digest, relative_text = parts
        relative_text = relative_text.lstrip("*")
        if len(digest) != 64 or any(c not in "0123456789abcdefABCDEF" for c in digest):
            raise SystemExit(f"{path}:{line_number}: invalid SHA-256")
        relative = Path(relative_text)
        if relative.is_absolute() or ".." in relative.parts:
            raise SystemExit(f"{path}:{line_number}: unsafe artifact path {relative_text!r}")
        records.append((digest.lower(), relative))
    if not records:
        raise SystemExit(f"{path}: empty schema-6 checksum inventory")
    if len({relative.as_posix() for _, relative in records}) != len(records):
        raise SystemExit(f"{path}: duplicate artifact path in checksum inventory")
    return records


def _manifest_artifact_hashes(payload: object) -> dict[str, str]:
    """Collect the authenticated path/SHA objects embedded in the manifest."""
    artifacts: dict[str, str] = {}

    def visit(value: object, location: str) -> None:
        if isinstance(value, dict):
            if "path" in value and "sha256" in value:
                relative_text = value["path"]
                digest = value["sha256"]
                if not isinstance(relative_text, str) or not isinstance(digest, str):
                    raise SystemExit(
                        f"manifest {location}: path and sha256 must both be strings"
                    )
                relative = Path(relative_text)
                if (
                    relative.is_absolute()
                    or relative.drive
                    or ".." in relative.parts
                    or "\\" in relative_text
                ):
                    raise SystemExit(
                        f"manifest {location}: unsafe artifact path {relative_text!r}"
                    )
                normalized = relative.as_posix()
                digest = digest.lower()
                if len(digest) != 64 or any(
                    char not in "0123456789abcdef" for char in digest
                ):
                    raise SystemExit(
                        f"manifest {location}: invalid SHA-256 for {relative_text!r}"
                    )
                previous = artifacts.get(normalized)
                if previous is not None and previous != digest:
                    raise SystemExit(
                        f"manifest gives conflicting hashes for {normalized!r}"
                    )
                artifacts[normalized] = digest
            for key, item in value.items():
                visit(item, f"{location}.{key}")
        elif isinstance(value, list):
            for index, item in enumerate(value):
                visit(item, f"{location}[{index}]")

    visit(payload, "$")
    return artifacts


def _validate_inventory_contract(
    manifest_artifacts: dict[str, str],
    inventory_records: list[tuple[str, Path]],
    manifest_sha256: str,
) -> dict[str, str]:
    inventory_hashes = {
        relative.as_posix(): digest for digest, relative in inventory_records
    }
    expected_hashes = {**manifest_artifacts, "manifest.json": manifest_sha256}
    missing = sorted(set(expected_hashes) - set(inventory_hashes))
    extra = sorted(set(inventory_hashes) - set(expected_hashes))
    if missing or extra:
        raise SystemExit(
            "schema-6 checksum inventory does not exactly match the authenticated "
            f"manifest artifact set: missing={missing}, extra={extra}"
        )
    mismatches = sorted(
        relative
        for relative, digest in expected_hashes.items()
        if inventory_hashes[relative] != digest
    )
    if mismatches:
        raise SystemExit(
            "schema-6 checksum inventory disagrees with authenticated manifest "
            f"hashes for {mismatches}"
        )
    return expected_hashes


def require_schema6_manifest(path: Path, expected_sha256: str | None) -> str:
    """Fail closed on manifest identity, physical scales, and frozen artifacts.

    The inventory is authoritative for files owned by the frozen bundle.
    Unrelated extra files are intentionally ignored.
    """
    path = path.expanduser().resolve()
    expected = (expected_sha256 or "").strip().lower()
    if len(expected) != 64 or any(char not in "0123456789abcdef" for char in expected):
        raise SystemExit(
            "--manifest-sha256 must be the independently approved 64-hex SHA-256 "
            "of the promoted schema-6 manifest; it is never inferred or defaulted"
        )
    if not path.is_file():
        raise SystemExit(f"schema-6 production manifest is not available: {path}")
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise SystemExit(f"cannot read schema-6 manifest {path}: {exc}") from exc
    if payload.get("schema_version") != 6:
        raise SystemExit(f"{path} has schema_version={payload.get('schema_version')!r}; expected 6")
    if payload.get("transport_model") != SCHEMA6_TRANSPORT_MODEL:
        raise SystemExit(
            f"{path} has transport_model={payload.get('transport_model')!r}; "
            f"expected {SCHEMA6_TRANSPORT_MODEL!r}"
        )
    for key in (
        "hard_moller_mfp_scale",
        "electron_collision_loss_scale",
        "electron_scattering_theta_scale",
    ):
        if payload.get(key) != 1.0:
            raise SystemExit(f"{path}: {key} must be the physical value 1.0")
    actual = sha256_file(path)
    if actual != expected:
        raise SystemExit(f"schema-6 manifest SHA mismatch for {path}: expected {expected}, got {actual}")

    manifest_artifacts = _manifest_artifact_hashes(payload)
    if len(manifest_artifacts) != 46:
        raise SystemExit(
            f"{path}: authenticated schema-6 artifact set has "
            f"{len(manifest_artifacts)} unique entries; expected exactly 46"
        )
    inventory = path.parent / "SHA256SUMS.txt"
    inventory_records = _parse_checksum_inventory(inventory)
    expected_hashes = _validate_inventory_contract(
        manifest_artifacts, inventory_records, expected
    )
    for relative_text, wanted in expected_hashes.items():
        if relative_text == "manifest.json":
            continue
        relative = Path(relative_text)
        artifact = (path.parent / relative).resolve()
        try:
            artifact.relative_to(path.parent.resolve())
        except ValueError as exc:
            raise SystemExit(f"{inventory}: artifact escapes bundle: {relative}") from exc
        if not artifact.is_file():
            raise SystemExit(f"schema-6 artifact listed by {inventory} is missing: {relative}")
        got = sha256_file(artifact)
        if got != wanted:
            raise SystemExit(
                f"schema-6 artifact SHA mismatch for {relative}: expected {wanted}, got {got}"
            )
    return actual


def population_overrides(
    *,
    population_target: float,
    control_interval: int | None,
    split_min_weight: float,
    strict_ceilings: dict[str, int] | None = None,
) -> list[str]:
    if population_target <= 0.0:
        result = [
            "rrea.population_ceiling_policy=strict_abort_v1",
            "rrea.population_target_electron_macros=0",
        ]
        if strict_ceilings is not None:
            for species in ("electron", "photon", "positron"):
                value = strict_ceilings.get(species)
                if not isinstance(value, int) or value <= 0:
                    raise SystemExit(f"strict {species} macro ceiling must be a positive integer")
                result.append(f"rrea.max_{species}_macros={value}")
        return result
    if control_interval is None or control_interval <= 0:
        raise SystemExit("population_target > 0 requires a positive control interval")
    target = int(round(population_target))
    return [
        "rrea.population_ceiling_policy=adaptive_resample_v1",
        f"rrea.population_target_electron_macros={target}",
        f"rrea.population_control_interval={control_interval}",
        f"rrea.population_split_min_weight={split_min_weight:.17g}",
        f"rrea.max_electron_macros={int(round(POPULATION_CEILING_FACTORS['electron'] * target))}",
        f"rrea.max_photon_macros={int(round(POPULATION_CEILING_FACTORS['photon'] * target))}",
        f"rrea.max_positron_macros={int(round(POPULATION_CEILING_FACTORS['positron'] * target))}",
    ]


def profiled_overrides(
    *,
    args: Any,
    case_id: str,
    run_dir: Path,
    schedule: Path,
    e0_v_per_m: float,
    injected_real_electrons: float,
    region: Any,
    stop_time_s: float,
    max_step: int,
    verified_manifest_sha256: str,
    rng_seed: int | None = None,
    population_target: float = DEFAULT_POPULATION_TARGET_ELECTRON_MACROS,
    population_control_interval: int | None = DEFAULT_POPULATION_CONTROL_INTERVAL,
    population_split_min_weight: float | None = None,
    population_ceilings: dict[str, int] | None = None,
    extra: list[str] | tuple[str, ...] = (),
) -> list[str]:
    """Build the shared neutral profiled-atmosphere engine configuration.

    Source scheduling, capture diagnostics, and any interpretation of the
    resulting observables stay in their callers.  This function owns only the
    realistic profile/mesh/time/population controls that must be identical
    across the production capture and retained non-C&D studies.
    """

    manifest_sha256 = verified_manifest_sha256.lower()
    if (
        len(manifest_sha256) != 64
        or any(character not in "0123456789abcdef" for character in manifest_sha256)
    ):
        raise SystemExit(
            "profiled_overrides requires the caller's verified manifest SHA-256"
        )
    domain_radius_m = float(getattr(args, "domain_radius_m", DOMAIN_RADIUS_M))
    profile_active_z_min_m = max(
        0.0, region.bottom_altitude_m - ALTITUDE_AT_Z0_M
    )
    profile_active_z_max_m = min(
        DOMAIN_HEIGHT_M, region.top_altitude_m - ALTITUDE_AT_Z0_M
    )
    profile_injection_z_min_m = region.injection_z_m
    profile_injection_z_max_m = min(
        profile_active_z_max_m, region.injection_z_m + args.channel_length_m
    )
    split_min_weight = (
        population_split_min_weight
        if population_split_min_weight is not None
        else injected_real_electrons / args.macro_count
    )
    return [
        f"rrea.case_id={case_id}",
        f"rrea.seed_schedule_path={schedule}",
        f"rrea_electrons.source_schedule_file={schedule}",
        f"rrea_electrons.source_schedule_case_id={case_id}",
        "rrea.initial_field_mode=altitude_profile",
        f"rrea.field_profile_path={args.field_profile}",
        f"rrea.profile_altitude_msl_at_z0_m={ALTITUDE_AT_Z0_M:.17g}",
        f"rrea.profile_e0_peak_v_per_m={e0_v_per_m:.17g}",
        f"rrea.acceleration_field_v_per_m={-abs(e0_v_per_m):.17g}",
        f"rrea.acceleration_z_max_m={DOMAIN_HEIGHT_M:.17g}",
        "rrea.air_density_model=altitude_profile",
        f"rrea.density_profile_path={args.density_profile}",
        f"rrea.transport_density_profile_path={args.density_profile}",
        f"rrea.interaction_table_manifest={args.manifest}",
        f"rrea.interaction_table_manifest_sha256={manifest_sha256}",
        f"rrea.transport_model={SCHEMA6_TRANSPORT_MODEL}",
        *population_overrides(
            population_target=population_target,
            control_interval=population_control_interval,
            split_min_weight=split_min_weight,
            strict_ceilings=population_ceilings,
        ),
        *([f"rrea.rng_seed={rng_seed}"] if rng_seed is not None else []),
        f"rrea.profile_active_z_min_m={profile_active_z_min_m:.17g}",
        f"rrea.profile_active_z_max_m={profile_active_z_max_m:.17g}",
        f"rrea.profile_injection_z_min_m={profile_injection_z_min_m:.17g}",
        f"rrea.profile_injection_z_max_m={profile_injection_z_max_m:.17g}",
        f"rrea.diag_interval={args.diag_interval}",
        "rrea.mesh_diag_interval=0",
        f"rrea.output_dir={run_dir}",
        "diag0.fields_to_plot=none",
        "diag0.write_species=0",
        "diag0.dump_last_timestep=0",
        "diag0.intervals=1000000000",
        f"diag0.file_prefix={run_dir}/diags/diag0",
        "diag1.fields_to_plot=none",
        "diag1.write_species=0",
        "diag1.dump_last_timestep=0",
        "diag1.intervals=1000000000",
        f"diag1.file_prefix={run_dir}/diags/diag1",
        f"geometry.prob_hi={domain_radius_m:.17g} {DOMAIN_HEIGHT_M:.17g}",
        f"my_constants.domain_radius_m={domain_radius_m:.17g}",
        f"amr.n_cell={args.n_cell_r} {args.n_cell_z}",
        f"max_step={max_step}",
        f"stop_time={stop_time_s:.17g}",
        f"warpx.const_dt={args.dt_s:.17g}",
        f"my_constants.domain_height_m={DOMAIN_HEIGHT_M:.17g}",
        f"my_constants.altitude_m={ALTITUDE_AT_Z0_M:.17g}",
        "my_constants.seed_macro_particle_weight="
        f"{injected_real_electrons / args.macro_count:.17g}",
        f"my_constants.expected_seed_macro_particles={args.macro_count}",
        "my_constants.injected_physical_electrons_at_final_time="
        f"{injected_real_electrons:.17g}",
        f"my_constants.final_time_s={stop_time_s:.17g}",
        f"my_constants.dt_const={args.dt_s:.17g}",
        *extra,
    ]


_PROTECTED_EXACT = {
    "max_step",
    "stop_time",
    "warpx.const_dt",
}
_PROTECTED_PREFIXES = (
    "warpx.",
    "rrea.",
    "amr.",
    "geometry.",
    "boundary.",
    "algo.",
    "particles.",
    "species.",
    "rrea_electrons.",
    "rrea_photons.",
    "rrea_positrons.",
    "diagnostics.",
    "diag",
    "chk.",
    "my_constants.",
)
_ALLOWED_USER_OVERRIDE_EXACT = {"warpx.verbose"}


def validate_user_warpx_overrides(values: Iterable[str]) -> list[str]:
    """Validate only user-originated overrides.

    Internal builders may still use bare ParmParse list continuation tokens;
    accepting those from an unstructured user string would make protection of
    the preceding key impossible.
    """
    result: list[str] = []
    for value in values:
        if "=" not in value:
            raise SystemExit(
                f"--extra-warpx-arg must be one complete key=value token; got {value!r}"
            )
        key = value.split("=", 1)[0].strip()
        if not key:
            raise SystemExit(f"--extra-warpx-arg has an empty key: {value!r}")
        if _is_sensitive_name(key):
            raise SystemExit(
                f"--extra-warpx-arg may not contain sensitive key {key!r}; "
                "secrets must never be passed through or recorded by this driver"
            )
        if key not in _ALLOWED_USER_OVERRIDE_EXACT and (
            key in _PROTECTED_EXACT
            or any(key.startswith(prefix) for prefix in _PROTECTED_PREFIXES)
        ):
            raise SystemExit(
                f"--extra-warpx-arg may not override protected production key {key!r}; "
                "use its typed driver option"
            )
        result.append(value)
    return result


def _is_link_or_reparse(path: Path) -> bool:
    """Check links, Windows junctions, and other reparse points without following."""
    try:
        info = path.lstat()
    except FileNotFoundError:
        return False
    except OSError as exc:
        raise SystemExit(f"cannot inspect path without following links: {path}: {exc}") from exc
    is_junction = getattr(path, "is_junction", None)
    attributes = getattr(info, "st_file_attributes", 0)
    reparse_attribute = getattr(stat, "FILE_ATTRIBUTE_REPARSE_POINT", 0)
    return (
        path.is_symlink()
        or bool(is_junction and is_junction())
        or bool(reparse_attribute and attributes & reparse_attribute)
    )


def _assert_no_symlink_path(root: Path, output: Path) -> None:

    current = root
    for ancestor in (root, *root.parents):
        if os.path.lexists(ancestor) and _is_link_or_reparse(ancestor):
            raise SystemExit(
                f"--run-root path crosses a symlink/reparse boundary: {ancestor}"
            )
    for part in output.relative_to(root).parts:
        current = current / part
        if os.path.lexists(current) and _is_link_or_reparse(current):
            raise SystemExit(f"fresh output path contains a symlink/reparse boundary: {current}")


def validate_fresh_output_paths(
    output_dir: Path, run_root: Path | None
) -> tuple[Path, Path]:
    """Validate lexical fresh-run paths before any caller resolves them."""
    if run_root is None:
        raise SystemExit("a fresh run requires an explicit --run-root")
    raw_root = Path(os.path.abspath(run_root.expanduser()))
    raw_output = Path(os.path.abspath(output_dir.expanduser()))
    try:
        relative = raw_output.relative_to(raw_root)
    except ValueError as exc:
        raise SystemExit(
            f"--output-dir {raw_output} must be lexically below --run-root {raw_root}"
        ) from exc
    if not relative.parts:
        raise SystemExit("--output-dir must be strictly below --run-root")
    _assert_no_symlink_path(raw_root, raw_output)
    return raw_root, raw_output


def validate_capture_mutation_paths(
    capture_dir: Path, paths: Iterable[Path], *, allow_missing: bool = False
) -> Path:
    """Fail closed before restart validation, probing, trimming, or appending.

    Every existing component from the lexical capture root through each target
    is inspected with ``lstat``.  This prevents a restart from reading one
    object during validation and mutating an external target through a symlink,
    junction, or other Windows reparse point during commit.
    """
    root = Path(os.path.abspath(capture_dir.expanduser()))
    if not root.exists() or not root.is_dir():
        raise SystemExit(f"restart capture must be a real existing directory: {root}")
    for ancestor in (root, *root.parents):
        if os.path.lexists(ancestor) and _is_link_or_reparse(ancestor):
            raise SystemExit(
                f"restart capture path crosses a link/reparse boundary: {ancestor}"
            )
    resolved_root = root.resolve(strict=True)
    for raw_path in paths:
        target = Path(os.path.abspath(raw_path.expanduser()))
        try:
            relative = target.relative_to(root)
        except ValueError as exc:
            raise SystemExit(f"restart target escapes capture directory: {target}") from exc
        current = root
        for part in relative.parts:
            current = current / part
            if os.path.lexists(current):
                if _is_link_or_reparse(current):
                    raise SystemExit(
                        f"restart capture contains a link/reparse boundary: {current}"
                    )
            else:
                break
        if not target.exists():
            if allow_missing:
                continue
            raise SystemExit(f"required restart artifact is missing: {target}")
        try:
            target.resolve(strict=True).relative_to(resolved_root)
        except (OSError, ValueError) as exc:
            raise SystemExit(f"restart artifact resolves outside capture: {target}") from exc
    return resolved_root


def _assert_no_nested_reparse_points(directory: Path) -> None:
    """Reject every nested link/reparse entry before recursive replacement."""
    pending = [directory]
    while pending:
        current = pending.pop()
        try:
            entries = list(os.scandir(current))
        except OSError as exc:
            raise SystemExit(
                f"cannot inspect owned output before replacement: {current}: {exc}"
            ) from exc
        for entry in entries:
            path = Path(entry.path)
            try:
                info = entry.stat(follow_symlinks=False)
            except OSError as exc:
                raise SystemExit(
                    f"cannot inspect owned output entry before replacement: {path}: {exc}"
                ) from exc
            attributes = getattr(info, "st_file_attributes", 0)
            reparse_attribute = getattr(stat, "FILE_ATTRIBUTE_REPARSE_POINT", 0)
            is_junction = getattr(path, "is_junction", None)
            if (
                entry.is_symlink()
                or bool(is_junction and is_junction())
                or bool(reparse_attribute and attributes & reparse_attribute)
            ):
                raise SystemExit(
                    f"refusing to replace output containing a link/reparse entry: {path}"
                )
            if entry.is_dir(follow_symlinks=False):
                pending.append(path)


def prepare_fresh_output_directory(
    output_dir: Path, *, run_root: Path | None, overwrite: bool
) -> Path:
    raw_root, raw_output = validate_fresh_output_paths(output_dir, run_root)
    root = raw_root.resolve()
    output = raw_output.resolve()
    try:
        relative = output.relative_to(root)
    except ValueError as exc:
        raise SystemExit(f"--output-dir {output} must be below --run-root {root}") from exc
    if not relative.parts:
        raise SystemExit("--output-dir must be strictly below --run-root")
    if output.exists() and any(output.iterdir()):
        marker = output / RUN_DIRECTORY_MARKER
        if not overwrite:
            raise SystemExit(
                f"refusing to replace non-empty output {output}; pass --overwrite-output"
            )
        marker_is_junction = getattr(marker, "is_junction", None)
        if (
            marker.is_symlink()
            or bool(marker_is_junction and marker_is_junction())
            or not marker.is_file()
        ):
            raise SystemExit(
                f"refusing to replace unowned output {output}; missing or linked "
                f"{RUN_DIRECTORY_MARKER}"
            )
        try:
            marker_payload = json.loads(marker.read_text(encoding="utf-8"))
        except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
            raise SystemExit(f"invalid RREA ownership marker {marker}: {exc}") from exc
        if marker_payload.get("format") != "rrea_run_directory_v1":
            raise SystemExit(f"invalid RREA ownership marker format in {marker}")
        if marker_payload.get("output_dir") != str(output) or marker_payload.get(
            "run_root"
        ) != str(root):
            raise SystemExit(
                f"ownership marker {marker} does not match the resolved output/run root"
            )
        _assert_no_nested_reparse_points(output)
        shutil.rmtree(output)
    output.mkdir(parents=True, exist_ok=True)
    marker_payload = {
        "format": "rrea_run_directory_v1",
        "output_dir": str(output),
        "run_root": str(root),
    }
    (output / RUN_DIRECTORY_MARKER).write_text(
        json.dumps(marker_payload, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return output


def _git_identity() -> dict[str, Any]:
    def query(*args: str) -> str | None:
        try:
            result = subprocess.run(
                ["git", *args], cwd=ROOT, text=True, capture_output=True, check=False
            )
        except OSError:
            return None
        return result.stdout.strip() if result.returncode == 0 else None

    commit = query("rev-parse", "HEAD")
    status = query("status", "--porcelain", "--untracked-files=no")
    identity_source = "git"
    if commit is None:
        marker = ROOT / "CODEX_SOURCE_COMMIT"
        try:
            marked_commit = marker.read_text(encoding="ascii").strip()
        except (OSError, UnicodeError):
            marked_commit = ""
        if re.fullmatch(r"[0-9a-fA-F]{40}", marked_commit):
            commit = marked_commit.lower()
            identity_source = "git_archive_marker"
    return {
        "commit": commit,
        "branch": query("branch", "--show-current"),
        "tracked_worktree_clean": status == "" if status is not None else None,
        "identity_source": identity_source if commit is not None else None,
    }


def write_prelaunch_provenance(
    run_dir: Path,
    command: list[str],
    *,
    metadata: dict[str, Any] | None = None,
    cwd: Path = ROOT,
    launch_environment: dict[str, str] | None = None,
) -> Path:
    """Write an append-only attempt record before the external process starts."""
    attempts = run_dir / "command_attempts"
    attempts.mkdir(parents=True, exist_ok=True)
    ordinal = 1
    while (attempts / f"attempt_{ordinal:04d}.json").exists():
        ordinal += 1
    payload = {
        "format": "rrea_prelaunch_command_v2",
        "attempt": ordinal,
        "command": redact_command_for_provenance(command),
        "cwd": str(cwd.resolve()),
        "git": _git_identity(),
        "environment": {
            key: (launch_environment or os.environ)[key]
            for key in (
                "SLURM_JOB_ID",
                "SLURM_NTASKS",
                "SLURM_CPUS_PER_TASK",
                "OMP_NUM_THREADS",
                "OMP_DYNAMIC",
                "OMP_PLACES",
                "OMP_PROC_BIND",
                "RREA_TRANSPORT_PHASE_TRACE",
            )
            if key in (launch_environment or os.environ)
        },
        "metadata": metadata or {},
    }
    attempt_path = attempts / f"attempt_{ordinal:04d}.json"
    encoded = json.dumps(payload, indent=2, sort_keys=True) + "\n"
    attempt_path.write_text(encoded, encoding="utf-8")
    primary = run_dir / "command.json"
    if not primary.exists():
        primary.write_text(encoded, encoding="utf-8")
    return attempt_path


def run_command(
    command: list[str],
    run_dir: Path,
    cpus_per_rank: int,
    *,
    provenance: dict[str, Any] | None = None,
    completion_artifacts_to_invalidate: Iterable[str] = (),
) -> None:
    env = os.environ.copy()
    if cpus_per_rank > 0:
        env["OMP_NUM_THREADS"] = str(cpus_per_rank)
    attempt_path = write_prelaunch_provenance(
        run_dir,
        command,
        metadata=provenance,
        launch_environment=env,
    )
    # A killed continuation must never inherit a previous successful exit or
    # finalization marker.  Invalidate completion state only after the new
    # immutable attempt record exists, and identify the active attempt before
    # launching the external process.
    for relative_name in ("command_exit.json", *completion_artifacts_to_invalidate):
        artifact = run_dir / relative_name
        if artifact.exists():
            if _is_link_or_reparse(artifact) or not artifact.is_file():
                raise SystemExit(f"refusing to invalidate unsafe completion artifact: {artifact}")
            artifact.unlink()
    in_progress_path = run_dir / "command_in_progress.json"
    attempt_reference = attempt_path.relative_to(run_dir).as_posix()
    in_progress_path.write_text(
        json.dumps(
            {
                "format": "rrea_command_in_progress_v1",
                "attempt_record": attempt_reference,
                "attempt_record_sha256": sha256_file(attempt_path),
            },
            indent=2,
            sort_keys=True,
        )
        + "\n",
        encoding="utf-8",
    )
    with (run_dir / "stdout.txt").open("a", encoding="utf-8") as stdout, (
        run_dir / "stderr.txt"
    ).open("a", encoding="utf-8") as stderr:
        result = subprocess.run(
            command,
            cwd=ROOT,
            env=env,
            stdout=stdout,
            stderr=stderr,
            text=True,
            check=False,
        )
    exit_payload = {
        "format": "rrea_command_exit_v1",
        "attempt_record": attempt_reference,
        "attempt_record_sha256": sha256_file(attempt_path),
        "returncode": result.returncode,
    }
    encoded_exit = json.dumps(exit_payload, indent=2, sort_keys=True) + "\n"
    exit_path = attempt_path.with_name(
        attempt_path.name.replace("attempt_", "exit_", 1)
    )
    exit_path.write_text(encoded_exit, encoding="utf-8")
    (run_dir / "command_exit.json").write_text(encoded_exit, encoding="utf-8")
    in_progress_path.unlink(missing_ok=True)
    if result.returncode != 0:
        raise SystemExit(f"WarpX failed with exit {result.returncode}; see {run_dir}")
