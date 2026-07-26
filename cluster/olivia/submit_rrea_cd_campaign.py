#!/usr/bin/env python3
"""Plan, or explicitly submit, the approved production-path RREA campaigns.

This file is orchestration only.  Every case invokes the one canonical
``slurm_rrea_profiled_video_capture.sbatch`` launcher; it never constructs a
WarpX command or implements a second simulation path.  Planning is the default
and has no cluster side effects.  Submission requires ``--submit`` plus a
recorded authorization note and performs the required quota checks first.
"""

from __future__ import annotations

import argparse
import functools
import hashlib
import json
import math
import os
import re
import shlex
import subprocess
import sys
from dataclasses import asdict, dataclass
from pathlib import Path, PurePosixPath


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))

from rrea_cd_contract import (  # noqa: E402
    CD_ALL_PHYSICS_10US_E0_KV_PER_M,
    CD_ALL_PHYSICS_10US_DT_ANCHOR_E0_KV_PER_M,
    CD_ALL_PHYSICS_10US_EARLY_FRAMES,
    CD_ALL_PHYSICS_10US_GEOMETRY_E0_KV_PER_M,
    CD_ALL_PHYSICS_10US_LABEL,
    CD_ALL_PHYSICS_10US_LATE_FRAMES,
    CD_ALL_PHYSICS_10US_SCOPE,
    CD_ALL_PHYSICS_10US_STOP_TIME_S,
    CD_ALL_PHYSICS_10US_VIDEO_NR,
    CD_ALL_PHYSICS_10US_VIDEO_NZ,
    CD_ALL_PHYSICS_CONFIRM_100K_IDS,
    CD_ALL_PHYSICS_CONFIRM_200K_IDS,
    CD_ALL_PHYSICS_ENGINEERING_IDS,
    CD_COHORT_CONFIRMATORY_100K,
    CD_COHORT_CONFIRMATORY_200K,
    CD_COHORT_ENGINEERING,
    CD_CONFIRMATORY_GEOMETRY_VARIANTS,
    CD_ENGINEERING_GEOMETRY_VARIANTS,
    CD_ESCALATED_SEED_COUNT,
    CD_INITIAL_SEED_COUNT,
    canonical_cd_campaign_control_contract,
    cd_campaign_runtime_source_set,
    cd_all_physics_cohort_name,
    cd_population_ceilings,
    cd_seed_design,
    validate_cd_all_physics_10us_controls,
)
from rrea_file_integrity import (  # noqa: E402
    canonical_json_sha256 as _canonical_sha256,
    sha256_file,
)
from rrea_run_support import (  # noqa: E402
    DEFAULT_BASE_INPUT,
    DEFAULT_POPULATION_CONTROL_INTERVAL,
    SCHEMA6_TRANSPORT_MODEL,
    required_time_steps,
)
from rrea_cd_report_analysis import certificate_sources_are_eligible  # noqa: E402
from rrea_profiled_atmosphere import (  # noqa: E402
    DEFAULT_DENSITY_PROFILE,
    DEFAULT_FIELD_PROFILE,
    build_cd_plane_z_m,
    coleman_dwyer_profile_reference,
    load_density_ratio_profile,
    load_field_profile,
    load_threshold_profile,
)

CANONICAL_SBATCH = ROOT / "cluster/olivia/slurm_rrea_profiled_video_capture.sbatch"
DEFAULT_REMOTE_ROOT = Path(
    os.environ.get("REMOTE_ROOT", "/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke")
)
INITIAL_DT_NS = (2.5, 1.25, 0.625)
DT_MATRIX_CD_E0_KV_M = CD_ALL_PHYSICS_10US_DT_ANCHOR_E0_KV_PER_M
GEOMETRY_E0_KV_M = CD_ALL_PHYSICS_10US_GEOMETRY_E0_KV_PER_M
E0_SCAN_KV_M = CD_ALL_PHYSICS_10US_E0_KV_PER_M
CAMPAIGN_PLAN_FORMAT = "rrea_cd_all_physics_10us_campaign_plan_v1"
CAMPAIGN_PLAN_CONTRACT_FORMAT = "rrea_cd_all_physics_10us_campaign_plan_contract_v1"
COHORT_REALIZATION_IDS = {
    CD_COHORT_ENGINEERING: CD_ALL_PHYSICS_ENGINEERING_IDS,
    CD_COHORT_CONFIRMATORY_100K: CD_ALL_PHYSICS_CONFIRM_100K_IDS,
    CD_COHORT_CONFIRMATORY_200K: CD_ALL_PHYSICS_CONFIRM_200K_IDS,
}
STAGE_DEFAULT_COHORT = {
    "dt-matrix": CD_COHORT_ENGINEERING,
    "geometry": CD_COHORT_ENGINEERING,
    "e0-scan": CD_COHORT_CONFIRMATORY_100K,
    "stats-escalation": CD_COHORT_CONFIRMATORY_200K,
}
STAGE_ALLOWED_COHORTS = {
    "dt-matrix": frozenset({CD_COHORT_ENGINEERING}),
    # A fixed-ten geometry escalation is deliberately a fresh 100k cohort.
    "geometry": frozenset({CD_COHORT_ENGINEERING, CD_COHORT_CONFIRMATORY_100K}),
    "e0-scan": frozenset({CD_COHORT_CONFIRMATORY_100K}),
    "stats-escalation": frozenset({CD_COHORT_CONFIRMATORY_200K}),
}
LOCAL_CANONICAL_MANIFEST = ROOT / "rrea_transport_tables/schema6/production/manifest.json"

_ALL_PHYSICS_BASE_EXACT = {
    "rrea.transport_model": SCHEMA6_TRANSPORT_MODEL,
    "rrea.field_solver_owner": "AMReX_WarpX",
    "rrea.field_update_method": "implicit_conductivity_poisson",
    "rrea.initial_field_owner": "cxx_rrea_field_initializer",
    "warpx.do_electrostatic": "labframe",
    "warpx.poisson_solver": "multigrid",
    "algo.particle_shape": "1",
    "rrea_electrons.species_type": "electron",
    "rrea_photons.species_type": "photon",
    "rrea_positrons.species_type": "positron",
}
_ALL_PHYSICS_BASE_TRUE = {
    "rrea.enable",
    "rrea.photon_feedback",
    "rrea.enable_positron_transport",
    "rrea.transport_strict_guards",
    "rrea.replace_warpx_poisson",
    "rrea.event_diagnostics",
    "rrea.use_div_j_fallback",
}
_ALL_PHYSICS_BASE_FALSE = {
    "rrea.particle_external_field_allowed",
    "rrea.python_field_overwrite_allowed",
    "rrea_electrons.do_not_deposit",
    "rrea_electrons.do_resampling",
    "rrea_photons.do_resampling",
    "rrea_positrons.do_not_deposit",
    "rrea_positrons.do_resampling",
}
_ALL_PHYSICS_BASE_SPECIES = {
    "rrea_electrons",
    "rrea_photons",
    "rrea_positrons",
}


@dataclass(frozen=True)
class CampaignExecutionInputs:
    repo_root: PurePosixPath
    warpx_exe: PurePosixPath
    warpx_executable_sha256: str
    manifest: PurePosixPath
    manifest_sha256: str
    canonical_sbatch_sha256: str
    runner_source_set_sha256: str
    base_input_sha256: str
    field_profile_sha256: str
    density_profile_sha256: str
    threshold_profile_sha256: str


@dataclass(frozen=True)
class CampaignCase:
    case_id: str
    stage: str
    e0_kv_per_m: float
    dt_ns: float
    realization_id: int
    domain_radius_m: float = 1200.0
    n_cell_r: int = 240
    field_taper_r_start_m: float | None = None
    field_taper_r_end_m: float | None = None
    restart_checkpoint: str | None = None
    output_case_id: str | None = None
    seed_escalation_reason: str | None = None
    authenticated_scratch_out: str | None = None
    attempt_history: tuple[str, ...] = ()


def _number_label(value: float) -> str:
    return f"{value:g}".replace(".", "p")


def _validate_remote_root(path: Path) -> PurePosixPath:
    text = str(path).replace("\\", "/")
    pure = PurePosixPath(text)
    if (
        not text.startswith("/")
        or pure == PurePosixPath("/")
        or ".." in pure.parts
        or any(character in text for character in (",", "\n", "\r", "\x00"))
    ):
        raise ValueError("--remote-root must be an absolute, non-root POSIX path")
    return pure


def _resolve_existing_remote_file(path: Path, *, option: str) -> PurePosixPath:
    """Return the canonical target path recorded by the production runner."""

    pure = _validate_remote_root(path)
    try:
        resolved = Path(str(pure)).resolve(strict=True)
    except (OSError, RuntimeError) as exc:
        raise ValueError(f"{option} cannot be resolved: {pure}: {exc}") from exc
    if not resolved.is_file():
        raise ValueError(f"{option} is not a regular file: {resolved}")
    return _validate_remote_root(resolved)


def _validate_export_value(name: str, value: str) -> str:
    if any(character in value for character in (",", "\n", "\r", "\x00")):
        raise ValueError(f"{name} contains a character unsafe for Slurm --export")
    return value


def _validated_sha256(name: str, value: str | None) -> str:
    if not isinstance(value, str) or not re.fullmatch(r"[0-9a-fA-F]{64}", value):
        raise ValueError(f"{name} must be 64 hexadecimal characters")
    return value.lower()


def _deck_bool(value: str) -> bool | None:
    normalized = value.strip().strip("\"'").lower()
    if normalized in {"1", "true", "yes", "on", "enable", "enabled"}:
        return True
    if normalized in {"0", "false", "no", "off", "disable", "disabled"}:
        return False
    return None


def _validate_all_physics_base_input(path: Path) -> dict[str, str]:
    """Require the runner-owned deck to keep the full coupled physics path on."""

    try:
        lines = path.read_text(encoding="utf-8").splitlines()
    except (OSError, UnicodeError) as exc:
        raise ValueError(f"cannot read runner-owned base input {path}: {exc}") from exc
    assignments: dict[str, str] = {}
    duplicates: set[str] = set()
    for raw_line in lines:
        line = raw_line.split("#", maxsplit=1)[0].strip()
        if not line or "=" not in line:
            continue
        key, value = (piece.strip() for piece in line.split("=", maxsplit=1))
        if not key or not value:
            continue
        if key in assignments:
            duplicates.add(key)
        assignments[key] = value

    protected = (
        set(_ALL_PHYSICS_BASE_EXACT)
        | _ALL_PHYSICS_BASE_TRUE
        | _ALL_PHYSICS_BASE_FALSE
        | {"particles.species_names"}
    )
    duplicate_protected = sorted(duplicates & protected)
    if duplicate_protected:
        raise ValueError(
            f"runner-owned base input repeats protected all-physics keys: {duplicate_protected}"
        )
    missing = sorted(protected - set(assignments))
    if missing:
        raise ValueError(f"runner-owned base input lacks all-physics keys: {missing}")

    for key, expected in _ALL_PHYSICS_BASE_EXACT.items():
        observed = assignments[key].strip().strip("\"'")
        if observed != expected:
            raise ValueError(f"runner-owned base input requires {key}={expected}, got {observed!r}")
    for key in sorted(_ALL_PHYSICS_BASE_TRUE):
        if _deck_bool(assignments[key]) is not True:
            raise ValueError(f"runner-owned base input requires {key}=1")
    for key in sorted(_ALL_PHYSICS_BASE_FALSE):
        if _deck_bool(assignments[key]) is not False:
            raise ValueError(f"runner-owned base input requires {key}=0")

    species = set(shlex.split(assignments["particles.species_names"]))
    if species != _ALL_PHYSICS_BASE_SPECIES:
        raise ValueError(
            "runner-owned base input must define exactly the electron, photon, "
            f"and positron species; got {sorted(species)}"
        )

    forbidden_debug = sorted(
        key
        for key in assignments
        if key.startswith("rrea.debug_") or key.startswith("rrea.debug_transport_sensitivity_")
    )
    if forbidden_debug:
        raise ValueError(
            "runner-owned all-physics base input may not contain debug or "
            f"sensitivity controls: {forbidden_debug}"
        )
    for key in (
        "rrea.hard_moller_mfp_scale",
        "rrea.electron_collision_loss_scale",
        "rrea.electron_scattering_theta_scale",
    ):
        if key not in assignments:
            continue
        try:
            scale = float(assignments[key])
        except ValueError as exc:
            raise ValueError(f"runner-owned base input has nonnumeric {key}") from exc
        if not math.isfinite(scale) or scale != 1.0:
            raise ValueError(f"runner-owned base input requires {key}=1.0")
    return assignments


def _require_resume_campaign_id(document: dict, campaign_id: str) -> None:
    contract = document.get("authenticated_plan_contract")
    if (
        document.get("campaign_id") != campaign_id
        or not isinstance(contract, dict)
        or contract.get("campaign_id") != campaign_id
    ):
        raise ValueError(
            "restart source plan campaign_id differs from the requested campaign"
        )


def _execution_inputs_from_args(
    args: argparse.Namespace,
) -> CampaignExecutionInputs:
    remote_root = _validate_remote_root(args.remote_root)
    repo_root = _validate_remote_root(
        args.repo_root
        if args.repo_root is not None
        else Path(str(remote_root / "repo_amrex_latest"))
    )
    if args.warpx_exe is None:
        raise ValueError("--warpx-exe (or RREA_WARPX_EXE) is required for an authenticated plan")
    warpx_exe = _resolve_existing_remote_file(args.warpx_exe, option="--warpx-exe")
    # The production driver resolves symlinks before writing command.json.
    # Resolve here as well so the authenticated plan and observed run contract
    # name the same immutable manifest file.
    manifest = _resolve_existing_remote_file(args.manifest, option="--manifest")
    warpx_sha = _validated_sha256("--warpx-executable-sha256", args.warpx_executable_sha256)
    manifest_sha = _validated_sha256("--manifest-sha256", args.manifest_sha256)
    if not LOCAL_CANONICAL_MANIFEST.is_file():
        raise ValueError(f"canonical schema-6 manifest is missing: {LOCAL_CANONICAL_MANIFEST}")
    local_manifest_sha = sha256_file(LOCAL_CANONICAL_MANIFEST)
    if local_manifest_sha != manifest_sha:
        raise ValueError("--manifest-sha256 does not match the local frozen production manifest")
    _validate_all_physics_base_input(DEFAULT_BASE_INPUT)
    field = load_field_profile(DEFAULT_FIELD_PROFILE)
    density = load_density_ratio_profile(DEFAULT_DENSITY_PROFILE)
    threshold = load_threshold_profile(DEFAULT_DENSITY_PROFILE)
    return CampaignExecutionInputs(
        repo_root=repo_root,
        warpx_exe=warpx_exe,
        warpx_executable_sha256=warpx_sha,
        manifest=manifest,
        manifest_sha256=manifest_sha,
        canonical_sbatch_sha256=sha256_file(CANONICAL_SBATCH),
        runner_source_set_sha256=cd_campaign_runtime_source_set(ROOT)["source_set_sha256"],
        base_input_sha256=sha256_file(DEFAULT_BASE_INPUT),
        field_profile_sha256=field.sha256,
        density_profile_sha256=density.sha256,
        threshold_profile_sha256=threshold.sha256,
    )


def _validate_seed_escalation_reason(reason: str | None) -> str | None:
    if reason is None:
        return None
    if len(reason) > 240 or not re.fullmatch(r"[A-Za-z0-9 ._:/+%()'-]+", reason):
        raise ValueError(
            "--seed-escalation-reason must be at most 240 characters and use "
            "only export-safe letters, digits, spaces, and ._:/+%()'-"
        )
    return reason


def _validate_memory_review_evidence(evidence: str | None) -> str | None:
    if evidence is None:
        return None
    evidence = evidence.strip()
    if (
        not evidence
        or len(evidence) > 240
        or not re.fullmatch(r"[A-Za-z0-9 ._:/+%()#'-]+", evidence)
    ):
        raise ValueError(
            "--memory-review-evidence must be a non-empty, at-most-240-character "
            "reference using only export-safe text"
        )
    return evidence


def _validate_dt_rungs(dt_rungs_ns: tuple[float, ...] | None) -> tuple[float, ...]:
    """Return a canonical descending subset of the 2.5 ns halving ladder."""

    values = INITIAL_DT_NS if dt_rungs_ns is None else dt_rungs_ns
    if not values:
        raise ValueError("the timestep matrix requires at least one dt rung")
    if any(not math.isfinite(value) or value <= 0.0 for value in values):
        raise ValueError("every dt rung must be finite and positive")
    if len(set(values)) != len(values):
        raise ValueError("dt rungs must be unique")
    for value in values:
        ratio = INITIAL_DT_NS[0] / value
        exponent = round(math.log2(ratio))
        if exponent < 0 or not math.isclose(
            ratio,
            2.0**exponent,
            rel_tol=0.0,
            abs_tol=1.0e-12,
        ):
            raise ValueError("dt rungs must belong to the 2.5 ns / 2^n halving ladder")
    return tuple(sorted(values, reverse=True))


def _validate_all_physics_case(case: CampaignCase) -> None:
    if case.e0_kv_per_m not in CD_ALL_PHYSICS_10US_E0_KV_PER_M:
        raise ValueError(f"{case.case_id}: E0 is outside the authenticated scope")
    seed_count = _case_seed_count(case)
    cd_all_physics_cohort_name(case.realization_id, seed_count)
    cd_seed_design(seed_count, case.seed_escalation_reason)


def _case_seed_count(case: CampaignCase) -> int:
    if case.realization_id in CD_ALL_PHYSICS_CONFIRM_200K_IDS:
        return CD_ESCALATED_SEED_COUNT
    if (
        case.realization_id in CD_ALL_PHYSICS_ENGINEERING_IDS
        or case.realization_id in CD_ALL_PHYSICS_CONFIRM_100K_IDS
    ):
        return CD_INITIAL_SEED_COUNT
    raise ValueError(f"{case.case_id}: realization is outside a fixed campaign cohort")


def _validate_geometry_certificate_schema(certificate: dict) -> None:
    partial = certificate.get("status") == "PASS_PARTIAL_RESOURCE_LIMIT"
    accepted_dt_s = certificate.get("accepted_dt_s")
    if (
        not isinstance(accepted_dt_s, (int, float))
        or isinstance(accepted_dt_s, bool)
        or not math.isfinite(float(accepted_dt_s))
        or float(accepted_dt_s) <= 0.0
    ):
        raise ValueError("geometry certificate accepted_dt_s is not positive")
    expected_geometry = {
        "radial_domains_m": [1200.0, 2400.0],
        "production_taper_domain_m": 10000.0,
        "production_taper_start_end_m": [2000.0, 10000.0],
        "e0_peak_kv_per_m": list(CD_ALL_PHYSICS_10US_GEOMETRY_E0_KV_PER_M),
    }
    if certificate.get("required_geometry") != expected_geometry:
        raise ValueError("geometry certificate does not contain the exact all-physics geometry")
    expected_reason_codes = ["E119_ALL_PHYSICS_RESOURCE_LIMIT"] if partial else []
    if certificate.get("reason_codes") != expected_reason_codes:
        raise ValueError("geometry certificate reason codes do not match its status")
    if certificate.get("resource_limited_e0_peak_kv_per_m") != ([119.0] if partial else []):
        raise ValueError("geometry certificate resource-limited field is invalid")
    if certificate.get("covered_e0_peak_kv_per_m") != ([105.0] if partial else [105.0, 119.0]):
        raise ValueError("geometry certificate covered-field list is invalid")
    if certificate.get("lower_field_progression_authorized") is not True:
        raise ValueError("geometry certificate does not authorize progression")
    entries = certificate.get("entries")
    if not isinstance(entries, list) or len(entries) != 2:
        raise ValueError("geometry certificate must contain E105 and E119")
    seen_e0: set[float] = set()
    allowed_realization_sets = {
        frozenset(CD_ALL_PHYSICS_ENGINEERING_IDS),
        frozenset(CD_ALL_PHYSICS_CONFIRM_100K_IDS),
    }
    for index, entry in enumerate(entries):
        if not isinstance(entry, dict):
            raise ValueError(f"geometry certificate entry {index} is not an object")
        e0 = entry.get("e0_peak_kv_per_m")
        if e0 not in CD_ALL_PHYSICS_10US_GEOMETRY_E0_KV_PER_M or e0 in seen_e0:
            raise ValueError("geometry certificate entries do not match E105/E119")
        seen_e0.add(float(e0))
        if partial and e0 == 119.0:
            expected_resource_entry = {
                "e0_peak_kv_per_m": 119.0,
                "status": "INCONCLUSIVE_RESOURCE_LIMIT",
                "seed_count": None,
                "seed_design": None,
                "seed_escalation_reason": None,
                "realization_cohort": None,
                "radial_boundary": None,
                "production_taper": None,
            }
            if entry != expected_resource_entry:
                raise ValueError("partial geometry certificate has an invalid E119 entry")
            continue
        if entry.get("status") != "PASS":
            raise ValueError("geometry certificate covered entry is not PASS")
        if (
            entry.get("seed_count") != CD_INITIAL_SEED_COUNT
            or entry.get("seed_design") != cd_seed_design(CD_INITIAL_SEED_COUNT, None)
            or entry.get("seed_escalation_reason") not in (None, "")
        ):
            raise ValueError("geometry certificate entry is outside all-physics scope")
        comparison_realizations: list[frozenset[int]] = []
        for name in ("radial_boundary", "production_taper"):
            comparison = entry.get(name)
            if not isinstance(comparison, dict) or comparison.get("status") != "PASS":
                raise ValueError(f"geometry certificate {name} comparison is not PASS")
            if (
                comparison.get("e0_peak_kv_per_m") != e0
                or comparison.get("dt_s") != accepted_dt_s
                or comparison.get("all_source_ensembles_locally_eligible") is not True
            ):
                raise ValueError(f"geometry certificate {name} comparison contract drifted")
            realizations = comparison.get("matched_realizations")
            if not isinstance(realizations, list):
                raise ValueError(f"geometry certificate {name} lacks matched realizations")
            try:
                realization_set = frozenset(int(item) for item in realizations)
            except (TypeError, ValueError) as exc:
                raise ValueError(f"geometry certificate {name} has invalid realizations") from exc
            if (
                len(realization_set) != len(realizations)
                or realization_set not in allowed_realization_sets
            ):
                raise ValueError(f"geometry certificate {name} does not use one fixed cohort")
            comparison_realizations.append(realization_set)
        if len(set(comparison_realizations)) != 1:
            raise ValueError("geometry certificate radial/taper comparisons mix cohorts")
        realization_set = comparison_realizations[0]
        expected_cohort_name = (
            "engineering"
            if realization_set == frozenset(CD_ALL_PHYSICS_ENGINEERING_IDS)
            else "confirmatory_100k"
        )
        expected_cohort = {
            "name": expected_cohort_name,
            "complete": True,
            "definitive": expected_cohort_name == "confirmatory_100k",
            "realization_ids": sorted(realization_set),
            "expected_realization_ids": sorted(realization_set),
            "reason": None,
        }
        if entry.get("realization_cohort") != expected_cohort:
            raise ValueError(
                "geometry certificate cohort metadata differs from its matched realizations"
            )
    if seen_e0 != set(CD_ALL_PHYSICS_10US_GEOMETRY_E0_KV_PER_M):
        raise ValueError("geometry certificate is missing E105 or E119")


def _load_geometry_certificate(path: Path, expected_file_sha256: str) -> dict:
    key = "geometry_certificate"
    if not re.fullmatch(r"[0-9a-fA-F]{64}", expected_file_sha256 or ""):
        raise ValueError(f"{key} certificate file SHA-256 must be 64 hexadecimal characters")
    if not path.is_file():
        raise ValueError(f"missing {key} certificate file: {path}")
    raw = path.read_bytes()
    observed_file_sha = hashlib.sha256(raw).hexdigest()
    if observed_file_sha != expected_file_sha256.lower():
        raise ValueError(
            f"{key} certificate file SHA mismatch: expected "
            f"{expected_file_sha256}, got {observed_file_sha}"
        )
    document = json.loads(raw)
    if not isinstance(document, dict):
        raise ValueError(f"{key} certificate must be one JSON object")
    certificate = document
    if certificate.get("format") != "rrea_cd_geometry_certificate_v1":
        raise ValueError(f"{key} certificate has the wrong format")
    digest = certificate.get("certificate_sha256")
    body = {name: value for name, value in certificate.items() if name != "certificate_sha256"}
    if not isinstance(digest, str) or digest != _canonical_sha256(body):
        raise ValueError(f"{key} certificate payload authentication failed")
    if certificate.get("status") not in {
        "PASS",
        "PASS_PARTIAL_RESOURCE_LIMIT",
    }:
        raise ValueError(f"{key} certificate is not a progression PASS")
    transfer_digest = certificate.get("transfer_contract_sha256")
    if not isinstance(transfer_digest, str) or not re.fullmatch(r"[0-9a-f]{64}", transfer_digest):
        raise ValueError(f"{key} certificate lacks a valid transfer-contract SHA-256")
    eligibility_evidence = certificate.get("source_eligibility_evidence")
    eligibility_digest = certificate.get("source_eligibility_evidence_sha256")
    if (
        certificate.get("all_source_ensembles_locally_eligible") is not True
        or not isinstance(eligibility_evidence, dict)
        or eligibility_evidence.get("format") != "rrea_cd_certificate_source_eligibility_v1"
        or not isinstance(eligibility_evidence.get("comparisons"), list)
        or not eligibility_evidence["comparisons"]
        or not isinstance(eligibility_digest, str)
        or eligibility_digest != _canonical_sha256(eligibility_evidence)
        or not certificate_sources_are_eligible(certificate)
    ):
        raise ValueError(f"{key} certificate lacks authenticated eligible-source evidence")
    _validate_geometry_certificate_schema(certificate)
    return certificate


def _load_canonical_stage_plan(
    path: Path,
    expected_file_sha256: str,
    *,
    campaign_id: str,
    stage: str,
    cohort: str,
) -> dict:
    if not re.fullmatch(r"[0-9a-fA-F]{64}", expected_file_sha256 or ""):
        raise ValueError("canonical stage-plan file SHA-256 must be 64 hexadecimal characters")
    if not path.is_file():
        raise ValueError(f"missing canonical stage plan: {path}")
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != expected_file_sha256.lower():
        raise ValueError("canonical stage-plan file SHA mismatch")
    document = json.loads(raw)
    contract = document.get("authenticated_plan_contract") if isinstance(document, dict) else None
    if (
        not isinstance(document, dict)
        or document.get("format") != CAMPAIGN_PLAN_FORMAT
        or document.get("campaign_scope") != CD_ALL_PHYSICS_10US_SCOPE
        or document.get("campaign_id") != campaign_id
        or document.get("stage") != stage
        or document.get("plan_role") != "canonical"
        or document.get("cohort") != cohort
        or not isinstance(contract, dict)
        or contract.get("format") != CAMPAIGN_PLAN_CONTRACT_FORMAT
        or contract.get("campaign_id") != campaign_id
        or contract.get("stage") != stage
        or contract.get("plan_role") != "canonical"
        or contract.get("cohort") != cohort
        or contract.get("cases") != document.get("cases")
        or document.get("plan_contract_sha256") != _canonical_sha256(contract)
    ):
        raise ValueError("canonical stage-plan contract is invalid")
    return {
        "document": document,
        "file_sha256": expected_file_sha256.lower(),
        "plan_contract_sha256": document["plan_contract_sha256"],
    }


def _require_exact_canonical_case_records(
    parent: dict,
    expected_records: list[dict],
    *,
    label: str,
) -> None:
    """Reject an incomplete or drifted canonical parent before submission."""

    document = parent.get("document")
    if not isinstance(document, dict) or document.get("cases") != expected_records:
        raise ValueError(f"{label} differs from the exact complete stage/cohort case contract")


def _case(
    *,
    stage: str,
    e0_kv_per_m: float,
    dt_ns: float,
    realization_id: int,
    domain_radius_m: float = 1200.0,
    n_cell_r: int = 240,
    field_taper_r_start_m: float | None = None,
    field_taper_r_end_m: float | None = None,
    restart_checkpoint: str | None = None,
    output_case_id: str | None = None,
    seed_escalation_reason: str | None = None,
    authenticated_scratch_out: str | None = None,
    attempt_history: tuple[str, ...] = (),
) -> CampaignCase:
    seed_escalation_reason = _validate_seed_escalation_reason(seed_escalation_reason)
    prefix = {
        "dt-matrix": "dt",
        "geometry": "geometry",
        "e0-scan": "scan",
        "stats-escalation": "stats",
        "restart-resume": "restart",
    }[stage]
    source_tag = "cd"
    geometry_tag = f"_r{_number_label(domain_radius_m)}" + (
        f"_taper{_number_label(field_taper_r_start_m)}to{_number_label(field_taper_r_end_m)}"
        if field_taper_r_start_m is not None
        else ""
    )
    seed_count = (
        CD_ESCALATED_SEED_COUNT
        if realization_id in CD_ALL_PHYSICS_CONFIRM_200K_IDS
        else CD_INITIAL_SEED_COUNT
    )
    case_id = (
        f"{prefix}_{source_tag}_e{_number_label(e0_kv_per_m)}_"
        f"dt{_number_label(dt_ns)}ns{geometry_tag}_"
        f"seed{seed_count}_"
        f"r{realization_id:02d}"
    )
    case = CampaignCase(
        case_id=case_id,
        stage=stage,
        e0_kv_per_m=e0_kv_per_m,
        dt_ns=dt_ns,
        realization_id=realization_id,
        domain_radius_m=domain_radius_m,
        n_cell_r=n_cell_r,
        field_taper_r_start_m=field_taper_r_start_m,
        field_taper_r_end_m=field_taper_r_end_m,
        restart_checkpoint=restart_checkpoint,
        output_case_id=output_case_id,
        seed_escalation_reason=seed_escalation_reason,
        authenticated_scratch_out=authenticated_scratch_out,
        attempt_history=attempt_history,
    )
    _validate_all_physics_case(case)
    return case


def build_cases(
    stage: str,
    *,
    realization_ids: tuple[int, ...] | None = None,
    cohort: str | None = None,
    accepted_dt_ns: float | None = None,
    dt_rungs_ns: tuple[float, ...] | None = None,
    target_e0_kv_per_m: float | None = None,
    seed_escalation_reason: str | None = None,
) -> list[CampaignCase]:
    """Return one explicit campaign stage; this function never submits it."""
    if stage not in STAGE_DEFAULT_COHORT:
        raise ValueError(f"unknown campaign stage {stage!r}")
    selected_cohort = cohort or STAGE_DEFAULT_COHORT[stage]
    if selected_cohort not in COHORT_REALIZATION_IDS:
        raise ValueError(f"unknown campaign cohort {selected_cohort!r}")
    if selected_cohort not in STAGE_ALLOWED_COHORTS[stage]:
        allowed = ", ".join(sorted(STAGE_ALLOWED_COHORTS[stage]))
        raise ValueError(
            f"{stage} does not permit cohort {selected_cohort!r}; allowed cohort(s): {allowed}"
        )
    cohort_ids = COHORT_REALIZATION_IDS[selected_cohort]
    if realization_ids is None:
        realization_ids = cohort_ids
    if not realization_ids or len(set(realization_ids)) != len(realization_ids):
        raise ValueError("realization ids must be a non-empty unique sequence")
    if not set(realization_ids).issubset(cohort_ids):
        raise ValueError(
            f"realization ids for {selected_cohort} must be selected from {list(cohort_ids)}"
        )
    seed_count = (
        CD_ESCALATED_SEED_COUNT
        if selected_cohort == CD_COHORT_CONFIRMATORY_200K
        else CD_INITIAL_SEED_COUNT
    )
    cd_seed_design(seed_count, seed_escalation_reason)
    cases: list[CampaignCase] = []
    if stage == "dt-matrix":
        dt_values = _validate_dt_rungs(dt_rungs_ns)
        for e0 in DT_MATRIX_CD_E0_KV_M:
            for dt_ns in dt_values:
                for realization in realization_ids:
                    cases.append(
                        _case(
                            stage=stage,
                            e0_kv_per_m=e0,
                            dt_ns=dt_ns,
                            realization_id=realization,
                            seed_escalation_reason=seed_escalation_reason,
                        )
                    )
    elif stage == "geometry":
        if accepted_dt_ns is None or not math.isfinite(accepted_dt_ns) or accepted_dt_ns <= 0:
            raise ValueError("geometry stage requires a finite positive accepted dt")
        # The engineering pass reuses the 1.2 km reference from the timestep
        # certificate and adds the two missing geometries.  If that three-run
        # comparison is too uncertain, the fixed confirmatory cohort must be
        # fresh at all three geometries; mixing 3-run and 10-run ensembles
        # would be optional stopping.
        geometry_variants = (
            CD_ENGINEERING_GEOMETRY_VARIANTS
            if selected_cohort == CD_COHORT_ENGINEERING
            else CD_CONFIRMATORY_GEOMETRY_VARIANTS
        )
        for e0 in GEOMETRY_E0_KV_M:
            for radius_m, n_cell_r, taper_start_m, taper_end_m in geometry_variants:
                for realization in realization_ids:
                    cases.append(
                        _case(
                            stage=stage,
                            e0_kv_per_m=e0,
                            dt_ns=accepted_dt_ns,
                            realization_id=realization,
                            domain_radius_m=radius_m,
                            n_cell_r=n_cell_r,
                            field_taper_r_start_m=taper_start_m,
                            field_taper_r_end_m=taper_end_m,
                            seed_escalation_reason=seed_escalation_reason,
                        )
                    )
    elif stage == "e0-scan":
        if accepted_dt_ns is None or not math.isfinite(accepted_dt_ns) or accepted_dt_ns <= 0:
            raise ValueError("e0-scan requires a finite positive accepted dt")
        for e0 in E0_SCAN_KV_M:
            for realization in realization_ids:
                cases.append(
                    _case(
                        stage=stage,
                        e0_kv_per_m=e0,
                        dt_ns=accepted_dt_ns,
                        realization_id=realization,
                        seed_escalation_reason=seed_escalation_reason,
                    )
                )
    elif stage == "stats-escalation":
        if accepted_dt_ns is None or not math.isfinite(accepted_dt_ns) or accepted_dt_ns <= 0:
            raise ValueError("stats-escalation requires a finite positive accepted dt")
        if target_e0_kv_per_m is None or not math.isfinite(target_e0_kv_per_m):
            raise ValueError("stats-escalation requires a finite target E0")
        if target_e0_kv_per_m not in CD_ALL_PHYSICS_10US_E0_KV_PER_M:
            raise ValueError("stats-escalation target E0 is outside campaign scope")
        for realization in realization_ids:
            cases.append(
                _case(
                    stage=stage,
                    e0_kv_per_m=target_e0_kv_per_m,
                    dt_ns=accepted_dt_ns,
                    realization_id=realization,
                    seed_escalation_reason=seed_escalation_reason,
                )
            )
    if len({case.case_id for case in cases}) != len(cases):
        raise AssertionError("campaign case ids are not unique")
    return cases


def build_restart_resume_cases(
    resume_document: dict,
    *,
    selected_case_ids: tuple[str, ...],
    source_plan_contract_sha256: str,
) -> list[CampaignCase]:
    if not re.fullmatch(r"[0-9a-f]{64}", source_plan_contract_sha256):
        raise ValueError("restart source plan contract SHA-256 is invalid")
    if not isinstance(resume_document, dict):
        raise ValueError("restart source plan must be the authenticated JSON object")
    records = {
        record["case_id"]: record
        for record in resume_document.get("cases", [])
        if isinstance(record, dict) and isinstance(record.get("case_id"), str)
    }
    if not selected_case_ids:
        raise ValueError("restart-resume requires at least one --resume-case-id")
    if len(set(selected_case_ids)) != len(selected_case_ids):
        raise ValueError("--resume-case-id values must be unique")
    missing = sorted(set(selected_case_ids) - set(records))
    if missing:
        raise ValueError(f"restart source plan lacks case ids: {missing}")
    cases = []
    for source_id in selected_case_ids:
        record = records[source_id]
        source_environment = record.get("environment")
        if not isinstance(source_environment, dict):
            raise ValueError(f"{source_id}: authenticated source plan lacks its environment")
        scratch_out = source_environment.get("PROFILED_VIDEO_SCRATCH_OUT")
        if not isinstance(scratch_out, str):
            raise ValueError(f"{source_id}: authenticated source plan lacks exact scratch output")
        scratch_path = _validate_remote_root(Path(scratch_out))
        previous_stop_s = float(source_environment.get("PROFILED_VIDEO_STOP_TIME_S", 0.0))
        if not math.isclose(
            previous_stop_s,
            CD_ALL_PHYSICS_10US_STOP_TIME_S,
            rel_tol=0.0,
            abs_tol=1.0e-18,
        ):
            raise ValueError(f"{source_id}: restart source did not target exactly 10 us")
        prior_history = record.get("attempt_history", [])
        if not isinstance(prior_history, (list, tuple)) or any(
            not isinstance(item, str) or not re.fullmatch(r"[0-9a-f]{64}", item)
            for item in prior_history
        ):
            raise ValueError(f"{source_id}: invalid authenticated attempt history")
        cases.append(
            _case(
                stage="restart-resume",
                e0_kv_per_m=float(record["e0_kv_per_m"]),
                dt_ns=float(record["dt_ns"]),
                realization_id=int(record["realization_id"]),
                domain_radius_m=float(record.get("domain_radius_m", 1200.0)),
                n_cell_r=int(record.get("n_cell_r", 240)),
                field_taper_r_start_m=record.get("field_taper_r_start_m"),
                field_taper_r_end_m=record.get("field_taper_r_end_m"),
                restart_checkpoint="auto",
                output_case_id=str(record.get("output_case_id") or source_id),
                seed_escalation_reason=record.get("seed_escalation_reason"),
                authenticated_scratch_out=str(scratch_path),
                attempt_history=tuple(prior_history) + (source_plan_contract_sha256,),
            )
        )
    return cases


def case_environment(
    case: CampaignCase,
    *,
    campaign_id: str,
    remote_root: Path,
    execution_inputs: CampaignExecutionInputs | None = None,
) -> dict[str, str]:
    _validate_all_physics_case(case)
    remote_root_posix = _validate_remote_root(remote_root)
    dt_s = case.dt_ns * 1.0e-9
    checkpoint_interval = max(1, round(5.0e-6 / dt_s))
    output_case_id = case.output_case_id or case.case_id
    environment = {
        "REMOTE_ROOT": str(remote_root_posix),
        "PROFILED_VIDEO_E0_KV_PER_M": f"{case.e0_kv_per_m:.17g}",
        "PROFILED_VIDEO_DT_S": f"{dt_s:.17g}",
        "PROFILED_VIDEO_STOP_TIME_S": f"{CD_ALL_PHYSICS_10US_STOP_TIME_S:.17g}",
        "PROFILED_VIDEO_CAPTURE_FINAL_TIME_S": "1e-5",
        "PROFILED_VIDEO_SEED_SOURCE_MODEL": "coleman_dwyer_7p2mev",
        "PROFILED_VIDEO_SEED_REALIZATION_ID": str(case.realization_id),
        "PROFILED_VIDEO_CHANNEL_RADIUS_M": "42",
        "PROFILED_VIDEO_TRANSPORT_RNG_SEED": str(7_000_001 + case.realization_id),
        "PROFILED_VIDEO_POPULATION_TARGET": "0",
        "PROFILED_VIDEO_CHECKPOINT_INT": str(checkpoint_interval),
        "PROFILED_VIDEO_EARLY_FRAMES": str(CD_ALL_PHYSICS_10US_EARLY_FRAMES),
        "PROFILED_VIDEO_LATE_FRAMES": str(CD_ALL_PHYSICS_10US_LATE_FRAMES),
        "PROFILED_VIDEO_NR": str(CD_ALL_PHYSICS_10US_VIDEO_NR),
        "PROFILED_VIDEO_NZ": str(CD_ALL_PHYSICS_10US_VIDEO_NZ),
        "PROFILED_VIDEO_REMOTE_RENDER": "0",
        "PROFILED_VIDEO_OMP_THREADS": "1",
        "PROFILED_VIDEO_TRANSPORT_OMP_THREADS": "2",
        "PROFILED_VIDEO_FLUID_OMP_THREADS": "2",
        "PROFILED_VIDEO_MAX_GRID_SIZE": "64",
        "PROFILED_VIDEO_DOMAIN_RADIUS_M": f"{case.domain_radius_m:.17g}",
        "PROFILED_VIDEO_N_CELL_R": str(case.n_cell_r),
        "PROFILED_VIDEO_N_CELL_Z": "1000",
        "PROFILED_VIDEO_SCRATCH_OUT": (
            case.authenticated_scratch_out
            if case.authenticated_scratch_out is not None
            else str(
                remote_root_posix / "runs/rrea_cd_campaign_work" / campaign_id / output_case_id
            )
        ),
    }
    ceilings = _case_population_ceilings(case)
    environment.update(
        {
            "PROFILED_VIDEO_MAX_ELECTRON_MACROS": str(ceilings["electron"]),
            "PROFILED_VIDEO_MAX_PHOTON_MACROS": str(ceilings["photon"]),
            "PROFILED_VIDEO_MAX_POSITRON_MACROS": str(ceilings["positron"]),
        }
    )
    if execution_inputs is not None:
        environment.update(
            {
                "REPO_ROOT": str(execution_inputs.repo_root),
                "RREA_WARPX_EXE": str(execution_inputs.warpx_exe),
                "RREA_WARPX_EXE_SHA256": (execution_inputs.warpx_executable_sha256),
                "PROFILED_INTERACTION_MANIFEST": str(execution_inputs.manifest),
                "PROFILED_INTERACTION_MANIFEST_SHA256": (execution_inputs.manifest_sha256),
                "RREA_CD_EXPECTED_SBATCH_SHA256": (execution_inputs.canonical_sbatch_sha256),
                "RREA_CD_EXPECTED_RUNTIME_SOURCE_SET_SHA256": (
                    execution_inputs.runner_source_set_sha256
                ),
                # Do not permit inherited OpenMP state to alter the case.
                "OMP_DYNAMIC": "false",
                "OMP_PLACES": "cores",
                "OMP_PROC_BIND": "close",
                # Pin every optional canonical-sbatch control which can alter
                # physics, source, mesh, cadence, or execution.
                "PROFILED_VIDEO_R_MIN_M": "0",
                "PROFILED_VIDEO_R_MAX_M": f"{case.domain_radius_m:.17g}",
                "PROFILED_VIDEO_Z_MIN_M": "0",
                "PROFILED_VIDEO_Z_MAX_M": "7000",
                "PROFILED_VIDEO_ENERGY_THRESHOLD_EV": "1e6",
                "PROFILED_VIDEO_EARLY_STOP_S": "1e-6",
                "PROFILED_VIDEO_DIAG_INTERVAL": "50",
                "PROFILED_VIDEO_SEED_TIME_WINDOW_S": "0",
                "PROFILED_ION_MOBILITY_MODEL": "reduced_stp_density_scaled",
                "PROFILED_POS_ION_K0": "1.4e-4",
                "PROFILED_NEG_ION_K0": "1.9e-4",
                "PROFILED_ION_DENSITY_RATIO_FLOOR": "0.05",
                "PROFILED_ION_DRIFT_CFL": "0.5",
                "PROFILED_VIDEO_POISSON_MAX_BOTTOM_ITERATIONS": "20",
                "PROFILED_VIDEO_POPULATION_INTERVAL": str(DEFAULT_POPULATION_CONTROL_INTERVAL),
            }
        )
    if _case_seed_count(case) == CD_ESCALATED_SEED_COUNT:
        environment["PROFILED_VIDEO_CD_SEED_ESCALATION_200K"] = "1"
        environment["PROFILED_VIDEO_CD_SEED_ESCALATION_REASON"] = str(case.seed_escalation_reason)
    if case.field_taper_r_start_m is not None:
        environment["TAPER_R_START_M"] = f"{case.field_taper_r_start_m:.17g}"
        environment["TAPER_R_END_M"] = f"{case.field_taper_r_end_m:.17g}"
    if case.restart_checkpoint is not None:
        environment["PROFILED_VIDEO_RESTART_FROM"] = case.restart_checkpoint
    return environment


@functools.lru_cache(maxsize=1)
def _canonical_profiles() -> tuple[object, object, object]:
    return (
        load_field_profile(DEFAULT_FIELD_PROFILE),
        load_density_ratio_profile(DEFAULT_DENSITY_PROFILE),
        load_threshold_profile(DEFAULT_DENSITY_PROFILE),
    )


@functools.lru_cache(maxsize=None)
def _population_ceilings(e0_kv_per_m: float, seed_count: int) -> dict[str, int]:
    field, density, threshold = _canonical_profiles()
    reference = coleman_dwyer_profile_reference(
        field=field,
        density_ratio=density,
        threshold_profile=threshold,
        e0_peak_v_per_m=e0_kv_per_m * 1000.0,
    )
    if reference is None:
        raise ValueError(f"E0={e0_kv_per_m:g}: no 284-defined avalanche region")
    multiplication_276 = reference["curves"]["276"]["predicted_multiplication"]
    if multiplication_276 is None:
        raise ValueError(f"E0={e0_kv_per_m:g}: non-finite 276 multiplier")
    return cd_population_ceilings(seed_count, float(multiplication_276))


def _case_population_ceilings(case: CampaignCase) -> dict[str, int]:
    return _population_ceilings(case.e0_kv_per_m, _case_seed_count(case))


def expected_case_control_contract(
    case: CampaignCase,
    *,
    campaign_id: str,
    remote_root: Path,
    execution_inputs: CampaignExecutionInputs,
) -> dict:
    """Resolve the exact driver argv contract represented by one plan case."""

    _validate_all_physics_case(case)
    environment = case_environment(
        case,
        campaign_id=campaign_id,
        remote_root=remote_root,
        execution_inputs=execution_inputs,
    )
    output_root = PurePosixPath(environment["PROFILED_VIDEO_SCRATCH_OUT"])
    output_dir = output_root / "capture"
    dt_s = case.dt_ns * 1.0e-9
    seed_count = _case_seed_count(case)
    field, density, threshold = _canonical_profiles()
    reference = coleman_dwyer_profile_reference(
        field=field,
        density_ratio=density,
        threshold_profile=threshold,
        e0_peak_v_per_m=case.e0_kv_per_m * 1000.0,
    )
    if reference is None:
        raise ValueError(f"{case.case_id}: no 284-defined avalanche region for planned E0")
    ceilings = _case_population_ceilings(case)
    planes = build_cd_plane_z_m(reference, 1000)

    relative_base_input = DEFAULT_BASE_INPUT.relative_to(ROOT).as_posix()
    relative_field = DEFAULT_FIELD_PROFILE.relative_to(ROOT).as_posix()
    relative_density = DEFAULT_DENSITY_PROFILE.relative_to(ROOT).as_posix()
    resolved = {
        "warpx_exe": str(execution_inputs.warpx_exe),
        "output_dir": str(output_dir),
        "run_root": str(output_root),
        "overwrite_output": case.restart_checkpoint is None,
        "base_input": str(execution_inputs.repo_root / relative_base_input),
        "manifest": str(execution_inputs.manifest),
        "manifest_sha256": execution_inputs.manifest_sha256,
        "field_profile": str(execution_inputs.repo_root / relative_field),
        "density_profile": str(execution_inputs.repo_root / relative_density),
        "launcher": "srun",
        "ranks": 16,
        "cpus_per_rank": 2,
        "omp_threads": 1,
        "e0_peak_kv_per_m": case.e0_kv_per_m,
        "population_target_electron_macros": 0,
        "population_control_interval": DEFAULT_POPULATION_CONTROL_INTERVAL,
        "population_split_min_weight": None,
        "max_electron_macros": ceilings["electron"],
        "max_photon_macros": ceilings["photon"],
        "max_positron_macros": ceilings["positron"],
        "restart_checkpoint": case.restart_checkpoint,
        "macro_count": seed_count,
        "injected_real_electrons": float(seed_count),
        "seed_time_window_s": 0.0,
        "seed_source_model": "coleman_dwyer_7p2mev",
        "seed_realization_id": case.realization_id,
        "transport_rng_seed": 7_000_001 + case.realization_id,
        "cd_seed_escalation_200k": seed_count == CD_ESCALATED_SEED_COUNT,
        "cd_seed_escalation_reason": case.seed_escalation_reason,
        # The certified campaign never resamples and never runs at reduced
        # statistics; see the contract validator, which rejects both.
        "cd_allow_population_resampling": False,
        "cd_population_resampling_reason": None,
        "cd_diagnostic_seed_count": None,
        "cd_diagnostic_reason": None,
        "cd_seed_design": cd_seed_design(seed_count, case.seed_escalation_reason),
        "cd_plane_diagnostics": True,
        "cd_plane_output_interval_s": 1.0e-8,
        "cd_plane_z_m": planes,
        "channel_radius_m": 42.0,
        "channel_length_m": 400.0,
        "n_cell_r": case.n_cell_r,
        "n_cell_z": 1000,
        "domain_radius_m": case.domain_radius_m,
        "field_taper_r_start_m": case.field_taper_r_start_m,
        "field_taper_r_end_m": case.field_taper_r_end_m,
        "allow_taper_fringe": False,
        "dt_s": dt_s,
        "stop_time_s": CD_ALL_PHYSICS_10US_STOP_TIME_S,
        "video_capture_final_time_s": CD_ALL_PHYSICS_10US_STOP_TIME_S,
        "max_step": None,
        "effective_max_step": required_time_steps(CD_ALL_PHYSICS_10US_STOP_TIME_S, dt_s),
        "diag_interval": 50,
        "video_nr": CD_ALL_PHYSICS_10US_VIDEO_NR,
        "video_nz": CD_ALL_PHYSICS_10US_VIDEO_NZ,
        "video_r_min_m": 0.0,
        "video_r_max_m": case.domain_radius_m,
        "video_z_min_m": 0.0,
        "video_z_max_m": 7000.0,
        "energy_threshold_eV": 1.0e6,
        "early_stop_s": 1.0e-6,
        "early_frames": CD_ALL_PHYSICS_10US_EARLY_FRAMES,
        "late_frames": CD_ALL_PHYSICS_10US_LATE_FRAMES,
        "warp_capture_spec": None,
        "warp_capture_fps": 12.0,
        "extra_warpx_arg": [],
        "max_grid_size": 64,
        "transport_omp_threads": 2,
        "fluid_omp_threads": 2,
        "poisson_max_bottom_iterations": 20,
        "load_balance_intervals": None,
        "checkpoint_interval": max(1, round(5.0e-6 / dt_s)),
        "checkpoint_prefix": str(output_root / "chk"),
        "debug_transport_energy_ledger": False,
        "debug_transport_energy_ledger_step_interval": 1,
        "debug_transport_energy_ledger_particle_mod": 1000,
        "disable_hard_moller_secondaries": False,
        "low_energy_cutoff_eV": None,
        "hard_moller_secondary_threshold_eV": None,
        "native_ion_drift": True,
        "ion_mobility_model": "reduced_stp_density_scaled",
        "positive_ion_reduced_mobility_stp_m2_per_vs": 1.4e-4,
        "negative_ion_reduced_mobility_stp_m2_per_vs": 1.9e-4,
        "ion_mobility_density_ratio_floor": 0.05,
        "ion_drift_cfl": 0.5,
        "electron_mobility_model": "reduced_stp_density_scaled",
        "electron_reduced_mobility_stp_m2_per_vs": 0.05,
        "fluid_attachment_model": "density_scaled",
        "attachment_nu2_stp_s": 0.0,
        "attachment_nu3_stp_s": 1.0e8,
        "effective_omp_threads": 1,
        # Runtime-resolved concrete chk path is the sole explicit exclusion.
        "resolved_restart_checkpoint": None,
    }
    artifact_hashes = {
        "canonical_sbatch_sha256": execution_inputs.canonical_sbatch_sha256,
        "runner_source_set_sha256": (execution_inputs.runner_source_set_sha256),
        "warpx_executable_sha256": (execution_inputs.warpx_executable_sha256),
        "base_input_sha256": execution_inputs.base_input_sha256,
        "manifest_sha256": execution_inputs.manifest_sha256,
        "field_profile_sha256": execution_inputs.field_profile_sha256,
        "density_profile_sha256": execution_inputs.density_profile_sha256,
        "threshold_profile_sha256": execution_inputs.threshold_profile_sha256,
    }
    validate_cd_all_physics_10us_controls(resolved)
    return canonical_cd_campaign_control_contract(resolved, artifact_hashes)


def sbatch_command(
    case: CampaignCase,
    *,
    campaign_id: str,
    remote_root: Path,
    execution_inputs: CampaignExecutionInputs,
    canonical_sbatch: Path = CANONICAL_SBATCH,
) -> list[str]:
    if canonical_sbatch.resolve() != CANONICAL_SBATCH.resolve():
        raise ValueError("C&D campaigns may use only the canonical capture sbatch")
    environment = case_environment(
        case,
        campaign_id=campaign_id,
        remote_root=remote_root,
        execution_inputs=execution_inputs,
    )
    # An explicit export list prevents an unrelated login-shell PROFILED_*,
    # RREA_*, OMP_*, or AMReX control from silently changing an authenticated
    # campaign case.
    export_text = ",".join(
        f"{key}={_validate_export_value(key, value)}" for key, value in sorted(environment.items())
    )
    job_name = f"rrea_{case.case_id}"[:128]
    return [
        "sbatch",
        "--parsable",
        "--nodes=1",
        "--ntasks=16",
        "--cpus-per-task=2",
        "--mem=96G",
        "--time=48:00:00",
        f"--job-name={job_name}",
        f"--export={export_text}",
        str(canonical_sbatch),
    ]


def _campaign_case_record(
    case: CampaignCase,
    *,
    campaign_id: str,
    remote_root: Path,
    execution_inputs: CampaignExecutionInputs,
    canonical_sbatch: Path,
) -> dict:
    case_fields = asdict(case)
    case_fields["attempt_history"] = list(case.attempt_history)
    command = sbatch_command(
        case,
        campaign_id=campaign_id,
        remote_root=remote_root,
        execution_inputs=execution_inputs,
        canonical_sbatch=canonical_sbatch,
    )
    return {
        **case_fields,
        "environment": case_environment(
            case,
            campaign_id=campaign_id,
            remote_root=remote_root,
            execution_inputs=execution_inputs,
        ),
        "resolved_controls_contract": expected_case_control_contract(
            case,
            campaign_id=campaign_id,
            remote_root=remote_root,
            execution_inputs=execution_inputs,
        ),
        "sbatch_command": command,
        "sbatch_command_shell": shlex.join(command),
    }


def _validate_submission_batch(cases: list[CampaignCase]) -> None:
    """Require a human checkpoint between every high-field realization."""

    high_field = [case for case in cases if case.e0_kv_per_m >= 112.5]
    if len(high_field) > 1:
        raise ValueError(
            "E0 >= 112.5 kV/m submissions are limited to one exact case; "
            "inspect MaxRSS and output/checkpoint sizes before planning the next"
        )


def _filter_resource_limited_cases(
    cases: list[CampaignCase],
    *,
    resource_limited_e0: set[float],
) -> list[CampaignCase]:
    """Remove only E119 after its authenticated resource-limit exception."""

    if resource_limited_e0 - {119.0}:
        raise ValueError("only E119 may be excluded for a resource limit")
    return [case for case in cases if case.e0_kv_per_m not in resource_limited_e0]


def _run_quota_checks() -> dict[str, str]:
    evidence: dict[str, str] = {}
    cost = subprocess.run(["cost"], text=True, capture_output=True, check=False)
    if cost.returncode != 0:
        raise SystemExit(f"cost check failed before submission: {cost.stderr.strip()}")
    evidence["cost"] = cost.stdout
    dusage = subprocess.run(["dusage"], text=True, capture_output=True, check=False)
    if dusage.returncode != 0:
        clean_env = os.environ.copy()
        for key in (
            "PYTHONPATH",
            "PYTHONHOME",
            "CONDA_PREFIX",
            "CONDA_DEFAULT_ENV",
            "VIRTUAL_ENV",
        ):
            clean_env.pop(key, None)
        dusage = subprocess.run(
            ["dusage"], env=clean_env, text=True, capture_output=True, check=False
        )
    if dusage.returncode != 0:
        raise SystemExit(f"dusage check failed before submission: {dusage.stderr.strip()}")
    evidence["dusage"] = dusage.stdout
    print(cost.stdout, end="")
    print(dusage.stdout, end="")
    return evidence


def _write_json(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--stage",
        choices=[
            "dt-matrix",
            "geometry",
            "e0-scan",
            "stats-escalation",
            "restart-resume",
        ],
        required=True,
    )
    parser.add_argument("--campaign-id", required=True)
    parser.add_argument("--accepted-dt-ns", type=float)
    parser.add_argument(
        "--dt-rung-ns",
        action="append",
        type=float,
        help=("Explicit 2.5 ns / 2^n rung; repeat as needed. Defaults to 2.5, 1.25, and 0.625 ns."),
    )
    parser.add_argument("--target-e0-kv-per-m", type=float)
    parser.add_argument("--resume-plan", type=Path)
    parser.add_argument("--resume-plan-file-sha256")
    parser.add_argument("--resume-case-id", action="append")
    parser.add_argument("--realization-id", action="append", type=int)
    parser.add_argument(
        "--cohort",
        choices=sorted(COHORT_REALIZATION_IDS),
        help="Fixed realization cohort; defaults by stage.",
    )
    parser.add_argument(
        "--case-id",
        action="append",
        help="Select exact generated case IDs for a canary or bounded cohort.",
    )
    parser.add_argument(
        "--e0-kv-per-m",
        action="append",
        type=float,
        help="Select exact generated E0 values; repeat for multiple fields.",
    )
    parser.add_argument(
        "--max-in-flight",
        type=int,
        choices=(1, 2),
        default=1,
        help="Maximum running jobs, enforced as one or two Slurm dependency chains.",
    )
    parser.add_argument(
        "--memory-review-evidence",
        help=(
            "Required to raise --max-in-flight to 2; record the reviewed completed "
            "job/MaxRSS/output/checkpoint evidence."
        ),
    )
    parser.add_argument("--seed-escalation-reason")
    parser.add_argument("--remote-root", type=Path, default=DEFAULT_REMOTE_ROOT)
    parser.add_argument(
        "--repo-root",
        type=Path,
        help="Exact absolute OLIVIA repository root (default: REMOTE_ROOT/repo_amrex_latest).",
    )
    parser.add_argument(
        "--warpx-exe",
        type=Path,
        default=(Path(os.environ["RREA_WARPX_EXE"]) if os.environ.get("RREA_WARPX_EXE") else None),
        help="Exact absolute schema-6 WarpX executable path.",
    )
    parser.add_argument(
        "--warpx-executable-sha256",
        default=os.environ.get("RREA_WARPX_EXE_SHA256"),
        help="Approved SHA-256 of --warpx-exe.",
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        required=True,
        help="Exact absolute promoted schema-6 manifest path.",
    )
    parser.add_argument(
        "--manifest-sha256",
        default=os.environ.get("PROFILED_INTERACTION_MANIFEST_SHA256"),
        help="Approved SHA-256 of the frozen production manifest.",
    )
    parser.add_argument("--geometry-certificate", type=Path)
    parser.add_argument("--geometry-certificate-file-sha256")
    parser.add_argument(
        "--resource-limited-e0",
        action="append",
        type=float,
        choices=(119.0,),
        default=[],
        help="Exclude E119 from this stage after a recorded single-node resource limit.",
    )
    parser.add_argument(
        "--canonical-stage-plan",
        type=Path,
        help=(
            "Approved complete canonical plan for this stage/cohort. Required "
            "whenever a case, E0, or realization subset is selected."
        ),
    )
    parser.add_argument("--canonical-stage-plan-file-sha256")
    parser.add_argument(
        "--statistics-source-e0-scan-plan",
        type=Path,
        help=(
            "Exact canonical 100k e0-scan plan that produced the inadequate-"
            "statistics ensemble authorizing a stats-escalation stage."
        ),
    )
    parser.add_argument("--statistics-source-e0-scan-plan-file-sha256")
    parser.add_argument("--output-json", type=Path)
    parser.add_argument("--submit", action="store_true")
    parser.add_argument(
        "--approved-plan-sha256",
        help="Required with --submit; copied from a prior dry-run plan.",
    )
    parser.add_argument(
        "--authorization-note",
        help="Required with --submit; records the user's explicit OLIVIA authorization.",
    )
    args = parser.parse_args(argv)
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,63}", args.campaign_id):
        parser.error("--campaign-id must be a safe 1-64 character slug")
    if args.stage in {"geometry", "e0-scan", "stats-escalation"} and args.accepted_dt_ns is None:
        parser.error(f"--accepted-dt-ns is required for --stage {args.stage}")
    if args.stage == "dt-matrix" and args.accepted_dt_ns is not None:
        parser.error("--accepted-dt-ns does not apply to --stage dt-matrix")
    if args.dt_rung_ns is not None and args.stage != "dt-matrix":
        parser.error("--dt-rung-ns applies only to dt-matrix")
    if args.stage == "stats-escalation" and args.target_e0_kv_per_m is None:
        parser.error("stats-escalation requires --target-e0-kv-per-m")
    if args.stage != "stats-escalation" and args.target_e0_kv_per_m is not None:
        parser.error("--target-e0-kv-per-m applies only to stats-escalation")
    selected_stage_subset = args.stage != "restart-resume" and any(
        value is not None
        for value in (
            args.case_id,
            args.e0_kv_per_m,
            args.realization_id,
        )
    )
    canonical_parent_values = (
        args.canonical_stage_plan,
        args.canonical_stage_plan_file_sha256,
    )
    if selected_stage_subset and any(value is None for value in canonical_parent_values):
        parser.error(
            "every selected stage submission shard requires --canonical-stage-plan "
            "and its file SHA-256"
        )
    if selected_stage_subset and args.output_json is None:
        parser.error(
            "submission shards require an explicit unique --output-json so the "
            "immutable canonical parent cannot be overwritten"
        )
    if not selected_stage_subset and any(value is not None for value in canonical_parent_values):
        parser.error("canonical stage-parent options require a selected submission shard")
    statistics_source_values = (
        args.statistics_source_e0_scan_plan,
        args.statistics_source_e0_scan_plan_file_sha256,
    )
    if args.stage == "stats-escalation":
        if any(value is None for value in statistics_source_values):
            parser.error(
                "stats-escalation requires --statistics-source-e0-scan-plan "
                "and its exact file SHA-256"
            )
    elif any(value is not None for value in statistics_source_values):
        parser.error("statistics source e0-scan options apply only to stats-escalation")
    if args.stage == "restart-resume":
        if (
            args.resume_plan is None
            or args.resume_plan_file_sha256 is None
            or not args.resume_case_id
        ):
            parser.error("restart-resume requires --resume-plan and --resume-case-id")
    elif any(
        value is not None
        for value in (
            args.resume_plan,
            args.resume_plan_file_sha256,
            args.resume_case_id,
        )
    ):
        parser.error("restart options apply only to restart-resume")
    if args.stage == "restart-resume" and any(
        value is not None
        for value in (
            args.cohort,
            args.realization_id,
            args.e0_kv_per_m,
            args.case_id,
            args.seed_escalation_reason,
        )
    ):
        parser.error("restart-resume selects cases only through --resume-case-id")
    if args.stage != "restart-resume":
        args.cohort = args.cohort or STAGE_DEFAULT_COHORT[args.stage]
        if args.output_json is None and (
            args.stage == "stats-escalation"
            or (
                args.stage == "geometry"
                and args.cohort == CD_COHORT_CONFIRMATORY_100K
            )
        ):
            parser.error(
                "this stage/cohort can have multiple canonical parents and "
                "therefore requires an explicit unique --output-json"
            )
    try:
        if args.stage != "restart-resume":
            seed_count = (
                CD_ESCALATED_SEED_COUNT
                if args.cohort == CD_COHORT_CONFIRMATORY_200K
                else CD_INITIAL_SEED_COUNT
            )
            cd_seed_design(seed_count, args.seed_escalation_reason)
        if args.dt_rung_ns is not None:
            _validate_dt_rungs(tuple(args.dt_rung_ns))
        args.memory_review_evidence = _validate_memory_review_evidence(args.memory_review_evidence)
    except ValueError as exc:
        parser.error(str(exc))
    if args.max_in_flight == 2 and args.memory_review_evidence is None:
        parser.error("--max-in-flight 2 requires --memory-review-evidence from a completed job")
    if args.stage in {"e0-scan", "stats-escalation"}:
        if not args.geometry_certificate or not args.geometry_certificate_file_sha256:
            parser.error(f"{args.stage} requires an authenticated geometry certificate")
    if args.submit and not args.authorization_note:
        parser.error("--submit requires --authorization-note")
    if args.submit and not args.approved_plan_sha256:
        parser.error("--submit requires --approved-plan-sha256 from a prior dry run")
    if args.submit and args.stage != "restart-resume" and not selected_stage_subset:
        parser.error(
            "canonical plans are immutable review artifacts; submit only an "
            "authenticated selected shard"
        )
    try:
        _validate_remote_root(args.remote_root)
    except ValueError as exc:
        parser.error(str(exc))
    args.canonical_sbatch = CANONICAL_SBATCH
    if args.output_json is None:
        args.output_json = (
            ROOT / "runs_rrea/campaign_plans" / f"{args.campaign_id}_{args.stage}.json"
        )
    immutable_parent_paths = [
        path
        for path in (
            args.canonical_stage_plan,
            args.statistics_source_e0_scan_plan,
            args.resume_plan,
        )
        if path is not None
    ]
    if any(args.output_json.resolve() == path.resolve() for path in immutable_parent_paths):
        parser.error("--output-json must differ from every immutable parent plan")
    return args


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    if not CANONICAL_SBATCH.is_file():
        raise SystemExit(f"canonical sbatch not found: {CANONICAL_SBATCH}")
    try:
        execution_inputs = _execution_inputs_from_args(args)
    except (OSError, ValueError) as exc:
        raise SystemExit(str(exc)) from exc
    resume_document: dict | None = None
    if args.resume_plan is not None:
        if not re.fullmatch(r"[0-9a-fA-F]{64}", args.resume_plan_file_sha256):
            raise SystemExit("--resume-plan-file-sha256 must be 64 hexadecimal characters")
        try:
            resume_raw = args.resume_plan.read_bytes()
        except OSError as exc:
            raise SystemExit(f"cannot read --resume-plan: {exc}") from exc
        observed_resume_sha = hashlib.sha256(resume_raw).hexdigest()
        if observed_resume_sha != args.resume_plan_file_sha256.lower():
            raise SystemExit("--resume-plan-file-sha256 does not match the restart source plan")
        try:
            resume_document = json.loads(resume_raw)
        except json.JSONDecodeError as exc:
            raise SystemExit(f"restart source plan is invalid JSON: {exc}") from exc
        if not isinstance(resume_document, dict):
            raise SystemExit("restart source plan must contain one JSON object")
        try:
            _require_resume_campaign_id(resume_document, args.campaign_id)
        except ValueError as exc:
            raise SystemExit(str(exc)) from exc
        if (
            resume_document.get("format") != CAMPAIGN_PLAN_FORMAT
            or resume_document.get("campaign_scope") != CD_ALL_PHYSICS_10US_SCOPE
            or Path(resume_document.get("canonical_simulation_path", "")).resolve()
            != CANONICAL_SBATCH.resolve()
            or not isinstance(resume_document.get("plan_contract_sha256"), str)
        ):
            raise SystemExit("restart source plan is not an authenticated canonical campaign plan")
        reconstructed_contract = resume_document.get("authenticated_plan_contract")
        if (
            not isinstance(reconstructed_contract, dict)
            or reconstructed_contract.get("format") != CAMPAIGN_PLAN_CONTRACT_FORMAT
            or reconstructed_contract.get("campaign_scope") != CD_ALL_PHYSICS_10US_SCOPE
            or reconstructed_contract.get("cases") != resume_document.get("cases")
            or _canonical_sha256(reconstructed_contract)
            != resume_document.get("plan_contract_sha256")
        ):
            raise SystemExit("restart source plan contract authentication failed")
        source_records = {
            record.get("case_id"): record
            for record in resume_document.get("cases", [])
            if isinstance(record, dict)
        }
        expected_artifact_hashes = {
            "canonical_sbatch_sha256": (execution_inputs.canonical_sbatch_sha256),
            "runner_source_set_sha256": (execution_inputs.runner_source_set_sha256),
            "warpx_executable_sha256": (execution_inputs.warpx_executable_sha256),
            "base_input_sha256": execution_inputs.base_input_sha256,
            "manifest_sha256": execution_inputs.manifest_sha256,
            "field_profile_sha256": execution_inputs.field_profile_sha256,
            "density_profile_sha256": execution_inputs.density_profile_sha256,
            "threshold_profile_sha256": (execution_inputs.threshold_profile_sha256),
        }
        for source_id in args.resume_case_id:
            source_record = source_records.get(source_id)
            controls = (
                source_record.get("resolved_controls_contract")
                if isinstance(source_record, dict)
                else None
            )
            if not isinstance(controls, dict):
                raise SystemExit(f"{source_id}: restart source lacks resolved control contract")
            body = {
                key: value for key, value in controls.items() if key != "resolved_controls_sha256"
            }
            if (
                controls.get("format") != "rrea_cd_campaign_resolved_controls_v1"
                or controls.get("resolved_controls_sha256") != _canonical_sha256(body)
                or controls.get("artifact_hashes") != expected_artifact_hashes
            ):
                raise SystemExit(
                    f"{source_id}: restart execution artifacts differ from the "
                    "authenticated source plan"
                )
    realization_ids = tuple(args.realization_id) if args.realization_id is not None else None
    geometry_certificate = None
    canonical_stage_parent = None
    statistics_source_e0_scan_parent = None
    try:
        if args.geometry_certificate is not None:
            geometry_certificate = _load_geometry_certificate(
                args.geometry_certificate,
                args.geometry_certificate_file_sha256,
            )
            if not math.isclose(
                float(geometry_certificate["accepted_dt_s"]) * 1.0e9,
                args.accepted_dt_ns,
                rel_tol=0.0,
                abs_tol=1.0e-12,
            ):
                raise ValueError(
                    "geometry certificate accepted dt differs from the requested scan dt"
                )
        if args.canonical_stage_plan is not None:
            canonical_stage_parent = _load_canonical_stage_plan(
                args.canonical_stage_plan,
                args.canonical_stage_plan_file_sha256,
                campaign_id=args.campaign_id,
                stage=args.stage,
                cohort=args.cohort,
            )
        if args.statistics_source_e0_scan_plan is not None:
            statistics_source_e0_scan_parent = _load_canonical_stage_plan(
                args.statistics_source_e0_scan_plan,
                args.statistics_source_e0_scan_plan_file_sha256,
                campaign_id=args.campaign_id,
                stage="e0-scan",
                cohort=CD_COHORT_CONFIRMATORY_100K,
            )
    except (OSError, TypeError, ValueError, KeyError, json.JSONDecodeError) as exc:
        raise SystemExit(str(exc)) from exc
    resource_limited_e0 = set(args.resource_limited_e0)
    canonical_stage_cases: list[CampaignCase] = []
    try:
        if args.stage == "restart-resume":
            if resume_document is None:
                raise AssertionError("authenticated restart plan was not retained")
            cases = build_restart_resume_cases(
                resume_document,
                selected_case_ids=tuple(args.resume_case_id),
                source_plan_contract_sha256=resume_document["plan_contract_sha256"],
            )
        else:
            cases = build_cases(
                args.stage,
                # Build the complete fixed stage/cohort first. Any requested
                # realization subset is a submission shard selected only
                # after the canonical parent contract has been established.
                realization_ids=None,
                cohort=args.cohort,
                accepted_dt_ns=args.accepted_dt_ns,
                dt_rungs_ns=(tuple(args.dt_rung_ns) if args.dt_rung_ns is not None else None),
                target_e0_kv_per_m=args.target_e0_kv_per_m,
                seed_escalation_reason=args.seed_escalation_reason,
            )
            if resource_limited_e0:
                if (
                    args.e0_kv_per_m is not None and set(args.e0_kv_per_m) & resource_limited_e0
                ) or (
                    args.target_e0_kv_per_m is not None
                    and args.target_e0_kv_per_m in resource_limited_e0
                ):
                    raise ValueError("--resource-limited-e0 forbids planning E119")
            cases = _filter_resource_limited_cases(
                cases,
                resource_limited_e0=resource_limited_e0,
            )
            canonical_stage_cases = list(cases)
            if realization_ids is not None:
                selected_realizations = set(realization_ids)
                available_realizations = {case.realization_id for case in cases}
                missing_realizations = sorted(selected_realizations - available_realizations)
                if missing_realizations:
                    raise ValueError(
                        "selected realization IDs are absent from this stage/cohort: "
                        f"{missing_realizations}"
                    )
                cases = [case for case in cases if case.realization_id in selected_realizations]
            if args.e0_kv_per_m is not None:
                selected_e0 = set(args.e0_kv_per_m)
                available_e0 = {case.e0_kv_per_m for case in cases}
                missing_e0 = sorted(selected_e0 - available_e0)
                if missing_e0:
                    raise ValueError(f"selected E0 values are absent from this stage: {missing_e0}")
                cases = [case for case in cases if case.e0_kv_per_m in selected_e0]
            if args.case_id is not None:
                selected_case_ids = set(args.case_id)
                available_case_ids = {case.case_id for case in cases}
                missing_case_ids = sorted(selected_case_ids - available_case_ids)
                if missing_case_ids:
                    raise ValueError(
                        "selected case IDs are absent after cohort/E0 selection: "
                        f"{missing_case_ids}"
                    )
                cases = [case for case in cases if case.case_id in selected_case_ids]
            if not cases:
                raise ValueError(
                    "selection contains no cases after the authenticated E119 resource exclusion"
                )
    except (OSError, ValueError, KeyError, TypeError, json.JSONDecodeError) as exc:
        raise SystemExit(str(exc)) from exc
    case_records = [
        _campaign_case_record(
            case,
            campaign_id=args.campaign_id,
            remote_root=args.remote_root,
            execution_inputs=execution_inputs,
            canonical_sbatch=args.canonical_sbatch,
        )
        for case in cases
    ]
    if statistics_source_e0_scan_parent is not None:
        source_scan_cases = build_cases(
            "e0-scan",
            cohort=CD_COHORT_CONFIRMATORY_100K,
            accepted_dt_ns=args.accepted_dt_ns,
        )
        source_scan_cases = _filter_resource_limited_cases(
            source_scan_cases,
            resource_limited_e0=resource_limited_e0,
        )
        expected_source_scan_records = [
            _campaign_case_record(
                case,
                campaign_id=args.campaign_id,
                remote_root=args.remote_root,
                execution_inputs=execution_inputs,
                canonical_sbatch=args.canonical_sbatch,
            )
            for case in source_scan_cases
        ]
        try:
            _require_exact_canonical_case_records(
                statistics_source_e0_scan_parent,
                expected_source_scan_records,
                label="statistics source e0-scan plan",
            )
        except ValueError as exc:
            raise SystemExit(str(exc)) from exc
    commands = [record["sbatch_command"] for record in case_records]
    plan_role = (
        "stage"
        if args.stage == "restart-resume"
        else "submission_shard"
        if canonical_stage_parent is not None
        else "canonical"
    )
    if plan_role == "submission_shard":
        canonical_case_records = [
            _campaign_case_record(
                case,
                campaign_id=args.campaign_id,
                remote_root=args.remote_root,
                execution_inputs=execution_inputs,
                canonical_sbatch=args.canonical_sbatch,
            )
            for case in canonical_stage_cases
        ]
        try:
            _require_exact_canonical_case_records(
                canonical_stage_parent,
                canonical_case_records,
                label="canonical stage parent",
            )
        except ValueError as exc:
            raise SystemExit(str(exc)) from exc
    planned_dt_rungs_ns = (
        sorted({case.dt_ns for case in cases}, reverse=True) if args.stage == "dt-matrix" else None
    )
    plan_contract = {
        "format": CAMPAIGN_PLAN_CONTRACT_FORMAT,
        "campaign_scope": CD_ALL_PHYSICS_10US_SCOPE,
        "observation_label": CD_ALL_PHYSICS_10US_LABEL,
        "campaign_id": args.campaign_id,
        "stage": args.stage,
        "plan_role": plan_role,
        "cohort": args.cohort,
        "dt_rungs_ns": planned_dt_rungs_ns,
        "accepted_dt_ns": args.accepted_dt_ns,
        "max_in_flight": args.max_in_flight,
        "memory_review_evidence": args.memory_review_evidence,
        "resource_limited_e0_peak_kv_per_m": sorted(resource_limited_e0),
        "canonical_simulation_path": str(CANONICAL_SBATCH),
        "geometry_certificate_file_sha256": args.geometry_certificate_file_sha256,
        "geometry_certificate_sha256": (geometry_certificate or {}).get("certificate_sha256"),
        "geometry_transfer_contract_sha256": (geometry_certificate or {}).get(
            "transfer_contract_sha256"
        ),
        "resume_plan_file_sha256": args.resume_plan_file_sha256,
        "resume_plan_contract_sha256": ((resume_document or {}).get("plan_contract_sha256")),
        "canonical_stage_plan_file_sha256": ((canonical_stage_parent or {}).get("file_sha256")),
        "canonical_stage_plan_contract_sha256": (
            (canonical_stage_parent or {}).get("plan_contract_sha256")
        ),
        "statistics_source_e0_scan_plan_file_sha256": (
            (statistics_source_e0_scan_parent or {}).get("file_sha256")
        ),
        "statistics_source_e0_scan_plan_contract_sha256": (
            (statistics_source_e0_scan_parent or {}).get("plan_contract_sha256")
        ),
        "cases": case_records,
    }
    plan_contract_sha256 = _canonical_sha256(plan_contract)
    payload = {
        "format": CAMPAIGN_PLAN_FORMAT,
        "campaign_scope": CD_ALL_PHYSICS_10US_SCOPE,
        "observation_label": CD_ALL_PHYSICS_10US_LABEL,
        "campaign_id": args.campaign_id,
        "stage": args.stage,
        "plan_role": plan_role,
        "cohort": args.cohort,
        "dt_rungs_ns": planned_dt_rungs_ns,
        "accepted_dt_ns": args.accepted_dt_ns,
        "max_in_flight": args.max_in_flight,
        "memory_review_evidence": args.memory_review_evidence,
        "resource_limited_e0_peak_kv_per_m": sorted(resource_limited_e0),
        "observation_stop_time_s": CD_ALL_PHYSICS_10US_STOP_TIME_S,
        "all_production_physics_enabled": True,
        "canonical_simulation_path": str(CANONICAL_SBATCH),
        "plan_contract_sha256": plan_contract_sha256,
        "authenticated_plan_contract": plan_contract,
        "authenticated_inputs": {
            "geometry_certificate_file_sha256": (args.geometry_certificate_file_sha256),
            "geometry_certificate_sha256": (geometry_certificate or {}).get("certificate_sha256"),
            "geometry_transfer_contract_sha256": (geometry_certificate or {}).get(
                "transfer_contract_sha256"
            ),
            "resume_plan_file_sha256": args.resume_plan_file_sha256,
            "resume_plan_contract_sha256": ((resume_document or {}).get("plan_contract_sha256")),
            "canonical_stage_plan_file_sha256": ((canonical_stage_parent or {}).get("file_sha256")),
            "canonical_stage_plan_contract_sha256": (
                (canonical_stage_parent or {}).get("plan_contract_sha256")
            ),
            "statistics_source_e0_scan_plan_file_sha256": (
                (statistics_source_e0_scan_parent or {}).get("file_sha256")
            ),
            "statistics_source_e0_scan_plan_contract_sha256": (
                (statistics_source_e0_scan_parent or {}).get("plan_contract_sha256")
            ),
        },
        "submission_layout": {
            "nodes": 1,
            "mpi_ranks": 16,
            "cpus_per_rank": 2,
            "global_omp_threads": 1,
            "scoped_transport_threads": 2,
            "scoped_fluid_threads": 2,
        },
        "immutable_execution_inputs": {
            "repo_root": str(execution_inputs.repo_root),
            "warpx_exe": str(execution_inputs.warpx_exe),
            "warpx_executable_sha256": (execution_inputs.warpx_executable_sha256),
            "manifest": str(execution_inputs.manifest),
            "manifest_sha256": execution_inputs.manifest_sha256,
            "canonical_sbatch_sha256": (execution_inputs.canonical_sbatch_sha256),
            "runner_source_set_sha256": (execution_inputs.runner_source_set_sha256),
            "base_input_sha256": execution_inputs.base_input_sha256,
            "field_profile_sha256": execution_inputs.field_profile_sha256,
            "density_profile_sha256": execution_inputs.density_profile_sha256,
            "threshold_profile_sha256": (execution_inputs.threshold_profile_sha256),
        },
        "required_inherited_environment": [],
        "case_count": len(cases),
        "cases": case_records,
        "submitted": False,
        "authorization_note": args.authorization_note,
    }
    _write_json(args.output_json, payload)
    if not args.submit:
        print(
            json.dumps(
                {
                    "status": "PLANNED_NOT_SUBMITTED",
                    "stage": args.stage,
                    "case_count": len(cases),
                    "plan": str(args.output_json),
                    "plan_contract_sha256": plan_contract_sha256,
                },
                indent=2,
            )
        )
        return 0

    if args.approved_plan_sha256.lower() != plan_contract_sha256:
        raise SystemExit(
            "--approved-plan-sha256 does not match this plan; run without "
            "--submit, inspect the dry-run artifact, then submit its printed hash"
        )
    try:
        _validate_submission_batch(cases)
    except ValueError as exc:
        raise SystemExit(str(exc)) from exc

    for required in payload["required_inherited_environment"]:
        if not os.environ.get(required):
            raise SystemExit(f"submission requires inherited environment {required}")
    if not args.canonical_sbatch.is_file():
        raise SystemExit(f"canonical sbatch not found: {args.canonical_sbatch}")
    payload["quota_check_output"] = _run_quota_checks()
    submissions = []
    try:
        for index, (case, command) in enumerate(zip(cases, commands, strict=True)):
            submission_command = list(command)
            dependency_job_id = None
            if index >= args.max_in_flight:
                dependency_job_id = submissions[index - args.max_in_flight]["job_id"]
                submission_command.insert(-1, f"--dependency=afterany:{dependency_job_id}")
            result = subprocess.run(submission_command, text=True, capture_output=True, check=False)
            job_id = result.stdout.strip().split(";", maxsplit=1)[0]
            if result.returncode != 0 or not re.fullmatch(r"[0-9]+", job_id):
                raise SystemExit(
                    f"sbatch failed for {case.case_id}: "
                    f"{result.stderr.strip() or result.stdout.strip()}"
                )
            submissions.append(
                {
                    "case_id": case.case_id,
                    "job_id": job_id,
                    "dependency_job_id": dependency_job_id,
                    "sbatch_command_shell": shlex.join(submission_command),
                }
            )
            payload["submissions"] = submissions
            _write_json(args.output_json, payload)
    finally:
        payload["submissions"] = submissions
        payload["submitted"] = len(submissions) == len(cases)
        _write_json(args.output_json, payload)
    print(
        json.dumps(
            {
                "status": "SUBMITTED",
                "case_count": len(cases),
                "plan": str(args.output_json),
            },
            indent=2,
        )
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
