"""Focused fail-closed tests for final all-physics C&D report gating."""

from __future__ import annotations

import copy
import sys
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from rrea_cd_report_analysis import (  # noqa: E402
    REQUIRED_LOCAL_ELIGIBILITY_GATES,
    _certificate_source_eligibility_fields,
    _comparison_source_evidence,
    _valid_source_git_identity,
    all_physics_threshold_deviation,
    apply_campaign_level_verdict_gates,
    authenticated_certificate,
    transport_reference_run_binding,
)
from rrea_cd_contract import CD_TRANSFER_EXECUTION_IDENTITY_KEYS  # noqa: E402


def test_threshold_deviation_accepts_only_the_two_cd_thresholds():
    # The 276/284 guard had no negative test; a wrong threshold must never
    # silently produce a labelled comparison.
    kwargs = dict(
        multiplier=1.0,
        multiplier_ci=(0.9, 1.1),
        reference_multiplier=1.0,
        tolerance=0.25,
        realization_count=10,
    )
    for threshold in (276, 284):
        result = all_physics_threshold_deviation(
            threshold_kv_per_m=threshold, **kwargs
        )
        assert result["classification"] == f"CD_CONSISTENT_{threshold}"
    with pytest.raises(ValueError, match="276 or 284"):
        all_physics_threshold_deviation(threshold_kv_per_m=300, **kwargs)


def _identity() -> dict[str, str]:
    return {
        key: f"{index + 1:064x}"
        for index, key in enumerate(CD_TRANSFER_EXECUTION_IDENTITY_KEYS)
    }


def _source_eligibility_fields() -> dict:
    source = {
        "ensemble_sha256": "a" * 64,
        "eligibility": {
            **{gate: True for gate in REQUIRED_LOCAL_ELIGIBILITY_GATES},
            "reason_codes": [],
        },
    }
    comparison = _comparison_source_evidence({"source": source})
    return _certificate_source_eligibility_fields([comparison])


def _timestep_and_geometry(*, status: str = "PASS") -> tuple[dict, dict]:
    source_fields = _source_eligibility_fields()
    timestep = {
        "format": "rrea_cd_timestep_evidence_v1",
        "status": status,
        "accepted_dt_s": 6.25e-10,
        **source_fields,
    }
    geometry = authenticated_certificate(
        "rrea_cd_geometry_certificate_v1",
        {
            "status": status,
            "accepted_dt_s": 6.25e-10,
            **source_fields,
        },
    )
    return timestep, geometry


def _definitive_result(
    identity: dict[str, str],
    *,
    e0: float = 105.0,
    dt_s: float = 6.25e-10,
    ensemble_sha256: str = "9" * 64,
) -> dict:
    return {
        **identity,
        "ensemble_sha256": ensemble_sha256,
        "e0_peak_kv_per_m": e0,
        "dt_s": dt_s,
        "domain_radius_m": 1200.0,
        "field_taper_r_start_m": None,
        "field_taper_r_end_m": None,
        "realization_cohort": {
            "name": "confirmatory_100k",
            "complete": True,
            "definitive": True,
        },
        "eligibility": {
            **{gate: True for gate in REQUIRED_LOCAL_ELIGIBILITY_GATES},
            "all_required_local_gates_pass": True,
            "reason_codes": [],
        },
        "statistical_recommendation": {"action": "STATISTICS_SUFFICIENT"},
        "thresholds": {
            "276": {
                "classification": "CD_CONSISTENT_276",
                "verdict": "CD_CONSISTENT_276",
                "reason": None,
            },
            "284": {
                "classification": "CD_DEVIATES_HIGH_284",
                "verdict": "CD_DEVIATES_HIGH_284",
                "reason": None,
            },
        },
        "verdict": "CONSISTENT_EITHER",
        "steady_state_growth_compatibility": {
            "thresholds": {
                "276": {
                    "classification": "CD_CONSISTENT_276",
                    "verdict": "CD_CONSISTENT_276",
                    "reason": None,
                },
                "284": {
                    "classification": "CD_DEVIATES_HIGH_284",
                    "verdict": "CD_DEVIATES_HIGH_284",
                    "reason": None,
                },
            },
            "verdict": "CONSISTENT_EITHER",
        },
    }


def test_campaign_gate_preserves_definitive_result_and_input_object():
    identity = _identity()
    timestep, geometry = _timestep_and_geometry()
    source = _definitive_result(identity)
    original = copy.deepcopy(source)

    gated = apply_campaign_level_verdict_gates(
        [source],
        transport_reference={
            "passed": True,
            "schema6_manifest_sha256": identity["manifest_sha256"],
            "warpx_executable_sha256": identity["warpx_executable_sha256"],
            "runner_source_set_sha256": identity["runner_source_set_sha256"],
            "canonical_sbatch_sha256": identity["canonical_sbatch_sha256"],
        },
        timestep_evidence=timestep,
        geometry_certificate=geometry,
    )

    assert source == original
    assert gated[0]["campaign_level_eligibility"]["passed"] is True
    assert gated[0]["verdict"] == "CONSISTENT_EITHER"
    assert "descriptive_classification" not in gated[0]["thresholds"]["276"]


def test_campaign_gate_forces_inconclusive_but_preserves_descriptive_labels():
    identity = _identity()
    timestep, geometry = _timestep_and_geometry(status="PASS_PARTIAL_RESOURCE_LIMIT")
    source = _definitive_result(identity, e0=119.0)

    gated = apply_campaign_level_verdict_gates(
        [source],
        transport_reference={
            "passed": False,
            "schema6_manifest_sha256": identity["manifest_sha256"],
            "warpx_executable_sha256": identity["warpx_executable_sha256"],
            "runner_source_set_sha256": identity["runner_source_set_sha256"],
            "canonical_sbatch_sha256": identity["canonical_sbatch_sha256"],
        },
        timestep_evidence=timestep,
        geometry_certificate=geometry,
        resource_limited_e0={119.0},
    )[0]

    reasons = gated["campaign_level_eligibility"]["reason_codes"]
    assert "RUN_IDENTITY_BINDING_NOT_PASSED" in reasons
    assert "E119_ALL_PHYSICS_RESOURCE_LIMIT" in reasons
    assert gated["verdict"] == "INCONCLUSIVE"
    assert gated["descriptive_verdict"] == "CONSISTENT_EITHER"
    assert gated["thresholds"]["276"]["classification"] == "CD_INCONCLUSIVE_276"
    assert gated["thresholds"]["276"]["descriptive_classification"] == "CD_CONSISTENT_276"
    steady = gated["steady_state_growth_compatibility"]
    assert steady["verdict"] == "INCONCLUSIVE"
    assert steady["thresholds"]["284"]["descriptive_classification"] == "CD_DEVIATES_HIGH_284"


def test_campaign_gate_keeps_only_reconciled_definitive_ensemble():
    identity = _identity()
    timestep, geometry = _timestep_and_geometry()
    older = _definitive_result(identity, ensemble_sha256="8" * 64)
    selected = _definitive_result(identity, ensemble_sha256="9" * 64)
    transport = {
        "passed": True,
        "schema6_manifest_sha256": identity["manifest_sha256"],
        "warpx_executable_sha256": identity["warpx_executable_sha256"],
        "runner_source_set_sha256": identity["runner_source_set_sha256"],
        "canonical_sbatch_sha256": identity["canonical_sbatch_sha256"],
    }
    gated = apply_campaign_level_verdict_gates(
        [older, selected],
        transport_reference=transport,
        timestep_evidence=timestep,
        geometry_certificate=geometry,
        campaign_reconciliation={
            "lower_field_progression_passed": True,
            "selected_definitive_ensemble_sha256_by_e0": {"105.0": "9" * 64},
        },
    )
    assert gated[0]["verdict"] == "INCONCLUSIVE"
    assert (
        "RESULT_NOT_SELECTED_DEFINITIVE_ENSEMBLE"
        in gated[0]["campaign_level_eligibility"]["reason_codes"]
    )
    assert gated[1]["campaign_level_eligibility"]["passed"] is True
    assert gated[1]["verdict"] == "CONSISTENT_EITHER"


@pytest.mark.parametrize(
    ("identity", "valid"),
    [
        (
            {
                "commit": "1" * 40,
                "identity_source": "git",
                "tracked_worktree_clean": True,
            },
            True,
        ),
        (
            {
                "commit": "1" * 40,
                "identity_source": "git_archive_marker",
                "tracked_worktree_clean": None,
            },
            True,
        ),
        (
            {
                "commit": "1" * 40,
                "identity_source": "git",
                "tracked_worktree_clean": False,
            },
            False,
        ),
        (
            {
                "commit": "1" * 40,
                "identity_source": "git_archive_marker",
                "tracked_worktree_clean": True,
            },
            False,
        ),
    ],
)
def test_source_git_identity_accepts_clean_checkout_or_archive(identity, valid):
    assert _valid_source_git_identity(identity) is valid


def test_transport_binding_accepts_archive_and_binds_runtime_hashes():
    identity = _identity()
    commit = "c" * 40
    run_identity = {
        "manifest_sha256": identity["manifest_sha256"],
        "warpx_executable_sha256": identity["warpx_executable_sha256"],
        "runner_source_set_sha256": identity["runner_source_set_sha256"],
        "canonical_sbatch_sha256": identity["canonical_sbatch_sha256"],
    }
    source_git = {
        "source_git": {
            "commit": commit,
            "identity_source": "git_archive_marker",
            "tracked_worktree_clean": None,
        }
    }
    status = transport_reference_run_binding([run_identity], [source_git])
    assert status["passed"] is True
    assert status["source_commit"] == commit
    assert status["canonical_sbatch_sha256"] == identity["canonical_sbatch_sha256"]
    assert status["schema6_manifest_sha256"] == identity["manifest_sha256"]

    drifted = transport_reference_run_binding(
        [run_identity, {**run_identity, "warpx_executable_sha256": "f" * 64}],
        [source_git, source_git],
    )
    assert drifted["passed"] is False
    assert "RUN_EXECUTABLE_SET_NOT_UNIQUE_OR_MISSING" in drifted["reason_codes"]
    assert drifted["warpx_executable_sha256"] is None
