"""Focused tests for the all-physics 10 us C&D campaign contract."""

from __future__ import annotations

from pathlib import Path

import pytest

from rrea_cd_contract import (
    CD_ALL_PHYSICS_10US_E0_KV_PER_M,
    CD_ALL_PHYSICS_10US_LABEL,
    CD_ALL_PHYSICS_10US_REPORT_FORMAT,
    CD_ALL_PHYSICS_10US_SCOPE,
    CD_ALL_PHYSICS_10US_STOP_TIME_S,
    CD_ALL_PHYSICS_CONFIRM_100K_IDS,
    CD_ALL_PHYSICS_CONFIRM_200K_IDS,
    CD_ALL_PHYSICS_ENGINEERING_IDS,
    CD_CAMPAIGN_RUNTIME_SOURCE_PATHS,
    CD_CAMPAIGN_RUNTIME_SOURCE_SET_FORMAT,
    cd_all_physics_cohort_name,
    cd_all_physics_result_class,
    cd_campaign_runtime_source_set,
    validate_cd_all_physics_10us_controls,
)
from rrea_file_integrity import canonical_json_sha256, sha256_file

REPO_ROOT = Path(__file__).resolve().parents[1]


def _resolved_controls() -> dict:
    return {
        "e0_peak_kv_per_m": 105.0,
        "stop_time_s": CD_ALL_PHYSICS_10US_STOP_TIME_S,
        "video_capture_final_time_s": CD_ALL_PHYSICS_10US_STOP_TIME_S,
        "seed_source_model": "coleman_dwyer_7p2mev",
        "seed_realization_id": 100,
        "transport_rng_seed": 7_000_101,
        "macro_count": 100_000,
        "injected_real_electrons": 100_000.0,
        "cd_seed_escalation_200k": False,
        "cd_seed_escalation_reason": None,
        "cd_allow_population_resampling": False,
        "cd_diagnostic_seed_count": None,
        "cd_seed_design": "initial_100k_unit_weight",
        "seed_time_window_s": 0.0,
        "population_target_electron_macros": 0,
        "cd_plane_diagnostics": True,
        "video_nr": 64,
        "video_nz": 128,
        "early_frames": 2,
        "late_frames": 2,
        "warp_capture_spec": None,
        "disable_hard_moller_secondaries": False,
        "native_ion_drift": True,
        "extra_warpx_arg": [],
    }


def test_campaign_identity_grid_and_cohorts_are_exact():
    assert CD_ALL_PHYSICS_10US_SCOPE == "cd-all-physics-10us-v1"
    assert CD_ALL_PHYSICS_10US_LABEL == ("EARLY_TIME_ALL_PHYSICS_CD_COMPARISON_10US")
    assert CD_ALL_PHYSICS_10US_REPORT_FORMAT == ("rrea_cd_all_physics_10us_report_v1")
    # Structural contract, not a retyped copy: 13 strictly increasing points
    # spanning exactly 82.5..119 kV/m, all below the 120 kV/m campaign ceiling.
    grid = CD_ALL_PHYSICS_10US_E0_KV_PER_M
    assert len(grid) == 13
    assert grid[0] == 82.5 and grid[-1] == 119.0
    assert all(a < b for a, b in zip(grid, grid[1:]))
    assert all(e0 < 120.0 for e0 in grid)
    assert CD_ALL_PHYSICS_ENGINEERING_IDS == (0, 1, 2)
    assert CD_ALL_PHYSICS_CONFIRM_100K_IDS == tuple(range(100, 110))
    assert CD_ALL_PHYSICS_CONFIRM_200K_IDS == tuple(range(200, 210))


def test_cd_plane_stream_collective_precedes_io_rank_only_initialization():
    source = (
        REPO_ROOT
        / "native_amrex_rrea"
        / "warpx_overlay"
        / "Source"
        / "Rrea"
        / "RreaWarpXCoupling.cpp"
    ).read_text(encoding="utf-8")
    begin = source.index("void RreaWarpXCoupling::MaybeWriteCdPlaneFlux(")
    end = source.index("void RreaWarpXCoupling::MaybeWriteVideoFrame(", begin)
    function = source[begin:end]
    initialization = function.index("if (!m_cd_plane_stream_initialized)")
    collective = function.index("collective_create_dir_all(m_output_dir)")
    io_rank_only = function.index("if (amrex::ParallelDescriptor::IOProcessor())")
    assert initialization < collective < io_rank_only


def test_cohorts_require_fixed_ids_and_seed_counts():
    assert cd_all_physics_cohort_name(0, 100_000) == "engineering"
    assert cd_all_physics_cohort_name(109, 100_000) == "confirmatory_100k"
    assert cd_all_physics_cohort_name(209, 200_000) == "confirmatory_200k"
    with pytest.raises(ValueError, match="requires 200000"):
        cd_all_physics_cohort_name(200, 100_000)
    with pytest.raises(ValueError, match="outside"):
        cd_all_physics_cohort_name(10, 100_000)


def test_endpoint_and_steady_state_classes_cannot_be_confused():
    for e0 in CD_ALL_PHYSICS_10US_E0_KV_PER_M:
        expected = (
            "SOURCE_CONDITIONED_ENDPOINT_10US"
            if e0 <= 100.0
            else "STEADY_STATE_ELIGIBLE_ALL_PHYSICS_10US"
        )
        assert cd_all_physics_result_class(e0) == expected
    with pytest.raises(ValueError, match="outside"):
        cd_all_physics_result_class(125.0)


def test_valid_resolved_case_is_the_single_all_physics_10us_scope():
    evidence = validate_cd_all_physics_10us_controls(_resolved_controls())
    assert evidence == {
        "format": "rrea_cd_all_physics_10us_controls_v1",
        "campaign_scope": CD_ALL_PHYSICS_10US_SCOPE,
        "measurement_label": CD_ALL_PHYSICS_10US_LABEL,
        "e0_peak_kv_per_m": 105.0,
        "stop_time_s": CD_ALL_PHYSICS_10US_STOP_TIME_S,
        "cohort": "confirmatory_100k",
        "seed_realization_id": 100,
        "seed_count": 100_000,
        "all_physics_required": True,
    }


@pytest.mark.parametrize(
    ("field", "value", "message"),
    (
        ("e0_peak_kv_per_m", 125.0, "outside"),
        ("stop_time_s", 20.0e-6, "exactly"),
        ("video_capture_final_time_s", 9.0e-6, "exactly"),
        ("population_target_electron_macros", 10_000_000, "resampling"),
        # The driver can be told to allow resampling for a one-off engine
        # check; the certified campaign must still refuse it, because these
        # realizations get pooled and resampling adds variance.
        ("cd_allow_population_resampling", True, "resampling"),
        # A cheap timestep-ladder rung must never be mistaken for science.
        ("cd_diagnostic_seed_count", 10_000, "diagnostics are not campaign"),
        ("disable_photon_feedback_sensitivity", True, "retired feedback-off"),
        ("disable_hard_moller_secondaries", True, "must be false"),
        ("native_ion_drift", False, "must remain enabled"),
        ("video_nr", 240, "video_nr must be exactly"),
        ("video_nz", 700, "video_nz must be exactly"),
        ("early_frames", 3, "early_frames must be exactly"),
        ("late_frames", 3, "late_frames must be exactly"),
    ),
)
def test_resolved_case_rejects_scope_or_physics_drift(field, value, message):
    controls = _resolved_controls()
    controls[field] = value
    with pytest.raises(ValueError, match=message):
        validate_cd_all_physics_10us_controls(controls)


# Retired-by-presence keys (hard_moller_mfp_scale, the debug channel scales,
# debug_disable_photon_feedback, ...) are NOT re-listed here: the sibling test
# below already rejects every one of them by key presence with the exact
# "retired and forbidden by presence" message, value included or not.  Each
# surviving row pins the reason it is rejected, not just "some ValueError".
@pytest.mark.parametrize(
    ("token", "match"),
    (
        ("rrea.debug_transport_sensitivity_enable=1", "sensitivity control"),
        (
            "rrea.debug_transport_sensitivity_electron_collision_loss_scale=0.9",
            "sensitivity control",
        ),
        ("rrea.photon_feedback=0", "may not disable production physics"),
        ("rrea.enable_positron_transport=0", "may not disable production physics"),
        ("rrea.debug_disable_transport=1", "may not disable production physics"),
        ("rrea.debug_skip_poisson_solve=1", "may not disable production physics"),
        (
            "rrea.debug_disable_field_copyback=1",
            "may not disable production physics",
        ),
        (
            "rrea.debug_fixed_ionization_source=1",
            "may not disable production physics",
        ),
    ),
)
def test_feedback_off_and_sensitivity_controls_are_rejected(token, match):
    controls = _resolved_controls()
    controls["extra_warpx_arg"] = [token]
    with pytest.raises(ValueError, match=match):
        validate_cd_all_physics_10us_controls(controls)


@pytest.mark.parametrize(
    "token",
    (
        "rrea.debug_disable_photon_feedback=0",
        "rrea.hard_moller_mfp_scale=1",
        "rrea.electron_collision_loss_scale=1.0",
        "rrea.electron_scattering_theta_scale=1.000",
        "rrea.debug_photon_feedback_rate_scale=1",
        "rrea.debug_bremsstrahlung_rate_scale=1",
        "rrea.debug_compton_channel_scale=1",
        "rrea.debug_photoelectric_channel_scale=1",
        "rrea.debug_pair_channel_scale=1",
        "rrea.debug_positron_bremsstrahlung_rate_scale=1",
    ),
)
def test_retired_physics_controls_are_rejected_even_at_inert_or_unity_values(token):
    controls = _resolved_controls()
    controls["extra_warpx_arg"] = [token]
    with pytest.raises(ValueError, match="retired and forbidden by presence"):
        validate_cd_all_physics_10us_controls(controls)


def test_explicit_all_physics_values_are_accepted():
    controls = _resolved_controls()
    controls["extra_warpx_arg"] = [
        "rrea.photon_feedback=1",
        "rrea.enable_positron_transport=1",
        "rrea.debug_disable_transport=0",
    ]
    assert validate_cd_all_physics_10us_controls(controls)["all_physics_required"]


def test_200k_confirmatory_case_requires_its_fresh_cohort_and_reason():
    controls = _resolved_controls()
    controls.update(
        {
            "seed_realization_id": 200,
            "transport_rng_seed": 7_000_201,
            "macro_count": 200_000,
            "injected_real_electrons": 200_000.0,
            "cd_seed_escalation_200k": True,
            "cd_seed_escalation_reason": "100k CI half-width exceeded 3 percent",
            "cd_seed_design": "escalated_200k_unit_weight",
        }
    )
    assert validate_cd_all_physics_10us_controls(controls)["cohort"] == ("confirmatory_200k")
    controls["cd_seed_escalation_reason"] = None
    with pytest.raises(ValueError, match="reason"):
        validate_cd_all_physics_10us_controls(controls)


def test_runtime_source_set_has_exact_files_and_canonical_order_independent_digest(
    tmp_path: Path,
):
    expected_files = {}
    for index, relative in enumerate(CD_CAMPAIGN_RUNTIME_SOURCE_PATHS):
        path = tmp_path / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(f"runtime source {index}\n", encoding="utf-8")
        expected_files[relative] = sha256_file(path)

    observed = cd_campaign_runtime_source_set(tmp_path)
    assert tuple(observed["files"]) == CD_CAMPAIGN_RUNTIME_SOURCE_PATHS
    reversed_body = {
        "format": CD_CAMPAIGN_RUNTIME_SOURCE_SET_FORMAT,
        "files": dict(reversed(tuple(expected_files.items()))),
    }
    assert canonical_json_sha256(reversed_body) == observed["source_set_sha256"]
