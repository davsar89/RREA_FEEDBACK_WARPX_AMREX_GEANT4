"""Lean contract tests for the all-physics 10 us C&D campaign planner."""

from __future__ import annotations

import hashlib
import json
import os
import shlex
import shutil
import subprocess
import sys
from pathlib import Path, PurePosixPath

import pytest


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "cluster/olivia"))

from submit_rrea_cd_campaign import (  # noqa: E402
    CAMPAIGN_PLAN_FORMAT,
    CANONICAL_SBATCH,
    CD_ALL_PHYSICS_10US_E0_KV_PER_M,
    CampaignExecutionInputs,
    _canonical_sha256,
    _campaign_case_record,
    _filter_resource_limited_cases,
    _load_geometry_certificate,
    _resolve_existing_remote_file,
    _require_exact_canonical_case_records,
    _require_resume_campaign_id,
    _validate_all_physics_base_input,
    _validate_dt_rungs,
    _validate_submission_batch,
    build_cases,
    build_restart_resume_cases,
    case_environment,
    expected_case_control_contract,
    parse_args,
    sbatch_command,
)
from rrea_cd_contract import (  # noqa: E402
    CD_CAMPAIGN_DRIVER_ARGUMENT_KEYS,
    CD_COHORT_CONFIRMATORY_100K,
    CD_COHORT_CONFIRMATORY_200K,
    CD_COHORT_ENGINEERING,
    canonical_cd_campaign_control_contract,
)
import run_rrea_profiled_video_capture as capture_runner  # noqa: E402
from rrea_cd_report_analysis import (  # noqa: E402
    REQUIRED_LOCAL_ELIGIBILITY_GATES,
    _certificate_source_eligibility_fields,
    _comparison_source_evidence,
)
from report_rrea_coleman_dwyer_production import (  # noqa: E402
    canonical_stage_plan_is_complete,
)


TEST_EXECUTION_INPUTS = CampaignExecutionInputs(
    repo_root=PurePosixPath("/project/root/repo_amrex_latest"),
    warpx_exe=PurePosixPath("/project/root/bin/warpx.rz"),
    warpx_executable_sha256="1" * 64,
    manifest=PurePosixPath(
        "/project/root/repo_amrex_latest/rrea_transport_tables/schema6/production/manifest.json"
    ),
    manifest_sha256="2" * 64,
    canonical_sbatch_sha256="3" * 64,
    runner_source_set_sha256="8" * 64,
    base_input_sha256="4" * 64,
    field_profile_sha256="5" * 64,
    density_profile_sha256="6" * 64,
    threshold_profile_sha256="7" * 64,
)
DEFAULT_BASE_INPUT = ROOT / "cases/rrea/production/inputs"


def test_dt_matrix_is_all_physics_exact_and_has_no_e125():
    cases = build_cases("dt-matrix")
    assert len(cases) == 27
    assert len({case.case_id for case in cases}) == 27
    assert {case.e0_kv_per_m for case in cases} == {90.0, 105.0, 119.0}
    assert {case.dt_ns for case in cases} == {2.5, 1.25, 0.625}
    assert {case.realization_id for case in cases} == {0, 1, 2}
    for point in {(case.e0_kv_per_m, case.dt_ns) for case in cases}:
        seeds = {
            case_environment(
                case,
                campaign_id="audit",
                remote_root=Path("/project/root"),
            )["PROFILED_VIDEO_TRANSPORT_RNG_SEED"]
            for case in cases
            if (case.e0_kv_per_m, case.dt_ns) == point
        }
        assert len(seeds) == 3


def test_confirmatory_scan_is_the_exact_thirteen_point_ten_run_scope():
    cases = build_cases("e0-scan", accepted_dt_ns=0.625)
    assert len(cases) == 130
    assert tuple(sorted({case.e0_kv_per_m for case in cases})) == tuple(
        CD_ALL_PHYSICS_10US_E0_KV_PER_M
    )
    assert {case.realization_id for case in cases} == set(range(100, 110))
    assert {
        expected_case_control_contract(
            case,
            campaign_id="audit",
            remote_root=Path("/project/root"),
            execution_inputs=TEST_EXECUTION_INPUTS,
        )["resolved_driver_arguments"]["macro_count"]
        for case in cases
    } == {100_000}


def test_reporter_accepts_actual_planner_records_without_schema_replication():
    cases = build_cases("e0-scan", accepted_dt_ns=0.625)
    records = [
        _campaign_case_record(
            case,
            campaign_id="audit",
            remote_root=Path("/project/root"),
            execution_inputs=TEST_EXECUTION_INPUTS,
            canonical_sbatch=CANONICAL_SBATCH,
        )
        for case in cases
    ]
    plan = {
        "stage": "e0-scan",
        "cohort": CD_COHORT_CONFIRMATORY_100K,
        "resource_limited_e0_peak_kv_per_m": [],
        "cases": records,
    }
    assert canonical_stage_plan_is_complete(plan)


def test_campaign_sbatch_argv_matches_runner_parser_and_authenticated_contract(
    monkeypatch,
):
    if os.name == "nt":
        shell_launcher = shutil.which("wsl")
        shell_prefix = [shell_launcher, "-e", "bash", "-c"] if shell_launcher else None
    else:
        bash = shutil.which("bash")
        shell_launcher = bash
        shell_prefix = [bash, "-c"] if bash else None
    if shell_launcher is None or shell_prefix is None:
        pytest.skip("bash is required to exercise the canonical sbatch argv builder")

    case = build_cases(
        "e0-scan",
        accepted_dt_ns=0.625,
        realization_ids=(100,),
    )[0]
    environment = case_environment(
        case,
        campaign_id="audit",
        remote_root=Path("/project/root"),
        execution_inputs=TEST_EXECUTION_INPUTS,
    )
    sbatch_text = CANONICAL_SBATCH.read_text(encoding="utf-8")
    start = sbatch_text.index("CAPTURE_ARGS=(")
    end = sbatch_text.index("\nrotate_checkpoints &", start)
    argv_builder = sbatch_text[start:end]
    process_environment = {
        **environment,
        "SLURM_NTASKS": "16",
        "SLURM_CPUS_PER_TASK": "2",
    }
    exported_environment = "\n".join(
        f"export {key}={shlex.quote(str(value))}"
        for key, value in sorted(process_environment.items())
    )
    shell = "\n".join(
        (
            "set -euo pipefail",
            exported_environment,
            'WARPX_EXE="${RREA_WARPX_EXE}"',
            'OUT="${PROFILED_VIDEO_SCRATCH_OUT}"',
            'CAPTURE_OUT="${OUT}/capture"',
            'MANIFEST="${PROFILED_INTERACTION_MANIFEST}"',
            'PYTHON_BIN="python3"',
            argv_builder,
            "printf '%s\\n' \"${CAPTURE_ARGS[@]}\"",
        )
    )
    completed = subprocess.run(
        [*shell_prefix, shell],
        check=False,
        capture_output=True,
        text=True,
        env=os.environ.copy(),
    )
    assert completed.returncode == 0, completed.stderr
    argv = completed.stdout.splitlines()
    assert argv[0] == "scripts/run_rrea_profiled_video_capture.py"

    monkeypatch.setattr(sys, "argv", ["run_rrea_profiled_video_capture.py", *argv[1:]])
    parsed = capture_runner.parse_args()
    parser_destinations = set(vars(parsed))
    runtime_derived = {
        "cd_plane_z_m",
        "effective_max_step",
        "effective_omp_threads",
        "resolved_restart_checkpoint",
    }
    assert parser_destinations | runtime_derived == set(CD_CAMPAIGN_DRIVER_ARGUMENT_KEYS)
    assert parser_destinations.isdisjoint(runtime_derived)

    planned = expected_case_control_contract(
        case,
        campaign_id="audit",
        remote_root=Path("/project/root"),
        execution_inputs=TEST_EXECUTION_INPUTS,
    )["resolved_driver_arguments"]
    path_defaults_resolved_from_the_remote_repo = {
        "base_input",
        "field_profile",
        "density_profile",
    }

    def normalized(value):
        if isinstance(value, Path):
            return value.as_posix()
        return value

    for key in parser_destinations - path_defaults_resolved_from_the_remote_repo:
        assert normalized(getattr(parsed, key)) == planned[key], key


def test_confirmatory_scan_remains_130_cases_unless_e119_is_resource_limited():
    cases = build_cases("e0-scan", accepted_dt_ns=0.625)
    unchanged = _filter_resource_limited_cases(
        cases,
        resource_limited_e0=set(),
    )
    assert len(unchanged) == 130
    assert {case.e0_kv_per_m for case in unchanged} == set(CD_ALL_PHYSICS_10US_E0_KV_PER_M)

    partial = _filter_resource_limited_cases(
        cases,
        resource_limited_e0={119.0},
    )
    assert len(partial) == 120
    assert {case.e0_kv_per_m for case in partial} == (
        set(CD_ALL_PHYSICS_10US_E0_KV_PER_M) - {119.0}
    )
    with pytest.raises(ValueError, match="only E119"):
        _filter_resource_limited_cases(
            cases,
            resource_limited_e0={105.0},
        )


def test_arbitrary_halving_rungs_and_non_halving_rejection():
    refined = build_cases(
        "dt-matrix",
        dt_rungs_ns=(0.625, 0.3125, 0.15625),
    )
    assert {case.dt_ns for case in refined} == {0.625, 0.3125, 0.15625}
    assert len(refined) == 27
    assert _validate_dt_rungs((0.078125, 2.5)) == (2.5, 0.078125)
    with pytest.raises(ValueError, match="halving ladder"):
        _validate_dt_rungs((1.0,))


def test_geometry_stage_covers_both_required_anchor_fields():
    geometry = build_cases("geometry", accepted_dt_ns=0.625)
    assert len(geometry) == 12
    assert {case.e0_kv_per_m for case in geometry} == {105.0, 119.0}
    assert {(case.domain_radius_m, case.n_cell_r) for case in geometry} == {
        (2400.0, 480),
        (10000.0, 2000),
    }
    tapered = [case for case in geometry if case.domain_radius_m == 10000.0]
    assert {(case.field_taper_r_start_m, case.field_taper_r_end_m) for case in tapered} == {
        (2000.0, 10000.0)
    }
    confirmatory = build_cases(
        "geometry",
        accepted_dt_ns=0.625,
        cohort=CD_COHORT_CONFIRMATORY_100K,
    )
    assert len(confirmatory) == 60
    assert {case.realization_id for case in confirmatory} == set(range(100, 110))
    assert {(case.domain_radius_m, case.n_cell_r) for case in confirmatory} == {
        (1200.0, 240),
        (2400.0, 480),
        (10000.0, 2000),
    }
    for e0 in (105.0, 119.0):
        for realization_id in range(100, 110):
            variants = {
                case.domain_radius_m
                for case in confirmatory
                if case.e0_kv_per_m == e0 and case.realization_id == realization_id
            }
            assert variants == {1200.0, 2400.0, 10000.0}


@pytest.mark.parametrize(
    ("stage", "kwargs", "cohort"),
    [
        ("dt-matrix", {}, CD_COHORT_CONFIRMATORY_100K),
        ("dt-matrix", {}, CD_COHORT_CONFIRMATORY_200K),
        ("e0-scan", {"accepted_dt_ns": 0.625}, CD_COHORT_ENGINEERING),
        ("e0-scan", {"accepted_dt_ns": 0.625}, CD_COHORT_CONFIRMATORY_200K),
        (
            "stats-escalation",
            {"accepted_dt_ns": 0.625, "target_e0_kv_per_m": 105.0},
            CD_COHORT_CONFIRMATORY_100K,
        ),
        (
            "stats-escalation",
            {"accepted_dt_ns": 0.625, "target_e0_kv_per_m": 105.0},
            CD_COHORT_ENGINEERING,
        ),
        ("geometry", {"accepted_dt_ns": 0.625}, CD_COHORT_CONFIRMATORY_200K),
    ],
)
def test_campaign_stages_reject_wrong_cohorts(stage, kwargs, cohort):
    with pytest.raises(ValueError, match="does not permit cohort"):
        build_cases(stage, cohort=cohort, **kwargs)


def test_fixed_cohorts_and_seed_counts_fail_closed():
    engineering = build_cases(
        "dt-matrix",
        cohort=CD_COHORT_ENGINEERING,
        realization_ids=(0,),
    )
    assert {case.realization_id for case in engineering} == {0}
    confirm = build_cases(
        "e0-scan",
        accepted_dt_ns=0.625,
        cohort=CD_COHORT_CONFIRMATORY_100K,
        realization_ids=(100, 109),
    )
    assert {case.realization_id for case in confirm} == {100, 109}
    reason = "fresh 100k ensemble exceeded the 3 percent CI gate"
    escalated = build_cases(
        "stats-escalation",
        accepted_dt_ns=0.625,
        target_e0_kv_per_m=107.5,
        cohort=CD_COHORT_CONFIRMATORY_200K,
        seed_escalation_reason=reason,
    )
    assert len(escalated) == 10
    assert {case.realization_id for case in escalated} == set(range(200, 210))
    assert {
        expected_case_control_contract(
            case,
            campaign_id="audit",
            remote_root=Path("/project/root"),
            execution_inputs=TEST_EXECUTION_INPUTS,
        )["resolved_driver_arguments"]["macro_count"]
        for case in escalated
    } == {200_000}
    with pytest.raises(ValueError, match="must be selected"):
        build_cases(
            "e0-scan",
            accepted_dt_ns=0.625,
            realization_ids=(0,),
        )


def test_stats_escalation_requires_an_explicit_human_reason():
    with pytest.raises(ValueError, match="requires an explicit reason"):
        build_cases(
            "stats-escalation",
            accepted_dt_ns=0.625,
            target_e0_kv_per_m=107.5,
        )


def test_case_environment_locks_all_physics_ten_us_and_minimal_video():
    case = build_cases(
        "e0-scan",
        accepted_dt_ns=1.25,
        realization_ids=(100,),
    )[0]
    env = case_environment(
        case,
        campaign_id="audit",
        remote_root=Path("/project/root"),
        execution_inputs=TEST_EXECUTION_INPUTS,
    )
    assert env["PROFILED_VIDEO_STOP_TIME_S"] == "1.0000000000000001e-05"
    assert env["PROFILED_VIDEO_CAPTURE_FINAL_TIME_S"] == "1e-5"
    assert "PROFILED_VIDEO_DISABLE_PHOTON_FEEDBACK_SENSITIVITY" not in env
    assert env["PROFILED_VIDEO_SEED_SOURCE_MODEL"] == "coleman_dwyer_7p2mev"
    assert env["PROFILED_VIDEO_TRANSPORT_RNG_SEED"] == "7000101"
    assert env["PROFILED_VIDEO_EARLY_FRAMES"] == "2"
    assert env["PROFILED_VIDEO_LATE_FRAMES"] == "2"
    assert env["PROFILED_VIDEO_NR"] == "64"
    assert env["PROFILED_VIDEO_NZ"] == "128"
    assert env["PROFILED_VIDEO_R_MAX_M"] == "1200"
    assert env["PROFILED_VIDEO_REMOTE_RENDER"] == "0"
    assert env["PROFILED_VIDEO_POPULATION_TARGET"] == "0"

    geometry_cases = build_cases(
        "geometry",
        accepted_dt_ns=1.25,
        realization_ids=(0,),
    )
    assert {
        case_environment(
            geometry_case,
            campaign_id="audit",
            remote_root=Path("/project/root"),
            execution_inputs=TEST_EXECUTION_INPUTS,
        )["PROFILED_VIDEO_R_MAX_M"]
        for geometry_case in geometry_cases
    } == {"2400", "10000"}
    for geometry_case in geometry_cases:
        contract = expected_case_control_contract(
            geometry_case,
            campaign_id="audit",
            remote_root=Path("/project/root"),
            execution_inputs=TEST_EXECUTION_INPUTS,
        )
        assert (
            contract["resolved_driver_arguments"]["video_r_max_m"]
            == geometry_case.domain_radius_m
        )

    assert {
        "feedback_mode",
        "stop_time_s",
        "seed_source_model",
        "population_target_electron_macros",
        "transport_rng_seed",
        "macro_count",
    }.isdisjoint(case.__dict__)


def test_runner_owned_base_input_has_semantic_all_physics_contract():
    # The genuine content is the CALL itself against the real production deck
    # (the validator refuses to return unless every all-physics key holds);
    # only the literal "1"-vs-"true" spelling needs one explicit pin.
    assignments = _validate_all_physics_base_input(DEFAULT_BASE_INPUT)
    assert assignments["rrea.enable"] == "1"


@pytest.mark.parametrize(
    ("old", "new", "message"),
    [
        ("rrea.enable = 1", "rrea.enable = 0", "rrea.enable=1"),
        (
            "rrea.photon_feedback = 1",
            "rrea.photon_feedback = 0",
            "rrea.photon_feedback=1",
        ),
        (
            "rrea.enable_positron_transport = 1",
            "rrea.enable_positron_transport = 0",
            "rrea.enable_positron_transport=1",
        ),
        (
            "rrea.replace_warpx_poisson = 1",
            "rrea.replace_warpx_poisson = 0",
            "rrea.replace_warpx_poisson=1",
        ),
        (
            "warpx.do_electrostatic = labframe",
            "warpx.do_electrostatic = none",
            "warpx.do_electrostatic=labframe",
        ),
        (
            "rrea_electrons.do_not_deposit = 0",
            "rrea_electrons.do_not_deposit = 1",
            "rrea_electrons.do_not_deposit=0",
        ),
        (
            "particles.species_names = rrea_electrons rrea_photons rrea_positrons",
            "particles.species_names = rrea_electrons rrea_photons",
            "exactly the electron, photon",
        ),
    ],
)
def test_runner_owned_base_input_rejects_physics_off_drift(tmp_path, old, new, message):
    text = DEFAULT_BASE_INPUT.read_text(encoding="utf-8")
    assert text.count(old) == 1
    path = tmp_path / "inputs"
    path.write_text(text.replace(old, new, 1), encoding="utf-8")
    with pytest.raises(ValueError, match=message):
        _validate_all_physics_base_input(path)


def test_runner_owned_base_input_scale_keys_must_be_exactly_unity(tmp_path):
    # The three physical scale factors are tolerated in a runner-owned deck
    # only at exactly 1.0.  This branch of submit_rrea_cd_campaign had no
    # coverage in either direction.
    text = DEFAULT_BASE_INPUT.read_text(encoding="utf-8")
    path = tmp_path / "inputs"
    path.write_text(
        text + "rrea.hard_moller_mfp_scale = 1.0\n", encoding="utf-8"
    )
    _validate_all_physics_base_input(path)
    path.write_text(
        text + "rrea.electron_collision_loss_scale = 0.9\n", encoding="utf-8"
    )
    with pytest.raises(ValueError, match="requires rrea.electron_collision_loss_scale=1.0"):
        _validate_all_physics_base_input(path)
    path.write_text(
        text + "rrea.electron_scattering_theta_scale = nope\n", encoding="utf-8"
    )
    with pytest.raises(ValueError, match="nonnumeric"):
        _validate_all_physics_base_input(path)


def test_runner_owned_base_input_rejects_debug_controls_and_duplicates(tmp_path):
    text = DEFAULT_BASE_INPUT.read_text(encoding="utf-8")
    debug_path = tmp_path / "debug_inputs"
    debug_path.write_text(
        text + "\nrrea.debug_transport_sensitivity_enable = 0\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="debug or sensitivity"):
        _validate_all_physics_base_input(debug_path)

    duplicate_path = tmp_path / "duplicate_inputs"
    duplicate_path.write_text(
        text + "\nrrea.photon_feedback = 1\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="repeats protected"):
        _validate_all_physics_base_input(duplicate_path)


def test_restart_resume_preserves_same_ten_us_target_and_attempt_history():
    source = build_cases(
        "e0-scan",
        accepted_dt_ns=0.625,
        realization_ids=(100,),
    )[0]
    record = {
        **source.__dict__,
        "environment": case_environment(
            source,
            campaign_id="source-campaign",
            remote_root=Path("/project/root"),
        ),
    }
    source_contract_sha = "a" * 64
    resumed = build_restart_resume_cases(
        {"format": CAMPAIGN_PLAN_FORMAT, "cases": [record]},
        selected_case_ids=(source.case_id,),
        source_plan_contract_sha256=source_contract_sha,
    )
    assert len(resumed) == 1
    assert resumed[0].restart_checkpoint == "auto"
    assert resumed[0].output_case_id == source.case_id
    assert resumed[0].attempt_history == (source_contract_sha,)

    record["environment"]["PROFILED_VIDEO_STOP_TIME_S"] = "2e-5"
    with pytest.raises(ValueError, match="exactly 10 us"):
        build_restart_resume_cases(
            {"cases": [record]},
            selected_case_ids=(source.case_id,),
            source_plan_contract_sha256=source_contract_sha,
        )


def test_every_case_delegates_to_the_one_canonical_sbatch():
    case = build_cases("dt-matrix", realization_ids=(0,))[0]
    command = sbatch_command(
        case,
        campaign_id="audit",
        remote_root=Path("/project/root"),
        execution_inputs=TEST_EXECUTION_INPUTS,
    )
    assert command[0] == "sbatch"
    assert command[-1] == str(CANONICAL_SBATCH)
    assert not any("run_rrea_profiled_video_capture.py" in token for token in command)
    assert "--ntasks=16" in command
    assert "--cpus-per-task=2" in command
    export = next(token for token in command if token.startswith("--export="))
    assert not export.startswith("--export=ALL,")
    assert "PROFILED_VIDEO_DISABLE_PHOTON_FEEDBACK_SENSITIVITY" not in export


@pytest.mark.parametrize(
    ("control", "altered"),
    [
        ("n_cell_z", 999),
        ("transport_rng_seed", 123),
        ("ranks", 8),
        ("checkpoint_interval", 17),
        ("video_capture_final_time_s", 20.0e-6),
    ],
)
def test_resolved_control_contract_binds_every_campaign_axis(control, altered):
    case = build_cases("dt-matrix", realization_ids=(0,))[0]
    contract = expected_case_control_contract(
        case,
        campaign_id="audit",
        remote_root=Path("/project/root"),
        execution_inputs=TEST_EXECUTION_INPUTS,
    )
    resolved = dict(contract["resolved_driver_arguments"])
    resolved["resolved_restart_checkpoint"] = None
    resolved[control] = altered
    changed = canonical_cd_campaign_control_contract(resolved, contract["artifact_hashes"])
    assert changed["resolved_controls_sha256"] != contract["resolved_controls_sha256"]


def test_retired_fluid_continuation_export_cannot_enter_campaign_contract():
    case = build_cases("dt-matrix", realization_ids=(0,))[0]
    contract = expected_case_control_contract(
        case,
        campaign_id="audit",
        remote_root=Path("/project/root"),
        execution_inputs=TEST_EXECUTION_INPUTS,
    )
    resolved = dict(contract["resolved_driver_arguments"])
    assert "fluid_continuation_export" not in resolved
    resolved["resolved_restart_checkpoint"] = None
    resolved["fluid_continuation_export"] = True
    with pytest.raises(ValueError, match="fluid_continuation_export"):
        canonical_cd_campaign_control_contract(resolved, contract["artifact_hashes"])


def test_remote_file_resolution_records_the_canonical_target(monkeypatch):
    target = Path("/project/shared/manifest.json")
    monkeypatch.setattr(Path, "resolve", lambda self, strict=False: target)
    monkeypatch.setattr(Path, "is_file", lambda self: self == target)
    assert _resolve_existing_remote_file(
        Path("/project/source/schema6/production/manifest.json"),
        option="--manifest",
    ) == PurePosixPath("/project/shared/manifest.json")


def test_restart_plan_must_keep_campaign_id():
    matching = {
        "campaign_id": "campaign-a",
        "authenticated_plan_contract": {"campaign_id": "campaign-a"},
    }
    _require_resume_campaign_id(matching, "campaign-a")
    with pytest.raises(ValueError, match="campaign_id differs"):
        _require_resume_campaign_id(matching, "campaign-b")
    drifted_contract = {
        **matching,
        "authenticated_plan_contract": {"campaign_id": "campaign-b"},
    }
    with pytest.raises(ValueError, match="campaign_id differs"):
        _require_resume_campaign_id(drifted_contract, "campaign-a")


def test_geometry_certificate_loader_rejects_an_obsolete_wrapper(tmp_path):
    body = _geometry_certificate_body()
    certificate = {**body, "certificate_sha256": _canonical_sha256(body)}
    path = tmp_path / "wrapped_geometry.json"
    path.write_text(json.dumps({"geometry_certificate": certificate}), encoding="utf-8")
    with pytest.raises(ValueError, match="format"):
        _load_geometry_certificate(
            path,
            hashlib.sha256(path.read_bytes()).hexdigest(),
        )


def _geometry_certificate_body(accepted_dt_s=0.625e-9):
    eligible_source = {
        "ensemble_sha256": "b" * 64,
        "eligibility": {
            **{gate: True for gate in REQUIRED_LOCAL_ELIGIBILITY_GATES},
            "all_required_local_gates_pass": True,
            "reason_codes": [],
        },
    }
    source_fields = _certificate_source_eligibility_fields(
        [_comparison_source_evidence({"narrow": eligible_source, "wide": eligible_source})]
    )

    def comparison(e0):
        return {
            "e0_peak_kv_per_m": e0,
            "dt_s": accepted_dt_s,
            "matched_realizations": ["0", "1", "2"],
            "all_source_ensembles_locally_eligible": True,
            "status": "PASS",
        }

    return {
        "format": "rrea_cd_geometry_certificate_v1",
        "status": "PASS",
        "accepted_dt_s": accepted_dt_s,
        "transfer_contract_sha256": "a" * 64,
        "required_geometry": {
            "radial_domains_m": [1200.0, 2400.0],
            "production_taper_domain_m": 10000.0,
            "production_taper_start_end_m": [2000.0, 10000.0],
            "e0_peak_kv_per_m": [105.0, 119.0],
        },
        "entries": [
            {
                "e0_peak_kv_per_m": e0,
                "status": "PASS",
                "seed_count": 100_000,
                "seed_design": "initial_100k_unit_weight",
                "seed_escalation_reason": None,
                "realization_cohort": {
                    "name": CD_COHORT_ENGINEERING,
                    "complete": True,
                    "definitive": False,
                    "realization_ids": [0, 1, 2],
                    "expected_realization_ids": [0, 1, 2],
                    "reason": None,
                },
                "radial_boundary": comparison(e0),
                "production_taper": comparison(e0),
            }
            for e0 in (105.0, 119.0)
        ],
        "covered_e0_peak_kv_per_m": [105.0, 119.0],
        "resource_limited_e0_peak_kv_per_m": [],
        "lower_field_progression_authorized": True,
        **source_fields,
        "reason_codes": [],
    }


def test_geometry_certificate_requires_exact_all_physics_fixed_cohort(tmp_path):
    body = _geometry_certificate_body()
    certificate = {**body, "certificate_sha256": _canonical_sha256(body)}
    path = tmp_path / "geometry.json"
    path.write_text(json.dumps(certificate), encoding="utf-8")
    file_sha = hashlib.sha256(path.read_bytes()).hexdigest()
    assert _load_geometry_certificate(path, file_sha)["status"] == "PASS"

    mixed = json.loads(json.dumps(body))
    mixed["entries"][0]["production_taper"]["matched_realizations"] = [
        str(value) for value in range(100, 110)
    ]
    mixed_certificate = {
        **mixed,
        "certificate_sha256": _canonical_sha256(mixed),
    }
    mixed_path = tmp_path / "mixed_geometry.json"
    mixed_path.write_text(json.dumps(mixed_certificate), encoding="utf-8")
    with pytest.raises(ValueError, match="mix cohorts"):
        _load_geometry_certificate(
            mixed_path,
            hashlib.sha256(mixed_path.read_bytes()).hexdigest(),
        )


def test_cli_exposes_fixed_cohort_selection_and_two_job_throttle():
    args = parse_args(
        [
            "--stage",
            "dt-matrix",
            "--campaign-id",
            "audit",
            "--manifest",
            "/project/manifest.json",
            "--cohort",
            CD_COHORT_ENGINEERING,
            "--realization-id",
            "0",
            "--e0-kv-per-m",
            "90",
            "--canonical-stage-plan",
            "/project/canonical-dt.json",
            "--canonical-stage-plan-file-sha256",
            "d" * 64,
            "--output-json",
            "/project/dt-shard.json",
            "--dt-rung-ns",
            "0.15625",
            "--max-in-flight",
            "2",
            "--memory-review-evidence",
            "job 12345 reviewed: MaxRSS/output/checkpoint acceptable",
        ]
    )
    assert args.cohort == CD_COHORT_ENGINEERING
    assert args.realization_id == [0]
    assert args.e0_kv_per_m == [90.0]
    assert args.dt_rung_ns == [0.15625]
    assert args.max_in_flight == 2
    assert args.memory_review_evidence.startswith("job 12345 reviewed")
    assert not hasattr(args, "seed_count")


def test_two_job_throttle_requires_explicit_memory_review_evidence():
    common = [
        "--stage",
        "dt-matrix",
        "--campaign-id",
        "audit",
        "--manifest",
        "/project/manifest.json",
        "--max-in-flight",
        "2",
    ]
    with pytest.raises(SystemExit):
        parse_args(common)
    assert (
        parse_args(
            [
                *common,
                "--memory-review-evidence",
                "completed job 12345 MaxRSS and output reviewed",
            ]
        ).max_in_flight
        == 2
    )


def test_high_field_submission_requires_one_case_at_a_time():
    high = build_cases(
        "e0-scan",
        accepted_dt_ns=0.625,
        realization_ids=(100, 101),
    )
    high = [case for case in high if case.e0_kv_per_m == 119.0]
    with pytest.raises(ValueError, match="limited to one exact case"):
        _validate_submission_batch(high)
    _validate_submission_batch(high[:1])


def test_selected_scan_shard_requires_canonical_parent_plan_reference():
    common = [
        "--stage",
        "e0-scan",
        "--campaign-id",
        "audit",
        "--accepted-dt-ns",
        "0.625",
        "--manifest",
        "/project/manifest.json",
        "--geometry-certificate",
        "/project/geometry.json",
        "--geometry-certificate-file-sha256",
        "c" * 64,
        "--case-id",
        "scan_cd_e119_dt0p625ns_r1200_seed100000_r100",
        "--output-json",
        "/project/scan-shard.json",
    ]
    with pytest.raises(SystemExit):
        parse_args(common)
    parsed = parse_args(
        [
            *common,
            "--canonical-stage-plan",
            "/project/canonical-scan.json",
            "--canonical-stage-plan-file-sha256",
            "d" * 64,
        ]
    )
    assert parsed.canonical_stage_plan == Path("/project/canonical-scan.json")


# One row: the selected-subset guard in parse_args is a single stage-agnostic
# condition, so extra stages drive the identical branch (the e0-scan direction
# is additionally covered through a different selector member by
# test_selected_scan_shard_requires_canonical_parent_plan_reference).
@pytest.mark.parametrize("stage", ["dt-matrix"])
def test_every_selected_stage_subset_requires_a_canonical_parent(stage):
    common = [
        "--stage",
        stage,
        "--campaign-id",
        "audit",
        "--manifest",
        "/project/manifest.json",
        "--realization-id",
        "0" if stage != "e0-scan" else "100",
    ]
    if stage in {"geometry", "e0-scan"}:
        common.extend(
            [
                "--accepted-dt-ns",
                "0.625",
            ]
        )
    if stage == "e0-scan":
        common.extend(
            [
                "--geometry-certificate",
                "/project/geometry.json",
                "--geometry-certificate-file-sha256",
                "c" * 64,
            ]
        )
    with pytest.raises(SystemExit):
        parse_args(common)
    parsed = parse_args(
        [
            *common,
            "--canonical-stage-plan",
            "/project/canonical-stage.json",
            "--canonical-stage-plan-file-sha256",
            "d" * 64,
            "--output-json",
            f"/project/{stage}-shard.json",
        ]
    )
    assert parsed.canonical_stage_plan == Path("/project/canonical-stage.json")


def test_canonical_parent_case_set_fails_closed():
    expected = [{"case_id": "a"}, {"case_id": "b"}]
    parent = {
        "document": {"cases": expected},
        "plan_contract_sha256": "a" * 64,
    }
    _require_exact_canonical_case_records(parent, expected, label="canonical")
    with pytest.raises(ValueError, match="exact complete"):
        _require_exact_canonical_case_records(
            {"document": {"cases": expected[:1]}},
            expected,
            label="canonical",
        )


def test_stats_escalation_requires_authenticated_100k_source_scan_parent():
    common = [
        "--stage",
        "stats-escalation",
        "--campaign-id",
        "audit",
        "--accepted-dt-ns",
        "0.625",
        "--target-e0-kv-per-m",
        "105",
        "--manifest",
        "/project/manifest.json",
        "--geometry-certificate",
        "/project/geometry.json",
        "--geometry-certificate-file-sha256",
        "c" * 64,
        "--seed-escalation-reason",
        "100k CI exceeds 3 percent",
        "--output-json",
        "/project/stats-canonical.json",
    ]
    with pytest.raises(SystemExit):
        parse_args(common)
    parsed = parse_args(
        [
            *common,
            "--statistics-source-e0-scan-plan",
            "/project/canonical-scan.json",
            "--statistics-source-e0-scan-plan-file-sha256",
            "e" * 64,
        ]
    )
    assert parsed.statistics_source_e0_scan_plan == Path("/project/canonical-scan.json")
    with pytest.raises(SystemExit):
        parse_args(
            [
                *common,
                "--statistics-source-e0-scan-plan",
                "/project/canonical-scan.json",
                "--statistics-source-e0-scan-plan-file-sha256",
                "e" * 64,
                "--output-json",
                "/project/canonical-scan.json",
            ]
        )
    selected = [
        *common,
        "--statistics-source-e0-scan-plan",
        "/project/canonical-scan.json",
        "--statistics-source-e0-scan-plan-file-sha256",
        "e" * 64,
        "--realization-id",
        "200",
        "--output-json",
        "/project/stats-shard.json",
    ]
    with pytest.raises(SystemExit):
        parse_args(selected)
    assert parse_args(
        [
            *selected,
            "--canonical-stage-plan",
            "/project/canonical-stats.json",
            "--canonical-stage-plan-file-sha256",
            "f" * 64,
        ]
    ).canonical_stage_plan == Path("/project/canonical-stats.json")
