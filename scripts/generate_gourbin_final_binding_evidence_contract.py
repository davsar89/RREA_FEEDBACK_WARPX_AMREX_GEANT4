"""Generate the final binding evidence contract for Gourbin paper runs.

This is a non-executable contract. It defines the future
``runs_gourbin_2024/final_binding_evidence.json`` file that may mark all final
particle/grid/openPMD surfaces bound only after real final solver runs and
post-run provenance validation exist.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CASE_MATRIX = ROOT / "cases" / "gourbin_2024" / "case_matrix.json"
DEFAULT_MANIFEST = ROOT / "runs_gourbin_2024" / "run_manifest.json"
DEFAULT_LAUNCH_CONTROLLER = ROOT / "runs_gourbin_2024" / "final_scan_launch_controller.json"
DEFAULT_OUTPUT_DIR = ROOT / "cases" / "gourbin_2024" / "final_binding_evidence_contract"
DEFAULT_ACCEPTANCE_TESTS = ROOT / "runs_gourbin_2024" / "final_bound_surface_acceptance_tests.json"

CONTRACT_STATUS = "final_binding_evidence_contract_ready_not_final_runs"
FAILED_STATUS = "final_binding_evidence_contract_failed"
CONTRACT_SCOPE = "final_binding_evidence_contract_only_not_final_binding_not_final_runs"
EVIDENCE_STATUS = "final_binding_evidence_ready"
EVIDENCE_SCOPE = "final_binding_evidence_from_real_final_solver_runs"

FINAL_SOLVER_SURFACES = [
    "warpx_particle_array_injection",
    "warpx_particle_push_state_readback",
    "warpx_charge_current_deposition_arrays",
    "warpx_paper_grid_field_read_write",
    "openpmd_final_diagnostic_writer",
]

REQUIRED_TOP_LEVEL_FIELDS = [
    "status",
    "scope",
    "case_count",
    "final_particle_grid_bound",
    "ready_final_solver_surface_count",
    "ready_final_solver_surfaces",
    "unbound_final_solver_surface_count",
    "unbound_final_solver_surfaces",
    "final_run_validated_count",
    "final_solver_provenance_ready_count",
    "final_bound_surface_acceptance_tests_path",
    "accepted_final_surface_count",
    "surface_acceptance_proven",
    "single_real_electron_records_used",
    "source_is_real_final_solver_run",
    "cases",
]

REQUIRED_CASE_FIELDS = [
    "case_id",
    "run_dir",
    "launch_transaction_id",
    "final_solver_provenance_path",
    "final_run_validated",
    "final_solver_provenance_ready",
    "surface_acceptance_tests_passed",
    "ready_final_solver_surfaces",
    "single_real_electron_records_used",
    "output_package_files",
]


def load_json(path: Path) -> dict[str, Any]:
    if not path.exists():
        return {}
    return json.loads(path.read_text(encoding="utf-8"))


def workspace_path(path: Path | str) -> str:
    item = Path(path)
    try:
        return str(item.resolve().relative_to(ROOT))
    except (OSError, ValueError):
        return str(path)


def by_case(payload: dict[str, Any], key: str = "case_id") -> dict[str, dict[str, Any]]:
    source = payload.get("cases", payload.get("runs", []))
    return {str(item.get(key)): item for item in source if item.get(key)}


def launch_case_map(payload: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {
        str(item.get("case_id")): item
        for item in payload.get("cases", [])
        if item.get("case_id")
    }


def expected_artifacts_from_launch(launch_case: dict[str, Any]) -> list[str]:
    transaction = launch_case.get("launch_transaction", {})
    artifacts = transaction.get("expected_success_artifacts", [])
    return [workspace_path(path) for path in artifacts]


def build_case(
    run: dict[str, Any],
    case_definition: dict[str, Any],
    launch_case: dict[str, Any],
) -> dict[str, Any]:
    case_id = str(run.get("case_id", ""))
    run_dir = str(run.get("run_dir", ""))
    provenance_path = str(
        launch_case.get(
            "final_solver_provenance_path",
            Path(run_dir) / "final_solver_provenance.json",
        )
    )
    expected_files = expected_artifacts_from_launch(launch_case)
    issues: list[str] = []
    if not case_id:
        issues.append("case_id_missing")
    if not run_dir:
        issues.append("run_dir_missing")
    if not case_definition:
        issues.append("case_missing_from_case_matrix")
    if not launch_case:
        issues.append("case_missing_from_launch_controller")
    if len(expected_files) != 8:
        issues.append("expected_output_package_file_count_not_8")
    if run.get("uses_single_real_electron_records") is not False:
        issues.append("manifest_single_real_electron_policy_not_false")
    if int(run.get("expected_seed_macro_particles_at_final_time", 0) or 0) > 10_000:
        issues.append("seed_macro_particle_cap_exceeds_10000")
    transaction = launch_case.get("launch_transaction", {})
    if transaction and transaction.get("launch_transaction_allowed_now") is not False:
        issues.append("launch_transaction_not_refused_now")
    if transaction and transaction.get("launch_transaction_attempted") is not False:
        issues.append("launch_transaction_attempted")
    return {
        "case_id": case_id,
        "injection_rate_per_s": run.get("injection_rate_per_s"),
        "run_dir": workspace_path(run_dir),
        "launch_transaction_id": launch_case.get("launch_transaction_id", ""),
        "expected_final_solver_provenance_path": workspace_path(provenance_path),
        "expected_output_package_files": expected_files,
        "expected_output_package_file_count": len(expected_files),
        "seed_schedule_path": workspace_path(str(run.get("seed_schedule_path", ""))),
        "seed_macro_particle_weight": run.get("seed_macro_particle_weight"),
        "expected_seed_macro_particles_at_final_time": run.get(
            "expected_seed_macro_particles_at_final_time"
        ),
        "injected_physical_electrons_at_final_time": run.get(
            "injected_physical_electrons_at_final_time"
        ),
        "required_ready_final_solver_surfaces": FINAL_SOLVER_SURFACES,
        "required_surface_acceptance_tests_passed": True,
        "required_single_real_electron_records_used": False,
        "validation_error_fields": issues,
        "status": (
            "final_binding_evidence_contract_case_ready_not_final_binding"
            if not issues
            else "final_binding_evidence_contract_case_failed"
        ),
    }


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Final Binding Evidence Contract",
        "",
        "Generated by `scripts/generate_gourbin_final_binding_evidence_contract.py`.",
        "",
        "This contract is not final-run evidence. It defines the strict future",
        "`final_binding_evidence.json` shape required before native smoke evidence",
        "can be promoted to executable final particle/grid binding.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Scope: `{payload['scope']}`.",
        f"- Case count: `{payload['case_count']}`.",
        f"- Validation error count: `{payload['validation_error_count']}`.",
        f"- Contract is final binding evidence: `{payload['contract_is_final_binding_evidence']}`.",
        f"- Launch allowed: `{payload['launch_allowed']}`.",
        "",
        "## Required Final Solver Surfaces",
        "",
    ]
    lines.extend(f"- `{surface}`" for surface in payload["required_final_solver_surfaces"])
    lines.extend(["", "## Required Top-Level Fields", ""])
    lines.extend(f"- `{field}`" for field in payload["required_top_level_fields"])
    lines.extend(
        [
            "",
            "## Cases",
            "",
            "| Case | Transaction | Expected Files | Status |",
            "| --- | --- | ---: | --- |",
        ]
    )
    for case in payload["cases"]:
        lines.append(
            f"| `{case['case_id']}` | `{case['launch_transaction_id']}` | "
            f"`{case['expected_output_package_file_count']}` | `{case['status']}` |"
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-matrix", type=Path, default=DEFAULT_CASE_MATRIX)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument(
        "--launch-controller",
        type=Path,
        default=DEFAULT_LAUNCH_CONTROLLER,
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    case_matrix = load_json(args.case_matrix)
    manifest = load_json(args.manifest)
    launch_controller = load_json(args.launch_controller)
    case_definitions = by_case(case_matrix)
    launch_cases = launch_case_map(launch_controller)
    cases = [
        build_case(
            run,
            case_definitions.get(str(run.get("case_id")), {}),
            launch_cases.get(str(run.get("case_id")), {}),
        )
        for run in manifest.get("runs", [])
    ]
    validation_error_count = sum(
        len(case["validation_error_fields"]) for case in cases
    )
    controller_ready = (
        launch_controller.get("status")
        == "final_scan_launch_controller_ready_refused_prelaunch_blocked"
        and int(launch_controller.get("case_count", 0) or 0) == 9
        and int(launch_controller.get("launch_transaction_count", 0) or 0) == 9
        and int(launch_controller.get("expected_success_artifact_count_per_case", 0) or 0)
        == 8
    )
    if not controller_ready:
        validation_error_count += 1
    payload = {
        "description": "Machine-checkable contract for future final binding evidence.",
        "generated_by": "scripts/generate_gourbin_final_binding_evidence_contract.py",
        "status": (
            CONTRACT_STATUS
            if len(cases) == 9 and validation_error_count == 0
            else FAILED_STATUS
        ),
        "scope": CONTRACT_SCOPE,
        "case_matrix_path": workspace_path(args.case_matrix),
        "manifest_path": workspace_path(args.manifest),
        "launch_controller_path": workspace_path(args.launch_controller),
        "final_bound_surface_acceptance_tests_path": workspace_path(
            DEFAULT_ACCEPTANCE_TESTS
        ),
        "final_binding_evidence_path": workspace_path(
            ROOT / "runs_gourbin_2024" / "final_binding_evidence.json"
        ),
        "required_accepted_final_surface_count": len(FINAL_SOLVER_SURFACES) + 1,
        "required_surface_acceptance_test_count": (len(FINAL_SOLVER_SURFACES) + 1) * 3,
        "contract_is_approval": False,
        "contract_is_final_binding_evidence": False,
        "launch_allowed": False,
        "would_start_warpx": False,
        "would_allocate_simulation_arrays": False,
        "would_write_final_solver_provenance": False,
        "would_promote_manifest": False,
        "final_particle_grid_bound": False,
        "final_run_validated": False,
        "case_count": len(cases),
        "validation_error_count": validation_error_count,
        "launch_controller_contract_ready": controller_ready,
        "required_evidence_status": EVIDENCE_STATUS,
        "required_evidence_scope": EVIDENCE_SCOPE,
        "required_final_solver_surfaces": FINAL_SOLVER_SURFACES,
        "required_ready_final_solver_surface_count": len(FINAL_SOLVER_SURFACES),
        "required_unbound_final_solver_surface_count": 0,
        "required_case_count": 9,
        "required_final_run_validated_count": 9,
        "required_final_solver_provenance_ready_count": 9,
        "required_top_level_fields": REQUIRED_TOP_LEVEL_FIELDS,
        "required_case_fields": REQUIRED_CASE_FIELDS,
        "required_boolean_true_fields": [
            "final_particle_grid_bound",
            "source_is_real_final_solver_run",
        ],
        "required_boolean_false_fields": [
            "single_real_electron_records_used",
        ],
        "required_case_boolean_true_fields": [
            "final_run_validated",
            "final_solver_provenance_ready",
        ],
        "required_case_boolean_false_fields": [
            "single_real_electron_records_used",
        ],
        "acceptance_rule": (
            "The future evidence file is accepted only when it comes from real "
            "final solver runs, all five final surfaces are ready, no final "
            "surfaces are unbound, every paper-rate case is final-run validated, "
            "and every case has final-solver provenance ready."
        ),
        "cases": cases,
    }
    args.output_dir.mkdir(parents=True, exist_ok=True)
    json_path = args.output_dir / "final_binding_evidence_contract.json"
    md_path = args.output_dir / "final_binding_evidence_contract.md"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_markdown(md_path, payload)
    print(
        "Wrote final binding evidence contract; "
        f"status={payload['status']} cases={len(cases)} "
        f"validation_errors={validation_error_count}"
    )
    if payload["status"] != CONTRACT_STATUS:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
