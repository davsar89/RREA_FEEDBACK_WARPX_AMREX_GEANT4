"""Validate final-solver provenance for Gourbin paper-run promotion.

This script does not promote runs.  It checks whether each manifest entry has a
machine-readable final-solver provenance file satisfying the independent
assessment contract.  The current expected result is that no case is ready:
the packaged outputs are candidate/reduced evidence and do not have final solver
provenance yet.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CONTRACT = (
    ROOT
    / "cases"
    / "gourbin_2024"
    / "final_solver_provenance_contract"
    / "final_solver_provenance_contract.json"
)
DEFAULT_MANIFEST = ROOT / "runs_gourbin_2024" / "run_manifest.json"
DEFAULT_OUTPUT_DIR = ROOT / "runs_gourbin_2024"

PASS_STATUS = "final_solver_provenance_validation_passed"
MISSING_STATUS = "final_solver_provenance_validation_ready_missing_final_solver_evidence"
FAILED_STATUS = "final_solver_provenance_validation_failed"
EXPECTED_CURRENT_ISSUES = {
    "provenance_file_missing",
    "manifest_solver_or_physics_label_nonfinal",
}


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


def resolve_workspace_path(path: str | Path) -> Path:
    item = Path(path)
    return item if item.is_absolute() else ROOT / item


def equivalent_workspace_paths(left: str | Path, right: str | Path) -> bool:
    return workspace_path(resolve_workspace_path(left)) == workspace_path(
        resolve_workspace_path(right)
    )


def nearly_equal(left: Any, right: Any) -> bool:
    try:
        left_value = float(left)
        right_value = float(right)
    except (TypeError, ValueError):
        return left == right
    if math.isnan(left_value) or math.isnan(right_value):
        return False
    scale = max(abs(left_value), abs(right_value), 1.0)
    return abs(left_value - right_value) <= 1.0e-10 * scale


def contract_by_case(contract: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {
        str(case.get("case_id")): case
        for case in contract.get("cases", [])
        if case.get("case_id")
    }


def label_has_disallowed_token(
    run: dict[str, Any],
    disallowed_tokens: list[str],
) -> bool:
    label = f"{run.get('solver', '')} {run.get('physics_package', '')}".lower()
    return any(token.lower() in label for token in disallowed_tokens)


def add_required_field_issues(
    provenance: dict[str, Any],
    required_fields: list[str],
    issues: list[str],
) -> None:
    missing = [field for field in required_fields if field not in provenance]
    if missing:
        issues.append("required_provenance_fields_missing:" + ",".join(missing))


def add_required_flag_issues(
    provenance: dict[str, Any],
    required_true: dict[str, list[str]],
    required_false: dict[str, list[str]],
    issues: list[str],
) -> None:
    for section, keys in required_true.items():
        section_payload = provenance.get(section, {})
        for key in keys:
            if section_payload.get(key) is not True:
                issues.append(f"{section}.{key}_not_true")
    for section, keys in required_false.items():
        section_payload = provenance.get(section, {})
        for key in keys:
            if section_payload.get(key) is not False:
                issues.append(f"{section}.{key}_not_false")


def add_same_setup_issues(
    provenance: dict[str, Any],
    contract_case: dict[str, Any],
    issues: list[str],
) -> None:
    same_setup = provenance.get("same_setup", {})
    required = contract_case.get("same_setup_required_values", {})
    mismatches = [
        key
        for key, expected in required.items()
        if not nearly_equal(same_setup.get(key), expected)
    ]
    if mismatches:
        issues.append("same_setup_mismatch:" + ",".join(mismatches))


def add_path_issues(
    provenance: dict[str, Any],
    run: dict[str, Any],
    contract_case: dict[str, Any],
    issues: list[str],
) -> None:
    seed_schedule_path = str(run.get("seed_schedule_path", ""))
    input_deck_path = str(contract_case.get("warpx_rz_template_path", ""))
    output_dir = str(run.get("run_dir", ""))
    if seed_schedule_path and not equivalent_workspace_paths(
        provenance.get("seed_schedule_path", ""), seed_schedule_path
    ):
        issues.append("seed_schedule_path_mismatch")
    if input_deck_path and not equivalent_workspace_paths(
        provenance.get("input_deck_path", ""), input_deck_path
    ):
        issues.append("input_deck_path_mismatch")
    if output_dir and not equivalent_workspace_paths(
        provenance.get("output_dir", ""), output_dir
    ):
        issues.append("output_dir_mismatch")


def add_cap_issues(
    provenance: dict[str, Any],
    contract: dict[str, Any],
    issues: list[str],
) -> None:
    policy = provenance.get("macro_particle_policy", {})
    caps = contract.get("required_macro_particle_caps", {})
    observed_caps = policy.get("active_macro_particle_cap_policy", policy)
    cap_map = {
        "seed_macro_particles_max": [
            "seed_macro_particles",
            "max_seed_macro_particles",
        ],
        "active_electron_macro_particles_max": [
            "electron_macro_particles",
            "max_active_electron_macro_particles",
            "max_active_electron_mps",
        ],
        "active_photon_macro_particles_max": [
            "photon_macro_particles",
            "max_active_photon_macro_particles",
            "max_active_photon_mps",
        ],
    }
    for required_key, observed_keys in cap_map.items():
        required_value = int(caps.get(required_key, 0) or 0)
        observed_values = [
            observed_caps.get(key) for key in observed_keys if observed_caps.get(key) is not None
        ]
        if not observed_values:
            issues.append(f"macro_particle_policy.{required_key}_missing")
            continue
        try:
            observed_value = int(observed_values[0])
        except (TypeError, ValueError):
            issues.append(f"macro_particle_policy.{required_key}_invalid")
            continue
        if required_value and observed_value > required_value:
            issues.append(f"macro_particle_policy.{required_key}_exceeds_contract")


def add_output_artifact_issues(
    provenance: dict[str, Any],
    contract: dict[str, Any],
    contract_case: dict[str, Any],
    issues: list[str],
) -> None:
    artifacts = provenance.get("output_artifacts", {})
    if not isinstance(artifacts, dict):
        issues.append("output_artifacts_not_dict")
        return

    expected_artifacts = contract_case.get("expected_output_artifacts", {})
    required_files = list(contract.get("required_output_artifact_files", []))
    required_fields = list(contract.get("required_output_artifact_fields", []))
    missing_files = [name for name in required_files if name not in artifacts]
    if missing_files:
        issues.append("output_artifacts_missing:" + ",".join(missing_files))

    for name in required_files:
        if name not in artifacts:
            continue
        artifact = artifacts.get(name)
        if not isinstance(artifact, dict):
            issues.append(f"output_artifacts.{name}_not_dict")
            continue
        missing_fields = [field for field in required_fields if field not in artifact]
        if missing_fields:
            issues.append(
                f"output_artifacts.{name}_fields_missing:" + ",".join(missing_fields)
            )
        expected_path = expected_artifacts.get(name)
        if expected_path and not equivalent_workspace_paths(
            artifact.get("path", ""), expected_path
        ):
            issues.append(f"output_artifacts.{name}_path_mismatch")
        sha256 = str(artifact.get("sha256", "")).strip()
        if len(sha256) != 64 or sha256 == "recorded_by_real_final_run":
            issues.append(f"output_artifacts.{name}_sha256_not_real")
        try:
            byte_count = int(artifact.get("bytes"))
        except (TypeError, ValueError):
            byte_count = -1
        if byte_count <= 0:
            issues.append(f"output_artifacts.{name}_bytes_not_positive")
        if not str(artifact.get("schema_role", "")).strip():
            issues.append(f"output_artifacts.{name}_schema_role_missing")


def validate_case(
    run: dict[str, Any],
    contract: dict[str, Any],
    contract_case: dict[str, Any],
) -> dict[str, Any]:
    case_id = str(run.get("case_id", ""))
    run_dir = resolve_workspace_path(str(run.get("run_dir", "")))
    provenance_path_value = str(
        run.get("final_solver_provenance_path", run_dir / "final_solver_provenance.json")
    )
    provenance_path = resolve_workspace_path(provenance_path_value)
    issues: list[str] = []
    if not contract_case:
        issues.append("case_missing_from_provenance_contract")
    if label_has_disallowed_token(
        run, list(contract.get("disallowed_manifest_label_tokens", []))
    ):
        issues.append("manifest_solver_or_physics_label_nonfinal")
    provenance = load_json(provenance_path)
    if not provenance_path.exists():
        issues.append("provenance_file_missing")
    else:
        add_required_field_issues(
            provenance, list(contract.get("required_provenance_fields", [])), issues
        )
        if provenance.get("provenance_kind") != "final_solver_execution":
            issues.append("provenance_kind_not_final_solver_execution")
        if provenance.get("case_id") != case_id:
            issues.append("case_id_mismatch")
        if contract_case:
            add_same_setup_issues(provenance, contract_case, issues)
            add_path_issues(provenance, run, contract_case, issues)
        add_required_flag_issues(
            provenance,
            contract.get("required_true_flags", {}),
            contract.get("required_false_flags", {}),
            issues,
        )
        add_cap_issues(provenance, contract, issues)
        if contract_case:
            add_output_artifact_issues(provenance, contract, contract_case, issues)

    ready = not issues
    return {
        "case_id": case_id,
        "injection_rate_per_s": run.get("injection_rate_per_s"),
        "run_dir": workspace_path(run_dir),
        "provenance_path": workspace_path(provenance_path),
        "manifest_status": run.get("validation_status", "missing"),
        "solver": run.get("solver", "missing"),
        "physics_package": run.get("physics_package", "missing"),
        "final_solver_provenance_ready": ready,
        "provenance_file_exists": provenance_path.exists(),
        "issue_count": len(issues),
        "issues": issues,
        "only_expected_current_issues": bool(issues)
        and set(issues).issubset(EXPECTED_CURRENT_ISSUES),
    }


def contract_ready(contract: dict[str, Any]) -> bool:
    return (
        contract.get("status") == "final_solver_provenance_contract_ready_not_final_runs"
        and contract.get("scope")
        == "provenance_contract_only_not_final_solver_evidence_not_paper_promotion"
        and int(contract.get("case_count", 0) or 0) == 9
        and int(contract.get("validation_error_count", -1)) == 0
    )


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "case_id",
                "manifest_status",
                "final_solver_provenance_ready",
                "provenance_file_exists",
                "issue_count",
                "issues",
                "provenance_path",
                "solver",
                "physics_package",
            ],
        )
        writer.writeheader()
        for row in rows:
            flat = {
                "case_id": row["case_id"],
                "manifest_status": row["manifest_status"],
                "final_solver_provenance_ready": row[
                    "final_solver_provenance_ready"
                ],
                "provenance_file_exists": row["provenance_file_exists"],
                "issue_count": row["issue_count"],
                "issues": "; ".join(row["issues"]),
                "provenance_path": row["provenance_path"],
                "solver": row["solver"],
                "physics_package": row["physics_package"],
            }
            writer.writerow(flat)


def write_markdown(path: Path, payload: dict[str, Any]) -> None:
    lines = [
        "# Gourbin Final-Solver Provenance Validation",
        "",
        "Generated by `scripts/validate_gourbin_final_solver_provenance.py`.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Contract ready: `{payload['contract_ready']}`.",
        f"- Case count: `{payload['case_count']}`.",
        f"- Provenance-ready cases: `{payload['final_solver_provenance_ready_count']}`.",
        f"- Missing provenance files: `{payload['provenance_file_missing_count']}`.",
        f"- Non-final manifest labels: `{payload['manifest_label_nonfinal_count']}`.",
        "",
        "| Case | Ready | File Exists | Issues |",
        "| --- | ---: | ---: | --- |",
    ]
    for case in payload["cases"]:
        lines.append(
            f"| `{case['case_id']}` | `{case['final_solver_provenance_ready']}` | "
            f"`{case['provenance_file_exists']}` | {'; '.join(case['issues'])} |"
        )
    lines.extend(
        [
            "",
            "This validator is intentionally non-promoting. Current candidate",
            "packages are expected to fail this check until real final-solver",
            "execution provenance is written for every paper-rate case.",
        ]
    )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--contract", type=Path, default=DEFAULT_CONTRACT)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    contract = load_json(args.contract)
    manifest = load_json(args.manifest)
    contract_cases = contract_by_case(contract)
    cases = [
        validate_case(run, contract, contract_cases.get(str(run.get("case_id")), {}))
        for run in manifest.get("runs", [])
    ]
    ready_count = sum(
        1 for case in cases if case["final_solver_provenance_ready"] is True
    )
    missing_count = sum(1 for case in cases if "provenance_file_missing" in case["issues"])
    nonfinal_label_count = sum(
        1
        for case in cases
        if "manifest_solver_or_physics_label_nonfinal" in case["issues"]
    )
    only_expected_count = sum(
        1 for case in cases if case["only_expected_current_issues"] is True
    )
    is_contract_ready = contract_ready(contract)
    status = (
        PASS_STATUS
        if is_contract_ready and len(cases) == 9 and ready_count == 9
        else MISSING_STATUS
        if (
            is_contract_ready
            and len(cases) == 9
            and ready_count == 0
            and missing_count == 9
            and only_expected_count == 9
        )
        else FAILED_STATUS
    )
    payload = {
        "description": "Non-promoting validation of final-solver execution provenance for Gourbin paper cases.",
        "generated_by": "scripts/validate_gourbin_final_solver_provenance.py",
        "status": status,
        "scope": "final_solver_provenance_validation_only_not_paper_promotion",
        "contract_path": workspace_path(args.contract),
        "manifest_path": workspace_path(args.manifest),
        "contract_ready": is_contract_ready,
        "case_count": len(cases),
        "final_solver_provenance_ready_count": ready_count,
        "provenance_file_missing_count": missing_count,
        "manifest_label_nonfinal_count": nonfinal_label_count,
        "only_expected_current_issue_count": only_expected_count,
        "expected_current_issues": sorted(EXPECTED_CURRENT_ISSUES),
        "can_promote_with_provenance": status == PASS_STATUS,
        "cases": cases,
    }
    args.output_dir.mkdir(parents=True, exist_ok=True)
    json_path = args.output_dir / "final_solver_provenance_validation.json"
    csv_path = args.output_dir / "final_solver_provenance_validation.csv"
    md_path = args.output_dir / "final_solver_provenance_validation.md"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    write_csv(csv_path, cases)
    write_markdown(md_path, payload)
    print(
        "Wrote final-solver provenance validation; "
        f"status={status} cases={len(cases)} ready={ready_count} missing={missing_count}"
    )
    if status == FAILED_STATUS:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
