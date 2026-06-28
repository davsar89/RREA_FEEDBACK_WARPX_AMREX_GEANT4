#!/usr/bin/env python3
"""Load the selected Gourbin 2024 final physics target.

The selector is intentionally small and fail-closed: callers use it to avoid
silently drifting back to legacy v2/schema-1 final-looking artifacts.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import shlex
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_SELECTOR = ROOT / "cases" / "gourbin_2024" / "final_selected_physics_manifest.json"


def workspace_path(path: Path) -> str:
    try:
        return path.resolve().relative_to(ROOT).as_posix()
    except (OSError, ValueError):
        return path.as_posix().replace("\\", "/")


def resolve_workspace_path(value: str | Path) -> Path:
    path = Path(value)
    if path.is_absolute():
        return path
    return ROOT / path


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_selected_physics(path: Path | None = None) -> dict[str, Any]:
    selector_path = path or DEFAULT_SELECTOR
    selector_path = selector_path if selector_path.is_absolute() else ROOT / selector_path
    if not selector_path.exists():
        raise FileNotFoundError(f"selected physics manifest missing: {selector_path}")
    payload = json.loads(selector_path.read_text(encoding="utf-8"))
    payload["_selector_path"] = workspace_path(selector_path)
    payload["_selector_abs_path"] = str(selector_path.resolve())
    payload["_selector_sha256"] = sha256_file(selector_path)
    manifest_path = resolve_workspace_path(str(payload["interaction_table_manifest"]))
    payload["_interaction_table_manifest_abs_path"] = str(manifest_path.resolve())
    template_dir = resolve_workspace_path(str(payload["template_dir"]))
    payload["_template_dir_abs_path"] = str(template_dir.resolve())
    return payload


def expected_case_ids(selector: dict[str, Any]) -> list[str]:
    return [str(case_id) for case_id in selector.get("expected_case_ids", [])]


def selected_manifest_path(selector: dict[str, Any]) -> Path:
    return Path(str(selector["_interaction_table_manifest_abs_path"]))


def selected_template_dir(selector: dict[str, Any]) -> Path:
    return Path(str(selector["_template_dir_abs_path"]))


def validate_selected_manifest(selector: dict[str, Any]) -> list[str]:
    issues: list[str] = []
    manifest_path = selected_manifest_path(selector)
    if not manifest_path.exists():
        return [f"selected_table_manifest_missing:{workspace_path(manifest_path)}"]
    actual_sha = sha256_file(manifest_path)
    expected_sha = str(selector.get("interaction_table_manifest_sha256", ""))
    if actual_sha != expected_sha:
        issues.append(f"selected_table_manifest_sha_mismatch:{actual_sha}")
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        return issues + [f"selected_table_manifest_json_invalid:{exc}"]
    expected_schema = str(selector.get("selected_table_schema_version", ""))
    if not expected_schema:
        expected_schema = "4" if selector.get("transport_model") == "rrea_mc_pic_v4_full_transport" else "3"
    if str(manifest.get("schema_version")) != expected_schema:
        issues.append(f"selected_table_manifest_not_schema_{expected_schema}")
    if manifest.get("table_class") != selector.get("table_class"):
        issues.append("selected_table_manifest_table_class_mismatch")
    if manifest.get("transport_model") != selector.get("transport_model"):
        issues.append("selected_table_manifest_transport_model_mismatch")
    if manifest.get("photon_feedback") != "enabled":
        issues.append("selected_table_manifest_photon_feedback_not_enabled")
    if manifest.get("positron_transport") != "enabled":
        issues.append("selected_table_manifest_positron_transport_not_enabled")
    review_status = manifest.get("review_status")
    acceptable_review_statuses = {
        "passed",
        "v4_source_anchored_runtime_contracts_complete",
    }
    if review_status not in acceptable_review_statuses:
        issues.append("selected_table_manifest_review_not_passed")
    return issues


def shell_assignment(name: str, value: str) -> str:
    return f"{name}={shlex.quote(value)}"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--selected-physics-manifest", type=Path, default=DEFAULT_SELECTOR)
    parser.add_argument("--format", choices=["json", "shell"], default="json")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    selector = load_selected_physics(args.selected_physics_manifest)
    if args.format == "json":
        print(json.dumps(selector, indent=2, sort_keys=True))
        return
    values = {
        "SELECTED_PHYSICS_MANIFEST": str(Path(selector["_selector_abs_path"])),
        "SELECTED_PHYSICS_MANIFEST_SHA256": str(selector["_selector_sha256"]),
        "SELECTED_TEMPLATE_DIR": str(Path(selector["_template_dir_abs_path"])),
        "SELECTED_TABLE_MANIFEST": str(Path(selector["_interaction_table_manifest_abs_path"])),
        "SELECTED_TABLE_MANIFEST_SHA256": str(selector["interaction_table_manifest_sha256"]),
        "SELECTED_TABLE_CLASS": str(selector["table_class"]),
        "SELECTED_TRANSPORT_MODEL": str(selector["transport_model"]),
    }
    print("\n".join(shell_assignment(name, value) for name, value in values.items()))


if __name__ == "__main__":
    main()
