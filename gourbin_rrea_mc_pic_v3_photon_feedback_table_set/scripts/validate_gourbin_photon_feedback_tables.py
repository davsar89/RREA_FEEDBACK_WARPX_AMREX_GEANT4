#!/usr/bin/env python3
"""Validate the Gourbin v3 photon-feedback interaction table set."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import sys
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_MANIFEST = ROOT / "manifest.rrea_mc_pic_v3_photon_feedback.json"
REQUIRED_TABLES = {
    "electron_collision_loss_air",
    "electron_radiative_loss_air",
    "electron_effective_drag_air",
    "electron_ion_pair_mfp_air",
    "electron_hard_moller_mfp_air",
    "electron_elastic_transport_mfp_air",
    "electron_multiple_scattering_air",
    "electron_moller_secondary_cdf_air",
    "electron_runaway_threshold_air",
    "bremsstrahlung_mfp_air",
    "brems_photon_energy_cdf_air",
    "brems_photon_angle_cdf_air",
    "photon_interaction_mfp_air",
    "photon_channel_probabilities_air",
    "compton_recoil_energy_cdf_air",
    "compton_scatter_angle_cdf_air",
    "photoelectric_electron_energy_air",
    "pair_energy_share_cdf_air",
    "pair_angle_cdf_air",
    "positron_collision_loss_air",
    "positron_effective_drag_air",
    "positron_elastic_transport_mfp_air",
    "positron_multiple_scattering_air",
}
OPTIONAL_TABLES = {
    "electron_hard_moller_energy_loss_air",
}
CONDITIONAL_CDFS = {
    "electron_moller_secondary_cdf_air": ("primary_energy_eV", "cdf_u", "secondary_energy_eV"),
    "brems_photon_energy_cdf_air": ("primary_energy_eV", "cdf_u", "photon_energy_eV"),
    "brems_photon_angle_cdf_air": ("primary_energy_eV", "cdf_u", "cos_theta"),
    "compton_recoil_energy_cdf_air": ("primary_energy_eV", "cdf_u", "electron_energy_eV"),
    "compton_scatter_angle_cdf_air": ("primary_energy_eV", "cdf_u", "cos_theta"),
    "pair_energy_share_cdf_air": ("primary_energy_eV", "cdf_u", "electron_share"),
    "pair_angle_cdf_air": ("primary_energy_eV", "cdf_u", "cos_theta"),
}


def fail(message: str) -> None:
    print(f"ERROR: {message}", file=sys.stderr)
    raise SystemExit(1)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def as_float(value: str, label: str) -> float:
    try:
        result = float(value)
    except (TypeError, ValueError):
        fail(f"{label} is not numeric: {value}")
    if not math.isfinite(result):
        fail(f"{label} is not finite: {value}")
    return result


def positive(value: str, label: str) -> float:
    result = as_float(value, label)
    if result <= 0.0:
        fail(f"{label} must be positive: {value}")
    return result


def read_rows(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        rows = list(reader)
        return list(reader.fieldnames or []), rows


def validate_xy_table(path: Path, name: str, x_column: str, value_column: str) -> None:
    fieldnames, rows = read_rows(path)
    if len(rows) < 20 and name != "electron_runaway_threshold_air":
        fail(f"{name}: too few rows: {len(rows)}")
    for column in {x_column, value_column}:
        if column not in fieldnames:
            fail(f"{name}: missing column {column}")
    last_x = -float("inf")
    for row in rows:
        x = positive(row[x_column], f"{name}:{x_column}")
        value = positive(row[value_column], f"{name}:{value_column}")
        if x <= last_x:
            fail(f"{name}: {x_column} grid must be strictly increasing")
        last_x = x
        if name == "photoelectric_electron_energy_air":
            photon_energy = x
            if value > photon_energy:
                fail(f"{name}: photoelectron energy exceeds photon energy")
        if name == "photon_interaction_mfp_air" and value <= 0.0:
            fail(f"{name}: photon MFP must be positive")
    if name == "photon_interaction_mfp_air":
        nearest_1mev = min(
            rows,
            key=lambda row: abs(math.log(positive(row[x_column], f"{name}:{x_column}") / 1.0e6)),
        )
        mfp_1mev = positive(nearest_1mev[value_column], f"{name}:{value_column}@1MeV")
        if mfp_1mev < 10.0:
            fail(
                f"{name}: 1 MeV dry-air photon MFP is implausibly short "
                f"({mfp_1mev:g} m); check XCOM cm^2/g to inverse-meter conversion"
            )


def validate_conditional_cdf(path: Path, name: str, columns: tuple[str, str, str]) -> None:
    primary_col, cdf_col, value_col = columns
    fieldnames, rows = read_rows(path)
    for column in columns:
        if column not in fieldnames:
            fail(f"{name}: missing column {column}")
    if not rows:
        fail(f"{name}: empty CDF")

    current_primary: float | None = None
    last_primary = -float("inf")
    last_cdf = -float("inf")
    row_count_in_group = 0
    for row in rows:
        primary = positive(row[primary_col], f"{name}:{primary_col}")
        cdf = as_float(row[cdf_col], f"{name}:{cdf_col}")
        if cdf < 0.0 or cdf > 1.0:
            fail(f"{name}: cdf_u must be in [0, 1]")
        value = as_float(row[value_col], f"{name}:{value_col}")
        if current_primary != primary:
            if row_count_in_group and row_count_in_group < 2:
                fail(f"{name}: each primary group needs at least two CDF rows")
            if primary <= last_primary:
                fail(f"{name}: primary groups must be strictly increasing")
            if name.startswith("pair_") and primary < 1.022e6:
                fail(f"{name}: pair-production primary energy below 1.022 MeV")
            current_primary = primary
            last_primary = primary
            last_cdf = -float("inf")
            row_count_in_group = 0
        if cdf <= last_cdf:
            fail(f"{name}: cdf_u must be strictly increasing within a primary group")
        last_cdf = cdf
        row_count_in_group += 1
        if "angle" in name or value_col in {"cos_theta", "electron_share"}:
            if value < -1.0 or value > 1.0:
                fail(f"{name}: bounded CDF value outside [-1, 1]")
        elif value <= 0.0:
            fail(f"{name}: CDF values must be positive")
        if name == "electron_moller_secondary_cdf_air" and value >= primary:
            fail(f"{name}: secondary energy must be below primary energy")
        if name == "brems_photon_energy_cdf_air" and value >= primary:
            fail(f"{name}: brems photon energy must be below primary energy")
        if name == "compton_recoil_energy_cdf_air" and value >= primary:
            fail(f"{name}: Compton recoil must be below primary photon energy")
    if row_count_in_group < 2:
        fail(f"{name}: final primary group needs at least two CDF rows")


def validate_channel_probabilities(path: Path) -> None:
    fieldnames, rows = read_rows(path)
    required = {"energy_eV", "p_compton", "p_photoelectric", "p_pair"}
    missing = required - set(fieldnames)
    if missing:
        fail(f"photon_channel_probabilities_air: missing {sorted(missing)}")
    last_energy = -float("inf")
    for row in rows:
        energy = positive(row["energy_eV"], "photon_channel_probabilities_air:energy_eV")
        if energy <= last_energy:
            fail("photon_channel_probabilities_air: energy grid must be strictly increasing")
        last_energy = energy
        probs = [
            as_float(row["p_compton"], "p_compton"),
            as_float(row["p_photoelectric"], "p_photoelectric"),
            as_float(row["p_pair"], "p_pair"),
        ]
        if any(p < 0.0 or p > 1.0 for p in probs):
            fail("photon_channel_probabilities_air: probabilities must be in [0, 1]")
        if abs(sum(probs) - 1.0) > 1.0e-6:
            fail("photon_channel_probabilities_air: probabilities must sum to 1 within 1e-6")
        if energy < 1.022e6 and probs[2] != 0.0:
            fail("photon_channel_probabilities_air: pair probability must be zero below 1.022 MeV")


def loglog_interpolate(rows: list[dict[str, str]], x_column: str, y_column: str, x_query: float) -> float:
    parsed = [
        (positive(row[x_column], f"{x_column}"), positive(row[y_column], f"{y_column}"))
        for row in rows
    ]
    if x_query < parsed[0][0] or x_query > parsed[-1][0]:
        fail(f"{y_column}: anchor query outside table range: {x_query:g}")
    for index, (x_value, y_value) in enumerate(parsed):
        if x_value == x_query:
            return y_value
        if x_value > x_query:
            x0, y0 = parsed[index - 1]
            x1, y1 = x_value, y_value
            t = (math.log(x_query) - math.log(x0)) / (math.log(x1) - math.log(x0))
            return math.exp(math.log(y0) + t * (math.log(y1) - math.log(y0)))
    return parsed[-1][1]


def validate_corrected_moller_anchors(manifest_path: Path, manifest: dict[str, Any]) -> None:
    if manifest.get("hard_moller_model") != "integrated_free_electron_moller_delta_ray":
        return
    threshold = float(manifest.get("hard_moller_secondary_threshold_eV", 0.0))
    if abs(threshold - 1.0e5) > 1.0e-6:
        fail("corrected hard-Moller manifest must use hard_moller_secondary_threshold_eV=100000")
    tables_by_name = {table.get("name"): table for table in manifest.get("tables", [])}
    if "electron_hard_moller_energy_loss_air" not in tables_by_name:
        fail("corrected hard-Moller manifest requires electron_hard_moller_energy_loss_air")
    table = tables_by_name["electron_hard_moller_mfp_air"]
    _fieldnames, rows = read_rows(manifest_path.parent / table["path"])
    anchors = [
        (1.0e6, 12.25, 0.15),
        (7.3e6, 10.95, 0.15),
    ]
    for energy_eV, expected_mfp_m, rel_tol in anchors:
        observed = loglog_interpolate(rows, "energy_eV", "hard_moller_mfp_m", energy_eV)
        if abs(observed - expected_mfp_m) / expected_mfp_m > rel_tol:
            fail(
                "corrected hard-Moller MFP anchor failed: "
                f"E={energy_eV:g} observed={observed:g} expected~{expected_mfp_m:g}"
            )


def validate_manifest(manifest_path: Path) -> None:
    if not manifest_path.exists():
        fail(f"missing manifest: {manifest_path}")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if str(manifest.get("schema_version")) != "3":
        fail("schema_version must be 3")
    if manifest.get("table_class") != "rrea_per_particle_mc_pic_photon_feedback":
        fail("table_class must be rrea_per_particle_mc_pic_photon_feedback")
    if manifest.get("photon_feedback") != "enabled":
        fail("photon_feedback must be enabled")
    if manifest.get("positron_transport") != "enabled":
        fail("positron_transport must be enabled")
    if manifest.get("review_status") != "passed":
        fail("review_status must be passed")
    if manifest.get("extrapolation") != "forbidden":
        fail("extrapolation must be forbidden")
    if float(manifest.get("w_air_eV_per_ion_pair", 0.0)) <= 0.0:
        fail("w_air_eV_per_ion_pair must be positive")

    tables = manifest.get("tables", [])
    names = {table.get("name") for table in tables}
    missing = REQUIRED_TABLES - names
    unexpected = names - REQUIRED_TABLES - OPTIONAL_TABLES
    if missing:
        fail(f"missing required v3 tables: {sorted(missing)}")
    if unexpected:
        fail(f"unexpected v3 tables: {sorted(unexpected)}")

    for source in manifest.get("source_data", []):
        path = manifest_path.parent / source["path"]
        if not path.exists():
            fail(f"missing source data: {path}")
        if sha256(path) != source.get("sha256"):
            fail(f"source data SHA mismatch: {path}")

    for table in tables:
        name = table["name"]
        path = manifest_path.parent / table["path"]
        if not path.exists():
            fail(f"{name}: missing CSV {path}")
        if sha256(path) != table.get("sha256"):
            fail(f"{name}: SHA256 mismatch")
        if table.get("extrapolation") != "forbidden":
            fail(f"{name}: extrapolation must be forbidden")
        if table.get("source_status") != "reviewed_for_final_candidate":
            fail(f"{name}: source_status must be reviewed_for_final_candidate")
        if name == "photon_channel_probabilities_air":
            validate_channel_probabilities(path)
            continue
        if name in CONDITIONAL_CDFS:
            validate_conditional_cdf(path, name, CONDITIONAL_CDFS[name])
            continue
        x_column = table.get("x_column", "energy_eV")
        value_column = table.get("primary_value_column") or table.get("value_column")
        if not value_column:
            fail(f"{name}: missing primary_value_column/value_column")
        validate_xy_table(path, name, x_column, value_column)
    validate_corrected_moller_anchors(manifest_path, manifest)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", nargs="?", type=Path, default=DEFAULT_MANIFEST)
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    validate_manifest(args.manifest)
    print(f"v3 photon-feedback table validation passed: {args.manifest}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
