#!/usr/bin/env python3
from __future__ import annotations

import csv
import hashlib
import json
import sys
from pathlib import Path


REQUIRED_TABLES = {
    "electron_loss_air",
    "positron_loss_air",
    "electron_ionization_air",
    "bremsstrahlung_air",
    "photon_interactions_air",
}

REQUIRED_V2_TABLES = {
    "electron_collision_loss_air",
    "electron_effective_drag_air",
    "electron_ion_pair_mfp_air",
    "electron_hard_moller_mfp_air",
    "electron_elastic_transport_mfp_air",
    "electron_multiple_scattering_air",
    "electron_moller_secondary_cdf_air",
    "electron_runaway_threshold_air",
}

REQUIRED_V3_TABLES = {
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

V3_CONDITIONAL_CDFS = {
    "electron_moller_secondary_cdf_air": ("primary_energy_eV", "cdf_u", "secondary_energy_eV"),
    "brems_photon_energy_cdf_air": ("primary_energy_eV", "cdf_u", "photon_energy_eV"),
    "brems_photon_angle_cdf_air": ("primary_energy_eV", "cdf_u", "cos_theta"),
    "compton_recoil_energy_cdf_air": ("primary_energy_eV", "cdf_u", "electron_energy_eV"),
    "compton_scatter_angle_cdf_air": ("primary_energy_eV", "cdf_u", "cos_theta"),
    "pair_energy_share_cdf_air": ("primary_energy_eV", "cdf_u", "electron_share"),
    "pair_angle_cdf_air": ("primary_energy_eV", "cdf_u", "cos_theta"),
}

FORBIDDEN_TOKENS = [
    "milestone_c_deterministic_smoke_table_replace_before_final_production",
    "deterministic_smoke",
    "smoke table",
    "transport_test_mode",
]

MIN_PRODUCTION_ROWS = 10
DEFAULT_MANIFEST = Path("gourbin_rrea_mc_pic_v2_table_set/manifest.rrea_mc_pic_v2.json")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def fail(message: str) -> None:
    print(f"ERROR: {message}", file=sys.stderr)
    raise SystemExit(1)


def positive_float(value: str, label: str) -> float:
    try:
        result = float(value)
    except ValueError:
        fail(f"{label} is not numeric: {value}")
    if result <= 0.0:
        fail(f"{label} must be positive: {value}")
    return result


def validate_schema1(manifest_path: Path, manifest: dict) -> None:
    if manifest.get("schema_version") != "1":
        fail("schema_version must be 1")

    if manifest.get("table_class") != "production":
        fail("table_class must be production")

    if manifest.get("review_status") != "passed":
        fail("review_status must be passed")

    if manifest.get("extrapolation") != "forbidden":
        fail("extrapolation must be forbidden")

    if float(manifest.get("w_air_eV_per_ion_pair", 0.0)) <= 0.0:
        fail("w_air_eV_per_ion_pair must be positive")

    tables = manifest.get("tables", [])
    names = {table.get("name") for table in tables}
    missing = REQUIRED_TABLES - names
    if missing:
        fail(f"missing required tables: {sorted(missing)}")

    for table in tables:
        name = table["name"]
        path = manifest_path.parent / table["path"]

        if name not in REQUIRED_TABLES:
            fail(f"unexpected table: {name}")

        if not path.exists():
            fail(f"{name}: missing CSV file {path}")

        expected_sha = table.get("sha256")
        actual_sha = sha256(path)
        if expected_sha != actual_sha:
            fail(f"{name}: SHA256 mismatch expected {expected_sha}, got {actual_sha}")

        if table.get("source_status") != "reviewed_for_final_candidate":
            fail(f"{name}: source_status must be reviewed_for_final_candidate")

        if not str(table.get("source", "")).strip():
            fail(f"{name}: missing source")

        energy_min = float(table.get("energy_min_eV", 0.0))
        energy_max = float(table.get("energy_max_eV", 0.0))
        if energy_min <= 0.0 or energy_max <= energy_min:
            fail(f"{name}: invalid declared energy range")

        with path.open(newline="", encoding="utf-8") as f:
            reader = csv.DictReader(f)
            rows = list(reader)
            fieldnames = reader.fieldnames or []

        if len(rows) < MIN_PRODUCTION_ROWS:
            fail(f"{name}: too few production rows: {len(rows)}")

        if "energy_eV" not in fieldnames:
            fail(f"{name}: missing energy_eV column")

        value_column = table["value_column"]
        if value_column not in fieldnames:
            fail(f"{name}: missing value column {value_column}")

        energies = [float(row["energy_eV"]) for row in rows]
        values = [float(row[value_column]) for row in rows]

        if any(e <= 0.0 for e in energies):
            fail(f"{name}: energy values must be positive")

        if any(v <= 0.0 for v in values):
            fail(f"{name}: table values must be positive")

        if any(energies[i] <= energies[i - 1] for i in range(1, len(energies))):
            fail(f"{name}: energy grid must be strictly increasing")

        if energies[0] > energy_min or energies[-1] < energy_max:
            fail(
                f"{name}: CSV range {energies[0]}..{energies[-1]} "
                f"does not cover declared {energy_min}..{energy_max}"
            )


def validate_schema2(manifest_path: Path, manifest: dict) -> None:
    if manifest.get("schema_version") != "2":
        fail("schema_version must be 2")

    if manifest.get("table_class") != "rrea_per_particle_mc_pic_no_photon_feedback":
        fail("table_class must be rrea_per_particle_mc_pic_no_photon_feedback")

    if manifest.get("photon_feedback") != "disabled":
        fail("photon_feedback must be disabled for the v2 no-photon-feedback manifest")

    if manifest.get("extrapolation") != "forbidden":
        fail("extrapolation must be forbidden")

    if manifest.get("review_status") not in {"candidate_v2_physics_upgrade", "passed"}:
        fail("review_status must be candidate_v2_physics_upgrade or passed")

    if float(manifest.get("w_air_eV_per_ion_pair", 0.0)) <= 0.0:
        fail("w_air_eV_per_ion_pair must be positive")

    tables = manifest.get("tables", [])
    names = {table.get("name") for table in tables}
    missing = REQUIRED_V2_TABLES - names
    if missing:
        fail(f"missing required v2 tables: {sorted(missing)}")

    unexpected = names - REQUIRED_V2_TABLES
    if unexpected:
        fail(f"unexpected v2 tables: {sorted(unexpected)}")

    for table in tables:
        name = table["name"]
        path = manifest_path.parent / table["path"]
        if not path.exists():
            fail(f"{name}: missing CSV file {path}")

        expected_sha = table.get("sha256")
        actual_sha = sha256(path)
        if expected_sha != actual_sha:
            fail(f"{name}: SHA256 mismatch expected {expected_sha}, got {actual_sha}")

        value_column = table.get("primary_value_column")
        if not value_column:
            fail(f"{name}: missing primary_value_column")

        with path.open(newline="", encoding="utf-8") as f:
            reader = csv.DictReader(f)
            rows = list(reader)
            fieldnames = reader.fieldnames or []

        if len(rows) < 2:
            fail(f"{name}: too few rows: {len(rows)}")

        if name == "electron_moller_secondary_cdf_air":
            required_columns = {"primary_energy_eV", "secondary_energy_eV", "cdf_u"}
            missing_columns = required_columns - set(fieldnames)
            if missing_columns:
                fail(f"{name}: missing columns {sorted(missing_columns)}")
            current_primary = None
            last_primary = -1.0
            last_cdf = -1.0
            for row in rows:
                primary = positive_float(row["primary_energy_eV"], f"{name}:primary_energy_eV")
                secondary = positive_float(row["secondary_energy_eV"], f"{name}:secondary_energy_eV")
                try:
                    cdf = float(row["cdf_u"])
                except ValueError:
                    fail(f"{name}:cdf_u is not numeric: {row['cdf_u']}")
                if cdf < 0.0 or cdf > 1.0:
                    fail(f"{name}:cdf_u must be in [0, 1]")
                if secondary >= primary:
                    fail(f"{name}: secondary_energy_eV must be below primary_energy_eV")
                if current_primary != primary:
                    if primary <= last_primary:
                        fail(f"{name}: primary_energy_eV groups must be strictly increasing")
                    current_primary = primary
                    last_primary = primary
                    last_cdf = -1.0
                if cdf <= last_cdf:
                    fail(f"{name}: cdf_u must be strictly increasing within a primary group")
                last_cdf = cdf
        elif name == "electron_runaway_threshold_air":
            if "density_ratio" not in fieldnames or value_column not in fieldnames:
                fail(f"{name}: missing density_ratio or {value_column}")
            last_density = -1.0
            for row in rows:
                density = positive_float(row["density_ratio"], f"{name}:density_ratio")
                positive_float(row[value_column], f"{name}:{value_column}")
                if density <= last_density:
                    fail(f"{name}: density_ratio grid must be strictly increasing")
                last_density = density
        else:
            if "energy_eV" not in fieldnames or value_column not in fieldnames:
                fail(f"{name}: missing energy_eV or {value_column}")
            if len(rows) < 20:
                fail(f"{name}: too few production rows: {len(rows)}")
            last_energy = -1.0
            for row in rows:
                energy = positive_float(row["energy_eV"], f"{name}:energy_eV")
                positive_float(row[value_column], f"{name}:{value_column}")
                if energy <= last_energy:
                    fail(f"{name}: energy grid must be strictly increasing")
                last_energy = energy


def validate_v3_conditional_cdf(path: Path, name: str, columns: tuple[str, str, str]) -> None:
    primary_column, cdf_column, value_column = columns
    with path.open(newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        rows = list(reader)
        fieldnames = reader.fieldnames or []
    for column in columns:
        if column not in fieldnames:
            fail(f"{name}: missing column {column}")
    current_primary = None
    last_primary = -1.0
    last_cdf = -1.0
    group_rows = 0
    for row in rows:
        primary = positive_float(row[primary_column], f"{name}:{primary_column}")
        try:
            cdf = float(row[cdf_column])
            value = float(row[value_column])
        except ValueError:
            fail(f"{name}: invalid numeric CDF row")
        if cdf < 0.0 or cdf > 1.0:
            fail(f"{name}: cdf values must be in [0,1]")
        if current_primary != primary:
            if group_rows and group_rows < 2:
                fail(f"{name}: each CDF group needs at least two rows")
            if primary <= last_primary:
                fail(f"{name}: primary groups must be strictly increasing")
            if name.startswith("pair_") and primary < 1.022e6:
                fail(f"{name}: pair table primary energy below 1.022 MeV")
            current_primary = primary
            last_primary = primary
            last_cdf = -1.0
            group_rows = 0
        if cdf <= last_cdf:
            fail(f"{name}: cdf grid must be strictly increasing within a group")
        if value_column in {"cos_theta", "electron_share"}:
            if value < -1.0 or value > 1.0:
                fail(f"{name}: bounded CDF value outside [-1,1]")
        elif value <= 0.0:
            fail(f"{name}: CDF sampled values must be positive")
        if name == "electron_moller_secondary_cdf_air" and value >= primary:
            fail(f"{name}: secondary energy must be below primary energy")
        if name == "brems_photon_energy_cdf_air" and value >= primary:
            fail(f"{name}: brems photon energy must be below primary energy")
        if name == "compton_recoil_energy_cdf_air" and value >= primary:
            fail(f"{name}: Compton recoil energy must be below primary photon energy")
        last_cdf = cdf
        group_rows += 1


def validate_v3_channel_probabilities(path: Path) -> None:
    with path.open(newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        rows = list(reader)
        fieldnames = reader.fieldnames or []
    required = {"energy_eV", "p_compton", "p_photoelectric", "p_pair"}
    missing = required - set(fieldnames)
    if missing:
        fail(f"photon_channel_probabilities_air: missing columns {sorted(missing)}")
    last_energy = -1.0
    for row in rows:
        energy = positive_float(row["energy_eV"], "photon_channel_probabilities_air:energy_eV")
        if energy <= last_energy:
            fail("photon_channel_probabilities_air: energy grid must be strictly increasing")
        last_energy = energy
        probs = [
            float(row["p_compton"]),
            float(row["p_photoelectric"]),
            float(row["p_pair"]),
        ]
        if any(p < 0.0 or p > 1.0 for p in probs):
            fail("photon_channel_probabilities_air: probabilities must be in [0,1]")
        if abs(sum(probs) - 1.0) > 1.0e-6:
            fail("photon_channel_probabilities_air: probabilities must sum to 1e-6")
        if energy < 1.022e6 and probs[2] != 0.0:
            fail("photon_channel_probabilities_air: pair probability must be zero below 1.022 MeV")


def validate_schema3(manifest_path: Path, manifest: dict) -> None:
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

    for source in manifest.get("source_data", []):
        path = manifest_path.parent / source["path"]
        if not path.exists():
            fail(f"missing source data: {path}")
        if sha256(path) != source.get("sha256"):
            fail(f"source data SHA mismatch: {path}")

    tables = manifest.get("tables", [])
    names = {table.get("name") for table in tables}
    missing = REQUIRED_V3_TABLES - names
    unexpected = names - REQUIRED_V3_TABLES
    if missing:
        fail(f"missing required v3 tables: {sorted(missing)}")
    if unexpected:
        fail(f"unexpected v3 tables: {sorted(unexpected)}")

    for table in tables:
        name = table["name"]
        path = manifest_path.parent / table["path"]
        if not path.exists():
            fail(f"{name}: missing CSV file {path}")
        if table.get("sha256") != sha256(path):
            fail(f"{name}: SHA256 mismatch")
        if table.get("source_status") != "reviewed_for_final_candidate":
            fail(f"{name}: source_status must be reviewed_for_final_candidate")
        if table.get("extrapolation") != "forbidden":
            fail(f"{name}: extrapolation must be forbidden")
        if name == "photon_channel_probabilities_air":
            validate_v3_channel_probabilities(path)
            continue
        if name in V3_CONDITIONAL_CDFS:
            validate_v3_conditional_cdf(path, name, V3_CONDITIONAL_CDFS[name])
            continue
        x_column = table.get("x_column", "energy_eV")
        value_column = table.get("primary_value_column") or table.get("value_column")
        if not value_column:
            fail(f"{name}: missing primary_value_column/value_column")
        with path.open(newline="", encoding="utf-8") as f:
            reader = csv.DictReader(f)
            rows = list(reader)
            fieldnames = reader.fieldnames or []
        if x_column not in fieldnames or value_column not in fieldnames:
            fail(f"{name}: missing {x_column} or {value_column}")
        last_x = -1.0
        for row in rows:
            x = positive_float(row[x_column], f"{name}:{x_column}")
            value = positive_float(row[value_column], f"{name}:{value_column}")
            if x <= last_x:
                fail(f"{name}: {x_column} grid must be strictly increasing")
            last_x = x
            if name == "photoelectric_electron_energy_air" and value > x:
                fail(f"{name}: photoelectron energy exceeds photon energy")


def main() -> int:
    manifest_path = Path(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_MANIFEST

    if not manifest_path.exists():
        fail(f"missing manifest: {manifest_path}")

    manifest_text = manifest_path.read_text(encoding="utf-8")
    lowered = manifest_text.lower()

    for token in FORBIDDEN_TOKENS:
        if token.lower() in lowered:
            fail(f"production manifest contains forbidden token: {token}")

    manifest = json.loads(manifest_text)
    schema_version = str(manifest.get("schema_version"))
    if schema_version == "1":
        validate_schema1(manifest_path, manifest)
    elif schema_version == "2":
        validate_schema2(manifest_path, manifest)
    elif schema_version == "3":
        validate_schema3(manifest_path, manifest)
    else:
        fail(f"unsupported schema_version: {schema_version}")

    print(f"production table validation passed: {manifest_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
