#!/usr/bin/env python3
"""Build Gourbin final-candidate interaction tables from archived references.

The source tables under data/gourbin_2024/reference_tables are already archived
with SHA256 metadata.  This script converts their mass stopping powers and mass
attenuation coefficients to the compact eV/m and mean-free-path tables consumed
by native_amrex_gourbin.
"""

from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
from typing import Iterable


ROOT = Path(__file__).resolve().parents[1]
REFERENCE_DIR = ROOT / "data" / "gourbin_2024" / "reference_tables"
DEFAULT_OUTPUT_DIR = ROOT / "native_amrex_gourbin" / "tables" / "production"
W_AIR_EV_PER_ION_PAIR = 33.97


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def write_table(path: Path, value_column: str, rows: Iterable[tuple[float, float]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["energy_eV", value_column],
            lineterminator="\n",
        )
        writer.writeheader()
        for energy_eV, value in rows:
            writer.writerow({
                "energy_eV": f"{energy_eV:.12g}",
                value_column: f"{value:.12g}",
            })


def mev_cm2_g_to_ev_per_m(value: float, density_g_cm3: float) -> float:
    return value * density_g_cm3 * 1.0e8


def load_density_g_cm3() -> float:
    metadata = json.loads(
        (REFERENCE_DIR / "nist_estar_air_metadata.json").read_text(encoding="utf-8")
    )
    return float(metadata["density_g_cm3"])


def unique_sorted(rows: Iterable[tuple[float, float]]) -> list[tuple[float, float]]:
    by_energy: dict[float, float] = {}
    for energy, value in rows:
        by_energy[energy] = value
    return sorted(by_energy.items())


def build_tables(output_dir: Path) -> dict[str, str]:
    density = load_density_g_cm3()
    estar_rows = read_csv(REFERENCE_DIR / "nist_estar_air.csv")
    xcom_rows = read_csv(REFERENCE_DIR / "nist_xcom_air.csv")

    electron_loss: list[tuple[float, float]] = []
    positron_loss: list[tuple[float, float]] = []
    electron_ionization: list[tuple[float, float]] = []
    bremsstrahlung: list[tuple[float, float]] = []

    for row in estar_rows:
        energy_eV = float(row["kinetic_energy_MeV"]) * 1.0e6
        collision = mev_cm2_g_to_ev_per_m(
            float(row["collision_stopping_power_MeV_cm2_g"]),
            density,
        )
        radiative = mev_cm2_g_to_ev_per_m(
            float(row["radiative_stopping_power_MeV_cm2_g"]),
            density,
        )
        total = mev_cm2_g_to_ev_per_m(
            float(row["total_stopping_power_MeV_cm2_g"]),
            density,
        )
        electron_loss.append((energy_eV, total))
        # Positron transport is not yet process-distinct in the current scaffold;
        # use the same reviewed dry-air stopping curve and record that policy in
        # the manifest/source review.
        positron_loss.append((energy_eV, total))
        electron_ionization.append((energy_eV, W_AIR_EV_PER_ION_PAIR / collision))
        bremsstrahlung.append((energy_eV, energy_eV / radiative))

    photon_interactions: list[tuple[float, float]] = []
    for row in xcom_rows:
        energy_eV = float(row["photon_energy_MeV"]) * 1.0e6
        mu_over_rho = float(row["total_attenuation_without_coherent_cm2_g"])
        photon_interactions.append((energy_eV, 0.01 / (mu_over_rho * density)))

    tables = {
        "electron_loss_air.csv": ("stopping_power_eV_per_m", unique_sorted(electron_loss)),
        "positron_loss_air.csv": ("stopping_power_eV_per_m", unique_sorted(positron_loss)),
        "electron_ionization_air.csv": ("mean_free_path_m", unique_sorted(electron_ionization)),
        "bremsstrahlung_air.csv": ("mean_free_path_m", unique_sorted(bremsstrahlung)),
        "photon_interactions_air.csv": ("mean_free_path_m", unique_sorted(photon_interactions)),
    }

    hashes: dict[str, str] = {}
    for filename, (value_column, rows) in tables.items():
        path = output_dir / filename
        write_table(path, value_column, rows)
        hashes[filename] = sha256_file(path)
    return hashes


def table_entry(
    *,
    name: str,
    path: str,
    sha256: str,
    value_column: str,
    units: str,
    energy_min_eV: float,
    energy_max_eV: float,
    source: str,
    detail: str,
) -> dict[str, object]:
    return {
        "name": name,
        "path": path,
        "sha256": sha256,
        "energy_column": "energy_eV",
        "value_column": value_column,
        "units": units,
        "energy_min_eV": energy_min_eV,
        "energy_max_eV": energy_max_eV,
        "interpolation": "loglog_linear",
        "extrapolation": "forbidden",
        "source": source,
        "source_detail": detail,
        "source_status": "reviewed_for_final_candidate",
    }


def write_manifest(output_dir: Path, hashes: dict[str, str]) -> Path:
    manifest = {
        "schema_version": "1",
        "table_class": "production",
        "review_status": "passed",
        "medium": "air",
        "density_scaling": "linear_number_density_ratio",
        "interpolation": "loglog_linear",
        "extrapolation": "forbidden",
        "w_air_eV_per_ion_pair": W_AIR_EV_PER_ION_PAIR,
        "reference_density_g_cm3": load_density_g_cm3(),
        "tables": [
            table_entry(
                name="electron_loss_air",
                path="electron_loss_air.csv",
                sha256=hashes["electron_loss_air.csv"],
                value_column="stopping_power_eV_per_m",
                units="eV_per_m",
                energy_min_eV=1.0e4,
                energy_max_eV=1.0e9,
                source="NIST ESTAR dry-air total electron stopping power",
                detail=(
                    "Converted from MeV cm^2/g to eV/m using the archived "
                    "NIST ESTAR dry-air density."
                ),
            ),
            table_entry(
                name="positron_loss_air",
                path="positron_loss_air.csv",
                sha256=hashes["positron_loss_air.csv"],
                value_column="stopping_power_eV_per_m",
                units="eV_per_m",
                energy_min_eV=1.0e4,
                energy_max_eV=1.0e9,
                source="NIST ESTAR dry-air electron stopping proxy for positrons",
                detail=(
                    "Current native scaffold does not yet implement a distinct "
                    "positron stopping process; the reviewed ESTAR dry-air total "
                    "stopping curve is used as an explicit final-candidate proxy."
                ),
            ),
            table_entry(
                name="electron_ionization_air",
                path="electron_ionization_air.csv",
                sha256=hashes["electron_ionization_air.csv"],
                value_column="mean_free_path_m",
                units="m",
                energy_min_eV=1.0e4,
                energy_max_eV=1.0e9,
                source="NIST ESTAR dry-air collisional stopping divided by W_air",
                detail=(
                    "Mean free path is W_air/collisional_stopping_power using "
                    f"W_air={W_AIR_EV_PER_ION_PAIR} eV per ion pair."
                ),
            ),
            table_entry(
                name="bremsstrahlung_air",
                path="bremsstrahlung_air.csv",
                sha256=hashes["bremsstrahlung_air.csv"],
                value_column="mean_free_path_m",
                units="m",
                energy_min_eV=1.0e4,
                energy_max_eV=1.0e9,
                source="NIST ESTAR dry-air radiative stopping mean-loss path",
                detail=(
                    "Mean path is kinetic_energy/radiative_stopping_power. "
                    "The archived Seltzer-Berger/OpenMC BREMX dry-air spectrum "
                    "table remains the reviewed spectral reference, but the "
                    "current native scaffold consumes only a mean-free-path scalar."
                ),
            ),
            table_entry(
                name="photon_interactions_air",
                path="photon_interactions_air.csv",
                sha256=hashes["photon_interactions_air.csv"],
                value_column="mean_free_path_m",
                units="m",
                energy_min_eV=1.0e3,
                energy_max_eV=1.0e11,
                source="NIST XCOM dry-air total attenuation without coherent scattering",
                detail="Converted from cm^2/g to mean free path in meters.",
            ),
        ],
    }
    path = output_dir / "manifest.json"
    path.write_bytes((json.dumps(manifest, indent=2) + "\n").encode("utf-8"))
    return path


def main() -> None:
    output_dir = DEFAULT_OUTPUT_DIR
    output_dir.mkdir(parents=True, exist_ok=True)
    hashes = build_tables(output_dir)
    manifest = write_manifest(output_dir, hashes)
    print(f"wrote {manifest}")
    print(f"manifest_sha256={sha256_file(manifest)}")


if __name__ == "__main__":
    main()
