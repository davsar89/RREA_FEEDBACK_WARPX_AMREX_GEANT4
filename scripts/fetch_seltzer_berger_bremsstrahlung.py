"""Fetch and compact Seltzer-Berger bremsstrahlung spectra for dry air.

The upstream BREMX.DAT file distributed with OpenMC is derived from the
Seltzer-Berger bremsstrahlung spectra used by G4EMLOW/OpenMC.  This script
archives the raw file and writes only the air-relevant elemental slices plus a
number-fraction dry-air mixture table, keeping the local artifact small enough
for repeated validation.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any
from urllib.request import Request, urlopen


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT_DIR = ROOT / "data" / "gourbin_2024" / "reference_tables"
DEFAULT_BREMX_URL = (
    "https://raw.githubusercontent.com/openmc-dev/openmc/develop/openmc/data/BREMX.DAT"
)
GEANT4_SB_DOC_URL = (
    "https://geant4.web.cern.ch/documentation/dev/prm_html/PhysicsReferenceManual/"
    "electromagnetic/electron_incident/bremsstrahlung/ebrem.html"
)
OPENMC_PHOTON_DOC_URL = (
    "https://docs.openmc.org/en/stable/_modules/openmc/data/photon.html"
)
USER_AGENT = "WarpX-Gourbin-2024-seltzer-berger/1.0"
ELECTRON_REST_ENERGY_MEV = 0.510_998_950_00

DRY_AIR_WEIGHT_FRACTIONS = {
    6: 0.000124,
    7: 0.755267,
    8: 0.231781,
    18: 0.012827,
}
ATOMIC_WEIGHTS = {
    6: 12.011,
    7: 14.0067,
    8: 15.999,
    18: 39.948,
}


@dataclass(frozen=True)
class TableOutput:
    table_id: str
    name: str
    status: str
    source_url: str
    local_path: str
    raw_local_path: str
    rows: int
    sha256: str
    detail: str


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--source-url", default=DEFAULT_BREMX_URL)
    parser.add_argument("--timeout-s", type=float, default=60.0)
    return parser.parse_args()


def workspace_path(path: Path) -> str:
    return str(path.resolve().relative_to(ROOT))


def fetch_bytes(url: str, timeout_s: float) -> bytes:
    request = Request(url, headers={"User-Agent": USER_AGENT})
    with urlopen(request, timeout=timeout_s) as response:
        return response.read()


def sha256_bytes(raw: bytes) -> str:
    return hashlib.sha256(raw).hexdigest()


def write_csv(path: Path, rows: list[dict[str, Any]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def write_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


def electron_beta(kinetic_energy_MeV: float) -> float:
    total_energy_MeV = kinetic_energy_MeV + ELECTRON_REST_ENERGY_MEV
    momentum_MeV_c = math.sqrt(
        max(total_energy_MeV * total_energy_MeV - ELECTRON_REST_ENERGY_MEV**2, 0.0)
    )
    return momentum_MeV_c / total_energy_MeV


def dry_air_atom_fractions() -> dict[int, float]:
    unnormalized = {
        atomic_number: weight_fraction / ATOMIC_WEIGHTS[atomic_number]
        for atomic_number, weight_fraction in DRY_AIR_WEIGHT_FRACTIONS.items()
    }
    total = sum(unnormalized.values())
    return {atomic_number: value / total for atomic_number, value in unnormalized.items()}


def parse_bremx(
    text: str,
    atomic_numbers: set[int],
) -> tuple[dict[str, Any], dict[int, list[list[float]]]]:
    tokens = text.split()
    if len(tokens) < 50:
        raise ValueError("BREMX.DAT token stream is too short")
    incident_energy_count = int(tokens[37])
    reduced_photon_energy_count = int(tokens[38])
    cursor = 39
    electron_energies_MeV = [
        float(value) for value in tokens[cursor : cursor + incident_energy_count]
    ]
    cursor += incident_energy_count
    reduced_photon_energies = [
        float(value) for value in tokens[cursor : cursor + reduced_photon_energy_count]
    ]
    cursor += reduced_photon_energy_count
    values_per_element = incident_energy_count * reduced_photon_energy_count
    expected_min_tokens = cursor + 100 * values_per_element
    if len(tokens) < expected_min_tokens:
        raise ValueError("BREMX.DAT token stream ends before Z=100 table")

    selected: dict[int, list[list[float]]] = {}
    for atomic_number in sorted(atomic_numbers):
        if atomic_number < 1 or atomic_number > 100:
            raise ValueError(f"unsupported atomic number {atomic_number}")
        offset = cursor + (atomic_number - 1) * values_per_element
        flat = [
            float(value)
            for value in tokens[offset : offset + values_per_element]
        ]
        selected[atomic_number] = [
            flat[index : index + reduced_photon_energy_count]
            for index in range(0, values_per_element, reduced_photon_energy_count)
        ]

    metadata = {
        "header": " ".join(tokens[:39]),
        "incident_energy_count": incident_energy_count,
        "reduced_photon_energy_count": reduced_photon_energy_count,
        "electron_energies_MeV": electron_energies_MeV,
        "reduced_photon_energies": reduced_photon_energies,
        "atomic_numbers_available": [1, 100],
        "selected_atomic_numbers": sorted(atomic_numbers),
    }
    return metadata, selected


def shape_from_scaled_mb(
    scaled_dcs_mb: float,
    atomic_number: int,
    beta: float,
    kappa: float,
) -> float | None:
    if kappa <= 0.0:
        return None
    return scaled_dcs_mb * atomic_number * atomic_number / (beta * beta * kappa)


def trapezoid_integral(xs: list[float], ys: list[float]) -> float:
    return sum(
        0.5 * (ys[index] + ys[index + 1]) * (xs[index + 1] - xs[index])
        for index in range(len(xs) - 1)
    )


def nearest_energy_index(energies: list[float], target_MeV: float) -> int:
    return min(
        range(len(energies)),
        key=lambda index: abs(math.log(energies[index] / target_MeV)),
    )


def build_tables(
    metadata: dict[str, Any],
    selected: dict[int, list[list[float]]],
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], dict[str, Any]]:
    electron_energies = metadata["electron_energies_MeV"]
    kappas = metadata["reduced_photon_energies"]
    atom_fractions = dry_air_atom_fractions()
    component_rows: list[dict[str, Any]] = []
    mixture_rows: list[dict[str, Any]] = []
    all_component_shapes: list[float] = []

    for energy_index, electron_energy in enumerate(electron_energies):
        beta = electron_beta(electron_energy)
        finite_kappas: list[float] = []
        finite_shapes: list[float] = []
        mixture_by_kappa: list[dict[str, Any]] = []
        for kappa_index, kappa in enumerate(kappas):
            mixture_scaled = 0.0
            mixture_shape = 0.0
            mixture_shape_has_value = False
            for atomic_number, element_rows in selected.items():
                scaled_dcs_mb = element_rows[energy_index][kappa_index]
                shape = shape_from_scaled_mb(scaled_dcs_mb, atomic_number, beta, kappa)
                component_rows.append(
                    {
                        "atomic_number": atomic_number,
                        "weight_fraction": DRY_AIR_WEIGHT_FRACTIONS[atomic_number],
                        "atom_fraction": atom_fractions[atomic_number],
                        "electron_energy_MeV": electron_energy,
                        "kappa": kappa,
                        "scaled_dcs_mb": scaled_dcs_mb,
                        "shape_dcs_arb": "" if shape is None else shape,
                    }
                )
                mixture_scaled += atom_fractions[atomic_number] * scaled_dcs_mb
                if shape is not None:
                    mixture_shape += atom_fractions[atomic_number] * shape
                    mixture_shape_has_value = True
                    all_component_shapes.append(shape)
            if mixture_shape_has_value:
                finite_kappas.append(kappa)
                finite_shapes.append(mixture_shape)
                mixture_by_kappa.append(
                    {
                        "electron_energy_MeV": electron_energy,
                        "kappa": kappa,
                        "mixture_scaled_dcs_mb": mixture_scaled,
                        "mixture_shape_dcs_arb": mixture_shape,
                    }
                )
        number_integral = trapezoid_integral(finite_kappas, finite_shapes)
        energy_integral = trapezoid_integral(
            finite_kappas,
            [kappa * value for kappa, value in zip(finite_kappas, finite_shapes)],
        )
        for row in mixture_by_kappa:
            kappa = float(row["kappa"])
            shape = float(row["mixture_shape_dcs_arb"])
            row["normalized_number_pdf"] = shape / number_integral
            row["normalized_energy_pdf"] = (
                kappa * shape / energy_integral if energy_integral > 0.0 else 0.0
            )
            row["number_integral_arb"] = number_integral
            row["energy_integral_arb"] = energy_integral
            mixture_rows.append(row)

    sample_summaries: list[dict[str, Any]] = []
    for target in [1.0, 10.0, 100.0, 1000.0]:
        energy_index = nearest_energy_index(electron_energies, target)
        energy = electron_energies[energy_index]
        rows = [
            row for row in mixture_rows if row["electron_energy_MeV"] == energy
        ]
        mean_kappa = trapezoid_integral(
            [float(row["kappa"]) for row in rows],
            [
                float(row["kappa"]) * float(row["normalized_number_pdf"])
                for row in rows
            ],
        )
        sample_summaries.append(
            {
                "target_energy_MeV": target,
                "nearest_table_energy_MeV": energy,
                "first_finite_kappa": rows[0]["kappa"],
                "last_finite_kappa": rows[-1]["kappa"],
                "first_shape_dcs_arb": rows[0]["mixture_shape_dcs_arb"],
                "last_shape_dcs_arb": rows[-1]["mixture_shape_dcs_arb"],
                "mean_kappa_number_weighted": mean_kappa,
                "soft_exceeds_hard_endpoint": (
                    rows[0]["mixture_shape_dcs_arb"]
                    > rows[-1]["mixture_shape_dcs_arb"]
                ),
                "number_integral_arb": rows[0]["number_integral_arb"],
                "energy_integral_arb": rows[0]["energy_integral_arb"],
            }
        )

    checks = {
        "header_mentions_seltzer": "SELTZER" in metadata["header"].upper(),
        "header_mentions_nbs": "NATIONAL BUREAU OF STANDARDS" in metadata[
            "header"
        ].upper(),
        "incident_energy_count": metadata["incident_energy_count"],
        "reduced_photon_energy_count": metadata["reduced_photon_energy_count"],
        "finite_kappa_count": sum(
            1 for value in metadata["reduced_photon_energies"] if value > 0.0
        ),
        "energy_min_MeV": min(electron_energies),
        "energy_max_MeV": max(electron_energies),
        "selected_atomic_numbers": metadata["selected_atomic_numbers"],
        "air_atom_fraction_sum": sum(atom_fractions.values()),
        "component_shape_min": min(all_component_shapes),
        "component_shape_nonnegative": min(all_component_shapes) >= 0.0,
        "sample_number_integrals_positive": all(
            row["number_integral_arb"] > 0.0 for row in sample_summaries
        ),
        "sample_energy_integrals_positive": all(
            row["energy_integral_arb"] > 0.0 for row in sample_summaries
        ),
        "sample_soft_exceeds_hard_endpoint": all(
            row["soft_exceeds_hard_endpoint"] for row in sample_summaries
        ),
    }
    status = (
        "pass"
        if checks["header_mentions_seltzer"]
        and checks["header_mentions_nbs"]
        and checks["incident_energy_count"] >= 52
        and checks["reduced_photon_energy_count"] >= 30
        and checks["energy_min_MeV"] <= 1.0e-3
        and checks["energy_max_MeV"] >= 1.0e4
        and checks["selected_atomic_numbers"] == [6, 7, 8, 18]
        and abs(checks["air_atom_fraction_sum"] - 1.0) <= 1.0e-12
        and checks["component_shape_nonnegative"]
        and checks["sample_number_integrals_positive"]
        and checks["sample_energy_integrals_positive"]
        and checks["sample_soft_exceeds_hard_endpoint"]
        else "fail"
    )
    reference = {
        "model": "Seltzer-Berger/OpenMC BREMX dry-air differential bremsstrahlung spectrum table",
        "status": status,
        "source": {
            "raw_url": DEFAULT_BREMX_URL,
            "geant4_seltzer_berger_documentation": GEANT4_SB_DOC_URL,
            "openmc_photon_data_documentation": OPENMC_PHOTON_DOC_URL,
            "raw_header": metadata["header"],
        },
        "dry_air_weight_fractions": DRY_AIR_WEIGHT_FRACTIONS,
        "dry_air_atom_fractions": atom_fractions,
        "checks": checks,
        "sample_summaries": sample_summaries,
        "interpretation": (
            "The local table ingests the Seltzer-Berger BREMX energy-spectrum "
            "grid used by OpenMC/G4EMLOW and compacts it for the air-relevant "
            "elements. The table supplies differential photon-energy source "
            "weights for final coupling; solver integration and nine-rate "
            "paper runs remain separate requirements."
        ),
    }
    return component_rows, mixture_rows, reference


def update_reference_manifest(
    output_dir: Path,
    table_output: TableOutput,
) -> None:
    rows = [table_output.__dict__]
    manifest_path = output_dir / "reference_table_manifest.json"
    if manifest_path.exists():
        try:
            existing = json.loads(manifest_path.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            existing = {}
        for row in existing.get("tables", []):
            if row.get("table_id") != table_output.table_id:
                rows.append(row)
    manifest = {
        "description": "Numeric dry-air reference tables for Gourbin 2024 validation.",
        "status": "parsed_numeric_tables",
        "table_count": len(rows),
        "parsed_count": sum(1 for row in rows if row.get("status") == "parsed"),
        "tables": rows,
    }
    write_json(manifest_path, manifest)
    write_csv(
        output_dir / "reference_table_manifest.csv",
        rows,
        [
            "table_id",
            "name",
            "status",
            "source_url",
            "local_path",
            "raw_local_path",
            "rows",
            "sha256",
            "detail",
        ],
    )


def main() -> None:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    raw = fetch_bytes(args.source_url, args.timeout_s)
    raw_sha256 = sha256_bytes(raw)
    raw_text = raw.decode("utf-8", errors="replace")
    raw_path = args.output_dir / "seltzer_berger_bremx_raw.dat"
    raw_path.write_bytes(raw)

    metadata, selected = parse_bremx(
        raw_text,
        set(DRY_AIR_WEIGHT_FRACTIONS),
    )
    component_rows, mixture_rows, reference = build_tables(metadata, selected)
    reference["source"]["raw_url"] = args.source_url
    reference["source"]["raw_sha256"] = raw_sha256
    reference["source"]["raw_local_path"] = workspace_path(raw_path)

    component_path = args.output_dir / "seltzer_berger_bremx_air_components.csv"
    mixture_path = args.output_dir / "seltzer_berger_bremx_air_mixture.csv"
    reference_path = args.output_dir / "seltzer_berger_bremx_air_reference.json"
    metadata_path = args.output_dir / "seltzer_berger_bremx_air_metadata.json"

    write_csv(
        component_path,
        component_rows,
        [
            "atomic_number",
            "weight_fraction",
            "atom_fraction",
            "electron_energy_MeV",
            "kappa",
            "scaled_dcs_mb",
            "shape_dcs_arb",
        ],
    )
    write_csv(
        mixture_path,
        mixture_rows,
        [
            "electron_energy_MeV",
            "kappa",
            "mixture_scaled_dcs_mb",
            "mixture_shape_dcs_arb",
            "normalized_number_pdf",
            "normalized_energy_pdf",
            "number_integral_arb",
            "energy_integral_arb",
        ],
    )
    write_json(reference_path, reference)
    write_json(
        metadata_path,
        {
            **metadata,
            "source_url": args.source_url,
            "source_sha256": raw_sha256,
            "raw_local_path": workspace_path(raw_path),
            "component_rows": len(component_rows),
            "mixture_rows": len(mixture_rows),
            "component_csv": workspace_path(component_path),
            "mixture_csv": workspace_path(mixture_path),
            "reference_json": workspace_path(reference_path),
        },
    )

    table_output = TableOutput(
        table_id="seltzer_berger_bremx_air",
        name="Seltzer-Berger/OpenMC BREMX dry-air bremsstrahlung spectrum table",
        status="parsed" if reference["status"] == "pass" else "parsed_failed_sanity",
        source_url=args.source_url,
        local_path=workspace_path(mixture_path),
        raw_local_path=workspace_path(raw_path),
        rows=len(mixture_rows),
        sha256=raw_sha256,
        detail=(
            "Air-relevant elemental slices and number-fraction dry-air mixture "
            "from the Seltzer-Berger BREMX scaled differential cross-section table."
        ),
    )
    update_reference_manifest(args.output_dir, table_output)

    print(
        "Fetched Seltzer-Berger BREMX table; "
        f"status={reference['status']} "
        f"component_rows={len(component_rows)} mixture_rows={len(mixture_rows)}"
    )


if __name__ == "__main__":
    main()
