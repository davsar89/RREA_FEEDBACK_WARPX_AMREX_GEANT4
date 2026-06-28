"""Create crude effective dry-air cross-section tables for WarpX MCC.

These files are deliberately labeled as demonstrator data. They satisfy the
WarpX background_mcc table format and are useful for testing the workflow, but
they are not a substitute for LXCat/NIST-derived, benchmarked RREA physics.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "cross_sections"
IONIZATION_COEFFICIENT_M2 = 5.0e-26
ALTITUDE_1KM_IONIZATION_SCALES = {
    "s014": 0.14,
    "s025": 0.25,
    "s035": 0.35,
    "s050": 0.50,
    "s070": 0.70,
}


def effective_elastic_sigma(energy_ev: np.ndarray) -> np.ndarray:
    e = np.maximum(energy_ev, 1.0)
    low_energy_plateau = 3.0e-27 / (1.0 + (e / 90.0) ** 0.35)
    high_energy_tail = 8.0e-28 / (1.0 + (e / 2.0e6) ** 0.55)
    return low_energy_plateau + high_energy_tail


def effective_ionization_sigma(
    energy_ev: np.ndarray, coefficient_m2: float = IONIZATION_COEFFICIENT_M2
) -> np.ndarray:
    e = np.maximum(energy_ev, 1.0)
    threshold = 10_000.0
    x = np.maximum(e / threshold, 1.0)
    sigma = coefficient_m2 * np.log(x) / x
    sigma[e <= threshold] = 0.0
    return np.clip(sigma, 0.0, None)


def write_table(path: Path, energy_ev: np.ndarray, sigma_m2: np.ndarray) -> None:
    data = np.column_stack([energy_ev, sigma_m2])
    np.savetxt(path, data, fmt=["%.8e", "%.8e"])


def main() -> None:
    OUT.mkdir(exist_ok=True)
    energy_ev = np.linspace(0.0, 1.0e8, 20001)
    elastic = effective_elastic_sigma(energy_ev)
    ionization = effective_ionization_sigma(energy_ev)

    write_table(OUT / "e_air_elastic.dat", energy_ev, elastic)
    write_table(OUT / "e_air_ionization.dat", energy_ev, ionization)

    altitude_files = {}
    for tag, scale in ALTITUDE_1KM_IONIZATION_SCALES.items():
        coefficient = IONIZATION_COEFFICIENT_M2 * scale
        scaled_ionization = effective_ionization_sigma(energy_ev, coefficient)
        filename = f"e_air_ionization_rho025_1km_{tag}.dat"
        write_table(OUT / filename, energy_ev, scaled_ionization)
        altitude_files[tag] = {
            "file": filename,
            "scale": scale,
            "ionization_coefficient_m2": coefficient,
        }

    # Backward-compatible alias for the first altitude probe.
    alias = effective_ionization_sigma(
        energy_ev, altitude_files["s014"]["ionization_coefficient_m2"]
    )
    write_table(OUT / "e_air_ionization_rho025_1km.dat", energy_ev, alias)

    metadata = {
        "format": "two columns: energy_eV, cross_section_m2",
        "energy_min_eV": float(energy_ev[0]),
        "energy_max_eV": float(energy_ev[-1]),
        "energy_step_eV": float(energy_ev[1] - energy_ev[0]),
        "n_points": int(energy_ev.size),
        "ionization_coefficient_m2": IONIZATION_COEFFICIENT_M2,
        "altitude_1km_ionization_files": altitude_files,
        "altitude_1km_ionization_file_alias": "e_air_ionization_rho025_1km.dat",
        "caveat": (
            "Crude smooth effective dry-air tables for workflow testing only; "
            "replace with LXCat/ESTAR-informed, benchmarked data for science."
        ),
    }
    (OUT / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(f"Wrote cross-section tables to {OUT}")


if __name__ == "__main__":
    main()
