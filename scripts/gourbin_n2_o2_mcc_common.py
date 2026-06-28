"""Shared constants and guarded cross-section setup for N2/O2 MCC tests."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
TABLE_DIR = ROOT / "data" / "gourbin_2024" / "mcc_n2_o2_cross_sections"
HYBRID_TABLE_DIR = (
    ROOT / "data" / "gourbin_2024" / "hybrid_n2_o2_cross_sections" / "warpx_tables"
)
EFFECTIVE_AIR_DIR = ROOT / "cross_sections"

AMU_KG = 1.66053906660e-27
NEUTRAL_AIR_DENSITY_M3 = 0.25 * 2.5e25
N2_FRACTION = 0.78084
O2_FRACTION = 0.20946
N2_DENSITY_M3 = NEUTRAL_AIR_DENSITY_M3 * N2_FRACTION
O2_DENSITY_M3 = NEUTRAL_AIR_DENSITY_M3 * O2_FRACTION
AIR_TEMPERATURE_K = 216.65
N2_MASS_KG = 28.0134 * AMU_KG
O2_MASS_KG = 31.9988 * AMU_KG
N2_IONIZATION_ENERGY_EV = 15.58
O2_IONIZATION_ENERGY_EV = 12.07

TABLE_FILENAMES = {
    "n2_elastic": "e_N2_elastic.dat",
    "n2_ionization": "e_N2_ionization.dat",
    "o2_elastic": "e_O2_elastic.dat",
    "o2_ionization": "e_O2_ionization.dat",
}


def _load_two_column(path: Path) -> np.ndarray:
    data = np.loadtxt(path)
    if data.ndim != 2 or data.shape[1] != 2:
        raise ValueError(f"cross-section table must have two columns: {path}")
    if data.shape[0] < 2:
        raise ValueError(f"cross-section table has too few rows: {path}")
    steps = np.diff(data[:, 0])
    if not np.allclose(steps, steps[0], rtol=1.0e-9, atol=1.0e-9):
        raise ValueError(f"energy grid is not equally spaced: {path}")
    return data


def _hybrid_metadata_if_ready() -> dict[str, Any] | None:
    metadata_path = HYBRID_TABLE_DIR / "metadata.json"
    expected = [HYBRID_TABLE_DIR / filename for filename in TABLE_FILENAMES.values()]
    if not metadata_path.exists() or not all(path.exists() for path in expected):
        return None
    metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    if metadata.get("science_promotion_allowed") is not True:
        return None
    metadata = dict(metadata)
    metadata["table_dir"] = str(HYBRID_TABLE_DIR.relative_to(ROOT))
    metadata["using_hybrid_lxcat_geant4_tables"] = True
    metadata["placeholder_tables_used"] = False
    return metadata


def ensure_n2_o2_cross_sections() -> dict[str, Any]:
    """Create placeholder molecular tables when no real source package exists.

    The current workspace contains only crude effective dry-air MCC tables.  For
    plumbing tests, copy their smooth shapes into N2/O2 files and mark the
    result as non-promotable science evidence.
    """

    hybrid_metadata = _hybrid_metadata_if_ready()
    if hybrid_metadata is not None:
        return hybrid_metadata

    TABLE_DIR.mkdir(parents=True, exist_ok=True)
    metadata_path = TABLE_DIR / "metadata.json"
    expected = [TABLE_DIR / filename for filename in TABLE_FILENAMES.values()]
    if metadata_path.exists() and all(path.exists() for path in expected):
        metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
        metadata["table_dir"] = str(TABLE_DIR.relative_to(ROOT))
        metadata["using_hybrid_lxcat_geant4_tables"] = False
        metadata["placeholder_tables_used"] = True
        return metadata

    elastic_path = EFFECTIVE_AIR_DIR / "e_air_elastic.dat"
    ionization_path = EFFECTIVE_AIR_DIR / "e_air_ionization_rho025_1km_s025.dat"
    if not ionization_path.exists():
        ionization_path = EFFECTIVE_AIR_DIR / "e_air_ionization.dat"

    elastic = _load_two_column(elastic_path)
    ionization = _load_two_column(ionization_path)
    if elastic.shape != ionization.shape or not np.allclose(elastic[:, 0], ionization[:, 0]):
        raise ValueError("effective elastic and ionization tables must share one energy grid")

    for key in ("n2_elastic", "o2_elastic"):
        np.savetxt(TABLE_DIR / TABLE_FILENAMES[key], elastic, fmt=["%.8e", "%.8e"])
    for key in ("n2_ionization", "o2_ionization"):
        np.savetxt(TABLE_DIR / TABLE_FILENAMES[key], ionization, fmt=["%.8e", "%.8e"])

    metadata = {
        "format": "two columns: energy_eV, cross_section_m2",
        "provenance_kind": "split_effective_air_placeholder",
        "science_promotion_allowed": False,
        "table_dir": str(TABLE_DIR.relative_to(ROOT)),
        "using_hybrid_lxcat_geant4_tables": False,
        "placeholder_tables_used": True,
        "source_effective_elastic_table": str(elastic_path.relative_to(ROOT)),
        "source_effective_ionization_table": str(ionization_path.relative_to(ROOT)),
        "placeholder_method": (
            "Copied the current crude effective dry-air elastic and ionization "
            "shapes to both N2 and O2 so WarpX two-background MCC plumbing can "
            "be tested. Component neutral densities provide mixture weighting."
        ),
        "caveat": (
            "These are workflow tables only. Replace with real N2/O2 molecular "
            "cross sections before treating results as science-grade."
        ),
        "energy_min_eV": float(elastic[0, 0]),
        "energy_max_eV": float(elastic[-1, 0]),
        "energy_step_eV": float(elastic[1, 0] - elastic[0, 0]),
        "n_points": int(elastic.shape[0]),
        "neutral_air_density_m3": NEUTRAL_AIR_DENSITY_M3,
        "n2_fraction": N2_FRACTION,
        "o2_fraction": O2_FRACTION,
        "ignored_fraction": float(1.0 - N2_FRACTION - O2_FRACTION),
        "n2_density_m3": N2_DENSITY_M3,
        "o2_density_m3": O2_DENSITY_M3,
        "air_temperature_K": AIR_TEMPERATURE_K,
        "n2_ionization_energy_eV": N2_IONIZATION_ENERGY_EV,
        "o2_ionization_energy_eV": O2_IONIZATION_ENERGY_EV,
        "tables": TABLE_FILENAMES,
    }
    metadata_path.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    return metadata


def cross_section_path(key: str) -> Path:
    metadata = ensure_n2_o2_cross_sections()
    table_dir = ROOT / metadata.get("table_dir", str(TABLE_DIR.relative_to(ROOT)))
    return table_dir / TABLE_FILENAMES[key]


if __name__ == "__main__":
    payload = ensure_n2_o2_cross_sections()
    print(json.dumps(payload, indent=2))
