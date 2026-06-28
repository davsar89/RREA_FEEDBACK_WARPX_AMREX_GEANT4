"""Build local hybrid N2/O2 MCC cross-section tables.

The package produced by this script has no runtime dependency on Geant4,
LXCat, NIST, or the internet.  It combines:

* LXCat/Itikawa molecular N2/O2 low-energy momentum-transfer and ionization.
* Geant4 G4EMLOW/Livermore/EEDL atomic N/O ionization, doubled for N2/O2.
* NIST BEB local tables as a validation comparison only.

The final WarpX tables are equally spaced two-column files in eV and m2.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import shutil
import tarfile
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterable

import numpy as np
import requests

from fetch_n2_o2_cross_section_sources import (
    NIST_BEB_URLS,
    ROOT,
    build_package as build_low_energy_package,
    parse_lxcat_blocks,
    parse_nist_beb_ascii,
    sha256_bytes,
    write_csv,
    write_text,
    write_two_column,
)


DEFAULT_OUTPUT_DIR = ROOT / "data" / "gourbin_2024" / "hybrid_n2_o2_cross_sections"
LOW_ENERGY_SOURCE_DIR = (
    ROOT / "data" / "gourbin_2024" / "mcc_n2_o2_cross_sections_source_candidates"
)
G4EMLOW_VERSION = "8.6.1"
G4EMLOW_ARCHIVE_NAME = f"G4EMLOW.{G4EMLOW_VERSION}.tar.gz"
G4EMLOW_URL = f"https://geant4-data.web.cern.ch/datasets/{G4EMLOW_ARCHIVE_NAME}"
MEV_TO_EV = 1.0e6
BARN_TO_M2 = 1.0e-28
ATOMIC_TO_DIATOMIC = 2.0
IONIZATION_THRESHOLDS_EV = {
    "N2": 15.58,
    "O2": 12.07,
}

GEANT4_MEMBERS = {
    "N": {
        "z": 7,
        "symbol": "N",
        "ionization": "G4EMLOW8.6.1/ioni/ion-ss-cs-7.dat",
        "shell_parameters": "G4EMLOW8.6.1/ioni/ion-sp-7.dat",
    },
    "O": {
        "z": 8,
        "symbol": "O",
        "ionization": "G4EMLOW8.6.1/ioni/ion-ss-cs-8.dat",
        "shell_parameters": "G4EMLOW8.6.1/ioni/ion-sp-8.dat",
    },
}


@dataclass
class ShellCurve:
    shell_index: int
    energy_ev: np.ndarray
    sigma_m2: np.ndarray


@dataclass
class TotalCurve:
    energy_ev: np.ndarray
    sigma_m2: np.ndarray


def file_info(path: Path, *, url: str | None = None) -> dict[str, object]:
    data = path.read_bytes()
    payload: dict[str, object] = {
        "path": str(path.relative_to(ROOT)),
        "bytes": len(data),
        "sha256": sha256_bytes(data),
    }
    if url is not None:
        payload["url"] = url
    return payload


def download_file_streaming(url: str, path: Path, *, force: bool = False) -> dict[str, object]:
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists() and not force:
        return {"status": "exists", **file_info(path, url=url)}

    tmp = path.with_suffix(path.suffix + ".part")
    if tmp.exists():
        tmp.unlink()

    digest = hashlib.sha256()
    total = 0
    with requests.get(
        url,
        stream=True,
        timeout=60,
        headers={"User-Agent": "Mozilla/5.0 local WarpX RREA data fetch"},
    ) as response:
        response.raise_for_status()
        expected = int(response.headers.get("content-length", "0") or 0)
        with tmp.open("wb") as handle:
            for chunk in response.iter_content(chunk_size=1024 * 1024):
                if not chunk:
                    continue
                handle.write(chunk)
                digest.update(chunk)
                total += len(chunk)
        if expected and total != expected:
            raise RuntimeError(f"Incomplete download for {url}: {total} != {expected}")
    tmp.replace(path)
    return {
        "status": "downloaded",
        "url": url,
        "path": str(path.relative_to(ROOT)),
        "bytes": total,
        "sha256": digest.hexdigest(),
    }


def ensure_low_energy_sources(output_dir: Path, *, skip_download: bool) -> dict[str, object]:
    """Ensure local LXCat/NIST source files are present in the hybrid package."""

    low_raw_lxcat = output_dir / "raw_lxcat_itikawa"
    low_raw_nist = output_dir / "raw_nist_beb"
    source_lxcat = LOW_ENERGY_SOURCE_DIR / "raw_lxcat_itikawa"
    source_nist = LOW_ENERGY_SOURCE_DIR / "raw_nist_beb"

    needed_lxcat = "lxcat_itikawa_selected_cross_section.txt"
    needed_nist = [
        "nist_beb_N2_ionization_ascii.txt",
        "nist_beb_O2_ionization_ascii.txt",
    ]

    have_hybrid = (low_raw_lxcat / needed_lxcat).exists() and all(
        (low_raw_nist / item).exists() for item in needed_nist
    )
    if not have_hybrid and source_lxcat.exists() and source_nist.exists():
        low_raw_lxcat.mkdir(parents=True, exist_ok=True)
        low_raw_nist.mkdir(parents=True, exist_ok=True)
        for path in source_lxcat.glob("*"):
            if path.is_file():
                shutil.copy2(path, low_raw_lxcat / path.name)
        for path in source_nist.glob("*"):
            if path.is_file():
                shutil.copy2(path, low_raw_nist / path.name)
        have_hybrid = (low_raw_lxcat / needed_lxcat).exists() and all(
            (low_raw_nist / item).exists() for item in needed_nist
        )

    if not have_hybrid:
        if skip_download:
            raise FileNotFoundError(
                "Missing local LXCat/NIST sources and --skip-download was set"
            )
        build_low_energy_package(
            output_dir,
            skip_download=False,
            grid_max_ev=5000.0,
            grid_step_ev=1.0,
        )

    lxcat_files = {
        path.name: file_info(path)
        for path in sorted(low_raw_lxcat.glob("*"))
        if path.is_file()
    }
    nist_files = {
        path.name: file_info(path, url=NIST_BEB_URLS.get("N2" if "N2" in path.name else "O2"))
        for path in sorted(low_raw_nist.glob("*"))
        if path.is_file()
    }
    return {"lxcat_files": lxcat_files, "nist_beb_files": nist_files}


def ensure_geant4_archive(
    output_dir: Path, *, skip_download: bool, force_download: bool
) -> tuple[Path, dict[str, object]]:
    archive = output_dir / "raw_geant4_g4emlow" / G4EMLOW_ARCHIVE_NAME
    if skip_download and not archive.exists():
        raise FileNotFoundError(f"Missing local Geant4 archive: {archive}")
    info = download_file_streaming(G4EMLOW_URL, archive, force=force_download)
    write_text(
        archive.with_suffix(archive.suffix + ".download.json"),
        json.dumps(info, indent=2) + "\n",
    )
    return archive, info


def extract_geant4_members(archive: Path, output_dir: Path) -> dict[str, object]:
    extract_dir = output_dir / "extracted_geant4_eedl"
    extract_dir.mkdir(parents=True, exist_ok=True)
    wanted = {
        spec["ionization"] for spec in GEANT4_MEMBERS.values()
    } | {
        spec["shell_parameters"] for spec in GEANT4_MEMBERS.values()
    }

    manifest: list[dict[str, object]] = []
    nearby: list[str] = []
    with tarfile.open(archive, "r:gz") as tar:
        members = {member.name: member for member in tar.getmembers()}
        missing = sorted(wanted.difference(members))
        if missing:
            nearby = [
                name
                for name in members
                if "/ioni/" in name and ("ion-ss-cs-" in name or "ion-sp-" in name)
            ][:80]
            raise RuntimeError(
                "Missing required Geant4 members: "
                + json.dumps({"missing": missing, "nearby": nearby}, indent=2)
            )
        for name in sorted(wanted):
            extracted = tar.extractfile(members[name])
            if extracted is None:
                raise RuntimeError(f"Could not extract tar member: {name}")
            data = extracted.read()
            path = extract_dir / Path(name).name
            path.write_bytes(data)
            manifest.append(
                {
                    "archive_member": name,
                    "path": str(path.relative_to(ROOT)),
                    "bytes": len(data),
                    "sha256": sha256_bytes(data),
                }
            )

    payload = {"archive": str(archive.relative_to(ROOT)), "files": manifest}
    write_text(extract_dir / "extraction_manifest.json", json.dumps(payload, indent=2) + "\n")
    return payload


def parse_geant4_ion_ss_cs(path: Path) -> list[ShellCurve]:
    curves: list[ShellCurve] = []
    current: list[tuple[float, float]] = []

    def flush() -> None:
        nonlocal current
        if not current:
            return
        values: dict[float, float] = {}
        for energy_ev, sigma_m2 in current:
            values[energy_ev] = sigma_m2
        energy = np.array(sorted(values), dtype=float)
        sigma = np.array([values[point] for point in energy], dtype=float)
        curves.append(ShellCurve(len(curves), energy, sigma))
        current = []

    for raw_line in path.read_text(encoding="utf-8").splitlines():
        parts = raw_line.split()
        if len(parts) < 2:
            continue
        energy_mev = float(parts[0])
        sigma_barn = float(parts[1])
        if energy_mev == -2.0 and sigma_barn == -2.0:
            flush()
            break
        if energy_mev == -1.0 and sigma_barn == -1.0:
            flush()
            continue
        current.append((energy_mev * MEV_TO_EV, sigma_barn * BARN_TO_M2))
    if not curves:
        raise ValueError(f"No shell curves parsed from {path}")
    return curves


def sum_shell_curves(curves: list[ShellCurve]) -> TotalCurve:
    grid = np.unique(np.concatenate([curve.energy_ev for curve in curves]))
    total = np.zeros_like(grid)
    for curve in curves:
        total += np.interp(
            grid,
            curve.energy_ev,
            curve.sigma_m2,
            left=0.0,
            right=float(curve.sigma_m2[-1]),
        )
    return TotalCurve(grid, total)


def write_shell_curves(path: Path, curves: list[ShellCurve]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["shell_index", "energy_eV", "cross_section_m2"])
        for curve in curves:
            for energy, sigma in zip(curve.energy_ev, curve.sigma_m2):
                writer.writerow([curve.shell_index, f"{energy:.10e}", f"{sigma:.10e}"])


def write_curve_csv(path: Path, curve: TotalCurve) -> None:
    write_csv(path, zip(curve.energy_ev.tolist(), curve.sigma_m2.tolist()))


def load_curve_csv(path: Path) -> TotalCurve:
    energy: list[float] = []
    sigma: list[float] = []
    with path.open("r", newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            energy.append(float(row["energy_eV"]))
            sigma.append(float(row["cross_section_m2"]))
    return TotalCurve(np.array(energy, dtype=float), np.array(sigma, dtype=float))


def parse_low_energy_sources(output_dir: Path) -> tuple[dict[str, object], dict[str, TotalCurve]]:
    parsed_dir = output_dir / "parsed_lxcat_nist"
    parsed_dir.mkdir(parents=True, exist_ok=True)
    lxcat_path = output_dir / "raw_lxcat_itikawa" / "lxcat_itikawa_selected_cross_section.txt"
    blocks = parse_lxcat_blocks(lxcat_path.read_text(encoding="utf-8"))
    block_map = {block.key: block for block in blocks}
    required = {
        "n2_elastic_momentum_transfer",
        "n2_total_ionization",
        "o2_elastic_momentum_transfer",
        "o2_total_ionization",
    }
    missing = sorted(required.difference(block_map))
    if missing:
        raise RuntimeError(f"Missing LXCat blocks: {missing}")

    lxcat_meta: dict[str, object] = {}
    curves: dict[str, TotalCurve] = {}
    for key, block in block_map.items():
        curve = TotalCurve(block.energy_ev, block.sigma_m2)
        curves[key] = curve
        path = parsed_dir / f"{key}.csv"
        write_curve_csv(path, curve)
        lxcat_meta[key] = {
            "path": str(path.relative_to(ROOT)),
            "rows": int(block.energy_ev.size),
            "energy_min_eV": float(block.energy_ev[0]),
            "energy_max_eV": float(block.energy_ev[-1]),
            "sigma_max_m2": float(np.max(block.sigma_m2)),
            "comment": block.comment,
            "updated": block.updated,
        }

    nist_meta: dict[str, object] = {}
    for species in ("N2", "O2"):
        path = output_dir / "raw_nist_beb" / f"nist_beb_{species}_ionization_ascii.txt"
        energy, sigma = parse_nist_beb_ascii(path.read_text(encoding="utf-8"))
        curve = TotalCurve(energy, sigma)
        curves[f"nist_beb_{species}_total_ionization"] = curve
        parsed = parsed_dir / f"nist_beb_{species}_total_ionization.csv"
        write_curve_csv(parsed, curve)
        nist_meta[species] = {
            "path": str(parsed.relative_to(ROOT)),
            "rows": int(energy.size),
            "energy_min_eV": float(energy[0]),
            "energy_max_eV": float(energy[-1]),
            "sigma_max_m2": float(np.max(sigma)),
        }
    return {"lxcat": lxcat_meta, "nist_beb": nist_meta}, curves


def parse_geant4_sources(output_dir: Path) -> tuple[dict[str, object], dict[str, TotalCurve]]:
    parsed_atomic = output_dir / "parsed_atomic"
    parsed_molecular = output_dir / "parsed_molecular"
    parsed_atomic.mkdir(parents=True, exist_ok=True)
    parsed_molecular.mkdir(parents=True, exist_ok=True)
    extracted = output_dir / "extracted_geant4_eedl"

    curves: dict[str, TotalCurve] = {}
    metadata: dict[str, object] = {}
    for atom, spec in GEANT4_MEMBERS.items():
        path = extracted / Path(spec["ionization"]).name
        shell_curves = parse_geant4_ion_ss_cs(path)
        total = sum_shell_curves(shell_curves)

        shell_path = parsed_atomic / f"e_{atom}_livermore_ionization_shells.csv"
        total_path = parsed_atomic / f"e_{atom}_livermore_ionization_total.csv"
        write_shell_curves(shell_path, shell_curves)
        write_curve_csv(total_path, total)

        curves[f"{atom}_atomic_total"] = total
        metadata[atom] = {
            "z": spec["z"],
            "source_member": spec["ionization"],
            "shell_count": len(shell_curves),
            "shells_path": str(shell_path.relative_to(ROOT)),
            "total_path": str(total_path.relative_to(ROOT)),
            "energy_min_eV": float(total.energy_ev[0]),
            "energy_max_eV": float(total.energy_ev[-1]),
            "sigma_max_m2": float(np.max(total.sigma_m2)),
            "energy_unit_source": "MeV",
            "cross_section_unit_source": "barn",
            "energy_unit_output": "eV",
            "cross_section_unit_output": "m2",
        }

    molecular_map = {"N2": "N", "O2": "O"}
    for molecule, atom in molecular_map.items():
        atomic = curves[f"{atom}_atomic_total"]
        molecular = TotalCurve(
            atomic.energy_ev.copy(), atomic.sigma_m2 * ATOMIC_TO_DIATOMIC
        )
        curves[f"{molecule}_livermore_atomicx2"] = molecular
        path = parsed_molecular / f"e_{molecule}_livermore_atomicx2_ionization.csv"
        write_curve_csv(path, molecular)
        metadata[f"{molecule}_atomic_times_two"] = {
            "path": str(path.relative_to(ROOT)),
            "method": f"{molecule} total ionization = 2 * atomic {atom} EEDL total",
            "energy_min_eV": float(molecular.energy_ev[0]),
            "energy_max_eV": float(molecular.energy_ev[-1]),
            "sigma_max_m2": float(np.max(molecular.sigma_m2)),
        }
    return metadata, curves


def interp_curve(curve: TotalCurve, grid_ev: np.ndarray, *, left: float = 0.0) -> np.ndarray:
    return np.interp(
        grid_ev,
        curve.energy_ev,
        curve.sigma_m2,
        left=left,
        right=float(curve.sigma_m2[-1]),
    )


def hybrid_ionization(
    lxcat: TotalCurve,
    high: TotalCurve,
    grid_ev: np.ndarray,
    *,
    blend_start_ev: float,
    blend_end_ev: float,
) -> np.ndarray:
    low_sigma = interp_curve(lxcat, grid_ev, left=0.0)
    high_sigma = interp_curve(high, grid_ev, left=0.0)
    result = low_sigma.copy()
    result[grid_ev >= blend_end_ev] = high_sigma[grid_ev >= blend_end_ev]
    blend = (grid_ev > blend_start_ev) & (grid_ev < blend_end_ev)
    if np.any(blend):
        log_start = math.log(blend_start_ev)
        log_end = math.log(blend_end_ev)
        weight = (np.log(grid_ev[blend]) - log_start) / (log_end - log_start)
        result[blend] = (1.0 - weight) * low_sigma[blend] + weight * high_sigma[blend]
    return np.clip(result, 0.0, None)


def shifted_uniform_grid(start_ev: float, max_ev: float, step_ev: float) -> np.ndarray:
    """Return an equally spaced WarpX grid that includes the first point exactly."""

    n_points = int(math.floor((max_ev - start_ev) / step_ev)) + 1
    if n_points < 2:
        raise ValueError("WarpX cross-section grids need at least two points")
    return start_ev + np.arange(n_points, dtype=float) * step_ev


def make_warpx_tables(
    output_dir: Path,
    curves: dict[str, TotalCurve],
    *,
    grid_max_ev: float,
    grid_step_ev: float,
) -> dict[str, object]:
    warpx_dir = output_dir / "warpx_tables"
    warpx_dir.mkdir(parents=True, exist_ok=True)
    elastic_grid = np.arange(0.0, grid_max_ev + 0.5 * grid_step_ev, grid_step_ev)
    n2_ion_grid = shifted_uniform_grid(
        IONIZATION_THRESHOLDS_EV["N2"],
        grid_max_ev,
        grid_step_ev,
    )
    o2_ion_grid = shifted_uniform_grid(
        IONIZATION_THRESHOLDS_EV["O2"],
        grid_max_ev,
        grid_step_ev,
    )

    n2_elastic_curve = curves["n2_elastic_momentum_transfer"]
    o2_elastic_curve = curves["o2_elastic_momentum_transfer"]
    n2_high = curves["N2_livermore_atomicx2"]
    o2_high = curves["O2_livermore_atomicx2"]

    n2_ionization = hybrid_ionization(
        curves["n2_total_ionization"],
        n2_high,
        n2_ion_grid,
        blend_start_ev=700.0,
        blend_end_ev=1000.0,
    )
    o2_ionization = hybrid_ionization(
        curves["o2_total_ionization"],
        o2_high,
        o2_ion_grid,
        blend_start_ev=700.0,
        blend_end_ev=998.0,
    )
    n2_ionization[0] = 0.0
    o2_ionization[0] = 0.0

    tables = {
        "e_N2_elastic.dat": (elastic_grid, interp_curve(
            n2_elastic_curve,
            elastic_grid,
            left=float(n2_elastic_curve.sigma_m2[0]),
        )),
        "e_O2_elastic.dat": (elastic_grid, interp_curve(
            o2_elastic_curve,
            elastic_grid,
            left=float(o2_elastic_curve.sigma_m2[0]),
        )),
        "e_N2_ionization.dat": (n2_ion_grid, n2_ionization),
        "e_O2_ionization.dat": (o2_ion_grid, o2_ionization),
    }
    for filename, (table_grid, sigma) in tables.items():
        write_two_column(warpx_dir / filename, table_grid, sigma)

    metadata = {
        "format": "two columns: energy_eV, cross_section_m2",
        "provenance_kind": "hybrid_lxcat_itikawa_geant4_livermore_eedl",
        "science_promotion_allowed": True,
        "runtime_external_queries": False,
        "energy_min_eV": float(elastic_grid[0]),
        "energy_max_eV": float(elastic_grid[-1]),
        "energy_step_eV": float(grid_step_ev),
        "n_points": int(elastic_grid.size),
        "per_table_grid": {
            filename: {
                "energy_min_eV": float(table_grid[0]),
                "energy_max_eV": float(table_grid[-1]),
                "energy_step_eV": float(table_grid[1] - table_grid[0]),
                "n_points": int(table_grid.size),
            }
            for filename, (table_grid, _sigma) in sorted(tables.items())
        },
        "warpx_threshold_policy": (
            "Ionization tables start exactly at the physical ionization energy "
            "with zero cross-section at the first row. This satisfies WarpX "
            "background_mcc's requirement that sigma(ionization_energy) == 0 "
            "while preserving the hybrid curve shape above threshold."
        ),
        "ionization_thresholds_eV": IONIZATION_THRESHOLDS_EV,
        "low_energy_source": "LXCat Itikawa molecular N2/O2",
        "high_energy_ionization_source": "Geant4 G4EMLOW Livermore/EEDL atomic N/O doubled for N2/O2",
        "elastic_policy": (
            "LXCat/Itikawa molecular momentum-transfer curves are used and "
            "held constant above their 100 eV tabulated maximum for WarpX MCC syntax."
        ),
        "ionization_policy": (
            "LXCat/Itikawa molecular ionization is used at low energy and blended "
            "into Geant4/EEDL atomic-times-two ionization at high energy."
        ),
        "blend_windows_eV": {
            "N2": [700.0, 1000.0],
            "O2": [700.0, 998.0],
        },
        "tables": sorted(tables),
    }
    write_text(warpx_dir / "metadata.json", json.dumps(metadata, indent=2) + "\n")
    return metadata


def finite_nonnegative(curve: TotalCurve) -> bool:
    return bool(np.all(np.isfinite(curve.energy_ev)) and np.all(np.isfinite(curve.sigma_m2)) and np.all(curve.sigma_m2 >= 0.0))


def positive_ratio_stats(
    reference: TotalCurve,
    candidate: TotalCurve,
    *,
    min_energy_ev: float = 0.0,
) -> dict[str, float]:
    sample = reference.energy_ev[(reference.sigma_m2 > 0.0)]
    sample = sample[
        (sample >= candidate.energy_ev[0])
        & (sample <= candidate.energy_ev[-1])
        & (sample >= min_energy_ev)
    ]
    if sample.size == 0:
        return {"sample_count": 0.0, "max_factor": float("inf"), "median_factor": float("inf")}
    ref = interp_curve(reference, sample, left=0.0)
    cand = interp_curve(candidate, sample, left=0.0)
    mask = (ref > 0.0) & (cand > 0.0)
    if not np.any(mask):
        return {"sample_count": 0.0, "max_factor": float("inf"), "median_factor": float("inf")}
    factors = np.maximum(ref[mask] / cand[mask], cand[mask] / ref[mask])
    return {
        "sample_count": float(mask.sum()),
        "max_factor": float(np.max(factors)),
        "median_factor": float(np.median(factors)),
    }


def validate_package(
    output_dir: Path,
    curves: dict[str, TotalCurve],
    warpx_metadata: dict[str, object],
) -> dict[str, object]:
    validation_dir = output_dir / "validation"
    validation_dir.mkdir(parents=True, exist_ok=True)

    checks: dict[str, object] = {}
    for key, curve in curves.items():
        checks[f"{key}_finite_nonnegative"] = finite_nonnegative(curve)
        checks[f"{key}_energy_monotonic"] = bool(np.all(np.diff(curve.energy_ev) > 0.0))

    ratio_min_energy_ev = 50.0
    ratio_checks = {
        "N2_lxcat_vs_eedl_atomicx2": positive_ratio_stats(
            curves["n2_total_ionization"],
            curves["N2_livermore_atomicx2"],
            min_energy_ev=ratio_min_energy_ev,
        ),
        "O2_lxcat_vs_eedl_atomicx2": positive_ratio_stats(
            curves["o2_total_ionization"],
            curves["O2_livermore_atomicx2"],
            min_energy_ev=ratio_min_energy_ev,
        ),
        "N2_nist_beb_vs_eedl_atomicx2": positive_ratio_stats(
            curves["nist_beb_N2_total_ionization"],
            curves["N2_livermore_atomicx2"],
            min_energy_ev=ratio_min_energy_ev,
        ),
        "O2_nist_beb_vs_eedl_atomicx2": positive_ratio_stats(
            curves["nist_beb_O2_total_ionization"],
            curves["O2_livermore_atomicx2"],
            min_energy_ev=ratio_min_energy_ev,
        ),
    }
    threshold_region_ratio_notes = {
        "N2_lxcat_vs_eedl_atomicx2_all_positive_overlap": positive_ratio_stats(
            curves["n2_total_ionization"], curves["N2_livermore_atomicx2"]
        ),
        "O2_lxcat_vs_eedl_atomicx2_all_positive_overlap": positive_ratio_stats(
            curves["o2_total_ionization"], curves["O2_livermore_atomicx2"]
        ),
        "N2_nist_beb_vs_eedl_atomicx2_all_positive_overlap": positive_ratio_stats(
            curves["nist_beb_N2_total_ionization"], curves["N2_livermore_atomicx2"]
        ),
        "O2_nist_beb_vs_eedl_atomicx2_all_positive_overlap": positive_ratio_stats(
            curves["nist_beb_O2_total_ionization"], curves["O2_livermore_atomicx2"]
        ),
    }

    table_files = [
        output_dir / "warpx_tables" / filename
        for filename in warpx_metadata["tables"]
    ]
    table_checks = {}
    for path in table_files:
        data = np.loadtxt(path)
        steps = np.diff(data[:, 0])
        table_checks[path.name] = {
            "exists": path.exists(),
            "rows": int(data.shape[0]),
            "finite": bool(np.all(np.isfinite(data))),
            "nonnegative_sigma": bool(np.all(data[:, 1] >= 0.0)),
            "equally_spaced_energy": bool(np.allclose(steps, steps[0], rtol=1.0e-9, atol=1.0e-9)),
            "energy_min_eV": float(data[0, 0]),
            "energy_max_eV": float(data[-1, 0]),
            "sigma_max_m2": float(np.max(data[:, 1])),
        }

    pass_ratio = all(item["max_factor"] <= 3.0 for item in ratio_checks.values())
    pass_basic = all(value for value in checks.values())
    pass_tables = all(
        item["exists"]
        and item["finite"]
        and item["nonnegative_sigma"]
        and item["equally_spaced_energy"]
        for item in table_checks.values()
    )

    summary = {
        "status": "pass" if (pass_basic and pass_tables and pass_ratio) else "warn",
        "science_promotion_allowed": bool(pass_basic and pass_tables and pass_ratio),
        "basic_checks": checks,
        "ratio_checks": ratio_checks,
        "threshold_region_ratio_notes": threshold_region_ratio_notes,
        "table_checks": table_checks,
        "ratio_warning_threshold_factor": 3.0,
        "ratio_pass_min_energy_eV": ratio_min_energy_ev,
    }
    write_text(validation_dir / "hybrid_cross_section_summary.json", json.dumps(summary, indent=2) + "\n")
    write_validation_csv(validation_dir / "hybrid_cross_section_comparison.csv", curves)
    write_validation_plot(validation_dir / "hybrid_cross_section_comparison.png", curves)
    return summary


def write_validation_csv(path: Path, curves: dict[str, TotalCurve]) -> None:
    sample = np.unique(
        np.concatenate(
            [
                np.geomspace(10.0, 1.0e8, 220),
                curves["n2_total_ionization"].energy_ev,
                curves["o2_total_ionization"].energy_ev,
                curves["nist_beb_N2_total_ionization"].energy_ev,
                curves["nist_beb_O2_total_ionization"].energy_ev,
            ]
        )
    )
    columns = {
        "lxcat_N2_ionization_m2": curves["n2_total_ionization"],
        "eedl_atomicx2_N2_ionization_m2": curves["N2_livermore_atomicx2"],
        "nist_beb_N2_ionization_m2": curves["nist_beb_N2_total_ionization"],
        "lxcat_O2_ionization_m2": curves["o2_total_ionization"],
        "eedl_atomicx2_O2_ionization_m2": curves["O2_livermore_atomicx2"],
        "nist_beb_O2_ionization_m2": curves["nist_beb_O2_total_ionization"],
    }
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["energy_eV", *columns])
        for energy in sample:
            row = [f"{energy:.10e}"]
            for curve in columns.values():
                row.append(f"{float(interp_curve(curve, np.array([energy]), left=0.0)[0]):.10e}")
            writer.writerow(row)


def write_validation_plot(path: Path, curves: dict[str, TotalCurve]) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(12, 5), constrained_layout=True)
    plot_specs = [
        (
            axes[0],
            "N2 ionization",
            [
                ("LXCat/Itikawa N2", curves["n2_total_ionization"]),
                ("Geant4/EEDL 2*N", curves["N2_livermore_atomicx2"]),
                ("NIST BEB N2", curves["nist_beb_N2_total_ionization"]),
            ],
        ),
        (
            axes[1],
            "O2 ionization",
            [
                ("LXCat/Itikawa O2", curves["o2_total_ionization"]),
                ("Geant4/EEDL 2*O", curves["O2_livermore_atomicx2"]),
                ("NIST BEB O2", curves["nist_beb_O2_total_ionization"]),
            ],
        ),
    ]
    for axis, title, items in plot_specs:
        for label, curve in items:
            mask = curve.sigma_m2 > 0.0
            axis.loglog(curve.energy_ev[mask], curve.sigma_m2[mask], label=label)
        axis.set_title(title)
        axis.set_xlabel("Electron energy (eV)")
        axis.set_ylabel("Cross section (m2)")
        axis.grid(True, which="both", alpha=0.25)
        axis.legend(fontsize=8)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def build_hybrid_package(
    output_dir: Path,
    *,
    skip_download: bool,
    force_download: bool,
    grid_max_ev: float,
    grid_step_ev: float,
) -> dict[str, object]:
    output_dir.mkdir(parents=True, exist_ok=True)

    low_source_info = ensure_low_energy_sources(output_dir, skip_download=skip_download)
    archive, geant4_download = ensure_geant4_archive(
        output_dir, skip_download=skip_download, force_download=force_download
    )
    extraction = extract_geant4_members(archive, output_dir)
    low_metadata, curves = parse_low_energy_sources(output_dir)
    geant4_metadata, geant4_curves = parse_geant4_sources(output_dir)
    curves.update(geant4_curves)
    warpx_metadata = make_warpx_tables(
        output_dir,
        curves,
        grid_max_ev=grid_max_ev,
        grid_step_ev=grid_step_ev,
    )
    validation = validate_package(output_dir, curves, warpx_metadata)

    warpx_metadata["science_promotion_allowed"] = bool(
        validation["science_promotion_allowed"]
    )
    write_text(
        output_dir / "warpx_tables" / "metadata.json",
        json.dumps(warpx_metadata, indent=2) + "\n",
    )

    payload = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "package": "hybrid_lxcat_itikawa_geant4_livermore_eedl_n2_o2",
        "source_status": "local_downloaded_tables_ready",
        "science_promotion_allowed": bool(validation["science_promotion_allowed"]),
        "runtime_external_queries": False,
        "output_dir": str(output_dir.relative_to(ROOT)),
        "low_energy_sources": low_source_info,
        "geant4_g4emlow": {
            "version": G4EMLOW_VERSION,
            "download": geant4_download,
            "extraction": extraction,
            "parsed": geant4_metadata,
        },
        "parsed_low_energy": low_metadata,
        "warpx_tables": warpx_metadata,
        "validation": {
            "path": str(
                (output_dir / "validation" / "hybrid_cross_section_summary.json").relative_to(ROOT)
            ),
            "status": validation["status"],
            "science_promotion_allowed": validation["science_promotion_allowed"],
        },
        "citations": [
            "Geant4 G4EMLOW data library, G4EMLOW 8.6.1.",
            "S.T. Perkins et al., Tables and Graphs of Electron-Interaction Cross Sections from 10 eV to 100 GeV Derived from the LLNL Evaluated Electron Data Library (EEDL), UCRL-50400 Vol. 31 (1997).",
            "Itikawa database, www.lxcat.net, retrieved with local source package.",
            "Y. Itikawa, Cross Sections for Electron Collisions with Nitrogen Molecules, J. Phys. Chem. Ref. Data 35, 31 (2006), doi:10.1063/1.1937426.",
            "Y. Itikawa, Cross Sections for Electron Collisions with Oxygen Molecules, J. Phys. Chem. Ref. Data 38, 1 (2009), doi:10.1063/1.3025886.",
            "NIST SRD 107 Electron-Impact Cross Sections for Ionization and Excitation Database, BEB tables used only for validation.",
        ],
    }
    write_text(output_dir / "metadata.json", json.dumps(payload, indent=2) + "\n")
    return payload


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--skip-download", action="store_true")
    parser.add_argument("--force-download", action="store_true")
    parser.add_argument("--warpx-grid-max-eV", type=float, default=1.0e8)
    parser.add_argument("--warpx-grid-step-eV", type=float, default=100.0)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    payload = build_hybrid_package(
        args.output_dir,
        skip_download=args.skip_download,
        force_download=args.force_download,
        grid_max_ev=args.warpx_grid_max_eV,
        grid_step_ev=args.warpx_grid_step_eV,
    )
    print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()
