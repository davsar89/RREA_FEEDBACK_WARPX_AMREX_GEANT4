"""Fetch and package source candidates for N2/O2 electron cross sections.

This script is intentionally conservative. It retrieves source tables that are
useful for replacing the current placeholder N2/O2 MCC plumbing data, but it
does not overwrite the tables used by the existing WarpX runner.

Sources:
* LXCat Itikawa database: N2/O2 momentum-transfer and total ionization data.
* NIST SRD 107 BEB: N2/O2 total electron-impact ionization tables.

The generated WarpX-format preview tables are equally spaced, but they are
flagged as not final-science data because the selected Itikawa elastic
momentum-transfer tables stop at 100 eV and the default NIST BEB table stops at
5 keV. MeV RREA runs need a separate high-energy transport treatment.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import time
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterable

import numpy as np
import requests


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT_DIR = (
    ROOT / "data" / "gourbin_2024" / "mcc_n2_o2_cross_sections_source_candidates"
)
LXCAT_BASE_URL = "https://nl.lxcat.net"
LXCAT_SELECTED_PROCESS_IDS = {
    "n2_elastic_momentum_transfer": "2127",
    "n2_total_ionization": "2143",
    "o2_elastic_momentum_transfer": "2150",
    "o2_total_ionization": "2146",
}
LXCAT_SELECTED_SPECIES_IDS = {
    "N2": "10",
    "O2": "46",
}
LXCAT_SELECTED_GROUP_IDS = {
    "elastic": "2",
    "ionization": "5",
}
NIST_BEB_URLS = {
    "N2": "https://physics.nist.gov/cgi-bin/Ionization/bebcsdwnload_ascii?N2",
    "O2": "https://physics.nist.gov/cgi-bin/Ionization/bebcsdwnload_ascii?O2",
}
ANGSTROM2_TO_M2 = 1.0e-20


@dataclass
class CrossSectionBlock:
    key: str
    collision_type: str
    target: str
    parameter: float
    comment: str
    updated: str
    energy_ev: np.ndarray
    sigma_m2: np.ndarray


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def write_bytes(path: Path, data: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)


def write_two_column(path: Path, energy_ev: np.ndarray, sigma_m2: np.ndarray) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savetxt(path, np.column_stack([energy_ev, sigma_m2]), fmt=["%.17e", "%.8e"])


def write_csv(path: Path, rows: Iterable[tuple[float, float]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["energy_eV", "cross_section_m2"])
        writer.writerows(rows)


def session() -> requests.Session:
    sess = requests.Session()
    sess.headers.update(
        {
            "User-Agent": (
                "Mozilla/5.0 (research cross-section retrieval; "
                "local WarpX RREA workflow)"
            )
        }
    )
    return sess


def post_form(
    sess: requests.Session,
    path: str,
    data: dict[str, str] | list[tuple[str, str]],
) -> requests.Response:
    response = sess.post(
        f"{LXCAT_BASE_URL}{path}", data=data, timeout=30, allow_redirects=True
    )
    response.raise_for_status()
    return response


def fetch_lxcat_itikawa_selected(raw_dir: Path) -> dict[str, object]:
    sess = session()
    response = sess.get(f"{LXCAT_BASE_URL}/data/set_type.php", timeout=30)
    response.raise_for_status()

    post_form(sess, "/data/set_type.php", {"type": "cs", "spec[]": "elec"})
    post_form(sess, "/data/set_databases.php", {"db[]": "13"})
    post_form(
        sess,
        "/data/set_specB.php",
        [("spec[]", value) for value in LXCAT_SELECTED_SPECIES_IDS.values()],
    )
    post_form(
        sess,
        "/data/set_groups.php",
        [("gr[]", value) for value in LXCAT_SELECTED_GROUP_IDS.values()],
    )

    process_data = [
        ("proc[]", value) for value in LXCAT_SELECTED_PROCESS_IDS.values()
    ]
    response = post_form(sess, "/data/set_processes.php", process_data)
    match = re.search(r'href="([^"]*how_reference\.php\?ref1=[^"]+)"', response.text)
    if match:
        ack_url = match.group(1)
        if ack_url.startswith("/"):
            ack_url = f"{LXCAT_BASE_URL}{ack_url}"
        response = sess.get(ack_url, timeout=30, allow_redirects=True)
        response.raise_for_status()

    response = post_form(sess, "/data/set_processes.php", process_data)
    output_url = response.url
    for _ in range(15):
        time.sleep(1)
        response = sess.get(output_url, timeout=30, allow_redirects=True)
        response.raise_for_status()
        if "/cache/" in response.url and "output" in response.text.lower():
            break
    else:
        raise RuntimeError("LXCat output job did not finish within 15 seconds")

    cache_url = response.url.rstrip("/")
    downloads = {
        "txt": ("lxcat_itikawa_selected_cross_section.txt", "Cross%20section.txt"),
        "xml": ("lxcat_itikawa_selected_cross_section.xml", "Cross%20section.xml"),
        "zip": ("lxcat_itikawa_selected_download.zip", "Download.zip"),
    }
    files: dict[str, dict[str, object]] = {}
    for kind, (filename, remote_name) in downloads.items():
        item = sess.get(f"{cache_url}/{remote_name}", timeout=30)
        item.raise_for_status()
        target = raw_dir / filename
        write_bytes(target, item.content)
        files[kind] = {
            "path": str(target.relative_to(ROOT)),
            "url": f"{cache_url}/{remote_name}",
            "bytes": len(item.content),
            "sha256": sha256_bytes(item.content),
        }
    return {
        "cache_url": cache_url,
        "files": files,
        "selected_process_ids": LXCAT_SELECTED_PROCESS_IDS,
    }


def parse_lxcat_blocks(text: str) -> list[CrossSectionBlock]:
    lines = text.replace("\r\n", "\n").replace("\r", "\n").split("\n")
    blocks: list[CrossSectionBlock] = []
    i = 0
    while i < len(lines):
        collision_type = lines[i].strip()
        if collision_type not in {"ELASTIC", "IONIZATION"}:
            i += 1
            continue

        target = lines[i + 1].strip()
        parameter = float(lines[i + 2].strip())
        meta: dict[str, str] = {}
        j = i + 3
        while j < len(lines) and not lines[j].startswith("-----------------------------"):
            if ":" in lines[j]:
                name, value = lines[j].split(":", 1)
                meta[name.strip().lower()] = value.strip()
            j += 1
        j += 1

        rows: list[tuple[float, float]] = []
        while j < len(lines) and not lines[j].startswith("-----------------------------"):
            parts = lines[j].split()
            if len(parts) >= 2:
                rows.append((float(parts[0]), float(parts[1])))
            j += 1

        energy_ev = np.array([row[0] for row in rows], dtype=float)
        sigma_m2 = np.array([row[1] for row in rows], dtype=float)
        key = classify_lxcat_block(collision_type, target, meta.get("comment", ""))
        blocks.append(
            CrossSectionBlock(
                key=key,
                collision_type=collision_type,
                target=target,
                parameter=parameter,
                comment=meta.get("comment", ""),
                updated=meta.get("updated", ""),
                energy_ev=energy_ev,
                sigma_m2=sigma_m2,
            )
        )
        i = j + 1
    return blocks


def classify_lxcat_block(collision_type: str, target: str, comment: str) -> str:
    if collision_type == "ELASTIC" and target == "N2":
        return "n2_elastic_momentum_transfer"
    if collision_type == "IONIZATION" and target.startswith("N2"):
        return "n2_total_ionization"
    if collision_type == "ELASTIC" and target == "O2":
        return "o2_elastic_momentum_transfer"
    if collision_type == "IONIZATION" and target.startswith("O2"):
        return "o2_total_ionization"
    normalized = re.sub(r"[^a-z0-9]+", "_", f"{collision_type}_{target}_{comment}".lower())
    return normalized.strip("_")


def parse_nist_beb_ascii(text: str) -> tuple[np.ndarray, np.ndarray]:
    rows: list[tuple[float, float]] = []
    for line in text.splitlines():
        parts = line.split()
        if len(parts) != 2:
            continue
        try:
            energy_ev = float(parts[0])
            sigma_a2 = float(parts[1])
        except ValueError:
            continue
        rows.append((energy_ev, sigma_a2 * ANGSTROM2_TO_M2))
    if not rows:
        raise ValueError("No numeric NIST BEB rows found")
    return (
        np.array([row[0] for row in rows], dtype=float),
        np.array([row[1] for row in rows], dtype=float),
    )


def fetch_nist_beb(raw_dir: Path) -> dict[str, object]:
    sess = session()
    files: dict[str, dict[str, object]] = {}
    parsed: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for species, url in NIST_BEB_URLS.items():
        response = sess.get(url, timeout=30)
        response.raise_for_status()
        data = response.content
        target = raw_dir / f"nist_beb_{species}_ionization_ascii.txt"
        write_bytes(target, data)
        files[species] = {
            "path": str(target.relative_to(ROOT)),
            "url": url,
            "bytes": len(data),
            "sha256": sha256_bytes(data),
        }
        parsed[species] = parse_nist_beb_ascii(data.decode("utf-8", errors="replace"))
    return {"files": files, "parsed": parsed}


def interpolate_with_policy(
    source_energy_ev: np.ndarray,
    source_sigma_m2: np.ndarray,
    grid_ev: np.ndarray,
    *,
    below: str,
    above: str,
) -> np.ndarray:
    left = 0.0 if below == "zero" else float(source_sigma_m2[0])
    right = 0.0 if above == "zero" else float(source_sigma_m2[-1])
    return np.interp(grid_ev, source_energy_ev, source_sigma_m2, left=left, right=right)


def make_warpx_preview_tables(
    preview_dir: Path,
    lxcat_blocks: dict[str, CrossSectionBlock],
    nist_beb: dict[str, tuple[np.ndarray, np.ndarray]],
    *,
    grid_max_ev: float,
    grid_step_ev: float,
) -> dict[str, object]:
    grid_ev = np.arange(0.0, grid_max_ev + 0.5 * grid_step_ev, grid_step_ev)
    preview_dir.mkdir(parents=True, exist_ok=True)

    n2_elastic = interpolate_with_policy(
        lxcat_blocks["n2_elastic_momentum_transfer"].energy_ev,
        lxcat_blocks["n2_elastic_momentum_transfer"].sigma_m2,
        grid_ev,
        below="hold",
        above="hold",
    )
    o2_elastic = interpolate_with_policy(
        lxcat_blocks["o2_elastic_momentum_transfer"].energy_ev,
        lxcat_blocks["o2_elastic_momentum_transfer"].sigma_m2,
        grid_ev,
        below="hold",
        above="hold",
    )

    n2_ion_lx = lxcat_blocks["n2_total_ionization"]
    o2_ion_lx = lxcat_blocks["o2_total_ionization"]
    n2_beb_energy, n2_beb_sigma = nist_beb["N2"]
    o2_beb_energy, o2_beb_sigma = nist_beb["O2"]

    n2_ionization = interpolate_with_policy(
        n2_ion_lx.energy_ev,
        n2_ion_lx.sigma_m2,
        grid_ev,
        below="zero",
        above="hold",
    )
    o2_ionization = interpolate_with_policy(
        o2_ion_lx.energy_ev,
        o2_ion_lx.sigma_m2,
        grid_ev,
        below="zero",
        above="hold",
    )
    n2_ionization[grid_ev > n2_ion_lx.energy_ev[-1]] = interpolate_with_policy(
        n2_beb_energy,
        n2_beb_sigma,
        grid_ev[grid_ev > n2_ion_lx.energy_ev[-1]],
        below="zero",
        above="hold",
    )
    o2_ionization[grid_ev > o2_ion_lx.energy_ev[-1]] = interpolate_with_policy(
        o2_beb_energy,
        o2_beb_sigma,
        grid_ev[grid_ev > o2_ion_lx.energy_ev[-1]],
        below="zero",
        above="hold",
    )

    outputs = {
        "e_N2_elastic.dat": n2_elastic,
        "e_N2_ionization.dat": n2_ionization,
        "e_O2_elastic.dat": o2_elastic,
        "e_O2_ionization.dat": o2_ionization,
    }
    for filename, sigma in outputs.items():
        write_two_column(preview_dir / filename, grid_ev, sigma)

    metadata = {
        "format": "two columns: energy_eV, cross_section_m2",
        "provenance_kind": "lxcat_itikawa_plus_nist_beb_preview_not_final",
        "science_promotion_allowed": False,
        "reason_not_final": (
            "Itikawa momentum-transfer elastic tables selected here stop at "
            "100 eV, the NIST BEB default ASCII tables stop at 5 keV, and "
            "NIST warns its nonrelativistic BEB web model should not be used "
            "above 10 keV. MeV RREA runs need a high-energy transport model."
        ),
        "energy_min_eV": float(grid_ev[0]),
        "energy_max_eV": float(grid_ev[-1]),
        "energy_step_eV": float(grid_step_ev),
        "n_points": int(grid_ev.size),
        "elastic_policy": (
            "Interpolated Itikawa momentum-transfer data; held last value "
            "above 100 eV only so the preview is syntactically usable."
        ),
        "ionization_policy": (
            "Interpolated Itikawa total ionization through the source-table "
            "maximum, then used NIST BEB through the preview-grid maximum."
        ),
        "tables": list(outputs),
    }
    write_text(preview_dir / "metadata.json", json.dumps(metadata, indent=2) + "\n")
    return metadata


def write_parsed_source_tables(
    parsed_dir: Path,
    lxcat_blocks: dict[str, CrossSectionBlock],
    nist_beb: dict[str, tuple[np.ndarray, np.ndarray]],
) -> dict[str, object]:
    parsed_dir.mkdir(parents=True, exist_ok=True)
    lxcat_files: dict[str, dict[str, object]] = {}
    for key, block in lxcat_blocks.items():
        path = parsed_dir / f"{key}.csv"
        rows = zip(block.energy_ev.tolist(), block.sigma_m2.tolist())
        write_csv(path, rows)
        lxcat_files[key] = {
            "path": str(path.relative_to(ROOT)),
            "rows": int(block.energy_ev.size),
            "energy_min_eV": float(block.energy_ev[0]),
            "energy_max_eV": float(block.energy_ev[-1]),
            "sigma_min_m2": float(np.min(block.sigma_m2)),
            "sigma_max_m2": float(np.max(block.sigma_m2)),
            "comment": block.comment,
            "updated": block.updated,
        }

    nist_files: dict[str, dict[str, object]] = {}
    for species, (energy, sigma) in nist_beb.items():
        key = f"nist_beb_{species}_total_ionization"
        path = parsed_dir / f"{key}.csv"
        write_csv(path, zip(energy.tolist(), sigma.tolist()))
        nist_files[key] = {
            "path": str(path.relative_to(ROOT)),
            "rows": int(energy.size),
            "energy_min_eV": float(energy[0]),
            "energy_max_eV": float(energy[-1]),
            "sigma_min_m2": float(np.min(sigma)),
            "sigma_max_m2": float(np.max(sigma)),
            "source_units": "NIST ASCII gives Angstrom^2; converted to m^2",
        }
    return {"lxcat": lxcat_files, "nist_beb": nist_files}


def build_package(
    output_dir: Path,
    *,
    skip_download: bool,
    grid_max_ev: float,
    grid_step_ev: float,
) -> dict[str, object]:
    raw_lxcat_dir = output_dir / "raw_lxcat_itikawa"
    raw_nist_dir = output_dir / "raw_nist_beb"
    parsed_dir = output_dir / "parsed_source_tables"
    preview_dir = output_dir / "warpx_preview_not_final"

    if skip_download:
        lxcat_txt = raw_lxcat_dir / "lxcat_itikawa_selected_cross_section.txt"
        if not lxcat_txt.exists():
            raise FileNotFoundError(f"Missing existing LXCat text file: {lxcat_txt}")
        lxcat_file_names = {
            "txt": "lxcat_itikawa_selected_cross_section.txt",
            "xml": "lxcat_itikawa_selected_cross_section.xml",
            "zip": "lxcat_itikawa_selected_download.zip",
        }
        lxcat_files = {}
        for kind, filename in lxcat_file_names.items():
            path = raw_lxcat_dir / filename
            if path.exists():
                data = path.read_bytes()
                lxcat_files[kind] = {
                    "path": str(path.relative_to(ROOT)),
                    "bytes": len(data),
                    "sha256": sha256_bytes(data),
                }
        lxcat_info = {
            "files": lxcat_files,
            "selected_process_ids": LXCAT_SELECTED_PROCESS_IDS,
        }
        nist_info = {"files": {}, "parsed": {}}
        for species in ("N2", "O2"):
            path = raw_nist_dir / f"nist_beb_{species}_ionization_ascii.txt"
            if not path.exists():
                raise FileNotFoundError(f"Missing existing NIST text file: {path}")
            text = path.read_text(encoding="utf-8")
            nist_info["files"][species] = {
                "path": str(path.relative_to(ROOT)),
                "url": NIST_BEB_URLS[species],
                "bytes": len(path.read_bytes()),
                "sha256": sha256_bytes(path.read_bytes()),
            }
            nist_info["parsed"][species] = parse_nist_beb_ascii(text)
    else:
        lxcat_info = fetch_lxcat_itikawa_selected(raw_lxcat_dir)
        nist_info = fetch_nist_beb(raw_nist_dir)

    lxcat_text_path = raw_lxcat_dir / "lxcat_itikawa_selected_cross_section.txt"
    blocks = parse_lxcat_blocks(lxcat_text_path.read_text(encoding="utf-8"))
    block_map = {block.key: block for block in blocks}
    required = set(LXCAT_SELECTED_PROCESS_IDS)
    missing = sorted(required.difference(block_map))
    if missing:
        raise RuntimeError(f"Missing required LXCat blocks after parse: {missing}")

    parsed_tables = write_parsed_source_tables(
        parsed_dir, block_map, nist_info["parsed"]
    )
    preview_metadata = make_warpx_preview_tables(
        preview_dir,
        block_map,
        nist_info["parsed"],
        grid_max_ev=grid_max_ev,
        grid_step_ev=grid_step_ev,
    )

    generated_at = datetime.now(timezone.utc).isoformat()
    package_metadata = {
        "generated_at_utc": generated_at,
        "purpose": (
            "Auditable N2/O2 cross-section source package for replacing "
            "placeholder MCC plumbing tables after physics review."
        ),
        "source_status": "source_candidates_retrieved_not_installed",
        "current_runner_tables_overwritten": False,
        "recommended_primary_low_energy_source": (
            "LXCat Itikawa momentum-transfer and total ionization tables"
        ),
        "recommended_ionization_companion": (
            "NIST SRD 107 BEB total ionization for comparison and bridge "
            "through the NIST default 5 keV table range"
        ),
        "science_promotion_allowed": False,
        "blocking_caveat": (
            "This package does not solve MeV RREA electron-neutral collision "
            "physics. It supplies accurate low-energy molecular source data "
            "and a preview converter only."
        ),
        "lxcat": lxcat_info,
        "nist_beb": {
            "files": nist_info["files"],
            "unit_conversion": "1 Angstrom^2 = 1e-20 m^2",
        },
        "parsed_tables": parsed_tables,
        "warpx_preview_not_final": preview_metadata,
        "citations": [
            "Itikawa database, www.lxcat.net, retrieved on package generation date.",
            "Y. Itikawa, Cross Sections for Electron Collisions with Nitrogen Molecules, J. Phys. Chem. Ref. Data 35, 31 (2006), doi:10.1063/1.1937426.",
            "Y. Itikawa, Cross Sections for Electron Collisions with Oxygen Molecules, J. Phys. Chem. Ref. Data 38, 1 (2009), doi:10.1063/1.3025886.",
            "NIST Standard Reference Database 107, Electron-Impact Cross Sections for Ionization and Excitation Database.",
        ],
        "next_steps": [
            "Use parsed Itikawa raw tables to validate the low-energy MCC channels.",
            "Do not run MeV RREA with the preview tables as final evidence.",
            "Add a high-energy electron transport model, likely ESTAR stopping with ion-pair production bookkeeping or a validated relativistic BEB/MRBEB extension.",
            "Only then wire the reviewed tables into gourbin_n2_o2_mcc_common.py.",
        ],
    }
    write_text(output_dir / "metadata.json", json.dumps(package_metadata, indent=2) + "\n")
    return package_metadata


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument(
        "--skip-download",
        action="store_true",
        help="Rebuild parsed/preview tables from existing raw downloads.",
    )
    parser.add_argument("--warpx-preview-grid-max-eV", type=float, default=5000.0)
    parser.add_argument("--warpx-preview-step-eV", type=float, default=1.0)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    metadata = build_package(
        args.output_dir,
        skip_download=args.skip_download,
        grid_max_ev=args.warpx_preview_grid_max_eV,
        grid_step_ev=args.warpx_preview_step_eV,
    )
    print(json.dumps(metadata, indent=2))


if __name__ == "__main__":
    main()
