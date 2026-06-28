"""Archive primary reference-source pages for Gourbin physics validation.

This script intentionally fetches small HTML/text pages only.  It does not
claim that ESTAR, XCOM, LXCat, or bremsstrahlung data tables have been ingested;
it creates a reproducible local ledger of the official sources needed for that
next step.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Any
from urllib.request import Request, urlopen


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT_DIR = ROOT / "data" / "gourbin_2024" / "reference_sources"


@dataclass(frozen=True)
class ReferenceSource:
    source_id: str
    name: str
    url: str
    purpose: str
    required_keywords: tuple[str, ...]
    extension: str = "html"


SOURCES = [
    ReferenceSource(
        source_id="nist_estar",
        name="NIST ESTAR",
        url="https://physics.nist.gov/PhysRefData/Star/Text/ESTAR.html",
        purpose="electron stopping powers, ranges, and radiation yields",
        required_keywords=("ESTAR", "stopping power", "electrons"),
    ),
    ReferenceSource(
        source_id="nist_estar_methods",
        name="NIST ESTAR method notes",
        url="https://physics.nist.gov/PhysRefData/Star/Text/method.html",
        purpose="ESTAR output definitions, stopping-medium assumptions, and method notes",
        required_keywords=("Collision stopping power", "CSDA", "Radiative stopping"),
    ),
    ReferenceSource(
        source_id="nist_xcom_landing",
        name="NIST XCOM landing page",
        url="https://www.nist.gov/pml/xcom-photon-cross-sections-database",
        purpose="XCOM database description and access metadata",
        required_keywords=("XCOM", "Photon Cross Sections", "attenuation"),
    ),
    ReferenceSource(
        source_id="nist_xcom_form",
        name="NIST XCOM material selection",
        url="https://physics.nist.gov/PhysRefData/Xcom/html/xcom1.html",
        purpose="XCOM element, compound, and mixture material-entry form",
        required_keywords=("Element", "Compound", "Mixture"),
    ),
    ReferenceSource(
        source_id="nist_xcom_intro",
        name="NIST XCOM introduction",
        url="https://physics.nist.gov/PhysRefData/Xcom/Text/intro.html",
        purpose="XCOM process coverage for scattering, absorption, and pair production",
        required_keywords=("Compton", "photoelectric", "pair production"),
    ),
    ReferenceSource(
        source_id="nist_star_references",
        name="NIST STAR references",
        url="https://physics.nist.gov/PhysRefData/Star/Text/ref.html",
        purpose="references for stopping powers and Seltzer-Berger bremsstrahlung",
        required_keywords=("Seltzer", "Berger", "bremsstrahlung"),
    ),
    ReferenceSource(
        source_id="lxcat_home",
        name="LXCat",
        url="https://nl.lxcat.net/home/",
        purpose="low-energy electron-neutral cross sections and swarm data catalog",
        required_keywords=("LXCat", "cross sections", "swarm"),
    ),
    ReferenceSource(
        source_id="phelps_dry_air_transport",
        name="Phelps dry-air electron transport table",
        url="https://nl.lxcat.net/notes/index.php?download=phelps6",
        purpose=(
            "independent low-energy dry-air electron drift velocity and "
            "transport coefficients bracketing the modeled reduced field"
        ),
        required_keywords=("AIR-ELECTRON", "dry air", "nua3"),
        extension="pdf",
    ),
]


def fetch_bytes(url: str, timeout_s: float) -> bytes:
    request = Request(
        url,
        headers={
            "User-Agent": "WarpX-Gourbin-2024-reference-archiver/1.0",
        },
    )
    with urlopen(request, timeout=timeout_s) as response:
        return response.read()


def keyword_hits(text: str, keywords: tuple[str, ...]) -> dict[str, bool]:
    text_lower = text.lower()
    return {keyword: keyword.lower() in text_lower for keyword in keywords}


def extract_pdf_text(path: Path) -> str:
    if shutil.which("pdftotext") is None:
        return ""
    completed = subprocess.run(
        ["pdftotext", str(path), "-"],
        check=False,
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
    )
    if completed.returncode != 0:
        return ""
    return completed.stdout


def archive_source(source: ReferenceSource, output_dir: Path, timeout_s: float) -> dict[str, Any]:
    local_path = output_dir / f"{source.source_id}.{source.extension}"
    text_local_path = output_dir / f"{source.source_id}.txt"
    try:
        raw = fetch_bytes(source.url, timeout_s)
        text = raw.decode("utf-8", errors="replace")
        if source.extension.lower() == "pdf":
            local_path.write_bytes(raw)
            extracted_text = extract_pdf_text(local_path)
            if extracted_text:
                text = extracted_text
                text_local_path.write_text(text, encoding="utf-8")
        else:
            local_path.write_text(text, encoding="utf-8")
        sha256 = hashlib.sha256(raw).hexdigest()
        hits = keyword_hits(text, source.required_keywords)
        status = "archived" if all(hits.values()) else "archived_keyword_check_failed"
        error = ""
    except Exception as exc:  # pragma: no cover - network/environment dependent
        text = ""
        sha256 = ""
        hits = {keyword: False for keyword in source.required_keywords}
        status = "fetch_failed"
        error = str(exc)

    return {
        "source_id": source.source_id,
        "name": source.name,
        "url": source.url,
        "purpose": source.purpose,
        "status": status,
        "local_path": str(local_path.relative_to(ROOT)) if local_path.exists() else "",
        "text_local_path": (
            str(text_local_path.relative_to(ROOT)) if text_local_path.exists() else ""
        ),
        "bytes": len(raw) if text else 0,
        "sha256": sha256,
        "required_keywords": list(source.required_keywords),
        "keyword_hits": hits,
        "error": error,
    }


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "source_id",
                "name",
                "url",
                "purpose",
                "status",
                "local_path",
                "bytes",
                "sha256",
                "error",
            ],
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({key: row[key] for key in writer.fieldnames})


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--timeout-s", type=float, default=30.0)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    rows = [archive_source(source, args.output_dir, args.timeout_s) for source in SOURCES]
    manifest = {
        "description": "Archived official reference-source pages for Gourbin 2024 physics validation.",
        "status": "source_pages_only_not_numeric_tables",
        "source_count": len(rows),
        "archived_count": sum(1 for row in rows if row["status"] == "archived"),
        "sources": rows,
    }
    (args.output_dir / "reference_source_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n",
        encoding="utf-8",
    )
    write_csv(args.output_dir / "reference_source_manifest.csv", rows)

    print(
        "Archived Gourbin reference source pages; "
        f"archived={manifest['archived_count']} total={manifest['source_count']}"
    )


if __name__ == "__main__":
    main()
