"""Fetch official NIST ESTAR and XCOM numeric tables for dry air.

The outputs are local reference tables for validation.  They do not by
themselves make the local collision model research-grade; downstream tests must
compare model behavior against these tables.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import html
import json
import re
from dataclasses import dataclass
from html.parser import HTMLParser
from pathlib import Path
from typing import Any
from urllib.parse import urlencode
from urllib.request import Request, urlopen


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT_DIR = ROOT / "data" / "gourbin_2024" / "reference_tables"
USER_AGENT = "WarpX-Gourbin-2024-reference-tables/1.0"

ESTAR_TABLE_URL = "https://physics.nist.gov/cgi-bin/Star/e_table-t.pl"
ESTAR_COMPOSITION_URL = "https://physics.nist.gov/cgi-bin/Star/compos.pl?text104"
XCOM_MIXTURE_URL = "https://physics.nist.gov/cgi-bin/Xcom/xcom3_3"

AIR_MATNO = "104"
AIR_FORMULA = "C 0.000124\nN 0.755267\nO 0.231781\nAr 0.012827"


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


class HtmlTableParser(HTMLParser):
    """Small table-cell parser for the NIST XCOM HTML output."""

    def __init__(self) -> None:
        super().__init__(convert_charrefs=True)
        self.rows: list[list[str]] = []
        self._in_row = False
        self._in_cell = False
        self._row: list[str] = []
        self._cell_parts: list[str] = []

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        if tag.lower() == "tr":
            self._in_row = True
            self._row = []
        elif self._in_row and tag.lower() == "td":
            self._in_cell = True
            self._cell_parts = []

    def handle_data(self, data: str) -> None:
        if self._in_cell:
            self._cell_parts.append(data)

    def handle_endtag(self, tag: str) -> None:
        tag = tag.lower()
        if self._in_cell and tag == "td":
            text = " ".join("".join(self._cell_parts).split())
            text = text.replace("\xa0", " ")
            self._row.append(text)
            self._in_cell = False
            self._cell_parts = []
        elif self._in_row and tag == "tr":
            if self._row:
                self.rows.append(self._row)
            self._in_row = False
            self._row = []


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--timeout-s", type=float, default=30.0)
    return parser.parse_args()


def workspace_path(path: Path) -> str:
    return str(path.resolve().relative_to(ROOT))


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def fetch_text(url: str, timeout_s: float, data: dict[str, str] | None = None) -> str:
    encoded = urlencode(data).encode("ascii") if data else None
    request = Request(url, data=encoded, headers={"User-Agent": USER_AGENT})
    with urlopen(request, timeout=timeout_s) as response:
        raw = response.read()
    return raw.decode("utf-8", errors="replace")


def write_csv(path: Path, rows: list[dict[str, Any]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def write_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


def parse_float(text: str) -> float:
    return float(text.replace(" ", ""))


def parse_estar_table(raw_html: str) -> list[dict[str, float]]:
    text = html.unescape(re.sub(r"<br\s*/?>", "\n", raw_html, flags=re.IGNORECASE))
    text = re.sub(r"<[^>]+>", "", text)
    rows: list[dict[str, float]] = []
    pattern = re.compile(
        r"^\s*"
        r"([0-9.]+E[+-]\d+)\s+"
        r"([0-9.]+E[+-]\d+)\s+"
        r"([0-9.]+E[+-]\d+)\s+"
        r"([0-9.]+E[+-]\d+)\s+"
        r"([0-9.]+E[+-]\d+)\s+"
        r"([0-9.]+E[+-]\d+)\s+"
        r"([0-9.]+E[+-]\d+)\s*$"
    )
    for line in text.splitlines():
        match = pattern.match(line)
        if not match:
            continue
        values = [float(item) for item in match.groups()]
        rows.append(
            {
                "kinetic_energy_MeV": values[0],
                "collision_stopping_power_MeV_cm2_g": values[1],
                "radiative_stopping_power_MeV_cm2_g": values[2],
                "total_stopping_power_MeV_cm2_g": values[3],
                "csda_range_g_cm2": values[4],
                "radiation_yield": values[5],
                "density_effect_delta": values[6],
            }
        )
    return rows


def parse_estar_composition(raw_html: str) -> tuple[dict[str, float], list[dict[str, float]]]:
    text = html.unescape(re.sub(r"<[^>]+>", "", raw_html))
    density_match = re.search(r"Density\s*\(g/cm3\)\s*=\s*([0-9.]+E[+-]\d+)", text)
    excitation_match = re.search(
        r"Mean Excitation Energy\s*\(eV\)\s*=\s*([0-9.]+)", text
    )
    metadata = {
        "density_g_cm3": float(density_match.group(1)) if density_match else float("nan"),
        "mean_excitation_energy_eV": (
            float(excitation_match.group(1)) if excitation_match else float("nan")
        ),
    }

    composition: list[dict[str, float]] = []
    for match in re.finditer(r"^\s*(\d+)\s+([0-9.]+)\s*$", text, flags=re.MULTILINE):
        composition.append(
            {
                "atomic_number": int(match.group(1)),
                "weight_fraction": float(match.group(2)),
            }
        )
    return metadata, composition


def parse_xcom_table(raw_html: str) -> list[dict[str, Any]]:
    parser = HtmlTableParser()
    parser.feed(raw_html)
    rows: list[dict[str, Any]] = []
    for cells in parser.rows:
        if len(cells) != 9:
            continue
        try:
            photon_energy = parse_float(cells[1])
        except ValueError:
            continue
        rows.append(
            {
                "edge": cells[0],
                "photon_energy_MeV": photon_energy,
                "coherent_scattering_cm2_g": parse_float(cells[2]),
                "incoherent_scattering_cm2_g": parse_float(cells[3]),
                "photoelectric_absorption_cm2_g": parse_float(cells[4]),
                "pair_production_nuclear_cm2_g": parse_float(cells[5]),
                "pair_production_electron_cm2_g": parse_float(cells[6]),
                "total_attenuation_with_coherent_cm2_g": parse_float(cells[7]),
                "total_attenuation_without_coherent_cm2_g": parse_float(cells[8]),
            }
        )
    return rows


def fetch_estar(args: argparse.Namespace) -> tuple[list[TableOutput], dict[str, Any]]:
    table_raw = fetch_text(
        ESTAR_TABLE_URL,
        args.timeout_s,
        data={"matno": AIR_MATNO, "ShowDefault": "on"},
    )
    composition_raw = fetch_text(ESTAR_COMPOSITION_URL, args.timeout_s)

    table_raw_path = args.output_dir / "nist_estar_air_raw.html"
    composition_raw_path = args.output_dir / "nist_estar_air_composition_raw.html"
    table_raw_path.write_text(table_raw, encoding="utf-8")
    composition_raw_path.write_text(composition_raw, encoding="utf-8")

    table_rows = parse_estar_table(table_raw)
    composition_metadata, composition_rows = parse_estar_composition(composition_raw)

    table_path = args.output_dir / "nist_estar_air.csv"
    composition_path = args.output_dir / "nist_estar_air_composition.csv"
    table_fields = [
        "kinetic_energy_MeV",
        "collision_stopping_power_MeV_cm2_g",
        "radiative_stopping_power_MeV_cm2_g",
        "total_stopping_power_MeV_cm2_g",
        "csda_range_g_cm2",
        "radiation_yield",
        "density_effect_delta",
    ]
    composition_fields = ["atomic_number", "weight_fraction"]
    write_csv(table_path, table_rows, table_fields)
    write_csv(composition_path, composition_rows, composition_fields)

    metadata = {
        "material": "AIR, DRY (NEAR SEA LEVEL)",
        "matno": AIR_MATNO,
        "table_source_url": ESTAR_TABLE_URL,
        "composition_source_url": ESTAR_COMPOSITION_URL,
        "table_rows": len(table_rows),
        "composition_rows": len(composition_rows),
        "density_g_cm3": composition_metadata["density_g_cm3"],
        "mean_excitation_energy_eV": composition_metadata["mean_excitation_energy_eV"],
        "weight_fraction_sum": sum(row["weight_fraction"] for row in composition_rows),
        "table_sha256": sha256_text(table_raw),
        "composition_sha256": sha256_text(composition_raw),
    }
    write_json(args.output_dir / "nist_estar_air_metadata.json", metadata)

    outputs = [
        TableOutput(
            table_id="nist_estar_air",
            name="NIST ESTAR dry-air electron stopping table",
            status="parsed" if len(table_rows) >= 70 else "parsed_too_few_rows",
            source_url=ESTAR_TABLE_URL,
            local_path=workspace_path(table_path),
            raw_local_path=workspace_path(table_raw_path),
            rows=len(table_rows),
            sha256=metadata["table_sha256"],
            detail="Electron stopping powers, CSDA ranges, radiation yields, and density effect.",
        ),
        TableOutput(
            table_id="nist_estar_air_composition",
            name="NIST ESTAR dry-air composition",
            status=(
                "parsed"
                if len(composition_rows) == 4
                and abs(metadata["weight_fraction_sum"] - 1.0) < 1.0e-5
                else "parsed_failed_sanity"
            ),
            source_url=ESTAR_COMPOSITION_URL,
            local_path=workspace_path(composition_path),
            raw_local_path=workspace_path(composition_raw_path),
            rows=len(composition_rows),
            sha256=metadata["composition_sha256"],
            detail="Dry-air density, mean excitation energy, and elemental weight fractions.",
        ),
    ]
    return outputs, metadata


def fetch_xcom(args: argparse.Namespace) -> tuple[TableOutput, dict[str, Any]]:
    fields = {
        "Formulae": AIR_FORMULA,
        "Name": "AirDry",
        "Graph0": "on",
        "Output": "on",
        "WindowXmin": "0.001",
        "WindowXmax": "100000",
        "NumAdd": "1",
        "ResizeFlag": "on",
    }
    raw_html = fetch_text(XCOM_MIXTURE_URL, args.timeout_s, data=fields)
    raw_path = args.output_dir / "nist_xcom_air_raw.html"
    raw_path.write_text(raw_html, encoding="utf-8")

    rows = parse_xcom_table(raw_html)
    table_path = args.output_dir / "nist_xcom_air.csv"
    fields_out = [
        "edge",
        "photon_energy_MeV",
        "coherent_scattering_cm2_g",
        "incoherent_scattering_cm2_g",
        "photoelectric_absorption_cm2_g",
        "pair_production_nuclear_cm2_g",
        "pair_production_electron_cm2_g",
        "total_attenuation_with_coherent_cm2_g",
        "total_attenuation_without_coherent_cm2_g",
    ]
    write_csv(table_path, rows, fields_out)

    metadata = {
        "material": "AirDry",
        "formula_weight_fractions": AIR_FORMULA.splitlines(),
        "source_url": XCOM_MIXTURE_URL,
        "rows": len(rows),
        "sha256": sha256_text(raw_html),
        "energy_min_MeV": min(row["photon_energy_MeV"] for row in rows) if rows else None,
        "energy_max_MeV": max(row["photon_energy_MeV"] for row in rows) if rows else None,
    }
    write_json(args.output_dir / "nist_xcom_air_metadata.json", metadata)

    return (
        TableOutput(
            table_id="nist_xcom_air",
            name="NIST XCOM dry-air photon attenuation table",
            status="parsed" if len(rows) >= 70 else "parsed_too_few_rows",
            source_url=XCOM_MIXTURE_URL,
            local_path=workspace_path(table_path),
            raw_local_path=workspace_path(raw_path),
            rows=len(rows),
            sha256=metadata["sha256"],
            detail="Photon scattering, photoelectric, pair-production, and attenuation coefficients.",
        ),
        metadata,
    )


def write_manifest(args: argparse.Namespace, outputs: list[TableOutput]) -> None:
    rows = [output.__dict__ for output in outputs]
    nist_table_ids = {row["table_id"] for row in rows}
    manifest_path = args.output_dir / "reference_table_manifest.json"
    if manifest_path.exists():
        try:
            existing = json.loads(manifest_path.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            existing = {}
        for row in existing.get("tables", []):
            table_id = row.get("table_id")
            if table_id and table_id not in nist_table_ids:
                rows.append(
                    {
                        "table_id": table_id,
                        "name": row.get("name", ""),
                        "status": row.get("status", ""),
                        "source_url": row.get("source_url", ""),
                        "local_path": row.get("local_path", ""),
                        "raw_local_path": row.get("raw_local_path", ""),
                        "rows": row.get("rows", 0),
                        "sha256": row.get("sha256", ""),
                        "detail": row.get("detail", ""),
                    }
                )
    manifest = {
        "description": "Numeric dry-air reference tables for Gourbin 2024 validation.",
        "status": "parsed_numeric_tables",
        "table_count": len(rows),
        "parsed_count": sum(1 for row in rows if row["status"] == "parsed"),
        "tables": rows,
    }
    write_json(args.output_dir / "reference_table_manifest.json", manifest)
    write_csv(
        args.output_dir / "reference_table_manifest.csv",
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

    outputs, _estar_metadata = fetch_estar(args)
    xcom_output, _xcom_metadata = fetch_xcom(args)
    outputs.append(xcom_output)
    write_manifest(args, outputs)

    parsed_count = sum(1 for output in outputs if output.status == "parsed")
    print(
        "Fetched NIST reference tables; "
        f"parsed={parsed_count} total={len(outputs)} "
        f"rows={sum(output.rows for output in outputs)}"
    )


if __name__ == "__main__":
    main()
