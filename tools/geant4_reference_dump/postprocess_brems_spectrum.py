#!/usr/bin/env python3
"""Bin the raw Geant4 bremsstrahlung emission dumps into per-energy kappa
histograms for the positron-brems upgrade (Part B).

Reads the per-(species, energy) raw dumps written by g4_brems_spectrum_dump
(columns: parent_energy_eV, photon_energy_eV), keeps emissions whose parent
energy is in the top window [WINDOW*E_nominal, E_nominal] (near mono-energetic),
forms kappa = k / parent_energy, and histograms kappa in 64 log-spaced bins over
[0.01, 1.0].  Each species' per-energy kappa histogram is normalised to a PDF in
d ln kappa; the offline generator forms the positron/electron SHAPE ratio
rho(E, kappa) from these (dwell-time and absolute-scale factors cancel in the
ratio, see the dump-tool header).

Outputs (copied into the table set's source_data/ with SHA pins):
  g4_brems_spectrum_air_electron.csv, g4_brems_spectrum_air_positron.csv
  columns: primary_energy_MeV, kappa_lo, kappa_hi, dN_dlnkappa_per_event, stat_rel_err
plus g4_brems_spectrum_air_metadata.json.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
from typing import Dict, List, Tuple

ENERGY_LADDER_MEV = [0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0]
KAPPA_MIN = 0.01
KAPPA_MAX = 1.0
N_BINS = 64
WINDOW = 0.5  # keep emissions with parent in [WINDOW*E, E] (matches --floor-frac 0.5)


def _fmt_tag(mev: float) -> str:
    # match run_brems_spectrum_dump.ps1's "0.0###" -> replace('.','p')
    s = f"{mev:.4f}".rstrip("0").rstrip(".")
    if "." not in s:
        s += ".0"
    return s.replace(".", "p")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_emissions(path: Path) -> Tuple[List[float], List[float]]:
    parents: List[float] = []
    photons: List[float] = []
    with path.open("r", newline="") as f:
        r = csv.DictReader(f)
        for row in r:
            parents.append(float(row["parent_energy_eV"]))
            photons.append(float(row["photon_energy_eV"]))
    return parents, photons


def histogram_species(indir: Path, species: str) -> Tuple[List[Dict[str, object]], Dict[str, object]]:
    edges = [KAPPA_MIN * (KAPPA_MAX / KAPPA_MIN) ** (i / N_BINS) for i in range(N_BINS + 1)]
    dlnk = math.log(KAPPA_MAX / KAPPA_MIN) / N_BINS
    rows: List[Dict[str, object]] = []
    per_energy_counts: Dict[str, int] = {}
    for mev in ENERGY_LADDER_MEV:
        tag = _fmt_tag(mev)
        path = indir / f"g4_brems_spectrum_{species}_{tag}MeV.csv"
        if not path.exists():
            per_energy_counts[f"{mev}"] = 0
            continue
        e_nom = mev * 1.0e6
        parents, photons = read_emissions(path)
        counts = [0 for _ in range(N_BINS)]
        used = 0
        for pe, k in zip(parents, photons):
            if pe < WINDOW * e_nom or pe > e_nom:
                continue
            kap = k / pe
            if kap < KAPPA_MIN or kap >= KAPPA_MAX:
                continue
            b = int(math.log(kap / KAPPA_MIN) / (math.log(KAPPA_MAX / KAPPA_MIN) / N_BINS))
            if 0 <= b < N_BINS:
                counts[b] += 1
                used += 1
        per_energy_counts[f"{mev}"] = used
        norm = used * dlnk if used > 0 else 1.0
        for b in range(N_BINS):
            c = counts[b]
            rows.append({
                "primary_energy_MeV": f"{mev:.6g}",
                "kappa_lo": f"{edges[b]:.6e}",
                "kappa_hi": f"{edges[b + 1]:.6e}",
                "dN_dlnkappa_per_event": f"{c / norm:.6e}",
                "stat_rel_err": f"{(1.0 / math.sqrt(c)) if c > 0 else 0.0:.6e}",
            })
    meta = {"species": species, "used_emissions_per_MeV": per_energy_counts,
            "window_fraction": WINDOW, "kappa_range": [KAPPA_MIN, KAPPA_MAX], "n_bins": N_BINS}
    return rows, meta


def write_csv(path: Path, rows: List[Dict[str, object]], fields: List[str]) -> None:
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        for row in rows:
            w.writerow(row)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--indir", default="F:/WarpX/tmp/scattering_validation")
    ap.add_argument("--outdir", default="F:/WarpX/rrea_transport_tables/source_data")
    args = ap.parse_args()
    indir = Path(args.indir)
    outdir = Path(args.outdir)
    fields = ["primary_energy_MeV", "kappa_lo", "kappa_hi", "dN_dlnkappa_per_event", "stat_rel_err"]
    metas = {}
    for species in ("electron", "positron"):
        rows, meta = histogram_species(indir, species)
        out = outdir / f"g4_brems_spectrum_air_{species}.csv"
        write_csv(out, rows, fields)
        meta["sha256"] = sha256_file(out)
        metas[species] = meta
        print(f"{species}: wrote {out.name} ({len(rows)} rows)  used={meta['used_emissions_per_MeV']}")
    metadata = {
        "campaign": "geant4_positron_brems_spectrum_2026_07",
        "description": "Geant4 10.7.4 G4EmStandardPhysics_option4 eBremSB per-energy photon-energy "
                       "spectra for e- and e+ in dry air; per-energy kappa=k/E histograms for the "
                       "positron/electron shape ratio (Part B of the GS + positron-brems upgrade).",
        "generator": "tools/geant4_reference_dump/g4_brems_spectrum_dump.cc + postprocess_brems_spectrum.py",
        "geant4_version": "10.7.4",
        "physics_list": "G4EmStandardPhysics_option4",
        "material": "G4_AIR (dense proxy 1 g/cm3, density-independent brems shape)",
        "energy_ladder_MeV": ENERGY_LADDER_MEV,
        "kappa_min": KAPPA_MIN, "kappa_max": KAPPA_MAX, "n_bins": N_BINS,
        "window_fraction": WINDOW,
        "species": metas,
    }
    with (outdir / "g4_brems_spectrum_air_metadata.json").open("w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(metadata, indent=2, sort_keys=True) + "\n")
    print("wrote g4_brems_spectrum_air_metadata.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
