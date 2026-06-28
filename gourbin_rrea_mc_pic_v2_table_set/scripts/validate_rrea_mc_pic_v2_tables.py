#!/usr/bin/env python3
from __future__ import annotations
import csv, hashlib, json, math, sys
from pathlib import Path

REQUIRED = {
    "electron_collision_loss_air",
    "electron_effective_drag_air",
    "electron_ion_pair_mfp_air",
    "electron_hard_moller_mfp_air",
    "electron_elastic_transport_mfp_air",
    "electron_multiple_scattering_air",
    "electron_moller_secondary_cdf_air",
    "electron_runaway_threshold_air",
}

def sha256_file(path: Path) -> str:
    h=hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024*1024), b""):
            h.update(chunk)
    return h.hexdigest()

def die(msg: str) -> None:
    raise SystemExit(f"ERROR: {msg}")

def positive_float(value: str, label: str) -> float:
    try:
        x=float(value)
    except Exception:
        die(f"{label} not numeric: {value}")
    if not math.isfinite(x) or x <= 0:
        die(f"{label} must be positive finite: {value}")
    return x

def check_monotone_energy_csv(path: Path, value_col: str) -> None:
    with path.open(newline="", encoding="utf-8") as f:
        rows=list(csv.DictReader(f))
    if len(rows) < 20:
        die(f"{path}: expected at least 20 rows")
    last=-1.0
    for row in rows:
        e=positive_float(row["energy_eV"], f"{path}:energy_eV")
        positive_float(row[value_col], f"{path}:{value_col}")
        if e <= last:
            die(f"{path}: energy grid not strictly increasing")
        last=e

def check_moller_cdf(path: Path) -> None:
    with path.open(newline="", encoding="utf-8") as f:
        rows=list(csv.DictReader(f))
    if len(rows) < 20:
        die(f"{path}: expected at least 20 rows")
    last_primary=-1.0
    last_cdf=-1.0
    current_primary=None
    for row in rows:
        primary=positive_float(row["primary_energy_eV"], f"{path}:primary_energy_eV")
        cdf=float(row["cdf_u"])
        secondary=positive_float(row["secondary_energy_eV"], f"{path}:secondary_energy_eV")
        if not math.isfinite(cdf) or cdf < 0.0 or cdf > 1.0:
            die(f"{path}:cdf_u must be finite in [0,1]")
        if secondary >= primary:
            die(f"{path}: secondary_energy_eV must be below primary_energy_eV")
        if current_primary != primary:
            if primary <= last_primary:
                die(f"{path}: primary_energy_eV groups not strictly increasing")
            current_primary=primary
            last_primary=primary
            last_cdf=-1.0
        if cdf <= last_cdf:
            die(f"{path}: cdf_u not strictly increasing within primary group")
        last_cdf=cdf

def check_runaway_threshold(path: Path, value_col: str) -> None:
    with path.open(newline="", encoding="utf-8") as f:
        rows=list(csv.DictReader(f))
    if len(rows) < 2:
        die(f"{path}: expected at least 2 rows")
    last=-1.0
    for row in rows:
        density=positive_float(row["density_ratio"], f"{path}:density_ratio")
        positive_float(row[value_col], f"{path}:{value_col}")
        if density <= last:
            die(f"{path}: density_ratio grid not strictly increasing")
        last=density

def main() -> int:
    root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(".")
    manifest_path=root/"manifest.rrea_mc_pic_v2.json"
    if not manifest_path.exists():
        die(f"missing {manifest_path}")
    manifest=json.loads(manifest_path.read_text(encoding="utf-8"))
    if manifest.get("schema_version") != "2":
        die("schema_version must be 2")
    if manifest.get("photon_feedback") != "disabled":
        die("this no-photon-feedback table set must declare photon_feedback=disabled")
    names={t["name"] for t in manifest.get("tables", [])}
    missing=REQUIRED-names
    if missing:
        die(f"missing tables {sorted(missing)}")
    for t in manifest["tables"]:
        path=root/t["path"]
        if not path.exists():
            die(f"missing {path}")
        if sha256_file(path) != t["sha256"]:
            die(f"sha256 mismatch for {path}")
        if path.name == "electron_moller_secondary_cdf_air.csv":
            check_moller_cdf(path)
        elif path.name == "electron_runaway_threshold_air.csv":
            check_runaway_threshold(path, t["primary_value_column"])
        else:
            check_monotone_energy_csv(path, t["primary_value_column"])
    print(f"RREA MC/PIC v2 table validation passed: {manifest_path}")
    return 0
if __name__ == "__main__":
    raise SystemExit(main())
