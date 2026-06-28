#!/usr/bin/env python3
"""Build the v3 photon-feedback table set with corrected hard-Moller tables."""

from __future__ import annotations

import csv
import hashlib
import json
import math
import shutil
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
WORKSPACE = ROOT.parent
BASE_V3 = WORKSPACE / "gourbin_rrea_mc_pic_v3_photon_feedback_table_set"
MOLLER_REVIEW = WORKSPACE / "moller_CS"
MC_TABLES = ROOT / "mc_tables"
SOURCE_DATA = ROOT / "source_data"

HARD_MOLLER_THRESHOLD_EV = 1.0e5
NO_EVENT_MFP_M = 1.0e99
LOSS_FLOOR_EV_PER_M = 1.0e-30

AVOGADRO = 6.02214076e23
ELECTRON_RE_M = 2.8179403262e-15
ME_C2_EV = 510_998.95069
AIR_RHO0_KG_M3 = 1.20479
AIR_MEAN_EXCITATION_EV = 85.7
AIR_COMPOSITION = (
    ("C", 6, 0.000124, 12.011),
    ("N", 7, 0.755267, 14.0067),
    ("O", 8, 0.231781, 15.999),
    ("Ar", 18, 0.012827, 39.948),
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def dry_air_electron_density_m3(rho_kg_m3: float = AIR_RHO0_KG_M3) -> float:
    rho_g_m3 = rho_kg_m3 * 1000.0
    z_over_a = sum(w * z / a_g_mol for _sym, z, w, a_g_mol in AIR_COMPOSITION)
    return rho_g_m3 * AVOGADRO * z_over_a


def gamma_beta_tau(primary_eV: float) -> tuple[float, float, float]:
    tau = primary_eV / ME_C2_EV
    gamma = 1.0 + tau
    beta2 = 1.0 - 1.0 / (gamma * gamma)
    return gamma, beta2, tau


def moller_tail_bracket(primary_eV: float, eps_low: float) -> float:
    if not (0.0 < eps_low < 0.5):
        return 0.0
    gamma, _beta2, tau = gamma_beta_tau(primary_eV)
    return (
        (tau * tau / (gamma * gamma)) * (0.5 - eps_low)
        + 1.0 / eps_low
        - 1.0 / (1.0 - eps_low)
        - ((2.0 * gamma - 1.0) / (gamma * gamma))
        * math.log((1.0 - eps_low) / eps_low)
    )


def moller_shape_integrand(primary_eV: float, eps: float) -> float:
    gamma, _beta2, tau = gamma_beta_tau(primary_eV)
    a = tau * tau / (gamma * gamma)
    b = (2.0 * gamma - 1.0) / (gamma * gamma)
    return (
        a
        + 1.0 / (eps * eps)
        + 1.0 / ((1.0 - eps) * (1.0 - eps))
        - b * (1.0 / (1.0 - eps) + 1.0 / eps)
    )


def moller_cross_section_factor_m2(primary_eV: float) -> float:
    _gamma, beta2, tau = gamma_beta_tau(primary_eV)
    if beta2 <= 0.0 or tau <= 0.0:
        return 0.0
    return 2.0 * math.pi * ELECTRON_RE_M * ELECTRON_RE_M / (beta2 * tau)


def hard_moller_sigma_m2(primary_eV: float, threshold_eV: float) -> float:
    if primary_eV <= 2.0 * threshold_eV or threshold_eV <= 0.0:
        return 0.0
    bracket = moller_tail_bracket(primary_eV, threshold_eV / primary_eV)
    return max(0.0, moller_cross_section_factor_m2(primary_eV) * bracket)


def hard_moller_mfp_m(primary_eV: float, threshold_eV: float) -> float:
    sigma = hard_moller_sigma_m2(primary_eV, threshold_eV)
    if sigma <= 0.0:
        return NO_EVENT_MFP_M
    return 1.0 / (dry_air_electron_density_m3() * sigma)


def hard_moller_energy_loss_ev_per_m(primary_eV: float, threshold_eV: float) -> float:
    if primary_eV <= 2.0 * threshold_eV or threshold_eV <= 0.0:
        return LOSS_FLOOR_EV_PER_M
    eps0 = threshold_eV / primary_eV
    eps1 = 0.5
    if eps0 >= eps1:
        return LOSS_FLOOR_EV_PER_M
    n = 512
    if n % 2:
        n += 1
    t0 = math.log(eps0)
    t1 = math.log(eps1)
    h = (t1 - t0) / n

    def transformed(t: float) -> float:
        eps = math.exp(t)
        # Integral over eps of eps*f(eps). Since d eps = eps dt, the
        # transformed integrand is eps^2*f(eps).
        return eps * eps * moller_shape_integrand(primary_eV, eps)

    total = transformed(t0) + transformed(t1)
    for i in range(1, n):
        total += (4.0 if i % 2 else 2.0) * transformed(t0 + i * h)
    dimensionless_energy_integral = total * h / 3.0
    loss = (
        dry_air_electron_density_m3()
        * moller_cross_section_factor_m2(primary_eV)
        * primary_eV
        * max(0.0, dimensionless_energy_integral)
    )
    return max(loss, LOSS_FLOOR_EV_PER_M)


def logspace(start: float, stop: float, n: int) -> list[float]:
    if n <= 1:
        return [start]
    lo = math.log10(start)
    hi = math.log10(stop)
    return [10.0 ** (lo + (hi - lo) * i / (n - 1)) for i in range(n)]


def energy_grid(threshold_eV: float, points_per_decade: int = 24) -> list[float]:
    e_min, e_max = 1.0e3, 1.0e10
    n = int(points_per_decade * (math.log10(e_max) - math.log10(e_min))) + 1
    values = set(logspace(e_min, e_max, n))
    for p in range(3, 11):
        values.add(10.0**p)
        values.add(2.0 * 10.0**p)
        values.add(5.0 * 10.0**p)
    for factor in (1.0, 1.000001, 1.001, 1.01, 1.1, 2.0, 5.0, 10.0):
        e = 2.0 * threshold_eV * factor
        if e_min <= e <= e_max:
            values.add(e)
    return sorted(v for v in values if e_min <= v <= e_max)


def moller_secondary_cdf(primary_eV: float, threshold_eV: float, secondary_eV: float) -> float:
    if primary_eV <= 2.0 * threshold_eV:
        return float("nan")
    tmax = 0.5 * primary_eV
    if secondary_eV <= threshold_eV:
        return 0.0
    if secondary_eV >= tmax:
        return 1.0
    total = moller_tail_bracket(primary_eV, threshold_eV / primary_eV)
    tail = moller_tail_bracket(primary_eV, secondary_eV / primary_eV)
    if total <= 0.0:
        return float("nan")
    return min(1.0, max(0.0, (total - tail) / total))


def invert_moller_cdf(primary_eV: float, threshold_eV: float, cdf_u: float) -> float:
    if cdf_u <= 0.0:
        return threshold_eV
    tmax = 0.5 * primary_eV
    if cdf_u >= 1.0:
        return tmax
    lo = threshold_eV
    hi = tmax
    for _ in range(80):
        mid = math.sqrt(lo * hi)
        if moller_secondary_cdf(primary_eV, threshold_eV, mid) < cdf_u:
            lo = mid
        else:
            hi = mid
    return hi


def write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, float | str]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def write_lf_text(path: Path, text: str) -> None:
    if not text.endswith("\n"):
        text += "\n"
    path.write_bytes(text.encode("utf-8"))


def copy_base_tables() -> None:
    if not BASE_V3.exists():
        raise SystemExit(f"missing base v3 table set: {BASE_V3}")
    for directory in (MC_TABLES, SOURCE_DATA):
        if directory.exists():
            shutil.rmtree(directory)
        directory.mkdir(parents=True)
    for path in (BASE_V3 / "mc_tables").glob("*.csv"):
        shutil.copy2(path, MC_TABLES / path.name)
    for path in (BASE_V3 / "source_data").iterdir():
        if path.is_file():
            shutil.copy2(path, SOURCE_DATA / path.name)
    if MOLLER_REVIEW.exists():
        for name in (
            "generate_moller_air_tables.py",
            "electron_hard_moller_mfp_air_metadata.txt",
        ):
            source = MOLLER_REVIEW / name
            if source.exists():
                shutil.copy2(source, SOURCE_DATA / f"reviewed_{name}")


def write_corrected_moller_tables() -> None:
    grid = energy_grid(HARD_MOLLER_THRESHOLD_EV)
    write_csv(
        MC_TABLES / "electron_hard_moller_mfp_air.csv",
        ["energy_eV", "hard_moller_mfp_m"],
        [
            {
                "energy_eV": f"{energy:.10e}",
                "hard_moller_mfp_m": f"{hard_moller_mfp_m(energy, HARD_MOLLER_THRESHOLD_EV):.10e}",
            }
            for energy in grid
        ],
    )
    write_csv(
        MC_TABLES / "electron_hard_moller_energy_loss_air.csv",
        ["energy_eV", "hard_moller_energy_loss_eV_per_m"],
        [
            {
                "energy_eV": f"{energy:.10e}",
                "hard_moller_energy_loss_eV_per_m": (
                    f"{hard_moller_energy_loss_ev_per_m(energy, HARD_MOLLER_THRESHOLD_EV):.10e}"
                ),
            }
            for energy in grid
        ],
    )
    cdf_grid = [0.0, 0.02, 0.06, 0.12, 0.20, 0.32, 0.46, 0.62, 0.78, 0.90, 0.97, 0.995, 1.0]
    cdf_rows: list[dict[str, str]] = []
    for primary in [e for e in grid if e > 2.0 * HARD_MOLLER_THRESHOLD_EV * (1.0 + 1.0e-12)]:
        for cdf_u in cdf_grid:
            secondary = invert_moller_cdf(primary, HARD_MOLLER_THRESHOLD_EV, cdf_u)
            cdf_rows.append(
                {
                    "primary_energy_eV": f"{primary:.10e}",
                    "cdf_u": f"{cdf_u:.10e}",
                    "secondary_energy_eV": f"{secondary:.10e}",
                }
            )
    write_csv(
        MC_TABLES / "electron_moller_secondary_cdf_air.csv",
        ["primary_energy_eV", "cdf_u", "secondary_energy_eV"],
        cdf_rows,
    )
    metadata = {
        "hard_moller_model": "integrated_free_electron_moller_delta_ray",
        "hard_moller_secondary_threshold_eV": HARD_MOLLER_THRESHOLD_EV,
        "rho0_kg_m3": AIR_RHO0_KG_M3,
        "electron_density_STP_m3": dry_air_electron_density_m3(),
        "mean_excitation_energy_eV": AIR_MEAN_EXCITATION_EV,
        "density_scaling": "mfp(density_ratio)=mfp_STP/density_ratio",
        "references": [
            "Geant4 Physics Reference Manual: electron ionisation, Moller delta rays",
            "EGSnrc/PIRS-701 Moller scattering",
            "NIST STAR dry-air composition",
        ],
    }
    write_lf_text(
        SOURCE_DATA / "hard_moller_review_metadata.json",
        json.dumps(metadata, indent=2, sort_keys=True),
    )


def table_entry(name: str, path: str, value_column: str, units: str, **extra: str) -> dict[str, str]:
    entry = {
        "name": name,
        "path": path,
        "primary_value_column": value_column,
        "sha256": sha256(ROOT / path),
        "source_status": "reviewed_for_final_candidate",
        "units": units,
        "value_column": value_column,
    }
    entry.update(extra)
    return entry


def update_manifest_and_inventory() -> None:
    manifest_path = BASE_V3 / "manifest.rrea_mc_pic_v3_photon_feedback.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest["table_variant"] = "moller_corrected_100keV"
    manifest["hard_moller_model"] = "integrated_free_electron_moller_delta_ray"
    manifest["hard_moller_secondary_threshold_eV"] = HARD_MOLLER_THRESHOLD_EV
    manifest["hard_moller_density_scaling"] = "mfp_STP / density_ratio"
    manifest["electron_density_STP_m3"] = dry_air_electron_density_m3()
    manifest["hard_moller_references"] = [
        "Geant4 electron ionisation Moller delta-ray production",
        "EGSnrc/PIRS-701 Moller scattering",
        "NIST STAR dry-air composition",
    ]
    source_data = []
    for path in sorted(SOURCE_DATA.glob("*")):
        if path.is_file():
            source_data.append({"path": f"source_data/{path.name}", "sha256": sha256(path)})
    manifest["source_data"] = source_data

    replacement_entries = {
        "electron_hard_moller_mfp_air": table_entry(
            "electron_hard_moller_mfp_air",
            "mc_tables/electron_hard_moller_mfp_air.csv",
            "hard_moller_mfp_m",
            "m",
            interpolation="loglog_linear",
            extrapolation="forbidden",
        ),
        "electron_moller_secondary_cdf_air": table_entry(
            "electron_moller_secondary_cdf_air",
            "mc_tables/electron_moller_secondary_cdf_air.csv",
            "secondary_energy_eV",
            "eV",
            interpolation="loglog_linear",
            extrapolation="forbidden",
            table_kind="conditional_cdf",
        ),
        "electron_hard_moller_energy_loss_air": table_entry(
            "electron_hard_moller_energy_loss_air",
            "mc_tables/electron_hard_moller_energy_loss_air.csv",
            "hard_moller_energy_loss_eV_per_m",
            "eV/m",
            interpolation="loglog_linear",
            extrapolation="forbidden",
        ),
    }

    tables = []
    seen = set()
    for entry in manifest["tables"]:
        name = entry["name"]
        if name in replacement_entries:
            tables.append(replacement_entries[name])
            seen.add(name)
        else:
            path = ROOT / entry["path"]
            updated = dict(entry)
            updated["sha256"] = sha256(path)
            tables.append(updated)
            seen.add(name)
    for name, entry in replacement_entries.items():
        if name not in seen:
            tables.append(entry)
    tables.sort(key=lambda item: item["name"])
    manifest["tables"] = tables

    output_manifest = ROOT / "manifest.rrea_mc_pic_v3_moller_corrected.json"
    write_lf_text(output_manifest, json.dumps(manifest, indent=2, sort_keys=True))

    files = {}
    for directory in (MC_TABLES, SOURCE_DATA):
        for path in sorted(directory.glob("*")):
            if path.is_file():
                files[str(path.relative_to(ROOT)).replace("\\", "/")] = sha256(path)
    files[output_manifest.name] = sha256(output_manifest)
    write_lf_text(
        ROOT / "inventory.sha256.json",
        json.dumps(
            {
                "schema": "gourbin_v3_moller_corrected_inventory_v1",
                "files": dict(sorted(files.items())),
            },
            indent=2,
            sort_keys=True,
        ),
    )


def write_readme() -> None:
    write_lf_text(
        ROOT / "README.md",
        """# Gourbin v3 Moller-Corrected Photon-Feedback Tables

This table set preserves the v3 photon-feedback transport tables and replaces
the ad hoc hard-Moller knock-on branch with an integrated free-electron Moller
delta-ray production model.  The default hard-secondary threshold is 100 keV.

The table set is intentionally separate from
`gourbin_rrea_mc_pic_v3_photon_feedback_table_set/` so old v3 evidence remains
reproducible.

Key policy:

- `gourbin.low_energy_cutoff_eV = 1000` remains the mesh-fluid deposition cutoff.
- `gourbin.hard_moller_secondary_threshold_eV = 100000` is the explicit
  knock-on production cutoff.
- Mean free paths are written at STP and scale as `mfp_STP / density_ratio`.
- Continuous collision loss should be restricted by subtracting explicit
  hard-Moller energy loss above the cutoff.
""",
    )


def main() -> None:
    copy_base_tables()
    write_corrected_moller_tables()
    update_manifest_and_inventory()
    write_readme()
    print(f"wrote corrected table set under {ROOT}")


if __name__ == "__main__":
    main()
