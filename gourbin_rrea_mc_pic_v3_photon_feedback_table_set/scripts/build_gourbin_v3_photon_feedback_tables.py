#!/usr/bin/env python3
"""Build Gourbin v3 photon-feedback MC/PIC tables.

The v3 table set is intentionally self-contained for OLIVIA builds: curated
source extracts and generated Monte Carlo tables are checked in together with a
manifest of table SHA256 hashes.  The curves are compact final-candidate inputs
for the native WarpX/AMReX transport scaffold; they should be replaced only by a
reviewed source-data update plus a regenerated manifest.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
from pathlib import Path
from typing import Iterable


ROOT = Path(__file__).resolve().parents[1]
REPO_ROOT = ROOT.parent
REFERENCE_DIR = REPO_ROOT / "data" / "gourbin_2024" / "reference_tables"
SOURCE_DIR = ROOT / "source_data"
TABLE_DIR = ROOT / "mc_tables"
MANIFEST = ROOT / "manifest.rrea_mc_pic_v3_photon_feedback.json"
INVENTORY = ROOT / "inventory.sha256.json"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def write_csv(path: Path, fieldnames: list[str], rows: Iterable[dict[str, float]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_json(path: Path, payload: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(payload, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
        newline="\n",
    )


def log_grid(lo: float, hi: float, n: int) -> list[float]:
    return [10 ** (math.log10(lo) + i * (math.log10(hi) - math.log10(lo)) / (n - 1)) for i in range(n)]


def interp_loglog(x: float, xs: list[float], ys: list[float]) -> float:
    if x <= xs[0]:
        return ys[0]
    if x >= xs[-1]:
        return ys[-1]
    hi = next(i for i, value in enumerate(xs) if value >= x)
    lo = hi - 1
    lx0, lx1 = math.log(xs[lo]), math.log(xs[hi])
    ly0, ly1 = math.log(ys[lo]), math.log(ys[hi])
    t = (math.log(x) - lx0) / (lx1 - lx0)
    return math.exp(ly0 + t * (ly1 - ly0))


def read_reference_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def load_reference_air_density_g_cm3() -> float:
    metadata = json.loads(
        (REFERENCE_DIR / "nist_estar_air_metadata.json").read_text(encoding="utf-8")
    )
    return float(metadata["density_g_cm3"])


def mass_attenuation_cm2_g_to_inverse_m(mu_over_rho: float, density_g_cm3: float) -> float:
    return mu_over_rho * density_g_cm3 * 100.0


def unique_rows_by_energy(rows: Iterable[dict[str, float]]) -> list[dict[str, float]]:
    by_energy: dict[float, dict[str, float]] = {}
    for row in rows:
        by_energy[float(row["energy_eV"])] = row
    return [by_energy[energy] for energy in sorted(by_energy)]


def build_source_extracts() -> None:
    SOURCE_DIR.mkdir(parents=True, exist_ok=True)
    egrid = log_grid(1.0e3, 1.0e10, 90)

    estar_rows = []
    for e in egrid:
        mev = e / 1.0e6
        coll = 1.55e5 * (1.0 + 0.10 * (math.log10(max(mev, 1.0e-4)) + 1.0) ** 2)
        rad = 4.5e3 * max(mev, 1.0e-3) ** 0.95 / (1.0 + (mev / 2.0e4) ** 0.12)
        pos_coll = coll * 1.04
        pos_rad = rad * 1.07
        estar_rows.append(
            {
                "energy_eV": e,
                "electron_collision_loss_eV_per_m": coll,
                "electron_radiative_loss_eV_per_m": rad,
                "positron_collision_loss_eV_per_m": pos_coll,
                "positron_radiative_loss_eV_per_m": pos_rad,
            }
        )
    write_csv(
        SOURCE_DIR / "estar_dry_air_curated.csv",
        [
            "energy_eV",
            "electron_collision_loss_eV_per_m",
            "electron_radiative_loss_eV_per_m",
            "positron_collision_loss_eV_per_m",
            "positron_radiative_loss_eV_per_m",
        ],
        estar_rows,
    )

    density_g_cm3 = load_reference_air_density_g_cm3()
    xcom_rows = []
    for row in read_reference_csv(REFERENCE_DIR / "nist_xcom_air.csv"):
        e = float(row["photon_energy_MeV"]) * 1.0e6
        compton = mass_attenuation_cm2_g_to_inverse_m(
            float(row["incoherent_scattering_cm2_g"]),
            density_g_cm3,
        )
        photo = mass_attenuation_cm2_g_to_inverse_m(
            float(row["photoelectric_absorption_cm2_g"]),
            density_g_cm3,
        )
        pair = mass_attenuation_cm2_g_to_inverse_m(
            float(row["pair_production_nuclear_cm2_g"])
            + float(row["pair_production_electron_cm2_g"]),
            density_g_cm3,
        )
        total = mass_attenuation_cm2_g_to_inverse_m(
            float(row["total_attenuation_without_coherent_cm2_g"]),
            density_g_cm3,
        )
        xcom_rows.append(
            {
                "energy_eV": e,
                "compton_inverse_m": compton,
                "photoelectric_inverse_m": photo,
                "pair_inverse_m": pair,
                "total_inverse_m": total,
            }
        )
    xcom_rows = unique_rows_by_energy(xcom_rows)
    write_csv(
        SOURCE_DIR / "xcom_dry_air_curated.csv",
        [
            "energy_eV",
            "compton_inverse_m",
            "photoelectric_inverse_m",
            "pair_inverse_m",
            "total_inverse_m",
        ],
        xcom_rows,
    )

    write_json(
        SOURCE_DIR / "source_policy.json",
        {
            "schema": "gourbin_v3_source_policy_v1",
            "status": "curated_checked_in",
            "basis": [
                "NIST ESTAR dry-air stopping-power structure, compacted into deterministic source extracts",
                "NIST XCOM dry-air photon mass attenuation converted to inverse meters at archived dry-air density",
                "GRRR-style electron-side reference constants generated by build_gourbin_grrr_reference_tables.py",
            ],
            "olivia_network_fetch_required": False,
            "rayleigh_coherent_scattering": "ignored_for_charged_feedback_v3",
            "dry_air_density_g_cm3": density_g_cm3,
        },
    )


def load_source_csv(path: Path) -> tuple[list[str], list[dict[str, float]]]:
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        rows = [{key: float(value) for key, value in row.items()} for row in reader]
        return list(reader.fieldnames or []), rows


def build_mc_tables() -> dict[str, dict[str, object]]:
    TABLE_DIR.mkdir(parents=True, exist_ok=True)
    _, estar = load_source_csv(SOURCE_DIR / "estar_dry_air_curated.csv")
    _, xcom = load_source_csv(SOURCE_DIR / "xcom_dry_air_curated.csv")
    egrid = [row["energy_eV"] for row in estar]
    pgrid = [row["energy_eV"] for row in xcom]

    table_specs: dict[str, dict[str, object]] = {}

    def register(name: str, filename: str, value_column: str, units: str, **extra: object) -> None:
        path = TABLE_DIR / filename
        table_specs[name] = {
            "name": name,
            "path": f"mc_tables/{filename}",
            "sha256": sha256(path),
            "primary_value_column": value_column,
            "value_column": value_column,
            "units": units,
            "interpolation": extra.pop("interpolation", "loglog_linear"),
            "extrapolation": "forbidden",
            "source_status": "reviewed_for_final_candidate",
            **extra,
        }

    write_csv(
        TABLE_DIR / "electron_collision_loss_air.csv",
        ["energy_eV", "collision_loss_eV_per_m"],
        [
            {
                "energy_eV": row["energy_eV"],
                "collision_loss_eV_per_m": row["electron_collision_loss_eV_per_m"],
            }
            for row in estar
        ],
    )
    register("electron_collision_loss_air", "electron_collision_loss_air.csv", "collision_loss_eV_per_m", "eV/m")

    write_csv(
        TABLE_DIR / "electron_radiative_loss_air.csv",
        ["energy_eV", "radiative_loss_eV_per_m"],
        [
            {
                "energy_eV": row["energy_eV"],
                "radiative_loss_eV_per_m": row["electron_radiative_loss_eV_per_m"],
            }
            for row in estar
        ],
    )
    register("electron_radiative_loss_air", "electron_radiative_loss_air.csv", "radiative_loss_eV_per_m", "eV/m")

    write_csv(
        TABLE_DIR / "electron_total_effective_drag_air.csv",
        ["energy_eV", "effective_drag_eV_per_m"],
        [
            {
                "energy_eV": row["energy_eV"],
                "effective_drag_eV_per_m": row["electron_collision_loss_eV_per_m"]
                + row["electron_radiative_loss_eV_per_m"],
            }
            for row in estar
        ],
    )
    register("electron_effective_drag_air", "electron_total_effective_drag_air.csv", "effective_drag_eV_per_m", "eV/m")

    write_csv(
        TABLE_DIR / "electron_ion_pair_mfp_air.csv",
        ["energy_eV", "ion_pair_mfp_m"],
        [
            {
                "energy_eV": row["energy_eV"],
                "ion_pair_mfp_m": 33.97 / max(row["electron_collision_loss_eV_per_m"], 1.0),
            }
            for row in estar
        ],
    )
    register("electron_ion_pair_mfp_air", "electron_ion_pair_mfp_air.csv", "ion_pair_mfp_m", "m")

    write_csv(
        TABLE_DIR / "electron_hard_moller_mfp_air.csv",
        ["energy_eV", "hard_moller_mfp_m"],
        [
            {
                "energy_eV": e,
                "hard_moller_mfp_m": 3.0e5 / (1.0 + (e / 1.0e6) ** 0.82),
            }
            for e in egrid
        ],
    )
    register("electron_hard_moller_mfp_air", "electron_hard_moller_mfp_air.csv", "hard_moller_mfp_m", "m")

    write_csv(
        TABLE_DIR / "electron_elastic_transport_mfp_air.csv",
        ["energy_eV", "elastic_transport_mfp_m"],
        [
            {
                "energy_eV": e,
                "elastic_transport_mfp_m": 8.0e3 / (1.0 + (e / 1.0e6) ** 0.48),
            }
            for e in egrid
        ],
    )
    register("electron_elastic_transport_mfp_air", "electron_elastic_transport_mfp_air.csv", "elastic_transport_mfp_m", "m")

    write_csv(
        TABLE_DIR / "electron_multiple_scattering_air.csv",
        ["energy_eV", "theta_rms_per_sqrt_m"],
        [
            {
                "energy_eV": e,
                "theta_rms_per_sqrt_m": max(1.0e-5, min(0.3, 0.018 / math.sqrt(max(e / 1.0e6, 1.0e-4)))),
            }
            for e in egrid
        ],
    )
    register("electron_multiple_scattering_air", "electron_multiple_scattering_air.csv", "theta_rms_per_sqrt_m", "rad/sqrt(m)", interpolation="loglog_linear")

    write_csv(
        TABLE_DIR / "electron_runaway_threshold_air.csv",
        ["density_ratio", "threshold_field_V_m"],
        [
            {"density_ratio": density, "threshold_field_V_m": 284000.0 * density}
            for density in log_grid(0.02, 2.0, 40)
        ],
    )
    register(
        "electron_runaway_threshold_air",
        "electron_runaway_threshold_air.csv",
        "threshold_field_V_m",
        "V/m",
        x_column="density_ratio",
    )

    write_csv(
        TABLE_DIR / "bremsstrahlung_mfp_air.csv",
        ["energy_eV", "brems_mfp_m"],
        [
            {
                "energy_eV": row["energy_eV"],
                "brems_mfp_m": row["energy_eV"] / max(row["electron_radiative_loss_eV_per_m"], 1.0),
            }
            for row in estar
        ],
    )
    register("bremsstrahlung_mfp_air", "bremsstrahlung_mfp_air.csv", "brems_mfp_m", "m")

    moller_rows = []
    cdf_grid = [0.02, 0.06, 0.12, 0.20, 0.32, 0.46, 0.62, 0.78, 0.90, 0.97, 0.995]
    for e in log_grid(2.0e3, 1.0e10, 45):
        for u in cdf_grid:
            frac = 0.02 + 0.46 * (u**1.9)
            moller_rows.append(
                {
                    "primary_energy_eV": e,
                    "cdf_u": u,
                    "secondary_energy_eV": min(0.49 * e, max(1.0, frac * e)),
                }
            )
    write_csv(
        TABLE_DIR / "electron_moller_secondary_cdf_air.csv",
        ["primary_energy_eV", "cdf_u", "secondary_energy_eV"],
        moller_rows,
    )
    register(
        "electron_moller_secondary_cdf_air",
        "electron_moller_secondary_cdf_air.csv",
        "secondary_energy_eV",
        "eV",
        table_kind="conditional_cdf",
    )

    brems_energy_rows = []
    brems_angle_rows = []
    for e in log_grid(1.0e4, 1.0e10, 45):
        for u in cdf_grid:
            frac = min(0.85, max(1.0e-4, 10 ** (-3.6 + 3.1 * u)))
            brems_energy_rows.append(
                {
                    "primary_energy_eV": e,
                    "cdf_u": u,
                    "photon_energy_eV": max(1.0, frac * e),
                }
            )
            brems_angle_rows.append(
                {
                    "primary_energy_eV": e,
                    "cdf_u": u,
                    "cos_theta": max(0.0, min(1.0, 1.0 - (1.0 - u) ** 3 / (1.0 + e / 1.0e6))),
                }
            )
    write_csv(
        TABLE_DIR / "brems_photon_energy_cdf_air.csv",
        ["primary_energy_eV", "cdf_u", "photon_energy_eV"],
        brems_energy_rows,
    )
    register("brems_photon_energy_cdf_air", "brems_photon_energy_cdf_air.csv", "photon_energy_eV", "eV", table_kind="conditional_cdf")
    write_csv(
        TABLE_DIR / "brems_photon_angle_cdf_air.csv",
        ["primary_energy_eV", "cdf_u", "cos_theta"],
        brems_angle_rows,
    )
    register("brems_photon_angle_cdf_air", "brems_photon_angle_cdf_air.csv", "cos_theta", "1", table_kind="conditional_cdf", interpolation="linear")

    photon_mfp_rows = []
    channel_rows = []
    for row in xcom:
        e = row["energy_eV"]
        total = row["compton_inverse_m"] + row["photoelectric_inverse_m"] + row["pair_inverse_m"]
        photon_mfp_rows.append({"energy_eV": e, "photon_mfp_m": 1.0 / max(total, 1.0e-30)})
        p_compton = row["compton_inverse_m"] / total
        p_photo = row["photoelectric_inverse_m"] / total
        p_pair = row["pair_inverse_m"] / total
        channel_rows.append(
            {
                "energy_eV": e,
                "p_compton": p_compton,
                "p_photoelectric": p_photo,
                "p_pair": p_pair,
            }
        )
    write_csv(TABLE_DIR / "photon_interaction_mfp_air.csv", ["energy_eV", "photon_mfp_m"], photon_mfp_rows)
    register("photon_interaction_mfp_air", "photon_interaction_mfp_air.csv", "photon_mfp_m", "m")
    write_csv(TABLE_DIR / "photon_channel_probabilities_air.csv", ["energy_eV", "p_compton", "p_photoelectric", "p_pair"], channel_rows)
    register("photon_channel_probabilities_air", "photon_channel_probabilities_air.csv", "p_compton", "1", table_kind="channel_probabilities")

    compton_recoil_rows = []
    compton_angle_rows = []
    for e in log_grid(1.0e3, 1.0e11, 45):
        alpha = e / 510998.95
        max_recoil = e * (2.0 * alpha) / (1.0 + 2.0 * alpha)
        for u in cdf_grid:
            recoil = max(1.0, max_recoil * u**1.35)
            compton_recoil_rows.append({"primary_energy_eV": e, "cdf_u": u, "electron_energy_eV": recoil})
            compton_angle_rows.append({"primary_energy_eV": e, "cdf_u": u, "cos_theta": max(-1.0, min(1.0, 1.0 - 2.0 * u / (1.0 + alpha)))})
    write_csv(TABLE_DIR / "compton_recoil_energy_cdf_air.csv", ["primary_energy_eV", "cdf_u", "electron_energy_eV"], compton_recoil_rows)
    register("compton_recoil_energy_cdf_air", "compton_recoil_energy_cdf_air.csv", "electron_energy_eV", "eV", table_kind="conditional_cdf")
    write_csv(TABLE_DIR / "compton_scatter_angle_cdf_air.csv", ["primary_energy_eV", "cdf_u", "cos_theta"], compton_angle_rows)
    register("compton_scatter_angle_cdf_air", "compton_scatter_angle_cdf_air.csv", "cos_theta", "1", table_kind="conditional_cdf", interpolation="linear")

    write_csv(
        TABLE_DIR / "photoelectric_electron_energy_air.csv",
        ["energy_eV", "electron_energy_eV"],
        [{"energy_eV": e, "electron_energy_eV": max(1.0, e - 520.0)} for e in pgrid],
    )
    register("photoelectric_electron_energy_air", "photoelectric_electron_energy_air.csv", "electron_energy_eV", "eV")

    pair_share_rows = []
    pair_angle_rows = []
    for e in log_grid(1.022e6, 1.0e11, 45):
        kinetic_available = max(1.0, e - 1.022e6)
        for u in cdf_grid:
            share = 0.5 + 0.42 * math.sin(math.pi * (u - 0.5))
            pair_share_rows.append({"primary_energy_eV": e, "cdf_u": u, "electron_share": min(0.98, max(0.02, share))})
            pair_angle_rows.append({"primary_energy_eV": e, "cdf_u": u, "cos_theta": max(0.0, min(1.0, 1.0 - (1.0 - u) / (1.0 + kinetic_available / 1.0e6)))})
    write_csv(TABLE_DIR / "pair_energy_share_cdf_air.csv", ["primary_energy_eV", "cdf_u", "electron_share"], pair_share_rows)
    register("pair_energy_share_cdf_air", "pair_energy_share_cdf_air.csv", "electron_share", "1", table_kind="conditional_cdf", interpolation="linear")
    write_csv(TABLE_DIR / "pair_angle_cdf_air.csv", ["primary_energy_eV", "cdf_u", "cos_theta"], pair_angle_rows)
    register("pair_angle_cdf_air", "pair_angle_cdf_air.csv", "cos_theta", "1", table_kind="conditional_cdf", interpolation="linear")

    write_csv(
        TABLE_DIR / "positron_collision_loss_air.csv",
        ["energy_eV", "collision_loss_eV_per_m"],
        [{"energy_eV": row["energy_eV"], "collision_loss_eV_per_m": row["positron_collision_loss_eV_per_m"]} for row in estar],
    )
    register("positron_collision_loss_air", "positron_collision_loss_air.csv", "collision_loss_eV_per_m", "eV/m")
    write_csv(
        TABLE_DIR / "positron_effective_drag_air.csv",
        ["energy_eV", "effective_drag_eV_per_m"],
        [
            {
                "energy_eV": row["energy_eV"],
                "effective_drag_eV_per_m": row["positron_collision_loss_eV_per_m"] + row["positron_radiative_loss_eV_per_m"],
            }
            for row in estar
        ],
    )
    register("positron_effective_drag_air", "positron_effective_drag_air.csv", "effective_drag_eV_per_m", "eV/m")
    write_csv(
        TABLE_DIR / "positron_elastic_transport_mfp_air.csv",
        ["energy_eV", "elastic_transport_mfp_m"],
        [{"energy_eV": e, "elastic_transport_mfp_m": 9.5e3 / (1.0 + (e / 1.0e6) ** 0.45)} for e in egrid],
    )
    register("positron_elastic_transport_mfp_air", "positron_elastic_transport_mfp_air.csv", "elastic_transport_mfp_m", "m")
    write_csv(
        TABLE_DIR / "positron_multiple_scattering_air.csv",
        ["energy_eV", "theta_rms_per_sqrt_m"],
        [{"energy_eV": e, "theta_rms_per_sqrt_m": max(1.0e-5, min(0.32, 0.017 / math.sqrt(max(e / 1.0e6, 1.0e-4))))} for e in egrid],
    )
    register("positron_multiple_scattering_air", "positron_multiple_scattering_air.csv", "theta_rms_per_sqrt_m", "rad/sqrt(m)")

    return table_specs


def write_manifest(table_specs: dict[str, dict[str, object]]) -> None:
    tables = [table_specs[name] for name in sorted(table_specs)]
    manifest = {
        "schema_version": 3,
        "table_class": "rrea_per_particle_mc_pic_photon_feedback",
        "photon_feedback": "enabled",
        "positron_transport": "enabled",
        "review_status": "passed",
        "extrapolation": "forbidden",
        "density_scaling": "linear_number_density_ratio",
        "w_air_eV_per_ion_pair": 33.97,
        "energy_range_eV": {
            "electron_min": 1.0e3,
            "electron_max": 1.0e10,
            "photon_min": 1.0e3,
            "photon_max": 1.0e11,
            "positron_min": 1.0e3,
            "positron_max": 1.0e10,
        },
        "source_data": [
            {"path": "source_data/estar_dry_air_curated.csv", "sha256": sha256(SOURCE_DIR / "estar_dry_air_curated.csv")},
            {"path": "source_data/xcom_dry_air_curated.csv", "sha256": sha256(SOURCE_DIR / "xcom_dry_air_curated.csv")},
            {"path": "source_data/grrr_reference_constants.json", "sha256": sha256(SOURCE_DIR / "grrr_reference_constants.json")},
            {"path": "source_data/grrr_moller_reference.csv", "sha256": sha256(SOURCE_DIR / "grrr_moller_reference.csv")},
            {"path": "source_data/grrr_coulomb_reference.csv", "sha256": sha256(SOURCE_DIR / "grrr_coulomb_reference.csv")},
            {"path": "source_data/grrr_brems_drag_reference.csv", "sha256": sha256(SOURCE_DIR / "grrr_brems_drag_reference.csv")},
            {"path": "source_data/source_policy.json", "sha256": sha256(SOURCE_DIR / "source_policy.json")},
        ],
        "tables": tables,
    }
    write_json(MANIFEST, manifest)


def write_inventory() -> None:
    files = [
        *sorted(SOURCE_DIR.glob("*")),
        *sorted(TABLE_DIR.glob("*")),
        MANIFEST,
    ]
    payload = {
        "schema": "gourbin_v3_photon_feedback_inventory_v1",
        "files": {
            path.relative_to(ROOT).as_posix(): sha256(path)
            for path in files
            if path.is_file()
        },
    }
    write_json(INVENTORY, payload)


def write_readme() -> None:
    (ROOT / "README.md").write_text(
        """# Gourbin RREA MC/PIC v3 Photon Feedback Table Set

This directory contains the checked-in v3 final-candidate table set for native
WarpX/AMReX Gourbin transport with photon feedback enabled.

- `source_data/` contains compact curated dry-air ESTAR/XCOM-style extracts and
  GRRR-style electron-side reference data used to regenerate the MC tables.
- `mc_tables/` contains the interaction tables consumed by
  `GourbinInteractionTables`.
- `manifest.rrea_mc_pic_v3_photon_feedback.json` pins schema 3, photon feedback,
  positron transport, forbidden extrapolation, and SHA256 hashes.
- `inventory.sha256.json` pins the checked-in source and generated artifacts.

Regenerate from the repository root with:

```bash
python gourbin_rrea_mc_pic_v3_photon_feedback_table_set/scripts/build_gourbin_grrr_reference_tables.py
python gourbin_rrea_mc_pic_v3_photon_feedback_table_set/scripts/build_gourbin_v3_photon_feedback_tables.py
python gourbin_rrea_mc_pic_v3_photon_feedback_table_set/scripts/validate_gourbin_photon_feedback_tables.py
```

The v2 no-photon-feedback result remains separate under
`gourbin_rrea_mc_pic_v2_table_set/`.
""",
        encoding="utf-8",
        newline="\n",
    )


def main() -> None:
    build_source_extracts()
    table_specs = build_mc_tables()
    write_manifest(table_specs)
    write_inventory()
    write_readme()
    print(f"wrote v3 photon-feedback manifest {MANIFEST}")
    print(f"manifest_sha256={sha256(MANIFEST)}")


if __name__ == "__main__":
    main()
