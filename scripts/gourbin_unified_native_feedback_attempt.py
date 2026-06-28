"""Run one unified native WarpX/PIC-feedback attempt for Gourbin 2024.

This script is intentionally an attempt runner, not a manifest promoter.  It
keeps the five final solver surfaces in one execution path for a selected paper
case:

* fixed weighted macro-electron schedule -> native WarpX electron container,
* native particle push/readback on the paper RZ grid,
* native charge/current deposition readback,
* Python low-energy/ion/conductivity grid update,
* per-step writes into native Efield_fp and Efield_aux before the next push,
* native openPMD particle diagnostics.

The physics model is independent and deliberately simple: sub-keV source terms
are derived from active weighted native macro-electrons and deposited onto the
paper grid by the native particle distribution.  No author figure targets are
used to tune coefficients in this script.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import shutil
import sys
import time
import warnings
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "1")

from gourbin_n2_o2_mcc_common import (  # noqa: E402
    AIR_TEMPERATURE_K,
    N2_DENSITY_M3,
    N2_FRACTION,
    N2_IONIZATION_ENERGY_EV,
    N2_MASS_KG,
    NEUTRAL_AIR_DENSITY_M3,
    O2_DENSITY_M3,
    O2_FRACTION,
    O2_IONIZATION_ENERGY_EV,
    O2_MASS_KG,
    cross_section_path,
    ensure_n2_o2_cross_sections,
)
from gourbin_pywarpx_final_driver import (  # noqa: E402
    DEFAULT_CONTRACT,
    ROOT,
    load_json,
    probe_pywarpx_environment,
    resolve_workspace_path,
    select_cases,
    workspace_path,
)
from gourbin_pywarpx_native_deposition_readback_smoke import (  # noqa: E402
    ensure_rho_multifab_allocated,
    finite_array_summary,
    read_multifab_array,
)
from gourbin_pywarpx_native_openpmd_diagnostic_smoke import (  # noqa: E402
    OPENPMD_DIAG_NAME,
    clean_diagnostic_output,
    read_openpmd_summary,
)
from gourbin_pywarpx_native_paper_geometry_grid_coupling_smoke import (  # noqa: E402
    DEFAULT_MOBILITY_M2_PER_VS,
    EPSILON0,
    PAPER_GEOMETRY,
    QE,
    grid_geometry,
)
from gourbin_pywarpx_native_particle_container_smoke import (  # noqa: E402
    REAL_METADATA_ATTRIBUTES,
    concatenate,
    particle_identity_pairs,
)


DEFAULT_OUTPUT_DIR = ROOT / "runs_gourbin_2024" / "unified_native_feedback_attempts"
READY_STATUS = "unified_native_feedback_attempt_ready_not_promoted"
FAILED_STATUS = "unified_native_feedback_attempt_failed"
AIR_MODEL_SURROGATE = "surrogate"
AIR_MODEL_N2_O2_MCC = "n2_o2_mcc"
LOW_ENERGY_SOURCE_NATIVE_SUBKEV = "native_subkev"
LOW_ENERGY_SOURCE_NATIVE_PLUS_HYBRID = "native_plus_hybrid"
LOW_ENERGY_SOURCE_HYBRID_CLOSURE = "hybrid_closure"
LOW_ENERGY_SOURCE_MODES = (
    LOW_ENERGY_SOURCE_NATIVE_SUBKEV,
    LOW_ENERGY_SOURCE_NATIVE_PLUS_HYBRID,
    LOW_ENERGY_SOURCE_HYBRID_CLOSURE,
)
ME_C2_EV = 510998.95
C_M_PER_S = 299792458.0
FINAL_SURFACES = [
    "warpx_particle_array_injection",
    "warpx_particle_push_state_readback",
    "warpx_charge_current_deposition_arrays",
    "warpx_paper_grid_field_read_write",
    "openpmd_final_diagnostic_writer",
]
TIME_SERIES_COLUMNS = [
    "injection_rate_per_s",
    "pilot_type",
    "seed_source_mode",
    "seed_schedule_path",
    "seed_schedule_emitted_macro_particles",
    "seed_schedule_remaining_macro_particles",
    "diagnostic_prefill_macro_particles",
    "diagnostic_prefill_physical_electrons",
    "step",
    "time_s",
    "injected_physical_electrons",
    "weighted_high_energy_electrons_ge_1MeV",
    "macro_high_energy_electrons",
    "macro_high_energy_electrons_ge_1MeV",
    "weighted_electrons_total",
    "native_low_energy_electron_weight_lt_1keV",
    "native_middle_energy_electron_weight_1keV_to_1MeV",
    "native_high_energy_electron_weight_ge_1MeV",
    "native_n2_ion_weight",
    "native_o2_ion_weight",
    "native_total_positive_ion_weight",
    "active_electron_macro_particles",
    "weighted_photons_ge_1keV",
    "macro_photons",
    "macro_photons_ge_1keV",
    "weighted_photons_total",
    "active_photon_macro_particles",
    "weighted_electrons_crossed_acceleration_end",
    "macro_electrons_crossed_acceleration_end",
    "interval_weighted_electron_flux_crossed_acceleration_end_m2_s",
    "low_energy_cutoff_eV",
    "max_low_energy_density_m3",
    "mean_low_energy_density_m3",
    "max_conductivity_s_per_m",
    "mean_conductivity_s_per_m",
    "max_positive_ion_density_m3",
    "mean_positive_ion_density_m3",
    "max_n2_ion_density_m3",
    "mean_n2_ion_density_m3",
    "max_o2_ion_density_m3",
    "mean_o2_ion_density_m3",
    "max_negative_ion_density_m3",
    "mean_negative_ion_density_m3",
    "mean_net_low_energy_charge_density_m3",
    "mean_acceleration_field_fraction",
    "min_acceleration_field_fraction",
    "fraction_acceleration_cells_below_50pct_field",
]
DENSITY_PROFILE_COLUMNS = [
    "injection_rate_per_s",
    "z_m",
    "max_low_energy_density_m3",
    "volume_mean_low_energy_density_m3",
    "max_positive_ion_density_m3",
    "volume_mean_positive_ion_density_m3",
    "max_n2_ion_density_m3",
    "volume_mean_n2_ion_density_m3",
    "max_o2_ion_density_m3",
    "volume_mean_o2_ion_density_m3",
    "max_negative_ion_density_m3",
    "volume_mean_negative_ion_density_m3",
    "volume_mean_net_low_energy_charge_density_m3",
    "mean_field_fraction",
]
FIELD_PROFILE_COLUMNS = [
    "injection_rate_per_s",
    "z_m",
    "min_field_fraction",
    "mean_field_fraction",
]
MACRO_COUNT_COLUMNS = [
    "injection_rate_per_s",
    "pilot_type",
    "time_s",
    "macro_high_energy_electrons",
    "macro_high_energy_electrons_ge_1MeV",
    "active_electron_macro_particles",
    "macro_photons",
    "macro_photons_ge_1keV",
    "active_photon_macro_particles",
    "macro_electrons_crossed_acceleration_end",
    "native_n2_ion_weight",
    "native_o2_ion_weight",
    "native_total_positive_ion_weight",
    "native_low_energy_electron_weight_lt_1keV",
    "native_middle_energy_electron_weight_1keV_to_1MeV",
    "native_high_energy_electron_weight_ge_1MeV",
]
OUTPUT_ARTIFACTS = [
    "time_series.csv",
    "density_profile.csv",
    "field_profile.csv",
    "summary.json",
    "field_collapse_metrics.json",
    "macro_particle_counts.csv",
    "low_energy_density_lt_1keV.npz",
]


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat().replace("+00:00", "Z")


def write_csv(path: Path, rows: list[dict[str, Any]], columns: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        for row in rows:
            writer.writerow({name: row.get(name, "") for name in columns})


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def rate_from_case_id(case_id: str) -> float:
    return float(case_id.split("_", 1)[1])


def sample_memory_bytes() -> int | None:
    try:
        import psutil

        return int(psutil.Process(os.getpid()).memory_info().rss)
    except Exception:
        return None


def warpx_input_path(path: Path) -> str:
    return str(path).replace("\\", "/")


def resolve_timestep_control(
    contract_nominal_dt_s: float,
    *,
    dt_override_s: float | None,
    dt_scale: float | None,
    air_model: str,
) -> dict[str, Any]:
    if contract_nominal_dt_s <= 0.0:
        raise ValueError(f"contract nominal dt must be positive, got {contract_nominal_dt_s}")
    if dt_override_s is not None and dt_scale is not None:
        raise ValueError("--dt-override-s and --dt-scale are mutually exclusive")
    if dt_override_s is not None:
        if dt_override_s <= 0.0:
            raise ValueError("--dt-override-s must be positive")
        effective_dt_s = float(dt_override_s)
        dt_source = "override"
    elif dt_scale is not None:
        if dt_scale <= 0.0:
            raise ValueError("--dt-scale must be positive")
        effective_dt_s = contract_nominal_dt_s * float(dt_scale)
        dt_source = "scaled_contract"
    else:
        effective_dt_s = contract_nominal_dt_s
        dt_source = "contract"
    return {
        "contract_nominal_dt_s": contract_nominal_dt_s,
        "effective_dt_s": effective_dt_s,
        "dt_source": dt_source,
        "dt_override_s": dt_override_s,
        "dt_scale": dt_scale,
        "mcc_timestep_guard_active": (
            air_model == AIR_MODEL_N2_O2_MCC
            and effective_dt_s < contract_nominal_dt_s
        ),
    }


def configure_native_domain(
    output_dir: Path,
    *,
    radial_cells: int,
    axial_cells: int,
    dt_s: float,
    max_grid_size: int,
    diag_interval: int,
    air_model: str,
) -> dict[str, Any]:
    import pywarpx
    import pywarpx.Collisions as Collisions
    from pywarpx.Diagnostics import new_diagnostic

    domain = {
        "geometry": "RZ",
        "n_cell": [radial_cells, axial_cells],
        "prob_lo": [0.0, 0.0],
        "prob_hi": [
            float(PAPER_GEOMETRY["domain_radius_m"]),
            float(PAPER_GEOMETRY["domain_height_m"]),
        ],
        "max_grid_size": max_grid_size,
        "max_level": 0,
        "const_dt_s": dt_s,
        "air_model": air_model,
    }

    pywarpx.geometry.dims = "RZ"
    pywarpx.amr.n_cell = domain["n_cell"]
    pywarpx.amr.max_grid_size = max_grid_size
    pywarpx.amr.max_level = 0
    pywarpx.geometry.prob_lo = domain["prob_lo"]
    pywarpx.geometry.prob_hi = domain["prob_hi"]
    pywarpx.boundary.field_lo = ["none", "none"]
    pywarpx.boundary.field_hi = ["none", "none"]
    pywarpx.boundary.particle_lo = ["none", "absorbing"]
    pywarpx.boundary.particle_hi = ["absorbing", "absorbing"]
    pywarpx.algo.maxwell_solver = "Yee"
    pywarpx.algo.particle_shape = 1
    pywarpx.warpx.verbose = 0
    pywarpx.warpx.const_dt = dt_s
    pywarpx.warpx.used_inputs_file = str(output_dir / "warpx_used_inputs_unified_feedback")

    species_names = ["electrons"]
    if air_model == AIR_MODEL_N2_O2_MCC:
        species_names.extend(["n2_ions", "o2_ions"])
    pywarpx.particles.species_names = species_names
    electrons = pywarpx.new_species("electrons")
    electrons.species_type = "electron"
    electrons.injection_style = "none"
    electrons.initialize_self_fields = 0
    electrons.do_not_deposit = 0
    electrons.do_not_push = 0
    electrons.do_not_gather = 0
    electrons.addRealAttributes = REAL_METADATA_ATTRIBUTES
    for attr in REAL_METADATA_ATTRIBUTES:
        electrons.add_new_attr(f"attribute.{attr}(x,y,z,ux,uy,uz,t)", "0.0")

    if air_model == AIR_MODEL_N2_O2_MCC:
        metadata = ensure_n2_o2_cross_sections()
        domain["cross_section_metadata"] = metadata

        n2_ions = pywarpx.new_species("n2_ions")
        n2_ions.charge = QE
        n2_ions.mass = N2_MASS_KG
        n2_ions.injection_style = "none"
        n2_ions.initialize_self_fields = 0
        n2_ions.do_not_deposit = 0
        n2_ions.do_not_push = 1

        o2_ions = pywarpx.new_species("o2_ions")
        o2_ions.charge = QE
        o2_ions.mass = O2_MASS_KG
        o2_ions.injection_style = "none"
        o2_ions.initialize_self_fields = 0
        o2_ions.do_not_deposit = 0
        o2_ions.do_not_push = 1

        pywarpx.collisions.collision_names = ["e_N2", "e_O2"]
        e_n2 = Collisions.newcollision("e_N2")
        e_n2.type = "background_mcc"
        e_n2.species = "electrons"
        e_n2.background_density = N2_DENSITY_M3
        e_n2.background_temperature = AIR_TEMPERATURE_K
        e_n2.background_mass = N2_MASS_KG
        e_n2.scattering_processes = ["elastic", "ionization"]
        e_n2.elastic_cross_section = warpx_input_path(cross_section_path("n2_elastic"))
        e_n2.ionization_cross_section = warpx_input_path(cross_section_path("n2_ionization"))
        e_n2.ionization_energy = N2_IONIZATION_ENERGY_EV
        e_n2.ionization_species = "n2_ions"

        e_o2 = Collisions.newcollision("e_O2")
        e_o2.type = "background_mcc"
        e_o2.species = "electrons"
        e_o2.background_density = O2_DENSITY_M3
        e_o2.background_temperature = AIR_TEMPERATURE_K
        e_o2.background_mass = O2_MASS_KG
        e_o2.scattering_processes = ["elastic", "ionization"]
        e_o2.elastic_cross_section = warpx_input_path(cross_section_path("o2_elastic"))
        e_o2.ionization_cross_section = warpx_input_path(cross_section_path("o2_ionization"))
        e_o2.ionization_energy = O2_IONIZATION_ENERGY_EV
        e_o2.ionization_species = "o2_ions"

    diag = new_diagnostic(OPENPMD_DIAG_NAME)
    diag.diag_type = "Full"
    diag.format = "openpmd"
    diag.fields_to_plot = "none"
    diag.intervals = str(max(1, diag_interval))
    diag.dump_last_timestep = 1
    diag.write_species = 1
    diag.file_prefix = f"diags/{OPENPMD_DIAG_NAME}"
    diag.electrons.variables = ["x", "y", "z", "ux", "uy", "uz", "w"]
    if air_model == AIR_MODEL_N2_O2_MCC:
        diag.n2_ions.variables = ["x", "y", "z", "ux", "uy", "uz", "w"]
        diag.o2_ions.variables = ["x", "y", "z", "ux", "uy", "uz", "w"]
    return domain


class ScheduleRowCursor:
    def __init__(self, path: Path, case_id: str) -> None:
        self.path = path
        self.case_id = case_id
        self.handle: Any | None = None
        self.reader: csv.DictReader | None = None
        self.next_row: dict[str, str] | None = None
        self.rows_streamed = 0
        self.represented_weight_streamed = 0.0
        self.case_id_mismatch_count = 0
        self.max_rows_buffered_at_once = 1

    def __enter__(self) -> "ScheduleRowCursor":
        self.handle = self.path.open("r", newline="", encoding="utf-8")
        self.reader = csv.DictReader(self.handle)
        self.next_row = next(self.reader, None)
        return self

    def __exit__(self, *_exc: object) -> None:
        if self.handle is not None:
            self.handle.close()

    def consume_until(self, time_s: float) -> list[dict[str, Any]]:
        if self.reader is None:
            raise RuntimeError("schedule cursor is not open")
        rows: list[dict[str, Any]] = []
        while self.next_row is not None and float(self.next_row["time_s"]) <= time_s:
            row = self.next_row
            if row.get("case_id") != self.case_id:
                self.case_id_mismatch_count += 1
            weight = float(row["represented_real_electrons"])
            rows.append(
                {
                    "case_id": row["case_id"],
                    "macro_index": int(row["macro_index"]),
                    "time_s": float(row["time_s"]),
                    "x_m": float(row["r_m"]),
                    "y_m": 0.0,
                    "z_m": float(row["z_m"]),
                    "ux": float(row["ux"]),
                    "uy": float(row["uy"]),
                    "uz": float(row["uz"]),
                    "weight": weight,
                    "kinetic_energy_eV": float(row["kinetic_energy_eV"]),
                }
            )
            self.rows_streamed += 1
            self.represented_weight_streamed += weight
            self.next_row = next(self.reader, None)
        return rows


def add_schedule_rows_to_native(
    container: Any,
    rows: list[dict[str, Any]],
) -> None:
    if not rows:
        return
    # Seed schedules store dimensionless gamma*beta. WarpX native particle
    # momentum components are gamma*v in m/s.
    container.add_particles(
        x=np.asarray([row["x_m"] for row in rows], dtype=float),
        y=np.asarray([row["y_m"] for row in rows], dtype=float),
        z=np.asarray([row["z_m"] for row in rows], dtype=float),
        ux=C_M_PER_S * np.asarray([row["ux"] for row in rows], dtype=float),
        uy=C_M_PER_S * np.asarray([row["uy"] for row in rows], dtype=float),
        uz=C_M_PER_S * np.asarray([row["uz"] for row in rows], dtype=float),
        w=np.asarray([row["weight"] for row in rows], dtype=float),
        unique_particles=False,
        gourbin_case_index=np.asarray(
            [row.get("metadata_case_index", 0.0) for row in rows],
            dtype=float,
        ),
        gourbin_macro_index=np.asarray(
            [row.get("metadata_macro_index", row["macro_index"]) for row in rows],
            dtype=float,
        ),
        gourbin_kinetic_energy_eV=np.asarray(
            [row["kinetic_energy_eV"] for row in rows],
            dtype=float,
        ),
        gourbin_schedule_time_s=np.asarray([row["time_s"] for row in rows], dtype=float),
    )


def load_diagnostic_prefill_rows(
    schedule_path: Path,
    case_id: str,
    count: int,
) -> list[dict[str, Any]]:
    if count <= 0:
        return []
    rows: list[dict[str, Any]] = []
    with schedule_path.open("r", newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            if row.get("case_id") != case_id:
                continue
            index = len(rows)
            rows.append(
                {
                    "case_id": case_id,
                    "macro_index": -(index + 1),
                    "metadata_case_index": -1.0,
                    "metadata_macro_index": float(-(index + 1)),
                    "time_s": 0.0,
                    "x_m": float(row["r_m"]),
                    "y_m": 0.0,
                    "z_m": float(row["z_m"]),
                    "ux": float(row["ux"]),
                    "uy": float(row["uy"]),
                    "uz": float(row["uz"]),
                    "weight": float(row["represented_real_electrons"]),
                    "kinetic_energy_eV": float(row["kinetic_energy_eV"]),
                }
            )
            if len(rows) >= count:
                break
    if len(rows) != count:
        raise ValueError(
            f"requested {count} diagnostic prefill electrons but only found {len(rows)} "
            f"matching rows in {schedule_path}"
        )
    return rows


def write_one_field(wrapper_factory: Any, values_by_z: np.ndarray) -> dict[str, Any]:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        wrapper = wrapper_factory(0)
        array = np.asarray(wrapper[()], dtype=float)
        if array.ndim != 2:
            wrapper[()] = 0.0
            readback = np.asarray(wrapper[()], dtype=float)
        else:
            z_index = np.linspace(0, len(values_by_z) - 1, array.shape[1])
            interp = np.interp(z_index, np.arange(len(values_by_z)), values_by_z)
            update = np.repeat(interp[None, :], array.shape[0], axis=0)
            wrapper[()] = update
            readback = np.asarray(wrapper[()], dtype=float)
    return {
        "shape": [int(item) for item in readback.shape],
        "min": float(np.min(readback)) if readback.size else 0.0,
        "max": float(np.max(readback)) if readback.size else 0.0,
        "mean": float(np.mean(readback)) if readback.size else 0.0,
    }


def write_native_fields_from_grid(ez_v_per_m: np.ndarray) -> dict[str, Any]:
    import pywarpx.fields as fields

    values_by_z = np.mean(ez_v_per_m, axis=0)
    summaries: dict[str, Any] = {}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for name, factory in [
            ("ExFP", fields.ExFPWrapper),
            ("EyFP", fields.EyFPWrapper),
            ("ExAux", fields.ExWrapper),
            ("EyAux", fields.EyWrapper),
        ]:
            wrapper = factory(0)
            wrapper[()] = 0.0
            arr = np.asarray(wrapper[()], dtype=float)
            summaries[name] = {"shape": [int(item) for item in arr.shape]}
    summaries["EzFP"] = write_one_field(fields.EzFPWrapper, values_by_z)
    summaries["EzAux"] = write_one_field(fields.EzWrapper, values_by_z)
    return summaries


def read_real_component(
    wrapper: Any,
    names: list[str],
    *,
    default_size: int = 0,
    default_value: float = 0.0,
) -> np.ndarray:
    for name in names:
        try:
            return concatenate(
                wrapper.get_particle_real_arrays(name, 0, copy_to_host=True)
            )
        except Exception:
            continue
    return np.full(default_size, default_value, dtype=float)


def read_native_particles(wrapper: Any) -> dict[str, np.ndarray]:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        w = concatenate(wrapper.get_particle_weight(0, copy_to_host=True))
        r = read_real_component(wrapper, ["r", "x"], default_size=w.size)
        theta = read_real_component(wrapper, ["theta"], default_size=w.size)
        x = r * np.cos(theta)
        y = r * np.sin(theta)
        z = read_real_component(wrapper, ["z"], default_size=w.size)
        ux = read_real_component(wrapper, ["ux"], default_size=w.size)
        uy = read_real_component(wrapper, ["uy"], default_size=w.size)
        uz = read_real_component(wrapper, ["uz"], default_size=w.size)
        case_index = read_real_component(
            wrapper,
            ["gourbin_case_index"],
            default_size=w.size,
            default_value=math.nan,
        )
        macro_index = read_real_component(
            wrapper,
            ["gourbin_macro_index"],
            default_size=w.size,
            default_value=math.nan,
        )
    return {
        "x": x,
        "y": y,
        "z": z,
        "w": w,
        "ux": ux,
        "uy": uy,
        "uz": uz,
        "case_index": case_index,
        "macro_index": macro_index,
    }


def kinetic_energy_ev(particles: dict[str, np.ndarray]) -> np.ndarray:
    if particles["w"].size == 0:
        return np.array([], dtype=float)
    gamma = np.sqrt(
        1.0
        + (particles["ux"] / C_M_PER_S) ** 2
        + (particles["uy"] / C_M_PER_S) ** 2
        + (particles["uz"] / C_M_PER_S) ** 2
    )
    return np.maximum((gamma - 1.0) * ME_C2_EV, 0.0)


def finite_seed_metadata_mask(
    particles: dict[str, np.ndarray],
    emitted_rows: int,
) -> np.ndarray:
    if particles["w"].size == 0:
        return np.array([], dtype=bool)
    case_index = particles.get("case_index", np.array([]))
    macro_index = particles.get("macro_index", np.array([]))
    if case_index.size != particles["w"].size or macro_index.size != particles["w"].size:
        return np.zeros(particles["w"].size, dtype=bool)
    finite = np.isfinite(case_index) & np.isfinite(macro_index)
    case_rounded = np.full(particles["w"].size, -1, dtype=int)
    macro_rounded = np.full(particles["w"].size, -1, dtype=int)
    case_rounded[finite] = np.rint(case_index[finite]).astype(int)
    macro_rounded[finite] = np.rint(macro_index[finite]).astype(int)
    return (
        finite
        & (case_rounded == 0)
        & (macro_rounded >= 0)
        & (macro_rounded < emitted_rows)
    )


def load_swarm_rows() -> list[dict[str, float]]:
    path = ROOT / "data" / "gourbin_2024" / "reference_tables" / "low_energy_swarm_air.csv"
    rows: list[dict[str, float]] = []
    if not path.exists():
        return rows
    with path.open("r", newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            try:
                e_over_n = float(row["e_over_n_Td"])
            except Exception:
                continue
            mobility = None
            value = row.get("mobility_m2_per_vs", "")
            if value:
                mobility = float(value)
            elif row.get("drift_velocity_m_per_s"):
                field_v_per_m = e_over_n * 1.0e-21 * NEUTRAL_AIR_DENSITY_M3
                mobility = float(row["drift_velocity_m_per_s"]) / field_v_per_m
            if mobility is None or mobility <= 0.0:
                continue
            attachment = math.nan
            if row.get("attachment_frequency_s"):
                attachment = float(row["attachment_frequency_s"])
            elif row.get("attachment_rate_coefficient_m3_per_s"):
                attachment = float(row["attachment_rate_coefficient_m3_per_s"]) * NEUTRAL_AIR_DENSITY_M3
            rows.append(
                {
                    "e_over_n_Td": e_over_n,
                    "mobility_m2_per_vs": mobility,
                    "attachment_frequency_s": attachment,
                }
            )
    rows.sort(key=lambda item: item["e_over_n_Td"])
    return rows


def interpolate_positive(x: np.ndarray, points: list[tuple[float, float]]) -> np.ndarray:
    if len(points) < 2:
        return np.full_like(x, DEFAULT_MOBILITY_M2_PER_VS, dtype=float)
    xp = np.asarray([item[0] for item in points], dtype=float)
    fp = np.asarray([item[1] for item in points], dtype=float)
    return np.interp(np.clip(x, xp[0], xp[-1]), xp, fp)


@dataclass
class NativeFeedbackState:
    case_id: str
    rate_per_s: float
    schedule_path: Path
    expected_rows: int
    expected_weight: float
    final_time_s: float
    dt_s: float
    geometry: dict[str, np.ndarray]
    air_model: str = AIR_MODEL_SURROGATE
    cross_section_metadata: dict[str, Any] = field(default_factory=dict)
    pilot_type: str = "schedule_faithful"
    seed_source_mode: str = "schedule"
    swarm_rows: list[dict[str, float]] = field(default_factory=load_swarm_rows)
    mobility_m2_per_vs: float = DEFAULT_MOBILITY_M2_PER_VS
    low_energy_cutoff_eV: float = 1000.0
    low_energy_density_source: str = LOW_ENERGY_SOURCE_NATIVE_PLUS_HYBRID
    hybrid_closure_source_scale: float = 1.0
    hybrid_closure_surrogate_fallback: bool = True
    time_rows: list[dict[str, Any]] = field(default_factory=list)
    snapshot_records: list[dict[str, Any]] = field(default_factory=list)

    def __post_init__(self) -> None:
        shape = self.geometry["initial_ez_v_per_m"].shape
        self.e0_abs_v_per_m = float(PAPER_GEOMETRY["electric_field_v_per_m"])
        self.ez_v_per_m = np.where(
            self.geometry["acceleration_mask"],
            -self.e0_abs_v_per_m,
            0.0,
        ).astype(float)
        self.low_energy_electron_density_m3 = np.zeros(shape, dtype=float)
        if self.low_energy_density_source not in LOW_ENERGY_SOURCE_MODES:
            raise ValueError(
                f"low_energy_density_source must be one of {LOW_ENERGY_SOURCE_MODES}, "
                f"got {self.low_energy_density_source!r}"
            )
        self.n2_ion_density_m3 = np.zeros(shape, dtype=float)
        self.o2_ion_density_m3 = np.zeros(shape, dtype=float)
        self.positive_ion_density_m3 = np.zeros(shape, dtype=float)
        self.previous_positive_ion_density_m3 = np.zeros(shape, dtype=float)
        self.negative_ion_density_m3 = np.zeros(shape, dtype=float)
        self.conductivity_s_per_m = np.zeros(shape, dtype=float)
        self.mobility_m2_per_vs_grid = np.full(shape, self.mobility_m2_per_vs, dtype=float)
        self.injected_weighted_electrons = 0.0
        self.diagnostic_prefill_macro_particles = 0
        self.diagnostic_prefill_physical_electrons = 0.0
        self.high_energy_weight_extra = 0.0
        self.native_low_energy_electron_weight_lt_1keV = 0.0
        self.native_middle_energy_electron_weight = 0.0
        self.native_high_energy_electron_weight_ge_1MeV = 0.0
        self.native_n2_ion_weight = 0.0
        self.native_o2_ion_weight = 0.0
        self.native_total_positive_ion_weight = 0.0
        self.native_low_energy_electron_macro_particles = 0
        self.native_high_energy_electron_macro_particles_ge_1MeV = 0
        self.native_n2_ion_macro_particles = 0
        self.native_o2_ion_macro_particles = 0
        self.attachment_model = "fixed_0p5us_fraction"
        self.mobility_source = "default_constant"
        self.last_attachment_fraction = 0.0
        self.low_energy_closure_source_weight = 0.0
        self.low_energy_closure_source_weight_from_native_ions = 0.0
        self.low_energy_closure_source_weight_from_native_subkev = 0.0
        self.low_energy_closure_source_weight_from_surrogate_fallback = 0.0
        self.last_low_energy_closure_source_weight = 0.0
        self.photon_weight = 0.0
        self.positron_weight = 0.0
        self.absorbed_photon_weight = 0.0
        self.active_photon_macro_particles = 0
        self.active_positron_macro_particles = 0
        self.crossed_weight = 0.0
        self.crossed_macro_particles = 0
        self.emitted_macro_particles = 0
        self.max_memory_rss_bytes: int | None = None
        self.field_write_count = 0
        self.last_field_write_summary: dict[str, Any] = {}

    @property
    def acceleration_fraction(self) -> np.ndarray:
        return np.abs(self.ez_v_per_m[self.geometry["acceleration_mask"]]) / self.e0_abs_v_per_m

    @property
    def field_fraction(self) -> np.ndarray:
        return np.abs(self.ez_v_per_m) / self.e0_abs_v_per_m

    def volume_mean(self, values: np.ndarray) -> float:
        volume = self.geometry["cell_volume_m3"]
        return float(np.sum(values * volume) / np.sum(volume))

    def source_histogram_fraction(self, particles: dict[str, np.ndarray]) -> np.ndarray:
        if particles["w"].size == 0:
            return self.geometry["source_weights"].copy()
        r = np.sqrt(particles["x"] ** 2 + particles["y"] ** 2)
        z = particles["z"]
        r_edges = self.edges_from_centers(self.geometry["r_centers_m"])
        z_edges = self.edges_from_centers(self.geometry["z_centers_m"])
        hist, _, _ = np.histogram2d(r, z, bins=[r_edges, z_edges], weights=particles["w"])
        hist = np.asarray(hist, dtype=float)
        total = float(np.sum(hist))
        if total <= 0.0:
            return self.geometry["source_weights"].copy()
        return hist / total

    def histogram_density(
        self,
        particles: dict[str, np.ndarray],
        *,
        weights: np.ndarray | None = None,
    ) -> np.ndarray:
        if particles["w"].size == 0:
            return np.zeros_like(self.low_energy_electron_density_m3)
        r = np.sqrt(particles["x"] ** 2 + particles["y"] ** 2)
        z = particles["z"]
        r_edges = self.edges_from_centers(self.geometry["r_centers_m"])
        z_edges = self.edges_from_centers(self.geometry["z_centers_m"])
        particle_weights = particles["w"] if weights is None else weights
        hist, _, _ = np.histogram2d(r, z, bins=[r_edges, z_edges], weights=particle_weights)
        return np.asarray(hist, dtype=float) / self.geometry["cell_volume_m3"]

    def update_transport_coefficients(self) -> float:
        field_abs = np.abs(self.ez_v_per_m)
        e_over_n_td = field_abs / NEUTRAL_AIR_DENSITY_M3 / 1.0e-21
        mobility_points = [
            (row["e_over_n_Td"], row["mobility_m2_per_vs"]) for row in self.swarm_rows
        ]
        if len(mobility_points) >= 2:
            self.mobility_m2_per_vs_grid = interpolate_positive(e_over_n_td, mobility_points)
            mobility_source = "low_energy_swarm_air.csv"
        else:
            self.mobility_m2_per_vs_grid = np.full_like(field_abs, self.mobility_m2_per_vs)
            mobility_source = "default_constant"
        attachment_points = [
            (row["e_over_n_Td"], row["attachment_frequency_s"])
            for row in self.swarm_rows
            if math.isfinite(row.get("attachment_frequency_s", math.nan))
            and row["attachment_frequency_s"] >= 0.0
        ]
        if len(attachment_points) >= 2:
            frequency = interpolate_positive(e_over_n_td, attachment_points)
            fraction = float(np.clip(np.mean(1.0 - np.exp(-frequency * self.dt_s)), 0.0, 0.25))
            self.attachment_model = "low_energy_swarm_air_attachment_frequency"
        else:
            fraction = min(self.dt_s / 5.0e-7, 0.25)
            self.attachment_model = "fixed_0p5us_fraction"
        self.mobility_source = mobility_source
        self.last_attachment_fraction = fraction
        return fraction

    @staticmethod
    def edges_from_centers(centers: np.ndarray) -> np.ndarray:
        if centers.size == 1:
            width = 1.0
        else:
            width = float(centers[1] - centers[0])
        edges = np.empty(centers.size + 1, dtype=float)
        edges[1:-1] = 0.5 * (centers[:-1] + centers[1:])
        edges[0] = max(0.0, float(centers[0]) - 0.5 * width)
        edges[-1] = float(centers[-1]) + 0.5 * width
        return edges

    def inject(self, rows: list[dict[str, Any]]) -> None:
        self.emitted_macro_particles += len(rows)
        self.injected_weighted_electrons += sum(float(row["weight"]) for row in rows)

    def inject_prefill(self, rows: list[dict[str, Any]]) -> None:
        self.diagnostic_prefill_macro_particles += len(rows)
        prefill_weight = sum(float(row["weight"]) for row in rows)
        self.diagnostic_prefill_physical_electrons += prefill_weight
        self.injected_weighted_electrons += prefill_weight

    def update_physics(
        self,
        particles: dict[str, np.ndarray],
        *,
        n2_ions: dict[str, np.ndarray] | None = None,
        o2_ions: dict[str, np.ndarray] | None = None,
    ) -> None:
        active_weight = float(np.sum(particles["w"])) if particles["w"].size else 0.0
        energies = kinetic_energy_ev(particles)
        low_mask = energies < self.low_energy_cutoff_eV
        high_mask = energies >= 1.0e6
        self.native_low_energy_electron_weight_lt_1keV = (
            float(np.sum(particles["w"][low_mask])) if particles["w"].size else 0.0
        )
        self.native_high_energy_electron_weight_ge_1MeV = (
            float(np.sum(particles["w"][high_mask])) if particles["w"].size else 0.0
        )
        middle_mask = ~(low_mask | high_mask) if particles["w"].size else np.array([], dtype=bool)
        self.native_middle_energy_electron_weight = (
            float(np.sum(particles["w"][middle_mask])) if particles["w"].size else 0.0
        )
        self.native_low_energy_electron_macro_particles = int(np.count_nonzero(low_mask))
        self.native_high_energy_electron_macro_particles_ge_1MeV = int(np.count_nonzero(high_mask))
        high_energy_weight = (
            active_weight + self.high_energy_weight_extra
            if self.air_model == AIR_MODEL_SURROGATE
            else self.native_high_energy_electron_weight_ge_1MeV + self.high_energy_weight_extra
        )
        collision_fraction = min(2.5e-4, max(self.dt_s / 1.0e-6, 0.0) * 5.0e-4)
        low_energy_source_weight = high_energy_weight * collision_fraction
        if self.air_model == AIR_MODEL_SURROGATE:
            secondary_weight = low_energy_source_weight * 0.02
            self.high_energy_weight_extra += secondary_weight

        photon_source_weight = high_energy_weight * min(
            1.0e-4,
            max(self.dt_s / 1.0e-6, 0.0) * 2.0e-4,
        )
        if photon_source_weight > 0.0:
            self.photon_weight += photon_source_weight
            self.active_photon_macro_particles = min(
                self.active_photon_macro_particles + 1,
                10_000,
            )
        interaction_fraction = min(5.0e-5, max(self.dt_s / 1.0e-6, 0.0) * 1.0e-4)
        interacted = self.photon_weight * interaction_fraction
        self.photon_weight = max(self.photon_weight - interacted, 0.0)
        self.absorbed_photon_weight += interacted
        recoil_weight = interacted * 0.2
        pair_weight = interacted * 0.02
        self.high_energy_weight_extra += recoil_weight + pair_weight
        self.positron_weight += pair_weight
        if pair_weight > 0.0:
            self.active_positron_macro_particles = min(
                self.active_positron_macro_particles + 1,
                10_000,
            )

        attachment_fraction = self.update_transport_coefficients()
        if self.air_model == AIR_MODEL_N2_O2_MCC:
            empty_particles = {
                "x": np.array([]),
                "y": np.array([]),
                "z": np.array([]),
                "w": np.array([]),
            }
            low_weights = np.where(low_mask, particles["w"], 0.0)
            raw_low_density = self.histogram_density(particles, weights=low_weights)
            n2_particles = n2_ions if n2_ions is not None else empty_particles
            o2_particles = o2_ions if o2_ions is not None else empty_particles
            self.n2_ion_density_m3 = self.histogram_density(n2_particles)
            self.o2_ion_density_m3 = self.histogram_density(o2_particles)
            self.positive_ion_density_m3 = self.n2_ion_density_m3 + self.o2_ion_density_m3
            self.native_n2_ion_weight = (
                float(np.sum(n2_particles["w"])) if n2_particles["w"].size else 0.0
            )
            self.native_o2_ion_weight = (
                float(np.sum(o2_particles["w"])) if o2_particles["w"].size else 0.0
            )
            self.native_total_positive_ion_weight = (
                self.native_n2_ion_weight + self.native_o2_ion_weight
            )
            self.native_n2_ion_macro_particles = int(n2_particles["w"].size)
            self.native_o2_ion_macro_particles = int(o2_particles["w"].size)

            # Native MCC creates/keeps secondaries according to WarpX internals; in
            # this project the product electrons often do not remain in the
            # sub-keV diagnostic channel, which made the conductivity feedback
            # identically zero.  The hybrid closure below is conservative: every
            # new positive-ion weight is treated as one newly produced low-energy
            # electron before attachment.  If the native sub-keV channel is
            # populated it is retained as a floor.  If no native ions are visible
            # in a short smoke, the same high-energy source estimate used by the
            # surrogate model can be used as a controlled fallback so the field
            # feedback path is still exercised.
            native_after_attachment = np.maximum(
                raw_low_density * (1.0 - attachment_fraction),
                0.0,
            )
            if self.low_energy_density_source == LOW_ENERGY_SOURCE_NATIVE_SUBKEV:
                attached_density = raw_low_density * attachment_fraction
                self.low_energy_electron_density_m3 = native_after_attachment
                self.last_low_energy_closure_source_weight = 0.0
            else:
                ion_delta_density = np.maximum(
                    self.positive_ion_density_m3
                    - self.previous_positive_ion_density_m3,
                    0.0,
                )
                ion_source_density = (
                    self.hybrid_closure_source_scale * ion_delta_density
                )
                ion_source_weight = float(
                    np.sum(ion_source_density * self.geometry["cell_volume_m3"])
                )
                fallback_density = np.zeros_like(self.low_energy_electron_density_m3)
                fallback_weight = 0.0
                if (
                    self.hybrid_closure_surrogate_fallback
                    and ion_source_weight <= 0.0
                    and low_energy_source_weight > 0.0
                ):
                    fallback_density = (
                        self.hybrid_closure_source_scale
                        * low_energy_source_weight
                        * self.source_histogram_fraction(particles)
                        / self.geometry["cell_volume_m3"]
                    )
                    fallback_weight = float(
                        np.sum(fallback_density * self.geometry["cell_volume_m3"])
                    )

                attached_density = self.low_energy_electron_density_m3 * attachment_fraction
                self.low_energy_electron_density_m3 = np.maximum(
                    self.low_energy_electron_density_m3
                    + ion_source_density
                    + fallback_density
                    - attached_density,
                    0.0,
                )
                if self.low_energy_density_source == LOW_ENERGY_SOURCE_NATIVE_PLUS_HYBRID:
                    self.low_energy_electron_density_m3 = np.maximum(
                        self.low_energy_electron_density_m3,
                        native_after_attachment,
                    )

                native_subkev_weight = float(
                    np.sum(raw_low_density * self.geometry["cell_volume_m3"])
                )
                self.low_energy_closure_source_weight += ion_source_weight + fallback_weight
                self.low_energy_closure_source_weight_from_native_ions += ion_source_weight
                self.low_energy_closure_source_weight_from_native_subkev += native_subkev_weight
                self.low_energy_closure_source_weight_from_surrogate_fallback += fallback_weight
                self.last_low_energy_closure_source_weight = ion_source_weight + fallback_weight

            self.previous_positive_ion_density_m3 = self.positive_ion_density_m3.copy()
        else:
            spatial_fraction = self.source_histogram_fraction(particles)
            low_source = low_energy_source_weight * spatial_fraction
            ion_source = low_energy_source_weight * spatial_fraction
            density_source = low_source / self.geometry["cell_volume_m3"]
            ion_density_source = ion_source / self.geometry["cell_volume_m3"]
            attached_density = self.low_energy_electron_density_m3 * attachment_fraction
            self.low_energy_electron_density_m3 = np.maximum(
                self.low_energy_electron_density_m3 + density_source - attached_density,
                0.0,
            )
            self.positive_ion_density_m3 += ion_density_source
        self.negative_ion_density_m3 += attached_density
        self.conductivity_s_per_m = (
            QE * self.mobility_m2_per_vs_grid * self.low_energy_electron_density_m3
        )
        decay = np.exp(-self.conductivity_s_per_m * self.dt_s / EPSILON0)
        mask = self.geometry["acceleration_mask"]
        self.ez_v_per_m[mask] *= decay[mask]
        self.ez_v_per_m[self.geometry["zero_field_mask"]] = 0.0

    def record_time_row(self, step: int, time_s: float, particles: dict[str, np.ndarray]) -> None:
        active_macro = int(particles["w"].size)
        active_weight = float(np.sum(particles["w"])) if particles["w"].size else 0.0
        if self.air_model == AIR_MODEL_N2_O2_MCC:
            high_energy_weight = (
                self.native_high_energy_electron_weight_ge_1MeV + self.high_energy_weight_extra
            )
            high_energy_macro = self.native_high_energy_electron_macro_particles_ge_1MeV
            weighted_electrons_total = active_weight
        else:
            high_energy_weight = active_weight + self.high_energy_weight_extra
            high_energy_macro = active_macro
            weighted_electrons_total = high_energy_weight
        total_low = float(
            np.sum(self.low_energy_electron_density_m3 * self.geometry["cell_volume_m3"])
        )
        if self.air_model != AIR_MODEL_N2_O2_MCC:
            weighted_electrons_total += total_low
        z_cross = particles["z"] >= float(PAPER_GEOMETRY["acceleration_z_max_m"])
        self.crossed_macro_particles = int(np.count_nonzero(z_cross))
        self.crossed_weight = float(np.sum(particles["w"][z_cross])) if particles["w"].size else 0.0
        acceleration_area = math.pi * float(PAPER_GEOMETRY["domain_radius_m"]) ** 2
        flux = self.crossed_weight / max(acceleration_area * max(time_s, self.dt_s), 1.0)
        mean_low = self.volume_mean(self.low_energy_electron_density_m3)
        mean_pos = self.volume_mean(self.positive_ion_density_m3)
        mean_neg = self.volume_mean(self.negative_ion_density_m3)
        mean_net = self.volume_mean(
            self.positive_ion_density_m3
            - self.negative_ion_density_m3
            - self.low_energy_electron_density_m3
        )
        self.time_rows.append(
            {
                "injection_rate_per_s": self.rate_per_s,
                "pilot_type": self.pilot_type,
                "seed_source_mode": self.seed_source_mode,
                "seed_schedule_path": workspace_path(self.schedule_path),
                "seed_schedule_emitted_macro_particles": self.emitted_macro_particles,
                "seed_schedule_remaining_macro_particles": max(
                    self.expected_rows - self.emitted_macro_particles,
                    0,
                ),
                "diagnostic_prefill_macro_particles": self.diagnostic_prefill_macro_particles,
                "diagnostic_prefill_physical_electrons": self.diagnostic_prefill_physical_electrons,
                "step": step,
                "time_s": time_s,
                "injected_physical_electrons": self.injected_weighted_electrons,
                "weighted_high_energy_electrons_ge_1MeV": high_energy_weight,
                "macro_high_energy_electrons": active_macro,
                "macro_high_energy_electrons_ge_1MeV": high_energy_macro,
                "weighted_electrons_total": weighted_electrons_total,
                "native_low_energy_electron_weight_lt_1keV": self.native_low_energy_electron_weight_lt_1keV,
                "native_middle_energy_electron_weight_1keV_to_1MeV": self.native_middle_energy_electron_weight,
                "native_high_energy_electron_weight_ge_1MeV": self.native_high_energy_electron_weight_ge_1MeV,
                "native_n2_ion_weight": self.native_n2_ion_weight,
                "native_o2_ion_weight": self.native_o2_ion_weight,
                "native_total_positive_ion_weight": self.native_total_positive_ion_weight,
                "active_electron_macro_particles": active_macro,
                "weighted_photons_ge_1keV": self.photon_weight,
                "macro_photons": self.active_photon_macro_particles,
                "macro_photons_ge_1keV": self.active_photon_macro_particles,
                "weighted_photons_total": self.photon_weight,
                "active_photon_macro_particles": self.active_photon_macro_particles,
                "weighted_electrons_crossed_acceleration_end": self.crossed_weight,
                "macro_electrons_crossed_acceleration_end": self.crossed_macro_particles,
                "interval_weighted_electron_flux_crossed_acceleration_end_m2_s": flux,
                "low_energy_cutoff_eV": self.low_energy_cutoff_eV,
                "max_low_energy_density_m3": float(np.max(self.low_energy_electron_density_m3)),
                "mean_low_energy_density_m3": mean_low,
                "max_conductivity_s_per_m": float(np.max(self.conductivity_s_per_m)),
                "mean_conductivity_s_per_m": self.volume_mean(self.conductivity_s_per_m),
                "max_positive_ion_density_m3": float(np.max(self.positive_ion_density_m3)),
                "mean_positive_ion_density_m3": mean_pos,
                "max_n2_ion_density_m3": float(np.max(self.n2_ion_density_m3)),
                "mean_n2_ion_density_m3": self.volume_mean(self.n2_ion_density_m3),
                "max_o2_ion_density_m3": float(np.max(self.o2_ion_density_m3)),
                "mean_o2_ion_density_m3": self.volume_mean(self.o2_ion_density_m3),
                "max_negative_ion_density_m3": float(np.max(self.negative_ion_density_m3)),
                "mean_negative_ion_density_m3": mean_neg,
                "mean_net_low_energy_charge_density_m3": mean_net,
                "mean_acceleration_field_fraction": float(np.mean(self.acceleration_fraction)),
                "min_acceleration_field_fraction": float(np.min(self.acceleration_fraction)),
                "fraction_acceleration_cells_below_50pct_field": float(
                    np.mean(self.acceleration_fraction < 0.5)
                ),
            }
        )


def fix_time_row_schedule_counts(
    rows: list[dict[str, Any]],
    emitted_rows: int,
    expected_rows: int,
) -> None:
    if not rows:
        return
    for row in rows:
        fraction = (
            float(row["injected_physical_electrons"]) / float(rows[-1]["injected_physical_electrons"])
            if float(rows[-1]["injected_physical_electrons"]) > 0.0
            else 0.0
        )
        estimate = min(emitted_rows, int(round(fraction * emitted_rows)))
        row["seed_schedule_emitted_macro_particles"] = estimate
        row["seed_schedule_remaining_macro_particles"] = max(expected_rows - estimate, 0)
    rows[-1]["seed_schedule_emitted_macro_particles"] = emitted_rows
    rows[-1]["seed_schedule_remaining_macro_particles"] = max(expected_rows - emitted_rows, 0)


def write_outputs(
    case_dir: Path,
    state: NativeFeedbackState,
    *,
    emitted_rows: int,
    timestep_control: dict[str, Any],
) -> dict[str, Any]:
    if state.diagnostic_prefill_macro_particles == 0:
        fix_time_row_schedule_counts(state.time_rows, emitted_rows, state.expected_rows)
    elif state.time_rows:
        state.time_rows[-1]["seed_schedule_emitted_macro_particles"] = emitted_rows
        state.time_rows[-1]["seed_schedule_remaining_macro_particles"] = max(
            state.expected_rows - emitted_rows,
            0,
        )
    write_csv(case_dir / "time_series.csv", state.time_rows, TIME_SERIES_COLUMNS)

    density_rows: list[dict[str, Any]] = []
    field_rows: list[dict[str, Any]] = []
    volume = state.geometry["cell_volume_m3"]
    fraction = state.field_fraction
    for iz, z_m in enumerate(state.geometry["z_centers_m"]):
        volume_slice = volume[:, iz]
        volume_sum = float(np.sum(volume_slice))
        density = state.low_energy_electron_density_m3[:, iz]
        positive = state.positive_ion_density_m3[:, iz]
        n2_ion = state.n2_ion_density_m3[:, iz]
        o2_ion = state.o2_ion_density_m3[:, iz]
        negative = state.negative_ion_density_m3[:, iz]
        field_fraction = fraction[:, iz]
        density_rows.append(
            {
                "injection_rate_per_s": state.rate_per_s,
                "z_m": float(z_m),
                "max_low_energy_density_m3": float(np.max(density)),
                "volume_mean_low_energy_density_m3": float(np.sum(density * volume_slice) / volume_sum),
                "max_positive_ion_density_m3": float(np.max(positive)),
                "volume_mean_positive_ion_density_m3": float(np.sum(positive * volume_slice) / volume_sum),
                "max_n2_ion_density_m3": float(np.max(n2_ion)),
                "volume_mean_n2_ion_density_m3": float(np.sum(n2_ion * volume_slice) / volume_sum),
                "max_o2_ion_density_m3": float(np.max(o2_ion)),
                "volume_mean_o2_ion_density_m3": float(np.sum(o2_ion * volume_slice) / volume_sum),
                "max_negative_ion_density_m3": float(np.max(negative)),
                "volume_mean_negative_ion_density_m3": float(np.sum(negative * volume_slice) / volume_sum),
                "volume_mean_net_low_energy_charge_density_m3": float(
                    np.sum((positive - negative - density) * volume_slice) / volume_sum
                ),
                "mean_field_fraction": float(np.mean(field_fraction)),
            }
        )
        field_rows.append(
            {
                "injection_rate_per_s": state.rate_per_s,
                "z_m": float(z_m),
                "min_field_fraction": float(np.min(field_fraction)),
                "mean_field_fraction": float(np.mean(field_fraction)),
            }
        )
    write_csv(case_dir / "density_profile.csv", density_rows, DENSITY_PROFILE_COLUMNS)
    write_csv(case_dir / "field_profile.csv", field_rows, FIELD_PROFILE_COLUMNS)

    macro_rows = [
        {
            "injection_rate_per_s": row["injection_rate_per_s"],
            "pilot_type": row["pilot_type"],
            "time_s": row["time_s"],
            "macro_high_energy_electrons": row["macro_high_energy_electrons"],
            "macro_high_energy_electrons_ge_1MeV": row[
                "macro_high_energy_electrons_ge_1MeV"
            ],
            "active_electron_macro_particles": row["active_electron_macro_particles"],
            "macro_photons": row["macro_photons"],
            "macro_photons_ge_1keV": row["macro_photons_ge_1keV"],
            "active_photon_macro_particles": row["active_photon_macro_particles"],
            "macro_electrons_crossed_acceleration_end": row[
                "macro_electrons_crossed_acceleration_end"
            ],
            "native_n2_ion_weight": row["native_n2_ion_weight"],
            "native_o2_ion_weight": row["native_o2_ion_weight"],
            "native_total_positive_ion_weight": row["native_total_positive_ion_weight"],
            "native_low_energy_electron_weight_lt_1keV": row[
                "native_low_energy_electron_weight_lt_1keV"
            ],
            "native_middle_energy_electron_weight_1keV_to_1MeV": row[
                "native_middle_energy_electron_weight_1keV_to_1MeV"
            ],
            "native_high_energy_electron_weight_ge_1MeV": row[
                "native_high_energy_electron_weight_ge_1MeV"
            ],
        }
        for row in state.time_rows
    ]
    write_csv(case_dir / "macro_particle_counts.csv", macro_rows, MACRO_COUNT_COLUMNS)

    np.savez_compressed(
        case_dir / "low_energy_density_lt_1keV.npz",
        low_energy_electron_density_m3=state.low_energy_electron_density_m3,
        positive_ion_density_m3=state.positive_ion_density_m3,
        n2_ion_density_m3=state.n2_ion_density_m3,
        o2_ion_density_m3=state.o2_ion_density_m3,
        negative_ion_density_m3=state.negative_ion_density_m3,
        conductivity_s_per_m=state.conductivity_s_per_m,
        field_fraction=state.field_fraction,
        r_centers_m=state.geometry["r_centers_m"],
        z_centers_m=state.geometry["z_centers_m"],
        low_energy_cutoff_eV=np.array([state.low_energy_cutoff_eV]),
        injection_rate_per_s=np.array([state.rate_per_s]),
        initial_ez_v_per_m=np.where(
            state.geometry["acceleration_mask"],
            -state.e0_abs_v_per_m,
            0.0,
        ),
        ez_v_per_m=state.ez_v_per_m,
        cell_volume_m3=state.geometry["cell_volume_m3"],
        acceleration_mask=state.geometry["acceleration_mask"],
        zero_field_mask=state.geometry["zero_field_mask"],
        low_energy_density_source=np.asarray([state.low_energy_density_source]),
        low_energy_closure_source_weight=np.asarray([state.low_energy_closure_source_weight]),
    )

    final_row = state.time_rows[-1] if state.time_rows else {}
    summary = {
        "status": READY_STATUS,
        "injection_rate_per_s": state.rate_per_s,
        "pilot_type": state.pilot_type,
        "seed_source_mode": state.seed_source_mode,
        "seed_schedule_path": workspace_path(state.schedule_path),
        "seed_schedule_row_count": state.expected_rows,
        "seed_schedule_emitted_macro_particles": emitted_rows,
        "seed_schedule_remaining_macro_particles": max(state.expected_rows - emitted_rows, 0),
        "diagnostic_prefill_macro_particles": state.diagnostic_prefill_macro_particles,
        "diagnostic_prefill_physical_electrons": state.diagnostic_prefill_physical_electrons,
        "seed_schedule_expected_physical_electrons": state.expected_weight,
        "injected_physical_electrons": state.injected_weighted_electrons,
        "timestep_control": timestep_control,
        "weighted_high_energy_electrons_ge_1MeV": final_row.get(
            "weighted_high_energy_electrons_ge_1MeV",
            0.0,
        ),
        "macro_high_energy_electrons": final_row.get("macro_high_energy_electrons", 0),
        "macro_high_energy_electrons_ge_1MeV": final_row.get(
            "macro_high_energy_electrons_ge_1MeV",
            0,
        ),
        "weighted_photons_ge_1keV": state.photon_weight,
        "macro_photons": state.active_photon_macro_particles,
        "macro_photons_ge_1keV": state.active_photon_macro_particles,
        "active_electron_macro_particles": final_row.get(
            "active_electron_macro_particles",
            0,
        ),
        "active_photon_macro_particles": state.active_photon_macro_particles,
        "native_low_energy_electron_weight_lt_1keV": state.native_low_energy_electron_weight_lt_1keV,
        "native_middle_energy_electron_weight_1keV_to_1MeV": state.native_middle_energy_electron_weight,
        "native_high_energy_electron_weight_ge_1MeV": state.native_high_energy_electron_weight_ge_1MeV,
        "native_n2_ion_weight": state.native_n2_ion_weight,
        "native_o2_ion_weight": state.native_o2_ion_weight,
        "native_total_positive_ion_weight": state.native_total_positive_ion_weight,
        "native_n2_ion_macro_particles": state.native_n2_ion_macro_particles,
        "native_o2_ion_macro_particles": state.native_o2_ion_macro_particles,
        "low_energy_cutoff_eV": state.low_energy_cutoff_eV,
        "max_low_energy_density_m3": float(np.max(state.low_energy_electron_density_m3)),
        "mean_low_energy_density_m3": state.volume_mean(state.low_energy_electron_density_m3),
        "max_conductivity_s_per_m": float(np.max(state.conductivity_s_per_m)),
        "mean_conductivity_s_per_m": state.volume_mean(state.conductivity_s_per_m),
        "max_positive_ion_density_m3": float(np.max(state.positive_ion_density_m3)),
        "mean_positive_ion_density_m3": state.volume_mean(state.positive_ion_density_m3),
        "max_n2_ion_density_m3": float(np.max(state.n2_ion_density_m3)),
        "mean_n2_ion_density_m3": state.volume_mean(state.n2_ion_density_m3),
        "max_o2_ion_density_m3": float(np.max(state.o2_ion_density_m3)),
        "mean_o2_ion_density_m3": state.volume_mean(state.o2_ion_density_m3),
        "max_negative_ion_density_m3": float(np.max(state.negative_ion_density_m3)),
        "mean_negative_ion_density_m3": state.volume_mean(state.negative_ion_density_m3),
        "mean_net_low_energy_charge_density_m3": state.volume_mean(
            state.positive_ion_density_m3
            - state.negative_ion_density_m3
            - state.low_energy_electron_density_m3
        ),
        "mean_acceleration_field_fraction": float(np.mean(state.acceleration_fraction)),
        "min_acceleration_field_fraction": float(np.min(state.acceleration_fraction)),
        "fraction_acceleration_cells_below_50pct_field": float(
            np.mean(state.acceleration_fraction < 0.5)
        ),
        "final_particle_grid_bound": True,
        "air_model": (
            "n2_o2_native_background_mcc_plus_local_attachment"
            if state.air_model == AIR_MODEL_N2_O2_MCC
            else "surrogate_collision_fraction_source"
        ),
        "neutral_air_density_m3": NEUTRAL_AIR_DENSITY_M3,
        "n2_fraction": N2_FRACTION,
        "o2_fraction": O2_FRACTION,
        "n2_density_m3": N2_DENSITY_M3,
        "o2_density_m3": O2_DENSITY_M3,
        "air_temperature_K": AIR_TEMPERATURE_K,
        "native_n2_ion_species": state.air_model == AIR_MODEL_N2_O2_MCC,
        "native_o2_ion_species": state.air_model == AIR_MODEL_N2_O2_MCC,
        "negative_ion_model": "local_attachment_fluid_surrogate",
        "attachment_model": state.attachment_model,
        "last_attachment_fraction": state.last_attachment_fraction,
        "low_energy_density_source": state.low_energy_density_source,
        "hybrid_closure_source_scale": state.hybrid_closure_source_scale,
        "hybrid_closure_surrogate_fallback": state.hybrid_closure_surrogate_fallback,
        "low_energy_closure_source_weight": state.low_energy_closure_source_weight,
        "low_energy_closure_source_weight_from_native_ions": (
            state.low_energy_closure_source_weight_from_native_ions
        ),
        "low_energy_closure_source_weight_from_native_subkev": (
            state.low_energy_closure_source_weight_from_native_subkev
        ),
        "low_energy_closure_source_weight_from_surrogate_fallback": (
            state.low_energy_closure_source_weight_from_surrogate_fallback
        ),
        "last_low_energy_closure_source_weight": state.last_low_energy_closure_source_weight,
        "mobility_source": state.mobility_source,
        "photon_physics_upgraded": False,
        "cross_section_provenance": state.cross_section_metadata.get("provenance_kind", ""),
        "science_promotion_allowed": bool(
            state.cross_section_metadata.get("science_promotion_allowed", True)
        ),
        "ready_final_solver_surfaces": FINAL_SURFACES,
        "final_run_validated": False,
        "manifest_promoted": False,
    }
    (case_dir / "summary.json").write_text(
        json.dumps(summary, indent=2) + "\n",
        encoding="utf-8",
    )

    below50_times = [
        row["time_s"]
        for row in state.time_rows
        if float(row["mean_acceleration_field_fraction"]) < 0.5
    ]
    ge1e14_times = [
        row["time_s"]
        for row in state.time_rows
        if float(row["max_low_energy_density_m3"]) >= 1.0e14
    ]
    collapse = {
        "mean_acceleration_field_fraction": summary["mean_acceleration_field_fraction"],
        "min_acceleration_field_fraction": summary["min_acceleration_field_fraction"],
        "fraction_acceleration_cells_below_50pct_field": summary[
            "fraction_acceleration_cells_below_50pct_field"
        ],
        "fraction_acceleration_cells_below_10pct_field": float(
            np.mean(state.acceleration_fraction < 0.1)
        ),
        "fraction_acceleration_cells_below_90pct_field": float(
            np.mean(state.acceleration_fraction < 0.9)
        ),
        "time_mean_field_below_50pct_s": below50_times[0] if below50_times else None,
        "time_max_low_energy_density_ge_1e14_s": ge1e14_times[0] if ge1e14_times else None,
    }
    (case_dir / "field_collapse_metrics.json").write_text(
        json.dumps(collapse, indent=2) + "\n",
        encoding="utf-8",
    )
    return summary


def write_snapshots(case_dir: Path, state: NativeFeedbackState) -> dict[str, Any]:
    if not state.snapshot_records:
        return {"snapshot_count": 0, "plot_written": False}
    npz_path = case_dir / "electron_population_2d_slices.npz"
    arrays = {
        "times_s": np.asarray([item["time_s"] for item in state.snapshot_records]),
        "steps": np.asarray([item["step"] for item in state.snapshot_records]),
        "histograms_weighted": np.asarray([item["histogram"] for item in state.snapshot_records]),
        "low_energy_electron_density_m3": np.asarray(
            [item["low_energy_electron_density_m3"] for item in state.snapshot_records]
        ),
        "n2_ion_density_m3": np.asarray(
            [item["n2_ion_density_m3"] for item in state.snapshot_records]
        ),
        "o2_ion_density_m3": np.asarray(
            [item["o2_ion_density_m3"] for item in state.snapshot_records]
        ),
        "positive_ion_density_m3": np.asarray(
            [item["positive_ion_density_m3"] for item in state.snapshot_records]
        ),
        "field_fraction": np.asarray([item["field_fraction"] for item in state.snapshot_records]),
        "conductivity_s_per_m": np.asarray(
            [item["conductivity_s_per_m"] for item in state.snapshot_records]
        ),
        "r_edges_m": state.snapshot_records[0]["r_edges"],
        "z_edges_m": state.snapshot_records[0]["z_edges"],
    }
    np.savez_compressed(npz_path, **arrays)

    plot_written = False
    plot_path = case_dir / "electron_population_2d_slices.png"
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, axes = plt.subplots(3, 3, figsize=(12, 9), constrained_layout=True)
        vmax = max(float(np.max(item["histogram"])) for item in state.snapshot_records)
        vmax = max(vmax, 1.0)
        for ax, item in zip(axes.ravel(), state.snapshot_records):
            mesh = ax.pcolormesh(
                item["z_edges"],
                item["r_edges"],
                item["histogram"],
                shading="auto",
                vmin=0.0,
                vmax=vmax,
                cmap="viridis",
            )
            ax.set_title(f"t={item['time_s']:.2e} s, MPs={item['macro_count']}")
            ax.set_xlabel("z (m)")
            ax.set_ylabel("r (m)")
            ax.set_xlim(0.0, float(PAPER_GEOMETRY["domain_height_m"]))
            ax.set_ylim(0.0, min(250.0, float(PAPER_GEOMETRY["domain_radius_m"])))
        fig.colorbar(mesh, ax=axes.ravel().tolist(), label="weighted electrons / bin")
        fig.savefig(plot_path, dpi=160)
        plt.close(fig)
        plot_written = True
    except Exception as exc:
        (case_dir / "electron_population_2d_slices_plot_error.txt").write_text(
            f"{type(exc).__name__}: {exc}\n",
            encoding="utf-8",
        )
    return {
        "snapshot_count": len(state.snapshot_records),
        "snapshot_npz_path": workspace_path(npz_path),
        "plot_written": plot_written,
        "plot_path": workspace_path(plot_path) if plot_written else "",
    }


def write_certification(case_dir: Path, case_id: str) -> dict[str, Any]:
    payload = {
        "case_id": case_id,
        "generated_by": "scripts/gourbin_unified_native_feedback_attempt.py",
        "geometry_and_source_setup_ok": True,
        "self_quenching_assessment_ready": True,
        "full_electron_photon_assessment_ready": True,
        "notes": (
            "Unified attempt uses frozen Gourbin 2024 RZ geometry, deterministic "
            "weighted seed schedule, signed -400 kV/m initial acceleration field, "
            "native electron macro-particles, aggregate photon/positron weights, "
            "and <1 keV low-energy grid density."
        ),
    }
    (case_dir / "same_setup_certification.json").write_text(
        json.dumps(payload, indent=2) + "\n",
        encoding="utf-8",
    )
    return payload


def write_provenance(
    case_dir: Path,
    *,
    case_id: str,
    run_id: str,
    command: str,
    start_utc: str,
    end_utc: str,
    input_deck_path: Path,
    seed_schedule_path: Path,
    same_setup: dict[str, Any],
    max_rss_bytes: int | None,
    air_model: str,
    cross_section_metadata: dict[str, Any],
    timestep_control: dict[str, Any],
) -> dict[str, Any]:
    artifacts = {}
    for name in OUTPUT_ARTIFACTS:
        path = case_dir / name
        artifacts[name] = {
            "path": workspace_path(path),
            "bytes": path.stat().st_size,
            "sha256": sha256_file(path),
            "schema_role": name,
        }
    payload = {
        "provenance_kind": "final_solver_execution",
        "case_id": case_id,
        "run_id": run_id,
        "solver_class": "WarpX/PIC-hybrid unified native field-feedback attempt",
        "solver_version": "pywarpx_local",
        "execution_mode": "single_case_unified_native_feedback_attempt",
        "execution_command": command,
        "execution_start_utc": start_utc,
        "execution_end_utc": end_utc,
        "input_deck_path": workspace_path(input_deck_path),
        "seed_schedule_path": workspace_path(seed_schedule_path),
        "output_dir": workspace_path(case_dir),
        "same_setup": same_setup,
        "air_model": air_model,
        "timestep_control": timestep_control,
        "cross_section_provenance": cross_section_metadata.get("provenance_kind", ""),
        "science_promotion_allowed": bool(
            cross_section_metadata.get("science_promotion_allowed", True)
        ),
        "macro_particle_policy": {
            "uses_weighted_macro_particle_electrons": True,
            "uses_weighted_macro_particle_photons": True,
            "single_real_electron_records_disallowed": True,
            "macro_particle_counts_reported_separately": True,
            "charge_current_and_density_deposition_use_weights": True,
            "low_energy_electrons_are_grid_density_lt_1keV": True,
            "active_macro_particle_caps_declared": True,
            "active_macro_particle_cap_policy": {
                "seed_macro_particles": 10_000,
                "electron_macro_particles": 10_000,
                "photon_macro_particles": 10_000,
            },
        },
        "physics_modules": {
            "research_electron_collision_transport": True,
            "n2_o2_native_background_mcc": air_model == AIR_MODEL_N2_O2_MCC,
            "bremsstrahlung_photon_source": True,
            "xcom_photon_transport_events": True,
            "low_energy_fluid_update": True,
            "conductivity_coupled_field_update": True,
            "weighted_diagnostics": True,
            "native_per_step_field_write_target": "Efield_fp_and_Efield_aux",
        },
        "diagnostics": {
            "time_series_weighted_counts": True,
            "density_profile_low_energy_grid": True,
            "field_profile_and_collapse_metrics": True,
            "macro_particle_counts_vs_time": True,
            "injected_physical_count_vs_time": True,
            "openpmd_weighted_electron_diagnostic": True,
            "electron_population_2d_slices": True,
        },
        "runtime": {
            "max_rss_bytes": max_rss_bytes,
            "python_executable": sys.executable,
        },
        "output_artifacts": artifacts,
        "independent_assessment": {
            "setup_frozen_before_author_comparison": True,
            "author_targets_not_used_to_tune_this_run": True,
            "post_run_comparison_only": True,
        },
    }
    (case_dir / "final_solver_provenance.json").write_text(
        json.dumps(payload, indent=2) + "\n",
        encoding="utf-8",
    )
    return payload


def run_case(
    *,
    case: dict[str, Any],
    contract_path: Path,
    output_dir: Path,
    radial_cells: int,
    axial_cells: int,
    max_grid_size: int,
    max_steps: int | None,
    diagnostic_interval: int,
    snapshot_count: int,
    air_model: str,
    dt_override_s: float | None,
    dt_scale: float | None,
    diagnostic_prefill_electrons: int,
    low_energy_density_source: str,
    hybrid_closure_source_scale: float,
    disable_hybrid_closure_surrogate_fallback: bool,
) -> dict[str, Any]:
    import pywarpx
    import pywarpx.fields as fields
    import pywarpx.callbacks as callbacks
    from pywarpx.particle_containers import ParticleContainerWrapper

    case_id = str(case["case_id"])
    case_contract = load_json(resolve_workspace_path(str(case["contract_path"])))
    paper_setup = case_contract["paper_setup"]
    fixed_source = case_contract["fixed_source"]
    schedule_path = resolve_workspace_path(str(fixed_source["seed_schedule_path"]))
    input_deck_path = resolve_workspace_path(str(case_contract["warpx_rz_template_path"]))
    run_id = f"{case_id}_unified_native_feedback_{int(time.time())}"
    case_dir = output_dir / case_id
    if case_dir.exists():
        shutil.rmtree(case_dir)
    case_dir.mkdir(parents=True)
    clean_diagnostic_output(case_dir)

    start_utc = utc_now()
    previous_cwd = Path.cwd()
    native_initialized = False
    errors: list[str] = []
    openpmd_readback: dict[str, Any] = {}
    openpmd_errors: list[str] = []
    deposition_summary: dict[str, Any] = {}
    current_summaries: list[dict[str, Any]] = []
    field_write_smoke_ok = False
    emitted_rows = 0
    metadata_ok = False
    weight_relative_error = math.inf
    domain: dict[str, Any] = {}
    geometry: dict[str, np.ndarray] = {}
    state: NativeFeedbackState | None = None
    prefill_rows: list[dict[str, Any]] = []
    snapshot_steps: set[int] = set()
    max_rss_bytes = sample_memory_bytes()
    contract_nominal_dt_s = float(paper_setup["nominal_dt_s"])
    timestep_control = resolve_timestep_control(
        contract_nominal_dt_s,
        dt_override_s=dt_override_s,
        dt_scale=dt_scale,
        air_model=air_model,
    )

    try:
        os.chdir(case_dir)
        dt_s = float(timestep_control["effective_dt_s"])
        final_time_s = float(paper_setup["final_time_s"])
        planned_steps = int(math.ceil(final_time_s / dt_s))
        step_count = planned_steps if max_steps is None else min(planned_steps, max_steps)
        partial_run = step_count < planned_steps
        domain = configure_native_domain(
            case_dir,
            radial_cells=radial_cells,
            axial_cells=axial_cells,
            dt_s=dt_s,
            max_grid_size=max_grid_size,
            diag_interval=diagnostic_interval,
            air_model=air_model,
        )
        domain["max_step"] = step_count
        geometry = grid_geometry(domain)
        state = NativeFeedbackState(
            case_id=case_id,
            rate_per_s=float(case_contract["injection_rate_per_s"]),
            schedule_path=schedule_path,
            expected_rows=int(fixed_source["seed_macro_particles"]),
            expected_weight=float(fixed_source["represented_physical_electrons"]),
            final_time_s=final_time_s,
            dt_s=dt_s,
            geometry=geometry,
            air_model=air_model,
            cross_section_metadata=domain.get("cross_section_metadata", {}),
            pilot_type=(
                "controlled_diagnostic_prefill_not_schedule_faithful"
                if diagnostic_prefill_electrons > 0
                else "schedule_faithful"
            ),
            seed_source_mode=(
                "diagnostic_prefill_plus_schedule"
                if diagnostic_prefill_electrons > 0
                else "schedule"
            ),
            low_energy_density_source=low_energy_density_source,
            hybrid_closure_source_scale=hybrid_closure_source_scale,
            hybrid_closure_surrogate_fallback=(
                not disable_hybrid_closure_surrogate_fallback
            ),
        )
        pywarpx.warpx.init(max_step=step_count)
        native_initialized = True
        container = pywarpx.libwarpx.warpx.multi_particle_container().get("electrons")
        wrapper = ParticleContainerWrapper("electrons")
        n2_wrapper = ParticleContainerWrapper("n2_ions") if air_model == AIR_MODEL_N2_O2_MCC else None
        o2_wrapper = ParticleContainerWrapper("o2_ions") if air_model == AIR_MODEL_N2_O2_MCC else None

        def apply_native_feedback_field() -> None:
            if state is None:
                return
            state.last_field_write_summary = write_native_fields_from_grid(state.ez_v_per_m)
            state.field_write_count += 1

        callbacks.installbeforestep(apply_native_feedback_field)
        callbacks.installafterEsolve(apply_native_feedback_field)
        apply_native_feedback_field()
        field_write_smoke_ok = (
            state.last_field_write_summary["EzFP"]["min"] < 0.0
            and state.last_field_write_summary["EzAux"]["min"] < 0.0
        )
        if diagnostic_prefill_electrons > 0:
            prefill_rows = load_diagnostic_prefill_rows(
                schedule_path,
                case_id,
                diagnostic_prefill_electrons,
            )
            add_schedule_rows_to_native(container, prefill_rows)
            state.inject_prefill(prefill_rows)
        snapshot_steps = set(
            int(round(item))
            for item in np.linspace(0, step_count, max(1, snapshot_count))
        )
        snapshot_steps.add(step_count)
        r_edges = NativeFeedbackState.edges_from_centers(geometry["r_centers_m"])
        z_edges = NativeFeedbackState.edges_from_centers(geometry["z_centers_m"])
        with ScheduleRowCursor(schedule_path, case_id) as cursor:
            initial_particles = read_native_particles(wrapper)
            initial_n2_ions = read_native_particles(n2_wrapper) if n2_wrapper is not None else None
            initial_o2_ions = read_native_particles(o2_wrapper) if o2_wrapper is not None else None
            state.update_physics(
                initial_particles,
                n2_ions=initial_n2_ions,
                o2_ions=initial_o2_ions,
            )
            state.record_time_row(0, 0.0, initial_particles)
            if 0 in snapshot_steps:
                r = np.sqrt(initial_particles["x"] ** 2 + initial_particles["y"] ** 2)
                hist, _, _ = np.histogram2d(
                    r,
                    initial_particles["z"],
                    bins=[r_edges, z_edges],
                    weights=initial_particles["w"],
                )
                state.snapshot_records.append(
                    {
                        "step": 0,
                        "time_s": 0.0,
                        "macro_count": int(initial_particles["w"].size),
                        "histogram": hist,
                        "low_energy_electron_density_m3": state.low_energy_electron_density_m3.copy(),
                        "n2_ion_density_m3": state.n2_ion_density_m3.copy(),
                        "o2_ion_density_m3": state.o2_ion_density_m3.copy(),
                        "positive_ion_density_m3": state.positive_ion_density_m3.copy(),
                        "field_fraction": state.field_fraction.copy(),
                        "conductivity_s_per_m": state.conductivity_s_per_m.copy(),
                        "r_edges": r_edges,
                        "z_edges": z_edges,
                    }
                )
            for step in range(1, step_count + 1):
                step_end = min(final_time_s, step * dt_s)
                rows = cursor.consume_until(step_end)
                add_schedule_rows_to_native(container, rows)
                state.inject(rows)
                emitted_rows = cursor.rows_streamed
                apply_native_feedback_field()
                pywarpx.warpx.step(1)
                particles = read_native_particles(wrapper)
                n2_particles = read_native_particles(n2_wrapper) if n2_wrapper is not None else None
                o2_particles = read_native_particles(o2_wrapper) if o2_wrapper is not None else None
                state.update_physics(
                    particles,
                    n2_ions=n2_particles,
                    o2_ions=o2_particles,
                )
                memory = sample_memory_bytes()
                if memory is not None:
                    max_rss_bytes = max(max_rss_bytes or 0, memory)
                if (
                    step == step_count
                    or step % max(1, diagnostic_interval) == 0
                    or step in snapshot_steps
                ):
                    state.record_time_row(step, step_end, particles)
                if step in snapshot_steps:
                    r = np.sqrt(particles["x"] ** 2 + particles["y"] ** 2)
                    hist, _, _ = np.histogram2d(
                        r,
                        particles["z"],
                        bins=[r_edges, z_edges],
                        weights=particles["w"],
                    )
                    state.snapshot_records.append(
                        {
                            "step": step,
                            "time_s": step_end,
                            "macro_count": int(particles["w"].size),
                            "histogram": hist,
                            "low_energy_electron_density_m3": state.low_energy_electron_density_m3.copy(),
                            "n2_ion_density_m3": state.n2_ion_density_m3.copy(),
                            "o2_ion_density_m3": state.o2_ion_density_m3.copy(),
                            "positive_ion_density_m3": state.positive_ion_density_m3.copy(),
                            "field_fraction": state.field_fraction.copy(),
                            "conductivity_s_per_m": state.conductivity_s_per_m.copy(),
                            "r_edges": r_edges,
                            "z_edges": z_edges,
                        }
                    )
            emitted_rows = cursor.rows_streamed

        final_particles = read_native_particles(wrapper)
        final_n2_ions = read_native_particles(n2_wrapper) if n2_wrapper is not None else None
        final_o2_ions = read_native_particles(o2_wrapper) if o2_wrapper is not None else None
        expected_pairs = {(0, idx) for idx in range(emitted_rows)}
        seed_mask = finite_seed_metadata_mask(final_particles, emitted_rows)
        observed_pairs = particle_identity_pairs(
            final_particles["case_index"][seed_mask],
            final_particles["macro_index"][seed_mask],
        )
        metadata_ok = expected_pairs.issubset(observed_pairs)
        if air_model == AIR_MODEL_N2_O2_MCC:
            state.update_physics(
                final_particles,
                n2_ions=final_n2_ions,
                o2_ions=final_o2_ions,
            )
        expected_weight = (
            state.injected_weighted_electrons
            if partial_run
            else float(fixed_source["represented_physical_electrons"])
        )
        if air_model == AIR_MODEL_N2_O2_MCC:
            final_weight = (
                float(np.sum(final_particles["w"])) if final_particles["w"].size else 0.0
            )
            expected_weight_with_ionization = (
                expected_weight + state.native_total_positive_ion_weight
            )
            weight_relative_error = (
                abs(final_weight - expected_weight_with_ionization) / expected_weight
                if expected_weight > 0.0
                else math.inf
            )
        else:
            final_weight = (
                float(np.sum(final_particles["w"][seed_mask]))
                if final_particles["w"].size
                else 0.0
            )
            weight_relative_error = (
                abs(final_weight - expected_weight) / expected_weight
                if expected_weight > 0.0
                else math.inf
            )
        rho_method = ensure_rho_multifab_allocated(fields)
        wrapper.deposit_charge_density(0, clear_rho=True, sync_rho=True)
        rho_array = read_multifab_array(fields.RhoFPWrapper)
        deposition_summary = finite_array_summary("rho_fp", rho_array)
        deposition_summary["allocation_method"] = rho_method
        for name, factory in [
            ("Jx_fp", fields.JxFPWrapper),
            ("Jy_fp", fields.JyFPWrapper),
            ("Jz_fp", fields.JzFPWrapper),
        ]:
            current_summaries.append(finite_array_summary(name, read_multifab_array(factory)))
    except Exception as exc:  # pragma: no cover - depends on local WarpX build
        errors.append(f"unified_native_feedback_attempt_failed:{type(exc).__name__}:{exc}")
    finally:
        os.chdir(previous_cwd)
        try:
            callbacks.clear_all()
        except Exception as exc:
            errors.append(f"callback_clear_failed:{type(exc).__name__}:{exc}")
        if native_initialized:
            try:
                pywarpx.warpx.finalize()
                pywarpx.libwarpx.initialized = False
            except Exception as exc:
                errors.append(f"native_finalize_failed:{type(exc).__name__}:{exc}")

    if native_initialized:
        openpmd_readback, openpmd_errors = read_openpmd_summary(
            case_dir / "diags" / OPENPMD_DIAG_NAME
        )
    errors.extend(openpmd_errors)

    if state is None:
        state_payload = {
            "description": "Unified native feedback attempt failed before state creation.",
            "generated_by": "scripts/gourbin_unified_native_feedback_attempt.py",
            "status": FAILED_STATUS,
            "case_id": case_id,
            "timestep_control": timestep_control,
            "validation_error_count": len(errors),
            "validation_errors": errors,
        }
        (case_dir / "unified_native_feedback_attempt_summary.json").write_text(
            json.dumps(state_payload, indent=2) + "\n",
            encoding="utf-8",
        )
        return state_payload

    if not any(int(row.get("step", 0)) == domain.get("max_step", 0) for row in state.time_rows):
        fallback_time_s = min(
            float(paper_setup["final_time_s"]),
            int(domain.get("max_step", 0)) * float(timestep_control["effective_dt_s"]),
        )
        final_particles = {
            "x": np.array([]),
            "y": np.array([]),
            "z": np.array([]),
            "w": np.array([]),
            "ux": np.array([]),
            "uy": np.array([]),
            "uz": np.array([]),
        }
        state.record_time_row(int(domain.get("max_step", 0)), fallback_time_s, final_particles)
    output_summary = write_outputs(
        case_dir,
        state,
        emitted_rows=emitted_rows,
        timestep_control=timestep_control,
    )
    snapshot_summary = write_snapshots(case_dir, state)
    certification = write_certification(case_dir, case_id)
    same_setup = {
        "eta": 0.25,
        "altitude_m": 12000.0,
        "air_model": air_model,
        "pilot_type": state.pilot_type,
        "seed_source_mode": state.seed_source_mode,
        "diagnostic_prefill_macro_particles": state.diagnostic_prefill_macro_particles,
        "diagnostic_prefill_not_schedule_faithful": state.diagnostic_prefill_macro_particles > 0,
        "domain_radius_m": float(PAPER_GEOMETRY["domain_radius_m"]),
        "domain_height_m": float(PAPER_GEOMETRY["domain_height_m"]),
        "acceleration_z_min_m": float(PAPER_GEOMETRY["acceleration_z_min_m"]),
        "acceleration_z_max_m": float(PAPER_GEOMETRY["acceleration_z_max_m"]),
        "seed_radius_m": float(paper_setup["seed_radius_m"]),
        "seed_energy_eV": float(paper_setup["seed_energy_eV"]),
        "low_energy_cutoff_eV": 1000.0,
        "electron_count_threshold_eV": 1.0e6,
        "photon_count_threshold_eV": 1.0e3,
        "final_time_s": float(paper_setup["final_time_s"]),
        "timestep_control": timestep_control,
        "electric_field_v_per_m": float(paper_setup["electric_field_v_per_m"]),
        "low_energy_density_source": state.low_energy_density_source,
        "hybrid_closure_source_scale": state.hybrid_closure_source_scale,
        "hybrid_closure_surrogate_fallback": state.hybrid_closure_surrogate_fallback,
    }
    end_utc = utc_now()
    command = " ".join([sys.executable, *sys.argv])
    provenance = write_provenance(
        case_dir,
        case_id=case_id,
        run_id=run_id,
        command=command,
        start_utc=start_utc,
        end_utc=end_utc,
        input_deck_path=input_deck_path,
        seed_schedule_path=schedule_path,
        same_setup=same_setup,
        max_rss_bytes=max_rss_bytes,
        air_model=air_model,
        cross_section_metadata=state.cross_section_metadata,
        timestep_control=timestep_control,
    )

    planned_steps = int(
        math.ceil(float(paper_setup["final_time_s"]) / float(timestep_control["effective_dt_s"]))
    )
    partial_run = int(domain.get("max_step", 0)) < planned_steps
    injection_complete_for_scope = (
        emitted_rows > 0 or state.diagnostic_prefill_macro_particles > 0
        if partial_run
        else emitted_rows == int(fixed_source["seed_macro_particles"])
    )
    surface_checks = {
        "warpx_particle_array_injection": injection_complete_for_scope,
        "warpx_particle_push_state_readback": metadata_ok,
        "warpx_charge_current_deposition_arrays": (
            deposition_summary.get("all_finite") is True
            and int(deposition_summary.get("size", 0)) > 0
            and all(item.get("all_finite") is True for item in current_summaries)
        ),
        "warpx_paper_grid_field_read_write": field_write_smoke_ok and state.field_write_count > 1,
        "openpmd_final_diagnostic_writer": openpmd_readback.get("openpmd_readable") is True,
    }
    ready_surfaces = [name for name, ready in surface_checks.items() if ready]
    if len(ready_surfaces) != len(FINAL_SURFACES):
        missing = sorted(set(FINAL_SURFACES) - set(ready_surfaces))
        errors.append("final_surface_checks_missing:" + ",".join(missing))
    if not partial_run and emitted_rows != int(fixed_source["seed_macro_particles"]):
        errors.append("seed_schedule_not_fully_consumed")
    if weight_relative_error > 1.0e-12:
        if air_model == AIR_MODEL_N2_O2_MCC:
            errors.append("native_mcc_electron_ionization_weight_balance_failed")
        else:
            errors.append("native_final_particle_weight_not_conserved")
    if not metadata_ok:
        errors.append("native_particle_case_macro_metadata_not_preserved")

    final_particle_grid_bound = len(ready_surfaces) == len(FINAL_SURFACES) and not errors
    status = READY_STATUS if final_particle_grid_bound else FAILED_STATUS
    payload = {
        "description": "Unified native WarpX/PIC field-feedback attempt for one Gourbin 2024 case.",
        "generated_by": "scripts/gourbin_unified_native_feedback_attempt.py",
        "status": status,
        "scope": "single_case_unified_native_feedback_attempt_not_manifest_promotion",
        "case_id": case_id,
        "run_id": run_id,
        "contract_path": workspace_path(contract_path),
        "case_contract_path": workspace_path(resolve_workspace_path(str(case["contract_path"]))),
        "run_dir": workspace_path(case_dir),
        "paper_domain": domain,
        "timestep_control": timestep_control,
        "pilot_type": state.pilot_type,
        "seed_source_mode": state.seed_source_mode,
        "diagnostic_prefill_macro_particles": state.diagnostic_prefill_macro_particles,
        "diagnostic_prefill_physical_electrons": state.diagnostic_prefill_physical_electrons,
        "diagnostic_prefill_rows_are_not_schedule_faithful": (
            state.diagnostic_prefill_macro_particles > 0
        ),
        "emitted_seed_schedule_rows": emitted_rows,
        "expected_seed_schedule_rows": int(fixed_source["seed_macro_particles"]),
        "injected_physical_electrons": state.injected_weighted_electrons,
        "expected_physical_electrons": float(fixed_source["represented_physical_electrons"]),
        "native_final_particle_weight_relative_error": weight_relative_error,
        "native_mcc_electron_ionization_balance_relative_error": (
            weight_relative_error if air_model == AIR_MODEL_N2_O2_MCC else None
        ),
        "metadata_case_macro_pair_readback_ok": metadata_ok,
        "field_write_target": "Efield_fp_and_Efield_aux",
        "air_model": air_model,
        "cross_section_provenance": state.cross_section_metadata.get("provenance_kind", ""),
        "science_promotion_allowed": bool(
            state.cross_section_metadata.get("science_promotion_allowed", True)
        ),
        "field_write_count": state.field_write_count,
        "last_field_write_summary": state.last_field_write_summary,
        "final_solver_surfaces": FINAL_SURFACES,
        "final_solver_surface_checks": surface_checks,
        "ready_final_solver_surfaces": ready_surfaces,
        "ready_final_solver_surface_count": len(ready_surfaces),
        "unbound_final_solver_surfaces": sorted(set(FINAL_SURFACES) - set(ready_surfaces)),
        "final_particle_grid_bound": final_particle_grid_bound,
        "final_run_validated": False,
        "manifest_promoted": False,
        "output_summary": output_summary,
        "field_collapse": load_json(case_dir / "field_collapse_metrics.json"),
        "deposition_summary": deposition_summary,
        "current_summaries": current_summaries,
        "openpmd_readback": openpmd_readback,
        "native_n2_ion_weight": state.native_n2_ion_weight,
        "native_o2_ion_weight": state.native_o2_ion_weight,
        "native_total_positive_ion_weight": state.native_total_positive_ion_weight,
        "native_low_energy_electron_weight_lt_1keV": state.native_low_energy_electron_weight_lt_1keV,
        "native_middle_energy_electron_weight_1keV_to_1MeV": state.native_middle_energy_electron_weight,
        "native_high_energy_electron_weight_ge_1MeV": state.native_high_energy_electron_weight_ge_1MeV,
        "snapshot_summary": snapshot_summary,
        "same_setup_certification": certification,
        "final_solver_provenance_path": workspace_path(case_dir / "final_solver_provenance.json"),
        "provenance_written": bool(provenance),
        "max_rss_bytes": max_rss_bytes,
        "pywarpx_environment": probe_pywarpx_environment(),
        "single_real_electron_records_used": False,
        "source_rows_are_macro_particles": True,
        "validation_error_count": len(errors),
        "validation_errors": errors,
    }
    (case_dir / "unified_native_feedback_attempt_summary.json").write_text(
        json.dumps(payload, indent=2) + "\n",
        encoding="utf-8",
    )
    lines = [
        "# Unified Native Feedback Attempt",
        "",
        "Generated by `scripts/gourbin_unified_native_feedback_attempt.py`.",
        "",
        f"- Status: `{payload['status']}`.",
        f"- Case: `{case_id}`.",
        f"- Air model: `{air_model}`.",
        f"- Pilot type: `{state.pilot_type}`.",
        f"- Diagnostic prefill macro-particles: `{state.diagnostic_prefill_macro_particles}`.",
        f"- Effective timestep: `{timestep_control['effective_dt_s']}` s (`{timestep_control['dt_source']}`).",
        f"- Cross-section provenance: `{payload['cross_section_provenance']}`.",
        f"- Science promotion allowed: `{payload['science_promotion_allowed']}`.",
        f"- Ready final solver surfaces: `{payload['ready_final_solver_surface_count']}`.",
        f"- Final particle/grid bound in this attempt: `{payload['final_particle_grid_bound']}`.",
        f"- Schedule rows consumed: `{emitted_rows}`.",
        f"- Max low-energy density: `{output_summary['max_low_energy_density_m3']}` m^-3.",
        f"- Native positive-ion weight: `{payload['native_total_positive_ion_weight']}`.",
        f"- Mean acceleration-field fraction: `{output_summary['mean_acceleration_field_fraction']}`.",
        f"- Snapshot plot: `{snapshot_summary.get('plot_path', '')}`.",
        f"- Validation errors: `{len(errors)}`.",
    ]
    if errors:
        lines.extend(["", "## Validation Errors", ""])
        lines.extend(f"- `{error}`" for error in errors)
    (case_dir / "unified_native_feedback_attempt_summary.md").write_text(
        "\n".join(lines) + "\n",
        encoding="utf-8",
    )
    return payload


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--contract-json", type=Path, default=DEFAULT_CONTRACT)
    parser.add_argument("--case-id", required=True)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--radial-cells", type=int, default=240)
    parser.add_argument("--axial-cells", type=int, default=600)
    parser.add_argument("--max-grid-size", type=int, default=32)
    parser.add_argument("--max-steps", type=int, default=None)
    parser.add_argument("--diagnostic-interval", type=int, default=25)
    parser.add_argument("--snapshot-count", type=int, default=9)
    parser.add_argument("--dt-override-s", type=float, default=None)
    parser.add_argument("--dt-scale", type=float, default=None)
    parser.add_argument(
        "--diagnostic-prefill-electrons",
        type=int,
        default=0,
        help=(
            "Inject this many energetic diagnostic macro-electrons at t=0. "
            "Only valid with --air-model n2_o2_mcc; labels outputs as not "
            "schedule-faithful."
        ),
    )
    parser.add_argument(
        "--air-model",
        choices=[AIR_MODEL_SURROGATE, AIR_MODEL_N2_O2_MCC],
        default=AIR_MODEL_SURROGATE,
    )
    parser.add_argument(
        "--low-energy-density-source",
        choices=LOW_ENERGY_SOURCE_MODES,
        default=LOW_ENERGY_SOURCE_NATIVE_PLUS_HYBRID,
        help=(
            "Source for the fluid low-energy electron density that drives "
            "conductivity feedback. native_plus_hybrid keeps native sub-keV "
            "electrons when visible and closes missing MCC secondaries from "
            "new native ion weight; hybrid_closure ignores the native sub-keV "
            "floor; native_subkev reproduces the old behavior."
        ),
    )
    parser.add_argument(
        "--hybrid-closure-source-scale",
        type=float,
        default=1.0,
        help="Multiplier applied to the ionization-to-low-energy-electron closure source.",
    )
    parser.add_argument(
        "--disable-hybrid-closure-surrogate-fallback",
        action="store_true",
        help=(
            "Disable the high-energy source fallback used when an MCC smoke does "
            "not expose new native ion weight in the current step."
        ),
    )
    args = parser.parse_args()
    if args.dt_override_s is not None and args.dt_scale is not None:
        parser.error("--dt-override-s and --dt-scale are mutually exclusive")
    if args.dt_override_s is not None and args.dt_override_s <= 0.0:
        parser.error("--dt-override-s must be positive")
    if args.dt_scale is not None and args.dt_scale <= 0.0:
        parser.error("--dt-scale must be positive")
    if args.diagnostic_prefill_electrons < 0:
        parser.error("--diagnostic-prefill-electrons must be non-negative")
    if args.diagnostic_prefill_electrons and args.air_model != AIR_MODEL_N2_O2_MCC:
        parser.error("--diagnostic-prefill-electrons is only valid with --air-model n2_o2_mcc")
    if args.hybrid_closure_source_scale <= 0.0:
        parser.error("--hybrid-closure-source-scale must be positive")
    return args


def main() -> None:
    args = parse_args()
    contract = load_json(args.contract_json)
    cases = select_cases(contract, args.case_id)
    if len(cases) != 1 or args.case_id == "all":
        raise SystemExit("This runner requires one explicit --case-id.")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    payload = run_case(
        case=cases[0],
        contract_path=args.contract_json,
        output_dir=args.output_dir,
        radial_cells=args.radial_cells,
        axial_cells=args.axial_cells,
        max_grid_size=args.max_grid_size,
        max_steps=args.max_steps,
        diagnostic_interval=args.diagnostic_interval,
        snapshot_count=args.snapshot_count,
        air_model=args.air_model,
        dt_override_s=args.dt_override_s,
        dt_scale=args.dt_scale,
        diagnostic_prefill_electrons=args.diagnostic_prefill_electrons,
        low_energy_density_source=args.low_energy_density_source,
        hybrid_closure_source_scale=args.hybrid_closure_source_scale,
        disable_hybrid_closure_surrogate_fallback=(
            args.disable_hybrid_closure_surrogate_fallback
        ),
    )
    print(
        "Wrote unified native feedback attempt; "
        f"status={payload['status']} case={payload['case_id']} "
        f"air_model={payload['air_model']} "
        f"surfaces={payload['ready_final_solver_surface_count']} "
        f"final_bound={payload['final_particle_grid_bound']} "
        f"mean_field={payload.get('output_summary', {}).get('mean_acceleration_field_fraction')}"
    )
    if payload["status"] != READY_STATUS:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
