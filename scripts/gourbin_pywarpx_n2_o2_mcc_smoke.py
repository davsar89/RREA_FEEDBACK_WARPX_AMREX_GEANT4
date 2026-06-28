"""RAM-light smoke for separate N2/O2 WarpX background_mcc collisions."""

from __future__ import annotations

import argparse
import json
import math
import os
import shutil
import sys
import time
import warnings
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "1")

from gourbin_n2_o2_mcc_common import (  # noqa: E402
    AIR_TEMPERATURE_K,
    N2_DENSITY_M3,
    N2_IONIZATION_ENERGY_EV,
    N2_MASS_KG,
    O2_DENSITY_M3,
    O2_IONIZATION_ENERGY_EV,
    O2_MASS_KG,
    ROOT,
    cross_section_path,
    ensure_n2_o2_cross_sections,
)
from gourbin_pywarpx_final_driver import workspace_path  # noqa: E402
from gourbin_unified_native_feedback_attempt import sample_memory_bytes  # noqa: E402


DEFAULT_OUTPUT_DIR = ROOT / "runs_gourbin_2024" / "n2_o2_mcc_smoke"
OPENPMD_DIAG_NAME = "diag1"
QE = 1.602176634e-19
ME_C2_EV = 510998.95
C_M_PER_S = 299792458.0
DEFAULT_DT_S = 1.0e-14
TEST_ELECTRON_KINETIC_ENERGY_EV = 100_000.0


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat().replace("+00:00", "Z")


def clean_output(output_dir: Path) -> None:
    if output_dir.exists():
        shutil.rmtree(output_dir)
    output_dir.mkdir(parents=True)


def configure_domain(output_dir: Path, max_steps: int, dt_s: float) -> None:
    import pywarpx
    import pywarpx.Collisions as Collisions
    from pywarpx.Diagnostics import new_diagnostic

    metadata = ensure_n2_o2_cross_sections()

    pywarpx.geometry.dims = "RZ"
    pywarpx.amr.n_cell = [8, 16]
    pywarpx.amr.max_grid_size = 8
    pywarpx.amr.max_level = 0
    pywarpx.geometry.prob_lo = [0.0, 0.0]
    pywarpx.geometry.prob_hi = [1200.0, 3000.0]
    pywarpx.boundary.field_lo = ["none", "none"]
    pywarpx.boundary.field_hi = ["none", "none"]
    pywarpx.boundary.particle_lo = ["none", "absorbing"]
    pywarpx.boundary.particle_hi = ["absorbing", "absorbing"]
    pywarpx.algo.maxwell_solver = "Yee"
    pywarpx.algo.particle_shape = 1
    pywarpx.warpx.verbose = 0
    pywarpx.warpx.const_dt = dt_s
    pywarpx.warpx.used_inputs_file = str(output_dir / "warpx_used_inputs_n2_o2_mcc_smoke")

    pywarpx.particles.species_names = ["electrons", "n2_ions", "o2_ions"]
    electrons = pywarpx.new_species("electrons")
    electrons.species_type = "electron"
    electrons.injection_style = "none"
    electrons.initialize_self_fields = 0
    electrons.do_not_deposit = 0
    electrons.do_not_push = 0
    electrons.do_not_gather = 0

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
    e_n2.elastic_cross_section = str(cross_section_path("n2_elastic"))
    e_n2.ionization_cross_section = str(cross_section_path("n2_ionization"))
    e_n2.ionization_energy = N2_IONIZATION_ENERGY_EV
    e_n2.ionization_species = "n2_ions"

    e_o2 = Collisions.newcollision("e_O2")
    e_o2.type = "background_mcc"
    e_o2.species = "electrons"
    e_o2.background_density = O2_DENSITY_M3
    e_o2.background_temperature = AIR_TEMPERATURE_K
    e_o2.background_mass = O2_MASS_KG
    e_o2.scattering_processes = ["elastic", "ionization"]
    e_o2.elastic_cross_section = str(cross_section_path("o2_elastic"))
    e_o2.ionization_cross_section = str(cross_section_path("o2_ionization"))
    e_o2.ionization_energy = O2_IONIZATION_ENERGY_EV
    e_o2.ionization_species = "o2_ions"

    diag = new_diagnostic(OPENPMD_DIAG_NAME)
    diag.diag_type = "Full"
    diag.format = "openpmd"
    diag.fields_to_plot = "none"
    diag.intervals = str(max(1, max_steps))
    diag.dump_last_timestep = 1
    diag.write_species = 1
    diag.file_prefix = f"diags/{OPENPMD_DIAG_NAME}"
    diag.electrons.variables = ["x", "y", "z", "ux", "uy", "uz", "w"]
    diag.n2_ions.variables = ["x", "y", "z", "ux", "uy", "uz", "w"]
    diag.o2_ions.variables = ["x", "y", "z", "ux", "uy", "uz", "w"]

    (output_dir / "cross_section_metadata.json").write_text(
        json.dumps(metadata, indent=2) + "\n",
        encoding="utf-8",
    )


def add_test_electrons(count: int) -> None:
    from pywarpx.particle_containers import ParticleContainerWrapper

    wrapper = ParticleContainerWrapper("electrons")
    radius = np.linspace(0.1, 20.0, count)
    theta = np.linspace(0.0, 2.0 * math.pi, count, endpoint=False)
    gamma = 1.0 + TEST_ELECTRON_KINETIC_ENERGY_EV / ME_C2_EV
    uz = C_M_PER_S * math.sqrt(gamma * gamma - 1.0)
    wrapper.add_particles(
        x=radius * np.cos(theta),
        y=radius * np.sin(theta),
        z=np.full(count, 100.0),
        ux=np.zeros(count),
        uy=np.zeros(count),
        uz=np.full(count, uz),
        w=np.full(count, 1.0e6),
        unique_particles=False,
    )


def read_openpmd_species(diag_path: Path) -> tuple[dict[str, Any], list[str]]:
    errors: list[str] = []
    summary: dict[str, Any] = {
        "diag_path": workspace_path(diag_path),
        "openpmd_files": sorted(workspace_path(path) for path in diag_path.glob("openpmd_*.bp5")),
        "openpmd_readable": False,
        "available_iterations": [],
        "available_species": [],
        "selected_iteration": None,
        "species": {},
    }
    if not diag_path.exists():
        return summary, ["openpmd_diag_path_missing"]
    if not summary["openpmd_files"]:
        return summary, ["openpmd_bp5_files_missing"]
    try:
        from openpmd_viewer import OpenPMDTimeSeries

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            ts = OpenPMDTimeSeries(str(diag_path))
        iterations = [int(item) for item in ts.iterations]
        species = list(getattr(ts, "avail_species", []))
        summary["available_iterations"] = iterations
        summary["available_species"] = species
        if not iterations:
            return summary, ["openpmd_iterations_missing"]
        iteration = iterations[-1]
        summary["selected_iteration"] = int(iteration)
        for species_name in ["electrons", "n2_ions", "o2_ions"]:
            if species_name not in species:
                summary["species"][species_name] = {"available": False}
                continue
            arrays = ts.get_particle(
                ["x", "y", "z", "ux", "uy", "uz", "w"],
                species=species_name,
                iteration=iteration,
                plot=False,
            )
            arrays = [np.asarray(item) for item in arrays]
            weights = arrays[-1]
            summary["species"][species_name] = {
                "available": True,
                "macro_particle_count": int(weights.size),
                "weight_sum": float(np.sum(weights)) if weights.size else 0.0,
                "arrays_all_finite": bool(all(np.all(np.isfinite(item)) for item in arrays)),
            }
        summary["openpmd_readable"] = True
        summary["readback_backend"] = "openpmd_viewer"
    except Exception as exc:  # pragma: no cover - depends on local WarpX/openPMD
        api_summary, api_errors = read_openpmd_species_with_api(diag_path, summary)
        if api_errors:
            summary.update(api_summary)
            errors.append(f"openpmd_viewer_readback_failed:{type(exc).__name__}:{exc}")
            errors.extend(api_errors)
        else:
            summary.update(api_summary)
    return summary, errors


def read_openpmd_species_with_api(
    diag_path: Path,
    base_summary: dict[str, Any],
) -> tuple[dict[str, Any], list[str]]:
    summary = dict(base_summary)
    errors: list[str] = []
    try:
        import openpmd_api as io

        series = io.Series(str(diag_path / "openpmd_%T.bp5"), io.Access.read_only)
        iterations = [int(item) for item in series.iterations]
        summary["available_iterations"] = iterations
        if not iterations:
            series.close()
            return summary, ["openpmd_api_iterations_missing"]
        iteration = iterations[-1]
        summary["selected_iteration"] = int(iteration)
        openpmd_iteration = series.iterations[iteration]
        species = [str(item) for item in openpmd_iteration.particles]
        summary["available_species"] = species
        summary["species"] = {}

        def load_component(species_name: str, record_name: str, component_name: str | None) -> np.ndarray:
            record = openpmd_iteration.particles[species_name][record_name]
            components = list(record)
            if component_name is None:
                selected = components[0]
            elif component_name in components:
                selected = component_name
            else:
                raise KeyError(f"{species_name}.{record_name}.{component_name} missing")
            array = record[selected].load_chunk()
            series.flush()
            return np.asarray(array)

        for species_name in ["electrons", "n2_ions", "o2_ions"]:
            if species_name not in species:
                summary["species"][species_name] = {"available": False}
                continue
            arrays = [
                load_component(species_name, "position", "x"),
                load_component(species_name, "position", "y"),
                load_component(species_name, "position", "z"),
                load_component(species_name, "momentum", "x"),
                load_component(species_name, "momentum", "y"),
                load_component(species_name, "momentum", "z"),
                load_component(species_name, "weighting", None),
            ]
            weights = arrays[-1]
            summary["species"][species_name] = {
                "available": True,
                "macro_particle_count": int(weights.size),
                "weight_sum": float(np.sum(weights)) if weights.size else 0.0,
                "arrays_all_finite": bool(all(np.all(np.isfinite(item)) for item in arrays)),
            }
        summary["openpmd_readable"] = True
        summary["readback_backend"] = "openpmd_api"
        series.close()
    except Exception as exc:  # pragma: no cover - depends on local WarpX/openPMD
        errors.append(f"openpmd_api_readback_failed:{type(exc).__name__}:{exc}")
    return summary, errors


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--max-steps", type=int, default=10)
    parser.add_argument("--particle-count", type=int, default=1000)
    parser.add_argument("--dt-s", type=float, default=DEFAULT_DT_S)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    import pywarpx

    clean_output(args.output_dir)
    previous_cwd = Path.cwd()
    start_utc = utc_now()
    max_rss = sample_memory_bytes()
    errors: list[str] = []
    native_initialized = False
    try:
        os.chdir(args.output_dir)
        configure_domain(args.output_dir, args.max_steps, args.dt_s)
        pywarpx.warpx.init(max_step=args.max_steps)
        native_initialized = True
        add_test_electrons(args.particle_count)
        pywarpx.warpx.step(args.max_steps)
        memory = sample_memory_bytes()
        if memory is not None:
            max_rss = max(max_rss or 0, memory)
    except Exception as exc:  # pragma: no cover - depends on local WarpX
        errors.append(f"n2_o2_mcc_smoke_failed:{type(exc).__name__}:{exc}")
    finally:
        os.chdir(previous_cwd)
        if native_initialized:
            try:
                pywarpx.warpx.finalize()
                pywarpx.libwarpx.initialized = False
            except Exception as exc:
                errors.append(f"native_finalize_failed:{type(exc).__name__}:{exc}")

    readback, readback_errors = read_openpmd_species(args.output_dir / "diags" / OPENPMD_DIAG_NAME)
    errors.extend(readback_errors)
    metadata = ensure_n2_o2_cross_sections()
    species_payload = readback.get("species", {})
    finite_ok = all(
        item.get("arrays_all_finite") is True
        for item in species_payload.values()
        if item.get("available") is True
    )
    ions_available = bool(
        species_payload.get("n2_ions", {}).get("available")
        or species_payload.get("o2_ions", {}).get("available")
    )
    payload = {
        "description": "Tiny WarpX/PyWarpX smoke for separate N2/O2 background_mcc blocks.",
        "generated_by": "scripts/gourbin_pywarpx_n2_o2_mcc_smoke.py",
        "status": "passed" if not errors and readback.get("openpmd_readable") and finite_ok else "failed",
        "start_utc": start_utc,
        "end_utc": utc_now(),
        "command": " ".join([sys.executable, *sys.argv]),
        "max_steps": args.max_steps,
        "dt_s": args.dt_s,
        "injected_electron_macro_particles": args.particle_count,
        "injected_electron_kinetic_energy_eV": TEST_ELECTRON_KINETIC_ENERGY_EV,
        "warpx_momentum_units": "ux/uy/uz are gamma*v in m/s",
        "n2_density_m3": N2_DENSITY_M3,
        "o2_density_m3": O2_DENSITY_M3,
        "cross_section_provenance": metadata.get("provenance_kind"),
        "science_promotion_allowed": bool(metadata.get("science_promotion_allowed")),
        "openpmd_readback": readback,
        "ion_species_available": ions_available,
        "max_rss_bytes": max_rss,
        "validation_error_count": len(errors),
        "validation_errors": errors,
        "notes": (
            "Zero ion macro-particles in this tiny smoke is acceptable only if "
            "the species are configured/readable and collision probability is too "
            "small for the selected particle count and step count."
        ),
    }
    (args.output_dir / "n2_o2_mcc_smoke_summary.json").write_text(
        json.dumps(payload, indent=2) + "\n",
        encoding="utf-8",
    )
    print(
        "Wrote N2/O2 MCC smoke; "
        f"status={payload['status']} readable={readback.get('openpmd_readable')} "
        f"ions_available={ions_available} rss={max_rss}"
    )
    if payload["status"] != "passed":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
