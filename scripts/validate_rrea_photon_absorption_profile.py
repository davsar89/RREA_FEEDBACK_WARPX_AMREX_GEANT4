#!/usr/bin/env python3
"""Validate the RREA photon absorption profile against exp(-x/MFP) (FIX-4A).

photon_transport_fix_2026_07 / V-D.

A monoenergetic +z photon pencil beam is injected (via the test-only
``rrea.transport_photon_beam_*`` knobs) into a field-off, seed-free RZ run.
Photons are field-independent (step ``ds = c*dt``) and electron-independent, so
with zero seed electrons and E0 = 0 the only mesh depositions come from photon
interactions, placed at the FIX-4A sub-step interaction point.

The per-step RREA VisMF deposition FABs (``ionization_event_count`` and
``energy_loss_density_ev_per_m3``) are volume-normalised and reset every step, so
the run dumps every step (``rrea.diag_interval=1``) and this script sums
``sum_i arr(i,j)*cell_volume(i,j)`` over all radii and all steps to recover the
interaction-depth profile P(z).  For a pencil beam P(z) ~ exp(-(z-z0)/lambda);
lambda_fit (from a weighted log-linear fit near z0) is compared to the runtime
``photon_interaction_mfp_air`` table -- the MFP the transport actually samples.

No new engine physics is exercised beyond the shared photon-transport loop that
FIX-4A modified; the beam injector is default-off (macro count 0) so production
decks are byte-identical.
"""

from __future__ import annotations

import argparse
import bisect
import csv
import json
import math
import os
import re
import shutil
import struct
import subprocess
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "scripts") not in sys.path:
    sys.path.insert(0, str(ROOT / "scripts"))

from rrea_profiled_atmosphere import format_command, write_json  # noqa: E402

C_LIGHT = 299792458.0

DEFAULT_BASE_INPUT = ROOT / "cases/rrea/amrex_final_templates/rate_2.94e13/inputs"
DEFAULT_MFP_TABLE = (
    ROOT / "rrea_transport_tables/mc_tables/photon_interaction_mfp_air.csv"
)
DEFAULT_OUTPUT = ROOT / "runs_rrea/photon_absorption_profile"

# 19-column seed-schedule header (mirrors rrea_profiled_atmosphere.write_seed_schedule).
_SCHEDULE_FIELDS = [
    "case_id", "macro_index", "time_s", "x_m", "y_m", "r_m", "z_m", "phi_rad",
    "source_radius_m", "kinetic_energy_eV", "ux", "uy", "uz",
    "weight_real_electrons", "represented_real_electrons", "species_id",
    "generation_id", "source_region", "direction_model",
]


# --------------------------------------------------------------------------- #
# VisMF (AMReX MultiFab, Version_v1 / FAB_NATIVE) reader.
# Header ground truth: AMReX_VisMF.cpp operator>>; FAB header: AMReX_FArrayBox.cpp.
# --------------------------------------------------------------------------- #
_FABONDISK_RE = re.compile(r"FabOnDisk:\s+(\S+)\s+(\d+)")
_FAB_HEADER_RE = re.compile(
    r"FAB \(\((\d+), \([\d ]+\)\),\((\d+), \(([\d ]+)\)\)\)"
    r"\(\((-?\d+),(-?\d+)\) \((-?\d+),(-?\d+)\) \((-?\d+),(-?\d+)\)\)\s+(\d+)"
)


def parse_vismf_header(h_path: Path) -> dict[str, Any]:
    text = h_path.read_text(encoding="ascii", errors="replace")
    lines = text.splitlines()
    ncomp = int(lines[2].strip())
    fods = [(m.group(1), int(m.group(2))) for m in _FABONDISK_RE.finditer(text)]
    if not fods:
        raise ValueError(f"no FabOnDisk entries in {h_path}")
    return {"ncomp": ncomp, "fods": fods}


def read_fab(d_path: Path, offset: int) -> dict[str, Any]:
    """Read one FArrayBox at ``offset`` in a ``_D_*`` file. ncomp==1 assumed."""
    with d_path.open("rb") as handle:
        handle.seek(offset)
        chunk = handle.read(2048)
        nl = chunk.index(b"\n")
        header = chunk[:nl].decode("ascii")
        data_start = offset + nl + 1
        m = _FAB_HEADER_RE.match(header)
        if not m:
            raise ValueError(f"unparsable FAB header at {d_path}:{offset}: {header!r}")
        real_size = int(m.group(1))
        order_first = m.group(3).split()[0]
        lo0, lo1 = int(m.group(4)), int(m.group(5))
        hi0, hi1 = int(m.group(6)), int(m.group(7))
        # Groups 8-9 are the box ixType digits; the trailing digit (group 10)
        # is ncomp.  Using group 9 only worked while the RREA mesh fields were
        # nodal-tagged (type digit 1 == ncomp); the cell-centered grids from
        # the staggering_aware_handoff fix exposed it (EM/fluid review 2026-07).
        ncomp = int(m.group(10))
        # AMReX prints the byte-order permutation descending (8 7 .. 1) for native
        # little-endian on x86 and ascending (1 2 .. 8) for big-endian.
        endian = ">" if order_first == "1" else "<"
        nx = hi0 - lo0 + 1
        ny = hi1 - lo1 + 1
        count = nx * ny * ncomp
        handle.seek(data_start)
        raw = handle.read(count * real_size)
    if len(raw) != count * real_size:
        raise ValueError(f"short FAB read at {d_path}:{offset}")
    vals = struct.unpack(f"{endian}{count}d", raw)
    return {"lo0": lo0, "lo1": lo1, "nx": nx, "ny": ny, "ncomp": ncomp, "vals": vals}


def cell_volume(gi: int, dr: float, dz: float, r_lo: float) -> float:
    r_inner = max(0.0, r_lo + gi * dr)
    r_outer = r_lo + (gi + 1) * dr
    return math.pi * (r_outer * r_outer - r_inner * r_inner) * dz


def accumulate_profile(
    diag_root: Path, field: str, nz: int, dr: float, dz: float, r_lo: float
) -> tuple[list[float], int]:
    """Sum sum_i arr(i,j)*volume(i,j) over all radii and all step dumps -> P(z_j)."""
    profile = [0.0] * nz
    step_dirs = sorted(diag_root.glob("step*"))
    used = 0
    for step_dir in step_dirs:
        level = step_dir / "Level_0"
        h_path = level / f"{field}_H"
        if not h_path.exists():
            continue
        header = parse_vismf_header(h_path)
        for fname, offset in header["fods"]:
            fab = read_fab(level / fname, offset)
            nx, ny = fab["nx"], fab["ny"]
            vals = fab["vals"]
            for lj in range(ny):
                gj = fab["lo1"] + lj
                if gj < 0 or gj >= nz:
                    continue
                acc = 0.0
                base = lj * nx
                for li in range(nx):
                    gi = fab["lo0"] + li
                    acc += vals[base + li] * cell_volume(gi, dr, dz, r_lo)
                profile[gj] += acc
        used += 1
    return profile, used


# --------------------------------------------------------------------------- #
# Reference MFP table (energy_eV, STP MFP; scales as 1/density_ratio).  The
# schema-5 table names the runtime column charged_feedback_mfp_m_stp (the
# Rayleigh-excluded MFP the transport actually uses); older fixtures used
# photon_mfp_m.  Accept either (EM/fluid review 2026-07).
# --------------------------------------------------------------------------- #
def load_mfp_table(path: Path) -> tuple[list[float], list[float]]:
    energies: list[float] = []
    mfps: list[float] = []
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        columns = reader.fieldnames or []
        for candidate in ("charged_feedback_mfp_m_stp", "photon_mfp_m"):
            if candidate in columns:
                mfp_column = candidate
                break
        else:
            raise SystemExit(
                f"no MFP column in {path}: expected charged_feedback_mfp_m_stp "
                f"or photon_mfp_m, found {columns}"
            )
        for row in reader:
            energies.append(float(row["energy_eV"]))
            mfps.append(float(row[mfp_column]))
    order = sorted(range(len(energies)), key=lambda i: energies[i])
    return [energies[i] for i in order], [mfps[i] for i in order]


def mfp_at(energies: list[float], mfps: list[float], e_ev: float, density_ratio: float) -> float:
    if e_ev <= energies[0]:
        base = mfps[0]
    elif e_ev >= energies[-1]:
        base = mfps[-1]
    else:
        i = bisect.bisect_right(energies, e_ev) - 1
        x0, x1 = math.log(energies[i]), math.log(energies[i + 1])
        y0, y1 = math.log(mfps[i]), math.log(mfps[i + 1])
        t = (math.log(e_ev) - x0) / (x1 - x0)
        base = math.exp(y0 + t * (y1 - y0))
    return base / density_ratio


# --------------------------------------------------------------------------- #
# Weighted log-linear fit of P(z) ~ A*exp(-(z-z0)/lambda).
# --------------------------------------------------------------------------- #
def fit_lambda(
    profile: list[float],
    z_centers: list[float],
    z0: float,
    lam_ref: float,
    frac_lo: float,
    frac_hi: float,
) -> dict[str, Any] | None:
    pts = []
    z_min = z0 + frac_lo * lam_ref
    z_max = z0 + frac_hi * lam_ref
    for z, p in zip(z_centers, profile):
        if p <= 0.0 or z < z_min or z > z_max:
            continue
        pts.append((z, math.log(p), p))
    if len(pts) < 5:
        return None
    weight = sum(w for _, _, w in pts)
    zbar = sum(w * z for z, _, w in pts) / weight
    ybar = sum(w * y for _, y, w in pts) / weight
    num = sum(w * (z - zbar) * (y - ybar) for z, y, w in pts)
    den = sum(w * (z - zbar) ** 2 for z, _, w in pts)
    if den <= 0.0:
        return None
    slope = num / den
    if slope >= 0.0:
        return None
    intercept = ybar - slope * zbar
    lam_fit = -1.0 / slope
    resid = [y - (slope * z + intercept) for z, y, _ in pts]
    rms = math.sqrt(sum(r * r for r in resid) / len(resid))
    return {
        "lambda_fit_m": lam_fit,
        "residual_rms_ln": rms,
        "max_abs_residual_ln": max(abs(r) for r in resid),
        "n_points": len(pts),
        "z_range_m": [z_min, z_max],
    }


# --------------------------------------------------------------------------- #
# Run one beam case.
# --------------------------------------------------------------------------- #
def write_null_schedule(path: Path, case_id: str) -> None:
    """Header + a single far-future event: schedule is non-empty (no empty-file
    abort) but the event never falls inside a step window, so zero seed electrons
    are injected."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=_SCHEDULE_FIELDS)
        writer.writeheader()
        writer.writerow(
            {
                "case_id": case_id, "macro_index": "0", "time_s": "1.0e30",
                "x_m": "0.0", "y_m": "0.0", "r_m": "0.0", "z_m": "0.0",
                "phi_rad": "0.0", "source_radius_m": "1.0",
                "kinetic_energy_eV": "1000000.0", "ux": "0.0", "uy": "0.0",
                "uz": "1.0", "weight_real_electrons": "1.0",
                "represented_real_electrons": "1.0", "species_id": "1",
                "generation_id": "0", "source_region": "null_far_future",
                "direction_model": "field_aligned_positive_z",
            }
        )


def geometry_for(lam_m: float, args: argparse.Namespace) -> dict[str, float | int]:
    z0 = max(args.z0_floor_m, 0.03 * 5.5 * lam_m)
    domain_z = z0 + args.decay_lengths * lam_m
    target_dz = lam_m / args.cells_per_lambda
    n_cell_z = min(2000, max(152, int(round(domain_z / target_dz))))
    # AMReX requires n_cell divisible by the blocking factor (8); round up.
    n_cell_z = ((n_cell_z + 7) // 8) * 8
    dz = domain_z / n_cell_z
    ds = domain_z / args.crossing_steps
    dt = ds / C_LIGHT
    max_step = args.crossing_steps + args.tail_steps
    return {
        "z0_m": z0, "domain_z_m": domain_z, "n_cell_z": n_cell_z, "dz_m": dz,
        "ds_m": ds, "dt_s": dt, "max_step": max_step,
    }


def beam_overrides(
    *, case_id: str, run_dir: Path, schedule: Path, energy_eV: float,
    density_ratio: float, geom: dict[str, float | int], args: argparse.Namespace,
) -> list[str]:
    r_max = args.r_max_m
    n_cell_r = args.n_cell_r
    return [
        f"rrea.case_id={case_id}",
        f"rrea.seed_schedule_path={schedule}",
        f"rrea_electrons.source_schedule_file={schedule}",
        f"rrea_electrons.source_schedule_case_id={case_id}",
        # --- field OFF (photons ignore E anyway; guarantees no electron drift) ---
        "rrea.initial_field_mode=constant",
        "rrea.acceleration_field_v_per_m=0",
        "rrea.initial_ez_v_per_m=0",
        "rrea.air_density_model=constant_altitude",
        f"rrea.transport_density_ratio={density_ratio:.17g}",
        f"my_constants.rho_air_stp_ratio={density_ratio:.17g}",
        # The brems_photon_energy_cdf_air table starts at 10 keV,
        # so the FIX-3 startup guard requires photon_cutoff_eV >= 10 keV.  The beam
        # (>=20 keV) and its single-Compton survivors (>=18.5 keV) stay above it, and
        # the reference MFP table is cutoff-independent, so the profile is unaffected.
        "rrea.photon_cutoff_eV=10000",
        # --- monoenergetic +z photon pencil beam (test-only, default-off knobs) ---
        f"rrea.transport_photon_beam_macros={args.macros}",
        f"rrea.transport_photon_beam_energy_eV={energy_eV:.17g}",
        f"rrea.transport_photon_beam_z0_m={geom['z0_m']:.17g}",
        "rrea.transport_photon_beam_radius_m=0.0",
        "rrea.transport_photon_beam_weight=1.0",
        "rrea.transport_photon_beam_inject_step=0",
        # --- no thinning / weight windows: keep the known beam intact ---
        "rrea.max_photon_macros=0",
        "rrea.enable_particle_thinning=0",
        "rrea.use_weight_windows=0",
        # --- dump rrea VisMF fields every step; suppress WarpX plotfiles ---
        "rrea.diag_interval=1",
        f"rrea.output_dir={run_dir}",
        "diag0.fields_to_plot=none",
        "diag0.write_species=0",
        "diag0.dump_last_timestep=0",
        "diag0.intervals=1000000000",
        "diag1.fields_to_plot=none",
        "diag1.write_species=0",
        "diag1.dump_last_timestep=0",
        "diag1.intervals=1000000000",
        # --- geometry / stepping ---
        f"geometry.prob_hi={r_max:.17g} {geom['domain_z_m']:.17g}",
        f"amr.n_cell={n_cell_r} {geom['n_cell_z']}",
        "amr.max_grid_size=2048",
        f"max_step={geom['max_step']}",
        "stop_time=1.0",
        f"warpx.const_dt={geom['dt_s']:.17g}",
        f"my_constants.domain_height_m={geom['domain_z_m']:.17g}",
        "my_constants.final_time_s=1.0",
        f"my_constants.dt_const={geom['dt_s']:.17g}",
    ]


def run_warpx(command: list[str], run_dir: Path) -> None:
    env = os.environ.copy()
    straw = r"C:\Strawberry\c\bin"
    if os.path.isdir(straw) and straw.lower() not in env.get("PATH", "").lower():
        env["PATH"] = straw + os.pathsep + env.get("PATH", "")
    with (run_dir / "stdout.txt").open("w", encoding="utf-8") as out, (
        run_dir / "stderr.txt"
    ).open("w", encoding="utf-8") as err:
        result = subprocess.run(
            command, cwd=ROOT, env=env, stdout=out, stderr=err, text=True, check=False
        )
    write_json(run_dir / "command.json", command)
    if result.returncode != 0:
        raise SystemExit(
            f"WarpX failed with exit {result.returncode}; see {run_dir/'stderr.txt'}"
        )


def run_case(energy_eV: float, args: argparse.Namespace, table: tuple) -> dict[str, Any]:
    energies, mfps = table
    lam_ref = mfp_at(energies, mfps, energy_eV, args.density_ratio)
    geom = geometry_for(lam_ref, args)
    case_id = f"photon_beam_{energy_eV:.6g}eV_rho{args.density_ratio:.4g}".replace(".", "p")
    run_dir = args.output_dir / case_id
    if run_dir.exists():
        shutil.rmtree(run_dir)
    run_dir.mkdir(parents=True)
    schedule = run_dir / "null_seed_schedule.csv"
    write_null_schedule(schedule, case_id)

    command = [
        str(args.warpx_exe),
        str(args.base_input),
        *beam_overrides(
            case_id=case_id, run_dir=run_dir, schedule=schedule,
            energy_eV=energy_eV, density_ratio=args.density_ratio, geom=geom, args=args,
        ),
    ]
    run_warpx(command, run_dir)

    dr = args.r_max_m / args.n_cell_r
    dz = float(geom["dz_m"])
    # RREA diagnostic MultiFabs are cell-centred since the
    # staggering_aware_handoff fix (EM/fluid review 2026-07): n_cell values at
    # z = (j+0.5)*dz.
    nz = int(geom["n_cell_z"])
    z_centers = [(j + 0.5) * dz for j in range(nz)]
    diag_root = run_dir / "rrea_diag"

    ion_profile, n_dumps = accumulate_profile(diag_root, "ionization_event_count", nz, dr, dz, 0.0)
    e_profile, _ = accumulate_profile(diag_root, "energy_loss_density_ev_per_m3", nz, dr, dz, 0.0)

    total_events = sum(ion_profile)
    z0 = float(geom["z0_m"])
    fit = fit_lambda(ion_profile, z_centers, z0, lam_ref, args.fit_lo, args.fit_hi)
    fit_wide = fit_lambda(ion_profile, z_centers, z0, lam_ref, args.fit_lo, args.fit_hi + 1.5)
    energy_fit = fit_lambda(e_profile, z_centers, z0, lam_ref, args.fit_lo, args.fit_hi)

    if fit is None:
        return {
            "status": "failed", "case_id": case_id, "energy_eV": energy_eV,
            "reason": "insufficient profile statistics for a fit", "n_dumps": n_dumps,
            "total_ionization_pair_weight": total_events, "run_dir": str(run_dir),
        }

    lam_fit = fit["lambda_fit_m"]
    rel_err = lam_fit / lam_ref - 1.0
    ion_pairs_per_macro = total_events / max(args.macros, 1)
    passed = abs(rel_err) <= args.tolerance and fit["residual_rms_ln"] <= args.rms_tolerance

    # Persist the summed profile for offline inspection / plotting.
    with (run_dir / "absorption_profile.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["z_m", "ionization_event_weight", "energy_loss_eV"])
        for z, iv, ev in zip(z_centers, ion_profile, e_profile):
            writer.writerow([f"{z:.6f}", f"{iv:.9e}", f"{ev:.9e}"])

    result = {
        "status": "passed" if passed else "failed",
        "case_id": case_id,
        "energy_eV": energy_eV,
        "density_ratio": args.density_ratio,
        "lambda_ref_table_m": lam_ref,
        "lambda_fit_m": lam_fit,
        "relative_error": rel_err,
        "tolerance": args.tolerance,
        "residual_rms_ln": fit["residual_rms_ln"],
        "max_abs_residual_ln": fit["max_abs_residual_ln"],
        "rms_tolerance": args.rms_tolerance,
        "fit_points": fit["n_points"],
        "fit_z_range_m": fit["z_range_m"],
        "lambda_fit_wide_m": None if fit_wide is None else fit_wide["lambda_fit_m"],
        "lambda_fit_energyloss_m": None if energy_fit is None else energy_fit["lambda_fit_m"],
        "geometry": geom,
        "sub_step_ds_m": geom["ds_m"],
        "n_dumps": n_dumps,
        "total_ionization_pair_weight": total_events,
        "ion_pairs_per_macro": ion_pairs_per_macro,
        "beam_macros": args.macros,
        "run_dir": str(run_dir),
        "command": format_command(command),
    }
    write_json(run_dir / "case_summary.json", result)
    return result


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--warpx-exe", type=Path, required=True)
    parser.add_argument("--base-input", type=Path, default=DEFAULT_BASE_INPUT)
    parser.add_argument("--mfp-table", type=Path, default=DEFAULT_MFP_TABLE)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--photon-energy-eV", action="append", type=float)
    parser.add_argument("--density-ratio", type=float, default=1.0)
    parser.add_argument("--macros", type=int, default=200000)
    parser.add_argument("--r-max-m", type=float, default=8.0)
    parser.add_argument("--n-cell-r", type=int, default=8)
    parser.add_argument("--decay-lengths", type=float, default=5.5)
    parser.add_argument("--cells-per-lambda", type=float, default=50.0)
    parser.add_argument("--crossing-steps", type=int, default=50)
    parser.add_argument("--tail-steps", type=int, default=14)
    parser.add_argument("--z0-floor-m", type=float, default=2.0)
    parser.add_argument("--fit-lo", type=float, default=0.3, help="fit start, in lambda from z0")
    parser.add_argument("--fit-hi", type=float, default=2.0, help="fit end, in lambda from z0")
    parser.add_argument("--tolerance", type=float, default=0.08)
    parser.add_argument("--rms-tolerance", type=float, default=0.25)
    args = parser.parse_args()
    if not args.photon_energy_eV:
        args.photon_energy_eV = [2.0e4, 1.0e5]
    return args


def main() -> None:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    table = load_mfp_table(args.mfp_table)
    results = [run_case(e, args, table) for e in sorted(set(args.photon_energy_eV))]
    overall = "passed" if all(r["status"] == "passed" for r in results) else "failed"
    summary = {
        "status": overall,
        "scope": "photon_absorption_profile_vs_exp_mfp",
        "fix": "photon_transport_fix_2026_07/FIX-4A (V-D)",
        "density_ratio": args.density_ratio,
        "mfp_table": str(args.mfp_table),
        "results": results,
    }
    write_json(args.output_dir / "photon_absorption_profile_summary.json", summary)
    print(json.dumps(
        {
            "status": overall,
            "cases": [
                {
                    "energy_eV": r["energy_eV"],
                    "lambda_ref_m": r.get("lambda_ref_table_m"),
                    "lambda_fit_m": r.get("lambda_fit_m"),
                    "relative_error": r.get("relative_error"),
                    "residual_rms_ln": r.get("residual_rms_ln"),
                    "status": r["status"],
                }
                for r in results
            ],
        },
        indent=2,
    ))
    if overall != "passed":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
