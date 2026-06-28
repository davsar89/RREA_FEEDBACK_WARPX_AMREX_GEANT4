#!/usr/bin/env python3
"""Continue a profiled RREA handoff with density-scaled ion drift.

The preferred input is a compact C++ AMReX/WarpX handoff containing signed
fields and low-energy mesh species.  A video-derived handoff remains available
only as an explicit debug fallback because it has no signed Er/Ez, ne_low, or
n_neg state.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import tempfile
from pathlib import Path
from typing import Any

import numpy as np

from gourbin_profiled_atmosphere import (
    ALTITUDE_AT_Z0_M,
    DEFAULT_DENSITY_PROFILE,
    Profile,
    load_density_ratio_profile,
)
from render_gourbin_profiled_video import frame_array_indices, load_frames


QE = 1.602176634e-19
EPS0 = 8.8541878128e-12


def write_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def linspace(start: float, stop: float, count: int) -> np.ndarray:
    if count <= 1:
        return np.array([start], dtype=float)
    return np.linspace(start, stop, count)


def logspace_times(start: float, stop: float, count: int) -> np.ndarray:
    if count <= 1:
        return np.array([stop], dtype=float)
    if start <= 0.0:
        raise ValueError("log-spaced continuation times require positive start time")
    return np.exp(np.linspace(math.log(start), math.log(stop), count))


def z_centers_from_meta(capture_meta: dict[str, Any]) -> np.ndarray:
    nz = int(capture_meta["nz"])
    z_min = float(capture_meta["z_min_m"])
    z_max = float(capture_meta["z_max_m"])
    dz = (z_max - z_min) / nz
    return z_min + (np.arange(nz, dtype=float) + 0.5) * dz


def r_centers_from_meta(capture_meta: dict[str, Any]) -> np.ndarray:
    nr = int(capture_meta["nr"])
    r_min = float(capture_meta["r_min_m"])
    r_max = float(capture_meta["r_max_m"])
    dr = (r_max - r_min) / nr
    return r_min + (np.arange(nr, dtype=float) + 0.5) * dr


def rz_cell_volumes(capture_meta: dict[str, Any]) -> np.ndarray:
    nr = int(capture_meta["nr"])
    nz = int(capture_meta["nz"])
    r_min = float(capture_meta["r_min_m"])
    r_max = float(capture_meta["r_max_m"])
    z_min = float(capture_meta["z_min_m"])
    z_max = float(capture_meta["z_max_m"])
    dr = (r_max - r_min) / nr
    dz = (z_max - z_min) / nz
    r_edges = r_min + np.arange(nr + 1, dtype=float) * dr
    shell_area = math.pi * (r_edges[1:] ** 2 - r_edges[:-1] ** 2)
    return np.broadcast_to((shell_area * dz)[None, :], (nz, nr)).copy()


def r_edges_from_meta(capture_meta: dict[str, Any]) -> np.ndarray:
    nr = int(capture_meta["nr"])
    r_min = float(capture_meta["r_min_m"])
    r_max = float(capture_meta["r_max_m"])
    return r_min + np.arange(nr + 1, dtype=float) * ((r_max - r_min) / nr)


def z_edges_from_meta(capture_meta: dict[str, Any]) -> np.ndarray:
    nz = int(capture_meta["nz"])
    z_min = float(capture_meta["z_min_m"])
    z_max = float(capture_meta["z_max_m"])
    return z_min + np.arange(nz + 1, dtype=float) * ((z_max - z_min) / nz)


def density_ratio_by_z(
    capture_meta: dict[str, Any],
    density_profile: Profile,
) -> np.ndarray:
    z = z_centers_from_meta(capture_meta)
    altitude0 = float(capture_meta.get("altitude_msl_at_z0_m", ALTITUDE_AT_Z0_M))
    values = np.array([density_profile.interpolate(altitude0 + float(zi)) for zi in z])
    if not np.all(np.isfinite(values)) or np.any(values <= 0.0):
        raise ValueError("density profile interpolation produced invalid density ratios")
    return values


def ion_mobility_by_z(
    *,
    model: str,
    absolute_mobility: float,
    reduced_stp_mobility: float,
    density_ratio_z: np.ndarray,
    density_ratio_floor: float,
) -> np.ndarray:
    if absolute_mobility <= 0.0 or reduced_stp_mobility <= 0.0:
        raise ValueError("ion mobilities must be positive")
    if density_ratio_floor <= 0.0:
        raise ValueError("density_ratio_floor must be positive")
    if model == "absolute":
        return np.full_like(density_ratio_z, absolute_mobility, dtype=float)
    if model == "reduced_stp_density_scaled":
        return reduced_stp_mobility / np.maximum(density_ratio_z, density_ratio_floor)
    raise ValueError(f"unsupported ion mobility model: {model}")


def total_count(density: np.ndarray, volumes: np.ndarray) -> float:
    return float(np.sum(np.maximum(density, 0.0) * volumes))


def center_of_charge_z(density: np.ndarray, volumes: np.ndarray, z_centers: np.ndarray) -> float:
    weights = np.maximum(density, 0.0) * volumes
    total = float(np.sum(weights))
    if total <= 0.0:
        return float("nan")
    return float(np.sum(weights * z_centers[:, None]) / total)


def center_of_charge_r(density: np.ndarray, volumes: np.ndarray, r_centers: np.ndarray) -> float:
    weights = np.maximum(density, 0.0) * volumes
    total = float(np.sum(weights))
    if total <= 0.0:
        return float("nan")
    return float(np.sum(weights * r_centers[None, :]) / total)


def advect_z_outflow(
    density: np.ndarray,
    velocity_z: np.ndarray,
    dz: float,
    dt: float,
) -> np.ndarray:
    """Conservative first-order upwind z advection with zero inflow boundaries."""

    nz, nr = density.shape
    if velocity_z.shape != density.shape:
        raise ValueError("velocity_z shape must match density")
    face_velocity = np.zeros((nz + 1, nr), dtype=float)
    face_velocity[1:-1, :] = 0.5 * (velocity_z[:-1, :] + velocity_z[1:, :])
    face_velocity[0, :] = velocity_z[0, :]
    face_velocity[-1, :] = velocity_z[-1, :]

    flux = np.zeros_like(face_velocity)
    interior_left = density[:-1, :]
    interior_right = density[1:, :]
    positive = face_velocity[1:-1, :] >= 0.0
    flux[1:-1, :] = face_velocity[1:-1, :] * np.where(positive, interior_left, interior_right)
    flux[0, :] = np.where(face_velocity[0, :] < 0.0, face_velocity[0, :] * density[0, :], 0.0)
    flux[-1, :] = np.where(face_velocity[-1, :] > 0.0, face_velocity[-1, :] * density[-1, :], 0.0)

    updated = density - (dt / dz) * (flux[1:, :] - flux[:-1, :])
    return np.maximum(updated, 0.0)


def advect_rz_outflow(
    density: np.ndarray,
    velocity_r: np.ndarray,
    velocity_z: np.ndarray,
    r_edges: np.ndarray,
    z_edges: np.ndarray,
    dt: float,
) -> np.ndarray:
    """Conservative first-order upwind RZ advection with zero inflow boundaries."""

    nz, nr = density.shape
    if velocity_r.shape != density.shape or velocity_z.shape != density.shape:
        raise ValueError("velocity arrays must match density shape")
    dz = float(z_edges[1] - z_edges[0])
    cell_volumes = rz_cell_volumes(
        {
            "nr": nr,
            "nz": nz,
            "r_min_m": float(r_edges[0]),
            "r_max_m": float(r_edges[-1]),
            "z_min_m": float(z_edges[0]),
            "z_max_m": float(z_edges[-1]),
        }
    )

    z_face_velocity = np.zeros((nz + 1, nr), dtype=float)
    z_face_velocity[1:-1, :] = 0.5 * (velocity_z[:-1, :] + velocity_z[1:, :])
    z_face_velocity[0, :] = velocity_z[0, :]
    z_face_velocity[-1, :] = velocity_z[-1, :]
    z_flux = np.zeros_like(z_face_velocity)
    positive_z = z_face_velocity[1:-1, :] >= 0.0
    z_flux[1:-1, :] = z_face_velocity[1:-1, :] * np.where(
        positive_z, density[:-1, :], density[1:, :]
    )
    z_flux[0, :] = np.where(z_face_velocity[0, :] < 0.0, z_face_velocity[0, :] * density[0, :], 0.0)
    z_flux[-1, :] = np.where(
        z_face_velocity[-1, :] > 0.0, z_face_velocity[-1, :] * density[-1, :], 0.0
    )
    shell_area = math.pi * (r_edges[1:] ** 2 - r_edges[:-1] ** 2)
    z_delta = (z_flux[1:, :] - z_flux[:-1, :]) * shell_area[None, :]

    r_face_velocity = np.zeros((nz, nr + 1), dtype=float)
    r_face_velocity[:, 1:-1] = 0.5 * (velocity_r[:, :-1] + velocity_r[:, 1:])
    r_face_velocity[:, 0] = velocity_r[:, 0]
    r_face_velocity[:, -1] = velocity_r[:, -1]
    r_flux = np.zeros_like(r_face_velocity)
    positive_r = r_face_velocity[:, 1:-1] >= 0.0
    r_flux[:, 1:-1] = r_face_velocity[:, 1:-1] * np.where(
        positive_r, density[:, :-1], density[:, 1:]
    )
    r_flux[:, 0] = 0.0
    r_flux[:, -1] = np.where(
        r_face_velocity[:, -1] > 0.0, r_face_velocity[:, -1] * density[:, -1], 0.0
    )
    face_area_r = 2.0 * math.pi * r_edges * dz
    r_delta = r_flux[:, 1:] * face_area_r[None, 1:] - r_flux[:, :-1] * face_area_r[None, :-1]

    updated = density - dt * (z_delta + r_delta) / np.maximum(cell_volumes, 1.0e-300)
    return np.maximum(updated, 0.0)


def compute_sigma(
    ne_low: np.ndarray,
    n_pos: np.ndarray,
    n_neg: np.ndarray,
    electron_mobility: float,
    mu_pos_z: np.ndarray,
    mu_neg_z: np.ndarray,
) -> np.ndarray:
    return QE * (
        electron_mobility * np.maximum(ne_low, 0.0)
        + mu_pos_z[:, None] * np.maximum(n_pos, 0.0)
        + mu_neg_z[:, None] * np.maximum(n_neg, 0.0)
    )


def field_update_conductivity_cloud(
    er_v_m: np.ndarray,
    ez_v_m: np.ndarray,
    sigma: np.ndarray,
    dt: float,
    *,
    density_weight: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    weight = np.maximum(density_weight, 0.0)
    total_weight = float(np.sum(weight))
    if total_weight <= 0.0:
        return er_v_m, ez_v_m
    sigma_eff = float(np.sum(sigma * weight) / total_weight)
    if sigma_eff <= 0.0:
        return er_v_m, ez_v_m
    scale = math.exp(-sigma_eff * dt / EPS0)
    return er_v_m * scale, ez_v_m * scale


def dtype_from_real_size(real_size: int) -> np.dtype:
    if real_size == 4:
        return np.dtype("<f4")
    if real_size == 8:
        return np.dtype("<f8")
    raise ValueError(f"unsupported AMReX Real size: {real_size}")


def load_full_handoff_state(handoff_dir: Path) -> tuple[dict[str, np.ndarray], dict[str, Any]]:
    metadata_path = handoff_dir / "fluid_continuation_state.json"
    state_path = handoff_dir / "fluid_continuation_state.bin"
    if not metadata_path.exists() or not state_path.exists():
        raise FileNotFoundError(f"missing full handoff state below {handoff_dir}")
    metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    if metadata.get("handoff_source") != "full_amrex_state":
        raise ValueError(f"handoff metadata does not describe a full AMReX state: {metadata_path}")
    nr = int(metadata["nr"])
    nz = int(metadata["nz"])
    arrays = [str(name) for name in metadata["arrays"]]
    dtype = dtype_from_real_size(int(metadata["real_size_bytes"]))
    data = np.fromfile(state_path, dtype=dtype)
    expected = nr * nz * len(arrays)
    if data.size != expected:
        raise ValueError(
            f"handoff binary has {data.size} values, expected {expected} "
            f"({len(arrays)} arrays, {nz}x{nr})"
        )
    reshaped = data.reshape((len(arrays), nz, nr)).astype(np.float64, copy=False)
    fields = {name: reshaped[index].copy() for index, name in enumerate(arrays)}
    return fields, metadata


def load_video_derived_handoff(
    video_capture_dir: Path,
    handoff_capture_index: int,
    handoff_time_s: float | None,
) -> tuple[dict[str, np.ndarray], dict[str, Any]]:
    frames, frame_meta, capture_meta, _render_map = load_frames(video_capture_dir)
    indices = frame_array_indices(capture_meta, frames)
    ion_index = indices.get("positive_ion")
    if ion_index is None:
        raise SystemExit("input video archive does not contain n_positive_ion_m3")
    field_index = int(indices["field"])
    handoff_index = handoff_capture_index
    if handoff_index < 0:
        handoff_index = frames.shape[0] + handoff_index
    if handoff_index < 0 or handoff_index >= frames.shape[0]:
        raise SystemExit(f"handoff index out of range: {handoff_capture_index}")
    n_pos = np.asarray(frames[handoff_index, int(ion_index)], dtype=float).copy()
    abs_e_kvpm = np.asarray(frames[handoff_index, field_index], dtype=float)
    time_s = float(frame_meta[handoff_index].get("time_s", 0.0))
    if handoff_time_s is not None:
        time_s = handoff_time_s
    metadata = dict(capture_meta)
    metadata.update(
        {
            "handoff_source": "video_derived_positive_ion_and_field_magnitude",
            "time_s": time_s,
            "requested_export_time_s": time_s,
        }
    )
    fields = {
        "ne_low_m3": np.zeros_like(n_pos),
        "n_positive_ion_m3": n_pos,
        "n_negative_ion_m3": np.zeros_like(n_pos),
        "rho_fluid_C_m3": QE * n_pos,
        "sigma_S_m": np.zeros_like(n_pos),
        "tau_m_s": np.full_like(n_pos, np.inf),
        "Er_V_m": np.zeros_like(n_pos),
        "Ez_V_m": -np.maximum(abs_e_kvpm, 0.0) * 1000.0,
        "phi_V": np.zeros_like(n_pos),
    }
    return fields, metadata


def build_frame_metadata(times: np.ndarray, capture_meta: dict[str, Any]) -> list[dict[str, Any]]:
    nr = int(capture_meta["nr"])
    nz = int(capture_meta["nz"])
    rows = []
    for index, time_s in enumerate(times):
        rows.append(
            {
                "write_index": index,
                "capture_index": index,
                "step": -1,
                "time_s": f"{time_s:.17g}",
                "target_time_s": f"{time_s:.17g}",
                "nr": nr,
                "nz": nz,
                "r_min_m": capture_meta["r_min_m"],
                "r_max_m": capture_meta["r_max_m"],
                "z_min_m": capture_meta["z_min_m"],
                "z_max_m": capture_meta["z_max_m"],
                "altitude_msl_at_z0_m": capture_meta.get(
                    "altitude_msl_at_z0_m", ALTITUDE_AT_Z0_M
                ),
                "energy_threshold_eV": capture_meta.get("energy_threshold_eV", 1.0e6),
                "total_energetic_weight": "0",
                "max_energetic_density_m3": "0",
                "max_positive_ion_density_m3": "nan",
                "min_abs_E_kVpm": "nan",
                "max_abs_E_kVpm": "nan",
            }
        )
    return rows


def write_moments_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def run_continuation(args: argparse.Namespace) -> dict[str, Any]:
    if args.handoff_state_dir is not None:
        state_fields, capture_meta = load_full_handoff_state(args.handoff_state_dir)
    elif args.allow_video_derived_handoff:
        if args.video_capture_dir is None:
            raise SystemExit("--video-capture-dir is required for video-derived handoff fallback")
        state_fields, capture_meta = load_video_derived_handoff(
            args.video_capture_dir,
            args.handoff_capture_index,
            args.handoff_time_s,
        )
    else:
        raise SystemExit(
            "--handoff-state-dir is required. Use --allow-video-derived-handoff "
            "only for explicit debug fallback."
        )

    n_pos = np.asarray(state_fields["n_positive_ion_m3"], dtype=float).copy()
    n_neg = np.asarray(state_fields["n_negative_ion_m3"], dtype=float).copy()
    ne_low = np.asarray(state_fields["ne_low_m3"], dtype=float).copy()
    er_v_m = np.asarray(state_fields["Er_V_m"], dtype=float).copy()
    ez_v_m = np.asarray(state_fields["Ez_V_m"], dtype=float).copy()

    density_profile = load_density_ratio_profile(args.density_profile)
    density_ratio_z = density_ratio_by_z(capture_meta, density_profile)
    mu_pos_z = ion_mobility_by_z(
        model=args.ion_mobility_model,
        absolute_mobility=args.positive_ion_mobility_m2_per_vs,
        reduced_stp_mobility=args.positive_ion_reduced_mobility_stp_m2_per_vs,
        density_ratio_z=density_ratio_z,
        density_ratio_floor=args.density_ratio_floor,
    )
    mu_neg_z = ion_mobility_by_z(
        model=args.ion_mobility_model,
        absolute_mobility=args.negative_ion_mobility_m2_per_vs,
        reduced_stp_mobility=args.negative_ion_reduced_mobility_stp_m2_per_vs,
        density_ratio_z=density_ratio_z,
        density_ratio_floor=args.density_ratio_floor,
    )

    z_centers = z_centers_from_meta(capture_meta)
    r_centers = r_centers_from_meta(capture_meta)
    volumes = rz_cell_volumes(capture_meta)
    r_edges = r_edges_from_meta(capture_meta)
    z_edges = z_edges_from_meta(capture_meta)
    dr = (float(capture_meta["r_max_m"]) - float(capture_meta["r_min_m"])) / int(capture_meta["nr"])
    dz = (float(capture_meta["z_max_m"]) - float(capture_meta["z_min_m"])) / int(capture_meta["nz"])

    handoff_time_s = float(capture_meta.get("time_s", capture_meta.get("requested_export_time_s", 0.0)))
    if args.handoff_time_s is not None:
        handoff_time_s = args.handoff_time_s
    if args.final_time_s <= handoff_time_s:
        raise SystemExit("--final-time-s must exceed the handoff time")
    if args.time_spacing == "log":
        target_times = logspace_times(handoff_time_s, args.final_time_s, args.frames)
    else:
        target_times = linspace(handoff_time_s, args.final_time_s, args.frames)
    target_times[0] = handoff_time_s

    output_frames = np.zeros((args.frames, 3, n_pos.shape[0], n_pos.shape[1]), dtype=np.float64)
    moments: list[dict[str, Any]] = []
    initial_pos_count = total_count(n_pos, volumes)
    initial_center_z = center_of_charge_z(n_pos, volumes, z_centers)
    current_time = handoff_time_s
    max_mu_pos = float(np.max(mu_pos_z))
    max_mu_neg = float(np.max(mu_neg_z))
    max_abs_e = max(float(np.max(np.sqrt(er_v_m * er_v_m + ez_v_m * ez_v_m))), 1.0)
    cfl_dt = args.cfl * min(dr, dz) / max(
        max_mu_pos * max_abs_e,
        max_mu_neg * max_abs_e,
        1.0e-30,
    )
    max_step_dt = min(args.max_fluid_dt_s, cfl_dt)
    if max_step_dt <= 0.0 or not math.isfinite(max_step_dt):
        raise SystemExit("computed invalid fluid continuation timestep")

    for frame_index, target_time in enumerate(target_times):
        while current_time < float(target_time) - 1.0e-18:
            dt = min(max_step_dt, float(target_time) - current_time)
            if args.attachment_frequency_s > 0.0:
                old_ne = ne_low
                ne_low = ne_low * math.exp(-args.attachment_frequency_s * dt)
                n_neg = n_neg + np.maximum(old_ne - ne_low, 0.0)
            v_pos_r = mu_pos_z[:, None] * er_v_m
            v_pos_z = mu_pos_z[:, None] * ez_v_m
            v_neg_r = -mu_neg_z[:, None] * er_v_m
            v_neg_z = -mu_neg_z[:, None] * ez_v_m
            n_pos = advect_rz_outflow(n_pos, v_pos_r, v_pos_z, r_edges, z_edges, dt)
            n_neg = advect_rz_outflow(n_neg, v_neg_r, v_neg_z, r_edges, z_edges, dt)
            sigma = compute_sigma(
                ne_low,
                n_pos,
                n_neg,
                args.electron_mobility_m2_per_vs,
                mu_pos_z,
                mu_neg_z,
            )
            if args.field_mode == "conductivity_cloud":
                er_v_m, ez_v_m = field_update_conductivity_cloud(
                    er_v_m,
                    ez_v_m,
                    sigma,
                    dt,
                    density_weight=n_pos + n_neg + ne_low,
                )
            current_time += dt

        sigma = compute_sigma(
            ne_low,
            n_pos,
            n_neg,
            args.electron_mobility_m2_per_vs,
            mu_pos_z,
            mu_neg_z,
        )
        abs_e_kvpm_frame = np.sqrt(er_v_m * er_v_m + ez_v_m * ez_v_m) / 1000.0
        output_frames[frame_index, 0, :, :] = 0.0
        output_frames[frame_index, 1, :, :] = n_pos
        output_frames[frame_index, 2, :, :] = abs_e_kvpm_frame

        center_z = center_of_charge_z(n_pos, volumes, z_centers)
        center_r = center_of_charge_r(n_pos, volumes, r_centers)
        density_at_center = (
            density_profile.interpolate(float(capture_meta.get("altitude_msl_at_z0_m", ALTITUDE_AT_Z0_M)) + center_z)
            if math.isfinite(center_z)
            else float("nan")
        )
        mu_pos_at_center = (
            args.positive_ion_reduced_mobility_stp_m2_per_vs
            / max(density_at_center, args.density_ratio_floor)
            if args.ion_mobility_model == "reduced_stp_density_scaled" and math.isfinite(density_at_center)
            else args.positive_ion_mobility_m2_per_vs
        )
        moments.append(
            {
                "frame_index": frame_index,
                "time_s": f"{float(target_time):.17g}",
                "N_pos": f"{total_count(n_pos, volumes):.17g}",
                "N_neg": f"{total_count(n_neg, volumes):.17g}",
                "N_low_e": f"{total_count(ne_low, volumes):.17g}",
                "positive_ion_center_r_m": f"{center_r:.17g}",
                "positive_ion_center_z_m": f"{center_z:.17g}",
                "positive_ion_center_altitude_msl_m": f"{float(capture_meta.get('altitude_msl_at_z0_m', ALTITUDE_AT_Z0_M)) + center_z:.17g}",
                "positive_ion_drift_z_m": f"{center_z - initial_center_z:.17g}",
                "density_ratio_at_positive_ion_center": f"{density_at_center:.17g}",
                "positive_ion_mobility_at_center_m2_per_vs": f"{mu_pos_at_center:.17g}",
                "positive_ion_peak_drift_speed_m_per_s": f"{float(np.max(mu_pos_z[:, None] * np.sqrt(er_v_m * er_v_m + ez_v_m * ez_v_m))):.17g}",
                "max_sigma_S_per_m": f"{float(np.max(sigma)):.17g}",
                "mean_abs_E_kVpm": f"{float(np.mean(abs_e_kvpm_frame)):.17g}",
                "max_abs_E_kVpm": f"{float(np.max(abs_e_kvpm_frame)):.17g}",
            }
        )

    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    render_map = {
        "fps": 24,
        "segments": {
            "late_handoff_1ms": {
                "title": f"{handoff_time_s * 1e6:.3g} us to {args.final_time_s * 1e3:.3g} ms",
                "frames": [
                    {
                        "frame_index": i,
                        "target_time_s": float(t),
                        "capture_index": i,
                        "step": -1,
                        "captured_time_s": float(t),
                    }
                    for i, t in enumerate(target_times)
                ],
                "output": "profiled_rrea_handoff_to_1ms.mp4",
            }
        },
        "combined_output": "profiled_rrea_post_avalanche_1ms_24fps.mp4",
    }
    capture_meta_out = dict(capture_meta)
    capture_meta_out.update(
        {
            "format": "gourbin_post_avalanche_fluid_continuation_npz_v1",
            "arrays_per_frame": [
                "n_energetic_e_ge_threshold_m3",
                "n_positive_ion_m3",
                "abs_E_kVpm",
            ],
            "continuation_input_kind": capture_meta.get("handoff_source", "unknown"),
            "ion_mobility_model": args.ion_mobility_model,
            "cxx_handoff_mobility_model_effective": capture_meta.get(
                "cxx_low_energy_mobility_model_effective", "absolute"
            ),
            "positive_ion_reduced_mobility_stp_m2_per_vs": args.positive_ion_reduced_mobility_stp_m2_per_vs,
            "negative_ion_reduced_mobility_stp_m2_per_vs": args.negative_ion_reduced_mobility_stp_m2_per_vs,
            "density_ratio_floor": args.density_ratio_floor,
            "density_profile_path": str(args.density_profile),
            "density_profile_sha256": density_profile.sha256,
            "handoff_time_s": handoff_time_s,
            "final_time_s": args.final_time_s,
            "initial_positive_ion_count": initial_pos_count,
            "initial_positive_ion_center_z_m": initial_center_z,
        }
    )
    frame_meta_out = build_frame_metadata(target_times, capture_meta_out)
    compact_archive = out / "profiled_video_frames_compact.npz"
    np.savez_compressed(
        compact_archive,
        frames=output_frames,
        frame_metadata=json.dumps(frame_meta_out),
        capture_metadata=json.dumps(capture_meta_out),
        render_map=json.dumps(render_map),
    )
    write_moments_csv(out / "fluid_continuation_moments.csv", moments)
    summary = {
        "status": "completed",
        "input_video_capture_dir": None if args.video_capture_dir is None else str(args.video_capture_dir),
        "handoff_state_dir": None if args.handoff_state_dir is None else str(args.handoff_state_dir),
        "handoff_source": capture_meta.get("handoff_source", "unknown"),
        "output_dir": str(out),
        "handoff_capture_index": args.handoff_capture_index,
        "handoff_time_s": handoff_time_s,
        "final_time_s": args.final_time_s,
        "frames": args.frames,
        "ion_mobility_model": args.ion_mobility_model,
        "density_profile_path": str(args.density_profile),
        "density_profile_sha256": density_profile.sha256,
        "positive_ion_reduced_mobility_stp_m2_per_vs": args.positive_ion_reduced_mobility_stp_m2_per_vs,
        "negative_ion_reduced_mobility_stp_m2_per_vs": args.negative_ion_reduced_mobility_stp_m2_per_vs,
        "density_ratio_floor": args.density_ratio_floor,
        "cxx_handoff_mobility_model_effective": capture_meta_out[
            "cxx_handoff_mobility_model_effective"
        ],
        "initial_positive_ion_count": initial_pos_count,
        "initial_positive_ion_center_z_m": initial_center_z,
        "final_positive_ion_count": total_count(n_pos, volumes),
        "final_positive_ion_center_z_m": center_of_charge_z(n_pos, volumes, z_centers),
        "final_positive_ion_drift_z_m": center_of_charge_z(n_pos, volumes, z_centers)
        - initial_center_z,
        "max_positive_ion_mobility_m2_per_vs": float(np.max(mu_pos_z)),
        "max_negative_ion_mobility_m2_per_vs": float(np.max(mu_neg_z)),
        "max_positive_ion_speed_m_per_s": float(np.max(mu_pos_z[:, None] * np.sqrt(er_v_m * er_v_m + ez_v_m * ez_v_m))),
        "compact_archive": str(compact_archive),
        "moments_csv": str(out / "fluid_continuation_moments.csv"),
    }
    write_json(out / "fluid_continuation_summary.json", summary)
    print(json.dumps(summary, indent=2, sort_keys=True))
    return summary


def self_test() -> None:
    density = np.array([0.25], dtype=float)
    scaled = ion_mobility_by_z(
        model="reduced_stp_density_scaled",
        absolute_mobility=2.0e-4,
        reduced_stp_mobility=1.4e-4,
        density_ratio_z=density,
        density_ratio_floor=0.05,
    )
    assert abs(float(scaled[0]) - 5.6e-4) < 1.0e-15

    nz = 401
    nr = 1
    z_min = 0.0
    z_max = 10.0
    dz = (z_max - z_min) / nz
    z = z_min + (np.arange(nz) + 0.5) * dz
    density_field = np.exp(-0.5 * ((z[:, None] - 5.0) / 0.25) ** 2) * np.ones((1, nr))
    velocity = np.full((nz, nr), 20.0)
    volumes = np.ones_like(density_field) * dz
    center0 = center_of_charge_z(density_field, volumes, z)
    dt_total = 0.05
    current = density_field.copy()
    for _ in range(20):
        current = advect_z_outflow(current, velocity, dz, dt_total / 20)
    center1 = center_of_charge_z(current, volumes, z)
    expected = velocity[0, 0] * dt_total
    if abs((center1 - center0) - expected) > dz:
        raise AssertionError(
            f"uniform drift failed: got {center1 - center0}, expected {expected}, dz={dz}"
        )
    with tempfile.TemporaryDirectory() as tmp:
        handoff = Path(tmp)
        nr = 3
        nz = 2
        arrays = [
            "ne_low_m3",
            "n_positive_ion_m3",
            "n_negative_ion_m3",
            "rho_fluid_C_m3",
            "sigma_S_m",
            "tau_m_s",
            "Er_V_m",
            "Ez_V_m",
            "phi_V",
        ]
        metadata = {
            "format": "gourbin_full_amrex_fluid_continuation_state_v1",
            "handoff_source": "full_amrex_state",
            "array_order": "z_major_r_minor",
            "arrays": arrays,
            "real_size_bytes": 8,
            "nr": nr,
            "nz": nz,
            "r_min_m": 0.0,
            "r_max_m": 3.0,
            "z_min_m": 0.0,
            "z_max_m": 2.0,
            "altitude_msl_at_z0_m": ALTITUDE_AT_Z0_M,
            "time_s": 1.0e-6,
        }
        (handoff / "fluid_continuation_state.json").write_text(
            json.dumps(metadata),
            encoding="utf-8",
        )
        payload = np.zeros((len(arrays), nz, nr), dtype="<f8")
        payload[1, :, :] = 2.0
        payload[6, :, :] = 10.0
        payload[7, :, :] = -20.0
        payload.tofile(handoff / "fluid_continuation_state.bin")
        fields, loaded_meta = load_full_handoff_state(handoff)
        assert loaded_meta["handoff_source"] == "full_amrex_state"
        assert fields["n_positive_ion_m3"].shape == (nz, nr)
        assert float(fields["Er_V_m"][0, 0]) == 10.0

    radial_density = np.zeros((5, 5), dtype=float)
    radial_density[2, 2] = 1.0
    r_edges = np.linspace(0.0, 5.0, 6)
    z_edges = np.linspace(0.0, 5.0, 6)
    radial_velocity = np.full_like(radial_density, 0.2)
    vertical_velocity = np.zeros_like(radial_density)
    advected = advect_rz_outflow(
        radial_density,
        radial_velocity,
        vertical_velocity,
        r_edges,
        z_edges,
        0.5,
    )
    if not np.isfinite(advected).all() or float(np.sum(advected)) <= 0.0:
        raise AssertionError("RZ advection produced invalid density")
    print("post-avalanche continuation self-test passed")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--handoff-state-dir", type=Path)
    parser.add_argument("--video-capture-dir", type=Path)
    parser.add_argument("--allow-video-derived-handoff", action="store_true")
    parser.add_argument("--output-dir", type=Path, default=Path("runs_gourbin_2024/post_avalanche_fluid_continuation"))
    parser.add_argument("--density-profile", type=Path, default=DEFAULT_DENSITY_PROFILE)
    parser.add_argument("--handoff-capture-index", type=int, default=-1)
    parser.add_argument("--handoff-time-s", type=float)
    parser.add_argument("--final-time-s", type=float, default=1.0e-3)
    parser.add_argument("--frames", type=int, default=240)
    parser.add_argument("--time-spacing", choices=["log", "linear"], default="log")
    parser.add_argument("--field-mode", choices=["frozen", "conductivity_cloud"], default="conductivity_cloud")
    parser.add_argument("--ion-mobility-model", choices=["absolute", "reduced_stp_density_scaled"], default="reduced_stp_density_scaled")
    parser.add_argument("--positive-ion-mobility-m2-per-vs", type=float, default=2.0e-4)
    parser.add_argument("--negative-ion-mobility-m2-per-vs", type=float, default=2.0e-4)
    parser.add_argument("--positive-ion-reduced-mobility-stp-m2-per-vs", type=float, default=1.4e-4)
    parser.add_argument("--negative-ion-reduced-mobility-stp-m2-per-vs", type=float, default=1.9e-4)
    parser.add_argument("--density-ratio-floor", type=float, default=0.05)
    parser.add_argument("--electron-mobility-m2-per-vs", type=float, default=0.1)
    parser.add_argument("--attachment-frequency-s", type=float, default=0.0)
    parser.add_argument("--max-fluid-dt-s", type=float, default=1.0e-6)
    parser.add_argument("--cfl", type=float, default=0.5)
    args = parser.parse_args()
    if args.self_test:
        return args
    if args.handoff_state_dir is None and not args.allow_video_derived_handoff:
        raise SystemExit("--handoff-state-dir is required unless --self-test is used")
    if args.allow_video_derived_handoff and args.video_capture_dir is None:
        raise SystemExit("--video-capture-dir is required with --allow-video-derived-handoff")
    if args.frames <= 0:
        raise SystemExit("--frames must be positive")
    if args.final_time_s <= 0.0:
        raise SystemExit("--final-time-s must be positive")
    if args.max_fluid_dt_s <= 0.0 or args.cfl <= 0.0:
        raise SystemExit("--max-fluid-dt-s and --cfl must be positive")
    return args


def main() -> None:
    args = parse_args()
    if args.self_test:
        self_test()
    else:
        run_continuation(args)


if __name__ == "__main__":
    main()
