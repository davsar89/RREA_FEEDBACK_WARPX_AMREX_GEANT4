#!/usr/bin/env python3
"""Direct free-space EM field from recorded Maxwell Huygens data.

Physics: the Maxwell TM run records the SCATTERED tangential and normal fields
(Er, Ez, Btheta) on an inset closed surface every step
(`rrea_em_boundary.bin`). Love's equivalence replaces the interior by surface
sources on that closed surface S:

    J_s = n_hat x H,   M_s = -n_hat x E,   rho_s = eps0 n_hat . E

and the observer field is the retarded (Stratton-Chu / Jefimenko) surface
integral. For an ON-AXIS observer and m = 0 sources every ring has one retarded
time (R is constant on the ring) and only E_z survives:

  E_z(t) = sum over boundary rings of
      (1/4 pi eps0) 2 pi r_s dl (z_o - z_s)/R
          * ( [rho_s]/R^2 + [d_t rho_s]/(c R) )              (charge)
    - (1/4 pi) 2 pi r_s dl (r_s/R)
          * ( [M_theta]/R^2 + [d_t M_theta]/(c R) )          (magnetic)
    - (mu0/4 pi) 2 pi r_s dl [d_t H_theta]/R                 (side J_s = H_theta z_hat)

with [] at t_r = t - R/c (piecewise-linear interpolation and its slope).
The minus sign is (R_hat x M)_z = -(r_s/R) M_theta for an observer on the
axis. E samples are at the integer frame time; leapfrog Btheta samples are at
frame_time - dt/2 and are interpolated on that separate time axis. Radial J_s
rings on the top and bottom faces integrate to zero on axis by symmetry. The
ambient is static and absent from the scattered record.

With a nonzero --observer-offset-km the full vector Love-equivalence surface
integral is evaluated by azimuthal quadrature. No ground image, ionosphere or
instrument gain is applied. Exact-axis radiation from an axisymmetric source is
zero. The surviving E_z is longitudinal; on the axis E_r = B_theta = 0 and
there is no outward Poynting flux. The individual retarded-derivative 1/R
kernels below are therefore NOT, by themselves, a radio observable: for a
closed source they cancel in the far-zone on-axis limit. This script is an
on-axis Coulomb/induction and near-to-far consistency diagnostic. A radio
prediction requires an off-axis observer and the full transverse vector field.

Output CSV: time_s, ez_on_axis_total_v_per_m,
ez_undifferentiated_kernel_v_per_m (the undifferentiated 1/R^2 kernels), and
ez_retarded_derivative_kernel_v_per_m (all retarded time-derivative 1/R
kernels). The last two columns sum to the total; neither is labelled
"radiation" on the symmetry axis.

With --observer-offset-km, the output instead contains Cartesian E, B and
Poynting vectors plus the geometric plate-normal field and optional nominal
unit-gain EFCM fast/slow responses.
"""

from __future__ import annotations

import argparse
from bisect import bisect_right
import json
import math
import struct
import sys
from pathlib import Path

import numpy as np

from compute_rrea_radio_waveform import rc_highpass

EPS0 = 8.8541878128e-12
MU0 = 1.25663706212e-6
C = 299792458.0
MAGIC = 0x52454D42


def read_boundary(path: Path):
    raw = path.read_bytes()
    magic, version, nr, nz = struct.unpack_from("<4q", raw, 0)
    if magic != MAGIC or version not in (1, 2, 3):
        raise SystemExit(f"{path}: not a supported v1/v2/v3 EM boundary record")
    dr, dz, z_lo = struct.unpack_from("<3d", raw, 32)
    frame_len = 1 + 4 * (nr + 1) + 2 * nr + nz + 2 * (nz + 1)
    payload = memoryview(raw)[56:]
    n_frames = len(payload) // (frame_len * 8)
    frames = []
    for k in range(n_frames):
        frames.append(
            struct.unpack_from(f"<{frame_len}d", payload, k * frame_len * 8)
        )
    # A restarted capture may append overlapping times; keep the last record.
    by_time = {}
    for frame in frames:
        by_time[frame[0]] = frame
    ordered = [by_time[t] for t in sorted(by_time)]
    return version, nr, nz, dr, dz, z_lo, ordered, frame_len


def off_axis_fields(
    *,
    frames: list[tuple[float, ...]],
    nr: int,
    nz: int,
    dr: float,
    dz: float,
    z_lo: float,
    observer_r_m: float,
    observer_z_m: float,
    azimuth_samples: int,
    time_stride: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict[str, float]]:
    """Full vector Love-equivalence field at one off-axis observer.

    Surface geometry and retarded kernel coefficients are built once. The
    time loop then performs only piecewise-linear retarded interpolation and
    vector reductions. This deliberately transparent implementation is the
    reference against which a future FFT-convolution accelerator must agree.
    """
    if azimuth_samples < 8 or azimuth_samples % 2:
        raise ValueError("azimuth_samples must be an even integer >= 8")
    if time_stride < 1:
        raise ValueError("time_stride must be positive")
    data = np.asarray(frames, dtype=np.float64)
    times = data[:, 0]
    if times.size < 3:
        raise ValueError("at least three Huygens frames are required")
    dt = float(times[1] - times[0])
    z_hi = z_lo + nz * dz
    r_side = nr * dr
    if observer_r_m <= r_side and z_lo <= observer_z_m <= z_hi:
        raise ValueError("observer must lie outside the closed Huygens surface")

    off = _boundary_record_offsets(nr, nz)

    # kind, offset, r, z, dl, sign, basis.  rho multiplies the scalar normal
    # field; J uses raw Btheta (Htheta=Btheta/mu0); M uses tangential E.
    elements: list[tuple[str, int, float, float, float, float, str]] = []
    for i in range(nr + 1):
        r = i * dr
        w = dr * (0.5 if i in (0, nr) else 1.0)
        if r > 0.0:
            elements.extend((
                ("J", off["top_bt"] + i, r, z_hi, w, -1.0, "er"),
                ("J", off["bot_bt"] + i, r, z_lo, w, +1.0, "er"),
                ("M", off["top_er"] + i, r, z_hi, w, -1.0, "ephi"),
                ("M", off["bot_er"] + i, r, z_lo, w, +1.0, "ephi"),
            ))
    for i in range(nr):
        r = (i + 0.5) * dr
        elements.extend((
            ("rho", off["top_ez"] + i, r, z_hi, dr, +1.0, "none"),
            ("rho", off["bot_ez"] + i, r, z_lo, dr, -1.0, "none"),
        ))
    for j in range(nz):
        z = z_lo + (j + 0.5) * dz
        elements.append(("rho", off["side_er"] + j, r_side, z, dz, +1.0, "none"))
    for j in range(nz + 1):
        z = z_lo + j * dz
        w = dz * (0.5 if j in (0, nz) else 1.0)
        elements.extend((
            ("M", off["side_ez"] + j, r_side, z, w, +1.0, "ephi"),
            ("J", off["side_bt"] + j, r_side, z, w, +1.0, "ez"),
        ))

    phi = 2.0 * np.pi * np.arange(azimuth_samples) / azimuth_samples
    cos_phi = np.cos(phi)
    sin_phi = np.sin(phi)
    er_basis = np.column_stack((cos_phi, sin_phi, np.zeros_like(phi)))
    ephi_basis = np.column_stack((-sin_phi, cos_phi, np.zeros_like(phi)))
    ez_basis = np.tile(np.array((0.0, 0.0, 1.0)), (azimuth_samples, 1))
    observer = np.array((observer_r_m, 0.0, observer_z_m))

    offsets: list[np.ndarray] = []
    is_b: list[np.ndarray] = []
    delays: list[np.ndarray] = []
    e_value: list[np.ndarray] = []
    e_derivative: list[np.ndarray] = []
    b_value: list[np.ndarray] = []
    b_derivative: list[np.ndarray] = []
    for kind, offset, r, z, dl, sign, basis_name in elements:
        source = np.column_stack((r * cos_phi, r * sin_phi, np.full_like(phi, z)))
        displacement = observer - source
        distance = np.linalg.norm(displacement, axis=1)
        rhat = displacement / distance[:, None]
        area_over_4pi = r * dl / (2.0 * azimuth_samples)
        ev = np.zeros_like(rhat)
        ed = np.zeros_like(rhat)
        bv = np.zeros_like(rhat)
        bd = np.zeros_like(rhat)
        if kind == "rho":
            ev = area_over_4pi * sign * rhat / (EPS0 * distance[:, None] ** 2)
            ed = area_over_4pi * sign * rhat / (EPS0 * C * distance[:, None])
        else:
            basis = {"er": er_basis, "ephi": ephi_basis, "ez": ez_basis}[basis_name]
            if kind == "J":
                cross = np.cross(basis, rhat)
                ed = -area_over_4pi * sign * basis / distance[:, None]
                bv = area_over_4pi * sign * cross / distance[:, None] ** 2
                bd = area_over_4pi * sign * cross / (C * distance[:, None])
            else:
                cross = np.cross(rhat, basis)
                ev = area_over_4pi * sign * cross / distance[:, None] ** 2
                ed = area_over_4pi * sign * cross / (C * distance[:, None])
                bd = -area_over_4pi * sign * basis / (C * C * distance[:, None])
        offsets.append(np.full(azimuth_samples, offset, dtype=np.int64))
        is_b.append(np.full(azimuth_samples, kind == "J", dtype=bool))
        delays.append(distance / C)
        e_value.append(ev)
        e_derivative.append(ed)
        b_value.append(bv)
        b_derivative.append(bd)

    offsets_a = np.concatenate(offsets)
    is_b_a = np.concatenate(is_b)
    delays_a = np.concatenate(delays)
    ev_a = np.concatenate(e_value)
    ed_a = np.concatenate(e_derivative)
    bv_a = np.concatenate(b_value)
    bd_a = np.concatenate(b_derivative)
    sample_t0 = np.where(is_b_a, times[0] - 0.5 * dt, times[0])
    sample_t1 = np.where(is_b_a, times[-1] - 0.5 * dt, times[-1])
    observer_start = times[0] + float(np.min(delays_a))
    observer_end = float(np.min(sample_t1 + delays_a))
    out_times = np.arange(
        observer_start, observer_end + 0.25 * dt * time_stride,
        dt * time_stride, dtype=np.float64)
    e_out = np.zeros((out_times.size, 3), dtype=np.float64)
    b_out = np.zeros_like(e_out)
    for out_index, observer_time in enumerate(out_times):
        x = (observer_time - delays_a - sample_t0) / dt
        valid = (x >= 0.0) & (x <= data.shape[0] - 1)
        k = np.clip(np.floor(x).astype(np.int64), 0, data.shape[0] - 2)
        fraction = np.clip(x - k, 0.0, 1.0)
        v0 = data[k, offsets_a]
        v1 = data[k + 1, offsets_a]
        value = np.where(valid, v0 + fraction * (v1 - v0), 0.0)
        derivative = np.where(valid, (v1 - v0) / dt, 0.0)
        e_out[out_index] = np.sum(ev_a * value[:, None] + ed_a * derivative[:, None], axis=0)
        b_out[out_index] = np.sum(bv_a * value[:, None] + bd_a * derivative[:, None], axis=0)
    metadata = {
        "dt_source_s": dt,
        "dt_observer_s": dt * time_stride,
        "azimuth_samples": float(azimuth_samples),
        "surface_element_count": float(len(elements)),
        "quadrature_node_count": float(offsets_a.size),
        "surface_to_observer_delay_min_s": float(np.min(delays_a)),
        "surface_to_observer_delay_max_s": float(np.max(delays_a)),
    }
    return out_times, e_out, b_out, metadata


def _boundary_record_offsets(nr: int, nz: int) -> dict[str, int]:
    """Element offsets of one frame, as AppendMaxwellBoundaryRecord writes it.

    One owner for the on-disk layout the C++ writer defines: two readers
    drifting apart would be a silent misread, not an error.  Element 0 is
    time_s, so the first face starts at 1, and each entry below is the block
    SIZE that advances the cursor to the next face.
    """
    blocks = (("top_er", nr + 1), ("top_ez", nr), ("top_bt", nr + 1),
              ("bot_er", nr + 1), ("bot_ez", nr), ("bot_bt", nr + 1),
              ("side_er", nz), ("side_ez", nz + 1), ("side_bt", nz + 1))
    offsets, cursor = {}, 1
    for name, size in blocks:
        offsets[name] = cursor
        cursor += size
    return offsets


def on_axis_longitudinal_fields(
    *,
    frames,
    times,
    bt_times,
    nr: int,
    nz: int,
    dr: float,
    dz: float,
    z_lo: float,
    observer_z_m: float,
    dt: float,
):
    """Exact-axis longitudinal E_z(t) from the closed inset Huygens surface.

    Love-equivalence sources per face ring, specialized to the axis: surface
    charge rho_s = eps0 n.E (top/bottom Ez with n = +/-z, side Er with n = +r)
    contributes the undifferentiated Coulomb kernel
    rho_s (z-z_s)/(4 pi eps0 R^3) plus the retarded-derivative kernel
    (drho/dt) (z-z_s)/(4 pi eps0 c R^2); magnetic surface current
    M_s = -n x E (top: -Er theta_hat, bottom: +Er theta_hat, side Ez:
    +Ez theta_hat) enters through (R_hat x theta_hat)_z = -r_s/R with the
    same 1/R^2 + (d/dt)/(c R) split; the side electric current
    J_s = r_hat x H = H_theta z_hat contributes only the radiation term
    -mu0 (dJ_s/dt)/(4 pi R); radial J_s rings on the z faces cancel on the
    axis by symmetry.  Ring weights are trapezoid for node-centred samples
    (endpoints half) and full intervals for midpoint samples; the i = 0 ring
    has zero area and is skipped.  Retarded times interpolate linearly
    inside a sample interval, are zero before the record (the fields ARE
    zero before the run), and post-record extrapolation is FORBIDDEN: the
    observer series ends at the last time every ring's retarded time is
    still inside its own E or B record (B lives on its own half-step axis,
    bt_times).

    Exact-axis m = 0 radiation is identically zero, so this is the
    longitudinal field-change observable, NOT a radio waveform
    (off_axis_fields is).  Returns (observer_times, rows, meta): rows of
    (t, ez_total, ez_undifferentiated, ez_retarded_derivative), meta with
    the surface-to-observer delay range.
    """
    z_hi = z_lo + nz * dz
    r_side = nr * dr
    z_obs = observer_z_m

    off = _boundary_record_offsets(nr, nz)

    # Per-ring source list: (face, offset, r_s, z_s, dl). Ring radii: Er/Bt
    # samples sit at r=i*dr (the i=0 ring has zero area and is skipped), while
    # Ez sits at (i+1/2)dr. Node-centred sets include both endpoints and use
    # trapezoid weights; midpoint sets use the full interval.
    rings = []
    for i in range(nr + 1):
        r_s = i * dr
        w = dr * (0.5 if i in (0, nr) else 1.0)
        if r_s > 0.0:
            rings.append(("top_bt", off["top_bt"] + i, r_s, z_hi, w))
            rings.append(("bot_bt", off["bot_bt"] + i, r_s, z_lo, w))
            rings.append(("top_er", off["top_er"] + i, r_s, z_hi, w))
            rings.append(("bot_er", off["bot_er"] + i, r_s, z_lo, w))
    for i in range(nr):
        r_s = (i + 0.5) * dr
        rings.append(("top_ez", off["top_ez"] + i, r_s, z_hi, dr))
        rings.append(("bot_ez", off["bot_ez"] + i, r_s, z_lo, dr))
    for j in range(nz):
        rings.append(
            ("side_er", off["side_er"] + j, r_side, z_lo + (j + 0.5) * dz, dz)
        )
    for j in range(nz + 1):
        w = dz * (0.5 if j in (0, nz) else 1.0)
        rings.append(("side_ez", off["side_ez"] + j, r_side, z_lo + j * dz, w))
        rings.append(("side_bt", off["side_bt"] + j, r_side, z_lo + j * dz, w))

    ring_distances = [
        math.hypot(r_s, z_obs - z_s) for _, _, r_s, z_s, _ in rings
    ]
    delay_min_s = min(ring_distances) / C
    delay_max_s = max(ring_distances) / C

    # The source record is known to be zero before its first sample, so the
    # observer series may begin at the simulation clock origin. After the
    # record, however, no continuation is known. Stop at the latest observer
    # time for which EVERY ring's retarded time remains inside its own E or B
    # sample interval. B is half a step earlier than E.
    observer_supported_end_s = min(
        (bt_times[-1] if face.endswith("_bt") else times[-1])
        + r_geo / C
        for (face, _, _, _, _), r_geo in zip(rings, ring_distances)
    )
    observer_step_count = int(
        math.floor((observer_supported_end_s - times[0]) / dt + 1.0e-12)
    )
    observer_times = [times[0] + k * dt for k in range(observer_step_count + 1)]

    def value(kind_offset, k):
        return frames[k][kind_offset]

    def retarded(kind_offset, t_r, sample_times):
        # Linear interpolation; zero before the record starts (fields ARE zero
        # before the run). Never extrapolate after the record: doing so invents
        # a boundary source and can create an artificial pulse tail.
        if t_r < sample_times[0]:
            return 0.0, 0.0
        end_tolerance = 64.0 * sys.float_info.epsilon * max(
            abs(sample_times[-1]), dt
        )
        if t_r > sample_times[-1] + end_tolerance:
            raise RuntimeError(
                "observer time requires post-record boundary-field extrapolation"
            )
        if t_r >= sample_times[-1]:
            k = len(sample_times) - 2
            t_r = sample_times[-1]
        else:
            k = max(bisect_right(sample_times, t_r) - 1, 0)
        f0 = value(kind_offset, k)
        f1 = value(kind_offset, k + 1)
        interval = sample_times[k + 1] - sample_times[k]
        w = (t_r - sample_times[k]) / interval
        val = f0 + w * (f1 - f0)
        ddt = (f1 - f0) / interval
        return val, ddt

    out_rows = []
    for t in observer_times:
        ez_total = 0.0
        ez_derivative = 0.0
        for (face, off, r_s, z_s, dl), r_geo in zip(rings, ring_distances):
            t_r = t - r_geo / C
            ring = 2.0 * math.pi * r_s * dl / (4.0 * math.pi)
            sample_times = bt_times if face.endswith("_bt") else times
            val, ddt = retarded(off, t_r, sample_times)
            if face == "side_er" or (
                face.endswith("_ez") and face.startswith(("top", "bot"))
            ):
                # rho_s = eps0 (n_hat . E): +-Ez on the z faces (n_hat =
                # +-z_hat), Er on the side face (n_hat = +r_hat).
                sign = -1.0 if face.startswith("bot") else 1.0
                rho_s = sign * EPS0 * val
                drho = sign * EPS0 * ddt
                geom = (z_obs - z_s) / r_geo
                undifferentiated = (
                    ring / EPS0 * geom * rho_s / (r_geo * r_geo)
                )
                derivative = ring / EPS0 * geom * drho / (C * r_geo)
                ez_total += undifferentiated + derivative
                ez_derivative += derivative
            elif face.endswith("_er"):
                # M_theta on the z faces: M_s = -n_hat x E ->
                # top: -Er theta_hat; bottom: +Er theta_hat.
                sign = -1.0 if face.startswith("top") else 1.0
                m_theta = sign * val
                dm = sign * ddt
                # E_M = -curl int(M/4piR) = R_hat x M terms; on axis
                # (R_hat x theta_hat)_z = -r_s/R.
                geom = -r_s / r_geo
                undifferentiated = ring * geom * m_theta / (r_geo * r_geo)
                derivative = ring * geom * dm / (C * r_geo)
                ez_total += undifferentiated + derivative
                ez_derivative += derivative
            elif face == "side_ez":
                # M_s = -r_hat x (Ez z_hat) = +Ez theta_hat on the side.
                geom = -r_s / r_geo
                undifferentiated = ring * geom * val / (r_geo * r_geo)
                derivative = ring * geom * ddt / (C * r_geo)
                ez_total += undifferentiated + derivative
                ez_derivative += derivative
            elif face == "side_bt":
                # J_s = r_hat x H = H_theta z_hat -> -mu0 d_t J_s / R term.
                h_dot = ddt / MU0
                derivative = -MU0 * ring * h_dot / r_geo
                ez_total += derivative
                ez_derivative += derivative
            elif face.endswith("_bt"):
                # Radial J_s rings on the z faces cancel on axis.
                continue
        out_rows.append((t, ez_total, ez_total - ez_derivative, ez_derivative))

    return observer_times, out_rows, {
        "surface_to_observer_delay_min_s": delay_min_s,
        "surface_to_observer_delay_max_s": delay_max_s,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("capture_dir", type=Path)
    parser.add_argument(
        "--observer-altitude-km",
        type=float,
        default=20.0,
        help="observer altitude MSL (ER-2 default)",
    )
    parser.add_argument(
        "--z0-altitude-msl-km",
        type=float,
        default=None,
        help=(
            "altitude of domain z=0; default from the capture's run json "
            "when present"
        ),
    )
    parser.add_argument(
        "--observer-offset-km", type=float, default=0.0,
        help="horizontal observer offset; nonzero selects full off-axis vector fields",
    )
    parser.add_argument("--azimuth-samples", type=int, default=256)
    parser.add_argument("--time-stride", type=int, default=1)
    parser.add_argument("--convergence-check", action="store_true")
    parser.add_argument(
        "--efcm-nominal", action="store_true",
        help="append unit-gain nominal 100 us / 150 ms EFCM high-pass channels",
    )
    parser.add_argument(
        "--plate-azimuth-deg", type=float, default=0.0,
        help="horizontal plate-normal azimuth from the source-observer plane",
    )
    parser.add_argument("--out", type=Path, default=None)
    args = parser.parse_args()

    z0_msl_km = args.z0_altitude_msl_km
    if z0_msl_km is None:
        for candidate in sorted(args.capture_dir.glob("*.json")):
            try:
                run_meta = json.loads(candidate.read_text(encoding="utf-8"))
            except (OSError, json.JSONDecodeError):
                continue
            value = run_meta.get("profile_altitude_msl_at_z0_m")
            if value is None and isinstance(run_meta.get("resolved"), dict):
                value = run_meta["resolved"].get("profile_altitude_msl_at_z0_m")
            if value is not None:
                z0_msl_km = float(value) / 1000.0
                break
    if z0_msl_km is None:
        raise SystemExit(
            "z0 altitude not found in capture json; pass --z0-altitude-msl-km"
        )

    version, nr, nz, dr, dz, z_lo, frames, _ = read_boundary(
        args.capture_dir / "rrea_em_boundary.bin"
    )
    times = [frame[0] for frame in frames]
    if len(times) < 3:
        raise SystemExit("fewer than 3 boundary frames; nothing to integrate")
    dt = times[1] - times[0]
    if not (math.isfinite(dt) and dt > 0.0):
        raise SystemExit("boundary record times must be finite and increasing")
    time_step_tolerance = 1.0e-9 * dt
    if any(
        not math.isfinite(t1)
        or not math.isfinite(t0)
        or abs((t1 - t0) - dt) > time_step_tolerance
        for t0, t1 in zip(times, times[1:])
    ):
        raise SystemExit(
            "boundary record must have one uniform time step for retarded "
            "interpolation"
        )

    bt_times = [time - 0.5 * dt for time in times]
    z_hi = z_lo + nz * dz
    z_obs = (args.observer_altitude_km - z0_msl_km) * 1000.0
    r_side = nr * dr
    r_obs = abs(args.observer_offset_km) * 1000.0
    if r_obs <= r_side and z_lo <= z_obs <= z_hi:
        raise SystemExit(
            "the observer lies inside the closed Huygens surface; "
            "the exterior Love-equivalence integral used here is not valid"
        )

    print(
        f"record v{version}; mesh {nr}x{nz} dr={dr} dz={dz}; "
        f"observer at z={z_obs:.0f} m "
        f"domain-frame ({args.observer_altitude_km} km MSL, z0 at "
        f"{z0_msl_km} km); {len(times)} frames dt={dt:.3e}s"
    )
    if version < 3:
        print(
            "warning: v1/v2 records were taken ON the absorbing boundary, "
            "where Silver-Mueller slaves Btheta to the tangential E; the "
            "waveform inherits the absorber error. v3 records an inset "
            "Huygens surface.",
            file=sys.stderr,
        )

    if r_obs > 0.0:
        try:
            out_times, e_vec, b_vec, off_axis_meta = off_axis_fields(
                frames=frames, nr=nr, nz=nz, dr=dr, dz=dz, z_lo=z_lo,
                observer_r_m=r_obs, observer_z_m=z_obs,
                azimuth_samples=args.azimuth_samples,
                time_stride=args.time_stride,
            )
        except ValueError as exc:
            raise SystemExit(str(exc)) from exc
        quadrature_error = None
        if args.convergence_check:
            coarse_n = max(8, args.azimuth_samples // 2)
            coarse_t, coarse_e, _coarse_b, _ = off_axis_fields(
                frames=frames, nr=nr, nz=nz, dr=dr, dz=dz, z_lo=z_lo,
                observer_r_m=r_obs, observer_z_m=z_obs,
                azimuth_samples=coarse_n, time_stride=args.time_stride,
            )
            if coarse_t.shape != out_times.shape or not np.allclose(coarse_t, out_times):
                raise SystemExit("azimuth convergence timelines differ")
            scale = max(float(np.max(np.linalg.norm(e_vec, axis=1))), 1.0e-300)
            quadrature_error = float(
                np.max(np.linalg.norm(e_vec - coarse_e, axis=1)) / scale)
        poynting = np.cross(e_vec, b_vec) / MU0
        plate_angle = math.radians(args.plate_azimuth_deg)
        plate_field = (
            math.cos(plate_angle) * e_vec[:, 0]
            + math.sin(plate_angle) * e_vec[:, 1]
        )
        dt_observer = float(out_times[1] - out_times[0]) if out_times.size > 1 else 0.0
        if args.efcm_nominal and dt_observer > 0.0:
            efcm_fast = rc_highpass(plate_field, 100.0e-6, dt_observer)
            efcm_slow = rc_highpass(plate_field, 150.0e-3, dt_observer)
        else:
            efcm_fast = np.full_like(plate_field, np.nan)
            efcm_slow = np.full_like(plate_field, np.nan)
        out_path = args.out or (args.capture_dir / "rrea_em_off_axis.csv")
        matrix = np.column_stack((
            out_times, e_vec, b_vec, poynting,
            plate_field, efcm_fast, efcm_slow))
        np.savetxt(
            out_path, matrix, delimiter=",", comments="",
            header=("time_s,ex_v_per_m,ey_v_per_m,ez_v_per_m,"
                    "bx_T,by_T,bz_T,sx_w_per_m2,sy_w_per_m2,sz_w_per_m2,"
                    "plate_normal_e_v_per_m,efcm_fast_nominal_v_per_m,"
                    "efcm_slow_nominal_v_per_m"),
        )
        # First-order Silver-Mueller absorption is imperfect; the native smoke
        # measures the residual, and late-time waveform content carries it.
        absorber_note = (
            "first-order open-boundary absorber; late-time content may carry "
            "residual reflection")
        print(f"scope: {absorber_note}", file=sys.stderr)
        metadata_path = out_path.with_name(out_path.stem + "_metadata.json")
        metadata_path.write_text(json.dumps({
            "format": "rrea_em_off_axis_vector_v1",
            "observer_r_m": r_obs,
            "observer_z_domain_m": z_obs,
            "observer_altitude_msl_m": args.observer_altitude_km * 1000.0,
            "free_space_direct_field": True,
            "ground_reflection": False,
            "ionosphere": False,
            "instrument_calibration": "none",
            "absorber_residual_note": absorber_note,
            "nominal_efcm_enabled": args.efcm_nominal,
            "plate_azimuth_deg": args.plate_azimuth_deg,
            "azimuth_convergence_relative_e_error": quadrature_error,
            **off_axis_meta,
        }, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        print(f"wrote {out_path} and {metadata_path} ({len(out_times)} samples)")
        return 0

    observer_times, out_rows, on_axis_meta = on_axis_longitudinal_fields(
        frames=frames, times=times, bt_times=bt_times,
        nr=nr, nz=nz, dr=dr, dz=dz, z_lo=z_lo,
        observer_z_m=z_obs, dt=dt,
    )
    delay_min_s = on_axis_meta["surface_to_observer_delay_min_s"]
    delay_max_s = on_axis_meta["surface_to_observer_delay_max_s"]

    print(
        "SCOPE: this is the on-axis LONGITUDINAL field (what an overhead "
        "field mill / nadir field-change meter sees). Propagating m=0 "
        "radiation on the symmetry axis is identically zero, so this is NOT "
        "a radio waveform; that needs an off-axis vector integral.",
        file=sys.stderr,
    )
    print(
        f"surface-to-observer delay range {delay_min_s:.3e}.."
        f"{delay_max_s:.3e}s; fully supported observer interval "
        f"{observer_times[0]:.3e}..{observer_times[-1]:.3e}s"
    )

    out_path = args.out or (
        args.capture_dir / "rrea_em_on_axis_longitudinal.csv"
    )
    with out_path.open("w", encoding="utf-8", newline="") as handle:
        handle.write(
            "time_s,ez_on_axis_total_v_per_m,"
            "ez_undifferentiated_kernel_v_per_m,"
            "ez_retarded_derivative_kernel_v_per_m\n"
        )
        for t, total, undifferentiated, derivative in out_rows:
            handle.write(
                f"{t:.9e},{total:.9e},{undifferentiated:.9e},"
                f"{derivative:.9e}\n"
            )

    metadata_path = out_path.with_name(out_path.stem + "_metadata.json")
    metadata_path.write_text(
        json.dumps(
            {
                "format": "rrea_em_on_axis_longitudinal_v1",
                "observer_geometry": "exact_axis",
                "field_split": "scattered_only_static_ambient_omitted",
                "propagating_radio_observable": False,
                "interpretation": (
                    "longitudinal Coulomb/induction and closed-surface "
                    "consistency diagnostic; exact-axis m=0 radiation is zero"
                ),
                "source_time_min_s": times[0],
                "source_time_max_e_s": times[-1],
                "source_time_max_b_s": bt_times[-1],
                "observer_time_min_s": observer_times[0],
                "observer_time_supported_max_s": observer_times[-1],
                "surface_to_observer_delay_min_s": delay_min_s,
                "surface_to_observer_delay_max_s": delay_max_s,
                "post_record_extrapolation": "forbidden",
            },
            indent=2,
            sort_keys=True,
        )
        + "\n",
        encoding="utf-8",
    )

    peak = max((abs(v) for _, v, _, _ in out_rows), default=0.0)
    print(
        f"wrote {out_path} and {metadata_path} "
        f"({len(out_rows)} samples, peak |Ez| {peak:.3e} V/m)"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
