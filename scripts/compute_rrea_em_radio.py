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
closed source they cancel in the far-zone on-axis limit. The on-axis mode is
therefore a Coulomb/induction and near-to-far consistency diagnostic; the
radio prediction is the off-axis mode (--observer-offset-km) below.

Output CSV: time_s, ez_on_axis_total_v_per_m,
ez_undifferentiated_kernel_v_per_m (the undifferentiated 1/R^2 kernels), and
ez_retarded_derivative_kernel_v_per_m (all retarded time-derivative 1/R
kernels). The last two columns sum to the total; neither is labelled
"radiation" on the symmetry axis.

With --observer-offset-km, the output instead contains the in-plane E_x and
E_z and B_y. Other components vanish by symmetry.
"""

from __future__ import annotations

import argparse
import json
import math
import struct
import sys
import time
from pathlib import Path

import numpy as np

from compute_rrea_optical_emissions import capture_altitude_z0_m
from rrea_cloud_scattering import OBSERVER_ALTITUDE_M_MSL
from rrea_run_support import C, EPS0

# The standard observers, (altitude MSL, horizontal offset) in m: the 100 km
# ground receiver, the ER-2 aircraft 5 km off the axis, and nadir. The
# launcher reduces these and the multiband figure reads them.
OBSERVERS = {"ground": (0.0, 100.0e3), "aircraft": (OBSERVER_ALTITUDE_M_MSL, 5.0e3),
             "nadir": (OBSERVER_ALTITUDE_M_MSL, 0.0)}

MAGIC = 0x52454D42
VERSION = 4


def read_boundary_header(path: Path):
    """(nr, nz, dr, dz, z_lo) from the 56-byte record header."""
    with path.open("rb") as handle:
        header = handle.read(56)
    if len(header) != 56:
        raise SystemExit(f"{path}: incomplete EM boundary header")
    magic, version, nr, nz = struct.unpack_from("<4q", header, 0)
    if magic != MAGIC:
        raise SystemExit(f"{path}: not an EM boundary record")
    if version != VERSION:
        raise SystemExit(
            f"{path}: unsupported EM boundary record version {version}; expected {VERSION}"
        )
    return (nr, nz, *struct.unpack_from("<3d", header, 32))


def resolved_max_hz(mesh, dt_s: float, azimuth_samples: int) -> float:
    """Highest frequency the reconstructed fields resolve: the smallest of the
    Yee limits per axis, accumulated phase error k^3 h^2 (1 - s^2) L / 24
    <= 0.1 rad across the grid (spacing h, path L = n h, s = c dt / h), and
    the azimuthal trapezoid limit k r_side < N, above which the quadrature of
    exp(i k r cos phi) aliases.  Above it the waveform is numerical.
    mesh = (nr, nz, dr, dz) of the surface record."""
    nr, nz, dr, dz = mesh
    f_yee = min(
        C / (2.0 * math.pi)
        * (2.4 / (n * h**3 * (1.0 - (C * dt_s / h) ** 2))) ** (1.0 / 3.0)
        for n, h in ((nr, dr), (nz, dz)))
    return min(f_yee, azimuth_samples * C / (2.0 * math.pi * nr * dr))


def surface_charge_weights(nr, nz, dr, dz, z_lo):
    """Gauss law Q = eps0 integral E.n dA [C] on the recorded scattered field."""
    weights = np.zeros(_boundary_record_offsets(nr, nz)["side_bt"] + nz + 1)
    normal = {"top_ez": 1, "bot_ez": -1, "side_er": 1}
    for face, offset, r, _, dl in _surface_rings(nr, nz, dr, dz, z_lo):
        weights[offset] = EPS0 * normal.get(face, 0) * 2 * np.pi * r * dl
    return weights


def read_boundary(path: Path, diagnostics=None):
    """Memory-map the record as (n_frames, frame_len) float64; a production
    capture is several GB, and the reductions copy their geometry-fixed delay
    window out of the map in blocks (_row_windows)."""
    nr, nz, dr, dz, z_lo = read_boundary_header(path)
    weights = surface_charge_weights(nr, nz, dr, dz, z_lo)
    frame_len = len(weights)
    n_frames, trailing_bytes = divmod(path.stat().st_size - 56, frame_len * 8)
    if trailing_bytes:
        print(f"{path}: ignoring {trailing_bytes} bytes of an incomplete trailing frame",
              file=sys.stderr)
    frames = np.memmap(path, dtype="<f8", mode="r", offset=56,
                       shape=(int(n_frames), frame_len))
    # Captures restarted before the engine trimmed its record on restore carry
    # overlapping times; keep the last record as a ROW INDEX, never a gather,
    # which would reinstate the multi-GB copy this reader exists to avoid.
    # A strided mmap column causes millions of tiny network-filesystem reads.
    # Accumulate electric flux in the same sequential read as the timestamps.
    charge = np.empty(n_frames)
    times = np.empty(n_frames)
    block_rows = max(1, (64 << 20) // (frame_len * 8))
    with path.open("rb") as handle:
        handle.seek(56)
        for start in range(0, n_frames, block_rows):
            count = min(block_rows, n_frames - start)
            block = np.fromfile(handle, dtype="<f8", count=count * frame_len)
            block = block.reshape(count, frame_len)
            times[start:start + count] = block[:, 0]
            charge[start:start + count] = np.einsum("ij,j->i", block, weights)
    if n_frames:
        suffix_min = np.empty(n_frames)
        suffix_min[-1] = np.inf
        if n_frames > 1:
            suffix_min[:-1] = np.minimum.accumulate(times[:0:-1])[::-1]
        rows = np.flatnonzero(times < suffix_min)
    else:
        rows = np.empty(0, dtype=np.int64)
    kept_times = times[rows]
    if kept_times.size < 3:
        raise SystemExit(f"{path}: fewer than 3 boundary frames; nothing to integrate")
    dt = float(kept_times[1] - kept_times[0])
    if not (dt > 0.0 and np.all(np.abs(np.diff(kept_times) - dt) <= 1.0e-9 * dt)):
        raise SystemExit(f"{path}: retarded interpolation needs one uniform time step")
    if kept_times[0] < -1.0e-9 * dt or kept_times[0] > 1.5 * dt:
        raise SystemExit(
            f"{path}: boundary record starts at t={kept_times[0]:.3e} s "
            f"(> 1.5*dt); early field history is missing"
        )
    if diagnostics is not None:
        # Discrete continuity, including the counter-charge implicit in injection.
        q = charge[rows]
        outward = -np.diff(q) / np.diff(kept_times)
        if not np.all(np.isfinite(outward)):
            raise SystemExit(f"{path}: non-finite Huygens flux")
        diagnostics.update(
            peak_abs_enclosed_charge_change_C=float(np.max(np.abs(q - q[0]))),
            peak_net_outward_current_A=float(outward[np.argmax(np.abs(outward))]),
            initial_scattered_field_nonzero=bool(np.any(frames[rows[0], 1:])))
    return nr, nz, dr, dz, z_lo, frames, kept_times, rows


def observer_csv(capture_dir: Path, tag: str) -> Path:
    """Where the reduction of standard observer `tag` lives in a capture."""
    return Path(capture_dir) / "rrea_video" / f"rrea_em_observer_{tag}.csv"


def load_observer_series(capture_dir: Path, tag: str, retard_ref_m: float):
    """One reduced standard-observer series, moved onto the figure's SOURCE-time axis.

    The surface integral returns OBSERVER time, while every other panel of the
    multiband figure is on source time with the common R/c deliberately
    unapplied. Removing the geometric delay to the observer here is what lets
    the exact and compact-source curves be compared on one axis. Returns None
    when the host-side reduction has not been run for this capture.
    """
    csv_path = observer_csv(capture_dir, tag)
    meta_path = csv_path.with_name(csv_path.stem + "_metadata.json")
    if not (csv_path.is_file() and meta_path.is_file()):
        return None
    meta = json.loads(meta_path.read_text(encoding="utf-8"))
    for key, want in zip(("observer_altitude_msl_m", "observer_r_m"), OBSERVERS[tag]):
        if meta.get(key) is None or abs(float(meta[key]) - want) > 1.0:
            raise SystemExit(f"{csv_path.name} was reduced at {key} = {meta.get(key)}, "
                             f"not the standard {tag} {want:.6g}; rerun it with --observer {tag}")
    table = np.genfromtxt(csv_path, delimiter=",", names=True)
    series = {name: np.atleast_1d(table[name]) for name in table.dtype.names}
    series["metadata"] = meta
    series["t_source_s"] = series["time_s"] - retard_ref_m / C
    times = series["time_s"]
    fields = (["ez_on_axis_total_v_per_m", "ez_undifferentiated_kernel_v_per_m",
               "ez_retarded_derivative_kernel_v_per_m"] if tag == "nadir" else
              ["ex_v_per_m", "ez_v_per_m"] + (["by_T"] if "by_T" in series else []))
    if times.size < 2 or not all(k in series and np.all(np.isfinite(series[k])) for k in fields):
        raise SystemExit(f"{csv_path}: incomplete or non-finite observer fields")
    dt = (times[-1] - times[0]) / (len(times) - 1)
    # Historical nadir records have ten significant digits in their timestamps.
    if not dt > 0 or not np.allclose(np.diff(times), dt, rtol=1e-8,
                                     atol=1e-9 * np.max(np.abs(times))):
        raise SystemExit(f"{csv_path}: expected a uniform observer time axis")
    series["dt_s"] = dt
    if tag != "nadir":
        series["resolved_hz"] = min(0.5 / dt, resolved_max_hz(
            meta["record_mesh"], meta["dt_source_s"], int(meta["azimuth_samples"])
        )) if "record_mesh" in meta else None
    return series


def _progress(label: str, index: int, total: int, started: float) -> None:
    """Periodic stderr heartbeat: a multi-hour reduction must be diagnosable."""
    if index % 512 or not index:
        return
    done = index / total
    left = (time.time() - started) / done * (1.0 - done) / 60.0
    sys.stderr.write(f"\r{label} {done:6.1%} ({index}/{total}), {left:.1f} min left")
    sys.stderr.flush()


_BLOCK = 4096   # output samples per owned row window; tests shrink it


def _row_windows(data, rows, base, steps):
    """Stage chronological interpolation brackets in one reusable RAM slab."""
    lo, hi = int(base.min()), int(base.max())
    bounds = []
    for start in range(0, len(steps), _BLOCK):
        stop = min(start + _BLOCK, len(steps))
        k0 = min(max(0, lo + steps[start]), len(rows) - 2)
        k1 = min(max(0, hi + steps[stop - 1]), len(rows) - 2) + 2
        bounds.append((start, stop, k0, k1))
    capacity = max((k1 - k0 for _, _, k0, k1 in bounds), default=0)
    buffer = np.empty((capacity, data.shape[1]), dtype=data.dtype)
    for start, stop, k0, k1 in bounds:
        selected = rows[k0:k1]
        breaks = np.r_[0, np.flatnonzero(np.diff(selected) != 1) + 1, selected.size]
        for left, right in zip(breaks[:-1], breaks[1:], strict=True):
            physical = int(selected[left])
            buffer[left:right] = data[physical:physical + right - left]
        yield start, stop, k0, buffer[:k1 - k0]


def _surface_series(data, rows, out_times, dt, offsets, delays, t0, cv, cd):
    """Stage input once per block for the shared compiled retarded sum."""
    from rrea_retarded_sum import retarded_surface_sum

    # Integer-stride observers keep the same fractional delay at every step.
    # Snap round-off at a knot to its right derivative, except at the last row.
    t = np.asarray(out_times)
    steps = (t - t[0]) / dt
    tol = 8 * np.finfo(float).eps * max(abs(t[0]), abs(t[-1]), delays.max()) / dt
    if np.any(np.diff(t) <= 0) or np.any(np.abs(steps - np.rint(steps)) > tol):
        raise ValueError("observer samples must advance by whole source steps")
    steps = np.rint(steps).astype(np.int64)
    x = (t[0] - (t0 + delays)) / dt
    base = np.floor(x + tol).astype(np.int64)
    fraction = np.maximum(x - base, 0.)
    values = np.empty((len(t), cv.shape[1]))
    derivatives = np.empty_like(values)
    started = time.time()
    for start, stop, k0, window in _row_windows(data, rows, base, steps):
        values[start:stop], derivatives[start:stop] = retarded_surface_sum(
            window, steps[start:stop], k0, len(rows), dt, offsets, base, fraction, cv, cd)
        _progress("surface", stop, len(out_times), started)
    return values, derivatives


def off_axis_fields(
    *,
    frames,
    rows=None,
    times=None,
    nr: int,
    nz: int,
    dr: float,
    dz: float,
    z_lo: float,
    observer_r_m: float,
    observer_z_m: float,
    azimuth_samples: int,
    time_stride: int,
    phi_shift: float = 0.0,
    out_times: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict[str, float]]:
    """Full vector Love-equivalence field at one off-axis observer.

    Surface geometry and retarded kernel coefficients are built once. The
    shared compiled time loop performs piecewise-linear retarded interpolation
    and vector reductions without temporary arrays per observer sample.
    ``phi_shift=0.5`` evaluates the odd midpoint nodes so a 2N convergence
    check reuses the coarse N result via Q_{2N} = 0.5*(Q_N + Q_N^{shifted}).
    """
    if azimuth_samples < 8 or azimuth_samples % 2:
        raise ValueError("azimuth_samples must be an even integer >= 8")
    if time_stride < 1:
        raise ValueError("time_stride must be positive")
    if phi_shift not in (0.0, 0.5):
        raise ValueError("phi_shift must be 0.0 or 0.5")
    data = np.asarray(frames)
    rows = np.arange(data.shape[0]) if rows is None else rows
    times = data[rows, 0] if times is None else times
    if times.size < 3:
        raise ValueError("at least three Huygens frames are required")
    dt = float(times[1] - times[0])
    z_hi = z_lo + nz * dz
    r_side = nr * dr
    if observer_r_m <= r_side and z_lo <= observer_z_m <= z_hi:
        raise ValueError("observer must lie outside the closed Huygens surface")

    # Face: kind, sign, basis.  rho multiplies the scalar normal field, and
    # rho_s = eps0 E_n cancels Jefimenko's 1/(4 pi eps0), so its kernel
    # carries NO eps0; J uses raw Btheta (Htheta=Btheta/mu0, mu0 cancels
    # likewise); M uses tangential E.
    source_of = {
        "top_bt": ("J", -1.0, "er"), "bot_bt": ("J", +1.0, "er"),
        "top_er": ("M", -1.0, "ephi"), "bot_er": ("M", +1.0, "ephi"),
        "top_ez": ("rho", +1.0, "none"), "bot_ez": ("rho", -1.0, "none"),
        "side_er": ("rho", +1.0, "none"),
        "side_ez": ("M", +1.0, "ephi"), "side_bt": ("J", +1.0, "ez"),
    }
    rings = _surface_rings(nr, nz, dr, dz, z_lo)

    # Axisymmetric TM fields at observer (r_obs, 0, z_obs) are even in phi for
    # (Ex, Ez, By) and odd (integrating identically to zero) for (Ey, Bx, Bz).
    # Fold [0, 2*pi) onto [0, pi]: unshifted keeps endpoints (weight 1) and
    # interior (weight 2); half-shifted odd nodes all lie strictly in (0, pi).
    n_half = azimuth_samples // 2 + (1 if phi_shift == 0.0 else 0)
    phi = 2.0 * np.pi * (np.arange(n_half) + phi_shift) / azimuth_samples
    phi_weight = np.full(n_half, 2.0)
    if phi_shift == 0.0:
        phi_weight[0] = phi_weight[-1] = 1.0
    cos_phi = np.cos(phi)
    sin_phi = np.sin(phi)
    er_basis = np.column_stack((cos_phi, sin_phi, np.zeros_like(phi)))
    ephi_basis = np.column_stack((-sin_phi, cos_phi, np.zeros_like(phi)))
    ez_basis = np.tile(np.array((0.0, 0.0, 1.0)), (n_half, 1))
    observer = np.array((observer_r_m, 0.0, observer_z_m))
    bases = {"er": er_basis, "ephi": ephi_basis, "ez": ez_basis}

    n_nodes = len(rings) * n_half
    offsets_a = np.empty(n_nodes, dtype=np.int64)
    is_b_a = np.empty(n_nodes, dtype=bool)
    delays_a = np.empty(n_nodes)
    cv = np.zeros((n_nodes, 3))
    cd = np.zeros((n_nodes, 3))
    for idx, (face, offset, r, z, dl) in enumerate(rings):
        kind, sign, basis_name = source_of[face]
        source = np.column_stack((r * cos_phi, r * sin_phi, np.full_like(phi, z)))
        displacement = observer - source
        distance = np.linalg.norm(displacement, axis=1)
        rhat = displacement / distance[:, None]
        w = (r * dl * sign / (2.0 * azimuth_samples)) * phi_weight
        w_r = w / distance
        w_r2 = w_r / distance
        sl = slice(idx * n_half, (idx + 1) * n_half)
        offsets_a[sl] = offset
        is_b_a[sl] = kind == "J"
        delays_a[sl] = distance / C
        if kind == "rho":
            cv[sl, :2] = w_r2[:, None] * rhat[:, (0, 2)]
            cd[sl, :2] = (w_r / C)[:, None] * rhat[:, (0, 2)]
        else:
            basis = bases[basis_name]
            if kind == "J":
                cross = np.cross(basis, rhat)
                cd[sl, :2] = -w_r[:, None] * basis[:, (0, 2)]
                cv[sl, 2] = w_r2 * cross[:, 1]
                cd[sl, 2] = (w_r / C) * cross[:, 1]
            else:
                cross = np.cross(rhat, basis)
                cv[sl, :2] = w_r2[:, None] * cross[:, (0, 2)]
                cd[sl, :2] = (w_r / C)[:, None] * cross[:, (0, 2)]
                cd[sl, 2] = -(w_r / (C * C)) * basis[:, 1]

    sample_t0 = np.where(is_b_a, times[0] - 0.5 * dt, times[0])
    if out_times is None:
        sample_t1 = np.where(is_b_a, times[-1] - 0.5 * dt, times[-1])
        observer_start = float(np.min(sample_t0 + delays_a))
        observer_end = float(np.min(sample_t1 + delays_a))
        count = math.floor((observer_end - observer_start) / (dt * time_stride) + 1e-12)
        out_times = observer_start + dt * time_stride * np.arange(count + 1)
    else:
        out_times = np.asarray(out_times, dtype=float)
    value, derivative = _surface_series(
        data, rows, out_times, dt, offsets_a, delays_a, sample_t0, cv, cd)
    total = value + derivative
    zeros = np.zeros(len(out_times))
    e_out = np.column_stack((total[:, 0], zeros, total[:, 1]))
    b_out = np.column_stack((zeros, total[:, 2], zeros))
    metadata = {
        "dt_source_s": dt,
        "dt_observer_s": dt * time_stride,
        "azimuth_samples": float(azimuth_samples),
        "surface_element_count": float(len(rings)),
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


def _surface_rings(nr: int, nz: int, dr: float, dz: float, z_lo: float):
    """Rings of the closed Huygens surface as (face, offset, r, z, dl).

    One owner for the surface quadrature of both observers.  Node-centred
    samples take trapezoid weights (endpoints half), midpoint samples the
    full interval; the i = 0 ring has zero area and is skipped.
    """
    off = _boundary_record_offsets(nr, nz)
    z_hi, r_side = z_lo + nz * dz, nr * dr
    rings = []
    for i in range(1, nr + 1):
        w = dr * (0.5 if i == nr else 1.0)
        for face, z in (("top_bt", z_hi), ("bot_bt", z_lo),
                        ("top_er", z_hi), ("bot_er", z_lo)):
            rings.append((face, off[face] + i, i * dr, z, w))
    for i in range(nr):
        for face, z in (("top_ez", z_hi), ("bot_ez", z_lo)):
            rings.append((face, off[face] + i, (i + 0.5) * dr, z, dr))
    for j in range(nz):
        rings.append(
            ("side_er", off["side_er"] + j, r_side, z_lo + (j + 0.5) * dz, dz))
    for j in range(nz + 1):
        w = dz * (0.5 if j in (0, nz) else 1.0)
        for face in ("side_ez", "side_bt"):
            rings.append((face, off[face] + j, r_side, z_lo + j * dz, w))
    return rings


def on_axis_longitudinal_fields(
    *,
    frames,
    rows=None,
    times,
    bt_times,
    nr: int,
    nz: int,
    dr: float,
    dz: float,
    z_lo: float,
    observer_z_m: float,
    dt: float,
    time_stride: int = 1,
):
    """Longitudinal E_z, its value and derivative kernels, and delay range.

    The module equations apply directly. Keep the zero-weight radial electric
    currents in the support calculation because B has its own half-step clock.
    """
    if z_lo <= observer_z_m <= z_lo + nz * dz:
        raise ValueError("observer must lie outside the closed Huygens surface")
    rings = _surface_rings(nr, nz, dr, dz, z_lo)
    names, offsets, radii, heights, dl = zip(*rings, strict=True)
    r = np.asarray(radii)
    dz_obs = observer_z_m - np.asarray(heights)
    distance = np.hypot(r, dz_obs)
    delay = distance / C
    magnetic = np.array([name.endswith("_bt") for name in names])
    end = np.min(np.where(magnetic, bt_times[-1], times[-1]) + delay)
    count = math.floor((end - times[0]) / dt + 1.e-12)
    t = times[0] + np.arange(0, count + 1, time_stride) * dt

    # Normal charge and (R_hat × M)_z, with area / (4 pi) = r dl / 2.
    face = np.asarray(names)
    geom = np.select([face == "top_ez", face == "bot_ez", face == "side_er",
                      face == "top_er", face == "bot_er", face == "side_ez"],
                     [dz_obs, -dz_obs, dz_obs, r, -r, -r])
    w = 0.5 * r * dl / distance
    cv = w * geom / distance**2
    cd = np.where(face == "side_bt", -w, cv * delay)
    value, slope = _surface_series(
        np.asarray(frames), np.arange(len(times)) if rows is None else rows, t, dt,
        np.asarray(offsets), delay, np.where(magnetic, bt_times[0], times[0]),
        cv[:, None], cd[:, None])
    return t, np.column_stack((t, value + slope, value, slope)), {
        "surface_to_observer_delay_min_s": float(delay.min()),
        "surface_to_observer_delay_max_s": float(delay.max()),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("capture_dir", type=Path)
    parser.add_argument(
        "--observer", choices=OBSERVERS,
        help="a standard observer: sets the altitude, offset and default --out",
    )
    parser.add_argument(
        "--observer-altitude-km",
        type=float,
        default=OBSERVER_ALTITUDE_M_MSL / 1e3,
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
    parser.add_argument("--out", type=Path, default=None)
    args = parser.parse_args()
    if args.observer:
        altitude_m, offset_m = OBSERVERS[args.observer]
        args.observer_altitude_km, args.observer_offset_km = altitude_m / 1e3, offset_m / 1e3
        args.out = args.out or observer_csv(args.capture_dir, args.observer)

    # One owner for what altitude z = 0 sits at: the capture metadata the
    # figure and the optical chain already read.
    z0_msl_km = capture_altitude_z0_m(
        args.capture_dir,
        None if args.z0_altitude_msl_km is None
        else args.z0_altitude_msl_km * 1000.0,
    ) / 1000.0

    if args.time_stride < 1:
        parser.error("--time-stride must be positive")
    diagnostics = {}
    nr, nz, dr, dz, z_lo, frames, times, rows = read_boundary(
        args.capture_dir / "rrea_em_boundary.bin", diagnostics
    )
    dt = float(times[1] - times[0])

    print(f"surface max |ΔQ| {diagnostics['peak_abs_enclosed_charge_change_C']:.4g} C, "
          f"net outward current at max |I| {diagnostics['peak_net_outward_current_A']:.4g} A")
    if diagnostics["initial_scattered_field_nonzero"]:
        print("WARNING: nonzero first field with assumed zero prehistory", file=sys.stderr)
    bt_times = times - 0.5 * dt
    z_obs = (args.observer_altitude_km - z0_msl_km) * 1000.0
    r_obs = abs(args.observer_offset_km) * 1000.0

    print(
        f"mesh {nr}x{nz} dr={dr} dz={dz}; "
        f"observer at z={z_obs:.0f} m "
        f"domain-frame ({args.observer_altitude_km} km MSL, z0 at "
        f"{z0_msl_km} km); {len(times)} frames dt={dt:.3e}s"
    )

    common = dict(frames=frames, rows=rows, times=times, nr=nr, nz=nz,
                  dr=dr, dz=dz, z_lo=z_lo, observer_z_m=z_obs, time_stride=args.time_stride)
    if r_obs > 0.0:
        common.update(observer_r_m=r_obs, azimuth_samples=args.azimuth_samples)
        out_times, e_vec, b_vec, meta = off_axis_fields(**common)
        quadrature_error = quadrature_b_error = None
        if args.convergence_check:
            _, shift_e, shift_b, _ = off_axis_fields(**common, phi_shift=0.5, out_times=out_times)
            fine_e, fine_b = 0.5 * (e_vec + shift_e), 0.5 * (b_vec + shift_b)
            quadrature_error, quadrature_b_error = (
                float(np.max(np.linalg.norm(base - fine, axis=1)))
                / max(float(np.max(np.linalg.norm(fine, axis=1))), 1.0e-300)
                for base, fine in ((e_vec, fine_e), (b_vec, fine_b)))
        name = "rrea_em_off_axis.csv"
        header = "time_s,ex_v_per_m,ez_v_per_m,by_T"
        output = np.column_stack((out_times, e_vec[:, 0], e_vec[:, 2], b_vec[:, 1]))
        meta.update(format="rrea_em_off_axis_vector_v1", free_space_direct_field=True,
                    ground_reflection=False, ionosphere=False, instrument_calibration="none",
                    absorber_residual_note="First-order absorber can bias screening.",
                    azimuth_convergence_relative_e_error=quadrature_error,
                    azimuth_convergence_relative_b_error=quadrature_b_error,
                    record_mesh=[nr, nz, dr, dz])
    else:
        out_times, output, meta = on_axis_longitudinal_fields(**common, bt_times=bt_times, dt=dt)
        name = "rrea_em_on_axis_longitudinal.csv"
        header = ("time_s,ez_on_axis_total_v_per_m,ez_undifferentiated_kernel_v_per_m,"
                  "ez_retarded_derivative_kernel_v_per_m")
        meta.update(format="rrea_em_on_axis_longitudinal_v1", observer_geometry="exact_axis",
                    propagating_radio_observable=False,
                    interpretation="Longitudinal field change. Exact-axis m=0 radiation is zero.")
        print(meta["interpretation"], file=sys.stderr)

    out_path = args.out or (args.capture_dir / name)
    np.savetxt(out_path, output, delimiter=",", comments="", header=header)
    meta.update(diagnostics, observer_r_m=r_obs, observer_z_domain_m=z_obs,
                observer_altitude_msl_m=args.observer_altitude_km * 1000.0,
                field_split="scattered_only_static_ambient_omitted",
                source_time_min_s=times[0], source_time_max_e_s=times[-1],
                source_time_max_b_s=bt_times[-1], observer_time_min_s=out_times[0],
                observer_time_supported_max_s=out_times[-1], post_record_extrapolation="forbidden")
    metadata_path = out_path.with_name(out_path.stem + "_metadata.json")
    metadata_path.write_text(json.dumps(meta, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"wrote {out_path} and {metadata_path} ({len(output)} samples)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
