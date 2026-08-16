"""Slab lightcurves, channel-field and gain reductions, from the frame stream.

The capture writes ``n_photon_ge_threshold_m3`` and
``n_energetic_e_ge_threshold_m3`` on the whole RZ mesh every frame, but no
engine diagnostic reduces either by altitude: ``rrea_reduced.csv`` carries
domain totals only, and the plane-flux diagnostic is bound to the
Coleman-Dwyer seeding model, so a production profiled capture has none.  This
reduces one thin slab of the mesh to a single number per frame, per species,
and writes small CSVs next to the other analysis products.

It exists because the frame stream never leaves the cluster (137 GB for a full
capture).  Run it ON the capture host; each CSV is a few tens of kB, and
``olivia.py pull-capture`` fetches them afterwards as optional side-cars (they
are not in the required set, so a capture that has not been reduced still
pulls cleanly).

    python scripts/extract_rrea_band_series.py <capture_dir>

writes both species at their default altitudes in one pass.  For the slab
reductions cost is set by the slabs, not by the stream: each frame contributes
one contiguous slab of ``2 * half_width / dz`` mesh rows per species, well
under a thousandth of the bytes a render reads.  The channel-field and gain
reductions (``--channel-field``, ``--gain-integral``, ``--gain-profile``,
``--gain-weighted``) read whole frames instead, and ``--gain-weighted`` reads
them twice to build its time averages, so they cost what a render costs.
"""

from __future__ import annotations

import argparse
import csv
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np

from render_rrea_profiled_video import frame_array_indices, load_frames

# One slab definition per species, echoed into every row so a figure labels
# itself from the data rather than from a second copy of these numbers.
# BOTH species sit at 13 km MSL (user 2026-08-12; the photon slab was 15 km,
# and 16 km before that).  13 km is inside the emission region, so both
# populations are well sampled from early on rather than living in the
# distribution's tail, and one shared altitude is what makes the photon and
# electron curves readable against each other.  A series taken at another
# altitude is NOT interchangeable with these -- the volume, the boundary
# losses, and the arrival time all change -- so do not overlay them.
# Both grids are the >= 1 MeV populations, the same cut the renderer's density
# panels draw.
# Keyed by the frame_array_indices key, which IS the species name, so there is
# no second name to keep in step: (default slab altitude, output CSV).
BAND_SPECIES = {
    "photon": (13_000.0, "photon_band_series.csv"),
    "electron": (13_000.0, "electron_band_series.csv"),
}
DEFAULT_BAND_HALF_WIDTH_M = 50.0
# Radial cap on the slab (user 2026-08-12; the slab used to span the whole
# 10 km domain radius).  1 km keeps the reduction on the avalanche channel and
# its immediate surroundings instead of averaging in a domain that is ~99%
# empty by volume, the same dilution that blurs the reduced CSV's
# field_fraction_mean_accel_region.  The cost is occupancy: the sampled
# volume falls 100x, so a macroparticle floor that used to be invisible can
# now show as a leading zero run -- that is a SAMPLING floor, not an empty
# slab, and the figure says so.
DEFAULT_BAND_R_MAX_M = 1000.0

BAND_HEADER = (
    "time_s",
    "step",
    "band_altitude_m_msl",
    "band_half_width_m",
    "band_r_max_m",
    "band_cell_count",
    "n_ge1MeV_real",
)


def ring_volumes_m3(capture_meta: dict[str, Any]) -> np.ndarray:
    """Exact RZ cell volumes of one mesh row: pi (r_out^2 - r_in^2) dz.

    The mesh is edge-aligned (crop_columns uses the same convention), so
    column j spans [r_min + j dr, r_min + (j+1) dr] -- NOT a cell-centred
    r_j * dr * 2pi, which would misweight the axis column by 2x.
    """
    nr = int(capture_meta["nr"])
    nz = int(capture_meta["nz"])
    r_min = float(capture_meta["r_min_m"])
    r_max = float(capture_meta["r_max_m"])
    dz = (float(capture_meta["z_max_m"]) - float(capture_meta["z_min_m"])) / nz
    edges = r_min + (r_max - r_min) / nr * np.arange(nr + 1, dtype=float)
    return math.pi * (edges[1:] ** 2 - edges[:-1] ** 2) * dz


def band_row_slice(
    capture_meta: dict[str, Any], *, altitude_m_msl: float, half_width_m: float
) -> slice:
    """Mesh rows whose cell CENTRE altitude lies within the band.

    Fails closed on an empty band: a half-width under half a cell would
    otherwise write a lightcurve of zeros that reads as "no photons here"
    rather than "you asked for no cells".
    """
    if not (half_width_m > 0.0):
        raise SystemExit("band half-width must be positive")
    nz = int(capture_meta["nz"])
    z_min = float(capture_meta["z_min_m"])
    z_max = float(capture_meta["z_max_m"])
    altitude0 = float(capture_meta["altitude_msl_at_z0_m"])
    dz = (z_max - z_min) / nz
    centres = altitude0 + z_min + (np.arange(nz, dtype=float) + 0.5) * dz
    inside = np.flatnonzero(np.abs(centres - altitude_m_msl) <= half_width_m)
    if inside.size == 0:
        raise SystemExit(
            f"no mesh row centre within {half_width_m:g} m of "
            f"{altitude_m_msl:g} m MSL; the capture spans "
            f"{centres[0]:.0f}-{centres[-1]:.0f} m MSL at dz = {dz:g} m"
        )
    # A band centred on a domain edge keeps only the rows that exist, which
    # silently halves the sampled volume.  Say so rather than let the reader
    # assume a symmetric slab.
    full_rows = int(round(2.0 * half_width_m / dz))
    if inside.size < full_rows:
        print(
            f"band clipped by the domain edge: {inside.size} of ~{full_rows} "
            f"rows exist, spanning {centres[inside[0]]:.0f}-"
            f"{centres[inside[-1]]:.0f} m MSL (mesh tops out at "
            f"{centres[-1]:.0f} m)",
            file=sys.stderr,
        )
    return slice(int(inside[0]), int(inside[-1]) + 1)


def band_column_slice(
    capture_meta: dict[str, Any], *, r_max_m: float
) -> tuple[slice, float]:
    """Mesh columns fully inside r <= r_max, and the radius actually sampled.

    EDGE-aligned, matching ring_volumes_m3: a column counts only when its
    OUTER edge is within the cap, so the sampled volume is exactly
    pi r^2 dz per row and never straddles the boundary.  The achieved radius
    is returned rather than the request, because they differ whenever the cap
    falls mid-cell and the figure must label the volume it really integrated.
    """
    nr = int(capture_meta["nr"])
    r_min = float(capture_meta["r_min_m"])
    r_max_mesh = float(capture_meta["r_max_m"])
    edges = r_min + (r_max_mesh - r_min) / nr * np.arange(nr + 1, dtype=float)
    inside = np.flatnonzero(edges[1:] <= r_max_m)
    if inside.size == 0:
        raise SystemExit(
            f"no mesh column inside r <= {r_max_m:g} m; the mesh starts at "
            f"r = {edges[0]:g} m with dr = {edges[1] - edges[0]:g} m"
        )
    stop = int(inside[-1]) + 1
    return slice(0, stop), float(edges[stop])


def band_series(
    frames: np.ndarray,
    frame_meta: list[dict[str, Any]],
    capture_meta: dict[str, Any],
    *,
    species: str,
    altitude_m_msl: float | None = None,
    half_width_m: float = DEFAULT_BAND_HALF_WIDTH_M,
    r_max_m: float = DEFAULT_BAND_R_MAX_M,
) -> dict[str, Any]:
    """Real >= 1 MeV particles of `species` inside the slab, one per frame.

    This is an instantaneous POPULATION, not a crossing rate: the frame stream
    stores densities and carries no direction, so the flux through an altitude
    cannot be recovered from it.  Callers must label it as a population.
    """
    if altitude_m_msl is None:
        altitude_m_msl = BAND_SPECIES[species][0]
    # frame_array_indices enforces the exact five-array v3 order, so both
    # grids are always present by the time we get here.
    grid_index = frame_array_indices(capture_meta, frames)[species]
    rows = band_row_slice(
        capture_meta, altitude_m_msl=altitude_m_msl, half_width_m=half_width_m)
    columns, achieved_r_max_m = band_column_slice(capture_meta, r_max_m=r_max_m)
    volumes = ring_volumes_m3(capture_meta)[columns]
    # One slab per frame keeps peak memory at a single slab regardless of
    # capture length; on a memmap it also pages in only the slab's rows.
    counts = np.array(
        [
            float(np.einsum(
                "zr,r->", frames[index, grid_index, rows, columns], volumes))
            for index in range(frames.shape[0])
        ],
        dtype=float,
    )
    return {
        "time_s": np.array([float(row["time_s"]) for row in frame_meta]),
        "step": [int(float(row["step"])) for row in frame_meta],
        "n_ge1MeV_real": counts,
        "band_altitude_m_msl": float(altitude_m_msl),
        "band_half_width_m": float(half_width_m),
        "band_r_max_m": achieved_r_max_m,
        # Rows, not cells: the label reads "N rows" and the radial extent is
        # reported by band_r_max_m rather than folded into this count.
        "band_cell_count": int(rows.stop - rows.start),
    }


# The channel-field reduction.  It answers ONE question: does the field inside
# the avalanche channel oscillate in step with the electron population?  The
# reduced CSV cannot answer it -- even `field_fraction_mean_accel_region`
# averages the whole taper-core cylinder, which dilutes a channel-confined
# modulation by orders of magnitude.  The frame stream has the field on the
# full mesh, so restrict it to the channel and read it directly.
CHANNEL_FIELD_CSV = "channel_field_series.csv"
CHANNEL_FIELD_HEADER = (
    "time_s",
    "step",
    "r_max_m",
    "z_lo_m_msl",
    "z_hi_m_msl",
    "cell_count",
    "mean_abs_e_kvpm",
    "volume_m3",
)


def channel_field_series(
    frames: np.ndarray,
    frame_meta: list[dict[str, Any]],
    capture_meta: dict[str, Any],
    *,
    r_max_m: float,
    z_lo_m_msl: float,
    z_hi_m_msl: float,
) -> dict[str, Any]:
    """Volume-weighted mean |E| inside a cylinder, one value per frame.

    VOLUME-weighted, not particle-weighted: the question is what field the
    channel is sitting in, so a cell counts for its size and nothing else.
    That is the whole point of not reusing the reduced CSV's
    ne_low-weighted column, whose weighting moves with the plasma and so
    cannot separate "the field changed" from "the plasma moved".
    """
    if not (r_max_m > 0.0 and z_hi_m_msl > z_lo_m_msl):
        raise SystemExit("channel needs r_max_m > 0 and z_hi > z_lo")
    grid_index = frame_array_indices(capture_meta, frames)["field"]
    nr = int(capture_meta["nr"])
    nz = int(capture_meta["nz"])
    r_min = float(capture_meta["r_min_m"])
    r_max_mesh = float(capture_meta["r_max_m"])
    z_min = float(capture_meta["z_min_m"])
    z_max = float(capture_meta["z_max_m"])
    altitude0 = float(capture_meta["altitude_msl_at_z0_m"])
    dz = (z_max - z_min) / nz
    r_centres = r_min + (r_max_mesh - r_min) / nr * (np.arange(nr) + 0.5)
    z_centres = altitude0 + z_min + (np.arange(nz) + 0.5) * dz
    cols = np.flatnonzero(r_centres <= r_max_m)
    rows = np.flatnonzero((z_centres >= z_lo_m_msl) & (z_centres <= z_hi_m_msl))
    if cols.size == 0 or rows.size == 0:
        raise SystemExit(
            f"channel selects no cells: r<={r_max_m:g} m and "
            f"{z_lo_m_msl:g}-{z_hi_m_msl:g} m MSL against a mesh spanning "
            f"r<={r_max_mesh:g} m, {z_centres[0]:.0f}-{z_centres[-1]:.0f} m MSL"
        )
    row_slice = slice(int(rows[0]), int(rows[-1]) + 1)
    col_slice = slice(int(cols[0]), int(cols[-1]) + 1)
    weights = ring_volumes_m3(capture_meta)[col_slice]
    total_volume = float(weights.sum()) * (row_slice.stop - row_slice.start)
    means = np.array(
        [
            float(
                np.einsum(
                    "zr,r->", frames[index, grid_index, row_slice, col_slice],
                    weights,
                )
            )
            / total_volume
            for index in range(frames.shape[0])
        ],
        dtype=float,
    )
    return {
        "time_s": np.array([float(row["time_s"]) for row in frame_meta]),
        "step": [int(float(row["step"])) for row in frame_meta],
        "mean_abs_e_kvpm": means,
        "r_max_m": float(r_max_m),
        "z_lo_m_msl": float(z_lo_m_msl),
        "z_hi_m_msl": float(z_hi_m_msl),
        "cell_count": int((row_slice.stop - row_slice.start) * cols.size),
        "volume_m3": total_volume,
    }


# The super-threshold gain integral.  The channel |E| mean above answers "does
# the field amplitude oscillate" and the answer is no, by 40-65x.  It CANNOT
# answer "does the RREA gain oscillate", because gain is a RECTIFIED functional
#     S = integral max(E(z) - E_th(z), 0) dz / 7300      [e-folds]
# and a mean-preserving redistribution in z modulates S while leaving the band
# mean flat.  This is the one field-route hypothesis the mean cannot kill.
# S is also weighting-free: every ne_low- or runaway-weighted field mean
# confounds "the field changed" with "the plasma moved" (the v14 ne_low columns
# swing 200-380x their own volume mean, which would need sub-mesh-cell
# structure to be real), and no single weighted scalar can separate the two.
GAIN_INTEGRAL_CSV = "gain_integral_series.csv"
GAIN_INTEGRAL_HEADER = (
    "time_s",
    "step",
    "r_max_m",
    "threshold_stp_kv_per_m",
    "s_efolds",
    "l_super_m",
    "m_signed_kvpm",
    "band_mean_abs_e_kvpm",
)
# lambda_RREA = RREA_AVALANCHE_NUMERATOR_KV / (E - E_th), E in kV/m, lambda in m.
# Imported, not restated: rrea_profiled_atmosphere owns it, and this module
# already imports from there.


def gain_integral_series(
    frames: np.ndarray,
    frame_meta: list[dict[str, Any]],
    capture_meta: dict[str, Any],
    *,
    r_max_m: float,
    z_lo_m_msl: float,
    z_hi_m_msl: float,
    threshold_stp_kv_per_m: float,
) -> dict[str, Any]:
    """Per-frame super-threshold gain integral over a cylinder.

    Returns S in e-folds, the super-threshold column length, the SIGNED mean
    margin, and the plain band-mean |E| -- the last one purely so the caller
    can check it against ``channel_field_series`` and catch a broken
    reduction rather than misread one as physics.
    """
    from rrea_profiled_atmosphere import (
        RREA_AVALANCHE_NUMERATOR_KV, load_threshold_profile)

    grid_index = frame_array_indices(capture_meta, frames)["field"]
    nr = int(capture_meta["nr"])
    nz = int(capture_meta["nz"])
    r_min = float(capture_meta["r_min_m"])
    r_max_mesh = float(capture_meta["r_max_m"])
    z_min = float(capture_meta["z_min_m"])
    z_max = float(capture_meta["z_max_m"])
    altitude0 = float(capture_meta["altitude_msl_at_z0_m"])
    dz = (z_max - z_min) / nz
    r_centres = r_min + (r_max_mesh - r_min) / nr * (np.arange(nr) + 0.5)
    z_centres = altitude0 + z_min + (np.arange(nz) + 0.5) * dz
    cols = np.flatnonzero(r_centres <= r_max_m)
    rows = np.flatnonzero((z_centres >= z_lo_m_msl) & (z_centres <= z_hi_m_msl))
    if cols.size == 0 or rows.size == 0:
        raise SystemExit(
            f"gain integral selects no cells: r<={r_max_m:g} m and "
            f"{z_lo_m_msl:g}-{z_hi_m_msl:g} m MSL")
    row_slice = slice(int(rows[0]), int(rows[-1]) + 1)
    col_slice = slice(int(cols[0]), int(cols[-1]) + 1)
    # Same ring weights as channel_field_series: the mesh is edge-aligned, so
    # r*dr*2pi would misweight the axis column by 2x.
    weights = ring_volumes_m3(capture_meta)[col_slice]
    weights = weights / weights.sum()
    profile = load_threshold_profile(
        threshold_stp_kv_per_m=threshold_stp_kv_per_m)
    e_th = np.array(
        [profile.interpolate(float(z)) / 1000.0
         for z in z_centres[row_slice]], dtype=float)
    band_m = float(row_slice.stop - row_slice.start) * dz

    s_efolds, l_super, m_signed, band_mean = [], [], [], []
    margins = np.empty((frames.shape[0], e_th.size), dtype=np.float32)
    for index in range(frames.shape[0]):
        e_bar = frames[index, grid_index, row_slice, col_slice] @ weights
        margin = e_bar - e_th
        margins[index] = margin
        s_efolds.append(
            float(np.clip(margin, 0.0, None).sum() * dz
                  / RREA_AVALANCHE_NUMERATOR_KV))
        l_super.append(float((margin > 0.0).sum() * dz))
        m_signed.append(float(margin.sum() * dz / band_m))
        band_mean.append(float(e_bar.mean()))
    return {
        "altitude_m_msl": z_centres[row_slice],
        "e_th_kvpm": e_th,
        "margin_kvpm": margins,
        "dz_m": dz,
        "time_s": np.array([float(row["time_s"]) for row in frame_meta]),
        "step": [int(float(row["step"])) for row in frame_meta],
        "r_max_m": float(r_max_m),
        "threshold_stp_kv_per_m": float(threshold_stp_kv_per_m),
        "s_efolds": np.array(s_efolds),
        "l_super_m": np.array(l_super),
        "m_signed_kvpm": np.array(m_signed),
        "band_mean_abs_e_kvpm": np.array(band_mean),
    }


# The density-weighted margin, and the decomposition that makes it interpretable.
#
# Every gain measurement before this one was taken on axis (r <= 50-150 m),
# chosen from a back-solved "channel" estimate.  The >=1 MeV population actually
# sits at mean_r ~ 2.15 km: the on-axis cylinder holds under 1% of the weight,
# and its margin at the population's own altitude is NEGATIVE, which would give
# a sub-microsecond decay for a population that persists for 130 us.  So the
# whole "gain is 5x too small" result was measured where the electrons are not.
#
# What the avalanche responds to is the margin WHERE THE ELECTRONS ARE, i.e.
# weighted by n_e.  A weighted mean alone is not enough, though: it confounds
# "the field changed" with "the plasma moved" -- the failure that made the
# ne_low columns useless.  So emit all three, from the same pass:
#   m_weighted      full signal      n_e(t) . margin(t)
#   m_frozen_field  packet moves     n_e(t) . <margin>_t     <- kinematic term
#   m_frozen_packet field moves      <n_e>_t . margin(t)     <- field term
# Their split is the cause-vs-effect question stated as arithmetic.  Needs two
# passes over the frame stream (one to build the time averages), which is why
# it is a separate flag from the cheap single-pass reductions.
GAIN_WEIGHTED_CSV = "gain_weighted_series.csv"
GAIN_WEIGHTED_HEADER = (
    "time_s",
    "step",
    "r_max_m",
    "threshold_stp_kv_per_m",
    "weight_arb",
    "m_weighted_kvpm",
    "m_frozen_field_kvpm",
    "m_frozen_packet_kvpm",
    "mean_r_m",
    "mean_z_m_msl",
)


def gain_weighted_series(
    frames: np.ndarray,
    frame_meta: list[dict[str, Any]],
    capture_meta: dict[str, Any],
    *,
    r_max_m: float,
    z_lo_m_msl: float,
    z_hi_m_msl: float,
    threshold_stp_kv_per_m: float,
) -> dict[str, Any]:
    """Electron-density-weighted margin plus its frozen-field/frozen-packet split."""
    from rrea_profiled_atmosphere import load_threshold_profile

    idx = frame_array_indices(capture_meta, frames)
    field_i, elec_i = idx["field"], idx["electron"]
    nr = int(capture_meta["nr"])
    nz = int(capture_meta["nz"])
    r_min = float(capture_meta["r_min_m"])
    r_max_mesh = float(capture_meta["r_max_m"])
    z_min = float(capture_meta["z_min_m"])
    z_max = float(capture_meta["z_max_m"])
    altitude0 = float(capture_meta["altitude_msl_at_z0_m"])
    dz = (z_max - z_min) / nz
    r_centres = r_min + (r_max_mesh - r_min) / nr * (np.arange(nr) + 0.5)
    z_centres = altitude0 + z_min + (np.arange(nz) + 0.5) * dz
    cols = np.flatnonzero(r_centres <= r_max_m)
    rows = np.flatnonzero((z_centres >= z_lo_m_msl) & (z_centres <= z_hi_m_msl))
    if cols.size == 0 or rows.size == 0:
        raise SystemExit("weighted gain selects no cells")
    rs = slice(int(rows[0]), int(rows[-1]) + 1)
    cs = slice(int(cols[0]), int(cols[-1]) + 1)
    vol = ring_volumes_m3(capture_meta)[cs]              # (r,)
    profile = load_threshold_profile(
        threshold_stp_kv_per_m=threshold_stp_kv_per_m)
    e_th = np.array([profile.interpolate(float(z)) / 1000.0
                     for z in z_centres[rs]], dtype=float)[:, None]   # (z,1)
    n_frames = frames.shape[0]

    # Pass 1: time averages of the margin field and of the density.
    margin_sum = np.zeros((rs.stop - rs.start, cs.stop - cs.start))
    dens_sum = np.zeros_like(margin_sum)
    for i in range(n_frames):
        margin_sum += frames[i, field_i, rs, cs] - e_th
        dens_sum += frames[i, elec_i, rs, cs]
    margin_bar = margin_sum / n_frames
    dens_bar = dens_sum / n_frames

    # Pass 2: the three weighted means.
    out = {k: [] for k in ("weight_arb", "m_weighted_kvpm", "m_frozen_field_kvpm",
                           "m_frozen_packet_kvpm", "mean_r_m", "mean_z_m_msl")}
    r_grid = r_centres[cs][None, :]
    z_grid = z_centres[rs][:, None]
    denom_bar = float((dens_bar * vol).sum())
    for i in range(n_frames):
        dens = frames[i, elec_i, rs, cs]
        margin = frames[i, field_i, rs, cs] - e_th
        w = dens * vol
        tot = float(w.sum())
        out["weight_arb"].append(tot)
        if tot <= 0.0:
            for k in ("m_weighted_kvpm", "m_frozen_field_kvpm",
                      "m_frozen_packet_kvpm", "mean_r_m", "mean_z_m_msl"):
                out[k].append(float("nan"))
            continue
        out["m_weighted_kvpm"].append(float((w * margin).sum() / tot))
        out["m_frozen_field_kvpm"].append(float((w * margin_bar).sum() / tot))
        out["m_frozen_packet_kvpm"].append(
            float((dens_bar * vol * margin).sum() / denom_bar))
        out["mean_r_m"].append(float((w * r_grid).sum() / tot))
        out["mean_z_m_msl"].append(float((w * z_grid).sum() / tot))
    return {
        "time_s": np.array([float(r["time_s"]) for r in frame_meta]),
        "step": [int(float(r["step"])) for r in frame_meta],
        "r_max_m": float(r_max_m),
        "threshold_stp_kv_per_m": float(threshold_stp_kv_per_m),
        **{k: np.array(v) for k, v in out.items()},
    }


def write_gain_weighted_series(
    series: dict[str, Any] | list[dict[str, Any]], path: Path
) -> None:
    all_series = [series] if isinstance(series, dict) else list(series)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(GAIN_WEIGHTED_HEADER)
        for one in all_series:
            for i, time_s in enumerate(one["time_s"]):
                writer.writerow([
                    repr(float(time_s)), one["step"][i],
                    repr(one["r_max_m"]), repr(one["threshold_stp_kv_per_m"]),
                    repr(float(one["weight_arb"][i])),
                    repr(float(one["m_weighted_kvpm"][i])),
                    repr(float(one["m_frozen_field_kvpm"][i])),
                    repr(float(one["m_frozen_packet_kvpm"][i])),
                    repr(float(one["mean_r_m"][i])),
                    repr(float(one["mean_z_m_msl"][i])),
                ])


GAIN_PROFILE_NPZ = "gain_profile.npz"


def write_gain_profile(series: dict[str, Any], path: Path) -> None:
    """z-resolved super-threshold integrand, one row per frame.

    S(t) alone says the gain modulates but not WHERE, and "where" is the
    discriminator: a disturbance that propagates through the column with a
    phase tilt in z is transport, while one that switches on across the whole
    column at once is local -- or numerical.  A scalar cannot tell those
    apart, so this keeps the altitude axis.  npz, not csv: it is a 2-D array
    (~1.5 MB float32) and a csv of it would be 20x larger and unreadable.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        path,
        time_s=series["time_s"].astype(np.float64),
        step=np.asarray(series["step"], dtype=np.int64),
        altitude_m_msl=series["altitude_m_msl"].astype(np.float64),
        e_th_kvpm=series["e_th_kvpm"].astype(np.float64),
        margin_kvpm=series["margin_kvpm"].astype(np.float32),
        r_max_m=float(series["r_max_m"]),
        threshold_stp_kv_per_m=float(series["threshold_stp_kv_per_m"]),
        dz_m=float(series["dz_m"]),
    )


def write_gain_integral_series(
    series: dict[str, Any] | list[dict[str, Any]], path: Path
) -> None:
    all_series = [series] if isinstance(series, dict) else list(series)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(GAIN_INTEGRAL_HEADER)
        for one in all_series:
            for index, time_s in enumerate(one["time_s"]):
                writer.writerow([
                    repr(float(time_s)),
                    one["step"][index],
                    repr(one["r_max_m"]),
                    repr(one["threshold_stp_kv_per_m"]),
                    repr(float(one["s_efolds"][index])),
                    repr(float(one["l_super_m"][index])),
                    repr(float(one["m_signed_kvpm"][index])),
                    repr(float(one["band_mean_abs_e_kvpm"][index])),
                ])


def write_channel_field_series(
    series: dict[str, Any] | list[dict[str, Any]], path: Path
) -> None:
    """Write one or several channel series to ONE csv.

    Several radii land in the same file rather than one file per radius
    because ``r_max_m`` is already a per-row column: a consumer selects a
    radius by filtering, and the alternative (encoding the radius in the
    filename) invents a second place for the same number.  Writing them
    together is also what makes a radius SCAN affordable -- the frame stream
    is read once for every radius instead of once per radius.
    """
    all_series = [series] if isinstance(series, dict) else list(series)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(CHANNEL_FIELD_HEADER)
        for one in all_series:
            for index, time_s in enumerate(one["time_s"]):
                writer.writerow([
                    repr(float(time_s)),
                    one["step"][index],
                    repr(one["r_max_m"]),
                    repr(one["z_lo_m_msl"]),
                    repr(one["z_hi_m_msl"]),
                    one["cell_count"],
                    repr(float(one["mean_abs_e_kvpm"][index])),
                    repr(float(one["volume_m3"])),
                ])


def slab_label(band: dict[str, Any], species: str) -> tuple[str, str]:
    """(title stem, y-axis label) for a slab curve, built once.

    The figure and the video strip both draw these series, and both were
    formatting the same sentence from the same fields -- two copies that had
    already drifted ("mesh rows" vs "rows") before this existed.
    """
    noun = "photons" if species == "photon" else "electrons"
    return (
        f"source lightcurve: N {noun} E >= 1 MeV in the "
        f"{band['band_altitude_m_msl'] / 1e3:g} km MSL "
        f"+/-{band['band_half_width_m']:g} m slab, "
        f"r <= {band['band_r_max_m'] / 1e3:g} km "
        f"({band['band_cell_count']} rows",
        f"N {noun} in slab",
    )


def write_band_series(series: dict[str, Any], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(BAND_HEADER)
        for index, time_s in enumerate(series["time_s"]):
            writer.writerow(
                [
                    repr(float(time_s)),
                    series["step"][index],
                    repr(series["band_altitude_m_msl"]),
                    repr(series["band_half_width_m"]),
                    repr(series["band_r_max_m"]),
                    series["band_cell_count"],
                    repr(float(series["n_ge1MeV_real"][index])),
                ]
            )


def load_band_series(capture_dir: Path, species: str) -> dict[str, Any] | None:
    """Read a written series back, or None when the capture has none.

    None is a normal answer -- captures reduced before this existed, and any
    capture whose extractor has not been run yet -- so consumers degrade to a
    labelled empty panel or a dropped strip instead of failing.
    """
    path = Path(capture_dir) / "rrea_video" / BAND_SPECIES[species][1]
    if not path.exists():
        return None
    with open(path, newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        return None
    missing = [name for name in BAND_HEADER if name not in rows[0]]
    if missing:
        raise SystemExit(f"{path} is missing columns {missing}")
    return {
        "time_s": np.array([float(row["time_s"]) for row in rows]),
        "n_ge1MeV_real": np.array(
            [float(row["n_ge1MeV_real"]) for row in rows]),
        "band_altitude_m_msl": float(rows[0]["band_altitude_m_msl"]),
        "band_half_width_m": float(rows[0]["band_half_width_m"]),
        "band_r_max_m": float(rows[0]["band_r_max_m"]),
        "band_cell_count": int(rows[0]["band_cell_count"]),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("capture_dir", type=Path)
    parser.add_argument("--species", choices=sorted(BAND_SPECIES), action="append",
                        help="repeatable; default is every species")
    parser.add_argument("--band-altitude-km-msl", type=float, default=None,
                        help="override the species default (see BAND_SPECIES)")
    parser.add_argument("--band-half-width-m", type=float,
                        default=DEFAULT_BAND_HALF_WIDTH_M)
    parser.add_argument("--band-r-max-m", type=float,
                        default=DEFAULT_BAND_R_MAX_M,
                        help="radial cap on the slab; the achieved radius is "
                             "written into every row (see DEFAULT_BAND_R_MAX_M)")
    parser.add_argument(
        "--channel-field", action="store_true",
        help="also reduce the volume-mean |E| inside the avalanche channel "
             "(writes " + CHANNEL_FIELD_CSV + "); this is the only local way "
             "to see a channel-confined field modulation, which the reduced "
             "CSV's whole-domain mean dilutes away")
    parser.add_argument(
        "--channel-r-max-m", type=float, nargs="+", default=[150.0],
        help="repeatable in ONE run: several radii share the single frame-stream "
             "read, which is what the reduction actually costs. A scan is the "
             "only way to tell a channel-confined field modulation from one "
             "diluted by too WIDE a cylinder -- the same dilution that blurs "
             "the reduced CSV's field_fraction_mean_accel_region")
    parser.add_argument("--channel-z-lo-km-msl", type=float, default=10.887)
    parser.add_argument("--channel-z-hi-km-msl", type=float, default=13.136)
    parser.add_argument(
        "--gain-integral", action="store_true",
        help="also reduce the super-threshold gain integral S = int max(E-E_th,0) dz "
             "/ 7300 over the same cylinder (writes " + GAIN_INTEGRAL_CSV + "). "
             "S is what the avalanche actually responds to: because it is "
             "RECTIFIED, a mean-preserving redistribution in z modulates it while "
             "leaving the band mean |E| flat, so a flat channel mean does NOT imply "
             "a flat gain")
    parser.add_argument(
        "--gain-threshold-stp-kv-per-m", type=float, nargs="+", default=[284.0, 276.0],
        help="RREA onset at STP; both project thresholds by default")
    parser.add_argument(
        "--gain-weighted", action="store_true",
        help="reduce the ELECTRON-DENSITY-WEIGHTED margin and its "
             "frozen-field/frozen-packet split (writes " + GAIN_WEIGHTED_CSV + "). "
             "Use a radius that actually contains the population -- the >=1 MeV "
             "electrons sit near mean_r ~ 2 km, so an on-axis cylinder measures "
             "gain where they are not. Two passes over the frame stream")
    parser.add_argument(
        "--gain-profile", action="store_true",
        help="also write the z-RESOLVED margin cube (" + GAIN_PROFILE_NPZ + ") for "
             "the first radius/threshold. S(t) says the gain modulates but not "
             "where; a phase tilt in z means the disturbance PROPAGATES "
             "(transport), no tilt means it switches across the column at once "
             "(local, or numerical)")
    args = parser.parse_args()

    frames, frame_meta, capture_meta, _render_map = load_frames(args.capture_dir)
    if args.channel_field:
        all_series = [
            channel_field_series(
                frames, frame_meta, capture_meta,
                r_max_m=r_max,
                z_lo_m_msl=args.channel_z_lo_km_msl * 1e3,
                z_hi_m_msl=args.channel_z_hi_km_msl * 1e3,
            )
            for r_max in args.channel_r_max_m
        ]
        path = args.capture_dir / "rrea_video" / CHANNEL_FIELD_CSV
        write_channel_field_series(all_series, path)
        for series in all_series:
            means = series["mean_abs_e_kvpm"]
            print(
                f"wrote {path}: {means.size} frames, channel "
                f"r<={series['r_max_m']:g} m, "
                f"{series['z_lo_m_msl'] / 1e3:g}-{series['z_hi_m_msl'] / 1e3:g} km MSL "
                f"({series['cell_count']} cells, {series['volume_m3']:.4g} m^3), "
                f"mean |E| {means.min():.4g}-{means.max():.4g} kV/m"
                if means.size else f"wrote {path}: no frames"
            )
    if args.gain_weighted:
        weighted = [
            gain_weighted_series(
                frames, frame_meta, capture_meta, r_max_m=r_max,
                z_lo_m_msl=args.channel_z_lo_km_msl * 1e3,
                z_hi_m_msl=args.channel_z_hi_km_msl * 1e3,
                threshold_stp_kv_per_m=e_th)
            for r_max in args.channel_r_max_m
            for e_th in args.gain_threshold_stp_kv_per_m
        ]
        path = args.capture_dir / "rrea_video" / GAIN_WEIGHTED_CSV
        write_gain_weighted_series(weighted, path)
        for one in weighted:
            mw = one["m_weighted_kvpm"]
            print(
                f"wrote {path}: r<={one['r_max_m']:g} m, "
                f"E_th(STP)={one['threshold_stp_kv_per_m']:g} | "
                f"weighted margin {np.nanmin(mw):.4g} to {np.nanmax(mw):.4g} kV/m | "
                f"population mean_r {np.nanmean(one['mean_r_m']):.0f} m, "
                f"mean_z {np.nanmean(one['mean_z_m_msl']):.0f} m MSL")

    if args.gain_integral:
        all_series = [
            gain_integral_series(
                frames, frame_meta, capture_meta,
                r_max_m=r_max,
                z_lo_m_msl=args.channel_z_lo_km_msl * 1e3,
                z_hi_m_msl=args.channel_z_hi_km_msl * 1e3,
                threshold_stp_kv_per_m=e_th,
            )
            for r_max in args.channel_r_max_m
            for e_th in args.gain_threshold_stp_kv_per_m
        ]
        path = args.capture_dir / "rrea_video" / GAIN_INTEGRAL_CSV
        write_gain_integral_series(all_series, path)
        if args.gain_profile:
            # One cube only: the z-structure question does not need a radius or
            # threshold sweep, and each cube is ~1.5 MB.
            profile_path = args.capture_dir / "rrea_video" / GAIN_PROFILE_NPZ
            write_gain_profile(all_series[0], profile_path)
            cube = all_series[0]["margin_kvpm"]
            print(
                f"wrote {profile_path}: {cube.shape[0]} frames x {cube.shape[1]} "
                f"altitudes, r<={all_series[0]['r_max_m']:g} m, "
                f"E_th(STP)={all_series[0]['threshold_stp_kv_per_m']:g} kV/m, "
                f"margin {cube.min():.4g} to {cube.max():.4g} kV/m")
        for series in all_series:
            s, l = series["s_efolds"], series["l_super_m"]
            # Frame 0 is the unscreened ambient profile, so it is a free
            # calibration of the whole reduction: print it rather than trust it.
            print(
                f"wrote {path}: r<={series['r_max_m']:g} m, "
                f"E_th(STP)={series['threshold_stp_kv_per_m']:g} kV/m, "
                f"{s.size} frames | S {s.min():.4g}-{s.max():.4g} e-folds "
                f"(frame0 {s[0]:.4g}) | L_super {l.min():.4g}-{l.max():.4g} m "
                f"(frame0 {l[0]:.4g}) | band mean |E| frame0 "
                f"{series['band_mean_abs_e_kvpm'][0]:.4g} kV/m"
                if s.size else f"wrote {path}: no frames"
            )

    for species in (args.species or sorted(BAND_SPECIES)):
        series = band_series(
            frames, frame_meta, capture_meta, species=species,
            altitude_m_msl=(None if args.band_altitude_km_msl is None
                            else args.band_altitude_km_msl * 1e3),
            half_width_m=args.band_half_width_m,
            r_max_m=args.band_r_max_m,
        )
        path = args.capture_dir / "rrea_video" / BAND_SPECIES[species][1]
        write_band_series(series, path)
        counts = series["n_ge1MeV_real"]
        peak = int(np.argmax(counts)) if counts.size else 0
        print(
            f"wrote {path}: {counts.size} frames, {species} slab "
            f"{series['band_altitude_m_msl'] / 1e3:g} km MSL "
            f"+/-{series['band_half_width_m']:g} m, "
            f"r<={series['band_r_max_m']:g} m "
            f"({series['band_cell_count']} mesh rows), peak "
            f"{counts[peak]:.3e} at t = {series['time_s'][peak] * 1e6:.2f} us"
            if counts.size else f"wrote {path}: no frames"
        )


if __name__ == "__main__":
    main()
