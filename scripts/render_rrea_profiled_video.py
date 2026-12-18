#!/usr/bin/env python3
"""Render compact RREA profiled-video frames to one high-quality MP4."""

from __future__ import annotations

import argparse
import csv
import json
import math
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any, Iterable, NamedTuple

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view

from rrea_cloud_scattering import OBSERVER_ALTITUDE_M_MSL, emission_weighted_altitude
from rrea_run_support import C, VIDEO_DISPLAY_DOMAIN_FRACTION
from rrea_video_stream import VIDEO_V4_FORMAT, decode_v4_frame


# Pooled samples retained per colour-limit accumulator (see compute_limits).
# 8e6 resolves the 99.7th percentile far finer than the +0.2 dex pad the
# window itself applies while bounding memory independently of capture length.
LIMITS_SAMPLE_BUDGET = 8_000_000
# Title tag: a run whose N(>=1 MeV) peaks below this count is a weak TGF.
WEAK_TGF_PEAK_ENERGETIC_WEIGHT = 1.0e16


def load_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def load_frame_metadata(path: Path) -> list[dict[str, Any]]:
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        raise SystemExit(f"no frame metadata rows found: {path}")
    return rows


def require_video_metadata(capture_meta: dict[str, Any]) -> tuple[str, ...]:
    """The frame arrays, in stream order, of a video-v4 capture."""
    if capture_meta.get("format") != VIDEO_V4_FORMAT:
        raise SystemExit(
            f"video renderer requires {VIDEO_V4_FORMAT}; "
            f"got {capture_meta.get('format')!r}"
        )
    return tuple(capture_meta["arrays_per_frame"])


class CompressedFrameStream:
    """Lazy [frame, array, z, r] view over a video-v4 stream.

    v4 frames are individually deflated and variable length, so they cannot be
    memory-mapped as one array.  This presents the same indexing surface the
    render loop already uses and inflates one frame at a time, keeping the most
    recent few: the loop walks frames in order and touches several arrays of the
    same frame per iteration, so a tiny cache removes essentially all repeats.
    """

    def __init__(
        self,
        path: Path,
        frame_meta: list[dict[str, Any]],
        *,
        n_arrays: int,
        nz: int,
        nr: int,
        cache: int = 2,
    ) -> None:
        self._path = path
        self._n_arrays, self._nz, self._nr = n_arrays, nz, nr
        self._raw_bytes = n_arrays * nz * nr * 4
        self._cache: dict[int, np.ndarray] = {}
        self._cache_max = max(1, cache)
        self._index: list[tuple[int, int]] = []
        for row_number, row in enumerate(frame_meta, start=2):
            try:
                self._index.append(
                    (int(row["byte_offset"]), int(row["byte_length"]))
                )
            except (KeyError, TypeError, ValueError) as exc:
                raise SystemExit(
                    f"{path}: video-v4 frame metadata row {row_number} lacks a "
                    f"usable byte_offset/byte_length ({exc})"
                ) from exc
        self.shape = (len(self._index), n_arrays, nz, nr)
        # Array consumers inspect these before indexing.
        self.ndim = 4
        self.dtype = np.dtype("<f4")

    def __len__(self) -> int:
        return len(self._index)

    def _frame(self, index: int) -> np.ndarray:
        cached = self._cache.get(index)
        if cached is not None:
            return cached
        offset, length = self._index[index]
        with self._path.open("rb") as handle:
            handle.seek(offset)
            blob = handle.read(length)
        if len(blob) != length:
            raise SystemExit(
                f"{self._path}: frame {index} is truncated "
                f"({len(blob)} of {length} bytes at offset {offset})"
            )
        values = np.frombuffer(
            decode_v4_frame(blob, expected_bytes=self._raw_bytes), dtype="<f4"
        ).reshape(self._n_arrays, self._nz, self._nr)
        if len(self._cache) >= self._cache_max:
            self._cache.pop(next(iter(self._cache)))
        self._cache[index] = values
        return values

    def __getitem__(self, key):
        if not isinstance(key, tuple):
            return self._frame(int(key))
        return self._frame(int(key[0]))[key[1:]]


def load_frames(input_dir: Path) -> tuple[np.ndarray, list[dict[str, Any]], dict[str, Any], dict[str, Any]]:
    video_dir = input_dir / "rrea_video"
    raw_path = video_dir / "video_frames.bin"
    render_map_path = input_dir / "video_render_map.json"
    if not raw_path.exists():
        raise SystemExit(f"no video_frames.bin below {input_dir}; rerun capture")
    capture_meta = load_json(video_dir / "video_capture_metadata.json")
    frame_meta = load_frame_metadata(video_dir / "video_frame_metadata.csv")
    arrays = require_video_metadata(capture_meta)
    # A live capture's frame stream can be one frame ahead of its metadata;
    # the index covers only frames with a metadata row.
    frames = CompressedFrameStream(
        raw_path, frame_meta, n_arrays=len(arrays),
        nz=int(capture_meta["nz"]), nr=int(capture_meta["nr"]))
    return frames, frame_meta, capture_meta, load_json(render_map_path)


def gaussian_kernel1d(sigma: float) -> np.ndarray:
    if sigma <= 0.0:
        return np.array([1.0], dtype=float)
    radius = max(1, int(math.ceil(3.0 * sigma)))
    x = np.arange(-radius, radius + 1, dtype=float)
    kernel = np.exp(-(x * x) / (2.0 * sigma * sigma))
    kernel /= kernel.sum()
    return kernel


def smooth2d(values: np.ndarray, sigma: float) -> np.ndarray:
    if sigma <= 0.0:
        return values
    kernel = gaussian_kernel1d(sigma)
    radius = kernel.size // 2
    # Separable convolution with mirrored edges.  The r = 0 edge is a symmetry
    # axis, so the mirror is exact there; zero padding darkened the axis
    # column by ~21% at sigma = 0.7.
    padded = np.pad(values, ((0, 0), (radius, radius)), mode="symmetric")
    out = sliding_window_view(padded, kernel.size, axis=1) @ kernel
    padded = np.pad(out, ((radius, radius), (0, 0)), mode="symmetric")
    return sliding_window_view(padded, kernel.size, axis=0) @ kernel


def robust_limits(values: np.ndarray) -> tuple[float, float]:
    finite = values[np.isfinite(values)]
    if finite.size == 0:
        return 0.0, 1.0
    lo = float(np.nanpercentile(finite, 0.5))
    hi = float(np.nanpercentile(finite, 99.5))
    if not math.isfinite(lo) or not math.isfinite(hi) or hi <= lo:
        lo, hi = float(np.nanmin(finite)), float(np.nanmax(finite) + 1.0)
    return lo, hi


def crop_columns(capture_meta: dict[str, Any], r_max_display_m: float | None) -> tuple[slice, list[float]]:
    nr = int(capture_meta["nr"])
    r_min = float(capture_meta["r_min_m"])
    r_max = float(capture_meta["r_max_m"])
    dr = (r_max - r_min) / nr
    requested_r_max = r_max if r_max_display_m is None else min(r_max, float(r_max_display_m))
    if requested_r_max <= r_min:
        raise SystemExit("display radius must exceed captured r_min")
    last_col = int(math.ceil((requested_r_max - r_min) / dr))
    last_col = max(1, min(nr, last_col))
    extent_r_max = r_min + last_col * dr
    z_min = float(capture_meta["z_min_m"])
    z_max = float(capture_meta["z_max_m"])
    altitude0_km = float(capture_meta["altitude_msl_at_z0_m"]) / 1000.0
    extent = [r_min, extent_r_max, altitude0_km + z_min / 1000.0, altitude0_km + z_max / 1000.0]
    return slice(0, last_col), extent


def display_array(values: np.ndarray, *, symmetric_radius_display: bool) -> np.ndarray:
    if not symmetric_radius_display:
        return values
    return np.concatenate((values[:, ::-1], values), axis=1)


def field_profile_curves(
    values: np.ndarray,
    *,
    symmetric_radius_display: bool,
) -> tuple[np.ndarray, np.ndarray]:
    """Return (row mean, user-labelled r=0 slice) of displayed |E|(z,r).

    The mean is the unweighted average of each displayed image row: a chord
    through the axis out to the display radius, NOT an area (r dr) average,
    and it changes with the display crop.  The captured field is
    cell-centred, so the ``r = 0`` curve is the first radial cell. In a
    mirrored display it is the centre-right column.
    """
    field = np.asarray(values, dtype=float)
    if field.ndim != 2 or field.shape[1] == 0:
        raise ValueError("field profile input must be a nonempty 2-D array")
    axis_column = field.shape[1] // 2 if symmetric_radius_display else 0
    return np.nanmean(field, axis=1), field[:, axis_column]


def field_profile_x_max(*profiles: np.ndarray) -> float:
    """One fixed |E| scale with 50% headroom for every profile curve."""
    finite = [
        values[np.isfinite(values)]
        for values in (np.asarray(profile, dtype=float) for profile in profiles)
    ]
    finite = [values for values in finite if values.size]
    peak = max((float(np.max(values)) for values in finite), default=0.0)
    return 1.5 * peak if peak > 0.0 else 1.0


def display_extent_and_xlabel(
    extent: list[float],
    *,
    symmetric_radius_display: bool,
) -> tuple[list[float], str]:
    if not symmetric_radius_display:
        return extent, "radius r (m)"
    if abs(extent[0]) > 1.0e-12:
        raise SystemExit("symmetric radius display requires captured/cropped r_min = 0")
    return [-extent[1], extent[1], extent[2], extent[3]], "mirrored horizontal coordinate (m)"


def frame_array_indices(capture_meta: dict[str, Any], frames: np.ndarray) -> dict[str, int]:
    """Index of each physical grid, by name: a position never stands in for a name.

    Photon and positron grids use the electrons' energy threshold; they are
    not total-population grids."""
    arrays = list(require_video_metadata(capture_meta))
    wanted = {"electron": "n_energetic_e_ge_threshold_m3", "positive_ion": "n_positive_ion_m3",
              "photon": "n_photon_ge_threshold_m3", "positron": "n_positron_ge_threshold_m3",
              "field": "abs_E_kVpm"}
    # Charge-pocket captures add the charge; captures begun since 2026-12-18 the low-energy electrons.
    optional = {"charge": "rho_C_m3", "low_e": "n_low_e_m3"}
    if (frames.ndim != 4 or frames.shape[1] != len(arrays)
            or sorted(set(arrays) - set(optional.values())) != sorted(wanted.values())):
        raise SystemExit(f"frames {frames.shape} with arrays {arrays} break the frame contract")
    return {key: arrays.index(name) for key, name in wanted.items()} | {
        key: arrays.index(name) if name in arrays else None for key, name in optional.items()}


class DensityPanel(NamedTuple):
    source: str    # frame_array_indices key holding the grid
    title: str
    quantity: str  # colourbar reads "log10 <quantity> density (m^-3)"
    cmap: str
    signed: bool = False  # linear nC m^-3 on a symmetric scale instead of log10


# Every density panel renders identically (log10 of a per-volume density), so
# they share one code path rather than each growing a slot of its own -- but
# labels and colours travel with each source key to prevent cross-species
# mislabelling.
# Only the ion and low-energy electron grids are unthresholded: photon/positron
# are the >= 1 MeV populations, the same cut as the electron map.
#
# One species, one perceptually uniform, colourblind-safe ramp: magma
# (energetic electrons, below), inferno, plasma, viridis and cividis.  They
# share a near-black low end, so an empty panel looks the same in all of them.
DENSITY_PANELS = {
    "low_e": DensityPanel(
        "low_e", "Low-energy electrons on AMReX mesh", "low-energy electron", "inferno"),
    "ion": DensityPanel(
        "positive_ion", "Positive ions on AMReX mesh", "positive ion", "plasma"),
    "photon": DensityPanel(
        "photon", "Photons, E >= 1 MeV", "photon", "viridis"),
    "positron": DensityPanel(
        "positron", "Positrons, E >= 1 MeV", "positron", "cividis"),
    # eps0 div E: the charge pockets plus the discharge's screening charge.
    "charge": DensityPanel(
        "charge", "Charge density, eps0 div E", "charge", "RdBu_r", signed=True),
}


def map_grid(indices: dict[str, int | None], density_panels: list[str] | None) -> list[list[str]]:
    """Two rows of maps (six make 3x2, seven or eight 4x2): energetic electrons,
    by default the low-energy electrons beside the ions and charge, the >= 1 MeV
    photons and positrons, |E| and the field fraction; unrecorded maps drop out."""
    if density_panels is None:
        density_panels = [kind for kind in ("low_e", "ion", "charge", "photon", "positron")
                          if indices[DENSITY_PANELS[kind].source] is not None]
    missing = [kind for kind in density_panels if indices[DENSITY_PANELS[kind].source] is None]
    if missing:
        raise SystemExit(f"--density-panels {','.join(missing)}: this capture did not record them")
    ordered = ["electron", *density_panels, "abs", "fraction"]
    ncols = math.ceil(len(ordered) / 2)
    return [ordered[start:start + ncols] for start in range(0, len(ordered), ncols)]


def parse_density_panels(text: str) -> list[str]:
    kinds = [item.strip() for item in text.split(",") if item.strip()]
    unknown = [kind for kind in kinds if kind not in DENSITY_PANELS]
    if unknown:
        raise SystemExit(
            f"--density-panels: unknown {unknown}; choose from {sorted(DENSITY_PANELS)}")
    return kinds


def iter_cropped_arrays(
    frames: np.ndarray,
    indices: dict[str, int | None],
    r_slice: slice,
    *,
    electron_smooth_sigma: float,
    field_smooth_sigma: float,
) -> Iterable[tuple[np.ndarray, dict[str, np.ndarray], np.ndarray]]:
    electron_index = int(indices["electron"])
    field_index = int(indices["field"])
    density_indices = {kind: indices[panel.source] for kind, panel in DENSITY_PANELS.items()
                       if indices.get(panel.source) is not None}
    for frame_index in range(frames.shape[0]):
        electron = np.asarray(frames[frame_index, electron_index, :, r_slice], dtype=float)
        field = np.asarray(frames[frame_index, field_index, :, r_slice], dtype=float)
        densities = {
            kind: smooth2d(
                np.asarray(frames[frame_index, source, :, r_slice], dtype=float),
                electron_smooth_sigma)
            for kind, source in density_indices.items()
        }
        electron = smooth2d(electron, electron_smooth_sigma)
        field = smooth2d(field, field_smooth_sigma)
        yield electron, densities, field


def compute_limits(
    frames: np.ndarray,
    indices: dict[str, int | None],
    r_slice: slice,
    *,
    electron_smooth_sigma: float,
    field_smooth_sigma: float,
) -> tuple[
    tuple[float, float],
    dict[str, tuple[float, float]],
    tuple[float, float],
    tuple[float, float],
    float,
]:
    electron_logs: list[np.ndarray] = []
    density_logs: dict[str, list[np.ndarray]] = {kind: [] for kind in DENSITY_PANELS}
    field_values: list[np.ndarray] = []
    fraction_values: list[np.ndarray] = []
    field_profile_limit_kvpm = 1.0
    initial_field = None
    # Only percentiles come out of this pass, so a fixed sample budget makes its
    # memory independent of frame count.  Sampling, not
    # binning: a fixed-range histogram would quantise |fraction-1| against its
    # own 1e-6 clamp and visibly distort the fraction panel in the quiet regime,
    # while decimation is unbiased and has no resolution floor.
    nframes = max(1, int(frames.shape[0]))
    ncols = len(range(*r_slice.indices(int(frames.shape[3]))))
    per_frame_budget = max(1, LIMITS_SAMPLE_BUDGET // nframes)

    def thin(values: np.ndarray) -> np.ndarray:
        if values.size > per_frame_budget:
            keep = -(-values.size // per_frame_budget)
            # The flatten is z-major/r-minor, so a stride sharing a factor with
            # the row length would resample the same r-columns on every row.
            while ncols > 1 and math.gcd(keep, ncols) != 1:
                keep += 1
            values = values[::keep]
        # Anything that is still a view -- a strided sample, or a ravel of the
        # frame -- would pin its whole frame-sized base array in the list and
        # defeat the budget entirely.  Only materialise in that case.
        return values if values.base is None else values.copy()

    for electron, densities, field in iter_cropped_arrays(
        frames,
        indices,
        r_slice,
        electron_smooth_sigma=electron_smooth_sigma,
        field_smooth_sigma=field_smooth_sigma,
    ):
        positive = electron[electron > 0.0]
        if positive.size:
            electron_logs.append(thin(np.log10(positive)))
        for kind, grid in densities.items():
            if DENSITY_PANELS[kind].signed:
                density_logs[kind].append(thin(np.abs(grid.ravel()) * 1.0e9))
                continue
            grid_positive = grid[grid > 0.0]
            if grid_positive.size:
                density_logs[kind].append(thin(np.log10(grid_positive)))
        field_values.append(thin(field.ravel()))
        profile_mean, profile_axis = field_profile_curves(
            field, symmetric_radius_display=False)
        field_profile_limit_kvpm = max(
            field_profile_limit_kvpm,
            field_profile_x_max(profile_mean, profile_axis),
        )
        if initial_field is None:
            initial_field = np.array(field, copy=True)
        fraction_values.append(
            thin(field_for_panel(field, initial_field, "fraction").ravel()))
    # Anchor the color scale to the peak and show a bounded number of decades
    # below it. A plain low percentile can span 10+ decades and flatten the
    # useful structure into saturated blobs.
    def log_window(flat: np.ndarray, decades: float) -> tuple[float, float]:
        hi = float(np.nanpercentile(flat, 99.7)) + 0.2
        lo = max(float(np.nanpercentile(flat, 30.0)), hi - decades)
        return (lo, hi)

    # Release each accumulator before allocating the next concatenation.
    def drain(chunks: list[np.ndarray]) -> np.ndarray:
        flat = np.concatenate(chunks)
        chunks.clear()
        return flat

    # A population that is still empty (no photons yet) draws as an empty
    # panel on a fixed window rather than refusing the render.
    empty_window = (-3.0, 3.0)
    electron_limits = (log_window(drain(electron_logs), 6.5)
                       if electron_logs else empty_window)
    def signed_window(flat: np.ndarray) -> tuple[float, float]:
        half = float(np.nanpercentile(flat, 99.7)) or 1.0
        return (-half, half)

    density_limits: dict[str, tuple[float, float]] = {
        kind: (empty_window if not logs else signed_window(drain(logs))
               if DENSITY_PANELS[kind].signed else log_window(drain(logs), 7.0))
        for kind, logs in density_logs.items()
    }
    field_limits = robust_limits(drain(field_values))
    fraction_flat = drain(fraction_values)
    if fraction_flat.size:
        delta_abs = np.abs(fraction_flat - 1.0)
        half_width = float(np.nanpercentile(delta_abs, 99.5))
        if not math.isfinite(half_width) or half_width <= 0.0:
            half_width = float(np.nanmax(delta_abs)) if delta_abs.size else 0.0
        # Use a symmetric scale around no-change.  This prevents a nearly
        # unchanged field from collapsing into one flat color while avoiding
        # wildly amplifying pure roundoff noise.
        half_width = min(max(half_width, 1.0e-6), 0.25)
    else:
        half_width = 1.0e-3
    fraction_limits = (1.0 - half_width, 1.0 + half_width)
    return (
        electron_limits,
        density_limits,
        field_limits,
        fraction_limits,
        field_profile_limit_kvpm,
    )


def output_name(
    r_max_display_m: float | None,
    fps: int,
    symmetric_radius_display: bool,
    panel_count: int,
) -> str:
    """Output filename, tagged with the display radius and panel count."""
    r_tag = "fullr" if r_max_display_m is None else f"r{int(round(r_max_display_m))}"
    if symmetric_radius_display:
        r_tag = f"sym{r_tag}"
    return f"profiled_rrea_combined_{r_tag}_{panel_count}panel_{fps}fps.mp4"


def apply_style():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.style.use("dark_background")
    return plt


def panel_config(
    panel: str,
    field_limits: tuple[float, float],
    fraction_limits: tuple[float, float],
) -> dict[str, Any]:
    if panel == "fraction":
        return {
            "label": "1 + (|E| - |E$_0$|) / max|E$_0$|",
            "title_prefix": (
                "Field change / peak ambient |E$_0$|, autoscaled around 1"),
            "limits": fraction_limits,
            "cmap": "coolwarm",
        }
    return {
        "label": "|E| (kV/m)",
        "title_prefix": "Electric-field magnitude |E|",
        "limits": field_limits,
        "cmap": "viridis",
    }


def draw_panel(axis, array, *, cmap, limits, extent):
    """One density or field image, on the contract every panel shares."""
    return axis.imshow(
        array, origin="lower", aspect="auto", extent=extent, cmap=cmap,
        vmin=limits[0], vmax=limits[1], interpolation="bilinear",
    )


def electron_log_for_plot(electron_density: np.ndarray) -> np.ma.MaskedArray:
    electron_masked = np.ma.masked_less_equal(electron_density, 0.0)
    return np.ma.log10(electron_masked)


def field_for_panel(field: np.ndarray, initial_field: np.ndarray, panel: str) -> np.ndarray:
    """Field grid as the named panel draws it. One definition, two callers.

    The fraction panel divides field change by the peak initial field, one
    scalar for the frame. This avoids division by near-zero ambient cells in
    the taper and field-free domain top; +1 centres it on no change.
    """
    if panel == "abs":
        return field
    # nanmax over a profile that is zero everywhere would still divide by a
    # positive number rather than produce inf.
    scale = max(float(np.nanmax(initial_field)), 1.0e-12)
    return 1.0 + (field - initial_field) / scale


def build_frame_plan(frames: list[dict[str, Any]], frame_meta: list[dict[str, Any]]) -> list[dict[str, Any]]:
    # The frames array and frame_meta are in WRITE order; the render map speaks
    # capture_index. The two differ while the capture is still in flight
    # (mid-run preview), so map capture_index -> row position and drop schedule
    # entries that were never captured; do not index positionally.
    row_by_capture_index = {
        int(row["capture_index"]): position for position, row in enumerate(frame_meta)
    }
    plan: list[dict[str, Any]] = []
    skipped = 0
    for mapping in frames:
        capture_index = int(mapping["capture_index"])
        position = row_by_capture_index.get(capture_index)
        if position is None:
            skipped += 1
            continue
        meta = frame_meta[position]
        plan.append(
            {
                "index": position,
                "time_us": float(meta["time_s"]) * 1.0e6,
                "n_view": float(meta["total_energetic_weight"]),
            }
        )
    if skipped:
        print(
            f"frame plan: skipped {skipped} scheduled frames without captured data "
            f"({len(plan)} rendered)",
            file=sys.stderr,
        )
    return plan


def capture_is_complete(
    render_map: dict[str, Any], frame_meta: list[dict[str, Any]]
) -> bool:
    """True when the LAST scheduled capture was actually written, i.e. the
    simulation reached the end of its frame schedule (a final render), as
    opposed to a mid-run preview snapshot of a still-running capture."""
    last_scheduled = max(int(mapping["capture_index"]) for mapping in render_map["frames"])
    captured = {int(row["capture_index"]) for row in frame_meta}
    return last_scheduled in captured


def start_ffmpeg_rawvideo(
    *,
    width: int,
    height: int,
    fps: int,
    crf: int,
    preset: str,
    output_path: Path,
) -> subprocess.Popen:
    ffmpeg = shutil.which("ffmpeg")
    if not ffmpeg:
        raise SystemExit("ffmpeg is required to render MP4 videos")
    cmd = [
        ffmpeg,
        "-y",
        "-loglevel",
        "warning",
        "-f",
        "rawvideo",
        "-pix_fmt",
        "rgba",
        "-s",
        f"{width}x{height}",
        "-framerate",
        str(fps),
        "-i",
        "-",
        "-c:v",
        "libx264",
        "-preset",
        preset,
        "-crf",
        str(crf),
        "-vf",
        "pad=ceil(iw/2)*2:ceil(ih/2)*2",
        "-pix_fmt",
        "yuv420p",
        "-movflags",
        "+faststart",
        str(output_path),
    ]
    return subprocess.Popen(cmd, stdin=subprocess.PIPE)


# The video's lightcurve strip uses the same band CSVs as the multiband figure,
# so the two deliverables cannot disagree.  The bands are per species and live
# in extract_rrea_band_series.BAND_SPECIES, not here, so there is one owner
# and no transcribed altitude to drift.
LIGHTCURVE_SPECIES = ("photon", "electron")
DEFAULT_LIGHTCURVE_SPECIES = "photon"


# A band series stopping short of the frames is stale. The tolerance is 1% of the
# rendered span, which absorbs the only legitimate shortfall (a live capture
# writing a frame or two between the reduction and the render) while rejecting
# staleness that would misinform.
LIGHTCURVE_STALE_FRACTION = 0.01


def sidecar_usable(name: str, times_s: np.ndarray | None,
                   frames_end_s: float | None) -> bool:
    """A frame-stream reduction (extract_rrea_band_series.py) drives a strip
    only when it exists and reaches the last frame drawn."""
    advice = " -- run scripts/extract_rrea_band_series.py on the capture host"
    if times_s is None:
        print(f"strip disabled: this capture has no {name}{advice}", file=sys.stderr)
        return False
    if frames_end_s is not None and len(times_s):
        end_s, span_s = float(times_s[-1]), frames_end_s - float(times_s[0])
        if span_s > 0.0 and frames_end_s - end_s > LIGHTCURVE_STALE_FRACTION * span_s:
            print(f"strip disabled: {name} stops at t={end_s * 1e6:.3f} us but "
                  f"the render draws frames to t={frames_end_s * 1e6:.3f} us{advice}",
                  file=sys.stderr)
            return False
    return True


def lightcurve_strip_series(
    input_dir: Path,
    species: str = DEFAULT_LIGHTCURVE_SPECIES,
    frames_end_s: float | None = None,
) -> tuple[np.ndarray, np.ndarray, str, str] | None:
    """Band population lightcurve for the strip panel.

    Returns (times_us, population, title, y_label), or None when the capture
    has no band series; a missing strip is not replaced with another quantity.

    ``frames_end_s`` is the last frame time this render will draw; pass it and
    a series that does not reach it is dropped too, for the same reason.
    """
    # Imported here, not at module scope: extract_rrea_band_series imports
    # load_frames from THIS module, so a top-level import would close the cycle.
    from extract_rrea_band_series import (
        BAND_SPECIES,
        load_band_series,
        band_label,
    )

    band = load_band_series(input_dir, species)
    if not sidecar_usable(BAND_SPECIES[species][3],
                          None if band is None else band["time_s"], frames_end_s):
        return None
    title, y_label = band_label(band, species)
    return (
        band["time_s"] * 1.0e6,
        band["n_ge1MeV_real"],
        f"{title}, linear)",
        y_label,
    )


# Bottom-strip curves, label -> colour; the optical blue/red and the
# lightcurve cyan are not reused.
# Strip text and line sizes: legible when the ~8K frame is shown on a 1080p-1440p
# screen, a quarter to a third of its pixels.
STRIP_FONT = 22
STRIP_LW = 3.0
CURRENT_STRIP_COLOURS = {
    "total": "#ffffff",
    "low-energy electrons": "#ffb74d",
    "ions": "#81c784",
    "tracked (runaway) electrons": "#ce93d8",
}


def current_strip_series(
    input_dir: Path, frames_end_s: float | None = None,
) -> tuple[np.ndarray, dict[str, np.ndarray], str] | None:
    """|Vertical current moment| per carrier for the bottom strip [kA km], and
    how the fluid moment was split.

    Total is the moment Ampere's law is sourced from; positrons are omitted.
    Pocket captures record the fluid moment's electron share, so the ions are
    the remainder. Older captures sum both carriers into one fluid moment:
    their ions come from extract_rrea_band_series.ion_current_row_moments_A_m
    and the electrons are the remainder. None without either.
    """
    from compute_rrea_radio_waveform import load_reduced
    from extract_rrea_band_series import ION_CURRENT_FILE, load_ion_current_rows

    reduced = load_reduced(input_dir / "rrea_reduced.csv")
    t_s = reduced["time_s"]
    fluid = reduced["global_jz_fluid_A_m"]
    electron = reduced["global_jz_fluid_electron_A_m"]
    if np.all(np.isfinite(electron)):
        ion = np.abs(fluid - electron)
        electron = np.abs(electron)
        split = "the engine splits the fluid moment into low-energy electrons and ions"
    else:
        ions = load_ion_current_rows(input_dir)
        if not sidecar_usable(ION_CURRENT_FILE, None if ions is None else ions["time_s"],
                              frames_end_s):
            return None
        ion = np.interp(t_s, ions["time_s"], ions["row_moment_A_m"].sum(axis=1))
        electron = np.abs(fluid) - ion
        split = "fluid minus frame-estimated ions gives the low-energy electrons"
    curves = {
        "total": np.abs(reduced["maxwell_jz_moment_A_m"]),
        "low-energy electrons": electron,
        "ions": ion,
        "tracked (runaway) electrons": np.abs(reduced["global_jz_kinetic_e_A_m"]),
    }
    return t_s * 1e6, {name: values * 1e-6 for name, values in curves.items()}, split


def plane_current_strip_series(
    input_dir: Path, frames_end_s: float | None = None,
) -> tuple[np.ndarray, dict[str, np.ndarray], float] | None:
    """Largest current through a horizontal plane per carrier [kA], every row
    of rrea_video/current_profile.csv, and the slab height [m].

    A bin moment over its height is the mean current through the planes of
    that slab; each carrier's curve is its own maximum over altitude. The
    fluid bins use their real heights (fluid_profile_face_weights); the ion
    rows are put on the same faces (each mesh row half to each bounding face)
    and interpolated from frames to profile rows, so low-energy electrons are
    the fluid minus the ions slab by slab. None without the profile or a
    current ion file.
    """
    from compute_rrea_radio_waveform import fluid_profile_face_weights, load_current_profile
    from extract_rrea_band_series import ION_CURRENT_FILE, load_ion_current_rows

    ions = load_ion_current_rows(input_dir)
    if not sidecar_usable(ION_CURRENT_FILE, None if ions is None else ions["time_s"],
                          frames_end_s):
        return None
    path = input_dir / "rrea_video" / "current_profile.csv"
    if not path.exists():
        print(f"strip disabled: this capture has no {path.name}", file=sys.stderr)
        return None
    profile = load_current_profile(path)
    rows = ions["row_moment_A_m"]
    nz, nbins, slab = rows.shape[1], len(profile["z_centers_m"]), profile["slab_m"]
    weights = fluid_profile_face_weights(nz, nbins, profile["fluid_face_overlap"])
    face_height = np.full(nz + 1, slab * nbins / nz)
    face_height[[0, -1]] *= 0.5
    fluid_height = face_height @ weights
    faces = 0.5 * (np.pad(rows, ((0, 0), (1, 0))) + np.pad(rows, ((0, 0), (0, 1))))
    ion_frames = faces @ weights / fluid_height
    t_s = profile["time_s"]
    ion = np.column_stack([np.interp(t_s, ions["time_s"], ion_frames[:, b])
                           for b in range(nbins)])
    fluid = profile["jz_fluid_A_m"] / fluid_height
    charged = (profile["jz_kinetic_e_A_m"] + profile["jz_positron_A_m"]) / slab
    curves = {
        "total": np.abs(fluid + charged).max(axis=1),
        "low-energy electrons": (np.abs(fluid) - ion).max(axis=1),
        "ions": ion.max(axis=1),
        "tracked (runaway) electrons": np.abs(profile["jz_kinetic_e_A_m"]).max(axis=1) / slab,
    }
    return t_s * 1e6, {name: values * 1e-3 for name, values in curves.items()}, slab


def time_synced_strip_axes(parent: Any, names: list[str],
                           window_us: tuple[float, float]) -> dict[str, Any]:
    """Full-width bottom strips stacked on ONE time axis.

    sharex ties the strips together: zooming changes window_us for all of
    them at once, and no strip can get its own time scale. A series longer
    than the window (the millisecond cloud-scattered optical tail) is cut at
    its end. Every strip keeps its own tick labels; the time label sits under
    the bottom one.
    """
    axes = np.atleast_1d(parent.subplots(len(names), 1, sharex=True))
    for ax in axes:
        ax.tick_params(labelbottom=True, labelsize=STRIP_FONT - 2)
        ax.yaxis.get_offset_text().set_fontsize(STRIP_FONT - 2)
        ax.grid(alpha=0.2)
    axes[0].set_xlim(*window_us)
    axes[-1].set_xlabel("t (µs)", fontsize=STRIP_FONT)
    return dict(zip(names, axes, strict=True))


def draw_carrier_strip(ax, t_us: np.ndarray, curves: dict[str, np.ndarray], *,
                       title: str, unit: str) -> None:
    """One log-scale carrier strip: three decades below the total's peak."""
    for name, values in curves.items():
        ax.plot(t_us, np.where(values > 0.0, values, np.nan),
                lw=STRIP_LW, color=CURRENT_STRIP_COLOURS[name], label=name)
    peak = float(np.nanmax(curves["total"]))
    ax.set_yscale("log")
    ax.set_ylim(1e-3 * peak, 2.0 * peak)
    ax.set_ylabel(unit, fontsize=STRIP_FONT)
    ax.set_title(title, fontsize=STRIP_FONT)
    ax.legend(loc="upper left", fontsize=STRIP_FONT - 2, ncol=4)


def optical_strip_series(
    input_dir: Path,
    cloud_scattering: bool = False,
    observer_alt_m: float = OBSERVER_ALTITUDE_M_MSL,
    cloud_photons: int = 1_000_000,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, str, str] | None:
    """337.1 / 777.4 nm optical series for the video's strip panel.

    Reuses compute_rrea_optical_emissions.optical_series on the capture
    directory's own CSV. Returns (times_us, blue_337, red_777, title, y_unit)
    or None when the capture has no reduced CSV.
    Presentation: 337 = degradation term (the solid curve of the figures),
    777 = x/3-band center; the strip is drawn on a LINEAR y scale.

    With cloud_scattering the panel switches from source rate (ph/s) to the
    irradiance an observer at observer_alt_m actually records (mW/m^2) after
    cloudscat transport, which is a different quantity on a different scale --
    the title and y unit travel with the series so they cannot disagree.
    CloudScat gives observer-arrival time; subtracting the direct light-travel
    time (z_observer - z_source)/c from the emission-weighted source altitude
    puts it on the source-time axis every strip shares, as the radio figure
    does, so any later light is in-cloud scattering delay.
    """
    try:
        from compute_rrea_optical_emissions import (
            optical_series, scattered_irradiance)
    except ImportError as exc:
        print(f"optical panel disabled (import failed: {exc})", file=sys.stderr)
        return None
    if not (input_dir / "rrea_reduced.csv").exists():
        return None
    try:
        series = optical_series(input_dir, verbose=False)
    except SystemExit as exc:
        print(f"optical panel disabled: {exc}", file=sys.stderr)
        return None
    times_us = np.asarray(series["t_s"]) * 1.0e6
    if cloud_scattering:
        scattered = scattered_irradiance(
            series, observer_alt_m=observer_alt_m, n_photons=cloud_photons,
            verbose=False)
        if scattered is not None:
            # scattered_irradiance is uW/m^2; the strip reads mW/m^2.
            blue = np.asarray(scattered["irr337"]) * 1e-3
            red = np.asarray(scattered["irr777"]) * 1e-3
            direct_delay_us = 1.0e6 * (observer_alt_m - emission_weighted_altitude(
                series["alt_m"], series["r337"])) / C
            return (
                np.asarray(scattered["t_s"]) * 1.0e6 - direct_delay_us, blue, red,
                f"optical irradiance at {observer_alt_m/1e3:.0f} km MSL "
                f"(linear, cloudscat cloud transport; arrival time minus the "
                f"{direct_delay_us:.1f} us direct light delay, so later light is "
                "in-cloud scattering delay): 337.1 nm blue + 777.4 nm red\n"
                + series["swarm"]["note"],
                "mW/m$^2$",
            )
        print("optical strip: falling back to source rates", file=sys.stderr)
    return (
        times_us,
        np.asarray(series["r337"]),
        np.asarray(series["r777_mid"]),
        "optical source rate (linear): 337.1 nm N2 2P(0,0) blue "
        "(degradation term) + 777.4 nm OI red (x/3-band center)\n" + series["swarm"]["note"],
        "ph/s",
    )


def render_plan_to_mp4(
    *,
    frames: np.ndarray,
    frame_meta: list[dict[str, Any]],
    indices: dict[str, int | None],
    plan: list[dict[str, Any]],
    panels_grid: list[list[str]],
    title: str,
    output_path: Path,
    fps: int,
    r_slice: slice,
    extent: list[float],
    x_label: str,
    symmetric_radius_display: bool,
    electron_log_limits: tuple[float, float],
    density_log_limits: dict[str, tuple[float, float]],
    field_limits: tuple[float, float],
    fraction_limits: tuple[float, float],
    field_profile_limit_kvpm: float,
    electron_smooth_sigma: float,
    field_smooth_sigma: float,
    crf: int,
    preset: str,
    dpi: int,
    optical_strip: tuple[np.ndarray, np.ndarray, np.ndarray, str, str] | None = None,
    lightcurve_strip: tuple[np.ndarray, np.ndarray, str, str] | None = None,
    current_strip: tuple[np.ndarray, dict[str, np.ndarray], str] | None = None,
    plane_current_strip: tuple[np.ndarray, dict[str, np.ndarray], float] | None = None,
) -> None:
    plt = apply_style()

    if not plan:
        raise SystemExit(f"empty frame plan for {output_path}")
    kinds = [kind for row in panels_grid for kind in row]
    electron_index = int(indices["electron"])
    field_index = int(indices["field"])
    density_indices = {
        kind: int(indices[panel.source])
        for kind, panel in DENSITY_PANELS.items() if kind in kinds
    }
    field0_raw = np.asarray(frames[0, field_index, :, r_slice], dtype=float)
    initial_field = smooth2d(field0_raw, field_smooth_sigma)
    initial_field = display_array(initial_field, symmetric_radius_display=symmetric_radius_display)
    cmap_e = plt.get_cmap("magma").copy()
    cmap_e.set_bad("black")
    density_cmaps = {}
    for kind, panel in DENSITY_PANELS.items():
        density_cmaps[kind] = plt.get_cmap(panel.cmap).copy()
        density_cmaps[kind].set_bad("black")

    def compose(entry: dict[str, Any]) -> tuple[np.ndarray, dict[str, np.ndarray], np.ndarray]:
        """The smoothed, display-ready (electron, densities, field) of one frame."""
        index = int(entry["index"])
        electron = display_array(
            smooth2d(np.asarray(frames[index, electron_index, :, r_slice], dtype=float), electron_smooth_sigma),
            symmetric_radius_display=symmetric_radius_display,
        )
        densities = {
            kind: display_array(
                smooth2d(np.asarray(frames[index, source, :, r_slice], dtype=float), electron_smooth_sigma),
                symmetric_radius_display=symmetric_radius_display,
            )
            for kind, source in density_indices.items()
        }
        field_raw = np.asarray(frames[index, field_index, :, r_slice], dtype=float)
        field = display_array(
            smooth2d(field_raw, field_smooth_sigma),
            symmetric_radius_display=symmetric_radius_display,
        )
        return electron, densities, field

    first = plan[0]
    electron, densities, field = compose(first)

    config_by_kind = {
        kind: panel_config(kind, field_limits, fraction_limits)
        for kind in kinds
        if kind in ("abs", "fraction")
    }

    def panel_data(kind: str, electron: np.ndarray, densities: dict[str, np.ndarray], field: np.ndarray) -> np.ndarray:
        if kind == "electron":
            return electron_log_for_plot(electron)
        if kind in DENSITY_PANELS:
            if DENSITY_PANELS[kind].signed:
                return densities[kind] * 1.0e9
            return electron_log_for_plot(densities[kind])
        return field_for_panel(field, initial_field, kind)

    nrows = len(panels_grid)
    ncols = max(len(row) for row in panels_grid)
    # Full-width strips go below the maps, 2.9 in each: two rows of four maps and
    # the three standard strips make a 16:9 frame. The maps keep their own
    # subfigure, sized as without strips, so adding a strip never resizes them.
    strips = {name: strip for name, strip in (
        ("lightcurve", lightcurve_strip), ("optical", optical_strip),
        ("current", current_strip), ("plane", plane_current_strip))
        if strip is not None}
    # Wide per-column budget because aspect="auto" gives extra width to maps.
    maps_height_in = 7.6 * nrows
    strips_height_in = 2.9 * len(strips)
    fig_height_in = maps_height_in + strips_height_in
    fig = plt.figure(figsize=(10.0 * ncols + 2.6, fig_height_in), dpi=dpi, layout="constrained")
    # Constrained-layout row gaps are a fraction of the whole figure: scale the
    # default 0.02 to the map block so strips do not widen the gaps between maps.
    fig.get_layout_engine().set(hspace=0.02 * maps_height_in / fig_height_in)
    # The strips' time window is the span of the video's frames.
    strip_time_xlim_us = (plan[0]["time_us"], plan[-1]["time_us"])
    maps, strip_axes = fig, {}
    if strips:
        maps, strip_fig = fig.subfigures(
            2, 1, height_ratios=[maps_height_in, strips_height_in], hspace=0.0)
        strip_axes = time_synced_strip_axes(strip_fig, list(strips), strip_time_xlim_us)
    lightcurve_axis = strip_axes.get("lightcurve")
    optical_axis = strip_axes.get("optical")
    current_axis = strip_axes.get("current")
    plane_axis = strip_axes.get("plane")
    gs = maps.add_gridspec(nrows, ncols + 1, width_ratios=[0.32] + [1.0] * ncols)
    # Leftmost column, spanning the image rows: on-axis |E|(z) altitude
    # profile, updated every frame alongside the image panels.
    profile_axis = maps.add_subplot(gs[:, 0])
    axs = [[maps.add_subplot(gs[i, j + 1]) for j in range(ncols)] for i in range(nrows)]
    artists: list[tuple[str, Any]] = []
    electron_axis = None
    for i, row in enumerate(panels_grid):
        for j in range(ncols):
            axis = axs[i][j]
            if j >= len(row):
                axis.set_axis_off()
                continue
            kind = row[j]
            if kind == "electron":
                im = draw_panel(
                    axis, panel_data(kind, electron, densities, field),
                    cmap=cmap_e, limits=electron_log_limits, extent=extent)
                electron_title = axis.set_title(
                    f"Energetic electrons, E >= 1 MeV\nN_view = {first['n_view']:.3e}"
                )
                fig.colorbar(im, cax=axis.inset_axes([1.012, 0.0, 0.022, 1.0])).set_label("log10 smoothed weighted density (m^-3)")
                electron_axis = axis
            elif kind in DENSITY_PANELS:
                kind_limits = density_log_limits[kind]
                panel = DENSITY_PANELS[kind]
                im = draw_panel(
                    axis, panel_data(kind, electron, densities, field),
                    cmap=density_cmaps[kind], limits=kind_limits,
                    extent=extent)
                axis.set_title(panel.title)
                fig.colorbar(im, cax=axis.inset_axes([1.012, 0.0, 0.022, 1.0])).set_label(
                    f"{panel.quantity} density (nC m^-3)" if panel.signed
                    else f"log10 {panel.quantity} density (m^-3)")
            else:
                config = config_by_kind[kind]
                im = draw_panel(
                    axis, panel_data(kind, electron, densities, field),
                    cmap=config["cmap"], limits=config["limits"],
                    extent=extent)
                axis.set_title(config["title_prefix"])
                fig.colorbar(im, cax=axis.inset_axes([1.012, 0.0, 0.022, 1.0])).set_label(config["label"])
            axis.set_xlabel(x_label)
            axis.set_ylabel("altitude MSL (km)")
            artists.append((kind, im))

    # Field profile panel: the radial mean and the user-labelled r=0 slice
    # share one |E| scale. With symmetric display the mirrored half duplicates
    # the physical columns, leaving the mean unchanged; field_profile_curves
    # selects the centre-right copy of the first physical radial cell.
    nz_display = field.shape[0]
    dz_km = (extent[3] - extent[2]) / nz_display
    alt_centers_km = extent[2] + (np.arange(nz_display) + 0.5) * dz_km
    profile_initial, profile_axis_initial = field_profile_curves(
        initial_field,
        symmetric_radius_display=symmetric_radius_display,
    )
    profile_now, profile_axis_now = field_profile_curves(
        field,
        symmetric_radius_display=symmetric_radius_display,
    )
    profile_axis.plot(
        profile_initial,
        alt_centers_km,
        lw=0.9,
        ls="--",
        color="0.6",
        label="t = 0 mean over shown r",
    )
    (profile_line,) = profile_axis.plot(
        profile_now,
        alt_centers_km,
        lw=1.4,
        color="#40c4ff",
        label="mean over shown r now",
    )
    (axis_profile_line,) = profile_axis.plot(
        profile_axis_now,
        alt_centers_km,
        lw=1.4,
        color="#ff5252",
        label="r = 0 now",
    )
    # One fixed scale, measured over every captured profile before rendering,
    # prevents late compression fronts from clipping or making the axis shift.
    profile_axis.set_xlim(
        0.0,
        field_profile_limit_kvpm,
    )
    profile_axis.set_ylim(extent[2], extent[3])
    profile_axis.set_xlabel("|E| (kV/m)")
    profile_axis.set_ylabel("altitude MSL (km)")
    profile_axis.set_title("Field magnitude profiles |E|(z)")
    profile_axis.legend(loc="lower right", fontsize=7, framealpha=0.4)

    # The frame time, large enough to read when the video is shown scaled down.
    def frame_title(time_us: float) -> str:
        return f"{title}      t = {time_us:.2f} µs"

    suptitle = maps.suptitle(frame_title(first["time_us"]), fontsize=40, fontweight="bold")

    cursor_min_us = None
    cursors: list[Any] = []

    def add_cursor(ax: Any, lo: float, hi: float, lw: float = 0.8 * STRIP_LW) -> None:
        """Frame-time marker on a time axis."""
        line = ax.axvline(min(max(first["time_us"], lo), hi),
                          lw=lw, color="white", alpha=0.85)
        cursors.append((line, lo, hi))

    # Draw the inset only when the full-width lightcurve strip is absent.
    if lightcurve_strip is None:
        times_us = np.array([float(row["time_s"]) * 1.0e6 for row in frame_meta], dtype=float)
        line_color = "#40c4ff"
        inset_host = electron_axis if electron_axis is not None else axs[0][0]
        cursor_min_us = float(times_us.min()) if times_us.size else 0.0

        # Whole-domain >=1 MeV population (always available from the frame metadata).
        n_series = np.array([float(row["total_energetic_weight"]) for row in frame_meta], dtype=float)
        n_positive = n_series > 0.0
        # Common x-range: the span over which the whole-domain energetic
        # population is nonzero.
        if n_positive.any():
            last_active_us = float(times_us[n_positive].max())
        elif times_us.size:
            last_active_us = float(times_us.max())
        else:
            last_active_us = cursor_min_us + 1.0
        span = max(last_active_us - cursor_min_us, 1.0e-3)
        cursor_max_us = last_active_us + 0.08 * span

        def finish_inset(inset_ax: Any, ylabel: str) -> None:
            inset_ax.patch.set_facecolor("black")
            inset_ax.patch.set_alpha(0.6)
            # Visible frame so the panel reads as a box even where its data is a
            # near-zero flat line on an otherwise-black upper region of the panel.
            for spine in inset_ax.spines.values():
                spine.set_edgecolor("0.75")
                spine.set_linewidth(0.6)
            inset_ax.set_xlim(cursor_min_us, cursor_max_us)
            inset_ax.tick_params(labelsize=6, colors="0.85")
            inset_ax.set_xlabel("t (us)", fontsize=6, color="0.9")
            inset_ax.set_ylabel(ylabel, fontsize=6, color="0.9")
            add_cursor(inset_ax, float(cursor_min_us), float(cursor_max_us), lw=0.8)

        # Single inset: whole-domain N(>=1 MeV) on a linear scale.
        inset = inset_host.inset_axes([0.55, 0.74, 0.43, 0.24])
        if n_positive.any():
            inset.plot(
                times_us, np.where(n_positive, n_series, np.nan), lw=0.9, color=line_color
            )
        finish_inset(inset, "N >= 1 MeV (linear)")


    if lightcurve_axis is not None and lightcurve_strip is not None:
        lc_t_us, lc_n, lc_label, lc_y_label = lightcurve_strip
        lightcurve_axis.plot(lc_t_us, lc_n, lw=STRIP_LW, color="#40c4ff")
        lightcurve_axis.set_ylim(bottom=0.0)
        lightcurve_axis.set_ylabel(lc_y_label, fontsize=STRIP_FONT)
        lightcurve_axis.set_title(lc_label, fontsize=STRIP_FONT)
        add_cursor(lightcurve_axis, *strip_time_xlim_us)

    if optical_axis is not None and optical_strip is not None:
        opt_t_us, opt_337, opt_777, opt_label, opt_unit = optical_strip
        optical_axis.plot(opt_t_us, opt_337, lw=STRIP_LW, color="#64b5f6", label="337.1 nm")
        optical_axis.plot(opt_t_us, opt_777, lw=STRIP_LW, color="#ef5350", label="777.4 nm")
        optical_axis.set_ylim(bottom=0.0)
        optical_axis.set_ylabel(opt_unit, fontsize=STRIP_FONT)
        optical_axis.set_title(opt_label, fontsize=STRIP_FONT)
        optical_axis.legend(loc="upper left", fontsize=STRIP_FONT - 2)
        add_cursor(optical_axis, *strip_time_xlim_us)

    if current_axis is not None and current_strip is not None:
        t_us, curves, split = current_strip
        draw_carrier_strip(current_axis, t_us, curves, unit="kA km",
                           title=f"vertical current moment |M| (log): {split}; positrons omitted")
        add_cursor(current_axis, *strip_time_xlim_us)
    if plane_axis is not None and plane_current_strip is not None:
        plane_t_us, plane_curves, slab_m = plane_current_strip
        draw_carrier_strip(
            plane_axis, plane_t_us, plane_curves, unit="kA",
            title=f"largest current through a horizontal plane (log; {slab_m:.0f} m "
                  "slab means, each carrier's own maximum over altitude; positrons "
                  "only in the total)")
        add_cursor(plane_axis, *strip_time_xlim_us)

    fig.canvas.draw()
    buffer = np.asarray(fig.canvas.buffer_rgba())
    height, width = buffer.shape[0], buffer.shape[1]
    encoder = start_ffmpeg_rawvideo(
        width=width,
        height=height,
        fps=fps,
        crf=crf,
        preset=preset,
        output_path=output_path,
    )
    assert encoder.stdin is not None
    try:
        encoder.stdin.write(buffer.data)
        for entry in plan[1:]:
            electron, densities, field = compose(entry)
            profile_now, profile_axis_now = field_profile_curves(
                field,
                symmetric_radius_display=symmetric_radius_display,
            )
            profile_line.set_data(profile_now, alt_centers_km)
            axis_profile_line.set_data(profile_axis_now, alt_centers_km)
            for kind, im in artists:
                im.set_data(panel_data(kind, electron, densities, field))
            electron_title.set_text(f"Energetic electrons, E >= 1 MeV\nN_view = {entry['n_view']:.3e}")
            suptitle.set_text(frame_title(entry["time_us"]))
            for cursor, x_lo, x_hi in cursors:
                cursor_x = min(max(float(entry["time_us"]), x_lo), x_hi)
                cursor.set_xdata([cursor_x, cursor_x])
            fig.canvas.draw()
            buffer = np.asarray(fig.canvas.buffer_rgba())
            if buffer.shape[0] != height or buffer.shape[1] != width:
                raise SystemExit(
                    f"canvas size changed mid-render ({width}x{height} -> "
                    f"{buffer.shape[1]}x{buffer.shape[0]}); cannot stream to ffmpeg"
                )
            encoder.stdin.write(buffer.data)
    except BrokenPipeError:
        # ffmpeg exited early; fall through to wait() so its real exit code
        # (surfaced below) is what the user sees -- not this pipe write or a
        # second BrokenPipeError from close().
        pass
    finally:
        try:
            encoder.stdin.close()
        except (BrokenPipeError, OSError):
            pass
        return_code = encoder.wait()
    plt.close(fig)
    if return_code != 0:
        raise SystemExit(
            f"ffmpeg failed with exit code {return_code} for {output_path} "
            "(if frames stopped early this is usually ffmpeg dying mid-stream; "
            "see its stderr above)"
        )
    if not output_path.exists() or output_path.stat().st_size <= 0:
        raise SystemExit(f"failed to render nonempty video: {output_path}")


def render(
    input_dir: Path,
    output_dir: Path,
    *,
    r_max_display_m: float | None,
    symmetric_radius_display: bool,
    electron_smooth_sigma: float,
    field_smooth_sigma: float,
    density_panels: list[str] | None,
    crf: int,
    preset: str,
    dpi: int,
    lightcurve_species: str = DEFAULT_LIGHTCURVE_SPECIES,
    cloud_scattering: bool | None,
    plane_current: bool = False,
) -> dict[str, Any]:
    frames, frame_meta, capture_meta, render_map = load_frames(input_dir)
    if cloud_scattering is None:
        # Cloud transport is expensive, so mid-run preview snapshots skip it and
        # show the raw source rate; a COMPLETE capture (simulation finished,
        # final render) gets the ER-2 irradiance panel.  Force either way
        # with --cloud-scattering / --no-cloud-scattering.
        cloud_scattering = capture_is_complete(render_map, frame_meta)
        print(
            "cloud scattering auto: "
            + ("ON (capture complete -- final render)" if cloud_scattering
               else "OFF (mid-run preview; --cloud-scattering forces it)"),
            file=sys.stderr,
        )
    optical_strip = optical_strip_series(input_dir, cloud_scattering=cloud_scattering)
    frames_end_s = max(float(row["time_s"]) for row in frame_meta)
    lightcurve_strip = lightcurve_strip_series(
        input_dir, lightcurve_species, frames_end_s=frames_end_s)
    current_strip = current_strip_series(input_dir, frames_end_s=frames_end_s)
    plane_current_strip = (plane_current_strip_series(input_dir, frames_end_s=frames_end_s)
                           if plane_current else None)
    output_dir.mkdir(parents=True, exist_ok=True)
    if r_max_display_m is None:
        # The capture spans the full domain; the default display crop focuses
        # on the strong-field region. Pass --r-max-display-m (up to the
        # captured radius) for another window -- re-render, never rerun.
        r_max_display_m = VIDEO_DISPLAY_DOMAIN_FRACTION * float(
            capture_meta["r_max_m"]
        )
    r_slice, base_extent = crop_columns(capture_meta, r_max_display_m)
    extent, x_label = display_extent_and_xlabel(
        base_extent,
        symmetric_radius_display=symmetric_radius_display,
    )
    indices = frame_array_indices(capture_meta, frames)
    (
        electron_limits,
        density_limits,
        field_limits,
        fraction_limits,
        field_profile_limit_kvpm,
    ) = compute_limits(
        frames,
        indices,
        r_slice,
        electron_smooth_sigma=electron_smooth_sigma,
        field_smooth_sigma=field_smooth_sigma,
    )
    fps = int(render_map.get("fps", 24))
    peak_energetic = max(
        (float(row["total_energetic_weight"]) for row in frame_meta),
        default=0.0,
    )
    if peak_energetic <= 0.0:
        tgf_tag = ""
    elif peak_energetic < WEAK_TGF_PEAK_ENERGETIC_WEIGHT:
        tgf_tag = ": weak TGF"
    else:
        tgf_tag = ": TGF"

    # The run's peak ambient field (pockets: the realised on-axis peak).
    e0_kv_per_m = load_json(input_dir / "command.json")["metadata"]["e0_peak_kv_per_m"]
    panels_grid = map_grid(indices, density_panels)
    output_path = output_dir / output_name(
        r_max_display_m, fps, symmetric_radius_display, sum(map(len, panels_grid)))
    # A video is ONE file: every captured frame in schedule order, at the
    # fixed capture spacing.
    render_plan_to_mp4(
        frames=frames,
        frame_meta=frame_meta,
        indices=indices,
        plan=build_frame_plan(render_map["frames"], frame_meta),
        panels_grid=panels_grid,
        title=f"Profiled RREA{tgf_tag}      peak E₀ = {e0_kv_per_m:.0f} kV/m",
        output_path=output_path,
        fps=fps,
        r_slice=r_slice,
        extent=extent,
        x_label=x_label,
        symmetric_radius_display=symmetric_radius_display,
        electron_log_limits=electron_limits,
        density_log_limits=density_limits,
        field_limits=field_limits,
        fraction_limits=fraction_limits,
        field_profile_limit_kvpm=field_profile_limit_kvpm,
        electron_smooth_sigma=electron_smooth_sigma,
        field_smooth_sigma=field_smooth_sigma,
        crf=crf,
        preset=preset,
        dpi=dpi,
        optical_strip=optical_strip,
        lightcurve_strip=lightcurve_strip,
        current_strip=current_strip,
        plane_current_strip=plane_current_strip,
    )
    print(f"rendered {output_path}", file=sys.stderr)
    summary = {
        "status": "rendered",
        "frame_count": int(frames.shape[0]),
        "arrays_per_frame": capture_meta.get("arrays_per_frame"),
        "fps": fps,
        "render_settings": {
            "r_max_display_m": r_max_display_m,
            "symmetric_radius_display": symmetric_radius_display,
            "electron_smooth_sigma": electron_smooth_sigma,
            "field_smooth_sigma": field_smooth_sigma,
            "crf": crf,
            "preset": preset,
            "dpi": dpi,
            "cloud_scattering": cloud_scattering,
            "current_strip": current_strip is not None,
            "plane_current_strip": plane_current_strip is not None,
            "peak_energetic_weight": peak_energetic,
            "field_profile_limit_kVpm": field_profile_limit_kvpm,
        },
        "display_extent": extent,
        "base_display_extent": base_extent,
        "electron_log_limits": electron_limits,
        "density_log_limits": density_limits,
        "field_limits_kVpm": field_limits,
        "field_fraction_limits": fraction_limits,
        "outputs": [str(output_path)],
    }
    (output_dir / "profiled_video_render_summary.json").write_text(
        json.dumps(summary, indent=2),
        encoding="utf-8",
    )
    return summary


def _band_help() -> str:
    """Bands for --help, read from their owner so they cannot drift."""
    from extract_rrea_band_series import BAND_SPECIES

    return ", ".join(f"{name} {lo / 1e3:g}-{hi / 1e3:g} km MSL r<={r:g} m"
                     for name, (lo, hi, r, _csv) in sorted(BAND_SPECIES.items()))


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_dir", type=Path)
    parser.add_argument("--output-dir", type=Path)
    # None shows VIDEO_DISPLAY_DOMAIN_FRACTION of the captured domain; an
    # explicit radius changes only the render window.
    parser.add_argument("--r-max-display-m", type=float, default=None)
    parser.add_argument(
        "--symmetric-radius-display",
        action="store_true",
        help="Mirror the RZ r>=0 arrays for display as -r..+r without changing physics data.",
    )
    parser.add_argument("--electron-smooth-sigma", type=float, default=0.7)
    parser.add_argument("--field-smooth-sigma", type=float, default=0.3)
    parser.add_argument(
        "--density-panels", default=None,
        help="comma-separated density maps to render from "
        f"{sorted(DENSITY_PANELS)} (default: low_e,ion,charge,photon,positron, "
        "each when the capture recorded it). photon and positron "
        "are the >= 1 MeV populations, same threshold as the electron map. "
        "The electron map, these maps, |E| and the field fraction share two rows.")
    parser.add_argument("--crf", type=int, default=14)
    parser.add_argument("--preset", default="slow")
    parser.add_argument("--dpi", type=int, default=180)
    parser.add_argument(
        "--lightcurve-species", choices=sorted(LIGHTCURVE_SPECIES),
        default=DEFAULT_LIGHTCURVE_SPECIES,
        help="species whose band lightcurve the strip draws "
             "(default %(default)s; bands " + _band_help() + "). "
             "The strip is dropped, never refilled from another quantity, if "
             "that species has no band CSV")
    parser.add_argument(
        "--cloud-scattering", dest="cloud_scattering", action="store_true",
        help="force the optical strip to the irradiance an ER-2 observer "
             "records after cloudscat cloud transport (mW/m2)")
    parser.add_argument(
        "--no-cloud-scattering", dest="cloud_scattering", action="store_false",
        help="force the optical strip to the raw source photon rate (ph/s)")
    parser.add_argument(
        "--plane-current-strip", action="store_true",
        help="add a strip with each carrier's largest current through a "
             "horizontal plane (rrea_video/current_profile.csv)")
    # Neither flag: derived in render() -- ON when the capture is complete
    # (final render), OFF for a mid-run preview snapshot.
    parser.set_defaults(cloud_scattering=None)
    args = parser.parse_args()
    if args.output_dir is None:
        args.output_dir = args.input_dir / "rendered_video"
    if args.r_max_display_m is not None and args.r_max_display_m <= 0.0:
        raise SystemExit("--r-max-display-m must be positive")
    if args.electron_smooth_sigma < 0.0 or args.field_smooth_sigma < 0.0:
        raise SystemExit("smoothing sigmas must be nonnegative")
    if not (0 <= args.crf <= 51):
        raise SystemExit("--crf must be in [0, 51]")
    if args.dpi <= 0:
        raise SystemExit("--dpi must be positive")
    return args


def main() -> None:
    args = parse_args()
    summary = render(
        args.input_dir,
        args.output_dir,
        r_max_display_m=args.r_max_display_m,
        symmetric_radius_display=args.symmetric_radius_display,
        electron_smooth_sigma=args.electron_smooth_sigma,
        field_smooth_sigma=args.field_smooth_sigma,
        density_panels=(parse_density_panels(args.density_panels)
                        if args.density_panels else None),
        crf=args.crf,
        preset=args.preset,
        dpi=args.dpi,
        lightcurve_species=args.lightcurve_species,
        plane_current=args.plane_current_strip,
        cloud_scattering=args.cloud_scattering,
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
