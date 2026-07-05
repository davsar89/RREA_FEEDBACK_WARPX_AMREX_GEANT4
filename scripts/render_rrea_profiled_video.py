#!/usr/bin/env python3
"""Render compact RREA profiled-video frames to high-quality MP4s and previews."""

from __future__ import annotations

import argparse
import csv
import json
import math
import shutil
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any, Iterable

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view


PANEL_CHOICES = ("abs", "fraction", "delta", "both", "all")
PREVIEW_TIMES_S = [0.0, 0.25e-6, 0.5e-6, 1.0e-6, 10.0e-6, 50.0e-6, 100.0e-6]
DEFAULT_WARP_SPEC = "0:0.1,1:0.1,6:0.5,15:2,40:8,100:15"


def load_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def load_frame_metadata(path: Path) -> list[dict[str, Any]]:
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        raise SystemExit(f"no frame metadata rows found: {path}")
    return rows


def dtype_from_real_size(real_size: int) -> np.dtype:
    if real_size == 4:
        return np.dtype("<f4")
    if real_size == 8:
        return np.dtype("<f8")
    raise SystemExit(f"unsupported AMReX Real size in frame file: {real_size}")


def compact_npz_candidates(input_dir: Path) -> list[Path]:
    return [
        input_dir / "rendered_video" / "profiled_video_frames_compact.npz",
        input_dir / "compact_frames" / "profiled_video_frames_compact.npz",
        input_dir / "profiled_video_frames_compact.npz",
    ]


def load_frames(input_dir: Path) -> tuple[np.ndarray, list[dict[str, Any]], dict[str, Any], dict[str, Any]]:
    video_dir = input_dir / "rrea_video"
    raw_path = video_dir / "video_frames.bin"
    render_map_path = input_dir / "video_render_map.json"
    if raw_path.exists():
        capture_meta = load_json(video_dir / "video_capture_metadata.json")
        frame_meta = load_frame_metadata(video_dir / "video_frame_metadata.csv")
        nr = int(capture_meta["nr"])
        nz = int(capture_meta["nz"])
        dtype = dtype_from_real_size(int(capture_meta["real_size_bytes"]))
        frame_count = len(frame_meta)
        arrays = capture_meta.get("arrays_per_frame") or [
            "n_energetic_e_ge_threshold_m3",
            "abs_E_kVpm",
        ]
        expected_values = frame_count * len(arrays) * nr * nz
        data = np.memmap(raw_path, dtype=dtype, mode="r")
        if data.size != expected_values:
            raise SystemExit(
                f"frame binary has {data.size} values, expected {expected_values} "
                f"({frame_count} frames, {nr}x{nz}, {len(arrays)} arrays)"
            )
        frames = data.reshape((frame_count, len(arrays), nz, nr))
        render_map = load_json(render_map_path)
        return frames, frame_meta, capture_meta, render_map

    for npz_path in compact_npz_candidates(input_dir):
        if not npz_path.exists():
            continue
        with np.load(npz_path, allow_pickle=False) as archive:
            frames = np.asarray(archive["frames"])
            frame_meta = json.loads(str(archive["frame_metadata"]))
            capture_meta = json.loads(str(archive["capture_metadata"]))
            render_map = json.loads(str(archive["render_map"]))
        if frames.ndim != 4 or frames.shape[1] < 2:
            raise SystemExit(f"invalid compact frame archive shape: {frames.shape}")
        return frames, frame_meta, capture_meta, render_map

    raise SystemExit(
        f"no video_frames.bin or compact NPZ found below {input_dir}; "
        "rerun capture or keep the compact archive"
    )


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
    # Separable convolution, zero-padded like np.convolve(..., mode="same").
    padded = np.pad(values, ((0, 0), (radius, radius)))
    out = sliding_window_view(padded, kernel.size, axis=1) @ kernel
    padded = np.pad(out, ((radius, radius), (0, 0)))
    return sliding_window_view(padded, kernel.size, axis=0) @ kernel


def robust_limits(values: np.ndarray, *, positive_log: bool = False) -> tuple[float, float]:
    finite = values[np.isfinite(values)]
    if positive_log:
        finite = finite[finite > 0.0]
        if finite.size == 0:
            return -3.0, 3.0
        logs = np.log10(finite)
        lo = float(np.nanpercentile(logs, 2.0))
        hi = float(np.nanpercentile(logs, 99.5))
        if not math.isfinite(lo) or not math.isfinite(hi) or hi <= lo:
            lo, hi = float(np.nanmin(logs)), float(np.nanmax(logs) + 1.0)
        return lo, hi
    if finite.size == 0:
        return 0.0, 1.0
    lo = float(np.nanpercentile(finite, 0.5))
    hi = float(np.nanpercentile(finite, 99.5))
    if not math.isfinite(lo) or not math.isfinite(hi) or hi <= lo:
        lo, hi = float(np.nanmin(finite)), float(np.nanmax(finite) + 1.0)
    return lo, hi


def parse_limits(text: str | None, name: str) -> tuple[float, float] | None:
    if text is None:
        return None
    parts = [part.strip() for part in text.replace(",", " ").split() if part.strip()]
    if len(parts) != 2:
        raise SystemExit(f"{name} must contain exactly two numbers, got: {text!r}")
    lo, hi = float(parts[0]), float(parts[1])
    if not (math.isfinite(lo) and math.isfinite(hi)) or hi <= lo:
        raise SystemExit(f"{name} must be finite with hi > lo, got: {text!r}")
    return lo, hi


def parse_warp_spec(text: str) -> list[tuple[float, float]]:
    points: list[tuple[float, float]] = []
    for part in text.split(","):
        part = part.strip()
        if not part:
            continue
        pieces = part.split(":")
        if len(pieces) != 2:
            raise SystemExit(f"--warp-spec entries must be 'time_us:rate_us_per_s', got: {part!r}")
        t_us, rate = float(pieces[0]), float(pieces[1])
        if not (math.isfinite(t_us) and math.isfinite(rate)) or rate <= 0.0:
            raise SystemExit(f"--warp-spec rates must be finite and positive, got: {part!r}")
        points.append((t_us, rate))
    if not points:
        raise SystemExit("--warp-spec must contain at least one 'time_us:rate_us_per_s' point")
    times = [p[0] for p in points]
    if times != sorted(times):
        raise SystemExit("--warp-spec control-point times must be ascending")
    return points


def warp_rate_us_per_s(t_us: float, points: list[tuple[float, float]]) -> float:
    times = np.array([p[0] for p in points], dtype=float)
    rates = np.array([p[1] for p in points], dtype=float)
    return float(np.interp(t_us, times, rates))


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


def frame_array_indices(capture_meta: dict[str, Any], frames: np.ndarray) -> dict[str, int | None]:
    arrays = capture_meta.get("arrays_per_frame")
    if not arrays:
        arrays = ["n_energetic_e_ge_threshold_m3", "abs_E_kVpm"]
    names = {str(name): index for index, name in enumerate(arrays)}
    electron_index = names.get("n_energetic_e_ge_threshold_m3", 0)
    ion_index = names.get("n_positive_ion_m3")
    field_index = names.get("abs_E_kVpm", frames.shape[1] - 1)
    return {
        "electron": int(electron_index),
        "positive_ion": None if ion_index is None else int(ion_index),
        "field": int(field_index),
    }


def iter_cropped_arrays(
    frames: np.ndarray,
    indices: dict[str, int | None],
    r_slice: slice,
    *,
    electron_smooth_sigma: float,
    field_smooth_sigma: float,
) -> Iterable[tuple[np.ndarray, np.ndarray | None, np.ndarray]]:
    electron_index = int(indices["electron"])
    field_index = int(indices["field"])
    ion_index = indices.get("positive_ion")
    for frame_index in range(frames.shape[0]):
        electron = np.asarray(frames[frame_index, electron_index, :, r_slice], dtype=float)
        field = np.asarray(frames[frame_index, field_index, :, r_slice], dtype=float)
        positive_ion = (
            np.asarray(frames[frame_index, int(ion_index), :, r_slice], dtype=float)
            if ion_index is not None
            else None
        )
        electron = smooth2d(electron, electron_smooth_sigma)
        if positive_ion is not None:
            positive_ion = smooth2d(positive_ion, electron_smooth_sigma)
        field = smooth2d(field, field_smooth_sigma)
        yield electron, positive_ion, field


def compute_limits(
    frames: np.ndarray,
    indices: dict[str, int | None],
    r_slice: slice,
    *,
    electron_smooth_sigma: float,
    field_smooth_sigma: float,
) -> tuple[
    tuple[float, float],
    tuple[float, float] | None,
    tuple[float, float],
    tuple[float, float],
    tuple[float, float],
]:
    electron_logs: list[np.ndarray] = []
    ion_logs: list[np.ndarray] = []
    field_values: list[np.ndarray] = []
    fraction_values: list[np.ndarray] = []
    initial_field = None
    initial_floor = None
    for electron, positive_ion, field in iter_cropped_arrays(
        frames,
        indices,
        r_slice,
        electron_smooth_sigma=electron_smooth_sigma,
        field_smooth_sigma=field_smooth_sigma,
    ):
        positive = electron[electron > 0.0]
        if positive.size:
            electron_logs.append(np.log10(positive))
        if positive_ion is not None:
            positive_ion_positive = positive_ion[positive_ion > 0.0]
            if positive_ion_positive.size:
                ion_logs.append(np.log10(positive_ion_positive))
        field_values.append(field[np.isfinite(field)])
        if initial_field is None:
            initial_field = np.array(field, copy=True)
            initial_floor = max(float(np.nanmax(initial_field)) * 1.0e-12, 1.0e-12)
        fraction = field / np.maximum(initial_field, initial_floor)
        fraction_values.append(fraction[np.isfinite(fraction)])
    if electron_logs:
        electron_flat = np.concatenate(electron_logs)
        electron_limits = (
            float(np.nanpercentile(electron_flat, 2.0)),
            float(np.nanpercentile(electron_flat, 99.5)),
        )
    else:
        electron_limits = (-3.0, 3.0)
    if ion_logs:
        ion_flat = np.concatenate(ion_logs)
        ion_limits = (
            float(np.nanpercentile(ion_flat, 2.0)),
            float(np.nanpercentile(ion_flat, 99.5)),
        )
    else:
        ion_limits = None
    field_limits = robust_limits(np.concatenate(field_values), positive_log=False)
    fraction_flat = np.concatenate(fraction_values)
    fraction_flat = fraction_flat[np.isfinite(fraction_flat)]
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
    delta_percent_limits = (-100.0 * half_width, 100.0 * half_width)
    return electron_limits, ion_limits, field_limits, fraction_limits, delta_percent_limits


def panel_names(field_panel: str) -> list[str]:
    if field_panel == "all":
        return ["abs", "fraction", "delta"]
    if field_panel == "both":
        return ["abs", "fraction"]
    return [field_panel]


def output_name(
    segment_name: str,
    panel: str,
    r_max_display_m: float | None,
    fps: int,
    symmetric_radius_display: bool,
    segment_output: str | None = None,
) -> str:
    r_tag = "fullr" if r_max_display_m is None else f"r{int(round(r_max_display_m))}"
    if symmetric_radius_display:
        r_tag = f"sym{r_tag}"
    panel_tag = {"abs": "absE", "fraction": "Efraction", "delta": "EdeltaPct", "grid": "4panel"}[panel]
    if segment_output:
        prefix = Path(segment_output).stem
    elif segment_name == "early_0_1us":
        prefix = "profiled_rrea_0_1us"
    elif segment_name == "late_1_100us":
        prefix = "profiled_rrea_1_100us"
    elif segment_name == "combined":
        prefix = "profiled_rrea_combined_18s"
    else:
        prefix = f"profiled_rrea_{segment_name}"
    return f"{prefix}_{r_tag}_{panel_tag}_{fps}fps.mp4"


def apply_style(style: str):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    if style == "dark":
        plt.style.use("dark_background")
    return plt


def panel_config(
    panel: str,
    field_limits: tuple[float, float],
    fraction_limits: tuple[float, float],
    delta_percent_limits: tuple[float, float],
) -> dict[str, Any]:
    if panel == "fraction":
        return {
            "label": "|E| / |E(t=0)|",
            "title_prefix": "Field fraction, autoscaled around 1",
            "limits": fraction_limits,
            "cmap": "coolwarm",
        }
    if panel == "delta":
        return {
            "label": "100 * (|E| / |E(t=0)| - 1) (%)",
            "title_prefix": "Field change from initial (%)",
            "limits": delta_percent_limits,
            "cmap": "coolwarm",
        }
    return {
        "label": "|E| (kV/m)",
        "title_prefix": "Electric-field magnitude |E|",
        "limits": field_limits,
        "cmap": "viridis",
    }


def make_frame_plot(
    *,
    electron_density: np.ndarray,
    positive_ion_density: np.ndarray | None,
    field: np.ndarray,
    initial_field: np.ndarray,
    panel: str,
    extent: list[float],
    x_label: str,
    time_us: float,
    total_e: float,
    title: str,
    electron_log_limits: tuple[float, float],
    ion_log_limits: tuple[float, float] | None,
    field_limits: tuple[float, float],
    fraction_limits: tuple[float, float],
    delta_percent_limits: tuple[float, float],
    output_path: Path,
    dpi: int,
    style: str = "default",
) -> None:
    plt = apply_style(style)

    electron_masked = np.ma.masked_less_equal(electron_density, 0.0)
    electron_log = np.ma.log10(electron_masked)
    cmap_e = plt.get_cmap("magma").copy()
    cmap_e.set_bad("black")
    has_ion_panel = positive_ion_density is not None and ion_log_limits is not None
    if has_ion_panel:
        ion_masked = np.ma.masked_less_equal(positive_ion_density, 0.0)
        ion_log = np.ma.log10(ion_masked)
        cmap_i = plt.get_cmap("plasma").copy()
        cmap_i.set_bad("black")

    floor = max(float(np.nanmax(initial_field)) * 1.0e-12, 1.0e-12)
    fraction = field / np.maximum(initial_field, floor)
    config = panel_config(panel, field_limits, fraction_limits, delta_percent_limits)
    if panel == "fraction":
        field_plot = fraction
    elif panel == "delta":
        field_plot = 100.0 * (fraction - 1.0)
    else:
        field_plot = field
    field_title = f"{config['title_prefix']}\ntime = {time_us:.3f} us"

    fig, axes = plt.subplots(
        1,
        3 if has_ion_panel else 2,
        figsize=(21.5, 6.2) if has_ion_panel else (15.5, 6.4),
        constrained_layout=True,
    )
    im0 = axes[0].imshow(
        electron_log,
        origin="lower",
        aspect="auto",
        extent=extent,
        cmap=cmap_e,
        vmin=electron_log_limits[0],
        vmax=electron_log_limits[1],
        interpolation="bilinear",
    )
    axes[0].set_title(f"Energetic electrons, E >= 1 MeV\nN_view = {total_e:.3e}")
    axes[0].set_xlabel(x_label)
    axes[0].set_ylabel("altitude MSL (km)")
    cb0 = fig.colorbar(im0, ax=axes[0])
    cb0.set_label("log10 smoothed weighted density (m^-3)")

    field_axis = axes[2] if has_ion_panel else axes[1]
    if has_ion_panel:
        im1 = axes[1].imshow(
            ion_log,
            origin="lower",
            aspect="auto",
            extent=extent,
            cmap=cmap_i,
            vmin=ion_log_limits[0],
            vmax=ion_log_limits[1],
            interpolation="bilinear",
        )
        axes[1].set_title("Positive ions on AMReX mesh")
        axes[1].set_xlabel(x_label)
        axes[1].set_ylabel("altitude MSL (km)")
        cb1 = fig.colorbar(im1, ax=axes[1])
        cb1.set_label("log10 positive ion density (m^-3)")

    im2 = field_axis.imshow(
        field_plot,
        origin="lower",
        aspect="auto",
        extent=extent,
        cmap=config["cmap"],
        vmin=config["limits"][0],
        vmax=config["limits"][1],
        interpolation="bilinear",
    )
    field_axis.set_title(field_title)
    field_axis.set_xlabel(x_label)
    field_axis.set_ylabel("altitude MSL (km)")
    cb2 = fig.colorbar(im2, ax=field_axis)
    cb2.set_label(config["label"])

    fig.suptitle(title, fontsize=13)
    fig.savefig(output_path, dpi=dpi)
    plt.close(fig)


def static_field_spike_mask(field0: np.ndarray) -> np.ndarray:
    # Box-boundary sampling artifacts sit at fixed cells and are already present
    # at t = 0, far above the imposed profile; a robust percentile of the
    # pre-physics frame separates them cleanly.
    p99 = float(np.percentile(field0, 99.0))
    threshold = max(1.2 * p99, 1.0e-6)
    return field0 > threshold


def repair_masked_cells(values: np.ndarray, mask: np.ndarray) -> np.ndarray:
    if not mask.any():
        return values
    out = np.array(values, copy=True)
    nz, nr = out.shape
    for z, r in zip(*np.nonzero(mask)):
        z0, z1 = max(0, z - 2), min(nz, z + 3)
        r0, r1 = max(0, r - 2), min(nr, r + 3)
        patch = values[z0:z1, r0:r1]
        good = patch[~mask[z0:z1, r0:r1]]
        if good.size:
            out[z, r] = float(np.median(good))
    return out


def electron_log_for_plot(electron_density: np.ndarray) -> np.ma.MaskedArray:
    electron_masked = np.ma.masked_less_equal(electron_density, 0.0)
    return np.ma.log10(electron_masked)


def field_for_panel(field: np.ndarray, initial_field: np.ndarray, panel: str) -> np.ndarray:
    floor = max(float(np.nanmax(initial_field)) * 1.0e-12, 1.0e-12)
    if panel == "fraction":
        return field / np.maximum(initial_field, floor)
    if panel == "delta":
        return 100.0 * (field / np.maximum(initial_field, floor) - 1.0)
    return field


def build_segment_plan(segment: dict[str, Any], frame_meta: list[dict[str, Any]]) -> list[dict[str, Any]]:
    plan: list[dict[str, Any]] = []
    for mapping in segment["frames"]:
        capture_index = int(mapping["capture_index"])
        meta = frame_meta[capture_index]
        plan.append(
            {
                "i0": capture_index,
                "i1": capture_index,
                "alpha": 0.0,
                "time_us": float(meta["time_s"]) * 1.0e6,
                "n_view": float(meta["total_energetic_weight"]),
                "rate_us_per_s": None,
            }
        )
    return plan


def build_warp_plan(
    frame_meta: list[dict[str, Any]],
    warp_points: list[tuple[float, float]],
    fps: int,
) -> list[dict[str, Any]]:
    times = np.array([float(row["time_s"]) * 1.0e6 for row in frame_meta], dtype=float)
    weights = np.array([float(row["total_energetic_weight"]) for row in frame_meta], dtype=float)
    if np.any(np.diff(times) < 0.0):
        raise SystemExit("frame metadata times are not ascending; cannot build warp plan")
    t = float(times[0])
    t_end = float(times[-1])
    plan: list[dict[str, Any]] = []
    while True:
        upper = int(np.searchsorted(times, t, side="left"))
        if upper <= 0:
            i0, i1, alpha = 0, 0, 0.0
        elif upper >= times.size:
            i0 = i1 = int(times.size - 1)
            alpha = 0.0
        else:
            i0, i1 = upper - 1, upper
            span = times[i1] - times[i0]
            alpha = 0.0 if span <= 0.0 else float((t - times[i0]) / span)
        rate = warp_rate_us_per_s(t, warp_points)
        n_view = (1.0 - alpha) * weights[i0] + alpha * weights[i1]
        plan.append(
            {
                "i0": int(i0),
                "i1": int(i1),
                "alpha": float(alpha),
                "time_us": float(t),
                "n_view": float(n_view),
                "rate_us_per_s": float(rate),
            }
        )
        if t >= t_end:
            break
        if len(plan) >= 100000:
            raise SystemExit("warp plan exceeds 100000 movie frames; increase --warp-spec rates")
        t = min(t + rate / float(fps), t_end)
    return plan


def playback_text(rate_us_per_s: float) -> str:
    slowdown = 1.0 / (rate_us_per_s * 1.0e-6)
    magnitude = 10.0 ** math.floor(math.log10(slowdown))
    rounded = round(slowdown / magnitude, 1) * magnitude
    return f"playback {rate_us_per_s:.3g} us/s  (~{rounded:,.0f}x slow motion)"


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
    ion_log_limits: tuple[float, float] | None,
    field_limits: tuple[float, float],
    fraction_limits: tuple[float, float],
    delta_percent_limits: tuple[float, float],
    electron_smooth_sigma: float,
    field_smooth_sigma: float,
    crf: int,
    preset: str,
    dpi: int,
    style: str,
    lightcurve_inset: bool,
    repair_field_spikes: bool,
) -> None:
    plt = apply_style(style)

    if not plan:
        raise SystemExit(f"empty frame plan for {output_path}")
    kinds = [kind for row in panels_grid for kind in row]
    electron_index = int(indices["electron"])
    field_index = int(indices["field"])
    ion_index = indices.get("positive_ion")
    has_ion_panel = "ion" in kinds
    if has_ion_panel and (ion_index is None or ion_log_limits is None):
        raise SystemExit("ion panel requested but capture has no positive-ion array")
    field0_raw = np.asarray(frames[0, field_index, :, r_slice], dtype=float)
    spike_mask = static_field_spike_mask(field0_raw) if repair_field_spikes else None
    if spike_mask is not None:
        field0_raw = repair_masked_cells(field0_raw, spike_mask)
    initial_field = smooth2d(field0_raw, field_smooth_sigma)
    initial_field = display_array(initial_field, symmetric_radius_display=symmetric_radius_display)
    cmap_e = plt.get_cmap("magma").copy()
    cmap_e.set_bad("black")
    cmap_i = plt.get_cmap("plasma").copy()
    cmap_i.set_bad("black")

    # Smoothed-frame cache: plans advance monotonically in capture index, so a
    # handful of entries covers the current interpolation bracket.
    cache: dict[int, tuple[np.ndarray, np.ndarray | None, np.ndarray]] = {}

    def smoothed_triplet(index: int) -> tuple[np.ndarray, np.ndarray | None, np.ndarray]:
        cached = cache.get(index)
        if cached is not None:
            return cached
        electron = display_array(
            smooth2d(np.asarray(frames[index, electron_index, :, r_slice], dtype=float), electron_smooth_sigma),
            symmetric_radius_display=symmetric_radius_display,
        )
        positive_ion = None
        if has_ion_panel:
            positive_ion = display_array(
                smooth2d(np.asarray(frames[index, int(ion_index), :, r_slice], dtype=float), electron_smooth_sigma),
                symmetric_radius_display=symmetric_radius_display,
            )
        field_raw = np.asarray(frames[index, field_index, :, r_slice], dtype=float)
        if spike_mask is not None:
            field_raw = repair_masked_cells(field_raw, spike_mask)
        field = display_array(
            smooth2d(field_raw, field_smooth_sigma),
            symmetric_radius_display=symmetric_radius_display,
        )
        cache[index] = (electron, positive_ion, field)
        if len(cache) > 4:
            for stale in sorted(cache)[: len(cache) - 4]:
                if stale != index:
                    del cache[stale]
        return cache[index]

    def compose(entry: dict[str, Any]) -> tuple[np.ndarray, np.ndarray | None, np.ndarray]:
        i0, i1, alpha = int(entry["i0"]), int(entry["i1"]), float(entry["alpha"])
        e0, ion0, f0 = smoothed_triplet(i0)
        if i1 == i0 or alpha <= 0.0:
            return e0, ion0, f0
        e1, ion1, f1 = smoothed_triplet(i1)
        blend = 1.0 - alpha
        electron = blend * e0 + alpha * e1
        positive_ion = blend * ion0 + alpha * ion1 if ion0 is not None else None
        field = blend * f0 + alpha * f1
        return electron, positive_ion, field

    def suptitle_for(entry: dict[str, Any]) -> str:
        rate = entry.get("rate_us_per_s")
        if rate is None:
            return title
        return f"{title}   |   {playback_text(float(rate))}"

    first = plan[0]
    electron, positive_ion, field = compose(first)

    config_by_kind = {
        kind: panel_config(kind, field_limits, fraction_limits, delta_percent_limits)
        for kind in kinds
        if kind in ("abs", "fraction", "delta")
    }

    def panel_data(kind: str, electron: np.ndarray, positive_ion: np.ndarray | None, field: np.ndarray) -> np.ndarray:
        if kind == "electron":
            return electron_log_for_plot(electron)
        if kind == "ion":
            return electron_log_for_plot(positive_ion)
        return field_for_panel(field, initial_field, kind)

    nrows = len(panels_grid)
    ncols = max(len(row) for row in panels_grid)
    if nrows == 1:
        figsize = (21.5, 6.2) if ncols == 3 else ((15.5, 6.4) if ncols == 2 else (7.6 * ncols, 6.3))
    else:
        figsize = (7.5 * ncols, 6.1 * nrows)
    fig, axs = plt.subplots(
        nrows,
        ncols,
        figsize=figsize,
        dpi=dpi,
        constrained_layout=True,
        squeeze=False,
    )
    artists: list[tuple[str, Any, Any]] = []
    electron_axis = None
    for i, row in enumerate(panels_grid):
        for j in range(ncols):
            axis = axs[i][j]
            if j >= len(row):
                axis.set_axis_off()
                continue
            kind = row[j]
            if kind == "electron":
                im = axis.imshow(
                    panel_data(kind, electron, positive_ion, field),
                    origin="lower",
                    aspect="auto",
                    extent=extent,
                    cmap=cmap_e,
                    vmin=electron_log_limits[0],
                    vmax=electron_log_limits[1],
                    interpolation="bilinear",
                )
                title_obj = axis.set_title(
                    f"Energetic electrons, E >= 1 MeV\nN_view = {first['n_view']:.3e}"
                )
                fig.colorbar(im, ax=axis).set_label("log10 smoothed weighted density (m^-3)")
                electron_axis = axis
            elif kind == "ion":
                im = axis.imshow(
                    panel_data(kind, electron, positive_ion, field),
                    origin="lower",
                    aspect="auto",
                    extent=extent,
                    cmap=cmap_i,
                    vmin=ion_log_limits[0],
                    vmax=ion_log_limits[1],
                    interpolation="bilinear",
                )
                axis.set_title("Positive ions on AMReX mesh")
                title_obj = None
                fig.colorbar(im, ax=axis).set_label("log10 positive ion density (m^-3)")
            else:
                config = config_by_kind[kind]
                im = axis.imshow(
                    panel_data(kind, electron, positive_ion, field),
                    origin="lower",
                    aspect="auto",
                    extent=extent,
                    cmap=config["cmap"],
                    vmin=config["limits"][0],
                    vmax=config["limits"][1],
                    interpolation="bilinear",
                )
                title_obj = axis.set_title(
                    f"{config['title_prefix']}\ntime = {first['time_us']:.3f} us"
                )
                fig.colorbar(im, ax=axis).set_label(config["label"])
            axis.set_xlabel(x_label)
            axis.set_ylabel("altitude MSL (km)")
            artists.append((kind, im, title_obj))
    suptitle = fig.suptitle(suptitle_for(first), fontsize=13)

    cursor = None
    cursor_min_us = None
    if lightcurve_inset:
        times_us = np.array([float(row["time_s"]) * 1.0e6 for row in frame_meta], dtype=float)
        weights = np.array([float(row["total_energetic_weight"]) for row in frame_meta], dtype=float)
        positive = weights > 0.0
        inset_host = electron_axis if electron_axis is not None else axs[0][0]
        inset = inset_host.inset_axes([0.55, 0.74, 0.43, 0.24])
        dark = style == "dark"
        inset.patch.set_facecolor("black" if dark else "white")
        inset.patch.set_alpha(0.45)
        line_color = "#40c4ff" if dark else "tab:blue"
        cursor_min_us = float(times_us.min()) if times_us.size else 0.0
        if positive.any():
            inset.plot(times_us[positive], weights[positive], lw=0.9, color=line_color)
            inset.set_yscale("log")
            # Show only the span with a nonzero energetic population; the
            # cursor parks at the right edge once the pulse is over.
            last_positive_us = float(times_us[positive].max())
            span = max(last_positive_us - cursor_min_us, 1.0e-3)
            cursor_max_us = last_positive_us + 0.08 * span
        elif times_us.size:
            cursor_max_us = max(float(times_us.max()), cursor_min_us + 1.0)
        else:
            cursor_max_us = 1.0
        inset.set_xlim(cursor_min_us, cursor_max_us)
        inset.tick_params(labelsize=6)
        inset.set_xlabel("t (us)", fontsize=6)
        inset.set_ylabel("N >= 1 MeV", fontsize=6)
        cursor = inset.axvline(
            min(max(first["time_us"], cursor_min_us), cursor_max_us),
            lw=0.8,
            color="white" if dark else "black",
            alpha=0.85,
        )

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
        encoder.stdin.write(buffer.tobytes())
        for entry in plan[1:]:
            electron, positive_ion, field = compose(entry)
            for kind, im, title_obj in artists:
                im.set_data(panel_data(kind, electron, positive_ion, field))
                if title_obj is None:
                    continue
                if kind == "electron":
                    title_obj.set_text(
                        f"Energetic electrons, E >= 1 MeV\nN_view = {entry['n_view']:.3e}"
                    )
                else:
                    title_obj.set_text(
                        f"{config_by_kind[kind]['title_prefix']}\ntime = {entry['time_us']:.3f} us"
                    )
            suptitle.set_text(suptitle_for(entry))
            if cursor is not None:
                cursor_x = min(
                    max(float(entry["time_us"]), float(cursor_min_us)),
                    float(cursor_max_us),
                )
                cursor.set_xdata([cursor_x, cursor_x])
            fig.canvas.draw()
            buffer = np.asarray(fig.canvas.buffer_rgba())
            if buffer.shape[0] != height or buffer.shape[1] != width:
                raise SystemExit(
                    f"canvas size changed mid-render ({width}x{height} -> "
                    f"{buffer.shape[1]}x{buffer.shape[0]}); cannot stream to ffmpeg"
                )
            encoder.stdin.write(buffer.tobytes())
    finally:
        encoder.stdin.close()
        return_code = encoder.wait()
    plt.close(fig)
    if return_code != 0:
        raise SystemExit(f"ffmpeg failed with exit code {return_code} for {output_path}")
    if not output_path.exists() or output_path.stat().st_size <= 0:
        raise SystemExit(f"failed to render nonempty video: {output_path}")


def _render_output_job(
    spec: dict[str, Any],
    preloaded: tuple[np.ndarray, list[dict[str, Any]], dict[str, Any], dict[str, Any]] | None = None,
) -> str:
    input_dir = Path(spec["input_dir"])
    if preloaded is None:
        frames, frame_meta, capture_meta, _render_map = load_frames(input_dir)
    else:
        frames, frame_meta, capture_meta, _render_map = preloaded
    r_slice, base_extent = crop_columns(capture_meta, spec["r_max_display_m"])
    extent, x_label = display_extent_and_xlabel(
        base_extent,
        symmetric_radius_display=spec["symmetric_radius_display"],
    )
    indices = frame_array_indices(capture_meta, frames)
    ion_limits = spec["ion_log_limits"]
    render_plan_to_mp4(
        frames=frames,
        frame_meta=frame_meta,
        indices=indices,
        plan=spec["plan"],
        panels_grid=spec["panels_grid"],
        title=spec["title"],
        output_path=Path(spec["output_path"]),
        fps=int(spec["fps"]),
        r_slice=r_slice,
        extent=extent,
        x_label=x_label,
        symmetric_radius_display=spec["symmetric_radius_display"],
        electron_log_limits=tuple(spec["electron_log_limits"]),
        ion_log_limits=None if ion_limits is None else tuple(ion_limits),
        field_limits=tuple(spec["field_limits"]),
        fraction_limits=tuple(spec["fraction_limits"]),
        delta_percent_limits=tuple(spec["delta_percent_limits"]),
        electron_smooth_sigma=float(spec["electron_smooth_sigma"]),
        field_smooth_sigma=float(spec["field_smooth_sigma"]),
        crf=int(spec["crf"]),
        preset=spec["preset"],
        dpi=int(spec["dpi"]),
        style=spec["style"],
        lightcurve_inset=bool(spec["lightcurve_inset"]),
        repair_field_spikes=bool(spec["repair_field_spikes"]),
    )
    return spec["output_path"]


def write_preview_pngs(
    *,
    frames: np.ndarray,
    frame_meta: list[dict[str, Any]],
    capture_meta: dict[str, Any],
    indices: dict[str, int | None],
    output_dir: Path,
    panels: list[str],
    r_slice: slice,
    extent: list[float],
    x_label: str,
    symmetric_radius_display: bool,
    electron_log_limits: tuple[float, float],
    ion_log_limits: tuple[float, float] | None,
    field_limits: tuple[float, float],
    fraction_limits: tuple[float, float],
    delta_percent_limits: tuple[float, float],
    electron_smooth_sigma: float,
    field_smooth_sigma: float,
    dpi: int,
    style: str,
    repair_field_spikes: bool,
) -> None:
    captured_times = np.array([float(row["time_s"]) for row in frame_meta])
    electron_index = int(indices["electron"])
    field_index = int(indices["field"])
    ion_index = indices.get("positive_ion")
    field0_raw = np.asarray(frames[0, field_index, :, r_slice], dtype=float)
    spike_mask = static_field_spike_mask(field0_raw) if repair_field_spikes else None
    if spike_mask is not None:
        field0_raw = repair_masked_cells(field0_raw, spike_mask)
    initial_field = smooth2d(field0_raw, field_smooth_sigma)
    initial_field = display_array(initial_field, symmetric_radius_display=symmetric_radius_display)
    for panel in panels:
        preview_dir = output_dir / {
            "abs": "previews_absE",
            "fraction": "previews_Efraction",
            "delta": "previews_EdeltaPct",
        }[panel]
        preview_dir.mkdir(parents=True, exist_ok=True)
        for target_time in PREVIEW_TIMES_S:
            index = int(np.argmin(np.abs(captured_times - target_time)))
            electron_density = smooth2d(
                np.asarray(frames[index, electron_index, :, r_slice], dtype=float),
                electron_smooth_sigma,
            )
            electron_density = display_array(
                electron_density,
                symmetric_radius_display=symmetric_radius_display,
            )
            positive_ion_density = (
                smooth2d(
                    np.asarray(frames[index, int(ion_index), :, r_slice], dtype=float),
                    electron_smooth_sigma,
                )
                if ion_index is not None
                else None
            )
            if positive_ion_density is not None:
                positive_ion_density = display_array(
                    positive_ion_density,
                    symmetric_radius_display=symmetric_radius_display,
                )
            field_raw = np.asarray(frames[index, field_index, :, r_slice], dtype=float)
            if spike_mask is not None:
                field_raw = repair_masked_cells(field_raw, spike_mask)
            field = smooth2d(field_raw, field_smooth_sigma)
            field = display_array(field, symmetric_radius_display=symmetric_radius_display)
            time_us = float(frame_meta[index]["time_s"]) * 1.0e6
            total_e = float(frame_meta[index]["total_energetic_weight"])
            make_frame_plot(
                electron_density=electron_density,
                positive_ion_density=positive_ion_density,
                field=field,
                initial_field=initial_field,
                panel=panel,
                extent=extent,
                x_label=x_label,
                time_us=time_us,
                total_e=total_e,
                title="Profiled RREA preview",
                electron_log_limits=electron_log_limits,
                ion_log_limits=ion_log_limits,
                field_limits=field_limits,
                fraction_limits=fraction_limits,
                delta_percent_limits=delta_percent_limits,
                output_path=preview_dir / f"preview_{target_time * 1e6:08.3f}us.png",
                dpi=dpi,
                style=style,
            )


def render(
    input_dir: Path,
    output_dir: Path,
    *,
    write_compact_npz: bool,
    r_max_display_m: float | None,
    symmetric_radius_display: bool,
    electron_smooth_sigma: float,
    field_smooth_sigma: float,
    field_panel: str,
    layout: str,
    crf: int,
    preset: str,
    dpi: int,
    preview_only: bool,
    render_combined: bool,
    style: str,
    time_warp: bool,
    warp_only: bool,
    warp_spec: str,
    lightcurve_inset: bool,
    repair_field_spikes: bool,
    weak_tgf_threshold: float,
    jobs: int,
    electron_log_limits_override: tuple[float, float] | None,
    positive_ion_log_limits_override: tuple[float, float] | None,
    field_limits_kvpm_override: tuple[float, float] | None,
    field_fraction_limits_override: tuple[float, float] | None,
    field_delta_percent_limits_override: tuple[float, float] | None,
) -> dict[str, Any]:
    frames, frame_meta, capture_meta, render_map = load_frames(input_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    r_slice, base_extent = crop_columns(capture_meta, r_max_display_m)
    extent, x_label = display_extent_and_xlabel(
        base_extent,
        symmetric_radius_display=symmetric_radius_display,
    )
    indices = frame_array_indices(capture_meta, frames)
    panels = panel_names(field_panel)
    have_ion = indices["positive_ion"] is not None
    if layout == "grid":
        if not have_ion:
            raise SystemExit(
                "--layout grid needs the positive-ion capture array; "
                "use --layout row for captures without it"
            )
        needed_field_kinds = {"abs", "fraction"}
    else:
        needed_field_kinds = set(panels)
    missing_limits = (
        electron_log_limits_override is None
        or (have_ion and positive_ion_log_limits_override is None)
        or ("abs" in needed_field_kinds and field_limits_kvpm_override is None)
        or ("fraction" in needed_field_kinds and field_fraction_limits_override is None)
        or ("delta" in needed_field_kinds and field_delta_percent_limits_override is None)
    )
    if missing_limits:
        electron_limits, ion_limits, field_limits, fraction_limits, delta_percent_limits = compute_limits(
            frames,
            indices,
            r_slice,
            electron_smooth_sigma=electron_smooth_sigma,
            field_smooth_sigma=field_smooth_sigma,
        )
    else:
        print("all needed color limits fixed on the command line; skipping the limits pass", file=sys.stderr)
        electron_limits = (-3.0, 3.0)
        ion_limits = None
        field_limits = (0.0, 1.0)
        fraction_limits = (0.9, 1.1)
        delta_percent_limits = (-10.0, 10.0)
    if electron_log_limits_override is not None:
        electron_limits = electron_log_limits_override
    if positive_ion_log_limits_override is not None:
        ion_limits = positive_ion_log_limits_override
    if not have_ion:
        ion_limits = None
    if field_limits_kvpm_override is not None:
        field_limits = field_limits_kvpm_override
    if field_fraction_limits_override is not None:
        fraction_limits = field_fraction_limits_override
    if field_delta_percent_limits_override is not None:
        delta_percent_limits = field_delta_percent_limits_override
    fps = int(render_map.get("fps", 24))
    peak_energetic = max(
        (float(row["total_energetic_weight"]) for row in frame_meta),
        default=0.0,
    )
    weak_tgf = weak_tgf_threshold > 0.0 and 0.0 < peak_energetic < weak_tgf_threshold
    strong_tgf = weak_tgf_threshold > 0.0 and peak_energetic >= weak_tgf_threshold
    if weak_tgf:
        tgf_tag = " -- weak TGF"
    elif strong_tgf:
        tgf_tag = " -- TGF"
    else:
        tgf_tag = ""

    def job_spec(
        plan: list[dict[str, Any]],
        panels_grid: list[list[str]],
        title: str,
        output_path: Path,
    ) -> dict[str, Any]:
        return {
            "input_dir": str(input_dir),
            "plan": plan,
            "panels_grid": panels_grid,
            "title": title,
            "output_path": str(output_path),
            "fps": fps,
            "r_max_display_m": r_max_display_m,
            "symmetric_radius_display": symmetric_radius_display,
            "electron_log_limits": list(electron_limits),
            "ion_log_limits": None if ion_limits is None else list(ion_limits),
            "field_limits": list(field_limits),
            "fraction_limits": list(fraction_limits),
            "delta_percent_limits": list(delta_percent_limits),
            "electron_smooth_sigma": electron_smooth_sigma,
            "field_smooth_sigma": field_smooth_sigma,
            "crf": crf,
            "preset": preset,
            "dpi": dpi,
            "style": style,
            "lightcurve_inset": lightcurve_inset,
            "repair_field_spikes": repair_field_spikes,
        }

    if layout == "grid":
        panel_jobs: list[tuple[str, list[list[str]]]] = [
            ("grid", [["electron", "ion"], ["abs", "fraction"]]),
        ]
    else:
        panel_jobs = [
            (panel, [["electron"] + (["ion"] if have_ion else []) + [panel]])
            for panel in panels
        ]

    job_specs: list[dict[str, Any]] = []
    warp_movie_frames = None
    if not preview_only:
        for panel_name, panels_grid_for_job in panel_jobs:
            if not warp_only:
                for segment_name, segment_value in render_map["segments"].items():
                    plan = build_segment_plan(segment_value, frame_meta)
                    title = segment_value.get(
                        "title",
                        f"{segment_name.replace('_', ' ')} ({len(plan)} frames)",
                    ) + tgf_tag
                    output_path = output_dir / output_name(
                        segment_name,
                        panel_name,
                        r_max_display_m,
                        fps,
                        symmetric_radius_display,
                        segment_value.get("output"),
                    )
                    job_specs.append(job_spec(plan, panels_grid_for_job, title, output_path))
                if render_combined:
                    combined_plan: list[dict[str, Any]] = []
                    for segment_value in render_map["segments"].values():
                        combined_plan.extend(build_segment_plan(segment_value, frame_meta))
                    combined_path = output_dir / output_name(
                        "combined",
                        panel_name,
                        r_max_display_m,
                        fps,
                        symmetric_radius_display,
                    )
                    job_specs.append(
                        job_spec(
                            combined_plan,
                            panels_grid_for_job,
                            f"Profiled RREA{tgf_tag}, nonlinear playback time",
                            combined_path,
                        )
                    )
            if time_warp:
                warp_points = parse_warp_spec(warp_spec)
                warp_plan = build_warp_plan(frame_meta, warp_points, fps)
                warp_movie_frames = len(warp_plan)
                warp_path = output_dir / output_name(
                    "cinematic",
                    panel_name,
                    r_max_display_m,
                    fps,
                    symmetric_radius_display,
                )
                job_specs.append(
                    job_spec(
                        warp_plan,
                        panels_grid_for_job,
                        f"Profiled RREA{tgf_tag}, time-warped playback",
                        warp_path,
                    )
                )

    outputs: list[str] = []
    if job_specs:
        if jobs > 1 and len(job_specs) > 1:
            with ProcessPoolExecutor(max_workers=min(jobs, len(job_specs))) as pool:
                for finished in pool.map(_render_output_job, job_specs):
                    print(f"rendered {finished}", file=sys.stderr)
                    outputs.append(finished)
        else:
            preloaded = (frames, frame_meta, capture_meta, render_map)
            for spec in job_specs:
                outputs.append(_render_output_job(spec, preloaded=preloaded))
                print(f"rendered {outputs[-1]}", file=sys.stderr)

    write_preview_pngs(
        frames=frames,
        frame_meta=frame_meta,
        capture_meta=capture_meta,
        indices=indices,
        output_dir=output_dir,
        panels=["abs", "fraction"] if layout == "grid" else panels,
        r_slice=r_slice,
        extent=extent,
        x_label=x_label,
        symmetric_radius_display=symmetric_radius_display,
        electron_log_limits=electron_limits,
        ion_log_limits=ion_limits,
        field_limits=field_limits,
        fraction_limits=fraction_limits,
        delta_percent_limits=delta_percent_limits,
        electron_smooth_sigma=electron_smooth_sigma,
        field_smooth_sigma=field_smooth_sigma,
        dpi=dpi,
        style=style,
        repair_field_spikes=repair_field_spikes,
    )
    compact_npz = None
    if write_compact_npz:
        compact_npz = output_dir / "profiled_video_frames_compact.npz"
        np.savez_compressed(
            compact_npz,
            frames=np.asarray(frames),
            frame_metadata=np.array(json.dumps(frame_meta)),
            capture_metadata=np.array(json.dumps(capture_meta)),
            render_map=np.array(json.dumps(render_map)),
        )
    summary = {
        "status": "rendered_previews" if preview_only else "rendered",
        "frame_count": int(frames.shape[0]),
        "arrays_per_frame": capture_meta.get("arrays_per_frame"),
        "fps": fps,
        "render_settings": {
            "r_max_display_m": r_max_display_m,
            "symmetric_radius_display": symmetric_radius_display,
            "electron_smooth_sigma": electron_smooth_sigma,
            "field_smooth_sigma": field_smooth_sigma,
            "field_panel": field_panel,
            "layout": layout,
            "crf": crf,
            "preset": preset,
            "dpi": dpi,
            "preview_only": preview_only,
            "render_combined": render_combined,
            "style": style,
            "time_warp": time_warp,
            "warp_only": warp_only,
            "warp_spec": warp_spec if time_warp else None,
            "warp_movie_frames": warp_movie_frames,
            "lightcurve_inset": lightcurve_inset,
            "repair_field_spikes": repair_field_spikes,
            "weak_tgf_threshold": weak_tgf_threshold,
            "peak_energetic_weight": peak_energetic,
            "weak_tgf": weak_tgf,
            "tgf_class": "weak" if weak_tgf else ("strong" if strong_tgf else "none"),
            "jobs": jobs,
            "fixed_color_limits": {
                "electron_log_limits": electron_log_limits_override,
                "positive_ion_log_limits": positive_ion_log_limits_override,
                "field_limits_kVpm": field_limits_kvpm_override,
                "field_fraction_limits": field_fraction_limits_override,
                "field_delta_percent_limits": field_delta_percent_limits_override,
            },
        },
        "display_extent": extent,
        "base_display_extent": base_extent,
        "electron_log_limits": electron_limits,
        "positive_ion_log_limits": ion_limits,
        "field_limits_kVpm": field_limits,
        "field_fraction_limits": fraction_limits,
        "field_delta_percent_limits": delta_percent_limits,
        "outputs": outputs,
        "compact_npz": str(compact_npz) if compact_npz else None,
    }
    (output_dir / "profiled_video_render_summary.json").write_text(
        json.dumps(summary, indent=2),
        encoding="utf-8",
    )
    return summary


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_dir", type=Path)
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--no-compact-npz", action="store_true")
    parser.add_argument("--r-max-display-m", type=float, default=300.0)
    parser.add_argument(
        "--symmetric-radius-display",
        action="store_true",
        help="Mirror the RZ r>=0 arrays for display as -r..+r without changing physics data.",
    )
    parser.add_argument("--electron-smooth-sigma", type=float, default=0.7)
    parser.add_argument("--field-smooth-sigma", type=float, default=0.3)
    parser.add_argument("--field-panel", choices=PANEL_CHOICES, default="both")
    parser.add_argument(
        "--layout",
        choices=("grid", "row"),
        default="grid",
        help="Video panel layout. 'grid' (default): one MP4 per segment with a 2x2 "
        "grid -- electrons and positive ions on top, |E| and field fraction on the "
        "bottom (--field-panel then only affects preview stills). 'row': legacy "
        "1x3 row with one MP4 per --field-panel choice.",
    )
    parser.add_argument("--crf", type=int, default=14)
    parser.add_argument("--preset", default="slow")
    parser.add_argument("--dpi", type=int, default=180)
    parser.add_argument("--preview-only", action="store_true")
    parser.add_argument("--render-combined", action="store_true")
    parser.add_argument(
        "--style",
        choices=("default", "dark"),
        default="default",
        help="Matplotlib style for all products; 'dark' uses dark_background.",
    )
    parser.add_argument(
        "--time-warp",
        action="store_true",
        help="Additionally render one time-warped 'cinematic' MP4 per panel with "
        "nonlinear playback speed and data-space frame interpolation.",
    )
    parser.add_argument(
        "--warp-only",
        action="store_true",
        help="Render only the time-warped MP4s (implies --time-warp).",
    )
    parser.add_argument(
        "--warp-spec",
        default=DEFAULT_WARP_SPEC,
        help="Comma-separated 'sim_time_us:playback_rate_us_per_s' control points; "
        "rates are interpolated linearly in simulation time between points. "
        f"Default: {DEFAULT_WARP_SPEC}",
    )
    parser.add_argument(
        "--lightcurve-inset",
        action="store_true",
        help="Draw a small N(>=1 MeV) light-curve inset with a moving time cursor.",
    )
    parser.add_argument(
        "--weak-tgf-threshold",
        type=float,
        default=1.0e16,
        help="Tag titles with 'weak TGF' when the peak N(>=1 MeV) over the run "
        "stays below this count (default 1e16; 0 disables the tag).",
    )
    parser.add_argument(
        "--repair-static-field-spikes",
        action="store_true",
        help="Repair static box-boundary |E| sampling artifacts (cells already far "
        "above the imposed profile at t=0) with a neighborhood median before display.",
    )
    parser.add_argument(
        "--jobs",
        type=int,
        default=1,
        help="Render this many MP4 outputs in parallel worker processes.",
    )
    parser.add_argument(
        "--electron-log-limits",
        help="Fixed log10 color limits for energetic-electron density, e.g. '-12,2'.",
    )
    parser.add_argument(
        "--positive-ion-log-limits",
        help="Fixed log10 color limits for positive-ion density, e.g. '-9,6.2'.",
    )
    parser.add_argument(
        "--field-limits-kvpm",
        help="Fixed absolute-field color limits in kV/m, e.g. '0,81'.",
    )
    parser.add_argument(
        "--field-fraction-limits",
        help="Fixed |E|/|E_initial| color limits, e.g. '0.9995,1.0005'.",
    )
    parser.add_argument(
        "--field-delta-percent-limits",
        help="Fixed percent-change color limits, e.g. '-0.05,0.05'.",
    )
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
    if args.jobs < 1:
        raise SystemExit("--jobs must be >= 1")
    if args.warp_only:
        args.time_warp = True
    parse_warp_spec(args.warp_spec)
    args.electron_log_limits = parse_limits(args.electron_log_limits, "--electron-log-limits")
    args.positive_ion_log_limits = parse_limits(
        args.positive_ion_log_limits,
        "--positive-ion-log-limits",
    )
    args.field_limits_kvpm = parse_limits(args.field_limits_kvpm, "--field-limits-kvpm")
    args.field_fraction_limits = parse_limits(
        args.field_fraction_limits,
        "--field-fraction-limits",
    )
    args.field_delta_percent_limits = parse_limits(
        args.field_delta_percent_limits,
        "--field-delta-percent-limits",
    )
    return args


def main() -> None:
    args = parse_args()
    summary = render(
        args.input_dir,
        args.output_dir,
        write_compact_npz=not args.no_compact_npz,
        r_max_display_m=args.r_max_display_m,
        symmetric_radius_display=args.symmetric_radius_display,
        electron_smooth_sigma=args.electron_smooth_sigma,
        field_smooth_sigma=args.field_smooth_sigma,
        field_panel=args.field_panel,
        layout=args.layout,
        crf=args.crf,
        preset=args.preset,
        dpi=args.dpi,
        preview_only=args.preview_only,
        render_combined=args.render_combined,
        style=args.style,
        time_warp=args.time_warp,
        warp_only=args.warp_only,
        warp_spec=args.warp_spec,
        lightcurve_inset=args.lightcurve_inset,
        repair_field_spikes=args.repair_static_field_spikes,
        weak_tgf_threshold=args.weak_tgf_threshold,
        jobs=args.jobs,
        electron_log_limits_override=args.electron_log_limits,
        positive_ion_log_limits_override=args.positive_ion_log_limits,
        field_limits_kvpm_override=args.field_limits_kvpm,
        field_fraction_limits_override=args.field_fraction_limits,
        field_delta_percent_limits_override=args.field_delta_percent_limits,
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
