#!/usr/bin/env python3
"""Render compact Gourbin profiled-video frames to high-quality MP4s and previews."""

from __future__ import annotations

import argparse
import csv
import json
import math
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any, Iterable

import numpy as np


PANEL_CHOICES = ("abs", "fraction", "delta", "both", "all")
PREVIEW_TIMES_S = [0.0, 0.25e-6, 0.5e-6, 1.0e-6, 10.0e-6, 50.0e-6, 100.0e-6]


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
        input_dir / "profiled_video_frames_compact.npz",
    ]


def load_frames(input_dir: Path) -> tuple[np.ndarray, list[dict[str, Any]], dict[str, Any], dict[str, Any]]:
    video_dir = input_dir / "gourbin_video"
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
        data = np.fromfile(raw_path, dtype=dtype)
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
    tmp = np.apply_along_axis(lambda row: np.convolve(row, kernel, mode="same"), 1, values)
    return np.apply_along_axis(lambda col: np.convolve(col, kernel, mode="same"), 0, tmp)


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
    panel_tag = {"abs": "absE", "fraction": "Efraction", "delta": "EdeltaPct"}[panel]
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
) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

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
    if panel == "fraction":
        field_plot = fraction
        field_label = "|E| / |E(t=0)|"
        field_title = f"Field fraction, autoscaled around 1\ntime = {time_us:.3f} us"
        limits = fraction_limits
        cmap_field = "coolwarm"
    elif panel == "delta":
        field_plot = 100.0 * (fraction - 1.0)
        field_label = "100 * (|E| / |E(t=0)| - 1) (%)"
        field_title = f"Field change from initial (%)\ntime = {time_us:.3f} us"
        limits = delta_percent_limits
        cmap_field = "coolwarm"
    else:
        field_plot = field
        field_label = "|E| (kV/m)"
        field_title = f"Electric-field magnitude |E|\ntime = {time_us:.3f} us"
        limits = field_limits
        cmap_field = "viridis"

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
        cmap=cmap_field,
        vmin=limits[0],
        vmax=limits[1],
        interpolation="bilinear",
    )
    field_axis.set_title(field_title)
    field_axis.set_xlabel(x_label)
    field_axis.set_ylabel("altitude MSL (km)")
    cb2 = fig.colorbar(im2, ax=field_axis)
    cb2.set_label(field_label)

    fig.suptitle(title, fontsize=13)
    fig.savefig(output_path, dpi=dpi)
    plt.close(fig)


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


def render_frames_to_mp4(
    *,
    frames: np.ndarray,
    frame_meta: list[dict[str, Any]],
    capture_meta: dict[str, Any],
    indices: dict[str, int | None],
    segment: dict[str, Any],
    panel: str,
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
) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    ffmpeg = shutil.which("ffmpeg")
    if not ffmpeg:
        raise SystemExit("ffmpeg is required to render MP4 videos")

    electron_index = int(indices["electron"])
    field_index = int(indices["field"])
    ion_index = indices.get("positive_ion")
    has_ion_panel = ion_index is not None and ion_log_limits is not None
    initial_field = smooth2d(
        np.asarray(frames[0, field_index, :, r_slice], dtype=float),
        field_smooth_sigma,
    )
    initial_field = display_array(initial_field, symmetric_radius_display=symmetric_radius_display)
    cmap_e = plt.get_cmap("magma").copy()
    cmap_e.set_bad("black")
    if has_ion_panel:
        cmap_i = plt.get_cmap("plasma").copy()
        cmap_i.set_bad("black")
    if panel == "fraction":
        field_label = "|E| / |E(t=0)|"
        field_title_prefix = "Field fraction, autoscaled around 1"
        field_limits_for_panel = fraction_limits
        cmap_field = "coolwarm"
    elif panel == "delta":
        field_label = "100 * (|E| / |E(t=0)| - 1) (%)"
        field_title_prefix = "Field change from initial (%)"
        field_limits_for_panel = delta_percent_limits
        cmap_field = "coolwarm"
    else:
        field_label = "|E| (kV/m)"
        field_title_prefix = "Electric-field magnitude |E|"
        field_limits_for_panel = field_limits
        cmap_field = "viridis"

    with tempfile.TemporaryDirectory(prefix="gourbin_video_frames_") as tmp:
        tmp_dir = Path(tmp)
        first_mapping = segment["frames"][0]
        first_index = int(first_mapping["capture_index"])
        first_electron = smooth2d(
            np.asarray(frames[first_index, electron_index, :, r_slice], dtype=float),
            electron_smooth_sigma,
        )
        first_electron = display_array(first_electron, symmetric_radius_display=symmetric_radius_display)
        first_ion = (
            smooth2d(
                np.asarray(frames[first_index, int(ion_index), :, r_slice], dtype=float),
                electron_smooth_sigma,
            )
            if has_ion_panel
            else None
        )
        if first_ion is not None:
            first_ion = display_array(first_ion, symmetric_radius_display=symmetric_radius_display)
        first_field = smooth2d(
            np.asarray(frames[first_index, field_index, :, r_slice], dtype=float),
            field_smooth_sigma,
        )
        first_field = display_array(first_field, symmetric_radius_display=symmetric_radius_display)
        first_meta = frame_meta[first_index]
        first_time_us = float(first_meta["time_s"]) * 1.0e6
        first_total_e = float(first_meta["total_energetic_weight"])

        fig, axes = plt.subplots(
            1,
            3 if has_ion_panel else 2,
            figsize=(21.5, 6.2) if has_ion_panel else (15.5, 6.4),
            constrained_layout=True,
        )
        im0 = axes[0].imshow(
            electron_log_for_plot(first_electron),
            origin="lower",
            aspect="auto",
            extent=extent,
            cmap=cmap_e,
            vmin=electron_log_limits[0],
            vmax=electron_log_limits[1],
            interpolation="bilinear",
        )
        title0 = axes[0].set_title(
            f"Energetic electrons, E >= 1 MeV\nN_view = {first_total_e:.3e}"
        )
        axes[0].set_xlabel(x_label)
        axes[0].set_ylabel("altitude MSL (km)")
        cb0 = fig.colorbar(im0, ax=axes[0])
        cb0.set_label("log10 smoothed weighted density (m^-3)")

        if has_ion_panel:
            im1 = axes[1].imshow(
                electron_log_for_plot(first_ion),
                origin="lower",
                aspect="auto",
                extent=extent,
                cmap=cmap_i,
                vmin=ion_log_limits[0],
                vmax=ion_log_limits[1],
                interpolation="bilinear",
            )
            title1 = axes[1].set_title("Positive ions on AMReX mesh")
            axes[1].set_xlabel(x_label)
            axes[1].set_ylabel("altitude MSL (km)")
            cb1 = fig.colorbar(im1, ax=axes[1])
            cb1.set_label("log10 positive ion density (m^-3)")
            field_axis = axes[2]
        else:
            im1 = None
            title1 = None
            field_axis = axes[1]

        im2 = field_axis.imshow(
            field_for_panel(first_field, initial_field, panel),
            origin="lower",
            aspect="auto",
            extent=extent,
            cmap=cmap_field,
            vmin=field_limits_for_panel[0],
            vmax=field_limits_for_panel[1],
            interpolation="bilinear",
        )
        title2 = field_axis.set_title(f"{field_title_prefix}\ntime = {first_time_us:.3f} us")
        field_axis.set_xlabel(x_label)
        field_axis.set_ylabel("altitude MSL (km)")
        cb2 = fig.colorbar(im2, ax=field_axis)
        cb2.set_label(field_label)
        fig.suptitle(segment.get("title", "Profiled RREA"), fontsize=13)

        for movie_index, mapping in enumerate(segment["frames"]):
            capture_index = int(mapping["capture_index"])
            electron_density = smooth2d(
                np.asarray(frames[capture_index, electron_index, :, r_slice], dtype=float),
                electron_smooth_sigma,
            )
            electron_density = display_array(
                electron_density,
                symmetric_radius_display=symmetric_radius_display,
            )
            positive_ion_density = (
                smooth2d(
                    np.asarray(frames[capture_index, int(ion_index), :, r_slice], dtype=float),
                    electron_smooth_sigma,
                )
                if has_ion_panel
                else None
            )
            if positive_ion_density is not None:
                positive_ion_density = display_array(
                    positive_ion_density,
                    symmetric_radius_display=symmetric_radius_display,
                )
            field = smooth2d(
                np.asarray(frames[capture_index, field_index, :, r_slice], dtype=float),
                field_smooth_sigma,
            )
            field = display_array(field, symmetric_radius_display=symmetric_radius_display)
            meta = frame_meta[capture_index]
            time_us = float(meta["time_s"]) * 1.0e6
            total_e = float(meta["total_energetic_weight"])
            im0.set_data(electron_log_for_plot(electron_density))
            if has_ion_panel and im1 is not None:
                im1.set_data(electron_log_for_plot(positive_ion_density))
            im2.set_data(field_for_panel(field, initial_field, panel))
            title0.set_text(f"Energetic electrons, E >= 1 MeV\nN_view = {total_e:.3e}")
            title2.set_text(f"{field_title_prefix}\ntime = {time_us:.3f} us")
            fig.savefig(tmp_dir / f"frame_{movie_index:05d}.png", dpi=dpi)
        plt.close(fig)

        cmd = [
            ffmpeg,
            "-y",
            "-loglevel",
            "warning",
            "-framerate",
            str(fps),
            "-i",
            str(tmp_dir / "frame_%05d.png"),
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
        subprocess.run(cmd, check=True)
    if not output_path.exists() or output_path.stat().st_size <= 0:
        raise SystemExit(f"failed to render nonempty video: {output_path}")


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
) -> None:
    captured_times = np.array([float(row["time_s"]) for row in frame_meta])
    electron_index = int(indices["electron"])
    field_index = int(indices["field"])
    ion_index = indices.get("positive_ion")
    initial_field = smooth2d(
        np.asarray(frames[0, field_index, :, r_slice], dtype=float),
        field_smooth_sigma,
    )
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
            field = smooth2d(
                np.asarray(frames[index, field_index, :, r_slice], dtype=float),
                field_smooth_sigma,
            )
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
    crf: int,
    preset: str,
    dpi: int,
    preview_only: bool,
    render_combined: bool,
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
    electron_limits, ion_limits, field_limits, fraction_limits, delta_percent_limits = compute_limits(
        frames,
        indices,
        r_slice,
        electron_smooth_sigma=electron_smooth_sigma,
        field_smooth_sigma=field_smooth_sigma,
    )
    if electron_log_limits_override is not None:
        electron_limits = electron_log_limits_override
    if positive_ion_log_limits_override is not None:
        ion_limits = positive_ion_log_limits_override
    if field_limits_kvpm_override is not None:
        field_limits = field_limits_kvpm_override
    if field_fraction_limits_override is not None:
        fraction_limits = field_fraction_limits_override
    if field_delta_percent_limits_override is not None:
        delta_percent_limits = field_delta_percent_limits_override
    fps = int(render_map.get("fps", 24))
    panels = panel_names(field_panel)
    outputs: list[str] = []
    if not preview_only:
        for panel in panels:
            for segment_name, segment_value in render_map["segments"].items():
                segment = dict(segment_value)
                segment["title"] = segment_value.get(
                    "title",
                    f"{segment_name.replace('_', ' ')} ({len(segment['frames'])} frames)",
                )
                output_path = output_dir / output_name(
                    segment_name,
                    panel,
                    r_max_display_m,
                    fps,
                    symmetric_radius_display,
                    segment_value.get("output"),
                )
                render_frames_to_mp4(
                    frames=frames,
                    frame_meta=frame_meta,
                    capture_meta=capture_meta,
                    indices=indices,
                    segment=segment,
                    panel=panel,
                    output_path=output_path,
                    fps=fps,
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
                    crf=crf,
                    preset=preset,
                    dpi=dpi,
                )
                outputs.append(str(output_path))

            if render_combined:
                combined_frames: list[dict[str, Any]] = []
                for segment in render_map["segments"].values():
                    combined_frames.extend(segment["frames"])
                combined = {
                    "title": "Profiled RREA 0 to 100 us, nonlinear playback time",
                    "frames": combined_frames,
                }
                combined_path = output_dir / output_name(
                    "combined",
                    panel,
                    r_max_display_m,
                    fps,
                    symmetric_radius_display,
                )
                render_frames_to_mp4(
                    frames=frames,
                    frame_meta=frame_meta,
                    capture_meta=capture_meta,
                    indices=indices,
                    segment=combined,
                    panel=panel,
                    output_path=combined_path,
                    fps=fps,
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
                    crf=crf,
                    preset=preset,
                    dpi=dpi,
                )
                outputs.append(str(combined_path))

    write_preview_pngs(
        frames=frames,
        frame_meta=frame_meta,
        capture_meta=capture_meta,
        indices=indices,
        output_dir=output_dir,
        panels=panels,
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
    )
    compact_npz = None
    if write_compact_npz:
        compact_npz = output_dir / "profiled_video_frames_compact.npz"
        np.savez_compressed(
            compact_npz,
            frames=frames,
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
            "crf": crf,
            "preset": preset,
            "dpi": dpi,
            "preview_only": preview_only,
            "render_combined": render_combined,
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
    parser.add_argument("--crf", type=int, default=14)
    parser.add_argument("--preset", default="slow")
    parser.add_argument("--dpi", type=int, default=180)
    parser.add_argument("--preview-only", action="store_true")
    parser.add_argument("--render-combined", action="store_true")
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
        crf=args.crf,
        preset=args.preset,
        dpi=args.dpi,
        preview_only=args.preview_only,
        render_combined=args.render_combined,
        electron_log_limits_override=args.electron_log_limits,
        positive_ion_log_limits_override=args.positive_ion_log_limits,
        field_limits_kvpm_override=args.field_limits_kvpm,
        field_fraction_limits_override=args.field_fraction_limits,
        field_delta_percent_limits_override=args.field_delta_percent_limits,
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
