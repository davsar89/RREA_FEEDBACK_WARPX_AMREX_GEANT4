#!/usr/bin/env python3
"""Incrementally update cached preview videos for a live RREA video run.

This script is meant for long local runs where ``video_frames.bin`` is still
being appended by WarpX.  It reads only complete frames, renders missing PNGs
into a persistent cache, then rebuilds MP4 files from the cached PNG sequence.
Color limits are fixed from an existing render summary by default so old and
new cached PNGs stay visually consistent.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import shutil
import subprocess
from pathlib import Path
from typing import Any

import numpy as np

import render_rrea_profiled_video as renderer


def load_csv_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def write_csv_rows(path: Path, rows: list[dict[str, str]]) -> None:
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def complete_frame_count(
    *,
    raw_path: Path,
    metadata_rows: list[dict[str, str]],
    capture_meta: dict[str, Any],
) -> tuple[int, int]:
    arrays = capture_meta.get("arrays_per_frame") or [
        "n_energetic_e_ge_threshold_m3",
        "abs_E_kVpm",
    ]
    bytes_per_frame = (
        len(arrays)
        * int(capture_meta["nr"])
        * int(capture_meta["nz"])
        * int(capture_meta["real_size_bytes"])
    )
    complete_by_raw = raw_path.stat().st_size // bytes_per_frame
    return min(len(metadata_rows), complete_by_raw), bytes_per_frame


def read_frame(
    *,
    raw_path: Path,
    capture_index: int,
    capture_meta: dict[str, Any],
    bytes_per_frame: int,
) -> np.ndarray:
    arrays = capture_meta.get("arrays_per_frame") or [
        "n_energetic_e_ge_threshold_m3",
        "abs_E_kVpm",
    ]
    dtype = renderer.dtype_from_real_size(int(capture_meta["real_size_bytes"]))
    nr = int(capture_meta["nr"])
    nz = int(capture_meta["nz"])
    with raw_path.open("rb") as handle:
        handle.seek(capture_index * bytes_per_frame)
        blob = handle.read(bytes_per_frame)
    if len(blob) != bytes_per_frame:
        raise SystemExit(f"incomplete frame {capture_index}: got {len(blob)} bytes")
    return np.frombuffer(blob, dtype=dtype).reshape((len(arrays), nz, nr))


def filter_render_map(render_map: dict[str, Any], frame_count: int) -> dict[str, Any]:
    filtered = json.loads(json.dumps(render_map))
    for segment in filtered.get("segments", {}).values():
        segment["frames"] = [
            frame
            for frame in segment.get("frames", [])
            if int(frame.get("capture_index", -1)) < frame_count
        ]
    filtered["partial_preview_frame_count"] = frame_count
    return filtered


def default_limits_from_summary(path: Path) -> dict[str, Any]:
    if not path.exists():
        return {}
    summary = json.loads(path.read_text(encoding="utf-8"))
    return {
        "electron_log_limits": summary.get("electron_log_limits"),
        "positive_ion_log_limits": summary.get("positive_ion_log_limits"),
        "field_limits_kVpm": summary.get("field_limits_kVpm"),
        "field_fraction_limits": summary.get("field_fraction_limits"),
        "field_delta_percent_limits": summary.get("field_delta_percent_limits"),
    }


def tuple_or_none(value: Any) -> tuple[float, float] | None:
    if value is None:
        return None
    if len(value) != 2:
        raise SystemExit(f"expected two-value limit, got {value!r}")
    lo, hi = float(value[0]), float(value[1])
    if not (math.isfinite(lo) and math.isfinite(hi)) or hi <= lo:
        raise SystemExit(f"invalid color limits: {value!r}")
    return lo, hi


def parse_limit_override(text: str | None, name: str) -> list[float] | None:
    if text is None:
        return None
    parts = [part.strip() for part in text.replace(",", " ").split() if part.strip()]
    if len(parts) != 2:
        raise SystemExit(f"{name} must contain exactly two numbers")
    lo, hi = float(parts[0]), float(parts[1])
    if not (math.isfinite(lo) and math.isfinite(hi)) or hi <= lo:
        raise SystemExit(f"{name} must be finite with hi > lo")
    return [lo, hi]


def compute_limits_if_needed(
    *,
    raw_path: Path,
    rows: list[dict[str, str]],
    capture_meta: dict[str, Any],
    bytes_per_frame: int,
    frame_count: int,
    indices: dict[str, int | None],
    r_slice: slice,
    electron_smooth_sigma: float,
    field_smooth_sigma: float,
    limits: dict[str, Any],
) -> dict[str, Any]:
    needed = [
        "electron_log_limits",
        "field_limits_kVpm",
        "field_fraction_limits",
        "field_delta_percent_limits",
    ]
    if all(limits.get(name) is not None for name in needed):
        return limits

    # Fallback for first-ever use: load all complete frames and ask the full
    # renderer to compute limits.  Subsequent updates should use the stored
    # summary and avoid this path.
    frames = np.stack(
        [
            read_frame(
                raw_path=raw_path,
                capture_index=index,
                capture_meta=capture_meta,
                bytes_per_frame=bytes_per_frame,
            )
            for index in range(frame_count)
        ],
        axis=0,
    )
    electron, ion, field, fraction, delta = renderer.compute_limits(
        frames,
        indices,
        r_slice,
        electron_smooth_sigma=electron_smooth_sigma,
        field_smooth_sigma=field_smooth_sigma,
    )
    limits.setdefault("electron_log_limits", list(electron))
    limits.setdefault("positive_ion_log_limits", None if ion is None else list(ion))
    limits.setdefault("field_limits_kVpm", list(field))
    limits.setdefault("field_fraction_limits", list(fraction))
    limits.setdefault("field_delta_percent_limits", list(delta))
    return limits


def render_cached_frame(
    *,
    raw_path: Path,
    capture_index: int,
    output_path: Path,
    rows: list[dict[str, str]],
    capture_meta: dict[str, Any],
    bytes_per_frame: int,
    indices: dict[str, int | None],
    r_slice: slice,
    extent: list[float],
    x_label: str,
    symmetric_radius_display: bool,
    initial_field: np.ndarray,
    panel: str,
    title: str,
    limits: dict[str, Any],
    electron_smooth_sigma: float,
    field_smooth_sigma: float,
    dpi: int,
) -> None:
    frame = read_frame(
        raw_path=raw_path,
        capture_index=capture_index,
        capture_meta=capture_meta,
        bytes_per_frame=bytes_per_frame,
    )
    electron = renderer.smooth2d(
        np.asarray(frame[int(indices["electron"]), :, r_slice], dtype=float),
        electron_smooth_sigma,
    )
    electron = renderer.display_array(electron, symmetric_radius_display=symmetric_radius_display)
    ion_index = indices.get("positive_ion")
    positive_ion = None
    if ion_index is not None:
        positive_ion = renderer.smooth2d(
            np.asarray(frame[int(ion_index), :, r_slice], dtype=float),
            electron_smooth_sigma,
        )
        positive_ion = renderer.display_array(
            positive_ion,
            symmetric_radius_display=symmetric_radius_display,
        )
    field = renderer.smooth2d(
        np.asarray(frame[int(indices["field"]), :, r_slice], dtype=float),
        field_smooth_sigma,
    )
    field = renderer.display_array(field, symmetric_radius_display=symmetric_radius_display)
    meta = rows[capture_index]
    renderer.make_frame_plot(
        electron_density=electron,
        positive_ion_density=positive_ion,
        field=field,
        initial_field=initial_field,
        panel=panel,
        extent=extent,
        x_label=x_label,
        time_us=float(meta["time_s"]) * 1.0e6,
        total_e=float(meta["total_energetic_weight"]),
        title=title,
        electron_log_limits=tuple_or_none(limits["electron_log_limits"]) or (-3.0, 3.0),
        ion_log_limits=tuple_or_none(limits.get("positive_ion_log_limits")),
        field_limits=tuple_or_none(limits["field_limits_kVpm"]) or (0.0, 1.0),
        fraction_limits=tuple_or_none(limits["field_fraction_limits"]) or (0.999, 1.001),
        delta_percent_limits=tuple_or_none(limits["field_delta_percent_limits"]) or (-0.1, 0.1),
        output_path=output_path,
        dpi=dpi,
    )


def encode_mp4(
    *,
    frame_dir: Path,
    output_path: Path,
    fps: int,
    crf: int,
    preset: str,
    frame_count: int,
) -> None:
    ffmpeg = shutil.which("ffmpeg")
    if not ffmpeg:
        raise SystemExit("ffmpeg is required")
    if frame_count <= 0:
        return
    cmd = [
        ffmpeg,
        "-y",
        "-loglevel",
        "warning",
        "-framerate",
        str(fps),
        "-i",
        str(frame_dir / "frame_%05d.png"),
        "-frames:v",
        str(frame_count),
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


def render_incremental(args: argparse.Namespace) -> dict[str, Any]:
    input_dir = args.input_dir
    output_dir = args.output_dir or input_dir / "rendered_video_incremental"
    video_dir = input_dir / "rrea_video"
    raw_path = video_dir / "video_frames.bin"
    capture_meta = json.loads((video_dir / "video_capture_metadata.json").read_text(encoding="utf-8"))
    all_rows = load_csv_rows(video_dir / "video_frame_metadata.csv")
    frame_count, bytes_per_frame = complete_frame_count(
        raw_path=raw_path,
        metadata_rows=all_rows,
        capture_meta=capture_meta,
    )
    rows = all_rows[:frame_count]
    if not rows:
        raise SystemExit("no complete frames are available")
    output_dir.mkdir(parents=True, exist_ok=True)
    write_csv_rows(output_dir / "incremental_frame_metadata_snapshot.csv", rows)

    render_map = filter_render_map(
        json.loads((input_dir / "video_render_map.json").read_text(encoding="utf-8")),
        frame_count,
    )
    (output_dir / "incremental_video_render_map.json").write_text(
        json.dumps(render_map, indent=2),
        encoding="utf-8",
    )

    r_slice, base_extent = renderer.crop_columns(capture_meta, args.r_max_display_m)
    extent, x_label = renderer.display_extent_and_xlabel(
        base_extent,
        symmetric_radius_display=args.symmetric_radius_display,
    )
    indices = renderer.frame_array_indices(capture_meta, np.empty((1, len(capture_meta.get("arrays_per_frame", [])), 1, 1)))
    initial = read_frame(
        raw_path=raw_path,
        capture_index=0,
        capture_meta=capture_meta,
        bytes_per_frame=bytes_per_frame,
    )
    initial_field = renderer.smooth2d(
        np.asarray(initial[int(indices["field"]), :, r_slice], dtype=float),
        args.field_smooth_sigma,
    )
    initial_field = renderer.display_array(
        initial_field,
        symmetric_radius_display=args.symmetric_radius_display,
    )

    limit_source = args.freeze_limits_from or (output_dir / "profiled_video_render_summary.json")
    if not limit_source.exists():
        legacy = input_dir / "rendered_video" / "profiled_video_render_summary.json"
        if legacy.exists():
            limit_source = legacy
    limits = default_limits_from_summary(limit_source)
    if args.reset_limits:
        limits = {}
    overrides = {
        "electron_log_limits": args.electron_log_limits,
        "positive_ion_log_limits": args.positive_ion_log_limits,
        "field_limits_kVpm": args.field_limits_kvpm,
        "field_fraction_limits": args.field_fraction_limits,
        "field_delta_percent_limits": args.field_delta_percent_limits,
    }
    for key, value in overrides.items():
        if value is not None:
            limits[key] = value
    limits = compute_limits_if_needed(
        raw_path=raw_path,
        rows=rows,
        capture_meta=capture_meta,
        bytes_per_frame=bytes_per_frame,
        frame_count=frame_count,
        indices=indices,
        r_slice=r_slice,
        electron_smooth_sigma=args.electron_smooth_sigma,
        field_smooth_sigma=args.field_smooth_sigma,
        limits=limits,
    )

    panels = renderer.panel_names(args.field_panel)
    fps = int(render_map.get("fps", 24))
    outputs: list[str] = []
    rendered_new = 0
    skipped_existing = 0
    for panel in panels:
        for segment_name, segment_value in render_map.get("segments", {}).items():
            frames = segment_value.get("frames", [])
            if not frames:
                continue
            frame_dir = output_dir / "frame_cache" / panel / segment_name
            frame_dir.mkdir(parents=True, exist_ok=True)
            for movie_index, mapping in enumerate(frames):
                capture_index = int(mapping["capture_index"])
                png = frame_dir / f"frame_{movie_index:05d}.png"
                if png.exists() and png.stat().st_size > 0 and not args.force_frames:
                    skipped_existing += 1
                    continue
                render_cached_frame(
                    raw_path=raw_path,
                    capture_index=capture_index,
                    output_path=png,
                    rows=rows,
                    capture_meta=capture_meta,
                    bytes_per_frame=bytes_per_frame,
                    indices=indices,
                    r_slice=r_slice,
                    extent=extent,
                    x_label=x_label,
                    symmetric_radius_display=args.symmetric_radius_display,
                    initial_field=initial_field,
                    panel=panel,
                    title=segment_value.get("title", "Profiled RREA"),
                    limits=limits,
                    electron_smooth_sigma=args.electron_smooth_sigma,
                    field_smooth_sigma=args.field_smooth_sigma,
                    dpi=args.dpi,
                )
                rendered_new += 1
            output_path = output_dir / renderer.output_name(
                segment_name,
                panel,
                args.r_max_display_m,
                fps,
                args.symmetric_radius_display,
                segment_value.get("output"),
            )
            encode_mp4(
                frame_dir=frame_dir,
                output_path=output_path,
                fps=fps,
                crf=args.crf,
                preset=args.preset,
                frame_count=len(frames),
            )
            outputs.append(str(output_path))

    summary = {
        "status": "incremental_rendered",
        "input_dir": str(input_dir),
        "output_dir": str(output_dir),
        "frame_count": frame_count,
        "last_time_s": float(rows[-1]["time_s"]),
        "last_step": int(rows[-1]["step"]),
        "last_energetic_weight": float(rows[-1]["total_energetic_weight"]),
        "rendered_new_png_frames": rendered_new,
        "skipped_existing_png_frames": skipped_existing,
        "display_extent": extent,
        "base_display_extent": base_extent,
        "limits_source": str(limit_source) if limit_source.exists() and not args.reset_limits else "computed",
        "electron_log_limits": limits.get("electron_log_limits"),
        "positive_ion_log_limits": limits.get("positive_ion_log_limits"),
        "field_limits_kVpm": limits.get("field_limits_kVpm"),
        "field_fraction_limits": limits.get("field_fraction_limits"),
        "field_delta_percent_limits": limits.get("field_delta_percent_limits"),
        "outputs": outputs,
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
    parser.add_argument("--freeze-limits-from", type=Path)
    parser.add_argument("--reset-limits", action="store_true")
    parser.add_argument("--force-frames", action="store_true")
    parser.add_argument("--r-max-display-m", type=float, default=600.0)
    parser.add_argument("--symmetric-radius-display", action="store_true")
    parser.add_argument("--electron-smooth-sigma", type=float, default=0.7)
    parser.add_argument("--field-smooth-sigma", type=float, default=0.3)
    parser.add_argument("--field-panel", choices=renderer.PANEL_CHOICES, default="both")
    parser.add_argument("--electron-log-limits")
    parser.add_argument("--positive-ion-log-limits")
    parser.add_argument("--field-limits-kvpm")
    parser.add_argument("--field-fraction-limits")
    parser.add_argument("--field-delta-percent-limits")
    parser.add_argument("--crf", type=int, default=14)
    parser.add_argument("--preset", default="slow")
    parser.add_argument("--dpi", type=int, default=180)
    args = parser.parse_args()
    if args.r_max_display_m <= 0.0:
        raise SystemExit("--r-max-display-m must be positive")
    args.electron_log_limits = parse_limit_override(
        args.electron_log_limits,
        "--electron-log-limits",
    )
    args.positive_ion_log_limits = parse_limit_override(
        args.positive_ion_log_limits,
        "--positive-ion-log-limits",
    )
    args.field_limits_kvpm = parse_limit_override(
        args.field_limits_kvpm,
        "--field-limits-kvpm",
    )
    args.field_fraction_limits = parse_limit_override(
        args.field_fraction_limits,
        "--field-fraction-limits",
    )
    args.field_delta_percent_limits = parse_limit_override(
        args.field_delta_percent_limits,
        "--field-delta-percent-limits",
    )
    return args


def main() -> None:
    summary = render_incremental(parse_args())
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
