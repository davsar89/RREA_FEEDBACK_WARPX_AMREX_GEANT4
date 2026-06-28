#!/usr/bin/env python3
"""Create a tiny synthetic profiled-video archive and render it as a smoke test."""

from __future__ import annotations

import argparse
import csv
import json
import shutil
import tempfile
from pathlib import Path

import numpy as np

from render_gourbin_profiled_video import render


def write_json(path: Path, data: object) -> None:
    path.write_text(json.dumps(data, indent=2), encoding="utf-8")


def build_synthetic_archive(output_dir: Path) -> None:
    if output_dir.exists():
        shutil.rmtree(output_dir)
    video_dir = output_dir / "gourbin_video"
    video_dir.mkdir(parents=True)

    frame_count = 10
    nr = 64
    nz = 96
    r_max = 300.0
    z_max = 7000.0
    r = np.linspace(0.0, r_max, nr, endpoint=False) + 0.5 * r_max / nr
    z = np.linspace(0.0, z_max, nz, endpoint=False) + 0.5 * z_max / nz
    rr, zz = np.meshgrid(r, z)
    frames = np.zeros((frame_count, 3, nz, nr), dtype="<f8")
    metadata_rows = []
    for frame_index in range(frame_count):
        time_s = frame_index * 1.0e-7
        center_r = 25.0 + 5.0 * frame_index
        center_z = 2900.0 + 180.0 * frame_index
        electron = 1.0e11 * np.exp(-((rr - center_r) ** 2) / (2.0 * 16.0**2))
        electron *= np.exp(-((zz - center_z) ** 2) / (2.0 * 90.0**2))
        electron[electron < 1.0e7] = 0.0
        positive_ion = 1.8e12 * np.exp(-((rr - (center_r + 8.0)) ** 2) / (2.0 * 24.0**2))
        positive_ion *= np.exp(-((zz - (center_z - 40.0)) ** 2) / (2.0 * 130.0**2))
        positive_ion[positive_ion < 1.0e8] = 0.0
        field = 15.0 + 70.0 * np.exp(-((zz - 3150.0) ** 2) / (2.0 * 900.0**2))
        quench = 1.0 - 0.18 * np.exp(-((rr - 45.0) ** 2) / (2.0 * 35.0**2))
        quench *= 1.0 - 0.05 * frame_index / (frame_count - 1)
        frames[frame_index, 0] = electron
        frames[frame_index, 1] = positive_ion
        frames[frame_index, 2] = field * quench
        metadata_rows.append(
            {
                "write_index": frame_index,
                "capture_index": frame_index,
                "step": frame_index,
                "time_s": time_s,
                "target_time_s": time_s,
                "nr": nr,
                "nz": nz,
                "r_min_m": 0.0,
                "r_max_m": r_max,
                "z_min_m": 0.0,
                "z_max_m": z_max,
                "altitude_msl_at_z0_m": 9000.0,
                "energy_threshold_eV": 1.0e6,
                "total_energetic_weight": float(electron.sum()),
                "max_energetic_density_m3": float(electron.max()),
                "max_positive_ion_density_m3": float(positive_ion.max()),
                "min_abs_E_kVpm": float(field.min()),
                "max_abs_E_kVpm": float(field.max()),
            }
        )

    frames.tofile(video_dir / "video_frames.bin")
    write_json(
        video_dir / "video_capture_metadata.json",
        {
            "format": "gourbin_video_frames_binary_v2",
            "array_order": "z_major_r_minor",
            "arrays_per_frame": [
                "n_energetic_e_ge_threshold_m3",
                "n_positive_ion_m3",
                "abs_E_kVpm",
            ],
            "real_size_bytes": 8,
            "nr": nr,
            "nz": nz,
            "r_min_m": 0.0,
            "r_max_m": r_max,
            "z_min_m": 0.0,
            "z_max_m": z_max,
            "altitude_msl_at_z0_m": 9000.0,
            "energy_threshold_eV": 1.0e6,
            "frame_schedule_file": str(output_dir / "video_capture_steps.csv"),
            "case_id": "synthetic_video_smoke",
        },
    )
    with (video_dir / "video_frame_metadata.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(metadata_rows[0]))
        writer.writeheader()
        writer.writerows(metadata_rows)
    with (output_dir / "video_capture_steps.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["capture_index", "step", "target_time_s"])
        writer.writeheader()
        for frame_index in range(frame_count):
            writer.writerow({"capture_index": frame_index, "step": frame_index, "target_time_s": frame_index * 1.0e-7})
    write_json(
        output_dir / "video_render_map.json",
        {
            "fps": 4,
            "segments": {
                "early_0_1us": {
                    "title": "synthetic 0 to 1 us",
                    "output": "unused_by_new_renderer.mp4",
                    "frames": [
                        {
                            "frame_index": frame_index,
                            "target_time_s": frame_index * 1.0e-7,
                            "capture_index": frame_index,
                            "step": frame_index,
                            "captured_time_s": frame_index * 1.0e-7,
                        }
                        for frame_index in range(frame_count)
                    ],
                },
                "late_1_100us": {
                    "title": "synthetic 1 to 100 us",
                    "output": "unused_by_new_renderer_late.mp4",
                    "frames": [
                        {
                            "frame_index": frame_index,
                            "target_time_s": frame_index * 1.0e-7,
                            "capture_index": frame_index,
                            "step": frame_index,
                            "captured_time_s": frame_index * 1.0e-7,
                        }
                        for frame_index in range(frame_count)
                    ],
                },
            },
            "combined_output": "unused_by_new_renderer_combined.mp4",
        },
    )


def run_smoke(output_dir: Path) -> dict[str, object]:
    build_synthetic_archive(output_dir)
    render_summary = render(
        output_dir,
        output_dir / "rendered_video",
        write_compact_npz=False,
        r_max_display_m=300.0,
        electron_smooth_sigma=0.7,
        field_smooth_sigma=0.3,
        field_panel="both",
        crf=18,
        preset="veryfast",
        dpi=90,
        preview_only=False,
        render_combined=False,
    )
    outputs = [Path(path) for path in render_summary["outputs"]]
    missing = [str(path) for path in outputs if not path.exists() or path.stat().st_size <= 0]
    preview_count = len(list((output_dir / "rendered_video").glob("previews_*/*.png")))
    if missing:
        raise SystemExit(f"synthetic render smoke failed; missing outputs: {missing}")
    if preview_count == 0:
        raise SystemExit("synthetic render smoke failed; no preview PNGs were written")
    summary = {
        "status": "passed",
        "output_dir": str(output_dir),
        "mp4_count": len(outputs),
        "preview_count": preview_count,
        "render_summary": render_summary,
    }
    write_json(output_dir / "synthetic_video_smoke_summary.json", summary)
    return summary


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if args.output_dir is None:
        with tempfile.TemporaryDirectory(prefix="gourbin_video_smoke_") as tmp:
            summary = run_smoke(Path(tmp))
            print(json.dumps(summary, indent=2))
    else:
        args.output_dir.mkdir(parents=True, exist_ok=True)
        summary = run_smoke(args.output_dir)
        print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
