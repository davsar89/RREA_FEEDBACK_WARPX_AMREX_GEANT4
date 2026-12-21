"""Python reader of the engine's compact video frame stream, plus the
reduced-CSV helper shared by capture, render and radio."""

from __future__ import annotations

import csv
import json
import math
import zlib
from pathlib import Path
from typing import Any

import numpy as np

from rrea_table_pack import byte_unshuffle


# The engine writes the stream (RreaVideoFrameCodec.H): float32 values, each
# frame byte-shuffled and zlib-deflated independently, so a frame stays
# individually addressable and the stream stays append-only and truncatable at
# a frame boundary.  The per-frame byte_offset/byte_length columns of
# video_frame_metadata.csv are the index; there is no separate index file.
VIDEO_V4_FORMAT = "rrea_video_frames_binary_v4"
VIDEO_V4_ITEMSIZE = 4

# The "threshold" of the engine's *_ge_threshold arrays is a fixed diagnostic
# definition: every downstream label (renderer panels, figure captions) says
# "1 MeV", so this is a constant, not a knob.
ENERGY_THRESHOLD_EV = 1.0e6


def decode_v4_frame(blob: bytes, *, expected_bytes: int) -> bytes:
    """Inflate and unshuffle one frame, requiring the exact expected size."""
    raw = zlib.decompress(blob)
    if len(raw) != expected_bytes:
        raise SystemExit(
            f"video-v4 frame inflates to {len(raw)} bytes, expected "
            f"{expected_bytes}; the frame stream and its metadata disagree"
        )
    return byte_unshuffle(raw, VIDEO_V4_ITEMSIZE)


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
            f"the frame reader requires {VIDEO_V4_FORMAT}; "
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


def frame_array_indices(capture_meta: dict[str, Any], frames: np.ndarray) -> dict[str, int]:
    """Index of each physical grid, by name: a position never stands in for a name.

    Photon and positron grids use the electrons' energy threshold; they are
    not total-population grids."""
    arrays = list(require_video_metadata(capture_meta))
    keys = {"n_energetic_e_ge_threshold_m3": "electron", "n_positive_ion_m3": "positive_ion",
            "n_photon_ge_threshold_m3": "photon", "n_positron_ge_threshold_m3": "positron",
            "abs_E_kVpm": "field", "rho_C_m3": "charge", "n_low_e_m3": "low_e"}
    if frames.ndim != 4 or frames.shape[1] != len(arrays) or not set(arrays) <= keys.keys():
        raise SystemExit(f"frames {frames.shape} with arrays {arrays} break the frame contract")
    return {keys[name]: index for index, name in enumerate(arrays)}


def dedup_reduced_rows_by_step(
    rows: list[dict[str, str]], *, source
) -> list[dict[str, str]]:
    """Order restart-stitched diagnostic rows (rrea_reduced.csv, current_profile.csv).

    A restarted capture can re-append diagnostic rows: keep the last occurrence
    per step, order by step, and require at least two rows with finite, strictly
    increasing time_s, starting at the run's first interval (cumulative columns
    need it; a schema change archives rows as <stem>_pre_<step>.csv and starts
    mid-run).  Rows come back as read (string dicts); column policy stays with the caller.
    """
    if not rows:
        raise SystemExit(f"{source} has no data rows")
    by_step: dict[int, dict[str, str]] = {}
    for row in rows:
        try:
            step_value = float((row.get("step") or "").strip())
        except ValueError as exc:
            raise SystemExit(f"{source} has a malformed step value") from exc
        if not math.isfinite(step_value) or not step_value.is_integer():
            raise SystemExit(f"{source} has a non-integer or non-finite step value")
        by_step[int(step_value)] = row
    steps = sorted(by_step)
    ordered = [by_step[step] for step in steps]
    if len(ordered) < 2:
        raise SystemExit(f"{source} has fewer than 2 distinct diagnostic steps")
    if steps[0] not in (0, steps[1] - steps[0]):
        raise SystemExit(f"{source} starts at step {steps[0]}: earlier rows are archived or missing")
    try:
        times = [float((row.get("time_s") or "").strip()) for row in ordered]
    except ValueError as exc:
        raise SystemExit(f"{source} has a malformed time_s value") from exc
    if not all(math.isfinite(t) for t in times) or not all(
        later > earlier for earlier, later in zip(times, times[1:])
    ):
        raise SystemExit(
            f"{source} time_s is not finite and strictly increasing after dedup"
        )
    return ordered
