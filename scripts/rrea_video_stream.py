"""Python reader of the engine's compact video frame stream, plus the
reduced-CSV helper shared by capture, render and radio."""

from __future__ import annotations

import math
import zlib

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
