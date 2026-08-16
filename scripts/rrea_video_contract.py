"""Single Python contract for the frozen compact video-v3 stream."""

from __future__ import annotations

import math


VIDEO_V3_FORMAT = "rrea_video_frames_binary_v3"
VIDEO_V3_ARRAYS_PER_FRAME = (
    "n_energetic_e_ge_threshold_m3",
    "n_positive_ion_m3",
    "abs_E_kVpm",
    "n_photon_ge_threshold_m3",
    "n_positron_ge_threshold_m3",
)
# The "threshold" in the array names above, part of the frozen contract:
# every downstream label (renderer panels, figure captions) says "1 MeV",
# so this is a constant, not a knob -- a run captured at any other value
# would silently mislabel its whole product chain.
ENERGY_THRESHOLD_EV = 1.0e6


def parse_warp_control_points(
    text: str, *, flag_name: str
) -> list[tuple[float, float]]:
    """Parse comma-separated ``sim_time_us:playback_rate_us_per_s`` points.

    Shared by the capture driver and the renderer so the two cannot drift: the
    capture parser previously accepted non-finite times and rates that the
    renderer rejected, so a spec could pass capture and then fail at render.
    ``flag_name`` only selects the CLI wording in the error messages.
    """
    points: list[tuple[float, float]] = []
    for part in text.split(","):
        part = part.strip()
        if not part:
            continue
        pieces = part.split(":")
        if len(pieces) != 2:
            raise SystemExit(
                f"{flag_name} entries must be 'time_us:rate_us_per_s', got: {part!r}"
            )
        t_us, rate = float(pieces[0]), float(pieces[1])
        if not (math.isfinite(t_us) and math.isfinite(rate)) or rate <= 0.0:
            raise SystemExit(
                f"{flag_name} rates must be finite and positive, got: {part!r}"
            )
        points.append((t_us, rate))
    if not points:
        raise SystemExit(
            f"{flag_name} must contain at least one 'time_us:rate_us_per_s' point"
        )
    times = [point[0] for point in points]
    if times != sorted(times):
        raise SystemExit(f"{flag_name} control-point times must be ascending")
    return points


def warp_rate_us_per_s_at(
    t_us: float, points: list[tuple[float, float]]
) -> float:
    """Piecewise-linear playback rate at ``t_us``, clamped outside the points."""
    if t_us <= points[0][0]:
        return points[0][1]
    for (t0, r0), (t1, r1) in zip(points, points[1:], strict=False):
        if t_us <= t1:
            if t1 <= t0:
                return r1
            return r0 + (r1 - r0) * (t_us - t0) / (t1 - t0)
    return points[-1][1]


def estimate_video_stream_bytes(
    frame_count: int, nr: int, nz: int, real_size_bytes: int = 8
) -> int:
    """Return exact raw storage for the fixed five-array video-v3 layout."""
    if min(frame_count, nr, nz, real_size_bytes) < 0:
        raise ValueError("video stream dimensions must be non-negative")
    return (
        frame_count
        * len(VIDEO_V3_ARRAYS_PER_FRAME)
        * nr
        * nz
        * real_size_bytes
    )


def dedup_reduced_rows_by_step(
    rows: list[dict[str, str]], *, source
) -> list[dict[str, str]]:
    """Order restart-stitched rrea_reduced.csv rows.

    Restart legs re-append diagnostic rows, so the same step can appear more
    than once: keep the LAST occurrence per step (the resumed leg's row),
    order by step, and require at least two rows whose time_s values are
    finite and strictly increasing.  Rows come back as read (string dicts);
    column policy stays with the caller.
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
    ordered = [by_step[step] for step in sorted(by_step)]
    if len(ordered) < 2:
        raise SystemExit(f"{source} has fewer than 2 distinct diagnostic steps")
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
