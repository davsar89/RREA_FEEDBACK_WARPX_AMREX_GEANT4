#!/usr/bin/env python3
"""Run a compact profiled RREA video-capture simulation."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import tempfile
from pathlib import Path
from typing import Any

from rrea_profiled_atmosphere import (
    ALTITUDE_AT_Z0_M,
    audit_taper_field,
    build_cd_plane_z_m,
    coleman_dwyer_profile_reference,
    conditioned_exponential_seed_energies,
    DEFAULT_DENSITY_PROFILE,
    DEFAULT_FIELD_PROFILE,
    DOMAIN_HEIGHT_M,
    ensure_profiles_cover_domain,
    find_lowest_above_threshold_region,
    load_density_ratio_profile,
    load_field_profile,
    load_threshold_profile,
    profile_metadata,
    read_reduced,
    region_to_dict,
    SOURCE_RADIUS_M,
    write_json,
    write_seed_schedule,
)
from rrea_profiled_atmosphere import launcher_prefix
from rrea_cd_contract import (
    CD_PLANE_FLUX_V1_HEADER,
    CD_ESCALATED_SEED_COUNT,
    CD_INITIAL_SEED_COUNT,
    cd_population_ceilings,
    cd_diagnostic_seed_design,
    cd_seed_design,
    cd_transport_rng_seed,
    require_exact_cd_population_ceilings,
    validate_cd_plane_flux_diagnostics,
)
from rrea_file_integrity import sha256_file
from rrea_video_contract import (
    estimate_video_stream_bytes,
    parse_warp_control_points,
    warp_rate_us_per_s_at,
    ENERGY_THRESHOLD_EV,
    VIDEO_V3_ARRAYS_PER_FRAME as V3_ARRAYS_PER_FRAME,
    VIDEO_V3_FORMAT,
)
from rrea_run_support import (
    CAPTURE_DEFAULTS,
    CELL_SIZE_M,
    EARLY_DENSE_WINDOW_S,
    TAPER_START_DOMAIN_FRACTION,
    DEFAULT_BASE_INPUT,
    DEFAULT_POPULATION_CONTROL_INTERVAL,
    DEFAULT_POPULATION_TARGET_ELECTRON_MACROS,
    DEFAULT_SEED_MACRO_COUNT,
    SCHEMA6_TRANSPORT_MODEL,
    SUPPORTED_FIELD_MODELS,
    profiled_overrides,
    prepare_fresh_output_directory,
    required_time_steps,
    require_schema6_manifest,
    resolved_driver_arguments,
    run_command,
    validate_capture_mutation_paths,
    validate_fresh_output_paths,
    validate_user_warpx_overrides,
)


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT = ROOT / "runs_rrea/profiled_video_capture"

def resolve_max_step(requested: int | None, stop_time_s: float, dt_s: float) -> int:
    required = required_time_steps(stop_time_s, dt_s)
    effective = required if requested is None else requested
    if effective < required:
        raise SystemExit(
            f"--max-step={effective} cannot reach --stop-time-s={stop_time_s:g} "
            f"at dt={dt_s:g}; require at least {required}"
        )
    return effective


def finite_float(text: str) -> float:
    """argparse float type that rejects NaN/Inf (review fix 2026-07-21): a NaN
    passes every ``x <= 0`` / ``x < 0`` guard below because NaN comparisons are
    always False, so it must be rejected at the boundary."""
    value = float(text)
    if not math.isfinite(value):
        raise argparse.ArgumentTypeError(f"value must be finite (got {text!r})")
    return value


def nonnegative_int(text: str) -> int:
    """argparse int type that rejects negatives (review fix 2026-07-21): a
    negative population target otherwise silently behaves like the documented
    ``0`` opt-out instead of being rejected."""
    value = int(text)
    if value < 0:
        raise argparse.ArgumentTypeError(f"value must be non-negative (got {text!r})")
    return value


def resolve_restart_checkpoint(run_dir: Path, spec: str) -> Path:
    """Resolve --restart-checkpoint: an explicit chkNNNNNN dir, or 'auto' =
    the highest-step complete checkpoint in run_dir (the parent of the
    capture dir; chk.file_prefix points there)."""
    # Resolve to absolute paths: the driver validates from the caller's CWD
    # but WarpX consumes amr.restart=<path> from the repo root (review fix
    # 2026-07-18: a relative path could validate + trim, then fail at launch).
    run_dir = run_dir.expanduser().resolve()
    if spec != "auto":
        raw_checkpoint = Path(spec).expanduser()
        is_junction = getattr(raw_checkpoint, "is_junction", None)
        if raw_checkpoint.is_symlink() or bool(is_junction and is_junction()):
            raise SystemExit("--restart-checkpoint may not be a symlink or junction")
        chk = raw_checkpoint.resolve()
        try:
            relative = chk.relative_to(run_dir)
        except ValueError as exc:
            raise SystemExit(
                f"--restart-checkpoint {chk}: checkpoint must stay under the "
                f"resolved run root {run_dir}"
            ) from exc
        if len(relative.parts) != 1 or not relative.name.startswith("chk"):
            raise SystemExit(
                f"--restart-checkpoint {chk}: expected a direct chkNNNNNN child "
                f"of {run_dir}"
            )
        if not (chk / "rrea_checkpoint" / "COMPLETE").exists():
            raise SystemExit(
                f"--restart-checkpoint {chk}: missing rrea_checkpoint/COMPLETE "
                "marker (incomplete or not an RREA checkpoint)"
            )
        return chk
    candidates = sorted(
        (
            d
            for d in run_dir.glob("chk*")
            if d.is_dir()
            and not d.is_symlink()
            and not bool(
                getattr(d, "is_junction", lambda: False)()
            )
            and d.name[3:].isdigit()
            and (d / "rrea_checkpoint" / "COMPLETE").exists()
        ),
        key=lambda d: int(d.name[3:]),
    )
    if not candidates:
        raise SystemExit(
            f"--restart-checkpoint auto: no complete chk* directory in {run_dir}"
        )
    return candidates[-1]


def plan_csv_trim(path: Path, step: int) -> tuple[list[str], list[list[str]], int]:
    """READ-ONLY: split a step-stamped CSV into (header, kept_rows, dropped)
    for rows with step <= `step`.  No file is modified here; the caller
    commits the plan only after every consistency check has passed."""
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.reader(handle))
    if not rows:
        raise SystemExit(f"{path}: empty (no header); cannot trim for restart")
    header = rows[0]
    try:
        idx = header.index("step")
    except ValueError as exc:
        raise SystemExit(f"{path}: no 'step' column; cannot trim for restart") from exc
    kept = [r for r in rows[1:] if r and int(float(r[idx])) <= step]
    dropped = len(rows) - 1 - len(kept)
    return header, kept, dropped


def read_csv_step_sequence(path: Path, *, context: str) -> list[int]:
    """Read the ordered ``step`` column from a diagnostic CSV."""
    try:
        with path.open(newline="", encoding="utf-8") as handle:
            reader = csv.reader(handle)
            header = next(reader)
            step_index = header.index("step")
            return [int(float(row[step_index])) for row in reader if row]
    except (OSError, StopIteration, ValueError, IndexError, OverflowError) as exc:
        raise SystemExit(
            f"{context}: cannot read a valid 'step' sequence from {path}: {exc}"
        ) from exc


def plan_cd_plane_flux_trim(
    path: Path,
    *,
    checkpoint_step: int,
    checkpoint_write_count: int,
    expected_altitudes_m: list[float],
) -> tuple[list[str], list[list[str]], int]:
    """Validate and plan an exact checkpoint-count trim of plane-flux v1.

    The checkpoint count, rather than only ``step <= checkpoint_step``, is
    authoritative because a final/checkpoint write can share a step. Complete
    or torn blocks strictly after the checkpoint are disposable and therefore
    recoverable, matching the existing video-tail restart semantics.
    """
    if checkpoint_write_count < 0:
        raise SystemExit(
            "restart: checkpoint cd_plane_write_count is negative -- refusing "
            "to restart (no file modified)"
        )
    if not expected_altitudes_m:
        raise ValueError("expected_altitudes_m must be non-empty")
    if not path.exists():
        raise SystemExit(
            f"restart: plane diagnostics are enabled but {path} is missing -- "
            "refusing to restart (no file modified)"
        )

    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.reader(handle))
    if not rows:
        raise SystemExit(
            f"restart: {path} is empty; expected the plane-flux v1 header -- "
            "refusing to restart (no file modified)"
        )
    header = rows[0]
    if header != list(CD_PLANE_FLUX_V1_HEADER):
        raise SystemExit(
            f"restart: {path} has unexpected header {header!r}; expected exact "
            f"rrea_cd_plane_flux v1 header {list(CD_PLANE_FLUX_V1_HEADER)!r} -- "
            "refusing to restart (no file modified)"
        )

    data = rows[1:]
    plane_count = len(expected_altitudes_m)
    required_rows = checkpoint_write_count * plane_count
    if len(data) < required_rows:
        complete = len(data) // plane_count
        raise SystemExit(
            f"restart: checkpoint records cd_plane_write_count="
            f"{checkpoint_write_count}, but {path} contains only {complete} "
            "complete candidate block(s) -- refusing to restart (no file modified)"
        )

    parsed_last: tuple[int, float] | None = None
    retained_cumulative: dict[tuple[int, str], float] = {}

    def validate_block(
        block: list[list[str]], block_index: int, *, strictly_after_checkpoint: bool
    ) -> None:
        nonlocal parsed_last
        if not block:
            return
        first_signature: tuple[str, str, str] | None = None
        block_step = -1
        block_time = math.nan
        for plane_offset, row in enumerate(block):
            row_number = 2 + block_index * plane_count + plane_offset
            if len(row) != len(CD_PLANE_FLUX_V1_HEADER):
                raise SystemExit(
                    f"restart: {path}:{row_number} has {len(row)} columns; "
                    f"expected {len(CD_PLANE_FLUX_V1_HEADER)} -- refusing to "
                    "restart (no file modified)"
                )
            try:
                write_index = int(row[1])
                step = int(row[2])
                time_s = float(row[3])
                plane_index = int(row[4])
                altitude_m = float(row[5])
            except ValueError as exc:
                raise SystemExit(
                    f"restart: {path}:{row_number} has malformed plane-flux "
                    f"indices or coordinates ({exc}) -- refusing to restart "
                    "(no file modified)"
                ) from exc
            if row[0] != "1":
                raise SystemExit(
                    f"restart: {path}:{row_number} has format_version={row[0]!r}; "
                    "expected '1' -- refusing to restart (no file modified)"
                )
            if not math.isfinite(time_s) or not math.isfinite(altitude_m):
                raise SystemExit(
                    f"restart: {path}:{row_number} has non-finite time/altitude "
                    "-- refusing to restart (no file modified)"
                )
            signature = (row[1], row[2], row[3])
            if first_signature is None:
                first_signature = signature
                block_step = step
                block_time = time_s
            elif signature != first_signature:
                raise SystemExit(
                    f"restart: {path} block {block_index} does not have one "
                    "identical write_index/step/time tuple -- refusing to "
                    "restart (no file modified)"
                )
            if write_index != block_index:
                raise SystemExit(
                    f"restart: {path}:{row_number} has write_index={write_index}; "
                    f"expected {block_index} -- refusing to restart (no file modified)"
                )
            if plane_index != plane_offset:
                raise SystemExit(
                    f"restart: {path}:{row_number} has plane_index={plane_index}; "
                    f"expected {plane_offset} -- refusing to restart (no file modified)"
                )
            expected_altitude = expected_altitudes_m[plane_offset]
            if not math.isclose(
                altitude_m, expected_altitude, rel_tol=0.0, abs_tol=1.0e-9
            ):
                raise SystemExit(
                    f"restart: {path}:{row_number} has altitude_m={altitude_m:.17g}; "
                    f"expected {expected_altitude:.17g} at plane {plane_offset} -- "
                    "refusing to restart (no file modified)"
                )
            try:
                validate_cd_plane_flux_diagnostics(
                    row,
                    plane_index=plane_index,
                    previous_cumulative=(
                        None if strictly_after_checkpoint else retained_cumulative
                    ),
                    enforce_monotone=not strictly_after_checkpoint,
                )
            except ValueError as exc:
                raise SystemExit(
                    f"restart: {path}:{row_number} has invalid plane diagnostic "
                    f"content ({exc}) -- refusing to restart (no file modified)"
                ) from exc

        if strictly_after_checkpoint:
            if block_step < checkpoint_step:
                raise SystemExit(
                    f"restart: uncheckpointed plane block {block_index} has step "
                    f"{block_step} < checkpoint step {checkpoint_step} -- refusing "
                    "to restart (no file modified)"
                )
        elif block_step > checkpoint_step:
            raise SystemExit(
                f"restart: checkpointed plane block {block_index} has step "
                f"{block_step} > checkpoint step {checkpoint_step} -- refusing "
                "to restart (no file modified)"
            )
        if parsed_last is not None and (block_step, block_time) < parsed_last:
            raise SystemExit(
                f"restart: {path} plane blocks are not step/time ordered -- "
                "refusing to restart (no file modified)"
            )
        parsed_last = (block_step, block_time)

    for block_index in range(checkpoint_write_count):
        offset = block_index * plane_count
        validate_block(
            data[offset : offset + plane_count],
            block_index,
            strictly_after_checkpoint=False,
        )

    tail_offset = required_rows
    tail_block_index = checkpoint_write_count
    while tail_offset < len(data):
        block = data[tail_offset : tail_offset + plane_count]
        validate_block(
            block,
            tail_block_index,
            strictly_after_checkpoint=True,
        )
        tail_offset += len(block)
        tail_block_index += 1

    return header, data[:required_rows], len(data) - required_rows


def commit_csv_trim(path: Path, header: list[str], kept: list[list[str]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(header)
        writer.writerows(kept)


def video_v3_bytes_per_frame(meta_json: Path, *, context: str) -> int:
    """Validate the exact video-v3 layout and return one frame's byte size."""
    try:
        capture_meta = json.loads(meta_json.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise SystemExit(f"{context}: cannot read {meta_json}: {exc}") from exc
    for key in ("nr", "nz", "real_size_bytes"):
        if key not in capture_meta:
            raise SystemExit(
                f"{context}: {meta_json} is missing required key {key!r}"
            )
    if capture_meta.get("format") != VIDEO_V3_FORMAT:
        raise SystemExit(
            f"{context}: {meta_json} has unexpected format "
            f"{capture_meta.get('format')!r} (want {VIDEO_V3_FORMAT})"
        )
    arrays = capture_meta.get("arrays_per_frame")
    if arrays != list(V3_ARRAYS_PER_FRAME):
        raise SystemExit(
            f"{context}: {meta_json} arrays_per_frame is {arrays!r}, expected "
            f"the exact v3 list {list(V3_ARRAYS_PER_FRAME)}"
        )
    for integer_key in ("nr", "nz", "real_size_bytes"):
        value = capture_meta[integer_key]
        if not isinstance(value, int) or isinstance(value, bool):
            raise SystemExit(
                f"{context}: {meta_json} {integer_key} must be an exact JSON "
                "integer"
            )
    nr, nz = capture_meta["nr"], capture_meta["nz"]
    real_size = capture_meta["real_size_bytes"]
    if nr <= 0 or nz <= 0:
        raise SystemExit(
            f"{context}: {meta_json} has non-positive grid dims nr={nr} nz={nz}"
        )
    if real_size not in (4, 8):
        raise SystemExit(
            f"{context}: {meta_json} has invalid real_size_bytes={real_size} "
            "(want 4 or 8)"
        )
    return len(arrays) * nr * nz * real_size


def validate_restart_capture(
    output_dir: Path, chk_step: int, *, reduced_schema_migration: bool = False
) -> int:
    """Non-mutating fail-closed presence/consistency checks for a restart
    leg; returns bytes_per_frame.  MUST run (and every other compatibility
    check, e.g. the schedule byte-verification) BEFORE trim_restart_capture
    so an aborted restart never mutates the existing capture.

    `chk_step` scopes the per-frame identity check to the prefix that will
    survive the trim: rows AFTER the checkpoint are disposable, so a torn
    tail (wall-time kill between the three per-frame CSV appends) must not
    block an otherwise recoverable restart (round-4 review fix 2026-07-19).
    """
    video_dir = output_dir / "rrea_video"
    meta_json = video_dir / "video_capture_metadata.json"
    reduced_csv = output_dir / "rrea_reduced.csv"
    # A reduced-CSV SCHEMA change is the one sanctioned reason for this stream
    # to be absent on restart: the engine refuses to append to a stale header
    # and writes a fresh schema-correct file when none exists, so the
    # procedure is archive-the-old-file-then-restart. That is only legal on an
    # epoch break (the escalation that already means "the writer changed"),
    # and only for this stream -- the frame streams have no schema gate and a
    # missing one is still corruption (2026-07-18 review fix stands).
    reduced_absent_ok = reduced_schema_migration and not reduced_csv.exists()
    if reduced_absent_ok:
        print(
            "RESTART DEVIATION (epoch break): rrea_reduced.csv is absent -- "
            "treating as an archived pre-schema-change stream; the engine "
            "starts a fresh schema-correct file and this leg's CSV will not "
            "stitch to the archived one.",
            flush=True,
        )
    required_files = (
        *(() if reduced_absent_ok else (reduced_csv,)),
        video_dir / "video_frames.bin",
        meta_json,
        video_dir / "video_frame_metadata.csv",
        # The engine appends to these too; a missing one would be silently
        # recreated headerless and second-leg-only, breaking stitched
        # post-processing (review fix 2026-07-18).
        video_dir / "particle_moments.csv",
        video_dir / "field_direction_moments.csv",
    )
    validate_capture_mutation_paths(output_dir, required_files)

    # Content checks (review fix 2026-07-18): existence alone accepted
    # empty/header-only/malformed streams, which the engine would silently
    # extend into an unusable stitched capture.
    if not reduced_absent_ok and len(
        read_csv_step_sequence(reduced_csv, context="restart")
    ) < 1:
        raise SystemExit(
            "restart: rrea_reduced.csv has no data rows; the previous leg "
            "never reached a diagnostic step -- refusing to restart"
        )
    # The three per-frame streams must describe the SAME frames: identical
    # step SEQUENCES, not just equal row counts (round-3 review fix
    # 2026-07-19: [0,10]/[0,20]/[0,10] used to pass and trim then desynced
    # the streams).  Only the prefix at or before the checkpoint step must
    # agree -- rows after it are dropped by the trim, so a torn tail from a
    # kill between the three appends stays recoverable (round-4 fix).
    per_frame_steps = {
        path.name: [
            s
            for s in read_csv_step_sequence(path, context="restart")
            if s <= chk_step
        ]
        for path in (
            video_dir / "video_frame_metadata.csv",
            video_dir / "particle_moments.csv",
            video_dir / "field_direction_moments.csv",
        )
    }
    reference = per_frame_steps["video_frame_metadata.csv"]
    if any(steps != reference for steps in per_frame_steps.values()):
        raise SystemExit(
            "restart: per-frame streams disagree on the captured frame "
            f"sequence at or before checkpoint step {chk_step} (step lists "
            f"differ: { {name: steps[:8] for name, steps in per_frame_steps.items()} }"
            "...); the capture is internally inconsistent -- refusing to "
            "restart"
        )

    # Metadata type/range validation (round-3/4 review fixes): corrupted or
    # shortened v3 layout metadata must never understate bytes per frame.
    return video_v3_bytes_per_frame(meta_json, context="restart")


def require_restart_video_config_match(output_dir: Path, args: Any) -> None:
    """Reject restart legs whose CURRENT video-diagnostic config differs
    from the existing capture's metadata (round-3 review fix 2026-07-19).

    The engine appends frames sized and positioned by the CURRENT
    rrea.video_diag_* values, so drift in the grid, spatial bounds, energy
    threshold, or taper radii silently mixes incompatible frames into the
    old stream (the frame-schedule byte-verification covers TIMING only).
    Engine-side physics drift is separately caught by the checkpoint-v2
    strict match."""
    meta = json.loads(
        (output_dir / "rrea_video" / "video_capture_metadata.json").read_text()
    )
    taper_start = getattr(args, "field_taper_r_start_m", None)
    taper_end = getattr(args, "field_taper_r_end_m", None)
    expected = {
        "nr": args.video_nr,
        "nz": args.video_nz,
        "r_min_m": args.video_r_min_m,
        "r_max_m": args.video_r_max_m,
        "z_min_m": args.video_z_min_m,
        "z_max_m": args.video_z_max_m,
        "energy_threshold_eV": args.energy_threshold_eV,
        "field_taper_r_start_m": -1.0 if taper_start is None else taper_start,
        "field_taper_r_end_m": -1.0 if taper_end is None else taper_end,
    }
    drift = {
        key: {"stored": meta.get(key), "current": want}
        for key, want in expected.items()
        if meta.get(key) is None or float(meta[key]) != float(want)
    }
    if drift:
        raise SystemExit(
            "restart: video-diagnostic config drift against the existing "
            f"capture metadata: {drift}; restart legs must use IDENTICAL "
            "video settings -- refusing to restart"
        )


_RESTART_COMMAND_MUTABLE_KEYS = {
    "max_step",
    "stop_time",
    "amr.restart",
    "my_constants.final_time_s",
    # chk.intervals is I/O cadence, not physics: args.checkpoint_interval feeds
    # this token and nothing else -- no seed schedule, no frame schedule, no
    # physics_config, no rank state -- and writing a checkpoint does not perturb
    # the state it writes.  It was pinned only because this contract is
    # deny-by-default.  Keeping it pinned means the cadence can never be
    # retuned on an in-flight run, which is exactly when you find out you need
    # to: v14 leg 3 was killed at walltime 143 steps past its last checkpoint
    # and the 200->80 fix could not be applied without discarding the run.
    "chk.intervals",
    # The epoch-break escalation rides exactly one leg and is dropped again on
    # the next, so both the set and the drop would trip the pinned contract.
    # Neither token is physics: they only downgrade the engine's restart
    # identity gates to recorded deviations for that single restore.
    "rrea.allow_restart_epoch_change",
    "rrea.restart_epoch_change_reason",
    # Diagnostic cadences: I/O frequency, same standing as chk.intervals.
    "rrea.diag_interval",
    "rrea.mesh_diag_interval",
    # Box decomposition: layout granularity for the MLMG hierarchy, not
    # physics (the discretization amr.n_cell IS physics and stays pinned).
    # The engine's mesh-layout digest still records the change as a deviation
    # under --restart-epoch-break; this layer just stops refusing first.
    "amr.max_grid_size",
    # rrea.field_model IS physics identity -- but the v2 ENGINE owns it (it
    # sits in the canonical digest, where a change is a hard abort with no
    # escape), and the v1 engine does not read it at all. Pinning it here too
    # only deadlocks v1-checkpoint continuations: the merged driver emits the
    # token, the pre-merge command lacked it, and the strict contract refused
    # every restart of the live Phase 4 baseline (2026-08-16). Same doctrine
    # as the poisson family: the engine is the authority, this layer must not
    # refuse first.
    "rrea.field_model",
}

# TECHNICAL vs PHYSICAL (user rule, 2026-08-15): a key is technical if it is
# not a physical parameter, and every technical key must be retunable from a
# checkpoint. The whole rrea.poisson_* family is technical -- tolerances,
# iteration budgets, bottom-solver choice, verbosity -- and NONE of it remains
# in the engine's CanonicalPhysicsConfiguration (test_poisson_iteration_budget
# enforces that), so the engine accepts a change and only this contract could
# refuse one. Enumerating keys here is how rrea.poisson_absolute_tolerance
# shipped plumbed-but-still-pinned for half a day, so the family is matched by
# PREFIX. Everything not matched above or here is treated as physical and stays
# pinned -- deny by default is unchanged.
# NOTE the accepted trade (user 2026-08-15, "keep in mind"): a tolerance change
# on restart is recorded only in command_attempts/argv provenance, not as an
# epoch deviation -- a mixed-accuracy run carries no marker in its own CSV.
_RESTART_COMMAND_MUTABLE_PREFIXES = ("rrea.poisson_",)


def _restart_command_contract(command: list[str]) -> dict[str, str]:
    contract: dict[str, str] = {}
    for token in command:
        if "=" not in token:
            continue
        key, value = token.split("=", maxsplit=1)
        if key in _RESTART_COMMAND_MUTABLE_KEYS or key.startswith(
            _RESTART_COMMAND_MUTABLE_PREFIXES
        ):
            continue
        if key in contract:
            raise SystemExit(f"restart command contains duplicate override {key!r}")
        contract[key] = value
    return contract


def validate_restart_fingerprints(
    *,
    output_dir: Path,
    checkpoint: Path,
    current_command: list[str],
    args: Any,
    manifest_sha256: str,
    seed_schedule_sha256: str,
    executable_sha256: str,
    field_profile_sha256: str,
    density_profile_sha256: str,
    threshold_profile_sha256: str,
) -> dict[str, Any]:
    """Fail closed on restart identity before any append stream is trimmed."""
    metadata_path = checkpoint / "rrea_checkpoint" / "metadata.json"
    physics_path = checkpoint / "rrea_checkpoint" / "physics_config.txt"
    rank_state_path = checkpoint / "rrea_checkpoint" / "rank_state.bin"
    try:
        checkpoint_metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
        prior_payload = json.loads(
            (output_dir / "command.json").read_text(encoding="utf-8")
        )
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise SystemExit(
            f"restart: cannot authenticate checkpoint/capture provenance ({exc}); "
            "refusing to trim"
        ) from exc
    if checkpoint_metadata.get("schema") != "rrea_checkpoint_v2":
        raise SystemExit("restart: checkpoint schema is not rrea_checkpoint_v2")
    prior_command = prior_payload.get("command")
    prior_provenance = prior_payload.get("metadata")
    if not isinstance(prior_command, list) or not isinstance(prior_provenance, dict):
        raise SystemExit("restart: command.json lacks immutable command provenance")
    exact_expected = {
        "executable_sha256": executable_sha256,
        "expected_interaction_table_manifest_sha256": manifest_sha256,
        "interaction_table_manifest_sha256": manifest_sha256,
        "seed_schedule_sha256": seed_schedule_sha256,
        "writer_nprocs": args.ranks,
    }
    mismatches = {
        key: {"checkpoint": checkpoint_metadata.get(key), "current": expected}
        for key, expected in exact_expected.items()
        if checkpoint_metadata.get(key) != expected
    }
    provenance_expected = {
        "warpx_executable_sha256": executable_sha256,
        "runner_source_set_sha256": os.environ.get(
            "RREA_CD_RUNTIME_SOURCE_SET_SHA256"
        ),
        "canonical_sbatch_sha256": os.environ.get(
            "RREA_CD_CANONICAL_SBATCH_SHA256"
        ),
        "base_input_sha256": sha256_file(Path(args.base_input)),
        "field_profile_sha256": field_profile_sha256,
        "density_profile_sha256": density_profile_sha256,
        "threshold_profile_sha256": threshold_profile_sha256,
        "manifest_sha256": manifest_sha256,
        "seed_schedule_sha256": seed_schedule_sha256,
        "ranks": args.ranks,
    }
    mismatches.update(
        {
            f"command.json:{key}": {
                "stored": prior_provenance.get(key),
                "current": expected,
            }
            for key, expected in provenance_expected.items()
            if prior_provenance.get(key) != expected
        }
    )
    # The epoch escalation TOLERATES a mismatch on exactly these keys -- it
    # never expects one, so carrying the flag through an unchanged leg is a
    # no-op.  --restart-epoch-break relaxes what the checkpoint WRITER stamped
    # (rank count, engine build); --restart-epoch-acknowledged (implied by
    # break) relaxes the write-once leg-1 command.json, which keeps
    # disagreeing on every later leg of an epoch-broken run.
    epoch_relaxed = (
        {"writer_nprocs", "executable_sha256"}
        if args.restart_epoch_break
        else set()
    ) | (
        {
            "command.json:ranks",
            "command.json:warpx_executable_sha256",
            "command.json:canonical_sbatch_sha256",
        }
        if args.restart_epoch_acknowledged
        else set()
    )
    deviations = {
        key: mismatches.pop(key) for key in sorted(epoch_relaxed & mismatches.keys())
    }
    for key, values in deviations.items():
        print(f"RESTART EPOCH: tolerated deviation {key}: {values}", flush=True)
    if mismatches:
        raise SystemExit(
            "restart: executable/input/profile/rank/manifest/source "
            "fingerprint mismatch: "
            f"{mismatches}; refusing to trim"
        )
    # v1 = the pre-2026-08-16 engine (no rrea.field_model in the canonical
    # identity), v2 = the merged engine. BOTH are valid here: this layer only
    # needs a format it knows, because the engine's own physics-digest gate is
    # the authority on compatibility, and it aborts a v1-checkpoint/v2-binary
    # mix on its own. Pinning v2 alone deadlocked the live Phase 4 baseline on
    # 2026-08-16: its checkpoints are v1, and the standing no-rebuild rule
    # forbids producing a v2 engine until that leg completes.
    if checkpoint_metadata.get("physics_config_format") not in (
        "rrea_physics_configuration_v1",
        "rrea_physics_configuration_v2",
    ):
        raise SystemExit("restart: checkpoint physics configuration format is invalid")
    expected_physics_sha = checkpoint_metadata.get("physics_config_sha256")
    if (
        not isinstance(expected_physics_sha, str)
        or not physics_path.is_file()
        or sha256_file(physics_path) != expected_physics_sha
    ):
        raise SystemExit(
            "restart: checkpoint physics_config.txt fingerprint is missing or invalid"
        )
    expected_rank_state_sha = checkpoint_metadata.get("rank_state_sha256")
    if (
        not isinstance(expected_rank_state_sha, str)
        or not rank_state_path.is_file()
        or sha256_file(rank_state_path) != expected_rank_state_sha
    ):
        raise SystemExit("restart: checkpoint rank_state.bin fingerprint is invalid")
    prior_contract = _restart_command_contract([str(item) for item in prior_command])
    current_contract = _restart_command_contract(current_command)
    if prior_contract != current_contract:
        changed = sorted(
            key
            for key in set(prior_contract) | set(current_contract)
            if prior_contract.get(key) != current_contract.get(key)
        )
        raise SystemExit(
            "restart: normalized physics/execution command fingerprint changed "
            f"for keys {changed}; refusing to trim"
        )
    return {
        "checkpoint_physics_config_sha256": expected_physics_sha,
        "checkpoint_rank_state_sha256": expected_rank_state_sha,
        "restart_epoch_deviations": deviations,
        "normalized_command_contract_sha256": hashlib.sha256(
            json.dumps(
                current_contract, sort_keys=True, separators=(",", ":")
            ).encode("utf-8")
        ).hexdigest(),
    }


def trim_restart_capture(
    output_dir: Path,
    chk_dir: Path,
    bytes_per_frame: int,
    *,
    cd_plane_altitudes_m: list[float] | None = None,
) -> dict[str, Any]:
    """Trim the existing capture to the checkpoint step (mutating; call only
    after validate_restart_capture AND the schedule byte-verification).

    The engine appends blindly after a restore (rrea_reduced.csv and the
    video stream/CSVs open in append mode; the video restart guard only
    checks that video_frames.bin EXISTS), so rows/frames the previous leg
    wrote AFTER its last checkpoint (leg killed between checkpoint and
    timeout) must be removed here or the resumed leg would duplicate steps
    and misalign the frame stream.
    """
    name = chk_dir.name
    if not (name.startswith("chk") and name[3:].isdigit()):
        raise SystemExit(f"restart checkpoint dir must be chkNNNNNN, got {name!r}")
    step = int(name[3:])
    video_dir = output_dir / "rrea_video"
    frames_bin = video_dir / "video_frames.bin"
    frame_meta = video_dir / "video_frame_metadata.csv"

    chk_meta_path = chk_dir / "rrea_checkpoint" / "metadata.json"
    try:
        chk_meta = json.loads(chk_meta_path.read_text())
        raw_frames = chk_meta["video_frame_write_count"]
        raw_cd_plane_writes = chk_meta["cd_plane_write_count"]
        if (
            not isinstance(raw_frames, int)
            or isinstance(raw_frames, bool)
            or not isinstance(raw_cd_plane_writes, int)
            or isinstance(raw_cd_plane_writes, bool)
        ):
            raise TypeError("capture counters must be JSON integers")
        chk_frames = raw_frames
        chk_cd_plane_writes = raw_cd_plane_writes
    except (OSError, TypeError, ValueError, KeyError) as exc:
        raise SystemExit(
            "restart: cannot read video_frame_write_count and "
            f"cd_plane_write_count from {chk_meta_path} ({exc}) -- refusing "
            "to restart (no file modified)"
        ) from exc
    if chk_frames < 0 or chk_cd_plane_writes < 0:
        raise SystemExit(
            f"restart: {chk_meta_path} contains a negative capture counter -- "
            "refusing to restart (no file modified)"
        )
    if not cd_plane_altitudes_m and chk_cd_plane_writes != 0:
        raise SystemExit(
            f"restart: checkpoint records cd_plane_write_count="
            f"{chk_cd_plane_writes}, but the current run has plane diagnostics "
            "disabled -- refusing to restart (no file modified)"
        )

    # -------- plan phase: READ-ONLY.  Every consistency check runs before
    # any file is touched (review fix 2026-07-18: the CSVs used to be
    # trimmed before the frames.bin length check, so a rejected restart
    # could leave a partially mutated capture).  Engine-level strict-match
    # aborts after the commit remain possible but harmless: a capture
    # trimmed exactly to the checkpoint step is itself a valid restart
    # state, and this trim is idempotent (re-running drops 0 rows).
    reduced_csv = output_dir / "rrea_reduced.csv"
    plans = {
        # Absent only on a sanctioned schema migration (validated upstream by
        # validate_restart_capture under --restart-epoch-break): nothing to
        # trim, the engine writes a fresh schema-correct file.
        **({} if not reduced_csv.exists() else {
            "rrea_reduced_rows_dropped": (
                reduced_csv,
                plan_csv_trim(reduced_csv, step),
            ),
        }),
        "video_frame_metadata_rows_dropped": (
            frame_meta,
            plan_csv_trim(frame_meta, step),
        ),
        "particle_moments_rows_dropped": (
            video_dir / "particle_moments.csv",
            plan_csv_trim(video_dir / "particle_moments.csv", step),
        ),
        "field_direction_moments_rows_dropped": (
            video_dir / "field_direction_moments.csv",
            plan_csv_trim(video_dir / "field_direction_moments.csv", step),
        ),
    }
    if cd_plane_altitudes_m:
        plane_path = output_dir / "rrea_cd_plane_flux.csv"
        plans["cd_plane_flux_rows_dropped"] = (
            plane_path,
            plan_cd_plane_flux_trim(
                plane_path,
                checkpoint_step=step,
                checkpoint_write_count=chk_cd_plane_writes,
                expected_altitudes_m=cd_plane_altitudes_m,
            ),
        )
    completion_artifacts = tuple(
        output_dir / name
        for name in (
            "command_exit.json",
            "profiled_video_capture_summary.json",
            "run_finalized.json",
        )
    )
    validate_capture_mutation_paths(
        output_dir,
        [
            *(path for path, _ in plans.values()),
            frames_bin,
            *completion_artifacts,
        ],
        allow_missing=True,
    )
    n_frames = len(plans["video_frame_metadata_rows_dropped"][1][1])
    # Reconcile against the engine's own frame counter (round-3 review fix
    # 2026-07-19): the checkpoint records exactly how many frames had been
    # written when it was taken, so the trimmed metadata must agree.
    if chk_frames != n_frames:
        raise SystemExit(
            f"restart: checkpoint {chk_dir.name} recorded "
            f"video_frame_write_count={chk_frames} but the capture holds "
            f"{n_frames} frames at step <= {step}; capture and checkpoint "
            "disagree -- refusing to restart (no file modified)"
        )
    want_bytes = n_frames * bytes_per_frame
    have_bytes = frames_bin.stat().st_size
    if have_bytes < want_bytes:
        raise SystemExit(
            f"restart: video_frames.bin has {have_bytes} bytes but the trimmed "
            f"metadata implies {want_bytes} ({n_frames} frames x {bytes_per_frame}); "
            "capture is inconsistent -- refusing to restart (no file modified)"
        )

    # -------- commit phase: all checks passed; apply the plan.
    # The capture is being modified/extended, so any finalization marker
    # from a previous completed run is no longer valid (round-4 fix: a
    # stale marker could otherwise satisfy the sbatch no-op guard after a
    # failed re-finalization of an extended run).
    for artifact in completion_artifacts:
        artifact.unlink(missing_ok=True)
    trim_log: dict[str, Any] = {"checkpoint": str(chk_dir), "checkpoint_step": step}
    for key, (path, (header, kept, dropped)) in plans.items():
        if dropped:
            commit_csv_trim(path, header, kept)
        trim_log[key] = dropped
    trim_log["video_frames_bytes_truncated"] = have_bytes - want_bytes
    if have_bytes > want_bytes:
        with frames_bin.open("r+b") as handle:
            handle.truncate(want_bytes)
    trim_log["frames_kept"] = n_frames
    write_json(output_dir / "restart_trim_log.json", trim_log)
    print(
        f"restart from {chk_dir.name} (step {step}): kept {n_frames} frames, "
        f"dropped rows reduced={trim_log.get('rrea_reduced_rows_dropped', 'ABSENT(schema migration)')} "
        f"frame_meta={trim_log['video_frame_metadata_rows_dropped']} "
        f"moments={trim_log['particle_moments_rows_dropped']} "
        f"dir_moments={trim_log['field_direction_moments_rows_dropped']}, "
        f"cd_plane_rows={trim_log.get('cd_plane_flux_rows_dropped', 0)}, "
        f"truncated {trim_log['video_frames_bytes_truncated']} frame bytes",
        flush=True,
    )
    return trim_log


def require_identical_file(
    fresh_path: Path, existing_path: Path, what: str, *, allow_append: bool = False
) -> bool:
    """Restart legs must regenerate schedules byte-identically (the engine
    strict-matches the seed schedule by SHA256; the frame schedule shapes
    the video stream).

    ``allow_append`` additionally accepts the existing file being an exact byte
    PREFIX of the regenerated one, and is how a finished run is continued past
    its original stop_time (200 -> 500 us) instead of being redone from step 0.
    A prefix is the whole safety argument: capture rows are emitted in step
    order, so it PROVES every already-captured frame kept both its step and its
    capture_index -- the index the engine uses to position frames inside
    video_frames.bin -- and that the longer schedule only appends later ones.
    Anything else (a moved frame, a changed early window) still fails closed.
    Returns True when the regenerated file is strictly longer."""
    fresh = fresh_path.read_bytes()
    existing = existing_path.read_bytes()
    if fresh == existing:
        return False
    if allow_append and fresh.startswith(existing):
        return True
    raise SystemExit(
        f"restart: regenerated {what} differs from the previous leg's "
        f"({existing_path}); the restart leg must use IDENTICAL flags"
        + (", or flags that only APPEND later frames" if allow_append else "")
    )


def linspace(start: float, stop: float, count: int) -> list[float]:
    if count <= 1:
        return [start]
    return [start + (stop - start) * i / (count - 1) for i in range(count)]


def build_frame_schedule(
    *,
    dt_s: float,
    early_frames: int,
    late_frames: int,
    early_stop_s: float,
    final_time_s: float,
    warp_capture_points: list[tuple[float, float]] | None = None,
    warp_capture_fps: float = 12.0,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    # Window-neutral segment names: the boundary follows early_stop_s, so
    # names must not encode times (the old early_0_1us/late_1_100us keys
    # were wrong for every non-default window).  The renderer is fully
    # map-driven -- it takes titles and output names from the values, never
    # from these keys.
    targets = {
        "early_dense": linspace(0.0, early_stop_s, early_frames),
        "late": linspace(early_stop_s, final_time_s, late_frames),
    }
    by_step: dict[int, dict[str, Any]] = {}
    render_segments: dict[str, list[dict[str, Any]]] = {}
    for segment, times in targets.items():
        render_segments[segment] = []
        for frame_index, target_time_s in enumerate(times):
            # The RREA video hook is first invoked after WarpX completes step
            # one; a step-zero request is therefore never written.  Preserve
            # the logical t=0 view in the render map, but bind it to the first
            # physical state the engine can produce instead of scheduling an
            # unsupported frame and silently losing it.
            step = max(1, int(round(target_time_s / dt_s)))
            actual_time_s = step * dt_s
            if step not in by_step:
                by_step[step] = {
                    "capture_index": len(by_step),
                    "step": step,
                    "target_time_s": actual_time_s,
                }
            render_segments[segment].append(
                {
                    "frame_index": frame_index,
                    "target_time_s": target_time_s,
                    "capture_index": by_step[step]["capture_index"],
                    "step": step,
                    "captured_time_s": actual_time_s,
                }
            )
    if warp_capture_points:
        # Extra capture times paced by the cinematic playback schedule so the
        # time-warped render has real physical states wherever it dwells
        # (instead of long cross-fades between sparse uniform frames). These
        # frames are captured but belong to no uniform render segment.
        final_step = int(round(final_time_s / dt_s))
        t_us = 0.0
        final_us = final_time_s * 1.0e6
        while t_us < final_us:
            rate = warp_rate_us_per_s_at(t_us, warp_capture_points)
            t_us += max(rate / warp_capture_fps, dt_s * 1.0e6)
            step = max(
                1,
                min(int(round(t_us * 1.0e-6 / dt_s)), max(1, final_step)),
            )
            if step not in by_step:
                by_step[step] = {
                    "capture_index": len(by_step),
                    "step": step,
                    "target_time_s": step * dt_s,
                }
            if len(by_step) > 6000:
                raise SystemExit(
                    "warp capture schedule exceeds 6000 frames; raise the "
                    "--warp-capture-spec rates or lower --warp-capture-fps"
                )
    capture_rows = sorted(by_step.values(), key=lambda row: row["step"])
    # Renumber via an old->new map in two passes: in-place matching corrupts
    # segment mappings when insertion order differs from step order (old and
    # new index values collide once extra warp frames interleave).
    old_to_new: dict[int, int] = {}
    for index, row in enumerate(capture_rows):
        old_to_new[int(row["capture_index"])] = index
        row["capture_index"] = index
    for frames in render_segments.values():
        for frame in frames:
            frame["capture_index"] = old_to_new[int(frame["capture_index"])]
    # Segment KEYS are structural identifiers (handoff mode and tools key on
    # them); titles and output names follow the actual requested times so a
    # 500 us run is not labeled "1 to 100 us".
    early_us = early_stop_s * 1.0e6
    final_us = final_time_s * 1.0e6
    render_map = {
        "fps": 24,
        "segments": {
            "early_dense": {
                "title": f"0 to {early_us:g} us",
                "frames": render_segments["early_dense"],
                "output": f"profiled_rrea_0_{early_us:g}us_24fps.mp4",
            },
            "late": {
                "title": f"{early_us:g} to {final_us:g} us",
                "frames": render_segments["late"],
                "output": f"profiled_rrea_{early_us:g}_{final_us:g}us_24fps.mp4",
            },
        },
        "combined_output": "profiled_rrea_combined_18s_24fps.mp4",
    }
    return capture_rows, render_map


def write_capture_schedule(path: Path, rows: list[dict[str, Any]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["capture_index", "step", "target_time_s"])
        writer.writeheader()
        writer.writerows(rows)


def validate_completed_video_capture(
    output_dir: Path,
    scheduled_steps: list[int],
) -> int:
    """Require one complete v3 binary frame in all streams per scheduled step."""
    video_dir = output_dir / "rrea_video"
    meta_json = video_dir / "video_capture_metadata.json"
    frames_bin = video_dir / "video_frames.bin"
    stream_paths = (
        video_dir / "video_frame_metadata.csv",
        video_dir / "particle_moments.csv",
        video_dir / "field_direction_moments.csv",
    )
    validate_capture_mutation_paths(
        output_dir,
        (meta_json, frames_bin, *stream_paths),
    )
    bytes_per_frame = video_v3_bytes_per_frame(
        meta_json, context="video completion"
    )
    expected_steps = [step for step in scheduled_steps if step > 0]
    per_stream_steps = {
        path.name: read_csv_step_sequence(path, context="video completion")
        for path in stream_paths
    }
    actual_steps = per_stream_steps["video_frame_metadata.csv"]
    if any(steps != actual_steps for steps in per_stream_steps.values()):
        raise SystemExit(
            "video completion: per-frame CSV streams disagree on captured "
            f"steps: {per_stream_steps}"
        )
    if actual_steps != expected_steps:
        raise SystemExit(
            "video completion: written steps do not exactly match scheduled "
            f"positive steps (expected={expected_steps}, actual={actual_steps})"
        )

    expected_bytes = len(actual_steps) * bytes_per_frame
    actual_bytes = frames_bin.stat().st_size
    if actual_bytes != expected_bytes:
        raise SystemExit(
            f"video completion: {frames_bin} has {actual_bytes} bytes; "
            f"{len(actual_steps)} v3 frames require exactly {expected_bytes}"
        )
    return len(actual_steps)


def capture_feature_overrides(
    args: argparse.Namespace,
    *,
    video_dir: Path,
    frame_schedule: Path,
) -> list[str]:
    """Capture-feature ParmParse overrides (video diag, radial taper, ion
    drift, debug ledger, fluid mobility/attachment, Moller/cutoff knobs).
    This is the single copy of the list; callers import it rather than forking
    capture orchestration."""
    taper_start = getattr(args, "field_taper_r_start_m", None)
    return [
        "rrea.video_diag_enable=1",
        f"rrea.video_diag_output_dir={video_dir}",
        f"rrea.video_diag_frame_schedule_file={frame_schedule}",
        f"rrea.video_diag_nr={args.video_nr}",
        f"rrea.video_diag_nz={args.video_nz}",
        f"rrea.video_diag_r_min_m={args.video_r_min_m:.17g}",
        f"rrea.video_diag_r_max_m={args.video_r_max_m:.17g}",
        f"rrea.video_diag_z_min_m={args.video_z_min_m:.17g}",
        f"rrea.video_diag_z_max_m={args.video_z_max_m:.17g}",
        f"rrea.video_diag_energy_threshold_eV={args.energy_threshold_eV:.17g}",
        *(
            [
                f"rrea.field_taper_r_start_m={taper_start:.17g}",
                f"rrea.field_taper_r_end_m={args.field_taper_r_end_m:.17g}",
            ]
            if taper_start is not None
            else []
        ),
        *(
            [
                "rrea.ion_drift_enable=1",
                f"rrea.ion_mobility_model={args.ion_mobility_model}",
                f"rrea.positive_ion_reduced_mobility_stp_m2_per_vs={args.positive_ion_reduced_mobility_stp_m2_per_vs:.17g}",
                f"rrea.negative_ion_reduced_mobility_stp_m2_per_vs={args.negative_ion_reduced_mobility_stp_m2_per_vs:.17g}",
                f"rrea.ion_mobility_density_ratio_floor={args.ion_mobility_density_ratio_floor:.17g}",
                f"rrea.ion_drift_cfl={args.ion_drift_cfl:.17g}",
            ]
            if args.native_ion_drift
            else []
        ),
        # Immutable field-model identity: the engine validates the spelling
        # and folds it into physics_config v2, so a checkpoint can never be
        # continued under a different field equation.
        f"rrea.field_model={args.field_model}",
        # The low-energy fluid electron mobility and attachment scale with the
        # local air density by default (reduced STP mobility / nu2*rho +
        # nu3*rho^2 attachment). Explicit constant/absolute models remain
        # available for controlled sensitivity work.
        f"rrea.electron_mobility_model={args.electron_mobility_model}",
        f"rrea.electron_reduced_mobility_stp_m2_per_vs={args.electron_reduced_mobility_stp_m2_per_vs:.17g}",
        f"rrea.fluid_attachment_model={args.fluid_attachment_model}",
        f"rrea.attachment_nu2_stp_s={args.attachment_nu2_stp_s:.17g}",
        f"rrea.attachment_nu3_stp_s={args.attachment_nu3_stp_s:.17g}",
        # en_table closure models bind their authenticated bundle; the engine
        # re-hashes the manifest and the table against this pin on every run.
        *(
            [
                f"rrea.electron_closure_manifest={args.electron_closure_manifest}",
                f"rrea.electron_closure_manifest_sha256={args.electron_closure_manifest_sha256}",
            ]
            if getattr(args, "electron_closure_manifest", None) is not None
            else []
        ),
        f"amr.max_grid_size={args.max_grid_size}",
        *(
            [f"rrea.transport_omp_threads={args.transport_omp_threads}"]
            if args.transport_omp_threads is not None
            else []
        ),
        *(
            [f"rrea.fluid_omp_threads={args.fluid_omp_threads}"]
            if args.fluid_omp_threads is not None
            else []
        ),
        *(
            [
                "rrea.allow_restart_epoch_change=1",
                f"rrea.restart_epoch_change_reason={args.restart_epoch_reason}",
            ]
            if args.restart_epoch_break
            else []
        ),
        *(
            [f"rrea.poisson_max_bottom_iterations={args.poisson_max_bottom_iterations}"]
            if args.poisson_max_bottom_iterations is not None
            else []
        ),
        # The V-cycle budget. The re-anchored closure screens the core to
        # ~1e-12 of ambient, and that conductivity contrast made MLMG miss its
        # 1e-10 relative tolerance inside the stock 200 iterations, aborting a
        # capture at t=8.5 us. Raising the budget keeps the tolerance -- and so
        # the field accuracy -- untouched, unlike loosening the tolerance.
        *(
            [f"rrea.poisson_max_mg_iterations={args.poisson_max_mg_iterations}"]
            if args.poisson_max_mg_iterations is not None
            else []
        ),
        # Unlike the budget above, this CHANGES THE ANSWER, so it stays in the
        # engine's canonical configuration and a run that sets it cannot be
        # restarted from a checkpoint written without it.
        *(
            [f"rrea.poisson_relative_tolerance={args.poisson_relative_tolerance:.17g}"]
            if args.poisson_relative_tolerance is not None
            else []
        ),
        # MLMG stops at max(rtol * |rhs|, atol), so when the RHS itself is
        # small -- a screened core is exactly that -- the absolute floor is
        # what the solve is actually chasing, and the relative knob alone
        # cannot help it.
        *(
            [f"rrea.poisson_absolute_tolerance={args.poisson_absolute_tolerance:.17g}"]
            if args.poisson_absolute_tolerance is not None
            else []
        ),
        *(
            [f"algo.load_balance_intervals={args.load_balance_intervals}"]
            if args.load_balance_intervals is not None
            else []
        ),
        *(
            [
                "diagnostics.diags_names=diag0",
                "diag1",
                "chk",
                "chk.format=checkpoint",
                "chk.diag_type=Full",
                f"chk.intervals={args.checkpoint_interval}",
                f"chk.file_prefix={args.checkpoint_prefix}",
            ]
            if args.checkpoint_interval is not None
            else []
        ),
        *(
            [
                "rrea.cd_plane_z_m="
                + " ".join(f"{value:.17g}" for value in args.cd_plane_z_m),
                f"rrea.cd_plane_output_interval_s={args.cd_plane_output_interval_s:.17g}",
                f"rrea.cd_plane_core_radius_m={args.channel_radius_m:.17g}",
            ]
            if args.cd_plane_diagnostics
            else []
        ),
        *(["rrea.debug_disable_hard_moller_secondaries=1"] if args.disable_hard_moller_secondaries else []),
        *(
            [f"rrea.low_energy_cutoff_eV={args.low_energy_cutoff_eV:.17g}"]
            if args.low_energy_cutoff_eV is not None
            else []
        ),
        *(
            [f"rrea.hard_moller_secondary_threshold_eV={args.hard_moller_secondary_threshold_eV:.17g}"]
            if args.hard_moller_secondary_threshold_eV is not None
            else []
        ),
    ]


def run_capture(args: argparse.Namespace) -> dict[str, Any]:
    args.warpx_exe = args.warpx_exe.expanduser().resolve()
    args.output_dir = Path(os.path.abspath(args.output_dir.expanduser()))
    args.base_input = args.base_input.expanduser().resolve()
    args.manifest = args.manifest.expanduser().resolve()
    args.field_profile = args.field_profile.expanduser().resolve()
    args.density_profile = args.density_profile.expanduser().resolve()
    if args.run_root is not None:
        args.run_root = Path(os.path.abspath(args.run_root.expanduser()))
    if args.restart_checkpoint is None:
        # Keep both paths lexical until prepare_fresh_output_directory repeats
        # the no-follow check immediately before the first write.
        validate_fresh_output_paths(args.output_dir, args.run_root)
    else:
        # A restart capture must already exist. Inspect its lexical ancestors
        # before resolving so a junction/symlink cannot be erased by resolve().
        args.output_dir = validate_capture_mutation_paths(
            args.output_dir, ()
        )
        if args.run_root is not None:
            args.run_root = args.run_root.resolve()
    if args.checkpoint_prefix is not None:
        args.checkpoint_prefix = args.checkpoint_prefix.expanduser().resolve()
    for label, path in (
        ("WarpX executable", args.warpx_exe),
        ("base input", args.base_input),
        ("field profile", args.field_profile),
        ("density profile", args.density_profile),
    ):
        if not path.is_file():
            raise SystemExit(f"missing {label}: {path}")
    manifest_sha256 = require_schema6_manifest(args.manifest, args.manifest_sha256)
    restart_chk: Path | None = None
    restart_bytes_per_frame = 0
    if args.restart_checkpoint is not None:
        # Restart leg: NEVER wipe the capture dir.  Only non-mutating
        # validation happens here; the trim runs later, after the
        # regenerated schedules have been byte-verified, so an aborted
        # restart leaves the existing capture untouched.
        restart_chk = resolve_restart_checkpoint(
            args.output_dir.parent, args.restart_checkpoint
        )
        validate_capture_mutation_paths(
            restart_chk,
            (
                restart_chk / "rrea_checkpoint" / "COMPLETE",
                restart_chk / "rrea_checkpoint" / "metadata.json",
                restart_chk / "rrea_checkpoint" / "physics_config.txt",
                restart_chk / "rrea_checkpoint" / "rank_state.bin",
            ),
        )
        restart_bytes_per_frame = validate_restart_capture(
            args.output_dir, int(restart_chk.name[3:]),
            reduced_schema_migration=bool(args.restart_epoch_break),
        )
        require_restart_video_config_match(args.output_dir, args)
    # Fresh runs defer the (destructive) output-dir wipe until AFTER all the
    # read-only preflight below has passed (review fix 2026-07-21): a malformed
    # profile or an out-of-range taper must abort with the prior capture still
    # intact.  The wipe now happens just before the first fresh write.
    field = load_field_profile(args.field_profile)
    density = load_density_ratio_profile(args.density_profile)
    threshold = load_threshold_profile(args.density_profile)
    ensure_profiles_cover_domain(field, density, threshold)
    e0_v_per_m = args.e0_peak_kv_per_m * 1000.0
    region = find_lowest_above_threshold_region(
        e0_peak_v_per_m=e0_v_per_m,
        field=field,
        threshold=threshold,
        density_ratio=density,
    )
    if region is None:
        raise SystemExit(f"E0={args.e0_peak_kv_per_m:g} kV/m has no above-threshold region")
    cd_reference = coleman_dwyer_profile_reference(
        field=field,
        density_ratio=density,
        threshold_profile=threshold,
        e0_peak_v_per_m=e0_v_per_m,
    )
    args.cd_plane_z_m = (
        build_cd_plane_z_m(cd_reference, args.n_cell_z)
        if args.cd_plane_diagnostics and cd_reference is not None
        else []
    )
    if args.seed_source_model == "coleman_dwyer_7p2mev":
        raw_m276 = cd_reference["curves"]["276"]["predicted_multiplication"]
        if raw_m276 is None:
            raise SystemExit(
                "C&D 276 multiplication exceeds the finite range needed to "
                "construct deterministic strict population ceilings"
            )
        m276 = float(raw_m276)
        defaults = cd_population_ceilings(args.macro_count, m276)
        requested = {
            "electron": args.max_electron_macros,
            "photon": args.max_photon_macros,
            "positron": args.max_positron_macros,
        }
        exact = require_exact_cd_population_ceilings(requested, defaults)
        args.max_electron_macros = exact["electron"]
        args.max_photon_macros = exact["photon"]
        args.max_positron_macros = exact["positron"]
    population_ceilings = (
        {
            "electron": args.max_electron_macros,
            "photon": args.max_photon_macros,
            "positron": args.max_positron_macros,
        }
        if args.max_electron_macros is not None
        else None
    )

    taper_audit = None
    if args.field_taper_r_start_m is not None:
        # 2-D taper field audit (review item A12, 2026-07-21). The curl-free
        # lateral taper carries the column potential radially across the fade
        # annulus (the 1500->2000 m attempt gave ~600 kV/m corner blobs), so
        # instead of the old 1-D 0.5*E0 fringe proxy, map the radial fringe |Er|
        # over the fade region and reject any super-threshold pocket.
        taper_audit = audit_taper_field(
            field=field,
            threshold=threshold,
            e0_peak_v_per_m=e0_v_per_m,
            taper_r_start_m=args.field_taper_r_start_m,
            taper_r_end_m=args.field_taper_r_end_m,
            domain_radius_m=args.domain_radius_m,
        )
        loc = taper_audit["max_fringe_location"]
        print(
            f"field taper {args.field_taper_r_start_m:g}->"
            f"{args.field_taper_r_end_m:g} m: column potential span "
            f"{taper_audit['column_potential_span_v'] / 1e6:.1f} MV, max fringe |Er| = "
            f"{taper_audit['max_fringe_er_v_per_m'] / 1e3:.1f} kV/m "
            f"({taper_audit['max_fringe_over_e0']:.2f} x E0) at "
            f"r={loc['r_m']:.0f} m z={loc['z_m']:.0f} m; super-threshold pockets: "
            f"{taper_audit['n_super_threshold_pockets']} "
            f"(audit {taper_audit['audit_digest_sha256'][:12]})"
        )
        if not taper_audit["passed"] and not args.allow_taper_fringe:
            worst = max(taper_audit["pockets"], key=lambda p: p["er_over_threshold"])
            raise SystemExit(
                f"taper field audit FAILED: {taper_audit['n_super_threshold_pockets']} "
                "super-threshold radial-fringe pocket(s) in the fade region (worst "
                f"|Er| {worst['er_v_per_m'] / 1e3:.1f} kV/m = {worst['er_over_threshold']:.2f}x "
                f"threshold at r={worst['r_m']:.0f} m z={worst['z_m']:.0f} m). Widen the "
                "fade, or pass --allow-taper-fringe to accept this audited "
                f"configuration (digest {taper_audit['audit_digest_sha256']})"
            )
        if not taper_audit["passed"]:
            print(
                "WARNING: --allow-taper-fringe set; accepting "
                f"{taper_audit['n_super_threshold_pockets']} super-threshold pocket(s) "
                f"(audit digest {taper_audit['audit_digest_sha256']})"
            )

    case_id = f"profiled_video_E0_{args.e0_peak_kv_per_m:g}kVpm".replace(".", "p")
    if args.seed_source_model == "coleman_dwyer_7p2mev":
        case_id += f"_cd_r{args.seed_realization_id:03d}"
        seed_kwargs: dict[str, Any] = {
            "kinetic_energies_eV": conditioned_exponential_seed_energies(
                args.macro_count,
                realization_id=args.seed_realization_id,
            ),
            "fixed_axial_position": True,
            "source_region": "coleman_dwyer_fixed_z_disk",
            "direction_model": "coleman_dwyer_positive_z",
        }
    else:
        seed_kwargs = {}
    schedule = args.output_dir / "profiled_video_seed_schedule.csv"
    if restart_chk is not None:
        validate_capture_mutation_paths(args.output_dir, (schedule,))
        # Regenerate deterministically into a scratch name and byte-compare:
        # the engine strict-matches the seed schedule SHA256 on restore, so
        # any flag drift must abort HERE, before WarpX is even launched.
        with tempfile.TemporaryDirectory(prefix="rrea_restart_seed_probe_") as scratch:
            probe = Path(scratch) / "profiled_video_seed_schedule.csv"
            injected = write_seed_schedule(
                probe,
                case_id=case_id,
                injection_z_m=region.injection_z_m,
                macro_count=args.macro_count,
                total_weight_real_electrons=args.injected_real_electrons,
                seed_time_window_s=args.seed_time_window_s,
                source_radius_m=args.channel_radius_m,
                **seed_kwargs,
            )
            require_identical_file(probe, schedule, "seed schedule")
    else:
        # First write of a fresh run: every input has now been validated
        # (profiles, above-threshold region, taper fringe, handoff), so it is
        # finally safe to wipe/create the output dir (review fix 2026-07-21).
        args.output_dir = prepare_fresh_output_directory(
            args.output_dir,
            run_root=args.run_root,
            overwrite=args.overwrite_output,
        )
        injected = write_seed_schedule(
            schedule,
            case_id=case_id,
            injection_z_m=region.injection_z_m,
            macro_count=args.macro_count,
            total_weight_real_electrons=args.injected_real_electrons,
            seed_time_window_s=args.seed_time_window_s,
            source_radius_m=args.channel_radius_m,
            **seed_kwargs,
        )
    if taper_audit is not None:
        # Signed 2-D taper field audit artifact (review item A12, 2026-07-21).
        write_json(args.output_dir / "taper_field_audit.json", taper_audit)
    capture_rows, render_map = build_frame_schedule(
        dt_s=args.dt_s,
        early_frames=args.early_frames,
        late_frames=args.late_frames,
        early_stop_s=args.early_stop_s,
        final_time_s=(
            args.video_capture_final_time_s
            if args.video_capture_final_time_s is not None
            else args.stop_time_s
        ),
        warp_capture_points=(
            parse_warp_control_points(args.warp_capture_spec, flag_name="--warp-capture-spec")
            if args.warp_capture_spec
            else None
        ),
        warp_capture_fps=args.warp_capture_fps,
    )
    frame_bytes = estimate_video_stream_bytes(
        len(capture_rows), args.video_nr, args.video_nz
    )
    print(
        f"video capture schedule: {len(capture_rows)} frames "
        f"(~{frame_bytes / 1e9:.1f} GB raw frame stream)",
        flush=True,
    )
    frame_schedule = args.output_dir / "video_capture_steps.csv"
    extends_schedule = False
    if restart_chk is not None:
        validate_capture_mutation_paths(args.output_dir, (frame_schedule,))
        with tempfile.TemporaryDirectory(prefix="rrea_restart_frame_probe_") as scratch:
            probe = Path(scratch) / "video_capture_steps.csv"
            write_capture_schedule(probe, capture_rows)
            extends_schedule = require_identical_file(
                probe, frame_schedule, "frame schedule", allow_append=True
            )
    if restart_chk is None or extends_schedule:
        write_capture_schedule(frame_schedule, capture_rows)
    video_dir = args.output_dir / "rrea_video"
    # The render map must follow an extended schedule too, or the appended
    # frames are captured into the stream and then never rendered.
    if restart_chk is None or extends_schedule:
        write_json(args.output_dir / "video_render_map.json", render_map)

    max_step = resolve_max_step(args.max_step, args.stop_time_s, args.dt_s)
    command = [
        *launcher_prefix(args.launcher, args.ranks, args.cpus_per_rank),
        str(args.warpx_exe),
        str(args.base_input),
        # adaptive_resample_v1 population control (ON by default, user
        # decision 2026-07-17; --population-target-electron-macros 0 turns it
        # off and reverts to plain strict_abort_v1 ceilings).
        *profiled_overrides(
            args=args,
            case_id=case_id,
            run_dir=args.output_dir,
            schedule=schedule,
            e0_v_per_m=e0_v_per_m,
            injected_real_electrons=injected,
            region=region,
            stop_time_s=args.stop_time_s,
            max_step=max_step,
            verified_manifest_sha256=manifest_sha256,
            population_target=float(args.population_target_electron_macros),
            population_control_interval=args.population_control_interval,
            population_split_min_weight=args.population_split_min_weight,
            population_ceilings=population_ceilings,
            rng_seed=args.transport_rng_seed,
        ),
        *capture_feature_overrides(
            args,
            video_dir=video_dir,
            frame_schedule=frame_schedule,
        ),
        *validate_user_warpx_overrides(args.extra_warpx_arg),
        *([f"amr.restart={restart_chk}"] if restart_chk is not None else []),
    ]
    omp_threads = args.cpus_per_rank if args.omp_threads is None else args.omp_threads
    driver_arguments = resolved_driver_arguments(args)
    driver_arguments.update(
        {
            "effective_max_step": max_step,
            "effective_omp_threads": omp_threads,
            "resolved_restart_checkpoint": (
                str(restart_chk.resolve()) if restart_chk is not None else None
            ),
        }
    )
    restart_fingerprint_audit = None
    if restart_chk is not None:
        # This is the final read-only restart gate.  In particular it runs
        # before trim_restart_capture, closing the old window in which an
        # arbitrary but complete checkpoint could truncate a capture and only
        # then be rejected by the engine's strict configuration match.
        validate_capture_mutation_paths(
            args.output_dir, (args.output_dir / "command.json",)
        )
        restart_fingerprint_audit = validate_restart_fingerprints(
            output_dir=args.output_dir,
            checkpoint=restart_chk,
            current_command=command,
            args=args,
            manifest_sha256=manifest_sha256,
            seed_schedule_sha256=sha256_file(schedule),
            executable_sha256=sha256_file(args.warpx_exe),
            field_profile_sha256=field.sha256,
            density_profile_sha256=density.sha256,
            threshold_profile_sha256=threshold.sha256,
        )
        trim_restart_capture(
            args.output_dir,
            restart_chk,
            restart_bytes_per_frame,
            cd_plane_altitudes_m=[
                z_m + ALTITUDE_AT_Z0_M for z_m in args.cd_plane_z_m
            ],
        )
    run_command(
        command,
        args.output_dir,
        omp_threads,
        provenance={
            "warpx_executable": str(args.warpx_exe.resolve()),
            "warpx_executable_sha256": sha256_file(args.warpx_exe),
            "runner_source_set_sha256": os.environ.get(
                "RREA_CD_RUNTIME_SOURCE_SET_SHA256"
            ),
            "canonical_sbatch_sha256": os.environ.get(
                "RREA_CD_CANONICAL_SBATCH_SHA256"
            ),
            "base_input": str(args.base_input.resolve()),
            "base_input_sha256": sha256_file(args.base_input),
            "field_profile": str(args.field_profile.resolve()),
            "field_profile_sha256": field.sha256,
            "density_profile": str(args.density_profile.resolve()),
            "density_profile_sha256": density.sha256,
            "threshold_profile_sha256": threshold.sha256,
            "manifest": str(args.manifest.resolve()),
            "manifest_sha256": manifest_sha256,
            "seed_schedule": str(schedule),
            "seed_schedule_sha256": sha256_file(schedule),
            "frame_schedule": str(frame_schedule),
            "frame_schedule_sha256": sha256_file(frame_schedule),
            "e0_peak_kv_per_m": args.e0_peak_kv_per_m,
            "launcher": args.launcher,
            "ranks": args.ranks,
            "cpus_per_rank": args.cpus_per_rank,
            "omp_threads": omp_threads,
            "seed_source_model": args.seed_source_model,
            "seed_realization_id": args.seed_realization_id,
            "transport_rng_seed": args.transport_rng_seed,
            "cd_seed_design": args.cd_seed_design,
            "cd_seed_escalation_reason": args.cd_seed_escalation_reason,
            "cd_population_resampling_reason": args.cd_population_resampling_reason,
            "cd_diagnostic_seed_count": args.cd_diagnostic_seed_count,
            "cd_diagnostic_reason": args.cd_diagnostic_reason,
            "cd_population_resampled": bool(args.cd_allow_population_resampling),
            "restart_epoch_break": bool(args.restart_epoch_break),
            "restart_epoch_reason": args.restart_epoch_reason,
            "restart_epoch_acknowledged": bool(args.restart_epoch_acknowledged),
            "restart_epoch_deviations": (
                None
                if restart_fingerprint_audit is None
                else restart_fingerprint_audit["restart_epoch_deviations"]
            ),
            "cd_seed_permutation": (
                "splitmix64_fisher_yates_v1"
                if args.seed_source_model == "coleman_dwyer_7p2mev"
                else None
            ),
            "coleman_dwyer_reference": cd_reference,
            "resolved_driver_arguments": driver_arguments,
            "restart_fingerprint_audit": restart_fingerprint_audit,
        },
        completion_artifacts_to_invalidate=(
            "profiled_video_capture_summary.json",
            "run_finalized.json",
        ),
        checkpoint_rotation=(
            (args.checkpoint_prefix, args.checkpoint_keep)
            if args.checkpoint_interval is not None
            and args.checkpoint_prefix is not None
            else None
        ),
    )
    video_frame_count = validate_completed_video_capture(
        args.output_dir,
        [int(row["step"]) for row in capture_rows],
    )
    video_logical_view_count = sum(
        len(segment["frames"]) for segment in render_map["segments"].values()
    )
    reduced_path = args.output_dir / "rrea_reduced.csv"
    reduced_rows = read_reduced(reduced_path) if reduced_path.exists() else []
    summary = {
        "status": "completed",
        "transport_model": SCHEMA6_TRANSPORT_MODEL,
        "interaction_table_manifest": str(args.manifest),
        "interaction_table_manifest_sha256": manifest_sha256,
        "restart_checkpoint": str(restart_chk) if restart_chk is not None else None,
        "case_id": case_id,
        "e0_peak_kv_per_m": args.e0_peak_kv_per_m,
        "stop_time_s": args.stop_time_s,
        "video_capture_final_time_s": (
            args.video_capture_final_time_s
            if args.video_capture_final_time_s is not None
            else args.stop_time_s
        ),
        "max_step": max_step,
        "dt_s": args.dt_s,
        "macro_count": args.macro_count,
        "injected_real_electrons": injected,
        "seed_time_window_s": args.seed_time_window_s,
        "seed_source_model": args.seed_source_model,
        "seed_realization_id": args.seed_realization_id,
        "transport_rng_seed": args.transport_rng_seed,
        "cd_seed_design": args.cd_seed_design,
        "cd_seed_escalation_reason": args.cd_seed_escalation_reason,
        "cd_population_resampling_reason": args.cd_population_resampling_reason,
        "cd_diagnostic_seed_count": args.cd_diagnostic_seed_count,
        "cd_diagnostic_reason": args.cd_diagnostic_reason,
        # Pooling gates: a resampled realization is unbiased but noisier, and a
        # reduced-statistics one is an engine diagnostic rather than science.
        # The report must be able to tell either apart from a certified run.
        "cd_population_resampled": bool(args.cd_allow_population_resampling),
        "cd_reduced_statistics_diagnostic": args.cd_diagnostic_seed_count is not None,
        "restart_epoch_break": bool(args.restart_epoch_break),
        "restart_epoch_reason": args.restart_epoch_reason,
        "restart_epoch_acknowledged": bool(args.restart_epoch_acknowledged),
        "restart_epoch_deviations": (
            None
            if restart_fingerprint_audit is None
            else restart_fingerprint_audit["restart_epoch_deviations"]
        ),
        "cd_seed_permutation": (
            "splitmix64_fisher_yates_v1"
            if args.seed_source_model == "coleman_dwyer_7p2mev"
            else None
        ),
        "population_target_electron_macros": args.population_target_electron_macros,
        "population_control_interval": args.population_control_interval,
        "strict_population_ceilings": population_ceilings,
        "cd_plane_diagnostics": args.cd_plane_diagnostics,
        "cd_plane_z_m": args.cd_plane_z_m,
        "cd_plane_output_interval_s": args.cd_plane_output_interval_s,
        "cd_plane_output": (
            str(args.output_dir / "rrea_cd_plane_flux.csv")
            if args.cd_plane_diagnostics
            else None
        ),
        "ranks": args.ranks,
        "cpus_per_rank": args.cpus_per_rank,
        "omp_threads": omp_threads,
        "injected_charge_C": injected * 1.602176634e-19,
        "source_radius_m": args.channel_radius_m,
        "rough_uniform_sphere_self_field_kV_per_m": (
            injected * 1.602176634e-19
            / ((2.0 / 3.0) * math.pi * args.channel_radius_m**3)
            * args.channel_radius_m
            / (3.0 * 8.8541878128e-12)
            / 1000.0
        ),
        "rough_uniform_cylinder_self_field_kV_per_m": (
            injected * 1.602176634e-19
            / ((2.0 / 3.0) * math.pi * args.channel_radius_m**3)
            * args.channel_radius_m
            / (2.0 * 8.8541878128e-12)
            / 1000.0
        ),
        "above_threshold_region": region_to_dict(region),
        "coleman_dwyer_reference": cd_reference,
        "profiles": profile_metadata(field, density, threshold),
        "base_input_path": str(args.base_input.resolve()),
        "base_input_sha256": sha256_file(args.base_input),
        "warpx_executable_path": str(args.warpx_exe.resolve()),
        "warpx_executable_sha256": sha256_file(args.warpx_exe),
        "runner_source_set_sha256": os.environ.get(
            "RREA_CD_RUNTIME_SOURCE_SET_SHA256"
        ),
        "canonical_sbatch_sha256": os.environ.get(
            "RREA_CD_CANONICAL_SBATCH_SHA256"
        ),
        "seed_schedule_path": str(schedule.resolve()),
        "seed_schedule_sha256": sha256_file(schedule),
        "frame_schedule_sha256": sha256_file(frame_schedule),
        "video_frame_count": video_frame_count,
        "video_logical_view_count": video_logical_view_count,
        "early_frames": args.early_frames,
        "late_frames": args.late_frames,
        "domain_radius_m": args.domain_radius_m,
        "domain_height_m": DOMAIN_HEIGHT_M,
        "n_cell_r": args.n_cell_r,
        "n_cell_z": args.n_cell_z,
        "field_taper_r_start_m": args.field_taper_r_start_m,
        "field_taper_r_end_m": args.field_taper_r_end_m,
        "video_nr": args.video_nr,
        "video_nz": args.video_nz,
        "video_r_min_m": args.video_r_min_m,
        "video_r_max_m": args.video_r_max_m,
        "video_z_min_m": args.video_z_min_m,
        "video_z_max_m": args.video_z_max_m,
        "video_dir": str(video_dir),
        "native_ion_drift": args.native_ion_drift,
        "ion_mobility_model": args.ion_mobility_model,
        "positive_ion_reduced_mobility_stp_m2_per_vs": args.positive_ion_reduced_mobility_stp_m2_per_vs,
        "negative_ion_reduced_mobility_stp_m2_per_vs": args.negative_ion_reduced_mobility_stp_m2_per_vs,
        "ion_mobility_density_ratio_floor": args.ion_mobility_density_ratio_floor,
        "ion_drift_cfl": args.ion_drift_cfl,
        "field_model": args.field_model,
        "electron_mobility_model": args.electron_mobility_model,
        "electron_reduced_mobility_stp_m2_per_vs": args.electron_reduced_mobility_stp_m2_per_vs,
        "fluid_attachment_model": args.fluid_attachment_model,
        "attachment_nu2_stp_s": args.attachment_nu2_stp_s,
        "attachment_nu3_stp_s": args.attachment_nu3_stp_s,
        "electron_closure_manifest": (
            str(args.electron_closure_manifest)
            if args.electron_closure_manifest is not None
            else None
        ),
        "electron_closure_manifest_sha256": args.electron_closure_manifest_sha256,
        "frame_schedule": str(frame_schedule),
        "render_map": str(args.output_dir / "video_render_map.json"),
        "final_reduced_row": reduced_rows[-1] if reduced_rows else None,
        "extra_warpx_arg": args.extra_warpx_arg,
    }
    write_json(args.output_dir / "profiled_video_capture_summary.json", summary)
    return summary


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--warpx-exe", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument(
        "--run-root",
        type=Path,
        help="Required for a fresh run; --output-dir must resolve strictly below it.",
    )
    parser.add_argument(
        "--overwrite-output",
        action="store_true",
        help="Replace a non-empty output only when it carries the RREA ownership marker.",
    )
    parser.add_argument("--base-input", type=Path, default=DEFAULT_BASE_INPUT)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument(
        "--manifest-sha256",
        required=True,
        help="independently approved SHA-256 of the promoted schema-6 manifest",
    )
    parser.add_argument("--field-profile", type=Path, default=DEFAULT_FIELD_PROFILE)
    parser.add_argument("--density-profile", type=Path, default=DEFAULT_DENSITY_PROFILE)
    parser.add_argument("--launcher", choices=["none", "srun", "mpiexec"], default="none")
    parser.add_argument("--ranks", type=int, default=1)
    parser.add_argument("--cpus-per-rank", type=int, default=1)
    parser.add_argument(
        "--omp-threads",
        type=int,
        help=(
            "Global OMP_NUM_THREADS value. Defaults to --cpus-per-rank; set to 1 "
            "when allocating multiple CPUs per rank solely for scoped RREA OpenMP."
        ),
    )
    parser.add_argument("--e0-peak-kv-per-m", type=finite_float, required=True)
    parser.add_argument(
        "--population-target-electron-macros",
        type=nonnegative_int,
        default=None,
        help="adaptive_resample_v1 electron macro target (unbiased "
             "roulette/split band; strict ceilings stay as backstops). "
             "The default comes from config/rrea_defaults.json through "
             "rrea_run_support.py. 0 disables population control "
             "(strict_abort_v1). Restart legs must keep the same value.",
    )
    parser.add_argument(
        "--population-control-interval",
        type=int,
        default=DEFAULT_POPULATION_CONTROL_INTERVAL,
        help="steps between population-control passes",
    )
    parser.add_argument(
        "--population-split-min-weight", type=finite_float, default=None,
        help="never split macros below this weight (default: the seed "
             "macro weight = injected-real-electrons / macro-count)",
    )
    parser.add_argument("--max-electron-macros", type=int)
    parser.add_argument("--max-photon-macros", type=int)
    parser.add_argument("--max-positron-macros", type=int)
    parser.add_argument(
        "--restart-checkpoint",
        default=None,
        help="resume a previous leg instead of starting fresh: a chkNNNNNN "
             "directory, or 'auto' = the highest complete checkpoint next to "
             "the capture dir. The capture dir is NOT wiped; capture files "
             "are trimmed to the checkpoint step and the engine appends. All "
             "physics flags must be identical to the original leg (the "
             "engine strict-matches the config; this driver additionally "
             "byte-compares the regenerated seed/frame schedules).",
    )
    # Seed macro count comes from the single-source config. Population control,
    # when enabled, manages the maximum macro population independently.
    parser.add_argument("--macro-count", type=int)
    parser.add_argument("--injected-real-electrons", type=finite_float)
    parser.add_argument("--seed-time-window-s", type=finite_float, default=None)
    parser.add_argument(
        "--seed-source-model",
        choices=["production_mono_1mev", "coleman_dwyer_7p2mev"],
        default="production_mono_1mev",
    )
    parser.add_argument("--seed-realization-id", type=nonnegative_int, default=0)
    parser.add_argument(
        "--transport-rng-seed",
        type=nonnegative_int,
        help=(
            "Explicit transport RNG seed for independent production-source "
            "realizations. C&D runs derive and enforce 7000001 + realization id."
        ),
    )
    parser.add_argument(
        "--cd-seed-escalation-200k",
        action="store_true",
        help="Explicitly select the planned 200k unit-weight C&D seed escalation.",
    )
    parser.add_argument(
        "--cd-seed-escalation-reason",
        help="Required reason for the 200k C&D escalation (for provenance).",
    )
    parser.add_argument(
        "--cd-diagnostic-seed-count",
        type=int,
        help=(
            "Run a reduced-statistics ENGINE DIAGNOSTIC rather than a scientific "
            "realization. Only defensible for paired comparisons such as a "
            "timestep ladder, where seed noise cancels between rungs."
        ),
    )
    parser.add_argument(
        "--cd-diagnostic-reason",
        help="Required reason for a reduced-statistics diagnostic (provenance).",
    )
    parser.add_argument(
        "--cd-allow-population-resampling",
        action="store_true",
        help=(
            "Permit adaptive_resample_v1 on a Coleman-Dwyer run. Horvitz-Thompson "
            "reweighting keeps the flux estimate unbiased, but the realization is "
            "labelled resampled and must never be pooled with resampling-off ones."
        ),
    )
    parser.add_argument(
        "--cd-population-resampling-reason",
        help="Required reason for permitting C&D population resampling (provenance).",
    )
    parser.add_argument(
        "--restart-epoch-break",
        action="store_true",
        help=(
            "Continue this restart across a rank-count change and/or an engine "
            "rebuild: the checkpoint's writer_nprocs and executable "
            "fingerprints become loudly recorded deviations instead of fatal "
            "mismatches, here and engine-side. Tolerates a mismatch, never "
            "expects one. Implies --restart-epoch-acknowledged."
        ),
    )
    parser.add_argument(
        "--restart-epoch-reason",
        help="Required reason for --restart-epoch-break (engine token + provenance).",
    )
    parser.add_argument(
        "--restart-epoch-acknowledged",
        action="store_true",
        help=(
            "Acknowledge an earlier epoch break or a canonical-sbatch edit: "
            "leg-1 command.json is write-once, so its ranks/executable/sbatch "
            "fingerprints keep disagreeing on every later leg of the run. "
            "Driver-only; engine gates stay at full strength."
        ),
    )
    parser.add_argument("--cd-plane-diagnostics", action="store_true")
    parser.add_argument(
        "--cd-plane-output-interval-s", type=finite_float, default=1.0e-8
    )
    parser.add_argument(
        "--channel-radius-m", type=finite_float, default=None
    )
    parser.add_argument("--channel-length-m", type=finite_float, default=None)
    parser.add_argument("--n-cell-r", type=int, default=None)
    parser.add_argument("--n-cell-z", type=int, default=None)
    parser.add_argument(
        "--domain-radius-m",
        type=finite_float,
        default=None,
        help="Physical RZ domain radius (geometry.prob_hi radial extent); "
        "scale --n-cell-r with it to keep the cell size unchanged. "
        "Default: config/rrea_defaults.json capture_defaults.",
    )
    parser.add_argument(
        "--field-taper-r-start-m",
        type=finite_float,
        default=None,
        help=(
            "Radius up to which the ambient field keeps its full profile "
            "strength; a quintic-smoothstep taper brings it to zero at "
            "--field-taper-r-end-m. Default: OFF (laterally uniform "
            "ambient field, wall pinned at the ambient potential). Set both "
            "taper flags together, and make the fade wide: the fringe field "
            "scales as the column potential over the fade width (guarded, "
            "see --allow-taper-fringe)."
        ),
    )
    parser.add_argument(
        "--field-taper-r-end-m",
        type=finite_float,
        default=None,
        help="Radius where the tapered ambient field reaches zero.",
    )
    parser.add_argument(
        "--allow-taper-fringe",
        action="store_true",
        help=(
            "Override the taper fringe-field guard. Any curl-free field "
            "that terminates the profile laterally must carry the column "
            "potential radially across the fade annulus (fringe |Er| ~= "
            "1.875*(delta_phi/2)/width); by default the driver aborts when "
            "that estimate exceeds 0.5*E0_peak."
        ),
    )
    # Defaults for the block below come from config/rrea_defaults.json
    # capture_defaults (late-resolved after parsing).
    parser.add_argument("--dt-s", type=finite_float, default=None)
    parser.add_argument("--stop-time-s", type=finite_float, default=None)
    parser.add_argument(
        "--video-capture-final-time-s",
        type=finite_float,
        help=(
            "Optional fixed end of the compact video schedule. Restart pulse "
            "extensions may retain the original schedule while plane "
            "diagnostics continue to a later --stop-time-s."
        ),
    )
    parser.add_argument("--max-step", type=int)
    parser.add_argument("--diag-interval", type=int, default=None)
    parser.add_argument("--video-nr", type=int, default=None)
    parser.add_argument("--video-nz", type=int, default=None)
    parser.add_argument("--early-stop-s", type=finite_float, default=None)
    parser.add_argument("--early-frames", type=int, default=None)
    parser.add_argument("--late-frames", type=int, default=None)
    parser.add_argument(
        "--warp-capture-spec",
        help="Optional cinematic-playback control points "
        "('sim_time_us:playback_rate_us_per_s', comma-separated, same format "
        "as the renderer's --warp-spec). Adds capture frames paced so the "
        "time-warped render has real physical states wherever it dwells.",
    )
    parser.add_argument(
        "--warp-capture-fps",
        type=finite_float,
        default=None,
        help="Capture-frame rate (per second of warped video) for "
        "--warp-capture-spec; 12 halves the data of the 24 fps playback while "
        "keeping interpolation gaps invisible.",
    )
    parser.add_argument(
        "--extra-warpx-arg",
        action="append",
        default=[],
        help="Additional complete, nonphysics WarpX override, e.g. warpx.verbose=1.",
    )
    parser.add_argument("--max-grid-size", type=int, default=None)
    parser.add_argument("--transport-omp-threads", type=int)
    parser.add_argument("--fluid-omp-threads", type=int)
    parser.add_argument("--poisson-max-bottom-iterations", type=int)
    parser.add_argument(
        "--poisson-max-mg-iterations",
        type=int,
        default=None,
        help=(
            "MLMG V-cycle budget (engine default 200). Raise it when a stiff "
            "conductivity contrast makes the solve miss its tolerance; that "
            "keeps the tolerance, and so the field accuracy, unchanged."
        ),
    )
    parser.add_argument(
        "--poisson-relative-tolerance",
        type=finite_float,
        default=None,
        help=(
            "MLMG relative tolerance (engine default 1e-10). Loosening this "
            "trades field accuracy for convergence on a stiff operator. "
            "Technical, restart-mutable; the change is recorded only in argv "
            "provenance."
        ),
    )
    parser.add_argument(
        "--poisson-absolute-tolerance",
        type=finite_float,
        default=None,
        help=(
            "MLMG absolute tolerance (engine default 1e-12). The target is "
            "max(rtol * max(|rhs|, |initial residual|), atol); which term "
            "binds is a runtime number the solver logs as rhs_norm_inf / "
            "initial_residual_norm_inf -- read those before turning this."
        ),
    )
    parser.add_argument("--load-balance-intervals")
    parser.add_argument("--checkpoint-interval", type=int)
    parser.add_argument("--checkpoint-prefix", type=Path)
    parser.add_argument(
        "--checkpoint-keep",
        type=int,
        default=None,
        help="COMPLETE checkpoints to retain while running (config default).",
    )
    parser.add_argument(
        "--disable-hard-moller-secondaries",
        action="store_true",
        help=(
            "Disable discrete hard-Moller secondary spawning while restoring the "
            "hard-Moller mean loss to the continuous collision drag."
        ),
    )
    parser.add_argument("--low-energy-cutoff-eV", type=finite_float)
    parser.add_argument("--hard-moller-secondary-threshold-eV", type=finite_float)
    parser.add_argument(
        "--native-ion-drift",
        action="store_true",
        help="Evolve positive/negative ion drift inside the native C++/AMReX fluid update.",
    )
    parser.add_argument(
        "--ion-mobility-model",
        choices=["absolute", "reduced_stp_density_scaled"],
        default=None,
    )
    parser.add_argument("--positive-ion-reduced-mobility-stp-m2-per-vs", type=finite_float, default=None)
    parser.add_argument("--negative-ion-reduced-mobility-stp-m2-per-vs", type=finite_float, default=None)
    parser.add_argument("--ion-mobility-density-ratio-floor", type=finite_float, default=None)
    parser.add_argument("--ion-drift-cfl", type=finite_float, default=None)
    # Density-scaled low-energy electron-fluid coefficients, RE-ANCHORED
    # 2026-08-14 at the operating band (the old pair sat at ~0 Td and
    # ~49-103 Td, both pushing conductivity DOWN).  Derived from de Urquijo
    # 2024 eta/N^2 times Dutton 1975 drift velocity; in measured FLUX terms
    # the pair equals the de Urquijo 10 Td dry-air row (the 2024 paper was
    # misattributed to "Dujko et al." until 2026-08-16, and its own flux
    # drift velocities reach 3 Td).  The derivation and cross-checks are
    # re-run from the shipped config by
    # scripts/verify_fluid_closure_anchors.py.  Deliberately
    # field-INDEPENDENT, so the ~3 Td screened core stays under-attached and
    # under-mobile -- the en_table closure models below resolve that.  nu2
    # stays 0: two-body takes over at 35-40 Td, well above this run.
    # Immutable field-model identity (QE model-scope containment 2026-08).
    # The engine puts the name in its canonical physics configuration
    # (physics_config v2), so cross-mode restart fails closed; choices only
    # lists the implemented model, and the reserved
    # maxwell_rz_yee_material_coupled spelling is rejected here AND by the
    # engine until that branch exists and passes its promotion gates.
    parser.add_argument(
        "--field-model",
        choices=sorted(SUPPORTED_FIELD_MODELS),
        default=None,
    )
    parser.add_argument(
        "--electron-mobility-model",
        choices=["absolute", "reduced_stp_density_scaled", "en_table_flux_v1"],
        default=None,
    )
    parser.add_argument("--electron-reduced-mobility-stp-m2-per-vs", type=finite_float, default=None)
    parser.add_argument(
        "--fluid-attachment-model",
        choices=["constant", "density_scaled", "en_table_attachment_v1"],
        default=None,
    )
    parser.add_argument("--attachment-nu2-stp-s", type=finite_float, default=None)
    parser.add_argument("--attachment-nu3-stp-s", type=finite_float, default=None)
    # en_table closure bundle: required together with a table model above,
    # forbidden without one.  The digest is re-verified here fail-fast and
    # again independently by the engine on every start.
    parser.add_argument("--electron-closure-manifest", type=Path, default=None)
    parser.add_argument("--electron-closure-manifest-sha256", default=None)
    args = parser.parse_args()
    # Late resolution from the single source (config/rrea_defaults.json):
    # these argparse defaults are None on purpose so the json value fills
    # every launch path identically and never bakes into provenance.
    for key in (
        "dt_s", "stop_time_s",
        "domain_radius_m", "n_cell_z",
        "channel_radius_m", "channel_length_m",
        "seed_time_window_s", "diag_interval",
        "early_frames", "late_frames", "warp_capture_fps",
        "ion_mobility_model",
        "positive_ion_reduced_mobility_stp_m2_per_vs",
        "negative_ion_reduced_mobility_stp_m2_per_vs",
        "ion_mobility_density_ratio_floor", "ion_drift_cfl",
        "field_model",
        "electron_mobility_model", "electron_reduced_mobility_stp_m2_per_vs",
        "fluid_attachment_model",
        "attachment_nu2_stp_s", "attachment_nu3_stp_s",
        "poisson_max_bottom_iterations", "checkpoint_keep",
    ):
        if getattr(args, key) is None:
            setattr(args, key, CAPTURE_DEFAULTS[key])
    # One-sane-value parameters are DERIVED, not defaulted (2026-07-27
    # audit); the flags remain for deliberate one-off studies only.
    if args.n_cell_r is None:
        args.n_cell_r = round(args.domain_radius_m / CELL_SIZE_M)
    if args.early_stop_s is None:
        # Absolute window (see EARLY_DENSE_WINDOW_S), clamped so a run shorter
        # than the window still splits into two segments instead of tripping
        # the stop_time_s > early_stop_s check below.
        args.early_stop_s = min(EARLY_DENSE_WINDOW_S, args.stop_time_s / 2.0)
    # The taper is ALWAYS on for production captures (see
    # TAPER_START_DOMAIN_FRACTION).  The C&D campaign path (the
    # coleman_dwyer seed source) is exempt: it compares against the
    # analytic Coleman-Dwyer model under a strict plan contract, and its
    # per-case field -- including deliberately taper-less cohorts -- is
    # pinned there.
    if (
        args.seed_source_model != "coleman_dwyer_7p2mev"
        and args.field_taper_r_start_m is None
        and args.field_taper_r_end_m is None
    ):
        args.field_taper_r_start_m = (
            TAPER_START_DOMAIN_FRACTION * args.domain_radius_m
        )
        args.field_taper_r_end_m = args.domain_radius_m
    # FULL-INFO MANDATE (see VIDEO_DISPLAY_DOMAIN_FRACTION for the history):
    # the capture grid ALWAYS spans the whole domain -- there is no
    # capture-extent knob at all, so any display window stays renderable
    # from saved frames; crop at render time only.  Pixel counts default
    # to native simulation resolution and may be overridden (the C&D
    # campaign pins a thumbnail grid).
    args.video_r_min_m = 0.0
    args.video_r_max_m = args.domain_radius_m
    args.video_z_min_m = 0.0
    args.video_z_max_m = CAPTURE_DEFAULTS["domain_height_m"]
    args.energy_threshold_eV = ENERGY_THRESHOLD_EV
    if args.video_nr is None:
        args.video_nr = args.n_cell_r
    if args.video_nz is None:
        args.video_nz = args.n_cell_z
    # Epoch escalation: flag and reason are paired in both directions (the
    # C&D escalations below set the shape), and both flags only mean
    # something on a restart leg -- there is no epoch to break or
    # acknowledge on leg 1.
    if args.restart_epoch_break and not args.restart_epoch_reason:
        raise SystemExit("--restart-epoch-break requires --restart-epoch-reason")
    if args.restart_epoch_reason and not args.restart_epoch_break:
        raise SystemExit("--restart-epoch-reason requires --restart-epoch-break")
    if (
        args.restart_epoch_break or args.restart_epoch_acknowledged
    ) and args.restart_checkpoint is None:
        raise SystemExit(
            "--restart-epoch-break/--restart-epoch-acknowledged require "
            "--restart-checkpoint: epoch flags only mean something on a "
            "restart leg"
        )
    # The reason rides an engine ParmParse token; AMReX re-tokenizes argv on
    # whitespace, so an embedded space would silently truncate the recorded
    # reason and leave a stray garbage token.
    if args.restart_epoch_reason and any(
        ch.isspace() for ch in args.restart_epoch_reason
    ):
        raise SystemExit(
            "--restart-epoch-reason must be a single whitespace-free token "
            "(e.g. exe_rebuild_and_64rank_scaling_test)"
        )
    if args.restart_epoch_break:
        # The epoch-break leg is itself a leg whose write-once leg-1
        # command.json no longer matches: a break IS an acknowledgement.
        args.restart_epoch_acknowledged = True
    if args.restart_epoch_break and args.ranks >= 64 and args.max_grid_size is None:
        raise SystemExit(
            "an epoch-break leg at >= 64 ranks must pass --max-grid-size "
            "explicitly (in practice 64, matching the original run): the "
            "rank-aware default would flip amr.max_grid_size 64->32, "
            "changing the pinned command token AND the restart BoxArray"
        )
    if args.max_grid_size is None:
        # Rank-aware default (previously sbatch-only logic): the seed
        # channel load-imbalances large boxes at high rank counts.
        args.max_grid_size = (
            CAPTURE_DEFAULTS["max_grid_size_at_64_ranks"]
            if args.ranks >= 64
            else CAPTURE_DEFAULTS["max_grid_size"]
        )
    if args.seed_source_model == "coleman_dwyer_7p2mev":
        expected_transport_seed = cd_transport_rng_seed(args.seed_realization_id)
        if (
            args.transport_rng_seed is not None
            and args.transport_rng_seed != expected_transport_seed
        ):
            raise SystemExit(
                "Coleman-Dwyer transport RNG seed is fixed by --seed-realization-id"
            )
        args.transport_rng_seed = expected_transport_seed
        if args.cd_diagnostic_seed_count is not None and not args.cd_diagnostic_reason:
            raise SystemExit(
                "--cd-diagnostic-seed-count requires --cd-diagnostic-reason"
            )
        if args.cd_diagnostic_seed_count is None and args.cd_diagnostic_reason:
            raise SystemExit(
                "--cd-diagnostic-reason requires --cd-diagnostic-seed-count"
            )
        if args.cd_diagnostic_seed_count is not None and args.cd_seed_escalation_200k:
            raise SystemExit(
                "a reduced-statistics diagnostic cannot also be a 200k escalation"
            )
        desired_seed_count = (
            args.cd_diagnostic_seed_count
            if args.cd_diagnostic_seed_count is not None
            else CD_ESCALATED_SEED_COUNT
            if args.cd_seed_escalation_200k
            else CD_INITIAL_SEED_COUNT
        )
        if args.cd_seed_escalation_200k and not args.cd_seed_escalation_reason:
            raise SystemExit(
                "--cd-seed-escalation-200k requires --cd-seed-escalation-reason"
            )
        if not args.cd_seed_escalation_200k and args.cd_seed_escalation_reason:
            raise SystemExit(
                "--cd-seed-escalation-reason requires --cd-seed-escalation-200k"
            )
        try:
            args.cd_seed_design = (
                cd_diagnostic_seed_design(
                    desired_seed_count, args.cd_diagnostic_reason
                )
                if args.cd_diagnostic_seed_count is not None
                else cd_seed_design(
                    desired_seed_count, args.cd_seed_escalation_reason
                )
            )
        except ValueError as exc:
            raise SystemExit(str(exc)) from exc
        args.macro_count = (
            desired_seed_count if args.macro_count is None else args.macro_count
        )
        args.injected_real_electrons = (
            float(desired_seed_count)
            if args.injected_real_electrons is None
            else args.injected_real_electrons
        )
        args.population_target_electron_macros = (
            0
            if args.population_target_electron_macros is None
            else args.population_target_electron_macros
        )
        if (
            args.macro_count != desired_seed_count
            or args.injected_real_electrons != float(desired_seed_count)
        ):
            raise SystemExit(
                "Coleman-Dwyer source requires exactly 100000 unit-weight seeds, "
                "exactly 200000 with the explicit escalation flag and reason, or "
                "the count named by --cd-diagnostic-seed-count"
            )
        # Resampling is off by default because a C&D realization is a fixed-seed
        # counting experiment. It can be permitted deliberately: at high peak
        # field the population, not physics time, is what exhausts the wall
        # clock, and a run killed before its front clears the top plane yields
        # no endpoint at all. Horvitz-Thompson reweighting keeps the estimate
        # unbiased, but it does add variance, so the realization is labelled and
        # must not be pooled with resampling-off realizations.
        if args.cd_allow_population_resampling and not args.cd_population_resampling_reason:
            raise SystemExit(
                "--cd-allow-population-resampling requires "
                "--cd-population-resampling-reason"
            )
        if not args.cd_allow_population_resampling and args.cd_population_resampling_reason:
            raise SystemExit(
                "--cd-population-resampling-reason requires "
                "--cd-allow-population-resampling"
            )
        if (
            args.population_target_electron_macros != 0
            and not args.cd_allow_population_resampling
        ):
            raise SystemExit(
                "Coleman-Dwyer source requires population resampling disabled "
                "unless --cd-allow-population-resampling is given with a reason"
            )
        if args.cd_allow_population_resampling and args.population_target_electron_macros == 0:
            raise SystemExit(
                "--cd-allow-population-resampling requires a nonzero "
                "--population-target-electron-macros"
            )
        if args.seed_time_window_s != 0.0:
            raise SystemExit("Coleman-Dwyer source requires simultaneous injection")
        if not math.isclose(
            args.channel_radius_m,
            SOURCE_RADIUS_M,
            rel_tol=0.0,
            abs_tol=1.0e-12,
        ):
            raise SystemExit("Coleman-Dwyer source requires the fixed 42 m source disk")
    else:
        if args.cd_seed_escalation_200k or args.cd_seed_escalation_reason:
            raise SystemExit("C&D seed escalation options require the Coleman-Dwyer source")
        args.cd_seed_design = None
        args.macro_count = (
            DEFAULT_SEED_MACRO_COUNT if args.macro_count is None else args.macro_count
        )
        args.population_target_electron_macros = (
            DEFAULT_POPULATION_TARGET_ELECTRON_MACROS
            if args.population_target_electron_macros is None
            else args.population_target_electron_macros
        )
    if args.cd_plane_diagnostics and args.seed_source_model != "coleman_dwyer_7p2mev":
        raise SystemExit("--cd-plane-diagnostics requires the Coleman-Dwyer source model")
    if args.cd_plane_output_interval_s <= 0.0:
        raise SystemExit("--cd-plane-output-interval-s must be positive")
    explicit_ceilings = (
        args.max_electron_macros,
        args.max_photon_macros,
        args.max_positron_macros,
    )
    if any(value is not None for value in explicit_ceilings):
        if not all(value is not None and value > 0 for value in explicit_ceilings):
            raise SystemExit("set all three positive strict macro ceilings together")
        if args.population_target_electron_macros > 0:
            raise SystemExit("explicit strict macro ceilings require population resampling disabled")
    if args.ranks <= 0 or args.cpus_per_rank <= 0:
        raise SystemExit("--ranks and --cpus-per-rank must be positive")
    if args.omp_threads is not None and args.omp_threads <= 0:
        raise SystemExit("--omp-threads must be positive")
    for name in ("transport_omp_threads", "fluid_omp_threads"):
        value = getattr(args, name)
        if value is not None and value <= 0:
            raise SystemExit(f"--{name.replace('_', '-')} must be positive")
    if args.max_grid_size <= 0:
        raise SystemExit("--max-grid-size must be positive")
    if (
        args.poisson_max_bottom_iterations is not None
        and args.poisson_max_bottom_iterations <= 0
    ):
        raise SystemExit("--poisson-max-bottom-iterations must be positive")
    if (
        args.poisson_max_mg_iterations is not None
        and args.poisson_max_mg_iterations <= 0
    ):
        raise SystemExit("--poisson-max-mg-iterations must be positive")
    if (
        args.poisson_relative_tolerance is not None
        and not 0.0 < args.poisson_relative_tolerance < 1.0
    ):
        raise SystemExit("--poisson-relative-tolerance must lie in (0, 1)")
    if (
        args.poisson_absolute_tolerance is not None
        and args.poisson_absolute_tolerance < 0.0
    ):
        raise SystemExit("--poisson-absolute-tolerance must be non-negative")
    if args.checkpoint_interval is not None and args.checkpoint_interval <= 0:
        raise SystemExit("--checkpoint-interval must be positive")
    if args.checkpoint_prefix is not None and args.checkpoint_interval is None:
        raise SystemExit("--checkpoint-prefix requires --checkpoint-interval")
    if args.checkpoint_interval is not None and args.checkpoint_prefix is None:
        args.checkpoint_prefix = args.output_dir.parent / "chk"
    if args.checkpoint_keep is not None and args.checkpoint_keep < 1:
        raise SystemExit("--checkpoint-keep must be >= 1")
    if args.injected_real_electrons is None:
        args.injected_real_electrons = float(
            CAPTURE_DEFAULTS["injected_real_electrons"]
        )
    if args.macro_count <= 0 or args.injected_real_electrons <= 0.0:
        raise SystemExit("macro count and injected real electrons must be positive")
    if args.e0_peak_kv_per_m <= 0.0:
        raise SystemExit("--e0-peak-kv-per-m must be positive")
    if args.channel_radius_m <= 0.0 or args.channel_length_m <= 0.0:
        raise SystemExit("channel radius and length must be positive")
    if args.seed_time_window_s < 0.0:
        raise SystemExit("--seed-time-window-s must be non-negative")
    if args.n_cell_r <= 0 or args.n_cell_z <= 0:
        raise SystemExit("--n-cell-r and --n-cell-z must be positive")
    if args.video_nr <= 0 or args.video_nz <= 0:
        raise SystemExit("video grid dimensions must be positive")
    if args.domain_radius_m <= 0.0:
        raise SystemExit("--domain-radius-m must be positive")
    # Ambient-field radial taper is off unless both radii are given. The fade
    # must be wide enough to keep its circulation-mandated fringe field safe,
    # so both radii are explicit per-run choices.
    if (args.field_taper_r_start_m is not None) != (
        args.field_taper_r_end_m is not None
    ):
        raise SystemExit(
            "set both --field-taper-r-start-m and --field-taper-r-end-m, "
            "or neither"
        )
    # A negative taper radius is a hard error, not a silent "taper disabled";
    # finite_float has already rejected NaN/Inf.
    if args.field_taper_r_start_m is not None:
        if not (
            0.0
            <= args.field_taper_r_start_m
            < args.field_taper_r_end_m
            <= args.domain_radius_m
        ):
            raise SystemExit(
                "field taper requires 0 <= r_start < r_end <= domain radius "
                f"(got {args.field_taper_r_start_m} m, "
                f"{args.field_taper_r_end_m} m, "
                f"domain {args.domain_radius_m} m)"
            )
    if args.stop_time_s <= args.early_stop_s or args.dt_s <= 0.0:
        raise SystemExit("stop time must exceed early stop time and dt must be positive")
    if args.video_capture_final_time_s is not None and (
        args.video_capture_final_time_s <= args.early_stop_s
        or args.video_capture_final_time_s > args.stop_time_s
    ):
        raise SystemExit(
            "--video-capture-final-time-s must exceed --early-stop-s and be "
            "no later than --stop-time-s"
        )
    if args.early_frames <= 0 or args.late_frames <= 0:
        raise SystemExit("frame counts must be positive")
    if args.positive_ion_reduced_mobility_stp_m2_per_vs <= 0.0:
        raise SystemExit("--positive-ion-reduced-mobility-stp-m2-per-vs must be positive")
    if args.negative_ion_reduced_mobility_stp_m2_per_vs <= 0.0:
        raise SystemExit("--negative-ion-reduced-mobility-stp-m2-per-vs must be positive")
    if args.ion_mobility_density_ratio_floor <= 0.0:
        raise SystemExit("--ion-mobility-density-ratio-floor must be positive")
    if args.ion_drift_cfl <= 0.0 or args.ion_drift_cfl > 1.0:
        raise SystemExit("--ion-drift-cfl must be in (0, 1]")
    uses_closure_table = (
        args.electron_mobility_model == "en_table_flux_v1"
        or args.fluid_attachment_model == "en_table_attachment_v1"
    )
    if uses_closure_table:
        if args.electron_closure_manifest is None:
            raise SystemExit(
                "--electron-closure-manifest is required for en_table closure "
                "models"
            )
        if not args.electron_closure_manifest_sha256:
            raise SystemExit(
                "--electron-closure-manifest-sha256 is required for en_table "
                "closure models"
            )
        digest = args.electron_closure_manifest_sha256.lower()
        if len(digest) != 64 or any(
            character not in "0123456789abcdef" for character in digest
        ):
            raise SystemExit(
                "--electron-closure-manifest-sha256 must be a 64-hex SHA-256"
            )
        args.electron_closure_manifest = args.electron_closure_manifest.resolve()
        if not args.electron_closure_manifest.is_file():
            raise SystemExit(
                f"closure manifest not found: {args.electron_closure_manifest}"
            )
        observed = sha256_file(args.electron_closure_manifest)
        if observed != digest:
            raise SystemExit(
                "closure manifest digest mismatch: expected "
                f"{digest} got {observed} (the engine re-verifies this "
                "independently; fix the pin, never the bundle)"
            )
        args.electron_closure_manifest_sha256 = digest
    elif (
        args.electron_closure_manifest is not None
        or args.electron_closure_manifest_sha256
    ):
        raise SystemExit(
            "closure manifest supplied but no en_table closure model selected"
        )
    if args.population_control_interval <= 0:
        raise SystemExit("--population-control-interval must be positive")
    if (
        args.population_split_min_weight is not None
        and args.population_split_min_weight < 0.0
    ):
        raise SystemExit("--population-split-min-weight must be non-negative")
    return args


def main() -> None:
    summary = run_capture(parse_args())
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
