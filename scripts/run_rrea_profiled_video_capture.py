#!/usr/bin/env python3
"""Run a compact profiled RREA video-capture simulation."""

from __future__ import annotations

import argparse
import csv
import json
import math
import shutil
from pathlib import Path
from typing import Any

from rrea_profiled_atmosphere import (
    ALTITUDE_AT_Z0_M,
    C_LIGHT_M_S,
    DEFAULT_DENSITY_PROFILE,
    DEFAULT_FIELD_PROFILE,
    DOMAIN_HEIGHT_M,
    DT_S,
    ensure_profiles_cover_domain,
    find_lowest_above_threshold_region,
    load_density_ratio_profile,
    load_field_profile,
    load_threshold_profile,
    read_reduced,
    region_to_dict,
    write_json,
    write_seed_schedule,
)
from rrea_profiled_atmosphere import launcher_prefix
from run_rrea_profiled_e0_six_lambda_search import (
    DEFAULT_BASE_INPUT,
    DEFAULT_MANIFEST,
    profiled_overrides,
    run_command,
)


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT = ROOT / "runs_rrea/profiled_video_capture"

SMOOTH_CLOUD_CLOSURE_MODE = "smooth_weighted"
SMOOTH_CLOUD_CLOSURE_PASSES = 3

def clean_dir(path: Path) -> None:
    if path.exists():
        shutil.rmtree(path)
    path.mkdir(parents=True)


def linspace(start: float, stop: float, count: int) -> list[float]:
    if count <= 1:
        return [start]
    return [start + (stop - start) * i / (count - 1) for i in range(count)]


def parse_warp_capture_spec(text: str) -> list[tuple[float, float]]:
    # Same format as the renderer's --warp-spec: comma-separated
    # 'sim_time_us:playback_rate_us_per_s' control points, rates interpolated
    # linearly in simulation time between points.
    points: list[tuple[float, float]] = []
    for part in text.split(","):
        part = part.strip()
        if not part:
            continue
        pieces = part.split(":")
        if len(pieces) != 2:
            raise SystemExit(f"--warp-capture-spec entries must be 'time_us:rate_us_per_s', got: {part!r}")
        t_us, rate = float(pieces[0]), float(pieces[1])
        if rate <= 0.0:
            raise SystemExit(f"--warp-capture-spec rates must be positive, got: {part!r}")
        points.append((t_us, rate))
    if not points:
        raise SystemExit("--warp-capture-spec must contain at least one point")
    if [p[0] for p in points] != sorted(p[0] for p in points):
        raise SystemExit("--warp-capture-spec control-point times must be ascending")
    return points


def piecewise_rate_us_per_s(t_us: float, points: list[tuple[float, float]]) -> float:
    if t_us <= points[0][0]:
        return points[0][1]
    for (t0, r0), (t1, r1) in zip(points, points[1:]):
        if t_us <= t1:
            if t1 <= t0:
                return r1
            return r0 + (r1 - r0) * (t_us - t0) / (t1 - t0)
    return points[-1][1]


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
    targets = {
        "early_0_1us": linspace(0.0, early_stop_s, early_frames),
        "late_1_100us": linspace(early_stop_s, final_time_s, late_frames),
    }
    by_step: dict[int, dict[str, Any]] = {}
    render_segments: dict[str, list[dict[str, Any]]] = {}
    for segment, times in targets.items():
        render_segments[segment] = []
        for frame_index, target_time_s in enumerate(times):
            step = int(round(target_time_s / dt_s))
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
            rate = piecewise_rate_us_per_s(t_us, warp_capture_points)
            t_us += max(rate / warp_capture_fps, dt_s * 1.0e6)
            step = min(int(round(t_us * 1.0e-6 / dt_s)), final_step)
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
            "early_0_1us": {
                "title": f"0 to {early_us:g} us",
                "frames": render_segments["early_0_1us"],
                "output": f"profiled_rrea_0_{early_us:g}us_24fps.mp4",
            },
            "late_1_100us": {
                "title": f"{early_us:g} to {final_us:g} us",
                "frames": render_segments["late_1_100us"],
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


def run_capture(args: argparse.Namespace) -> dict[str, Any]:
    clean_dir(args.output_dir)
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

    adaptive_handoff_time_s: float | None = None
    if args.adaptive_handoff:
        distance_m = max(
            0.0,
            region.top_altitude_m
            - region.injection_altitude_m
            + args.handoff_overshoot_m,
        )
        adaptive_handoff_time_s = distance_m / (args.handoff_vz_fraction_c * C_LIGHT_M_S)
        adaptive_handoff_time_s = min(
            max(adaptive_handoff_time_s, args.handoff_min_s),
            args.handoff_max_s,
        )
        args.early_stop_s = adaptive_handoff_time_s
        args.stop_time_s = adaptive_handoff_time_s

    case_id = f"profiled_video_E0_{args.e0_peak_kv_per_m:g}kVpm".replace(".", "p")
    if args.video_mode != "custom":
        case_id += f"_{args.video_mode}"
    schedule = args.output_dir / "profiled_video_seed_schedule.csv"
    injected = write_seed_schedule(
        schedule,
        case_id=case_id,
        injection_z_m=region.injection_z_m,
        macro_count=args.macro_count,
        total_weight_real_electrons=args.injected_real_electrons,
        seed_time_window_s=args.seed_time_window_s,
    )
    capture_rows, render_map = build_frame_schedule(
        dt_s=args.dt_s,
        early_frames=args.early_frames,
        late_frames=args.late_frames,
        early_stop_s=args.early_stop_s,
        final_time_s=args.stop_time_s,
        warp_capture_points=(
            parse_warp_capture_spec(args.warp_capture_spec)
            if args.warp_capture_spec
            else None
        ),
        warp_capture_fps=args.warp_capture_fps,
    )
    frame_bytes = len(capture_rows) * 3 * args.video_nr * args.video_nz * 8
    print(
        f"video capture schedule: {len(capture_rows)} frames "
        f"(~{frame_bytes / 1e9:.1f} GB raw frame stream)",
        flush=True,
    )
    if args.adaptive_handoff:
        handoff_us = args.early_stop_s * 1.0e6
        render_map["segments"]["early_0_1us"]["title"] = f"0 to {handoff_us:.3f} us"
        render_map["segments"]["early_0_1us"]["output"] = "profiled_rrea_0_to_handoff.mp4"
        render_map["segments"]["late_1_100us"]["title"] = f"handoff at {handoff_us:.3f} us"
        render_map["segments"]["late_1_100us"]["output"] = "profiled_rrea_handoff_hold.mp4"
        render_map["combined_output"] = "profiled_rrea_0_to_handoff_combined.mp4"
    frame_schedule = args.output_dir / "video_capture_steps.csv"
    write_capture_schedule(frame_schedule, capture_rows)
    video_dir = args.output_dir / "rrea_video"
    handoff_state_dir = args.output_dir / "fluid_continuation_handoff"
    write_json(args.output_dir / "video_render_map.json", render_map)

    cloud_z_min = region.injection_z_m
    cloud_z_max = min(DOMAIN_HEIGHT_M, region.injection_z_m + args.channel_length_m)
    profile_active_z_min = max(0.0, region.bottom_altitude_m - ALTITUDE_AT_Z0_M)
    profile_active_z_max = min(DOMAIN_HEIGHT_M, region.top_altitude_m - ALTITUDE_AT_Z0_M)
    profile_injection_z_min = region.injection_z_m
    profile_injection_z_max = min(profile_active_z_max, region.injection_z_m + args.channel_length_m)
    max_step = args.max_step if args.max_step is not None else int(math.ceil(args.stop_time_s / args.dt_s))

    command = [
        *launcher_prefix(args.launcher, args.ranks, args.cpus_per_rank),
        str(args.warpx_exe),
        str(args.base_input),
        *profiled_overrides(
            args=args,
            case_id=case_id,
            run_dir=args.output_dir,
            schedule=schedule,
            e0_v_per_m=e0_v_per_m,
            injected_real_electrons=injected,
            cloud_closure=args.cloud_current_closure,
            cloud_z_min_m=cloud_z_min,
            cloud_z_max_m=cloud_z_max,
            profile_active_z_min_m=profile_active_z_min,
            profile_active_z_max_m=profile_active_z_max,
            profile_injection_z_min_m=profile_injection_z_min,
            profile_injection_z_max_m=profile_injection_z_max,
            stop_time_s=args.stop_time_s,
            max_step=max_step,
        ),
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
                f"rrea.cloud_current_closure_mode={SMOOTH_CLOUD_CLOSURE_MODE}",
                f"rrea.cloud_current_smooth_passes={SMOOTH_CLOUD_CLOSURE_PASSES}",
                "rrea.cloud_current_min_carrier_volume_fraction=1.0e-4",
            ]
            if args.cloud_current_closure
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
        *(
            [
                "rrea.fluid_continuation_export_enable=1",
                f"rrea.fluid_continuation_export_time_s={args.stop_time_s:.17g}",
                f"rrea.fluid_continuation_export_dir={handoff_state_dir}",
            ]
            if args.fluid_continuation_export
            else []
        ),
        *(
            [
                "rrea.debug_transport_energy_ledger=1",
                f"rrea.debug_transport_energy_ledger_step_interval={args.debug_transport_energy_ledger_step_interval}",
                f"rrea.debug_transport_energy_ledger_particle_mod={args.debug_transport_energy_ledger_particle_mod}",
            ]
            if args.debug_transport_energy_ledger
            else []
        ),
        # density_scaled_fluid_coefficients (EM/fluid review 2026-07): the
        # low-energy fluid electron mobility and attachment now scale with the
        # local air density by default (reduced STP mobility / nu2*rho +
        # nu3*rho^2 attachment).  Pass --fluid-attachment-model constant and
        # --electron-mobility-model absolute to reproduce legacy runs.
        f"rrea.electron_mobility_model={args.electron_mobility_model}",
        f"rrea.electron_reduced_mobility_stp_m2_per_vs={args.electron_reduced_mobility_stp_m2_per_vs:.17g}",
        f"rrea.fluid_attachment_model={args.fluid_attachment_model}",
        f"rrea.attachment_nu2_stp_s={args.attachment_nu2_stp_s:.17g}",
        f"rrea.attachment_nu3_stp_s={args.attachment_nu3_stp_s:.17g}",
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
        *args.extra_warpx_arg,
    ]
    run_command(command, args.output_dir, args.cpus_per_rank)
    reduced_path = args.output_dir / "rrea_reduced.csv"
    reduced_rows = read_reduced(reduced_path) if reduced_path.exists() else []
    summary = {
        "status": "completed",
        "case_id": case_id,
        "e0_peak_kv_per_m": args.e0_peak_kv_per_m,
        "stop_time_s": args.stop_time_s,
        "adaptive_handoff": args.adaptive_handoff,
        "adaptive_handoff_time_s": adaptive_handoff_time_s,
        "handoff_overshoot_m": args.handoff_overshoot_m,
        "handoff_vz_fraction_c": args.handoff_vz_fraction_c,
        "max_step": max_step,
        "dt_s": args.dt_s,
        "macro_count": args.macro_count,
        "injected_real_electrons": injected,
        "seed_time_window_s": args.seed_time_window_s,
        "video_mode": args.video_mode,
        "cloud_current_closure": args.cloud_current_closure,
        "cloud_current_closure_mode": (
            SMOOTH_CLOUD_CLOSURE_MODE if args.cloud_current_closure else "disabled"
        ),
        "injected_charge_C": injected * 1.602176634e-19,
        "source_radius_m": 42.0,
        "rough_uniform_sphere_self_field_kV_per_m": (
            injected * 1.602176634e-19
            / ((2.0 / 3.0) * math.pi * 42.0**3)
            * 42.0
            / (3.0 * 8.8541878128e-12)
            / 1000.0
        ),
        "rough_uniform_cylinder_self_field_kV_per_m": (
            injected * 1.602176634e-19
            / ((2.0 / 3.0) * math.pi * 42.0**3)
            * 42.0
            / (2.0 * 8.8541878128e-12)
            / 1000.0
        ),
        "above_threshold_region": region_to_dict(region),
        "video_frame_count": len(capture_rows),
        "early_frames": args.early_frames,
        "late_frames": args.late_frames,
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
        "electron_mobility_model": args.electron_mobility_model,
        "electron_reduced_mobility_stp_m2_per_vs": args.electron_reduced_mobility_stp_m2_per_vs,
        "fluid_attachment_model": args.fluid_attachment_model,
        "attachment_nu2_stp_s": args.attachment_nu2_stp_s,
        "attachment_nu3_stp_s": args.attachment_nu3_stp_s,
        "fluid_continuation_export": args.fluid_continuation_export,
        "fluid_continuation_handoff_dir": str(handoff_state_dir) if args.fluid_continuation_export else None,
        "fluid_continuation_export_time_s": args.stop_time_s if args.fluid_continuation_export else None,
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
    parser.add_argument("--base-input", type=Path, default=DEFAULT_BASE_INPUT)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--field-profile", type=Path, default=DEFAULT_FIELD_PROFILE)
    parser.add_argument("--density-profile", type=Path, default=DEFAULT_DENSITY_PROFILE)
    parser.add_argument("--launcher", choices=["none", "srun", "mpiexec"], default="none")
    parser.add_argument("--ranks", type=int, default=1)
    parser.add_argument("--cpus-per-rank", type=int, default=1)
    parser.add_argument(
        "--video-mode",
        choices=["tracer", "quench", "custom"],
        default="tracer",
        help=(
            "tracer uses low weight and no cloud closure; quench preserves the "
            "charge-feedback visualization path using the smooth mesh-state cloud "
            "closure; custom trusts explicit arguments."
        ),
    )
    parser.add_argument("--e0-peak-kv-per-m", type=float, default=81.0)
    parser.add_argument("--macro-count", type=int, default=10000)
    parser.add_argument("--injected-real-electrons", type=float)
    parser.add_argument("--seed-time-window-s", type=float, default=0.0)
    parser.add_argument("--cloud-current-closure", type=int, choices=[0, 1])
    parser.add_argument("--channel-radius-m", type=float, default=42.0)
    parser.add_argument("--channel-length-m", type=float, default=400.0)
    parser.add_argument("--n-cell-r", type=int, default=240)
    parser.add_argument("--n-cell-z", type=int, default=1000)
    parser.add_argument("--dt-s", type=float, default=DT_S)
    parser.add_argument("--stop-time-s", type=float, default=1.0e-4)
    parser.add_argument("--max-step", type=int)
    parser.add_argument("--diag-interval", type=int, default=1000000000)
    parser.add_argument("--video-nr", type=int, default=240)
    parser.add_argument("--video-nz", type=int, default=700)
    parser.add_argument("--video-r-min-m", type=float, default=0.0)
    parser.add_argument("--video-r-max-m", type=float, default=1200.0)
    parser.add_argument("--video-z-min-m", type=float, default=0.0)
    parser.add_argument("--video-z-max-m", type=float, default=7000.0)
    parser.add_argument("--energy-threshold-eV", type=float, default=1.0e6)
    parser.add_argument("--early-stop-s", type=float, default=1.0e-6)
    parser.add_argument("--early-frames", type=int, default=240)
    parser.add_argument("--late-frames", type=int, default=192)
    parser.add_argument(
        "--warp-capture-spec",
        help="Optional cinematic-playback control points "
        "('sim_time_us:playback_rate_us_per_s', comma-separated, same format "
        "as the renderer's --warp-spec). Adds capture frames paced so the "
        "time-warped render has real physical states wherever it dwells.",
    )
    parser.add_argument(
        "--warp-capture-fps",
        type=float,
        default=12.0,
        help="Capture-frame rate (per second of warped video) for "
        "--warp-capture-spec; 12 halves the data of the 24 fps playback while "
        "keeping interpolation gaps invisible.",
    )
    parser.add_argument("--adaptive-handoff", action="store_true")
    parser.add_argument("--handoff-overshoot-m", type=float, default=100.0)
    parser.add_argument("--handoff-vz-fraction-c", type=float, default=0.9)
    parser.add_argument("--handoff-min-s", type=float, default=1.0e-6)
    parser.add_argument("--handoff-max-s", type=float, default=5.0e-6)
    parser.add_argument(
        "--extra-warpx-arg",
        action="append",
        default=[],
        help="Additional single WarpX input override, e.g. rrea.debug_disable_transport=1.",
    )
    parser.add_argument(
        "--debug-transport-energy-ledger",
        action="store_true",
        help="Emit sparse RREA_TRANSPORT_ENERGY_LEDGER rows from the C++ transport loop.",
    )
    parser.add_argument("--debug-transport-energy-ledger-step-interval", type=int, default=1)
    parser.add_argument("--debug-transport-energy-ledger-particle-mod", type=int, default=1000)
    parser.add_argument(
        "--disable-hard-moller-secondaries",
        action="store_true",
        help=(
            "Disable discrete hard-Moller secondary spawning while restoring the "
            "hard-Moller mean loss to the continuous collision drag."
        ),
    )
    parser.add_argument("--low-energy-cutoff-eV", type=float)
    parser.add_argument("--hard-moller-secondary-threshold-eV", type=float)
    parser.add_argument(
        "--native-ion-drift",
        action="store_true",
        help="Evolve positive/negative ion drift inside the native C++/AMReX fluid update.",
    )
    parser.add_argument(
        "--ion-mobility-model",
        choices=["absolute", "reduced_stp_density_scaled"],
        default="reduced_stp_density_scaled",
    )
    parser.add_argument("--positive-ion-reduced-mobility-stp-m2-per-vs", type=float, default=1.4e-4)
    parser.add_argument("--negative-ion-reduced-mobility-stp-m2-per-vs", type=float, default=1.9e-4)
    parser.add_argument("--ion-mobility-density-ratio-floor", type=float, default=0.05)
    parser.add_argument("--ion-drift-cfl", type=float, default=0.5)
    # density_scaled_fluid_coefficients (EM/fluid review 2026-07): production
    # defaults switch the low-energy electron fluid to density-scaled
    # coefficients.  Reduced STP mobility 0.05 m2/Vs (Morrow & Lowke 1997
    # weak-field range); attachment nu3(STP) ~ 1.0e8 1/s from three-body
    # e + O2 + M with k3 ~ 2.5e-42 m6/s (O2 third body, Kossyi et al. 1992);
    # the field-dependent two-body dissociative channel is small at
    # post-screening E/N and defaults to 0 (documented approximation).
    parser.add_argument(
        "--electron-mobility-model",
        choices=["absolute", "reduced_stp_density_scaled"],
        default="reduced_stp_density_scaled",
    )
    parser.add_argument("--electron-reduced-mobility-stp-m2-per-vs", type=float, default=0.05)
    parser.add_argument(
        "--fluid-attachment-model",
        choices=["constant", "density_scaled"],
        default="density_scaled",
    )
    parser.add_argument("--attachment-nu2-stp-s", type=float, default=0.0)
    parser.add_argument("--attachment-nu3-stp-s", type=float, default=1.0e8)
    parser.add_argument(
        "--fluid-continuation-export",
        action="store_true",
        help="Also export the compact full AMReX state for the legacy Python continuation comparison.",
    )
    args = parser.parse_args()
    if args.debug_transport_energy_ledger_step_interval <= 0:
        raise SystemExit("--debug-transport-energy-ledger-step-interval must be positive")
    if args.debug_transport_energy_ledger_particle_mod <= 0:
        raise SystemExit("--debug-transport-energy-ledger-particle-mod must be positive")
    if args.injected_real_electrons is None:
        args.injected_real_electrons = (
            6.042963902381328e16 if args.video_mode == "quench" else 10000.0
        )
    if args.cloud_current_closure is None:
        args.cloud_current_closure = args.video_mode == "quench"
    else:
        args.cloud_current_closure = bool(args.cloud_current_closure)
    if args.macro_count <= 0 or args.injected_real_electrons <= 0.0:
        raise SystemExit("macro count and injected real electrons must be positive")
    if args.seed_time_window_s < 0.0:
        raise SystemExit("--seed-time-window-s must be non-negative")
    if args.video_nr <= 0 or args.video_nz <= 0:
        raise SystemExit("video grid dimensions must be positive")
    if args.video_r_max_m <= args.video_r_min_m or args.video_z_max_m <= args.video_z_min_m:
        raise SystemExit("video capture extents must have positive radial and vertical size")
    if args.stop_time_s <= args.early_stop_s or args.dt_s <= 0.0:
        if not args.adaptive_handoff:
            raise SystemExit("stop time must exceed early stop time and dt must be positive")
        if args.stop_time_s <= 0.0 or args.dt_s <= 0.0:
            raise SystemExit("stop time and dt must be positive")
    if args.early_frames <= 0 or args.late_frames <= 0:
        raise SystemExit("frame counts must be positive")
    if args.handoff_overshoot_m < 0.0:
        raise SystemExit("--handoff-overshoot-m must be non-negative")
    if args.handoff_vz_fraction_c <= 0.0 or args.handoff_vz_fraction_c > 1.0:
        raise SystemExit("--handoff-vz-fraction-c must be in (0, 1]")
    if args.handoff_min_s <= 0.0 or args.handoff_max_s < args.handoff_min_s:
        raise SystemExit("handoff clamp bounds are invalid")
    if args.positive_ion_reduced_mobility_stp_m2_per_vs <= 0.0:
        raise SystemExit("--positive-ion-reduced-mobility-stp-m2-per-vs must be positive")
    if args.negative_ion_reduced_mobility_stp_m2_per_vs <= 0.0:
        raise SystemExit("--negative-ion-reduced-mobility-stp-m2-per-vs must be positive")
    if args.ion_mobility_density_ratio_floor <= 0.0:
        raise SystemExit("--ion-mobility-density-ratio-floor must be positive")
    if args.ion_drift_cfl <= 0.0 or args.ion_drift_cfl > 1.0:
        raise SystemExit("--ion-drift-cfl must be in (0, 1]")
    return args


def main() -> None:
    summary = run_capture(parse_args())
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
