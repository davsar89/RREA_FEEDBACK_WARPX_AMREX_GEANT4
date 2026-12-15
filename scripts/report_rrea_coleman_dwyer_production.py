#!/usr/bin/env python3
"""Report 10 us all-physics signed-flux multiplication vs Coleman-Dwyer.

Post-processing ONLY (launches nothing): reads capture dirs produced by the
production driver `run_rrea_profiled_video_capture.py`. The multiplication is
formed from `rrea_cd_plane_flux.csv`: population peaks and trough-to-peak
ratios are transient diagnostics, not C&D multiplication observables.

Physics reminders:
Both reference curves are integrated over the same measured plane interval.
Neither curve is silently selected as truth.
Photon and positron physics remain enabled. A high-field excess is therefore
reported as an all-physics deviation, not diagnosed as a transport failure.

Usage (typically on OLIVIA):
  python3 scripts/report_rrea_coleman_dwyer_production.py RUN_DIR [RUN_DIR ...]
      [--output-json REPORT.json]
Each RUN_DIR is a capture dir (contains rrea_reduced.csv + command.json) or
its parent. """

from __future__ import annotations

import argparse
import csv
import dataclasses
import json
import math
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from rrea_profiled_atmosphere import (  # noqa: E402
    AboveThresholdRegion,
    Profile,
    coleman_dwyer_profile_reference,
    estimate_integrated_avalanche_lengths,
    load_density_ratio_profile,
    load_field_profile,
    threshold_from_density,
    local_profile,
    profiled_abs_field_v_per_m,
)
from rrea_cd_physics import (  # noqa: E402
    CD_ALL_PHYSICS_10US_E0_KV_PER_M,
    CD_ALL_PHYSICS_10US_LABEL,
    CD_ALL_PHYSICS_10US_SCOPE,
    CD_ALL_PHYSICS_10US_STOP_TIME_S,
    cd_all_physics_cohort_name,
    cd_transport_cutoffs,
    cd_model_settings,
)
from rrea_cd_report_analysis import cohort_multiplication, timestep_summary  # noqa: E402


# A production run reaches the requested stop by repeated floating-point
# additions of dt.  At the 10 us target this can accumulate roughly 1e-18 s of
# roundoff even though the final step is exactly the configured terminal step.
# Keep the allowance orders of magnitude below every practical campaign dt so
# an additional or missing transport step is never accepted as serialization
# noise.
CD_ALL_PHYSICS_10US_OUTPUT_TIME_TOLERANCE_S = (
    1.0e-12 * CD_ALL_PHYSICS_10US_STOP_TIME_S
)

AGGREGATE_PROCESS_CONTEXT_COLUMNS = {
    "photon": (
        "photon_interaction_count",
        "compton_interaction_count",
        "photoelectric_interaction_count",
    ),
    "pair": (
        "pair_production_count",
        "pair_nuclear_count",
        "pair_triplet_count",
    ),
    "positron": (
        "positron_bhabha_event_count",
        "positron_brems_event_count",
        "positron_annihilation_count",
        "positron_annihilation_at_rest_count",
        "positron_annihilation_in_flight_count",
    ),
    "charged_secondary": (
        "hard_moller_event_count",
        "electron_brems_photon_count",
        "photon_seeded_kinetic_electron_weight",
        "photon_seeded_low_electron_weight",
        "photon_seeded_kinetic_positron_weight",
        "photon_seeded_below_cutoff_positron_weight",
    ),
}

LOW_ENERGY_BREMSSTRAHLUNG_WARNING = (
    "The schema-6 transport model represents bremsstrahlung photons below "
    "the configuration's tracked-photon cut as continuous drag, substantially "
    "undercounting the spectrum below that cut; metrics well above it, much less."
)


def json_safe(value):
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if isinstance(value, dict):
        return {key: json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_safe(item) for item in value]
    return value


def _capture_dir(path: Path) -> Path:
    return path if (path / "rrea_reduced.csv").exists() else path / "capture"


def _csv_rows(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        rows = list(reader)
    return list(reader.fieldnames or []), rows


def _command_value(command: list[str], key: str) -> str | None:
    prefix = key + "="
    values = [token[len(prefix) :] for token in command if token.startswith(prefix)]
    if len(values) > 1:
        raise SystemExit(f"command contains duplicate {key} overrides")
    return values[0] if values else None


def _flux_at_time(
    series: list[tuple[float, float]],
    target_s: float,
) -> float:
    if not series:
        return math.nan
    time_s, flux = min(series, key=lambda item: abs(item[0] - target_s))
    tolerance = max(1.0e-12, 64.0 * math.ulp(target_s))
    return flux if abs(time_s - target_s) <= tolerance else math.nan


def _is_exact_10us_output_time(value: object) -> bool:
    """Allow accumulated floating-point time noise around the 10 us target."""

    try:
        observed = float(value)
    except (TypeError, ValueError):
        return False
    return (
        math.isfinite(observed)
        and abs(observed - CD_ALL_PHYSICS_10US_STOP_TIME_S)
        <= CD_ALL_PHYSICS_10US_OUTPUT_TIME_TOLERANCE_S
    )


def all_physics_8_9_10us_flux_summary(
    series: list[tuple[float, float]],
) -> dict:
    """Return descriptive late-window growth; this is deliberately not a gate."""

    fluxes = {
        label: _flux_at_time(series, time_s)
        for label, time_s in (
            ("8us", 8.0e-6),
            ("9us", 9.0e-6),
            ("10us", 10.0e-6),
        )
    }

    def fractional_change(first: float, second: float) -> float:
        return (
            (second - first) / first
            if math.isfinite(first) and math.isfinite(second) and first != 0.0
            else math.nan
        )

    return {
        "signed_e_ge_1mev_downstream_flux": fluxes,
        "fractional_growth_8us_to_9us": fractional_change(fluxes["8us"], fluxes["9us"]),
        "fractional_growth_9us_to_10us": fractional_change(fluxes["9us"], fluxes["10us"]),
        "downstream_primary_flux_positive_before_10us": any(
            time_s < CD_ALL_PHYSICS_10US_STOP_TIME_S and flux > 0.0 for time_s, flux in series
        ),
        "all_requested_times_present": all(math.isfinite(value) for value in fluxes.values()),
    }


def _aggregate_process_context(final_row: dict[str, str]) -> dict:
    context = {}
    for group, columns in AGGREGATE_PROCESS_CONTEXT_COLUMNS.items():
        values = {}
        for column in columns:
            if column not in final_row:
                raise ValueError(f"missing required reduced-CSV column {column!r}")
            try:
                value = float(final_row[column])
            except (TypeError, ValueError) as exc:
                raise ValueError(
                    f"required reduced-CSV column {column!r} is not numeric"
                ) from exc
            if not math.isfinite(value) or value < 0.0:
                raise ValueError(
                    f"required reduced-CSV column {column!r} must be finite and nonnegative"
                )
            values[column] = value
        context[group] = values
    return {
        "groups": context,
        "causal_interpretation_permitted": False,
        "note": "aggregate counters are non-causal context, not a feedback coefficient",
    }


def _finished_attempt_command(cap: Path) -> Path | None:
    """Command record of the newest launch attempt, or None unless it exited 0.

    Load-bearing: parse_case reads this record, in preference to a
    command.json left behind by an earlier attempt.
    """
    try:
        attempts = sorted(
            (cap / "command_attempts").glob("attempt_*.json"),
            key=lambda path: int(path.stem.split("_")[-1]),
        )
        exit_payload = json.loads((cap / "command_exit.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    finished = (
        bool(attempts)
        and exit_payload.get("returncode") == 0
        and not (cap / "command_in_progress.json").exists()
    )
    return attempts[-1] if finished else None


def _final_spatial_moments(cap: Path) -> dict[str, float] | None:
    path = cap / "rrea_video" / "particle_moments.csv"
    if not path.is_file():
        return None
    _, rows = _csv_rows(path)
    required = {"write_index", "time_s", "mean_z_m", "rms_z_m", "rms_r_m"}
    if not rows or not required.issubset(rows[0]):
        return None
    latest = max(rows, key=lambda row: (float(row["time_s"]), int(row["write_index"])))
    latest_time_s = float(latest["time_s"])
    if not _is_exact_10us_output_time(latest_time_s):
        return None
    result = {
        "time_s": latest_time_s,
        "axial_centroid_m": float(latest["mean_z_m"]),
        "axial_rms_m": float(latest["rms_z_m"]),
        "radial_rms_m": float(latest["rms_r_m"]),
    }
    return result if all(math.isfinite(value) for value in result.values()) else None


def profiles_for_case(summary: dict, metadata: dict) -> dict:
    """Use recorded knots. Older captures retain paths only."""
    info = summary["profiles"]
    field, density = (Path(info[f"{name}_profile_path"]) for name in ("field", "density"))
    if "cd_profiles" in metadata:
        f, d = metadata["cd_profiles"]
        field = Profile(field, *f, "minus_Ez_V_per_m")
        density = Profile(density, *d, "density_ratio")
    else:
        field = load_field_profile(local_profile(field))
        density = load_density_ratio_profile(local_profile(density))
    return {"field": field, "density": density, "threshold": threshold_from_density(density)}


def cd_ensembles(cases: list[dict]) -> list[dict]:
    """Assign one report-local index per numerical atmosphere for groups AND dt ladders."""
    shapes, grouped = {}, {}
    for case in cases:
        profiles = case["profiles"]
        field, density = profiles["field"], profiles["density"]
        peak = field.max_abs
        shape = (tuple(field.altitude_m), tuple(round(v / peak, 12) for v in field.values),
                 tuple(density.altitude_m), tuple(density.values))
        config = case["configuration"]
        config["profile_index"] = shapes.setdefault(shape, len(shapes))
        grouped.setdefault(tuple(sorted(config.items())), []).append(case)
    return [summarize_group(group, group[0]["profiles"]) for group in grouped.values()]


def parse_case(run_dir: Path) -> dict | None:
    """Read one realization; the single owner of the report's input validation.

    A run whose latest attempt has not exited cleanly is skipped with a line on
    stderr (None).  Malformed, non-finite or out-of-scope data, including a
    stop other than the 10 us window, raises.
    """
    cap = _capture_dir(run_dir)
    summary_path = cap / "profiled_video_capture_summary.json"
    command_path = _finished_attempt_command(cap)
    if command_path is None or not summary_path.exists():
        print(f"[skip] run has not cleanly finished: {cap}", file=sys.stderr)
        return None
    attempt = json.loads(command_path.read_text())
    command = attempt["command"]
    e0_text = _command_value(command, "rrea.profile_e0_peak_v_per_m")
    dt_text = _command_value(command, "warpx.const_dt")
    if e0_text is None or dt_text is None:
        raise SystemExit(f"{command_path} lacks E0/dt tokens")
    e0_kv = float(e0_text) / 1.0e3
    summary = json.loads(summary_path.read_text())
    if not any(
        math.isclose(e0_kv, field, rel_tol=0.0, abs_tol=1.0e-12)
        for field in CD_ALL_PHYSICS_10US_E0_KV_PER_M
    ):
        raise SystemExit(f"{cap}: E0={e0_kv:g} kV/m is outside {CD_ALL_PHYSICS_10US_SCOPE}")
    if summary.get("seed_source_model") != "coleman_dwyer_7p2mev":
        raise SystemExit(
            f"{cap}: {CD_ALL_PHYSICS_10US_SCOPE} requires seed_source_model='coleman_dwyer_7p2mev'"
        )
    if summary.get("cd_mixed_physics"):
        print(f"[skip] mixed physics in retained C&D history: {cap}", file=sys.stderr)
        return None
    cutoffs = summary.get("cd_cutoffs")
    if cutoffs is None:
        table = Path(summary["interaction_table_config"])
        if not table.is_file() and "rrea_transport_tables" in table.parts:
            table = Path(__file__).resolve().parents[1].joinpath(
                *table.parts[table.parts.index("rrea_transport_tables"):])
        low = _command_value(command, "rrea.low_energy_cutoff_eV")
        cutoffs = cd_transport_cutoffs(table, float(low) if low is not None else None)
    realization = summary.get("seed_realization_id")
    if not isinstance(realization, int) or realization < 0:
        raise SystemExit(f"{cap}: invalid seed_realization_id {realization!r}")

    _, reduced_rows = _csv_rows(cap / "rrea_reduced.csv")
    try:
        final_reduced_row = max(
            reduced_rows,
            key=lambda row: (float(row["time_s"]), int(float(row["step"]))),
        )
        aggregate_process_context = _aggregate_process_context(final_reduced_row)
    except (KeyError, TypeError, ValueError) as exc:
        raise SystemExit(f"{cap}/rrea_reduced.csv: invalid final row: {exc}") from exc
    plane_path = cap / "rrea_cd_plane_flux.csv"
    reduction = _plane_flux_reduction(plane_path, len(summary.get("cd_plane_z_m") or []))
    for label, time_s in (
        ("reduced CSV", final_reduced_row["time_s"]),
        ("plane flux", reduction["final_rows"][0]["time_s"]),
    ):
        if not _is_exact_10us_output_time(time_s):
            raise SystemExit(
                f"{cap}: {label} ends at {time_s} s, not the "
                f"{CD_ALL_PHYSICS_10US_STOP_TIME_S:g} s observation window"
            )
    multiplier, planes = signed_plane_multiplier(reduction["final_rows"])
    if not math.isfinite(multiplier):
        raise SystemExit(f"{plane_path}: no positive signed >=1 MeV flux on both end planes")

    # One ensemble is one configuration; a dt ladder is the ensembles that
    # differ only in dt_s.  Only physical and statistical dimensions belong
    # here.  Job shape (rank count, threads, box size) is deliberately absent:
    # it changes which rank owns a macroparticle, not the physics, and a run
    # continued on the other machine of the OLIVIA/laptop handoff must still
    # group with its ensemble.  The plane altitudes are the engine's own.
    configuration = {
        "e0_peak_kv_per_m": round(e0_kv, 9),
        "dt_s": float(dt_text),
        "domain_radius_m": summary.get("domain_radius_m"),
        "domain_height_m": summary.get("domain_height_m"),
        "n_cell_r": summary.get("n_cell_r"),
        "n_cell_z": summary.get("n_cell_z"),
        "stop_time_s": summary.get("stop_time_s"),
        "realization_cohort": cd_all_physics_cohort_name(
            realization, int(summary.get("macro_count"))
        ),
        "seed_count": summary.get("macro_count"),
        **cutoffs,
        "population_target_electron_macros": summary["population_target_electron_macros"],
        **cd_model_settings(command),
        "injected_real_electrons": summary.get("injected_real_electrons"),
        "source_radius_m": summary.get("source_radius_m"),
        "seed_design": summary.get("cd_seed_design"),
        "seed_permutation": summary.get("cd_seed_permutation"),
        "plane_altitudes_m": tuple(plane["altitude_m"] for plane in planes),
        "cd_plane_output_interval_s": summary.get("cd_plane_output_interval_s"),
        "field_taper_r_start_m": summary.get("field_taper_r_start_m"),
        "field_taper_r_end_m": summary.get("field_taper_r_end_m"),
    }
    return {
        "run_dir": cap,
        "profiles": profiles_for_case(summary, attempt["metadata"]),
        "configuration": configuration,
        "realization_id": realization,
        "signed_multiplier": multiplier,
        "signed_multipliers_by_selection": signed_plane_multipliers_by_selection(planes),
        "plane_flux": planes,
        "plane_crossing_spatial_moments": [
            {
                key: plane[key]
                for key in (
                    "plane_index",
                    "altitude_m",
                    "local_runaway_mean_r_m",
                    "local_runaway_rms_r_m",
                )
            }
            for plane in planes
            if "local_runaway_rms_r_m" in plane
        ],
        "front_speed_m_per_s": measured_front_speed_m_per_s(
            reduction["final_rows"], reduction["plane_series"]
        ),
        "late_time_flux_growth": all_physics_8_9_10us_flux_summary(
            reduction["downstream_series"]
        ),
        "max_abs_core_field_perturbation_fraction": reduction[
            "max_abs_core_field_perturbation_fraction"
        ],
        "aggregate_process_context": aggregate_process_context,
        "final_spatial_moments": _final_spatial_moments(cap),
    }


def _plane_flux_reduction(path: Path, plane_count: int) -> dict[str, object]:
    """Reduce a production plane file to its final block and compact time series."""
    if not path.is_file():
        raise SystemExit(f"{path}: missing; the multiplication is formed from the plane fluxes")
    _, rows = _csv_rows(path)
    if not rows or not plane_count or len(rows) % plane_count:
        raise SystemExit(f"{path}: {len(rows)} rows is not whole {plane_count}-plane blocks")
    downstream_series: list[tuple[float, float]] = []
    plane_series: dict[int, list[tuple[float, float]]] = {}
    for index, row in enumerate(rows):
        point = (
            float(row["time_s"]),
            float(row["e_ge_1mev_up_weight"]) - float(row["e_ge_1mev_down_weight"]),
        )
        plane_series.setdefault(int(row["plane_index"]), []).append(point)
        if index % plane_count == plane_count - 1:
            downstream_series.append(point)
    return {
        "final_rows": rows[-plane_count:],
        "downstream_series": downstream_series,
        "plane_series": plane_series,
        "max_abs_core_field_perturbation_fraction": max(
            float(row["core_field_perturbation_fraction"]) for row in rows
        ),
    }


def measured_front_speed_m_per_s(
    final_rows: list[dict[str, str]],
    plane_series: dict[int, list[tuple[float, float]]],
) -> float:
    """Median-arrival Theil-Sen speed through interior diagnostic planes."""
    arrivals: list[tuple[float, float]] = []
    for row in sorted(final_rows, key=lambda item: int(item["plane_index"])):
        plane = int(row["plane_index"])
        final_flux = (
            float(row["e_ge_1mev_up_weight"])
            - float(row["e_ge_1mev_down_weight"])
        )
        if not (final_flux > 0.0):
            continue
        target = 0.5 * final_flux
        arrival = next(
            (time_s for time_s, flux in plane_series.get(plane, []) if flux >= target),
            None,
        )
        if arrival is not None:
            arrivals.append((arrival, float(row["altitude_m"])))
    if len(arrivals) > 4:
        arrivals = arrivals[2:-2]
    slopes = [
        (z1 - z0) / (t1 - t0)
        for i, (t0, z0) in enumerate(arrivals)
        for t1, z1 in arrivals[i + 1:]
        if t1 > t0
    ]
    return statistics.median(slopes) if slopes else math.nan


def signed_plane_multiplier(rows: list[dict[str, str]]) -> tuple[float, list[dict[str, float]]]:
    """Endpoint multiplication from one complete final cumulative write."""
    if not rows:
        return math.nan, []
    final_write = max(int(row["write_index"]) for row in rows)
    latest = {
        int(row["plane_index"]): row for row in rows if int(row["write_index"]) == final_write
    }
    planes = []
    for plane_index, row in latest.items():
        net_by_selection = {
            selection: float(row[f"{selection}_up_weight"])
            - float(row[f"{selection}_down_weight"])
            for selection in ("all_tracked", "local_runaway", "e_ge_1mev")
        }
        # The primary count is a FIXED energy window: above 1 MeV the avalanche
        # spectrum is field-independent, so the counted fraction is the same on
        # every plane and the ratio is the avalanche growth. The local-runaway
        # window moves with the field along the profile and biases it.
        net = net_by_selection["e_ge_1mev"]
        net_r = float(row["local_runaway_up_r_weighted_m"]) - float(
            row["local_runaway_down_r_weighted_m"]
        )
        net_r2 = float(row["local_runaway_up_r2_weighted_m2"]) - float(
            row["local_runaway_down_r2_weighted_m2"]
        )
        plane = {
            "plane_index": plane_index,
            "altitude_m": float(row["altitude_m"]),
            "net": net,
            "net_all_tracked": net_by_selection["all_tracked"],
            "net_local_runaway": net_by_selection["local_runaway"],
            "net_e_ge_1mev": net_by_selection["e_ge_1mev"],
        }
        local_net = net_by_selection["local_runaway"]
        if local_net > 0.0 and net_r >= 0.0 and net_r2 >= 0.0:
            plane["local_runaway_mean_r_m"] = net_r / local_net
            plane["local_runaway_rms_r_m"] = math.sqrt(net_r2 / local_net)
        planes.append(plane)
    planes.sort(key=lambda item: item["altitude_m"])
    if len(planes) < 2 or planes[0]["net"] <= 0.0 or planes[-1]["net"] <= 0.0:
        return math.nan, planes
    return planes[-1]["net"] / planes[0]["net"], planes


def signed_plane_multipliers_by_selection(
    planes: list[dict[str, float]],
) -> dict[str, float]:
    if len(planes) < 2:
        return {
            "all_tracked": math.nan,
            "local_runaway": math.nan,
            "e_ge_1mev": math.nan,
        }
    result = {}
    for selection, key in (
        ("all_tracked", "net_all_tracked"),
        ("local_runaway", "net_local_runaway"),
        ("e_ge_1mev", "net_e_ge_1mev"),
    ):
        upstream = float(planes[0][key])
        downstream = float(planes[-1][key])
        result[selection] = (
            downstream / upstream if upstream > 0.0 and downstream > 0.0 else math.nan
        )
    return result


def steady_state_slopes(
    planes: list[dict[str, float]], profiles: dict, e0_kv: float, reference: dict
) -> dict[str, float | int]:
    region_data = reference["above_threshold_region"]
    base = AboveThresholdRegion(**region_data)
    candidates = []
    for plane in planes:
        altitude = plane["altitude_m"]
        if not (base.injection_altitude_m <= altitude <= base.top_altitude_m):
            continue
        partial = dataclasses.replace(
            base, top_altitude_m=altitude, width_m=altitude - base.bottom_altitude_m
        )
        s_values = {
            threshold: estimate_integrated_avalanche_lengths(
                field=profiles["field"],
                density_ratio=profiles["density"],
                region=partial,
                e0_peak_v_per_m=e0_kv * 1e3,
                runaway_threshold_stp_kv_per_m=float(threshold),
            ).predicted_avalanche_lengths
            for threshold in (276, 284)
        }
        if s_values[284] >= 2.5:
            candidates.append((s_values, float(plane["net"])))
    fit_span_284 = (
        max(point[0][284] for point in candidates)
        - min(point[0][284] for point in candidates)
        if len(candidates) >= 2
        else 0.0
    )
    all_candidate_flux_positive = all(
        math.isfinite(net_flux) and net_flux > 0.0 for _, net_flux in candidates
    )
    fit_eligible = (
        len(candidates) >= 5
        and fit_span_284 >= 1.0
        and all_candidate_flux_positive
    )
    result: dict[str, float | int] = {
        "fit_plane_count": len(candidates),
        "fit_efold_span_284": fit_span_284,
        "all_candidate_fit_plane_flux_positive": all_candidate_flux_positive,
        "actual_fit_interval_eligible": fit_eligible,
    }
    if not fit_eligible:
        return result
    for threshold in (276, 284):
        xs = [point[0][threshold] for point in candidates]
        ys = [math.log(point[1]) for point in candidates]
        x_mean = statistics.fmean(xs)
        y_mean = statistics.fmean(ys)
        denominator = sum((x - x_mean) ** 2 for x in xs)
        if denominator > 0.0:
            result[f"slope_{threshold}"] = (
                sum((x - x_mean) * (y - y_mean) for x, y in zip(xs, ys, strict=False)) / denominator
            )
    return result


def measurement_interval_reference(
    profiles: dict, e0_kv: float, start_altitude_m: float, end_altitude_m: float
) -> dict[str, dict[str, float | None]]:
    density = profiles["density"]
    field = profiles["field"]
    region = AboveThresholdRegion(
        bottom_altitude_m=start_altitude_m,
        top_altitude_m=end_altitude_m,
        injection_altitude_m=start_altitude_m,
        injection_z_m=math.nan,  # unused by the integral; the origin is the capture's
        width_m=end_altitude_m - start_altitude_m,
        e0_peak_v_per_m=e0_kv * 1e3,
        field_at_injection_v_per_m=profiled_abs_field_v_per_m(field, e0_kv * 1e3, start_altitude_m),
        threshold_at_injection_v_per_m=284000.0 * density.interpolate(start_altitude_m),
        density_ratio_at_injection=density.interpolate(start_altitude_m),
    )
    curves = {}
    for threshold in (276, 284):
        estimate = estimate_integrated_avalanche_lengths(
            field=field,
            density_ratio=density,
            region=region,
            e0_peak_v_per_m=e0_kv * 1e3,
            runaway_threshold_stp_kv_per_m=float(threshold),
        )
        curves[str(threshold)] = {
            "predicted_avalanche_lengths": estimate.predicted_avalanche_lengths,
            "predicted_multiplication": estimate.predicted_multiplication,
        }
    return curves


def summarize_group(cases: list[dict], profiles: dict) -> dict:
    """Statistics of one ensemble: the realizations sharing one configuration."""
    configuration = cases[0]["configuration"]
    by_id = {str(case["realization_id"]): case for case in cases}
    if len(by_id) != len(cases):
        raise SystemExit("duplicate seed_realization_id in one C&D ensemble")
    e0 = configuration["e0_peak_kv_per_m"]
    reference = coleman_dwyer_profile_reference(
        field=profiles["field"],
        density_ratio=profiles["density"],
        threshold_profile=profiles["threshold"],
        e0_peak_v_per_m=e0 * 1e3,
    )
    if reference is None:
        raise SystemExit(f"E0={e0:g} kV/m has no above-threshold region to compare on")
    # A measured flux ratio is compared with the same integral taken between
    # the planes it was measured on, never extrapolated to the analytic ends.
    start, end = configuration["plane_altitudes_m"][0], configuration["plane_altitudes_m"][-1]
    curves = measurement_interval_reference(profiles, e0, start, end)
    multipliers = {key: case["signed_multiplier"] for key, case in by_id.items()}
    median = statistics.median(multipliers.values())
    q1, _, q3 = (
        statistics.quantiles(multipliers.values(), n=4, method="inclusive")
        if len(multipliers) >= 2
        else (median, median, median)
    )
    selections = {}
    for selection in ("all_tracked", "local_runaway", "e_ge_1mev"):
        values = {
            key: case["signed_multipliers_by_selection"][selection]
            for key, case in by_id.items()
            if case["signed_multipliers_by_selection"][selection] > 0.0
        }
        selections[selection] = {
            "multipliers_by_realization": values,
            "geometric_mean_multiplier": (
                math.exp(statistics.fmean(math.log(value) for value in values.values()))
                if values
                else math.nan
            ),
        }
    front_speeds = {
        key: case["front_speed_m_per_s"]
        for key, case in by_id.items()
        if case["front_speed_m_per_s"] > 0.0
    }
    return {
        "configuration": configuration,
        "profile_sources": {name: str(p.path) for name, p in profiles.items()},
        "output_case_ids_by_realization": {
            key: case["run_dir"].parent.name for key, case in by_id.items()
        },
        "realization_count": len(cases),
        "multipliers_by_realization": multipliers,
        **cohort_multiplication(
            multipliers,
            {
                threshold: float(curve["predicted_multiplication"])
                for threshold, curve in curves.items()
            },
        ),
        "median_multiplier": median,
        "multiplier_iqr": [q1, q3],
        "signed_flux_multipliers_by_selection": selections,
        "front_speed_m_per_s_by_realization": front_speeds,
        "median_front_speed_m_per_s": (
            statistics.median(front_speeds.values()) if front_speeds else math.nan
        ),
        # Late-window flux growth is reported, never used to drop a
        # realization: persistent growth can be genuine feedback.
        **{
            f"{name}_by_realization": {
                key: case[name] for key, case in by_id.items() if case[name] is not None
            }
            for name in (
                "late_time_flux_growth",
                "aggregate_process_context",
                "final_spatial_moments",
                "plane_crossing_spatial_moments",
            )
        },
        "slope_fits_by_realization": {
            key: steady_state_slopes(case["plane_flux"], profiles, e0, reference)
            for key, case in by_id.items()
        },
        "analytic_reference": reference,
        "measurement_interval_reference": {
            "start_altitude_m": start,
            "end_altitude_m": end,
            "curves": curves,
        },
        "max_abs_core_field_perturbation_fraction": max(
            case["max_abs_core_field_perturbation_fraction"] for case in cases
        ),
    }


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("run_dirs", nargs="+", type=Path)
    p.add_argument("--output-json", type=Path)
    args = p.parse_args()

    parsed_cases = [parse_case(path) for path in args.run_dirs]
    cases = sorted(
        (case for case in parsed_cases if case is not None),
        key=lambda case: (
            case["configuration"]["e0_peak_kv_per_m"],
            case["configuration"]["dt_s"],
            case["realization_id"],
        ),
    )
    if not cases:
        raise SystemExit("no cases")
    results = cd_ensembles(cases)
    payload = {
        "campaign_scope": CD_ALL_PHYSICS_10US_SCOPE,
        "observation_label": CD_ALL_PHYSICS_10US_LABEL,
        "observation_stop_time_s": CD_ALL_PHYSICS_10US_STOP_TIME_S,
        "physics_mode": "all_schema6_production_physics_enabled",
        "observable": "time_integrated_signed_electron_plane_flux_above_1MeV",
        "profile_multiplier_deviation": results,
        "incomplete_input_count": len(parsed_cases) - len(cases),
        "timestep_convergence": timestep_summary(results),
        "warnings": [
            (
                "All schema-6 production physics is enabled. This is not a "
                "pure-RREA or feedback-free measurement."
            ),
            (
                "A high-field positive C&D deviation may be physical early "
                "photon/positron-mediated feedback; it is not automatically a code failure."
            ),
            LOW_ENERGY_BREMSSTRAHLUNG_WARNING,
        ],
    }
    encoded = json.dumps(json_safe(payload), indent=2, sort_keys=True, allow_nan=False)
    print(encoded)
    if args.output_json is not None:
        args.output_json.parent.mkdir(parents=True, exist_ok=True)
        args.output_json.write_text(encoded + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
