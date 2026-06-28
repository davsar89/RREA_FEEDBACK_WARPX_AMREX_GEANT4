#!/usr/bin/env python3
"""Validate profiled Gourbin field/density inputs and injection-altitude logic."""

from __future__ import annotations

import json
import math
import tempfile
import csv
from argparse import Namespace
from pathlib import Path

from gourbin_profiled_atmosphere import (
    ALTITUDE_AT_Z0_M,
    DEFAULT_DENSITY_PROFILE,
    DEFAULT_FIELD_PROFILE,
    DEFAULT_PROFILE_OVERSHOOT_M,
    DEFAULT_PROFILE_PROPAGATION_SPEED_FRACTION,
    DEFAULT_RUNTIME_SAFETY_FACTOR,
    DOMAIN_HEIGHT_M,
    DT_S,
    avalanche_estimate_to_dict,
    estimate_integrated_avalanche_lengths,
    estimate_runtime_for_region,
    ensure_profiles_cover_domain,
    find_lowest_above_threshold_region,
    load_density_ratio_profile,
    load_field_profile,
    load_threshold_profile,
    profiled_minus_ez_v_per_m,
    profile_metadata,
    read_profile,
    region_to_dict,
    runtime_plan_to_dict,
    write_seed_schedule,
)
from run_gourbin_profiled_e0_six_lambda_search import (
    normalized_seed_energies,
    profiled_overrides,
    seed_energy_label,
)
from run_gourbin_profiled_quench_search import load_e0_from_summary


def expect_raises(label: str, fn) -> None:
    try:
        fn()
    except (SystemExit, ValueError):
        return
    raise SystemExit(f"{label} did not fail as expected")


def validate_input_guards() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        tmpdir = Path(tmp)
        bad_nan = tmpdir / "bad_nan.csv"
        bad_nan.write_text(
            "altitude_km_MSL,value\n9.0,1.0\n10.0,nan\n",
            encoding="utf-8",
        )
        expect_raises(
            "non-finite profile value",
            lambda: read_profile(
                bad_nan,
                altitude_column="altitude_km_MSL",
                value_column="value",
                altitude_scale=1000.0,
                value_scale=1.0,
            ),
        )

        bad_negative = tmpdir / "bad_negative.csv"
        bad_negative.write_text(
            "altitude_km_MSL,value\n9.0,1.0\n10.0,-1.0\n",
            encoding="utf-8",
        )
        expect_raises(
            "non-positive density/threshold profile value",
            lambda: read_profile(
                bad_negative,
                altitude_column="altitude_km_MSL",
                value_column="value",
                altitude_scale=1000.0,
                value_scale=1.0,
                require_positive_values=True,
            ),
        )

        expect_raises(
            "zero macro-count seed schedule",
            lambda: write_seed_schedule(
                tmpdir / "bad_seed.csv",
                case_id="bad",
                injection_z_m=0.0,
                macro_count=0,
                total_weight_real_electrons=1.0,
            ),
        )
        expect_raises(
            "negative seed time window",
            lambda: write_seed_schedule(
                tmpdir / "bad_seed_window.csv",
                case_id="bad",
                injection_z_m=0.0,
                macro_count=10,
                total_weight_real_electrons=10.0,
                seed_time_window_s=-1.0e-6,
            ),
        )
        timed_seed = tmpdir / "timed_seed.csv"
        write_seed_schedule(
            timed_seed,
            case_id="timed",
            injection_z_m=10.0,
            macro_count=4,
            total_weight_real_electrons=4.0,
            seed_time_window_s=1.0e-6,
        )
        with timed_seed.open(newline="", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle))
        times = [float(row["time_s"]) for row in rows]
        weights = [float(row["weight_real_electrons"]) for row in rows]
        if not all(0.0 < value < 1.0e-6 for value in times):
            raise SystemExit("timed seed schedule did not place events inside the requested window")
        if times != sorted(times):
            raise SystemExit("timed seed schedule times are not sorted")
        if not math.isclose(sum(weights), 4.0, rel_tol=0.0, abs_tol=1.0e-12):
            raise SystemExit("timed seed schedule does not conserve represented weight")
        if any(float(row["uz"]) <= 0.0 for row in rows):
            raise SystemExit("timed seed schedule did not preserve upward seed momentum")

        unaccepted = tmpdir / "unaccepted_summary.json"
        unaccepted.write_text(
            json.dumps(
                {
                    "status": "not_accepted",
                    "selected_e0": {"e0_peak_v_per_m": 115000.0},
                }
            ),
            encoding="utf-8",
        )
        expect_raises(
            "unaccepted calibration summary",
            lambda: load_e0_from_summary(unaccepted),
        )
        if load_e0_from_summary(unaccepted, allow_unaccepted=True) != 115000.0:
            raise SystemExit("--allow-unaccepted-calibration did not return selected E0")

        overrides = profiled_overrides(
            args=Namespace(
                field_profile=tmpdir / "field.csv",
                density_profile=tmpdir / "density.csv",
                manifest=tmpdir / "manifest.json",
                channel_radius_m=42.0,
                diag_interval=10,
                n_cell_r=4,
                n_cell_z=8,
                dt_s=2.5e-9,
                macro_count=1000,
            ),
            case_id="test",
            run_dir=tmpdir / "run",
            schedule=tmpdir / "seed.csv",
            e0_v_per_m=115000.0,
            injected_real_electrons=1234.0,
            cloud_closure=True,
            cloud_z_min_m=0.0,
            cloud_z_max_m=400.0,
            profile_active_z_min_m=10.0,
            profile_active_z_max_m=800.0,
            profile_injection_z_min_m=50.0,
            profile_injection_z_max_m=450.0,
            stop_time_s=1.0e-6,
            max_step=400,
        )
        joined = "\n".join(overrides)
        if "my_constants.injected_physical_electrons_at_final_time=1234" not in joined:
            raise SystemExit("profiled_overrides did not use explicit injected_real_electrons")
        if "my_constants.seed_macro_particle_weight=1.234" not in joined:
            raise SystemExit("profiled_overrides did not derive seed weight from explicit injection")
        if "gourbin.profile_active_z_min_m=10" not in joined:
            raise SystemExit("profiled_overrides did not emit profiled active-band diagnostics")

        seed_values = normalized_seed_energies(Namespace(seed_energy_eV=[1.0e6, 1.0e7]))
        if seed_values != [1.0e6, 1.0e7]:
            raise SystemExit("seed-energy matrix values were not preserved")
        if len([f"{e0}_{seed}" for e0 in [115.0, 125.0] for seed in seed_values]) != 4:
            raise SystemExit("two E0 values and two seed energies did not form four cases")
        if seed_energy_label(1.0e7) != "seed_10MeV":
            raise SystemExit("seed-energy labels are not review-friendly")
        expect_raises(
            "negative seed energy",
            lambda: normalized_seed_energies(Namespace(seed_energy_eV=[-1.0e6])),
        )


def main() -> None:
    validate_input_guards()

    field = load_field_profile(DEFAULT_FIELD_PROFILE)
    density = load_density_ratio_profile(DEFAULT_DENSITY_PROFILE)
    threshold = load_threshold_profile(DEFAULT_DENSITY_PROFILE)
    ensure_profiles_cover_domain(field, density, threshold)

    peak_norm = max(abs(value / field.max_abs) for value in field.values)
    if not math.isclose(peak_norm, 1.0, rel_tol=0.0, abs_tol=1.0e-12):
        raise SystemExit(f"field profile does not normalize to unit peak: {peak_norm}")

    no_region_e0 = [60e3, 70e3, 80e3]
    for e0 in no_region_e0:
        region = find_lowest_above_threshold_region(
            e0_peak_v_per_m=e0,
            field=field,
            threshold=threshold,
            density_ratio=density,
        )
        if region is not None:
            raise SystemExit(f"E0={e0} V/m unexpectedly produced an above-threshold region")

    checked_e0 = [85e3, 100e3, 110e3, 115e3, 120e3, 125e3, 160e3]
    regions = []
    last_injection_altitude = math.inf
    domain_top_altitude_m = ALTITUDE_AT_Z0_M + DOMAIN_HEIGHT_M
    for e0 in checked_e0:
        region = find_lowest_above_threshold_region(
            e0_peak_v_per_m=e0,
            field=field,
            threshold=threshold,
            density_ratio=density,
        )
        if region is None:
            raise SystemExit(f"E0={e0} V/m did not produce an above-threshold region")
        if not (ALTITUDE_AT_Z0_M <= region.injection_altitude_m <= domain_top_altitude_m):
            raise SystemExit(f"injection altitude outside domain for E0={e0}: {region}")
        if region.injection_altitude_m > last_injection_altitude + 1.0e-9:
            raise SystemExit("injection altitude should move downward or stay flat as E0 increases")
        runtime = estimate_runtime_for_region(
            region,
            dt_s=DT_S,
            runtime_safety_factor=DEFAULT_RUNTIME_SAFETY_FACTOR,
            overshoot_m=DEFAULT_PROFILE_OVERSHOOT_M,
            propagation_speed_fraction_c=DEFAULT_PROFILE_PROPAGATION_SPEED_FRACTION,
        )
        if runtime.expected_reachable_altitude_m < region.top_altitude_m:
            raise SystemExit(
                "runtime does not reach top of above-threshold region for "
                f"E0={e0}: {runtime.expected_reachable_altitude_m} < {region.top_altitude_m}"
            )
        minus_ez = profiled_minus_ez_v_per_m(field, e0, region.injection_altitude_m)
        if minus_ez <= 0.0:
            raise SystemExit(f"profile does not give upward electron acceleration at E0={e0}")
        estimate = estimate_integrated_avalanche_lengths(
            field=field,
            density_ratio=density,
            region=region,
            e0_peak_v_per_m=e0,
        )
        if e0 == 115e3 and not (5.0 <= estimate.predicted_avalanche_lengths <= 7.0):
            raise SystemExit(
                "E0=115 kV/m no longer predicts near six avalanche lengths: "
                f"{estimate.predicted_avalanche_lengths}"
            )
        if e0 == 160e3 and estimate.predicted_avalanche_lengths <= 8.5:
            raise SystemExit(
                "E0=160 kV/m should remain guarded as predicted explosive, got "
                f"{estimate.predicted_avalanche_lengths}"
            )
        last_injection_altitude = region.injection_altitude_m
        item = region_to_dict(region)
        item["runtime_plan"] = runtime_plan_to_dict(runtime)
        item["avalanche_estimate"] = avalanche_estimate_to_dict(estimate)
        item["minus_ez_at_injection_v_per_m"] = minus_ez
        item["electron_field_work_sign_for_upward_seed"] = "positive"
        regions.append(item)

    print(
        json.dumps(
            {
                "status": "passed",
                "profile_metadata": profile_metadata(field, density, threshold),
                "checked_e0_v_per_m": checked_e0,
                "no_region_e0_v_per_m": no_region_e0,
                "regions": regions,
            },
            indent=2,
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
