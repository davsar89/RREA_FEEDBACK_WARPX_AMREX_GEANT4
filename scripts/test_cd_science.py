"""Focused Coleman-Dwyer analytic and all-physics campaign checks."""

from __future__ import annotations

from dataclasses import replace
import math
from pathlib import Path

import pytest

from rrea_cd_report_analysis import cohort_multiplication, timestep_summary
from report_rrea_coleman_dwyer_production import (
    _is_exact_10us_output_time,
    cd_ensembles,
    measurement_interval_reference,
    signed_plane_multiplier,
    signed_plane_multipliers_by_selection,
    steady_state_slopes,
)
from rrea_cd_physics import (
    CD_ALL_PHYSICS_10US_E0_KV_PER_M,
    CD_COHORT_DIAGNOSTIC,
    cd_all_physics_cohort_name,
)
from rrea_run_support import TAPER_START_DOMAIN_FRACTION
from rrea_profiled_atmosphere import ALTITUDE_AT_Z0_M, DOMAIN_HEIGHT_M, DOMAIN_RADIUS_M
from rrea_profiled_atmosphere import (
    Profile,
    coleman_dwyer_profile_reference,
    find_lowest_above_threshold_region,
    load_density_ratio_profile,
    load_field_profile,
    load_threshold_profile,
    taper_weight,
)

ROOT = Path(__file__).resolve().parents[1]


def test_campaign_grid_stays_below_the_feedback_field() -> None:
    """The scan is strictly ascending and stays under a 120 kV/m peak imposed field."""
    grid = CD_ALL_PHYSICS_10US_E0_KV_PER_M
    assert grid and all(a < b < 120.0 for a, b in zip(grid, grid[1:]))


def test_cohort_identity_pins_seed_weight() -> None:
    assert cd_all_physics_cohort_name(0, 100_000) == "engineering"
    assert cd_all_physics_cohort_name(209, 200_000) == "confirmatory_200k"
    assert cd_all_physics_cohort_name(1, 25_000) == CD_COHORT_DIAGNOSTIC
    with pytest.raises(ValueError):
        cd_all_physics_cohort_name(200, 100_000)


def test_dt_ladder_pairs_realizations_across_rungs() -> None:
    """A dt bias common to every realization survives pairing exactly, and the
    realization-to-realization spread cancels out of its interval."""
    def rung(dt_s: float, bias: float, seed_count: int = 100_000) -> dict:
        ids = {"0": 0.92, "1": 1.0, "2": 1.08}
        return {
            "configuration": {"e0_peak_kv_per_m": 90.0, "dt_s": dt_s, "seed_count": seed_count},
            "multipliers_by_realization": {i: 11.0 * spread * bias for i, spread in ids.items()},
            "final_spatial_moments_by_realization": {
                i: {"time_s": 1e-5, "axial_rms_m": 300.0 * spread} for i, spread in ids.items()},
            "plane_crossing_spatial_moments_by_realization": {
                i: [{"plane_index": 0, "altitude_m": 11_400.0,
                     "local_runaway_rms_r_m": 45.0 * spread * bias}]
                for i, spread in ids.items()},
        }

    # A rung at another seed count is another configuration, not this ladder.
    (ladder,) = timestep_summary([
        rung(5e-9, 1.04), rung(1.25e-9, 1.0), rung(2.5e-9, 1.02), rung(5e-9, 1.0, 25_000)])
    coarse, fine = ladder["comparisons"]
    assert (coarse["coarse_dt_s"], coarse["fine_dt_s"], fine["fine_dt_s"]) == (
        5e-9, 2.5e-9, 1.25e-9)
    for name, expected in (("multiplier", 1.04 / 1.02), ("final_frame_axial_rms_m", 1.0),
                           ("plane_0_local_runaway_rms_r_m", 1.04 / 1.02)):
        entry = coarse["coarse_to_fine"][name]
        assert entry["matched_realizations"] == ["0", "1", "2"]
        assert [entry["coarse_to_fine_ratio"], *entry["student_t_95pct_ratio_ci"]] == (
            pytest.approx([expected] * 3, rel=1e-12))


def test_cohort_multiplication_against_both_cd_thresholds() -> None:
    """The headline comparison: geometric mean and Student-t interval on ln M,
    as a ratio to the reference at BOTH thresholds."""
    references = {"276": 110.0, "284": 80.0}
    spread = 0.02  # ln M = ln 100 + (-s, 0, +s): sample standard deviation s
    cohort = cohort_multiplication(
        {"0": 100.0 * math.exp(-spread), "1": 100.0, "2": 100.0 * math.exp(spread)}, references)
    half = 4.303 * spread / math.sqrt(3.0)  # t(0.975, 2 dof) * s / sqrt(n)
    interval = [100.0 * math.exp(-half), 100.0 * math.exp(half)]
    assert cohort["geometric_mean_multiplier"] == pytest.approx(100.0, rel=1e-12)
    assert cohort["multiplier_student_t_95pct_ci"] == pytest.approx(interval, rel=1e-12)
    for threshold, reference in references.items():
        entry = cohort["thresholds"][threshold]
        assert entry["ratio_point_estimate"] == pytest.approx(100.0 / reference, rel=1e-12)
        assert entry["ratio_student_t_95pct_ci"] == pytest.approx(
            [value / reference for value in interval], rel=1e-12)
    # One realization is a point estimate without an interval.
    single = cohort_multiplication({"0": 100.0}, references)
    assert single["thresholds"]["284"]["ratio_point_estimate"] == pytest.approx(1.25)
    assert all(math.isnan(value) for value in single["multiplier_student_t_95pct_ci"])
    # A cohort beyond the Student-t table is refused, never given the normal 1.96.
    with pytest.raises(ValueError, match="Student-t"):
        cohort_multiplication({str(i): 100.0 + i for i in range(11)}, references)
    # A reference without growth means the planes are not on the avalanche.
    with pytest.raises(ValueError, match="reference"):
        cohort_multiplication({"0": 100.0}, {"276": 1.0, "284": 1.0})


def _profiles():
    return load_field_profile(), load_density_ratio_profile(), load_threshold_profile()


def test_cd_grouping_uses_numerical_profiles_and_cutoffs():
    field, density, threshold = _profiles()
    moved = replace(field, path=Path("moved"), values=[2*v for v in field.values])
    changed = replace(field, values=[v*0.95 if 11600 < z < 11950 else v
                                     for z, v in zip(field.altitude_m, field.values, strict=True)])

    def case(i, profile, dt, cutoff=1000):
        return dict(configuration=dict(e0_peak_kv_per_m=90, dt_s=dt, low_energy_cutoff_eV=cutoff,
                    plane_altitudes_m=(11450, 12750)), realization_id=i, signed_multiplier=10,
                    profiles=dict(field=profile, density=density, threshold=threshold),
                    run_dir=Path("capture"), signed_multipliers_by_selection=dict.fromkeys(
                        ("all_tracked", "local_runaway", "e_ge_1mev"), 10),
                    front_speed_m_per_s=2.7e8, late_time_flux_growth={}, aggregate_process_context={},
                    final_spatial_moments=None, plane_crossing_spatial_moments=[], plane_flux=[],
                    max_abs_core_field_perturbation_fraction=0.)

    results = cd_ensembles([case(0, field, 2e-9), case(1, moved, 2e-9),
                            case(0, changed, 2e-9), case(0, field, 1e-9, 40000)])
    assert [r["realization_count"] for r in results] == [2, 1, 1]
    assert not timestep_summary(results)
    for key in ("276", "284"):
        a, b = [r["measurement_interval_reference"]["curves"][key]["predicted_multiplication"]
                for r in results[:2]]
        assert a > b > 1


def test_slope_fit_recovers_the_curve_the_plane_flux_follows() -> None:
    """Flux growing as exp(S_276) between the real profiles' planes fits slope
    1 against the 276 curve and above 1 against 284, which predicts fewer
    e-foldings for the same growth."""
    field, density, threshold = _profiles()
    profiles = {"field": field, "density": density, "threshold": threshold}
    reference = coleman_dwyer_profile_reference(
        field=field, density_ratio=density, threshold_profile=threshold,
        e0_peak_v_per_m=105.0e3)
    start = reference["interval_start_altitude_m"]
    planes = []
    for index in range(1, 200):
        altitude = start + 50.0 * index
        if altitude > reference["interval_end_altitude_m"]:
            break
        curves = measurement_interval_reference(profiles, 105.0, start, altitude)
        planes.append({"altitude_m": altitude, "net": curves["276"]["predicted_multiplication"]})
    fit = steady_state_slopes(planes, profiles, 105.0, reference)
    assert fit["fit_plane_count"] >= 5
    assert fit["slope_276"] == pytest.approx(1.0, rel=1e-9)
    assert 1.0 < fit["slope_284"] < 1.3


def test_no_avalanche_well_below_threshold() -> None:
    field, density, threshold = _profiles()
    assert coleman_dwyer_profile_reference(
        field=field, density_ratio=density, threshold_profile=threshold,
        e0_peak_v_per_m=30_000.0) is None


def test_threshold_crossings_are_solved_at_profile_knots() -> None:
    field = Profile(Path("field"), [9000.0, 9100.0], [1.0, 1.0], "field")
    threshold = Profile(Path("threshold"), [9000.0, 9050.0, 9100.0],
                        [500_000.0, 300_000.0, 500_000.0], "threshold")
    density = Profile(Path("density"), [9000.0, 9100.0], [1.0, 1.0],
                      "density")
    region = find_lowest_above_threshold_region(
        e0_peak_v_per_m=400_000.0, field=field, threshold=threshold,
        density_ratio=density, altitude_min_m=9000.0,
        altitude_max_m=9100.0)
    assert region is not None
    assert region.bottom_altitude_m == pytest.approx(9025.0)
    assert region.top_altitude_m == pytest.approx(9075.0)


def test_profile_reference_multiplication_rises_with_field() -> None:
    field, density, threshold = _profiles()
    multiplication = []
    for e0 in (90.0, 105.0, 110.0):
        result = coleman_dwyer_profile_reference(
            field=field, density_ratio=density, threshold_profile=threshold,
            e0_peak_v_per_m=e0 * 1000.0)
        assert result is not None
        multiplication.append(result["curves"]["276"]["predicted_multiplication"])
    assert 1.0 < multiplication[0] < multiplication[1] < multiplication[2], multiplication


def test_signed_plane_flux_cancels_recrossings() -> None:
    def row(write, plane, up, down):
        counts = {f"{selection}_{side}_weight": str(value)
                  for selection in ("all_tracked", "local_runaway", "e_ge_1mev")
                  for side, value in (("up", up), ("down", down))}
        return {"write_index": str(write), "time_s": str(write + 1),
                "plane_index": str(plane), "altitude_m": str(10_000 + plane * 1000),
                **counts,
                "local_runaway_up_r_weighted_m": str(30 * up),
                "local_runaway_down_r_weighted_m": str(30 * down),
                "local_runaway_up_r2_weighted_m2": str(900 * up),
                "local_runaway_down_r2_weighted_m2": str(900 * down)}
    multiplier, planes = signed_plane_multiplier([
        row(0, 0, 120, 20), row(0, 1, 70, 20),
        row(1, 0, 120, 20), row(1, 1, 330, 30)])
    assert multiplier == 3.0
    assert [plane["net"] for plane in planes] == [100.0, 300.0]
    assert signed_plane_multipliers_by_selection(planes)["e_ge_1mev"] == 3.0


def test_campaign_output_time_is_exactly_10us() -> None:
    assert _is_exact_10us_output_time(10.0e-6)
    assert not _is_exact_10us_output_time(9.9975e-6)


def _production_ambient_audit(e0_v_per_m: float) -> dict:
    from rrea_profiled_atmosphere import (
        audit_ambient_field,
        load_field_profile,
        load_threshold_profile,
    )

    return audit_ambient_field(
        field=load_field_profile(),
        threshold=load_threshold_profile(),
        e0_peak_v_per_m=e0_v_per_m,
        domain_radius_m=DOMAIN_RADIUS_M,
        taper_r_start_m=TAPER_START_DOMAIN_FRACTION * DOMAIN_RADIUS_M,
        taper_r_end_m=DOMAIN_RADIUS_M,
    )


def test_ambient_audit_production_taper_passes_with_stated_margins() -> None:
    audit = _production_ambient_audit(125.0e3)
    assert audit["passed"]
    assert audit["n_super_threshold_pockets"] == 0
    assert audit["n_super_threshold_regions"] == 1
    assert audit["n_reversed_super_threshold_cells"] == 0
    # Curl-free construction: max fringe |Er| = |f'|max * span/2 exactly
    # (phi_ref is the midrange, |f'|max = 1.875/width at the fade midpoint).
    width = (1.0 - TAPER_START_DOMAIN_FRACTION) * DOMAIN_RADIUS_M
    expected_fringe = 1.875 / width * audit["column_potential_span_v"] / 2.0
    assert audit["max_fringe_er_v_per_m"] == pytest.approx(
        expected_fringe, rel=2e-3)
    # The worst fringe-to-threshold ratio lives above the field top (phi
    # plateaus while the threshold falls), at the domain top and mid-fade.
    loc = audit["max_fringe_er_over_threshold_location"]
    assert loc["z_m"] == pytest.approx(DOMAIN_HEIGHT_M)
    assert 5000.0 < loc["r_m"] < 7000.0
    assert 0.7 < audit["max_fringe_er_over_threshold"] < 1.0
    # E/N is the threshold ratio in other units (both anchored at 1.293):
    # the production peak sits inside the directly measured three-body band.
    assert 15.0 < audit["worst_en_td"] < 25.0
    # Seed radius: where the tapered field falls through the threshold of the
    # altitude with the largest |E|/E_th (the fringe adds under 2%), to one
    # scan step; a sub-threshold column has none.
    start = TAPER_START_DOMAIN_FRACTION * DOMAIN_RADIUS_M
    edge = taper_weight(audit["runaway_radius_m"], start, DOMAIN_RADIUS_M)
    assert edge * audit["max_e_over_threshold"] == pytest.approx(1.0, abs=0.02)
    assert _production_ambient_audit(60.0e3)["runaway_radius_m"] == 0.0


@pytest.mark.parametrize("second_lobe", [1.0, -1.0])
def test_ambient_audit_rejects_a_second_runaway_region(second_lobe: float) -> None:
    # Two super-threshold bands split by a sub-threshold gap, the upper one
    # upward or reversed: a second runaway region is not the experiment.
    from rrea_profiled_atmosphere import Profile, audit_ambient_field, load_threshold_profile

    z_m = [0.0, 4000.0, 4500.0, 5500.0, 6000.0, 7000.0, 7500.0, 8500.0, 9000.0, DOMAIN_HEIGHT_M]
    shape = [0.0, 0.0, 1.0, 1.0, 0.0, 0.0, second_lobe, second_lobe, 0.0, 0.0]
    field = Profile(Path("synthetic"), [ALTITUDE_AT_Z0_M + z for z in z_m], shape, "shape")
    audit = audit_ambient_field(field=field, threshold=load_threshold_profile(),
                                e0_peak_v_per_m=125.0e3, domain_radius_m=DOMAIN_RADIUS_M,
                                nr=8, nz=160)
    assert not audit["passed"]
    assert audit["n_super_threshold_pockets"] == 0
    assert audit["n_super_threshold_regions"] == 2
    assert (audit["n_reversed_super_threshold_cells"] > 0) == (second_lobe < 0.0)


def test_ambient_audit_flags_only_taper_created_pockets_when_hot() -> None:
    audit = _production_ambient_audit(400.0e3)
    assert not audit["passed"]
    assert audit["n_super_threshold_pockets"] > 0
    for pocket in audit["pockets"]:
        # Every pocket is the taper's own fringe reaching threshold, in the
        # fade region (the gate never fires on the intended axial column).
        assert abs(pocket["er_v_per_m"]) >= pocket["threshold_v_per_m"]
        assert pocket["r_m"] > TAPER_START_DOMAIN_FRACTION * DOMAIN_RADIUS_M


def test_avalanche_integral_matches_closed_form_on_a_slab() -> None:
    # Constant |E| = E0 over the region with constant density ratio r:
    # N_lambda = (E0_kV - Eth*r) * L / 7300 exactly, M = e^N.  Pins the
    # project's one external-anchor law against its closed form, for BOTH
    # threshold conventions.
    from rrea_profiled_atmosphere import (
        AboveThresholdRegion,
        Profile,
        estimate_integrated_avalanche_lengths,
    )

    ratio = 0.25
    e0_v_per_m = 125.0e3
    z_inj, z_top = 11_000.0, 13_500.0
    field = Profile(Path("synthetic"), [0.0, 20_000.0], [1.0, 1.0], "shape")
    density = Profile(Path("synthetic"), [0.0, 20_000.0], [ratio, ratio],
                      "ratio")
    region = AboveThresholdRegion(
        bottom_altitude_m=z_inj, top_altitude_m=z_top,
        injection_altitude_m=z_inj, injection_z_m=z_inj - ALTITUDE_AT_Z0_M,
        width_m=z_top - z_inj, e0_peak_v_per_m=e0_v_per_m,
        field_at_injection_v_per_m=e0_v_per_m,
        threshold_at_injection_v_per_m=276.0e3 * ratio,
        density_ratio_at_injection=ratio,
    )
    for threshold_kv in (276.0, 284.0):
        estimate = estimate_integrated_avalanche_lengths(
            field=field, density_ratio=density, region=region,
            e0_peak_v_per_m=e0_v_per_m,
            runaway_threshold_stp_kv_per_m=threshold_kv,
        )
        expected_n = (
            (e0_v_per_m / 1000.0 - threshold_kv * ratio)
            * (z_top - z_inj) / 7300.0
        )
        assert estimate.predicted_avalanche_lengths == pytest.approx(
            expected_n, rel=1e-12)
        assert estimate.max_field_to_threshold_ratio == pytest.approx(
            (e0_v_per_m / 1000.0) / (threshold_kv * ratio), rel=1e-12)


def test_threshold_field_is_10_td() -> None:
    from rrea_profiled_atmosphere import EN_TD_PER_THRESHOLD_RATIO

    # 276 kV/m at 1.293 kg/m^3 over the Loschmidt number density: 10.27 Td.
    assert EN_TD_PER_THRESHOLD_RATIO == pytest.approx(10.272, rel=1e-3)
