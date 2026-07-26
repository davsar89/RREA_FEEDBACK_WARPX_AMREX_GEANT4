#!/usr/bin/env python3
"""Offline test: the Coleman & Dwyer avalanche integral over the REALISTIC profile.

No WarpX, no certification machinery -- just: does the analytic C&D avalanche count over
the real altitude E-field/density profile behave sensibly?  Engine-vs-C&D comparisons use
the all-physics production capture path at exactly 10 us; they are not labeled pure RREA or
feedback-free.  The production path compares against both denominator variants from this
integral. Toy probe scripts are forbidden (user rule 2026-07-22).

Run: `pytest scripts/test_coleman_dwyer_profile.py` or `python scripts/test_coleman_dwyer_profile.py`.
"""

from __future__ import annotations

import csv
import math
import re
import sys
import tempfile
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

from rrea_profiled_atmosphere import (  # noqa: E402
    AboveThresholdRegion,
    DEFAULT_DENSITY_PROFILE,
    ELECTRON_REST_ENERGY_EV,
    PROFILE_ANCHOR_DENSITY_KG_M3,
    Profile,
    RREA_THRESHOLD_REFERENCE_DENSITY_KG_M3,
    ROOT,
    load_air_density_profile,
    schema6_reference_density_kg_m3,
    coleman_dwyer_profile_reference,
    conditioned_exponential_seed_energies,
    estimate_integrated_avalanche_lengths,
    find_lowest_above_threshold_region,
    audit_taper_field,
    load_density_ratio_profile,
    load_field_profile,
    load_threshold_profile,
    taper_weight_deriv,
    validate_density_scaled_threshold_profile,
    write_seed_schedule,
)

def _profiles():
    return (
        load_field_profile(),
        load_density_ratio_profile(),
        load_threshold_profile(),
    )


def test_threshold_is_anchored_at_stp_not_at_the_sounding_surface():
    # The sounding's own surface row is warm July Gulf air, 1.1885 kg/m^3.
    # Anchoring 284 kV/m there -- which the CSV's RREA_Eth_abs_kV_per_m column
    # does -- overstates the threshold by 8.8 percent and cost a factor 2.4 in
    # predicted multiplication. The campaign anchors at STP instead.
    with DEFAULT_DENSITY_PROFILE.open(newline="", encoding="utf-8") as stream:
        anchors = [
            row
            for row in csv.DictReader(stream)
            if float(row["neutral_number_density_ratio_to_sea_level"]) == 1.0
        ]
    assert len(anchors) == 1, "the density profile must have exactly one ratio=1 row"
    anchor_kg_m3 = float(anchors[0]["mass_density_g_cm3"]) * 1000.0
    assert anchor_kg_m3 == pytest.approx(PROFILE_ANCHOR_DENSITY_KG_M3, rel=1e-12)
    assert RREA_THRESHOLD_REFERENCE_DENSITY_KG_M3 > PROFILE_ANCHOR_DENSITY_KG_M3

    # At that surface row the threshold must be 284 * 1.1885/1.293, not 284.
    density = load_air_density_profile()
    threshold = load_threshold_profile()
    surface = threshold.altitude_m[0]
    assert density.interpolate(surface) == pytest.approx(anchor_kg_m3, rel=1e-12)
    assert threshold.interpolate(surface) == pytest.approx(
        284.0e3 * anchor_kg_m3 / RREA_THRESHOLD_REFERENCE_DENSITY_KG_M3, rel=1e-12
    )
    assert threshold.interpolate(surface) < 284.0e3


def test_every_density_anchor_is_distinct_and_named():
    """The check that would have caught the 2.4x Coleman-Dwyer error outright.

    Three consumers scale by air density and each needs a DIFFERENT reference.
    Conflating them cost a factor 2.4 in predicted multiplication and took a
    21-billing-hour timestep ladder plus a field-scan disagreement to notice,
    while six validators and a 33-argument certificate all reported "passed".
    Reading the three constants and asserting they are what they claim takes
    milliseconds. There is no tolerance here on purpose: these are definitions,
    not measurements.
    """
    manifest = ROOT / "rrea_transport_tables/schema6/production/manifest.json"
    if not manifest.is_file():
        pytest.skip(f"frozen schema-6 bundle not present at {manifest}")

    # 1. Transport rates: the density the frozen tables were generated at.
    table_anchor = schema6_reference_density_kg_m3(manifest)
    assert table_anchor == 1.20479

    # 2. RREA threshold: the density Dwyer quotes 218 and 284 kV/m at.
    assert RREA_THRESHOLD_REFERENCE_DENSITY_KG_M3 == 1.293

    # 3. Reduced ion mobility: Loschmidt, by the definition of "reduced".
    #    Lives in C++; read it rather than trusting the two to stay in step.
    header = (
        ROOT
        / "native_amrex_rrea/warpx_overlay/Source/Rrea/RreaWarpXCoupling.H"
    ).read_text(encoding="utf-8")
    match = re.search(
        r"kReducedMobilityReferenceDensityKgM3\s*=\s*\n?\s*amrex::Real\("
        r"([0-9.]+)\)",
        header,
    )
    assert match is not None, "the C++ mobility anchor constant went missing"
    mobility_anchor = float(match.group(1))
    assert mobility_anchor == RREA_THRESHOLD_REFERENCE_DENSITY_KG_M3

    # The sounding's own surface density is NOT a reference for anything; it is
    # a property of one July Gulf profile. Treating it as one was the bug.
    assert PROFILE_ANCHOR_DENSITY_KG_M3 not in (table_anchor, mobility_anchor)
    assert table_anchor != RREA_THRESHOLD_REFERENCE_DENSITY_KG_M3, (
        "the table and threshold anchors collapsed onto one value; that is the "
        "exact conflation this test exists to prevent"
    )


def _threshold_csv(tmp_path, eth_scale):
    rows = [
        "altitude_km_MSL,neutral_number_density_ratio_to_sea_level,"
        "mass_density_g_cm3,RREA_Eth_abs_kV_per_m"
    ]
    for altitude_km, rho_g_cm3 in ((0.0, 0.0011885119612778093), (1.0, 0.001)):
        ratio = rho_g_cm3 * 1000.0 / PROFILE_ANCHOR_DENSITY_KG_M3
        rows.append(
            f"{altitude_km},{ratio!r},{rho_g_cm3!r},{284.0 * ratio * eth_scale!r}"
        )
    tmp_path.mkdir(parents=True, exist_ok=True)
    path = tmp_path / "threshold.csv"
    path.write_text("\n".join(rows) + "\n", encoding="utf-8", newline="\n")
    return path


def test_validator_rejects_a_reanchored_legacy_threshold_column(tmp_path):
    # A CSV regenerated against a different anchor must not pass silently: the
    # campaign would then be correcting a column that no longer needs it.
    good = _threshold_csv(tmp_path / "good", 1.0)
    validate_density_scaled_threshold_profile(
        load_density_ratio_profile(good), load_threshold_profile(good)
    )
    bad = _threshold_csv(tmp_path / "bad", 1.05)
    with pytest.raises(ValueError, match="RREA_Eth_abs_kV_per_m"):
        validate_density_scaled_threshold_profile(
            load_density_ratio_profile(bad), load_threshold_profile(bad)
        )


def test_no_avalanche_well_below_threshold():
    # 30 kV/m peak never beats the local threshold anywhere -> no avalanche
    # region, through the same production reference the campaign reports use.
    field, density, threshold = _profiles()
    assert (
        coleman_dwyer_profile_reference(
            field=field,
            density_ratio=density,
            threshold_profile=threshold,
            e0_peak_v_per_m=30000.0,
        )
        is None
    )


def _synthetic_profile(values):
    return Profile(
        path=Path("synthetic.csv"),
        altitude_m=[9000.0, 9100.0],
        values=list(values),
        value_column="synthetic",
        sha256="0" * 64,
    )


def test_threshold_region_uses_exact_knot_crossings_not_a_distance_scan():
    field = Profile(
        path=Path("field.csv"),
        altitude_m=[9000.0, 9100.0],
        values=[1.0, 1.0],
        value_column="field",
        sha256="1" * 64,
    )
    threshold = Profile(
        path=Path("threshold.csv"),
        altitude_m=[9000.0, 9050.0, 9100.0],
        values=[500_000.0, 300_000.0, 500_000.0],
        value_column="threshold",
        sha256="2" * 64,
    )
    density = Profile(
        path=Path("density.csv"),
        altitude_m=[9000.0, 9100.0],
        values=[1.0, 1.0],
        value_column="density",
        sha256="3" * 64,
    )
    region = find_lowest_above_threshold_region(
        e0_peak_v_per_m=400_000.0,
        field=field,
        threshold=threshold,
        density_ratio=density,
        altitude_min_m=9000.0,
        altitude_max_m=9100.0,
    )
    assert region is not None
    assert region.bottom_altitude_m == pytest.approx(9025.0, abs=1.0e-12)
    assert region.top_altitude_m == pytest.approx(9075.0, abs=1.0e-12)
    assert region.injection_altitude_m == pytest.approx(9050.0, abs=1.0e-12)


def _synthetic_region():
    return AboveThresholdRegion(
        bottom_altitude_m=9000.0,
        top_altitude_m=9100.0,
        injection_altitude_m=9000.0,
        injection_z_m=0.0,
        width_m=100.0,
        e0_peak_v_per_m=400000.0,
        field_at_injection_v_per_m=400000.0,
        threshold_at_injection_v_per_m=284000.0,
        density_ratio_at_injection=1.0,
    )


def test_exact_constant_and_linear_profile_integrals():
    density = _synthetic_profile([1.0, 1.0])
    region = _synthetic_region()
    constant = estimate_integrated_avalanche_lengths(
        field=_synthetic_profile([1.0, 1.0]),
        density_ratio=density,
        region=region,
        e0_peak_v_per_m=400000.0,
        runaway_threshold_stp_kv_per_m=284.0,
    )
    assert math.isclose(constant.predicted_avalanche_lengths, 100.0 * 116.0 / 7300.0)
    linear = estimate_integrated_avalanche_lengths(
        field=_synthetic_profile([1.0, 0.5]),
        density_ratio=density,
        region=region,
        e0_peak_v_per_m=400000.0,
        runaway_threshold_stp_kv_per_m=284.0,
    )
    # Margin falls linearly from +116 to -84 kV/m; integrate its positive triangle.
    expected = 0.5 * (100.0 * 116.0 / 200.0) * 116.0 / 7300.0
    assert math.isclose(linear.predicted_avalanche_lengths, expected, rel_tol=1e-12)


def test_exact_integration_splits_at_independent_profile_knots_and_crossings():
    field = Profile(
        path=Path("field-knots.csv"),
        altitude_m=[9000.0, 9040.0, 9100.0],
        values=[1.0, 0.5, 0.8],
        value_column="field",
        sha256="1" * 64,
    )
    density = Profile(
        path=Path("density-knots.csv"),
        altitude_m=[9000.0, 9070.0, 9100.0],
        values=[1.0, 0.5, 1.0],
        value_column="density",
        sha256="2" * 64,
    )
    estimate = estimate_integrated_avalanche_lengths(
        field=field,
        density_ratio=density,
        region=_synthetic_region(),
        e0_peak_v_per_m=400000.0,
        runaway_threshold_stp_kv_per_m=284.0,
    )
    # Combined knots are z=0,40,70,100 m. Margins (kV/m) there are
    # 116, -20/7, 118, 36, so the first two segments each contain a crossing.
    margins = (116.0, -20.0 / 7.0, 118.0, 36.0)
    distances = (40.0, 30.0, 30.0)
    expected_area = 0.0
    for left, right, distance in zip(
        margins[:-1], margins[1:], distances, strict=True
    ):
        if left >= 0.0 and right >= 0.0:
            expected_area += 0.5 * distance * (left + right)
        else:
            positive = max(left, right)
            expected_area += 0.5 * distance * positive * positive / abs(right - left)
    assert math.isclose(
        estimate.predicted_avalanche_lengths,
        expected_area / 7300.0,
        rel_tol=1.0e-13,
    )


def test_threshold_profile_values_and_hash_are_validated_independently():
    _, density, threshold = _profiles()
    audit = validate_density_scaled_threshold_profile(density, threshold)
    assert audit["density_profile_sha256"] == density.sha256
    assert audit["threshold_profile_sha256"] == threshold.sha256
    assert audit["maximum_relative_error"] < 5.0e-13
    bad_threshold = Profile(
        path=Path("bad-threshold.csv"),
        altitude_m=list(threshold.altitude_m),
        values=list(threshold.values),
        value_column=threshold.value_column,
        sha256="f" * 64,
    )
    bad_threshold.values[len(bad_threshold.values) // 2] *= 1.001
    with pytest.raises(ValueError, match="certified"):
        validate_density_scaled_threshold_profile(density, bad_threshold)


def test_audited_current_profile_reference_values():
    field, density, threshold = _profiles()
    # Re-derived 2026-07-25 when the threshold was re-anchored from the
    # sounding's own surface density to STP. The 8.8 percent lower threshold
    # acts twice -- it widens the above-threshold interval AND raises the
    # margin inside it -- so these are well above the previous values. The
    # cross-check that they are right rather than merely different: integrating
    # the same corrected threshold over the E90 run's actual plane span gives
    # M_276 = 8.98 against a measured 8.9147.
    expected = {
        90.0: (8.229, 12.149),
        95.0: (21.561, 33.414),
        100.0: (61.615, 99.689),
        105.0: (188.847, 316.849),
        107.5: (337.729, 575.423),
        110.0: (612.760, 1060.588),
    }
    for e0, (m284, m276) in expected.items():
        reference = coleman_dwyer_profile_reference(
            field=field,
            density_ratio=density,
            threshold_profile=threshold,
            e0_peak_v_per_m=e0 * 1000.0,
        )
        assert reference is not None
        assert math.isclose(reference["curves"]["284"]["predicted_multiplication"], m284, rel_tol=1e-4)
        assert math.isclose(reference["curves"]["276"]["predicted_multiplication"], m276, rel_tol=1e-4)


def test_large_exponent_is_reported_in_log_space_without_overflow():
    estimate = estimate_integrated_avalanche_lengths(
        field=_synthetic_profile([1.0, 1.0]),
        density_ratio=_synthetic_profile([1.0, 1.0]),
        region=_synthetic_region(),
        e0_peak_v_per_m=60.0e6,
        runaway_threshold_stp_kv_per_m=284.0,
    )
    assert estimate.predicted_avalanche_lengths > 700.0
    assert estimate.predicted_multiplication is None


def test_conditioned_seed_schedule_momentum_matches_each_energy():
    energies = conditioned_exponential_seed_energies(32, realization_id=7)
    with tempfile.TemporaryDirectory(prefix="rrea_cd_seed_test_") as scratch:
        schedule = Path(scratch) / "seeds.csv"
        write_seed_schedule(
            schedule,
            case_id="cd_source_test",
            injection_z_m=100.0,
            macro_count=len(energies),
            total_weight_real_electrons=float(len(energies)),
            source_radius_m=42.0,
            kinetic_energies_eV=energies,
            fixed_axial_position=True,
        )
        with schedule.open(newline="", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle))

    assert len(rows) == len(energies)
    proper_velocities = []
    for row in rows:
        kinetic_energy_eV = float(row["kinetic_energy_eV"])
        uz = float(row["uz"])
        reconstructed_energy_eV = ELECTRON_REST_ENERGY_EV * (
            math.sqrt(1.0 + uz * uz) - 1.0
        )
        assert uz > 0.0
        assert math.isclose(
            reconstructed_energy_eV, kinetic_energy_eV, rel_tol=2.0e-12
        )
        assert float(row["weight_real_electrons"]) == 1.0
        assert float(row["z_m"]) == 100.0
        proper_velocities.append(uz)
    assert max(proper_velocities) > min(proper_velocities)



# --- A12 2-D taper field audit (review item 2026-07-21; merged from the
# former test_taper_field_audit.py, which duplicated the _profiles helper) ---


def test_wide_production_taper_audits_clean():
    field, _, threshold = _profiles()
    audit = audit_taper_field(
        field=field, threshold=threshold, e0_peak_v_per_m=85000.0,
        taper_r_start_m=2000.0, taper_r_end_m=10000.0, domain_radius_m=10000.0,
    )
    assert audit["passed"] is True
    assert audit["n_super_threshold_pockets"] == 0


def test_narrow_taper_is_flagged():
    field, _, threshold = _profiles()
    audit = audit_taper_field(
        field=field, threshold=threshold, e0_peak_v_per_m=85000.0,
        taper_r_start_m=1500.0, taper_r_end_m=2000.0, domain_radius_m=2000.0,
    )
    assert audit["passed"] is False
    assert audit["n_super_threshold_pockets"] > 0
    assert audit["max_fringe_over_e0"] > 1.0  # the ~600 kV/m corner-blob regime


def test_taper_deriv_pins_the_quintic_order():
    # 30 t^2 (1-t)^2 / width at t=0.5 gives 1.875/width; a cubic smoothstep
    # gives 1.5/width, so this failing means the taper order changed.
    assert taper_weight_deriv(300.0, 200.0, 400.0) == -1.875 / 200.0
    assert taper_weight_deriv(200.0, 200.0, 400.0) == 0.0  # closed at core edge
    assert taper_weight_deriv(400.0, 200.0, 400.0) == 0.0  # closed at wall


def test_audit_digest_identifies_config():
    field, _, threshold = _profiles()
    a = audit_taper_field(
        field=field, threshold=threshold, e0_peak_v_per_m=85000.0,
        taper_r_start_m=2000.0, taper_r_end_m=10000.0, domain_radius_m=10000.0,
    )
    b = audit_taper_field(
        field=field, threshold=threshold, e0_peak_v_per_m=85000.0,
        taper_r_start_m=2500.0, taper_r_end_m=10000.0, domain_radius_m=10000.0,
    )
    assert a["audit_digest_sha256"] != b["audit_digest_sha256"]


if __name__ == "__main__":
    import traceback

    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    failures = 0
    for test in tests:
        try:
            test()
            print(f"PASS  {test.__name__}")
        except Exception:  # noqa: BLE001
            failures += 1
            print(f"FAIL  {test.__name__}")
            traceback.print_exc()
    print(f"\n{len(tests) - failures}/{len(tests)} passed")
    sys.exit(1 if failures else 0)
