#!/usr/bin/env python3
"""Offline test for the fluid-closure anchor check.

Guards three things that are easy to break silently: the REFERENCE constants
(a citation edited without re-reading the paper), the corrected 2024-source
arithmetic (flux velocity and attachment FREQUENCY, not bare eta/N^2), and
the claim that the primary verdict does not rest on drift velocity at all.

Run: `pytest scripts/test_fluid_closure_anchors.py` or
     `python scripts/test_fluid_closure_anchors.py`.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

import verify_fluid_closure_anchors as anchors  # noqa: E402


def test_reference_constants_match_their_citations():
    """REFERENCE values are trusted, so an edit must be deliberate.

    Chanin/Phelps/Biondi Phys. Rev. 128, 219 (1962) and de Urquijo et al.
    J. Phys. D 57, 125205 (2024) Tables 2 and 5, dry air.
    """
    assert anchors.CPB_K3_THERMAL_300K_CM6_S == pytest.approx(2.8e-30)
    assert anchors.CPB_K3_PEAK_CM6_S == pytest.approx(5.0e-30)
    assert anchors.CPB_K3_PEAK_MEAN_ENERGY_EV == pytest.approx(0.09)
    rows = {td: (w, eta) for td, w, eta in anchors.DE_URQUIJO_DRY_AIR}
    assert rows[3.0] == (pytest.approx(10.9), pytest.approx(50.30))
    assert rows[10.0] == (pytest.approx(20.1), pytest.approx(10.3))
    assert rows[18.0] == (pytest.approx(30.2), pytest.approx(5.79))
    assert rows[30.0] == (pytest.approx(43.7), pytest.approx(3.54))
    e_over_n = [td for td, _, _ in anchors.DE_URQUIJO_DRY_AIR]
    assert e_over_n == sorted(e_over_n), "table must be ordered in E/N"


def test_attribution_is_corrected_and_stays_corrected():
    """The 2024 swarm paper is de Urquijo et al., not 'Dujko et al.'.

    Verified against the publisher record for DOI 10.1088/1361-6463/ad164a
    (2026-08-16 external review).  This documentation gate fails if the old
    attribution reappears anywhere in the checker.
    """
    source = Path(anchors.__file__).read_text(encoding="utf-8")
    for line in source.splitlines():
        if "Dujko" in line:
            assert "misattribut" in line, (
                "'Dujko' may appear only in the historical misattribution "
                f"note, never as a citation: {line!r}")
    assert "de Urquijo" in source
    assert "10.1088/1361-6463/ad164a" in source


def test_flux_velocity_is_measured_down_to_3_td():
    """The corrected premise: measured dry-air FLUX W_F covers 3-30 Td.

    The pre-correction claim that no measured drift velocity reaches below
    36 Td was wrong for this source; the whole 3-18 Td operating band is
    inside the measured table.  W_F must rise monotonically with E/N.
    """
    e_over_n = [td for td, _, _ in anchors.DE_URQUIJO_DRY_AIR]
    assert min(e_over_n) == pytest.approx(3.0)
    assert max(e_over_n) == pytest.approx(30.0)
    w_values = [w for _, w, _ in anchors.DE_URQUIJO_DRY_AIR]
    assert w_values == sorted(w_values), "W_F must rise with E/N"


def test_raw_low_field_attachment_scatter_is_preserved():
    """The printed 3.3-4.5 Td eta/N^2 nodes are nonmonotonic; keep them so.

    Smoothing them silently would change the closure (guide: a fit needs its
    own model identifier).  Above ~7 Td the printed values fall monotonically.
    """
    eta = dict(anchors.de_urquijo_eta_rows())
    assert eta[3.3] > eta[3.0], "documented raw scatter must survive"
    assert eta[4.5] > eta[4.0], "documented raw scatter must survive"
    tail = [value for td, value in anchors.de_urquijo_eta_rows() if td >= 7.0]
    assert tail == sorted(tail, reverse=True)


def test_10_td_reproduces_current_anchor():
    """Line G's gate: the shipped pair IS the de Urquijo 10 Td dry-air row.

    Not '10-18 Td band': in flux terms mobility falls 18% across that band,
    and the shipped constant matches only the 10 Td row.  The derived row
    itself is pinned so a unit slip in the conversion cannot hide.
    """
    k0, _, nu3 = anchors.derived_coefficients(10.0, 20.1, 10.3)
    assert k0 == pytest.approx(0.07481, rel=3.0e-4)
    assert nu3 == pytest.approx(1.4945e7, rel=3.0e-4)
    code = anchors.code_constants()
    assert 0.95 <= code["mu_e_reduced_stp"] / k0 <= 1.05
    assert 0.95 <= code["nu3_stp_s"] / nu3 <= 1.05


def test_attachment_frequency_is_not_eta_over_n2_alone():
    """The corrected magnitude: frequency = W_F * eta/N^2 * N^2.

    The old 'up to ~9x attachment at low field' compared the COEFFICIENT
    eta/N^2.  Because W_F falls toward low E/N, the temporal FREQUENCY ratio
    is much smaller.  Both numbers are pinned so the distinction survives.
    """
    _, _, nu3_3 = anchors.derived_coefficients(3.0, 10.9, 50.30)
    _, _, nu3_10 = anchors.derived_coefficients(10.0, 20.1, 10.30)
    coefficient_ratio = 50.30 / 10.30
    frequency_ratio = nu3_3 / nu3_10
    assert coefficient_ratio > 4.8
    assert frequency_ratio == pytest.approx(2.648, rel=2.0e-3)
    assert frequency_ratio < coefficient_ratio


def test_dimensional_chain_is_explicit():
    """Guide 9.5: every conversion constant is named and the chain re-derives.

    W_F [1e5 cm/s] and eta/N^2 [1e-39 cm^5] -> k3 [cm^6/s] -> nu3_ref [1/s]
    via N0^2 [cm^-6]; K0 [m^2/V/s] via E/N [V m^2] and N0 [m^-3].
    """
    k0, k3, nu3 = anchors.derived_coefficients(3.0, 10.9, 50.30)
    w_cm_s = 10.9 * 1.0e5
    assert k3 == pytest.approx(w_cm_s * 50.30e-39)
    assert nu3 == pytest.approx(k3 * anchors.LOSCHMIDT_CM3**2)
    assert k0 == pytest.approx(
        (w_cm_s * 1.0e-2)
        / (3.0 * anchors.TOWNSEND_V_M2 * anchors.LOSCHMIDT_M3))
    assert nu3 == pytest.approx(3.958e7, rel=3.0e-4)


def test_shipped_constants_come_from_config_not_this_file():
    """The check must read the single source, or it cannot detect a change.

    The forbidden strings are derived from what is CURRENTLY shipped rather
    than pinned to one era's values: the first version of this test hardcoded
    the pre-re-anchor pair, so it would have gone on guarding numbers the repo
    no longer ships while the new ones could be transcribed freely.
    """
    code = anchors.code_constants()
    assert code["nu3_stp_s"] > 0.0
    assert code["mu_e_reduced_stp"] > 0.0
    assert code["e0_v_per_m"] > 0.0
    source = Path(anchors.__file__).read_text(encoding="utf-8")
    for value in (code["nu3_stp_s"], code["mu_e_reduced_stp"]):
        for text in (repr(value), f"{value:g}", f"{value:.17g}"):
            assert text not in source, (
                f"shipped value {text} is transcribed into the checker; it "
                "must be read from config/rrea_defaults.json")


def test_nu3_is_no_longer_anchored_at_the_thermal_value():
    """Line A, inverted by the Tier-0 re-anchor.

    Before: the shipped constant reproduced CPB's thermal k3, which was the
    defect.  Now it must NOT -- if this starts passing as 'thermal' again,
    the zero-field constant has come back.
    """
    code = anchors.code_constants()
    k3 = code["nu3_stp_s"] / (0.21 * anchors.LOSCHMIDT_CM3) ** 2
    assert k3 / anchors.CPB_K3_THERMAL_300K_CM6_S < 0.5


def test_thermally_anchored_nu3_stays_refuted_drift_velocity_free():
    """Line C(i) is a permanent statement, not a claim about what we ship.

    It is evaluated against the THERMAL anchor implied by CPB, so correcting
    the shipped value cannot quietly make it vacuous.  A thermally anchored
    constant nu3 demands a w at 10-30 Td exceeding the 100 Td value, which
    contradicts monotonicity whatever the true w is.
    """
    nu3_thermal = (anchors.CPB_K3_THERMAL_300K_CM6_S
                   * (0.21 * anchors.LOSCHMIDT_CM3) ** 2)
    required = anchors.required_drift_velocity_m_s(nu3_thermal)
    impossible = [
        td for td, _, w in required
        if td < 100.0 and w > anchors.W_AIR_AT_100TD_M_S
    ]
    assert impossible, "a thermal nu3 must still demand an impossible w"
    assert min(impossible) <= 18.0, "must be refuted inside the operating band"


def test_dwyer_cummer_still_corroborates_the_shipped_nu3():
    """Independent of de Urquijo: D&C's central tau must stay within ~2x."""
    code = anchors.code_constants()
    nu3_dc = ((1.0 / anchors.DC_TAU_ATTACHMENT_S)
              / anchors.DC_QUOTED_AT_DENSITY_RATIO ** 2)
    assert 0.5 < code["nu3_stp_s"] / nu3_dc < 2.0


def test_korolov_reference_table_matches_the_paper():
    """Line F's REFERENCE: Korolov/Vass/Donko 2016 Table A1, synthetic air.

    Measured, so an edit must mean someone re-read the table.  W rises with
    E/N up to 510.5 Td; above that the printed data genuinely scatter
    (528.6 Td reads lower than 510.5 Td), so monotonicity is asserted only
    where the paper is monotonic.
    """
    table = dict(anchors.KOROLOV_W_SYNTHETIC_AIR_293K)
    assert table[36.01] == pytest.approx(5.40)
    assert table[94.89] == pytest.approx(11.0)
    assert table[107.6] == pytest.approx(12.3)
    e_over_n = [td for td, _ in anchors.KOROLOV_W_SYNTHETIC_AIR_293K]
    assert e_over_n == sorted(e_over_n), "table must be ordered in E/N"
    low = [w for td, w in anchors.KOROLOV_W_SYNTHETIC_AIR_293K if td <= 510.5]
    assert low == sorted(low), "W must rise with E/N over the monotonic band"


def test_drift_velocity_inputs_are_measured_not_assumed():
    """Phase 1b retired the check's last unsourced input.

    w(100 Td) must be an interpolation strictly INSIDE the measured Korolov
    table, not an assumption and not an extrapolation.
    """
    lo, hi = anchors.KOROLOV_MEASURED_RANGE_TD
    assert lo < 100.0 < hi, "100 Td must sit inside the measured range"
    assert not anchors.is_extrapolated(100.0)
    table = dict(anchors.KOROLOV_W_SYNTHETIC_AIR_293K)
    # Bracketed by its two neighbouring MEASURED points.
    assert (table[94.89] * anchors.KOROLOV_W_UNIT_M_S
            < anchors.W_AIR_AT_100TD_M_S
            < table[107.6] * anchors.KOROLOV_W_UNIT_M_S)
    # A sublinear rise is what the refutation leans on.
    assert 0.5 < anchors.W_SUBLINEAR_EXPONENT < 1.0


def test_operating_band_is_outside_korolov_but_inside_de_urquijo():
    """The band is an extrapolation for KOROLOV only; the flux data reach it.

    `is_extrapolated` deliberately keeps meaning 'outside the Korolov bulk
    table' so Line C's caveats stay honest, while the de Urquijo flux
    interpolators must return real values across the whole operating band.
    """
    for e_over_n_td in (3.0, 10.0, 14.0, 18.0):
        assert anchors.is_extrapolated(e_over_n_td)
        assert anchors.de_urquijo_k0(e_over_n_td) is not None
        assert anchors.de_urquijo_nu3_ref(e_over_n_td) is not None
    assert anchors.de_urquijo_k0(2.9) is None, "no silent extrapolation"
    assert anchors.de_urquijo_k0(30.1) is None, "no silent extrapolation"


def test_mobility_anchor_is_inverted_inside_measured_data():
    """Line F: the superseded mu_e is located without extrapolating.

    This is the whole point of Phase 1b -- the previous ~53 Td claim came
    from a Morrow-&-Lowke-derived fit, the same lineage as the estimate it
    was meant to test.  The inversion must land between two measured points.
    """
    code = anchors.code_constants()
    anchor_td, bracketed = anchors.invert_reduced_mobility_td(
        anchors.HISTORICAL_MU_E_M2_PER_VS)
    assert bracketed, "the anchor must be bracketed by measured points"
    assert not anchors.is_extrapolated(anchor_td)
    assert 40.0 < anchor_td < 60.0, f"expected ~49 Td, got {anchor_td}"
    # And it must sit well above where this run actually operates.
    _, _, peak_td = anchors.reduced_field_td(12.2e3, code["e0_v_per_m"])
    assert anchor_td > 2.0 * peak_td
    # The superseded value must not be what we ship any more.
    assert code["mu_e_reduced_stp"] != anchors.HISTORICAL_MU_E_M2_PER_VS


def test_the_three_datasets_disagree_below_125_td_and_agree_above():
    """The single-dataset answer was too confident; keep that visible.

    Korolov measures BULK W; the older sets do not state a type.  They agree
    within ~10% above 125 Td and diverge to ~30% below it, which is where
    three-body attachment is strong.  If that pattern ever disappears, the
    bulk-vs-flux reading of the spread needs revisiting.
    """
    kor = anchors.korolov_pairs_m_s()
    for probe_td in (50.0, 75.0):
        w_k = anchors.interp_pairs(kor, probe_td)
        w_r = anchors.interp_pairs(anchors.roznerski_pairs_m_s(), probe_td)
        assert w_r / w_k > 1.15, "older sets should sit well above bulk W here"
    for probe_td in (150.0, 200.0):
        w_k = anchors.interp_pairs(kor, probe_td)
        w_r = anchors.interp_pairs(anchors.roznerski_pairs_m_s(), probe_td)
        assert 0.9 < w_r / w_k < 1.1, "sets must converge above 125 Td"


def test_anchor_spans_the_datasets_and_all_exceed_the_operating_point():
    """No dataset may put the anchor anywhere near 17.9 Td -- that is robust."""
    code = anchors.code_constants()
    _, _, peak_td = anchors.reduced_field_td(12.2e3, code["e0_v_per_m"])
    found = [
        anchors.invert_any(pairs, anchors.HISTORICAL_MU_E_M2_PER_VS)
        for pairs in (anchors.korolov_pairs_m_s(),
                      anchors.roznerski_pairs_m_s(),
                      anchors.dutton_w_pairs_m_s())
    ]
    assert all(td > 2.0 * peak_td for td in found), (
        f"every dataset must place the anchor >2x the operating point: {found}")
    assert max(found) / min(found) > 1.5, (
        "the datasets really do disagree by ~2x; do not quietly collapse them")


def test_dutton_operating_band_rows_are_flagged_theoretical():
    """Dutton's TOF air column is Heylen THEORY across 10-25 Td.

    Losing that flag would turn a theoretical curve into a 'measurement' in
    exactly the band the re-anchor was derived over.
    """
    in_band = [(td, w, kind) for td, w, kind in anchors.DUTTON_W_AIR
               if 10.0 <= td <= 25.0]
    assert in_band, "expected rows inside the operating band"
    assert all(kind == "T" for _, _, kind in in_band)
    first_experimental = min(td for td, _, kind in anchors.DUTTON_W_AIR
                             if kind == "E")
    assert first_experimental == pytest.approx(26.42)


def test_peak_mobility_derivation_basis_vs_measured_flux():
    """Line F's payload after the attribution correction.

    The Tier-0 re-anchor was derived from Dutton's two columns, which still
    bracket the shipped value at the 17.9 Td peak (0.95-1.05x) -- that is the
    derivation record.  The de Urquijo MEASURED FLUX mobility there is lower
    (~0.82x shipped): the honest residual the field-dependent table closure
    exists to resolve, and one this test keeps visible.
    """
    code = anchors.code_constants()
    _, _, peak_td = anchors.reduced_field_td(12.2e3, code["e0_v_per_m"])
    for pairs in (anchors.dutton_w_pairs_m_s(), anchors.dutton_wm_pairs_m_s()):
        w_band = anchors.interp_pairs(pairs, peak_td)
        assert w_band is not None, "dataset must actually reach the band"
        mu_band = w_band / (peak_td * anchors.TOWNSEND_V_M2 * anchors.LOSCHMIDT_M3)
        shipped_ratio = mu_band / code["mu_e_reduced_stp"]
        historical_ratio = mu_band / anchors.HISTORICAL_MU_E_M2_PER_VS
        assert 0.95 < shipped_ratio < 1.05, shipped_ratio
        assert 1.3 < historical_ratio < 1.8, historical_ratio
    flux_ratio = anchors.de_urquijo_k0(peak_td) / code["mu_e_reduced_stp"]
    assert 0.78 < flux_ratio < 0.88, flux_ratio


def test_superseded_mobility_was_too_low_at_the_operating_point():
    """Line F direction: mu RISES as E/N falls, so the old pair was too low.

    Checked at the LOWEST MEASURED Korolov point AND at the measured flux
    rows inside the band; the direction never rested on an extrapolation.
    """
    lowest_measured_td = anchors.KOROLOV_MEASURED_RANGE_TD[0]
    mu_lowest = anchors.reduced_mobility_stp_at(lowest_measured_td)
    assert mu_lowest > anchors.HISTORICAL_MU_E_M2_PER_VS, (
        "measured mu at the lowest measured E/N already exceeded the "
        "superseded value, so that value understated mu at 3-18 Td")
    for td in (3.0, 10.0, 18.0):
        assert anchors.de_urquijo_k0(td) > anchors.HISTORICAL_MU_E_M2_PER_VS


def test_operating_point_is_below_the_two_body_takeover():
    """Line E: nu2 = 0 stays defensible only while E/N is under the takeover."""
    code = anchors.code_constants()
    _, _, td = anchors.reduced_field_td(12.2e3, code["e0_v_per_m"])
    assert 10.0 < td < anchors.DE_URQUIJO_TWO_BODY_TAKEOVER_TD[0]
    assert code["nu2_stp_s"] == 0.0


def test_check_runs_clean():
    assert anchors.main() == 0


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__, "-q"]))
