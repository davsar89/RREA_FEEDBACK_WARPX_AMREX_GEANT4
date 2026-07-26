"""Pure ensemble statistics for the single production C&D report path.

There is intentionally no CLI and no file parsing here.  The production
report validates artifacts, then calls these compact grouping/statistics
helpers so exact-contract comparison rules are defined once.
"""

from __future__ import annotations

import copy
import math
import statistics
from typing import Any

from rrea_file_integrity import canonical_json_sha256 as _canonical_sha256
from rrea_cd_contract import (
    CD_ALL_PHYSICS_10US_DT_ANCHOR_E0_KV_PER_M,
    CD_ALL_PHYSICS_10US_GEOMETRY_E0_KV_PER_M,
    CD_ALL_PHYSICS_CONFIRM_100K_IDS,
    CD_ALL_PHYSICS_CONFIRM_200K_IDS,
    CD_ALL_PHYSICS_ENGINEERING_IDS,
    CD_COHORT_CONFIRMATORY_100K,
    CD_COHORT_CONFIRMATORY_200K,
    CD_COHORT_ENGINEERING,
    CD_ESCALATED_SEED_COUNT,
    CD_INITIAL_SEED_COUNT,
    CD_NARROW_GEOMETRY,
    CD_PRODUCTION_TAPER_GEOMETRY,
    CD_WIDE_GEOMETRY,
    cd_seed_design,
)


T95 = {
    2: 12.706,
    3: 4.303,
    4: 3.182,
    5: 2.776,
    6: 2.571,
    7: 2.447,
    8: 2.365,
    9: 2.306,
    10: 2.262,
}

NARROW_RADIUS_M, NARROW_N_CELL_R, _, _ = CD_NARROW_GEOMETRY
WIDE_RADIUS_M, WIDE_N_CELL_R, _, _ = CD_WIDE_GEOMETRY
(
    TAPER_RADIUS_M,
    TAPER_N_CELL_R,
    TAPER_START_M,
    TAPER_END_M,
) = CD_PRODUCTION_TAPER_GEOMETRY

# Every cross-ensemble grouping begins with this one contract.  Individual
# comparisons explicitly omit only the coordinate they vary.
CONTRACT_FIELDS = (
    "e0_peak_kv_per_m",
    "dt_s",
    "domain_radius_m",
    "domain_height_m",
    "n_cell_r",
    "n_cell_z",
    "stop_time_s",
    "seed_count",
    "seed_design",
    "seed_escalation_reason",
    "seed_permutation",
    "source_radius_m",
    "cd_plane_z_m",
    "manifest_sha256",
    "base_input_sha256",
    "warpx_executable_sha256",
    "runner_source_set_sha256",
    "canonical_sbatch_sha256",
    "field_profile_sha256",
    "density_profile_sha256",
    "threshold_profile_sha256",
    "field_taper_r_start_m",
    "field_taper_r_end_m",
    "ranks",
    "cpus_per_rank",
    "max_grid_size",
    "population_policy",
    "strict_population_ceilings",
    "run_contract_sha256",
    "transfer_contract_sha256",
    "source_schedule_sha256_by_realization",
)

# A cross-ensemble comparison is transferable only when every source ensemble
# carries the complete local eligibility contract emitted by summarize_group.
# Listing the gates here makes missing fields fail closed, including for an old
# report that predates actual-time and latest-attempt checks.
REQUIRED_LOCAL_ELIGIBILITY_GATES = (
    "source_contract",
    "complete_source_injection",
    "realization_cohort_complete",
    "deterministic_strict_ceilings_exact",
    "latest_attempt_clean_and_authenticated",
    "no_population_resampling",
    "no_strict_ceiling_activity",
    "all_schema6_physics_enabled",
    "exact_10us_observation_window",
    "core_field_perturbation_below_1pct",
    "multiplication_ci_half_width_at_most_3pct",
    "positive_downstream_signed_flux",
    "positive_final_net_flux_on_all_fitted_planes",
    "actual_reduced_time_reaches_configured_stop",
    "actual_plane_time_reaches_configured_stop",
    "actual_video_time_reaches_configured_stop",
    "max_step_can_reach_configured_stop",
    "primary_transit_complete_by_10us",
    "all_primary_ci_half_widths_at_most_3pct",
)

# Timestep and geometry gates use paired realization-level ratios.  Their
# engineering cohort is intentionally only three runs, so an imprecise
# *absolute* endpoint estimate must not veto an otherwise precise paired
# comparison.  The absolute 3% gates remain mandatory for the definitive
# per-E0 report.
REQUIRED_COMPARISON_ELIGIBILITY_GATES = tuple(
    gate
    for gate in REQUIRED_LOCAL_ELIGIBILITY_GATES
    if gate
    not in {
        "multiplication_ci_half_width_at_most_3pct",
        "all_primary_ci_half_widths_at_most_3pct",
    }
)

def _freeze(value: Any) -> Any:
    if isinstance(value, dict):
        return tuple(sorted((key, _freeze(item)) for key, item in value.items()))
    if isinstance(value, (list, tuple)):
        return tuple(_freeze(item) for item in value)
    return value


def _contract_key(result: dict, *excluded: str) -> tuple[tuple[str, Any], ...]:
    omit = set(excluded)
    return tuple(
        (field, _freeze(result.get(field))) for field in CONTRACT_FIELDS if field not in omit
    )


def _student_t_mean_ci(values: list[float]) -> tuple[float, tuple[float, float]]:
    """Mean and realization-level 95% CI; one value is inconclusive."""
    if not values:
        return math.nan, (math.nan, math.nan)
    mean = statistics.fmean(values)
    if len(values) < 2:
        return mean, (math.nan, math.nan)
    half = T95.get(len(values), 1.96) * statistics.stdev(values) / math.sqrt(len(values))
    return mean, (mean - half, mean + half)


def _paired_ratio(
    numerator: dict[str, float], denominator: dict[str, float]
) -> tuple[list[str], float, tuple[float, float]]:
    numerator_ids = set(numerator)
    denominator_ids = set(denominator)
    if numerator_ids != denominator_ids:
        return [], math.nan, (math.nan, math.nan)
    common = sorted(numerator_ids, key=int)
    logs = [math.log(numerator[key] / denominator[key]) for key in common]
    mean_log, log_ci = _student_t_mean_ci(logs)
    ratio = math.exp(mean_log) if math.isfinite(mean_log) else math.nan
    ratio_ci = tuple(math.exp(value) if math.isfinite(value) else math.nan for value in log_ci)
    return common, ratio, ratio_ci


def _pairing_audit(first: dict[str, float], second: dict[str, float]) -> dict:
    first_ids = set(first)
    second_ids = set(second)
    matched = sorted(first_ids & second_ids, key=int)
    return {
        "exact_realization_id_match": first_ids == second_ids,
        "matched_realizations": matched,
        "first_only_realizations": sorted(first_ids - second_ids, key=int),
        "second_only_realizations": sorted(second_ids - first_ids, key=int),
        "minimum_three_realizations": len(matched) >= 3,
    }


def _valid_sha256(value: object) -> bool:
    return (
        isinstance(value, str)
        and len(value) == 64
        and all(character in "0123456789abcdef" for character in value)
    )


def _source_eligibility_attestation(result: dict) -> dict:
    """Bind engineering-comparison eligibility to one ensemble hash."""
    raw = result.get("eligibility")
    structural_reasons: set[str] = set()
    if not isinstance(raw, dict):
        raw = {}
        structural_reasons.add("MISSING_SOURCE_ELIGIBILITY")

    if not isinstance(raw.get("reason_codes"), list) or not all(
        isinstance(reason, str) for reason in raw.get("reason_codes", [])
    ):
        structural_reasons.add("MALFORMED_SOURCE_ELIGIBILITY_REASON_CODES")

    gate_status = {gate: raw.get(gate) is True for gate in REQUIRED_COMPARISON_ELIGIBILITY_GATES}
    for gate, passed in gate_status.items():
        if not passed:
            structural_reasons.add(f"SOURCE_GATE_{gate.upper()}_NOT_PASSED")

    comparison_pass = all(gate_status.values())

    source_hash = result.get("ensemble_sha256")
    source_hash_valid = _valid_sha256(source_hash)
    if not source_hash_valid:
        structural_reasons.add("MISSING_OR_INVALID_SOURCE_ENSEMBLE_SHA256")

    reasons = sorted(structural_reasons)
    body = {
        "format": "rrea_cd_source_eligibility_attestation_v1",
        "source_ensemble_sha256": source_hash if source_hash_valid else None,
        "declared_all_required_local_gates_pass": comparison_pass,
        "required_gate_status": gate_status,
        "reason_codes": reasons,
        "eligible_for_transfer": (
            source_hash_valid and comparison_pass and all(gate_status.values()) and not reasons
        ),
    }
    return {**body, "eligibility_sha256": _canonical_sha256(body)}


def _valid_source_eligibility_attestation(
    attestation: object, expected_source_sha256: object
) -> bool:
    if not isinstance(attestation, dict):
        return False
    if attestation.get("format") != "rrea_cd_source_eligibility_attestation_v1":
        return False
    digest = attestation.get("eligibility_sha256")
    body = {key: value for key, value in attestation.items() if key != "eligibility_sha256"}
    if not _valid_sha256(digest) or digest != _canonical_sha256(body):
        return False
    gate_status = attestation.get("required_gate_status")
    return (
        _valid_sha256(expected_source_sha256)
        and attestation.get("source_ensemble_sha256") == expected_source_sha256
        and attestation.get("eligible_for_transfer") is True
        and attestation.get("declared_all_required_local_gates_pass") is True
        and isinstance(gate_status, dict)
        and set(gate_status) == set(REQUIRED_COMPARISON_ELIGIBILITY_GATES)
        and all(gate_status.get(gate) is True for gate in REQUIRED_COMPARISON_ELIGIBILITY_GATES)
        and attestation.get("reason_codes") == []
    )


def _comparison_source_evidence(sources: dict[str, dict]) -> dict:
    source_hashes = {label: result.get("ensemble_sha256") for label, result in sources.items()}
    attestations = {
        label: _source_eligibility_attestation(result) for label, result in sources.items()
    }
    all_eligible = all(
        _valid_source_eligibility_attestation(attestations[label], source_hashes[label])
        for label in sources
    )
    reasons = sorted(
        {
            f"{label.upper()}::{reason}"
            for label, attestation in attestations.items()
            for reason in attestation.get("reason_codes", [])
        }
    )
    return {
        "source_ensemble_sha256": source_hashes,
        "source_eligibility": attestations,
        "source_eligibility_sha256": {
            label: attestation["eligibility_sha256"] for label, attestation in attestations.items()
        },
        "all_source_ensembles_locally_eligible": all_eligible,
        "source_eligibility_reason_codes": reasons,
    }


def _comparison_sources_are_eligible(comparison: dict) -> bool:
    hashes = comparison.get("source_ensemble_sha256")
    attestations = comparison.get("source_eligibility")
    attestation_hashes = comparison.get("source_eligibility_sha256")
    if (
        comparison.get("all_source_ensembles_locally_eligible") is not True
        or not isinstance(hashes, dict)
        or not isinstance(attestations, dict)
        or not isinstance(attestation_hashes, dict)
        or not hashes
        or set(hashes) != set(attestations)
        or set(hashes) != set(attestation_hashes)
    ):
        return False
    return all(
        _valid_source_eligibility_attestation(attestations[label], hashes[label])
        and attestation_hashes[label] == attestations[label].get("eligibility_sha256")
        for label in hashes
    )


def _certificate_source_eligibility_fields(comparisons: list[dict]) -> dict:
    evidence = [
        {
            "source_ensemble_sha256": comparison.get("source_ensemble_sha256"),
            "source_eligibility": comparison.get("source_eligibility"),
            "source_eligibility_sha256": comparison.get("source_eligibility_sha256"),
            "all_source_ensembles_locally_eligible": comparison.get(
                "all_source_ensembles_locally_eligible"
            ),
        }
        for comparison in comparisons
    ]
    evidence_body = {
        "format": "rrea_cd_certificate_source_eligibility_v1",
        "comparisons": evidence,
    }
    return {
        "all_source_ensembles_locally_eligible": (
            bool(comparisons)
            and all(_comparison_sources_are_eligible(comparison) for comparison in comparisons)
        ),
        "source_eligibility_evidence": evidence_body,
        "source_eligibility_evidence_sha256": _canonical_sha256(evidence_body),
    }


def certificate_sources_are_eligible(certificate: dict) -> bool:
    evidence = certificate.get("source_eligibility_evidence")
    digest = certificate.get("source_eligibility_evidence_sha256")
    if (
        certificate.get("all_source_ensembles_locally_eligible") is not True
        or not isinstance(evidence, dict)
        or evidence.get("format") != "rrea_cd_certificate_source_eligibility_v1"
        or not _valid_sha256(digest)
        or digest != _canonical_sha256(evidence)
    ):
        return False
    comparisons = evidence.get("comparisons")
    return (
        isinstance(comparisons, list)
        and bool(comparisons)
        and all(
            isinstance(comparison, dict) and _comparison_sources_are_eligible(comparison)
            for comparison in comparisons
        )
    )


def authenticated_certificate(format_name: str, payload: dict) -> dict:
    body = {"format": format_name, **payload}
    return {**body, "certificate_sha256": _canonical_sha256(body)}


def verify_authenticated_certificate(certificate: dict, format_name: str) -> None:
    if certificate.get("format") != format_name:
        raise ValueError(
            f"certificate format is {certificate.get('format')!r}; expected {format_name!r}"
        )
    digest = certificate.get("certificate_sha256")
    body = {key: value for key, value in certificate.items() if key != "certificate_sha256"}
    if not isinstance(digest, str) or digest != _canonical_sha256(body):
        raise ValueError("certificate_sha256 does not authenticate the certificate payload")


def all_physics_threshold_deviation(
    *,
    multiplier: float,
    multiplier_ci: tuple[float, float],
    reference_multiplier: float,
    threshold_kv_per_m: int,
    tolerance: float,
    realization_count: int,
    required_realizations: int = 10,
) -> dict[str, Any]:
    """Describe, rather than pass/fail, one all-physics C&D comparison.

    The C&D expression is a reference for avalanche multiplication.  With all
    schema-6 physics active, a high-field excess can be a real early feedback
    contribution.  The labels therefore say *consistent* or *deviates* and
    never imply that a high deviation is a software failure.
    """

    if threshold_kv_per_m not in (276, 284):
        raise ValueError("C&D threshold must be 276 or 284 kV/m")
    if (
        not math.isfinite(reference_multiplier)
        or reference_multiplier <= 0.0
        or not 0.0 < tolerance < 1.0
    ):
        raise ValueError("invalid C&D reference multiplier or tolerance")

    ratio = multiplier / reference_multiplier if math.isfinite(multiplier) else math.nan
    ratio_ci = tuple(
        value / reference_multiplier if math.isfinite(value) else math.nan
        for value in multiplier_ci
    )
    suffix = str(threshold_kv_per_m)
    if realization_count != required_realizations or not all(
        math.isfinite(value) for value in ratio_ci
    ):
        label = f"CD_INCONCLUSIVE_{suffix}"
        reason = (
            "CONFIRMATORY_REALIZATION_COUNT_NOT_EXACT"
            if realization_count != required_realizations
            else "NONFINITE_CONFIDENCE_INTERVAL"
        )
    else:
        low, high = ratio_ci
        band_low, band_high = 1.0 - tolerance, 1.0 + tolerance
        if low >= band_low and high <= band_high:
            label = f"CD_CONSISTENT_{suffix}"
            reason = None
        elif low > band_high:
            label = f"CD_DEVIATES_HIGH_{suffix}"
            reason = None
        elif high < band_low:
            label = f"CD_DEVIATES_LOW_{suffix}"
            reason = None
        else:
            label = f"CD_INCONCLUSIVE_{suffix}"
            reason = "CONFIDENCE_INTERVAL_CROSSES_CONSISTENCY_BOUNDARY"
    return {
        "reference_multiplier": reference_multiplier,
        "ratio_point_estimate": ratio,
        "ratio_student_t_95pct_ci": list(ratio_ci),
        "percent_deviation": 100.0 * (ratio - 1.0) if math.isfinite(ratio) else math.nan,
        "percent_deviation_student_t_95pct_ci": [
            100.0 * (value - 1.0) if math.isfinite(value) else math.nan for value in ratio_ci
        ],
        "classification": label,
        "reason": reason,
    }


def combined_all_physics_deviation(classifications: list[str]) -> str:
    """Combine the explicitly visible 276/284 descriptive classifications."""

    if len(classifications) != 2:
        raise ValueError("both 276 and 284 C&D classifications are required")
    consistent = sum(value.startswith("CD_CONSISTENT_") for value in classifications)
    deviates = sum(value.startswith("CD_DEVIATES_") for value in classifications)
    if consistent == 2:
        return "CONSISTENT_BOTH"
    if consistent == 1:
        return "CONSISTENT_EITHER"
    if deviates == 2:
        return "DEVIATES_BOTH"
    return "INCONCLUSIVE"


def classify_all_physics_realization_cohort(
    realization_ids: list[int],
    seed_count: int,
) -> dict[str, Any]:
    """Validate the fixed engineering or confirmatory realization cohort."""

    ids = sorted(realization_ids)
    if len(ids) != len(set(ids)):
        raise ValueError("duplicate realization id")
    allowed = {
        CD_COHORT_ENGINEERING: (
            list(CD_ALL_PHYSICS_ENGINEERING_IDS),
            CD_INITIAL_SEED_COUNT,
            False,
        ),
        CD_COHORT_CONFIRMATORY_100K: (
            list(CD_ALL_PHYSICS_CONFIRM_100K_IDS),
            CD_INITIAL_SEED_COUNT,
            True,
        ),
        CD_COHORT_CONFIRMATORY_200K: (
            list(CD_ALL_PHYSICS_CONFIRM_200K_IDS),
            CD_ESCALATED_SEED_COUNT,
            True,
        ),
    }
    candidates = [
        (name, expected_ids, expected_seed_count, definitive)
        for name, (expected_ids, expected_seed_count, definitive) in allowed.items()
        if set(ids).issubset(expected_ids) and seed_count == expected_seed_count
    ]
    if len(candidates) != 1:
        return {
            "name": "invalid",
            "complete": False,
            "definitive": False,
            "realization_ids": ids,
            "reason": "REALIZATIONS_DO_NOT_MATCH_ONE_FIXED_COHORT",
        }
    name, expected_ids, _, definitive = candidates[0]
    complete = ids == expected_ids
    return {
        "name": name,
        "complete": complete,
        "definitive": definitive and complete,
        "realization_ids": ids,
        "expected_realization_ids": expected_ids,
        "reason": None if complete else "FIXED_COHORT_INCOMPLETE",
    }


def radial_boundary_summary(results: list[dict]) -> list[dict]:
    points: dict[tuple, dict[float, dict]] = {}
    for result in results:
        radius, n_cell_r = result.get("domain_radius_m"), result.get("n_cell_r")
        if radius is None or not n_cell_r or "multipliers_by_realization" not in result:
            continue
        resolution = float(radius) / float(n_cell_r)
        key = _contract_key(result, "domain_radius_m", "n_cell_r") + (
            ("radial_resolution_m", resolution),
        )
        domains = points.setdefault(key, {})
        if float(radius) in domains:
            raise SystemExit("duplicate radial-domain ensemble for one exact contract")
        domains[float(radius)] = result
    summaries = []
    for key, domains in points.items():
        if NARROW_RADIUS_M not in domains or WIDE_RADIUS_M not in domains:
            continue
        metadata = dict(key)
        pairing = _pairing_audit(
            domains[NARROW_RADIUS_M]["multipliers_by_realization"],
            domains[WIDE_RADIUS_M]["multipliers_by_realization"],
        )
        common, ratio, ratio_ci = _paired_ratio(
            domains[NARROW_RADIUS_M]["multipliers_by_realization"],
            domains[WIDE_RADIUS_M]["multipliers_by_realization"],
        )
        source_evidence = _comparison_source_evidence(
            {
                "narrow_1200m": domains[NARROW_RADIUS_M],
                "wide_2400m": domains[WIDE_RADIUS_M],
            }
        )
        if not source_evidence["all_source_ensembles_locally_eligible"]:
            status = "INCONCLUSIVE_SOURCE_ENSEMBLE_INELIGIBLE"
        elif not pairing["exact_realization_id_match"]:
            status = "INCONCLUSIVE_REALIZATION_ID_MISMATCH"
        elif not pairing["minimum_three_realizations"]:
            status = "INCONCLUSIVE_STATISTICS"
        elif ratio_ci[0] >= 0.97 and ratio_ci[1] <= 1.03:
            status = "PASS"
        else:
            status = "FAIL"
        summaries.append(
            {
                "e0_peak_kv_per_m": metadata["e0_peak_kv_per_m"],
                "dt_s": metadata["dt_s"],
                "radial_resolution_m": metadata["radial_resolution_m"],
                "comparison_contract": key,
                "matched_realizations": common,
                "realization_pairing": pairing,
                **source_evidence,
                "source_output_case_ids": {
                    "narrow_1200m": domains[NARROW_RADIUS_M].get(
                        "output_case_ids_by_realization", {}
                    ),
                    "wide_2400m": domains[WIDE_RADIUS_M].get(
                        "output_case_ids_by_realization", {}
                    ),
                },
                "narrow_to_wide_multiplier_ratio": ratio,
                "student_t_95pct_ratio_ci": list(ratio_ci),
                "status": status,
            }
        )
    return summaries


def tapered_domain_summary(results: list[dict]) -> list[dict]:
    """Compare narrow and 2--10 km tapered domains at E105 and E119."""
    points: dict[tuple, dict[str, dict]] = {}
    for result in results:
        if result.get("e0_peak_kv_per_m") not in set(
            CD_ALL_PHYSICS_10US_GEOMETRY_E0_KV_PER_M
        ):
            continue
        radius, n_cell_r = result.get("domain_radius_m"), result.get("n_cell_r")
        if radius is None or not n_cell_r or "multipliers_by_realization" not in result:
            continue
        taper = (
            result.get("field_taper_r_start_m"),
            result.get("field_taper_r_end_m"),
        )
        geometry = (
            "narrow"
            if float(radius) == NARROW_RADIUS_M and taper == (None, None)
            else "production_taper"
            if float(radius) == TAPER_RADIUS_M
            and taper == (TAPER_START_M, TAPER_END_M)
            else None
        )
        if geometry is None:
            continue
        resolution = float(radius) / float(n_cell_r)
        key = _contract_key(
            result,
            "domain_radius_m",
            "n_cell_r",
            "field_taper_r_start_m",
            "field_taper_r_end_m",
            "run_contract_sha256",
        ) + (("radial_resolution_m", resolution),)
        variants = points.setdefault(key, {})
        if geometry in variants:
            raise SystemExit("duplicate tapered-domain ensemble for one exact contract")
        variants[geometry] = result
    summaries = []
    for key, variants in points.items():
        if not {"narrow", "production_taper"}.issubset(variants):
            continue
        metadata = dict(key)
        pairing = _pairing_audit(
            variants["narrow"]["multipliers_by_realization"],
            variants["production_taper"]["multipliers_by_realization"],
        )
        common, ratio, ratio_ci = _paired_ratio(
            variants["narrow"]["multipliers_by_realization"],
            variants["production_taper"]["multipliers_by_realization"],
        )
        source_evidence = _comparison_source_evidence(
            {
                "narrow_1200m": variants["narrow"],
                "production_taper_10000m": variants["production_taper"],
            }
        )
        if not source_evidence["all_source_ensembles_locally_eligible"]:
            status = "INCONCLUSIVE_SOURCE_ENSEMBLE_INELIGIBLE"
        elif not pairing["exact_realization_id_match"]:
            status = "INCONCLUSIVE_REALIZATION_ID_MISMATCH"
        elif not pairing["minimum_three_realizations"]:
            status = "INCONCLUSIVE_STATISTICS"
        elif ratio_ci[0] >= 0.97 and ratio_ci[1] <= 1.03:
            status = "PASS"
        else:
            status = "FAIL"
        summaries.append(
            {
                "e0_peak_kv_per_m": metadata["e0_peak_kv_per_m"],
                "dt_s": metadata["dt_s"],
                "radial_resolution_m": metadata["radial_resolution_m"],
                "comparison_contract": key,
                "matched_realizations": common,
                "realization_pairing": pairing,
                **source_evidence,
                "source_output_case_ids": {
                    "narrow_1200m": variants["narrow"].get("output_case_ids_by_realization", {}),
                    "production_taper_10000m": variants["production_taper"].get(
                        "output_case_ids_by_realization", {}
                    ),
                },
                "narrow_to_production_taper_multiplier_ratio": ratio,
                "student_t_95pct_ratio_ci": list(ratio_ci),
                "status": status,
            }
        )
    return summaries


def timestep_summary(results: list[dict]) -> list[dict]:
    points: dict[tuple, dict[float, dict]] = {}
    for result in results:
        if "multipliers_by_realization" not in result:
            continue
        key = _contract_key(result, "dt_s")
        by_dt = points.setdefault(key, {})
        if result["dt_s"] in by_dt:
            raise SystemExit("duplicate timestep ensemble for one exact contract")
        by_dt[result["dt_s"]] = result
    summaries = []
    for key, by_dt in points.items():
        ordered = sorted(by_dt, reverse=True)
        if len(ordered) < 2:
            continue
        comparisons = []
        for coarse_dt, fine_dt in zip(ordered, ordered[1:], strict=False):
            pairing = _pairing_audit(
                by_dt[coarse_dt]["multipliers_by_realization"],
                by_dt[fine_dt]["multipliers_by_realization"],
            )
            common, ratio, ratio_ci = _paired_ratio(
                by_dt[coarse_dt]["multipliers_by_realization"],
                by_dt[fine_dt]["multipliers_by_realization"],
            )
            source_evidence = _comparison_source_evidence(
                {
                    "coarse": by_dt[coarse_dt],
                    "fine": by_dt[fine_dt],
                }
            )
            sources_eligible = source_evidence["all_source_ensembles_locally_eligible"]
            enough = pairing["exact_realization_id_match"] and pairing["minimum_three_realizations"]
            within_3 = sources_eligible and enough and ratio_ci[0] >= 0.97 and ratio_ci[1] <= 1.03
            spatial_comparisons = {}
            coarse_spatial = by_dt[coarse_dt].get("final_spatial_moments_by_realization", {})
            fine_spatial = by_dt[fine_dt].get("final_spatial_moments_by_realization", {})
            for metric in ("axial_centroid_m", "axial_rms_m", "radial_rms_m"):
                spatial_common = sorted(set(coarse_spatial) & set(fine_spatial), key=int)
                spatial_logs = []
                all_values_valid = True
                for item in spatial_common:
                    try:
                        coarse_value = float(coarse_spatial[item][metric])
                        fine_value = float(fine_spatial[item][metric])
                    except (KeyError, TypeError, ValueError):
                        all_values_valid = False
                        continue
                    if (
                        not math.isfinite(coarse_value)
                        or not math.isfinite(fine_value)
                        or coarse_value == 0.0
                        or fine_value == 0.0
                    ):
                        all_values_valid = False
                        continue
                    spatial_logs.append(math.log(abs(coarse_value) / abs(fine_value)))
                _, spatial_log_ci = _student_t_mean_ci(spatial_logs)
                spatial_ci = tuple(
                    math.exp(value) if math.isfinite(value) else math.nan
                    for value in spatial_log_ci
                )
                all_matched_realizations_valid = (
                    all_values_valid
                    and set(coarse_spatial) == set(fine_spatial) == set(common)
                    and len(spatial_logs) == len(common)
                    and len(common) >= 3
                )
                spatial_comparisons[metric] = {
                    "matched_realizations": spatial_common,
                    "all_matched_realizations_valid": (all_matched_realizations_valid),
                    "student_t_95pct_coarse_to_fine_ratio_ci": list(spatial_ci),
                    "within_3pct": (
                        all_matched_realizations_valid
                        and spatial_ci[0] >= 0.97
                        and spatial_ci[1] <= 1.03
                    ),
                }
            final_spatial_available = all(
                item["all_matched_realizations_valid"] for item in spatial_comparisons.values()
            )
            plane_spatial_available = all(
                by_dt[dt].get("plane_crossing_spatial_moments_available", False)
                for dt in (coarse_dt, fine_dt)
            )
            coarse_planes = by_dt[coarse_dt].get(
                "plane_crossing_spatial_moments_by_realization", {}
            )
            fine_planes = by_dt[fine_dt].get("plane_crossing_spatial_moments_by_realization", {})
            plane_realizations = sorted(set(coarse_planes) & set(fine_planes), key=int)
            expected_plane_count = len(by_dt[coarse_dt].get("cd_plane_z_m") or [])
            plane_spatial_available = (
                plane_spatial_available
                and set(coarse_planes) == set(fine_planes) == set(common)
                and len(plane_realizations) >= 3
                and expected_plane_count > 0
                and all(
                    len(coarse_planes[item]) == expected_plane_count
                    and len(fine_planes[item]) == expected_plane_count
                    for item in plane_realizations
                )
            )
            plane_comparisons = {}
            if plane_spatial_available:
                for plane_index in range(expected_plane_count):
                    coarse_altitudes = {
                        float(coarse_planes[item][plane_index]["altitude_m"])
                        for item in plane_realizations
                    }
                    fine_altitudes = {
                        float(fine_planes[item][plane_index]["altitude_m"])
                        for item in plane_realizations
                    }
                    if (
                        len(coarse_altitudes) != 1
                        or coarse_altitudes != fine_altitudes
                        or any(
                            int(coarse_planes[item][plane_index]["plane_index"]) != plane_index
                            or int(fine_planes[item][plane_index]["plane_index"]) != plane_index
                            for item in plane_realizations
                        )
                    ):
                        plane_spatial_available = False
                        break
                    metric_results = {}
                    for metric in ("mean_r_m", "rms_r_m"):
                        logs = []
                        all_values_valid = True
                        for item in plane_realizations:
                            try:
                                coarse_value = float(coarse_planes[item][plane_index][metric])
                                fine_value = float(fine_planes[item][plane_index][metric])
                            except (KeyError, TypeError, ValueError):
                                all_values_valid = False
                                continue
                            if (
                                not math.isfinite(coarse_value)
                                or not math.isfinite(fine_value)
                                or coarse_value <= 0.0
                                or fine_value <= 0.0
                            ):
                                all_values_valid = False
                                continue
                            logs.append(math.log(coarse_value / fine_value))
                        _, log_ci = _student_t_mean_ci(logs)
                        metric_ci = tuple(
                            math.exp(value) if math.isfinite(value) else math.nan
                            for value in log_ci
                        )
                        all_matched_realizations_valid = (
                            all_values_valid
                            and len(logs) == len(common)
                            and len(plane_realizations) == len(common)
                            and len(common) >= 3
                        )
                        metric_results[metric] = {
                            "student_t_95pct_coarse_to_fine_ratio_ci": list(metric_ci),
                            "all_matched_realizations_valid": (all_matched_realizations_valid),
                            "within_3pct": (
                                all_matched_realizations_valid
                                and metric_ci[0] >= 0.97
                                and metric_ci[1] <= 1.03
                            ),
                        }
                        if not all_matched_realizations_valid:
                            plane_spatial_available = False
                    plane_comparisons[str(plane_index)] = {
                        "altitude_m": next(iter(coarse_altitudes)),
                        "matched_realizations": plane_realizations,
                        **metric_results,
                    }
            plane_spatial_passed = (
                plane_spatial_available
                and bool(plane_comparisons)
                and all(
                    metric["within_3pct"]
                    for plane in plane_comparisons.values()
                    for name, metric in plane.items()
                    if name in {"mean_r_m", "rms_r_m"}
                )
            )
            spatial_available = final_spatial_available and plane_spatial_available
            spatial_passed = (
                spatial_available
                and plane_spatial_passed
                and all(item["within_3pct"] for item in spatial_comparisons.values())
            )
            if not sources_eligible:
                status = "INCONCLUSIVE_SOURCE_ENSEMBLE_INELIGIBLE"
            elif not pairing["exact_realization_id_match"]:
                status = "INCONCLUSIVE_REALIZATION_ID_MISMATCH"
            elif not enough:
                status = "INCONCLUSIVE_STATISTICS"
            elif not spatial_available:
                status = "INCONCLUSIVE_MISSING_SPATIAL_MOMENTS"
            elif within_3 and spatial_passed:
                status = "PASS_3PCT"
            else:
                status = "FAIL"
            comparisons.append(
                {
                    "coarse_dt_s": coarse_dt,
                    "fine_dt_s": fine_dt,
                    "matched_realizations": common,
                    "realization_pairing": pairing,
                    **source_evidence,
                    "source_output_case_ids": {
                        "coarse": by_dt[coarse_dt].get("output_case_ids_by_realization", {}),
                        "fine": by_dt[fine_dt].get("output_case_ids_by_realization", {}),
                    },
                    "coarse_to_fine_multiplier_ratio": ratio,
                    "student_t_95pct_ratio_ci": list(ratio_ci),
                    "within_3pct": within_3,
                    "final_frame_spatial_moments": spatial_comparisons,
                    "plane_crossing_spatial_moments": plane_comparisons,
                    "plane_crossing_spatial_moments_available": plane_spatial_available,
                    "required_spatial_moments_within_3pct": spatial_passed,
                    "status": status,
                }
            )
        # A direct coarse/fine comparison is not enough to certify the coarse
        # rung: the nominally finer result must itself agree with a still finer
        # result.  This produces a three-rung support chain and intentionally
        # never certifies the finest available rung.
        accepted = [
            comparisons[index]["coarse_dt_s"]
            for index in range(max(0, len(comparisons) - 1))
            if comparisons[index]["status"] == "PASS_3PCT"
            and comparisons[index + 1]["status"] == "PASS_3PCT"
        ]
        metadata = dict(key)
        all_sources_eligible = all(
            _comparison_sources_are_eligible(comparison) for comparison in comparisons
        )
        source_eligibility_reasons = sorted(
            {
                reason
                for comparison in comparisons
                for reason in comparison.get("source_eligibility_reason_codes", [])
            }
        )
        summaries.append(
            {
                "e0_peak_kv_per_m": metadata["e0_peak_kv_per_m"],
                "domain_radius_m": metadata["domain_radius_m"],
                "comparison_contract": key,
                "comparisons": comparisons,
                "accepted_production_dt_s": max(accepted) if accepted else None,
                "accepted_production_dt_candidates_s": sorted(accepted, reverse=True),
                "finest_rung_converged": False,
                "finest_rung_status": "INCONCLUSIVE_NEEDS_FINER_REFERENCE",
                "minimum_realizations_per_comparison": 3,
                "requires_three_rung_support_chain": True,
                "all_source_ensembles_locally_eligible": all_sources_eligible,
                "source_eligibility_reason_codes": source_eligibility_reasons,
                "status": (
                    "PASS_HAS_ACCEPTED_PRODUCTION_DT"
                    if accepted and all_sources_eligible
                    else "INCONCLUSIVE_NEEDS_THIRD_RUNG"
                    if len(ordered) < 3
                    else comparisons[-1]["status"]
                ),
            }
        )
    return summaries


REQUIRED_DT_CERTIFICATE_POINTS = CD_ALL_PHYSICS_10US_DT_ANCHOR_E0_KV_PER_M


def _valid_source_git_identity(identity: object) -> bool:
    """Accept either a clean git checkout or an immutable git-archive marker."""

    if not isinstance(identity, dict):
        return False
    commit = identity.get("commit")
    if (
        not isinstance(commit, str)
        or len(commit) != 40
        or any(character not in "0123456789abcdef" for character in commit.lower())
    ):
        return False
    identity_source = identity.get("identity_source")
    if identity_source == "git":
        return identity.get("tracked_worktree_clean") is True
    if identity_source == "git_archive_marker":
        return identity.get("tracked_worktree_clean") is None
    return False


def transport_reference_run_binding(
    results: list[dict],
    cases: list[dict],
) -> dict:
    """Bind every production case to one transport/executable/runner identity.

    A clean checkout and an immutable ``git archive`` source both provide valid
    commit provenance, but ambiguous or dirty working-copy identities fail
    closed.
    """

    reasons: list[str] = []

    def exact_result_hash_set(field: str) -> set[str]:
        values = [result.get(field) for result in results]
        if not values or any(not _valid_sha256(value) for value in values):
            return set()
        return set(values)

    manifests = exact_result_hash_set("manifest_sha256")
    executables = exact_result_hash_set("warpx_executable_sha256")
    runner_sources = exact_result_hash_set("runner_source_set_sha256")
    canonical_sbatch_hashes = exact_result_hash_set("canonical_sbatch_sha256")
    expected_counts = (
        ("RUN_MANIFEST_SET_NOT_UNIQUE_OR_MISSING", manifests),
        ("RUN_EXECUTABLE_SET_NOT_UNIQUE_OR_MISSING", executables),
        ("RUN_RUNNER_SOURCE_SET_NOT_UNIQUE_OR_MISSING", runner_sources),
        ("RUN_CANONICAL_SBATCH_SET_NOT_UNIQUE_OR_MISSING", canonical_sbatch_hashes),
    )
    for reason, values in expected_counts:
        if len(values) != 1:
            reasons.append(reason)

    source_git = [case.get("source_git") if isinstance(case, dict) else None for case in cases]
    if not source_git or any(not _valid_source_git_identity(identity) for identity in source_git):
        reasons.append("RUN_SOURCE_IDENTITY_NOT_CLEAN_GIT_OR_ARCHIVE")
    source_commits = {
        identity["commit"].lower()
        for identity in source_git
        if _valid_source_git_identity(identity)
    }
    if len(source_commits) != 1:
        reasons.append("RUN_SOURCE_COMMIT_SET_NOT_UNIQUE_OR_MISSING")

    def unique_or_none(values: set[str]) -> str | None:
        return next(iter(values)) if len(values) == 1 else None

    return {
        "passed": not reasons,
        "status": "PASS" if not reasons else "INCONCLUSIVE_TRANSPORT_REFERENCE",
        "reason_codes": sorted(set(reasons)),
        "schema6_manifest_sha256": unique_or_none(manifests),
        "source_commit": unique_or_none(source_commits),
        "warpx_executable_sha256": unique_or_none(executables),
        "runner_source_set_sha256": unique_or_none(runner_sources),
        "canonical_sbatch_sha256": unique_or_none(canonical_sbatch_hashes),
    }


def _inconclusive_thresholds(
    thresholds: object,
    reasons: list[str],
) -> None:
    if not isinstance(thresholds, dict):
        return
    joined = ";".join(sorted(set(reasons)))
    for threshold in ("276", "284"):
        entry = thresholds.get(threshold)
        if not isinstance(entry, dict):
            continue
        entry.setdefault("descriptive_classification", entry.get("classification"))
        entry.setdefault("descriptive_reason", entry.get("reason"))
        entry["classification"] = f"CD_INCONCLUSIVE_{threshold}"
        entry["verdict"] = entry["classification"]
        entry["reason"] = joined


def apply_campaign_level_verdict_gates(
    results: list[dict],
    *,
    transport_reference: dict,
    timestep_evidence: dict,
    geometry_certificate: dict,
    resource_limited_e0: set[float] | None = None,
    campaign_reconciliation: dict | None = None,
) -> list[dict]:
    """Apply external campaign gates before any classification is definitive.

    Local ensemble labels remain visible as ``descriptive_classification``.
    The returned results are deep copies, so a report can retain its raw
    analysis objects for diagnostics without risking an in-place partial edit.
    """

    resource_limited_e0 = set(resource_limited_e0 or ())
    gated_results = copy.deepcopy(results)
    global_reasons: list[str] = []
    if transport_reference.get("passed") is not True:
        global_reasons.append("RUN_IDENTITY_BINDING_NOT_PASSED")
    selected_ensembles: dict[str, str] = {}
    if campaign_reconciliation is not None:
        if (
            not isinstance(campaign_reconciliation, dict)
            or campaign_reconciliation.get("lower_field_progression_passed") is not True
        ):
            global_reasons.append("CAMPAIGN_PLAN_RECONCILIATION_NOT_PASSED")
        else:
            raw_selected = campaign_reconciliation.get("selected_definitive_ensemble_sha256_by_e0")
            if isinstance(raw_selected, dict):
                selected_ensembles = {
                    str(key): value for key, value in raw_selected.items() if _valid_sha256(value)
                }

    try:
        verify_authenticated_certificate(geometry_certificate, "rrea_cd_geometry_certificate_v1")
    except (AttributeError, ValueError):
        global_reasons.append("GEOMETRY_CERTIFICATE_AUTHENTICATION_FAILED")
    for evidence, label in (
        (timestep_evidence, "TIMESTEP"),
        (geometry_certificate, "GEOMETRY"),
    ):
        if evidence.get("status") not in {
            "PASS",
            "PASS_PARTIAL_RESOURCE_LIMIT",
        }:
            global_reasons.append(f"{label}_EVIDENCE_NOT_PASSED")
        if not certificate_sources_are_eligible(evidence):
            global_reasons.append(f"{label}_EVIDENCE_SOURCES_INELIGIBLE")

    accepted_dt = timestep_evidence.get("accepted_dt_s")
    if (
        not isinstance(accepted_dt, (int, float))
        or not math.isfinite(float(accepted_dt))
        or float(accepted_dt) <= 0.0
    ):
        global_reasons.append("ACCEPTED_TIMESTEP_MISSING")
        accepted_dt = None
    elif geometry_certificate.get("accepted_dt_s") != accepted_dt:
        global_reasons.append("TIMESTEP_GEOMETRY_ACCEPTED_DT_MISMATCH")

    for result in gated_results:
        reasons = list(global_reasons)
        e0 = result.get("e0_peak_kv_per_m")
        if e0 in resource_limited_e0:
            reasons.append("E119_ALL_PHYSICS_RESOURCE_LIMIT")
        if accepted_dt is None or result.get("dt_s") != accepted_dt:
            reasons.append("RESULT_NOT_AT_ACCEPTED_TIMESTEP")
        if (
            result.get("domain_radius_m") != NARROW_RADIUS_M
            or result.get("field_taper_r_start_m") is not None
            or result.get("field_taper_r_end_m") is not None
        ):
            reasons.append("RESULT_NOT_CANONICAL_SCAN_GEOMETRY")

        cohort = result.get("realization_cohort")
        if (
            not isinstance(cohort, dict)
            or cohort.get("complete") is not True
            or cohort.get("definitive") is not True
            or cohort.get("name")
            not in {
                CD_COHORT_CONFIRMATORY_100K,
                CD_COHORT_CONFIRMATORY_200K,
            }
        ):
            reasons.append("FIXED_CONFIRMATORY_COHORT_NOT_DEFINITIVE")

        eligibility = result.get("eligibility")
        if not isinstance(eligibility, dict):
            reasons.append("LOCAL_ELIGIBILITY_MISSING")
        else:
            if eligibility.get("all_required_local_gates_pass") is not True:
                reasons.append("LOCAL_REQUIRED_GATES_NOT_PASSED")
            reasons.extend(
                f"LOCAL_GATE_{gate.upper()}_NOT_PASSED"
                for gate in REQUIRED_LOCAL_ELIGIBILITY_GATES
                if eligibility.get(gate) is not True
            )
        if (
            not isinstance(result.get("statistical_recommendation"), dict)
            or result["statistical_recommendation"].get("action") != "STATISTICS_SUFFICIENT"
        ):
            reasons.append("REALIZATION_LEVEL_STATISTICS_NOT_DEFINITIVE")
        if campaign_reconciliation is not None and e0 not in resource_limited_e0:
            selected_digest = selected_ensembles.get(str(e0))
            if (
                not _valid_sha256(selected_digest)
                or result.get("ensemble_sha256") != selected_digest
            ):
                reasons.append("RESULT_NOT_SELECTED_DEFINITIVE_ENSEMBLE")

        result_thresholds = result.get("thresholds")
        if not isinstance(result_thresholds, dict) or set(result_thresholds) != {"276", "284"}:
            reasons.append("BOTH_CD_THRESHOLDS_NOT_PRESENT")

        passed = not reasons
        result["campaign_level_eligibility"] = {
            "passed": passed,
            "status": "PASS" if passed else "INCONCLUSIVE",
            "reason_codes": sorted(set(reasons)),
            "accepted_dt_s": accepted_dt,
            "geometry_certificate_sha256": geometry_certificate.get("certificate_sha256"),
        }
        if passed:
            continue

        result.setdefault("descriptive_verdict", result.get("verdict"))
        _inconclusive_thresholds(result.get("thresholds"), reasons)
        result["verdict"] = "INCONCLUSIVE"
        steady = result.get("steady_state_growth_compatibility")
        if isinstance(steady, dict):
            steady.setdefault("descriptive_verdict", steady.get("verdict"))
            _inconclusive_thresholds(steady.get("thresholds"), reasons)
            if steady.get("thresholds"):
                steady["verdict"] = "INCONCLUSIVE"
    return gated_results


def _timestep_seed_policy(item: dict) -> tuple[bool, int | None, str | None, str | None]:
    metadata = dict(item.get("comparison_contract", ()))
    seed_count = metadata.get("seed_count")
    design = metadata.get("seed_design")
    reason = metadata.get("seed_escalation_reason")
    try:
        expected_design = cd_seed_design(int(seed_count), reason)
    except (TypeError, ValueError):
        valid = False
    else:
        valid = design == expected_design
    return valid, seed_count, design, reason


def build_timestep_evidence(
    timestep_summaries: list[dict],
    results: list[dict],
    *,
    resource_limited_e0: set[float] | None = None,
) -> dict:
    """Summarize the all-physics E90/E105/E119 dt-convergence ladder."""
    resource_limited_e0 = set(resource_limited_e0 or ())
    if resource_limited_e0 - {119.0}:
        raise ValueError("only E119 may use the approved partial resource-limit timestep path")
    entries = []
    missing = []
    accepted_candidate_sets: list[set[float]] = []
    transfer_hashes: set[str] = set()
    certificate_source_comparisons: list[dict] = []
    selected_seed_designs: dict[float, tuple[int, str, str | None]] = {}
    for e0 in REQUIRED_DT_CERTIFICATE_POINTS:
        matches = [
            item
            for item in timestep_summaries
            if item.get("e0_peak_kv_per_m") == e0
            and item.get("domain_radius_m") == NARROW_RADIUS_M
        ]
        if not matches:
            if e0 in resource_limited_e0:
                entries.append(
                    {
                        "e0_peak_kv_per_m": e0,
                        "status": "INCONCLUSIVE_RESOURCE_LIMIT",
                        "accepted_dt_s": None,
                        "seed_count": None,
                        "seed_design": None,
                        "seed_escalation_reason": None,
                        "source_ensemble_sha256": [],
                        "source_output_case_ids": [],
                        "all_source_ensembles_locally_eligible": False,
                        "source_eligibility_sha256": [],
                        "comparison_contract": None,
                    }
                )
                continue
            missing.append(f"E{e0:g}")
            continue
        candidates: list[tuple[dict, list[dict], str]] = []
        for item in matches:
            accepted = item.get("accepted_production_dt_s")
            policy_valid, seed_count, design, reason = _timestep_seed_policy(item)
            comparisons = item.get("comparisons")
            sources_eligible = (
                item.get("all_source_ensembles_locally_eligible") is True
                and isinstance(comparisons, list)
                and bool(comparisons)
                and all(
                    isinstance(comparison, dict) and _comparison_sources_are_eligible(comparison)
                    for comparison in comparisons
                )
            )
            if (
                item.get("status") == "PASS_HAS_ACCEPTED_PRODUCTION_DT"
                and accepted is not None
                and policy_valid
                and seed_count == CD_INITIAL_SEED_COUNT
                and design == cd_seed_design(CD_INITIAL_SEED_COUNT, None)
                and reason in (None, "")
                and sources_eligible
                and isinstance(design, str)
            ):
                accepted_candidates = item.get("accepted_production_dt_candidates_s")
                if (
                    isinstance(accepted_candidates, list)
                    and accepted_candidates
                    and all(
                        isinstance(value, (int, float))
                        and math.isfinite(float(value))
                        and float(value) > 0.0
                        for value in accepted_candidates
                    )
                ):
                    candidates.append((item, comparisons, design))
        if not candidates:
            if e0 in resource_limited_e0:
                contradictory = [
                    item
                    for item in matches
                    if item.get("all_source_ensembles_locally_eligible") is not True
                    or any(
                        comparison.get("status")
                        not in {
                            "PASS_3PCT",
                            "INCONCLUSIVE_NEEDS_FINER_REFERENCE",
                        }
                        for comparison in item.get("comparisons", [])
                        if isinstance(comparison, dict)
                    )
                ]
                if contradictory:
                    missing.append(
                        "E119_all_physics_resource_limit_contradicts_"
                        "completed_failed_timestep_evidence"
                    )
                    continue
                entries.append(
                    {
                        "e0_peak_kv_per_m": e0,
                        "status": "INCONCLUSIVE_RESOURCE_LIMIT",
                        "accepted_dt_s": None,
                        "seed_count": None,
                        "seed_design": None,
                        "seed_escalation_reason": None,
                        "source_ensemble_sha256": [],
                        "source_output_case_ids": [],
                        "all_source_ensembles_locally_eligible": False,
                        "source_eligibility_sha256": [],
                        "comparison_contract": None,
                    }
                )
                continue
            certificate_source_comparisons.extend(
                comparison
                for item in matches
                for comparison in (
                    item.get("comparisons") if isinstance(item.get("comparisons"), list) else []
                )
                if isinstance(comparison, dict)
            )
            missing.append(f"E{e0:g}_not_certified_or_source_ineligible")
            continue
        if len(candidates) != 1:
            missing.append(f"E{e0:g}_ambiguous_engineering_cohort")
            continue
        item, comparisons, design = candidates[0]
        seed_count = CD_INITIAL_SEED_COUNT
        escalation_reason = None
        accepted_candidates = {
            float(value) for value in item["accepted_production_dt_candidates_s"]
        }
        accepted_candidate_sets.append(accepted_candidates)
        selected_seed_designs[e0] = (
            seed_count,
            design,
            escalation_reason,
        )
        certificate_source_comparisons.extend(comparisons)
        source_hashes = sorted(
            {
                digest
                for comparison in item.get("comparisons", [])
                for digest in comparison.get("source_ensemble_sha256", {}).values()
                if isinstance(digest, str)
            }
        )
        source_output_case_ids = sorted(
            {
                output_id
                for comparison in item.get("comparisons", [])
                for mapping in comparison.get("source_output_case_ids", {}).values()
                for output_id in mapping.values()
                if isinstance(output_id, str)
            }
        )
        entries.append(
            {
                "e0_peak_kv_per_m": e0,
                "status": "PASS",
                "accepted_dt_s": None,
                "accepted_dt_candidates_s": sorted(accepted_candidates, reverse=True),
                "seed_count": seed_count,
                "seed_design": design,
                "seed_escalation_reason": escalation_reason,
                "source_ensemble_sha256": source_hashes,
                "source_output_case_ids": source_output_case_ids,
                "all_source_ensembles_locally_eligible": True,
                "source_eligibility_sha256": sorted(
                    {
                        digest
                        for comparison in comparisons
                        for digest in comparison.get("source_eligibility_sha256", {}).values()
                        if _valid_sha256(digest)
                    }
                ),
                "comparison_contract": item.get("comparison_contract"),
            }
        )
        matching_results = [
            result
            for result in results
            if result.get("e0_peak_kv_per_m") == e0
            and result.get("domain_radius_m") == NARROW_RADIUS_M
            and result.get("seed_count") == seed_count
            and result.get("seed_design") == design
            and result.get("seed_escalation_reason") == escalation_reason
        ]
        for result in matching_results:
            digest = result.get("transfer_contract_sha256")
            if isinstance(digest, str):
                transfer_hashes.add(digest)
    source_eligibility_fields = _certificate_source_eligibility_fields(
        certificate_source_comparisons
    )
    common_accepted = (
        set.intersection(*accepted_candidate_sets) if accepted_candidate_sets else set()
    )
    common_accepted_dt = max(common_accepted) if common_accepted else None
    for entry in entries:
        if entry.get("status") == "PASS":
            entry["accepted_dt_s"] = common_accepted_dt
    passed_entries = [entry for entry in entries if entry.get("status") == "PASS"]
    partial = bool(resource_limited_e0) and any(
        entry.get("status") == "INCONCLUSIVE_RESOURCE_LIMIT" for entry in entries
    )
    common_contract_passed = (
        not missing
        and len(entries) == len(REQUIRED_DT_CERTIFICATE_POINTS)
        and common_accepted_dt is not None
        and len(transfer_hashes) == 1
        and source_eligibility_fields["all_source_ensembles_locally_eligible"]
        and {entry["e0_peak_kv_per_m"] for entry in passed_entries}
        >= ({90.0, 105.0} if partial else {90.0, 105.0, 119.0})
    )
    status = (
        "PASS_PARTIAL_RESOURCE_LIMIT"
        if common_contract_passed and partial
        else "PASS"
        if common_contract_passed
        else "INCONCLUSIVE"
    )
    accepted_dt = common_accepted_dt if status in {"PASS", "PASS_PARTIAL_RESOURCE_LIMIT"} else None
    reused = [
        {
            "e0_peak_kv_per_m": result.get("e0_peak_kv_per_m"),
            "ensemble_sha256": result.get("ensemble_sha256"),
        }
        for result in results
        if result.get("e0_peak_kv_per_m") in {90.0, 105.0, 119.0}
        and result.get("dt_s") == accepted_dt
        and result.get("domain_radius_m") == NARROW_RADIUS_M
        and (
            result.get("seed_count"),
            result.get("seed_design"),
            result.get("seed_escalation_reason"),
        )
        == selected_seed_designs.get(float(result.get("e0_peak_kv_per_m")))
    ]
    return {
        "format": "rrea_cd_timestep_evidence_v1",
        "status": status,
        "accepted_dt_s": accepted_dt,
        "transfer_contract_sha256": (
            next(iter(transfer_hashes)) if len(transfer_hashes) == 1 else None
        ),
        "required_points": [{"e0_peak_kv_per_m": e0} for e0 in REQUIRED_DT_CERTIFICATE_POINTS],
        "entries": entries,
        "covered_e0_peak_kv_per_m": [entry["e0_peak_kv_per_m"] for entry in passed_entries],
        "resource_limited_e0_peak_kv_per_m": sorted(resource_limited_e0),
        "lower_field_progression_authorized": (status in {"PASS", "PASS_PARTIAL_RESOURCE_LIMIT"}),
        "reused_accepted_dt_ensembles": reused,
        **source_eligibility_fields,
        "reason_codes": (
            sorted(missing)
            + (["E119_ALL_PHYSICS_RESOURCE_LIMIT"] if partial else [])
            + (
                ["NO_COMMON_SUPPORTED_TIMESTEP_ACROSS_REQUIRED_POINTS"]
                if common_accepted_dt is None
                else []
            )
            + (
                ["TRANSFER_CONTRACT_DIFFERS_ACROSS_REQUIRED_POINTS"]
                if len(transfer_hashes) != 1
                else []
            )
            + (
                ["SOURCE_ENSEMBLE_LOCAL_ELIGIBILITY_NOT_ATTESTED"]
                if not source_eligibility_fields["all_source_ensembles_locally_eligible"]
                else []
            )
        ),
    }


def build_geometry_certificate(
    radial_summaries: list[dict],
    taper_summaries: list[dict],
    timestep_evidence: dict,
    *,
    resource_limited_e0: set[float] | None = None,
) -> dict:
    """Build all-physics E105/E119 radial+taper geometry certificates."""
    resource_limited_e0 = set(resource_limited_e0 or ())
    if resource_limited_e0 - {119.0}:
        raise ValueError("only E119 may use the approved partial resource-limit geometry path")
    accepted_dt = timestep_evidence.get("accepted_dt_s")
    transfer_contract_sha256 = timestep_evidence.get("transfer_contract_sha256")
    entries = []
    reasons = []
    certificate_source_comparisons: list[dict] = []
    for e0 in CD_ALL_PHYSICS_10US_GEOMETRY_E0_KV_PER_M:
        radial = [
            item
            for item in radial_summaries
            if item.get("e0_peak_kv_per_m") == e0
            and item.get("dt_s") == accepted_dt
        ]
        taper = [
            item
            for item in taper_summaries
            if item.get("e0_peak_kv_per_m") == e0
            and item.get("dt_s") == accepted_dt
        ]
        candidates = []
        for radial_item in radial:
            radial_metadata = dict(radial_item.get("comparison_contract", ()))
            radial_seed = (
                radial_metadata.get("seed_count"),
                radial_metadata.get("seed_design"),
                radial_metadata.get("seed_escalation_reason"),
            )
            radial_ids = radial_item.get("matched_realizations", [])
            for taper_item in taper:
                taper_metadata = dict(taper_item.get("comparison_contract", ()))
                taper_seed = (
                    taper_metadata.get("seed_count"),
                    taper_metadata.get("seed_design"),
                    taper_metadata.get("seed_escalation_reason"),
                )
                taper_ids = taper_item.get("matched_realizations", [])
                if radial_seed != taper_seed or radial_ids != taper_ids:
                    continue
                try:
                    cohort = classify_all_physics_realization_cohort(
                        [int(item) for item in radial_ids],
                        int(radial_seed[0]),
                    )
                except (TypeError, ValueError):
                    continue
                if (
                    not cohort["complete"]
                    or cohort["name"]
                    not in {
                        CD_COHORT_ENGINEERING,
                        CD_COHORT_CONFIRMATORY_100K,
                    }
                    or radial_item.get("status") != "PASS"
                    or taper_item.get("status") != "PASS"
                    or not _comparison_sources_are_eligible(radial_item)
                    or not _comparison_sources_are_eligible(taper_item)
                    or radial_metadata.get("transfer_contract_sha256") != transfer_contract_sha256
                    or taper_metadata.get("transfer_contract_sha256") != transfer_contract_sha256
                ):
                    continue
                candidates.append(
                    (
                        1 if cohort["name"] == CD_COHORT_CONFIRMATORY_100K else 0,
                        len(radial_ids),
                        radial_item,
                        taper_item,
                        cohort,
                        radial_seed,
                    )
                )
        if not candidates:
            if e0 in resource_limited_e0:
                existing = [*radial, *taper]
                if any(
                    item.get("status") != "PASS" or not _comparison_sources_are_eligible(item)
                    for item in existing
                ):
                    reasons.append(
                        "E119_ALL_PHYSICS_RESOURCE_LIMIT_CONTRADICTS_"
                        "COMPLETED_FAILED_GEOMETRY_EVIDENCE"
                    )
                    entries.append(
                        {
                            "e0_peak_kv_per_m": e0,
                            "status": "INCONCLUSIVE",
                            "seed_count": None,
                            "seed_design": None,
                            "seed_escalation_reason": None,
                            "realization_cohort": None,
                            "radial_boundary": None,
                            "production_taper": None,
                        }
                    )
                    continue
                entries.append(
                    {
                        "e0_peak_kv_per_m": e0,
                        "status": "INCONCLUSIVE_RESOURCE_LIMIT",
                        "seed_count": None,
                        "seed_design": None,
                        "seed_escalation_reason": None,
                        "realization_cohort": None,
                        "radial_boundary": None,
                        "production_taper": None,
                    }
                )
                continue
            certificate_source_comparisons.extend(
                item for item in [*radial, *taper] if isinstance(item, dict)
            )
            reasons.append(f"E{e0:g}_MATCHED_GEOMETRY_COHORT_NOT_PASSED")
            entries.append(
                {
                    "e0_peak_kv_per_m": e0,
                    "status": "INCONCLUSIVE",
                    "seed_count": None,
                    "seed_design": None,
                    "seed_escalation_reason": None,
                    "realization_cohort": None,
                    "radial_boundary": None,
                    "production_taper": None,
                }
            )
            continue
        strongest_score = max((item[0], item[1]) for item in candidates)
        strongest = [item for item in candidates if (item[0], item[1]) == strongest_score]
        if len(strongest) != 1:
            reasons.append(f"E{e0:g}_AMBIGUOUS_GEOMETRY_COHORT")
            entries.append(
                {
                    "e0_peak_kv_per_m": e0,
                    "status": "INCONCLUSIVE",
                    "seed_count": None,
                    "seed_design": None,
                    "seed_escalation_reason": None,
                    "realization_cohort": None,
                    "radial_boundary": None,
                    "production_taper": None,
                }
            )
            continue
        _, _, radial_item, taper_item, cohort, selected_seed = strongest[0]
        certificate_source_comparisons.extend([radial_item, taper_item])
        entries.append(
            {
                "e0_peak_kv_per_m": e0,
                "status": "PASS",
                "seed_count": selected_seed[0],
                "seed_design": selected_seed[1],
                "seed_escalation_reason": selected_seed[2],
                "realization_cohort": cohort,
                "radial_boundary": radial_item,
                "production_taper": taper_item,
            }
        )
    allowed_timestep_status = "PASS_PARTIAL_RESOURCE_LIMIT" if resource_limited_e0 else "PASS"
    if timestep_evidence.get("status") not in {
        "PASS",
        allowed_timestep_status,
    }:
        reasons.append("TIMESTEP_EVIDENCE_NOT_PASSED")
    if not certificate_sources_are_eligible(timestep_evidence):
        reasons.append("TIMESTEP_EVIDENCE_SOURCE_ENSEMBLE_INELIGIBLE")
    source_eligibility_fields = _certificate_source_eligibility_fields(
        certificate_source_comparisons
    )
    if not source_eligibility_fields["all_source_ensembles_locally_eligible"]:
        reasons.append("GEOMETRY_SOURCE_ENSEMBLE_LOCAL_ELIGIBILITY_NOT_ATTESTED")
    partial = bool(resource_limited_e0) and any(
        entry["status"] == "INCONCLUSIVE_RESOURCE_LIMIT" for entry in entries
    )
    return authenticated_certificate(
        "rrea_cd_geometry_certificate_v1",
        {
            "status": (
                "PASS_PARTIAL_RESOURCE_LIMIT"
                if not reasons and partial
                else "PASS"
                if not reasons
                else "INCONCLUSIVE"
            ),
            "accepted_dt_s": accepted_dt,
            "transfer_contract_sha256": transfer_contract_sha256,
            "required_geometry": {
                "radial_domains_m": [NARROW_RADIUS_M, WIDE_RADIUS_M],
                "production_taper_domain_m": TAPER_RADIUS_M,
                "production_taper_start_end_m": [TAPER_START_M, TAPER_END_M],
                "e0_peak_kv_per_m": list(
                    CD_ALL_PHYSICS_10US_GEOMETRY_E0_KV_PER_M
                ),
                "physics_contract": "all_schema6_production_physics_enabled",
            },
            "entries": entries,
            "covered_e0_peak_kv_per_m": [
                entry["e0_peak_kv_per_m"] for entry in entries if entry["status"] == "PASS"
            ],
            "resource_limited_e0_peak_kv_per_m": sorted(resource_limited_e0),
            "lower_field_progression_authorized": not reasons,
            **source_eligibility_fields,
            "reason_codes": sorted(
                reasons + (["E119_ALL_PHYSICS_RESOURCE_LIMIT"] if partial else [])
            ),
        },
    )
