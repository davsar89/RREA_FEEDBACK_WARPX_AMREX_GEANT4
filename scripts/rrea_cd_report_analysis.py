"""Pure ensemble statistics for the single production C&D report path.

There is intentionally no CLI and no file parsing here.  The production
report validates artifacts, then calls these compact statistics helpers so
each estimator is defined once.
"""

from __future__ import annotations

import math
import statistics


# Two-sided 95% Student-t quantile t(0.975, n - 1), keyed by the sample size n.
# The planned cohorts hold 3 and 10 realizations; a larger ensemble raises
# rather than borrow the normal 1.96.  Extend the table (or use
# scipy.stats.t.ppf) when a cohort outgrows it.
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


def _student_t_mean_ci(values: list[float]) -> tuple[float, tuple[float, float]]:
    """Mean and realization-level 95% CI; one value has no interval."""
    if not values:
        return math.nan, (math.nan, math.nan)
    mean = statistics.fmean(values)
    if len(values) < 2:
        return mean, (math.nan, math.nan)
    if len(values) not in T95:
        raise ValueError(f"no tabulated Student-t quantile for {len(values)} realizations")
    half = T95[len(values)] * statistics.stdev(values) / math.sqrt(len(values))
    return mean, (mean - half, mean + half)


def cohort_multiplication(
    multipliers: dict[str, float], reference_multipliers: dict[str, float]
) -> dict:
    """Geometric-mean multiplication of one cohort against each C&D curve.

    A realization is the statistical unit.  M is a product of e-foldings, so
    the mean and its Student-t 95% interval are formed on ln M and
    exponentiated.  Each reference is M_T = exp(S_T), with
    S_T = int (E - T n) dz / 7300 kV over the measured plane interval and
    T in {276, 284} kV/m (Coleman & Dwyer 2006).  The ratio M / M_T is
    descriptive: with all schema-6 physics active a high-field excess can be a
    real early feedback contribution, not a software failure.
    """
    if not all(math.isfinite(value) and value > 1.0 for value in reference_multipliers.values()):
        raise ValueError("C&D reference multiplication must be finite and above 1")
    mean_log, log_ci = _student_t_mean_ci([math.log(value) for value in multipliers.values()])
    estimate = math.exp(mean_log)
    ci = [math.exp(value) for value in log_ci]
    return {
        "geometric_mean_multiplier": estimate,
        "multiplier_student_t_95pct_ci": ci,
        "thresholds": {
            threshold: {
                "reference_multiplier": reference,
                "ratio_point_estimate": estimate / reference,
                "ratio_student_t_95pct_ci": [value / reference for value in ci],
            }
            for threshold, reference in reference_multipliers.items()
        },
    }


def _paired_ratio(coarse: dict[str, float], fine: dict[str, float]) -> dict:
    """Coarse/fine ratio paired by realization id: the geometric mean and
    Student-t 95% interval of the per-realization log ratios."""
    matched = sorted(
        (key for key in set(coarse) & set(fine) if coarse[key] > 0.0 and fine[key] > 0.0),
        key=int,
    )
    mean_log, log_ci = _student_t_mean_ci([math.log(coarse[key] / fine[key]) for key in matched])
    return {
        "matched_realizations": matched,
        "coarse_to_fine_ratio": math.exp(mean_log),
        "student_t_95pct_ratio_ci": [math.exp(value) for value in log_ci],
    }


def _compared_quantities(result: dict) -> dict[str, dict[str, float]]:
    """Every dt-compared scalar of one ensemble as {quantity: {realization: value}}."""
    quantities = {"multiplier": result["multipliers_by_realization"]}
    for realization, moments in result["final_spatial_moments_by_realization"].items():
        for name, value in moments.items():
            if name != "time_s":
                quantities.setdefault(f"final_frame_{name}", {})[realization] = value
    for realization, planes in result["plane_crossing_spatial_moments_by_realization"].items():
        for plane in planes:
            for name, value in plane.items():
                if name not in ("plane_index", "altitude_m"):
                    key = f"plane_{plane['plane_index']}_{name}"
                    quantities.setdefault(key, {})[realization] = value
    return quantities


def timestep_summary(results: list[dict]) -> list[dict]:
    """Paired coarse/fine ratios between adjacent rungs of each dt ladder.

    A ladder is the set of ensembles whose configuration (owned by the
    report's parse_case) differs only in dt.
    """
    ladders: dict[tuple, dict[float, dict]] = {}
    for result in results:
        configuration = result["configuration"]
        key = tuple(sorted((k, v) for k, v in configuration.items() if k != "dt_s"))
        ladders.setdefault(key, {})[configuration["dt_s"]] = result
    summaries = []
    for key, by_dt in ladders.items():
        ordered = sorted(by_dt, reverse=True)
        comparisons = []
        for coarse_dt, fine_dt in zip(ordered, ordered[1:], strict=False):
            coarse = _compared_quantities(by_dt[coarse_dt])
            fine = _compared_quantities(by_dt[fine_dt])
            comparisons.append(
                {
                    "coarse_dt_s": coarse_dt,
                    "fine_dt_s": fine_dt,
                    "coarse_to_fine": {
                        name: _paired_ratio(coarse[name], fine[name])
                        for name in coarse
                        if name in fine
                    },
                }
            )
        if comparisons:
            summaries.append({"configuration": dict(key), "comparisons": comparisons})
    return summaries
