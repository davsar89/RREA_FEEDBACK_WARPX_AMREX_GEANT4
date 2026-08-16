#!/usr/bin/env python3
"""Phase 4: read the fluid-closure sensitivity scan, and its baseline claim.

Two jobs, because they share the same columns and the same caveats:

  split   <run_dir>              -- who carries sigma, electrons or ions?
  scan    <baseline> <point>...  -- how far each knob moves the screening

The Phase 3 prediction was that correcting nu3 restores electrons to ~83% of
sigma and roughly triples it at the |M| peak. That number is DERIVED, not
measured, so `split` exists to check it against a real re-anchored run rather
than let it be quoted forward.

Deliberately NO roulette-match precondition, unlike compare_rrea_cutoff_ab.py.
Changing sigma changes how the population evolves, so differing roulette is
the expected physical consequence here, not evidence the pair is void.

    python scripts/compare_rrea_fluid_closure_scan.py split <run_dir>
    python scripts/compare_rrea_fluid_closure_scan.py scan <baseline> <point>...
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent

# What the scan is actually about: how deeply the core is screened, and by
# what. Peaks/troughs rather than final-step values -- a scan point that
# screens harder and rebounds sooner has the same last row as one that never
# screened.
SCREENING = (
    ("field_fraction_mean_accel_region", "min"),
    ("field_fraction_min_accel_region", "min"),
    ("fraction_acceleration_volume_below_half_field", "max"),
    ("max_sigma", "max"),
    ("global_jz_fluid_A_m", "absmax"),
)


def load(directory: Path) -> list[dict[str, str]]:
    with (directory / "rrea_reduced.csv").open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def mobilities() -> tuple[float, float, float]:
    """Shipped reduced mobilities (electron, positive ion, negative ion)."""
    defaults = json.loads(
        (REPO / "config" / "rrea_defaults.json").read_text(encoding="utf-8")
    )["capture_defaults"]
    return (
        float(defaults["electron_reduced_mobility_stp_m2_per_vs"]),
        float(defaults["positive_ion_reduced_mobility_stp_m2_per_vs"]),
        float(defaults["negative_ion_reduced_mobility_stp_m2_per_vs"]),
    )


def electron_share(row: dict[str, str], mu: tuple[float, float, float]) -> float | None:
    """Electron fraction of sigma.

    sigma = e * sum(n_i * mu_i), and every mobility here is a REDUCED one
    scaled by the same density ratio, so that factor cancels and the share is
    exact without knowing the altitude. Uses the global populations, so it is
    a domain-wide share, not the value at the |M| peak cell.
    """
    try:
        n_e = float(row["total_ne_low"])
        n_pos = float(row["total_n_pos"])
        n_neg = float(row["total_n_neg"])
    except (KeyError, ValueError, TypeError):
        # TypeError: a torn final row (killed mid-append) reads as None.
        return None
    mu_e, mu_pos, mu_neg = mu
    ionic = n_pos * mu_pos + n_neg * mu_neg
    electronic = n_e * mu_e
    total = electronic + ionic
    return electronic / total if total else None


def report_split(run_dir: Path) -> int:
    rows = load(run_dir)
    mu = mobilities()
    print(f"{run_dir.name}: {len(rows)} rows")
    print(f"shipped mobilities: e={mu[0]:g}  pos={mu[1]:g}  neg={mu[2]:g} m^2/Vs")
    print(f"\n{'t (us)':>9}  {'macros':>10}  {'electron share of sigma':>24}"
          f"  {'max_sigma':>12}")
    peak_share = peak_t = last_t = None
    peak_sigma = -1.0
    for row in rows:
        share = electron_share(row, mu)
        if share is None:
            continue
        try:
            t_us = float(row["time_s"]) * 1e6
            macros = int(float(row["native_seed_particle_count"]))
            sigma = float(row.get("max_sigma") or 0.0)
        except (KeyError, ValueError, TypeError):
            continue  # torn row
        last_t = t_us
        if sigma > peak_sigma:
            peak_sigma, peak_share, peak_t = sigma, share, t_us
        print(f"{t_us:9.3f}  {macros:10d}"
              f"  {share * 100:23.1f}%  {sigma:12.4g}")
    if peak_share is None or last_t is None:
        print("no usable rows")
        return 1
    still_rising = peak_t is not None and abs(peak_t - last_t) < 1e-9
    print(f"\nmax sigma so far at t={peak_t:.3f} us: electrons carry "
          f"{peak_share * 100:.1f}% of sigma")
    if still_rising:
        print("\n  NOT YET COMPARABLE. sigma is still rising -- its maximum is")
        print("  simply the latest row, so this is not the |M| peak. The Phase 3")
        print("  prediction (~83% electronic, versus 35% as previously coded) is")
        print("  about the |M| PEAK, which fell near 76 us in v14. Ions are the")
        print("  cumulative ionization budget, so their share grows for tens of")
        print("  microseconds after the electrons have settled; an early share")
        print("  is electron-dominated whatever the closure says.")
        print("  Re-read this once sigma has actually turned over.")
    else:
        print("\n  sigma has turned over, so this IS the peak reading. Phase 3")
        print("  predicted ~83% electronic against 35% as previously coded;")
        print("  that prediction is DERIVED and this line is the measurement.")
    return 0


def extreme(rows: list[dict[str, str]], column: str, how: str) -> float | None:
    values = []
    for row in rows:
        try:
            values.append(float(row[column]))
        except (KeyError, ValueError, TypeError):
            continue
    if not values:
        return None
    if how == "min":
        return min(values)
    if how == "max":
        return max(values)
    return max(values, key=abs)


def reached_us(rows: list[dict[str, str]]) -> float:
    times = []
    for row in rows:
        try:
            times.append(float(row["time_s"]) * 1e6)
        except (KeyError, ValueError, TypeError):
            continue
    return max(times) if times else 0.0


def report_scan(baseline: Path, points: list[Path]) -> int:
    """Extremes ratios, guarded by time coverage.

    Two silent lies this guard exists to block: (1) a point that aborted early
    contributes extremes over a fragment, which reads as "this knob does
    nothing"; (2) the 76 us baseline's extremes live in the late ion-accrual
    epoch the 20 us points never reach, biasing every ratio small. So the
    baseline is truncated to the scan window, and a point that reached
    materially less time than the furthest one is reported INCOMPLETE instead
    of contributing ratios.
    """
    rows_b = load(baseline)
    rows_p = [load(point) for point in points]
    window = max((reached_us(rows) for rows in rows_p), default=0.0)
    if window <= 0.0:
        print("no scan point has any usable rows -- nothing to compare")
        return 1
    rows_b_win = [row for row in rows_b
                  if (lambda t: t is not None and t <= window + 1e-9)(
                      _time_us_or_none(row))]
    print(f"baseline: {baseline.name} ({len(rows_b)} rows, "
          f"{reached_us(rows_b):.1f} us; truncated to the {window:.1f} us "
          f"scan window for comparison)")
    print("\nNo roulette-match precondition: changing sigma changes how the")
    print("population evolves, so differing roulette is expected here.\n")
    header = f"{'observable':<46}{'baseline':>14}"
    complete = []
    for point, rows in zip(points, rows_p):
        got = reached_us(rows)
        ok = got >= 0.95 * window
        complete.append(ok)
        if not ok:
            print(f"  {point.name}: INCOMPLETE -- reached {got:.2f} of "
                  f"{window:.2f} us; ratios suppressed")
        header += f"{point.name[:13]:>14}"
    print(header)
    for column, how in SCREENING:
        base = extreme(rows_b_win, column, how)
        if base is None:
            print(f"  {column + ' (' + how + ')':<44}{'ABSENT':>14}")
            continue
        line = f"  {column + ' (' + how + ')':<44}{base:>14.6g}"
        for rows, ok in zip(rows_p, complete):
            value = extreme(rows, column, how) if ok else None
            label = "INCOMPLETE" if not ok else "ABSENT"
            line += ("{:>14}".format(label) if value is None
                     else f"{value / base if base else float('nan'):>13.3f}x")
        print(line)
    print("\nRatios are point/baseline over the SAME time window. Sensitivity")
    print("is the SPREAD across points; a knob whose column barely moves is")
    print("not what sets the screening.")
    return 0 if all(complete) else 1


def _time_us_or_none(row: dict[str, str]) -> float | None:
    try:
        return float(row["time_s"]) * 1e6
    except (KeyError, ValueError, TypeError):
        return None


def main() -> int:
    if len(sys.argv) < 3:
        print(__doc__)
        return 2
    mode = sys.argv[1]
    if mode == "split":
        return report_split(Path(sys.argv[2]))
    if mode == "scan":
        return report_scan(Path(sys.argv[2]), [Path(a) for a in sys.argv[3:]])
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main())
