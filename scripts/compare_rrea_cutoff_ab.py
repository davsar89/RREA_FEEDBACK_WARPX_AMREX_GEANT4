#!/usr/bin/env python3
"""Compare a transport-cutoff A/B pair against the pre-stated acceptance set.

The control leg alone answers the sizing question -- N_kinetic_e_ge_100keV_real
and N_positron_ge_100keV_real make the near-cutoff band a one-run measurement,
so the band fraction is read from the control, not from the difference.  The
treatment leg is only needed for the physics tolerances below.

Usage:
    python scripts/compare_rrea_cutoff_ab.py <control_dir> <treatment_dir> [band_since_s]
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

# Pre-stated acceptance set.  Each entry is (column, relative tolerance).
# Deliberately small: |M| is unavailable under this run profile and is not
# cutoff-neutral anyway, and the escaping-photon proxies have no first-order
# channel to the band (sub-50-keV electrons emit no tracked brems at all).
ACCEPTANCE = (
    ("N_kinetic_e_ge_1MeV_real", 0.01),   # only cutoff-independent selection
    ("total_S_positive_ion", 0.005),      # analytic prediction: 1.87e-4 bias
    ("N_pos_real", 0.005),
    ("N_positron_real", 0.02),            # the gate-exempt population
    ("positron_created_weight", 0.02),
    ("photon_created_weight", 0.02),      # 511 keV feedback channel
    ("field_fraction_mean_accel_region", 0.02),
)

# Both legs must roulette identically or they are not comparable populations.
PRECONDITION = ("resample_thin_rounds", "resample_killed_weight")


def load(directory: Path) -> list[dict[str, str]]:
    with (directory / "rrea_reduced.csv").open(newline="") as handle:
        return list(csv.DictReader(handle))


def value(row: dict[str, str], column: str) -> float:
    return float(row[column])


def band_fraction(rows: list[dict[str, str]], since_s: float) -> None:
    """The sizing measurement: weight below 100 keV, from the control alone."""
    print(f"\n=== sub-100-keV band, control leg, t >= {since_s * 1e6:g} us ===")
    print(f"{'t (us)':>8}  {'electron in-band':>18}  {'positron in-band':>18}")
    worst_e = worst_p = 0.0
    for row in rows:
        if float(row["time_s"]) < since_s:
            continue
        total_e = value(row, "N_kinetic_e_real")
        total_p = value(row, "N_positron_real")
        frac_e = (total_e - value(row, "N_kinetic_e_ge_100keV_real")) / total_e if total_e else 0.0
        frac_p = (total_p - value(row, "N_positron_ge_100keV_real")) / total_p if total_p else 0.0
        worst_e, worst_p = max(worst_e, frac_e), max(worst_p, frac_p)
        print(f"{float(row['time_s']) * 1e6:8.3f}  {frac_e * 100:17.3f}%  {frac_p * 100:17.3f}%")
    print(f"peak: electrons {worst_e * 100:.3f}%, positrons {worst_p * 100:.3f}%")


def sign_stability(control: list[dict[str, str]], treatment: list[dict[str, str]],
                   skip: int) -> None:
    """Whether a difference is systematic, not how big it is at one step.

    Two legs at different cutoffs consume different RNG draws, so a final-step
    delta on a single realization says little.  What does discriminate is the
    SIGN across intervals: symmetric noise flips it, a real shift does not.
    An all-same-sign run of n intervals has probability 2^-(n-1) under a
    symmetric null, which is what settled the 2026-07-30 cutoff verdict.
    """
    print(f"\n=== sign of (treatment - control), intervals {skip}+ ===")
    for column, _ in ACCEPTANCE:
        if column not in control[0]:
            continue
        signs = ""
        for row_c, row_t in list(zip(control, treatment))[skip:]:
            delta = value(row_t, column) - value(row_c, column)
            signs += "+" if delta > 0 else ("-" if delta < 0 else "0")
        n = len(signs)
        run = max(signs.count("+"), signs.count("-"))
        verdict = "SYSTEMATIC" if run == n and n >= 10 else "mixed"
        odds = f"  p={2.0 ** -(n - 1):.2g} under a symmetric null" if verdict[0] == "S" else ""
        print(f"  {column:<34} {signs}")
        print(f"  {'':<34} +{signs.count('+')} -{signs.count('-')}  {verdict}{odds}")


def compare(control: list[dict[str, str]], treatment: list[dict[str, str]]) -> int:
    if len(control) != len(treatment):
        print(f"row counts differ ({len(control)} vs {len(treatment)}); not comparable")
        return 1
    last_c, last_t = control[-1], treatment[-1]

    print("\n=== validity precondition ===")
    void = False
    for column in PRECONDITION:
        if column not in last_c:
            # A precondition that cannot be evaluated is not a satisfied one.
            print(f"  {column:<34} ABSENT -> A/B VOID "
                  "(population policy is not adaptive_resample_v1)")
            void = True
            continue
        a, b = value(last_c, column), value(last_t, column)
        ok = a == b
        void = void or not ok
        print(f"  {column:<34} {a:>14.6g} {b:>14.6g}  {'match' if ok else 'DIFFER -> A/B VOID'}")

    print("\n=== acceptance set (final step) ===")
    failures = 0
    for column, tolerance in ACCEPTANCE:
        if column not in last_c:
            print(f"  {column:<34} ABSENT")
            failures += 1
            continue
        a, b = value(last_c, column), value(last_t, column)
        rel = abs(b - a) / abs(a) if a else (0.0 if b == 0 else float("inf"))
        ok = rel <= tolerance
        failures += not ok
        print(f"  {column:<34} {a:>14.6g} {b:>14.6g} {rel * 100:8.3f}% "
              f"(<= {tolerance * 100:g}%)  {'ok' if ok else 'FAIL'}")
    return failures + void


def args_since_s() -> float:
    """Start of the band-census window; the default clears e125 positron onset."""
    return float(sys.argv[3]) if len(sys.argv) > 3 else 2.6e-6


def main() -> int:
    if len(sys.argv) not in (3, 4):
        print(__doc__)
        return 2
    control, treatment = (Path(a) for a in sys.argv[1:3])
    rows_c, rows_t = load(control), load(treatment)
    print(f"control:   {control.name}  ({len(rows_c)} rows)")
    print(f"treatment: {treatment.name}  ({len(rows_t)} rows)")
    band_fraction(rows_c, since_s=args_since_s())
    sign_stability(rows_c, rows_t, skip=10)
    failures = compare(rows_c, rows_t)
    print(f"\n{'ACCEPTED' if failures == 0 else f'{failures} CHECK(S) FAILED'}")
    return 0 if failures == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
