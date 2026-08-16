#!/usr/bin/env python3
"""Report when a capture's macro population stops growing, and the rate there.

Saturation is not an event the engine signals: the population simply plateaus
under roulette, so the throughput number worth quoting (seconds per step at a
settled population) can only be read after the fact. This polls the reduced
CSV and says when that has happened, so a long run does not have to be
watched by hand.

    python scripts/watch_rrea_population_plateau.py <run_dir> [--once]
"""

from __future__ import annotations

import argparse
import csv
import time
from pathlib import Path

WINDOW = 12          # rows per half of the comparison
GROWTH_PLATEAU = 0.02  # <2% growth between halves counts as settled
POLL_S = 300.0


def population_series(run_dir: Path) -> list[tuple[int, float, int]]:
    """(step, time_s, macros) from the reduced CSV, oldest first.

    Tolerates a torn final row: the engine appends through a buffered stream,
    so a poll can land mid-write and read a truncated row (missing columns
    parse as None). A watcher crash here is not harmless -- the Phase 4
    chainer would take the exit as "target reached" and kill the run.
    """
    path = run_dir / "rrea_reduced.csv"
    if not path.is_file():
        return []
    series = []
    with path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            try:
                series.append((int(row["step"]), float(row["time_s"]),
                               int(row["native_seed_particle_count"])))
            except (KeyError, ValueError, TypeError):
                continue
    return series


def roulette_fired(run_dir: Path) -> int:
    """Total roulette/thin events so far.

    A flat population alone is not saturation -- it also looks flat before the
    avalanche takes off. Saturation is the CEILING being enforced, so require
    the resample ledger to show roulette actually firing.
    """
    path = run_dir / "rrea_reduced.csv"
    if not path.is_file():
        return 0
    total = 0
    with path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            for key in ("resample_thin_rounds", "resample_killed_count"):
                try:
                    total += int(float(row.get(key) or 0))
                except ValueError:
                    pass
    return total


def elapsed_wall_s(run_dir: Path) -> float:
    """Wall time of the RUN, from its own files -- not of this watcher.

    The walk races the driver's checkpoint-rotation thread, which rmtrees
    whole checkpoint dirs every 60 s tick; a file vanishing between listing
    and stat() must not kill the watcher (see population_series).
    """
    stamps = []
    try:
        for p in run_dir.rglob("*"):
            try:
                if p.is_file():
                    stamps.append(p.stat().st_mtime)
            except OSError:
                continue
    except OSError:
        pass
    return max(stamps) - min(stamps) if len(stamps) > 1 else 0.0


def plateau_growth(series: list[tuple[int, float, int]]) -> float | None:
    """Relative growth of the population CEILING between two windows.

    Compares the max of each window, not the mean. Once roulette engages the
    population sawtooths hard -- measured 2026-08-15 it cycled 690k <-> 1.20M
    every few rows -- so a mean-vs-mean test swings wildly and reported +247%
    growth on a run that was plainly saturated. The ceiling is the quantity
    that actually settles, because it is the one roulette is enforcing.
    """
    if len(series) < 2 * WINDOW:
        return None
    recent = max(macros for _, _, macros in series[-WINDOW:])
    before = max(macros for _, _, macros in series[-2 * WINDOW:-WINDOW])
    return (recent - before) / before if before else None


def settled(growth: float | None, roulette: int) -> bool:
    """Saturation = population flat AND the ceiling actually being enforced."""
    return growth is not None and growth < GROWTH_PLATEAU and roulette > 0


def report(series, growth: float | None, roulette: int, wall_s: float) -> str:
    step, sim_s, macros = series[-1]
    lines = [
        f"step {step}  t={sim_s * 1e6:.2f} us  macros={macros}",
        f"  growth over last {WINDOW} rows : "
        + ("(need more rows)" if growth is None else f"{growth * 100:+.1f}%"),
        f"  roulette events so far      : {roulette}",
    ]
    if wall_s > 0:
        lines.append(
            f"  run wall {wall_s / 3600:.2f} h -> {sim_s * 1e6 / (wall_s / 3600):.2f}"
            f" us/h, {wall_s / step:.2f} s/step  (AVERAGED over the whole run, so"
            " it flatters while the population is still small)")
    if settled(growth, roulette):
        lines.append("  SATURATED: population flat and roulette firing -- read"
                     " s/step from here for the OLIVIA comparison.")
    elif growth is not None and growth < GROWTH_PLATEAU:
        lines.append("  flat but roulette has NOT fired: this is the pre-avalanche"
                     " lull, not saturation.")
    return "\n".join(lines)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("run_dir", type=Path)
    parser.add_argument("--once", action="store_true")
    parser.add_argument(
        "--until-us", type=float, default=None,
        help=("Exit 0 when simulated time reaches this many microseconds, "
              "instead of when the population saturates. Use it to gate on a "
              "physics landmark -- the |M| peak sat near 76 us in v14."),
    )
    parser.add_argument(
        "--stale-after-s", type=float, default=7200.0,
        help=("Exit 2 if the reduced CSV stops advancing for this long -- the "
              "run is dead (MLMG abort, OOM, host reboot) and waiting for a "
              "target it can no longer reach would hang a chained sequence "
              "silently for weeks. Default 2 h: a healthy saturated run "
              "writes a row every ~25 min, so this trips only at >4x that. "
              "0 disables."),
    )
    args = parser.parse_args()
    last_progress = (None, time.monotonic())
    while True:
        series = population_series(args.run_dir)
        if not series:
            print("no reduced CSV yet", flush=True)
        else:
            growth = plateau_growth(series)
            roulette = roulette_fired(args.run_dir)
            print(report(series, growth, roulette, elapsed_wall_s(args.run_dir)),
                  flush=True)
            reached_us = series[-1][1] * 1e6
            if args.until_us is not None:
                if reached_us >= args.until_us:
                    print(f"REACHED {args.until_us:g} us", flush=True)
                    return 0
            elif settled(growth, roulette):
                return 0
            if series[-1][0] != last_progress[0]:
                last_progress = (series[-1][0], time.monotonic())
        stale_s = time.monotonic() - last_progress[1]
        if args.stale_after_s and stale_s > args.stale_after_s:
            print(f"RUN STALLED: no new reduced-CSV row for {stale_s:.0f} s "
                  f"(limit {args.stale_after_s:g}); last step "
                  f"{last_progress[0]}. Exiting 2 -- the run is dead, not "
                  f"slow.", flush=True)
            return 2
        if args.once:
            return 1
        time.sleep(POLL_S)


if __name__ == "__main__":
    raise SystemExit(main())
