#!/usr/bin/env python3
"""Local coupling-deck byte gate.

Replays the tiny native coupling deck (the same 7,000,000-electron deck the
OLIVIA build job runs) through a locally built app_rz and, given a baseline
directory, byte-compares the reduced diagnostic and the C&D plane-flux CSV.
This codifies the operator-side "Byte gate: IDENTICAL" procedure used for
the 2026-07-26 D1-D10 refactor series: any refactor of the live transport,
gather, seed, or diagnostic paths must leave both CSVs byte-for-byte
unchanged.

Usage:
  rrea_local_byte_gate.py --exe <app_rz> --repo <repo_root> --out <run_dir>
                          [--baseline <prior_out_dir>]

Without --baseline the run only captures (use it once at the pre-change
HEAD); with --baseline it exits nonzero unless every compared file is
identical.
"""

from __future__ import annotations

import argparse
import filecmp
import pathlib
import subprocess
import sys

DECK_RELATIVE = "cases/rrea/amrex_smoke/rrea_enabled/inputs"
SCHEDULE_RELATIVE = "cases/rrea/amrex_smoke/rrea_enabled/three_seed_schedule.csv"
COMPARED_FILES = ("rrea_reduced.csv", "rrea_cd_plane_flux.csv")


def deck_geometry(deck_path: pathlib.Path) -> tuple[float, float, float, float]:
    prob_lo = prob_hi = None
    for line in deck_path.read_text().splitlines():
        stripped = line.split("#", 1)[0].strip()
        if stripped.startswith("geometry.prob_lo"):
            prob_lo = [float(v) for v in stripped.split("=", 1)[1].split()]
        elif stripped.startswith("geometry.prob_hi"):
            prob_hi = [float(v) for v in stripped.split("=", 1)[1].split()]
    if prob_lo is None or prob_hi is None:
        raise SystemExit(f"deck {deck_path} does not define geometry.prob_lo/hi")
    return prob_lo[0], prob_hi[0], prob_lo[1], prob_hi[1]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", required=True, help="path to the app_rz binary")
    parser.add_argument("--repo", required=True, help="repository root")
    parser.add_argument("--out", required=True, help="run/output directory")
    parser.add_argument("--baseline", help="prior --out directory to byte-compare against")
    args = parser.parse_args()

    repo = pathlib.Path(args.repo).resolve()
    out = pathlib.Path(args.out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    deck = repo / DECK_RELATIVE
    schedule = repo / SCHEDULE_RELATIVE
    for required in (deck, schedule):
        if not required.is_file():
            raise SystemExit(f"missing deck input: {required}")

    r_lo, r_hi, z_lo, z_hi = deck_geometry(deck)
    # One plane at mid-z (strictly inside the axial domain) and a core
    # radius at half the radial extent (inside (prob_lo, prob_hi]) so the
    # C&D plane path is exercised and passes the coupling's validation.
    plane_z = 0.5 * (z_lo + z_hi)
    core_radius = 0.5 * (r_hi - r_lo)

    command = [
        str(pathlib.Path(args.exe).resolve()),
        str(deck),
        f"rrea.seed_schedule_path={schedule}",
        f"rrea_electrons.source_schedule_file={schedule}",
        f"rrea.output_dir={out}",
        f"rrea.cd_plane_z_m={plane_z!r}",
        "rrea.cd_plane_output_interval_s=1.0e-9",
        f"rrea.cd_plane_core_radius_m={core_radius!r}",
    ]
    print("byte gate run:", " ".join(command), flush=True)
    result = subprocess.run(command, cwd=out)
    if result.returncode != 0:
        raise SystemExit(f"deck run failed with exit code {result.returncode}")

    for name in COMPARED_FILES:
        artifact = out / name
        if not artifact.is_file() or artifact.stat().st_size == 0:
            raise SystemExit(f"deck run did not write {artifact}")
        if sum(1 for _ in artifact.open()) < 2:
            raise SystemExit(f"{artifact} has no data row")

    if not args.baseline:
        print(f"baseline captured in {out}")
        return 0

    baseline = pathlib.Path(args.baseline).resolve()
    failures = []
    for name in COMPARED_FILES:
        reference = baseline / name
        if not reference.is_file():
            raise SystemExit(f"baseline is missing {reference}")
        identical = filecmp.cmp(reference, out / name, shallow=False)
        print(f"{name}: {'IDENTICAL' if identical else 'DIFFERS'}")
        if not identical:
            failures.append(name)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
