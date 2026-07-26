#!/usr/bin/env python3
"""Verify the frozen schema-6 transport bundle against its own SHA256SUMS.txt.

This is the whole of what the retired certificate program actually protected
against: a corrupted or swapped table file. It is rare, but it is the one
failure mode where the consequence is silently wrong physics rather than a loud
error, so it is worth fifteen lines.

Everything else that program bound -- executable, cmake cache, build log,
compiler identity, module environment, prepared-source inventory, the eight
runtime Python files -- was pre-authorising a binary. The engine already
re-hashes this manifest and every table it loads on every single run, in C++,
before any physics runs, so that authorisation was redundant at the only moment
it mattered.

Exit 0 if the bundle matches, 1 with the offending paths if not.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from rrea_file_integrity import sha256_file

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_BUNDLE = ROOT / "rrea_transport_tables" / "schema6" / "production"


def verify(bundle: Path) -> list[str]:
    """Return a list of problems; empty means the bundle is intact."""
    sums = bundle / "SHA256SUMS.txt"
    if not sums.is_file():
        return [f"missing {sums}"]

    problems: list[str] = []
    listed: set[Path] = set()
    for line_number, line in enumerate(
        sums.read_text(encoding="utf-8").splitlines(), start=1
    ):
        line = line.strip()
        if not line:
            continue
        try:
            digest, relative = line.split(None, 1)
        except ValueError:
            problems.append(f"{sums}:{line_number}: unparseable line")
            continue
        target = bundle / relative.strip()
        listed.add(target.resolve())
        if not target.is_file():
            problems.append(f"missing: {relative.strip()}")
            continue
        observed = sha256_file(target)
        if observed != digest:
            problems.append(
                f"digest mismatch: {relative.strip()}\n"
                f"  recorded {digest}\n  observed {observed}"
            )

    # An extra file is as much a provenance break as a modified one: it means
    # the bundle is not the thing that was frozen.
    listed.add(sums.resolve())
    for path in sorted(bundle.rglob("*")):
        if path.is_file() and path.resolve() not in listed:
            problems.append(f"unlisted file present: {path.relative_to(bundle)}")
    return problems


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bundle", type=Path, default=DEFAULT_BUNDLE)
    args = parser.parse_args()

    if not args.bundle.is_dir():
        print(f"bundle not present: {args.bundle}", file=sys.stderr)
        return 1
    problems = verify(args.bundle)
    for problem in problems:
        print(problem, file=sys.stderr)
    if problems:
        print(f"FAIL {len(problems)} problem(s) in {args.bundle}", file=sys.stderr)
        return 1
    print(f"ok {args.bundle}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
