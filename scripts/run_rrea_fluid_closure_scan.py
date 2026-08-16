#!/usr/bin/env python3
"""Phase 4: run the fluid-closure sensitivity points, one knob at a time.

Each point moves exactly ONE coefficient off the shipped baseline, so a
difference in screening is attributable. The values are not arbitrary: each is
an endpoint someone published or that the Phase 1/1b derivation produced, so a
point that moves the answer tells you which reference matters.

The ion point is not optional. Before the re-anchor, ions carried ~65% of
sigma; a scan over the two electron knobs alone would have measured a third of
the closure and called it the whole thing.

    python scripts/run_rrea_fluid_closure_scan.py --warpx-exe ... --run-root ...
    python scripts/run_rrea_fluid_closure_scan.py --list
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
DRIVER = REPO / "scripts" / "run_rrea_profiled_video_capture.py"

# (name, driver flag, value, why this value and not another)
POINTS = (
    ("nu3_lo", "--attachment-nu3-stp-s", 1.0e7,
     "bottom of the de Urquijo-derived 1.0-1.8e7 band"),
    ("nu3_hi", "--attachment-nu3-stp-s", 1.89e7,
     "Dwyer & Cummer central value, independent of de Urquijo"),
    ("mu_e_hi", "--electron-reduced-mobility-stp-m2-per-vs", 0.086,
     "Dutton W_M at 10 Td, the top of the measured band"),
    ("ion_mu_neg", "--negative-ion-reduced-mobility-stp-m2-per-vs", 2.1e-4,
     "Dwyer & Cummer's value; ours is 10% low (Cobine 1941)"),
)


def command(args: argparse.Namespace, name: str, flag: str, value: float) -> list[str]:
    out = args.run_root / f"scan_{name}"
    return [
        sys.executable, str(DRIVER),
        "--warpx-exe", str(args.warpx_exe),
        "--run-root", str(args.run_root),
        "--output-dir", str(out),
        # Each point keeps its OWN checkpoint namespace. The driver default is
        # output_dir.parent/chk, which the baseline also uses -- shared with
        # keep-2 rotation, the baseline's high-step checkpoints would outrank
        # and delete every scan checkpoint ~60 s after it settles, leaving each
        # 2.6-day point effectively checkpointless.
        "--checkpoint-prefix", str(out / "chk"),
        "--overwrite-output",
        "--manifest", str(args.manifest),
        "--manifest-sha256", args.manifest_sha256,
        "--e0-peak-kv-per-m", "125.0",
        "--domain-radius-m", "10000.0",
        "--dt-s", "2.5e-9",
        # 20 us, not 10: the first collapse rebounds, so a 10 us window reads
        # the transient's phase rather than the screening amplitude.
        "--stop-time-s", "2.0e-5",
        "--checkpoint-interval", "120",
        # v14's production normalization (profile e125_200us_10km). The
        # capture_defaults fallback is 1e14 -- 100x heavier -- and screening
        # is nonlinear in the seed, so omitting this flag silently changes
        # the physics timeline (it cost the first baseline attempt).
        "--injected-real-electrons", repr(args.injected_real_electrons),
        # The re-anchored closure stiffens the operator until the ENGINE
        # DEFAULTS abort (`MLMG failed`, t=8.5 us, rtol 1e-10 / atol 1e-12 /
        # budget 200 / bottom 20). Every point must inherit the solver
        # configuration the baseline survived on, so these are explicit and
        # default to that set rather than to the engine's.
        "--poisson-relative-tolerance", repr(args.poisson_relative_tolerance),
        "--poisson-absolute-tolerance", repr(args.poisson_absolute_tolerance),
        "--poisson-max-mg-iterations", str(args.poisson_max_mg_iterations),
        "--poisson-max-bottom-iterations",
        str(args.poisson_max_bottom_iterations),
        "--launcher", "mpiexec",
        "--ranks", str(args.ranks),
        "--cpus-per-rank", "1",
        "--omp-threads", "1",
        flag, repr(value),
    ]


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--warpx-exe", type=Path)
    parser.add_argument("--run-root", type=Path)
    parser.add_argument("--manifest", type=Path)
    parser.add_argument("--manifest-sha256")
    parser.add_argument("--ranks", type=int, default=12)
    # Defaults are the solver set the baseline survived on, NOT the engine
    # defaults (which abort at t=8.5 us under the re-anchored closure).
    parser.add_argument("--poisson-relative-tolerance", type=float,
                        default=1e-9)
    parser.add_argument("--poisson-absolute-tolerance", type=float,
                        default=1e-11)
    parser.add_argument("--poisson-max-mg-iterations", type=int, default=1000)
    parser.add_argument("--poisson-max-bottom-iterations", type=int,
                        default=200)
    parser.add_argument("--injected-real-electrons", type=float, default=1e12)
    parser.add_argument("--list", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()

    if args.list or args.dry_run:
        for name, flag, value, why in POINTS:
            print(f"{name:<12} {flag} {value:<10g}  {why}")
            if args.dry_run and args.run_root:
                print("   " + " ".join(command(args, name, flag, value)))
        return 0
    missing = [n for n in ("warpx_exe", "run_root", "manifest", "manifest_sha256")
               if getattr(args, n) is None]
    if missing:
        parser.error("missing required: " + ", ".join(missing))

    failed = []
    for name, flag, value, why in POINTS:
        print(f"\n=== {name}: {flag} {value:g} ({why}) ===", flush=True)
        result = subprocess.run(command(args, name, flag, value), check=False)
        if result.returncode != 0:
            # Keep going: one failed point should not cost the others, and a
            # partial scan still bounds the sensitivity.
            print(f"POINT FAILED: {name} (exit {result.returncode})", flush=True)
            failed.append(name)
    if failed:
        print(f"\nSCAN INCOMPLETE: {len(failed)} of {len(POINTS)} points "
              f"failed ({', '.join(failed)})", flush=True)
    return len(failed)


if __name__ == "__main__":
    raise SystemExit(main())
