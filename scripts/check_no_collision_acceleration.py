"""Check a no-collision WarpX run against analytic relativistic acceleration."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import numpy as np

from rrea_common import normalized_u_from_kinetic_ev


QE = 1.602176634e-19
ME = 9.1093837139e-31
CLIGHT = 299_792_458.0


def require_openpmd_viewer():
    try:
        from openpmd_viewer import OpenPMDTimeSeries
    except ImportError as exc:
        raise SystemExit(
            "openpmd_viewer is not installed. Install openpmd-viewer in the "
            "same environment used for WarpX analysis."
        ) from exc
    return OpenPMDTimeSeries


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("diag_path", type=Path, help="Path to no-collision diags/diag1")
    parser.add_argument("--efield-v-per-m", type=float, default=8.0e5)
    parser.add_argument("--initial-energy-ev", type=float, default=100_000.0)
    parser.add_argument("--species", default="electrons")
    parser.add_argument("--output", type=Path, default=Path("results/no_collision_check.csv"))
    args = parser.parse_args()

    OpenPMDTimeSeries = require_openpmd_viewer()
    ts = OpenPMDTimeSeries(str(args.diag_path))
    u0 = normalized_u_from_kinetic_ev(args.initial_energy_ev)
    du_dt = QE * abs(args.efield_v_per_m) / (ME * CLIGHT)
    rows = []
    max_abs_err = 0.0

    for iteration, time_s in zip(ts.iterations, ts.t):
        uz, w = ts.get_particle(
            ["uz", "w"], species=args.species, iteration=iteration, plot=False
        )
        if uz.size == 0:
            continue
        mean_uz = float(np.average(uz, weights=w))
        expected = u0 + du_dt * float(time_s)
        abs_err = abs(mean_uz - expected)
        max_abs_err = max(max_abs_err, abs_err)
        rows.append(
            {
                "iteration": int(iteration),
                "time_s": float(time_s),
                "mean_uz": mean_uz,
                "expected_uz": expected,
                "abs_error": abs_err,
            }
        )

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    print(f"Wrote {args.output}")
    print(f"Max absolute uz error: {max_abs_err:.6e}")


if __name__ == "__main__":
    main()
