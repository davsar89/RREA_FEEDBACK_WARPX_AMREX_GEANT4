"""Summarize a no-field MCC run as a stopping/range sanity check."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np


ME_C2_EV = 510_998.95


def require_openpmd_viewer():
    try:
        from openpmd_viewer import OpenPMDTimeSeries
    except ImportError as exc:
        raise SystemExit(
            "openpmd_viewer is not installed. Install openpmd-viewer in the "
            "same environment used for WarpX analysis."
        ) from exc
    return OpenPMDTimeSeries


def kinetic_ev(ux: np.ndarray, uy: np.ndarray, uz: np.ndarray) -> np.ndarray:
    return ME_C2_EV * (np.sqrt(1.0 + ux * ux + uy * uy + uz * uz) - 1.0)


def weighted_quantile(values: np.ndarray, weights: np.ndarray, quantile: float) -> float:
    if values.size == 0:
        return float("nan")
    order = np.argsort(values)
    values = values[order]
    weights = weights[order]
    cumulative = np.cumsum(weights)
    cutoff = quantile * cumulative[-1]
    return float(values[np.searchsorted(cumulative, cutoff, side="left")])


def summarize_frame(iteration: int, time_s: float, arrays: tuple[np.ndarray, ...]) -> dict:
    ux, uy, uz, x, y, z, w = arrays
    if ux.size == 0:
        return {
            "iteration": iteration,
            "time_s": time_s,
            "particle_count": 0,
            "weighted_count": 0.0,
            "mean_energy_eV": "",
            "median_energy_eV": "",
            "p90_energy_eV": "",
            "mean_z_m": "",
            "max_z_m": "",
            "rms_radius_m": "",
        }

    energy = kinetic_ev(ux, uy, uz)
    radius2 = x * x + y * y
    return {
        "iteration": iteration,
        "time_s": time_s,
        "particle_count": int(ux.size),
        "weighted_count": float(np.sum(w)),
        "mean_energy_eV": float(np.average(energy, weights=w)),
        "median_energy_eV": weighted_quantile(energy, w, 0.5),
        "p90_energy_eV": weighted_quantile(energy, w, 0.9),
        "mean_z_m": float(np.average(z, weights=w)),
        "max_z_m": float(np.max(z)),
        "rms_radius_m": float(np.sqrt(np.average(radius2, weights=w))),
    }


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("diag_path", type=Path, help="Path to no-field diags/diag1")
    parser.add_argument("--species", default="electrons")
    parser.add_argument("--output-csv", type=Path, default=Path("results/no_field_stopping.csv"))
    parser.add_argument(
        "--summary-json", type=Path, default=Path("results/no_field_stopping_summary.json")
    )
    args = parser.parse_args()

    OpenPMDTimeSeries = require_openpmd_viewer()
    ts = OpenPMDTimeSeries(str(args.diag_path))
    rows: list[dict] = []

    for iteration, time_s in zip(ts.iterations, ts.t):
        try:
            arrays = ts.get_particle(
                ["ux", "uy", "uz", "x", "y", "z", "w"],
                species=args.species,
                iteration=int(iteration),
                plot=False,
            )
        except Exception:
            continue
        rows.append(summarize_frame(int(iteration), float(time_s), arrays))

    args.output_csv.parent.mkdir(parents=True, exist_ok=True)
    args.summary_json.parent.mkdir(parents=True, exist_ok=True)
    write_csv(args.output_csv, rows)

    nonempty = [row for row in rows if row["particle_count"]]
    first = nonempty[0] if nonempty else None
    last = nonempty[-1] if nonempty else None
    summary = {
        "frames": len(rows),
        "nonempty_frames": len(nonempty),
        "initial": first or {},
        "last_nonempty": last or {},
        "final_frame": rows[-1] if rows else {},
    }
    if first and last:
        initial_energy = float(first["mean_energy_eV"])
        last_energy = float(last["mean_energy_eV"])
        summary.update(
            {
                "mean_energy_loss_eV": initial_energy - last_energy,
                "mean_energy_retained_fraction": last_energy / initial_energy
                if initial_energy > 0.0
                else "",
                "mean_z_advance_m": float(last["mean_z_m"]) - float(first["mean_z_m"]),
                "max_z_reached_m": max(float(row["max_z_m"]) for row in nonempty),
                "weighted_count_change": float(last["weighted_count"])
                - float(first["weighted_count"]),
            }
        )

    args.summary_json.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {args.output_csv}")
    print(f"Wrote {args.summary_json}")
    if first and last:
        print("Initial mean energy [eV]:", first["mean_energy_eV"])
        print("Last nonempty mean energy [eV]:", last["mean_energy_eV"])
        print("Max z reached [m]:", summary["max_z_reached_m"])


if __name__ == "__main__":
    main()
