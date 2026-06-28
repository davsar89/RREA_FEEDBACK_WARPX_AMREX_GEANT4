"""Make a 3x3 x-z snapshot plate of electron population evolution."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import numpy as np


def require_openpmd_viewer():
    try:
        from openpmd_viewer import OpenPMDTimeSeries
    except ImportError as exc:
        raise SystemExit(
            "openpmd_viewer is not installed. Install openpmd-viewer in the "
            "same environment used for WarpX analysis."
        ) from exc
    return OpenPMDTimeSeries


def weighted_count(ts, species: str, iteration: int) -> float:
    try:
        (w,) = ts.get_particle(["w"], species=species, iteration=iteration, plot=False)
    except Exception:
        return 0.0
    return float(np.sum(w)) if w.size else 0.0


def select_log_population_frames(
    iterations: np.ndarray, times: np.ndarray, counts: np.ndarray, n_frames: int
) -> list[int]:
    positive = counts > 0.0
    if np.count_nonzero(positive) <= n_frames:
        return list(np.flatnonzero(positive))

    first = int(np.flatnonzero(positive)[0])
    last = int(np.flatnonzero(positive)[-1])
    start = max(float(counts[first]), 1.0)
    stop = max(float(counts[last]), start)
    targets = np.geomspace(start, stop, n_frames)

    selected = [first]
    for target in targets[1:-1]:
        distance = np.abs(np.log(np.maximum(counts, 1.0)) - np.log(target))
        order = np.argsort(distance)
        for candidate in order:
            candidate = int(candidate)
            if candidate not in selected and positive[candidate]:
                selected.append(candidate)
                break
    selected.append(last)

    selected = sorted(set(selected), key=lambda idx: times[idx])
    if len(selected) < n_frames:
        remaining = [
            int(idx)
            for idx in np.linspace(first, last, n_frames * 3, dtype=int)
            if int(idx) not in selected and positive[int(idx)]
        ]
        selected.extend(remaining[: n_frames - len(selected)])
        selected = sorted(set(selected), key=lambda idx: times[idx])

    return selected[:n_frames]


def write_selected_csv(
    path: Path,
    selected: list[int],
    iterations: np.ndarray,
    times: np.ndarray,
    counts: np.ndarray,
) -> None:
    rows = [
        {
            "panel": i + 1,
            "iteration": int(iterations[idx]),
            "time_s": float(times[idx]),
            "weighted_electron_count": float(counts[idx]),
        }
        for i, idx in enumerate(selected)
    ]
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("diag_path", type=Path, help="Path to openPMD diag1")
    parser.add_argument("--species", default="electrons")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--selected-csv", type=Path, default=None)
    parser.add_argument("--n-frames", type=int, default=9)
    parser.add_argument("--zmin-m", type=float, default=0.0)
    parser.add_argument("--zmax-m", type=float, default=1000.0)
    parser.add_argument("--xmin-m", type=float, default=-50.0)
    parser.add_argument("--xmax-m", type=float, default=50.0)
    parser.add_argument("--z-bins", type=int, default=100)
    parser.add_argument("--x-bins", type=int, default=80)
    args = parser.parse_args()

    OpenPMDTimeSeries = require_openpmd_viewer()
    ts = OpenPMDTimeSeries(str(args.diag_path))
    iterations = np.array([int(it) for it in ts.iterations])
    times = np.array(ts.t, dtype=float)
    counts = np.array(
        [weighted_count(ts, args.species, int(it)) for it in iterations], dtype=float
    )

    selected = select_log_population_frames(iterations, times, counts, args.n_frames)
    if len(selected) == 0:
        raise SystemExit("No non-empty electron frames found.")

    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm

    snapshots = []
    max_bin_count = 1.0
    z_edges = np.linspace(args.zmin_m, args.zmax_m, args.z_bins + 1)
    x_edges = np.linspace(args.xmin_m, args.xmax_m, args.x_bins + 1)

    for idx in selected:
        iteration = int(iterations[idx])
        try:
            x, z, w = ts.get_particle(
                ["x", "z", "w"], species=args.species, iteration=iteration, plot=False
            )
        except Exception:
            x = np.array([])
            z = np.array([])
            w = np.array([])
        hist, _, _ = np.histogram2d(z, x, bins=[z_edges, x_edges], weights=w)
        max_bin_count = max(max_bin_count, float(np.max(hist)) if hist.size else 1.0)
        snapshots.append((idx, x, z, hist))

    rows = int(np.ceil(args.n_frames / 3))
    fig, axes = plt.subplots(rows, 3, figsize=(13.8, 10.0), dpi=180, sharex=True, sharey=True)
    axes_flat = np.ravel(axes)
    norm = LogNorm(vmin=1.0, vmax=max_bin_count)

    for panel, ax in enumerate(axes_flat):
        if panel >= len(snapshots):
            ax.axis("off")
            continue
        idx, x, z, hist = snapshots[panel]
        mesh = ax.pcolormesh(z_edges, x_edges, hist.T, cmap="magma", norm=norm, shading="auto")
        if counts[idx] <= 250:
            ax.scatter(z, x, s=8, c="#7df9ff", linewidths=0.0, alpha=0.8)
        ax.set_title(
            f"t = {times[idx] * 1e6:.2f} us | N = {counts[idx]:.0f}",
            fontsize=9,
        )
        ax.set_xlim(args.zmin_m, args.zmax_m)
        ax.set_ylim(args.xmin_m, args.xmax_m)
        ax.grid(color="white", alpha=0.08, linewidth=0.5)

    for ax in axes[-1, :]:
        ax.set_xlabel("z [m]")
    for ax in axes[:, 0]:
        ax.set_ylabel("x [m]")

    fig.suptitle("Electron Population Evolution, Projected x-z", fontsize=14)
    fig.subplots_adjust(left=0.07, right=0.88, bottom=0.07, top=0.92, wspace=0.14, hspace=0.24)
    cbar_ax = fig.add_axes([0.905, 0.16, 0.018, 0.66])
    cbar = fig.colorbar(mesh, cax=cbar_ax)
    cbar.set_label("weighted electrons / x-z bin")

    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output)
    plt.close(fig)

    selected_csv = args.selected_csv or args.output.with_suffix(".selected_frames.csv")
    write_selected_csv(selected_csv, selected, iterations, times, counts)
    print(f"Wrote {args.output}")
    print(f"Wrote {selected_csv}")


if __name__ == "__main__":
    main()
