"""Create N2/O2 MCC pilot plots from a completed unified-run case directory."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any

import numpy as np

from gourbin_pywarpx_final_driver import workspace_path  # noqa: E402


def read_csv_rows(path: Path) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    if not path.exists():
        return rows
    with path.open("r", newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            rows.append(row)
    return rows


def column(rows: list[dict[str, Any]], name: str) -> np.ndarray:
    values: list[float] = []
    for row in rows:
        try:
            values.append(float(row.get(name, "") or 0.0))
        except ValueError:
            values.append(0.0)
    return np.asarray(values, dtype=float)


def safe_positive_max(arrays: list[np.ndarray], default: float = 1.0) -> float:
    vmax = default
    for array in arrays:
        if array.size:
            vmax = max(vmax, float(np.nanmax(array)))
    return vmax if np.isfinite(vmax) and vmax > 0.0 else default


def load_summary(case_dir: Path) -> dict[str, Any]:
    for name in ["unified_native_feedback_attempt_summary.json", "summary.json"]:
        path = case_dir / name
        if path.exists():
            return json.loads(path.read_text(encoding="utf-8"))
    return {}


def select_snapshot_indices(snapshot: dict[str, np.ndarray], rows: list[dict[str, Any]]) -> list[int]:
    times = np.asarray(snapshot.get("times_s", []), dtype=float)
    if times.size == 0:
        return []
    hist = np.asarray(snapshot.get("histograms_weighted", np.zeros((times.size, 1, 1))))
    electron_sums = np.sum(hist.reshape(hist.shape[0], -1), axis=1)
    first_nonempty = int(np.argmax(electron_sums > 0.0)) if np.any(electron_sums > 0.0) else 0
    final_time = float(times[-1])

    targets = [float(times[first_nonempty])]
    if final_time > 0.0:
        targets.extend([0.10 * final_time, 0.25 * final_time, 0.40 * final_time])
    positive = column(rows, "native_total_positive_ion_weight")
    row_times = column(rows, "time_s")
    if positive.size and np.any(positive > 0.0):
        targets.append(float(row_times[int(np.argmax(positive > 0.0))]))
    low = column(rows, "native_low_energy_electron_weight_lt_1keV")
    if low.size:
        targets.append(float(row_times[int(np.argmax(low))]))
    field = column(rows, "mean_acceleration_field_fraction")
    if field.size and np.any(field < 0.999999):
        targets.append(float(row_times[int(np.argmax(field < 0.999999))]))
    if final_time > 0.0:
        targets.append(0.75 * final_time)
    targets.append(final_time)

    selected: list[int] = []
    for target in targets:
        idx = int(np.argmin(np.abs(times - target)))
        if idx not in selected:
            selected.append(idx)
    if len(selected) < min(9, times.size):
        for idx in np.linspace(0, times.size - 1, min(9, times.size)):
            rounded = int(round(float(idx)))
            if rounded not in selected:
                selected.append(rounded)
            if len(selected) >= min(9, times.size):
                break
    return selected[:9]


def plot_time_series(case_dir: Path, rows: list[dict[str, Any]]) -> dict[str, str]:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    outputs: dict[str, str] = {}
    time_s = column(rows, "time_s")
    if time_s.size == 0:
        return outputs

    fig, ax = plt.subplots(figsize=(8, 5), constrained_layout=True)
    plotted = False
    for name, label in [
        ("weighted_electrons_total", "weighted total electrons"),
        ("active_electron_macro_particles", "electron macro-particles"),
        ("native_low_energy_electron_weight_lt_1keV", "weighted electrons <1 keV"),
        ("native_high_energy_electron_weight_ge_1MeV", "weighted electrons >=1 MeV"),
    ]:
        values = column(rows, name)
        if np.any(values > 0.0):
            ax.plot(time_s, values, label=label)
            plotted = True
    ax.set_xlabel("time (s)")
    ax.set_ylabel("population")
    ax.set_yscale("symlog", linthresh=1.0)
    if plotted:
        ax.legend(loc="best")
    else:
        ax.text(0.5, 0.5, "no positive electron population series", transform=ax.transAxes, ha="center")
    ax.grid(True, alpha=0.25)
    path = case_dir / "electron_population_vs_time.png"
    fig.savefig(path, dpi=160)
    plt.close(fig)
    outputs["electron_population_vs_time"] = workspace_path(path)

    fig, ax = plt.subplots(figsize=(8, 5), constrained_layout=True)
    plotted = False
    for name, label in [
        ("native_low_energy_electron_weight_lt_1keV", "<1 keV"),
        ("native_middle_energy_electron_weight_1keV_to_1MeV", "1 keV to 1 MeV"),
        ("native_high_energy_electron_weight_ge_1MeV", ">=1 MeV"),
    ]:
        values = column(rows, name)
        if np.any(values > 0.0):
            ax.plot(time_s, values, label=label)
            plotted = True
    ax.set_xlabel("time (s)")
    ax.set_ylabel("weighted electrons")
    ax.set_yscale("symlog", linthresh=1.0)
    if plotted:
        ax.legend(loc="best")
    else:
        ax.text(0.5, 0.5, "no positive energy-class series", transform=ax.transAxes, ha="center")
    ax.grid(True, alpha=0.25)
    path = case_dir / "energy_class_population_vs_time.png"
    fig.savefig(path, dpi=160)
    plt.close(fig)
    outputs["energy_class_population_vs_time"] = workspace_path(path)

    fig, ax = plt.subplots(figsize=(8, 5), constrained_layout=True)
    plotted = False
    for name, label in [
        ("native_n2_ion_weight", "N2+ weight"),
        ("native_o2_ion_weight", "O2+ weight"),
        ("native_total_positive_ion_weight", "total positive-ion weight"),
    ]:
        values = column(rows, name)
        if np.any(values > 0.0):
            ax.plot(time_s, values, label=label)
            plotted = True
    ax.set_xlabel("time (s)")
    ax.set_ylabel("weighted ions")
    ax.set_yscale("symlog", linthresh=1.0)
    if plotted:
        ax.legend(loc="best")
    else:
        ax.text(0.5, 0.5, "no positive ion population series", transform=ax.transAxes, ha="center")
    ax.grid(True, alpha=0.25)
    path = case_dir / "ion_population_vs_time.png"
    fig.savefig(path, dpi=160)
    plt.close(fig)
    outputs["ion_population_vs_time"] = workspace_path(path)

    fig, ax = plt.subplots(figsize=(8, 5), constrained_layout=True)
    plotted = False
    for name, label in [
        ("mean_conductivity_s_per_m", "mean conductivity"),
        ("max_conductivity_s_per_m", "max conductivity"),
    ]:
        values = column(rows, name)
        if np.any(values > 0.0):
            ax.plot(time_s, values, label=label)
            plotted = True
    ax.set_xlabel("time (s)")
    ax.set_ylabel("conductivity (S/m)")
    ax.set_yscale("symlog", linthresh=1.0e-20)
    if plotted:
        ax.legend(loc="best")
    else:
        ax.text(0.5, 0.5, "no positive conductivity series", transform=ax.transAxes, ha="center")
    ax.grid(True, alpha=0.25)
    path = case_dir / "conductivity_vs_time.png"
    fig.savefig(path, dpi=160)
    plt.close(fig)
    outputs["conductivity_vs_time"] = workspace_path(path)
    return outputs


def plot_snapshot_grid(
    *,
    case_dir: Path,
    output_name: str,
    title_prefix: str,
    values: np.ndarray,
    times: np.ndarray,
    r_edges: np.ndarray,
    z_edges: np.ndarray,
    selected: list[int],
    cmap: str,
    colorbar_label: str,
    vmin: float | None = None,
    vmax: float | None = None,
) -> str | None:
    if values.size == 0 or not selected:
        return None
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    selected_values = values[selected]
    if vmax is None:
        vmax = safe_positive_max([selected_values])
    fig, axes = plt.subplots(3, 3, figsize=(12, 9), constrained_layout=True)
    mesh = None
    for ax, idx in zip(axes.ravel(), selected):
        mesh = ax.pcolormesh(
            z_edges,
            r_edges,
            values[idx],
            shading="auto",
            cmap=cmap,
            vmin=vmin,
            vmax=vmax,
        )
        ax.set_title(f"{title_prefix} t={times[idx]:.2e} s")
        ax.set_xlabel("z (m)")
        ax.set_ylabel("r (m)")
    for ax in axes.ravel()[len(selected):]:
        ax.axis("off")
    if mesh is not None:
        fig.colorbar(mesh, ax=axes.ravel().tolist(), label=colorbar_label)
    path = case_dir / output_name
    fig.savefig(path, dpi=160)
    plt.close(fig)
    return workspace_path(path)


def plot_snapshots(case_dir: Path, rows: list[dict[str, Any]]) -> dict[str, str]:
    npz_path = case_dir / "electron_population_2d_slices.npz"
    if not npz_path.exists():
        return {}
    data = np.load(npz_path)
    snapshot = {name: data[name] for name in data.files}
    times = np.asarray(snapshot.get("times_s", []), dtype=float)
    r_edges = np.asarray(snapshot.get("r_edges_m", []), dtype=float)
    z_edges = np.asarray(snapshot.get("z_edges_m", []), dtype=float)
    selected = select_snapshot_indices(snapshot, rows)
    outputs: dict[str, str] = {}
    electron = np.asarray(snapshot.get("histograms_weighted", []), dtype=float)
    path = plot_snapshot_grid(
        case_dir=case_dir,
        output_name="electron_density_3x3_snapshots.png",
        title_prefix="electrons",
        values=electron,
        times=times,
        r_edges=r_edges,
        z_edges=z_edges,
        selected=selected,
        cmap="viridis",
        colorbar_label="weighted electrons / bin",
        vmin=0.0,
    )
    if path:
        outputs["electron_density_3x3_snapshots"] = path

    ions = np.asarray(snapshot.get("positive_ion_density_m3", []), dtype=float)
    path = plot_snapshot_grid(
        case_dir=case_dir,
        output_name="ion_density_3x3_snapshots.png",
        title_prefix="positive ions",
        values=ions,
        times=times,
        r_edges=r_edges,
        z_edges=z_edges,
        selected=selected,
        cmap="magma",
        colorbar_label="positive-ion density (m^-3)",
        vmin=0.0,
    )
    if path:
        outputs["ion_density_3x3_snapshots"] = path

    field = np.asarray(snapshot.get("field_fraction", []), dtype=float)
    path = plot_snapshot_grid(
        case_dir=case_dir,
        output_name="field_fraction_3x3_snapshots.png",
        title_prefix="field fraction",
        values=field,
        times=times,
        r_edges=r_edges,
        z_edges=z_edges,
        selected=selected,
        cmap="cividis",
        colorbar_label="|E| / |E0|",
        vmin=0.0,
        vmax=max(1.0, safe_positive_max([field])),
    )
    if path:
        outputs["field_fraction_3x3_snapshots"] = path
    return outputs


def write_summary(case_dir: Path, rows: list[dict[str, Any]], summary: dict[str, Any], outputs: dict[str, str]) -> None:
    final_row = rows[-1] if rows else {}
    lines = [
        "# N2/O2 MCC Pilot Physics Summary",
        "",
        f"- Case: `{summary.get('case_id', case_dir.name)}`",
        f"- Status: `{summary.get('status', '')}`",
        f"- Pilot type: `{summary.get('pilot_type', '')}`",
        f"- Air model: `{summary.get('air_model', '')}`",
        f"- Emitted schedule rows: `{summary.get('emitted_seed_schedule_rows', summary.get('seed_schedule_emitted_macro_particles', ''))}`",
        f"- Diagnostic prefill macro-particles: `{summary.get('diagnostic_prefill_macro_particles', 0)}`",
        f"- Final weighted electrons: `{final_row.get('weighted_electrons_total', '')}`",
        f"- Final low-energy electron weight: `{final_row.get('native_low_energy_electron_weight_lt_1keV', '')}`",
        f"- Final positive-ion weight: `{final_row.get('native_total_positive_ion_weight', '')}`",
        f"- Final mean field fraction: `{final_row.get('mean_acceleration_field_fraction', '')}`",
        "",
        "## Generated Plots",
        "",
    ]
    for name, path in sorted(outputs.items()):
        lines.append(f"- `{name}`: `{path}`")
    (case_dir / "pilot_physics_summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-dir", type=Path, required=True)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    case_dir = args.case_dir
    rows = read_csv_rows(case_dir / "time_series.csv")
    summary = load_summary(case_dir)
    outputs = {}
    outputs.update(plot_time_series(case_dir, rows))
    outputs.update(plot_snapshots(case_dir, rows))
    write_summary(case_dir, rows, summary, outputs)
    print(f"Wrote pilot analysis plots to {workspace_path(case_dir)}")


if __name__ == "__main__":
    main()
