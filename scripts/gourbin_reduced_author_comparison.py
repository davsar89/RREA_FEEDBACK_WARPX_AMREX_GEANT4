"""Overlay reduced-RZ outputs against extracted Gourbin 2024 figure data.

This script is an evidence/reporting tool. It does not run a simulation or
promote the reduced model to paper-grade status; it makes the current mismatch
against the extracted author Figure 1, 2, 3, and 4 data visible and
machine-readable.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_EXTRACTED_DIR = ROOT / "data" / "gourbin_2024" / "extracted_figures"
DEFAULT_SCAN_DIR = (
    ROOT / "results" / "gourbin_2024" / "reduced_rz_param_g4p5_s0p02_m90_full"
)
DEFAULT_OUTPUT_DIR = ROOT / "results" / "gourbin_2024" / "reduced_author_comparison"
PAPER_RATES = [2.94 * 10.0**power for power in range(13, 22)]


@dataclass
class ComparisonMetric:
    figure: str
    quantity: str
    injection_rate_per_s: float
    observed: float
    target: float
    factor: float
    detail: str


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extracted-dir", type=Path, default=DEFAULT_EXTRACTED_DIR)
    parser.add_argument("--scan-dir", type=Path, default=DEFAULT_SCAN_DIR)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser.parse_args()


def load_csv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open("r", newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def write_csv(path: Path, rows: list[ComparisonMetric]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = [asdict(row) for row in rows]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(payload[0].keys()))
        writer.writeheader()
        writer.writerows(payload)


def rate_key(rate: float) -> str:
    return f"{rate:.6e}"


def rate_dir_name(rate: float) -> str:
    return f"rate_{rate:.2e}"


def parse_rate(label: str) -> float | None:
    match = re.search(r"([0-9]+(?:\.[0-9]+)?e[+-]?[0-9]+)", label)
    if not match:
        return None
    return float(match.group(1))


def factor(observed: float, target: float) -> float:
    if observed <= 0.0 or target <= 0.0:
        return math.inf
    return max(observed / target, target / observed)


def grouped_author_lines(path: Path) -> dict[str, dict[str, list[float]]]:
    grouped: dict[str, dict[str, list[float]]] = {}
    for row in load_csv(path):
        label = row.get("label", "")
        if not label:
            label = f"line_{row.get('line_id', '')}"
        group = grouped.setdefault(label, {"x": [], "y": []})
        group["x"].append(float(row["x"]))
        group["y"].append(float(row["y"]))
    return grouped


def reduced_scan_summary(scan_dir: Path) -> dict[str, dict[str, float]]:
    output: dict[str, dict[str, float]] = {}
    for row in load_csv(scan_dir / "scan_summary.csv"):
        rate = float(row["injection_rate_per_s"])
        output[rate_key(rate)] = {key: float(value) for key, value in row.items() if value}
    return output


def reduced_profile(scan_dir: Path, rate: float) -> dict[str, list[float]]:
    rows = load_csv(scan_dir / rate_dir_name(rate) / "density_profile.csv")
    return {
        "z": [float(row["z_m"]) for row in rows],
        "density": [float(row["max_low_energy_density_m3"]) for row in rows],
    }


def reduced_time_series(scan_dir: Path, rate: float) -> dict[str, list[float]]:
    rows = load_csv(scan_dir / rate_dir_name(rate) / "time_series.csv")
    return {
        "time_s": [float(row["time_s"]) for row in rows],
        "electrons": [
            float(row["weighted_high_energy_electrons_ge_1MeV"]) for row in rows
        ],
        "photons": [float(row["weighted_photons_ge_1keV"]) for row in rows],
    }


def closest_author_curve(
    curves: dict[str, dict[str, list[float]]],
    rate: float,
    quantity: str | None = None,
) -> dict[str, list[float]] | None:
    candidates: list[tuple[float, str, dict[str, list[float]]]] = []
    for label, values in curves.items():
        if quantity and quantity.lower() not in label.lower():
            continue
        curve_rate = parse_rate(label)
        if curve_rate is None:
            continue
        candidates.append((abs(math.log(curve_rate / rate)), label, values))
    if not candidates:
        return None
    candidates.sort(key=lambda item: item[0])
    return candidates[0][2]


def author_figure4_curves(path: Path) -> dict[str, dict[str, list[float]]]:
    curves = grouped_author_lines(path)
    output: dict[str, dict[str, list[float]]] = {}
    for label, values in curves.items():
        key = "electrons" if "electron" in label.lower() else "photons"
        output[key] = values
    return output


def figure1_marker_extent(path: Path) -> dict[str, float] | None:
    rows = [
        row for row in load_csv(path)
        if row.get("line_id") == "1" and row.get("x") and row.get("y")
    ]
    if not rows:
        return None
    z_values = [float(row["x"]) for row in rows]
    r_values = [float(row["y"]) for row in rows]
    return {
        "z_min_m": min(z_values),
        "z_max_m": max(z_values),
        "r_min_m": min(r_values),
        "r_max_m": max(r_values),
        "count": float(len(rows)),
    }


def reduced_strongest_fields(scan_dir: Path) -> dict[str, Any]:
    path = scan_dir / "strongest_case_final_fields.npz"
    if not path.exists():
        return {}
    import numpy as np

    payload = np.load(path)
    return {key: payload[key] for key in payload.files}


def build_figure1_metrics(extracted_dir: Path, scan_dir: Path) -> list[ComparisonMetric]:
    import numpy as np

    image_path = extracted_dir / "Figure1_image_000.npz"
    if not image_path.exists():
        return []
    image = np.load(image_path)
    c = np.asarray(image["c"], dtype=float)
    finite_c = c[np.isfinite(c)]
    fields = reduced_strongest_fields(scan_dir)
    if not fields:
        return []
    low_density = np.asarray(fields["low_density"], dtype=float)
    reduced_log = np.log10(np.maximum(low_density, 1.0))
    author_extent = figure1_marker_extent(extracted_dir / "Figure1_lines.csv")
    reduced_electron_r = np.asarray(fields.get("electron_r", []), dtype=float)
    reduced_electron_z = np.asarray(fields.get("electron_z", []), dtype=float)
    metrics = [
        ComparisonMetric(
            figure="Figure 1",
            quantity="max_log_low_energy_density",
            injection_rate_per_s=PAPER_RATES[-1],
            observed=float(np.nanmax(reduced_log)),
            target=float(np.max(finite_c)) if finite_c.size else math.nan,
            factor=factor(float(np.nanmax(reduced_log)), float(np.max(finite_c)))
            if finite_c.size
            else math.inf,
            detail=(
                "Reduced strongest-case log10 low-energy density maximum versus "
                "extracted Figure 1 CData maximum; orientation metric only."
            ),
        ),
    ]
    if author_extent and reduced_electron_z.size:
        reduced_z_extent = float(np.max(reduced_electron_z) - np.min(reduced_electron_z))
        author_z_extent = author_extent["z_max_m"] - author_extent["z_min_m"]
        metrics.append(
            ComparisonMetric(
                figure="Figure 1",
                quantity="energetic_electron_z_extent_m",
                injection_rate_per_s=PAPER_RATES[-1],
                observed=reduced_z_extent,
                target=author_z_extent,
                factor=factor(reduced_z_extent, author_z_extent),
                detail="Reduced high-energy electron marker z-extent versus extracted Figure 1 marker extent.",
            )
        )
    if author_extent and reduced_electron_r.size:
        reduced_r_extent = float(np.max(reduced_electron_r) - np.min(reduced_electron_r))
        author_r_extent = author_extent["r_max_m"] - author_extent["r_min_m"]
        metrics.append(
            ComparisonMetric(
                figure="Figure 1",
                quantity="energetic_electron_r_extent_m",
                injection_rate_per_s=PAPER_RATES[-1],
                observed=reduced_r_extent,
                target=author_r_extent,
                factor=factor(reduced_r_extent, author_r_extent),
                detail="Reduced high-energy electron marker radial extent versus extracted Figure 1 marker extent.",
            )
        )
    return metrics


def build_metrics(
    extracted_dir: Path,
    scan_dir: Path,
    figure2: dict[str, dict[str, list[float]]],
    figure3: dict[str, dict[str, list[float]]],
    figure4: dict[str, dict[str, list[float]]],
) -> list[ComparisonMetric]:
    summary = reduced_scan_summary(scan_dir)
    metrics: list[ComparisonMetric] = build_figure1_metrics(extracted_dir, scan_dir)
    for rate in PAPER_RATES:
        key = rate_key(rate)
        scan_row = summary.get(key)
        if not scan_row:
            continue
        fig2_curve = closest_author_curve(figure2, rate)
        if fig2_curve:
            target_max = max(fig2_curve["y"])
            observed_max = scan_row["max_low_energy_density_m3"]
            metrics.append(
                ComparisonMetric(
                    figure="Figure 2",
                    quantity="max_low_energy_density_m3",
                    injection_rate_per_s=rate,
                    observed=observed_max,
                    target=target_max,
                    factor=factor(observed_max, target_max),
                    detail="Reduced profile maximum versus extracted author profile maximum.",
                )
            )

        for quantity, column in [
            ("electrons", "weighted_high_energy_electrons_ge_1MeV"),
            ("photons", "weighted_photons_ge_1keV"),
        ]:
            fig3_curve = closest_author_curve(figure3, rate, quantity)
            if fig3_curve:
                target_final = fig3_curve["y"][-1]
                observed_final = scan_row[column]
                metrics.append(
                    ComparisonMetric(
                        figure="Figure 3",
                        quantity=f"final_{quantity}",
                        injection_rate_per_s=rate,
                        observed=observed_final,
                        target=target_final,
                        factor=factor(observed_final, target_final),
                        detail="Reduced final time-series endpoint versus extracted author endpoint.",
                    )
                )

    injected_to_rate = {
        float(row["injected_physical_electrons"]): float(row["injection_rate_per_s"])
        for row in load_csv(scan_dir / "scan_summary.csv")
    }
    for quantity, column in [
        ("electrons", "weighted_high_energy_electrons_ge_1MeV"),
        ("photons", "weighted_photons_ge_1keV"),
    ]:
        author = figure4.get(quantity)
        if not author:
            continue
        for x_value, target_value in zip(author["x"], author["y"]):
            nearest_injected = min(
                injected_to_rate,
                key=lambda item: abs(math.log(item / x_value)),
            )
            rate = injected_to_rate[nearest_injected]
            scan_row = summary.get(rate_key(rate))
            if not scan_row:
                continue
            observed = scan_row[column]
            metrics.append(
                ComparisonMetric(
                    figure="Figure 4",
                    quantity=f"final_{quantity}",
                    injection_rate_per_s=rate,
                    observed=observed,
                    target=target_value,
                    factor=factor(observed, target_value),
                    detail="Reduced final count versus extracted author final-count curve.",
                )
            )
    return metrics


def make_plots(
    out: Path,
    extracted_dir: Path,
    scan_dir: Path,
    figure2: dict[str, dict[str, list[float]]],
    figure3: dict[str, dict[str, list[float]]],
    figure4: dict[str, dict[str, list[float]]],
) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    colors = plt.cm.viridis([index / (len(PAPER_RATES) - 1) for index in range(len(PAPER_RATES))])
    out.mkdir(parents=True, exist_ok=True)

    figure1_path = extracted_dir / "Figure1_image_000.npz"
    fields = reduced_strongest_fields(scan_dir)
    if figure1_path.exists() and fields:
        import numpy as np

        image = np.load(figure1_path)
        c = np.asarray(image["c"], dtype=float)
        z_extent = [float(image["x"][0]), float(image["x"][-1])]
        r_extent = [float(image["y"][0]), float(image["y"][-1])]
        low_density = np.asarray(fields["low_density"], dtype=float)
        reduced_log = np.log10(np.maximum(low_density, 1.0))
        z_centers = np.asarray(fields["z_centers"], dtype=float)
        r_centers = np.asarray(fields["r_centers"], dtype=float)
        vmin = min(float(np.nanmin(c[np.isfinite(c)])), float(np.nanmin(reduced_log)))
        vmax = max(float(np.nanmax(c[np.isfinite(c)])), float(np.nanmax(reduced_log)))

        fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.6), dpi=180, constrained_layout=True)
        im0 = axes[0].imshow(
            c,
            extent=[z_extent[0], z_extent[1], r_extent[0], r_extent[1]],
            origin="lower",
            aspect="auto",
            vmin=vmin,
            vmax=vmax,
            cmap="magma",
        )
        marker_extent = figure1_marker_extent(extracted_dir / "Figure1_lines.csv")
        if marker_extent:
            rows = [
                row for row in load_csv(extracted_dir / "Figure1_lines.csv")
                if row.get("line_id") == "1"
            ]
            axes[0].scatter(
                [float(row["x"]) for row in rows],
                [float(row["y"]) for row in rows],
                s=0.2,
                c="black",
                alpha=0.25,
                linewidths=0,
            )
        axes[0].set_title("Author Figure 1 extraction")
        axes[0].set_xlabel("z [m]")
        axes[0].set_ylabel("r [m]")

        axes[1].imshow(
            reduced_log,
            extent=[float(z_centers[0]), float(z_centers[-1]), float(r_centers[0]), float(r_centers[-1])],
            origin="lower",
            aspect="auto",
            vmin=vmin,
            vmax=vmax,
            cmap="magma",
        )
        axes[1].scatter(
            np.asarray(fields.get("electron_z", []), dtype=float),
            np.asarray(fields.get("electron_r", []), dtype=float),
            s=0.35,
            c="black",
            alpha=0.3,
            linewidths=0,
        )
        axes[1].set_title("Reduced strongest case")
        axes[1].set_xlabel("z [m]")
        axes[1].set_ylabel("r [m]")
        fig.colorbar(im0, ax=axes, label="log10 density/CData")
        fig.savefig(out / "figure1_author_vs_reduced_density_map.png")
        plt.close(fig)

    fig, ax = plt.subplots(figsize=(9.0, 5.2), dpi=180, constrained_layout=True)
    for color, rate in zip(colors, PAPER_RATES):
        author = closest_author_curve(figure2, rate)
        reduced = reduced_profile(scan_dir, rate)
        if author:
            ax.plot(author["x"], author["y"], color=color, linewidth=1.8)
        if reduced["z"]:
            ax.plot(
                reduced["z"],
                [max(value, 1.0) for value in reduced["density"]],
                color=color,
                linestyle="--",
                linewidth=1.2,
            )
    ax.set_yscale("log")
    ax.set_xlim(0.0, 450.0)
    ax.set_ylim(1.0e3, 3.0e16)
    ax.set_xlabel("z [m]")
    ax.set_ylabel("low-energy electron density [m^-3]")
    ax.set_title("Figure 2 overlay: author solid, reduced dashed")
    ax.grid(True, which="both", alpha=0.25)
    fig.savefig(out / "figure2_author_vs_reduced_density_profiles.png")
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.6), dpi=180, constrained_layout=True)
    for color, rate in zip(colors, PAPER_RATES):
        reduced = reduced_time_series(scan_dir, rate)
        for ax, quantity in zip(axes, ["electrons", "photons"]):
            author = closest_author_curve(figure3, rate, quantity)
            if author:
                ax.plot(
                    [time * 1.0e6 for time in author["x"]],
                    [max(value, 1.0) for value in author["y"]],
                    color=color,
                    linewidth=1.7,
                )
            if reduced["time_s"]:
                ax.plot(
                    [time * 1.0e6 for time in reduced["time_s"]],
                    [max(value, 1.0) for value in reduced[quantity]],
                    color=color,
                    linestyle="--",
                    linewidth=1.1,
                )
    for ax, ylabel in zip(axes, ["electrons >= 1 MeV", "photons >= 1 keV"]):
        ax.set_yscale("log")
        ax.set_xlabel("time [us]")
        ax.set_ylabel(f"weighted {ylabel}")
        ax.grid(True, which="both", alpha=0.25)
    axes[0].set_title("Figure 3 electrons")
    axes[1].set_title("Figure 3 photons")
    fig.suptitle("Figure 3 overlay: author solid, reduced dashed")
    fig.savefig(out / "figure3_author_vs_reduced_time_series.png")
    plt.close(fig)

    summary = reduced_scan_summary(scan_dir)
    injected = []
    reduced_e = []
    reduced_p = []
    for rate in PAPER_RATES:
        row = summary.get(rate_key(rate))
        if not row:
            continue
        injected.append(row["injected_physical_electrons"])
        reduced_e.append(row["weighted_high_energy_electrons_ge_1MeV"])
        reduced_p.append(row["weighted_photons_ge_1keV"])
    fig, ax = plt.subplots(figsize=(7.2, 5.0), dpi=180, constrained_layout=True)
    if "electrons" in figure4:
        ax.plot(
            figure4["electrons"]["x"],
            figure4["electrons"]["y"],
            color="#1f77b4",
            marker="o",
            linewidth=1.8,
            label="author electrons",
        )
    if "photons" in figure4:
        ax.plot(
            figure4["photons"]["x"],
            figure4["photons"]["y"],
            color="#d62728",
            marker="o",
            linewidth=1.8,
            label="author photons",
        )
    ax.plot(injected, reduced_e, "--", color="#1f77b4", marker="s", label="reduced electrons")
    ax.plot(injected, reduced_p, "--", color="#d62728", marker="s", label="reduced photons")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("injected physical electrons")
    ax.set_ylabel("final weighted count")
    ax.set_title("Figure 4 overlay")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=8)
    fig.savefig(out / "figure4_author_vs_reduced_final_counts.png")
    plt.close(fig)


def write_report(out: Path, scan_dir: Path, metrics: list[ComparisonMetric]) -> None:
    worst = sorted(metrics, key=lambda item: item.factor, reverse=True)[:8]
    pass_factor2 = sum(1 for item in metrics if item.factor <= 2.0)
    lines = [
        "# Reduced RZ Author-Figure Comparison",
        "",
        "Generated by `scripts/gourbin_reduced_author_comparison.py`.",
        "",
        f"- Reduced scan: `{scan_dir}`.",
        f"- Metrics compared: `{len(metrics)}`.",
        f"- Metrics within factor 2: `{pass_factor2}`.",
        "",
        "This is a reduced-prototype comparison artifact. It does not validate",
        "the final paper reproduction; it makes the current differences from the",
        "extracted author curves explicit.",
        "",
        "## Worst Factors",
        "",
        "| Figure | Quantity | Rate [s^-1] | Observed | Target | Factor |",
        "| --- | --- | ---: | ---: | ---: | ---: |",
    ]
    for item in worst:
        lines.append(
            f"| {item.figure} | `{item.quantity}` | {item.injection_rate_per_s:.3e} | "
            f"{item.observed:.6g} | {item.target:.6g} | {item.factor:.4g} |"
        )
    lines.extend(
        [
            "",
            "## Plots",
            "",
            "- `figure2_author_vs_reduced_density_profiles.png`",
            "- `figure3_author_vs_reduced_time_series.png`",
            "- `figure4_author_vs_reduced_final_counts.png`",
            "- `figure1_author_vs_reduced_density_map.png`",
            "",
        ]
    )
    (out / "reduced_author_comparison.md").write_text(
        "\n".join(lines),
        encoding="utf-8",
    )


def main() -> None:
    args = parse_args()
    figure2 = grouped_author_lines(args.extracted_dir / "Figure2_lines.csv")
    figure3 = grouped_author_lines(args.extracted_dir / "Figure3_lines.csv")
    figure4 = author_figure4_curves(args.extracted_dir / "Figure4_lines.csv")
    metrics = build_metrics(args.extracted_dir, args.scan_dir, figure2, figure3, figure4)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    write_csv(args.output_dir / "reduced_author_comparison_metrics.csv", metrics)
    (args.output_dir / "reduced_author_comparison_metrics.json").write_text(
        json.dumps({"metrics": [asdict(item) for item in metrics]}, indent=2) + "\n",
        encoding="utf-8",
    )
    make_plots(args.output_dir, args.extracted_dir, args.scan_dir, figure2, figure3, figure4)
    write_report(args.output_dir, args.scan_dir, metrics)
    print(
        "Wrote reduced author comparison; "
        f"metrics={len(metrics)} output={args.output_dir}"
    )


if __name__ == "__main__":
    main()
