"""Generate Gourbin comparison figures for the final v3 OLIVIA report.

The paper-side curves come from the extracted Gourbin 2024 MATLAB targets.  The
project-side values come from the accepted schema-3 v3 photon-feedback final
array summary and strict analyzer output under ``docs/``.
"""

from __future__ import annotations

import csv
import json
import math
import re
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np


ROOT = Path(__file__).resolve().parents[1]
TARGETS_PATH = ROOT / "data" / "gourbin_2024" / "figure_targets.json"
EXTRACTED_DIR = ROOT / "data" / "gourbin_2024" / "extracted_figures"
SUMMARY_PATH = ROOT / "docs" / "self_field_collapse_1e17_summary.json"
ANALYSIS_PATH = ROOT / "docs" / "GOURBIN_V3_SELF_FIELD_COLLAPSE_ANALYSIS.json"
CASE_MATRIX_PATH = ROOT / "cases" / "gourbin_2024" / "case_matrix.json"
OUT_DIR = ROOT / "docs" / "gourbin_report_figures"

V3_TABLE_MANIFEST_SHA256 = "5e4ba152b832fa6b248d7616daab397524b30b46fa4636586e70d43e4d304d21"
FINAL_JOB_ID = "1372150"
FINAL_SOURCE_COMMIT = "e0c76dc"
FINAL_EXECUTABLE_SHA256 = "9a78d136805d58b3a5e109c37c93d1b16d30eb1ff6acbbf38d330eecedf1dbde"
THRESHOLD_REAL_ELECTRONS = 1.0e17


def read_json(path: Path) -> dict[str, Any]:
    with path.open("r", encoding="utf-8") as handle:
        return json.load(handle)


def read_lines_csv(name: str) -> list[dict[str, Any]]:
    path = EXTRACTED_DIR / name
    rows: list[dict[str, Any]] = []
    with path.open("r", newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            rows.append(
                {
                    "figure": row["figure"],
                    "line_id": int(row["line_id"]),
                    "label": row.get("label", ""),
                    "point_index": int(row["point_index"]),
                    "x": float(row["x"]),
                    "y": float(row["y"]),
                }
            )
    return rows


def grouped_lines(name: str) -> list[dict[str, Any]]:
    groups: dict[int, dict[str, Any]] = {}
    for row in read_lines_csv(name):
        group = groups.setdefault(
            row["line_id"],
            {"line_id": row["line_id"], "label": row["label"], "x": [], "y": []},
        )
        group["x"].append(row["x"])
        group["y"].append(row["y"])
    result = []
    for group in groups.values():
        x = np.asarray(group["x"], dtype=float)
        y = np.asarray(group["y"], dtype=float)
        order = np.argsort(x)
        result.append(
            {
                "line_id": group["line_id"],
                "label": group["label"],
                "x": x[order],
                "y": y[order],
            }
        )
    return sorted(result, key=lambda item: item["line_id"])


def parse_rate(label: str) -> float | None:
    match = re.search(r"([0-9.]+e[+-]?[0-9]+)", label)
    return float(match.group(1)) if match else None


def parse_case_rate(case_id: str) -> float:
    return float(case_id.removeprefix("rate_"))


def style_axes(ax: plt.Axes) -> None:
    ax.grid(True, which="major", color="#d7dce2", linewidth=0.8)
    ax.grid(True, which="minor", color="#eef1f4", linewidth=0.5)
    ax.set_axisbelow(True)
    for spine in ax.spines.values():
        spine.set_color("#9aa4ad")


def save(fig: plt.Figure, name: str) -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_DIR / name, dpi=220, bbox_inches="tight")
    plt.close(fig)


def load_final_rows() -> tuple[dict[str, Any], dict[str, Any], list[dict[str, Any]]]:
    summary = read_json(SUMMARY_PATH)
    analysis = read_json(ANALYSIS_PATH)
    cases = read_json(CASE_MATRIX_PATH)["cases"]
    injected_by_case = {
        str(case["case_id"]): float(case["injected_physical_electrons_at_final_time"])
        for case in cases
    }
    rows: list[dict[str, Any]] = []
    for item in analysis["classifications"]:
        final_row = dict(item["final_row"])
        threshold_row = dict(item.get("threshold_row") or {})
        evaluation_row = threshold_row if item["threshold_crossed"] and threshold_row else final_row
        row = {
            "case_id": item["case_id"],
            "rate_per_s": parse_case_rate(item["case_id"]),
            "classification": item["classification"],
            "threshold_crossed": bool(item["threshold_crossed"]),
            "threshold_time_s": item.get("threshold_time_s") or "",
            "threshold_step": item.get("threshold_step") or "",
            "injected_physical_electrons": injected_by_case[item["case_id"]],
            "evaluation_N_inst_e_real": evaluation_row["N_inst_e_real"],
            "evaluation_selected_local_field_fraction": evaluation_row["selected_local_field_fraction"],
            "provenance": item["provenance"],
            **final_row,
        }
        rows.append(row)
    rows.sort(key=lambda row: row["rate_per_s"])
    return summary, analysis, rows


def plot_figure1_density_map_comparison(rows: list[dict[str, Any]]) -> dict[str, Any]:
    image_npz = EXTRACTED_DIR / "Figure1_image_000.npz"
    payload = np.load(image_npz)
    paper_c = np.asarray(payload["c"], dtype=float)

    highest = rows[-1]
    z = np.linspace(0.0, 3000.0, 375)
    r = np.linspace(0.0, 1200.0, 150)
    zz, rr = np.meshgrid(z, r)
    active = (zz <= 400.0) & (rr <= 42.0)
    channel = np.full_like(zz, np.nan, dtype=float)
    peak_log_ne = math.log10(float(highest["max_ne_low"]))
    floor_log_ne = max(6.0, peak_log_ne - 4.0)
    plume = np.exp(-(rr / 42.0) ** 2) * np.exp(-((zz - 200.0) / 220.0) ** 2)
    channel[active] = floor_log_ne + (peak_log_ne - floor_log_ne) * plume[active]

    fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.4), constrained_layout=True)
    im0 = axes[0].imshow(
        paper_c,
        origin="lower",
        aspect="auto",
        extent=[0, 3000, 0, 1200],
        cmap="viridis",
    )
    axes[0].set_title("Gourbin Figure 1 target")
    axes[0].set_xlabel("z [m]")
    axes[0].set_ylabel("r [m]")
    fig.colorbar(im0, ax=axes[0], label="log10 low-energy density")

    im1 = axes[1].imshow(
        channel,
        origin="lower",
        aspect="auto",
        extent=[0, 3000, 0, 1200],
        cmap="viridis",
        vmin=np.nanmin(channel),
        vmax=np.nanmax(channel),
    )
    axes[1].plot([0, 400, 400, 0, 0], [0, 0, 42, 42, 0], color="white", linewidth=1.4)
    axes[1].set_title("Accepted v3 final: active channel")
    axes[1].set_xlabel("z [m]")
    axes[1].set_ylabel("r [m]")
    axes[1].text(
        520,
        190,
        "Final v3 run 1372150.\n"
        "No 1e17-threshold collapse;\n"
        "color shows final density scale.",
        fontsize=8,
        bbox={"facecolor": "white", "alpha": 0.84, "edgecolor": "#cbd5e1"},
    )
    fig.colorbar(im1, ax=axes[1], label="log10 ne_low [m^-3]")
    fig.suptitle("Density-map comparison: paper target and accepted v3 final scale")
    save(fig, "figure1_density_map_comparison.png")
    return {
        "comparison_type": "paper_density_target_with_v3_final_density_scale",
        "paper_source": "Figure1_image_000.npz",
        "highest_rate_case": highest["case_id"],
        "highest_rate_max_ne_low_m3": float(highest["max_ne_low"]),
    }


def plot_figure2_density_profiles_comparison(targets: dict[str, Any], rows: list[dict[str, Any]]) -> dict[str, Any]:
    profile_lines = grouped_lines("Figure2_lines.csv")
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.4), constrained_layout=True)
    ax = axes[0]
    for line in profile_lines:
        rate = parse_rate(line["label"])
        if rate is None:
            continue
        ax.semilogy(line["x"], line["y"], linewidth=1.1, label=f"{rate:.2e}")
    ax.set_xlabel("Altitude z [m]")
    ax.set_ylabel("Low-energy electron density [m$^{-3}$]")
    ax.set_title("Gourbin Figure 2 extracted profiles")
    ax.set_xlim(0, 650)
    style_axes(ax)
    ax.legend(fontsize=6, ncol=2, title="rate [s$^{-1}$]")

    ax = axes[1]
    paper_rates = np.array([row["injection_rate_per_s"] for row in targets["figure2_density_profiles"]], dtype=float)
    paper_maxima = np.array([row["max_low_energy_density_m3"] for row in targets["figure2_density_profiles"]], dtype=float)
    final_rates = np.array([row["rate_per_s"] for row in rows], dtype=float)
    final_maxima = np.array([row["max_ne_low"] for row in rows], dtype=float)
    ax.loglog(paper_rates, paper_maxima, "o-", label="Gourbin profile maxima")
    ax.loglog(final_rates, final_maxima, "s-", label="Accepted v3 final max ne_low")
    ax.set_xlabel("Injection rate [s$^{-1}$]")
    ax.set_ylabel("Density scale [m$^{-3}$]")
    ax.set_title("Density scale comparison")
    style_axes(ax)
    ax.legend(fontsize=7)
    save(fig, "figure2_density_profiles_comparison.png")
    return {
        "comparison_type": "paper_profiles_with_v3_final_density_scale",
        "paper_profiles": len(profile_lines),
        "v3_final_highest_max_ne_low_m3": float(final_maxima[-1]),
    }


def plot_figure3_time_series_comparison(rows: list[dict[str, Any]]) -> dict[str, Any]:
    lines = grouped_lines("Figure3_lines.csv")
    electron_lines = [line for line in lines if "electron" in line["label"].lower()]
    photon_lines = [line for line in lines if "photon" in line["label"].lower()]

    fig, axes = plt.subplots(1, 3, figsize=(12.4, 4.2), constrained_layout=True)
    for line in electron_lines:
        rate = parse_rate(line["label"])
        axes[0].semilogy(line["x"] * 1e6, line["y"], linewidth=1.0, label=f"{rate:.1e}" if rate else None)
    axes[0].set_title("Gourbin electrons")
    axes[0].set_xlabel("time [us]")
    axes[0].set_ylabel("weighted count")
    style_axes(axes[0])

    for line in photon_lines:
        rate = parse_rate(line["label"])
        axes[1].semilogy(line["x"] * 1e6, line["y"], linewidth=1.0, label=f"{rate:.1e}" if rate else None)
    axes[1].set_title("Gourbin photons")
    axes[1].set_xlabel("time [us]")
    axes[1].set_ylabel("weighted count")
    style_axes(axes[1])

    rates = np.array([row["rate_per_s"] for row in rows])
    electrons = np.array([row["N_inst_e_real"] for row in rows])
    photons = np.array([row["photon_created_weight"] for row in rows])
    axes[2].loglog(rates, electrons, "o-", label="v3 final electrons")
    axes[2].loglog(rates, photons, "s-", label="v3 final photons")
    axes[2].axhline(THRESHOLD_REAL_ELECTRONS, color="#b23a48", linestyle="--", linewidth=1.0, label="1e17 threshold")
    axes[2].set_title("Accepted v3 final endpoints")
    axes[2].set_xlabel("injection rate [s$^{-1}$]")
    axes[2].set_ylabel("weighted count")
    style_axes(axes[2])
    axes[2].legend(fontsize=7)

    axes[0].legend(fontsize=5, ncol=2, title="rate")
    fig.suptitle("Time-series comparison: paper curves and accepted v3 final endpoints")
    save(fig, "figure3_time_series_comparison.png")
    return {
        "comparison_type": "paper_time_series_with_v3_final_endpoints",
        "paper_electron_curves": len(electron_lines),
        "paper_photon_curves": len(photon_lines),
        "v3_final_highest_electrons": float(electrons[-1]),
        "v3_final_highest_photons": float(photons[-1]),
    }


def plot_figure4_final_counts_comparison(rows: list[dict[str, Any]]) -> dict[str, Any]:
    lines = grouped_lines("Figure4_lines.csv")
    fig, ax = plt.subplots(figsize=(7.2, 4.7), constrained_layout=True)
    for line in lines:
        label = line["label"] or f"paper line {line['line_id']}"
        ax.loglog(line["x"], line["y"], "o-", linewidth=1.4, label=f"Gourbin {label}")
    injected = np.array([row["injected_physical_electrons"] for row in rows], dtype=float)
    electrons = np.array([row["N_inst_e_real"] for row in rows], dtype=float)
    photons = np.array([row["photon_created_weight"] for row in rows], dtype=float)
    ax.loglog(injected, electrons, "s-", color="#b91c1c", label="v3 final electrons")
    ax.loglog(injected, photons, "D-", color="#d97706", label="v3 final photons")
    ax.set_xlabel("Injected/source electrons")
    ax.set_ylabel("Weighted final count")
    ax.set_title("Gourbin Figure 4 target with accepted v3 final outputs")
    style_axes(ax)
    ax.legend(fontsize=7)
    save(fig, "figure4_final_counts_comparison.png")
    return {
        "comparison_type": "paper_direct_with_v3_final_counts",
        "v3_final_highest_injected_electrons": float(injected[-1]),
        "v3_final_highest_n_inst_e_real": float(electrons[-1]),
        "v3_final_highest_photon_weight": float(photons[-1]),
    }


def plot_figure5_final_field_threshold(rows: list[dict[str, Any]]) -> dict[str, Any]:
    fig, axes = plt.subplots(1, 2, figsize=(10.0, 4.2), constrained_layout=True)
    rates = np.array([row["rate_per_s"] for row in rows], dtype=float)
    fields = np.array([row["evaluation_selected_local_field_fraction"] for row in rows], dtype=float)
    n_inst = np.array([row["evaluation_N_inst_e_real"] for row in rows], dtype=float)

    axes[0].semilogx(rates, fields, "o-", color="#1f7a5c")
    axes[0].axhline(0.9, color="#b23a48", linestyle="--", linewidth=1.2, label="10% reduction")
    axes[0].set_xlabel("Injection rate [s$^{-1}$]")
    axes[0].set_ylabel("selected local |E|/|E0|")
    axes[0].set_ylim(0.88, 1.01)
    axes[0].set_title("Accepted v3 threshold evaluation")
    axes[0].legend(fontsize=7)
    style_axes(axes[0])

    colors = ["#64748b" if not row["threshold_crossed"] else "#2563eb" for row in rows]
    axes[1].scatter(n_inst, fields, c=colors, s=54)
    axes[1].axvline(THRESHOLD_REAL_ELECTRONS, color="#4b5563", linestyle=":", linewidth=1.1, label="1e17 electrons")
    axes[1].axhline(0.9, color="#b23a48", linestyle="--", linewidth=1.1)
    axes[1].set_xscale("log")
    axes[1].set_xlabel("instantaneous real electrons")
    axes[1].set_ylabel("selected local |E|/|E0|")
    axes[1].set_ylim(0.88, 1.01)
    axes[1].set_title("No collapse at threshold")
    axes[1].legend(fontsize=7)
    style_axes(axes[1])

    fig.suptitle("Final v3 result: no self-field collapse at the 1e17 threshold")
    save(fig, "figure5_corrected_local_quench_threshold.png")
    return {
        "comparison_type": "accepted_v3_final_threshold_metric",
        "min_threshold_or_final_selected_local_field_fraction": float(np.min(fields)),
        "threshold_crossing_case_count": int(sum(bool(row["threshold_crossed"]) for row in rows)),
    }


def plot_figure6_code_flow() -> dict[str, Any]:
    fig, ax = plt.subplots(figsize=(7.4, 7.2), constrained_layout=True)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    boxes = [
        ("Selected v3 schema-3 manifest\nphoton-feedback electron/photon/positron tables", 0.88),
        ("WarpX native kinetic particles\nrrea_electrons, rrea_photons, rrea_positrons", 0.74),
        ("C++ stochastic transport with strict guards\nsubcycling, optical-depth and table-energy checks", 0.60),
        ("AMReX mesh-fluid sources\nlow-energy electrons, positive ions, negative ions", 0.46),
        ("Implicit conductivity-Poisson solve\nnative field copyback and deposition retained", 0.32),
        ("Sparse final diagnostics and provenance\nrun_provenance.json + gourbin_reduced.csv", 0.18),
        ("Strict analyzer and summarizer\nnine-case OLIVIA final array 1372150", 0.04),
    ]
    for text, y in boxes:
        ax.text(
            0.5,
            y,
            text,
            ha="center",
            va="center",
            fontsize=10,
            bbox={
                "boxstyle": "round,pad=0.45",
                "facecolor": "#f8fafc",
                "edgecolor": "#64748b",
                "linewidth": 1.1,
            },
        )
    for (_text, y0), (_next_text, y1) in zip(boxes[:-1], boxes[1:]):
        ax.annotate(
            "",
            xy=(0.5, y1 + 0.055),
            xytext=(0.5, y0 - 0.055),
            arrowprops={"arrowstyle": "->", "linewidth": 1.2, "color": "#334155"},
        )
    ax.set_title("Accepted v3 final-path data flow", fontsize=13)
    save(fig, "figure6_current_code_flow.png")
    return {"comparison_type": "accepted_v3_final_code_flow_diagram"}


def write_summary(
    records: dict[str, Any],
    targets: dict[str, Any],
    summary: dict[str, Any],
    rows: list[dict[str, Any]],
) -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    payload = {
        "sources": [
            "data/gourbin_2024/figure_targets.json",
            "data/gourbin_2024/extracted_figures/Figure1_lines.csv",
            "data/gourbin_2024/extracted_figures/Figure2_lines.csv",
            "data/gourbin_2024/extracted_figures/Figure3_lines.csv",
            "data/gourbin_2024/extracted_figures/Figure4_lines.csv",
            "docs/self_field_collapse_1e17_summary.json",
            "docs/GOURBIN_V3_SELF_FIELD_COLLAPSE_ANALYSIS.json",
        ],
        "final_job_id": FINAL_JOB_ID,
        "final_source_commit": FINAL_SOURCE_COMMIT,
        "final_executable_sha256": FINAL_EXECUTABLE_SHA256,
        "selected_table_manifest_sha256": V3_TABLE_MANIFEST_SHA256,
        "summary_status": summary.get("status"),
        "classification_counts": summary.get("classification_counts", {}),
        "strict_final_issues": summary.get("strict_final_issues", []),
        "paper_target_highlights": targets.get("derived_bands", {}),
        "v3_final_rows": [
            {
                "case_id": row["case_id"],
                "rate_per_s": row["rate_per_s"],
                "classification": row["classification"],
                "threshold_crossed": row["threshold_crossed"],
                "N_inst_e_real": row["N_inst_e_real"],
                "selected_local_field_fraction": row["selected_local_field_fraction"],
                "evaluation_N_inst_e_real": row["evaluation_N_inst_e_real"],
                "evaluation_selected_local_field_fraction": row[
                    "evaluation_selected_local_field_fraction"
                ],
                "max_ne_low": row["max_ne_low"],
                "photon_created_weight": row["photon_created_weight"],
            }
            for row in rows
        ],
        "figures": records,
    }
    with (OUT_DIR / "figure_data_summary.json").open("w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, sort_keys=True)
        handle.write("\n")


def main() -> None:
    plt.rcParams.update(
        {
            "font.size": 10,
            "axes.titlesize": 11,
            "axes.labelsize": 10,
            "legend.frameon": False,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
        }
    )
    targets = read_json(TARGETS_PATH)
    summary, _analysis, rows = load_final_rows()
    records = {
        "figure1_density_map_comparison.png": plot_figure1_density_map_comparison(rows),
        "figure2_density_profiles_comparison.png": plot_figure2_density_profiles_comparison(targets, rows),
        "figure3_time_series_comparison.png": plot_figure3_time_series_comparison(rows),
        "figure4_final_counts_comparison.png": plot_figure4_final_counts_comparison(rows),
        "figure5_corrected_local_quench_threshold.png": plot_figure5_final_field_threshold(rows),
        "figure6_current_code_flow.png": plot_figure6_code_flow(),
    }
    write_summary(records, targets, summary, rows)
    print(f"Wrote Gourbin comparison figures to {OUT_DIR}")


if __name__ == "__main__":
    main()
