"""Summarize extracted Gourbin/Celestin figure data into verification targets."""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
from pathlib import Path
from typing import Any

import numpy as np


DEFAULT_EXTRACTED_DIR = Path("data/gourbin_2024/extracted_figures")
DEFAULT_TARGET_JSON = Path("data/gourbin_2024/figure_targets.json")
DEFAULT_REPORT = Path("results/gourbin_2024/extracted_target_summary.md")


def read_lines(path: Path) -> dict[tuple[str, str], dict[str, Any]]:
    groups: dict[tuple[str, str], dict[str, Any]] = {}
    if not path.exists():
        return groups
    with path.open("r", newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            key = (row["figure"], row["line_id"])
            item = groups.setdefault(
                key,
                {
                    "figure": row["figure"],
                    "line_id": int(row["line_id"]),
                    "path": row["path"],
                    "label": row["label"],
                    "x": [],
                    "y": [],
                    "z": [],
                },
            )
            item["x"].append(float(row["x"]))
            item["y"].append(float(row["y"]))
            if row.get("z"):
                item["z"].append(float(row["z"]))
    return groups


def parse_rate(label: str) -> float | None:
    match = re.search(r"([0-9.]+e[+-]?[0-9]+)", label)
    if not match:
        return None
    return float(match.group(1))


def interp_at(x: np.ndarray, y: np.ndarray, target_x: float) -> float | None:
    order = np.argsort(x)
    xs = x[order]
    ys = y[order]
    unique = np.unique(xs)
    if unique.size < 2 or target_x < xs[0] or target_x > xs[-1]:
        return None
    finite = np.isfinite(ys)
    positive = finite & (ys > 0.0)
    if np.count_nonzero(positive) >= 2 and np.nanmax(ys[positive]) / np.nanmin(ys[positive]) > 100.0:
        return float(10.0 ** np.interp(target_x, xs[positive], np.log10(ys[positive])))
    return float(np.interp(target_x, xs[finite], ys[finite]))


def summarize_figure2(groups: dict[tuple[str, str], dict[str, Any]]) -> list[dict[str, Any]]:
    rows = []
    for (_figure, _line_id), item in groups.items():
        if item["figure"] != "Figure2.fig":
            continue
        x = np.asarray(item["x"], dtype=float)
        y = np.asarray(item["y"], dtype=float)
        finite = np.isfinite(x) & np.isfinite(y)
        x = x[finite]
        y = y[finite]
        if x.size == 0:
            continue
        max_idx = int(np.argmax(y))
        rows.append(
            {
                "injection_rate_per_s": parse_rate(item["label"]),
                "label": item["label"],
                "point_count": int(x.size),
                "z_min_m": float(np.min(x)),
                "z_max_m": float(np.max(x)),
                "max_low_energy_density_m3": float(np.max(y)),
                "z_at_max_density_m": float(x[max_idx]),
                "density_at_200m_m3": interp_at(x, y, 200.0),
                "density_at_300m_m3": interp_at(x, y, 300.0),
                "density_at_400m_m3": interp_at(x, y, 400.0),
            }
        )
    return sorted(rows, key=lambda row: row["injection_rate_per_s"] or 0.0)


def summarize_figure4(groups: dict[tuple[str, str], dict[str, Any]]) -> list[dict[str, Any]]:
    rows = []
    for (_figure, _line_id), item in groups.items():
        if item["figure"] != "Figure4.fig":
            continue
        x = np.asarray(item["x"], dtype=float)
        y = np.asarray(item["y"], dtype=float)
        finite = np.isfinite(x) & np.isfinite(y)
        x = x[finite]
        y = y[finite]
        if x.size == 0:
            continue
        order = np.argsort(x)
        x = x[order]
        y = y[order]
        closest = int(np.argmin(np.abs(x - 5.0e15)))
        rows.append(
            {
                "quantity": item["label"] or f"line_{item['line_id']}",
                "point_count": int(x.size),
                "min_injected_electrons": float(np.min(x)),
                "max_injected_electrons": float(np.max(x)),
                "final_count_at_max_injected": float(y[-1]),
                "closest_to_5e15_injected": float(x[closest]),
                "count_closest_to_5e15_injected": float(y[closest]),
            }
        )
    return rows


def summarize_figure3(groups: dict[tuple[str, str], dict[str, Any]]) -> dict[str, Any]:
    electron_curves = []
    photon_curves = []
    for (_figure, _line_id), item in groups.items():
        if item["figure"] != "Figure3.fig":
            continue
        label = item["label"]
        x = np.asarray(item["x"], dtype=float)
        y = np.asarray(item["y"], dtype=float)
        finite = np.isfinite(x) & np.isfinite(y)
        x = x[finite]
        y = y[finite]
        if x.size == 0:
            continue
        order = np.argsort(x)
        x = x[order]
        y = y[order]
        quantity = "electrons" if "electron" in label.lower() else "photons" if "photon" in label.lower() else ""
        if not quantity:
            continue
        max_idx = int(np.argmax(y))
        row = {
            "quantity": quantity,
            "injection_rate_per_s": parse_rate(label),
            "label": label,
            "point_count": int(x.size),
            "time_min_s": float(np.min(x)),
            "time_max_s": float(np.max(x)),
            "final_count": float(y[-1]),
            "max_count": float(np.max(y)),
            "time_at_max_count_s": float(x[max_idx]),
        }
        if quantity == "electrons":
            electron_curves.append(row)
        else:
            photon_curves.append(row)

    electron_curves = sorted(electron_curves, key=lambda row: row["injection_rate_per_s"] or 0.0)
    photon_curves = sorted(photon_curves, key=lambda row: row["injection_rate_per_s"] or 0.0)
    status = "extracted" if electron_curves and photon_curves else "hash_verified_but_not_extracted_in_python"
    return {
        "status": status,
        "electron_curves": electron_curves,
        "photon_curves": photon_curves,
        "electron_curve_count": len(electron_curves),
        "photon_curve_count": len(photon_curves),
    }


def summarize_figure1(groups: dict[tuple[str, str], dict[str, Any]], extracted_dir: Path) -> dict[str, Any]:
    lines = []
    for (_figure, _line_id), item in groups.items():
        if item["figure"] != "Figure1.fig":
            continue
        x = np.asarray(item["x"], dtype=float)
        y = np.asarray(item["y"], dtype=float)
        finite = np.isfinite(x) & np.isfinite(y)
        x = x[finite]
        y = y[finite]
        if x.size == 0:
            continue
        lines.append(
            {
                "line_id": item["line_id"],
                "label": item["label"],
                "point_count": int(x.size),
                "x_min": float(np.min(x)),
                "x_max": float(np.max(x)),
                "y_min": float(np.min(y)),
                "y_max": float(np.max(y)),
            }
        )
    image_npz = extracted_dir / "Figure1_image_000.npz"
    image_summary = None
    if image_npz.exists():
        payload = np.load(image_npz)
        c = np.asarray(payload["c"], dtype=float)
        finite = c[np.isfinite(c)]
        image_summary = {
            "npz_path": str(image_npz),
            "c_shape": list(c.shape),
            "c_min": float(np.min(finite)) if finite.size else None,
            "c_max": float(np.max(finite)) if finite.size else None,
            "c_mean": float(np.mean(finite)) if finite.size else None,
            "interpretation": "CData appears to be log10 low-energy electron density",
        }
    return {"lines": lines, "image": image_summary}


def write_report(path: Path, targets: dict[str, Any]) -> None:
    fig2 = targets["figure2_density_profiles"]
    fig4 = targets["figure4_final_counts"]
    fig3 = targets["figure3_time_series"]
    lines = [
        "# Extracted Gourbin 2024 Figure Targets",
        "",
        "Generated by `scripts/summarize_gourbin_figure_targets.py` from the verified Figshare `.fig` files.",
        "",
        "## Figure 2",
        "",
        f"- Extracted profiles: `{len(fig2)}`.",
        f"- Maximum extracted low-energy density: `{targets['derived_bands']['figure2_max_density_m3']:.6g} m^-3`.",
        f"- First extracted profile exceeding `1e14 m^-3`: `{targets['derived_bands']['first_rate_exceeding_1e14_per_s']:.6g} s^-1`.",
        "",
        "## Figure 4",
        "",
    ]
    for item in fig4:
        lines.append(
            f"- {item['quantity']}: `{item['count_closest_to_5e15_injected']:.6g}` "
            f"at `{item['closest_to_5e15_injected']:.6g}` injected electrons."
        )
    lines.extend(
        [
            "",
            "## Figure 3",
            "",
        ]
    )
    if fig3.get("status") == "extracted":
        lines.extend(
            [
                f"- Extracted electron curves: `{fig3['electron_curve_count']}`.",
                f"- Extracted photon curves: `{fig3['photon_curve_count']}`.",
                f"- Highest-rate final electron count: `{targets['derived_bands']['figure3_highest_rate_final_electrons']:.6g}`.",
                f"- Highest-rate final photon count: `{targets['derived_bands']['figure3_highest_rate_final_photons']:.6g}`.",
            ]
        )
    else:
        lines.append(
            "Figure 3 is present and hash-verified, but the local Python extraction sees it as a MATLAB MCOS figure without plot children. "
            "Run `scripts/extract_gourbin_figures.py --external-command matlab` or `--external-command octave` on a machine with MATLAB/Octave to export those time-series curves."
        )
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--extracted-dir", type=Path, default=DEFAULT_EXTRACTED_DIR)
    parser.add_argument("--target-json", type=Path, default=DEFAULT_TARGET_JSON)
    parser.add_argument("--report", type=Path, default=DEFAULT_REPORT)
    args = parser.parse_args()

    groups = read_lines(args.extracted_dir / "all_lines.csv")
    fig2 = summarize_figure2(groups)
    fig3 = summarize_figure3(groups)
    fig4 = summarize_figure4(groups)
    fig1 = summarize_figure1(groups, args.extracted_dir)
    exceeding_1e14 = [
        row["injection_rate_per_s"]
        for row in fig2
        if row["injection_rate_per_s"] is not None
        and row["max_low_energy_density_m3"] >= 1.0e14
    ]
    targets = {
        "figure1_density_map": fig1,
        "figure2_density_profiles": fig2,
        "figure3_time_series": fig3,
        "figure4_final_counts": fig4,
        "derived_bands": {
            "figure2_max_density_m3": max(row["max_low_energy_density_m3"] for row in fig2)
            if fig2
            else None,
            "first_rate_exceeding_1e14_per_s": min(exceeding_1e14) if exceeding_1e14 else None,
            "figure4_electron_count_near_5e15_injected": next(
                (
                    row["count_closest_to_5e15_injected"]
                    for row in fig4
                    if row["quantity"].lower().startswith("electron")
                ),
                None,
            ),
            "figure4_photon_count_near_5e15_injected": next(
                (
                    row["count_closest_to_5e15_injected"]
                    for row in fig4
                    if row["quantity"].lower().startswith("photon")
                ),
                None,
            ),
            "figure3_highest_rate_final_electrons": next(
                (
                    row["final_count"]
                    for row in fig3.get("electron_curves", [])
                    if row["injection_rate_per_s"] == max(
                        item["injection_rate_per_s"] for item in fig3.get("electron_curves", [])
                    )
                ),
                None,
            )
            if fig3.get("electron_curves")
            else None,
            "figure3_highest_rate_final_photons": next(
                (
                    row["final_count"]
                    for row in fig3.get("photon_curves", [])
                    if row["injection_rate_per_s"] == max(
                        item["injection_rate_per_s"] for item in fig3.get("photon_curves", [])
                    )
                ),
                None,
            )
            if fig3.get("photon_curves")
            else None,
        },
    }
    args.target_json.parent.mkdir(parents=True, exist_ok=True)
    args.target_json.write_text(json.dumps(targets, indent=2, sort_keys=True), encoding="utf-8")
    write_report(args.report, targets)
    print(f"Wrote {args.target_json}")
    print(f"Wrote {args.report}")


if __name__ == "__main__":
    main()
