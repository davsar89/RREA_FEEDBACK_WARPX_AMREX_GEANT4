"""Package photon-transport sensitivity evidence for the Gourbin 2024 study.

This script compares the current same-setup reduced candidate with a bounded
photon-physics variant that keeps the electron source/field setup fixed while
changing only photon spectrum, emission angle, and attenuation treatment.  The
output is diagnostic evidence only; it is not a final candidate promotion.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import subprocess
import sys
from pathlib import Path
from typing import Any


DEFAULT_OUTPUT_DIR = Path("results/gourbin_2024/reduced_rz_photon_transport_sensitivity")
DEFAULT_BASELINE_DIR = Path("runs_gourbin_2024")
DEFAULT_REFERENCE_DIR = Path(
    "results/gourbin_2024/reduced_rz_photon_transport_probe_seltzer_xcom_3rate"
)
DEFAULT_TARGETS_JSON = Path("data/gourbin_2024/figure_targets.json")
DEFAULT_RATES = [2.94e13, 2.94e18, 2.94e21]
PHOTON_ONLY_FIELDS = {
    "photon_source_spectrum_model",
    "photon_source_angular_model",
    "photon_spectrum_bin_count",
    "photon_attenuation_model",
}


def load_json(path: Path) -> dict[str, Any]:
    with path.open("r", encoding="utf-8") as handle:
        return json.load(handle)


def write_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def read_csv(path: Path) -> list[dict[str, Any]]:
    with path.open("r", newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def nearest_rate_row(rows: list[dict[str, Any]], rate: float) -> dict[str, Any]:
    if not rows:
        raise ValueError("No scan rows available")
    best = min(
        rows,
        key=lambda row: abs(float(row["injection_rate_per_s"]) - rate) / rate,
    )
    rel_error = abs(float(best["injection_rate_per_s"]) - rate) / rate
    if rel_error > 1.0e-6:
        raise ValueError(f"Missing requested rate {rate:.6g}; nearest row differs by {rel_error:.3g}")
    return best


def final_targets(targets_path: Path) -> dict[float, dict[str, float]]:
    targets = load_json(targets_path)
    figure3 = targets["figure3_time_series"]
    electron_targets = {
        float(row["injection_rate_per_s"]): float(row["final_count"])
        for row in figure3["electron_curves"]
    }
    photon_targets = {
        float(row["injection_rate_per_s"]): float(row["final_count"])
        for row in figure3["photon_curves"]
    }
    output: dict[float, dict[str, float]] = {}
    for rate, electron_count in electron_targets.items():
        photon_count = photon_targets[rate]
        output[rate] = {
            "target_electrons": electron_count,
            "target_photons": photon_count,
            "target_photon_to_electron_ratio": photon_count / electron_count,
        }
    return output


def factor_to_target(observed: float, target: float) -> float:
    if observed <= 0.0 or target <= 0.0:
        return math.inf
    return max(observed, target) / min(observed, target)


def maybe_run_reference_probe(args: argparse.Namespace) -> None:
    scan = args.reference_dir / "scan_summary.csv"
    if scan.exists():
        existing_rates = {
            round(float(row["injection_rate_per_s"]), 6)
            for row in read_csv(scan)
        }
        required_rates = {round(float(rate), 6) for rate in args.rates}
        if required_rates.issubset(existing_rates):
            return

    if not args.run_missing:
        raise FileNotFoundError(
            f"Reference photon-transport scan is missing requested rates in {scan}. "
            "Re-run with --run-missing to regenerate the bounded probe."
        )

    command = [
        sys.executable,
        "scripts/gourbin_reduced_rz_model.py",
        "--output-dir",
        str(args.reference_dir),
        "--dt-ns",
        "5.0",
        "--growth-rate-scale",
        "4.95",
        "--ionization-source-scale",
        "0.012",
        "--conductivity-density-multiplier",
        "110",
        "--column-conductivity-fraction",
        "0.5",
        "--photon-yield-per-growth-electron",
        "2.4",
        "--photon-yield-per-path-length-m",
        "0.0",
        "--seed-sampling-mode",
        "stratified",
        "--transport-sampling-mode",
        "stratified",
        "--merge-strategy",
        "systematic_resample",
        "--particle-grid-coupling",
        "linear",
        "--photon-source-spectrum-model",
        "seltzer_berger",
        "--photon-source-angular-model",
        "bethe_heitler",
        "--photon-spectrum-bin-count",
        "4",
        "--photon-attenuation-model",
        "xcom",
        "--max-active-electron-mps",
        "10000",
        "--max-active-photon-mps",
        "10000",
        "--rates",
        *[f"{rate:.8g}" for rate in args.rates],
    ]
    print("Running missing photon transport probe:")
    print(" ".join(command))
    subprocess.run(command, check=True)


def config_mismatches(
    baseline_config: dict[str, Any],
    reference_config: dict[str, Any],
) -> list[dict[str, Any]]:
    mismatches = []
    for key, baseline_value in sorted(baseline_config.items()):
        if key in PHOTON_ONLY_FIELDS:
            continue
        if key not in reference_config:
            mismatches.append(
                {"field": key, "baseline": baseline_value, "reference": "<missing>"}
            )
            continue
        reference_value = reference_config[key]
        if baseline_value != reference_value:
            mismatches.append(
                {"field": key, "baseline": baseline_value, "reference": reference_value}
            )
    return mismatches


def variant_rows(
    variant: str,
    variant_label: str,
    rows: list[dict[str, Any]],
    rates: list[float],
    targets: dict[float, dict[str, float]],
) -> list[dict[str, Any]]:
    output: list[dict[str, Any]] = []
    for rate in rates:
        row = nearest_rate_row(rows, rate)
        target = targets[rate]
        electrons = float(row["weighted_high_energy_electrons_ge_1MeV"])
        photons = float(row["weighted_photons_ge_1keV"])
        photon_to_electron = photons / electrons if electrons > 0.0 else math.inf
        item = {
            "variant": variant,
            "variant_label": variant_label,
            "injection_rate_per_s": rate,
            "weighted_high_energy_electrons_ge_1MeV": electrons,
            "weighted_photons_ge_1keV": photons,
            "photon_to_electron_ratio": photon_to_electron,
            "target_electrons": target["target_electrons"],
            "target_photons": target["target_photons"],
            "target_photon_to_electron_ratio": target[
                "target_photon_to_electron_ratio"
            ],
            "electron_factor_to_target": factor_to_target(
                electrons,
                target["target_electrons"],
            ),
            "photon_factor_to_target": factor_to_target(
                photons,
                target["target_photons"],
            ),
            "photon_to_electron_ratio_factor_to_target": factor_to_target(
                photon_to_electron,
                target["target_photon_to_electron_ratio"],
            ),
            "max_low_energy_density_m3": float(row["max_low_energy_density_m3"]),
            "mean_acceleration_field_fraction": float(
                row["mean_acceleration_field_fraction"]
            ),
            "macro_high_energy_electrons": float(row["macro_high_energy_electrons"]),
            "macro_photons": float(row["macro_photons"]),
            "active_electron_macro_particles": float(
                row.get("active_electron_macro_particles", row["macro_high_energy_electrons"])
            ),
            "active_photon_macro_particles": float(
                row.get("active_photon_macro_particles", row["macro_photons"])
            ),
        }
        output.append(item)
    return output


def summarize_variant(rows: list[dict[str, Any]]) -> dict[str, Any]:
    low = min(rows, key=lambda row: float(row["injection_rate_per_s"]))
    high = max(rows, key=lambda row: float(row["injection_rate_per_s"]))
    ratio_low = float(low["photon_to_electron_ratio"])
    ratio_high = float(high["photon_to_electron_ratio"])
    target_low = float(low["target_photon_to_electron_ratio"])
    target_high = float(high["target_photon_to_electron_ratio"])
    return {
        "rates_per_s": [float(row["injection_rate_per_s"]) for row in rows],
        "worst_electron_factor_to_target": max(
            float(row["electron_factor_to_target"]) for row in rows
        ),
        "worst_photon_factor_to_target": max(
            float(row["photon_factor_to_target"]) for row in rows
        ),
        "worst_photon_to_electron_ratio_factor_to_target": max(
            float(row["photon_to_electron_ratio_factor_to_target"]) for row in rows
        ),
        "photon_to_electron_ratio_low_rate": ratio_low,
        "photon_to_electron_ratio_high_rate": ratio_high,
        "photon_to_electron_ratio_high_over_low": (
            ratio_high / ratio_low if ratio_low > 0.0 else math.inf
        ),
        "target_ratio_low_rate": target_low,
        "target_ratio_high_rate": target_high,
        "target_ratio_high_over_low": (
            target_high / target_low if target_low > 0.0 else math.inf
        ),
    }


def build_summary(
    rows: list[dict[str, Any]],
    baseline_config: dict[str, Any],
    reference_config: dict[str, Any],
    args: argparse.Namespace,
) -> dict[str, Any]:
    variants = sorted({str(row["variant"]) for row in rows})
    by_variant = {
        variant: summarize_variant([row for row in rows if row["variant"] == variant])
        for variant in variants
    }
    cap_electrons = min(
        int(baseline_config.get("max_active_electron_mps", 0) or 0),
        int(reference_config.get("max_active_electron_mps", 0) or 0),
    )
    cap_photons = min(
        int(baseline_config.get("max_active_photon_mps", 0) or 0),
        int(reference_config.get("max_active_photon_mps", 0) or 0),
    )
    max_macro_electrons = max(float(row["active_electron_macro_particles"]) for row in rows)
    max_macro_photons = max(float(row["active_photon_macro_particles"]) for row in rows)
    mismatches = config_mismatches(baseline_config, reference_config)
    return {
        "status": "pass",
        "promotion_status": "sensitivity_only_not_final_promotion",
        "model_scope": "reduced_RZ_photon_transport_sensitivity",
        "interpretation": (
            "The same reduced electron-source/field setup is compared with a "
            "table-driven photon spectrum, Bethe-Heitler angular spread, and "
            "XCOM attenuation. This diagnoses photon-physics sensitivity and "
            "is not a final paper-quality reproduction."
        ),
        "rates_per_s": args.rates,
        "variants": variants,
        "case_count": len(rows),
        "variant_summaries": by_variant,
        "same_setup_common_fields_match": len(mismatches) == 0,
        "same_setup_common_field_mismatches": mismatches,
        "photon_physics_fields_varied": sorted(PHOTON_ONLY_FIELDS),
        "macro_particle_cap_electrons": cap_electrons,
        "macro_particle_cap_photons": cap_photons,
        "max_macro_electrons": max_macro_electrons,
        "max_macro_photons": max_macro_photons,
        "macro_particle_semantics": (
            "Electron and photon populations are weighted physical counts "
            "carried by macro-particles; macro-particle counts are reported "
            "separately as RAM/noise diagnostics."
        ),
        "physics_reference_tables": {
            "seltzer_berger_mixture_csv": reference_config.get(
                "seltzer_berger_mixture_csv"
            ),
            "xcom_air_csv": reference_config.get("xcom_air_csv"),
        },
        "inputs": {
            "baseline_scan_summary": str(args.baseline_dir / "scan_summary.csv"),
            "baseline_config": str(args.baseline_dir / "config.json"),
            "reference_scan_summary": str(args.reference_dir / "scan_summary.csv"),
            "reference_config": str(args.reference_dir / "config.json"),
            "targets_json": str(args.targets_json),
        },
    }


def write_report(path: Path, rows: list[dict[str, Any]], summary: dict[str, Any]) -> None:
    lines = [
        "# Reduced RZ Photon Transport Sensitivity",
        "",
        "Generated by `scripts/gourbin_photon_transport_sensitivity.py`.",
        "",
        "This is a diagnostic same-setup photon-physics screen. It compares the current reduced candidate with a variant that changes only photon spectrum, emission angle, and attenuation treatment.",
        "",
        "## Macro-Particle Policy",
        "",
        f"- Active electron cap: `{summary['macro_particle_cap_electrons']}` macro-particles.",
        f"- Active photon cap: `{summary['macro_particle_cap_photons']}` macro-particles.",
        f"- Maximum active electrons observed: `{summary['max_macro_electrons']:.0f}`.",
        f"- Maximum active photons observed: `{summary['max_macro_photons']:.0f}`.",
        "- Physical populations are weighted counts carried by macro-particles.",
        "",
        "## Variant Summary",
        "",
    ]
    for variant, item in summary["variant_summaries"].items():
        lines.extend(
            [
                f"- `{variant}` worst electron factor: `{item['worst_electron_factor_to_target']:.4g}`.",
                f"- `{variant}` worst photon factor: `{item['worst_photon_factor_to_target']:.4g}`.",
                f"- `{variant}` photon/electron high-over-low ratio: `{item['photon_to_electron_ratio_high_over_low']:.4g}` versus target `{item['target_ratio_high_over_low']:.4g}`.",
            ]
        )
    lines.extend(["", "## Cases", ""])
    for row in rows:
        lines.append(
            "- "
            f"`{row['variant']}`, rate `{float(row['injection_rate_per_s']):.2e} s^-1`: "
            f"electrons factor `{float(row['electron_factor_to_target']):.4g}`, "
            f"photons factor `{float(row['photon_factor_to_target']):.4g}`, "
            f"photon/electron `{float(row['photon_to_electron_ratio']):.4g}` "
            f"(target `{float(row['target_photon_to_electron_ratio']):.4g}`)."
        )
    lines.extend(
        [
            "",
            "## Interpretation",
            "",
            "The table-driven photon transport improves some low/mid-rate photon endpoints but does not reproduce the full target photon/electron trend; the highest-rate point moves in the opposite direction. This supports treating the remaining Figure 3 photon mismatch as photon-physics/transport sensitivity, not a scalar yield issue.",
            "",
            "Outputs:",
            "",
            "- `photon_transport_sensitivity_runs.csv`",
            "- `photon_transport_sensitivity_summary.json`",
            "- `photon_transport_sensitivity_report.md`",
        ]
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--baseline-dir", type=Path, default=DEFAULT_BASELINE_DIR)
    parser.add_argument("--reference-dir", type=Path, default=DEFAULT_REFERENCE_DIR)
    parser.add_argument("--targets-json", type=Path, default=DEFAULT_TARGETS_JSON)
    parser.add_argument("--rates", nargs="*", type=float, default=DEFAULT_RATES)
    parser.add_argument(
        "--run-missing",
        action="store_true",
        help="Regenerate the bounded Seltzer/BH/XCOM reference probe if needed.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    maybe_run_reference_probe(args)
    targets = final_targets(args.targets_json)
    baseline_rows = read_csv(args.baseline_dir / "scan_summary.csv")
    reference_rows = read_csv(args.reference_dir / "scan_summary.csv")
    baseline_config = load_json(args.baseline_dir / "config.json")
    reference_config = load_json(args.reference_dir / "config.json")
    rows = []
    rows.extend(
        variant_rows(
            "candidate_monoenergetic_fixed_attenuation",
            "Current bounded same-setup candidate",
            baseline_rows,
            args.rates,
            targets,
        )
    )
    rows.extend(
        variant_rows(
            "seltzer_berger_bethe_heitler_xcom",
            "Seltzer-Berger spectrum, Bethe-Heitler angles, XCOM attenuation",
            reference_rows,
            args.rates,
            targets,
        )
    )
    summary = build_summary(rows, baseline_config, reference_config, args)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    write_csv(args.output_dir / "photon_transport_sensitivity_runs.csv", rows)
    write_json(args.output_dir / "photon_transport_sensitivity_summary.json", summary)
    write_report(args.output_dir / "photon_transport_sensitivity_report.md", rows, summary)
    print(
        "Wrote photon transport sensitivity package; "
        f"cases={len(rows)} variants={len(summary['variants'])}"
    )


if __name__ == "__main__":
    main()
