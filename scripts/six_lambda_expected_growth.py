"""Plot expected exponential growth for the generated six-length cases."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "cases" / "case_manifest.json"
OUT = ROOT / "results"


def main() -> None:
    cases = json.loads(MANIFEST.read_text(encoding="utf-8"))
    OUT.mkdir(exist_ok=True)
    csv_path = OUT / "six_lambda_expected_growth.csv"
    rows = []

    for case in cases:
        if "6lambda" not in case["name"]:
            continue
        z = np.linspace(0.0, case["domain_length_m"], 97)
        lam = case["avalanche_length_m"]
        n0 = case["seed_count"]
        expected = n0 * np.exp(z / lam)
        for zi, ni in zip(z, expected):
            rows.append(
                {
                    "case": case["name"],
                    "efield_v_per_m": case["efield_v_per_m"],
                    "z_m": float(zi),
                    "z_over_lambda": float(zi / lam),
                    "expected_weighted_count": float(ni),
                }
            )

    with csv_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    try:
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(8, 4.8), dpi=160)
        for case in cases:
            if "6lambda" not in case["name"]:
                continue
            z_over_lambda = np.linspace(0.0, case["realized_avalanche_lengths"], 97)
            ax.plot(
                z_over_lambda,
                case["seed_count"] * np.exp(z_over_lambda),
                label=f"{case['efield_v_per_m'] / 1e6:g} MV/m",
            )
        ax.set_yscale("log")
        ax.set_xlabel("distance / avalanche length")
        ax.set_ylabel("expected weighted count")
        ax.legend(title="E field")
        fig.tight_layout()
        fig.savefig(OUT / "six_lambda_expected_growth.png")
        plt.close(fig)
    except Exception as exc:
        print(f"Plotting skipped: {exc}")

    print(f"Wrote {csv_path}")


if __name__ == "__main__":
    main()
