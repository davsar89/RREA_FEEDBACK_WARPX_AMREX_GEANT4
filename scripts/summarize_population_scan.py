"""Collect population-growth summaries from several analyzed runs."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path


def load_summary(path: Path) -> dict:
    data = json.loads(path.read_text(encoding="utf-8"))
    return {
        "case": path.parent.name,
        "summary_path": str(path),
        "initial_total_electrons": data.get("initial_total_electrons", ""),
        "final_total_electrons": data.get("final_total_electrons", ""),
        "population_multiplier": data.get("population_multiplier", ""),
        "population_efolds": data.get("population_efolds", ""),
        "domain_length_m": data.get("domain_length_m", ""),
        "domain_length_per_population_efold_m": data.get(
            "domain_length_per_population_efold_m", ""
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("summary_paths", nargs="+", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    rows = [load_summary(path) for path in args.summary_paths]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
