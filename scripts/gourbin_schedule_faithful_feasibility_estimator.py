"""Estimate schedule-faithful step cost before launching Gourbin WarpX pilots."""

from __future__ import annotations

import argparse
import csv
import json
import math
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from gourbin_pywarpx_final_driver import (  # noqa: E402
    DEFAULT_CONTRACT,
    ROOT,
    load_json,
    resolve_workspace_path,
    select_cases,
    workspace_path,
)


DEFAULT_TARGET_ROWS = [10, 50, 100]


def read_schedule_times(schedule_path: Path, case_id: str, target_max: int) -> list[float]:
    times: list[float] = []
    with schedule_path.open("r", newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            if row.get("case_id") != case_id:
                continue
            times.append(float(row["time_s"]))
            if len(times) >= target_max:
                break
    return times


def estimate_walltime_seconds(
    *,
    steps: int,
    smoke_steps: int | None,
    smoke_walltime_s: float | None,
) -> float | None:
    if not smoke_steps or not smoke_walltime_s or smoke_steps <= 0 or smoke_walltime_s <= 0:
        return None
    return float(steps) * smoke_walltime_s / float(smoke_steps)


def read_smoke_scale(summary_path: Path | None) -> tuple[int | None, float | None, dict[str, Any]]:
    if summary_path is None or not summary_path.exists():
        return None, None, {}
    summary = load_json(summary_path)
    steps = summary.get("paper_domain", {}).get("max_step")
    start = None
    end = None
    provenance_path = summary.get("final_solver_provenance_path")
    if provenance_path:
        path = resolve_workspace_path(str(provenance_path))
        if path.exists():
            provenance = load_json(path)
            start = provenance.get("execution_start_utc")
            end = provenance.get("execution_end_utc")
    walltime_s = None
    if start and end:
        from datetime import datetime

        start_dt = datetime.fromisoformat(str(start).replace("Z", "+00:00"))
        end_dt = datetime.fromisoformat(str(end).replace("Z", "+00:00"))
        walltime_s = max((end_dt - start_dt).total_seconds(), 0.0)
    return (int(steps) if steps is not None else None), walltime_s, summary


def build_estimate(args: argparse.Namespace) -> dict[str, Any]:
    contract = load_json(args.contract_json)
    cases = select_cases(contract, args.case_id)
    if len(cases) != 1 or args.case_id == "all":
        raise SystemExit("This estimator requires one explicit --case-id.")
    case = cases[0]
    case_contract = load_json(resolve_workspace_path(str(case["contract_path"])))
    paper_setup = case_contract["paper_setup"]
    fixed_source = case_contract["fixed_source"]
    schedule_path = resolve_workspace_path(str(fixed_source["seed_schedule_path"]))
    target_rows = sorted(set(int(item) for item in args.target_seed_rows))
    if any(item <= 0 for item in target_rows):
        raise SystemExit("--target-seed-rows values must be positive")
    schedule_times = read_schedule_times(schedule_path, args.case_id, max(target_rows))
    if len(schedule_times) < max(target_rows):
        raise SystemExit(
            f"schedule contains only {len(schedule_times)} matching rows; "
            f"need {max(target_rows)}"
        )
    smoke_steps, smoke_walltime_s, smoke_summary = read_smoke_scale(args.smoke_summary)
    dt_s = float(args.dt_s)
    final_time_s = float(paper_setup["final_time_s"])
    planned_full_steps = int(math.ceil(final_time_s / dt_s))
    rows: list[dict[str, Any]] = []
    for target in target_rows:
        target_time_s = float(schedule_times[target - 1])
        steps = int(math.ceil(target_time_s / dt_s))
        diagnostic_interval = max(1, steps // max(args.snapshot_count - 1, 1))
        walltime_s = estimate_walltime_seconds(
            steps=steps,
            smoke_steps=smoke_steps,
            smoke_walltime_s=smoke_walltime_s,
        )
        rows.append(
            {
                "target_seed_rows": target,
                "target_schedule_time_s": target_time_s,
                "dt_s": dt_s,
                "required_steps": steps,
                "fraction_of_full_paper_time": target_time_s / final_time_s,
                "fraction_of_full_planned_steps": steps / planned_full_steps,
                "suggested_diagnostic_interval": diagnostic_interval,
                "estimated_walltime_s_from_smoke": walltime_s,
                "estimated_walltime_min_from_smoke": (
                    walltime_s / 60.0 if walltime_s is not None else None
                ),
            }
        )
    payload = {
        "generated_by": "scripts/gourbin_schedule_faithful_feasibility_estimator.py",
        "generated_utc": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
        "case_id": args.case_id,
        "contract_json": workspace_path(args.contract_json),
        "case_contract_path": workspace_path(resolve_workspace_path(str(case["contract_path"]))),
        "schedule_path": workspace_path(schedule_path),
        "dt_s": dt_s,
        "final_time_s": final_time_s,
        "planned_full_steps": planned_full_steps,
        "snapshot_count": args.snapshot_count,
        "smoke_summary_path": workspace_path(args.smoke_summary) if args.smoke_summary else None,
        "smoke_steps": smoke_steps,
        "smoke_walltime_s": smoke_walltime_s,
        "smoke_max_rss_bytes": smoke_summary.get("max_rss_bytes"),
        "estimates": rows,
        "resource_policy": {
            "run_expensive_jobs_locally": False,
            "use_olivia_slurm_for_simulations": True,
            "start_with_10_seed_rows": True,
        },
    }
    return payload


def write_outputs(payload: dict[str, Any], output_dir: Path | None) -> None:
    if output_dir is None:
        print(json.dumps(payload, indent=2))
        return
    output_dir.mkdir(parents=True, exist_ok=True)
    json_path = output_dir / "schedule_faithful_feasibility_estimate.json"
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    lines = [
        "# Schedule-Faithful Feasibility Estimate",
        "",
        f"- Case: `{payload['case_id']}`",
        f"- dt: `{payload['dt_s']}` s",
        f"- Full planned steps: `{payload['planned_full_steps']}`",
        "",
        "| target rows | target time (s) | required steps | suggested diagnostic interval | est. walltime min |",
        "| ---: | ---: | ---: | ---: | ---: |",
    ]
    for row in payload["estimates"]:
        wall = row.get("estimated_walltime_min_from_smoke")
        wall_text = "" if wall is None else f"{wall:.2f}"
        lines.append(
            f"| {row['target_seed_rows']} | {row['target_schedule_time_s']:.6e} | "
            f"{row['required_steps']} | {row['suggested_diagnostic_interval']} | {wall_text} |"
        )
    (output_dir / "schedule_faithful_feasibility_estimate.md").write_text(
        "\n".join(lines) + "\n",
        encoding="utf-8",
    )
    print(f"Wrote feasibility estimate to {workspace_path(output_dir)}")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--contract-json", type=Path, default=DEFAULT_CONTRACT)
    parser.add_argument("--case-id", required=True)
    parser.add_argument("--dt-s", type=float, required=True)
    parser.add_argument("--target-seed-rows", type=int, nargs="+", default=DEFAULT_TARGET_ROWS)
    parser.add_argument("--snapshot-count", type=int, default=9)
    parser.add_argument("--smoke-summary", type=Path, default=None)
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=ROOT / "runs_gourbin_2024" / "feasibility_estimates",
    )
    parser.add_argument("--print-only", action="store_true")
    args = parser.parse_args()
    if args.dt_s <= 0.0:
        parser.error("--dt-s must be positive")
    if args.snapshot_count <= 0:
        parser.error("--snapshot-count must be positive")
    if args.print_only:
        args.output_dir = None
    return args


def main() -> None:
    args = parse_args()
    payload = build_estimate(args)
    write_outputs(payload, args.output_dir)


if __name__ == "__main__":
    main()
