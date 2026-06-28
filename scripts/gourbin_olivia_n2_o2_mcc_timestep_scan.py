"""Generate, submit, and collect OLIVIA Slurm N2/O2 MCC timestep smokes.

The default mode is conservative: write Slurm scripts and metadata, but do not
submit unless --submit is given.  This keeps the expensive part explicit while
making the exact OLIVIA commands reproducible.
"""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
from datetime import datetime, timezone
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_REMOTE_ROOT = Path("/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke")
DEFAULT_REMOTE_REPO = DEFAULT_REMOTE_ROOT / "repo"
DEFAULT_REMOTE_RUN_ROOT = DEFAULT_REMOTE_ROOT / "runs" / "n2_o2_mcc_timestep_scan"
DEFAULT_CONTAINER = DEFAULT_REMOTE_ROOT / "containers" / "warpx-conda" / "bin" / "python"
DEFAULT_TIMESTEPS = [1.0e-14, 5.0e-15, 2.0e-15, 1.0e-15, 5.0e-16]


def utc_stamp() -> str:
    return datetime.now(timezone.utc).strftime("%Y%m%d_%H%M%S")


def workspace_path(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(ROOT)).replace("\\", "/")
    except Exception:
        return str(path).replace("\\", "/")


def dt_label(dt_s: float) -> str:
    return f"{dt_s:.1e}".replace(".", "p").replace("-", "m").replace("+", "p")


def shell_path(path: Path) -> str:
    return str(path).replace("\\", "/")


def build_slurm_script(
    *,
    job_name: str,
    repo_dir: Path,
    remote_run_root: Path,
    output_dir: Path,
    container: Path,
    dt_s: float,
    max_steps: int,
    particle_count: int,
    mem: str,
    time_limit: str,
    account: str | None,
    partition: str | None,
) -> str:
    account_line = f"#SBATCH --account={account}\n" if account else ""
    partition_line = f"#SBATCH --partition={partition}\n" if partition else ""
    return f"""#!/bin/bash
#SBATCH --job-name={job_name}
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem={mem}
#SBATCH --time={time_limit}
{account_line}{partition_line}#SBATCH --output={shell_path(remote_run_root / "logs" / (job_name + "-%j.out"))}
#SBATCH --error={shell_path(remote_run_root / "logs" / (job_name + "-%j.err"))}

set -euo pipefail

unset PYTHONPATH PYTHONHOME PYTHONUSERBASE
unset EBROOTSCIPYMINBUNDLE EBVERSIONSCIPYMINBUNDLE EBROOTPYTHON EBVERSIONPYTHON
export PYTHONNOUSERSITE=1
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export MPLBACKEND=Agg

mkdir -p {shell_path(output_dir)}
cd {shell_path(repo_dir)}

    {shell_path(container)} scripts/gourbin_pywarpx_n2_o2_mcc_smoke.py \\
  --max-steps {max_steps} \\
  --particle-count {particle_count} \\
  --dt-s {dt_s:.17e} \\
  --output-dir {shell_path(output_dir)}
"""


def generate_scripts(args: argparse.Namespace) -> dict[str, Any]:
    stamp = args.stamp or utc_stamp()
    remote_run_root = args.remote_run_root / stamp
    plan_dir = args.plan_dir or (ROOT / "runs_gourbin_2024" / "olivia_slurm_plans" / f"n2_o2_mcc_timestep_scan_{stamp}")
    script_dir = plan_dir / "slurm_scripts"
    script_dir.mkdir(parents=True, exist_ok=True)

    if args.submit:
        remote_run_root.mkdir(parents=True, exist_ok=True)
        (remote_run_root / "logs").mkdir(parents=True, exist_ok=True)

    jobs: list[dict[str, Any]] = []
    for dt_s in args.timesteps:
        label = dt_label(float(dt_s))
        job_name = f"n2o2_dt_{label}"
        output_dir = remote_run_root / f"dt_{label}"
        script_text = build_slurm_script(
            job_name=job_name,
            repo_dir=args.remote_repo,
            remote_run_root=remote_run_root,
            output_dir=output_dir,
            container=args.container,
            dt_s=float(dt_s),
            max_steps=args.max_steps,
            particle_count=args.particle_count,
            mem=args.mem,
            time_limit=args.time_limit,
            account=args.account,
            partition=args.partition,
        )
        script_path = script_dir / f"{job_name}.slurm"
        script_path.write_text(script_text, encoding="utf-8")
        jobs.append(
            {
                "dt_s": float(dt_s),
                "label": label,
                "job_name": job_name,
                "script_path": workspace_path(script_path),
                "remote_output_dir": shell_path(output_dir),
                "submitted": False,
                "job_id": None,
            }
        )

    plan = {
        "generated_by": "scripts/gourbin_olivia_n2_o2_mcc_timestep_scan.py",
        "generated_utc": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
        "mode": "submit" if args.submit else "dry_run" if args.dry_run else "generate_only",
        "plan_dir": workspace_path(plan_dir),
        "remote_run_root": shell_path(remote_run_root),
        "remote_repo": shell_path(args.remote_repo),
        "container": shell_path(args.container),
        "max_steps": args.max_steps,
        "particle_count": args.particle_count,
        "mem": args.mem,
        "time_limit": args.time_limit,
        "account": args.account,
        "partition": args.partition,
        "jobs": jobs,
    }

    if args.submit:
        for job in jobs:
            script_path = ROOT / job["script_path"] if not Path(job["script_path"]).is_absolute() else Path(job["script_path"])
            result = subprocess.run(
                ["sbatch", "--parsable", str(script_path)],
                check=False,
                text=True,
                capture_output=True,
            )
            job["submit_returncode"] = result.returncode
            job["submit_stdout"] = result.stdout.strip()
            job["submit_stderr"] = result.stderr.strip()
            if result.returncode == 0 and result.stdout.strip():
                job["submitted"] = True
                job["job_id"] = result.stdout.strip().split(";", 1)[0]

    plan_path = plan_dir / "timestep_scan_plan.json"
    plan_path.write_text(json.dumps(plan, indent=2) + "\n", encoding="utf-8")
    md_lines = [
        "# N2/O2 MCC Timestep Scan Plan",
        "",
        f"- Mode: `{plan['mode']}`",
        f"- Remote run root: `{plan['remote_run_root']}`",
        f"- Max steps: `{args.max_steps}`",
        f"- Particle count: `{args.particle_count}`",
        f"- Slurm memory: `{args.mem}`",
        "",
        "## Jobs",
        "",
    ]
    for job in jobs:
        md_lines.append(
            f"- `{job['label']}` dt=`{job['dt_s']:.3e}` script=`{job['script_path']}` "
            f"submitted=`{job['submitted']}` job_id=`{job['job_id']}`"
        )
    (plan_dir / "timestep_scan_plan.md").write_text("\n".join(md_lines) + "\n", encoding="utf-8")
    return plan


def parse_log_warnings(log_dir: Path, job_name: str) -> dict[str, Any]:
    lines: list[str] = []
    if log_dir.exists():
        for path in sorted(log_dir.glob(f"{job_name}-*.out")) + sorted(log_dir.glob(f"{job_name}-*.err")):
            try:
                text = path.read_text(encoding="utf-8", errors="replace")
            except Exception:
                continue
            for line in text.splitlines():
                lower = line.lower()
                if "mcc" in lower or "dt is too large" in lower or "timestep" in lower:
                    lines.append(line.strip())
    strong = [line for line in lines if "dt is too large" in line.lower()]
    return {
        "mcc_warning_line_count": len(lines),
        "mcc_dt_too_large_count": len(strong),
        "warning_excerpt": lines[:12],
    }


def read_sacct(job_ids: list[str]) -> dict[str, dict[str, str]]:
    if not job_ids or shutil.which("sacct") is None:
        return {}
    result = subprocess.run(
        [
            "sacct",
            "-P",
            "-n",
            "-j",
            ",".join(job_ids),
            "--format=JobIDRaw,State,Elapsed,MaxRSS",
        ],
        check=False,
        text=True,
        capture_output=True,
    )
    if result.returncode != 0:
        return {}
    records: dict[str, dict[str, str]] = {}
    for line in result.stdout.splitlines():
        parts = line.split("|")
        if len(parts) < 4:
            continue
        job_id, state, elapsed, max_rss = parts[:4]
        if "." in job_id:
            continue
        records[job_id] = {
            "state": state,
            "elapsed": elapsed,
            "max_rss": max_rss,
        }
    return records


def collect_results(run_root: Path, plan_json: Path | None) -> dict[str, Any]:
    plan: dict[str, Any] = {}
    jobs: list[dict[str, Any]] = []
    if plan_json and plan_json.exists():
        plan = json.loads(plan_json.read_text(encoding="utf-8"))
        jobs = list(plan.get("jobs", []))
    if not jobs:
        for summary_path in sorted(run_root.glob("dt_*/n2_o2_mcc_smoke_summary.json")):
            label = summary_path.parent.name.removeprefix("dt_")
            jobs.append({"label": label, "job_name": f"n2o2_dt_{label}", "job_id": None})

    sacct = read_sacct([str(job["job_id"]) for job in jobs if job.get("job_id")])
    collected: list[dict[str, Any]] = []
    for job in jobs:
        label = str(job["label"])
        summary_path = run_root / f"dt_{label}" / "n2_o2_mcc_smoke_summary.json"
        summary: dict[str, Any] = {}
        if summary_path.exists():
            summary = json.loads(summary_path.read_text(encoding="utf-8"))
        species = summary.get("openpmd_readback", {}).get("species", {})
        job_id = str(job.get("job_id") or "")
        row = {
            "label": label,
            "dt_s": summary.get("dt_s", job.get("dt_s")),
            "job_name": job.get("job_name"),
            "job_id": job.get("job_id"),
            "slurm": sacct.get(job_id, {}),
            "summary_path": shell_path(summary_path),
            "summary_status": summary.get("status", "missing"),
            "validation_error_count": summary.get("validation_error_count"),
            "max_rss_bytes": summary.get("max_rss_bytes"),
            "readback_backend": summary.get("openpmd_readback", {}).get("readback_backend"),
            "electrons_macro_particles": species.get("electrons", {}).get("macro_particle_count"),
            "n2_ion_macro_particles": species.get("n2_ions", {}).get("macro_particle_count"),
            "o2_ion_macro_particles": species.get("o2_ions", {}).get("macro_particle_count"),
            "n2_ion_weight": species.get("n2_ions", {}).get("weight_sum"),
            "o2_ion_weight": species.get("o2_ions", {}).get("weight_sum"),
            **parse_log_warnings(run_root / "logs", str(job.get("job_name", f"n2o2_dt_{label}"))),
        }
        collected.append(row)

    viable = [
        row for row in collected
        if row.get("summary_status") == "passed" and int(row.get("mcc_dt_too_large_count") or 0) == 0
    ]
    chosen = max(viable, key=lambda row: float(row["dt_s"])) if viable else None
    payload = {
        "generated_by": "scripts/gourbin_olivia_n2_o2_mcc_timestep_scan.py",
        "collected_utc": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
        "run_root": shell_path(run_root),
        "plan_json": shell_path(plan_json) if plan_json else None,
        "chosen_dt_s": chosen.get("dt_s") if chosen else None,
        "chosen_rule": (
            "largest_passed_dt_without_mcc_dt_warning"
            if chosen
            else "no_passed_warning_free_timestep_found"
        ),
        "jobs": collected,
    }
    (run_root / "n2_o2_mcc_timestep_scan_summary.json").write_text(
        json.dumps(payload, indent=2) + "\n",
        encoding="utf-8",
    )
    lines = [
        "# N2/O2 MCC Timestep Scan Summary",
        "",
        f"- Run root: `{payload['run_root']}`",
        f"- Chosen dt: `{payload['chosen_dt_s']}`",
        f"- Rule: `{payload['chosen_rule']}`",
        "",
        "| dt_s | status | dt-warning count | MaxRSS | N2+ MPs | O2+ MPs |",
        "| --- | --- | ---: | --- | ---: | ---: |",
    ]
    for row in collected:
        max_rss = row.get("slurm", {}).get("max_rss") or row.get("max_rss_bytes") or ""
        lines.append(
            f"| {row.get('dt_s')} | {row.get('summary_status')} | "
            f"{row.get('mcc_dt_too_large_count')} | {max_rss} | "
            f"{row.get('n2_ion_macro_particles')} | {row.get('o2_ion_macro_particles')} |"
        )
    (run_root / "n2_o2_mcc_timestep_scan_summary.md").write_text(
        "\n".join(lines) + "\n",
        encoding="utf-8",
    )
    return payload


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dry-run", action="store_true", help="Generate scripts only.")
    parser.add_argument("--submit", action="store_true", help="Submit generated scripts with sbatch.")
    parser.add_argument("--collect", type=Path, default=None, help="Collect an existing run root and exit.")
    parser.add_argument("--plan-json", type=Path, default=None, help="Plan JSON for --collect.")
    parser.add_argument("--stamp", default=None)
    parser.add_argument("--plan-dir", type=Path, default=None)
    parser.add_argument("--remote-run-root", type=Path, default=DEFAULT_REMOTE_RUN_ROOT)
    parser.add_argument("--remote-repo", type=Path, default=DEFAULT_REMOTE_REPO)
    parser.add_argument("--container", type=Path, default=DEFAULT_CONTAINER)
    parser.add_argument("--timesteps", type=float, nargs="+", default=DEFAULT_TIMESTEPS)
    parser.add_argument("--max-steps", type=int, default=10)
    parser.add_argument("--particle-count", type=int, default=1000)
    parser.add_argument("--mem", default="1G")
    parser.add_argument("--time-limit", default="00:10:00")
    parser.add_argument("--account", default=None)
    parser.add_argument("--partition", default=None)
    args = parser.parse_args()
    if args.submit and args.dry_run:
        parser.error("--submit and --dry-run are mutually exclusive")
    if args.collect is not None and (args.submit or args.dry_run):
        parser.error("--collect cannot be combined with generation/submission flags")
    if args.max_steps <= 0:
        parser.error("--max-steps must be positive")
    if args.particle_count <= 0:
        parser.error("--particle-count must be positive")
    if any(float(dt) <= 0.0 for dt in args.timesteps):
        parser.error("--timesteps values must be positive")
    return args


def main() -> None:
    args = parse_args()
    if args.collect is not None:
        payload = collect_results(args.collect, args.plan_json)
        print(
            "Collected timestep scan; "
            f"run_root={payload['run_root']} chosen_dt={payload['chosen_dt_s']}"
        )
        return
    payload = generate_scripts(args)
    print(
        "Prepared N2/O2 MCC timestep scan; "
        f"mode={payload['mode']} plan_dir={payload['plan_dir']} "
        f"remote_run_root={payload['remote_run_root']} jobs={len(payload['jobs'])}"
    )


if __name__ == "__main__":
    main()
