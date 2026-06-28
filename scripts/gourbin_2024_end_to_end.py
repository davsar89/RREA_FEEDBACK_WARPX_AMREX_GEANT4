"""End-to-end Gourbin 2024 reproduction/evaluation pipeline.

This is the one-command driver for the cleaned workflow.  It fixes the paper
setup, regenerates deterministic weighted seed schedules when needed, runs the
self-consistent RZ evaluation scan, makes final plots, writes a report, and can
also launch guarded PyWarpX native feedback pilots for the same high/low cases.
"""

from __future__ import annotations

import argparse
import json
import os
import shlex
import subprocess
import sys
import time
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT_DIR = ROOT / "results" / "gourbin_2024" / "final_evaluation"
DEFAULT_NATIVE_OUTPUT_DIR = ROOT / "runs_gourbin_2024" / "native_feedback_final_pilots"
SEED_MANIFEST = ROOT / "cases" / "gourbin_2024" / "seed_schedules" / "seed_schedule_manifest.json"
CASE_MATRIX = ROOT / "cases" / "gourbin_2024" / "case_matrix.json"
REFERENCE_TABLES = {
    "estar": ROOT / "data" / "gourbin_2024" / "reference_tables" / "nist_estar_air.csv",
    "xcom": ROOT / "data" / "gourbin_2024" / "reference_tables" / "nist_xcom_air.csv",
    "seltzer_berger": ROOT
    / "data"
    / "gourbin_2024"
    / "reference_tables"
    / "seltzer_berger_bremx_air_mixture.csv",
}




def json_clean(value: Any) -> Any:
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, float):
        return value if value == value and value not in (float("inf"), float("-inf")) else None
    if isinstance(value, dict):
        return {key: json_clean(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_clean(item) for item in value]
    return value

def run_command(
    command: list[str],
    *,
    cwd: Path = ROOT,
    log_handle: Any | None = None,
    check: bool = True,
    env: dict[str, str] | None = None,
) -> subprocess.CompletedProcess[str]:
    text = " ".join(shlex.quote(part) for part in command)
    print(f"+ {text}")
    if log_handle is not None:
        log_handle.write(f"+ {text}\n")
        log_handle.flush()
    merged_env = os.environ.copy()
    if env:
        merged_env.update(env)
    proc = subprocess.run(
        command,
        cwd=cwd,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        env=merged_env,
    )
    if log_handle is not None:
        log_handle.write(proc.stdout)
        if proc.stdout and not proc.stdout.endswith("\n"):
            log_handle.write("\n")
        log_handle.flush()
    else:
        print(proc.stdout, end="")
    if check and proc.returncode != 0:
        raise subprocess.CalledProcessError(proc.returncode, command, output=proc.stdout)
    return proc


def seed_schedule_csvs_exist() -> bool:
    if not SEED_MANIFEST.exists():
        return False
    try:
        manifest = json.loads(SEED_MANIFEST.read_text(encoding="utf-8"))
    except json.JSONDecodeError:
        return False
    cases = manifest.get("cases", []) if isinstance(manifest, dict) else []
    if not cases:
        return False
    for case in cases:
        raw = case.get("schedule_path", "")
        path = Path(raw)
        if not path.is_absolute():
            candidates = [ROOT / path, SEED_MANIFEST.parent / path, SEED_MANIFEST.parent.parent / path]
            if not any(candidate.exists() for candidate in candidates):
                return False
        elif not path.exists():
            return False
    return True


def ensure_seed_inputs(log_handle: Any) -> list[dict[str, Any]]:
    generated: list[dict[str, Any]] = []
    if not CASE_MATRIX.exists():
        run_command([sys.executable, "scripts/generate_gourbin_case_matrix.py"], log_handle=log_handle)
        generated.append({"artifact": str(CASE_MATRIX.relative_to(ROOT)), "generated": True})
    if not seed_schedule_csvs_exist():
        run_command([sys.executable, "scripts/generate_gourbin_seed_schedules.py"], log_handle=log_handle)
        generated.append({"artifact": str(SEED_MANIFEST.relative_to(ROOT)), "generated": True})
    else:
        generated.append({"artifact": str(SEED_MANIFEST.relative_to(ROOT)), "generated": False})
    if not seed_schedule_csvs_exist():
        raise RuntimeError("Seed schedule generation did not produce all per-rate CSV files.")
    return generated


def fidelity_flags(policy: str) -> tuple[list[str], dict[str, Any]]:
    present = {name: path.exists() for name, path in REFERENCE_TABLES.items()}
    metadata: dict[str, Any] = {"policy": policy, "reference_tables_present": present}
    if policy == "robust":
        metadata["selected"] = "robust_internal_closure"
        return [], metadata
    missing = [name for name, ok in present.items() if not ok]
    if policy == "reference" and missing:
        raise FileNotFoundError(
            "Missing reference table(s) required by --physics-fidelity reference: "
            + ", ".join(missing)
        )
    if not missing:
        metadata["selected"] = "reference_tables"
        return [
            "--electron-energy-loss-model",
            "estar",
            "--photon-source-spectrum-model",
            "seltzer_berger",
            "--photon-source-angular-model",
            "bethe_heitler",
            "--photon-attenuation-model",
            "xcom_events",
            "--enable-electron-multiple-scattering",
        ], metadata
    metadata["selected"] = "robust_internal_closure_missing_reference_tables"
    metadata["missing_reference_tables"] = missing
    return [], metadata


def run_reduced_scan(args: argparse.Namespace, log_handle: Any) -> dict[str, Any]:
    reduced_dir = args.output_dir / "self_consistent_rz_scan"
    flags, fidelity = fidelity_flags(args.physics_fidelity)
    command = [
        sys.executable,
        "scripts/gourbin_reduced_rz_model.py",
        "--output-dir",
        str(reduced_dir),
        "--seed-schedule-manifest",
        str(SEED_MANIFEST),
        "--seed-sampling-mode",
        "stratified",
        "--transport-sampling-mode",
        "stratified",
        "--particle-grid-coupling",
        "linear",
        "--merge-strategy",
        "systematic_resample",
        "--max-active-electron-mps",
        str(args.max_active_electron_mps),
        "--max-active-photon-mps",
        str(args.max_active_photon_mps),
        "--max-active-positron-mps",
        str(args.max_active_positron_mps),
        "--max-seed-macro-particles",
        str(args.max_seed_macro_particles),
        "--snapshot-rate",
        str(args.snapshot_rate),
        "--snapshot-count",
        str(args.snapshot_count),
        "--random-seed",
        str(args.random_seed),
        "--dt-ns",
        str(args.dt_ns),
        "--collision-substeps",
        str(args.collision_substeps),
        *flags,
    ]
    if args.rates:
        command.extend(["--rates", *[str(rate) for rate in args.rates]])
    run_command(command, log_handle=log_handle)
    plot_dir = args.output_dir / "final_plots"
    run_command(
        [
            sys.executable,
            "scripts/gourbin_2024_make_final_plots.py",
            str(reduced_dir),
            "--output-dir",
            str(plot_dir),
        ],
        log_handle=log_handle,
    )
    classification_path = plot_dir / "final_classification.json"
    classification = json.loads(classification_path.read_text(encoding="utf-8"))
    return {
        "reduced_scan_dir": str(reduced_dir),
        "final_plot_dir": str(plot_dir),
        "classification": classification,
        "physics_fidelity": fidelity,
    }


def run_native_pilot(
    case_id: str,
    args: argparse.Namespace,
    log_handle: Any,
    *,
    air_model: str,
    max_steps: int,
    dt_override_s: float | None,
) -> dict[str, Any]:
    command = [
        sys.executable,
        "scripts/gourbin_unified_native_feedback_attempt.py",
        "--case-id",
        case_id,
        "--output-dir",
        str(args.native_output_dir / air_model),
        "--radial-cells",
        str(args.native_radial_cells),
        "--axial-cells",
        str(args.native_axial_cells),
        "--max-grid-size",
        str(args.native_max_grid_size),
        "--max-steps",
        str(max_steps),
        "--diagnostic-interval",
        str(args.native_diagnostic_interval),
        "--snapshot-count",
        str(args.native_snapshot_count),
        "--air-model",
        air_model,
        "--low-energy-density-source",
        args.native_low_energy_density_source,
        "--hybrid-closure-source-scale",
        str(args.native_hybrid_closure_source_scale),
    ]
    if dt_override_s is not None:
        command.extend(["--dt-override-s", str(dt_override_s)])
    native_fail_soft = not args.native_strict
    proc = run_command(command, log_handle=log_handle, check=args.native_strict)
    return {
        "case_id": case_id,
        "air_model": air_model,
        "returncode": proc.returncode,
        "max_steps": max_steps,
        "dt_override_s": dt_override_s,
        "output_dir": str(args.native_output_dir / air_model / case_id),
        "failed_soft": proc.returncode != 0 and native_fail_soft,
    }


def run_native_pilots(args: argparse.Namespace, log_handle: Any) -> list[dict[str, Any]]:
    records: list[dict[str, Any]] = []
    if args.run_native_pilots:
        for case_id in args.native_case_ids:
            records.append(
                run_native_pilot(
                    case_id,
                    args,
                    log_handle,
                    air_model=args.native_air_model,
                    max_steps=args.native_max_steps,
                    dt_override_s=args.native_dt_override_s,
                )
            )
    if args.run_native_n2o2_smoke:
        records.append(
            run_native_pilot(
                args.native_n2o2_case_id,
                args,
                log_handle,
                air_model="n2_o2_mcc",
                max_steps=args.native_n2o2_max_steps,
                dt_override_s=args.native_n2o2_dt_override_s,
            )
        )
    return records


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--native-output-dir", type=Path, default=DEFAULT_NATIVE_OUTPUT_DIR)
    parser.add_argument("--physics-fidelity", choices=["auto", "robust", "reference"], default="auto")
    parser.add_argument("--max-active-electron-mps", type=int, default=10_000)
    parser.add_argument("--max-active-photon-mps", type=int, default=10_000)
    parser.add_argument("--max-active-positron-mps", type=int, default=10_000)
    parser.add_argument("--max-seed-macro-particles", type=int, default=10_000)
    parser.add_argument("--snapshot-rate", type=float, default=2.94e21)
    parser.add_argument("--snapshot-count", type=int, default=9)
    parser.add_argument("--random-seed", type=int, default=24608922)
    parser.add_argument("--dt-ns", type=float, default=2.5)
    parser.add_argument("--collision-substeps", type=int, default=1)
    parser.add_argument("--rates", nargs="*", type=float)
    parser.add_argument("--run-native-pilots", action="store_true")
    parser.add_argument("--run-native-n2o2-smoke", action="store_true")
    parser.add_argument("--native-strict", action="store_true", help="Fail the whole pipeline if a native PyWarpX pilot fails.")
    parser.add_argument("--native-case-ids", nargs="+", default=["rate_2.94e13", "rate_2.94e21"])
    parser.add_argument("--native-air-model", choices=["surrogate", "n2_o2_mcc"], default="surrogate")
    parser.add_argument("--native-radial-cells", type=int, default=240)
    parser.add_argument("--native-axial-cells", type=int, default=600)
    parser.add_argument("--native-max-grid-size", type=int, default=32)
    parser.add_argument("--native-max-steps", type=int, default=668)
    parser.add_argument("--native-diagnostic-interval", type=int, default=25)
    parser.add_argument("--native-snapshot-count", type=int, default=9)
    parser.add_argument("--native-dt-override-s", type=float, default=None)
    parser.add_argument(
        "--native-low-energy-density-source",
        choices=["native_subkev", "native_plus_hybrid", "hybrid_closure"],
        default="native_plus_hybrid",
    )
    parser.add_argument("--native-hybrid-closure-source-scale", type=float, default=1.0)
    parser.add_argument("--native-n2o2-case-id", default="rate_2.94e21")
    parser.add_argument("--native-n2o2-max-steps", type=int, default=50)
    parser.add_argument("--native-n2o2-dt-override-s", type=float, default=1.0e-14)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    args.output_dir = args.output_dir.resolve()
    args.native_output_dir = args.native_output_dir.resolve()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    log_path = args.output_dir / "pipeline.log"
    start = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    manifest: dict[str, Any] = {
        "started_utc": start,
        "repo_root": str(ROOT),
        "output_dir": str(args.output_dir),
        "native_output_dir": str(args.native_output_dir),
        "arguments": json_clean(vars(args)),
    }
    with log_path.open("w", encoding="utf-8") as log_handle:
        log_handle.write(f"started_utc={start}\n")
        manifest["seed_inputs"] = ensure_seed_inputs(log_handle)
        manifest["self_consistent_rz_scan"] = run_reduced_scan(args, log_handle)
        manifest["native_pilots"] = run_native_pilots(args, log_handle)
    manifest["finished_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    manifest_path = args.output_dir / "pipeline_manifest.json"
    manifest_path.write_text(
        json.dumps(json_clean(manifest), indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    print(f"Wrote pipeline manifest to {manifest_path}")
    print(f"Final report: {args.output_dir / 'final_plots' / 'final_evaluation_report.md'}")
    print(
        "decision="
        f"{manifest['self_consistent_rz_scan']['classification'].get('decision')}"
    )


if __name__ == "__main__":
    main()
