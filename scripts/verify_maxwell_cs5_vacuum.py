#!/usr/bin/env python3
"""Verify the vacuum RZ Yee solver and Silver-Mueller boundary.

Runs the stock Maxwell path of the given WarpX build on
cases/maxwell/vacuum_yee_rz_inputs (no rrea.* keys anywhere) and asserts,
from WarpX's own reduced diagnostics:

  LIGHT CONE  the probe 4.4 m from the laser antenna stays quiet until
              95% of the vacuum flight time and has clearly arrived
              one pulse-peak later -- the front moves at c;
  ABSORBER    after the pulse has had 3x the domain-crossing time, the
              remaining field energy is < 2% of peak -- Silver-Mueller
              absorbs rather than reflects;
  SANITY      every sampled energy is finite (CFL 0.9 stable, axis regular).

Exit 0 on pass; nonzero with the failed assertion named. Run inside WSL:

    python3 scripts/verify_maxwell_cs5_vacuum.py \
        --warpx-exe /path/to/warpx.rz \
        --workdir ~/rrea_runs/maxwell_vacuum
"""

from __future__ import annotations

import argparse
import math
import shutil
import subprocess
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
C_M_PER_S = 299792458.0
ANTENNA_TO_PROBE_M = 4.4  # antenna z=-2.4 -> probe z=+2.0
T_PEAK_S = 4.0e-9


def read_reduced(path: Path) -> list[dict[str, str]]:
    """WarpX reduced diagnostics: '#'-prefixed space-separated header, then
    space-separated data rows."""
    lines = path.read_text(encoding="utf-8").splitlines()
    header = lines[0].lstrip("#").split()
    return [dict(zip(header, line.split())) for line in lines[1:] if line]


def column(rows: list[dict[str, str]], needle: str) -> list[float]:
    key = next(k for k in rows[0] if needle in k)
    return [float(r[key]) for r in rows]


def run_deck(args, work: Path, extra: list[str]) -> subprocess.CompletedProcess:
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    deck = REPO / "cases" / "maxwell" / "vacuum_yee_rz_inputs"
    result = subprocess.run(
        ["mpiexec", "-n", str(args.ranks),
         str(args.warpx_exe.expanduser()), str(deck), *extra],
        cwd=work, capture_output=True, text=True)
    (work / "stdout.txt").write_text(result.stdout, encoding="utf-8")
    (work / "stderr.txt").write_text(result.stderr, encoding="utf-8")
    return result


def stage_restart(args) -> int:
    """Maxwell-path checkpoint/restart: a run stopped at step 400 and
    restarted must reproduce the continuous run's field energies."""
    base = args.workdir.expanduser()
    full = run_deck(args, base / "restart_full", [
        "diagnostics.diags_names=chk", "chk.format=checkpoint",
        "chk.diag_type=Full", "chk.intervals=400"])
    if full.returncode != 0:
        print(f"FAIL restart: full run exited {full.returncode}")
        return 1
    resumed = run_deck(args, base / "restart_resumed", [
        f"amr.restart={base / 'restart_full' / 'diags' / 'chk000400'}"])
    if resumed.returncode != 0:
        print(f"FAIL restart: resumed run exited {resumed.returncode}")
        print(resumed.stderr[-500:])
        return 1
    e_full = read_reduced(base / "restart_full" / "diags" / "reducedfiles"
                          / "energy.txt")
    e_res = read_reduced(base / "restart_resumed" / "diags" / "reducedfiles"
                         / "energy.txt")
    step_key = next(k for k in e_full[0] if "step" in k)
    full_by_step = {r[step_key]: float(r[k]) for r in e_full
                    for k in r if "total" in k}
    worst = 0.0
    n = 0
    for r in e_res:
        k = next(c for c in r if "total" in c)
        if r[step_key] in full_by_step and float(r[k]) > 0:
            a, b = full_by_step[r[step_key]], float(r[k])
            worst = max(worst, abs(a - b) / max(abs(a), abs(b)))
            n += 1
    if n < 10 or worst > 1e-9:
        print(f"FAIL restart: {n} overlapping samples, worst rel diff {worst:.2e}")
        return 1
    print(f"PASS restart: {n} overlapping energy samples, worst rel diff {worst:.2e}")
    return 0


def stage_cfl(args) -> int:
    """Negative test: CFL > 1 must manifest as detectable instability --
    the sanity gate every real run carries has to be able to see it."""
    work = args.workdir.expanduser() / "cfl_violation"
    run_deck(args, work, ["warpx.cfl=1.05", "max_step=600"])
    try:
        energy = read_reduced(work / "diags" / "reducedfiles" / "energy.txt")
        e_total = column(energy, "total")
    except (FileNotFoundError, StopIteration):
        print("PASS cfl: violating run died before producing diagnostics")
        return 0
    finite = [v for v in e_total if math.isfinite(v)]
    grew = finite and max(finite) > 1e6 * max(finite[0], 1e-300)
    if all(math.isfinite(v) for v in e_total) and not grew:
        print("FAIL cfl: CFL 1.05 ran stable -- the negative test cannot bite")
        return 1
    print("PASS cfl: violation manifests as non-finite/exploding energy")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--warpx-exe", type=Path, required=True)
    parser.add_argument("--workdir", type=Path, required=True)
    parser.add_argument("--ranks", type=int, default=2)
    parser.add_argument("--stage", choices=["basic", "restart", "cfl", "all"],
                        default="basic")
    args = parser.parse_args()
    if args.stage in ("restart", "all"):
        rc = stage_restart(args)
        if rc or args.stage == "restart":
            return rc
    if args.stage in ("cfl", "all"):
        rc = stage_cfl(args)
        if rc or args.stage == "cfl":
            return rc

    work = args.workdir.expanduser()
    result = run_deck(args, work, [])
    if result.returncode != 0:
        print(f"FAIL: WarpX exited {result.returncode}; see {work}")
        print(result.stderr[-800:])
        return 1

    probe = read_reduced(work / "diags" / "reducedfiles" / "probe.txt")
    energy = read_reduced(work / "diags" / "reducedfiles" / "energy.txt")
    t_probe = column(probe, "time")
    # |E| magnitude at the probe: sum available E components in quadrature.
    e_cols = [k for k in probe[0] if "Ex" in k or "Ey" in k or "Ez" in k]
    e_mag = [math.sqrt(sum(float(r[k]) ** 2 for k in e_cols)) for r in probe]
    t_total = column(energy, "time")
    e_total = column(energy, "total")

    if not all(math.isfinite(v) for v in e_total):
        print("FAIL sanity: non-finite field energy (instability)")
        return 1

    t_front = ANTENNA_TO_PROBE_M / C_M_PER_S
    early = [e for t, e in zip(t_probe, e_mag) if t < 0.95 * t_front]
    late = [e for t, e in zip(t_probe, e_mag) if t > t_front + T_PEAK_S]
    peak_late = max(late) if late else 0.0
    floor_early = max(early) if early else 0.0
    if not late or peak_late <= 0 or floor_early > 0.02 * peak_late:
        print(f"FAIL light-cone: early max {floor_early:.3e} vs "
              f"late peak {peak_late:.3e} (front not at c)")
        return 1

    peak_energy = max(e_total)
    residual = e_total[-1] / peak_energy if peak_energy else 1.0
    t_cross = 3 * (6.4 / C_M_PER_S)
    if t_total[-1] < t_cross:
        print(f"FAIL setup: run too short ({t_total[-1]:.2e} s < {t_cross:.2e})")
        return 1
    if residual > 0.02:
        print(f"FAIL absorber: residual energy {residual:.2%} of peak "
              "(Silver-Mueller reflecting)")
        return 1

    print(f"PASS light-cone (early {floor_early:.2e} << late {peak_late:.2e}), "
          f"absorber (residual {residual:.3%}), sanity (finite, "
          f"{len(e_total)} samples)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
