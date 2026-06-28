# Gourbin WarpX/AMReX Rerun Guide

This guide records the reproducible command path for the current
Gourbin/WarpX/AMReX v4 full-transport work. It avoids secrets, raw Slurm logs,
generated review bundles, patch bundles, and bulky local video/run artifacts,
but keeps enough command detail to rerun locally or on OLIVIA.

## Important Tracked Files

```text
README.md
AGENTS.md
gourbin_rrea_mc_pic_v4_full_transport_table_set/
cases/gourbin_2024/final_selected_physics_manifest.json
cases/gourbin_2024/amrex_v4_candidate_templates/
native_amrex_gourbin/
scripts/run_gourbin_10pct_local_quench_search.py
scripts/run_gourbin_local_field_quench_validation.py
scripts/run_gourbin_profiled_video_capture.py
cluster/olivia/slurm_gourbin_10pct_local_quench_search.sbatch
cluster/olivia/slurm_gourbin_local_field_quench_validation.sbatch
cluster/olivia/slurm_build_warpx_amrex_overlay_smoke.sbatch
docs/legacy_nonfinal/pre_olivia_v3_final_result/GOURBIN_LOCAL_10PCT_QUENCH_SEARCH_RESULT.md
docs/GOURBIN_LOCAL_FIELD_QUENCH_VALIDATION_RESULT.md
```

Generated review bundles and old root patch packages are not needed to rerun
the current tracked workflow.  Generate fresh line-numbered bundles only when a
reviewer asks for one.

## Local Static Checks

From `F:\WarpX`:

```powershell
python -m py_compile `
  scripts\run_gourbin_10pct_local_quench_search.py `
  scripts\run_gourbin_local_field_quench_validation.py `
  scripts\run_gourbin_profiled_video_capture.py `
  scripts\generate_gourbin_amrex_code_bundle.py `
  scripts\validate_gourbin_amrex_final_requirements.py

python scripts\validate_gourbin_amrex_final_requirements.py

python scripts\validate_gourbin_amrex_final_requirements.py `
  --require-final-physics `
  --require-photon-feedback

python scripts\generate_gourbin_amrex_code_bundle.py
```

The default validator now includes the v4 transport gate.  Strict final
validation can still fail closed when final production evidence is intentionally
absent; that is a blocker signal, not a request to revive old bundles.

Default expected validator line:

```text
amrex_final_requirements_passed issues=0
```

## OLIVIA Connection Rules

Before connecting or submitting jobs, read:

```text
docs/OLIVIA_COMMAND_WORKFLOW_NOTES.md
docs/OLIVIA_SSH_TOTP_GUIDE.md
docs/OLIVIA_CONNECTION_AND_2FA.md
REMOTE_OLIVIA.md
```

Do not print or commit passwords, QR payloads, TOTP secrets, or live TOTP
codes.

Use:

```text
ControlMaster socket: /tmp/codex_olivia_dsarria_mux
Login: dsarria@olivia.sigma2.no
Remote root: /cluster/projects/nn9526k/dsarria/warpx_rrea_smoke
Remote repo copy: /cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/repo_amrex_latest
```

Confirm the socket:

```powershell
wsl -e ssh -S /tmp/codex_olivia_dsarria_mux `
  -o BatchMode=yes `
  dsarria@olivia.sigma2.no hostname
```

The WSL warning about failing to mount `D:\` has appeared before and was
harmless when the SSH command itself succeeded.

## Copy Committed Source To OLIVIA

Always copy committed source with `git archive HEAD`; do not copy the working
tree.

```powershell
$commit = (git rev-parse --short HEAD).Trim()
$remoteRoot = "/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke"
$tmp = Join-Path (Resolve-Path .) ".codex_tmp"
New-Item -ItemType Directory -Force -Path $tmp | Out-Null
$archive = Join-Path $tmp "warpx_head_$commit.tar"
$marker = Join-Path $tmp "CODEX_SOURCE_COMMIT"

git archive --format=tar --output=$archive HEAD
[System.IO.File]::WriteAllText($marker, "$commit`n", [System.Text.UTF8Encoding]::new($false))

wsl -e ssh -S /tmp/codex_olivia_dsarria_mux -o BatchMode=yes `
  dsarria@olivia.sigma2.no mkdir -p "$remoteRoot/upload" "$remoteRoot/evidence"

wsl -e scp -o ControlPath=/tmp/codex_olivia_dsarria_mux -o BatchMode=yes `
  ((wsl -e wslpath -a $archive) -join "") `
  "dsarria@olivia.sigma2.no:$remoteRoot/upload/warpx_head_$commit.tar"

wsl -e ssh -S /tmp/codex_olivia_dsarria_mux -o BatchMode=yes `
  dsarria@olivia.sigma2.no rm -rf "$remoteRoot/repo_amrex_latest.tmp"
wsl -e ssh -S /tmp/codex_olivia_dsarria_mux -o BatchMode=yes `
  dsarria@olivia.sigma2.no mkdir -p "$remoteRoot/repo_amrex_latest.tmp"
wsl -e ssh -S /tmp/codex_olivia_dsarria_mux -o BatchMode=yes `
  dsarria@olivia.sigma2.no tar -xf "$remoteRoot/upload/warpx_head_$commit.tar" -C "$remoteRoot/repo_amrex_latest.tmp"
wsl -e ssh -S /tmp/codex_olivia_dsarria_mux -o BatchMode=yes `
  dsarria@olivia.sigma2.no rm -rf "$remoteRoot/repo_amrex_latest"
wsl -e ssh -S /tmp/codex_olivia_dsarria_mux -o BatchMode=yes `
  dsarria@olivia.sigma2.no mv "$remoteRoot/repo_amrex_latest.tmp" "$remoteRoot/repo_amrex_latest"

wsl -e scp -o ControlPath=/tmp/codex_olivia_dsarria_mux -o BatchMode=yes `
  ((wsl -e wslpath -a $marker) -join "") `
  "dsarria@olivia.sigma2.no:$remoteRoot/repo_amrex_latest/CODEX_SOURCE_COMMIT"
```

Verify:

```powershell
wsl -e ssh -S /tmp/codex_olivia_dsarria_mux -o BatchMode=yes `
  dsarria@olivia.sigma2.no cat "$remoteRoot/repo_amrex_latest/CODEX_SOURCE_COMMIT"
```

## Run Cost Before Slurm

```powershell
$costText = wsl -e ssh -S /tmp/codex_olivia_dsarria_mux -o BatchMode=yes `
  dsarria@olivia.sigma2.no cost
$costText | Out-String
$costPath = Join-Path (Resolve-Path .) ".codex_tmp\olivia_cost_snapshot_$commit.txt"
[System.IO.File]::WriteAllText($costPath, (($costText -join "`n") + "`n"), [System.Text.UTF8Encoding]::new($false))
wsl -e scp -o ControlPath=/tmp/codex_olivia_dsarria_mux -o BatchMode=yes `
  ((wsl -e wslpath -a $costPath) -join "") `
  "dsarria@olivia.sigma2.no:$remoteRoot/evidence/olivia_cost_snapshot_$commit.txt"
```

Do not submit meaningful jobs if quota is uncomfortable.

## OLIVIA Build-Smoke

Submit after source copy and `cost`:

```powershell
wsl -e ssh -S /tmp/codex_olivia_dsarria_mux -o BatchMode=yes `
  dsarria@olivia.sigma2.no `
  "cd /cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/repo_amrex_latest && sbatch --parsable cluster/olivia/slurm_build_warpx_amrex_overlay_smoke.sbatch"
```

Monitor:

```powershell
wsl -e ssh -S /tmp/codex_olivia_dsarria_mux -o BatchMode=yes `
  dsarria@olivia.sigma2.no squeue -j JOBID
wsl -e ssh -S /tmp/codex_olivia_dsarria_mux -o BatchMode=yes `
  dsarria@olivia.sigma2.no sacct -j JOBID --format=JobID,JobName,State,Elapsed,MaxRSS,ReqMem,AllocCPUS,NNodes,ExitCode -P
```

Acceptance tokens:

```text
Gourbin RREA coupling initialized: implicit conductivity Poisson
Gourbin RREA replacing WarpX electrostatic Poisson
native_rrea_electrons_count=3
Gourbin smoke checks passed
```

Installed executable:

```text
/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/opt_26_06/warpx-26.06-rz-mpi/bin/warpx.rz
```

Most recent local-quench validation build-smoke:

```text
Job: 1369697
State: COMPLETED 0:0
Peak batch RSS: 12433292K
```

## OLIVIA Local Field-Quench Validation

This validates the cloud-current closure against backward-Euler Maxwell
relaxation for prescribed uniform `ne_low`.

```powershell
wsl -e ssh -S /tmp/codex_olivia_dsarria_mux -o BatchMode=yes `
  dsarria@olivia.sigma2.no `
  "cd /cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/repo_amrex_latest && sbatch --parsable cluster/olivia/slurm_gourbin_local_field_quench_validation.sbatch"
```

Most recent result:

```text
Job: 1369712
State: COMPLETED 0:0
Output: /cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/local_field_quench_validation_1369712
Summary: local_field_quench_validation_summary.json
```

Evidence:

```text
docs/GOURBIN_LOCAL_FIELD_QUENCH_VALIDATION_RESULT.md
```

## OLIVIA 10% Local Quench Search

Default search:

```powershell
wsl -e ssh -S /tmp/codex_olivia_dsarria_mux -o BatchMode=yes `
  dsarria@olivia.sigma2.no `
  "cd /cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/repo_amrex_latest && sbatch --parsable cluster/olivia/slurm_gourbin_10pct_local_quench_search.sbatch"
```

Sub-1x strongest-rate refinement:

```powershell
wsl -e ssh -S /tmp/codex_olivia_dsarria_mux -o BatchMode=yes `
  dsarria@olivia.sigma2.no `
  "cd /cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/repo_amrex_latest && RATE_MULTIPLIERS='0.0625 0.125 0.25 0.5 1' DENSITY_BISECT_ITERATIONS=8 RATE_BISECT_ITERATIONS=6 sbatch --parsable cluster/olivia/slurm_gourbin_10pct_local_quench_search.sbatch"
```

Most recent jobs:

```text
1371255: initial sweep, COMPLETED 0:0, output /cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/local_10pct_quench_search_1371255
1371266: sub-1x refinement, COMPLETED 0:0, output /cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/local_10pct_quench_search_1371266
```

Primary result:

```text
Metric: cloud_abs_e_fraction, r <= 42 m, 0 <= z <= 400 m
Controlled closure threshold: ne_low ~= 1.113e15 m^-3
Controlled total low-energy electrons: ~= 2.47e21
Full v3 transport 10% bracket:
  lower non-crossing multiplier: 0.14081520232603023
  upper crossing multiplier: 0.14234857934458645
  effective rate bracket: 4.14e20 - 4.19e20 s^-1
  crossing time at upper bound: 1.65 us
```

Evidence:

```text
docs/legacy_nonfinal/pre_olivia_v3_final_result/GOURBIN_LOCAL_10PCT_QUENCH_SEARCH_RESULT.md
```

## Quick Data Extraction

To inspect the latest crossing row from OLIVIA:

```powershell
$remoteSummary = "/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/local_10pct_quench_search_1371266/local_10pct_quench_search_summary.json"
$jsonLines = wsl -e ssh -S /tmp/codex_olivia_dsarria_mux -o BatchMode=yes dsarria@olivia.sigma2.no cat $remoteSummary
$tmp = Join-Path $env:TEMP "local_10pct_quench_search_summary_1371266.json"
[System.IO.File]::WriteAllText($tmp, (($jsonLines -join "`n") + "`n"), [System.Text.UTF8Encoding]::new($false))
```

Then parse the JSON locally:

```powershell
@'
import json, os
from pathlib import Path
p = Path(os.environ["TEMP"]) / "local_10pct_quench_search_summary_1371266.json"
summary = json.loads(p.read_text(encoding="utf-8"))
rate = summary["rate_multiplier_search"]["upper_crossing"]
row = rate["metric_summary"]["selected"]["row"]
for key in [
    "step", "time_s", "cloud_abs_e_fraction",
    "N_inst_e_real", "N_kinetic_e_real", "N_low_e_real",
    "N_pos_real", "N_neg_real",
    "injected_macro_count", "native_seed_particle_count",
    "kinetic_secondary_electron_count",
    "max_ne_low", "max_sigma", "min_tau_m",
]:
    print(key, row.get(key))
print("threshold_multiplier", rate["multiplier"])
print("effective_injection_rate_per_s", rate["effective_injection_rate_per_s"])
'@ | python -
```

## Latest Crossing Row Highlights

At the refined 10% local crossing:

```text
time_s = 1.6499999999999867e-06
cloud_abs_e_fraction = 0.8996331349369977
effective_injection_rate_per_s = 4.1850482327308416e20
threshold_multiplier = 0.14234857934458645

native rrea_electrons macro-particles = 12134
primary seed macro-particles injected = 9880
kinetic secondary macro-electrons created cumulatively = 6937

N_inst_e_real = 2.0669374445266633e20
N_kinetic_e_real = 8.4804896677446388e14
N_low_e_real = 2.0669289640369956e20
N_pos_real = 4.6643959785659577e20
N_neg_real = 2.5974654392014714e20
```

## Cleanup

Local scratch directory `.codex_tmp/` is ignored and can be removed at any
time:

```powershell
Remove-Item -Recurse -Force .codex_tmp
```

Do not remove or overwrite OLIVIA run directories until their evidence has
been reviewed.
