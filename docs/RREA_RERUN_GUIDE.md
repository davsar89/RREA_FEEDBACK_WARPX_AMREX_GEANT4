# RREA WarpX/AMReX Rerun Guide

This guide records the reproducible command path for the current
RREA/WarpX/AMReX full-transport work. It avoids secrets, raw Slurm logs,
generated review bundles, patch bundles, and bulky local video/run artifacts,
but keeps enough command detail to rerun locally or on OLIVIA.

## Important Tracked Files

```text
README.md
AGENTS.md
rrea_transport_tables/
cases/rrea/amrex_candidate_templates/
native_amrex_rrea/
scripts/run_rrea_local_field_quench_validation.py
scripts/run_rrea_profiled_video_capture.py
cluster/olivia/slurm_rrea_local_field_quench_validation.sbatch
cluster/olivia/slurm_rrea_profiled_video_capture_v4.sbatch
cluster/olivia/slurm_build_warpx_amrex_overlay_smoke.sbatch
docs/RREA_LOCAL_FIELD_QUENCH_VALIDATION_RESULT.md
```

Generated review bundles and old root patch packages are not needed to rerun
the current tracked workflow.  Generate fresh line-numbered bundles only when a
reviewer asks for one.

## Local Static Checks

From `F:\WarpX`:

```powershell
python -m py_compile `
  scripts\run_rrea_local_field_quench_validation.py `
  scripts\run_rrea_profiled_video_capture.py

python scripts\validate_rrea_full_transport_tables.py
```

The table validator checks the frozen interaction-table set end to end
(integrity, physics consistency) and must report `"status": "passed"` with
zero issues.  After any change to the transport scattering code also rerun
the GEANT4-anchored harness listed in `AGENTS.md` (scattering validators,
`rrea_scattering_sampler_smoke`, and
`scripts/validate_rrea_channel_rates_in_run.py`).

When interpreting photon outputs, mind the accepted model limits in
`docs/PHOTON_PHYSICS_REVIEW_2026_07.md` -- in particular, brems photons below
5 percent of the emitter's energy are never created, so spectra below
~300 keV are undercounted (N(>=1 MeV) is only ~1 percent affected).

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
RREA coupling initialized: implicit conductivity Poisson
RREA replacing WarpX electrostatic Poisson
native_rrea_electrons_count=3
RREA smoke checks passed
```

Installed executable:

```text
/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/opt_26_06/warpx-26.06-rz-mpi/bin/warpx.rz
```

## Native 100 us Profiled Ion-Drift Video Path

The preferred long-time profiled video path is now a single native
WarpX/AMReX run. Positive and negative ions remain AMReX mesh-fluid species
inside the C++ low-energy fluid state, and their density-scaled drift is
advanced before the native conductivity-Poisson field solve. The older Python
post-avalanche continuation is retained only as a comparison/debug fallback.

Key runtime switches for this path are:

```text
rrea.ion_drift_enable = 1
rrea.ion_mobility_model = reduced_stp_density_scaled
rrea.positive_ion_reduced_mobility_stp_m2_per_vs = 1.4e-4
rrea.negative_ion_reduced_mobility_stp_m2_per_vs = 1.9e-4
rrea.ion_mobility_density_ratio_floor = 0.05
rrea.ion_drift_cfl = 0.5
```

The current OLIVIA launcher for video-capture runs is
`slurm_rrea_profiled_video_capture_v4.sbatch` (the `_v4` filename suffix only
distinguishes it from the legacy launcher; it uses the current full-transport
manifest, env-tunable sizing, NO remote render -- rendering is done locally --
and the raw frame archive is staged and never deleted so a later aesthetics
round only needs a local re-render):

```powershell
wsl -e ssh -S /tmp/codex_olivia_dsarria_mux -o BatchMode=yes `
  dsarria@olivia.sigma2.no `
  "cd /cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/repo_amrex_latest && sbatch --parsable cluster/olivia/slurm_rrea_profiled_video_capture_v4.sbatch"
```

Sizing: the sbatch defaults ARE the measured optimum -- 32 ranks x 1 thread
with `amr.max_grid_size=64` on one node (`docs/OLIVIA_MPI_THREAD_SCALING_2026_07.md`);
submit with plain `sbatch` and do not raise `--cpus-per-task`. Download the staged
`video_capture_<jobid>.tar.zst`, verify its sha256, extract, and render
locally with `scripts/render_rrea_profiled_video.py` (see
`docs/CURRENT_PROFILED_RUN_STATUS.md` for the current recipe, including the
cinematic time-warp options).

The legacy launcher `cluster/olivia/slurm_rrea_profiled_ion_continuation_video.sbatch`
is retained as history only: it renders on OLIVIA and deletes the raw frame
binary -- both are wrong for the current workflow.

For a tiny local smoke after rebuilding the prepared WarpX tree, use a
two-step capture with very small grids:

```powershell
python scripts\run_rrea_profiled_video_capture.py `
  --warpx-exe tmp\build_warpx_rrea\bin\warpx.rz.NOMPI.OMP.DP.PDP.EB.exe `
  --output-dir tmp\native_ion_drift_video_smoke `
  --launcher none `
  --video-mode custom `
  --e0-peak-kv-per-m 81 `
  --macro-count 10 `
  --injected-real-electrons 10 `
  --cloud-current-closure 0 `
  --n-cell-r 16 `
  --n-cell-z 64 `
  --dt-s 2.5e-9 `
  --stop-time-s 5e-9 `
  --max-step 2 `
  --diag-interval 1 `
  --video-nr 8 `
  --video-nz 16 `
  --early-stop-s 2.5e-9 `
  --early-frames 2 `
  --late-frames 1 `
  --native-ion-drift
```

The reduced diagnostics should include finite values for
`ion_drift_enable`, `ion_mobility_model_reduced_stp_density_scaled`,
`density_ratio_at_positive_ion_center`,
`mu_pos_at_positive_ion_center_m2_per_vs`, `positive_ion_drift_distance_m`,
`max_ion_drift_speed_m_s`, `ion_drift_substeps`, and `ion_drift_cfl_dt_s`.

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
  "cd /cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/repo_amrex_latest && sbatch --parsable cluster/olivia/slurm_rrea_local_field_quench_validation.sbatch"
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
docs/RREA_LOCAL_FIELD_QUENCH_VALIDATION_RESULT.md
```

## Cleanup

Local scratch directory `.codex_tmp/` is ignored and can be removed at any
time:

```powershell
Remove-Item -Recurse -Force .codex_tmp
```

Do not remove or overwrite OLIVIA run directories until their evidence has
been reviewed.
