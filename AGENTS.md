# AGENTS.md

## Local Instructions

- Be careful with local RAM and CPU usage for WarpX/RREA simulations.
- Prefer running WarpX/RREA simulations locally when feasible.  Do not use the
  remote OLIVIA cluster unless the user explicitly asks for OLIVIA/cluster
  execution or a local run is clearly impossible and the user approves moving
  it there.
- Treat the profiled hard-Moller MFP scale `80.0` as the current best default
  implementation, not as a temporary workaround, until a later reviewed physics
  update replaces it.
- For OLIVIA, read the local connection guides first:
  `docs/OLIVIA_SSH_TOTP_GUIDE.md` and
  `docs/OLIVIA_CONNECTION_AND_2FA.md`.
  In particular, review the command notes in
  `docs/OLIVIA_COMMAND_WORKFLOW_NOTES.md` before running SSH, `scp`,
  `cost`, `sbatch`, `squeue`, or `sacct` commands; they record the
  quoting and encoding patterns that worked from this Windows/WSL workspace.
  The second file is an older Geant4-project guide, so reuse its proven
  SSH/TOTP workflow mechanics but adapt any project paths to this WarpX
  workspace.
  The sensitive note remains local in `REMOTE_OLIVIA.md`.
- On OLIVIA, use the `cost` command to check available project quota before
  submitting meaningful Slurm jobs.
- On OLIVIA, use the `dusage` command to check remaining disk quota before
  copying sources, building WarpX/AMReX, or launching jobs that may write many
  diagnostics.  Clean old generated build directories, upload tarballs, and
  scratchable run artifacts when disk quota is tight; keep evidence docs,
  logs, source dependencies, installed executables, and final compact results.
  If plain `dusage` fails because of the loaded Python environment, retry with
  `module purge >/dev/null 2>&1; dusage` or
  `env -u PYTHONPATH -u PYTHONHOME -u CONDA_PREFIX -u CONDA_DEFAULT_ENV -u VIRTUAL_ENV dusage`.
- On OLIVIA, run simulations through the Slurm scheduler only, using `sbatch`,
  `squeue`, `sacct`, and Slurm job logs.  Do not run expensive simulations as
  long interactive foreground jobs on the login node.
- Every OLIVIA Slurm script that directly runs the installed WarpX executable
  must load the same runtime modules used for the successful build-smoke before
  calling `warpx.rz`:
  ```bash
  module --force purge >/dev/null 2>&1 || true
  module load NRIS/CPU
  module load foss/2025a
  ```
  Without this, `warpx.rz` can fail immediately with a stale `libstdc++`
  error such as missing `CXXABI_1.3.15`.
- When a Slurm job runs from `/localscratch` or another scratch directory, pass
  absolute paths for table manifests and profile files.  Do not rely on a
  relative path such as
  `gourbin_rrea_mc_pic_v3_moller_corrected_table_set/manifest...json` unless
  the job explicitly `cd`s to the repository root before `srun`.
- For long WarpX diagnostic runs, avoid copying full per-step `gourbin_diag`
  mesh directories back to the project filesystem unless they are explicitly
  needed.  Prefer preserving compact processed outputs such as
  `gourbin_reduced.csv`, summary JSON, command JSON, small logs, and seed
  schedules.  The 100 us profiled quench run showed that per-step diagnostics
  can create hundreds of thousands of tiny files and make copy-back slower than
  the actual WarpX step.
- When rebuilding a prepared local WarpX/Gourbin source tree after changing
  files under `native_amrex_gourbin/warpx_overlay`, CMake/Ninja can miss that
  the copied `Source/Gourbin` files changed.  After re-running
  `scripts/prepare_gourbin_warpx_source.py`, force just the Gourbin
  object/executable to rebuild by removing the stale
  `CMakeFiles/lib_rz.dir/Source/Gourbin/*.cpp.obj`, the
  `lib/liblibwarpx.rz.*.a` archive, and the `bin/warpx.rz*` executable, then
  run `ninja` again.
- From this Windows/WSL setup, prefer direct `wsl -e ssh` and `wsl -e scp`
  commands through the OLIVIA ControlMaster socket. Avoid nested
  `wsl -e bash -lc` plus remote quoted shell pipelines for multi-step work;
  copy a small remote script or run simple direct commands instead.
- When copying local temporary scripts to OLIVIA from PowerShell with
  `wsl -e scp`, convert Windows paths with `wslpath -a` first.  Passing a raw
  path like `C:\Users\...\file.sbatch` to WSL `scp` can fail because the path is
  not visible inside WSL.
- When copying this repo to OLIVIA, prefer `git archive HEAD` so ignored
  secrets, build outputs, and unrelated untracked root patch files are not
  transferred by accident.
- When the user asks for a code bundle with line numbers, generate it with a
  Python script that reads the real repository files and emits numbered
  excerpts.  Do not hand-copy code into the bundle manually.  Keep the
  generator script with the repo when practical so the bundle can be
  regenerated exactly for review.
- For pushing this repository to the UIB GitLab remote, use the local GitLab
  token from `~/.ssh/gitlab_uib_token.txt` if SSH push to `git.app.uib.no`
  times out.  Do not print the token, commit it, or persist a token-bearing URL
  in `.git/config`.  Prefer a temporary `GIT_ASKPASS` helper so the token stays
  out of command output and shell history.  A PowerShell-safe one-off push
  pattern is:
  ```powershell
  $askpass = Join-Path $env:TEMP "gitlab-uib-askpass.ps1"
  @'
  param([string]$Prompt)
  if ($Prompt -match 'Username') { 'oauth2'; exit 0 }
  (Get-Content -Raw -Path (Join-Path $env:USERPROFILE '.ssh\gitlab_uib_token.txt')).Trim()
  '@ | Set-Content -Path $askpass -Encoding ascii
  $env:GIT_ASKPASS = $askpass
  $env:GIT_TERMINAL_PROMPT = '0'
  git push https://git.app.uib.no/David.Sarria/rrea_warpx_amrex_gourbincheck.git HEAD:main
  Remove-Item Env:GIT_ASKPASS,Env:GIT_TERMINAL_PROMPT -ErrorAction SilentlyContinue
  Remove-Item $askpass -ErrorAction SilentlyContinue
  ```
  After a one-off HTTPS push, keep `origin` free of embedded credentials.  If
  `origin/main` still looks stale because `origin` uses SSH, remember that the
  HTTPS push can still have succeeded.
