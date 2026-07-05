# AGENTS.md

## Local Instructions

- Be careful with local RAM and CPU usage for WarpX/RREA simulations.
- Prefer running WarpX/RREA simulations locally when feasible.  Do not use the
  remote OLIVIA cluster unless the user explicitly asks for OLIVIA/cluster
  execution or a local run is clearly impossible and the user approves moving
  it there.
- The 2026-07 transport fixes replaced the calibrated transport scales: all
  three (`hard_moller_mfp_scale`, `electron_collision_loss_scale`,
  `electron_scattering_theta_scale`) are now `1.0` physical defaults and the
  table loader aborts on non-unity manifest values.  Do not reintroduce
  calibrated scale factors; sensitivity studies go through the
  `rrea.debug_transport_sensitivity_*` inputs.  Background and validation:
  `docs/PHYSICS_FIX_2026_07.md`.
- The 2026-07 scattering review (`docs/SCATTERING_REVIEW_2026_07.md`) added a
  permanent GEANT4-anchored validation harness for the discrete scattering
  channels.  After ANY change to the interaction tables or the transport
  scattering code, rerun:
  `scripts/validate_rrea_scattering_vs_geant4_data.py`,
  `scripts/validate_rrea_scattering_vs_geant4_emcalc.py` (needs the
  `tools/geant4_reference_dump` dump CSV),
  `scripts/validate_rrea_elastic_highland_vs_references.py`, the
  `rrea_scattering_sampler_smoke`, and
  `scripts/validate_rrea_channel_rates_in_run.py`.  For the schema-5
  Goudsmit-Saunderson elastic + positron-brems upgrade (2026-07,
  `docs/PHYSICS_UPGRADE_GS_POSITRON_BREMS_2026_07.md`) also rerun
  `scripts/validate_rrea_gs_vs_geant4_slab.py` (GS moment identity + G4 GS
  slab); the elastic-Highland validator becomes an audit-anchor cross-check
  under schema 5.  The interaction tables in `rrea_transport_tables/` are the
  frozen final set (integrity-checked by
  `scripts/validate_rrea_full_transport_tables.py`); there is no from-scratch
  table rebuild step.
- The 2026-07 photon-physics review (`docs/PHOTON_PHYSICS_REVIEW_2026_07.md`)
  records the accepted photon-model approximations.  Most important: brems
  photons below 5 percent of the emitting lepton's energy are never created
  (untracked continuous drag), so predicted photon spectra below ~300 keV are
  substantially undercounted -- never compare the ~20-300 keV band to
  observations without stating this caveat.  N(>=1 MeV) metrics are affected
  only at the ~1 percent level.
- The 2026-07 EM field/fluid review (`docs/EM_FIELD_FLUID_REVIEW_2026_07.md`)
  fixed the coupled field solve: PIC charge is now actually deposited in the
  RREA hook (it was identically ZERO in every earlier coupled run -- pre-fix
  screening/quench results lack the kinetic head charge and must be
  re-derived), the solver grids are genuinely cell-centered with an
  interpolating staggering-aware handoff, and the low-energy fluid supports
  density-scaled attachment/mobility (production capture defaults).  Golden
  channel rates are now moller=7972 / brems=781 / bernoulli=1.0105.  Post-fix
  builds cannot restart pre-fix checkpoints.  After ANY change to the field
  coupling, fluid, or event accumulation, also rerun
  `scripts/validate_rrea_maxwell_relaxation.py`,
  `scripts/validate_rrea_single_count_field_work.py`,
  `scripts/validate_rrea_transport_energy_ledger.py`, and
  `scripts/validate_rrea_photon_absorption_profile.py`.
- The 2026-07 electron/positron transport review
  (`docs/ELECTRON_POSITRON_TRANSPORT_REVIEW_2026_07.md`) covered the transport
  process orchestration (stepping, subcycling, cutoffs, bookkeeping) and fixed
  the positron subcycle guard that had disabled bremsstrahlung and in-flight
  annihilation below ~101 keV.  It also records the accepted approximations --
  most importantly the direction-conditional demotion gate (electrons <= 100 keV
  momentarily non-runaway are handed to the fluid), a caveat for near-threshold
  E0 studies.  Rerun the scattering/transport battery plus
  `tmp/ep_review_ab/run_positron_band_ab.py`-style positron-band checks after
  changes to the positron transport loop.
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
- OLIVIA single-node layout (measured 2026-07-04,
  `docs/OLIVIA_MPI_THREAD_SCALING_2026_07.md`): production WarpX runs use
  **32 MPI ranks x 1 OpenMP thread with `amr.max_grid_size=64`** (32 cores,
  one node) -- these are the defaults in
  `cluster/olivia/slurm_rrea_profiled_video_capture_v4.sbatch`, so plain
  `sbatch` submissions are already correct.  OpenMP threads add nothing (the
  RREA interaction loop is single-threaded per rank) and wide-thread or
  rank-starved layouts are up to 3x slower; more than 32 cores buys <=3%.
  Never split a run across nodes; prefer several independent 32-core jobs
  for ensembles/sweeps.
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
  relative path such as `rrea_transport_tables/manifest.json` unless
  the job explicitly `cd`s to the repository root before `srun`.
- For long WarpX diagnostic runs, avoid copying full per-step `rrea_diag`
  mesh directories back to the project filesystem unless they are explicitly
  needed.  Prefer preserving compact processed outputs such as
  `rrea_reduced.csv`, summary JSON, command JSON, small logs, and seed
  schedules.  The 100 us profiled quench run showed that per-step diagnostics
  can create hundreds of thousands of tiny files and make copy-back slower than
  the actual WarpX step.
- When rebuilding a prepared local WarpX/RREA source tree after changing
  files under `native_amrex_rrea/warpx_overlay`, CMake/Ninja can miss that
  the copied `Source/Rrea` files changed.  After re-running
  `scripts/prepare_rrea_warpx_source.py`, force just the RREA
  object/executable to rebuild by removing the stale
  `CMakeFiles/lib_rz.dir/Source/Rrea/*.cpp.obj`, the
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
  git push https://git.app.uib.no/David.Sarria/rrea_warpx_amrex_rreacheck.git HEAD:main
  Remove-Item Env:GIT_ASKPASS,Env:GIT_TERMINAL_PROMPT -ErrorAction SilentlyContinue
  Remove-Item $askpass -ErrorAction SilentlyContinue
  ```
  After a one-off HTTPS push, keep `origin` free of embedded credentials.  If
  `origin/main` still looks stale because `origin` uses SSH, remember that the
  HTTPS push can still have succeeded.
