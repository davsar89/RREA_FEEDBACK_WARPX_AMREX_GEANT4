# AGENTS.md

## Repository policy

- Keep one current implementation. Git history is the archive; do not retain
  old runners, versioned copies, migration plans, benchmark narratives, or
  generated validation trees in the tracked repository.
- Preserve unrelated user changes. The following untracked artifacts are
  explicitly protected: `scripts/build_code_bundle.py` and
  `rrea_transport_tables/schema6/production/`.
- Preserve the current monolithic `RreaWarpXCoupling.cpp` unless the user
  explicitly changes that architecture. The `rrea.cloud_current_closure` flag
  stays fail-closed; do not reimplement a closure body behind it without
  explicit sign-off.
- The only simulation driver for production and engine/Coleman-Dwyer
  comparisons is `scripts/run_rrea_profiled_video_capture.py`, launched on
  OLIVIA by `cluster/olivia/slurm_rrea_profiled_video_capture.sbatch`.
  Shared orchestration belongs in `scripts/rrea_run_support.py`; do not fork a
  second driver.
- Toy constant-density, tracer, short-path, or mono-particle engine probes are
  forbidden for physics comparison. Offline analytic/unit tests are fine, but
  an engine multiplier must come from the real profiled production path.
- Keep mesh diagnostics disabled unless explicitly needed
  (`rrea.mesh_diag_interval=0`); prefer compact CSV/JSON/checkpoint evidence.
- Assistant sub-agents and multi-agent workflows are welcome (user decision
  2026-07-26) and always run on the Opus 5 model, regardless of the session
  model.

## Frozen transport and physics contracts

- `rrea_transport_tables/schema6/production/` is the frozen final transport
  package. Do not rebuild, download over, tune, or replace it. Check it with
  `scripts/verify_frozen_transport_bundle.py`, which compares every file
  against the bundle's own `SHA256SUMS.txt` and rejects modified, missing, and
  unlisted files. The engine re-hashes the manifest and every table it loads on
  every run, in C++, before any physics runs.
- `hard_moller_mfp_scale`, `electron_collision_loss_scale`, and
  `electron_scattering_theta_scale` are physical defaults fixed at exactly
  `1.0`. Non-unity production values are invalid. Labeled sensitivity work uses
  only `rrea.debug_transport_sensitivity_*`.
- The code reproduces selected Geant4 process rates and final-state
  distributions; it is not Geant4 itself. After transport-table or scattering
  changes, run `scripts/validate_rrea_full_transport_tables.py` (schema, the
  three unity scales, required tables, inventory) and rebuild and run the
  relevant native scattering, secondary-group, transport-path, RNG, work-graph,
  and field-solver smokes.

  A Geant4 comparison counts only when it reads a reference independent of the
  frozen bundle; a check that takes expectation and measurement from the same
  shipped file passes by construction. The live closure is the ESTAR
  stopping-power check in
  `native_amrex_rrea/src/RreaScatteringSamplerSmoke.cpp`.
- Bremsstrahlung photons below 5 percent of parent lepton energy are continuous
  drag rather than explicit photons. State the resulting substantial
  undercount in roughly the 20--300 keV band; metrics above 1 MeV are much less
  affected.
- The coupled field solve must include direct WarpX PIC charge and use the same
  physical face current for conductivity, field solve, and carrier update.
  After field/fluid/event-deposition changes, run a short real production
  capture and compare signed multiplication with the offline profile integral.
- Checkpoint, executable, manifest, input, profile, and canonical-configuration
  mismatches fail closed. Consolidate incompatible native state changes into
  the current checkpoint epoch; do not add backward-compatibility shims for
  unreleased or obsolete layouts.

## Coleman-Dwyer campaign

- Follow `docs/RREA_RERUN_GUIDE.md` and the campaign planner.
  The campaign is the 13-point, all-physics, exactly 10 us comparison below
  120 kV/m. Photon/positron transport, feedback-capable interactions, fluid
  coupling, and self-consistent fields stay enabled in every scientific case.
- Never create a feedback-off pair or disable/scale a photon process for this
  campaign. Label results
  `EARLY_TIME_ALL_PHYSICS_CD_COMPARISON_10US`; high-field positive deviation
  can be physical feedback contamination.
- Use cumulative signed local-runaway plane flux, not population peaks or
  time-series peak/trough ratios. Both 276 and 284 predictions use the same
  physical interval ending at the 284 kV/m density-scaled crossing.
- A complete realization is the independent statistical unit. Confirmatory
  cases use ten independent 100,000-unit-weight seed realizations; the planned
  200,000-seed cohort is a fresh escalation and is never pooled with 100k.
  Adaptive population resampling is disabled for C&D cases.
- The observation window never extends beyond 10 us. Restarts may only recover
  an interrupted attempt to that original target.

## Local builds and checks

- Be conservative with local Windows CPU and RAM. Use the local machine for
  deterministic correctness, hashes, unit/native smokes, and short
  non-performance captures. Do not accept or reject performance changes from
  local timing.
- Prepare WarpX 26.06 from a pristine source tree with
  `scripts/prepare_rrea_warpx_source.py`; never modify the pristine checkout.
- Third-party code lives in gitignored `external/` as a pristine SHA-pinned
  clone, never vendored and never modified; `cloudscat_cpp` supplies the
  optical cloud transport. Pin, build and fail-closed checks live in
  `scripts/rrea_cloud_scattering.py`; re-run its closed-form self-test before
  recording a new pin.
- Optical irradiance includes cloud transport by default; free-space
  `1/(4 pi d^2)` is a reference, not the prediction. State which one a
  photometer claim quotes, and what fraction of the scattered fluence a
  shared-source-time figure holds. Results are sensitive to the assumed cloud
  top: E125 emits at 12.0-12.4 km against a 12 km default, so the source sits
  at cloud top, not buried in it.
- After changing `native_amrex_rrea/warpx_overlay`, CMake can miss copied-source
  changes. Reprepare, then remove only the verified build tree's stale
  `Source/Rrea/*.o`/dependency files, WarpX archive, and RZ executable before
  rebuilding. Never delete an unverified or broad directory.
- Build native tests and the RZ WarpX executable with the same supported
  AMReX/compiler configuration. Run focused tests first, then the complete lean
  Python suite and `git diff --check`.
- `scripts/rrea_local_byte_gate.py` is the committed byte-identity gate for
  refactors of live transport/gather/seed/diagnostic paths: capture a baseline
  at the pre-change HEAD, then require `IDENTICAL` for both compared CSVs
  after every change that must not alter physics bytes.
- Run the Python suite under WSL/Linux before trusting a green result. On
  Windows the four symlink and reparse-point rejection tests in
  `scripts/test_rrea_run_support.py` skip with `WinError 1314` (no
  `SeCreateSymbolicLinkPrivilege`), so the host silently does not verify that
  run directories reject links. Under WSL the whole suite runs with zero skips.
- Do not treat generated `tmp/`, `runs_rrea/`, `diags/`, checkpoints, render
  products, or LaTeX auxiliaries as source. Keep them untracked and clean them
  deliberately when no longer needed.

## OLIVIA

- Use OLIVIA as needed without asking: connect, upload, build, submit, monitor,
  and retrieve (user decision 2026-07-24). First read both
  `docs/OLIVIA_CONNECTION_AND_2FA.md` and
  `docs/OLIVIA_COMMAND_WORKFLOW_NOTES.md`.
- ALWAYS PREFER `scripts/olivia.py` for interacting with OLIVIA: every
  interaction goes through its subcommands, tabulated in
  `docs/OLIVIA_COMMAND_WORKFLOW_NOTES.md` (`olivia.py --help` is the
  authority). Do not hand-write per-task ssh/scp commands, throwaway remote
  scripts, or ad-hoc monitoring; reach for `olivia.py script` only when no
  subcommand fits, and when the same need recurs, add a subcommand to
  `olivia.py` so it works for every future run. The tool reopens the mux
  socket automatically (automated TOTP); invoke it from a Windows-side shell,
  never git-bash.
- Stay reasonable with the shared allocation. Before meaningful work run
  `olivia.py jobs` and `olivia.py quota`, and run `olivia.py quota` again
  after submitting; size jobs from the recorded cost model rather than
  guessing, prefer the smallest run that answers the question, and do not
  cancel, overwrite, or restart work you did not start. Report what a job will
  consume before launching a large one.
- Keep every connection and authentication instruction in
  `docs/OLIVIA_CONNECTION_AND_2FA.md`; other files only link to it.
- Transfer a versioned `git archive` plus the frozen table package, which is
  kept out of Git and moved separately. Do not upload untracked files, secrets,
  or local caches.
- Use Slurm only and never split a simulation across nodes. Every job that runs
  WarpX, and every interactive check that loads `warpx.rz`, must load the same
  module stack the build used; the block and its `libstdc++`/`CXXABI`
  rationale live in `docs/OLIVIA_COMMAND_WORKFLOW_NOTES.md`,
  "Runtime modules".
- The production single-node layout is one MPI rank per CPU with global
  `OMP_NUM_THREADS=1`, sized by `leg_ntasks` in `config/rrea_defaults.json`
  (user decision 2026-07-14: 128 ranks scale poorly). Rebenchmark under Slurm
  before changing this default after a material cost-center change.
- Know which layout you actually get; the three submission paths differ.
  `submit_profiled_video_chain.sh` (the `RUN_PROFILE` path) passes
  `leg_ntasks` from `config/rrea_defaults.json`, and the driver's rank-aware
  rule then reduces `amr.max_grid_size` above its rank threshold.
  `submit_rrea_cd_campaign.py` passes its own `--ntasks`/`--cpus-per-task` on
  the command line and is the only path that sets scoped transport/fluid
  threads above one. Submitting
  `slurm_rrea_profiled_video_capture.sbatch` bare gets whatever its own
  `#SBATCH` header declares. Pass the layout explicitly rather than relying on
  the header.
- Jobs running from scratch use absolute manifest/profile paths.
