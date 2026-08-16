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
  2026-07-26). Default them to the Opus 5 model regardless of the session
  model; the user may direct otherwise, as on 2026-08-02 when a doc audit was
  run as a mixed Fable 5 / Opus 5 fan-out.
- Cap a TURN at **8 agents total**: the main loop plus at most **7
  sub-agents**, counting every nested stage. It is a per-turn budget, not a
  concurrency limit -- on 2026-08-02 a 7-agent fan-out on top of the main loop
  exhausted the limit and lost all seven. Bound NESTED
  stages before launching -- a per-finding verify or judge fan-out inside a
  `pipeline`/`parallel` multiplies by the item count, which is how a 5-axis
  audit blew the cap on 2026-08-03 and was stopped mid-run. Prefer a few
  well-briefed
  agents over a wide sweep -- on this repo the expensive failure is a
  confidently wrong deletion, not a slow one. Shape work as adversarial
  verification (skeptics who default to refusing), then a single sequential
  implementer when the targets share files, then review under distinct
  lenses.

## Frozen transport and physics contracts

- `rrea_transport_tables/schema6/production/` is the installed transport
  package. Do not tune or hand-edit it: regenerate it with the Geant4
  toolchain, which assembles `manifest.json` so every cutoff is derived from
  the bundle's own sidecars rather than transcribed.
  `manifest.json` is the sole inventory -- it declares every artifact's
  sha256, and `scripts/validate_rrea_full_transport_tables.py` verifies those
  digests against the bytes on disk. The engine re-hashes the manifest and every
  table it loads on every run, in C++, before any physics runs.
- `hard_moller_mfp_scale`, `electron_collision_loss_scale`, and
  `electron_scattering_theta_scale` are physical defaults fixed at exactly
  `1.0`. Non-unity production values are invalid. Labeled sensitivity work uses
  only `rrea.debug_transport_sensitivity_*`. No C++ site multiplies by these
  fields, so the engine does not guard them -- but do NOT conclude the check
  lives in one place and may be consolidated. Python enforces unity at three
  independent layers: `require_schema6_manifest` in
  `scripts/rrea_run_support.py` (called on EVERY capture, so a run is guarded
  whether or not the validator was run), the campaign planner in
  `cluster/olivia/submit_rrea_cd_campaign.py`, and
  `scripts/rrea_cd_contract.py`, which rejects the deck-side keys by PRESENCE
  at any value. `scripts/validate_rrea_full_transport_tables.py` is the
  bundle-side check, not the only one.
- The code reproduces selected Geant4 process rates and final-state
  distributions; it is not Geant4 itself. After transport-table or scattering
  changes, run `scripts/validate_rrea_full_transport_tables.py` (schema, the
  three unity scales, required tables, inventory) and rebuild and run the
  relevant native scattering, secondary-group, transport-path, RNG, work-graph,
  and field-solver smokes.

  A Geant4 comparison counts only when it reads a reference independent of the
  frozen bundle; a check that takes expectation and measurement from the same
  shipped file passes by construction. The live closure is
  `native_amrex_rrea/src/RreaScatteringSamplerSmoke.cpp`. It evaluates each
  sampler on a deterministic u-grid and checks it two independent ways:
  against closed forms computed in the smoke itself (Moller CDF, full Bhabha
  DCS, Heitler spectrum, Klein-Nishina moments, Sauter-Gavrila quadrature),
  and -- for bremsstrahlung -- against a Geant4 HOLDOUT split that was never
  used to fit the shipped quantiles. Both are independent of the bundle; the
  holdout is independent by train/test split rather than by derivation.
  Its `GOLD_*` constants are NOT part of this: they came from the code under
  test and lock determinism only, as the file itself states. Never cite them
  as the closure. Do not call any of this "ESTAR" either -- that name is in no
  source file and sends readers hunting a NIST stopping-power check that does
  not exist.
- The manifest is the single owner of the tracked-brems cut and the
  hard-secondary threshold; the engine binds to those fields and pins no value.
  Quote the cut from the loaded manifest and state the resulting undercount
  below it.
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
  campaign. Label results `EARLY_TIME_ALL_PHYSICS_CD_COMPARISON_10US`.
- Use cumulative signed local-runaway plane flux, not population peaks or
  time-series peak/trough ratios.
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
  local timing -- that rule stands even where local captures are allowed
  below: a machine this uncontended flatters wall-clock and tells you nothing
  about the production layout.
- **Local production captures are ALLOWED (user 2026-08-14), OLIVIA still the
  default.** Cores are the limit, not memory: one MPI rank per CPU at
  `OMP_NUM_THREADS=1` caps the local box at 12 real ranks against OLIVIA's 32.
  Reach for it when the ALLOCATION binds rather than wall-clock. Everything
  else is unchanged -- same driver, same profiled path, no toy probes, never
  split one simulation across machines. **Run local captures at the default
  nice 0 (user 2026-08-15); never renice one.** Treat any local rate as a noisy
  lower bound regardless.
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
  shared-source-time figure holds. The assumed cloud top is the DOMINANT
  optical uncertainty: every numerical optical claim must state it, and
  `--cloud-top-km` carries it on every figure title. The architecture guide
  owns the default and its measured consequences.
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
  `olivia.py` so it works for every future run.
- Stay reasonable with the shared allocation. Before meaningful work run
  `olivia.py jobs` and `olivia.py quota`, and run `olivia.py quota` again
  after submitting; size jobs from the recorded cost model rather than
  guessing, prefer the smallest run that answers the question, and do not
  cancel, overwrite, or restart work you did not start. Report what a job will
  consume before launching a large one.
- Keep every connection and authentication instruction in
  `docs/OLIVIA_CONNECTION_AND_2FA.md`; other files only link to it.
- Transfer a versioned `git archive` (`olivia.py sync`) plus the frozen table
  package (`olivia.py push-tables`), which is kept out of Git and moved
  separately. `sync` extracts over tracked files only and leaves the untracked
  bundle in place, so the cluster silently kept a stale bundle for an unknown
  span before 2026-07-30. `olivia.py` now fails closed on that: `build` and any
  `script` submission pinning `PROFILED_INTERACTION_MANIFEST_SHA256` refuse
  while the cluster manifest digest differs from this checkout's. Pass that key
  as `=auto` rather than a copied digest -- a hand-copied one proves only that
  the cluster agrees with itself. Do not upload untracked files, secrets, or
  local caches.
- Use Slurm only and never split a simulation across nodes. Every job that runs
  WarpX, and every interactive check that loads `warpx.rz`, must load the same
  module stack the build used; the block and its `libstdc++`/`CXXABI`
  rationale live in `docs/OLIVIA_COMMAND_WORKFLOW_NOTES.md`,
  "Runtime modules".
- The production single-node layout is one MPI rank per CPU with global
  `OMP_NUM_THREADS=1`, sized by `leg_ntasks` in `config/rrea_defaults.json`
  (128 ranks scale poorly, user 2026-07-14). Rebenchmark under Slurm
  before changing this default after a material cost-center change.
- Production captures default to **12 h legs on 32 ranks on the ORDINARY
  QoS** (user 2026-08-03, superseding the 2026-08-01 `devel` default;
  walltime must stay <= 12 h) continued with
  `PROFILED_VIDEO_RESTART_FROM=auto`. The whole
  shape lives in the profile (`legs`, `leg_walltime`, `leg_ntasks`,
  `leg_qos`, the last deliberately EMPTY so no `--qos` is passed); pass
  nothing at the command line to get it, and see that profile's `_purpose`
  for the measured scheduling and checkpoint-cadence rationale.
- **`afterany` dependency chains are ALLOWED (user 2026-08-13, lifting the
  2026-08-01 ban, whose reason was `devel`'s MaxJobsPU 2 -- so `LEG_QOS=devel`
  still takes `LEGS=1` and nothing else).** Prefer a chain for any multi-leg
  capture: hand resubmission depends on the operator's machine staying online
  and idled the v14 run for 3 h 35 m, 14 h 03 m and 3 h 15 m when it did not.
  Chaining costs nothing in scheduling -- a dependency-held job becomes
  backfill-eligible the instant its predecessor ends, which is the earliest a
  hand submission could have been entered, and our age never accrues either
  way. `CHAIN_AFTER=<jobid>` arms a chain behind a leg that is already queued
  or running, for a capture already under way. Over-queue the tail rather than
  under-queue it: legs that start past `stop_time` drain as verified no-ops.
- `devel` is now the FALLBACK, not the default: reach for it when backfill
  is slow, via `LEG_QOS=devel LEG_WALLTIME=02:00:00`. It outprioritizes
  every ordinary pending job but caps `MaxWall` at 02:00:00 with
  `DenyOnLimit`, so a longer `leg_walltime` under it is REJECTED outright.
  WALLTIME, not the QoS, was what blocked ordinary-QoS jobs: we can never
  win on priority (age never accrues), so we start ONLY by backfill, which
  walltime gates first. The profile's `_purpose` owns the numbers.
- Know which layout you actually get; the three submission paths differ.
  `submit_profiled_video_chain.sh` (the `RUN_PROFILE` path) passes
  `leg_ntasks` from `config/rrea_defaults.json`, and the driver's rank-aware
  rule then reduces `amr.max_grid_size` above its rank threshold.
  `submit_rrea_cd_campaign.py` passes its own `--ntasks`/`--cpus-per-task` on
  the command line and is the only path that sets scoped transport/fluid
  threads above one. NEVER submit `slurm_rrea_profiled_video_capture.sbatch`
  bare: its own `#SBATCH` header is frozen by the restart hash and is no longer
  the production shape. Pass the layout explicitly, or go through the chain
  script.
- Jobs running from scratch use absolute manifest/profile paths.

## Deliverable outputs

- Exactly two delivery folders exist; `docs/README.md` names them. Nothing else
  is a delivery location -- do not leave a deliverable in `tmp/`, in a capture
  directory, or in a scratchpad and call it delivered.
- FINAL products overwrite in place under those two folders. Mid-run previews
  must carry a distinct name (e.g. `..._PREVIEW_...`) so they cannot clobber a
  FINAL: pre-v8 FINALs are stale-annotated and irreplaceable because their
  captures were deleted.
- A video is ONE file, with the late part at fps/3 and no frame interpolation.
- Radio figures always carry the frozen multiband layout -- photometer and
  ER-2 irradiance panels included, on the same timeline. The row order and
  count are owned by the `PANEL_*` block in
  `scripts/plot_rrea_radio_multiband.py`; do not transcribe a count here.
- Frames never leave the cluster. Render with
  `cluster/olivia/slurm_rrea_profiled_video_render.sbatch` (submitted by hand)
  and download only the `.mp4`.
- Cloud-scattering transport is ALWAYS on for figures. For video it is derived
  by the renderer -- on for a final render of a complete capture, off for a
  mid-run preview -- so let it derive rather than forcing `RENDER_EXTRA_ARGS`.
- Reduce on the capture host BEFORE pulling. The slab lightcurves (the
  figure's slab panels and the video's strip) come from side-car CSVs that
  `scripts/extract_rrea_band_series.py` writes there, because the frame
  stream never leaves the cluster. The render sbatch re-reduces first; a pull
  without a render does not.
  The command sequence is one ordered procedure in
  `docs/OLIVIA_COMMAND_WORKFLOW_NOTES.md`, "Capture to deliverable"; the
  method and the two rules for reading a slab curve are in the architecture
  guide. Neither is restated here.
