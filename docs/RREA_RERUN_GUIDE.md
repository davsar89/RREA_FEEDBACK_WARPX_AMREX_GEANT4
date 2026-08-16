# RREA Production and C&D Run Guide

This is the only current run guide.

## Non-negotiable run contract

`AGENTS.md` is the policy source: the profiled capture driver, the frozen
schema-6 bundle and its explicit manifest/digest, the unity transport scales,
the ban on toy engine paths, and local timing as non-evidence. Two rules are
specific to invoking the driver:

- Supply E0 explicitly. It has no production default.
- Put every fresh output strictly below an explicit `--run-root`. Replacing an
  existing run additionally requires `--overwrite-output` and its ownership
  marker.

The production manifest digest is `DEFAULT_MANIFEST_SHA256` in
`scripts/rrea_run_support.py`, and how you pass it depends on the caller:

- **Through `olivia.py`** (every cluster submission): pass
  `PROFILED_INTERACTION_MANIFEST_SHA256=auto`. It resolves the digest from
  that constant after checking the cluster bundle matches, and refuses any
  digest that does NOT equal the verified current one. (It cannot refuse a
  copied digest as such: one that happens to match is indistinguishable and
  is forwarded. Passing `=auto` is therefore a discipline, not something the
  tool can enforce for you.) AGENTS.md, "OLIVIA", owns why a hand-copied
  digest is forbidden; it is not repeated here.
- **Direct `python scripts/...` invocations** (the local smoke below, and the
  C&D campaign planner): these take `--manifest-sha256` and reject anything
  that is not a literal 64-hex digest — `auto` fails closed. Read the value
  out of `DEFAULT_MANIFEST_SHA256` and paste it. The placeholder
  `<pinned schema-6 manifest digest>` in the commands below marks exactly
  these.

**The table bundle does not travel with the code.** It is gitignored, so
`olivia.py sync` (a `git archive` extracted over tracked files) leaves the
cluster's copy untouched. After regenerating or reinstalling a bundle, run
`python scripts/olivia.py push-tables`. Builds and submissions now refuse
while the cluster bundle differs from this checkout's, so a missed push fails
closed rather than producing wrong physics.

Verify the bundle and all declared artifacts before a run:

```powershell
python scripts/validate_rrea_full_transport_tables.py
```

## Prepare and build WarpX 26.06 locally

Keep the pristine WarpX checkout, prepared source, and build tree outside the
repository. The overlay preparation command is deterministic:

```bash
python3 scripts/prepare_rrea_warpx_source.py \
  --warpx-source /path/to/pristine/WarpX-26.06 \
  --output-dir /tmp/warpx-rrea-prepared \
  --overlay-dir /path/to/repo/native_amrex_rrea \
  --force

cmake -S /tmp/warpx-rrea-prepared -B /tmp/warpx-rrea-build \
  -DRREA_AMREX_OVERLAY=/path/to/repo/native_amrex_rrea \
  -DRREA_AMREX_BUILD_TESTS=ON \
  -DWarpX_DIMS=RZ -DWarpX_COMPUTE=OMP -DWarpX_MPI=OFF \
  -DWarpX_PRECISION=DOUBLE -DWarpX_PARTICLE_PRECISION=DOUBLE \
  -DWarpX_EB=ON -DWarpX_OPENPMD=OFF -DWarpX_QED=OFF
cmake --build /tmp/warpx-rrea-build --target app_rz -j2
```

After changing copied files under `native_amrex_rrea/warpx_overlay`, re-run the
preparation command and force the RREA objects, WarpX archive, and executable
to rebuild. A clean generated build is the safest local correctness check.

Always finish local work by executing the native smoke suite — building it is
not running it (the OLIVIA build job runs every smoke binary it finds —
including the two production-linked overlay twins of the work-graph and
charged-interleave smokes — and fails closed; do the same locally). The
standalone native build is the simplest runner:

```bash
cmake -S /path/to/repo/native_amrex_rrea -B /tmp/rrea-native-build \
  -DAMReX_DIR=/path/to/amrex-install/lib/cmake/AMReX \
  -DRREA_AMREX_BUILD_TESTS=ON
cmake --build /tmp/rrea-native-build -j
ctest --test-dir /tmp/rrea-native-build --output-on-failure
```

## Immutable source

Scientific OLIVIA work starts from `git archive HEAD`, never a copied working
tree. Record the full commit hash and embed a one-line
`CODEX_SOURCE_COMMIT` member containing that exact hash at the archive root:

```powershell
$sourceCommit = (git rev-parse HEAD).Trim()
git archive --format=tar `
  "--add-virtual-file=CODEX_SOURCE_COMMIT:$sourceCommit" `
  --output rrea_source.tar HEAD
$sourceArchiveSha = (Get-FileHash -Algorithm SHA256 rrea_source.tar).Hash.ToLowerInvariant()
[System.IO.File]::WriteAllText(
  (Join-Path (Get-Location) "rrea_source.tar.sha256"),
  "$sourceArchiveSha`n",
  [System.Text.UTF8Encoding]::new($false)
)
```

The marker is the canonical source identity after extraction, when the archive
has no `.git` directory. Transfer both the archive and its one-line lowercase
digest marker. Do not infer either identity from a directory name or an
abbreviated hash.

The single build launcher is
`cluster/olivia/slurm_build_warpx_lto_only.sbatch`. It requires absolute
`RREA_SOURCE_ARCHIVE`, `RREA_SOURCE_ARCHIVE_SHA256_FILE`, `WARPX_SRC`,
`AMREX_SRC`, and `RREA_INSTALL_PARENT` values. It verifies the embedded commit,
archive digest, its own archived bytes, and clean pinned upstream commits
before preparing sources or compiling:

```bash
sbatch --export=ALL,\
RREA_SOURCE_ARCHIVE=/absolute/upload/rrea_source.tar,\
RREA_SOURCE_ARCHIVE_SHA256_FILE=/absolute/upload/rrea_source.tar.sha256,\
WARPX_SRC=/absolute/src/WarpX-26.06,\
AMREX_SRC=/absolute/src/AMReX-26.06,\
RREA_INSTALL_PARENT=/absolute/install-parent \
cluster/olivia/slurm_build_warpx_lto_only.sbatch
```

The Slurm job loads `NRIS/CPU`, `foss/2025a`, and the matching build-only
`Python/3.13.1-GCCcore-14.2.0` module, then creates a never-reused prefix
containing the source commit and Slurm job ID, persists the prepared WarpX and
AMReX trees, and builds the production executable plus native smokes/oracle. It
prints `SOURCE_COMMIT`, `PREFIX_ROOT`, and `WARPX_EXE` on success; the prefix
name carries the commit, so the executable identifies its own source.

The build emits no certificate. What protects the physics is described in
AGENTS.md, "Frozen transport and physics contracts".

## Short real-path local capture

The following is a short integration run, not a C&D verdict. Adjust the
executable and output locations, but keep the explicit manifest, digest, E0,
run root, and realistic profiles:

```powershell
python scripts/run_rrea_profiled_video_capture.py `
  --warpx-exe C:\path\to\warpx.rz.exe `
  --output-dir C:\rrea-runs\e105_smoke `
  --run-root C:\rrea-runs `
  --manifest rrea_transport_tables\schema6\production\manifest.json `
  --manifest-sha256 <pinned schema-6 manifest digest> `
  --launcher none --ranks 1 --cpus-per-rank 1 `
  --e0-peak-kv-per-m 105 `
  --stop-time-s 1e-8 --video-capture-final-time-s 1e-8
```

For a production C&D realization, add:

```text
--seed-source-model coleman_dwyer_7p2mev
--seed-realization-id <independent integer>
--cd-plane-diagnostics
--population-target-electron-macros 0
```

The driver then enforces the contract seed cohort
(`CD_INITIAL_SEED_COUNT`, or the explicitly justified
`CD_ESCALATED_SEED_COUNT` escalation, in `scripts/rrea_cd_contract.py`) as
simultaneous unit-weight seeds, deterministic stratified 7.2 MeV energies,
signed plane counters, strict predicted-population ceilings, and a distinct
transport RNG stream.

The active scientific scope is `cd-all-physics-10us-v1`. It requires:

```text
--stop-time-s 1e-5
--video-capture-final-time-s 1e-5
--video-nr 64 --video-nz 128
--early-frames 2 --late-frames 2
--native-ion-drift
```

Its exact E0 grid and its engineering, confirmatory, and escalation
realization-ID cohorts live in `scripts/rrea_cd_contract.py`
(`CD_ALL_PHYSICS_10US_E0_KV_PER_M`, `CD_ALL_PHYSICS_ENGINEERING_IDS`,
`CD_ALL_PHYSICS_CONFIRM_100K_IDS`, `CD_ALL_PHYSICS_CONFIRM_200K_IDS`); read
them from there rather than retyping them. The campaign rejects
photon-feedback suppression, transport
sensitivity controls, disabled positron/fluid transport, and non-unity
physical or photon-channel scales. Do not run a feedback-off comparison.
Every result is labeled
`EARLY_TIME_ALL_PHYSICS_CD_COMPARISON_10US`: the 10 us observation window may
reduce long-loop feedback, but it is neither a feedback switch nor evidence of
feedback-free RREA.

## Restart

Use the same resolved executable, MPI layout, input/profile/manifest hashes,
physics controls, source schedule, video-v3 geometry, and plane configuration:

```text
--restart-checkpoint auto
```

The driver authenticates the checkpoint and immutable attempt provenance,
validates every retained CSV/binary stream, and only then trims divergent tails
and appends. A campaign restart may only finish the original scope stop time
(`CD_ALL_PHYSICS_10US_STOP_TIME_S` in `scripts/rrea_cd_contract.py`); it
cannot extend the scientific observation window. Do not manually edit a
capture before restart.

### Restart-epoch escalation (executable rebuild / rank-count change)

Executable and MPI rank count are the only identity gates with a sanctioned
break, and it is never implicit. A **break leg** -- the first leg on a rebuilt
engine, or any leg that changes `LEG_NTASKS` -- sets
`PROFILED_VIDEO_RESTART_EPOCH_REASON=<why>`, which arms
`--restart-epoch-break`: engine and driver then tolerate and RECORD those
deviations (checkpoint metadata + command provenance) instead of aborting,
and the per-rank counters fold deterministically onto the new layout. A
rank-count change must also pin `PROFILED_VIDEO_MAX_GRID_SIZE=64` at 64+
ranks, or the driver's rank-aware default changes the pinned
`amr.max_grid_size` token and the BoxArray. Every LATER leg of an
epoch-broken run needs the standing acknowledgment
`PROFILED_VIDEO_RESTART_EPOCH_ACK=1` (the leg-1 command provenance record is
write-once, so its ranks/executable/sbatch-hash comparisons stay mismatched
forever); the
first leg after any edit to the capture sbatch itself needs the same ACK for
its self-hash. The physics-configuration byte match never relaxes -- hold the
thread knobs and every physics flag fixed across a break.

### Extending a finished profiled capture past its stop time

A profiled video capture (not a C&D campaign) can be continued past the stop
time it was launched with, so a completed 200 us run reaches 500 us by adding
legs rather than by rerunning from step 0. `stop_time`, `max_step` and
`my_constants.final_time_s` are already in the restart contract's mutable set,
the field taper is radial and carries no time dependence, and the seed weight
is `injected_real_electrons / macro_count`, so nothing physical moves. The
capture sbatch stages the last COMPLETE checkpoint as the restart anchor, and
its drain guard compares against the stop time you pass, so a larger one
resumes instead of draining.

The constraint is the frame schedule, which the restart leg regenerates and
which may only ever grow by appending (`require_identical_file(...,
allow_append=True)`). The late segment is
`linspace(early_stop_s, final_time_s, late_frames)`, so the new stop time must
land on the existing grid; solve for it rather than rounding to a nice number:

```python
spacing = (old_final_s - early_stop_s) / (old_late_frames - 1)
late_frames = round((target_s - early_stop_s) / spacing) + 1     # 500 us -> 4125
stop_time_s = repr(early_stop_s + spacing * (late_frames - 1))   # 17 digits
```

Pass both as explicit `KEY=VALUE` arguments (they beat the run profile) with
`PROFILED_VIDEO_RESTART_FROM=auto` and the unchanged `RUN_TAG`. If the
regenerated schedule is not a prefix the leg fails closed and captures
nothing, so a wrong stop time costs a queue slot, never the run.

Budget the disk before committing to a longer window, because the frame stream
dominates everything else the run writes. One frame is
`len(arrays_per_frame) * nr * nz * real_size_bytes`; read those from the
capture's own video-capture metadata rather than assuming, since
`real_size_bytes` is 8 in production (double what a float32 stream would cost).
At the E125 geometry that is 80 MB per frame, so 200 us is 1719 frames /
138 GB and 500 us is 4244 frames / 340 GB -- and the driver prints exactly this
estimate as `video capture schedule: N frames (~X GB raw frame stream)` at the
top of every leg, which is the number to trust. On top of the live stream, the
final leg tars the whole capture into permanent storage with `zstd -8`, so plan
for that archive alongside it, not instead of it.

Two files must NOT be edited while such a run is extendable, because their
hashes are pinned in the capture's recorded command provenance and
strict-matched on every restart:
`cluster/olivia/slurm_rrea_profiled_video_capture.sbatch`
(`canonical_sbatch_sha256`) and `cases/rrea/production/inputs`
(`base_input_sha256`). The driver itself is not hashed for a video-chain run
(`runner_source_set_sha256` is null unless the C&D campaign submitter sets it),
so driver fixes remain deployable mid-run.

## C&D analysis and campaign planning

Analyze completed capture directories with:

```powershell
python scripts/report_rrea_coleman_dwyer_production.py RUN_DIR [...] `
  --output-json rrea_cd_report.json
```

The report uses cumulative signed plane flux at 10 us, realization-level
Student-t intervals, both 276 and 284 kV/m denominator curves, and run-identity
binding (all results share one transport manifest, executable, runner source
set, and canonical sbatch) plus timestep, radial-domain, taper, and
resolved-attempt evidence. The exact injection-to-284-crossing integral is
analytic context; verdict ratios use the canonical half-cell-inset plane
endpoints that were actually observed. Results at or below
`CD_ALL_PHYSICS_10US_ENDPOINT_MAX_E0_KV_PER_M` are source-conditioned
endpoint comparisons only; higher fields may additionally report a
post-equilibration spatial slope when the existing distance/plane gates pass.
Late growth at high E0 is retained as all-physics context and is not treated
as a calibration target. Machine-readable output uses
`rrea_cd_all_physics_10us_report_v1`.

Plan OLIVIA cases without submitting:

```powershell
python cluster/olivia/submit_rrea_cd_campaign.py `
  --stage dt-matrix --campaign-id <slug> `
  --repo-root /absolute/olivia/repository `
  --warpx-exe /absolute/olivia/warpx.rz `
  --warpx-executable-sha256 <approved-executable-sha256> `
  --manifest /absolute/olivia/repository/rrea_transport_tables/schema6/production/manifest.json `
  --manifest-sha256 <pinned schema-6 manifest digest> `
  --output-json <plan.json>
```

Dry-run planning is the default. Submission additionally requires `--submit`,
the exact approved plan-contract SHA-256, and an authorization note. Never use
those flags without the user's explicit authorization.

Timestep and geometry engineering use the engineering realization IDs at the
anchor fields declared in `scripts/rrea_cd_contract.py`
(`CD_ALL_PHYSICS_10US_DT_ANCHOR_E0_KV_PER_M` and
`CD_ALL_PHYSICS_10US_GEOMETRY_E0_KV_PER_M`). If geometry uncertainty requires
the fixed confirmatory cohort, run a fresh fixed cohort at all three
geometries; do not mix the engineering and confirmatory ensembles. Those
geometry runs do not replace any member of the separately declared
confirmatory E0 scan.

The geometry certificate is the only campaign certificate. Produce it with
`python scripts/report_rrea_coleman_dwyer_production.py ...
--geometry-certificate-output <file>`, then pass it back to the campaign
submitter as `--geometry-certificate <file>` plus its
`--geometry-certificate-file-sha256`. The `e0-scan` and `stats-escalation`
stages refuse to plan without that authenticated pair, and its accepted dt
must match the stage's `--accepted-dt-ns`.

A fresh escalated-cohort run is statistical escalation only and is never
pooled with initial-cohort results. It is requested in plain config: the
escalated cohort plus an explicit `--seed-escalation-reason`, normally that
the complete canonical initial-cohort scan ensemble at that E0 exceeded
`CD_PRIMARY_CI_HALF_WIDTH_FRACTION` on the primary CI half-width. The report
reads the dt ladder as plain evidence and binds every
result to one manifest, executable, runner source set, and sbatch hash.

Create and inspect one complete canonical dry-run plan for each stage/cohort
first. Actual submissions are shards selected from that exact parent and must
supply `--canonical-stage-plan` plus its file SHA-256. This applies to
timestep, geometry, E0-scan, and statistical-escalation stages. Keep the
one-case high-field review rule. The final report rejects overlapping shards,
missing cases, altered resolved controls, or any shard union different from
its canonical parent. The confirmatory E0 parent is the full cross product of
the contract field grid and the confirmatory realization IDs, with no
omissions.

E119 may be excluded at planning time with the campaign submitter's
`--resource-limited-e0 119`. The written justification belongs to the report:
`scripts/report_rrea_coleman_dwyer_production.py` takes `--resource-limited-e0`
and `--resource-limit-reason` together, recording why the exact all-physics
10 us single-node cases could not complete within authorized resources. This
creates a partial timestep/geometry path so lower fields can proceed, but it
cannot produce a definitive E119 verdict or conceal a physics, convergence,
eligibility, or data-integrity failure.

This guide defines the workflow; it does not claim that any all-physics 10 us
campaign realization or resulting C&D verdict has been completed.

## OLIVIA

Before any remote action, follow AGENTS.md, "OLIVIA": it carries the reading
order, the quota rules, and the module-stack rule every WarpX job obeys.

The canonical launcher is
`cluster/olivia/slurm_rrea_profiled_video_capture.sbatch`.

Multi-day captures are submitted through
`cluster/olivia/submit_profiled_video_chain.sh` (via
`python scripts/olivia.py script`, KEY=VALUE arguments). AGENTS.md,
"OLIVIA", owns which leg shape to reach for, whether to chain, and why; it is
not restated here, because that choice turns on measured queue behaviour
that changes.
Every number comes from `config/rrea_defaults.json` -- `capture_defaults`
for shared driver defaults and `run_profiles.<name>` for the case --
including population control and the leg shape itself
(`legs`/`leg_walltime`/`leg_ntasks`/`leg_qos`). The E125 200 us capture is:

```bash
python scripts/olivia.py script cluster/olivia/submit_profiled_video_chain.sh \
    RUN_PROFILE=e125_200us_10km \
    RUN_TAG=<unique run tag> \
    RREA_WARPX_EXE=<approved engine build>/bin/warpx.rz.MPI.OMP.DP.PDP.EB \
    PROFILED_INTERACTION_MANIFEST_SHA256=auto
```

To continue a capture already under way, add `PROFILED_VIDEO_RESTART_FROM=auto`
and `LEGS=<chain length>`; add `CHAIN_AFTER=<jobid>` when a leg is still queued
or running, which counts that job as leg 1 and hangs the rest off it.

Passing extra `PROFILED_VIDEO_*` KEY=VALUE overrides is for one-off
experiments only; a repeated configuration belongs in `run_profiles`.

Monitor with `python scripts/olivia.py status <jobids>` (one-shot snapshot) or
`python scripts/olivia.py watch <jobid> [--until-time-s T]`.

## Minimum verification after changes

- Run the complete Python test suite under WSL/Linux plus the native smokes.
- Rebuild the WarpX 26.06 RZ executable from a freshly prepared overlay.

`AGENTS.md`, "Frozen transport and physics contracts", owns the rest: the
frozen-bundle and table validators, the independent ESTAR closure, and the
short real capture required after field, deposition, or event-accumulation
changes. After restart-related changes, also exercise video-v3 and plane-flux
append/trim.
