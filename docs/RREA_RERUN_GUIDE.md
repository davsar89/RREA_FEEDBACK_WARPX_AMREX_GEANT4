# RREA Run and Validation Guide

The one simulation driver is `scripts/run_rrea_profiled_video_capture.py`.
Local and OLIVIA runs use the same canonical values in
`config/rrea_defaults.json` and the same profiled atmosphere path.

## Before a run

1. Validate the transport data semantically:

   ```text
   python scripts/validate_rrea_full_transport_tables.py
   ```

   The packed schema-6 bundle is tracked and travels with every clone and
   `olivia.py sync`; there is no separate table transfer.

2. Run the focused Python and native physics tests.
3. Build from the pinned pristine WarpX source through
   `scripts/prepare_rrea_warpx_source.py`.
4. For OLIVIA, check `olivia.py jobs` and `olivia.py quota`, then run
   `olivia.py sync`.

## Seed source

`seed_source_model` in `config/rrea_defaults.json` selects the source; the
default is `parma_continuous_column`: a continuous PARMA cosmic-ray
electron/positron column plus its stationary background at t = 0
(`scripts/rrea_parma_source.py` owns the physics; standalone audit via
`python scripts/rrea_parma_source.py`). Its `parma_continuous_source` block
sets latitude/longitude, minimum energy, `source_radius_m`, and
`macro_count` — one knob for stream and bath resolution together. The
mono-1-MeV pulse (`production_mono_1mev`) stays selectable, and Coleman-Dwyer
campaigns keep passing their model explicitly.

A FRESH PARMA start builds the vendored Fortran evaluator with gfortran and
stores the resolved flux table as `parma_source_table.txt` in the run
directory; every restart regenerates the schedule from that stored table
alone, so continuations on any machine need neither PARMA nor gfortran.
The table travels with `olivia.py pull-restart`/`push-restart`.

## Local capture

Pass the executable, direct schema-6 transport configuration, output root and
field amplitude to the one driver. The remaining physics comes from the
canonical defaults.

```text
python scripts/run_rrea_profiled_video_capture.py \
  --warpx-exe <warpx.rz> \
  --transport-config rrea_transport_tables/schema6/production/transport_physics.json \
  --run-root runs_rrea \
  --output-dir runs_rrea/<case> \
  --e0-peak-kv-per-m <E0>
```

## Restart

Use the same driver with `--restart-checkpoint`. Machine, launcher and paths
change freely. A **rank-count, engine or physics-model change** needs
`--restart-epoch-break --restart-epoch-reason <short_reason>`: rank-local
counters have to be refolded, and the engine aborts without that opt-in. This
is the sanctioned route for moving a checkpoint between OLIVIA and this laptop
at a different rank count. The engine's checkpoint physics-configuration
comparison owns restart compatibility; execution paths, launcher and output
cadences are not physics. Growing a capture past its
original stop time is allowed, but the existing `video_capture_steps.csv` must
stay an exact PREFIX of the regenerated schedule, so pass the SAME stop time
you are continuing from (or a longer one) and change nothing that moves an
already-captured frame. A shorter stop time replaces the late window and is
refused before anything is modified.

A restart that changes a physics closure must use an epoch break and record the
checkpoint time as a model discontinuity; pre- and post-epoch diagnostics are
not one homogeneous trajectory.

## Short convergence branches

Use fresh output directories and the same seed realization. Compare material
targets by setting conduction/reaction to `0.08`, `0.04`, then `0.02` and the
corresponding diffusion targets to `0.8`, `0.4`, then `0.2`:

```text
--material-conduction-target <target> \
--material-reaction-target <target> \
--material-diffusion-target <10*target>
```

Keep the hard guards at their resolved production values while tightening the
targets. Compare outer timesteps separately with `--dt-s 2.5e-9` and
`--dt-s 1.25e-9`. A closure
envelope branch selects its table with `--electron-closure-table <table.csv>`.
A short high-cap reference disables resampling with
`--population-target-electron-macros 0` and sets all three `--max-*-macros`
backstops to values justified by the run's memory headroom. For controller-only
RNG branches, `--population-controller-rng-salt <stream>` changes
only exact-CIC controller draws, while `--transport-rng-seed` changes the
physical transport realization.

The schema-9 reduced CSV records volume-, low-electron-, and source-weighted
E/N means and quantiles, material substeps and stiffness, controller exact
capacity/geometric floor, plus per-species effective sample size and maximum
macro weight. Time-integrate the weighted-mean series for an exposure; the
engine does not invent values between diagnostic rows.
When introducing this schema at a checkpoint, archive the old
`rrea_reduced.csv` first and restart with an epoch break so the engine creates
a new, unambiguously versioned stream.

To continue an OLIVIA capture on this machine, stage it in one step with
`python scripts/olivia.py pull-restart <run>`: it fetches the newest COMPLETE
checkpoint plus every artifact the driver refuses to restart without. A
long frame stream can be large; its compressed size is data-dependent,
so budget from the uncompressed estimate printed at launch and the realized
frame metadata. Stage onto a Linux filesystem, not `/mnt/c`, because the run
steps and checkpoints there.

On OLIVIA, keep the same `RUN_TAG` and use
`PROFILED_VIDEO_RESTART_FROM=auto`; the newest complete checkpoint is selected
semantically; the submitter reuses an existing scratch directory only when
`PROFILED_VIDEO_RESTART_FROM` is literally `auto`, and refuses an explicit
`chkNNNNNN` path there even though the driver itself accepts one. A capture
directory does not imply that a job is active--check `olivia.py jobs` before
submitting. For an executable or rank change also set
`PROFILED_VIDEO_RESTART_EPOCH_REASON=<short_token>`. Each submission is one
explicit job; there is no dependent wall-time chain.

## Coleman-Dwyer campaign

Use `cluster/olivia/submit_rrea_cd_campaign.py`. The campaign keeps its fixed
field grid, 10 us observation window, complete-realization statistics,
all-physics interactions and separate seed cohorts. The planner and driver
validate these values directly; there is no hashed execution contract.

The primary observable is cumulative signed local-runaway plane flux, with
all-tracked signed flux as the recrossing audit. A completed endpoint also
reports the 8/9/10 us downstream-flux growth and measured plane-arrival speed.

## Products

- The standard multiband model-scope figure and separate direct off-axis
  Huygens CSV/metadata products.
- The standard six-panel MP4s.

`scripts/plot_rrea_radio_multiband.py` draws thin-slab populations, optical source
rates, z-resolved line-source EFCM/LIP fields, and current-moment ground
LF/VLF curves. Those panels are approximations with their validity limits
printed on the figure; they are not the direct Huygens field.
`compute_rrea_em_radio.py --observer-offset-km ...` evaluates the closed
Maxwell surface and is the direct free-space off-axis result. It applies no
ground reflection, ionosphere, terrain, or antenna gain; optional EFCM
responses are unit-gain and explicitly uncalibrated.

The standard video's left profile axis uses one fixed scale for the initial
radial mean, current radial mean, and red `r = 0` curve. The latter is the
first cell-centred radial sample, labelled `r = 0` by convention.

Reduce and render on the capture host before pulling large products. Current
OLIVIA commands live only in `docs/OLIVIA_COMMAND_WORKFLOW_NOTES.md`.
