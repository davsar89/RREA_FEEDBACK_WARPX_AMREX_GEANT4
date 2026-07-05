# Current Profiled Run Status

Last updated 2026-07-03. NEW: first video run on the photon-transport fix stack
(E0=90). The 85/90/95/100 series below is the PRIOR fixed-physics stack.

## CURRENT: E0=90 NEW-PHOTON-PHYSICS rerun (OLIVIA job 1474408)

First profiled video on the photon-transport fix stack, commit `9543604`
(FIX-1/2/4A/7/8/9 + new v4 full-transport tables). Full rebuild of tables +
`warpx.rz` (both changed vs the old series). Built **-Ofast -O3 -march=native**
(user preference; validated bit-identical to strict -O3 through the avalanche
growth+peak). 500 us, 16x2 cores, mgs=64, 400 frames 0-10 us + 300 frames
10-500 us, checkpoints/4000; wall 32:44.

- Archive sha256 `3fd71d9518d7e6fa018a82804aad25ae43931182effa1dd4b35c21c86dd30120`
  (883 MB), kept both sides: OLIVIA `runs/profiled_video_v4_1474408` + local
  `runs_rrea/profiled_video_500us_olivia_E90_newphys_1474408` (do not
  clean up). Products: 3 MP4s in `rendered_video/` (2x2 grid, dark, light-curve
  inset; 0_10us / 10_500us / cinematic warp 1165f). Fixed color limits
  (rescanned): electron log10 3.5..7.5, ion 7..13, field 0..90.
- **Physics headline:** the photon fixes make E90 far weaker. Peak
  N(>=1 MeV) = **1.13e14 @ 4.5 us** vs the old E90's 8.27e14 (~7x lower); fully
  self-quenched by ~7 us. Electron multiplication (peak / end-of-injection) =
  **x3.4 (~1.2 e-folds)**, only **~26% above Coleman-Dwyer** single-pass
  (N_lambda=0.988 -> M_CD = x2.69). The old physics multiplied far above C-D;
  the fixes removed the spurious over-multiplication and the sim now tracks RREA
  theory closely.

## E0 series summary -- PRIOR fixed-physics stack (85/90/95 weak TGF; 100 strong)

| E0 (kV/m) | job    | duration | peak N(>=1 MeV) | xseed | e- gone by | walltime |
|-----------|--------|----------|-----------------|-------|------------|----------|
| 85        | 1463876| 0-100 us | 2.35e14 @ 3.8us | 2.4   | ~37 us     | 9.6 min  |
| 90        | 1464501| 0-500 us | 8.27e14 @ 4.75us| 8.3   | ~37 us     | 46 min   |
| 90 (dense)| 1465535| 0-500 us | (same physics)  | 8.1   | ~37 us     | 46 min   |
| 95        | 1467066| 0-1000 us| 3.01e15 @ 5.5us | 30    | ~67 us     | 2h11m    |
| 100       | 1468380| 0-1000 us| 1.164e16 @ 6.1us| 116   | ~49 us*    | 3h59m    |

Multiplication rises steeply with E0 (x2.4 -> x8.3 -> x30 -> x116 across
85/90/95/100), ~x3.7 per +5 kV/m, but self-quenches every time. E0=100 is the
first run to cross the 1e16 ceiling (1.164e16 peak = strong TGF); it still
rolls over hard -- the peak decays to ~2x seed by 10 us. Higher E0 lengthens
the active phase but not monotonically (electrons persist to ~67 us at 95;
E100's more violent pulse burns out to N>=0.5e14 by ~49 us with a low straggler
tail out to ~100 us). *E100 "gone by" measured at the N>=0.5e14 significant
level; a ~1e11 straggler tail persists to ~100 us.

## CURRENT: 0-1000 us E0=100 Run (OLIVIA job 1468380) -- first strong TGF

Same recipe as the E95 run (warp-aware capture, 2x2-grid render, stop 1e-3 s =
400,000 steps) but E0_peak = 100 kV/m. Probe 1468121 (10 us; 5 us was too short
since E100 peaks later than E95) passed the gate: x116 the seed peaking at
6.1 us, then a hard rollover to ~x2 by 10 us -- bounded self-quench, no
relativistic-feedback runaway. Production COMPLETED in 3h59m (the x116 pulse
makes the first ~10 us ~2x heavier per step than E95; the 10-1000 us tail races
once the pulse quenches). Peak N(>=1 MeV) = 1.164e16 at 6.13 us -- the first run
in the series to cross 1e16, so titles auto-read "TGF" (not "weak TGF").
Energetic electrons drop below N>=0.5e14 by ~49 us (low ~1e11 straggler tail to
~100 us), then ion-cloud relaxation and slow field recovery out to 1000 us.

```text
OLIVIA:  .../runs/profiled_video_v4_1468380/video_capture_1468380.tar.zst
local:   runs_rrea/profiled_video_1000us_olivia_E100_1468380/
sha256:  b9c29dafbfe4343898970eb8144bb46c42e7bd4446f615740220c8de0e7602f0  (1.78 GB; 18.92 GB extracted, 1314 frames)
```

Warp-capture spec `0:0.15,1:0.15,10:0.8,25:4,60:15,150:50,1000:250` @ 12 fps.
Render map integrity verified clean (renumbering fix at 766a06a holds). Products
in `rendered_video/` (2x2 grid, dark, spike repair, bounded linear-time
light-curve inset, TGF tag): `profiled_rrea_0_1us...4panel.mp4`,
`profiled_rrea_1_1000us...4panel.mp4` (driver-named), and
`profiled_rrea_cinematic...4panel.mp4` (51.8 s). Render knobs match the E95
recipe except `--field-limits-kvpm=0,100` and the ion upper limit raised to
`--positive-ion-log-limits=7,14.5` (E100 ions peak at log10 14.42, vs 14 ceiling
before -- scanned from the frame data to avoid clipping the hottest ion frame;
electron 3.5..9.5 still fits the 9.39 peak). Both raw-archive copies kept
(OLIVIA permanent dir + local extracted run dir) -- re-render without rerun.

## PREVIOUS: 0-1000 us E0=95 Dense-Capture Run (OLIVIA job 1467066)

Same parameters as the E90 dense run (warp-aware capture, 2x2-grid render)
but E0_peak = 95 kV/m and stop 1e-3 s (400,000 steps). Probe 1467014
(5 us) passed the gate: x30 the seed by 5 us, growth decelerating toward
rollover (self-quench) -- bounded, weak TGF. Production COMPLETED in 2h11m
(the extra 500 us of ion-relaxation tail is cheap once the pulse quenches).
Peak N(>=1 MeV) = 3.01e15 at 5.5 us, energetic electrons gone by ~67 us,
then ion-cloud relaxation and slow field recovery out to 1000 us.

```text
OLIVIA:  .../runs/profiled_video_v4_1467066/video_capture_1467066.tar.zst
local:   runs_rrea/profiled_video_1000us_olivia_E95_1467066/
sha256:  09ee5b75781ad59c00d41cfe7cc900505506cc840887970d3bc1002633122fd8  (1.76 GB; 17.62 GB extracted, 1314 frames)
```

Warp-capture spec `0:0.15,1:0.15,10:0.8,25:4,60:15,150:50,1000:250` @ 12 fps.
Render map integrity verified clean (0 mismatches -- the renumbering fix at
766a06a holds on a fresh capture). Products in `rendered_video/` (2x2 grid,
dark, spike repair, bounded light-curve inset, weak-TGF tag): 0_1us (240 f),
1_1000us (500 f, correctly named by the driver), cinematic (1242 f). Render
knobs match the E90 dense recipe except `--field-limits-kvpm=0,95` and the
warp spec above.

## E0=90: 0-500 us Dense-Capture Run (OLIVIA job 1465535)

Rerun of 1464501 (same physics, deterministic match) with a WARP-AWARE
capture schedule (`--warp-capture-spec "0:0.12,1:0.12,7:0.6,20:3,40:12,
100:40,500:120"` at 12 captured frames per second of warped video): 1263
frames total, 248 real frames across the 1-7 us pulse (vs 6 uniform ones
before), eliminating the interpolation ghosting in the cinematic slow-mo.
COMPLETED in 46:37.

```text
OLIVIA:  .../runs/profiled_video_v4_1465535/video_capture_1465535.tar.zst
local:   runs_rrea/profiled_video_500us_olivia_E90_dense_1465535/
sha256:  7a5fa3167d411f2e4fa41c651e7bc915636f09b22a9277550a156ca795e045a5  (1.6 GB; 16.94 GB extracted, 1263 frames)
```

Products in `rendered_video/` (2x2 grid, dark, spike repair, linear-time
light-curve inset, weak-TGF title tag): `profiled_rrea_0_1us...4panel.mp4`
(240 f), `profiled_rrea_1_500us...4panel.mp4` (500 f),
`profiled_rrea_cinematic...4panel.mp4` (1165 f / 48.5 s). These SUPERSEDE
the 1464501 renders for presentation use (1464501 kept as record).

Caveat: this capture was produced at commit `c84c0e6`, whose frame-schedule
renumbering had a collision bug -- 296 of 740 segment capture_index
mappings in `capture/video_render_map.json` were corrupted (raw frames and
per-frame steps were always correct). The LOCAL copy was repaired from the
steps (original kept as video_render_map.json.orig); the archived copy on
OLIVIA retains the corruption, so repair from steps again if re-extracted.
Fixed in the driver at `766a06a` (two-pass renumbering).

## PREVIOUS: 0-500 us E0=90 Video Run (OLIVIA job 1464501, COMPLETED)

Run 2026-07-02: E0_peak = 90 kV/m (profile peak ~12 km MSL), stop 5e-4 s
(200,000 steps, dt 2.5 ns), 1e14 real seed electrons in 10,000 macros,
240 early + 500 late frames (739 written), 16 ranks x 2 threads,
max_grid_size 64, checkpoints every 10,000 steps. Gate probe 1464455
(5 us): N(>=1 MeV) grows to x8.1 of the seed by ~4.8 us and rolls over --
bounded, no runaway feedback. Production COMPLETED in 46 min wall
(Evolve 2753 s, 21.6 CPU-hours, MaxRSS 87 GB): the pulse quenches early
and the 40-500 us ion-relaxation steps race.

Physics: N(>=1 MeV) peaks at 8.27e14 at 4.75 us (deterministic match with
the probe), energetic electrons fully gone by ~37 us, ion cloud
(p99.9 ~ 10^13.4 m^-3) then relaxes slowly with visible drift filaments;
|E| recovery is gradual through 500 us.

**Re-render archive (DO NOT DELETE -- either copy):**

```text
OLIVIA:  .../warpx_rrea_smoke/runs/profiled_video_v4_1464501/video_capture_1464501.tar.zst
local:   runs_rrea/profiled_video_500us_olivia_E90_1464501/video_capture_1464501.tar.zst
sha256:  02707da94c1bc22cdaf17bfc50791ad033a094d999a96244c4f85778fdff635b  (1.0 GB; 9.91 GB extracted, 739 frames)
```

Rendered products (2x2 grid layout, dark, spike repair, light-curve inset;
15.5 min with --jobs 3) in `rendered_video/`:

```text
profiled_rrea_0_1us_24fps_r600_4panel_24fps.mp4      (240 frames, 10 s)
profiled_rrea_1_500us_24fps_r600_4panel_24fps.mp4    (500 frames, 20.8 s; renamed -- see note)
profiled_rrea_cinematic_r600_4panel_24fps.mp4        (1165 frames, 48.5 s,
    warp spec 0:0.12,1:0.12,7:0.6,20:3,40:12,100:40,500:120)
```

Same knobs as the 100 us cinematic recipe below except
`--field-limits-kvpm=0,90` and the warp spec above. Naming note: the
capture driver used to hardcode "1 to 100 us" segment labels; this run's
late MP4 was renamed locally and the driver now derives titles/output
names from the actual times (segment KEYS stay `early_0_1us`/
`late_1_100us` -- structural). This capture shows the same static
box-boundary sampling artifact at t=0 (145 cells, |E| up to 22.4 MV/m;
repaired at render time) and additionally a FAINT vertical ion-density
trace at r ~ 320 m -- the sampler artifact touches the ion array too, so
the capture-side FillBoundary fix remains the proper solution.

## CURRENT: 0-100 us Fixed-Physics Video Run (OLIVIA job 1463876)

The first full 0-100 us profiled video run with the 2026-07 fixed physics
(transport fixes + scattering review, source commit `504406f`, v4 manifest
`29efeedc...`) ran on OLIVIA on 2026-07-02 and COMPLETED:

```text
Config:   E0_peak = 85 kV/m (profile peak at ~12 km MSL; domain base z=0 at
          9 km MSL, grid spans 9-16 km), 240x1000 cells, dt 2.5 ns,
          40000 steps (100 us), 10000 seed macros = 1e14 real electrons,
          native ion drift, cloud closure off, video 600x1000 over
          r 0-600 m / z 0-7 km, 240 early + 360 late frames (599 written).
Cluster:  16 MPI ranks x 2 OMP threads (32 cores), amr.max_grid_size=64,
          checkpoints every 4000 steps. Evolve time 573.5 s (~9.6 min);
          total cost ~5 core-hours. Sizing per docs/OLIVIA_CPU_SCALING_2026_07.md
          (scaling knee at 32 cores; >32 not worth it at this problem size).
Physics:  single avalanche pulse -- N(>=1 MeV) grows to ~2.3e14 by ~4 us,
          decays to ~2e11 by 25 us, fully relaxed by ~50 us; the late video
          segment shows ion-density and field recovery. E0 = 80 kV/m is
          REJECTED by the driver (no above-threshold region on this profile),
          so 85 kV/m is the lowest usable operating point.
```

**Re-render archive (DO NOT DELETE -- either copy):** the raw frame stream +
all metadata needed to re-render the video with different aesthetics without
rerunning the simulation:

```text
OLIVIA:  /cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/profiled_video_v4_1463876/video_capture_1463876.tar.zst
local:   runs_rrea/profiled_video_100us_olivia_E85_1463876/video_capture_1463876.tar.zst  (extracted in capture/)
sha256:  af1316a498640e0935d5acd530e3cb983b575f2c6d781e40582f59b78683268d  (709 MB; 8.63 GB extracted)
```

Contents: `rrea_video/video_frames.bin` (599 frames x 3 float64 fields --
n_energetic_e >= 1 MeV, n_positive_ion, |E| kV/m -- on the 600x1000 video
grid), frame/capture metadata, `video_render_map.json`, seed schedule,
`rrea_reduced.csv` (diag every 50 steps), stdout/stderr, particle/field
moment CSVs. Colormaps, limits, smoothing, panels, fps, dpi are all
render-time choices; NEW physical quantities or higher capture resolution
would need a rerun.

Local re-render recipe (used for the current products):

```powershell
python scripts\render_rrea_profiled_video.py `
  runs_rrea\profiled_video_100us_olivia_E85_1463876\capture `
  --output-dir runs_rrea\profiled_video_100us_olivia_E85_1463876\rendered_video `
  --no-compact-npz --r-max-display-m 600 `
  --electron-smooth-sigma 0.7 --field-smooth-sigma 0.3 --field-panel all `
  --crf 14 --preset slow --dpi 180 `
  --electron-log-limits=-12,2 --positive-ion-log-limits=-9,6.2 `
  --field-limits-kvpm=0,85 --field-fraction-limits=0.90,1.05 `
  --field-delta-percent-limits=-10,10
```

A later aesthetics round only reruns this step. The OLIVIA launcher for
future capture runs is `cluster/olivia/slurm_rrea_profiled_video_capture_v4.sbatch`
(v4 manifest, no remote render, raw frames archived -- never deleted).

**Cinematic re-render (2026-07-02, renderer commit `dd4767e`):** a second
product set in `rendered_video_cinematic/` rendered from the same raw
frames: three time-warped MP4s (`profiled_rrea_cinematic_r600_{absE,
Efraction,EdeltaPct}_24fps.mp4`, 1194 frames / 49.8 s each), dark style,
nonlinear playback (default `--warp-spec` "0:0.1,1:0.1,6:0.5,15:2,40:8,
100:15", slow motion through the pulse, accelerating through ion
relaxation) with data-space frame interpolation, on-screen playback-rate
readout, N(>=1 MeV) light-curve inset with time cursor, and data-driven
color limits (electron log10 3.5..9.5, ion log10 7..14 -- the baseline
-12..2 / -9..6.2 limits saturate both panels into flat blobs). Render took
17.5 min (3 parallel jobs) vs ~50 min for the baseline set with the old
renderer. Recipe:

```powershell
python scripts\render_rrea_profiled_video.py `
  runs_rrea\profiled_video_100us_olivia_E85_1463876\capture `
  --output-dir ...\rendered_video_cinematic `
  --no-compact-npz --r-max-display-m 600 `
  --electron-smooth-sigma 0.7 --field-smooth-sigma 0.3 --field-panel all `
  --crf 14 --preset slow --dpi 180 `
  --style dark --time-warp --warp-only --lightcurve-inset `
  --repair-static-field-spikes --jobs 3 `
  --electron-log-limits=3.5,9.5 --positive-ion-log-limits=7,14 `
  --field-limits-kvpm=0,85 --field-fraction-limits=0.90,1.05 `
  --field-delta-percent-limits=-10,10
```

Note (2026-07-02, later the same day): the renderer default layout is now
`--layout grid` -- one MP4 per segment with a 2x2 panel grid (electrons and
positive ions on top, |E| and field fraction on the bottom). All NEW
renders (normal and cinematic) use this. The products above predate that
default; reproducing them exactly requires `--layout row`.

**Known capture artifact (discovered 2026-07-02):** the |E| video array in
this capture contains 135-145 static cells (0.025%) with values up to
21,203 kV/m, present already at t = 0 (pre-physics) and at identical
locations in every frame. The locations sit exactly on internal
`amr.max_grid_size=64` box boundaries (video z-indices 64, 191-192,
255-256, 319, ...; r = 315-324 m, i.e. simulation r-cell 128), so this is a
frame-capture sampling bug (E gathered from unfilled ghost/edge values), not
physics: the spikes never move or grow, N(>= 1 MeV) decays normally, and the
16-core probe A capture (different box layout, mgs=128) is clean with
max |E| = 84.96 kV/m. Consequences: baseline absE videos show a static
dotted line of saturated specks near r = 320 m; fraction/delta panels are
essentially unaffected (spike/spike ~ 1). Render-time mitigation:
`--repair-static-field-spikes` (neighborhood-median repair of cells above
1.2x the 99th percentile of the t=0 frame). Proper fix (follow-up): add a
FillBoundary/ghost-fill before the video-grid E sampling in the RREA
capture path.

## Previous Local Attempt (historical)

The previous live run ended without completing (last step 10421 of 40000,
about 26 us of 100 us, process gone by 2026-07-01 ~22:18 local; no error in
its stdout tail — likely killed by system memory pressure while validation
runs were executing alongside it). Its physics predates the 2026-07 transport
fixes (`docs/PHYSICS_FIX_2026_07.md`), so its outputs are pipeline shakedown
material only. During the 2026-07-02 cleanup its bulky `rrea_diag/` and
`rrea_video/` trees and the preview `frame_cache/` were deleted; the
compact evidence (rrea_reduced.csv, command.json, stdout.txt, seed
schedule, video_render_map.json, rendered MP4s and light curves in the
`*_partial_preview/rendered_video_incremental/` directory) is preserved.

Any new profiled run must use the fixed build (`tmp/build_warpx_fix2026`) and
must first re-derive the E0 operating band: with physical transport, E0 = 90
kV/m is near/below the effective profiled threshold (the 1 us fixed-build
smoke shows the >= 1 MeV population decaying).

## Superseded Run (historical)

Former live run directory:

```text
runs_rrea/profiled_native_ion_drift_100us_video_local_E90_1e14_no_cloud_full_retry1
```

Purpose:

```text
Profiled atmosphere, E0 = 90 kV/m, native AMReX ion drift, no cloud-current closure,
10,000 seed macro-electrons, 1e14 represented real seed electrons, compact video diagnostics.
```

This run is a local stress/visualization run. It is not a final RREA
production claim. The no-cloud-closure setting is deliberate: it lets the run
show transport and space-charge/field diagnostics without applying the smooth
cloud-current closure.

Latest sampled state during the documentation cleanup:

```text
step: 10354 captured; WarpX log had advanced past step 10381
captured time: 25.885 us
latest captured N(E >= 1 MeV): 3.327573e16
latest captured max positive-ion density: 1.019042e13 m^-3
latest captured max |E|: 89.9669 kV/m
WarpX process RSS: about 2.1 GB
```

The run may have advanced beyond this snapshot. Check `stdout.txt`,
`rrea_video/video_frame_metadata.csv`, and the running process before using
these values in any report.

## Current Preview Products

Incremental preview directory:

```text
runs_rrea/profiled_native_ion_drift_100us_video_local_E90_1e14_no_cloud_full_retry1_partial_preview/rendered_video_incremental
```

The preview updater is:

```text
scripts/update_rrea_profiled_video_preview.py
```

It caches rendered PNG frames and overwrites the MP4 products in place, so
updating a partial video does not repeatedly regenerate old frames or create
new duplicate MP4s.

Current video products are expected to include:

```text
profiled_rrea_0_1us_24fps_symr600_absE_24fps.mp4
profiled_rrea_0_1us_24fps_symr600_Efraction_24fps.mp4
profiled_rrea_1_100us_24fps_symr600_absE_24fps.mp4
profiled_rrea_1_100us_24fps_symr600_Efraction_24fps.mp4
```

Current light-curve products include:

```text
energetic_electron_upper_rrea_lightcurve.csv
energetic_electron_upper_layer_only_linear.png
energetic_electron_upper_rrea_lightcurve_linear_simple.png
energetic_electron_upper_rrea_lightcurve_summary.json
```

The upper-layer light curve is an occupancy proxy for energetic electrons in
the top part of the above-threshold region. It is not yet an exact
plane-crossing flux diagnostic.

## Render Settings

The most useful current field-fraction preview uses:

```text
mirrored display radius: -600 m to +600 m
positive ion log10 color range: 0..20 for diagnostic readability
field fraction range: typically 0.96..1.04 unless intentionally changed
```

If the positive-ion panel saturates, rerender from the cached frames with an
explicit `--positive-ion-log-limits` value rather than rerunning WarpX.

## Cleanup Performed

Large stale local calibration/screening run directories and old raw video frame
files were removed. Compact summaries and provenance from removed runs were
preserved under:

```text
runs_rrea/_cleanup_preserved_summaries_20260701
```

Do not delete the live run or its current incremental preview directory while
the run is still being monitored.

## Next Diagnostic Improvements

- Add a native altitude-plane crossing diagnostic if an exact energetic
  electron flux through the upper above-threshold boundary is needed.
- Keep compact frame/video outputs and avoid full per-step `rrea_diag`
  directories for long local video runs.
- Use OLIVIA only when explicitly requested or when local resources become
  uncomfortable.
