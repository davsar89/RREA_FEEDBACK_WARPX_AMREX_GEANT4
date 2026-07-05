# OLIVIA CPU-Core Scaling Study — RREA Profiled Video Run (2026-07-02)

Question answered: for the schema-4 fixed-physics profiled RREA run
(0–100 µs video configuration), is it worth using more than the historical
16 cores on OLIVIA — 32, 64, 128?

**Verdict: the knee is at 32 cores.** 16→32 gives 1.44× (72% efficiency);
64 gives nothing over 32; 128 reaches only 1.69× over 16 (21% efficiency)
for 8× the core-hours. The production 0–100 µs run uses 16 MPI ranks × 2
OpenMP threads = 32 cores with `amr.max_grid_size=64`.

## Setup

- Build: `warpx-26.06-rz-mpi` (MPI + OpenMP RZ), source commit `504406f`
  (2026-07 transport + scattering fixes, v4 full-transport tables, all
  calibration scales = 1.0), built by Slurm job 1463724.
- Physics/problem: the exact production video configuration —
  profiled atmosphere (domain base z=0 at 9 km MSL, grid spans 9–16 km),
  `E0_peak = 85 kV/m` with the profile peak at ~12 km MSL, 240×1000 RZ
  cells (r 0–600 m × z 7000 m), dt = 2.5 ns, 10 000 seed macros = 1e14
  real electrons,
  native ion drift, cloud closure off, video diagnostic 600×1000 @ few
  frames (probe mode), v4 manifest `29efeedc…`.
- Probe length: `stop_time = 5 µs` (2000 steps) — reaches the
  particle-loaded regime (the ≥1 MeV population peaks at ≈3.75 µs at this
  E0, so the last 500 steps carry a realistic kinetic load).
- Launcher: `cluster/olivia/slurm_rrea_profiled_video_capture_v4.sbatch`
  with env overrides; one node per job (single-node MPI+OMP).
- Metric: mean WarpX "This step" wall time over the FIRST 500 and LAST 500
  steps of each probe, plus total Evolve time. Timing source: each run's
  `capture/stdout.txt` (staged under
  `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/profiled_video_v4_<jobid>/`).

## Results

| Slurm job | ranks × threads | cores | `amr.max_grid_size` | s/step (first 500) | s/step (last 500) | Evolve total | speedup (last500, vs 16c) | parallel efficiency | MaxRSS |
|---|---|---|---|---|---|---|---|---|---|
| 1463791 | 8 × 2 | 16 | 128 (default) | 0.0476 | 0.0910 | 143.3 s | 1.00× | 100% | 0.75 GB |
| 1463792 | 16 × 2 | 32 | 64 | 0.0324 | 0.0630 | 102.1 s | **1.44×** | **72%** | 0.50 GB |
| 1463793 | 32 × 2 | 64 | 32 | 0.0354 | 0.0647 | 106.0 s | 1.41× | 35% | 0.44 GB |
| 1463794 | 64 × 2 | 128 | 32 | 0.0316 | 0.0539 | 89.9 s | 1.69× | 21% | 0.39 GB |

(MaxRSS is per-task peak from `sacct`; memory is a non-issue at every
configuration.)

Cross-checks: all four probes produced physically identical trajectories
(N≥1 MeV = 8.4e13 / 1.6e14 / 2.3e14 / 1.3e14 at 1.25 / 2.5 / 3.75 / 5 µs,
within Monte-Carlo spread across independent RNG streams), all wrote the
video frame stream and archives, and all COMPLETED cleanly.

## Why it saturates

1. **The mesh problem is small.** 240×1000 = 240k cells. The implicit
   conductivity-Poisson solve (AMReX MLMG, called every step through the
   RREA `BeforeFieldSolve` hook) plus the fluid updates are
   communication-bound once per-rank boxes shrink: at 64 ranks with
   `max_grid_size=32` each rank owns ~3.7k cells, and multigrid coarse
   levels serialize. This is the dominant non-scalable term.
2. **The kinetic particle load at E0 = 85 kV/m is modest.** ~10–20k macro
   particles (seeds + knock-on secondaries; the population peaks near
   3.75 µs and relaxes). Particle transport scales well but is too small a
   share of the step to pull the total.
3. **Box-count ceiling.** With the AMReX default `max_grid_size=128`, the
   domain splits into only ~16 boxes, so runs beyond 16 ranks REQUIRE
   lowering `max_grid_size` (the sbatch exposes
   `PROFILED_VIDEO_MAX_GRID_SIZE`). That fixes availability of work but
   adds ghost-exchange overhead — visible as 64 cores ≈ 32 cores.
4. Load-balancing (`algo.load_balance_intervals`) was NOT the limiter and
   was not pursued: 64c vs 32c shows the ceiling is solver/communication,
   not particle imbalance, at this particle count.

## Cost perspective

For the 40 000-step production run (0–100 µs), extrapolating the last-500
step time (upper bound — the load DECREASES after the avalanche pulse
relaxes):

| cores | forecast wall time | forecast core-hours |
|---|---|---|
| 16 | ≈ 1.0 h | ≈ 16 |
| **32** | **≈ 0.7 h** | **≈ 22** |
| 64 | ≈ 0.7 h | ≈ 46 |
| 128 | ≈ 0.6 h | ≈ 77 |

At this problem size the whole run is cheap either way; 32 cores is the
best wall-time-per-core-hour point. (The historical local 8-thread attempt
took ~27 h to reach only 26 µs — but that was the PRE-FIX physics at
E0 = 90 with runaway energy growth and a heavily loaded desktop, not a
comparable configuration.)

## When more cores WOULD pay off

- Finer meshes / larger domains (the MLMG share grows but so does per-rank
  work; the knee moves right roughly with cell count).
- Much larger macro-particle counts (e.g. E0 well above threshold with
  sustained multiplication, or 10× seed macros): particle work scales
  nearly linearly, so re-probe before assuming 32 is still the knee.
- Ensemble parallelism is free: independent E0/seed variations scale
  perfectly as separate 32-core jobs — prefer that over wider single jobs.

## Reproduction

```bash
# on OLIVIA, from repo_amrex_latest (after the build smoke):
PROFILED_VIDEO_STOP_TIME_S=5e-6 PROFILED_VIDEO_EARLY_FRAMES=8 \
PROFILED_VIDEO_LATE_FRAMES=8 PROFILED_VIDEO_DIAG_INTERVAL=20 \
PROFILED_VIDEO_E0_KV_PER_M=85 [PROFILED_VIDEO_MAX_GRID_SIZE=64|32] \
sbatch --ntasks=<ranks> --cpus-per-task=2 --time=02:00:00 --parsable \
  cluster/olivia/slurm_rrea_profiled_video_capture_v4.sbatch
# step timings:
grep -o 'This step = [0-9.]*' runs/profiled_video_v4_<jobid>/capture/stdout.txt
```

Related notes:

- E0 = 80 kV/m was also probed (job 1463795) and REFUSED by the driver:
  "E0=80 kV/m has no above-threshold region" — at 80 kV/m the profiled
  field never crosses the RREA threshold anywhere along the profile, so
  85 kV/m is the lowest usable operating point on this profile.
- The production run derived from this study is Slurm job 1463876
  (16×2 = 32 cores, `max_grid_size=64`, checkpoints every 4000 steps);
  see `docs/CURRENT_PROFILED_RUN_STATUS.md`.
