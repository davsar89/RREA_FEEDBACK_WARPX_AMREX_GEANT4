# OLIVIA Single-Node MPI/Thread Scaling (2026-07-04)

Two questions answered on a single OLIVIA node with the current code:
1. How does the code scale with **OpenMP threads alone** (1 MPI rank ×
   N threads, N = 4…32) — can plain threads replace in-node MPI ranks?
2. Across the full **rank × thread layout matrix** (e.g. 64×1, 32×2, 16×4,
   8×8, 4×16, 2×32 at 64 cores; 128×1…16×8 at 128 cores), which in-node
   layout is best for production?

**Combined verdict: use 32 MPI ranks × 1 thread (`amr.max_grid_size=64`,
32 cores).** MPI ranks are the only axis that matters; OpenMP threads add
nothing measurable at any rank count, and the whole ≥16-rank plateau sits
within ~8% of the absolute best — so more than 32 cores buys nothing at
this problem size. Pure OpenMP does not scale at all: 4→10 threads gains
only ~8%, beyond 10 threads runs get *slower* (32 threads is 26% slower
than 4), and in-node MPI on the same core count is ~3.5× faster.

## Why OpenMP does NOT scale here (root cause, verified in source)

**The RREA interaction engine is single-threaded within each MPI rank.**
`native_amrex_rrea/warpx_overlay/Source/Rrea/RreaParticleInteraction.cpp`
and everything under `native_amrex_rrea/src/` contain **no `#pragma omp`
and no `amrex::ParallelFor`** — the per-particle Monte-Carlo physics loop
(Møller/brems/photon/positron transport), which dominates the step during
the avalanche, executes on ONE thread per rank no matter how many
`OMP_NUM_THREADS` are given. OpenMP threads only accelerate the stock
WarpX shares of the step (particle pusher, current deposition, MLMG
smoother loops), a minor fraction of the total here. MPI ranks, by
contrast, split the particle population by domain, so the interaction loop
itself is parallelized — which is why rank decomposition scales and
threads do not. On top of that, above ~10 threads the thread-team overhead
on the small 240k-cell mesh loops outweighs their gain, so wide-thread
runs get *slower*. Making OpenMP useful would require threading the
interaction loop itself (Practical guidance, item 4).

## Setup

- Build: `warpx-26.06-rz-mpi` from the renamed source (main commit
  `0f7c6f9`, table sha `d172f3ed…`), built by Slurm job 1481069.
- Physics/problem: production video configuration, new physics stack —
  profiled atmosphere, `E0_peak = 90 kV/m`, 240×1000 RZ cells, dt = 2.5 ns,
  10 000 seed macros, native ion drift, cloud closure off.
- Probe: `stop_time = 10 µs` (4000 steps) — covers growth, the ≈4.5 µs
  load peak, and the post-quench tail (quenched by ≈7 µs).
- Launcher: `cluster/olivia/slurm_rrea_profiled_video_capture_v4.sbatch`
  with env overrides; one node per job. `OMP_NUM_THREADS` exported at
  submit (nothing else sets it) and verified per job from the AMReX
  startup line `OMP initialized with N OMP threads`.
- Pure-OMP jobs keep the default `amr.max_grid_size=128`; the 16×2
  reference uses 64 (production setting).
- Metric: mean WarpX "This step" wall time over three windows — growth
  (steps 1–500), peak load (1600–2000), quenched tail (3500–4000) — plus
  the sum over all 4000 steps. Timing source: each run's
  `capture/stdout.txt`.

## Results

| Slurm job | layout | cores | s/step growth | s/step peak | s/step tail | Σ step time | vs 1×4 |
|---|---|---|---|---|---|---|---|
| 1481074 | 1 × 4 | 4 | 0.0910 | 0.1115 | 0.0830 | 382.8 s | 1.00× |
| 1481075 | 1 × 8 | 8 | 0.0844 | 0.1080 | 0.0758 | 360.4 s | 1.06× |
| 1481076 | 1 × 10 | 10 | 0.0860 | 0.1046 | 0.0749 | 351.8 s | **1.09×** |
| 1481077 | 1 × 14 | 14 | 0.0981 | 0.1219 | 0.0816 | 413.4 s | 0.93× |
| 1481078 | 1 × 16 | 16 | 0.0926 | 0.1086 | 0.0761 | 381.7 s | 1.00× |
| 1481079 | 1 × 20 | 20 | 0.0894 | 0.1135 | 0.0792 | 380.2 s | 1.01× |
| 1481080 | 1 × 26 | 26 | 0.0984 | 0.1199 | 0.0862 | 405.5 s | 0.94× |
| 1481081 | 1 × 32 | 32 | 0.1106 | 0.1376 | 0.0993 | 482.2 s | 0.79× |
| 1481082 | **16 × 2 (ref)** | 32 | **0.0269** | **0.0416** | **0.0166** | **110.3 s** | **3.47×** |

Cross-checks: all eight pure-OMP probes produced *identical* trajectories
(N≥1 MeV = 3.668e13 / 1.1638e14 / 3.87e12 at steps 500 / 1800 / 2800 —
single rank ⇒ same RNG stream; only the deep-quenched macroparticle-noise
tail at step 4000 varies by <15%). The 16×2 reference differs only within
Monte-Carlo spread (different rank-wise RNG streams: 3.55e13 / 1.1233e14 at
steps 500 / 1800, ≈3% lower). All nine jobs COMPLETED cleanly; the whole
matrix cost < 15 core-hours.

## Layout matrix (follow-up, jobs 1481103–1481115)

Same probe, full in-node rank × thread matrix. Σ step time over the 4000
steps (lower is better); `mgs` = `amr.max_grid_size` (chosen per rank
count: ≤8 ranks → default 128, 16–32 → 64, ≥64 → 32).

**Fixed 64 cores — how to split them:**

| Slurm job | layout | mgs | s/step peak | Σ step time |
|---|---|---|---|---|
| 1481103 | 64 × 1 | 32 | 0.0405 | 101.7 s |
| 1481104 | **32 × 2** | 64 | 0.0371 | **93.3 s** |
| 1481105 | 16 × 4 | 64 | 0.0377 | 97.5 s |
| 1481106 | 8 × 8 | 128 | 0.0525 | 145.7 s |
| 1481107 | 4 × 16 | 128 | 0.0829 | 247.6 s |
| 1481108 | 2 × 32 | 128 | 0.0936 | 296.9 s |

**Full node, 128 cores:**

| Slurm job | layout | mgs | s/step peak | Σ step time |
|---|---|---|---|---|
| 1481109 | 128 × 1 | 32 | 0.0372 | 104.6 s |
| 1481110 | 64 × 2 | 32 | 0.0358 | 90.2 s |
| 1481111 | 32 × 4 | 64 | 0.0356 | 91.2 s |
| 1481112 | 16 × 8 | 64 | 0.0371 | 96.6 s |

**Low end (pure ranks):**

| Slurm job | layout | cores | mgs | s/step peak | Σ step time |
|---|---|---|---|---|---|
| 1481113 | 8 × 2 | 16 | 128 | 0.0455 | 125.4 s |
| 1481114 | **16 × 1** | 16 | 64 | 0.0383 | **97.4 s** |
| 1481115 | **32 × 1** | 32 | 64 | 0.0374 | **91.7 s** |

Physics cross-check: N(≥1 MeV) at step 1800 is 1.089–1.145e14 across all
13 runs — Monte-Carlo spread over rank-wise RNG streams, as expected. All
COMPLETED; the matrix cost ≈ 35 core-hours.

Reading the matrix:
- **A broad plateau:** everything with ≥16 ranks lands at 90–105 s — the
  span from 16 cores (16×1, 97.4 s) to 128 cores (64×2, 90.2 s) is only
  8%. The problem is too small to feed more than ~32 ranks (240k cells,
  ~10⁴ macroparticles).
- **Threads per rank change nothing** on the plateau (16×1 ≈ 16×4 ≈ 16×8;
  32×1 ≈ 32×2 ≈ 32×4) — consistent with the single-threaded interaction
  loop. Rank-starved wide-thread layouts (8×8, 4×16, 2×32) degrade sharply
  toward the pure-OMP limit above.
- **Run-to-run variance caveat:** yesterday's 16×2 reference measured
  110.3 s where today's 16-rank runs give ~97 s — ~10–15% node-to-node
  variance. Differences inside the plateau are not meaningful; the 1.6–3.3×
  degradations of the wide-thread layouts are.

## Practical guidance

1. **Production single-node layout: 32 ranks × 1 thread,
   `amr.max_grid_size=64`, 32 cores** (`sbatch --ntasks=32
   --cpus-per-task=1` + `PROFILED_VIDEO_MAX_GRID_SIZE=64`). It sits at the
   plateau optimum; 64–128 cores add ≤3% wall time for 2–4× the core-hours.
   16×1 at just 16 cores is only ~6% slower — the cheapest sensible option
   for sweeps. In-node MPI ranks are *not* "MPI splitting" across nodes —
   everything stays on one node; ranks are simply how the particle work is
   spread over the cores.
2. **Do not run wide pure-OMP or rank-starved jobs** (≤8 ranks with many
   threads). Anything past ~10 threads per rank wastes the cores entirely.
3. **Ensemble parallelism stays the way to use a big node:** four
   independent 32-core runs (different E0/seeds) beat one 128-core run by
   ~4× throughput.
4. **If pure shared-memory single-process runs ever become a requirement**
   (e.g. for a tool that cannot use srun), the enabling change is threading
   the RREA interaction loop (OpenMP over particle chunks with per-thread
   RNG bookkeeping — the counter-based RNG makes streams reproducible
   regardless of the executing thread). Until that exists, 1 rank × 8–10
   threads is the ceiling.

## Reproduction

```bash
# on OLIVIA, from repo_amrex_latest:
for N in 4 8 10 14 16 20 26 32; do
  OMP_NUM_THREADS=$N PROFILED_VIDEO_E0_KV_PER_M=90 PROFILED_VIDEO_STOP_TIME_S=1e-5 \
  PROFILED_VIDEO_EARLY_FRAMES=8 PROFILED_VIDEO_LATE_FRAMES=8 PROFILED_VIDEO_DIAG_INTERVAL=20 \
  sbatch --ntasks=1 --cpus-per-task=$N --time=02:00:00 --parsable \
    cluster/olivia/slurm_rrea_profiled_video_capture_v4.sbatch
done
# reference:
OMP_NUM_THREADS=2 PROFILED_VIDEO_MAX_GRID_SIZE=64 <same env> \
  sbatch --ntasks=16 --cpus-per-task=2 --time=01:00:00 --parsable <same sbatch>
# timings: grep -o 'This step = [0-9.e+-]*' runs/profiled_video_v4_<jobid>/capture/stdout.txt
```

Raw per-step timing extracts are archived on OLIVIA under
`evidence/omp_thread_scaling_2026_07/` (the probe run directories
themselves were deleted per the compact-evidence policy). Companion study:
`docs/OLIVIA_CPU_SCALING_2026_07.md` (MPI-rank scaling, knee at 32 cores).
