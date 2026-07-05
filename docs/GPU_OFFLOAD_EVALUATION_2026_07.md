# GPU Offload Evaluation (2026-07): Not Worth It for This Code

Question evaluated: would offloading local RREA/WarpX RREA runs to the
local NVIDIA RTX 4060 Ti speed things up, or is it too much code rewrite /
bloat? **Verdict: not worth it.** Four independent blockers, each fatal on
its own at the current problem scale.

## 1. The custom physics code is CPU-shaped (rewrite would be large)

WarpX/AMReX themselves support CUDA, but everything custom in this project
does not:

- `RreaParticleInteraction.cpp` (~3,000 lines, the entire Monte-Carlo
  interaction engine) iterates particles with serial host loops
  (`for (long ip = 0; ip < np; ++ip)` inside `WarpXParIter` tiles) and
  accumulates secondaries into `std::vector` spawn buffers. There are zero
  `amrex::ParallelFor` device kernels in it.
- The interaction tables (`RreaInteractionTables.H`) are host-only
  structures: `std::string` metadata, `std::map` lookups, `amrex::Vector`
  grids with host-side log-log interpolation and binary search.
- Only ~11 `ParallelFor` sites exist, all in mesh-side code
  (`ConductivityPoissonSolver`, `LowEnergyFluidState`) — the part that is
  NOT the bottleneck.

A CUDA port therefore means rewriting all particle-physics loops as device
kernels, flattening every table into device-resident arrays (no strings, no
maps), making the spawn path device-safe (atomic counters + two-pass fill),
and then revalidating the full physics suite (T1–T5 guard rails plus the
GEANT4-anchored scattering harness) on the new backend. That is weeks of
work and a permanent second code path to keep correct — exactly the
"bloating" concern. One mitigating fact: the RNG is already a stateless
counter-based keyed scheme (`RreaRng`), which is GPU-friendly in
principle — but that is the only piece that ports cheaply.

## 2. Consumer GPUs are crippled at double precision

The RTX 4060 Ti executes FP64 at 1/64 of FP32 rate: ~22 TFLOPS FP32 but
only ~0.34 TFLOPS FP64 — roughly the same order as the existing 8-core CPU.
This code needs doubles: the energy-conservation ledger is checked at the
1e-10 level and results are SHA-pinned/deterministic. Dropping to single
precision to unlock the GPU's throughput would invalidate the validation
discipline. So even a perfect port would win little.

## 3. The problem is too small for a GPU

Current runs are 240×1000 cells (~240k) with 10–20k macroparticles.
MC-PIC codes start benefiting from GPUs at millions of particles; at this
size, kernel-launch latency and host-device synchronization per step would
plausibly make the GPU *slower* than 8 CPU cores. The measured scaling
bottleneck (OLIVIA study, `OLIVIA_CPU_SCALING_2026_07.md`) is MLMG
communication/latency at small per-box sizes — a latency problem a GPU
makes worse, not better.

## 4. Windows toolchain mismatch

Local builds use the Strawberry GCC toolchain; `nvcc` on Windows requires
MSVC as host compiler, and WarpX/AMReX GPU builds are Linux-first. The
realistic route would be a new WSL2 + CUDA build environment — additional
setup and maintenance for a port that (per 1–3) does not pay.

## When a GPU *would* make sense

- Millions of macroparticles (e.g. a future feedback-heavy E0 rescan with
  much weaker thinning), AND
- a datacenter GPU with real FP64 (A100/H100 class, 1:2 rate), AND
- the interaction engine rewritten with device kernels.

Note the OLIVIA allocation currently has 0 GPU hours, so even then new
quota would be needed.

## Recommendation

Keep local runs on 8 CPU cores; use OLIVIA CPU nodes at the measured
32-core sweet spot for heavy runs. Revisit only if problem sizes grow by
~100× in particle count.
