# Active Documentation Index

This directory contains active run guides, current status notes, scientific
reports, and historical evidence for the RREA/WarpX/AMReX RREA project.

The current code path is the full-transport C++ WarpX/AMReX model with profiled
altitude-dependent electric field and density.

## Start Here

- `../README.md`: project overview, current model, and repository layout.
- `PHYSICS_FIX_2026_07.md`: the 2026-07 transport fixes (double-counted field
  work, memoryless screening, slab Poisson metric, Wentzel tail, retired
  80/0.15/0.5 scales), their evidence, and the validation suite.  All
  pre-fix profiled results are superseded shakedowns.
- `SCATTERING_REVIEW_2026_07.md`: the 2026-07 electron/positron scattering
  review (Moller/Bhabha/brems/elastic/annihilation) with the permanent
  GEANT4-anchored validation harness, the fixed defects (full Bhabha DCS with
  T_max = K, brems discretization + Tsai angle, soft radiative drag, Heitler
  annihilation sampler, Highland log argument, Moller CDF density), and the
  2026-07-02 SHA repin cascade (current table-manifest SHA lives there).
- `RREA_RERUN_GUIDE.md`: reproducible local and OLIVIA command guide.
- `OLIVIA_CPU_SCALING_2026_07.md`: measured CPU-core scaling of the profiled
  video run on OLIVIA (knee at 32 cores; >32 not worth it at this problem
  size) and the production-run cost forecast.
- `OLIVIA_MPI_THREAD_SCALING_2026_07.md`: single-node MPI-rank x OMP-thread
  scaling matrix. OpenMP does NOT scale (the RREA interaction loop has no
  OpenMP — single-threaded per rank); production layout is 32 ranks x 1
  thread, mgs=64, 32 cores.
- `GPU_OFFLOAD_EVALUATION_2026_07.md`: why local GPU (RTX 4060 Ti) offload
  is not worth it for this code (CPU-shaped interaction engine, FP64
  throughput, problem size, Windows toolchain).
- `CURRENT_PROFILED_RUN_STATUS.md`: latest local profiled-run/video status and
  cleanup notes.
- `NON_MOLLER_IMPLEMENTATION_STATUS.md`: current transport/table
  implementation status.
- `RREA_RUN_MODE_SWITCHING.md`: notes for switching between constant-field
  and profiled-atmosphere workflows.

## Current Physics Inputs

- `../rrea_transport_tables/manifest.json`: the current full-transport
  interaction-table manifest (the single supported physics).
- `../EFIELD_profile/`: profiled electric-field and density inputs.

## Reports And Evidence

- `RREA_FINAL_WARPX_PIC_IMPLEMENTATION_REPORT.tex`: a human-readable RREA
  comparison report. Regenerate before treating it as a final statement for
  the latest profiled run.
- `RREA_PROFILED_FIELD_E0_CALIBRATION_RESULT.md`: profiled E0 calibration
  evidence from earlier sweeps.
- `RREA_PROFILED_FIELD_QUENCH_RESULT.md`: profiled quench-search evidence
  from earlier runs.
- `RREA_PROFILED_DIRECTION_AUDIT_RESULT.md`: direction and radial-motion
  audit evidence.
- `RREA_PROFILED_MULTIPLICATION_ANOMALY_FIX.md`: record of the profiled
  multiplication diagnostic/fix sequence.

## Historical Evidence

These documents are useful for audit but are not the active final model:

- `RREA_LOCAL_FIELD_QUENCH_VALIDATION_RESULT.md`
- `MILESTONE_B_OLIVIA_SMOKE_RESULT.md`
- `MILESTONE_C_LOCAL_VALIDATION_RESULT.md`
- `MILESTONE_C_OLIVIA_VALIDATION_RESULT.md`

## Disk Hygiene

Large local run directories live under `../runs_rrea/` and are not
active documentation. Keep compact evidence such as summary JSON/CSV, command
JSON, plots, videos, and logs. Remove raw frame binaries, generated
line-numbered bundles, patch bundles, and full per-step mesh directories when
they are no longer needed.
