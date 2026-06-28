# Milestone C OLIVIA Validation Result

Status: passed for OLIVIA Milestone C smoke.
Milestone C smoke status: passed.
Final status: blocked pending production-table review, two-rate pilot, and final validator.

This ledger records the Slurm-only OLIVIA validation of the Milestone C
transport scaffold. It is not a two-rate pilot, not a nine-case paper run, and
not final Gourbin production.

## Source And Quota

- OLIVIA-tested source commit: `870feca`.
- Evidence artifact status: committed as the Milestone C OLIVIA smoke evidence
  artifact; exact artifact commit is identified by the
  `gourbin-warpx-milestone-c-olivia-smoke-2026-06-23` Git tag rather than
  embedded self-referentially in this file.
- Remote source marker:
  `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/repo_amrex_latest/CODEX_SOURCE_COMMIT`
  contained `870feca`.
- Remote project root:
  `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke`.
- Quota snapshot before submissions, 2026-06-23 19:29:17 CEST:
  `Available 46083.91` billing hours, `Running 1825.24`,
  `Pending 5280.00`, `Used 146810.84`, GPU hours `0.00`.
- Cost snapshot artifact:
  `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/evidence/olivia_cost_snapshot_mpi_debug_72e22aa.txt`.

## Build-Smoke

- Slurm job ID: `1355837`.
- State: `COMPLETED`, elapsed `00:06:18`, exit code `0:0`.
- Allocated CPUs: `16`; requested memory: `64G`; batch MaxRSS:
  `12523776K`.
- Installed executable:
  `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/opt_26_06/warpx-26.06-rz-mpi/bin/warpx.rz`.
- Required Gourbin-enabled smoke line present:
  `Gourbin smoke checks passed`.
- Build log:
  `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/warpx_amrex_build_1355837.out`.

## MPI Replacement Debug Matrix

The MPI replacement hang was isolated to reduced diagnostics. The failing path
entered `WriteDiagnostics.enter` on both ranks and did not reach
`WriteDiagnostics.done`; the cause was IO-rank-only calls to collective
`MultiFab::sum/max/min` reductions in `AppendReducedDiagnostics`.

Passing debug jobs after the diagnostics fix:

- Two-rank diagnostics-on reproducer: job `1355883`, `COMPLETED`,
  elapsed `00:00:04`, exit code `0:0`.
- Four-rank replacement debug: job `1355893`, `COMPLETED`,
  elapsed `00:00:04`, exit code `0:0`.
- Four-rank debug reduced CSV:
  `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/gourbin_mpi_replacement_debug_1355893/gourbin_reduced.csv`.

Superseded isolation jobs:

- `1355794`: two-rank base replacement path with transport, diagnostics, and
  checkpoint disabled; passed.
- `1355819`: transport enabled with Poisson skipped and diagnostics disabled;
  passed.
- `1355821`: Poisson solve with field copyback disabled and diagnostics
  disabled; passed.
- `1355822`: transport plus solve with diagnostics disabled; passed.
- `1355823`: diagnostics-enabled two-rank reproducer before the fix; cancelled
  after traces showed the diagnostic hang.

## Official Milestone C Smoke

- Slurm job ID: `1355898`.
- State: `COMPLETED`, elapsed `00:00:13`, exit code `0:0`.
- Allocated CPUs: `8`; requested memory: `16G`; batch MaxRSS: `258792K`.
- Accounting summary: consumed `0.0` billing hours and `0.0` GPU hours.
- Summary JSON:
  `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/runs/milestone_c_transport_smoke_1355898/milestone_c_transport_smoke_summary.json`.
- Slurm stdout:
  `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/gourbin_c_transport_1355898.out`.
- Slurm stderr:
  `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke/logs/gourbin_c_transport_1355898.err`.

Official summary checks:

- `status`: `passed`.
- Modes present: `above_cutoff`, `below_cutoff`, `bremsstrahlung`,
  `photon_interaction`.
- Each mode reported `poisson_replaced_count = 2`.
- Table manifest SHA256:
  `84035ba2d0d3c3f3041897fa93916a72bd8c69630dd8f1b2e1887fb49a48cd5a`.
- Above-cutoff mode created kinetic secondary electrons.
- Below-cutoff mode deposited low-energy electron and positive-ion mesh source.
- Bremsstrahlung mode created photons.
- Photon-interaction mode recorded photon interactions and mesh source.

## Final Gate

Milestone C transport smoke is passed, but final Gourbin production remains
blocked. Do not run the two-rate pilot, nine paper cases, or final Slurm array
from this evidence alone.

Required future gates before `amrex_final_physics_ready=true`:

- Production-table review.
- Two-rate final-candidate pilot.
- Strict final validator update and pass.
- Explicit user approval for final production.
