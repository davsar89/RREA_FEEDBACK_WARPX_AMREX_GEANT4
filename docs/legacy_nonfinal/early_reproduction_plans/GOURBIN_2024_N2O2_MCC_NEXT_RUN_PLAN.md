# Gourbin 2024 N2/O2 MCC Next Run Plan

Date: 2026-06-21

Local workspace: `F:\WarpX`

OLIVIA working root: `/cluster/projects/nn9526k/dsarria/warpx_rrea_smoke`

## Current State

- The unified WarpX/PIC runner has a native `--air-model n2_o2_mcc` path.
- N2/O2 MCC tables are available under `data/gourbin_2024/hybrid_n2_o2_cross_sections/warpx_tables/`.
- A prior OLIVIA smoke proved native electrons, N2+ ions, O2+ ions, openPMD readback, and timestep override plumbing.
- That smoke emitted only one schedule seed row, so it is not a physics reproduction.

## Resource Policy

- Do not run expensive WarpX simulations locally.
- Use OLIVIA Slurm for every simulation or smoke that may consume meaningful CPU/RAM.
- Use the OLIVIA login node only for light inspection, `sbatch`, `squeue`, `sacct`, and file movement.
- Keep first-pass Slurm jobs serial, RAM-light, and capped at short walltime.

## Immediate Ladder

1. Run a standalone N2/O2 MCC timestep scan:
   - `1.0e-14 s`
   - `5.0e-15 s`
   - `2.0e-15 s`
   - `1.0e-15 s`
   - `5.0e-16 s`
2. Collect each job's state, MaxRSS, validation status, ion production, openPMD backend, and MCC timestep warnings.
3. Choose the largest timestep that removes or acceptably reduces the MCC warning.
4. Estimate schedule-faithful seed-row cost for 10, 50, and 100 emitted schedule rows.
5. Run a controlled diagnostic prefill pilot only if timestep behavior is understood.
6. Run a schedule-faithful high-rate pilot only if the diagnostic prefill is coherent and affordable.

## Stop/Go Rules

- Stop before a physics pilot if all timestep scans fail or show severe unresolved MCC timestep warnings.
- Stop if MaxRSS exceeds the planned Slurm memory budget.
- Stop if native electron, N2+, or O2+ readback fails.
- Stop if particle weights or density arrays become non-finite.
- Do not run the nine-rate scan until one high-rate and one low-rate pilot are coherent.

## Required Pilot Diagnostics

- Electron weighted population vs time.
- Electron macro-particle count vs time.
- Low-, middle-, and high-energy electron populations.
- N2+, O2+, and total positive-ion weights.
- Low-energy electron density, positive-ion density, conductivity, and field fraction.
- 3x3 electron-density snapshots.
- 3x3 ion-density snapshots.
- 3x3 field-fraction snapshots.
- Conductivity vs time.

## Interpretation Rule

Diagnostic prefill runs are mechanism tests only. They must be labeled
`controlled_diagnostic_prefill_not_schedule_faithful` and cannot be cited as the
final Gourbin reproduction. The first schedule-faithful high-rate run is the
first real reproduction attempt.
