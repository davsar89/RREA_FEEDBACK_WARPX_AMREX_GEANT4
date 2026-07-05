# RREA Self-Quenching With C++ WarpX/AMReX

This repository investigates relativistic runaway electron avalanches (RREAs)
with a source-built C++ WarpX/AMReX PIC model. The main scientific question is:

> Do avalanche-produced low-energy electrons and ions make enough conductivity
> to reduce the local thundercloud electric field and slow or quench the
> avalanche?

The comparison target is the reference paper (2024), *On the Self-Quenching of
Relativistic Runaway Electron Avalanches Producing...* The current active path
is the full-transport profiled-atmosphere model.

## Current Project State

Current active interaction tables (the single supported physics):

```text
rrea_transport_tables/manifest.json
```

The current model enables electron, photon, and positron transport by
default. As of the 2026-07 transport fixes, all three runtime transport scales
are at their physical defaults:

```text
hard_moller_mfp_scale = 1.0
electron_collision_loss_scale = 1.0
electron_scattering_theta_scale = 1.0
```

The former calibrated values (80.0 / 0.15 / 0.5) were compensation for four
transport defects (double-counted field work, a memoryless conductivity field
update, a slab-instead-of-cylindrical Poisson solve, and a mis-normalized
Wentzel large-angle tail) and are now rejected by the table loader. With the
defects fixed and no tuning, the constant-field avalanche multiplication
matches the Coleman-Dwyer analytic estimate within 9% across E0 = 100-150
kV/m at 0.25 STP. See `docs/PHYSICS_FIX_2026_07.md` for the defect evidence,
fixes, and validation suite.

The 2026-07 scattering review then validated every discrete electron/positron
channel (Moller, Bhabha, bremsstrahlung, elastic/Highland, annihilation)
against GEANT4 10.7.4 and analytic references, fixing seven further defects
(full Bhabha DCS with T_max = K, brems rate discretization and Tsai angular
sampler, missing soft radiative drag, Heitler annihilation spectrum, Highland
log argument, Moller CDF resolution) and adding a permanent local
GEANT4-anchored validation harness. See `docs/SCATTERING_REVIEW_2026_07.md`.

## What The Code Does

In beginner terms, the simulation has two coupled parts:

1. WarpX moves energetic electrons, photons, and positrons through the electric
   field.
2. RREA/AMReX mesh fields store the low-energy electrons, positive ions,
   negative ions, conductivity, charge, and field response created by the
   avalanche.

The main data flow is:

```text
native WarpX electrons / photons / positrons
        -> C++ Monte Carlo transport
        -> AMReX low-energy electron and ion source fields
        -> low-energy mesh-fluid densities
        -> conductivity sigma
        -> implicit conductivity-Poisson field update
        -> optional smooth cloud-current closure
        -> updated field for the next WarpX particle push
```

The current long-time profiled-video path also supports native AMReX ion drift.
That means a single WarpX/AMReX run can keep evolving positive and negative ion
mesh fields out to late times, instead of relying on a separate Python
post-avalanche continuation.

## Profiled-Atmosphere Runs

The current profiled-atmosphere setup maps the simulation vertical coordinate to
altitude:

```text
altitude_m = 9000 + z_m
```

The profiled runs use:

```text
altitude domain: 9 km to 16 km MSL
electric field: scaled altitude profile from EFIELD_profile/
density: altitude-dependent density ratio from the profile data
injection: upward 1 MeV electron seeds near the lower edge of the above-threshold region
```

The most recent local work is a no-cloud-closure profiled run at `E0 = 90 kV/m`
with `10,000` seed macro-electrons and `1e14` represented real electrons. It is
being used as a local stress/visualization run, not as a final RREA claim.
Current compact previews and light-curve plots are generated from reduced
video diagnostics, not full raw `rrea_diag` mesh dumps.

For a current snapshot of the live/local profiled run and cleanup status, see:

```text
docs/CURRENT_PROFILED_RUN_STATUS.md
```

For reproducible commands and rerun notes, see:

```text
docs/RREA_RERUN_GUIDE.md
```

## Repository Layout

```text
native_amrex_rrea/     C++ WarpX/AMReX coupling and solver code
rrea_transport_tables/ current full-transport interaction tables (the single supported physics)
cases/rrea/            input deck templates (rate scan, smoke, candidate)
EFIELD_profile/        altitude-dependent electric-field/density profile inputs
cluster/olivia/        Slurm launchers for OLIVIA runs
scripts/               validation, plotting, table, run, and video tools
docs/                  active docs, run guides, and reports
runs_rrea/             local run outputs (generated, untracked)
```

## Important Code Pieces

```text
LowEnergyFluidState.*          AMReX mesh low-energy electrons, ions, sigma, tau_M, native ion drift
ConductivityPoissonSolver.*    implicit conductivity-Poisson field solve
RreaAmrexAdvance.*          one coupled mesh-fluid/field update
RreaWarpXCoupling.*         binding between WarpX fields/particles and RREA AMReX state
RreaParticleInteraction.*   electron/photon/positron Monte Carlo transport
RreaInteractionTables.*     interaction-table loading and interpolation
RreaRng.*                   deterministic counter-style random sampling
```

## Running And Validation

Local runs are preferred unless OLIVIA is explicitly requested or the local
machine is uncomfortable. Use local runs for static checks, short diagnostics,
plotting, and compact videos. Use OLIVIA/Slurm for heavy production-scale
builds or simulations.

Useful local checks:

```powershell
python scripts\validate_rrea_full_transport_tables.py
```

For OLIVIA, read these first:

```text
AGENTS.md
docs/OLIVIA_COMMAND_WORKFLOW_NOTES.md
docs/OLIVIA_SSH_TOTP_GUIDE.md
docs/OLIVIA_CONNECTION_AND_2FA.md
```

Key OLIVIA rules:

- copy committed source with `git archive HEAD`;
- run `cost` before meaningful jobs;
- run `dusage` before build/run jobs that can write many files;
- submit simulations through Slurm only;
- preserve compact outputs and logs, not huge per-step mesh directories.

## Active Vs Historical Docs

The active documentation index is:

```text
docs/README.md
```

Historical result and milestone reports are kept for audit only; they are not the
current model.

## Reference

the reference paper 2024, *On the Self-Quenching of Relativistic Runaway Electron
Avalanches Producing...*, Geophysical Research Letters.
