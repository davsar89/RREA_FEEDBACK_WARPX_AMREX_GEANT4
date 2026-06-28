# Investigating RREA Self-Quenching With a C++ WarpX/AMReX PIC Model

This repository investigates relativistic runaway electron avalanche (RREA)
self-quenching with a C++ WarpX/AMReX particle-in-cell model. The scientific
question is:

> Can an RREA create enough low-energy electrons and ions to reduce the local
> electric field and slow or quench its own multiplication?

The main comparison target is Gourbin et al. 2024, *On the Self-Quenching of
Relativistic Runaway Electron Avalanches Producing...* The model is designed to
compare against the paper figure by figure: density maps, density profiles,
electron/photon growth, final particle counts, and local field reduction.

Start with the human-readable final report:

```text
docs/GOURBIN_2024_FINAL_WARPX_PIC_IMPLEMENTATION_REPORT.pdf
```

## Final Result

The final result uses a corrected local field metric named
`cloud_abs_e_fraction`. It measures the electric-field magnitude inside the
active source channel divided by the initial field magnitude.

The active channel is:

```text
r <= 42 m
0 <= z <= 400 m
```

The first measured 10 percent local field reduction occurs at approximately:

```text
effective injection rate: 4.1850482327308416e20 s^-1
crossing time:            1.65 us
weighted electron count:  2.0669374445266633e20
field fraction:           0.8996331350
```

At that crossing, almost all represented electrons are low-energy mesh
electrons stored on the AMReX grid. Positive and negative ions are also present
as AMReX mesh-fluid species. That is why the conductivity feedback is central:
the avalanche is no longer only a high-energy particle population, but also a
low-energy conducting plasma on the mesh.

## What Gourbin 2024 Tested

Gourbin 2024 studies whether RREAs can self-quench in a storm-like cylindrical
geometry. The relevant setup includes:

- RZ/cylindrical geometry at about 12 km altitude;
- a compact 42 m hemispherical 1 MeV electron source;
- an acceleration region over `0 <= z <= 400 m`;
- high-energy electron and photon transport;
- low-energy electron and ion carriers;
- self-consistent electric-field feedback from the low-energy conductivity.

This repository builds a comparable C++ WarpX/AMReX model and compares its
output with the Gourbin paper figures. The comparison should be read
figure-by-figure, not as a single full-domain average field number.

## How The Model Works

The data flow is:

```text
WarpX native electrons / photons / positrons
        -> C++ Monte Carlo interactions
        -> AMReX low-energy electron and ion source fields
        -> low-energy fluid densities
        -> conductivity sigma
        -> implicit conductivity-Poisson field update
        -> corrected local cloud-current closure
        -> updated field for the next WarpX particle push
```

In beginner terms:

- **WarpX** moves the energetic particles through the electric field.
- **C++ Monte Carlo transport** decides when energetic particles create
  secondaries, photons, or low-energy carrier sources.
- **AMReX mesh fields** store low-energy electrons, positive ions, negative
  ions, conductivity, charge, and field quantities.
- **Conductivity feedback** lets low-energy plasma reduce the electric field.
- **The local cloud-current metric** measures the field reduction in the active
  RREA source channel instead of diluting it over a much larger domain.

## Current C++ Code Structure

The main C++ implementation lives under:

```text
native_amrex_gourbin/
```

Important components:

- `LowEnergyFluidState.*`: stores low-energy electrons, positive ions, negative
  ions, conductivity, and Maxwell relaxation time on AMReX grids.
- `ConductivityPoissonSolver.*`: solves the electric potential and field
  response from charge and conductivity.
- `GourbinAmrexAdvance.*`: coordinates one low-energy-fluid and field update.
- `GourbinWarpXCoupling.*`: binds native WarpX fields and particles to the
  Gourbin AMReX solver.
- `GourbinParticleInteraction.*`: handles electron, photon, and positron
  interactions.
- `GourbinInteractionTables.*`: loads electron, photon, and positron interaction
  table data.
- `GourbinRng.*`: provides deterministic Monte Carlo random numbers for
  reproducible sampling.

The photon-feedback interaction table set is:

```text
gourbin_rrea_mc_pic_v3_photon_feedback_table_set/
```

## Repository Layout

```text
native_amrex_gourbin/                         C++ WarpX/AMReX coupling and solver code
gourbin_rrea_mc_pic_v3_photon_feedback_table_set/  photon-feedback interaction tables
cases/gourbin_2024/                           Gourbin-style input decks and case setup
cluster/olivia/                               Slurm launchers for meaningful builds/runs
scripts/                                      validation, plotting, table, and analysis tools
docs/                                         final report and supporting documentation
data/gourbin_2024/                            extracted Gourbin figure targets
```

The final report source and figures are:

```text
docs/GOURBIN_2024_FINAL_WARPX_PIC_IMPLEMENTATION_REPORT.tex
docs/GOURBIN_2024_FINAL_WARPX_PIC_IMPLEMENTATION_REPORT.pdf
docs/gourbin_report_figures/
```

## Build And Run At A Glance

Use the local machine for reading, plotting, static checks, and tiny smoke
tests. Meaningful WarpX/AMReX builds and RREA sweeps should run on the OLIVIA
cluster through Slurm.

Before running on OLIVIA, read:

```text
AGENTS.md
docs/OLIVIA_COMMAND_WORKFLOW_NOTES.md
docs/OLIVIA_SSH_TOTP_GUIDE.md
docs/OLIVIA_CONNECTION_AND_2FA.md
```

Operational rules for OLIVIA:

- copy committed source with `git archive HEAD`;
- run `cost` before submitting meaningful jobs;
- use Slurm commands such as `sbatch`, `squeue`, and `sacct`;
- do not run expensive WarpX simulations directly on the login node.

## Validation Expectations

A result should not be treated as a final Gourbin-style self-quenching
comparison unless all of these are true:

- high-energy electrons, photons, and positrons are native WarpX species;
- low-energy electrons and ions are AMReX mesh fields;
- field feedback is solved self-consistently, not imposed as a fixed
  particle-only external field;
- conductivity is computed from the low-energy mesh species;
- diagnostics report local field fraction, conductivity, low-energy carrier
  populations, weighted high-energy particle counts, photon/positron counters,
  and Gourbin-style comparison plots.

## What Is Not The Main Result

Non-final exploratory material and retired planning notes may remain in the
repository for auditability. They are not the model described by this README.
The main path is the C++ WarpX/AMReX self-consistent RREA model and its
comparison with Gourbin 2024.

## Reference

Gourbin et al. 2024, *On the Self-Quenching of Relativistic Runaway Electron
Avalanches Producing...*, Geophysical Research Letters.
