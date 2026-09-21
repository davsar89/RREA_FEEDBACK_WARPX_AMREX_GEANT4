# RREA with WarpX and AMReX

This repository models relativistic runaway electron avalanches in a realistic
altitude-dependent thunderstorm field. WarpX transports energetic electrons,
photons, and positrons; AMReX evolves the low-energy carrier fluid and
self-consistent electric field. The PARMA seed source provides a continuous
cosmic-ray electron/positron column plus its stationary population at t = 0,
both derived from the vendored model
(`scripts/rrea_parma_source.py`); a mono-1-MeV pulse and the Coleman--Dwyer
cohort remain selectable.

The repository keeps one schema-6 profiled-atmosphere production path. Its
run geometry, schedule, population policy and OLIVIA layout are owned by
`config/rrea_defaults.json`; Git history holds superseded implementations.

## Experimental CUDA backend

The experimental CUDA source backend now includes custom field/fluid kernels,
energetic electron/positron/photon histories, secondary newborn transport and
constrained population kernels. The full MPI+CUDA build, native tests, and production continuations have run
on Olivia GH200; the measured fastest configuration uses host kinetics with
GPU field/fluid updates. MPI/routing, ordered deposition/ledger replay and
insertion orchestration still include host work. See
[`docs/GPU_PORT.md`](docs/GPU_PORT.md) for building and acceptance, and
[`docs/GPU_KINETICS.md`](docs/GPU_KINETICS.md) for kinetic scope, ownership,
runtime controls and reproducible CPU checks.

## Project contract

[`CLAUDE.md`](CLAUDE.md) is the single policy source. The tracked kinetic
bundle lives in `rrea_transport_tables/schema6/production/` as RREATBL
containers; the low-energy table lives in `rrea_fluid_closure/`.
The C++ loaders enforce runtime semantics; focused tests and the fluid-source
scripts check the shipped physical data.
`scripts/rrea_table_pack.py --help` is the reference: `dump` reads a table
without unpacking, `unpack` restores the original files beside their
containers, and `pack` is for a
replacement table set only -- it deletes each source file it packs.

## Layout

```text
native_amrex_rrea/     native AMReX state plus the WarpX RREA overlay
rrea_transport_tables/ and rrea_fluid_closure/ kinetic and fluid input data
rrea_parma_upstream/   vendored PARMA cosmic-ray model code and data (JAEA)
upstream/             exact WarpX/AMReX/Geant4 gitlinks to the davsar89 forks
cases/rrea/            canonical production input
EFIELD_profile/        altitude-dependent field and density profiles
cluster/olivia/        current Slurm launchers and campaign planner
scripts/               production runner, analysis, validation, and rendering
docs/                  live architecture, rerun, and OLIVIA guides
```

Start with:

- [`CLAUDE.md`](CLAUDE.md) for repository policy.
- [`docs/RREA_RERUN_GUIDE.md`](docs/RREA_RERUN_GUIDE.md) for local runs,
  restarts, products, and the all-physics campaign.
- [`docs/RREA_WARPX_AMREX_ARCHITECTURE_GUIDE.tex`](docs/RREA_WARPX_AMREX_ARCHITECTURE_GUIDE.tex)
  for architecture and physics ownership.
- [`docs/README.md`](docs/README.md) for the live documentation index and active
  caveats.
