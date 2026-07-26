# RREA with WarpX and AMReX

This repository models relativistic runaway electron avalanches in a realistic
altitude-dependent thunderstorm field. WarpX transports energetic electrons,
photons, and positrons; AMReX evolves the low-energy carrier fluid and
self-consistent electric field.

The repository keeps one schema-6 profiled-atmosphere production path. Git
history is the archive for superseded runners, implementation reviews, and
benchmark records.

## Non-negotiable contract

[`AGENTS.md`](AGENTS.md) is the single policy source; it is not restated here.
The two rules that decide whether a result counts: every production and engine
physics number comes from `scripts/run_rrea_profiled_video_capture.py` on the
real profiled path (toy constant-field probes are not accepted), and
`rrea_transport_tables/schema6/production/` is a frozen, integrity-bound input
with all three physical transport scales at exactly `1.0`.

## Layout

```text
native_amrex_rrea/     native AMReX state plus the WarpX RREA overlay
rrea_transport_tables/ frozen schema-6 production input
cases/rrea/            canonical production input
EFIELD_profile/        altitude-dependent field and density profiles
cluster/olivia/        current Slurm launchers and campaign planner
scripts/               production runner, analysis, validation, and rendering
docs/                  live architecture, rerun, and OLIVIA guides
```

Start with:

- [`AGENTS.md`](AGENTS.md) for repository policy and validation safeguards.
- [`docs/RREA_RERUN_GUIDE.md`](docs/RREA_RERUN_GUIDE.md) for the current local,
  restart, all-physics campaign, and OLIVIA run workflow.
- [`docs/RREA_WARPX_AMREX_ARCHITECTURE_GUIDE.tex`](docs/RREA_WARPX_AMREX_ARCHITECTURE_GUIDE.tex)
  for architecture and physics ownership.
- [`docs/README.md`](docs/README.md) for the live documentation index and active
  caveats.
