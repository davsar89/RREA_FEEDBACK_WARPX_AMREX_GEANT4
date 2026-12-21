# RREA with WarpX and AMReX

The central idea of this project is to combine WarpX and AMReX with particle
transport data extracted from Geant4 in one self-consistent Relativistic
Runaway Electron Avalanche (RREA) model, including relativistic feedback from
X-rays, gamma rays, and positrons. WarpX owns the entire kinetic part of the
model: it transports electrons, positrons, and photons using the Geant4-derived
cross sections and final-state data for their interactions.
AMReX evolves the low-energy carrier fluid and electric field. The vendored
JAEA PARMA model supplies the target cosmic-ray electron, positron and photon
distributions used for seeding.

The goal is to reproduce the observed range of high-energy thunderstorm
phenomena, including terrestrial gamma-ray flashes (TGFs), flickering gamma-ray
flashes (FGFs), and gamma-ray glows, in a realistic altitude-dependent
atmosphere with self-consistent electric-field evolution.

<p align="center">
  <img src="docs/media/e116_pockets_refire.gif"
       alt="Eight-panel RREA simulation between two charge pockets: the first gamma-ray flash quenches the field, then the flash re-fires twice"
       width="1000">
</p>
<p align="center"><em>E116: charge pockets of ±42.5 C at 14.75 and 10.75 km MSL, coarse 504×504 mesh, 1e9-electron pulse on the PARMA bath. The first pulse (106 µs) quenches the field in its ionized column, which pushes the field onto its lower end until the flash re-fires at 553 and 872 µs, at 9% and 2.4% of the first pulse's peak. Shown 0–928 µs: pulses at 6 µs per second, quiet stretches up to 20 times faster.</em></p>

This is primarily a scientific proof of concept rather than a production
software project. It tests whether these established components can be
combined into a physically credible end-to-end RREA model; it is not intended
to be a polished, portable, user-supported simulation package.

## Philosophy: vibe coding

This project is intentionally developed and operated through vibe coding. Code
changes, simulations, and repository maintenance are delegated to AI agents
instead of being performed manually. The model scope is fixed: agents operate
and improve the two production scenarios defined below and the RREA
Coleman--Dwyer multiplication test; they do not reshape the model around
arbitrary physics questions.
Results are evaluated after each run using governing equations, physical
consistency checks, and committed tests. The goal is never to edit a line of
code by hand.

## Production scenarios

`seed_source_model` in `config/rrea_defaults.json` selects one of two production
scenarios:

- `parma_continuous_column` (default) initializes electrons, positrons and photons
  from the PARMA bath and supplies a continuous source. With the field off, the
  full-energy cascade raises the interior seed population most strongly at lower altitudes.
  The field-off controls and their altitude dependence are recorded in [the journal](JOURNAL.md).
- `parma_plus_1mev_pulse`: the same PARMA bath and continuous background plus
  one 1 MeV electron pulse in a narrow source region, representing an intense
  cosmic-ray shower. PARMA injection continues after the pulse and any quenching.
  `--macro-count` controls the pulse; the background count comes from
  `parma_continuous_source` in the defaults. This replaces the pulse-only mode
  for fresh runs; historical pulse-only captures are not migrated.

The separate `coleman_dwyer_7p2mev` mode is not a production scenario. It uses
the Coleman--Dwyer seed cohort to measure early spatial RREA multiplication;
photon/positron feedback and field coupling remain enabled.

## Layout

```text
native_amrex_rrea/     native AMReX state plus the WarpX RREA overlay
rrea_transport_tables/ and rrea_fluid_closure/ kinetic and fluid input data
rrea_parma_upstream/   vendored PARMA cosmic-ray model code and data (JAEA)
upstream/              exact WarpX/AMReX/Geant4 gitlinks to the davsar89 forks
config/                canonical defaults: geometry, schedule, population, layout
cases/rrea/            canonical production input
EFIELD_profile/        altitude-dependent field and density profiles
cluster/olivia/        Olivia Slurm launchers (CPU and GH200 nodes)
scripts/               production runner, analysis, validation, and rendering
tools/                 optional offline Geant4 charged-reference extractor
docs/                  live architecture, rerun, and HPC guides
quiz/                  self-contained course and quiz on this code
```

The kinetic tables are RREATBL containers that `scripts/rrea_table_pack.py`
reads, unpacks and repacks; the C++ loaders enforce their semantics.

Start with [`AGENTS.md`](AGENTS.md) for repository policy, the
[rerun guide](docs/RREA_RERUN_GUIDE.md) for runs and products, and the
[architecture guide (PDF)](docs/RREA_WARPX_AMREX_ARCHITECTURE_GUIDE.pdf) for
physics ownership; [`docs/README.md`](docs/README.md) indexes the rest and
lists the active caveats.
