# RREA Milestone C Transport Implementation

Status: implemented as transport scaffolding; final production remains blocked.

This milestone adds table-driven native WarpX transport infrastructure on top of
the Milestone B AMReX conductivity-Poisson coupling. It does not promote the
nine RREA paper cases.

Implemented pieces:

- `RreaInteractionTables` loads a manifest, verifies table SHA256s, validates
  positive sorted energy grids, forbids extrapolation, and evaluates log-log
  interpolation with density-ratio scaling.
- `RreaRng` provides deterministic counter-based draws keyed by seed,
  particle id, step, interaction index, and channel id.
- `RreaParticleInteraction` adds deterministic transport smoke modes for
  above-cutoff ionization, below-cutoff ionization, bremsstrahlung photon
  creation, and photon interaction.
- `RreaAirInteraction` routes to the old fixed source only when
  `rrea.debug_fixed_ionization_source = 1`; otherwise it routes through the
  table-backed transport scaffold.
- `RreaWarpXCoupling` records table manifest SHA256, RNG metadata, kinetic
  secondary counters, photon counters, ionization budgets, energy budgets, and
  photon energy budgets in reduced diagnostics and checkpoint metadata.
- Final templates now reference `rrea.interaction_table_manifest` and keep
  `rrea.transport_test_mode` and fixed debug sources forbidden.

Still blocked before final production:

- The deterministic smoke tables must be replaced or formally reviewed as
  production physics tables.
- OLIVIA Milestone C transport smoke must pass through Slurm after `cost`.
- A two-rate final-candidate pilot must pass before any nine-case production
  array is launched.
- `amrex_final_physics_ready` remains false until the final-physics validator is
  run with passing OLIVIA and pilot evidence.
