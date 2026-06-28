# Gourbin 2024 Final Independent WarpX/PIC Implementation Plan

## Summary

The current repository has a reduced RZ candidate that reproduces the extracted
Gourbin 2024 figure targets, but it is not a final validated WarpX/PIC result.
The final implementation must replace candidate evidence with real executable
particle/grid binding, final solver provenance, and nine validated final runs.

Current state:

- Solver prerequisites are ready: 78 of 78 prerequisite components pass.
- The only research-solver blocker is `validated_nine_rate_paper_runs`.
- Final particle/grid binding is not complete.
- Ready final solver surfaces: 0 of 5.
- Final validated runs: 0 of 9.
- Candidate target and convergence gates pass, but final-safe classification
  remains not evaluable.

## Final Physical Contract

Use the existing Gourbin final paper setup as immutable input:

- Density ratio: `eta = 0.25`.
- Altitude: about `12 km`.
- RZ domain: radius `1200 m`, height `3000 m`.
- Acceleration region: `0 <= z <= 400 m`.
- Initial acceleration field: `400 kV/m`.
- Grid: `5 m x 5 m`, `144000` cells.
- Final time: `1.67e-6 s`.
- Planned steps: `668`.
- Injection rates: `2.94e13` through `2.94e21 s^-1`.
- Source: fixed weighted seed schedules, `10000` macro-particle rows per case.
- Macro-particle caps: `10000` electrons, `10000` photons, `10000` positrons.

The one-kilometer prescribed-field WarpX demonstrator must not be used as final
Gourbin self-quenching evidence because it has no field solver, no deposition,
and no field feedback.

## Implementation Work

### 1. Bind Final Solver Surfaces

Implement the five unbound final surfaces in `scripts/gourbin_pywarpx_final_driver.py`:

- `warpx_particle_array_injection`: inject weighted seed schedules into native
  WarpX particle arrays while preserving case id, macro index, time, position,
  momentum, energy, species, generation, and represented physical weight.
- `warpx_particle_push_state_readback`: read back particle positions, momenta,
  weights, species, energies, active/dead state, and boundary crossing state
  after native particle advances.
- `warpx_charge_current_deposition_arrays`: deposit weighted source/current or
  density-driving terms onto the paper RZ grid with macro-particle weights.
- `warpx_paper_grid_field_read_write`: read, update, and write field arrays so
  conductivity feedback changes the field used by the next particle push.
- `openpmd_final_diagnostic_writer`: write final weighted particle and grid
  diagnostics that can be reanalyzed independently.

Acceptance:

- `ready_final_solver_surfaces` contains all five surfaces.
- `unbound_final_solver_surfaces` is empty.
- `ready_final_solver_surface_count = 5`.
- `final_particle_grid_bound = true`.

### 2. Enforce Macro-Particle Physics

Final runs must use weighted macro-particles, not single-real-electron records.

Required policy:

- Runaway electrons are weighted macro-particles.
- Photons are weighted macro-particles.
- Positrons are weighted macro-particles when produced.
- Sub-keV electrons are deposited into the grid/fluid field
  `low_energy_density_lt_1keV`.
- Weighted low-energy density and conductivity feedback drive field collapse.
- Macro counts and weighted physical counts remain separate in every output.

### 3. Produce Final Per-Case Artifacts

Each `runs_gourbin_2024/rate_*` directory must contain:

- `summary.json`
- `time_series.csv`
- `density_profile.csv`
- `field_profile.csv`
- `macro_particle_counts.csv`
- `field_collapse_metrics.json`
- `low_energy_density_lt_1keV.npz`
- openPMD diagnostics
- `final_solver_provenance.json`

The provenance file must prove the frozen setup, weighted macro-particle policy,
bound final surfaces, physics modules, diagnostics, output artifact checksums,
execution command, runtime metadata, RAM peak, and post-run-only comparison
policy.

### 4. Execute Pilots Before Full Scan

Run serial pilots before a nine-case final scan:

1. `rate_2.94e13` for low-stress injection, readback, output, and provenance.
2. `rate_2.94e21` for high-stress field collapse and macro-cap behavior.

Pilot acceptance:

- WarpX/PIC-hybrid path exits cleanly.
- RAM watchdog stays inside the approved serial budget.
- `10000` seed rows are consumed.
- Zero seed rows remain.
- Macro-particle caps are respected.
- Final artifacts pass schema validation.
- `final_solver_provenance.json` passes provenance validation.
- The strongest-rate pilot shows real field feedback in `field_profile.csv` and
  `field_collapse_metrics.json`.

### 5. Run The Nine-Rate Final Scan

After both pilots pass, run serially:

- `rate_2.94e13`
- `rate_2.94e14`
- `rate_2.94e15`
- `rate_2.94e16`
- `rate_2.94e17`
- `rate_2.94e18`
- `rate_2.94e19`
- `rate_2.94e20`
- `rate_2.94e21`

Resource policy:

- One case at a time.
- No concurrent launch.
- Memory watchdog enabled.
- Peak working set recorded.
- Fail closed on missing provenance, missing diagnostics, macro-cap breach, or
  incomplete schedule consumption.

### 6. Regenerate Final Figures

Regenerate all Gourbin-style figures from final outputs only:

- Figure 1: spatial low-energy density structure.
- Figure 2: low-energy density profiles and transition.
- Figure 3: electron and photon population time evolution.
- Figure 4: final electron and photon counts versus injected population.
- Field-collapse time-series diagnostic.

No final figure may use `candidate_generated`, `smoke`, `pilot`, `rehearsal`,
`scaffold`, or `reduced_rz` artifacts as evidence.

### 7. Validate And Promote

Final validation must report:

- `validated_run_count = 9`.
- `failed_run_count = 0`.
- `final_solver_provenance_ready_count = 9`.
- `paper_target_gate_ready = true`.
- `convergence_gate_ready = true`.
- No missing final files.
- No schema errors.
- No non-final manifest labels.
- Independent outcome classification based on final validated runs.

Promotion is allowed only after all nine final runs and all provenance files
pass validation.

## Test Plan

Run, in order:

1. Python compile checks for modified scripts.
2. Final binding readiness generation.
3. Final bound surface acceptance tests.
4. Single low-rate final pilot.
5. Single high-rate final pilot.
6. Final solver provenance validation.
7. Final run validation.
8. Nine-rate final scan.
9. Figure target validation.
10. Final solver convergence matrix.
11. Independent outcome classification.
12. Reproduction report generation.

## Definition Of Done

The final job is complete only when:

- `final_particle_grid_bound = true`.
- All five final surfaces are ready.
- All nine final WarpX/PIC-hybrid runs exist.
- All nine have `final_solver_provenance.json`.
- `validated_run_count = 9`.
- Figures 1-4 are regenerated from final outputs.
- Target and convergence gates pass.
- Final-safe independent classification no longer reports `not_evaluable`.
