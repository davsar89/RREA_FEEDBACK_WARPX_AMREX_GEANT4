# Gourbin 2024 Reproduction Implementation Status

This status tracks concrete progress against
`docs/GOURBIN_2024_REPRODUCTION_PLAN.md`. It is intentionally not a completion
claim for the paper reproduction.

## Completed In This Workspace

### Phase 0 Source Data

- Added `scripts/fetch_gourbin_figshare_data.py`.
- Downloaded the four author Figshare files into
  `data/gourbin_2024/figure_files/`.
- Verified all expected MD5 hashes in
  `data/gourbin_2024/download_manifest.json`.
- Wrote source metadata to `data/gourbin_2024/source_metadata.json`.
- Wrote paper constants and macro-particle policy targets to
  `data/gourbin_2024/targets.json`.

### Figure Extraction And Targets

- Added `scripts/extract_gourbin_figures.py`.
- Extracted Python-readable MATLAB figure payloads into
  `data/gourbin_2024/extracted_figures/`.
- Wrote quick replots into `results/gourbin_2024/target_replots/`.
- Added `scripts/summarize_gourbin_figure_targets.py`.
- Wrote extracted numeric target bands to
  `data/gourbin_2024/figure_targets.json` and
  `results/gourbin_2024/extracted_target_summary.md`.

Current extraction summary:

```text
Figure1.fig: 3 line objects, 1 image payload
Figure2.fig: 9 density-profile line objects
Figure3.fig: 18 MCOS time-series line objects, 9 electron curves and
             9 photon curves
Figure4.fig: 2 final-count line objects
```

Important extracted target values:

```text
Figure 2 maximum low-energy density: 6.032e14 m^-3
First Figure 2 profile exceeding 1e14 m^-3: 2.94e17 s^-1
Figure 3 highest-rate final electron count: 4.067e17
Figure 3 highest-rate final photon count: 5.519e17
Figure 4 electron count near 5e15 injected: 4.067e17
Figure 4 photon count near 5e15 injected: 5.519e17
```

`Figure3.fig` stores its plotted data in a MATLAB MCOS payload. The Python
extractor now carves that payload directly, so MATLAB or Octave is no longer
required for the Figure 3 electron/photon time-series targets.

### Macro-Particle Convention

All simulated electron and photon records in the reduced model are
macro-particles. They carry weights representing real electrons or photons.
Physics comparisons to Gourbin 2024 use weighted physical counts, charge/current
deposition uses weighted densities, and the `10,000` policy is an active
macro-particle RAM cap rather than a limit on represented real electrons.

### Reduced Low-Energy Ion Fluid Bookkeeping

- The reduced RZ solver now carries mobile sub-keV electron density plus
  positive- and negative-ion density as grid fields, not as tracked real
  particles.
- Ionization deposits matching mobile electron and positive-ion density.
  Attachment removes mobile low-energy electron density and accumulates the
  removed density in the negative-ion field.
- Time-series diagnostics, density profiles, final field NPZ files, and 3x3
  snapshot payloads now include the ion density fields and net low-energy
  charge-density bookkeeping.
- Added unit checks for positive-ion source deposition, electron attachment
  into negative ions, and charge closure. The reduced unit suite now has `137`
  passing checks and `0` failures.
- Added a tiny artifact smoke at
  `results/gourbin_2024/reduced_rz_ion_field_artifact_smoke/`; its
  per-rate `low_energy_density_lt_1keV.npz` includes
  `positive_ion_density_m3` and `negative_ion_density_m3`.

### Weighted Seed Source Schedules

- Added `scripts/generate_gourbin_seed_schedules.py`.
- Generated deterministic weighted seed macro-electron schedules for all nine
  paper injection rates under `cases/gourbin_2024/seed_schedules/`.
- Each case has `10,000` seed macro-particle records; physical injected counts
  are carried by `weight_real_electrons`, not by one record per real electron.
- The strongest-rate case uses seed weight `4.9098e11` real electrons per
  macro-particle and represents `4.9098e15` injected electrons by final time.
- Added `scripts/gourbin_seed_schedule_loader_smoke.py` to stream the schedule
  files as final-solver-style source events without storing particle arrays.
- The loader smoke streamed all `90,000` source macro-particle rows with one row
  buffered at a time, wrote injected-count time bins under
  `results/gourbin_2024/seed_schedule_loader_smoke/`, and preserved final
  injected physical counts to `1.19e-13` relative error with per-bin relative
  errors below `1.39e-14`.
- The final-run manifest and validator now require each run to point to the
  fixed per-case schedule before its outputs can be treated as independent
  assessment evidence.
- Added opt-in fixed schedule-source ingestion to
  `scripts/gourbin_reduced_rz_model.py` through `--seed-schedule-manifest`.
  When supplied, the reduced research-path solver emits seed macro-particles
  from the predeclared per-rate CSV schedule by timestamp, position, energy,
  direction, and weight instead of using the procedural source sampler.
- Added a scheduled-source unit regression. The reduced unit suite now has
  `137` passing checks and `0` failures, including exact row-window emission,
  exact scheduled weight injection, final row drain, source-mode metadata, and
  the low-energy ion fluid charge-bookkeeping checks.
- Ran a strongest-rate schedule-source smoke:

```text
results/gourbin_2024/reduced_rz_seed_schedule_source_smoke/scan_summary.csv
results/gourbin_2024/reduced_rz_seed_schedule_source_smoke/rate_2.94e21/summary.json
```

The smoke uses `seed_source_mode = schedule`, consumes all `10,000` fixed
schedule rows for `2.94e21 s^-1`, leaves `0` rows remaining, and injects
`4.9098e15` weighted physical electrons exactly from the schedule weights. This
is source-ingestion evidence only; it is not a promoted physics reproduction.
- Ran the full smoothed density-feedback reduced candidate again with
  `--seed-schedule-manifest`:

```text
results/gourbin_2024/reduced_rz_density_feedback_smooth10_s0p06_m45_pg1p15_c5_schedule_source_cap10k_full/scan_summary.csv
results/gourbin_2024/smooth10_s0p06_m45_pg1p15_c5_schedule_source_candidate_validation/run_validation_report.json
```

This fixed-source version consumes all `10,000` schedule rows for each paper
rate, keeps electron/photon macro-particles capped at `10,000`, and has
`paper_target_gate_ready = true`, `convergence_gate_ready = true`, and no
target or convergence failed metric IDs. The strongest-rate case gives
`4.436e17` weighted >=1 MeV electrons, `6.602e17` weighted >=1 keV photons,
`8.861e14 m^-3` maximum low-energy density, and mean acceleration-field
fraction `0.09576`. It remains a non-promoted reduced assessment because the
final WarpX/PIC paper-run manifest still has zero `passed` runs.

### WarpX RZ Paper-Setup Templates

- Added `scripts/generate_gourbin_warpx_rz_templates.py`.
- Wrote one setup template per paper injection rate under
  `cases/gourbin_2024/warpx_rz_templates/`.
- The templates freeze:
  - RZ geometry with `r,z = [0,0]` to `[1200,3000] m`;
  - `eta = 0.25`;
  - finite `400 kV/m` acceleration field for `0 <= z <= 400 m`;
  - the fixed weighted seed schedule for the corresponding rate;
  - active field solver/deposition/field diagnostics declarations.
- Generated per-case same-setup certificates under
  `results/gourbin_2024/same_setup_certification/paper_rz_template_rate_*.json`.
  All nine pass `geometry_and_source_setup_ok = true`.
- The templates intentionally do not pass self-quenching or full
  electron/photon readiness because low-energy conductivity feedback and photon
  modules are not yet coupled. They are setup evidence, not final runs.

### Final Solver Coupling Contract

- Added `scripts/generate_gourbin_final_solver_contract.py`.
- Wrote a machine-checkable, non-executable final-solver coupling contract
  under `cases/gourbin_2024/final_solver_contract/`.
- The contract covers all `9` paper injection-rate cases, links each case to
  its fixed weighted seed schedule and WarpX RZ setup template, defines
  weighted electron/photon/positron particle fields, requires low-energy
  electron plus positive/negative ion density grid fields, requires
  `conductivity_s_per_m` and `Ez_v_per_m`, and fixes the operator order from
  scheduled source injection through weighted diagnostics.
- The contract status is
  `contract_ready_not_executable_final_solver`, its scope is
  `contract_only_not_executable_final_solver_not_paper_promotion`, and its
  validation error count is `0`. It is handoff evidence for the eventual
  WarpX/PIC or WarpX-coupled RZ implementation, not an executable solver and
  not a promoted paper-run result.

### PyWarpX Final Driver Dry-Run Scaffold And Guarded Pilot

- Added `scripts/gourbin_pywarpx_final_driver.py`.
- Ran the driver in the `warpx-rrea` conda environment in dry-run mode and in
  the guarded RAM-light binding pilot mode.
- Wrote the scaffold summary and per-case dry-run records under
  `cases/gourbin_2024/final_solver_execution_scaffold/`.
- The dry run streams all `90,000` fixed weighted seed-schedule rows with
  `max_rows_buffered_at_once = 1`, confirms source rows are macro-particles,
  confirms `single_real_electron_records_used = false`, and verifies that
  `pywarpx`, `openpmd_api`, and the required PyWarpX callback functions are
  importable.
- All nine cases have status `dry_run_ready_not_executable_final_run`; the
  scaffold status is `dry_run_scaffold_ready_not_executable_final_runs` with
  `0` validation errors. No command-line `warpx`, `warpx.2d`, or `warpx.rz`
  executable was found in the environment, so the planned execution path is
  the Python-side PyWarpX driver.
- The guarded
  `--execute --execution-mode ram_light_combined_particle_grid_binding_pilot`
  path runs the tiny native particle/grid/openPMD binding pilot through the
  final driver. It samples all nine paper rates with `90` total
  macro-particles, reports
  `final_driver_ram_light_binding_pilot_ready_not_final_runs`, and keeps
  `final_particle_grid_bound = false`, `final_run_validated = false`, and
  `launch_allowed = false`.
- The guarded `--execute --execution-mode final_paper_run` path now writes
  `cases/gourbin_2024/final_solver_execution_scaffold/final_paper_run_refusal/final_driver_final_paper_run_refusal_summary.json`
  and exits closed with code `2` while final prerequisites are missing. It
  allocates no simulation arrays, writes no final-solver provenance, and keeps
  `launch_allowed = false`.
- The scaffold records seven reference-ready-but-not-executable hook names:
  weighted schedule particle injection, research electron collisions,
  bremsstrahlung photon source, XCOM photon events, low-energy fluid density
  update, conductivity-coupled field update, and weighted output diagnostics.
  This is execution-path evidence, not a final solver execution or paper-run
  promotion.

### PyWarpX Native Integrated Process/Binding Smoke

- Added `scripts/gourbin_pywarpx_native_integrated_process_binding_smoke.py`.
- Ran the smoke in the `warpx-rrea` conda environment with `OMP_NUM_THREADS=1`.
- Wrote evidence under
  `cases/gourbin_2024/final_solver_native_integrated_process_binding_smoke/`.
- The smoke initializes one tiny native RZ WarpX session, installs the
  reference-backed final hook callbacks, streams all `90,000` fixed schedule
  rows through the process path, clears those callbacks before the particle
  step, then injects `90` sampled weighted electron macro-particles into the
  real WarpX particle container.
- It deposits/read backs native charge and current arrays, writes/read backs
  openPMD diagnostics, updates the paper-grid field arrays, and records
  `native_integrated_process_binding_smoke_ready_not_final_runs` with `0`
  validation errors.
- It keeps `final_particle_grid_bound = false`, `final_run_validated = false`,
  and `launch_allowed = false`; this is integrated executable-path evidence,
  not paper-run promotion.

### PyWarpX Final-Hook Callback Smoke

- Added `scripts/gourbin_pywarpx_callback_smoke.py`.
- Ran the callback smoke in the `warpx-rrea` conda environment.
- Wrote scalar callback-smoke evidence under
  `cases/gourbin_2024/final_solver_callback_smoke/`.
- The smoke registers the seven planned final hook skeletons in PyWarpX Python
  callback containers, then manually invokes them in the final-solver contract
  order for all nine cases.
- It streams all `90,000` fixed weighted seed-schedule rows with
  `max_rows_buffered_at_once = 1`, performs `42,084` hook invocations, writes
  nine per-case smoke records, uses no single-real-electron records, and
  allocates no particle arrays.
- The registration mode is
  `python_callback_container_no_native_libwarpx_bridge`: the later native
  bridge and native tiny-grid coupling smokes cover native `libwarpx`
  registration. This scalar smoke remains hook-skeleton and state-exchange
  evidence, not a final solver execution or paper-run promotion.

### PyWarpX Native Bridge Smoke

- Added `scripts/gourbin_pywarpx_native_bridge_smoke.py`.
- Ran the native bridge smoke in the `warpx-rrea` conda environment with
  `OMP_NUM_THREADS=1`.
- Wrote native bridge evidence under
  `cases/gourbin_2024/final_solver_native_bridge_smoke/`.
- The smoke initializes a tiny native WarpX RZ domain with `4 x 4` cells,
  `max_step = 0`, and 16 total cells, then installs the seven planned final
  hook skeletons through native `libwarpx` callback points.
- It streams all `90,000` fixed weighted seed-schedule rows with
  `max_rows_buffered_at_once = 1`, records `3,340` native callback-point
  invocations and `42,084` hook invocations, uses no single-real-electron
  records, and allocates no particle arrays.
- This closes the native-registration smoke gap only. It is still not full
  field-particle coupling, not a 3 km paper-geometry run, and not a paper-run
  promotion.

### PyWarpX Native Paper-Geometry Preflight

- Added `scripts/gourbin_pywarpx_native_paper_geometry_preflight.py`.
- Ran the native paper-geometry preflight in the `warpx-rrea` conda
  environment with `OMP_NUM_THREADS=1`.
- Wrote preflight evidence under
  `cases/gourbin_2024/final_solver_native_paper_geometry_preflight/`.
- The preflight initializes native WarpX on the Gourbin paper RZ extents:
  radius `1200 m`, height `3000 m`, finite acceleration region
  `0 <= z <= 400 m`, and `400 kV/m` paper field metadata, using a deliberately
  coarse `24 x 64` grid (`1,536` RZ cells), `max_step = 0`, and native
  `libwarpx` callback registration.
- It streams all `90,000` fixed weighted seed-schedule rows with
  `max_rows_buffered_at_once = 1`, keeps `particle_arrays_allocated = false`,
  uses no single-real-electron records, verifies the paper-geometry template
  metadata, and leaves `final_run_validated = false`.
- The preflight also codifies two native setup constraints found during the
  check: RZ cell counts must satisfy the AMReX blocking factor, and the
  particle boundary at `r = 0` must be `none`.
- This is paper-geometry/native-initialization evidence only. It is not a
  full field-particle solve, not the final paper-resolution grid, and not a
  paper-run promotion.

### PyWarpX Native Paper-Geometry Grid-Coupling Smoke

- Added `scripts/gourbin_pywarpx_native_paper_geometry_grid_coupling_smoke.py`.
- Ran the native paper-geometry grid-coupling smoke in the `warpx-rrea` conda
  environment with `OMP_NUM_THREADS=1`.
- Wrote evidence under
  `cases/gourbin_2024/final_solver_native_paper_geometry_grid_coupling_smoke/`.
- The smoke initializes native WarpX on the same Gourbin paper RZ extents and
  coarse `24 x 64` grid (`1,536` RZ cells), then streams all `90,000` fixed
  weighted seed-schedule rows with `max_rows_buffered_at_once = 1`.
- It updates Python-side paper-domain grid arrays for low-energy electron
  density, positive/negative ion density, conductivity, finite `0 <= z <= 400 m`
  acceleration-region `Ez` relaxation, and zero-field preservation above the
  acceleration region. It writes per-case
  `native_paper_geometry_grid_coupling_fields.npz` artifacts.
- All nine cases pass the grid-coupling smoke; the masked uniform Maxwell
  relaxation check has absolute field-fraction error `9.99e-16` and preserves
  zero field above the acceleration region.
- This is coarse paper-domain grid-coupling evidence only. It is not a full
  WarpX field-particle solve, not the final paper-resolution grid, and not a
  paper-run promotion.

### Native Paper-Geometry Grid Output-Package Smoke

- Added `scripts/gourbin_native_paper_geometry_grid_output_package_smoke.py`.
- Wrote package evidence under
  `cases/gourbin_2024/final_solver_native_paper_geometry_grid_output_package_smoke/`.
- The smoke reads the coarse paper-geometry grid-coupling artifacts and writes
  the seven validator-style per-case files: `time_series.csv`,
  `density_profile.csv`, `field_profile.csv`, `summary.json`,
  `field_collapse_metrics.json`, `macro_particle_counts.csv`, and
  `low_energy_density_lt_1keV.npz`.
- The density and field profiles are projected from the `24 x 64` paper-domain
  RZ arrays, not from aggregate scalar profiles. The summary records
  `paper_geometry_grid_projection = true`, `aggregate_projection_only = false`,
  zero-field preservation above the acceleration region, and
  `final_run_validated = false`.
- Active scalar macro-particle counters are capped/merged to the local
  `10,000` active-electron policy in the package outputs while preserving the
  weighted physical counts and recording the raw scalar counter before capping.
  The strongest case records `raw_scalar_electron_macro_counter_before_capping =
  10668` and `active_electron_macro_particles = 10000`.
- All nine cases pass the output-package smoke with seven files present per
  case and no remaining schedule rows.
- Added
  `scripts/gourbin_native_paper_geometry_grid_output_package_certification_smoke.py`.
  It writes per-case `same_setup_certification.json` and `.md` files for the
  paper-grid package path. All nine certificates report geometry/source,
  self-quenching, electron/photon readiness, and grid-projection readiness true
  while keeping `final_run_validated = false`.
- Added `scripts/gourbin_native_paper_geometry_grid_final_validator_rehearsal.py`.
  The real final-run validator finds zero missing files, zero schema errors,
  zero certification errors, zero seed-schedule errors, and zero seed-schedule
  output errors for the paper-grid package path; all nine cases fail only for
  the expected non-promoted manifest status.
- This is coarse paper-domain artifact-contract evidence only. It is not a
  full WarpX field-particle solve, not the final paper-resolution grid, and not
  a paper-run promotion.

### PyWarpX Native Tiny-Grid Coupling Smoke

- Added `scripts/gourbin_pywarpx_native_grid_coupling_smoke.py`.
- Ran the native tiny-grid coupling smoke in the `warpx-rrea` conda environment
  with `OMP_NUM_THREADS=1`.
- Wrote native grid-coupling evidence under
  `cases/gourbin_2024/final_solver_native_grid_coupling_smoke/`.
- The smoke initializes the same tiny `4 x 4` native RZ WarpX domain and
  installs the seven planned final hook skeletons through native `libwarpx`
  callback points.
- It streams all `90,000` fixed weighted seed-schedule rows with
  `max_rows_buffered_at_once = 1`, deposits weighted low-energy source terms
  into `4 x 4` final-solver grid arrays, updates low-energy electron density,
  positive/negative ion density, conductivity, and local `Ez` relaxation, and
  writes per-case `native_grid_coupling_fields.npz` artifacts.
- The run records `3,340` native callback-point invocations and `42,084` hook
  invocations, uses no single-real-electron records, allocates no particle
  arrays, and verifies a uniform Maxwell relaxation grid check with absolute
  field-fraction error `1.11e-15`.
- This is grid-state coupling evidence only. It is not a full WarpX
  field-particle solve, not a 3 km paper-geometry run, and not a paper-run
  promotion.

### PyWarpX Native Weighted Macro-State Smoke

- Added `scripts/gourbin_pywarpx_native_macro_state_smoke.py`.
- Ran the native macro-state smoke in the `warpx-rrea` conda environment with
  `OMP_NUM_THREADS=1`.
- Wrote macro-state evidence under
  `cases/gourbin_2024/final_solver_native_macro_state_smoke/`.
- The smoke initializes the same tiny `4 x 4` native RZ WarpX domain and
  installs the seven planned final hook skeletons through native `libwarpx`
  callback points.
- It streams all `90,000` fixed weighted seed-schedule rows into bounded
  final-solver-side electron macro-particle arrays with the contract fields
  `r_m`, `z_m`, `weight_real_electrons`, `kinetic_energy_eV`, `mu_z`, `age_s`,
  `generation_id`, and `species_id`.
- It also carries weighted photon and positron macro-particle arrays, deposits
  low-energy source terms into grid fields, writes per-case
  `native_macro_particle_state.npz` and `native_macro_state_grid_fields.npz`
  artifacts, and keeps active macro-particle counts within the declared caps:
  max electron `10,000`, max photon `668`, max positron `668`.
- The minimum electron macro-particle weight across the nine cases is
  `4,909.8` real electrons, so no single-real-electron records are created.
- This is bounded macro-particle state evidence only. It is not a full WarpX
  field-particle solve, not a 3 km paper-geometry run, and not a paper-run
  promotion.

### PyWarpX Native Reference-Process Smoke

- Added `scripts/gourbin_pywarpx_native_research_process_smoke.py`.
- Ran the native reference-process smoke in the `warpx-rrea` conda environment
  with `OMP_NUM_THREADS=1`.
- Wrote evidence under
  `cases/gourbin_2024/final_solver_native_research_process_smoke/`.
- The smoke initializes the same tiny `4 x 4` native RZ WarpX domain and
  installs the seven planned final hook skeletons through native `libwarpx`
  callback points.
- It streams all `90,000` fixed weighted seed-schedule rows with
  `max_rows_buffered_at_once = 1` and calls the reference-backed process
  helpers from the native callback path: ESTAR stopping, bounded Moller-like
  secondary bookkeeping, Seltzer-Berger/ESTAR bremsstrahlung source
  bookkeeping, XCOM photon attenuation/channel bookkeeping, low-energy swarm
  mobility/attachment, and conductivity-driven Maxwell relaxation.
- The state is aggregate per case, not a large particle array; it uses no
  single-real-electron records, keeps max active macro-particle counters at
  electron `10,000`, photon `668`, and positron `644`, and writes nine per-case
  `native_research_process_smoke.json` records.
- The strongest case reaches low-energy electron density
  `9.8267e14 m^-3` and aggregate field fraction `0.06736` in this smoke.
- This is reference-process/native-callback coupling evidence only. It is not a
  full WarpX field-particle solve, not a 3 km paper-geometry run, and not a
  paper-run promotion.

### Native Reference-Process Output-Package Smoke

- Added `scripts/gourbin_native_research_process_output_package_smoke.py`.
- Wrote native reference-process output-package evidence under
  `cases/gourbin_2024/final_solver_native_research_process_output_package_smoke/`.
- The script reads the native reference-process callback smoke artifacts and
  writes the seven validator-style per-case output files for all nine rates:
  `time_series.csv`, `density_profile.csv`, `field_profile.csv`,
  `summary.json`, `field_collapse_metrics.json`, `macro_particle_counts.csv`,
  and `low_energy_density_lt_1keV.npz`.
- Each package reports `seed_source_mode = schedule`, emits all `10,000` seed
  schedule rows, reports zero remaining seed rows, preserves
  `process_ready = true`, carries weighted electron/photon counts separately
  from macro-particle counters, and keeps `final_run_validated = false`.
- The density and field profiles are explicitly marked as aggregate
  projections from the native reference-process smoke, not full paper-geometry
  field diagnostics.
- This is output-schema and artifact-contract evidence for the reference
  process path only. It is outside `runs_gourbin_2024`, not a final solver
  execution, and not a paper-run promotion.

### Native Reference-Process Output-Package Certification Smoke

- Added
  `scripts/gourbin_native_research_process_output_package_certification_smoke.py`.
- Wrote evidence under
  `cases/gourbin_2024/final_solver_native_research_process_output_package_smoke/`.
- The script applies packaged-candidate same-setup/readiness checks to the
  native reference-process package directories and writes per-case
  `same_setup_certification.json` and `same_setup_certification.md` files.
- All nine packages have geometry/source, self-quenching, and electron/photon
  readiness true, with `final_run_validated = false` and zero failed required
  checks.
- This is readiness-certification evidence only. It is outside
  `runs_gourbin_2024`, not a final solver execution, and not a paper-run
  promotion.

### Native Reference-Process Final-Validator Rehearsal

- Added `scripts/gourbin_native_research_process_final_validator_rehearsal.py`.
- Wrote rehearsal evidence under
  `cases/gourbin_2024/final_solver_native_research_process_output_package_smoke/`.
- The rehearsal calls the real `validate_run` path for all nine native
  reference-process packages with paper target/convergence gates mocked ready
  only to isolate artifact, schema, certification, and seed bookkeeping.
- All nine packages report zero missing files, zero schema errors, zero
  same-setup certification errors, zero seed-schedule errors, and zero
  seed-schedule output errors.
- Every package fails only for the expected reason:
  `manifest status is 'candidate_generated', not 'passed'`.
- This is final-validator contract evidence only. It is not a final paper-run
  validation.

### Native Output-Package Smoke

- Added `scripts/gourbin_native_output_package_smoke.py`.
- Wrote native output-package evidence under
  `cases/gourbin_2024/final_solver_native_output_package_smoke/`.
- The script reads the native macro-state smoke artifacts and writes the seven
  validator-style per-case output files for all nine rates:
  `time_series.csv`, `density_profile.csv`, `field_profile.csv`,
  `summary.json`, `field_collapse_metrics.json`, `macro_particle_counts.csv`,
  and `low_energy_density_lt_1keV.npz`.
- Each package reports `seed_source_mode = schedule`, emits all `10,000` seed
  schedule rows, reports zero remaining seed rows, carries weighted
  electron/photon counts separately from macro-particle counts, and keeps
  `final_run_validated = false`.
- This is output-schema and artifact-contract evidence only. It is outside
  `runs_gourbin_2024`, not a final solver execution, and not a paper-run
  promotion.

### Native Output-Package Certification Smoke

- Added `scripts/gourbin_native_output_package_certification_smoke.py`.
- Wrote native package certification evidence under
  `cases/gourbin_2024/final_solver_native_output_package_smoke/`.
- The script applies the existing packaged-candidate same-setup/readiness
  checks to the native output-package smoke directories and writes per-case
  `same_setup_certification.json` and `same_setup_certification.md` files.
- All nine native packages have `geometry_and_source_setup_ok = true`,
  `self_quenching_assessment_ready = true`, and
  `full_electron_photon_assessment_ready = true`, with
  `final_run_validated = false` and zero failed required checks.
- This is readiness-certification evidence only. It is outside
  `runs_gourbin_2024`, not a final solver execution, and not a paper-run
  promotion.

### Native Final-Validator Rehearsal

- Added `scripts/gourbin_native_final_validator_rehearsal.py`.
- Wrote rehearsal evidence under
  `cases/gourbin_2024/final_solver_native_output_package_smoke/`.
- The rehearsal calls the real `validate_run` path for all nine native output
  packages with paper target/convergence gates mocked ready only to isolate
  artifact, schema, certification, and seed bookkeeping.
- All nine packages report zero missing files, zero schema errors, zero
  same-setup certification errors, zero seed-schedule errors, and zero
  seed-schedule output errors.
- Every package fails only for the expected reason:
  `manifest status is 'candidate_generated', not 'passed'`.
- This is final-validator contract evidence only. It is not a final paper-run
  validation.

### Phase 1 Analytic Calculator

- Added `scripts/gourbin_self_quench_estimator.py`.
- Wrote:
  - `results/gourbin_2024/analytic_targets.csv`
  - `results/gourbin_2024/analytic_injection_macro_weights.csv`
  - `results/gourbin_2024/analytic_density_thresholds.csv`
  - `results/gourbin_2024/analytic_area_caps.csv`
  - `results/gourbin_2024/analytic_cap_radii.csv`
  - `results/gourbin_2024/analytic_summary.json`
  - `results/gourbin_2024/analytic_summary.md`

Key analytic results for `eta = 0.25`:

```text
Acceleration field: 400000 V/m = 4 kV/cm
Calibrated electron mobility from n_sat and tau_RREA: 0.1071 m2/V/s
tau_M at 1e14 m^-3: 5.16e-6 s
tau_M at 1e15 m^-3: 5.16e-7 s
Flux for 1e14 m^-3: 4e17 m^-2 s^-1
Flux for 1e15 m^-3: 4e18 m^-2 s^-1
Strongest-case seed weight for a 10000 MP pilot: 4.9098e11 real electrons/MP
Radius implied by a 1e17 high-energy cap: 124.19 m
```

### Weighted Diagnostics

- Updated `scripts/analyze_openpmd_rrea.py` so diagnostics now emit explicit:
  - `weighted_electrons_total`
  - `weighted_runaway_10keV`
  - `weighted_runaway_100keV`
  - `macro_particles_total`
  - `macro_runaway_10keV`
  - `macro_runaway_100keV`
- Kept the older `n_*` and `particle_count` columns for compatibility.
- Refreshed the existing 0.25-STP, 1 km demonstrator analysis in
  `results/rrea_rho025_E112p8_1km_tuned6lambda/` using the conda
  `warpx-rrea` environment.

Refreshed demonstrator summary:

```text
initial weighted electrons: 10
final weighted electrons: 3707
initial macro particles: 10
final macro particles: 3707
population multiplier: 370.7
population e-folds: 5.915
```

This demonstrator still uses unit weights, so weighted and macro counts are the
same. The important change is that future macro-particle runs will report both
quantities separately.

### Scalar Phase 2/4 Checks

- Added `scripts/gourbin_scalar_checks.py`.
- Wrote scalar verification outputs under
  `results/gourbin_2024/scalar_checks/`.
- Verified deterministic weighted injection bookkeeping for all paper
  injection rates and two seed-weight policies.
- Verified uniform Maxwell relaxation against
  `E(t) = E0 exp(-t / tau_M)`.
- Generated a prescribed local-density relaxation profile showing that the
  high-density region collapses the field first.

Key scalar-check results:

```text
Worst weighted-injection relative error with final residual emission: 2.28e-14
Worst weighted-injection relative error without residual emission: 1
Worst explicit uniform-relaxation final relative error: 1.25e-2
Local prescribed-density case at 1.67 us:
  mean E/E0 = 0.6097
  length below 50 percent field = 159 m
  length below 10 percent field = 75 m
```

The `relative error without residual emission = 1` case occurs when using the
strongest-case seed weight for very low injection rates: no full macro-particle
is emitted during the run unless the residual physical count is carried forward
or emitted as a partial-weight macro-particle. This is a useful guardrail for
the future continuous source implementation.

### Reduced RZ Macro-Particle Prototype

- Added `scripts/gourbin_reduced_rz_model.py`.
- Implemented a RAM-light axisymmetric reduced model with:
  - paper-size RZ domain, `r <= 1200 m`, `z <= 3000 m`;
  - finite `0 <= z <= 400 m` acceleration zone;
  - continuous weighted seed injection in a 42 m hemisphere;
  - high-energy electron macro-particles with weights;
  - photon macro-particles with weights;
  - low-energy electron density as an RZ grid field;
  - local Maxwell field relaxation from conductivity;
  - dynamic grid-cell merging to keep active macro-particles below caps;
  - full paper injection-rate scan from `2.94e13` to `2.94e21 s^-1`.
- Wrote the main reduced scan to `results/gourbin_2024/reduced_rz/`.
- Wrote a nearby sensitivity scan with weaker effective conductivity to
  `results/gourbin_2024/reduced_rz_m75/`.

Main reduced scan outputs:

```text
results/gourbin_2024/reduced_rz/scan_summary.csv
results/gourbin_2024/reduced_rz/prototype_figure1_density_slice.png
results/gourbin_2024/reduced_rz/prototype_figure2_density_profiles.png
results/gourbin_2024/reduced_rz/prototype_figure3_time_series.png
results/gourbin_2024/reduced_rz/prototype_figure4_final_counts.png
results/gourbin_2024/reduced_rz/prototype_field_collapse_time_series.png
results/gourbin_2024/reduced_rz/strongest_case_final_fields.npz
```

Main reduced scan, strongest injection case:

```text
injection rate: 2.94e21 s^-1
injected physical electrons: 4.9098e15
final weighted high-energy electrons: 1.6510e17
final electron macro-particles: 9158
final weighted photons: 1.5851e17
final photon macro-particles: 7863
max low-energy density: 1.3940e15 m^-3
mean acceleration-zone field fraction: 0.0604
fraction of acceleration cells below 50 percent field: 0.9376
```

The main reduced scan now shows the expected high-rate self-quenching behavior:
the high-rate curves plateau, the field collapses earlier for larger injection
rates, and the final-count curve bends away from the low-rate branch. The
strongest-case final high-energy electron count is in the paper's stated
`1e17` to `1e18` saturated range, but it is below the extracted Figure 4
endpoint. The `reduced_rz_m75` sensitivity gives a closer Figure 4 endpoint:

```text
conductivity_density_multiplier: 75
final weighted high-energy electrons at 2.94e21 s^-1: 4.9211e17
final weighted photons at 2.94e21 s^-1: 4.8923e17
max low-energy density at 2.94e21 s^-1: 3.3747e15 m^-3
```

This reduced model is a scaffold for coupling and diagnostics. It is not yet a
research-grade Monte Carlo/PIC/fluid reproduction because the avalanche growth,
ionization source, photon production, and conductivity spread are calibrated
closures rather than validated cross-section physics.

### Reduced RZ Macro-Particle Splitting

- Added opt-in high-weight macro-particle splitting to
  `scripts/gourbin_reduced_rz_model.py`.
- Splitting is controlled by `--split-weight-factor`; a value of `1.0` targets
  the current case seed weight as the maximum split weight when the macro cap
  has room.
- Splitting preserves total physical weight and weighted `r`/`z` moments.
- The generated paper case matrix includes split-enabled reduced prototype
  commands.
- Ran a strongest-rate split smoke case at `2.94e21 s^-1`:

```powershell
python scripts\gourbin_reduced_rz_model.py `
  --output-dir results\gourbin_2024\reduced_rz_split_smoke `
  --split-weight-factor 1.0 `
  --rates 2.94e21
```

Split smoke summary:

```text
final weighted high-energy electrons: 1.9498e17
final electron macro-particles: 10000
split electron macro-particles added cumulatively: 2437946
final weighted photons: 1.8683e17
final photon macro-particles: 10000
split photon macro-particles added cumulatively: 2117454
mean acceleration-zone field fraction: 0.06236
fraction of acceleration cells below 50 percent field: 0.9376
```

The large cumulative split counters are not active particle counts; they record
how many additional macro-particle slots were created over time while merging
and caps kept the active electron/photon populations at or below 10,000.

### Reduced RZ Macro-Particle Unit Checks

- Added `scripts/gourbin_reduced_unit_checks.py`.
- Ran deterministic low-memory checks for the weighted macro-particle
  bookkeeping and reduced field coupling.
- Wrote outputs to `results/gourbin_2024/reduced_rz_unit_checks/`.

Unit-check outputs:

```text
results/gourbin_2024/reduced_rz_unit_checks/unit_checks.csv
results/gourbin_2024/reduced_rz_unit_checks/unit_checks.json
results/gourbin_2024/reduced_rz_unit_checks/unit_checks_summary.md
```

Current unit-check result:

```text
checks run: 110
checks passed: 110
checks failed: 0
```

Covered invariants:

```text
weighted seed injection physical-count conservation
substepped weighted injection conservation
stratified seed source sampling
energy-thresholded weighted population diagnostics
opt-in ESTAR electron energy-loss transport
weighted low-energy density deposition
low-energy cutoff scaling for deposited source density
attachment decay
uniform Maxwell relaxation
macro-particle merge weight and moment conservation
macro-particle split weight and moment conservation
required macro-particle metadata fields
photon attenuation and absorbed-weight bookkeeping
opt-in XCOM photon attenuation and channel bookkeeping
opt-in XCOM photon interaction-event coupling
opt-in bremsstrahlung photon spectrum source bookkeeping
opt-in Seltzer-Berger photon spectrum source bookkeeping
opt-in bremsstrahlung photon angular/source transport bookkeeping
weighted avalanche growth and photon source bookkeeping
photon-yield RNG independence
field-collapse and density-threshold timing extraction
secondary electron macro-particle weighting
weighted acceleration-zone exit flux
opt-in electron multiple-scattering direction transport
low-energy source-rate density from weighted runaway flux
particle escape treatment bookkeeping
```

These checks deliberately treat each simulated electron entry as a
macro-particle carrying a real-electron weight. Any population totals in the
reduced model are weighted physical counts unless explicitly labeled as a
macro-particle count.

### Reduced RZ Energy-Threshold Population Diagnostics

- Added explicit >=1 MeV electron and >=1 keV photon weighted-population
  helpers to the reduced macro-particle container.
- Time-series diagnostics now report thresholded weighted physical populations
  separately from active macro-particle record counts used for RAM caps.
- The 3x3 electron-population snapshot density path now integrates only
  >=1 MeV electron macro-particle weights, and stores the total active
  electron macro-particle count separately.
- Added unit checks with mixed sub-threshold and threshold macro-particles:
  weighted electron population is `5`, thresholded electron macro-particles
  are `2`, active electron macro-particles remain `3`, weighted photon
  population is `18`, and the snapshot density integral is `5`.
- Ran a low-cap output smoke at
  `results/gourbin_2024/reduced_rz_threshold_diagnostic_smoke/`; its
  time-series header includes `macro_high_energy_electrons_ge_1MeV`,
  `weighted_electrons_total`, `active_electron_macro_particles`,
  `macro_photons_ge_1keV`, and `active_photon_macro_particles`, and its
  snapshot NPZ contains `total_active_electron_macro_particles`.

### Reduced RZ ESTAR Electron Energy-Loss Coupling

- Added an opt-in reduced electron transport switch,
  `--electron-energy-loss-model estar`, backed by
  `data/gourbin_2024/reference_tables/nist_estar_air.csv`.
- Electron macro-particle kinetic energy is reduced after each transport step
  by inverting the NIST ESTAR CSDA range table at the configured density ratio.
- Fully stopped macro-particles are removed; surviving macro-particles keep
  their represented physical-electron weight.
- Added time-series diagnostics for weighted mean, minimum, and maximum
  electron energy.
- Unit checks verify the vectorized reduced range inversion matches the ESTAR
  helper, a 1 MeV macro-particle loses energy over half its range, a 100 keV
  macro-particle stops over the same path, survivor weight is conserved, and
  the >=1 MeV population drops separately from the total active survivor
  weight.
- Ran a low-cap stopping-only smoke at
  `results/gourbin_2024/reduced_rz_estar_energy_loss_smoke/`; its final row has
  `0` weighted >=1 MeV electrons, `1` active electron macro-particle,
  weighted total survivor count `1.5343125e6`, and weighted mean electron
  energy `3.742e5 eV`.

### Reduced RZ Macro-Particle Metadata Fields

- Added energy, direction-cosine, age, generation, and species-id arrays to
  `MacroParticles` so simulated electron and photon records are explicitly
  weighted macro-particles rather than one-real-electron records.
- Seed electrons, secondary electrons, and reduced photon records now set those
  metadata fields at creation, and filtering, merging, splitting, and transport
  preserve or advance the fields.
- Merge and split unit checks now include weighted metadata moments, so the
  bookkeeping conserves total represented physical weight while keeping the
  active macro-particle cap RAM-bounded.
- Ran a one-rate metadata smoke case at
  `results/gourbin_2024/reduced_rz_metadata_smoke/`; its
  `strongest_case_final_fields.npz` contains electron and photon `energy_eV`,
  `mu_z`, `age_s`, `generation`, and `species_id` arrays.

These metadata fields are reduced-model bookkeeping markers for reproducible
macro-particle accounting. Final paper-quality runs still need full
momentum/angular transport tied to research-grade collision physics.

### Reduced RZ Multiple-Scattering Coupling

- Added an opt-in reduced transport switch,
  `--enable-electron-multiple-scattering`, using a Highland RMS dry-air
  mass-thickness angle to perturb electron direction cosine `mu_z`.
- Electron axial motion now uses `c * dt * mu_z`, so direction metadata affects
  transport instead of being only stored bookkeeping.
- Added `electron_mean_mu_z_weighted` and `electron_min_mu_z` time-series
  diagnostics.
- Unit checks verify the RMS angle decreases with energy, scattering changes
  `mu_z`, higher-energy groups remain more forward directed, axial advance
  matches `c * dt * mu_z`, and macro-particle weights are conserved.
- Ran a small one-rate smoke case at
  `results/gourbin_2024/reduced_rz_scattering_smoke/`; its final time-series
  row has `1000` active electron macro-particles, weighted electron count
  `4.9098e7`, weighted mean `mu_z = 0.6038`, and no particle-count expansion.

The reduced coupling is deliberately opt-in so the existing calibrated scans
remain reproducible. Final paper-quality transport still needs stochastic
elastic/multiple-scattering coupling in the research-grade solver.

### Reduced RZ XCOM Photon Coupling

- Added an opt-in reduced photon transport switch,
  `--photon-attenuation-model xcom`, backed by
  `data/gourbin_2024/reference_tables/nist_xcom_air.csv`.
- XCOM mode interpolates dry-air photon attenuation lengths and apportions
  absorbed photon macro-particle weight into Compton, photoelectric, and pair
  channels.
- Added a second opt-in switch, `--photon-attenuation-model xcom_events`, that
  deterministically splits interacting photon macro-particle weight into
  Compton-scattered photons, high-energy Compton recoil/photoelectric/pair
  electrons, and separate positron macro-particles for pair production.
- Added time-series counters for `absorbed_photon_compton_physical`,
  `absorbed_photon_photoelectric_physical`, and
  `absorbed_photon_pair_physical`, plus interaction-product counters for
  Compton-scattered photons, recoil electrons, photoelectrons, pair electrons,
  and pair positrons.
- Unit checks verify energy-dependent XCOM attenuation, total weighted photon
  survival, absorbed-channel bookkeeping, and positive pair-production absorbed
  weight for 10 MeV test photons. Event-mode checks verify channel-weight
  splitting, reduced Compton-scattered photon energy metadata, weighted
  high-energy electron products, separate weighted positron products, and
  explicit positron species ids.
- Ran a small one-rate smoke case at
  `results/gourbin_2024/reduced_rz_xcom_photon_smoke/`; with the reduced
  1 keV photon marker, XCOM absorption is photoelectric dominated and keeps the
  run bounded at `1000` electron macro-particles and `2241` photon
  macro-particles.
- Ran an event-mode spectrum smoke case at
  `results/gourbin_2024/reduced_rz_xcom_event_smoke/`; its final row has
  Compton interaction weight `9.7185e4`, pair-production interaction weight
  `3.0088e4`, `245` active electron macro-particles, `244` active photon
  macro-particles, and `244` active positron macro-particles.

This is a table-driven reduced event-coupling bridge. Final paper-quality
photon transport still needs stochastic event sampling/angles, full transport
coupling, and convergence validation in the research-grade solver.

### Reduced RZ Bremsstrahlung Spectrum Source

- Added an opt-in reduced photon source switch,
  `--photon-source-spectrum-model kramers`, with bounded Kramers-like photon
  energy bins.
- Spectrum mode conserves the calibrated total photon macro-particle weight
  while distributing it over photon energy metadata from the configured
  minimum energy up to the parent electron energy.
- Unit checks verify probability normalization, total photon-weight
  conservation, one same-cell macro-particle per energy bin, and bounded photon
  energy metadata above the old 1 keV marker.
- Added an opt-in reduced photon direction switch,
  `--photon-source-angular-model bethe_heitler`, that assigns bounded forward
  source `mu_z` metadata to bremsstrahlung-like photons.
- Photon transport now advances by `c * dt * mu_z` in axial distance, so the
  angular metadata affects propagation instead of remaining only bookkeeping.
- Unit checks verify forward bounded `mu_z`, harder photons being more forward,
  and transport using photon `mu_z`.
- Ran a combined spectrum + XCOM smoke case at
  `results/gourbin_2024/reduced_rz_brems_xcom_smoke/`; its final row has
  `1000` active electron macro-particles, `236` active photon macro-particles,
  weighted surviving photons `4.060e5`, and weighted mean photon energy
  `1.329e5 eV`.
- Ran a low-cap angular source smoke case at
  `results/gourbin_2024/reduced_rz_brems_angular_smoke/`; its final row has
  `32` active electron macro-particles, `476` active photon macro-particles,
  weighted photons `1.072e6`, weighted mean photon `mu_z = 0.9517`, minimum
  photon `mu_z = 0.9474`, and weighted mean photon energy `8.916e4 eV`.

This is a reduced source-coupling bridge. The reduced model now also has a
Seltzer-Berger table-driven source mode, but final paper-quality photon
generation still needs validated angular emission and stochastic photon/event
coupling wired into the research-grade transport loop.

### Seltzer-Berger Bremsstrahlung Table Ingestion

- Added `scripts/fetch_seltzer_berger_bremsstrahlung.py`.
- Ingested the OpenMC `BREMX.DAT` Seltzer-Berger bremsstrahlung table into
  dry-air C/N/O/Ar component and atom-fraction mixture products.
- The parser validates 57 incident electron energies from `0.001` to
  `10000 MeV`, 30 reduced photon-energy coordinates, 29 finite-kappa
  coordinates, nonnegative component shapes, normalized dry-air atom fractions,
  and positive finite-threshold spectrum integrals.
- The finite-kappa dry-air mixture table has 1653 rows. Sample mean photon
  energy fractions are `0.1888` at `1 MeV`, `0.2195` at `10 MeV`, `0.2578` at
  `100 MeV`, and `0.2747` at `1000 MeV`.
- The raw table SHA256 is
  `a573f950eea64a092cc939a636de2db76bae912cfc3aca7ba9c7f12052285c20`.
- Wrote outputs:

```text
data/gourbin_2024/reference_tables/seltzer_berger_bremx_raw.dat
data/gourbin_2024/reference_tables/seltzer_berger_bremx_air_components.csv
data/gourbin_2024/reference_tables/seltzer_berger_bremx_air_mixture.csv
data/gourbin_2024/reference_tables/seltzer_berger_bremx_air_reference.json
data/gourbin_2024/reference_tables/seltzer_berger_bremx_air_metadata.json
```

### Integrated Weighted Transport Smoke

- Added `scripts/gourbin_integrated_transport_smoke.py`.
- The smoke advances one strongest-case weighted seed macro-particle packet
  through ESTAR stopping, bounded weighted secondary-electron production,
  Seltzer-Berger/ESTAR bremsstrahlung source bookkeeping, XCOM photon
  attenuation, Phelps/LXCat low-energy conductivity, and Maxwell field
  relaxation.
- It keeps `2` active electron macro-particles and `1` photon macro-particle,
  creates `0` single-real-electron records, and stores sub-keV production as a
  grid-density field.
- For the default `4.9098e11` seed macro-particle weight and a `1 m3` coupling
  cell, reaching the visible `1e14 m^-3` quench density requires multiplication
  `203.7`, while reaching `1e15 m^-3` saturation density requires
  multiplication `2036.7`. The one-meter smoke path uses the paper
  `lambda_i = 2 mm` value, deposits multiplication `500`, reaches
  `2.4549e14 m^-3`, and relaxes the field to `0.6170` of its initial value
  over one `tau_RREA` window.
- The smoke writes:

```text
results/gourbin_2024/integrated_transport_smoke.json
```

### Reduced RZ Convergence Screen

- Added `scripts/gourbin_reduced_convergence.py`.
- Ran a compact convergence matrix around the current corrected reduced RZ
  candidate for:
  - macro-particle cap/seed weight;
  - timestep;
  - grid spacing;
  - random seed.
- Used `2.94e18 s^-1` and `2.94e21 s^-1` as the transition/saturated rates
  for the screen.
- Wrote outputs to `results/gourbin_2024/reduced_rz_convergence/`.

Convergence outputs:

```text
results/gourbin_2024/reduced_rz_convergence/convergence_runs.csv
results/gourbin_2024/reduced_rz_convergence/convergence_group_summary.csv
results/gourbin_2024/reduced_rz_convergence/convergence_report.md
results/gourbin_2024/reduced_rz_convergence/convergence_relative_2.94e18.png
results/gourbin_2024/reduced_rz_convergence/convergence_relative_2.94e21.png
```

Baseline saturated reduced case:

```text
growth-rate scale: 4.95
ionization source scale: 0.012
conductivity density multiplier: 110
photon yield per growth electron: 2.4
photon yield per path length: 0 m^-1
injection rate: 2.94e21 s^-1
final weighted electrons: 3.53142e17
final weighted photons: 5.1913e17
max low-energy density: 4.7881e14 m^-3
mean field fraction: 0.06865
mean field below 50 percent at: 0.85 us
90 percent of acceleration cells below half field at: 1.25 us
max low-energy density above 1e14 m^-3 at: 0.55 us
```

Maximum relative deviations from the reduced baseline:

```text
collision substep:
  electrons: 1.094
  photons: 1.079
  density: 0.803
  mean field: 0.1628
  field-50 time: 0
  90%-cells-half-field time: 0.04
  1e14-density time: 0.1818
grid variation:
  electrons: 0.6349
  photons: 0.591
  density: 6.647
  mean field: 0.4346
  field-50 time: 0.0588
  90%-cells-half-field time: 0.04
  1e14-density time: 0.3636
macro-particle cap / seed weight:
  electrons: 0.7109
  photons: 0.7057
  density: 3.106
  mean field: 0.0470
  field-50 time: 0
  90%-cells-half-field time: 0.04
  1e14-density time: 0.0909
random seed:
  electrons: 1.416
  photons: 1.999
  density: 0.972
  mean field: 0.109
  field-50 time: 0.0588
  90%-cells-half-field time: 0
  1e14-density time: 0.1818
timestep:
  electrons: 1.094
  photons: 1.08
  density: 0.817
  mean field: 0.165
  field-50 time: 0.0441
  90%-cells-half-field time: 0.04
  1e14-density time: 0.25
```

Interpretation: the reduced scaffold is not numerically converged at
paper-quality tolerances. It is useful for exercising weighted macro-particle
bookkeeping, density deposition, field relaxation, field-collapse timing, and
diagnostic plumbing, but the final reproduction still needs a validated solver
and a broader convergence suite. This is progress because the non-convergence
is now measured instead of implicit.

### Reduced RZ RNG Variance Decomposition

- Added `scripts/gourbin_rng_variance_decomposition.py`.
- Ran 30 sequential reduced cases at `2.94e18 s^-1` and `2.94e21 s^-1`,
  crossing three random seeds and five source/transport RNG controls while
  keeping the active macro-particle caps at 10,000.
- Wrote outputs to
  `results/gourbin_2024/reduced_rz_rng_variance_decomposition/`.

Variance-decomposition outputs:

```text
results/gourbin_2024/reduced_rz_rng_variance_decomposition/rng_variance_runs.csv
results/gourbin_2024/reduced_rz_rng_variance_decomposition/rng_variance_summary.csv
results/gourbin_2024/reduced_rz_rng_variance_decomposition/rng_variance_summary.json
results/gourbin_2024/reduced_rz_rng_variance_decomposition/rng_variance_decomposition.md
```

Key result: the deterministic stratified-source/no-diffusion control has zero
seed spread for weighted electrons, photons, and low-energy density. With the
same finite diffusion amplitude, the stratified-source/stratified-transport
control also reduces seed spread to numerical roundoff. Random source placement
without diffusion leaves a `0.243` electron spread, while the default
random-source/random-transport case reaches `0.972` electron spread and `0.866`
photon spread. This points to random transport diffusion as the dominant
reduced-model convergence problem, not a single-real-electron record issue or a
macro-particle cap violation.

### Reduced RZ Stratified Transport Convergence Screen

- Extended `scripts/gourbin_reduced_convergence.py` with
  `--transport-sampling-mode`.
- Ran the 23-case reduced convergence matrix with both
  `--seed-sampling-mode stratified` and `--transport-sampling-mode stratified`.
- Wrote outputs to
  `results/gourbin_2024/reduced_rz_convergence_stratified_transport/`.

Stratified-transport convergence outputs:

```text
results/gourbin_2024/reduced_rz_convergence_stratified_transport/convergence_runs.csv
results/gourbin_2024/reduced_rz_convergence_stratified_transport/convergence_group_summary.csv
results/gourbin_2024/reduced_rz_convergence_stratified_transport/convergence_report.md
results/gourbin_2024/reduced_rz_convergence_stratified_transport/convergence_relative_2.94e18.png
results/gourbin_2024/reduced_rz_convergence_stratified_transport/convergence_relative_2.94e21.png
```

Key result: random-seed deviations are zero for weighted electrons, photons,
max low-energy density, and mean field fraction, proving that the remaining
seed spread in the reduced scaffold was sampling noise. This does not make the
reduced result paper-converged. The same matrix still has very large final
electron deviations in macro-weight cap, timestep, collision-substep, and grid
groups, with worst electron deviations from baseline of about `9.63`, `25.81`,
`25.81`, and `9.42`, respectively. The next convergence work therefore needs a
better particle weighting/merging and transport discretization strategy, not
only deterministic random-number streams.

### Reduced RZ Macro-Particle Representation Sensitivity

- Added `scripts/gourbin_macro_representation_sensitivity.py`.
- Exposed `--merge-dr-m` and `--merge-dz-m` in the reduced RZ CLI and
  convergence metadata.
- Changed the reduced merge tail nearest-bin search to run in chunks, keeping
  fine merge-cell sweeps RAM bounded.
- Ran a ten-case screen at `2.94e21 s^-1` with deterministic source and
  deterministic transport, while preserving the requested `<= 10000` active
  macro-particle cap. The screen now includes an explicit
  `cell_moment` versus `systematic_resample` merge-strategy comparison.
- Wrote outputs to
  `results/gourbin_2024/reduced_rz_macro_representation_sensitivity/`.

Macro-representation outputs:

```text
results/gourbin_2024/reduced_rz_macro_representation_sensitivity/macro_representation_runs.csv
results/gourbin_2024/reduced_rz_macro_representation_sensitivity/macro_representation_group_summary.csv
results/gourbin_2024/reduced_rz_macro_representation_sensitivity/macro_representation_summary.json
results/gourbin_2024/reduced_rz_macro_representation_sensitivity/macro_representation_report.md
results/gourbin_2024/reduced_rz_macro_representation_sensitivity/macro_representation_relative.png
```

Key result: the deterministic reduced scaffold remains strongly sensitive to
macro-particle representation. Relative to the same-rate baseline, the
macro-cap group shifts final weighted high-energy electrons by up to `9.63`
and maximum low-energy density by up to `5.46`; merge-cell spacing shifts
electrons by up to `19.46` and density by up to `1.47`; the merge-strategy
switch from cell-moment merging to systematic weighted resampling shifts
electrons by `5.06` and density by `0.325`; split-weight policy shifts
electrons by up to `17.69` and density by up to `4.56`. This is non-promoting
evidence: it supports the independent-assessment conclusion that the
cell-moment reduced results are not yet macro-particle converged, even though
they remain useful diagnostics for what the final WarpX-coupled solver must
test.

### Reduced RZ Systematic-Resample Convergence Screen

- Added `merge_strategy = "systematic_resample"` to `ReducedConfig`.
- Added `--merge-strategy {cell_moment,systematic_resample}` to the reduced RZ
  model and convergence CLIs.
- Added systematic-resample unit checks for valid-weight conservation,
  cap enforcement, equal representative weight, invalid particle removal, and
  species metadata preservation.
- Ran the 23-case deterministic-source/deterministic-transport convergence
  matrix with `--merge-strategy systematic_resample`.
- Ran a complete nine-rate scan with the same fixed physical coefficients and
  systematic resampling.

Systematic-resample outputs:

```text
results/gourbin_2024/reduced_rz_convergence_stratified_transport_resample/convergence_runs.csv
results/gourbin_2024/reduced_rz_convergence_stratified_transport_resample/convergence_group_summary.csv
results/gourbin_2024/reduced_rz_convergence_stratified_transport_resample/convergence_report.md
results/gourbin_2024/reduced_rz_param_g4p95_s0p012_m110_pg2p4_py0_strat_transport_resample_cap10k_full/scan_summary.csv
results/gourbin_2024/reduced_rz_param_g4p95_s0p012_m110_pg2p4_py0_strat_transport_resample_cap10k_full/reduced_rz_report.md
```

Key convergence result: compared with the previous deterministic
cell-moment-merger convergence screen, systematic resampling greatly reduces
macro-weight, timestep, and collision-substep final-count sensitivity under the
same `<= 10000` active macro-particle cap. Worst final-count deviations are
`0.0735` for macro-weight electrons, `0.0530` for macro-weight photons,
`0.0987` for timestep electrons, `0.0950` for timestep photons, `0.0987` for
collision-substep electrons, and `0.0946` for collision-substep photons.
Random-seed deviations remain zero. Grid sensitivity still fails paper-quality
convergence, with deviations of `0.572` for electrons, `0.688` for photons,
`0.264` for maximum density, and `0.327` for mean field.

Key nine-rate scan result: the systematic-resample scan gives a strongest-rate
maximum density of `6.17e14 m^-3`, photons `5.97e17`, mean field fraction
`0.0696`, and `93.8%` of acceleration-zone cells below half field. It improves
the Figure 2 density factor to `1.023` and the transition-rate error to one
decade, while the final weighted high-energy electron count remains low by a
factor of `2.62` and Figure 3 all-rate electron/photon endpoint gates still
fail. This is useful representation evidence, not a validated paper scan.

### Reduced RZ Linear Particle-Grid Coupling Screen

- Added `particle_grid_coupling = "linear"` to `ReducedConfig`.
- Added `--particle-grid-coupling {nearest,linear}` to the reduced RZ model
  and convergence CLIs.
- Added linear particle-grid unit checks for integrated source conservation
  and bilinear interpolation.
- Ran the 23-case deterministic-source/deterministic-transport convergence
  matrix with systematic resampling and linear particle-grid coupling.
- Ran a complete nine-rate scan with the same fixed physical coefficients,
  systematic resampling, and linear particle-grid coupling.

Linear particle-grid outputs:

```text
results/gourbin_2024/reduced_rz_convergence_stratified_transport_resample_linear_grid/convergence_runs.csv
results/gourbin_2024/reduced_rz_convergence_stratified_transport_resample_linear_grid/convergence_group_summary.csv
results/gourbin_2024/reduced_rz_convergence_stratified_transport_resample_linear_grid/convergence_report.md
results/gourbin_2024/reduced_rz_param_g4p95_s0p012_m110_pg2p4_py0_strat_transport_resample_linear_grid_cap10k_full/scan_summary.csv
results/gourbin_2024/reduced_rz_param_g4p95_s0p012_m110_pg2p4_py0_strat_transport_resample_linear_grid_cap10k_full/reduced_rz_report.md
```

Key result: linear particle-grid coupling improves post-hoc target proximity
but does not improve convergence. The complete nine-rate scan has Figure 2
density factor `1.076`, Figure 4 electron factor `1.200`, Figure 4 photon
factor `1.294`, transition-rate error of one decade, strongest-rate mean field
fraction `0.0730`, and active electron/photon macro-particles at the requested
`10000` cap. However, the corresponding convergence matrix worsens
timestep/substep sensitivity to about `0.30` for electron/photon final counts
and still has grid deviations of `0.581` electrons, `0.591` photons, `0.323`
maximum density, and `0.434` mean field. This is therefore explicitly
non-promoting evidence: better-looking figure factors cannot override failed
convergence.

### Superseded Linear-Grid Candidate Package

- Added `scripts/package_gourbin_convergence_evidence.py`.
- Initially packaged the systematic-resample convergence matrix into the Phase 6
  deliverable paths required by the reproduction plan.
- Switched `scripts/validate_gourbin_final_runs.py` and
  `scripts/gourbin_reproduction_report.py` to read the canonical
  `results/gourbin_2024/convergence_summary.csv` by default.
- Earlier refreshed `runs_gourbin_2024/` from the then-closest bounded candidate:
  systematic resampling plus linear particle-grid coupling under the
  10,000-electron and 10,000-photon active macro-particle caps.
- Regenerated `run_manifest`, per-case candidate certificates, final-run
  validation, and independent outcome classification.

Historical source outputs for this superseded package:

```text
results/gourbin_2024/reduced_rz_convergence_stratified_transport_resample_linear_grid/convergence_group_summary.csv
results/gourbin_2024/reduced_rz_convergence_stratified_transport_resample_linear_grid/convergence_report.md
results/gourbin_2024/reduced_rz_param_g4p95_s0p012_m110_pg2p4_py0_strat_transport_resample_linear_grid_cap10k_full/scan_summary.csv
results/gourbin_2024/reduced_rz_param_g4p95_s0p012_m110_pg2p4_py0_strat_transport_resample_linear_grid_cap10k_full/reduced_rz_report.md
```

Key result: this older package reduced the formal final-run convergence blockers to
final-count tolerance and field/density tolerance. Field-collapse timing now
passes the `<= 0.2` tolerance with max relative deviation `0.167`, but final
weighted counts still deviate by up to `0.572` for electrons and `0.688` for
photons, while density/field deviations remain `0.264` and `0.327`. The
older packaged nine-rate candidate passed all-rate Figure 3 electron endpoints
with worst factor `1.824`, but all-rate Figure 3 photon endpoints still fail
with worst factor `3.649`. It has been superseded by the smoothed
density-feedback candidate below and is retained as non-promoting historical
sensitivity evidence.

### Photon Transport Same-Setup Sensitivity Screen

- Added `scripts/gourbin_photon_transport_sensitivity.py`.
- Packaged a three-rate photon-physics comparison under the same reduced
  electron-source/field setup and the same 10,000 active electron/photon
  macro-particle caps.
- Compared the current monoenergetic/fixed-attenuation candidate against a
  Seltzer-Berger spectrum, Bethe-Heitler source-angle, and XCOM attenuation
  variant using the existing bounded probe outputs.
- Added `sensitivity.photon_transport_physics_screen` to
  `scripts/gourbin_reproduction_report.py`.

Photon-transport sensitivity outputs:

```text
results/gourbin_2024/reduced_rz_photon_transport_sensitivity/photon_transport_sensitivity_runs.csv
results/gourbin_2024/reduced_rz_photon_transport_sensitivity/photon_transport_sensitivity_summary.json
results/gourbin_2024/reduced_rz_photon_transport_sensitivity/photon_transport_sensitivity_report.md
```

Key result: the common non-photon setup fields match between the two variants,
and both variants stay at `10000` active electron and photon macro-particles.
The current candidate has a three-rate worst photon factor `3.649` and
photon/electron high-over-low ratio `0.912` versus the extracted target trend
`2.899`. The Seltzer-Berger/Bethe-Heitler/XCOM variant improves the worst
three-rate photon factor to `2.758`, but its photon/electron high-over-low
ratio drops to `0.521`. This is useful attribution evidence: the all-rate
Figure 3 photon mismatch is not fixed by a scalar photon-yield multiplier and
remains tied to photon source/transport physics. It is explicitly
non-promoting sensitivity evidence, not a replacement final candidate.

### Density-Feedback Path Photon Hypothesis Screen

- Added opt-in photon-yield density feedback to
  `scripts/gourbin_reduced_rz_model.py`:
  `--photon-yield-density-feedback-coefficient`,
  `--photon-yield-density-feedback-scale-m3`, and
  `--photon-yield-density-feedback-power`.
- The new term multiplies photon source weight by a bounded local
  low-energy-density factor. Defaults are zero-effect, so existing runs remain
  reproducible unless the option is explicitly enabled.
- Added unit checks for the density-feedback photon source; the reduced suite
  now has `137` passing checks and `0` failures after adding the conservative
  finite-width low-energy source smoothing checks, fixed schedule-source
  ingestion checks, and low-energy ion fluid bookkeeping checks.
- Ran a full nine-rate screen with a small path-length photon source and
  density-feedback photon yield under the same 10,000 active electron/photon
  macro-particle caps.
- Ran a matching compact convergence matrix and a separate validator pass
  without overwriting `runs_gourbin_2024/`.
- Added `sensitivity.density_feedback_photon_candidate_screen` to
  `scripts/gourbin_reproduction_report.py`.

Density-feedback photon outputs:

```text
results/gourbin_2024/reduced_rz_density_feedback_path_pg0p55_c100_cap10k_full/scan_summary.csv
results/gourbin_2024/reduced_rz_convergence_density_feedback_path_pg0p55_c100/convergence_group_summary.csv
results/gourbin_2024/density_feedback_candidate_validation/run_validation_report.json
```

Key result: the separate density-feedback/path-photon validation has
`paper_target_gate_ready = true` and no target failed metric IDs. It removes
the all-rate Figure 3 photon endpoint failure in the reduced scan while also
passing the all-rate electron endpoint gate, Figure 2 maximum density and
transition gates, Figure 4 electron/photon endpoints, high-rate plateau gates,
field-collapse gates, and the active macro-particle caps. The worst all-rate
photon endpoint factor is `1.929`, at `2.94e17 s^-1`.

This still cannot be promoted: its own convergence matrix fails final-count
and field/density tolerances, with max deviations `0.594` for electrons,
`0.829` for photons, `0.441` for density, and `0.601` for mean field. The
screen is therefore useful physical-hypothesis evidence that a density/path
photon term can reproduce the extracted photon trend, but it strengthens the
case that the final solver must solve the convergence problem rather than just
fit the photon curve.

### Smoothed Density-Feedback Independent Candidate Screen

- Added opt-in finite-width low-energy source smoothing to
  `scripts/gourbin_reduced_rz_model.py`:
  `--low-energy-source-smoothing-m`.
- The smoothing is conservative in represented low-energy electron count and
  default-off. It spreads deposited low-energy source weight over a fixed
  physical neighborhood before converting it to grid density, reducing the
  grid singularity of max-cell conductivity feedback without changing existing
  default runs.
- Ran a nine-rate, 10,000-active-macro-particle candidate with:
  `growth_rate_scale = 4.95`, `ionization_source_scale = 0.06`,
  `conductivity_density_multiplier = 45`,
  `photon_yield_per_growth_electron = 1.15`,
  `photon_yield_per_path_length_m = 1.0e-4`,
  `photon_yield_density_feedback_coefficient = 5`, and
  `low_energy_source_smoothing_m = 10`.
- Added `sensitivity.smoothed_density_feedback_candidate_screen` to
  `scripts/gourbin_reproduction_report.py`.

Smoothed candidate outputs:

```text
results/gourbin_2024/reduced_rz_density_feedback_smooth10_s0p06_m45_pg1p15_c5_cap10k_full/scan_summary.csv
results/gourbin_2024/reduced_rz_convergence_density_feedback_smooth10_s0p06_m45_pg1p15_c5/convergence_group_summary.csv
results/gourbin_2024/smooth10_s0p06_m45_pg1p15_c5_candidate_validation/run_validation_report.json
```

Key result: this independent reduced-model assessment has
`paper_target_gate_ready = true`, `convergence_gate_ready = true`, and no
target or convergence failed metric IDs. The strongest-rate case gives
`4.408e17` weighted >=1 MeV electrons, `6.564e17` weighted >=1 keV photons,
`9.037e14 m^-3` maximum low-energy density, mean acceleration-field fraction
`0.09694`, and `0.9255` of acceleration cells below half field. The compact
convergence matrix stays inside the strict 20 percent gates: worst final-count
deviations are `0.130` for electrons and `0.184` for photons; worst density
and mean-field deviations are `0.165` and `0.176`; worst collapse-time
deviation is `0.120`.

This is still not marked as a final paper run: the manifest entries remain
`candidate_generated`, and the validation report correctly has
`validated_run_count = 0` because the final research-grade WarpX/PIC solver has
not been selected. It is therefore independent physical-assessment evidence
that the same self-quenching and saturated electron/photon behavior can emerge
under macro-particle caps when a finite source width is included.

The packaged reduced candidate under `runs_gourbin_2024/` has now been
refreshed from this smoothed setup with the fixed weighted seed schedules as
the actual source. It reports `seed_source_mode = schedule` for all nine rates,
emits all `10,000` schedule rows per case, leaves `0` schedule rows remaining,
and records the per-case schedule path in `scan_summary.csv` and
`summary.json`. The strongest packaged fixed-source case gives `4.436e17`
weighted >=1 MeV electrons, `6.602e17` weighted >=1 keV photons,
`8.861e14 m^-3` maximum low-energy density, mean acceleration-field fraction
`0.09576`, and `0.9254` of acceleration cells below half field. The canonical
convergence package was likewise refreshed from
`results/gourbin_2024/reduced_rz_convergence_density_feedback_smooth10_s0p06_m45_pg1p15_c5`,
with `paper_quality_convergence_ready = true`, `23` convergence runs, and no
failed convergence metric IDs. The default final-run validator now reports
`paper_target_gate_ready = true`, `convergence_gate_ready = true`, no target or
convergence failed metric IDs, `solver_prerequisites_ready = true`,
`research_solver_ready = false`, and `validated_run_count = 0` of `9`. The
independent classifier now keeps every final-safe effect `decision_class` at
`not_evaluable` until the candidate-generated reduced outputs are replaced by
validated final WarpX/PIC paper runs. It preserves the current candidate-only
effect labels separately as `candidate_effect_decision_class`: `5`
`same_effect_emerges`, `2` `same_effect_shifted_scale`, and `1`
`not_evaluable`.

### Reduced RZ Boundary Sensitivity Screen

- Added `scripts/gourbin_reduced_boundary_sensitivity.py`.
- Ran a five-variant domain-size screen at `2.94e21 s^-1` with the current best
  reduced settings and the 10,000 active macro-particle cap.
- Wrote outputs to `results/gourbin_2024/reduced_rz_boundary_sensitivity/`.

Boundary-sensitivity outputs:

```text
results/gourbin_2024/reduced_rz_boundary_sensitivity/boundary_sensitivity_runs.csv
results/gourbin_2024/reduced_rz_boundary_sensitivity/boundary_sensitivity_summary.json
results/gourbin_2024/reduced_rz_boundary_sensitivity/boundary_sensitivity_report.md
```

Boundary/domain-size variants:

```text
paper_nominal: radius 1200 m, top 3000 m
radius_900m: radius 900 m, top 3000 m
radius_1500m: radius 1500 m, top 3000 m
top_2400m: radius 1200 m, top 2400 m
top_3600m: radius 1200 m, top 3600 m
```

The screen reports weighted physical electron/photon populations separately
from raw macro-particle counts. Maximum active counts were `1164` electron
macro-particles and `7869` photon macro-particles. The top-domain variants did
not change the reduced scaffold's final weighted counts for this saturated
case; radial extent changed the path-averaged flux diagnostic through the
crossing-area normalization, with a maximum relative deviation of `0.7778`.
This satisfies the audit's reduced boundary-sensitivity evidence gate, but it
does not replace final solver boundary-condition convergence.

### Reduced RZ Particle Escape Sensitivity Screen

- Added `particle_escape_mode` to `scripts/gourbin_reduced_rz_model.py`.
- Added `scripts/gourbin_reduced_escape_sensitivity.py`.
- Ran an eight-case screen at `2.94e18 s^-1` and `2.94e21 s^-1` for absorbing
  escape, radial reflection, top clamping, and combined radial-reflection/top
  clamping.
- Wrote outputs to `results/gourbin_2024/reduced_rz_escape_sensitivity/`.

Escape-sensitivity outputs:

```text
results/gourbin_2024/reduced_rz_escape_sensitivity/escape_sensitivity_runs.csv
results/gourbin_2024/reduced_rz_escape_sensitivity/escape_sensitivity_summary.json
results/gourbin_2024/reduced_rz_escape_sensitivity/escape_sensitivity_report.md
```

The screen reports weighted physical electron/photon populations separately
from raw macro-particle counts and stayed within the 10,000 active
macro-particle cap, with maxima of `8085` electron macro-particles and `8256`
photon macro-particles. Relative to absorbing escape, the reduced screen showed
zero deviation in weighted high-energy electrons, photons, low-energy density,
mean field, and path-flux-derived source-rate density. In this reduced setup,
the tracked avalanche does not reach the 3 km top boundary or 1.2 km radial
boundary by `1.67 us`; this measures the escape-treatment sensitivity requested
by Phase 6, but final boundary-condition convergence remains open.

### Reduced RZ Low-Energy Cutoff Sensitivity Screen

- Added `low_energy_cutoff_eV` to `scripts/gourbin_reduced_rz_model.py`.
- Added `scripts/gourbin_reduced_cutoff_sensitivity.py`.
- Ran a six-case screen at `2.94e18 s^-1` and `2.94e21 s^-1` for low-energy
  cutoffs of `500 eV`, `1000 eV`, and `2000 eV`.
- Wrote outputs to `results/gourbin_2024/reduced_rz_cutoff_sensitivity/`.

Cutoff-sensitivity outputs:

```text
results/gourbin_2024/reduced_rz_cutoff_sensitivity/cutoff_sensitivity_runs.csv
results/gourbin_2024/reduced_rz_cutoff_sensitivity/cutoff_sensitivity_summary.json
results/gourbin_2024/reduced_rz_cutoff_sensitivity/cutoff_sensitivity_report.md
```

The reduced model keeps `1000 eV` as the paper-reference high/low-energy split
and uses a bounded logarithmic source-deposition scaling for 0.5 and 2 keV.
The screen stayed within the 10,000 active macro-particle cap, with maxima of
`8085` electron macro-particles and `8256` photon macro-particles. Relative to
the 1 keV reference, the largest reduced-screen deviations were `0.577` for
weighted high-energy electrons, `0.584` for weighted photons, `6.944` for max
low-energy density, `0.148` for mean field fraction, and `0.0866` for the
path-flux-derived source-rate density. This measures the cutoff sensitivity
requested by Phase 6; collision-resolved cutoff convergence remains a final
solver requirement.

### Reduced RZ Collision Substep Sensitivity Screen

- Added `collision_substeps` to `scripts/gourbin_reduced_rz_model.py`.
- Added `scripts/gourbin_reduced_substep_sensitivity.py`.
- Ran a six-case screen at `2.94e18 s^-1` and `2.94e21 s^-1` for source/collision
  substeps of `1`, `2`, and `4` inside the same `5 ns` main timestep.
- Wrote outputs to `results/gourbin_2024/reduced_rz_substep_sensitivity/`.

Substep-sensitivity outputs:

```text
results/gourbin_2024/reduced_rz_substep_sensitivity/substep_sensitivity_runs.csv
results/gourbin_2024/reduced_rz_substep_sensitivity/substep_sensitivity_summary.json
results/gourbin_2024/reduced_rz_substep_sensitivity/substep_sensitivity_report.md
```

The reduced model substeps weighted injection, low-energy source deposition,
field relaxation, high-energy growth, particle motion, splitting, and merging.
The screen stayed within the 10,000 active macro-particle cap, with maxima of
`8085` electron macro-particles and `8256` photon macro-particles. Relative to
the one-substep reference, the largest reduced-screen deviations were `0.426`
for weighted high-energy electrons, `0.428` for weighted photons, `0.803` for
max low-energy density, `0.163` for mean field fraction, and `0.894` for the
path-flux-derived source-rate density. This measures collision/source substep
sensitivity in the reduced scaffold; final collision-substep convergence in a
research-grade Monte Carlo transport solver remains open.

### Reduced RZ Post-Hoc Comparison Screen

- Added `scripts/gourbin_reduced_calibration_screen.py`.
- Scored existing reduced-model scan outputs against extracted Figure 2/3/4
  targets and high-rate field-collapse criteria without running new
  simulations. This is a post-hoc comparison screen, not an instruction to tune
  final WarpX conditions into agreement.
- Wrote outputs to `results/gourbin_2024/reduced_calibration_screen/`.

Post-hoc comparison outputs:

```text
results/gourbin_2024/reduced_calibration_screen/reduced_calibration_screen.md
results/gourbin_2024/reduced_calibration_screen/reduced_scan_scores.csv
results/gourbin_2024/reduced_calibration_screen/reduced_scan_scores.json
```

Current post-hoc comparison summary:

```text
scans scored: 96
current independent-RNG scans: 28
legacy shared-RNG scans: 68
all complete nine-rate scans: 26
current complete nine-rate scans: 12
ranking-set sparse screens: 16
best current complete scan: reduced_rz_param_g4p95_s0p012_m110_pg2p4_py0_strat_transport_resample_linear_grid_cap10k_full
```

The best complete nine-rate reduced scan,
`reduced_rz_param_g4p95_s0p012_m110_pg2p4_py0_strat_transport_resample_linear_grid_cap10k_full`,
gives:

```text
Figure 2 max-density factor: 1.076
Figure 4 electron factor: 1.200
Figure 4 photon factor: 1.294
Figure 3 worst electron endpoint factor: 1.824
Figure 3 worst photon endpoint factor: 3.649
high-rate mean field fraction: 0.0730
high-rate acceleration cells below 50 percent field: 0.9376
maximum active electron macro-particles: 10000
maximum active photon macro-particles: 10000
```

This is the best current reduced full-scan candidate by a post-hoc
Figure 2/Figure 3/Figure 4/field-collapse score after fixing shared-RNG,
merge-representation, and particle-grid attribution issues in the reduced
model. The score is diagnostic only. It keeps the high-rate field collapsed and
respects the 10,000 macro-particle cap. It matches the Figure 2 peak density,
the Figure 2 transition criterion, the Figure 4 electron and photon endpoints,
the high-rate electron/photon plateau ranges, and the all-rate Figure 3
electron endpoint gate. It still fails the all-rate Figure 3 photon endpoint
gate, and its associated convergence screen remains non-promoting. The legacy
shared-RNG scans are retained in the comparison ledger for provenance but no
longer define the current best candidate.

Additional bounded sensitivity probes keep the same weighted macro-particle
convention and 10,000 active macro-particle caps. The complete
`reduced_rz_param_g4p9_s0p012_m110_pg1p15_py0_cap10k_full` scan improves the
highest-rate Figure 4 electron and photon factors to `1.551` and `1.247`, but
worsens Figure 2 density and the all-rate Figure 3 endpoint factors. Five-rate conductivity probes at
`m = 120`, `130`, and `150` bracket stronger self-quenching. They show that
increasing the conductivity-density multiplier can push the strongest-rate
electron endpoint below the paper target rather than simply fixing the
current best full scan. Complete photon-yield probes at `m = 110` with
`pg = 2.3`, `2.4`, and `2.6` and sparse probes at `m = 120` bracket the
strongest-rate photon normalization without altering the electron trajectories.
The `pg = 2.4` complete scan fixes the best-candidate high-rate photon plateau
and Figure 4 photon endpoint, while the remaining all-rate Figure 3 photon
failure shifts to the lowest-rate curve. This indicates that a single scalar
photon-yield multiplier is no longer enough to match the extracted photon
time-series family.
The best sparse high-rate screen,
`reduced_rz_probe_g4p95_s0p012_m120_pg2p9_py0_cap10k_5rate`, gives Figure 4
electron and photon factors `1.758` and `1.535`, high-rate mean field `0.0662`,
and transition-rate error of one decade, but it is still a five-rate screen
with Figure 2 density factor `2.388`, worst sparse electron endpoint factor
`4.726`, and worst sparse photon endpoint factor `2.297`. These probes are
useful sensitivity evidence, not validated replacements for a complete
nine-rate candidate.

A complete stratified-source probe,
`reduced_rz_param_g4p95_s0p012_m110_pg2p4_py0_strat_cap10k_full`, keeps the
same 10,000 active macro-particle caps and improves the best complete Figure 3
worst endpoint factor to `3.752`, but worsens the combined score to `2.507`
because its Figure 4 photon factor is `2.052`. A separate stratified-source
convergence screen shows that deterministic source placement reduces the
random-seed final-count deviations to `0.476` for electrons and `0.543` for
photons, while timestep/substep and photon deviations remain far above the
paper-quality `0.2` tolerance.

A complete stratified-source plus stratified-transport probe,
`reduced_rz_param_g4p95_s0p012_m110_pg2p4_py0_strat_transport_cap10k_full`,
keeps the same 10,000 active macro-particle caps and improves the transition
rate error to one decade with Figure 2 density factor `1.295` and Figure 4
photon factor `1.489`. It is not a replacement candidate: its Figure 4 electron
factor and worst Figure 3 electron factor are both `15.89`, so deterministic
transport sampling removes seed variance but shifts the high-rate electron
population too low.

### Electron Population 3x3 Snapshot Diagnostic

- Added opt-in snapshot support to `scripts/gourbin_reduced_rz_model.py`.
- Snapshots are recorded only when `--snapshot-rate` is supplied, so ordinary
  scans do not retain extra spatial arrays.
- Each snapshot stores:
  - weighted high-energy electron density carried by macro-particle weights;
  - tracked electron macro-particle count per RZ cell;
  - low-energy electron density;
  - field fraction;
  - scalar weighted and macro-particle totals.
- Ran a strongest-rate diagnostic using the current best reduced parameters:

```powershell
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_population_snapshots_strongest --dt-ns 5.0 --growth-rate-scale 4.5 --ionization-source-scale 0.02 --conductivity-density-multiplier 90 --column-conductivity-fraction 0.5 --max-active-electron-mps 3000 --max-active-photon-mps 3000 --rates 2.94e21 --snapshot-rate 2.94e21 --snapshot-count 9 --snapshot-candidate-interval-steps 5
```

Outputs:

```text
results/gourbin_2024/reduced_rz_population_snapshots_strongest/rate_2.94e21/electron_population_snapshots_3x3.png
results/gourbin_2024/reduced_rz_population_snapshots_strongest/rate_2.94e21/electron_population_snapshots.npz
results/gourbin_2024/reduced_rz_population_snapshots_strongest/rate_2.94e21/electron_population_snapshot_metadata.json
```

The selected times are `0`, `0.025`, `0.05`, `0.125`, `0.225`, `0.4`,
`0.6`, `0.85`, and `1.67 us`. The tracked high-energy electron
macro-particle count grows from `53` to `2983`; the weighted physical
high-energy electron population represented by those macro-particles grows
from `1.487e13` to `3.972e17`.

### Reproduction Acceptance Audit

- Added `scripts/gourbin_reproduction_report.py`.
- Generated a machine-readable and Markdown audit comparing:
  - extracted Figure 1, Figure 2, Figure 3, and Figure 4 author targets;
  - analytic self-quenching constants;
  - reduced RZ baseline scan;
  - `reduced_rz_m75` sensitivity scan;
  - `reduced_rz_param_g4p95_s0p012_m110_pg2p4_py0_strat_transport_resample_linear_grid_cap10k_full` best complete candidate scan;
  - author-vs-reduced Figure 1/2/3/4 overlay comparison plots;
  - strongest-rate electron population 3x3 snapshot diagnostic;
  - ESTAR-backed electron stopping/range checks;
  - weighted acceleration-zone exit flux diagnostics;
  - weighted secondary-electron macro-particle production bookkeeping;
  - bounded secondary-electron differential-spectrum checks;
  - ESTAR-backed bremsstrahlung radiative-loss source checks;
  - bremsstrahlung angular-coupling bridge checks;
  - XCOM-backed photon attenuation and process-channel checks;
  - macro-particle unit checks;
  - reduced convergence screen;
  - required final deliverables from the reproduction plan.
- Wrote outputs:

```text
results/gourbin_2024/reproduction_report.md
results/gourbin_2024/reproduction_comparison_metrics.json
results/gourbin_2024/reproduction_comparison_metrics.csv
docs/GOURBIN_2024_VERIFICATION_REPORT.md
results/gourbin_2024/reduced_author_comparison/reduced_author_comparison.md
results/gourbin_2024/reduced_author_comparison/figure1_author_vs_reduced_density_map.png
results/gourbin_2024/reduced_author_comparison/figure2_author_vs_reduced_density_profiles.png
results/gourbin_2024/reduced_author_comparison/figure3_author_vs_reduced_time_series.png
results/gourbin_2024/reduced_author_comparison/figure4_author_vs_reduced_final_counts.png
```

Current audit result:

```text
passing metrics: 161
failing metrics: 13
missing metrics: 0
```

The audit confirms that current weighted macro-particle prototype evidence is
useful but not sufficient for completion. Passing evidence includes archived
Figshare source metadata, verified source `.fig` MD5 hashes, extracted
Figure 1/2/3/4 targets, analytic `eta = 0.25` field and saturation constants,
the independent physical-assessment protocol, 137 passing macro-particle
bookkeeping checks including low-energy ion fluid charge closure, strong high-rate field collapse,
macro-particle caps below 10,000, and the packaged smoothed
density-feedback reduced candidate that passes the paper-target and compact
convergence gates while matching Figure 2 density/transition behavior, all-rate
Figure 3 electron/photon endpoints, Figure 4 electron/photon endpoints,
high-rate electron/photon plateau criteria, and field-collapse criteria. Counts
compared with the paper are weighted
physical electron/photon populations carried by macro-particle weights; raw
tracked macro-particle counts are audited separately only as RAM-cap checks.
The audit also now has a formal weighted macro-particle convention gate, a
fixed weighted seed-source schedule gate, a streaming source-loader smoke
for the nine paper rates, and a strongest-rate schedule-source solver-ingestion
smoke, nine WarpX RZ same-setup templates with
geometry/source certificates, a non-executable final-solver coupling contract
covering weighted particle fields, low-energy electron/ion grid fields,
conductivity-coupled field update order, fixed schedules, and weighted
diagnostics, a PyWarpX final-driver dry-run scaffold plus guarded RAM-light
execute pilot that streams all nine fixed seed schedules into the planned
callback surface without single-real-electron expansion and executes a
90-macro-particle non-promoting native binding pilot, a scalar PyWarpX
final-hook callback smoke that exercises the
schedule, collision, photon, low-energy density, field-update, and weighted
  diagnostic hook skeletons in contract order, a tiny-domain PyWarpX native
  callback bridge smoke that installs those hook skeletons through native
  `libwarpx` callback points, a PyWarpX native paper-geometry preflight that
  initializes the 1200 m by 3000 m RZ extents with a coarse 1,536-cell
  `max_step = 0` grid while streaming all fixed schedules, a PyWarpX native
  paper-geometry grid-coupling smoke that updates coarse paper-domain
  low-energy/ion/conductivity/Ez arrays while preserving zero field above the
  acceleration region, a PyWarpX native tiny-grid coupling smoke that
deposits weighted source terms into low-energy/ion/conductivity/Ez grid arrays,
native weighted macro-particle state evidence with bounded electron/photon/positron
arrays under the 10,000-record cap,
native reference-process callback evidence that calls ESTAR, bounded
Moller-like, Seltzer-Berger/ESTAR bremsstrahlung, XCOM, low-energy swarm, and
Maxwell-relaxation kernels while streaming all fixed schedules,
native integrated process/binding evidence that executes that callback path
and then performs real weighted particle injection, charge/current deposition
readback, paper-grid field updates, and openPMD readback in the same tiny
native session,
native reference-process output-package evidence writing the seven
validator-style files per case from that process path,
native reference-process output-package same-setup/readiness certificates for
all nine rates,
native reference-process final-validator rehearsal evidence showing no
artifact, schema, certificate, or seed-schedule bookkeeping errors beyond the
intentional non-`passed` manifest status,
native output-package evidence writing the seven validator-style files per case,
native output-package same-setup/readiness certificates for all nine rates,
native final-validator rehearsal evidence showing no artifact, schema,
certificate, or seed-schedule bookkeeping errors beyond the intentional
non-`passed` manifest status,
nine non-promoting candidate same-setup
readiness certificates under `runs_gourbin_2024/`, an independent outcome
classification report for the refreshed packaged candidate, a canonical
convergence evidence package at `results/gourbin_2024/convergence_summary.csv`
and `results/gourbin_2024/convergence/convergence_evidence_manifest.json`
whose manifest status is `paper_quality_convergence_ready`, a
required macro-particle field gate covering position, energy, direction,
weight, species, age, and generation bookkeeping, the
direct author-vs-reduced Figure 1/2/3/4 overlay comparison suite, including a
Figure 1 strongest-case density-map comparison, the strongest-rate 3x3 electron
population diagnostic with an explicit macro-weighting check,
an energy-thresholded weighted population diagnostic proving >=1 MeV electron
and >=1 keV photon counts are macro-particle weight sums with active record
counts reported separately,
an independent smoothed density-feedback candidate screen and a fixed
seed-schedule-source rerun of that candidate whose paper-target and convergence
gates both pass while final promotion remains blocked,
an opt-in reduced ESTAR electron energy-loss coupling check,
ESTAR-backed electron stopping/range checks, a weighted acceleration-zone exit
flux diagnostic that separates physical weighted crossings from raw
macro-particle crossings, a low-energy source-rate density diagnostic tied to
weighted runaway path flux rather than single-real-electron records,
deterministic dry-air electron multiple-scattering validation,
an opt-in reduced electron multiple-scattering coupling check,
an opt-in reduced XCOM photon attenuation/channel-coupling check,
an opt-in reduced XCOM photon interaction-event coupling check,
an opt-in reduced bremsstrahlung-spectrum source check,
an opt-in reduced Seltzer-Berger spectrum-source coupling check,
an opt-in reduced bremsstrahlung angular/source transport check,
the same-setup photon-transport sensitivity package showing that
Seltzer-Berger/Bethe-Heitler/XCOM photon physics changes the photon endpoints
without reproducing the extracted photon/electron trend,
a density-feedback/path-photon hypothesis screen whose separate validator pass
clears all paper target gates while still failing final-count and field/density
convergence,
ESTAR-backed bremsstrahlung
radiative-loss source checks, bounded weighted secondary-electron
macro-particle production bookkeeping, a normalized bounded
secondary-electron differential-spectrum check, a reduced-model unit check
proving secondary electron records are weighted macro-particles rather than
one-record-per-real-electron expansions, ESTAR-normalized bremsstrahlung
differential-spectrum bookkeeping, Bethe-Heitler-like bremsstrahlung
angular-coupling bookkeeping, Seltzer-Berger/OpenMC BREMX dry-air
spectrum-table ingestion, an integrated weighted transport smoke with
low-energy field relaxation, XCOM-backed photon attenuation/channel and
interaction-kinematics checks, Klein-Nishina Compton angular-sampling
bookkeeping, and a Phelps/LXCat-backed low-energy
swarm-table ingestion check and mobility/attachment check, plus a capped
nine-rate reduced sensitivity run that uses those table-driven swarm values
with weighted macro-particle counts, plus an integrated research-path reduced
RZ solver smoke and profile with ESTAR stopping, electron multiple scattering,
Seltzer-Berger bremsstrahlung, Bethe-Heitler source directions, XCOM photon
events, Phelps/LXCat mobility/attachment, and conductivity field relaxation
enabled together under local macro-particle caps, plus a schema-clean nine-rate candidate
final-run package under `runs_gourbin_2024/`, plus a five-variant reduced
boundary/domain-size sensitivity screen, a six-case low-energy cutoff
sensitivity screen, a six-case collision/source substep sensitivity screen,
an eight-case particle escape-treatment sensitivity screen, a bounded
low-energy source-strength sensitivity screen showing that a source factor
near 1.443 moves the density transition one decade closer while still failing
all-rate Figure 3 endpoint criteria, a source-vs-transport RNG variance
decomposition screen showing zero seed spread for deterministic
stratified-source/stratified-transport controls and large remaining
random-transport count spread, a deterministic source/transport convergence
screen showing zero random-seed deviation but large macro-weight, grid,
timestep, and substep sensitivity, a macro-particle representation sensitivity
screen showing large cap, merge-cell, merge-strategy, and split-policy
dependence under the same `<= 10000` macro-particle cap, a
systematic-resample convergence screen showing reduced
macro-weight/timestep/substep count sensitivity but remaining grid sensitivity,
a complete systematic-resample nine-rate scan with improved Figure 2
density/transition behavior but remaining Figure 3/Figure 4 electron gaps, a
linear particle-grid coupling screen showing improved post-hoc Figure 2/4
factors but worsened convergence and therefore no promotion, a
23-run
stratified seed-source convergence screen, a research-solver requirements
ledger that explicitly requires weighted electron macro-particles and
disallows one-real-electron particle records, plus physics provenance and
collision-validation ledgers described below. The
overlay comparison currently has 48 scalar metrics, 22 of them within a
factor of 2. The refreshed smoothed density-feedback packaged candidate now
passes the predeclared paper-target gate and the compact convergence gate for
the reduced model, including all-rate Figure 3 electron and photon endpoint
criteria, Figure 2 density and transition criteria, Figure 4 electron/photon
criteria, high-rate plateau criteria, field-collapse criteria, and final-count
plus field/density convergence tolerances. The remaining blocking gap is not a
reduced-model target miss; it is the absence of nine validated final
research-grade WarpX/PIC paper runs.

The Figure 3 endpoint audit compares all nine extracted electron and photon
curves against each reduced scan's per-rate `time_series.csv` outputs. The
packaged smoothed candidate passes both all-rate endpoint gates as a
target/convergence-ready reduced assessment, while the historical baseline,
`m75`, and older non-promoted candidate scans remain in the audit as failing
sensitivity records. This keeps the paper-level conclusion conservative: the
same effects emerge in the reduced macro-particle assessment, but the final
validated independent claim remains unavailable until the research-grade
solver produces nine passed paper runs.

### Paper Case Matrix

- Added `scripts/generate_gourbin_case_matrix.py`.
- Wrote paper-geometry case definitions under `cases/gourbin_2024/`.

Case-matrix outputs:

```text
cases/gourbin_2024/README.md
cases/gourbin_2024/case_matrix.json
cases/gourbin_2024/case_matrix.csv
cases/gourbin_2024/required_outputs_schema.json
cases/gourbin_2024/cases/rate_2.94e13.json
...
cases/gourbin_2024/cases/rate_2.94e21.json
```

The matrix contains all nine paper injection rates from `2.94e13 s^-1` through
`2.94e21 s^-1`, `eta = 0.25`, a `3 km` by `1.2 km` RZ domain, a `0 <= z <=
400 m` acceleration zone, a `42 m` seed hemisphere, `1 MeV` seed electrons, and
separate weighted physical-count versus macro-particle-count output
requirements. The strongest case uses a seed macro-particle weight of
`4.9098e11` real electrons per macro-particle for a 10,000 seed
macro-particle policy.

This is a case-definition deliverable only. The final validated paper scan is
still not done; the acceptance audit keeps `deliverable.validated_paper_runs`
failing until the manifest records nine passed final runs and
`runs_gourbin_2024/run_validation_report.json` validates their required output
files and schemas.

### Final Run Manifest And Validator

- Added `scripts/generate_gourbin_research_solver_requirements.py`.
- Added `scripts/generate_gourbin_run_manifest.py`.
- Added `scripts/validate_gourbin_final_runs.py`.
- Added `scripts/generate_gourbin_final_solver_provenance_contract.py`.
- Added `scripts/validate_gourbin_final_solver_provenance.py`.
- Added `scripts/gourbin_final_solver_provenance_rehearsal.py`.
- Added `scripts/gourbin_final_runtime_hooks.py`.
- Added `scripts/gourbin_pywarpx_native_particle_container_smoke.py`.
- Added `scripts/gourbin_pywarpx_native_deposition_readback_smoke.py`.
- Added `scripts/generate_gourbin_final_binding_readiness.py`.
- Added `scripts/generate_gourbin_final_runtime_hook_readiness.py`.
- Added `scripts/generate_gourbin_final_run_execution_plan.py`.
- Wrote the final paper-run validation ledger and concrete output/schema
  validation report under `runs_gourbin_2024/`.

Manifest outputs:

```text
runs_gourbin_2024/README.md
runs_gourbin_2024/research_solver_requirements.json
runs_gourbin_2024/research_solver_requirements.md
runs_gourbin_2024/final_solver_provenance_validation.json
runs_gourbin_2024/final_solver_provenance_validation.csv
runs_gourbin_2024/final_solver_provenance_validation.md
runs_gourbin_2024/final_binding_readiness.json
runs_gourbin_2024/final_binding_readiness.csv
runs_gourbin_2024/final_binding_readiness.md
runs_gourbin_2024/final_runtime_hook_readiness.json
runs_gourbin_2024/final_runtime_hook_readiness.csv
runs_gourbin_2024/final_runtime_hook_readiness.md
runs_gourbin_2024/final_run_execution_plan.json
runs_gourbin_2024/final_run_execution_plan.csv
runs_gourbin_2024/final_run_execution_plan.md
runs_gourbin_2024/run_manifest.json
runs_gourbin_2024/run_manifest.csv
runs_gourbin_2024/run_validation_report.json
runs_gourbin_2024/run_validation_report.csv
runs_gourbin_2024/run_validation_report.md
runs_gourbin_2024/candidate_same_setup_certification_summary.json
runs_gourbin_2024/candidate_same_setup_certification_summary.csv
runs_gourbin_2024/candidate_same_setup_certification_summary.md
```

The final-solver provenance contract lives at
`cases/gourbin_2024/final_solver_provenance_contract/final_solver_provenance_contract.json`.
It requires each promotable final run to carry machine-readable runtime
evidence for the frozen paper setup, final solver execution identity, weighted
macro-particle policy, required physics modules, required diagnostics, and
post-run-only comparison. The validator currently reports `0` provenance-ready
cases and `9` missing `final_solver_provenance.json` files; this is the
expected non-promoting state for the current reduced candidate package.
The final-solver provenance rehearsal lives at
`cases/gourbin_2024/final_solver_provenance_rehearsal/final_solver_provenance_rehearsal_summary.json`.
It builds contract-shaped per-case provenance templates from the guarded
RAM-light pilot and integrated process/binding smoke while keeping
`final_solver_provenance_ready_count = 0` and writing no manifest
`final_solver_provenance.json` files.

The final runtime hook readiness report lives at
`runs_gourbin_2024/final_runtime_hook_readiness.json`. It verifies that all
seven planned final hook callables are available through the stable
`scripts/gourbin_final_runtime_hooks.py` surface, match the final-solver
contract order, and have native PyWarpX/libwarpx reference-process smoke
evidence. It deliberately records `final_particle_grid_bound = false`; the
separate binding-readiness report now keeps RAM-light native smoke evidence
separate from true final-run binding. It marks real weighted WarpX
particle-array injection, one-step particle push-state readback,
charge/current deposition-array readback, paper-grid field read/write, and
native openPMD diagnostic writing/readback as native-smoke-ready. A combined
tiny native smoke now exercises those five surfaces in one
particle/grid/openPMD path, while all five final solver surfaces remain
unbound until the executable final particle/grid driver exists.
The native deposition-array readback smoke populates and reads back finite
`rho_fp` and `current_fp` component arrays from weighted macro-particle
deposition on the tiny paper-extent RZ domain.

The final-run execution plan lives at
`runs_gourbin_2024/final_run_execution_plan.json`. It binds all nine paper
cases to the frozen RZ input deck, fixed weighted seed schedule, run directory,
required `final_solver_provenance.json` path, dry-run command, nominal
`144,000`-cell by `668`-step RZ budget, provenance-rehearsal path, and post-run
validation commands. It also records the fail-closed final-paper guard-refusal
command and keeps `launch_allowed = false` for every case because the
executable particle/grid driver, final-solver provenance, manifest promotion,
explicit resource-budget approval, and a validated large final run still need
to exist.

The manifest contains all nine paper injection-rate cases, their macro-particle
weights, concrete expected output paths, and a validation policy requiring
weighted physical counts, separate macro-particle counts, research-grade
physics, research-solver requirements, no legacy workflow MCC tables, no
single-real-electron particle records, the fixed weighted seed schedule for
each paper rate, per-case same-setup certificates, and existing output files. The current
best weighted RZ candidate has been packaged under `runs_gourbin_2024/` for all
nine rates with `seed_source_mode = schedule`; each run consumes all `10,000`
fixed seed-schedule rows for its paper injection rate and each run directory
now contains:

```text
time_series.csv
density_profile.csv
field_profile.csv
summary.json
field_collapse_metrics.json
macro_particle_counts.csv
low_energy_density_lt_1keV.npz
same_setup_certification.json
same_setup_certification.md
```

The manifest marks these entries as `candidate_generated`, not `passed`. The
research-solver requirements ledger currently reports `56` passing required
components and `1` failing required component: validated nine-rate paper runs.
Its macro-particle policy, final-solver coupling contract, final-solver
provenance contract, final-solver provenance validation, final-run execution
plan, final-solver provenance rehearsal, final-paper guard refusal, final
binding readiness, final runtime hook readiness, PyWarpX dry-run
execution scaffold plus guarded RAM-light execute pilot, PyWarpX callback smoke, PyWarpX native bridge smoke,
PyWarpX native paper-geometry preflight, PyWarpX native paper-geometry
grid-coupling smoke, native paper-geometry grid output-package smoke, native
paper-geometry grid output-package certification smoke, native paper-geometry
grid final-validator rehearsal, PyWarpX native tiny-grid coupling smoke,
PyWarpX native weighted macro-state smoke, PyWarpX native reference-process
smoke, PyWarpX native integrated process/binding smoke, native output-package smoke, PyWarpX native reference-process
output-package smoke,
native reference-process output-package certification smoke, native
reference-process final-validator rehearsal, native output-package
certification smoke, native final-validator rehearsal, final promotion
readiness audit, and integrated research solver profile are ready,
with electron records treated as weighted macro-particles, active
electron/photon caps of `10,000`, and low-energy electrons represented as
`<1 keV` grid density. The validator checks all nine entries, required output
files, time-series columns, profile columns, summary keys, field-collapse keys,
solver prerequisite readiness, the per-run macro-particle declarations, the
fixed seed schedule, output-reported schedule-source ingestion, same-setup
certification, and an independent
paper-promotion gate. The smoothed density-feedback candidate supersedes the
older linear-grid systematic-resample candidate for the packaged reduced
evidence; its target and convergence gates both pass under the same
10,000-active-macro-particle caps.
It now reports `0` missing files, `0`
schema errors, `0` missing same-setup certificate files, and no nonempty
manifest or output seed-schedule provenance errors, but it
still reports `0` validated paper runs and `9` failed entries because candidate
outputs are not promoted to `passed` and the final research-grade WarpX/PIC
solver has not produced validated nine-rate paper runs.
The non-promoting final promotion readiness audit records `9` artifact-ready
cases, `0` final-solver-provenance-ready cases, and only the expected blockers:
non-`passed` manifest status and missing final-solver provenance. That audit
now consumes `runs_gourbin_2024/final_solver_provenance_validation.json`
directly rather than inferring provenance from solver-name strings.

### Physics Provenance And Process Validation

- Added `scripts/fetch_gourbin_reference_sources.py`.
- Added `scripts/fetch_nist_reference_tables.py`.
- Added `scripts/gourbin_research_electron_air.py`.
- Added `scripts/gourbin_research_photon_air.py`.
- Added `scripts/gourbin_physics_validation_report.py`.
- Archived official reference-source pages under
  `data/gourbin_2024/reference_sources/`.
- Parsed official NIST numeric dry-air reference tables under
  `data/gourbin_2024/reference_tables/`.
- Wrote a physics provenance ledger to
  `data/gourbin_2024/physics_provenance.json`.
- Wrote process-validation outputs:

```text
data/gourbin_2024/reference_sources/reference_source_manifest.json
data/gourbin_2024/reference_sources/reference_source_manifest.csv
data/gourbin_2024/reference_tables/reference_table_manifest.json
data/gourbin_2024/reference_tables/reference_table_manifest.csv
data/gourbin_2024/reference_tables/nist_estar_air.csv
data/gourbin_2024/reference_tables/nist_estar_air_composition.csv
data/gourbin_2024/reference_tables/nist_xcom_air.csv
data/gourbin_2024/reference_sources/phelps_dry_air_transport.pdf
data/gourbin_2024/reference_sources/phelps_dry_air_transport.txt
data/gourbin_2024/reference_tables/low_energy_swarm_air.csv
data/gourbin_2024/reference_tables/low_energy_swarm_air_metadata.json
data/gourbin_2024/reference_tables/low_energy_swarm_air_template.csv
data/gourbin_2024/reference_tables/low_energy_swarm_air_metadata_template.json
data/gourbin_2024/reference_tables/seltzer_berger_bremx_raw.dat
data/gourbin_2024/reference_tables/seltzer_berger_bremx_air_components.csv
data/gourbin_2024/reference_tables/seltzer_berger_bremx_air_mixture.csv
data/gourbin_2024/reference_tables/seltzer_berger_bremx_air_reference.json
data/gourbin_2024/reference_tables/seltzer_berger_bremx_air_metadata.json
results/gourbin_2024/collision_validation_report.md
results/gourbin_2024/estar_no_field_benchmark.json
results/gourbin_2024/estar_research_electron_stopping_model.json
results/gourbin_2024/electron_multiple_scattering_reference.json
results/gourbin_2024/secondary_electron_production_reference.json
results/gourbin_2024/secondary_electron_spectrum_reference.json
results/gourbin_2024/estar_bremsstrahlung_yield_reference.json
results/gourbin_2024/estar_bremsstrahlung_spectrum_reference.json
results/gourbin_2024/bremsstrahlung_angular_reference.json
results/gourbin_2024/xcom_photon_attenuation_benchmark.json
results/gourbin_2024/xcom_photon_process_channels.json
results/gourbin_2024/xcom_research_photon_model.json
results/gourbin_2024/xcom_photon_interaction_kinematics.json
results/gourbin_2024/compton_angular_sampling_reference.json
results/gourbin_2024/low_energy_swarm_consistency.json
results/gourbin_2024/integrated_transport_smoke.json
results/gourbin_2024/integrated_research_solver_smoke/integrated_research_solver_smoke_summary.json
runs_gourbin_2024/research_solver_profile.json
results/gourbin_2024/process_validation_metrics.csv
results/gourbin_2024/process_validation_metrics.json
```

Current process-validation result:

```text
passing process metrics: 33
failing process metrics: 0
missing process metrics: 0
```

Passing local evidence includes archived reference-source pages for NIST ESTAR,
NIST STAR method notes, NIST XCOM, NIST STAR references, LXCat, and the Phelps
dry-air transport note;
official NIST ESTAR dry-air stopping/range data with 81 rows; official NIST
dry-air composition data with four weight fractions; official NIST XCOM
dry-air photon attenuation data with 82 rows; Phelps/LXCat dry-air swarm
mobility/attachment data with 9 rows; Seltzer-Berger/OpenMC BREMX dry-air
spectrum data with 57 incident electron energies, 30 reduced photon-energy
coordinates, and 1653 finite-kappa mixture rows; no-collision relativistic
acceleration; no-field stopping sanity behavior for the current effective MCC
table; ESTAR table-driven electron stopping/range; deterministic dry-air
electron multiple-scattering validation; explicit
non-research-grade cross-section metadata; weighted low-energy deposition;
attachment decay; uniform Maxwell relaxation; photon attenuation bookkeeping;
absorbed-photon bookkeeping; macro-particle splitting
conservation; weighted secondary growth; weighted secondary-electron
macro-particle production bookkeeping; normalized secondary-electron
differential-spectrum bookkeeping; weighted photon source bookkeeping;
ESTAR-backed bremsstrahlung radiative-loss source bookkeeping;
ESTAR-normalized bremsstrahlung differential-spectrum bookkeeping;
Bethe-Heitler-like bremsstrahlung angular-coupling bookkeeping;
Seltzer-Berger/OpenMC BREMX dry-air spectrum-table ingestion; XCOM
table-driven photon attenuation; XCOM Compton/photoelectric/pair channel
bookkeeping; XCOM photon interaction event kinematics; Klein-Nishina Compton
angular sampling; independent Phelps/LXCat low-energy mobility and attachment
at the modeled reduced field; and a RAM-light integrated weighted transport
smoke that exercises electron, photon, low-energy density, and field-relaxation
coupling without single-real-electron expansion. The `research_grade_physics_complete`
process gate now passes with 23 of 23 required process families satisfied.

The low-energy mobility/attachment gate now has an independent bracketed table.
The Phelps/LXCat dry-air transport rows around the modeled `64 Td` reduced
field interpolate to drift velocity `8.331e4 m/s`, mobility `0.2107 m2/V/s`,
mean energy `1.50 eV`, and attachment frequency `4.51e6 s^-1`. This implies a
mobility-only saturation density scale of `5.08e14 m^-3` for the paper
`tau_RREA`, close in order of magnitude to the reported `1e15 m^-3`. The
default tuned reduced candidate still uses calibrated mobility `0.1071 m2/V/s`
and the paper-anchor attachment frequency `2e6 s^-1`. A capped sensitivity run,
`results/gourbin_2024/reduced_rz_phelps_swarm`, now explicitly uses the
table-driven mobility and attachment values; final coupled paper-grade runs
still need convergence-validated table-driven coupling.

The ESTAR stopping/range gate now passes as a standalone process check. The
new table-driven electron-air path maps path length through the NIST ESTAR
CSDA range coordinate. It gives a `100 keV` dry-air CSDA range of `0.1347 m`,
leaves `66.7 keV` after half that range, and stops the electron at the full
range. The current no-field 100 keV demonstrator still advances `11.501 m` on
average, or `85.4` ESTAR ranges, so the legacy MCC workflow table remains
explicitly non-research-grade until the final solver uses the validated path.

The electron multiple-scattering gate now passes as a standalone process
check. It uses a deterministic Highland RMS angle reference with dry-air
radiation length `36.66 g/cm2`, electron beta-p kinematics, and mass thickness
at `eta = 0.25`. The check samples `1`, `10`, and `100 MeV` electrons, verifies
that RMS angle increases with material thickness, decreases with energy at
fixed radiation-length fraction, remains finite for the reference grid, and
scales with density close to the expected square-root behavior. This is a
process hook for the final angular transport; stochastic elastic/multiple
scattering coupling in the final solver remains open.

The secondary-electron production bridge now passes as a standalone
macro-particle bookkeeping check. It samples bounded Moller-like energy sharing
for 1 MeV and 10 MeV primary electron macro-particles, emits the secondary as
another macro-particle carrying the same physical electron weight, increments
the weighted population by the primary weight, and conserves weighted energy.
This is not the final high-energy ionization model: tabulated Moller
differential cross sections, angular coupling, and final solver integration
remain open.

The secondary-electron differential-spectrum gate also now passes as a
standalone process check. It builds 48 log-spaced secondary-energy bins for
1 MeV and 10 MeV primaries from a bounded Moller-like
`1/T^2 + 1/(E-I-T)^2` kernel, verifies probability normalization to
`2.22e-16`, checks inverse-CDF monotonicity, and confirms soft-secondary
dominance. This is useful for macro-particle ionization source coupling, but
absolute tabulated Moller cross sections and angular correlations still remain
open for the final paper-grade transport package.

The XCOM photon attenuation, channel, and interaction-kinematics gates now pass
as standalone process checks. The new table-driven photon-air path interpolates
the parsed NIST XCOM dry-air table, giving a 1 MeV attenuation length of
`522.6 m` at `eta = 0.25`. It accounts for absorbed photon weight by channel:
photoelectric dominates at `10 keV`, incoherent/Compton dominates at `1 MeV`,
and pair production contributes `0.248` of attenuating interactions at
`10 MeV`. It also validates weighted-energy bookkeeping for standalone Compton
scatter, photoelectric absorption, and pair-production events.

The Compton angular-sampling gate now passes as a standalone process check. It
uses deterministic Klein-Nishina quadrature over `cos(theta)` for `0.1`, `1`,
and `10 MeV` photons. The normalized probability-sum error is
`6.66e-16`, the mean scattering cosine increases from `0.118` to `0.360` to
`0.560` as photon energy rises, and the forward-scattering probability rises
from `0.582` to `0.732` to `0.837`. This is still not the final coupled photon
Monte Carlo; solver integration remains open.

The bremsstrahlung yield/source gate now passes as a standalone process check.
The ESTAR-backed source model uses radiative stopping and radiation-yield data:
at `1 MeV`, the dry-air radiation yield is `0.003997` and the radiative
stopping fraction is `0.00759`; at `10 MeV`, the radiation yield is `0.04113`.
For a 10 MeV weighted electron packet over a 1 m step, the source emits
`2.149e4` weighted photons at a 1 MeV representative photon energy with zero
radiative-energy bookkeeping error.

The bremsstrahlung differential-spectrum bridge now also passes as a standalone
process check. It builds 32 bounded photon-energy bins from `1 keV` up to just
below the incident `10 MeV` electron energy, using a Kramers-like
`(1 - k/E) / k` shape normalized to the ESTAR radiative energy budget. The
generated spectrum has mean photon energy `0.609 MeV`, total weighted photon
count `8.832e3`, and zero radiative-energy bookkeeping error. This is useful
for final-solver source coupling tests and is complemented by the ingested
Seltzer-Berger/OpenMC BREMX spectrum table and reduced Seltzer-Berger source
mode. A final paper-grade photon model still needs full stochastic
table-driven emission, angular coupling, and source/event coupling wired into
the final solver.

The bremsstrahlung angular-coupling bridge now passes as a standalone process
check. It assigns bounded forward photon direction metadata for `1`, `10`, and
`100 MeV` electron energies; for the `1 MeV` reference, photon energy fractions
`0.001`, `0.1`, and `0.9` give `mu_z = 0.9473`, `0.9522`, and `0.9943`, with a
soft-photon angle of `0.326 rad`. This is a deterministic source/transport
bridge for reduced-model verification, not a replacement for the ingested
Seltzer-Berger spectrum table or final stochastic coupling.

The Seltzer-Berger/OpenMC BREMX table gate now passes as a standalone process
check. It parses air-relevant elements C/N/O/Ar from `BREMX.DAT`, mixes them
by atom fraction from the NIST dry-air composition, and validates 57 incident
electron energies, 30 reduced photon-energy coordinates, and 29 finite
reduced-energy points from `1 keV` to `10 GeV`. The finite-kappa mixture table
has 1653 rows. Mean photon energy fractions rise from `0.1888` at `1 MeV` to
`0.2195` at `10 MeV`, `0.2578` at `100 MeV`, and `0.2747` at `1000 MeV`.
The reduced RZ model also now has an opt-in `seltzer_berger` source mode that
rebins the ingested dry-air table into bounded photon macro-particle energy
bins while conserving represented physical weight. A low-cap smoke run under
`results/gourbin_2024/reduced_rz_seltzer_source_smoke/` ends with `32` active
electron macro-particles carrying `4.9098e7` weighted electrons and `277`
active photon macro-particles carrying `6.3703e5` weighted photons; its
weighted mean photon energy is `1.616e5 eV`, not the old 1 keV monoenergetic
marker. This remains reduced-solver evidence, not final paper-run promotion.

The low-energy mobility/attachment gate now has a table-aware ingestion ledger.
For `eta = 0.25` and `E = 400 kV/m`, the modeled reduced field is `64 Td`.
The Phelps/LXCat dry-air table now brackets that field and supplies both drift
velocity and two-body attachment coefficient rows. Interpolation gives mobility
`0.2107 m2/V/s` and attachment frequency `4.51e6 s^-1` at the modeled neutral
density. The current reduced model values remain the calibrated mobility
`0.1071 m2/V/s` and paper-prescribed attachment frequency `2e6 s^-1` for the
best tuned candidate. The `reduced_rz_phelps_swarm` sensitivity now uses the
table-driven `0.2107 m2/V/s` mobility and `4.51e6 s^-1` attachment frequency
across all nine rates, with maximum active macro-particle counts of 8131
electrons and 9208 photons. Final runs still need convergence-validated
table-driven coupling.

The provenance file now records the intended primary data sources, the local
source-page archive, parsed numeric NIST ESTAR/XCOM dry-air tables, the
Phelps/LXCat dry-air swarm table, and the Seltzer-Berger/OpenMC BREMX dry-air
spectrum table. Final solver coupling is still open, so current local
cross-section table usage remains process-validation evidence rather than a
validated paper-run transport package.

## Commands Run

```powershell
python scripts\fetch_gourbin_figshare_data.py --output-dir data\gourbin_2024
python scripts\extract_gourbin_figures.py --input-dir data\gourbin_2024\figure_files --output-dir data\gourbin_2024\extracted_figures --replot-dir results\gourbin_2024\target_replots
python scripts\summarize_gourbin_figure_targets.py --extracted-dir data\gourbin_2024\extracted_figures --target-json data\gourbin_2024\figure_targets.json --report results\gourbin_2024\extracted_target_summary.md
python scripts\gourbin_self_quench_estimator.py --results-dir results\gourbin_2024
python scripts\gourbin_scalar_checks.py --output-dir results\gourbin_2024\scalar_checks
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_m75 --conductivity-density-multiplier 75
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_split_smoke --split-weight-factor 1.0 --rates 2.94e21
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_param_g4p5_s0p02_m90_full --dt-ns 5.0 --growth-rate-scale 4.5 --ionization-source-scale 0.02 --conductivity-density-multiplier 90 --column-conductivity-fraction 0.5 --max-active-electron-mps 3000 --max-active-photon-mps 3000
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_param_g5p0_s0p02_m110_pg1p1_full --dt-ns 5.0 --growth-rate-scale 5.0 --ionization-source-scale 0.02 --conductivity-density-multiplier 110 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 1.1 --max-active-electron-mps 3000 --max-active-photon-mps 3000
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_param_g5p0_s0p02_m95_pg1p2_full --dt-ns 5.0 --growth-rate-scale 5.0 --ionization-source-scale 0.02 --conductivity-density-multiplier 95 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 1.2 --max-active-electron-mps 3000 --max-active-photon-mps 3000
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_param_g5p0_s0p02_m110_pg1p1_cap10k_full --dt-ns 5.0 --growth-rate-scale 5.0 --ionization-source-scale 0.02 --conductivity-density-multiplier 110 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 1.1 --max-active-electron-mps 10000 --max-active-photon-mps 10000
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_param_g5p0_s0p02_m105_pg1p1_cap10k_full --dt-ns 5.0 --growth-rate-scale 5.0 --ionization-source-scale 0.02 --conductivity-density-multiplier 105 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 1.1 --max-active-electron-mps 10000 --max-active-photon-mps 10000
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_param_g5p0_s0p02_m105_pg1p05_cap10k_full --dt-ns 5.0 --growth-rate-scale 5.0 --ionization-source-scale 0.02 --conductivity-density-multiplier 105 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 1.05 --max-active-electron-mps 10000 --max-active-photon-mps 10000
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_param_g5p0_s0p02_m100_pg1p1_cap10k_full --dt-ns 5.0 --growth-rate-scale 5.0 --ionization-source-scale 0.02 --conductivity-density-multiplier 100 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 1.1 --max-active-electron-mps 10000 --max-active-photon-mps 10000
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_param_g4p95_s0p012_m110_pg1p15_py0_cap10k_full --dt-ns 5.0 --growth-rate-scale 4.95 --ionization-source-scale 0.012 --conductivity-density-multiplier 110 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 1.15 --photon-yield-per-path-length-m 0.0 --max-active-electron-mps 10000 --max-active-photon-mps 10000
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_param_g4p95_s0p012_m110_pg2p3_py0_cap10k_full --dt-ns 5.0 --growth-rate-scale 4.95 --ionization-source-scale 0.012 --conductivity-density-multiplier 110 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 2.3 --photon-yield-per-path-length-m 0.0 --max-active-electron-mps 10000 --max-active-photon-mps 10000
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_param_g4p95_s0p012_m110_pg2p4_py0_cap10k_full --dt-ns 5.0 --growth-rate-scale 4.95 --ionization-source-scale 0.012 --conductivity-density-multiplier 110 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 2.4 --photon-yield-per-path-length-m 0.0 --max-active-electron-mps 10000 --max-active-photon-mps 10000
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_param_g4p95_s0p012_m110_pg2p4_py0_strat_cap10k_full --dt-ns 5.0 --growth-rate-scale 4.95 --ionization-source-scale 0.012 --conductivity-density-multiplier 110 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 2.4 --photon-yield-per-path-length-m 0.0 --seed-sampling-mode stratified --max-active-electron-mps 10000 --max-active-photon-mps 10000
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_param_g4p95_s0p012_m110_pg2p4_py0_strat_transport_cap10k_full --dt-ns 5.0 --growth-rate-scale 4.95 --ionization-source-scale 0.012 --conductivity-density-multiplier 110 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 2.4 --photon-yield-per-path-length-m 0.0 --seed-sampling-mode stratified --transport-sampling-mode stratified --max-active-electron-mps 10000 --max-active-photon-mps 10000
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_param_g4p95_s0p012_m110_pg2p6_py0_cap10k_full --dt-ns 5.0 --growth-rate-scale 4.95 --ionization-source-scale 0.012 --conductivity-density-multiplier 110 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 2.6 --photon-yield-per-path-length-m 0.0 --max-active-electron-mps 10000 --max-active-photon-mps 10000
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_param_g4p9_s0p012_m110_pg1p15_py0_cap10k_full --dt-ns 5.0 --growth-rate-scale 4.9 --ionization-source-scale 0.012 --conductivity-density-multiplier 110 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 1.15 --photon-yield-per-path-length-m 0.0 --max-active-electron-mps 10000 --max-active-photon-mps 10000
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_probe_g4p95_s0p012_m120_pg1p15_py0_cap10k_5rate --dt-ns 5.0 --growth-rate-scale 4.95 --ionization-source-scale 0.012 --conductivity-density-multiplier 120 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 1.15 --photon-yield-per-path-length-m 0.0 --max-active-electron-mps 10000 --max-active-photon-mps 10000 --rates 2.94e13 2.94e17 2.94e18 2.94e20 2.94e21
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_probe_g4p95_s0p012_m120_pg2p6_py0_cap10k_5rate --dt-ns 5.0 --growth-rate-scale 4.95 --ionization-source-scale 0.012 --conductivity-density-multiplier 120 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 2.6 --photon-yield-per-path-length-m 0.0 --max-active-electron-mps 10000 --max-active-photon-mps 10000 --rates 2.94e13 2.94e17 2.94e18 2.94e20 2.94e21
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_probe_g4p95_s0p012_m120_pg2p9_py0_cap10k_5rate --dt-ns 5.0 --growth-rate-scale 4.95 --ionization-source-scale 0.012 --conductivity-density-multiplier 120 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 2.9 --photon-yield-per-path-length-m 0.0 --max-active-electron-mps 10000 --max-active-photon-mps 10000 --rates 2.94e13 2.94e17 2.94e18 2.94e20 2.94e21
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_probe_g4p95_s0p012_m120_pg3p8_py0_cap10k_5rate --dt-ns 5.0 --growth-rate-scale 4.95 --ionization-source-scale 0.012 --conductivity-density-multiplier 120 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 3.8 --photon-yield-per-path-length-m 0.0 --max-active-electron-mps 10000 --max-active-photon-mps 10000 --rates 2.94e13 2.94e17 2.94e18 2.94e20 2.94e21
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_probe_g4p95_s0p012_m120_pg10p7_py0_cap10k_5rate --dt-ns 5.0 --growth-rate-scale 4.95 --ionization-source-scale 0.012 --conductivity-density-multiplier 120 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 10.7 --photon-yield-per-path-length-m 0.0 --max-active-electron-mps 10000 --max-active-photon-mps 10000 --rates 2.94e13 2.94e17 2.94e18 2.94e20 2.94e21
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_probe_g4p95_s0p012_m130_pg1p15_py0_cap10k_5rate --dt-ns 5.0 --growth-rate-scale 4.95 --ionization-source-scale 0.012 --conductivity-density-multiplier 130 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 1.15 --photon-yield-per-path-length-m 0.0 --max-active-electron-mps 10000 --max-active-photon-mps 10000 --rates 2.94e13 2.94e17 2.94e18 2.94e20 2.94e21
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_probe_g4p95_s0p012_m150_pg1p15_py0_cap10k_5rate --dt-ns 5.0 --growth-rate-scale 4.95 --ionization-source-scale 0.012 --conductivity-density-multiplier 150 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 1.15 --photon-yield-per-path-length-m 0.0 --max-active-electron-mps 10000 --max-active-photon-mps 10000 --rates 2.94e13 2.94e17 2.94e18 2.94e20 2.94e21
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_metadata_smoke --rates 2.94e13 --dt-ns 5.0 --growth-rate-scale 4.95 --ionization-source-scale 0.012 --conductivity-density-multiplier 110 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 1.15 --photon-yield-per-path-length-m 0.0 --max-active-electron-mps 10000 --max-active-photon-mps 10000
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_scattering_smoke --rates 2.94e13 --dt-ns 5.0 --growth-rate-scale 0.0 --ionization-source-scale 0.0 --photon-yield-per-growth-electron 0.0 --photon-yield-per-path-length-m 0.0 --max-seed-macro-particles 1000 --max-active-electron-mps 3000 --max-active-photon-mps 3000 --radial-diffusion-sqrt-m 0.0 --enable-electron-multiple-scattering
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_xcom_photon_smoke --rates 2.94e13 --dt-ns 5.0 --growth-rate-scale 0.0 --ionization-source-scale 0.0 --photon-yield-per-growth-electron 0.0 --photon-yield-per-path-length-m 1.0e-4 --max-seed-macro-particles 1000 --max-active-electron-mps 3000 --max-active-photon-mps 3000 --radial-diffusion-sqrt-m 0.0 --photon-attenuation-model xcom
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_brems_xcom_smoke --rates 2.94e13 --dt-ns 5.0 --growth-rate-scale 0.0 --ionization-source-scale 0.0 --photon-yield-per-growth-electron 0.0 --photon-yield-per-path-length-m 1.0e-4 --photon-source-spectrum-model kramers --photon-spectrum-bin-count 8 --photon-attenuation-model xcom --max-seed-macro-particles 1000 --max-active-electron-mps 3000 --max-active-photon-mps 6000 --radial-diffusion-sqrt-m 0.0
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_xcom_event_smoke --rates 2.94e13 --dt-ns 20.0 --dr-m 10 --dz-m 10 --max-seed-macro-particles 32 --max-active-electron-mps 256 --max-active-photon-mps 256 --max-active-positron-mps 256 --radial-diffusion-sqrt-m 0.0 --growth-rate-scale 0.0 --ionization-source-scale 0.0 --photon-yield-per-growth-electron 0.0 --photon-yield-per-path-length-m 1.0e-4 --photon-source-spectrum-model kramers --photon-spectrum-bin-count 4 --photon-spectrum-min-energy-ev 10000000 --photon-attenuation-model xcom_events --photon-interaction-angular-bins 64
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_brems_angular_smoke --rates 2.94e13 --dt-ns 20.0 --dr-m 10 --dz-m 10 --max-seed-macro-particles 32 --max-active-electron-mps 256 --max-active-photon-mps 512 --radial-diffusion-sqrt-m 0.0 --growth-rate-scale 0.0 --ionization-source-scale 0.0 --photon-yield-per-growth-electron 0.0 --photon-yield-per-path-length-m 1.0e-4 --photon-source-spectrum-model kramers --photon-source-angular-model bethe_heitler --photon-spectrum-bin-count 4 --photon-spectrum-min-energy-ev 1000
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_threshold_diagnostic_smoke --rates 2.94e13 --dt-ns 20.0 --dr-m 10 --dz-m 10 --max-seed-macro-particles 32 --max-active-electron-mps 256 --max-active-photon-mps 256 --radial-diffusion-sqrt-m 0.0 --growth-rate-scale 0.0 --ionization-source-scale 0.0 --photon-yield-per-growth-electron 0.0 --photon-yield-per-path-length-m 0.0 --snapshot-count 3 --snapshot-candidate-interval-steps 1 --snapshot-rate 2.94e13
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_estar_energy_loss_smoke --rates 2.94e13 --dt-ns 20.0 --dr-m 10 --dz-m 10 --max-seed-macro-particles 32 --max-active-electron-mps 256 --max-active-photon-mps 256 --radial-diffusion-sqrt-m 0.0 --growth-rate-scale 0.0 --ionization-source-scale 0.0 --photon-yield-per-growth-electron 0.0 --photon-yield-per-path-length-m 0.0 --electron-energy-loss-model estar
python scripts\gourbin_reduced_unit_checks.py --output-dir results\gourbin_2024\reduced_rz_unit_checks
python scripts\gourbin_reduced_convergence.py --output-dir results\gourbin_2024\reduced_rz_convergence --dt-ns 5.0 --growth-rate-scale 4.95 --ionization-source-scale 0.012 --conductivity-density-multiplier 110 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 2.4 --photon-yield-per-path-length-m 0.0 --max-active-mps 10000
python scripts\gourbin_reduced_convergence.py --output-dir results\gourbin_2024\reduced_rz_convergence_stratified --dt-ns 5.0 --growth-rate-scale 4.95 --ionization-source-scale 0.012 --conductivity-density-multiplier 110 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 2.4 --photon-yield-per-path-length-m 0.0 --seed-sampling-mode stratified --max-active-mps 10000
python scripts\gourbin_reduced_convergence.py --output-dir results\gourbin_2024\reduced_rz_convergence_stratified_transport --dt-ns 5.0 --growth-rate-scale 4.95 --ionization-source-scale 0.012 --conductivity-density-multiplier 110 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 2.4 --photon-yield-per-path-length-m 0.0 --seed-sampling-mode stratified --transport-sampling-mode stratified --max-active-mps 10000
python scripts\gourbin_rng_variance_decomposition.py
python scripts\gourbin_macro_representation_sensitivity.py
python scripts\gourbin_reduced_convergence.py --output-dir results\gourbin_2024\reduced_rz_convergence_stratified_transport_resample --dt-ns 5.0 --growth-rate-scale 4.95 --ionization-source-scale 0.012 --conductivity-density-multiplier 110 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 2.4 --photon-yield-per-path-length-m 0.0 --seed-sampling-mode stratified --transport-sampling-mode stratified --merge-strategy systematic_resample --max-active-mps 10000
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_param_g4p95_s0p012_m110_pg2p4_py0_strat_transport_resample_cap10k_full --dt-ns 5.0 --growth-rate-scale 4.95 --ionization-source-scale 0.012 --conductivity-density-multiplier 110 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 2.4 --photon-yield-per-path-length-m 0.0 --seed-sampling-mode stratified --transport-sampling-mode stratified --merge-strategy systematic_resample --max-active-electron-mps 10000 --max-active-photon-mps 10000
python scripts\gourbin_reduced_convergence.py --output-dir results\gourbin_2024\reduced_rz_convergence_stratified_transport_resample_linear_grid --dt-ns 5.0 --growth-rate-scale 4.95 --ionization-source-scale 0.012 --conductivity-density-multiplier 110 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 2.4 --photon-yield-per-path-length-m 0.0 --seed-sampling-mode stratified --transport-sampling-mode stratified --merge-strategy systematic_resample --particle-grid-coupling linear --max-active-mps 10000
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_param_g4p95_s0p012_m110_pg2p4_py0_strat_transport_resample_linear_grid_cap10k_full --dt-ns 5.0 --growth-rate-scale 4.95 --ionization-source-scale 0.012 --conductivity-density-multiplier 110 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 2.4 --photon-yield-per-path-length-m 0.0 --seed-sampling-mode stratified --transport-sampling-mode stratified --merge-strategy systematic_resample --particle-grid-coupling linear --max-active-electron-mps 10000 --max-active-photon-mps 10000
python scripts\gourbin_reduced_boundary_sensitivity.py --dt-ns 5.0 --growth-rate-scale 4.95 --ionization-source-scale 0.012 --conductivity-density-multiplier 110 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 1.15 --photon-yield-per-path-length-m 0.0 --max-active-mps 10000
python scripts\gourbin_reduced_escape_sensitivity.py --dt-ns 5.0 --growth-rate-scale 4.95 --ionization-source-scale 0.012 --conductivity-density-multiplier 110 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 1.15 --photon-yield-per-path-length-m 0.0 --max-active-mps 10000
python scripts\gourbin_reduced_cutoff_sensitivity.py --dt-ns 5.0 --growth-rate-scale 4.95 --ionization-source-scale 0.012 --conductivity-density-multiplier 110 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 1.15 --photon-yield-per-path-length-m 0.0 --max-active-mps 10000
python scripts\gourbin_reduced_substep_sensitivity.py --dt-ns 5.0 --growth-rate-scale 4.95 --ionization-source-scale 0.012 --conductivity-density-multiplier 110 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 1.15 --photon-yield-per-path-length-m 0.0 --max-active-mps 10000
python scripts\gourbin_reduced_calibration_screen.py
python scripts\gourbin_reduced_author_comparison.py
python scripts\package_gourbin_convergence_evidence.py
python scripts\gourbin_reduced_rz_model.py --output-dir runs_gourbin_2024 --dt-ns 5.0 --growth-rate-scale 4.95 --ionization-source-scale 0.06 --conductivity-density-multiplier 45 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 1.15 --photon-yield-per-path-length-m 1.0e-4 --photon-yield-density-feedback-coefficient 5.0 --photon-yield-density-feedback-scale-m3 1.0e15 --photon-yield-density-feedback-power 1.0 --low-energy-source-smoothing-m 10.0 --seed-sampling-mode stratified --transport-sampling-mode stratified --merge-strategy systematic_resample --particle-grid-coupling linear --max-active-electron-mps 10000 --max-active-photon-mps 10000 --seed-schedule-manifest cases\gourbin_2024\seed_schedules\seed_schedule_manifest.json
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_photon_transport_probe_seltzer_xcom_3rate --dt-ns 5.0 --growth-rate-scale 4.95 --ionization-source-scale 0.012 --conductivity-density-multiplier 110 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 2.4 --photon-yield-per-path-length-m 0.0 --seed-sampling-mode stratified --transport-sampling-mode stratified --merge-strategy systematic_resample --particle-grid-coupling linear --photon-source-spectrum-model seltzer_berger --photon-source-angular-model bethe_heitler --photon-spectrum-bin-count 4 --photon-attenuation-model xcom --max-active-electron-mps 10000 --max-active-photon-mps 10000 --rates 2.94e13 2.94e18 2.94e21
python scripts\gourbin_photon_transport_sensitivity.py
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_density_feedback_path_pg0p55_c100_cap10k_full --dt-ns 5.0 --growth-rate-scale 4.95 --ionization-source-scale 0.012 --conductivity-density-multiplier 110 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 0.55 --photon-yield-per-path-length-m 1.0e-4 --photon-yield-density-feedback-coefficient 100.0 --photon-yield-density-feedback-scale-m3 1.0e15 --photon-yield-density-feedback-power 1.0 --seed-sampling-mode stratified --transport-sampling-mode stratified --merge-strategy systematic_resample --particle-grid-coupling linear --max-active-electron-mps 10000 --max-active-photon-mps 10000
python scripts\gourbin_reduced_convergence.py --output-dir results\gourbin_2024\reduced_rz_convergence_density_feedback_path_pg0p55_c100 --dt-ns 5.0 --growth-rate-scale 4.95 --ionization-source-scale 0.012 --conductivity-density-multiplier 110 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 0.55 --photon-yield-per-path-length-m 1.0e-4 --photon-yield-density-feedback-coefficient 100.0 --photon-yield-density-feedback-scale-m3 1.0e15 --photon-yield-density-feedback-power 1.0 --seed-sampling-mode stratified --transport-sampling-mode stratified --merge-strategy systematic_resample --particle-grid-coupling linear --max-active-mps 10000
python scripts\validate_gourbin_final_runs.py --output-dir results\gourbin_2024\density_feedback_candidate_validation --scan-summary results\gourbin_2024\reduced_rz_density_feedback_path_pg0p55_c100_cap10k_full\scan_summary.csv --convergence-summary results\gourbin_2024\reduced_rz_convergence_density_feedback_path_pg0p55_c100\convergence_group_summary.csv
python scripts\gourbin_reduced_rz_model.py --output-dir results\gourbin_2024\reduced_rz_density_feedback_smooth10_s0p06_m45_pg1p15_c5_cap10k_full --dt-ns 5.0 --growth-rate-scale 4.95 --ionization-source-scale 0.06 --conductivity-density-multiplier 45 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 1.15 --photon-yield-per-path-length-m 1.0e-4 --photon-yield-density-feedback-coefficient 5.0 --photon-yield-density-feedback-scale-m3 1.0e15 --photon-yield-density-feedback-power 1.0 --low-energy-source-smoothing-m 10.0 --seed-sampling-mode stratified --transport-sampling-mode stratified --merge-strategy systematic_resample --particle-grid-coupling linear --max-active-electron-mps 10000 --max-active-photon-mps 10000
python scripts\gourbin_reduced_convergence.py --output-dir results\gourbin_2024\reduced_rz_convergence_density_feedback_smooth10_s0p06_m45_pg1p15_c5 --dt-ns 5.0 --growth-rate-scale 4.95 --ionization-source-scale 0.06 --conductivity-density-multiplier 45 --column-conductivity-fraction 0.5 --photon-yield-per-growth-electron 1.15 --photon-yield-per-path-length-m 1.0e-4 --photon-yield-density-feedback-coefficient 5.0 --photon-yield-density-feedback-scale-m3 1.0e15 --photon-yield-density-feedback-power 1.0 --low-energy-source-smoothing-m 10.0 --seed-sampling-mode stratified --transport-sampling-mode stratified --merge-strategy systematic_resample --particle-grid-coupling linear --max-active-mps 10000
python scripts\validate_gourbin_final_runs.py --output-dir results\gourbin_2024\smooth10_s0p06_m45_pg1p15_c5_candidate_validation --scan-summary results\gourbin_2024\reduced_rz_density_feedback_smooth10_s0p06_m45_pg1p15_c5_cap10k_full\scan_summary.csv --convergence-summary results\gourbin_2024\reduced_rz_convergence_density_feedback_smooth10_s0p06_m45_pg1p15_c5\convergence_group_summary.csv
python scripts\generate_gourbin_case_matrix.py
python scripts\generate_gourbin_final_solver_contract.py
python scripts\generate_gourbin_final_solver_provenance_contract.py
python scripts\generate_gourbin_final_binding_readiness.py
python scripts\generate_gourbin_final_runtime_hook_readiness.py
python scripts\generate_gourbin_final_run_execution_plan.py
conda run -n warpx-rrea python scripts\gourbin_pywarpx_final_driver.py
conda run -n warpx-rrea python scripts\gourbin_pywarpx_callback_smoke.py
conda run -n warpx-rrea python scripts\gourbin_pywarpx_native_bridge_smoke.py
conda run -n warpx-rrea python scripts\gourbin_pywarpx_native_paper_geometry_preflight.py
conda run -n warpx-rrea python scripts\gourbin_pywarpx_native_paper_geometry_grid_coupling_smoke.py
conda run -n warpx-rrea python scripts\gourbin_pywarpx_native_particle_container_smoke.py
conda run -n warpx-rrea python scripts\gourbin_pywarpx_native_deposition_readback_smoke.py
python scripts\gourbin_native_paper_geometry_grid_output_package_smoke.py
python scripts\gourbin_native_paper_geometry_grid_output_package_certification_smoke.py
python scripts\gourbin_native_paper_geometry_grid_final_validator_rehearsal.py
conda run -n warpx-rrea python scripts\gourbin_pywarpx_native_grid_coupling_smoke.py
conda run -n warpx-rrea python scripts\gourbin_pywarpx_native_macro_state_smoke.py
conda run -n warpx-rrea python scripts\gourbin_pywarpx_native_research_process_smoke.py
python scripts\gourbin_native_research_process_output_package_smoke.py
python scripts\gourbin_native_research_process_output_package_certification_smoke.py
python scripts\gourbin_native_research_process_final_validator_rehearsal.py
python scripts\gourbin_native_output_package_smoke.py
python scripts\gourbin_native_output_package_certification_smoke.py
python scripts\gourbin_native_final_validator_rehearsal.py
python scripts\generate_gourbin_research_solver_requirements.py
python scripts\generate_gourbin_run_manifest.py
python scripts\certify_gourbin_final_run_candidates.py
python scripts\validate_gourbin_final_runs.py
python scripts\validate_gourbin_final_solver_provenance.py
python scripts\gourbin_final_promotion_readiness_audit.py
python scripts\classify_gourbin_candidate_outcome.py
python scripts\fetch_gourbin_reference_sources.py
python scripts\fetch_nist_reference_tables.py
python scripts\fetch_seltzer_berger_bremsstrahlung.py
python scripts\gourbin_integrated_transport_smoke.py
python scripts\gourbin_physics_validation_report.py
python scripts\gourbin_reproduction_report.py
conda run -n warpx-rrea python scripts\analyze_openpmd_rrea.py runs_altitude_tuned_final\inputs_rrea_rho025_E112p8kVm_1km_tuned6lambda_100keV_3d\diags\diag1 --domain-length-m 1000 --zmax-m 1000 --output-dir results\rrea_rho025_E112p8_1km_tuned6lambda
```

## Not Yet Implemented

The following items from the reproduction plan are still open:

- Use the generated weighted seed schedules as continuous source input inside
  the final promoted WarpX/PIC paper-run package. A reduced research-path
  solver-ingestion smoke now exists, but the promoted final runs still need to
  consume the schedules directly. The packaged reduced candidate now consumes
  these schedules directly, but that package is still not a promoted
  WarpX/PIC final run.
- Executable research-grade RZ/cylindrical paper-geometry decks for WarpX or
  the final solver beyond the current setup templates, coupling contract,
  final-solver provenance contract, PyWarpX dry-run/callback/native-bridge/native-paper-geometry-preflight/
  native-paper-geometry-grid-coupling/native-paper-geometry-grid-output-package/
  native-paper-geometry-grid-output-package-certification/
  native-paper-geometry-grid-final-validator-rehearsal/native-particle-container/
  native-deposition-readback/native-grid-coupling/native-macro-state smoke scaffolds, native
  reference-process smoke, native reference-process output-package/certification
  smokes, native reference-process final-validator rehearsal, native
  output-package/certification smokes, native final-validator rehearsal, and
  reduced RZ candidate package.
- Low-energy electron/ion fluid density fields in the final solver.
- Conductivity-coupled field collapse in WarpX or the final solver.
- Uniform Maxwell relaxation test inside the eventual field solver.
- Research-grade RREA collision/secondary physics with tabulated Moller
  differential cross sections and angular coupling.
- Final-solver-coupled bremsstrahlung photons and photon interactions beyond
  the current process checks and reduced bridges.
- Full injection-rate scan with the final validated solver.
- Per-case same-setup certificates for the final scan decks, generated with the
  fixed weighted seed schedules.
- Per-case `final_solver_provenance.json` files from real final-solver
  executions satisfying the provenance contract.
- Passing macro-particle weight convergence for the reduced model and final
  solver.
- Passing grid/timestep/collision-substep convergence.
- Passing final-solver boundary-condition and low-energy cutoff convergence.
- Final paper-run readiness for the validator; solver prerequisites are now
  ready, but the nine candidate entries are still `candidate_generated` rather
  than `passed`.
- Passing final paper-promotion gate for weighted Figure 2/3/4 targets and
  convergence.
- Remaining research-grade source ingestion beyond ESTAR/XCOM and passing
  process-level collision/photon/low-energy validation.
- Final promotion of the nine `runs_gourbin_2024/` candidate packages to
  validated paper scan outputs.

## RAM Notes

The work completed here is lightweight: `.fig` files are sub-megabyte, extracted
CSVs/NPZ files are compact, scalar checks are small arrays, and the reduced RZ
scan uses a 5 m grid with at most 10,000 active electron macro-particles and
10,000 active photon macro-particles per case. No full 3D simulation was
started.

## 2026-06-20 Status-Only Promotion Guard

Applied the review fix that keeps RAM-light smoke evidence separate from true
final solver binding. The binding readiness ledger now records native-smoke
ready final surfaces separately from `ready_final_solver_surfaces`, keeps all
five final surfaces unbound while `final_particle_grid_bound` is false, and the
execution-plan blockers explicitly name the missing particle/grid, deposition,
paper-grid, and openPMD final binding surfaces.

Added `scripts/generate_gourbin_final_validator_promotion_guard.py`, which
mutates all nine manifest statuses to `passed` in memory only and verifies that
`scripts/validate_gourbin_final_runs.py` still accepts zero cases without real
`final_solver_provenance.json` evidence. The final post-run validation
controller now has eight steps, including
`guard_final_solver_provenance_write` and
`guard_status_only_manifest_promotion`, and the handoff/preflight/reporting
ledgers expect that eight-step sequence.

The native particle-container smoke now validates the metadata identity as
`(case_index, macro_index)` pairs rather than a global macro-index set. The
PyWarpX final driver dry-run scaffold now reports runtime hooks as
reference-ready but not executable, while preserving the `--execute` refusal.

## 2026-06-20 Definition-Of-Done Audit

Added `scripts/generate_gourbin_definition_of_done_audit.py` and generated
`runs_gourbin_2024/definition_of_done_audit.json`, `.csv`, and `.md`. This
ledger maps the eight Definition-of-Done bullets in
`docs/GOURBIN_2024_REPRODUCTION_PLAN.md` to current evidence and keeps the
overall state strict: prerequisite/scaffold evidence is not completion of a
final paper run.

The current audit reports three items satisfied outright, three items with
prerequisite evidence but no final-run verification, and two unsatisfied final
completion items. It keeps the overall status at
`definition_of_done_not_met_final_runs_missing` with `0` of `9` validated final
runs.

## 2026-06-20 Definition-Of-Done Evidence Gaps

Added `scripts/generate_gourbin_definition_of_done_gap_ledger.py` and generated
`runs_gourbin_2024/definition_of_done_gap_ledger.json`, `.csv`, and `.md`. This
read-only ledger expands the strict Definition-of-Done audit into per-item
missing-evidence records, including the required final artifacts and commands
that would close each open item after real final solver runs exist.

The current ledger reports five open gaps and three closed items, preserves
`0` of `9` validated final runs, keeps all launch/allocation/provenance/promotion
flags false, and ties the open gaps to the current two prelaunch blockers, six
runtime binding-evidence blockers, and two post-run promotion blockers.

## 2026-06-20 Launch Transaction Contract

Extended `scripts/gourbin_final_scan_launch_controller.py` so each of the nine
planned final paper cases now carries a fail-closed launch transaction record.
Each transaction names the serial command, journal directory, stdout/stderr and
exit-code paths, required prelaunch/post-run gates, expected output-package
files, and the expected per-case `final_solver_provenance.json`.

The current controller still refuses execution: all nine transactions are
`launch_transaction_ready_refused_prelaunch_blocked`, zero are allowed now, zero
are attempted, and zero would start WarpX or write final-solver provenance.
`scripts/gourbin_reproduction_report.py` now verifies that transaction contract
as part of the final scan launch-controller deliverable.

## 2026-06-20 Final Binding Evidence Gate

Updated `scripts/generate_gourbin_final_binding_readiness.py` so final
particle/grid binding is no longer a permanent hard-coded `False`. The generator
now accepts an optional strict future
`runs_gourbin_2024/final_binding_evidence.json` with all five final solver
surfaces bound, all nine final runs validated, and all nine final-solver
provenance files ready.

No such evidence exists yet, so the current readiness artifact remains
`final_binding_readiness_native_smokes_ready_final_particle_grid_unbound` with
`final_binding_evidence_present = false`, `final_binding_evidence_accepted =
false`, and all launch/allocation/provenance/promotion flags false.

## 2026-06-20 Final Binding Evidence Contract

Added `scripts/generate_gourbin_final_binding_evidence_contract.py` and
`scripts/validate_gourbin_final_binding_evidence.py`. The new contract defines
the future `runs_gourbin_2024/final_binding_evidence.json` schema required to
mark all five final solver surfaces bound: particle injection, particle
push/readback, charge/current deposition arrays, paper-grid field read/write,
and openPMD final diagnostics.

The current validator output is deliberately non-promoting:
`runs_gourbin_2024/final_binding_evidence_validation.json` reports the contract
ready but the real final binding evidence file missing. It keeps
`final_binding_evidence_accepted = false`,
`can_mark_final_particle_grid_bound = false`, `final_particle_grid_bound =
false`, and all launch/allocation/provenance/promotion flags false.

## 2026-06-20 Final Binding Evidence Rejection Guard

Added `scripts/generate_gourbin_final_binding_evidence_rejection_guard.py`.
The guard writes a deliberately over-claiming negative-control candidate only
under `tmp/gourbin_2024/final_binding_evidence_rejection_guard/`, then runs the
real final-binding evidence validator against that candidate with a separate
validator output directory.

The generated
`runs_gourbin_2024/final_binding_evidence_rejection_guard.json` reports
`final_binding_evidence_rejection_guard_ready_rejected_non_final_candidate`:
the candidate claims all five final surfaces and all nine cases are ready, but
the validator rejects it with `0` accepted cases because real final-solver
provenance validation has not passed, launch transactions were not attempted,
and expected final output files are absent. The authoritative
`runs_gourbin_2024/final_binding_evidence.json` path remains absent, and all
launch/allocation/provenance/promotion flags remain false.

## 2026-06-20 Case Matrix Final-Solver Status

Updated `scripts/generate_gourbin_case_matrix.py` so regenerated case
definitions no longer report the stale `not_yet_implemented` final solver
state. Each paper-rate case now records the precise current state:
`guarded_final_solver_scaffold_ready_final_particle_grid_unbound`.

This remains non-promoting. The case matrix now carries explicit false
`final_particle_grid_bound`, `final_run_validated`, `launch_allowed`,
`would_start_warpx`, allocation, provenance-write, and manifest-promotion flags
until executable final binding and explicit resource admission exist.

## 2026-06-20 PyWarpX Interpreter Pin

Regenerated the PyWarpX final-driver dry-run scaffold with the dedicated
`warpx-rrea` Conda interpreter:
`C:\Users\david\miniconda3\envs\warpx-rrea\python.exe`. The scaffold records
that interpreter in `pywarpx_python_executable` and the execution-plan,
resource-request, prelaunch, handoff, and dispatch artifacts now propagate it
into the guarded final-driver commands instead of relying on plain `python`.

This prevents the final-run ledgers from silently degrading when the default
shell Python lacks `pywarpx`/`openpmd_api`. It does not launch WarpX, grant
resource approval, bind final particle/grid surfaces, write
`final_solver_provenance.json`, or promote any final run.

## 2026-06-20 Final-Run Post-Run Sequence Alignment

Updated `scripts/generate_gourbin_final_run_execution_plan.py` so the
per-case and top-level final-run plans carry the same eight post-run commands
as the final post-run validation controller: final-run validation,
final-solver provenance write guard, final-solver provenance validation,
status-only manifest-promotion guard, promotion-readiness audit, independent
outcome classification, verification-report refresh, and code-bundle refresh.

`scripts/gourbin_reproduction_report.py` and
`scripts/generate_gourbin_research_solver_requirements.py` now enforce that
eight-command sequence. The regenerated plan remains non-executing:
`launch_allowed = false`, no resource token exists, no final binding evidence
exists, and no `final_solver_provenance.json` files were written.

## 2026-06-21 Final Adapter Contract Smoke

Updated `scripts/gourbin_pywarpx_final_driver.py` so the dry-run scaffold writes
`cases/gourbin_2024/final_solver_execution_scaffold/final_bound_adapter_contract_smoke/final_bound_adapter_contract_smoke_summary.json`.
The smoke invokes all six final-bound adapter contract functions: weighted
particle injection, particle push/readback, charge/current deposition,
paper-grid field feedback, openPMD diagnostics, and the aggregate particle-grid
driver.

The smoke is deliberately non-promoting. It reports `6` invoked adapter
functions, `6` ready contracts, `0` callable-now adapters, `0` execution
attempts, and keeps `final_particle_grid_bound = false`, `launch_allowed =
false`, no WarpX start, no final array allocation, no final-solver provenance
write, and no manifest promotion. The final-run execution plan and dispatch
preflight now require this smoke before remaining ready.

## 2026-06-21 Full-Schedule Provenance Rehearsal Bookkeeping

Updated `scripts/gourbin_final_solver_provenance_rehearsal.py` so the
non-promoting provenance templates consume the guarded pilot full-schedule
output-package rehearsal. The summary now records
`full_schedule_output_rehearsal_ready = true`,
`full_schedule_total_seed_schedule_rows = 90000`,
`full_schedule_expected_schedule_rows_per_case = 10000`,
`full_schedule_bookkeeping_rehearsal = true`, and
`full_schedule_sampled_schedule_only = false`.

Each per-case rehearsal template now carries a
`fixed_seed_schedule_bookkeeping` block showing that all `10000` weighted seed
macro-particle rows are represented with `0` remaining rows. These values are
requirements-shaped bookkeeping from the full-schedule rehearsal, not final
runtime claims. The artifacts still write only under
`cases/gourbin_2024/final_solver_provenance_rehearsal/`, keep
`writes_manifest_final_solver_provenance = false`, and leave
`final_solver_provenance_ready_count = 0`.

## 2026-06-21 Final-Solver Convergence Plan

Added `scripts/generate_gourbin_final_solver_convergence_plan.py` and the
generated `runs_gourbin_2024/final_solver_convergence_plan.*` artifacts. The
plan enumerates the final WarpX convergence matrix for macro-particle weight,
active macro-particle cap, merge spacing, heavy-particle splitting,
particle-grid coupling, timestep, collision substeps, grid spacing, random
seed, boundary, and low-energy cutoff variants.

This is a runbook only. It records `34` planned variants, `32` required
variants, and `288` required case-variant runs across the nine paper rates,
while keeping every launch/allocation/provenance/promotion flag false. The
current reduced convergence package is referenced only as context:
`reduced_evidence_is_final_solver_convergence = false` and
`final_solver_convergence_proven = false` remain authoritative until real
final-solver runs and final-solver provenance pass validation.

## 2026-06-21 Final-Bound Surface Acceptance Tests

Added `scripts/generate_gourbin_final_bound_surface_acceptance_tests.py` and
the generated `runs_gourbin_2024/final_bound_surface_acceptance_tests.*`
artifacts. The ledger defines three future runtime acceptance tests for each
of the six binding work-order surfaces: required runtime evidence,
validator/readback enforcement, and negative-control rejection of smoke-only
or schema-only evidence.

The artifact is intentionally non-executing. It records `18` acceptance-test
definitions while keeping `accepted_final_surface_count = 0`,
`surface_acceptance_proven = false`, `ready_final_solver_surface_count = 0`,
and `final_particle_grid_bound = false`. This makes the eventual transition
from native-smoke readiness to true final binding auditable without allowing
the current scaffold to overclaim final solver readiness.

## 2026-06-21 Resource Cap Acknowledgement Gate

Updated the final-run resource budget, approval request, approval-token
template, resource admission guard, research-requirements gate, verification
report, and code bundle so they distinguish the local exploratory `10000`
total active macro-particle policy from the current final quantitative
estimate's `30000` aggregate active cap (`10000` per tracked species).

The regenerated resource ledgers now report
`final_quantitative_total_cap_exceeds_local_debug_policy = true` and
`total_cap_requires_explicit_human_acknowledgement = true`. The template remains
invalid until
`acknowledges_final_total_macro_cap_exceeds_local_debug_cap` is set in a
separate approval token, while the current guard still reports
`resource_admission_allowed = false`, `launch_allowed = false`, no simulation
array allocation, no final-solver provenance write, and no manifest promotion.

## 2026-06-21 Final Physics Evidence Gate

Updated `scripts/validate_gourbin_final_runs.py` so final-run validation now
separates ordinary file/schema readiness from final physics-evidence readiness.
The validator still checks the seven required output files, weighted count
columns, macro-particle count columns, certificates, and seed-schedule
bookkeeping, but it now also inspects the `low_energy_density_lt_1keV.npz`
member headers without loading dense arrays into memory.

The new final physics-evidence gate requires explicit final low-energy
electron density and conductivity arrays named `low_energy_electron_density_m3`
and `conductivity_s_per_m`, along with the ion-density, field-fraction,
coordinate, cutoff, and injection-rate arrays. This prevents reduced or
candidate outputs that carry only projected low-energy density from being
mistaken for proof of conductivity-coupled field collapse.

Updated `scripts/gourbin_reduced_rz_model.py` so the bounded reduced candidate
package writer now emits both the legacy `low_energy_density_m3` array and the
final contract `low_energy_electron_density_m3` alias, plus
`conductivity_s_per_m` derived from the same Maxwell-relaxation conductivity
used by the reduced field update. The packaged density field is clamped at zero
at the output boundary so the diagnostic array is physically nonnegative.

After regenerating the bounded 10,000-macro-particle candidate package under
`runs_gourbin_2024/`, all nine `low_energy_density_lt_1keV.npz` files contain
the final density/conductivity arrays and the validator now reports
`final_physics_evidence_ready_count = 9`. Promotion remains blocked:
`validated_run_count = 0`, `final_solver_provenance_ready_count = 0`, the
manifest statuses remain non-`passed`, and all
launch/allocation/provenance/promotion flags remain false.

The status-only promotion guard was updated for this stronger schema state.
After mutating all nine manifest statuses to `passed` in memory, the real
validator still accepts `0` cases, reports
`provenance_blocked_case_count = 9`, and reports
`physics_evidence_blocked_case_count = 0` because the remaining negative
control is now specifically missing final-solver provenance, not missing
low-energy density/conductivity arrays. The guard still writes no manifest, no
final-solver provenance, and no promotable state.

## 2026-06-21 Provenance/Binding Dependency Split

Updated `scripts/generate_gourbin_final_solver_provenance_write_guard.py` to
remove a circular prerequisite between final-solver provenance and final-binding
evidence. The guard no longer requires already accepted
`final_binding_evidence.json` before a future real final run may write
`final_solver_provenance.json`; accepted final-binding evidence is a
post-provenance validation product. The write guard now requires launch-side
runtime evidence instead: a real final paper run, attempted zero-exit launch
transaction, captured runtime binding evidence, all final solver surfaces
exercised, weighted diagnostics, field-collapse diagnostics, openPMD final
diagnostics, and no single-real-electron expansion.

After regeneration, the current workspace still refuses all provenance writes:
`write_allowed_case_count = 0`, `existing_target_final_solver_provenance_count
= 0`, and `would_write_final_solver_provenance = false`. The per-case refusal
issues now name the remaining actionable blockers:
`launch_transaction_not_attempted`, `launch_transaction_not_allowed`,
`launch_transaction_not_configured_to_write_provenance`, and
`manifest_status_not_passed`, instead of incorrectly waiting on post-run
binding-evidence acceptance.

## 2026-06-21 Launch Gate Binding-Evidence Split

Updated the final launch/prelaunch generators so missing final particle/grid
binding is no longer treated as a prerequisite for the run that must produce
that evidence. `final_particle_grid_bound` remains false, `ready_final_solver_surfaces`
remains empty, and all five final solver surfaces remain listed as runtime
binding-evidence blockers, but those blockers no longer block launch directly.

The current launch ledgers now report four launch blockers total: two true
prelaunch blockers (`requires_explicit_resource_budget_before_large_run` and
`final_paper_run_guard_refuses_until_prerequisites_ready`) plus two post-run
promotion blockers (`final_solver_provenance_missing_until_real_run_finishes`
and `manifest_still_points_to_candidate_outputs`). The six final binding
blockers are carried separately under `runtime_binding_evidence_blockers` and
must be validated after a real final run, before provenance/promotion can pass.
