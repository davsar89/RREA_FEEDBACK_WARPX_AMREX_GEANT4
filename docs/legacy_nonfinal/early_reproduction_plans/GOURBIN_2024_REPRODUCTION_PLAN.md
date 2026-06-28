# Plan to Reproduce Gourbin and Celestin 2024 Self-Quenching Results

This plan targets the paper:

Gourbin, P. and Celestin, S. (2024), "On the Self-Quenching of Relativistic
Runaway Electron Avalanches Producing Terrestrial Gamma Ray Flashes",
Geophysical Research Letters, 51, e2023GL107488.

Local source inspected:

- `Geophysical Research Letters - 2024 - Gourbin - On the Self-Quenching of Relativistic Runaway Electron Avalanches Producing.pdf`

Author figure data source discovered from the paper and checked through the
Figshare API:

- `https://figshare.com/articles/figure/Gourbin_Celestin_GRL_2023/24608922`
- API endpoint: `https://api.figshare.com/v2/articles/24608922`
- Files: `Figure1.fig`, `Figure2.fig`, `Figure3.fig`, `Figure4.fig`

The reproduction must use macro-particle electrons. It must not attempt to
represent single real electrons one by one.

## 0. Independent Assessment Principle

The purpose is an independent or semi-independent physical assessment, not an
overfit to the Gourbin/Celestin plots. The workflow must therefore be:

1. Fix the physical setup before judging the output:
   - altitude/density,
   - domain geometry,
   - acceleration-zone extent and field,
   - source region, source energy, and injection rates,
   - deterministic weighted seed macro-particle schedule,
   - macro-particle weighting and convergence policy.
2. Run WarpX or the final WarpX-coupled solver from that setup.
3. Measure the same physical quantities with weighted diagnostics:
   - low-energy electron density `< 1 keV`,
   - high-energy electron count `>= 1 MeV`,
   - photon count `>= 1 keV`,
   - electric-field profile/collapse metrics,
   - macro-particle counts as a numerical-noise/RAM diagnostic.
4. Compare to Gourbin/Celestin only after the run:
   - same effect emerges,
   - same effect emerges at a different scale,
   - effect is absent,
   - or the deck lacked the physics needed to assess it.

Do not tune the field, geometry, source, or transport coefficients just to make
the extracted figures match. Sensitivity studies are allowed, but they must be
labeled as sensitivity studies and not promoted as independent reproduction
evidence until the setup and convergence tests are fixed.

Decision classes for every candidate result:

- `same_effect_emerges`: the same qualitative effects appear and the
  predeclared weighted density, electron, photon, field-collapse, and
  convergence gates pass.
- `same_effect_shifted_scale`: the same qualitative effects appear, but the
  transition rate, final count, density scale, or collapse time differs beyond
  tolerance.
- `effect_absent`: the same setup and required physics are present, convergence
  is acceptable, and one or more claimed effects do not appear.
- `not_evaluable`: the run lacks same-setup conditions, field feedback,
  low-energy conductivity, photon physics, required diagnostics, or convergence
  evidence.

The final report should prefer these classes over wording like "matched" or
"failed to match", because the question is whether the physics emerges from the
same setup, not whether we can overfit a curve.
In the current non-final workspace, `runs_gourbin_2024/independent_outcome_classification.json`
keeps `decision_class` final-safe: all effect decisions remain `not_evaluable`
until all nine final runs validate. Candidate-only effect labels are preserved
separately as `candidate_effect_decision_class`, so reduced or schema-rehearsal
outputs cannot be mistaken for final reproduction claims.

Current independent-assessment artifacts:

- `results/rrea_rho025_E112p8_1km_tuned6lambda/gourbin_independent_observables.json`
- `results/gourbin_2024/warpx_independent_assessment/assessment.md`
- `results/gourbin_2024/same_setup_certification/current_1km_whole_field.md`
- `cases/gourbin_2024/seed_schedules/seed_schedule_manifest.json`
- `results/gourbin_2024/seed_schedule_loader_smoke/seed_schedule_loader_smoke_summary.json`
- `results/gourbin_2024/reduced_rz_seed_schedule_source_smoke/scan_summary.csv`
- `results/gourbin_2024/reduced_rz_density_feedback_smooth10_s0p06_m45_pg1p15_c5_schedule_source_cap10k_full/scan_summary.csv`
- `results/gourbin_2024/smooth10_s0p06_m45_pg1p15_c5_schedule_source_candidate_validation/run_validation_report.json`
- `cases/gourbin_2024/warpx_rz_templates/warpx_rz_template_manifest.json`
- `cases/gourbin_2024/final_solver_contract/final_solver_contract.json`
- `cases/gourbin_2024/final_solver_provenance_contract/final_solver_provenance_contract.json`
- `cases/gourbin_2024/final_binding_evidence_contract/final_binding_evidence_contract.json`
- `cases/gourbin_2024/final_solver_provenance_rehearsal/final_solver_provenance_rehearsal_summary.json`
- `cases/gourbin_2024/final_solver_execution_scaffold/execution_scaffold_summary.json`
- `cases/gourbin_2024/final_solver_execution_scaffold/final_bound_adapter_contract_smoke/final_bound_adapter_contract_smoke_summary.json`
- `cases/gourbin_2024/final_solver_execution_scaffold/ram_light_combined_particle_grid_binding_pilot/final_driver_output_package_rehearsal/final_driver_output_package_rehearsal_summary.json`
- `cases/gourbin_2024/final_solver_execution_scaffold/ram_light_combined_particle_grid_binding_pilot/final_driver_full_schedule_output_package_rehearsal/final_driver_full_schedule_output_package_rehearsal_summary.json`
- `cases/gourbin_2024/final_solver_execution_scaffold/ram_light_combined_particle_grid_binding_pilot/final_driver_full_schedule_output_package_rehearsal/final_driver_full_schedule_output_package_certification_summary.json`
- `cases/gourbin_2024/final_solver_execution_scaffold/ram_light_combined_particle_grid_binding_pilot/final_driver_full_schedule_output_package_rehearsal/final_driver_full_schedule_validator_rehearsal_summary.json`
- `cases/gourbin_2024/final_solver_execution_scaffold/final_paper_post_clearance_dispatch_rehearsal/final_paper_post_clearance_dispatch_plan/final_driver_final_paper_post_clearance_dispatch_plan_summary.json`
- `cases/gourbin_2024/final_solver_callback_smoke/callback_smoke_summary.json`
- `cases/gourbin_2024/final_solver_native_bridge_smoke/native_bridge_smoke_summary.json`
- `cases/gourbin_2024/final_solver_native_paper_geometry_preflight/native_paper_geometry_preflight_summary.json`
- `cases/gourbin_2024/final_solver_native_paper_geometry_grid_coupling_smoke/native_paper_geometry_grid_coupling_summary.json`
- `cases/gourbin_2024/final_solver_native_particle_container_smoke/native_particle_container_smoke_summary.json`
- `cases/gourbin_2024/final_solver_native_combined_particle_grid_binding_smoke/native_combined_particle_grid_binding_smoke_summary.json`
- `cases/gourbin_2024/final_solver_native_integrated_process_binding_smoke/native_integrated_process_binding_smoke_summary.json`
- `cases/gourbin_2024/final_solver_native_deposition_readback_smoke/native_deposition_readback_smoke_summary.json`
- `cases/gourbin_2024/final_solver_native_paper_geometry_grid_output_package_smoke/native_paper_geometry_grid_output_package_smoke_summary.json`
- `cases/gourbin_2024/final_solver_native_paper_geometry_grid_output_package_smoke/native_paper_geometry_grid_output_package_certification_summary.json`
- `cases/gourbin_2024/final_solver_native_paper_geometry_grid_output_package_smoke/native_paper_geometry_grid_final_validator_rehearsal_summary.json`
- `cases/gourbin_2024/final_solver_native_grid_coupling_smoke/native_grid_coupling_smoke_summary.json`
- `cases/gourbin_2024/final_solver_native_macro_state_smoke/native_macro_state_smoke_summary.json`
- `cases/gourbin_2024/final_solver_native_research_process_smoke/native_research_process_smoke_summary.json`
- `cases/gourbin_2024/final_solver_native_research_process_output_package_smoke/native_research_process_output_package_smoke_summary.json`
- `cases/gourbin_2024/final_solver_native_research_process_output_package_smoke/native_research_process_output_package_certification_summary.json`
- `cases/gourbin_2024/final_solver_native_research_process_output_package_smoke/native_research_process_final_validator_rehearsal_summary.json`
- `cases/gourbin_2024/final_solver_native_output_package_smoke/native_output_package_smoke_summary.json`
- `cases/gourbin_2024/final_solver_native_output_package_smoke/native_output_package_certification_summary.json`
- `cases/gourbin_2024/final_solver_native_output_package_smoke/native_final_validator_rehearsal_summary.json`
- `runs_gourbin_2024/candidate_same_setup_certification_summary.json`
- `runs_gourbin_2024/run_validation_report.json`
- `runs_gourbin_2024/final_solver_provenance_validation.json`
- `runs_gourbin_2024/final_binding_evidence_validation.json`
- `runs_gourbin_2024/final_binding_evidence_rejection_guard.json`
- `runs_gourbin_2024/final_binding_evidence_write_guard.json`
- `runs_gourbin_2024/final_binding_readiness.json`
- `runs_gourbin_2024/final_binding_work_order.json`
- `runs_gourbin_2024/final_binding_implementation_trace.json`
- `runs_gourbin_2024/final_runtime_hook_readiness.json`
- `runs_gourbin_2024/final_run_execution_plan.json`
- `runs_gourbin_2024/final_resource_budget_readiness.json`
- `runs_gourbin_2024/final_resource_approval_request.json`
- `runs_gourbin_2024/final_resource_approval_token_template.json`
- `runs_gourbin_2024/final_resource_admission_guard.json`
- `runs_gourbin_2024/final_resource_admission_rehearsal/final_resource_admission_rehearsal_summary.json`
- `runs_gourbin_2024/final_dispatch_confirmation_guard.json`
- `runs_gourbin_2024/final_dispatch_confirmation_token_template.json`
- `runs_gourbin_2024/final_prelaunch_audit.json`
- `runs_gourbin_2024/final_prelaunch_clearance_rehearsal.json`
- `runs_gourbin_2024/final_scan_launch_controller.json`
- `runs_gourbin_2024/final_launch_handoff.json`
- `runs_gourbin_2024/final_dispatch_preflight.json`
- `runs_gourbin_2024/final_postrun_validation_controller.json`
- `runs_gourbin_2024/definition_of_done_audit.json`
- `runs_gourbin_2024/definition_of_done_gap_ledger.json`
- `runs_gourbin_2024/final_promotion_readiness_audit.json`
- `runs_gourbin_2024/independent_outcome_classification.json`
- `results/gourbin_2024/reduced_rz_transition_source_sensitivity/transition_source_sensitivity_summary.json`
- `results/gourbin_2024/reduced_rz_rng_variance_decomposition/rng_variance_summary.json`
- `results/gourbin_2024/reduced_rz_convergence_stratified_transport/convergence_group_summary.csv`
- `results/gourbin_2024/reduced_rz_macro_representation_sensitivity/macro_representation_summary.json`
- `results/gourbin_2024/convergence_summary.csv`
- `results/gourbin_2024/convergence/convergence_evidence_manifest.json`
- `results/gourbin_2024/reduced_rz_photon_transport_sensitivity/photon_transport_sensitivity_summary.json`
- `results/gourbin_2024/density_feedback_candidate_validation/run_validation_report.json`
- `results/gourbin_2024/reduced_rz_density_feedback_smooth10_s0p06_m45_pg1p15_c5_cap10k_full/scan_summary.csv`
- `results/gourbin_2024/reduced_rz_convergence_density_feedback_smooth10_s0p06_m45_pg1p15_c5/convergence_group_summary.csv`
- `results/gourbin_2024/smooth10_s0p06_m45_pg1p15_c5_candidate_validation/run_validation_report.json`
- `results/gourbin_2024/reduced_rz_convergence_stratified_transport_resample/convergence_group_summary.csv`
- `results/gourbin_2024/reduced_rz_param_g4p95_s0p012_m110_pg2p4_py0_strat_transport_resample_cap10k_full/scan_summary.csv`
- `results/gourbin_2024/reduced_rz_convergence_stratified_transport_resample_linear_grid/convergence_group_summary.csv`
- `results/gourbin_2024/reduced_rz_param_g4p95_s0p012_m110_pg2p4_py0_strat_transport_resample_linear_grid_cap10k_full/scan_summary.csv`
- `results/gourbin_2024/reduced_rz_param_g4p95_s0p012_m110_pg2p4_py0_strat_transport_cap10k_full/scan_summary.csv`

Final paper decks and packaged candidate runs must also carry per-case
same-setup evidence. WarpX input decks are certified by
`scripts/certify_gourbin_same_setup.py`; packaged candidate output directories
are certified by `scripts/certify_gourbin_final_run_candidates.py`. The
final-run validator rejects runs that lack this certificate or whose
certificate does not pass geometry/source, self-quenching, and electron/photon
assessment readiness checks. It also rejects runs whose manifest entry does not
point to the predeclared per-case weighted seed schedule. The schedule is part
of the fixed input condition, not an output-dependent tuning knob.

The current WarpX RZ templates freeze the paper geometry/source setup and carry
per-case certificates showing `geometry_and_source_setup_ok = true`, but they
intentionally do not pass self-quenching or full electron/photon readiness
because the low-energy conductivity feedback and photon modules are not yet
coupled.

The current final-solver coupling contract, PyWarpX dry-run scaffold plus
guarded RAM-light binding pilot, scalar
callback smoke, native bridge smoke, native paper-geometry preflight, native
paper-geometry grid-coupling smoke, native particle-container smoke, native
deposition-array readback smoke, native paper-geometry grid output-package
smoke, native tiny-grid coupling smoke, native macro-state smoke, native
reference-process smoke, native reference-process output-package smoke, native
reference-process output-package certification smoke, native reference-process
final-validator rehearsal, native
output-package smoke, native output-package certification smoke, and native
final-validator rehearsal prove that all nine
fixed weighted seed schedules can be streamed into the planned Python-side
WarpX path without single-real-electron expansion, that the planned schedule,
collision, photon, low-energy density, field-update, and weighted diagnostic
hook skeletons can exchange state in contract order, that those hook skeletons
can be installed through native `libwarpx` callback points in a tiny 16-cell RZ
domain and initialized on the paper `1200 m x 3000 m` RZ extents with a coarse
1,536-cell preflight grid, that paper-domain-shaped coarse grid arrays can
receive weighted low-energy density, ion density, conductivity, finite-region
`Ez` relaxation, and zero-field-above-acceleration bookkeeping, that those
fixed schedule rows can be sampled into a real weighted WarpX electron
particle container on the paper extents, pushed for one native step, and read
back with count, weight, and runtime metadata preserved without expanding to
single-real-electron records, that a real native `rho_fp` MultiFab and the
`current_fp` component arrays can be populated/read back from weighted
macro-particle charge/current deposition on that tiny paper-extent RZ grid,
that a single tiny native execution path can combine weighted particle
injection, one-step push/readback, charge/current deposition readback,
paper-grid field arrays, and openPMD diagnostic readback without promoting the
result to final-run binding. That same combined path is now callable through
`scripts/gourbin_pywarpx_final_driver.py --execute --execution-mode
ram_light_combined_particle_grid_binding_pilot` and records `90`
macro-particles, `final_particle_grid_bound = false`,
`final_run_validated = false`, and `launch_allowed = false`,
that a second tiny native executable smoke now combines the reference-backed
ESTAR, Moller-like, Seltzer-Berger/ESTAR, XCOM, low-energy swarm, and
Maxwell-relaxation callback path with the real weighted particle container,
charge/current deposition arrays, paper-grid fields, and openPMD readback in
one native session while still injecting only `90` sampled macro-particles and
keeping all final-promotion flags false,
that those
paper-domain grid fields can be packaged into the seven validator-style
per-case output files without collapsing them to aggregate projections, with
same-setup/readiness certificates and final-validator rehearsal evidence for
that paper-grid package path, that a tiny final-solver grid can receive
weighted low-energy density, ion density,
conductivity, and `Ez` relaxation updates from those callbacks,
that bounded weighted electron/photon/positron macro-particle arrays with the
contract fields can be carried under the 10,000-record cap, that the native
callback path can call reference-backed ESTAR, bounded Moller-like,
Seltzer-Berger/ESTAR bremsstrahlung, XCOM, low-energy swarm, and
Maxwell-relaxation kernels, that both the native macro-state path and the
native reference-process path can be packaged into the seven validator-style
per-case output files, that those packages can carry same-setup/readiness
certificates, and that the real final validator finds no artifact, schema,
certificate, or seed-schedule bookkeeping errors in the reference-process and
macro-state package paths beyond the intentional non-`passed` manifest status.
The final-solver provenance contract now defines the runtime evidence a
promoted run must carry: frozen paper setup, weighted macro-particle policy,
final solver execution identity, required physics modules, required diagnostics,
and post-run-only author comparison. The final-solver provenance validator
currently reports `0` of `9` cases provenance-ready because all current
candidate packages lack `final_solver_provenance.json` and still carry
non-final candidate/reduced labels. The final promotion readiness audit now
confirms all nine candidate output directories are artifact-ready and all
non-status artifact gates are clean, while promotion remains blocked by missing
final-solver provenance and non-`passed` manifest status. A separate
final-solver provenance rehearsal now builds contract-shaped per-case
provenance templates from the guarded pilot and integrated process/binding
smoke, but writes them only under `cases/` and keeps `0` of `9` cases
final-provenance-ready.
The final-run execution plan now maps all nine paper cases to their frozen RZ
input deck, fixed weighted seed schedule, run directory, required
`final_solver_provenance.json` path, dry-run command, nominal `144,000`-cell by
`668`-step budget, provenance-rehearsal path, and current launch blockers. It
keeps `launch_allowed = false`, records the guarded non-promoting pilot and
non-promoting provenance rehearsal as ready, and keeps the final paper command
blocked by `final_paper_run_guard_refuses_until_prerequisites_ready`. The PyWarpX
driver now also has a `final_paper_run` guard-refusal path that writes a
machine-readable refusal artifact, exits closed, allocates no simulation
arrays, writes no final-solver provenance, and lists the remaining launch
blockers. The plan and refusal artifact now split those blockers into
prelaunch blockers versus post-run promotion blockers, so missing
`final_solver_provenance.json` and candidate manifest labels are tracked as
after-real-run promotion gates rather than evidence required before the run
that creates the provenance.
The seven final runtime hook names now have a stable
reference-backed aggregate implementation and native PyWarpX/libwarpx smoke
evidence. A separate binding-readiness audit now marks real weighted WarpX
particle-array injection, one-step particle push-state readback, charge/current
deposition-array readback, coarse paper-domain grid-field read/write, and
native openPMD diagnostic writing/readback as evidenced by RAM-light native
smokes. It deliberately keeps all five final solver surfaces unbound while
`final_particle_grid_bound = false`, so native smoke evidence cannot be
over-promoted into executable final solver binding. The readiness gate can only
move surfaces into `ready_final_solver_surfaces` from a separate strict future
`runs_gourbin_2024/final_binding_evidence.json` produced by real final solver
runs; that evidence is currently absent. Large runs also require an explicit
resource budget.
The future binding-evidence transition now has its own non-executable contract
at
`cases/gourbin_2024/final_binding_evidence_contract/final_binding_evidence_contract.json`
and a validator at `runs_gourbin_2024/final_binding_evidence_validation.json`.
The current validator state is contract-ready but evidence-missing, with
`final_binding_evidence_accepted = false` and
`can_mark_final_particle_grid_bound = false`.
A separate rejection guard validates a deliberately over-claiming candidate
stored under `tmp/` and proves the real validator rejects it with zero accepted
cases. This ensures schema-shaped RAM-light or manually assembled evidence
cannot be over-promoted into final particle/grid binding.
The final binding-evidence write guard now defines the post-run transition that
will eventually create `runs_gourbin_2024/final_binding_evidence.json`. In the
current workspace it refuses to write because validated final runs, final-solver
provenance, launch transactions, and final surface-acceptance evidence are all
still absent; it writes only a guard artifact and leaves all launch, binding,
and promotion flags false.
The final binding work order now maps each unbound particle/grid/openPMD
surface plus the aggregate executable particle-grid driver to an implementation
target, supporting RAM-light native smoke evidence, launch blocker, and final
acceptance gate without marking any surface final-bound.
The final binding implementation trace now cross-checks those six tasks against
guarded final-driver symbols and guarded-pilot evidence keys, while keeping all
final-bound, launch, provenance, and promotion flags false.
The guarded final-driver pilot now also writes a validator-shaped output-package
rehearsal with the seven expected per-case files under `cases/` for all nine
rates, using only the sampled RAM-light pilot state. This proves the driver path
can populate the final artifact schema without treating the sampled pilot as a
final paper run: `sampled_schedule_only = true`, `final_run_validated = false`,
and `launch_allowed = false`.
The guarded pilot also writes a second full-schedule bookkeeping package under
`cases/` that emits validator-shaped files with all `10,000` fixed schedule rows
per case marked consumed and `90,000` total seed rows accounted for, while
explicitly labeling the physics arrays as sampled-pilot schema rehearsal rather
than final simulation output. This closes the driver bookkeeping/validator-shape
gap without promoting the result: `full_schedule_bookkeeping_rehearsal = true`,
`physics_values_are_schema_rehearsal = true`, `final_run_validated = false`,
and `launch_allowed = false`.
That full-schedule driver package now also passes the same packaged-run
same-setup/readiness certifier and a direct final-validator rehearsal: all nine
cases have clean artifact/schema/certificate/seed-schedule bookkeeping, and the
real validator fails each case only for the intentional non-`passed` manifest
status.
The driver also has a guarded `single_case_paper_final_path_pilot` mode for a
bounded one-case executable check. The current artifact runs `rate_2.94e13`,
samples `10` macro-particles through the native particle/grid/openPMD binding
path, streams all `10,000` scheduled macro-particle seed rows through the
paper-geometry grid/callback path on a `24 x 64` RZ grid, and writes a
validator-shaped single-case output package. This is stronger than the all-rate
schema rehearsal for one case, but it remains explicitly non-final:
`final_particle_grid_bound = false`, `final_run_validated = false`, and
`launch_allowed = false`.
The resource budget readiness ledger estimates the serial and all-cases
concurrent RAM/disk footprint without allocating simulation arrays, and the
resource approval request packages those estimates with the exact guarded
final-paper commands while keeping `approval_request_is_approval = false`,
`resource_approval_granted = false`, and `launch_allowed = false`.
It now separates the local exploratory `10000` total active macro-particle
policy from the final quantitative estimate's `30000` aggregate cap
(`10000` each for electrons, photons, and positrons). Because that final cap
exceeds the local debug policy, the approval request, token template, and
resource admission guard all require an explicit human acknowledgement of this
cap expansion before resource admission can ever clear.
The resource approval token template now records the exact human-editable
fields needed by the resource admission guard while proving the template itself
is not an approval token: it is written to a separate template path, the actual
approval token remains absent, the unchanged template does not validate, and
all resource-admission/launch flags remain false.
The resource admission guard now requires a separate approval token matching the
current request before resource admission can clear; in the current workspace no
token is present, so the guard refuses admission and all launch/allocation flags
remain false.
The resource-admission rehearsal writes a matching token only under `tmp/` and
runs the same guard into a separate rehearsal directory. It proves a valid token
would clear resource admission while the real approval-token path remains
absent and all launch/allocation/provenance flags remain false.
The final-paper driver can now consume that rehearsal guard in a separate
post-clearance dispatch rehearsal. In that state, resource admission and
prelaunch clearance are observed as clear for all nine cases, but the entrypoint
still refuses because real final-run dispatch confirmation is absent. It keeps
`launch_allowed = false`, `would_start_warpx = false`,
`would_allocate_simulation_arrays = false`, writes no final-solver provenance,
does not promote manifests, and preserves the post-run provenance/manifest
blockers plus the runtime particle/grid/openPMD binding-evidence blockers for
after a real run is explicitly authorized and completed.
The final dispatch confirmation guard now makes that last authorization a
separate artifact from resource admission. Its template is invalid by default,
the actual confirmation token path remains absent, and the guard records
`dispatch_confirmation_allowed = false`, `real_run_confirmation_present =
false`, `launch_allowed = false`, and `would_start_warpx = false`. A future
real final run therefore requires two explicit human-controlled files: the
resource approval token and the final dispatch confirmation token.
The final prelaunch audit now groups the remaining blockers by phase and
category: resource approval and execute-guard items are current prelaunch
blockers; final particle/grid/openPMD binding gaps are runtime binding-evidence
blockers that must be proven after dispatch; and final-solver provenance plus
manifest promotion are post-run promotion blockers. It remains fail-closed with
no WarpX launch or final-provenance writes.
The final prelaunch-clearance rehearsal now records the exact transition that
must occur before the serial launch controller may start real runs: the
explicit resource token must be admitted, the current prelaunch blocker list
must empty, final binding capture must be ready to validate runtime evidence
after dispatch, and the provenance/manifest blockers must remain post-run
checks. This rehearsal is non-executing and leaves all launch, allocation,
provenance, and promotion flags false.
The final scan launch controller now provides a single serial entrypoint for
the eventual nine-rate paper scan, maps all cases to guarded final-paper
commands, records per-case launch transactions with journal paths and expected
final success artifacts, and refuses execution until the prelaunch resource and
execute-guard gates clear. Final particle/grid/openPMD binding evidence,
final-solver provenance, and manifest promotion remain after-dispatch/post-run
gates, not evidence required before the run that creates them.
The final launch handoff now records the concrete non-executing command
package for those nine cases: frozen input deck, weighted seed schedule,
planned run directory, expected final-solver provenance path, guarded serial
command, current blockers, and post-run validation commands. It is not
prelaunch clearance and does not approve resources or start final runs.
The final dispatch preflight now names and verifies the guarded bound-run
entrypoint symbol, `execute_final_paper_bound_run`, while proving that this
entrypoint is still not launch-callable in the current workspace. It verifies
that current prelaunch blockers still block dispatch and that final-solver
provenance plus manifest promotion remain after-dispatch/post-run gates rather
than evidence required before the run that would create the final provenance.
The final driver now also exposes six named post-clearance adapter contracts:
one for each particle/grid/openPMD surface plus the aggregate particle-grid
driver. These are source-level contracts, not executable binding claims; each
adapter records required inputs, required runtime evidence, and false
launch/allocation/provenance/promotion flags until final binding and resource
admission are actually present.
The dry-run scaffold now invokes all six adapter contract functions in a
separate RAM-safe smoke and records that they are contract-ready while still
`adapter_callable_now = false`, with no WarpX start, no final array allocation,
and no final binding or promotion.
The final-solver provenance rehearsal now also consumes the guarded pilot
full-schedule output-package rehearsal. It records all nine fixed seed
schedules as `90000` total macro-particle rows, `10000` rows per case, full
schedule bookkeeping enabled, sampled-schedule-only disabled, and all
per-case remaining macro-particle rows equal to `0`. These are
requirements-shaped provenance-template values only: the rehearsal does not
write `runs_gourbin_2024/<case>/final_solver_provenance.json`,
does not mark final provenance ready, and does not promote candidate outputs.
The final post-run validation controller now defines the required eight-step
validation, final-solver provenance, final-solver provenance write-guard,
status-only manifest-promotion guard, promotion-audit, independent-outcome,
report-refresh, and bundle-refresh sequence that must run after real final
outputs exist, while refusing execution because no final paper run evidence is
present yet.
The final-run validator requires each case to pass the
`final_solver_provenance.json` contract, so schema-clean candidate outputs or
manual manifest promotion cannot satisfy the nine-rate paper-run gate by
themselves.
They still do not perform full WarpX particle/field coupling or a final paper
run.

## 1. What We Need To Reproduce

### 1.1 Paper Configuration

The paper uses a self-consistent relativistic hybrid model:

- Monte Carlo high-energy particle transport.
- Electromagnetic particle-in-cell coupling.
- Fluid drift-diffusion for low-energy charged species.
- Bremsstrahlung photons as particles.
- Photon interactions: Compton, photoelectric effect, and pair production.

The reported simulation setup is:

- Altitude: 12 km.
- Air density: `N/N0` at 12 km. For our working local target this should be
  treated explicitly as `eta = N/N0`; the user's current preferred value is
  `eta = 0.25`.
- Domain: cylindrical, axisymmetric electromagnetic field.
- Domain height: 3 km.
- Domain radius: 1.2 km.
- Acceleration zone: bottom `0 <= z <= 400 m`.
- Field in acceleration zone: `E = 16 * (N/N0) kV/cm`.
  - If `N/N0 = 0.25`, this is `4 kV/cm = 400 kV/m`.
- Field above acceleration zone: initially zero for `z > 400 m`.
- Seed source: continuous injection in the acceleration zone.
- Seed region: hemisphere of radius 42 m centered at the lower origin.
- Seed energy: 1 MeV.
- Injection rates: `2.94e13, 2.94e14, ..., 2.94e21 electrons/s`.
- Simulation time: long enough for the avalanche to reach the end of the
  acceleration zone and continue beyond it; the plotted final time is about
  `1.67 us`.

This is not the same as the current 1 km demonstrator where the whole area has
an imposed external field. For exact paper reproduction, we must implement the
finite 400 m acceleration region plus the zero-field drift/slowdown region. We
can still run the user's "whole area has efield" variant later as a comparison,
but it is not the paper configuration.

### 1.2 Paper Outputs To Match

The target plots and quantities are:

- Figure 1:
  - Cross-sectional low-energy electron density at `t = 1.67 us`.
  - Low-energy means `< 1 keV`.
  - Black energetic electron markers use `E > 1 keV`.
  - Example injection rate: `2.94e21 s^-1`.
- Figure 2:
  - Low-energy electron density profile for each injection rate.
  - Final time: `t = 1.67 us`.
  - Saturation behavior:
    - Below about `2.94e17 s^-1`: no saturation before the end of the
      acceleration zone.
    - Around `2.94e18 s^-1`: close to saturation, backward structure visible
      between roughly 200 and 300 m.
    - Above that: saturation before the first injected electrons leave the
      acceleration zone.
- Figure 3:
  - Left panel: number of high-energy electrons with energy `>= 1 MeV` versus
    time for every injection rate.
  - Right panel: number of photons with energy `>= 1 keV` versus time.
  - Saturated high-injection cases stabilize around `1e17` to `1e18`
    high-energy electrons/photons.
- Figure 4:
  - Final high-energy electron and photon counts versus total injected
    electrons.
  - Low-injection regime is approximately linear.
  - High-injection regime bends into a much weaker dependence.
  - A reported example is about `5e15` injected electrons producing about
    `4e17` high-energy electrons at the end.
- Analytical claims:
  - Low-energy electron saturation density:
    `n_e,sat ~= 1e15 m^-3`.
  - Rapid field quenching is visible for `n_e > 1e14 m^-3`.
  - Minimum TGF timescale:
    `tau_min ~= 1 us`.
  - RREA characteristic time at their field:
    `nu_RREA^-1 = 5.16e-7 s`.
  - Low-energy attachment timescale at 12 km and this field:
    about `0.5 us`.
  - Ionization mean free path for high-energy electrons:
    `lambda_i ~= 2 mm`.
  - Self-quenching estimate:
    `N_e = epsilon0 * lambda_i * nu_att * S / (q_e * mu_e) ~= 1e17`,
    where `S` is the RREA cross-sectional area at the end of the acceleration
    region.

## 2. Important Modeling Consequence: Macro-Particles Are Mandatory

The paper discusses real electron counts from `1e17` to `1e19`. We cannot and
should not simulate those as individual particles.

The simulation must distinguish:

- Physical count: the number of real electrons represented by weights.
- Computational count: the number of tracked macro-particles.
- Low-energy density: a grid/fluid field storing real number density in
  `m^-3`, not individual low-energy real electrons.

For a seed injection rate `R_inj`, timestep `dt`, and seed macro-particle
weight `W_seed`, the expected number of injected macro-particles per step is:

```text
N_mp,inject_per_step = R_inj * dt / W_seed
```

For the strongest paper case:

```text
R_inj = 2.94e21 s^-1
t_end = 1.67e-6 s
N_injected_real ~= 4.91e15
```

If a pilot run limits total injected seed macro-particles to about 10,000, then
the seed weight must be on the order of:

```text
W_seed ~= 4.91e15 / 1e4 ~= 4.9e11 real electrons per macro-particle
```

That only controls seed count. Avalanche multiplication and photon production
will still require splitting/merging or fluid deposition so particle count does
not explode.

### 2.1 Macro-Particle Rules

Use these rules from the beginning:

- Every electron and photon particle carries a `weight`.
- All particle diagnostics must report both:
  - macro-particle count, and
  - weighted physical count.
- Charge/current deposition uses weights.
- Collision source terms use weights.
- Field quenching uses weighted charge/current density, never unweighted macro
  counts.
- Ionization events conserve physical weight.
- Sub-keV ionization electrons should usually go to a low-energy electron
  density field, not to a tracked particle list.
- High-energy secondaries that may run away can be represented as new weighted
  macro-particles.
- Avalanche multiplication must never expand a macro-particle of weight `W`
  into `W` unit-weight real-electron records. It either creates another
  macro-particle carrying the represented secondary population weight, deposits
  sub-threshold production into the low-energy density field, or performs
  controlled splitting/merging while conserving total weight.
- Photon macro-particles carry photon number weight.
- Dynamic particle splitting is used in low-noise regions where a single
  high-weight macro-particle would dominate a cell.
- Dynamic merging is used in dense regions to keep RAM bounded.
- The 3x3 electron-population snapshots must plot weighted physical density
  and include macro-particle counts only as a separate RAM/noise diagnostic.

### 2.2 Local RAM Policy

For local exploratory work:

- Keep total active macro-particles near the user's requested cap of 10,000
  for early visual/debug runs.
- Permit larger caps only after the small weighted model reproduces qualitative
  behavior.
- Prefer RZ/axisymmetric geometry over full 3D for the paper reproduction.
- Store moments and sparse particle diagnostics, not every particle every step.
- Use low-energy fluids for `<1 keV` electrons and ions.
- Keep openPMD output intervals coarse enough that diagnostics do not dominate
  disk and RAM.

For full quantitative verification:

- Perform macro-particle weight convergence:
  - base weight,
  - `W/2`,
  - `W/4`,
  - and possibly `W/8` if RAM allows.
- Accept a result only if weighted counts, saturation density, and field
  collapse metrics vary less than the chosen tolerance.
- Also vary macro-particle representation controls independently of the
  physical setup:
  - active macro-particle cap,
  - merge-cell spacing,
  - heavy-particle split policy.
  Large shifts under these controls mean the reduced result is not yet a
  converged physical assessment, even if it qualitatively self-quenches.
- Compare deterministic moment merging against systematic weighted resampling
  under the same cap. A resampling strategy can inform the final solver path
  only if it reduces macro-weight/timestep/substep sensitivity without hiding
  remaining grid or physics sensitivity.
- Compare nearest-cell particle-grid coupling against smoother particle-grid
  deposition/interpolation. Better target agreement is not sufficient if the
  corresponding convergence screen worsens.

The current workspace now has a non-executing final-solver convergence runbook
at `runs_gourbin_2024/final_solver_convergence_plan.json`. It enumerates the
final WarpX variants needed for this section while preserving the local
`10000` active macro-particle cap and keeping launch disabled. The runbook is
not final convergence evidence: it must remain paired with validated final
solver outputs, `final_solver_provenance.json`, and the final-run validator
before the macro-particle-weight convergence Definition-of-Done item can close.

The current workspace also has final-bound surface acceptance-test definitions
at `runs_gourbin_2024/final_bound_surface_acceptance_tests.json`. These tests
define the runtime evidence, validator readbacks, and negative controls needed
before weighted particle injection, particle push/readback, charge/current
deposition, paper-grid field feedback, openPMD diagnostics, or the aggregate
particle/grid driver can be marked final-bound. They are definitions only, not
executed final-run evidence.

## 3. Why The Current Demonstrator Cannot Yet Verify Self-Quenching

The current Stage A WarpX demonstrator produces avalanche-like multiplication,
but it uses an imposed external particle field. A fixed external field cannot
self-quench in response to avalanche conductivity.

To verify Gourbin and Celestin:

- The electric field must be part of the solved electromagnetic state or must
  be relaxed by a physically justified conductivity/current model.
- Low-energy ionization density must feed back on field evolution.
- We need conductivity-driven Maxwell relaxation:

```text
tau_M = epsilon0 / (q_e * mu_e * n_e)
```

The field-collapse criterion is therefore not "how many macro-particles exist";
it is "what weighted low-energy electron density and conductivity exist in each
cell".

## 4. What Multiplication Is Needed To Affect The Field?

Use two related thresholds.

### 4.1 Density Threshold

The paper reports:

- Significant quenching visible for `n_e > 1e14 m^-3`.
- Saturation around `n_e,sat ~= 1e15 m^-3`.

So the practical field-effect targets are:

```text
early significant effect: n_e ~= 1e14 m^-3
strong/self-quenching:    n_e ~= 1e15 m^-3
```

In a volume `V`, the real low-energy electron count needed is:

```text
N_low = n_e * V
```

Examples:

- If the active dense region were roughly `R = 50 m`, `L = 400 m`:
  - `V ~= pi * R^2 * L ~= 3.14e6 m^3`
  - `N_low(1e14) ~= 3e20`
  - `N_low(1e15) ~= 3e21`
- If the dense region were roughly `R = 500 m`, `L = 400 m`:
  - `V ~= 3.14e8 m^3`
  - `N_low(1e14) ~= 3e22`
  - `N_low(1e15) ~= 3e23`

Those numbers are physical electrons, not macro-particles. With macro-particle
weight `W = 1e12`, for example, `3e21` real low-energy electrons corresponds
to `3e9` macro-equivalent electrons if represented directly. That is exactly
why low-energy electrons must be a fluid/density source, not individual tracked
particles.

### 4.2 Flux/Timescale Threshold

The paper's local low-energy density model is:

```text
d n_e / dt = F / lambda_i - n_e * nu_att
```

At steady state:

```text
n_e = F / (lambda_i * nu_att)
F = n_e * lambda_i * nu_att
```

where:

- `F` is the local high-energy runaway electron flux in `m^-2 s^-1`.
- `lambda_i ~= 2 mm`.
- `nu_att ~= 1 / 0.5 us ~= 2e6 s^-1`.

Therefore:

```text
F(1e14) ~= 1e14 * 2e-3 * 2e6 ~= 4e17 m^-2 s^-1
F(1e15) ~= 4e18 m^-2 s^-1
```

For a cross-sectional area `S`, the high-energy electron rate through the end
of the acceleration zone is:

```text
R_high = F * S
```

The total high-energy electron count over a field relaxation time is:

```text
N_e = F * S * tau_M
```

Substituting the Maxwell time gives the paper's estimate:

```text
N_e = epsilon0 * lambda_i * nu_att * S / (q_e * mu_e)
```

This is the quantity we should compare against the paper's `~1e17` cap.

## 5. Reproduction Strategy

### Phase 0 - Freeze Source Data And Targets

Deliverables:

- `data/gourbin_2024/source_metadata.json`
- `data/gourbin_2024/figure_files/`
- `data/gourbin_2024/targets.json`
- `results/gourbin_2024/target_replots/`

Steps:

1. Download the four Figshare `.fig` files using the API metadata.
2. Verify MD5 hashes:
   - `Figure3.fig`: `c90655c1c23ca79c5315911a8eb226bf`
   - `Figure2.fig`: `b6d41d922da6dc240b234bfaadad5d76`
   - `Figure4.fig`: `efee166a8a4909f8a6b4d005c1cdfd65`
   - `Figure1.fig`: `783b4e314e0e18bbf9eac93f71d01dc0`
3. Parse `.fig` files.
   - Try `scipy.io.loadmat`.
   - If the files are MATLAB v7.3/HDF5, use `h5py`.
   - If both fail, use GNU Octave in batch mode to export line/image data.
4. Convert each figure to CSV/NPZ:
   - Figure 2: injection rate, `z`, `n_e`.
   - Figure 3: injection rate, `time`, `N_e(>=1 MeV)`, `N_gamma(>=1 keV)`.
   - Figure 4: `N_injected`, final `N_e`, final `N_gamma`.
   - Figure 1: density map and energetic electron positions if extractable.
5. Replot the extracted data and visually compare to the paper figures.
6. Record numeric target bands:
   - saturation densities,
   - plateau counts,
   - transition injection rate,
   - time of arrival at `z = 400 m`,
   - late-time final values.

Acceptance:

- The replot from extracted figure data matches the paper figure geometry and
  labels.
- The extracted numeric targets are stored in machine-readable form.

### Phase 1 - Build The Analytic Self-Quenching Calculator

Deliverables:

- `scripts/gourbin_self_quench_estimator.py`
- `results/gourbin_2024/analytic_targets.csv`
- `results/gourbin_2024/analytic_summary.md`

Steps:

1. Implement equations:
   - `d n_e / dt = F / lambda_i - n_e * nu_att`.
   - `tau_M = epsilon0 / (q_e * mu_e * n_e)`.
   - `n_e,sat = epsilon0 / (q_e * mu_e * tau_RREA)`.
   - `N_e = F * S * tau_M`.
   - `N_e = epsilon0 * lambda_i * nu_att * S / (q_e * mu_e)`.
2. Use paper parameters:
   - `lambda_i = 2e-3 m`.
   - `tau_att = 0.5e-6 s`.
   - `tau_RREA = 5.16e-7 s`.
   - `E = 16 * eta kV/cm`.
   - `eta = 0.25` initially, and a second run using any paper-specific
     atmosphere value if extracted later.
3. Infer or calibrate electron mobility `mu_e` from the paper's reported
   `n_e,sat ~= 1e15 m^-3` and `tau_RREA`.
4. Estimate `S` from Figure 1/Figure 2 transverse extent.
5. Compute:
   - `n_e` for each injection rate at `z = 400 m`.
   - predicted field relaxation time.
   - predicted high-energy electron cap.
   - predicted injection rate at which saturation begins before `1.67 us`.

Acceptance:

- The analytic calculator reproduces the paper's order-of-magnitude claims:
  - `n_e,sat ~= 1e15 m^-3`.
  - typical TGF `n_e ~= 1e13 m^-3` for `tau ~= 15 us`.
  - `N_e ~= 1e17` for plausible `S`.
  - transition near the reported high injection-rate cases.

### Phase 2 - Add A Weighted Macro-Particle Transport Layer

Deliverables:

- A documented weighted particle convention.
- Unit tests for weighted deposition and weighted diagnostics.
- A pilot high-energy-only RREA run with weighted seeds.
- A streaming source-loader smoke proving the fixed seed schedules preserve
  `R_inj * t` physical counts without expanding real electrons.
- A solver-path source-ingestion smoke proving those fixed schedule rows are
  emitted as weighted macro-particle source records by the transport code.

Required particle fields:

- `x, y, z` or `r, z`.
- Momentum/energy.
- Direction.
- Weight.
- Species id.
- Particle age or generation id for debugging.

High-energy species:

- Runaway electrons.
- Photons.
- Optional positrons if pair production is enabled.

Low-energy/grid species:

- Electron density `<1 keV`.
- Positive ion density.
- Negative ion density.
- Conductivity.
- Attachment/ionization source rates.

Steps:

1. Define macro-particle weights per injection case.
2. Implement continuous weighted injection in the 42 m hemisphere.
3. Validate that total injected physical electrons match:

```text
N_injected_real(t) = R_inj * t
```

4. Add weighted diagnostics:
   - physical count above thresholds,
   - macro count above thresholds,
   - weighted flux through `z = 400 m`,
   - weighted energy spectrum,
   - weighted photon count.
5. Add dynamic splitting:
   - split high-weight particles in cells where one particle dominates local
     density/current.
   - preserve total weight, charge, momentum statistically, and energy.
6. Add dynamic merging:
   - merge particles close in position, energy, and direction.
   - preserve total weight and approximate energy/momentum.
7. Keep local pilot macro-particle count near 10,000.

Acceptance:

- A run with no multiplication produces the exact injected weighted count.
- Weighted count is independent of macro-particle weight to within statistical
  error.
- Macro count can change with splitting/merging, but physical count stays
  conserved except for modeled physics.

### Phase 3 - Implement Or Couple The Needed RREA Physics

Deliverables:

- Physics module tests.
- Cross-section provenance files.
- A collision validation report.

Minimum physics for paper-level reproduction:

- Relativistic electron acceleration in air.
- Elastic/multiple scattering.
- Ionization energy losses.
- High-energy secondary electron production.
- Excitation/low-energy production source terms.
- Electron attachment for low-energy electrons at 12 km.
- Bremsstrahlung photon generation.
- Photon propagation.
- Compton scattering.
- Photoelectric absorption.
- Pair production, even if rare.

Data sources to use or verify:

- Ionization mean free path target from the paper: `lambda_i ~= 2 mm`.
- Electron/air ionization and stopping power from NIST/ESTAR or validated RREA
  references.
- Bremsstrahlung differential cross-section from Seltzer and Berger.
- Photon total cross-sections from XCOM.
- Attachment and mobility at 12 km and `E/N` from a validated swarm source or
  the prior Gourbin/Celestin model.

Practical sequence:

1. Keep the existing Stage A cross-section table only as a sandbox.
2. Add a separate `research_grade` physics path so demonstrator shortcuts cannot
   contaminate paper verification.
3. Validate one process at a time:
   - electron stopping with no field,
   - acceleration with no collisions,
   - ionization production with fixed monoenergetic beam,
   - attachment decay of low-energy density,
   - Maxwell relaxation of imposed density,
   - photon attenuation through air.
4. Only after unit tests pass, combine them into RREA avalanche runs.

Acceptance:

- Process-level tests match reference formulas/data within preset tolerances.
- The RREA avalanche length and spectrum are plausible against established RREA
  benchmarks before self-quenching is claimed.

### Phase 4 - Implement Self-Consistent Field Quenching

Deliverables:

- Conductivity-coupled field update.
- Field-collapse diagnostics.
- Uniform-plasma Maxwell relaxation test.

Required coupling:

1. Low-energy electron density and ion density are deposited to the grid.
2. Conductivity is computed from density and mobility.
3. Current density modifies the electric field.
4. The applied acceleration field is not an immutable particle-only force.

Key equation to verify:

```text
E(t) = E0 * exp(-t / tau_M)
tau_M = epsilon0 / sigma
sigma ~= q_e * mu_e * n_e
```

Steps:

1. Add a 0D/1D relaxation test:
   - uniform electron density,
   - no particles,
   - no sources,
   - verify exponential field decay.
2. Add a local source test:
   - inject prescribed low-energy density in a small region,
   - verify field collapses first where density is high.
3. Add RREA source coupling:
   - high-energy particles produce low-energy density through ionization.
   - attachment removes low-energy electrons.
   - ions remain and affect longer-timescale conductivity if modeled.
4. Define collapse metrics:
   - volume-averaged `E_z` in `0 <= z <= 400 m`,
   - minimum/median/percentile `E_z`,
   - fraction of acceleration region below RREA threshold,
   - time when average field drops by 10%, 50%, and 90%,
   - time when `tau_M <= tau_RREA`.

Acceptance:

- Uniform relaxation matches analytic `tau_M`.
- In RREA runs, field collapse begins where `n_e` exceeds `1e14 m^-3`.
- Saturated cases show the expected stabilization of high-energy counts.

### Phase 5 - Reproduce The Paper Scan

Deliverables:

- `cases/gourbin_2024/`
- `runs_gourbin_2024/`
- `results/gourbin_2024/reproduction_report.md`
- Reproduced Figure 1, 2, 3, 4 equivalents.

Run matrix:

```text
R_inj = 2.94e13 s^-1
R_inj = 2.94e14 s^-1
R_inj = 2.94e15 s^-1
R_inj = 2.94e16 s^-1
R_inj = 2.94e17 s^-1
R_inj = 2.94e18 s^-1
R_inj = 2.94e19 s^-1
R_inj = 2.94e20 s^-1
R_inj = 2.94e21 s^-1
```

For each case:

- Run to at least `1.67 us`.
- Output weighted high-energy electron count `>=1 MeV` versus time.
- Output weighted photon count `>=1 keV` versus time.
- Output low-energy electron density `<1 keV`.
- Output field state in and above acceleration region.
- Output injected physical count versus time.
- Output macro-particle count versus time.
- Output field-collapse metrics.

Expected qualitative outcomes:

- Low injection rates:
  - high-energy count grows through acceleration zone,
  - no early saturation,
  - final counts scale roughly with injection rate.
- Around `2.94e18 s^-1`:
  - density near saturation,
  - backward field/density structure begins,
  - behavior transitions.
- Highest three rates:
  - field collapses before first electrons leave the acceleration zone,
  - high-energy electron and photon counts plateau around `1e17` to `1e18`,
  - final count grows much more slowly than injected count.

Acceptance:

- Figure 2 density profiles match on a log scale within roughly a factor of 2
  in the main saturated/unsaturated regions.
- Figure 3 weighted electron/photon curves reproduce:
  - growth timing,
  - transition injection rate,
  - plateau range,
  - end-of-acceleration behavior.
- Figure 4 reproduces:
  - linear low-rate branch,
  - nonlinear/saturating high-rate branch,
  - high-rate final electron count order `1e17` to `1e18`.

### Phase 6 - Macro-Particle And Numerical Convergence

Deliverables:

- `results/gourbin_2024/convergence/`
- `results/gourbin_2024/convergence_summary.csv`
- `docs/GOURBIN_2024_VERIFICATION_REPORT.md`

Convergence dimensions:

- Macro-particle weight:
  - `W`,
  - `W/2`,
  - `W/4`.
- Particle cap/merge threshold:
  - 10,000 macro-particle pilot cap,
  - 30,000 cap if local RAM allows,
  - higher only on a larger machine.
- Grid spacing:
  - coarse,
  - nominal,
  - fine.
- Collision substep:
  - nominal,
  - half,
  - quarter.
- Low-energy cutoff:
  - 1 keV as paper split,
  - sensitivity around 0.5 keV and 2 keV.
- Domain radius:
  - paper radius 1.2 km,
  - smaller-radius exploratory runs only as non-paper tests.
- Boundary conditions:
  - field boundary sensitivity at top/radius,
  - particle escape treatment.
- Random seeds:
  - at least 3 seeds for noisy macro-particle cases.

Acceptance:

- Weighted final high-energy counts stable within target tolerance.
- Saturation transition injection rate stable to within one injection decade.
- Field-collapse time stable within roughly 20% for saturated cases.
- Density saturation level remains near `1e15 m^-3`.
- The result is not a macro-particle weight artifact.

## 6. Geometry And RAM Choices

### 6.1 Preferred Geometry

The paper is cylindrical/axisymmetric. A full 3D Cartesian 3 km by 2.4 km by
2.4 km domain is far too expensive locally.

Preferred local path:

- Use RZ/axisymmetric geometry if available in the WarpX build.
- If the installed binary lacks RZ, build WarpX with the needed geometry.
- Use full 3D only for small validation boxes or later HPC checks.

Approximate RZ grid sizing:

- `dz = dr = 5 m`:
  - `z` cells: 600.
  - `r` cells: 240.
  - total cells: 144,000.
- `dz = dr = 2.5 m`:
  - total cells: 576,000.
- Both are plausible locally if diagnostics are controlled and low-energy
  species are fluids.

### 6.2 Why Not Full 3D Locally

At 5 m resolution, a 3D Cartesian box covering `3 km x 2.4 km x 2.4 km` would
need roughly:

```text
600 * 480 * 480 ~= 138 million cells
```

That is not compatible with the user's RAM caution. The reproduction should be
RZ first.

## 7. Verification Checklist

A result is not "verified" until all relevant boxes are checked.

### Source Data

- Paper PDF archived locally.
- Figshare metadata archived.
- Figure file hashes verified.
- Figure data extracted to CSV/NPZ.
- Extracted data replotted.

### Physics Units

- Density scaling at 12 km documented.
- `E/N` documented.
- Field magnitude computed from `16 * N/N0 kV/cm`.
- Injection rates converted to macro-particle source terms.
- Physical counts separated from macro-particle counts in every diagnostic.

### Process Tests

- No-collision acceleration.
- No-field stopping.
- Attachment decay.
- Ionization source deposition.
- Bremsstrahlung yield.
- Photon attenuation.
- Uniform Maxwell relaxation.

### RREA Tests

- Avalanche length/growth rate before quenching.
- Energy spectrum before quenching.
- Flux at `z = 400 m`.
- Low-energy source rate from runaway flux.
- Field collapse from conductivity.

### Paper Figures

- Figure 1 equivalent.
- Figure 2 equivalent.
- Figure 3 equivalent.
- Figure 4 equivalent.

### Sensitivity

- Macro-particle weight convergence.
- Timestep/collision substep convergence.
- Grid convergence.
- Random seed spread.
- Boundary condition sensitivity.
- Low-energy cutoff sensitivity.

## 8. Near-Term Work Items

The next practical sequence should be:

1. Create `scripts/fetch_gourbin_figshare_data.py`.
2. Download and hash the `.fig` files.
3. Create `scripts/extract_gourbin_figures.py`.
4. Convert Figures 2, 3, and 4 into CSV.
5. Create `scripts/gourbin_self_quench_estimator.py`.
6. Generate a first analytic report comparing:
   - paper target values,
   - user's `eta = 0.25` assumption,
   - expected field collapse density,
   - expected macro-particle weights for 10,000-particle pilot runs.
7. Add weighted diagnostics to the existing analysis scripts so all current and
   future plots distinguish:
   - macro-particle count,
   - weighted physical count.
8. Decide whether to build/use WarpX RZ.
9. Implement the simplest conductivity relaxation test before attempting full
   RREA self-quenching.
10. Only then start the full injection-rate scan.

## 9. Main Risks

- The current WarpX background MCC model is not the Gourbin/Celestin
  high-energy RREA model.
- A fixed external field cannot self-quench.
- Full 3D geometry is too large locally.
- Macro-particle noise can fake or hide field collapse.
- Sub-keV electrons cannot be tracked individually; they must be fluid/grid
  densities.
- Photon physics is necessary for matching photon plots, but electron
  self-quenching can be developed before full photon validation.
- The author `.fig` files may require MATLAB/Octave extraction if Python cannot
  parse them cleanly.

## 10. Definition Of Done

This reproduction is complete only when:

1. The author figure data have been extracted and replotted.
2. The analytic self-quenching estimate reproduces the paper's claimed
   saturation scale.
3. The simulation uses weighted macro-particle electrons and photons.
4. Low-energy electrons are represented as density/fluid for field quenching.
5. The electric field can collapse through self-consistent conductivity/current,
   not by manually reducing a fixed external field.
6. The full injection-rate scan reproduces the qualitative and quantitative
   trends of Figures 1-4.
7. Macro-particle weight convergence shows the result is not caused by the
   chosen statistical weight.
8. The final report states which paper claims were reproduced, which were only
   qualitatively matched, and which remain out of scope.
