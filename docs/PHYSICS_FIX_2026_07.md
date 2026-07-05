# 2026-07 Transport Physics Fixes

Status: fixes implemented and validated locally on 2026-07-01/02.
All three former calibration scales are retired to physical defaults (1.0)
and the table loader now rejects non-unity values.

## Why

A deep code review (2026-07-01) found that the v4 interaction tables are
physically correct (verified against NIST ESTAR, Møller theory, Highland, and
XCOM) but the runtime transport and the field coupling contained five defects.
The manifest defaults `hard_moller_mfp_scale = 80.0`,
`electron_collision_loss_scale = 0.15`, and
`electron_scattering_theta_scale = 0.5` were compensation layers tuned to hit
one analytic point (peak M = 14.63 at E0 = 100 kV/m) on top of those defects.
Every pre-fix profiled result (E0 = 81/90 calibrations, the 403x
multiplication, the 0.90 -> 0.80 field-fraction curve, "no self-field collapse
at 1e17") is a superseded shakedown and must be rerun before being cited.

## The defects and their fixes

### D1 - Electric-field work applied twice per step (critical)

The WarpX Higuera pusher applies the full qE dt momentum kick (species have no
`do_not_push`/`do_not_gather`), and the transport then added
`field_work_eV = e_parallel * ds` to the kinetic-energy ledger again before
overwriting |u|.

Evidence: in `runs_rrea/_cleanup_preserved_summaries_20260701/
profiled_v4_default_E{85,90,100}_*/rrea_reduced.csv`, max electron energy
grew at 52.6 / 53.8 / 56.6 MeV/us — within 3% of exactly 2*e*E0*c — reaching
an unphysical 305 MeV. Guard-rail test T1 measured slope/expected = 2.0018
pre-fix.

Fix: the pusher is the sole owner of field kinematics. The transport applies
losses and discrete channels only (`single_count_field_work_fix` in
`RreaParticleInteraction.cpp`; the `field_work_eV` ledger column is now
informational). Post-fix T1: slope/expected = 1.0011.

### D2 - Conductivity screening never accumulated (critical)

The implicit solve `-div[(eps0 + dt sigma) grad phi] = rho` is a correct
backward-Euler step only if the conduction charge `rho <- rho - dt div(sigma
E)` is persisted afterward; it never was (low-energy electrons had no
advection at all), so with quasi-static rho and sigma the field reduction was
a fixed, dt-dependent factor instead of cumulative exp(-sigma t / eps0)
relaxation. Guard-rail test T2 pre-fix: the slab field fraction stayed
bit-for-bit constant at 0.965435 for 300 steps where tau_M ~ 58 ns.

Fix (`conduction_charge_persistence_fix`): the charged fluids (low-energy
electrons and, when enabled, ions) advect with the POST-solve field E^{n+1}
inside `LowEnergyFluidState::UpdateIonDriftFiniteVolume`, called after the
Poisson solve in `RreaAmrexAdvance::AdvanceOneStep`. New knobs:
`rrea.electron_drift_enable` (default ON), `rrea.electron_mobility_model`
(`absolute` | `reduced_stp_density_scaled`),
`rrea.electron_reduced_mobility_stp_m2_per_vs`, and
`rrea.debug_uniform_ne_apply_once` for relaxation tests. This also removes
the old ion-drift double count (explicit pre-solve drift plus implicit
sigma_ion in beta). Post-fix T2: field decays 0.97 -> 0.011; dt vs dt/2
fractions agree to 0.0005; the sharp check tau(ne)/tau(2 ne) = 1.99 vs 2.0
exact (sigma-scaling, geometry factor cancels). Note: the solver's r_max/z
Dirichlet boundaries hold the initial ambient potential (intended "distant
sources maintain E0" model), so absolute decay constants carry an order-unity
geometry factor above the 1-D series-capacitor estimate; the test asserts the
scaling laws, not the 1-D constant.

### D3 - Slab instead of cylindrical Poisson solve in coupled mode (critical)

WarpX's AMReX Geometry is Cartesian (`geometry.coord_sys = 0`), and AMReX
cell-centered operators only apply RZ metric terms for non-Cartesian
geometries, so the coupled-mode conductivity-Poisson solve was a 2-D slab
solve while every charge density is a cylindrical density. (The standalone
driver used CoordSys::RZ and was unaffected — which is why standalone checks
missed it.)

Fix (`cylindrical_metric_fix` in `ConductivityPoissonSolver.cpp`): manual
metric — face beta multiplied by face radius, RHS by cell-center radius,
`LPInfo::setMetricTerm(false)` so the metric is applied exactly once in both
geometry modes. New smoke `rrea_conductivity_poisson_smoke` (uniform
charged cylinder vs analytic Er): max error 0.021% in both Cartesian-geom and
RZ-geom configurations.

### D4 - Wentzel large-angle tail double-counted and dt-dependent (high)

The Highland Gaussian core is built from the full first transport MFP (which
already includes the large-angle tail), and the discrete tail's MFP dropped
the Coulomb-log factor (~17x too strong), with a per-step probability that
saturated at 1 (step-size-dependent scattering).

Fix (`wentzel_tail_removed_fix`): the discrete tail channel is removed for
electrons and positrons; the Highland core is the sole multiple-scattering
model until a Goudsmit-Saunderson treatment lands. Tables and loader remain
(status: loaded, not applied). The counter-based RNG keys per channel, so
other random streams are unaffected.

### D5 - Retired calibration scales; energy-accounting companions

With D1-D4 fixed, the three scales return to 1.0 in
`manifest.json` (status strings
`physical_default_after_2026_07_transport_fixes`), and
`RreaInteractionTables` now ABORTS on non-unity manifest scales
(`drag_scale_consistency_guard`) — the x80 scale also silently deleted ~99%
of the hard-collision stopping power because the restricted drag subtracts
the unscaled expected transfer. Sensitivity studies use
`rrea.debug_transport_sensitivity_*` inputs instead.

Companions: demoted electrons now deposit their residual kinetic energy as
W_air ion pairs (`demoted_energy_deposit_fix` — previously up to ~2900
pairs/electron were dropped, weakening the conductivity source); the pre-fix
0.15 loss scale had additionally cut the low-energy ionization source 6.7x.

### D6 - Out-of-bounds neighbor reads in the fluid drift (found during fixing)

The upwind face fluxes read E and the density ratio at (i +/- 1) neighbours,
but the caller's MultiFabs have zero ghost cells — an out-of-bounds read at
internal box boundaries that predates these fixes (it made the ion-drift
smoke nondeterministic: pass/NaN/fail across identical runs). Fixed by
one-ghost FillBoundary copies inside the drift
(`ghosted_field_copies_fix`); the fluid smoke now passes 5/5 deterministically.

## Validation suite (all green post-fix)

| Test | Script / target | Pre-fix | Post-fix |
| --- | --- | --- | --- |
| T1 field-work single count | `scripts/validate_rrea_single_count_field_work.py` | slope 2.0018x FAIL | 1.0011x PASS |
| T2 Maxwell relaxation | `scripts/validate_rrea_maxwell_relaxation.py` | frozen at 0.965435 FAIL | decay + dt-invariance 0.0005 + sigma-scaling 1.99/2.0 PASS |
| T3 cylindrical solve | `rrea_conductivity_poisson_smoke` | slab solve (axis-region error O(1)) | 0.021% vs analytic, both geoms PASS |
| T4 avalanche benchmark | `scripts/validate_rrea_avalanche_length.py` (scales = 1.0) | n/a (needed x80 fudge) | ln M vs Coleman-Dwyer: -8.9% / -4.2% / +2.1% at E0 = 100/120/150 kV/m, rho = 0.25 PASS |
| T5 energy-ledger closure | `scripts/validate_rrea_transport_energy_ledger.py` | field work double-counted | 2267 lines, worst error 7.9e-10 PASS |
| Existing smokes | fluid / tables / final-requirements validators | — | all PASS (validators repinned to 1.0) |
| Profiled smoke | 1 us, E0 = 90, fixed build | 305 MeV runaway energies | max 7.8 MeV, bounded, fluid active |

T4 is the decisive result: with every fudge factor removed, the fixed physics
reproduces the analytic avalanche multiplication within 9% over a 50% span in
field — no tuning.

## SHA cascade (repinned)

NOTE (2026-07-02, later the same day): the scattering review
(`SCATTERING_REVIEW_2026_07.md`) regenerated the table set again and
superseded the hashes below; the current pins are recorded there.

- Table manifest: `dddb154c...` -> `f8e10499d586c74d33ea72b36cc903087ad3f4242831cdfdb27e664bac104338`
- `final_selected_physics_manifest.json` (+ byte-identical v4-candidate twin):
  `6e46e4f6...` -> `fdf78a4711ad27fce90f59438c6ab1b87f7267c3b178e8139a7fe2c7afeaa4cc`
- Template pins updated in `amrex_candidate_templates/` (smoke inputs +
  template manifest). Old checkpoints restart-abort on the SHA change —
  expected. The table-set `validation/validation_report...json` still records
  the pre-fix manifest SHA as historical evidence.

## Physics consequences to expect

- At E0 = 90 kV/m the >= 1 MeV population now DECAYS (M < 1 in the 1 us
  smoke): with physical drag and knock-on rates, 90 kV/m sits near/below the
  effective profiled threshold. The pre-fix "unbounded growth at E/Eth = 1.12"
  is gone. The E0 operating band for quench studies must be re-derived.
- The conductivity source is ~6.7x stronger per meter and screening now
  integrates in time — self-quenching will be substantially stronger than any
  pre-fix run suggested.

## Follow-ups (documented, not yet implemented)

1. ~~Staggering-aware field hand-off: `copy_clamped` cc<->nodal/staggered
   half-cell offsets; bilinear `GatherFieldRZ`.~~ **DONE 2026-07-05**
   (commit `ee4b80e`, `docs/EM_FIELD_FLUID_REVIEW_2026_07.md`) — which also
   uncovered and fixed the much bigger issue that rho_pic was never deposited
   in the coupled path at all.
2. Runtime provenance enforcement (`rrea.transport_model` +
   `interaction_table_manifest_sha256` checked at load); refresh stale v3 pins
   in `amrex_final_templates/rate_*/inputs`.
3. ~~Fluid coefficients: density-scaled electron mobility as run default and
   altitude-scaled attachment (nu ~ nu3*rho^2 + nu2*rho); note sigma and drift
   now share one mobility model.~~ **DONE 2026-07-05** (commit `7227645`,
   production capture defaults; quench/lambda-search drivers adopt on rerun).
4. Native altitude-plane-crossing flux diagnostic (replaces the occupancy
   proxy light curve).
5. Converged-M metric in `run_rrea_profiled_e0_six_lambda_search.py` and
   the quench search (run until d ln M / dt plateaus; the 1.25-transit "peak"
   window is truncation-dependent).
6. One-step charge races in the hook (O(growth*dt) bias) — **HALF DONE
   2026-07-05** (commit `ee4b80e`): rho is now deposited in the hook after the
   transport, so fluid sources and kinetic secondaries enter the same solve;
   the remaining half is the standard explicit-ES one-step field lag
   (particles pushed with last step's field), documented as accepted.
7. Rerun the science campaign: local E0 scan with the fixed physics, then the
   OLIVIA production quench search per AGENTS.md workflow.

## Build notes

Fixed build: prepared tree `tmp/WarpX-26.06-rrea-fix2026-src`, build dir
`tmp/build_warpx_fix2026` (cmake: Ninja, Release, Strawberry gcc,
`-DWarpX_DIMS=RZ -DWarpX_MPI=OFF -DWarpX_COMPUTE=OMP -DWarpX_OPENPMD=OFF
-DWarpX_QED=OFF -DBUILD_TESTING=OFF -DWarpX_amrex_src=external/AMReX-26.06
-DRREA_AMREX_OVERLAY=native_amrex_rrea`). Runtime needs
`C:\Strawberry\c\bin` first on PATH (an older libstdc++ elsewhere on PATH
otherwise shadows it). Standalone smokes: `tmp/build_native_fix2026` with
`-DRREA_AMREX_BUILD_TESTS=ON`.
