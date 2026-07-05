# EM field / transport / fluid implementation review and fixes (2026-07)

Full read-only review (2026-07-04) of everything the photon/scattering reviews had not
covered: the WarpX<->RREA field coupling, the implicit conductivity-Poisson solve, the
low-energy fluid (electrons/ions), source accumulation, charge bookkeeping, and the deck
wiring.  Verdict at review time: internally consistent architecture, but validation of the
fixes surfaced **one major pre-existing coupling bug** (PIC charge never deposited, below)
on top of the review's own findings.  All fixes landed 2026-07-05 as five layered commits.

Commits (in order, each independently validated):

| Layer | Commit | Content |
|---|---|---|
| 1 | `8588371` | off-rank event-deposit drop (charge leak at rank boundaries) |
| 2 | `0e423db` | electron/positron macro roulette caps + dead-knob warnings |
| 3 | `79a6d68` | solver-consistent background-charge/axis-Er stencils, diag clipping |
| 4 | `ee4b80e` | staggering-aware handoff, cell grids, **PIC charge deposition**, GS debug wiring |
| 5 | `7227645` | density-scaled fluid coefficients (attachment model + mobility defaults) |

## THE BIG ONE: PIC charge was never deposited in the coupled path (fixed in `ee4b80e`)

WarpX's electrostatic `OneStep` pushes particles with `skip_deposition=true`; the stock
design deposits rho inside `ElectrostaticSolver::ComputeSpaceChargeField` — exactly the
call the RREA hook replaces and returns from early.  Consequence: **`rho_fp` was
identically zero in every WarpX-coupled RREA run since the coupling was written.**  The
field solve only ever saw the fluid charge (ions + low-energy electrons); the kinetic
electron/positron space charge — the injected seeds and the airborne avalanche head — never
entered Gauss's law, leaving the fluid ion trail unbalanced by +e x (transported kinetic
weight).

The hook now mirrors the stock sequence after the transport step
(`MultiParticleContainer::DepositCharge(rho_fp, 0)` + `WarpX::SyncRho`), so this step's
freshly spawned secondaries are deposited too (this closes part of documented follow-up 6,
the one-step charge race — the *fluid-source vs kinetic-secondary* half of that race is now
gone; both enter the same solve).  Probe: the solved-charge integral now matches the
airborne electron weight to <1%.

**Interpretation caveat for all pre-fix runs** (every E0-series and video run to date): the
self-consistent field lacked the negative head charge.  Screening there is fluid-trail
only; head-region polarization was misrepresented at the level of the airborne kinetic
charge fraction.  Quench metrics must be re-derived with the fixed physics before
comparing against pre-fix numbers.

## Layer 1 — off-rank event-deposit drop (`8588371`)

FIX-4A backtracked photon interaction points can land up to c*dt (= 0.75 m) behind the
owning particle, i.e. in a neighbor rank's box.  `RreaEventAccumulator::AddToField`
silently dropped those deposits while the paired kinetic secondary still spawned through
the collective path — a small non-charge-neutral leak.  Now: valid-box pass first
(bit-preserving), grown-box ghost deposit second (accumulator n_grow 1 -> 4), nearest-cell
clamp as last resort; `NormalizeAndSync` SumBoundary routes ghost deposits to the owner.
Counters `offrank_event_ghost_deposit_count` / `offrank_event_clamp_count` in
metadata.json + rrea_reduced.csv (clamp count should stay 0; watch the first multi-rank
OLIVIA run).

## Layer 2 — electron/positron macro caps are real now (`0e423db`)

`rrea.max_electron_macros` / `max_positron_macros` were parsed but nothing enforced them.
The batched kinetic-secondary spawns now run the same weight-conserving roulette as
photons (new append-only RNG channels 100/101; globally consistent p_survive with
p_floor = 0.01; seeds and singular spawn paths uncapped, matching the photon convention).
Runs below the cap are bit-identical.  Ledger columns
`{electron,positron}_roulette_{killed_count,killed_weight,boost_weight}`.  Functional
check: cap 2000 squeezed 7994 secondary macros to 70 with the weight ledger closing
statistically.  Note: killing/boosting PIC charge carriers raises rho shot noise when the
cap is active.  Still-dead knobs (`use_weight_windows`, `enable_particle_thinning`,
`min/max_secondary_weight`) warn at startup instead of being silently ignored.

## Layer 3 — stencil/diagnostic consistency (`79a6d68`)

- `ComputeBackgroundChargeDensity` now uses the solver's exact face-flux discretization
  (half-spacing Dirichlet at physical boundaries per the AMReX levelbc contract — ghost
  values live ON the face; zero-flux axis face; cylindrical face weighting), so
  L(phi_bg) == rho_ext holds discretely.  The old uniform stencil left spurious
  +-eps0*E0/(2 dz) boundary sheets == a uniform Ez bias of E0/(2 Nz) (~0.08%).
- Axis-cell Er: mirror-symmetry central difference -(phi(1)-phi(0))/(2 dr) instead of a
  hard zero (exact for the quadratic near-axis potential).
- `volume_integral_rz` clips to `geom.Domain()`.

Field shifts <=0.1% -> channel-rate goldens moved: **moller 7975 -> 7972, brems 784 -> 781,
bernoulli 1.0108 -> 1.0105** (these are the new exact goldens; electron physics unchanged).

## Layer 4 — staggering-aware handoff on genuinely cell-centered grids (`ee4b80e`)

WarpX RZ ES fields are nodal (rho, phi) / Yee-staggered (Er, Ez); the RREA solver works on
a cell-centered interpretation of the same index grid.  Two structural problems fixed:

1. **Registration**: the index-wise `copy_clamped` displaced the PIC charge by
   (+dr/2, +dz/2) and radially over-weighted it (annulus [i, i+1] for a node sample at
   i*dr).  Measured with the new observability columns: the legacy interpretation booked
   **+12.9%** too much charge for the compact seed column at dr = 5 m
   (`rho_pic_integral_nodal_as_cell_C` vs `rho_pic_integral_cell_interp_C`).  Now: bilinear
   node->cell interpolation in, ixType-driven cell->staggered/node averaging out (one-sided
   at physical edges, mirror-consistent on axis), clamped-bilinear `GatherFieldRZ`
   (informational ledger only — the WarpX pusher stays the sole owner of field kinematics).
2. **Grid tagging**: the adapters/fluid/events/solver used rho's *nodal-tagged* BoxArray,
   whose boxes overlap at shared node rows: NGP sources on a shared row landed in one of
   two diverging fluid copies (partially invisible to the solve), volume integrals
   double-counted those rows, and MLABecLaplacian — documented cell-centered-only — was fed
   nodal grids (it only worked through the MLMG alias + index-copy path).  Everything now
   runs on `convert(ba, cell)`: non-overlapping, in-contract, no phantom row.
   **Migration note: old checkpoints cannot be restarted by post-fix builds (mesh BoxArray
   changed); metadata SHA guards also make this intentional.**

Debug/validator wiring repaired along the way (production scales are exactly 1.0 ->
bit-identical):

- The schema-5 GS elastic samplers now honor `debug_scale_electron_scattering_theta` /
  `debug_scale_electron_wentzel_mfp` (lost in the GS upgrade — validation decks could no
  longer suppress elastic deflection).
- New `rrea.debug_scale_soft_radiative_drag` isolates the soft radiative drag
  (soft_radiative_drag_fix postdated the validator that needed to suppress it).
- `validate_rrea_single_count_field_work.py` had been failing at slope ratio 0.897 since
  the GS upgrade (10% <cos theta> deficit + soft drag at STP); with the isolation list
  extended it passes at **0.9998**.
- `validate_rrea_photon_absorption_profile.py`: its VisMF reader parsed the box-type digit
  as ncomp (accidentally right for nodal-tagged files only), the MFP table column is now
  `charged_feedback_mfp_m_stp`, and the mesh bins are cell-centred.  All energies pass at
  <=0.4% lambda error.

## Layer 5 — density-scaled fluid coefficients (`7227645`, follow-up 3)

New `rrea.fluid_attachment_model = constant (default) | density_scaled` with
nu(rho) = `attachment_nu2_stp_s`*rho + `attachment_nu3_stp_s`*rho^2, applied per cell with
the exact-exponential update.  Production capture driver defaults
(`run_rrea_profiled_video_capture.py`):

- `electron_mobility_model = reduced_stp_density_scaled`, mu_e(STP) = 0.05 m2/V·s
  (Morrow & Lowke 1997 weak-field range).  At ratio 0.25 this gives mu_e = 0.2 m2/V·s vs
  the old constant 0.1 — a 2x conductivity-per-electron increase at 12 km.
- `fluid_attachment_model = density_scaled`, nu3(STP) = 1.0e8 1/s (three-body e+O2+M,
  k3 ~ 2.5e-42 m6/s, Kossyi et al. 1992), nu2 = 0 (the field-dependent two-body
  dissociative channel is small at post-screening E/N — documented approximation, revisit
  if the quench field stays near threshold).  At ratio 0.25: nu = 6.25e6 1/s vs the old
  constant 2e6 — ~3x faster attachment.
- Validation decks/templates keep the constant model so validator goldens stay stable.
  Legacy behavior: `--fluid-attachment-model constant --electron-mobility-model absolute`.
- The quench-search / six-lambda drivers still use the legacy constants; adopt the new
  defaults there when the science campaign is rerun (they must be re-derived anyway, see
  the PIC-charge caveat above).

## Validation record (final exe, all layers)

- Native smokes: interaction tables, scattering sampler, low-energy fluid (incl. new
  analytic attachment checks at rho = 1.0/0.25 to 1e-12), conductivity Poisson — pass.
- Golden channel rates (new goldens): moller = 7972, brems = 781, bernoulli = 1.0105.
- `validate_rrea_maxwell_relaxation.py`: tau window PASS, dt-invariance 5e-4,
  sigma scaling error 0.008.
- `validate_rrea_single_count_field_work.py`: slope ratio 0.9998.
- `validate_rrea_transport_energy_ledger.py`: 2030 lines, worst error 7.7e-10.
- `validate_rrea_photon_absorption_profile.py`: all energies pass, <=0.4% lambda error.
- Scattering battery (geant4 data/emcalc/highland/GS slab) + full transport tables: pass.
- Multi-rank exercise of the layer-1 ghost path needs the next OLIVIA build+smoke; watch
  the new `offrank_event_*` counters there.

## Accepted approximations / still open (do not re-flag)

- Electrostatic only: no self-magnetic field or inductive response (Etheta and B stay 0);
  fine at RREA currents.
- The *field-lag* half of follow-up 6 remains: rho is deposited in the hook after the push,
  so the field that pushed the particles was solved from last step's charge (standard
  explicit-ES one-step lag; the previous fluid-vs-kinetic asymmetry is gone).
- Ion drift is off in production decks (ion displacement ~mm over microseconds).
- First-order upwind fluid advection (numerically diffusive), ion-ion recombination only
  (no electron-ion recombination), no electron diffusion, constant-nu2 approximation.
- `GatherFieldRZ` bilinear stencil clamps at rank-local box edges (informational only).
- Diagnostics metrics that read the *native* nodal rho (`rho_pic_integral_nodal_as_cell_C`)
  intentionally reproduce the legacy interpretation for comparison.
