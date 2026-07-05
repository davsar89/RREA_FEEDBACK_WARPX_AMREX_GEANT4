# Photon Transport Fix Plan (2026-07)

**Status:** PLAN — not yet implemented.
**Scope:** Photon transport and photon-process handling in the RREA MC-PIC
transport step (`native_amrex_rrea/warpx_overlay/Source/Rrea/` and
`native_amrex_rrea/src/RreaInteractionTables.cpp`).
**Origin:** Code review of the photon free-flight sampling, channel selection
(Compton / photoelectric / pair), photon creation (electron/positron
bremsstrahlung, positron annihilation), cuts, bookkeeping, and RNG policy,
performed 2026-07-03.

This document is a work order for an implementing agent. Each fix has: context,
exact code anchors, a prescribed change, acceptance criteria, and validation
requirements. Line numbers are from the 2026-07-03 tree; always re-locate by the
quoted search anchors before editing.

---

## 0. Global constraints (read first)

1. **AGENTS.md rules apply.** In particular:
   - Do NOT reintroduce calibrated transport scale factors. All physical scales
     stay `1.0`; sensitivity studies go through `rrea.debug_transport_sensitivity_*`.
   - After ANY change to interaction tables or transport scattering code, rerun
     the permanent validation harness (list in Section 12).
   - Prefer local runs; do not use OLIVIA unless explicitly requested.
2. **RNG policy.** The codebase preserves call-site RNG stream layouts across
   fixes (see comments tagged `khan_klein_nishina_rejection_2026_07`,
   `sauter_gavrila_photoelectron_angle_2026_07`). Rules:
   - `RreaRngChannel` (`warpx_overlay/Source/Rrea/RreaRng.H`) is
     **append-only**. The next free channel id is **99**.
   - Channel id **1052** is implicitly reserved: the photon channel debug-scale
     thinning draw uses `PhotonChannel + 1000` (see
     `RreaParticleInteraction.cpp`, search `std::uint64_t{1000}`). Do not
     allocate new channels in the 1041–1098 band.
   - Existing draws for existing events must keep their (channel,
     interaction_index) keys wherever feasible; when a fix must consume extra
     uniforms, use a NEW appended channel or a documented
     `RreaUniformStream` seeded from existing draws (existing precedent).
   - Every behavior change gets a named fix tag comment at the change site
     (pattern: `photon_transport_fix_2026_07/<short_name>`), and the tag is
     referenced in the evidence doc (Section 13).
3. **Rebuild procedure.** After editing files under
   `native_amrex_rrea/warpx_overlay/`, re-run
   `scripts/prepare_rrea_warpx_source.py`, then force the RREA objects to
   rebuild: delete stale `CMakeFiles/lib_rz.dir/Source/Rrea/*.cpp.obj`, the
   `lib/liblibwarpx.rz.*.a` archive, and `bin/warpx.rz*`, then run `ninja`
   (documented in AGENTS.md).
4. **No table regeneration is required** by any fix below (all fixes are
   runtime-side). If you nevertheless touch anything under
   `rrea_transport_tables/`, the full documented SHA
   repin cascade applies — avoid this.
5. **Commit strategy.** One commit per numbered fix (or per phase for Fix 4).
   Do not batch unrelated fixes. Do not push unless asked.

---

## 1. FIX-1 (HIGH, operational): `max_photon_macros` is parsed but never enforced

### Context
`rrea.max_photon_macros` is read at
`warpx_overlay/Source/Rrea/RreaWarpXCoupling.cpp:1270`
(`pp.query("max_photon_macros", m_max_photon_macros);`) and stored at
`RreaWarpXCoupling.H:448`, but `m_max_photon_macros` has **zero other
references** in the repository. The photon macro population is unbounded; in a
feedback-dominant regime every bremsstrahlung/annihilation event adds macros
with no cap (local RAM risk).

### Prescribed change
Implement a weight-conserving Russian roulette on the photon spawn batch,
applied inside `RreaWarpXCoupling::CreateLocalPhotons`
(`RreaWarpXCoupling.cpp:2402–2485`) just before the `AddNParticles` call:

1. Semantics: `max_photon_macros <= 0` (default) means "no cap" (preserves
   current behavior exactly).
2. When `> 0`:
   - Compute the current **global** valid photon macro count
     (`photons.TotalNumberOfParticles(true, false)` — this is collective; call
     it unconditionally on all ranks, in the same place, to avoid deadlock; the
     existing `ReduceLongSum` at 2458–2459 shows the required collectivity
     discipline).
   - Compute the global candidate spawn count (already reduced at 2458).
   - If `current + candidates > cap`, compute a global survival probability
     `p_survive = max( (cap - current) / candidates , p_floor )` with
     `p_floor = 0.01` (never fully suppress feedback; document this).
     Apply identically on every rank (all inputs are global scalars).
   - For each spawn `i` on the local rank, draw a uniform with channel
     `RreaRngChannel::ThinningRoulette` (= 71, already defined, currently
     unused for photons). Key it as
     `{RngSeed(), hash_of_spawn, step, i, ThinningRoulette}` where
     `hash_of_spawn` is derived from the spawn payload (e.g., splitmix64 of the
     bit patterns of `z_m`, `energy_eV`, and `weight`) — NOT from the vector
     index alone, so results do not depend on per-rank ordering more than they
     already do. Keep survivors and multiply their weight by `1/p_survive`.
   - Increment a new ledger pair `m_photon_roulette_killed_count/_weight`
     (and a mirrored survivor-weight-boost counter) and expose them in the same
     summary path as `m_photon_created_weight` (search `PhotonCreatedWeight`
     around `RreaWarpXCoupling.cpp:2807` for the pattern).
3. The plumbing needs `step` and `RngSeed()` inside `CreateLocalPhotons`;
   `RngSeed()` is a member, `step` must be passed in — extend the signature
   (callers: end-of-`Apply` spawn injection,
   `RreaParticleInteraction.cpp:2948–2958`, plus any test-mode callers found
   by grepping `CreateLocalPhotons`).
4. Fix tag: `photon_transport_fix_2026_07/photon_macro_roulette`.

### Acceptance criteria
- With `max_photon_macros` unset/0: bit-identical behavior (verify with the
  smoke run of Section 12.4 before/after).
- With a small cap (e.g., 1000) on a feedback-heavy test input: photon macro
  count stays ≤ cap + one batch overshoot; total created photon **weight**
  ledger (created + roulette-boost − roulette-killed) matches the uncapped run
  within MC noise; energy ledger still closes.
- Multi-rank (2-rank WSL/MPI) run does not hang (collectivity check).

---

## 2. FIX-2 (HIGH, correctness in MPI): RNG key has no rank component

### Context
`RreaParticleInteraction.cpp:1645–1648` builds
`rng_particle_id = |particle_id|`, and `RreaRngKey` (`RreaRng.H:8–14`) has
fields `{seed, particle_id, step, interaction_index, channel_id}` — no cpu/rank.
AMReX particle ids are unique only **per rank** (uniqueness is the pair
`(id, cpu)`). Two particles created on different ranks with equal ids receive
*identical* uniforms for every channel at every step → correlated histories in
any multi-rank run. The same pattern exists in the electron loop, positron
loop, and `spawn_positron_annihilation` — fix all of them uniformly.

### Prescribed change
1. Fold the AMReX cpu id into the key's `particle_id` field at every
   construction of `rng_particle_id` (electron loop ~line 1120s, photon loop
   1645–1648, positron loop — search all occurrences of
   `std::llabs(signed_particle_id)`):
   ```cpp
   // photon_transport_fix_2026_07/rng_rank_disambiguation:
   // AMReX ids are unique only per rank; fold cpu() into the upper bits so
   // distinct particles on different ranks never share an RNG stream.
   // cpu()==0 leaves the key numerically unchanged -> single-rank runs are
   // bit-identical with pre-fix results.
   std::uint64_t const rng_particle_id =
       static_cast<std::uint64_t>(std::llabs(signed_particle_id))
       ^ (static_cast<std::uint64_t>(tile.cpu(static_cast<int>(ip))) << 40);
   ```
   Use the particle's own stored `cpu()` (its birth rank, stable under
   redistribution), NOT `ParallelDescriptor::MyProc()` (which would change a
   particle's stream when it migrates between ranks).
   Verify the accessor: AMReX SoA particles expose `tile.cpu(i)` analogously to
   `tile.id(i)`; if the overlay uses `amrex::ParticleIDWrapper`, the CPU wrapper
   is `tile.cpu(...)` in the same style — confirm against
   `external/WarpX-26.06/Source/Particles/` usage before assuming.
2. Do this as a single mechanical change across all three species loops and the
   annihilation lambda's `rng_particle_id` parameter call sites so no stream is
   left rank-ambiguous.
3. Document explicitly in the evidence doc: single-rank runs (cpu==0 everywhere)
   are bit-identical; multi-rank runs change results (they were statistically
   wrong before).

### Acceptance criteria
- Single-rank smoke run (Section 12.4): bit-identical `rrea_reduced.csv`
  before/after.
- 2-rank run: no two particles ever share all key fields — add a temporary
  (removed before commit) assertion or an offline check via the seed-schedule
  debug output if available; at minimum demonstrate that two photons with equal
  ids on different ranks now draw different `PhotonInteraction` uniforms (unit
  test in `RreaRng` smoke if one exists — search `RreaRngSmoke`).

---

## 3. FIX-3 (HIGH, robustness): fail-hard table-range coupling and hard-coded guard constants

### Context
- `RreaInteractionTable::Interpolate` aborts out of range
  (`src/RreaInteractionTables.cpp:1650–1657`).
- `PhotonFeedbackMeanFreePath` (line 2481–2489) and
  `ElectronBremsstrahlungMeanFreePath` (2409–2417) use un-clamped
  `Require(...).Interpolate(...)`; the photoelectric subshell CDF aborts below
  its first group (2641–2643). Positron tables instead use
  `interpolate_clamped_energy` (196–207). Consequence: a photon with
  `photon_cutoff_eV <= E < table_min`, or an electron above the brems-loop
  entry threshold but below the brems table minimum, aborts a long run
  mid-flight.
- `v3_table_guard_fraction` hard-codes 1e10 / 1e11 / 1e10 eV
  (`RreaParticleInteraction.cpp:129–140`) instead of reading the loaded
  tables' actual energy ranges; a regenerated table with a different span
  silently invalidates the guard.

### Prescribed change (three parts)
**3a. Load/startup-time validation (fail early, not mid-run).**
In `RreaWarpXCoupling` where the manifest/schema consistency check already
lives (search the v3/v4 photon-feedback consistency check near
`RreaWarpXCoupling.cpp:1672`), after both the tables and the config are
available, assert:
- `photon_interaction_mfp_air` min energy `<= photon_cutoff_eV`;
- `photon_channel_probabilities_air` min energy `<= photon_cutoff_eV`;
- schema-4/5 only: photoelectric subshell CDF first group primary energy
  `<= photon_cutoff_eV`;
- `bremsstrahlung_mfp_air` and `brems_photon_energy_cdf_air` min energy
  `<= photon_cutoff_eV` (the electron brems subloop entry condition is
  `kinetic_energy_eV > PhotonCutoffEv()`, `RreaParticleInteraction.cpp:1277`);
- positron equivalents (`positron_bremsstrahlung_mfp_air`,
  `positron_annihilation_mfp_air`, `positron_hard_bhabha_mfp_air`) min energy
  `<= LowEnergyCutoffEv()`.
Abort with a message naming the table, its range, and the offending cutoff.
This requires small const accessors on `RreaInteractionTables` exposing
`{min,max}` energy for a named table and for the photon-channel /
subshell-CDF containers — add them to
`include/rrea/RreaInteractionTables.H` (header is append-friendly).

**3b. Guard constants from table metadata.**
Replace the hard-coded constants in `v3_table_guard_fraction` with values
queried once per `Apply` from the loaded tables (max energy of
`electron_stopping_power`-family, `photon_interaction_mfp_air`, and the
positron MFP tables respectively). Simplest: compute the three max energies at
the top of `Apply` and pass them into the helper (change its signature; it is
file-local in the anonymous namespace). Keep the guard semantics
(fraction of table max, strict-abort behavior in
`abort_if_strict_guard_failed`, lines 142–156) unchanged.

**3c. Do NOT silently clamp the photon MFP.**
Keep the hard abort for energies **above** table max (that is a genuine physics
overflow the guard band is supposed to catch first). For energies **below**
table min the load-time check in 3a makes runtime clamping unnecessary. Do not
switch these lookups to `interpolate_clamped_energy`; the strictness is a
feature once 3a exists.

Fix tag: `photon_transport_fix_2026_07/table_range_startup_guard`.

### Acceptance criteria
- A deliberately bad config (`rrea.photon_cutoff_eV` below the v4 table
  minimum) aborts at startup with a clear message, not mid-run.
- Default configs start and run unchanged; smoke run bit-identical.
- Strict-guard behavior (`strict_transport_guards`) unchanged on the
  `debug_transport_sensitivity` inputs.

---

## 4. FIX-4 (MEDIUM-HIGH, physics): interaction position bias and single-interaction-per-step

### Context
`Apply` runs **after** the photon push (hook chain:
`WarpXSolveFieldsES.cpp` patch → `RreaWarpXCoupling::BeforeFieldSolve`
(`RreaWarpXCoupling.cpp:3571/3622`) → `RreaAirInteraction.cpp:58` →
`RreaParticleInteraction::Apply`). Therefore:
1. A photon always flies the full `ds = c*dt` before its interaction resolves;
   all secondaries are spawned at the **end-of-step** position. The interacting
   subcycle index `selected_subcycle` (`RreaParticleInteraction.cpp:1686,
   1701`) is known but never used to interpolate the interaction point back
   along the flight path. Systematic downstream bias of energy deposition of up
   to `c*dt` per interaction.
2. At most one interaction per photon per step: the subcycle loop breaks at the
   first interaction (1702) and a Compton-scattered survivor is not re-tested
   over the remaining substeps. For keV–100 keV photons at sea-level density
   the per-step optical depth is not automatically small, so the
   double-interaction deficit is O(tau^2/2) per step.

### Prescribed change — implement in two phases, separately committed & validated

**Phase A: interaction-point repositioning (do this first).**
- In the photon loop, after an interaction is selected, compute the backtracked
  interaction point:
  ```
  remaining = (N_sub - selected_subcycle - u_frac) * ds_sub    // distance NOT yet "used"
  x_int = x_end - dir * remaining_x ; (same for y, z)
  ```
  where `u_frac` is a fresh uniform on a NEW appended channel
  `PhotonInteractionFraction = 99` keyed
  `{seed, rng_particle_id, step, selected_subcycle, 99}` (exponential-within-
  substep refinement is overkill at tau_sub <= 0.05; a uniform fraction is
  adequate — document this).
- Use `(x_int, y_int, z_int)` (and the derived `r_int = hypot(x,y)`,
  `z_int`) for ALL of: secondary spawn positions, `deposit_local_energy_as_ion_pairs`,
  `AccumulateIonizationEvent`, and the `Record*` mesh-position arguments in the
  Compton / photoelectric / pair branches (lines ~1735–2313).
- For an **absorbed** photon (photoelectric, pair), nothing else is needed —
  the particle is invalidated.
- For a **surviving Compton-scattered** photon, reposition it:
  `x_new = x_int + new_dir * remaining`, then write back
  `r_data[ip] = hypot(x_new, y_new)`, `theta_data[ip] = atan2(y_new, x_new)`,
  `z_data[ip] = z_new` in addition to the existing `u` update (1814–1816).
  **Redistribution:** the reposition can move a photon across a tile/box
  boundary. `deleteInvalidParticles()` (2314–2316) does not redistribute.
  Add a collective `photons.Redistribute()` after the photon loop **iff** any
  rank repositioned a photon — simplest correct form: reduce-or a
  `repositioned_photons` flag exactly like the `global_spawn_count` reduction
  pattern in `CreateLocalPhotons`, then call `Redistribute()` on all ranks
  together. Verify no iterator is alive at that point (the photon `WarpXParIter`
  loop must be closed first — it already is by 2314).
- RZ caveat: positions in this container are `(r, theta, z)` attribs
  (`PIdx::r/z/theta`); the loop already reconstructs Cartesian at 1620–1621, so
  reuse that convention in reverse.
- Fix tag: `photon_transport_fix_2026_07/photon_interaction_point`.

**Phase B: resume transport after a surviving Compton scatter.**
- After Phase A repositioning, let the scattered photon re-enter the
  interaction test for the remaining path length `remaining` with its NEW
  energy/MFP: recompute `photon_mfp`, `tau_rem`, subcycle count over
  `remaining` (respecting the same tau cap), and loop again. Bound the number
  of chained interactions per photon per step (e.g., 8) with a counter; on hit,
  stop testing (never abort) and increment a diagnostic counter routed through
  `RecordTransportGuardMetrics`.
- RNG: key the chained draws with `interaction_index = selected_subcycle`
  offset by a documented constant per chain round (existing precedent:
  `selected_subcycle + std::uint64_t{0x51f15eU}` at line 2155 and
  `subcycle + std::uint64_t{0x9e3779b9U}` at 2561). Use
  `+ chain_round * 0x9e3779b97f4a7c15ULL` and document it in `RreaRng.H`.
- Fix tag: `photon_transport_fix_2026_07/photon_multi_interaction`.

### Acceptance criteria
- Phase A: with `dt` chosen so `c*dt` ≈ several photon MFPs at 50 keV, the
  radial/longitudinal energy-deposition profile of a monoenergetic photon test
  (use/extend test mode `photon_interaction`, see
  `RreaParticleInteraction.cpp:3180–3192`) matches an analytic
  exp(-x/MFP) absorption profile; before the fix it is visibly stair-stepped/
  shifted by `c*dt`.
- Phase B: the transmitted fraction and buildup of a thick-slab photon test
  approaches the GEANT4 reference (the scattering harness of Section 12) —
  specifically rerun `scripts/validate_rrea_channel_rates_in_run.py` and
  the GEANT4-anchored validators; channel rates must stay within their
  documented tolerances and the Compton multiple-scatter tail should improve,
  not regress.
- Both phases: energy ledger closes (created = deposited + escaped + alive) on
  the standard quench-smoke input; no MPI hang with 2 ranks (Redistribute
  collectivity).
- Both phases change physics results by construction — record before/after
  comparisons in the evidence doc; DO NOT tune anything to match old outputs.

---

## 5. FIX-5 (MEDIUM, ledger correctness): bremsstrahlung residual deposit + dead code + e-/e+ clamp convention

### Context
Three related issues around the "sampled value exceeds available energy" clamp:
1. Electron brems (`RreaParticleInteraction.cpp:1296–1318`): when the
   sampled photon energy exceeds the electron kinetic energy, the photon is
   clamped **and the excess is deposited locally** (1312–1318) while the
   electron only loses the clamped amount → net energy injected from nothing.
   (In practice `sample_conditional_cdf` interpolates group tips exactly to the
   primary energy so the residual is ~roundoff — but the branch is conceptually
   wrong and will silently mask a future table bug.)
2. Legacy Compton residual deposit (1847–1856): the condition
   `compton_residual_energy_eV > 0 && schema4_transport` sits inside the
   **non-schema-4** branch (`} else {` of `if (schema4_transport)` at 1830), so
   it can never fire. Dead code.
3. Positron brems clamps differently (to `E − LowEnergyCutoffEv`, 2648–2650,
   no residual deposit) than electron brems (to full `E`, 1306–1308).

### Prescribed change
1. Delete the residual deposit block at 1309–1318 and the
   `sampled_photon_energy_eV` bookkeeping; keep the clamp
   `photon_energy_eV = min(sampled, E_e)`. Add the fix-tag comment explaining
   why clamp-without-deposit is the conserving choice.
   Optionally (recommended): if `sampled > E_e * (1 + 1e-6)`, increment a
   once-per-run `amrex::Warning` counter — a large overshoot indicates a broken
   table, which should be visible, not silently absorbed.
2. Delete the dead residual block at 1842–1856 in the legacy Compton branch
   (keep the kinematic-max clamp itself, 1842–1846, which is correct).
3. Positron brems: KEEP the current clamp (it guarantees the surviving positron
   stays above the transport cutoff and does not create energy) but add a
   comment cross-referencing the electron-side convention and why they differ.
   Do not change its physics in this pass.
4. Fix tag: `photon_transport_fix_2026_07/brems_residual_clamp_only`.

### Acceptance criteria
- Schema-4/5 smoke run: total-energy ledger unchanged within roundoff (the
  deleted deposit was ~roundoff-sized); channel-rate validator unchanged.
- Grep confirms no remaining `brems_residual_energy_eV` /
  `compton_residual_energy_eV` symbols.

---

## 6. FIX-6 (LOW, legacy schema-3 only): below-cutoff Compton-scattered photon killed without booking energy

### Context
Legacy (schema-3) Compton branch, `RreaParticleInteraction.cpp:1927–1930`:
when the scattered photon falls below `PhotonCutoffEv()` it is invalidated with
**no** energy accounting. The top-of-loop cutoff handler (1631–1639) books the
same situation via `AccumulateIonizationEvent(0, r, z, w, 0.5*LowEnergyCutoffEv, E_photon)`.
The ledger is therefore path-dependent (leak only in v3 runs).

### Prescribed change
In the legacy below-cutoff kill branch, replicate the top-of-loop legacy
accounting exactly (same `AccumulateIonizationEvent` argument pattern) before
`make_invalid()`. Guard with the same `schema4_transport == false` condition
that scopes the branch. Fix tag:
`photon_transport_fix_2026_07/legacy_compton_cutoff_book`.

### Acceptance criteria
- Schema-4/5 runs: bit-identical (branch not taken).
- A v3-manifest run (`rrea_mc_pic_v3_photon_feedback_table_set`
  manifest) shows improved ledger closure; no validator regressions.

---

## 7. FIX-7 (MEDIUM, needs a decision): ion-pair yield for sub-cutoff electron secondaries

### Context
Two coexisting deposit conventions for physically identical energy:
- Sub-cutoff **photon** energy → `E/W_air` ion pairs
  (`deposit_local_energy_as_ion_pairs`, `RreaParticleInteraction.cpp:693–728`).
- Sub-cutoff **electron** secondaries (Compton recoil 1794–1802, photoelectron
  2005–2013, legacy pair electron 2278–2286) → exactly **one** ion pair + one
  low-energy mesh electron of the event weight via
  `AccumulateIonizationEvent` (`RreaWarpXCoupling.cpp:2025–2048`), with the
  energy recorded only as a diagnostic.
If `LowEnergyCutoffEv >> W_air` (~34 eV), the ionization yield from the
electron-secondary branches is undercounted by up to `E_cutoff/W_air` per event
— UNLESS the low-energy fluid model downstream multiplies the mesh electrons.

### Prescribed change — investigation FIRST, code change only if warranted
1. Determine what consumes `AddLowElectronSource` /
   `AddPositiveIonSource` (search `RreaEventMesh` / `m_events` sinks) and
   whether the low-energy fluid applies any further multiplication or W-air
   conversion. Read `docs/PHYSICS_FIX_2026_07.md` and
   `docs/SCATTERING_REVIEW_2026_07.md` for prior decisions on this bookkeeping.
2. Outcome A (fluid does NOT multiply): change the sub-cutoff electron branches
   to book `1` primary ion pair (the actual ionization that freed the electron)
   **plus** `E_secondary/W_air` additional pairs via
   `deposit_local_energy_as_ion_pairs` for the thermalization cascade, and stop
   double-recording the energy in the diagnostic. This changes ionization
   source magnitudes → full validation rerun (Section 12) plus a before/after
   comparison on the constant-field density check.
3. Outcome B (fluid handles it): add a load-bearing comment at each site
   documenting the contract, and record the analysis in the evidence doc. No
   code change.
4. Either way, unify: photoelectric relaxation energy currently uses the
   W-air path (2019–2025) — after this fix all sub-cutoff *energy* must flow
   through exactly one convention.
5. Fix tag: `photon_transport_fix_2026_07/subcutoff_secondary_yield`.

### Acceptance criteria
- Written analysis in the evidence doc with the code paths traced.
- If Outcome A: RREA avalanche time / quench behavior comparison on the
  standard local benchmark documented; validators pass.

---

## 8. FIX-8 (LOW): renormalize interpolated photon channel probabilities

### Context
`SamplePhotonChannel` (`src/RreaInteractionTables.cpp:2491–2528`)
interpolates `p_compton`, `p_photoelectric`, `p_pair_nuclear`,
`p_pair_triplet` independently in log-energy; interpolation error leaves
`sum != 1` and the residual mass falls through to `PairProduction`
(final `return` at 2527). Below 1.022 MeV the pair-threshold guards
(`RreaParticleInteraction.cpp:2069–2074` schema-4; `2217–2220` legacy) turn
that into a null event (small artificial MFP lengthening); above threshold it
slightly inflates the nuclear-pair branch.

### Prescribed change
After interpolating the (up to four) probabilities, compute
`sum = p_compton + p_photo + p_pair_nuclear + p_pair_triplet`; if
`sum > 0`, divide all by `sum` before the cumulative comparison. Abort if
`sum <= 0` or non-finite (malformed table). Keep the split/non-split branch
logic identical. Fix tag:
`photon_transport_fix_2026_07/channel_prob_renorm`.

### Acceptance criteria
- `RreaInteractionTablesSmoke` photon-channel section
  (`src/RreaInteractionTablesSmoke.cpp:127–189`) still passes; extend it
  with an assertion that sampled channel frequencies at an off-grid energy
  match the renormalized probabilities.
- `validate_rrea_channel_rates_in_run.py` within tolerances.

---

## 9. FIX-9 (LOW): photoelectric relaxation-vs-binding consistency check

### Context
The runtime deposits `relaxation_energy_eV` locally
(`RreaParticleInteraction.cpp:2019–2025`) as the only return path for the
binding energy. If any subshell CDF row has `relaxation < binding`, the
difference silently vanishes from the ledger. The loader
(`load_photoelectric_subshell_cdf`, `src/RreaInteractionTables.cpp:1318ff`)
validates monotonicity and probability sums (1440–1448) but not
relaxation-vs-binding.

### Prescribed change
In the loader, per row: require `0 <= relaxation_energy_eV` and
`relaxation_energy_eV <= binding_energy_eV * (1 + 1e-9)`. Then, at the
**runtime** deposit site, deposit
`binding_energy_eV` — i.e., `relaxation + (binding − relaxation)` — OR
(simpler and equivalent given nothing escapes) deposit `binding_energy_eV`
directly and keep `relaxation` as a diagnostic only. Choose the direct-binding
deposit and comment that fluorescence transport is intentionally not modeled
(air K-shells < 1 keV, below the default photon cutoff anyway).
Fix tag: `photon_transport_fix_2026_07/photoelectric_binding_closure`.

### Acceptance criteria
- Table load of the current v4/v5 set passes the new check (if it does NOT,
  stop and report — that is a table-set finding, not a code fix; do not edit
  tables).
- Photoelectric test modes (`photoelectric_low_energy_deposit`,
  `photoelectric_kinetic_electron`, `RreaParticleInteraction.cpp:3059–3097`)
  pass; energy ledger exact for a monoenergetic photoelectric-dominated run.

---

## 10. FIX-10 (CLEANUP, zero behavior change)

1. **Dead code removal:** `TwoGammaAnnihilationFinalState` and
   `sample_two_gamma_annihilation` (`RreaParticleInteraction.cpp:545–624`)
   are never called (superseded by `SamplePositronAnnihilationFinalState` plus
   the inline fallback at 777–796). Delete both.
2. **Debug channel scale > 1 warning:** `photon_channel_debug_scale`
   (98–113) combined with the call-site thinning (1717–1733) silently treats
   scales > 1 as 1 (thinning-only). At input-parse time (where
   `debug_compton_channel_scale` etc. are read in `RreaWarpXCoupling.cpp` —
   grep for the parameter names), emit `amrex::Warning` when a channel scale
   exceeds 1.0, stating that boosting is not supported.
3. **Document the thinning-attenuation side effect:** the debug thinning
   discards interactions without weight compensation, which also *reduces
   photon attenuation* (a thinned photon continues undamped). Add this to the
   comment at the thinning site and to the sensitivity-inputs documentation
   (wherever `debug_transport_sensitivity_*` inputs are described in `docs/`).
4. **Diagnostics caveat doc:** add a short note in the relevant docs page that
   `rrea_photons` stores photon energy in eV as `|u|` (set in
   `CreatePhoton`/`CreateLocalPhotons`, `RreaWarpXCoupling.cpp:2368–2375,
   2441–2452`), so stock WarpX momentum/energy diagnostics for this species are
   unphysical; only the RREA ledgers are valid.
5. Do NOT refactor the photon subcycle loop into a single-draw form in this
   pass (it becomes moot after FIX-4 Phase B restructures the loop).

### Acceptance criteria
- Compiles; smoke run bit-identical; grep shows the removed symbols are gone.

---

## 11. Explicitly OUT of scope (do not do)

- Pair-production transverse-momentum balance / correlated e-/e+ azimuths
  (`SamplePairFinalState`, `src/RreaInteractionTables.cpp:2825–2843`): the
  sampler is documented as approximate; leave as-is.
- Rayleigh scattering channel: deliberately excluded by policy
  (`generate_v4_final_candidate_tables.py:759`,
  `build_rrea_full_transport_tables.py:450` — "charged_feedback excludes
  rayleigh"); MFP and channels are consistent. Leave as-is.
- Any table regeneration or manifest SHA repin.
- Any change to the electron/positron elastic (GS) machinery.
- Reordering the `Apply` hook relative to the field solve or particle push.

---

## 12. Validation matrix (run after the indicated fixes)

Build first per Section 0.3. Commands run from the repo root, locally.

1. **Compile + unit smokes (after every fix):**
   - `rrea_scattering_sampler_smoke` (photon samplers covered at
     `src/RreaScatteringSamplerSmoke.cpp:444–607`).
   - `RreaInteractionTablesSmoke` (photon channels 127–189).
2. **GEANT4-anchored validators (after FIX-4, FIX-5, FIX-7A, FIX-8, FIX-9):**
   - `scripts/validate_rrea_scattering_vs_geant4_data.py`
   - `scripts/validate_rrea_scattering_vs_geant4_emcalc.py`
     (needs the `tools/geant4_reference_dump` dump CSV)
   - `scripts/validate_rrea_elastic_highland_vs_references.py` (audit anchor)
   - `scripts/validate_rrea_gs_vs_geant4_slab.py` (schema-5)
3. **In-run channel rates (after FIX-1, FIX-4, FIX-7A, FIX-8):**
   - `scripts/validate_rrea_channel_rates_in_run.py`
4. **Reproducibility smoke (after EVERY fix; the "bit-identical" gate for
   FIX-1 default-off, FIX-2 single-rank, FIX-3, FIX-10):**
   - `scripts/run_rrea_constant_field_density_check.py` — **always pass
     `--manifest` pointing at the schema-4/5 manifest** (it defaults to the
     legacy v3 manifest; AGENTS.md warning). Compare `rrea_reduced.csv`
     byte-for-byte (or with an epsilon diff where a fix intentionally changes
     physics — state which in the evidence doc).
5. **MPI collectivity (after FIX-1, FIX-2, FIX-4):** a short 2-rank run of the
   same density check; assert clean completion and closed ledger.
6. **RAM watch:** per AGENTS.md, monitor local RAM during the FIX-1 capped and
   uncapped feedback runs.

---

## 13. Deliverables

1. Code changes per fix, individually committed, each with its fix tag in the
   diff.
2. An evidence document `docs/PHOTON_TRANSPORT_FIX_2026_07.md` following the
   style of `docs/PHYSICS_FIX_2026_07.md`, containing: per-fix summary, before/
   after numbers for every physics-affecting change (FIX-4, FIX-6 on v3,
   FIX-7A, FIX-8, FIX-9), validator outputs, and the FIX-7 investigation
   write-up (even if Outcome B / no code change).
3. An updated AGENTS.md note is NOT required unless FIX-7A changes ionization
   bookkeeping semantics — in that case add one line pointing at the evidence
   doc.

## 14. Suggested execution order

```
FIX-10 (cleanup, establishes bit-identical baseline artifacts)
FIX-3  (startup guards; protects everything after it)
FIX-5  (small ledger fix, near-zero risk)
FIX-6  (legacy bookkeeping)
FIX-2  (RNG rank key; single-rank identical)
FIX-1  (photon macro cap)
FIX-8  (channel renorm)
FIX-9  (photoelectric closure)
FIX-7  (investigation, then decision)
FIX-4A then FIX-4B (largest physics change last, on top of a clean base)
```

Rationale: everything before FIX-4 preserves single-rank bit-identity (or is a
strict ledger improvement), so the reproducibility smoke cleanly isolates the
intentional physics change to the final fix.
