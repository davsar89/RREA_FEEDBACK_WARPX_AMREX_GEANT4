# 2026-07 Photon Transport Fixes — Evidence

Status (2026-07-03): 10 of 11 fixes implemented, committed, and compile-clean on
`main` (pushed to the UiB origin); the native tables + scattering-sampler smokes pass
against the schema-5 manifest. **FIX-4B is deliberately not planned** (see its section —
an `O(τ²/2)` sub-percent correction already captured across steps, for the worst
risk/reward in the set: a core-loop refactor with control-flow hazards).
Two fixes change physics materially — **FIX-7** (sub-cutoff ionization yield, ~29×) and
**FIX-4A** (interaction-point reposition). Their validation gates were run on
2026-07-03 (see the Validation section): the full GEANT4-anchored suite, in-run channel
rates, FIX-4A energy-ledger closure, RREA avalanche and Maxwell relaxation all PASS, and
the **FIX-7 before/after is measured quench-neutral** for standard RREA. Two checks
remain open because they cannot run on the local NOMPI build — the FIX-4A `exp(−x/MFP)`
absorption profile (needs a bespoke harness) and the 2-rank MPI collectivity/decorrelation
(needs an MPI-compiled WarpX). Implements the work order in
`docs/PHOTON_TRANSPORT_FIX_PLAN_2026_07.md`; each fix carries a
`photon_transport_fix_2026_07/<tag>` comment at the change site.

Commit map: FIX-10 `1398f7e`, FIX-3 `027b57e`, FIX-5 `703e4c0`, FIX-6 `49f248c`,
FIX-2 `86a092f`, FIX-1 `70d5e69`, FIX-8 `cd71525`, FIX-9 `29aa3a8`, FIX-7 `ee825fb`,
FIX-4A `b81aa75`.

All physical scales stay `1.0`; no interaction tables were regenerated (every fix
is runtime- or loader-side). The bit-identity gate is the byte comparison of
`rrea_reduced.csv` from the constant-field density smoke; per-fix status is
recorded below.

## Why

A code review of the schema-4/5 photon path (free-flight sampling, channel
selection, photon creation, cuts, bookkeeping, RNG policy) found the interaction
rates correct but ten defects ranging from an unenforced macro cap and a
rank-ambiguous RNG key (both multi-rank/operational) to interaction-position bias
and single-interaction-per-step (physics). This document records each fix, its
evidence, and its validation.

## Fix-by-fix

### FIX-1 — enforce `max_photon_macros` (weight-conserving roulette) — commit 70d5e69

`rrea.max_photon_macros` was parsed (`RreaWarpXCoupling.cpp` `ReadParameters`)
but had **zero** other references — the photon macro population was unbounded, a
local-RAM risk in feedback-dominant regimes.

Fix (`photon_transport_fix_2026_07/photon_macro_roulette`): in
`CreateLocalPhotons`, before `AddNParticles`, apply a weight-conserving Russian
roulette when `max_photon_macros > 0`. All inputs to the survival probability are
**global scalars** — collective `TotalNumberOfParticles(true,false)` current count,
the reduced candidate count, and the manifest cap — so every rank computes the same
`p_survive = max((cap−current)/candidates, p_floor=0.01)` and applies it to its own
macros. Survivors (drawn on channel `ThinningRoulette`, keyed by a splitmix64 hash
of the spawn payload `(z, energy, weight)` so the decision is independent of
per-rank ordering) get weight × `1/p_survive`; killed macros are dropped.
`m_photon_created_weight` records the boosted survivor weight actually added
(weight-conserving in expectation). New diagnostics
`photon_roulette_killed_count/_weight/_boost_weight` are exposed in the metadata
summary. The `p_floor` never fully suppresses feedback → the population may
overshoot the cap by up to one batch (documented tradeoff).

- Default (`max_photon_macros <= 0`): the roulette branch and its collective are
  not entered → **bit-identical**.
- Signature gained `step` (plumbed from `Apply`); the sole caller was updated.

### FIX-2 — fold `cpu()` into the RNG key — commit 86a092f

`RreaRngKey` had fields `{seed, particle_id, step, interaction_index,
channel_id}` with no rank component, but AMReX particle ids are unique only **per
rank** — the unique identity is the pair `(id, cpu)`. Two particles created on
different ranks with equal ids received identical uniforms for every channel at
every step → correlated histories in any multi-rank run.

Fix (`photon_transport_fix_2026_07/rng_rank_disambiguation`): at all three
species-loop constructions (electron, photon, positron) fold the particle's own
stored birth rank into the key:
`rng_particle_id = |id| ^ (tile.cpu(ip) << 40)`. The annihilation lambda receives
`rng_particle_id` as a parameter, so it inherits the folded value. Uses the
particle's stored `cpu()` (stable under redistribution), not `MyProc()`.

- `cpu() == 0` leaves the key numerically unchanged → single-rank runs are
  **bit-identical**; multi-rank runs change because they were statistically wrong
  before.
- The current local build is NOMPI, so the 2-rank collectivity/decorrelation check
  (plan §2 acceptance) must be run by the user against an MPI build; single-rank
  bit-identity is verifiable locally.

### FIX-3 — startup table-range guards + guard ceilings from metadata — commit 027b57e

Photon-side MFP/CDF lookups hard-abort out of range; the transport energy guard
hard-coded `1e10/1e11/1e10` eV instead of reading the loaded tables' spans.

Fix (`photon_transport_fix_2026_07/table_range_startup_guard`), three parts:

- **3a (fail early, not mid-run):** new range accessors on
  `RreaInteractionTables` (`TableEnergyRangeEv`, `ConditionalCdfEnergyRangeEv`,
  `PhotonChannelEnergyRangeEv`, `PhotoelectricSubshellEnergyRangeEv`). At table
  load, for the lookups that **hard-abort** out of range
  (`photon_interaction_mfp_air`, `bremsstrahlung_mfp_air`,
  `photon_channel_probabilities_air`, `brems_photon_energy_cdf_air`,
  `photoelectric_subshell_cdf_air`) assert their minimum ≤ `photon_cutoff_eV`
  (fail-closed `Abort`). The positron MFP lookups **clamp** (`interpolate_clamped_
  energy`) rather than abort, so a cutoff below their minimum is surfaced with a
  one-time load **Warning** (not an abort) — this keeps the current
  `low_energy_cutoff_eV = 1000` / `positron_annihilation_mfp_air` min = 1e4 config
  running while making the low-energy clamp bias visible rather than hidden.
  (Chosen deliberately per the "do not hide lower-energy problems" guidance.)
- **3b (ceilings from metadata):** `v3_table_guard_fraction` takes the loaded
  tables' max energies, queried once per `Apply`. The current v4/v5 set queries to
  exactly the former constants (electron hard-Moller MFP 1e10, photon MFP 1e11,
  positron brems MFP 1e10), so the guard fraction is **bit-identical**; a
  regenerated span is now tracked automatically.
- **3c:** photon MFP lookups keep their hard abort **above** table max (strictness
  is a feature once 3a exists); not switched to clamped.

Verified the current v4/v5 table minima (all photon-side = 1e3 eV = cutoff) pass
the fail-closed checks, and `max_table_energy_guard_fraction` (recorded) is
unchanged because the queried maxes equal the old constants.

### FIX-5 — brems residual clamp-only; remove dead residual deposits — commit 703e4c0

Fix (`photon_transport_fix_2026_07/brems_residual_clamp_only`):

- **Electron brems:** clamp the sampled photon energy to the electron kinetic
  energy **without** depositing the clamped-off excess. The old branch deposited
  that residual locally while the electron lost only the clamped amount → net
  energy from nothing. The CDF tips interpolate exactly to the primary energy so
  the residual is 0/roundoff; a > 1e-6 relative overshoot now warns once
  (broken-table signal) instead of being silently absorbed.
- **Legacy Compton:** delete the dead residual deposit — it was gated on
  `schema4_transport` inside the non-schema-4 branch, so it could never fire. The
  kinematic-max clamp is kept.
- **Positron brems:** keep the `(E − LowEnergyCutoffEv)` clamp; add a comment
  cross-referencing the electron convention. No physics change.

Ledger unchanged within roundoff; grep confirms no remaining
`brems_residual`/`compton_residual` symbols.

### FIX-6 — book energy for below-cutoff legacy Compton-scattered photon — commit 49f248c

Fix (`photon_transport_fix_2026_07/legacy_compton_cutoff_book`): in the legacy
(schema-3) Compton branch, a scattered photon that drops below the photon cutoff
was invalidated with no energy accounting, while the top-of-loop below-cutoff
handler books it via `AccumulateIonizationEvent(0, r, z, w, 0.5*LowEnergyCutoffEv,
E_photon)`. Replicate that booking before `make_invalid()` so the v3 ledger is
path-independent.

- Schema-4/5 runs: **bit-identical** (branch is legacy-only).

### FIX-8 — renormalize interpolated photon channel probabilities — commit cd71525

Fix (`photon_transport_fix_2026_07/channel_prob_renorm`): `SamplePhotonChannel`
interpolated the four channel probabilities independently in log-energy, so their
sum ≠ 1 and the residual mass fell through to the `PairProduction` catch-all (below
1.022 MeV the pair guards turned that into a null event → artificial MFP
lengthening; above threshold it inflated nuclear pair). Renormalize to a proper
categorical before the cumulative comparison; abort on non-positive/non-finite sum.
Split/non-split branch logic unchanged.

Added a `RreaInteractionTablesSmoke` regression guard: at an off-grid energy
above the pair threshold the sampled channels form a monotonic normalized partition
of [0,1) with the pair branch reachable (no residual dead zone). Tables smoke
passes against the schema-5 manifest (`manifest_sha256=4023b515…`).

- Small intentional channel-rate correction (sub-percent where tables are already
  near-normalized); in-run rates gated by `validate_rrea_channel_rates_in_run.py`.

### FIX-9 — photoelectric binding-energy closure — commit 29aa3a8

Fix (`photon_transport_fix_2026_07/photoelectric_binding_closure`):

- **Loader:** require per subshell row `0 ≤ relaxation_energy_eV ≤
  binding_energy_eV·(1+1e-9)`. The current 897-row table passes (verified:
  `relaxation == binding` for every row).
- **Runtime:** deposit the **full binding energy** locally (not just the tabulated
  relaxation energy) — if a row had `relaxation < binding` the difference would
  silently vanish from the ledger. Relaxation is kept as a diagnostic. Fluorescence
  transport is intentionally not modeled (air K-shell edges < 1 keV, below the
  default photon cutoff), so treating all binding energy as local thermalization is
  exact here.

- For the current v4/v5 table `relaxation == binding`, so this is **bit-identical**
  — a robustness fix.

### FIX-7 — sub-cutoff electron secondary ion-pair yield — commit ee825fb — **Outcome A (MAJOR physics change)**

**Investigation (traced end-to-end).** `AccumulateIonizationEvent`
(`RreaWarpXCoupling.cpp`) books exactly **one** ion pair of the event weight
regardless of the secondary's energy (`AddPositiveIonSource` + `AddLowElectronSource`);
its energy argument feeds only `AddIonizationDiagnostic` (a diagnostic field). The
low-energy fluid consumes `m_s_low_electron` / `m_s_positive_ion` at **face value** —
`RreaEventAccumulator::NormalizeAndSync` divides by `volume·dt` only, then
`LowEnergyFluidState::UpdateFromIonizationSource` does `ne += rate·dt`,
`ComputeConductivity` = mobility × carrier **number** density — with **no E/W_air
multiplication anywhere** (grep `W_air` over `LowEnergyFluidState.cpp`: zero hits). By
contrast `deposit_local_energy_as_ion_pairs` books `E/W_air` pairs. The repo's own
prior `demoted_energy_deposit_fix` (`docs/PHYSICS_FIX_2026_07.md`) had to **add** an
explicit `E/W_air` deposit for demoted parent electrons "…previously up to ~2900
pairs/electron were dropped, weakening the conductivity source" — direct proof the
fluid does not multiply. ⇒ **Outcome A**: sub-cutoff electron secondaries undercount the
ionization/conductivity source by up to `E_cutoff/W_air` (~29× at the default 1000 eV
cutoff, ~34 eV W_air).

**Fix (`photon_transport_fix_2026_07/subcutoff_secondary_yield`).** In each sub-cutoff
branch — Compton recoil (schema-4 + legacy), photoelectron, pair electron, triplet
recoil — keep the one primary ion pair (the ionization that freed the electron) but set
its diagnostic energy argument to 0, and add
`deposit_local_energy_as_ion_pairs(…, E_secondary)` so the secondary's kinetic energy
thermalizes into `E_secondary/W_air` cascade pairs. Kinetic (≥ cutoff) branches are
unchanged (the macroparticle carries the energy). This unifies all sub-cutoff energy
onto the single W_air convention (matching FIX-9's binding deposit — plan §7 item 4).

> **⚠ Validation gate:** this materially increases the low-energy ionization source, so
> conductivity/quench/avalanche behaviour changes by construction. A before/after
> constant-field density check and an RREA avalanche/quench comparison **must** be run
> (and recorded here) before this is used for production results.

### FIX-4 — interaction-position bias and single-interaction-per-step

**Phase A (`photon_interaction_point`) — DONE, commit b81aa75.** `Apply` runs after
the photon push, so every photon flew the full `ds = c·dt` and all secondaries were
spawned at the **end-of-step** position (systematic downstream bias up to `c·dt` per
interaction). Now the interaction point is backtracked into the selected sub-step
(fresh uniform on new channel `PhotonInteractionFraction = 99`;
`interaction_point = end − dir·remaining_m`); the end-of-step position is renamed
`(r/x/y/z)_end` and kept only for the sub-cutoff kill and the MFP density lookup,
while every channel branch's spawns/deposits/`Record*` transparently use the
interaction point. A surviving Compton photon is repositioned to
`interaction_point + new_dir·remaining_m` with its RZ `(r, theta, z)` written back;
a collective `photons.Redistribute()` runs after the loop iff any rank repositioned
one (`ReduceIntMax` guard). Physics change — needs the monoenergetic absorption-profile
check (§12) before production use.

**Phase B (`photon_multi_interaction`) — assessed and deliberately NOT planned.** After
a surviving Compton scatter the photon should re-enter the interaction test over its
remaining path with the new energy/MFP, bounded to a chain count. Two independent
reasons keep it out — the physics payoff is sub-percent and the implementation risk is
the worst in the fix set:

- **Negligible physics payoff — multiple scattering is already captured.** A survivor
  keeps its reduced energy, rotated direction, and repositioned coordinates (Phase A)
  and is transported again on the **next** step, where it can Compton-scatter again;
  the full multi-scatter random walk is present *across* steps. Phase B only resolves a
  *second* interaction *within the same step* instead of deferring it one step. The size
  of that correction is set by the photon path per step vs. the mean free path. At the
  CFL ceiling with 5 m cells, `c·dt ≤ ~4.5 m ≈ one cell` (and dt can only be smaller),
  while the measured total MFP (§12) is ~12 m (20 keV), ~55 m (100 keV), ~130 m (1 MeV)
  at STP. So the per-step optical depth is τ ≈ 0.03–0.08 across the 0.1–1 MeV bulk, and
  the missed-second-interaction term is `O(τ²/2)` — of order 0.1 % of photons (0.06 % at
  1 MeV, 0.3 % at 100 keV) — and even that fraction is only *deferred by one step*
  (≤ one cell of spatial slip), not lost. The 20 keV corner (τ ~ 0.4) is where it would
  first bite, but there photoelectric dominates and Compton survivors fall below cutoff
  almost immediately, so the survivor population is tiny.

- **High implementation risk.** It requires wrapping the ~700-line interaction-resolution
  block (MFP → sub-step loop → interaction point → all channel branches) in a re-entrant
  chain loop, and that block contains `continue` statements (the debug-thinning skips at
  the channel-scale site, and others) that currently mean "advance to the next photon"
  but would silently mean "advance to the next chain round" under a wrapping loop — a
  control-flow hazard that risks an infinite loop / energy non-conservation in the **core
  RREA transport path**, and one that cannot be physics-validated (thick-slab buildup vs
  GEANT4) in this session. Largest core-loop change in the set for the smallest
  correction — the worst risk/reward ratio.

**Standing decision (2026-07-03): not planned.** Revisit only if a run moves `c·dt`
toward the photon MFP — coarser time stepping, or a denser / low-energy-dominated photon
population whose MFP approaches the cell size. The tell-tale to watch for is the §12
absorption-profile `λ_fit` drifting systematically *above* the table MFP once the fit
window is widened into the multiscatter tail (photons coasting too far before their
second interaction stretch the tail). Today, with the near-region fit, λ matches to
< 1 %, confirming one-interaction-per-step is accurate in this regime.

Scaffolding is already in place for a follow-up: `RreaRngChannel::
PhotonInteractionFraction = 99` and `kPhotonChainRoundStride` (`RreaRng.H`).
Suggested implementation: rebase `rng_particle_id = rng_particle_id_base +
chain_round·kPhotonChainRoundStride` at the top of each round (round 0 == base →
bit-compatible; all existing branch draws then decorrelate per round with no per-draw
edit), carry mutable per-round `(x/y/z)_end`, `dir`, `photon_energy_eV`,
`available_path_m`; convert the in-region `continue`s to the correct break/round
semantics; and route a bounded-chain diagnostic through `RecordTransportGuardMetrics`.

### FIX-10 — cleanup (dead code, debug-scale warning, docs) — commit 1398f7e

Fix (`photon_transport_fix_2026_07/{cleanup,debug_scale_boost_warning,thinning_attenuation_note}`):

- Removed dead `TwoGammaAnnihilationFinalState` + `sample_two_gamma_annihilation`
  (superseded by `SamplePositronAnnihilationFinalState` + the inline two-gamma
  fallback; confirmed no callers).
- Warn (`amrex::Warning`) at parse time when a photon channel debug scale > 1,
  since the call-site thinning treats > 1 as 1.0 (thinning-only, cannot boost).
- Documented the thinning-attenuation side effect at the thinning `continue`-site.

Zero behavior change (**bit-identical**).

Two documentation notes belong with this fix (plan §10.3/§10.4):

- **Thinning attenuation:** the per-channel debug thinning discards interactions
  without weight compensation, so a thinned photon continues **undamped** — it also
  reduces the effective photon attenuation for that channel, not just the secondary
  yield. These channel debug scales are pinned to 1.0 in production; they are a
  sensitivity knob only (see `rrea.debug_*_channel_scale`, documented alongside
  `debug_transport_sensitivity_*` in `docs/PHYSICS_FIX_2026_07.md` /
  `docs/SCATTERING_REVIEW_2026_07.md`).
- **`rrea_photons` diagnostics caveat:** the photon species stores photon energy in
  eV as `|u|` (set in `CreatePhoton`/`CreateLocalPhotons`), so stock WarpX
  momentum/energy diagnostics for this species are unphysical; only the RREA
  ledgers (`photon_created_weight`, `transport_photon_energy_eV`, the
  `AccumulateIonizationEvent` sinks) are valid for this species.

## Validation

**Done in this session**

- **Compile:** all 10 fixes build clean in the WarpX overlay
  (`tmp/build_warpx_fix2026`, NOMPI/OMP/DP).
- **Native smokes (schema-5 manifest `4023b515…`):** `rrea_interaction_tables_smoke`
  passes (incl. the new FIX-8 channel-renorm partition guard and the FIX-9 loader
  check); `rrea_scattering_sampler_smoke` passes with all Compton/photoelectron
  golden values byte-unchanged (FIX-8 touches only channel selection, not the
  final-state samplers).
- **Bit-identity reasoning (`rrea_reduced.csv` gate):** FIX-10, FIX-3, FIX-6, FIX-9
  are bit-identical by construction; FIX-1 (default-off) and FIX-2 (single-rank) are
  bit-identical; FIX-5 is within roundoff; FIX-8 is a small intentional channel-rate
  change.

**Validation runs executed (2026-07-03, local NOMPI build `tmp/build_warpx_fix2026`)**

All of plan §12 that is runnable on the local (NOMPI) build was executed and passed.
Reference dumps under `tmp/scattering_validation/`; run outputs under
`tmp/scattering_validation/{fix7_before,fix7_after,channel_rates_run}` and
`runs_rrea/fix_validation_*`.

- **GEANT4-anchored samplers (plan §12.2) — all PASS.**
  - `validate_rrea_scattering_vs_geant4_data.py`: S2–S7 green, max rel-err ~5e-6.
  - `validate_rrea_scattering_vs_geant4_emcalc.py`: E1–E9 within tolerance.
  - `validate_rrea_elastic_highland_vs_references.py`: Highland-log max |ratio−1|
    = 0.096 (<0.15); GS core width 0.148 (<0.20).
  - `validate_rrea_gs_vs_geant4_slab.py` (schema-5): `status=passed`, 0 issues
    (>100 MeV WentzelVI χ² items are informational/not-required).
  - Supplementary photon anchors (also PASS): `validate_rrea_photon_xsec_vs_geant4_emcalc.py`
    (0 issues; XCOM-vs-G4 median 0.3–1.3%), `validate_rrea_photon_finalstate_vs_geant4.py`
    (Compton KN `rel_eps` ≤7e-3, Sauter–Gavrila photoelectron, Bethe–Heitler pair share).
- **In-run channel rates (plan §12.3) — PASS.** `validate_rrea_channel_rates_in_run.py`:
  Møller 0.9865, brems 1.0496, Møller Bernoulli 1.0108 — confirms FIX-8 renormalized
  channel selection + FIX-4A reposition do not distort per-channel rates.
- **FIX-4A energy-ledger closure — PASS.** `validate_rrea_transport_energy_ledger.py`:
  2030 ledger lines, worst continuous error 8.44e-10, worst discrete excess 0, 0 failures.
- **FIX-4A absorption profile vs `exp(−x/MFP)` — PASS.**
  `validate_rrea_photon_absorption_profile.py` injects a monoenergetic +z photon pencil beam
  (new **default-off** `rrea.transport_photon_beam_*` test knobs → `CreateLocalPhotons`) into a
  field-off, seed-free RZ run, sums the per-step RREA VisMF `ionization_event_count` deposition
  FABs (embedded VisMF/FabOnDisk parser — no in-repo reader existed), and fits the interaction-depth
  profile to `exp(−(z−z0)/λ)`. λ_fit matches the runtime `photon_interaction_mfp_air` table (the MFP
  the transport actually samples) to **+0.75 %** at 20 keV (12.11 vs 12.02 m) and **−0.58 %** at
  100 keV (55.44 vs 55.76 m), across a photoelectric-influenced and a Compton-dominated regime. The
  profiles are clean single exponentials (ln-residual RMS 0.032 / 0.047); the residual's `ds`-period
  comb amplitude is **0.0066** — no end-of-step deposit quantization onto the `ds`=6.3 m step planes
  (the pre-FIX-4A signature would be order 1), directly confirming FIX-4A places interactions at the
  smooth sub-step point. Runs under `runs_rrea/photon_absorption_profile/`. (The beam
  injector is gated on macro count > 0, default 0, so production decks are byte-identical; the
  v3_photon_feedback set's 10 keV `brems_photon_energy_cdf_air` floor requires `photon_cutoff_eV`
  ≥ 10 keV, above both beam energies, so the profile is unaffected.)
- **RREA avalanche vs Coleman–Dwyer — PASS.** `validate_rrea_avalanche_length.py`:
  ln(M) measured/analytic 1.368/1.589 (100), 2.482/2.685 (120), 4.131/4.329 (150 kV/m).
- **Maxwell (conductivity→Poisson quench) relaxation — PASS.**
  `validate_rrea_maxwell_relaxation.py`: τ measured 9.10e-8 vs 5.80e-8 estimate
  (window PASS), dt-invariance Δ=0.0005 (PASS), σ-scaling τ(ne)/τ(2ne)=1.985 vs 2.0 (PASS).

**FIX-7 before/after (the plan §7 quench gate) — MEASURED, quench-neutral.** The
pre-FIX-7 binary was built by reverse-applying *only* commit `ee825fb` on HEAD (FIX-4A
retained), so the two arms differ solely by FIX-7's sub-cutoff deposit. FIX-7 adds no
RNG draws, so the histories are identical (photon-interaction/Compton/photoelectric/Møller
counts bit-match across the run). On the standard 10 MeV / 100 kV/m / ρ=0.25 constant-field
deck (30k macros, 15 steps):

- `total_S_low_electron`, `max_sigma`, `min_tau_m`, `field_fraction_*`: **unchanged**
  to full output precision.
- `total_ne_low` (cumulative): relative delta **9.5e-9** — the divergence appears
  **exactly at step 6**, the single step where a sub-cutoff photoelectron occurs
  (`photoelectric_low_electron_weight` 0→1; all Compton/pair sub-cutoff weights stay 0);
  an instantaneous ~1.5e-7 blip in the source, decaying in relative terms as the
  Møller-dominated density grows.
- Interpretation: FIX-7's ≤~29×-per-event correction is **active** (nonzero, live at the
  event) but numerically swamped (~1e-8) by the electron-Møller sub-cutoff source
  (`transport_low_secondary_weight` ≈ 5.4e8) that dominates the RREA ionization budget.
  At RREA energies almost all photon secondaries land above the 1 keV cutoff (kinetic
  branch), so the sub-cutoff *photon* channel FIX-7 touches is rare. **FIX-7 is correct
  by construction (unifies onto the W_air convention) and does not perturb standard-RREA
  quench behaviour.** (A photoelectric-heavy / soft-photon regime would surface a larger
  per-event effect, but the source-dominance argument bounds it to sub-percent there too.)

**Still open (needs your MPI build)**

- **FIX-4A absorption profile vs `exp(−x/MFP)`:** ✅ **DONE** — see the
  `validate_rrea_photon_absorption_profile.py` PASS recorded above. The predicted "new
  engine code + rebuild" was authored: a default-off `rrea.transport_photon_beam_*` pencil-beam
  injector (`RreaParticleInteraction.{H,cpp}`, `RreaWarpXCoupling.cpp`) feeding the shared
  photon-transport loop, plus an embedded VisMF/FabOnDisk parser in the validator (the openPMD
  route was ruled out — `WarpX_OPENPMD=OFF` in this build). λ_fit tracks the runtime MFP table to
  <1 % at 20 keV and 100 keV, and the `ds`-period comb amplitude (0.0066) confirms smooth sub-step
  placement.
- **2-rank MPI collectivity/decorrelation (FIX-1 collective, FIX-2 key, FIX-4A
  `photons.Redistribute`):** the only built exe is NOMPI. MS-MPI `mpiexec` is installed
  and the density-check driver + ledger/maxwell validators already accept
  `--launcher mpiexec --ranks 2`, so once an MPI-compiled WarpX exists this is:
  `python scripts/run_rrea_constant_field_density_check.py --warpx-exe <MPI_EXE>
  --launcher mpiexec --ranks 2 --manifest <v4 manifest> …` — assert clean completion +
  closed ledger; add the temporary duplicate-RNG-key assert from plan §2 for FIX-2.
- **FIX-4B:** assessed and not planned — sub-percent effect already captured across
  steps; revisit only if `c·dt` approaches the photon MFP (see its section).
