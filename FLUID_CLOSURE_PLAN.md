# Fluid-closure re-anchor — working plan

Live working file for in-flight work, not a permanent doc. **Delete it when the
re-anchor lands**; git history is the archive (`docs/README.md`).

## Why

**Historical — the defect this plan existed to fix. Phase 3 shipped the fix on
2026-08-14; `config/rrea_defaults.json` now carries `attachment_nu3_stp_s =
1.5e7` and `electron_reduced_mobility_stp_m2_per_vs = 0.076`.**

The file used to ship `attachment_nu3_stp_s = 1.0e8` and
`electron_reduced_mobility_stp_m2_per_vs = 0.05`. Both were anchored at the
wrong reduced field for this run, which operates at **E/N = 17.9 Td at 12.2 km
falling to ~3 Td** in the screened core. Conductivity feeds the field operator
directly and the fluid term carries ~89% of the radio current moment at its
peak, so the error propagated to the headline result.

The missing E/N *dependence* is the smaller problem (~1.8x of spread). The
misplaced *anchors* are the larger one (~5-9x, one-signed).

## Provenance rule (binding)

Two classes of number, not equal in status:

- **REFERENCE** — published, cited, taken as true. Chanin/Phelps/Biondi
  (Phys. Rev. 128, 219), de Urquijo et al. (J. Phys. D 57, 125205 — this was
  misattributed to "Dujko et al." until the 2026-08-16 external review; DOI
  10.1088/1361-6463/ad164a, verified against the publisher), Dwyer & Cummer
  (JGR 118, 3769), Morrow & Lowke, Liu & Pasko, Lehtinen.
- **DERIVED** — our arithmetic on top of them. **Re-derive before quoting
  forward.** If one is wrong it must not survive.

`scripts/verify_fluid_closure_anchors.py` enforces the split in its own output
and reads the shipped constants from the single source rather than transcribing
them (`scripts/test_fluid_closure_anchors.py` forbids a transcribed copy).

## Status

| Phase | What | State |
|---|---|---|
| 0 | Dwyer & Cummer cross-check | **DONE** — Sec 5.1 para 23 gives tau ~ 1 us vs our 166 ns |
| 1 | Independent swarm verification, committed as a check | **DONE** — see below |
| 1b | The mu_e anchor | **DONE** — anchor 49-103 Td across 3 datasets; mu_e(17.9 Td) ~1.5x shipped |
| 2 | Decision gate | **CLOSED — confirmed, do not resume v14** |
| 3 | Tier 0 re-anchor | **DONE 2026-08-14** — nu3 1.5e7, mu_e 0.076 shipped |
| 4 | Sensitivity scan, redesigned | **BASELINE STOPPED at 7.375 µs (2026-08-15 evening, deliberate)** — solver retune + tooling fixes from the 6-agent review, then restart from chk002880; ~20 days total |
| 5 | Tier 2 / Tier 3 | Deferred |

### Phase 1 outcome

- **Line A (independent of Morrow & Lowke): CONFIRMED.** Shipped `nu3` implies
  k3 = 3.14e-30 cm^6/s; CPB measured *thermal* k3 (300 K) = 2.8e-30. Ratio 1.12x
  — the shipped constant is the zero-field value.
- **Line C(i), drift-velocity-FREE: CONFIRMED.** A constant `nu3` would require
  w = 1.34e5 m/s at 10 Td rising to 3.9e5 at 30 Td, all above w(air, 100 Td)
  — now **measured** at 1.15e5 by Phase 1b, which makes this *stronger* than
  the 1.2e5 originally assumed. Impossible under monotonicity, without any
  precise w.
- **Line C(ii), magnitude:** code too high by **5.8-10.0x** at 10-18 Td across
  w-exponent 0.70-0.90 (was 5.6-9.6x on the assumed w; revised by Phase 1b's
  measured anchor). Direction invariant.
- **Line E: `nu2 = 0` CONFIRMED defensible.** Two-body takeover is 35-40 Td;
  peak operating point is 17.9 Td.
- **Correction — do not cite CPB for the factor.** CPB show k3 *rises* 1.79x to
  a peak at 0.09 eV then "decreases slowly". The magnitude comes from de
  Urquijo's eta/N^2 times rising w. Most of the drop from thermal is *below*
  3 Td.

Converged target: **nu3(STP) ~ 1.0-1.8e7 /s**, with D&C's central 1.89e7
alongside (D&C is NOT independent — it takes tau from Morrow & Lowke).

## Phase 1b outcome — the mu_e anchor

Source obtained: **Korolov, Vass & Donko, J. Phys. D 49, 415203 (2016),
Table A1** — measured bulk electron drift velocity in synthetic (dry) air at
293 K by scanning drift tube, 36-1889 Td. A measurement, not a fit, and no
Morrow & Lowke lineage, so it breaks the circle. Open access via the Hungarian
Academy repository. Committed as `KOROLOV_W_SYNTHETIC_AIR_293K`.

Then Roznerski & Leja 1984 and Dutton 1975 arrived, and **the single-dataset
read was too confident — Korolov is the outlier.** Both later papers are in
`docs/papers/`.

- **Line F anchor, three datasets: 49 Td (Korolov, BULK) / 98 Td (R&L, TOF) /
  103 Td (Dutton T1.31).** A factor-2 spread. Korolov alone appeared to
  corroborate the old ~53 Td claim to 1.08x; that agreement was an artefact of
  having one dataset. **Do not quote 49 Td on its own.**
- **The spread is structured, and it looks like bulk-vs-flux.** All three agree
  within a few % *above* ~125 Td and diverge *below* it — R&L and Dutton run
  19-32% above Korolov at 50-75 Td, exactly where three-body attachment is
  strong. Korolov explicitly measures **bulk** W; the older sets do not state a
  type. Conductivity needs the **flux** velocity, so the higher sets may well be
  the right ones. **Unresolved — Phase 3 should decide this deliberately, not by
  picking whichever dataset is at hand.**
- **What is robust across all three:** every dataset puts the anchor at
  >2x the operating point, and every one makes `mu_e` too *low* at 3-18 Td.
- **Direction confirmed without extrapolating.** mu rises as E/N falls: at the
  lowest *measured* point (36 Td) mu is already 1.12x the shipped value, and
  the operating band is lower still. So `mu_e` is too LOW here — the same
  direction as the `nu3` error, both pushing sigma_e down.
- **The unsourced input is retired.** `W_AIR_AT_100TD_M_S` is now measured:
  **1.15e5 m/s**, interpolated between the 94.89 and 107.6 Td measured points
  (the old assumed 1.2e5 was 4% high, so Line C(i) got slightly *stronger*).
  `W_SUBLINEAR_EXPONENT` is now the measured log-log slope, **p = 0.77** over
  36-143 Td, against the old assumed 0.83. Line C(ii) reads 5.8-10.0x.
- `test_fluid_closure_anchors.py` grew 7 -> 12 tests.

### The corrected value at the operating point

Only Dutton reaches into 3-18 Td. Both of its air columns land close together:

| Source | mu at 17.9 Td | vs shipped |
|---|---|---|
| Dutton Table 1.31 `W` | 0.0743 | **1.49x** |
| Dutton Table 1.32 `W_M` | 0.0780 | **1.56x** |

**Working number: ~1.5x**, i.e. `mu_e` ≈ 0.074-0.078. This supersedes the
1.31-1.45x extrapolated from Korolov alone.

### What is still not clean — read before Phase 3

There is **still no clean measured time-of-flight W for dry air at 10-18 Td**:

- Dutton Table 1.31's rows across 10-25 Td are all flagged `(1)` =
  **Heylen 1962 theory**; its first *experimental* air point is 26.42 Td.
- Dutton Table 1.32's `W_M` *is* experimental (Townsend 1913, Huxley 1949) but
  is a **magnetic-deflection** velocity, not a TOF W.
- **Roznerski & Leja does not close this.** Its abstract advertises a wide
  range, but **Table 1 starts at 50 Td**; air below 27.5 Td appears only as
  plotted points in its figure 3, so it cannot be transcribed. Checked and
  ruled out: Hegerberg & Reid (Aust. J. Phys. 33, 227, 1980) stops at 1 Td.

The checker carries the per-row `T`/`E` provenance flags so a theoretical curve
can never be quoted as a measurement in the band the re-anchor depends on.

Note the asymmetry with `nu3`: the attachment correction is a 5.8-10.0x effect
and is settled; this mobility correction is ~1.5x. **Phase 3 can re-anchor
`nu3` alone** and treat `mu_e` as a second-order follow-up.

## Phase 2 — decision gate

- **Confirmed** (expected): do not resume v14; go to Phase 3.
- **Refuted**: resume v14 from its checkpoint — it is intact at t ~ 172.5 us of
  200, and nothing was destroyed.
- **Mixed**: report the band, resume v14, fold the uncertainty into Phase 4.

**RESUMING v14 IS NO LONGER POSSIBLE without reverting Phase 3.** Both
re-anchored constants sit in the engine's canonical physics configuration, so
v14's checkpoint epoch is broken by design — that fail-closed behaviour is the
point, not a bug. Its inputs and sbatch are still byte-identical (sbatch
`52458d0b…`), so reverting the two values in `config/rrea_defaults.json` would
restore the option; nothing was destroyed.

## Phase 3 — Tier 0 re-anchor — DONE 2026-08-14

Shipped, two numbers in `config/rrea_defaults.json`, no C++:

| Key | Was | Now | Derived target |
|---|---|---|---|
| `attachment_nu3_stp_s` | 1.0e8 | **1.5e7** | 1.46-1.65e7 |
| `electron_reduced_mobility_stp_m2_per_vs` | 0.05 | **0.076** | 0.0743-0.0780 |

Both derived at the 10-18 Td operating band from de Urquijo `eta/N^2` times
Dutton `w`, and both land inside their bands. D&C independently imply 1.89e7,
**1.26x** the shipped `nu3` — corroboration from outside the de Urquijo
lineage. **Post-correction reading (2026-08-16): in measured FLUX terms the
shipped pair equals the de Urquijo 10 Td dry-air row; the same paper's flux
drift velocities reach 3 Td, so the "no measured w below 36 Td" premise was
wrong, and the checker's gate now pins the pair to that row.**

- Citation block in `scripts/run_rrea_profiled_video_capture.py` rewritten: it
  now records what was wrong, the new derivation, the papers, and the fact that
  these stay field-INDEPENDENT.
- `cluster/olivia/submit_rrea_cd_campaign.py` carries an **independent restatement**
  of the same pair, and its planner test caught the drift the moment the config
  moved. Updated deliberately, on both sides. Do not "fix" that duplication by
  sourcing both from the config — the test would then pass by construction.
- **Verified, not assumed:** both keys really are in
  `CanonicalPhysicsConfiguration()`, so the checkpoint epoch breaks by design and
  a re-anchored run cannot silently continue from v14.
- `verify_fluid_closure_anchors.py` was **inverted into a regression test**. It no
  longer exits 0 because the bug is present; it exits 0 because the shipped
  constants sit inside the re-derived target bands (new Line G + `GATE`). Lines
  A/C/F now evaluate the *superseded* anchors, so the refutation stays a permanent
  statement of physics instead of quietly going vacuous. Tests 16 → 18.
- Suite: 404 passed on Windows and under WSL.

### Still owed on this phase

- The C++ struct defaults in `native_amrex_rrea/include/rrea/LowEnergyFluidState.H`
  still read `0.05` / `0.0`. Harmless in production — the driver always passes both
  explicitly — but it is a stale second opinion. Left alone deliberately: Phase 3 is
  scoped "no C++", and touching it forces a rebuild and a byte gate.
- Expect the ion/electron split to move: as coded, sigma at the |M| peak was 35%
  electronic / 65% ionic, an artifact of over-fast attachment. Correcting it should
  restore electrons to ~83% and roughly triple total sigma at the peak.
  **That estimate is DERIVED — verify it against the new run, do not assume it.**

## Phase 4 — sensitivity scan, redesigned

The `nu3/mu_e` scan named in the architecture guide (Sec 12) is
**under-specified**: those two knobs govern only the electron channel. Needs a
`nu3`-corrected baseline **plus an ion-mobility point**.

- Knobs are already wired, zero code: `PROFILED_ELECTRON_K0`,
  `PROFILED_ATTACHMENT_NU3`, `PROFILED_POS_ION_K0`, `PROFILED_NEG_ION_K0` in the
  capture sbatch.
- Shipped shape (supersedes the original "~5 points x 20 us, ~5,800 core-h at
  32 ranks" sketch): baseline to 76 µs + 4 points x 20 µs at 12 local ranks.
  Not 10 µs: the first collapse has a rebound, so a 10 µs window measures the
  transient's phase rather than the screening amplitude. (Known weakness from
  the 2026-08-15 review, not yet acted on: 20 µs is asserted, not derived —
  the baseline will measure the actual turnover time first, use it; and 76 µs
  is v14's peak under the OLD constants, so the peak may move.)
- Comparator: model on `scripts/compare_rrea_cutoff_ab.py`, but **drop its
  roulette-match precondition** — differing roulette is the expected physical
  consequence of changing sigma here, not a voider.

### THE BLOCKER FOUND 2026-08-15: the re-anchor makes the field solve stiff

**Corrected 2026-08-15 evening by a six-agent verification pass; the first
version of this section over-claimed from its own evidence.**

The quench is real, and its magnitudes are now measured honestly:

- The re-anchor multiplies sigma_e by **(0.076/0.05) x (1.0e8/1.5e7) ~ 10.1x**;
  at the old 35/65 electron/ion split that is **~4.2x total sigma and an
  ~84.5% electron share** — the Phase 3 "~83%, roughly triple" prediction is
  internally consistent. Live run: sigma is **99.5% electronic** at 7 µs.
- **The "core to ~1e-12 of ambient" claim was a misread column.**
  `field_fraction_min_0_400m` actually spanned the WHOLE domain (the driver
  sets `acceleration_z_max_m=7000`), so its min sat in the radial taper's
  built-in nulls — at ~1e-14–1e-12 from the very first output row, and
  *rising*. **Fixed in this commit**: the columns are now
  `field_fraction_*_accel_region`, restricted to the profile-active band
  inside the taper core, so post-fix legs report real core statistics
  (pre-fix CSVs keep the old names, and their min/p10/below-half stay
  geometry floors). The real screening series (ne-weighted |Ez|/E0,
  r<42 m) peaks at 0.98 at t=4 µs then collapses: **0.37 of ambient at
  7.25 µs, e-fold ~1.8 µs** — deep and accelerating, not 1e-12.
- **"max_sigma grew 34.7x" is within-run growth** (39x by 7.25 µs, still
  rising), not the re-anchor multiplier; the constants can only deliver ~10x.
  min tau_m fell to ~97 ns.

That stiffening kills the solve: **MLMG aborts** (`MLMG failed`, exit 6, all
ranks) at **t ≈ 8.5 µs**; v14 on the OLD constants (10x less electron sigma)
ran to 172.5 µs untroubled. WHY it dies is now understood at the scheme level,
and it is **not primarily a tolerance question**:

- The operator's face coefficient is `1 + dt/tau_m`; the quench builds an
  orders-of-magnitude coefficient jump at the screening front.
- `ConductivityPoissonSolver.H:31-40` documents this exact failure class: the
  manually r-weighted RZ operator's **rediscretized coarse hierarchy amplifies**
  (measured x1.07–1.56 per V-cycle); the known mitigation
  (`setMaxCoarseningLevel(0)`) is applied only for periodic domains.
- Production shipped **`poisson_max_bottom_iterations: 20`** vs AMReX's
  default 200 (fixed to 200 in all three carriers the same evening; the 20
  entered the 2026-07-26 config centralization with no recorded reason), and
  AMReX **silently zeroes a failed bottom solve** and smooths on — a starved
  bottom solve on a stiff operator stalls every V-cycle, and 1000 iterations
  later the abort message is exactly ours.
- The real convergence target is `max(atol, rtol * max(|rhs|, |res0|))` (plus a
  hidden rtol clamp at 1e-16). Which term binds is a runtime number the solver
  logs every step (`rhs_norm_inf`, `initial_residual_norm_inf`) — read it, do
  not guess. The earlier "screened core has a small RHS so atol binds" was a
  mechanism error: the RHS is charge, not field, and the norm is global.

**Next-restart recipe, in order:** (0) rebuild first (the accel_region
column fix, dedaf65, is source-only until then), and archive the stopped
baseline's `rrea_reduced.csv` before restarting — the header changed, the
schema-2 gate refuses appending to the pre-fix header, and the pre-restart
rows keep the old column names; (1) bottom cap 200, now the shipped
default; (2) `bottom_solver=bicgcg` (AMReX's built-in fallback pair) if the
bottom solve still fails, with `rrea.poisson_verbose=2` / `bottom_verbose=2`
to see stall-vs-divergence; (3) only then tolerances, in the direction the
logged norms dictate. The wall MOVES (the contrast keeps growing with ion
accrual), so threshold-shaving is a serial-failure strategy; the
mechanism-level levers are one-shot.

**Retuning does not cost the run.** The driver's restart contract now treats
the ENTIRE `rrea.poisson_*` family as technical by PREFIX (user rule:
technical unless it is a physical parameter), so any solver knob — tolerances,
budgets, bottom solver, verbosity — can change on
`--restart-checkpoint auto --overwrite-output`. Enumerating keys is how
`poisson_absolute_tolerance` shipped plumbed-but-still-pinned for half a day.
**Accepted trade, recorded here (user: "keep in mind"):** such a change is
recorded only in argv/command_attempts provenance, not as an epoch deviation —
a mixed-accuracy run (this baseline: engine defaults to ~7 µs on 08-14 legs,
eased after) carries no marker in its own CSV.

Left alone deliberately: `static_absolute_tolerance` carries an explicit
`// never raise this` in `ConductivityPoissonSolver.H`, and the `static_*` pair
only applies to `dt == 0` init solves, not the failing time loop.

### Running state (2026-08-15, post-review)

Tooling shipped and then HARDENED after the six-agent review found the
unattended chain could deliver a false sensitivity table:

- `scripts/run_rrea_fluid_closure_scan.py` — the 4 points, one knob each,
  values from published endpoints. Now passes every point the solver settings
  the baseline survived on (defaults rtol 1e-9 / atol 1e-11 / MG 1000 /
  bottom 200 — the ENGINE defaults abort at 8.5 µs), its OWN
  `--checkpoint-prefix` (shared-prefix keep-2 rotation was silently deleting
  scan checkpoints against the baseline's), `--overwrite-output`, interval
  120, and exits nonzero when points fail.
- `scripts/compare_rrea_fluid_closure_scan.py` — `split` and `scan`, no
  roulette precondition. `scan` now truncates the baseline to the points'
  time window and suppresses ratios from incomplete points: fragment extremes
  read as "this knob does nothing", which was the false-table mechanism.
- `scripts/watch_rrea_population_plateau.py` — now survives torn CSV rows and
  rotation races, and exits 2 if the CSV stalls >2 h (a dead run must not be
  waited on for weeks).
- `scripts/run_rrea_fluid_closure_phase4.sh` — the chainer. Now honors the
  watcher's exit code (a crashed watcher no longer kills the baseline and
  launches the scan), scopes its kills to `phase4_baseline`, and guards the
  empty-glob compare. Paths from `RREA_RUN_ROOT` / `RREA_WARPX_EXE` /
  `TARGET_US` / `RREA_RANKS`. A chainer, never a physics step.

**Sizing:** local saturated rate ~0.32 µs/h at 12 ranks → baseline 76 µs
~9.9 days (plus the faster growth phase), each 20 µs point ~2.6 days, **~20
days total** (user accepted the scale 2026-08-15). Levers if too long: lower
the 76 µs target, shorten the points (weakens the rebound argument), drop one
`nu3` bracket point — or move the 4 points to OLIVIA in parallel (needs
poisson pass-throughs added to the frozen sbatch's env first; only
`--poisson-max-bottom-iterations` exists there today).

**The split question is not answerable early.** Measured 99.5% electronic at
7 µs, but sigma was still rising, so that is not the |M| peak. Ions are the
cumulative ionization budget and keep growing for tens of microseconds after
the electrons settle — the checker flags this rather than reporting a
refutation of the ~83% prediction.

### What Phase 4 still owes

**Two standing rules from the 2026-08-16 merges (closure + QE remediation),
binding until the baseline leg completes:**

- **NO ENGINE REBUILD.** Merged main stamps `rrea.field_model` into the
  canonical identity with a physics_config **v2** bump, so a binary built from
  it orphans every existing checkpoint — the live baseline's included, with no
  epoch escape. An MLMG remedy needing C++ before the leg ends would force
  choosing between the fix and the checkpoints; prefer deck-level levers.
- **Collapse-window radio artifacts are gated by design.** The QE scope gate
  fails closed on the collapse phase (verified live: `MARGINAL_QE_ORDERING /
  OUTSIDE_QE_ORDERING` at t≈9 µs); previews there need
  `--allow-outside-qe-scope` and come out watermarked. That is the honest
  default, not a bug — collapse-phase timing was always model-conditioned.

0. **SEED NORMALIZATION RESET (2026-08-15 late).** Every earlier local baseline
   attempt ran `injected_real_electrons = 1e14` — the `capture_defaults`
   fallback, 100x the production profile's 1e12 that v14 actually ran —
   because the hand-built launch commands omitted the flag. Screening is
   nonlinear in the seed, so those legs lived on a different timeline: the
   "8.5 µs MLMG wall" was measured 100x heavy and sits nearer ~13 µs at 1e12.
   User decision: restart from scratch at 1e12 (done; the 1e14 attempt's
   command.json + reduced CSV are archived in
   `~/rrea_runs/phase4_1e14_attempt_archive/`). The scan runner now hardwires
   `--injected-real-electrons 1e12` so the points cannot drift again. Ratio
   observables from the 1e14 legs (fluid share ~96%, saturated rate) remain
   usable; absolute amplitudes and timings do not.
1. **Get past the stiff-wall zone (~13 µs at 1e12)** — the fresh baseline runs
   the full recipe: seed 1e12, bottom cap 200 (shipped default), rtol 1e-9 /
   atol 1e-11 / MG 1000. Everything below is blocked on the MLMG question.
2. **Baseline to 76 µs**, then `split` — the |M|-peak check of the Phase 3
   prediction that electrons return to ~83% of sigma.
3. **The 4 scan points**, 20 µs each, one knob apiece:
   `nu3_lo` 1.0e7, `nu3_hi` 1.89e7, `mu_e_hi` 0.086, `ion_mu_neg` 2.1e-4.
4. **Compare** with `compare_rrea_fluid_closure_scan.py scan`.

Review findings NOT yet acted on (decisions, not defects): no interaction
corner point (nu3_lo+mu_e_hi, worst case for the headline |M|); no
seed-replicate point to measure the roulette-noise floor the ratios must
beat; the ion point moves total sigma only ~2% post-re-anchor; the baseline
stops on a 76 µs clock rather than on measured sigma turnover; no off-machine
backup of the single-copy run data; the core's contribution to fluid jz is a
noise-floor-contaminated observable (the field_fraction columns themselves
are fixed in this commit — see the misread-column bullet above).

## Phase 5 — Tier 2 IMPLEMENTED as the en_table closure (2026-08-16)

- **Tier 2, true mu_e(E/N) and nu3(E/N): CODE SHIPPED, opt-in, unproven.**
  Implemented per the external review guide
  (`PLANS_TO_DO/LOW_ENERGY_PLASMA_CLOSURE_REVIEW_AND_IMPLEMENTATION_GUIDE.md`)
  as `en_table_flux_v1` / `en_table_attachment_v1` against the authenticated
  `rrea_fluid_closure/dry_air_de_urquijo_2024_v1` bundle.  The centering
  obstacle dissolved: coefficients are evaluated at CELL centers from the
  complete |E| = hypot(Er, Ez) the solver refreshes on every Picard solve,
  then face-averaged exactly like the constant path, so the current identity
  survives and the coefficient is inside the fixed point.  Attachment is
  beginning-of-step centered (the time-step ladder owns bounding that lag).
  Below 3 Td the model HOLDS the 3 Td node by declared policy (counted in
  `closure_held_below_cells`); above 30 Td it aborts.  **Production defaults
  are UNCHANGED** — adoption waits on the guide's Milestone-D campaign
  (C0-C6 matrix, dt/seed/macroparticle ladders, physical landmarks), and
  selecting a table model breaks the checkpoint epoch by design (closure
  model id + manifest digest join the canonical configuration).
- **Tier 3, ion-ion mutual neutralization.** `recombination_coefficient_m3_per_s`
  is implemented and checkpointed but **unreachable** from the sanctioned path.
  Fix with a driver flag + sbatch env, **never a deck edit**.  (The guide
  additionally wants the capped explicit pair update replaced by an
  exact/implicit one before any production enablement.)

## Traps

- `m_attach_factors` caches on the density MultiFab **pointer, not contents**.
  Safe only because the profile is static; the `en_table_attachment_v1` path
  therefore BYPASSES the cache by contract (binding-checked, smoke-pinned) —
  never route a field-dependent `nu` through it.
- A new driver argument key invalidates stored C&D campaign control contracts
  until `CD_CAMPAIGN_DRIVER_ARGUMENT_KEYS` is extended.
- Only **face** sigma enters the solve; cell sigma is diagnostic plus `tau_m`
  (the en_table path feeds the SAME evaluated cell mobility to both).
