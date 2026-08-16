# Low-energy plasma closure — status tracker + remaining plan

**2026-08-16.** Tracks the implementation of
`LOW_ENERGY_PLASMA_CLOSURE_REVIEW_AND_IMPLEMENTATION_GUIDE.md` (kept
untouched as the review record) and REPLACES its §20–§25 campaign
prescription with a de-bloated staged version: the original full matrix
(C0–C6 × dt ladder × seed ladder × macroparticle ladder × solver matrix) is
a months-scale program to answer one decision, and most of its cells buy
plots, not decisions.

Everything below is on branch `worktree-LOW_ENERGY_PLASMA_CLOSURE`
(commits `96b9717` → `a9db28d` → `fabac1a`, based on `9f4bfd9`), unmerged.
Working state and traps: `FLUID_CLOSURE_PLAN.md` (Phase 5 section).

## DONE — by the guide's own issue breakdown (§25)

| Guide item | Status | Where |
|---|---|---|
| Issue 1 — correct the 2024 source + arithmetic (Phase 0, §9) | **DONE** | `96b9717`: the paper is de Urquijo et al. (publisher-verified), NOT "Dujko"; measured FLUX w reaches 3 Td; "9x attachment" → 2.64x frequency; Line G re-gated on the 10 Td flux row; tests 18→21 incl. a doc gate against the old attribution |
| Issue 2 — authenticated closure bundle + loader (§8, §16, §17) | **DONE** | `a9db28d`: `rrea_fluid_closure/dry_air_de_urquijo_2024_v1/` (manifest sha `b8e5ccb5…93c368`), byte-deterministic generator with `--check`, C++ loader re-derives every row's physics chain, 5 tamper rejections smoke-pinned |
| Issue 3 — passive E/N diagnostics (Phase 1, §10) | **DONE** | `fabac1a`: always-on `en_td_accel_*` reduced-CSV columns (3 weightings, 3/30 Td occupation), `closure_*` columns on table runs; reduced schema v4. Real-path measurement: accel region 10.6–17.94 Td, 0% outside the table at 0.25 µs |
| Issue 4 — field-dependent mobility in the Picard loop (Phase 2, §11–§12) | **DONE** | `fabac1a`: `en_table_flux_v1`, cell-|E| evaluation re-run after EVERY Picard solve, same value feeds flux and face sigma (current identity preserved), v1 cell-centered/face-averaged centering |
| Issue 5 — field-dependent attachment (Phase 3, §13.1–13.4) | **DONE** (code) | `fabac1a`: `en_table_attachment_v1`, beginning-of-step centering, `expm1`, density-pointer cache bypassed by binding contract |
| §15 parser/config/provenance/checkpoint | **DONE** | driver args + digest fail-fast, campaign contract keys both sides, closure identity in `CanonicalPhysicsConfiguration` only when selected (constant-model checkpoint bytes unchanged; table runs epoch-break by design) |
| §11.5 fail-closed struct defaults | **DONE** | NaN scientific defaults, validated per selected model (retires the stale 0.05/0 pair) |
| §19 native test spec | **DONE** (all static items) | 20/20 smokes: loader/policy/tamper, |E| composition, density invariance, expm1 precision at νΔt=1e-12, cache bypass, flat-table ≡ constants to 1e-9 through full advances, varying-table convergence, above-range abort, hold counting, binding failures |
| §10.5/§11.12 "fixed path bitwise identical" | **DONE, stronger than asked** | same-flags base-vs-head twin engine builds: 113/113 shared reduced-CSV columns byte-identical over a real 0.25 µs production capture |

Also done, same pass: repo-wide attribution fixes (checker, driver comment,
scan scripts, `FLUID_CLOSURE_PLAN.md`, explainer .tex), realized range
policy made explicit model identity (`hold_below_3td` in the model id —
measured: ~780k quiet/taper cells per level sit below 3 Td, so a strict
below-range abort could never run this geometry).

## NOT DONE — and why

| Guide item | Status | Reason |
|---|---|---|
| Issue 6 — collapse validation campaign (§20–§21, Milestone D) | **NOT RUN** | Simulation campaign, days–weeks of compute. De-bloated staged plan below replaces the full matrix. |
| Issue 7 — chemistry timescale report | **NOT DONE** | Optional; fold the tau_rec/tau_det/R_D numbers into the Stage-1 analysis instead of a separate deliverable. |
| §13.5–13.6 predictor-corrector / outer chemistry-field iteration | **NOT STARTED — gated** | Guide's own condition: only if the dt ladder shows a material attachment-ordering lag. |
| §12.3 face-centered coefficient v2 | **NOT STARTED — gated** | Separate A/B after the table itself is judged; never simultaneous with the closure change. |
| §14 extensions (exact recombination, detachment, diffusion, ion chemistry, T/humidity) | **NOT STARTED — gated** | Each behind its measured-timescale/flux-ratio gate; never bundled. |
| C4/C5 uncertainty-envelope bundles | **NOT BUILT** | Build only if Stage 1 shows an effect comparable to coefficient uncertainty (Stage 2). |
| OLIVIA sbatch env passthrough for the two closure flags | **NOT DONE** | Needed only when the campaign moves to OLIVIA; local runs take the flags today. |
| de Urquijo PDF into `docs/papers/` | **NOT DONE** | Needs the paper file; transcription + DOI are committed meanwhile. |
| Merge to `main` | **PENDING (user)** | Fast-forward `worktree-LOW_ENERGY_PLASMA_CLOSURE`; production defaults unchanged. Reduced CSV is schema v4 (dedaf65-style break): never rebuild the engine under the live Phase-4 baseline. |

## The remaining campaign, de-bloated (supersedes guide §20–§25)

The question: **does the E/N dependence materially change the
self-quenching result, and does `en_table` become the production closure?**

### Stage 1 — the decisive pair

- **C0 = the in-flight Phase-4 constant-model baseline** (1e12 seed, 12
  local ranks). Don't rebuild the engine under it; the merged engine's
  constant path is byte-identical, so post-merge rebuilds don't fork C0.
- **C3 = the same capture with both table models** bound to the committed
  bundle, same seed/ranks/flags, fresh output root (comparators read
  columns by name, so v3-vs-v4 CSVs align).
- **Length**: baseline's MEASURED turnover + one rebound (~25 µs at current
  estimates; don't hardcode). Sizing: local ≈ 0.32 µs/h saturated → ~3
  days; OLIVIA 32 ranks ≈ 0.55 µs/h → ~3 backfilled 12-h legs.
- **Compare at landmarks, never one clock time**: field-turnover time,
  minimum channel field, peak/integrated sigma + species shares,
  integrated multiplication, and the held-below-3-Td occupancy trajectory.
- **Predeclared decision rule**: every landmark delta inside the stochastic
  floor (from Phase-4 seed history) + dt sensitivity → constants suffice,
  table stays diagnostic, record and STOP. Otherwise Stage 2.

### Stage 2 — only if C3 moves a landmark materially

1. One dt rung: rerun the growth→first-e-fold SEGMENT at 1.25 ns for both
   branches (0.625 ns only on non-convergence).
2. One seed replicate of the branch that changed the conclusion.
3. C4/C5 envelope pair only if the effect ≈ coefficient uncertainty.

### Dropped from the original matrix, with reasons

- **C1/C2 isolation runs** — attribution comes free from C3's recorded
  realized-coefficient ranges; two multi-day runs buy a plot, not a
  decision.
- **C6 raw-vs-fitted** — no fitted v2 exists; build one only if raw-node
  scatter demonstrably injects roughness (visible in the E/N percentile
  columns). YAGNI.
- **Full macroparticle ladder** — 1M roulette target IS the production
  operating point; one 500k-vs-1M spot check only if the claim becomes
  quantitative (timing/depth) rather than existence.
- **Solver robustness matrix** — subsumed by the shipped Phase-4 MLMG
  recipe (bottom 200, rtol 1e-9/atol 1e-11/MG 1000, bicgcg fallback);
  `rrea.poisson_*` is technical-by-prefix and retunable mid-run.

### Interpretation rules that survive the trim

- Landmarks, never a fixed endpoint (it compares phases, not amplitudes).
- Never multiply separate mobility/attachment factor maxima — correlated
  through E/N, partially cancelling.
- Predeclare thresholds before looking at the preferred branch.
- Green tests prove implementation contracts, not atmospheric truth; every
  quench-timing claim stays conditional on the quasi-electrostatic field
  approximation until an EM benchmark exists.
