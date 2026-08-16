# QE field-collapse / Maxwell remediation — progress tracker

Tracks implementation of `QE_FIELD_COLLAPSE_PROBLEM_AND_MAXWELL_REMEDIATION_GUIDE_REVIEWED.md`
(same folder). Like the guide, this is a working note and stays OUT of the
tracked repository (AGENTS.md forbids retained migration plans). Update the
ledger and log whenever a change set advances.

**Standing rule (user 2026-08-16):** the guide is not scripture — when a
step is bloated, overcomplicated, or over-engineered, SIMPLIFY THE PLAN and
record the change under "Plan deviations" below.

**Status 2026-08-16:** change sets 1–2 shipped; merged evidence step 3/4 is
half-banked (all §22 staggering facts verified in both sources; wired
assertions and gather evidence remain). ~2 of 11 effective milestones.

**Where:** worktree `.claude/worktrees/QE_FIELD_COLLAPSE_PROBLEM_AND_MAXWELL_REMEDIATION`,
branch `claude/qe-field-collapse-maxwell-remediation`, base `9f4bfd9`.
Commits: `de2d6bf` (CS1), `27feef7` (CS2), `7dcde3d` (double-check fixes),
plus the metric-pruning commit. **NOT merged to main yet.**

---

## Plan deviations from the guide (user-approved 2026-08-16, all APPLIED)

1. **CS3+CS4 merged** into one evidence-gathering step (§80+§81): both only
   assert facts; neither may grow abstractions.
2. **§49 operator-interface class SKIPPED as designed**: when CS7/8 come,
   build only the minimal mapping the chosen coupling option needs — one
   primitive, not the full G/P/Q/diagnostics surface up front.
3. **Validation program re-sequenced**: Tests A–O are a completeness
   CEILING, not an entry bar. Shortest path to the decision-relevant
   result: light cone (A) → minimal source current (F) → bounded collapse
   canary (L); the canary's measured QE-vs-Maxwell difference decides how
   much of the remaining ladder is worth running at all.
4. **Scope metrics pruned 5 → 3** (legacy one-sided + fluid-current-RMS +
   domain). Evidence: on v14 the end-to-end/bbox sensitivities tracked the
   legacy metric (all deep OUTSIDE together, maxima 103/206/228, first
   outside samples within 0.5 µs) and they were never gated. The factor-2
   one-sidedness now lives in the legacy metric's definition label instead
   of two extra metrics. Revisit only if a capture ever sits NEAR threshold
   where ×2 flips the status.

## Change-set ledger

| # | Guide § | Change set | Status |
|---|---------|------------|--------|
| 1 | §78 | Analysis containment: qe_validity_v2, fail-closed radio gate, watermark + sidecar; metrics pruned to 3 (deviation 4) | **DONE** (`de2d6bf`, `7dcde3d`, pruning commit) |
| 2 | §79 | Field-model identity, physics_config **v1→v2 epoch break**, QE default, Maxwell name reserved+rejected | **DONE** (`27feef7`) |
| 3/4 | §80+§81 (merged, deviation 1) | Layout + gather evidence step | **HALF-BANKED**: §22 staggering table fully verified in both sources 2026-08-16 (see below). Remaining: assertions wired into source-prep/tests, gather-path evidence. **Next actionable.** |
| 5 | §82 | Vacuum RZ Yee + Silver–Mueller (= Test A + boundary basics) | blocked on 3/4; needs OLIVIA builds |
| 6 | §83 | Kinetic/source-current strategy (Part VI blocker; = Test F) | blocked on strategy decision (§135 Q1) |
| 7 | §84 | Minimal compatible fluid mapping (deviation 2 applies) | blocked on 3/4 evidence |
| 8 | §85 | Material solver selection | blocked on 7 |
| 9 | §86 | Initial constraint + startup | blocked on 5/6 |
| 10 | §87 | Real-path QE bridge | blocked on 5–8 |
| 11 | §88 | Bounded collapse canary (= Test L, the DECISION point per deviation 3) | blocked on 10 |
| 12 | §89 | Ladders + promotion — scope decided by the canary result | contingent |

Checklists: §17 containment 13/13; §125 complete; §127–132 not started.

## Verified pinned facts (merged step 3/4, banked 2026-08-16)

Verified directly in WSL `~/rrea_src/WarpX-26.06` (pinned 26.06 source) and
the repo's native sources:

- RZ Yee exists (`EvolveE.cpp`); macroscopic E-push aborts in RZ
  (`MacroscopicEvolveE.cpp:53`); FDTD PML aborts in RZ (`EvolveEPML.cpp:58`);
  Silver–Mueller RZ implementation present.
- §22 staggering table EXACT (`Source/WarpX.cpp` ~2409–2417, RZ branch):
  `Er,Jr=(0,1)`, `Etheta,Jtheta=(1,1)`, `Ez,Jz=(1,0)`, `rho=(1,1)`.
  PSATD RZ branch forces everything cell-centered (confirms §43).
- Fluid layouts (`RreaAmrexAdvance.cpp:68`, `ConductivityPoissonSolver.cpp`):
  faces built by `surroundingNodes(dir)` → radial face `(1,0)`, axial face
  `(0,1)`, cell charge `(0,0)`.
- Therefore §22's central consequence is PROVEN: fluid radial flux sits at
  Jz's staggering, axial at Jr's, fluid charge does not match nodal rho —
  the material coupling is not a trivial copy and not automatically local.

## Operational consequences of CS1+CS2

- Radio figure scripts FAIL CLOSED when the radio contract's metrics
  (fluid_current_rms + domain) are outside ordering / unavailable / sparse
  over the analyzed window. `--allow-outside-qe-scope` emits a watermarked
  artifact + `*_field_model_scope.json`; `--qe-window-us` narrows the
  window. **Every collapse-phase figure now needs the override — expected.**
- Video strip carries a report-only "QE MODEL-SCOPE OUTPUT" label (label,
  not gate: a gate would be an always-on override in the render sbatch).
- `rrea.field_model` is canonical identity; format is
  `rrea_physics_configuration_v2` → **every pre-v2 checkpoint is
  unrestartable** (v14 was already epoch-broken by Phase 3). Only
  `quasi_electrostatic_conductivity_poisson` accepted anywhere; C&D
  contract binds the key.
- Measured on v14: even the earliest window is domain-MARGINAL (ambient
  tau_M ~40–400 µs vs the 10 km mesh's 40.7 µs light-crossing) — no v14
  radio window passes unwatermarked. Honest physics, not a gate bug.

## Verification evidence (2026-08-16)

Windows suites 457+23 passed; WSL 429 passed, zero skips; `git diff --check`
clean; architecture-guide tex compiles; modified C++ TU compiles against the
pinned prepared tree (tree restored byte-identical afterwards); end-to-end
on the pulled v14 capture: fail-closed, override (PNG watermark + CSV
comment + sidecar), readable uncoverable-window failure, pruned three-metric
report.

## Outstanding debt

- [ ] Byte gate not run for CS2's C++ (`scripts/rrea_local_byte_gate.py`
      needs before/after overlay builds + a short capture). Provenance-only
      by construction, but run it or a short smoke capture at the next
      OLIVIA build before any production leg on this branch.
- [ ] §8 item 0 face/operator stiffness diagnostic (engine reduced column) —
      fold into the remaining 3/4 work.
- [ ] Merge decision: branch → main (user call).
- [ ] When implementation is "real" (guide §104): move durable facts into
      canonical docs; archive the guide + this tracker outside the tree.

## Log

- 2026-08-16 — CS1+CS2 implemented; adversarial double-check fixed three
  CS1 defects (uncoverable-window traceback → readable fail-closed; domain
  min_sample_count 100 → 20, killing a false-override trap on early
  windows; video-strip scope label). Tracker created.
- 2026-08-16 (later) — user ordered the four plan deviations; all applied:
  metrics pruned 5→3 in code (one-sided caveat kept as a label), CS3+CS4
  merged and its staggering-fact half banked by direct source verification,
  §49 skip and Tests-A/F/L sequencing recorded as binding plan.
