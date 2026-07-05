# Electron/positron transport review and fixes (2026-07)

Full read-only review (2026-07-05) of the electron and positron transport **process
orchestration** — the layer the earlier physics reviews did not cover: stepping and
subcycling, channel competition and ordering, cutoff/threshold/demotion edges, secondary
spawning, RNG discipline, table-lookup edge behaviour, and energy/charge bookkeeping
conventions.  The physics *content* (cross sections, samplers, drag chains) was already
GEANT4/ESTAR-anchored by `docs/SCATTERING_REVIEW_2026_07.md` and
`docs/PHYSICS_UPGRADE_GS_POSITRON_BREMS_2026_07.md` and was re-verified, not re-derived.

Verdict: clean except one genuine control-flow bug (B1) and two bookkeeping
inconsistencies (B2, B3), all small-magnitude.  Nothing found affects avalanche
multiplication or N(>= 1 MeV) photon metrics.

Commits:

| Fix | Commit | Content |
|---|---|---|
| B1 + B1b | `fc59f56` | positron subcycle guard scope; 1/beta annihilation-MFP low-E extension |
| B2 + B3 | `0b3e80c` | sub-cutoff secondary bookkeeping convention; cutoff/threshold coherence warning |

## Findings and fixes

### B1 — positron subcycle guard skipped brems and in-flight annihilation (bug, fixed)

The `schema4_bhabha_secondary_threshold_guard` in the positron subcycle loop
(`RreaParticleInteraction.cpp`) used `continue`, which skipped not just the hard-Bhabha
channel but also the bremsstrahlung and in-flight annihilation blocks later in the same
subcycle body.  Positrons at or below threshold + cutoff (~101 keV with the production
100 keV / 1 keV settings) therefore felt only continuous drag until they fell below the
transport cutoff and annihilated **at rest**.  Quantified from the shipped tables
(integral of dE / (drag x lambda_ann), density-independent): the skipped band carries
**~0.27% in-flight annihilation probability per positron** — about 7% of a 1 MeV
positron's total in-flight annihilation, ~2% of a 10 MeV one.  No energy or charge was
lost (at-rest annihilation still occurred); the effect is a missing Doppler component
near the 511 keV line plus metre-scale annihilation position/timing shifts.

Fix: the guard (and the defensive inner sampled-secondary guard, dead in practice) now
scopes the hard-Bhabha block only.  RreaRng is stateless counter-based, keyed
(seed, particle, step, subcycle, channel), so the brems/annihilation draws newly consumed
in the low band do not shift any other channel's stream: electrons are bit-identical and
positrons are bit-identical until they enter the band.

Functional A/B (`tmp/ep_review_ab/run_positron_band_ab.py`): 20 000 positrons injected at
80 keV (entirely inside the band) in a near-zero field at STP;
pre-fix exe: **0** in-flight annihilations (all 20 000 at rest) and 0 band brems events;
post-fix exe: **46** in-flight (expected ~48 = 20 000 x 0.24%, Poisson sigma ~7) and
79 band brems events.  Bhabha count 0 in both, as required below threshold.

### B1b — annihilation MFP flat-clamped below the table's 10 keV front (fixed)

`positron_annihilation_mfp_air` starts at 10 keV while the transport cutoff is 1 keV, so
1–10 keV lookups clamped to lambda(10 keV), underestimating the rising low-energy cross
section.  `PositronAnnihilationMeanFreePath` now extends below the table front with the
sigma ~ 1/beta Heitler low-energy limit (lambda(E) = lambda(E_min) x beta(E)/beta(E_min);
exact Heitler deviates < 1% there).  Runtime-only — no table regen, no SHA repin;
bit-identical at and above the table front.

### B2 — sub-cutoff pair electrons missed the thermalization cascade (fixed)

Below-cutoff pair-production electrons joined the low-energy mesh with their kinetic
energy recorded only as a diagnostic, unlike the `subcutoff_secondary_yield` convention
(Compton/photoelectric recoils: primary carrier with diagnostic energy 0 + E/W_air
cascade pairs).  Now convention-consistent.  Missing yield was <= 29 carriers per very
rare event (needs a < 1 keV lepton from a >= 1.022 MeV photon).

### B3 — dead sub-cutoff Møller/Bhabha branches + config coherence (fixed)

The sub-cutoff hard-secondary branches are unreachable while the 100 keV hard-secondary
threshold exceeds the 1 keV transport cutoff (sampled secondaries are >= threshold).
They are now convention-correct anyway (cascade deposit) and commented as dead, and
`ReadParameters` warns once when `low_energy_cutoff_eV >= hard_moller_secondary_threshold_eV`
(empty demotion band — almost certainly a deck mistake).

## Verified clean (re-derived or checked, not just harness-trusted)

- In-flight annihilation lab-angle relation cos(theta1) = (eps(gamma+1) - 1)/(eps gamma
  beta) is exact (re-derived from 4-momentum conservation); Møller/Bhabha two-body lab
  cosines and the phi/phi+pi coplanarity are exact for both species (equal-mass
  kinematics makes the shared sampler exact for Bhabha).
- **No hard-Bhabha double count**: `positron_effective_drag_air` = unrestricted minus
  hard-Bhabha (the scattering review's "duplicate files" note F13 is cosmetic — both
  positron drag CSVs carry the restricted column, and the loader binds the restricted
  one).  The unused `PositronHardBhabhaEnergyLoss` accessor stays unused by design.
- Guard-energy consistency: 2.000001 x T for Møller (MFP/loss/runtime), 1.000001 x T for
  Bhabha (T_max = K phase space); drag restriction and discrete channels open/close at
  the same energies (the 100.0001–101 keV Bhabha sliver loses only a ~zero hard loss).
- Density scaling uniform everywhere (MFP / rho, drag x rho); every runtime lookup either
  clamps or is covered by the `table_range_startup_guard`; `log_bracket`/GS interpolation
  clamps at grid edges.
- RNG channel map (21–101) collision-free, including GS few-collision sub-indices and the
  cpu()<<40 rank disambiguation (AMReX 39-bit ids).
- Poisson few-collision cap (30 at threshold 10) truncates at P ~ 1e-8.
- Spawn-side energy->proper-velocity conversion identical to the transport-side formula;
  deck species are stock WarpX electron/positron/photon types (pusher charge signs
  correct by construction; transport treats the pusher as sole owner of field work for
  both lepton species).

## Accepted approximations (documented, do NOT re-flag)

- **Direction-conditional demotion**: an electron with K <= 100 keV whose instantaneous
  post-scatter direction gives e_parallel below the local runaway threshold is demoted —
  including momentarily backward-moving electrons a strong field would turn around.  The
  T4 avalanche benchmark (-15/-8/-5% vs Coleman-Dwyer) validates the net effect; keep
  this caveat in mind for near-threshold E0 studies.
- Condensed-history O(dt) choices: lump drag before discrete sampling (e-) / per-subcycle
  drag (e+); Møller subcycles complete before brems subcycles (per-substep tau <= 0.05 so
  ordering error is O(tau^2)); GS elastic applied once per step at end-of-step energy over
  the initial-beta path; lepton discrete events booked at the end-of-step position (only
  photons get FIX-4A backtracking); mid-step secondaries start transporting next step.
- No sub-threshold energy-loss straggling (deterministic restricted drag; fluctuations
  only via discrete >= 100 keV transfers) — standard at this threshold.
- Positron brems clamps the sampled photon to K - cutoff (keeps the survivor above the
  transport cutoff); slight tip distortion relative to the electron convention.
- Terminal-step ledger overlap between the restricted-collision ion-pair booking and the
  "untracked soft photon" share when drag clamps at the remaining kinetic energy
  (sub-permille, diagnostics only).
- Not modeled (negligible or recorded non-goals): three-photon annihilation (~1/378),
  positronium formation, Mott/spin correction in e+ elastic, positron-specific brems
  angle (shares Tsai), atomic relaxation below 1 keV.
- Diagnostics gaps (add only when a study needs them): no positron energy-ledger debug
  print, no `RecordContinuousLossPartition` for positrons, no Bhabha-MFP sensitivity knob.

## Validation record (final exe)

- Native smokes: interaction tables, scattering sampler, low-energy fluid, conductivity
  Poisson — pass.
- Golden channel rates EXACT after every commit: moller = 7972, brems = 781,
  bernoulli = 1.0105 (electron transport untouched).
- Transport battery: full transport tables PASS; scattering suite PASS
  (geant4 data / emcalc / highland audit anchor / GS slab); single-count field work
  slope ratio 0.9998 PASS; transport energy ledger 2030 lines, worst continuous error
  7.7e-10, zero discrete excess PASS.
- B1 functional A/B as described above (0 -> 46 in-flight, 0 -> 79 band brems,
  Bhabha 0 in both).
