# Photon Physics Review (2026-07)

Full review of the photon transport and photon-process code in the RREA MC/PIC engine:
production channels (electron/positron bremsstrahlung, positron annihilation), transport
(MFP sampling, optical-depth subcycling, FIX-4A interaction-point backtracking and
repositioning), the discrete channels (Compton, photoelectric, nuclear/triplet pair
production), the schema-5 table loaders/samplers, the frozen table CSVs, and the RNG
channel layout.

**Verdict: no production-breaking defect.** One genuine (low-impact) physics defect was
found and fixed (triplet recoil, below), one robustness trap was closed with a startup
guard, and the remaining approximations were reviewed and accepted (recorded here).

Code anchors: `native_amrex_rrea/warpx_overlay/Source/Rrea/RreaParticleInteraction.cpp`
(transport loops), `native_amrex_rrea/src/RreaInteractionTables.cpp` (samplers/loaders),
tables under `rrea_transport_tables/`.

## Fixed in this pass

### 1. Triplet pair production: spectator recoil (`triplet_spectator_recoil_fix`)

The triplet branch of `SamplePairFinalState` gave the created lepton pair a total-energy
budget of `E_gamma - m_e*c^2`, so the kinetic-energy closure always handed the atomic
recoil electron the `+m_e*c^2` residual: **every** triplet event emitted a ~511 keV
electron along the photon axis.  The channel is live (the channel table carries nonzero
`p_pair_triplet_charged_feedback` above 4 m_e c^2; ~12-14 % of pair events at high
energy), contradicting a stale comment that claimed triplet was collapsed into nuclear.

Fix: the pair now receives the full kinetic budget (`lepton_budget_eV = E_gamma`, same as
nuclear), the atomic recoil electron is a soft spectator (~0 kinetic; still booked as
target ionization by the caller), and the ledger closes at `E_gamma - 2 m_e c^2` with
zero residual away from near-threshold clamps.  No RNG draws changed, but triplet
outcomes differ, so runs containing photons above 2.044 MeV are **not bit-identical**
across this fix.  Asserted in `rrea_interaction_tables_smoke` (closure for both pair
channels at 5/20/100 MeV; triplet recoil <= 1 eV).

### 2. Startup worst-case optical-depth guard (`startup_worst_case_tau_guard`)

A photon at the transport cutoff (1 keV) in STP air has a ~2.3 mm MFP, giving a per-step
optical depth tau ~ 326 x density_ratio against a subcycle cap of
`transport_max_subcycles * transport_max_optical_depth_per_substep` = 8192 x 0.05 = 410.
With `rrea.transport_strict_guards = 1` (production), a deck that lowers
`photon_cutoff_eV`, raises dt, or runs denser air used to die MID-RUN at the first cold
photon.  The first production `Apply` now computes the worst case (min photon MFP over
the transported energy window, max density ratio over the domain, c*dt) and aborts (or
warns, when guards are non-strict) at startup with the offending knobs named.  No RNG is
consumed; particle streams are unchanged.

## Accepted approximations (reviewed, deliberately not changed)

### Untracked soft bremsstrahlung photons below kappa = 5 % (READ THIS BEFORE COMPARING SPECTRA)

The brems tables are built with a fractional photon cutoff `photon_cutoff_fraction =
0.05`: the discrete channel only creates photons with `E_gamma >= 0.05 * E_lepton`; the
soft remainder is applied to the lepton as continuous soft radiative drag and its energy
leaves the simulation untracked (audit F12 established the stopping-power split is
correct).  Because the brems number spectrum is ~1/k, most photons *by count* from each
emitter are below its kappa cutoff:

- A 10 MeV electron emits no tracked photons below 500 keV; a 30 MeV electron none below
  1.5 MeV.
- **Predicted photon spectra below ~300 keV are substantially undercounted** (Compton
  down-scatter of harder photons refills the band only partially).  Do not compare the
  ~20-300 keV band to observations without stating this.
- The N(>=1 MeV) diagnostic only loses the >=20 MeV emitters' sub-1-MeV photons; with the
  ~7.3 MeV avalanche e-folding that is a ~1 % effect -- TGF-scale >=1 MeV metrics are fine.

### Other accepted items

- **Rayleigh (coherent) scattering omitted** -- consistently: excluded from BOTH the
  transport MFP (`charged_feedback_mfp_m_stp` column) and the channel probabilities (the
  would-be share is archived in `p_rayleigh_if_full_photon_transport`).  A few percent of
  interactions around 30-100 keV; pure angular redistribution, no energy error.
- **Positron annihilation model kept as is** (user decision 2026-07): sub-cutoff
  positrons thermalize and annihilate at rest into back-to-back 511 keV photons -- the
  dominant path in dense air; the rarely-firing in-flight channel keeps the exact
  GEANT4-validated Heitler spectrum + boosted kinematics (removing it would change RNG
  streams for no accuracy gain).
- **Compton** treats the target electron as free and at rest (exact Khan/Klein-Nishina,
  as G4KleinNishinaCompton); binding/Doppler neglected -- photoelectric dominates where
  that matters.
- **Near-threshold pair channel leakage**: log-energy interpolation of the channel
  probabilities can yield a tiny nonzero pair probability just below 1.022/2.044 MeV;
  the final-state threshold guard degrades it to a null event (photon survives) -- a
  negligible artificial MFP lengthening right at threshold.
- **One interaction per photon per step**: a Compton survivor cannot re-interact within
  the same step (tau/step <~ 0.01 where survivors are common).
- **Emission geometry**: secondaries/photons spawn at the emitter's end-of-step position
  and start transport the next step (<= c*dt ~ 0.75 m / 2.5 ns lag per generation).
- **Pair lepton angles**: Rayleigh-distributed opening angle ~ m_e c^2/E about the photon
  axis with independent lepton azimuths (transverse balance closed by the implicit
  nuclear/atomic recoil); the 5D Bethe-Heitler angular correlations are not sampled.
  The energy *share* IS sampled from the Geant4 BetheHeitler5D-derived CDF.

## Verification trail

- `rrea_interaction_tables_smoke`: pair-closure + spectator-recoil + MFP-window
  assertions (this pass), plus the pre-existing schema-5 checks.
- GEANT4-anchored battery re-run after the fix (AGENTS.md requirement): scattering-data,
  emcalc, elastic-Highland, GS slab, in-run channel rates (electron golden rates
  unchanged: moller=7975 / brems=784 / bernoulli=1.0108), full table integrity.
- Startup guard negative test: `rrea.photon_cutoff_eV = 200` (or
  `transport_max_subcycles = 256`) must abort at step 0 with the guard message;
  the production deck starts clean.
