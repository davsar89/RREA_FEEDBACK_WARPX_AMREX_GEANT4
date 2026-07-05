# 2026-07 Electron/Positron Scattering Review and GEANT4-Anchored Validation

Status: review complete; all clear-bug fixes implemented, tables regenerated,
runtime rebuilt, and the full validation harness green on 2026-07-02.

Scope (user request): careful review of all electron/positron scattering
physics -- hard Moller (inelastic e-), hard Bhabha (inelastic e+),
bremsstrahlung (e- and e+), and elastic/multiple scattering -- with a clear
external validation path.  Secondary scope (feedback loop): positron
annihilation and the photon channels.  Terminology note: Moller/Bhabha are the
*inelastic* hard-collision channels (their soft part is the continuous
restricted drag); *elastic* scattering is the separate Highland multiple-
scattering model (the sole angular model since the 2026-07 Wentzel-tail
removal, docs/PHYSICS_FIX_2026_07.md D4).

## The validation path (new, permanent)

Three independent external anchors, all local and reproducible:

1. **G4EMLOW data directly** (no GEANT4 build):
   `scripts/validate_rrea_scattering_vs_geant4_data.py` parses the
   Seltzer-Berger `brem_SB/br6,7,8,18` ASCII tables from
   `F:/GEANT4/geant4-v10.7.4-install/.../G4EMLOW7.13` and proves the repo's
   BREMX source data is the identical dataset (max 5e-6 relative in the
   physical region; the G4 files differ only in a re-fitted photon tip
   kappa >= 0.99995 at E >= 800 MeV, up to 2.8 percent, negligible integral
   weight).  It then reproduces the full table pipeline (4.8e-13), measures
   the discretization error against a converged quadrature, quantifies the
   soft radiative remainder two independent ways, and checks the Moller
   tables against independent numeric quadrature of the Moller DCS
   (MFP 2e-10, loss 1.2e-6, CDF nodes 4.8e-8).
2. **G4EmCalculator reference dump** (`tools/geant4_reference_dump/`,
   built with the MSYS2 MinGW toolchain against the local GEANT4 10.7.4
   install; run via `run_dump.ps1`, which sets the data-set environment
   explicitly -- never source the install's stale `geant4.sh`).  Dumps
   restricted/unrestricted dE/dx, eIoni/eBrem/annihil cross sections for
   G4_AIR (identical composition, density 1.20479e-3 g/cm3, I = 85.7 eV to
   the table set) on 10 keV-1 GeV.  Comparator:
   `scripts/validate_rrea_scattering_vs_geant4_emcalc.py`.
3. **GEANT4 Goudsmit-Saunderson slab Monte Carlo** (`g4_msc_slab` target):
   pencil e- beams through real air-slab geometry with secondaries
   suppressed; exit angular distributions benchmark the elastic model.
   Comparator: `scripts/validate_rrea_elastic_highland_vs_references.py`
   (also compares the runtime Highland formula against PDG Highland-Lynch-Dahl
   and a Moliere Gaussian-core estimate analytically).

Plus two internal layers:

4. **Sampler-quantile smoke** `rrea_scattering_sampler_smoke`
   (native_amrex_rrea/src/RreaScatteringSamplerSmoke.cpp): evaluates
   every sampler's quantile function on dense deterministic u-grids (no MC
   noise) against analytic references -- Moller CDF/mean, full-Bhabha CDF,
   brems energy vs a fine SB fixture, Tsai angle moments, Heitler
   annihilation spectrum/support/closure, two-body kinematics closure.
5. **In-run event rates** `scripts/validate_rrea_channel_rates_in_run.py`:
   short 10 MeV constant-field WarpX run; per-channel counters versus table
   1/lambda plus a Bernoulli-machinery consistency check.

## Findings and dispositions

| ID | Channel | Severity | Finding | Disposition |
|----|---------|----------|---------|-------------|
| F1 | Bhabha | BUG | Generator used only the leading 1/T^2 term with T_max = K/2; true endpoint for distinguishable e+/e- is T_max = K.  Consequences: hard e+ delta production ~2.5e5x too small for K in (100, 200) keV (dead window); rate overestimated 30 percent at 0.5-1 MeV; hard loss over by 11-4 percent above 0.5 MeV | FIXED: full B1..B4 Bhabha DCS, T_max = K, numeric 39-node CDF (`full_Bhabha_DCS_B1_B4_tmax_K`).  G4/table rate now 1.000 at all energies (E4); sampler CDF distance <= 0.003 vs full DCS |
| F2 | Moller | BUG | Secondary CDF had only 13 u-nodes; node values exact but linear-in-u panel interpolation biased sampled mean transfer +0.8/+6.9/+22 percent at 1/10/100 MeV (max CDF distance 0.023) | FIXED: 50-node grid (0.025 pitch + densified tail); CDF distance <= 0.0018, mean bias <= 0.5 percent |
| F3 | Moller | BUG (low) | Loader aborted on a ~0.1 eV primary-energy window below the first CDF group | FIXED: clamp (`moller_cdf_clamp_fix`) |
| F4 | Moller | OK | Lab-frame two-body kinematics exact for both legs; momentum closure 2e-16; azimuths phi/phi+pi consistent | none |
| F5 | e- drag chain | OK | restricted = ESTAR - hard-Moller exactly (2e-13); drag = restricted only; ion pairs from restricted basis; no double counting | none |
| F8 | Brems angle | BUG | Runtime sampled theta = -(1/gamma) ln(1-u) instead of the promised Geant4/Tsai two-component contract; photon angles 1.6x too forward in mean and rms | FIXED: exact inverse-CDF of the Tsai mixture (`brems_tsai_angle_sampler_fix`); smoke measures <gamma theta> = 1.60 vs Tsai 1.60 |
| S4b | Brems rate | BUG | Checked-in MFP had ~5.1 percent discretization bias near 1 MeV (coarse-kappa trapezoid on a 1/kappa integrand; loss integrand flat so loss only 0.26 percent off).  Confirmed independently by converged quadrature of the same SB data AND by G4 eBremSB | FIXED: dense log-kappa integration in the generator + extra low-kappa CDF nodes; now 0.14 percent vs converged quadrature and 0.37 percent vs G4 |
| F12 | Soft radiative | BUG-class energy leak | No continuous radiative drag anywhere; discrete brems covers only kappa >= 0.05, so 13.9/10.4/7.9 percent of the radiative loss at 1/10/100 MeV (0.1/0.9/4.4 percent of TOTAL stopping) was applied nowhere | FIXED: new `electron/positron_soft_radiative_drag_air` tables (= ESTAR radiative - discrete SB; cross-validated vs direct SB integration to 4.5 percent and vs G4 restricted eBrem dE/dx) applied as continuous drag (`soft_radiative_drag_fix`); energy leaves as untracked soft photons, never as ion pairs |
| F10 | Elastic | BUG | Runtime Highland applied the Lynch-Dahl log correction with the wrong argument (x/lambda1 instead of x_eff/(X0 beta^2)): angular diffusion 25-40 percent too strong at 0.3-1 MeV, ~14 percent too weak at 50-100 MeV.  Structure otherwise correct: projected theta0 applied as two orthogonal kicks (no x2 inflation) | FIXED (`highland_log_argument_fix`) + 1 rad isotropization cap.  G4-GS slab core widths now agree to <= 3.1 percent for E >= 1 MeV (was up to 26 percent) |
| F11 | Annihilation | BUG (high) | In-flight two-photon sampler: (a) support used lab beta instead of CM beta -- 50 percent of draws kinematically impossible, clamped downstream, breaking momentum conservation; (b) rejection kernel algebraically constant (1/(e(1-e)) = 1/e + 1/(1-e)) so the spectrum was pure 1/eps, not Heitler.  Rate table itself exact (G4 annihil agreement 0.10 percent) | FIXED: exact Heitler inverse-CDF via the analytic antiderivative on the CM support (`annihilation_heitler_sampler_fix`); sampled mean now equals the Heitler mean to 4 digits, 0 percent out-of-support |
| E7 | Positron brems | MODEL-GAP > 5 percent | e+ brems suppression unmodeled (tables copied the e- rate; measured G4 ratio 0.878/0.939/0.959/0.965 at 0.1/1/10/100 MeV -- over the 5 percent trigger at 1 MeV) | FIXED: `positron_bremsstrahlung_mfp_air` = e- rate x R(E), R from the new SHA-pinned source file `source_data/geant4_positron_brems_suppression_air.csv` (provenance in its metadata JSON); photon-energy CDF remains shared |
| E5 | Positron dE/dx | OK (validated) | The analytic Bethe/Bhabha positron collision model matches G4's Berger-Seltzer positron form to 1.9 percent (unrestricted) / 2.0 percent (restricted) over 10 keV-100 MeV -- under the 5 percent swap trigger | No change; documented as externally validated |
| F6 | Bhabha runtime | OK | No K/2 clamp on the runtime path (T_max = K fix needed no runtime change); survivor bookkeeping safe down to the cutoff; the 1.000001 W_th loader guard is correct for distinguishable particles | none |
| F7 | Brems CDF | OK | u = 0 -> kappa_min, u = 1 -> exactly K in all groups; residual-deposit branch effectively dead (defensive only) | none |
| F9 | Brems recoil | DOC | Electron recoil via strict e-gamma momentum conservation ignores the nucleus; spurious deflection is 0.002-0.07 of the Highland step angle over one MFP (< 0.5 percent of MSC variance) | accepted, documented |
| F13/F14 | Bookkeeping | DOC | positron_effective_drag / positron_total_effective_drag are duplicate files; electron/positron transport_mfp share content; `PositronHardBhabhaEnergyLoss` accessor unused; Wentzel tables loaded-not-applied; `electron_ion_pair_mfp_air` not read by the runtime | documented here |
| -- | Build pipeline | BUG (regen traps) | (a) generator wrote scale 80.0 into its intermediate manifest; (b) build script called an undefined function (`process_statuses_final_ready`); (c) NOTHING regenerated `positron_bremsstrahlung_mfp_air.csv` -- a clean rebuild deleted it permanently.  The checked-in build had not been runnable end-to-end | FIXED: all three; `build_rrea_full_transport_tables.py` now rebuilds the complete set reproducibly |
| -- | Drivers | DOC (Phase-7 follow-up) | `run_rrea_constant_field_density_check.py` DEFAULTS to the legacy v3 moller-corrected manifest and nothing enforces `rrea.transport_model`/SHA consistency at load -- the first channel-rate run silently used v3 tables | documented; runtime provenance enforcement remains the Phase-7 follow-up (now with a live demonstration) |

## Validation results (all green post-fix)

External anchors (trust chain gates first):

| Check | Result |
|---|---|
| B1 S2 dataset identity: repo BREMX vs G4EMLOW brem_SB | 5e-6 max (physical region) PASS |
| B1 S4a pipeline reproduction | 4.8e-13 PASS |
| B2 E1 anchor: e- unrestricted dE/dx vs ESTAR (>= 100 keV) | 0.69 percent PASS |
| B2 E4 harness: G4 Bhabha vs full-DCS quadrature | 0.11 percent PASS |

Physics (pre-fix -> post-fix):

| Quantity | Reference | Pre-fix | Post-fix |
|---|---|---|---|
| Moller rate | G4 eIoni Sigma (e-) | 2.1 percent | 2.1 percent PASS (unchanged; was already exact) |
| Moller secondary CDF distance / mean bias | analytic DCS | 0.023 / +22 percent at 100 MeV | <= 0.0018 / <= 0.5 percent PASS |
| Bhabha rate vs true (full DCS = G4) | analytic + G4 | x2.5e5 low (0.2 MeV), x1.30 high (1 MeV) | 1.000 at all energies PASS |
| Bhabha secondary CDF distance | full DCS | 0.41 (0.3 MeV) | <= 0.003 PASS |
| Brems rate | G4 eBrem + converged SB quadrature | 5.1 percent | 0.37 percent (G4) / 0.14 percent (quadrature) PASS |
| Brems photon-energy CDF | fine SB quadrature | 0.031 | <= 0.0037 PASS |
| Brems photon angle <gamma theta>, rms | Tsai contract | 1.00, 1.41 (exponential) | 1.60, 2.26 = Tsai PASS |
| Soft radiative drag | ESTAR-minus-SB vs direct SB vs G4 | absent | applied; sources agree to 4.5 percent PASS |
| Annihilation rate | G4 annihil | 0.10 percent | 0.10 percent PASS (was already exact) |
| Annihilation spectrum mean / support violations | Heitler | 0.269 vs 0.375 at 1 MeV / 50 percent | exact to 4 digits / 0 percent PASS |
| Positron dE/dx (unrestricted/restricted) | G4 Berger-Seltzer e+ | 1.9 / 3.8 percent | 1.9 / 2.0 percent PASS |
| Positron brems rate | G4 e+ eBremSB | 6.1 percent high at 1 MeV | R(E) applied; residual ~1 percent PASS |
| Elastic core width vs G4 Goudsmit-Saunderson slabs (E >= 1 MeV) | g4_msc_slab | up to 26 percent off (mixed signs) | <= 3.1 percent PASS |
| Elastic analytic vs PDG Highland-log (1-100 MeV) | PDG | up to 28 percent | <= 9.6 percent (cap/floor region) PASS |
| In-run Moller / brems event rates | tables | 0.958 / v3-tables x0.35 trap | 0.983 / 1.044 PASS (v4 manifest pinned in the harness) |
| T5 energy-ledger closure (with soft radiative drag) | -- | -- | 2298 lines, worst 7.8e-10 PASS |
| T4 avalanche length vs Coleman-Dwyer (E0 = 100/120/150, rho = 0.25) | analytic | -8.9/-4.2/+2.1 percent (compensating errors) | Highland: +25.2/+23.1/+22.8 percent, E0=100 FAILS -- **RESOLVED 2026-07-03 by the schema-5 GS upgrade: -15.1/-7.8/-4.5 percent, all PASS** (see below) |
| Existing smokes (tables/fluid/Poisson) | -- | -- | all PASS |

### T4 rerun result (fixed scattering physics) -- the one open item

> **RESOLVED 2026-07-03 by the Goudsmit-Saunderson elastic upgrade**
> (`docs/PHYSICS_UPGRADE_GS_POSITRON_BREMS_2026_07.md`). Rerunning this exact
> benchmark (same exe, scales = 1.0, rho = 0.25, macro = 4000) with the schema-5
> GS tables moves ln(M) to measured/analytic = **0.849 / 0.922 / 0.955** at E0 =
> 100 / 120 / 150 kV/m -- all three inside the 25 percent gate (E0 = 100 flips
> FAIL -> PASS). The predicted large-angle-tail mechanism below is confirmed: the
> now-Geant4-anchored GS tail pulls ln(M) DOWN by 0.64 / 0.83 / 1.18 from the
> Highland baseline. T4 is now GREEN.

With the fixed physics (Highland core, pre-GS), ln(M) sits UNIFORMLY ~23-25
percent ABOVE the Coleman-Dwyer estimate: measured/analytic = 1.252 / 1.231 /
1.228 at E0 = 100 / 120 / 150 kV/m (rho = 0.25) -- so E0 = 100 marginally fails
the 25 percent gate and T4 is deliberately left RED (this is the pre-GS state;
see the resolution callout above).

Mechanism demonstrated by an isolation run (E0 = 120,
`rrea.debug_transport_sensitivity_enable=1`,
`debug_scale_electron_scattering_theta=1.25`, i.e. restoring approximately the
pre-fix near-threshold over-scattering): ln M returns from 3.306 to 2.622 vs
analytic 2.685 (2.3 percent).  Interpretation:

- The pre-fix T4 agreement (-8.9/-4.2/+2.1 percent) was a COMPENSATING-ERROR
  artifact: the wrong Highland log argument made the Gaussian core 25-40
  percent too wide at 0.3-1 MeV, which happened to mimic the avalanche-length
  effect of the genuinely missing large-angle elastic tail.
- With the core now correct (<= 3.1 percent vs GEANT4 Goudsmit-Saunderson slab
  benchmarks), the missing rare large-angle scatters (measured: 1.4-2 percent
  of exit angles beyond 3 sigma vs 0.27 percent Gaussian) are the
  leading-order remaining model error for the avalanche length -- worth
  ~20-25 percent in ln M near threshold, because single large-angle scatters
  efficiently deflect near-threshold runaways out of field alignment.
- A consistent +23 percent multiplication offset is also within the known
  inter-code spread of RREA Monte Carlo models near threshold, but the
  isolation run shows OUR offset is specifically the missing-tail physics,
  so the Goudsmit-Saunderson (or corrected screened-tail) upgrade is REQUIRED
  before quantitative avalanche-length / E0-threshold claims, and T4 stays
  failing until it lands.
- Directionally for run planning: multiplication is currently ~20-25 percent
  FASTER than Coleman-Dwyer at fixed E0, i.e. the effective E0 threshold is
  slightly lower than the analytic formula suggests; the required E0
  operating-band rescan (PHYSICS_FIX_2026_07.md) should happen after the
  elastic-tail upgrade.

Known residual model gaps (documented, NOT fixed -- outside "clear bugs" scope):

- Elastic tails: G4-GS shows ~1.4-2.0 percent of exit angles beyond 3 sigma vs
  0.27 percent for a pure Gaussian; the Highland core cannot produce these
  rare large-angle scatters (the removed Wentzel tail channel was the right
  idea with the wrong numbers).  The T4 rerun shows this is NOT a minor gap:
  it is worth ~20-25 percent in ln M near threshold (see the T4 section), so
  the Goudsmit-Saunderson upgrade is the top follow-up.
- Sub-100 keV ionisation: G4 Livermore differs from ESTAR by up to 1.6
  percent (model-level disagreement between references, informational).
- Compton is free-electron Klein-Nishina (no bound-electron corrections);
  photon channels otherwise validated at the rate level via XCOM anchoring.
- Brems recoil ignores the nucleus (F9, negligible).
- The G4EMLOW brem_SB photon-tip re-fit (kappa >= 0.99995, multi-GeV) is a
  known dataset-version difference, excluded from the identity gate.

## SHA cascade (2026-07-02 scattering repin)

LF NOTE (same day, after the first OLIVIA build attempt): the repo convention
is LF everywhere (.gitattributes `* text=auto eol=lf`), but the regenerated
artifacts were written CRLF on Windows, so the raw-byte pins failed on the
cluster (git archive ships LF).  All table-set/case artifacts were normalized
to LF, the generators now write LF explicitly, and the pins below are the
final LF-content values (an intermediate CRLF repin 6327c7dc.../d83cfb1f...
existed for a few hours and is superseded).

- Table manifest: `f8e10499...` -> `29efeedccad43048eeff13b74eda7d639c7e75753d2e25c33abd4444df429a56`
- `final_selected_physics_manifest.json` (+ byte-identical v4-candidate twin):
  `fdf78a47...` -> `e9627be99936c926e983ba6fac4acef6ba9eda2b370f2bf7603d8b5dc397e5ba`
- Template pins updated (`amrex_candidate_templates/` manifest + smoke
  inputs); `inventory.sha256.json`/`SHA256SUMS.txt` regenerated by the build
  script; `validate_rrea_amrex_final_requirements.py` green (0 issues) and
  now also pins the new fix tokens.  Old checkpoints restart-abort on the SHA
  change -- expected.
- The table set now carries TWO new tables (29 loader tables, was 27):
  `electron_soft_radiative_drag_air`, `positron_soft_radiative_drag_air`,
  plus a new SHA-pinned source file
  `source_data/geant4_positron_brems_suppression_air.csv` (+ metadata JSON
  with full GEANT4 provenance).

### 2026-07-03 Geant4 photon migration (docs/PHOTON_GEANT4_MIGRATION_PLAN.md)

The two photon cross-section tables (`photon_interaction_mfp_air`,
`photon_channel_probabilities_air`) are now **Geant4-driven** from the new
SHA-pinned source `source_data/geant4_photon_xsec_air.csv` (GEANT4 10.7.4,
option4, `G4EmCalculator` for compt/phot/conv/Rayl), superseding
`nist_xcom_air.csv` for photon rates (XCOM is still used for the photoelectric
subshell-CDF energy grid **and** the triplet split fraction).  The dump reuses
the exact 82-point XCOM grid.  Geant4's `conv` (nuclear+triplet combined) TOTAL
is anchored and split with the row-aligned XCOM triplet fraction
`f_t = pair_e/(pair_n+pair_e)`: `pair_triplet = conv*f_t`,
`pair_nuclear = conv*(1-f_t)` — the `PairTriplet` channel stays live (decision 2,
plan rev 4).  Re-pin (photon migration):

- Table manifest: `29efeed...` -> `d740855c2a78d412df390fe2d1af5a60c59c86b60d43ac62033dba7e215a34c3`
- `final_selected_physics_manifest.json` (+ byte-identical v4-candidate twin):
  `e9627be9...` -> `e82e8e586c54b0c1e1f2ed9c5c9dd4fa75f411222cf598b81f192bd4f9379d78`
- Template/inputs pins (`amrex_candidate_templates/` manifest + smoke inputs)
  updated to match; `inventory.sha256.json`/`SHA256SUMS.txt` regenerated by the
  build script.  Geant4 rates agree with the retired XCOM values to ~0.1-2%.
- The table set gains a new SHA-pinned conditional-CDF runtime table
  `pair_energy_share_cdf_geant4_air` (Geant4 BetheHeitler5D electron
  energy-share, finding B) plus two new source files
  `source_data/geant4_photon_xsec_air.csv` and
  `source_data/geant4_pair_finalstate_air.csv` (+ metadata JSON).

## Physics consequences to expect

- Positron feedback: hard Bhabha secondaries now exist in the 100 keV-1 MeV
  positron band (previously dead below 200 keV and ~30 percent over-produced
  at 0.5-1 MeV); positron brems is a few percent weaker; annihilation photon
  spectra are now correct (mattered for the two-photon energy split feeding
  Compton/photoelectric ionization).  Net effect on the photon-positron
  feedback loop is expected to be percent-level but directionally real.
- Electron avalanche: the brems rate correction (-5 percent) and the soft
  radiative drag (+0.1-0.9 percent of stopping below 10 MeV) are small at
  RREA core energies and the Moller channel (the avalanche driver) was
  already exact -- but the ELASTIC fix moves the avalanche substantially:
  25-40 percent less angular diffusion at 0.3-1 MeV improves near-threshold
  runaway retention, and the T4 rerun measures ln M now ~23 percent ABOVE
  Coleman-Dwyer (isolation run confirms the elastic fix is the entire shift).
  The pre-fix agreement was a compensating-error artifact; see the T4 section
  for why the missing large-angle tail is now the leading-order error and the
  Goudsmit-Saunderson upgrade gates quantitative avalanche-length claims.

## Follow-ups

1. Goudsmit-Saunderson (or corrected screened-single-scatter tail) elastic
   model -- restores the measured 1.4-2 percent large-angle tail.
2. Runtime provenance enforcement (Phase-7 item, now demonstrated): abort
   when `rrea.transport_model`/manifest SHA disagree with the loaded
   tables; update `run_rrea_constant_field_density_check.py`'s default
   manifest to v4 (or make the argument mandatory).
3. Optional: move `sample_moller_lab_directions` into a shared header so the
   sampler smoke can bind the runtime symbol directly instead of a
   spec-mirrored copy.
4. Bound-electron Compton / Doppler broadening if sub-100 keV photon physics
   ever becomes a claim.
5. E0 operating-band rescan and the OLIVIA campaign (unchanged from
   docs/PHYSICS_FIX_2026_07.md; these scattering fixes are percent-level on
   the electron side, so the 2026-07 E0 conclusions stand pending the T4
   rerun).

## Reproduction

```powershell
# B1 (G4EMLOW data + analytic Moller/Bhabha):
python scripts/validate_rrea_scattering_vs_geant4_data.py
# B2 (G4EmCalculator; build once, then):
powershell -File tools/geant4_reference_dump/run_dump.ps1
python scripts/validate_rrea_scattering_vs_geant4_emcalc.py
# B4 (elastic):
python scripts/validate_rrea_elastic_highland_vs_references.py
# B3 (sampler smoke, native build with -DRREA_AMREX_BUILD_TESTS=ON):
tmp/build_native_fix2026/rrea_scattering_sampler_smoke.exe `
  rrea_transport_tables/manifest.json `
  tmp/scattering_validation/brems_fine_cdf_fixture.csv
# C (in-run rates, needs tmp/build_warpx_fix2026):
python scripts/validate_rrea_channel_rates_in_run.py
# Table regen (now actually reproducible end-to-end):
python rrea_transport_tables/scripts/build_rrea_full_transport_tables.py
```

GEANT4 dump/slab builds use the MSYS2 toolchain
(`C:/tools/msys64/mingw64/bin`), `-DGeant4_DIR=F:/GEANT4/geant4-v10.7.4-install/lib/Geant4-10.7.4`,
`ninja -j2` (live GEANT4 scans on F:/GEANT4 must not be disturbed).
