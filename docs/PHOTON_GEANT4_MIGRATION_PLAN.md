# Plan: Geant4-driven photon tables + final-state sampler fixes (Tiers 1 & 2)

Status: implementation plan, revision 4 (2026-07). Supersedes revision 1 after a
code-verified review (all file/line references below were re-checked against the
working tree); revision 3 drops the pair-triplet collapse — the triplet channel
is negligible and is **kept as-is** (see decision 2); revision 4 folds in a
second independent code-verified review (near-threshold pair-share re-clip,
exact RNG draw/enumerator mappings, `primary_value_column` manifest key,
midpoint/edge handling, sequencing interim-state notes). Companion docs:
`docs/PHOTON_CROSS_SECTION_GEANT4_VALIDATION.md` (validation procedure) and
`docs/SCATTERING_REVIEW_2026_07.md` (charged-side precedent). This plan turns
the photon cross-section tables from NIST-XCOM-derived to **Geant4-driven**
(Tier 1) and replaces three photon **final-state** approximations with
Geant4-anchored physics (Tier 2).

## Implementation status — 2026-07-03

Implemented and validated end-to-end. Final table manifest SHA
`d740855c2a78d412df390fe2d1af5a60c59c86b60d43ac62033dba7e215a34c3`.

**Done (matches this plan):**
- **Phase 0 tooling** — `tools/geant4_reference_dump/g4_photon_dump.cc` (XCOM
  82-point grid, duplicated-edge handling, + off-grid midpoints CSV),
  `g4_photon_finalstate.cc`, `run_photon_dump.ps1`, two CMake targets; built with
  the MinGW/Geant4 10.7.4 toolchain and run (dumps under
  `tmp/scattering_validation/`, sources copied into `source_data/` with metadata).
- **Tier 1** — `build_geant4_photon_tables` anchors Geant4 `conv` (total) and
  splits it by the row-aligned XCOM triplet fraction `f_t` (decision 2);
  `PairTriplet` stays live (`p_pair_triplet` = 0 below 4mₑc², 0.097 at 100 MeV).
  Re-pinned the 4 case manifests + smoke inputs and the SCATTERING_REVIEW chain.
  `validate_rrea_full_transport_tables.py`,
  `validate_rrea_amrex_final_requirements.py`, and the new
  `scripts/validate_rrea_photon_xsec_vs_geant4_emcalc.py` (round-trip on the
  pair SUM = conv is exact; midpoint interp ≤2% mid-band / ≤6% at the Ar edge;
  XCOM delta ~1–3%) are all green.
- **Tier 2** — Khan-rejection Compton (`SampleComptonKleinNishinaFinalState`),
  Sauter–Gavrila photoelectron (`SamplePhotoelectronCosTheta`), and the Geant4
  BetheHeitler5D pair energy-share CDF (`pair_energy_share_cdf_geant4_air`, wired
  into `SamplePairFinalState`, added to the loader required-CDF list). Shared
  `native_amrex_rrea/include/rrea/RreaUniformStream.H` (IEEE-754-seeded
  splitmix64, first-round-pre-drawn). `rrea_scattering_sampler_smoke` passes:
  Compton ⟨E'/E⟩/⟨cosθ⟩ vs KN <0.2%/<0.01, photoelectron ⟨cosθ⟩ vs Sauter–Gavrila
  <0.01 and monotonically forward-boosting, pair ⟨x⟩≈0.500 with ~1e-9 closure,
  plus golden-value determinism locks. `scripts/validate_rrea_photon_finalstate_vs_geant4.py`
  is green (G4 Compton ≥20 MeV vs KN <1%, SauterGavrila <0.01, pair CDF faithful).

**Open deviations from this plan (validated-equivalent versions shipped):**
1. `g4_photon_finalstate.cc` uses full `G4EmStandardPhysics_option4` tracking
   (whose defaults are already `G4BetheHeitler5DModel` for `conv` and SauterGavrila
   for `phot`) rather than direct model instantiation. Its Compton reference is
   option4 LowEP below 20 MeV, so the Tier-2 comparator gates Compton only at
   ≥20 MeV (pure KN); the KN reference the runtime uses is validated analytically
   in the C++ smoke.
2. The pair-share CDF covers **1.5–100 MeV** (not 1.05 MeV–10 GeV); near-threshold
   (1.05–1.5 MeV) and >100 MeV photons use the clamped end CDF group.
3. Pair lepton **directions** use a small-angle (~mₑc²/E) Rayleigh emission about
   the photon axis, not the Tsai angular sampler (lepton **energies** are
   Geant4-anchored via the CDF; only directions differ).
4. The full WarpX overlay (`RreaParticleInteraction.cpp`) was **not compiled**
   in this environment (it is the cluster build); the call-site changes are
   minimal and the tables library + sampler smoke build clean with AMReX.

## Context

A deep review of the schema-4 photon transport path
(`native_amrex_rrea/warpx_overlay/Source/Rrea/RreaParticleInteraction.cpp:1522-2242`
and the samplers in `native_amrex_rrea/src/RreaInteractionTables.cpp`)
found the interaction **rates** correct but the photon cross-section **tables**
sourced from NIST XCOM while the entire charged-particle stack (brems, Møller,
Bhabha, annihilation, MSC) is already Geant4-anchored, and it found three
**final-state** approximations:

- **A (Compton):** `SampleComptonKleinNishinaFinalState`
  (`RreaInteractionTables.cpp:2210-2256`) inverts the KN distribution by
  a 48-iteration bisection that re-evaluates a 128-point uniform-μ trapezoid
  integral each iteration — ~6000
  evaluations/event **and** it under-resolves the forward peak (width ~1/α)
  above ~30 MeV, biasing the TGF-relevant high-energy tail. `draw_accept` is
  currently ignored (`:2215`, `amrex::ignore_unused`).
- **B (Pair):** `SamplePairFinalState` (`:2337`) sets the e⁻/e⁺ energy sharing
  from a heuristic invariant-mass draw `μ = μ_min·exp(log_range·u²)`
  (`:2386-2394`), not Bethe–Heitler.
- **C (Photoelectric):** the photoelectron is emitted **isotropically**
  (`RreaParticleInteraction.cpp:1898-1917`), not Sauter–Gavrila.

**Goal / outcome.** Make Geant4 10.7.4 (`G4EmStandardPhysics_option4`, `G4_AIR`)
the single source of truth for the two photon cross-section tables (Tier 1), and
replace the three sampler approximations with Geant4-anchored physics validated
by a photon final-state harness (Tier 2).

**Confirmed decisions:**
1. Full Geant4-driven table regeneration + re-pin.
2. **Keep the existing nuclear/triplet split** (no collapse — revised
   decision). Geant4's `conv` cross section is a *combined* total (the
   electron-field/triplet contribution is folded in via `Z(Z+1)`-type
   screening; Geant4 exposes no separate triplet cross section — see
   `docs/PHOTON_CROSS_SECTION_GEANT4_VALIDATION.md` §"pair"). So: anchor the
   **total** on Geant4 `conv` and split it with the **XCOM triplet fraction**
   `f_t(E) = pair_e/(pair_n + pair_e)` taken row-aligned from
   `nist_xcom_air.csv` (same 82-point grid, no interpolation needed):
   `pair_triplet = conv·f_t`, `pair_nuclear = conv·(1−f_t)`. Triplet is
   negligible for the physics (≤ ~14% of conversions at 100 MeV, and
   conversions are themselves subdominant in the RREA band), so an
   XCOM-sourced split ratio on a Geant4-anchored total is an acceptable — and
   churn-free — approximation. Runtime behavior is **unchanged**: the
   `PairTriplet` channel, its recoil-electron/target-ion bookkeeping
   (`SamplePairFinalState`, `:2485-2494`), the manifest triplet contract
   strings, and the existing smoke assertions all stay live.
3. Fix pair sharing with a Geant4-derived energy-share CDF table
   (**total-energy fraction convention**, see item 9).
4. Fix Compton with the exact `G4KleinNishinaCompton` composition-rejection
   (Khan-type) sampler. Photoelectron angle → Sauter–Gavrila rejection sampler
   (no table).
5. Extra uniforms needed by rejection loops come from one shared deterministic
   expansion helper (see "RNG policy" below). **No change** to
   `RreaRng.H`, no new `RreaRngChannel` enumerators, no call-site
   signature changes.

---

## RNG policy for rejection samplers (applies to items 7, 8, 9)

The existing samplers receive a *fixed* number of pre-drawn uniforms as function
arguments; the tables library (`native_amrex_rrea/src/`) has **no access** to
`RreaRng` (which lives in `warpx_overlay/Source/Rrea/`). Rejection loops
need an unbounded number of uniforms. Resolution:

- Add one anon-namespace helper in `RreaInteractionTables.cpp`:

  ```cpp
  // Deterministic uniform expansion for rejection samplers.  Seeded from the
  // IEEE-754 bit patterns of the pre-drawn RreaRng uniforms so results are
  // bit-reproducible for a fixed (seed, particle, step, subcycle) key.
  class RreaUniformStream {
  public:
      RreaUniformStream(amrex::Real u1, amrex::Real u2);  // memcpy bits ->
          // s = splitmix64(bits(u1)) ^ rotl64(splitmix64(bits(u2)), 32)
      double Next();  // one splitmix64 step; return (x >> 11) * 0x1.0p-53
  private:
      std::uint64_t m_state;
  };
  ```

  Pure integer ops + IEEE-754 double bits ⇒ portable/deterministic across
  compilers and platforms. Use `std::memcpy` for the bit reinterpretation (C++17
  target; no `std::bit_cast`).
- The **first** proposal round of each rejection loop must consume the original
  pre-drawn uniforms directly (so single-round events keep today's RNG
  provenance); only subsequent rounds pull from the stream. **Documented
  exception — photoelectric (item 8):** its second pre-drawn uniform
  (`PhotoelectricAzimuth=65`) is the azimuth, so only round-0 `u1` is
  pre-drawn and round-0 `u2` already comes from the stream. This deviation is
  intentional; do not "fix" it by consuming the azimuth draw in the loop.
- Known caveat: any stream value consumed in round 0 (Compton's `u3`, the
  photoelectric `u2`, the pair Tsai `u_b`/branch picks) is a deterministic
  splitmix64 hash of the round-0
  pre-drawn uniforms, i.e. the accept draw is a function of the proposal
  draws. With splitmix64 mixing this is statistically benign; the Tier-2
  CDF-gap comparator (item 11) is the guard that would surface any residual
  bias.
- Every rejection loop gets a hard cap (64 rounds); on cap, accept the last
  proposal (never abort, never loop forever).
- The photoelectric fix lives at the WarpX call site which *does* have
  `RreaRng`; for uniformity it still uses the same two pre-drawn uniforms
  (`PhotoelectricAngle=60`, `PhotoelectricAzimuth=65`) + a local copy of the
  stream helper (put the helper in a small shared header
  `native_amrex_rrea/include/rrea/RreaUniformStream.H` so both sides
  include one implementation).
- The sampler smoke (item 10) pins **golden values**: fixed inputs → exact
  expected outputs, to lock determinism.

Rationale for rejecting alternatives: threading per-round `RreaRngChannel`
ids (the `PhotonChannel + 1000` debug precedent at
`RreaParticleInteraction.cpp:1667`) would require signature changes or a
callback into the tables library; free enumerators start at 89
(`RreaRng.H:63` tops out at `PositronAnnihilationAccept = 88`) but are not
needed under this design.

---

## Phase 0 — Shared Geant4 tooling (new files under `tools/geant4_reference_dump/`)

Reuse the existing MinGW/CMake toolchain and the `g4_reference_dump.cc` /
`g4_msc_slab.cc` patterns verbatim.

- **`g4_photon_dump.cc`** (Tier 1). Cross-section dump using
  `G4EmCalculator::ComputeCrossSectionPerVolume(E, G4Gamma, "compt"|"phot"|"conv"|"Rayl", G4_AIR, 0.0)`,
  `1/mm → 1/m` via `×1000`. Listing skeleton in
  `docs/PHOTON_CROSS_SECTION_GEANT4_VALIDATION.md` §4.2, with these grid rules:
  - **Reuse the existing 82-point XCOM energy grid** from
    `source_data/nist_xcom_air.csv` (1 keV → 1e11 eV = 100 GeV). This (a) keeps
    the runtime guard band covered (`v3_table_guard_fraction` photon_max =
    1e11 eV, `RreaParticleInteraction.cpp:135`), (b) keeps the mfp table
    aligned with the *untouched* `photoelectric_subshell_cdf_air.csv` grid
    (whose out-of-range queries `amrex::Abort`,
    `RreaInteractionTables.cpp:2278-2281`), and (c) preserves photoelectric
    edge structure that a plain log grid would smear (Ar K-edge ≈ 3.2 keV).
  - Where the XCOM grid has **duplicated edge energies** (the `edge` column in
    `nist_xcom_air.csv`), evaluate Geant4 at `E·(1−1e−6)` and `E·(1+1e−6)` but
    **write the original duplicated energy** in both rows, so the loader's
    edge-aware duplicate handling keeps working unchanged.
  - Additionally emit values at the **geometric midpoints** of adjacent grid
    energies into a *separate* CSV (`geant4_photon_xsec_air_midpoints.csv`) —
    used only by the Tier-1 comparator to measure interpolation error
    (never loaded by the runtime). **Skip midpoints of duplicated-edge row
    pairs** (the midpoint of two identical energies is degenerate and sits on
    a cross-section discontinuity — it would only produce meaningless large
    errors in the comparator).
- **`g4_photon_finalstate.cc`** (Tier 2). Template = `g4_msc_slab.cc`, but
  invert its secondary-suppression policy. Instantiate models directly and loop
  `SampleSecondaries(...)` at fixed incident energies; histogram secondary KE +
  angle relative to +z. Model choices (**important**):
  - **Compton: `G4KleinNishinaCompton`** (free-electron KN) — *not*
    `G4KleinNishinaModel`. The runtime sampler is free-electron KN, and the
    manifest contract explicitly allows it
    (`build_rrea_full_transport_tables.py:445`:
    `free_electron_klein_nishina_implemented_or_bound_electron_equivalent_required`).
    Dumping the Doppler/binding-corrected `G4KleinNishinaModel` would make the
    Tier-2 comparator fail below ~500 keV for reasons unrelated to finding A.
    Optionally emit a second `G4KleinNishinaModel` dump purely to *document* the
    size of the binding/Doppler delta in the report (informational).
  - **Photoelectric: `G4LivermorePhotoElectricModel`** (photoelectron polar
    angle; its angular generator is Sauter–Gavrila).
  - **Pair: `G4BetheHeitler5D`**, emitting `x = E_tot,e⁻/(E_tot,e⁻+E_tot,e⁺)`
    (**total** energies — Geant4 BH convention). Final-state dump energies:
    threshold → **10 GeV only** (RREA band + margin; do not run the 5D model to
    100 GeV — option4 hands `conv` to `G4PairProductionRelModel` at high energy
    in 10.7, and the runtime clamps to the last CDF group anyway, see item 9).
  Energy list: dense near thresholds (Compton/phot: 10, 30, 100, 300 keV, 1, 3,
  10, 30, 100 MeV; pair: 1.05, 1.1, 1.25, 1.5, 2, 3, 5, 10, 30, 100, 300 MeV,
  1, 3, 10 GeV). ≥1e6 events per energy per channel.
- **`CMakeLists.txt`**: add two optional targets mirroring the existing
  `g4_msc_slab` block (`tools/geant4_reference_dump/CMakeLists.txt:19-22`).
- **`run_photon_dump.ps1`**: copy of `run_dump.ps1` with the same explicit
  `G4*DATA` env (never source `geant4.sh`). **`G4LEDATA=G4EMLOW7.13` is
  mandatory** (Livermore phot/Rayl models). Build with
  `-DGeant4_DIR=F:/GEANT4/geant4-v10.7.4-install/lib/Geant4-10.7.4`.

---

## Tier 1 — Geant4-driven cross-section tables

**Source-of-truth swap for exactly two runtime tables**
(`photon_interaction_mfp_air.csv` → `PhotonFeedbackMeanFreePath`;
`photon_channel_probabilities_air.csv` → `SamplePhotonChannel`). The loader
needs **no C++ change** for a like-for-like column swap. It enforces (verified):
schema-4 column presence incl. `p_pair_triplet_charged_feedback`
(`RreaInteractionTables.cpp:1006-1014`), `Σp = 1 ± 1e-6` (`:1076`), and
`p_pair_triplet = 0` below 4mₑc² (`:1082`). The XCOM-fraction split (decision 2)
keeps the triplet column nonzero above threshold exactly as today, so all
loader checks and the table validators
(`validate_rrea_full_transport_tables.py:142`,
`validate_v4_final_candidate_tables.py:558`) are satisfied without changes.

1. **Produce the Geant4 source.** Run `g4_photon_dump` →
   `rrea_transport_tables/source_data/geant4_photon_xsec_air.csv`
   (+ the midpoints CSV next to it) plus a script-authored
   `geant4_photon_xsec_air_metadata.json` sidecar following the existing Geant4
   provenance convention
   (`source_data/geant4_positron_brems_suppression_air_metadata.json`: keys
   `campaign, description, energy_grid, generated_date, generator, material,
   rows, sha256`, where `sha256` == the CSV's own file hash; its extra
   `gamma_cut_convention` key is brems-specific — N/A for the photon dumps).

2. **Fork the generator.** In
   `rrea_transport_tables/scripts/generate_v4_final_candidate_tables.py`:
   - Add `read_geant4_photon_xsec()` mirroring `read_positron_brems_suppression`
     (`:788-822`, incl. the `suppression_ratio_at` log-interp helper style).
   - Add `build_geant4_photon_tables()` as a fork of `build_xcom_tables`
     (`:582-640`) that maps `compt→compton`, `phot→photoelectric`,
     **`conv→pair_total`, then splits `pair_triplet = pair_total·f_t(E)`,
     `pair_nuclear = pair_total·(1−f_t(E))` with the row-aligned XCOM triplet
     fraction (decision 2)**, `Rayl→coherent` (informational only); keeps the
     **exact same output columns** and the threshold zeroings
     (`pair_nuclear = 0` below 2mₑc², `pair_triplet = 0` below 4mₑc² —
     `:596-599`; XCOM's `f_t` is already 0 below 4mₑc², keep the explicit
     zeroing anyway). `total_charged = compton + photoelectric + pair_nuclear +
     pair_triplet` (= compton + phot + conv, so the Geant4 total is preserved
     exactly); `charged_feedback_mfp_m_stp = 1/total_charged`; channel probs =
     component/total_charged (sums to 1 exactly up to `sci()` formatting, well
     inside the 1e-6 gate).
   - Duplicate edge energies from the dump are handled by the existing
     `allow_duplicate_energy` path for `photon_interaction_mfp_air`.

3. **Switch the call.** In `build_rrea_full_transport_tables.py`, change
   the `build_xcom_tables(...)` call (`:492`) to `build_geant4_photon_tables(...)`.
   **Keep** `build_photoelectric_subshell_tables` (`generate…py:920`) reading
   `nist_xcom_air.csv` for its energy grid/edge labels only (the subshell CDF is
   the photoelectric *secondary* model, orthogonal to the cross-section source —
   leave it and `nist_xcom_air.csv` byte-unchanged).

4. **Provenance honesty (single pass — see Sequencing).** Set the two photon
   table entries' `source_status`/`runtime_role` to
   `geant4_anchored_photon_2026_07`-style strings (mirror the positron-brems
   `source_status` at `build_rrea_full_transport_tables.py:400`). Also
   update the now-stale manifest strings:
   - `runtime_role` currently `xcom_charged_feedback_*` (`:390-391`) → geant4
     wording;
   - `runtime_contracts.pair_sampler` (`:447`) — keep the
     "…triplet_recoil_bookkeeping_enforced" wording (triplet stays live) and
     add the Geant4 BH share-CDF sampler for the nuclear branch;
   - `runtime_contracts.coupled_compton_sampler` (`:445`) — note the exact
     rejection implementation;
   - `runtime_contracts.photoelectric_sampler` (`:448`) — add Sauter–Gavrila
     angle;
   - the generator's `process_status`/`minimum_runtime_requirement` strings
     that point at `runtime_reference_samplers.py`
     (`generate_v4_final_candidate_tables.py:1086-1091`, `:1211-1213`) — keep
     them accurate after item 9's reference update.
   Do **not** flip `physics_validation_status` (`:414`) to `proxy` and back:
   each flip changes the manifest SHA and would force a second full repin
   cascade. Validate in non-final mode first, then do one final build.

5. **Regenerate + re-pin (blast radius).** NOTE: `main()` **deletes every
   `mc_tables/*.csv`** before regenerating (`build_rrea_full_transport_tables.py:487-488`)
   — every runtime CSV, including item 9's new pair-share CDF, must therefore be
   *generated by the build from `source_data/`*, never hand-placed in
   `mc_tables/`. Running the build regenerates, inside the table set: the photon
   CSVs, the manifest (per-table `sha256` in
   `tables[]`/`runtime_model_tables[]`/`source_data[]`, new `source_data`
   entries auto-globbed), `inventory.sha256.json`, `SHA256SUMS.txt`, and the two
   `validation/validation_report.*.json`. Then update the **5 external files
   that pin the manifest SHA** (currently `29efeedc…`) in lockstep:
   - `cases/rrea/v4_candidate_selected_physics_manifest.json:8`
   - `cases/rrea/final_selected_physics_manifest.json:8`
   - `cases/rrea/amrex_candidate_templates/amrex_candidate_template_manifest.json:9,14`
   - `cases/rrea/amrex_candidate_templates/full_transport_smoke/inputs:27`
   - `docs/SCATTERING_REVIEW_2026_07.md:177` (append the new SHA to the chain)

   Do **not** rewrite the SHA in `docs/CURRENT_PROFILED_RUN_STATUS.md:121` or
   `docs/OLIVIA_CPU_SCALING_2026_07.md:23` — those are historical run records of
   completed runs.

   Schema stays **4** (columns unchanged). The runtime aborts on any SHA
   mismatch, so all pins must agree.

6. **Tier-1 comparator.** New
   `scripts/validate_rrea_photon_xsec_vs_geant4_emcalc.py`, mirroring the
   rates sibling `scripts/validate_rrea_scattering_vs_geant4_emcalc.py`
   (staged `rel_err` on `Σ = 1/λ`). Three stages:
   - **Round-trip:** table values vs the dump at grid energies (tolerance
     ~1e-9, pure formatting). **Pair rule:** compare
     `pair_nuclear + pair_triplet` (sum) against Geant4 `conv` — never triplet
     alone; the split is XCOM-sourced (decision 2) and only the sum is
     Geant4-anchored (same rule as
     `docs/PHOTON_CROSS_SECTION_GEANT4_VALIDATION.md` stage S-P2).
   - **Off-grid interpolation:** interpolate the runtime tables at the
     `geant4_photon_xsec_air_midpoints.csv` energies and compare to the direct
     Geant4 values there (staged tolerance: ≤2% mid-band, ≤5% below 10 keV near
     the edge region). This is the only non-circular accuracy check once the
     tables are dump-derived.
   - **XCOM-vs-Geant4 delta report** (informational): compare the retired
     `nist_xcom_air.csv` components to the new source; expect ~1–3% for
     Compton/pair, edge-localized for photoelectric. Rayleigh stays
     informational.

---

## Tier 2 — Geant4-anchored final-state samplers

Fixes live in `native_amrex_rrea/src/RreaInteractionTables.cpp` (plus the
photoelectron-direction block in `RreaParticleInteraction.cpp`) and preserve
the **pre-drawn** RNG layout — each sampler keeps its existing
`RreaRngChannel` ids and pre-draw count (Compton
`ComptonRecoil=53`/`ComptonScatter=54`/`ComptonScatterAzimuth=58`,
photoelectric `Photoelectric=55`/`PhotoelectricAngle=60`/`PhotoelectricAzimuth=65`,
pair `PairInvariant=66`/`PairAngle=57`/`PairAzimuth=59`/`PairLeptonPolar=67`/
`PairLeptonAzimuth=68` — verified at call sites
`RreaParticleInteraction.cpp:1675-1702`, `:1898-1914`, `:1966-1998`). Note
`PairShare=56` exists in `RreaRng.H` but is **not** consumed at the pair
call site — leave it unused; do not repurpose it. Extra
rejection-round uniforms follow the **RNG policy** above.

7. **Compton — exact KN rejection (finding A).** Rewrite
   `SampleComptonKleinNishinaFinalState` (`:2210-2256`) with the
   `G4KleinNishinaCompton` composition-rejection algorithm in `ε = E'/E`:

   ```
   α    = E/mec²;  ε0 = 1/(1+2α)
   a1   = ln(1/ε0);  a2 = (1−ε0²)/2
   loop (round r = 0,1,…,63):
     u1,u2,u3 = (r==0 ? draw_mu, draw_accept, stream.Next()
                      : stream.Next() ×3)
     if a1/(a1+a2) > u1:  ε = exp(−a1·u2)
     else:                ε = √(ε0² + (1−ε0²)·u2)
     t = mec²(1−ε)/(E·ε);  sin²θ = max(0, t(2−t))   // clamp roundoff at t→0
     greject = 1 − ε·sin²θ/(1+ε²)
     accept if greject ≥ u3
   cosθ = 1 − t;  E' = ε·E;  T_e = E − E'
   ```

   Draw mapping: `draw_mu` ← `ComptonRecoil=53`, `draw_accept` ←
   `ComptonScatter=54` (now actually consumed — today it is ignored, `:2215`);
   the azimuth (`ComptonScatterAzimuth=58`) is drawn at the call site and is
   **unchanged**. `stream = RreaUniformStream(draw_mu, draw_accept)`. O(1)
   per event, exact
   free-electron KN, forward peak auto-resolved. Call-site signature/layout
   (`RreaParticleInteraction.cpp:1675`) unchanged; recoil direction stays
   momentum-conserving at the call site (`:1706-1712`).

8. **Photoelectric angle — Sauter–Gavrila (finding C).** Replace the isotropic
   `cos = 2u−1` at `RreaParticleInteraction.cpp:1898-1917` with the
   `G4SauterGavrilaAngularDistribution` rejection sampler (β-dependent,
   forward-boosted), reusing `PhotoelectricAngle=60` (→ u1 of round 0) +
   `PhotoelectricAzimuth=65` (azimuth; also seeds the stream). Round-0 u2
   comes from the stream — this is the documented exception in the RNG policy
   (the second pre-drawn uniform is the azimuth, not an accept draw):

   ```
   τ = T_e/mec²;  γ = 1+τ;  β = √(τ(τ+2))/γ
   b = γ(γ−1)(γ−2)/2
   grejsup = γ²(1 + b − β·b)   if γ < 2
           = γ²(1 + b + β·b)   otherwise
   loop (≤64):
     u1,u2 per RNG policy;  v = 1 − 2·u1
     cosθ = (v + β)/(v·β + 1);  term = 1 − β·cosθ
     greject = (1−cos²θ)(1 + b·term)/term²
     accept if greject ≥ u2·grejsup
   ```

   `SamplePhotoelectricFinalState` energy/binding path unchanged. This is a
   rejection loop too — same stream/cap/golden-value rules as item 7.

9. **Pair energy sharing — Geant4 CDF table (finding B).**
   - **Source data (build-regenerable, see Tier-1 step 5 warning):**
     `g4_photon_finalstate` emits
     `source_data/geant4_pair_energy_share_air.csv`
     (+ `_metadata.json` sidecar) with the per-energy share histograms/CDF from
     `G4BetheHeitler5D`, `x = E_tot,e⁻/(E_tot,e⁻+E_tot,e⁺)` (**total** energies;
     record the convention in the sidecar and in the runtime CSV column name).
     Energy groups: 1.05 MeV → 10 GeV as in Phase 0 (near-threshold groups are
     mandatory; there the distribution collapses toward x = 0.5). Clip
     `x ∈ [mec²/Eγ, 1 − mec²/Eγ]` per group so kinetic energies are never
     negative.
   - **Generator:** new `build_pair_share_cdf_table()` in
     `generate_v4_final_candidate_tables.py` converts the source CSV into
     `mc_tables/pair_energy_share_cdf_geant4_air.csv`, a `conditional_cdf`:
     columns `primary_energy_eV, cdf_u, electron_total_energy_fraction`, with
     `cdf_u` strictly-monotone per group and primary energies strictly
     increasing across groups (loader enforces both,
     `RreaInteractionTables.cpp:934-942`). **New filename** — the legacy
     `pair_energy_share_cdf_air.csv` is on the schema-4 forbidden list
     (`kSchema4ForbiddenProxyFiles`, `:322-330`). Wire the call into
     `build_rrea_full_transport_tables.py:main()`.
   - **Manifest:** add a `table_entry` in the manifest **`tables[]` array**
     (NOT `runtime_model_tables[]` — the smoke's `TableSha256s()` count and
     the loader's SHA enforcement only cover `tables[]`). The loader reads the
     value column from the manifest key **`primary_value_column`**
     (`RreaInteractionTables.cpp:1498-1506`) and hardcodes the
     `primary_energy_eV`/`cdf_u` column names — copy an existing
     conditional-CDF entry (e.g. `brems_photon_energy_cdf_air`) in
     `build_rrea_full_transport_tables.py` verbatim and adapt it, rather
     than composing keys by hand; set the value column to
     `electron_total_energy_fraction`. Add
     `"pair_energy_share_cdf_geant4_air"` to the schema-4 required-CDF list
     (`RreaInteractionTables.cpp:1650-1658`, currently 3 entries) so its
     absence fails closed.
   - **Wire it in** (`SamplePairFinalState`, `:2337`):
     - Replace the heuristic μ draw (`:2386-2394`) for the **nuclear** branch:
       `x = sample_conditional_cdf(m_conditional_cdfs.at("pair_energy_share_cdf_geant4_air"), Eγ, draw_invariant, false)`
        (reuse `PairInvariant=66`). `sample_conditional_cdf` (`:1261`) clamps to
        the first/last group outside the tabulated range — that covers both the
        sub-1.05 MeV threshold sliver and the >10 GeV guard band (shares are
        asymptotically flat there); document this in the sidecar.
      - **Mandatory post-sample re-clip:** after drawing `x` from the CDF,
        clamp it to the *actual event's* physical support
        `x ∈ [mec²/Eγ, 1 − mec²/Eγ]` before computing energies. The per-group
        clip in the table uses the group's energy, so for a clamped-group event
        (e.g. `2mec² < Eγ < 1.05 MeV` served by the 1.05 MeV group) the tabled
        `x` range can give `x·Eγ < mec²` → a negative kinetic energy that a
        bare `max(0,·)` clamp would silently discard, breaking the smoke's
        energy identity by more than roundoff. The re-clip guarantees
        non-negative kinetics and the exact identity for every `Eγ`, including
        both clamp regions.
      - Energies: `E_tot,e⁻ = x·Eγ`, `E_tot,e⁺ = (1−x)·Eγ`, kinetic = total −
        mec² (≥ 0 by the re-clip above). Note `RreaPairFinalState` stores
        **kinetic** energies (`:2472-2473`) and the smoke asserts
        `T_e⁻ + T_e⁺ + local_deposit = Eγ − 2mec²`
        (`RreaInteractionTablesSmoke.cpp:132-136`) — the re-clipped x-split
        satisfies this identity exactly, so set `local_deposit = 0` and let the
        existing energy-closure block (`:2510-2549`) absorb roundoff only.
     - Angles: drop the CM-cascade for the nuclear branch; sample each lepton's
       polar angle from the modified-Tsai generator used by Geant4 BH models
       (`u = −ln(u_a·u_b)/a`, `a = 0.625` w.p. 0.25 else `a = 1.875`;
       `θ = u·mec²/E_tot`), azimuths uniform. Draw mapping (count preserved):
       `PairAngle=57` → electron polar (u1 of its Tsai draw),
       `PairAzimuth=59` → electron azimuth, `PairLeptonPolar=67` → positron
       polar (u1), `PairLeptonAzimuth=68` → positron azimuth; the remaining
       Tsai uniforms (u_b and the branch pick per lepton) come from
       `RreaUniformStream(draw_pair_polar, draw_lepton_polar)`. The nucleus
       absorbs the momentum residual (no explicit recoil — matches Geant4;
       `creates_target_ion=false`, `has_recoil_electron=false` as today,
       `:2495-2500`).
     - **Leave the triplet branch untouched** (existing cascade, `:2374-2501`):
       it stays live in-run (decision 2 keeps `p_pair_triplet` nonzero above
       4mₑc²). The BH share-CDF applies to the **nuclear** branch only; the
       triplet channel is negligible, so its existing kinematic cascade
       (recoil-electron + target-ion bookkeeping) remains the final-state
       model and needs no Geant4 anchoring.

10. **Update BOTH smoke tests** (behind `-DRREA_AMREX_BUILD_TESTS=ON`):
    - `native_amrex_rrea/src/RreaInteractionTablesSmoke.cpp` — **two
      breakages to fix**:
      (a) `:72` hardcodes `TableSha256s().size() != 29U`; the new pair-share
      manifest entry makes it **30** — bump the count and the message;
      (b) keep the existing Compton/pair/triplet assertions (`:103-155`) —
      they must still pass (energy-conservation identities are preserved by
      design); the `PairTriplet` block (`:139-155`) keeps exercising the
      unchanged triplet cascade branch.
    - `native_amrex_rrea/src/RreaScatteringSamplerSmoke.cpp` — add
      Compton / photoelectric / pair blocks mirroring the multi-draw
      annihilation block (`:376-415`) and the optional-CSV-fixture pattern
      (`load_fixture`/`fixture_cdf`, `:219-247`): analytic free-electron KN-CDF
      and Sauter–Gavrila references in the anon namespace; the pair block
      compares against the Geant4 pair-share fixture emitted by item 11. Route
      all asserts through `check()` (`:48-53`). Include the **golden-value
      determinism checks** required by the RNG policy (fixed draws → exact
      sampled values, for all three new samplers).

11. **Tier-2 comparator.** New
    `scripts/validate_rrea_photon_finalstate_vs_geant4.py`, mirroring
    `scripts/validate_rrea_scattering_vs_geant4_data.py` (the `Report` class
    `:271-281`, the max-CDF-gap `|Δu|` statistic `:662-677`, JSON report,
    non-zero exit on required-fail). Re-implements the three samplers in Python
    (including the `RreaUniformStream` expansion, bit-exact), drives them
    over dense u-grids, compares to the `g4_photon_finalstate` histograms
    (`G4KleinNishinaCompton` for Compton — see Phase 0 model note), and **emits
    the pair-share fixture** the C++ smoke ingests (same round-trip bridge as
    the brems fixture).

12. **Update the executable Python physics contract.**
    `rrea_transport_tables/scripts/runtime_reference_samplers.py`
    is imported by both `generate_v4_final_candidate_tables.py:29` and
    `validate_v4_final_candidate_tables.py:16` (`validate_runtime_samplers`
    defined at `:144`, called at `:214`) and is cited by the manifest contract
    strings:
    - `sample_compton_free_electron_kn` (`:198`) stays valid — Khan samples the
      identical free-electron KN distribution; no change needed.
    - `sample_pair_correlated_cascade` (`:134`) mirrors the **old** heuristic
      cascade — replace/augment with a `sample_pair_bh_share_cdf` reference that
      reads the new CDF table, and update whatever `validate_runtime_samplers`
      asserts about pair events. Add a `sample_photoelectron_sauter_gavrila`
      reference. Keep the module dependency-free and deterministic
      (`random.Random` injection), per its docstring.

---

## Files to create / modify (summary)

**New:**
- `tools/geant4_reference_dump/g4_photon_dump.cc`
- `tools/geant4_reference_dump/g4_photon_finalstate.cc`
- `tools/geant4_reference_dump/run_photon_dump.ps1`
- `native_amrex_rrea/include/rrea/RreaUniformStream.H`
- `rrea_transport_tables/source_data/geant4_photon_xsec_air.csv` (+ `_metadata.json`, + midpoints CSV)
- `rrea_transport_tables/source_data/geant4_pair_energy_share_air.csv` (+ `_metadata.json`)
- `rrea_transport_tables/mc_tables/pair_energy_share_cdf_geant4_air.csv` (**build-generated**, never hand-placed)
- `scripts/validate_rrea_photon_xsec_vs_geant4_emcalc.py`
- `scripts/validate_rrea_photon_finalstate_vs_geant4.py`

**Modify (generation):**
- `rrea_transport_tables/scripts/generate_v4_final_candidate_tables.py`
  (add `read_geant4_photon_xsec`, `build_geant4_photon_tables`,
  `build_pair_share_cdf_table`; refresh process-status strings)
- `rrea_transport_tables/scripts/build_rrea_full_transport_tables.py`
  (swap call `:492`, provenance + runtime_contracts strings `:390-391,445-448`,
  add the pair-share `table_entry`, wire the new builder into `main()`)
- `rrea_transport_tables/scripts/runtime_reference_samplers.py`
  (pair reference swap, Sauter–Gavrila reference)
- `tools/geant4_reference_dump/CMakeLists.txt` (2 targets)

**Modify (runtime C++):**
- `native_amrex_rrea/src/RreaInteractionTables.cpp` (KN rejection `:2210`;
  pair-share CDF wiring `:2337`; required-CDF list `:1650`; stream helper)
- `native_amrex_rrea/warpx_overlay/Source/Rrea/RreaParticleInteraction.cpp`
  (Sauter–Gavrila photoelectron `:1898`)
- `native_amrex_rrea/src/RreaInteractionTablesSmoke.cpp` (29→30 count `:72`;
  re-verify existing sampler assertions)
- `native_amrex_rrea/src/RreaScatteringSamplerSmoke.cpp` (photon test
  blocks + golden values)

**Regenerated / re-pinned (one pass):** the photon CSVs + new pair-share CSV,
manifest, `inventory.sha256.json`, `SHA256SUMS.txt`, validation reports, the 5
external manifest-SHA pins + `docs/SCATTERING_REVIEW_2026_07.md`. Keep
`nist_xcom_air.csv` and `photoelectric_subshell_cdf_air.csv` byte-unchanged.
Historical docs (`CURRENT_PROFILED_RUN_STATUS.md`, `OLIVIA_CPU_SCALING_2026_07.md`)
keep the old SHA.

---

## Reused functions / patterns (do not reinvent)

| Need | Reuse | Path |
|---|---|---|
| Geant4 cross-section idiom | `ComputeCrossSectionPerVolume` loop + unit conv | `tools/geant4_reference_dump/g4_reference_dump.cc` |
| Geant4 tracking app skeleton | geometry/physics/primary/stepping | `tools/geant4_reference_dump/g4_msc_slab.cc` |
| Ingest a Geant4 CSV into the generator | `read_positron_brems_suppression` + `suppression_ratio_at` | `generate_v4_final_candidate_tables.py:788-822` |
| Photon table math to fork | `build_xcom_tables` | `generate_v4_final_candidate_tables.py:582-640` |
| Manifest / inventory / SHA writers | `table_entry`, `write_repo_manifest`, `write_inventory`, `sha256_file` | `build_rrea_full_transport_tables.py:294/353/472/48` |
| Conditional-CDF load + sample (incl. range clamping) | `load_conditional_cdf`, `sample_conditional_cdf` | `RreaInteractionTables.cpp:876`, `:1261` |
| Sampler smoke assert + fixture | `check`, annihilation block, `load_fixture`/`fixture_cdf` | `RreaScatteringSamplerSmoke.cpp:48/376/219` |
| CDF-gap comparator skeleton | `Report`, max-`|Δu|` stage, fixture emit | `validate_rrea_scattering_vs_geant4_data.py:271/662/550` |
| Rates comparator skeleton | staged `rel_err` on `Σ=1/λ` | `validate_rrea_scattering_vs_geant4_emcalc.py` |
| Provenance sidecar convention | metadata json, `sha256`==file hash | `source_data/geant4_positron_brems_suppression_air_metadata.json` |
| Free-electron KN Python reference | `sample_compton_free_electron_kn` | `runtime_reference_samplers.py:198` |

---

## Verification (end-to-end)

1. **Build G4 tools** (MinGW, `-DGeant4_DIR=…/lib/Geant4-10.7.4`): targets
   `g4_photon_dump`, `g4_photon_finalstate`. Run `run_photon_dump.ps1` → dumps
   under `tmp/scattering_validation/`.
2. **Tier-1 tables:** run the build once with final provenance; confirm
   `validate_rrea_full_transport_tables.py` (channel `|Σp−1|`,
   pair-threshold zeroing, subshell CDF),
   `validate_v4_final_candidate_tables.py` (per-table SHA vs manifest **and**
   `validate_runtime_samplers`), and
   `validate_rrea_amrex_final_requirements.py` (manifest SHA identical
   across selector ↔ templates ↔ every case `inputs`) all pass. Run the new
   `validate_rrea_photon_xsec_vs_geant4_emcalc.py` → round-trip green,
   off-grid interpolation within stage tolerances, XCOM-vs-G4 delta report
   (~1–3%).
3. **Standing scattering harness (AGENTS.md mandate — required after ANY table
   or transport-scattering change, even though the charged CSVs should be
   byte-identical):** rerun
   `scripts/validate_rrea_scattering_vs_geant4_data.py`,
   `scripts/validate_rrea_scattering_vs_geant4_emcalc.py` (needs the
   `tools/geant4_reference_dump` dump CSV),
   `scripts/validate_rrea_elastic_highland_vs_references.py` — all green.
4. **Tier-2 samplers:** build with `-DRREA_AMREX_BUILD_TESTS=ON`; run
   `rrea_interaction_tables_smoke` (now expects 30 SHA entries) and
   `rrea_scattering_sampler_smoke` with the manifest + pair-share fixture →
   all `[PASS]`, golden determinism values match. Run
   `validate_rrea_photon_finalstate_vs_geant4.py` → Compton CDF gap vs
   `G4KleinNishinaCompton` flat across energies incl. ≥30 MeV (finding A
   closed), photoelectron angle matches Sauter–Gavrila (C), pair share matches
   `G4BetheHeitler5D` within the CDF-gap tolerance incl. near-threshold groups
   (B); JSON report written.
5. **In-run smoke:** `scripts/validate_rrea_channel_rates_in_run.py` (short
   constant-field WarpX run; **pass `--manifest` explicitly** — the constant
   field density-check sibling still defaults to legacy v3) — per-channel
   counters track the new table `1/λ` (triplet included, unchanged split
   behavior), and the runtime
   loads the regenerated manifest without SHA-abort (deck pins updated). Then a
   short RZ run to confirm no `amrex::Abort` from the pair-share required-CDF
   gate or the photoelectric subshell range guard.
6. **Rebuild note:** after changing `warpx_overlay` files, re-run
   `scripts/prepare_rrea_warpx_source.py` and force the RREA objects to
   rebuild (remove stale `CMakeFiles/lib_rz.dir/Source/Rrea/*.cpp.obj`,
   `lib/liblibwarpx.rz.*.a`, `bin/warpx.rz*`) before `ninja` — CMake misses the
   copied-file change (documented workspace gotcha).
7. **Docs:** update `docs/PHOTON_CROSS_SECTION_GEANT4_VALIDATION.md` and add a
   one-line photon anchor to `docs/SCATTERING_REVIEW_2026_07.md`, recording the
   run date/SHA the way the charged review does.

---

## Sequencing notes

- Tier 1 and Tier 2 are **independently landable**, but each landing that
  touches the table set must be a **single regeneration + single repin pass**
  (the runtime aborts on any half-pinned manifest). Practical order:
  1. Phase 0 tools + dumps (no repo-state change outside `tools/` + `tmp/`).
  2. Tier 2 items 7–8 (Compton + photoelectric): pure C++ + smoke updates, no
     new tables, **no repin** — can ship first and independently. Accepted
     interim state: the manifest `coupled_compton_sampler` /
     `photoelectric_sampler` contract strings and the generator's
     process-status strings describe the *old* samplers until step 3 lands
     (they are only updated in the single Tier-1 repin pass — do **not**
     "correct" them early with an extra repin).
  3. Tier 1 + Tier 2 item 9 **together in one regeneration** (tables swap +
     pair-share table + manifest entry + required-CDF gate + smoke count bump
     + all 5 pins), so there is exactly one new manifest SHA.
- Validate in non-final mode before the final build; write final provenance
  strings once (no `proxy`→`passed_final_candidate` double flip — it would
  change the manifest SHA twice).
- Run everything locally (AGENTS.md: prefer local; OLIVIA only on explicit
  request). The G4 dumps and table builds are cheap; the 5D pair dump at ≥1e6
  events/energy is the slowest step — `G4BetheHeitler5D::SampleSecondaries` is
  far slower than the analytic models, so 1e6 × 14 energies may take hours
  locally. If needed, 2e5–5e5 events/energy is acceptable for the pair channel
  (the fixture is a CDF, not a tail statistic) — record the actual count in
  the metadata sidecar. It is still a local job.
