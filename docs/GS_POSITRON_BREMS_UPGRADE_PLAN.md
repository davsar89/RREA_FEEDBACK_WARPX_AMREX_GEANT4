# Upgrade Plan: Goudsmit–Saunderson Elastic Scattering + Positron-Specific Bremsstrahlung

Status: PLAN (2026-07). Implementation not started.
Audience: coding agents. Every phase lists exact files, functions, line anchors
(valid as of plan date — re-locate with grep if drifted), acceptance gates, and
the validation commands that must pass before the phase is considered done.

These are the two deferred physics upgrades documented as follow-ups in
`docs/SCATTERING_REVIEW_2026_07.md` (residual gaps, lines 133–165; follow-up
item #1 at line 212) and in the table-set contract
(`rrea_transport_tables/mc_tables/process_status.csv:14`,
`minimum_runtime_requirement = Goudsmit_Saunderson_Wentzel_or_validated_equivalent`).

---

## 0. Ground rules (read first)

- Run everything LOCALLY. Do not use OLIVIA. Watch RAM/CPU (see `AGENTS.md`).
- Geant4 10.7.4 is installed at `F:\GEANT4\geant4-v10.7.4-install`
  (data at `...\share\Geant4-10.7.4\data\`, includes `G4EMLOW7.13` with
  `msc_GS/` and `brem_SB/`). Use ONLY the installed headers/libs/data via
  small dump executables in `tools/geant4_reference_dump/`. Do NOT unpack or
  read the Geant4 source archive; all Geant4-derived numbers must come from
  runnable dump programs so they are reproducible.
- NO calibrated scale factors. The three transport scales
  (`hard_moller_mfp_scale`, `electron_collision_loss_scale`,
  `electron_scattering_theta_scale`) stay pinned at `1.0`; the loader aborts
  otherwise (`native_amrex_rrea/src/RreaInteractionTables.cpp:1698–1715`).
  The new GS model must be a physical model, not a tuned Gaussian.
- After ANY change to interaction tables or transport scattering code, rerun
  the full permanent harness (AGENTS.md):
  1. `python scripts/validate_rrea_scattering_vs_geant4_data.py`
  2. `python scripts/validate_rrea_scattering_vs_geant4_emcalc.py` (needs dump CSV)
  3. `python scripts/validate_rrea_elastic_highland_vs_references.py`
  4. `rrea_scattering_sampler_smoke` (build with `-DRREA_AMREX_BUILD_TESTS=ON`)
  5. `python scripts/validate_rrea_channel_rates_in_run.py`
- Table regeneration goes ONLY through
  `rrea_transport_tables/scripts/build_rrea_full_transport_tables.py`
  followed by the documented SHA repin cascade (Phase 6).
- `run_rrea_constant_field_density_check.py` defaults to the legacy v3
  manifest — always pass `--manifest` explicitly.
- Rebuild gotcha: after editing `native_amrex_rrea/warpx_overlay/Source/Rrea/*`,
  re-run `scripts/prepare_rrea_warpx_source.py`, then delete stale
  `CMakeFiles/lib_rz.dir/Source/Rrea/*.cpp.obj`, `lib/liblibwarpx.rz.*.a`,
  and `bin/warpx.rz*` before `ninja` (see AGENTS.md).
- RNG determinism: `RreaRng` channels are append-only. Never renumber
  existing entries in `native_amrex_rrea/.../RreaRng.H`. New physics gets
  NEW channel IDs appended after the current maximum.

---

## 1. Current state (what is being replaced)

### 1.1 Elastic scattering today
- Model: condensed-history Gaussian, Highland–Lynch–Dahl projected sigma with
  the 2026-07 `highland_log_argument_fix`, capped at 1 rad:
  `moliere_core_theta_rms_from_transport_mfp(...)`,
  `native_amrex_rrea/src/RreaInteractionTables.cpp:138–175`.
- Fed by first-transport-MFP tables `electron_transport_mfp_air.csv` /
  `positron_transport_mfp_air.csv` (byte-identical), where
  `lambda1 = (beta*p*c / 13.6 MeV)^2 * X0` (generator
  `generate_v4_final_candidate_tables.py:344–455`).
- Applied once per WarpX step as two independent Gaussian projected kicks:
  electrons `RreaParticleInteraction.cpp:1374–1419`, positrons `:2694–2735`,
  via `apply_transverse_kick` (`:278–291`) and `normal_from_uniforms` (`:519–524`),
  RNG channels `Electron/PositronScatterU1..U4`.
- The discrete Wentzel large-angle tail was removed in 2026-07 (D4,
  `docs/PHYSICS_FIX_2026_07.md:83–94`) because it double-counted the core;
  its tables (`*_wentzel_large_angle_mfp_air.csv`) are loaded but NOT applied.
- Known deficiency: G4 Goudsmit–Saunderson slab runs show 1.4–2.0% of exit
  angles beyond 3 sigma vs 0.27% for the Gaussian; the missing tail is worth
  ~20–25% in ln(M) near threshold, and review check T4 (avalanche length vs
  Coleman–Dwyer) is deliberately held RED until this upgrade lands.

### 1.2 Positron bremsstrahlung today
- Rate: `positron_bremsstrahlung_mfp_air.csv` = electron Seltzer–Berger rate
  × Geant4-measured suppression ratio R(E) from
  `source_data/geant4_positron_brems_suppression_air.csv`
  (`build_positron_brems_tables`, `generate_v4_final_candidate_tables.py:825–856`;
  ratio reader `:788–805`, clamped to [0.5, 1.0]).
- Photon-energy spectrum: positrons REUSE the electron CDF
  `brems_photon_energy_cdf_air` (`RreaParticleInteraction.cpp:2565`) and the
  shared analytic Tsai angle sampler (`:2584`). Documented as
  `brems_equivalence_policy: electron_Seltzer_Berger_rate_times_geant4_positron_suppression_ratio_same_photon_energy_CDF`.
- Deficiency: the e+ spectral SHAPE differs from e- (soft-photon enhancement
  is smaller, hard-tip κ→1 strongly suppressed because the residual positron
  has low β; Kim–Halbleib–Berger 1986). The shared CDF overestimates hard
  photons from positrons and mis-partitions soft radiative drag.
- Positron soft radiative drag currently = (ESTAR e- radiative total − discrete
  SB loss) × R(E) (`build_soft_radiative_tables`, `:859–917`).

---

## 2. Design decisions (make these first; recommended answers given)

### D1 — Manifest schema bump
Bump `schema_version` 4 → 5, `transport_model` →
`rrea_mc_pic_v5_gs_transport`, in the SAME table-set directory
`rrea_transport_tables/` (renaming the directory is
optional and NOT recommended — too many path pins). Rationale: the repo
convention is strict contracts (v4 forbade the old positron elastic proxies via
`OLD_PROXY_FILES`); schema 5 must:
- REQUIRE the new GS tables and the positron brems CDF (loader whitelist and
  required-table checks, `RreaInteractionTables.cpp` ~line 328 and
  1563–1658);
- FORBID runtime use of the Gaussian Highland kick as the primary model
  (keep `moliere_core_theta_rms_from_transport_mfp` for the audit-anchor
  accessor and legacy schema ≤4 support only);
- DROP the `*_wentzel_large_angle_mfp_air` tables from the required list
  (they were loaded-not-applied; schema 5 removes them from the manifest and
  adds them to the forbidden/old-proxy list);
- keep all three scale keys pinned `1.0` with the same abort-on-non-unity guard.
Legacy schema-3/4 runtime paths remain functional (do not delete v3/v4 code
branches; T4/regression baselines need them).

### D2 — GS model formulation
Implement the classic Goudsmit–Saunderson condensed-history angular
distribution, precomputed OFFLINE into inverse-CDF tables, sampled at runtime
by 2D interpolation. No Legendre summation at runtime.

- Single-scattering DCS: screened Rutherford (Wentzel) per element,
  `dσ/dΩ ∝ Z(Z+1) / (1 − cosθ + 2η)²`, with the Molière screening parameter
  `η(E, Z)`:
  `η = 1.13 · (χ0/2)²·(...)` — concretely use the standard form
  `η = (1.7e-5 · Z^(2/3) / (τ(τ+2))) · (1.13 + 3.76·(αZ/β)²)`
  with `τ = T/mec²` (this is the Geant4/Molière `screenZ`-style parameter).
  `Z(Z+1)` includes inelastic screening. Air mixture: number-fraction-weighted
  sum over Z = {6, 7, 8, 18} using the SAME dry-air composition as the SB air
  mixture (`source_data/seltzer_berger_bremx_air_mixture.csv` components /
  `nist_estar_air` mixture — read the composition from the existing generator,
  do not re-derive).
- GS coefficients: `G_l(E) = N_air Σ_i n_i ∫ (dσ_i/dΩ)(1 − P_l(cosθ)) dΩ`.
  For screened Rutherford these have a stable analytic/recursive form
  (Kawrakow-style recursion in l); alternatively evaluate numerically with
  Gauss–Legendre quadrature on a log-dense μ grid near μ=1. `G_1 = 1/λ1`
  (first transport MFP), `G_0 = 0`, total elastic rate `1/λ_el` from the DCS
  integral.
- Distribution after path s:
  `f(μ; E, s) = Σ_l (l + 1/2) · P_l(μ) · exp(−s·G_l)`.
  Truncate the series when `exp(−s·G_l)` < 1e-10 relative; for small
  `s/λ_el` the series needs l_max up to O(10^4) — this is offline Python cost
  only, acceptable.
- Small-collision-count regime: the GS series is ill-behaved / expensive when
  the expected number of elastic collisions `n = s/λ_el` is small. Use the
  standard hybrid:
  - if `n < N_FEW` (recommend `N_FEW = 10`): sample `K ~ Poisson(n)` and apply
    K independent single screened-Rutherford deflections. The single-scatter
    inverse CDF is analytic:
    `cosθ = 1 − 2η·u / (1 − u + η)` for `u ∈ [0,1)` (verify normalization when
    implementing). Cap K at a hard bound (e.g. 30) with the remainder folded
    into one GS-table draw at the residual path (or simply accept K≤30; at
    n<10 the probability of K>30 is ~1e-8).
  - else: one draw of the total deflection μ from the GS inverse-CDF table at
    (E, n), plus uniform azimuth.
  Decide the runtime `n` from `ds_m * density_ratio / lambda_el_stp(E)` with
  E evaluated at the same point in the step as the current code (after
  continuous drag, matching `RreaParticleInteraction.cpp:1374` placement).
- Energy across the step: keep the current single-evaluation-per-step scheme
  (same as Highland today). Document that path-averaged energy is a second-order
  refinement, out of scope.
- No lateral displacement modeling (same as today). Document explicitly.
- Positron treatment: screened Rutherford is charge-symmetric at this order;
  generate SEPARATE positron tables (`positron_gs_*`) whose content may
  initially be identical to the electron ones, mirroring the existing
  `positron_transport_mfp_air` pattern, so Mott/e+ corrections can be added
  later without a schema change. Record
  `positron_gs_policy: shared_screened_rutherford_no_mott_split` in the
  manifest.
- Mott correction: NOT included in v1 of this upgrade (the G4 GS model's Mott
  corrections change large-angle tails at the ~10–20% level for high-Z; for
  air Z≤18 the effect is small). Acceptance gates below are set against the
  actual G4 GS slab distributions and will confirm adequacy. If the tail-gate
  fails, escalate: add a Mott-ratio multiplicative correction to the DCS
  (decision point for the human, not silent tuning).

### D3 — Consistency between GS tables and the existing λ1 tables
The screened-Rutherford `G_1(E)` will NOT exactly match the current
Highland-derived `lambda1 = (βpc/13.6)²·X0`. Schema 5 makes the GS DCS the
single source of truth:
- `electron_transport_mfp_air.csv` / `positron_transport_mfp_air.csv` are
  REGENERATED from `1/G_1(E)` of the new DCS (keep the same CSV
  name/columns so downstream consumers and the theta-rms audit accessor keep
  working).
- Gate: the new `1/G_1` must agree with the old Highland λ1 within 25% for
  1–100 MeV (they are the same physics to within Molière-vs-Highland
  differences); a bigger discrepancy means a bug in `η` or the moment
  integral. Report the ratio curve in the build log.
- `electron_multiple_scattering_air.csv` (audit-anchor Highland coefficient)
  stays as-is, clearly labeled audit-only.

### D4 — Positron brems spectrum source
Get the e+/e- spectral shape ratio from the INSTALLED Geant4 by Monte Carlo
final-state sampling (no source archive, no protected-API calls):
- New dump `tools/geant4_reference_dump/g4_brems_spectrum_dump.cc`, modeled on
  `g4_msc_slab.cc` / `g4_reference_dump.cc` and built by the existing
  `CMakeLists.txt` pattern (add a conditional `add_executable` block).
- Setup: G4_AIR box, `G4EmStandardPhysics_option4` (uses `eBremSB` =
  G4SeltzerBergerModel below 1 GeV), primary e- and e+ at grid energies
  `{0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100} MeV`.
  Two acceptable implementations, pick the simpler that works:
  (a) stepping-action harvest: thin slab (≪ radiative length, e.g. 1e-4 X0),
      record every brems photon's `k/E_parent_at_emission` from first-step
      emissions only, kill after first interaction; or
  (b) call `G4VEmProcess`/process-level `PostStepDoIt` repeatedly on a frozen
      track (as `g4_reference_dump.cc` already does for other channels — reuse
      its infrastructure if it samples final states; check that file first).
  Statistics: ≥ 2e6 sampled brems events per (species, energy) point;
  histogram κ = k/E in 64 log-spaced bins over [0.01, 1.0].
  Set the gamma production cut so the discrete channel covers κ ≥ 0.01
  (below the repo's 0.05 discrete cutoff, to give margin for the soft-drag
  consistency check).
- Output: `tools/geant4_reference_dump` writes
  `g4_brems_spectrum_air_electron.csv` and `g4_brems_spectrum_air_positron.csv`
  (columns: `primary_energy_MeV, kappa_lo, kappa_hi, dN_dlnkappa_per_event,
  stat_rel_err`), plus a metadata JSON (Geant4 version, physics list, cuts,
  event counts, SHA of the executable source). Copy the CSVs + metadata into
  `rrea_transport_tables/source_data/` with SHA pins,
  following the existing `geant4_positron_brems_suppression_air.csv` +
  `_metadata.json` pattern (that file's generator provenance block is the
  template; see `docs/PHOTON_GEANT4_MIGRATION_PLAN.md:213–220`).
- Table construction: positron DCS(E, κ) = electron SB mixture DCS(E, κ) ×
  ρ(E, κ), where ρ = smoothed (log-κ, log-E bilinear on bin centers, clamped
  to [0, 1.2]) ratio of the two dump histograms. The e- dump histogram vs the
  repo SB DCS is itself a validation gate (see V-B2) — it certifies that the
  dump geometry/cuts are understood before trusting the e+ ratio.
  Enforce endpoint physics: ρ(E, κ→1) → 0 (positron tip suppression); if the
  binned ratio at the last bin is statistically noisy, extrapolate with an
  exponential-in-(1−κ) fit anchored on the last 5 bins.
- Rate self-consistency: `∫_{0.05}^{1} positron DCS dκ` converted to an MFP
  must match the existing `positron_bremsstrahlung_mfp_air.csv` (built from
  R(E)) within 3% for 0.1–100 MeV. Then RETIRE the R(E) path: schema 5 builds
  `positron_bremsstrahlung_mfp_air.csv` directly from the new positron DCS
  integral (single source of truth), and keeps
  `geant4_positron_brems_suppression_air.csv` only as a cross-check input in
  the validator.
- Angle sampler: positrons keep the shared analytic Tsai mixture
  (`SampleBremsstrahlungCosTheta`); e+/e- angular differences are far below
  current fidelity. Record `positron_brems_angle_policy: shared_tsai` in the
  manifest.

---

## 3. Phase plan

### Phase 0 — Baseline capture (half day)
1. `git status` clean start; create a working branch
   `physics/gs-elastic-positron-brems`.
2. Run the full 5-item validation harness (Section 0) and archive reports
   (`tmp/scattering_validation/*.json`, smoke stdout) as the pre-upgrade
   baseline under `tmp/gs_upgrade_baseline/`.
3. Run one short local reference simulation for later regression diffing:
   `python run_rrea_constant_field_density_check.py --manifest
   rrea_transport_tables/manifest.json`
   (plus whatever standard args the channel-rate validator uses — see
   `scripts/validate_rrea_channel_rates_in_run.py:92–94`). Keep
   `rrea_reduced.csv` + summary JSON only.

### Phase 1 — Geant4 reference dumps (1–2 days)
All builds/runs local, against `F:\GEANT4\geant4-v10.7.4-install`. Use
`tools/geant4_reference_dump/run_dump.ps1` as the environment/setup template
(it records the working CMake configure + data-dir env pattern for this
machine).

1. **GS slab references (extend coverage).** `g4_msc_slab.cc` already exists
   and produces `tmp/scattering_validation/msc_slab_*.csv` for the elastic
   validator's Part 2. Extend the run matrix (do not change the file format):
   energies `{0.1, 0.3, 1, 3, 10, 30} MeV` × slab thicknesses giving
   `s/λ_el ≈ {30, 300, 3000}` (compute λ_el from the new Python module in
   Phase 2 to pick thicknesses; provisional values fine), ≥ 1e6 primaries per
   point, BOTH e- and e+ primaries (add a `--particle e+` option to
   `g4_msc_slab.cc` if not present). These are the primary acceptance data for
   the GS sampler (core width AND tail fraction AND full-distribution
   comparison).
2. **Few-collision references.** Add thin-slab points with
   `s/λ_el ≈ {1, 3, 10}` at 1 and 10 MeV to validate the Poisson/single-scatter
   hybrid branch. Note: at such thin slabs G4's own condensed-history model is
   also approximate — treat these as consistency indicators (loose gate),
   not strict truth.
3. **Positron brems spectrum dump.** Implement
   `g4_brems_spectrum_dump.cc` per D4, add to
   `tools/geant4_reference_dump/CMakeLists.txt` (same conditional pattern as
   lines 19–32), build, run, produce the two spectrum CSVs + metadata JSON.
4. Copy the new CSVs + metadata into the table set's `source_data/` with
   SHA256 recorded in the metadata JSONs.

Deliverables: new dump sources committed; CSVs in `source_data/`;
`tmp/scattering_validation/msc_slab_*.csv` regenerated.

### Phase 2 — Offline table generation (2–4 days)
All in `rrea_transport_tables/scripts/`.

1. **New module** `gs_elastic_model.py` (importable by both the generator and
   the validators — mirror how `runtime_reference_samplers.py` is shared):
   - air composition loader (reuse the generator's existing mixture constants);
   - `eta(E, Z)` Molière screening parameter;
   - `elastic_mfp_stp(E)`, `transport_mfp_stp(E)` (= 1/G_1), `G_l(E, lmax)`
     via the screened-Rutherford recursion (with a brute-force quadrature
     cross-check function used in unit tests);
   - `gs_pdf(mu, E, n)` Legendre summation with adaptive l_max and
     numerical-stability guards (use log-sum or Clenshaw recurrence for P_l;
     assert non-negativity after smoothing — tiny negative ringing near μ=−1
     may be clipped to 0 and renormalized, record the clipped mass, gate < 1e-4);
   - `gs_inverse_cdf(E, n, u_nodes)` returning μ at fixed CDF nodes;
   - `single_scatter_inverse_cdf(u, E)` analytic screened-Rutherford draw
     (shared spec for the C++ few-collision branch).
   Unit tests (pytest or a `__main__` self-test, keep with the table set):
   - `⟨P_l(μ)⟩` over 1e6 samples from the tabulated inverse CDF equals
     `exp(−n·G_l/G_ref)` for l = 1, 2, 3 within 3·stat-err (this is the exact
     GS moment identity — the strongest possible internal test);
   - recursion vs quadrature agreement for G_l to 1e-6 rel.
2. **New generator stage** `build_gs_elastic_tables(source_data, mc_tables)` in
   `generate_v4_final_candidate_tables.py`:
   - Energy grid: same log grid as existing transport tables (1 keV–1 GeV,
     reuse the ESTAR-extended grid from `build_positron_transport_tables`).
   - Path grid: `n = s/λ_el` log-spaced, 48 points over [10, 1e5]
     (below n=10 the runtime uses the analytic few-collision branch; above
     1e5 the distribution is isotropic — store an `isotropic_above_n` manifest
     key instead of extending the grid).
   - CDF nodes: 128 fixed u-nodes, dense near u=1 (tail resolution), storing μ.
   - Output CSVs (long format matching the existing conditional-CDF group
     layout used by `brems_photon_energy_cdf_air.csv` — inspect that file and
     the loader's CDF-group reader before writing anything):
     - `electron_gs_angle_cdf_air.csv`, `positron_gs_angle_cdf_air.csv`
       (columns: `primary_energy_eV, path_over_elastic_mfp, cdf, cos_theta`) —
       NOTE this is a 2D conditional CDF (energy × path) while the existing
       group reader is 1D-conditional (energy only). Extend the loader's CDF
       group structure to support one extra conditioning axis, or store one
       CDF group per path-node with an index table — prefer extending the
       reader (cleaner), see Phase 3.
     - `electron_elastic_mfp_air.csv`, `positron_elastic_mfp_air.csv`
       (`primary_energy_eV, elastic_mfp_m_stp, screening_eta,
       transport_mfp_m_stp`) — screening η is needed at runtime by the
       few-collision analytic sampler.
   - Regenerate `electron_transport_mfp_air.csv` /
     `positron_transport_mfp_air.csv` from `1/G_1` (D3) with the ≤25%
     old-vs-new gate logged.
   - Do NOT emit the Wentzel large-angle tables anymore; add their filenames to
     `OLD_PROXY_FILES` so a stale copy aborts the build.
3. **New generator stage** `build_positron_brems_spectrum_tables(...)`:
   - Read the two dump histograms; build ρ(E, κ); positron DCS = e- SB DCS × ρ;
   - `positron_brems_photon_energy_cdf_air.csv` (same layout as the electron
     CDF table, κ ≥ 0.05 discrete region, same extra low-κ node treatment as
     `build_brems_tables:643–785`);
   - `positron_bremsstrahlung_mfp_air.csv` rebuilt from the DCS integral
     (dense 2000-node log-κ grid, same S4b discretization method as the
     electron path — copy that integration code, do not reinvent);
   - internal gate vs R(E)-based rate ≤3% (D4), abort build on failure;
   - update `build_soft_radiative_tables` positron branch: soft drag =
     positron radiative total − NEW discrete positron SB loss. For the
     positron radiative TOTAL, keep the current anchor (ESTAR e- radiative ×
     R(E) at the total level is retired; instead integrate the new positron
     DCS over the full κ range [0,1] — extrapolating below the dump's κ=0.01
     with the electron shape — OR keep the existing R(E)-scaled total and
     document; choose whichever passes emcalc E5 within its existing gate,
     preferring the DCS-integral route, and record the choice in the manifest).
4. **Build-script wiring** in `build_rrea_full_transport_tables.py`
   `main()` (lines 483–510): insert `build_gs_elastic_tables` after the
   transport stage and `build_positron_brems_spectrum_tables` right after
   `build_positron_brems_tables` (which shrinks to a cross-check or is folded
   in); extend `validate_outputs`; update `write_repo_manifest()`:
   - `schema_version: 5`, `transport_model: rrea_mc_pic_v5_gs_transport`;
   - `table_entry(...)` items for the 5 new CSVs (fresh SHA pins, lines ~310);
   - new `runtime_contracts`: `elastic_model: goudsmit_saunderson_hybrid`
     with `few_collision_threshold_n: 10`, `isotropic_above_n: 1e5`,
     `positron_gs_policy`, `positron_brems_spectrum_policy:
     electron_SB_times_geant4_e+_e-_MC_ratio`, `positron_brems_angle_policy:
     shared_tsai`;
   - remove Wentzel table entries; keep scales pinned 1.0.
5. Update the table-set-local validator
   (`scripts/validate_rrea_full_transport_tables.py`): new checks
   `check_gs_angle_cdf` (monotonicity, μ∈[−1,1], moment identity spot checks
   against `gs_elastic_model.py`), `check_positron_brems_cdf`,
   `check_positron_brems_rate_vs_suppression_csv`.
6. Run the build script; run the table-set validator; do NOT yet repin
   downstream (Phase 6).

### Phase 3 — Runtime C++ (3–5 days)

#### 3.1 `native_amrex_rrea` library
`include/rrea/RreaInteractionTables.H` + `src/RreaInteractionTables.cpp`:
1. Loader: accept `schema_version == 5`; new required-table names
   (whitelist ~line 328; required checks 1563–1658):
   `electron_gs_angle_cdf_air`, `positron_gs_angle_cdf_air`,
   `electron_elastic_mfp_air`, `positron_elastic_mfp_air`,
   `positron_brems_photon_energy_cdf_air`. On schema 5, Wentzel tables are
   forbidden (presence → abort, matching the `old_positron_elastic_proxy_forbidden`
   pattern). Schema ≤4 loading must remain byte-for-byte unaffected.
2. Extend the conditional-CDF group reader to a two-axis conditioning
   (energy × path) for the GS tables, with bilinear interpolation in
   (log E, log n) of μ at fixed u-nodes. Keep the existing 1D groups untouched.
3. New public methods (device-callable where the existing samplers are):
   - `ElectronElasticMeanFreePath(E, density_ratio)` /
     `PositronElasticMeanFreePath(...)`;
   - `ElectronScreeningEta(E)` / `PositronScreeningEta(E)`;
   - `SampleGsCosTheta(species, E_eV, n, u)` — inverse-CDF draw with clamping
     to the [n_min, isotropic_above_n] grid (n above → sample isotropic μ);
   - `SampleSingleElasticCosTheta(species, E_eV, u)` — analytic screened
     Rutherford (must match `gs_elastic_model.single_scatter_inverse_cdf`
     bit-for-bit in formula);
   - `SamplePositronBremsstrahlungPhotonEnergy(E_eV, u)`;
   - `GsFewCollisionThreshold()`, `GsIsotropicAboveN()` (manifest-fed).
4. Keep `ElectronMultipleScatteringThetaRms` working for schema ≤4 and as the
   audit anchor (`validate_rrea_amrex_final_requirements.py` greps for the
   symbol, line ~339 — do not remove it).

#### 3.2 Transport loop
`native_amrex_rrea/warpx_overlay/Source/Rrea/RreaParticleInteraction.cpp`:
1. New helper `apply_polar_deflection(dir_x, dir_y, dir_z, cos_theta, phi)`
   rotating the direction by (θ, φ) about itself — reuse the existing
   cone-direction math used for brems photons (~line 1326) rather than writing
   a new rotation.
2. Electron elastic block (replace 1374–1419 under `schema >= 5`, keep the old
   branch verbatim for schema ≤4):
   ```
   n = ds_m * density_ratio / lambda_el_stp(E)
   if (n <= 0) skip
   else if (n < threshold): K ~ Poisson(n)  [inverse-transform Poisson using
        one uniform + loop, K capped at 30]; apply K single-scatter deflections,
        each with (cosθ from analytic CDF, φ uniform)
   else: one GS draw (cosθ from table, φ uniform), isotropic if n > n_iso
   ```
   RNG: new channels appended in `RreaRng.H` after the current max:
   `ElectronGsU1..U3`, `PositronGsU1..U3`, plus for the few-collision loop use
   the existing per-subcycle key structure with the loop index in the
   `subcycle`-style field IF free, otherwise add `ElectronGsLoopU1/U2`
   channels keyed by (step, k-index) — study `RreaRngKey` first; the hard
   requirement is: deterministic, no reuse of a (key,channel) pair, old
   channels' streams unchanged. The never-used `Electron/PositronWentzelTail*`
   channels (82–87) may be repurposed ONLY by renaming without renumbering,
   and only if documented in the fix note.
3. Positron elastic block: same replacement at 2694–2735. Also fix the known
   asymmetry: route `DebugSensitivityScale(...electron_scattering_theta)` (the
   sensitivity study knob) so it scales the sampled deflection angle for BOTH
   species under schema 5 (apply as θ → scale·θ on the sampled polar angle;
   document that this is a sensitivity-only path).
4. Positron brems event (~2549–2633): under schema 5, replace the
   `SampleBremsstrahlungPhotonEnergy` call at line 2565 with
   `SamplePositronBremsstrahlungPhotonEnergy`. Angle call at 2584 unchanged.
5. Subcycling: positron schema-4 subcycle budget (lines 2320–2352) is based on
   Bhabha/brems/annihilation taus — unchanged. Electron budget unchanged.
   The elastic kick stays once-per-step (GS is valid for any n; that is the
   point of the model).
6. Fix-token comments: tag the new blocks `gs_elastic_upgrade_fix` and
   `positron_brems_spectrum_fix` (the requirements validator pins fix tokens —
   add these tokens to its pin list in Phase 6).

#### 3.3 Smoke tests
`native_amrex_rrea/src/RreaScatteringSamplerSmoke.cpp` (+ the
tables smoke):
- GS CDF monotonicity and range at grid corners;
- moment identity: sampled `⟨P_1⟩, ⟨P_2⟩` at (1 MeV, n=50) and (10 MeV, n=500)
  vs `exp(−n·G_l·λ_el)` from a small fixture CSV emitted by
  `gs_elastic_model.py` (pattern: the brems fine-CDF fixture consumed today);
- few-collision branch: at n=3, sampled `⟨1−μ⟩` vs `1 − exp(−n·(1−⟨μ⟩_1))`
  analytic expectation;
- positron brems CDF endpoints, mean κ vs fixture, and
  `mean κ(e+) < mean κ(e-)` at every grid energy (physics sanity);
- keep all existing cases passing byte-identically for a schema-4 manifest.
- `RreaInteractionTablesSmoke.cpp`: add a schema-5 load test (required
  tables present, Wentzel forbidden, scales 1.0).

### Phase 4 — Validation harness (2–3 days)
1. **New** `scripts/validate_rrea_gs_vs_geant4_slab.py`:
   - Part 1 (always): pure-Python check — sample 1e6 deflections per
     (E, n) from the TABLE CSVs (reimplement the runtime interpolation
     exactly, like the Highland validator reimplements the runtime formula)
     and verify the GS moment identity (gate ≤ 3·stat-err) and agreement with
     direct `gs_pdf` integration (KS distance ≤ 0.005).
   - Part 2 (if `tmp/scattering_validation/msc_slab_*.csv` exist): full
     exit-angle distribution comparison vs the G4 GS slab runs:
     - core sigma ratio gate ≤ 0.10 (tighter than today's 0.20);
     - tail fraction beyond 3σ_core: repo within [0.5×, 2.0×] of G4
       (today: 0.27% vs 1.4–2.0% — this gate is the whole point of the
       upgrade);
     - projected-angle distribution chi²/dof ≤ 3 over bins with ≥100 counts.
     - e+ slabs compared against positron tables with the same gates.
   - Writes `tmp/scattering_validation/gs_report.json`.
2. **Update** `scripts/validate_rrea_elastic_highland_vs_references.py`:
   keep as-is for the audit-anchor formula (Part 1) and change Part 2's role to
   informational when the manifest is schema 5 (the GS validator supersedes
   it); print a pointer to the new script.
3. **Extend** `scripts/validate_rrea_scattering_vs_geant4_emcalc.py`:
   E6/E7 unchanged (rates); confirm E7 still ≤ its gate with the DCS-integral
   rate. Add stage E9: positron brems tabulated CDF vs the dump histogram
   (per-energy chi², gate ≤ 3/dof), and electron-side dump-vs-repo-SB shape
   check (V-B2 certification of the dump itself, gate ≤ 5% bin-wise where
   stat-err < 1%).
4. **Extend** `scripts/validate_rrea_channel_rates_in_run.py`: no change
   required for elastic (no discrete counter), but pass a schema-5 manifest
   and confirm Moller/brems in-run gates still pass.
5. **T4 rerun**: rerun the avalanche-length-vs-Coleman–Dwyer check from
   `docs/SCATTERING_REVIEW_2026_07.md` (locate its driver in that doc /
   scripts; it was held RED pending this upgrade). Expected: avalanche length
   moves toward the Coleman–Dwyer fit as the large-angle tail lengthens path
   curvature. Whatever the outcome, record numbers; flipping T4 GREEN needs
   agreement within the tolerance stated in the review doc, and is the
   headline acceptance result of Part A.
6. Local end-to-end RREA run (same config as Phase 0 step 3, schema-5
   manifest): compare multiplication rate / ion-pair totals vs baseline; a
   change is EXPECTED (that is the physics being fixed) — quantify and record
   ln(M) shift; sanity gate: no NaNs, energy bookkeeping closure unchanged,
   runtime per step within 1.5× of baseline (GS lookup is O(1); the Poisson
   branch only triggers for large λ_el i.e. high energy where n is small).

### Phase 5 — Rebuild and full harness (1 day)
1. `python scripts/prepare_rrea_warpx_source.py`; force-clean the RREA
   objects (AGENTS.md recipe); `ninja`.
2. Rebuild `native_amrex_rrea` tests with `-DRREA_AMREX_BUILD_TESTS=ON`;
   run both smokes against the schema-5 manifest AND a preserved schema-4
   manifest copy (legacy path regression).
3. Run the full 5-item harness + the new GS validator + T4.

### Phase 6 — SHA repin cascade + docs (1 day)
Follow `docs/SCATTERING_REVIEW_2026_07.md:167–189` exactly:
1. `write_inventory()` output: `inventory.sha256.json`, `SHA256SUMS.txt`
   (LF-normalization note in the review doc).
2. Repin `final_selected_physics_manifest.json`,
   `amrex_candidate_templates/` pins, and the pins + fix-token +
   symbol checks in `scripts/validate_rrea_amrex_final_requirements.py`
   (add `gs_elastic_upgrade_fix`, `positron_brems_spectrum_fix` tokens and the
   `SampleGsCosTheta` symbol check).
3. Note in the fix doc that old checkpoints will restart-abort on the SHA
   change — intended behavior.
4. `mc_tables/process_status.csv`: change `elastic_multiple_scattering` status
   from `engineering_sanity_only_not_final_low_energy_transport` to the final
   GS status; update the brems row for the positron spectrum.
5. New doc `docs/PHYSICS_UPGRADE_GS_POSITRON_BREMS_2026_07.md` recording:
   model equations, screening parameter, grids, gates, measured validation
   numbers, T4 outcome, ln(M) shift, and the explicit non-goals (no lateral
   displacement, no Mott split, shared Tsai angle for e+).
6. Update `docs/SCATTERING_REVIEW_2026_07.md` residual-gaps section and
   AGENTS.md harness list (add the new GS validator to the mandatory rerun
   list).

---

## 4. Acceptance criteria (summary)

Part A (GS elastic):
- A1: GS moment identity `⟨P_l⟩ = exp(−n G_l λ_el)` holds for sampled tables
  (l=1,2,3) within 3·stat-err at all tested grid points.
- A2: vs G4 GS slab data — core σ ratio ≤ 10%; >3σ tail fraction within
  [0.5×, 2.0×] of G4; χ²/dof ≤ 3; for BOTH e- and e+.
- A3: new `1/G_1` transport MFP within 25% of old Highland λ1 (1–100 MeV),
  ratio curve logged.
- A4: T4 avalanche-length check rerun and documented (target: GREEN).
- A5: schema-4 legacy path byte-identical behavior (old smoke outputs
  unchanged); all pre-existing harness items still pass.

Part B (positron brems):
- B1: DCS-integral positron rate vs R(E)-based rate ≤ 3% (0.1–100 MeV);
  emcalc E7 still within its gate.
- B2: electron-side dump histogram vs repo SB shape ≤ 5% where stat-err < 1%
  (dump certification).
- B3: tabulated e+ CDF vs e+ dump histogram: per-energy χ²/dof ≤ 3;
  `⟨κ⟩(e+) < ⟨κ⟩(e-)` everywhere.
- B4: emcalc E5 (e+ dE/dx) still passes with the updated soft radiative drag.

Global:
- G1: full 5-item permanent harness + both smokes pass on schema 5.
- G2: end-to-end run stable, per-step cost ≤ 1.5× baseline, ln(M) shift
  quantified and documented.
- G3: SHA cascade complete; requirements validator green with new pins.

---

## 5. Risks and fallbacks

- GS series stability at large l / small n: mitigated by the hybrid
  few-collision branch and offline-only summation; if ringing persists near
  μ=−1, increase quadrature density and clip+renormalize (gate < 1e-4 mass).
- Screened-Rutherford tail vs reality for Z=18 (Ar, 1% of air): if A2's tail
  gate fails, escalate to adding a Mott-correction ratio (decision point —
  do NOT tune a scale factor).
- Dump statistics for the e+ tip (κ→1): heavily suppressed → noisy last bins;
  handled by the anchored exponential extrapolation; if B3 fails only in the
  last bin, widen that bin.
- 2D CDF loader extension is the largest pure-software risk; if extending the
  group reader proves invasive, the fallback layout is one 1D CDF group per
  path node + runtime interpolation across groups (uglier, equivalent).
- Poisson loop and counter RNG: variable draw counts must not desynchronize
  existing streams — new channels only, and the loop index must enter the key.
  Add a smoke asserting stream reproducibility across two identical runs.

## 6. Estimated effort

~10–16 agent-days: Phase 1 (1–2), Phase 2 (2–4), Phase 3 (3–5), Phase 4 (2–3),
Phases 5–6 (2). Phases 1 and 2.1 (Python GS module) can proceed in parallel.
