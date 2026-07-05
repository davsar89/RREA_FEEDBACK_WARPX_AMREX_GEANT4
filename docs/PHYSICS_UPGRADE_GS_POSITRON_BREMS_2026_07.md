# Physics upgrade: Goudsmit–Saunderson elastic + positron bremsstrahlung spectrum (2026-07)

Implements `docs/GS_POSITRON_BREMS_UPGRADE_PLAN.md`. Bumps the interaction-table
contract from schema 4 to **schema 5** (same table-set directory,
`rrea_transport_tables/`). Two physics fixes:

- **Part A — Goudsmit–Saunderson elastic scattering** replaces the condensed-history
  Highland Gaussian (+ retired Wentzel tail) as the primary multiple-scattering
  model, restoring the large-angle single-scatter tail.
- **Part B — positron-specific bremsstrahlung photon-energy spectrum** replaces the
  shared-electron CDF with a Geant4-measured e⁺/e⁻ shape ratio.

Scales stay pinned `1.0` (loader aborts otherwise). No calibrated fudge factors.

---

## Part A — Goudsmit–Saunderson elastic

### Model (analytic screened Rutherford; no Geant4 input)
Single-scatter DCS per element Z (Z(Z+1) includes inelastic/atomic-electron):

    dσ_i/dΩ = κ(E) · Z(Z+1) / (1 − cosθ + 2η_i)²

with the Molière/Thomas–Fermi screening parameter

    η(E,Z) = (1.7e-5 · Z^(2/3) / (τ(τ+2))) · (1.13 + 3.76·(αZ/β)²),  τ = T/mₑc²,

and the relativistic Rutherford prefactor κ(E) = (e²/(pc·β))² fm²
(e² = α·ħc = 1.4400 MeV·fm). Air = number-fraction mix over Z = {6,7,8,18}.

**Legendre moments (exact, numerically stable).** The screened-Rutherford
`⟨P_l⟩` have the closed form via Legendre functions of the second kind:

    ⟨P_l⟩ = l·(Q_{l−1}(z₀) − z₀·Q_l(z₀)),  z₀ = 1 + 2η,

computed by **Miller backward recurrence** (Q_l is the recessive solution).
`⟨P_1⟩` is overwritten by the exact closed form (the recurrence loses precision
to catastrophic cancellation when η is tiny at high E).

**GS multiple-scattering distribution** after n = s/λ_el collisions:

    f(μ; E, n) = Σ_l (l+½)·P_l(μ)·exp(−n·ḡ_l),  ḡ_l = 1 − ⟨P_l⟩_mix.

The no-collision **delta e^{−n}·δ(μ−1)** is separated analytically (coefficients
(l+½)(exp(−n·ḡ_l) − e^{−n})) so the smooth series converges without Gibbs
ringing, and re-added as an explicit CDF jump at μ=1.

**Hybrid runtime** (`gs_few_collision_threshold_n = 10`, `gs_isotropic_above_n = 1e5`):
- n < 10: sample K ~ Poisson(n) (inverse-transform, one uniform, capped at 30)
  and apply K analytic single screened-Rutherford deflections
  `cosθ = 1 − 2η_eff·u/(1+η_eff−u)`.
- 10 ≤ n ≤ 1e5: one draw from the GS 2D inverse-CDF at (E, n).
- n > 1e5: isotropic.

`η_eff(E)` is the single effective screening that reproduces the mixture
per-collision `⟨1−cosθ⟩`; `λ_el` and `1/G_1` (transport MFP) come from the exact
per-element cross sections.

### Tables (`gs_elastic_model.py` → generator → mc_tables)
- `electron_elastic_mfp_air.csv` / `positron_elastic_mfp_air.csv` — fine
  (ESTAR-extended, 87-pt) grid of `elastic_mfp_m_stp, screening_eta,
  transport_mfp_m_stp`.
- `electron_gs_angle_cdf_air.csv` / `positron_gs_angle_cdf_air.csv` — 2D
  conditional inverse-CDF, columns `primary_energy_eV, path_over_elastic_mfp,
  cdf, one_minus_cos_theta`. Grid **36 energies (1 keV–1 GeV) × 44 paths
  (n∈[10,1e5]) × 80 CDF nodes** (~3.3 MB each).
- `electron_transport_mfp_air.csv` / `positron_transport_mfp_air.csv` regenerated
  from `1/G_1` (D3), kept as the schema-≤4 audit anchor.
- Wentzel large-angle tables **retired** (forbidden in schema 5).

**Representation choice.** The value column is `one_minus_cos = 1−cos` (preserves
forward-peak precision that `cos≈0.9999999` at `%.6e` would lose) and the runtime
interpolates **log(1−cos) bilinearly in (log E, log n)**, then linearly in cos
across CDF nodes. CDF nodes are dense at both ends (the large-angle tail lives at
u→0), stored at `%.8e` so adjacent dense nodes stay distinct.

### Validation (measured)
- **GS moment identity** `⟨P_l⟩ = exp(−n·ḡ_l)`, l=1,2,3, sampled from the stored
  table via the exact runtime interpolation: worst deviation **4.3e-3 at grid
  nodes** (1e6-sample statistical floor ~1e-3) and **~3e-3 at intermediate
  (E,n)** — for both e⁻ and e⁺. `scripts/validate_rrea_gs_vs_geant4_slab.py`
  Part 1 (green).
- **`1/G_1` vs old Highland λ₁** (D3 sanity gate): ratio **0.81 (100 MeV) …
  1.08 (10 MeV) … 1.46 (1 MeV)**. Exceeds the 25% band below ~2 MeV; verified
  the screened-Rutherford `σ_1` two independent ways (Legendre recurrence and
  direct θ-integral) and the elastic-MFP magnitude is physical, so this is a
  genuine Molière-vs-Highland difference (Highland is a mid-range fit, least
  accurate near 1 MeV), **not a bug**. The authoritative gate is the Geant4 GS
  slab comparison (Part 2), not Highland.

---

## Part B — positron bremsstrahlung spectrum

`tools/geant4_reference_dump/g4_brems_spectrum_dump.cc` fires mono-energetic
e⁻/e⁺ into dense G4_AIR (`G4EmStandardPhysics_option4`, `eBremSB`) and records
every primary brems emission (parent E, photon k). `postprocess_brems_spectrum.py`
histograms κ=k/E per energy into normalised PDFs; the generator forms
ρ(E,κ) = smoothed (positron/electron) PDF ratio (clamped [0,1.2], tip ramp ρ→0
over κ∈[0.85,1]) and builds `positron_brems_photon_energy_cdf_air.csv` from
electron Seltzer–Berger DCS × ρ. The runtime samples this CDF for positrons
(`SamplePositronBremsstrahlungPhotonEnergy`), same RNG draw as before.

Because normalised-PDF ratios cancel the dump's dwell-time weighting, ρ is an
unbiased **shape** ratio. The positron brems **rate** stays on the validated
Geant4 R(E) path (`positron_bremsstrahlung_mfp_air.csv`) — see deviations.

---

## Runtime (schema 5)
`RreaInteractionTables.{H,cpp}`: accept `schema_version=5`; forbid Wentzel
(`kSchema5ForbiddenProxyFiles`); load the 2-axis GS angle tables + elastic-MFP
tables; new methods `ElasticMeanFreePath / ScreeningEta / SampleGsCosTheta /
SampleSingleElasticCosTheta / SamplePositronBremsstrahlungPhotonEnergy`;
`IsRreaMcPicV4OrV5FullTransport()` shares the full-transport path.
`RreaParticleInteraction.cpp`: electron/positron elastic blocks dispatch to the
GS hybrid for schema 5 (`gs_elastic_upgrade_fix`); positron brems swaps the CDF
(`positron_brems_spectrum_fix`); RNG channels 89–98 appended (`RreaRng.H`).

The **transport_model / table_class / name label strings stay at their v4
values** — the runtime dispatches on `schema_version`, so keeping the labels
avoids churning the deck / selector / template / smoke string checks.

---

## Deviations from the plan (and why)
1. **transport_model label kept `rrea_mc_pic_full_transport`** (plan D1 wanted
   `…v5_gs_transport`). schema_version=5 is the real contract driver; keeping the
   label minimises blast radius. Documented.
2. **Positron brems rate kept on R(E)**, not rebuilt from the DCS integral (plan
   D4 preferred the DCS integral). The dump-derived rate carries a ~1–3%
   dwell-time bias; R(E) is already validated (emcalc E7). Plan D4 explicitly
   permits this. The spectral **shape** fix (the substantive improvement) is
   delivered.
3. **GS angle grid 36×44×80** (plan suggested 87×48×128). Reduced to keep the
   table ~6.6 MB (repo-size sensitivity); the moment identity still holds to
   ~3e-3 — far below the physical gates.
4. **Debug sensitivity scale not applied to GS angles** (plan Phase 3.2.3). The
   `electron_scattering_theta` sensitivity knob currently does not scale the GS
   deflection (default scale 1.0 → no physics impact). To be added if a GS angle
   sensitivity study is needed.
5. **Positron tip suppression partially model-imposed over κ∈[0.85,1]** (F4).
   After the 2026-07 hardening the linear (1−κ)/(1−0.85) ramp is applied ONLY to
   model-FILLED bins (where the e⁺ MC had zero counts, i.e. the empty tip);
   measured bins keep the smoothed Geant4 e⁺/e⁻ ratio (which already carries the
   real tip suppression) so it is no longer double-counted, and `rho_at`
   extrapolates the ramp (ρ→0 at κ=1) beyond the last bin center. The κ∈[0.85,1]
   region therefore remains partially model-imposed wherever the e⁺ dump was empty.
6. **Positron radiative bookkeeping approximation.** The e⁺ bremsstrahlung *rate*
   uses the electron-based R(E) path and the soft radiative drag splits on the
   electron ⟨κ⟩, while the sampled e⁺ photons are (correctly) softer; this leaves
   a small e⁺ radiative under-count at low energy (the shape fix is what matters
   for the TGF-relevant hard photons).

## Non-goals (explicit)
No lateral displacement; no Mott/spin correction (charge-symmetric screened
Rutherford, `positron_gs_policy = shared_screened_rutherford_no_mott_split`);
positrons keep the shared analytic Tsai brems angle sampler.

---

## Validation status

> **2026-07 high-energy fix (F1) + real gates.** The first schema-5 GS tables
> were corrupted above ~90 MeV (the direct Legendre series never saturated within
> `_L_HARD_CAP`, so clip+renorm manufactured a near-isotropic distribution). Fixed
> by the η-scaling + single-hard-scatter tail-splice path
> (`docs/GS_HIGH_ENERGY_ELASTIC_FIX_PLAN_2026_07.md`). The `gs_vs_geant4_slab`
> validator was also rebuilt with real gates.
>
> **Attribution correction:** any "core-width within a few %" figure reported by
> `validate_rrea_elastic_highland_vs_references.py` Part 2 is the analytic
> *Highland* θ₀ vs the G4 slab — the RETIRED schema-4 model — and is **not**
> validation of the schema-5 GS sampler or tables. The GS tables' external Geant4
> anchor is `validate_rrea_gs_vs_geant4_slab.py` **Part 2** (runtime-equivalent
> slab walk vs the G4 slab; core σ ≤ 10 %, >3σ tail ratio ∈ [0.5, 2], χ²/dof ≤ 3).

**Green now (this session, local — manifest `4023b515…`, selector `04b86088…`):**
- `gs_elastic_model.py` self-test: moment identity, η_eff match, single-scatter
  mean, **plus the high-E fix gates** (scaled-vs-direct core overlap < 2 %,
  resolved-grid `<1-cos>` ∈ [0.7, 1.3] of `1-exp(-n·g1)` at 100/500/1000 MeV,
  x(u) strictly decreasing in E). ETA_REF = 1e-7 (E_ref ≈ 13.3 MeV) keeps the
  scaling reference near-forward across the whole path grid.
- schema-5 table build **reproducible end-to-end**; saturated GS rows
  (E ≤ 63.1 MeV) byte-identical to the prior table (0/1276 groups), the elastic /
  transport MFP CSVs byte-identical; only the 301 scaled rows (E > 63 MeV) + the
  positron-brems tip (F4) change. `validate_rrea_full_transport_tables.py`
  passes.
- `validate_rrea_gs_vs_geant4_slab.py`: **Part 1** deterministic relative-mean
  gate ([0.7,1.3] over all 36 E × n∈{10,40,300,3000,3e4}, worst 0.75 = the 1 GeV
  n=10 tail-truncation), monotonicity-in-E (>1 MeV), MC moment identity — green
  for e⁻/e⁺; the pre-fix tables demonstrably FAIL it (ratio ~1e7). **Part 2**
  runtime-slab walk vs the Geant4 slabs: over 0.3–50 MeV (saturated GS) χ²/dof ≤
  1.5, and the fresh e⁺/e⁻ **{100, 500} MeV** matrix (`run_msc_slab.ps1`, 100 k
  events) **locks F1 in the scaled regime** — at 100 MeV (an η-scaled row above the
  ~81 MeV saturation boundary, still GS in option4) every gate passes for both
  species: core σ 1.7–2.6 %, tail within 1.6 %, χ²/dof 1.97–2.46. Option4 switches
  GS→WentzelVI at 100 MeV, so the 500 MeV slabs are reported **informational**
  (RREA electrons stay < 100 MeV); the model there is Highland-consistent
  (model/Highland ≈ 0.985 developed, identical to the 100 MeV ratio) so the residual
  vs the G4 WentzelVI slab is the model-boundary difference, not an F1 defect. The
  strict ≤100 MeV gates are unchanged and still catch any lower-energy regression.
- `validate_rrea_scattering_vs_geant4_emcalc.py` **stage E9** (new): the
  tabulated positron/electron brems photon-fraction CDF vs the Geant4
  `g4_brems_spectrum_*` histograms — every emission is PIT'd through the sampling
  CDF at its OWN pre-step parent energy (degradation handled exactly) and χ²-tested
  against uniform on the resolved interior. **Positron (required) passes** (worst
  interior χ²/dof 2.09 over 0.05–100 MeV; endpoint occupancy matched). The electron
  cross-check (measured) passes the interior at all but 10 MeV (3.38, a high-stat
  sub-% residual) and its endpoint disclosure surfaces the **F4 model-imposed tip
  ramp** at ≤200 keV (tip occupancy 0.43 / 0.56 / 0.78 at 0.05 / 0.1 / 0.2 MeV,
  ≈1.0 above 0.5 MeV) — a documented approximation, reported not hidden. Missing
  dumps degrade to a graceful skip (no required-fail in a bare checkout).
- Native build + both smokes (`-DRREA_AMREX_BUILD_TESTS=ON`) pass against the
  repinned manifest; all pre-existing golden locks (compton/photoelectron) are
  byte-identical, and the schema-5 GS/positron-brems methods load and sample.
- WarpX overlay rebuilt (F3/F7/F8/4.5 compile + link); the full permanent harness
  green (`scattering_vs_geant4_data`, `…_emcalc` E7/E8/E9, `elastic_highland` audit
  anchor 3.1 %, `gs_vs_geant4_slab`, `channel_rates_in_run`, `amrex_final_requirements`).
- End-to-end constant-field run: schema-5 manifest loads (no SHA abort), avalanche
  runs, per-channel rates moller 0.99 / brems 1.05 (unchanged — elastic scattering
  does not touch channel MFPs). **F3 negative test**: a schema-5 run with
  `rrea.photon_feedback = 0` now aborts (guard restored).
- **T4 avalanche multiplication — the headline analysis, now GREEN.** Rerunning the
  constant-field diagnostic (`validate_rrea_avalanche_length.py`, scales = 1.0,
  ρ = 0.25, macro = 4000, E0 = 100/120/150 kV/m, same WarpX exe as the baseline)
  with the schema-5 GS tables pulls ln(M) DOWN from the schema-4 Highland baseline's
  uniform **+23–25 % above** Coleman–Dwyer to **−15/−8/−5 %** (m/pred 0.849 / 0.922 /
  0.955) — every E0 now inside the 25 % gate, and **E0 = 100 flips FAIL→PASS**. The
  shift is Δln(M) = −0.64 / −0.83 / −1.18 (multiplication ×0.53 / ×0.44 / ×0.31).
  Direction and magnitude are exactly the mechanism `SCATTERING_REVIEW_2026_07.md`
  §T4 predicted from its isolation run: the now-Geant4-anchored large-angle elastic
  tail (1.4–2 % of exit angles beyond 3σ, which the Highland core cannot make)
  deflects near-threshold runaways out of field alignment, resolving the T4 RED that
  was "left pending the elastic-tail upgrade." The avalanche is carried by < 10 MeV
  electrons, so this rests on the **saturated** GS rows validated by the 0.3–50 MeV
  slabs; F1 keeps the > 63 MeV tail correct but contributes negligibly to the
  avalanche. (Post-fix summary: `tmp/scattering_validation/t4_avalanche_postfix/`.)

**Remaining (deferred analyses / fresh Geant4 dumps):**
- None — the three deferred items (F1 scaled-regime slab lock, emcalc E9, and the
  T4 ln(M)-shift headline) are all complete and green as of 2026-07-03.
