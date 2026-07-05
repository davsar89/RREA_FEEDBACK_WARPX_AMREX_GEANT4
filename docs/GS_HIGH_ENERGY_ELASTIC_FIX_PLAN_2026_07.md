# Fix plan: schema-5 GS elastic high-energy corruption + validation gates (2026-07)

**Status: PLAN — not yet implemented.**
Target branch: `physics/gs-elastic-positron-brems` (follow-up to commits
`de4e4ad`, `b50547c`, `9a86082`).
Background docs: `docs/GS_POSITRON_BREMS_UPGRADE_PLAN.md`,
`docs/PHYSICS_UPGRADE_GS_POSITRON_BREMS_2026_07.md`.

This plan was produced by a code review of the schema-5
Goudsmit-Saunderson (GS) elastic + positron-brems upgrade.  It is written for
an implementing AI agent.  Work through the phases in order; each phase has
explicit acceptance gates.  Do NOT start the T4 avalanche-length /
ln(M)-shift analysis until Phases 1, 2, 5 and 6 are green — the current
tables bias exactly the >63 MeV electron population that analysis measures.

---

## 0. Review findings being fixed (evidence)

### F1 (BUG, high): GS angle tables are corrupted above ~90 MeV

Verified directly from the shipped
`rrea_transport_tables/mc_tables/electron_gs_angle_cdf_air.csv`
by trapezoid-integrating `one_minus_cos_theta` over the `cdf` column at
`path_over_elastic_mfp = 10`:

| E (eV)   | table `<1-cos>` | physical (`1-exp(-n*g1)`) | error |
|----------|-----------------|---------------------------|-------|
| 6.310e7  | 2.08e-6         | ~1.6e-6                   | OK    |
| 9.363e7  | 1.38e-5         | ~7.5e-7                   | x18   |
| 1.389e8  | 4.02e-4         | ~3.5e-7                   | x1e3  |
| 2.069e8  | 4.16e-3         | ~1.6e-7                   | x2.6e4|
| 1.000e9  | 8.79e-1         | ~8e-9                     | x1e8  |

At 1 GeV the tabulated distribution is near-isotropic where physics says
near-perfectly-forward.  `<1-cos>` must decrease monotonically ~1/E^2 with
energy at fixed n; the shipped table reverses trend above the 6.31e7 eV node.
Because the runtime interpolates log-bilinearly in (log E, log n), **every
electron/positron above ~63 MeV** picks up contamination from the corrupted
9.36e7 eV node.  The positron table is identical (charge-symmetric model) and
equally corrupted.

Root cause chain (all in
`rrea_transport_tables/scripts/gs_elastic_model.py`):

1. `_L_HARD_CAP = 120000` (line 98).  Series saturation
   (`gbar_l >= _GBAR_SATURATION`) requires l ~ 26/sqrt(eta_min); at 1 GeV
   eta_min ~ 1.5e-11 so l_sat ~ 7e6 >> cap.
2. `_mixture_gbar` (lines 251-261) exits its adaptive loop at the cap
   **silently** (`or l_guess >= _L_HARD_CAP`), returning an unsaturated gbar.
3. `_series_l_max` (lines 267-280) then keeps the full capped range because
   the tail coefficient `(l+1/2)*(exp(-n*gbar_l) - exp(-n))` is nowhere near
   negligible.
4. The truncated Legendre series in `gs_distribution` rings; the
   `np.clip(..., 0.0, None)` at line 322 plus renormalization at line 328
   destroys the forward peak and manufactures the bogus wide distribution.
5. Latent secondary issue: `_legendre_moments` (line 200) caps the Miller
   backward-recurrence buffer at 2,000,000 while the needed buffer
   `34/acosh(z0) ~ 17/sqrt(eta)` exceeds that above ~4e8 eV.

No gate fires: the model self-test tops out at 100 MeV for MFPs but only
10 MeV for the moment identity; the table validator checks structure only.

### F2 (BUG, medium): the claimed Geant4 anchor never tests the GS tables

- `scripts/validate_rrea_gs_vs_geant4_slab.py` Part 2 (lines 122-156)
  computes core-sigma / tail-fraction of the **Geant4 slab CSV alone** and
  gates only `tail_fraction > 0.004` — a property of the reference data.  It
  passes identically with corrupted tables (the comment at lines 151-153
  admits the real gates are deferred).
- The reported "3.1% core-width match" comes from
  `scripts/validate_rrea_elastic_highland_vs_references.py` Part 2, which
  compares the G4 slab against the **analytic Highland theta0**
  (`theta0_repo`, line 195) — the schema-4 model that schema 5 retired.  It
  never touches the GS sampler or tables.
- GS slab validator Part 1 tests only l <= 3, only up to `energies[28]`
  = 6.3e7 eV, with absolute tolerances (~8e-3) while the high-E moments are
  ~1e-6 — structurally blind to F1.

Net: the new GS chain currently has **no** external (Geant4) angular
validation and no gate that could have caught F1.

### F3 (BUG, low): fail-closed input guard skipped under schema 5

`native_amrex_rrea/warpx_overlay/Source/Rrea/RreaWarpXCoupling.cpp:1672-1673`
still gates on `IsRreaMcPicV4FullTransport()` (schema == 4 only).  Under a
schema-5 manifest, the aborts that force `rrea.photon_feedback = 1` and
`rrea.enable_positron_transport = 1` are silently skipped.

### F4-F8 (RISK, hardening)

- **F4**: positron-brems tip region kappa in [0.85, 1] is heuristic: the
  linear ramp `(1-k)/(1-0.85)` in `build_positron_brems_spectrum_tables`
  (`generate_v4_final_candidate_tables.py`, search `tip_knee`) is applied ON
  TOP of the measured e+/e- ratio (double-counts Geant4's own tip
  suppression), empty positron bins are NaN-interpolated upward first, and
  `rho_at` extrapolates constant beyond the last bin center.
- **F5**: `_load_brems_spectrum_hist` bin matching keys on float equality
  between the two dump CSVs; a formatting change silently yields all-NaN
  rho -> rho == 1 fallback with no error.
- **F6**: the generator's D3 transport-MFP "sanity band 0.75-1.25" is a
  print, not a gate (observed worst ratio 1.46 vs Highland passes silently).
- **F7**: `poisson_sample_capped` (RreaParticleInteraction.cpp:322-335)
  hardcodes `k_max = 30`, which is safe only because
  `gs_few_collision_threshold_n = 10`; the threshold is manifest-configurable
  so a larger value would silently truncate the Poisson draw.
- **F8**: the C++ GS CDF loader (`load_gs_angle_table`) verifies u-node
  *counts* across (E, n) groups but not that the u values themselves are
  identical and ascending.

### Verified sound (do NOT touch)

Screened-Rutherford inverse CDF (Python and C++ agree, same eta convention);
Poisson few-collision / GS-table continuity at n = 10 (K=0 delta included);
RNG channels 89-98 and key indexing; the `std::max` fix (9a86082); manifest
keys and SHA pinning (33/33 tables match, manifest `85c432ca...`);
`elastic_and_transport_mfp_stp` closed forms (lambda_el, 1/G_1, eta_eff);
b50547c guard broadening including the two Wentzel accessors kept
schema-4-only.  **The C++ sampler contract (CSV columns, 81 u-nodes, 44 path
nodes, log-bilinear interpolation) must remain unchanged** — Phase 1 is a
table-content fix, not a format change.

---

## Phase 1 — Fix the high-energy GS distribution (gs_elastic_model.py)

### 1.1 Design

The direct Legendre series is infeasible where eta is tiny (l_sat ~ 7e6 and
Clenshaw over the mu grid would be ~1e13 flops per (E, n)).  Use the
**small-eta scaling property + analytic single-hard-scatter tail splice**:

*Scaling property.* The screened-Rutherford single-scatter distribution in
`y = (1 - cos)/eta` has the universal small-eta shape `p(y) = 2/(y+2)^2`
(cutoff `y_max = 2/eta` -> infinity).  Therefore the compound-Poisson (= GS)
distribution of n collisions, expressed in y, depends only on n up to
O(eta*ln(1/eta)) corrections.  **Quantiles scale**: for two energies in the
scaling regime, `x(u; E, n) = x(u; E_ref, n) * eta_eff(E)/eta_eff(E_ref)`.
(The mixture is fine too: the per-element eta ratios and elastic weights are
asymptotically energy-independent once beta ~ 1.)

*Why a tail splice is still needed.* Scaling from `eta_ref` truncates the
support at `x = 2*eta/eta_ref`, losing the rare-single-hard-scatter tail that
dominates the (log-divergent) mean.  Without the splice the tabulated
`<1-cos>` would be low by ~2x at 1 GeV.  The tail is analytic: for
deflections dominated by one hard collision out of n, with
`t = P(X > x)` the tail probability,

```
t ~= n * S1(x),   S1(x) = eta*(2 - x)/(x + 2*eta)   (per-collision survival)
=>  x_tail(t) = 2*eta*(n - t) / (t + n*eta)
```

(`S1` follows from the exact single-scatter CDF `F(x) = (1+eta)x/(x+2eta)`;
re-derive and unit-test it.)  Valid where `t <~ 1e-2`.

**Orientation warning**: in the shipped tables the `cdf` column u runs from
u = 0 at backscatter (`one_minus_cos = 2.0`) to u = 1 at forward, i.e.
`u = P(cos <= mu)` and therefore the tail probability is `t = u` directly
(the large-x tail lives at the u -> 0 end of the grid).  Do not confuse this
with the single-scatter sampler convention where u = 0 is forward.

### 1.2 Implementation steps

All in `rrea_transport_tables/scripts/gs_elastic_model.py`:

1. Make `_mixture_gbar` return an explicit saturation flag (it already
   returns `l_sat`; add `saturated: bool`).  **Remove the silent cap-exit**:
   if unsaturated at `_L_HARD_CAP`, the direct-series path must not be used.
2. Add a module constant `ETA_REF` (recommend ~1e-6, i.e. reference energy
   ~3-5 MeV; MUST be a value where `_mixture_gbar` saturates comfortably
   below the cap — assert this at import or first use) and a helper that
   finds `E_ref` with `eta_eff(E_ref) = ETA_REF` by bisection on
   `elastic_and_transport_mfp_stp`.
3. In `gs_inverse_cdf(energy_eV, n, u_nodes)`:
   - If `_mixture_gbar(energy_eV)` is saturated: keep the existing exact
     path, **bit-for-bit** (no behavior change at low/mid E — gate 1.3.1).
   - Else (scaling path):
     a. Compute the exact quantiles at the reference:
        `mu_ref = gs_inverse_cdf(E_ref, n, u_nodes)` (direct series, cached).
     b. Scale: `x = (1 - mu_ref) * eta_eff(E)/eta_eff(E_ref)`.
     c. Tail splice: at the u -> 0 (backscatter) end, for u-nodes with
        tail probability `t = u < SPLICE_EPS` (recommend
        `SPLICE_EPS = 5e-3`), set `x(u) = max(x_scaled(u), x_tail(t=u))`
        using the mixture `eta_eff(E)` — the max only extends the truncated
        scaled tail and preserves monotonicity (x must DESCEND from 2.0 at
        u = 0 to the floor at u = 1; assert this after the splice, e.g. via
        a cumulative-max pass in the descending direction).  Clip
        `x_tail <= 2.0`.
     d. Preserve the existing conventions: clip x into
        `[GS_X_FLOOR, 2.0]`, keep the no-collision delta handling
        (`u >= 1 - exp(-n)` -> mu = 1), keep `n >= N_ISO` -> isotropic.
4. `gs_moment` stays valid as-is for l = 1 (uses the closed-form
   `g1_analytic`); for l = 2, 3 the low-l coefficients from the recurrence
   are accurate even when the high-l tail is unsaturated — verify (self-test
   below) and document in the docstring.  Do not let `gs_moment` abort on
   unsaturated gbar.
5. Fix the latent `_legendre_moments` buffer issue: assert
   `buffer >= 34/ac` (i.e. the min() cap at 2,000,000 was not hit) whenever
   the direct series path is used; with the scaling path the direct series
   only runs at eta >= ETA_REF where the buffer is ~O(1e4), so this assert
   should never fire.
6. Extend `_selftest()`:
   - Overlap test: pick 2-3 energies where BOTH paths are available (i.e.
     saturated but eta within ~100x of ETA_REF, e.g. 10 and 30 MeV).
     Compare direct-series quantiles vs scaled+spliced quantiles at
     n in {10, 100, 3000}: require relative |x_scaled/x_direct - 1| < 0.02
     for all u-nodes with `x_direct > 10*GS_X_FLOOR` and `u < 1 - exp(-n)`.
   - Tail-splice test: at 1 GeV, n = 10 and n = 1e4, check the deterministic
     table mean `integral x(u) du` (trapezoid over u-nodes) against the
     analytic `1 - exp(-n*g1)`: require ratio in [0.7, 1.3].  (The remaining
     spread is u-grid truncation of the extreme tail; the current bug is a
     factor 1e8, so this is a strong gate.)
   - Monotonicity test: for n in {10, 100, 1e4}, `x(u=0.5; E, n)` and
     `x(u=0.9; E, n)` strictly decreasing in E across the FULL 36-node
     energy grid above 1 MeV.

### 1.3 Acceptance gates for Phase 1

1. **Bit-identity below the switch**: regenerating the GS angle tables must
   leave every row with `primary_energy_eV <= 6.30957344e7` byte-identical
   to the current CSVs (`git diff --stat` on the CSVs plus a row-level
   Python diff).  If the chosen ETA_REF makes the switch node lower, justify
   and re-lock the affected validators, but the 1 MeV smoke probes
   (`RreaInteractionTablesSmoke.cpp:58-61`) must be unaffected either way.
2. `python rrea_transport_tables/scripts/gs_elastic_model.py`
   (self-test) green, including the three new tests.
3. The corrupted-values table in F0 reproduced post-fix: `<1-cos>`(n=10)
   monotone decreasing through 9.4e7, 1.4e8, ..., 1e9 eV, each within
   [0.7, 1.3] of `1 - exp(-n*g1)`.
4. `elastic_mfp` / `transport_mfp` CSVs byte-identical (closed forms, no
   reason to change).

---

## Phase 2 — Real validation gates

### 2.1 Upgrade `scripts/validate_rrea_gs_vs_geant4_slab.py` Part 1

- Extend coverage to **all 36 energy nodes** x n in {10, 40, 300, 3000, 3e4}
  plus at least 6 interpolated (E, n) points above 5e7 eV.
- Add a deterministic relative gate: compute `<1-cos>` by trapezoid
  integration of the runtime-interpolated x(u) (no MC noise) and require
  ratio to `1 - exp(-n*gbar_1)` in [0.7, 1.3] at every point (log-interp
  points may use [0.6, 1.5]).
- Add the monotonicity-in-E gate (same as self-test) evaluated through the
  exact runtime interpolation (`runtime_cos_of_u`).
- Keep the existing MC absolute moment gates.

### 2.2 Implement the real Part 2 (Geant4 GS slab comparison)

This is the missing external anchor (plan gate A2).  In the same script:

1. **Runtime-equivalent slab walk** (pure Python, reusing `runtime_cos_of_u`
   and `gs.single_scatter_inverse_cdf` so it mirrors
   `RreaParticleInteraction.cpp`): propagate N >= 2e5 particles through
   slab thickness t with substeps chosen like the runtime would see them
   (use a substep giving `n_sub` in the GS regime, e.g. n_sub ~ 100; also run
   one case with n_sub < 10 to exercise the Poisson branch).  Apply energy
   loss along the slab using the mean of entry/exit kinetic energy from the
   G4 CSV (adequate; do not build a full loss model here).  Record projected
   angles theta_x.
2. **Gates per slab file** (these are the numbers already promised in
   `docs/PHYSICS_UPGRADE_GS_POSITRON_BREMS_2026_07.md`):
   - core sigma ratio (robust IQR estimator, both sides identically):
     |ratio - 1| <= 0.10;
   - >3*sigma_core tail fraction ratio model/G4 in [0.5, 2.0];
   - report chi2/dof over the projected-angle histogram; gate <= 3.0.
3. **Regenerate the slab matrix** with
   `tools/geant4_reference_dump/g4_msc_slab.cc` (already e+ capable):
   e- and e+ at E0 in {1, 10, 100, 500} MeV, thicknesses giving
   s/lambda_el ~ {30, 3000} (compute t from the repo lambda_el at STP).  The
   100 and 500 MeV rows exist specifically to lock the F1 fix.  Follow the
   existing build/run pattern (`run_brems_spectrum_dump.ps1` is the local
   template for building/running the Geant4 tools on this machine).  Keep the
   CSVs under `tmp/scattering_validation/` (not committed) but commit a
   summary JSON of the gate results under
   `tools/geant4_reference_dump/` or the docs evidence section.
4. Part 2 must **fail** (exit 1) when slab CSVs are present and any gate
   misses; keep the skip-if-absent behavior.
5. Sanity-check the gate: temporarily point the validator at the OLD
   (pre-fix) GS table (from `git show de4e4ad:.../electron_gs_angle_cdf_air.csv`)
   and confirm the 100/500 MeV slabs FAIL.  Record that in the commit
   message as the regression demonstration.

### 2.3 Correct the misattributed claim + demote the Highland validator

- Update the docstring/roles: `validate_rrea_elastic_highland_vs_references.py`
  validates the retired schema-4 analytic Highland chain only (audit
  anchor); it must not be cited as GS-table validation.  Add one line to its
  module docstring saying so.
- Fix `docs/PHYSICS_UPGRADE_GS_POSITRON_BREMS_2026_07.md` "Validation
  status": the 3.1% core-width figure belongs to the Highland analytic
  model, not the GS tables; replace with the new Part 2 results.

### 2.4 Generator-side hard gates

In `generate_v4_final_candidate_tables.py` / `build_rrea_full_transport_tables.py`:

- Abort table generation if any (E, n) row was produced from an unsaturated
  direct series (should be impossible after Phase 1, but fail closed).
- Decide the D3 band (F6): the 1/G_1 vs Highland ratio 1.46 at 1 MeV is
  believed physical.  Make the printed 0.75-1.25 band either (a) a real gate
  with a widened, justified band (recommend [0.5, 2.0] with a comment citing
  the GS slab gate as the authoritative check), or (b) remove the misleading
  "sanity gate" wording.  Do not leave a printed band that the shipped
  numbers violate.
- Add the monotonicity + relative-mean checks (same as 2.1) as
  post-generation asserts before the manifest is written.

---

## Phase 3 — Schema-5 guard fix (C++)

`native_amrex_rrea/warpx_overlay/Source/Rrea/RreaWarpXCoupling.cpp:1672`:

```cpp
-    if (m_interaction_tables.IsRreaMcPicV3PhotonFeedback()
-        || m_interaction_tables.IsRreaMcPicV4FullTransport()) {
+    if (m_interaction_tables.IsRreaMcPicV3PhotonFeedback()
+        || m_interaction_tables.IsRreaMcPicV4OrV5FullTransport()) {
```

Update the two abort message strings from "schema_version=3/4" to
"schema_version=3/4/5".  Grep for any other remaining
`IsRreaMcPicV4FullTransport()` call sites and confirm each is intentionally
schema-4-only (as of this review the only intentional ones are the two
Wentzel MFP accessors in `RreaInteractionTables.cpp:2229,3115` and the
schema-4 branch of the tables smoke ladder).

Negative test: run the end-to-end smoke deck with
`rrea.photon_feedback = 0` (and no debug photon-off flags) against the
schema-5 manifest and confirm the run now aborts with the guard message.

---

## Phase 4 — Hardening (small, independent items)

1. **F7**: in `RreaParticleInteraction.cpp`, derive the Poisson cap from
   the threshold instead of hardcoding 30:
   `int const k_max = static_cast<int>(std::ceil(3.0 * tables.GsFewCollisionThreshold())) ;`
   (30 at the default threshold 10 — preserves the RNG-consumption pattern
   and current sampled values exactly, since the cap only binds at
   P ~ 4e-8).  Alternatively clamp the loaded threshold to <= 15 in the
   loader with an abort above.  Either way, remove the silent-truncation
   possibility.
2. **F5**: in `_load_brems_spectrum_hist` / rho construction
   (`generate_v4_final_candidate_tables.py`), assert the electron and
   positron dumps share identical kappa bin grids per energy (exact string
   or `math.isclose` with tight rtol) and abort if, after matching, more
   than 30% of bins in kappa < 0.7 are NaN — that indicates a broken join,
   not physics.
3. **F4**: change the tip treatment so suppression is not double-counted:
   apply the linear ramp only where the measured rho is missing (NaN-filled
   bins), and force `rho_at` to extrapolate the ramp (not a constant) for
   kappa beyond the last bin center.  Document in
   `docs/PHYSICS_UPGRADE_GS_POSITRON_BREMS_2026_07.md` deviations that
   [0.85, 1] remains partially model-imposed.  This changes
   `positron_brems_photon_energy_cdf_air.csv` slightly (weight above
   kappa = 0.85 is small); it rides the same regeneration/repin as Phase 5.
4. **F8**: in `load_gs_angle_table` (RreaInteractionTables.cpp), verify
   that every (E, n) group's u-nodes match the first group's values exactly
   and are strictly increasing; throw otherwise.  (Cheap; runs once at load.)
5. Rename/annotate `interp_loglog_clamped` (RreaInteractionTables.cpp)
   to `interp_semilogx_clamped` or fix the comment — it interpolates y
   linearly against log-x.  Do NOT change its numerics (golden values).
6. Docs: add one sentence to the deviations doc noting the positron
   radiative bookkeeping approximation (rate on electron-based R(E) and
   soft-drag split on electron <kappa>, while sampled e+ photons are softer;
   small e+ radiative under-count at low E).

---

## Phase 5 — Table regeneration + SHA repin cascade

After Phases 1-2 (and 4.3 if the rho change is taken):

1. Regenerate:
   `python rrea_transport_tables/scripts/build_rrea_full_transport_tables.py`
   (rewrites `mc_tables/*.csv`, the schema-5 manifest with per-table sha256s,
   `inventory.sha256.json`, `SHA256SUMS.txt`).
2. Verify the Phase-1 bit-identity gate (rows <= 6.31e7 eV unchanged;
   elastic/transport MFP CSVs unchanged; only GS angle CSVs above the switch
   node and, if 4.3 taken, the positron brems CDF differ).
3. Repin cascade (the manifest file hash changes):
   - new `sha256(manifest.json)` goes into:
     - `cases/rrea/final_selected_physics_manifest.json`
     - `cases/rrea/v4_candidate_selected_physics_manifest.json`
     - `cases/rrea/amrex_candidate_templates/amrex_candidate_template_manifest.json`
     - `cases/rrea/amrex_candidate_templates/full_transport_smoke/inputs`
       (`rrea.interaction_table_manifest_sha256`, currently `85c432ca...`)
   - then the new `sha256(final_selected_physics_manifest.json)` (selector,
     currently `13d4d3d7...`) goes into the template manifest and the smoke
     inputs (`rrea.final_selected_physics_manifest_sha256`).
4. `python rrea_transport_tables/scripts/validate_rrea_full_transport_tables.py`
   must pass against the new set.

Reminder from AGENTS.md: all transport scales stay 1.0; the loader aborts on
non-unity manifest scales — do not reintroduce calibration factors while
retuning anything here.  `run_rrea_constant_field_density_check.py` still
defaults to the v3 manifest — always pass `--manifest` for schema-5 work.

---

## Phase 6 — Rebuild, full validation matrix, end-to-end

1. Native build + smokes (same toolchain as b50547c:
   `external/amrex-install-26.06`, Strawberry GCC/Ninja,
   `-DRREA_AMREX_BUILD_TESTS=ON`):
   - `rrea_interaction_tables_smoke` and `rrea_scattering_sampler_smoke`
     against the repinned schema-5 manifest.  All pre-existing golden locks
     (compton/photoelectron/brems/bhabha/annihilation) must be unchanged.
     The GS probes in the tables smoke are at 1 MeV and must also be
     unchanged given the Phase-1 bit-identity gate.
2. WarpX overlay rebuild: re-run `scripts/prepare_rrea_warpx_source.py`,
   then (per AGENTS.md) delete the stale
   `CMakeFiles/lib_rz.dir/Source/Rrea/*.cpp.obj`, `lib/liblibwarpx.rz.*.a`
   and `bin/warpx.rz*` before `ninja`, so the RREA objects actually
   rebuild (needed for the Phase 3/4 C++ edits).
3. Permanent harness (AGENTS.md list), all green:
   - `scripts/validate_rrea_scattering_vs_geant4_data.py`
   - `scripts/validate_rrea_scattering_vs_geant4_emcalc.py` (needs the
     `tools/geant4_reference_dump` dump CSV)
   - `scripts/validate_rrea_elastic_highland_vs_references.py` (audit
     anchor role per 2.3)
   - `scripts/validate_rrea_gs_vs_geant4_slab.py` — now including the
     real Part 2 with the new e-/e+ x {1, 10, 100, 500} MeV slab matrix
   - `scripts/validate_rrea_channel_rates_in_run.py`
   - `scripts/validate_rrea_amrex_final_requirements.py`
4. End-to-end local RREA run (local per AGENTS.md; keep RAM/CPU modest):
   schema-5 manifest loads (no SHA abort), avalanche runs, channel rates
   still ~1.0 (moller ~0.99, brems ~1.05 were the pre-fix values; they
   should be unaffected since elastic scattering does not change channel
   MFPs).
5. Only now: the deferred analyses (fresh e+/e- g4_msc_slab tail-fraction
   matrix is already covered by 2.2; emcalc E9; T4
   avalanche-length-vs-Coleman-Dwyer and the ln(M) shift vs the schema-4
   baseline at commit `78853af`).

---

## Commit plan

Small, reviewable commits in this order (do not squash):

1. `gs_elastic_model: eta-scaling + single-hard-scatter tail for unsaturated
   high-E nodes; saturation fail-closed` (Phase 1 incl. self-tests).
2. `validate_rrea_gs_vs_geant4_slab: full-grid relative moment +
   monotonicity gates; real Part 2 slab comparison` (Phase 2; include the
   old-table FAIL demonstration in the message).
3. `schema-5: broaden the photon-feedback/positron-transport input guard`
   (Phase 3).
4. Hardening items (Phase 4; may be one commit).
5. `Regenerate schema-5 GS tables (high-E fix) + SHA repin cascade`
   (Phase 5; list the changed CSVs and both new SHAs in the message).
6. Evidence/doc updates (Phase 6 results into
   `docs/PHYSICS_UPGRADE_GS_POSITRON_BREMS_2026_07.md`).

Constraints: no OLIVIA usage (local runs suffice for everything above);
do not commit `tmp/` slab CSVs or the untracked
`scripts/compare_profiled_rrea_avalanche_potential.py` (not part of this
work); keep `Co-Authored-By` style consistent with the branch.

## Definition of done

- All Phase 1-2 gates green; the pre-fix table demonstrably FAILS the new
  gates (regression proof).
- `<1-cos>`(E, n=10) monotone decreasing across the full grid and within
  [0.7, 1.3] of `1 - exp(-n*g1)` everywhere.
- Part 2 slab gates (sigma <=10%, tail ratio [0.5, 2.0], chi2/dof <= 3)
  green for e- and e+ at 1/10/100/500 MeV.
- Schema-5 guard abort restored (negative test observed).
- Full harness + smokes + end-to-end run green on the repinned manifest.
- Docs updated; misattributed 3.1% claim corrected.
